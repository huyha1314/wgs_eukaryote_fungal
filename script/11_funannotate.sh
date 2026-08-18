#!/bin/bash

source config.sh

# Create necessary directories
mkdir -p log result/funannotate
SLURM_CPUS_PER_TASK=${THREADS:-14}
export EGGNOG_DATA_DIR=${EGGNOG_DATA_DIR}
export FUNANNOTATE_DB=${DB_DIR}
export GENEMARK_PATH=${GENEMARK_PATH}
export PATH=$PATH:${SIGNALP_PATH}:${GENEMARK_PATH}/gmes
export TRINITYHOME=${TRINITYHOME}
# --- Paths ---
# This script reads from the Assembly output directory
ASM_DIR="/worker_data2/huyha/precisiongene/suran_wgs_jul13/WGS_pipeline/results/assembly"
# This is the new output directory for all Funannotate results
OUT_DIR="result/funannotate"
# Define your funannotate conda environment name
FUNA_ENV="funannotate"
# Loop through all assembled genomes
for asm_dir in ${ASM_DIR}/*_assembly; do
    polished_asm="${asm_dir}/final.contigs.fa"
    
    # Check if the file exists (handles glob weirdness)
    if [[ ! -f "$polished_asm" ]]; then continue; fi
    
    # Get the sample name
    sample=$(basename "$asm_dir" _assembly)
    echo "=== Processing sample: $sample ==="

    # --- Dynamically detect species and BUSCO DB ---
    busco_summary=$(ls "/worker_data2/huyha/precisiongene/suran_wgs_jul13/wgs_pen/result/busco_assembly/assembly_${sample}_busco/short_summary.specific."*".txt" 2>/dev/null | head -n 1)
    if [[ -f "$busco_summary" ]]; then
        detected_lineage=$(awk '/The lineage dataset is:/ {print $6}' "$busco_summary" | sed 's/_odb.*//')
        # Capitalize first letter for species name
        SPECIES="${detected_lineage^} sp."
        
        # Funannotate only supports higher-level clades like 'ascomycota' or 'sordariomycetes'
        # rather than specific families like 'hypocreaceae', so we enforce ascomycota
        BUSCO_DB="ascomycota"
        echo "Detected lineage from BUSCO: $detected_lineage -> setting SPECIES=$SPECIES and BUSCO_DB=$BUSCO_DB"
    else
        SPECIES="Penicillium sp."
        BUSCO_DB="ascomycota"
        echo "No specific BUSCO summary found for $sample, using defaults: $SPECIES / $BUSCO_DB"
    fi
    SPECIES_PREFIX="${SPECIES// /_}"

    # Define the main output directory for this sample's Funannotate run
    sample_out_dir="${OUT_DIR}/${sample}"
    mkdir -p "$sample_out_dir"

    # --- Check for Final Output to make script re-runnable ---
    # We check for the final annotated GFF3 file
    final_gff="${sample_out_dir}/annotate_out/${sample}.gff3"
    if [[ -s "$final_gff" ]]; then
        echo "--- Final annotation file exists, skipping $sample ---"
        continue
    fi

    # --- 0. Funannotate Sort (Fixes >16 char header limit) ---
    sorted_genome="${sample_out_dir}/${sample}.sorted.fasta"
    if [[ ! -s "$sorted_genome" ]]; then
        echo "--- Sorting and renaming contigs for $sample ---"
        pixi run -e annotate funannotate sort \
            -i "$polished_asm" \
            -o "$sorted_genome" \
            -b scaffold \
            --minlen 500
            
        # Remove old masked genome & predict_out if they exist to force a fresh run with short headers
        rm -f "${sample_out_dir}/${sample}.masked.fasta"
        rm -rf "${sample_out_dir}/predict_out"
    fi

    # --- 1. Funannotate Mask ---
    masked_genome="${sample_out_dir}/${sample}.masked.fasta"
    if [[ ! -s "$masked_genome" ]]; then
        echo "--- Masking $sample ---"
        pixi run -e annotate funannotate mask \
            -i "$sorted_genome" \
            -o "$masked_genome" \
            --cpus ${SLURM_CPUS_PER_TASK}
    fi

    # --- 2. Funannotate Predict ---
    predict_dir="${sample_out_dir}/predict_out"
    predict_scaffolds="${predict_dir}/predict_results/${SPECIES_PREFIX}_$sample.scaffolds.fa"
    # Check for the predict output's 'done' file
    if [[ ! -f "$predict_scaffolds" ]]; then
        echo "--- Predicting genes for $sample ---"
        
        # NOTE: I have removed "--protein_evidence proteins.fasta"
        # as you did not provide a path for it. 
        # Funannotate will proceed without it.
        pixi run -e annotate funannotate predict \
            -i "$masked_genome" \
            -o "$predict_dir" \
            --species "$SPECIES" \
            --isolate "$sample" \
            --busco_db "$BUSCO_DB" \
            --cpus ${SLURM_CPUS_PER_TASK}
            
        if [[ ! -f "$predict_scaffolds" ]]; then
            echo "ERROR: Funannotate predict failed for $sample."
            continue
        fi
    fi
   # --- Run antiSMASH ---
antismash_out_dir="$predict_dir/antimash"
antismash_gbk="${predict_dir}/predict_results/${SPECIES_PREFIX}_$sample.gbk"

if [[ ! -f "$antismash_gbk" ]]; then
    echo "ERROR: input GBK for antiSMASH not found ($antismash_gbk)."
    continue
fi

# Check if antiSMASH has already run successfully
if [[ ! -f "${antismash_out_dir}/index.html" ]]; then
    echo "--- Running antiSMASH for $sample ---"
    pixi run -e downstream antismash "$antismash_gbk" \
         --output-dir $antismash_out_dir \
         --taxon fungi \
         --cb-knownclusters \
         --cb-general \
         --cc-mibig \
         --cpus ${SLURM_CPUS_PER_TASK} \
         --genefinding-tool none \
         --no-abort-on-invalid-records
         
    if [[ ! -f "${antismash_out_dir}/index.html" ]]; then
        echo "ERROR: antiSMASH failed for $sample."
        continue
    fi
fi

  # --- 4. Funannotate Annotate ---
    annotate_dir="${sample_out_dir}/annotate_out"
    echo "--- Running functional annotation for $sample ---"
    
    # Run the command WITHOUT the --eggnog_db and --pfam_db flags.
    # Funannotate will find them automatically after you run 'funannotate setup'.
    IPR_FLAG=""
    if [[ -f "$predict_dir/annotate_misc/${SPECIES_PREFIX}_$sample.proteins.fa.xml" ]]; then
        IPR_FLAG="--iprscan $predict_dir/annotate_misc/${SPECIES_PREFIX}_$sample.proteins.fa.xml"
    fi

    pixi run -e annotate funannotate annotate \
        -i "$predict_dir" \
        -o "$annotate_dir" \
        --busco_db "$BUSCO_DB" \
        --cpus ${SLURM_CPUS_PER_TASK} \
        $IPR_FLAG \
        --antismash $antismash_out_dir/${SPECIES_PREFIX}_$sample.gbk \
        --force

    # Funannotate annotate outputs to predict_out/annotate_results instead of annotate_out if input is predict_dir
    mkdir -p "${sample_out_dir}/annotate_out"
    if [[ -f "$predict_dir/annotate_results/${SPECIES_PREFIX}_$sample.gff3" ]]; then
        cp "$predict_dir/annotate_results/${SPECIES_PREFIX}_$sample.gff3" "${sample_out_dir}/annotate_out/${sample}.gff3"
        cp "$predict_dir/annotate_results/${SPECIES_PREFIX}_$sample.gbk" "${sample_out_dir}/annotate_out/${sample}.gbk"
    fi

    echo "=== Finished Funannotate for sample: $sample ==="

done

echo "=== All samples processed ==="
