#!/bin/bash
#SBATCH --job-name=funannotate
#SBATCH --output=./log/funannotate_%j.out
#SBATCH --error=./log/funannotate_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=128G
#SBATCH --cpus-per-task=14

# Create necessary directories
mkdir -p log result/funannotate
SLURM_CPUS_PER_TASK=14
export EGGNOG_DATA_DIR=/mnt/10T2/huyha/db/eggnog_db
export FUNANNOTATE_DB=/mnt/10T2/huyha/db
export GENEMARK_PATH=/mnt/10T2/huyha/GeneMark-ETP/bin
export PATH=$PATH:/mnt/10T2/huyha/signalp-5.0b/bin:/mnt/10T2/huyha/GeneMark-ETP/bin/gmes
export TRINITYHOME=/home/huyha/micromamba/envs/funannotate/bin/Trinity
# --- Paths ---
# This script reads from the Pilon output directory
PILON_DIR="result/bwa_pilon"
# This is the new output directory for all Funannotate results
OUT_DIR="result/funannotate"
# Define your funannotate conda environment name
FUNA_ENV="funannotate"
SPECIES="Penicillium sp."
# Loop through all *polished* Pilon genomes
for polished_asm in ${PILON_DIR}/*/*_pilon.fasta; do
    
    # Check if the file exists (handles glob weirdness)
    if [[ ! -f "$polished_asm" ]]; then continue; fi
    
    # Get the sample name (e.g., "sample_A" from "sample_A_pilon.fasta")
    sample=$(basename "$polished_asm" _pilon.fasta)
    echo "=== Processing sample: $sample ==="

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

    # --- 1. Funannotate Mask ---
    masked_genome="${sample_out_dir}/${sample}.masked.fasta"
    if [[ ! -s "$masked_genome" ]]; then
        echo "--- Masking $sample ---"
        micromamba run -n ${FUNA_ENV} funannotate mask \
            -i "$polished_asm" \
            -o "$masked_genome" \
            --cpus ${SLURM_CPUS_PER_TASK}
    fi

    # --- 2. Funannotate Predict ---
    predict_dir="${sample_out_dir}/predict_out"
    # Check for the predict output's 'done' file
    if [[ ! -f "${predict_dir}/predict_results/Penicillium_sp._$sample.scaffolds.fa" ]]; then
        echo "--- Predicting genes for $sample ---"
        
        # NOTE: I have removed "--protein_evidence proteins.fasta"
        # as you did not provide a path for it. 
        # Funannotate will proceed without it.
        micromamba run -n ${FUNA_ENV} funannotate predict \
            -i "$masked_genome" \
            -o "$predict_dir" \
            --species "$SPECIES" \
            --isolate "$sample" \
            --busco_db ascomycota \
            --protein_evidence /mnt/10T2/huyha/db/protein_evidence/proteins_nr.fasta \
            --cpus ${SLURM_CPUS_PER_TASK}
    fi
   
 
   # --- Run antiSMASH ---
antismash_out_dir="$predict_dir/antimash"
antismash_gbk="${predict_dir}/predict_results/Penicillium_sp._$sample.gbk"

# Check if antiSMASH has already run successfully
if [[ ! -f "${antismash_out_dir}/index.html" ]]; then
    echo "--- Running antiSMASH for $sample ---"
    micromamba run -n antismash antismash "$antismash_gbk" \
         --output-dir $antismash_out_dir \
         --taxon fungi \
         --cb-knownclusters \
         --cb-general \
         --cc-mibig \
         --cpus ${SLURM_CPUS_PER_TASK} \
         --genefinding-tool none \
         --no-abort-on-invalid-records
fi

  # --- 4. Funannotate Annotate ---
    annotate_dir="${sample_out_dir}/annotate_out"
    echo "--- Running functional annotation for $sample ---"
    
    # Run the command WITHOUT the --eggnog_db and --pfam_db flags.
    # Funannotate will find them automatically after you run 'funannotate setup'.
    micromamba run -n ${FUNA_ENV} funannotate annotate \
        -i "$predict_dir" \
        -o "$annotate_dir" \
        --busco_db ascomycota \
        --cpus ${SLURM_CPUS_PER_TASK} \
        --iprscan "$predict_dir/annotate_misc/Penicillium_sp._$sample.proteins.fa.xml" \
        --antismash $antismash_out_dir/Penicillium_sp._$sample.gbk \
        --force

    echo "=== Finished Funannotate for sample: $sample ==="

done

echo "=== All samples processed ==="
