#!/bin/bash
#SBATCH --job-name=Evolution_HighSpec
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=480G
#SBATCH --output=./log/evolution_opt_%j.out

# --- HARDWARE CONFIGURATION ---
TOTAL_CORES=64
# For Snippy: Run 6 jobs at once, 10 threads each (60 cores total)
SNIPPY_CONCURRENT_JOBS=6 
SNIPPY_THREADS_PER_JOB=10
# For OrthoFinder: Use almost all cores for the main search
ORTHO_THREADS=60

# --- PATHS ---
BASE_DIR="/mnt/10T2/huyha/precisiongene/wgs_pen"
ANI_DIR="${BASE_DIR}/result/ANI_analysis"
FUNANNOTATE_DIR="${BASE_DIR}/phy2/funannotate_results" 
ORTHO_ROOT="${BASE_DIR}/result/ortho"
SNIPPY_ROOT="${BASE_DIR}/result/snp"
POLISHED_DIR="${BASE_DIR}/result/final_polished"

mkdir -p "$ORTHO_ROOT" "$SNIPPY_ROOT"

# --- HELPER FUNCTION FOR SNIPPY ---
run_snippy() {
    local ref_name=$1
    local ref_path=$2
    local sample_id=$3
    local sample_genome=$4
    local out_dir=$5
    local threads=$6

    echo "   ⚡ [Parallel Job] Mapping $ref_name vs Sample $sample_id..."
    micromamba run -n fungal_taxonomy snippy \
        --cpus "$threads" \
        --outdir "$out_dir" \
        --ref "$sample_genome" \
        --ctgs "$ref_path" \
        --force > /dev/null 2>&1
    echo "   ✅ Finished $ref_name"
}
export -f run_snippy

# --- MAIN LOOP ---
for ID in 62 63 64; do
    echo "========================================================"
    echo "🚀 STARTING ANALYSIS FOR SAMPLE $ID (High-Spec Mode)"
    echo "========================================================"

    # Define files
    TOP10_FILE="${ANI_DIR}/${ID}/top_10_refs_${ID}.txt"
    SAMPLE_GENOME="${POLISHED_DIR}/${ID}/${ID}_final_polished.fasta"
    
    MY_ORTHO_DIR="${ORTHO_ROOT}/${ID}/input"
    MY_SNIPPY_DIR="${SNIPPY_ROOT}/${ID}"
    mkdir -p "$MY_ORTHO_DIR" "$MY_SNIPPY_DIR"

    # ---------------------------------------------------------
    # PART 1: PREPARE PROTEINS (Sequential - I/O bound)
    # ---------------------------------------------------------
    echo "📂 Collecting protein sequences..."
    while read -r FASTAPATH; do
        SPECIES_NAME=$(basename "$FASTAPATH" .fasta)
        
        # Find protein file recursively
        PROT_FILE=$(find "$FUNANNOTATE_DIR" -name "${SPECIES_NAME}*.proteins.fa" | head -n 1)
        
        if [[ -f "$PROT_FILE" ]]; then
            cp "$PROT_FILE" "${MY_ORTHO_DIR}/${SPECIES_NAME}.fasta"
        else
            # Check if it is the sample itself (maybe annotated elsewhere?)
            if [[ "$SPECIES_NAME" == *"${ID}_final_polished"* ]]; then
                 echo "   ⚠️ NOTE: Sample $ID protein file missing. Ensure Funannotate is run for $ID!"
            fi
        fi
    done < "$TOP10_FILE"

    # ---------------------------------------------------------
    # PART 2: ORTHOFINDER (High Memory/CPU Usage)
    # ---------------------------------------------------------
    echo "🌳 Running OrthoFinder (Using $ORTHO_THREADS threads)..."
    # -t: threads for search, -a: threads for gene trees (parallel analysis)
    # We split 60 threads: 45 for search, 15 for analysis to balance load
    micromamba run -n fungal_taxonomy orthofinder \
        -f "$MY_ORTHO_DIR" \
        -t 45 \
        -a 15 \
        -S diamond \
        -M msa

    # ---------------------------------------------------------
    # PART 3: PARALLEL SNIPPY
    # ---------------------------------------------------------
    echo "🧬 Running Parallel Snippy ($SNIPPY_CONCURRENT_JOBS concurrent jobs)..."
    
    JOB_COUNT=0
    while read -r REF_PATH; do
        # Skip self-mapping
        if [[ "$REF_PATH" == *"${ID}_final_polished.fasta"* ]]; then continue; fi

        REF_NAME=$(basename "$REF_PATH" .fasta)
        OUT_DIR="${MY_SNIPPY_DIR}/${REF_NAME}_vs_${ID}"
        
        # Launch in background
        run_snippy "$REF_NAME" "$REF_PATH" "$ID" "$SAMPLE_GENOME" "$OUT_DIR" "$SNIPPY_THREADS_PER_JOB" &
        
        # Concurrency Control
        ((JOB_COUNT++))
        if [[ $JOB_COUNT -ge $SNIPPY_CONCURRENT_JOBS ]]; then
            wait -n # Wait for at least one job to finish before starting next
            ((JOB_COUNT--))
        fi
        
    done < "$TOP10_FILE"
    
    # Wait for remaining background jobs for this sample to finish
    wait
    echo "✅ Snippy processing for $ID complete."

done