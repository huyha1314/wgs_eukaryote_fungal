#!/bin/bash

source config.sh

set -euo pipefail

# --- Configuration ---
THREADS=${THREADS:-20} # Dynamically use resources
BASE_DIR="${BASE_DIR}"
OUTDIR="${BASE_DIR}/result/busco_assembly"
DOWNLOAD_DIR="${BASE_DIR}/busco_downloads"
ASM_DIR="/worker_data2/huyha/precisiongene/suran_wgs_jul13/WGS_pipeline/results/assembly"

mkdir -p "$OUTDIR" "$DOWNLOAD_DIR"
cd "$BASE_DIR"

# --- Run Loop ---
for asm_dir in ${ASM_DIR}/*_assembly; do
    sample=$(basename "$asm_dir" _assembly)
    IN="${asm_dir}/final.contigs.fa"
    
    if [[ ! -s "$IN" ]]; then
        echo "Skipping: $IN (File missing or empty)" >&2
        continue
    fi

    NAME="assembly_${sample}_busco"
    
    # Run BUSCO
    # Added --quiet to keep logs clean for multiple samples
    pixi run -e assess busco -i "$IN" \
          -o "$NAME" \
          --auto-lineage-euk \
          -m genome \
          -c "$THREADS" \
          --out_path "$OUTDIR" \
          -f --quiet

    echo "Finished sample $sample"
done

