#!/bin/bash
#SBATCH --job-name=busco_v12
#SBATCH --output=./log/busco.%j.out
#SBATCH --error=./log/busco.%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=36    # Increased to match THREADS variable
#SBATCH --mem=128G            # Rounded for better alignment

set -euo pipefail

# --- Configuration ---
LINEAGE="eurotiales_odb12"
THREADS=${SLURM_CPUS_PER_TASK} # Dynamically use SBATCH resources
BASE_DIR="/mnt/10T2/huyha/precisiongene/wgs_pen"
OUTDIR="${BASE_DIR}/result/busco_pilon_polish_final"
DOWNLOAD_DIR="${BASE_DIR}/busco_downloads"

mkdir -p "$OUTDIR" "$DOWNLOAD_DIR"
cd "$BASE_DIR"

# --- Run Loop ---
for id in 62 63 64; do
    IN="/mnt/10T2/huyha/precisiongene/wgs_pen/result/final_polished/${id}/${id}_final_polished.fasta"
    
    if [[ ! -s "$IN" ]]; then
        echo "⚠️ Skipping: $IN (File missing or empty)" >&2
        continue
    fi

    NAME="sspace_${id}_v12"
    
    # Run BUSCO
    # Added --quiet to keep logs clean for multiple samples
    micromamba run -n busco busco -i "$IN" \
          -o "$NAME" \
          -l "$LINEAGE" \
          -m genome \
          -c "$THREADS" \
          --out_path "$OUTDIR" \
          -f --quiet

    echo "✅ Finished ID $id"
done

# --- Final Step: Generate Comparative Plot ---
echo "📊 Generating summary plot..."
generate_plot.py -wd "$OUTDIR"