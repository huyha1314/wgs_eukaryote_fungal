#!/bin/bash
#SBATCH --job-name=64_kofamscan
#SBATCH --output=./log/kofam_%j.out
#SBATCH --error=./log/kofam_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=64G
#SBATCH --cpus-per-task=16

source config.sh

# 1. Input/Output Setup
# Change this to your actual protein fasta file from Funannotate
i=64
INPUT_FASTA="result/funannotate/trim.$i/predict_out/annotate_misc/genome.proteins.fasta"
OUTPUT_DIR="result/kofamscan_$i"
mkdir -p $OUTPUT_DIR

# 2. Database Paths (Update these if you downloaded them elsewhere!)
DB_DIR="${DB_DIR}"
PROFILE="$DB_DIR/profiles"
KO_LIST="$DB_DIR/ko_list"

# 3. Run KofamScan
echo "Starting KofamScan on $INPUT_FASTA"

pixi run -e annotate exec_annotation \
  -o $OUTPUT_DIR/kofam_mapper.txt \
  --cpu 16 \
  --profile $PROFILE \
  --ko-list $KO_LIST \
  --format mapper \
  --tmp-dir ./tmp_kofam \
  --report-unannotated \
  $INPUT_FASTA

echo "Done. Results are in $OUTPUT_DIR/kofam_mapper.txt"