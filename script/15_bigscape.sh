#!/bin/bash
#SBATCH --job-name=bigscape64
#SBATCH --output=./log/bigscape_%j.out
#SBATCH --error=./log/bigscape_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=256G
#SBATCH --cpus-per-task=48

source config.sh

for i in 62 63 64; do
pixi run -e downstream bigscape cluster \
  -i result/funannotate/trim.$i/predict_out/antimash/gb \
  -o result/bigscape_$i \
  -p ${PFAM_DB} \
  -m 3.1 \
  -c 48 \
  --gcf-cutoffs 0.3,0.4,0.5 \
  --include-singletons \
  --exclude-gbk "final" \
  --verbose
  done 