#!/bin/bash
#SBATCH --job-name=bigscape64
#SBATCH --output=./log/bigscape_%j.out
#SBATCH --error=./log/bigscape_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=256G
#SBATCH --cpus-per-task=48

for i in 62 63 64; do
micromamba run -n bigscape bigscape cluster \
  -i result/funannotate/trim.$i/predict_out/antimash/gb \
  -o result/bigscape_$i \
  -p /mnt/10T2/huyha/db/Pfam-A.hmm \
  -m 3.1 \
  -c 48 \
  --gcf-cutoffs 0.3,0.4,0.5 \
  --include-singletons \
  --exclude-gbk "final" \
  --verbose
  done 