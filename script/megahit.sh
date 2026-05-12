#!/bin/bash
#SBATCH --job-name=megahit
#SBATCH --output=./log/megahit_%j.out
#SBATCH --error=./log/megahit_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=164G
#SBATCH --cpus-per-task=20

# Create necessary directories
mkdir -p log result/megahit_2

# Loop through all paired-end read sets
for i1 in result/fastp/*_1.fq.gz; do
    # Adjust this pattern if your filenames differ
    sample=$(basename "$i1" | cut -d "_" -f1)
    i2=${i1/_1.fq.gz/_2.fq.gz}

    outdir="result/megahit_2/${sample}_assembly"

    echo "Running MEGAHIT for sample: $sample"

    micromamba run -n megahit megahit \
        -1 result/k2/clean.${sample}_1.fq.gz \
        -2 result/k2/clean.${sample}_2.fq.gz \
        -o "$outdir" \
        --num-cpu-threads 20 \
        --memory 164000000000 \
        --min-contig-len 500 &> result/megahit_2/${sample}.megahit.log \
        --k-list 21,33,55,77,99,127

    echo "Finished sample: $sample"
done
