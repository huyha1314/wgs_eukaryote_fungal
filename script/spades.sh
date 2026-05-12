#!/bin/bash
#SBATCH --job-name=spades
#SBATCH --output=./log/spades_%j.out
#SBATCH --error=./log/spades_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=164G
#SBATCH --cpus-per-task=20

mkdir -p log result/spades

for i1 in result/fastp/*_1.fq.gz; do
    # Adjust this if your filenames differ (e.g., sample_1.fq.gz or sample_R1.fq.gz)
    sample=$(basename "$i1" | cut -d "_" -f1)
    i2=${i1/_1.fq.gz/_2.fq.gz}

    outdir="result/spades_2/${sample}_contig"
    mkdir -p "$outdir"

    echo "Running SPAdes for sample: $sample"

    micromamba run -n spades spades.py --isolate \
        -1 result/k2/clean.${sample}_1.fq.gz \
        -2 result/k2/clean.${sample}_2.fq.gz \
        -o "$outdir" \
        --threads 20 \
        -k 21,33,55,77,99,127 \
        --memory 164 &> result/spades_2/${sample}.spades.log

    echo "Finished sample: $sample"
done
