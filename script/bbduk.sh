#!/bin/bash
#SBATCH --job-name=bbduk_pipeline
#SBATCH --output=./log/bbduk_%j.out
#SBATCH --error=./log/bbduk_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=164G
#SBATCH --cpus-per-task=64

# Ensure log directories exist
mkdir -p log result/bbduk result/bowtie2 result/k2

# Loop through all _1.fq.gz files
for i1 in result/fastp/*_1.fq.gz; do
    sample=$(basename "$i1" | cut -d "_" -f1)
    i2=${i1/_1.fq.gz/_2.fq.gz}

    echo "Processing sample: $sample"

    # --- Step 1: BBDuk quality filtering ---
    micromamba run -n bbduk bbduk.sh \
        in1=$i1 \
        in2=$i2 \
        out1=result/bbduk/${sample}_1.fq.gz \
        out2=result/bbduk/${sample}_2.fq.gz \
        outm1=result/bbduk/removed_${sample}_1.fq.gz \
        outm2=result/bbduk/removed_${sample}_2.fq.gz \
        entropy=0.6 \
        entropywindow=50 \
        entropyk=5 \
        threads=64

    # --- Step 2: Remove human reads with Bowtie2 ---
    micromamba run -n bowtie2 bowtie2 \
        --threads 64 \
        -x /mnt/10T2/huyha/db/bowtie2_db/hg38_index \
        -1 result/bbduk/${sample}_1.fq.gz \
        -2 result/bbduk/${sample}_2.fq.gz \
        --un-conc-gz result/bowtie2/nohuman.${sample}.fq.gz \
        -S result/bowtie2/nohuman.${sample}.sam &> result/bowtie2/${sample}_bowtie2.log

    # The --un-conc-gz output generates two files:
    # result/bowtie2/nohuman.${sample}.1.fq.gz
    # result/bowtie2/nohuman.${sample}.2.fq.gz

    # --- Step 3: Taxonomic classification with Kraken2 ---
    micromamba run -n bracken kraken2 \
        --db /mnt/10T2/sepsis/database/k2_index_pluspf \
        --paired result/bowtie2/nohuman.${sample}.1.fq.gz result/bowtie2/nohuman.${sample}.2.fq.gz \
        --threads 64 \
        --report result/k2/${sample}.report.txt \
        --output result/k2/${sample}.kraken.txt \
        --minimum-base-quality 20 \
        --gzip-compressed \
        --confidence 0.1

    # --- Step 4: Extract reads of interest from Kraken2 report ---
    micromamba run -n bracken python extract_kraken_reads.py \
        -k result/k2/${sample}.kraken.txt \
        -s result/bowtie2/nohuman.${sample}.1.fq.gz \
        -s2 result/bowtie2/nohuman.${sample}.2.fq.gz \
        -o result/k2/clean.${sample}_1.fq.gz \
        -o2 result/k2/clean.${sample}_2.fq.gz \
        -t 5073

    echo "Finished sample: $sample"
done
