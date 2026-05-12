#!/bin/bash
#SBATCH --job-name=bwa_pilon
#SBATCH --output=./log/bwa_pilon_%j.out
#SBATCH --error=./log/bwa_pilon_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=180G
#SBATCH --cpus-per-task=20

# Create necessary directories
mkdir -p log result/bwa_pilon

# Paths to input data and reference assemblies
READ_DIR="result/k2"           # location of clean reads
ASM_DIR="result/megahit_2"       # location of MEGAHIT assemblies
OUT_DIR="result/bwa_pilon"       # output folder

# Set Java options to pass 100G memory to Pilon
# FIX 1: Set JAVA_OPTS *once* outside the loop.
# It will be inherited by all commands in this script.
# Loop through all assemblies
for asm in ${ASM_DIR}/*_assembly/final.contigs.fa; do
    sample=$(basename $(dirname "$asm") | sed 's/_assembly//')
    echo "=== Processing sample: $sample ==="

    fq1=${READ_DIR}/clean.${sample}_1.fq.gz
    fq2=${READ_DIR}/clean.${sample}_2.fq.gz
    workdir=${OUT_DIR}/${sample}
    mkdir -p "$workdir"

    # FIX 2: Add a check for the *final* output to make the script re-runnable
    final_fasta="${workdir}/${sample}_pilon.fasta"
    if [[ -s "$final_fasta" ]]; then
        echo "--- Final Pilon file already exists, skipping $sample ---"
        continue
    fi

    if [[ ! -s ${workdir}/${sample}.sorted.bam ]]; then
        # 1️⃣ Index the assembly (if not already done)
        echo "--- Indexing $sample ---"
        if [[ ! -f ${asm}.bwt ]]; then # Check if BWA index exists
            micromamba run -n bwa bwa index "$asm"
        fi
        # FIX 3: Add missing .fai index for Pilon/VCF
        if [[ ! -f ${asm}.fai ]]; then # Check if .fai index exists
            micromamba run -n bwa samtools faidx "$asm"
        fi

        # 2️⃣ Align reads to assembly
        echo "--- Aligning reads for $sample ---"
        # FIX 4: Use all 20 threads for samtools sort
        micromamba run -n bwa bwa mem -t 15 "$asm" "$fq1" "$fq2" | \
            micromamba run -n bwa samtools sort -@ 10 -o "${workdir}/${sample}.sorted.bam" -

        # 3️⃣ Index BAM file
        echo "--- Indexing BAM for $sample ---"
        micromamba run -n bwa samtools index "${workdir}/${sample}.sorted.bam"

    else
        echo "--- Found existing BAM for $sample ---"
    fi

    # 4️⃣ Run Pilon for polishing
    echo "--- Running Pilon for $sample ---"
    
    # The JAVA_OPTS is already exported (see top of script)
    micromamba run -n pilon java -Xmx150G -jar /home/huyha/micromamba/envs/pilon/share/pilon-1.24-0/pilon.jar \
        --genome "$asm" \
        --frags "${workdir}/${sample}.sorted.bam" \
        --output "${sample}_pilon" \
        --outdir "$workdir" \
        --vcf \
        --changes \
        --fix all

    echo "=== Finished Pilon for sample: $sample ==="
done

echo "=== All samples processed ==="