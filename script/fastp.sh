#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --output=./log/fastp.%j.out
#SBATCH --error=./log/fastp.%j.err
#SBATCH --ntasks=1         # Number of tasks
#SBATCH --mem=124G           # Memory per node
#SBATCH --cpus-per-task=48
# Create or clear the output command file
> fastp.txt

# Loop over all forward reads (assuming *_1.fq.gz naming)
for i1 in data/*_1.fq.gz; do
    # Define reverse pair
    i2=${i1/_1.fq.gz/_2.fq.gz}

    # Extract sample name 
    sample=$(basename "$i1" | cut -d "_" -f3)

    # Write command to fastp.txt
    echo "micromamba run -n quantify fastp \
        -i \"$i1\" -I \"$i2\" \
        -o result/fastp/trim.${sample}_1.fq.gz \
        -O result/fastp/trim.${sample}_2.fq.gz \
        --trim_front1 8 --trim_front2 8 \
        --length_required 50 \
        --qualified_quality_phred 25 \
        --thread 16 \
        --html result/multiqc/${sample}.report.html \
        --json result/multiqc/${sample}.report.json" >> fastp.txt
done

# Run all commands in parallel (3 jobs at a time)
cat fastp.txt | parallel -j 3
