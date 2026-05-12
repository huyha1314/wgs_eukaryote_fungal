#!/bin/bash
#SBATCH --job-name=post_sspace_pilon
#SBATCH --output=./log/pilon_round2_%j.out
#SBATCH --error=./log/pilon_round2_%j.err
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=40
#SBATCH --mem=250G

# Directories
BASE_DIR="/mnt/10T2/huyha/precisiongene/wgs_pen/result"
SSPACE_DIR="${BASE_DIR}/sspaces"
OUT_DIR="${BASE_DIR}/final_polished"
# Use the unzipped reads created during the SSPACE step
READ_DIR="${SSPACE_DIR}" 

mkdir -p "$OUT_DIR"

for i in 62 63 64; do
    echo "=== Round 2 Polishing for Sample $i ==="
    
    # Define Paths
    # SSPACE output file name usually follows the -b prefix you set
    SCAFFOLD_IN="${SSPACE_DIR}/run_${i}/scaffold_${i}.final.scaffolds.fasta"
    WORK_DIR="${OUT_DIR}/${i}"
    mkdir -p "$WORK_DIR"
    
    # 1️⃣ Index the NEW Scaffolds
    echo "--- Indexing Scaffolds for $i ---"
    micromamba run -n bwa bwa index "$SCAFFOLD_IN"
    micromamba run -n bwa samtools faidx "$SCAFFOLD_IN"

    # 2️⃣ Align reads to Scaffolds 
    # (Mapping across N-gaps is key for gap filling!)
    echo "--- Aligning reads to scaffolds for $i ---"
    # Using the unzipped files from the SSPACE run_i directory
    FQ1="${SSPACE_DIR}/run_${i}/reads_${i}_R1.fq"
    FQ2="${SSPACE_DIR}/run_${i}/reads_${i}_R2.fq"

    micromamba run -n bwa bwa mem -t $SLURM_CPUS_PER_TASK "$SCAFFOLD_IN" "$FQ1" "$FQ2" | \
        micromamba run -n bwa samtools sort -@ 10 -o "${WORK_DIR}/${i}_scaffold.sorted.bam" -
    
    micromamba run -n bwa samtools index "${WORK_DIR}/${i}_scaffold.sorted.bam"

    # 3️⃣ Run Pilon (Round 2)
    echo "--- Running Pilon Round 2 for $i ---"
    # Note: Use -Xmx to give Java enough room within your SLURM --mem limit
    micromamba run -n pilon java -Xmx200G -jar /home/huyha/micromamba/envs/pilon/share/pilon-1.24-0/pilon.jar \
        --genome "$SCAFFOLD_IN" \
        --frags "${WORK_DIR}/${i}_scaffold.sorted.bam" \
        --output "${i}_final_polished" \
        --outdir "$WORK_DIR" \
        --fix all \
        --changes
    
    echo "=== Finished Round 2 for Sample $i ==="
done