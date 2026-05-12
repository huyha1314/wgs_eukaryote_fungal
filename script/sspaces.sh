#!/bin/bash
#SBATCH --job-name=sspace_fix
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=60
#SBATCH --mem=240G
#SBATCH --output=./log/sspace_auto_%j.out

BASE_DIR="/mnt/10T2/huyha/precisiongene/wgs_pen/result"
FASTP_DIR="${BASE_DIR}/fastp"
MEGAHIT_DIR="${BASE_DIR}/megahit_2"

for i in 62 63 64; do
    echo "🚀 Starting Sample $i..."

    # 1. Create unique working directory
    WORK_DIR="${BASE_DIR}/sspaces/run_${i}"
    mkdir -p "$WORK_DIR"
    cd "$WORK_DIR"

    # 2. Decompress reads locally (SSPACE needs raw .fq)
    echo "📦 Decompressing reads for $i..."
    gunzip -c "${FASTP_DIR}/trim.${i}_1.fq.gz" > "reads_${i}_R1.fq"
    gunzip -c "${FASTP_DIR}/trim.${i}_2.fq.gz" > "reads_${i}_R2.fq"

    # 3. Prepare and Clean Contig Headers
    echo "🧹 Cleaning headers for final.contigs.fa..."
    cp "${MEGAHIT_DIR}/trim.${i}_assembly/final.contigs.fa" "./contigs_${i}.fa"
    sed -i 's/ .*//' "./contigs_${i}.fa"

    # 4. Create the library file on-the-fly (Ensuring TABS)
    # The printf command ensures a real TAB (\t) is used
    printf "Lib${i}\t${WORK_DIR}/reads_${i}_R1.fq\t${WORK_DIR}/reads_${i}_R2.fq\t350\t0.25\tFR\n" > "lib_${i}.txt"

    # 5. Run SSPACE
    echo "🧬 Running SSPACE for $i..."
    micromamba run -n sspace_basic SSPACE_Basic.pl \
        -l "lib_${i}.txt" \
        -s "contigs_${i}.fa" \
        -x 0 -m 32 -k 5 -a 0.7 -b "scaffold_${i}" \
        -T $SLURM_CPUS_PER_TASK


done