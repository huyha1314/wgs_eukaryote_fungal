#!/bin/bash
#SBATCH --job-name=fastp
#SBATCH --output=./log/fastp.%j.out
#SBATCH --error=./log/fastp.%j.err
#SBATCH --ntasks=1
#SBATCH --mem=64G
#SBATCH --cpus-per-task=32

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${THREADS:-32}"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/fastp" "${RESULT_DIR}/multiqc"

found=0
for i1 in data/*_1.fq.gz; do
    [[ -e "$i1" ]] || continue
    found=1
    i2="${i1/_1.fq.gz/_2.fq.gz}"
    if [[ ! -s "$i2" ]]; then
        echo "[ERROR] Missing paired R2 file for $i1: $i2" >&2
        exit 1
    fi

    sample="$(basename "$i1" _1.fq.gz)"
    out1="${RESULT_DIR}/fastp/${sample}_1.fq.gz"
    out2="${RESULT_DIR}/fastp/${sample}_2.fq.gz"
    html="${RESULT_DIR}/multiqc/${sample}.fastp.html"
    json="${RESULT_DIR}/multiqc/${sample}.fastp.json"

    if [[ -s "$out1" && -s "$out2" && -s "$json" ]]; then
        echo "[SKIP] fastp already completed for sample: ${sample}"
    else
        echo "[RUN] fastp for sample: ${sample} (threads=${THREADS_USE})"
        pixi run -e qc fastp \
            -i "$i1" -I "$i2" \
            -o "$out1" -O "$out2" \
            --detect_adapter_for_pe \
            --trim_front1 8 --trim_front2 8 \
            --length_required 50 \
            --qualified_quality_phred 25 \
            --cut_right --cut_right_mean_quality 20 \
            --thread "${THREADS_USE}" \
            --html "$html" \
            --json "$json" 2>&1 | tee "${LOG_DIR}/${sample}_fastp.log"
    fi

    echo "[DONE] fastp sample: ${sample}"
done

if [[ "$found" -eq 0 ]]; then
    echo "[ERROR] No *_1.fq.gz files found in data/" >&2
    exit 1
fi
