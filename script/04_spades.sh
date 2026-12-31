#!/bin/bash
# 04_spades.sh — Single-isolate de novo assembly with SPAdes (--isolate)
# Standard for fungal pathogen WGS (TheiaEuk / MycoSNP style)
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/spades"

THREADS_USE="${THREADS:-32}"
MEM_GB="${MAX_MEMORY%G}"

shopt -s nullglob
reads=( "${RESULT_DIR}/clean_fungal"/*_1.fq.gz )
if [[ ${#reads[@]} -eq 0 ]]; then
    echo "ERROR: No clean fungal R1 reads found in ${RESULT_DIR}/clean_fungal/" >&2
    exit 1
fi

for r1 in "${reads[@]}"; do
    sample="$(basename "${r1}" _1.fq.gz)"
    r2="${r1/_1.fq.gz/_2.fq.gz}"
    outdir="${RESULT_DIR}/spades/${sample}"

    if [[ -s "${outdir}/contigs.fasta" ]]; then
        echo "[SKIP] SPAdes already completed for ${sample}"
        continue
    fi

    echo "=== [SPAdes --isolate] Assembling sample: ${sample} ==="
    pixi run -e assembly spades.py \
        --isolate \
        -1 "${r1}" -2 "${r2}" \
        -o "${outdir}" \
        -t "${THREADS_USE}" \
        -m "${MEM_GB}"

    echo "[OK] SPAdes assembly complete for ${sample} -> ${outdir}/contigs.fasta"
done
