#!/bin/bash
# run_pathogen_pipeline.sh — Reproducible, multi-sample end-to-end master runner
# for Eukaryotic / Fungal Pathogen Whole-Genome Sequencing.
#
# Usage:
#   bash script/run_pathogen_pipeline.sh                # auto-detect all data/*_1.fq.gz
#   bash script/run_pathogen_pipeline.sh SAMPLE01       # run a single sample
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"

# Determine samples to run (explicit arg or auto-detect from data/*_1.fq.gz)
SAMPLES=()
if [[ $# -ge 1 && -n "${1}" ]]; then
    SAMPLES=("$1")
else
    shopt -s nullglob
    for r1 in "${PROJECT_ROOT}/data/"*_1.fq.gz; do
        SAMPLES+=("$(basename "${r1}" _1.fq.gz)")
    done
    shopt -u nullglob
fi

if [[ ${#SAMPLES[@]} -eq 0 ]]; then
    echo "[ERROR] No samples specified and no data/*_1.fq.gz files found." >&2
    exit 1
fi

echo "============================================================"
echo " Fungal Pathogen WGS Pipeline"
echo " Samples (${#SAMPLES[@]}): ${SAMPLES[*]}"
echo " PATHOGEN_DB_DIR: ${PATHOGEN_DB_DIR}"
echo "============================================================"

# Phase 0: Shared Reference DBs & Curated Panel Verification
bash script/p0_setup_pathogen_db.sh

# Phase 1 & 2 (sample-aware shell stages)
bash script/01_fastp.sh
bash script/02_bbduk.sh
bash script/p1_decontaminate_reads.sh
bash script/p2_hybrid_and_mat_check.sh
bash script/04_spades.sh
bash script/p3_polish_qc_mlst.sh
bash script/p3_variant_calling.sh

for SAMPLE in "${SAMPLES[@]}"; do
    echo "------------------------------------------------------------"
    echo " Processing downstream pathogen modules: ${SAMPLE}"
    echo "------------------------------------------------------------"

    # Phases 3 & 4: CNV/SV, Dual-Subgenome AFR & Virulence
    pixi run -e pathogen python script/p4_cnv_and_sv.py "${SAMPLE}"
    pixi run -e pathogen python script/p5_afr_profile.py "${SAMPLE}"
    pixi run -e pathogen python script/p6_virulence_profile.py "${SAMPLE}"

    # Phase 6A: Structural & Functional Annotation (Funannotate + KofamScan + PHI-base)
    bash script/p7_funannotate_kofam.sh "${SAMPLE}"

    # Phase 6B: Core-SNP Phylogenomics
    if [[ -f script/p8_phylogenomics.sh ]]; then
        bash script/p8_phylogenomics.sh "${SAMPLE}"
    fi

    # Phase 7: Master JSON, Figures, Excel Workbook & Standalone Quarto HTML Report
    pixi run -e pathogen python script/p9_build_master_and_report.py "${SAMPLE}"

    REPORT_QMD="result/report/${SAMPLE}_Pathogen_WGS_Report.qmd"
    if [[ ! -f "${REPORT_QMD}" && -f "templates/Pathogen_WGS_Report_template.qmd" ]]; then
        mkdir -p "result/report"
        cp "templates/Pathogen_WGS_Report_template.qmd" "${REPORT_QMD}"
        if [[ -d "templates/header_footer" && ! -d "result/report/header_footer" ]]; then
            cp -r "templates/header_footer" "result/report/header_footer"
        fi
    fi
    if [[ -f "${REPORT_QMD}" ]]; then
        (cd result/report && pixi run -e report quarto render "${SAMPLE}_Pathogen_WGS_Report.qmd")
    fi
done

echo "[COMPLETE] All outputs saved under result/report/"
