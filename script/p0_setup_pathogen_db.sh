#!/bin/bash
# p0_setup_pathogen_db.sh — Idempotent setup for Fungal Pathogen WGS reference genomes,
# BWA/samtools/picard indexes, custom SnpEff DBs (H99 & JEC21), FungAMR, AFRbase,
# ChroQueTas, PHI-base v4.19, and curated gene panels.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"

# Resolve absolute path (supports shared DB folder outside project root)
mkdir -p "${PATHOGEN_DB_DIR}"
PATHOGEN_DB_DIR="$(cd "${PATHOGEN_DB_DIR}" && pwd)"
export PATHOGEN_DB_DIR

REF_H99_DIR="${PATHOGEN_DB_DIR}/ref/C_neoformans_H99"
REF_JEC21_DIR="${PATHOGEN_DB_DIR}/ref/C_deneoformans_JEC21"
REF_CGATTII_DIR="${PATHOGEN_DB_DIR}/ref/C_gattii"
FUNGAMR_DIR="${PATHOGEN_DB_DIR}/fungamr"
AFRBASE_DIR="${PATHOGEN_DB_DIR}/afrbase"
CHROQUETAS_DIR="${PATHOGEN_DB_DIR}/ChroQueTas"
PHIBASE_DIR="${PATHOGEN_DB_DIR}/phibase"
SNPEFF_DATA_DIR="${PATHOGEN_DB_DIR}/snpeff_data"

mkdir -p "${REF_H99_DIR}" "${REF_JEC21_DIR}" "${REF_CGATTII_DIR}" \
         "${FUNGAMR_DIR}" "${AFRBASE_DIR}" "${PHIBASE_DIR}" \
         "${SNPEFF_DATA_DIR}" "${PATHOGEN_DB_DIR}/panels" "${PATHOGEN_DB_DIR}/phylo_refs"

echo "=== Pathogen DB target: ${PATHOGEN_DB_DIR} ==="
echo "=== [1/6] Downloading Cryptococcus reference genomes ==="

download_ref() {
    local acc="$1"
    local outdir="$2"
    local include="$3"
    local label="$4"

    if [[ -f "${outdir}/${acc}.fna" && -s "${outdir}/${acc}.fna" ]]; then
        echo "  [SKIP] ${label} (${acc}) already exists."
        return 0
    fi

    echo "  [DL] ${label} (${acc}) -> ${outdir}"
    local tmpdir="${outdir}/_tmp_${acc}"
    rm -rf "${tmpdir}"
    mkdir -p "${tmpdir}"

    pixi run -e pathogen datasets download genome accession "${acc}" \
        --include "${include}" \
        --filename "${tmpdir}/${acc}.zip"

    unzip -oq "${tmpdir}/${acc}.zip" -d "${tmpdir}/unzipped"
    local data_sub="${tmpdir}/unzipped/ncbi_dataset/data/${acc}"

    local fna
    fna="$(ls "${data_sub}"/${acc}_*_genomic.fna 2>/dev/null | head -n 1 || true)"
    if [[ -z "${fna}" ]]; then
        echo "  [ERROR] Genomic FASTA matching ${acc}_*_genomic.fna not found in ${data_sub}" >&2
        return 1
    fi
    cp "${fna}" "${outdir}/${acc}.fna"
    [[ -f "${data_sub}/genomic.gff" ]] && cp "${data_sub}/genomic.gff" "${outdir}/${acc}.gff3"
    [[ -f "${data_sub}/cds_from_genomic.fna" ]] && cp "${data_sub}/cds_from_genomic.fna" "${outdir}/${acc}_cds.fna"
    [[ -f "${data_sub}/protein.faa" ]] && cp "${data_sub}/protein.faa" "${outdir}/${acc}_protein.faa"

    rm -rf "${tmpdir}"
    echo "  [OK] ${label} downloaded."
}

download_ref "GCF_000149245.1" "${REF_H99_DIR}" "genome,gff3,cds,protein" "C. neoformans H99"
download_ref "GCF_000091045.1" "${REF_JEC21_DIR}" "genome,gff3,protein" "C. deneoformans JEC21"
download_ref "GCF_000185945.1" "${REF_CGATTII_DIR}" "genome" "C. gattii WM276"
download_ref "GCF_002954075.1" "${REF_CGATTII_DIR}" "genome" "C. deuterogattii R265"

# Download MATa SXI2a marker (verified NCBI accession DQ096310.1)
MAT_MARKER_DIR="${PATHOGEN_DB_DIR}/ref/mat_markers"
mkdir -p "${MAT_MARKER_DIR}"
SXI2A_FA="${MAT_MARKER_DIR}/SXI2a_DQ096310.1.fna"
if [[ ! -s "${SXI2A_FA}" ]]; then
    echo "  [DL] MATa SXI2a marker (DQ096310.1)..."
    pixi run -e pathogen curl -fsSL \
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=DQ096310.1&rettype=fasta&retmode=text" \
        -o "${SXI2A_FA}"
else
    echo "  [SKIP] MATa SXI2a marker already exists."
fi

# Combined H99 + JEC21 reference for competitive AD-hybrid screening
HYBRID_FA="${PATHOGEN_DB_DIR}/ref/H99_plus_JEC21_hybrid_check.fna"
if [[ ! -s "${HYBRID_FA}" ]]; then
    echo "  [BUILD] Combined H99 + JEC21 hybrid-check FASTA..."
    awk '/^>/{print ">H99__" substr($0,2); next} {print}' "${REF_H99_DIR}/GCF_000149245.1.fna" > "${HYBRID_FA}"
    awk '/^>/{print ">JEC21__" substr($0,2); next} {print}' "${REF_JEC21_DIR}/GCF_000091045.1.fna" >> "${HYBRID_FA}"
fi
if [[ ! -f "${HYBRID_FA}.bwt" ]]; then
    pixi run -e variant-calling bwa index "${HYBRID_FA}"
    pixi run -e variant-calling samtools faidx "${HYBRID_FA}"
fi

echo "=== [2/6] Building BWA/fai/dict indexes & custom SnpEff DBs (H99 & JEC21) ==="
build_ref_and_snpeff() {
    local fa="$1"
    local gff="$2"
    local dict="$3"
    local genome_name="$4"
    local label="$5"

    [[ ! -f "${fa}.bwt" ]] && pixi run -e variant-calling bwa index "${fa}"
    [[ ! -f "${fa}.fai" ]] && pixi run -e variant-calling samtools faidx "${fa}"
    [[ ! -f "${dict}" ]] && pixi run -e variant-calling picard CreateSequenceDictionary -R "${fa}" -O "${dict}"

    local snpeff_cfg="${SNPEFF_DATA_DIR}/snpEff.config"
    mkdir -p "${SNPEFF_DATA_DIR}/${genome_name}" "${SNPEFF_DATA_DIR}/genomes"
    if [[ ! -s "${SNPEFF_DATA_DIR}/${genome_name}/snpEffectPredictor.bin" ]]; then
        echo "  [BUILD] SnpEff database: ${genome_name}..."
        cp "${fa}" "${SNPEFF_DATA_DIR}/genomes/${genome_name}.fa"
        cp "${gff}" "${SNPEFF_DATA_DIR}/${genome_name}/genes.gff"
        if [[ ! -f "${snpeff_cfg}" ]] || ! grep -q "^${genome_name}\.genome" "${snpeff_cfg}"; then
            echo "${genome_name}.genome : ${label}" >> "${snpeff_cfg}"
        fi
        pixi run -e variant-calling snpEff build \
            -c "${snpeff_cfg}" \
            -dataDir "${SNPEFF_DATA_DIR}" \
            -gff3 -noCheckCds -noCheckProtein -v "${genome_name}"
        echo "  [OK] SnpEff DB built: ${genome_name}"
    else
        echo "  [SKIP] SnpEff DB ${genome_name} already exists."
    fi
}

build_ref_and_snpeff \
    "${REF_H99_DIR}/GCF_000149245.1.fna" \
    "${REF_H99_DIR}/GCF_000149245.1.gff3" \
    "${REF_H99_DIR}/GCF_000149245.1.dict" \
    "C_neoformans_H99" \
    "Cryptococcus neoformans var. grubii H99 (GCF_000149245.1)"

build_ref_and_snpeff \
    "${REF_JEC21_DIR}/GCF_000091045.1.fna" \
    "${REF_JEC21_DIR}/GCF_000091045.1.gff3" \
    "${REF_JEC21_DIR}/GCF_000091045.1.dict" \
    "C_deneoformans_JEC21" \
    "Cryptococcus deneoformans JEC21 (GCF_000091045.1)"

echo "=== [3/6] Downloading FungAMR database (Landrylab/FungAMR) ==="
FUNGAMR_BASE="https://raw.githubusercontent.com/Landrylab/FungAMR/main"
for fname in FungAMR_070425.tsv drugs_class.csv genes_class.csv species_class.csv; do
    if [[ ! -s "${FUNGAMR_DIR}/${fname}" ]]; then
        echo "  [DL] ${fname}..."
        pixi run -e pathogen curl -fsSL "${FUNGAMR_BASE}/${fname}" -o "${FUNGAMR_DIR}/${fname}"
    else
        echo "  [SKIP] ${fname} already exists."
    fi
done

echo "=== [4/6] Cloning AFRbase & ChroQueTas ==="
if [[ ! -d "${AFRBASE_DIR}/.git" && ! -f "${AFRBASE_DIR}/afrbase_version2_updated.sql" ]]; then
    echo "  [CLONE] mkubiophysics/AFRbase -> ${AFRBASE_DIR}"
    rm -rf "${AFRBASE_DIR}"
    git clone --depth 1 https://github.com/mkubiophysics/AFRbase.git "${AFRBASE_DIR}"
else
    echo "  [SKIP] AFRbase already present."
fi

if [[ ! -d "${CHROQUETAS_DIR}/.git" ]]; then
    echo "  [CLONE] nmquijada/ChroQueTas -> ${CHROQUETAS_DIR}"
    rm -rf "${CHROQUETAS_DIR}"
    git clone --depth 1 https://github.com/nmquijada/ChroQueTas.git "${CHROQUETAS_DIR}"
else
    echo "  [SKIP] ChroQueTas already present."
fi

echo "=== [5/6] Downloading & indexing PHI-base v4.19 ==="
PHIBASE_BASE="https://raw.githubusercontent.com/PHI-base/data/master/releases"
PHI_FAS="phi-base_v4-19_2026-11-23.fas"
PHI_CSV="phi-base_v4-19_2026-03-25.csv"
for fname in "${PHI_FAS}" "${PHI_CSV}"; do
    if [[ ! -s "${PHIBASE_DIR}/${fname}" ]]; then
        echo "  [DL] ${fname}..."
        pixi run -e pathogen curl -fsSL "${PHIBASE_BASE}/${fname}" -o "${PHIBASE_DIR}/${fname}"
    else
        echo "  [SKIP] ${fname} already exists."
    fi
done
if [[ ! -s "${PHIBASE_DIR}/phi-base_v4-19.dmnd" ]]; then
    pixi run -e pathogen diamond makedb \
        --in "${PHIBASE_DIR}/${PHI_FAS}" \
        -d "${PHIBASE_DIR}/phi-base_v4-19"
else
    echo "  [SKIP] phi-base_v4-19.dmnd already exists."
fi

echo "=== [6/6] Building curated AFR, virulence & MLST/MAT panels ==="
pixi run -e pathogen python "${SCRIPT_DIR}/p0_build_panels.py"

echo "=== Pathogen DB setup complete: ${PATHOGEN_DB_DIR} ==="
