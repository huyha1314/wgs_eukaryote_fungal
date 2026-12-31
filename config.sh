#!/bin/bash
# Pipeline Configuration File — Universal Eukaryotic / Fungal Pathogen WGS

# Project Base Directory (Assumes script is run from project root)
export BASE_DIR="${BASE_DIR:-.}"
export RESULT_DIR="${RESULT_DIR:-${BASE_DIR}/result}"
export LOG_DIR="${LOG_DIR:-${BASE_DIR}/log}"

# Resources
export THREADS="${THREADS:-32}"
export MAX_MEMORY="${MAX_MEMORY:-150G}"

# Sample Naming Convention:
# Raw reads in data/ follow <prefix>_1.fq.gz / <prefix>_2.fq.gz
# Default sample ID is the full filename prefix before _1.fq.gz (e.g., SAMPLE01)
export SAMPLE_MODE="${SAMPLE_MODE:-full}"

# Shared Databases Root (override via environment variable or edit here)
export DB_DIR="${DB_DIR:-/worker_data1/huyha/db}"

# Taxonomic & Alignment DBs
export K2_DB="${K2_DB:-${DB_DIR}/kraken2}"
export BOWTIE2_DB="${BOWTIE2_DB:-${DB_DIR}/bowtie2_indexes/GRCh38_noalt_as/GRCh38_noalt_as}"

# Annotation DBs
export FUNANNOTATE_DB="${FUNANNOTATE_DB:-${DB_DIR}}"
export EGGNOG_DATA_DIR="${EGGNOG_DATA_DIR:-${DB_DIR}/eggnog}"
export PFAM_DB="${PFAM_DB:-${DB_DIR}/Pfam-A.hmm}"
export KOFAM_PROFILES="${KOFAM_PROFILES:-${DB_DIR}/kofam/profiles}"
export KOFAM_KOLIST="${KOFAM_KOLIST:-${DB_DIR}/kofam/ko_list}"
export PROTEIN_EVI="${PROTEIN_EVI:-${DB_DIR}/protein_evidence/proteins_nr.fasta}"

# External Tools & Jars
export PILON_JAR="${PILON_JAR:-${DB_DIR}/pilon.jar}"
export KRAKEN_TOOLS="${KRAKEN_TOOLS:-${DB_DIR}/KrakenTools}"
export INTERPRO_DIR="${INTERPRO_DIR:-${DB_DIR}/interpro/interproscan-5.75-106.0}"
export GENEMARK_PATH="${GENEMARK_PATH:-${DB_DIR}/GeneMark-ETP/bin}"
export SIGNALP_PATH="${SIGNALP_PATH:-${DB_DIR}/signalp-5.0b/bin}"
export TRINITYHOME="${TRINITYHOME:-${DB_DIR}/Trinity}"

# Update PATH for externally installed tools (only if directories exist)
[[ -d "${GENEMARK_PATH}/gmes" ]] && export PATH="${PATH}:${GENEMARK_PATH}/gmes"
[[ -d "${SIGNALP_PATH}" ]] && export PATH="${PATH}:${SIGNALP_PATH}"

# Pathogen WGS Mode Configuration
export PIPELINE_MODE="${PIPELINE_MODE:-pathogen}"
export TARGET_TAXON="${TARGET_TAXON:-Cryptococcus neoformans}"
# Leave empty so 02_bbduk.sh keeps all non-human fungal reads unless user explicitly filters by taxid
export EXTRACT_TAXID="${EXTRACT_TAXID:-}"
export BUSCO_LINEAGE="${BUSCO_LINEAGE:-basidiomycota_odb10}"

# Shared Pathogen Database Directory (reusable across projects on any server)
export PATHOGEN_DB_DIR="${PATHOGEN_DB_DIR:-${DB_DIR}/db_pathogen}"
export REF_H99_DIR="${PATHOGEN_DB_DIR}/ref/C_neoformans_H99"
export REF_JEC21_DIR="${PATHOGEN_DB_DIR}/ref/C_deneoformans_JEC21"
export REF_CGATTII_DIR="${PATHOGEN_DB_DIR}/ref/C_gattii"
export FUNGAMR_DIR="${PATHOGEN_DB_DIR}/fungamr"
export AFRBASE_DIR="${PATHOGEN_DB_DIR}/afrbase"
export CHROQUETAS_DIR="${PATHOGEN_DB_DIR}/ChroQueTas"
export PHIBASE_DIR="${PATHOGEN_DB_DIR}/phibase"
export SNPEFF_DATA_DIR="${PATHOGEN_DB_DIR}/snpeff_data"
