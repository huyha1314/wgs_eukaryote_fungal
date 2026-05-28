#!/bin/bash
# Pipeline Configuration File

# Project Base Directory (Assumes script is run from project root)
export BASE_DIR="."
export RESULT_DIR="${BASE_DIR}/result"
export LOG_DIR="${BASE_DIR}/log"

# Resources
export THREADS=20
export MAX_MEMORY="150G"

# Databases & Tools
export DB_DIR="${BASE_DIR}/databases"

# Taxonomic & Alignment DBs
export K2_DB="${DB_DIR}/k2_index_pluspf"
export BOWTIE2_DB="${DB_DIR}/bowtie2_db/hg38_index"

# Annotation DBs
export FUNANNOTATE_DB="${DB_DIR}"
export EGGNOG_DATA_DIR="${DB_DIR}/eggnog_db"
export PFAM_DB="${DB_DIR}/Pfam-A.hmm"
export PROTEIN_EVI="${DB_DIR}/protein_evidence/proteins_nr.fasta"

# External Tools & Jars
export PILON_JAR="${DB_DIR}/pilon.jar"
export KRAKEN_TOOLS="${DB_DIR}/KrakenTools"
export INTERPRO_DIR="${DB_DIR}/interpro/interproscan-5.75-106.0"
export GENEMARK_PATH="${DB_DIR}/GeneMark-ETP/bin"
export SIGNALP_PATH="${DB_DIR}/signalp-5.0b/bin"
export TRINITYHOME="${DB_DIR}/Trinity"

# Update PATH for externally installed tools
export PATH="${PATH}:${GENEMARK_PATH}/gmes:${SIGNALP_PATH}"
