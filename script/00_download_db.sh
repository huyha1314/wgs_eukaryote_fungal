#!/bin/bash
source config.sh
set -e
echo "Starting Database Download Process..."

mkdir -p ${DB_DIR}

# 1. Kraken2 standard database
echo "Downloading Kraken2 standard database..."
if [ ! -d "${DB_DIR}/kraken2" ]; then
    mkdir -p "${DB_DIR}/kraken2"
    # Downloading the minikraken db as a lightweight substitute for reproducibility
    wget -qO- https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20231009.tar.gz | tar xz -C "${DB_DIR}/kraken2"
else
    echo "Kraken2 DB already exists."
fi

# 2. Pilon
echo "Downloading Pilon..."
if [ ! -f "${DB_DIR}/pilon.jar" ]; then
    wget -qO "${DB_DIR}/pilon.jar" https://github.com/broadinstitute/pilon/releases/download/v1.24/pilon-1.24.jar
fi

# 3. KrakenTools
echo "Downloading KrakenTools..."
if [ ! -d "${DB_DIR}/KrakenTools" ]; then
    git clone https://github.com/jenniferlu717/KrakenTools.git "${DB_DIR}/KrakenTools"
fi

# 4. Funannotate Database setup
echo "Setting up Funannotate databases..."
# Note: For full reproducible runs, funannotate requires significant db setup.
# Uncomment the line below if funannotate is strictly needed and the network is fast.
pixi run -e annotate funannotate setup -d "${DB_DIR}" -w -f -b eukaryota

echo "Database downloads complete. They are available in the '${DB_DIR}' directory."
