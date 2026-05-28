#!/bin/bash
set -e
echo "Starting Database Download Process..."

mkdir -p databases
cd databases

# 1. Kraken2 standard database
echo "Downloading Kraken2 standard database..."
if [ ! -d "kraken2_db" ]; then
    mkdir -p kraken2_db
    # Downloading the minikraken db as a lightweight substitute for reproducibility
    wget -qO- https://genome-idx.s3.amazonaws.com/kraken/k2_standard_08gb_20231009.tar.gz | tar xz -C kraken2_db
else
    echo "Kraken2 DB already exists."
fi

# 2. Pilon
echo "Downloading Pilon..."
if [ ! -f "pilon.jar" ]; then
    wget -qO pilon.jar https://github.com/broadinstitute/pilon/releases/download/v1.24/pilon-1.24.jar
fi

# 3. KrakenTools
echo "Downloading KrakenTools..."
if [ ! -d "KrakenTools" ]; then
    git clone https://github.com/jenniferlu717/KrakenTools.git
fi

# 4. Funannotate Database setup
echo "Setting up Funannotate databases..."
# Note: For full reproducible runs, funannotate requires significant db setup.
# Uncomment the line below if funannotate is strictly needed and the network is fast.
# pixi run -e annotate funannotate setup -d . -b eukarya

echo "Database downloads complete. They are available in the 'databases' directory."
