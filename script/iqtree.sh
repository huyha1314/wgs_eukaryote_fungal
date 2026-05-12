#!/bin/bash
#SBATCH --job-name=SNP_Tree_Only
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=80
#SBATCH --mem=400G
#SBATCH --output=./log/tree_generation_%j.out

# --- CONFIGURATION ---
IQTREE_THREADS=80
BASE_DIR="/mnt/10T2/huyha/precisiongene/wgs_pen"
SNIPPY_ROOT="${BASE_DIR}/result/snp"
POLISHED_DIR="${BASE_DIR}/result/final_polished"

# Ensure log directory exists
mkdir -p ./log

# --- MAIN LOOP FOR SAMPLES 62, 63, 64 ---
for ID in 62 63 64; do
    echo "========================================================"
    echo "🌲 GENERATING PHYLOGENETIC TREE FOR SAMPLE $ID"
    echo "========================================================"

    MY_SNIPPY_DIR="${SNIPPY_ROOT}/${ID}"
    SAMPLE_GENOME="${POLISHED_DIR}/${ID}/${ID}_final_polished.fasta"

    # Check if the directory exists before proceeding
    if [ ! -d "$MY_SNIPPY_DIR" ]; then
        echo "⚠️  Directory $MY_SNIPPY_DIR not found. Skipping..."
        continue
    fi

    cd "$MY_SNIPPY_DIR" || exit

    # 1. MERGE: Create Core SNP Alignment
    # We use all folders ending in _vs_$ID
    echo "📂 Step 1: Merging SNPs with snippy-core..."
    micromamba run -n fungal_taxonomy snippy-core \
        --prefix "core_${ID}" \
        --ref "$SAMPLE_GENOME" \
        ./*_vs_${ID}

    # 2. FILTER: Extract only the SNP sites (Optional but recommended for speed)
    # This creates core_${ID}.snp_sites.aln
    echo "✂️  Step 2: Extracting informative SNP sites..."
    micromamba run -n fungal_taxonomy snp-sites \
        -o "core_${ID}.snp_sites.aln" \
        "core_${ID}.aln"

    # 3. BUILD: IQ-TREE Maximum Likelihood
    # -m GTR+ASC: Accounts for using only SNP sites (Ascertainment Bias Correction)
    # -bb 1000: Ultrafast bootstrap support
    echo "🌳 Step 3: Running IQ-TREE (ML Tree)..."
    micromamba run -n fungal_taxonomy iqtree \
        -s "core_${ID}.snp_sites.aln" \
        -m GTR+ASC \
        -bb 1000 \
        -nt "$IQTREE_THREADS" \
        --prefix "tree_${ID}" \
        -redo # Overwrite if previous partial run exists

    echo "✅ SUCCESS: Tree for $ID generated."
    echo "   File: ${MY_SNIPPY_DIR}/tree_${ID}.treefile"
    
    cd "$BASE_DIR" || exit
done

echo "Done. All trees are ready for visualization."