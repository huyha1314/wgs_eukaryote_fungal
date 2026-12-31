#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"
source "${PROJECT_ROOT}/config.sh"

# Resolve sample ID from argument or auto-detect from result/subgenomes/*_subA.fasta
SAMPLE="${1:-}"
if [[ -z "${SAMPLE}" ]]; then
    shopt -s nullglob
    for f in result/subgenomes/*_subA.fasta; do
        SAMPLE="$(basename "$f" _subA.fasta)"
        break
    done
    shopt -u nullglob
fi
if [[ -z "${SAMPLE}" ]]; then
    echo "[ERROR] Sample ID not provided and no result/subgenomes/*_subA.fasta found." >&2
    exit 1
fi
export SAMPLE

THREADS="${THREADS:-28}"
REFS_DIR="${PATHOGEN_DB_DIR}/phylo_refs"
OUT_DIR="result/phylogenomics"
mkdir -p "$REFS_DIR" "$OUT_DIR/species_complex_tree" "$OUT_DIR/subA_neoformans_tree" "$OUT_DIR/subD_deneoformans_tree"

# Existing local reference genomes
H99_FNA="${PATHOGEN_DB_DIR}/ref/C_neoformans_H99/GCF_000149245.1.fna"
H99_GFF="${PATHOGEN_DB_DIR}/ref/C_neoformans_H99/GCF_000149245.1.gff3"
JEC21_FNA="${PATHOGEN_DB_DIR}/ref/C_deneoformans_JEC21/GCF_000091045.1.fna"
WM276_FNA="${PATHOGEN_DB_DIR}/ref/C_gattii/GCF_000185945.1.fna"
R265_FNA="${PATHOGEN_DB_DIR}/ref/C_gattii/GCF_002954075.1.fna"

SUBA_FNA="result/subgenomes/${SAMPLE}_subA.fasta"
SUBD_FNA="result/subgenomes/${SAMPLE}_subD.fasta"
SUBA_BAM="result/variant_calling/${SAMPLE}/${SAMPLE}_subA_H99.bam"
SUBD_BAM="result/variant_calling/${SAMPLE}/${SAMPLE}_subD_JEC21.bam"

# 1. Download verified Cryptococcus reference panel (idempotent)
download_ref() {
    local label="$1"
    local acc="$2"
    local lineage="$3"
    local target="${REFS_DIR}/${label}_${acc}.fna"
    if [[ -s "$target" ]]; then
        local sz
        sz=$(stat -c%s "$target")
        if (( sz >= 15000000 )); then
            echo "[SKIP] $label ($acc) already present ($(awk "BEGIN{printf \"%.2f\", $sz/1e6}") MB)"
            return 0
        fi
    fi
    echo "[DL] Downloading $label ($acc, $lineage)..."
    local tmpdir="${REFS_DIR}/_tmp_${acc}"
    rm -rf "$tmpdir"
    mkdir -p "$tmpdir"
    if pixi run -e pathogen datasets download genome accession "$acc" --include genome --filename "${tmpdir}/pkg.zip" >/dev/null 2>&1; then
        unzip -oq "${tmpdir}/pkg.zip" -d "${tmpdir}/ext"
        local fna
        fna=$(find "${tmpdir}/ext" -name "*_genomic.fna" | head -n 1 || true)
        if [[ -n "$fna" && -s "$fna" ]]; then
            local sz
            sz=$(stat -c%s "$fna")
            if (( sz >= 15000000 )); then
                cp "$fna" "$target"
                echo "[OK] $label ($acc): $(awk "BEGIN{printf \"%.2f\", $sz/1e6}") MB"
            else
                echo "[WARN] $label ($acc) too small ($sz bytes), skipping"
            fi
        else
            echo "[WARN] No genomic.fna found for $label ($acc)"
        fi
    else
        echo "[WARN] Failed to download $label ($acc)"
    fi
    rm -rf "$tmpdir"
}

# VNI
download_ref "KN99"       "GCA_002216725.1" "VNI"
download_ref "C8"         "GCA_002222405.1" "VNI"
download_ref "PMHc1023"   "GCA_010065295.1" "VNI"
# VNII
download_ref "C45"        "GCA_010065305.1" "VNII"
download_ref "VNII"       "GCA_022832995.1" "VNII"
# VNB
download_ref "Bt63"       "GCA_002234625.1" "VNBI"
download_ref "MW-RSA852"  "GCA_002220035.1" "VNBII"
download_ref "Bt88"       "GCA_010065315.1" "VNBII"
# VNIV (C. deneoformans): lab + diverse clinical/environmental
download_ref "B-3501A"    "GCF_000149385.1" "VNIV"
download_ref "XL280alpha" "GCA_023523875.1" "VNIV"
download_ref "NIH12"      "GCA_056632855.1" "VNIV"
download_ref "NIH433"     "GCA_056632945.1" "VNIV"
download_ref "NIH430"     "GCA_056632995.1" "VNIV"

# Build metadata JSON for reference panel
python3 - <<'PY'
import json, os

PDB = os.environ.get("PATHOGEN_DB_DIR", "db_pathogen")
SAMPLE = os.environ["SAMPLE"]
REFS_DIR = f"{PDB}/phylo_refs"
candidates = [
    ("H99_VNI",        "GCF_000149245.1", "C. neoformans",    "VNI",   f"{PDB}/ref/C_neoformans_H99/GCF_000149245.1.fna", "clinical/reference"),
    ("KN99_VNI",       "GCA_002216725.1", "C. neoformans",    "VNI",   f"{REFS_DIR}/KN99_GCA_002216725.1.fna", "lab (H99 derivative)"),
    ("C8_VNI",         "GCA_002222405.1", "C. neoformans",    "VNI",   f"{REFS_DIR}/C8_GCA_002222405.1.fna", "clinical"),
    ("PMHc1023_VNI",   "GCA_010065295.1", "C. neoformans",    "VNI",   f"{REFS_DIR}/PMHc1023_GCA_010065295.1.fna", "clinical"),
    ("C45_VNII",       "GCA_010065305.1", "C. neoformans",    "VNII",  f"{REFS_DIR}/C45_GCA_010065305.1.fna", "clinical"),
    ("VNII_VNII",      "GCA_022832995.1", "C. neoformans",    "VNII",  f"{REFS_DIR}/VNII_GCA_022832995.1.fna", "clinical/reference"),
    ("Bt63_VNBI",      "GCA_002234625.1", "C. neoformans",    "VNBI",  f"{REFS_DIR}/Bt63_GCA_002234625.1.fna", "clinical (Botswana)"),
    ("MW-RSA852_VNBII","GCA_002220035.1", "C. neoformans",    "VNBII", f"{REFS_DIR}/MW-RSA852_GCA_002220035.1.fna", "clinical (South Africa)"),
    ("Bt88_VNBII",     "GCA_010065315.1", "C. neoformans",    "VNBII", f"{REFS_DIR}/Bt88_GCA_010065315.1.fna", "clinical (Botswana)"),
    ("JEC21_VNIV",     "GCF_000091045.1", "C. deneoformans",  "VNIV",  f"{PDB}/ref/C_deneoformans_JEC21/GCF_000091045.1.fna", "lab/reference"),
    ("B-3501A_VNIV",   "GCF_000149385.1", "C. deneoformans",  "VNIV",  f"{REFS_DIR}/B-3501A_GCF_000149385.1.fna", "lab/clinical progenitor"),
    ("XL280alpha_VNIV","GCA_023523875.1", "C. deneoformans",  "VNIV",  f"{REFS_DIR}/XL280alpha_GCA_023523875.1.fna", "lab"),
    ("NIH12_VNIV",     "GCA_056632855.1", "C. deneoformans",  "VNIV",  f"{REFS_DIR}/NIH12_GCA_056632855.1.fna", "clinical (USA)"),
    ("NIH433_VNIV",    "GCA_056632945.1", "C. deneoformans",  "VNIV",  f"{REFS_DIR}/NIH433_GCA_056632945.1.fna", "environmental/feces (Denmark)"),
    ("NIH430_VNIV",    "GCA_056632995.1", "C. deneoformans",  "VNIV",  f"{REFS_DIR}/NIH430_GCA_056632995.1.fna", "environmental/feces (Denmark)"),
    ("WM276_VGI",      "GCF_000185945.1", "C. gattii",        "VGI",   f"{PDB}/ref/C_gattii/GCF_000185945.1.fna", "environmental/outgroup"),
    ("R265_VGII",      "GCF_002954075.1", "C. deuterogattii", "VGII",  f"{PDB}/ref/C_gattii/GCF_002954075.1.fna", "clinical/outgroup"),
]

panel = []
for name, acc, sp, lin, path, src in candidates:
    if os.path.exists(path) and os.path.getsize(path) >= 15_000_000:
        panel.append({
            "taxon": name,
            "accession": acc,
            "species": sp,
            "lineage": lin,
            "fasta": path,
            "size_mb": round(os.path.getsize(path) / 1e6, 2),
            "source": src,
        })
    else:
        print(f"[MISSING] {name} ({acc}) at {path}")

with open(f"{REFS_DIR}/reference_panel.json", "w") as fh:
    json.dump(panel, fh, indent=2)
print(f"[PANEL] Verified {len(panel)} reference genomes >=15 Mb")

# Sample lists for the 3 trees
subA = (f"{SAMPLE}_SubgenomeA", f"result/subgenomes/{SAMPLE}_subA.fasta")
subD = (f"{SAMPLE}_SubgenomeD", f"result/subgenomes/{SAMPLE}_subD.fasta")

# Tree 1: All references + SubgenomeA + SubgenomeD
with open("result/phylogenomics/species_complex_tree/samples.tsv", "w") as fh:
    fh.write(f"{subA[0]}\t{subA[1]}\n")
    fh.write(f"{subD[0]}\t{subD[1]}\n")
    for r in panel:
        fh.write(f"{r['taxon']}\t{r['fasta']}\n")

# Tree 2: SubgenomeA + VNI/VNII/VNB + JEC21 root
with open("result/phylogenomics/subA_neoformans_tree/samples.tsv", "w") as fh:
    fh.write(f"{subA[0]}\t{subA[1]}\n")
    for r in panel:
        if r["lineage"] in ("VNI", "VNII", "VNBI", "VNBII") or r["taxon"] == "JEC21_VNIV":
            fh.write(f"{r['taxon']}\t{r['fasta']}\n")

# Tree 3: SubgenomeD + all VNIV + H99 root
with open("result/phylogenomics/subD_deneoformans_tree/samples.tsv", "w") as fh:
    fh.write(f"{subD[0]}\t{subD[1]}\n")
    for r in panel:
        if r["lineage"] == "VNIV" or r["taxon"] == "H99_VNI":
            fh.write(f"{r['taxon']}\t{r['fasta']}\n")
PY

# 2. Build MycoSNP-style H99 & JEC21 mask BEDs
echo "=== Step 2: Building H99 & JEC21 mask BEDs ==="
if [[ ! -s "${REFS_DIR}/H99_mask.bed" ]]; then
    python3 script/p8_core_snp_tree.py mask-h99 \
        --ref "$H99_FNA" --gff "$H99_GFF" --bam "$SUBA_BAM" \
        --out "${REFS_DIR}/H99_mask.bed" --threads "$THREADS"
else
    echo "[SKIP] H99_mask.bed already exists"
fi

if [[ ! -s "${REFS_DIR}/JEC21_mask.bed" ]]; then
    python3 script/p8_core_snp_tree.py mask-jec21 \
        --ref "$JEC21_FNA" --h99 "$H99_FNA" --bam "$SUBD_BAM" \
        --out "${REFS_DIR}/JEC21_mask.bed" --threads "$THREADS"
else
    echo "[SKIP] JEC21_mask.bed already exists"
fi

# 3. Extract core SNPs & run IQ-TREE2 for all 3 trees
run_tree() {
    local subdir="$1"
    local prefix="$2"
    local ref_fna="$3"
    local ref_name="$4"
    local mask_bed="$5"
    local min_core="${6:-1.0}"
    local tree_dir="${OUT_DIR}/${subdir}"

    echo "=== Extracting core SNPs for ${prefix} (min_core=${min_core}) ==="
    python3 script/p8_core_snp_tree.py extract-core \
        --ref "$ref_fna" \
        --ref-name "$ref_name" \
        --mask "$mask_bed" \
        --samples-tsv "${tree_dir}/samples.tsv" \
        --outdir "$tree_dir" \
        --prefix "$prefix" \
        --threads "$THREADS" \
        --min-mapq 20 \
        --min-core-frac "$min_core"

    local fconst
    fconst=$(cat "${tree_dir}/fconst.txt")
    echo "=== Running IQ-TREE2 for ${prefix} (-fconst ${fconst}) ==="
    pixi run -e downstream iqtree2 \
        -s "${tree_dir}/core_snps.fasta" \
        -m MFP \
        -fconst "$fconst" \
        -B 1000 \
        --alrt 1000 \
        -T "$THREADS" \
        --prefix "${tree_dir}/${prefix}" \
        --redo \
        > "${tree_dir}/${prefix}_iqtree.stdout.log" 2>&1
    echo "[OK] IQ-TREE2 finished for ${prefix} -> ${tree_dir}/${prefix}.treefile"
}

run_tree "species_complex_tree"   "species_complex"   "$H99_FNA"   "H99_VNI"    "${REFS_DIR}/H99_mask.bed"   "1.0"
run_tree "subA_neoformans_tree"   "subA_neoformans"   "$H99_FNA"   "H99_VNI"    "${REFS_DIR}/H99_mask.bed"   "1.0"
run_tree "subD_deneoformans_tree" "subD_deneoformans" "$JEC21_FNA" "JEC21_VNIV" "${REFS_DIR}/JEC21_mask.bed" "1.0"

# 4. Summarize everything into JSON
python3 script/p8_core_snp_tree.py summarize \
    --outdir "$OUT_DIR" \
    --refs-json "${REFS_DIR}/reference_panel.json"

echo "=== ALL DONE ==="
