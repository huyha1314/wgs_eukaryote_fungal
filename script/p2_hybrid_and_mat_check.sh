#!/bin/bash
# p2_hybrid_and_mat_check.sh — Competitive H99 vs JEC21 alignment, per-chr depth,
# dual MATalpha/MATa read depth, and JEC21 reference indexing + SnpEff DB setup.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${THREADS:-24}"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/hybrid_check"

HYBRID_REF="${PATHOGEN_DB_DIR}/ref/H99_plus_JEC21_hybrid_check.fna"
JEC21_FNA="${REF_JEC21_DIR}/GCF_000091045.1.fna"
JEC21_GFF="${REF_JEC21_DIR}/GCF_000091045.1.gff3"
MAT_FA="${PATHOGEN_DB_DIR}/panels/mat_markers.fasta"

# 1. Ensure hybrid ref is indexed
if [[ ! -s "${HYBRID_REF}.bwt" ]]; then
    pixi run -e bwa bwa index "${HYBRID_REF}"
fi
if [[ ! -s "${HYBRID_REF}.fai" ]]; then
    pixi run -e samtools samtools faidx "${HYBRID_REF}"
fi

# 2. Index JEC21 reference + create dict + SnpEff DB
if [[ ! -s "${JEC21_FNA}.bwt" ]]; then
    echo "[RUN] bwa index JEC21"
    pixi run -e bwa bwa index "${JEC21_FNA}"
fi
if [[ ! -s "${JEC21_FNA}.fai" ]]; then
    echo "[RUN] samtools faidx JEC21"
    pixi run -e samtools samtools faidx "${JEC21_FNA}"
fi
if [[ ! -s "${REF_JEC21_DIR}/GCF_000091045.1.dict" ]]; then
    echo "[RUN] picard CreateSequenceDictionary JEC21"
    pixi run -e variant-calling picard CreateSequenceDictionary \
        R="${JEC21_FNA}" \
        O="${REF_JEC21_DIR}/GCF_000091045.1.dict"
fi

# Build custom SnpEff DB for C_deneoformans_JEC21
SNPEFF_CFG="${SNPEFF_DATA_DIR}/snpEff.config"
if [[ ! -s "${SNPEFF_DATA_DIR}/C_deneoformans_JEC21/snpEffectPredictor.bin" ]]; then
    echo "[RUN] Building SnpEff DB: C_deneoformans_JEC21"
    mkdir -p "${SNPEFF_DATA_DIR}/C_deneoformans_JEC21" "${SNPEFF_DATA_DIR}/genomes"
    ln -sf "$(realpath "${JEC21_FNA}")" "${SNPEFF_DATA_DIR}/genomes/C_deneoformans_JEC21.fa"
    ln -sf "$(realpath "${JEC21_GFF}")" "${SNPEFF_DATA_DIR}/C_deneoformans_JEC21/genes.gff"
    if ! grep -q "^C_deneoformans_JEC21.genome" "${SNPEFF_CFG}" 2>/dev/null; then
        {
            echo ""
            echo "C_deneoformans_JEC21.genome : Cryptococcus deneoformans JEC21 (GCF_000091045.1)"
        } >> "${SNPEFF_CFG}"
    fi
    pixi run -e variant-calling snpEff build -gff3 -v \
        -c "${SNPEFF_CFG}" -dataDir "${PATHOGEN_DB_DIR}/snpeff_data" \
        -noCheckCds -noCheckProtein \
        C_deneoformans_JEC21 2>&1 | tee "${LOG_DIR}/snpeff_build_JEC21.log"
fi

# 3. Index MAT markers FASTA
if [[ ! -s "${MAT_FA}.bwt" ]]; then
    pixi run -e bwa bwa index "${MAT_FA}"
fi
if [[ ! -s "${MAT_FA}.fai" ]]; then
    pixi run -e samtools samtools faidx "${MAT_FA}"
fi

# 4. Run competitive H99 vs JEC21 alignment & MAT check for every sample
shopt -s nullglob
for r1 in "${RESULT_DIR}/clean_fungal"/*_1.fq.gz; do
    sample="$(basename "${r1}" _1.fq.gz)"
    r2="${r1/_1.fq.gz/_2.fq.gz}"
    bam="${RESULT_DIR}/hybrid_check/${sample}.hybrid.bam"
    mat_bam="${RESULT_DIR}/hybrid_check/${sample}.mat.bam"

    if [[ ! -s "${bam}" ]]; then
        echo "[RUN] Competitive bwa mem (H99+JEC21) for ${sample}"
        pixi run -e variant-calling bash -c "
            bwa mem -t ${THREADS_USE} '${HYBRID_REF}' '${r1}' '${r2}' \
                | samtools sort -@ 8 -o '${bam}' -
            samtools index -@ 8 '${bam}'
        " 2>&1 | tee "${LOG_DIR}/${sample}_hybrid_bwa.log"
    else
        echo "[SKIP] Competitive BAM exists: ${bam}"
    fi

    echo "[RUN] mosdepth on competitive BAM for ${sample}"
    pixi run -e pathogen mosdepth -t 8 -n --fast-mode \
        "${RESULT_DIR}/hybrid_check/${sample}_hybrid" "${bam}"

    # Summarize per-chromosome stats (total, MAPQ>=20, mean depth via idxstats+mosdepth)
    pixi run -e samtools samtools view -F 2308 -q 20 "${bam}" | cut -f3 | sort | uniq -c > "${RESULT_DIR}/hybrid_check/${sample}_mapq20_counts.txt"

    python3 - "${sample}" "${RESULT_DIR}/hybrid_check/${sample}_hybrid.mosdepth.summary.txt" \
        "${RESULT_DIR}/hybrid_check/${sample}_mapq20_counts.txt" \
        "${RESULT_DIR}/hybrid_check/${sample}_competitive_depth.tsv" \
        "${RESULT_DIR}/hybrid_check/${sample}_hybrid_summary.json" \
        "$(pixi run -e samtools samtools idxstats "${bam}" | awk '$1!="*"{print $1"\t"$2"\t"$3}')" <<'PY'
import csv, json, sys

sample, md_sum, q20_file, out_tsv, out_json, idx_txt = sys.argv[1:7]

md = {}
with open(md_sum) as f:
    f.readline()
    for line in f:
        p = line.rstrip("\n").split("\t")
        if p[0] == "total" or p[0].endswith("_region"):
            continue
        md[p[0]] = {"length": int(p[1]), "mean_depth": float(p[3]), "min": int(p[4]), "max": int(p[5])}

q20 = {}
with open(q20_file) as f:
    for line in f:
        parts = line.strip().split()
        if len(parts) == 2:
            q20[parts[1]] = int(parts[0])

rows = []
totals = {
    "H99": {"mapped": 0, "mapq20": 0, "len": 0, "weighted_depth": 0.0, "nuc_len": 0, "nuc_wd": 0.0},
    "JEC21": {"mapped": 0, "mapq20": 0, "len": 0, "weighted_depth": 0.0, "nuc_len": 0, "nuc_wd": 0.0},
}
for line in idx_txt.strip().splitlines():
    chrom, length, mapped = line.split("\t")
    length, mapped = int(length), int(mapped)
    m20 = q20.get(chrom, 0)
    mean_d = md.get(chrom, {}).get("mean_depth", 0.0)
    sub = "H99" if chrom.startswith("H99__") else ("JEC21" if chrom.startswith("JEC21__") else "OTHER")
    is_mt = ("NC_004336" in chrom) or ("NC_018792" in chrom) or (length < 50000)
    rows.append({
        "subgenome": sub,
        "chrom": chrom,
        "length": length,
        "is_mt": is_mt,
        "mapped_reads": mapped,
        "mapq20_reads": m20,
        "mean_depth": round(mean_d, 2),
    })
    if sub in totals:
        totals[sub]["mapped"] += mapped
        totals[sub]["mapq20"] += m20
        totals[sub]["len"] += length
        totals[sub]["weighted_depth"] += mean_d * length
        if not is_mt:
            totals[sub]["nuc_len"] += length
            totals[sub]["nuc_wd"] += mean_d * length

with open(out_tsv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["subgenome", "chrom", "length", "is_mt", "mapped_reads", "mapq20_reads", "mean_depth"], delimiter="\t")
    w.writeheader()
    w.writerows(rows)

summary = {
    "sample": sample,
    "H99": {
        "mapped_reads": totals["H99"]["mapped"],
        "mapq20_reads": totals["H99"]["mapq20"],
        "mean_depth_all": round(totals["H99"]["weighted_depth"] / totals["H99"]["len"], 2) if totals["H99"]["len"] else 0.0,
        "mean_depth_nuclear": round(totals["H99"]["nuc_wd"] / totals["H99"]["nuc_len"], 2) if totals["H99"]["nuc_len"] else 0.0,
    },
    "JEC21": {
        "mapped_reads": totals["JEC21"]["mapped"],
        "mapq20_reads": totals["JEC21"]["mapq20"],
        "mean_depth_all": round(totals["JEC21"]["weighted_depth"] / totals["JEC21"]["len"], 2) if totals["JEC21"]["len"] else 0.0,
        "mean_depth_nuclear": round(totals["JEC21"]["nuc_wd"] / totals["JEC21"]["nuc_len"], 2) if totals["JEC21"]["nuc_len"] else 0.0,
    },
}
tot_q20 = summary["H99"]["mapq20_reads"] + summary["JEC21"]["mapq20_reads"]
summary["h99_mapq20_pct"] = round(100.0 * summary["H99"]["mapq20_reads"] / tot_q20, 2) if tot_q20 else 0.0
summary["jec21_mapq20_pct"] = round(100.0 * summary["JEC21"]["mapq20_reads"] / tot_q20, 2) if tot_q20 else 0.0

with open(out_json, "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
PY

    # 5. MAT marker depth & breadth
    if [[ ! -s "${mat_bam}" ]]; then
        pixi run -e variant-calling bash -c "
            bwa mem -t ${THREADS_USE} '${MAT_FA}' '${r1}' '${r2}' \
                | samtools view -F 4 -b - \
                | samtools sort -@ 4 -o '${mat_bam}' -
            samtools index '${mat_bam}'
        "
    fi
    pixi run -e samtools samtools coverage "${mat_bam}" > "${RESULT_DIR}/hybrid_check/${sample}_mat_coverage.tsv"
    echo "=== MAT MARKER COVERAGE (${sample}) ==="
    cat "${RESULT_DIR}/hybrid_check/${sample}_mat_coverage.tsv"
done
