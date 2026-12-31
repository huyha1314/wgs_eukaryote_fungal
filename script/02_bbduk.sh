#!/bin/bash
#SBATCH --job-name=bbduk_pipeline
#SBATCH --output=./log/bbduk_%j.out
#SBATCH --error=./log/bbduk_%j.err
#SBATCH --ntasks=1
#SBATCH --mem=164G
#SBATCH --cpus-per-task=32

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${THREADS:-32}"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/bbduk" "${RESULT_DIR}/bowtie2" "${RESULT_DIR}/k2" "${RESULT_DIR}/clean"

if command -v kraken2 >/dev/null 2>&1; then
    K2_CMD=(kraken2)
else
    K2_CMD=(pixi run -e kraken2 kraken2)
fi

found=0
for i1 in "${RESULT_DIR}"/fastp/*_1.fq.gz; do
    [[ -e "$i1" ]] || continue
    found=1
    i2="${i1/_1.fq.gz/_2.fq.gz}"
    sample="$(basename "$i1" _1.fq.gz)"

    echo "========================================"
    echo "[START] Phase 1 QC/Depletion/K2: ${sample} (threads=${THREADS_USE})"
    echo "========================================"

    # --- Step 1: BBDuk low-complexity filtering ---
    bb1="${RESULT_DIR}/bbduk/${sample}_1.fq.gz"
    bb2="${RESULT_DIR}/bbduk/${sample}_2.fq.gz"
    bbm1="${RESULT_DIR}/bbduk/removed_${sample}_1.fq.gz"
    bbm2="${RESULT_DIR}/bbduk/removed_${sample}_2.fq.gz"
    if [[ -s "$bb1" && -s "$bb2" ]]; then
        echo "[SKIP] BBDuk already completed for ${sample}"
    else
        echo "[RUN] BBDuk entropy filter for ${sample}"
        pixi run -e qc bbduk.sh \
            in1="$i1" in2="$i2" \
            out1="$bb1" out2="$bb2" \
            outm1="$bbm1" outm2="$bbm2" \
            entropy=0.6 entropywindow=50 entropyk=5 \
            threads="${THREADS_USE}" \
            2>&1 | tee "${LOG_DIR}/${sample}_bbduk.log"
    fi

    # --- Step 2: Remove human reads with Bowtie2 (discard SAM to save disk) ---
    bt_prefix="${RESULT_DIR}/bowtie2/nohuman.${sample}.fq.gz"
    nh1_a="${RESULT_DIR}/bowtie2/nohuman.${sample}.fq.1.gz"
    nh2_a="${RESULT_DIR}/bowtie2/nohuman.${sample}.fq.2.gz"
    nh1_b="${RESULT_DIR}/bowtie2/nohuman.${sample}.1.fq.gz"
    nh2_b="${RESULT_DIR}/bowtie2/nohuman.${sample}.2.fq.gz"
    bt_log="${RESULT_DIR}/bowtie2/${sample}_bowtie2.log"

    if [[ -s "$nh1_a" && -s "$nh2_a" ]]; then
        nh1="$nh1_a"; nh2="$nh2_a"
        echo "[SKIP] Bowtie2 already completed for ${sample} (${nh1})"
    elif [[ -s "$nh1_b" && -s "$nh2_b" ]]; then
        nh1="$nh1_b"; nh2="$nh2_b"
        echo "[SKIP] Bowtie2 already completed for ${sample} (${nh1})"
    else
        echo "[RUN] Bowtie2 human depletion for ${sample}"
        pixi run -e bowtie2 bowtie2 \
            --threads "${THREADS_USE}" \
            -x "${BOWTIE2_DB}" \
            -1 "$bb1" -2 "$bb2" \
            --un-conc-gz "$bt_prefix" \
            -S /dev/null 2>&1 | tee "$bt_log"
        if [[ -s "$nh1_b" && -s "$nh2_b" ]]; then
            nh1="$nh1_b"; nh2="$nh2_b"
        elif [[ -s "$nh1_a" && -s "$nh2_a" ]]; then
            nh1="$nh1_a"; nh2="$nh2_a"
        else
            echo "[ERROR] Bowtie2 did not produce expected --un-conc-gz outputs for ${sample}" >&2
            ls -lh "${RESULT_DIR}/bowtie2/" >&2
            exit 1
        fi
    fi

    # --- Step 3: Taxonomic classification with Kraken2 ---
    k2_report="${RESULT_DIR}/k2/${sample}.report.txt"
    k2_out="${RESULT_DIR}/k2/${sample}.kraken.txt"
    if [[ -s "$k2_report" && -s "$k2_out" ]]; then
        echo "[SKIP] Kraken2 already completed for ${sample}"
    else
        echo "[RUN] Kraken2 classification for ${sample}"
        "${K2_CMD[@]}" \
            --db "${K2_DB}" \
            --paired "$nh1" "$nh2" \
            --threads "${THREADS_USE}" \
            --report "$k2_report" \
            --output "$k2_out" \
            --minimum-base-quality 20 \
            --gzip-compressed \
            --confidence 0.1
    fi

    # --- Step 4: Unified clean reads directory (result/clean/${sample}_1/2.fq.gz) ---
    # Do NOT hardcode -t 5073; only extract if EXTRACT_TAXID is explicitly set.
    clean1="${RESULT_DIR}/clean/${sample}_1.fq.gz"
    clean2="${RESULT_DIR}/clean/${sample}_2.fq.gz"
    if [[ -n "${EXTRACT_TAXID:-}" ]]; then
        if [[ -s "$clean1" && -s "$clean2" ]]; then
            echo "[SKIP] extract_kraken_reads already completed for ${sample} (taxid=${EXTRACT_TAXID})"
        else
            echo "[RUN] Extracting Kraken2 reads for taxid=${EXTRACT_TAXID} (${sample})"
            pixi run -e pathogen python "${KRAKEN_TOOLS}/extract_kraken_reads.py" \
                -k "$k2_out" \
                -s "$nh1" -s2 "$nh2" \
                -o "$clean1" -o2 "$clean2" \
                -t "${EXTRACT_TAXID}" \
                --include-children \
                --fastq-output
        fi
    else
        echo "[INFO] EXTRACT_TAXID is empty -> symlinking all non-human reads to result/clean/${sample}_1/2.fq.gz"
        ln -sf "../bowtie2/$(basename "$nh1")" "$clean1"
        ln -sf "../bowtie2/$(basename "$nh2")" "$clean2"
    fi

    # --- Step 5: Compute stage-by-stage QC stats (seqkit + fastp JSON -> qc_gate JSON/TSV) ---
    raw1="data/${sample}_1.fq.gz"
    raw2="data/${sample}_2.fq.gz"
    qc_tsv="${RESULT_DIR}/qc_gate_${sample}.tsv"
    qc_json="${RESULT_DIR}/qc_gate_${sample}.json"
    echo "[RUN] Computing seqkit stats for ${sample}"
    pixi run -e seqkit seqkit stats -a -T -j "${THREADS_USE}" \
        "$raw1" "$raw2" \
        "$i1" "$i2" \
        "$bb1" "$bb2" \
        "$clean1" "$clean2" > "$qc_tsv"

    python3 - "$sample" "$qc_tsv" "$qc_json" "${RESULT_DIR}/multiqc/${sample}.fastp.json" "$bt_log" <<'PY'
import csv, json, os, re, sys

sample, qc_tsv, qc_json, fastp_json_path, bt_log_path = sys.argv[1:6]
stages = ["raw", "fastp", "bbduk", "clean_nohuman"]
with open(qc_tsv, "r") as f:
    rows = list(csv.DictReader(f, delimiter="\t"))

stats = {}
for idx, stage in enumerate(stages):
    r1 = rows[2 * idx]
    r2 = rows[2 * idx + 1]
    seqs1, seqs2 = int(r1["num_seqs"]), int(r2["num_seqs"])
    sum1, sum2 = int(r1["sum_len"]), int(r2["sum_len"])
    gc1, gc2 = float(r1["GC(%)"]), float(r2["GC(%)"])
    total_len = sum1 + sum2
    weighted_gc = round(((sum1 * gc1) + (sum2 * gc2)) / total_len, 2) if total_len else 0.0
    stats[stage] = {
        "r1_reads": seqs1,
        "r2_reads": seqs2,
        "total_reads": seqs1 + seqs2,
        "r1_bases": sum1,
        "r2_bases": sum2,
        "total_bases": total_len,
        "r1_avg_len": float(r1.get("avg_len", 0.0)),
        "r2_avg_len": float(r2.get("avg_len", 0.0)),
        "weighted_avg_len": round(total_len / (seqs1 + seqs2), 2) if (seqs1 + seqs2) else 0.0,
        "r1_gc_pct": gc1,
        "r2_gc_pct": gc2,
        "weighted_gc_pct": weighted_gc,
        "r1_q30_pct": float(r1.get("Q30(%)", 0.0)),
        "r2_q30_pct": float(r2.get("Q30(%)", 0.0)),
    }

fastp_meta = {}
if os.path.exists(fastp_json_path):
    with open(fastp_json_path) as f:
        fp = json.load(f)
    fastp_meta = {
        "adapter_r1": fp.get("adapter_cutting", {}).get("read1_adapter_sequence", None),
        "adapter_r2": fp.get("adapter_cutting", {}).get("read2_adapter_sequence", None),
        "adapter_trimmed_reads": fp.get("adapter_cutting", {}).get("adapter_trimmed_reads", None),
        "adapter_trimmed_bases": fp.get("adapter_cutting", {}).get("adapter_trimmed_bases", None),
        "duplication_rate": fp.get("duplication", {}).get("rate", None),
        "insert_size_peak": fp.get("insert_size", {}).get("peak", None),
        "before_filtering": fp.get("summary", {}).get("before_filtering", {}),
        "after_filtering": fp.get("summary", {}).get("after_filtering", {}),
    }

bt_rate = None
if os.path.exists(bt_log_path):
    with open(bt_log_path) as f:
        txt = f.read()
    m = re.search(r"([0-9.]+)%\s+overall alignment rate", txt)
    if m:
        bt_rate = float(m.group(1))

out = {
    "sample": sample,
    "stages": stats,
    "fastp_summary": fastp_meta,
    "bowtie2_human_alignment_rate_pct": bt_rate,
    "extract_taxid": os.environ.get("EXTRACT_TAXID", ""),
}
with open(qc_json, "w") as f:
    json.dump(out, f, indent=2)
print(f"[OK] Saved {qc_json}")
PY

    echo "[DONE] Phase 1 sample: ${sample}"
done

if [[ "$found" -eq 0 ]]; then
    echo "[ERROR] No *_1.fq.gz files found in ${RESULT_DIR}/fastp/" >&2
    exit 1
fi
