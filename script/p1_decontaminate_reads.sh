#!/bin/bash
# p1_decontaminate_reads.sh — Retain Fungi (taxid 4751 + children) and Unclassified (taxid 0)
# Excludes Bacteria (2), Archaea (2157), Viruses (10239), Homo sapiens (9606), and non-fungal Eukaryota.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${THREADS:-32}"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/clean_fungal"

shopt -s nullglob
reads=( "${RESULT_DIR}/clean"/*_1.fq.gz )
if [[ ${#reads[@]} -eq 0 ]]; then
    echo "[ERROR] No *_1.fq.gz files found in ${RESULT_DIR}/clean/" >&2
    exit 1
fi

for r1 in "${reads[@]}"; do
    sample="$(basename "${r1}" _1.fq.gz)"
    r2="${r1/_1.fq.gz/_2.fq.gz}"
    k2_out="${RESULT_DIR}/k2/${sample}.kraken.txt"
    out1="${RESULT_DIR}/clean_fungal/${sample}_1.fq.gz"
    out2="${RESULT_DIR}/clean_fungal/${sample}_2.fq.gz"
    stat_json="${RESULT_DIR}/clean_fungal/${sample}_decontam_summary.json"

    if [[ ! -s "${k2_out}" ]]; then
        echo "[ERROR] Missing Kraken2 output: ${k2_out}" >&2
        exit 1
    fi

    if [[ -s "${out1}" && -s "${out2}" && -s "${stat_json}" ]]; then
        echo "[SKIP] Decontamination already completed for ${sample}"
        continue
    fi

    echo "=== [Part A] Decontaminating fungal reads for ${sample} ==="
    python3 - "${sample}" "${K2_DB}/nodes.dmp" "${k2_out}" "${r1}" "${r2}" "${out1}" "${out2}" "${stat_json}" <<'PY'
import gzip, json, subprocess, sys
from collections import Counter, defaultdict

sample, nodes_dmp, k2_out, r1_in, r2_in, r1_out, r2_out, stat_json = sys.argv[1:9]

# Build taxonomy children map from nodes.dmp
children = defaultdict(list)
parent_of = {}
with open(nodes_dmp, "r") as f:
    for line in f:
        parts = line.split("\t|\t")
        taxid = int(parts[0].strip())
        parent = int(parts[1].strip())
        if taxid != parent:
            children[parent].append(taxid)
            parent_of[taxid] = parent

def descendants(root):
    seen = {root}
    stack = [root]
    while stack:
        cur = stack.pop()
        for ch in children.get(cur, ()):
            if ch not in seen:
                seen.add(ch)
                stack.append(ch)
    return seen

fungi_set = descendants(4751)
bacteria_set = descendants(2)
archaea_set = descendants(2157)
viruses_set = descendants(10239)
human_set = descendants(9606)

def open_gz_read(path):
    p = subprocess.Popen(["pigz", "-dc", path], stdout=subprocess.PIPE)
    return p, p.stdout

def open_gz_write(path):
    p = subprocess.Popen(["pigz", "-c", "-p", "8"], stdin=subprocess.PIPE, stdout=open(path, "wb"))
    return p, p.stdin

counts = Counter()
keep_fungi = 0
keep_unclass = 0
kept_total = 0
total_pairs = 0

p_r1, f_r1 = open_gz_read(r1_in)
p_r2, f_r2 = open_gz_read(r2_in)
p_o1, f_o1 = open_gz_write(r1_out)
p_o2, f_o2 = open_gz_write(r2_out)

try:
    with open(k2_out, "rb") as fk:
        for kline in fk:
            rec1 = [f_r1.readline(), f_r1.readline(), f_r1.readline(), f_r1.readline()]
            rec2 = [f_r2.readline(), f_r2.readline(), f_r2.readline(), f_r2.readline()]
            if not rec1[0] or not rec2[0]:
                raise RuntimeError("FASTQ ended before Kraken2 output!")
            total_pairs += 1
            kparts = kline.split(b"\t")
            status = kparts[0]
            taxid = int(kparts[2])
            if status == b"U" or taxid == 0:
                keep = True
                keep_unclass += 1
                counts["kept_unclassified"] += 1
            elif taxid in fungi_set:
                keep = True
                keep_fungi += 1
                counts["kept_fungi"] += 1
            else:
                keep = False
                if taxid in bacteria_set:
                    counts["removed_bacteria"] += 1
                elif taxid in human_set:
                    counts["removed_human"] += 1
                elif taxid in viruses_set:
                    counts["removed_viruses"] += 1
                elif taxid in archaea_set:
                    counts["removed_archaea"] += 1
                else:
                    counts["removed_other_euk_or_root"] += 1
            if keep:
                kept_total += 1
                f_o1.writelines(rec1)
                f_o2.writelines(rec2)
    # Check no extra FASTQ records remain
    if f_r1.readline() or f_r2.readline():
        raise RuntimeError("FASTQ had more records than Kraken2 output!")
finally:
    f_o1.close(); f_o2.close()
    p_o1.wait(); p_o2.wait()
    p_r1.wait(); p_r2.wait()

assert p_o1.returncode == 0 and p_o2.returncode == 0, "pigz write failed"

summary = {
    "sample": sample,
    "input_pairs": total_pairs,
    "kept_pairs": kept_total,
    "kept_pct": round(100.0 * kept_total / total_pairs, 2) if total_pairs else 0.0,
    "breakdown_pairs": dict(counts),
}
with open(stat_json, "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
PY

    # Run seqkit stats and merge into qc_gate JSON
    qc_tsv="${RESULT_DIR}/clean_fungal/${sample}_seqkit.tsv"
    pixi run -e seqkit seqkit stats -a -T -j "${THREADS_USE}" "${out1}" "${out2}" > "${qc_tsv}"

    python3 - "${sample}" "${qc_tsv}" "${RESULT_DIR}/qc_gate_${sample}.json" "${stat_json}" <<'PY'
import csv, json, os, sys

sample, qc_tsv, qc_json, decontam_json = sys.argv[1:5]
with open(qc_tsv) as f:
    r1, r2 = list(csv.DictReader(f, delimiter="\t"))
s1, s2 = int(r1["num_seqs"]), int(r2["num_seqs"])
b1, b2 = int(r1["sum_len"]), int(r2["sum_len"])
g1, g2 = float(r1["GC(%)"]), float(r2["GC(%)"])
tb = b1 + b2
wgc = round(((b1 * g1) + (b2 * g2)) / tb, 2) if tb else 0.0
stage = {
    "r1_reads": s1,
    "r2_reads": s2,
    "total_reads": s1 + s2,
    "r1_bases": b1,
    "r2_bases": b2,
    "total_bases": tb,
    "r1_avg_len": float(r1.get("avg_len", 0.0)),
    "r2_avg_len": float(r2.get("avg_len", 0.0)),
    "weighted_avg_len": round(tb / (s1 + s2), 2) if (s1 + s2) else 0.0,
    "r1_gc_pct": g1,
    "r2_gc_pct": g2,
    "weighted_gc_pct": wgc,
    "r1_q30_pct": float(r1.get("Q30(%)", 0.0)),
    "r2_q30_pct": float(r2.get("Q30(%)", 0.0)),
}
with open(qc_json) as f:
    data = json.load(f)
data["stages"]["clean_fungal"] = stage
with open(decontam_json) as f:
    data["decontamination"] = json.load(f)
with open(qc_json, "w") as f:
    json.dump(data, f, indent=2)
print(f"[OK] Updated {qc_json}: clean_fungal total_reads={s1+s2}, total_bases={tb}, GC={wgc}%")
PY
done
