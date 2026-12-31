#!/bin/bash
# p3_polish_qc_mlst.sh — Filter >=500 bp, Pilon polish (1 round), QUAST, BUSCO, FastANI,
# and ISHAM 7-locus MLST + MAT BLAST extraction on unfiltered SPAdes contigs.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${THREADS:-32}"

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/assembly_polished" "${RESULT_DIR}/quast" "${RESULT_DIR}/busco" "${RESULT_DIR}/fastani" "${RESULT_DIR}/mlst"

shopt -s nullglob
for contigs in "${RESULT_DIR}/spades"/*/contigs.fasta; do
    sample="$(basename "$(dirname "${contigs}")")"
    r1="${RESULT_DIR}/clean_fungal/${sample}_1.fq.gz"
    r2="${RESULT_DIR}/clean_fungal/${sample}_2.fq.gz"
    filt="${RESULT_DIR}/assembly_polished/${sample}_ge500.fasta"
    pol_prefix="${RESULT_DIR}/assembly_polished/${sample}_polished"
    polished="${pol_prefix}.fasta"
    bam="${RESULT_DIR}/assembly_polished/${sample}_align.bam"

    echo "========================================"
    echo "[START] Polish/QC/MLST: ${sample}"
    echo "========================================"

    # 1. Filter >=500 bp
    if [[ ! -s "${filt}" ]]; then
        pixi run -e seqkit seqkit seq -m 500 "${contigs}" -o "${filt}"
    fi

    # 2. Align reads & run 1 round of Pilon
    if [[ ! -s "${polished}" ]]; then
        if [[ ! -s "${bam}" ]]; then
            echo "[RUN] bwa mem reads -> >=500bp contigs"
            pixi run -e bwa bwa index "${filt}"
            pixi run -e variant-calling bash -c "
                bwa mem -t ${THREADS_USE} '${filt}' '${r1}' '${r2}' \
                    | samtools sort -@ 8 -o '${bam}' -
                samtools index -@ 8 '${bam}'
            "
        fi
        echo "[RUN] Pilon polishing (1 round)"
        pixi run -e pilon pilon -Xmx64G \
            --genome "${filt}" \
            --frags "${bam}" \
            --output "${pol_prefix}" \
            --threads "${THREADS_USE}" \
            --changes 2>&1 | tee "${LOG_DIR}/${sample}_pilon.log"
    else
        echo "[SKIP] Polished assembly exists: ${polished}"
    fi

    # 3. QUAST
    if [[ ! -s "${RESULT_DIR}/quast/${sample}/report.tsv" ]]; then
        echo "[RUN] QUAST on ${polished}"
        pixi run -e assess quast.py -t "${THREADS_USE}" \
            -o "${RESULT_DIR}/quast/${sample}" \
            "${polished}" 2>&1 | tee "${LOG_DIR}/${sample}_quast.log"
    else
        echo "[SKIP] QUAST exists for ${sample}"
    fi

    # 4. BUSCO (basidiomycota_odb10; auto-downloads if needed)
    if [[ ! -d "${RESULT_DIR}/busco/${sample}_basidio" ]]; then
        echo "[RUN] BUSCO basidiomycota_odb10 on ${polished}"
        pixi run -e assess busco -f \
            -i "${polished}" \
            -m genome \
            -l basidiomycota_odb10 \
            -c "${THREADS_USE}" \
            --out_path "${RESULT_DIR}/busco" \
            -o "${sample}_basidio" 2>&1 | tee "${LOG_DIR}/${sample}_busco_basidio.log"
    else
        echo "[SKIP] BUSCO basidiomycota_odb10 exists for ${sample}"
    fi

    # 4b. BUSCO (tremellomycetes_odb10)
    if [[ ! -d "${RESULT_DIR}/busco/${sample}_tremello" ]]; then
        echo "[RUN] BUSCO tremellomycetes_odb10 on ${polished}"
        pixi run -e assess busco -f \
            -i "${polished}" \
            -m genome \
            -l tremellomycetes_odb10 \
            -c "${THREADS_USE}" \
            --out_path "${RESULT_DIR}/busco" \
            -o "${sample}_tremello" 2>&1 | tee "${LOG_DIR}/${sample}_busco_tremello.log" || true
    else
        echo "[SKIP] BUSCO tremellomycetes_odb10 exists for ${sample}"
    fi

    # 5. FastANI against H99, JEC21, WM276, R265
    ref_list="${RESULT_DIR}/fastani/${sample}_refs.txt"
    printf "%s\n" \
        "${REF_H99_DIR}/GCF_000149245.1.fna" \
        "${REF_JEC21_DIR}/GCF_000091045.1.fna" \
        "${REF_CGATTII_DIR}/GCF_000185945.1.fna" \
        "${REF_CGATTII_DIR}/GCF_002954075.1.fna" > "${ref_list}"
    if [[ ! -s "${RESULT_DIR}/fastani/${sample}_fastani.tsv" ]]; then
        echo "[RUN] FastANI for ${sample}"
        pixi run -e pathogen fastANI \
            -q "${polished}" \
            --rl "${ref_list}" \
            -t "${THREADS_USE}" \
            -o "${RESULT_DIR}/fastani/${sample}_fastani.tsv" \
            2>&1 | tee "${LOG_DIR}/${sample}_fastani.log" || true
    fi

    # 6. ISHAM 7-locus MLST + MAT BLAST against unfiltered SPAdes contigs.fasta
    echo "[RUN] MLST + MAT BLAST against unfiltered contigs.fasta for ${sample}"
    pixi run -e pathogen python - "${sample}" "${contigs}" "${RESULT_DIR}/mlst" <<'PY'
import csv, json, os, subprocess, sys
from Bio import SeqIO
from Bio.SeqRecord import SeqRecord

sample, contigs_fa, out_dir = sys.argv[1:4]
os.makedirs(out_dir, exist_ok=True)

import os
_pdb = os.environ.get("PATHOGEN_DB_DIR", "db_pathogen")
h99_fa = f"{_pdb}/ref/C_neoformans_H99/GCF_000149245.1.fna"
h99_seqs = SeqIO.to_dict(SeqIO.parse(h99_fa, "fasta"))
contig_seqs = SeqIO.to_dict(SeqIO.parse(contigs_fa, "fasta"))

# Build query FASTA of 6 H99 gene MLST loci + 6 MAT markers
queries = []
mlst_loci = [
    ("CAP59", "NC_026745.1", 1878927, 1881469, "+"),
    ("GPD1",  "NC_026751.1", 523551, 525713, "+"),
    ("LAC1",  "NC_026752.1", 1019744, 1024625, "+"),
    ("PLB1",  "NC_026756.1", 260467, 263663, "+"),
    ("SOD1",  "NC_026749.1", 1416547, 1417779, "+"),
    ("URA5",  "NC_026752.1", 315068, 315987, "+"),
]
for sym, ch, s, e, st in mlst_loci:
    seq = h99_seqs[ch].seq[s-1:e]
    queries.append(SeqRecord(seq, id=f"MLST_{sym}_H99", description=f"{ch}:{s}-{e}"))

# Also add IGS1 region from JEC21/H99? Use conserved 28S/5S flanking BLAST via H99 rRNA region if present
# Check H99 GFF3 for rRNA to grab IGS1 region
rrnas = []
with open(f"{_pdb}/ref/C_neoformans_H99/GCF_000149245.1.gff3") as f:
    for line in f:
        if line.startswith("#"): continue
        p = line.rstrip().split("\t")
        if len(p) >= 9 and p[2] == "rRNA":
            rrnas.append((p[0], int(p[3]), int(p[4]), p[6], p[8]))
# If >=2 rRNAs on same chrom within 5 kb, extract intergenic IGS1 candidate
if len(rrnas) >= 2:
    rrnas.sort()
    for i in range(len(rrnas)-1):
        c1, s1, e1, _, a1 = rrnas[i]
        c2, s2, e2, _, a2 = rrnas[i+1]
        if c1 == c2 and 300 <= (s2 - e1) <= 2500:
            seq = h99_seqs[c1].seq[e1:s2-1]
            queries.append(SeqRecord(seq, id=f"MLST_IGS1_H99_{i}", description=f"{c1}:{e1+1}-{s2-1}"))
            break

# Add all 6 MAT markers
for rec in SeqIO.parse(f"{_pdb}/panels/mat_markers.fasta", "fasta"):
    rec.id = f"MAT_{rec.id}"
    queries.append(rec)

qfa = os.path.join(out_dir, f"{sample}_queries.fasta")
SeqIO.write(queries, qfa, "fasta")

blast_tsv = os.path.join(out_dir, f"{sample}_blastn.tsv")
subprocess.check_call([
    "blastn", "-query", qfa, "-subject", contigs_fa,
    "-outfmt", "6 qseqid sseqid pident length qlen mismatch gapopen qstart qend sstart send evalue bitscore",
    "-evalue", "1e-20", "-out", blast_tsv
])

# Parse hits: keep hits with length >= 200 bp and >= 80% identity
hits_by_q = {}
with open(blast_tsv) as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        qid, sid = p[0], p[1]
        pident, alen, qlen = float(p[2]), int(p[3]), int(p[4])
        sstart, send = int(p[9]), int(p[10])
        if alen >= 200 and pident >= 80.0:
            hits_by_q.setdefault(qid, []).append({
                "qseqid": qid, "sseqid": sid, "pident": pident,
                "length": alen, "qlen": qlen, "qcov_pct": round(100.0 * alen / qlen, 1),
                "sstart": sstart, "send": send,
            })

# Deduplicate overlapping hits per contig and export allele FASTAs
alleles = []
summary = []
for q in queries:
    qid = q.id
    qhits = sorted(hits_by_q.get(qid, []), key=lambda x: (-x["pident"], -x["length"]))
    kept = []
    seen_contigs = set()
    for h in qhits:
        if h["sseqid"] in seen_contigs:
            continue
        seen_contigs.add(h["sseqid"])
        kept.append(h)
        s, e = min(h["sstart"], h["send"]), max(h["sstart"], h["send"])
        seq = contig_seqs[h["sseqid"]].seq[s-1:e]
        if h["sstart"] > h["send"]:
            seq = seq.reverse_complement()
        alleles.append(SeqRecord(seq, id=f"{qid}__{h['sseqid']}_{s}_{e}", description=f"pident={h['pident']} len={h['length']} qcov={h['qcov_pct']}%"))
    summary.append({
        "query": qid,
        "n_distinct_contigs": len(kept),
        "hits": kept[:4],
    })

allele_fa = os.path.join(out_dir, f"{sample}_mlst_alleles.fasta")
SeqIO.write(alleles, allele_fa, "fasta")
with open(os.path.join(out_dir, f"{sample}_mlst_mat_summary.json"), "w") as f:
    json.dump({"sample": sample, "results": summary}, f, indent=2)

print(f"\n=== MLST + MAT SUMMARY ({sample}) ===")
for s in summary:
    hs = ", ".join(f"{h['sseqid']}({h['pident']:.1f}%, {h['length']}/{h['qlen']}bp)" for h in s["hits"][:3])
    print(f"  {s['query']:32s} n={s['n_distinct_contigs']} | {hs}")
PY

    echo "[DONE] Polish/QC/MLST complete for ${sample}"
done
