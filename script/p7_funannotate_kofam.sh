#!/bin/bash
# p7_funannotate_kofam.sh — Full structural & functional annotation (Funannotate + KofamScan)
# + proteome-wide PHI-base v4.19 DIAMOND blastp + SubA/SubD gene partition & completeness.
# Idempotent, multi-sample ready, capped at 28 threads.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${FUN_THREADS:-28}"

# 1. Combined H99 + JEC21 protein evidence FASTA
COMB_PROT="${PATHOGEN_DB_DIR}/ref/H99_plus_JEC21_proteins.faa"
if [[ ! -s "${COMB_PROT}" ]]; then
    echo "[PREP] Building combined H99 + JEC21 protein evidence: ${COMB_PROT}"
    cat "${REF_H99_DIR}/GCF_000149245.1_protein.faa" \
        "${REF_JEC21_DIR}/GCF_000091045.1_protein.faa" > "${COMB_PROT}"
fi

# Note: funannotate uses FUNANNOTATE_DB and EGGNOG_DATA_DIR from config.sh
mkdir -p "${LOG_DIR}" "${RESULT_DIR}/funannotate" "${RESULT_DIR}/kofamscan" "${RESULT_DIR}/virulence"

shopt -s nullglob
for polished in "${RESULT_DIR}/assembly_polished"/*_polished.fasta; do
    sample="$(basename "${polished}" _polished.fasta)"
    fdir="${RESULT_DIR}/funannotate/${sample}"
    kdir="${RESULT_DIR}/kofamscan/${sample}"
    mkdir -p "${fdir}" "${kdir}"

    sorted="${fdir}/${sample}.sorted.fasta"
    masked="${fdir}/${sample}.masked.fasta"
    map_tsv="${fdir}/scaffold_to_orig_contig.tsv"
    pred_dir="${fdir}/annotate_out"
    ann_prot="${pred_dir}/annotate_results/Cryptococcus_neoformans_${sample}.proteins.fa"
    pred_prot="${pred_dir}/predict_results/Cryptococcus_neoformans_${sample}.proteins.fa"

    echo "========================================"
    echo "[START] Funannotate + KofamScan: ${sample} (threads=${THREADS_USE})"
    echo "========================================"

    # Step 1: Sort & rename headers + save exact scaffold_N -> NODE_* mapping table
    if [[ ! -s "${sorted}" || ! -s "${map_tsv}" ]]; then
        echo "[RUN] funannotate sort"
        pixi run -e annotate funannotate sort \
            -i "${polished}" -b scaffold --minlen 500 -o "${sorted}" \
            2>&1 | tee "${LOG_DIR}/${sample}_fun_sort.log"
        # Build exact length+sequence-hash mapping back to original SPAdes polished contigs
        python3 - "${polished}" "${sorted}" "${map_tsv}" <<'PY'
import csv, hashlib, sys
orig_fa, sort_fa, out_tsv = sys.argv[1:4]

def read_fa(path):
    recs = []
    name = None
    buf = []
    with open(path) as f:
        for line in f:
            if line.startswith(">"):
                if name is not None:
                    s = "".join(buf).upper()
                    recs.append((name, len(s), hashlib.md5(s.encode()).hexdigest()))
                name = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if name is not None:
        s = "".join(buf).upper()
        recs.append((name, len(s), hashlib.md5(s.encode()).hexdigest()))
    return recs

orig = read_fa(orig_fa)
srt = read_fa(sort_fa)
by_hash = {}
for name, ln, h in orig:
    by_hash.setdefault((ln, h), []).append(name)

with open(out_tsv, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["scaffold_id", "orig_contig_id", "length_bp"])
    matched = 0
    for sname, sln, sh in srt:
        cands = by_hash.get((sln, sh), [])
        oname = cands.pop(0) if cands else "UNMATCHED"
        if oname != "UNMATCHED":
            matched += 1
        w.writerow([sname, oname, sln])
print(f"[OK] scaffold_to_orig_contig.tsv: {matched}/{len(srt)} scaffolds mapped exactly by md5")
PY
    else
        echo "[SKIP] funannotate sort exists for ${sample}"
    fi

    # Step 2: Soft-mask repeats (tantan)
    if [[ ! -s "${masked}" ]]; then
        echo "[RUN] funannotate mask (cpus=${THREADS_USE})"
        pixi run -e annotate funannotate mask \
            -i "${sorted}" -o "${masked}" --cpus "${THREADS_USE}" \
            2>&1 | tee "${LOG_DIR}/${sample}_fun_mask.log"
    else
        echo "[SKIP] funannotate mask exists for ${sample}"
    fi

    # Step 3: Gene prediction (using local pre-trained augustus species 'cryptococcus' + H99+JEC21 proteins + local eukaryota BUSCO DB)
    if [[ ! -s "${pred_prot}" ]]; then
        echo "[RUN] funannotate predict (augustus=cryptococcus, busco_db=eukaryota, cpus=${THREADS_USE})"
        pixi run -e annotate bash -c "
            export FUNANNOTATE_DB='${FUNANNOTATE_DB}'
            funannotate predict \
                -i '${masked}' \
                -o '${pred_dir}' \
                --species 'Cryptococcus neoformans' \
                --isolate '${sample}' \
                --name 'CNAD_' \
                --protein_evidence '${COMB_PROT}' \
                --augustus_species cryptococcus \
                --busco_db eukaryota \
                --min_training_models 100 \
                --cpus ${THREADS_USE}
        " 2>&1 | tee "${LOG_DIR}/${sample}_fun_predict.log"
    else
        echo "[SKIP] funannotate predict exists for ${sample}"
    fi

    # Step 4: Functional annotation (local Pfam, dbCAN/CAZy, MEROPS, UniProt, GO, Gene2Product)
    if [[ ! -s "${ann_prot}" ]]; then
        echo "[RUN] funannotate annotate (local DBs, cpus=${THREADS_USE})"
        pixi run -e annotate bash -c "
            export FUNANNOTATE_DB='${FUNANNOTATE_DB}'
            funannotate annotate \
                -i '${pred_dir}' \
                --busco_db eukaryota \
                --cpus ${THREADS_USE}
        " 2>&1 | tee "${LOG_DIR}/${sample}_fun_annotate.log"
    else
        echo "[SKIP] funannotate annotate exists for ${sample}"
    fi

    # Pick final proteins FASTA
    final_prot="${ann_prot}"
    [[ -s "${final_prot}" ]] || final_prot="${pred_prot}"
    if [[ ! -s "${final_prot}" ]]; then
        echo "[ERROR] No Funannotate proteins FASTA found for ${sample}" >&2
        exit 1
    fi

    # Step 5: KofamScan (exec_annotation)
    kofam_out="${kdir}/${sample}_kofam.tsv"
    kofam_sig="${kdir}/${sample}_kofam_sig.tsv"
    if [[ ! -s "${kofam_out}" ]]; then
        echo "[RUN] KofamScan exec_annotation (cpus=${THREADS_USE})"
        pixi run -e annotate exec_annotation \
            -o "${kofam_out}" \
            -p "${KOFAM_PROFILES}" \
            -k "${KOFAM_KOLIST}" \
            --cpu "${THREADS_USE}" \
            -f detail-tsv \
            "${final_prot}" 2>&1 | tee "${LOG_DIR}/${sample}_kofamscan.log"
    else
        echo "[SKIP] KofamScan exists for ${sample}"
    fi
    awk -F'\t' '$1=="*"' "${kofam_out}" > "${kofam_sig}" || true

    # Step 6: Proteome-wide PHI-base v4.19 DIAMOND blastp
    phi_raw="${RESULT_DIR}/virulence/${sample}_proteome_phibase_raw.tsv"
    if [[ ! -s "${phi_raw}" ]]; then
        echo "[RUN] Proteome DIAMOND blastp vs PHI-base v4.19"
        pixi run -e pathogen diamond blastp \
            -d "${PHIBASE_DIR}/phi-base_v4-19.dmnd" \
            -q "${final_prot}" \
            -o "${phi_raw}" \
            --outfmt 6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qcovhsp scovhsp \
            -e 1e-10 --id 50 --query-cover 60 --subject-cover 60 --max-target-seqs 1 \
            --sensitive --threads "${THREADS_USE}"
    fi

    # Step 7: Build compact annotation + SubA/SubD gene partition + local ortholog completeness summary
    echo "[RUN] Building annotation summary JSON + PHI-base join + H99/JEC21 completeness"
    pixi run -e pathogen diamond blastp \
        -d "${RESULT_DIR}/afr/jec21_prot.dmnd" \
        -q "${final_prot}" \
        -o "${fdir}/${sample}_vs_jec21.tsv" \
        --outfmt 6 qseqid sseqid pident qcovhsp scovhsp evalue \
        -e 1e-10 --id 50 --max-target-seqs 1 --threads "${THREADS_USE}" >/dev/null 2>&1

    if [[ ! -s "${fdir}/h99_prot.dmnd" ]]; then
        pixi run -e pathogen diamond makedb --in "${REF_H99_DIR}/GCF_000149245.1_protein.faa" -d "${fdir}/h99_prot" >/dev/null 2>&1
    fi
    pixi run -e pathogen diamond blastp \
        -d "${fdir}/h99_prot.dmnd" \
        -q "${final_prot}" \
        -o "${fdir}/${sample}_vs_h99.tsv" \
        --outfmt 6 qseqid sseqid pident qcovhsp scovhsp evalue \
        -e 1e-10 --id 50 --max-target-seqs 1 --threads "${THREADS_USE}" >/dev/null 2>&1

    python3 - "${sample}" "${fdir}" "${masked}" "${pred_dir}" "${final_prot}" "${map_tsv}" \
        "${kofam_sig}" "${phi_raw}" "${PHIBASE_DIR}/phi-base_v4-19_2026-03-25.csv" <<'PY'
import csv, json, pathlib, re, sys
from collections import Counter

sample, fdir, masked_fa, pred_dir, final_prot, map_tsv, kofam_sig, phi_raw, phi_csv = sys.argv[1:10]
fdir = pathlib.Path(fdir)
pred_dir = pathlib.Path(pred_dir)

# 1. Masked repeat %
tot_bp = masked_bp = 0
with open(masked_fa) as f:
    for line in f:
        if line.startswith(">"):
            continue
        s = line.strip()
        tot_bp += len(s)
        masked_bp += sum(1 for c in s if c.islower())

# 2. Load scaffold -> orig contig -> subgenome (A / D / ambig)
def fa_ids(path):
    ids = set()
    p = pathlib.Path(path)
    if p.exists():
        with open(p) as f:
            for line in f:
                if line.startswith(">"):
                    ids.add(line[1:].strip().split()[0])
    return ids

subA_ids = fa_ids(f"result/subgenomes/{sample}_subA.fasta")
subD_ids = fa_ids(f"result/subgenomes/{sample}_subD.fasta")
scaf_to_sub = {}
with open(map_tsv) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        oc = r["orig_contig_id"]
        if oc in subA_ids:
            scaf_to_sub[r["scaffold_id"]] = "SubA_H99"
        elif oc in subD_ids:
            scaf_to_sub[r["scaffold_id"]] = "SubD_JEC21"
        else:
            scaf_to_sub[r["scaffold_id"]] = "Ambiguous"

# 3. Parse GFF3 for gene/mRNA/tRNA counts and subgenome assignment
gff_candidates = list((pred_dir / "annotate_results").glob("*.gff3")) + list((pred_dir / "predict_results").glob("*.gff3"))
gff_path = gff_candidates[0] if gff_candidates else None
n_genes = n_mrna = n_trna = 0
gene_sub = Counter()
if gff_path:
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split("\t")
            if len(p) < 9:
                continue
            if p[2] == "gene":
                n_genes += 1
                gene_sub[scaf_to_sub.get(p[0], "Ambiguous")] += 1
            elif p[2] == "mRNA":
                n_mrna += 1
            elif p[2] == "tRNA":
                n_trna += 1

# 4. Annotation counts from annotations.txt if present
ann_txt = list((pred_dir / "annotate_results").glob("*.annotations.txt"))
pfam_genes = cazy_genes = merops_genes = go_genes = ipr_genes = product_named = 0
if ann_txt:
    with open(ann_txt[0], encoding="utf-8", errors="replace") as f:
        rd = csv.DictReader(f, delimiter="\t")
        for r in rd:
            if (r.get("PFAM") or "").strip(): pfam_genes += 1
            if (r.get("CAZyme") or "").strip(): cazy_genes += 1
            if (r.get("MEROPS") or r.get("Protease") or "").strip(): merops_genes += 1
            if (r.get("GO Terms") or "").strip(): go_genes += 1
            if (r.get("InterPro") or "").strip(): ipr_genes += 1
            prod = (r.get("Product") or "").strip().lower()
            if prod and prod != "hypothetical protein": product_named += 1

# 5. KofamScan unique genes & KOs
kofam_genes = set()
kofam_kos = set()
with open(kofam_sig) as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        if len(p) >= 3:
            kofam_genes.add(p[1])
            kofam_kos.add(p[2])

# 6. Join proteome PHI-base v4.19
phi_meta = {}
with open(phi_csv, encoding="utf-8-sig", errors="replace", newline="") as f:
    rd = csv.reader(f)
    h1 = next(rd); next(rd)
    i_phi = h1.index("PHI_MolConn_ID")
    i_pid = h1.index("ProteinID")
    i_sp = h1.index("Pathogen_species")
    i_g = h1.index("Gene_name")
    i_ph = h1.index("Phenotype_of_mutant")
    i_dis = h1.index("Disease_name")
    for row in rd:
        m = {
            "phi_id": row[i_phi] if i_phi < len(row) else "",
            "species": row[i_sp] if i_sp < len(row) else "",
            "gene": row[i_g] if i_g < len(row) else "",
            "phenotype": row[i_ph] if i_ph < len(row) else "",
            "disease": row[i_dis] if i_dis < len(row) else "",
        }
        if m["phi_id"]: phi_meta[m["phi_id"]] = m
        if i_pid < len(row) and row[i_pid]: phi_meta[row[i_pid].strip()] = m

phi_rows = []
phi_phens = Counter()
phi_sps = Counter()
with open(phi_raw) as f:
    for line in f:
        p = line.rstrip("\n").split("\t")
        sseqid = p[1]
        m = phi_meta.get(sseqid)
        if not m:
            mm = re.search(r"PHI:\d+", sseqid)
            m = phi_meta.get(mm.group(0)) if mm else None
        if not m:
            m = {"phi_id": "", "species": "unknown", "gene": "", "phenotype": "unknown", "disease": ""}
        phi_phens[m["phenotype"]] += 1
        phi_sps[m["species"]] += 1
        phi_rows.append({
            "protein_id": p[0], "phi_id": m["phi_id"], "sseqid": sseqid,
            "pident": float(p[2]), "qcov_pct": float(p[12]), "scov_pct": float(p[13]),
            "gene": m["gene"], "species": m["species"], "phenotype": m["phenotype"], "disease": m["disease"],
        })

with open(f"result/virulence/{sample}_proteome_phibase.tsv", "w", newline="") as f:
    if phi_rows:
        w = csv.DictWriter(f, fieldnames=list(phi_rows[0].keys()), delimiter="\t")
        w.writeheader(); w.writerows(phi_rows)

# 7. Local proteome completeness (unique H99 / JEC21 reference proteins covered)
def count_ref_hits(tsv):
    refs = set()
    with open(tsv) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if float(p[2]) >= 50.0 and float(p[4]) >= 50.0:
                refs.add(p[1])
    return len(refs)

h99_cov = count_ref_hits(fdir / f"{sample}_vs_h99.tsv")
jec21_cov = count_ref_hits(fdir / f"{sample}_vs_jec21.tsv")

summary = {
    "sample": sample,
    "assembly_bp": tot_bp,
    "masked_bp": masked_bp,
    "masked_pct": round(100.0 * masked_bp / tot_bp, 2) if tot_bp else 0.0,
    "total_genes": n_genes,
    "total_mrnas": n_mrna,
    "total_trnas": n_trna,
    "genes_by_subgenome": dict(gene_sub),
    "functional_annotation": {
        "pfam_genes": pfam_genes,
        "cazyme_genes": cazy_genes,
        "merops_genes": merops_genes,
        "go_genes": go_genes,
        "interpro_genes": ipr_genes,
        "named_products": product_named,
        "kofam_sig_genes": len(kofam_genes),
        "kofam_unique_kos": len(kofam_kos),
    },
    "proteome_phibase": {
        "total_hits": len(phi_rows),
        "by_phenotype": dict(phi_phens.most_common(12)),
        "top_species": dict(phi_sps.most_common(10)),
    },
    "local_reference_proteome_completeness": {
        "h99_unique_proteins_hit_ge50id_50cov": h99_cov,
        "jec21_unique_proteins_hit_ge50id_50cov": jec21_cov,
    },
    "outputs": {
        "gff3": str(gff_path) if gff_path else "",
        "proteins_fa": final_prot,
        "annotations_txt": str(ann_txt[0]) if ann_txt else "",
        "kofam_sig_tsv": kofam_sig,
        "proteome_phibase_tsv": f"result/virulence/{sample}_proteome_phibase.tsv",
        "scaffold_to_orig_contig_tsv": map_tsv,
    },
}
with open(fdir / f"{sample}_annotation_summary.json", "w") as f:
    json.dump(summary, f, indent=2)
print(json.dumps(summary, indent=2))
PY
    echo "[DONE] Step 6A complete for ${sample}"
done
