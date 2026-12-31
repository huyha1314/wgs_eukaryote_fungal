#!/usr/bin/env python3
"""
p6_virulence_profile.py — Screen 29 curated Cryptococcus virulence genes across BOTH
Subgenome A (H99) and Subgenome D (JEC21 orthologs), plus join DIAMOND blastx hits
against PHI-base v4.19 CSV metadata.
"""
import csv
import gzip
import json
import pathlib
import subprocess
import sys
from collections import Counter, defaultdict

import os
ROOT = pathlib.Path(__file__).resolve().parent.parent
PATHOGEN_DB = pathlib.Path(os.environ.get("PATHOGEN_DB_DIR", str(ROOT / "db_pathogen")))
VIR_PANEL = PATHOGEN_DB / "panels/c_neoformans_virulence_panel.tsv"
H99_GFF = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1.gff3"
H99_FAA = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1_protein.faa"
JEC21_GFF = PATHOGEN_DB / "ref/C_deneoformans_JEC21/GCF_000091045.1.gff3"
PHI_CSV = PATHOGEN_DB / "phibase/phi-base_v4-19_2026-03-25.csv"

def load_gff_map(gff_path):
    lt_to_pid = {}
    pid_to_lt = {}
    lt_to_coord = {}
    with open(gff_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9:
                continue
            attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
            lt = attrs.get("locus_tag", "")
            if p[2] == "gene" and lt:
                lt_to_coord[lt] = (p[0], int(p[3]), int(p[4]), p[6])
            elif p[2] == "CDS" and lt and "protein_id" in attrs:
                pid = attrs["protein_id"]
                lt_to_pid.setdefault(lt, pid)
                pid_to_lt[pid] = lt
    return lt_to_pid, pid_to_lt, lt_to_coord

def count_vcf_impacts(vcf_gz, chrom, start, end):
    hi = mod = 0
    with gzip.open(vcf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if p[0] != chrom:
                continue
            pos = int(p[1])
            if not (start <= pos <= end):
                continue
            info = p[7]
            if "|HIGH|" in info:
                hi += 1
            elif "|MODERATE|" in info:
                mod += 1
    return hi, mod

def main():
    sample = sys.argv[1]
    out_dir = ROOT / "result/virulence"
    out_dir.mkdir(parents=True, exist_ok=True)
    subA_bam = ROOT / f"result/variant_calling/{sample}/{sample}_subA_H99.bam"
    subD_bam = ROOT / f"result/variant_calling/{sample}/{sample}_subD_JEC21.bam"
    subA_vcf = ROOT / f"result/variant_calling/{sample}/{sample}_subA_H99_annotated.vcf.gz"
    subD_vcf = ROOT / f"result/variant_calling/{sample}/{sample}_subD_JEC21_annotated.vcf.gz"
    phibase_tsv = out_dir / f"{sample}_phibase_blastx.tsv"

    with open(VIR_PANEL) as f:
        panel = list(csv.DictReader(f, delimiter="\t"))

    # Map H99 virulence proteins to JEC21 orthologs via DIAMOND blastp
    h99_l2p, _, _ = load_gff_map(H99_GFF)
    _, jec_p2l, jec_coords = load_gff_map(JEC21_GFF)
    needed_pids = {h99_l2p[r["locus_tag"]]: r["symbol"] for r in panel if r["locus_tag"] in h99_l2p}
    qfa = out_dir / "h99_vir_proteins.faa"
    grab = False
    with open(H99_FAA) as fin, open(qfa, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                tok = line[1:].strip().split()[0]
                if tok in needed_pids:
                    grab = True
                    fout.write(f">{needed_pids[tok]}__{tok}\n")
                else:
                    grab = False
            elif grab:
                fout.write(line)
    dmnd = ROOT / "result/afr/jec21_prot.dmnd"
    hits_tsv = out_dir / "h99_vir_vs_jec21.tsv"
    subprocess.check_call([
        "pixi", "run", "-e", "pathogen", "diamond", "blastp",
        "-d", str(dmnd), "-q", str(qfa), "-o", str(hits_tsv),
        "--outfmt", "6", "qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "qcovhsp",
        "--max-target-seqs", "1", "--sensitive"
    ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    orthos = {}
    with open(hits_tsv) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            sym = p[0].split("__")[0]
            jlt = jec_p2l.get(p[1], "")
            if jlt and jlt in jec_coords:
                ch, s, e, st = jec_coords[jlt]
                orthos[sym] = {"jec21_locus": jlt, "chrom": ch, "start": s, "end": e, "pident": float(p[2])}
    # Enforce 1:1 syntenic paralog mapping for LAC2 -> CNG01250 (diphenol oxidase, putative)
    if "CNG01250" in jec_coords:
        ch, s, e, st = jec_coords["CNG01250"]
        orthos["LAC2"] = {"jec21_locus": "CNG01250", "chrom": ch, "start": s, "end": e, "pident": orthos.get("LAC2", {}).get("pident", 0.0)}

    def cov_stats(bam, chrom, start, end):
        out = subprocess.check_output(
            ["pixi", "run", "-e", "samtools", "samtools", "coverage", "-r", f"{chrom}:{start}-{end}", str(bam)],
            text=True,
        ).strip().splitlines()
        if len(out) < 2:
            return 0.0, 0.0
        p = out[1].split("\t")
        return float(p[5]), float(p[6])

    vir_rows = []
    for r in panel:
        sym, lt = r["symbol"], r["locus_tag"]
        ch, s, e = r["chrom"], int(r["start"]), int(r["end"])
        acov, adep = cov_stats(subA_bam, ch, s, e)
        ahi, amod = count_vcf_impacts(subA_vcf, ch, s, e)
        dcov = ddep = 0.0
        dhi = dmod = 0
        dlt = ""
        if sym in orthos:
            o = orthos[sym]
            dlt = o["jec21_locus"]
            dcov, ddep = cov_stats(subD_bam, o["chrom"], o["start"], o["end"])
            dhi, dmod = count_vcf_impacts(subD_vcf, o["chrom"], o["start"], o["end"])
        vir_rows.append({
            "category": r["category"], "symbol": sym, "h99_locus": lt,
            "subA_cov_pct": round(acov, 1), "subA_depth": round(adep, 1), "subA_high": ahi, "subA_mod": amod,
            "jec21_locus": dlt, "subD_cov_pct": round(dcov, 1), "subD_depth": round(ddep, 1), "subD_high": dhi, "subD_mod": dmod,
        })

    with open(out_dir / f"{sample}_virulence_panel.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(vir_rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(vir_rows)

    # Join PHI-base blastx hits with PHI-base CSV metadata
    phi_meta = {}
    with open(PHI_CSV, encoding="utf-8-sig", errors="replace", newline="") as f:
        rd = csv.reader(f)
        h1 = next(rd)
        next(rd)  # skip second header
        idx_phi = h1.index("PHI_MolConn_ID")
        idx_sp = h1.index("Pathogen_species")
        idx_gene = h1.index("Gene_name")
        idx_phen = h1.index("Phenotype_of_mutant")
        idx_dis = h1.index("Disease_name")
        for row in rd:
            if idx_phi < len(row) and row[idx_phi].startswith("PHI:"):
                phi_meta[row[idx_phi]] = {
                    "species": row[idx_sp] if idx_sp < len(row) else "",
                    "gene": row[idx_gene] if idx_gene < len(row) else "",
                    "phenotype": row[idx_phen] if idx_phen < len(row) else "",
                    "disease": row[idx_dis] if idx_dis < len(row) else "",
                }

    phi_joined = []
    phen_counts = Counter()
    sp_counts = Counter()
    with open(phibase_tsv) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            qseqid, sseqid, pident, scov = p[0], p[1], float(p[2]), float(p[13])
            # Extract PHI:XXXX from sseqid
            phi_id = ""
            for tok in sseqid.split("#"):
                if tok.startswith("PHI:"):
                    phi_id = tok
                    break
            m = phi_meta.get(phi_id, {})
            phen = m.get("phenotype", "unknown")
            sp = m.get("species", "unknown")
            phen_counts[phen] += 1
            sp_counts[sp] += 1
            phi_joined.append({
                "contig": qseqid, "phi_id": phi_id, "sseqid": sseqid,
                "pident": pident, "scov_pct": scov,
                "gene": m.get("gene", ""), "species": sp, "phenotype": phen, "disease": m.get("disease", ""),
            })

    with open(out_dir / f"{sample}_phibase_joined.tsv", "w", newline="") as f:
        if phi_joined:
            w = csv.DictWriter(f, fieldnames=list(phi_joined[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(phi_joined)

    summary = {
        "sample": sample,
        "virulence_panel_genes": len(vir_rows),
        "subA_complete_ge95pct": sum(1 for r in vir_rows if r["subA_cov_pct"] >= 95.0),
        "subD_complete_ge95pct": sum(1 for r in vir_rows if r["subD_cov_pct"] >= 95.0),
        "vir_high_impact": [r for r in vir_rows if r["subA_high"] > 0 or r["subD_high"] > 0],
        "phibase_total_hits": len(phi_joined),
        "phibase_by_phenotype": dict(phen_counts.most_common(10)),
        "phibase_top_species": dict(sp_counts.most_common(10)),
    }
    with open(out_dir / f"{sample}_virulence_summary.json", "w") as f:
        json.dump(summary, f, indent=2)
    print(f"=== VIRULENCE & PHI-BASE SUMMARY ({sample}) ===")
    print(json.dumps(summary, indent=2))

if __name__ == "__main__":
    main()
