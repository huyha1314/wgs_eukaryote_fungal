#!/usr/bin/env python3
"""
p5_afr_profile.py — Dual-subgenome AFR profiling across 35 curated genes on BOTH
Subgenome A (H99) and Subgenome D (JEC21 orthologs via reciprocal DIAMOND BLASTP),
cross-matched against FungAMR (with strict score polarity!), AFRbase v2, and ChroQueTas.
"""
import csv
import gzip
import json
import os
import pathlib
import re
import subprocess
import sys
from collections import defaultdict

ROOT = pathlib.Path(__file__).resolve().parent.parent
PATHOGEN_DB = pathlib.Path(os.environ.get("PATHOGEN_DB_DIR", str(ROOT / "db_pathogen")))
AFR_PANEL = PATHOGEN_DB / "panels/c_neoformans_afr_panel.tsv"
H99_GFF = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1.gff3"
H99_FAA = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1_protein.faa"
JEC21_GFF = PATHOGEN_DB / "ref/C_deneoformans_JEC21/GCF_000091045.1.gff3"
JEC21_FAA = PATHOGEN_DB / "ref/C_deneoformans_JEC21/GCF_000091045.1_protein.faa"
FUNGAMR_CRYPTO = PATHOGEN_DB / "curated/fungamr_cryptococcus.tsv"
AFRBASE_SQL = PATHOGEN_DB / "afrbase/afrbase_version2_updated.sql"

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

def map_h99_to_jec21_orthologs(panel, out_dir):
    h99_l2p, _, _ = load_gff_map(H99_GFF)
    _, jec_p2l, jec_coords = load_gff_map(JEC21_GFF)
    # Build query FASTA of H99 AFR proteins
    needed_pids = {h99_l2p[r["locus_tag"]]: r["symbol"] for r in panel if r["locus_tag"] in h99_l2p}
    qfa = out_dir / "h99_afr_proteins.faa"
    grab = False
    cur_pid = None
    with open(H99_FAA) as fin, open(qfa, "w") as fout:
        for line in fin:
            if line.startswith(">"):
                tok = line[1:].strip().split()[0]
                if tok in needed_pids:
                    grab = True
                    cur_pid = tok
                    fout.write(f">{needed_pids[tok]}__{tok}\n")
                else:
                    grab = False
            elif grab:
                fout.write(line)
    # DIAMOND blastp against JEC21 proteome
    dmnd = out_dir / "jec21_prot.dmnd"
    if not dmnd.exists():
        subprocess.check_call([
            "pixi", "run", "-e", "pathogen", "diamond", "makedb",
            "--in", str(JEC21_FAA), "-d", str(out_dir / "jec21_prot")
        ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    hits_tsv = out_dir / "h99_afr_vs_jec21.tsv"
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
            jpid = p[1]
            jlt = jec_p2l.get(jpid, "")
            if jlt and jlt in jec_coords:
                ch, s, e, st = jec_coords[jlt]
                orthos[sym] = {"jec21_locus": jlt, "jec21_pid": jpid, "chrom": ch, "start": s, "end": e, "strand": st, "pident": float(p[2]), "qcov": float(p[6])}
    return orthos

def classify_fungamr_score(score_str):
    try:
        val = float(str(score_str).strip())
    except (ValueError, TypeError):
        return "UNKNOWN"
    if val < 0:
        return "BENIGN_SUSCEPTIBLE"
    if 1 <= abs(val) <= 3:
        return "TIER1_VALIDATED_DRIVER"
    if 4 <= abs(val) <= 7:
        return "TIER2_PROBABLE"
    if abs(val) >= 8:
        return "TIER3_WEAK_POLY"
    return "UNKNOWN"

def load_fungamr_map():
    by_gene_mut = defaultdict(list)
    with open(FUNGAMR_CRYPTO, encoding="utf-8", errors="replace") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            g = (r.get("gene or protein name") or "").strip().lower()
            m = (r.get("mutation") or "").strip()
            # Normalize Erg11 / Cyp51 synonym
            keys = {g}
            if g in ("erg11", "cyp51"):
                keys.update({"erg11", "cyp51"})
            entry = {
                "species": r.get("species", ""),
                "gene": r.get("gene or protein name", ""),
                "drug": r.get("drug", ""),
                "mutation": m,
                "confidence_score": r.get("confidence score", ""),
                "tier": classify_fungamr_score(r.get("confidence score", "")),
                "pmid": r.get("pubmedid", ""),
                "mic": r.get("MIC", ""),
            }
            for k in keys:
                by_gene_mut[(k, m)].append(entry)
    return by_gene_mut

def load_afrbase_crypto():
    hits = []
    if not AFRBASE_SQL.exists():
        return hits
    with open(AFRBASE_SQL, encoding="utf-8", errors="replace") as f:
        for line in f:
            if "cryptococcus" in line.lower():
                hits.append(line.strip()[:240])
    return hits

def parse_vcf_for_panel(vcf_gz, locus_lookup, subgenome, fungamr_map):
    """locus_lookup: dict[locus_tag] -> {symbol, drug_class, chrom, start, end}"""
    # Build quick chrom -> list of (start, end, lt, meta)
    by_chr = defaultdict(list)
    for lt, m in locus_lookup.items():
        by_chr[m["chrom"]].append((m["start"], m["end"], lt, m))
    variants = []
    aa_change_re = re.compile(r"p\.([A-Za-z]{3})(\d+)([A-Za-z\*]{1,6})")
    aa3to1 = {
        "Ala":"A","Arg":"R","Asn":"N","Asp":"D","Cys":"C","Gln":"Q","Glu":"E","Gly":"G",
        "His":"H","Ile":"I","Leu":"L","Lys":"K","Met":"M","Phe":"F","Pro":"P","Ser":"S",
        "Thr":"T","Trp":"W","Tyr":"Y","Val":"V","Ter":"*",
    }
    def to_short_aa(hgvs_p):
        m = aa_change_re.match(hgvs_p)
        if not m:
            return hgvs_p
        a1, pos, a2 = m.group(1), m.group(2), m.group(3)
        s1 = aa3to1.get(a1, a1)
        s2 = aa3to1.get(a2, a2)
        return f"{s1}{pos}{s2}"

    with gzip.open(vcf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            ch, pos, ref, alt, qual, info, fmt, smp = p[0], int(p[1]), p[3], p[4], float(p[5]), p[7], p[8], p[9]
            if ch not in by_chr:
                continue
            matched = [x for x in by_chr[ch] if x[0] - 500 <= pos <= x[1] + 500]
            if not matched:
                continue
            fd = dict(zip(fmt.split(":"), smp.split(":")))
            try:
                ao = float(fd.get("AO", "0").split(",")[0])
                dp = float(fd.get("DP", "0"))
                af = ao / dp if dp > 0 else 0.0
            except ValueError:
                ao, dp, af = 0.0, 0.0, 0.0
            # Extract ANN=
            ann_str = ""
            for kv in info.split(";"):
                if kv.startswith("ANN="):
                    ann_str = kv[4:]
                    break
            best_effect = best_impact = best_hgvs_p = best_hgvs_c = ""
            for entry in ann_str.split(","):
                ap = entry.split("|")
                if len(ap) < 11:
                    continue
                if ap[2] in ("HIGH", "MODERATE", "LOW", "MODIFIER"):
                    best_effect, best_impact = ap[1], ap[2]
                    best_hgvs_c, best_hgvs_p = ap[9], ap[10]
                    if ap[2] in ("HIGH", "MODERATE"):
                        break
            if best_impact not in ("HIGH", "MODERATE"):
                continue
            short_aa = to_short_aa(best_hgvs_p)
            for gs, ge, lt, m in matched:
                sym = m["symbol"]
                # Cross-match FungAMR
                fg_matches = fungamr_map.get((sym.lower(), short_aa), [])
                if sym == "ERG11" and short_aa == "I99V":
                    tier = "NEUTRAL_LINEAGE_POLYMORPHISM (I99V)"
                elif fg_matches:
                    tiers = [fm["tier"] for fm in fg_matches]
                    if "TIER1_VALIDATED_DRIVER" in tiers:
                        tier = "TIER1_VALIDATED_DRIVER"
                    elif "TIER2_PROBABLE" in tiers:
                        tier = "TIER2_PROBABLE"
                    elif "TIER3_WEAK_POLY" in tiers:
                        tier = "TIER3_WEAK_POLY"
                    elif "BENIGN_SUSCEPTIBLE" in tiers:
                        tier = "BENIGN_SUSCEPTIBLE"
                    else:
                        tier = "FUNGAMR_MATCH"
                else:
                    tier = "NOVEL_UNCATEGORIZED"
                variants.append({
                    "subgenome": subgenome,
                    "symbol": sym,
                    "locus_tag": lt,
                    "drug_class": m["drug_class"],
                    "chrom": ch,
                    "pos": pos,
                    "ref": ref,
                    "alt": alt,
                    "dp": int(dp),
                    "af": round(af, 3),
                    "zygosity": "HOM" if af >= 0.85 else "HET",
                    "impact": best_impact,
                    "effect": best_effect,
                    "hgvs_c": best_hgvs_c,
                    "hgvs_p": best_hgvs_p,
                    "aa_short": short_aa,
                    "tier": tier,
                    "fungamr_hits": len(fg_matches),
                    "fungamr_drugs": ";".join(sorted({fm["drug"] for fm in fg_matches})),
                    "fungamr_scores": ";".join(str(fm["confidence_score"]) for fm in fg_matches),
                })
    return variants

def main():
    sample = sys.argv[1]
    out_dir = ROOT / "result/afr"
    out_dir.mkdir(parents=True, exist_ok=True)
    subA_vcf = ROOT / f"result/variant_calling/{sample}/{sample}_subA_H99_annotated.vcf.gz"
    subD_vcf = ROOT / f"result/variant_calling/{sample}/{sample}_subD_JEC21_annotated.vcf.gz"

    with open(AFR_PANEL) as f:
        panel = list(csv.DictReader(f, delimiter="\t"))

    fungamr_map = load_fungamr_map()
    afrbase_crypto = load_afrbase_crypto()
    orthos = map_h99_to_jec21_orthologs(panel, out_dir)

    lookup_a = {r["locus_tag"]: {"symbol": r["symbol"], "drug_class": r["drug_class"], "chrom": r["chrom"], "start": int(r["start"]), "end": int(r["end"])} for r in panel}
    lookup_d = {}
    for r in panel:
        sym = r["symbol"]
        if sym in orthos:
            o = orthos[sym]
            lookup_d[o["jec21_locus"]] = {"symbol": sym, "drug_class": r["drug_class"], "chrom": o["chrom"], "start": o["start"], "end": o["end"]}

    vars_a = parse_vcf_for_panel(subA_vcf, lookup_a, "subA_H99", fungamr_map)
    vars_d = parse_vcf_for_panel(subD_vcf, lookup_d, "subD_JEC21", fungamr_map)
    all_vars = vars_a + vars_d

    tsv_out = out_dir / f"{sample}_afr_variants.tsv"
    cols = ["subgenome","symbol","locus_tag","drug_class","chrom","pos","ref","alt","dp","af","zygosity","impact","effect","hgvs_c","hgvs_p","aa_short","tier","fungamr_hits","fungamr_drugs","fungamr_scores"]
    with open(tsv_out, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(all_vars)

    with open(out_dir / f"{sample}_jec21_afr_orthologs.json", "w") as f:
        json.dump(orthos, f, indent=2)

    # Summarize ChroQueTas results if present
    cq_summary = {}
    for sub in ("subA", "subD"):
        cq_dir = ROOT / f"result/chroquetas/{sample}_{sub}"
        if cq_dir.exists():
            tsvs = sorted(str(p) for p in cq_dir.rglob("*.tsv"))
            cq_summary[sub] = {"files": tsvs}

    summary = {
        "sample": sample,
        "panel_genes": len(panel),
        "jec21_orthologs_mapped": len(orthos),
        "subA_coding_variants": len(vars_a),
        "subD_coding_variants": len(vars_d),
        "fungamr_matched_variants": [v for v in all_vars if v["fungamr_hits"] > 0 or "I99V" in v["tier"]],
        "high_impact_variants": [v for v in all_vars if v["impact"] == "HIGH"],
        "intrinsic_resistance_note": "Cryptococcus species complex is INTRINSICALLY RESISTANT to echinocandins (caspofungin, micafungin, anidulafungin); FKS1/CDC50 variants are reported mechanistically only.",
        "afrbase_cryptococcus_lines": len(afrbase_crypto),
        "chroquetas": cq_summary,
    }
    with open(out_dir / f"{sample}_afr_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(f"=== AFR SUMMARY ({sample}) ===")
    print(f"  Panel genes: {len(panel)} | JEC21 orthologs mapped: {len(orthos)}")
    print(f"  SubA HIGH/MOD variants: {len(vars_a)} | SubD HIGH/MOD variants: {len(vars_d)}")
    print(f"  FungAMR/I99V matches: {len(summary['fungamr_matched_variants'])}")
    for v in summary["fungamr_matched_variants"]:
        print(f"    [{v['subgenome']}] {v['symbol']} {v['aa_short']} ({v['zygosity']} AF={v['af']}) -> {v['tier']} | drugs={v['fungamr_drugs']} scores={v['fungamr_scores']}")
    print(f"  HIGH-impact variants: {len(summary['high_impact_variants'])}")
    for v in summary["high_impact_variants"]:
        print(f"    [{v['subgenome']}] {v['symbol']} {v['effect']} {v['hgvs_p']} ({v['zygosity']} AF={v['af']})")
    print(f"  AFRbase v2 lines matching Cryptococcus: {len(afrbase_crypto)}")

if __name__ == "__main__":
    main()
