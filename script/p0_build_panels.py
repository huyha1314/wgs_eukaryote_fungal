#!/usr/bin/env python3
"""
p0_build_panels.py — Verify curated Cryptococcus neoformans H99 (GCF_000149245.1)
CNAG_ locus tags against GFF3 and locate ISHAM MLST GPD1 via in-silico PCR.

Outputs:
  db_pathogen/panels/c_neoformans_afr_panel.tsv
  db_pathogen/panels/c_neoformans_virulence_panel.tsv
  db_pathogen/panels/c_neoformans_mlst_mat.tsv
"""
import csv
import pathlib
import re
import sys

import os
ROOT = pathlib.Path(__file__).resolve().parent.parent
PATHOGEN_DB = pathlib.Path(os.environ.get("PATHOGEN_DB_DIR", str(ROOT / "db_pathogen")))
GFF3_PATH = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1.gff3"
FASTA_PATH = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1.fna"
OUT_DIR = PATHOGEN_DB / "panels"

AFR_PANEL = [
    ("ERG11", "CNAG_00040", "Azoles", "Target lanosterol 14-alpha demethylase"),
    ("AFR1", "CNAG_00730", "Azoles", "Major ABC efflux transporter"),
    ("AFR2", "CNAG_00869", "Azoles", "ABC efflux transporter"),
    ("MDR1", "CNAG_00796", "Azoles", "ABCB1/MDR-family ABC efflux transporter"),
    ("ERG3", "CNAG_00519", "Azoles/Polyenes", "C-5 sterol desaturase"),
    ("SRE1", "CNAG_04804", "Azoles", "Sterol regulatory element-binding protein"),
    ("HAP3", "CNAG_02215", "Azoles", "CCAAT-binding complex subunit"),
    ("HAP5", "CNAG_07680", "Azoles", "CCAAT-binding complex subunit"),
    ("HAP2", "CNAG_07435", "Azoles", "CCAAT-binding complex subunit"),
    ("YAP1", "CNAG_00239", "Azoles/Stress", "bZIP transcription factor"),
    ("FCY2", "CNAG_01681", "5-FC", "Purine-cytosine permease"),
    ("FCY1", "CNAG_00613", "5-FC", "Cytosine deaminase"),
    ("FUR1", "CNAG_02337", "5-FC", "Uracil phosphoribosyltransferase"),
    ("UXS1", "CNAG_03322", "5-FC", "UDP-glucuronic acid decarboxylase"),
    ("MSH2", "CNAG_00770", "Hypermutator/MDR", "DNA mismatch repair protein"),
    ("ERG2", "CNAG_00854", "Polyenes/Azoles", "C-8 sterol isomerase"),
    ("ERG5", "CNAG_06644", "Polyenes/Azoles", "C-22 sterol desaturase"),
    ("ERG6", "CNAG_03819", "Polyenes/Azoles", "Sterol 24-C-methyltransferase"),
    ("ERG24", "CNAG_00117", "Polyenes/Azoles", "Delta(14)-sterol reductase"),
    ("ERG25", "CNAG_01737", "Azoles", "C-4 methyl sterol oxidase"),
    ("FKS1", "CNAG_06508", "Echinocandins", "1,3-beta-glucan synthase catalytic subunit"),
    ("CDC50", "CNAG_06465", "Echinocandins/Polyenes", "Phospholipid flippase regulatory subunit (RefSeq labels 'transcription regulator'; verify via BLAST)"),
    ("URA6", "CNAG_05935", "5-FC", "UMP-CMP kinase (FungAMR)"),
    ("NRG1", "CNAG_05222", "Azoles/5-FC", "Transcriptional regulator Nrg1 (FungAMR)"),
    ("UGD1", "CNAG_04969", "5-FC", "UDP-glucose 6-dehydrogenase (FungAMR)"),
    ("AIF1", "CNAG_04521", "Azoles", "Apoptosis-inducing factor Aif1"),
    ("BCK1", "CNAG_04755", "Echinocandins/Azoles", "MAPKKK Bck1 (cell wall integrity)"),
    ("DPB2", "CNAG_06634", "5-FC", "DNA polymerase epsilon subunit B (FungAMR)"),
    ("PDR6", "CNAG_06909", "Azoles", "AFR3/PDR6 ABC transporter"),
    ("HAPX", "CNAG_01242", "Azoles/Iron", "bZIP transcription factor HapX"),
    ("CNA1", "CNAG_04796", "Azoles/Echinocandins", "Calcineurin catalytic subunit A1"),
    ("CNB1", "CNAG_00888", "Azoles/Echinocandins", "Calcineurin regulatory subunit B"),
    ("MLH1", "CNAG_02073", "Hypermutator/MDR", "DNA mismatch repair protein MLH1"),
    ("PMS1", "CNAG_07599", "Hypermutator/MDR", "DNA mismatch repair protein PMS1 (annotated PMS2 in H99 RefSeq)"),
    ("RAN1", "CNAG_06568", "Azoles/Signaling", "RAN protein kinase (97.7% aa id to JEC21 CNF04490)"),
]

VIRULENCE_PANEL = [
    ("CAP10", "CNAG_07554", "Capsule", "Capsule-associated protein (verified H99 GFF3; replaces retired CNAG_02628)"),
    ("CAP59", "CNAG_00721", "Capsule", "Capsule biosynthesis protein"),
    ("CAP60", "CNAG_00600", "Capsule", "Capsule biosynthesis protein"),
    ("CAP64", "CNAG_02885", "Capsule", "Capsule biosynthesis protein"),
    ("CAS3", "CNAG_03644", "Capsule", "Capsule O-acetylation protein"),
    ("CAS35", "CNAG_00746", "Capsule", "Capsule xylosyltransferase/glucuronylation"),
    ("UXS1", "CNAG_03322", "Capsule", "UDP-glucuronic acid decarboxylase"),
    ("UGD1", "CNAG_04969", "Capsule", "UDP-glucose dehydrogenase"),
    ("MAN1", "CNAG_04312", "Capsule", "Mannose-6-phosphate isomerase"),
    ("UGE1", "CNAG_00697", "Capsule", "UDP-glucose 4-epimerase"),
    ("LAC1", "CNAG_03465", "Melanin", "Laccase 1"),
    ("LAC2", "CNAG_03464", "Melanin", "Laccase 2"),
    ("VPH1", "CNAG_01106", "Melanin/pH", "V-type ATPase subunit a"),
    ("PLB1", "CNAG_06085", "Invasion/Exoenzymes", "Phospholipase B1"),
    ("URE1", "CNAG_05540", "Invasion/Exoenzymes", "Urease"),
    ("MPR1", "CNAG_04735", "CNS invasion", "Metalloprotease Mpr1"),
    ("CNA1", "CNAG_04796", "Thermotolerance/Signaling", "Calcineurin catalytic subunit"),
    ("CNB1", "CNAG_00888", "Thermotolerance/Signaling", "Calcineurin regulatory subunit"),
    ("RAS1", "CNAG_00293", "Thermotolerance/Signaling", "RAS1 GTPase"),
    ("HOG1", "CNAG_01523", "Stress/Signaling", "MAP kinase Hog1"),
    ("MPK1", "CNAG_04514", "Cell wall/Signaling", "MAP kinase Mpk1"),
    ("CFO1", "CNAG_06241", "Iron homeostasis", "Ferroxidase"),
    ("CFT1", "CNAG_06242", "Iron homeostasis", "Iron permease"),
    ("CIG1", "CNAG_01653", "Iron homeostasis", "Cytokine-inducing glycoprotein / hemophore"),
    ("CTR4", "CNAG_00979", "Copper homeostasis", "Copper transporter"),
    ("RIM101", "CNAG_05431", "Regulator/Capsule", "pH-response transcription factor Rim101"),
    ("GAT201", "CNAG_01551", "Regulator/Capsule", "GATA-family virulence regulator Gat201"),
    ("HAPX", "CNAG_01242", "Regulator/Iron", "bZIP transcription factor HapX"),
    ("NRG1", "CNAG_05222", "Regulator/Capsule", "Transcriptional regulator Nrg1"),
]

MLST_MAT_STATIC = [
    ("SXI1alpha", "CNAG_06814", "MATalpha", "MATalpha mating-type locus homeodomain"),
    ("STE20alpha", "CNAG_07408", "MATalpha", "MATalpha mating-type locus PAK kinase"),
    ("CAP59", "CNAG_00721", "ISHAM_MLST", "ISHAM 7-locus MLST"),
    ("LAC1", "CNAG_03465", "ISHAM_MLST", "ISHAM 7-locus MLST"),
    ("PLB1", "CNAG_06085", "ISHAM_MLST", "ISHAM 7-locus MLST"),
    ("SOD1", "CNAG_01019", "ISHAM_MLST", "ISHAM 7-locus MLST"),
    ("URA5", "CNAG_03196", "ISHAM_MLST", "ISHAM 7-locus MLST"),
    ("GPD1", "CNAG_06699", "ISHAM_MLST", "ISHAM 7-locus MLST; verified via in-silico PCR (709 bp amplicon)"),
]

GPD1_FWD = "CCACCGAACCCTTCTAGGATA"
GPD1_REV = "CTTCTTGGCACCTCCCTTGAG"


def revcomp(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]


def parse_attrs(attr_str: str) -> dict:
    out = {}
    for item in attr_str.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def load_gff3(gff_path: pathlib.Path):
    genes = {}
    gene_products = {}
    gene_id_to_locus = {}
    with gff_path.open("r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _src, ftype, start, end, _score, strand, _phase, attrs_raw = parts
            attrs = parse_attrs(attrs_raw)
            if ftype == "gene":
                lt = attrs.get("locus_tag") or attrs.get("old_locus_tag", "")
                gid = attrs.get("ID", "")
                if lt:
                    genes[lt] = {
                        "chrom": chrom,
                        "start": int(start),
                        "end": int(end),
                        "strand": strand,
                        "gene_name": attrs.get("Name", ""),
                        "description": attrs.get("description", ""),
                        "gene_id": gid,
                    }
                    if gid:
                        gene_id_to_locus[gid] = lt
            elif ftype in ("mRNA", "CDS"):
                lt = attrs.get("locus_tag", "")
                if not lt and "Parent" in attrs:
                    parent = attrs["Parent"].split(",")[0]
                    lt = gene_id_to_locus.get(parent, "")
                prod = attrs.get("product", "")
                if lt and prod and lt not in gene_products:
                    gene_products[lt] = prod
    for lt, info in genes.items():
        info["product"] = gene_products.get(lt, info["description"] or "N/A")
    return genes


def load_fasta(fa_path: pathlib.Path) -> dict:
    seqs = {}
    cur = None
    buf = []
    with fa_path.open("r") as fh:
        for line in fh:
            if line.startswith(">"):
                if cur is not None:
                    seqs[cur] = "".join(buf).upper()
                cur = line[1:].strip().split()[0]
                buf = []
            else:
                buf.append(line.strip())
    if cur is not None:
        seqs[cur] = "".join(buf).upper()
    return seqs


def hamming_hits(seq: str, motif: str, max_mm: int = 2):
    mlen = len(motif)
    hits = []
    if max_mm == 0:
        idx = seq.find(motif)
        while idx != -1:
            hits.append((idx, 0))
            idx = seq.find(motif, idx + 1)
        return hits
    # Partition motif into max_mm+1 chunks so any match with <= max_mm mismatches shares >=1 exact chunk
    k = max_mm + 1
    chunk_len = max(4, mlen // k)
    seen = set()
    for c_idx in range(k):
        start_off = c_idx * chunk_len
        anchor = motif[start_off : start_off + chunk_len] if c_idx < k - 1 else motif[start_off:]
        pos = seq.find(anchor)
        while pos != -1:
            start = pos - start_off
            if 0 <= start <= len(seq) - mlen and start not in seen:
                sub = seq[start : start + mlen]
                mm = sum(1 for a, b in zip(sub, motif) if a != b)
                if mm <= max_mm:
                    hits.append((start, mm))
                    seen.add(start)
            pos = seq.find(anchor, pos + 1)
    return hits


def find_gpd1_amplicon(seqs: dict, genes: dict):
    f_rc = revcomp(GPD1_FWD)
    r_rc = revcomp(GPD1_REV)
    results = []
    for max_mm in (0, 1, 2, 3):
        for chrom, seq in seqs.items():
            f_plus = hamming_hits(seq, GPD1_FWD, max_mm)
            r_minus = hamming_hits(seq, r_rc, max_mm)
            for fs, fmm in f_plus:
                for rs, rmm in r_minus:
                    amp_len = (rs + len(r_rc)) - fs
                    if 200 <= amp_len <= 1500:
                        results.append((chrom, fs + 1, rs + len(r_rc), "+", amp_len, fmm, rmm))
            r_plus = hamming_hits(seq, GPD1_REV, max_mm)
            f_minus = hamming_hits(seq, f_rc, max_mm)
            for rs, rmm in r_plus:
                for fs, fmm in f_minus:
                    amp_len = (fs + len(f_rc)) - rs
                    if 200 <= amp_len <= 1500:
                        results.append((chrom, rs + 1, fs + len(f_rc), "-", amp_len, fmm, rmm))
        if results:
            break

    enriched = []
    for chrom, a_start, a_end, strand, amp_len, fmm, rmm in results:
        overlaps = []
        for lt, info in genes.items():
            if info["chrom"] == chrom and info["start"] <= a_end and info["end"] >= a_start:
                overlaps.append((lt, info))
        enriched.append((chrom, a_start, a_end, strand, amp_len, fmm, rmm, overlaps))
    return enriched


def write_panel(path: pathlib.Path, rows: list, fieldnames: list):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def main():
    print(f"Parsing GFF3: {GFF3_PATH}")
    genes = load_gff3(GFF3_PATH)
    print(f"  Loaded {len(genes)} gene records with locus_tag.")

    missing = []
    warnings = []

    def check_entries(entries, panel_name, extra_key):
        out = []
        for sym, lt, cat, note in entries:
            info = genes.get(lt)
            if not info:
                missing.append((panel_name, sym, lt))
                out.append({
                    extra_key: cat,
                    "symbol": sym,
                    "locus_tag": lt,
                    "chrom": "NOT_FOUND",
                    "start": "",
                    "end": "",
                    "strand": "",
                    "length_bp": "",
                    "product": "NOT_FOUND",
                    "note": note,
                    "status": "MISSING",
                })
            else:
                prod = info["product"]
                # Flag obvious symbol-vs-product sanity notes (informational)
                out.append({
                    extra_key: cat,
                    "symbol": sym,
                    "locus_tag": lt,
                    "chrom": info["chrom"],
                    "start": info["start"],
                    "end": info["end"],
                    "strand": info["strand"],
                    "length_bp": info["end"] - info["start"] + 1,
                    "product": prod,
                    "note": note,
                    "status": "OK",
                })
        return out

    afr_rows = check_entries(AFR_PANEL, "AFR", "drug_class")
    vir_rows = check_entries(VIRULENCE_PANEL, "VIRULENCE", "category")
    mlst_rows = check_entries(MLST_MAT_STATIC, "MLST_MAT", "panel")

    # In-silico PCR for ISHAM GPD1 (verification against GPD1 = CNAG_06699)
    print("Running in-silico PCR for ISHAM GPD1 primers on H99 FASTA...")
    seqs = load_fasta(FASTA_PATH)
    gpd1_hits = find_gpd1_amplicon(seqs, genes)
    print(f"  Found {len(gpd1_hits)} GPD1 amplicon hit(s):")
    for hit in gpd1_hits:
        chrom, a_s, a_e, strand, amp_len, fmm, rmm, overlaps = hit
        print(f"    {chrom}:{a_s}-{a_e} ({strand}) len={amp_len}bp mm(F/R)={fmm}/{rmm}")
        for lt, info in overlaps:
            print(f"      -> OVERLAPS {lt}: {info['chrom']}:{info['start']}-{info['end']} ({info['strand']}) | {info['product']}")
            for r in mlst_rows:
                if r["symbol"] == "GPD1" and r["locus_tag"] == lt:
                    r["status"] = "OK_PCR_VERIFIED"
                    r["note"] = f"ISHAM 7-locus MLST; in-silico PCR amplicon {chrom}:{a_s}-{a_e} ({strand}, {amp_len} bp, mm={fmm}/{rmm})"

    write_panel(
        OUT_DIR / "c_neoformans_afr_panel.tsv",
        afr_rows,
        ["drug_class", "symbol", "locus_tag", "chrom", "start", "end", "strand", "length_bp", "product", "note", "status"],
    )
    write_panel(
        OUT_DIR / "c_neoformans_virulence_panel.tsv",
        vir_rows,
        ["category", "symbol", "locus_tag", "chrom", "start", "end", "strand", "length_bp", "product", "note", "status"],
    )
    write_panel(
        OUT_DIR / "c_neoformans_mlst_mat.tsv",
        mlst_rows,
        ["panel", "symbol", "locus_tag", "chrom", "start", "end", "strand", "length_bp", "product", "note", "status"],
    )

    print(f"\n=== PANEL VERIFICATION SUMMARY ===")
    print(f"  AFR panel: {len(afr_rows)} genes | missing={sum(1 for r in afr_rows if r['status']!='OK')}")
    print(f"  Virulence panel: {len(vir_rows)} genes | missing={sum(1 for r in vir_rows if r['status']!='OK')}")
    print(f"  MLST+MAT panel: {len(mlst_rows)} entries | missing={sum(1 for r in mlst_rows if 'MISSING' in r['status'])}")

    if missing:
        print("\nMISSING LOCUS TAGS:")
        for p, s, l in missing:
            print(f"  [{p}] {s} ({l})")

    print("\n=== ALL LOCUS TAG PRODUCT CHECK ===")
    for name, rows in [("AFR", afr_rows), ("VIRULENCE", vir_rows), ("MLST_MAT", mlst_rows)]:
        print(f"--- {name} ---")
        for r in rows:
            print(f"  {r['symbol']:8s} {r['locus_tag']:10s} {r['chrom']:12s}:{str(r['start']):>7s}-{str(r['end']):<7s} ({r['strand']}) | {r['product']}")

    # Check IGS1 / GPD1 completeness note
    return 1 if missing else 0


if __name__ == "__main__":
    sys.exit(main())
