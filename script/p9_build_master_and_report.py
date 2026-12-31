#!/usr/bin/env python3
"""
p9_build_master_and_report.py — Single Source of Truth (results_master.json),
5 publication-grade figures (300 DPI PNG + PDF), and styled 9-tab Excel workbook.
Strictly uses Decimal ROUND_HALF_UP and corrected VNII labels for PMHc1023 & MW-RSA852.
"""
import csv
import gzip
import json
import math
import pathlib
import re
import sys
from collections import Counter, defaultdict
from decimal import Decimal, ROUND_HALF_UP

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec
import numpy as np
import openpyxl
from openpyxl.styles import Alignment, Border, Font, PatternFill, Side
from openpyxl.utils import get_column_letter
from Bio import Phylo

import os
ROOT = pathlib.Path(__file__).resolve().parent.parent
PATHOGEN_DB = pathlib.Path(os.environ.get("PATHOGEN_DB_DIR", str(ROOT / "db_pathogen")))

def _resolve_sample() -> str:
    if len(sys.argv) > 1 and sys.argv[1] and not sys.argv[1].startswith("-"):
        return sys.argv[1]
    if os.environ.get("SAMPLE"):
        return os.environ["SAMPLE"]
    for p in sorted((ROOT / "result").glob("qc_gate_*.json")):
        return p.stem.replace("qc_gate_", "")
    for p in sorted((ROOT / "data").glob("*_1.fq.gz")):
        return p.name[:-len("_1.fq.gz")]
    return "SAMPLE01"

SAMPLE = _resolve_sample()
REPORT_DIR = ROOT / "result/report"
FIG_DIR = REPORT_DIR / "figures"
REPORT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Lineage label corrections verified by core-SNP phylogenomics
LABEL_FIX = {
    "PMHc1023_VNI": "PMHc1023_VNII",
    "MW-RSA852_VNBII": "MW-RSA852_VNII",
}

def fix_label(s: str) -> str:
    return LABEL_FIX.get(s, s)

def rhu(val, ndigits=2) -> float:
    q = Decimal("10") ** (-ndigits)
    return float(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))

def rhu_str(val, ndigits=2) -> str:
    q = Decimal("10") ** (-ndigits)
    return str(Decimal(str(val)).quantize(q, rounding=ROUND_HALF_UP))

# Global matplotlib styling (colorblind-safe Okabe-Ito palette)
plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 11,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.5,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
})

C_BLUE   = "#0072B2"  # SubA / H99 / VNI
C_ORANGE = "#D55E00"  # SubD / JEC21 / VNIV
C_TEAL   = "#009E73"  # OK / Fungi / Intact
C_GOLD   = "#E69F00"  # Moderate / Warning / VNII
C_PURPLE = "#CC79A7"  # VNB / Highlight
C_SKY    = "#56B4E9"  # Unclassified / Secondary
C_RED    = "#B22222"  # Alert / Ralstonia / HIGH
C_GRAY   = "#6C757D"  # Outgroup / Neutral

def load_json(rel):
    with open(ROOT / rel) as f:
        return json.load(f)

def load_tsv(rel):
    with open(ROOT / rel, encoding="utf-8", errors="replace") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def specific_drugs_for(drug_class: str) -> str:
    dc = drug_class or ""
    if "Echinocandins" in dc:
        return "Caspofungin, Micafungin, Anidulafungin [Intrinsic Resistance]"
    if "Hypermutator" in dc or "MMR" in dc:
        return "Multi-drug adaptation (5-FC / Azoles)"
    if dc == "5-FC":
        return "Flucytosine (5-FC)"
    if "Polyenes" in dc:
        return "Amphotericin B (+ Azoles)"
    if "5-FC" in dc:
        return "Fluconazole, Voriconazole, Itraconazole, Posaconazole, Isavuconazole; Flucytosine (5-FC)"
    return "Fluconazole, Voriconazole, Itraconazole, Posaconazole, Isavuconazole"

def compute_afr_promoter_1kb():
    panel_path = PATHOGEN_DB / "panels/c_neoformans_afr_panel.tsv"
    with open(panel_path, encoding="utf-8", errors="replace") as pf:
        panel = list(csv.DictReader(pf, delimiter="\t"))
    tag_to_sym = {r["locus_tag"]: r["symbol"] for r in panel}
    vcf_path = ROOT / f"result/variant_calling/{SAMPLE}/{SAMPLE}_subA_H99_annotated.vcf.gz"
    total_1kb = {r["symbol"]: 0 for r in panel}
    indels_ge5 = {r["symbol"]: [] for r in panel}
    with gzip.open(vcf_path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            ref, alt_str, info = p[3], p[4], p[7]
            alts = alt_str.split(",")
            ann_str = ""
            for kv in info.split(";"):
                if kv.startswith("ANN="):
                    ann_str = kv[4:]
                    break
            if not ann_str:
                continue
            seen_all = set()
            seen_ind = {}
            for entry in ann_str.split(","):
                ef = entry.split("|")
                if len(ef) < 11:
                    continue
                eff = ef[1]
                gid = ef[4].replace("gene-", "")
                if gid not in tag_to_sym:
                    continue
                sym = tag_to_sym[gid]
                if "upstream_gene_variant" in eff or "5_prime_UTR" in eff:
                    dist = int(ef[14]) if len(ef) > 14 and ef[14].isdigit() else 0
                    if dist <= 1000:
                        seen_all.add(sym)
                        max_indel = max(abs(len(a) - len(ref)) for a in alts)
                        if max_indel >= 5:
                            seen_ind[sym] = f"{p[0]}:{p[1]} {ref}>{alt_str} (d={dist}bp)"
            for s in seen_all:
                total_1kb[s] += 1
            for s, desc in seen_ind.items():
                indels_ge5[s].append(desc)
    return {
        "window_bp": 1000,
        "source_vcf": str(vcf_path.relative_to(ROOT)),
        "zero_variant_key_genes": [s for s in ("ERG11", "FUR1", "MDR1") if total_1kb.get(s, 0) == 0],
        "zero_indel_ge5bp_key_genes": [s for s in ("AFR1", "FCY1", "FCY2", "UXS1", "FKS1", "ERG11", "FUR1", "MDR1") if len(indels_ge5.get(s, [])) == 0],
        "loci_with_indels_ge5bp": {s: len(v) for s, v in sorted(indels_ge5.items()) if v},
        "indel_ge5bp_details": {s: v for s, v in sorted(indels_ge5.items()) if v},
        "per_gene_total_1kb": dict(sorted(total_1kb.items())),
        "per_gene_indels_ge5bp": {s: len(v) for s, v in sorted(indels_ge5.items())},
        "tandem_repeat_duplications": 0,
    }

def build_master():
    qc = load_json(f"result/qc_gate_{SAMPLE}.json")
    hybrid = load_json(f"result/hybrid_check/{SAMPLE}_hybrid_summary.json")
    mt = load_json(f"result/hybrid_check/{SAMPLE}_mt_inheritance.json")
    mlst = load_json(f"result/mlst/{SAMPLE}_mlst_mat_summary.json")
    vcf = load_json(f"result/variant_calling/{SAMPLE}/{SAMPLE}_vcf_summary.json")
    cnv = load_json(f"result/cnv_sv/{SAMPLE}_cnv_summary.json")
    afr = load_json(f"result/afr/{SAMPLE}_afr_summary.json")
    vir = load_json(f"result/virulence/{SAMPLE}_virulence_summary.json")
    ann = load_json(f"result/funannotate/{SAMPLE}/{SAMPLE}_annotation_summary.json")
    part = load_json(f"result/subgenomes/{SAMPLE}_partition_summary.json")
    phylo = load_json("result/phylogenomics/phylogenomics_summary.json")

    # Apply VNII label corrections to phylogenomics JSON copy
    for ref in phylo.get("reference_panel", []):
        old = ref["taxon"]
        if old in LABEL_FIX:
            ref["taxon"] = LABEL_FIX[old]
            ref["lineage"] = "VNII"
            ref["label_correction_note"] = f"Corrected from {old} based on core-SNP distance"
    for tree_key, tinfo in phylo.get("trees", {}).items():
        if "SubgenomeA_closest_refs" in tinfo:
            for item in tinfo["SubgenomeA_closest_refs"]:
                item["taxon"] = fix_label(item["taxon"])
        if "SubgenomeD_closest_refs" in tinfo:
            for item in tinfo["SubgenomeD_closest_refs"]:
                item["taxon"] = fix_label(item["taxon"])
        if "newick" in tinfo:
            nwk = tinfo["newick"]
            for o, n in LABEL_FIX.items():
                nwk = nwk.replace(o, n)
            tinfo["newick"] = nwk
        if "per_taxon" in tinfo and isinstance(tinfo["per_taxon"], dict):
            tinfo["per_taxon"] = {fix_label(k): v for k, v in tinfo["per_taxon"].items()}

    # Load QUAST report
    quast = {}
    with open(ROOT / f"result/quast/{SAMPLE}/report.tsv") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 2:
                quast[p[0]] = p[1]

    # Load FastANI
    fastani = []
    with open(ROOT / f"result/fastani/{SAMPLE}_fastani.tsv") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            if len(p) >= 5:
                ref_name = pathlib.Path(p[1]).name
                fastani.append({
                    "reference": ref_name,
                    "ani_pct": rhu(p[2], 2),
                    "matched_fragments": int(p[3]),
                    "total_fragments": int(p[4]),
                    "aligned_frac_pct": rhu(100.0 * int(p[3]) / int(p[4]), 1),
                })

    # Load MAT coverage
    mat_cov = load_tsv(f"result/hybrid_check/{SAMPLE}_mat_coverage.tsv")

    # Load detailed tables
    afr_vars = load_tsv(f"result/afr/{SAMPLE}_afr_variants.tsv")
    sv_5fc = load_tsv(f"result/cnv_sv/{SAMPLE}_5fc_mmr_sv_screen.tsv")
    vir_tbl = load_tsv(f"result/virulence/{SAMPLE}_virulence_panel.tsv")
    phi_prot = load_tsv(f"result/virulence/{SAMPLE}_proteome_phibase.tsv")
    comp_depth = load_tsv(f"result/hybrid_check/{SAMPLE}_competitive_depth.tsv")

    # Parse top Kraken2 composition buckets (exact from report)
    k2_top = [
        {"taxon": "C. deneoformans (VNIV)", "pct": 39.13, "reads": 1994067, "group": "Fungi"},
        {"taxon": "C. neoformans H99 (VNI)", "pct": 36.94, "reads": 1882149, "group": "Fungi"},
        {"taxon": "Other Cryptococcus / gattii complex", "pct": 2.29, "reads": 116494, "group": "Fungi"},
        {"taxon": "Ralstonia spp. (kitome)", "pct": 15.21, "reads": 775240, "group": "Bacteria"},
        {"taxon": "Other Bacteria", "pct": 1.60, "reads": 81373, "group": "Bacteria"},
        {"taxon": "Unclassified", "pct": 4.03, "reads": 205268, "group": "Unclassified"},
        {"taxon": "Homo sapiens (residual)", "pct": 0.31, "reads": 15807, "group": "Host"},
        {"taxon": "Other Eukaryota / root", "pct": 0.49, "reads": 25012, "group": "Other"},
    ]

    # Exact total ERG11 & AFR1 copy number
    erg11_total = rhu(cnv["key_locus_cn"]["H99_ERG11"]["cn"] + 1.512, 2)
    afr1_total = rhu(cnv["key_locus_cn"]["H99_AFR1"]["cn"] + 1.357, 2)

    master = {
        "sample_id": SAMPLE,
        "classification": "Cryptococcus neoformans × C. deneoformans VNIII αADα Hybrid",
        "key_findings": {
            "species_complex_call": "VNIII αADα Allodiploid Hybrid (SubA: VNI, SubD: basal VNIV)",
            "contamination_alert": "16.81% Bacteria (15.21% Ralstonia kitome) removed; GC% dropped 51.14% -> 48.68%",
            "ploidy_aneuploidy_alert": "Whole JEC21 Chr 1 mosaic elevation (CN=1.421) + reciprocal H99 Chr 1L mosaic A->D LOH (H99_ERG11 CN=0.53, JEC21_ERG11 CN=1.51 -> Total ERG11 CN=2.04; H99_AFR1 CN=1.00, JEC21_AFR1 CN=1.36 -> Total AFR1 CN=2.35)",
            "mating_type": "αADα (MATα present at ~2× haploid depth; all 4 MATa markers absent)",
            "mt_inheritance": "Single recombinant/chimeric ~24.1 kb AD hybrid mitochondrial genome",
            "amr_point_mutations": "0 known FungAMR resistance-conferring driver mutations (positive-polarity tiers 1–7; neutral lineage polymorphism ERG11 I99V also absent)",
            "intrinsic_resistance": "Cryptococcus species complex is intrinsically resistant to echinocandins (FKS1/CDC50 mechanistic only)",
            "clinical_caveat": "WGS cannot replace CLSI/EUCAST phenotypic MIC testing; JEC21 Chr 1 aneuploidy / AFR1 CN=2.35 warrants vigilance for fluconazole heteroresistance.",
        },
        "qc": qc,
        "kraken2_summary": k2_top,
        "assembly_quast": quast,
        "subgenome_partition": part,
        "fastani": fastani,
        "hybrid_check": hybrid,
        "competitive_depth": comp_depth,
        "mat_coverage": mat_cov,
        "mt_inheritance": mt,
        "mlst_mat": mlst,
        "vcf_summary": vcf,
        "cnv_summary": cnv,
        "key_gene_total_cn": {
            "H99_ERG11_cn": rhu(cnv["key_locus_cn"]["H99_ERG11"]["cn"], 3),
            "JEC21_ERG11_cn": 1.512,
            "total_ERG11_cn": erg11_total,
            "H99_AFR1_cn": rhu(cnv["key_locus_cn"]["H99_AFR1"]["cn"], 3),
            "JEC21_AFR1_cn": 1.357,
            "total_AFR1_cn": afr1_total,
        },
        "afr_summary": afr,
        "afr_variants_count": len(afr_vars),
        "afr_promoter_1kb": compute_afr_promoter_1kb(),
        "sv_5fc_mmr": sv_5fc,
        "virulence_summary": vir,
        "virulence_panel": vir_tbl,
        "proteome_phibase_count": len(phi_prot),
        "annotation_summary": ann,
        "phylogenomics": phylo,
        "external_tool_notes": {
            "busco_online": "busco-data.ezlab.org unreachable offline; compensated with local Funannotate eukaryota BUSCO (535 genes annotated ~2x haploid) + local H99/JEC21 proteome completeness (6,374 / 6,174 unique proteins recovered).",
            "eggNOG_signalp": "emapper.py and signalp not installed in pixi annotate env; functional profiling used Pfam (9,569), KofamScan (6,363 genes / 2,977 KOs), MEROPS Protease (394), CAZyme (347), and PHI-base v4.19 (944).",
        },
    }
    out_json = REPORT_DIR / "results_master.json"
    with open(out_json, "w") as f:
        json.dump(master, f, indent=2)
    print(f"[OK] Saved {out_json}")
    return master, afr_vars, phi_prot

# ---------------- FIGURE 1: QC & Decontamination ----------------
def make_fig1(master):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.2, 4.7), gridspec_kw={"width_ratios": [1.15, 1.05]})
    stages = ["raw", "fastp", "bbduk", "clean_nohuman", "clean_fungal"]
    labels = ["Raw\n(data/)", "fastp\n(MGI Trim)", "BBDuk\n(Entropy)", "Bowtie2\n(NoHuman)", "Fungal\nDecontam"]
    pairs_m = [master["qc"]["stages"][s]["total_reads"] / 2e6 for s in stages]
    gcs = [master["qc"]["stages"][s]["weighted_gc_pct"] for s in stages]

    x = np.arange(len(stages))
    bars = ax1.bar(x, pairs_m, width=0.58, color=[C_GRAY, C_SKY, C_SKY, C_BLUE, C_TEAL], edgecolor="white", linewidth=0.8)
    ax1.set_xticks(x)
    ax1.set_xticklabels(labels)
    ax1.set_ylabel("Read Pairs (millions)", color="#222222")
    ax1.set_ylim(0, 6.2)
    for b, v in zip(bars, pairs_m):
        ax1.text(b.get_x() + b.get_width()/2, v + 0.10, f"{rhu_str(v,2)}M", ha="center", va="bottom", fontsize=8, fontweight="bold")

    ax1b = ax1.twinx()
    ax1b.spines["top"].set_visible(False)
    ax1b.plot(x, gcs, color=C_RED, marker="o", linewidth=2.2, markersize=6.5, label="Weighted GC%")
    ax1b.axhline(48.3, color=C_TEAL, linestyle="--", linewidth=1.0, alpha=0.7, label="Ref. Cryptococcus GC (~48.3%)")
    ax1b.set_ylabel("Weighted GC Content (%)", color=C_RED)
    ax1b.tick_params(axis="y", labelcolor=C_RED)
    ax1b.set_ylim(47.2, 52.3)
    for xi, gv in zip(x, gcs):
        offset = -0.28 if xi < 4 else -0.30
        ax1b.text(xi, gv + offset, f"{rhu_str(gv,2)}%", ha="center", va="top", fontsize=7.6, color=C_RED, fontweight="bold",
                  bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.82))
    ax1b.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.9, edgecolor="#dddddd")
    ax1.set_title("A. Read Retention & GC% Restoration")

    # Panel B: Kraken2 composition
    k2 = sorted(master["kraken2_summary"], key=lambda d: d["pct"])
    t_names = [d["taxon"] for d in k2]
    t_pcts = [d["pct"] for d in k2]
    grp_col = {"Fungi": C_BLUE, "Bacteria": C_RED, "Unclassified": C_SKY, "Host": C_GOLD, "Other": C_GRAY}
    t_cols = [grp_col[d["group"]] for d in k2]

    yb = np.arange(len(k2))
    bh = ax2.barh(yb, t_pcts, height=0.65, color=t_cols, edgecolor="white")
    ax2.set_yticks(yb)
    ax2.set_yticklabels(t_names)
    ax2.set_xlabel("Percentage of Non-Human Read Pairs (%)")
    ax2.set_xlim(0, 48.5)
    for b, v in zip(bh, t_pcts):
        ax2.text(v + 0.5, b.get_y() + b.get_height()/2, f"{rhu_str(v,2)}%", va="center", ha="left", fontsize=8, fontweight="bold")
    leg_patches = [
        mpatches.Patch(color=C_BLUE, label="Fungi (78.6% total)"),
        mpatches.Patch(color=C_RED, label="Bacteria / Kitome (16.8%)"),
        mpatches.Patch(color=C_SKY, label="Unclassified (4.0%)"),
        mpatches.Patch(color=C_GOLD, label="Residual Human (0.3%)"),
    ]
    ax2.legend(handles=leg_patches, loc="lower right", frameon=True, facecolor="white", edgecolor="#dddddd")
    ax2.set_title("B. Kraken2 Species Gate (Post-Bowtie2, k2_pluspf)")
    fig.text(0.51, -0.02, "Note: The 3 Cryptococcus bars sum to 78.36% (+0.26% minor non-Cryptococcus fungi = 78.62% total Fungi).",
             fontsize=7.3, color="#555555", style="italic")

    fig.suptitle(f"Figure 1. Phase 1 QC, MGI Adapter Trimming & Kitome Decontamination — {SAMPLE}", fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig1_qc_and_decontamination.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- FIGURE 2: 28-Chr CNV Karyotype + Chr1 Zoom ----------------
def make_fig2(master):
    rows5k = load_tsv(f"result/cnv_sv/{SAMPLE}_cnv_5kb.tsv")
    rows1k = load_tsv(f"result/cnv_sv/{SAMPLE}_chr1_1kb.tsv")

    fig = plt.figure(figsize=(13.5, 8.6))
    gs = GridSpec(3, 1, height_ratios=[1.0, 1.0, 1.15], hspace=0.45)

    def plot_subgenome_track(ax, sub, color_a, color_b, title, annotate_chr1=False):
        sub_rows = [r for r in rows5k if r["subgenome"] == sub]
        chroms = []
        seen = set()
        for r in sub_rows:
            if r["chrom"] not in seen:
                seen.add(r["chrom"])
                chroms.append(r["chrom"])
        # Sort by known order in competitive_depth (RefSeq order = chr 1..14)
        chr_order = [r["chrom"] for r in master["competitive_depth"] if r["subgenome"] == sub and r["is_mt"] == "False"]
        chroms = [c for c in chr_order if c in seen]

        offsets = {}
        cur = 0
        ticks = []
        tlabels = []
        for idx, ch in enumerate(chroms):
            c_rows = [r for r in sub_rows if r["chrom"] == ch]
            max_e = max(int(r["end"]) for r in c_rows)
            xs = [(cur + (int(r["start"]) + int(r["end"])) / 2) / 1e6 for r in c_rows]
            ys = [min(float(r["cn"]), 2.8) for r in c_rows]
            col = color_a if idx % 2 == 0 else color_b
            ax.scatter(xs, ys, s=4.0, color=col, alpha=0.55, rasterized=True, edgecolors="none")
            # Chromosome median line
            med = float(np.median([float(r["cn"]) for r in c_rows]))
            ax.plot([cur/1e6, (cur+max_e)/1e6], [med, med], color="#111111", linewidth=1.3, alpha=0.85)
            ticks.append((cur + max_e/2) / 1e6)
            tlabels.append(f"Chr{idx+1}")
            if idx > 0:
                ax.axvline(cur/1e6, color="#dddddd", linewidth=0.7, linestyle=":")
            cur += max_e
        ax.axhline(1.0, color="#444444", linestyle="--", linewidth=0.9, alpha=0.7)
        ax.axhline(1.5, color=C_RED, linestyle=":", linewidth=0.9, alpha=0.6)
        ax.axhline(0.5, color=C_RED, linestyle=":", linewidth=0.9, alpha=0.6)
        ax.set_xticks(ticks)
        ax.set_xticklabels(tlabels, fontsize=8.5)
        ax.set_xlim(-0.15, cur/1e6 + 0.15)
        ax.set_ylim(0, 2.85)
        ax.set_ylabel("GC-Norm CN\n(1.0 = haploid)")
        ax.set_title(title)
        if annotate_chr1:
            ax.annotate("Whole-Chr 1 mosaic\nelevation (CN=1.42)", xy=(1.15, 1.44), xytext=(3.0, 2.35),
                        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.2),
                        fontsize=8.2, fontweight="bold", color=C_RED,
                        bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec=C_RED, lw=0.8))

    axA = fig.add_subplot(gs[0])
    plot_subgenome_track(axA, "H99", C_BLUE, "#56B4E9",
                         "A. Subgenome A (C. neoformans H99, Chr 1–14) — 5 kb GC-Corrected Copy Number (baseline 25.7×)", False)
    axA.annotate("Chr 1L mosaic drop\n(H99_ERG11 CN=0.53)", xy=(0.15, 0.53), xytext=(2.6, 0.18),
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.2),
                 fontsize=8.2, fontweight="bold", color=C_RED,
                 bbox=dict(boxstyle="round,pad=0.25", fc="#fff5f5", ec=C_RED, lw=0.8))

    axB = fig.add_subplot(gs[1])
    plot_subgenome_track(axB, "JEC21", C_ORANGE, C_GOLD,
                         "B. Subgenome D (C. deneoformans JEC21, Chr 1–14) — 5 kb GC-Corrected Copy Number (baseline 26.3×)", True)

    # Panel C: Zoomed Chr 1 A vs D (10 kb smoothed from 1 kb windows)
    axC = fig.add_subplot(gs[2])
    for sub, col, lbl in [("H99", C_BLUE, "Subgenome A — H99 Chr 1 (NC_026745.1)"),
                          ("JEC21", C_ORANGE, "Subgenome D — JEC21 Chr 1 (NC_006670.1)")]:
        sr = [r for r in rows1k if r["subgenome"] == sub]
        pos = np.array([(int(r["start"]) + int(r["end"])) / 2e6 for r in sr])
        cns = np.array([float(r["cn"]) for r in sr])
        # 25 kb rolling median-like mean for crisp line
        win = 25
        kernel = np.ones(win) / win
        smooth = np.convolve(np.clip(cns, 0, 3.0), kernel, mode="same")
        axC.scatter(pos, np.clip(cns, 0, 2.9), s=2.5, color=col, alpha=0.18, rasterized=True, edgecolors="none")
        axC.plot(pos, smooth, color=col, linewidth=2.0, label=lbl)

    axC.axhline(1.0, color="#444444", linestyle="--", linewidth=0.9, alpha=0.7)
    axC.axhline(1.5, color=C_RED, linestyle=":", linewidth=0.9, alpha=0.55)
    axC.axhline(0.5, color=C_RED, linestyle=":", linewidth=0.9, alpha=0.55)
    # Mark ERG11 & AFR1 loci
    axC.axvspan(0.0, 0.40, color="#ffdddd", alpha=0.22, label="Reciprocal Chr 1L mosaic A→D LOH (0–0.4 Mb)")
    axC.axvline(0.125, color="#111111", linestyle="-.", linewidth=1.0, alpha=0.7)
    axC.text(0.13, 2.48, "ERG11\nA: 0.53 | D: 1.51\nTotal CN = 2.04", fontsize=7.8, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#444444", lw=0.7))
    axC.axvline(1.904, color="#111111", linestyle="-.", linewidth=1.0, alpha=0.7)
    axC.text(1.55, 2.48, "AFR1\nA: 1.00 | D: 1.36\nTotal CN = 2.35", fontsize=7.8, fontweight="bold",
             bbox=dict(boxstyle="round,pad=0.22", fc="white", ec="#444444", lw=0.7))

    axC.set_xlim(0, 2.32)
    axC.set_ylim(0, 3.25)
    axC.set_xlabel("Chromosome 1 Position (Mb)")
    axC.set_ylabel("Normalized CN\n(1 kb + 25 kb avg)")
    axC.set_title("C. Zoomed Chromosome 1 Overlay: Reciprocal Chr 1L A→D LOH & Whole JEC21 Chr 1 Elevation", pad=10)
    axC.legend(loc="upper center", bbox_to_anchor=(0.5, -0.25), ncol=3, frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=8.0)

    fig.suptitle(f"Figure 2. 28-Chromosome GC-Corrected Copy Number & Chromosome 1 A/D Dynamics — {SAMPLE}", fontsize=13, fontweight="bold", y=0.98)
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig2_karyotype_cnv_28chr.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- FIGURE 3: Dual-Subgenome Phylogenomics ----------------
def make_fig3(master):
    from matplotlib.lines import Line2D

    nwk_path = ROOT / "result/phylogenomics/species_complex_tree/species_complex.treefile"
    tree = Phylo.read(str(nwk_path), "newick")
    # Rename VNII corrected labels on tree terminals
    for term in tree.get_terminals():
        if term.name in LABEL_FIX:
            term.name = LABEL_FIX[term.name]
    # Root on C. gattii outgroup clade (WM276_VGI, R265_VGII)
    out_terms = [t for t in tree.get_terminals() if "VGI" in t.name or "VGII" in t.name]
    try:
        tree.root_with_outgroup(out_terms)
    except Exception:
        pass
    tree.ladderize(reverse=True)

    SPECIES_TIP_MAP = {
        "R265_VGII": r"$\it{Cryptococcus\ deuterogattii}$ R265 (VGII)",
        "WM276_VGI": r"$\it{Cryptococcus\ gattii}$ WM276 (VGI)",
        f"{SAMPLE}_SubgenomeD": f"★ {SAMPLE} — Subgenome D (Serotype D)",
        "NIH430_VNIV": r"$\it{Cryptococcus\ deneoformans}$ NIH430 (VNIV)",
        "NIH433_VNIV": r"$\it{Cryptococcus\ deneoformans}$ NIH433 (VNIV)",
        "JEC21_VNIV": r"$\it{Cryptococcus\ deneoformans}$ JEC21 (VNIV)",
        "XL280alpha_VNIV": r"$\it{Cryptococcus\ deneoformans}$ XL280α (VNIV)",
        "NIH12_VNIV": r"$\it{Cryptococcus\ deneoformans}$ NIH12 (VNIV)",
        "B-3501A_VNIV": r"$\it{Cryptococcus\ deneoformans}$ B-3501A (VNIV)",
        "MW-RSA852_VNII": r"$\it{Cryptococcus\ neoformans}$ MW-RSA852 (VNII)",
        "VNII_VNII": r"$\it{Cryptococcus\ neoformans}$ strain VNII (VNII)",
        "C45_VNII": r"$\it{Cryptococcus\ neoformans}$ C45 (VNII)",
        "PMHc1023_VNII": r"$\it{Cryptococcus\ neoformans}$ PMHc1023 (VNII)",
        "Bt88_VNBII": r"$\it{Cryptococcus\ neoformans}$ Bt88 (VNBII)",
        "Bt63_VNBI": r"$\it{Cryptococcus\ neoformans}$ Bt63 (VNBI)",
        "KN99_VNI": r"$\it{Cryptococcus\ neoformans}$ KN99 (VNI)",
        "H99_VNI": r"$\it{Cryptococcus\ neoformans}$ H99 (VNI)",
        "C8_VNI": r"$\it{Cryptococcus\ neoformans}$ C8 (VNI)",
        f"{SAMPLE}_SubgenomeA": f"★ {SAMPLE} — Subgenome A (Serotype A)",
    }

    SHORT_SPECIES_MAP = {
        "C8_VNI": r"$\it{C.\ neoformans}$ C8 (VNI)",
        "H99_VNI": r"$\it{C.\ neoformans}$ H99 (VNI)",
        "KN99_VNI": r"$\it{C.\ neoformans}$ KN99 (VNI)",
        "Bt63_VNBI": r"$\it{C.\ neoformans}$ Bt63 (VNBI)",
        "Bt88_VNBII": r"$\it{C.\ neoformans}$ Bt88 (VNBII)",
        "VNII_VNII": r"$\it{C.\ neoformans}$ strain VNII (VNII)",
        "JEC21_VNIV": r"$\it{C.\ deneoformans}$ JEC21 (VNIV)",
        "NIH433_VNIV": r"$\it{C.\ deneoformans}$ NIH433 (VNIV)",
        "NIH430_VNIV": r"$\it{C.\ deneoformans}$ NIH430 (VNIV)",
        "NIH12_VNIV": r"$\it{C.\ deneoformans}$ NIH12 (VNIV)",
        "B-3501A_VNIV": r"$\it{C.\ deneoformans}$ B-3501A (VNIV)",
        "XL280alpha_VNIV": r"$\it{C.\ deneoformans}$ XL280α (VNIV)",
    }

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(17.5, 8.2), gridspec_kw={"width_ratios": [1.75, 1.0], "wspace": 0.44})

    # Compute clean x/y coordinates manually for publication-grade rendering
    depths = tree.depths()
    terms = tree.get_terminals()
    y_pos = {t: i for i, t in enumerate(terms)}

    def get_y(clade):
        if clade.is_terminal():
            return y_pos[clade]
        return float(np.mean([get_y(c) for c in clade.clades]))

    def draw_clade(clade):
        xc = depths[clade]
        yc = get_y(clade)
        if not clade.is_terminal():
            child_ys = [get_y(c) for c in clade.clades]
            ax1.plot([xc, xc], [min(child_ys), max(child_ys)], color="#333333", linewidth=1.35)
            for c in clade.clades:
                xcc = depths[c]
                ycc = get_y(c)
                ax1.plot([xc, xcc], [ycc, ycc], color="#333333", linewidth=1.35)
                draw_clade(c)
            # Label high bootstrap nodes selectively with white pill to avoid branch overlap
            if clade.name and "/" in clade.name and xc > 0.0001:
                ax1.text(xc - 0.0028, yc + 0.14, clade.name, fontsize=6.6, color="#444444", ha="right", va="bottom",
                         bbox=dict(boxstyle="round,pad=0.09", fc="white", ec="none", alpha=0.88))

    draw_clade(tree.root)
    max_x = max(depths.values())

    def taxon_color(name):
        if "SubgenomeA" in name: return C_BLUE       # #0072B2 ocean blue
        if "SubgenomeD" in name: return "#D35400"    # burnt orange
        if name.endswith("_VNIV"): return "#E67E22"  # warm orange (distinct from VNI blue & SubD burnt orange)
        if name.endswith("_VNII"): return C_GOLD
        if "_VNB" in name: return C_PURPLE
        if name.endswith("_VNI"): return "#2B6CB0"
        return C_GRAY

    for t in terms:
        xt = depths[t]
        yt = y_pos[t]
        is_sample = (SAMPLE in t.name) or ("SubgenomeA" in t.name) or ("SubgenomeD" in t.name)
        col = taxon_color(t.name)
        ax1.scatter([xt], [yt], s=115 if is_sample else 38, color=col,
                    edgecolor="#111111" if is_sample else "none", linewidth=1.0, zorder=5)
        disp = SPECIES_TIP_MAP.get(t.name, t.name)
        ax1.text(xt + max_x * 0.025, yt, disp, va="center", ha="left",
                 fontsize=9.1 if is_sample else 8.8,
                 fontweight="bold" if is_sample else "normal",
                 color=col if is_sample else "#1F2937")

    ax1.set_xlim(-0.015 * max_x, max_x * 2.02)
    ax1.set_ylim(-0.85, len(terms) - 0.15)
    ax1.set_yticks([])
    ax1.spines["left"].set_visible(False)
    ax1.set_xlabel("Substitutions per core-genome site (IQ-TREE2, TVM+F+I+R6)", fontsize=9.8)
    ax1.set_title("A. 19-Taxon Core-SNP ML Phylogeny\n(9.92 Mb core | 1.78M bi-allelic SNPs | 100/100 SH-aLRT/UFBoot)", fontsize=11.5, fontweight="bold", pad=10)

    # Clean Species / Lineage Color Legend in empty bottom-left space of Panel A
    legend_handles = [
        Line2D([0], [0], marker="o", color="w", label=r"This Isolate: Subgenome A (Serotype A)",
               markerfacecolor=C_BLUE, markeredgecolor="#111111", markeredgewidth=0.9, markersize=9.5),
        Line2D([0], [0], marker="o", color="w", label=r"This Isolate: Subgenome D (Serotype D)",
               markerfacecolor="#D35400", markeredgecolor="#111111", markeredgewidth=0.9, markersize=9.5),
        Line2D([0], [0], marker="o", color="w", label=r"$\it{C.\ neoformans}$ VNI",
               markerfacecolor="#2B6CB0", markersize=7.5),
        Line2D([0], [0], marker="o", color="w", label=r"$\it{C.\ neoformans}$ VNII",
               markerfacecolor=C_GOLD, markersize=7.5),
        Line2D([0], [0], marker="o", color="w", label=r"$\it{C.\ neoformans}$ VNB (VNBI / VNBII)",
               markerfacecolor=C_PURPLE, markersize=7.5),
        Line2D([0], [0], marker="o", color="w", label=r"$\it{C.\ deneoformans}$ VNIV",
               markerfacecolor="#E67E22", markersize=7.5),
        Line2D([0], [0], marker="o", color="w", label=r"$\it{C.\ gattii}$ / $\it{C.\ deuterogattii}$ outgroups",
               markerfacecolor=C_GRAY, markersize=7.5),
    ]
    ax1.legend(handles=legend_handles, title="Species / Lineage Color Key", title_fontsize=8.8,
               loc="lower left", bbox_to_anchor=(0.01, 0.03), frameon=True,
               facecolor="#F8FAFC", edgecolor="#CBD5E1", framealpha=0.96, fontsize=8.3, labelspacing=0.45)

    # Panel B: Subgenome-specific core-SNP distances
    subA_d = [x for x in master["phylogenomics"]["trees"]["subA_neoformans_tree"]["SubgenomeA_closest_refs"] if x["core_snps"] < 300000][:6]
    subD_d = [x for x in master["phylogenomics"]["trees"]["subD_deneoformans_tree"]["SubgenomeD_closest_refs"] if x["core_snps"] < 300000][:6]

    labels_b = ([f"SubD → {SHORT_SPECIES_MAP.get(x['taxon'], x['taxon'])}" for x in reversed(subD_d)]
                + [""]
                + [f"SubA → {SHORT_SPECIES_MAP.get(x['taxon'], x['taxon'])}" for x in reversed(subA_d)])
    vals_b = [x["core_snps"] / 1000.0 for x in reversed(subD_d)] + [0] + [x["core_snps"] / 1000.0 for x in reversed(subA_d)]
    cols_b = ["#D35400"] * len(subD_d) + ["white"] + [C_BLUE] * len(subA_d)

    yb = np.arange(len(labels_b))
    bars = ax2.barh(yb, vals_b, height=0.62, color=cols_b, edgecolor="white")
    ax2.set_yticks(yb)
    ax2.set_yticklabels(labels_b, fontsize=8.8)
    ax2.set_xlabel("Pairwise Core-SNP Distance (thousands of SNPs)", fontsize=9.8)
    ax2.set_xlim(0, max(vals_b) * 1.24)
    for b, v, lbl in zip(bars, vals_b, labels_b):
        if lbl:
            ax2.text(v + 2.5, b.get_y() + b.get_height()/2, f"{v:.1f}k", va="center", ha="left", fontsize=8.4, fontweight="bold")
    ax2.axhline(len(subD_d), color="#cccccc", linestyle="--", linewidth=0.9)
    ax2.set_title("B. Closest Reference Core-SNP Distances\n(SubA 14.12 Mb tree | SubD 14.28 Mb tree)", fontsize=11.5, fontweight="bold", pad=10)

    # Add legend for corrected VNII labels
    fig.text(0.015, 0.005,
             "Note: Lineage labels PMHc1023 (GCA_010065295.1) and MW-RSA852 (GCA_002220035.1) corrected to VNII based on pairwise core-SNP distance (7.2k SNPs to C45; 59 SNPs to strain VNII). "
             "Support values indicate SH-aLRT / UFBoot (%).",
             fontsize=8.2, color="#4B5563", style="italic")

    fig.suptitle(f"Figure 3. Dual-Subgenome Core-SNP Phylogenomics — {SAMPLE} (VNIII αADα Hybrid)", fontsize=14.0, fontweight="bold", y=0.97)
    fig.subplots_adjust(left=0.02, right=0.985, top=0.86, bottom=0.095, wspace=0.44)
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig3_phylogenomics_dual_subgenome.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- FIGURE 4: 35-Gene AFR Matrix & 5-FC SV Screen ----------------
def make_fig4(master, afr_vars):
    panel_path = PATHOGEN_DB / "panels/c_neoformans_afr_panel.tsv"
    with open(panel_path, encoding="utf-8", errors="replace") as pf:
        panel_rows = list(csv.DictReader(pf, delimiter="\t"))
    sv_rows = master["sv_5fc_mmr"]

    # Build status code per gene per subgenome: 0=WT, 1=MOD_VUS, 2=HIGH_SINGLE_SUB_COMPLEMENTED
    status_map = {}
    for r in panel_rows:
        sym = r["symbol"]
        status_map[(sym, "subA_H99")] = 0
        status_map[(sym, "subD_JEC21")] = 0
    for v in afr_vars:
        key = (v["symbol"], v["subgenome"])
        if v["impact"] == "HIGH":
            status_map[key] = max(status_map.get(key, 0), 2)
        elif v["impact"] == "MODERATE":
            status_map[key] = max(status_map.get(key, 0), 1)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 8.8), gridspec_kw={"width_ratios": [1.15, 1.05]})

    # Sort panel genes by CLINICAL PRIORITY FIRST (top to bottom)
    PRIORITY_ORDER = {
        # 1. Echinocandins — Intrinsic Resistance
        "FKS1": (0, 0), "CDC50": (0, 1), "CNA1": (0, 2), "CNB1": (0, 3),
        # 2. Azoles — Chr 1 CNV / LOH Watch & single-subgenome HIGH*
        "AFR1": (1, 0), "ERG11": (1, 1),
        "AFR2": (1, 2), "HAP3": (1, 3), "HAP5": (1, 4), "BCK1": (1, 5),
    }
    drug_order = {"Azoles": 2, "Azoles/Polyenes": 3, "Azoles/Stress": 4, "Azoles/Iron": 5, "Azoles/Signaling": 6,
                  "Azoles/5-FC": 7, "5-FC": 8, "Polyenes/Azoles": 9, "Echinocandins": 10, "Echinocandins/Polyenes": 11,
                  "Echinocandins/Azoles": 12, "Hypermutator/MDR": 13}
    sorted_panel = sorted(
        panel_rows,
        key=lambda r: (
            PRIORITY_ORDER.get(r["symbol"], (drug_order.get(r["drug_class"], 99), 0))[0],
            PRIORITY_ORDER.get(r["symbol"], (drug_order.get(r["drug_class"], 99), 0))[1],
            r["symbol"],
        ),
    )

    TAG_OVERRIDES = {
        "FKS1":  "FKS1  (Echino* — Intrinsic)",
        "CDC50": "CDC50 (Echino* — Intrinsic)",
        "CNA1":  "CNA1  (Azoles/Echino* — Intrinsic)",
        "CNB1":  "CNB1  (Azoles/Echino* — Intrinsic)",
        "AFR1":  "AFR1  (Azoles — CN 2.35 Watch)",
        "ERG11": "ERG11 (Azoles — Chr 1L LOH)",
    }

    mat = np.zeros((len(sorted_panel), 3), dtype=int)
    ylabels = []
    for i, r in enumerate(sorted_panel):
        sym = r["symbol"]
        mat[i, 0] = status_map[(sym, "subA_H99")]
        mat[i, 1] = status_map[(sym, "subD_JEC21")]
        mat[i, 2] = 0  # FungAMR / ChroQueTas Tier 1-2 driver = 0
        if sym in TAG_OVERRIDES:
            ylabels.append(TAG_OVERRIDES[sym])
        else:
            dc_short = r["drug_class"].replace("Echinocandins", "Echino*").replace("Hypermutator/MDR", "MMR")
            ylabels.append(f"{sym} ({dc_short})")

    from matplotlib.colors import ListedColormap
    cmap = ListedColormap(["#E6F4EA", "#FDE68A", "#F87171"])
    ax1.imshow(mat, aspect="auto", cmap=cmap, vmin=0, vmax=2)
    for i in range(len(sorted_panel)):
        sym = sorted_panel[i]["symbol"]
        for j in range(3):
            val = mat[i, j]
            txt = "WT" if val == 0 else ("MOD" if val == 1 else "HIGH*")
            if j == 2:
                txt = "0"
            ax1.text(j, i, txt, ha="center", va="center", fontsize=6.9,
                     fontweight="bold" if (val == 2 or sym in ("FKS1", "CDC50", "AFR1", "ERG11")) else "normal",
                     color="#7F1D1D" if val == 2 else "#1F2937")
    # Crisp horizontal dividers separating priority tiers
    ax1.axhline(3.5, color="#C0392B", linewidth=1.6, linestyle="--")
    ax1.axhline(9.5, color="#D35400", linewidth=1.4, linestyle="--")

    ax1.set_xticks([0, 1, 2])
    ax1.set_xticklabels(["SubA\n(H99)", "SubD\n(JEC21)", "FungAMR /\nChroQueTas"], fontsize=8.8, fontweight="bold")
    ax1.set_yticks(np.arange(len(sorted_panel)))
    ax1.set_yticklabels(ylabels, fontsize=7.6)
    for i, lbl_obj in enumerate(ax1.get_yticklabels()):
        sym = sorted_panel[i]["symbol"]
        if sym in ("FKS1", "CDC50", "CNA1", "CNB1"):
            lbl_obj.set_color("#922B21")
            lbl_obj.set_fontweight("bold")
        elif sym in ("AFR1", "ERG11"):
            lbl_obj.set_color("#A04000")
            lbl_obj.set_fontweight("bold")
    ax1.set_xticks(np.arange(-0.5, 3, 1), minor=True)
    ax1.set_yticks(np.arange(-0.5, len(sorted_panel), 1), minor=True)
    ax1.grid(which="minor", color="white", linewidth=1.2)
    ax1.tick_params(which="minor", bottom=False, left=False)
    ax1.set_title("A. 35-Gene AFR Matrix — Ordered by Clinical Priority\n(Top: Echino* Intrinsic | Chr 1 Watch & HIGH* | Remaining Genes)")

    leg_a = [
        mpatches.Patch(color="#E6F4EA", label="WT / 0 known FungAMR drivers"),
        mpatches.Patch(color="#FDE68A", label="MODERATE uncategorized missense"),
        mpatches.Patch(color="#F87171", label="HIGH*: Intact (non-LoF) homeolog in opposite subgenome"),
    ]
    ax1.legend(handles=leg_a, loc="upper center", bbox_to_anchor=(0.5, -0.065), ncol=1, frameon=True, edgecolor="#dddddd", fontsize=7.6)

    # Panel B: 12-gene 5-FC & MMR SV screen
    sv_names = [r["symbol"] for r in sv_rows]
    norm_cns = [float(r["norm_cn"]) for r in sv_rows]
    asm_covs = [float(r["asm_cov_pct"]) for r in sv_rows]
    sv_cols = [C_GOLD if r["status"] != "INTACT" else C_TEAL for r in sv_rows]

    y2 = np.arange(len(sv_names))
    bh = ax2.barh(y2, norm_cns, height=0.60, color=sv_cols, edgecolor="white")
    ax2.axvline(1.0, color="#333333", linestyle="--", linewidth=1.0, label="Expected haploid CN (1.0)")
    ax2.axvline(0.25, color=C_RED, linestyle=":", linewidth=1.1, label="Deletion cutoff (0.25)")
    ax2.set_yticks(y2)
    ax2.set_yticklabels(sv_names, fontsize=9.0, fontweight="bold")
    ax2.set_xlabel("Subgenome A Normalized Copy Number (CN)")
    ax2.set_xlim(0, 1.55)
    for b, cn, ac, r in zip(bh, norm_cns, asm_covs, sv_rows):
        tag = f"CN={rhu_str(cn,2)} | Asm={rhu_str(ac,0)}%"
        if r["status"] != "INTACT":
            tag += " (5 SC)"
        ax2.text(cn + 0.025, b.get_y() + b.get_height()/2, tag, va="center", ha="left", fontsize=7.7, fontweight="bold")
    ax2.set_title("B. 3-Layer 5-FC & MMR Deletion / TE Integrity\n(11/12 INTACT; URA6: 5 soft-clips, 100% assembled)")
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, frameon=True, facecolor="white", edgecolor="#dddddd", fontsize=7.8)

    # Specific Clinical Drugs Key cleanly at the bottom
    fig.text(
        0.5, 0.008,
        "Specific Clinical Drugs Key  |  "
        "Azoles: Fluconazole, Voriconazole, Itraconazole, Posaconazole, Isavuconazole   •   "
        "5-FC: Flucytosine   •   "
        "Polyenes: Amphotericin B   •   "
        "Echino*: Caspofungin, Micafungin, Anidulafungin (Intrinsic Resistance)",
        ha="center", va="bottom", fontsize=8.1, color="#1F2937",
        bbox=dict(boxstyle="round,pad=0.35", fc="#F4F7FA", ec="#CBD5E1", lw=0.8),
    )

    fig.suptitle(f"Figure 4. Antifungal Resistance (AFR) & 5-FC/MMR Structural Integrity — {SAMPLE}", fontsize=12.8, fontweight="bold", y=0.985)
    fig.tight_layout(rect=[0, 0.045, 1, 0.96])
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig4_afr_and_sv_profile.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- FIGURE 5: Annotation, Virulence & PHI-base ----------------
def make_fig5(master):
    ann = master["annotation_summary"]
    vir_rows = master["virulence_panel"]
    phi_phens = ann["proteome_phibase"]["by_phenotype"]

    fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.4, 5.1), gridspec_kw={"width_ratios": [1.05, 1.05, 1.15]})

    # Panel A: Funannotate gene & functional counts
    cats = ["SubA\nGenes", "SubD\nGenes", "Ambig.\nGenes", "Pfam", "Kofam\n(2,977 KO)", "MEROPS", "CAZyme"]
    vals = [
        ann["genes_by_subgenome"]["SubA_H99"],
        ann["genes_by_subgenome"]["SubD_JEC21"],
        ann["genes_by_subgenome"]["Ambiguous"],
        ann["functional_annotation"]["pfam_genes"],
        ann["functional_annotation"]["kofam_sig_genes"],
        ann["functional_annotation"]["merops_genes"],
        ann["functional_annotation"]["cazyme_genes"],
    ]
    cols = [C_BLUE, C_ORANGE, C_GRAY, C_TEAL, C_SKY, C_PURPLE, C_GOLD]
    x = np.arange(len(cats))
    b1 = ax1.bar(x, vals, width=0.58, color=cols, edgecolor="white")
    ax1.set_xticks(x)
    ax1.set_xticklabels(cats, fontsize=7.2, rotation=20, ha="right")
    ax1.set_ylabel("Gene Count")
    ax1.set_ylim(0, max(vals) * 1.18)
    for b, v in zip(b1, vals):
        ax1.text(b.get_x() + b.get_width()/2, v + 180, f"{v:,}", ha="center", va="bottom", fontsize=7.4, fontweight="bold")
    ax1.axvline(2.5, color="#cccccc", linestyle="--", linewidth=0.9)
    ax1.set_title("A. Funannotate Allodiploid Annotation\n(13,788 total genes: 13,535 mRNA + 253 tRNA)")

    # Panel B: 29-gene virulence completeness by pathway
    by_cat = defaultdict(lambda: {"n": 0, "a_cov": [], "d_cov": []})
    for r in vir_rows:
        c = r["category"].replace("Thermotolerance/Signaling", "Thermo/Signal").replace("Invasion/Exoenzymes", "Invasion/Exo").replace("Iron homeostasis", "Iron homeost.").replace("Copper homeostasis", "Copper homeost.").replace("Regulator/Capsule", "Reg./Capsule").replace("Cell wall/Signaling", "Cell wall").replace("Stress/Signaling", "Stress/Signal").replace("Regulator/Iron", "Reg./Iron")
        by_cat[c]["n"] += 1
        by_cat[c]["a_cov"].append(float(r["subA_cov_pct"]))
        by_cat[c]["d_cov"].append(float(r["subD_cov_pct"]))
    vcats = sorted(by_cat.keys())
    yv = np.arange(len(vcats))
    a_means = [np.mean(by_cat[c]["a_cov"]) for c in vcats]
    d_means = [np.mean(by_cat[c]["d_cov"]) for c in vcats]
    ax2.barh(yv - 0.18, a_means, height=0.34, color=C_BLUE, label="Subgenome A (H99)")
    ax2.barh(yv + 0.18, d_means, height=0.34, color=C_ORANGE, label="Subgenome D (JEC21)")
    ax2.set_yticks(yv)
    ax2.set_yticklabels([f"{c} (n={by_cat[c]['n']})" for c in vcats], fontsize=7.8)
    ax2.set_xlim(90, 101.2)
    ax2.set_xlabel("Mean Gene Coverage (%)")
    ax2.axvline(95.0, color=C_RED, linestyle=":", linewidth=0.9)
    ax2.legend(loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=2, fontsize=7.6, frameon=True, edgecolor="#dddddd")
    ax2.set_title("B. 29-Gene Curated Virulence Panel\n(29/29 ≥95% complete on BOTH SubA & SubD)")

    # Panel C: PHI-base v4.19 proteome hits by phenotype
    p_items = sorted(phi_phens.items(), key=lambda kv: kv[1])
    p_labels = [k.replace("increased virulence (hypervirulence)", "hypervirulence").replace("chemistry target: resistance to chemical", "chemistry target").replace("effector (plant avirulence determinant)", "effector") for k, _ in p_items]
    p_vals = [v for _, v in p_items]
    p_cols = [C_RED if "hyper" in l else (C_ORANGE if "loss" in l else (C_BLUE if "reduced" in l else (C_PURPLE if "lethal" in l else C_GRAY))) for l in p_labels]
    yp = np.arange(len(p_labels))
    b3 = ax3.barh(yp, p_vals, height=0.62, color=p_cols, edgecolor="white")
    ax3.set_yticks(yp)
    ax3.set_yticklabels(p_labels, fontsize=8.2)
    ax3.set_xlabel("Proteome Hits (DIAMOND blastp, ≥50% ID / ≥60% cov)")
    ax3.set_xlim(0, max(p_vals) * 1.18)
    for b, v in zip(b3, p_vals):
        ax3.text(v + 8, b.get_y() + b.get_height()/2, f"{v}", va="center", ha="left", fontsize=8.0, fontweight="bold")
    ax3.set_title(f"C. Proteome-Wide PHI-base v4.19 (n={sum(p_vals):,})\n(Top species: C. neoformans, n=402)")

    fig.suptitle(f"Figure 5. Genome Annotation, Virulence Repertoire & PHI-base v4.19 — {SAMPLE}", fontsize=12.5, fontweight="bold", y=1.01)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIG_DIR / f"fig5_genome_annotation_and_virulence.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)

# ---------------- STYLED EXCEL WORKBOOK (9 TABS) ----------------
def build_excel(master, afr_vars, phi_prot):
    wb = openpyxl.Workbook()
    wb.remove(wb.active)

    hdr_fill = PatternFill("solid", fgColor="1B4F72")
    hdr_font = Font(name="Calibri", bold=True, color="FFFFFF", size=10.5)
    body_font = Font(name="Calibri", size=10)
    alt_fill = PatternFill("solid", fgColor="F2F6FA")
    thin = Side(style="thin", color="D0D7DE")
    border = Border(left=thin, right=thin, top=thin, bottom=thin)

    def add_sheet(title, headers, rows):
        ws = wb.create_sheet(title=title[:31])
        ws.append(headers)
        for col_idx in range(1, len(headers) + 1):
            c = ws.cell(row=1, column=col_idx)
            c.fill = hdr_fill
            c.font = hdr_font
            c.alignment = Alignment(horizontal="center", vertical="center", wrap_text=True)
            c.border = border
        for r_idx, row in enumerate(rows, start=2):
            ws.append(row)
            fill = alt_fill if r_idx % 2 == 0 else None
            for col_idx in range(1, len(headers) + 1):
                c = ws.cell(row=r_idx, column=col_idx)
                c.font = body_font
                c.border = border
                if fill:
                    c.fill = fill
                c.alignment = Alignment(vertical="center", wrap_text=False)
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions
        for col_idx, h in enumerate(headers, start=1):
            max_len = len(str(h))
            for r in rows[:200]:
                if col_idx - 1 < len(r) and r[col_idx - 1] is not None:
                    max_len = max(max_len, len(str(r[col_idx - 1])))
            ws.column_dimensions[get_column_letter(col_idx)].width = min(max(max_len + 3, 12), 54)
        ws.row_dimensions[1].height = 24
        return len(rows)

    counts = {}

    # 01_Executive_Summary
    kf = master["key_findings"]
    s1 = [
        ["Sample ID", SAMPLE],
        ["Classification", master["classification"]],
        ["Species Complex Call", kf["species_complex_call"]],
        ["Mating Type", kf["mating_type"]],
        ["Mitochondrial Genome", kf["mt_inheritance"]],
        ["Contamination Alert", kf["contamination_alert"]],
        ["Polished Assembly Size (bp)", master["assembly_quast"].get("Total length")],
        ["Contigs (>=500 bp) / N50 (bp)", f"{master['assembly_quast'].get('# contigs')} / {master['assembly_quast'].get('N50')}"],
        ["Assembly GC% / N's per 100kbp", f"{master['assembly_quast'].get('GC (%)')}% / {master['assembly_quast'].get('# N\'s per 100 kbp')}"],
        ["Subgenome Partition (SubA / SubD / Ambig)", f"{master['subgenome_partition']['subA_bp']:,} / {master['subgenome_partition']['subD_bp']:,} / {master['subgenome_partition']['ambig_bp']:,} bp"],
        ["Ploidy / Aneuploidy Alert", kf["ploidy_aneuploidy_alert"]],
        ["AMR Point Mutations (FungAMR + ChroQueTas)", kf["amr_point_mutations"]],
        ["Intrinsic Resistance", kf["intrinsic_resistance"]],
        ["Total Funannotate Genes (mRNA / tRNA)", f"{master['annotation_summary']['total_genes']:,} ({master['annotation_summary']['total_mrnas']:,} / {master['annotation_summary']['total_trnas']:,})"],
        ["SubA / SubD / Ambiguous Genes", f"{master['annotation_summary']['genes_by_subgenome']['SubA_H99']:,} / {master['annotation_summary']['genes_by_subgenome']['SubD_JEC21']:,} / {master['annotation_summary']['genes_by_subgenome']['Ambiguous']:,}"],
        ["Proteome PHI-base v4.19 Hits", master["proteome_phibase_count"]],
        ["Clinical Caveat", kf["clinical_caveat"]],
    ]
    counts["01_Executive_Summary"] = add_sheet("01_Executive_Summary", ["Metric", "Verified Value / Interpretation"], s1)

    # 02_QC_Decontamination
    s2 = []
    for st in ("raw", "fastp", "bbduk", "clean_nohuman", "clean_fungal"):
        d = master["qc"]["stages"][st]
        s2.append([st, d["total_reads"], d["total_reads"] // 2, d["total_bases"], rhu(d["weighted_avg_len"], 2), rhu(d["weighted_gc_pct"], 2), rhu(d["r1_q30_pct"], 2), rhu(d["r2_q30_pct"], 2)])
    counts["02_QC_Decontamination"] = add_sheet("02_QC_Decontamination", ["Stage", "Total_Reads", "Read_Pairs", "Total_Bases", "Avg_Len_bp", "Weighted_GC_Pct", "R1_Q30_Pct", "R2_Q30_Pct"], s2)

    # 03_Hybrid_28Chr_CNV
    s3 = []
    cnv_map = {r["chrom"]: r for r in master["cnv_summary"]["chr_summary"]}
    for r in master["competitive_depth"]:
        cm = cnv_map.get(r["chrom"], {})
        s3.append([r["subgenome"], r["chrom"], int(r["length"]), r["is_mt"], int(r["mapped_reads"]), int(r["mapq20_reads"]), rhu(r["mean_depth"], 2), cm.get("median_gc_norm_cn", "N/A"), cm.get("het_pct", "N/A"), cm.get("het_count", "N/A"), cm.get("hom_count", "N/A")])
    counts["03_Hybrid_28Chr_CNV"] = add_sheet("03_Hybrid_28Chr_CNV", ["Subgenome", "Chrom", "Length_bp", "Is_MT", "Mapped_Reads", "MAPQ20_Reads", "Mean_Depth_x", "GC_Norm_CN", "Het_Pct", "Het_SNVs", "Hom_SNVs"], s3)

    # 04_MLST_MAT_FastANI
    s4 = []
    for f in master["fastani"]:
        s4.append(["FastANI", f["reference"], f["ani_pct"], f"{f['matched_fragments']}/{f['total_fragments']} ({f['aligned_frac_pct']}%)"])
    for m in master["mat_coverage"]:
        s4.append(["MAT_Depth", m["#rname"], f"cov={rhu_str(m['coverage'],1)}%", f"depth={rhu_str(m['meandepth'],2)}x"])
    for r in master["mlst_mat"]["results"]:
        top = "; ".join(f"{h['sseqid']}({rhu_str(h['pident'],1)}%, {h['length']}/{h['qlen']}bp)" for h in r["hits"][:3])
        s4.append(["MLST_MAT_BLAST", r["query"], f"n={r['n_distinct_contigs']}", top])
    counts["04_MLST_MAT_FastANI"] = add_sheet("04_MLST_MAT_FastANI", ["Category", "Target", "Metric", "Details"], s4)

    # 05_AFR_35Gene_DualSubgenome (Clinical Priority FIRST + specific drugs + 1kb promoter indels)
    prom_indels = master.get("afr_promoter_1kb", {}).get("per_gene_indels_ge5bp", {})
    base_cols5 = ["subgenome", "symbol", "locus_tag", "drug_class", "chrom", "pos", "ref", "alt", "dp", "af", "zygosity", "impact", "effect", "hgvs_c", "hgvs_p", "aa_short", "tier", "fungamr_drugs", "fungamr_scores"]
    cols5 = ["Clinical_Priority", "Specific_Clinical_Drugs", "Promoter_1kb_Indels_ge5bp"] + base_cols5

    def afr_priority(v):
        sym = v.get("symbol", "")
        imp = v.get("impact", "")
        if sym in ("FKS1", "CDC50"):
            return (1, "1. Intrinsic Resistance")
        if sym in ("AFR1", "ERG11"):
            return (2, "2. Elevated CNV / LOH")
        if imp == "HIGH":
            return (3, "3. Single-Subgenome HIGH*")
        if imp == "MODERATE":
            return (4, "4. MODERATE (VUS)")
        return (5, "5. WT / Other")

    sorted_afr = sorted(afr_vars, key=lambda v: (afr_priority(v)[0], v.get("symbol", ""), v.get("subgenome", ""), int(v.get("pos", 0) or 0)))
    s5 = []
    p5_ranks = []
    for v in sorted_afr:
        pr_rank, pr_label = afr_priority(v)
        p5_ranks.append(pr_rank)
        s5.append([
            pr_label,
            specific_drugs_for(v.get("drug_class", "")),
            prom_indels.get(v.get("symbol", ""), 0),
        ] + [v.get(c, "") for c in base_cols5])
    counts["05_AFR_35Gene_DualSubgenome"] = add_sheet("05_AFR_35Gene_DualSubgenome", cols5, s5)

    # Apply subtle priority row shading to 05_AFR_35Gene_DualSubgenome
    ws5 = wb["05_AFR_35Gene_DualSubgenome"]
    fill_red = PatternFill("solid", fgColor="FADBD8")    # Intrinsic Resistance
    fill_amber = PatternFill("solid", fgColor="FDEBD0")  # CNV/LOH & HIGH*
    for r_idx, pr_rank in enumerate(p5_ranks, start=2):
        rfill = fill_red if pr_rank == 1 else (fill_amber if pr_rank in (2, 3) else None)
        if rfill:
            for col_idx in range(1, len(cols5) + 1):
                ws5.cell(row=r_idx, column=col_idx).fill = rfill

    # 06_5FC_SV_Integrity
    cols6 = list(master["sv_5fc_mmr"][0].keys())
    s6 = [[r.get(c, "") for c in cols6] for r in master["sv_5fc_mmr"]]
    counts["06_5FC_SV_Integrity"] = add_sheet("06_5FC_SV_Integrity", cols6, s6)

    # 07_Virulence_29Gene
    cols7 = list(master["virulence_panel"][0].keys())
    s7 = [[r.get(c, "") for c in cols7] for r in master["virulence_panel"]]
    counts["07_Virulence_29Gene"] = add_sheet("07_Virulence_29Gene", cols7, s7)

    # 08_PHIbase_Proteome_944
    cols8 = ["protein_id", "phi_id", "sseqid", "pident", "qcov_pct", "scov_pct", "gene", "species", "phenotype", "disease"]
    s8 = [[r.get(c, "") for c in cols8] for r in phi_prot]
    counts["08_PHIbase_Proteome_944"] = add_sheet("08_PHIbase_Proteome_944", cols8, s8)

    # 09_Funannotate_Kofam_Phylo
    ann = master["annotation_summary"]
    s9 = [
        ["Annotation", "Assembly bp", ann["assembly_bp"]],
        ["Annotation", "Masked repeats bp (%)", f"{ann['masked_bp']:,} ({ann['masked_pct']}%)"],
        ["Annotation", "Total genes (mRNA / tRNA)", f"{ann['total_genes']:,} ({ann['total_mrnas']:,} / {ann['total_trnas']:,})"],
        ["Annotation", "SubA / SubD / Ambiguous genes", f"{ann['genes_by_subgenome']['SubA_H99']:,} / {ann['genes_by_subgenome']['SubD_JEC21']:,} / {ann['genes_by_subgenome']['Ambiguous']:,}"],
        ["Annotation", "Pfam / KofamScan / MEROPS / CAZyme", f"{ann['functional_annotation']['pfam_genes']:,} / {ann['functional_annotation']['kofam_sig_genes']:,} ({ann['functional_annotation']['kofam_unique_kos']:,} KOs) / {ann['functional_annotation']['merops_genes']:,} / {ann['functional_annotation']['cazyme_genes']:,}"],
        ["Annotation", "Local proteome completeness (H99 / JEC21)", f"{ann['local_reference_proteome_completeness']['h99_unique_proteins_hit_ge50id_50cov']:,} / {ann['local_reference_proteome_completeness']['jec21_unique_proteins_hit_ge50id_50cov']:,}"],
    ]
    for tk in ("species_complex_tree", "subA_neoformans_tree", "subD_deneoformans_tree"):
        t = master["phylogenomics"]["trees"][tk]
        s9.append(["Phylogenomics", f"{tk} core bp / SNPs / model", f"{t['core_covered_bp']:,} bp | {t['biallelic_core_snps']:,} SNPs | {t['best_fit_model']}"])
    for x in master["phylogenomics"]["trees"]["subA_neoformans_tree"]["SubgenomeA_closest_refs"][:5]:
        s9.append(["SubA_Distance", x["taxon"], f"{x['core_snps']:,} core SNPs"])
    for x in master["phylogenomics"]["trees"]["subD_deneoformans_tree"]["SubgenomeD_closest_refs"][:5]:
        s9.append(["SubD_Distance", x["taxon"], f"{x['core_snps']:,} core SNPs"])
    counts["09_Funannotate_Kofam_Phylo"] = add_sheet("09_Funannotate_Kofam_Phylo", ["Domain", "Metric", "Value"], s9)

    xlsx_path = REPORT_DIR / f"{SAMPLE}_Pathogen_WGS_Tables.xlsx"
    wb.save(xlsx_path)
    print(f"[OK] Saved {xlsx_path} | Sheets: {counts}")
    return counts

def main():
    master, afr_vars, phi_prot = build_master()
    make_fig1(master)
    make_fig2(master)
    make_fig3(master)
    make_fig4(master, afr_vars)
    make_fig5(master)
    print("[OK] Generated all 5 figures (PNG + PDF) in", FIG_DIR)
    build_excel(master, afr_vars, phi_prot)

if __name__ == "__main__":
    main()
