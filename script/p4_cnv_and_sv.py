#!/usr/bin/env python3
"""
p4_cnv_and_sv.py — GC-corrected 28-chromosome CNV/aneuploidy profiling (5 kb + 1 kb on Chr 1),
per-chromosome BAF (heterozygous allele balance), and 3-layer 5-FC/MMR deletion & TE screen.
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
HYBRID_REF = PATHOGEN_DB / "ref/H99_plus_JEC21_hybrid_check.fna"
H99_GFF = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1.gff3"
AFR_PANEL = PATHOGEN_DB / "panels/c_neoformans_afr_panel.tsv"

TARGET_5FC_MMR = {
    "FCY2", "FCY1", "FUR1", "UXS1", "URA6", "NRG1", "UGD1",
    "BCK1", "RAN1", "MSH2", "MLH1", "PMS1",
}

def load_fasta_lengths_and_seqs(fa_path):
    seqs = {}
    cur = None
    buf = []
    with open(fa_path) as f:
        for line in f:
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

def gc_pct(s):
    if not s:
        return 0.0
    gc = s.count("G") + s.count("C")
    at = s.count("A") + s.count("T")
    tot = gc + at
    return (100.0 * gc / tot) if tot else 0.0

def median(vals):
    if not vals:
        return 0.0
    s = sorted(vals)
    n = len(s)
    m = n // 2
    return (s[m] if n % 2 == 1 else 0.5 * (s[m - 1] + s[m]))

def make_windows(seqs, win_size, out_bed, chrom_filter=None):
    info = []
    with open(out_bed, "w") as f:
        for ch, seq in seqs.items():
            if chrom_filter and ch not in chrom_filter:
                continue
            # skip MT (<50kb)
            if len(seq) < 50000:
                continue
            for s in range(0, len(seq), win_size):
                e = min(s + win_size, len(seq))
                sub = seq[s:e]
                f.write(f"{ch}\t{s}\t{e}\n")
                info.append((ch, s, e, gc_pct(sub)))
    return info

def run_mosdepth_bed(bam, bed, prefix, threads=8):
    subprocess.check_call([
        "pixi", "run", "-e", "pathogen", "mosdepth",
        "-t", str(threads), "-Q", "20", "-b", str(bed),
        "-n", "--fast-mode", str(prefix), str(bam)
    ], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    depths = []
    reg_gz = f"{prefix}.regions.bed.gz"
    with gzip.open(reg_gz, "rt") as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            depths.append(float(p[3]))
    return depths

def gc_normalize(windows, depths):
    # Separate by subgenome (H99 vs JEC21) and normalize by 2% GC bins
    out = []
    for sub in ("H99", "JEC21"):
        idxs = [i for i, w in enumerate(windows) if w[0].startswith(f"{sub}__") and depths[i] > 0]
        all_med = median([depths[i] for i in idxs])
        bins = defaultdict(list)
        for i in idxs:
            b = int(round(windows[i][3] / 2.0) * 2)
            bins[b].append(depths[i])
        bin_med = {b: median(v) for b, v in bins.items() if len(v) >= 10}
        # Compute GC-corrected depth
        corr_vals = []
        for i in idxs:
            b = int(round(windows[i][3] / 2.0) * 2)
            ref_m = bin_med.get(b, all_med)
            c = depths[i] * (all_med / ref_m) if ref_m > 0 else depths[i]
            corr_vals.append((i, c))
        # Re-baseline CN=1.0 to autosomal median of GC-corrected depth
        cn_base = median([c for _, c in corr_vals])
        corr_map = {i: (c, c / cn_base if cn_base > 0 else 0.0) for i, c in corr_vals}
        for i, w in enumerate(windows):
            if not w[0].startswith(f"{sub}__"):
                continue
            ch, s, e, g = w
            c, cn = corr_map.get(i, (0.0, 0.0))
            out.append({
                "subgenome": sub,
                "chrom": ch,
                "start": s,
                "end": e,
                "gc_pct": round(g, 2),
                "raw_depth": round(depths[i], 2),
                "gc_corr_depth": round(c, 2),
                "cn": round(cn, 3),
            })
    return out

def compute_baf_by_chrom(vcf_gz):
    by_chr = defaultdict(lambda: {"hom": 0, "het": 0, "het_afs": []})
    if not os.path.exists(vcf_gz):
        return {}
    with gzip.open(vcf_gz, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            ch, fmt, smp = p[0], p[8], p[9]
            fd = dict(zip(fmt.split(":"), smp.split(":")))
            try:
                ao = float(fd.get("AO", "0").split(",")[0])
                dp = float(fd.get("DP", "0"))
                af = ao / dp if dp > 0 else 0.0
            except ValueError:
                continue
            if af >= 0.85:
                by_chr[ch]["hom"] += 1
            elif 0.15 <= af < 0.85:
                by_chr[ch]["het"] += 1
                by_chr[ch]["het_afs"].append(af)
    res = {}
    for ch, d in by_chr.items():
        tot = d["hom"] + d["het"]
        res[ch] = {
            "hom_count": d["hom"],
            "het_count": d["het"],
            "het_pct": round(100.0 * d["het"] / tot, 2) if tot else 0.0,
            "median_het_af": round(median(d["het_afs"]), 3) if d["het_afs"] else None,
        }
    return res

def load_panel_and_exons():
    panel = []
    with open(AFR_PANEL) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            panel.append(r)
    exons = defaultdict(list)
    with open(H99_GFF) as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 9 and p[2] == "CDS":
                attrs = dict(kv.split("=", 1) for kv in p[8].split(";") if "=" in kv)
                lt = attrs.get("locus_tag", "")
                if lt:
                    exons[lt].append((p[0], int(p[3]), int(p[4]), p[6]))
    return panel, exons

def screen_5fc_deletion_te(sample, subA_bam, polished_fa, h99_baseline_depth, panel, exons, out_dir):
    results = []
    # Run minimap2 asm5 once: polished -> H99 reference
    paf = out_dir / f"{sample}_polished_to_H99.paf"
    h99_fna = PATHOGEN_DB / "ref/C_neoformans_H99/GCF_000149245.1.fna"
    if not paf.exists():
        subprocess.check_call([
            "pixi", "run", "-e", "pathogen", "minimap2", "-x", "asm5",
            "--cs=short", "-t", "16", str(h99_fna), str(polished_fa)
        ], stdout=open(paf, "w"), stderr=subprocess.DEVNULL)

    # Load PAF alignments
    paf_alns = defaultdict(list)
    with open(paf) as f:
        for line in f:
            p = line.rstrip("\n").split("\t")
            tname, tstart, tend = p[5], int(p[7]), int(p[8])
            cs_tag = ""
            for t in p[12:]:
                if t.startswith("cs:Z:"):
                    cs_tag = t[5:]
                    break
            large_indels = []
            for m in re.finditer(r"([+-])([a-zA-Z]+)", cs_tag):
                if len(m.group(2)) >= 50:
                    large_indels.append({"op": m.group(1), "len": len(m.group(2))})
            paf_alns[tname].append({"start": tstart, "end": tend, "qname": p[0], "large_indels": large_indels})

    for row in panel:
        sym = row["symbol"]
        if sym not in TARGET_5FC_MMR:
            continue
        lt, ch = row["locus_tag"], row["chrom"]
        gs, ge = int(row["start"]), int(row["end"])
        region = f"{ch}:{gs}-{ge}"
        # Layer 1: exon breadth (>=5x) and normalized depth
        exon_list = sorted(exons.get(lt, []))
        low_exons = 0
        min_breadth = 100.0
        mean_depths = []
        for ech, es, ee, _ in exon_list:
            out = subprocess.check_output(
                ["pixi", "run", "-e", "samtools", "samtools", "depth", "-a", "-r", f"{ech}:{es}-{ee}", str(subA_bam)],
                text=True,
            )
            ds = [int(line.split("\t")[2]) for line in out.strip().splitlines() if line]
            if not ds:
                continue
            b5 = 100.0 * sum(1 for d in ds if d >= 5) / len(ds)
            md = sum(ds) / len(ds)
            min_breadth = min(min_breadth, b5)
            mean_depths.append(md)
            if md / h99_baseline_depth < 0.25 or b5 < 50.0:
                low_exons += 1
        gene_mean_d = sum(mean_depths) / len(mean_depths) if mean_depths else 0.0
        norm_cn = gene_mean_d / h99_baseline_depth if h99_baseline_depth > 0 else 0.0

        # Layer 2: soft-clips (>=15 bp S) & discordant mates in gene +-2kb
        flank_reg = f"{ch}:{max(1, gs-2000)}-{ge+2000}"
        sc_positions = defaultdict(int)
        disc_reads = 0
        sam_out = subprocess.check_output(
            ["pixi", "run", "-e", "samtools", "samtools", "view", "-F", "2308", str(subA_bam), flank_reg],
            text=True,
        )
        for line in sam_out.splitlines():
            p = line.split("\t")
            flag, pos, cigar = int(p[1]), int(p[3]), p[5]
            if not (flag & 2):
                disc_reads += 1
            for m in re.finditer(r"(\d+)S", cigar):
                if int(m.group(1)) >= 15:
                    # bin to 50 bp window
                    sc_positions[(pos // 50) * 50] += 1
        max_sc_cluster = max(sc_positions.values()) if sc_positions else 0
        sc_flag = max_sc_cluster >= 5

        # Layer 3: asm5 contig intactness & >=50 bp indels
        overlapping = [a for a in paf_alns.get(ch, []) if a["start"] <= ge and a["end"] >= gs]
        cov_bases = 0
        if overlapping:
            # union coverage across gene
            intervals = sorted((max(gs, a["start"]), min(ge, a["end"])) for a in overlapping)
            cur_s, cur_e = intervals[0]
            for s, e in intervals[1:]:
                if s <= cur_e:
                    cur_e = max(cur_e, e)
                else:
                    cov_bases += cur_e - cur_s
                    cur_s, cur_e = s, e
            cov_bases += cur_e - cur_s
        asm_cov_pct = round(100.0 * cov_bases / max(1, ge - gs), 1)
        large_indels = [li for a in overlapping for li in a["large_indels"]]

        status = "INTACT"
        if low_exons > 0 or norm_cn < 0.25 or asm_cov_pct < 80.0:
            status = "DELETION_CANDIDATE"
        elif sc_flag or large_indels:
            status = "BREAKPOINT_OR_INDEL_FLAG"

        results.append({
            "symbol": sym, "locus_tag": lt, "region": region,
            "n_exons": len(exon_list), "low_depth_exons": low_exons,
            "min_exon_breadth_5x_pct": round(min_breadth, 1),
            "mean_depth": round(gene_mean_d, 2), "norm_cn": round(norm_cn, 3),
            "max_softclip_cluster_ge15bp": max_sc_cluster,
            "discordant_reads_flank2kb": disc_reads,
            "asm_contigs_overlapping": len(overlapping),
            "asm_cov_pct": asm_cov_pct,
            "large_indels_ge50bp": len(large_indels),
            "status": status,
        })
    return results

def main():
    sample = sys.argv[1]
    out_dir = ROOT / "result/cnv_sv"
    out_dir.mkdir(parents=True, exist_ok=True)
    comp_bam = ROOT / f"result/variant_calling/{sample}/{sample}_competitive_dedup.bam"
    subA_bam = ROOT / f"result/variant_calling/{sample}/{sample}_subA_H99.bam"
    subA_vcf = ROOT / f"result/variant_calling/{sample}/{sample}_subA_H99_annotated.vcf.gz"
    subD_vcf = ROOT / f"result/variant_calling/{sample}/{sample}_subD_JEC21_annotated.vcf.gz"
    polished_fa = ROOT / f"result/assembly_polished/{sample}_polished.fasta"

    print(f"=== [p4_cnv_and_sv] Running for {sample} ===")
    seqs = load_fasta_lengths_and_seqs(HYBRID_REF)

    # 1. 5 kb windows across all 28 nuclear chromosomes
    bed5k = out_dir / f"{sample}_win5k.bed"
    win5k = make_windows(seqs, 5000, bed5k)
    d5k = run_mosdepth_bed(comp_bam, bed5k, out_dir / f"{sample}_5k")
    norm5k = gc_normalize(win5k, d5k)

    tsv5k = out_dir / f"{sample}_cnv_5kb.tsv"
    with open(tsv5k, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["subgenome","chrom","start","end","gc_pct","raw_depth","gc_corr_depth","cn"], delimiter="\t")
        w.writeheader()
        w.writerows(norm5k)

    # Per-chromosome summary + BAF
    baf_a = compute_baf_by_chrom(str(subA_vcf))
    baf_d = compute_baf_by_chrom(str(subD_vcf))
    chr_groups = defaultdict(list)
    for r in norm5k:
        chr_groups[(r["subgenome"], r["chrom"])].append(r)

    chr_summary = []
    h99_base_depth = 0.0
    subA_depths = [r["raw_depth"] for r in norm5k if r["subgenome"] == "H99" and r["raw_depth"] > 0]
    h99_base_depth = median(subA_depths)
    for (sub, ch), rows in sorted(chr_groups.items()):
        med_cn = median([r["cn"] for r in rows])
        med_raw = median([r["raw_depth"] for r in rows])
        stripped = ch.split("__", 1)[1]
        baf = (baf_a if sub == "H99" else baf_d).get(stripped, {})
        chr_summary.append({
            "subgenome": sub, "chrom": ch, "n_windows_5k": len(rows),
            "median_raw_depth": round(med_raw, 2),
            "median_gc_norm_cn": round(med_cn, 3),
            "het_pct": baf.get("het_pct", 0.0),
            "het_count": baf.get("het_count", 0),
            "hom_count": baf.get("hom_count", 0),
            "median_het_af": baf.get("median_het_af", None),
        })

    # 2. 1 kb resolution on H99 Chr 1 (NC_026745.1) and JEC21 Chr 1 (NC_006670.1)
    chr1_set = {"H99__NC_026745.1", "JEC21__NC_006670.1"}
    bed1k = out_dir / f"{sample}_chr1_1k.bed"
    win1k = make_windows(seqs, 1000, bed1k, chrom_filter=chr1_set)
    d1k = run_mosdepth_bed(comp_bam, bed1k, out_dir / f"{sample}_chr1_1k")
    # Express 1 kb CN relative to genome-wide autosomal median per subgenome
    subD_depths = [r["raw_depth"] for r in norm5k if r["subgenome"] == "JEC21" and r["raw_depth"] > 0]
    jec21_base_depth = median(subD_depths)
    chr1_rows = []
    arm_stats = defaultdict(list)
    for (ch, s, e, g), d in zip(win1k, d1k):
        sub = "H99" if ch.startswith("H99__") else "JEC21"
        base = h99_base_depth if sub == "H99" else jec21_base_depth
        cn = d / base if base > 0 else 0.0
        chr1_rows.append({"subgenome": sub, "chrom": ch, "start": s, "end": e, "gc_pct": round(g, 2), "raw_depth": round(d, 2), "cn": round(cn, 3)})
        # Split into 4 quartiles (arms/center)
        q = min(3, int(4 * s / len(seqs[ch])))
        arm_stats[(sub, f"Q{q+1}")].append(cn)

    with open(out_dir / f"{sample}_chr1_1kb.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["subgenome","chrom","start","end","gc_pct","raw_depth","cn"], delimiter="\t")
        w.writeheader()
        w.writerows(chr1_rows)

    chr1_quarters = {f"{k[0]}_{k[1]}": round(median(v), 3) for k, v in sorted(arm_stats.items())}

    # Exact CN at H99 ERG11 (CNAG_00040: NC_026745.1:123979-126449) and AFR1 (CNAG_00730: NC_026745.1:1900719-1907783)
    def locus_cn(chrom, start, end, base):
        out = subprocess.check_output(
            ["pixi", "run", "-e", "samtools", "samtools", "depth", "-a", "-Q", "20", "-r", f"{chrom}:{start}-{end}", str(comp_bam)],
            text=True,
        )
        ds = [int(line.split("\t")[2]) for line in out.strip().splitlines() if line]
        md = sum(ds) / len(ds) if ds else 0.0
        return {"mean_depth": round(md, 2), "cn": round(md / base, 3) if base > 0 else 0.0}

    key_cn = {
        "H99_ERG11": locus_cn("H99__NC_026745.1", 123979, 126449, h99_base_depth),
        "H99_AFR1": locus_cn("H99__NC_026745.1", 1900719, 1907783, h99_base_depth),
    }

    # 3. 3-Layer 5-FC / MMR Deletion & TE Screen (Subgenome A)
    panel, exons = load_panel_and_exons()
    sv_5fc = screen_5fc_deletion_te(sample, subA_bam, polished_fa, h99_base_depth, panel, exons, out_dir)
    with open(out_dir / f"{sample}_5fc_mmr_sv_screen.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(sv_5fc[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(sv_5fc)

    summary = {
        "sample": sample,
        "h99_baseline_depth": round(h99_base_depth, 2),
        "jec21_baseline_depth": round(jec21_base_depth, 2),
        "chr_summary": chr_summary,
        "chr1_quartiles_cn": chr1_quarters,
        "key_locus_cn": key_cn,
        "sv_5fc_mmr_screen": sv_5fc,
    }
    with open(out_dir / f"{sample}_cnv_summary.json", "w") as f:
        json.dump(summary, f, indent=2)

    print(f"Baseline depths: H99={h99_base_depth:.2f}x, JEC21={jec21_base_depth:.2f}x")
    print("Chr 1 quartiles CN:", chr1_quarters)
    print("Key locus CN:", key_cn)
    print("\nElevated / Reduced Chromosomes (CN > 1.25 or CN < 0.75):")
    for r in chr_summary:
        if r["median_gc_norm_cn"] > 1.25 or r["median_gc_norm_cn"] < 0.75:
            print(f"  {r['subgenome']} {r['chrom']}: CN={r['median_gc_norm_cn']}, depth={r['median_raw_depth']}x, het={r['het_pct']}% ({r['het_count']} het / {r['hom_count']} hom)")
    print("\n5-FC/MMR SV Screen flags (non-INTACT):")
    flagged = [s for s in sv_5fc if s["status"] != "INTACT"]
    print(f"  {len(flagged)}/{len(sv_5fc)} flagged:", [(s["symbol"], s["status"], s["norm_cn"], s["max_softclip_cluster_ge15bp"], s["asm_cov_pct"]) for s in flagged])

if __name__ == "__main__":
    main()
