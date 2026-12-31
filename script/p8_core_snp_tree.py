#!/usr/bin/env python3
"""MycoSNP-style repeat-masked core-SNP phylogenomics helper script.

Subcommands:
  mask-h99      Build H99_mask.bed (MT, 15 kb subtelomeres, MATa, rRNA±20kb,
                self-repeats >=500 bp, low-MAPQ 5 kb windows >15%)
  mask-jec21    Build JEC21_mask.bed (15 kb subtelomeres, mapped MATa/rRNA,
                self-repeats >=500 bp, low-MAPQ 5 kb windows >15%)
  extract-core  Align all taxa to reference with minimap2 -a -x asm20 --cs
                --secondary=no, enforce 1:1 unique coverage & mask BED, emit
                bi-allelic core SNPs FASTA, -fconst counts, pairwise SNP matrix,
                and per-taxon coverage stats.
  summarize     Parse IQ-TREE2 outputs & pairwise matrices into
                result/phylogenomics/phylogenomics_summary.json.
"""

import argparse
import json
import os
import re
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

BASE_MAP = np.full(256, 4, dtype=np.uint8)
BASE_MAP[ord("A")] = BASE_MAP[ord("a")] = 0
BASE_MAP[ord("C")] = BASE_MAP[ord("c")] = 1
BASE_MAP[ord("G")] = BASE_MAP[ord("g")] = 2
BASE_MAP[ord("T")] = BASE_MAP[ord("t")] = 3
IDX_TO_BASE = np.array([ord("A"), ord("C"), ord("G"), ord("T"), ord("N")], dtype=np.uint8)

CS_TOKEN_RE = re.compile(r"(:[0-9]+|=[ACGTNacgtn]+|\*[acgtnACGTN][acgtnACGTN]|\+[acgtnACGTN]+|-[acgtnACGTN]+|~[acgtnACGTN]{2}[0-9]+[acgtnACGTN]{2})")


def read_fasta(path):
    seqs = {}
    name = None
    chunks = []
    with open(path, "r") as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks).upper()
                name = line[1:].strip().split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks).upper()
    return seqs


def merge_intervals(intervals):
    by_chr = defaultdict(list)
    for chrom, start, end in intervals:
        if end > start:
            by_chr[chrom].append((max(0, int(start)), int(end)))
    merged = []
    for chrom in sorted(by_chr):
        segs = sorted(by_chr[chrom])
        cur_s, cur_e = segs[0]
        for s, e in segs[1:]:
            if s <= cur_e:
                if e > cur_e:
                    cur_e = e
            else:
                merged.append((chrom, cur_s, cur_e))
                cur_s, cur_e = s, e
        merged.append((chrom, cur_s, cur_e))
    return merged


def write_bed(intervals, out_path, lengths=None):
    if lengths is not None:
        clipped = []
        for c, s, e in intervals:
            if c in lengths:
                s2 = max(0, min(int(s), lengths[c]))
                e2 = max(0, min(int(e), lengths[c]))
                if e2 > s2:
                    clipped.append((c, s2, e2))
        intervals = clipped
    merged = merge_intervals(intervals)
    with open(out_path, "w") as fh:
        for c, s, e in merged:
            fh.write(f"{c}\t{s}\t{e}\n")
    return merged


def find_self_repeats(ref_fasta, threads=28, min_len=500):
    cmd = [
        "pixi", "run", "-e", "pathogen", "minimap2",
        "-x", "asm20", "-X", "-t", str(threads),
        ref_fasta, ref_fasta,
    ]
    proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
    intervals = []
    for line in proc.stdout.splitlines():
        if not line:
            continue
        p = line.split("\t")
        if len(p) < 11:
            continue
        qname, _, qs, qe, _, tname, _, ts, te = p[0], p[1], int(p[2]), int(p[3]), p[4], p[5], p[6], int(p[7]), int(p[8])
        aln_len = int(p[10])
        if aln_len < min_len:
            continue
        if qname == tname and abs(qs - ts) < 100 and abs(qe - te) < 100:
            continue
        intervals.append((qname, qs, qe))
        intervals.append((tname, ts, te))
    return intervals


def find_low_mapq_windows(bam_path, chrom_lengths, win=5000, max_frac=0.15, mapq_thr=20):
    cmd = [
        "pixi", "run", "-e", "samtools", "samtools", "view",
        "-F", "0x904", "-@", "4", bam_path,
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, text=True)
    tot = defaultdict(lambda: defaultdict(int))
    low = defaultdict(lambda: defaultdict(int))
    assert proc.stdout is not None
    for line in proc.stdout:
        p = line.split("\t", 6)
        chrom = p[2]
        if chrom not in chrom_lengths:
            continue
        pos = int(p[3]) - 1
        mq = int(p[4])
        w = pos // win
        tot[chrom][w] += 1
        if mq < mapq_thr:
            low[chrom][w] += 1
    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"samtools view failed on {bam_path}")
    intervals = []
    for chrom, wmap in tot.items():
        clen = chrom_lengths[chrom]
        for w, n_tot in wmap.items():
            if n_tot >= 10:
                frac = low[chrom][w] / n_tot
                if frac > max_frac:
                    s = w * win
                    e = min(clen, s + win)
                    intervals.append((chrom, s, e))
    return intervals


def map_h99_locus_to_ref(h99_fasta, h99_chrom, start, end, target_fasta, pad=0, threads=8):
    seqs = read_fasta(h99_fasta)
    sub_seq = seqs[h99_chrom][start:end]
    cmd = [
        "pixi", "run", "-e", "pathogen", "minimap2",
        "-x", "asm20", "-t", str(threads), target_fasta, "-",
    ]
    proc = subprocess.run(cmd, input=f">{h99_chrom}:{start}-{end}\n{sub_seq}\n", capture_output=True, text=True, check=True)
    hits = []
    for line in proc.stdout.splitlines():
        p = line.split("\t")
        if len(p) >= 11 and int(p[10]) >= 500:
            hits.append((p[5], max(0, int(p[7]) - pad), int(p[8]) + pad))
    return hits


def cmd_mask_h99(args):
    seqs = read_fasta(args.ref)
    lengths = {k: len(v) for k, v in seqs.items()}
    intervals = []
    stats = {}

    # 1. MT
    mt = []
    if "NC_018792.1" in lengths:
        mt.append(("NC_018792.1", 0, lengths["NC_018792.1"]))
    intervals.extend(mt)
    stats["mt_bp"] = sum(e - s for _, s, e in merge_intervals(mt))

    # 2. Subtelomeres (15 kb both ends of nuclear chromosomes)
    subtel = []
    for c, L in lengths.items():
        if c == "NC_018792.1":
            continue
        subtel.append((c, 0, min(L, 15000)))
        subtel.append((c, max(0, L - 15000), L))
    intervals.extend(subtel)
    stats["subtel_bp"] = sum(e - s for _, s, e in merge_intervals(subtel))

    # 3. MATalpha locus on Chr 5
    mat = [("NC_026749.1", 150000, 290000)]
    intervals.extend(mat)
    stats["mat_bp"] = 140000

    # 4. rDNA locus from GFF3 rRNA ± 20 kb
    rdna = []
    with open(args.gff, "r") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 5 and p[2] == "rRNA":
                rdna.append((p[0], max(0, int(p[3]) - 1 - 20000), min(lengths.get(p[0], 0), int(p[4]) + 20000)))
    intervals.extend(rdna)
    stats["rdna_bp"] = sum(e - s for _, s, e in merge_intervals(rdna))

    # 5. Self-aligning repeats >= 500 bp
    reps = find_self_repeats(args.ref, threads=args.threads, min_len=500)
    intervals.extend(reps)
    stats["self_repeat_bp"] = sum(e - s for _, s, e in merge_intervals(reps))

    # 6. Low-MAPQ 5 kb windows >15%
    lowmq = find_low_mapq_windows(args.bam, lengths, win=5000, max_frac=0.15, mapq_thr=20)
    intervals.extend(lowmq)
    stats["low_mapq_bp"] = sum(e - s for _, s, e in merge_intervals(lowmq))

    merged = write_bed(intervals, args.out, lengths=lengths)
    total_bp = sum(lengths.values())
    nuclear_bp = total_bp - stats["mt_bp"]
    masked_bp = sum(e - s for _, s, e in merged)
    stats["total_bp"] = total_bp
    stats["nuclear_bp"] = nuclear_bp
    stats["masked_bp"] = masked_bp
    stats["masked_pct_total"] = round(100.0 * masked_bp / total_bp, 3)
    stats["masked_intervals"] = len(merged)
    with open(args.out + ".stats.json", "w") as fh:
        json.dump(stats, fh, indent=2)
    print(f"[mask-h99] Masked {masked_bp:,}/{total_bp:,} bp ({stats['masked_pct_total']}%) in {len(merged)} intervals -> {args.out}")
    print(f"  breakdown: MT={stats['mt_bp']:,}, subtel={stats['subtel_bp']:,}, MAT={stats['mat_bp']:,}, rDNA={stats['rdna_bp']:,}, self_rep={stats['self_repeat_bp']:,}, low_MAPQ={stats['low_mapq_bp']:,}")


def cmd_mask_jec21(args):
    seqs = read_fasta(args.ref)
    lengths = {k: len(v) for k, v in seqs.items()}
    intervals = []
    stats = {}

    # 1. Subtelomeres (15 kb both ends)
    subtel = []
    for c, L in lengths.items():
        subtel.append((c, 0, min(L, 15000)))
        subtel.append((c, max(0, L - 15000), L))
    intervals.extend(subtel)
    stats["subtel_bp"] = sum(e - s for _, s, e in merge_intervals(subtel))

    # 2. Mapped H99 MATalpha locus
    mat = map_h99_locus_to_ref(args.h99, "NC_026749.1", 150000, 290000, args.ref, pad=0, threads=min(8, args.threads))
    intervals.extend(mat)
    stats["mat_bp"] = sum(e - s for _, s, e in merge_intervals(mat))

    # 3. Mapped H99 rDNA locus ± 20 kb
    rdna = map_h99_locus_to_ref(args.h99, "NC_026746.1", 273146, 279607, args.ref, pad=20000, threads=min(8, args.threads))
    intervals.extend(rdna)
    stats["rdna_bp"] = sum(e - s for _, s, e in merge_intervals(rdna))

    # 4. Self-aligning repeats >= 500 bp
    reps = find_self_repeats(args.ref, threads=args.threads, min_len=500)
    intervals.extend(reps)
    stats["self_repeat_bp"] = sum(e - s for _, s, e in merge_intervals(reps))

    # 5. Low-MAPQ 5 kb windows >15%
    lowmq = find_low_mapq_windows(args.bam, lengths, win=5000, max_frac=0.15, mapq_thr=20)
    intervals.extend(lowmq)
    stats["low_mapq_bp"] = sum(e - s for _, s, e in merge_intervals(lowmq))

    merged = write_bed(intervals, args.out, lengths=lengths)
    total_bp = sum(lengths.values())
    masked_bp = sum(e - s for _, s, e in merged)
    stats["total_bp"] = total_bp
    stats["masked_bp"] = masked_bp
    stats["masked_pct_total"] = round(100.0 * masked_bp / total_bp, 3)
    stats["masked_intervals"] = len(merged)
    with open(args.out + ".stats.json", "w") as fh:
        json.dump(stats, fh, indent=2)
    print(f"[mask-jec21] Masked {masked_bp:,}/{total_bp:,} bp ({stats['masked_pct_total']}%) in {len(merged)} intervals -> {args.out}")
    print(f"  breakdown: subtel={stats['subtel_bp']:,}, MAT={stats['mat_bp']:,}, rDNA={stats['rdna_bp']:,}, self_rep={stats['self_repeat_bp']:,}, low_MAPQ={stats['low_mapq_bp']:,}")


def load_mask(bed_path, chrom_lengths):
    mask = {c: np.zeros(L, dtype=bool) for c, L in chrom_lengths.items()}
    with open(bed_path, "r") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            c, s, e = p[0], int(p[1]), int(p[2])
            if c in mask:
                mask[c][max(0, s):min(chrom_lengths[c], e)] = True
    return mask


def align_query_to_ref(ref_fasta, ref_seqs, ref_offsets, total_unmasked, unmasked_pos_map, query_fasta, threads=28, min_mapq=20):
    """Align query assembly to ref via minimap2 -a -x asm20 --cs --secondary=no.
    Returns uint8 array of length total_unmasked with values 0(A),1(C),2(G),3(T),4(missing/ambig/multi/indel).
    """
    chrom_lengths = {c: len(s) for c, s in ref_seqs.items()}
    # Store full-ref arrays temporarily for clean CS parsing
    base_arr = {c: np.full(L, 4, dtype=np.uint8) for c, L in chrom_lengths.items()}
    cov_arr = {c: np.zeros(L, dtype=np.uint8) for c, L in chrom_lengths.items()}
    ref_bytes = {c: np.frombuffer(s.encode("ascii"), dtype=np.uint8) for c, s in ref_seqs.items()}

    cmd = [
        "pixi", "run", "-e", "pathogen", "minimap2",
        "-a", "-x", "asm20", "--cs", "--secondary=no",
        "-t", str(threads), ref_fasta, query_fasta,
    ]
    proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True)
    n_aln = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        if line.startswith("@"):
            continue
        p = line.rstrip("\n").split("\t")
        if len(p) < 12:
            continue
        flag = int(p[1])
        if flag & 0x104:  # skip unmapped (0x4) & secondary (0x100); keep supplementary (0x800) split blocks!
            continue
        rname = p[2]
        if rname not in base_arr:
            continue
        mq = int(p[4])
        if mq < min_mapq:
            continue
        cs_tag = None
        for tag in p[11:]:
            if tag.startswith("cs:Z:"):
                cs_tag = tag[5:]
                break
        if cs_tag is None:
            continue
        n_aln += 1
        rpos = int(p[3]) - 1
        rb = ref_bytes[rname]
        ba = base_arr[rname]
        ca = cov_arr[rname]

        for tok in CS_TOKEN_RE.findall(cs_tag):
            op = tok[0]
            if op == ":":
                n = int(tok[1:])
                end = rpos + n
                # copy ref base mapped to 0..4
                ba[rpos:end] = BASE_MAP[rb[rpos:end]]
                ca[rpos:end] = np.minimum(ca[rpos:end] + 1, 2)
                rpos = end
            elif op == "=":
                seq = tok[1:]
                n = len(seq)
                end = rpos + n
                ba[rpos:end] = BASE_MAP[np.frombuffer(seq.encode("ascii"), dtype=np.uint8)]
                ca[rpos:end] = np.minimum(ca[rpos:end] + 1, 2)
                rpos = end
            elif op == "*":
                # *<ref><query>
                qb = BASE_MAP[ord(tok[2])]
                ba[rpos] = qb
                ca[rpos] = min(ca[rpos] + 1, 2)
                rpos += 1
            elif op == "-":
                n = len(tok) - 1
                end = rpos + n
                ba[rpos:end] = 4
                ca[rpos:end] = np.minimum(ca[rpos:end] + 1, 2)
                rpos = end
            elif op == "+":
                # insertion in query relative to ref: does not consume ref
                pass
            elif op == "~":
                # splice: shouldn't happen in asm20, handle safely
                m = re.match(r"~[acgtnACGTN]{2}([0-9]+)[acgtnACGTN]{2}", tok)
                if m:
                    n = int(m.group(1))
                    end = rpos + n
                    ba[rpos:end] = 4
                    ca[rpos:end] = np.minimum(ca[rpos:end] + 1, 2)
                    rpos = end

    proc.wait()
    if proc.returncode != 0:
        raise RuntimeError(f"minimap2 failed on {query_fasta}")

    out = np.full(total_unmasked, 4, dtype=np.uint8)
    for c, keep_idx in unmasked_pos_map.items():
        if len(keep_idx) == 0:
            continue
        s_off, e_off = ref_offsets[c]
        b = base_arr[c][keep_idx]
        cv = cov_arr[c][keep_idx]
        # enforce strictly 1:1 unique coverage
        b[cv != 1] = 4
        out[s_off:e_off] = b
    return out, n_aln


def cmd_extract_core(args):
    os.makedirs(args.outdir, exist_ok=True)
    ref_seqs = read_fasta(args.ref)
    chroms = list(ref_seqs.keys())
    chrom_lengths = {c: len(ref_seqs[c]) for c in chroms}
    mask = load_mask(args.mask, chrom_lengths)

    unmasked_pos_map = {}
    ref_offsets = {}
    ref_unmasked_list = []
    cur = 0
    for c in chroms:
        keep_idx = np.flatnonzero(~mask[c])
        unmasked_pos_map[c] = keep_idx
        ref_offsets[c] = (cur, cur + len(keep_idx))
        cur += len(keep_idx)
        rb = np.frombuffer(ref_seqs[c].encode("ascii"), dtype=np.uint8)
        ref_unmasked_list.append(BASE_MAP[rb[keep_idx]])
    total_unmasked = cur
    total_ref_bp = sum(chrom_lengths.values())
    masked_bp = total_ref_bp - total_unmasked

    taxa = []
    with open(args.samples_tsv, "r") as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            name, path = line.split("\t")
            taxa.append((name, path))

    n_taxa = len(taxa)
    mat = np.full((n_taxa, total_unmasked), 4, dtype=np.uint8)
    per_taxon = {}

    print(f"[extract-core] Ref={args.ref_name}, total_bp={total_ref_bp:,}, masked={masked_bp:,} ({100*masked_bp/total_ref_bp:.2f}%), unmasked={total_unmasked:,}, taxa={n_taxa}")
    ref_unmasked_arr = np.concatenate(ref_unmasked_list)

    for i, (name, path) in enumerate(taxa):
        if name == args.ref_name:
            mat[i] = ref_unmasked_arr
            cov_bp = int(np.sum(mat[i] < 4))
            per_taxon[name] = {
                "assembly": path,
                "covered_unmasked_bp": cov_bp,
                "covered_unmasked_pct": round(100.0 * cov_bp / total_unmasked, 3),
                "alignments": 0,
            }
            print(f"  [{i+1}/{n_taxa}] {name} (REF): {cov_bp:,}/{total_unmasked:,} ({per_taxon[name]['covered_unmasked_pct']}%)")
        else:
            arr, n_aln = align_query_to_ref(
                args.ref, ref_seqs, ref_offsets, total_unmasked, unmasked_pos_map,
                path, threads=args.threads, min_mapq=args.min_mapq,
            )
            mat[i] = arr
            cov_bp = int(np.sum(arr < 4))
            per_taxon[name] = {
                "assembly": path,
                "covered_unmasked_bp": cov_bp,
                "covered_unmasked_pct": round(100.0 * cov_bp / total_unmasked, 3),
                "alignments": n_aln,
            }
            print(f"  [{i+1}/{n_taxa}] {name}: {cov_bp:,}/{total_unmasked:,} ({per_taxon[name]['covered_unmasked_pct']}%) [{n_aln} aln]")

    # Strict core mask: 100% covered in ALL taxa (or >= min_frac)
    valid_counts = np.sum(mat < 4, axis=0)
    min_taxa_req = n_taxa if args.min_core_frac >= 0.9999 else int(np.ceil(args.min_core_frac * n_taxa))
    core_mask = valid_counts >= min_taxa_req
    core_bp = int(np.sum(core_mask))
    core_pct_unmasked = round(100.0 * core_bp / total_unmasked, 3)

    # Fallback check if strict 100% yields < 50000 bp (only if requested via --fallback-95)
    used_core_frac = "100%" if min_taxa_req == n_taxa else f">={args.min_core_frac*100:.0f}% ({min_taxa_req}/{n_taxa})"

    core_mat = mat[:, core_mask]  # (n_taxa, core_bp)
    # Build bitmask of observed alleles {A=1, C=2, G=4, T=8} at each core site
    has_a = np.any(core_mat == 0, axis=0)
    has_c = np.any(core_mat == 1, axis=0)
    has_g = np.any(core_mat == 2, axis=0)
    has_t = np.any(core_mat == 3, axis=0)
    n_alleles = has_a.astype(np.uint8) + has_c.astype(np.uint8) + has_g.astype(np.uint8) + has_t.astype(np.uint8)

    inv_a = int(np.sum((n_alleles == 1) & has_a))
    inv_c = int(np.sum((n_alleles == 1) & has_c))
    inv_g = int(np.sum((n_alleles == 1) & has_g))
    inv_t = int(np.sum((n_alleles == 1) & has_t))
    inv_total = inv_a + inv_c + inv_g + inv_t

    biallelic_mask = (n_alleles == 2)
    multiallelic_n = int(np.sum(n_alleles >= 3))
    snp_mat = core_mat[:, biallelic_mask]  # (n_taxa, n_snps)
    n_snps = int(snp_mat.shape[1])

    # Write core_snps.fasta
    fasta_out = os.path.join(args.outdir, "core_snps.fasta")
    with open(fasta_out, "w") as fh:
        for i, (name, _) in enumerate(taxa):
            seq_str = IDX_TO_BASE[snp_mat[i]].tobytes().decode("ascii")
            fh.write(f">{name}\n{seq_str}\n")

    # Write fconst.txt
    fconst_out = os.path.join(args.outdir, "fconst.txt")
    fconst_str = f"{inv_a},{inv_c},{inv_g},{inv_t}"
    with open(fconst_out, "w") as fh:
        fh.write(fconst_str + "\n")

    # Compute pairwise SNP distances (only comparing positions where both < 4)
    names = [t[0] for t in taxa]
    dist = np.zeros((n_taxa, n_taxa), dtype=np.int64)
    for i in range(n_taxa):
        for j in range(i + 1, n_taxa):
            both = (snp_mat[i] < 4) & (snp_mat[j] < 4)
            d = int(np.sum(snp_mat[i, both] != snp_mat[j, both]))
            dist[i, j] = dist[j, i] = d

    dist_out = os.path.join(args.outdir, f"{args.prefix}_snp_distances.tsv")
    with open(dist_out, "w") as fh:
        fh.write("taxon\t" + "\t".join(names) + "\n")
        for i, n in enumerate(names):
            fh.write(n + "\t" + "\t".join(str(dist[i, j]) for j in range(n_taxa)) + "\n")

    stats = {
        "prefix": args.prefix,
        "reference": args.ref_name,
        "reference_fasta": args.ref,
        "mask_bed": args.mask,
        "total_ref_bp": total_ref_bp,
        "masked_bp": masked_bp,
        "masked_pct": round(100.0 * masked_bp / total_ref_bp, 3),
        "unmasked_ref_bp": total_unmasked,
        "core_threshold": used_core_frac,
        "n_taxa": n_taxa,
        "core_covered_bp": core_bp,
        "core_covered_pct_unmasked": core_pct_unmasked,
        "core_covered_pct_total_ref": round(100.0 * core_bp / total_ref_bp, 3),
        "invariant_sites": {"A": inv_a, "C": inv_c, "G": inv_g, "T": inv_t, "total": inv_total},
        "biallelic_core_snps": n_snps,
        "multiallelic_excluded_snps": multiallelic_n,
        "fconst": fconst_str,
        "core_snps_fasta": fasta_out,
        "distance_matrix_tsv": dist_out,
        "per_taxon": per_taxon,
    }
    stats_out = os.path.join(args.outdir, f"{args.prefix}_core_stats.json")
    with open(stats_out, "w") as fh:
        json.dump(stats, fh, indent=2)

    print(f"[extract-core] DONE {args.prefix}: core={core_bp:,} bp ({core_pct_unmasked}% of unmasked), "
          f"biallelic_SNPs={n_snps:,}, multiallelic_excl={multiallelic_n:,}, invariant={inv_total:,} ({fconst_str})")


def parse_iqtree_model(iqtree_path):
    model = None
    ll = None
    if os.path.exists(iqtree_path):
        with open(iqtree_path, "r") as fh:
            for line in fh:
                if line.startswith("Best-fit model according to BIC:"):
                    model = line.split(":", 1)[1].strip()
                elif line.startswith("Log-likelihood of the tree:"):
                    ll = line.split(":", 1)[1].strip()
    return model, ll


def load_dist_closest(tsv_path, query_taxon):
    if not os.path.exists(tsv_path):
        return []
    with open(tsv_path, "r") as fh:
        header = fh.readline().rstrip("\n").split("\t")[1:]
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[0] == query_taxon:
                pairs = []
                for h, v in zip(header, p[1:]):
                    if h != query_taxon:
                        pairs.append((h, int(v)))
                pairs.sort(key=lambda x: x[1])
                return pairs
    return []


def extract_node_support_near_taxon(treefile_path, taxon):
    """Find immediate parent clade support label (SH-aLRT/UFBoot) containing taxon."""
    if not os.path.exists(treefile_path):
        return None
    s = open(treefile_path).read().strip()
    # Simple Newick parser extracting all bipartitions and support labels
    def parse_node(text):
        children = []
        i = 0
        n = len(text)
        def rec(pos):
            if text[pos] == "(":
                pos += 1
                kids = []
                while True:
                    node, pos = rec(pos)
                    kids.append(node)
                    if text[pos] == ",":
                        pos += 1
                    elif text[pos] == ")":
                        pos += 1
                        break
                # read label until : , ) ;
                start = pos
                while pos < n and text[pos] not in ":),;":
                    pos += 1
                label = text[start:pos]
                if pos < n and text[pos] == ":":
                    pos += 1
                    while pos < n and text[pos] not in ",);":
                        pos += 1
                leaves = set()
                for k in kids:
                    leaves.update(k["leaves"])
                return {"kids": kids, "label": label, "leaves": leaves}, pos
            else:
                start = pos
                while pos < n and text[pos] not in ":),;":
                    pos += 1
                label = text[start:pos]
                if pos < n and text[pos] == ":":
                    pos += 1
                    while pos < n and text[pos] not in ",);":
                        pos += 1
                return {"kids": [], "label": label, "leaves": {label}}, pos
        root, _ = rec(0)
        return root

    root = parse_node(s)
    hits = []
    def walk(node, parent=None):
        if taxon in node["leaves"] and node["kids"] and len(node["leaves"]) <= 8:
            hits.append({
                "support": node["label"],
                "clade_size": len(node["leaves"]),
                "clade_members": sorted(node["leaves"]),
            })
        for k in node["kids"]:
            walk(k, node)
    walk(root)
    hits.sort(key=lambda x: x["clade_size"])
    return hits[:3]


def cmd_summarize(args):
    base = Path(args.outdir)
    refs_meta = json.loads(Path(args.refs_json).read_text())
    trees = {}
    for key, subdir, prefix in [
        ("species_complex_tree", "species_complex_tree", "species_complex"),
        ("subA_neoformans_tree", "subA_neoformans_tree", "subA_neoformans"),
        ("subD_deneoformans_tree", "subD_deneoformans_tree", "subD_deneoformans"),
    ]:
        d = base / subdir
        stats_p = d / f"{prefix}_core_stats.json"
        if not stats_p.exists():
            continue
        st = json.loads(stats_p.read_text())
        iqtree_p = d / f"{prefix}.iqtree"
        treefile_p = d / f"{prefix}.treefile"
        model, ll = parse_iqtree_model(str(iqtree_p))
        dist_p = d / f"{prefix}_snp_distances.tsv"
        entry = {
            **st,
            "best_fit_model": model,
            "log_likelihood": ll,
            "treefile": str(treefile_p),
            "iqtree_report": str(iqtree_p),
            "newick": treefile_p.read_text().strip() if treefile_p.exists() else None,
        }
        sample_id = os.environ.get("SAMPLE") or (
            next((p.name.replace("_subA.fasta", "") for p in Path("result/subgenomes").glob("*_subA.fasta")), "SAMPLE")
        )
        sub_a_name = f"{sample_id}_SubgenomeA"
        sub_d_name = f"{sample_id}_SubgenomeD"
        if key in ("species_complex_tree", "subA_neoformans_tree"):
            closest_a = load_dist_closest(str(dist_p), sub_a_name)
            entry["SubgenomeA_closest_refs"] = [{"taxon": t, "core_snps": c} for t, c in closest_a[:8]]
            entry["SubgenomeA_node_support"] = extract_node_support_near_taxon(str(treefile_p), sub_a_name)
        if key in ("species_complex_tree", "subD_deneoformans_tree"):
            closest_d = load_dist_closest(str(dist_p), sub_d_name)
            entry["SubgenomeD_closest_refs"] = [{"taxon": t, "core_snps": c} for t, c in closest_d[:8]]
            entry["SubgenomeD_node_support"] = extract_node_support_near_taxon(str(treefile_p), sub_d_name)
        trees[key] = entry

    sample_id = os.environ.get("SAMPLE") or (
        next((p.name.replace("_subA.fasta", "") for p in Path("result/subgenomes").glob("*_subA.fasta")), "SAMPLE")
    )
    summary = {
        "sample_id": sample_id,
        "method": "MycoSNP-style repeat-masked core-SNP maximum-likelihood phylogenomics (minimap2 -x asm20 --cs + IQ-TREE2 -fconst)",
        "reference_panel_count": len(refs_meta),
        "reference_panel": refs_meta,
        "trees": trees,
    }
    out_p = base / "phylogenomics_summary.json"
    out_p.write_text(json.dumps(summary, indent=2) + "\n")
    print(f"[summarize] Wrote {out_p}")


def main():
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)

    m1 = sub.add_parser("mask-h99")
    m1.add_argument("--ref", required=True)
    m1.add_argument("--gff", required=True)
    m1.add_argument("--bam", required=True)
    m1.add_argument("--out", required=True)
    m1.add_argument("--threads", type=int, default=28)
    m1.set_defaults(func=cmd_mask_h99)

    m2 = sub.add_parser("mask-jec21")
    m2.add_argument("--ref", required=True)
    m2.add_argument("--h99", required=True)
    m2.add_argument("--bam", required=True)
    m2.add_argument("--out", required=True)
    m2.add_argument("--threads", type=int, default=28)
    m2.set_defaults(func=cmd_mask_jec21)

    ec = sub.add_parser("extract-core")
    ec.add_argument("--ref", required=True)
    ec.add_argument("--ref-name", required=True)
    ec.add_argument("--mask", required=True)
    ec.add_argument("--samples-tsv", required=True)
    ec.add_argument("--outdir", required=True)
    ec.add_argument("--prefix", required=True)
    ec.add_argument("--threads", type=int, default=28)
    ec.add_argument("--min-mapq", type=int, default=20)
    ec.add_argument("--min-core-frac", type=float, default=1.0)
    ec.set_defaults(func=cmd_extract_core)

    sm = sub.add_parser("summarize")
    sm.add_argument("--outdir", required=True)
    sm.add_argument("--refs-json", required=True)
    sm.set_defaults(func=cmd_summarize)

    args = p.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()
