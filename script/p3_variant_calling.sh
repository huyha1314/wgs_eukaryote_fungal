#!/bin/bash
# p3_variant_calling.sh — Competitive mapping (H99+JEC21), MarkDuplicates,
# subgenome-split BAMs (MAPQ>=20, headers stripped), Uniparental MT test,
# and ploidy-aware FreeBayes + SnpEff annotation on BOTH subgenomes.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" &> /dev/null && pwd)"
PROJECT_ROOT="$(cd "${SCRIPT_DIR}/.." &> /dev/null && pwd)"
cd "${PROJECT_ROOT}"

source "${PROJECT_ROOT}/config.sh"
THREADS_USE="${THREADS:-32}"

HYBRID_REF="${PATHOGEN_DB_DIR}/ref/H99_plus_JEC21_hybrid_check.fna"
H99_FNA="${REF_H99_DIR}/GCF_000149245.1.fna"
JEC21_FNA="${REF_JEC21_DIR}/GCF_000091045.1.fna"
SNPEFF_CFG="${SNPEFF_DATA_DIR}/snpEff.config"
SNPEFF_DATADIR="${PATHOGEN_DB_DIR}/snpeff_data"

# Build accurate H99 (A) vs IFM 5844 (D) competitive MT ref
MT_REF="${PATHOGEN_DB_DIR}/ref/H99_vs_D_MT.fna"
if [[ ! -s "${MT_REF}" ]]; then
    cat <(sed 's/^>/>H99_MT__/' "${REF_H99_DIR}/H99_MT_NC_018792.fna") \
        <(sed 's/^>/>D_MT__/' "${REF_JEC21_DIR}/JEC21_MT_AY560609.fna") > "${MT_REF}"
    pixi run -e bwa bwa index "${MT_REF}"
fi

mkdir -p "${LOG_DIR}" "${RESULT_DIR}/variant_calling" "${RESULT_DIR}/hybrid_check"

shopt -s nullglob
for r1 in "${RESULT_DIR}/clean_fungal"/*_1.fq.gz; do
    sample="$(basename "${r1}" _1.fq.gz)"
    r2="${r1/_1.fq.gz/_2.fq.gz}"
    sdir="${RESULT_DIR}/variant_calling/${sample}"
    mkdir -p "${sdir}"

    raw_bam="${sdir}/${sample}_competitive_sorted.bam"
    dedup_bam="${sdir}/${sample}_competitive_dedup.bam"
    dup_metrics="${sdir}/${sample}_markdup_metrics.txt"
    subA_bam="${sdir}/${sample}_subA_H99.bam"
    subD_bam="${sdir}/${sample}_subD_JEC21.bam"
    subA_vcf="${sdir}/${sample}_subA_H99_raw.vcf.gz"
    subD_vcf="${sdir}/${sample}_subD_JEC21_raw.vcf.gz"
    subA_ann="${sdir}/${sample}_subA_H99_annotated.vcf.gz"
    subD_ann="${sdir}/${sample}_subD_JEC21_annotated.vcf.gz"
    mt_bam="${RESULT_DIR}/hybrid_check/${sample}_mt_comp.bam"
    mt_json="${RESULT_DIR}/hybrid_check/${sample}_mt_inheritance.json"

    echo "========================================"
    echo "[START] Phase 3 Variant Calling: ${sample}"
    echo "========================================"

    # 1. Competitive alignment with Read Group + MarkDuplicates
    if [[ ! -s "${dedup_bam}" ]]; then
        echo "[RUN] bwa mem (with RG) -> competitive H99+JEC21"
        pixi run -e variant-calling bash -c "
            bwa mem -t ${THREADS_USE} -R '@RG\tID:${sample}\tSM:${sample}\tPL:DNBSEQ' \
                '${HYBRID_REF}' '${r1}' '${r2}' \
                | samtools sort -@ 8 -o '${raw_bam}' -
            samtools index -@ 8 '${raw_bam}'
            picard MarkDuplicates \
                I='${raw_bam}' O='${dedup_bam}' M='${dup_metrics}' \
                REMOVE_DUPLICATES=true CREATE_INDEX=true VALIDATION_STRINGENCY=SILENT
            rm -f '${raw_bam}' '${raw_bam}.bai'
        " 2>&1 | tee "${LOG_DIR}/${sample}_comp_markdup.log"
    else
        echo "[SKIP] Dedup competitive BAM exists: ${dedup_bam}"
    fi

    # 2. Split into subgenome-specific BAMs (MAPQ>=20, primary only, strip prefix)
    if [[ ! -s "${subA_bam}" ]]; then
        echo "[RUN] Splitting Subgenome A (H99, MAPQ>=20)"
        pixi run -e samtools bash -c "
            samtools view -h -F 2308 -q 20 '${dedup_bam}' \
                | awk 'BEGIN{OFS=\"\t\"} /^@SQ/{if(\$2 ~ /^SN:H99__/){sub(/^SN:H99__/,\"SN:\",\$2); print}; next} /^@/{print; next} \$3 ~ /^H99__/{sub(/^H99__/,\"\",\$3); if(\$7 ~ /^H99__/) sub(/^H99__/,\"\",\$7); else if(\$7 != \"=\" && \$7 != \"*\") \$7=\"*\"; print}' \
                | samtools sort -@ 8 -o '${subA_bam}' -
            samtools index -@ 8 '${subA_bam}'
        "
    fi
    if [[ ! -s "${subD_bam}" ]]; then
        echo "[RUN] Splitting Subgenome D (JEC21, MAPQ>=20)"
        pixi run -e samtools bash -c "
            samtools view -h -F 2308 -q 20 '${dedup_bam}' \
                | awk 'BEGIN{OFS=\"\t\"} /^@SQ/{if(\$2 ~ /^SN:JEC21__/){sub(/^SN:JEC21__/,\"SN:\",\$2); print}; next} /^@/{print; next} \$3 ~ /^JEC21__/{sub(/^JEC21__/,\"\",\$3); if(\$7 ~ /^JEC21__/) sub(/^JEC21__/,\"\",\$7); else if(\$7 != \"=\" && \$7 != \"*\") \$7=\"*\"; print}' \
                | samtools sort -@ 8 -o '${subD_bam}' -
            samtools index -@ 8 '${subD_bam}'
        "
    fi

    # 3. Uniparental MT Inheritance Test (H99_MT NC_018792.1 vs D_MT AY560609.1)
    if [[ ! -s "${mt_json}" ]]; then
        echo "[RUN] Uniparental MT inheritance test (H99 MT vs D IFM5844 MT)"
        pixi run -e variant-calling bash -c "
            bwa mem -t ${THREADS_USE} '${MT_REF}' '${r1}' '${r2}' \
                | samtools view -F 2308 -b - \
                | samtools sort -@ 4 -o '${mt_bam}' -
            samtools index '${mt_bam}'
        " 2>&1 | tail -n 5
        pixi run -e samtools samtools coverage "${mt_bam}" > "${RESULT_DIR}/hybrid_check/${sample}_mt_coverage.tsv"
        pixi run -e samtools samtools view -F 2308 -q 20 "${mt_bam}" | cut -f3 | sort | uniq -c > "${RESULT_DIR}/hybrid_check/${sample}_mt_q20.txt"
        python3 - "${sample}" "${RESULT_DIR}/hybrid_check/${sample}_mt_coverage.tsv" "${RESULT_DIR}/hybrid_check/${sample}_mt_q20.txt" "${mt_json}" <<'PY'
import csv, json, sys
sample, cov_tsv, q20_txt, out_json = sys.argv[1:5]
q20 = {}
with open(q20_txt) as f:
    for line in f:
        p = line.strip().split()
        if len(p) == 2:
            q20[p[1]] = int(p[0])
rows = {}
with open(cov_tsv) as f:
    for r in csv.DictReader(f, delimiter="\t"):
        name = r["#rname"]
        rows[name] = {
            "length": int(r["endpos"]),
            "mapped_reads": int(r["numreads"]),
            "mapq20_reads": q20.get(name, 0),
            "coverage_pct": float(r["coverage"]),
            "mean_depth": float(r["meandepth"]),
            "mean_mapq": float(r["meanmapq"]),
        }
with open(out_json, "w") as f:
    json.dump({"sample": sample, "mt_refs": rows}, f, indent=2)
print("=== UNIPARENTAL MT INHERITANCE ===")
print(json.dumps(rows, indent=2))
PY
    fi

    # 4. Ploidy-aware FreeBayes (-p 2) + bcftools filter/norm + SnpEff on Subgenome A (H99)
    if [[ ! -s "${subA_ann}" ]]; then
        echo "[RUN] FreeBayes + bcftools + SnpEff on Subgenome A (H99)"
        pixi run -e variant-calling bash -c "
            freebayes -f '${H99_FNA}' -p 2 --min-alternate-fraction 0.15 --min-coverage 8 '${subA_bam}' \
                | bcftools reheader -f '${H99_FNA}.fai' - \
                | bcftools view -i 'QUAL>20 && INFO/DP>=8' -Ou - \
                | bcftools norm -f '${H99_FNA}' -m -both -Oz -o '${subA_vcf}' -
            bcftools index -t '${subA_vcf}'
            snpEff -Xmx8g -c '${SNPEFF_CFG}' -dataDir '${SNPEFF_DATADIR}' \
                -noStats -noLog C_neoformans_H99 '${subA_vcf}' \
                | bgzip -c > '${subA_ann}'
            bcftools index -t '${subA_ann}'
        " 2>&1 | tee "${LOG_DIR}/${sample}_subA_vc.log"
    fi

    # 5. Ploidy-aware FreeBayes (-p 2) + bcftools filter/norm + SnpEff on Subgenome D (JEC21)
    if [[ ! -s "${subD_ann}" ]]; then
        echo "[RUN] FreeBayes + bcftools + SnpEff on Subgenome D (JEC21)"
        pixi run -e variant-calling bash -c "
            freebayes -f '${JEC21_FNA}' -p 2 --min-alternate-fraction 0.15 --min-coverage 8 '${subD_bam}' \
                | bcftools reheader -f '${JEC21_FNA}.fai' - \
                | bcftools view -i 'QUAL>20 && INFO/DP>=8' -Ou - \
                | bcftools norm -f '${JEC21_FNA}' -m -both -Oz -o '${subD_vcf}' -
            bcftools index -t '${subD_vcf}'
            snpEff -Xmx8g -c '${SNPEFF_CFG}' -dataDir '${SNPEFF_DATADIR}' \
                -noStats -noLog C_deneoformans_JEC21 '${subD_vcf}' \
                | bgzip -c > '${subD_ann}'
            bcftools index -t '${subD_ann}'
        " 2>&1 | tee "${LOG_DIR}/${sample}_subD_vc.log"
    fi

    # 6. Compact VCF summary (SNP/indel, hom AF>=0.85 vs het 0.15-0.85 per chrom)
    python3 - "${sample}" "${subA_ann}" "${subD_ann}" "${sdir}/${sample}_vcf_summary.json" <<'PY'
import gzip, json, sys
from collections import Counter

sample, vcf_a, vcf_d, out_json = sys.argv[1:5]

def summarize(path):
    total = snps = indels = hom = het = 0
    by_chr = {}
    with gzip.open(path, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            ch, ref, alt, info, fmt, smp = p[0], p[3], p[4], p[7], p[8], p[9]
            total += 1
            if len(ref) == 1 and len(alt) == 1:
                snps += 1
            else:
                indels += 1
            # Compute VAF from AO/DP in FORMAT
            fkeys = fmt.split(":")
            fvals = smp.split(":")
            fd = dict(zip(fkeys, fvals))
            try:
                ao = float(fd.get("AO", "0").split(",")[0])
                dp = float(fd.get("DP", "0"))
                af = ao / dp if dp > 0 else 0.0
            except ValueError:
                af = 0.0
            c = by_chr.setdefault(ch, {"total": 0, "hom": 0, "het": 0})
            c["total"] += 1
            if af >= 0.85:
                hom += 1
                c["hom"] += 1
            elif af >= 0.15:
                het += 1
                c["het"] += 1
    return {"total": total, "snps": snps, "indels": indels, "hom_af_ge_085": hom, "het_af_015_085": het, "by_chrom": by_chr}

res = {"sample": sample, "subA_H99": summarize(vcf_a), "subD_JEC21": summarize(vcf_d)}
with open(out_json, "w") as f:
    json.dump(res, f, indent=2)
print(f"=== VCF SUMMARY ({sample}) ===")
for k in ("subA_H99", "subD_JEC21"):
    s = res[k]
    print(f"  {k}: total={s['total']} | SNPs={s['snps']} | indels={s['indels']} | hom={s['hom_af_ge_085']} | het={s['het_af_015_085']}")
    top_het = sorted(s["by_chrom"].items(), key=lambda x: -x[1]["het"])[:3]
    print(f"    top het chroms: {top_het}")
PY

    echo "[DONE] Phase 3 Variant Calling complete for ${sample}"
done
