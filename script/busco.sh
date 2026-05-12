#!/usr/bin/env bash
set -euo pipefail

LINEAGE=penicillium_odb12
THREADS=64
OUTDIR=result/busco_pilon
mkdir -p "$OUTDIR"

for id in 62 63 64; do
    IN="result/megahit_2/trim.${id}_assembly/final.contigs.fa" 
    #IN="result/spades_2/trim.${id}_contig/scaffolds.fasta"
    #IN="result/masurca/trim.${id}_masurca_work/CA/primary.genome.scf.fasta"
    #IN="result/bwa_pilon/trim.${id}/trim.${id}_pilon.fasta"
    if [[ ! -s "$IN" ]]; then
        echo "Skipping missing: $IN" >&2
        continue
    fi
    NAME="megahit_trim_${id}_scaffolds"
    echo "Running BUSCO on $IN -> $OUTDIR/$NAME (lineage=$LINEAGE, threads=$THREADS)"
    busco -i "$IN" -o "$NAME" -l "$LINEAGE" -m genome -c "$THREADS" --out_path "$OUTDIR" -f 
done
