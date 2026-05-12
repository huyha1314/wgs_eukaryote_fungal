#!/bin/bash
mkdir -p result quast

OUTDIR="result/quast_spades2"
mkdir -p "$OUTDIR"

# Define variables (set defaults if not already exported)
THREADS=${THREADS:-1}
LINEAGE=${LINEAGE:-bacteria_odb10}

for id in 62 ; do
    #IN="result/megahit/trim.${id}_assembly/final.contigs.fa"
    IN="result/spades_2/trim.${id}_contig/scaffolds.fasta"

    if [[ ! -s "$IN" ]]; then
        echo "Skipping missing: $IN" >&2
        continue
    fi

    NAME="megahit_trim_${id}_scaffolds"
    echo "Running QUAST on $IN -> $OUTDIR/$NAME (lineage=$LINEAGE, threads=$THREADS)"

    micromamba run -n quast quast.py \
        -t "$THREADS" \
        -o "$OUTDIR/$NAME" \
        "$IN"
done
