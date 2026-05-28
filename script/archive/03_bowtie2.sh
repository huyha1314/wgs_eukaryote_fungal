source config.sh

mkdir result/bowtie2
pixi run -e bowtie2 \
bowtie2 --threads 64 -x "${BOWTIE2_DB}" -1 "result/bbduk/$o.1.fq.gz" -2 "result/bbduk/$o.2.fq.gz" \
        --un-conc "result/bowtie2/$o.nohuman.fq.gz" \
        -S "result/bowtie2/$o.nohuman.sam" &> bowtie2.log 

pixi run -e bowtie2 \
bowtie2 --threads 64 -x "/mnt/10T2/huyha/sc" \
 -1 "/mnt/10T2/huyha/precisiongene/16S/data/FT100103766_L01_33_1.fq.gz" \
 -2 "/mnt/10T2/huyha/precisiongene/16S/data/FT100103766_L01_33_2.fq.gz" \
        -S "sc.test.sam" &> bowtie2.log 