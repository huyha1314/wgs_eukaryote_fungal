#!/bin/bash
#SBATCH --job-name=inter
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=128G
#SBATCH --output=inter%j.out
#SBATCH --error=inter%j.err
#sed 's/\*//g' /mnt/12T/lobster_project/script_new/transcriptome_annotate/lobster_pasa_updated.proteins.fasta > \
#/mnt/12T/lobster_project/script_new/transcriptome_annotate/lobster_pasa_updated.proteins.no_stop.fasta
micromamba run -n anno_env /mnt/10T2/huyha/db/interpro/interproscan-5.75-106.0/interproscan.sh \
            -i "/mnt/10T2/huyha/precisiongene/wgs_pen/result/funannotate/trim.64/predict_out/predict_results/Penicillium_sp._trim.64.proteins.fa" \
            -d "/mnt/10T2/huyha/precisiongene/wgs_pen/result/funannotate/trim.64/predict_out/annotate_misc" \
            -f XML \
            -cpu 14 \
            -pa