#!/bin/bash
#SBATCH --job-name=inter
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=14
#SBATCH --mem=128G
#SBATCH --output=inter%j.out
#SBATCH --error=inter%j.err
source config.sh

#sed 's/\*//g' /mnt/12T/lobster_project/script_new/transcriptome_annotate/lobster_pasa_updated.proteins.fasta > \
#/mnt/12T/lobster_project/script_new/transcriptome_annotate/lobster_pasa_updated.proteins.no_stop.fasta
pixi run -e annotate ${INTERPRO_DIR}/interproscan.sh \
            -i "${RESULT_DIR}/funannotate/trim.64/predict_out/predict_results/Penicillium_sp._trim.64.proteins.fa" \
            -d "${RESULT_DIR}/funannotate/trim.64/predict_out/annotate_misc" \
            -f XML \
            -cpu 14 \
            -pa