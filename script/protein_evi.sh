# Create a folder
mkdir -p protein_evidence && cd protein_evidence

# Download all fungal proteins (RefSeq release) Nov.2025
wget ftp://ftp.ncbi.nlm.nih.gov/refseq/release/fungi/fungi.*.protein.faa.gz

# Decompress and combine
zcat fungi.*.protein.faa.gz > all_fungi_proteins.fasta

grep -A 1 -Ei "Penicillium|Aspergillus|Talaromyces" all_fungi_proteins.fasta > proteins.fasta
micromamba run -n seqtk seqkit rmdup proteins.fasta > proteins_rmdup.fasta
micromamba run -n cd-hit cd-hit -i proteins_rmdup.fasta -o proteins_nr.fasta -c 0.9 -n 5 -T 0
