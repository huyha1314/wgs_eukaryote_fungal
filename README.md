# Eukaryotic & Fungal Pathogen WGS Pipeline

A reproducible, Pixi-managed **Whole-Genome Sequencing (WGS) pipeline** for eukaryotic and fungal pathogens — supporting **both haploid and allodiploid hybrid isolates** (e.g., *Cryptococcus neoformans* × *C. deneoformans* VNIII).

## Architecture Overview

Inspired by modern fungal genomics frameworks (**TheiaEuk**, **MycoSNP**, **ChroQueTas**, **FungAMR**, **AFRbase**, **PHI-base v4.19**), the pipeline performs:

1. **QC & Decontamination:** `fastp` → `BBDuk` → `Bowtie2` (GRCh38 host depletion) → `Kraken2` (`k2_pluspf` species gate & kitome removal).
2. **Assembly & Subgenome Separation:** `SPAdes` → iterative `Pilon` polishing → `QUAST` → `minimap2` partitioning into parental subgenomes (`SubA` / `SubD`).
3. **Species ID & Hybrid Proof:** `FastANI`, competitive 28-chromosome read mapping, 7-locus `MLST`, `MATα`/`MATa` locus depth, and mitochondrial genome reconstruction.
4. **Chromosome CNV & Aneuploidy:** GC-corrected 5 kb / 1 kb window depth across parental chromosomes + reciprocal LOH detection (e.g., `ERG11`, `AFR1`).
5. **Dual-Subgenome Antifungal Resistance (AFR):** 4-layer fungal AMR screening — `FreeBayes` + `SnpEff` + **FungAMR / AFRbase** + **ChroQueTas v1.0.1** + **1 kb upstream promoter** scan + 3-layer **5-FC / MMR** deletion & soft-clip integrity screen.
6. **Annotation & Virulence:** `Funannotate` (`Pfam`, `MEROPS`, `CAZyme`) + `KofamScan` (KEGG KO) + curated 29-gene virulence panel + proteome-wide **PHI-base v4.19** (`DIAMOND blastp`).
7. **Core-SNP Phylogenomics:** Repeat-masked core-SNP maximum-likelihood trees (`IQ-TREE2`, SH-aLRT/UFBoot) across the species complex and each subgenome.
8. **Reporting:** Single source-of-truth `results_master.json`, 5 publication-grade figures (300 DPI PNG + vector PDF), a 9-tab styled Excel workbook, and a standalone **Quarto HTML clinical report** with Precision Gene branding.

---

## Quick Start on a New Computer (with Pixi)

### 1. Install Pixi
```bash
curl -fsSL https://pixi.sh/install.sh | bash
```

### 2. Clone the Repository
```bash
git clone https://github.com/huyha1314/wgs_eukaryote_fungal.git
cd wgs_eukaryote_fungal
```

### 3. Install Environments
Install all Pixi environments upfront (or let `pixi run` install them on demand):
```bash
pixi install --all
```

### 4. Configure `config.sh`
Review and edit `config.sh` (or override via environment variables):
```bash
export DB_DIR="/path/to/shared/db"                 # Root for large shared DBs
export PATHOGEN_DB_DIR="${DB_DIR}/db_pathogen"     # Reusable pathogen DB directory
export THREADS=32
export MAX_MEMORY="150G"
```

### 5. Set Up Pathogen Databases (One Command, Idempotent)
```bash
bash script/p0_setup_pathogen_db.sh
```
This automatically downloads and indexes:
- Reference genomes: *C. neoformans* H99, *C. deneoformans* JEC21, *C. gattii* WM276, *C. deuterogattii* R265 + combined H99/JEC21 hybrid reference + `MATa SXI2a` marker
- `BWA`, `samtools faidx`, `picard` sequence dictionaries, and custom `SnpEff` databases (`C_neoformans_H99`, `C_deneoformans_JEC21`)
- **FungAMR** (`Landrylab/FungAMR`), **AFRbase** (`mkubiophysics/AFRbase`), **ChroQueTas** (`nmquijada/ChroQueTas`)
- **PHI-base v4.19** (`DIAMOND` indexed)
- Curated 35-gene AFR, 29-gene virulence, and MLST/MAT panels (`script/p0_build_panels.py`)

### 6. External Large Databases (Download Once, Share Across Projects)
Ensure the following standard databases exist inside `DB_DIR`:
- **Kraken2 PlusPF** (`${DB_DIR}/kraken2`)
- **Bowtie2 GRCh38 index** (`${DB_DIR}/bowtie2_indexes/GRCh38_noalt_as/GRCh38_noalt_as`)
- **Funannotate DB** (`${DB_DIR}` — `Pfam-A.hmm`, `merops`, `dbCAN`, `uniprot`)
- **KofamScan profiles & `ko_list`** (`${DB_DIR}/kofam/`)

### 7. Run the Pipeline
Place paired-end reads inside `data/` as `<SAMPLE>_1.fq.gz` and `<SAMPLE>_2.fq.gz`, then run:
```bash
# Auto-detect all samples in data/
bash script/run_pathogen_pipeline.sh

# Or run a specific sample
bash script/run_pathogen_pipeline.sh SAMPLE01
```

---

## Reusing a Shared Database Folder Across Projects

To avoid duplicating reference databases across projects on the same server, point `PATHOGEN_DB_DIR` to a single shared location:
```bash
export PATHOGEN_DB_DIR="/path/to/shared/db_pathogen"
# Optional convenience symlink inside a project folder:
ln -s /path/to/shared/db_pathogen db_pathogen
```

---

## Expected Output Structure

```text
result/
├── assembly/        # Polished hybrid genome FASTA
├── subgenomes/      # Partitioned Subgenome A & Subgenome D FASTAs
├── variant_calling/ # Subgenome-specific BAMs & SnpEff-annotated VCFs
├── cnv_sv/          # GC-corrected 5 kb/1 kb CNV profiles & 5-FC/MMR SV screen
├── afr/             # Dual-subgenome 35-gene AFR variant tables
├── virulence/       # 29-gene virulence panel & proteome PHI-base v4.19 hits
├── funannotate/     # Structural GFF3, proteins, Pfam/MEROPS/CAZyme & KofamScan
├── phylogenomics/   # IQ-TREE2 ML Newick trees & pairwise core-SNP distances
└── report/
    ├── results_master.json
    ├── figures/     # 5 publication-grade figures (300 DPI PNG + vector PDF)
    ├── <SAMPLE>_Pathogen_WGS_Tables.xlsx
    └── <SAMPLE>_Pathogen_WGS_Report.html
```

---

## Repository Structure

- `config.sh` — Central environment & shared database configuration
- `pixi.toml` / `pixi.lock` — Reproducible conda-forge / bioconda environments
- `script/` — Modular numbered pipeline scripts (`p0_`–`p9_`, `01_`–`04_`)
- `templates/` — Universal Quarto clinical report template & branded header/footer assets

---

## Clinical Note

Whole-genome sequencing is a high-resolution genomic diagnostic complement and **does not replace phenotypic antifungal susceptibility testing (CLSI/EUCAST MIC)**.
