# Whole Genome Sequencing, Phylogenomics, and Biosynthetic Profiling of Penicillium sp.

## Workflow 
The bioinformatics workflow processes raw read data through QC, assembly, polishing, and comprehensive annotation.

```mermaid
flowchart TD
    %% Nodes
    A[(FASTQ Raw Data)] 
    B["QC & Trimming"]
    C["Host Removal & Normalization"]
    D["De Novo Assembly"]
    E{{"Assessment (BUSCO/QUAST)"}}
    F["Polishing"]
    G["Repeat Masking"]
    H["Structure Prediction"]
    I["Functional Annotation"]
    J[(Final Annotated Genome)]

    %% Connections
    A --> B --> C --> D
    D --> E
    D --> F 
    F --> G --> H --> I --> J

    %% Styling
    classDef input fill:#2b2d42,color:#fff,stroke:none
    classDef process fill:#edf2f4,stroke:#8d99ae,color:#2b2d42
    classDef check fill:#ffddd2,stroke:#e29578,color:#2b2d42
    classDef output fill:#83c5be,stroke:#006d77,color:#fff,stroke-width:2px

    class A input
    class B,C,D,F,G,H,I process
    class E check
    class J output
```

## 📂 Repository Structure
The project is logically divided into scripts, configuration files, and resulting output files.

```text
.
├── pixi.toml           # Pixi configuration for reproducible environments
├── config.sh           # Global configuration file (threads, memory, file paths)
├── script/             # Shell and Python/R scripts for the pipeline steps
│   ├── download_db.sh  # Script to automatically download required databases
│   └── ...
└── result/             # Output directories for each analytical step
```

## 🚀 Reproducible Setup & Execution (For Non-Tech Users)

This project has been fully migrated to use **Pixi** for environment management. Pixi ensures that everyone running this code uses the exact same software versions, making the pipeline highly reproducible and easy to set up on any machine.

### Step 1: Install Pixi
If you don't have Pixi installed, open your terminal and run:
```bash
curl -fsSL https://pixi.sh/install.sh | bash
```
Restart your terminal after installation.

### Step 2: Clone & Enter the Repository
Download this code to your local machine:
```bash
git clone https://github.com/your-username/penicillium-wgs-pipeline.git
cd penicillium-wgs-pipeline
```

### Step 3: Initialize Project Structure
Run the initialization script to generate the required folders (`data/`, `result/`, `log/`, `databases/`):
```bash
bash init_project.sh
```
*Note: Once created, place all your raw `.fastq` or `.fq.gz` sequencing files into the `data/` folder.*

### Step 4: Install Dependencies
To install all required software environments defined in this project, simply run:
```bash
pixi install
```
*Note: Pixi handles all the environment creation behind the scenes! No more confusing `conda activate` conflicts.*

### Step 5: Configure Pipeline Parameters
All hardcoded paths, thread counts, and memory allocations have been extracted into a central configuration file. 
Before running the pipeline, open `config.sh` in the repository root and adjust it to match your system resources:
```bash
# Example inside config.sh
export THREADS=20
export MAX_MEMORY="150G"
```

### Step 6: Download Databases & Standalone Tools
Many tools in this pipeline require extensive reference databases to accurately process genomic data. We have provided an automated script, but due to the size of these databases, please ensure your system has adequate storage.

**Required Databases & Approximate Weights:**
- **Kraken2 DB (Standard/PlusPF):** ~50 - 80 GB (For contaminant and taxonomic identification)
- **Bowtie2 Host Index (hg38):** ~4 GB (For host read removal)
- **Funannotate DB:** ~15 GB (Includes Pfam, GeneMark models, Uniprot)
- **EggNOG-mapper Data:** ~40 - 50 GB (For comprehensive functional annotation)
- **InterProScan DB:** ~30 - 50 GB (Protein domain mapping)
- **antiSMASH DB:** ~10 GB (Secondary metabolite clusters)
- **Protein Evidence (NR or SwissProt):** ~1 - 10 GB
- **BUSCO Lineages:** < 1 GB (Downloads automatically at runtime)

*Total Expected Database Storage:* **~150 - 200 GB**

Run the database download tasks (ensure stable internet):
```bash
pixi run download_db
pixi run -e downstream bash script/10_antismash_db.sh
```

### 💻 PC Resource Recommendations
Because this is a comprehensive, production-level WGS pipeline utilizing heavy tools like Kraken2, MEGAHIT, and Pilon, **we strongly recommend running this on a High-Performance Computing (HPC) node or a heavy-duty workstation**:
- **RAM (Memory):** Minimum **128 GB**, Recommended **256 GB+** 
  *(Kraken2 loads its massive DB into RAM; Pilon and MEGAHIT can request upwards of 150GB+ for complex eukaryotic assemblies).*
- **CPU Threads:** Minimum **20 Cores**, Recommended **32-64 Cores** 
  *(Highly parallelized tools like Bowtie2, OrthoFinder, and Snippy will leverage all available threads).*
- **Storage:** **1 TB+ NVMe SSD** 
  *(Fast Read/Write speeds are critical for assembly graphs, BAM sorting, and massive database queries).*

### Step 7: Run the Pipeline
The scripts in `script/` are executed using their respective environments. For instance, to run the Quality Control step:
```bash
# Example: Running Quality Control
pixi run -e qc bash script/01_fastp.sh

# Example: Running Assembly Assessment
pixi run -e assess bash script/06_busco.sh
```

## script/ Directory Overview
The pipeline uses highly modular scripts allowing for parallel execution and distinct tool comparisons:

- **Quality Control & Preprocessing:** 01_fastp.sh, 02_bbduk.sh (now includes Bowtie2 and Kraken2 steps)
- **De Novo Assembly:** 04_megahit.sh
- **Contaminant / Taxon ID (Post-Assembly):** 14_k2_assembly.sh
- **Assembly Assessment (Pre & Post Polish):** 05_quast.sh, 06_busco.sh
- **Polishing & Scaffolding:** 07_pilon.sh, 08_sspaces.sh, 09_pilon_ss.sh
- **Structural & Functional Annotation:** 10_antismash_db.sh, 11_funannotate.sh, 12_kofamscan.sh, 13_interpro.sh
- **Secondary Metabolism & Phylogeny:** 15_bigscape.sh, 16_protein_evi.sh, 17_othor_snp.sh, 18_iqtree.sh
- **Other utilities:** acces.txt, 00_download_db.sh
- **Archive (`archive/`):** 03_bowtie2.sh, 13_k2.sh, 20_extract_kegg.py, 21_draw.heatmap.R

## result/ Directory Overview
Contains the output artifacts for the various runs. Highlights include:

- `fastp/`, `fastqc/`, `bbduk/` - Raw read QC and trimming reports.
- `megahit/` - Assembly contigs and graphs.
- `quast_spades/`, `quast_megahit/`, `busco_spades/`, `busco_pilon/` - Assembly quality metrics.
- `final_polished/`, `sspaces/` - Polished genomes ready for downstream analysis.
- `funannotate/`, `kofamscan_*/` - Gene models and functional predictions.
- `antimash/`, `bigscape_*/` - Identified biosynthetic gene clusters (BGCs) and cross-species networking.

## 📊 Interactive Quarto Reports
The project results are synthesized into interactive HTML reports using Quarto. These reports provide deep, accessible insights into the genome statistics and functional potential of the strain.

Available Report Modules:

- **QC & Preprocessing:** Detailed read statistics.
- **Genome & Assembly Stats:** Multi-tool assembly comparisons (Assembly_Stats, General_Annotation, Transcript_Details, Functional_Annotation).
- **BUSCO Results:** Lineage specific completeness metrics (penicillium_odb12).
- **Functional Databases:** EggNOG overview.
- **KEGG:** Full functional pathway tables and Top 50 Interactive KEGG Plots.
- **CAZy:** Carbohydrate-Active enZYmes profiling.
- **COG & MEROPS:** Protein cluster and protease annotations.
- **InterPro:** Comprehensive protein domain summaries.
- **Secondary Metabolites:**
  - **antiSMASH:** Interactive HTML identifying individual BGC regions (e.g., NRPS, PKS, Terpenes).
  - **BiG-SCAPE:** Sequence similarity networks for BGCs. (Open bigscape/index.html and switch databases via bigscape.db in the BiG-SCAPE folder).
