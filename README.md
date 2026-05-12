# Whole Genome Sequencing, Phylogenomics, and Biosynthetic Profiling of Penicillium sp.
## Workflow 
![Bioinformatics Workflow](assets/bio.png)
## 📂 Repository Structure
The project is logically divided into scripts, environments, and resulting output files.
```text
.
├── env/                # Conda environments and dependencies
├── script/             # Shell and Python/R scripts for the pipeline steps
└── result/             # Output directories for each analytical step
```
## script/ Directory Overview
The pipeline uses highly modular scripts allowing for parallel execution and distinct tool comparisons:

- Quality Control & Preprocessing: fastqc.sh, fastp.sh, bbduk.sh

- De Novo Assembly: spades.sh, megahit.sh

- Contaminant / Taxon ID: k2.sh, k2_assembly.sh (Kraken2)

- Polishing & Scaffolding: pilon.sh, bwa_pilon.sh, sspaces.sh

- Assembly Assessment: quast.sh, busco.sh, busco2.sh, multiqc.sh

- Structural & Functional Annotation: funannotate.sh, interpro.sh, kofamscan.sh, extract_kegg.py

- econdary Metabolism & Phylogeny: antimash.sh, bigscape.sh, iqtree.sh, ortho_snp.sh

O- ther utilities: down.sh, draw.heatmap.R, protein_evi.sh, acces.txt

## result/ Directory Overview
Contains the output artifacts for the various runs. Highlights include:

- fastp/, fastqc/, bbduk/ - Raw read QC and trimming reports.

- spades_2/, megahit_2/, abyss/, masurca/ - Assembly contigs and graphs.

- quast_spades/, quast_megahit/, busco_spades/, busco_pilon/ - Assembly quality metrics.

- final_polished/, sspaces/ - Polished genomes ready for downstream analysis.

- funannotate/, kofamscan_*/ - Gene models and functional predictions.

- antimash/, bigscape_*/ - Identified biosynthetic gene clusters (BGCs) and cross-species networking.

## 📊 Interactive Quarto Reports
The project results are synthesized into interactive HTML reports using Quarto. These reports provide deep, accessible insights into the genome statistics and functional potential of the strain.

Available Report Modules:

- QC & Preprocessing: Detailed read statistics.

- Genome & Assembly Stats: Multi-tool assembly comparisons (Assembly_Stats, General_Annotation, Transcript_Details, Functional_Annotation).

- BUSCO Results: Lineage specific completeness metrics (penicillium_odb12).

- Functional Databases: * EggNOG overview.

- KEGG: Full functional pathway tables and Top 50 Interactive KEGG Plots.

- CAZy: Carbohydrate-Active enZYmes profiling.

- COG & MEROPS: Protein cluster and protease annotations.

- InterPro: Comprehensive protein domain summaries.

- Secondary Metabolites:

- antiSMASH: Interactive HTML identifying individual BGC regions (e.g., NRPS, PKS, Terpenes).

- BiG-SCAPE: Sequence similarity networks for BGCs. (Open bigscape/index.html and switch databases via bigscape.db in the BiG-SCAPE folder).

## 🚀 Usage Guide
Environment Setup: Navigate to env/ to configure conda environments. Ensure tools like SPAdes, Funannotate, and antiSMASH are correctly mapped.

Execution: Run the shell scripts in script/ sequentially matching the flowchart above.

```bash
cd script/
bash fastp.sh
bash spades.sh
bash busco.sh
...
```

