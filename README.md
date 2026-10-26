# Multi-Omics Analysis of Acquired CDK4/6 Inhibitor Resistance in HR+/HER2- Breast Cancer

[![Data Accession: GSE200029](https://img.shields.io/badge/GEO-GSE200029-blue.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200029)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

This repository houses the complete bioinformatics computational pipeline, multi-omics integration framework, 3D structural mapping routines, and deep learning models accompanying our manuscript on acquired CDK4/6 inhibitor resistance in HR+/HER2- breast cancer.

---

## 📌 Study Highlights & Target Genes

- **Primary Dataset:** NCBI GEO Accession **GSE200029** (paired baseline vs. CDK4/6 inhibitor-resistant HR+/HER2- breast cancer models).
- **Key Resistance Drivers:** Investigation of expression dysregulation and motif alterations across key target genes: ***TIMP3***, ***CCNE1***, ***E2F1***, ***FGFR2***, ***CLEC3A***, and ***CD36***.
- **Core Analytical Pipelines:**
  1. **Differential Gene Expression (DEG):** Paired `DESeq2` variance-stabilizing transformation pipeline.
  2. **5′ Promoter Motif Analysis:** Position Weight Matrix (PWM) transcription factor binding site (TFBS) scanning via JASPAR across promoter regions ($-1000\text{ bp}$ to $+100\text{ bp}$ relative to TSS).
  3. **Evolutionary Conservation:** ClustalW Multiple Sequence Alignment (MSA) across mammalian orthologs and Neighbor-Joining phylogenetic reconstructions.
  4. **3D Structural Coordinate Mapping:** Crystallographic residue annotation on PDB structures (**3GQI**, **1W98**, **3CKI**).
  5. **CMOT-Net Architecture:** Cross-attention multi-omics transformer neural network for multi-layer feature integration.

---

## 📂 Repository Directory Layout

```text
cdk46_resistance_gse200029/
├── README.md                           # Overview, setup, and usage guide
├── .gitignore                          # Excluded local environment and cache files
│
├── scripts/
│   ├── 01_deseq2_analysis.R            # Paired DEG expression pipeline
│   ├── 02_promoter_tfbs_scanning.R     # 5' TSS PWM motif scanning
│   ├── 03_msa_evolutionary_tree.R      # ClustalW alignment & Neighbor-Joining trees
│   ├── 04_pymol_3d_mapping.pml         # PDB structural render scripts (3GQI, 1W98, 3CKI)
│   ├── 05_cmot_net_transformer.py      # CMOT-Net cross-attention transformer framework
│   └── 06_autodock_vina_docking.py     # Binding site docking routines
│
├── results/
│   ├── figures/                        # Vector figures and publication plots
│   └── tables/                         # Output tables (CSVs)
│
└── data/                               # JASPAR position weight matrices and metadata
# Core CRAN & Bioconductor dependencies
install.packages(c("ggplot2", "dplyr", "pheatmap", "readr", "tidyr"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install(c("DESeq2", "ComplexHeatmap", "clusterProfiler", "Biostrings", "msa"))pip install torch numpy pandas scikit-learn meeko vina
