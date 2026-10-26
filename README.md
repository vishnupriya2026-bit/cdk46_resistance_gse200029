# Bioinformatic Analysis of Acquired CDK4/6 Inhibitor Resistance in HR+/HER2- Breast Cancer

[![Data Accession: GSE200029](https://img.shields.io/badge/GEO-GSE200029-blue.svg)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE200029)

This repository contains the complete bioinformatics computational pipeline, 5′ promoter motif scanning routines, evolutionary conservation alignments, and 3D structural coordinate mapping scripts accompanying our research manuscript on acquired CDK4/6 inhibitor resistance in HR+/HER2- breast cancer.

---

## 📌 Study Focus & Methodology

- **Primary Dataset:** NCBI GEO Accession **GSE200029** (paired baseline vs. CDK4/6 inhibitor-resistant HR+/HER2- breast cancer models).
- **Key Target Genes:** Investigation of expression dysregulation and structural motif alterations across primary resistance drivers: ***TIMP3***, ***CCNE1***, ***E2F1***, ***FGFR2***, ***CLEC3A***, and ***CD36***.
- **Analytical Pipelines:**
  1. **Differential Gene Expression (`DESeq2`):** Paired differential expression analysis and variance-stabilizing transformations.
  2. **5′ Promoter TFBS Scanning (JASPAR / PWM):** Position Weight Matrix (PWM) motif scanning across promoter regions ($-1000\text{ bp}$ to $+100\text{ bp}$ relative to TSS).
  3. **Evolutionary Conservation:** ClustalW Multiple Sequence Alignment (MSA) across mammalian orthologs and Neighbor-Joining phylogenetic trees.
  4. **3D Structural Mapping:** Crystallographic residue coordinate mapping onto PDB structures (**3GQI**, **1W98**, **3CKI**).

---

## 📂 Repository Directory Layout

```text
cdk46_resistance_gse200029/
├── README.md                           # Overview, setup, and pipeline documentation
├── .gitignore                          # Local environment and cache exclusions
│
├── scripts/
│   ├── 01_deseq2_analysis.R            # Paired DEG expression pipeline
│   ├── 02_promoter_tfbs_scanning.R     # 5' TSS PWM motif scanning
│   ├── 03_msa_evolutionary_tree.R      # ClustalW alignment & Neighbor-Joining trees
│   └── 04_pymol_3d_mapping.pml         # PDB structural render scripts (3GQI, 1W98, 3CKI)
│
├── results/
│   ├── figures/                        # High-resolution vector figures
│   └── tables/                         # Output tables and differential expression CSVs
│
└── data/                               # Reference Position Weight Matrices and metadata
