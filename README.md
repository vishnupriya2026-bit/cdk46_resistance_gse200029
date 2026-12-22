# Pan-FGFR catalytic cleft conservation and transcriptomic bypass circuitry in endocrine-resistant HR+/HER2− breast cancer

Computational pipeline accompanying the manuscript *"Pan-FGFR Catalytic Cleft
Conservation and Transcriptomic Bypass Circuitry in Endocrine-Resistant HR+/HER2−
Breast Cancer"* (Gokulraj, Mishra and Pal).

## Study design

GSE200029 profiles a **tamoxifen-resistant (endocrine-resistant) T47D model**, not a
CDK4/6-inhibitor-resistant one. The dataset comprises 15 samples across five arms with
three replicates each: Parental_Vehicle, Resistant_Vehicle, Resistant_4OHT,
Resistant_Erdafitinib (100 nM) and Resistant_Combo (4-OHT + erdafitinib). All
differential expression contrasts in this repository follow that design.

CDK4/6 inhibitors appear in the manuscript only as clinical context in the Discussion.

## Targets

Transcriptomic analysis covers the full FGFR family (FGFR1, FGFR2, FGFR4) alongside
TIMP3, CCNE1, E2F1, CLEC3A, CD36, VCAN, ACTA2 and ESR1. Structure-based work centres on
the FGFR1 catalytic kinase domain (PDB 3GQI, chain A), with CDK2–CCNE1 (1W98) and
ADAM17–N-TIMP-3 (3CKI) used for conservation mapping.

## Pipeline

| Stage | Method | Tooling |
|---|---|---|
| Differential expression | Single-factor negative binomial GLM (`~TreatmentArm`), BH FDR, padj < 0.05, abs(log2FC) >= 1.0 | DESeq2 |
| Functional enrichment | GO:BP and GO:MF over-representation | clusterProfiler |
| Promoter motif scanning | Strand-aware GRCh38 promoters, −1000 to +100 bp of the TSS, 27 genes, log-odds PWMs at Srel >= 0.80 and >= 0.85 | Ensembl REST API, JASPAR 2024 |
| Ortholog conservation | Global pairwise alignment, BLOSUM62, gap open −10.0, gap extend −0.5, across human, mouse and rat | Clustal Omega, Biopython PairwiseAligner |
| 3D mapping | Strict three-species invariant positions projected onto crystal coordinates | PyMOL v3.1.0 |
| Receptor preparation | Loop repair and protonation at pH 7.4 | PDBFixer v1.11.0 / OpenMM, PROPKA3 v3.5.1 |
| ADMET triage | Lipinski, QED, HIA, PAMPA, AMES, ClinTox, hERG, DILI | RDKit, Therapeutics Data Commons |
| Virtual screening | Dual-stage docking of 460 Mcule compounds against the ATP cleft | AutoDock Vina, GNINA |
| Molecular dynamics | 200.0 ns explicit solvent, AMBER ff19SB / GAFF2, TIP3P, 2.0 fs step, PME | GROMACS 2025.4 via ScientiFlow |
| Binding energetics | End-state effective ΔG and per-residue decomposition over frames 180–200 ns | gmx_MMPBSA v1.6.0.4 |
| Interaction occupancy | Trajectory-resolved contact profiling across 200.0 ns | PLIP |
| Trajectory analysis | RMSD, RMSF, Rg, SASA, H-bonds, PCA, FEL, DCCM, DSSP | MDAnalysis 2.9.0, MDTraj 1.11.0 |

## Repository layout

```
config.R              shared paths and parameters
scripts/              numbered analysis scripts, run in order
data/                 input and processed data
results/figures/      generated figures
results/tables/       generated tables
```

## Data sources

| Source | Accession / version | Licence |
|---|---|---|
| NCBI GEO | GSE200029 (GSM6005019–GSM6005033) | Public |
| RCSB PDB | 3GQI, 1W98, 3CKI | CC0 1.0 |
| Ensembl | GRCh38 | EMBL-EBI Open Data |
| JASPAR | 2024 release | CC BY 4.0 |
| UniProtKB | reviewed mammalian orthologs, plus F1LNW0 | CC BY 4.0 |

## Reproducing

```bash
Rscript scripts/01_download_and_qc.R
Rscript scripts/02_paired_deseq2.R
Rscript scripts/03_pathway_enrichment.R
# ... remaining scripts in numerical order
```

R dependencies are pinned with `renv`; Python dependencies are in the virtual
environment manifest. Container digests for the ScientiFlow MD runs are listed in
Supplementary Table S4 of the manuscript.

## Citation

Gokulraj, V., Mishra, A., Pal, S.K. Pan-FGFR catalytic cleft conservation and
transcriptomic bypass circuitry in endocrine-resistant HR+/HER2− breast cancer.
*Manuscript under review.*

## Licence

MIT
