# Genomic Analysis of *Providencia stuartii*: Global Dissemination and Resistance Determinants

Repository containing the R visualization scripts, iTOL v6 annotation files, and summary documentation for the comparative genomic analysis of **297 curated *Providencia stuartii* genomes**.

This study integrates pangenome analysis, core-genome SNP maximum-likelihood phylogenomics, population structure inference (FastBAPS), sequence typing (MLST), resistome characterization (excluding intrinsic *aac(2')-Ia*), and mobilome profiling across global isolates.

---

## Visualization & Annotation Files

* **`figure1_epidemiology_en.R`** — Generates Figure 1 (panels A–D): temporal distribution, global geographic map, host distribution, and isolation sources.
* **`figure2_arg_distribution_en.R`** — Generates Figure 2: distribution of acquired antimicrobial resistance genes (ARGs) per genome (mean and median, excluding *aac(2')-Ia*).
* **`figure3_resistome_en.R`** — Generates Figure 3A (top 15 acquired ARGs) and predicted resistance profiles.
* **`figure3b_classes_en.R`** — Generates Figure 3B: prevalence across unified antimicrobial classes (including Rifamycins via *ARR*).
* **`figure4_class_burden_en.R`** — Generates Figure 4: distribution of simultaneous antimicrobial resistance classes per genome.
* **`figure5_violin_metadata_en.R`** — Generates Figure 5 (panels A–B): acquired ARG burden across the top 5 countries and top 3 hosts.
* **`figure6_human_sources_heatmap_en.R`** — Generates Figure 6 (panels A–B): human isolation sources and heatmap of top 10 acquired ARGs across human clinical sources.
* **`figure7_temporal_trends_en.R`** — Generates Figure 7 (panels A–B): annual acquired ARG burden (± SE) and carbapenemase prevalence (2016–2025).
* **`figure8_mge_arg_correlations_en.R`** — Generates Figure 8 (panels A–D): Spearman rank correlations ($n = 297$) between acquired ARGs and plasmids, prophages, insertion sequences (ISs), and integrative and conjugative elements (ICEs).
---

## Raw Outputs, Full Tables & Exported Figures

Due to GitHub's file size limits (100 MB per file), raw assemblies, structural annotations, full bioinformatics outputs, metadata/summary tables, and high-resolution figure exports are hosted on Google Drive:

* [Google Drive Repository](https://drive.google.com/drive/folders/1dlsBbxn1yGBqBrG989lf2C4ZMEzsh8IU?usp=sharing)

---

## Bioinformatics Tools & Environment

* **Quality Control & Taxonomy:** CheckM2, FastANI
* **Structural & Functional Annotation:** Prokka
* **Pangenome Analysis:** Roary, Panaroo
* **Phylogenetics & Population Structure:** snp-sites, IQ-TREE, FastBAPS, PubMLST
* **Tree Visualization:** iTOL v6
* **Resistome & Mobilome Screening:** ABRicate (ResFinder), PlasmidFinder, ISEScan, Phigaro, ICEfinder 2.0
* **Statistical Plots & Data Handling:** R (`dplyr`, `ggplot2`, `viridisLite`, `tidyr`, `maps`) and Python

---

## Affiliation

State University of Londrina (UEL) — Postgraduate Program in Microbiology, Laboratory of Bacteriology
