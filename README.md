# BALF-16S-rRNA-cross-cohort-study

This repository provides a fully reproducible pipeline to regenerate every data-driven panel of the manuscript figures (**Figure 1–6** and **Supplementary Figures S1–S4**) directly from the intermediate files shipped in `data/`.

## 📁 Repository Structure & Directory Overview

```text
.
├── _quarto.yml         # Quarto project rendering configurations and layout settings
├── index.qmd           # Main Quarto source document combining text, execution code, and figure rendering
├── index.html          # Compiled, publication-ready HTML manuscript with interactive code & figures
├── README.md           # Project documentation and quick-start guide
├── LICENSE             # Open-source license governing code and data usage
├── data/               # Input datasets (processed 16S feature tables, metadata, cross-cohort metrics)
├── figures/            # Output high-resolution figures (PDF) generated for the manuscript
├── outputs/            # Intermediate statistical tables, model performance metrics, and export files
├── scripts/            # Modularized R/shell script pipeline for data loading, processing, and plotting
├── index_cache/        # Automatically generated cache for Quarto code execution (speed acceleration)
└── index_files/        # HTML supporting assets (JS/CSS, rendered plot widgets) for index.html
