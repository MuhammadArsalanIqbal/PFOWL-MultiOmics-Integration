# P-FOWL Multi-omics Integration

## Overview

This repository provides the R analysis workflow for the study **Multi-omics integration reveals distinct strain-associated and developmental molecular signatures during the transition to lay in chickens**.

Multi-Omics Factor Analysis (MOFA2) is used to integrate five complementary data views from Lohmann Brown-Classic (LB) and Lohmann Selected Leghorn-Classic (LSL) hens. The workflow identifies latent factors associated with genetic strain and development, characterizes molecular signatures, evaluates their associations with phenotypic traits, and constructs cross-omics correlation networks.

## Study design

The study comprises 140 hens sampled at seven ages (16, 17, 18, 20, 21, 22 and 23 weeks), with 10 hens per strain and age combination.

| Data view | Number of hens |
| --- | ---: |
| Femoral mRNA | 84 |
| Duodenal microbiota | 103 |
| Jejunal mRNA | 140 |
| Jejunal miRNA | 140 |
| Plasma biomarkers | 140 |

Seven phenotypic traits capture body weight, feed intake, bone mineralization and mechanical strength.

## Analysis workflow

1. Input validation, sample alignment and feature quality control.
2. MOFA2 training across five random seeds and model selection using the evidence lower bound (ELBO) and convergence criteria.
3. Factor reproducibility assessment using Hungarian matching and Pearson correlations.
4. Statistical characterization of strain-associated and developmental latent factors using linear models and Benjamini–Hochberg correction.
5. Molecular feature characterization using signed factor weights and weighted molecular signatures.
6. Pooled Spearman correlations and strain- and slaughter-week-adjusted regression models for phenotypic associations.
7. Cross-omics Spearman correlation networks and representative molecular associations.
8. Export of Figures 1–7, Tables S1–S6, model diagnostics and quality-control outputs.

## Repository structure

```
PFOWL-MultiOmics-Integration/
  README.md
  CITATION.md
  REPRODUCIBILITY_NOTES.md
  run_analysis.R
  scripts/       # Analysis, visualization, and table export modules
  data/          # Required private input formats (documentation only)
  annotations/   # Optional annotation instructions
  reference/     # Software-session information and optional validation manifest instructions
```

## Data availability

This is a **code-only repository**. Research datasets, individual-animal metadata, phenotype measurements and fitted models are not distributed. Authorized users must obtain the appropriate data separately and provide the input files locally. See [data/README.md](data/README.md) for the required filenames and formats.

The molecular input matrices must already have been transformed and feature-wise standardized as described in the manuscript. The jejunal miRNA view comprises 90 biological miRNA features. The workflow retains missing observations for MOFA2 and does not apply additional normalization or imputation to the training data.

## Software requirements

The recorded software environment includes R 4.3.0 and MOFA2 1.10.0. The required R packages are:

- MOFA2 (Bioconductor)
- ggplot2, dplyr, tidyr, ggrepel, patchwork and stringr
- lpSolve, broom, pheatmap, openxlsx, scales, tibble and ggtext

Install the packages using compatible R and Bioconductor versions. Cairo PDF support is required for vector figure export. Package checks are performed automatically when the analysis starts. See [reference/SessionInfo_reviewed.txt](reference/SessionInfo_reviewed.txt) for recorded versions.

## Running the analysis

Open the repository folder in RStudio and set it as your working directory. Supply the path to the authorized input data and run:

```r
Sys.setenv(MOFA_INPUT_DIR = "path/to/private/input_data")
source("run_analysis.R")
```

Alternatively, from the repository root in a terminal:

```bash
Rscript run_analysis.R
```

For terminal execution, set MOFA_INPUT_DIR in the shell or place the required files in the local data directory. An optional output path can be configured through MOFA_OUTPUT_DIR. Existing output directories are not overwritten.

The workflow trains ten initially specified Gaussian latent factors using random seeds 1–5, medium convergence mode, a maximum of 1,000 iterations and a factor-dropping threshold of 0.01. No additional view or group scaling is applied.

## Outputs

| Figure | Content |
| --- | --- |
| 1 | Experimental design, sample availability, model selection and factor reproducibility |
| 2 | Variance explained and associations with strain and development |
| 3 | Strain-associated molecular signatures |
| 4 | Development-associated molecular signatures and representative molecular features |
| 5 | Latent factor associations with phenotypic traits |
| 6 | Adjusted factor–phenotype associations |
| 7 | Cross-omics molecular networks |

The workflow also exports six supplementary tables, a combined workbook, fitted models, intermediate statistical results, session information, and quality-control reports to the configured output directory. Generated output files are not included in the repository.

## Reproducibility

Input dimensions and feature identifiers are validated before model fitting. An authorized checksum manifest can optionally be supplied using MOFA_INPUT_MANIFEST. The workflow verifies the factor and representative-feature selections before generating curated panels. Inspect the generated REPRODUCTION_STATUS.txt and Reproduction_Checks.csv, and compare the figures and tables against the manuscript before use. The complete execution of this packaged code has not been independently verified.

## Citation

See [CITATION.md](CITATION.md) for the manuscript citation.
