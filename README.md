# Sex Differences in the Epidemiology and Clinical Presentation of Parkinson’s Disease: A Systematic Review and Meta-Analysis

**Authors:** Roger C. Garcia, Katelyn Sullivan, Laasya Kunam, Rosemarie Le, and Rahul Srinivasan

## Overview

This repository contains the datasets and R scripts supporting the analysis of sex differences in Parkinson’s disease epidemiology using Global Burden of Disease (GBD) 2023 data and clinical outcomes from 66 published studies.

**PROSPERO registration:** CRD420251054419

## Repository structure

| Folder | Contents |
| --- | --- |
| `01-GBD Epidemiology` | Incidence and prevalence data, geographic maps, and age-specific analyses |
| `02-Primary Meta-analyses` | Nine clinical meta-analyses and forest plots |
| `03-Multiple Comparisons` | Holm–Bonferroni correction |
| `04-Meta-Regression` | Age, disease duration, and dopamine agonist exposure |
| `05-Assessment Method Subgroup Analyses` | Subgroup analyses by symptom assessment method |
| `06-Leave-one-out sensitivity analyses` | Sensitivity analyses for all nine primary outcomes |
| `07-Publication Bias` | Egger’s regression and funnel plots |

## Software and execution

Analyses were conducted using R version 4.5.1. Required packages can be installed using:

```r
install.packages(c("meta", "metafor", "ggplot2", "sf", "dplyr",
                   "ggrepel", "scales", "ragg"))
```

Forest-plot generation requires `meta` version 9.0-0 or later. Download or clone the repository and run the relevant R scripts from the following working directories:

| Analysis | Working directory within analysis folder |
| --- | --- |
| GBD | `Data/` (run scripts in `Scripts/`) |
| Primary meta-analyses | `Data/` (run the nine analysis scripts in `Script/`; `Forest_Plot.R` is already in `Data/`) |
| Multiple comparisons | Analysis folder root (run `Script/Holm_Bonferroni.R`) |
| Meta-regression | `Scripts/Age/`, `Scripts/Dopamine Agonist/`, or the outcome-specific subfolder in `Scripts/Disease Duration/` |
| Assessment-method subgroups | `Script/` |
| Leave-one-out and publication bias | Respective outcome-specific subfolder |

The multiple-comparison script uses the supplied pooled-results CSV. The GBD map script retrieves Natural Earth boundaries if needed.

## Data sources

Clinical datasets contain aggregate study-level data extracted from published studies. Epidemiological estimates originate from GBD 2023 (IHME). Third-party data remain subject to their original terms of use. Refer to the associated manuscript and supplementary materials for detailed methods and source references.

When using this repository, please cite the associated manuscript. For questions, contact the corresponding authors listed in the manuscript.
