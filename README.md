# Code for "Evaluating the Quality of Hospital Services"

Replication package for

> Gnasso A., Aria M., Beraldo S., Collaro M. *Evaluating the Quality of Hospital Services: A Matched, Precision-Weighted Comparison of Italian Academic Health Centres and Non-Academic Public Hospitals.* Applied Stochastic Models in Business and Industry (accepted; special issue "Evaluating Quality of Industrial Products and Services").

The repository holds the R code that produces every number, table and figure of the final version of the paper. The input data are public and are not redistributed here, except the extract of OpenAlex articles (`data/raw/openalex_articles.rds`), which cannot be downloaded again identically. `data/README.md` lists the file the code expects for each source, where to obtain it and the checksum of the file used in the paper. `data_construction/01_pne_merge.R` rebuilds the PNE data file from the per-indicator PNE tables.

## Quick start

1. Obtain the input files listed in `data/README.md` and put them in `data/raw/` (the OpenAlex extract is already there).
2. From the repository root (the folder that contains `RUN.R`):

```r
source("RUN.R")          # or, from a terminal: Rscript RUN.R
```

The full run takes about 10 minutes on a laptop (Apple silicon, R 4.6.0). Everything is written to `outputs/` and `manuscript/auto/` (numbers, tables and figures of the paper). Console messages and code comments are in Italian.

R packages used: `data.table`, `dplyr`, `tidyr`, `readxl`, `stringi`, `stringr`, `purrr`, `tibble`, `scales`, `ggplot2`, `gtools`, `Matching` (with `rgenoud`), `MatchIt`, `optmatch`, `WeightIt`, `cobalt`, `rbounds`, `EValue`, `metafor`, `lme4`, `fixest`; `data_construction/01_pne_merge.R` also needs `tidyverse` and `stringdist`. The versions used for the paper are listed in `outputs/session_info.txt`.

## What the code does

| Scripts | Content |
|---|---|
| `R/00`–`R/04` | Starting design: pertinence filter, genetic matching, Dirichlet-weighted composite indicator, with automatic checks |
| `R/10`–`R/20` | Composite indicator: 41 indicators, z-scores, common indicator set within each pair-year, weights, bootstrap |
| `R/30`–`R/40` | Matching of each academic health centre (AHC) to a non-academic public hospital of the same region: main design, 15 alternative designs, balance, sensitivity |
| `R/41`–`R/49` | Precision-weighted multilevel model on indicator-level paired differences (main estimate of the paper) |
| `R/50`–`R/59` | Change over time (period contrasts, COVID-19, trends) |
| `R/60`–`R/69` | Research specialisation of each AHC by clinical area (OpenAlex articles, MeSH and title terms) as a moderator of the AHC − control difference |
| `R/70`–`R/72` | Write the numbers (`manuscript/auto/numbers.tex`), tables (`manuscript/auto/tabs/`) and figures (`manuscript/auto/figs/`) of the paper |
| `R/lib_*.R` | Shared functions |

`data/pertinence_terms.csv` and `data/pertinence_areas.csv` are the term list and the clinical areas used to measure research specialisation (frozen on 29 Sep 2026, before any outcome was estimated; their MD5 is checked in `R/lib_wp4.R`).

## Verification

The pipeline was rerun from scratch (empty `outputs/`) on 30 November 2026 with R 4.6.0 on macOS (Apple silicon), also from a fresh clone of this repository with the input files of `data/README.md` added: about 10 minutes, all 61 automatic tests pass. The 247 values of `manuscript/auto/numbers.tex` used by the paper, all 14 tables in `manuscript/auto/tabs/` and the text of the five figures are identical to those in the paper.

## Licence

The code is released under the MIT licence (`LICENSE`). The data keep the terms of their original providers (`data/README.md`).

## Contact

Agostino Gnasso (corresponding author).
