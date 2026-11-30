# Input data

The input data of the analysis are public and are **not redistributed in this repository**, with one exception: the extract of OpenAlex articles (`openalex_articles.rds`), which is included because the OpenAlex catalogue changes over time and could not be downloaded again identically. The sources are described in the Data availability section of the paper. This page lists the file the code expects for each source, where it comes from and how to check that you have the same file. Put the files in `data/raw/` (the OpenAlex extract and the two files produced by the authors are already there) and run `RUN.R` from the repository root.

All data are aggregated at facility level; there is no patient-level or personal data.

## Files to obtain

| File in `data/raw/` | Content | Source and how to obtain it | MD5 of the file used in the paper |
|---|---|---|---|
| `data_indicatori_wide.csv` | Adjusted outcome and process indicators by facility and year, 2015–2024, one row per facility and year | Programma Nazionale Esiti (PNE), edition 2025, <https://pne.agenas.it/>. Built from the 46 per-indicator PNE tables by `data_construction/01_pne_merge.R` | `2366be0189926b15930da334502cd31b` |
| `lista_indicatori_edizione2025.xlsx` | List of PNE indicators, edition 2025 | PNE, AGENAS | `367a6d0a4151bf00abc48ce581db03f9` |
| `df_codice_struttura.xlsx` | Bibliometric indicators of the academic health centres (AHCs) by year | SciK-Health, <https://github.com/massimoaria/scikhealth> | `3f0281ee3f38eba58f16c4c88d31e0c5` |
| `Data_PostiLetto_2015_2023.xls` | Hospital beds by facility, 2015–2023 | Ministero della Salute, open data | `61db46ce0c6147c4473a71153b0984e2` |
| `mds_posti_letto_disciplina_2010_2019.csv` | Beds by facility and discipline, 2010–2019 (dataset C_17_dataset_96) | Ministero della Salute, <https://www.dati.salute.gov.it/it/dataset/posti-letto-stabilimento-ospedaliero-e-disciplina-dal-2010-al-2019/>, licence IODL 2.0. Downloaded 23 Sep 2026 | `4b3d9d585ee50cf03b8c63fbdd0484d0` |
| `mds_personale_universitario_T1B_2010_2019.xls` | University staff in public hospitals (Conto annuale, table T1B; C_17_dataset_66) | Ministero della Salute, <https://www.dati.salute.gov.it/it/dataset/personale-universitario-delle-asl-aziende-ospedaliere-aziende-ospedaliere-universitarie-e/>, licence IODL 2.0. Downloaded 23 Sep 2026 | `9eb29877c31a4e421bbe8d025e3fb1cb` |
| `Strutture_Emergenza_2025.xlsx` | Emergency-network facilities (DEA, emergency departments), 2025 | Ministero della Salute, <https://www.salute.gov.it/new/it/banche-dati/elenco-strutture-della-rete-dellemergenza-ospedaliera/>. The site blocks automated downloads: download it by hand. Downloaded 23 Sep 2026 | `fa351e46705611941899788cef88db6a` |
| `openalex_articles.rds` | 214,848 articles of the 49 AHCs, 2005–2024 (title, source, MeSH, topic, field-weighted citation impact, citation percentile) | OpenAlex (<https://openalex.org>, CC0), one file per AHC downloaded on 25 Nov 2024; `R/60_wp4_extract.R` builds this extract from them (the per-AHC files are not in the repository) **Included in the repository.** | `6c22c3bde12cb7490179173151650318` |

## Files produced by the authors (included)

| File | Content |
|---|---|
| `data/pertinence_terms.csv`, `data/pertinence_areas.csv` | Term list and clinical areas used to measure research specialisation; frozen on 29 Sep 2026, before any outcome was estimated (their MD5 is checked in `R/lib_wp4.R`) |
| `data/raw/MeSH_Terms_Indicatori_PNE_new.xlsx` | Mapping of the PNE indicators to MeSH terms, the starting point of the term list |
| `data/raw/v4_domain_scores_v3.csv` | Article-level scores of an earlier version of the pertinence measure, used only for test P2 |

## Notes

- The OpenAlex catalogue is updated continuously, so downloading the articles of the 49 AHCs again will not return exactly the extract used in the paper; for this reason the extract is included (`R/60_wp4_extract.R` shows how it was built from the per-AHC files).
- The PNE tables are published edition by edition; `data_construction/01_pne_merge.R` rebuilds `data_indicatori_wide.csv` identically (same MD5) from the 46 per-indicator tables of the 2025 edition.
- Please cite the original providers when reusing the data.
