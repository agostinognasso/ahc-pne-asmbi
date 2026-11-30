# =============================================================================
# analysis_rev1 — Setup comune
# =============================================================================
# Percorsi relativi alla cartella analysis_rev1, che deve essere la working
# directory (aprire analysis_rev1.Rproj oppure setwd() sulla cartella).
# =============================================================================

if (!file.exists("RUN.R") || !dir.exists("R")) {
  stop("Working directory errata: usare la cartella analysis_rev1.")
}

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr)
})
select <- dplyr::select   # Matching carica MASS, che maschera select()

RAW <- "data/raw"
OUT <- "outputs"
dir.create(OUT, showWarnings = FALSE)

F_PNE_WIDE <- file.path(RAW, "data_indicatori_wide.csv")
F_AHC      <- file.path(RAW, "df_codice_struttura.xlsx")
F_BEDS     <- file.path(RAW, "Data_PostiLetto_2015_2023.xls")
F_IND_LIST <- file.path(RAW, "lista_indicatori_edizione2025.xlsx")
