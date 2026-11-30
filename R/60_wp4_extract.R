# =============================================================================
# analysis_rev1 — WP4 Step 60: estratto degli articoli OpenAlex degli AHC
# =============================================================================
# Un file bibliometrix per AHC con i singoli articoli (49 file, cartella OpenAlex# del 25/11/2024; NON inclusa nel repository per le dimensioni, 204 MB). Si tengono le colonne che servono alla
# pertinenza per gli anni 2005-2024. L'estratto si crea una volta: se
# esiste gia', questo passo non rilegge i file originali. Anche la mappatura
# indicatori -> termini di V4, punto di partenza delle liste di termini, e lo score
# di V4 (per il test P2, che documenta l'errore delle sottostringhe) si copiano in
# data/raw.
# Output: data/raw/openalex_articles.rds, data/raw/MeSH_Terms_Indicatori_PNE_new.xlsx,
#         data/raw/v4_domain_scores_v3.csv
# =============================================================================

source("R/lib_wp4.R")

if (!file.exists(F_MESH_MAP)) stop("Manca ", F_MESH_MAP, " (inclusa in data/raw del repository)")
if (!file.exists(F_V4_SCORES)) stop("Manca ", F_V4_SCORES, " (inclusa in data/raw del repository)")

if (file.exists(F_OA)) {
  cat("Estratto gia' presente:", F_OA, "(per ricrearlo, cancellarlo e rieseguire questo passo)\n")
} else {
  if (!dir.exists(OA_DIR)) stop("Cartella OpenAlex non trovata: ", OA_DIR)
  t_ex <- Sys.time()
  arts_oa <- wp4_read_oa()
  saveRDS(arts_oa, F_OA, compress = "xz")
  cat(sprintf("Estratto creato in %.1f minuti: %s articoli, %d AHC, anni %d-%d\n",
              as.numeric(difftime(Sys.time(), t_ex, units = "mins")), format(nrow(arts_oa), big.mark = " "),
              uniqueN(arts_oa$AHC), min(arts_oa$anno), max(arts_oa$anno)))
  rm(arts_oa)
}
