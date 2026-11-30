# =============================================================================
# analysis_rev1 — WP2 Step 30: covariate strutturali e pool di controllo
# =============================================================================
# Una riga per ospedale (AHC e pubblici PNE) con le covariate misurate nel 2015:
# posti letto, reparti, quota diurna, discipline ad alta specialita', terapia
# intensiva (MdS, posti letto per stabilimento e disciplina); profilo dei servizi
# PNE (indicatori applicabili e volumi nel primo anno disponibile dal 2015);
# personale universitario dell'azienda (Conto annuale T1B); livello nella rete
# dell'emergenza (elenco del Ministero 2025: fotografia a fine periodo).
# Pool di controllo: pubblici senza status universitario, IRCCS o di ente di
# ricerca (tipologia PNE o tipo MdS), non appartenenti alla stessa azienda
# AO/AOU/IRCCS di un AHC, non privati secondo il MdS.
# Output: outputs/wp2/hospital_covariates.csv, excluded_controls.csv,
#         common_support.csv, ahc_linkage.csv
# =============================================================================

source("R/lib_wp2.R")

# -----------------------------------------------------------------------------
# 1. Universo: AHC + ospedali pubblici PNE (come in WP0)
# -----------------------------------------------------------------------------
hosp <- wide %>%
  filter(codice > 100) %>%
  arrange(desc(anno)) %>%
  distinct(codice, .keep_all = TRUE) %>%
  select(codice, namehosp, tipologia, pubblico_privato, regione_cod, regione_nome) %>%
  mutate(is_ahc = as.integer(codice %in% ahc_codes)) %>%
  filter(is_ahc == 1 | pubblico_privato == "pubblico") %>%
  mutate(macro_area = classify_macroarea(regione_cod))

# -----------------------------------------------------------------------------
# 2. Posti letto per disciplina e personale universitario (primo anno dal 2015)
# -----------------------------------------------------------------------------
disc <- wp2_disciplines()
univ <- wp2_univ_staff()
hosp <- hosp %>%
  left_join(wp2_link_disc(hosp$codice, disc), by = "codice") %>%
  left_join(univ, by = c("anno_mds", "azienda")) %>%
  mutate(univ_tot = coalesce(univ_tot, 0), univ_medici = coalesce(univ_medici, 0))

# -----------------------------------------------------------------------------
# 3. Profilo dei servizi PNE: primo anno disponibile dal 2015, 41 indicatori
# -----------------------------------------------------------------------------
pne_prof <- long %>%
  filter(included, anno >= ANNO_BASE) %>%
  group_by(codice) %>% filter(anno == min(anno)) %>%
  summarise(anno_pne = first(anno), k_pne = n(), vol_pne = sum(n), .groups = "drop")
hosp <- hosp %>% left_join(pne_prof, by = "codice")

# Livello DEA (elenco 2025)
hosp <- hosp %>% left_join(wp2_dea(hosp$codice), by = "codice")

# -----------------------------------------------------------------------------
# 4. Covariate di matching e pool
# -----------------------------------------------------------------------------
# Aziende AO, AOU o IRCCS (codice azienda MdS >= 900) che contengono un AHC: gli
# altri stabilimenti della stessa azienda non sono controlli
az_num <- function(a) suppressWarnings(as.integer(sub(".*_", "", a)))
az_ahc <- hosp %>% filter(is_ahc == 1, az_num(azienda) >= 900) %>% pull(azienda) %>% unique()

hosp <- hosp %>%
  mutate(academic    = wp2_academic(tipologia, coalesce(tipo_mds, "")),
         log_beds    = ifelse(beds_tot > 0, log(beds_tot), NA),
         log_wards   = ifelse(n_wards > 0, log(n_wards), NA),
         share_day   = ifelse(beds_tot > 0, beds_day / beds_tot, NA),
         share_icu   = case_when(is.na(beds_acute) ~ NA_real_,
                                 beds_acute > 0 ~ beds_icu / beds_acute,
                                 TRUE ~ 0),   # solo posti letto di riabilitazione
         log_vol_pne = log1p(vol_pne),
         motivo_escluso = case_when(
           is_ahc == 0 & academic               ~ "status universitario, IRCCS o ente di ricerca",
           is_ahc == 0 & azienda %in% az_ahc    ~ "stessa azienda AO/AOU/IRCCS di un AHC",
           is_ahc == 0 & grepl("privat", tipo_mds, ignore.case = TRUE) ~ "struttura privata secondo il MdS",
           is.na(link)                          ~ "non collegato ai posti letto MdS 2015-2019",
           link == "struttura con piu' stabilimenti" ~ "posti letto non attribuibili allo stabilimento",
           is.na(log_beds) | is.na(log_wards)   ~ "senza posti letto",
           is.na(k_pne)                         ~ "nessun indicatore PNE incluso dal 2015",
           TRUE                                 ~ NA_character_),
         in_pool = is.na(motivo_escluso))

COVS_M1 <- c("log_beds")
COVS_M2 <- c("log_beds", "log_wards", "share_day", "k_pne", "log_vol_pne")
COVS_M3 <- c(COVS_M2, "n_alta_spec", "share_icu", "dea")

ahc_missing <- hosp %>% filter(is_ahc == 1, in_pool, if_any(all_of(COVS_M3), is.na))
if (nrow(ahc_missing) > 0) {
  print(ahc_missing %>% select(codice, namehosp, link, all_of(COVS_M3)))
  stop("AHC con covariate mancanti: controllare il collegamento MdS")
}
cat("AHC nel PNE:", sum(hosp$is_ahc), "su", length(ahc_codes), "codici AHC",
    "| nel campione di analisi:", sum(hosp$is_ahc == 1 & hosp$in_pool),
    "| collegati allo stabilimento:", sum(hosp$is_ahc == 1 & hosp$link %in% "stabilimento"),
    "| alla struttura:", sum(hosp$is_ahc == 1 & hosp$link %in% "struttura"), "\n")
print(hosp %>% filter(is_ahc == 1, !in_pool) %>% select(codice, namehosp, motivo_escluso))
cat("Ospedali pubblici non AHC:", sum(hosp$is_ahc == 0), "\n")
print(hosp %>% filter(is_ahc == 0) %>% count(motivo_escluso))
cat("Anno delle covariate MdS (pool):\n"); print(table(hosp$anno_mds[hosp$in_pool], hosp$is_ahc[hosp$in_pool]))
cat("Livello DEA 2025 (pool; 0 nessun PS, 1 PS, 2 DEA I, 3 DEA II):\n")
print(table(dea = hosp$dea[hosp$in_pool], ahc = hosp$is_ahc[hosp$in_pool]))

# Controllo del collegamento per nome (PNE vs MdS) per gli AHC
ahc_link <- hosp %>% filter(is_ahc == 1) %>%
  select(codice, namehosp, nome_mds, link, anno_mds, tipo_mds, beds_tot, n_wards, univ_medici,
         dea, dea_fonte)
write.csv(ahc_link, file.path(OUT2, "ahc_linkage.csv"), row.names = FALSE)

# Caliper: 0.5 DS del log dei posti letto 2015 su AHC + pool di controllo
pool <- hosp %>% filter(in_pool)
SD_LB  <- sd(pool$log_beds)
CAL_05 <- 0.5 * SD_LB
cat(sprintf("DS log-posti letto 2015 (AHC + pool): %.3f -> caliper 0.5 DS = %.3f (rapporto %.2f)\n",
            SD_LB, CAL_05, exp(CAL_05)))

# -----------------------------------------------------------------------------
# 5. Supporto comune per AHC (regione esatta, caliper sui posti letto)
# -----------------------------------------------------------------------------
ctrl <- pool %>% filter(is_ahc == 0)
support <- pool %>% filter(is_ahc == 1) %>%
  rowwise() %>%
  mutate(controlli_regione   = sum(ctrl$regione_cod == regione_cod),
         entro_caliper_025   = sum(ctrl$regione_cod == regione_cod & abs(ctrl$log_beds - log_beds) <= 0.5 * CAL_05),
         entro_caliper_05    = sum(ctrl$regione_cod == regione_cod & abs(ctrl$log_beds - log_beds) <= CAL_05),
         entro_caliper_macro = sum(ctrl$macro_area == macro_area & abs(ctrl$log_beds - log_beds) <= CAL_05),
         max_posti_letto_regione = max(exp(ctrl$log_beds[ctrl$regione_cod == regione_cod]))) %>%
  ungroup() %>%
  mutate(supporto = entro_caliper_05 > 0) %>%
  select(codice, namehosp, tipologia, regione_nome, macro_area, beds_tot, n_wards,
         k_pne, controlli_regione, entro_caliper_025, entro_caliper_05,
         entro_caliper_macro, max_posti_letto_regione, supporto)
cat("\nAHC senza controllo nella regione entro 0.5 DS:", sum(!support$supporto),
    "| entro 0.25 DS:", sum(support$entro_caliper_025 == 0),
    "| senza controllo nemmeno nella macro-area:", sum(support$entro_caliper_macro == 0), "\n")
print(support %>% filter(!supporto) %>% select(namehosp, regione_nome, beds_tot, max_posti_letto_regione, entro_caliper_macro))

write.csv(hosp %>% select(-azienda), file.path(OUT2, "hospital_covariates.csv"), row.names = FALSE)
write.csv(hosp %>% filter(!in_pool) %>%
            select(codice, namehosp, is_ahc, regione_nome, tipologia, tipo_mds, beds_tot, motivo_escluso),
          file.path(OUT2, "excluded_controls.csv"), row.names = FALSE)
write.csv(support, file.path(OUT2, "common_support.csv"), row.names = FALSE)
