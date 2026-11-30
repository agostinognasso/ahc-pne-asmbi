# =============================================================================
# analysis_rev1 — WP2 Step 31: matching
# =============================================================================
# Principale (D01): optimal pair matching 1:1 senza reimmissione, regione esatta,
# caliper 0.5 DS sul log dei posti letto, distanza di Mahalanobis sulle covariate
# strutturali M2 (posti letto, reparti, quota diurna, indicatori PNE applicabili,
# volumi PNE). Gli AHC senza un controllo entro caliper nella loro regione sono
# esclusi e descritti a parte (script 32).
# Alternative, una scelta alla volta: specificazione delle covariate, metodo,
# supporto comune, pool di controllo.
# Output: outputs/wp2/matched_data_full.rds (formato di WP0), matched_pairs_main.csv,
#         designs.rds, balance_main.csv, balance_designs.csv, loveplot_main.pdf
# =============================================================================

set.seed(2028)

prep <- function(x) {
  x <- x %>% mutate(regione = factor(regione_cod), regione_dea = paste(regione_cod, dea, sep = "_")) %>%
    as.data.frame()
  rownames(x) <- NULL
  x
}
d     <- prep(pool)
sup   <- support$codice[support$supporto]
d_sup <- prep(pool %>% filter(is_ahc == 0 | codice %in% sup))
fml   <- function(covs, extra = NULL) reformulate(c(extra, covs), response = "is_ahc")
cal   <- c(log_beds = CAL_05)

# Pool alternativi
d_v5pool <- prep(hosp %>% filter(is_ahc == 0 | in_pool,
                                 is.na(motivo_escluso) | motivo_escluso %in% c(
                                   "status universitario, IRCCS o ente di ricerca",
                                   "stessa azienda AO/AOU/IRCCS di un AHC",
                                   "struttura privata secondo il MdS")) %>%
                   filter(if_all(all_of(COVS_M3), ~ !is.na(.x))))
UNIV_SOGLIA <- 10
d_nouniv <- prep(pool %>% filter(is_ahc == 1 | univ_medici < UNIV_SOGLIA))

# Tutti i controlli della regione, pesi uguali (confronto non aggiustato)
all_in_region <- function(x) {
  x <- x %>% filter(is_ahc == 0 | codice %in% sup)
  inner_join(x %>% filter(is_ahc == 1) %>% select(codice_ahc = codice, regione_cod),
             x %>% filter(is_ahc == 0) %>% select(codice_ctrl = codice, regione_cod),
             by = "regione_cod", relationship = "many-to-many") %>%
    group_by(codice_ahc) %>% mutate(w = 1 / n()) %>% ungroup() %>% select(-regione_cod)
}

# Fallback: gli AHC non abbinati nella regione cercano un controllo non ancora
# usato nella stessa macro-area
with_fallback <- function(pw_main, covs) {
  rest <- d %>% filter((is_ahc == 1 & !codice %in% pw_main$codice_ahc) |
                         (is_ahc == 0 & !codice %in% pw_main$codice_ctrl))
  bind_rows(pw_main, wp2_optimal(rest, covs, CAL_05, exact = "macro_area"))
}

# WeightIt segnala una "degenerate solution" con tutti gli AHC anche quando il
# bilanciamento sulle covariate e' esatto: l'avviso viene silenziato e il
# bilanciamento e' verificato nei test (R/39_wp2_checks.R, V8)
ebal <- function(x, covs) {
  W <- withCallingHandlers(
    weightit(fml(covs, "regione"), data = x, method = "ebal", estimand = "ATT"),
    warning = function(w) if (grepl("degenerate", conditionMessage(w))) invokeRestart("muffleWarning"))
  wp2_pw_weights(W$weights, x)
}

designs <- list(
  list(id = "D01", gruppo = "principale", data = d,
       label = "Principale: optimal 1:1, regione esatta, caliper 0.5 DS, covariate M2",
       f = function() wp2_optimal(d, COVS_M2, CAL_05)),
  # Specificazione delle covariate
  list(id = "D02", gruppo = "covariate", data = d_sup,
       label = "Solo regione: tutti i controlli della regione, pesi uguali",
       f = function() all_in_region(d)),
  list(id = "D03", gruppo = "covariate", data = d,
       label = "M1: regione + posti letto",
       f = function() wp2_optimal(d, COVS_M1, CAL_05)),
  list(id = "D04", gruppo = "covariate", data = d,
       label = "M3: M2 + alta specialita', terapia intensiva, livello DEA",
       f = function() wp2_optimal(d, COVS_M3, CAL_05)),
  list(id = "D16", gruppo = "covariate", data = d,
       label = "M3 con livello DEA esatto (entro la regione)",
       f = function() wp2_optimal(d, COVS_M3, CAL_05, exact = "regione_dea")),
  # Metodo (covariate M2, AHC con supporto comune)
  list(id = "D05", gruppo = "metodo", data = d_sup,
       label = "Nearest neighbour 1:1 con reimmissione",
       f = function() wp2_pw_matchmatrix(matchit(fml(COVS_M2), data = d_sup, method = "nearest",
                                                 distance = "mahalanobis", exact = ~regione,
                                                 caliper = cal, std.caliper = FALSE,
                                                 replace = TRUE), d_sup)),
  list(id = "D06", gruppo = "metodo", data = d_sup,
       label = "Full matching ottimale",
       f = function() wp2_pw_subclass(matchit(fml(COVS_M2), data = d_sup, method = "full",
                                              distance = "mahalanobis", exact = ~regione,
                                              caliper = cal, std.caliper = FALSE,
                                              estimand = "ATT")$subclass, d_sup)),
  list(id = "D07", gruppo = "metodo", data = d_sup,
       label = "Coarsened exact matching (regione, posti letto, indicatori PNE)",
       f = function() {
         br <- seq(floor(min(d_sup$log_beds)), ceiling(max(d_sup$log_beds)) + CAL_05, by = CAL_05)
         m <- matchit(is_ahc ~ regione + log_beds + k_pne, data = d_sup, method = "cem",
                      estimand = "ATT", cutpoints = list(log_beds = br, k_pne = "q3"))
         wp2_pw_subclass(m$subclass, d_sup)
       }),
  list(id = "D08", gruppo = "metodo", data = d_sup,
       label = "Entropy balancing (regione e covariate M2)",
       f = function() ebal(d_sup, COVS_M2)),
  list(id = "D09", gruppo = "metodo", data = d_sup,
       label = "Genetic matching 1:1, criterio di bilanciamento (QQ massimo)",
       f = function() wp2_pw_matchmatrix(matchit(fml(COVS_M2), data = d_sup, method = "genetic",
                                                 distance = "mahalanobis", exact = ~regione,
                                                 caliper = cal, std.caliper = FALSE,
                                                 replace = FALSE, pop.size = 200,
                                                 fit.func = "qqmean.max"), d_sup)),
  # Supporto comune
  list(id = "D10", gruppo = "supporto", data = d,
       label = "Caliper 0.25 DS",
       f = function() wp2_optimal(d, COVS_M2, CAL_05 / 2)),
  list(id = "D11", gruppo = "supporto", data = d,
       label = "Nessun caliper: tutti gli AHC",
       f = function() wp2_optimal(d, COVS_M2, Inf)),
  list(id = "D12", gruppo = "supporto", data = d,
       label = "Fallback su macro-area per gli AHC senza controllo in regione",
       f = function() with_fallback(wp2_optimal(d, COVS_M2, CAL_05), COVS_M2)),
  list(id = "D13", gruppo = "supporto", data = d,
       label = "Entropy balancing su tutti gli AHC",
       f = function() ebal(d, COVS_M2)),
  # Pool di controllo
  list(id = "D14", gruppo = "pool", data = d_v5pool,
       label = "Pool con i controlli universitari, IRCCS, stessa azienda o privati (come V5)",
       f = function() wp2_optimal(d_v5pool, COVS_M2, CAL_05)),
  list(id = "D15", gruppo = "pool", data = d_nouniv,
       label = sprintf("Esclusi i controlli di aziende con almeno %d medici universitari", UNIV_SOGLIA),
       f = function() wp2_optimal(d_nouniv, COVS_M2, CAL_05))
)

for (k in seq_along(designs)) {
  t_design <- Sys.time()
  designs[[k]]$pw <- designs[[k]]$f()
  cat(sprintf("%s  %-80s AHC %2d  controlli %3d  (%.1f s)\n", designs[[k]]$id, designs[[k]]$label,
              n_distinct(designs[[k]]$pw$codice_ahc), n_distinct(designs[[k]]$pw$codice_ctrl),
              as.numeric(difftime(Sys.time(), t_design, units = "secs"))))
}

# -----------------------------------------------------------------------------
# Bilanciamento per disegno (covariate M3, le piu' ampie)
# -----------------------------------------------------------------------------
reg_of <- setNames(hosp$regione_cod, hosp$codice)
bal_designs <- bind_rows(lapply(designs, function(ds) {
  wt  <- wp2_unit_weights(ds$pw, ds$data)
  bal <- wp2_balance(ds$data, COVS_M3, wt)
  wp2_balance_summary(bal) %>%
    mutate(id = ds$id, gruppo = ds$gruppo, label = ds$label, .before = 1) %>%
    mutate(ahc_abbinati = n_distinct(ds$pw$codice_ahc),
           ahc_disponibili = sum(ds$data$is_ahc),
           controlli = n_distinct(ds$pw$codice_ctrl),
           controlli_ess = { w <- wt[ds$data$is_ahc == 0]; sum(w)^2 / sum(w^2) },
           quota_stessa_regione = sum(ds$pw$w * (reg_of[as.character(ds$pw$codice_ahc)] ==
                                                   reg_of[as.character(ds$pw$codice_ctrl)])) /
             n_distinct(ds$pw$codice_ahc))
}))
print(bal_designs %>% select(id, ahc_abbinati, controlli, controlli_ess, quota_stessa_regione,
                             max_abs_smd, max_vr, max_ks))
write.csv(bal_designs, file.path(OUT2, "balance_designs.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Disegno principale: coppie, bilanciamento, love plot, file per WP1
# -----------------------------------------------------------------------------
pw_main <- designs[[1]]$pw %>% arrange(codice_ahc) %>% mutate(subclass = row_number())
wt_main <- wp2_unit_weights(pw_main, d)
bal_main <- wp2_balance(d, COVS_M3, wt_main)
print(bal_main)
write.csv(bal_main, file.path(OUT2, "balance_main.csv"), row.names = FALSE)

pdf(file.path(OUT2, "loveplot_main.pdf"), width = 8, height = 4.5)
print(love.plot(bal.tab(d[, COVS_M3], treat = d$is_ahc, weights = wt_main, method = "weighting",
                        estimand = "ATT", s.d.denom = "treated", un = TRUE),
                stats = "mean.diffs", abs = TRUE, thresholds = c(m = 0.1),
                var.order = "unadjusted", colors = c("#E74C3C", "#2E86DE"),
                sample.names = c("All hospitals", "Matched"),
                title = "Covariate balance, main design (optimal 1:1, exact region)"))
dev.off()

keep_cols <- c("codice", "namehosp", "tipologia", "pubblico_privato", "regione_cod",
               "regione_nome", "macro_area", COVS_M3, "beds_tot", "n_wards", "anno_mds",
               "univ_medici")
matched_main <- bind_rows(
  pw_main %>% select(subclass, codice = codice_ahc) %>% mutate(is_ahc = 1L),
  pw_main %>% select(subclass, codice = codice_ctrl) %>% mutate(is_ahc = 0L)) %>%
  left_join(hosp %>% select(all_of(keep_cols)), by = "codice") %>%
  arrange(subclass, desc(is_ahc))
saveRDS(matched_main, file.path(OUT2, "matched_data_full.rds"))

pairs_main <- pw_main %>%
  left_join(hosp %>% select(codice_ahc = codice, ahc = namehosp, regione = regione_nome,
                            posti_letto_ahc = beds_tot, reparti_ahc = n_wards,
                            k_pne_ahc = k_pne), by = "codice_ahc") %>%
  left_join(hosp %>% select(codice_ctrl = codice, controllo = namehosp,
                            posti_letto_ctrl = beds_tot, reparti_ctrl = n_wards,
                            k_pne_ctrl = k_pne), by = "codice_ctrl") %>%
  select(subclass, regione, codice_ahc, ahc, codice_ctrl, controllo, distanza = dist,
         posti_letto_ahc, posti_letto_ctrl, reparti_ahc, reparti_ctrl, k_pne_ahc, k_pne_ctrl)
write.csv(pairs_main, file.path(OUT2, "matched_pairs_main.csv"), row.names = FALSE)
saveRDS(designs, file.path(OUT2, "designs.rds"))
cat("\nCoppie principali:", nrow(pw_main), "| AHC con supporto:", length(sup),
    "| AHC nel campione:", sum(d$is_ahc), "\n")
