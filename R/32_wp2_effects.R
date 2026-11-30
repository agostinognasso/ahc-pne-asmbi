# =============================================================================
# analysis_rev1 — WP2 Step 32: stime per disegno, sensibilita', AHC esclusi
# =============================================================================
# Stimatore comune a tutti i disegni (wp2_effect in lib_wp2.R): per ogni coppia
# AHC-controllo, differenza media degli z sugli indicatori applicabili a entrambi
# nella coppia-anno (almeno 5), media sugli anni; per AHC, media pesata sui suoi
# controlli; stima = media sugli AHC; SE cluster a due vie (AHC, controllo). Sulle
# coppie 1:1 coincide con la specificazione principale di WP1 (S01).
# Estimando descrittivo (D4): differenza tra AHC e ospedali pubblici non
# accademici comparabili; Rosenbaum Gamma ed E-value dicono quanto dovrebbe essere
# forte una differenza non osservata per annullare il risultato.
# Output: outputs/wp2/design_effects.csv, design_forest.pdf, bias_correction.csv,
#         robustness_main.csv, rosenbaum.csv, evalues.csv, excluded_ahc.csv
# =============================================================================

eff <- bind_rows(lapply(designs, function(ds) {
  bind_rows(wp2_effect(z_main, ds$pw)$summary %>% mutate(indicatori = "tutti"),
            wp2_effect(z_main, ds$pw, tipo_ind = "esito")$summary %>% mutate(indicatori = "esito")) %>%
    mutate(id = ds$id, gruppo = ds$gruppo, label = ds$label, .before = 1)
})) %>%
  left_join(bal_designs %>% select(id, ahc_abbinati, quota_stessa_regione, max_abs_smd, max_ks),
            by = "id")
cat("\n=== Stime per disegno ===\n")
print(eff %>% select(id, indicatori, n_ahc, n_ctrl, delta, ci_lo, ci_hi, p, p_wilcox), n = 40)
write.csv(eff, file.path(OUT2, "design_effects.csv"), row.names = FALSE)

p_forest2 <- eff %>%
  mutate(indicatori = factor(indicatori, c("tutti", "esito"),
                             c("All indicators (41)", "Outcome indicators (34)")),
         design = factor(paste(id, label), levels = rev(unique(paste(id, label))))) %>%
  ggplot(aes(x = delta, y = design, colour = gruppo)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.25, orientation = "y") +
  geom_point(size = 2) +
  facet_wrap(~ indicatori) +
  labs(title = "AHC - comparison hospital difference by matching design (95% CI)",
       subtitle = "Common-indicator composite, equal weights, K >= 5; positive = AHC better",
       x = "Difference in standardised composite", y = NULL, colour = NULL) +
  theme_minimal(base_size = 10) + theme(legend.position = "bottom")
ggsave(file.path(OUT2, "design_forest.pdf"), p_forest2, width = 12, height = 7)

# -----------------------------------------------------------------------------
# Disegno principale: correzione per lo sbilanciamento residuo e robustezza
# -----------------------------------------------------------------------------
# Correzione di Abadie e Imbens (2011): le pendenze della qualita' sulle
# covariate si stimano sui soli controlli, a livello di indicatore (z ~ X, effetti
# fissi indicatore x anno, cluster per ospedale); ogni differenza di coppia si
# corregge per beta'(X_AHC - X_controllo).
pw_d01 <- designs[[1]]$pw
ctrl_cov <- d %>% filter(is_ahc == 0) %>% select(codice, all_of(COVS_M3))
bias_corr <- bind_rows(lapply(list(tutti = NULL, esito = "esito"), function(tp) {
  e  <- wp2_effect(z_main, pw_d01, tipo_ind = tp)
  zc <- z_main %>% filter(is.null(tp) | tipo %in% tp) %>% inner_join(ctrl_cov, by = "codice")
  Xa <- as.matrix(hosp[match(e$pair$codice_ahc,  hosp$codice), COVS_M3])
  Xc <- as.matrix(hosp[match(e$pair$codice_ctrl, hosp$codice), COVS_M3])
  bind_rows(lapply(list(M2 = COVS_M2, M3 = COVS_M3), function(cs) {
    fb  <- feols(as.formula(paste("z ~", paste(cs, collapse = " + "), "| cod^anno")),
                 data = zc, cluster = ~codice)
    adj <- as.vector((Xa[, cs, drop = FALSE] - Xc[, cs, drop = FALSE]) %*% coef(fb)[cs])
    dbc <- e$pair$delta - adj
    tt  <- t.test(dbc)
    tibble(covariate = paste(cs, collapse = " + "), coppie = length(dbc),
           correzione_media = mean(adj), delta = mean(dbc),
           ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2], p = tt$p.value,
           pendenze_controlli = paste(sprintf("%s %+.3f", cs, coef(fb)[cs]), collapse = "; "))
  })) %>%
    mutate(indicatori = ifelse(is.null(tp), "tutti", tp),
           delta_non_corretto = e$summary$delta, .before = 1)
}))
cat("\n=== Correzione di Abadie-Imbens per lo sbilanciamento residuo (D01) ===\n")
print(bias_corr %>% select(-pendenze_controlli))
write.csv(bias_corr, file.path(OUT2, "bias_correction.csv"), row.names = FALSE)

# Robustezza a singole coppie: Hodges-Lehmann (pseudo-mediana del test dei ranghi
# con segno) e intervallo delle stime togliendo una coppia alla volta
robust_d01 <- bind_rows(lapply(list(tutti = NULL, esito = "esito"), function(tp) {
  x  <- wp2_effect(z_main, pw_d01, tipo_ind = tp)$ahc$d
  hl <- suppressWarnings(wilcox.test(x, conf.int = TRUE))
  loo <- sapply(seq_along(x), function(i) mean(x[-i]))
  tibble(indicatori = ifelse(is.null(tp), "tutti", tp), coppie = length(x), media = mean(x),
         hodges_lehmann = unname(hl$estimate), hl_ci_lo = hl$conf.int[1], hl_ci_hi = hl$conf.int[2],
         loo_min = min(loo), loo_max = max(loo), coppia_piu_influente = round(x[which.max(abs(x - mean(x)))], 3))
}))
cat("\n=== Robustezza del disegno principale ===\n")
print(robust_d01)
write.csv(robust_d01, file.path(OUT2, "robustness_main.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Sensibilita' al confondimento non osservato (D01)
# -----------------------------------------------------------------------------
GAMMAS <- c(1, 1.1, 1.2, 1.3, 1.5, 1.75, 2, 2.5, 3)
rosen <- bind_rows(lapply(list(tutti = NULL, esito = "esito"), function(tp) {
  e <- wp2_effect(z_main, pw_d01, tipo_ind = tp)
  tibble(indicatori = ifelse(is.null(tp), "tutti", tp), coppie = nrow(e$ahc),
         delta = e$summary$delta, gamma = GAMMAS,
         p_max_unilaterale = wp2_rosenbaum(e$ahc$d, GAMMAS),
         gamma_critico = wp2_gamma_crit(e$ahc$d))
}))
cat("\n=== Rosenbaum: p massimo (unilaterale) del test di Wilcoxon sotto Gamma ===\n")
print(rosen %>% tidyr::pivot_wider(id_cols = c(indicatori, coppie, delta, gamma_critico),
                                   names_from = gamma, values_from = p_max_unilaterale,
                                   names_prefix = "G="))
write.csv(rosen, file.path(OUT2, "rosenbaum.csv"), row.names = FALSE)

evals <- bind_rows(lapply(c("tutti", "esito"), function(tp) {
  s <- eff %>% filter(id == "D01", indicatori == tp)
  ev <- EValue::evalues.MD(est = s$delta, se = s$se)
  tibble(indicatori = tp, delta = s$delta, se = s$se,
         rr_approssimato = ev["RR", "point"],
         evalue_stima = ev["E-values", "point"],
         evalue_limite_ic = suppressWarnings(max(ev["E-values", c("lower", "upper")], na.rm = TRUE)))
}))
cat("\n=== E-value (differenza standardizzata -> RR approssimato, VanderWeele e Ding 2017) ===\n")
print(evals)
write.csv(evals, file.path(OUT2, "evalues.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# AHC esclusi dal confronto principale, descritti a parte
# -----------------------------------------------------------------------------
# Confronto di riferimento: ogni AHC contro tutti i controlli puliti della sua
# regione, pesi uguali, stesso stimatore
pw_reg_all <- inner_join(d %>% filter(is_ahc == 1) %>% select(codice_ahc = codice, regione_cod),
                         d %>% filter(is_ahc == 0) %>% select(codice_ctrl = codice, regione_cod),
                         by = "regione_cod", relationship = "many-to-many") %>%
  group_by(codice_ahc) %>% mutate(w = 1 / n()) %>% ungroup() %>% select(-regione_cod)
e_reg   <- wp2_effect(z_main, pw_reg_all)
e_d01   <- wp2_effect(z_main, pw_d01)
excluded <- hosp %>%
  filter(is_ahc == 1) %>%
  mutate(motivo = case_when(
    !in_pool                          ~ motivo_escluso,
    !codice %in% sup                  ~ "nessun controllo entro caliper nella regione",
    !codice %in% e_d01$ahc$codice_ahc ~ "abbinato, ma meno di 5 indicatori in comune in ogni anno",
    TRUE                              ~ NA_character_)) %>%
  filter(!is.na(motivo)) %>%
  left_join(support %>% select(codice, max_posti_letto_regione, entro_caliper_macro), by = "codice") %>%
  left_join(e_reg$ahc %>% select(codice = codice_ahc, delta_vs_regione = d,
                                 controlli_confrontabili = n_ctrl), by = "codice") %>%
  select(codice, namehosp, regione_nome, tipologia, motivo, posti_letto = beds_tot,
         max_posti_letto_regione, k_pne, delta_vs_regione, controlli_confrontabili)
cat("\n=== AHC esclusi dal confronto principale ===\n")
print(excluded)
write.csv(excluded, file.path(OUT2, "excluded_ahc.csv"), row.names = FALSE)
