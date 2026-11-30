# =============================================================================
# analysis_rev1 — D5 (d) Step 42: stime del modello multilivello
# =============================================================================
# Modello: d_pti = differenza AHC - controllo sul logit standardizzato
# dell'indicatore i, coppia p, anno t, con varianza campionaria nota v_pti;
# indicatori a effetti fissi (somma zero); effetti casuali coppia, coppia x
# indicatore (costante + AR(1) in tempo continuo, D7), coppia x anno, cella.
# Estimando principale: media delle differenze per indicatore con i pesi del
# composito di WP1-WP2 (stesso estimando, stimato pesando le celle per la loro
# precisione). Campione principale: le celle del composito di WP2 (DM, coppie-anno
# con almeno 5 indicatori comuni); esiti e processi sono sottoinsiemi di DM; tutte
# le celle comuni (DA) solo come estensione (E07). Stima: REML a blocchi per coppia
# (mlm_reml); le specificazioni X servono solo a validarla (metafor::rma.mv, lme4).
# Inferenza: t con gradi di liberta' coppie - 1; controlli con SE robusto per
# coppia (CR1) e wild cluster bootstrap.
# Output: outputs/mlm/mlm_estimates.csv, mlm_bridge.csv, mlm_variance.csv,
#         mlm_years.csv, mlm_periods.csv, mlm_years.pdf, mlm_designs.csv,
#         mlm_indicators.csv, mlm_indicators.pdf, mlm_influence.csv, mlm_robust.csv
# =============================================================================

t_mlm <- Sys.time()

# -----------------------------------------------------------------------------
# Stime (in parallelo; con mlm_reml pochi secondi a stima, circa 2 minuti per la
# validazione con rma.mv della struttura CS sulla principale)
# -----------------------------------------------------------------------------
spec <- function(label, D, ..., fun = "mlm_reml") list(label = label, fun = fun, args = list(D = D, ...))
specs <- list(
  E01 = spec("Principale: celle del composito di WP2, pesate per la precisione", DM),
  E02 = spec("Media pooled pesata per la precisione (senza effetti per indicatore)", DM, ind_fe = FALSE),
  E03 = spec("Non pesato (stessa struttura, senza varianze note)", DM, weighted = FALSE),
  E04 = spec("Scala log odds ratio (non standardizzata)", DM, yvar = "d_lor", vvar = "v_lor"),
  E05 = spec("Solo indicatori di esito", DM[tipo == "esito"]),
  E06 = spec("Solo indicatori di processo", DM[tipo == "processo"]),
  E07 = spec("Estensione: tutte le celle comuni, anche nelle coppie-anno con meno di 5 indicatori", DA),
  E08 = spec("Profilo per anno", DM, time = "anno"),
  E09 = spec("Trend lineare", DM, time = "trend"))
for (k in seq_along(MLM_DESIGNS))
  specs[[sprintf("E%02d", 9 + k)]] <- spec(paste("Disegno", MLM_DESIGNS[k]), pc_designs[[k]])
# Struttura CS (D5 (d), prima di D7) e validazione di mlm_reml
specs$C01 <- spec("Struttura CS: coppia x indicatore costante (senza componente AR)", DM, persist = "cs")
specs$X01 <- spec("Validazione ML4: rma.mv, struttura CS, principale", DM, persist = "cs", blup = TRUE, fun = "mlm_rma")
specs$X06 <- spec("Validazione ML4: rma.mv, costante + AR, processi", DM[tipo == "processo"], fun = "mlm_rma")
specs$X16 <- spec("Controllo ML7: processi, struttura CS, senza varianze note", DM[tipo == "processo"],
                  weighted = FALSE, persist = "cs")

fits <- mlm_run_specs(specs, cores = min(9L, length(specs), max(1L, detectCores() - 4L)))
names(fits) <- names(specs)
err <- sapply(fits, function(f) !is.null(f$errore))
if (any(err)) stop("Stime non riuscite: ", paste(names(fits)[err], sapply(fits[err], `[[`, "errore"), collapse = "; "))
nconv <- names(fits)[sapply(fits, function(f) !is.null(f$convergence) && f$convergence != 0)]
if (length(nconv)) warning("REML a blocchi senza convergenza: ", paste(nconv, collapse = ", "))
cat(sprintf("\nStime REML: %d in %.1f minuti (tempo per stima: %s s)\n", length(fits),
            as.numeric(difftime(Sys.time(), t_mlm, units = "mins")),
            paste(round(sapply(fits, `[[`, "secondi")), collapse = ", ")))

f01 <- fits$E01

# -----------------------------------------------------------------------------
# Tabella delle stime
# -----------------------------------------------------------------------------
data_of <- list(E01 = DM, E02 = DM, E03 = DM, E04 = DM, E05 = DM[tipo == "esito"],
                E06 = DM[tipo == "processo"], E07 = DA)
est <- bind_rows(lapply(names(data_of), function(k)
  mlm_estimands(fits[[k]], data_of[[k]]) %>% mutate(id = k, specificazione = specs[[k]]$label, .before = 1)))
cat("\n=== Stime del modello multilivello ===\n")
print(est %>% select(id, estimando, stima, ci_lo, ci_hi, p, coppie, celle), n = 30)
write.csv(est, file.path(OUTM, "mlm_estimates.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Inferenza robusta: SE per coppia (CR1) e wild cluster bootstrap (componenti fissate)
# -----------------------------------------------------------------------------
gls_of <- function(k, D, yvar = "d", vvar = "v") {
  f <- fits[[k]]
  mlm_gls(D, mlm_X(D, f$ind_fe, f$time), D[[yvar]], D[[vvar]], f$sigma2)
}
g01 <- gls_of("E01", DM)
g05 <- gls_of("E05", DM[tipo == "esito"])
g06 <- gls_of("E06", DM[tipo == "processo"])
g09 <- gls_of("E09", DM)
L01 <- mlm_L(f01, DM, mlm_omega(DM))
L05 <- mlm_L(fits$E05, DM[tipo == "esito"], mlm_omega(DM[tipo == "esito"]))
L06 <- mlm_L(fits$E06, DM[tipo == "processo"], mlm_omega(DM[tipo == "processo"]))
L09 <- setNames(as.numeric(names(fits$E09$coef) == "trend"), names(fits$E09$coef))
robust <- bind_rows(lapply(list(
  list("E01", "pesi del composito", g01, L01, f01),
  list("E01", "indicatori a pesi uguali", g01, mlm_L(f01, DM), f01),
  list("E05", "pesi del composito (esiti)", g05, L05, fits$E05),
  list("E06", "pesi del composito (processi)", g06, L06, fits$E06),
  list("E09", "trend annuo", g09, L09, fits$E09)), function(a) {
    w <- mlm_wild(a[[3]], a[[4]], B = 9999)
    se_mod <- sqrt(drop(t(a[[4]]) %*% a[[5]]$vcov %*% a[[4]]))
    tibble(id = a[[1]], parametro = a[[2]], stima = sum(a[[4]] * a[[5]]$coef), se_modello = se_mod,
           se_cr1 = w$se_cr1, rapporto_se = w$se_cr1 / se_mod,
           p_modello = 2 * pt(-abs(sum(a[[4]] * a[[5]]$coef) / se_mod), a[[5]]$G - 1),
           p_cr1 = 2 * pt(-abs(w$t), a[[5]]$G - 1), p_wild = w$p, B = w$B)
  }))
cat("\n=== Inferenza: SE del modello, SE robusto CR1, wild cluster bootstrap (pesi di Webb) ===\n")
print(robust)
write.csv(robust, file.path(OUTM, "mlm_robust.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Ponte dal composito di WP2 al modello (scala, stimatore, pesi), poi l'estensione
# -----------------------------------------------------------------------------
comp_sens <- read.csv(file.path(OUT2, "composite", "paired_sensitivity.csv"))
comp_row <- function(id) comp_sens %>% filter(id == !!id) %>%
  transmute(stima = delta, ci_lo, ci_hi, p = p_t, coppie = n_pairs)
est_row <- function(k) est %>% filter(id == k, estimando == "pesi del composito") %>%
  select(stima, ci_lo, ci_hi, p, coppie)
bridge <- bind_rows(
  comp_row("S01") %>% mutate(passo = "1. Composito di WP2 (tassi grezzi standardizzati, K >= 5)"),
  comp_row("S08") %>% mutate(passo = "2. Stesso composito sui logit standardizzati"),
  est_row("E03")  %>% mutate(passo = "3. Modello non pesato, stesse celle e pesi del composito"),
  est_row("E01")  %>% mutate(passo = "4. Modello pesato per la precisione, stesse celle (principale)"),
  est_row("E07")  %>% mutate(passo = "5. Estensione: modello pesato, tutte le celle comuni")) %>%
  select(passo, everything())
cat("\n=== Dal composito di WP2 al modello multilivello ===\n")
print(bridge)
write.csv(bridge, file.path(OUTM, "mlm_bridge.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Scomposizione della varianza
# -----------------------------------------------------------------------------
variance <- bind_rows(
  mlm_variance(f01, DM$v) %>% mutate(modello = "E01 tutti gli indicatori", .before = 1),
  mlm_variance(fits$E05, DM[tipo == "esito"]$v) %>% mutate(modello = "E05 esiti", .before = 1),
  mlm_variance(fits$E06, DM[tipo == "processo"]$v) %>% mutate(modello = "E06 processi", .before = 1))
cat("\n=== Scomposizione della varianza delle differenze ===\n")
print(variance, n = 20)
write.csv(variance, file.path(OUTM, "mlm_variance.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Tempo: profilo per anno, periodi, trend
# -----------------------------------------------------------------------------
f08  <- fits$E08
om01 <- mlm_omega(DM)
anni <- sort(unique(DM$anno))
years <- bind_rows(lapply(anni, function(a)
  mlm_contrast(f08, mlm_L(f08, DM, om01, base = paste0("anno_", a))) %>% mutate(anno = a, .before = 1))) %>%
  left_join(DM[, .(coppie = uniqueN(pid), celle = .N), by = anno], by = "anno")
per_w <- function(a1, a0) {
  L <- setNames(rep(0, length(f08$coef)), names(f08$coef))
  L[paste0("anno_", a1)] <- 1 / length(a1)
  L[paste0("anno_", a0)] <- -1 / length(a0)
  L
}
periods <- bind_rows(
  mlm_contrast(f08, per_w(2020:2021, 2015:2019)) %>% mutate(contrasto = "2020-21 meno 2015-19"),
  mlm_contrast(f08, per_w(2022:2024, 2015:2019)) %>% mutate(contrasto = "2022-24 meno 2015-19"),
  mlm_contrast(fits$E09, L09) %>% mutate(contrasto = "trend annuo")) %>%
  select(contrasto, everything())
wald_y <- mlm_wald_years(f08)
cat("\n=== Profilo per anno (pesi del composito) ===\n"); print(years)
cat("\nOmogeneita' tra anni: Wald =", round(wald_y$wald, 2), "su", wald_y$gdl, "gdl, p (F) =",
    signif(wald_y$p_F, 3), "\n")
print(periods)
write.csv(years, file.path(OUTM, "mlm_years.csv"), row.names = FALSE)
write.csv(bind_rows(periods, tibble(contrasto = "omogeneita' tra anni (F)", stima = wald_y$F, p = wald_y$p_F)),
          file.path(OUTM, "mlm_periods.csv"), row.names = FALSE)
p_years <- ggplot(years, aes(x = anno, y = stima)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_errorbar(aes(ymin = ci_lo, ymax = ci_hi), width = 0.2, colour = "#2E86DE") +
  geom_point(size = 2, colour = "#2E86DE") +
  scale_x_continuous(breaks = anni) +
  labs(title = "AHC - matched control difference by year, precision-weighted multilevel model",
       subtitle = sprintf("Composite weights; 95%% CI. Homogeneity across years: F(%d, %d) = %.2f, p = %.3f",
                          wald_y$gdl, f08$G - 1, wald_y$F, wald_y$p_F),
       x = NULL, y = "Difference (standardised logit)") +
  theme_minimal(base_size = 10)
ggsave(file.path(OUTM, "mlm_years.pdf"), p_years, width = 8, height = 4.5)

# -----------------------------------------------------------------------------
# Disegni di WP2 (stesso modello e stesso estimando, sulle celle del composito)
# -----------------------------------------------------------------------------
des_lab  <- setNames(sapply(designs, `[[`, "label"), sapply(designs, `[[`, "id"))
des_data <- c(list(D01 = DM), pc_designs)
des_mlm <- bind_rows(
  est %>% filter(id == "E01", estimando == "pesi del composito") %>% mutate(disegno = "D01"),
  bind_rows(lapply(seq_along(MLM_DESIGNS), function(k) {
    id <- sprintf("E%02d", 9 + k)
    mlm_estimands(fits[[id]], pc_designs[[k]]) %>% filter(estimando == "pesi del composito") %>%
      mutate(id = id, disegno = MLM_DESIGNS[k])
  }))) %>%
  mutate(descrizione = unname(des_lab[disegno]),
         coppie_anno = sapply(des_data[disegno], function(D) uniqueN(D$pair_anno))) %>%
  select(id, disegno, descrizione, stima, ci_lo, ci_hi, p, coppie, coppie_anno, celle)
cat("\n=== Disegni di WP2 ===\n"); print(des_mlm)
write.csv(des_mlm, file.path(OUTM, "mlm_designs.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Differenze per indicatore (E01)
# -----------------------------------------------------------------------------
ind_eff <- mlm_indicator_effects(f01, DM) %>%
  left_join(meta %>% select(cod, domain, tipo, descrizione), by = "cod") %>%
  arrange(stima)
write.csv(ind_eff, file.path(OUTM, "mlm_indicators.csv"), row.names = FALSE)
p_ind <- ind_eff %>%
  mutate(lab = factor(paste0(cod, " ", substr(descrizione, 1, 45)), levels = paste0(cod, " ", substr(descrizione, 1, 45)))) %>%
  ggplot(aes(x = stima, y = lab, colour = tipo)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.3, orientation = "y") +
  geom_point(aes(size = omega)) +
  scale_size_area(max_size = 3, guide = "none") +
  labs(title = "AHC - matched control difference by indicator (95% CI)",
       subtitle = "Precision-weighted multilevel model; point size = weight in the composite",
       x = "Difference (standardised logit); positive = AHC better", y = NULL, colour = NULL) +
  theme_minimal(base_size = 8) + theme(legend.position = "bottom")
ggsave(file.path(OUTM, "mlm_indicators.pdf"), p_ind, width = 9, height = 9)

# -----------------------------------------------------------------------------
# Influenza: una coppia alla volta, cella Vanvitelli 2015 (indicatore 204)
# -----------------------------------------------------------------------------
loo <- mlm_loo(DM, "d", DM$v, f01$sigma2)
r_v  <- which(DM$codice_ahc == 15090801 & DM$cod == 204 & DM$anno == 2015)
stopifnot(length(r_v) == 1)
# peso di ogni cella nel composito, a meno della costante 1 / coppie: 1 / (K_pt x anni della coppia)
w_comp <- DM[, .(pid, anno)][, K := .N, by = .(pid, anno)][, n_anni := uniqueN(anno), by = pid][, 1 / (K * n_anni)]
cL01 <- abs(drop(g01$C %*% L01))
D_nv <- DM[-r_v]
g_nv <- mlm_gls(D_nv, mlm_X(D_nv), D_nv$d, D_nv$v, f01$sigma2)
influence <- tibble(
  misura = c("stima principale", "senza una coppia alla volta: minimo", "senza una coppia alla volta: massimo",
             "cella Vanvitelli 2015: differenza d", "cella Vanvitelli 2015: varianza campionaria v",
             "cella Vanvitelli 2015: peso nel composito / cella mediana",
             "cella Vanvitelli 2015: peso nel modello / cella mediana",
             "stima senza la cella Vanvitelli 2015"),
  valore = c(sum(L01 * f01$coef), min(loo), max(loo), DM$d[r_v], DM$v[r_v],
             w_comp[r_v] / median(w_comp), cL01[r_v] / median(cL01),
             sum(mlm_L(g_nv, D_nv, mlm_omega(D_nv)) * g_nv$beta)))
cat("\n=== Influenza ===\n"); print(influence)
write.csv(influence, file.path(OUTM, "mlm_influence.csv"), row.names = FALSE)

cat(sprintf("\nD5 (d): %.1f minuti\n", as.numeric(difftime(Sys.time(), t_mlm, units = "mins"))))
