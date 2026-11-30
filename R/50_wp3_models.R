# =============================================================================
# analysis_rev1 — WP3 Step 50: dinamica nel tempo con il modello multilivello
# =============================================================================
# Con D6 = A e D7 (24/09/2026) WP3 usa il modello multilivello sulle celle
# principali (DM), con la componente coppia x indicatore costante + AR(1). Profilo
# per anno (E08), contrasti di periodo, trend (E09) e scomposizione della varianza
# sono stimati in R/42_mlm_models.R. Qui:
#   T1 confronto delle strutture temporali: CS, solo AR (CAR), costante + AR;
#   T2 pendenze casuali per coppia: test LR, DS delle pendenze, BLUP delle traiettorie;
#   T3 convergenza: DS tra coppie per anno implicata dal modello di T2;
#   T4 COVID sul set fisso (indicatori presenti in tutti gli anni del riferimento);
#   T5 sensibilita' di omogeneita' tra anni, contrasti di periodo e trend;
#   T6 famiglia di test dichiarata prima delle stime, p aggiustati con Holm;
#   T7 differenza minima rilevabile (potenza 80%).
# Output: outputs/wp3/wp3_structures.csv, wp3_slopes.csv, wp3_blup.csv,
#         wp3_trajectories.pdf, wp3_convergence.csv, wp3_sensitivity.csv,
#         wp3_sensitivity.pdf, wp3_fixedset_years.csv, wp3_loo_trend.csv,
#         wp3_family.csv, wp3_mdd.csv
# =============================================================================

OUT3 <- file.path(OUT, "wp3")
dir.create(OUT3, showWarnings = FALSE)
t_wp3 <- Sys.time()

# -----------------------------------------------------------------------------
# Campioni delle sensibilita'
# -----------------------------------------------------------------------------
n_anni   <- uniqueN(cells$anno)
fix_set  <- cells[ref == TRUE, .(anni = uniqueN(anno)), by = cod][anni == n_anni, sort(cod)]
DM37     <- DM[cod %in% fix_set]
complete <- DM[, .(anni = uniqueN(anno)), by = pid][anni == n_anni, pid]
sens_data <- list(
  S1 = list(lab = "Solo esiti", D = DM[tipo == "esito"]),
  S2 = list(lab = sprintf("Set fisso: %d indicatori presenti in tutti gli anni", length(fix_set)), D = DM37),
  S3 = list(lab = sprintf("Le %d coppie con tutti i %d anni", length(complete), n_anni), D = DM[pid %in% complete]),
  S4 = list(lab = "Esclusi il 2020 e il 2021", D = DM[!anno %in% 2020:2021]),
  S5 = list(lab = "Disegno D04 (M3)", D = pc_designs$D04),
  S6 = list(lab = "Disegno D16 (DEA esatto)", D = pc_designs$D16),
  S7 = list(lab = "Tutte le celle comuni (estensione)", D = DA),
  S8 = list(lab = "Non pesato", D = DM, weighted = FALSE))

# -----------------------------------------------------------------------------
# Stime (REML a blocchi, in parallelo)
# -----------------------------------------------------------------------------
specs3 <- list(
  T1 = spec("Struttura CAR: coppia x indicatore solo AR(1)", DM, persist = "car"),
  T2 = spec("Trend con pendenze casuali per coppia", DM, time = "trend", slopes = TRUE))
for (k in names(sens_data)) {
  s <- sens_data[[k]]
  w <- if (isFALSE(s$weighted)) list(weighted = FALSE) else list()
  specs3[[paste0(k, "_anno")]]  <- do.call(spec, c(list(paste(s$lab, "- profilo per anno"), s$D, time = "anno"), w))
  specs3[[paste0(k, "_trend")]] <- do.call(spec, c(list(paste(s$lab, "- trend"), s$D, time = "trend"), w))
}
fits3 <- mlm_run_specs(specs3, cores = min(9L, length(specs3), max(1L, detectCores() - 4L)))
names(fits3) <- names(specs3)
err3 <- sapply(fits3, function(f) !is.null(f$errore))
if (any(err3)) stop("Stime WP3 non riuscite: ", paste(names(fits3)[err3], sapply(fits3[err3], `[[`, "errore"), collapse = "; "))
cat(sprintf("\nStime REML di WP3: %d in %.1f minuti (tempo per stima: %s s)\n", length(fits3),
            as.numeric(difftime(Sys.time(), t_wp3, units = "mins")),
            paste(round(sapply(fits3, `[[`, "secondi")), collapse = ", ")))

om_dm <- mlm_omega(DM)

# -----------------------------------------------------------------------------
# T1 Strutture temporali della componente coppia x indicatore
# -----------------------------------------------------------------------------
struct_row <- function(lab, f) {
  e <- mlm_contrast(f, mlm_L(f, DM, om_dm))
  tibble(struttura = lab, parametri = f$npar, logLik = f$logLik,
         phi = if (f$persist == "cs") NA_real_ else f$sigma2[["phi"]],
         stima = e$stima, se = e$se, ci_lo = e$ci_lo, ci_hi = e$ci_hi, p = e$p)
}
structures <- bind_rows(
  struct_row("CS: costante (D5 (d))", fits$C01),
  struct_row("CAR: solo AR(1)", fits3$T1),
  struct_row("Costante + AR(1) (D7, principale)", f01)) %>%
  mutate(AIC = -2 * logLik + 2 * parametri, delta_AIC = AIC - min(AIC), .after = logLik)
cat("\n=== T1 Strutture temporali della componente coppia x indicatore ===\n"); print(structures)
write.csv(structures, file.path(OUT3, "wp3_structures.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# T2 Pendenze casuali per coppia; T3 convergenza
# -----------------------------------------------------------------------------
# Test della varianza delle pendenze (con la covarianza intercetta-pendenza):
# LR tra modelli REML con gli stessi effetti fissi, mistura 50:50 di chi2(1) e chi2(2)
f2  <- fits3$T2; f9 <- fits$E09
lr2 <- max(0, 2 * (f2$logLik - f9$logLik))
p2  <- 0.5 * pchisq(lr2, 1, lower.tail = FALSE) + 0.5 * pchisq(lr2, 2, lower.tail = FALSE)
cp2 <- f2$sigma2
corr_of <- function(v_int, cov, v_sl) if (v_sl > 1e-10 && v_int > 1e-10) cov / sqrt(v_int * v_sl) else NA_real_
slopes_tab <- tibble(
  logLik_senza_pendenze = f9$logLik, logLik_con_pendenze = f2$logLik, lr = lr2, p_mistura = p2,
  ds_intercetta = sqrt(cp2[["pair"]]), ds_pendenza = sqrt(cp2[["slope"]]),
  corr_intercetta_pendenza = corr_of(cp2[["pair"]], cp2[["cov_ps"]], cp2[["slope"]]),
  trend = f2$coef[["trend"]], se_trend = sqrt(f2$vcov["trend", "trend"]),
  trend_senza_pendenze = f9$coef[["trend"]], se_trend_senza_pendenze = sqrt(f9$vcov["trend", "trend"]))
cat("\n=== T2 Pendenze casuali per coppia ===\n"); print(as.data.frame(slopes_tab))
write.csv(slopes_tab, file.path(OUT3, "wp3_slopes.csv"), row.names = FALSE)

# BLUP delle traiettorie: livello con i pesi del composito, trend medio, effetti di coppia
blup <- merge(mlm_blup_pair(DM, f2), unique(DM[, .(pid, codice_ahc, codice_ctrl)]), by = "pid")
write.csv(blup, file.path(OUT3, "wp3_blup.csv"), row.names = FALSE)
lvl  <- sum(mlm_L(f2, DM, om_dm) * f2$coef)          # differenza media a T_CENTER
b_tr <- f2$coef[["trend"]]
traj <- blup[, .(anno = anni), by = .(pid, intercetta, pendenza)][
  , stima := lvl + intercetta + (b_tr + pendenza) * (anno - T_CENTER)]
p_traj <- ggplot(traj, aes(x = anno, y = stima, group = pid)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_line(colour = "grey65", linewidth = 0.4) +
  geom_line(data = data.table(anno = anni, stima = lvl + b_tr * (anni - T_CENTER)), aes(group = NULL),
            colour = "#2E86DE", linewidth = 1) +
  scale_x_continuous(breaks = anni) +
  labs(title = "AHC - matched control difference by pair: model-based trajectories (BLUP)",
       subtitle = sprintf("Random intercept and slope by pair; blue = average. Slope SD %.3f/year, LR test p = %.2f",
                          sqrt(cp2[["slope"]]), p2),
       x = NULL, y = "Difference (standardised logit, composite weights)") +
  theme_minimal(base_size = 10)
ggsave(file.path(OUT3, "wp3_trajectories.pdf"), p_traj, width = 8, height = 4.5)

# DS tra coppie per anno implicata dal modello di T2 (convergenza se diminuisce);
# correlazione intercetta-pendenza con il tempo centrato sul primo anno
conv <- tibble(anno = anni,
               ds_tra_coppie = sqrt(pmax(0, cp2[["pair"]] + 2 * cp2[["cov_ps"]] * (anni - T_CENTER) +
                                            cp2[["slope"]] * (anni - T_CENTER)^2 + cp2[["pair_year"]])))
t0c    <- min(anni) - T_CENTER
corr_0 <- corr_of(cp2[["pair"]] + 2 * cp2[["cov_ps"]] * t0c + cp2[["slope"]] * t0c^2,
                  cp2[["cov_ps"]] + cp2[["slope"]] * t0c, cp2[["slope"]])
cat("\n=== T3 DS tra coppie per anno (modello con pendenze casuali) ===\n"); print(conv)
cat("Correlazione intercetta-pendenza con il tempo centrato sul", min(anni), ":", round(corr_0, 3), "\n")
write.csv(conv %>% mutate(corr_intercetta_pendenza_primo_anno = corr_0),
          file.path(OUT3, "wp3_convergence.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# T4-T5 Omogeneita', contrasti di periodo e trend: principale e sensibilita'
# -----------------------------------------------------------------------------
per_L <- function(f, a1, a0) {
  nm <- names(f$coef); c1 <- paste0("anno_", a1); c0 <- paste0("anno_", a0)
  if (!all(c(c1, c0) %in% nm)) return(NULL)
  L <- setNames(rep(0, length(nm)), nm)
  L[c1] <- 1 / length(c1); L[c0] <- -1 / length(c0)
  L
}
trend_L <- function(f) setNames(as.numeric(names(f$coef) == "trend"), names(f$coef))
gls_fit <- function(f, D) mlm_gls(D, mlm_X(D, f$ind_fe, f$time), D[[f$yvar]],
                                  if (f$weighted) D[[f$vvar]] else rep(0, nrow(D)), f$sigma2)
test_row <- function(f, g, L, what) {
  if (is.null(L)) return(tibble(parametro = what))
  mlm_contrast(f, L) %>% mutate(parametro = what, .before = 1) %>%
    mutate(se_cr1 = mlm_se_cr1(g, L[colnames(g$X)]), p_wild = mlm_wild(g, L, B = 9999)$p)
}
time_summary <- function(id, lab, fa, ft, D) {
  ga <- gls_fit(fa, D); gt <- gls_fit(ft, D)
  wy <- mlm_wald_years(fa)
  bind_rows(
    tibble(parametro = "omogeneita' tra anni (F)", stima = wy$F, p = wy$p_F, gdl = wy$gdl),
    test_row(fa, ga, per_L(fa, 2020:2021, 2015:2019), "2020-21 meno 2015-19"),
    test_row(fa, ga, per_L(fa, 2022:2024, 2015:2019), "2022-24 meno 2015-19"),
    test_row(ft, gt, trend_L(ft), "trend annuo")) %>%
    mutate(id = id, analisi = lab, coppie = ft$G, celle = ft$n, .before = 1)
}
sens_tab <- bind_rows(
  time_summary("S0", "Principale", fits$E08, fits$E09, DM),
  bind_rows(lapply(names(sens_data), function(k)
    time_summary(k, sens_data[[k]]$lab, fits3[[paste0(k, "_anno")]], fits3[[paste0(k, "_trend")]], sens_data[[k]]$D))))
cat("\n=== T4-T5 Omogeneita', contrasti di periodo e trend ===\n")
print(sens_tab %>% select(id, parametro, stima, ci_lo, ci_hi, p, p_wild), n = 50)
write.csv(sens_tab, file.path(OUT3, "wp3_sensitivity.csv"), row.names = FALSE)

# Trend senza una coppia alla volta (componenti fissate)
loo_tr <- mlm_loo(DM, "d", DM$v, f9$sigma2, time = "trend", stat = function(g, Dk) g$beta[["trend"]])
loo_trend <- tibble(pid = sort(unique(DM$pid)), trend_senza_coppia = loo_tr)
write.csv(loo_trend, file.path(OUT3, "wp3_loo_trend.csv"), row.names = FALSE)
cat("\nTrend senza una coppia alla volta: da", round(min(loo_tr), 4), "a", round(max(loo_tr), 4), "\n")

# Profilo per anno: principale e set fisso
year_prof <- function(f, D) {
  om <- mlm_omega(D)
  bind_rows(lapply(sort(unique(D$anno)), function(a)
    mlm_contrast(f, mlm_L(f, D, om, base = paste0("anno_", a))) %>% mutate(anno = a, .before = 1)))
}
fixed_years <- year_prof(fits$E08, DM) %>% select(anno, principale = stima) %>%
  left_join(year_prof(fits3$S2_anno, DM37) %>% select(anno, set_fisso = stima, ci_lo, ci_hi, p), by = "anno")
write.csv(fixed_years, file.path(OUT3, "wp3_fixedset_years.csv"), row.names = FALSE)

p_sens <- sens_tab %>% filter(parametro != "omogeneita' tra anni (F)", !is.na(stima)) %>%
  mutate(analisi = factor(paste(id, analisi), levels = rev(unique(paste(id, analisi))))) %>%
  ggplot(aes(x = stima, y = analisi)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.3, orientation = "y", colour = "#2E86DE") +
  geom_point(colour = "#2E86DE") +
  facet_wrap(~ parametro, scales = "free_x") +
  labs(title = "Change over time of the AHC - matched control difference: sensitivity analyses",
       subtitle = "Multilevel model, composite weights; 95% CI", x = "Estimate (standardised logit)", y = NULL) +
  theme_minimal(base_size = 9)
ggsave(file.path(OUT3, "wp3_sensitivity.pdf"), p_sens, width = 11, height = 5)

# -----------------------------------------------------------------------------
# T6 Famiglia di test (dichiarata nel piano del 23/09/2026 prima delle stime)
# -----------------------------------------------------------------------------
# Primario: omogeneita' tra anni su tutti gli indicatori (F del modello). Secondari,
# con Holm: trend e i due contrasti di periodo (p del wild bootstrap), varianza delle
# pendenze di coppia (LR), e trend e contrasti sugli esiti.
s_rows <- function(k, pref) sens_tab %>% filter(id == k, parametro != "omogeneita' tra anni (F)") %>%
  transmute(test = paste0(pref, parametro), stima, p = p_wild)
family <- bind_rows(
  sens_tab %>% filter(id == "S0", parametro == "omogeneita' tra anni (F)") %>%
    transmute(ruolo = "primario", test = "Tutti gli indicatori: omogeneita' tra anni (F)", stima, p, p_holm = p),
  bind_rows(s_rows("S0", "Tutti gli indicatori: "),
            tibble(test = "Tutti gli indicatori: varianza delle pendenze di coppia (LR)", stima = lr2, p = p2),
            s_rows("S1", "Esiti: ")) %>%
    mutate(ruolo = "secondario", p_holm = p.adjust(p, "holm"), .before = 1))
cat("\n=== T6 Famiglia di test ===\n"); print(family)
write.csv(family, file.path(OUT3, "wp3_family.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# T7 Differenza minima rilevabile (potenza 80%, test bilaterale al 5%, t con coppie - 1 gdl)
# -----------------------------------------------------------------------------
k80 <- qt(.975, f9$G - 1) + qt(.80, f9$G - 1)
s0  <- sens_tab %>% filter(id == "S0", parametro != "omogeneita' tra anni (F)")
se_tr <- s0$se[s0$parametro == "trend annuo"]; se_tr_cr1 <- s0$se_cr1[s0$parametro == "trend annuo"]
mdd <- bind_rows(
  s0 %>% transmute(parametro, se, se_cr1),
  tibble(parametro = sprintf("trend su %d anni", n_anni - 1), se = (n_anni - 1) * se_tr, se_cr1 = (n_anni - 1) * se_tr_cr1)) %>%
  mutate(mdd_80 = k80 * se, mdd_80_cr1 = k80 * se_cr1)
cat("\n=== T7 Differenza minima rilevabile ===\n"); print(mdd)
write.csv(mdd, file.path(OUT3, "wp3_mdd.csv"), row.names = FALSE)

cat(sprintf("\nWP3: %.1f minuti\n", as.numeric(difftime(Sys.time(), t_wp3, units = "mins"))))
