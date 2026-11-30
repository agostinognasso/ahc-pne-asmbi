# =============================================================================
# analysis_rev1 — WP4 Step 63: la pertinenza come moderatore del modello
# =============================================================================
# Primo passo di WP4 che guarda gli esiti PNE. Misura, modelli, sensibilita' e
# famiglia di test sono fissati prima delle stime (decisioni del 29/09/2026). Lista dei termini e aree: quelle congelate in lib_wp4.R
# (TERMS_MD5, AREAS_MD5).
# Modello: quello della stima principale E01 (differenze AHC - controllo sui logit
# standardizzati con le varianze note, indicatori a effetti fissi a somma zero;
# coppia, coppia x indicatore costante + AR(1), coppia x anno, cella), con in piu'
# la componente coppia x area clinica e i moderatori della cella. Ogni moderatore
# e' diviso per la sua DS sulle celle principali; la sua media di coppia sulle
# celle del campione di stima (Mundlak) rende gamma una stima entro la coppia.
#   M1  specializzazione della ricerca dell'AHC nell'area dell'indicatore nel
#       2010-14 (S: log dell'indice di attivita' con shrinkage EB, centrato entro
#       l'AHC); M0 = stesso modello senza moderatori;
#   M2  dinamica: finestra t-3..t-1, media dell'unita' AHC x area e scarto
#       nel tempo (gamma_D), con effetti anno; placebo con la finestra t+1..t+3;
#   M3  lato AHC e lato controllo separati (il lato controllo fa da placebo);
#   qualita' (gamma_Q: percentile di citazione; log(1 + FWCI) come sensibilita')
#   e volume relativo della cella, log(n_AHC / n_controllo);
#   sensibilita' di gamma_S: misura, periodo, campione, aree, pesi.
#   X_prec, aggiunta il 30/09/2026 dopo le stime principali ma prima di stimarla: senza
#   le aree in cui il titolo ha precisione < 0.8 rispetto al MeSH (2010-19).
# Famiglia di test (Holm sui 4 secondari, p del wild bootstrap): primario gamma_S
# di M1; secondari gamma_S sui soli esiti, gamma_S al netto del volume, gamma_Q,
# gamma_D.
# Output: outputs/wp4/wp4_models.csv, wp4_family.csv, wp4_predicted.csv,
#         wp4_variance.csv, wp4_loo.csv, wp4_mdd.csv, wp4_forest.pdf,
#         wp4_predicted.pdf
# =============================================================================

source("R/lib_wp4.R")
source("R/lib_mlm.R")
t_63 <- Sys.time()

# -----------------------------------------------------------------------------
# 1. Moderatore (lista congelata) e celle del modello
# -----------------------------------------------------------------------------
mod4 <- readRDS(file.path(OUT4, "pertinence_moderator.rds"))
if (mod4$md5_termini != TERMS_MD5 || mod4$md5_aree != AREAS_MD5 ||
    unname(tools::md5sum(F_TERMS)) != TERMS_MD5 || unname(tools::md5sum(F_AREAS)) != AREAS_MD5)
  stop("Moderatore non calcolato sulla lista congelata: rieseguire R/62_wp4_pertinence.R, ",
       "oppure aggiornare TERMS_MD5 e AREAS_MD5 in R/lib_wp4.R se la lista e' cambiata")
areas4 <- fread(F_AREAS)
amap4  <- as.data.table(wp1_ahc_map())[, .(codice_ahc = codice_pne, AHC)]
sd_m   <- mod4$sd_celle[celle == "principali"]
MOD_VARS <- c("S", "S_raw", "S_mesh", "S_titolo", "S_0514", "S_1524", "Q", "Q_fwci")
mz <- mod4$moderatore[, c("AHC", "area", "w", MOD_VARS), with = FALSE]
for (v in MOD_VARS) set(mz, j = paste0(v, "_z"), value = mz[[v]] / sd_m[[v]])

# Celle di D01 (R/41_mlm_data.R) con AHC, area clinica e moderatori; stesso ordine
# (coppia, anno, indicatore) di cells_d01.rds
DA4 <- readRDS(file.path(OUTM, "cells_d01.rds"))[, cod := as.integer(cod)]
DA4 <- merge(merge(DA4, amap4, by = "codice_ahc"), areas4[, .(cod, area)], by = "cod")
DA4 <- merge(DA4, mz[, c("AHC", "area", "w", paste0(MOD_VARS, "_z")), with = FALSE], by = c("AHC", "area"))
# finestre mobili (M2): t-3..t-1 per il 2015-2024 e t+1..t+3 per il 2015-2021;
# media dell'unita' AHC x area e scarto, anche sul solo 2015-2021 per il confronto
# con il placebo
fin <- mod4$finestre
wl <- fin[finestra == "t-3..t-1", .(AHC, area, anno, WL = S)]
wl[, `:=`(WL_media = mean(WL), WL_scarto = WL - mean(WL)), by = .(AHC, area)]
wl[anno <= 2021, `:=`(WLb_media = mean(WL), WLb_scarto = WL - mean(WL)), by = .(AHC, area)]
wf <- fin[finestra == "t+1..t+3", .(AHC, area, anno, WF = S, WF_media = S_media, WF_scarto = S_scarto)]
DA4 <- merge(DA4, wl, by = c("AHC", "area", "anno"), all.x = TRUE)
DA4 <- merge(DA4, wf, by = c("AHC", "area", "anno"), all.x = TRUE)
DA4[, vol := log(n_a / n_c)]
setorder(DA4, pid, anno, cod)
stopifnot(identical(DA4$cell, seq_len(nrow(DA4))), !anyNA(DA4[, .(S_z, WL, vol)]))
# unita' di misura delle finestre: DS di S della finestra sulle celle principali
DM4 <- mlm_composite_cells(DA4)
sd_wl <- sd(DM4$WL); sd_wf <- sd(DM4[anno <= 2021]$WF)
DA4[, `:=`(WL_media_z = WL_media / sd_wl, WL_scarto_z = WL_scarto / sd_wl,
           WLb_media_z = WLb_media / sd_wl, WLb_scarto_z = WLb_scarto / sd_wl,
           WF_media_z = WF_media / sd_wf, WF_scarto_z = WF_scarto / sd_wf)]
DM4 <- mlm_composite_cells(DA4)
# S troncato a +/-3 DS e terzili di S sulle celle principali
q3 <- quantile(DM4$S_z, c(1 / 3, 2 / 3))
DM4[, `:=`(S_w = pmin(pmax(S_z, -3), 3), T2 = as.numeric(S_z > q3[1] & S_z <= q3[2]), T3 = as.numeric(S_z > q3[2]))]
cat(sprintf("Celle principali: %d (%d coppie, %d coppie-anno); estensione: %d (%d coppie). DS delle finestre: t-3..t-1 %.3f, t+1..t+3 %.3f\n",
            nrow(DM4), uniqueN(DM4$pid), uniqueN(DM4$pair_anno), nrow(DA4), uniqueN(DA4$pid), sd_wl, sd_wf))

# Aree separate per le protesi (sensibilita'): S ricalcolato con anca, ginocchio e
# spalla distinte; nella componente coppia x area le tre aree sono distinte
sp4 <- wp4_split_protesi(fread(F_TERMS), areas4)
arts4 <- readRDS(F_OA)
hits_sep <- wp4_hits(arts4, sp4$terms)
ai_sep <- wp4_ai(wp4_counts(arts4, hits_sep, WIN_BASE, sort(unique(sp4$areas$area))))
rm(arts4)
DM_sep <- merge(copy(DM4)[, area := NULL], sp4$areas[, .(cod, area)], by = "cod")
DM_sep <- merge(DM_sep, ai_sep[, .(AHC, area, S_sep = S)], by = c("AHC", "area"))
DM_sep[, S_sep_z := S_sep / sd(S_sep)]
setorder(DM_sep, pid, anno, cod)
stopifnot(nrow(DM_sep) == nrow(DM4), identical(DM_sep$cell, DM4$cell))

# Media di coppia dei moderatori sulle celle del campione di stima (Mundlak)
with_pm <- function(D, vars) {
  D <- copy(D)
  for (x in vars) D[, (paste0(x, "_pm")) := mean(.SD[[1]]), by = pid, .SDcols = x]
  D
}
mods_of <- function(vars) c(vars, paste0(vars, "_pm"))
NO_VS <- c("AOUSSN_VANVITELLI", "AOUSSN_SASSARI")   # meno di 100 articoli nel 2010-14
# aree in cui il titolo ha precisione < 0.8 rispetto al MeSH major (2010-19)
val4 <- fread(file.path(OUT4, "pertinence_validation.csv"))
LOW_PREC <- val4[periodo == "2010-19" & area != "totale" & precisione_titolo < 0.8, sort(area)]
cat("Aree con precisione del titolo < 0.8 (sensibilita' X_prec):", paste(LOW_PREC, collapse = ", "), "\n")

# -----------------------------------------------------------------------------
# 2. Stime (REML a blocchi per coppia, in parallelo)
# -----------------------------------------------------------------------------
spec4 <- function(label, D, ..., fun = "mlm_reml") list(label = label, fun = fun, args = list(D = D, ...))
m1 <- function(label, D, vars = "S_z", ...) spec4(label, with_pm(D, vars), area = TRUE, mods = mods_of(vars), ...)
M2_MODS <- function(p) c(paste0(p, "_media_z"), paste0(p, "_media_z_pm"), paste0(p, "_scarto_z"))
specs4 <- list(
  N0  = spec4("E01 sui dati di WP4, senza moderatori ne' coppia x area (test P6)", DM4),
  M0  = spec4("M0: E01 con la componente coppia x area, senza moderatori", DM4, area = TRUE),
  M1  = m1("M1: specializzazione 2010-14 (principale)", DM4),
  M1e = m1("M1 sui soli indicatori di esito", DM4[tipo == "esito"]),
  M1v = m1("M1 al netto del volume relativo della cella", DM4, c("S_z", "vol")),
  M1q = m1("M1 con la qualita' (percentile di citazione)", DM4, c("S_z", "Q_z")),
  M1f = m1("M1 con la qualita' (log(1 + FWCI))", DM4, c("S_z", "Q_fwci_z")),
  M2  = spec4("M2: finestra t-3..t-1, media dell'unita' e scarto, 2015-2024", with_pm(DM4, "WL_media_z"),
              area = TRUE, time = "anno", mods = M2_MODS("WL")),
  M2b = spec4("M2 sul 2015-2021", with_pm(DM4[anno <= 2021], "WLb_media_z"),
              area = TRUE, time = "anno", mods = M2_MODS("WLb")),
  M2f = spec4("Placebo: finestra futura t+1..t+3, 2015-2021", with_pm(DM4[anno <= 2021], "WF_media_z"),
              area = TRUE, time = "anno", mods = M2_MODS("WF")),
  M3a = m1("M3: lato AHC (z logit dell'AHC)", DM4, yvar = "zl_a", vvar = "vz_a"),
  M3c = m1("M3: lato controllo (placebo)", DM4, yvar = "zl_c", vvar = "vz_c"),
  X_mesh  = m1("Misura: solo MeSH", DM4, "S_mesh_z"),
  X_tit   = m1("Misura: solo titolo", DM4, "S_titolo_z"),
  X_raw   = m1("Misura: senza shrinkage, log((n + 0.5) / (E + 0.5))", DM4, "S_raw_z"),
  X_win   = m1("Misura: S troncato a +/-3 DS", DM4, "S_w"),
  X_ter   = m1("Misura: terzili di S", DM4, c("T2", "T3")),
  X_prec  = m1("Misura: senza le aree con precisione del titolo < 0.8 rispetto al MeSH", DM4[!area %in% LOW_PREC]),
  X_0514  = m1("Periodo: 2005-14", DM4, "S_0514_z"),
  X_1524  = m1("Periodo: 2015-24 (contemporaneo)", DM4, "S_1524_z"),
  X_media = m1("Periodo: media della finestra t-3..t-1 sul 2015-24", DM4, "WL_media_z"),
  X_noVS  = m1("Campione: senza Vanvitelli e Sassari", DM4[!AHC %in% NO_VS]),
  X_rel   = m1("Campione: unita' AHC x area con peso dei dati >= 0.5", DM4[w >= 0.5]),
  X_ext   = m1("Campione: tutte le celle comuni (estensione)", DA4),
  X_sep   = m1("Aree: protesi di anca, ginocchio e spalla separate", DM_sep, "S_sep_z"),
  X_unw   = m1("Pesi: modello non pesato", DM4, weighted = FALSE),
  R7 = m1("Test P7: REML a blocchi, processi, moderatore e coppia x area", DM4[tipo == "processo"]),
  V7 = m1("Test P7: metafor::rma.mv, stesso modello", DM4[tipo == "processo"], fun = "mlm_rma"))

fits4 <- mlm_run_specs(specs4, cores = min(9L, length(specs4), max(1L, detectCores() - 4L)))
names(fits4) <- names(specs4)
err4 <- sapply(fits4, function(f) !is.null(f$errore))
if (any(err4)) stop("Stime WP4 non riuscite: ", paste(names(fits4)[err4], sapply(fits4[err4], `[[`, "errore"), collapse = "; "))
nconv4 <- names(fits4)[sapply(fits4, function(f) !is.null(f$convergence) && f$convergence != 0)]
if (length(nconv4)) warning("REML a blocchi senza convergenza: ", paste(nconv4, collapse = ", "))
cat(sprintf("\nStime di WP4: %d in %.1f minuti (tempo per stima: %s s)\n", length(fits4),
            as.numeric(difftime(Sys.time(), t_63, units = "mins")),
            paste(round(sapply(fits4, `[[`, "secondi")), collapse = ", ")))
D_of <- function(k) specs4[[k]]$args$D

# -----------------------------------------------------------------------------
# 3. Coefficienti dei moderatori; inferenza robusta e famiglia di test
# -----------------------------------------------------------------------------
L_term <- function(f, term) setNames(as.numeric(names(f$coef) == term), names(f$coef))
gls4 <- list()   # GLS a componenti fissate, una per stima
gls_of4 <- function(k) {
  if (is.null(gls4[[k]])) gls4[[k]] <<- mlm_gls_fit(fits4[[k]], D_of(k))
  gls4[[k]]
}
coef_row <- function(k, term, wild = FALSE) {
  f <- fits4[[k]]; L <- L_term(f, term)
  g <- gls_of4(k)
  out <- mlm_contrast(f, L) %>%
    mutate(id = k, specificazione = specs4[[k]]$label, termine = term, .before = 1) %>%
    mutate(se_cr1 = mlm_se_cr1(g, L[colnames(g$X)]), coppie = f$G, celle = f$n, logLik = f$logLik)
  if (wild) out$p_wild <- mlm_wild(g, L, B = 9999)$p
  out
}
TERM_OF <- c(M1 = "S_z", M1e = "S_z", M1v = "S_z", M1q = "S_z", M1f = "S_z", M3a = "S_z", M3c = "S_z",
             X_mesh = "S_mesh_z", X_tit = "S_titolo_z", X_raw = "S_raw_z", X_win = "S_w", X_ter = "T3", X_prec = "S_z",
             X_0514 = "S_0514_z", X_1524 = "S_1524_z", X_media = "WL_media_z", X_noVS = "S_z", X_rel = "S_z",
             X_ext = "S_z", X_sep = "S_sep_z", X_unw = "S_z")
WILD <- c("M1", "M1e", "M1v", "M1q", "M3a", "M3c")
models4 <- bind_rows(
  lapply(names(TERM_OF), function(k) coef_row(k, TERM_OF[[k]], wild = k %in% WILD)),
  coef_row("M1q", "Q_z", wild = TRUE), coef_row("M1f", "Q_fwci_z"), coef_row("M1v", "vol"),
  coef_row("M2", "WL_scarto_z", wild = TRUE), coef_row("M2", "WL_media_z"),
  coef_row("M2b", "WLb_scarto_z", wild = TRUE), coef_row("M2b", "WLb_media_z"),
  coef_row("M2f", "WF_scarto_z", wild = TRUE), coef_row("M2f", "WF_media_z"),
  bind_rows(lapply(names(TERM_OF), function(k) coef_row(k, paste0(TERM_OF[[k]], "_pm")))))
# terzili: T3 - T1 anche per 1 DS di differenza media di S tra i due terzili
d31 <- DM4[T3 == 1, mean(S_z)] - DM4[T2 == 0 & T3 == 0, mean(S_z)]
models4 <- models4 %>% mutate(per_ds = ifelse(id == "X_ter" & termine == "T3", stima / d31, stima))
write.csv(models4, file.path(OUT4, "wp4_models.csv"), row.names = FALSE)
cat("\n=== Coefficienti dei moderatori (per 1 DS; differenza AHC - controllo sui logit standardizzati) ===\n")
print(models4 %>% filter(!grepl("_pm$", termine)) %>%
        select(id, termine, stima, ci_lo, ci_hi, p, se_cr1, any_of("p_wild"), coppie, celle), n = 60)

# Famiglia di test dichiarata prima delle stime: primario gamma_S di M1; secondari
# con Holm. p del wild bootstrap (pesi di Webb, B = 9999), come in WP3.
fam_row <- function(k, term, test) models4 %>% filter(id == k, termine == term) %>%
  transmute(test = test, stima, ci_lo, ci_hi, p_modello = p, p_wild)
family4 <- bind_rows(
  fam_row("M1", "S_z", "gamma_S: specializzazione 2010-14, tutti gli indicatori") %>%
    mutate(ruolo = "primario", p_holm = p_wild, .before = 1),
  bind_rows(fam_row("M1e", "S_z", "gamma_S: soli indicatori di esito"),
            fam_row("M1v", "S_z", "gamma_S al netto del volume relativo"),
            fam_row("M1q", "Q_z", "gamma_Q: qualita' (percentile di citazione)"),
            fam_row("M2", "WL_scarto_z", "gamma_D: scarto della finestra t-3..t-1")) %>%
    mutate(ruolo = "secondario", p_holm = p.adjust(p_wild, "holm"), .before = 1))
cat("\n=== Famiglia di test (p del wild bootstrap; Holm sui secondari) ===\n"); print(family4)
write.csv(family4, file.path(OUT4, "wp4_family.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 4. M1: differenza prevista per percentile di S, varianza spiegata, influenza, MDD
# -----------------------------------------------------------------------------
f1 <- fits4$M1; D1 <- D_of("M1"); g1 <- gls_of4("M1")
L1 <- L_term(f1, "S_z")
om1 <- mlm_omega(D1)
pm_bar <- D1[, .(pm = S_z_pm[1]), by = pid][, mean(pm)]   # media di coppia media: coppia "tipica"
pred_L <- function(q) { L <- mlm_L(f1, D1, om1); L["S_z_pm"] <- pm_bar; L["S_z"] <- q; L }
pcts <- seq(5, 95, by = 5)
qS <- quantile(D1$S_z, pcts / 100)
predicted <- bind_rows(lapply(seq_along(pcts), function(j)
  mlm_contrast(f1, pred_L(qS[j])) %>% mutate(percentile = pcts[j], S_z = unname(qS[j]), .before = 1)))
q1090 <- quantile(D1$S_z, c(0.1, 0.9))
pred_9010 <- mlm_contrast(f1, L1 * unname(q1090[2] - q1090[1])) %>%
  mutate(percentile = NA_real_, S_z = unname(q1090[2] - q1090[1]), .before = 1)
write.csv(bind_rows(predicted %>% mutate(riga = "differenza prevista"),
                    pred_9010 %>% mutate(riga = "90o meno 10o percentile")),
          file.path(OUT4, "wp4_predicted.csv"), row.names = FALSE)
e_M0 <- mlm_contrast(fits4$M0, mlm_L(fits4$M0, DM4, mlm_omega(DM4)))
p10 <- predicted %>% filter(percentile == 10); p90 <- predicted %>% filter(percentile == 90)
cat(sprintf("\nM1: differenza prevista (pesi del composito) al 10o percentile di S (%.2f DS) %.3f [%.3f, %.3f], al 90o (%.2f DS) %.3f [%.3f, %.3f]; 90o - 10o %.3f [%.3f, %.3f], p %.3f. M0 (senza moderatori) %.3f [%.3f, %.3f]\n",
            q1090[1], p10$stima, p10$ci_lo, p10$ci_hi, q1090[2], p90$stima, p90$ci_lo, p90$ci_hi,
            pred_9010$stima, pred_9010$ci_lo, pred_9010$ci_hi, pred_9010$p, e_M0$stima, e_M0$ci_lo, e_M0$ci_hi))

# Componenti di varianza: M0 contro M1 (quota spiegata dal moderatore)
COMP4 <- c(pair = "coppia", pair_area = "coppia x area", pair_ind = "coppia x indicatore, costante",
           pair_ind_ar = "coppia x indicatore, AR(1)", pair_year = "coppia x anno", cell = "cella")
variance4 <- tibble(componente = unname(COMP4), M0 = unname(fits4$M0$sigma2[names(COMP4)]),
                    M1 = unname(fits4$M1$sigma2[names(COMP4)])) %>%
  mutate(quota_spiegata = ifelse(M0 > 1e-8, 1 - M1 / M0, NA_real_))
sel <- c("coppia x area", "coppia x indicatore, costante", "coppia x indicatore, AR(1)")
variance4 <- bind_rows(variance4,
  tibble(componente = "coppia x area + coppia x indicatore", M0 = sum(variance4$M0[variance4$componente %in% sel]),
         M1 = sum(variance4$M1[variance4$componente %in% sel])) %>% mutate(quota_spiegata = 1 - M1 / M0),
  tibble(componente = "phi (AR a un anno)", M0 = fits4$M0$sigma2[["phi"]], M1 = fits4$M1$sigma2[["phi"]], quota_spiegata = NA_real_))
cat("\n=== Componenti di varianza: M0 (senza moderatori) e M1 ===\n"); print(variance4)
write.csv(variance4, file.path(OUT4, "wp4_variance.csv"), row.names = FALSE)

# Senza una coppia alla volta (componenti fissate)
loo4 <- mlm_loo(D1, "d", D1$v, f1$sigma2, stat = function(g, Dk) g$beta[["S_z"]], mods = f1$mods)
loo4_tab <- tibble(pid = sort(unique(D1$pid)), gamma_S_senza_coppia = loo4) %>%
  left_join(unique(D1[, .(pid, AHC)]), by = "pid")
write.csv(loo4_tab, file.path(OUT4, "wp4_loo.csv"), row.names = FALSE)
cat(sprintf("gamma_S senza una coppia alla volta: da %.4f (senza %s) a %.4f (senza %s)\n",
            min(loo4), loo4_tab$AHC[which.min(loo4)], max(loo4), loo4_tab$AHC[which.max(loo4)]))

# Differenza minima rilevabile per gamma_S (potenza 80%, bilaterale al 5%, t con coppie - 1 gdl)
k80_4 <- qt(.975, f1$G - 1) + qt(.80, f1$G - 1)
mdd4 <- models4 %>% filter(termine %in% c("S_z", "Q_z", "WL_scarto_z"), id %in% c("M1", "M1e", "M1v", "M1q", "M2")) %>%
  transmute(id, termine, se, se_cr1, mdd_80 = k80_4 * se, mdd_80_cr1 = k80_4 * se_cr1)
cat("\n=== Differenza minima rilevabile (per 1 DS) ===\n"); print(mdd4)
write.csv(mdd4, file.path(OUT4, "wp4_mdd.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 5. Figure
# -----------------------------------------------------------------------------
# Una sola serie (blu); testo in inchiostro neutro; linee sottili; griglia a
# filo, solida; linea dello zero nel colore dell'asse.
VIZ <- c(serie = "#2a78d6", superficie = "#fcfcfb", primario = "#0b0b0b", secondario = "#52514e",
         tenue = "#898781", griglia = "#e1e0d9", asse = "#c3c2b7")
theme_wp4 <- theme_minimal(base_size = 9) +
  theme(plot.background = element_rect(fill = VIZ[["superficie"]], colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = VIZ[["griglia"]], linewidth = 0.3),
        axis.text = element_text(colour = VIZ[["secondario"]]), axis.title = element_text(colour = VIZ[["secondario"]]),
        plot.title = element_text(colour = VIZ[["primario"]], face = "bold", size = 10.5),
        plot.subtitle = element_text(colour = VIZ[["secondario"]], size = 8.5),
        plot.caption = element_text(colour = VIZ[["tenue"]], size = 7, hjust = 0),
        strip.text = element_text(colour = VIZ[["secondario"]], face = "bold", hjust = 0))
minus <- function(x) gsub("-", "−", x, fixed = TRUE)   # segno meno tipografico
lab_num <- function(x) minus(format(x, trim = TRUE, drop0trailing = TRUE))

# Forest: gamma per 1 DS, principale, famiglia, sensibilita' e placebo
EN <- c(M1 = "Research specialisation, 2010–14", M1e = "Outcome indicators only", M1v = "Net of relative volume",
        M1q = "Quality (citation percentile)", M2 = "Change in the t−3..t−1 window",
        M3a = "AHC side alone", M3c = "Control side alone (placebo)", M2f = "Future window t+1..t+3, 2015–21 (placebo)",
        M2b = "Change in the t−3..t−1 window, 2015–21",
        X_mesh = "MeSH only", X_tit = "Title only", X_raw = "No shrinkage", X_win = "Truncated at ±3 SD",
        X_ter = "Top vs bottom tertile (per SD)", X_prec = "Without areas with title–MeSH precision < 0.8", X_0514 = "Baseline 2005–14", X_1524 = "Contemporary 2015–24",
        X_media = "Mean of t−3..t−1 windows", X_noVS = "Without Vanvitelli and Sassari",
        X_rel = "Units with data weight ≥ 0.5", X_ext = "All common cells (30 pairs)",
        X_sep = "Hip, knee, shoulder separate", X_unw = "Unweighted", M1f = "Quality (log(1 + FWCI))")
forest_rows <- tribble(
  ~id, ~termine, ~gruppo,
  "M1", "S_z", "Primary",
  "M1e", "S_z", "Secondary", "M1v", "S_z", "Secondary", "M1q", "Q_z", "Secondary", "M2", "WL_scarto_z", "Secondary",
  "X_mesh", "S_mesh_z", "Measure", "X_tit", "S_titolo_z", "Measure", "X_raw", "S_raw_z", "Measure",
  "X_win", "S_w", "Measure", "X_ter", "T3", "Measure", "X_prec", "S_z", "Measure", "M1f", "Q_fwci_z", "Measure",
  "X_0514", "S_0514_z", "Period", "X_1524", "S_1524_z", "Period", "X_media", "WL_media_z", "Period",
  "X_noVS", "S_z", "Sample and model", "X_rel", "S_z", "Sample and model", "X_ext", "S_z", "Sample and model",
  "X_sep", "S_sep_z", "Sample and model", "X_unw", "S_z", "Sample and model",
  "M3a", "S_z", "Sides and placebos", "M3c", "S_z", "Sides and placebos",
  "M2b", "WLb_scarto_z", "Sides and placebos", "M2f", "WF_scarto_z", "Sides and placebos")
fr <- forest_rows %>% left_join(models4 %>% select(id, termine, stima, se, per_ds, coppie), by = c("id", "termine")) %>%
  mutate(scala = ifelse(id == "X_ter", stima / per_ds, 1),
         est = per_ds, lo = per_ds - qt(.975, coppie - 1) * se / scala, hi = per_ds + qt(.975, coppie - 1) * se / scala,
         lab = factor(EN[id], levels = rev(unique(EN[forest_rows$id]))),
         gruppo = factor(gruppo, levels = c("Primary", "Secondary", "Measure", "Period", "Sample and model", "Sides and placebos")))
p_forest <- ggplot(fr, aes(x = est, y = lab)) +
  geom_vline(xintercept = 0, colour = VIZ[["asse"]], linewidth = 0.4) +
  geom_linerange(aes(xmin = lo, xmax = hi), colour = VIZ[["serie"]], linewidth = 0.6) +
  geom_point(shape = 21, size = 2.3, stroke = 0.7, fill = VIZ[["serie"]], colour = VIZ[["superficie"]]) +
  facet_grid(gruppo ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = lab_num) +
  labs(title = "Does the AHC's research specialisation moderate the AHC − matched control difference?",
       subtitle = paste0("Coefficient per 1 SD of the moderator, with 95% CI (outcome: AHC − control difference, standardised logit scale).\n",
                         "Multilevel model with a pair × clinical-area component and pair means: every coefficient is a within-pair estimate.\n",
                         "Secondary: the other tests of the declared family. Sides: the model fitted to the AHC or to the control alone."),
       x = "Coefficient per 1 SD", y = NULL,
       caption = "Provisional term list (clinical review of 29/09/2026, to be confirmed by the co-authors).") +
  theme_wp4 + theme(strip.text.y = element_text(angle = 0, hjust = 0))
ggsave(file.path(OUT4, "wp4_forest.pdf"), p_forest, width = 9, height = 7.5,
       device = if (capabilities("cairo")) cairo_pdf else "pdf")

# Differenza prevista (pesi del composito) per percentile di S
pr <- predicted %>% mutate(lab = ifelse(percentile %in% c(10, 90),
                                        minus(sprintf("%s percentile\n%+.3f", ifelse(percentile == 10, "10th", "90th"), stima)), NA))
p_pred <- ggplot(pr, aes(x = percentile, y = stima)) +
  geom_hline(yintercept = 0, colour = VIZ[["asse"]], linewidth = 0.4) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = VIZ[["serie"]], alpha = 0.1) +
  geom_line(colour = VIZ[["serie"]], linewidth = 0.55, lineend = "round") +
  geom_point(data = pr %>% filter(!is.na(lab)), shape = 21, size = 2.6, stroke = 0.7,
             fill = VIZ[["serie"]], colour = VIZ[["superficie"]]) +
  geom_text(data = pr %>% filter(!is.na(lab)), aes(label = lab), colour = VIZ[["secondario"]], size = 2.7,
            vjust = -0.6, lineheight = 0.9) +
  scale_x_continuous(breaks = seq(10, 90, by = 20), labels = function(x) paste0(x, "th")) +
  scale_y_continuous(labels = lab_num) +
  labs(title = "Predicted AHC − matched control difference by research specialisation",
       subtitle = minus(sprintf("Composite weights, pair at the average specialisation mix; 95%% CI. Percentiles of the 2010–14 specialisation over the %s model cells.\n90th − 10th percentile: %+.3f (95%% CI %+.3f to %+.3f).",
                                format(nrow(D1), big.mark = ","), pred_9010$stima, pred_9010$ci_lo, pred_9010$ci_hi)),
       x = "Percentile of research specialisation of the AHC in the indicator's clinical area",
       y = "Difference (standardised logit)",
       caption = "Provisional term list (clinical review of 29/09/2026, to be confirmed by the co-authors).") +
  theme_wp4 + theme(panel.grid.major.y = element_line(colour = VIZ[["griglia"]], linewidth = 0.3),
                    panel.grid.major.x = element_blank())
ggsave(file.path(OUT4, "wp4_predicted.pdf"), p_pred, width = 8, height = 4.8,
       device = if (capabilities("cairo")) cairo_pdf else "pdf")

cat(sprintf("\nStep 63 completato in %.1f minuti. Output in %s\n",
            as.numeric(difftime(Sys.time(), t_63, units = "mins")), OUT4))
