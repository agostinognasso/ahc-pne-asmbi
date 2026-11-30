# =============================================================================
# analysis_rev1 — Manoscritto, step 70: i numeri citati nel testo
# =============================================================================
# Scrive manuscript/auto/numbers.tex, con un valore per
# chiave; nel testo ogni numero si richiama con \val{chiave}, e una
# chiave che manca ferma la compilazione. Legge solo file di outputs/ e data/,
# quindi gira anche da solo dopo RUN.R (Rscript R/70_paper_numbers.R dalla
# cartella analysis_rev1). Aggiunto il 30/09/2026: nessun numero del paper si
# scrive a mano.
# =============================================================================

source("R/lib_paper.R")   # percorsi, lettura degli output, formati

V <- list()
put <- function(key, value) {
  stopifnot(length(value) == 1, !is.na(value), grepl("^[a-z0-9-]+$", key))
  if (!is.null(V[[key]])) stop("Chiave duplicata: ", key)
  V[[key]] <<- as.character(value)
}
# stima, IC al 95% e p: chiavi <k>-est, <k>-ci, <k>-p e, se c'e', <k>-pw (wild bootstrap)
# anche <k>-pr e <k>-pwr: "p = 0.44" o "p < 0.001", con il simbolo, pronti per il testo
pr <- function(p) ifelse(p < 0.001, "$p<0.001$", paste0("$p=", pv(p), "$"))
put_est <- function(k, est, lo, hi, p = NULL, pw = NULL, d = 3) {
  put(paste0(k, "-est"), num(est, d)); put(paste0(k, "-ci"), ci(lo, hi, d))
  if (!is.null(p) && !is.na(p)) { put(paste0(k, "-p"), pv(p)); put(paste0(k, "-pr"), pr(p)) }
  if (!is.null(pw) && !is.na(pw)) { put(paste0(k, "-pw"), pv(pw)); put(paste0(k, "-pwr"), pr(pw)) }
}
# -----------------------------------------------------------------------------
# 1. Indicatori (flusso, tipi, ambiti, aree)
# -----------------------------------------------------------------------------
flow <- rd(P1, "indicator_flow.csv")
app  <- rd(P1, "indicator_appendix.csv")[included == TRUE]
areas <- fread("data/pertinence_areas.csv", encoding = "UTF-8")
stopifnot(nrow(app) == flow$n[nrow(flow)], setequal(areas$cod, app$cod))
put("ind-pne", int(flow$n[1])); put("ind-sel", int(flow$n[2])); put("ind-n", int(nrow(app)))
put("ind-out", int(sum(app$tipo == "esito"))); put("ind-proc", int(sum(app$tipo == "processo")))
put("ind-dom", int(uniqueN(app$domain))); put("ind-areas", int(uniqueN(areas$area)))
put("ind-fixed", int(sum(app$anni == "2015-2024")))
put("ind-late", paste(sort(app[anni != "2015-2024", cod]), collapse = ", "))
put("ind-proc-codes", paste(sort(app[tipo == "processo", cod]), collapse = ", "))

# -----------------------------------------------------------------------------
# 2. Ospedali, pool di controllo, supporto comune, coppie
# -----------------------------------------------------------------------------
hc  <- rd(P2, "hospital_covariates.csv")
cs  <- rd(P2, "common_support.csv")
exc <- rd(P2, "excluded_controls.csv")[is_ahc == 0]
mp  <- rd(P2, "matched_pairs_main.csv")
mod <- readRDS(file.path(P4, "pertinence_moderator.rds"))
put("ahc-all", int(uniqueN(mod$moderatore$AHC)))
put("ahc-pne", int(sum(hc$is_ahc == 1))); put("ahc-n", int(nrow(cs)))
put("ctrl-public", int(sum(hc$is_ahc == 0))); put("ctrl-pool", int(sum(hc$is_ahc == 0 & hc$in_pool)))
EXC <- c("status universitario, IRCCS o ente di ricerca" = "acad", "nessun indicatore PNE incluso dal 2015" = "noind",
         "non collegato ai posti letto MdS 2015-2019" = "nolink", "posti letto non attribuibili allo stabilimento" = "beds",
         "stessa azienda AO/AOU/IRCCS di un AHC" = "same", "struttura privata secondo il MdS" = "priv")
stopifnot(setequal(unique(exc$motivo_escluso), names(EXC)),
          nrow(exc) + sum(hc$is_ahc == 0 & hc$in_pool) == sum(hc$is_ahc == 0))
for (m in names(EXC)) put(paste0("ctrl-x-", EXC[[m]]), int(sum(exc$motivo_escluso == m)))
put("cs-none", int(sum(!cs$supporto))); put("cs-none-025", int(sum(cs$entro_caliper_025 == 0)))
sd_lb <- sd(hc[in_pool == TRUE, log_beds])
put("cal-log", num(0.5 * sd_lb, 3)); put("cal-ratio", num(exp(0.5 * sd_lb), 2))
put("pairs-matched", int(nrow(mp)))
ahc_in <- hc[codice %in% cs$codice]; ctl_in <- hc[is_ahc == 0 & in_pool == TRUE]
stopifnot(nrow(ahc_in) == nrow(cs))
DEA <- c(none = 0, ed = 1, dea1 = 2, dea2 = 3)
for (lv in names(DEA)) {
  put(paste0("dea-ahc-", lv), int(sum(ahc_in$dea == DEA[[lv]])))
  put(paste0("dea-ctrl-", lv), int(sum(ctl_in$dea == DEA[[lv]])))
}
put("beds-ahc-med", int(median(ahc_in$beds_tot))); put("beds-ctrl-med", int(median(ctl_in$beds_tot)))
# AHC abbinati ma fuori dal confronto principale (meno di 5 indicatori comuni in ogni anno): istituti
# specializzati con pochi indicatori applicabili. Livello di emergenza nelle coppie del confronto
# principale, con la DS degli AHC al denominatore come in cobalt (s.d.denom = "treated"). Aggiunto il
# 30/09/2026 con la revisione del testo.
exa <- rd(P2, "excluded_ahc.csv")
ovl <- exa[motivo == "abbinato, ma meno di 5 indicatori in comune in ogni anno"]
main_ahc <- ahc_in[!codice %in% exa$codice]
put("ovl-n", int(nrow(ovl))); put("ovl-kmax", int(max(ovl$k_pne)))
A2 <- hc[match(mp$codice_ahc, codice)]; C2 <- hc[match(mp$codice_ctrl, codice)]
k22 <- !mp$codice_ahc %in% exa$codice
stopifnot(sum(k22) == nrow(main_ahc), abs(mean(A2$dea - C2$dea) / sd(ahc_in$dea) -
          row1(rd(P2, "balance_main.csv"), covariata = "dea")$smd_dopo) < 1e-9)
put("dea-smd-main", num(mean(A2$dea[k22] - C2$dea[k22]) / sd(ahc_in$dea), 2))

# -----------------------------------------------------------------------------
# 3. Affidabilita' dei tassi PNE
# -----------------------------------------------------------------------------
rg <- rd(PM, "reliability_global.csv")
put("rel-cells", int(rg$celle)); put("rel-sentinel", int(rg$celle_sentinella))
put("rel-sentinel-max", int(rg$stderror_sentinella_max))
put("rel-indyears", int(rg$indicatori_anno)); put("rel-tau0", int(rg$indicatori_anno_tau2_zero))
put("rel-lt03", int(rg$indicatori_lambda_lt03)); put("rel-lt03-out", int(rg$esiti_lambda_lt03))
put("rel-nout", int(rg$esiti)); put("rel-gt07", int(rg$indicatori_lambda_gt07))
put("rel-gt07-proc", int(rg$processi_lambda_gt07))
stopifnot(rg$indicatori_lambda_gt07 == rg$processi_lambda_gt07)   # il testo dice: tutti di processo
put("rel-q05", pct(rg$quota_lambda_lt05)); put("rel-q05-n20", pct(rg$quota_lambda_lt05_n20))
put("rel-qn20", pct(rg$quota_n_lt20, 1))
put("rel-sp-ev", num(rg$spearman_lambda_log_eventi, 2)); put("rel-sp-n", num(rg$spearman_lambda_log_n, 2))

# -----------------------------------------------------------------------------
# 4. Stima principale, varianti, ponte dal composito, influenza, calibrazione
# -----------------------------------------------------------------------------
est <- rd(PM, "mlm_estimates.csv"); rob <- rd(PM, "mlm_robust.csv")
des_m <- rd(PM, "mlm_designs.csv"); bridge <- rd(PM, "mlm_bridge.csv")
W <- c(comp = "pesi del composito", eq = "indicatori a pesi uguali")
e_of <- function(id, w = "comp") row1(est, id = id, estimando = W[[w]])
e01 <- e_of("E01"); G <- e01$coppie
put("n-pairs-main", int(G)); put("n-cells-main", int(e01$celle))
put("n-pairyears-main", int(row1(des_m, disegno = "D01")$coppie_anno))
r01 <- row1(rob, id = "E01", parametro = "pesi del composito")
put_est("e01", e01$stima, e01$ci_lo, e01$ci_hi, e01$p, r01$p_wild); put("e01-hi", num(e01$ci_hi))
put("e01-se", num(r01$se_modello)); put("e01-secr1", num(r01$se_cr1))
put("e01-mdd", num(mdd(e01$se, G), 2))
x <- e_of("E01", "eq"); put_est("e01eq", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- row1(est, id = "E02"); put_est("e02", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- e_of("E03"); put_est("e03", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- e_of("E04"); put_est("e04", x$stima, x$ci_lo, x$ci_hi, x$p); put("e04-or", num(exp(x$stima), 2))
x <- e_of("E05"); put_est("e05", x$stima, x$ci_lo, x$ci_hi, x$p, row1(rob, id = "E05")$p_wild); put("n-cells-out", int(x$celle))
x <- e_of("E06"); put_est("e06", x$stima, x$ci_lo, x$ci_hi, x$p, row1(rob, id = "E06")$p_wild); put("n-cells-proc", int(x$celle))
x <- e_of("E07"); put_est("e07", x$stima, x$ci_lo, x$ci_hi, x$p)
put("n-pairs-ext", int(x$coppie)); put("n-cells-ext", int(x$celle))
# ponte: 1 composito, 2 logit, 3 modello non pesato, 4 pesato (principale), 5 estensione
stopifnot(nrow(bridge) == 5, abs(bridge$stima[4] - e01$stima) < 1e-12)
put_est("comp", bridge$stima[1], bridge$ci_lo[1], bridge$ci_hi[1], bridge$p[1])
put_est("comp-logit", bridge$stima[2], bridge$ci_lo[2], bridge$ci_hi[2], bridge$p[2])
put("br-logit", sgn(bridge$stima[2] - bridge$stima[1])); put("br-model", sgn(bridge$stima[3] - bridge$stima[2]))
put("br-prec", sgn(bridge$stima[4] - bridge$stima[3])); put("br-ext", sgn(bridge$stima[5] - bridge$stima[4]))
pm2 <- row1(rd(P2C, "paired_main.csv"), pesi = "uguali"); put("comp-mdd", num(mdd(pm2$se, pm2$n_pairs), 2))
# composito sul set proprio di ciascun ospedale, sulle stesse coppie-anno (logica del paper sottomesso)
x_own <- row1(rd(P2C, "paired_sensitivity.csv"), id = "S05b")
stopifnot(x_own$n_pairs == G, x_own$n_pair_years == row1(des_m, disegno = "D01")$coppie_anno)
put_est("own", x_own$delta, x_own$ci_lo, x_own$ci_hi, x_own$p_t)
infl <- rd(PM, "mlm_influence.csv"); iv <- function(m) row1(infl, misura = m)$valore
put("loo-min", num(iv("senza una coppia alla volta: minimo"))); put("loo-max", num(iv("senza una coppia alla volta: massimo")))
put("vv-d", num(iv("cella Vanvitelli 2015: differenza d"), 2))
put("vv-w-comp", num(iv("cella Vanvitelli 2015: peso nel composito / cella mediana"), 1))
put("vv-w-model", num(iv("cella Vanvitelli 2015: peso nel modello / cella mediana"), 2))
put("vv-without", num(iv("stima senza la cella Vanvitelli 2015")))
cells <- as.data.table(readRDS(file.path(PM, "cells_d01.rds")))
vv <- cells[which.min(d)]
stopifnot(abs(vv$d - iv("cella Vanvitelli 2015: differenza d")) < 1e-9)
put("vv-year", as.character(vv$anno)); put("vv-n", int(vv$n_a)); put("vv-rate", pct(plogis(vv$y_a)))
put("vv-cod", as.character(vv$cod)); put("vv-ctrl-n", int(vv$n_c))
# l'estensione a tutte le celle comuni aggiunge solo coppie con un istituto specializzato (claim in 9)
stopifnot(uniqueN(cells$pid) == e_of("E07")$coppie)
put("ext-add", int(uniqueN(cells$pid) - G))
cal <- rd(PM, "mlm_calibration.csv")
c1 <- row1(cal, estimando = W[["comp"]]); c2 <- row1(cal, estimando = W[["eq"]])
put("cal-model", pct(c1$modello, 1)); put("cal-cr1", pct(c1$cr1, 1)); put("cal-wild", pct(c1$wild, 1))
put("cal-eq-cr1", pct(c2$cr1, 1)); put("cal-eq-model", pct(c2$modello, 1))

# Componenti di varianza (E01, esiti, processi) e strutture temporali
vr <- rd(PM, "mlm_variance.csv")
vq <- function(mod, comp, what = "quota") row1(vr, modello = mod, componente = comp)[[what]]
M_ALL <- "E01 tutti gli indicatori"; M_OUT <- "E05 esiti"; M_PRO <- "E06 processi"
C_SAMP <- "campionaria (media delle varianze note)"; C_PIC <- "coppia x indicatore, costante"; C_PIA <- "coppia x indicatore, AR(1)"
put("var-samp", pct(vq(M_ALL, C_SAMP))); put("var-pic", pct(vq(M_ALL, C_PIC))); put("var-pia", pct(vq(M_ALL, C_PIA)))
put("var-pic-sd", num(vq(M_ALL, C_PIC, "ds"), 2)); put("var-pia-sd", num(vq(M_ALL, C_PIA, "ds"), 2))
put("var-pair", pct(vq(M_ALL, "coppia"), 1)); put("var-pair-sd", num(vq(M_ALL, "coppia", "ds"), 2))
put("var-py-sd", num(vq(M_ALL, "coppia x anno", "ds"), 3)); put("var-cell", pct(vq(M_ALL, "cella"), 1))
put("var-half", num(vq(M_ALL, C_PIA, "emivita_anni"), 1))
put("var-samp-out", pct(vq(M_OUT, C_SAMP))); put("var-samp-proc", pct(vq(M_PRO, C_SAMP)))
put("var-pi-proc", pct(vq(M_PRO, C_PIC) + vq(M_PRO, C_PIA)))
st <- rd(P3, "wp3_structures.csv")
put("ar-phi", num(st$phi[grepl("^Costante", st$struttura)], 2))
put("aic-cs", int(st$delta_AIC[grepl("^CS", st$struttura)])); put("aic-car", num(st$delta_AIC[grepl("^CAR", st$struttura)], 1))

# -----------------------------------------------------------------------------
# 5. Disegni di matching, confronto non aggiustato, correzioni e sensibilita'
# -----------------------------------------------------------------------------
de <- rd(P2, "design_effects.csv")
d_of <- function(id, ind = "tutti") row1(de, id = id, indicatori = ind)
x <- d_of("D02"); put_est("d02", x$delta, x$ci_lo, x$ci_hi, x$p); put("d02-ahc", int(x$n_ahc)); put("d02-ctrl", int(x$n_ctrl))
x <- d_of("D02", "esito"); put_est("d02out", x$delta, x$ci_lo, x$ci_hi, x$p)
x <- d_of("D03"); put_est("d03", x$delta, x$ci_lo, x$ci_hi, x$p)
x <- d_of("D01", "esito"); put_est("d01out", x$delta, x$ci_lo, x$ci_hi, x$p)
oth <- de[indicatori == "tutti" & id != "D02"]
put("des-n", int(uniqueN(de$id))); put("des-min", num(min(oth$delta))); put("des-max", num(max(oth$delta)))
put("des-nsig", int(sum(oth$p < 0.05)))
oth_o <- de[indicatori == "esito" & id != "D02"]
put("des-out-min", num(min(oth_o$delta))); put("des-out-max", num(max(oth_o$delta)))
put("des-out-npos", int(sum(oth_o$delta > 0))); put("des-out-n", int(nrow(oth_o)))
for (k in c("D06", "D11")) { x <- d_of(k, "esito"); put_est(paste0(tolower(k), "out"), x$delta, x$ci_lo, x$ci_hi, x$p) }
for (k in c("D04", "D16", "D11", "D12", "D14")) {
  x <- row1(des_m, disegno = k); put_est(paste0(tolower(k), "m"), x$stima, x$ci_lo, x$ci_hi, x$p)
}
put("d16m-pairs", int(row1(des_m, disegno = "D16")$coppie)); put("d11m-pairs", int(row1(des_m, disegno = "D11")$coppie))
bc <- rd(P2, "bias_correction.csv")
x <- bc[indicatori == "tutti" & !grepl("dea", covariate)]; stopifnot(nrow(x) == 1); put_est("ai2", x$delta, x$ci_lo, x$ci_hi, x$p)
x <- bc[indicatori == "tutti" & grepl("dea", covariate)]; stopifnot(nrow(x) == 1); put_est("ai3", x$delta, x$ci_lo, x$ci_hi, x$p)
rs <- rd(P2, "robustness_main.csv"); x <- row1(rs, indicatori = "tutti")
put_est("hl", x$hodges_lehmann, x$hl_ci_lo, x$hl_ci_hi)
ros <- rd(P2, "rosenbaum.csv"); put("ros-p1", pv(row1(ros, indicatori = "tutti", gamma = 1)$p_max_unilaterale))
ev <- rd(P2, "evalues.csv")
put("ev-all", num(row1(ev, indicatori = "tutti")$evalue_stima, 2)); put("ev-out", num(row1(ev, indicatori = "esito")$evalue_stima, 2))
bal <- rd(P2, "balance_main.csv")
put("smd-beds-pre", num(row1(bal, covariata = "log_beds")$smd_prima, 2)); put("smd-beds-post", num(row1(bal, covariata = "log_beds")$smd_dopo, 2))
put("smd-spec-post", num(row1(bal, covariata = "n_alta_spec")$smd_dopo, 2)); put("smd-dea-post", num(row1(bal, covariata = "dea")$smd_dopo, 2))
put("smd-day-pre", num(row1(bal, covariata = "share_day")$smd_prima, 2)); put("smd-day-post", num(row1(bal, covariata = "share_day")$smd_dopo, 2))
bdes <- rd(P2, "balance_designs.csv")

# -----------------------------------------------------------------------------
# 6. Tempo
# -----------------------------------------------------------------------------
yrs <- rd(PM, "mlm_years.csv"); per <- rd(PM, "mlm_periods.csv"); fam3 <- rd(P3, "wp3_family.csv")
fam_p <- function(test) row1(fam3, test = test)
put("yr-min-est", num(min(yrs$stima))); put("yr-min-year", as.character(yrs$anno[which.min(yrs$stima)]))
put("yr-max-est", num(max(yrs$stima))); put("yr-max-year", as.character(yrs$anno[which.max(yrs$stima)]))
x <- row1(per, contrasto = "omogeneita' tra anni (F)")
put("yrf", num(x$stima, 2)); put("yrf-p", pv(x$p)); put("yrf-df1", int(nrow(yrs) - 1)); put("yrf-df2", int(G - 1))
x <- row1(per, contrasto = "2020-21 meno 2015-19")
put_est("covid", x$stima, x$ci_lo, x$ci_hi, x$p, fam_p("Tutti gli indicatori: 2020-21 meno 2015-19")$p)
x <- row1(per, contrasto = "2022-24 meno 2015-19")
put_est("post", x$stima, x$ci_lo, x$ci_hi, x$p, fam_p("Tutti gli indicatori: 2022-24 meno 2015-19")$p)
x <- row1(per, contrasto = "trend annuo")
put("trend-est", num(x$stima, 4)); put("trend-ci", ci(x$ci_lo, x$ci_hi, 3)); put("trend-p", pv(x$p))
put("trend-pw", pv(fam_p("Tutti gli indicatori: trend annuo")$p))
put("wp3-holm-min", pv(min(fam3[ruolo == "secondario", p_holm])))
md3 <- rd(P3, "wp3_mdd.csv")
put("mdd-covid", num(row1(md3, parametro = "2020-21 meno 2015-19")$mdd_80, 2))
put("mdd-post", num(row1(md3, parametro = "2022-24 meno 2015-19")$mdd_80, 2))
put("mdd-trend", num(row1(md3, parametro = "trend annuo")$mdd_80, 3))
put("mdd-trend9", num(row1(md3, parametro = "trend su 9 anni")$mdd_80, 2))
sl <- rd(P3, "wp3_slopes.csv")
put("slope-lr", num(sl$lr, 2)); put("slope-p", pv(sl$p_mistura)); put("slope-sd", num(sl$ds_pendenza, 3))
s3 <- rd(P3, "wp3_sensitivity.csv")
s3_of <- function(id, par) row1(s3, id = id, parametro = par)
x <- s3_of("S2", "2020-21 meno 2015-19"); put_est("fixed-covid", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
put("fixed-f-p", pv(s3_of("S2", "omogeneita' tra anni (F)")$p))
x <- s3_of("S1", "2020-21 meno 2015-19"); put_est("out-covid", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- s3_of("S8", "2020-21 meno 2015-19"); put_est("unw-covid", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
lt <- rd(P3, "wp3_loo_trend.csv"); put("loo-trend-min", num(min(lt$trend_senza_coppia), 4)); put("loo-trend-max", num(max(lt$trend_senza_coppia), 4))
c3 <- rd(P3, "wp3_calibration.csv")
put("cal3-model", pct(c3$modello, 1)); put("cal3-cr1", pct(c3$cr1, 1)); put("cal3-wild", pct(c3$wild, 1))

# -----------------------------------------------------------------------------
# 7. Pesi del composito e correlazioni tra indicatori
# -----------------------------------------------------------------------------
ws <- rd(P2C, "weight_sensitivity.csv"); rk <- rd(P2C, "weight_rank_stability.csv")
SCH <- c(a05 = "flat_a0.5", a1 = "flat_a1", a5 = "flat_a5", h = "hier_a1")
for (k in names(SCH)) {
  x <- row1(ws, scheme = SCH[[k]]); y <- row1(rk, scheme = SCH[[k]])
  put(paste0("w", k, "-ci"), ci(x$intervallo_pesi_lo, x$intervallo_pesi_hi)); put(paste0("w", k, "-sig"), pct(x$quota_p_lt_005, 1))
  put(paste0("rk", k, "-sp"), num(y$spearman_mediana, 2)); put(paste0("rk", k, "-q"), pct(y$quota_cambio_quintile))
}
put("rk-n", int(rk$ospedali_anno[1]))
cs1 <- rd(P1, "correlation_summary.csv"); x <- row1(cs1, gruppo = "tutte le coppie")
put("cor-med", num(x$mediana, 3)); put("cor-q03", pct(x$quota_gt_03, 1)); put("cor-pairs", int(x$coppie))
put("pc1", pct(x$pca_quota_pc1)); put("pc1-exp", pct(x$pca_quota_attesa_indip)); put("pca-ind", int(x$pca_indicatori))
put("pca-obs", int(x$pca_osservazioni))
put("cor-med-dom", num(row1(cs1, gruppo = "stesso ambito")$mediana, 3))

# -----------------------------------------------------------------------------
# 8. Pertinenza della ricerca
# -----------------------------------------------------------------------------
sc <- rd(P4, "wp4_scalars.csv"); s_of <- function(k) row1(sc, chiave = k)
sv <- function(k) s_of(k)$valore
put("t-rows", int(sv("termini_righe"))); put("t-incl", int(sv("termini_inclusi")))
put("t-mesh", int(sv("termini_mesh"))); put("t-title", int(sv("termini_titolo")))
put("art-n", int(sv("articoli"))); put("art-pert", int(sv("articoli_pertinenti")))
put("art-nmin", int(sv("N_min"))); put("art-nmax", int(sv("N_max")))
put("mod-sd", num(sv("sd_S"), 2)); put("mod-units", int(sv("unita_22"))); put("mod-zero", int(sv("unita_zero")))
put("mod-zero-q", pct(sv("unita_zero") / sv("unita_22"))); put("mod-cells-zero", pct(sv("celle_S_zero_quota")))
put("mod-sp-mesh", num(sv("sp_mesh"), 2)); put("mod-sp-title", num(sv("sp_titolo"), 2)); put("mod-sp-raw", num(sv("sp_raw"), 2))
put("mod-sp-0514", num(sv("sp_0514"), 2)); put("mod-sp-1524", num(sv("sp_1524"), 2)); put("mod-r1519", num(sv("r_1519"), 2))
put("mod-between-win", pct(sv("quota_tra_finestre")))
put("mod-rel", num(sv("rel_S"), 2)); put("mod-w05", pct(sv("w05_quota"))); put("mod-smin", num(sv("S_min"), 1))
put("mod-beyond3", int(sv("celle_oltre3"))); put("q-sp", num(sv("sp_Q"), 2)); put("qf-sp", num(sv("sp_Qf"), 2))
put("q-k", int(sv("k_Q"))); put("qf-k", int(sv("k_Qf"))); put("pm-sd", num(sv("sd_media_coppia"), 2))
put("cal4-model", pct(sv("cal_modello"), 1)); put("cal4-cr1", pct(sv("cal_cr1"), 1)); put("cal4-wild", pct(sv("cal_wild"), 1))
bd <- rd(P4, "pertinence_by_domain.csv")
put("pert-stroke", pct(row1(bd, ambito_en = "Cerebrovascular")$quota_media_pct / 100, 2))
put("pert-copd", pct(row1(bd, ambito_en = "Respiratory")$quota_media_pct / 100, 2))
put("pert-onc", pct(row1(bd, ambito_en = "Oncology")$quota_media_pct / 100, 2))
put("pert-dig", pct(row1(bd, ambito_en = "Digestive")$quota_media_pct / 100, 2))
va <- rd(P4, "pertinence_validation.csv")
x <- row1(va, periodo = "2010-19", area = "totale"); put("val-prec", num(x$precisione_titolo, 2)); put("val-rec", num(x$recall_titolo, 2))
vp <- va[area == "totale" & periodo != "2010-19"]
put("val-prec-min", num(min(vp$precisione_titolo), 2)); put("val-prec-max", num(max(vp$precisione_titolo), 2))
low <- va[periodo == "2010-19" & area != "totale" & precisione_titolo < 0.8][order(area)]
stopifnot(identical(low$area, c("ARTERIOPATIA", "PARTO")))
put("val-art", num(row1(low, area = "ARTERIOPATIA")$precisione_titolo, 2)); put("val-birth", num(row1(low, area = "PARTO")$precisione_titolo, 2))
put("val-nlow", int(nrow(low)))
put("val-area-min", num(min(va[periodo == "2010-19" & area != "totale" & !area %in% low$area, precisione_titolo]), 2))
chy <- rd(P4, "pertinence_channels_year.csv"); cy <- function(a, v) row1(chy, anno = a)[[v]] / 100
for (a in c(2010, 2015, 2020, 2023)) put(paste0("mesh-", a), pct(cy(a, "mesh_major_pct")))
put("mesh-2024", pct(cy(2024, "mesh_major_pct"), 1))
put("tonly-2010", pct(cy(2010, "solo_titolo_pct"))); put("tonly-2020", pct(cy(2020, "solo_titolo_pct")))

# Modelli con il moderatore
m4 <- rd(P4, "wp4_models.csv"); m_of <- function(id, term) row1(m4, id = id, termine = term)
g <- m_of("M1", "S_z"); put_est("gs", g$stima, g$ci_lo, g$ci_hi, g$p, g$p_wild)
put("gs-se", num(g$se)); put("gs-secr1", num(g$se_cr1)); put("gs-cells", int(g$celle))
x <- m_of("M1e", "S_z"); put_est("gs-out", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- m_of("M1v", "S_z"); put_est("gs-vol", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- m_of("M1v", "vol"); put_est("vol", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- m_of("M1q", "Q_z"); put_est("gq", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- m_of("M1q", "S_z"); put("gs-q-est", num(x$stima))
x <- m_of("M1f", "Q_fwci_z"); put_est("gqf", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- m_of("M2", "WL_scarto_z"); put_est("gd", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- m_of("M2", "WL_media_z"); put_est("gd-mean", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- m_of("M2b", "WLb_scarto_z"); put_est("gd-1521", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- m_of("M2f", "WF_scarto_z"); put_est("gd-fut", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
put("gd-1521-cells", int(x$celle))
x <- m_of("M3a", "S_z"); put_est("side-ahc", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
x <- m_of("M3c", "S_z"); put_est("side-ctrl", x$stima, x$ci_lo, x$ci_hi, x$p, x$p_wild)
fam4 <- rd(P4, "wp4_family.csv")
h_of <- function(test) row1(fam4, test = test)$p_holm
put("h-out", pv(h_of("gamma_S: soli indicatori di esito"))); put("h-vol", pv(h_of("gamma_S al netto del volume relativo")))
put("h-q", pv(h_of("gamma_Q: qualita' (percentile di citazione)"))); put("h-d", pv(h_of("gamma_D: scarto della finestra t-3..t-1")))
prd <- rd(P4, "wp4_predicted.csv"); p_at <- function(q) row1(prd, riga = "differenza prevista", percentile = q)
for (q in c(10, 50, 90)) { x <- p_at(q); put_est(paste0("pred", q), x$stima, x$ci_lo, x$ci_hi, x$p); put(paste0("pred", q, "-s"), num(x$S_z, 2)) }
x <- row1(prd, riga = "90o meno 10o percentile"); put_est("pred-diff", x$stima, x$ci_lo, x$ci_hi, x$p)
md4 <- rd(P4, "wp4_mdd.csv")
put("gs-mdd", num(row1(md4, id = "M1", termine = "S_z")$mdd_80, 2)); put("gs-mdd-cr1", num(row1(md4, id = "M1", termine = "S_z")$mdd_80_cr1, 2))
put("gs-mdd-range", num(row1(md4, id = "M1", termine = "S_z")$mdd_80 * (p_at(90)$S_z - p_at(10)$S_z), 2))
put("gd-mdd", num(row1(md4, id = "M2", termine = "WL_scarto_z")$mdd_80, 2))
v4 <- rd(P4, "wp4_variance.csv"); vv <- function(k) row1(v4, componente = k)
put("v4-sum-m0", num(vv("coppia x area + coppia x indicatore")$M0, 3)); put("v4-sum-m1", num(vv("coppia x area + coppia x indicatore")$M1, 3))
put("v4-area", num(vv("coppia x area")$M1, 2)); put("v4-area-sd", num(sqrt(vv("coppia x area")$M1), 2))
# Sensibilita' (id X_*): numero, intervallo senza i terzili, IC tutti con lo zero
xs <- m4[grepl("^X_", id) & !grepl("_pm$", termine)]
stopifnot(nrow(xs) == uniqueN(xs$id))
xs0 <- xs[id != "X_ter"]
put("sens-n", int(nrow(xs))); put("sens-min", num(min(xs0$stima))); put("sens-max", num(max(xs0$stima)))
x <- m_of("X_ter", "T3"); put_est("ter", x$stima, x$ci_lo, x$ci_hi, x$p); put("ter-per-sd", num(x$per_ds))
for (k in c("X_mesh", "X_tit", "X_prec", "X_rel", "X_ext", "X_1524", "X_media", "X_0514", "X_noVS", "X_unw", "X_raw", "X_win", "X_sep")) {
  x <- xs[id == k]; stopifnot(nrow(x) == 1)
  kk <- paste0("s-", tolower(sub("^X_", "", k)))
  put_est(kk, x$stima, x$ci_lo, x$ci_hi, x$p); put(paste0(kk, "-pairs"), int(x$coppie)); put(paste0(kk, "-cells"), int(x$celle))
}
bp <- rd(P4, "wp4_between_pairs.csv")
x <- row1(bp, campione = "principale"); put_est("bp", x$stima, x$ci_lo, x$ci_hi, x$p)
put("bp-per-sd", num(x$stima * sv("sd_media_coppia"), 3))
x <- row1(bp, campione = "estensione"); put_est("bp-ext", x$stima, x$ci_lo, x$ci_hi, x$p)
x <- m_of("M1", "S_z_pm"); put_est("pm", x$stima, x$ci_lo, x$ci_hi, x$p)
lo4 <- rd(P4, "wp4_loo.csv"); put("gs-loo-min", num(min(lo4$gamma_S_senza_coppia))); put("gs-loo-max", num(max(lo4$gamma_S_senza_coppia)))

# -----------------------------------------------------------------------------
# 8b. stderror PNE contro errore standard binomiale del logit
# -----------------------------------------------------------------------------
# lo stderror PNE e' l'errore standard binomiale del logit del tasso aggiustato
se_r <- with(cells, c(se_a * sqrt(n_a * plogis(y_a) * (1 - plogis(y_a))), se_c * sqrt(n_c * plogis(y_c) * (1 - plogis(y_c)))))
put("se-ratio", num(median(se_r), 2))

# -----------------------------------------------------------------------------
# 9. Affermazioni qualitative del testo: se smettono di valere, la pipeline si
#    ferma e il testo va rivisto (non solo i numeri)
# -----------------------------------------------------------------------------
ex9 <- rd(P2, "excluded_ahc.csv")[motivo == "nessun controllo entro caliper nella regione"]
put("exc-n", int(nrow(ex9))); put("exc-npos", int(sum(ex9$delta_vs_regione > 0, na.rm = TRUE)))
mi <- rd(PM, "mlm_indicators.csv")
claims <- c(
  "nessuna differenza per indicatore significativa dopo BH" = all(mi$p_bh >= 0.05),
  "stima principale, esiti e processi non significativi" = e01$p >= 0.05 && e_of("E05")$p >= 0.05 && e_of("E06")$p >= 0.05,
  "nessun altro disegno significativo su tutti gli indicatori" = sum(oth$p < 0.05) == 0,
  "sugli esiti significativi solo full matching e nessun caliper" = identical(sort(oth_o[p < 0.05, id]), c("D06", "D11")),
  "con il modello significativo solo il disegno senza caliper" = identical(des_m[p < 0.05, disegno], "D11"),
  "confronto non aggiustato significativo" = d_of("D02")$p < 0.05,
  "nessun cambiamento nel tempo" = row1(per, contrasto = "omogeneita' tra anni (F)")$p >= 0.05 &&
    all(fam3[ruolo == "secondario", p] >= 0.05) && sl$p_mistura >= 0.05,
  "gamma_S non significativo e nessun secondario significativo dopo Holm" = g$p_wild >= 0.05 && all(fam4[ruolo == "secondario", p_holm] >= 0.05),
  "i due lati vanno nello stesso verso" = sign(m_of("M3a", "S_z")$stima) == sign(m_of("M3c", "S_z")$stima),
  "tutte le sensibilita' con IC che comprende lo zero" = all(xs$ci_lo < 0 & xs$ci_hi > 0),
  "volume relativo positivo e significativo" = m_of("M1v", "vol")$stima > 0 && m_of("M1v", "vol")$p < 0.05,
  "la maggior parte degli AHC esclusi fa meglio dei controlli della regione" = sum(ex9$delta_vs_regione > 0, na.rm = TRUE) > nrow(ex9) / 2,
  # aggiunte il 30/09/2026 con la revisione del testo
  "gli AHC abbinati ma fuori dal confronto hanno meno indicatori applicabili di ogni AHC del confronto" =
    max(ovl$k_pne) < min(main_ahc$k_pne),
  "gli AHC senza pronto soccorso sono tutti istituti specializzati fuori dal confronto" =
    all(ahc_in[dea == 0, codice] %in% ovl$codice),
  "l'estensione a tutte le celle comuni aggiunge solo istituti specializzati" =
    all(setdiff(unique(cells$codice_ahc), main_ahc$codice) %in% ovl$codice),
  "dopo il matching la quota di posti letto in day care e' meno bilanciata di prima" =
    abs(row1(bal, covariata = "share_day")$smd_dopo) > abs(row1(bal, covariata = "share_day")$smd_prima),
  "livello di emergenza: controlli piu' alti su tutte le coppie per gli istituti specializzati, non nelle 22" =
    row1(bal, covariata = "dea")$smd_dopo < 0 && mean(A2$dea[!k22] - C2$dea[!k22]) < 0 && mean(A2$dea[k22] - C2$dea[k22]) >= 0,
  "full matching e nessun caliper bilanciano peggio del disegno principale" =
    all(bdes[id %in% c("D06", "D11"), mean_abs_smd] > bdes[id == "D01", mean_abs_smd]),
  "i soli AHC del confronto con meno di 100 articoli nel 2010-14 sono Vanvitelli e Sassari" =
    setequal(unique(as.data.table(mod$moderatore)[principale == TRUE & N < 100, AHC]), c("AOUSSN_VANVITELLI", "AOUSSN_SASSARI")),
  "il set proprio sposta il composito verso gli AHC di poco e senza significativita'" =
    x_own$delta > bridge$stima[1] && x_own$p_t >= 0.05,
  "la stima pesata per la precisione e' piu' vicina a zero del composito" = abs(e01$stima) < abs(bridge$stima[1]),
  "lo stderror PNE coincide con l'errore standard binomiale del logit (rapporto mediano tra 0.95 e 1.05)" =
    abs(median(se_r) - 1) < 0.05)
if (!all(claims)) stop("Affermazioni del testo da rivedere: ", paste(names(claims)[!claims], collapse = "; "))
cat("Affermazioni qualitative del testo: tutte valide (", length(claims), ")\n")

# -----------------------------------------------------------------------------
# 10. Scrittura
# -----------------------------------------------------------------------------
keys <- sort(names(V))
tex <- c("% Generato da analysis_rev1/R/70_paper_numbers.R: non modificare a mano.",
         sprintf("%% %s, %d valori", format(Sys.time(), "%Y-%m-%d %H:%M"), length(keys)),
         "\\makeatletter",
         sprintf("\\@namedef{val@%s}{%s}", keys, unlist(V[keys])),
         "\\makeatother")
writeLines(tex, file.path(AUTO, "numbers.tex"), useBytes = TRUE)
cat(sprintf("Step 70: %d valori in %s\n", length(keys), file.path(AUTO, "numbers.tex")))
