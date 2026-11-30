# =============================================================================
# analysis_rev1 — Manoscritto, step 71: tabelle
# =============================================================================
# Scrive in manuscript/auto/tabs/ il corpo delle tabelle
# (ambiente tabular, booktabs); titolo e note restano nel .tex del manoscritto.
# Legge solo file di outputs/ e data/. Aggiunto il 30/09/2026.
# =============================================================================

source("R/lib_paper.R")

# -----------------------------------------------------------------------------
# Tabella 1 — flusso degli indicatori
# -----------------------------------------------------------------------------
flow <- rd(P1, "indicator_flow.csv")
# Come nella versione finale del paper (modificata a mano il 3/11/2026), l'esclusione
# del tempo di attesa (codice 68) e' unita alla riga degli indicatori di area.
stopifnot(nrow(flow) == 6)
flow_t <- flow[-4, ]
flow_t$esclusi[3] <- paste(flow$esclusi[3], flow$esclusi[4], sep = ", ")
flow_t$n[3]       <- flow$n[4]
FLOW_EN <- c("PNE indicators, 2025 edition", "Selected in the clinical domains of the study",
             "Area-level indicators (hospital not identifiable)",
             "No hospital-level risk-adjusted rate", "Duplicates (2020--2024 versions, 120-day window)")
stopifnot(nrow(flow_t) == length(FLOW_EN))
tex_tabular("tab_flow.tex", "@{}lll@{}",
            "Step & Excluded (PNE codes) & Indicators \\\\",
            cbind(FLOW_EN, ifelse(is.na(flow_t$esclusi), "", flow_t$esclusi), int(flow_t$n)))

# -----------------------------------------------------------------------------
# Tabella 2 — bilanciamento del disegno principale
# -----------------------------------------------------------------------------
bal <- rd(P2, "balance_main.csv")
COV_EN <- c(log_beds = "Beds (log)", log_wards = "Wards (log)", share_day = "Day-care share of beds",
            k_pne = "Applicable PNE indicators", log_vol_pne = "PNE volume (log)",
            n_alta_spec = "High-specialty disciplines$^\\dagger$", share_icu = "Intensive-care share of beds$^\\dagger$",
            dea = "Emergency-network level$^\\dagger$")
stopifnot(setequal(bal$covariata, names(COV_EN)))
bal <- bal[match(names(COV_EN), covariata)]
tex_tabular("tab_balance.tex", "@{}lrrrr@{}",
            "Covariate (2015) & SMD before & SMD after & Variance ratio after & KS after \\\\",
            cbind(COV_EN, num(bal$smd_prima, 2), num(bal$smd_dopo, 2), num(bal$vr_dopo, 2), num(bal$ks_dopo, 2)))

# -----------------------------------------------------------------------------
# Tabella 3 — stime principali (composito descrittivo e modello)
# -----------------------------------------------------------------------------
est <- rd(PM, "mlm_estimates.csv"); rob <- rd(PM, "mlm_robust.csv"); bridge <- rd(PM, "mlm_bridge.csv")
pm2 <- row1(rd(P2C, "paired_main.csv"), pesi = "uguali")
W <- c(comp = "pesi del composito", eq = "indicatori a pesi uguali")
e_of <- function(id, w = "comp") row1(est, id = id, estimando = W[[w]])
pw_of <- function(k, par) { r <- rob[rob$id == k & rob$parametro == par]; if (nrow(r)) r$p_wild else NA }
mk <- function(lab, x, pw = NA) c(lab, int(x$coppie), int(x$celle), num(x$stima), cib(x$ci_lo, x$ci_hi), pv(x$p), pv(pw))
e01 <- e_of("E01")
comp_row <- c("Composite: equal weights, standardised rates", int(pm2$n_pairs), int(e01$celle),
              num(bridge$stima[1]), cib(bridge$ci_lo[1], bridge$ci_hi[1]), pv(bridge$p[1]), "")
rows <- rbind(
  comp_row,
  mk("Model: composite weights (primary)", e01, pw_of("E01", "pesi del composito")),
  mk("Model: every indicator weighted equally", e_of("E01", "eq"), pw_of("E01", "indicatori a pesi uguali")),
  mk("Model without the known sampling variances", e_of("E03")),
  mk("Model on the log odds ratio scale$^\\ddagger$", e_of("E04")),
  mk("Outcome indicators only", e_of("E05"), pw_of("E05", "pesi del composito (esiti)")),
  mk("Process indicators only", e_of("E06"), pw_of("E06", "pesi del composito (processi)")),
  mk("All common cells (extension)", e_of("E07")))
tex_tabular("tab_main.tex", "@{}lrrrlll@{}",
            "Specification & Pairs & Cells & Estimate & 95\\% CI & $p$ & $p$ (wild) \\\\",
            rows, groups = c("Descriptive", "Precision-weighted multilevel model", NA, NA, NA, "Subsets and extension", NA, NA))

# -----------------------------------------------------------------------------
# Tabella 4 — componenti di varianza
# -----------------------------------------------------------------------------
vr <- rd(PM, "mlm_variance.csv")
COMP <- c("coppia" = "Pair", "coppia x indicatore, costante" = "Pair $\\times$ indicator, constant",
          "coppia x indicatore, AR(1)" = "Pair $\\times$ indicator, AR(1)", "coppia x anno" = "Pair $\\times$ year",
          "cella" = "Cell", "campionaria (media delle varianze note)" = "Sampling (mean known variance)")
NAT <- c("persistent", "persistent", "decaying", "transient", "transient", "sampling")
vq <- function(mod, comp, what) row1(vr, modello = mod, componente = comp)[[what]]
M3 <- c("E01 tutti gli indicatori", "E05 esiti", "E06 processi")
rows <- t(sapply(seq_along(COMP), function(j) {
  cc <- names(COMP)[j]
  c(COMP[[j]], NAT[j], num(vq(M3[1], cc, "ds"), 2), pct(vq(M3[1], cc, "quota"), 1),
    pct(vq(M3[2], cc, "quota"), 1), pct(vq(M3[3], cc, "quota"), 1))
}))
tex_tabular("tab_variance.tex", "@{}llrrrr@{}",
            "Component & Nature & SD & \\multicolumn{3}{c@{}}{Share of variance} \\\\ \\cmidrule(l){4-6} & & (all) & All & Outcomes & Processes \\\\",
            rows)

# -----------------------------------------------------------------------------
# Tabella 5 — cambiamento nel tempo
# -----------------------------------------------------------------------------
per <- rd(PM, "mlm_periods.csv"); fam3 <- rd(P3, "wp3_family.csv"); md3 <- rd(P3, "wp3_mdd.csv"); sl <- rd(P3, "wp3_slopes.csv")
f3 <- function(t) row1(fam3, test = paste0("Tutti gli indicatori: ", t))
yrF <- row1(per, contrasto = "omogeneita' tra anni (F)")
rw <- function(lab, c3, t3, m3) {
  x <- row1(per, contrasto = c3); f <- f3(t3)
  c(lab, num(x$stima, if (c3 == "trend annuo") 4 else 3), cib(x$ci_lo, x$ci_hi), pv(x$p), pv(f$p), pv(f$p_holm),
    num(row1(md3, parametro = m3)$mdd_80, if (c3 == "trend annuo") 3 else 2))
}
rows <- rbind(
  c("Homogeneity across years ($F$)", num(yrF$stima, 2), "", pv(yrF$p), "", pv(row1(fam3, ruolo = "primario")$p_holm), ""),
  rw("2020--21 vs 2015--19", "2020-21 meno 2015-19", "2020-21 meno 2015-19", "2020-21 meno 2015-19"),
  rw("2022--24 vs 2015--19", "2022-24 meno 2015-19", "2022-24 meno 2015-19", "2022-24 meno 2015-19"),
  rw("Linear trend (per year)", "trend annuo", "trend annuo", "trend annuo"),
  c("Variance of pair slopes (LR)", num(sl$lr, 2), "", pv(sl$p_mistura), "",
    pv(f3("varianza delle pendenze di coppia (LR)")$p_holm), ""))
tex_tabular("tab_time.tex", "@{}lrllllr@{}",
            "Test & Estimate & 95\\% CI & $p$ & $p$ (wild) & $p$ (Holm) & MDD \\\\", rows)

# -----------------------------------------------------------------------------
# Tabella 6 — nuova misura di pertinenza per ambito
# -----------------------------------------------------------------------------
bd <- rd(P4, "pertinence_by_domain.csv")[!is.na(indicatori_41)][order(-quota_media_pct)]
tex_tabular("tab_pert_domain.tex", "@{}lrrrr@{}",
            "Clinical domain & Indicators & Pertinent share (\\%) & With any (\\%) & Pertinent articles \\\\",
            cbind(bd$ambito_en, int(bd$indicatori_41), num(bd$quota_media_pct, 2), num(bd$non_zero_pct, 1), int(bd$articoli_1524)))

# -----------------------------------------------------------------------------
# Tabella 7 — famiglia di test della pertinenza
# -----------------------------------------------------------------------------
fam4 <- rd(P4, "wp4_family.csv")
TEST_EN <- c("gamma_S: specializzazione 2010-14, tutti gli indicatori" = "$\\gamma_S$: specialisation 2010--14, all indicators",
             "gamma_S: soli indicatori di esito" = "$\\gamma_S$: outcome indicators only",
             "gamma_S al netto del volume relativo" = "$\\gamma_S$: net of relative volume",
             "gamma_Q: qualita' (percentile di citazione)" = "$\\gamma_Q$: research quality (citation percentile)",
             "gamma_D: scarto della finestra t-3..t-1" = "$\\gamma_D$: change in the $t-3..t-1$ window")
stopifnot(setequal(fam4$test, names(TEST_EN)))
tex_tabular("tab_family.tex", "@{}llrllll@{}",
            "Role & Test & Estimate & 95\\% CI & $p$ (model) & $p$ (wild) & $p$ (Holm) \\\\",
            cbind(ifelse(fam4$ruolo == "primario", "Primary", "Secondary"), TEST_EN[fam4$test], num(fam4$stima),
                  cib(fam4$ci_lo, fam4$ci_hi), pv(fam4$p_modello), pv(fam4$p_wild),
                  ifelse(fam4$ruolo == "primario", "", pv(fam4$p_holm))))

# -----------------------------------------------------------------------------
# Appendice A1 — i 41 indicatori: affidabilita' e differenza stimata
# -----------------------------------------------------------------------------
app <- rd(P1, "indicator_appendix.csv")[included == TRUE]
areas <- fread("data/pertinence_areas.csv", encoding = "UTF-8")
rel <- rd(PM, "reliability_by_indicator.csv"); mi <- rd(PM, "mlm_indicators.csv")
A <- merge(merge(merge(app[, .(cod, domain, tipo)], areas[, .(cod, area_en)], by = "cod"),
                 rel[, .(cod, lambda_mediana)], by = "cod"), mi[, .(cod, coppie, stima, ci_lo, ci_hi)], by = "cod")
stopifnot(nrow(A) == nrow(app), all(as.character(A$cod) %in% names(IND_EN)))
A <- A[order(match(domain, names(DOMAIN_EN)), cod)]
tex_tabular("tab_indicators.tex", "@{}rp{8.2cm}lrrrl@{}",
            "Code & Indicator & Type & Reliability & Pairs & Estimate & 95\\% CI \\\\",
            cbind(A$cod, IND_EN[as.character(A$cod)], TYPE_EN[A$tipo], num(A$lambda_mediana, 2),
                  int(A$coppie), num(A$stima, 2), cib(A$ci_lo, A$ci_hi, 2)),
            groups = ifelse(!duplicated(A$domain), DOMAIN_EN[A$domain], NA))

# -----------------------------------------------------------------------------
# Appendice A2 — i 16 disegni di matching (stimatore composito comune)
# -----------------------------------------------------------------------------
de <- rd(P2, "design_effects.csv")
DES_EN <- c(D01 = "Main: optimal 1:1, exact region, caliper 0.5 SD, covariates M2",
            D02 = "Region only: all controls in the region, equal weights",
            D03 = "M1: region and beds", D04 = "M3: M2 plus high specialty, intensive care, emergency level",
            D16 = "M3 with exact emergency level within region",
            D05 = "Nearest neighbour 1:1 with replacement", D06 = "Optimal full matching",
            D07 = "Coarsened exact matching (region, beds, PNE indicators)",
            D08 = "Entropy balancing (region and M2 covariates)", D09 = "Genetic matching 1:1, QQ balance criterion",
            D10 = "Caliper 0.25 SD", D11 = "No caliper: all AHCs", D12 = "Macro-area fallback for AHCs without a regional control",
            D13 = "Entropy balancing on all AHCs", D14 = "Pool including academic, IRCCS, same-company or private controls",
            D15 = "Excluding controls of companies with $\\geq 10$ university physicians")
GR_EN <- c(principale = "Main design", covariate = "Covariate specification", metodo = "Matching method",
           supporto = "Common support", pool = "Control pool")
ids <- unique(de$id); stopifnot(setequal(ids, names(DES_EN)))
tt <- de[indicatori == "tutti"][match(ids, id)]; oo <- de[indicatori == "esito"][match(ids, id)]
# bilanciamento dopo il matching: media degli SMD assoluti sulle otto covariate di M3 (aggiunta il 30/09/2026)
bdes <- rd(P2, "balance_designs.csv")[match(ids, id)]; stopifnot(!anyNA(bdes$mean_abs_smd))
tex_tabular("tab_designs.tex", "@{}lp{5.6cm}rrrll@{}",
            "& Design & AHCs & Controls & Mean $|$SMD$|$ & All indicators & Outcome indicators \\\\",
            cbind(ids, DES_EN[ids], int(tt$n_ahc), int(tt$n_ctrl), num(bdes$mean_abs_smd, 2),
                  paste(num(tt$delta), cib(tt$ci_lo, tt$ci_hi)), paste(num(oo$delta), cib(oo$ci_lo, oo$ci_hi))),
            groups = ifelse(!duplicated(tt$gruppo), GR_EN[tt$gruppo], NA))

# -----------------------------------------------------------------------------
# Appendice A3 — pesi comuni casuali: differenza di gruppo e graduatorie
# -----------------------------------------------------------------------------
ws <- rd(P2C, "weight_sensitivity.csv"); rk <- rd(P2C, "weight_rank_stability.csv")
SCH_EN <- c(flat_a0.5 = "Dirichlet(0.5): dispersed weights", flat_a1 = "Dirichlet(1): uniform on the simplex",
            flat_a5 = "Dirichlet(5): close to equal weights", hier_a1 = "Hierarchical Dirichlet(1): domains, then indicators")
ws <- ws[match(names(SCH_EN), scheme)]; rk <- rk[match(names(SCH_EN), scheme)]
tex_tabular("tab_weights.tex", "@{}lrlrrr@{}",
            "Weighting scheme & Equal weights & Weight-sensitivity interval & $p<0.05$ & Rank correlation & Quintile change \\\\",
            cbind(SCH_EN, num(ws$delta_pesi_uguali), cib(ws$intervallo_pesi_lo, ws$intervallo_pesi_hi), pct(ws$quota_p_lt_005, 1),
                  num(rk$spearman_mediana, 2), pct(rk$quota_cambio_quintile)))

# -----------------------------------------------------------------------------
# Appendice A4 — sensibilita' della dinamica
# -----------------------------------------------------------------------------
s3 <- rd(P3, "wp3_sensitivity.csv")
AN_EN <- c(S0 = "Main specification", S1 = "Outcome indicators only", S2 = "Fixed set of indicators present in all years",
           S3 = "Pairs observed in all ten years", S4 = "Excluding 2020 and 2021", S5 = "Design M3",
           S6 = "Design M3 with exact emergency level", S7 = "All common cells (extension)", S8 = "Unweighted")
stopifnot(setequal(unique(s3$id), names(AN_EN)))
g3 <- function(k, par) { x <- s3[s3$id == k & s3$parametro == par]; if (!nrow(x) || is.na(x$stima)) c("", "") else
  c(num(x$stima, if (par == "trend annuo") 4 else 3), pv(x$p_wild)) }
rows <- t(sapply(names(AN_EN), function(k) {
  n <- unique(s3[id == k, coppie])
  c(AN_EN[[k]], int(n), g3(k, "2020-21 meno 2015-19"), g3(k, "2022-24 meno 2015-19"), g3(k, "trend annuo"))
}))
tex_tabular("tab_time_sens.tex", "@{}lrrlrlrl@{}",
            "Analysis & Pairs & \\multicolumn{2}{c}{2020--21 vs 2015--19} & \\multicolumn{2}{c}{2022--24 vs 2015--19} & \\multicolumn{2}{c@{}}{Trend per year} \\\\ \\cmidrule(lr){3-4} \\cmidrule(lr){5-6} \\cmidrule(l){7-8} & & Est. & $p$ & Est. & $p$ & Est. & $p$ \\\\",
            rows)

# -----------------------------------------------------------------------------
# Appendice A5 — pertinenza per area clinica
# -----------------------------------------------------------------------------
ba <- rd(P4, "pertinence_by_area.csv")
ba <- merge(ba, unique(areas[, .(area, area_en)]), by = "area")[order(-articoli_1014)]
tex_tabular("tab_pert_area.tex", "@{}p{5.0cm}lrrlrr@{}",
            "Clinical area & Indicators & Articles 2010--14 & AHCs with none & Activity index & Precision & Recall \\\\",
            cbind(ba$area_en, gsub(" ", ", ", ba$indicatori), int(ba$articoli_1014), int(ba$ahc22_zero_1014),
                  sprintf("%s (%s--%s)", num(ba$ai_mediana_22, 2), num(ba$ai_p10_22, 2), num(ba$ai_p90_22, 2)),
                  num(ba$precisione_titolo, 2), num(ba$recall_titolo, 2)))

# -----------------------------------------------------------------------------
# Appendice A6 — sensibilita' della moderazione
# -----------------------------------------------------------------------------
m4 <- rd(P4, "wp4_models.csv")
SENS_EN <- c(X_mesh = "Measure: MeSH channel only", X_tit = "Measure: title channel only",
             X_raw = "Measure: no shrinkage, $\\log\\{(n+0.5)/(E+0.5)\\}$", X_win = "Measure: $S$ truncated at $\\pm 3$ SD",
             X_ter = "Measure: tertiles of $S$ (top vs bottom, per SD)",
             X_prec = "Measure: without areas with title precision $<0.8$$^\\ast$",
             X_0514 = "Period: 2005--14", X_1524 = "Period: 2015--24 (contemporaneous)",
             X_media = "Period: mean of the $t-3..t-1$ windows", X_noVS = "Sample: without the two AHCs with $<100$ articles in 2010--14",
             X_rel = "Sample: units with data weight $\\geq 0.5$", X_ext = "Sample: all common cells (extension)",
             X_sep = "Areas: hip, knee and shoulder replacement separate", X_unw = "Weights: unweighted model")
xs <- m4[grepl("^X_", id) & !grepl("_pm$", termine)]
stopifnot(setequal(xs$id, names(SENS_EN)))
xs <- xs[match(names(SENS_EN), id)]
tex_tabular("tab_pert_sens.tex", "@{}lrrrll@{}",
            "Sensitivity analysis & Pairs & Cells & Estimate & 95\\% CI & $p$ \\\\",
            cbind(SENS_EN, int(xs$coppie), int(xs$celle), num(xs$per_ds), cib(xs$ci_lo / (xs$stima / xs$per_ds), xs$ci_hi / (xs$stima / xs$per_ds)),
                  pv(xs$p)))

# -----------------------------------------------------------------------------
# Appendice A7 — AHC senza un controllo comparabile nella regione
# -----------------------------------------------------------------------------
ex <- rd(P2, "excluded_ahc.csv")[motivo == "nessun controllo entro caliper nella regione"][order(-posti_letto)]
HOSP_EN <- c("Ospedale San Giovanni Battista Molinette" = "Molinette, Turin",
             "Azienda Ospedale - Universita' Padova" = "University Hospital of Padua",
             "Irccs Ospedale Policlinico San Martino" = "San Martino Polyclinic, Genoa",
             "Azienda Ospedaliero-Universitaria" = "University Hospital of Parma",
             "Irccs Policlinico S. Orsola" = "Sant'Orsola Polyclinic, Bologna",
             "Azienda Ospedaliero-Universitaria Pisana" = "University Hospital of Pisa",
             "Az. Ospedaliero - Universitaria Careggi" = "Careggi University Hospital, Florence",
             "Stabilimento Umberto I - G. M. Lancisi" = "Umberto I--Lancisi, Ancona",
             "Consorziale Policlinico Bari" = "Bari Polyclinic")
REG_EN <- c(Piemonte = "Piedmont", Veneto = "Veneto", Liguria = "Liguria", "Emilia-Romagna" = "Emilia-Romagna",
            Toscana = "Tuscany", Marche = "Marche", Puglia = "Apulia")
ex[, nome := HOSP_EN[gsub("  +", " ", trimws(namehosp))]]
stopifnot(nrow(ex) == 9, !anyNA(ex$nome), all(ex$regione_nome %in% names(REG_EN)))
tex_tabular("tab_excluded.tex", "@{}lllrr@{}",
            "Hospital & Region & Beds (2015) & Largest control in region & vs regional controls \\\\",
            cbind(ex$nome, REG_EN[ex$regione_nome], int(ex$posti_letto), int(ex$max_posti_letto_regione), num(ex$delta_vs_regione)))

cat("Step 71: tabelle scritte in", file.path(AUTO, "tabs"), "\n")
