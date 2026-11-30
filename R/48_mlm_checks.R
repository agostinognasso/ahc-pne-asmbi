# =============================================================================
# analysis_rev1 — D5 (d) Step 48: test automatici
# =============================================================================
# Output: outputs/mlm/checks_mlm.txt
# =============================================================================

checksM <- tibble(id = character(), descrizione = character(),
                  esito = logical(), dettaglio = character())
add_checkM <- function(id, descrizione, esito, dettaglio) {
  checksM <<- bind_rows(checksM, tibble(id = id, descrizione = descrizione,
                                        esito = isTRUE(esito), dettaglio = dettaglio))
}

# ML1 — stderror: nessuna sentinella residua, invariato nelle altre celle
ns <- cells[sentinella == FALSE]
add_checkM("ML1", "Stderror: nessun valore sentinella residuo; nelle celle non sentinella coincide con lo stderror PNE",
           max(cells$se) < SE_SENTINEL && identical(ns$se, ns$stderror) &&
             all(cells[sentinella == TRUE]$stderror > SE_SENTINEL | cells[sentinella == TRUE]$tasso_adj %in% c(0, 100)),
           sprintf("%d sentinelle ricalcolate (stderror PNE da %.0f a %.0f); se massimo dopo la correzione %.2f",
                   sum(cells$sentinella), min(cells[sentinella == TRUE]$stderror),
                   max(cells[sentinella == TRUE]$stderror), max(cells$se)))

# ML2 — logit standardizzati = wp1_z(scale = "logit"); media 0 e DS 1 sul riferimento
# Confronto riga per riga: il file PNE ha un codice (20005601, struttura privata fuori dal
# riferimento e dalle coppie) con due righe per anno, quindi le chiavi non sono uniche
zl_wp1 <- as.data.table(wp1_z(long %>% filter(included), ref_public, scale = "logit"))
same_rows <- nrow(zl_wp1) == nrow(cells) && identical(zl_wp1$codice, cells$codice) &&
  identical(zl_wp1$anno, cells$anno) && identical(as.numeric(zl_wp1$cod), as.numeric(cells$cod))
dmax <- if (same_rows) max(abs(zl_wp1$z - cells$zl)) else NA_real_
mom2 <- cells[ref == TRUE, .(m = mean(zl), s = sd(zl)), by = .(anno, cod)]
n_dupkey <- nrow(cells[, .N, by = .(codice, anno, cod)][N > 1])
add_checkM("ML2", "Logit standardizzati identici a wp1_z(scale = 'logit') (riga per riga); media 0 e DS 1 sul riferimento in ogni indicatore-anno",
           same_rows && dmax < 1e-10 && max(abs(mom2$m)) < 1e-10 && max(abs(mom2$s - 1)) < 1e-10,
           sprintf("%d celle; scarto massimo %.1e; |media| max %.1e; |DS - 1| max %.1e; chiavi duplicate (codice 20005601, privato) %d",
                   nrow(cells), dmax, max(abs(mom2$m)), max(abs(mom2$s - 1)), n_dupkey))

# ML3 — celle appaiate di D01 = celle comuni di WP2; il composito sulle celle principali riproduce S08
pairs_wp2 <- wp1_pairs(readRDS(file.path(OUT2, "matched_data_full.rds")))
pd_wp2 <- as.data.table(wp1_pair_diffs(z_main, pairs_wp2))[, .(codice_ahc = pairs_wp2$codice_ahc[match(subclass, pairs_wp2$subclass)], anno, cod)]
key <- function(x) paste(x$codice_ahc, x$anno, x$cod)
comp_dm <- DM[, .(dd = mean(d)), by = .(pid, anno)][, .(dp = mean(dd)), by = pid][, mean(dp)]
s08 <- comp_sens$delta[comp_sens$id == "S08"]
add_checkM("ML3", "Celle appaiate di D01 = celle comuni del composito di WP2 (stesse chiavi); il composito calcolato sulle celle principali riproduce S08 di WP2",
           setequal(key(DA), key(pd_wp2)) && nrow(DA) == nrow(pd_wp2) && abs(comp_dm - s08) < 1e-10,
           sprintf("%d celle comuni (WP2: %d); composito sulle %d celle principali %.6f, S08 %.6f",
                   nrow(DA), nrow(pd_wp2), nrow(DM), comp_dm, s08))

# ML4 — la REML a blocchi riproduce metafor::rma.mv: struttura CS sulla principale
# (C01 contro X01), costante + AR sui processi (E06 contro X06)
cmp_fit <- function(a, b) {
  nm <- names(a$coef)
  c(ll = abs(a$logLik - b$logLik), comp = max(abs(a$sigma2 - b$sigma2)),
    coef = max(abs(a$coef - b$coef[nm])), se = max(abs(sqrt(diag(a$vcov)) - sqrt(diag(b$vcov))[nm])))
}
v_cs <- cmp_fit(fits$C01, fits$X01); v_ar <- cmp_fit(fits$E06, fits$X06)
tol  <- c(ll = 0.01, comp = 2e-3, coef = 1e-3, se = 1e-4)
add_checkM("ML4", "REML a blocchi = metafor::rma.mv (log-verosimiglianza, componenti, coefficienti, SE): struttura CS sulla principale, costante + AR(1) sui processi",
           all(v_cs <= tol) && all(v_ar <= tol),
           sprintf("scarti CS: logLik %.1e, componenti %.1e, coefficienti %.1e, SE %.1e | costante + AR: %.1e, %.1e, %.1e, %.1e | tolleranze %s",
                   v_cs[["ll"]], v_cs[["comp"]], v_cs[["coef"]], v_cs[["se"]],
                   v_ar[["ll"]], v_ar[["comp"]], v_ar[["coef"]], v_ar[["se"]],
                   paste(names(tol), tol, sep = " ", collapse = ", ")))

# ML5 — gli estimandi sono medie delle differenze per indicatore
e_main <- est %>% filter(id == "E01")
add_checkM("ML5", "Intercetta a somma zero = media semplice delle differenze per indicatore; stima principale = media con i pesi del composito (pesi con somma 1)",
           abs(mean(ind_eff$stima) - e_main$stima[e_main$estimando == "indicatori a pesi uguali"]) < 1e-10 &&
             abs(sum(ind_eff$omega * ind_eff$stima) - e_main$stima[e_main$estimando == "pesi del composito"]) < 1e-10 &&
             abs(sum(ind_eff$omega) - 1) < 1e-12,
           sprintf("pesi uguali %.6f = %.6f; pesi del composito %.6f = %.6f",
                   mean(ind_eff$stima), e_main$stima[e_main$estimando == "indicatori a pesi uguali"],
                   sum(ind_eff$omega * ind_eff$stima), e_main$stima[e_main$estimando == "pesi del composito"]))

# ML6 — calibrazione dei test sotto H0 simulata dal modello stimato
cal_main <- mlm_calibrate(DM, g01, L01, DM$v, f01$sigma2, nsim = 400, B = 399)
cal_eq   <- mlm_calibrate(DM, g01, mlm_L(f01, DM), DM$v, f01$sigma2, nsim = 400, B = 399, seed = 2028)
# tassi di rifiuto, anche per il manoscritto (R/70_paper_numbers.R); aggiunto il 30/09/2026
write.csv(data.frame(estimando = c("pesi del composito", "indicatori a pesi uguali"), rbind(cal_main, cal_eq)),
          file.path(OUTM, "mlm_calibration.csv"), row.names = FALSE)
add_checkM("ML6", "Calibrazione (400 simulazioni sotto H0 dal modello E01): tasso di rifiuto al 5% del t del modello e del wild bootstrap tra 2.5% e 8% (estimando principale)",
           all(cal_main[c("modello", "wild")] >= 0.025 & cal_main[c("modello", "wild")] <= 0.08),
           sprintf("principale: modello %.3f, CR1 %.3f, wild %.3f | pesi uguali: modello %.3f, CR1 %.3f, wild %.3f",
                   cal_main["modello"], cal_main["cr1"], cal_main["wild"],
                   cal_eq["modello"], cal_eq["cr1"], cal_eq["wild"]))

# ML7 — senza varianze note, struttura CS: REML a blocchi e lme4 danno le stesse stime
# (solo processi, per rapidita')
x6r <- fits$X16
x6l <- suppressMessages(mlm_lmer(DM[tipo == "processo"]))   # stima al bordo: varianza coppia x anno = 0
cs4 <- c("pair", "pair_ind", "pair_year", "cell")
add_checkM("ML7", "Modello non pesato, struttura CS: REML a blocchi e lme4 danno la stessa stima e le stesse componenti di varianza (indicatori di processo)",
           abs(x6r$coef[["b0"]] - x6l$coef[["b0"]]) < 1e-3 &&
             max(abs(x6r$sigma2[cs4] - x6l$sigma2[cs4]) / pmax(x6l$sigma2[cs4], 1e-3)) < 0.05,
           sprintf("b0 %.5f (REML a blocchi) e %.5f (lme4); varianze %s e %s",
                   x6r$coef[["b0"]], x6l$coef[["b0"]],
                   paste(sprintf("%.4f", x6r$sigma2[cs4]), collapse = "/"),
                   paste(sprintf("%.4f", x6l$sigma2[cs4]), collapse = "/")))

# ML8 — la cella Vanvitelli 2015 (n = 2, tasso 46%) non guida la stima
iv <- setNames(influence$valore, influence$misura)
add_checkM("ML8", "Cella Vanvitelli 2015 (indicatore 204): peso GLS minore della cella mediana; toglierla sposta la stima di meno di 0.01 (criterio fissato prima della stima)",
           iv[["cella Vanvitelli 2015: peso nel modello / cella mediana"]] < 1 &&
             abs(iv[["stima senza la cella Vanvitelli 2015"]] - iv[["stima principale"]]) < 0.01,
           sprintf("peso / mediana: %.2f nel modello, %.2f nel composito; stima %.4f, senza la cella %.4f",
                   iv[["cella Vanvitelli 2015: peso nel modello / cella mediana"]],
                   iv[["cella Vanvitelli 2015: peso nel composito / cella mediana"]],
                   iv[["stima principale"]], iv[["stima senza la cella Vanvitelli 2015"]]))

# ML9 — riproducibilita' del bootstrap
w_a <- mlm_wild(g01, L01, B = 999, seed = 11); w_b <- mlm_wild(g01, L01, B = 999, seed = 11)
add_checkM("ML9", "Wild bootstrap riproducibile con seed fisso",
           identical(w_a$p, w_b$p), sprintf("p = %.4f e %.4f (B = 999)", w_a$p, w_b$p))

# ML10 — affidabilita': tau2 stimato in ogni indicatore-anno, lambda in [0, 1]
add_checkM("ML10", "Affidabilita': tau2 stimato (REML o DerSimonian-Laird) in tutti gli indicatori-anno; lambda in [0, 1] e mai mancante",
           nrow(tau) == uniqueN(cells[ref == TRUE, .(anno, cod)]) && !anyNA(tau$tau2) && !anyNA(lam$lambda) &&
             all(lam$lambda >= 0 & lam$lambda <= 1),
           sprintf("%d indicatori-anno: REML %d, DL %d, mancanti %d; tau2 = 0 in %d",
                   nrow(tau), sum(tau$metodo == "REML", na.rm = TRUE), sum(tau$metodo == "DL", na.rm = TRUE),
                   sum(is.na(tau$tau2)), sum(tau$tau2 < 1e-6, na.rm = TRUE)))

# ML11 — disegni: il modello usa le coppie e le coppie-anno del composito di WP2
wp2_n <- read.csv(file.path(OUT2, "design_effects.csv")) %>% filter(indicatori == "tutti") %>%
  distinct(id, n_ahc, n_pair_years)
des_n <- des_mlm %>% left_join(wp2_n, by = c("disegno" = "id"))
add_checkM("ML11", "Disegni (D01 e i 5 di confronto): il modello usa le stesse coppie e coppie-anno del composito di WP2 (design_effects.csv)",
           nrow(des_n) == 1 + length(MLM_DESIGNS) && nrow(wp2_n) == n_distinct(wp2_n$id) &&
             all(des_n$coppie == des_n$n_ahc) && all(des_n$coppie_anno == des_n$n_pair_years),
           paste(sprintf("%s %d/%d coppie, %d/%d coppie-anno", des_n$disegno, des_n$coppie, des_n$n_ahc,
                         des_n$coppie_anno, des_n$n_pair_years), collapse = "; "))

# ML12 — la REML della principale non dipende dai valori iniziali; tutte le REML a
# blocchi di 42 convergono
f01b <- mlm_reml(DM, start = c(pair = 0.3, pair_ind = 0.2, pair_ind_ar = 0.8, phi = 0.2, pair_year = 0.2, cell = 0.6))
e01b <- sum(mlm_L(f01b, DM, mlm_omega(DM)) * f01b$coef)
conv <- unlist(lapply(fits, `[[`, "convergence"))
add_checkM("ML12", "REML a blocchi della principale da valori iniziali diversi: stessa log-verosimiglianza, stesse componenti, stessa stima; tutte le REML a blocchi convergono",
           abs(f01b$logLik - f01$logLik) < 1e-3 && max(abs(f01b$sigma2 - f01$sigma2)) < 2e-3 &&
             abs(e01b - sum(L01 * f01$coef)) < 1e-4 && all(conv == 0),
           sprintf("logLik %.4f e %.4f; phi %.4f e %.4f; stima %.5f e %.5f; REML a blocchi convergenti %d su %d",
                   f01$logLik, f01b$logLik, f01$sigma2[["phi"]], f01b$sigma2[["phi"]], sum(L01 * f01$coef), e01b,
                   sum(conv == 0), length(conv)))

reportM <- c(sprintf("Test automatici D5 (d), modello multilivello — %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             sprintf("[%s] %s  %s\n        %s", ifelse(checksM$esito, "PASS", "FAIL"),
                     checksM$id, checksM$descrizione, checksM$dettaglio),
             "", sprintf("Superati: %d / %d", sum(checksM$esito), nrow(checksM)))
writeLines(reportM, file.path(OUTM, "checks_mlm.txt"))
cat(reportM, sep = "\n")
if (!all(checksM$esito)) warning("Test del modello multilivello non superati: vedere outputs/mlm/checks_mlm.txt")
