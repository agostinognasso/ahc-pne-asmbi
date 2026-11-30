# =============================================================================
# analysis_rev1 — WP3 Step 58: test automatici
# =============================================================================
# Output: outputs/wp3/checks_wp3.txt
# =============================================================================

checks3 <- tibble(id = character(), descrizione = character(), esito = logical(), dettaglio = character())
add_check3 <- function(id, descrizione, esito, dettaglio) {
  checks3 <<- bind_rows(checks3, tibble(id = id, descrizione = descrizione, esito = isTRUE(esito), dettaglio = dettaglio))
}

# L1 — strutture annidate e convergenza
ll    <- setNames(structures$logLik, c("cs", "car", "cs_ar"))
conv3 <- unlist(lapply(fits3, `[[`, "convergence"))
add_check3("L1", "Strutture annidate: la log-verosimiglianza di costante + AR non e' inferiore a quelle di CS e CAR; tutte le REML di WP3 convergono",
           ll[["cs_ar"]] >= ll[["cs"]] - 1e-6 && ll[["cs_ar"]] >= ll[["car"]] - 1e-6 && all(conv3 == 0),
           sprintf("logLik CS %.2f, CAR %.2f, costante + AR %.2f; REML convergenti %d su %d",
                   ll[["cs"]], ll[["car"]], ll[["cs_ar"]], sum(conv3 == 0), length(conv3)))

# L2 — BLUP delle coppie dalla GLS = ranef() di metafor, con gli stessi parametri (X01, struttura CS)
b_gls <- mlm_blup_pair(DM, fits$X01)
b_rma <- fits$X01$blup_pair[as.character(b_gls$pid)]
d_blup <- if (length(b_rma) == nrow(b_gls) && !anyNA(b_rma)) max(abs(b_gls$intercetta - b_rma)) else NA_real_
add_check3("L2", "BLUP delle coppie calcolati dalla GLS = ranef() di metafor::rma.mv con gli stessi parametri (struttura CS, principale)",
           !is.na(d_blup) && d_blup < 1e-6,
           sprintf("%d coppie; scarto massimo %.1e", nrow(b_gls), d_blup))

# L3 — il modello con pendenze casuali annida quello senza
add_check3("L3", "Pendenze casuali: la log-verosimiglianza con le pendenze non e' inferiore a quella del trend senza pendenze (stessi effetti fissi)",
           f2$logLik >= f9$logLik - 1e-6,
           sprintf("logLik %.3f con pendenze, %.3f senza; LR %.3f", f2$logLik, f9$logLik, lr2))

# L4 — set fisso di indicatori
excl <- setdiff(sort(unique(cells[ref == TRUE]$cod)), fix_set)
add_check3("L4", "Set fisso: 37 indicatori presenti in tutti i 10 anni del riferimento; esclusi 620, 621, 630, 640; nessuna loro cella nel campione del set fisso",
           length(fix_set) == 37 && setequal(excl, c(620, 621, 630, 640)) && !any(DM37$cod %in% excl) &&
             all(cells[ref == TRUE & cod %in% fix_set, uniqueN(anno), by = cod]$V1 == n_anni),
           sprintf("%d indicatori; esclusi %s; celle %d su %d", length(fix_set), paste(excl, collapse = ", "),
                   nrow(DM37), nrow(DM)))

# L5 — panel completo
Dc <- sens_data$S3$D
add_check3("L5", "Panel completo: 21 coppie, ciascuna con tutti i 10 anni",
           length(complete) == 21 && uniqueN(Dc$pid) == 21 && all(Dc[, uniqueN(anno), by = pid]$V1 == n_anni),
           sprintf("%d coppie; anni per coppia da %d a %d", uniqueN(Dc$pid),
                   min(Dc[, uniqueN(anno), by = pid]$V1), max(Dc[, uniqueN(anno), by = pid]$V1)))

# L6 — calibrazione del trend sotto H0 simulata con la struttura di D7
cal_tr <- mlm_calibrate(DM, g09, L09, DM$v, f9$sigma2, nsim = 400, B = 399, seed = 2029)
# tassi di rifiuto, anche per il manoscritto (R/70_paper_numbers.R); aggiunto il 30/09/2026
write.csv(data.frame(parametro = "trend annuo", t(cal_tr)), file.path(OUT, "wp3", "wp3_calibration.csv"), row.names = FALSE)
add_check3("L6", "Calibrazione del trend (400 simulazioni sotto H0 dal modello E09, costante + AR): rifiuti al 5% tra 2.5% e 8% per il t del modello e per il wild bootstrap",
           all(cal_tr[c("modello", "wild")] >= 0.025 & cal_tr[c("modello", "wild")] <= 0.08),
           sprintf("modello %.3f, CR1 %.3f, wild %.3f", cal_tr["modello"], cal_tr["cr1"], cal_tr["wild"]))

# L7 — scomposizione della varianza
v1 <- variance %>% filter(modello == "E01 tutti gli indicatori")
hl <- v1$emivita_anni[v1$componente == COMP_LAB[["pair_ind_ar"]]]
add_check3("L7", "Scomposizione della varianza (principale): le quote sommano a 1, il totale e' la somma delle componenti, emivita = ln 0.5 / ln phi",
           abs(sum(v1$quota) - 1) < 1e-12 &&
             abs(sum(v1$varianza) - (sum(f01$sigma2[names(COMP_LAB)]) + mean(DM$v))) < 1e-12 &&
             abs(hl - log(0.5) / log(f01$sigma2[["phi"]])) < 1e-12,
           sprintf("somma delle quote %.6f; totale %.4f; phi %.4f; emivita %.3f anni", sum(v1$quota), sum(v1$varianza),
                   f01$sigma2[["phi"]], hl))

# L8 — famiglia di test e correzione di Holm
sec <- family %>% filter(ruolo == "secondario")
add_check3("L8", "Famiglia dichiarata: 1 test primario e 7 secondari; p secondari aggiustati = p.adjust(p, 'holm')",
           sum(family$ruolo == "primario") == 1 && nrow(sec) == 7 && !anyNA(sec$p) &&
             isTRUE(all.equal(sec$p_holm, p.adjust(sec$p, "holm"))),
           sprintf("p secondari: %s; aggiustati: %s", paste(sprintf("%.3f", sec$p), collapse = ", "),
                   paste(sprintf("%.3f", sec$p_holm), collapse = ", ")))

# L9 — riproducibilita' del wild bootstrap
w1 <- mlm_wild(g09, L09, B = 999, seed = 5); w2 <- mlm_wild(g09, L09, B = 999, seed = 5)
add_check3("L9", "Wild bootstrap del trend riproducibile con seed fisso", identical(w1$p, w2$p),
           sprintf("p = %.4f e %.4f (B = 999)", w1$p, w2$p))

report3 <- c(sprintf("Test automatici WP3 — %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             sprintf("[%s] %s  %s\n        %s", ifelse(checks3$esito, "PASS", "FAIL"),
                     checks3$id, checks3$descrizione, checks3$dettaglio),
             "", sprintf("Superati: %d / %d", sum(checks3$esito), nrow(checks3)))
writeLines(report3, file.path(OUT3, "checks_wp3.txt"))
cat(report3, sep = "\n")
if (!all(checks3$esito)) warning("Test di WP3 non superati: vedere outputs/wp3/checks_wp3.txt")
