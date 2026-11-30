# =============================================================================
# analysis_rev1 — WP2 Step 39: test automatici
# =============================================================================
# Output: outputs/wp2/checks_wp2.txt
# =============================================================================

checks2 <- tibble(id = character(), descrizione = character(),
                  esito = logical(), dettaglio = character())
add_check2 <- function(id, descrizione, esito, dettaglio) {
  checks2 <<- bind_rows(checks2, tibble(id = id, descrizione = descrizione,
                                        esito = isTRUE(esito), dettaglio = dettaglio))
}
design_by_id <- function(k) designs[[which(sapply(designs, `[[`, "id") == k)]]

# V1 — Pool di controllo e campione di AHC
ctrl_pool <- d %>% filter(is_ahc == 0)
add_check2("V1", "Pool: controlli pubblici senza status accademico, non nella stessa azienda AO/AOU/IRCCS di un AHC, non privati per il MdS; AHC = presenti nel PNE meno il Meyer",
           all(ctrl_pool$pubblico_privato == "pubblico") && !any(ctrl_pool$academic) &&
             !any(ctrl_pool$azienda %in% az_ahc) &&
             !any(grepl("privat", ctrl_pool$tipo_mds, ignore.case = TRUE)) &&
             sum(d$is_ahc) == sum(hosp$is_ahc) - 1 && !9090401 %in% d$codice,
           sprintf("%d controlli, %d AHC", nrow(ctrl_pool), sum(d$is_ahc)))

# V2 — Coppie principali
pm <- pw_main %>%
  left_join(d %>% select(codice_ahc = codice, reg_a = regione_cod, lb_a = log_beds), by = "codice_ahc") %>%
  left_join(d %>% select(codice_ctrl = codice, reg_c = regione_cod, lb_c = log_beds), by = "codice_ctrl")
n_max <- wp2_max_cardinality(d, CAL_05)
add_check2("V2", "Coppie principali: stessa regione, |diff log-posti letto| <= caliper, AHC e controlli distinti, numero di coppie = massimo possibile entro caliper",
           all(pm$reg_a == pm$reg_c) && all(abs(pm$lb_a - pm$lb_c) <= CAL_05 + 1e-12) &&
             !anyDuplicated(pm$codice_ctrl) && !anyDuplicated(pm$codice_ahc) && nrow(pm) == n_max,
           sprintf("%d coppie; massimo entro caliper (Kuhn) = %d; max |diff| = %.3f, caliper %.3f",
                   nrow(pm), n_max, max(abs(pm$lb_a - pm$lb_c)), CAL_05))

# V3 — Ottimalita' rispetto al matching greedy (stessa distanza e caliper)
greedy <- function(x, covs, width) {
  X <- as.matrix(x[, covs]); S_inv <- solve(wp2_pooled_cov(X, x$is_ahc))
  n <- 0; tot <- 0
  for (s in unique(x$regione_cod[x$is_ahc == 1])) {
    it <- which(x$is_ahc == 1 & x$regione_cod == s); ic <- which(x$is_ahc == 0 & x$regione_cod == s)
    if (!length(ic)) next
    D <- wp2_mahal(X[it, , drop = FALSE], X[ic, , drop = FALSE], S_inv)
    D[abs(outer(x$log_beds[it], x$log_beds[ic], "-")) > width] <- Inf
    while (any(is.finite(D))) {
      k <- which(D == min(D), arr.ind = TRUE)[1, ]
      n <- n + 1; tot <- tot + D[k[1], k[2]]
      D[k[1], ] <- Inf; D[, k[2]] <- Inf
    }
  }
  c(n = n, tot = tot)
}
g <- greedy(d, COVS_M2, CAL_05)
add_check2("V3", "Optimal matching: coppie >= greedy e, a parita' di coppie, distanza totale <= greedy",
           nrow(pm) >= g[["n"]] && (nrow(pm) > g[["n"]] || sum(pw_main$dist) <= g[["tot"]] + 1e-6),
           sprintf("optimal %d coppie, distanza %.3f; greedy %d coppie, distanza %.3f",
                   nrow(pm), sum(pw_main$dist), g[["n"]], g[["tot"]]))

# V4 — Stimatore comune = WP1 sulle stesse coppie (rieseguito da R/35)
e1 <- wp2_effect(z_main, pw_d01)$summary
add_check2("V4", "Stimatore comune sulle coppie principali = WP1 S01 sulle stesse coppie (stima, SE, p del t)",
           abs(e1$delta - main_flat$summary$delta) < 1e-12 &&
             abs(e1$se / main_flat$summary$se - 1) < 1e-8 &&
             abs(e1$p - main_flat$summary$p_t) < 1e-8 && e1$n_ahc == main_flat$summary$n_pairs,
           sprintf("stima %.6f vs %.6f; SE %.6f vs %.6f; %d coppie", e1$delta,
                   main_flat$summary$delta, e1$se, main_flat$summary$se, e1$n_ahc))

# V5 — Stimatore comune sulle coppie V5 = WP1 con le coppie V5 (outputs/wp1)
pw5 <- readRDS(file.path(OUT, "matched_data_full.rds")) %>%
  select(subclass, is_ahc, codice) %>%
  tidyr::pivot_wider(names_from = is_ahc, values_from = codice) %>%
  transmute(codice_ahc = `1`, codice_ctrl = `0`, w = 1)
e5 <- wp2_effect(z_main, pw5)$summary
w1 <- read.csv(file.path(OUT, "wp1", "paired_main.csv")) %>% filter(pesi == "uguali")
add_check2("V5", "Stimatore comune sulle coppie V5 = WP1 S01 in outputs/wp1",
           abs(e5$delta - w1$delta) < 1e-10 && e5$n_ahc == w1$n_pairs,
           sprintf("%.6f vs %.6f (%d coppie)", e5$delta, w1$delta, e5$n_ahc))

# V6 — Stimatore pesato ricalcolato a mano (full matching, 3 AHC)
pw6 <- design_by_id("D06")$pw
e6  <- wp2_effect(z_main, pw6)
set.seed(3)
hs  <- sample(e6$ahc$codice_ahc, 3)
man6 <- sapply(hs, function(h) {
  dl <- sapply(pw6$codice_ctrl[pw6$codice_ahc == h], function(cc) {
    x <- inner_join(z_main %>% filter(codice == h)  %>% select(anno, cod, za = z),
                    z_main %>% filter(codice == cc) %>% select(anno, cod, zc = z),
                    by = c("anno", "cod")) %>%
      group_by(anno) %>% filter(n() >= 5) %>% summarise(dd = mean(za - zc), .groups = "drop")
    if (nrow(x) == 0) NA_real_ else mean(x$dd)
  })
  mean(dl, na.rm = TRUE)
})
add_check2("V6", "Stimatore pesato (full matching) ricalcolato a mano per 3 AHC = funzione",
           max(abs(man6 - e6$ahc$d[match(hs, e6$ahc$codice_ahc)])) < 1e-12,
           sprintf("max scarto = %.1e", max(abs(man6 - e6$ahc$d[match(hs, e6$ahc$codice_ahc)]))))

# V7 — Limiti di Rosenbaum: Gamma = 1 coincide con il Wilcoxon (approssimazione
# normale); per Gamma > 1 coincide con rbounds::psens
x7  <- wp2_effect(z_main, pw_d01)$ahc$d
xs  <- sign(sum(x7)) * x7
p_w <- wilcox.test(xs, alternative = "greater", exact = FALSE, correct = FALSE)$p.value
rb  <- rbounds::psens(xs, rep(0, length(xs)), Gamma = 2, GammaInc = 0.5)$bounds
mine <- wp2_rosenbaum(x7, rb$Gamma)
add_check2("V7", "Rosenbaum: Gamma = 1 uguale al Wilcoxon unilaterale; Gamma 1-2 uguale a rbounds::psens",
           abs(wp2_rosenbaum(x7, 1) - p_w) < 1e-10 && max(abs(mine - rb[["Upper bound"]])) < 5e-4,
           sprintf("Gamma = 1: %.5f vs %.5f; max scarto con rbounds = %.1e",
                   wp2_rosenbaum(x7, 1), p_w, max(abs(mine - rb[["Upper bound"]]))))

# V8 — Bilanciamento: regione esatta dove imposta; entropy balancing esatto
exact_ids <- c("D01", "D02", "D03", "D04", "D05", "D06", "D07", "D09", "D10", "D11", "D14", "D15", "D16")
q_reg <- bal_designs %>% filter(id %in% exact_ids) %>% pull(quota_stessa_regione)
eb_bal <- sapply(c("D08", "D13"), function(k) {
  ds <- design_by_id(k)
  b  <- bal.tab(ds$data[, c("regione", COVS_M2)], treat = ds$data$is_ahc,
                weights = wp2_unit_weights(ds$pw, ds$data), method = "weighting",
                estimand = "ATT", s.d.denom = "treated", binary = "raw")$Balance
  max(abs(b$Diff.Adj))
})
add_check2("V8", "Regione esatta in tutti i disegni con vincolo esatto; entropy balancing: |diff| < 0.01 su regione e covariate M2",
           all(abs(q_reg - 1) < 1e-12) && all(eb_bal < 0.01),
           sprintf("quota minima stessa regione %.3f; max |diff| EB: %s", min(q_reg),
                   paste(sprintf("%s %.1e", names(eb_bal), eb_bal), collapse = ", ")))

# V9 — Collegamento MdS: posti letto 2015 degli AHC dal file per disciplina
# coerenti con il file aggregato usato in WP0 (esclusi i codici in raccordo)
agg <- read_xls(F_BEDS) %>% filter(year == ANNO_BASE) %>%
  mutate(uid = gsub("_", "", unique_code_osp), hc = as.character(as.integer(hosp_code)))
ahc_chk <- d %>% filter(is_ahc == 1, !as.character(codice) %in%
                          c(names(MDS_RACCORDO_SUB), names(MDS_RACCORDO_STR)))
b_agg <- sapply(as.character(ahc_chk$codice), function(cs) {
  x <- agg$beds_total[agg$uid == cs]
  if (!length(x)) x <- agg$beds_total[agg$hc == sub("\\d{2}$", "", cs)]
  if (length(x)) sum(x) else NA_real_
})
ratio <- ahc_chk$beds_tot / b_agg
add_check2("V9", "Posti letto 2015 degli AHC: file per disciplina vs file aggregato di WP0 (mediana del rapporto entro 1 +/- 0.03, almeno 90% entro +/- 10%)",
           abs(median(ratio, na.rm = TRUE) - 1) < 0.03 && mean(abs(ratio - 1) <= 0.10, na.rm = TRUE) >= 0.9,
           sprintf("%d AHC; mediana %.3f; entro +/-10%%: %.0f%%", sum(!is.na(ratio)),
                   median(ratio, na.rm = TRUE), 100 * mean(abs(ratio - 1) <= 0.10, na.rm = TRUE)))

# V11 — Disegno con DEA esatto: ogni coppia ha lo stesso livello DEA
p16 <- design_by_id("D16")$pw %>%
  left_join(hosp %>% select(codice_ahc = codice, dea_a = dea), by = "codice_ahc") %>%
  left_join(hosp %>% select(codice_ctrl = codice, dea_c = dea), by = "codice_ctrl")
n16 <- wp2_max_cardinality(d, CAL_05, exact = "regione_dea")
add_check2("V11", "Disegno D16: stesso livello DEA in ogni coppia, numero di coppie = massimo possibile per regione x DEA; nessun ospedale del pool collegato a una struttura con piu' stabilimenti",
           all(p16$dea_a == p16$dea_c) && nrow(p16) == n16 &&
             !anyDuplicated(p16$codice_ctrl) && !any(d$link == "struttura con piu' stabilimenti"),
           sprintf("%d coppie (massimo %d); livelli DEA degli AHC abbinati: %s", nrow(p16), n16,
                   paste(names(table(p16$dea_a)), table(p16$dea_a), sep = "=", collapse = ", ")))

# V10 — File delle coppie per WP1: formato di WP0
mm <- readRDS(file.path(OUT2, "matched_data_full.rds"))
add_check2("V10", "matched_data_full.rds di WP2: colonne richieste da wp1_pairs(), un AHC e un controllo per coppia",
           all(c("subclass", "is_ahc", "codice", "namehosp", "tipologia", "pubblico_privato") %in% names(mm)) &&
             all(table(mm$subclass, mm$is_ahc) == 1),
           sprintf("%d righe, %d coppie", nrow(mm), n_distinct(mm$subclass)))

report2 <- c(sprintf("Test automatici WP2 — %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             sprintf("[%s] %s  %s\n        %s", ifelse(checks2$esito, "PASS", "FAIL"),
                     checks2$id, checks2$descrizione, checks2$dettaglio),
             "", sprintf("Superati: %d / %d", sum(checks2$esito), nrow(checks2)))
writeLines(report2, file.path(OUT2, "checks_wp2.txt"))
cat(report2, sep = "\n")
if (!all(checks2$esito)) warning("Test WP2 non superati: vedere outputs/wp2/checks_wp2.txt")
