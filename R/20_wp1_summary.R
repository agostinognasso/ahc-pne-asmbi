# =============================================================================
# analysis_rev1 — WP1 Step 20: riepilogo
# =============================================================================
# Output: outputs/wp1/WP1_summary.md
# =============================================================================

md_table <- function(df, digits = 3) {
  df <- as.data.frame(df)
  for (j in seq_along(df)) {
    df[[j]] <- if (is.numeric(df[[j]])) {
      ifelse(is.na(df[[j]]), "", formatC(df[[j]], format = "f", digits = digits))
    } else ifelse(is.na(df[[j]]), "", as.character(df[[j]]))
  }
  c(paste("|", paste(names(df), collapse = " | "), "|"),
    paste("|", paste(rep("---", ncol(df)), collapse = " | "), "|"),
    apply(df, 1, function(r) paste("|", paste(r, collapse = " | "), "|")))
}
fmt_p <- function(p) ifelse(p < 0.001, "<0.001", sprintf("%.3f", p))

corr_s <- corr_summary   # da R/12_wp1_correlation.R
sens_t <- sens %>% transmute(id, specificazione, coppie = n_pairs, coppie_anno = n_pair_years,
                             delta, ic_95 = sprintf("[%+.3f, %+.3f]", ci_lo, ci_hi),
                             p_t = fmt_p(p_t), p_wilcoxon = fmt_p(p_wilcox))
dom_t <- by_domain %>% transmute(ambito = domain, coppie = n_pairs, delta,
                                 ic_95 = sprintf("[%+.3f, %+.3f]", ci_lo, ci_hi),
                                 p_t = fmt_p(p_t), p_t_BH = fmt_p(p_t_bh),
                                 p_wilcoxon_BH = fmt_p(p_wilcox_bh))
ws_t <- ws %>% transmute(schema = label, delta_pesi_uguali, mediana = delta_mediana,
                         intervallo_pesi_95 = sprintf("[%+.3f, %+.3f]", intervallo_pesi_lo, intervallo_pesi_hi),
                         quota_delta_pos, quota_p_lt_005)
rs_t <- rank_stab %>% transmute(schema = label, spearman_mediana, spearman_p05,
                                ampiezza_90_percentile_mediana, quota_cambio_quintile)
bt_t <- boot %>% transmute(fonte, se = se_boot, ic_95 = sprintf("[%+.3f, %+.3f]", ci_lo, ci_hi))
m <- main_flat$summary

lines <- c(
  "# WP1 — Composito: risultati",
  "",
  sprintf("Generato il %s da `R/20_wp1_summary.R`. Coppie: %s.",
          format(Sys.Date(), "%d/%m/%Y"), PAIRS_LABEL),
  "",
  "## 1. Indicatori",
  "",
  md_table(flow, 0),
  "",
  "Il 34 della lista (mortalita' dopo chirurgia valvolare) nel dataset ha codice 35: V5 lo aveva perso per questa discrepanza. Tabella completa in `indicator_appendix.csv`.",
  "",
  "## 2. Struttura di correlazione",
  "",
  md_table(corr_s %>% select(gruppo, coppie, mediana, q25, q75, quota_pos, quota_gt_03), 3),
  "",
  sprintf("PCA sui %d indicatori presenti in almeno meta' delle osservazioni (%d ospedale-anno completi): la prima componente spiega il %.0f%% della varianza, contro il %.0f%% atteso con indicatori indipendenti. Una qualita' latente comune (modello riflessivo) non e' supportata: il composito va trattato come formativo.",
          corr_s$pca_indicatori[1], corr_s$pca_osservazioni[1],
          100 * corr_s$pca_quota_pc1[1], 100 * corr_s$pca_quota_attesa_indip[1]),
  "",
  "## 3. Confronto AHC - controllo",
  "",
  sprintf("**Principale** (indicatori applicabili a entrambi gli ospedali della coppia, almeno 5, pesi uguali): differenza %+.3f, IC 95%% [%+.3f, %+.3f], p t = %s, p Wilcoxon = %s, su %d coppie e %d coppie-anno.",
          m$delta, m$ci_lo, m$ci_hi, fmt_p(m$p_t), fmt_p(m$p_wilcox), m$n_pairs, m$n_pair_years),
  "",
  "Scomposizione sulle coppie-anno in cui entrambi hanno almeno 5 indicatori propri (logica V5):",
  "",
  md_table(decomp, 3),
  "",
  "Sensibilita' (una scelta alla volta rispetto a S01):",
  "",
  md_table(sens_t, 3),
  "",
  "## 4. Per ambito clinico e per tipo di indicatore",
  "",
  md_table(dom_t, 3),
  "",
  "Esito (mortalita', riammissioni, complicanze, reinterventi) vs processo (tempestivita', appropriatezza, modello organizzativo: 621, 514, 202, 302, 640, 606, 37):",
  "",
  md_table(by_type %>% transmute(tipo, coppie = n_pairs, delta,
                                 ic_95 = sprintf("[%+.3f, %+.3f]", ci_lo, ci_hi),
                                 p_t = fmt_p(p_t), p_wilcoxon = fmt_p(p_wilcox)), 3),
  "",
  "## 5. Incertezza dei pesi",
  "",
  sprintf("Un vettore di pesi per estrazione, comune a tutti gli ospedali (%d estrazioni per schema). Colonne: differenza a pesi uguali, mediana e intervallo al 95%% delle estrazioni (weight-sensitivity interval), quota di estrazioni con differenza positiva e con p < 0.05.", R_W),
  "",
  md_table(ws_t, 3),
  "",
  "Stabilita' della graduatoria degli ospedali pubblici (correlazione di Spearman con la graduatoria a pesi uguali; ampiezza mediana dell'intervallo al 90% del percentile di ciascun ospedale; quota di ospedali che cambia quintile):",
  "",
  md_table(rs_t, 3),
  "",
  "## 6. Incertezza campionaria",
  "",
  md_table(bt_t, 3),
  "",
  "## 7. Test",
  "",
  sprintf("%d / %d test superati (`checks_wp1.txt`).", sum(checks1$esito), nrow(checks1))
)
writeLines(lines, file.path(OUT1, "WP1_summary.md"))
cat("Scritto:", file.path(OUT1, "WP1_summary.md"), "\n")
