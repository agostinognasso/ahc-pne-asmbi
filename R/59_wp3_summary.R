# =============================================================================
# analysis_rev1 — WP3 Step 59: riepilogo
# =============================================================================
# Usa md_table() e fmt_p() di R/20_wp1_summary.R.
# Output: outputs/wp3/WP3_summary.md
# =============================================================================

fp   <- function(p) ifelse(is.na(p), "", fmt_p(p))
ci3  <- function(lo, hi) ifelse(is.na(lo), "", sprintf("[%+.3f, %+.3f]", lo, hi))
si_no <- function(p) ifelse(p < 0.05, "si'", "nessuna evidenza")
excl_set <- setdiff(sort(unique(cells[ref == TRUE]$cod)), fix_set)
row_of <- function(k, par) sens_tab %>% filter(id == k, parametro == par)
hom  <- row_of("S0", "omogeneita' tra anni (F)")
c1   <- row_of("S0", "2020-21 meno 2015-19"); c2 <- row_of("S0", "2022-24 meno 2015-19")
tr   <- row_of("S0", "trend annuo")
c1f  <- row_of("S2", "2020-21 meno 2015-19"); homf <- row_of("S2", "omogeneita' tra anni (F)")
v1   <- variance %>% filter(modello == "E01 tutti gli indicatori")
vq1  <- setNames(v1$quota, v1$componente)
hl1  <- v1$emivita_anni[v1$componente == COMP_LAB[["pair_ind_ar"]]]
mdd_tr9 <- mdd %>% filter(grepl("^trend su", parametro))
mdd_c   <- mdd %>% filter(grepl("meno", parametro))
st   <- structures

risposte <- tibble(
  domanda = c("la differenza cambia nel tempo?", "le traiettorie delle coppie sono eterogenee?",
              "il COVID cambia il risultato?", "le coppie divergono o convergono?",
              "si distinguono componenti persistenti e transitorie?",
              "la pertinenza predice gli esiti con ritardo?"),
  risposta = c(
    sprintf(paste("%s: omogeneita' tra anni F(%d, %d) = %.2f, p = %s; trend %+.4f DS/anno (wild p = %s);",
                  "differenza minima rilevabile %.2f DS sui contrasti di periodo e %.2f sul trend cumulato"),
            si_no(min(hom$p, tr$p_wild)), hom$gdl, f9$G - 1, hom$stima, fp(hom$p), tr$stima, fp(tr$p_wild),
            max(mdd_c$mdd_80), mdd_tr9$mdd_80),
    sprintf("%s: DS delle pendenze %.3f DS/anno, test LR p = %s", si_no(p2), sqrt(cp2[["slope"]]), fp(p2)),
    sprintf("%s: 2020-21 contro 2015-19 %+.3f (wild p = %s); sul set fisso di %d indicatori %+.3f (wild p = %s)",
            si_no(min(c1$p_wild, c1f$p_wild)), c1$stima, fp(c1$p_wild), length(fix_set), c1f$stima, fp(c1f$p_wild)),
    sprintf(paste("%s: la varianza delle pendenze non e' distinguibile da zero (p = %s); la DS tra coppie implicata",
                  "dalle stime va da %.3f nel %d a %.3f nel %d"),
            si_no(p2), fp(p2), conv$ds_tra_coppie[1], min(anni), conv$ds_tra_coppie[nrow(conv)], max(anni)),
    sprintf(paste("si': per coppia x indicatore una parte costante (%.0f%% della varianza) e una che si attenua",
                  "(%.0f%%, emivita %.1f anni); rumore campionario %.0f%%"),
            100 * vq1[[COMP_LAB[["pair_ind"]]]], 100 * vq1[[COMP_LAB[["pair_ind_ar"]]]], hl1,
            100 * vq1[["campionaria (media delle varianze note)"]]),
    paste("in WP4: la specializzazione della finestra t-3..t-1 e' un moderatore di ogni cella, con il placebo della",
          "finestra futura (`outputs/wp4/WP4_summary.md`, sezione 7)")),
  dove = c("3", "4", "3, 5", "4", "2", "WP4"))

st_t  <- st %>% transmute(struttura, parametri = as.character(parametri), logLik, delta_AIC, phi, stima,
                          ic_95 = ci3(ci_lo, ci_hi), p = fp(p))
var_t3 <- v1 %>% transmute(componente, natura, varianza, ds, quota, emivita_anni)
yr_t3 <- years %>% transmute(anno = as.character(anno), coppie = as.character(coppie), celle = as.character(celle),
                             stima, ic_95 = ci3(ci_lo, ci_hi), p = fp(p))
s0_t  <- sens_tab %>% filter(id == "S0") %>%
  transmute(parametro, stima, ic_95 = ci3(ci_lo, ci_hi), p_modello = fp(p), se_modello = se, se_cr1, p_wild = fp(p_wild))
mdd_t <- mdd %>% transmute(parametro, se, mdd_80, mdd_80_cr1)
sl_t  <- slopes_tab %>% transmute(lr, p_mistura = fp(p_mistura), ds_intercetta, ds_pendenza, corr_intercetta_pendenza,
                                  trend, se_trend, trend_senza_pendenze, se_trend_senza_pendenze)
cv_t  <- conv %>% transmute(anno = as.character(anno), ds_tra_coppie)
sens_t <- sens_tab %>% filter(id != "S0") %>%
  transmute(id, analisi, parametro, coppie = as.character(coppie), stima, ic_95 = ci3(ci_lo, ci_hi),
            p_modello = fp(p), p_wild = fp(p_wild))
fy_t  <- fixed_years %>% transmute(anno = as.character(anno), principale, set_fisso, ic_95_set_fisso = ci3(ci_lo, ci_hi),
                                   p_set_fisso = fp(p))
fam_t <- family %>% transmute(ruolo, test, stima, p = fp(p), p_holm = fp(p_holm))
chk3  <- sum(checks3$esito)

lines3 <- c(
  "# WP3 — Dinamica nel tempo: risultati",
  "",
  sprintf(paste("Generato il %s da `R/59_wp3_summary.R`. Modello multilivello di D5 (d), stima principale del paper (D6),",
                "sulle celle principali (%d coppie, %d coppie-anno), con la componente coppia x indicatore costante +",
                "AR(1) (D7). Estimando descrittivo (D4): come cambia nel tempo la differenza tra gli AHC e i controlli",
                "abbinati sulla struttura del 2015. Differenze in DS del logit (pesi del composito); positivo = AHC migliore."),
          format(Sys.Date(), "%d/%m/%Y"), uniqueN(DM$pid), uniqueN(DM$pair_anno)),
  "",
  "## 1. Sintesi dei risultati",
  "",
  md_table(risposte, 3),
  "",
  "## 2. Struttura temporale e componenti persistenti e transitorie (T1)",
  "",
  paste("Tre strutture per la differenza di coppia x indicatore negli anni: costante (CS, come in D5 (d)); solo AR(1)",
        "in tempo continuo (CAR); costante + AR(1) (D7). Stessi effetti fissi, quindi le log-verosimiglianze REML e",
        "gli AIC sono confrontabili."),
  "",
  md_table(st_t, 3),
  "",
  sprintf(paste("La costante + AR(1) ha l'AIC piu' basso: la struttura CS e' peggiore di %.0f punti di AIC, la CAR di",
                "%.0f. La stima principale cambia poco con la struttura (da %+.3f a %+.3f)."),
          st$delta_AIC[1], st$delta_AIC[2], min(st$stima), max(st$stima)),
  "",
  "Scomposizione della varianza delle differenze (principale, E01):",
  "",
  md_table(var_t3, 3),
  "",
  sprintf(paste("Il %.0f%% della varianza e' rumore campionario PNE. Delle differenze vere tra AHC e controllo, la parte",
                "principale e' specifica del servizio (coppia x indicatore): una parte resta costante negli anni (%.0f%%",
                "del totale), un'altra si attenua con emivita di %.1f anni (%.0f%%). La componente comune a tutti gli",
                "indicatori della coppia e' piccola (%.1f%%) e quella coppia x anno e' nulla."),
          100 * vq1[["campionaria (media delle varianze note)"]], 100 * vq1[[COMP_LAB[["pair_ind"]]]], hl1,
          100 * vq1[[COMP_LAB[["pair_ind_ar"]]]], 100 * vq1[[COMP_LAB[["pair"]]]]),
  "",
  "## 3. La differenza cambia nel tempo? (profilo per anno, contrasti di periodo, trend)",
  "",
  md_table(yr_t3, 3),
  "",
  md_table(s0_t, 4),
  "",
  sprintf(paste("Omogeneita' tra anni: F(%d, %d) = %.2f, p = %s. Contrasti e trend con il p del modello e del wild",
                "cluster bootstrap (pesi di Webb, B = 9999). Differenza minima rilevabile con potenza 80%%: %.3f e %.3f",
                "DS per i due contrasti di periodo; %.3f DS/anno per il trend, cioe' %.3f DS cumulati su %s."),
          hom$gdl, f9$G - 1, hom$stima, fp(hom$p), mdd_c$mdd_80[1], mdd_c$mdd_80[2],
          mdd$mdd_80[mdd$parametro == "trend annuo"], mdd_tr9$mdd_80, sub("trend su ", "", mdd_tr9$parametro)),
  "",
  md_table(mdd_t, 4),
  "",
  "## 4. Traiettorie delle coppie e convergenza (T2, T3)",
  "",
  paste("Modello del trend con intercetta e pendenza casuali per coppia (covarianza libera). Test della varianza delle",
        "pendenze: rapporto di verosimiglianza REML contro il trend senza pendenze casuali, con la mistura 50:50 di",
        "chi2(1) e chi2(2)."),
  "",
  md_table(sl_t, 4),
  "",
  md_table(cv_t, 3),
  "",
  sprintf(paste("DS delle pendenze %.4f DS/anno, non distinguibile da zero (p = %s): le traiettorie stimate",
                "(`wp3_trajectories.pdf`) sono quasi parallele. La DS tra coppie implicata dalle stime va da %.3f a %.3f,",
                "ma dipende da pendenze non significative e da una correlazione intercetta-pendenza stimata al confine",
                "(%s): non c'e' evidenza di divergenza ne' di convergenza. Nel modello intercetta e pendenza sono",
                "effetti veri, non osservati, quindi la loro correlazione non risente della regressione verso la media",
                "dovuta al rumore di misura; con una varianza delle pendenze quasi nulla, pero', non e' identificata."),
          sqrt(cp2[["slope"]]), fp(p2), min(conv$ds_tra_coppie), max(conv$ds_tra_coppie),
          ifelse(is.na(corr_0), "non stimabile", sprintf("%.2f", corr_0))),
  "",
  "## 5. Sensibilita' (T4, T5)",
  "",
  md_table(sens_t, 3),
  "",
  sprintf("Senza una coppia alla volta il trend va da %+.4f a %+.4f DS/anno.", min(loo_tr), max(loo_tr)),
  "",
  sprintf(paste("Profilo per anno sul set fisso di %d indicatori (senza %s, che partono dal 2020), accanto al principale.",
                "Omogeneita' sul set fisso: F = %.2f, p = %s."),
          length(fix_set), paste(excl_set, collapse = ", "), homf$stima, fp(homf$p)),
  "",
  md_table(fy_t, 3),
  "",
  "## 6. Test multipli (T6)",
  "",
  paste("Famiglia dichiarata nel piano prima delle stime. Primario: omogeneita' tra anni su tutti gli indicatori.",
        "Secondari, con la correzione di Holm: trend e contrasti di periodo (p del wild bootstrap), varianza delle",
        "pendenze di coppia, e gli stessi tre test sugli esiti."),
  "",
  md_table(fam_t, 4),
  "",
  "## 7. Test",
  "",
  sprintf("%d / %d test superati (`checks_wp3.txt`).", chk3, nrow(checks3)))

writeLines(lines3, file.path(OUT3, "WP3_summary.md"))
cat("Scritto:", file.path(OUT3, "WP3_summary.md"), "\n")
