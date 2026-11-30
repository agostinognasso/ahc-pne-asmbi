# =============================================================================
# analysis_rev1 — D5 (d) Step 49: riepilogo per la discussione
# =============================================================================
# Usa md_table() e fmt_p() di R/20_wp1_summary.R.
# Output: outputs/mlm/MLM_summary.md
# =============================================================================

ci_m <- function(lo, hi) sprintf("[%+.3f, %+.3f]", lo, hi)
n_chr <- function(x) ifelse(is.na(x), "", as.character(as.integer(round(x))))   # conteggi senza decimali
e_of <- function(k, e = "pesi del composito") est %>% filter(id == k, estimando == e)
m01 <- e_of("E01"); m01u <- e_of("E01", "indicatori a pesi uguali"); m07 <- e_of("E07")
m05 <- e_of("E05"); m06 <- e_of("E06"); m02 <- est %>% filter(id == "E02")
m03 <- e_of("E03"); m04 <- e_of("E04")
s01 <- comp_sens %>% filter(id == "S01"); s19 <- comp_sens %>% filter(id == "S19")
r1  <- rel_glob
bs  <- bridge$stima
rw  <- function(par) robust %>% filter(parametro == par)
vE  <- variance %>% filter(modello == "E01 tutti gli indicatori")
vq  <- setNames(vE$quota, vE$componente)
vs  <- setNames(vE$ds, vE$componente)
q_of <- function(m, comp) variance %>% filter(modello == m, componente == comp) %>% pull(quota)
tr  <- periods %>% filter(contrasto == "trend annuo")

rel_t <- rel %>%
  left_join(meta %>% select(cod, descrizione), by = "cod") %>%
  transmute(cod = n_chr(cod), indicatore = substr(descrizione, 1, 60), tipo, eventi_attesi = eventi_attesi_mediana,
            tau, se = se_mediano, affidabilita = lambda_mediana,
            quota_aff_lt05 = quota_lambda_lt05, quota_aff_lt05_n20 = quota_lambda_lt05_n20,
            quota_n_lt20)
est_t <- est %>% transmute(id, specificazione, estimando, coppie = n_chr(coppie), celle = n_chr(celle), stima,
                           ic_95 = ci_m(ci_lo, ci_hi), p = fmt_p(p))
rob_t <- robust %>% transmute(id, parametro, stima, se_modello, se_cr1,
                              p_modello = fmt_p(p_modello), p_cr1 = fmt_p(p_cr1), p_wild = fmt_p(p_wild))
br_t  <- bridge %>% transmute(passo, coppie = n_chr(coppie), stima, ic_95 = ci_m(ci_lo, ci_hi), p = fmt_p(p))
var_t <- variance %>% transmute(modello, componente, natura, varianza, ds, quota, emivita_anni)

# Composito di WP2 per anno (tassi grezzi standardizzati, K >= 5), accanto al profilo del modello
pairs_d01 <- wp1_pairs(readRDS(file.path(OUT2, "matched_data_full.rds")))
comp_py <- as.data.table(wp1_pair_diffs(z_main, pairs_d01))[, .(dd = mean(d), K = .N), by = .(subclass, anno)][K >= 5]
comp_y  <- comp_py[, .(composito_wp2 = mean(dd)), by = anno]
sub_v   <- pairs_d01$subclass[pairs_d01$codice_ahc == 15090801]   # coppia AOU Vanvitelli - Rummo
comp_2015_nov <- comp_py[anno == 2015 & subclass != sub_v, mean(dd)]
yr_t <- years %>% left_join(as_tibble(comp_y), by = "anno") %>%
  transmute(anno = n_chr(anno), coppie = n_chr(coppie), celle = n_chr(celle), modello = stima, ic_95 = ci_m(ci_lo, ci_hi), p = fmt_p(p), composito_wp2)
per_t <- periods %>% transmute(contrasto, stima, ic_95 = ci_m(ci_lo, ci_hi), p = fmt_p(p))

wp2_eff <- read.csv(file.path(OUT2, "design_effects.csv")) %>%
  filter(indicatori == "tutti") %>% select(disegno = id, composito_wp2 = delta, p_wp2 = p)
des_t <- des_mlm %>% left_join(wp2_eff, by = "disegno") %>%
  transmute(disegno, descrizione, coppie = n_chr(coppie), coppie_anno = n_chr(coppie_anno), stima,
            ic_95 = ci_m(ci_lo, ci_hi), p = fmt_p(p), composito_wp2, p_composito = fmt_p(p_wp2))

ind_t <- ind_eff %>% transmute(cod = n_chr(cod), indicatore = substr(descrizione, 1, 55), tipo, coppie = n_chr(coppie),
                               peso = omega, stima, ic_95 = ci_m(ci_lo, ci_hi), p = fmt_p(p), p_BH = fmt_p(p_bh))
sig_bh <- ind_eff %>% filter(p_bh < 0.05)
sig_txt <- if (nrow(sig_bh)) paste(sprintf("%d (%s, %+.2f)", sig_bh$cod, substr(sig_bh$descrizione, 1, 40), sig_bh$stima),
                                   collapse = "; ") else "nessuna"
iv <- setNames(influence$valore, influence$misura)

lines <- c(
  "# D5 (d) — Modello multilivello sulle differenze di coppia: risultati",
  "",
  sprintf(paste("Generato il %s da `R/49_mlm_summary.R`. Stessa domanda di WP2 (estimando descrittivo, D4):",
                "differenza di qualita' tra gli AHC e gli ospedali pubblici non accademici abbinati. Cambia il modo",
                "di trattare il rumore campionario dei tassi PNE. Le specificazioni principali di WP1 e WP2 non sono",
                "state modificate. Dal 23/09/2026 (decisione D6) il modello e' la stima principale del paper; il",
                "composito di WP1-WP2 resta come descrizione e come primo passo del ponte (sezione 4)."),
          format(Sys.Date(), "%d/%m/%Y")),
  "",
  "## 1. Perche': quanto sono affidabili i tassi PNE",
  "",
  sprintf(paste("Lo stderror del PNE e' l'errore standard del logit del tasso, 1/sqrt(n p (1-p)). Nelle %d celle",
                "con tasso 0 o 100%% il PNE riporta un valore sentinella (fino a %s), qui ricalcolato con la",
                "correzione di continuita'."), sum(cells$sentinella),
          format(round(max(cells$stderror[cells$sentinella])), big.mark = ".", decimal.mark = ",")),
  "",
  sprintf(paste("Affidabilita' di un tasso: quota della sua varianza dovuta a differenze vere tra ospedali,",
                "lambda = tau2 / (tau2 + se2), con tau2 stimato per REML in ogni indicatore-anno sul riferimento",
                "pubblico (%d stime REML su %d; tau2 = 0 in %d indicatori-anno)."),
          r1$stime_reml, r1$indicatori_anno, r1$indicatori_anno_tau2_zero),
  "",
  sprintf("- L'affidabilita' dipende dal numero di eventi attesi (Spearman %.2f) molto piu' che dal volume (%.2f).",
          r1$spearman_lambda_log_eventi, r1$spearman_lambda_log_n),
  sprintf("- %d indicatori su 41 hanno affidabilita' mediana sotto 0.3 (%d esiti su %d); solo %d superano 0.7, tutti di processo.",
          r1$indicatori_lambda_lt03, r1$esiti_lambda_lt03, r1$esiti, r1$indicatori_lambda_gt07),
  sprintf(paste("- Il %.0f%% delle osservazioni ha affidabilita' sotto 0.5, e il %.0f%% di quelle con n >= 20:",
                "una soglia di volume toglie i casi estremi ma non il rumore."),
          100 * r1$quota_lambda_lt05, 100 * r1$quota_lambda_lt05_n20),
  "",
  md_table(rel_t, 2),
  "",
  "## 2. Modello",
  "",
  paste("Per ogni coppia AHC-controllo del matching principale di WP2 (D01), anno e indicatore applicabile a entrambi:",
        "d = differenza tra i logit standardizzati (entro anno x indicatore sul riferimento pubblico, polarita'",
        "corretta; positivo = AHC migliore), con varianza campionaria nota v dallo stderror PNE. Modello:"),
  "",
  "`d_pti = alpha_i + u_p + w_pi + r_pit + a_pt + e_pti + errore campionario (varianza nota v_pti)`",
  "",
  "- alpha_i: differenza media per indicatore (effetti fissi);",
  paste("- effetti casuali: u_p coppia; w_pi coppia x indicatore, costante negli anni; r_pit coppia x indicatore che",
        "si attenua nel tempo (AR(1) in tempo continuo: correlazione phi^|t - t'| tra gli anni t e t'); a_pt coppia x",
        "anno; e_pti cella;"),
  "- le celle con molta varianza campionaria (pochi eventi attesi) pesano meno, senza soglie di volume.",
  "",
  sprintf(paste("Stima REML a blocchi per coppia (tutti gli effetti casuali sono annidati nella coppia), validata contro",
                "metafor::rma.mv e lme4 (test ML4 e ML7). La componente r_pit e' stata aggiunta il 24/09/2026 (decisione",
                "D7): senza di essa la log-verosimiglianza REML e' piu' bassa di %.0f punti (confronto delle strutture in",
                "WP3)."), f01$logLik - fits$C01$logLik),
  "",
  paste("**Estimando principale**: media delle alpha_i con i pesi del composito di WP1-WP2 (ogni coppia conta",
        "uguale; nella coppia ogni anno; nella coppia-anno ogni indicatore comune). E' lo stesso estimando del",
        "composito: cambia solo la stima della differenza per indicatore. In alternativa, media delle alpha_i a pesi",
        "uguali (ogni indicatore conta uguale). Inferenza: t con gradi di liberta' = coppie - 1; controlli con SE",
        "robusto per coppia (CR1) e wild cluster bootstrap ristretto (pesi di Webb, B = 9999)."),
  "",
  sprintf(paste("**Campione principale**: le celle del composito di WP2, cioe' le coppie-anno con almeno 5 indicatori",
                "comuni (%d coppie, %d coppie-anno, %d celle). Stesso campione e stesso estimando del composito: cambia",
                "solo lo stimatore. Le analisi per esiti e processi usano le celle principali del tipo corrispondente.",
                "Tutte le celle comuni (%d coppie, anche le coppie-anno con meno di 5 indicatori) sono un'estensione (E07)."),
          uniqueN(DM$pid), uniqueN(DM$pair_anno), nrow(DM), uniqueN(DA$pid)),
  "",
  "## 3. Risultati",
  "",
  sprintf(paste("- **Principale (E01, %d coppie, %d celle)**: %+.3f, IC 95%% %s, p = %s; wild bootstrap p = %s.",
                "Il composito di WP2 sulle stesse coppie-anno dava %+.3f, IC %s (p = %s)."),
          m01$coppie, m01$celle, m01$stima, ci_m(m01$ci_lo, m01$ci_hi), fmt_p(m01$p),
          fmt_p(rw("pesi del composito")$p_wild), s01$delta, ci_m(s01$ci_lo, s01$ci_hi), fmt_p(s01$p_t)),
  sprintf("- **Estensione a tutte le celle comuni (E07, %d coppie, %d celle)**: %+.3f, IC %s, p = %s.",
          m07$coppie, m07$celle, m07$stima, ci_m(m07$ci_lo, m07$ci_hi), fmt_p(m07$p)),
  sprintf(paste("- **Solo esiti** (E05): %+.3f, IC %s, p = %s. Il composito di WP2 sugli esiti (S19, con K contato",
                "sui soli esiti: %d coppie-anno) dava %+.3f (p = %s). **Solo processi** (E06, %d coppie): %+.3f, IC %s,",
                "p = %s; wild bootstrap p = %s."),
          m05$stima, ci_m(m05$ci_lo, m05$ci_hi), fmt_p(m05$p), s19$n_pair_years, s19$delta, fmt_p(s19$p_t),
          m06$coppie, m06$stima, ci_m(m06$ci_lo, m06$ci_hi), fmt_p(m06$p),
          fmt_p(rw("pesi del composito (processi)")$p_wild)),
  sprintf(paste("- Varianti: indicatori a pesi uguali %+.3f (p = %s); media pooled pesata %+.3f (p = %s); non pesato",
                "%+.3f (p = %s); scala log odds ratio %+.3f (odds ratio medio %.2f)."),
          m01u$stima, fmt_p(m01u$p), m02$stima, fmt_p(m02$p), m03$stima, fmt_p(m03$p), m04$stima, exp(m04$stima)),
  "",
  md_table(est_t, 3),
  "",
  "Inferenza a confronto (SE del modello, SE robusto per coppia, wild cluster bootstrap):",
  "",
  md_table(rob_t, 3),
  "",
  sprintf(paste("Calibrazione (400 simulazioni sotto H0 dal modello stimato). Con i pesi del composito i test al 5%%",
                "rifiutano il %.1f%% delle volte (t del modello), il %.1f%% (CR1) e il %.1f%% (wild). Con gli",
                "indicatori a pesi uguali il CR1 rifiuta il %.1f%%: alcuni indicatori compaiono in una o due coppie,",
                "i loro residui sono quasi nulli e il SE robusto risulta troppo piccolo; per quell'estimando vale il SE",
                "del modello (%.1f%%). Per il trend il rapporto tra SE robusto e SE del modello e' %.2f (era 1.33 con",
                "la struttura CS, che sottostimava l'incertezza sul tempo); il p del wild bootstrap resta come controllo."),
          100 * cal_main["modello"], 100 * cal_main["cr1"], 100 * cal_main["wild"], 100 * cal_eq["cr1"],
          100 * cal_eq["modello"], rw("trend annuo")$rapporto_se),
  "",
  "## 4. Dal composito di WP2 al modello",
  "",
  md_table(br_t, 3),
  "",
  sprintf(paste("Da %+.3f a %+.3f: scala logit %+.3f; stima con il modello invece delle medie semplici %+.3f;",
                "pesi per la precisione %+.3f. L'estensione a tutte le celle comuni (%d coppie in piu', quasi tutte di",
                "IRCCS monospecialistici, e le coppie-anno con meno di 5 indicatori) aggiunge %+.3f."),
          bs[1], bs[4], bs[2] - bs[1], bs[3] - bs[2], bs[4] - bs[3], m07$coppie - m01$coppie, bs[5] - bs[4]),
  "",
  "## 5. Componenti persistenti e transitorie",
  "",
  md_table(var_t, 3),
  "",
  sprintf(paste("Su tutti gli indicatori il %.0f%% della varianza delle differenze e' rumore campionario PNE. Il",
                "resto e' soprattutto la componente coppia x indicatore: una parte costante negli anni (%.0f%%, DS %.2f)",
                "e una parte che si attenua (%.0f%%, DS %.2f; correlazione %.2f a un anno di distanza, emivita %.1f anni).",
                "Le differenze tra AHC e controllo dipendono quindi dal servizio: in parte sono stabili, in parte cambiano",
                "nel giro di pochi anni. La componente comune a tutti gli indicatori della coppia e' piccola (%.1f%%, DS",
                "%.2f) e quella coppia x anno e' nulla (DS %.3f): non c'e' un livello generale di qualita' dell'AHC, ne'",
                "shock annuali comuni. Sugli esiti la quota del rumore campionario e' %.0f%%; sui processi scende a",
                "%.0f%%, e la componente coppia x indicatore (costante e AR) sale a %.0f%%."),
          100 * vq[["campionaria (media delle varianze note)"]], 100 * vq[[COMP_LAB[["pair_ind"]]]],
          vs[[COMP_LAB[["pair_ind"]]]], 100 * vq[[COMP_LAB[["pair_ind_ar"]]]], vs[[COMP_LAB[["pair_ind_ar"]]]],
          f01$sigma2[["phi"]], vE$emivita_anni[vE$componente == COMP_LAB[["pair_ind_ar"]]],
          100 * vq[[COMP_LAB[["pair"]]]], vs[[COMP_LAB[["pair"]]]], vs[[COMP_LAB[["pair_year"]]]],
          100 * q_of("E05 esiti", "campionaria (media delle varianze note)"),
          100 * q_of("E06 processi", "campionaria (media delle varianze note)"),
          100 * (q_of("E06 processi", COMP_LAB[["pair_ind"]]) + q_of("E06 processi", COMP_LAB[["pair_ind_ar"]]))),
  "",
  "## 6. Dinamica nel tempo",
  "",
  "Profilo per anno del modello (pesi del composito) e, per confronto, media annua del composito di WP2 sulle stesse coppie-anno (tassi grezzi, K >= 5):",
  "",
  md_table(yr_t, 3),
  "",
  md_table(per_t, 3),
  "",
  sprintf(paste("Omogeneita' tra anni: F(%d, %d) = %.2f, p = %s. Trend %+.4f DS/anno (p del modello %s, wild",
                "bootstrap %s). Nel composito il 2015 vale %+.3f; senza la coppia-anno Vanvitelli (quella della",
                "cella del 204 con n = 2) varrebbe %+.3f: da sola sposta la media del 2015 di %+.3f. Nel modello",
                "il 2015 vale %+.3f."),
          wald_y$gdl, f08$G - 1, wald_y$F, fmt_p(wald_y$p_F), tr$stima, fmt_p(tr$p),
          fmt_p(rw("trend annuo")$p_wild), comp_y[anno == 2015, composito_wp2], comp_2015_nov,
          comp_y[anno == 2015, composito_wp2] - comp_2015_nov, years$stima[years$anno == 2015]),
  "",
  "## 7. Disegni di WP2",
  "",
  paste("In ogni disegno il modello usa le celle del composito di WP2 (coppie-anno con almeno 5 indicatori comuni):",
        "stesse coppie e coppie-anno del composito (colonne composito_wp2 e p_composito); cambia solo lo stimatore."),
  "",
  md_table(des_t, 3),
  "",
  "## 8. Differenze per indicatore",
  "",
  sprintf("Differenze significative dopo la correzione BH: %s.", sig_txt),
  "",
  md_table(ind_t, 3),
  "",
  "## 9. Influenza",
  "",
  sprintf(paste("Senza una coppia alla volta la stima principale va da %+.3f a %+.3f. La cella Vanvitelli 2015",
                "(d = %.2f, varianza campionaria %.2f) nel composito pesa %.1f volte la cella mediana, nel modello %.2f",
                "volte; senza di essa la stima passa da %+.4f a %+.4f."),
          iv[["senza una coppia alla volta: minimo"]], iv[["senza una coppia alla volta: massimo"]],
          iv[["cella Vanvitelli 2015: differenza d"]], iv[["cella Vanvitelli 2015: varianza campionaria v"]],
          iv[["cella Vanvitelli 2015: peso nel composito / cella mediana"]],
          iv[["cella Vanvitelli 2015: peso nel modello / cella mediana"]],
          iv[["stima principale"]], iv[["stima senza la cella Vanvitelli 2015"]]),
  "",
  "## 10. Test",
  "",
  sprintf("%d / %d test superati (`checks_mlm.txt`).", sum(checksM$esito), nrow(checksM)))

writeLines(lines, file.path(OUTM, "MLM_summary.md"))
cat("Scritto:", file.path(OUTM, "MLM_summary.md"), "\n")
