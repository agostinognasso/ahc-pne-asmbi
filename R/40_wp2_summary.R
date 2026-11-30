# =============================================================================
# analysis_rev1 — WP2 Step 40: riepilogo
# =============================================================================
# Usa md_table() e fmt_p() di R/20_wp1_summary.R.
# Output: outputs/wp2/WP2_summary.md
# =============================================================================

ci_txt <- function(lo, hi) sprintf("[%+.3f, %+.3f]", lo, hi)
m_all <- eff %>% filter(id == "D01", indicatori == "tutti")
m_out <- eff %>% filter(id == "D01", indicatori == "esito")
crude <- eff %>% filter(id == "D02")

pool_t <- hosp %>% filter(is_ahc == 0) %>%
  mutate(motivo = coalesce(motivo_escluso, "nel pool di controllo")) %>%
  count(motivo, name = "ospedali") %>% arrange(desc(ospedali))
sup_t <- support %>% filter(!supporto) %>%
  transmute(AHC = namehosp, regione = regione_nome, posti_letto = beds_tot,
            max_posti_letto_controlli_regione = round(max_posti_letto_regione),
            controlli_entro_caliper_macroarea = entro_caliper_macro)
bal_t <- bal_main %>% transmute(covariata, smd_prima, smd_dopo, vr_dopo, ks_dopo)
des_t <- eff %>%
  select(id, label, indicatori, n_ahc, n_ctrl, delta, ci_lo, ci_hi, p) %>%
  tidyr::pivot_wider(names_from = indicatori, values_from = c(n_ahc, n_ctrl, delta, ci_lo, ci_hi, p)) %>%
  left_join(bal_designs %>% select(id, quota_stessa_regione, max_abs_smd), by = "id") %>%
  transmute(id, disegno = label, AHC = n_ahc_tutti, controlli = n_ctrl_tutti,
            stessa_regione = quota_stessa_regione, max_smd = max_abs_smd,
            delta_tutti = delta_tutti, ic_tutti = ci_txt(ci_lo_tutti, ci_hi_tutti), p_tutti = fmt_p(p_tutti),
            delta_esito = delta_esito, ic_esito = ci_txt(ci_lo_esito, ci_hi_esito), p_esito = fmt_p(p_esito))
v5_sens <- read.csv(file.path(OUT, "wp1", "paired_sensitivity.csv"))
cmp_t <- v5_sens %>%
  select(id, specificazione, n_v5 = n_pairs, d_v5 = delta, lo_v5 = ci_lo, hi_v5 = ci_hi, p_v5 = p_t) %>%
  inner_join(sens %>% select(id, n_wp2 = n_pairs, d_wp2 = delta, lo_wp2 = ci_lo, hi_wp2 = ci_hi, p_wp2 = p_t),
             by = "id") %>%
  filter(!grepl("^L", id)) %>%
  transmute(id, specificazione, coppie_V5 = n_v5, delta_V5 = d_v5, ic_V5 = ci_txt(lo_v5, hi_v5),
            p_V5 = fmt_p(p_v5), coppie_WP2 = n_wp2, delta_WP2 = d_wp2,
            ic_WP2 = ci_txt(lo_wp2, hi_wp2), p_WP2 = fmt_p(p_wp2))
bc_t <- bias_corr %>% transmute(indicatori, covariate = ifelse(grepl("n_alta_spec", covariate), "M3", "M2"),
                                non_corretto = delta_non_corretto, correzione_media, corretto = delta,
                                ic_95 = ci_txt(ci_lo, ci_hi), p = fmt_p(p))
rb_t <- robust_d01 %>% transmute(indicatori, coppie, media, hodges_lehmann,
                                 ic_hl = ci_txt(hl_ci_lo, hl_ci_hi),
                                 senza_una_coppia = sprintf("da %+.3f a %+.3f", loo_min, loo_max))
ro_t <- rosen %>% tidyr::pivot_wider(id_cols = indicatori, names_from = gamma,
                                     values_from = p_max_unilaterale, names_prefix = "Gamma ")
ex_t <- excluded %>% transmute(AHC = namehosp, regione = regione_nome, motivo, posti_letto,
                               indicatori_PNE = k_pne, delta_vs_regione,
                               controlli_confrontabili)
mde <- (qt(.975, m_all$n_ahc - 1) + qt(.8, m_all$n_ahc - 1)) * m_all$se
dea_t <- pool %>%
  mutate(gruppo = ifelse(is_ahc == 1, "AHC", "controlli"),
         livello = factor(dea, 0:3, c("nessun PS", "PS", "DEA I", "DEA II"))) %>%
  count(gruppo, livello) %>%
  tidyr::pivot_wider(names_from = gruppo, values_from = n, values_fill = 0)
n_rec <- sum(pool$is_ahc == 0 & pool$anno_mds > ANNO_BASE)

lines <- c(
  "# WP2 — Matching: risultati",
  "",
  sprintf("Generato il %s da `R/40_wp2_summary.R`. Estimando descrittivo (D4): differenza di qualita' tra gli AHC e gli ospedali pubblici non accademici della stessa regione con struttura simile. Nessuna interpretazione causale.",
          format(Sys.Date(), "%d/%m/%Y")),
  "",
  "## 1. Pool di controllo e covariate",
  "",
  sprintf("AHC: %d dei %d codici sono nel PNE; il Meyer esce perche' nessuno dei 41 indicatori e' applicabile a un ospedale pediatrico. Restano **%d AHC**. Ospedali pubblici non AHC nel PNE: %d.",
          sum(hosp$is_ahc), length(ahc_codes), sum(d$is_ahc), sum(hosp$is_ahc == 0)),
  "",
  md_table(pool_t, 0),
  "",
  sprintf("Covariate misurate nel 2015 dai posti letto per stabilimento e disciplina del Ministero: posti letto, reparti, quota di posti diurni (DH e DS), discipline ad alta specialita', quota di terapia intensiva; dal PNE, numero di indicatori applicabili e volumi nel primo anno disponibile. Il PNE usa i codici correnti anche per gli anni passati: per %d controlli ricodificati dopo il 2015 (soprattutto con le riforme di Veneto e Friuli-Venezia Giulia del 2017) le covariate sono del primo anno disponibile (2016-2019). Due casi risolti con una tabella di raccordo verificata per nome: San Gerardo di Monza (codice 2015: 030909) e i due stabilimenti dell'AO di Reggio Emilia (l'IRCCS oncologico e' l'AHC, l'Arcispedale esce dal pool perche' della stessa azienda).",
          n_rec),
  "",
  "Specificazioni: **M1** regione + posti letto; **M2** (principale) + reparti, quota diurna, indicatori PNE applicabili, volumi PNE; **M3** M2 + discipline ad alta specialita', quota di terapia intensiva e livello nella rete dell'emergenza (0 nessun pronto soccorso, 1 PS, 2 DEA di I livello, 3 DEA di II livello). Il livello DEA viene dall'elenco del Ministero del 2025: e' una fotografia a fine periodo, non del 2015. Un ospedale di una struttura articolata in piu' stabilimenti, di cui il MdS non riporta lo stabilimento in nessun anno, esce dal pool perche' i posti letto non sono attribuibili.",
  "",
  md_table(dea_t, 0),
  "",
  "## 2. Supporto comune",
  "",
  sprintf("Caliper: 0.5 DS del log dei posti letto (%.3f, cioe' un rapporto massimo di %.2f tra i posti letto della coppia). **%d AHC su %d** non hanno nessun controllo entro il caliper nella loro regione (%d con 0.25 DS). Sono soprattutto i grandi policlinici: nella loro regione non c'e' un ospedale pubblico non accademico di dimensione paragonabile.",
          CAL_05, exp(CAL_05), sum(!support$supporto), nrow(support), sum(support$entro_caliper_025 == 0)),
  "",
  md_table(sup_t, 0),
  "",
  "## 3. Disegno principale",
  "",
  sprintf("Optimal pair matching 1:1 senza reimmissione, regione esatta, caliper 0.5 DS sul log dei posti letto, distanza di Mahalanobis sulle covariate M2 (optmatch; le coppie fuori caliper hanno un costo fisso, quindi la soluzione massimizza il numero di coppie e poi minimizza la distanza). **%d coppie**, tutti gli AHC con supporto comune. Bilanciamento sulle covariate di M3 (SMD con DS degli AHC; %s non entrano nella distanza):",
          nrow(pw_main), paste(setdiff(COVS_M3, COVS_M2), collapse = ", ")),
  "",
  md_table(bal_t, 3),
  "",
  "Resta uno sbilanciamento sulla dimensione (entro regione gli AHC restano i piu' grandi) e sulle covariate che non entrano nella distanza: alta specialita' e livello DEA (tra le coppie ci sono anche gli IRCCS monospecialistici senza pronto soccorso). I disegni D04 e D16 le includono. Love plot in `loveplot_main.pdf`, coppie in `matched_pairs_main.csv`.",
  "",
  "## 4. Risultato principale",
  "",
  sprintf("Stesso stimatore di WP1 (set comune della coppia-anno, almeno 5 indicatori, pesi uguali). Delle %d coppie, **%d** hanno almeno 5 indicatori in comune in almeno un anno: le altre sono quasi tutte IRCCS monospecialistici, che condividono pochi indicatori PNE con un ospedale generale.",
          nrow(pw_main), m_all$n_ahc),
  "",
  sprintf("- **Tutti gli indicatori**: %+.3f, IC 95%% %s, p t = %s, p Wilcoxon = %s.",
          m_all$delta, ci_txt(m_all$ci_lo, m_all$ci_hi), fmt_p(m_all$p), fmt_p(m_all$p_wilcox)),
  sprintf("- **Solo indicatori di esito**: %+.3f, IC 95%% %s, p t = %s, p Wilcoxon = %s.",
          m_out$delta, ci_txt(m_out$ci_lo, m_out$ci_hi), fmt_p(m_out$p), fmt_p(m_out$p_wilcox)),
  sprintf("- **Confronto non aggiustato** con tutti i controlli della regione (D02): %+.3f (p = %s) su tutti gli indicatori, %+.3f (p = %s) sugli esiti.",
          crude$delta[crude$indicatori == "tutti"], fmt_p(crude$p[crude$indicatori == "tutti"]),
          crude$delta[crude$indicatori == "esito"], fmt_p(crude$p[crude$indicatori == "esito"])),
  "",
  sprintf("Il vantaggio degli AHC rispetto alla media regionale sparisce quando il confronto e' con ospedali di dimensione e profilo di servizi simili. Con %d coppie la differenza minima rilevabile (potenza 80%%, alfa 5%%) e' circa %.2f DS.",
          m_all$n_ahc, mde),
  "",
  sprintf("Correzione di Abadie e Imbens (2011) per lo sbilanciamento residuo: pendenze qualita'-struttura stimate sui %d controlli a livello di indicatore (effetti fissi indicatore x anno).",
          nrow(ctrl_cov)),
  "",
  md_table(bc_t, 3),
  "",
  "Robustezza a singole coppie (Hodges-Lehmann e stime togliendo una coppia alla volta):",
  "",
  md_table(rb_t, 3),
  "",
  "## 5. Confronto tra disegni",
  "",
  "Stesso stimatore per tutti i disegni: per ogni AHC, media pesata delle differenze con i suoi controlli sul set comune; SE cluster a due vie (AHC, controllo). Colonne: AHC e controlli nella stima, quota del peso su coppie della stessa regione, SMD massima sulle covariate M3.",
  "",
  md_table(des_t, 3),
  "",
  "Grafico in `design_forest.pdf`.",
  "",
  "## 6. Composito di WP1: coppie V5 e coppie WP2",
  "",
  "Stesse specificazioni di WP1 (una scelta alla volta rispetto a S01); dettagli completi in `composite/WP1_summary.md`.",
  "",
  md_table(cmp_t, 3),
  "",
  "## 7. Sensibilita' al confondimento non osservato",
  "",
  "Limite superiore del p-value unilaterale del test di Wilcoxon sulle coppie principali sotto un confondente non osservato di intensita' Gamma (Rosenbaum 2002). Con Gamma = 1 nessuna differenza e' significativa, quindi non c'e' un risultato da mettere alla prova.",
  "",
  md_table(ro_t, 3),
  "",
  md_table(evals %>% transmute(indicatori, delta, rr_approssimato, evalue_stima, evalue_limite_ic), 3),
  "",
  "## 8. AHC esclusi dal confronto principale",
  "",
  "`delta_vs_regione`: stesso stimatore, AHC contro tutti i controlli puliti della sua regione (pesi uguali).",
  "",
  md_table(ex_t, 3),
  "",
  "## 9. Test",
  "",
  sprintf("WP2: %d / %d test superati (`checks_wp2.txt`). WP1 sulle coppie WP2: %d / %d (`composite/checks_wp1.txt`; W7 vale solo per le coppie V5).",
          sum(checks2$esito), nrow(checks2), sum(checks1$esito), nrow(checks1))
)
writeLines(lines, file.path(OUT2, "WP2_summary.md"))
cat("Scritto:", file.path(OUT2, "WP2_summary.md"), "\n")
