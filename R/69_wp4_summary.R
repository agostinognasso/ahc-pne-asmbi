# =============================================================================
# analysis_rev1 — WP4 Step 69: riepilogo
# =============================================================================
# Usa gli oggetti di R/62_wp4_pertinence.R, R/63_wp4_models.R e R/68_wp4_checks.R
# (stessa sessione) e md_table() e fmt_p() di R/20_wp1_summary.R.
# Output: outputs/wp4/WP4_summary.md
# =============================================================================

# Fuori da RUN.R (solo gli script di WP4) md_table() e fmt_p() non ci sono: si
# prendono le due definizioni, che sono le prime espressioni di R/20_wp1_summary.R
if (!exists("md_table") || !exists("fmt_p")) {
  for (e in parse("R/20_wp1_summary.R", n = 2, encoding = "UTF-8")) eval(e)
}

fp    <- function(p) ifelse(is.na(p), "", fmt_p(p))
ci3   <- function(lo, hi) ifelse(is.na(lo), "", sprintf("[%+.3f, %+.3f]", lo, hi))
n_chr <- function(x) ifelse(is.na(x), "", as.character(as.integer(round(x))))
si_no <- function(p) ifelse(p < 0.05, "si'", "nessuna evidenza")
m_of  <- function(k, term) models4 %>% filter(id == k, termine == term)

# -----------------------------------------------------------------------------
# Valori
# -----------------------------------------------------------------------------
# Famiglia: stesse righe di models4 (ordine di R/63: primario, poi i 4 secondari)
FAM_ID <- tribble(~id, ~termine, "M1", "S_z", "M1e", "S_z", "M1v", "S_z", "M1q", "Q_z", "M2", "WL_scarto_z")
fam_m <- bind_rows(lapply(seq_len(nrow(FAM_ID)), function(j) m_of(FAM_ID$id[j], FAM_ID$termine[j])))
stopifnot(nrow(family4) == nrow(FAM_ID), isTRUE(all.equal(family4$stima, fam_m$stima)))
g_S <- m_of("M1", "S_z"); g_E <- m_of("M1e", "S_z"); g_V <- m_of("M1v", "S_z")
g_Q <- m_of("M1q", "Q_z"); g_QS <- m_of("M1q", "S_z"); g_Qf <- m_of("M1f", "Q_fwci_z")
g_D <- m_of("M2", "WL_scarto_z"); vol <- m_of("M1v", "vol")
holm_of <- setNames(family4$p_holm, paste(FAM_ID$id, FAM_ID$termine))
e01 <- read.csv(file.path(OUTM, "mlm_estimates.csv")) %>% filter(id == "E01", estimando == "pesi del composito")

# Misura: score del paper (V5), V4 e nuova misura
dm <- as_tibble(by_dom)
d_ict <- dm %>% filter(ambito == "Cerebrovascolare"); d_bpco <- dm %>% filter(ambito == "Respiratorio")
rho_v5 <- cor(p41$v5, p41$quota, method = "spearman"); rho_v4 <- cor(p41$v4, p41$quota, method = "spearman")
# quota delle combinazioni AHC x anno x ambito (con piu' indicatori) in cui lo score del
# paper e' uguale per tutti gli indicatori dell'ambito
v5_cost <- p41[, .(k = uniqueN(cod), rng = diff(range(v5))), by = .(AHC, anno, ambito)][k > 1, mean(rng < 1e-12)]
tot_v <- as_tibble(validation) %>% filter(area == "totale")
v1019 <- tot_v %>% filter(periodo == "2010-19")
v_per <- tot_v %>% filter(periodo != "2010-19") %>% arrange(periodo)
cy <- as_tibble(ch_year)
cy_of <- function(a, v) cy[[v]][cy$anno == a]
low_prec <- as_tibble(by_area) %>% filter(precisione_titolo < 0.8) %>% arrange(precisione_titolo)
no41 <- dm %>% filter(is.na(indicatori_41))

# Moderatore
sd_S <- sd_cells[celle == "principali", S]
N_main <- ai0[AHC %in% AHC_MAIN, .(N = N[1]), by = AHC][order(N)]
sp_of <- function(v) cor(u_main$S, u_main[[v]], method = "spearman")
r_1519 <- merge(u_main, S1519, by = c("AHC", "area"))[, cor(S, S_1519)]
rel_S <- var(cm$S) / (var(cm$S) + mean(cm$S_var))
tail_min <- DM4[which.min(S_z)]
n_tail <- DM4[abs(S_z) > 3, .N]

# M1: differenza prevista, varianza, media di coppia (Mundlak), influenza
p10 <- predicted %>% filter(percentile == 10); p90 <- predicted %>% filter(percentile == 90)
mdd_S <- mdd4 %>% filter(id == "M1", termine == "S_z")
v4t <- setNames(variance4$M0, variance4$componente); v4m <- setNames(variance4$M1, variance4$componente)
pm1 <- m_of("M1", "S_z_pm")
# pendenza tra coppie = gamma_S + gamma_M (Mundlak)
tra_of <- function(k) {
  f <- fits4[[k]]; v <- TERM_OF[[k]]
  mlm_contrast(f, setNames(as.numeric(names(f$coef) %in% c(v, paste0(v, "_pm"))), names(f$coef)))
}
tra <- tra_of("M1"); tra_ext <- tra_of("X_ext")
sd_pm <- sd(D1[, .(pm = S_z_pm[1]), by = pid]$pm)
pm_all <- models4 %>% filter(grepl("_pm$", termine))
lo_i <- which.min(loo4_tab$gamma_S_senza_coppia); hi_i <- which.max(loo4_tab$gamma_S_senza_coppia)

# M2 e placebo; M3
m2b_s <- m_of("M2b", "WLb_scarto_z"); m2f_s <- m_of("M2f", "WF_scarto_z")
m2b_m <- m_of("M2b", "WLb_media_z"); m2f_m <- m_of("M2f", "WF_media_z")
m3a <- m_of("M3a", "S_z"); m3c <- m_of("M3c", "S_z")

# Sensibilita' (ordine di R/63)
X_ID <- grep("^X_", names(TERM_OF), value = TRUE)
sens4 <- models4 %>% filter(paste(id, termine) %in% paste(X_ID, TERM_OF[X_ID])) %>% arrange(match(id, X_ID))
stopifnot(nrow(sens4) == length(X_ID))
sx <- sens4 %>% filter(id != "X_ter")
s_lo <- sx %>% slice(which.min(stima)); s_hi <- sx %>% slice(which.max(stima))
nome <- function(x) sub("^[^:]+: ", "", x)
ci0 <- sens4$ci_lo < 0 & sens4$ci_hi > 0
ter <- sens4 %>% filter(id == "X_ter")
sx_of <- function(k) sens4 %>% filter(id == k)
chk4 <- sum(checks4$esito)

# -----------------------------------------------------------------------------
# Tabelle
# -----------------------------------------------------------------------------
risposte <- tibble(
  domanda = c(
    "lo score di pertinenza del paper misura la ricerca nell'area dell'indicatore? (punti 3 e 6)",
    "la nuova misura e' validata? (punto 1)",
    "la differenza AHC - controllo dipende dalla ricerca dell'AHC nell'area dell'indicatore? (punto 3)",
    "e dalla qualita' della ricerca? (punto 3)",
    "la pertinenza predice gli esiti con ritardo? (punto 8)",
    "l'associazione e' propria della ricerca dell'AHC? (lato controllo come placebo)",
    "quanto pesa l'incertezza della misura? (punto 4)",
    "i risultati dipendono dalle scelte sulla misura? (punto 4)"),
  risposta = c(
    sprintf(paste("no: e' quasi costante entro l'ambito; ictus e BPCO valgono tutti e due %.3f, con il %.1f%% di",
                  "AHC-anni non nulli. Con la nuova misura sono l'%.2f%% e lo %.2f%% degli articoli; Spearman con lo",
                  "score del paper %.2f"),
            d_ict$v5_media_41, d_ict$v5_non_zero_41_pct, d_ict$quota_media_pct, d_bpco$quota_media_pct, rho_v5),
    sprintf(paste("contro il MeSH, indicizzazione indipendente, il titolo ha precisione %.2f e recall %.2f (2010-19;",
                  "precisione tra %.2f e %.2f dal 2005-09 al 2020-24); senza le aree con precisione < 0.8 (%s)",
                  "gamma_S = %+.3f %s"),
            v1019$precisione_titolo, v1019$recall_titolo, min(v_per$precisione_titolo), max(v_per$precisione_titolo),
            paste(low_prec$area, collapse = ", "), sx_of("X_prec")$stima, ci3(sx_of("X_prec")$ci_lo, sx_of("X_prec")$ci_hi)),
    sprintf(paste("%s: gamma_S = %+.3f per DS di specializzazione %s, wild p = %s; dal 10o al 90o percentile %+.3f %s;",
                  "differenza minima rilevabile %.2f per DS"),
            si_no(g_S$p_wild), g_S$stima, ci3(g_S$ci_lo, g_S$ci_hi), fp(g_S$p_wild), pred_9010$stima,
            ci3(pred_9010$ci_lo, pred_9010$ci_hi), mdd_S$mdd_80),
    sprintf("%s: gamma_Q = %+.3f per DS del percentile di citazione (wild p = %s, Holm %s); con log(1 + FWCI) %+.3f",
            si_no(holm_of[["M1q Q_z"]]), g_Q$stima, fp(g_Q$p_wild), fp(holm_of[["M1q Q_z"]]), g_Qf$stima),
    sprintf(paste("%s: scarto della finestra t-3..t-1 gamma_D = %+.3f (wild p = %s, Holm %s); placebo con la finestra",
                  "futura t+1..t+3 %+.3f (wild p = %s)"),
            si_no(holm_of[["M2 WL_scarto_z"]]), g_D$stima, fp(g_D$p_wild), fp(holm_of[["M2 WL_scarto_z"]]),
            m2f_s$stima, fp(m2f_s$p_wild)),
    sprintf("%s: lato AHC %+.3f (p = %s; wild p = %s, fuori famiglia), lato controllo %+.3f (wild p = %s)%s",
            ifelse(sign(m3a$stima) == sign(m3c$stima), "nessuna evidenza", "da discutere"), m3a$stima, fp(m3a$p),
            fp(m3a$p_wild), m3c$stima, fp(m3c$p_wild),
            ifelse(sign(m3a$stima) == sign(m3c$stima), ": i due lati vanno nello stesso verso", "")),
    sprintf(paste("affidabilita' di S sulle celle principali %.2f: S e' la media a posteriori EB e l'errore residuo va",
                  "nella componente coppia x area; con le sole unita' in cui i dati pesano almeno meta' gamma_S = %+.3f",
                  "(%d coppie)"), rel_S, sx_of("X_rel")$stima, sx_of("X_rel")$coppie),
    sprintf("%s: %d sensibilita' (misura, periodo, campione, aree, pesi), %s; stime da %+.3f a %+.3f",
            ifelse(all(ci0), "no", "in parte"), nrow(sens4),
            ifelse(all(ci0), "tutte con IC che comprende lo zero",
                   paste("IC che esclude lo zero:", paste(nome(sens4$specificazione[!ci0]), collapse = ", "))),
            s_lo$stima, s_hi$stima)),
  dove = c("2", "2, 9", "5, 6", "6", "7", "8", "3, 9", "9"))

dom_t <- dm %>% filter(!is.na(indicatori_41)) %>%
  transmute(ambito, indicatori = n_chr(indicatori_41), score_paper = sprintf("%.3f", v5_media_41),
            paper_non_nulli_pct = sprintf("%.1f", v5_non_zero_41_pct), score_V4 = sprintf("%.3f", v4_media_41),
            articoli_pertinenti_pct = sprintf("%.2f", quota_media_pct),
            ahc_anni_con_articoli_pct = sprintf("%.1f", non_zero_pct), articoli_2015_24 = n_chr(articoli_1524))
val_t <- bind_rows(v_per, v1019) %>%
  transmute(periodo, mesh = n_chr(mesh), titolo = n_chr(titolo), entrambi = n_chr(entrambi),
            precisione = precisione_titolo, recall = recall_titolo)
area_t <- as_tibble(by_area) %>%
  transmute(area = sprintf("%s (%s)", area, area_it), ambito, indicatori, articoli_2010_14 = n_chr(articoli_1014),
            ahc_principali_senza = n_chr(ahc22_zero_1014), AI_mediano = ai_mediana_22,
            AI_10_90 = sprintf("%.2f-%.2f", ai_p10_22, ai_p90_22), precisione = precisione_titolo, recall = recall_titolo)
pred_t <- predicted %>% filter(percentile %in% c(5, 10, 25, 50, 75, 90, 95)) %>%
  transmute(percentile = n_chr(percentile), S_in_DS = sprintf("%+.2f", S_z), stima, ic_95 = ci3(ci_lo, ci_hi), p = fp(p))
var_t4 <- variance4 %>% transmute(componente, M0, M1, quota_spiegata)
fam_t4 <- family4 %>% transmute(ruolo, test, stima, ic_95 = ci3(ci_lo, ci_hi), p_modello = fp(p_modello),
                                p_wild = fp(p_wild), p_holm = fp(p_holm))
M2_ROWS <- tribble(~id, ~termine, ~anni, ~finestra, ~parte,
  "M2", "WL_scarto_z", "2015-24", "t-3..t-1", "scarto (gamma_D)", "M2", "WL_media_z", "2015-24", "t-3..t-1", "media dell'unita'",
  "M2b", "WLb_scarto_z", "2015-21", "t-3..t-1", "scarto", "M2b", "WLb_media_z", "2015-21", "t-3..t-1", "media dell'unita'",
  "M2f", "WF_scarto_z", "2015-21", "t+1..t+3 (placebo)", "scarto", "M2f", "WF_media_z", "2015-21", "t+1..t+3 (placebo)", "media dell'unita'")
m2_t <- M2_ROWS %>% left_join(models4 %>% select(id, termine, stima, ci_lo, ci_hi, p, p_wild, celle), by = c("id", "termine")) %>%
  transmute(anni, finestra, parte, celle = n_chr(celle), stima, ic_95 = ci3(ci_lo, ci_hi), p_modello = fp(p), p_wild = fp(p_wild))
sens_t4 <- sens4 %>% transmute(analisi = specificazione, coppie = n_chr(coppie), celle = n_chr(celle), stima,
                               ic_95 = ci3(ci_lo, ci_hi), p_modello = fp(p))

# -----------------------------------------------------------------------------
# Testo
# -----------------------------------------------------------------------------
lines4 <- c(
  "# WP4 — Pertinenza della ricerca come moderatore: risultati",
  "",
  sprintf(paste("Generato il %s da `R/69_wp4_summary.R`. Modello multilivello di D5 (d), stima principale del paper (D6),",
                "con la struttura di D7, sulle celle principali (%d coppie, %d coppie-anno, %d celle), piu' la componente",
                "coppia x area clinica e la pertinenza della ricerca dell'AHC come moderatore di ogni cella. Estimando",
                "descrittivo (D4). Differenze AHC - controllo in DS del logit (pesi del composito); positivo = AHC migliore."),
          format(Sys.Date(), "%d/%m/%Y"), uniqueN(DM4$pid), uniqueN(DM4$pair_anno), nrow(DM4)),
  "",
  sprintf(paste("**Lista dei termini** (`data/pertinence_terms.csv`, MD5 %s): congelata il 29/09/2026, prima",
                "delle stime con gli esiti. Misura, modelli, sensibilita' e famiglia di test sono stati fissati",
                "prima delle stime."),
          MD5_TERMS),
  "",
  "## 1. Sintesi dei risultati",
  "",
  md_table(risposte, 3),
  "",
  "## 2. La misura",
  "",
  sprintf(paste("Regola: un articolo e' pertinente a un'area clinica se tra i suoi major topic MeSH c'e' uno dei",
                "descrittori dell'area (per codice), oppure se il titolo contiene uno dei termini dell'area, con i confini",
                "di parola e le varianti britanniche. Lista: %d righe, %d incluse (%d descrittori MeSH, %d termini del",
                "titolo), %d aree cliniche per i 41 indicatori. Articoli OpenAlex dei 49 AHC, 2005-2024: %s, di cui %s",
                "pertinenti ad almeno un'area."),
          nrow(terms), sum(terms$incluso), sum(terms$incluso & terms$canale == "mesh"),
          sum(terms$incluso & terms$canale == "titolo"), length(AREAS),
          format(nrow(arts), big.mark = " "), format(uniqueN(hits$row), big.mark = " ")),
  "",
  sprintf(paste("Lo score del paper (V5) dipende dal canale L1 di OpenAlex ed e' quasi costante entro l'ambito: nel",
                "%.0f%% delle combinazioni AHC-anno e' uguale per tutti gli indicatori dell'ambito, e ictus e BPCO valgono",
                "tutti e due %.3f. Lo score article-level di V4, mai usato nel paper, cerca i termini senza confini di",
                "parola: 'PE' (embolia polmonare) e' una sottostringa del %.1f%% dei titoli 2015-24 e una parola nello",
                "%.2f%% (test P2); per l'embolia (409, 410) vale %.3f, contro lo %.2f%% degli articoli con la nuova misura."),
          100 * v5_cost, d_ict$v5_media_41, 100 * pe_sub, 100 * pe_wrd, p41[cod %in% c(409, 410), mean(v4)],
          p41[cod %in% c(409, 410), 100 * mean(quota)]),
  "",
  "Tab. 1 del paper e nuova misura, per ambito, sulle stesse terne (49 AHC x 2015-2024, 41 indicatori):",
  "",
  md_table(dom_t, 3),
  "",
  sprintf(paste("Nuova misura: quota degli articoli dell'AHC nell'anno pertinenti all'area dell'indicatore. Sulle terne",
                "dei 41 indicatori lo score del paper e la nuova misura hanno Spearman %.2f; V4 e nuova misura %.2f.%s"),
          rho_v5, rho_v4,
          if (nrow(no41)) sprintf(" %s (%s indicatori nella Tab. 1 del paper) non ha indicatori tra i 41.",
                                  paste(no41$ambito, collapse = ", "), paste(no41$indicatori_51, collapse = ", ")) else ""),
  "",
  paste("Validazione automatica: il titolo contro il MeSH major, sugli articoli con MeSH major. Il MeSH e' assegnato",
        "dagli indicizzatori NLM, quindi e' un riferimento indipendente dalla regola del titolo. Misura quanto il titolo",
        "trova gli stessi articoli del MeSH. Le aree in cui i due canali concordano meno sono escluse in una",
        "sensibilita' (sezione 9)."),
  "",
  md_table(val_t, 3),
  "",
  sprintf(paste("La copertura MeSH cala: articoli con MeSH major %.0f%% nel 2010, %.0f%% nel 2015, %.0f%% nel 2020,",
                "%.0f%% nel 2023, %.1f%% nel 2024. Le coppie articolo-area trovate solo dal titolo passano dal %.0f%%",
                "del 2010 al %.0f%% del 2020. Servono quindi tutti e due i canali, e il riferimento dell'indice di",
                "attivita' si ricalcola in ogni finestra: un calo comune a tutti gli AHC si annulla."),
          cy_of(2010, "mesh_major_pct"), cy_of(2015, "mesh_major_pct"), cy_of(2020, "mesh_major_pct"),
          cy_of(2023, "mesh_major_pct"), cy_of(2024, "mesh_major_pct"), cy_of(2010, "solo_titolo_pct"),
          cy_of(2020, "solo_titolo_pct")),
  "",
  paste("Per area: articoli pertinenti nel 2010-14 (49 AHC), AHC principali senza articoli, indice di attivita'",
        "dei 22 AHC principali (con shrinkage; 1 = profilo medio dei 49 AHC), precisione e recall del titolo sul 2010-2019:"),
  "",
  md_table(area_t, 2),
  "",
  sprintf(paste("Precisione del titolo sotto 0.8: %s. Una sensibilita' esclude queste aree (sezione 9); la principale",
                "non cambia."),
          if (nrow(low_prec)) paste(sprintf("%s %.2f", low_prec$area, low_prec$precisione_titolo), collapse = ", ") else "nessuna"),
  "",
  "## 3. Il moderatore e la sua incertezza",
  "",
  "Per ogni AHC e area clinica, nel periodo di partenza 2010-14, prima degli esiti (2015-2024):",
  "",
  paste("- indice di attivita' AI = (n_ag / N_a) / (n_g / N): quota degli articoli dell'AHC nell'area rispetto a quella",
        "dei 49 AHC insieme;"),
  "- shrinkage empirical Bayes Poisson-gamma per area: con pochi articoli attesi AI va verso 1;",
  sprintf(paste("- S = log AI centrato entro l'AHC: conta solo il profilo relativo tra le aree. Quanti articoli dichiarano",
                "l'azienda come affiliazione cambia molto tra AHC (2010-14: da %d articoli, %s, a %d, %s), quindi",
                "l'ammontare assoluto di ricerca non si confronta tra AHC;"),
          N_main$N[1], N_main$AHC[1], N_main$N[nrow(N_main)], N_main$AHC[nrow(N_main)]),
  sprintf("- ogni variante si divide per la sua DS sulle celle principali (S: %.3f).", sd_S),
  "",
  "Profili dei 22 AHC principali in `pertinence_profiles.pdf`.",
  "",
  sprintf(paste("Unita' AHC x area dei 22 AHC principali: %d; %d (%.0f%%) senza articoli pertinenti nel 2010-14, che lo",
                "shrinkage tiene. Il %.0f%% delle celle principali ha S calcolato su 0 articoli."),
          nrow(u_main), sum(u_main$n == 0), 100 * mean(u_main$n == 0), 100 * mean(cm$n == 0)),
  "",
  sprintf(paste("- Spearman di S con le varianti: solo MeSH %.2f, solo titolo %.2f, senza shrinkage %.2f, 2005-14 %.2f,",
                "2015-24 %.2f. Correlazione tra 2010-14 e 2015-19: %.2f. Nelle finestre t-3..t-1 il %.0f%% della",
                "varianza sta tra le unita' AHC x area e il %.0f%% nel tempo."),
          sp_of("S_mesh"), sp_of("S_titolo"), sp_of("S_raw"), sp_of("S_0514"), sp_of("S_1524"), r_1519,
          100 * dec$tra / (dec$tra + dec$entro), 100 * dec$entro / (dec$tra + dec$entro)),
  sprintf(paste("- Qualita' (Q): percentile di citazione normalizzato di OpenAlex degli articoli pertinenti, come scarto",
                "dalla media dell'AHC, con shrinkage di credibilita' (k = %.0f articoli); log(1 + FWCI) come sensibilita'",
                "(k = %.0f). Spearman con S %.2f e %.2f; tra le due misure %.2f. Il log del FWCI relativo previsto dal",
                "piano non si puo' stimare: con le code pesanti del FWCI la varianza tra unita' stimata con i momenti e'",
                "negativa, e Q varrebbe 0 ovunque."),
          attr(q0, "k"), attr(q1, "k"), sp_of("Q"), sp_of("Q_fwci"), cor(u_main$Q, u_main$Q_fwci, method = "spearman")),
  sprintf(paste("- Incertezza: sulle celle principali la varianza di S e' %.3f e la varianza a posteriori media %.3f",
                "(mediana %.3f), quindi l'affidabilita' di S e' %.2f. Il %.0f%% delle celle ha peso dei dati",
                "w = E / (E + b) >= 0.5."),
          var(cm$S), mean(cm$S_var), median(cm$S_var), rel_S, 100 * mean(cm$w >= 0.5)),
  sprintf(paste("- L'imputazione multipla dal posterior prevista nel piano e' stata tolta prima delle stime: le estrazioni",
                "non condizionano sugli esiti, quindi attenuerebbero gamma_S verso zero (con affidabilita' %.2f, di circa",
                "%.0f volte). S e' la media a posteriori, cioe' una calibrazione della regressione; l'errore residuo della",
                "misura sta a livello di coppia x area, e lo assorbe la componente coppia x area del modello. Sensibilita':",
                "solo le unita' con w >= 0.5; S troncato a +/-3 DS."), rel_S, 1 / rel_S),
  sprintf(paste("- Coda sinistra: con zero articoli e molti attesi, S e' molto negativo nelle aree con prior disperso:",
                "minimo %.1f DS (%s, %s); %d celle principali oltre +/-3 DS."),
          tail_min$S_z, tail_min$AHC, tail_min$area, n_tail),
  "",
  "## 4. Modello",
  "",
  paste("Il modello della stima principale (E01: differenze AHC - controllo sui logit standardizzati con le varianze",
        "campionarie note; indicatori a effetti fissi a somma zero; coppia, coppia x indicatore costante + AR(1), coppia",
        "x anno, cella), con due aggiunte, la componente coppia x area clinica e i moderatori della cella:"),
  "",
  "`d_pti = alpha_i + gamma_S S_pg + gamma_M Sbar_p + u_p + b_pg + w_pi + r_pit + a_pt + e_pti + errore campionario (varianza nota v_pti)`",
  "",
  "- S_pg: specializzazione dell'AHC della coppia p nell'area g dell'indicatore i, per 1 DS;",
  paste("- Sbar_p: media di S sulle celle della coppia (Mundlak). Con Sbar_p e gli indicatori a effetti fissi gamma_S e'",
        "una stima entro la coppia: confronta aree diverse dello stesso AHC e AHC diversi sullo stesso indicatore;"),
  paste("- b_pg: coppia x area, annidata nella coppia (la REML resta a blocchi per coppia). Serve perche' gli indicatori",
        "della stessa area condividono il moderatore, e assorbe l'errore residuo della misura;"),
  paste("- stima REML a blocchi per coppia: senza moderatori ne' coppia x area riproduce E01 (test P6); con moderatore",
        "e coppia x area coincide con metafor::rma.mv (test P7)."),
  "",
  sprintf(paste("Inferenza come per la stima principale: t con %d gradi di liberta' (coppie - 1), SE robusto per coppia",
                "(CR1) e wild cluster bootstrap ristretto (pesi di Webb, B = 9999). Calibrazione di gamma_S sotto H0",
                "simulata dal modello M1 (test P8, 400 simulazioni): i test al 5%% rifiutano il %.2f%% delle volte (t del",
                "modello), il %.2f%% (CR1) e il %.2f%% (wild)."),
          f1$G - 1, 100 * cal4[["modello"]], 100 * cal4[["cr1"]], 100 * cal4[["wild"]]),
  "",
  "## 5. Risultato principale (M1)",
  "",
  sprintf(paste("- **gamma_S (M1, %d coppie, %d celle)**: %+.3f per DS di specializzazione, IC 95%% %s; p del modello %s,",
                "wild bootstrap %s. SE del modello %.3f, CR1 %.3f."),
          g_S$coppie, g_S$celle, g_S$stima, ci3(g_S$ci_lo, g_S$ci_hi), fp(g_S$p), fp(g_S$p_wild), g_S$se, g_S$se_cr1),
  sprintf(paste("- **Differenza prevista** (pesi del composito, coppia con la specializzazione media): %+.3f %s al 10o",
                "percentile di S (%+.2f DS), %+.3f %s al 90o (%+.2f DS); 90o meno 10o %+.3f %s. Senza moderatori (M0)",
                "%+.3f %s; E01, senza la componente coppia x area, %+.3f."),
          p10$stima, ci3(p10$ci_lo, p10$ci_hi), q1090[[1]], p90$stima, ci3(p90$ci_lo, p90$ci_hi), q1090[[2]],
          pred_9010$stima, ci3(pred_9010$ci_lo, pred_9010$ci_hi), e_M0$stima, ci3(e_M0$ci_lo, e_M0$ci_hi), e01$stima),
  sprintf(paste("- **Differenza minima rilevabile** (potenza 80%%): %.3f per DS con il SE del modello (%.3f con il CR1),",
                "cioe' %.2f tra il 10o e il 90o percentile. Nel piano, a priori: 0.10-0.12."),
          mdd_S$mdd_80, mdd_S$mdd_80_cr1, mdd_S$mdd_80 * (q1090[[2]] - q1090[[1]])),
  sprintf("- Senza una coppia alla volta gamma_S va da %+.3f (senza %s) a %+.3f (senza %s).",
          loo4_tab$gamma_S_senza_coppia[lo_i], loo4_tab$AHC[lo_i], loo4_tab$gamma_S_senza_coppia[hi_i], loo4_tab$AHC[hi_i]),
  "",
  "Differenza prevista per percentile di S sulle celle principali (`wp4_predicted.pdf`):",
  "",
  md_table(pred_t, 3),
  "",
  "Componenti di varianza senza moderatori (M0) e con S (M1):",
  "",
  md_table(var_t4, 4),
  "",
  sprintf(paste("Il moderatore non spiega la variabilita' specifica del servizio: coppia x area + coppia x indicatore %.3f",
                "in M0 e %.3f in M1. La componente coppia x area vale %.3f (DS %.2f). La varianza di coppia, gia' piccola",
                "(%.4f), scende a %.4f con la media di coppia del moderatore."),
          v4t[["coppia x area + coppia x indicatore"]], v4m[["coppia x area + coppia x indicatore"]],
          v4m[["coppia x area"]], sqrt(v4m[["coppia x area"]]), v4t[["coppia"]], v4m[["coppia"]]),
  "",
  sprintf(paste("Media di coppia (Mundlak), che non era un test dichiarato: il suo coefficiente, %+.3f %s (p = %s), e' la",
                "differenza tra la pendenza tra coppie e quella entro la coppia. La pendenza tra coppie e' %+.3f %s",
                "(p = %s), cioe' %+.3f per DS della media di coppia (DS %.2f tra le %d coppie)%s. E' un confronto tra",
                "%d coppie, non tra aree dello stesso AHC: dipende da quali indicatori ogni coppia ha in comune e da",
                "fattori di coppia non misurati, e non si legge come effetto della ricerca. Nell'estensione a %d coppie",
                "la pendenza tra coppie e' %+.3f (p = %s); nelle altre stime il coefficiente della media di coppia va da",
                "%+.2f a %+.2f."),
          pm1$stima, ci3(pm1$ci_lo, pm1$ci_hi), fp(pm1$p), tra$stima, ci3(tra$ci_lo, tra$ci_hi), fp(tra$p),
          tra$stima * sd_pm, sd_pm, f1$G,
          ifelse(tra$p < 0.05, sprintf(": le coppie in cui l'AHC e' specializzato nelle aree degli indicatori in comune hanno differenze un po' piu' %s",
                                       ifelse(tra$stima < 0, "basse", "alte")), ""),
          f1$G, fits4$X_ext$G, tra_ext$stima, fp(tra_ext$p), min(pm_all$stima), max(pm_all$stima)),
  "",
  "## 6. Famiglia di test: esiti, volume, qualita', dinamica",
  "",
  paste("Famiglia dichiarata nel piano prima delle stime. Primario: gamma_S di M1, con il p del wild bootstrap.",
        "Secondari, con la correzione di Holm: gamma_S sui soli esiti, gamma_S al netto del volume relativo, gamma_Q,",
        "gamma_D."),
  "",
  md_table(fam_t4, 4),
  "",
  sprintf("%s. Il primario ha p = %s; i secondari aggiustati vanno da %s a %s.",
          ifelse(any(family4$p_holm < 0.05), paste("Significativi al 5% dopo Holm:",
                 paste(family4$test[family4$p_holm < 0.05], collapse = "; ")), "Nessun test della famiglia e' significativo al 5%"),
          fp(g_S$p_wild), fp(min(family4$p_holm[-1])), fp(max(family4$p_holm[-1]))),
  "",
  sprintf("- **Soli esiti** (%d celle): gamma_S = %+.3f %s, wild p = %s.", g_E$celle, g_E$stima, ci3(g_E$ci_lo, g_E$ci_hi),
          fp(g_E$p_wild)),
  sprintf(paste("- **Volume relativo** della cella, log(n_AHC / n_controllo): %+.3f per unita' di log %s, p = %s.%s E' una",
                "covariata, fuori dalla famiglia: puo' essere la relazione volume-esito, ma anche l'effetto dei tassi",
                "calcolati su pochi casi. Al netto del volume gamma_S = %+.3f %s (wild p = %s, Holm %s)."),
          vol$stima, ci3(vol$ci_lo, vol$ci_hi), fp(vol$p),
          ifelse(vol$p < 0.05, ifelse(vol$stima > 0, " L'AHC fa meglio del controllo dove tratta piu' pazienti.",
                                      " L'AHC fa peggio del controllo dove tratta piu' pazienti."), ""),
          g_V$stima, ci3(g_V$ci_lo, g_V$ci_hi), fp(g_V$p_wild), fp(holm_of[["M1v S_z"]])),
  sprintf(paste("- **Qualita'**: gamma_Q = %+.3f per DS del percentile di citazione %s (wild p = %s, Holm %s); nello",
                "stesso modello gamma_S = %+.3f. Con log(1 + FWCI) gamma_Q = %+.3f %s, p = %s."),
          g_Q$stima, ci3(g_Q$ci_lo, g_Q$ci_hi), fp(g_Q$p_wild), fp(holm_of[["M1q Q_z"]]), g_QS$stima,
          g_Qf$stima, ci3(g_Qf$ci_lo, g_Qf$ci_hi), fp(g_Qf$p)),
  "- **Dinamica** (gamma_D): sezione 7.",
  "",
  "## 7. Dinamica e placebo",
  "",
  sprintf(paste("M2: per ogni anno t la specializzazione nella finestra t-3..t-1, scomposta nella media dell'unita' AHC x",
                "area sugli anni e nello scarto da questa media, tutte e due divise per la DS di S della finestra sulle",
                "celle principali (%.3f); effetti anno. gamma_D, il coefficiente dello scarto, dice se nella stessa unita'",
                "gli anni con piu' ricerca recente hanno differenze migliori. Placebo: la finestra futura t+1..t+3 sul",
                "2015-2021 (DS %.3f), confrontata con M2 sugli stessi anni."), sd_wl, sd_wf),
  "",
  md_table(m2_t, 3),
  "",
  sprintf(paste("gamma_D = %+.3f %s (wild p = %s); differenza minima rilevabile %.3f per DS. Sul 2015-2021 lo scarto",
                "della finestra passata vale %+.3f (wild p = %s) e quello della finestra futura %+.3f (wild p = %s). La",
                "media dell'unita' vale %+.3f con la finestra passata e %+.3f con quella futura: misura la specializzazione",
                "stabile dell'unita', che non ha un ordine nel tempo, quindi non distingue un effetto con ritardo, che si",
                "legge nello scarto."),
          g_D$stima, ci3(g_D$ci_lo, g_D$ci_hi), fp(g_D$p_wild), mdd4$mdd_80[mdd4$termine == "WL_scarto_z"],
          m2b_s$stima, fp(m2b_s$p_wild), m2f_s$stima, fp(m2f_s$p_wild), m2b_m$stima, m2f_m$stima),
  "",
  "## 8. Lato AHC e lato controllo (M3)",
  "",
  paste("M1 stimato sugli z logit del solo AHC e del solo controllo, ciascuno con la sua varianza nota. Se la ricerca",
        "dell'AHC migliorasse i suoi esiti nell'area, il lato AHC avrebbe gamma_S positivo e il lato controllo nullo. Il",
        "lato controllo fa da placebo: se anche il controllo va meglio o peggio nelle aree in cui l'AHC fa ricerca,",
        "l'associazione riflette l'organizzazione della rete regionale o la casistica, non la ricerca dell'AHC."),
  "",
  sprintf(paste("Lato AHC %+.3f %s, p del modello %s, wild %s; lato controllo %+.3f %s, p del modello %s, wild %s.%s%s"),
          m3a$stima, ci3(m3a$ci_lo, m3a$ci_hi), fp(m3a$p), fp(m3a$p_wild), m3c$stima, ci3(m3c$ci_lo, m3c$ci_hi),
          fp(m3c$p), fp(m3c$p_wild),
          ifelse(sign(m3a$stima) == sign(m3c$stima),
                 sprintf(paste(" I due lati vanno nello stesso verso, e gamma_S di M1 (%+.3f) e' circa la loro",
                               "differenza: non emerge un effetto proprio della ricerca dell'AHC."), g_S$stima), ""),
          ifelse(m3a$p_wild < 0.05 & m3a$stima < 0,
                 sprintf(paste(" Il p del wild bootstrap del lato AHC (%s) e' fuori dalla famiglia e va nel verso",
                               "opposto a un effetto positivo della ricerca; il t del modello da' p = %s."),
                         fp(m3a$p_wild), fp(m3a$p)), "")),
  "",
  "## 9. Sensibilita'",
  "",
  paste("Sensibilita' di gamma_S, per 1 DS della variante del moderatore; tutte con la media di coppia e la componente",
        "coppia x area (`wp4_forest.pdf`, insieme alla famiglia, ai lati e ai placebo). Sono fissate prima delle stime,",
        "tranne quella senza le aree con precisione del titolo < 0.8: e' aggiunta il 30/09/2026, dopo le stime",
        "principali ma prima di stimarla."),
  "",
  md_table(sens_t4, 3),
  "",
  sprintf(paste("%s; senza i terzili le stime vanno da %+.3f (%s) a %+.3f (%s). Terzili: il terzile alto contro il",
                "basso vale %+.3f %s, p = %s, cioe' %+.3f per DS di differenza media di S tra i due terzili (%.2f DS)."),
          ifelse(all(ci0), "Tutti gli IC comprendono lo zero",
                 paste("IC che esclude lo zero:", paste(nome(sens4$specificazione[!ci0]), collapse = ", "))),
          s_lo$stima, nome(s_lo$specificazione), s_hi$stima, nome(s_hi$specificazione),
          ter$stima, ci3(ter$ci_lo, ter$ci_hi), fp(ter$p), ter$per_ds, d31),
  "",
  sprintf(paste("- Canale: solo MeSH %+.3f, solo titolo %+.3f. Ciascuna variante usa solo una parte della lista (i",
                "descrittori o i termini del titolo) e la conclusione non cambia: e' improbabile che piccoli ritocchi",
                "della lista la cambino."),
          sx_of("X_mesh")$stima, sx_of("X_tit")$stima),
  sprintf(paste("- Periodo: con la specializzazione contemporanea (2015-24) e con la media delle finestre t-3..t-1 le",
                "stime sono %+.3f (p = %s) e %+.3f (p = %s). La principale usa il 2010-14 perche' la ricerca misurata",
                "deve precedere gli esiti."),
          sx_of("X_1524")$stima, fp(sx_of("X_1524")$p), sx_of("X_media")$stima, fp(sx_of("X_media")$p)),
  sprintf("- Campione: senza %s (meno di 100 articoli nel 2010-14) %+.3f; unita' con w >= 0.5 %+.3f (%d coppie, %d celle).",
          paste(NO_VS, collapse = " e "), sx_of("X_noVS")$stima, sx_of("X_rel")$stima, sx_of("X_rel")$coppie,
          sx_of("X_rel")$celle),
  sprintf(paste("- Aree in cui il titolo concorda meno con il MeSH (precisione < 0.8: %s): senza di loro %+.3f %s,",
                "p = %s (%d coppie, %d celle)."),
          paste(sprintf("%s %.2f", low_prec$area, low_prec$precisione_titolo), collapse = ", "),
          sx_of("X_prec")$stima, ci3(sx_of("X_prec")$ci_lo, sx_of("X_prec")$ci_hi), fp(sx_of("X_prec")$p),
          sx_of("X_prec")$coppie, sx_of("X_prec")$celle),
  "",
  "## 11. Test",
  "",
  sprintf(paste("%d / %d test superati (`checks_wp4.txt`). P1-P5, P9 e le estrazioni di P11 riguardano la misura e sono",
                "stati scritti e superati prima delle stime con gli esiti; P6-P8, P10, P12 e il bootstrap di P11 riguardano",
                "i modelli. P12 controlla la sensibilita' senza le aree con precisione del titolo < 0.8."),
          chk4, nrow(checks4)))
lines4 <- gsub("p = <0.001", "p < 0.001", lines4, fixed = TRUE)

writeLines(lines4, file.path(OUT4, "WP4_summary.md"))

# Valori usati solo nel testo del riepilogo, salvati anche per il manoscritto
# (R/70_paper_numbers.R); aggiunto il 30/09/2026
scal4 <- tribble(
  ~chiave, ~valore, ~testo,
  "termini_righe", nrow(terms), NA, "termini_inclusi", sum(terms$incluso), NA,
  "termini_mesh", sum(terms$incluso & terms$canale == "mesh"), NA,
  "termini_titolo", sum(terms$incluso & terms$canale == "titolo"), NA, "aree", length(AREAS), NA,
  "articoli", nrow(arts), NA, "articoli_pertinenti", uniqueN(hits$row), NA, "v5_costante_quota", v5_cost, NA,
  "N_min", N_main$N[1], N_main$AHC[1], "N_max", N_main$N[nrow(N_main)], N_main$AHC[nrow(N_main)],
  "sd_S", sd_S, NA, "unita_22", nrow(u_main), NA, "unita_zero", sum(u_main$n == 0), NA,
  "celle_S_zero_quota", mean(cm$n == 0), NA,
  "sp_mesh", sp_of("S_mesh"), NA, "sp_titolo", sp_of("S_titolo"), NA, "sp_raw", sp_of("S_raw"), NA,
  "sp_0514", sp_of("S_0514"), NA, "sp_1524", sp_of("S_1524"), NA, "r_1519", r_1519, NA,
  "quota_tra_finestre", dec$tra / (dec$tra + dec$entro), NA,
  "var_S", var(cm$S), NA, "var_post_media", mean(cm$S_var), NA, "rel_S", rel_S, NA, "w05_quota", mean(cm$w >= 0.5), NA,
  "S_min", tail_min$S_z, paste(tail_min$AHC, tail_min$area), "celle_oltre3", n_tail, NA,
  "sp_Q", sp_of("Q"), NA, "sp_Qf", sp_of("Q_fwci"), NA, "k_Q", attr(q0, "k"), NA, "k_Qf", attr(q1, "k"), NA,
  "sd_media_coppia", sd_pm, NA,
  "cal_modello", cal4[["modello"]], NA, "cal_cr1", cal4[["cr1"]], NA, "cal_wild", cal4[["wild"]], NA)
write.csv(scal4, file.path(OUT4, "wp4_scalars.csv"), row.names = FALSE)
write.csv(bind_rows(tra %>% mutate(campione = "principale", .before = 1), tra_ext %>% mutate(campione = "estensione", .before = 1)),
          file.path(OUT4, "wp4_between_pairs.csv"), row.names = FALSE)
cat("Scritto:", file.path(OUT4, "WP4_summary.md"), "\n")
