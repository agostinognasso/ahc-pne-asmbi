# =============================================================================
# analysis_rev1 — WP4 Step 68: test automatici
# =============================================================================
# A. Test sulla misura di pertinenza, che non guardano gli esiti (P1-P5, P9 e la
#    parte di P11 sulle estrazioni): usano gli oggetti di R/62_wp4_pertinence.R.
#    Scritti e superati il 29/09/2026 prima delle stime con gli esiti.
# B. Test sui modelli (P6, P7, P8, P10, P12 e la parte di P11 sul bootstrap): usano
#    gli oggetti di R/63_wp4_models.R. P10 controlla la correzione di Holm. P12 controlla la
#    sensibilita' senza le aree con precisione del titolo < 0.8.
# Output: outputs/wp4/checks_wp4.txt
# =============================================================================

checks4 <- tibble(id = character(), descrizione = character(), esito = logical(), dettaglio = character())
add_check4 <- function(id, descrizione, esito, dettaglio) {
  checks4 <<- bind_rows(checks4, tibble(id = id, descrizione = descrizione, esito = isTRUE(esito), dettaglio = dettaglio))
}

# -----------------------------------------------------------------------------
# A. Misura (senza esiti)
# -----------------------------------------------------------------------------

# P1 — confini di parola, varianti britanniche e trattini su casi costruiti; lista
# congelata (MD5) e senza termini generici
# (a) sigle ambigue di V4: come sottostringhe si trovano dentro parole comuni, con i
#     confini di parola solo come parole
wb <- data.table(termine = c("TME", "PE", "CLI", "AMI", "CS"),
                 dentro  = c("TREATMENT", "PERFORMANCE", "CLINICAL", "EXAMINATION", "ECONOMICS"),
                 parola  = c("TME AFTER CHEMORADIATION", "ACUTE PE IN PREGNANCY", "CLI AND REVASCULARIZATION",
                             "AMI PATIENTS", "ELECTIVE CS"))
wb[, `:=`(sotto = stri_detect_regex(dentro, termine),
          dentro_rx = stri_detect_regex(dentro, wp4_title_rx(termine)),
          parola_rx = stri_detect_regex(parola, wp4_title_rx(termine)))]
# (b) titoli costruiti passati per tutta la regola (normalizzazione e lista corrente);
#     aree attese in ordine alfabetico, "" = nessuna
casi <- data.table(titolo = c(
  "Caesarean section rates in Italian hospitals", "Cesarean section rates in Italian hospitals",
  "Induction of labour at term", "Ischaemic stroke: thrombolysis in the elderly",
  "Ischemic stroke: thrombolysis in the elderly", "Haemorrhagic stroke in the elderly",
  "Heat stroke in marathon runners", "Stroke volume variation during anaesthesia",
  "Brain tumour surgery", "Brain tumor surgery", "Non‐small‐cell carcinoma: a review",
  "Sleeve gastrectomy for morbid obesity", "Laparoscopic gastrectomy for gastric cancer",
  "Donor hepatectomy in living donor liver transplantation", "Subcutaneous emphysema after thoracic surgery",
  "AAA+ ATPases in protein quality control", "Endovascular repair of AAA",
  "Wilms tumor 1 expression in acute leukemia", "Wilms tumour in children",
  "Treatment performance in clinical examination", "Stroke and myocardial infarction after CABG",
  "CRC screening uptake", "Postpartum haemorrhage and haemodialysis", "Pulmonary embolism in pregnancy"),
  attese = c("PARTO", "PARTO", "PARTO", "ICTUS", "ICTUS", "", "", "", "TM_CERVELLO", "TM_CERVELLO", "TM_POLMONE",
             "", "TM_STOMACO", "", "", "", "ANEURISMA", "", "TM_RENE", "", "BYPASS;ICTUS;SCA", "TM_COLON;TM_RETTO",
             "IRC;PARTO", "EMBOLIA"))
# canale MeSH: stesso descrittore dell'embolia, major topic oppure no
ui_pe <- terms[area == "EMBOLIA" & canale == "mesh" & incluso == TRUE][order(-articoli)][1]
mini <- rbind(
  casi[, .(TI = titolo, MESH = NA_character_, mesh_ui = NA_character_, mesh_major = NA_character_)],
  data.table(TI = c("A case series", "A case series"), MESH = ui_pe$termine, mesh_ui = ui_pe$ui,
             mesh_major = c("TRUE", "FALSE")))
attese <- c(casi$attese, "EMBOLIA", "")
h_mini <- wp4_hits(mini, terms)
trovate <- sapply(seq_len(nrow(mini)), function(r) paste(sort(h_mini[row == r, area]), collapse = ";"))
norm_ok <- !stri_detect_regex("NON‐SMALL‐CELL", wp4_title_rx("NON-SMALL[- ]CELL")) &&
  stri_detect_regex(wp4_norm("Non‐small‐cell"), wp4_title_rx("NON-SMALL[- ]CELL"))
# (c) termini generici: nessuno tra i descrittori inclusi (per nome e per codice) e
#     nessun termine del titolo incluso li trova da soli
GEN_MESH <- c("HOSPITAL MORTALITY", "ISCHEMIA", "LOWER EXTREMITY", "LAPAROSCOPY", "POSTOPERATIVE COMPLICATIONS",
              "REOPERATION", "CHILD", "PEDIATRICS", "NEUROSURGICAL PROCEDURES", "TREATMENT OUTCOME", "HIP JOINT",
              "KNEE JOINT", "SHOULDER JOINT", "THROMBOEMBOLISM", "RENAL INSUFFICIENCY", "AORTIC ANEURYSM",
              "CEREBROVASCULAR DISORDERS", "OSTEOPOROTIC FRACTURES", "POSTPARTUM PERIOD", "PARTURITION", "GALLBLADDER",
              "CARDIOPULMONARY BYPASS", "FEMORAL FRACTURES")
GEN_TI <- c("CHILDREN", "PEDIATRIC", "NEUROSURGERY", "LAPAROSCOPY", "HOSPITAL MORTALITY", "MORTALITY",
            "POSTOPERATIVE COMPLICATIONS", "REOPERATION", "ISCHEMIA", "ISCHAEMIA", "LOWER EXTREMITY", "SURGERY",
            "CANCER", "TUMOR", "OUTCOMES", "READMISSIONS", "QUALITY OF CARE", "CARDIAC MORTALITY",
            "ACUTE EXACERBATION", "CARDIAC SURGERY", "THORACIC SURGERY", "RENAL SURGERY", "HEPATIC SURGERY",
            "COLORECTAL SURGERY", "BREAST SURGERY", "FRAGILITY FRACTURES", "OSTEOPOROTIC FRACTURES", "KIDNEY FAILURE",
            "RENAL INSUFFICIENCY", "THROMBOSIS", "EMBOLISM", "ANEURYSM", "STENT", "VALVE", "RESECTION", "ARTHROPLASTY",
            "FRACTURE", "DELIVERY", "LABOR", "PREGNANCY", "INFARCTION", "CRANIOTOMY", "VATS", "THROMBECTOMY",
            "WHIPPLE", "AMPUTATION", "DIABETIC FOOT", "PE", "CLI", "PAD", "LEAD", "TME", "CS", "IBR", "BCS", "TSA", "THR")
inc <- terms[incluso == TRUE]
ui_gen <- unique(ml[name %in% GEN_MESH, ui])
gen_mesh <- inc[canale == "mesh" & (termine %in% GEN_MESH | ui %in% ui_gen)]
gen_ti <- rbindlist(lapply(inc[canale == "titolo", termine], function(t) {
  k <- stri_detect_regex(GEN_TI, wp4_title_rx(t))
  if (any(k)) data.table(termine = t, generico = GEN_TI[k]) else NULL
}))
md5_ok <- unname(tools::md5sum(F_TERMS)) == TERMS_MD5 && unname(tools::md5sum(F_AREAS)) == AREAS_MD5
add_check4("P1", "Regola: con i confini di parola le sigle ambigue di V4 non si trovano dentro le parole; titoli costruiti (varianti britanniche, trattini, esclusioni, sigle) e canale MeSH (solo major topic) danno le aree attese; lista congelata (MD5) senza termini generici",
           all(wb$sotto) && !any(wb$dentro_rx) && all(wb$parola_rx) && identical(trovate, attese) && norm_ok &&
             nrow(gen_mesh) == 0 && nrow(gen_ti) == 0 && md5_ok,
           sprintf("sigle %s: sottostringa %d/5, con i confini dentro la parola %d/5, come parola %d/5; titoli costruiti %d/%d come attesi%s; trattino U+2010 normalizzato %s; generici: %d descrittori, %d termini del titolo (%d e %d controllati); MD5 lista %s, aree %s",
                   paste(wb$termine, collapse = "/"), sum(wb$sotto), sum(wb$dentro_rx), sum(wb$parola_rx),
                   sum(trovate == attese), length(attese),
                   if (any(trovate != attese)) paste0(" (diversi: ", paste(which(trovate != attese), collapse = ", "), ")") else "",
                   ifelse(norm_ok, "sì", "no"), nrow(gen_mesh), nrow(gen_ti), length(GEN_MESH), length(GEN_TI),
                   ifelse(unname(tools::md5sum(F_TERMS)) == TERMS_MD5, "uguale a TERMS_MD5", "DIVERSA"),
                   ifelse(unname(tools::md5sum(F_AREAS)) == AREAS_MD5, "uguali ad AREAS_MD5", "DIVERSE")))

# P2 — con la regola di V4 (pattern senza confini di parola) l'estratto riproduce lo
# score di V4; documenta l'errore delle sottostringhe
v4ref <- fread(F_V4_SCORES)[, .(AHC = ahc, anno, cod = as.integer(indicatore_cod), ref = domain_score_v3)]
cmp_v4 <- merge(v4ref, v4, by = c("AHC", "anno", "cod"))
d_v4 <- max(abs(cmp_v4$ref - cmp_v4$v4))
t1524 <- arts$anno %in% 2015:2024
pe_sub <- mean(stri_detect_fixed(toupper(arts$TI[t1524]), "PE"), na.rm = TRUE)
pe_wrd <- mean(stri_detect_regex(ti[t1524], "\\bPE\\b"))
add_check4("P2", "Con la regola di V4 l'estratto degli articoli riproduce domain_scores_v3.csv di V4 (tutte le righe AHC x anno x indicatore)",
           nrow(cmp_v4) == nrow(v4ref) && nrow(v4) == nrow(v4ref) && d_v4 < 1e-12,
           sprintf("%d righe su %d (%d AHC, %d indicatori); scarto massimo %.1e; 'PE' nei titoli 2015-24: come sottostringa %.1f%%, come parola %.2f%%",
                   nrow(cmp_v4), nrow(v4ref), uniqueN(v4ref$AHC), uniqueN(v4ref$cod), d_v4, 100 * pe_sub, 100 * pe_wrd))

# P3 — AHC delle coppie: un solo file OpenAlex ciascuno, codici di wp1_ahc_codes()
amap <- as.data.table(wp1_ahc_map())
oa_files <- if (dir.exists(OA_DIR)) tools::file_path_sans_ext(list.files(OA_DIR, pattern = "\\.RData$")) else NULL
key_ext <- unique(DA_k[, .(codice_ahc, AHC)])
N_base <- ai0[AHC %in% AHC_EXT, .(N = N[1]), by = AHC]
add_check4("P3", "AHC delle coppie (22 principali, 30 con l'estensione): corrispondenza 1:1 tra codice PNE, nome e file OpenAlex; codici di wp1_ahc_codes(); articoli nel periodo di partenza",
           !anyDuplicated(amap$AHC) && !anyDuplicated(amap$codice_pne) && setequal(unique(arts$AHC), amap$AHC) &&
             (is.null(oa_files) || (setequal(oa_files, amap$AHC) && !anyDuplicated(oa_files))) &&
             length(AHC_MAIN) == 22 && length(AHC_EXT) == 30 && all(AHC_MAIN %in% AHC_EXT) &&
             nrow(key_ext) == 30 && !anyDuplicated(key_ext$codice_ahc) && !anyDuplicated(key_ext$AHC) &&
             all(key_ext$codice_ahc %in% wp1_ahc_codes()) && all(N_base$N > 0),
           sprintf("mappa: %d AHC, %d codici; estratto: %d AHC; file nella cartella OpenAlex: %s; coppie: %d AHC principali, %d con l'estensione; articoli 2010-14 da %d (%s) a %d",
                   nrow(amap), uniqueN(amap$codice_pne), uniqueN(arts$AHC),
                   if (is.null(oa_files)) "cartella non disponibile" else as.character(length(oa_files)),
                   length(AHC_MAIN), length(AHC_EXT), min(N_base$N), N_base[which.min(N), AHC], max(N_base$N)))

# P4 — ogni cella del modello ha il moderatore; indicatori, aree e termini
add_check4("P4", "Ogni cella principale e dell'estensione ha il moderatore e tutte le varianti; i 41 indicatori ricadono in 24 aree (una per indicatore); ogni area ha termini inclusi",
           nrow(cm) == nrow(DM_k) && nrow(ce) == nrow(DA_k) && !anyNA(cm[, ..S_VARS]) && !anyNA(ce[, ..S_VARS]) &&
             uniqueN(DM_k$cod) == 41 && nrow(areas) == 41 && !anyDuplicated(areas$cod) && all(DA_k$cod %in% areas$cod) &&
             length(AREAS) == 24 && uniqueN(cm$area) == 24 && setequal(unique(inc$area), AREAS),
           sprintf("celle principali %d (%d coppie), estensione %d (%d coppie); indicatori %d; aree %d, nelle celle principali %d; termini inclusi per area da %d a %d",
                   nrow(cm), uniqueN(cm$pid), nrow(ce), uniqueN(ce$pid), uniqueN(DM_k$cod), length(AREAS), uniqueN(cm$area),
                   min(inc[, .N, by = area]$N), max(inc[, .N, by = area]$N)))

# P5 — indice di attivita': attesi = osservati per area, S a media 0 entro l'AHC in
# tutte le finestre; cambiando il riferimento S cambia solo di una costante per area
win_chk <- c(list("2010-14" = ai0, "2005-14" = mod_window(hits, 2005:2014), "2015-24" = mod_window(hits, 2015:2024),
                  "solo MeSH" = mod_window(hits[mesh == TRUE], WIN_BASE), "solo titolo" = mod_window(hits[titolo == TRUE], WIN_BASE)),
             setNames(lapply(2015:2024, function(t) mod_window(hits, (t - 3):(t - 1))), paste0("t-3..t-1 ", 2015:2024)),
             setNames(lapply(2015:2021, function(t) mod_window(hits, (t + 1):(t + 3))), paste0("t+1..t+3 ", 2015:2021)))
p5_sum  <- max(sapply(win_chk, function(x) x[, abs(sum(n) - sum(E)) / max(1, sum(n)), by = area][, max(V1)]))
p5_mean <- max(sapply(win_chk, function(x) x[N > 0, abs(mean(S)), by = AHC][, max(V1)]))
p5_zero <- all(sapply(win_chk, function(x) all(x[N == 0, S] == 0)))
# riferimento alternativo: profilo degli articoli dei 49 AHC nel 2015-24 invece che nel 2010-14
cnt0  <- wp4_counts(arts, hits, WIN_BASE, AREAS)
p_ref <- cnt0[, .(p = sum(n) / sum(N)), by = area]
p_alt <- wp4_counts(arts, hits, 2015:2024, AREAS)[, .(p = sum(n) / sum(N)), by = area]
ai_alt <- wp4_ai(cnt0, ref = setNames(p_alt$p, p_alt$area))
sh <- merge(ai0[N > 0, .(AHC, area, S)], ai_alt[N > 0, .(AHC, area, S_alt = S)], by = c("AHC", "area"))
sh[, shift := S_alt - S]
lc <- merge(p_ref, p_alt, by = "area", suffixes = c("_ref", "_alt"))[, .(area, lc = log(p_alt / p_ref))]
lc[, atteso := -(lc - mean(lc))]
sh <- merge(sh, lc, by = "area")
p5_const <- sh[, sd(shift), by = area][, max(V1)]
p5_form  <- max(abs(sh$shift - sh$atteso))
add_check4("P5", "Indice di attivita': in ogni area gli attesi sommano agli osservati e S ha media 0 entro l'AHC (0 senza articoli), in tutte le finestre e varianti; con un altro riferimento S cambia solo di una costante per area, pari a -(log c_g - media log c)",
           p5_sum < 1e-10 && p5_mean < 1e-10 && p5_zero && p5_const < 1e-6 && p5_form < 1e-6,
           sprintf("%d finestre; |somma n - somma E| relativo max %.1e; |media di S entro l'AHC| max %.1e; riferimento 2015-24: DS dello spostamento entro l'area max %.1e, scarto dalla formula %.1e, spostamenti da %.2f a %.2f",
                   length(win_chk), p5_sum, p5_mean, p5_const, p5_form, min(lc$atteso), max(lc$atteso)))

# P9 — incertezza del moderatore: media a posteriori in forma di credibilita'
# (peso dei dati w); con 2000 estrazioni dal posterior, media = S e varianza = quella
# analitica di wp4_var_S; le 50 estrazioni salvate sono centrate entro l'AHC
cred <- ai0[, max(abs(ai - (w * n / E + (1 - w) * a / b)))]
big  <- wp4_draw_S(ai0, M = 2000, seed = 99)
vb   <- apply(big, 1, var); va <- wp4_var_S(ai0)
k9   <- ai0$N > 0
z9   <- (rowMeans(big) - ai0$S)[k9] / sqrt(vb[k9] / ncol(big))
r9   <- vb[k9] / va[k9]
cen9 <- max(abs(apply(DRAWS[k9, ], 2, function(s) tapply(s, ai0$AHC[k9], mean))))
rel9 <- var(cm$S) / (var(cm$S) + mean(cm$S_var))
add_check4("P9", "Incertezza del moderatore: media a posteriori = w n/E + (1 - w) a/b; con 2000 estrazioni la media coincide con S (|z| mediano < 1) e la varianza con quella analitica (rapporto mediano tra 0.95 e 1.05); le 50 estrazioni salvate hanno media 0 entro l'AHC",
           cred < 1e-12 && median(abs(z9)) < 1 && abs(median(r9) - 1) < 0.05 && cen9 < 1e-10 && all(DRAWS[!k9, ] == 0),
           sprintf("credibilita': scarto %.1e; |z| mediano %.2f; varianza estratta / analitica: mediana %.3f (10-90%%: %.2f-%.2f); centramento %.1e; celle principali: affidabilita' di S %.2f (varianza di S %.3f, varianza a posteriori media %.3f, mediana %.3f), peso dei dati >= 0.5 nel %.0f%%",
                   cred, median(abs(z9)), median(r9), quantile(r9, 0.1), quantile(r9, 0.9), cen9, rel9, var(cm$S),
                   mean(cm$S_var), median(cm$S_var), 100 * mean(cm$w >= 0.5)))

# -----------------------------------------------------------------------------
# B. Modelli
# -----------------------------------------------------------------------------

# P6 — senza moderatori ne' coppia x area, la REML a blocchi sui dati di WP4 (con le
# colonne dell'area e dei moderatori) riproduce E01 salvato da 42 e 50
e01s <- read.csv(file.path(OUTM, "mlm_estimates.csv")) %>% filter(id == "E01")
ll01 <- read.csv(file.path(OUT, "wp3", "wp3_structures.csv")) %>% filter(grepl("D7", struttura)) %>% pull(logLik)
v01  <- read.csv(file.path(OUTM, "mlm_variance.csv")) %>% filter(modello == "E01 tutti gli indicatori")
n0   <- fits4$N0
e_n0 <- mlm_estimands(n0, DM4)
k6   <- match(e_n0$estimando, e01s$estimando)
cp6  <- c("pair", "pair_ind", "pair_ind_ar", "pair_year", "cell")
d6 <- c(stima = max(abs(e_n0$stima - e01s$stima[k6])), se = max(abs(e_n0$se - e01s$se[k6])),
        ll = abs(n0$logLik - ll01), comp = max(abs(n0$sigma2[cp6] - v01$varianza[match(COMP_LAB[cp6], v01$componente)])))
add_check4("P6", "Senza moderatori ne' coppia x area, mlm_reml sui dati di WP4 riproduce E01 (stime con i due pesi, SE, log-verosimiglianza, componenti salvati da 42 e 50)",
           !anyNA(k6) && length(ll01) == 1 && d6[["stima"]] < 1e-8 && d6[["se"]] < 1e-8 && d6[["ll"]] < 1e-6 && d6[["comp"]] < 1e-8,
           sprintf("E01 %.10f (salvato %.10f); scarti: stime %.1e, SE %.1e, logLik %.1e, componenti %.1e",
                   e_n0$stima[e_n0$estimando == "pesi del composito"], e01s$stima[e01s$estimando == "pesi del composito"],
                   d6[["stima"]], d6[["se"]], d6[["ll"]], d6[["comp"]]))

# P7 — con moderatore e coppia x area, la REML a blocchi coincide con metafor::rma.mv
# (mods e ~ 1 | pair_area), stimati sui processi per contenere i tempi
cmp4 <- function(a, b) {
  nm <- names(a$coef)
  c(ll = abs(a$logLik - b$logLik), comp = max(abs(a$sigma2 - b$sigma2)),
    coef = max(abs(a$coef - b$coef[nm])), se = max(abs(sqrt(diag(a$vcov)) - sqrt(diag(b$vcov))[nm])))
}
v7 <- cmp4(fits4$R7, fits4$V7)
tol7 <- c(ll = 1e-4, comp = 1e-3, coef = 1e-4, se = 1e-4)
add_check4("P7", "Moderatore e coppia x area: REML a blocchi = metafor::rma.mv (log-verosimiglianza, componenti, coefficienti, SE), processi; la REML converge",
           all(v7 <= tol7) && fits4$R7$convergence == 0,
           sprintf("scarti: logLik %.1e, componenti %.1e, coefficienti %.1e, SE %.1e (tolleranze %s); gamma_S %.5f e %.5f; convergenza %d (%s); tempi %.0f s e %.0f s",
                   v7[["ll"]], v7[["comp"]], v7[["coef"]], v7[["se"]], paste(names(tol7), tol7, sep = " ", collapse = ", "),
                   fits4$R7$coef[["S_z"]], fits4$V7$coef[["S_z"]], fits4$R7$convergence, fits4$R7$messaggio,
                   fits4$R7$secondi, fits4$V7$secondi))

# P8 — calibrazione di gamma_S sotto H0 simulata dal modello M1 stimato
cal4 <- mlm_calibrate(D1, g1, L1, D1$v, f1$sigma2, nsim = 400, B = 399, seed = 2031)
add_check4("P8", "Calibrazione di gamma_S (400 simulazioni sotto H0 dal modello M1): rifiuti al 5% tra 2.5% e 8% per il t del modello, il t con SE CR1 e il wild bootstrap",
           all(cal4 >= 0.025 & cal4 <= 0.08),
           sprintf("modello %.3f, CR1 %.3f, wild %.3f", cal4[["modello"]], cal4[["cr1"]], cal4[["wild"]]))

# P10 — famiglia dichiarata e correzione di Holm calcolata a mano
sec4 <- family4 %>% filter(ruolo == "secondario")
holm_hand <- function(p) {
  o <- order(p); m <- length(p)
  adj <- pmin(1, cummax((m - seq_len(m) + 1) * p[o]))
  adj[order(o)]
}
add_check4("P10", "Famiglia dichiarata: 1 test primario (non aggiustato) e 4 secondari; p secondari aggiustati = Holm calcolato a mano = p.adjust(p, 'holm')",
           sum(family4$ruolo == "primario") == 1 && nrow(sec4) == 4 && !anyNA(sec4$p_wild) &&
             isTRUE(all.equal(sec4$p_holm, holm_hand(sec4$p_wild))) && isTRUE(all.equal(sec4$p_holm, p.adjust(sec4$p_wild, "holm"))) &&
             identical(family4$p_holm[family4$ruolo == "primario"], family4$p_wild[family4$ruolo == "primario"]),
           sprintf("primario p %.3f; secondari p %s, aggiustati %s",
                   family4$p_wild[family4$ruolo == "primario"], paste(sprintf("%.3f", sec4$p_wild), collapse = ", "),
                   paste(sprintf("%.3f", sec4$p_holm), collapse = ", ")))

# P11 — riproducibilita' con seed fisso: estrazioni dal posterior (uguali a quelle
# salvate) e wild bootstrap di gamma_S
d11a <- wp4_draw_S(ai0, M = 50, seed = 2026); d11b <- wp4_draw_S(ai0, M = 50, seed = 2026)
saved11 <- readRDS(file.path(OUT4, "pertinence_moderator.rds"))$draws
w11a <- mlm_wild(g1, L1, B = 999, seed = 5); w11b <- mlm_wild(g1, L1, B = 999, seed = 5)
add_check4("P11", "Con seed fisso: estrazioni dal posterior EB riproducibili e uguali a quelle salvate in pertinence_moderator.rds; wild bootstrap di gamma_S riproducibile",
           identical(d11a, d11b) && identical(d11a, saved11) && identical(d11a, DRAWS) && identical(w11a$p, w11b$p),
           sprintf("%d x %d estrazioni (seed 2026): identiche tra due esecuzioni %s, uguali a quelle salvate %s; wild bootstrap p = %.4f e %.4f (B = 999)",
                   nrow(d11a), ncol(d11a), ifelse(identical(d11a, d11b), "sì", "no"), ifelse(identical(d11a, saved11), "sì", "no"),
                   w11a$p, w11b$p))

# P12 — sensibilita' senza le aree in cui il titolo ha precisione < 0.8 rispetto al
# MeSH (2010-19): aree prese dalla validazione di R/62 (non dal file letto in 63);
# campione = celle principali senza le loro celle; la REML converge
low12 <- validation[periodo == "2010-19" & area != "totale" & precisione_titolo < 0.8][order(area)]
D12 <- D_of("X_prec")
cod12 <- sort(unique(DM4[area %in% low12$area, cod]))
add_check4("P12", "Sensibilita' senza le aree con precisione del titolo < 0.8 rispetto al MeSH (2010-19): esclude esattamente quelle aree e tiene tutte le altre celle principali; la REML converge",
           nrow(low12) > 0 && identical(LOW_PREC, low12$area) && !any(D12$area %in% low12$area) &&
             nrow(D12) == DM4[!area %in% low12$area, .N] && identical(D12$cell, DM4[!area %in% low12$area, cell]) &&
             fits4$X_prec$convergence == 0,
           sprintf("aree escluse: %s; indicatori esclusi: %s; celle %d su %d (%d coppie, %d coppie-anno); convergenza %d",
                   paste(sprintf("%s (precisione %.2f)", low12$area, low12$precisione_titolo), collapse = ", "),
                   paste(cod12, collapse = ", "), nrow(D12), nrow(DM4), uniqueN(D12$pid), uniqueN(D12$pair_anno),
                   fits4$X_prec$convergence))

# -----------------------------------------------------------------------------
# Rapporto
# -----------------------------------------------------------------------------
checks4 <- checks4 %>% arrange(as.integer(sub("^P", "", id)))
report4 <- c(sprintf("Test automatici WP4 — %s", format(Sys.time(), "%Y-%m-%d %H:%M")),
             sprintf("Lista dei termini MD5 %s (lista congelata il 29/09/2026)", MD5_TERMS), "",
             sprintf("[%s] %s  %s\n        %s", ifelse(checks4$esito, "PASS", "FAIL"),
                     checks4$id, checks4$descrizione, checks4$dettaglio),
             "", sprintf("Superati: %d / %d", sum(checks4$esito), nrow(checks4)))
writeLines(report4, file.path(OUT4, "checks_wp4.txt"))
cat(report4, sep = "\n")
if (!all(checks4$esito)) warning("Test di WP4 non superati: vedere outputs/wp4/checks_wp4.txt")
