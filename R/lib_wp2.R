# =============================================================================
# analysis_rev1 — Funzioni WP2 (matching)
# =============================================================================
# Covariate strutturali misurate nel 2015, pool di controllo, optimal matching
# con caliper, metodi alternativi, stimatore comune a tutti i disegni,
# bilanciamento, sensibilita' al confondimento non osservato.
# Richiede R/00_setup.R e R/lib_wp1.R.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(optmatch); library(MatchIt); library(WeightIt)
  library(cobalt); library(fixest)
})
select <- dplyr::select

OUT2 <- file.path(OUT, "wp2")
dir.create(OUT2, showWarnings = FALSE)

F_DISC <- file.path(RAW, "mds_posti_letto_disciplina_2010_2019.csv")
F_UNIV <- file.path(RAW, "mds_personale_universitario_T1B_2010_2019.xls")

ANNO_BASE <- 2015

# Discipline ad alta specialita' (codici MdS): cardiochirurgia adulti e pediatrica
# (07, 06), chirurgia maxillo-facciale, pediatrica, plastica, toracica, vascolare
# (10-14), ematologia (18), unita' spinale (28), neurochirurgia adulti e pediatrica
# (30, 76), grandi ustioni (46, 47), nefrologia per trapianto di rene (48),
# oncoematologia pediatrica (65), terapia intensiva neonatale (73), nefrologia e
# urologia pediatrica (77, 78)
ALTA_SPEC <- c("06", "07", "10", "11", "12", "13", "14", "18", "28", "30",
               "46", "47", "48", "65", "73", "76", "77", "78")
# Terapia intensiva, unita' coronarica, terapia intensiva neonatale
ICU <- c("49", "50", "73")

# Status universitario, IRCCS o di ente di ricerca (tipologia PNE o tipo MdS)
wp2_academic <- function(tipologia, tipo_mds) {
  grepl("UNIVERSIT|INTEGRATA CON IL S\\.S\\.N|SCIENTIFICO|RICERCA", tipologia) |
    grepl("Universit|universit|IRCCS|Policlinico|Ente di ricerca", tipo_mds)
}

classify_macroarea <- function(cod) {
  case_when(
    cod %in% c(10, 20, 30, 70)               ~ "Nord-Ovest",
    cod %in% c(41, 42, 50, 60, 80)           ~ "Nord-Est",
    cod %in% c(90, 100, 110, 120)            ~ "Centro",
    cod %in% c(130, 140, 150, 160, 170, 180) ~ "Sud",
    cod %in% c(190, 200)                     ~ "Isole",
    TRUE                                     ~ "Altro"
  )
}

# -----------------------------------------------------------------------------
# 1. Posti letto per stabilimento e disciplina (MdS), dal 2015
# -----------------------------------------------------------------------------
# Il PNE usa i codici struttura correnti anche per gli anni passati: gli ospedali
# ricodificati dopo il 2015 (riforme di Veneto e Friuli-Venezia Giulia nel 2017,
# alcuni in Campania e Lazio nel 2018-2019) si collegano al MdS solo dall'anno
# della ricodifica. Per loro le covariate si misurano nel primo anno disponibile.
wp2_disciplines <- function(years = ANNO_BASE:2019) {
  x <- fread(F_DISC, sep = ";", encoding = "Latin-1", colClasses = "character")
  setnames(x, make.names(names(x)))
  x <- x[Anno %in% as.character(years)]
  num <- c("N..Reparti", "Posti.letto.Day.Hospital", "Posti.letto.Day.Surgery",
           "Totale.posti.letto")
  x[, (num) := lapply(.SD, as.numeric), .SDcols = num]
  x[, `:=`(sub   = trimws(Subcodice),
           disc  = trimws(Codice.disciplina),
           tipo_disc = trimws(Tipo.di.Disciplina),
           key_str = as.character(as.integer(Codice.struttura)),
           azienda = paste0(trimws(Codice.Regione), "_", trimws(Codice.Azienda)))]
  x[, key_sub := ifelse(sub == "", NA_character_,
                        as.character(as.numeric(paste0(Codice.struttura, sub))))]
  x[]
}

wp2_disc_profile <- function(x, by) {
  x[, .(nome_mds    = trimws(Denominazione.Struttura.Stabilimento[1]),
        beds_tot    = sum(Totale.posti.letto),
        beds_acute  = sum(Totale.posti.letto[tipo_disc == "ACUTI"]),
        beds_day    = sum(Posti.letto.Day.Hospital + Posti.letto.Day.Surgery),
        n_wards     = sum(N..Reparti),
        beds_icu    = sum(Totale.posti.letto[disc %in% ICU]),
        n_alta_spec = uniqueN(disc[disc %in% ALTA_SPEC & Totale.posti.letto > 0]),
        tipo_mds    = paste(unique(trimws(Descrizione.tipo.struttura)), collapse = " | "),
        azienda     = paste(unique(azienda), collapse = " | ")),
    by = by]
}

# Codici PNE senza corrispondenza diretta nel MdS dell'anno base (tabella di
# raccordo verificata per nome):
# - San Gerardo di Monza: il PNE usa per tutti gli anni il codice della fondazione
#   IRCCS (030926, dal 2023); nel 2015 era la struttura 030909.
# - Reggio Emilia: dal 2017 gli stabilimenti dell'AO confluiscono nell'AUSL-IRCCS
#   (struttura 080021). Nel 2015 l'Arcispedale (8002106) e l'IRCCS oncologico
#   (8002107, l'AHC) erano gli stabilimenti 01 e 02 della struttura 080903.
MDS_RACCORDO_SUB <- c("8002106" = "8090301", "8002107" = "8090302")
MDS_RACCORDO_STR <- c("3092601" = "30909")

# Collegamento codice PNE -> MdS. Collegamenti esatti: lo stabilimento (struttura
# + subcodice) o la struttura intera quando non e' articolata in stabilimenti
# (codice PNE senza le ultime due cifre, come in WP0). Tra i collegamenti esatti
# si usa il primo anno disponibile dal 2015. Se la struttura e' articolata in
# stabilimenti ma quello del PNE non c'e' in nessun anno, i posti letto non sono
# attribuibili ("struttura con piu' stabilimenti"). Per i codici in tabella di
# raccordo, le chiavi indicate.
wp2_link_disc <- function(codici, x) {
  cs     <- as.character(codici)
  cs_sub <- ifelse(cs %in% names(MDS_RACCORDO_SUB), MDS_RACCORDO_SUB[cs], cs)
  cs_str <- ifelse(cs %in% names(MDS_RACCORDO_STR), MDS_RACCORDO_STR[cs], sub("\\d{2}$", "", cs_sub))
  multi <- x[, .(multi = any(sub != "")), by = .(Anno, key_str)]
  a <- merge(data.table(codice = codici, key_sub = cs_sub),
             wp2_disc_profile(x[!is.na(key_sub)], c("Anno", "key_sub")), by = "key_sub")
  b <- merge(merge(data.table(codice = codici, key_str = cs_str),
                   wp2_disc_profile(x, c("Anno", "key_str")), by = "key_str"),
             multi, by = c("Anno", "key_str"))
  a[, link := "stabilimento"]
  b[, link := fifelse(multi, "struttura con piu' stabilimenti", "struttura")]
  cand <- rbind(a[, !"key_sub"], b[, !c("key_str", "multi")])
  cand[, ambiguo := link == "struttura con piu' stabilimenti"]
  best <- cand[order(codice, ambiguo, Anno, link != "stabilimento")][, .SD[1], by = codice]
  best[, anno_mds := as.integer(Anno)][, c("Anno", "ambiguo") := NULL]
  tibble(codice = codici) %>% left_join(as_tibble(best), by = "codice")
}

# -----------------------------------------------------------------------------
# 1b. Livello nella rete dell'emergenza (elenco del Ministero, 2025)
# -----------------------------------------------------------------------------
# 0 nessun pronto soccorso, 1 pronto soccorso (anche solo pediatrico), 2 DEA di
# I livello, 3 DEA di II livello. Lo stabilimento se e' nell'elenco, altrimenti la
# struttura se e' elencata senza subcodice, altrimenti nessun pronto soccorso.
# L'elenco usa i codici correnti, come il PNE.
F_DEA <- file.path(RAW, "Strutture_Emergenza_2025.xlsx")

wp2_dea <- function(codici) {
  x <- read_excel(F_DEA, sheet = 1, col_types = "text") %>%
    transmute(str = `Codice struttura`, sub = trimws(coalesce(Subcodice, "")),
              livello = `Livello Emergenza`, ps_ped = !is.na(`Pronto Soccorso Pediatrico`)) %>%
    mutate(key_sub = ifelse(sub == "", NA_character_, as.character(as.numeric(paste0(str, sub)))),
           key_str = as.character(as.integer(str)),
           dea = case_when(livello == "DEA2" ~ 3L, livello == "DEA1" ~ 2L,
                           livello == "PS" | ps_ped ~ 1L))
  stopifnot(!anyNA(x$dea))
  cs <- as.character(codici)
  st <- x %>% filter(is.na(key_sub))
  s1 <- x$dea[match(cs, x$key_sub)]
  s2 <- st$dea[match(sub("\\d{2}$", "", cs), st$key_str)]
  tibble(codice = codici, dea = coalesce(s1, s2, 0L),
         dea_fonte = case_when(!is.na(s1) ~ "stabilimento", !is.na(s2) ~ "struttura",
                               TRUE ~ "non in elenco"))
}

# -----------------------------------------------------------------------------
# 2. Personale universitario per azienda (Conto annuale, tabella T1B)
# -----------------------------------------------------------------------------
wp2_univ_staff <- function(years = ANNO_BASE:2019) {
  key <- function(d) paste0(trimws(d[["CODICE REGIONE"]]), "_", trimws(d[["CODICE AZIENDA"]]))
  n31 <- function(d) as.numeric(d[["PERSONALE AL 31/12"]])
  bind_rows(lapply(years, function(y) {
    tot <- read_excel(F_UNIV, sheet = paste("T1B", y), skip = 2, col_types = "text")
    med <- read_excel(F_UNIV, sheet = paste("T1B", y, "pers medico e infermie"),
                      skip = 2, col_types = "text")
    a <- tibble(azienda = key(tot), n = n31(tot)) %>% filter(!is.na(n)) %>%
      group_by(azienda) %>% summarise(univ_tot = sum(n), .groups = "drop")
    b <- tibble(azienda = key(med), categoria = med[["PERSONALE MEDICO E INFERMIERISTICO"]],
                n = n31(med)) %>%
      filter(!is.na(n), grepl("MEDIC", toupper(categoria))) %>%
      group_by(azienda) %>% summarise(univ_medici = sum(n), .groups = "drop")
    full_join(a, b, by = "azienda") %>% mutate(anno_mds = y)
  })) %>%
    mutate(across(c(univ_tot, univ_medici), ~ coalesce(.x, 0)))
}

# -----------------------------------------------------------------------------
# 3. Distanze e optimal matching 1:1 con caliper
# -----------------------------------------------------------------------------
wp2_pooled_cov <- function(X, treat) {
  nt <- sum(treat == 1); nc <- sum(treat == 0)
  ((nt - 1) * cov(X[treat == 1, , drop = FALSE]) +
     (nc - 1) * cov(X[treat == 0, , drop = FALSE])) / (nt + nc - 2)
}

# Matrice delle distanze AHC x controlli (anche con un solo AHC o un solo controllo)
wp2_mahal <- function(Xt, Xc, S_inv) {
  D <- matrix(0, nrow(Xt), nrow(Xc))
  for (i in seq_len(nrow(Xt))) {
    dif <- sweep(Xc, 2, Xt[i, ])
    D[i, ] <- sqrt(rowSums((dif %*% S_inv) * dif))
  }
  D
}

# Optimal pair matching senza reimmissione entro ogni strato esatto. Le coppie
# fuori caliper hanno costo fisso 'penalty': la soluzione massimizza prima il
# numero di coppie entro caliper, poi minimizza la distanza totale di quelle
# coppie. Le coppie fuori caliper vengono scartate. Se in uno strato i controlli
# sono meno degli AHC, i ruoli si invertono (stesso ottimo): restano abbinati
# tanti AHC quanti sono i controlli.
wp2_optimal <- function(d, covs, width, exact = "regione_cod", cal_var = "log_beds",
                        S_inv = NULL, penalty = 1e4) {
  X <- as.matrix(d[, covs])
  if (is.null(S_inv)) S_inv <- solve(wp2_pooled_cov(X, d$is_ahc))
  out <- list()
  for (s in unique(d[[exact]][d$is_ahc == 1])) {
    it <- which(d$is_ahc == 1 & d[[exact]] == s)
    ic <- which(d$is_ahc == 0 & d[[exact]] == s)
    if (length(ic) == 0) next
    D  <- wp2_mahal(X[it, , drop = FALSE], X[ic, , drop = FALSE], S_inv)
    ok <- abs(outer(d[[cal_var]][it], d[[cal_var]][ic], "-")) <= width
    keep <- rowSums(ok) > 0
    if (!any(keep)) next
    it <- it[keep]; D <- D[keep, , drop = FALSE]; ok <- ok[keep, , drop = FALSE]
    C <- ifelse(ok, D, penalty)
    dimnames(C) <- list(paste0("t", it), paste0("c", ic))
    if (length(it) == 1) {
      pr <- tibble(i_t = it, i_c = ic[which.min(C[1, ])])
    } else if (length(ic) == 1) {
      pr <- tibble(i_t = it[which.min(C[, 1])], i_c = ic)
    } else {
      pm <- suppressWarnings(pairmatch(if (nrow(C) > ncol(C)) t(C) else C,
                                       controls = 1, tol = 1e-6))
      pm <- pm[!is.na(pm)]
      g  <- split(names(pm), as.character(pm))
      pr <- bind_rows(lapply(g, function(u) tibble(
        i_t = as.integer(sub("^t", "", u[startsWith(u, "t")])),
        i_c = as.integer(sub("^c", "", u[startsWith(u, "c")])))))
    }
    pr$dist <- C[cbind(match(paste0("t", pr$i_t), rownames(C)),
                       match(paste0("c", pr$i_c), colnames(C)))]
    out[[length(out) + 1]] <- pr
  }
  pr <- bind_rows(out) %>% filter(dist < penalty)
  tibble(codice_ahc = d$codice[pr$i_t], codice_ctrl = d$codice[pr$i_c],
         dist = pr$dist, w = 1)
}

# Numero massimo di coppie entro caliper (abbinamento bipartito di cardinalita'
# massima, cammini aumentanti): serve a verificare l'ottimalita' del matching
wp2_max_cardinality <- function(d, width, exact = "regione_cod", cal_var = "log_beds") {
  total <- 0
  for (s in unique(d[[exact]][d$is_ahc == 1])) {
    it <- which(d$is_ahc == 1 & d[[exact]] == s)
    ic <- which(d$is_ahc == 0 & d[[exact]] == s)
    if (!length(ic)) next
    ok <- abs(outer(d[[cal_var]][it], d[[cal_var]][ic], "-")) <= width
    match_c <- rep(NA_integer_, length(ic))
    seen <- logical(length(ic))
    augment <- function(i) {   # algoritmo di Kuhn
      for (j in which(ok[i, ])) {
        if (seen[j]) next
        seen[j] <<- TRUE
        if (is.na(match_c[j]) || augment(match_c[j])) { match_c[j] <<- i; return(TRUE) }
      }
      FALSE
    }
    for (i in seq_along(it)) { seen[] <- FALSE; augment(i) }
    total <- total + sum(!is.na(match_c))
  }
  total
}

# -----------------------------------------------------------------------------
# 4. Dai risultati di MatchIt / WeightIt alla tabella delle coppie pesate
# -----------------------------------------------------------------------------
# Tabella comune a tutti i disegni: una riga per coppia (AHC h, controllo c) con
# peso w_hc; per ogni AHC i pesi sommano a 1.
wp2_pw_matchmatrix <- function(m, d) {
  mm <- m$match.matrix
  tibble(i_t = as.integer(rep(rownames(mm), ncol(mm))), i_c = as.integer(as.vector(mm))) %>%
    filter(!is.na(i_c)) %>%
    transmute(codice_ahc = d$codice[i_t], codice_ctrl = d$codice[i_c], w = 1) %>%
    group_by(codice_ahc) %>% mutate(w = w / sum(w)) %>% ungroup()
}

wp2_pw_subclass <- function(sub, d) {
  s <- tibble(codice = d$codice, is_ahc = d$is_ahc, s = sub) %>% filter(!is.na(s))
  inner_join(s %>% filter(is_ahc == 1) %>% select(s, codice_ahc = codice),
             s %>% filter(is_ahc == 0) %>% select(s, codice_ctrl = codice),
             by = "s", relationship = "many-to-many") %>%
    group_by(codice_ahc) %>% mutate(w = 1 / n()) %>% ungroup() %>% select(-s)
}

wp2_pw_weights <- function(wt, d) {
  ctrl <- tibble(codice_ctrl = d$codice[d$is_ahc == 0], wc = wt[d$is_ahc == 0]) %>%
    filter(wc > 0) %>% mutate(wc = wc / sum(wc))
  tidyr::crossing(codice_ahc = d$codice[d$is_ahc == 1 & wt > 0], ctrl) %>% rename(w = wc)
}

# Pesi per unita' (per il bilanciamento): AHC 1 se presente, controllo = somma
# dei pesi ricevuti (in unita' di AHC)
wp2_unit_weights <- function(pw, d) {
  wc <- pw %>% group_by(codice_ctrl) %>% summarise(w = sum(w), .groups = "drop")
  ifelse(d$is_ahc == 1, as.numeric(d$codice %in% pw$codice_ahc),
         coalesce(wc$w[match(d$codice, wc$codice_ctrl)], 0))
}

# -----------------------------------------------------------------------------
# 5. Stimatore comune: differenza sul set comune di ogni coppia AHC-controllo
# -----------------------------------------------------------------------------
# Per coppia-anno: media delle differenze z sugli indicatori applicabili a
# entrambi (almeno K_min); per coppia: media sugli anni; per AHC: media pesata
# sui suoi controlli (pesi rinormalizzati sulle coppie valide); stima = media
# sugli AHC. SE cluster a due vie (AHC, controllo): per coppie 1:1 senza
# reimmissione coincide con l'errore standard del t appaiato.
wp2_effect <- function(z, pw, K_min = 5, tipo_ind = NULL) {
  Z <- as.data.table(z)
  if (!is.null(tipo_ind)) Z <- Z[tipo == tipo_ind]
  Z <- Z[, .(codice, anno, cod, z)]
  P <- as.data.table(pw)[, .(codice_ahc, codice_ctrl, w)][, pid := .I]
  za <- merge(P[, .(pid, codice = codice_ahc)], Z, by = "codice", allow.cartesian = TRUE)
  zc <- merge(P[, .(pid, codice = codice_ctrl)], Z, by = "codice", allow.cartesian = TRUE)
  pd <- merge(za[, .(pid, anno, cod, za = z)], zc[, .(pid, anno, cod, zc = z)],
              by = c("pid", "anno", "cod"))
  py <- pd[, .(delta = mean(za - zc), K = .N), by = .(pid, anno)][K >= K_min]
  pp <- py[, .(delta = mean(delta), n_years = .N), by = pid]
  pp <- merge(P, pp, by = "pid")
  pp[, w := w / sum(w), by = codice_ahc]
  dh <- pp[, .(d = sum(w * delta), n_ctrl = .N), by = codice_ahc]
  fit <- feols(delta ~ 1, data = pp, weights = ~w,
               cluster = ~ codice_ahc + codice_ctrl, notes = FALSE)
  se <- unname(se(fit)[1])
  G  <- min(uniqueN(pp$codice_ahc), uniqueN(pp$codice_ctrl))
  est <- unname(coef(fit)[1])
  one_to_one <- all(dh$n_ctrl == 1) && !anyDuplicated(pp$codice_ctrl)
  list(ahc = as_tibble(dh), pair = as_tibble(pp),
       summary = tibble(n_ahc = nrow(dh), n_ctrl = uniqueN(pp$codice_ctrl),
                        n_pair_years = nrow(py[pid %in% pp$pid]),
                        delta = est, se = se,
                        ci_lo = est - qt(.975, G - 1) * se, ci_hi = est + qt(.975, G - 1) * se,
                        p = 2 * pt(-abs(est / se), G - 1),
                        p_wilcox = if (one_to_one) suppressWarnings(wilcox.test(dh$d))$p.value else NA_real_))
}

# -----------------------------------------------------------------------------
# 6. Bilanciamento
# -----------------------------------------------------------------------------
wp2_balance <- function(d, covs, wt) {
  bt <- bal.tab(d[, covs], treat = d$is_ahc, weights = wt, method = "weighting",
                estimand = "ATT", s.d.denom = "treated", un = TRUE,
                stats = c("mean.diffs", "variance.ratios", "ks.statistics"))
  b <- bt$Balance
  tibble(covariata = rownames(b),
         smd_prima = b$Diff.Un, smd_dopo = b$Diff.Adj,
         vr_prima = b$V.Ratio.Un, vr_dopo = b$V.Ratio.Adj,
         ks_prima = b$KS.Un, ks_dopo = b$KS.Adj)
}

wp2_balance_summary <- function(bal) {
  vr_dev <- function(v) max(pmax(v, 1 / v), na.rm = TRUE)
  tibble(max_abs_smd = max(abs(bal$smd_dopo)), mean_abs_smd = mean(abs(bal$smd_dopo)),
         max_vr = vr_dev(bal$vr_dopo), max_ks = max(bal$ks_dopo),
         max_abs_smd_prima = max(abs(bal$smd_prima)))
}

# -----------------------------------------------------------------------------
# 7. Sensibilita' al confondimento non osservato
# -----------------------------------------------------------------------------
# Limite superiore del p-value unilaterale del test dei ranghi con segno di
# Wilcoxon sotto un confondente di intensita' Gamma (Rosenbaum 2002, cap. 4;
# approssimazione normale), nella direzione della differenza osservata.
wp2_rosenbaum <- function(d, gammas) {
  d <- d[d != 0]
  x <- sign(sum(d)) * d
  n <- length(x)
  Tp <- sum(rank(abs(x))[x > 0])
  sapply(gammas, function(G) {
    p <- G / (1 + G)
    E <- p * n * (n + 1) / 2
    V <- p * (1 - p) * n * (n + 1) * (2 * n + 1) / 6
    1 - pnorm((Tp - E) / sqrt(V))
  })
}

wp2_gamma_crit <- function(d, alpha = 0.025, gammas = seq(1, 5, by = 0.01)) {
  p <- wp2_rosenbaum(d, gammas)
  if (p[1] > alpha) return(NA_real_)
  gammas[max(which(p <= alpha))]
}
