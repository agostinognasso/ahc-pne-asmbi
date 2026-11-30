# =============================================================================
# analysis_rev1 — Funzioni WP1 (indicatori, z-score, confronto appaiato,
# incertezza dei pesi e campionaria)
# =============================================================================
# Richiede R/00_setup.R (percorsi e pacchetti comuni).
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(ggplot2)
})

OUT1 <- file.path(OUT, "wp1")
dir.create(OUT1, showWarnings = FALSE)

# Coppie usate dagli script 13-20; R/35_wp2_composite.R le sostituisce con
# quelle di WP2 e cambia OUT1
PAIRS_FILE  <- file.path(OUT, "matched_data_full.rds")
PAIRS_ID    <- "v5"
PAIRS_LABEL <- "campione matchato di WP0 (GenMatch V5, 48 coppie)"

# Set di 43 indicatori usato nel paper sottomesso (V5)
CODES_V5 <- c(15, 18, 19, 21, 22, 28, 29, 37, 38, 55, 63, 66, 69, 79, 82, 83, 84, 95,
              201, 202, 204, 205, 302, 306, 310, 318, 409, 410, 513, 514, 515, 601,
              602, 605, 606, 612, 620, 621, 630, 640, 652, 661, 727)

# -----------------------------------------------------------------------------
# 1. Metadati dei 51 indicatori della lista PNE 2025
# -----------------------------------------------------------------------------
# direction: +1 = valori alti migliori, -1 = valori alti peggiori.
# Polarita' come in V5; il 68 (tempo di attesa) passa a -1 (in V5 era +1, non usato).
# Il 34 della lista (valvole cardiache) nel dataset scaricato ha codice 35.
wp1_meta <- function(wide) {
  lst <- read_excel(F_IND_LIST)
  names(lst) <- c("ambito", "cod", "descrizione", "panel_2024", "panel_2025", "nota_lista")
  polarity <- tribble(
    ~cod, ~direction,
    621, +1, 620, -1,  15, -1, 201, -1, 515, -1, 513, -1, 514, +1, 630, -1, 409, -1,
     95, -1,  55, -1, 410, -1,  34, -1,  18, -1,  19, -1, 229, -1, 202, +1, 998, +1,
     28, -1,  29, -1, 302, +1,  65, -1,  38, -1, 640, +1,  68, -1,  66, -1,  69, -1,
     79, -1, 601, -1,  63, -1,  82, -1,  83, -1,  84, -1, 205, -1, 306, -1, 310, -1,
    556, +1, 605, -1, 606, +1, 612, -1, 652, -1, 661, +1, 727, -1, 324, -1, 325, -1,
     37, -1, 204, -1, 318, -1,  21, -1,  22, -1, 602, -1
  )
  domain_en <- c(cardiovascolare = "Cardiovascular", cerebrovascolare = "Cerebrovascular",
                 digerente = "Digestive", muscoloscheletrico = "Musculoskeletal",
                 oncologia = "Oncology", pediatria = "Paediatric", perinatale = "Perinatal",
                 respiratorio = "Respiratory", urogenitale = "Urogenital")
  reason <- c(`229` = "indicatore di area: struttura non identificabile",
              `65`  = "indicatore di area: struttura non identificabile",
              `324` = "indicatore di area: struttura non identificabile",
              `325` = "indicatore di area: struttura non identificabile",
              `68`  = "non e' un tasso (tempo di attesa)",
              `556` = "tasso aggiustato non disponibile",
              `998` = "tasso aggiustato non disponibile",
              `652` = "duplicato: nuova versione di 205, solo 2020-2024",
              `661` = "duplicato: nuova versione di 606, solo 2020-2024",
              `605` = "duplicato: versione a 120 giorni di 612 (90 giorni)")
  meta <- lst %>%
    mutate(cod = as.integer(cod),
           code_data = ifelse(cod == 34L, 35L, cod),
           domain = unname(domain_en[tolower(trimws(ambito))])) %>%
    left_join(polarity, by = "cod")
  n_adj <- sapply(meta$code_data, function(k) {
    col <- paste0("tasso_adj_", k)
    if (col %in% names(wide)) sum(!is.na(wide[[col]]) & wide$codice > 100) else 0L
  })
  # Tipo (Donabedian): processo = tempestivita'/appropriatezza/modello organizzativo;
  # esito = mortalita', riammissioni, complicanze, reinterventi
  process <- c(621, 514, 202, 302, 640, 606, 37, 998, 556, 68)
  meta %>%
    mutate(available = n_adj > 0,
           motivo_esclusione = unname(reason[as.character(cod)]),
           included = available & is.na(motivo_esclusione),
           in_v5 = cod %in% CODES_V5,
           tipo = ifelse(cod %in% process, "processo", "esito"))
}

# -----------------------------------------------------------------------------
# 2. Codici PNE degli AHC (stessa mappatura di R/02_matching.R)
# -----------------------------------------------------------------------------
# Una riga per AHC: nome nei file bibliometrici (AHC), codice struttura, codice PNE
wp1_ahc_map <- function() {
  read_excel(F_AHC) %>%
    distinct(AHC, codice_ahc = `Codice struttura`) %>%
    mutate(codice_pne = case_when(
      codice_ahc == 200906 ~ 20090602L,
      codice_ahc == 190960 ~ 19096002L,
      codice_ahc ==  80903 ~  8002107L,
      codice_ahc ==  34185 ~  3092601L,
      TRUE                 ~ as.integer(codice_ahc * 100L + 1L)))
}
wp1_ahc_codes <- function() wp1_ahc_map() %>% pull(codice_pne) %>% unique()

# -----------------------------------------------------------------------------
# 3. Coppie dal matching: una riga per coppia
# -----------------------------------------------------------------------------
wp1_pairs <- function(matched) {
  matched %>%
    mutate(g = ifelse(is_ahc == 1, "ahc", "ctrl")) %>%
    select(subclass, g, codice, namehosp, tipologia, pubblico_privato) %>%
    pivot_wider(names_from = g, values_from = c(codice, namehosp, tipologia, pubblico_privato))
}

# -----------------------------------------------------------------------------
# 4. Pannello lungo: una riga per (struttura, anno, indicatore) applicabile
# -----------------------------------------------------------------------------
wp1_long <- function(wide, meta) {
  m <- meta %>% filter(available)
  keep <- as.vector(outer(c("n", "tasso_adj", "stderror"), m$code_data, paste, sep = "_"))
  wide %>%
    filter(codice > 100) %>%
    select(codice, anno, pubblico_privato, any_of(keep)) %>%
    pivot_longer(-c(codice, anno, pubblico_privato),
                 names_to = c(".value", "code_data"),
                 names_pattern = "^(n|tasso_adj|stderror)_([0-9]+)$") %>%
    mutate(code_data = as.integer(code_data)) %>%
    filter(!is.na(tasso_adj), !is.na(n), n > 0) %>%
    left_join(m %>% select(code_data, cod, domain, tipo, direction, included, in_v5),
              by = "code_data")
}

# -----------------------------------------------------------------------------
# 5. z-score entro anno x indicatore, calcolati sulla popolazione di riferimento
# -----------------------------------------------------------------------------
# scale  : "raw" (tasso aggiustato, come nel paper) o "logit"
# shrink : shrinkage empirical Bayes sulla scala logit (usa stderror PNE)
# winsor : troncamento degli z a +/- winsor
# min_n  : volume minimo per considerare l'indicatore applicabile
wp1_z <- function(long, ref_codes, scale = "raw", shrink = FALSE,
                  winsor = Inf, min_n = 1) {
  if (shrink) scale <- "logit"
  d <- long %>%
    filter(n >= min_n) %>%
    mutate(ref  = codice %in% ref_codes,
           p_cc = pmin(pmax(tasso_adj / 100, 0.5 / n), 1 - 0.5 / n),
           y    = if (scale == "raw") tasso_adj else qlogis(p_cc))
  if (shrink) {
    d <- d %>%
      group_by(anno, cod) %>%
      mutate(mu0    = mean(y[ref]),
             tau2   = max(0, var(y[ref]) - mean(stderror[ref]^2, na.rm = TRUE)),
             lambda = tau2 / (tau2 + stderror^2),
             y      = mu0 + lambda * (y - mu0)) %>%
      ungroup()
  }
  d %>%
    group_by(anno, cod) %>%
    mutate(mu = mean(y[ref]), sigma = sd(y[ref]),
           z  = direction * (y - mu) / sigma) %>%
    ungroup() %>%
    filter(is.finite(z)) %>%
    mutate(z = pmin(pmax(z, -winsor), winsor)) %>%
    select(codice, anno, cod, domain, tipo, direction, n, tasso_adj, stderror, ref, z)
}

# -----------------------------------------------------------------------------
# 6. Differenze AHC - controllo sugli indicatori applicabili a entrambi
# -----------------------------------------------------------------------------
wp1_pair_diffs <- function(z, pairs) {
  za <- z %>% select(codice, anno, cod, domain, tipo, z_ahc = z) %>%
    inner_join(pairs %>% select(subclass, codice = codice_ahc), by = "codice") %>%
    select(-codice)
  zc <- z %>% select(codice, anno, cod, z_ctrl = z) %>%
    inner_join(pairs %>% select(subclass, codice = codice_ctrl), by = "codice") %>%
    select(-codice)
  inner_join(za, zc, by = c("subclass", "anno", "cod")) %>%
    mutate(d = z_ahc - z_ctrl)
}

# -----------------------------------------------------------------------------
# 7. Test sulle differenze per coppia
# -----------------------------------------------------------------------------
wp1_test <- function(x, n_pair_years = NA_integer_) {
  tt <- t.test(x)
  ww <- suppressWarnings(wilcox.test(x))
  tibble(n_pairs = length(x), n_pair_years = n_pair_years, delta = mean(x),
         se = sd(x) / sqrt(length(x)), ci_lo = tt$conf.int[1], ci_hi = tt$conf.int[2],
         p_t = tt$p.value, p_wilcox = ww$p.value)
}

# -----------------------------------------------------------------------------
# 8. Composito appaiato sul set comune della coppia-anno
# -----------------------------------------------------------------------------
# weighting = "flat": media semplice degli indicatori comuni;
#             "domain": media degli ambiti, ciascuno media dei propri indicatori.
wp1_delta <- function(pd, K_min = 5, weighting = "flat") {
  py <- pd %>% group_by(subclass, anno) %>% filter(n() >= K_min)
  py <- if (weighting == "flat") {
    py %>% summarise(delta = mean(d), K = n(), .groups = "drop")
  } else {
    py %>% mutate(K = n()) %>%
      group_by(subclass, anno, K, domain) %>% summarise(dd = mean(d), .groups = "drop_last") %>%
      summarise(delta = mean(dd), n_domains = n(), .groups = "drop")
  }
  pp <- py %>% group_by(subclass) %>%
    summarise(delta = mean(delta), n_years = n(), .groups = "drop")
  list(pair_year = py, pair = pp, summary = wp1_test(pp$delta, nrow(py)))
}

# Composito sul set proprio di ciascun ospedale (logica V5), anni allineati
wp1_own_delta <- function(z, pairs, K_min = 5) {
  own <- z %>% group_by(codice, anno) %>% filter(n() >= K_min) %>%
    summarise(C = mean(z), .groups = "drop")
  a <- own %>% inner_join(pairs %>% select(subclass, codice = codice_ahc), by = "codice") %>%
    select(subclass, anno, Ca = C)
  c <- own %>% inner_join(pairs %>% select(subclass, codice = codice_ctrl), by = "codice") %>%
    select(subclass, anno, Cc = C)
  py <- inner_join(a, c, by = c("subclass", "anno")) %>% mutate(delta = Ca - Cc)
  pp <- py %>% group_by(subclass) %>%
    summarise(delta = mean(delta), n_years = n(), .groups = "drop")
  list(pair_year = py, pair = pp, summary = wp1_test(pp$delta, nrow(py)))
}

# Confronto per gruppo di indicatori (ambito o tipo), senza soglia K: basta un
# indicatore comune del gruppo nella coppia-anno
wp1_by <- function(pd, var = "domain") {
  pd %>%
    rename(gruppo = all_of(var)) %>%
    group_by(gruppo, subclass, anno) %>% summarise(dd = mean(d), .groups = "drop") %>%
    group_by(gruppo, subclass) %>% summarise(delta = mean(dd), ny = n(), .groups = "drop") %>%
    group_by(gruppo) %>% filter(n() >= 3) %>%
    group_modify(~ wp1_test(.x$delta, sum(.x$ny))) %>% ungroup() %>%
    mutate(p_t_bh = p.adjust(p_t, "BH"), p_wilcox_bh = p.adjust(p_wilcox, "BH")) %>%
    rename(!!var := gruppo)
}
wp1_domain <- function(pd) wp1_by(pd, "domain")

# Scomposizione per coppia-anno: indicatori comuni, solo AHC, solo controllo.
# Spiega la differenza tra composito sul set proprio (V5) e sul set comune.
wp1_decompose <- function(z, pairs, K_min = 5) {
  side <- function(col, role) z %>%
    select(codice, anno, cod, z) %>%
    inner_join(pairs %>% select(subclass, codice = all_of(col)), by = "codice") %>%
    group_by(codice, anno) %>% filter(n() >= K_min) %>% ungroup() %>%
    transmute(subclass, anno, cod, z, role = role)
  both <- bind_rows(side("codice_ahc", "ahc"), side("codice_ctrl", "ctrl"))
  valid <- both %>% distinct(subclass, anno, role) %>% count(subclass, anno) %>%
    filter(n == 2) %>% select(-n)
  both %>%
    inner_join(valid, by = c("subclass", "anno")) %>%
    group_by(subclass, anno, cod) %>%
    mutate(set = ifelse(n() == 2, "comune", ifelse(role == "ahc", "solo_ahc", "solo_ctrl"))) %>%
    ungroup()
}

# -----------------------------------------------------------------------------
# 9. Pesi casuali comuni a tutte le unita' (incertezza dei pesi)
# -----------------------------------------------------------------------------
# Matrici coppia-anno x indicatore: differenze (0 se non comune) e maschera.
wp1_design <- function(pd, K_min, codes) {
  py <- pd %>% group_by(subclass, anno) %>% filter(n() >= K_min) %>% ungroup()
  keys <- py %>% distinct(subclass, anno) %>% arrange(subclass, anno) %>%
    mutate(row = row_number())
  py <- py %>% left_join(keys, by = c("subclass", "anno")) %>% mutate(col = match(cod, codes))
  Dm <- matrix(0, nrow(keys), length(codes)); Am <- Dm
  Dm[cbind(py$row, py$col)] <- py$d
  Am[cbind(py$row, py$col)] <- 1
  prs <- sort(unique(keys$subclass))
  Pm <- matrix(0, length(prs), nrow(keys))
  Pm[cbind(match(keys$subclass, prs), keys$row)] <- 1
  list(Dm = Dm, Am = Am, Pm = Pm / rowSums(Pm), keys = keys, pairs = prs)
}

# Media pesata per riga di X (unita' x indicatori) sugli elementi presenti (A = 1).
# G: indicatori x estrazioni (pesi non normalizzati, es. Gamma(alpha)): rinormalizzare
# su ogni sottoinsieme equivale a una Dirichlet(alpha) sul sottoinsieme.
# V (opzionale): ambiti x estrazioni, per i pesi gerarchici; dom = ambito di ogni colonna.
wp1_comp_draws <- function(X, A, G, V = NULL, dom = NULL) {
  if (is.null(V)) return((X %*% G) / (A %*% G))
  num <- 0; den <- 0
  for (k in seq_len(nrow(V))) {
    cols <- which(dom == k)
    nd <- X[, cols, drop = FALSE] %*% G[cols, , drop = FALSE]
    dd <- A[, cols, drop = FALSE] %*% G[cols, , drop = FALSE]
    present <- dd > 0
    Dd <- nd / dd
    Dd[!present] <- 0
    vk <- matrix(V[k, ], nrow(Dd), ncol(Dd), byrow = TRUE)
    num <- num + vk * Dd
    den <- den + vk * present
  }
  num / den
}

wp1_delta_draws <- function(des, G, V = NULL, dom = NULL) {
  Dpt <- wp1_comp_draws(des$Dm, des$Am, G, V, dom)
  Dp <- des$Pm %*% Dpt
  P  <- nrow(Dp)
  m  <- colMeans(Dp)
  s  <- sqrt(colSums((Dp - matrix(m, P, ncol(Dp), byrow = TRUE))^2) / (P - 1))
  tibble(draw = seq_along(m), delta = m, p_t = 2 * pt(-abs(m / (s / sqrt(P))), P - 1))
}
