# =============================================================================
# analysis_rev1 — Funzioni di WP4: pertinenza della ricerca degli AHC
# =============================================================================
# Articoli OpenAlex degli AHC (estratto in data/raw); aree cliniche degli
# indicatori PNE (data/pertinence_areas.csv). Regola di pertinenza: un articolo e'
# pertinente a un'area se tra i suoi major topic c'e' un descrittore MeSH
# dell'area (per codice), oppure se il titolo contiene un termine dell'area con i
# confini di parola (data/pertinence_terms.csv). Moderatore: log dell'indice di
# attivita' (Frame 1977; Schubert e Braun 1986) con shrinkage empirical Bayes
# Poisson-gamma per area (Clayton e Kaldor 1987; momenti di Marshall 1991),
# centrato entro l'AHC.
# Richiede R/00_setup.R e R/lib_wp1.R.
# =============================================================================

suppressPackageStartupMessages({ library(data.table); library(stringi) })

OUT4 <- file.path(OUT, "wp4")
dir.create(OUT4, showWarnings = FALSE)
# File originali: un file bibliometrix per AHC (cartella OpenAlex del 25/11/2024)
OA_DIR     <- "data/openalex_raw"   # 49 per-AHC bibliometrix files (204 MB), NOT in the repository: data/raw/openalex_articles.rds is their extract
F_OA       <- file.path(RAW, "openalex_articles.rds")
F_MESH_MAP <- file.path(RAW, "MeSH_Terms_Indicatori_PNE_new.xlsx")   # mappatura di V4
F_V4_SCORES <- file.path(RAW, "v4_domain_scores_v3.csv")             # score di V4 (test P2)
F_AREAS    <- "data/pertinence_areas.csv"
F_TERMS    <- "data/pertinence_terms.csv"
OA_YEARS   <- 2005:2024
WIN_BASE   <- 2010:2014   # periodo di partenza del moderatore principale, prima degli esiti

# Lista dei termini e aree congelate il 29/09/2026, prima delle prime stime con gli
# esiti (R/63_wp4_models.R). Se cambiano, si aggiornano questi MD5 e si rieseguono
# 61, 62 e 63.
TERMS_MD5 <- "37d0015c15cf02ea9d7595b0005e01d8"
AREAS_MD5 <- "1dc0ac35109149ac9964e81c86c8c412"

# -----------------------------------------------------------------------------
# 1. Estratto degli articoli
# -----------------------------------------------------------------------------
# Colonne tenute (nome nell'estratto = nome bibliometrix); DE e ID servono solo per
# riprodurre lo score di V4 (test P2)
OA_COLS <- c(id = "id_oa", anno = "PY", TI = "TI", SO = "SO", pmid = "ids.pmid", DT = "DT",
             MESH = "MESH", mesh_ui = "mesh.descriptor_ui", mesh_major = "mesh.is_major_topic",
             DE = "DE", ID = "ID", topic = "primary_topic.display_name",
             subfield = "primary_topic.subfield.display_name", field = "primary_topic.field.display_name",
             fwci = "fwci", pct = "citation_normalized_percentile.value")

wp4_read_oa <- function(dir = OA_DIR, years = OA_YEARS) {
  files <- list.files(dir, pattern = "\\.RData$", full.names = TRUE)
  x <- rbindlist(lapply(files, function(f) {
    env <- new.env(parent = emptyenv())
    load(f, envir = env)
    m <- get(ls(env)[1], envir = env)
    d <- as.data.table(lapply(OA_COLS, function(k) if (k %in% names(m)) as.character(m[[k]]) else NA_character_))
    setnames(d, names(OA_COLS))
    d[, AHC := tools::file_path_sans_ext(basename(f))]
    d
  }))
  x[, anno := as.integer(anno)]
  x <- unique(x[anno %in% years], by = c("AHC", "id"))
  x[, `:=`(fwci = suppressWarnings(as.numeric(fwci)), pct = suppressWarnings(as.numeric(pct)))]
  setcolorder(x, "AHC")
  x[]
}

# Titolo per la regola: maiuscolo, trattini unificati, spazi singoli
wp4_norm <- function(x) {
  x <- toupper(fifelse(is.na(x), "", x))
  x <- stri_replace_all_regex(x, "\\p{Pd}", "-")
  stri_trim_both(stri_replace_all_regex(x, "\\s+", " "))
}

# -----------------------------------------------------------------------------
# 2. Descrittori MeSH di ogni articolo
# -----------------------------------------------------------------------------
# In OpenAlex nomi, codici e flag major topic sono stringhe separate da ";",
# allineate per posizione (una voce per coppia descrittore-qualificatore). Una riga
# per articolo e descrittore: major = TRUE se il descrittore e' major topic in
# almeno una delle sue voci.
wp4_mesh_long <- function(arts) {
  sp <- function(v) strsplit(fifelse(is.na(v), "", v), ";", fixed = TRUE)
  ui <- sp(arts$mesh_ui); mj <- sp(arts$mesh_major); nm <- sp(arts$MESH)
  k  <- pmin(lengths(ui), lengths(mj), lengths(nm))
  pick <- function(l) unlist(Map(function(v, n) v[seq_len(n)], l, k), use.names = FALSE)
  x <- data.table(row = rep(seq_along(k), k), ui = trimws(pick(ui)),
                  major = toupper(trimws(pick(mj))) == "TRUE", name = toupper(trimws(pick(nm))))
  x <- x[nchar(ui) > 0, .(major = any(major), name = name[1]), by = .(row, ui)]
  attr(x, "disallineati") <- sum(lengths(ui) != lengths(mj) | lengths(ui) != lengths(nm))
  x
}

# -----------------------------------------------------------------------------
# 3. Articoli pertinenti per area
# -----------------------------------------------------------------------------
# Termini del titolo: espressioni regolari (ICU) sul titolo normalizzato, con i
# confini di parola attorno a ogni termine
wp4_title_rx <- function(terms) paste0("\\b(?:", paste(terms, collapse = "|"), ")\\b")

# terms: righe incluse di data/pertinence_terms.csv (area, canale "mesh" con il
# codice ui, canale "titolo" con il termine). Restituisce le coppie articolo-area
# con almeno un canale positivo; row = riga di arts.
wp4_hits <- function(arts, terms, ml = wp4_mesh_long(arts), ti = wp4_norm(arts$TI)) {
  tm <- as.data.table(terms)[incluso == TRUE]
  mm <- ml[major == TRUE]
  rbindlist(lapply(sort(unique(tm$area)), function(g) {
    uis <- tm[area == g & canale == "mesh", ui]
    tt  <- tm[area == g & canale == "titolo", termine]
    r_m <- if (length(uis)) unique(mm[ui %in% uis, row]) else integer(0)
    r_t <- if (length(tt)) which(stri_detect_regex(ti, wp4_title_rx(tt))) else integer(0)
    r <- sort(union(r_m, r_t))
    data.table(row = r, area = rep(g, length(r)), mesh = r %in% r_m, titolo = r %in% r_t)
  }))
}

# -----------------------------------------------------------------------------
# 4. Indice di attivita' con shrinkage EB
# -----------------------------------------------------------------------------
# Conteggi per AHC x area in una finestra di anni: n articoli pertinenti, N articoli
# dell'AHC. Tutte le combinazioni AHC x area, anche con n = 0.
wp4_counts <- function(arts, hits, years, areas) {
  N <- arts[anno %in% years, .(N = .N), by = AHC]
  h <- merge(hits[, .(row, area)], arts[, .(row = .I, AHC, anno)], by = "row")[anno %in% years, .(n = .N), by = .(AHC, area)]
  x <- CJ(AHC = sort(unique(arts$AHC)), area = areas)
  x <- merge(x, h, by = c("AHC", "area"), all.x = TRUE)[is.na(n), n := 0L]
  merge(x, N, by = "AHC", all.x = TRUE)[is.na(N), N := 0L][]
}

# Poisson-gamma: n ~ Poisson(E theta), theta ~ Gamma(a, b). Momenti di Marshall
# (1991) sui rapporti n / E degli AHC con articoli nella finestra; senza
# eterogeneita' oltre il Poisson lo shrinkage e' completo.
wp4_eb_prior <- function(n, E) {
  k  <- E > 0
  if (!any(k) || sum(n[k]) == 0) return(c(a = 1e8, b = 1e8))   # area senza articoli: AI = 1
  m  <- sum(n[k]) / sum(E[k])
  s2 <- sum(E[k] * (n[k] / E[k] - m)^2) / sum(E[k]) - m / mean(E[k])
  s2 <- max(s2, 1e-8)
  c(a = m^2 / s2, b = m / s2)
}

# Indice di attivita' AI = (n / N) / (n_g / N_tot): E = N n_g / N_tot sono gli
# articoli attesi con il profilo medio degli AHC. ai = media a posteriori, lai =
# log ai; S = lai centrato entro l'AHC (media semplice sulle aree), 0 se l'AHC non
# ha articoli nella finestra. S_raw: log((n + 0.5) / (E + 0.5)) centrato, senza
# shrinkage (sensibilita'). w = E / (E + b): peso dei dati dell'unita' nella media a
# posteriori (ai = w n / E + (1 - w) a / b). ref: profilo di riferimento (quota
# degli articoli per area, vettore con i nomi delle aree) al posto di quello degli
# AHC di cnt; serve al test P5.
wp4_ai <- function(cnt, ref = NULL) {
  x <- copy(cnt)
  if (is.null(ref)) x[, E := N * sum(n) / sum(N), by = area] else x[, E := N * ref[area]]
  x[, c("a", "b") := as.list(wp4_eb_prior(n, E)), by = area]
  x[, `:=`(ai = (n + a) / (E + b), lai_raw = log((n + 0.5) / (E + 0.5)), w = E / (E + b))]
  x[, lai := log(ai)]
  x[, `:=`(S = lai - mean(lai), S_raw = lai_raw - mean(lai_raw)), by = AHC]
  x[N == 0, `:=`(S = 0, S_raw = 0)]
  x[]
}

# Estrazioni dal posterior: theta ~ Gamma(n + a, E + b); log theta ricentrato
# sul valore principale lai, poi centrato entro l'AHC. Matrice righe di ai x M.
# Servono a misurare l'incertezza del moderatore (affidabilita', test P9), non a
# un'imputazione multipla: estrazioni che non condizionano sugli esiti
# attenuerebbero gamma_S verso zero (Cole, Chu e Greenland 2006). Nei modelli S e'
# la media a posteriori, cioe' una calibrazione della regressione (Carroll et al.
# 2006), e l'errore residuo della misura finisce nella componente coppia x area.
wp4_draw_S <- function(ai, M, seed) {
  set.seed(seed)
  sapply(seq_len(M), function(m) {
    lt <- log(rgamma(nrow(ai), shape = ai$n + ai$a, rate = ai$E + ai$b))
    lt <- lt - (digamma(ai$n + ai$a) - log(ai$E + ai$b)) + ai$lai
    s  <- lt - ave(lt, ai$AHC)
    s[ai$N == 0] <- 0
    s
  })
}

# Varianza a posteriori di S, analitica: Var(log theta) = trigamma(n + a), e il
# centramento entro l'AHC (G aree) da' Var(S_g) = v_g (1 - 2 / G) + somma(v) / G^2
wp4_var_S <- function(ai) {
  v <- trigamma(ai$n + ai$a)
  G <- ave(v, ai$AHC, FUN = length)
  out <- v * (1 - 2 / G) + ave(v, ai$AHC, FUN = sum) / G^2
  out[ai$N == 0] <- 0
  out
}

# -----------------------------------------------------------------------------
# 4b. Aree separate per le protesi (sensibilita')
# -----------------------------------------------------------------------------
# Come nella bozza del 24/09/2026: anca (66), ginocchio (69) e spalla (79) come aree
# distinte. Le righe di PROTESI vanno all'articolazione nominata nel termine; quelle
# generiche (protesi articolari, infezioni e fratture periprotesiche) a tutte e tre.
PROTESI_SPLIT <- c(ANCA = "HIP|ACETABULAR|FEMORAL STEM|COXARTHROSIS|\\bTHA\\b",
                   GINOCCHIO = "KNEE|\\bTKA\\b|\\bTKR\\b|UNICOMPARTMENTAL|GONARTHROSIS",
                   SPALLA = "SHOULDER|GLENOID|ROTATOR")
PROTESI_COD <- c(ANCA = 66L, GINOCCHIO = 69L, SPALLA = 79L)
wp4_split_protesi <- function(terms, areas) {
  tm <- as.data.table(terms); ar <- as.data.table(areas)
  p  <- tm[area == "PROTESI"]
  # articolazioni nominate nel testo del termine; nessuna = termine generico, a tutte
  spec <- sapply(PROTESI_SPLIT, function(r) stri_detect_regex(p$termine, r))
  spec[rowSums(spec) == 0, ] <- TRUE
  sp <- rbindlist(lapply(names(PROTESI_SPLIT), function(g) copy(p[spec[, g]])[, area := g]))
  ar2 <- rbind(ar[area != "PROTESI"],
               copy(ar[area == "PROTESI"])[, area := names(PROTESI_COD)[match(cod, PROTESI_COD)]])
  stopifnot(!anyNA(ar2$area))
  list(terms = rbind(tm[area != "PROTESI"], sp), areas = ar2)
}

# -----------------------------------------------------------------------------
# 5. Impatto relativo della ricerca pertinente ("quality")
# -----------------------------------------------------------------------------
# Impatto dell'articolo su scala robusta: metric = "pct", percentile di citazione
# normalizzato di OpenAlex (stesso campo, anno e tipo; tra 0 e 1), principale;
# "log1p_fwci", log(1 + FWCI), sensibilita'. Il rapporto FWCI / FWCI medio del
# piano originale non si puo' usare: l'FWCI ha code molto pesanti (2010-14:
# mediana 1.1, massimo 400), la varianza tra le unita' stimata con i momenti e'
# negativa e lo shrinkage porta Q a 0 ovunque (verificato il 29/09/2026).
# r = impatto dell'articolo meno l'impatto medio dell'AHC nella finestra. Per
# AHC x area: R = n rbar / (n + k), shrinkage di credibilita' (Buhlmann-Straub)
# verso la media dell'AHC; k = varianza entro / varianza tra le unita' (momenti).
# Q = R centrato entro l'AHC; R = 0 senza articoli pertinenti.
wp4_quality <- function(arts, hits, years, areas, metric = c("pct", "log1p_fwci")) {
  metric <- match.arg(metric)
  a <- arts[, .(row = .I, AHC, anno, v = if (metric == "pct") pct else log1p(fwci))][anno %in% years & is.finite(v)]
  a[, r := v - mean(v), by = AHC]
  u <- merge(hits[, .(row, area)], a[, .(row, AHC, r)], by = "row")
  s <- u[, .(n = .N, rbar = mean(r), ss = sum((r - mean(r))^2)), by = .(AHC, area)]
  sw2  <- sum(s$ss) / sum(s$n - 1)
  nt   <- sum(s$n); xbar <- sum(s$n * s$rbar) / nt
  tau2 <- max(1e-8, (sum(s$n * (s$rbar - xbar)^2) - (nrow(s) - 1) * sw2) / (nt - sum(s$n^2) / nt))
  k <- sw2 / tau2
  x <- merge(CJ(AHC = sort(unique(arts$AHC)), area = areas), s[, .(AHC, area, n, rbar)],
             by = c("AHC", "area"), all.x = TRUE)
  x[is.na(n), `:=`(n = 0L, rbar = 0)]
  x[, Q := n * rbar / (n + k)]
  x[, Q := Q - mean(Q), by = AHC]
  attr(x, "k") <- k
  x[]
}

# -----------------------------------------------------------------------------
# 6. Validazione automatica: accordo tra titolo e MeSH
# -----------------------------------------------------------------------------
# Sugli articoli con almeno un descrittore major negli anni indicati: precisione
# del titolo rispetto al MeSH (titoli positivi che hanno anche il descrittore) e
# recall (articoli con il descrittore trovati anche dal titolo). Il MeSH e'
# assegnato dagli indicizzatori NLM, quindi e' indipendente dalla regola sul titolo.
wp4_agreement <- function(arts, hits, ml, years = 2010:2019) {
  base <- intersect(which(arts$anno %in% years), unique(ml[major == TRUE, row]))
  h <- hits[row %in% base]
  tot <- h[, .(area = "totale", mesh = sum(mesh), titolo = sum(titolo), entrambi = sum(mesh & titolo))]
  bind <- rbind(h[, .(mesh = sum(mesh), titolo = sum(titolo), entrambi = sum(mesh & titolo)), by = area], tot)
  bind[, `:=`(precisione_titolo = entrambi / titolo, recall_titolo = entrambi / mesh)][]
}

# -----------------------------------------------------------------------------
# 7. Score di V4, per documentare l'errore (test P2)
# -----------------------------------------------------------------------------
# Stessa logica di V4/01_article_level_domain_score.R: pattern senza confini di
# parola sui termini MeSH (primari e secondari), sulle keyword e i concetti
# OpenAlex e sul titolo; per AHC-anno la quota di articoli di ogni canale e il
# massimo tra i canali. Anni 2015-2024.
wp4_v4_score <- function(arts, v4map) {
  esc <- function(x) gsub("([.+*?^${}()|\\[\\]\\\\])", "\\\\\\1", x)
  split_t <- function(x, sep) {
    if (is.na(x) || !nchar(trimws(x))) return(character(0))
    p <- trimws(strsplit(x, sep, perl = TRUE)[[1]]); p[nchar(p) > 0]
  }
  pat <- function(t) { t <- unique(toupper(trimws(t))); t <- t[nchar(t) > 0]
    if (!length(t)) NA_character_ else paste0("(?:", paste(esc(t), collapse = "|"), ")") }
  mp <- as.data.table(v4map)
  setnames(mp, c("Codice PNE", "Primary MeSH Term (EN)", "Secondary MeSH Terms (EN)", "Keywords / Sinonimi (EN)"),
           c("cod", "m1", "m2", "kw"))
  mp <- mp[!is.na(m1) & nchar(trimws(m1)) > 0]
  d <- arts[anno %in% 2015:2024]
  MESH <- toupper(d$MESH); TI <- toupper(d$TI)
  DEID <- toupper(paste(fifelse(is.na(d$DE), "", d$DE), fifelse(is.na(d$ID), "", d$ID), sep = ";"))
  # termini MeSH major come in V4 (nomi e flag allineati per posizione)
  sp  <- function(v) strsplit(fifelse(is.na(v), "", v), ";", fixed = TRUE)
  MAJ <- mapply(function(t, f) { k <- min(length(t), length(f))
    paste(t[seq_len(k)][trimws(f[seq_len(k)]) == "TRUE"], collapse = ";") }, sp(MESH), sp(d$mesh_major))
  MAJ[is.na(d$MESH) | is.na(d$mesh_major)] <- NA_character_
  rbindlist(lapply(seq_len(nrow(mp)), function(i) {
    pm <- pat(c(split_t(mp$m1[i], ";"), split_t(mp$m2[i], ";"))); pk <- pat(split_t(mp$kw[i], "[,;]"))
    g <- function(p, x) if (is.na(p)) rep(FALSE, length(x)) else grepl(p, x, ignore.case = TRUE, perl = TRUE)
    data.table(AHC = d$AHC, anno = d$anno, mm = g(pm, MAJ), ma = g(pm, MESH), kw = g(pk, DEID), ti = g(pk, TI))[
      , .(score = max(mean(mm), mean(ma), mean(kw), mean(ti))), by = .(AHC, anno)][, cod := as.integer(mp$cod[i])]
  }))
}
