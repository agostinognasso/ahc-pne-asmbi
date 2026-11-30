# =============================================================================
# analysis_rev1 — Funzioni del modello multilivello (D5, opzione d)
# =============================================================================
# Differenze AHC - controllo per indicatore sulla scala logit, con la varianza
# campionaria nota dei tassi PNE, in un modello multilivello con effetti casuali
# per coppia, coppia x indicatore (una parte costante e una AR(1) che si attenua
# nel tempo, D7), coppia x anno e cella. Le celle con pochi eventi attesi pesano
# meno senza soglie di volume, e la differenza AHC - controllo si stima dentro il
# modello (nessuno shrinkage preliminare dei tassi). Stima REML a blocchi per
# coppia; metafor::rma.mv serve solo per la validazione.
# Richiede R/00_setup.R e R/lib_wp1.R.
# =============================================================================

suppressPackageStartupMessages({
  library(data.table); library(metafor); library(lme4); library(parallel)
})
select <- dplyr::select

OUTM <- file.path(OUT, "mlm")
dir.create(OUTM, showWarnings = FALSE)

# Il PNE assegna alle celle con tasso 0 o 100% uno stderror sentinella (da 3910 in su)
SE_SENTINEL <- 50
WEBB        <- c(-sqrt(3 / 2), -1, -sqrt(1 / 2), sqrt(1 / 2), 1, sqrt(3 / 2))
# Struttura della componente coppia x indicatore (D7, 24/09/2026): "cs" costante,
# "car" AR(1) in tempo continuo, "cs_ar" costante + AR(1)
MLM_PERSIST <- "cs_ar"
T_CENTER    <- 2019.5   # centro del tempo per il trend e per le pendenze casuali
# Componenti di covarianza: varianze, tranne phi (correlazione AR a un anno di
# distanza) e cov_ps (covarianza tra intercetta e pendenza di coppia). pair_area:
# coppia x area clinica (WP4), stimata solo se richiesta.
MLM_COMP0 <- c(pair = 0, pair_ind = 0, pair_ind_ar = 0, phi = 0, pair_year = 0, cell = 0,
               slope = 0, cov_ps = 0, pair_area = 0)
COMP_LAB  <- c(pair = "coppia", pair_ind = "coppia x indicatore, costante",
               pair_ind_ar = "coppia x indicatore, AR(1)", pair_year = "coppia x anno", cell = "cella")

# -----------------------------------------------------------------------------
# 1. Celle ospedale-anno-indicatore sulla scala logit
# -----------------------------------------------------------------------------
# y: logit del tasso aggiustato, con la stessa correzione di continuita' di wp1_z.
# se: stderror PNE, che coincide con 1/sqrt(n p (1-p)) sulla scala logit; nelle
# celle con tasso 0 o 100% (stderror sentinella) si ricalcola con p corretto.
# zl, vz: logit standardizzato entro anno x indicatore sul riferimento (media e
# DS osservate, polarita' corretta: positivo = migliore) e sua varianza campionaria.
mlm_cells <- function(long, ref_codes) {
  x <- as.data.table(long)[, .(codice, anno, cod, domain, tipo, direction, n, tasso_adj, stderror)]
  x[, ref := codice %in% ref_codes]
  x[, p_cc := pmin(pmax(tasso_adj / 100, 0.5 / n), 1 - 0.5 / n)]
  x[, y := qlogis(p_cc)]
  x[, sentinella := !is.finite(stderror) | stderror > SE_SENTINEL | tasso_adj %in% c(0, 100)]
  x[, se := fifelse(sentinella, 1 / sqrt(n * p_cc * (1 - p_cc)), stderror)]
  x[, `:=`(mu_ref = mean(y[ref]), sd_ref = sd(y[ref])), by = .(anno, cod)]
  x[, `:=`(zl = direction * (y - mu_ref) / sd_ref, vz = (se / sd_ref)^2)]
  x[is.finite(zl) & is.finite(vz)]
}

# -----------------------------------------------------------------------------
# 2. Affidabilita' dei tassi: lambda = tau2 / (tau2 + se^2)
# -----------------------------------------------------------------------------
# tau2: varianza vera tra gli ospedali del riferimento, REML per indicatore-anno
# sulla scala logit (DerSimonian-Laird se REML non converge). Ciclo esplicito:
# dentro un data.table raggruppato con by, rma() non trova le colonne.
mlm_tau2 <- function(cells) {
  ref <- cells[ref == TRUE]
  grp <- split(seq_len(nrow(ref)), list(ref$anno, ref$cod), drop = TRUE)
  rbindlist(lapply(grp, function(r) {
    yi <- ref$y[r]; sei <- ref$se[r]
    f <- tryCatch(rma(yi = yi, sei = sei, method = "REML",
                      control = list(maxiter = 1000, stepadj = 0.5)), error = function(e) NULL)
    if (is.null(f)) f <- tryCatch(rma(yi = yi, sei = sei, method = "DL"), error = function(e) NULL)
    data.table(anno = ref$anno[r[1]], cod = ref$cod[r[1]],
               tau2 = if (is.null(f)) NA_real_ else f$tau2,
               metodo = if (is.null(f)) NA_character_ else f$method)
  }))
}

mlm_lambda <- function(cells, tau) {
  x <- merge(cells[ref == TRUE], tau, by = c("anno", "cod"))
  x[, `:=`(lambda = tau2 / (tau2 + se^2), eventi = n * tasso_adj / 100)]
  x[]
}

mlm_reliability <- function(lam) {
  lam[, .(eventi_attesi_mediana = median(eventi), tau = sqrt(mean(tau2)),
          se_mediano = median(se), lambda_mediana = median(lambda),
          quota_lambda_lt05 = mean(lambda < 0.5), quota_n_lt20 = mean(n < 20),
          quota_lambda_lt05_n20 = mean(lambda[n >= 20] < 0.5),
          anni_tau2_zero = uniqueN(anno[tau2 < 1e-6])),
      by = .(cod, domain, tipo)][order(lambda_mediana)]
}

# -----------------------------------------------------------------------------
# 3. Differenze di coppia per indicatore (celle comuni ad AHC e controllo)
# -----------------------------------------------------------------------------
# pw: coppie 1:1 (codice_ahc, codice_ctrl); pid segue l'ordine dei codici AHC,
# come subclass in matched_data_full.rds. d = zl_AHC - zl_ctrl (positivo = AHC
# migliore) con varianza campionaria v; d_lor, v_lor: la stessa differenza come
# log odds ratio, non standardizzata.
mlm_pair_cells <- function(cells, pw) {
  P <- as.data.table(pw)[order(codice_ahc), .(codice_ahc, codice_ctrl)][, pid := .I]
  keep <- c("codice", "anno", "cod", "zl", "vz", "y", "se", "n")
  A <- merge(P[, .(pid, codice = codice_ahc)],
             cells[, c(keep, "domain", "tipo", "direction"), with = FALSE], by = "codice")
  C <- merge(P[, .(pid, codice = codice_ctrl)], cells[, keep, with = FALSE], by = "codice")
  D <- merge(A[, !"codice"], C[, !"codice"], by = c("pid", "anno", "cod"), suffixes = c("_a", "_c"))
  D[, `:=`(d = zl_a - zl_c, v = vz_a + vz_c,
           d_lor = direction * (y_a - y_c), v_lor = se_a^2 + se_c^2)]
  D <- merge(P, D, by = "pid")
  setorder(D, pid, anno, cod)
  D[, `:=`(pair_cod = paste(pid, cod), pair_anno = paste(pid, anno), cell = .I)]
  D[]
}

# Celle del composito di WP1-WP2: coppie-anno con almeno K_min indicatori comuni
# (stessa soglia di wp1_delta e wp2_effect)
mlm_composite_cells <- function(D, K_min = 5) {
  D[D[, .N, by = .(pid, anno)][N >= K_min, .(pid, anno)], on = .(pid, anno)]
}

# -----------------------------------------------------------------------------
# 4. Matrice del disegno
# -----------------------------------------------------------------------------
# Indicatori a effetti fissi con vincolo di somma zero: l'intercetta b0 e' la
# media, a pesi uguali, delle differenze per indicatore (come nel composito a
# pesi uguali). time = "anno": un'intercetta per anno; "trend": intercetta a
# T_CENTER e pendenza annua. mods: colonne di D aggiunte come moderatori (WP4).
mlm_X <- function(D, ind_fe = TRUE, time = c("none", "anno", "trend"), mods = NULL) {
  time <- match.arg(time)
  X <- switch(time,
    none  = cbind(b0 = rep(1, nrow(D))),
    trend = cbind(b0 = 1, trend = D$anno - T_CENTER),
    anno  = {
      a <- factor(D$anno)
      m <- model.matrix(~ 0 + a)
      colnames(m) <- paste0("anno_", levels(a))
      m
    })
  if (ind_fe && uniqueN(D$cod) > 1) {
    f  <- factor(D$cod)
    Xi <- model.matrix(~ f, contrasts.arg = list(f = "contr.sum"))[, -1, drop = FALSE]
    colnames(Xi) <- paste0("ind_", head(levels(f), -1))
    X <- cbind(X, Xi)
  }
  if (length(mods)) X <- cbind(X, as.matrix(as.data.frame(D)[, mods, drop = FALSE]))
  rownames(X) <- NULL
  X
}

# -----------------------------------------------------------------------------
# 5. Stima REML a blocchi per coppia
# -----------------------------------------------------------------------------
# Tutti gli effetti casuali sono annidati nella coppia, quindi la covarianza
# marginale e' diagonale a blocchi per coppia. Nel blocco della coppia p, tra le
# celle (i, t) e (i', t'):
#   coppia + coppia x indicatore [i = i'] + AR [i = i'] phi^|t - t'|
#   + coppia x anno [t = t'] + (cella + varianza campionaria nota) [stessa cella];
# con le pendenze casuali si aggiunge cov_ps (t + t') + pendenza t t' (t centrato
# su T_CENTER), e "coppia" e' la varianza dell'intercetta di coppia a T_CENTER.

# Strutture di ogni blocco-coppia, che non dipendono dai parametri; Sarea (stessa
# area clinica) solo se D ha la colonna area (WP4)
mlm_blocks <- function(D) {
  has_area <- "area" %in% names(D)
  lapply(split(seq_len(nrow(D)), D$pid), function(r) {
    cod <- D$cod[r]; an <- D$anno[r]; tr <- an - T_CENTER
    list(r = r, Scod = outer(cod, cod, "=="), Syr = outer(an, an, "=="), Lag = abs(outer(an, an, "-")),
         Tsum = outer(tr, tr, "+"), Tprod = outer(tr, tr),
         Sarea = if (has_area) outer(D$area[r], D$area[r], "==") else NULL)
  })
}

# Covarianza marginale di un blocco-coppia (v: varianze campionarie note delle sue celle)
mlm_M <- function(b, comp, v) {
  M <- comp[["pair"]] + comp[["pair_ind"]] * b$Scod + comp[["pair_year"]] * b$Syr
  if (comp[["pair_ind_ar"]] > 0) M <- M + comp[["pair_ind_ar"]] * b$Scod * comp[["phi"]]^b$Lag
  if (comp[["slope"]] > 0) M <- M + comp[["cov_ps"]] * b$Tsum + comp[["slope"]] * b$Tprod
  if ("pair_area" %in% names(comp) && comp[["pair_area"]] > 0) M <- M + comp[["pair_area"]] * b$Sarea
  diag(M) <- diag(M) + comp[["cell"]] + v
  M
}

# REML (nlminb) sui parametri: DS delle componenti (>= 0), phi in (0, 1) e
# correlazione intercetta-pendenza in [-1, 1]. persist: struttura della componente
# coppia x indicatore ("cs", "car", "cs_ar"). weighted = FALSE azzera le varianze
# note: la variabilita' entro cella finisce nell'effetto casuale di cella. La
# log-verosimiglianza ha le stesse costanti di metafor, quindi e' confrontabile
# con rma.mv (test ML4). start: valori iniziali sulla scala dei parametri. mods:
# moderatori (colonne di D); area = TRUE aggiunge la componente coppia x area
# clinica (colonna area di D), annidata nella coppia (WP4).
mlm_reml <- function(D, yvar = "d", vvar = "v", weighted = TRUE, ind_fe = TRUE, time = "none",
                     persist = MLM_PERSIST, slopes = FALSE, start = NULL, mods = NULL, area = FALSE) {
  t_fit <- Sys.time()
  if (area && !"area" %in% names(D)) stop("area = TRUE richiede la colonna area")
  X <- mlm_X(D, ind_fe, time, mods); y <- D[[yvar]]
  V <- if (weighted) D[[vvar]] else rep(0, nrow(D))
  blocks <- mlm_blocks(D)
  free <- c("pair", if (area) "pair_area", if (persist != "car") "pair_ind", if (persist != "cs") c("pair_ind_ar", "phi"),
            "pair_year", "cell", if (slopes) c("slope", "corr_ps"))
  sds  <- setdiff(free, c("phi", "corr_ps"))
  to_comp <- function(p) {
    names(p) <- free
    comp <- MLM_COMP0
    comp[sds] <- p[sds]^2
    if ("phi" %in% free) comp[["phi"]] <- p[["phi"]]
    if (slopes) comp[["cov_ps"]] <- p[["corr_ps"]] * sqrt(comp[["pair"]] * comp[["slope"]])
    comp
  }
  nll <- function(p) {
    comp <- to_comp(p)
    XtMX <- 0; XtMy <- 0; ytMy <- 0; ldet <- 0
    for (b in blocks) {
      R <- tryCatch(chol(mlm_M(b, comp, V[b$r])), error = function(e) NULL)
      if (is.null(R)) return(1e10)
      Xs <- backsolve(R, X[b$r, , drop = FALSE], transpose = TRUE)
      ys <- backsolve(R, y[b$r], transpose = TRUE)
      XtMX <- XtMX + crossprod(Xs); XtMy <- XtMy + crossprod(Xs, ys); ytMy <- ytMy + sum(ys^2)
      ldet <- ldet + 2 * sum(log(diag(R)))
    }
    Rx <- chol(XtMX)
    beta <- backsolve(Rx, backsolve(Rx, XtMy, transpose = TRUE))
    0.5 * (ldet + 2 * sum(log(diag(Rx))) + ytMy - sum(XtMy * beta))
  }
  s  <- sd(y)
  st <- c(pair = 0.1 * s, pair_ind = 0.4 * s, pair_ind_ar = 0.4 * s, phi = 0.5, pair_year = 0.05 * s,
          cell = 0.3 * s, slope = 0.01 * s, corr_ps = 0, pair_area = 0.2 * s)[free]
  if (!is.null(start)) st[intersect(names(start), free)] <- start[intersect(names(start), free)]
  lo <- ifelse(free == "corr_ps", -1, ifelse(free == "phi", 1e-4, 0))
  hi <- ifelse(free == "corr_ps", 1, ifelse(free == "phi", 1 - 1e-4, Inf))
  ctl  <- list(iter.max = 1000, eval.max = 2000)
  opt  <- nlminb(st, nll, lower = lo, upper = hi, control = ctl)
  # Con piu' componenti al bordo (DS = 0) nlminb puo' fermarsi all'ottimo con
  # "singular convergence": si riparte dal punto trovato, con le DS nulle spostate
  # dal bordo, e si tiene la soluzione migliore (a parita', quella convergente)
  if (opt$convergence != 0) {
    st2 <- opt$par
    k0  <- names(st2) %in% sds & st2 < 1e-3 * s
    st2[k0] <- 0.05 * s
    opt2 <- nlminb(st2, nll, lower = lo, upper = hi, control = ctl)
    if (opt2$objective < opt$objective - 1e-8 || (opt2$convergence == 0 && opt2$objective <= opt$objective + 1e-6)) opt <- opt2
  }
  comp <- to_comp(opt$par)
  g <- mlm_gls(D, X, y, V, comp, blocks)
  const <- -0.5 * (nrow(X) - ncol(X)) * log(2 * pi) + 0.5 * as.numeric(determinant(crossprod(X))$modulus)
  list(coef = g$beta, vcov = g$bread, sigma2 = comp, logLik = const - opt$objective, npar = length(free),
       convergence = opt$convergence, messaggio = opt$message, n = nrow(D), G = uniqueN(D$pid), yvar = yvar, vvar = vvar,
       weighted = weighted, ind_fe = ind_fe, time = time, persist = persist, slopes = slopes,
       mods = mods, area = area, secondi = as.numeric(difftime(Sys.time(), t_fit, units = "secs")))
}

# GLS a componenti fissate di un modello stimato (stessi dati e stessa matrice X)
mlm_gls_fit <- function(f, D) {
  mlm_gls(D, mlm_X(D, f$ind_fe, f$time, f$mods), D[[f$yvar]],
          if (f$weighted) D[[f$vvar]] else rep(0, nrow(D)), f$sigma2)
}

# Stesso modello con metafor::rma.mv, solo per validare mlm_reml (con la componente
# AR una stima sulla principale richiede circa 8 minuti). blup = TRUE aggiunge i
# BLUP delle coppie (ranef), per il test dei BLUP calcolati dalla GLS.
mlm_rma <- function(D, yvar = "d", vvar = "v", weighted = TRUE, ind_fe = TRUE, time = "none",
                    persist = MLM_PERSIST, blup = FALSE, mods = NULL, area = FALSE) {
  t_fit <- Sys.time()
  X <- mlm_X(D, ind_fe, time, mods)
  V <- if (weighted) D[[vvar]] else rep(0, nrow(D))
  if (area) D <- copy(D)[, pair_area := paste(pid, area)]
  args <- list(yi = D[[yvar]], V = V, mods = X, intercept = FALSE, data = D, method = "REML", sparse = TRUE,
               random = c(list(~ 1 | pid), if (area) list(~ 1 | pair_area), if (persist != "car") list(~ 1 | pair_cod),
                          if (persist != "cs") list(~ anno | pair_cod), list(~ 1 | pair_anno, ~ 1 | cell)),
               control = list(iter.max = 1000, eval.max = 2000))
  if (persist != "cs") args$struct <- "CAR"
  f <- do.call(rma.mv, args)
  comp <- MLM_COMP0
  comp[c("pair", if (area) "pair_area", if (persist != "car") "pair_ind", "pair_year", "cell")] <- f$sigma2
  if (persist != "cs") comp[c("pair_ind_ar", "phi")] <- c(f$tau2, f$rho)
  vb <- f$vb
  dimnames(vb) <- list(colnames(X), colnames(X))
  re <- if (blup) ranef(f)$pid else NULL
  list(coef = setNames(as.numeric(f$b), colnames(X)), vcov = vb, sigma2 = comp, logLik = as.numeric(logLik(f)),
       blup_pair = if (blup) setNames(re$intrcpt, rownames(re)) else NULL,
       n = nrow(D), G = uniqueN(D$pid), yvar = yvar, vvar = vvar, weighted = weighted, ind_fe = ind_fe,
       time = time, persist = persist, slopes = FALSE, mods = mods, area = area,
       secondi = as.numeric(difftime(Sys.time(), t_fit, units = "secs")))
}

# Struttura CS senza varianze note con lme4 (controllo indipendente di mlm_reml)
mlm_lmer <- function(D, yvar = "d", ind_fe = TRUE) {
  X  <- mlm_X(D, ind_fe, "none")
  dd <- data.frame(y = D[[yvar]], X, pid = D$pid, pair_cod = D$pair_cod, pair_anno = D$pair_anno)
  fml <- as.formula(paste("y ~ 0 +", paste(colnames(X), collapse = " + "),
                          "+ (1 | pid) + (1 | pair_cod) + (1 | pair_anno)"))
  f  <- lmer(fml, data = dd, REML = TRUE)
  vc <- as.data.frame(VarCorr(f))
  comp <- MLM_COMP0
  comp[c("pair", "pair_ind", "pair_year", "cell")] <- c(vc$vcov[vc$grp == "pid"], vc$vcov[vc$grp == "pair_cod"],
                                                        vc$vcov[vc$grp == "pair_anno"], vc$vcov[vc$grp == "Residual"])
  list(coef = fixef(f), vcov = as.matrix(vcov(f)), sigma2 = comp,
       n = nrow(D), G = uniqueN(D$pid), yvar = yvar, weighted = FALSE, ind_fe = ind_fe, time = "none")
}

# Piu' specificazioni in parallelo: processi separati con BLAS a un thread. Ogni
# specificazione indica la funzione (mlm_reml, oppure mlm_rma per la validazione).
mlm_run_specs <- function(specs, cores = min(6L, length(specs), max(1L, detectCores() - 4L))) {
  one <- function(s) tryCatch(do.call(s$fun, s$args), error = function(e) list(errore = conditionMessage(e)))
  if (cores <= 1) return(lapply(specs, one))
  old <- Sys.getenv(c("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"), unset = NA)
  Sys.setenv(OPENBLAS_NUM_THREADS = "1", OMP_NUM_THREADS = "1")
  cl <- makeCluster(cores)
  on.exit({
    stopCluster(cl)
    for (k in names(old)) if (is.na(old[[k]])) Sys.unsetenv(k) else do.call(Sys.setenv, as.list(old[k]))
  }, add = TRUE)
  clusterEvalQ(cl, suppressPackageStartupMessages({ library(data.table); library(metafor) }))
  clusterExport(cl, c("mlm_reml", "mlm_rma", "mlm_X", "mlm_blocks", "mlm_M", "mlm_gls",
                      "MLM_COMP0", "MLM_PERSIST", "T_CENTER"), envir = environment(mlm_reml))
  parLapply(cl, specs, one)
}

# -----------------------------------------------------------------------------
# 6. Estimandi e sintesi delle stime (gradi di liberta': coppie - 1, come in wp2_effect)
# -----------------------------------------------------------------------------
# Pesi del composito di WP1-WP2 per indicatore: ogni coppia conta uguale, entro
# la coppia ogni anno conta uguale, entro la coppia-anno ogni indicatore comune
# conta uguale. Con questi pesi il modello ha lo stesso estimando del composito:
# cambia solo il modo di stimare la differenza per indicatore.
mlm_omega <- function(D) {
  x <- D[, .(cod, w = 1 / .N), by = .(pid, anno)]
  x[, w := w / uniqueN(anno), by = pid]
  x[, w := w / uniqueN(pid)]
  x[, .(omega = sum(w)), by = cod][order(cod)]
}

# Vettore del contrasto per la media delle differenze per indicatore (b0 + alpha_i).
# omega = NULL: indicatori a pesi uguali (l'intercetta b0). Con il vincolo di somma
# zero alpha_k = -somma degli altri, quindi il peso su ind_j e' omega_j - omega_k.
# base: "b0" oppure una colonna "anno_t" del profilo per anno.
mlm_L <- function(fit, D, omega = NULL, base = "b0") {
  nm <- names(fit$coef)
  L  <- setNames(rep(0, length(nm)), nm)
  L[base] <- 1
  ind <- grep("^ind_", nm, value = TRUE)
  if (length(ind) && !is.null(omega)) {
    levs <- levels(factor(D$cod)); k <- length(levs)
    om <- omega$omega[match(as.numeric(levs), omega$cod)]
    L[paste0("ind_", levs[-k])] <- om[-k] - om[k]
  }
  L
}

mlm_contrast <- function(fit, L) {
  if (is.null(names(L)) || length(L) != length(fit$coef)) stop("contrasto non allineato ai coefficienti")
  L   <- L[names(fit$coef)]
  est <- sum(L * fit$coef)
  se  <- sqrt(drop(t(L) %*% fit$vcov %*% L))
  df  <- fit$G - 1
  tibble(stima = est, se = se, ci_lo = est - qt(.975, df) * se, ci_hi = est + qt(.975, df) * se,
         p = 2 * pt(-abs(est / se), df))
}

# Le due medie per indicatore di un modello con effetti fissi per indicatore
mlm_estimands <- function(fit, D) {
  if (!length(grep("^ind_", names(fit$coef))))
    return(mlm_contrast(fit, mlm_L(fit, D)) %>%
             mutate(estimando = "media pooled", .before = 1) %>% mutate(coppie = fit$G, celle = fit$n))
  bind_rows(
    mlm_contrast(fit, mlm_L(fit, D, mlm_omega(D))) %>% mutate(estimando = "pesi del composito", .before = 1),
    mlm_contrast(fit, mlm_L(fit, D)) %>% mutate(estimando = "indicatori a pesi uguali", .before = 1)) %>%
    mutate(coppie = fit$G, celle = fit$n)
}

# Test congiunto di omogeneita' tra anni (profilo per anno): H0 tutti gli anni uguali
mlm_wald_years <- function(fit) {
  a  <- grep("^anno_", names(fit$coef))
  b  <- fit$coef[a]; V <- fit$vcov[a, a]
  L  <- cbind(-1, diag(length(a) - 1))
  Lb <- L %*% b
  W  <- drop(t(Lb) %*% solve(L %*% V %*% t(L)) %*% Lb)
  q  <- nrow(L)
  tibble(wald = W, gdl = q, p_chi2 = pchisq(W, q, lower.tail = FALSE),
         F = W / q, p_F = pf(W / q, q, fit$G - 1, lower.tail = FALSE))
}

# Differenza per indicatore: b0 + alpha_i (alpha dell'ultimo livello = -somma degli altri)
mlm_indicator_effects <- function(fit, D) {
  levs <- levels(factor(D$cod)); k <- length(levs)
  om <- mlm_omega(D)
  bind_rows(lapply(seq_len(k), function(i) {
    L <- mlm_L(fit, D)
    if (i < k) L[paste0("ind_", levs[i])] <- 1 else L[paste0("ind_", levs[-k])] <- -1
    mlm_contrast(fit, L) %>% mutate(cod = as.numeric(levs[i]), .before = 1)
  })) %>%
    left_join(D[, .(coppie = uniqueN(pid), celle = .N), by = cod], by = "cod") %>%
    left_join(om, by = "cod") %>%
    mutate(p_bh = p.adjust(p, "BH"))
}

# Scomposizione della varianza delle differenze (per un modello senza pendenze
# casuali); per la componente AR anche l'emivita, ln 0.5 / ln phi anni. La
# componente coppia x area compare solo se il modello la stima (WP4).
mlm_variance <- function(fit, V) {
  cp  <- fit$sigma2
  lab <- COMP_LAB
  nat <- c("persistente", "persistente", "si attenua", "transitoria", "transitoria")
  if (isTRUE(fit$area)) { lab <- c(lab[1], pair_area = "coppia x area", lab[-1]); nat <- c(nat[1], "persistente", nat[-1]) }
  tibble(componente = c(unname(lab), "campionaria (media delle varianze note)"),
         natura = c(nat, "campionaria"),
         varianza = c(unname(cp[names(lab)]), mean(V)),
         emivita_anni = ifelse(c(names(lab), "") == "pair_ind_ar" & cp[["pair_ind_ar"]] > 0,
                               log(0.5) / log(cp[["phi"]]), NA_real_)) %>%
    mutate(ds = sqrt(varianza), quota = varianza / sum(varianza), .after = varianza)
}

# -----------------------------------------------------------------------------
# 7. GLS con componenti di varianza fissate (dalla stima REML)
# -----------------------------------------------------------------------------
# Con la covarianza diagonale a blocchi per coppia (mlm_M): beta = t(C) y con
# C = M^-1 X (X' M^-1 X)^-1. Serve per la stima, i SE robusti, il wild bootstrap,
# l'influenza e i BLUP.
mlm_gls <- function(D, X, y, V, comp, blocks = mlm_blocks(D)) {
  MinvX <- matrix(0, nrow(X), ncol(X))
  for (b in blocks) MinvX[b$r, ] <- chol2inv(chol(mlm_M(b, comp, V[b$r]))) %*% X[b$r, , drop = FALSE]
  bread <- solve(crossprod(X, MinvX))
  dimnames(bread) <- list(colnames(X), colnames(X))
  C     <- MinvX %*% bread
  beta  <- setNames(drop(crossprod(C, y)), colnames(X))
  list(idx = lapply(blocks, `[[`, "r"), MinvX = MinvX, bread = bread, C = C, beta = beta, coef = beta,
       X = X, y = y, resid = y - drop(X %*% beta), pid = D$pid)
}

# SE robusto per coppia (CR1) di L'beta: contributo di ogni coppia a L'(beta - beta vero)
mlm_se_cr1 <- function(g, L, resid = g$resid) {
  G  <- length(g$idx)
  cL <- drop(g$C %*% L)
  sqrt(G / (G - 1) * sum(rowsum(cL * resid, g$pid)^2))
}

# Wild cluster bootstrap ristretto (Cameron, Gelbach e Miller 2008; algoritmo di
# V4 06_wildboot_v4.R in forma matriciale): H0 L'beta = 0 imposto con la GLS
# vincolata, pesi di Webb per coppia, statistica t con SE CR1; componenti di
# varianza fissate.
mlm_wild <- function(g, L, B = 9999, seed = 2026, chunk = 1000) {
  set.seed(seed)
  G  <- length(g$idx); X <- g$X; y <- g$y
  L  <- L[colnames(X)]
  bl <- drop(g$bread %*% L)
  beta_r <- g$beta - bl * sum(L * g$beta) / sum(L * bl)
  yhat_r <- drop(X %*% beta_r); u_r <- y - yhat_r
  cL <- drop(g$C %*% L)
  se_obs <- mlm_se_cr1(g, L); t_obs <- sum(L * g$beta) / se_obs
  gi <- match(g$pid, sort(unique(g$pid)))
  t_star <- numeric(0)
  for (s in seq(1, B, by = chunk)) {
    b  <- min(chunk, B - s + 1)
    W  <- matrix(sample(WEBB, G * b, replace = TRUE), G, b)
    Ys <- yhat_r + W[gi, , drop = FALSE] * u_r
    Es <- Ys - X %*% crossprod(g$C, Ys)
    S  <- rowsum(cL * Es, g$pid)
    t_star <- c(t_star, drop(crossprod(cL, Ys)) / sqrt(G / (G - 1) * colSums(S^2)))
  }
  list(t = t_obs, se_cr1 = se_obs, p = (1 + sum(abs(t_star) >= abs(t_obs))) / (1 + B), B = B)
}

# Stima senza una coppia alla volta (componenti fissate). stat: statistica della
# GLS; di default la stima con i pesi del composito, ricalcolati senza la coppia.
mlm_loo <- function(D, yvar, V, comp, time = "none",
                    stat = function(g, Dk) sum(mlm_L(g, Dk, mlm_omega(Dk)) * g$beta), mods = NULL) {
  sapply(sort(unique(D$pid)), function(p) {
    k <- D$pid != p; Dk <- D[k]
    stat(mlm_gls(Dk, mlm_X(Dk, TRUE, time, mods), Dk[[yvar]], V[k], comp), Dk)
  })
}

# BLUP degli effetti di coppia (intercetta a T_CENTER e pendenza) dalla GLS a
# componenti fissate: b_p = S Z_p' M_p^-1 (y_p - X_p beta), con S la covarianza di
# intercetta e pendenza. ranef() di metafor da' errore con le pendenze casuali.
mlm_blup_pair <- function(D, fit) {
  X  <- mlm_X(D, fit$ind_fe, fit$time, fit$mods); y <- D[[fit$yvar]]
  V  <- if (fit$weighted) D[[fit$vvar]] else rep(0, nrow(D))
  cp <- fit$sigma2; res <- y - drop(X %*% fit$coef)
  S  <- matrix(c(cp[["pair"]], cp[["cov_ps"]], cp[["cov_ps"]], cp[["slope"]]), 2)
  blocks <- mlm_blocks(D)
  b <- t(sapply(blocks, function(bl) {
    Z <- cbind(1, D$anno[bl$r] - T_CENTER)
    drop(S %*% crossprod(Z, solve(mlm_M(bl, cp, V[bl$r]), res[bl$r])))
  }))
  data.table(pid = as.integer(names(blocks)), intercetta = b[, 1], pendenza = b[, 2])
}

# Calibrazione: dati simulati dal modello stimato sotto H0 (tutti i coefficienti
# nulli); tasso di rifiuto al 5% del t basato sul modello, del t con SE CR1 e del
# wild bootstrap per il contrasto L. Verifica la meccanica dell'inferenza, non la
# specificazione del modello.
mlm_calibrate <- function(D, g, L, V, comp, nsim = 400, B = 399, seed = 2027) {
  set.seed(seed)
  G  <- length(g$idx); qc <- qt(.975, G - 1)
  L  <- L[colnames(g$X)]
  se_mod <- sqrt(drop(t(L) %*% g$bread %*% L))
  U  <- lapply(mlm_blocks(D), function(b) chol(mlm_M(b, comp, V[b$r])))
  out <- t(sapply(seq_len(nsim), function(s) {
    ys <- numeric(nrow(D))
    for (k in seq_along(g$idx)) ys[g$idx[[k]]] <- crossprod(U[[k]], rnorm(length(g$idx[[k]])))
    gs <- g; gs$y <- ys
    gs$beta  <- setNames(drop(crossprod(g$C, ys)), colnames(g$X))
    gs$resid <- ys - drop(g$X %*% gs$beta)
    est <- sum(L * gs$beta)
    c(modello = abs(est / se_mod) > qc,
      cr1     = abs(est / mlm_se_cr1(gs, L)) > qc,
      wild    = mlm_wild(gs, L, B = B, seed = seed + s)$p < 0.05)
  }))
  colMeans(out)
}
