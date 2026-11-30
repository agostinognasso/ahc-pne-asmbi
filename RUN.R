# =============================================================================
# analysis_rev1 — RUN principale
# =============================================================================
# WP0: disegno di partenza (pertinenza, matching genetico, composito con pesi
# Dirichlet) e test automatici.
# WP1: composito sul set comune di indicatori (coppie V5, outputs/wp1).
# WP2: nuovo matching e composito di WP1 sulle nuove coppie (outputs/wp2).
# D5 (d): modello multilivello sulle differenze di coppia per indicatore, con la
# varianza campionaria nota dei tassi PNE (outputs/mlm); dal 23/09/2026 (D6) e' la
# stima principale del paper.
# WP3: dinamica nel tempo con lo stesso modello (outputs/wp3).
# WP4: pertinenza della ricerca degli AHC come moderatore dello stesso modello
# (outputs/wp4); lista dei termini congelata il 29/09/2026.
# Manoscritto (dal 30/09/2026): gli step 70-72 scrivono numeri, tabelle e figure in
# manuscript/auto, il 78 controlla il sorgente del manoscritto.
# Working directory: la cartella analysis_rev1.
# =============================================================================

if (!file.exists("RUN.R") || !dir.exists("R")) {
  stop("Working directory errata: aprire analysis_rev1.Rproj o setwd() sulla cartella analysis_rev1.")
}

steps <- c(
  # WP0: disegno di partenza
  "R/00_setup.R", "R/01_pertinence.R", "R/02_matching.R",
  "R/03_composite.R", "R/04_checks.R",
  # WP1: composito (indicatori, correlazioni, confronto appaiato, pesi, bootstrap)
  "R/10_wp1_indicators.R", "R/11_wp1_zscores.R", "R/12_wp1_correlation.R",
  "R/13_wp1_paired.R", "R/14_wp1_weights.R", "R/15_wp1_bootstrap.R",
  "R/19_wp1_checks.R", "R/20_wp1_summary.R",
  # WP2: matching (covariate, disegni, stime), composito WP1 sulle nuove coppie
  "R/30_wp2_covariates.R", "R/31_wp2_matching.R", "R/32_wp2_effects.R",
  "R/35_wp2_composite.R", "R/39_wp2_checks.R", "R/40_wp2_summary.R",
  # D5 (d): modello multilivello (celle e affidabilita', stime, test, riepilogo)
  "R/41_mlm_data.R", "R/42_mlm_models.R", "R/48_mlm_checks.R", "R/49_mlm_summary.R",
  # WP3: dinamica nel tempo (strutture, traiettorie, COVID, sensibilita', test multipli)
  "R/50_wp3_models.R", "R/58_wp3_checks.R", "R/59_wp3_summary.R",
  # WP4: pertinenza (estratto OpenAlex, file di revisione della lista, misura e
  # moderatore, modelli, test, riepilogo)
  "R/60_wp4_extract.R", "R/61_wp4_terms.R", "R/62_wp4_pertinence.R", "R/63_wp4_models.R",
  "R/68_wp4_checks.R", "R/69_wp4_summary.R",
  # Manoscritto rivisto (manuscript/auto): numeri, tabelle e figure
  # generati dagli output (il test sul sorgente, R/78, non e. incluso nel repository pubblico)
  "R/70_paper_numbers.R", "R/71_paper_tables.R", "R/72_paper_figures.R"
)

dir.create("outputs", showWarnings = FALSE)
log_con <- file("outputs/run_log.txt", open = "wt")
sink(log_con, split = TRUE)
t0 <- Sys.time()
tryCatch({
  for (s in steps) {
    cat("\n=====================================\n", s,
        "\n=====================================\n", sep = "")
    source(s, encoding = "UTF-8")
  }
  cat("\nFINE — Tempo totale:",
      round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
}, finally = {
  sink()
  close(log_con)
})

writeLines(capture.output(sessionInfo()), "outputs/session_info.txt")
