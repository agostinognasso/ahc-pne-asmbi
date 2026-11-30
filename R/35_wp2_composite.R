# =============================================================================
# analysis_rev1 — WP2 Step 35: composito di WP1 sulle coppie di WP2
# =============================================================================
# Riesegue gli script 13-20 di WP1 (confronto appaiato e sensibilita', pesi,
# bootstrap, test, riepilogo) sulle coppie del matching principale di WP2 (D01).
# I risultati con le coppie V5 restano in outputs/wp1.
# Output: outputs/wp2/composite/ (stessi file degli script 13-20 di WP1)
# =============================================================================

PAIRS_FILE  <- file.path(OUT2, "matched_data_full.rds")
PAIRS_ID    <- "wp2"
PAIRS_LABEL <- sprintf(paste("matching principale di WP2 (optimal 1:1, regione esatta,",
                             "caliper 0.5 DS, covariate M2; %d coppie)"), nrow(pw_main))
OUT1 <- file.path(OUT2, "composite")
dir.create(OUT1, showWarnings = FALSE)

for (s in c("R/13_wp1_paired.R", "R/14_wp1_weights.R", "R/15_wp1_bootstrap.R",
            "R/19_wp1_checks.R", "R/20_wp1_summary.R")) {
  cat("\n---", s, "sulle coppie WP2 ---\n")
  source(s, encoding = "UTF-8")
}
