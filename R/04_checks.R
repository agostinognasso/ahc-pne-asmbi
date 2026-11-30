# =============================================================================
# analysis_rev1 — Step 4: Test automatici
# =============================================================================
# Verifica le proprieta' attese del composito di partenza: orientamento rispetto
# agli esiti e identita' della media Dirichlet.
# Output: outputs/checks_report.txt
# =============================================================================

if (!exists("N_SIM")) N_SIM <- 1000

checks <- tibble(id = character(), descrizione = character(),
                 esito = logical(), dettaglio = character())
add_check <- function(id, descrizione, esito, dettaglio) {
  checks <<- bind_rows(checks, tibble(id = id, descrizione = descrizione,
                                      esito = isTRUE(esito), dettaglio = dettaglio))
}

cs_new <- read.csv(file.path(OUT, "composite_scores.csv"))

# T1 — Il composito scende con la mortalita' e sale con il processo favorevole
adverse    <- c("15", "620", "18", "21", "38")   # mortalita' 30 gg
favourable <- "640"                              # femore operato entro 48h
wide_chk <- read.csv(F_PNE_WIDE, stringsAsFactors = FALSE) %>%
  select(codice, anno, all_of(paste0("tasso_adj_", c(adverse, favourable))))
d <- cs_new %>%
  left_join(wide_chk, by = c("codice", "anno")) %>%
  group_by(anno) %>%
  mutate(across(starts_with("tasso_adj_"),
                ~ (.x - mean(.x, na.rm = TRUE)) / sd(.x, na.rm = TRUE))) %>%
  ungroup()
rho <- sapply(paste0("tasso_adj_", c(adverse, favourable)), function(v)
  cor(d$composite_mean, d[[v]], use = "complete.obs", method = "spearman"))
add_check("T1", "Composito: rho < 0 con le mortalita' (15, 620, 18, 21, 38), rho > 0 con femore entro 48h (640)",
          all(rho[1:5] < 0) && rho[6] > 0,
          paste(sprintf("%s=%+.3f", sub("tasso_adj_", "", names(rho)), rho), collapse = "; "))

# T2 — Media Dirichlet = media semplice degli z
an <- read.csv(file.path(OUT, "composite_analytic_moments.csv")) %>%
  filter(sd_analytic > 0)
z_dev  <- (an$composite_mean - an$mean_analytic) / (an$sd_analytic / sqrt(N_SIM))
rel_sd <- an$composite_sd / an$sd_analytic - 1
add_check("T2","Media Dirichlet (R = 1000) = media semplice entro l'errore Monte Carlo; sd Monte Carlo = sd analitica",
          max(abs(z_dev)) < 5 && median(abs(rel_sd)) < 0.03,
          sprintf("max |scarto|/se_MC = %.2f; mediana |sd_MC/sd_an - 1| = %.3f; cor(media Dirichlet, media semplice) = %.5f",
                  max(abs(z_dev)), median(abs(rel_sd)),
                  cor(an$composite_mean, an$mean_analytic)))

# Report
report <- c(sprintf("Test automatici analysis_rev1 — %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
            sprintf("[%s] %s  %s\n        %s", ifelse(checks$esito, "PASS", "FAIL"),
                    checks$id, checks$descrizione, checks$dettaglio),
            "", sprintf("Superati: %d / %d", sum(checks$esito), nrow(checks)))
writeLines(report, file.path(OUT, "checks_report.txt"))
cat(report, sep = "\n")
if (!all(checks$esito)) warning("Test non superati: vedere outputs/checks_report.txt")
