# =============================================================================
# analysis_rev1 — D5 (d) Step 41: celle sulla scala logit, affidabilita', coppie
# =============================================================================
# Celle ospedale-anno-indicatore (41 indicatori) sulla scala logit con lo
# stderror PNE (sentinelle ricalcolate); affidabilita' dei tassi per indicatore;
# differenze di coppia per indicatore nel disegno principale di WP2 (D01) e nei
# disegni 1:1 usati per il confronto. Campione principale (deciso il 23/09/2026):
# le celle del composito di WP2, cioe' le coppie-anno con almeno 5 indicatori
# comuni; tutte le celle comuni solo come estensione.
# Output: outputs/mlm/reliability_by_indicator.csv, cells_d01.rds
# =============================================================================

source("R/lib_mlm.R")

cells <- mlm_cells(long %>% filter(included), ref_public)
cat("Celle:", nrow(cells), "| stderror sentinella ricalcolati:", sum(cells$sentinella), "\n")

# -----------------------------------------------------------------------------
# Affidabilita' dei tassi PNE (motivazione di D5)
# -----------------------------------------------------------------------------
tau <- mlm_tau2(cells)
lam <- mlm_lambda(cells, tau)
rel <- mlm_reliability(lam)
rel_glob <- tibble(
  indicatori_anno = nrow(tau), stime_reml = sum(tau$metodo == "REML"),
  indicatori_anno_tau2_zero = sum(tau$tau2 < 1e-6),
  quota_lambda_lt05 = mean(lam$lambda < 0.5),
  quota_lambda_lt05_n20 = mean(lam$lambda[lam$n >= 20] < 0.5),
  quota_n_lt20 = mean(lam$n < 20),
  spearman_lambda_log_n = cor(lam$lambda, log(lam$n), method = "spearman"),
  spearman_lambda_log_eventi = cor(lam$lambda, log(pmax(lam$eventi, 0.5)), method = "spearman"),
  indicatori_lambda_lt03 = sum(rel$lambda_mediana < 0.3),
  esiti_lambda_lt03 = sum(rel$lambda_mediana < 0.3 & rel$tipo == "esito"),
  esiti = sum(rel$tipo == "esito"),
  indicatori_lambda_gt07 = sum(rel$lambda_mediana > 0.7),
  processi_lambda_gt07 = sum(rel$lambda_mediana > 0.7 & rel$tipo == "processo"),
  celle = nrow(cells), celle_sentinella = sum(cells$sentinella),
  stderror_sentinella_max = max(cells$stderror[cells$sentinella]))
cat("\n=== Affidabilita' dei tassi PNE (riferimento pubblico) ===\n")
print(as.data.frame(rel_glob))
write.csv(rel, file.path(OUTM, "reliability_by_indicator.csv"), row.names = FALSE)
# valori globali, per il manoscritto (R/70_paper_numbers.R); aggiunto il 30/09/2026
write.csv(rel_glob, file.path(OUTM, "reliability_global.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Differenze di coppia per indicatore
# -----------------------------------------------------------------------------
design_pw <- function(k) designs[[which(sapply(designs, `[[`, "id") == k)]]$pw
MLM_DESIGNS <- c("D04", "D16", "D11", "D12", "D14")   # disegni 1:1 di WP2 per il confronto

# DA: tutte le celle comuni di D01 (estensione); DM: celle del composito (principale)
DA <- mlm_pair_cells(cells, design_pw("D01"))
DM <- mlm_composite_cells(DA)
pc_designs <- lapply(setNames(MLM_DESIGNS, MLM_DESIGNS),
                     function(k) mlm_composite_cells(mlm_pair_cells(cells, design_pw(k))))
cat("\nD01: tutte le celle comuni", nrow(DA), "in", uniqueN(DA$pid), "coppie | principale (celle del composito, K >= 5):",
    nrow(DM), "celle,", uniqueN(DM$pid), "coppie,", uniqueN(DM$pair_anno), "coppie-anno\n")
saveRDS(DA, file.path(OUTM, "cells_d01.rds"))
