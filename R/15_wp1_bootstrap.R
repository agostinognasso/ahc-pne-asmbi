# =============================================================================
# analysis_rev1 — WP1 Step 15: incertezza campionaria
# =============================================================================
# Bootstrap della differenza principale (set comune, pesi uguali, K >= 5):
#   - "campionaria": i tassi PNE sono estratti dalla loro distribuzione
#     campionaria (normale sulla scala logit con lo stderror PNE) e poi
#     ristandardizzati sul riferimento;
#   - "coppie": ricampionamento delle coppie con reinserimento;
#   - "entrambe": le due fonti insieme.
# Output: outputs/wp1/bootstrap_ci.csv
# =============================================================================

set.seed(2027)
B <- 1000

base <- long %>%
  filter(included, codice %in% c(ref_public, pairs$codice_ahc, pairs$codice_ctrl)) %>%
  mutate(ref   = codice %in% ref_public,
         p_cc  = pmin(pmax(tasso_adj / 100, 0.5 / n), 1 - 0.5 / n),
         theta = qlogis(p_cc))
base <- as.data.table(base)
base[, grp := .GRP, by = .(anno, cod)]
n_ref_grp <- as.numeric(rowsum(as.numeric(base$ref), base$grp))

# Triple (coppia, anno, indicatore) della specificazione principale
trip <- pd_main %>%
  semi_join(main_flat$pair_year %>% select(subclass, anno), by = c("subclass", "anno")) %>%
  select(subclass, anno, cod) %>%
  left_join(pairs %>% select(subclass, codice_ahc, codice_ctrl), by = "subclass")
key <- paste(base$codice, base$anno, base$cod)
ia  <- match(paste(trip$codice_ahc,  trip$anno, trip$cod), key)
ic  <- match(paste(trip$codice_ctrl, trip$anno, trip$cod), key)
stopifnot(!anyNA(ia), !anyNA(ic))
py_id   <- as.integer(factor(paste(trip$subclass, trip$anno)))
py_pair <- as.integer(factor(tapply(trip$subclass, py_id, `[`, 1)))

boot_delta <- function(perturb, resample) {
  y  <- if (perturb) 100 * plogis(base$theta + base$stderror * rnorm(nrow(base))) else base$tasso_adj
  m  <- as.numeric(rowsum(y * base$ref, base$grp)) / n_ref_grp
  v  <- as.numeric(rowsum((y - m[base$grp])^2 * base$ref, base$grp)) / (n_ref_grp - 1)
  z  <- base$direction * (y - m[base$grp]) / sqrt(v[base$grp])
  d  <- z[ia] - z[ic]
  dpt <- as.numeric(rowsum(d, py_id)) / tabulate(py_id)
  dp  <- as.numeric(rowsum(dpt, py_pair)) / tabulate(py_pair)
  if (resample) dp <- dp[sample.int(length(dp), replace = TRUE)]
  mean(dp)
}

delta_check <- boot_delta(FALSE, FALSE)
cat("Controllo: bootstrap senza perturbazione =", round(delta_check, 6),
    "| principale =", round(main_flat$summary$delta, 6), "\n")

modes <- list(campionaria = c(TRUE, FALSE), coppie = c(FALSE, TRUE), entrambe = c(TRUE, TRUE))
boot <- bind_rows(lapply(names(modes), function(md) {
  x <- replicate(B, boot_delta(modes[[md]][1], modes[[md]][2]))
  tibble(fonte = md, B = B, delta = main_flat$summary$delta, se_boot = sd(x),
         ci_lo = quantile(x, .025), ci_hi = quantile(x, .975), quota_pos = mean(x > 0))
}))
boot <- bind_rows(
  boot,
  main_flat$summary %>% transmute(fonte = "t appaiato (riferimento)", B = NA, delta,
                                  se_boot = se, ci_lo, ci_hi, quota_pos = NA)
)
cat("\n=== Intervalli bootstrap per la differenza principale ===\n")
print(boot)
write.csv(boot, file.path(OUT1, "bootstrap_ci.csv"), row.names = FALSE)
