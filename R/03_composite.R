# =============================================================================
# analysis_rev1 — Step 3: Composito PNE + simulazione Dirichlet
# Aggiunte in fondo (sez. 11): confronto con anni allineati,
# statistiche per gruppo, momenti analitici della media Dirichlet.
# =============================================================================
# Obiettivo: costruire un indicatore sintetico di qualita' per gli esiti PNE
# aggregando i 49 indicatori con pesi random (Dirichlet), R=1000 simulazioni
# per ottenere distribuzione del composite. Include:
#   - z-score per indicatore (entro anno, solo ospedali applicabili)
#   - polarita' (+1/-1 in base al segno "desiderabile")
#   - applicability matrix (NA = non esegue la procedura)
#   - Dirichlet(alpha=1) pesi random R=1000 volte
#   - sensitivita': confronto composite medio vs equal-weights
#
# Output:
#   - outputs/composite_scores.csv       : composite medio + percentili
#   - outputs/composite_simulations.csv  : tutte le R simulazioni (AHC/Ctrl x anno)
#   - outputs/composite_sensitivity.csv  : correlazione tra scheme di pesi
#   - outputs/composite_distribution.pdf : plot distribuzione
# =============================================================================

suppressPackageStartupMessages({
  library(dplyr); library(tidyr); library(ggplot2); library(gtools); library(readxl)
})
set.seed(42)

# Percorsi (RAW, OUT, F_*) definiti in R/00_setup.R
N_SIM <- 1000

# -----------------------------------------------------------------------------
# 1. Polarita' indicatori (direction = +1 bene, -1 esito negativo)
# -----------------------------------------------------------------------------
polarity <- tribble(
  ~cod, ~direction, ~ambito,
  620, -1, "Cardiovascolare", 15, -1, "Cardiovascolare", 201,-1,"Cardiovascolare",
  515, -1, "Cardiovascolare", 513,-1,"Cardiovascolare",  514,+1,"Cardiovascolare",
  630, -1, "Cardiovascolare", 409,-1,"Cardiovascolare",  95, -1,"Cardiovascolare",
  55,  -1, "Cardiovascolare", 410,-1,"Cardiovascolare",  34, -1,"Cardiovascolare",
  18,  -1, "Cerebrovascolare",19, -1,"Cerebrovascolare", 621,+1,"Cardiovascolare",
  229, -1, "Digerente",       29, -1,"Digerente",        28, -1,"Digerente",
  202, +1, "Digerente",       302,+1,"Digerente",
  65,  -1, "Muscoloscheletrico",38,-1,"Muscoloscheletrico",640,+1,"Muscoloscheletrico",
  68,  +1, "Muscoloscheletrico",66,-1,"Muscoloscheletrico",69,-1,"Muscoloscheletrico",
  79,  -1, "Muscoloscheletrico",
  63, -1, "Oncologia",       82, -1,"Oncologia",        83, -1,"Oncologia",
  84, -1, "Oncologia",       205,-1,"Oncologia",        306,-1,"Oncologia",
  310,-1, "Oncologia",       556,+1,"Oncologia",        605,-1,"Oncologia",
  606,+1, "Oncologia",       612,-1,"Oncologia",        652,-1,"Oncologia",
  661,+1, "Oncologia",       727,-1,"Oncologia",        601,-1,"Oncologia",
  324,-1, "Pediatria",       325,-1,"Pediatria",
  37, -1, "Perinatale",      204,-1,"Perinatale",       318,-1,"Perinatale",
  21, -1, "Respiratorio",    22, -1,"Respiratorio",     602,-1,"Urogenitale"
)
cat("Indicatori con polarita':", nrow(polarity), "\n")

# -----------------------------------------------------------------------------
# 2. Carica PNE wide + gruppo matched
# -----------------------------------------------------------------------------
wide <- read.csv(F_PNE_WIDE,
                 stringsAsFactors = FALSE) %>%
  filter(codice > 100)

matched_data <- readRDS(file.path(OUT, "matched_data_full.rds"))
matched_codes <- matched_data$codice
wide <- wide %>% filter(codice %in% matched_codes)

cat("Osservazioni PNE wide (AHC+Ctrl matched):", nrow(wide), "\n")

# -----------------------------------------------------------------------------
# 3. Long format: una riga per (struttura, anno, indicatore)
# -----------------------------------------------------------------------------
tasso_cols <- paste0("tasso_adj_", polarity$cod)
n_cols     <- paste0("n_",         polarity$cod)
avail_tasso <- tasso_cols %in% names(wide)
avail_n     <- n_cols     %in% names(wide)
cat("Tasso_adj colonne presenti:", sum(avail_tasso), "/", length(tasso_cols), "\n")

polarity_use <- polarity[avail_tasso & avail_n, ]
cat("Indicatori usabili:", nrow(polarity_use), "\n")

long <- wide %>%
  select(codice, namehosp, anno,
         all_of(paste0("tasso_adj_", polarity_use$cod)),
         all_of(paste0("n_",         polarity_use$cod))) %>%
  pivot_longer(-c(codice, namehosp, anno),
               names_to = c(".value", "cod"),
               names_pattern = "(tasso_adj|n)_(.+)") %>%
  mutate(cod = as.integer(cod)) %>%
  left_join(polarity_use, by = "cod") %>%
  filter(!is.na(direction))

cat("Righe long:", nrow(long), "\n")

# -----------------------------------------------------------------------------
# 4. Applicability + Z-score standardization per (anno, indicatore)
# -----------------------------------------------------------------------------
# applicable = struttura ha dati validi per quell'indicatore in quell'anno
long <- long %>% mutate(applicable = !is.na(tasso_adj) & !is.na(n) & n > 0)

# Z-score SOLO entro ospedali applicabili per (anno, indicatore)
long <- long %>%
  group_by(anno, cod) %>%
  mutate(
    mu    = mean(tasso_adj[applicable], na.rm = TRUE),
    sigma = sd(tasso_adj[applicable],   na.rm = TRUE),
    z     = ifelse(applicable & !is.na(sigma) & sigma > 0,
                   (tasso_adj - mu) / sigma, NA_real_),
    z_polar = direction * z    # alto = esito migliore
  ) %>%
  ungroup()

# Applicability matrix
appl_matrix <- long %>%
  group_by(cod) %>%
  summarise(
    n_struct_applicabili = sum(applicable),
    n_obs_totali          = n(),
    pct_applicable        = round(mean(applicable)*100, 1),
    .groups = "drop"
  )
write.csv(appl_matrix, file.path(OUT, "applicability_matrix.csv"), row.names = FALSE)

# Filter: tieni solo struttura-anno con >= 5 indicatori applicabili
struct_year_count <- long %>%
  filter(applicable) %>%
  count(codice, anno, name = "n_indicatori_disponibili")

valid_struct_year <- struct_year_count %>% filter(n_indicatori_disponibili >= 5)
cat("\nStruttura-anno con >=5 indicatori applicabili:", nrow(valid_struct_year), "\n")

long_valid <- long %>%
  inner_join(valid_struct_year, by = c("codice", "anno")) %>%
  filter(applicable)

# -----------------------------------------------------------------------------
# 5. Simulazione Dirichlet — R=1000 estrazioni di pesi random
# -----------------------------------------------------------------------------
cat("\n=== SIMULAZIONE DIRICHLET (R=", N_SIM, ") ===\n", sep="")

# Per ogni struttura-anno, peso gli indicatori applicabili con pesi Dirichlet
compute_composite_sim <- function(sim_id) {
  long_valid %>%
    group_by(codice, anno) %>%
    group_modify(~{
      K <- nrow(.x)
      w <- as.numeric(gtools::rdirichlet(1, rep(1, K)))
      tibble(composite = sum(w * .x$z_polar))
    }) %>%
    ungroup() %>%
    mutate(sim = sim_id)
}

sims <- vector("list", N_SIM)
for (s in seq_len(N_SIM)) {
  if (s %% 100 == 0) cat("  sim", s, "/", N_SIM, "\n")
  sims[[s]] <- compute_composite_sim(s)
}
sim_df <- bind_rows(sims)

# -----------------------------------------------------------------------------
# 6. Statistiche per struttura-anno + composite aggregato
# -----------------------------------------------------------------------------
composite_summary <- sim_df %>%
  group_by(codice, anno) %>%
  summarise(
    composite_mean = mean(composite),
    composite_med  = median(composite),
    composite_sd   = sd(composite),
    composite_q025 = quantile(composite, 0.025),
    composite_q975 = quantile(composite, 0.975),
    .groups = "drop"
  ) %>%
  left_join(matched_data %>% select(codice, is_ahc, macro_area, subclass),
            by = "codice")

cat("\nComposite distribution (simulazione R=", N_SIM, "):\n", sep="")
cat("Osservazioni struttura-anno:", nrow(composite_summary), "\n")
print(summary(composite_summary$composite_mean))

# -----------------------------------------------------------------------------
# 7. Sensitivity: equal-weights vs Dirichlet-mean
# -----------------------------------------------------------------------------
composite_equal <- long_valid %>%
  group_by(codice, anno) %>%
  summarise(composite_equal = mean(z_polar, na.rm = TRUE), .groups = "drop")

sens <- composite_summary %>%
  left_join(composite_equal, by = c("codice", "anno"))

cor_dir_eq <- cor(sens$composite_mean, sens$composite_equal, use = "complete.obs")
cat("\nCorrelazione(Dirichlet-mean, equal-weights):", round(cor_dir_eq, 4), "\n")

sensitivity_df <- tibble(
  scheme      = c("Dirichlet_mean_vs_equal"),
  correlation = cor_dir_eq,
  n_sim       = N_SIM,
  n_indicatori_medio = mean(struct_year_count$n_indicatori_disponibili)
)
write.csv(sensitivity_df, file.path(OUT, "composite_sensitivity.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# 8. Confronto AHC vs Ctrl (paired, Wilcoxon)
# -----------------------------------------------------------------------------
# Media per struttura (su anni)
struct_agg <- composite_summary %>%
  group_by(codice, is_ahc, subclass) %>%
  summarise(composite_struct = mean(composite_mean), .groups = "drop")

paired_df <- struct_agg %>%
  select(subclass, is_ahc, composite_struct) %>%
  pivot_wider(names_from = is_ahc, values_from = composite_struct,
              names_prefix = "group_") %>%
  filter(!is.na(group_0), !is.na(group_1))

wilc <- wilcox.test(paired_df$group_1, paired_df$group_0, paired = TRUE)
t_test <- t.test(paired_df$group_1, paired_df$group_0, paired = TRUE)

ahc_vs_ctrl <- tibble(
  n_pairs     = nrow(paired_df),
  mean_AHC    = mean(paired_df$group_1),
  mean_Ctrl   = mean(paired_df$group_0),
  diff_mean   = mean(paired_df$group_1 - paired_df$group_0),
  wilcox_p    = wilc$p.value,
  ttest_p     = t_test$p.value,
  ttest_ci_lo = t_test$conf.int[1],
  ttest_ci_hi = t_test$conf.int[2]
)
write.csv(ahc_vs_ctrl, file.path(OUT, "ahc_vs_ctrl_composite.csv"), row.names = FALSE)
cat("\n=== AHC vs Ctrl (paired, su composite medio) ===\n")
print(ahc_vs_ctrl)

# -----------------------------------------------------------------------------
# 9. Plot distribuzione composite
# -----------------------------------------------------------------------------
p1 <- composite_summary %>%
  mutate(gruppo = ifelse(is_ahc == 1, "AHC", "Control")) %>%
  ggplot(aes(x = composite_mean, fill = gruppo)) +
  geom_density(alpha = 0.55) +
  scale_fill_manual(values = c("AHC" = "#2E86DE", "Control" = "#E74C3C")) +
  labs(title = "PNE Composite Distribution (Dirichlet mean, R=1000)",
       x = "Composite score (higher = better outcomes)",
       y = "Density", fill = NULL) +
  theme_minimal()

p2 <- composite_summary %>%
  mutate(gruppo = ifelse(is_ahc == 1, "AHC", "Control")) %>%
  ggplot(aes(x = factor(anno), y = composite_mean, fill = gruppo)) +
  geom_boxplot(alpha = 0.7, outlier.size = 0.6) +
  scale_fill_manual(values = c("AHC" = "#2E86DE", "Control" = "#E74C3C")) +
  labs(title = "Composite PNE by Year (AHC vs Matched Controls)",
       x = "Year", y = "Composite score", fill = NULL) +
  theme_minimal()

pdf(file.path(OUT, "composite_distribution.pdf"), width = 10, height = 7)
print(p1); print(p2)
dev.off()

# -----------------------------------------------------------------------------
# 10. Salva output
# -----------------------------------------------------------------------------
write.csv(composite_summary, file.path(OUT, "composite_scores.csv"), row.names = FALSE)
# rev1: composite_simulations.csv (30 MB) non piu' salvato; si rigenera in pochi minuti

cat("\nOutput:\n")
cat("  composite_scores.csv        (", nrow(composite_summary), "righe)\n")
cat("  composite_sensitivity.csv\n")
cat("  ahc_vs_ctrl_composite.csv\n")
cat("  composite_distribution.pdf\n")
cat("  applicability_matrix.csv\n")
cat("\nStep 3 completato.\n")


# -----------------------------------------------------------------------------
# 11. Aggiunte rev1 (diagnostiche per la revisione; non cambiano i risultati)
# -----------------------------------------------------------------------------
# (a) Confronto appaiato con anni allineati nella coppia: e' la procedura
#     descritta nel testo del paper (Sez. 3.6), diversa da quella di V5 sopra
paired_year <- composite_summary %>%
  select(subclass, anno, is_ahc, composite_mean) %>%
  pivot_wider(names_from = is_ahc, values_from = composite_mean,
              names_prefix = "group_") %>%
  filter(!is.na(group_0), !is.na(group_1))

pair_aligned <- paired_year %>%
  group_by(subclass) %>%
  summarise(delta = mean(group_1 - group_0), n_anni = n(), .groups = "drop")

wilc_al <- wilcox.test(pair_aligned$delta)
t_al    <- t.test(pair_aligned$delta)

ahc_vs_ctrl_aligned <- tibble(
  n_pairs      = nrow(pair_aligned),
  n_pair_years = nrow(paired_year),
  diff_mean    = mean(pair_aligned$delta),
  wilcox_p     = wilc_al$p.value,
  ttest_p      = t_al$p.value,
  ttest_ci_lo  = t_al$conf.int[1],
  ttest_ci_hi  = t_al$conf.int[2]
)
write.csv(ahc_vs_ctrl_aligned, file.path(OUT, "ahc_vs_ctrl_year_aligned.csv"), row.names = FALSE)
cat("\n=== AHC vs Ctrl, anni allineati nella coppia ===\n"); print(ahc_vs_ctrl_aligned)

# (b) Composito per gruppo sulle osservazioni ospedale-anno
group_stats <- composite_summary %>%
  group_by(is_ahc) %>%
  summarise(n = n(), median = median(composite_mean), mean = mean(composite_mean),
            .groups = "drop")
write.csv(group_stats, file.path(OUT, "composite_group_stats.csv"), row.names = FALSE)
cat("\n=== Composito per gruppo (ospedale-anno) ===\n"); print(group_stats)

# (c) Momenti analitici della media con pesi Dirichlet(1,...,1):
#     E_w(C) = media semplice degli z;  Var_w(C) = sum((z - zbar)^2) / (K (K + 1))
analytic <- long_valid %>%
  group_by(codice, anno) %>%
  summarise(K             = n(),
            mean_analytic = mean(z_polar),
            sd_analytic   = sqrt(sum((z_polar - mean(z_polar))^2) / (K * (K + 1))),
            .groups = "drop") %>%
  left_join(composite_summary %>% select(codice, anno, composite_mean, composite_sd),
            by = c("codice", "anno"))
write.csv(analytic, file.path(OUT, "composite_analytic_moments.csv"), row.names = FALSE)
