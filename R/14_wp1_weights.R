# =============================================================================
# analysis_rev1 — WP1 Step 14: incertezza dei pesi
# =============================================================================
# In V5 i pesi Dirichlet erano estratti separatamente per ogni ospedale-anno:
# la media ricostruiva i pesi uguali (identita' E(w_i) = 1/K) e il confronto tra
# ospedali non dipendeva da nessuna scelta comune di pesi. Qui ogni estrazione e'
# UN vettore di pesi sui 41 indicatori, comune a tutti gli ospedali, rinormalizzato
# sugli indicatori disponibili (per la Dirichlet resta Dirichlet sul sottoinsieme).
# Per ogni estrazione: differenza AHC - controllo e p-value (t appaiato), e
# stabilita' della graduatoria degli ospedali pubblici.
# Output: outputs/wp1/weight_sensitivity.csv, weight_rank_stability.csv,
#         weight_draws.pdf
# =============================================================================

set.seed(2026)
R_W    <- 2000
R_RANK <- 1000

codes_main <- meta$cod[meta$included]
dom_levels <- sort(unique(meta$domain[meta$included]))
dom_idx    <- match(meta$domain[match(codes_main, meta$cod)], dom_levels)
J <- length(codes_main); Dn <- length(dom_levels)

des <- wp1_design(pd_main, K_min = 5, codes_main)

schemes <- list(
  list(id = "flat_a0.5", label = "Dirichlet(0.5): pesi molto dispersi",        alpha = 0.5, hier = FALSE),
  list(id = "flat_a1",   label = "Dirichlet(1): uniforme sul simplesso",       alpha = 1,   hier = FALSE),
  list(id = "flat_a5",   label = "Dirichlet(5): vicino ai pesi uguali",        alpha = 5,   hier = FALSE),
  list(id = "hier_a1",   label = "Gerarchica Dirichlet(1) su ambiti e indicatori", alpha = 1, hier = TRUE)
)
draw_G <- function(s, R) matrix(rgamma(J * R, shape = s$alpha), J, R)
draw_V <- function(s, R) if (s$hier) matrix(rgamma(Dn * R, shape = s$alpha), Dn, R) else NULL

# -----------------------------------------------------------------------------
# 1. Differenza AHC - controllo sotto pesi comuni casuali
# -----------------------------------------------------------------------------
draws <- bind_rows(lapply(schemes, function(s) {
  wp1_delta_draws(des, draw_G(s, R_W), draw_V(s, R_W), dom_idx) %>%
    mutate(scheme = s$id, label = s$label)
}))

ref_delta <- c(flat = main_flat$summary$delta, hier = main_dom$summary$delta)
ws <- draws %>%
  group_by(scheme, label) %>%
  summarise(estrazioni = n(),
            delta_pesi_uguali = ifelse(first(scheme) == "hier_a1", ref_delta["hier"], ref_delta["flat"]),
            delta_mediana = median(delta),
            intervallo_pesi_lo = quantile(delta, .025),
            intervallo_pesi_hi = quantile(delta, .975),
            quota_delta_pos = mean(delta > 0),
            quota_p_lt_005  = mean(p_t < 0.05),
            quota_sig_pos   = mean(p_t < 0.05 & delta > 0),
            quota_sig_neg   = mean(p_t < 0.05 & delta < 0),
            .groups = "drop")
cat("\n=== Differenza AHC - controllo sotto pesi comuni casuali ===\n")
print(ws %>% select(-label))
write.csv(ws, file.path(OUT1, "weight_sensitivity.csv"), row.names = FALSE)

p_w <- ggplot(draws, aes(x = delta, fill = scheme)) +
  geom_density(alpha = 0.4, colour = NA) +
  geom_vline(xintercept = 0, colour = "grey40") +
  geom_vline(xintercept = main_flat$summary$delta, linetype = "dashed") +
  labs(title = "AHC - control difference under random common weights",
       subtitle = sprintf("%d draws per scheme; dashed line = equal weights", R_W),
       x = "Difference in standardised composite (positive = AHC better)", y = "Density",
       fill = NULL) +
  theme_minimal(base_size = 11)
ggsave(file.path(OUT1, "weight_draws.pdf"), p_w, width = 9, height = 5.5)

# -----------------------------------------------------------------------------
# 2. Stabilita' della graduatoria degli ospedali (riferimento pubblico, K >= 5)
# -----------------------------------------------------------------------------
hy   <- z_main %>% filter(ref) %>% group_by(codice, anno) %>% filter(n() >= 5) %>% ungroup()
keys <- hy %>% distinct(codice, anno) %>% arrange(anno, codice) %>% mutate(row = row_number())
hy   <- hy %>% left_join(keys, by = c("codice", "anno")) %>% mutate(col = match(cod, codes_main))
Zm <- matrix(0, nrow(keys), J); Am <- Zm
Zm[cbind(hy$row, hy$col)] <- hy$z
Am[cbind(hy$row, hy$col)] <- 1

rank_stab <- bind_rows(lapply(schemes, function(s) {
  one <- matrix(1, J, 1)
  C0 <- wp1_comp_draws(Zm, Am, one, if (s$hier) matrix(1, Dn, 1) else NULL, dom_idx)[, 1]
  Cd <- wp1_comp_draws(Zm, Am, draw_G(s, R_RANK), draw_V(s, R_RANK), dom_idx)
  res <- lapply(split(seq_len(nrow(keys)), keys$anno), function(idx) {
    nh <- length(idx)
    r0 <- rank(C0[idx]); Rk <- apply(Cd[idx, , drop = FALSE], 2, rank)
    pct <- (Rk - 0.5) / nh * 100
    list(rho   = as.numeric(cor(r0, Rk)),
         width = apply(pct, 1, function(x) diff(quantile(x, c(.05, .95)))),
         qchg  = colMeans(ceiling(Rk / nh * 5) != ceiling(r0 / nh * 5)))
  })
  pick <- function(k) unlist(lapply(res, `[[`, k))
  tibble(scheme = s$id, label = s$label, ospedali_anno = nrow(keys),
         spearman_mediana = median(pick("rho")), spearman_p05 = quantile(pick("rho"), .05),
         ampiezza_90_percentile_mediana = median(pick("width")),
         ampiezza_90_percentile_p90 = quantile(pick("width"), .9),
         quota_cambio_quintile = mean(pick("qchg")))
}))
cat("\n=== Stabilita' della graduatoria (ospedali pubblici e AHC) ===\n")
print(rank_stab %>% select(-label))
write.csv(rank_stab, file.path(OUT1, "weight_rank_stability.csv"), row.names = FALSE)
