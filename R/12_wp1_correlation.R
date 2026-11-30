# =============================================================================
# analysis_rev1 — WP1 Step 12: struttura di correlazione
# =============================================================================
# Serve a motivare la scelta formativa: se gli indicatori fossero manifestazioni
# di un'unica qualita' latente (modello riflessivo) dovrebbero essere correlati.
# Popolazione di riferimento, z con polarita' corretta.
# Output: outputs/wp1/correlation_summary.csv, correlation_pairs.csv,
#         correlation_heatmap.pdf
# =============================================================================

zr <- z_main %>% filter(ref)
W  <- zr %>% select(codice, anno, cod, z) %>%
  pivot_wider(names_from = cod, values_from = z)
M  <- as.matrix(W[, -(1:2)])
codes_m <- as.integer(colnames(M))

C <- suppressWarnings(cor(M, use = "pairwise.complete.obs", method = "spearman"))
N <- crossprod(!is.na(M))
dom <- meta$domain[match(codes_m, meta$cod)]

pairs_cor <- which(upper.tri(C) & N >= 100, arr.ind = TRUE)
cp <- tibble(cod_1 = codes_m[pairs_cor[, 1]], cod_2 = codes_m[pairs_cor[, 2]],
             domain_1 = dom[pairs_cor[, 1]], domain_2 = dom[pairs_cor[, 2]],
             rho = C[pairs_cor], n = N[pairs_cor]) %>%
  mutate(stesso_ambito = domain_1 == domain_2)
write.csv(cp, file.path(OUT1, "correlation_pairs.csv"), row.names = FALSE)

summ <- function(x, label) tibble(gruppo = label, coppie = length(x), mediana = median(x),
                                  q25 = quantile(x, .25), q75 = quantile(x, .75),
                                  quota_pos = mean(x > 0), quota_gt_03 = mean(x > 0.3))
# PCA sugli indicatori con copertura >= 50% delle osservazioni ospedale-anno
cover <- colMeans(!is.na(M))
Mc <- M[, cover >= 0.5, drop = FALSE]
Mc <- Mc[complete.cases(Mc), , drop = FALSE]
ev <- eigen(cor(Mc), only.values = TRUE)$values

corr_summary <- bind_rows(
  summ(cp$rho, "tutte le coppie"),
  summ(cp$rho[cp$stesso_ambito], "stesso ambito"),
  summ(cp$rho[!cp$stesso_ambito], "ambiti diversi")
) %>%
  mutate(pca_indicatori = ncol(Mc), pca_osservazioni = nrow(Mc),
         pca_quota_pc1 = ev[1] / sum(ev), pca_quota_attesa_indip = 1 / ncol(Mc))
print(corr_summary)
write.csv(corr_summary, file.path(OUT1, "correlation_summary.csv"), row.names = FALSE)

# Heatmap ordinata per ambito
ord <- order(dom, codes_m)
hm <- as.data.frame(as.table(C[ord, ord])) %>%
  setNames(c("i", "j", "rho")) %>%
  mutate(rho = ifelse(N[ord, ord][cbind(as.integer(i), as.integer(j))] >= 100, rho, NA))
p_hm <- ggplot(hm, aes(i, j, fill = rho)) +
  geom_tile() +
  scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                       midpoint = 0, limits = c(-1, 1), na.value = "grey90") +
  labs(title = "Spearman correlations between polarity-corrected indicators",
       subtitle = "Public hospitals and AHCs, 2015-2024; grey = fewer than 100 joint observations",
       x = NULL, y = NULL, fill = "rho") +
  theme_minimal(base_size = 9) +
  theme(axis.text.x = element_text(angle = 90, vjust = 0.5))
ggsave(file.path(OUT1, "correlation_heatmap.pdf"), p_hm, width = 9, height = 8)
