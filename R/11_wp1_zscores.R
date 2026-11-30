# =============================================================================
# analysis_rev1 — WP1 Step 11: z-score della specificazione principale
# =============================================================================
# Tassi aggiustati standardizzati entro anno x indicatore sulla popolazione di
# riferimento (pubblici + AHC), polarita' corretta, 41 indicatori.
# Output: outputs/wp1/z_main.rds
# =============================================================================

z_main <- wp1_z(long %>% filter(included), ref_public)

chk <- z_main %>% filter(ref) %>% group_by(anno, cod) %>%
  summarise(m = mean(z), s = sd(z), .groups = "drop")
cat("z principali: righe", nrow(z_main),
    "| max |media| nel riferimento:", signif(max(abs(chk$m)), 3),
    "| max |sd - 1|:", signif(max(abs(chk$s - 1)), 3), "\n")

saveRDS(z_main, file.path(OUT1, "z_main.rds"))
