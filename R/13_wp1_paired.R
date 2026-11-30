# =============================================================================
# analysis_rev1 — WP1 Step 13: confronto appaiato
# =============================================================================
# Principale: per ogni coppia-anno, media delle differenze AHC - controllo sugli
# indicatori applicabili a ENTRAMBI (set comune, almeno 5), pesi uguali; media
# sugli anni per coppia; t appaiato e Wilcoxon sulle coppie.
# Sensibilita': una scelta alla volta rispetto alla principale.
# Coppie: PAIRS_FILE (lib_wp1.R): campione di R/02_matching.R (V5) oppure, con
# R/35_wp2_composite.R, il matching principale di WP2.
# Output (in OUT1): paired_main.csv, paired_sensitivity.csv,
#         paired_by_domain.csv, paired_pairs.csv, paired_forest.pdf
# =============================================================================

matched <- readRDS(PAIRS_FILE)
pairs   <- wp1_pairs(matched)
ref_sample <- matched$codice

pd_main   <- wp1_pair_diffs(z_main, pairs)
main_flat <- wp1_delta(pd_main, K_min = 5)
main_dom  <- wp1_delta(pd_main, K_min = 5, weighting = "domain")

cat("\n=== Confronto principale (set comune, pesi uguali, K >= 5) ===\n")
print(main_flat$summary)
write.csv(bind_rows(main_flat$summary %>% mutate(pesi = "uguali"),
                    main_dom$summary  %>% mutate(pesi = "gerarchici per ambito")),
          file.path(OUT1, "paired_main.csv"), row.names = FALSE)

# Dettaglio per coppia (per diagnosi e per WP3)
write.csv(main_flat$pair %>%
            left_join(pairs %>% select(subclass, namehosp_ahc, tipologia_ahc, namehosp_ctrl),
                      by = "subclass"),
          file.path(OUT1, "paired_pairs.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Sensibilita' (una scelta alla volta)
# -----------------------------------------------------------------------------
irccs      <- grepl("SCIENTIFICO", pairs$tipologia_ahc)
private    <- pairs$pubblico_privato_ahc == "privato"
acad_ctrl  <- grepl("UNIVERSITA|SCIENTIFICO|RICERCA", pairs$tipologia_ctrl)
z_cache    <- list()
get_z <- function(key, expr) {
  if (is.null(z_cache[[key]])) z_cache[[key]] <<- expr
  z_cache[[key]]
}
l_main <- long %>% filter(included)
l_v5   <- long %>% filter(in_v5)

specs <- list(
  list(id = "S01", label = "Principale: set comune, pesi uguali, K >= 5",
       f = function() main_flat),
  list(id = "S02", label = "Pesi gerarchici per ambito",
       f = function() main_dom),
  list(id = "S03", label = "Set comune con K >= 10",
       f = function() wp1_delta(pd_main, K_min = 10)),
  list(id = "S04", label = "Set comune con K >= 15",
       f = function() wp1_delta(pd_main, K_min = 15)),
  list(id = "S05", label = "Set proprio di ciascun ospedale (logica V5), anni allineati",
       f = function() wp1_own_delta(z_main, pairs)),
  list(id = "S05b", label = "Set proprio, sulle stesse coppie-anno di S01",
       f = function() {
         keep <- main_flat$pair_year %>% select(subclass, anno)
         o <- wp1_own_delta(z_main, pairs)
         py <- o$pair_year %>% semi_join(keep, by = c("subclass", "anno"))
         pp <- py %>% group_by(subclass) %>% summarise(delta = mean(delta), .groups = "drop")
         list(summary = wp1_test(pp$delta, nrow(py)))
       }),
  list(id = "S06", label = "Riferimento: solo campione matchato (come V5)",
       f = function() wp1_delta(wp1_pair_diffs(get_z("sample", wp1_z(l_main, ref_sample)), pairs))),
  list(id = "S07", label = "Riferimento: tutti gli ospedali PNE, pubblici e privati",
       f = function() wp1_delta(wp1_pair_diffs(get_z("all", wp1_z(l_main, ref_all)), pairs))),
  list(id = "S08", label = "Scala logit",
       f = function() wp1_delta(wp1_pair_diffs(get_z("logit", wp1_z(l_main, ref_public, scale = "logit")), pairs))),
  list(id = "S09", label = "Shrinkage empirical Bayes (scala logit)",
       f = function() wp1_delta(wp1_pair_diffs(get_z("eb", wp1_z(l_main, ref_public, shrink = TRUE)), pairs))),
  list(id = "S10", label = "z troncati a +/- 3",
       f = function() wp1_delta(wp1_pair_diffs(get_z("w3", wp1_z(l_main, ref_public, winsor = 3)), pairs))),
  list(id = "S11", label = "Volume minimo n >= 20",
       f = function() wp1_delta(wp1_pair_diffs(get_z("n20", wp1_z(l_main, ref_public, min_n = 20)), pairs))),
  list(id = "S12", label = "Set V5 (43 indicatori, duplicati inclusi)",
       f = function() wp1_delta(wp1_pair_diffs(get_z("v5set", wp1_z(l_v5, ref_public)), pairs))),
  list(id = "S13", label = "Esclusi gli anni 2020-2021",
       f = function() wp1_delta(pd_main %>% filter(!anno %in% 2020:2021))),
  list(id = "S14", label = "Solo coppie con AHC universitario (non IRCCS)",
       f = function() wp1_delta(pd_main %>% filter(subclass %in% pairs$subclass[!irccs]))),
  list(id = "S15", label = "Solo coppie con AHC IRCCS",
       f = function() wp1_delta(pd_main %>% filter(subclass %in% pairs$subclass[irccs]))),
  list(id = "S16", label = "Escluse le 5 fondazioni IRCCS classificate 'privato' nel PNE",
       f = function() wp1_delta(pd_main %>% filter(subclass %in% pairs$subclass[!private]))),
  list(id = "S17", label = "Escluse le coppie con controllo universitario o IRCCS",
       f = function() wp1_delta(pd_main %>% filter(subclass %in% pairs$subclass[!acad_ctrl]))),
  list(id = "S18", label = "Replica V5: set proprio, riferimento campione, 43 indicatori",
       f = function() wp1_own_delta(get_z("v5rep", wp1_z(l_v5, ref_sample)), pairs)),
  list(id = "S19", label = "Solo indicatori di esito (34), set comune K >= 5",
       f = function() wp1_delta(pd_main %>% filter(tipo == "esito")))
)

# Leave-one-domain-out
doms <- sort(unique(pd_main$domain))
specs <- c(specs, lapply(seq_along(doms), function(k) list(
  id = sprintf("L%02d", k), label = paste("Escluso l'ambito", doms[k]),
  f = function() wp1_delta(pd_main %>% filter(domain != doms[k])))))

sens <- bind_rows(lapply(specs, function(s) s$f()$summary %>%
                           mutate(id = s$id, specificazione = s$label, .before = 1)))
print(sens %>% select(id, specificazione, n_pairs, n_pair_years, delta, ci_lo, ci_hi, p_t, p_wilcox))
write.csv(sens, file.path(OUT1, "paired_sensitivity.csv"), row.names = FALSE)

p_forest <- sens %>%
  mutate(specificazione = factor(paste(id, specificazione), levels = rev(paste(id, specificazione)))) %>%
  ggplot(aes(x = delta, y = specificazione)) +
  geom_vline(xintercept = 0, colour = "grey50") +
  geom_errorbar(aes(xmin = ci_lo, xmax = ci_hi), width = 0.25, orientation = "y",
                colour = "#2E86DE") +
  geom_point(size = 2, colour = "#2E86DE") +
  labs(title = "AHC - matched control difference in the composite (95% CI)",
       subtitle = "Positive = AHC better. One choice changed at a time from S01",
       x = "Difference in standardised composite", y = NULL) +
  theme_minimal(base_size = 10)
ggsave(file.path(OUT1, "paired_forest.pdf"), p_forest, width = 10, height = 9)

# -----------------------------------------------------------------------------
# Scomposizione: perche' il set proprio (V5) da' una differenza maggiore
# -----------------------------------------------------------------------------
dec <- wp1_decompose(z_main, pairs)
n_py_dec <- nrow(dec %>% distinct(subclass, anno))
decomp <- dec %>%
  group_by(set, role) %>%
  summarise(indicatori_per_coppia_anno = n() / n_py_dec,
            z_medio = mean(z), .groups = "drop") %>%
  mutate(coppie_anno = n_py_dec)
cat("\n=== Scomposizione (coppie-anno con almeno 5 indicatori propri per entrambi) ===\n")
print(decomp)
write.csv(decomp, file.path(OUT1, "paired_decomposition.csv"), row.names = FALSE)

# Indicatori piu' frequenti tra quelli presenti solo nell'AHC
only_ahc <- dec %>% filter(set == "solo_ahc") %>% count(cod, sort = TRUE) %>%
  left_join(meta %>% select(cod, domain, descrizione), by = "cod") %>%
  left_join(dec %>% filter(set == "solo_ahc") %>% group_by(cod) %>%
              summarise(z_medio_ahc = mean(z), .groups = "drop"), by = "cod")
write.csv(only_ahc, file.path(OUT1, "paired_only_ahc_indicators.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Per ambito clinico
# -----------------------------------------------------------------------------
by_domain <- wp1_domain(pd_main)
cat("\n=== Per ambito (set comune, nessuna soglia K) ===\n")
print(by_domain)
write.csv(by_domain, file.path(OUT1, "paired_by_domain.csv"), row.names = FALSE)

# Per tipo di indicatore (esito vs processo, classificazione di Donabedian)
by_type <- wp1_by(pd_main, "tipo")
cat("\n=== Per tipo di indicatore (set comune, nessuna soglia K) ===\n")
print(by_type)
write.csv(by_type, file.path(OUT1, "paired_by_type.csv"), row.names = FALSE)
