# =============================================================================
# analysis_rev1 — WP1 Step 19: test automatici
# =============================================================================
# Output: outputs/wp1/checks_wp1.txt
# =============================================================================

checks1 <- tibble(id = character(), descrizione = character(),
                  esito = logical(), dettaglio = character())
add_check1 <- function(id, descrizione, esito, dettaglio) {
  checks1 <<- bind_rows(checks1, tibble(id = id, descrizione = descrizione,
                                        esito = isTRUE(esito), dettaglio = dettaglio))
}

# W1 — Set di indicatori
inc <- meta %>% filter(included)
add_check1("W1", "Set finale: 41 indicatori in 8 ambiti, senza duplicati ne' indicatori di area; 34 letto come 35",
           nrow(inc) == 41 && n_distinct(inc$domain) == 8 &&
             !any(c(652, 661, 605, 998, 229, 65, 324, 325, 68, 556) %in% inc$cod) &&
             all(inc$direction %in% c(-1, 1)) && any(long$cod == 34 & long$code_data == 35),
           sprintf("%d indicatori; ambiti: %s", nrow(inc),
                   paste(names(table(inc$domain)), table(inc$domain), sep = "=", collapse = ", ")))

# W2 — Standardizzazione
chk <- z_main %>% filter(ref) %>% group_by(anno, cod) %>%
  summarise(m = mean(z), s = sd(z), .groups = "drop")
add_check1("W2", "z principali: media 0 e sd 1 entro anno x indicatore nel riferimento",
           max(abs(chk$m)) < 1e-10 && max(abs(chk$s - 1)) < 1e-10,
           sprintf("max |media| = %.1e; max |sd - 1| = %.1e", max(abs(chk$m)), max(abs(chk$s - 1))))

# W3 — Polarita': composito sul set proprio contro le mortalita' grezze
own <- z_main %>% filter(ref) %>% group_by(codice, anno) %>% filter(n() >= 5) %>%
  summarise(C = mean(z), .groups = "drop")
raw <- long %>% filter(cod %in% c(15, 620, 18, 21, 38, 640)) %>%
  group_by(anno, cod) %>% mutate(zr = (tasso_adj - mean(tasso_adj)) / sd(tasso_adj)) %>%
  ungroup() %>% select(codice, anno, cod, zr)
rho1 <- sapply(c(15, 620, 18, 21, 38, 640), function(k) {
  x <- own %>% inner_join(raw %>% filter(cod == k), by = c("codice", "anno"))
  cor(x$C, x$zr, method = "spearman")
})
add_check1("W3", "Composito: rho < 0 con le mortalita' (15, 620, 18, 21, 38), rho > 0 con femore entro 48h (640)",
           all(rho1[1:5] < 0) && rho1[6] > 0,
           paste(sprintf("%d=%+.3f", c(15, 620, 18, 21, 38, 640), rho1), collapse = "; "))

# W4 — Ricalcolo manuale di tre coppie-anno
set.seed(1)
smp <- main_flat$pair_year %>% slice_sample(n = 3)
man <- sapply(seq_len(nrow(smp)), function(r) {
  p  <- pairs %>% filter(subclass == smp$subclass[r])
  za <- z_main %>% filter(codice == p$codice_ahc,  anno == smp$anno[r]) %>% select(cod, za = z)
  zc <- z_main %>% filter(codice == p$codice_ctrl, anno == smp$anno[r]) %>% select(cod, zc = z)
  x  <- inner_join(za, zc, by = "cod")
  mean(x$za - x$zc)
})
add_check1("W4", "Differenza per coppia-anno ricalcolata a mano (3 casi) = funzione",
           max(abs(man - smp$delta)) < 1e-12,
           sprintf("max scarto = %.1e", max(abs(man - smp$delta))))

# W5 — Pesi tutti uguali riproducono le stime principali
eq_flat <- wp1_delta_draws(des, matrix(1, J, 1))$delta
eq_hier <- wp1_delta_draws(des, matrix(1, J, 1), matrix(1, Dn, 1), dom_idx)$delta
add_check1("W5", "Funzione dei pesi con pesi uguali = stima principale (piatta e gerarchica)",
           abs(eq_flat - main_flat$summary$delta) < 1e-12 &&
             abs(eq_hier - main_dom$summary$delta) < 1e-12,
           sprintf("piatta %.6f vs %.6f; gerarchica %.6f vs %.6f", eq_flat,
                   main_flat$summary$delta, eq_hier, main_dom$summary$delta))

# W6 — Bootstrap senza perturbazione ne' ricampionamento = stima principale
add_check1("W6", "Bootstrap senza perturbazione ne' ricampionamento = stima principale",
           abs(delta_check - main_flat$summary$delta) < 1e-12,
           sprintf("%.6f vs %.6f", delta_check, main_flat$summary$delta))

# W7 — Replica V5 dentro WP1 = risultato WP0 con anni allineati (solo coppie V5)
if (PAIRS_ID == "v5") {
  al <- read.csv(file.path(OUT, "ahc_vs_ctrl_year_aligned.csv"))
  s18 <- sens %>% filter(id == "S18")
  add_check1("W7", "Replica V5 (S18) = WP0 con anni allineati (scarto < 0.002, errore Monte Carlo di WP0)",
             abs(s18$delta - al$diff_mean) < 0.002 && s18$n_pairs == al$n_pairs &&
               s18$n_pair_years == al$n_pair_years,
             sprintf("S18 %+.4f (%d coppie, %d coppie-anno) vs WP0 %+.4f (%d, %d)",
                     s18$delta, s18$n_pairs, s18$n_pair_years,
                     al$diff_mean, al$n_pairs, al$n_pair_years))
}

# W8 — Proprieta' usata nella risposta: Gamma rinormalizzate su un sottoinsieme = Dirichlet
set.seed(2)
K <- 7
g <- matrix(rgamma(K * 20000, shape = 1), 20000, K)
w <- g / rowSums(g)
v_th <- (K - 1) / (K^2 * (K + 1))
add_check1("W8", "Pesi rinormalizzati su K = 7 indicatori: media 1/K e varianza (K-1)/(K^2 (K+1))",
           max(abs(colMeans(w) * K - 1)) < 0.03 && max(abs(apply(w, 2, var) / v_th - 1)) < 0.05,
           sprintf("max errore relativo: media %.3f, varianza %.3f",
                   max(abs(colMeans(w) * K - 1)), max(abs(apply(w, 2, var) / v_th - 1))))

report1 <- c(sprintf("Test automatici WP1 — %s", format(Sys.time(), "%Y-%m-%d %H:%M")), "",
             sprintf("[%s] %s  %s\n        %s", ifelse(checks1$esito, "PASS", "FAIL"),
                     checks1$id, checks1$descrizione, checks1$dettaglio),
             "", sprintf("Superati: %d / %d", sum(checks1$esito), nrow(checks1)))
writeLines(report1, file.path(OUT1, "checks_wp1.txt"))
cat(report1, sep = "\n")
if (!all(checks1$esito)) warning("Test WP1 non superati: vedere outputs/wp1/checks_wp1.txt")
