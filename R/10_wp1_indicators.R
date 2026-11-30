# =============================================================================
# analysis_rev1 — WP1 Step 10: set di indicatori
# =============================================================================
# Ricostruisce il flusso 51 -> 41 indicatori con i motivi di esclusione e la
# tabella per l'appendice. Crea anche i dati comuni a WP1 (pannello lungo,
# codici AHC, popolazione di riferimento).
# Output: outputs/wp1/indicator_flow.csv, indicator_appendix.csv
# =============================================================================

source("R/lib_wp1.R")

wide      <- read.csv(F_PNE_WIDE, stringsAsFactors = FALSE)
meta      <- wp1_meta(wide)
long      <- wp1_long(wide, meta)
ahc_codes <- wp1_ahc_codes()

# Popolazione di riferimento: ospedali pubblici + tutti gli AHC (le fondazioni
# IRCCS lombarde, di diritto pubblico, sono classificate "privato" nel PNE)
ref_public <- union(unique(long$codice[long$pubblico_privato == "pubblico"]), ahc_codes)
ref_all    <- unique(long$codice)

cat("Indicatori in lista:", nrow(meta),
    "| con tasso aggiustato:", sum(meta$available),
    "| inclusi:", sum(meta$included), "\n")
cat("AHC (codici PNE):", length(ahc_codes),
    "| ospedali nel riferimento pubblico:", length(ref_public), "\n")

# -----------------------------------------------------------------------------
# Flusso degli indicatori
# -----------------------------------------------------------------------------
area   <- c(229, 65, 324, 325)
no_adj <- c(556, 998)
dup    <- c(652, 661, 605)
flow <- tibble(
  passo = c("Indicatori PNE, edizione 2025 (da AGENAS)",
            "Selezionati nei 9 ambiti clinici (lista di progetto)",
            "Esclusi indicatori di area (struttura non identificabile)",
            "Escluso il tempo di attesa (non e' un tasso)",
            "Esclusi indicatori senza tasso aggiustato per struttura",
            "Esclusi i duplicati (nuove versioni 2020-2024 e finestra a 120 giorni)"),
  esclusi = c(NA, NA, paste(area, collapse = ", "), "68",
              paste(no_adj, collapse = ", "), paste(dup, collapse = ", ")),
  n = c(218, nrow(meta), nrow(meta) - length(area), nrow(meta) - length(area) - 1,
        sum(meta$available), sum(meta$included))
)
stopifnot(flow$n[5] == nrow(meta) - length(area) - 1 - length(no_adj),
          flow$n[6] == flow$n[5] - length(dup))
print(flow)
write.csv(flow, file.path(OUT1, "indicator_flow.csv"), row.names = FALSE)

# -----------------------------------------------------------------------------
# Tabella per l'appendice (popolazione di riferimento pubblica)
# -----------------------------------------------------------------------------
cov <- long %>%
  filter(codice %in% ref_public) %>%
  group_by(cod) %>%
  summarise(anni = paste(range(anno), collapse = "-"),
            osservazioni = n(),
            n_mediano = median(n),
            quota_n_lt20 = round(mean(n < 20), 2),
            .groups = "drop")

appendix <- meta %>%
  select(cod, code_data, domain, tipo, descrizione, direction, available, included,
         in_v5, motivo_esclusione) %>%
  left_join(cov, by = "cod") %>%
  arrange(domain, cod)
write.csv(appendix, file.path(OUT1, "indicator_appendix.csv"), row.names = FALSE)

cat("\nIndicatori inclusi per ambito:\n")
print(table(meta$domain[meta$included]))
