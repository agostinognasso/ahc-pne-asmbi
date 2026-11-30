# =============================================================================
# analysis_rev1 — Step 2: Genetic Matching 1:1
# Salvati i pesi (diagonale di Weight.matrix), la fitness e l'oggetto GenMatch.
# =============================================================================
# Obiettivo: costruire un gruppo di controllo 1:1 (49 non-AHC matched con 49 AHC)
# tramite Genetic Matching (Sekhon 2011) su:
#   - log_beds        : posti letto ospedalieri (MdS 2015-2023)
#   - macro_area      : area geografica (Nord-Ovest, Nord-Est, Centro, Sud, Isole)
#
# Output:
#   - outputs/matched_control_group.csv
#   - outputs/matching_balance.csv
#   - outputs/matching_loveplot.pdf
#   - outputs/matched_data_full.rds
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr)
  library(Matching); library(cobalt); library(ggplot2)
})
select <- dplyr::select
set.seed(42)

# Percorsi (RAW, OUT, F_*) definiti in R/00_setup.R

# -----------------------------------------------------------------------------
# 1. Mapping AHC: codice_ahc -> codice_pne
# -----------------------------------------------------------------------------
ahc_panel <- read_excel(F_AHC) %>%
  rename(codice_ahc = `Codice struttura`, anno = PY) %>%
  mutate(codice_pne = case_when(
    codice_ahc == 200906 ~ 20090602L,
    codice_ahc == 190960 ~ 19096002L,
    codice_ahc ==  80903 ~  8002107L,
    codice_ahc ==  34185 ~  3092601L,
    TRUE                 ~ as.integer(codice_ahc * 100L + 1L)
  ))
ahc_codes <- unique(ahc_panel$codice_pne)
cat("Strutture AHC:", length(ahc_codes), "\n")

# -----------------------------------------------------------------------------
# 2. Carica PNE wide (universo ospedali)
# -----------------------------------------------------------------------------
pne_wide <- read.csv(F_PNE_WIDE,
                     stringsAsFactors = FALSE)

# -----------------------------------------------------------------------------
# 3. Carica posti letto RAW (MdS 2015-2023) per TUTTI gli ospedali
#     Join: codice PNE -> unique_code_osp (exact) or hosp_code (fallback)
# -----------------------------------------------------------------------------
cat("Caricamento posti letto raw (MdS 2015-2023) ...\n")
suppressPackageStartupMessages(library(data.table))

beds_raw <- as.data.table(read_xls(F_BEDS))
setnames(beds_raw, tolower(names(beds_raw)))
beds_raw[, uid_clean    := gsub("_", "", unique_code_osp)]
beds_raw[, hosp_code_str := as.character(as.integer(hosp_code))]

# Aggrega per uid_clean + year
beds_uid <- beds_raw[, .(beds_total = sum(beds_total, na.rm=TRUE)),
                     by = .(uid_clean, year)]
# Aggrega per hosp_code_str + year
beds_hosp <- beds_raw[, .(beds_total = sum(beds_total, na.rm=TRUE)),
                      by = .(hosp_code_str, year)]

cat("UID unici:", uniqueN(beds_uid$uid_clean),
    "| Presidi unici:", uniqueN(beds_raw$hosp_code_str),
    "| Anni:", uniqueN(beds_raw$year), "\n")

# Join su TUTTI gli ospedali PNE (non solo AHC)
pne_codes_all <- unique(data.table(codice = pne_wide$codice,
                                   codice_str = as.character(as.integer(pne_wide$codice))))

match_beds <- function(codice_str) {
  # 1. exact match uid_clean
  b <- beds_uid[uid_clean == codice_str, beds_total]
  if (length(b) > 0) return(mean(b, na.rm=TRUE))
  # 2. fallback hosp_code (rimuove ultime 2 cifre)
  c_trunc <- sub("\\d{2}$", "", codice_str)
  b <- beds_hosp[hosp_code_str == c_trunc, beds_total]
  if (length(b) > 0) return(mean(b, na.rm=TRUE))
  NA_real_
}

cat("Match beds per ospedale ...\n")
pne_codes_all[, beds_mean := sapply(codice_str, match_beds)]

beds_avg <- pne_codes_all %>%
  as.data.frame() %>%
  filter(!is.na(beds_mean)) %>%
  mutate(log_beds = log1p(beds_mean))

cat("Strutture con dati posti letto:", nrow(beds_avg), "\n")
cat("Range posti letto medi:", round(range(beds_avg$beds_mean, na.rm=TRUE)), "\n")

# -----------------------------------------------------------------------------
# 4. Universo ospedali (pubblici)
# -----------------------------------------------------------------------------
pne_strutture <- pne_wide %>%
  filter(codice > 100) %>%
  arrange(desc(anno)) %>%
  distinct(codice, .keep_all = TRUE) %>%
  select(codice, namehosp, tipologia, pubblico_privato,
         regione_cod, regione_nome) %>%
  left_join(beds_avg, by = "codice")

ahc_strutture <- pne_strutture %>%
  filter(codice %in% ahc_codes) %>%
  mutate(is_ahc = 1L)

ctrl_strutture <- pne_strutture %>%
  filter(!codice %in% ahc_codes, pubblico_privato == "pubblico") %>%
  mutate(is_ahc = 0L)

ospedali_raw <- bind_rows(ahc_strutture, ctrl_strutture)
cat("AHC:", nrow(ahc_strutture), "| Pool controllo:", nrow(ctrl_strutture), "\n")

# -----------------------------------------------------------------------------
# 4. Costruzione variabili di matching
# -----------------------------------------------------------------------------
classify_macroarea <- function(cod) {
  case_when(
    cod %in% c(10, 20, 30, 70)               ~ "Nord-Ovest",
    cod %in% c(41, 42, 50, 60, 80)           ~ "Nord-Est",
    cod %in% c(90, 100, 110, 120)            ~ "Centro",
    cod %in% c(130, 140, 150, 160, 170, 180) ~ "Sud",
    cod %in% c(190, 200)                     ~ "Isole",
    TRUE                                     ~ "Altro"
  )
}

ospedali <- ospedali_raw %>%
  mutate(
    macro_area = classify_macroarea(regione_cod),
    area_nord_ovest = as.integer(macro_area == "Nord-Ovest"),
    area_nord_est   = as.integer(macro_area == "Nord-Est"),
    area_centro     = as.integer(macro_area == "Centro"),
    area_sud        = as.integer(macro_area == "Sud")
  )

n_before <- nrow(ospedali)
ospedali <- ospedali %>% filter(!is.na(log_beds))
cat("Strutture rimosse per beds NA:", n_before - nrow(ospedali), "\n")
cat("Pool finale:", nrow(ospedali),
    "(AHC:", sum(ospedali$is_ahc),
    "| Ctrl:", sum(1 - ospedali$is_ahc), ")\n")

cat("\nMacro_area AHC:\n"); print(table(ospedali$macro_area[ospedali$is_ahc == 1]))
cat("\nMacro_area Ctrl:\n"); print(table(ospedali$macro_area[ospedali$is_ahc == 0]))

# -----------------------------------------------------------------------------
# 5. Genetic Matching 1:1
#    Covariate (verbale 18/03): posti letto (log) + area geografica
# -----------------------------------------------------------------------------
cat("\n=== GENETIC MATCHING 1:1 ===\n")
X <- ospedali %>%
  select(log_beds, area_nord_ovest, area_nord_est, area_centro, area_sud) %>%
  as.matrix()
Tr <- ospedali$is_ahc

genout <- GenMatch(
  Tr = Tr, X = X, estimand = "ATT", M = 1,
  replace = FALSE,
  pop.size = 200, max.generations = 100, wait.generations = 10,
  hard.generation.limit = FALSE, print.level = 1
)

w_names <- c("log_beds", "area_nord_ovest", "area_nord_est",
             "area_centro", "area_sud")
weights_df <- data.frame(covariata = w_names,
                         peso = as.numeric(diag(genout$Weight.matrix)))
fitness_df <- data.frame(ordine = seq_along(genout$value), p_value = genout$value)
cat("\nPesi ottimizzati GenMatch:\n"); print(weights_df)

mout <- Match(Tr = Tr, X = X, Weight.matrix = genout,
              estimand = "ATT", M = 1, replace = FALSE)
cat("\nSommario matching:\n"); print(summary(mout))

# -----------------------------------------------------------------------------
# 6. Costruzione dataset matched
# -----------------------------------------------------------------------------
idx_tr   <- mout$index.treated
idx_ctrl <- mout$index.control
ahc_matched  <- ospedali[idx_tr,  ]
ctrl_matched <- ospedali[idx_ctrl, ]
subclass_ids <- seq_len(nrow(ahc_matched))
ahc_matched$subclass  <- subclass_ids
ctrl_matched$subclass <- subclass_ids
matched_data <- bind_rows(ahc_matched, ctrl_matched) %>%
  arrange(subclass, desc(is_ahc))

cat("Coppie matched:", nrow(ahc_matched), "\n")

# -----------------------------------------------------------------------------
# 7. Balance SMD + Love plot
# -----------------------------------------------------------------------------
balance <- bal.tab(
  mout,
  formula  = is_ahc ~ log_beds + area_nord_ovest + area_nord_est +
                       area_centro + area_sud,
  data     = ospedali,
  estimand = "ATT",
  stats    = c("mean.diffs"),
  thresholds = c(m = 0.1),
  un       = TRUE
)
print(balance)

smd_table <- balance$Balance %>%
  tibble::rownames_to_column("variabile") %>%
  dplyr::rename(SMD_prima = `Diff.Un`, SMD_dopo = `Diff.Adj`) %>%
  mutate(balance_ok = abs(SMD_dopo) < 0.1)

cat("\nSMD<0.1 post-matching:",
    sum(smd_table$balance_ok, na.rm=TRUE), "/", nrow(smd_table), "\n")

pdf(file.path(OUT, "matching_loveplot.pdf"), width = 9, height = 6)
love.plot(
  mout,
  formula  = is_ahc ~ log_beds + area_nord_ovest + area_nord_est +
                       area_centro + area_sud,
  data     = ospedali,
  estimand = "ATT",
  stats    = "mean.diffs",
  thresholds = c(m = 0.1),
  abs      = TRUE,
  var.order = "unadjusted",
  colors   = c("#E74C3C", "#2ECC71"),
  shapes   = c("circle", "triangle"),
  title    = "Balance pre/post Genetic Matching (SMD)",
  sample.names = c("Before", "After")
)
dev.off()

# -----------------------------------------------------------------------------
# 8. Salvataggio
# -----------------------------------------------------------------------------
control_group <- ctrl_matched %>%
  select(codice, namehosp, tipologia, regione_cod, regione_nome,
         log_beds, beds_mean, macro_area, subclass)
write.csv(control_group, file.path(OUT, "matched_control_group.csv"), row.names = FALSE)
write.csv(ahc_matched,   file.path(OUT, "matched_treat_group.csv"),   row.names = FALSE)
write.csv(weights_df,    file.path(OUT, "genMatch_weights.csv"),      row.names = FALSE)
write.csv(fitness_df,    file.path(OUT, "genMatch_fitness.csv"),      row.names = FALSE)
write.csv(smd_table,     file.path(OUT, "matching_balance.csv"),      row.names = FALSE)
saveRDS(matched_data,    file.path(OUT, "matched_data_full.rds"))
saveRDS(genout,          file.path(OUT, "genmatch_object.rds"))

cat("\n=== SOMMARIO MATCHING ===\n")
cat("AHC matched vs controlli: 1:1, N=", nrow(ahc_matched), "\n", sep="")
cat("Covariate: log_beds + macro_area (verbale 18/03)\n\n")

cat("Distribuzione macro_area (matched):\n")
print(matched_data %>%
        count(is_ahc, macro_area) %>%
        mutate(gruppo = ifelse(is_ahc == 1, "AHC", "Ctrl")) %>%
        select(gruppo, macro_area, n))

cat("\nPosti letto medi per gruppo:\n")
print(matched_data %>%
        group_by(is_ahc) %>%
        summarise(beds_med = median(beds_mean),
                  beds_mean = mean(beds_mean), .groups="drop") %>%
        mutate(gruppo = ifelse(is_ahc == 1, "AHC", "Ctrl")))

cat("\nSMD:\n")
print(smd_table %>% select(variabile, SMD_prima, SMD_dopo, balance_ok))

cat("\nStep 2 completato.\n")
