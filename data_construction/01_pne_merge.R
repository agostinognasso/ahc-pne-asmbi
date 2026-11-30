# ==============================================================================
# Costruzione di data/raw/data_indicatori_wide.csv dalle tabelle PNE
# ==============================================================================
# Come si usa
#   1. Mettere in data_construction/pne_downloads/ le 46 tabelle per indicatore
#      dell'edizione 2025 del PNE (ind15.xlsx, ind18.xlsx, ..., ind998.xlsx; elenco in
#      FILE_INDICATORI qui sotto) e lista_regioni.xlsx.
#   2. Da data_construction/ eseguire:  Rscript 01_pne_merge.R
#   3. Copiare data_indicatori_wide.csv in data/raw/.
# Lo script e' quello usato per costruire il file dell'analisi; ricostruito da
# zero dalle stesse 46 tabelle produce un CSV identico (MD5 2366be01...). Le uniche
# modifiche rispetto all'originale sono i percorsi.
# Richiede: tidyverse, readxl, stringdist.
# ==============================================================================

# ==============================================================================
# SCRIPT MERGE DATI PNE (Programma Nazionale Esiti) - Edizione 2025
# ==============================================================================
# Importa, pulisce e unisce i dati degli indicatori sanitari in un unico
# dataset in formato WIDE (una riga per struttura/anno).
# ==============================================================================

library(tidyverse)
library(readxl)
library(stringdist)

# ==============================================================================
# CONFIGURAZIONE
# ==============================================================================

FILE_INDICATORI <- c(
  "ind15", "ind18", "ind19", "ind21", "ind22", "ind28", "ind29", "ind35",
  "ind37", "ind38", "ind55", "ind63", "ind66", "ind69", "ind79", "ind82",
  "ind83", "ind84", "ind95", "ind201", "ind202", "ind204", "ind205", "ind229",
  "ind302", "ind306", "ind310", "ind318", "ind409", "ind410", "ind513", "ind514",
  "ind515", "ind601", "ind602", "ind605", "ind606", "ind612", "ind620", "ind621",
  "ind630", "ind640", "ind652", "ind661", "ind727", "ind998"
)

# Colonne metriche da estrarre (senza suffisso)
COLS_METRICHE <- c(
  "n", "tasso_grezzo", "tasso_adj", "rr_adj", "p_adj",
  "inf_adj", "sup_adj", "estimate", "stderror",
  "inf_grezzo", "sup_grezzo", "esiti"
)

SOGLIA_SIMILARITA <- 100  # percentuale (100 = match esatto)

# ==============================================================================
# FUNZIONI
# ==============================================================================

# Estrae il codice regione dal codice struttura
# - Codice 7 cifre: prime 2 cifre (es. 1000301 -> 10 = Piemonte)
# - Codice 8 cifre: prime 3 cifre (es. 12090401 -> 120 = Lazio)
estrai_regione <- function(codice) {
  codice_str <- as.character(as.integer(codice))
  case_when(
    is.na(codice) ~ NA_integer_,
    codice == 1 ~ 1L,
    nchar(codice_str) == 7 ~ as.integer(substr(codice_str, 1, 2)),
    nchar(codice_str) == 8 ~ as.integer(substr(codice_str, 1, 3)),
    TRUE ~ NA_integer_
  )
}

# Calcola similarita Jaro-Winkler tra due stringhe (0-100)
calcola_similarita <- function(s1, s2) {
  if (is.na(s1) || is.na(s2)) return(0)
  (1 - stringdist(toupper(trimws(s1)), toupper(trimws(s2)), method = "jw")) * 100
}

# Funzioni Union-Find per raggruppare codici duplicati
find_root <- function(x, parent) {
  x_char <- as.character(x)
  while (as.character(parent[[x_char]]) != x_char) {
    x_char <- as.character(parent[[x_char]])
  }
  as.integer(x_char)
}

union_groups <- function(x, y, parent) {
  root_x <- find_root(x, parent)
  root_y <- find_root(y, parent)
  if (root_x != root_y) {
    if (root_x < root_y) {
      parent[[as.character(root_y)]] <- root_x
    } else {
      parent[[as.character(root_x)]] <- root_y
    }
  }
  parent
}

# ==============================================================================
# STEP 1: CARICAMENTO DATI
# ==============================================================================

PNE_DIR <- "pne_downloads"   # folder with the per-indicator PNE downloads (ind15.xlsx, ...) and lista_regioni.xlsx
setwd(PNE_DIR)
# Carica tabella regioni
regioni <- read_excel("lista_regioni.xlsx") %>%
  select(regione_cod = codice, regione_nome = descr, regione_sigla = descrBreve) %>%
  mutate(regione_cod = as.integer(regione_cod))

# Carica tutti i file indicatori
dati_grezzi <- list()
for (f in FILE_INDICATORI) {
  path <- paste0(f, ".xlsx")
  if (file.exists(path)) {
    dati_grezzi[[f]] <- read_excel(path)
  }
}

# ==============================================================================
# STEP 2: CREAZIONE ANAGRAFICA STRUTTURE
# ==============================================================================
# Raccoglie i nomi delle strutture da tutti i file.
# Serve per evitare NA quando una struttura esiste solo in alcuni indicatori.

anagrafica <- map_dfr(names(dati_grezzi), function(f) {
  df <- dati_grezzi[[f]]
  num_ind <- str_extract(f, "\\d+")
  
  # Identifica colonne con suffisso _indXX
  name_col <- paste0("namehosp_ind", num_ind)
  comune_col <- paste0("comune_id_ind", num_ind)
  descr_col <- paste0("descr_ind", num_ind)
  
  if (!name_col %in% names(df)) return(NULL)
  
  result <- df %>%
    select(struttura_id, codice, namehosp = all_of(name_col), type_id)
  
  if (comune_col %in% names(df)) {
    result <- result %>% mutate(comune_id = df[[comune_col]])
  } else {
    result <- result %>% mutate(comune_id = NA_character_)
  }
  
  if (descr_col %in% names(df)) {
    result <- result %>% mutate(tipologia = df[[descr_col]])
  } else {
    result <- result %>% mutate(tipologia = NA_character_)
  }
  
  result %>%
    mutate(codice = as.integer(codice)) %>%
    distinct()
})

# Per ogni codice, prendi il record con nome e tipologia (preferendo non-NA)
anagrafica <- anagrafica %>%
  arrange(codice, is.na(namehosp), is.na(tipologia)) %>%
  group_by(codice) %>%
  slice(1) %>%
  ungroup() %>%
  mutate(regione_cod = estrai_regione(codice))

# Classificazione pubblico/privato basata sulla tipologia istituzionale
anagrafica <- anagrafica %>%
  mutate(
    pubblico_privato = case_when(
      str_detect(tipologia, "GESTIONE DIRETTA") ~ "pubblico",
      str_detect(tipologia, "AZIENDA OSPEDALIERA") ~ "pubblico",
      str_detect(tipologia, "A\\.O\\. INTEGRATA") ~ "pubblico",
      str_detect(tipologia, "PRESIDIO DELLA U\\.S\\.L") ~ "pubblico",
      str_detect(tipologia, "CARATTERE SCIENTIFICO.*PUBBLICO") ~ "pubblico",
      str_detect(tipologia, "ENTE DI RICERCA") ~ "pubblico",
      str_detect(tipologia, "CASA DI CURA PRIVATA") ~ "privato",
      str_detect(tipologia, "OSPEDALE CLASSIFICATO") ~ "privato",
      str_detect(tipologia, "CARATTERE SCIENTIFICO.*PRIVATO") ~ "privato",
      str_detect(tipologia, "CARATTERE SCIENTIFICO.*FONDAZIONE") ~ "privato",
      str_detect(tipologia, "POLICLINICO UNIVERSITARIO PRIVATO") ~ "privato",
      TRUE ~ NA_character_
    )
  )

# ==============================================================================
# STEP 3: FUZZY MATCHING INTRA-REGIONE
# ==============================================================================
# Identifica strutture con nomi simili nella stessa regione.
# Usa comune_id per validazione: stesso nome + comune diverso = strutture diverse.

strutture_per_regione <- anagrafica %>%
  filter(!is.na(regione_cod) & regione_cod != 1) %>%
  group_split(regione_cod)

coppie_list <- list()
idx <- 1

for (gruppo in strutture_per_regione) {
  if (nrow(gruppo) < 2) next
  
  reg <- unique(gruppo$regione_cod)
  n <- nrow(gruppo)
  
  for (i in 1:(n-1)) {
    for (j in (i+1):n) {
      sim <- calcola_similarita(gruppo$namehosp[i], gruppo$namehosp[j])
      
      if (sim >= SOGLIA_SIMILARITA) {
        stesso_comune <- !is.na(gruppo$comune_id[i]) &
                        !is.na(gruppo$comune_id[j]) &
                        gruppo$comune_id[i] == gruppo$comune_id[j]
        
        coppie_list[[idx]] <- tibble(
          regione_cod = reg,
          codice_1 = as.integer(gruppo$codice[i]),
          nome_1 = gruppo$namehosp[i],
          comune_id_1 = gruppo$comune_id[i],
          codice_2 = as.integer(gruppo$codice[j]),
          nome_2 = gruppo$namehosp[j],
          comune_id_2 = gruppo$comune_id[j],
          similarita = round(sim, 2),
          stesso_comune = stesso_comune
        )
        idx <- idx + 1
      }
    }
  }
}

coppie_simili <- if (length(coppie_list) > 0) bind_rows(coppie_list) else tibble()

# Filtra solo coppie con stesso comune (veri duplicati)
coppie_da_unificare <- if (nrow(coppie_simili) > 0) {
  coppie_simili %>% filter(stesso_comune == TRUE)
} else {
  tibble()
}

# ==============================================================================
# STEP 4: UNION-FIND PER RAGGRUPPARE DUPLICATI
# ==============================================================================
# Raggruppa codici che si riferiscono alla stessa struttura.

mapping_duplicati <- tibble(
  codice_errato = integer(),
  codice_corretto = integer(),
  nome_struttura = character(),
  regione_cod = integer()
)

if (nrow(coppie_da_unificare) > 0) {
  tutti_codici <- unique(c(coppie_da_unificare$codice_1, coppie_da_unificare$codice_2))
  parent <- setNames(as.list(tutti_codici), as.character(tutti_codici))
  
  for (i in 1:nrow(coppie_da_unificare)) {
    parent <- union_groups(
      coppie_da_unificare$codice_1[i],
      coppie_da_unificare$codice_2[i],
      parent
    )
  }
  
  gruppi <- tibble(codice = tutti_codici) %>%
    rowwise() %>%
    mutate(codice_corretto = find_root(codice, parent)) %>%
    ungroup()
  
  mapping_duplicati <- gruppi %>%
    filter(codice != codice_corretto) %>%
    rename(codice_errato = codice) %>%
    left_join(
      anagrafica %>% select(codice, namehosp, regione_cod),
      by = c("codice_corretto" = "codice")
    ) %>%
    rename(nome_struttura = namehosp)
}

# ==============================================================================
# STEP 5: PREPARAZIONE DATI PER MERGE
# ==============================================================================
# Per ogni file, estrae le colonne metriche e le rinomina con suffisso _XX.

dati_puliti <- list()

for (file_name in names(dati_grezzi)) {
  df <- dati_grezzi[[file_name]]
  num_ind <- str_extract(file_name, "\\d+")
  suffisso_file <- paste0("_ind", num_ind)
  suffisso_nuovo <- paste0("_", num_ind)
  
  # Colonne chiave
  cols_chiave <- c("struttura_id", "codice", "anno")
  
  # Identifica colonne metriche presenti
  metriche_presenti <- paste0(COLS_METRICHE, suffisso_file)
  metriche_presenti <- metriche_presenti[metriche_presenti %in% names(df)]
  
  # Seleziona colonne
  df_clean <- df %>%
    select(all_of(cols_chiave), all_of(metriche_presenti)) %>%
    mutate(
      codice = as.integer(codice),
      regione_cod = estrai_regione(codice)
    )
  
  # Applica mapping duplicati
  if (nrow(mapping_duplicati) > 0) {
    df_clean <- df_clean %>%
      left_join(
        mapping_duplicati %>% select(codice_errato, codice_corretto),
        by = c("codice" = "codice_errato")
      ) %>%
      mutate(codice = coalesce(codice_corretto, codice)) %>%
      select(-codice_corretto)
  }
  
  # Pulisci valori missing (666 = dato mancante nei dati PNE)
  df_clean <- df_clean %>%
    mutate(across(where(is.numeric), ~ifelse(. == 666, NA_real_, .))) %>%
    mutate(across(where(is.character), ~ifelse(. %in% c(".", "666"), NA_character_, .)))
  
  # Rinomina colonne: _indXX -> _XX
  names(df_clean) <- str_replace_all(names(df_clean), suffisso_file, suffisso_nuovo)
  
  dati_puliti[[file_name]] <- df_clean
}

# ==============================================================================
# STEP 6: MERGE WIDE
# ==============================================================================
# Unisce tutti i dataset in un unico dataframe wide.

chiavi_merge <- c("struttura_id", "codice", "anno", "regione_cod")

# Merge progressivo
data_wide <- dati_puliti[[1]]
for (i in 2:length(dati_puliti)) {
  data_wide <- full_join(data_wide, dati_puliti[[i]], by = chiavi_merge)
}

# Aggiungi anagrafica (namehosp, type_id, tipologia, pubblico_privato)
data_wide <- data_wide %>%
  left_join(anagrafica %>% select(codice, namehosp, type_id, tipologia, pubblico_privato), by = "codice")

# Aggiungi nomi regioni
data_wide <- data_wide %>%
  left_join(regioni, by = "regione_cod")

# Riordina colonne: prima identificativi, poi metriche
cols_id <- c("struttura_id", "codice", "namehosp", "regione_cod",
             "regione_nome", "regione_sigla", "type_id", "tipologia", 
             "pubblico_privato", "anno")
cols_altre <- setdiff(names(data_wide), cols_id)
data_wide <- data_wide %>%
  select(all_of(cols_id), all_of(cols_altre)) %>%
  arrange(regione_cod, codice, anno)

# ==============================================================================
# STEP 7: CREAZIONE CODEBOOK
# ==============================================================================

codebook <- tibble(
  variabile = names(data_wide),
  tipo = map_chr(data_wide, ~class(.)[1]),
  n_validi = map_int(data_wide, ~sum(!is.na(.))),
  n_missing = map_int(data_wide, ~sum(is.na(.))),
  pct_missing = round(map_dbl(data_wide, ~sum(is.na(.)) / length(.) * 100), 1)
)

# ==============================================================================
# STEP 8: SALVATAGGIO OUTPUT
# ==============================================================================

setwd("..")   # outputs are written next to the downloads folder

save(data_wide, file="data_indicatori_wide.RDATA")
write_csv(data_wide, "data_indicatori_wide.csv", na = "")
write_csv(codebook, "codebook_wide.csv")
write_csv(mapping_duplicati, "mapping_duplicati.csv")

# Salva coppie non unificate (stesso nome, comune diverso) per revisione manuale
if (nrow(coppie_simili) > 0) {
  coppie_non_unificate <- coppie_simili %>% filter(stesso_comune == FALSE)
  if (nrow(coppie_non_unificate) > 0) {
    write_csv(coppie_non_unificate, "coppie_stesso_nome_comune_diverso.csv")
  }
}

# ==============================================================================
# RIEPILOGO
# ==============================================================================

riepilogo <- list(
  n_righe = nrow(data_wide),
  n_colonne = ncol(data_wide),
  n_strutture = n_distinct(data_wide$codice),
  n_regioni = n_distinct(data_wide$regione_cod),
  anni = sort(unique(data_wide$anno)),
  n_indicatori = length(FILE_INDICATORI),
  n_duplicati_corretti = nrow(mapping_duplicati)
)

riepilogo
