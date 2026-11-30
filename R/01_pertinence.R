# =============================================================================
# analysis_rev1 — Step 1: Pertinence score
# =============================================================================
# Obiettivo: per ogni (AHC, anno, indicatore PNE) calcolare un "pertinence score"
# che misura la quota di ricerca scientifica pertinente all'indicatore clinico,
# tramite matching su MeSH terms, concetti OpenAlex, topic primari, RCDC.
#
# Output: outputs/pertinence_scores.csv
# =============================================================================

suppressPackageStartupMessages({
  library(readxl); library(dplyr); library(tidyr)
  library(stringr); library(purrr)
})

# Percorsi (RAW, OUT, F_*) definiti in R/00_setup.R

# -----------------------------------------------------------------------------
# 1. Mapping indicatore PNE -> termini di ricerca (multi-field)
# -----------------------------------------------------------------------------
indicator_map <- tribble(
  ~cod,  ~ambito,            ~mesh_terms,                                 ~concept_l1,              ~concept_l2,              ~rcdc_terms,                      ~topic_keywords,
  621L,  "Cardiovascolare",  "ANGIOPLASTY|CORONARY INTERVENTION|PTCA",    "CARDIOLOGY",             "ANGIOPLASTY",            "CARDIOVASCULAR|HEART DISEASE",   "coronary|angioplasty|ptca|stent",
  620L,  "Cardiovascolare",  "MYOCARDIAL INFARCTION",                     "CARDIOLOGY",             "MYOCARDIAL INFARCTION",  "CARDIOVASCULAR|HEART DISEASE",   "myocardial infarction|AMI|acute MI",
  15L,   "Cardiovascolare",  "HEART FAILURE",                             "CARDIOLOGY",             "HEART FAILURE",          "CARDIOVASCULAR|HEART DISEASE",   "heart failure|cardiac failure",
  201L,  "Cardiovascolare",  "HEART FAILURE",                             "CARDIOLOGY",             "HEART FAILURE",          "CARDIOVASCULAR|HEART DISEASE",   "heart failure|cardiac failure",
  515L,  "Cardiovascolare",  "PERIPHERAL ARTERIAL|ISCHEMIA",              "CARDIOLOGY",             "ISCHEMIA",               "CARDIOVASCULAR|VASCULAR",        "peripheral arterial|critical limb ischemia",
  513L,  "Cardiovascolare",  "PERIPHERAL ARTERIAL|ISCHEMIA",              "CARDIOLOGY",             "ISCHEMIA",               "CARDIOVASCULAR|VASCULAR",        "peripheral arterial|critical limb ischemia",
  514L,  "Cardiovascolare",  "PERIPHERAL ARTERIAL|ISCHEMIA",              "CARDIOLOGY",             "ISCHEMIA",               "CARDIOVASCULAR|VASCULAR",        "peripheral arterial|critical limb ischemia",
  630L,  "Cardiovascolare",  "CORONARY ARTERY BYPASS",                    "CARDIOLOGY",             "CORONARY ARTERY BYPASS", "CARDIOVASCULAR|HEART DISEASE",   "coronary bypass|CABG|cardiac surgery",
  409L,  "Cardiovascolare",  "PULMONARY EMBOLISM",                        "CARDIOLOGY",             "THROMBOSIS",             "CARDIOVASCULAR|BLOOD CLOTS",     "pulmonary embolism|venous thromboembolism",
  410L,  "Cardiovascolare",  "PULMONARY EMBOLISM",                        "CARDIOLOGY",             "THROMBOSIS",             "CARDIOVASCULAR|BLOOD CLOTS",     "pulmonary embolism|venous thromboembolism",
  95L,   "Cardiovascolare",  "ST ELEVATION MYOCARDIAL|STEMI",             "CARDIOLOGY",             "MYOCARDIAL INFARCTION",  "CARDIOVASCULAR|HEART DISEASE",   "STEMI|ST elevation myocardial|primary PCI",
  55L,   "Cardiovascolare",  "AORTIC ANEURYSM",                           "CARDIOLOGY",             "AORTIC ANEURYSM",        "CARDIOVASCULAR|VASCULAR",        "aortic aneurysm|AAA|EVAR",
  34L,   "Cardiovascolare",  "HEART VALVE",                               "CARDIOLOGY",             "HEART VALVE",            "CARDIOVASCULAR|HEART DISEASE",   "heart valve|TAVR|TAVI",
  18L,   "Cerebrovascolare", "STROKE|CEREBRAL INFARCTION|BRAIN ISCHEMIA", "INTERNAL MEDICINE",      "STROKE",                 "STROKE|BRAIN DISEASE",           "ischemic stroke|cerebral infarction",
  19L,   "Cerebrovascolare", "STROKE|CEREBRAL INFARCTION|BRAIN ISCHEMIA", "INTERNAL MEDICINE",      "STROKE",                 "STROKE|BRAIN DISEASE",           "ischemic stroke|cerebral infarction",
  229L,  "Digerente",        "CHOLECYSTECTOMY|CHOLELITHIASIS",            "GASTROENTEROLOGY",       "CHOLECYSTECTOMY",        "DIGESTIVE DISEASES",             "cholecystectomy|gallstone",
  202L,  "Digerente",        "CHOLECYSTECTOMY",                           "GASTROENTEROLOGY",       "CHOLECYSTECTOMY",        "DIGESTIVE DISEASES",             "cholecystectomy|laparoscopic",
  998L,  "Digerente",        "CHOLECYSTECTOMY",                           "GASTROENTEROLOGY",       "CHOLECYSTECTOMY",        "DIGESTIVE DISEASES",             "cholecystectomy",
  28L,   "Digerente",        "CHOLECYSTECTOMY",                           "GASTROENTEROLOGY",       "CHOLECYSTECTOMY",        "DIGESTIVE DISEASES",             "cholecystectomy|bile duct",
  29L,   "Digerente",        "CHOLECYSTECTOMY",                           "GASTROENTEROLOGY",       "CHOLECYSTECTOMY",        "DIGESTIVE DISEASES",             "cholecystectomy|ERCP",
  302L,  "Digerente",        "CHOLECYSTECTOMY",                           "GASTROENTEROLOGY",       "CHOLECYSTECTOMY",        "DIGESTIVE DISEASES",             "cholecystectomy",
  65L,   "Muscoloscheletrico","ARTHROSCOPY|KNEE",                         "ORTHOPEDICS",            "ARTHROSCOPY",            "MUSCULOSKELETAL",                "knee arthroscopy|meniscectomy",
  38L,   "Muscoloscheletrico","HIP FRACTURES|FEMORAL NECK",               "ORTHOPEDICS",            "HIP FRACTURES",          "MUSCULOSKELETAL",                "hip fracture|femoral neck",
  640L,  "Muscoloscheletrico","HIP FRACTURES|FEMORAL NECK",               "ORTHOPEDICS",            "HIP FRACTURES",          "MUSCULOSKELETAL",                "hip fracture|femoral neck",
  68L,   "Muscoloscheletrico","TIBIAL FRACTURES|FIBULA",                  "ORTHOPEDICS",            "TIBIAL FRACTURES",       "MUSCULOSKELETAL",                "tibial fracture|fibula fracture",
  66L,   "Muscoloscheletrico","ARTHROPLASTY|HIP PROSTHESIS",              "ORTHOPEDICS",            "ARTHROPLASTY",           "MUSCULOSKELETAL",                "hip arthroplasty|hip replacement",
  69L,   "Muscoloscheletrico","ARTHROPLASTY|KNEE",                        "ORTHOPEDICS",            "ARTHROPLASTY",           "MUSCULOSKELETAL",                "knee arthroplasty|knee replacement",
  79L,   "Muscoloscheletrico","ARTHROPLASTY|SHOULDER",                    "ORTHOPEDICS",            "ARTHROPLASTY",           "MUSCULOSKELETAL",                "shoulder arthroplasty|shoulder replacement",
  601L,  "Oncologia",        "BRAIN NEOPLASMS|GLIOMA|CRANIOTOMY",         "ONCOLOGY",               "BRAIN NEOPLASMS",        "CANCER|BRAIN CANCER",            "brain tumor|glioma|craniotomy",
  63L,   "Oncologia",        "LUNG NEOPLASMS|LUNG CANCER",                "ONCOLOGY",               "LUNG NEOPLASMS",         "CANCER|LUNG CANCER",             "lung cancer|pulmonary resection",
  82L,   "Oncologia",        "STOMACH NEOPLASMS|GASTRIC CANCER",          "ONCOLOGY",               "STOMACH NEOPLASMS",      "CANCER|GASTRIC CANCER",          "gastric cancer|gastrectomy",
  83L,   "Oncologia",        "COLONIC NEOPLASMS|COLORECTAL",              "ONCOLOGY",               "COLORECTAL NEOPLASMS",   "CANCER|COLORECTAL CANCER",       "colon cancer|colectomy",
  84L,   "Oncologia",        "RECTAL NEOPLASMS|COLORECTAL",               "ONCOLOGY",               "COLORECTAL NEOPLASMS",   "CANCER|COLORECTAL CANCER",       "rectal cancer|proctectomy",
  205L,  "Oncologia",        "PROSTATIC NEOPLASMS|PROSTATE CANCER",       "ONCOLOGY",               "PROSTATIC NEOPLASMS",    "CANCER|PROSTATE CANCER",         "prostate cancer|prostatectomy",
  306L,  "Oncologia",        "KIDNEY NEOPLASMS|RENAL CELL CARCINOMA",     "ONCOLOGY",               "KIDNEY NEOPLASMS",       "CANCER|KIDNEY CANCER",           "kidney cancer|nephrectomy",
  310L,  "Oncologia",        "LIVER NEOPLASMS|HEPATOCELLULAR",            "ONCOLOGY",               "LIVER NEOPLASMS",        "CANCER|LIVER CANCER",            "liver cancer|hepatectomy",
  556L,  "Oncologia",        "BREAST NEOPLASMS|BREAST CANCER",            "ONCOLOGY",               "BREAST NEOPLASMS",       "CANCER|BREAST CANCER",           "breast cancer|mastectomy",
  605L,  "Oncologia",        "BREAST NEOPLASMS|BREAST CANCER",            "ONCOLOGY",               "BREAST NEOPLASMS",       "CANCER|BREAST CANCER",           "breast cancer|breast-conserving",
  606L,  "Oncologia",        "BREAST NEOPLASMS|BREAST CANCER",            "ONCOLOGY",               "BREAST NEOPLASMS",       "CANCER|BREAST CANCER",           "breast cancer|mastectomy",
  612L,  "Oncologia",        "BREAST NEOPLASMS|BREAST CANCER",            "ONCOLOGY",               "BREAST NEOPLASMS",       "CANCER|BREAST CANCER",           "breast cancer|lumpectomy",
  652L,  "Oncologia",        "PROSTATIC NEOPLASMS|PROSTATE CANCER",       "ONCOLOGY",               "PROSTATIC NEOPLASMS",    "CANCER|PROSTATE CANCER",         "prostate cancer|prostatectomy",
  661L,  "Oncologia",        "BREAST NEOPLASMS|BREAST CANCER",            "ONCOLOGY",               "BREAST NEOPLASMS",       "CANCER|BREAST CANCER",           "breast cancer|mastectomy",
  727L,  "Oncologia",        "PANCREATIC NEOPLASMS|PANCREATIC CANCER",    "ONCOLOGY",               "PANCREATIC NEOPLASMS",   "CANCER|PANCREATIC CANCER",       "pancreatic cancer|Whipple",
  324L,  "Pediatria",        "APPENDECTOMY|APPENDICITIS",                 "PEDIATRICS",             "APPENDICITIS",           "PEDIATRIC DISEASE",              "laparoscopic appendectomy",
  325L,  "Pediatria",        "APPENDECTOMY|APPENDICITIS",                 "PEDIATRICS",             "APPENDICITIS",           "PEDIATRIC DISEASE",              "appendectomy|pediatric",
  37L,   "Perinatale",       "CESAREAN SECTION",                          "OBSTETRICS AND GYNECOLOGY","CESAREAN SECTION",     "REPRODUCTIVE HEALTH|MATERNAL",   "cesarean section|C-section",
  204L,  "Perinatale",       "DELIVERY, OBSTETRIC|PARTURITION",           "OBSTETRICS AND GYNECOLOGY","PARTURITION",          "REPRODUCTIVE HEALTH|MATERNAL",   "vaginal delivery|obstetric",
  318L,  "Perinatale",       "CESAREAN SECTION",                          "OBSTETRICS AND GYNECOLOGY","CESAREAN SECTION",     "REPRODUCTIVE HEALTH|MATERNAL",   "cesarean section|puerperium",
  21L,   "Respiratorio",     "PULMONARY DISEASE, CHRONIC OBSTRUCTIVE|COPD","INTERNAL MEDICINE",     "PULMONARY DISEASE, CHRONIC OBSTRUCTIVE","LUNG DISEASE|CHRONIC OBSTRUCTIVE","COPD|chronic obstructive pulmonary",
  22L,   "Respiratorio",     "PULMONARY DISEASE, CHRONIC OBSTRUCTIVE|COPD","INTERNAL MEDICINE",     "PULMONARY DISEASE, CHRONIC OBSTRUCTIVE","LUNG DISEASE|CHRONIC OBSTRUCTIVE","COPD|chronic obstructive pulmonary",
  602L,  "Urogenitale",      "RENAL INSUFFICIENCY|KIDNEY FAILURE",        "UROLOGY",                "RENAL INSUFFICIENCY",    "KIDNEY DISEASE|RENAL DISEASE",   "chronic kidney disease|CKD"
)

cat("Indicatori PNE mappati:", nrow(indicator_map), "\n")

# -----------------------------------------------------------------------------
# 2. Helper functions
# -----------------------------------------------------------------------------
extract_max_freq <- function(terms_str, freqs_str, search_pattern) {
  if (is.na(terms_str) || is.na(freqs_str) || nchar(terms_str) == 0) return(0)
  terms <- str_split(terms_str, ";")[[1]]
  freqs <- suppressWarnings(as.numeric(str_split(freqs_str, ";")[[1]]))
  freqs[is.na(freqs)] <- 0
  patterns <- str_split(search_pattern, "\\|")[[1]]
  matched_freqs <- map_dbl(patterns, function(pat) {
    idx <- which(str_detect(toupper(terms), toupper(pat)))
    if (length(idx) == 0) return(0)
    max(freqs[idx], na.rm = TRUE)
  })
  max(matched_freqs)
}

count_topic_matches <- function(topics_str, keyword_pattern) {
  if (is.na(topics_str) || nchar(topics_str) == 0) return(0)
  topics   <- str_split(topics_str, ";")[[1]]
  keywords <- str_split(keyword_pattern, "\\|")[[1]]
  sum(map_lgl(topics, function(t) any(str_detect(toupper(t), toupper(keywords)))))
}

check_rcdc <- function(rcdc_str, rcdc_pattern) {
  if (is.na(rcdc_str) || nchar(rcdc_str) == 0) return(0L)
  patterns <- str_split(rcdc_pattern, "\\|")[[1]]
  as.integer(any(str_detect(toupper(rcdc_str), toupper(patterns))))
}

# -----------------------------------------------------------------------------
# 3. Carica bibliometria AHC
# -----------------------------------------------------------------------------
cat("Caricamento bibliometria AHC ...\n")
ahc <- read_excel(F_AHC) %>%
  rename(anno = PY) %>%
  filter(anno >= 2015, anno <= 2024)

cat("Righe AHC (2015-2024):", nrow(ahc), "| Strutture uniche:", length(unique(ahc$AHC)), "\n")

ahc_subset <- ahc %>%
  select(AHC, anno, nTotDoc,
         topMESH, topMESH_n,
         topConcept_L1, topFreq_L1,
         topConcept_L2, topFreq_L2,
         `topprimary_topic.display_name`,
         `top_RCDC Categories_clTrial`,
         `top_RCDC Categories_Grants`)

# -----------------------------------------------------------------------------
# 4. Calcolo pertinence score per (AHC, anno, indicatore)
# -----------------------------------------------------------------------------
compute_scores_for_indicator <- function(ahc_data, ind_row) {
  cod      <- ind_row$cod
  mesh_pat <- ind_row$mesh_terms
  l1_pat   <- ind_row$concept_l1
  l2_pat   <- if (!is.na(ind_row$concept_l2)) ind_row$concept_l2 else ""
  rcdc_pat <- ind_row$rcdc_terms
  topic_pat <- ind_row$topic_keywords

  ahc_data %>%
    mutate(
      indicatore_cod = cod,
      ambito         = ind_row$ambito,
      score_MeSH = map2_dbl(topMESH, topMESH_n, ~extract_max_freq(.x, .y, mesh_pat)) / pmax(nTotDoc, 1),
      score_L1   = map2_dbl(topConcept_L1, topFreq_L1, ~extract_max_freq(.x, .y, l1_pat)) / pmax(nTotDoc, 1),
      score_L2   = if (nchar(l2_pat) > 0)
                     map2_dbl(topConcept_L2, topFreq_L2, ~extract_max_freq(.x, .y, l2_pat)) / pmax(nTotDoc, 1)
                   else 0,
      score_topic = map_dbl(`topprimary_topic.display_name`, ~count_topic_matches(.x, topic_pat)) /
                    pmax(map_int(`topprimary_topic.display_name`, ~length(str_split(.x, ";")[[1]])), 1),
      score_RCDC_trial = map_int(`top_RCDC Categories_clTrial`, ~check_rcdc(.x, rcdc_pat)),
      score_RCDC_grant = map_int(`top_RCDC Categories_Grants`, ~check_rcdc(.x, rcdc_pat)),
      pertinence_score = pmax(score_MeSH, score_L1, score_L2, score_topic) +
                         0.05 * as.numeric(score_RCDC_trial | score_RCDC_grant)
    ) %>%
    select(AHC, anno, indicatore_cod, ambito,
           pertinence_score, score_MeSH, score_L1, score_L2,
           score_topic, score_RCDC_trial, score_RCDC_grant)
}

cat("Calcolo pertinence score ...\n")
scores_list <- map(seq_len(nrow(indicator_map)), function(i) {
  if (i %% 10 == 0) cat("  ", i, "/", nrow(indicator_map), "\n")
  compute_scores_for_indicator(ahc_subset, indicator_map[i, ])
})
pertinence <- bind_rows(scores_list)

# -----------------------------------------------------------------------------
# 5. Diagnostica
# -----------------------------------------------------------------------------
cat("\n=== DIAGNOSTICA ===\n")
cat("Righe totali:", nrow(pertinence),
    "| Strutture:", length(unique(pertinence$AHC)),
    "| Indicatori:", length(unique(pertinence$indicatore_cod)), "\n")

cat("\nDistribuzione pertinence_score:\n"); print(summary(pertinence$pertinence_score))

cat("\nScore medio per ambito:\n")
pertinence %>%
  group_by(ambito) %>%
  summarise(mean_score = round(mean(pertinence_score, na.rm=TRUE), 4),
            pct_nonzero = round(mean(pertinence_score > 0, na.rm=TRUE)*100, 1),
            .groups="drop") %>%
  arrange(desc(mean_score)) %>%
  print()

# -----------------------------------------------------------------------------
# 6. Output
# -----------------------------------------------------------------------------
write.csv(pertinence, file.path(OUT, "pertinence_scores.csv"), row.names = FALSE)
write.csv(indicator_map, file.path(OUT, "indicator_mesh_map.csv"), row.names = FALSE)

