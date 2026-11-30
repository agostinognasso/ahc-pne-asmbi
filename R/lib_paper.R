# =============================================================================
# analysis_rev1 — funzioni comuni per il manoscritto (step 70, 71, 72)
# =============================================================================
# Percorsi, lettura degli output e formati dei numeri in inglese. Aggiunto il
# 30/09/2026.
# =============================================================================

if (!exists("OUT")) source("R/00_setup.R")
suppressPackageStartupMessages(library(data.table))

PAPER <- "manuscript"   # tables, figures and numbers of the paper are written to manuscript/auto
AUTO  <- file.path(PAPER, "auto")
for (d in c("tabs", "figs")) dir.create(file.path(AUTO, d), recursive = TRUE, showWarnings = FALSE)
P1 <- file.path(OUT, "wp1"); P2 <- file.path(OUT, "wp2"); P2C <- file.path(P2, "composite")
PM <- file.path(OUT, "mlm"); P3 <- file.path(OUT, "wp3"); P4 <- file.path(OUT, "wp4")

rd <- function(...) {
  f <- file.path(...)
  if (!file.exists(f)) stop("Manca ", f, ": eseguire prima RUN.R")
  fread(f, encoding = "UTF-8")
}
# una sola riga, con condizioni sui valori (NA non corrisponde mai)
row1 <- function(D, ...) {
  cond <- list(...); k <- rep(TRUE, nrow(D))
  for (v in names(cond)) k <- k & !is.na(D[[v]]) & D[[v]] == cond[[v]]
  if (sum(k) != 1) stop("Attesa una riga, trovate ", sum(k), ": ", paste(names(cond), cond, collapse = ", "))
  D[k]
}

# Formati: meno tipografico, migliaia con la virgola, p a 2 o 3 cifre
num <- function(x, d = 3) {
  x <- round(x, d); x[x == 0] <- 0
  sub("^-", "\\\\ensuremath{-}", formatC(x, format = "f", digits = d))
}
sgn <- function(x, d = 3) paste0(ifelse(round(x, d) > 0, "+", ""), num(x, d))
ci  <- function(lo, hi, d = 3) paste(num(lo, d), "to", num(hi, d))
cib <- function(lo, hi, d = 3) paste0("[", num(lo, d), ", ", num(hi, d), "]")   # tra parentesi, per le tabelle
pv  <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "\\ensuremath{<}0.001",
                          ifelse(p < 0.1, formatC(p, format = "f", digits = 3), formatC(p, format = "f", digits = 2))))
int <- function(n) ifelse(is.na(n), "", formatC(round(n), format = "d", big.mark = "{,}"))
pct <- function(x, d = 0) paste0(formatC(100 * x, format = "f", digits = d), "\\%")
mdd <- function(se, G) (qt(0.975, G - 1) + qt(0.80, G - 1)) * se   # potenza 80%, alfa 5%, t con G - 1 gdl

# Tabella LaTeX (booktabs): intestazione, righe gia' formattate, gruppi opzionali
tex_tabular <- function(file, align, header, rows, groups = NULL, note = NULL) {
  body <- apply(rows, 1, function(r) paste0(paste(r, collapse = " & "), " \\\\"))
  if (!is.null(groups)) {   # groups: vettore lungo quanto le righe, titolo del gruppo o NA
    out <- character(0); ng <- ncol(rows)
    for (i in seq_along(body)) {
      if (!is.na(groups[i])) {
        if (length(out)) out <- c(out, "\\addlinespace")
        out <- c(out, sprintf("\\multicolumn{%d}{@{}l}{\\textit{%s}} \\\\", ng, groups[i]))
      }
      out <- c(out, body[i])
    }
    body <- out
  }
  tex <- c("% Generato da analysis_rev1/R/71_paper_tables.R: non modificare a mano.",
           sprintf("\\begin{tabular}{%s}", align), "\\toprule", header, "\\midrule", body, "\\bottomrule",
           "\\end{tabular}", note)
  writeLines(tex, file.path(AUTO, "tabs", file), useBytes = TRUE)
}

# Etichette in inglese
DOMAIN_EN <- c(Cardiovascular = "Cardiovascular", Cerebrovascular = "Cerebrovascular", Digestive = "Digestive",
               Musculoskeletal = "Musculoskeletal", Oncology = "Oncology", Perinatal = "Perinatal",
               Respiratory = "Respiratory", Urogenital = "Urogenital")
TYPE_EN <- c(esito = "Outcome", processo = "Process")
IND_EN <- c(
  "15" = "Heart failure: 30-day mortality", "201" = "Heart failure: 30-day readmissions",
  "34" = "Heart valve repair or replacement: 30-day mortality",
  "55" = "Unruptured abdominal aortic aneurysm repair: 30-day mortality",
  "95" = "STEMI: 30-day mortality", "620" = "Acute myocardial infarction: 30-day mortality",
  "621" = "Coronary angioplasty (PTCA)", "630" = "Isolated coronary artery bypass graft: 30-day mortality",
  "409" = "Pulmonary embolism: 30-day mortality", "410" = "Pulmonary embolism: 30-day readmissions",
  "513" = "Lower-limb arterial disease, stage III--IV: amputation within 6 months",
  "514" = "Lower-limb arterial disease, stage III--IV: revascularisation within 6 months",
  "515" = "Lower-limb arterial disease, stage III--IV: 6-month mortality",
  "18" = "Ischaemic stroke: 30-day mortality", "19" = "Ischaemic stroke: 30-day readmissions",
  "28" = "Laparoscopic cholecystectomy, inpatient: 30-day complications",
  "29" = "Laparoscopic cholecystectomy, inpatient: reoperation within 30 days",
  "202" = "Laparoscopic cholecystectomy in day or one-day surgery",
  "302" = "Laparoscopic cholecystectomy: post-operative stay under 3 days",
  "38" = "Hip fracture: 30-day mortality", "640" = "Hip fracture: surgery within 48 hours of arrival",
  "66" = "Hip replacement: 30-day readmissions", "69" = "Knee replacement: 30-day readmissions",
  "79" = "Shoulder replacement: 30-day readmissions",
  "63" = "Lung cancer surgery: 30-day mortality", "82" = "Stomach cancer surgery: 30-day mortality",
  "83" = "Colon cancer surgery: 30-day mortality", "84" = "Rectal cancer surgery: 30-day mortality",
  "205" = "Prostate cancer surgery: 30-day readmissions", "306" = "Kidney cancer surgery: 30-day mortality",
  "310" = "Liver cancer surgery: 30-day mortality",
  "601" = "Brain tumour surgery (craniotomy): 30-day mortality",
  "606" = "Mastectomy for invasive breast cancer: reconstruction or expander at index admission",
  "612" = "Breast-conserving surgery for breast cancer: re-excision within 90 days",
  "727" = "Pancreatic cancer resection: 90-day mortality",
  "37" = "Primary caesarean section", "204" = "Vaginal delivery: readmission during the puerperium",
  "318" = "Caesarean delivery: readmission during the puerperium",
  "21" = "COPD exacerbation: 30-day mortality", "22" = "COPD exacerbation: 30-day readmissions",
  "602" = "Chronic kidney disease: 30-day mortality")
