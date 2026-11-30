# =============================================================================
# analysis_rev1 — Manoscritto, step 72: figure
# =============================================================================
# Scrive in manuscript/auto/figs/ le figure del manoscritto,
# in inglese e per la stampa: fondo bianco, una sola tinta per serie, griglia
# leggera, testo in inchiostro neutro; la seconda serie (prima/dopo) si distingue
# anche per la forma del punto. Legge solo file di outputs/. Aggiunto il 30/09/2026.
# =============================================================================

source("R/lib_paper.R")
suppressPackageStartupMessages(library(ggplot2))

VIZ <- c(serie = "#2a78d6", neutro = "#898781", primario = "#0b0b0b", secondario = "#52514e",
         griglia = "#e1e0d9", asse = "#c3c2b7", fascia = "#f1f0ec", fondo = "#ffffff")
theme_paper <- theme_minimal(base_size = 9) +
  theme(plot.background = element_rect(fill = VIZ[["fondo"]], colour = NA),
        panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
        panel.grid.major.x = element_line(colour = VIZ[["griglia"]], linewidth = 0.3),
        axis.text = element_text(colour = VIZ[["secondario"]]), axis.title = element_text(colour = VIZ[["secondario"]]),
        strip.text = element_text(colour = VIZ[["primario"]], face = "bold", hjust = 0),
        legend.text = element_text(colour = VIZ[["secondario"]]), legend.title = element_blank(),
        plot.margin = margin(4, 8, 4, 4))
minus <- function(x) gsub("-", "−", x, fixed = TRUE)
lab_num <- function(x) minus(format(round(x, 3), trim = TRUE, drop0trailing = TRUE, scientific = FALSE))
save_fig <- function(p, file, w, h) {
  ggsave(file.path(AUTO, "figs", file), p, width = w, height = h,
         device = if (capabilities("cairo")) cairo_pdf else "pdf")
}
pt  <- function(...) geom_point(shape = 21, size = 2.1, stroke = 0.6, fill = VIZ[["serie"]], colour = VIZ[["fondo"]], ...)
rng <- function(...) geom_linerange(colour = VIZ[["serie"]], linewidth = 0.55, ...)
zero_v <- geom_vline(xintercept = 0, colour = VIZ[["asse"]], linewidth = 0.4)

# -----------------------------------------------------------------------------
# Figura 1 — la differenza nei 16 disegni (stimatore composito comune)
# -----------------------------------------------------------------------------
de <- rd(P2, "design_effects.csv")
DES_SHORT <- c(D01 = "Main design (M2)", D02 = "Region only, all controls", D03 = "Region and beds (M1)",
               D04 = "M3: + high specialty, ICU, emergency level", D16 = "M3 with exact emergency level",
               D05 = "Nearest neighbour with replacement", D06 = "Optimal full matching", D07 = "Coarsened exact matching",
               D08 = "Entropy balancing", D09 = "Genetic matching (QQ criterion)", D10 = "Caliper 0.25 SD",
               D11 = "No caliper", D12 = "Macro-area fallback", D13 = "Entropy balancing, all AHCs",
               D14 = "Pool with academic controls", D15 = "Pool without university staff")
GR <- c(principale = "Main", covariate = "Covariates", metodo = "Method", supporto = "Support", pool = "Pool")
stopifnot(setequal(unique(de$id), names(DES_SHORT)))
f1 <- as.data.frame(de) |>
  transform(lab = factor(DES_SHORT[id], levels = rev(DES_SHORT[unique(de$id)])),
            gr = factor(GR[gruppo], levels = GR),
            panel = factor(ifelse(indicatori == "tutti", "All indicators", "Outcome indicators"),
                           levels = c("All indicators", "Outcome indicators")))
p1 <- ggplot(f1, aes(x = delta, y = lab)) + zero_v +
  rng(aes(xmin = ci_lo, xmax = ci_hi)) + pt() +
  facet_grid(gr ~ panel, scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = lab_num, breaks = seq(-0.3, 0.3, 0.1)) +
  labs(x = "AHC − control difference (SD), 95% CI", y = NULL) +
  theme_paper + theme(strip.text.y = element_text(angle = 0, hjust = 0), panel.spacing.x = unit(10, "pt"))
save_fig(p1, "fig_designs.pdf", 6.6, 4.6)

# -----------------------------------------------------------------------------
# Figura 2 — profilo per anno del modello
# -----------------------------------------------------------------------------
yrs <- rd(PM, "mlm_years.csv")
p2 <- ggplot(yrs, aes(x = anno, y = stima)) +
  annotate("rect", xmin = 2019.5, xmax = 2021.5, ymin = -Inf, ymax = Inf, fill = VIZ[["fascia"]]) +
  annotate("text", x = 2020.5, y = max(yrs$ci_hi) + 0.02, label = "COVID-19", size = 2.7, colour = VIZ[["secondario"]]) +
  geom_hline(yintercept = 0, colour = VIZ[["asse"]], linewidth = 0.4) +
  geom_linerange(aes(ymin = ci_lo, ymax = ci_hi), colour = VIZ[["serie"]], linewidth = 0.55) +
  geom_line(colour = VIZ[["serie"]], linewidth = 0.5, lineend = "round") +
  pt() +
  scale_x_continuous(breaks = 2015:2024) + scale_y_continuous(labels = lab_num) +
  labs(x = NULL, y = "AHC − control difference (SD)") +
  theme_paper + theme(panel.grid.major.x = element_blank(),
                      panel.grid.major.y = element_line(colour = VIZ[["griglia"]], linewidth = 0.3))
save_fig(p2, "fig_years.pdf", 6.2, 3.0)

# -----------------------------------------------------------------------------
# Figura 3 — differenza prevista per percentile di specializzazione della ricerca
# -----------------------------------------------------------------------------
pr <- rd(P4, "wp4_predicted.csv")[riga == "differenza prevista"]
mark <- pr[percentile %in% c(10, 50, 90)]
mark[, lab := minus(sprintf("%dth: %+.3f", percentile, stima))]
p3 <- ggplot(pr, aes(x = percentile, y = stima)) +
  geom_hline(yintercept = 0, colour = VIZ[["asse"]], linewidth = 0.4) +
  geom_ribbon(aes(ymin = ci_lo, ymax = ci_hi), fill = VIZ[["serie"]], alpha = 0.1) +
  geom_line(colour = VIZ[["serie"]], linewidth = 0.55, lineend = "round") +
  pt(data = mark) +
  geom_text(data = mark, aes(label = lab), colour = VIZ[["secondario"]], size = 2.6, vjust = -1.1) +
  scale_x_continuous(breaks = c(5, 10, 25, 50, 75, 90, 95), labels = function(x) paste0(x, "th")) +
  scale_y_continuous(labels = lab_num) +
  labs(x = "Percentile of the AHC's research specialisation in the indicator's clinical area (2010–14)",
       y = "Predicted AHC − control difference (SD)") +
  theme_paper + theme(panel.grid.major.x = element_blank(),
                      panel.grid.major.y = element_line(colour = VIZ[["griglia"]], linewidth = 0.3))
save_fig(p3, "fig_pert_pred.pdf", 6.2, 3.2)

# -----------------------------------------------------------------------------
# Figura A1 — bilanciamento del disegno principale (SMD prima e dopo)
# -----------------------------------------------------------------------------
bal <- rd(P2, "balance_main.csv")
COV_SHORT <- c(log_beds = "Beds (log)", log_wards = "Wards (log)", share_day = "Day-care share of beds",
               k_pne = "Applicable PNE indicators", log_vol_pne = "PNE volume (log)",
               n_alta_spec = "High-specialty disciplines*", share_icu = "Intensive-care share*", dea = "Emergency level*")
bl <- rbind(data.frame(cov = bal$covariata, smd = bal$smd_prima, fase = "Before matching"),
            data.frame(cov = bal$covariata, smd = bal$smd_dopo, fase = "After matching"))
bl$lab <- factor(COV_SHORT[bl$cov], levels = rev(COV_SHORT))
bl$fase <- factor(bl$fase, levels = c("Before matching", "After matching"))
pA1 <- ggplot(bl, aes(x = smd, y = lab, shape = fase, fill = fase)) +
  zero_v + geom_vline(xintercept = c(-0.1, 0.1), colour = VIZ[["griglia"]], linewidth = 0.4) +
  geom_point(size = 2.2, stroke = 0.7, colour = VIZ[["serie"]]) +
  scale_shape_manual(values = c(21, 21)) +
  scale_fill_manual(values = c("Before matching" = VIZ[["fondo"]], "After matching" = VIZ[["serie"]])) +
  scale_x_continuous(labels = lab_num) +
  labs(x = "Standardised mean difference (AHC − control)", y = NULL,
       caption = "* Not in the matching distance. Hollow: all AHCs and pool controls; filled: matched pairs.") +
  theme_paper + theme(legend.position = "top", plot.caption = element_text(colour = VIZ[["secondario"]], hjust = 0, size = 7))
save_fig(pA1, "fig_balance.pdf", 5.6, 3.0)

# -----------------------------------------------------------------------------
# Figura A2 — moderazione: famiglia di test, sensibilita', lati e placebo
# -----------------------------------------------------------------------------
m4 <- rd(P4, "wp4_models.csv")
ROWS <- data.frame(stringsAsFactors = FALSE, rbind(
  c("M1", "S_z", "Primary", "Specialisation, 2010–14"),
  c("M1e", "S_z", "Secondary", "Outcome indicators only"), c("M1v", "S_z", "Secondary", "Net of relative volume"),
  c("M1q", "Q_z", "Secondary", "Research quality (citation percentile)"),
  # fuori famiglia: stessa qualita' misurata con log(1 + FWCI); e' un coefficiente gamma_Q, non gamma_S
  c("M1f", "Q_fwci_z", "Secondary", "Research quality, log(1 + FWCI) (alternative)"),
  c("M2", "WL_scarto_z", "Secondary", "Change in the t−3..t−1 window"),
  c("X_mesh", "S_mesh_z", "Measure", "MeSH channel only"), c("X_tit", "S_titolo_z", "Measure", "Title channel only"),
  c("X_raw", "S_raw_z", "Measure", "No shrinkage"), c("X_win", "S_w", "Measure", "Truncated at ±3 SD"),
  c("X_ter", "T3", "Measure", "Top vs bottom tertile (per SD)"), c("X_prec", "S_z", "Measure", "Without areas with title precision < 0.8"),
  c("X_0514", "S_0514_z", "Period", "Baseline 2005–14"), c("X_1524", "S_1524_z", "Period", "Contemporaneous 2015–24"),
  c("X_media", "WL_media_z", "Period", "Mean of the t−3..t−1 windows"),
  c("X_noVS", "S_z", "Sample and model", "Without the two AHCs with < 100 articles in 2010–14"),
  c("X_rel", "S_z", "Sample and model", "Units with data weight ≥ 0.5"), c("X_ext", "S_z", "Sample and model", "All common cells (30 pairs)"),
  c("X_sep", "S_sep_z", "Sample and model", "Joint-replacement areas separate"), c("X_unw", "S_z", "Sample and model", "Unweighted"),
  c("M3a", "S_z", "Sides and placebos", "AHC side alone"), c("M3c", "S_z", "Sides and placebos", "Control side alone (placebo)"),
  c("M2b", "WLb_scarto_z", "Sides and placebos", "Change in the past window, 2015–21"),
  c("M2f", "WF_scarto_z", "Sides and placebos", "Change in the future window, 2015–21 (placebo)")))
names(ROWS) <- c("id", "termine", "gruppo", "lab")
fr <- merge(ROWS, as.data.frame(m4)[, c("id", "termine", "stima", "se", "per_ds", "coppie")], by = c("id", "termine"), sort = FALSE)
stopifnot(nrow(fr) == nrow(ROWS))
fr <- fr[match(paste(ROWS$id, ROWS$termine), paste(fr$id, fr$termine)), ]
fr$scala <- ifelse(fr$id == "X_ter", fr$stima / fr$per_ds, 1)
fr$est <- fr$per_ds
fr$lo <- fr$per_ds - qt(0.975, fr$coppie - 1) * fr$se / fr$scala
fr$hi <- fr$per_ds + qt(0.975, fr$coppie - 1) * fr$se / fr$scala
fr$lab <- factor(fr$lab, levels = rev(ROWS$lab))
fr$gruppo <- factor(fr$gruppo, levels = unique(ROWS$gruppo))
pA2 <- ggplot(fr, aes(x = est, y = lab)) + zero_v +
  rng(aes(xmin = lo, xmax = hi)) + pt() +
  facet_grid(gruppo ~ ., scales = "free_y", space = "free_y") +
  scale_x_continuous(labels = lab_num) +
  labs(x = "Coefficient per SD of the moderator, 95% CI", y = NULL) +
  theme_paper + theme(strip.text.y = element_text(angle = 0, hjust = 0))
save_fig(pA2, "fig_pert_forest.pdf", 6.4, 5.8)

cat("Step 72: figure scritte in", file.path(AUTO, "figs"), "\n")
