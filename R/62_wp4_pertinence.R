# =============================================================================
# analysis_rev1 — WP4 Step 62: misura di pertinenza e moderatore
# =============================================================================
# Con la lista dei termini (data/pertinence_terms.csv) e le aree cliniche
# (data/pertinence_areas.csv):
#   - articoli pertinenti per AHC x area x anno, 2005-2024 (49 AHC);
#   - moderatore di WP4: log dell'indice di attivita' con shrinkage EB, centrato
#     entro l'AHC (lib_wp4.R), nel periodo di partenza 2010-14. Varianti per le
#     sensibilita' (solo MeSH, solo titolo, senza shrinkage, 2005-14, 2015-24);
#     finestre mobili t-3..t-1 per gli anni 2015-2024 e t+1..t+3 per il placebo
#     (2015-2021); qualita' relativa (percentile di citazione normalizzato;
#     log(1 + FWCI) come sensibilita'); peso dei dati nello shrinkage, varianza a
#     posteriori e 50 estrazioni dal posterior EB per l'incertezza della misura;
#   - profili di specializzazione dei 22 AHC principali (figura);
#   - tabella che sostituisce la Tab. 1 del paper, e confronto con gli score V5 e V4;
#   - validazione automatica: titolo contro MeSH, canali e copertura MeSH per anno.
# Nessun esito PNE: dalle celle del modello si tengono solo le chiavi (coppia,
# AHC, anno, indicatore), per sapere quali AHC e aree entrano nel modello e per
# standardizzare il moderatore sulle celle.
# Lista dei termini del 29/09/2026, congelata prima delle stime con gli esiti
# (TERMS_MD5 in lib_wp4.R): l'MD5 della lista usata si salva con gli output.
# Output (outputs/wp4): pertinence_counts.csv, pertinence_moderator.csv e .rds,
#   pertinence_windows.csv, pertinence_by_domain.csv, pertinence_by_area.csv,
#   pertinence_by_indicator.csv, pertinence_validation.csv,
#   pertinence_channels_year.csv, pertinence_profiles.pdf
# =============================================================================

source("R/lib_wp4.R")
source("R/lib_mlm.R")   # mlm_composite_cells: celle principali del modello

t_62 <- Sys.time()
arts  <- readRDS(F_OA)
terms <- fread(F_TERMS)
areas <- fread(F_AREAS)
ml    <- wp4_mesh_long(arts)
ti    <- wp4_norm(arts$TI)
hits  <- wp4_hits(arts, terms, ml, ti)
AREAS <- sort(unique(areas$area))
MD5_TERMS <- unname(tools::md5sum(F_TERMS))
if (MD5_TERMS != TERMS_MD5 || unname(tools::md5sum(F_AREAS)) != AREAS_MD5)
  warning("Lista dei termini o aree diverse da quelle congelate (TERMS_MD5, AREAS_MD5 in lib_wp4.R)")
cat("Lista dei termini:", nrow(terms), "righe,", sum(terms$incluso), "incluse, MD5", MD5_TERMS,
    "| aree:", length(AREAS), "| indicatori:", nrow(areas), "\n")
cat("Articoli:", nrow(arts), "| coppie articolo-area pertinenti:", nrow(hits),
    "| articoli pertinenti ad almeno un'area:", uniqueN(hits$row), "\n")

# Ambito PNE di ogni area (una sola per area) e nomi brevi per figure e tabelle
AMBITI <- c(Cardiovascolare = "Cardiovascular", Cerebrovascolare = "Cerebrovascular", Respiratorio = "Respiratory",
            Oncologia = "Oncology", Digerente = "Digestive", Muscoloscheletrico = "Musculoskeletal",
            Perinatale = "Perinatal", Urogenitale = "Urogenital", Pediatria = "Paediatric")
AREA_LAB <- c(SCA = "SCA e angioplastica", SCOMPENSO = "Scompenso", VALVOLE = "Valvole", EMBOLIA = "Embolia e TEV",
              ANEURISMA = "Aneurisma addominale", ARTERIOPATIA = "Arteriopatia", BYPASS = "Bypass",
              ICTUS = "Ictus", BPCO = "BPCO", TM_MAMMELLA = "Mammella", TM_POLMONE = "Polmone",
              TM_COLON = "Colon", TM_RETTO = "Retto", TM_FEGATO = "Fegato", TM_CERVELLO = "Cervello",
              TM_PROSTATA = "Prostata", TM_RENE = "Rene", TM_PANCREAS = "Pancreas", TM_STOMACO = "Stomaco",
              COLECISTI = "Colecisti", FEMORE = "Frattura di femore", PROTESI = "Protesi articolari",
              PARTO = "Parto", IRC = "IRC")
stopifnot(setequal(names(AREA_LAB), AREAS))
p5 <- fread(file.path(OUT, "pertinence_scores.csv"))[
  , .(AHC, anno, cod = as.integer(indicatore_cod), ambito, v5 = pertinence_score)]
area_amb <- unique(merge(areas[, .(cod, area)], unique(p5[, .(cod, ambito)]), by = "cod")[, .(area, ambito)])
stopifnot(!anyDuplicated(area_amb$area), setequal(area_amb$area, AREAS), all(area_amb$ambito %in% names(AMBITI)))

# -----------------------------------------------------------------------------
# 1. AHC del modello: solo le chiavi delle celle (nessun esito)
# -----------------------------------------------------------------------------
ahc_map  <- as.data.table(wp1_ahc_map())[, .(codice_ahc = codice_pne, AHC)]
cell_key <- readRDS(file.path(OUTM, "cells_d01.rds"))[, .(pid, codice_ahc, anno, cod = as.integer(cod))]
DA_k <- merge(merge(cell_key, ahc_map, by = "codice_ahc"), areas[, .(cod, area)], by = "cod")
stopifnot(nrow(DA_k) == nrow(cell_key))
DM_k <- mlm_composite_cells(DA_k)
AHC_MAIN <- sort(unique(DM_k$AHC)); AHC_EXT <- sort(unique(DA_k$AHC))
# P3: ogni AHC delle coppie ha un solo file OpenAlex (stessi codici di wp1_ahc_codes)
stopifnot(!anyDuplicated(ahc_map$AHC), !anyDuplicated(ahc_map$codice_ahc),
          all(AHC_EXT %in% arts$AHC), all(unique(DA_k$codice_ahc) %in% wp1_ahc_codes()))
cat("Celle principali:", nrow(DM_k), "in", uniqueN(DM_k$pid), "coppie,", length(AHC_MAIN), "AHC |",
    "estensione:", nrow(DA_k), "celle,", length(AHC_EXT), "AHC\n")

# -----------------------------------------------------------------------------
# 2. Conteggi per AHC x area x anno
# -----------------------------------------------------------------------------
hy <- merge(hits[, .(row, area, mesh, titolo)], arts[, .(row = .I, AHC, anno)], by = "row")
cnt_y <- CJ(AHC = sort(unique(arts$AHC)), area = AREAS, anno = OA_YEARS)
cnt_y <- merge(cnt_y, hy[, .(n = .N, n_mesh = sum(mesh), n_titolo = sum(titolo)), by = .(AHC, area, anno)],
               by = c("AHC", "area", "anno"), all.x = TRUE)
for (v in c("n", "n_mesh", "n_titolo")) set(cnt_y, which(is.na(cnt_y[[v]])), v, 0L)
cnt_y <- merge(cnt_y, arts[, .(N = .N), by = .(AHC, anno)], by = c("AHC", "anno"), all.x = TRUE)[is.na(N), N := 0L]
setcolorder(cnt_y, c("AHC", "area", "anno", "n", "n_mesh", "n_titolo", "N"))
setorder(cnt_y, AHC, area, anno)
fwrite(cnt_y, file.path(OUT4, "pertinence_counts.csv"))

# -----------------------------------------------------------------------------
# 3. Moderatore: indice di attivita' con shrinkage EB, centrato entro l'AHC
# -----------------------------------------------------------------------------
mod_window <- function(h, years) wp4_ai(wp4_counts(arts, h, years, AREAS))
ai0 <- mod_window(hits, WIN_BASE)
# P5: in ogni area gli attesi sommano agli osservati; S ha media 0 entro l'AHC
stopifnot(ai0[, abs(sum(n) - sum(E)) < 1e-8 * max(1, sum(n)), by = area]$V1,
          ai0[N > 0, abs(mean(S)) < 1e-10, by = AHC]$V1)
S_of <- function(x, nm) setnames(x[, .(AHC, area, S)], "S", nm)
q0 <- wp4_quality(arts, hits, WIN_BASE, AREAS)                          # percentile di citazione
q1 <- wp4_quality(arts, hits, WIN_BASE, AREAS, metric = "log1p_fwci")   # log(1 + FWCI)
modr <- Reduce(function(a, b) merge(a, b, by = c("AHC", "area")), list(
  ai0[, .(AHC, area, n, N, E, ai, w, S, S_var = wp4_var_S(ai0), S_raw)],
  S_of(mod_window(hits[mesh == TRUE], WIN_BASE), "S_mesh"),
  S_of(mod_window(hits[titolo == TRUE], WIN_BASE), "S_titolo"),
  S_of(mod_window(hits, 2005:2014), "S_0514"),
  S_of(mod_window(hits, 2015:2024), "S_1524"),
  q0[, .(AHC, area, Q)],
  q1[, .(AHC, area, Q_fwci = Q)]))
S_VARS <- c("S", "S_raw", "S_mesh", "S_titolo", "S_0514", "S_1524", "Q", "Q_fwci")

# Finestre mobili: t-3..t-1 per gli esiti 2015-2024; placebo t+1..t+3 per il 2015-2021.
# Riferimento ed EB ricalcolati in ogni finestra, quindi un cambio di copertura comune a
# tutti gli AHC si annulla.
win <- rbind(
  rbindlist(lapply(2015:2024, function(t) mod_window(hits, (t - 3):(t - 1))[, .(AHC, area, anno = t, n, N, S)]))[
    , finestra := "t-3..t-1"],
  rbindlist(lapply(2015:2021, function(t) mod_window(hits, (t + 1):(t + 3))[, .(AHC, area, anno = t, n, N, S)]))[
    , finestra := "t+1..t+3"])
# Scomposizione per M2: media dell'unita' AHC x area sugli anni e scarto nel tempo
win[, `:=`(S_media = mean(S), S_scarto = S - mean(S)), by = .(finestra, AHC, area)]
setcolorder(win, c("finestra", "AHC", "area", "anno"))
fwrite(win, file.path(OUT4, "pertinence_windows.csv"))

# Incertezza della misura (test P9): 50 estrazioni di S dal posterior EB del periodo
# di partenza. Non servono a un'imputazione multipla (vedi wp4_draw_S in lib_wp4.R).
DRAWS <- wp4_draw_S(ai0, M = 50, seed = 2026)

# Standardizzazione sulle celle: DS di ogni variante sulle celle principali (e
# sull'estensione), con S dell'AHC della coppia nell'area dell'indicatore.
# P4: ogni cella ha il moderatore.
cells_S <- function(K) merge(K[, .(pid, anno, cod, AHC, area)], modr, by = c("AHC", "area"), all.x = TRUE)
cm <- cells_S(DM_k); ce <- cells_S(DA_k)
stopifnot(nrow(cm) == nrow(DM_k), !anyNA(cm[, ..S_VARS]), !anyNA(ce[, ..S_VARS]),
          uniqueN(cm$cod) == 41L, uniqueN(cm$area) == length(AREAS))
sd_of <- function(x, lab) as.data.table(lapply(setNames(S_VARS, S_VARS), function(v) sd(x[[v]])))[, celle := lab]
sd_cells <- rbind(sd_of(cm, "principali"), sd_of(ce, "estensione"))
setcolorder(sd_cells, "celle")
modr[, S_z := S / sd_cells[celle == "principali", S]]
modr[, `:=`(principale = AHC %in% AHC_MAIN, estensione = AHC %in% AHC_EXT)]
setcolorder(modr, c("AHC", "area", "principale", "estensione", "n", "N", "E", "ai", "S", "S_z"))
setorder(modr, AHC, area)
fwrite(modr, file.path(OUT4, "pertinence_moderator.csv"))
saveRDS(list(moderatore = modr, finestre = win, draws = DRAWS, draws_key = ai0[, .(AHC, area)],
             sd_celle = sd_cells, ahc_principali = AHC_MAIN, ahc_estensione = AHC_EXT,
             finestra_base = WIN_BASE, md5_termini = MD5_TERMS, md5_aree = unname(tools::md5sum(F_AREAS)),
             creato = Sys.time()),
        file.path(OUT4, "pertinence_moderator.rds"))

# Descrittive del moderatore (per il log e per il riepilogo di WP4)
u_main <- modr[principale == TRUE]
S1519 <- S_of(mod_window(hits, 2015:2019), "S_1519")
wm <- win[finestra == "t-3..t-1" & AHC %in% AHC_MAIN]
dec <- wm[, .(tra = var(S_media), entro = var(S_scarto))]
cat(sprintf("\nModeratore (2010-14): DS sulle celle principali %.3f, sull'estensione %.3f; unita' AHC x area principali: %d\n",
            sd_cells[celle == "principali", S], sd_cells[celle == "estensione", S], nrow(u_main)))
cat(sprintf("  AHC x area principali senza articoli nel 2010-14: %d su %d (%.0f%%); celle principali con S su 0 articoli: %.0f%%\n",
            sum(u_main$n == 0), nrow(u_main), 100 * mean(u_main$n == 0), 100 * mean(cm$n == 0)))
cat(sprintf("  Spearman con S: solo MeSH %.2f, solo titolo %.2f, senza shrinkage %.2f, 2005-14 %.2f, 2015-24 %.2f\n",
            cor(u_main$S, u_main$S_mesh, method = "spearman"), cor(u_main$S, u_main$S_titolo, method = "spearman"),
            cor(u_main$S, u_main$S_raw, method = "spearman"), cor(u_main$S, u_main$S_0514, method = "spearman"),
            cor(u_main$S, u_main$S_1524, method = "spearman")))
cat(sprintf("  Qualita': k = %.0f articoli (percentile) e %.0f (log(1 + FWCI)); DS sulle celle principali %.4f e %.4f; Spearman con S %.2f e %.2f; tra loro %.2f\n",
            attr(q0, "k"), attr(q1, "k"), sd_cells[celle == "principali", Q], sd_cells[celle == "principali", Q_fwci],
            cor(u_main$S, u_main$Q, method = "spearman"), cor(u_main$S, u_main$Q_fwci, method = "spearman"),
            cor(u_main$Q, u_main$Q_fwci, method = "spearman")))
cat(sprintf("  Correlazione tra 2010-14 e 2015-19: %.2f | finestre t-3..t-1 (AHC principali): %.0f%% della varianza tra unita' AHC x area, %.0f%% nel tempo\n",
            merge(u_main, S1519, by = c("AHC", "area"))[, cor(S, S_1519)],
            100 * dec$tra / (dec$tra + dec$entro), 100 * dec$entro / (dec$tra + dec$entro)))
cat(sprintf("  Incertezza sulle celle principali: varianza di S %.3f; varianza a posteriori media %.3f, mediana %.3f (affidabilita' %.2f); celle con peso dei dati >= 0.5: %.0f%%\n",
            var(cm$S), mean(cm$S_var), median(cm$S_var), var(cm$S) / (var(cm$S) + mean(cm$S_var)),
            100 * mean(cm$w >= 0.5)))

# -----------------------------------------------------------------------------
# 4. Profili di specializzazione dei 22 AHC principali (figura)
# -----------------------------------------------------------------------------
# Scala divergente: rosso = meno ricerca del profilo medio degli AHC, blu = piu';
# grigio neutro al centro; stessa luminosita' OKLab nei due rami (0.43, 0.62, 0.81).
DIV <- c("#892b2a", "#d75853", "#f1aea8", "#f0efec", "#9ec5f4", "#3987e5", "#184f95")
INK <- c(primario = "#0b0b0b", secondario = "#52514e", tenue = "#898781", superficie = "#fcfcfb")
fig <- merge(u_main[, .(AHC, area, S, n)], area_amb, by = "area")
ord_ahc <- ai0[AHC %in% AHC_MAIN, .(N = N[1]), by = AHC][order(-N), AHC]
ord_area <- area_amb[order(match(ambito, names(AMBITI)), AREA_LAB[area]), area]
fig[, `:=`(AHC_f = factor(AHC, ord_ahc, gsub("_", " ", ord_ahc)),
           area_f = factor(area, rev(ord_area), AREA_LAB[rev(ord_area)]),
           ambito_f = factor(ambito, names(AMBITI)))]
lim <- unname(ceiling(quantile(abs(fig$S), 0.98) * 2) / 2)
p_prof <- ggplot(fig, aes(AHC_f, area_f)) +
  geom_tile(aes(fill = S), width = 0.9, height = 0.9) +
  geom_point(data = fig[n == 0], size = 0.7, colour = INK[["secondario"]]) +
  scale_fill_gradientn(colours = DIV, limits = c(-lim, lim), oob = scales::squish,
                       breaks = c(-lim, -lim / 2, 0, lim / 2, lim),
                       labels = function(x) ifelse(x > 0, sprintf("+%.1f", x), sub("-", "−", sprintf("%.1f", x))),
                       name = "log AI centrato") +
  facet_grid(ambito_f ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = NULL, y = NULL,
       title = "Specializzazione della ricerca dei 22 AHC delle coppie principali, 2010–14",
       subtitle = paste0("Log dell'indice di attività con shrinkage, centrato entro l'AHC. Blu: nell'area l'AHC pubblica più del profilo medio dei 49 AHC;\n",
                         "rosso: meno. Punto: nessun articolo pertinente nel periodo. AHC ordinati per numero di articoli."),
       caption = sprintf("Lista dei termini del 29/09/2026. Valori oltre ±%.1f sul colore estremo.", lim)) +
  theme_minimal(base_size = 9) +
  theme(plot.background = element_rect(fill = INK[["superficie"]], colour = NA),
        panel.grid = element_blank(),
        axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, colour = INK[["secondario"]], size = 7),
        axis.text.y = element_text(colour = INK[["primario"]], size = 7.5),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, hjust = 1, colour = INK[["secondario"]], face = "bold", size = 7.5),
        plot.title = element_text(colour = INK[["primario"]], face = "bold", size = 11),
        plot.subtitle = element_text(colour = INK[["secondario"]], size = 8.5),
        plot.caption = element_text(colour = INK[["tenue"]], size = 7, hjust = 0),
        legend.title = element_text(colour = INK[["secondario"]], size = 8),
        legend.text = element_text(colour = INK[["secondario"]], size = 7.5),
        panel.spacing.y = unit(4, "pt"))
ggsave(file.path(OUT4, "pertinence_profiles.pdf"), p_prof, width = 10, height = 8.5,
       device = if (capabilities("cairo")) cairo_pdf else "pdf")

# -----------------------------------------------------------------------------
# 5. Tabella che sostituisce la Tab. 1 del paper; confronto con V5 e V4
# -----------------------------------------------------------------------------
# Stesso insieme della Tab. 1: 49 AHC x 2015-2024 x indicatori (V5: 51 indicatori).
# Nuova misura sulla stessa terna: quota degli articoli dell'AHC nell'anno che sono
# pertinenti all'area dell'indicatore (0 se l'AHC non ha articoli nell'anno).
v4 <- wp4_v4_score(arts, read_excel(F_MESH_MAP))[, .(AHC, anno, cod, v4 = score)]
pool <- merge(p5, v4, by = c("AHC", "anno", "cod"), all.x = TRUE)
pool <- merge(pool, areas[, .(cod, area)], by = "cod", all.x = TRUE)
pool <- merge(pool, cnt_y[, .(AHC, area, anno, n, N)], by = c("AHC", "area", "anno"), all.x = TRUE)
pool[!is.na(area), quota := fifelse(N > 0, n / N, 0)]
stopifnot(nrow(pool) == nrow(p5), !anyNA(pool$v4), pool[!is.na(area), uniqueN(cod)] == 41L)
p41 <- pool[!is.na(area)]
art_amb <- merge(hy[anno %in% 2015:2024, .(row, area)], area_amb, by = "area")[, .(articoli_1524 = uniqueN(row)), by = ambito]
by_dom <- merge(
  pool[, .(indicatori_51 = uniqueN(cod), v5_media = mean(v5), v5_non_zero_pct = 100 * mean(v5 > 0)), by = ambito],
  p41[, .(indicatori_41 = uniqueN(cod), v5_media_41 = mean(v5), v5_non_zero_41_pct = 100 * mean(v5 > 0),
          v4_media_41 = mean(v4), quota_media_pct = 100 * mean(quota), quota_mediana_pct = 100 * median(quota),
          non_zero_pct = 100 * mean(n > 0)), by = ambito], by = "ambito", all.x = TRUE)
by_dom <- merge(by_dom, art_amb, by = "ambito", all.x = TRUE)
by_dom[, ambito_en := AMBITI[ambito]]
setcolorder(by_dom, c("ambito", "ambito_en"))
setorder(by_dom, -v5_media)
fwrite(by_dom, file.path(OUT4, "pertinence_by_domain.csv"))

rho <- function(x, y) if (sd(x) > 0 && sd(y) > 0) cor(x, y, method = "spearman") else NA_real_
by_ind <- p41[, .(v5_media = mean(v5), v5_non_zero_pct = 100 * mean(v5 > 0), v4_media = mean(v4),
                  quota_media_pct = 100 * mean(quota), non_zero_pct = 100 * mean(n > 0),
                  rho_v5 = rho(v5, quota), rho_v4 = rho(v4, quota)), by = .(cod, area, ambito)]
setorder(by_ind, ambito, area, cod)
fwrite(by_ind, file.path(OUT4, "pertinence_by_indicator.csv"))

# Per area: produzione, AHC senza articoli, specializzazione dei 22 AHC principali,
# validazione del titolo e score V5/V4 degli indicatori dell'area
val <- wp4_agreement(arts, hits, ml)   # articoli 2010-2019 con MeSH major
c1014 <- cnt_y[anno %in% WIN_BASE, .(n = sum(n), N = sum(N)), by = .(AHC, area)]
by_area <- Reduce(function(a, b) merge(a, b, by = "area", all.x = TRUE), list(
  merge(areas[, .(indicatori = paste(cod, collapse = " "), area_it = area_it[1]), by = area], area_amb, by = "area"),
  hy[, .(articoli_0524 = uniqueN(row), articoli_1014 = uniqueN(row[anno %in% WIN_BASE])), by = area],
  c1014[, .(quota_media_1014_pct = 100 * mean(fifelse(N > 0, n / N, 0)), ahc49_zero_1014 = sum(n == 0),
            ahc22_zero_1014 = sum(n == 0 & AHC %in% AHC_MAIN)), by = area],
  u_main[, .(ai_mediana_22 = median(ai), ai_p10_22 = quantile(ai, 0.1), ai_p90_22 = quantile(ai, 0.9)), by = area],
  val[area != "totale", .(area, precisione_titolo, recall_titolo)],
  p41[, .(v5_media = mean(v5), v4_media = mean(v4), quota_media_1524_pct = 100 * mean(quota)), by = area]))
setorder(by_area, ambito, area)
fwrite(by_area, file.path(OUT4, "pertinence_by_area.csv"))

# -----------------------------------------------------------------------------
# 6. Validazione automatica
# -----------------------------------------------------------------------------
# Titolo contro MeSH (indicizzazione NLM, indipendente dalla regola sul titolo): per
# area sul 2010-2019 e per periodo sul totale. Per anno: copertura MeSH e canali
# che trovano le coppie articolo-area pertinenti.
PERIODI <- list("2005-09" = 2005:2009, "2010-14" = 2010:2014, "2015-19" = 2015:2019, "2020-24" = 2020:2024)
validation <- rbind(
  val[, periodo := "2010-19"],
  rbindlist(lapply(PERIODI, function(y) wp4_agreement(arts, hits, ml, years = y)[area == "totale"]), idcol = "periodo"))
setcolorder(validation, c("periodo", "area"))
fwrite(validation, file.path(OUT4, "pertinence_validation.csv"))
has_major <- rep(FALSE, nrow(arts)); has_major[unique(ml[major == TRUE, row])] <- TRUE
ch_year <- merge(
  data.table(anno = arts$anno, mj = has_major)[, .(articoli = .N, mesh_major_pct = 100 * mean(mj)), by = anno],
  hy[, .(coppie_pertinenti = .N, articoli_pertinenti = uniqueN(row), solo_mesh_pct = 100 * mean(mesh & !titolo),
         solo_titolo_pct = 100 * mean(titolo & !mesh), entrambi_pct = 100 * mean(mesh & titolo)), by = anno],
  by = "anno")
setorder(ch_year, anno)
fwrite(ch_year, file.path(OUT4, "pertinence_channels_year.csv"))

# -----------------------------------------------------------------------------
# 7. Riepilogo nel log
# -----------------------------------------------------------------------------
f3 <- function(x) sprintf("%.3f", x)
cat("\n=== Tab. 1 del paper (V5) e nuova misura, per ambito (49 AHC x 2015-2024) ===\n")
print(by_dom[, .(ambito, v5_media = f3(v5_media), v5_non_zero = sprintf("%.1f", v5_non_zero_pct),
                 ind_41 = indicatori_41, v5_media_41 = f3(v5_media_41), v4_media_41 = f3(v4_media_41),
                 quota_pct = sprintf("%.2f", quota_media_pct), non_zero = sprintf("%.1f", non_zero_pct),
                 articoli_1524)], row.names = FALSE)
cat(sprintf("\nSpearman sulle terne dei 41 indicatori: V5-nuova %.2f, V4-nuova %.2f, V5-V4 %.2f\n",
            p41[, rho(v5, quota)], p41[, rho(v4, quota)], p41[, rho(v5, v4)]))
cat(sprintf("Ictus e BPCO: V5 %.3f e %.3f; nuova misura %.2f%% e %.2f%% degli articoli\n",
            p41[area == "ICTUS", mean(v5)], p41[area == "BPCO", mean(v5)],
            p41[area == "ICTUS", 100 * mean(quota)], p41[area == "BPCO", 100 * mean(quota)]))
cat(sprintf("Embolia polmonare (409, 410): V4 %.3f; nuova misura %.2f%%\n",
            p41[cod %in% c(409, 410), mean(v4)], p41[cod %in% c(409, 410), 100 * mean(quota)]))
cat("\n=== Validazione automatica: titolo contro MeSH, per periodo (tutte le aree) ===\n")
print(validation[area == "totale", .(periodo, mesh, titolo, entrambi, precisione = f3(precisione_titolo),
                                     recall = f3(recall_titolo))], row.names = FALSE)
cat("\n=== Per area: produzione 2010-14 e specializzazione dei 22 AHC principali ===\n")
print(by_area[, .(area, ambito, art_1014 = articoli_1014, zero_22 = ahc22_zero_1014,
                  ai_med = sprintf("%.2f", ai_mediana_22), ai_p10 = sprintf("%.2f", ai_p10_22),
                  ai_p90 = sprintf("%.2f", ai_p90_22), prec = sprintf("%.2f", precisione_titolo),
                  rec = sprintf("%.2f", recall_titolo))], row.names = FALSE)
cat(sprintf("\nStep 62 completato in %.1f minuti. Output in %s\n",
            as.numeric(difftime(Sys.time(), t_62, units = "mins")), OUT4))
