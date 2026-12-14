# =====================================================================
# Figure: the gut microbiota of Uruguayan VLBW preterm infants placed
# among five reprocessed public VLBW cohorts. Descriptive only
# (composition, alpha and beta diversity, antibiotic exposure).
#   A) Mean genus composition per cohort (100 % stacked, top 15 genera)
#   B) Genus-level Shannon diversity per cohort, last sample per infant
#   C) Genus robust Aitchison PCoA, all samples; PERMANOVA by cohort
#   D) Total antibiotic days vs Klebsiella and Clostridium (Uruguay, St Louis)
#
# Inputs (relative to the working directory, see INPUTS below):
#   rf_los_bpd_cohort_data.rds  per-sample tables and genus count matrices
#       of every cohort (VLBW preterm, depth >= 1000, one DADA2 + SILVA 138.2
#       pipeline), exported by the cohort-loading step of rf_los_bpd.R
#   sample_data_neo_illuminamay2026.csv   Uruguay clinical metadata (panel D)
#   stlouis_validation/run_to_clinical.csv  St Louis run -> clinical table (panel D)
#   toronto_validation/{seqtab.nochim_TORONTO.rds, taxa_TORONTO.rds,
#       run_to_clinical.csv}   only with the optional "toronto" argument
# Outputs: Figure_maturity.svg/.png (annotated working version),
#   Figure_maturity_clean.svg/.png/.tiff (publication, panel letters only),
#   maturity_panels.rds and the tables maturity_*.csv
#
# Run: Rscript maturity_figure.R            (six cohorts, main figure)
#      Rscript maturity_figure.R toronto    (adds the Toronto cohort: V6-V7,
#        VLBW by trial enrolment; writes *_toronto outputs instead)
# =====================================================================
suppressMessages({ library(dplyr); library(tidyr); library(vegan); library(ggplot2); library(patchwork); library(svglite) })
set.seed(2026)

# ---- INPUTS: run from the folder that holds rf_los_bpd_cohort_data.rds ----
COHORT_RDS  <- "rf_los_bpd_cohort_data.rds"
UY_METADATA <- "../../sample_data_neo_illuminamay2026.csv"
STLOUIS_DIR <- "../../stlouis_validation"
TORONTO_DIR <- "../../toronto_validation"

WITH_TORONTO <- "toronto" %in% commandArgs(trailingOnly = TRUE)
STEM <- if (WITH_TORONTO) "Figure_maturity_toronto" else "Figure_maturity"
TAB  <- if (WITH_TORONTO) "maturity_toronto_" else "maturity_"

dat <- readRDS(COHORT_RDS)
ALL_COH <- dat$ALL_COH; GM <- dat$GM; COH_ORDER <- dat$COH_ORDER; COH_ROLE <- dat$COH_ROLE
CPAL <- c(Uruguay = "#1B4F72", N3RO = "#1ABC9C", Brazil = "#F39C12", Chicago = "#882255",
          StLouis = "#117733", Seoul = "#AA4499")
COH_ROLE[] <- c(Uruguay = "this study", N3RO = "public", Brazil = "public", Chicago = "public",
                Seoul = "public", StLouis = "public")[names(COH_ROLE)]
NO_BW <- c("Seoul")                      # VLBW by enrolment, no per-infant birth weight (asterisk in panel A)
if (WITH_TORONTO) {
  st <- readRDS(file.path(TORONTO_DIR, "seqtab.nochim_TORONTO.rds"))
  tx <- as.data.frame(readRDS(file.path(TORONTO_DIR, "taxa_TORONTO.rds")))
  cl <- read.csv(file.path(TORONTO_DIR, "run_to_clinical.csv"), stringsAsFactors = FALSE)
  stopifnot(ncol(st) == nrow(tx))
  g  <- ifelse(is.na(tx$Genus), "Unclassified", tx$Genus)
  gm <- t(rowsum(t(st), group = g))
  gm <- gm[rowSums(gm) >= 1000, , drop = FALSE]
  mm <- cl[match(rownames(gm), cl$run), ]
  cnt <- function(x) if (x %in% colnames(gm)) gm[, x] else 0
  ALL_COH$Toronto <- data.frame(Cohort = "Toronto", Sample = rownames(gm), PatientID = mm$PatientID,
                                Gestational_Age = NA_real_, Day_of_life = as.numeric(mm$Day),
                                EMI = log10((cnt("Clostridium") + 1) / (cnt("Klebsiella") + 1)), stringsAsFactors = FALSE)
  GM$Toronto <- gm
  COH_ORDER <- c(COH_ORDER, "Toronto"); COH_ROLE["Toronto"] <- "public"
  CPAL["Toronto"] <- "#CC6677"
  NO_BW <- c(NO_BW, "Toronto")
}

theme_lab <- theme_minimal(base_size = 10, base_family = "Inter") +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        panel.grid.major = element_line(colour = "#E3E6E8", linewidth = 0.3),
        plot.background = element_rect(fill = "white", colour = NA),
        plot.title = element_text(family = "Source Serif 4", face = "bold", size = 11, colour = "#1C1C1C"),
        plot.subtitle = element_text(size = 8.5, colour = "#5A5F63"),
        strip.text = element_text(face = "bold", colour = "#1C1C1C"),
        axis.text = element_text(colour = "#1C1C1C"), legend.position = "none")
grid_x <- theme(panel.grid.major.x = element_line(colour = "#E3E6E8", linewidth = 0.3))

# genus-level alpha diversity (comparable across cohorts; ASV-level depends on denoising depth)
alpha_g <- bind_rows(lapply(COH_ORDER, function(nm) {
  gm <- GM[[nm]][, colnames(GM[[nm]]) != "Unclassified", drop = FALSE]
  data.frame(Cohort = nm, Sample = rownames(gm), Shannon = vegan::diversity(gm, index = "shannon"), row.names = NULL)
}))
# one long per-sample table
samp <- bind_rows(lapply(COH_ORDER, function(nm) ALL_COH[[nm]] %>%
  transmute(Cohort = nm, Sample, PatientID, Gestational_Age, Day_of_life, EMI,
            Timepoint = if ("Timepoint" %in% names(.)) as.character(Timepoint) else NA_character_))) %>%
  left_join(alpha_g, by = c("Cohort", "Sample")) %>%
  mutate(Cohort = factor(Cohort, levels = COH_ORDER))
n_inf <- sapply(COH_ORDER, function(nm) n_distinct(ALL_COH[[nm]]$PatientID))
stopifnot(!anyDuplicated(samp$Sample), !anyNA(samp$Shannon))
if (!WITH_TORONTO) stopifnot(!anyNA(samp$Day_of_life))
last  <- samp %>% group_by(Cohort, PatientID) %>% arrange(desc(Day_of_life), Sample, .by_group = TRUE) %>%
  slice_head(n = 1) %>% ungroup()                                  # last sample per infant (ties broken by Sample id)

# ---------------------------------------------------------------------
# A. composition per cohort (100 % stacked, top N_TOP genera + Other; Other includes unclassified reads)
# ---------------------------------------------------------------------
N_TOP <- 15
comp <- bind_rows(lapply(COH_ORDER, function(nm) {
  prop <- GM[[nm]] / pmax(rowSums(GM[[nm]]), 1); mu <- colMeans(prop)
  data.frame(Cohort = nm, Genus = names(mu), mean_pct = 100 * as.numeric(mu), n_samples = nrow(prop))
}))
# genus colours are fixed by the ranking over the six V4/V3-V4 cohorts so that both figure versions
# share the same colours; with Toronto, genera >= 5 % there that are not in that set are appended
TOPG <- comp %>% filter(Genus != "Unclassified", Cohort != "Toronto") %>% group_by(Genus) %>%
  summarise(mx = max(mean_pct), .groups = "drop") %>% arrange(desc(mx)) %>% slice_head(n = N_TOP) %>% pull(Genus)
if (WITH_TORONTO) TOPG <- c(TOPG, comp %>% filter(Cohort == "Toronto", Genus != "Unclassified", !Genus %in% TOPG, mean_pct >= 5) %>%
                              arrange(desc(mean_pct)) %>% pull(Genus))
comp <- comp %>% mutate(Genus = ifelse(Genus %in% TOPG, Genus, "Other")) %>%
  group_by(Cohort, Genus, n_samples) %>% summarise(mean_pct = sum(mean_pct), .groups = "drop") %>%
  mutate(Genus = factor(Genus, levels = c(TOPG, "Other")),
         bar = sprintf("%s%s", Cohort, ifelse(Cohort %in% NO_BW, "*", "")),   # sample counts are given in panel B
         bar = factor(bar, levels = unique(bar[order(match(Cohort, COH_ORDER))]))) %>%
  arrange(bar, desc(Genus)) %>% group_by(bar) %>% mutate(ypos = cumsum(mean_pct) - mean_pct / 2) %>% ungroup()
write.csv(comp %>% select(Cohort, Genus, mean_pct, n_samples), paste0(TAB, "composition_by_cohort.csv"), row.names = FALSE)
GENUS_COLS <- c("#1B4F72", "#1ABC9C", "#F39C12", "#882255", "#88CCEE", "#DDCC77", "#CC6677",
                "#117733", "#AA4499", "#332288", "#999933", "#661100", "#44AA99", "#6699CC", "#AA7744",
                "#7E6E85", "#4E9A51")                     # 17 distinct colours; "Other" is always grey
GPAL <- setNames(c(GENUS_COLS[seq_along(TOPG)], "#C8CCD0"), c(TOPG, "Other"))
A_ALPHA <- 0.7                                            # panel A fill transparency (1 = opaque)
# label ink is chosen on the colour actually seen (fill blended over white at A_ALPHA), by WCAG contrast
rel_lum <- function(hex, a = 1) { v <- (a * col2rgb(hex) + (1 - a) * 255) / 255
  v <- ifelse(v <= 0.03928, v / 12.92, ((v + 0.055) / 1.055)^2.4); as.vector(c(0.2126, 0.7152, 0.0722) %*% v) }
lum <- rel_lum(GPAL[as.character(comp$Genus)], A_ALPHA)
ink <- ifelse(1.05 / (lum + 0.05) >= (lum + 0.05) / (rel_lum("#1C1C1C") + 0.05), "white", "#1C1C1C")
pA <- ggplot(comp, aes(bar, mean_pct, fill = Genus)) +
  geom_col(width = 0.62, colour = "white", linewidth = 0.4, alpha = A_ALPHA) +
  geom_text(data = comp[comp$mean_pct >= 4, ], aes(y = ypos, label = sprintf("%.0f", mean_pct)),
            colour = ink[comp$mean_pct >= 4], size = 2.8, family = "Inter") +
  scale_fill_manual(values = GPAL, name = NULL) +
  scale_y_continuous(expand = c(0, 0), breaks = seq(0, 100, 25)) +
  labs(title = "A  Mean genus composition per cohort (VLBW preterm, >= 1000 reads)",
       subtitle = sprintf("Top %d genera across cohorts, remainder as Other; one DADA2 + SILVA 138.2 pipeline. *VLBW by enrolment, no per-infant BW", N_TOP),
       x = NULL, y = "Mean relative abundance (%)") +
  theme_lab + theme(legend.position = "bottom", legend.text = element_text(face = "italic", size = 8),
                    legend.key.size = unit(0.35, "cm"), legend.margin = margin(0, 0, 0, 0),
                    panel.grid.major = element_blank(), axis.text.x = element_text(size = 9)) +
  guides(fill = guide_legend(nrow = 4, byrow = TRUE))

# ---------------------------------------------------------------------
# B. genus-level Shannon diversity per cohort, last sample per infant
# ---------------------------------------------------------------------
sh_kw <- kruskal.test(Shannon ~ Cohort, data = last)
sh_med <- last %>% group_by(Cohort) %>% summarise(n = n(), median = median(Shannon), q1 = quantile(Shannon, 0.25),
                                                  q3 = quantile(Shannon, 0.75), .groups = "drop")
write.csv(sh_med, paste0(TAB, "shannon_by_cohort.csv"), row.names = FALSE)
pB <- ggplot(last, aes(Cohort, Shannon, fill = Cohort, colour = Cohort)) +
  geom_violin(width = 0.85, alpha = 0.35, colour = NA, trim = TRUE, scale = "width") +
  geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white", colour = "#1C1C1C", linewidth = 0.35, alpha = 0.9) +
  geom_jitter(width = 0.2, size = 1.1, alpha = 0.7) +
  scale_fill_manual(values = CPAL) + scale_colour_manual(values = CPAL) +
  scale_x_discrete(labels = function(x) sprintf("%s\nn = %d", x, sh_med$n[match(x, sh_med$Cohort)])) +
  labs(title = "B  Genus-level Shannon diversity per cohort",
       subtitle = sprintf("Last sample per infant; Kruskal-Wallis p %s", ifelse(sh_kw$p.value < 0.001, "< 0.001", sprintf("= %.3f", sh_kw$p.value))),
       x = NULL, y = "Shannon index (genus)") +
  theme_lab + theme(axis.text.x = element_text(size = 8.5, lineheight = 0.9))

# ---------------------------------------------------------------------
# C. beta diversity: genus robust Aitchison PCoA, PERMANOVA by cohort
#    PERMANOVA on one sample per infant (the last), since samples of an infant are not independent
# ---------------------------------------------------------------------
beta_gm <- lapply(COH_ORDER, function(nm) { gm <- GM[[nm]][, colnames(GM[[nm]]) != "Unclassified", drop = FALSE]; gm / pmax(rowSums(gm), 1) })
all_genera <- Reduce(union, lapply(beta_gm, colnames))
beta_mat <- do.call(rbind, lapply(beta_gm, function(pr) { o <- matrix(0, nrow(pr), length(all_genera), dimnames = list(rownames(pr), all_genera)); o[, colnames(pr)] <- pr; o }))
beta_md <- samp %>% select(Cohort, Sample, PatientID, Gestational_Age)
beta_md <- beta_md[match(rownames(beta_mat), beta_md$Sample), ]
stopifnot(identical(beta_md$Sample, rownames(beta_mat)))
beta_D  <- vegan::vegdist(beta_mat, method = "robust.aitchison")
beta_last <- beta_md$Sample %in% last$Sample
set.seed(2026)                                             # the permutation p must not depend on code order
beta_ad <- vegan::adonis2(as.dist(as.matrix(beta_D)[beta_last, beta_last]) ~ Cohort, data = beta_md[beta_last, ], permutations = 999)
beta_pc <- cmdscale(beta_D, k = 2, eig = TRUE)
beta_ev <- 100 * beta_pc$eig[1:2] / sum(beta_pc$eig[beta_pc$eig > 0])
beta_df <- data.frame(beta_md, PC1 = beta_pc$points[, 1], PC2 = beta_pc$points[, 2])
beta_cent <- beta_df %>% group_by(Cohort) %>% summarise(PC1 = mean(PC1), PC2 = mean(PC2), .groups = "drop")
write.csv(as.data.frame(beta_ad) %>% mutate(term = rownames(.)), paste0(TAB, "beta_permanova.csv"), row.names = FALSE)
pC <- ggplot(beta_df, aes(PC1, PC2, colour = Cohort)) +
  geom_point(size = 1.1, alpha = 0.45) +
  stat_ellipse(aes(group = Cohort), type = "norm", level = 0.68, linewidth = 0.7) +
  geom_point(data = beta_cent, aes(fill = Cohort), shape = 21, colour = "white", size = 3.6, stroke = 0.8) +
  scale_colour_manual(values = CPAL, name = NULL) + scale_fill_manual(values = CPAL, guide = "none") +
  labs(title = "C  Beta diversity, all cohorts (VLBW)",
       subtitle = sprintf("Genus robust Aitchison PCoA, ellipses 68%%. PERMANOVA (last sample per infant, n = %d) cohort R2 = %.1f%%, p = %.3f",
                          sum(beta_last), 100 * beta_ad$R2[1], beta_ad$`Pr(>F)`[1]),
       x = sprintf("PCo1 (%.1f%%)", beta_ev[1]), y = sprintf("PCo2 (%.1f%%)", beta_ev[2])) +
  theme_lab + grid_x + theme(legend.position = "inside",
                             legend.position.inside = if (WITH_TORONTO) c(0.985, 0.03) else c(0.03, 0.04),
                             legend.justification = if (WITH_TORONTO) c(1, 0) else c(0, 0), legend.text = element_text(size = 8),
                             legend.key.size = unit(0.4, "cm"), legend.margin = margin(0, 0, 0, 0),
                             legend.background = element_rect(fill = "white", colour = NA)) +
  guides(colour = guide_legend(ncol = 3, override.aes = list(alpha = 1, size = 2)))

# ---------------------------------------------------------------------
# mean genus composition of every genus in every cohort (supplementary table)
# ---------------------------------------------------------------------
comp_all <- bind_rows(lapply(COH_ORDER, function(nm) {
  gm <- GM[[nm]]                                            # same denominator as panel A
  prop <- gm / pmax(rowSums(gm), 1); mu <- colMeans(prop); pv <- colMeans(prop > 0)
  data.frame(Cohort = nm, Genus = names(mu), mean_pct = 100 * as.numeric(mu), prev_pct = 100 * as.numeric(pv))
})) %>% arrange(Cohort, desc(mean_pct))
write.csv(comp_all, paste0(TAB, "genus_mean_by_cohort.csv"), row.names = FALSE)

# ---------------------------------------------------------------------
# D. antibiotic exposure vs the Klebsiella / Clostridium axis, in the two
#    cohorts that deposit a per-infant antibiotic-days count.
#    Uruguay: discharge (T2) sample, which follows the exposure.
#    StLouis: last sample per infant, as in C.
# ---------------------------------------------------------------------
md_uy <- read.csv(UY_METADATA, check.names = FALSE)
cl_sl <- read.csv(file.path(STLOUIS_DIR, "run_to_clinical.csv"))
atb <- bind_rows(
  ALL_COH$Uruguay %>% filter(as.character(Timepoint) == "T2") %>%
    transmute(Cohort = "Uruguay", PatientID, ATB = md_uy$Total_Antibiotic_Days[match(Sample, md_uy$SampleID)],
              Klebsiella = 100 * Klebsiella, Clostridium = 100 * Clostridium),
  ALL_COH$StLouis %>% mutate(ATB = cl_sl$Total_Antibiotic_Days[match(Sample, cl_sl$run)]) %>%
    filter(!is.na(ATB)) %>% group_by(PatientID) %>% arrange(desc(Day_of_life), .by_group = TRUE) %>%
    slice_head(n = 1) %>% ungroup() %>%
    transmute(Cohort = "StLouis", PatientID, ATB, Klebsiella = 100 * Klebsiella, Clostridium = 100 * Clostridium)) %>%
  filter(!is.na(ATB)) %>%
  pivot_longer(c(Klebsiella, Clostridium), names_to = "Genus", values_to = "pct") %>%
  mutate(Genus = factor(Genus, levels = c("Klebsiella", "Clostridium")),
         Cohort = factor(Cohort, levels = c("Uruguay", "StLouis")))
atb_st <- atb %>% group_by(Genus, Cohort) %>%
  summarise(n = n(), rho = cor(pct, ATB, method = "spearman"),
            p = suppressWarnings(cor.test(pct, ATB, method = "spearman"))$p.value, .groups = "drop") %>%
  mutate(lab = sprintf("%s  rho = %+.2f%s", Cohort, rho, ifelse(p < 0.001, "***", ifelse(p < 0.01, "**", ifelse(p < 0.05, "*", "")))),
         y = Inf, vj = ifelse(Cohort == "Uruguay", 1.6, 3.0))
write.csv(atb_st %>% select(Genus, Cohort, n, rho, p), paste0(TAB, "antibiotic_association.csv"), row.names = FALSE)
pD <- ggplot(atb, aes(ATB, pct, colour = Cohort)) +
  geom_point(size = 1.5, alpha = 0.6) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE, linewidth = 0.9) +
  geom_text(data = atb_st, aes(x = Inf, y = y, label = lab, vjust = vj), hjust = 1.03,
            size = 2.9, family = "Inter", inherit.aes = TRUE, show.legend = FALSE) +
  facet_wrap(~ Genus, ncol = 1, scales = "free_y") +
  scale_colour_manual(values = c(Uruguay = unname(CPAL["Uruguay"]), StLouis = unname(CPAL["StLouis"])), name = NULL) +
  scale_x_continuous(breaks = seq(0, 60, 10)) +
  scale_y_continuous(limits = c(0, NA), oob = scales::squish) +   # abundances are >= 0; the linear fit is clamped, not extrapolated
  labs(title = "D  Antibiotic exposure and the Klebsiella / Clostridium axis",
       subtitle = "Uruguay discharge sample and StLouis last sample per infant; Spearman rho (* p < 0.05, ** p < 0.01, *** p < 0.001)",
       x = "Total antibiotic days", y = "Relative abundance (%)") +
  theme_lab + grid_x +
  theme(legend.position = "none",                                 # cohorts are named in the coloured rho labels
        strip.text = element_text(face = "bold.italic", size = 9.5))

# ---------------------------------------------------------------------
# layout: left column A over a small B; right column a large C over D
# ---------------------------------------------------------------------
saveRDS(list(pA = pA, pB = pB, pC = pC, pD = pD), paste0(TAB, "panels.rds"))
mg <- theme(plot.margin = margin(3, 6, 3, 3))
colL <- wrap_elements(((pA + mg) / (pB + mg)) + plot_layout(heights = c(1, 0.42)))
colR <- wrap_elements(((pC + mg) / (pD + mg)) + plot_layout(heights = c(1, 0.62)))
fig <- (colL | colR) + plot_layout(widths = c(1, 1.05))
ggsave(paste0(STEM, ".svg"), fig, width = 15, height = 13, device = svglite::svglite)
ggsave(paste0(STEM, ".png"), fig, width = 15, height = 13, dpi = 200, bg = "white")

# ---------------------------------------------------------------------
# publication version: no titles/subtitles, bold panel letters only;
# the statistics that lived in subtitles are annotated inside the panels
# and the method details go to the figure legend
# ---------------------------------------------------------------------
strip_panel <- function(p, tag) p + labs(title = NULL, subtitle = NULL, tag = tag) +
  theme(plot.tag = element_text(face = "bold", size = 13, family = "Inter"), plot.tag.position = c(0.01, 0.99))
note <- function(label, x = -Inf, y = Inf, hjust = -0.05, vjust = 1.6)
  annotate("text", x = x, y = y, hjust = hjust, vjust = vjust, label = label, size = 3, family = "Inter", colour = "#1C1C1C")
pA2 <- strip_panel(pA, "A") + theme(plot.margin = margin(8, 6, 3, 3))
pB2 <- strip_panel(pB, "B") + note(sprintf("Kruskal-Wallis p %s", ifelse(sh_kw$p.value < 0.001, "< 0.001", sprintf("= %.3f", sh_kw$p.value))), x = 0.45)
pC2 <- strip_panel(pC, "C") + note(sprintf("PERMANOVA R\u00b2 = %.1f%%, p = %.3f", 100 * beta_ad$R2[1], beta_ad$`Pr(>F)`[1]))
pD2 <- strip_panel(pD, "D")
colLc <- wrap_elements(((pA2 + mg) / (pB2 + mg)) + plot_layout(heights = c(1, 0.42)))
colRc <- wrap_elements(((pC2 + mg) / (pD2 + mg)) + plot_layout(heights = c(1, 0.62)))
fig_clean <- (colLc | colRc) + plot_layout(widths = c(1, 1.05))
ggsave(paste0(STEM, "_clean.svg"), fig_clean, width = 15, height = 12.6, device = svglite::svglite)
ggsave(paste0(STEM, "_clean.png"), fig_clean, width = 15, height = 12.6, dpi = 300, bg = "white")
ggsave(paste0(STEM, "_clean.tiff"), fig_clean, width = 15, height = 12.6, dpi = 300, compression = "lzw", bg = "white")

cat("Shannon by cohort:\n"); print(as.data.frame(sh_med)); cat("\nPERMANOVA:\n"); print(as.data.frame(beta_ad))
cat(sprintf("Wrote %s.svg/.png (annotated) and %s_clean.svg/.png/.tiff (publication)\n", STEM, STEM))
