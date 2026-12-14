# =====================================================================
# Figure: Clinical practice shapes the preterm gut microbiome
#   A) Ranked drivers of the T2 community (Aitchison envfit R²),
#      colour-coded Modifiable practice / Intrinsic biology / Morbidity.
#   B) Antibiotic selection pressure: Escherichia–Shigella ↑, Clostridium ↓.
#   C) Klebsiella vs total antibiotic days (Spearman).
#   D) Klebsiella vs ≥70% mother's own milk, adjusted for antibiotic
#      selection pressure (lm on ranks).
# Run: Rscript figure_clinical_practice.R
# =====================================================================

suppressMessages({
  library(phyloseq); library(readxl); library(dplyr); library(tidyr)
  library(ggplot2);  library(ggpubr); library(patchwork); library(forcats)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).

theme_set(theme_classic(base_size = 12))

# ---- Palette ----
col_navy <- "#1B4F72"; col_teal <- "#1ABC9C"; col_amber <- "#F39C12"
col_grey <- "#85929E"
cat_pal  <- c("Modifiable clinical practice" = col_amber,
              "Intrinsic biology / host"     = col_navy,
              "Morbidity / severity"         = col_grey)
# Panel B: sequential amber ramp for the ordered antibiotic dose
pal_ab  <- c("No_Exposure" = "#FAD7A0", "Low" = "#F5B041",
             "High" = "#F39C12", "Ultra-High" = "#B9770E")
lab_ab  <- c("No_Exposure" = "None", "Low" = "Low",
             "High" = "High", "Ultra-High" = "Ultra-\nHigh")
# Panel D: navy (<70%) vs teal (protective, ≥70%)
pal_mom <- c("<70% MOM" = col_navy, "≥70% MOM" = col_teal)

# =====================================================================
# PANEL A — Ranked drivers of the T2 community (from envfit CSV)
# =====================================================================
env <- read.csv("clinical_envfit_aitchison_T2.csv", check.names = FALSE,
                stringsAsFactors = FALSE)

modifiable <- c("Total Antibiotic Days", "Antibiotic Selection Pressure",
                "Antibiotic Exposure", "Mode of Delivery",
                "Antenatal Corticosteroids", "Intrapartum Antibiotics",
                "Colostrum 72h", "MOM at T2", "≥70% MOM at T2")
morbidity  <- c("Length of Hospital Stay days", "Bronchopulmonary Dysplasia",
                "Patent Ductus Arteriosus", "Late Onset Sepsis",
                "Retinopathy of Prematurity", "Apgar Score 1min",
                "Apgar Score 5min")

env <- env %>%
  filter(Variable != "Age at Sampling T2 days") %>%
  mutate(Category = case_when(
           Variable %in% modifiable ~ "Modifiable clinical practice",
           Variable %in% morbidity  ~ "Morbidity / severity",
           TRUE                     ~ "Intrinsic biology / host"),
         Category = factor(Category, levels = names(cat_pal)),
         sig_raw  = envfit_p   < 0.05,
         sig_fdr  = envfit_fdr <= 0.05,
         Variable = fct_reorder(Variable, envfit_r2_pct))

pA <- ggplot(env, aes(envfit_r2_pct, Variable, fill = Category, alpha = sig_raw)) +
  geom_col(width = 0.72) +
  geom_text(data = subset(env, sig_fdr),
            aes(x = envfit_r2_pct + 0.6, label = "*"),
            inherit.aes = TRUE, size = 5, vjust = 0.75, show.legend = FALSE,
            color = "black", alpha = 1) +
  scale_fill_manual(values = cat_pal, name = NULL) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.38), guide = "none") +
  scale_x_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(x = "Community variance explained\n(envfit R²  %, Aitchison)", y = NULL,
       title = NULL, subtitle = NULL) +
  theme(legend.position = c(0.99, 0.02), legend.justification = c(1, 0),
        legend.background = element_rect(fill = scales::alpha("white", 0.7), color = NA),
        legend.text   = element_text(size = 9),
        axis.text.y   = element_text(size = 9.5),
        axis.title.x  = element_text(size = 10),
        plot.tag      = element_text(face = "bold", size = 15))

# =====================================================================
# Build phyloseq for the taxon-level levers
# =====================================================================
seqtab <- readRDS("seqtab.nochim_Neonatos02_SampleID.rds")
taxa   <- as.data.frame(readRDS("taxa_neonatos02.rds"))
md     <- as.data.frame(read_excel("sample_data_neo_illumina04.xlsx"))
names(md)[names(md) == "≥70%_MOM_at_T1"] <- "MOM70_T1"
names(md)[names(md) == "≥70%_MOM_at_T2"] <- "MOM70_T2"

md$SampleID <- as.character(md$SampleID)
# seqtab rows are already SampleIDs (no tube-name translation needed)
stopifnot(all(rownames(seqtab) %in% md$SampleID))

taxa$Phylum[is.na(taxa$Phylum)] <- taxa$Kingdom[is.na(taxa$Phylum)]
taxa$Class[is.na(taxa$Class)]   <- taxa$Phylum[is.na(taxa$Class)]
taxa$Order[is.na(taxa$Order)]   <- taxa$Class[is.na(taxa$Order)]
taxa$Family[is.na(taxa$Family)] <- taxa$Order[is.na(taxa$Family)]
taxa$Genus[is.na(taxa$Genus)]   <- taxa$Family[is.na(taxa$Genus)]

colnames(seqtab) <- paste0("ASV", seq_len(ncol(seqtab)))
rownames(taxa)   <- colnames(seqtab)
rownames(md) <- md$SampleID
md <- md[match(rownames(seqtab), md$SampleID), ]

ps <- phyloseq(otu_table(as.matrix(seqtab), taxa_are_rows = FALSE),
               tax_table(as.matrix(taxa)), sample_data(md))

sd <- data.frame(sample_data(ps), check.names = FALSE)
sd$Group <- dplyr::case_when(
  grepl("MOCK|ZYMO|CNEG|NEG|CTRL", sd$SampleID, ignore.case = TRUE) ~ "Control",
  grepl("HOSP", sd$SampleID, ignore.case = TRUE)                    ~ "Hospital",
  grepl("^[0-9]+T$", sd$SampleID)                                   ~ "Term",
  grepl("^M", sd$SampleID)                                          ~ "Preterm",
  TRUE                                                              ~ "Other")
sd$Stage <- factor(dplyr::case_when(
  sd$Group == "Term"                           ~ "FT",
  sd$Group == "Preterm" & sd$Timepoint == "T1" ~ "T1",
  sd$Group == "Preterm" & sd$Timepoint == "T2" ~ "T2",
  TRUE                                         ~ NA_character_),
  levels = c("T1", "T2", "FT"))
sd$ABgroup <- factor(sd$Antibiotic_Selection_Pressure,
                     levels = c("No_Exposure", "Low", "High", "Ultra-High"))
sd$MOM70_T2 <- factor(ifelse(sd$MOM70_T2 == "Yes", "≥70% MOM", "<70% MOM"),
                      levels = c("<70% MOM", "≥70% MOM"))
sample_data(ps) <- sample_data(sd)

ps <- subset_taxa(ps, Kingdom == "Bacteria" &
                    (is.na(Family) | Family != "Mitochondria") &
                    (is.na(Order)  | Order  != "Chloroplast"))
ps <- subset_samples(ps, !is.na(Stage))
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

ps_rel <- transform_sample_counts(ps, function(x) x / sum(x))
melt <- psmelt(ps_rel)
melt$Stage <- factor(melt$Stage, levels = c("T1", "T2", "FT"))

taxon_pct <- function(level, value, label) {
  melt %>%
    filter(Stage == "T2", .data[[level]] == value) %>%
    group_by(Sample, ABgroup, MOM70_T2) %>%
    summarise(Pct = 100 * sum(Abundance), .groups = "drop") %>%
    mutate(Taxon = label)
}

# significant genera only (ns excluded)
dB <- bind_rows(
  taxon_pct("Genus", "Escherichia-Shigella", "Escherichia–Shigella"),
  taxon_pct("Genus", "Clostridium",          "Clostridium")) %>%
  mutate(Taxon = factor(Taxon, levels = c("Escherichia–Shigella", "Clostridium"))) %>%
  filter(!is.na(ABgroup))
dC <- taxon_pct("Genus", "Klebsiella", "Klebsiella") %>% filter(!is.na(MOM70_T2))
kleb <- melt %>%
  filter(Stage == "T2", Genus == "Klebsiella") %>%
  group_by(Sample, MOM70_T2) %>%
  summarise(Pct = 100 * sum(Abundance),
            AbxDays = as.numeric(dplyr::first(Total_Antibiotic_Days)),
            .groups = "drop")

# =====================================================================
# PANEL B — Escherichia–Shigella & Clostridium vs antibiotic pressure
# =====================================================================
pB <- ggplot(dB, aes(ABgroup, Pct, fill = ABgroup, color = ABgroup)) +
  geom_boxplot(width = 0.6, alpha = 0.85, outlier.shape = NA) +
  geom_jitter(width = 0.14, size = 1, alpha = 0.5) +
  facet_wrap(~ Taxon, scales = "free_y", nrow = 1) +
  stat_compare_means(method = "kruskal.test", label = "p.format",
                     size = 3.1, label.x = 1, color = "grey25") +
  scale_fill_manual(values = pal_ab, guide = "none") +
  scale_color_manual(values = pal_ab, guide = "none") +
  scale_x_discrete(labels = lab_ab) +
  labs(x = "Antibiotic selection pressure", y = "Rel. abundance (%)",
       title = NULL) +
  theme(strip.text = element_text(face = "italic", size = 10),
        axis.text.x = element_text(size = 8.5),
        plot.tag    = element_text(face = "bold", size = 15))

# =====================================================================
# PANEL C — Klebsiella vs total antibiotic days
# =====================================================================
pC <- ggplot(kleb, aes(AbxDays, Pct)) +
  geom_point(color = col_navy, alpha = 0.6, size = 1.8) +
  geom_smooth(method = "lm", se = TRUE, color = col_amber,
              fill = "grey85", linewidth = 0.8) +
  ggpubr::stat_cor(method = "spearman", size = 3.2,
                   r.accuracy = 0.01, p.accuracy = 0.0001,
                   label.x.npc = 0.04, label.y.npc = 0.98) +
  labs(x = "Total antibiotic days", y = "Klebsiella rel. abundance (%)",
       title = NULL) +
  theme(plot.tag = element_text(face = "bold", size = 15))

# =====================================================================
# PANEL D — Klebsiella vs ≥70% mother's own milk
# =====================================================================
# MOM effect adjusted for antibiotic selection pressure (rank-based ANCOVA)
fitD   <- lm(rank(Pct) ~ MOM70_T2 + ABgroup, data = dC)
pD_adj <- summary(fitD)$coefficients["MOM70_T2≥70% MOM", "Pr(>|t|)"]
message(sprintf("Panel D: Klebsiella ~ MOM70_T2 + ABgroup (ranks), n = %d, p = %.4f",
                nrow(dC), pD_adj))

pD <- ggplot(dC, aes(MOM70_T2, Pct, fill = MOM70_T2, color = MOM70_T2)) +
  geom_boxplot(width = 0.55, alpha = 0.85, outlier.shape = NA) +
  geom_jitter(width = 0.12, size = 1.1, alpha = 0.5) +
  scale_fill_manual(values = pal_mom, guide = "none") +
  scale_color_manual(values = pal_mom, guide = "none") +
  ggpubr::geom_bracket(xmin = "<70% MOM", xmax = "≥70% MOM",
                       y.position = 1.05 * max(dC$Pct),
                       label = sprintf("adj. p = %.3f", pD_adj),
                       label.size = 3.2, tip.length = 0.01,
                       inherit.aes = FALSE) +
  labs(x = "Mother's own milk at discharge", y = "Klebsiella rel. abundance (%)",
       title = NULL) +
  theme(axis.text.x = element_text(size = 9),
        plot.tag    = element_text(face = "bold", size = 15))

# =====================================================================
# Compose
# =====================================================================
rightcol <- pB / (pC | pD) + plot_layout(heights = c(1, 1))
fig <- (pA | rightcol) +
  plot_layout(widths = c(1, 1.3)) +
  plot_annotation(tag_levels = "A")

ggsave("Figure_clinical_practice_clean.svg", fig, width = 14, height = 10)
ggsave("Figure_clinical_practice_clean.png", fig, width = 14, height = 10,
       dpi = 300, bg = "white")
ggsave("Figure_clinical_practice_clean.tiff", fig, width = 14, height = 10,
       dpi = 300, bg = "white", compression = "lzw")
message("Saved Figure_clinical_practice_clean.{svg,png,tiff}")
