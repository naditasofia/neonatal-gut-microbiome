# =====================================================================
# Alpha & beta diversity by FEEDING classification (mother's own milk),
# within preterm timepoints T1 (admission) and T2 (discharge).
#   Feeding class per sample (at its own timepoint):
#     No MOM         : MOM_at_T* = No
#     Partial MOM    : MOM_at_T* = Yes but <70% of feeds
#     Predominant MOM: >=70%_MOM_at_T* = Yes
#   A) Alpha diversity (Observed, Shannon, InvSimpson) — facet Timepoint x Index
#   B) Beta diversity (genus-level Aitchison PCA + PERMANOVA), T1 and T2
# Run: Rscript figure_feeding_diversity.R
# =====================================================================

suppressMessages({
  library(phyloseq); library(readxl); library(dplyr); library(tidyr)
  library(ggplot2);  library(ggpubr); library(patchwork); library(vegan)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).

theme_set(theme_classic(base_size = 12) +
          theme(plot.tag = element_text(face = "bold", size = 15)))
# feeding palette (ordinal: increasing mother's-own-milk exposure)
palf <- c("No MOM" = "#CA0020", "Partial MOM" = "#F4A582",
          "Predominant MOM" = "#0571B0")
feed_levels <- c("No MOM", "Partial MOM", "Predominant MOM")

# ---- Build phyloseq (same logic as figure_diversity_reprogramming.R) ----
seqtab <- readRDS("seqtab.nochim_Neonatos02.rds")
taxa   <- as.data.frame(readRDS("taxa_neonatos02.rds"))
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))
nn  <- as.character(rownames(seqtab)); isM <- grepl("^M", nn)
md$`Muestra tubo` <- as.character(md$`Muestra tubo`)
md$SampleID       <- as.character(md$SampleID)
nn[!isM] <- md$SampleID[match(nn[!isM], md$`Muestra tubo`)]
stopifnot(!any(is.na(nn)))
rownames(seqtab) <- nn
taxa$Phylum[is.na(taxa$Phylum)] <- taxa$Kingdom[is.na(taxa$Phylum)]
taxa$Class[is.na(taxa$Class)]   <- taxa$Phylum[is.na(taxa$Class)]
taxa$Order[is.na(taxa$Order)]   <- taxa$Class[is.na(taxa$Order)]
taxa$Family[is.na(taxa$Family)] <- taxa$Order[is.na(taxa$Family)]
taxa$Genus[is.na(taxa$Genus)]   <- taxa$Family[is.na(taxa$Genus)]
colnames(seqtab) <- paste0("ASV", seq_len(ncol(seqtab)))
rownames(taxa)   <- colnames(seqtab)
rownames(md) <- md$SampleID
md <- md[match(rownames(seqtab), md$SampleID), ]

# ---- Feeding classification per sample (uses the sample's own timepoint) ----
yn <- function(x) trimws(as.character(x))
mom  <- ifelse(md$Timepoint == "T1", yn(md$MOM_at_T1),
        ifelse(md$Timepoint == "T2", yn(md$MOM_at_T2), NA))
pred <- ifelse(md$Timepoint == "T1", yn(md$`≥70%_MOM_at_T1`),
        ifelse(md$Timepoint == "T2", yn(md$`≥70%_MOM_at_T2`), NA))
md$Feeding <- dplyr::case_when(
  pred == "Yes"              ~ "Predominant MOM",
  mom  == "Yes"              ~ "Partial MOM",
  mom  == "No"               ~ "No MOM",
  TRUE                       ~ NA_character_)
md$Feeding <- factor(md$Feeding, levels = feed_levels)

ps <- phyloseq(otu_table(as.matrix(seqtab), taxa_are_rows = FALSE),
               tax_table(as.matrix(taxa)), sample_data(md))

sd <- data.frame(sample_data(ps))
sd$Group <- dplyr::case_when(
  grepl("MOCK|ZYMO|CNEG|NEG|CTRL", sd$SampleID, ignore.case = TRUE) ~ "Control",
  grepl("HOSP", sd$SampleID, ignore.case = TRUE)                    ~ "Hospital",
  grepl("^[0-9]+T$", sd$SampleID)                                   ~ "Term",
  grepl("^M", sd$SampleID)                                          ~ "Preterm",
  TRUE                                                              ~ "Other")
sd$Stage <- factor(dplyr::case_when(
  sd$Group == "Preterm" & sd$Timepoint == "T1" ~ "T1",
  sd$Group == "Preterm" & sd$Timepoint == "T2" ~ "T2",
  TRUE                                         ~ NA_character_), levels = c("T1", "T2"))
sample_data(ps) <- sample_data(sd)

ps <- subset_taxa(ps, Kingdom == "Bacteria" &
                    (is.na(Family) | Family != "Mitochondria") &
                    (is.na(Order)  | Order  != "Chloroplast"))
# preterm T1/T2 samples with a feeding classification
ps <- subset_samples(ps, !is.na(Stage) & !is.na(Feeding))
ps <- prune_taxa(taxa_sums(ps) > 0, ps)
cat("Samples with feeding class by Stage:\n")
print(table(Stage = sample_data(ps)$Stage, Feeding = sample_data(ps)$Feeding))

# ---- Rarefy (same depth convention as Figure 1) ----
set.seed(123)
ps_rar <- rarefy_even_depth(ps, rngseed = 123, replace = FALSE,
                            trimOTUs = TRUE, verbose = FALSE)

# =====================================================================
# PANEL A — Alpha diversity by feeding, facet Timepoint x Index
# =====================================================================
alpha <- estimate_richness(ps_rar, measures = c("Observed", "Shannon", "InvSimpson"))
adf <- data.frame(sample_data(ps_rar), alpha)
adf$Stage   <- factor(adf$Stage, levels = c("T1", "T2"))
adf$Feeding <- factor(adf$Feeding, levels = feed_levels)

rich <- adf %>%
  select(SampleID, Stage, Feeding, Observed) %>%
  mutate(StageLab = factor(ifelse(Stage == "T1", "T1 (admission)", "T2 (discharge)"),
                           levels = c("T1 (admission)", "T2 (discharge)")))

pA <- ggplot(rich, aes(Feeding, Observed, fill = Feeding)) +
  geom_boxplot(width = 0.62, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(aes(color = Feeding), width = 0.14, size = 1, alpha = 0.55) +
  facet_wrap(~ StageLab, nrow = 1) +
  stat_compare_means(method = "kruskal.test", label = "p.format",
                     size = 3, label.y.npc = 0.98) +
  scale_fill_manual(values = palf, guide = "none") +
  scale_color_manual(values = palf, guide = "none") +
  scale_x_discrete(labels = c("No\nMOM", "Partial\nMOM", "Predom.\nMOM")) +
  labs(x = NULL, y = "Observed richness") +
  theme(strip.text = element_text(face = "bold"),
        axis.text.x = element_text(size = 8))

# =====================================================================
# PANEL B — Beta diversity (genus Aitchison PCA + PERMANOVA), per timepoint
# =====================================================================
beta_panel <- function(stage) {
  keep <- sample_names(ps_rar)[data.frame(sample_data(ps_rar))$Stage == stage]
  psS  <- prune_samples(keep, ps_rar)
  psS  <- prune_taxa(taxa_sums(psS) > 0, psS)
  psG <- tax_glom(psS, taxrank = "Genus")
  gm  <- as(otu_table(psG), "matrix")
  if (taxa_are_rows(psG)) gm <- t(gm)
  meta <- data.frame(sample_data(psG))
  meta$Feeding <- factor(meta$Feeding, levels = feed_levels)
  logm <- log(gm + 1)
  clr  <- logm - rowMeans(logm)
  aitch <- dist(clr)
  set.seed(123)
  perm <- adonis2(aitch ~ Feeding, data = meta, permutations = 999)
  R2 <- round(perm$R2[1], 3); pv <- perm$`Pr(>F)`[1]
  message(sprintf("PERMANOVA %s ~ Feeding: R2 = %.3f, p = %.3f", stage, R2, pv))
  pca <- prcomp(clr, center = TRUE, scale. = FALSE)
  ev  <- pca$sdev^2 / sum(pca$sdev^2)
  d   <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2], Feeding = meta$Feeding)
  lab <- ifelse(stage == "T1", "T1 (admission)", "T2 (discharge)")
  ggplot(d, aes(PC1, PC2, color = Feeding, fill = Feeding)) +
    stat_ellipse(aes(group = Feeding), type = "norm", linetype = 2,
                 geom = "polygon", alpha = 0.08, show.legend = FALSE) +
    geom_point(size = 2.1, alpha = 0.85) +
    scale_color_manual(values = palf, name = "Feeding", drop = FALSE) +
    scale_fill_manual(values = palf, guide = "none", drop = FALSE) +
    labs(x = sprintf("PC1 (%.1f%%)", 100 * ev[1]),
         y = sprintf("PC2 (%.1f%%)", 100 * ev[2]),
         title = lab) +                      # timepoint identifier only
    theme(plot.title = element_text(face = "bold", size = 11, hjust = 0.5),
          legend.position = "right")
}
pB <- beta_panel("T1")
pC <- beta_panel("T2")

# =====================================================================
# Compose + export
# =====================================================================
# auto A-C tags; panel descriptions and statistics go in the figure legend
fig <- pA + pB + pC + plot_layout(widths = c(1.25, 1, 1), guides = "collect") +
  plot_annotation(tag_levels = "A")
ggsave("Figure_feeding_diversity.svg",  fig, width = 16, height = 5.2)
ggsave("Figure_feeding_diversity.png",  fig, width = 16, height = 5.2,
       dpi = 300, bg = "white")
ggsave("Figure_feeding_diversity.tiff", fig, width = 16, height = 5.2,
       dpi = 300, bg = "white", compression = "lzw")
message("Saved Figure_feeding_diversity.{svg,png,tiff}")
