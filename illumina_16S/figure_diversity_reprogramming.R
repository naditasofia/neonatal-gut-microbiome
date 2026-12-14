# =====================================================================
# Supplementary Figure: Diversity Dynamics and Structural Reprogramming
# Dataset: Illumina 2026 (DADA2 -> phyloseq)
# Groups: Hospital (environment) / T1 (admission) / T2 (discharge) / FT (full-term)
# Panels:
#   A) Alpha diversity (Observed richness) across Hospital / T1 / T2 / FT
#   B) Genus-level mean community composition (stacked bars)  [former Figure 2A]
#   C) Beta diversity (Aitchison / CLR PCA) + PERMANOVA
#   D) Top hospital genera: mean relative abundance in each group (heatmap)
# Run interactively in RStudio or: Rscript figure_diversity_reprogramming.R
# =====================================================================

suppressMessages({
  library(phyloseq); library(readxl); library(dplyr); library(tidyr)
  library(ggplot2);  library(ggpubr); library(patchwork); library(vegan)
  library(RColorBrewer)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).

theme_set(theme_classic(base_size = 12))
# 4-group NPG-style palette: Hospital environment, T1 admission, T2 discharge, FT full-term
pal4 <- c("Hospital" = "#8491B4FF", "T1" = "#4DBBD5FF",
          "T2" = "#E64B35FF", "FT" = "#00A087FF")
lab4 <- c("Hospital" = "Hospital", "T1" = "T1", "T2" = "T2", "FT" = "FT")
stage_levels <- c("Hospital", "T1", "T2", "FT")

# ---- 1. Build phyloseq (same logic as neo_illumina_diversity.Rmd) ----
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
stopifnot(all(rownames(md) == rownames(seqtab)))

ps <- phyloseq(otu_table(as.matrix(seqtab), taxa_are_rows = FALSE),
               tax_table(as.matrix(taxa)),
               sample_data(md))

# ---- 2. Group + 4-level Stage (Hospital / T1 / T2 / FT) ----
sd <- data.frame(sample_data(ps))
sd$Group <- dplyr::case_when(
  grepl("MOCK|ZYMO|CNEG|NEG|CTRL", sd$SampleID, ignore.case = TRUE) ~ "Control",
  grepl("HOSP", sd$SampleID, ignore.case = TRUE)                    ~ "Hospital",
  grepl("^[0-9]+T$", sd$SampleID)                                   ~ "Term",
  grepl("^M", sd$SampleID)                                          ~ "Preterm",
  TRUE                                                              ~ "Other")
sd$Stage <- dplyr::case_when(
  sd$Group == "Hospital"                          ~ "Hospital",
  sd$Group == "Term"                              ~ "FT",
  sd$Group == "Preterm" & sd$Timepoint == "T1"    ~ "T1",
  sd$Group == "Preterm" & sd$Timepoint == "T2"    ~ "T2",
  TRUE                                            ~ NA_character_)
sd$Stage <- factor(sd$Stage, levels = stage_levels)
sample_data(ps) <- sample_data(sd)

# ---- 3. Clean: Bacteria only, drop mito/chloroplast, keep infant gut + hospital ----
ps_bact <- subset_taxa(ps, Kingdom == "Bacteria" &
                         (is.na(Family) | Family != "Mitochondria") &
                         (is.na(Order)  | Order  != "Chloroplast"))
ps_inf  <- subset_samples(ps_bact, !is.na(Stage))
ps_inf  <- prune_taxa(taxa_sums(ps_inf) > 0, ps_inf)
message(sprintf("Samples: %d | ASVs: %d", nsamples(ps_inf), ntaxa(ps_inf)))
print(table(Stage = sample_data(ps_inf)$Stage))

# ---- 4. Rarefy to even depth for diversity ----
min_depth <- min(sample_sums(ps_inf))
message(sprintf("Rarefaction depth: %d reads", min_depth))
set.seed(123)
ps_rar <- rarefy_even_depth(ps_inf, sample.size = min_depth, rngseed = 123,
                            replace = FALSE, trimOTUs = TRUE, verbose = FALSE)

# genus-collapsed table reused by panels B (composition) and C (Aitchison)
ps_gen <- tax_glom(ps_rar, taxrank = "Genus")

# =====================================================================
# PANEL A — Alpha diversity (Observed richness, Shannon) across the 4 stages
# =====================================================================
alpha <- estimate_richness(ps_rar, measures = c("Observed", "Shannon"))
adf <- data.frame(sample_data(ps_rar), alpha)
adf$Stage <- factor(adf$Stage, levels = stage_levels)

alpha_long <- adf %>%
  select(SampleID, Stage, Observed, Shannon) %>%
  pivot_longer(c(Observed, Shannon),
               names_to = "Index", values_to = "Value") %>%
  mutate(Index = factor(Index,
           levels = c("Observed", "Shannon"),
           labels = c("Observed richness", "Shannon")))

# Descriptive only: infant-group tests (T1/T2/FT) are reported in the main text
pA <- ggplot(subset(alpha_long, Index == "Observed richness"),
             aes(Stage, Value, fill = Stage)) +
  geom_boxplot(width = 0.62, alpha = 0.75, outlier.shape = NA) +
  geom_jitter(aes(color = Stage), width = 0.14, size = 1.1, alpha = 0.55) +
  scale_fill_manual(values = pal4, guide = "none") +
  scale_color_manual(values = pal4, guide = "none") +
  scale_x_discrete(labels = lab4) +
  labs(x = NULL, y = "Observed richness (ASVs)",
       title = "A  Alpha diversity increases from admission (T1) to discharge (T2)") +
  theme(strip.text = element_text(face = "bold"),
        plot.title = element_text(face = "bold", size = 12))

# =====================================================================
# PANEL B — Genus-level mean community composition (former Figure 2A)
# =====================================================================
ps_rel  <- transform_sample_counts(ps_gen, function(x) x / sum(x))
melt_g  <- psmelt(ps_rel)
melt_g$Stage <- factor(melt_g$Stage, levels = stage_levels)

top_n <- 11
top_genera <- melt_g %>%
  group_by(Genus) %>% summarise(m = mean(Abundance), .groups = "drop") %>%
  arrange(desc(m)) %>% slice_head(n = top_n) %>% pull(Genus)

compB <- melt_g %>%
  mutate(GenusTop = ifelse(Genus %in% top_genera, Genus, "Other")) %>%
  group_by(Stage, Sample, GenusTop) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Stage, GenusTop) %>%
  summarise(MeanAb = mean(Abundance), .groups = "drop")

lev <- c(top_genera, "Other")
compB$GenusTop <- factor(compB$GenusTop, levels = lev)
colsB <- setNames(colorRampPalette(brewer.pal(12, "Paired"))(length(top_genera)),
                  top_genera)
colsB["Other"] <- "grey80"

pB <- ggplot(compB, aes(Stage, MeanAb, fill = GenusTop)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = colsB, name = "Genus") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(labels = lab4) +
  labs(x = NULL, y = "Mean relative abundance",
       title = "B  Genus-level community composition across hospital, T1, T2 and full-term") +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(0.42, "cm"))) +
  theme(plot.title = element_text(face = "bold", size = 12),
        legend.text = element_text(face = "italic", size = 9),
        legend.title = element_text(size = 10))

# =====================================================================
# PANEL C — Beta diversity (Aitchison / CLR PCA) + PERMANOVA
# =====================================================================
# Aitchison distance = Euclidean distance on CLR-transformed counts; its
# natural ordination is PCA (prcomp) on the CLR matrix.
gmat    <- as(otu_table(ps_gen), "matrix")          # samples x genera
if (taxa_are_rows(ps_gen)) gmat <- t(gmat)
meta_c  <- data.frame(sample_data(ps_gen))

# CLR with a +1 pseudocount (log-ratio relative to the per-sample geometric mean)
logm    <- log(gmat + 1)
clr     <- logm - rowMeans(logm)
aitch   <- dist(clr)                                # Aitchison = Euclidean(CLR)

set.seed(123)
perm <- adonis2(aitch ~ Stage, data = meta_c, permutations = 999)
R2   <- round(perm$R2[1], 3)
pval <- perm$`Pr(>F)`[1]
message("PERMANOVA genus Aitchison ~ Stage (Hospital/T1/T2/FT):"); print(perm)

pca   <- prcomp(clr, center = TRUE, scale. = FALSE)
evals <- pca$sdev^2 / sum(pca$sdev^2)
pcoa  <- data.frame(Axis1 = pca$x[, 1], Axis2 = pca$x[, 2], Stage = meta_c$Stage)

pC <- ggplot(pcoa, aes(Axis1, Axis2, color = Stage, fill = Stage)) +
  stat_ellipse(aes(group = Stage), type = "norm", linetype = 2,
               geom = "polygon", alpha = 0.08, show.legend = FALSE) +
  geom_point(size = 2.2, alpha = 0.85) +
  scale_color_manual(values = pal4,
                     labels = c("Hospital (environ.)", "T1 (admission)",
                                "T2 (discharge)", "FT (full-term)")) +
  scale_fill_manual(values = pal4, guide = "none") +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * evals[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * evals[2]),
       color = NULL,
       title = "C  Community structure separates hospital, T1, T2 and full-term",
       subtitle = sprintf("Aitchison (CLR) · PERMANOVA R² = %.3f, p = %.3f", R2, pval)) +
  theme(legend.position = c(0.01, 0.99), legend.justification = c(0, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.6), color = NA),
        plot.title = element_text(face = "bold", size = 12))

# =====================================================================
# PANEL D — Most abundant hospital genera and their abundance in infants
# =====================================================================
top_hosp <- 20
heatD <- melt_g %>%
  group_by(Stage, Sample, Genus) %>%                 # merge same-named genera
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Stage, Genus) %>%
  summarise(MeanAb = 100 * mean(Abundance), .groups = "drop")

hosp_genera <- heatD %>%
  filter(Stage == "Hospital") %>%
  arrange(desc(MeanAb)) %>% slice_head(n = top_hosp) %>% pull(Genus)
message(sprintf("Top %d hospital genera cover %.1f%% of hospital reads",
                top_hosp, sum(heatD$MeanAb[heatD$Stage == "Hospital" &
                                           heatD$Genus %in% hosp_genera])))

heatD <- heatD %>%
  filter(Genus %in% hosp_genera) %>%
  complete(Stage, Genus, fill = list(MeanAb = 0)) %>%
  mutate(Genus  = factor(Genus, levels = rev(hosp_genera)),
         Fill   = ifelse(MeanAb > 0, MeanAb, NA),     # zeros = not detected (grey)
         Label  = dplyr::case_when(MeanAb == 0  ~ "",
                                   MeanAb < 0.1 ~ "<0.1",
                                   TRUE         ~ sprintf("%.1f", MeanAb)),
         TxtCol = ifelse(!is.na(Fill) & Fill > 0.3, "white", "grey15"))

pD <- ggplot(heatD, aes(Stage, Genus, fill = Fill)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = Label, colour = TxtCol), size = 2.6) +
  scale_colour_identity() +
  scale_fill_gradient(low = "#E8F1F8", high = "#1B4F72", trans = "log10",
                      na.value = "grey92", name = "Mean rel.\nabundance (%)",
                      breaks = c(0.01, 0.1, 1, 10),
                      labels = c("0.01", "0.1", "1", "10")) +
  scale_x_discrete(labels = lab4, expand = c(0, 0)) +
  scale_y_discrete(expand = c(0, 0)) +
  labs(x = NULL, y = NULL,
       title = "D  Top hospital genera across groups") +
  theme(axis.text.y = element_text(face = "italic", size = 9),
        axis.text.x = element_text(size = 8.5),
        axis.line = element_blank(), axis.ticks = element_blank(),
        legend.title = element_text(size = 9), legend.text = element_text(size = 8),
        legend.key.height = unit(0.5, "cm"),
        plot.title = element_text(face = "bold", size = 12))

# =====================================================================
# Compose + export
# =====================================================================
fig <- ((pA | pB) + plot_layout(widths = c(1, 1.3))) /
       ((pC | pD) + plot_layout(widths = c(1.6, 1))) +
  plot_layout(heights = c(1, 1.25))

stem <- "Figure_diversity_reprogramming"
ggsave(paste0(stem, ".svg"),  fig, width = 14, height = 11)
ggsave(paste0(stem, ".png"),  fig, width = 14, height = 11, dpi = 300, bg = "white")
ggsave(paste0(stem, ".tiff"), fig, width = 14, height = 11, dpi = 300,
       bg = "white", compression = "lzw")

# Publication version: no titles/subtitles/captions; auto A, B, C panel tags
strip_text <- function(p) {   # recursive: this patchwork version lacks `&` for ggplot2 4.0
  if (inherits(p, "patchwork")) p$patches$plots <- lapply(p$patches$plots, strip_text)
  p + theme(plot.title = element_blank(), plot.subtitle = element_blank(),
            plot.caption = element_blank(),
            plot.tag = element_text(face = "bold", size = 15))
}
fig_clean <- strip_text(((pA | pB) + plot_layout(widths = c(1, 1.3))) /
                        ((pC | pD) + plot_layout(widths = c(1.6, 1))) +
                          plot_layout(heights = c(1, 1.25))) +
  plot_annotation(tag_levels = "A", title = NULL, subtitle = NULL, caption = NULL)
ggsave(paste0(stem, "_clean.svg"),  fig_clean, width = 14, height = 11)
ggsave(paste0(stem, "_clean.png"),  fig_clean, width = 14, height = 11,
       dpi = 300, bg = "white")
ggsave(paste0(stem, "_clean.tiff"), fig_clean, width = 14, height = 11,
       dpi = 300, bg = "white", compression = "lzw")
message("Saved Figure_diversity_reprogramming{,_clean}.{svg,png,tiff}")
