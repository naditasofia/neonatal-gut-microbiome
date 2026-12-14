# =====================================================================
# Combined Figure: Diversity + Taxonomy (T1 / T2 / FT)
#   A) Alpha diversity (Observed, Shannon, InvSimpson)
#   B) Beta diversity  (Aitchison PCA + PERMANOVA)
#   C) Genus-level community composition (stacked, mean per stage)
#   D) Pathobiont / skin taxa depleted (T1->T2): Staphylococcus, Klebsiella
#   E) Obligate anaerobes expand (T1->T2): Clostridium, Veillonella
#   F) Maturity gap (T2 vs FT): Bacteroides, Blautia, Faecalibacterium, Segatella
# Statistics: T1 and T2 are repeated samples of the same preterm infants, so
#   T1 vs T2 uses paired tests (Wilcoxon signed-rank on complete pairs;
#   PERMANOVA permuted within infant). Comparisons with FT (independent
#   full-term infants) use Wilcoxon rank-sum / unrestricted PERMANOVA.
# Run: Rscript figure_combined.R
# =====================================================================

suppressMessages({
  library(phyloseq); library(readxl); library(dplyr); library(tidyr)
  library(ggplot2);  library(ggpubr); library(patchwork); library(vegan)
  library(permute);  library(RColorBrewer)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).

theme_set(theme_classic(base_size = 12) +
            theme(plot.tag = element_text(face = "bold", size = 15)))
# Lab palette: navy / amber / teal for the T1 / T2 / FT stages (matches the Venn sets)
pal3 <- c("T1" = "#1B4F72", "T2" = "#F39C12", "FT" = "#1ABC9C")
lab3 <- c("T1" = "T1", "T2" = "T2", "FT" = "FT")
labf <- c("T1" = "T1\n(admission)", "T2" = "T2\n(discharge)", "FT" = "FT\n(full-term)")

# ---- Build phyloseq (same logic as neo_illumina_diversity.Rmd) ----
seqtab <- readRDS("seqtab.nochim_Neonatos02_SampleID.rds")
taxa   <- as.data.frame(readRDS("taxa_neonatos02.rds"))
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))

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

sd <- data.frame(sample_data(ps))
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
sample_data(ps) <- sample_data(sd)

ps <- subset_taxa(ps, Kingdom == "Bacteria" &
                    (is.na(Family) | Family != "Mitochondria") &
                    (is.na(Order)  | Order  != "Chloroplast"))
ps <- subset_samples(ps, !is.na(Stage))
ps <- prune_taxa(taxa_sums(ps) > 0, ps)

# ---- Rarefy for alpha diversity only (beta, composition and genus panels
#      use the non-rarefied counts: CLR / relative abundance) ----
min_depth <- min(sample_sums(ps))
set.seed(123)
ps_rar <- rarefy_even_depth(ps, sample.size = min_depth, rngseed = 123,
                            replace = FALSE, trimOTUs = TRUE, verbose = FALSE)

# ---- Stage comparisons (paired T1 vs T2; independent vs FT) ----
stage_p <- function(d, value, a, b) {
  if (setequal(c(a, b), c("T1", "T2"))) {
    w <- d %>% filter(Stage %in% c("T1", "T2")) %>%
      select(PatientID, Stage, v = all_of(value)) %>%
      pivot_wider(names_from = Stage, values_from = v) %>%
      filter(!is.na(T1), !is.na(T2))                
    suppressWarnings(wilcox.test(w$T1, w$T2, paired = TRUE)$p.value)
  } else {
    suppressWarnings(wilcox.test(d[[value]][d$Stage == a],
                                 d[[value]][d$Stage == b])$p.value)
  }
}
p_lab <- function(p) ifelse(p <= 0.05,
                            as.character(cut(p, c(-Inf, 1e-4, 1e-3, 1e-2, 0.05),
                                             labels = c("****", "***", "**", "*"))),
                            sprintf("p = %.2g", p))

stage_pvals <- function(d, facet, value, comparisons, test_value = value) {
  do.call(rbind, lapply(split(d, as.character(d[[facet]])), function(x) {
    top <- max(x[[value]], na.rm = TRUE)
    do.call(rbind, lapply(seq_along(comparisons), function(i) {
      cmp <- comparisons[[i]]
      p   <- stage_p(x, test_value, cmp[1], cmp[2])
      out <- data.frame(group1 = cmp[1], group2 = cmp[2], p = p,
                        p.label = p_lab(p), y.position = top * (1 + 0.1 * i))
      out[[facet]] <- factor(x[[facet]][1], levels = levels(d[[facet]]))
      out
    }))
  }))
}

# =====================================================================
# PANEL A — Alpha diversity
# =====================================================================
alpha <- estimate_richness(ps_rar, measures = c("Observed", "Shannon", "InvSimpson"))
adf <- data.frame(sample_data(ps_rar), alpha)
adf$Stage <- factor(adf$Stage, levels = c("T1", "T2", "FT"))
alpha_long <- adf %>%
  select(SampleID, PatientID, Stage, Observed, Shannon, InvSimpson) %>%
  pivot_longer(c(Observed, Shannon, InvSimpson),
               names_to = "Index", values_to = "Value") %>%
  mutate(Index = factor(Index, levels = c("Observed", "Shannon", "InvSimpson"),
                        labels = c("Observed richness", "Shannon", "Inverse Simpson")))
comps <- list(c("T1", "T2"), c("T2", "FT"), c("T1", "FT"))
pvA   <- stage_pvals(alpha_long, "Index", "Value", comps)

pA <- ggplot(alpha_long, aes(Stage, Value, fill = Stage)) +
  geom_boxplot(width = 0.62, alpha = 0.9, outlier.shape = NA) +
  geom_jitter(aes(color = Stage), width = 0.14, size = 0.9, alpha = 0.7) +
  facet_wrap(~ Index, scales = "free_y") +
  stat_pvalue_manual(pvA, label = "p.label", size = 3, tip.length = 0.01) +
  scale_fill_manual(values = pal3, guide = "none") +
  scale_color_manual(values = pal3, guide = "none") +
  scale_x_discrete(labels = labf) +
  labs(x = NULL, y = "Alpha diversity") +
  theme(strip.text = element_text(face = "bold"))

# =====================================================================
# PANEL B — Beta diversity (Aitchison PCA + pairwise PERMANOVA)
#   Non-rarefied genus counts (CLR is compositional; no rarefaction needed)
# =====================================================================
ps_gen  <- tax_glom(ps, taxrank = "Genus")
gmat    <- as(otu_table(ps_gen), "matrix")
if (taxa_are_rows(ps_gen)) gmat <- t(gmat)
meta_b  <- data.frame(sample_data(ps_gen))
logm    <- log(gmat + 1)
clr     <- logm - rowMeans(logm)

# T1-T2: infants with both samples, permutations restricted within infant;
# vs FT: unrestricted. p adjusted across the three comparisons (BH).
pw_perm <- function(a, b) {
  k <- meta_b$Stage %in% c(a, b)
  m <- meta_b[k, ]; d <- clr[k, , drop = FALSE]
  if (setequal(c(a, b), c("T1", "T2"))) {
    both <- m %>% group_by(PatientID) %>%
      mutate(k = n_distinct(Stage) == 2) %>% pull(k)
    m <- m[both, ]; d <- d[both, , drop = FALSE]
    h <- how(blocks = factor(m$PatientID), nperm = 999)
  } else {
    h <- how(nperm = 999)
  }
  m$Stage <- droplevels(m$Stage)
  set.seed(123)
  r <- adonis2(dist(d) ~ Stage, data = m, permutations = h)
  data.frame(cmp = paste0(a, "–", b), R2 = r$R2[1], p = r$`Pr(>F)`[1])
}
perm <- rbind(pw_perm("T1", "T2"), pw_perm("T2", "FT"), pw_perm("T1", "FT"))
perm$p_adj <- p.adjust(perm$p, "BH")
print(perm)
pca   <- prcomp(clr, center = TRUE, scale. = FALSE)
evals <- pca$sdev^2 / sum(pca$sdev^2)
sco   <- data.frame(Axis1 = pca$x[, 1], Axis2 = pca$x[, 2], Stage = meta_b$Stage)

pB <- ggplot(sco, aes(Axis1, Axis2, color = Stage, fill = Stage)) +
  stat_ellipse(aes(group = Stage), type = "norm", linetype = 2,
               geom = "polygon", alpha = 0.08, show.legend = FALSE) +
  geom_point(size = 1.8, alpha = 0.85) +
  scale_color_manual(values = pal3,
                     labels = c("T1 (admission)", "T2 (discharge)", "FT (full-term)")) +
  scale_fill_manual(values = pal3, guide = "none") +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * evals[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * evals[2]), color = NULL) +
  theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.6), color = NA),
        legend.text = element_text(size = 8))

# =====================================================================
# Genus-level relative abundance (for C-F)
# =====================================================================
ps_rel <- transform_sample_counts(ps_gen, function(x) x / sum(x))
melt_g <- psmelt(ps_rel)
melt_g$Stage <- factor(melt_g$Stage, levels = c("T1", "T2", "FT"))

# PANEL C — mean composition (stacked)
top_n <- 11
top_genera <- melt_g %>% group_by(Genus) %>%
  summarise(m = mean(Abundance), .groups = "drop") %>%
  arrange(desc(m)) %>% slice_head(n = top_n) %>% pull(Genus)
compA <- melt_g %>%
  mutate(GenusTop = ifelse(Genus %in% top_genera, Genus, "Other")) %>%
  group_by(Stage, Sample, GenusTop) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  group_by(Stage, GenusTop) %>%
  summarise(MeanAb = mean(Abundance), .groups = "drop")
compA$GenusTop <- factor(compA$GenusTop, levels = c(top_genera, "Other"))
# Lab genus palette: established cross-figure colours (navy/teal/amber dominant)
# kept consistent with the Venn / Klebsiella / Staph figures; extras harmonised.
genus_pal <- c(
  "Escherichia-Shigella" = "#1B4F72", "Enterobacteriaceae" = "#1ABC9C",
  "Enterococcus"         = "#F39C12", "Klebsiella"         = "#5DADE2",
  "Enterobacter"         = "#117864", "Staphylococcus"     = "#D35400",
  "Clostridium"          = "#7D3C98", "Veillonella"        = "#85929E",
  "Bifidobacterium"      = "#F1C40F", "Bacteroides"        = "#A93226",
  "Proteus"              = "#2E86C1", "Serratia"           = "#AF7AC5")
colsA <- genus_pal[as.character(top_genera)]; names(colsA) <- top_genera
miss  <- is.na(colsA)                       # any unexpected top genus -> harmonised ramp
if (any(miss)) colsA[miss] <- colorRampPalette(c("#1B4F72", "#1ABC9C", "#F39C12"))(sum(miss))
colsA["Other"] <- "grey80"

pC <- ggplot(compA, aes(Stage, MeanAb, fill = GenusTop)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.2) +
  scale_fill_manual(values = colsA, name = "Genus") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),
                     expand = expansion(mult = c(0, 0.02))) +
  scale_x_discrete(labels = labf) +
  labs(x = NULL, y = "Mean relative abundance") +
  guides(fill = guide_legend(ncol = 1, keyheight = unit(0.34, "cm"))) +
  theme(legend.text = element_text(face = "italic", size = 8),
        legend.title = element_text(size = 9),
        legend.key.size = unit(0.34, "cm"))

# PANELS D-F — genus trajectories by role
foc <- melt_g %>%
  filter(Genus %in% c("Staphylococcus", "Klebsiella", "Clostridium", "Veillonella",
                      "Bacteroides", "Blautia", "Faecalibacterium", "Segatella")) %>%
  mutate(Pct = 100 * Abundance,
         Log2Ab = log2(Abundance + 1e-5))   # test scale: fold change, not % points

make_block <- function(genera, comparisons) {
  d <- foc %>% filter(Genus %in% genera)
  d$Genus <- factor(d$Genus, levels = genera)
  ggplot(d, aes(Stage, Pct, fill = Stage)) +
    geom_boxplot(width = 0.62, alpha = 0.9, outlier.shape = NA) +
    geom_jitter(aes(color = Stage), width = 0.14, size = 0.8, alpha = 0.7) +
    facet_wrap(~ Genus, scales = "free_y", nrow = 1) +
    # paired T1-T2 signed-rank on log2 so each infant weighs by fold change;
    # rank-sum vs FT is unchanged by the monotone log transform
    stat_pvalue_manual(stage_pvals(d, "Genus", "Pct", comparisons, test_value = "Log2Ab"),
                       label = "p.label", size = 3, tip.length = 0.01) +
    scale_fill_manual(values = pal3, guide = "none") +
    scale_color_manual(values = pal3, guide = "none") +
    scale_x_discrete(labels = lab3) +
    labs(x = NULL, y = "Rel. abundance (%)") +
    theme(strip.text = element_text(face = "bold.italic", size = 10))
}

pD <- make_block(c("Staphylococcus", "Klebsiella"), list(c("T1", "T2")))
pE <- make_block(c("Clostridium", "Veillonella"), list(c("T1", "T2")))
pF <- make_block(c("Bacteroides", "Blautia", "Faecalibacterium", "Segatella"),
                 list(c("T2", "FT")))

# =====================================================================
# Compose + export  (auto A–F tags; panel descriptions and statistics go
# in the figure legend)
# =====================================================================
fig <- pA / (pB | pC) / (pD | pE) / pF +
  plot_layout(heights = c(1, 1.25, 1, 1)) +
  plot_annotation(tag_levels = "A")

ggsave("Figure_combined_diversity_taxonomy.svg",  fig, width = 13, height = 17)
ggsave("Figure_combined_diversity_taxonomy.png",  fig, width = 13, height = 17,
       dpi = 300, bg = "white")
ggsave("Figure_combined_diversity_taxonomy.tiff", fig, width = 13, height = 17,
       dpi = 300, bg = "white", compression = "lzw")
message("Saved Figure_combined_diversity_taxonomy.{svg,png,tiff}")

# Publication version (_clean): same layout, with the per-contrast PERMANOVA
# printed in panel B (as in Figure_functional_reprogramming_clean)
perm_txt <- paste(sprintf("%s: R² = %.3f, %s", sub("–", " vs ", perm$cmp), perm$R2,
                          ifelse(perm$p_adj <= 0.001, "p ≤ 0.001",   # floor with 999 permutations
                                 sprintf("p = %.3f", perm$p_adj))),
                  collapse = "\n")
pB_clean <- pB + annotate("label", x = -Inf, y = Inf, hjust = 0, vjust = 1, size = 3,
                          lineheight = 0.95, label = perm_txt,
                          fill = scales::alpha("white", 0.8), label.size = 0)
fig_clean <- pA / (pB_clean | pC) / (pD | pE) / pF +
  plot_layout(heights = c(1, 1.25, 1, 1)) +
  plot_annotation(tag_levels = "A")

ggsave("Figure_combined_diversity_taxonomy_clean.svg",  fig_clean, width = 13, height = 17)
ggsave("Figure_combined_diversity_taxonomy_clean.png",  fig_clean, width = 13, height = 17,
       dpi = 300, bg = "white")
ggsave("Figure_combined_diversity_taxonomy_clean.tiff", fig_clean, width = 13, height = 17,
       dpi = 300, bg = "white", compression = "lzw")
message("Saved Figure_combined_diversity_taxonomy_clean.{svg,png,tiff}")
