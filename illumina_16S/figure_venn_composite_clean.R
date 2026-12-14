# =====================================================================
# Composite publication figure (clean): shared ASVs between hospital & infant gut
#   A) 4-set Venn (T1 / T2 / FT / Hospital), ASV level
#   B) The 49 shared-core ASVs per hospital sample (stacked, by genus)
#   C) The same 49 ASVs in infant groups (T1 / T2 / FT), faceted; samples that carry
#      none of the 49 are dropped (only sharing samples shown)
# No titles/subtitles/captions; panel descriptions go in the figure legend.
# Run: Rscript figure_venn_composite_clean.R
# =====================================================================
suppressMessages({
  library(readxl); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork); library(ggVennDiagram); library(svglite)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).

# ---- Build read table + group labels (same rules as the Venn) ----
seqtab <- readRDS("seqtab.nochim_Neonatos02_SampleID.rds")
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))
md$SampleID <- as.character(md$SampleID)

# seqtab rows are already SampleIDs (no tube-name translation needed)
stopifnot(all(rownames(seqtab) %in% md$SampleID))
nn <- rownames(seqtab); colnames(seqtab) <- paste0("ASV", seq_len(ncol(seqtab)))
mdm <- md[match(nn, md$SampleID), ]
grp <- dplyr::case_when(
  grepl("MOCK|ZYMO|CNEG|NEG|CTRL", nn, ignore.case = TRUE)   ~ NA_character_,
  grepl("HOSP", nn, ignore.case = TRUE)                      ~ "Hospital",
  grepl("^[0-9]+T$", nn)                                     ~ "FT",
  grepl("^M", nn) & mdm$Timepoint == "T1"                    ~ "T1",
  grepl("^M", nn) & mdm$Timepoint == "T2"                    ~ "T2",
  TRUE                                                       ~ NA_character_)
keep <- !is.na(grp); seqtab <- seqtab[keep, ]; grp <- grp[keep]
tot <- rowSums(seqtab)

# ---- ASV presence sets per group + 49 shared core ----
asv_sets <- lapply(c("T1", "T2", "FT", "Hospital"), function(g) {
  sub <- seqtab[grp == g, , drop = FALSE]; colnames(sub)[colSums(sub) > 0]
})
names(asv_sets) <- c("T1", "T2", "FT", "Hospital")
core <- read.csv("venn_core_shared_all.csv", stringsAsFactors = FALSE)  # ASV, Phylum, Family, Genus

gen_levels <- c("Escherichia-Shigella", "Enterobacteriaceae", "Enterococcus",
                "Klebsiella", "Enterobacter", "Staphylococcus",
                "Clostridium", "Veillonella")
pal <- c("Escherichia-Shigella" = "#1B4F72", "Enterobacteriaceae" = "#1ABC9C",
         "Enterococcus"         = "#F39C12", "Klebsiella"         = "#5DADE2",
         "Enterobacter"         = "#117864", "Staphylococcus"     = "#D35400",
         "Clostridium"          = "#7D3C98", "Veillonella"        = "#85929E")
set_col <- c("T1" = "#1B4F72", "T2" = "#F39C12",
             "FT" = "#1ABC9C", "Hospital" = "#85929E")
tag_theme <- theme(plot.tag = element_text(face = "bold", size = 15))

# ---- Panel A: Venn ----
pA <- ggVennDiagram(asv_sets, label = "count", label_alpha = 0,
                    set_color = set_col, edge_size = 0.7, label_size = 3) +
  scale_fill_gradient(low = "#F4F6F7", high = "#AED6F1", guide = "none") +
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  tag_theme + theme(legend.position = "none")

# ---- Long table of the 49 core ASVs (relative abundance) ----
sub <- seqtab[, core$ASV, drop = FALSE]
df  <- as.data.frame(sub); df$SampleID <- rownames(df); df$Group <- grp
long <- pivot_longer(df, c(-SampleID, -Group), names_to = "ASV", values_to = "count") |>
  left_join(core[, c("ASV", "Genus")], by = "ASV") |>
  mutate(relab = 100 * count / tot[SampleID]) |>
  filter(count > 0)
long$Genus <- factor(long$Genus, levels = gen_levels)
long <- long |> arrange(Genus, desc(relab))
long$ASV <- factor(long$ASV, levels = unique(long$ASV))

# ---- Panel B: per hospital sample ----
hb <- long |> filter(Group == "Hospital")
hb_ord <- hb |> group_by(SampleID) |> summarise(s = sum(relab)) |> arrange(desc(s)) |> pull(SampleID)
hb$SampleID <- factor(hb$SampleID, levels = hb_ord)
# Sampling sites (see Methods, Environmental sampling)
hosp_site <- c("1HOSP" = "NICU refrigerator", "2HOSP" = "IMCU refrigerator",
               "3HOSP" = "NICU incubator door", "4HOSP" = "NICU nursing countertop",
               "5HOSP" = "NICU sink", "6HOSP" = "IMCU entrance sink",
               "7HOSP" = "IMCU nursing countertop", "8HOSP" = "IMCU incubator surface",
               "9HOSP" = "IMCU incubator fan", "10HOSP" = "IMCU ventilation grate")
stopifnot(all(levels(hb$SampleID) %in% names(hosp_site)))
pB <- ggplot(hb, aes(SampleID, relab, fill = Genus, group = ASV)) +
  geom_col(colour = "white", linewidth = 0.12, width = 0.9) +
  scale_fill_manual(values = pal, drop = FALSE, limits = gen_levels) +
  scale_x_discrete(labels = hosp_site) +
  labs(x = NULL, y = "% of sample reads") +
  theme_classic(base_size = 11) + tag_theme +
  theme(axis.text.x = element_text(size = 8, angle = 35, hjust = 1),
        legend.position = "none")

# ---- Panel C: infant groups (T1, T2, FT), only samples that share >=1 core ASV ----
cg <- long |> filter(Group != "Hospital")
cg$Group <- factor(cg$Group, levels = c("T1", "T2", "FT"))
cg_ord <- cg |> group_by(Group, SampleID) |> summarise(s = sum(relab), .groups = "drop") |>
  arrange(Group, desc(s)) |> pull(SampleID)
cg$SampleID <- factor(cg$SampleID, levels = unique(cg_ord))
ns <- cg |> distinct(Group, SampleID) |> count(Group)   # n sharing samples / group
grp_tot <- table(grp)
ns$lab <- sprintf("%s (%d/%d)", ns$Group, ns$n, grp_tot[as.character(ns$Group)])
cg <- cg |> left_join(ns[, c("Group", "lab")], by = "Group")
cg$lab <- factor(cg$lab, levels = ns$lab[order(match(ns$Group, c("T1","T2","FT")))])
pC <- ggplot(cg, aes(SampleID, relab, fill = Genus, group = ASV)) +
  geom_col(colour = "white", linewidth = 0.1, width = 0.95) +
  facet_grid(~ lab, scales = "free_x", space = "free_x") +
  scale_fill_manual(values = pal, drop = FALSE, limits = gen_levels) +
  labs(x = NULL, y = "% of sample reads") +
  theme_classic(base_size = 11) + tag_theme +
  theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(),
        panel.spacing = unit(0.3, "lines"),
        strip.background = element_rect(fill = "grey92", colour = NA),
        strip.text = element_text(face = "bold", size = 9),
        legend.position = "bottom")

# ---- Compose ----
fig <- (pA | pB) / pC +
  plot_layout(heights = c(1, 0.9), guides = "collect") +
  plot_annotation(tag_levels = "A", theme = theme(legend.position = "bottom"))

ggsave("Figure_venn_composite_clean.svg",  fig, width = 12, height = 9.5)
ggsave("Figure_venn_composite_clean.png",  fig, width = 12, height = 9.5, dpi = 300, bg = "white")
ggsave("Figure_venn_composite_clean.tiff", fig, width = 12, height = 9.5, dpi = 300,
       compression = "lzw", bg = "white")
cat("Wrote Figure_venn_composite_clean.{svg,png,tiff}\n")
print(ns)
