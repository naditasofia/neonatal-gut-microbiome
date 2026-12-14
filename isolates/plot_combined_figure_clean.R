# Figure: phylogeny of the neonatal isolates and activity of their cell-free
# supernatants against three Klebsiella pneumoniae isolates.
#
#   A  ML phylogeny (GTDB bac120 markers) of the study isolates.
#   B  Planktonic growth inhibition: bar = mean, point = biological replicate.
#   C  Biofilm formation (OD595) under selected supernatants.
#   Supplementary: antiSMASH BGCs of the donors, CARD genes of the targets.
#
# Panel A shows all sequenced isolates with the clonal groups marked; B and C
# show one isolate per clonal group (data/clonal_groups.csv, written by
# dereplicate_genomes.R).
#
# Input : data/{clonal_groups.csv, strain_manifest.tsv, mlst_all.tsv,
#         neo_bac120.treefile, isolate_patient.csv,
#         inhibition_by_replicate.csv,
#         biofilm_OD595_raw.csv, antismash_regions.csv, abricate_combined.tsv}
# Output: figures/Figure_Neo_combined_clean.{svg,png}
#         figures/Figure_Neo_supplementary_clean.{svg,png}
#
# Run with the repository root as the working directory.

if (!dir.exists("data"))
  stop("Run this script with the repository root as the working directory.")
dir.create("figures", showWarnings = FALSE)

suppressMessages({
  library(ape); library(dplyr); library(tidyr); library(readr)
  library(stringr); library(ggplot2); library(patchwork); library(ggnewscale)
})

BG <- "#FFFFFF"; TEXT <- "#1C1C1C"; MUTED <- "#5D6D7E"
EMPTY <- "#EEF1F2"
RAMP  <- c("#DCE7EF", "#8FB4CC", "#4E86AC", "#2A6690", "#1B4F72")

BASE <- 16

SP_COL <- c("C. butyricum"    = "#2E86C1",
            "E. coli"         = "#1ABC9C",
            "Bifidobacterium" = "#F39C12",
            "E. faecalis"     = "#8E44AD",
            "C. perfringens"  = "#D35400",
            "E. intestinihominis" = "#CC6677",
            "not assigned"    = "#95A5A6",
            "control"         = "#7F8C8D")

# Display names that differ from the GTDB R232 assignment.
SP_RENAME <- c("Sarcina perfringens" = "Clostridium perfringens")

TARGETS <- c("15k2", "20k2", "22k1")
target_lab <- c("15k2" = "15k2 (B13)  ST584",
                "20k2" = "20k2 (B12)  ST4387",
                "22k1" = "22k1 (B11)  ST268")
target_lab_b <- sub("\\) ", ")\n", target_lab)

sn_map <- c(SN1 = "B1",  SN2 = "B2",  SN3 = "B3",  SN4 = "B4",  SN5 = "B5",
            SN6 = "B6",  SN7 = "B7",  SN8 = "B8",  SN12 = "B23",
            SN15 = "B16", SN16 = "B17", SN17 = "B18")
SN_DROP  <- c("SN1", "SN5")

clo  <- read_csv("data/clonal_groups.csv", show_col_types = FALSE)
REPS <- clo$sample_id[clo$is_representative]
CLONES <- setdiff(clo$sample_id, REPS)

SN_SHOWN <- setdiff(names(sn_map), SN_DROP)
SN_SHOWN <- SN_SHOWN[sn_map[SN_SHOWN] %in% REPS]

man  <- read_tsv("data/strain_manifest.tsv", show_col_types = FALSE)
mlst <- strsplit(readLines("data/mlst_all.tsv"), "\t") %>%
  vapply(function(x) x[1:3], character(3)) %>% t() %>% as.data.frame() %>%
  setNames(c("sample_id", "scheme", "st")) %>%
  mutate(st_lab = ifelse(scheme == "-" | !grepl("^[0-9]+$", st), "", paste0("ST", st)))

info <- man %>% left_join(mlst, by = "sample_id") %>%
  mutate(species  = recode(species_gtdb_r232, !!!SP_RENAME),
         sp_short = sub("^(\\w)\\w+ ", "\\1. ", species),
         tip_lab  = str_trim(paste0(sample_id, "  ", strain, "  ", st_lab)),
         is_donor = sample_id %in% sn_map[SN_SHOWN],
         is_target = sample_id %in% c("B11", "B12", "B13"),
         col = ifelse(is_donor & sp_short %in% names(SP_COL),
                      SP_COL[sp_short], TEXT),
         role = case_when(is_target ~ "assay target",
                          is_donor  ~ "supernatant donor",
                          TRUE ~ NA_character_))

# ------------------------------------------------------------------ panel A --
# All sequenced isolates are shown. Clonal groups come from the whole-genome
# Mash clustering in data/clonal_groups.csv, not from the tree: bac120 cannot
# separate clones from distinct strains (B11/B12/B13 have zero-length branches
# but three sequence types), so groups are drawn as shaded bands + brackets.
tree <- read.tree("data/neo_bac120.treefile")
tree <- drop.tip(tree, grep("^RS_", tree$tip.label, value = TRUE))
grDevices::pdf(NULL); plot.phylo(tree, plot = FALSE)
pp <- get("last_plot.phylo", envir = ape::.PlotPhyloEnv); grDevices::dev.off()

# Donor isolates as listed in Supplementary Table S2 (13 supernatants of
# preterm-cohort origin). The patient column is kept in the file but not plotted.
pat <- read_csv("data/isolate_patient.csv", show_col_types = FALSE)

ROLE_LEV <- c("assay target", "supernatant donor, shown in B",
              "supernatant donor, not shown in B", "clonal group")
edges <- as.data.frame(tree$edge) %>% setNames(c("parent", "child")) %>%
  mutate(x = pp$xx[parent], xend = pp$xx[child], y = pp$yy[child], yend = pp$yy[child])
verts <- edges %>% group_by(parent) %>%
  summarise(x = first(x), xend = first(x), y = min(yend), yend = max(yend), .groups = "drop")
tips <- tibble(sample_id = tree$tip.label,
               x = pp$xx[seq_along(tree$tip.label)],
               y = pp$yy[seq_along(tree$tip.label)]) %>%
  left_join(info, by = "sample_id") %>%
  left_join(select(clo, sample_id, clonal_group, min_ani_within), by = "sample_id") %>%
  mutate(any_donor = sample_id %in% pat$sample_id,
         col  = ifelse(any_donor & sp_short %in% names(SP_COL), SP_COL[sp_short], TEXT),
         role = factor(case_when(is_target ~ ROLE_LEV[1],
                                 is_donor  ~ ROLE_LEV[2],
                                 any_donor ~ ROLE_LEV[3]), levels = ROLE_LEV))
sup <- tibble(node = seq_len(tree$Nnode) + Ntip(tree), lab = tree$node.label) %>%
  separate(lab, c("alrt", "boot"), sep = "/", fill = "right", convert = TRUE) %>%
  filter(!is.na(alrt), !is.na(boot), alrt >= 80, boot >= 95) %>%
  mutate(x = pp$xx[node], y = pp$yy[node])

xmax <- max(pp$xx)
X_SP <- xmax * 1.90; X_ROLE <- xmax * 2.62; X_BR <- xmax * 2.74
X_END <- xmax * 2.85

# Clonal groups must be contiguous in the tree to be drawn as one bracket.
clon <- tips %>% filter(!is.na(clonal_group)) %>% group_by(clonal_group) %>%
  summarise(ymin = min(y), ymax = max(y), n = n(), ani = first(min_ani_within),
            col = first(col), .groups = "drop")
stopifnot(all(clon$ymax - clon$ymin + 1 == clon$n))

# Legend key: the "clonal group" entry is drawn as the shaded band + side bar
# used in the panel; every other entry is the usual point.
key_role <- function(data, params, size) {
  if (isTRUE(data$size > 6))
    grid::grobTree(
      grid::rectGrob(x = 0.42, width = 0.84, height = 0.8,
                     gp = grid::gpar(fill = "#DCE9F4", col = NA)),
      grid::rectGrob(x = 0.92, width = 0.16, height = 0.8,
                     gp = grid::gpar(fill = "#2E86C1", col = NA)))
  else draw_key_point(data, params, size)
}

pA <- ggplot() +
  geom_rect(data = clon, aes(xmin = xmax * 1.01, xmax = X_BR, ymin = ymin - 0.45,
                             ymax = ymax + 0.45, fill = col), alpha = 0.13) +
  scale_fill_identity() +
  geom_segment(data = verts, aes(x, y, xend = xend, yend = yend),
               colour = TEXT, linewidth = 0.8) +
  geom_segment(data = edges, aes(x, y, xend = xend, yend = yend),
               colour = TEXT, linewidth = 0.8) +
  geom_point(data = sup, aes(x, y), size = 2.6, colour = "#1B4F72") +
  geom_text(data = tips, aes(xmax * 1.04, y, label = tip_lab, colour = col),
            hjust = 0, size = BASE * 0.29, fontface = "bold") +
  geom_text(data = tips, aes(X_SP, y, label = sp_short),
            hjust = 0, size = BASE * 0.26, colour = MUTED, fontface = "italic") +
  geom_point(data = subset(tips, !is.na(role)),
             aes(x = X_ROLE, y = y, shape = role, colour = col), size = 3.6, stroke = 1.1,
             show.legend = TRUE, key_glyph = key_role) +
  geom_segment(data = clon, aes(x = X_BR, xend = X_BR, y = ymin - 0.45, yend = ymax + 0.45,
                                colour = col), linewidth = 1.6) +
  scale_colour_identity() +
  scale_shape_manual(values = setNames(c(15, 17, 2, 15), ROLE_LEV), name = NULL, drop = FALSE) +
  scale_x_continuous(limits = c(-xmax * 0.02, X_END), expand = expansion(0)) +
  scale_y_continuous(expand = expansion(add = c(1.3, 0.3))) +
  annotate("segment", x = 0, xend = 0.1, y = 0.1, yend = 0.1,
           colour = TEXT, linewidth = 0.9) +
  annotate("text", x = 0.05, y = 0.55, label = "0.1",
           size = BASE * 0.26, colour = TEXT) +
  guides(shape = guide_legend(nrow = 2, byrow = TRUE, override.aes = list(
    colour = c(TEXT, TEXT, TEXT, "#BFD9EC"), size = c(3.6, 3.6, 3.6, 7)))) +
  theme_void(base_size = BASE) +
  theme(plot.background = element_rect(fill = BG, colour = NA),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.text   = element_text(size = BASE * 0.78, colour = TEXT),
        legend.key.size = unit(BASE, "pt"),
        plot.margin   = margin(6, 4, 6, 6))

# ------------------------------------------------------------- heat helper ---
heat <- function(d, legend_name, binary = FALSE, xang = 0) {
  ord_r <- d %>% filter(n > 0) %>% count(row, name = "k") %>% arrange(k, row)
  d <- d %>% mutate(row = factor(row, levels = ord_r$row),
                    col = factor(col, levels = unique(d$col[order(d$ord)])),
                    fill_n = ifelse(n == 0, NA_real_, n))
  ggplot(d, aes(col, row, fill = fill_n)) +
    geom_tile(colour = BG, linewidth = 0.7) +
    { if (!binary) geom_text(data = subset(d, n >= 2), aes(label = n),
                             colour = "white", size = BASE * 0.26, fontface = "bold") } +
    scale_fill_gradientn(colours = if (binary) RAMP[3] else RAMP, na.value = EMPTY,
                         name = legend_name, limits = c(1, max(d$n)),
                         breaks = seq(1, max(d$n)),
                         guide = if (binary) "none" else "colourbar") +
    labs(x = NULL, y = NULL) +
    theme_minimal(base_size = BASE) +
    theme(plot.background  = element_rect(fill = BG, colour = NA),
          panel.background = element_rect(fill = BG, colour = NA),
          panel.grid       = element_blank(),
          axis.text.x      = element_text(angle = xang, hjust = if (xang) 1 else 0.5,
                                          size = BASE * 0.80, colour = TEXT),
          axis.text.y      = element_text(size = BASE * 0.80, colour = TEXT),
          axis.ticks       = element_blank(),
          legend.position  = "right", legend.key.width = unit(12, "pt"),
          legend.title     = element_text(size = BASE * 0.85, colour = TEXT),
          legend.text      = element_text(size = BASE * 0.80, colour = TEXT),
          plot.margin      = margin(6, 6, 4, 6))
}

# --------------------------------------------------- supplementary panels ----
CLOS <- intersect(c("B2", "B3", "B6", "B7", "B8", "B23"), REPS)
ECOL <- intersect(c("B16", "B17", "B18"), REPS)
bgc <- read_csv("data/antismash_regions.csv", show_col_types = FALSE) %>%
  filter(sample %in% c(CLOS, ECOL)) %>%
  separate_rows(products, sep = ";") %>%
  count(sample_id = sample, products, name = "n") %>%
  complete(sample_id = c(CLOS, ECOL), products, fill = list(n = 0)) %>%
  left_join(info, by = "sample_id") %>%
  transmute(row = products, col = tip_lab, ord = match(sample_id, c(CLOS, ECOL)), n)
pB <- heat(bgc, "regions", xang = 45)

KLEB <- c("B13", "B12", "B11")
amr <- read_tsv("data/abricate_combined.tsv", show_col_types = FALSE) %>%
  rename(file = `#FILE`) %>%
  mutate(sample_id = sub("\\.fasta$", "", basename(file))) %>%
  filter(DATABASE == "card", sample_id %in% KLEB) %>%
  group_by(sample_id, GENE) %>% summarise(n = 1, .groups = "drop") %>%
  complete(sample_id = KLEB, GENE, fill = list(n = 0)) %>%
  left_join(info, by = "sample_id") %>%
  transmute(row = str_replace(GENE, "^Klebsiella_pneumoniae_", ""),
            col = tip_lab, ord = match(sample_id, KLEB), n)
pC <- heat(amr, "present", binary = TRUE, xang = 45)

# ------------------------------------------------------------- in vitro ------
sn_species <- function(sn) {
  g <- unname(sn_map[sn])
  sp <- info$sp_short[match(g, info$sample_id)]
  ifelse(sn == "SN18", "Bifidobacterium", ifelse(is.na(sp), "not assigned", sp))
}
sn_label <- function(sn) {
  g <- unname(sn_map[sn])
  st <- info$strain[match(g, info$sample_id)]
  ifelse(is.na(g), sn, paste0(sn, "  ·  ", g, " ", st))
}

rep_f <- "data/inhibition_by_replicate.csv"
if (!file.exists(rep_f))
  stop("Missing ", rep_f, " -- run prep_inhibition_replicates.R first.")

inh_rep <- read_csv(rep_f, show_col_types = FALSE) %>%
  filter(strain %in% TARGETS, condition %in% SN_SHOWN) %>%
  mutate(species = sn_species(condition),
         sn_lab  = sn_label(condition),
         target  = factor(unname(target_lab_b[strain]), levels = unname(target_lab_b)))

ordn <- inh_rep %>% group_by(sn_lab) %>%
  summarise(m = mean(inhibition_pct), .groups = "drop") %>% arrange(desc(m))
inh_rep <- inh_rep %>% mutate(sn_lab = factor(sn_lab, levels = ordn$sn_lab))

inh_mean <- inh_rep %>% group_by(target, sn_lab, species) %>%
  summarise(m = mean(inhibition_pct), sd = sd(inhibition_pct),
            n = n(), .groups = "drop")

pD <- ggplot(inh_mean, aes(m, sn_lab, fill = species)) +
  geom_col(width = 0.62, alpha = 0.9) +
  geom_point(data = inh_rep, aes(inhibition_pct, sn_lab),
             position = position_jitter(width = 0, height = 0.13, seed = 1),
             inherit.aes = FALSE, size = 2.6, shape = 21,
             fill = "white", colour = TEXT, stroke = 0.7) +
  facet_wrap(~ target, ncol = 1) +
  scale_fill_manual(values = SP_COL, name = "donor\nspecies",
                    breaks = c("C. butyricum", "E. coli", "C. perfringens")) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.06))) +
  labs(x = "growth inhibition (% of control AUC)", y = NULL) +
  theme_minimal(base_size = BASE) +
  theme(plot.background = element_rect(fill = BG, colour = NA),
        panel.background = element_rect(fill = BG, colour = NA),
        panel.grid.major.x = element_line(colour = "#E6EAEC", linewidth = 0.35),
        panel.grid.major.y = element_blank(), panel.grid.minor = element_blank(),
        panel.spacing.y = unit(14, "pt"),
        strip.text = element_text(face = "bold", size = BASE * 0.85, colour = TEXT,
                                  lineheight = 1.05, margin = margin(2, 0, 5, 0)),
        axis.text.x = element_text(size = BASE * 0.80, colour = TEXT),
        axis.text.y = element_text(size = BASE * 0.85, colour = TEXT),
        axis.title.x = element_text(size = BASE * 0.85, colour = TEXT,
                                    margin = margin(8, 0, 0, 0)),
        legend.position = "right",
        legend.key.size = unit(BASE, "pt"),
        legend.title = element_text(size = BASE * 0.85, colour = TEXT),
        legend.text = element_text(size = BASE * 0.80, colour = TEXT),
        plot.margin = margin(6, 6, 4, 46))

od <- read_csv("data/biofilm_OD595_raw.csv", show_col_types = FALSE) %>%
  filter(strain %in% TARGETS,
         condicion %in% c("Cpos", "CATB", "Cneg", SN_SHOWN))
blank <- od %>% filter(condicion == "Cneg") %>%
  group_by(strain) %>% summarise(blank = mean(OD), .groups = "drop")
bio <- od %>% left_join(blank, by = "strain") %>% filter(condicion != "Cneg") %>%
  mutate(OD_corr = OD - blank,
         origin = ifelse(condicion %in% c("Cpos", "CATB"), "control",
                         sn_species(condicion)),
         cond_lab = ifelse(condicion %in% c("Cpos", "CATB"), condicion,
                           sub("  ·  ", "\n", sn_label(condicion))),
         strain = factor(target_lab[strain], levels = target_lab))
clev <- c("Cpos", "CATB",
          na.omit(unique(bio$cond_lab[match(intersect(c("SN2","SN8","SN16","SN17"),
                                                      SN_SHOWN), bio$condicion)])))
bio$cond_lab <- factor(bio$cond_lab, levels = clev)
means <- bio %>% group_by(strain, cond_lab, origin) %>%
  summarise(m = mean(OD_corr), .groups = "drop")

pE <- ggplot(bio, aes(cond_lab, OD_corr, colour = origin)) +
  geom_hline(data = means %>% filter(cond_lab == "Cpos"), aes(yintercept = m),
             linetype = "dashed", colour = MUTED, linewidth = 0.5) +
  geom_violin(aes(fill = origin), colour = NA, alpha = 0.20,
              scale = "width", width = 0.75, trim = TRUE, bw = "nrd0") +
  scale_fill_manual(values = SP_COL, guide = "none") +
  geom_point(position = position_jitter(width = 0.12, height = 0, seed = 1),
             size = 1.8, alpha = 0.85) +
  geom_crossbar(data = means, aes(y = m, ymin = m, ymax = m),
                width = 0.55, linewidth = 0.6, fatten = 0) +
  facet_wrap(~ strain, nrow = 1) +
  scale_colour_manual(values = SP_COL, name = "supernatant\norigin",
                      breaks = c("C. butyricum", "E. coli", "control")) +
  labs(x = NULL, y = expression(OD[595]~(corr.))) +
  theme_minimal(base_size = BASE) +
  theme(plot.background = element_rect(fill = BG, colour = NA),
        panel.background = element_rect(fill = BG, colour = NA),
        panel.grid.major.y = element_line(colour = "#E6EAEC", linewidth = 0.35),
        panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
        strip.text = element_text(face = "bold", size = BASE * 0.85, colour = TEXT),
        axis.text.x = element_text(size = BASE * 0.78, colour = TEXT, lineheight = 0.95),
        axis.text.y = element_text(size = BASE * 0.80, colour = TEXT),
        axis.title.y = element_text(size = BASE * 0.85, colour = TEXT),
        legend.position = "right",
        legend.key.size = unit(BASE, "pt"),
        legend.title = element_text(size = BASE * 0.85, colour = TEXT),
        legend.text = element_text(size = BASE * 0.80, colour = TEXT),
        plot.margin = margin(6, 6, 4, 6))

# ------------------------------------------------------------------ layout ---
design_main <- "
AAB
AAB
CCC
"
tag_theme <- theme(plot.tag = element_text(face = "bold", size = BASE * 1.3,
                                           colour = TEXT, family = "serif"),
                   plot.tag.position = c(0, 1))

# Panel A is wrapped so that its bottom legend stays inside its own cell and
# does not shorten the plotting area of panel B.
fig <- (wrap_elements(full = pA) + tag_theme) + pD + pE +
  plot_layout(design = design_main, heights = c(1, 1, 1.05)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.background = element_rect(fill = BG, colour = NA)) & tag_theme

ggsave("figures/Figure_Neo_combined_clean.svg", fig, width = 17, height = 11.5,
       device = svglite::svglite)
ggsave("figures/Figure_Neo_combined_clean.png", fig, width = 17, height = 11.5,
       dpi = 300, bg = BG)

figS <- pB + pC + plot_layout(widths = c(0.8, 1)) +
  plot_annotation(tag_levels = "A") &
  theme(plot.background = element_rect(fill = BG, colour = NA)) & tag_theme
ggsave("figures/Figure_Neo_supplementary_clean.svg", figS, width = 12, height = 9,
       device = svglite::svglite)
ggsave("figures/Figure_Neo_supplementary_clean.png", figS, width = 12, height = 9,
       dpi = 300, bg = BG)

cat("tree tips:", Ntip(tree),
    "| SN shown:", paste(levels(inh_rep$sn_lab), collapse = "; "),
    "| replicates per SN x target:",
    paste(range(inh_mean$n), collapse = "-"),
    "| biofilm conditions:", n_distinct(bio$condicion), "\n")
