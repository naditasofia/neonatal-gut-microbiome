# antiSMASH (BGC) and gutSMASH (metabolic gene cluster) profiles of the
# non-Klebsiella isolates.
#
# Both tools were run upstream in the wgs_pipeline char20 module; this script
# only reads their summary tables, so nothing here re-runs the predictions.
# The char20 module covered exactly B1-B10 and B14-B23, i.e. every isolate
# except the three Klebsiella.
#
# Clonally dereplicated like the other per-isolate figures: of those 20, only
# the representatives in clonal_groups.csv (dereplicate_genomes.R) are plotted,
# which leaves 11. Clonal copies would otherwise repeat a near-identical column
# and make a cluster class look more widespread than it is.
#
# Species labels come from the GTDB-Tk R232 classification (gtdbtk_out/).
# Colour: lab identity palette, single-hue sequential ramp (magnitude).
# White background and default sans font, as in Figure 5.
# The two tools are written out as separate supplementary figures (antiSMASH
# first; gutSMASH to follow) so each fits the page.
# Counts are small (1-4) and the palest step falls below 3:1 against the
# surface, so every cell >= 2 is directly labelled and the underlying matrices
# are written out as CSV.

# Paths below are relative to the results-isolates/ folder; run with that as the
# working directory (RStudio: Session > Set Working Directory > To Source File
# Location). The original analysis used an absolute setwd() to the project root.
if (!dir.exists("data"))
  stop("Run this script with results-isolates/ as the working directory.")

library(dplyr); library(tidyr); library(readr); library(ggplot2); library(patchwork)

PRIMARY <- "#1B4F72"; BG <- "#FFFFFF"; TEXT <- "#1C1C1C"
RAMP    <- c("#8FB4CC", "#4E86AC", "#2A6690", PRIMARY)   # counts 1..4, light->dark
EMPTY   <- "#F4F6F7"                                     # class absent (count 0)

# ---- inputs -----------------------------------------------------------------
an_f <- "data/antismash_regions.csv"
gs_f <- "data/gutsmash_clusters.csv"
stopifnot(!is.na(an_f), !is.na(gs_f))

# One isolate per clonal group; the dropped members are listed in the same file.
reps <- read_csv("data/clonal_groups.csv", show_col_types = FALSE) %>%
  filter(is_representative)

meta <- read_csv("data/strain_metadata.csv", show_col_types = FALSE)

gtdb <- read_tsv("data/gtdbtk.bac120.summary.tsv", show_col_types = FALSE) %>%
  transmute(sample_id = user_genome,
            species = sub(".*;s__", "", classification))

# ---- long count tables ------------------------------------------------------
antismash <- read_csv(an_f, show_col_types = FALSE) %>%
  separate_rows(products, sep = ";") %>%
  count(sample_id = sample, class = products, name = "n")

gutsmash <- read_csv(gs_f, show_col_types = FALSE) %>%
  count(sample_id = sample, class = product, name = "n")

# Assert on the char20 input set first, then dereplicate, so a change upstream
# is caught rather than silently absorbed by the clonal filter.
isolates <- sort(union(antismash$sample_id, gutsmash$sample_id))
stopifnot(length(isolates) == 20, !any(c("B11","B12","B13") %in% isolates))
isolates <- intersect(isolates, reps$sample_id)
# Not shown in the paper figures: the PB isolates (B10 PB_25, B21 PB_11) and the
# TEA isolates (B19 TEA_32, B22 TEA_28; B19 represents the whole E. coli ST4221
# lineage, whose other members B15 and B20 are also TEA).
EXCLUDE  <- c("B10", "B21", "B19", "B22")
isolates <- setdiff(isolates, EXCLUDE)

antismash <- antismash %>% filter(sample_id %in% isolates)
gutsmash  <- gutsmash  %>% filter(sample_id %in% isolates)

# Columns grouped by species, ordered within species by sample number.
axis <- meta %>%
  filter(sample_id %in% isolates) %>%
  left_join(gtdb, by = "sample_id") %>%
  mutate(num = as.integer(sub("B", "", sample_id)),
         # Abbreviate genus: "Clostridium butyricum" -> "C. butyricum", then
         # wrap so single-column facet strips are not clipped.
         # GTDB names: written C. perfringens in the manuscript, not Sarcina;
         # the GTDB placeholder suffix ("Enterococcus_B") is dropped.
         species = sub("^Sarcina perfringens$", "Clostridium perfringens", species),
         species = sub("_[A-Z]+ ", " ", species),
         species_short = sub("^(\\w)\\w+ ", "\\1. ", species),
         species_wrap = species_short,
         label = paste0(sample_id, "  ", strain)) %>%
  arrange(species_short, num)

panel <- function(df, title) {
  # Complete the grid over ALL retained isolates so both panels share identical
  # columns: B10 has no antiSMASH region at all and would otherwise drop out
  # of panel A, knocking the two panels out of alignment.
  d <- df %>%
    complete(sample_id = axis$sample_id, class, fill = list(n = 0)) %>%
    left_join(axis, by = "sample_id") %>%
    mutate(label = factor(label, levels = axis$label),
           species_wrap = factor(species_wrap, levels = unique(axis$species_wrap)),
           # Same fill levels in both panels, so one legend serves the figure.
           # Zero rows are KEPT (drawn transparent) rather than filtered: that
           # is what holds the two panels on the same columns.
           n_cap = factor(ifelse(n == 0, NA, pmin(n, 4)), levels = 1:4))
  lv <- as.character(seq_len(max(pmin(d$n, 4))))   # legend keys actually used
  # Rows ordered by how many isolates carry the class, commonest at the top.
  # Count only non-zero cells: d now holds a zero row for every isolate.
  ord <- d %>% filter(n > 0) %>% count(class, name = "k") %>% arrange(k, class)
  d$class <- factor(d$class, levels = ord$class)

  ggplot(d, aes(label, class, fill = n_cap)) +
    geom_tile(colour = BG, linewidth = 0.9) +
    geom_text(data = subset(d, n >= 2), aes(label = n),
              colour = "white", size = 2.5, fontface = "bold") +
    facet_grid(cols = vars(species_wrap), scales = "free_x", space = "free_x") +
    scale_fill_manual(values = setNames(RAMP, 1:4), name = "Count per\nisolate",
                      limits = lv, labels = lv,
                      drop = FALSE, na.value = EMPTY, na.translate = FALSE) +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(
      plot.background   = element_rect(fill = BG, colour = NA),
      # Absent classes (count 0, transparent tiles) show this grey through the
      # white tile borders, so rows can be read across the grid.
      panel.background  = element_rect(fill = EMPTY, colour = NA),
      panel.grid        = element_blank(),
      panel.spacing.x   = unit(3, "pt"),
      strip.text.x      = element_text(face = "italic", size = 7, colour = TEXT,
                                       angle = 90, hjust = 0, vjust = 0.5,
                                       margin = margin(2, 2, 2, 2)),
      strip.clip        = "off",
      strip.background  = element_rect(fill = BG, colour = NA),
      axis.text.x       = element_text(angle = 45, hjust = 1, size = 7, colour = TEXT),
      axis.text.y       = element_text(size = 7, colour = TEXT),
      axis.ticks        = element_blank(),
      plot.title        = element_text(face = "bold", size = 9, colour = TEXT),
      legend.position   = "right",
      legend.key.size   = unit(10, "pt"),
      legend.title      = element_text(size = 8, colour = TEXT),
      legend.text       = element_text(size = 7.5, colour = TEXT))
}

save_fig <- function(p, df, out) {
  w <- 6.5; h <- 2.6 + 0.17 * n_distinct(df$class)
  ggsave(paste0(out, ".svg"),  p, width = w, height = h, bg = BG, device = svglite::svglite)
  ggsave(paste0(out, ".png"),  p, width = w, height = h, dpi = 300, bg = BG)
  ggsave(paste0(out, ".tiff"), p, width = w, height = h, dpi = 600, bg = BG,
         compression = "lzw")
}

save_fig(panel(antismash, "antiSMASH biosynthetic gene clusters"), antismash,
         "figures/SupplementaryFigure_antiSMASH")
save_fig(panel(gutsmash, "gutSMASH metabolic gene clusters"), gutsmash,
         "figures/SupplementaryFigure_gutSMASH")

# ---- table view (relief for the low-contrast palest step) -------------------
write_csv(antismash %>% left_join(axis[c("sample_id","strain","species")], by = "sample_id") %>%
            arrange(sample_id, class), "figures/smash_antismash_counts.csv")
write_csv(gutsmash  %>% left_join(axis[c("sample_id","strain","species")], by = "sample_id") %>%
            arrange(sample_id, class), "figures/smash_gutsmash_counts.csv")

cat("isolates:", length(isolates), "| antiSMASH classes:", n_distinct(antismash$class),
    "| gutSMASH classes:", n_distinct(gutsmash$class), "\n")
cat("wrote SupplementaryFigure_antiSMASH and _gutSMASH (.svg/.png/.tiff) and the two count CSVs\n")
