# Supplementary figure: gene-level AMR (CARD) and virulence (VFDB) profiles of the
# three K. pneumoniae isolates (B11 ST268, B12 ST4387, B13 ST584), from the same
# abricate 1.0.1 run as plot_abricate_figure.R (databases dated 2024-Dec-15,
# --minid 80 --mincov 80). All three are distinct STs, so none is dropped by
# clonal dereplication.
#
# Unlike the collection-wide figure, rows are single genes, fill is nucleotide
# identity to the database reference, and allelic variants (blaSHV, fosA) are
# named in the cell. Mechanism groups are a manual curation of the CARD gene
# descriptions (CARD's own "resistance mechanism" field is not in abricate
# output); VFDB groups are the system named in the product string.

if (!dir.exists("data"))
  stop("Run this script with results-isolates/ as the working directory.")

library(dplyr); library(tidyr); library(readr); library(stringr)
library(ggplot2); library(patchwork)

# White background and default sans font, as in Figure 5; GRID marks tile
# borders, absent genes and the drug-class grid.
PRIMARY <- "#1B4F72"; BG <- "#FFFFFF"; GRID <- "#F4F6F7"; TEXT <- "#1C1C1C"
RAMP    <- c("#C5D8E5", "#8FB4CC", "#4E86AC", "#2A6690", PRIMARY)
KLEB    <- c("B11", "B12", "B13")

hits <- read_tsv("data/abricate_combined.tsv", show_col_types = FALSE) %>%
  rename(file = `#FILE`) %>%
  mutate(sample_id = sub("\\.fasta$", "", basename(file))) %>%
  filter(sample_id %in% KLEB)

meta <- read_csv("data/strain_metadata.csv", show_col_types = FALSE)
mlst <- strsplit(readLines("data/mlst_all.tsv"), "\t") %>%
  vapply(function(x) x[1:3], character(3)) %>% t() %>% as.data.frame() %>%
  setNames(c("sample_id", "scheme", "st"))

axis <- tibble(sample_id = KLEB) %>%
  left_join(meta, by = "sample_id") %>%
  left_join(mlst, by = "sample_id") %>%
  mutate(label = paste0(sample_id, "\n", strain, "\nST", st))

# ---- gene curation ----------------------------------------------------------
# abricate GENE -> displayed gene name and mechanism group. Allelic variants
# share a display name; the allele goes in the cell.
amr_map <- tribble(
  ~GENE,                            ~gene,    ~group,
  "SHV-11",                         "blaSHV", "β-lactamase",
  "SHV-187",                        "blaSHV", "β-lactamase",
  "FosA5",                          "fosA",   "Fosfomycin\nmodifying",
  "FosA6",                          "fosA",   "Fosfomycin\nmodifying",
  "oqxA",                           "oqxA",   "Efflux",
  "oqxB",                           "oqxB",   "Efflux",
  "Klebsiella_pneumoniae_KpnE",     "kpnE",   "Efflux",
  "Klebsiella_pneumoniae_KpnF",     "kpnF",   "Efflux",
  "Klebsiella_pneumoniae_KpnG",     "kpnG",   "Efflux",
  "Klebsiella_pneumoniae_KpnH",     "kpnH",   "Efflux",
  "Klebsiella_pneumoniae_acrA",     "acrA",   "Efflux",
  "acrB",                           "acrB",   "Efflux",
  "acrD",                           "acrD",   "Efflux",
  "mdtB",                           "mdtB",   "Efflux",
  "mdtC",                           "mdtC",   "Efflux",
  "msbA",                           "msbA",   "Efflux",
  "Klebsiella_pneumoniae_OmpK37",   "ompK37", "Porin",
  "marA",                           "marA",   "Regulator",
  "ramA",                           "ramA",   "Regulator",
  "CRP",                            "crp",    "Regulator",
  "H-NS",                           "hns",    "Regulator",
  "baeR",                           "baeR",   "Regulator",
  "cpxA",                           "cpxA",   "Regulator",
  "emrR",                           "emrR",   "Regulator")

# Stop rather than silently drop a gene a future abricate run adds.
new_amr <- setdiff(hits$GENE[hits$DATABASE == "card"], amr_map$GENE)
if (length(new_amr)) stop("CARD genes missing from amr_map: ", paste(new_amr, collapse = ", "))

amr <- hits %>%
  filter(DATABASE == "card") %>%
  inner_join(amr_map, by = "GENE") %>%
  mutate(allele = ifelse(gene %in% c("blaSHV", "fosA"), GENE, NA_character_))

vf <- hits %>%
  filter(DATABASE == "vfdb") %>%
  mutate(gene  = sub("^.*/", "", GENE),            # "yagZ/ecpA" -> "ecpA"
         group = str_match(PRODUCT, "\\[([^\\[\\]]*) \\([A-Z]+[0-9]+\\)\\]")[, 2],
         group = recode(group, ECP = "Common pilus\n(ECP)"),
         allele = NA_character_)

AMR_GROUPS <- c("β-lactamase", "Fosfomycin\nmodifying", "Porin", "Efflux", "Regulator")
VF_GROUPS  <- c("Enterobactin", "Common pilus\n(ECP)", "OmpA")

# ---- panels -----------------------------------------------------------------
theme_kleb <- function() {
  theme_minimal(base_size = 9) +
    theme(
      plot.background  = element_rect(fill = BG, colour = NA),
      panel.background = element_rect(fill = "white", colour = NA),
      panel.grid       = element_blank(),
      panel.spacing.y  = unit(3, "pt"),
      strip.text.y.left = element_text(angle = 0, hjust = 1, size = 7,
                                       face = "bold", colour = TEXT),
      strip.placement  = "outside",
      strip.background = element_rect(fill = BG, colour = NA),
      axis.text.x      = element_text(size = 7, colour = TEXT, lineheight = 0.9),
      axis.text.y      = element_text(size = 7, colour = TEXT, face = "italic"),
      axis.ticks       = element_blank(),
      plot.title       = element_text(face = "bold", size = 9, colour = TEXT),
      plot.tag         = element_text(face = "bold", size = 15),
      legend.title     = element_text(size = 7.5, colour = TEXT),
      legend.text      = element_text(size = 7, colour = TEXT),
      legend.key.width = unit(9, "pt"))
}

heat <- function(df, groups, tag, title) {
  d <- df %>%
    select(sample_id, gene, group, allele, ident = `%IDENTITY`) %>%
    complete(sample_id = KLEB, nesting(gene, group)) %>%
    left_join(axis, by = "sample_id") %>%
    mutate(label = factor(label, levels = axis$label),
           group = factor(group, levels = groups),
           cell  = ifelse(is.na(allele), sprintf("%.1f", ident),
                          paste0(allele, "\n", sprintf("%.1f", ident))),
           cell  = ifelse(is.na(ident), "", cell))
  # Within a group: genes in alphabetical order, top to bottom.
  d$gene <- factor(d$gene, levels = sort(unique(d$gene), decreasing = TRUE))

  ggplot(d, aes(label, gene, fill = ident)) +
    geom_tile(colour = BG, linewidth = 0.9) +
    geom_text(aes(label = cell, colour = ident >= 95), size = 2.1, lineheight = 0.85,
              show.legend = FALSE) +
    scale_colour_manual(values = c(`TRUE` = "white", `FALSE` = TEXT), na.value = NA) +
    facet_grid(rows = vars(group), scales = "free_y", space = "free_y", switch = "y") +
    scale_x_discrete(position = "top") +
    scale_fill_gradientn(colours = RAMP, na.value = GRID, limits = c(80, 100),
                         name = "% nucleotide\nidentity") +
    labs(tag = tag, title = title, x = NULL, y = NULL) +
    theme_kleb()
}

# Drug classes CARD attributes to each gene, collapsed to the display gene.
classes <- amr %>%
  separate_rows(RESISTANCE, sep = ";") %>%
  mutate(class = str_trim(RESISTANCE) %>% str_replace_all("_", " ")) %>%
  filter(class != "") %>%
  distinct(gene, group, class) %>%
  mutate(group = factor(group, levels = AMR_GROUPS))
cls_ord <- classes %>% count(class) %>% arrange(desc(n), class) %>% pull(class)
classes$class <- factor(classes$class, levels = cls_ord)
classes$gene  <- factor(classes$gene, levels = sort(unique(amr$gene), decreasing = TRUE))

pClass <- ggplot(classes, aes(class, gene)) +
  geom_point(colour = PRIMARY, size = 1.6) +
  facet_grid(rows = vars(group), scales = "free_y", space = "free_y") +
  scale_x_discrete(position = "top") +
  labs(title = " ", x = "CARD drug class", y = NULL) +
  theme_kleb() +
  theme(axis.text.x  = element_text(angle = 60, hjust = 0, vjust = 0, size = 6.5),
        axis.text.y  = element_blank(),
        axis.title.x = element_text(size = 7.5, colour = TEXT, hjust = 0),
        strip.text.y = element_blank(),
        panel.grid.major = element_line(colour = GRID, linewidth = 0.4))

pA <- heat(amr, AMR_GROUPS, "A", "Antimicrobial resistance genes (CARD)")
pB <- heat(vf, VF_GROUPS, "B", "Virulence-associated genes (VFDB)")

n_amr <- n_distinct(amr$gene); n_vf <- n_distinct(vf$gene)
fig <- (pA + pClass + plot_layout(widths = c(3, n_distinct(classes$class) * 0.55))) /
       (pB + (ggplot() + theme_void() + theme(plot.background = element_rect(fill = BG, colour = NA))) + plot_layout(widths = c(3, n_distinct(classes$class) * 0.55))) +
  # No `& theme()`: it fails under patchwork 1.3.0 + ggplot2 4.0, and every
  # panel already carries BG through theme_kleb(); the page bg is set in ggsave.
  plot_layout(heights = c(n_amr, n_vf), guides = "collect")

w <- 8.5; h <- 2.6 + 0.2 * (n_amr + n_vf)
out <- "figures/SupplementaryFigure_Klebsiella_AMR_VF"
ggsave(paste0(out, ".svg"),  fig, width = w, height = h, bg = BG, device = svglite::svglite)
ggsave(paste0(out, ".png"),  fig, width = w, height = h, dpi = 300, bg = BG)
ggsave(paste0(out, ".tiff"), fig, width = w, height = h, dpi = 600, bg = BG,
       compression = "lzw")

write_csv(bind_rows(amr, vf) %>%
            select(sample_id, database = DATABASE, abricate_gene = GENE, gene, group,
                   pct_coverage = `%COVERAGE`, pct_identity = `%IDENTITY`,
                   accession = ACCESSION, resistance = RESISTANCE) %>%
            arrange(database, group, gene, sample_id),
          paste0(out, ".csv"))

cat("AMR genes:", n_amr, "| VF genes:", n_vf, "| classes:", n_distinct(classes$class),
    "| size:", w, "x", round(h, 1), "in\n")
