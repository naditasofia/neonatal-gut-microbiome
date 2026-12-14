# =====================================================================
# Klebsiella ASVs shared between the NICU environment and patient guts
#   A) ASV-level traceability bubble plot: each shared Klebsiella ASV
#      (exact sequence) across the 10 environmental samples and every
#      patient sample that carries it; dot size = relative abundance.
#   B) Reservoir reach: how many patient samples carry each shared ASV.
#   -> strongest available evidence that infants acquire the environment's
#      Klebsiella (incl. K. pneumoniae) strains.
# Run: Rscript figure_klebsiella_shared_hospital.R
# =====================================================================
suppressMessages({
  library(phyloseq); library(readxl); library(dplyr); library(tidyr)
  library(ggplot2); library(patchwork)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).
theme_set(theme_classic(base_size = 11) +
          theme(plot.tag = element_text(face = "bold", size = 15)))

# ---- Build ASV table with resolved sample names ----
seqtab <- readRDS("seqtab.nochim_Neonatos02.rds")
taxa   <- as.data.frame(readRDS("taxa_neonatos02.rds"))
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))
nn <- as.character(rownames(seqtab)); isM <- grepl("^M", nn)
md[["Muestra tubo"]] <- as.character(md[["Muestra tubo"]]); md$SampleID <- as.character(md$SampleID)
nn[!isM] <- md$SampleID[match(nn[!isM], md[["Muestra tubo"]])]; rownames(seqtab) <- nn
colnames(seqtab) <- paste0("ASV", seq_len(ncol(seqtab)))
rownames(taxa) <- colnames(seqtab)
tot <- rowSums(seqtab)

# ---- Sample groups ----
# NB: the CSV also lists the 10 HOSP environmental samples and CNEG HOSP as rows
# (PatientID "1H".."11H", blank Timepoint). Keep genuine patient gut samples only —
# real timepoints (T1/T2) and never a HOSP / negative-control sample.
csv <- read.csv("sample_data_neo_illuminamay2026.csv", check.names=FALSE, stringsAsFactors=FALSE)
csv$SampleID  <- as.character(csv$SampleID)
ctrl <- grepl("HOSP|CNEG|NEG|MOCK|CTRL", csv$SampleID, ignore.case=TRUE)
patsamp <- intersect(csv$SampleID[!ctrl & csv$Timepoint %in% c("T1","T2")], rownames(seqtab))  # patient gut
hosp <- rownames(seqtab)[grepl("HOSP", rownames(seqtab), ignore.case=TRUE) &
                         !grepl("CNEG|NEG|MOCK|CTRL", rownames(seqtab), ignore.case=TRUE)]  # NICU environment
plabel <- with(csv, setNames(paste0("P", PatientID, ".", Timepoint), SampleID))         # patient -> P#.T#

# ---- Klebsiella ASVs shared between environment and patient guts ----
kleb    <- rownames(taxa)[!is.na(taxa$Genus) & taxa$Genus == "Klebsiella"]
gut_asv <- kleb[colSums(seqtab[patsamp, kleb, drop=FALSE] > 0) > 0]
hos_asv <- kleb[colSums(seqtab[hosp,    kleb, drop=FALSE] > 0) > 0]
shared  <- intersect(gut_asv, hos_asv)

# ASV species label (unresolved -> "sp.")
asv_lab <- function(a) {
  sp <- taxa[a, "Species"]; sp[is.na(sp)] <- "sp."
  paste0(a, " (K. ", sp, ")")
}

# ---- Long table: shared ASVs across environment + carrier patient samples ----
carriers <- patsamp[rowSums(seqtab[patsamp, shared, drop=FALSE] > 0) > 0]
want <- c(hosp, carriers)
rel  <- sweep(seqtab[want, shared, drop=FALSE], 1, tot[want], "/")
long <- as.data.frame(rel) %>% mutate(SampleID = rownames(.)) %>%
  pivot_longer(-SampleID, names_to = "ASV", values_to = "rel") %>%
  filter(rel > 0) %>%
  mutate(compartment = ifelse(SampleID %in% hosp, "NICU environment", "Patient gut"),
         lab   = ifelse(SampleID %in% hosp, SampleID, plabel[SampleID]),
         label = asv_lab(ASV))

# order ASVs by number of patient samples carrying them (reservoir reach)
reach <- data.frame(ASV = shared,
                    n_pat = colSums(seqtab[patsamp, shared, drop=FALSE] > 0),
                    n_hosp = colSums(seqtab[hosp,   shared, drop=FALSE] > 0)) %>%
  mutate(label = asv_lab(ASV)) %>% arrange(n_pat, ASV)
long$label <- factor(long$label, levels = reach$label)

# x order: environment samples first (1HOSP..10HOSP), then patient labels by patient/timepoint
hosp_ord <- paste0(1:10, "HOSP")
pat_ord  <- long %>% filter(compartment == "Patient gut") %>% distinct(lab) %>%
  mutate(pid = as.integer(sub("P(\\d+)\\..*", "\\1", lab)),
         tp  = sub(".*\\.", "", lab)) %>% arrange(pid, tp) %>% pull(lab)
long$lab <- factor(long$lab, levels = c(hosp_ord[hosp_ord %in% long$lab], pat_ord))

# =========================== PANEL A: bubble plot ===========================
pA <- ggplot(long, aes(lab, label)) +
  geom_point(aes(size = rel*100, colour = compartment), alpha = 0.85) +
  # Lab palette: navy = environment, Klebsiella sky (shared Venn colour) = patient gut
  scale_colour_manual(values = c("NICU environment" = "#1B4F72", "Patient gut" = "#5DADE2"),
                      name = NULL) +
  scale_size_continuous(range = c(2, 11), name = "Relative\nabundance (%)") +
  labs(x = NULL, y = "Shared Klebsiella ASV") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 8),
        panel.grid.major = element_line(colour = "grey93"),
        legend.key.size = unit(0.9, "lines"))

# =========================== PANEL B: reservoir reach ===========================
reach$label <- factor(reach$label, levels = reach$label)
pB <- ggplot(reach, aes(n_pat, label)) +
  geom_col(fill = "#5DADE2", width = 0.7) +   # Klebsiella sky (matches patient-gut + Venn)
  geom_text(aes(label = n_pat), hjust = -0.3, size = 3.2) +
  scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = "Patient samples carrying the ASV", y = NULL) +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.line.y = element_blank())

# =========================== ASSEMBLE ===========================
fig <- (pA | pB) + plot_layout(widths = c(3, 1)) +
  plot_annotation(tag_levels = "A")

ggsave("Figure_klebsiella_shared_hospital.png",  fig, width = 13, height = 6, dpi = 300, bg = "white")
ggsave("Figure_klebsiella_shared_hospital.svg",  fig, width = 13, height = 6)
ggsave("Figure_klebsiella_shared_hospital.tiff", fig, width = 13, height = 6, dpi = 300, compression = "lzw", bg = "white")

# ---- companion table ----
shtab <- data.frame(
  ASV = shared,
  Species = ifelse(is.na(taxa[shared, "Species"]), "sp.", taxa[shared, "Species"]),
  n_hosp_samples    = colSums(seqtab[hosp,    shared, drop=FALSE] > 0),
  n_patient_samples = colSums(seqtab[patsamp, shared, drop=FALSE] > 0),
  reads_hosp        = colSums(seqtab[hosp,    shared, drop=FALSE]),
  reads_patient     = colSums(seqtab[patsamp, shared, drop=FALSE])) %>%
  arrange(desc(n_patient_samples), desc(reads_patient))
write.csv(shtab, "klebsiella_shared_hospital_gut.csv", row.names = FALSE)

cat(sprintf("Klebsiella ASVs — patient-gut:%d hospital:%d SHARED:%d\n",
            length(gut_asv), length(hos_asv), length(shared)))
cat("All shared ASVs:\n"); print(shtab, row.names = FALSE)
cat("\nSaved: Figure_klebsiella_shared_hospital.{png,svg,tiff}, klebsiella_shared_hospital_gut.csv\n")
