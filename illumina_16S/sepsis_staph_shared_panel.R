# =====================================================================
# Traceability panel: Staphylococcus ASVs in late-onset-sepsis infant guts
# and their overlap with the NICU environment.
#   Honest picture (full 134-ASV Staph set, no circular filtering):
#     - 16 Staph ASVs detected across sepsis guts; 19 in hospital; 5 shared.
#     - All 5 shared detections belong to ONE infant (P55), at trace level.
#     - The dominant gut Staph (P16, ~5-6%) is NOT found in the environment.
#     - Negative controls carry ~no Staphylococcus -> the signal is real.
# Run: Rscript sepsis_staph_shared_panel.R
# =====================================================================
suppressMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2); library(patchwork)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).
theme_set(theme_classic(base_size = 11) +
          theme(plot.tag = element_text(face = "bold", size = 15)))
sep_ids <- c(9,16,32,34,37,38,43,44,48,55,62)

seqtab <- readRDS("seqtab.nochim_Neonatos02.rds")
taxa   <- as.data.frame(readRDS("taxa_neonatos02.rds"))
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))
nn <- as.character(rownames(seqtab)); isM <- grepl("^M", nn)
md[["Muestra tubo"]] <- as.character(md[["Muestra tubo"]]); md$SampleID <- as.character(md$SampleID)
nn[!isM] <- md$SampleID[match(nn[!isM], md[["Muestra tubo"]])]; rownames(seqtab) <- nn
colnames(seqtab) <- paste0("ASV", seq_len(ncol(seqtab))); rownames(taxa) <- colnames(seqtab)
tot <- rowSums(seqtab)

csv <- read.csv("sample_data_neo_illuminamay2026.csv", check.names=FALSE, stringsAsFactors=FALSE)
csv$PatientID <- as.integer(csv$PatientID)
key  <- csv %>% filter(PatientID %in% sep_ids) %>% transmute(SampleID, lab = paste0("P", PatientID, ".", Timepoint))
sepsamp <- intersect(key$SampleID, rownames(seqtab))
hosp <- paste0(1:10, "HOSP")
neg  <- c("CNEG HOSP","CNEG EXTRACCION")

# ---- Full Staphylococcus ASV set; presence per compartment (no circular filter) ----
staph  <- rownames(taxa)[!is.na(taxa$Genus) & taxa$Genus == "Staphylococcus"]
gut_asv <- staph[colSums(seqtab[sepsamp, staph, drop=FALSE] > 0) > 0]     # 16
hos_asv <- staph[colSums(seqtab[hosp,    staph, drop=FALSE] > 0) > 0]     # 19
shared  <- intersect(gut_asv, hos_asv)                                     # 5
cat(sprintf("Staph ASVs — sepsis gut: %d | hospital: %d | shared: %d | gut-only: %d\n",
            length(gut_asv), length(hos_asv), length(shared), length(setdiff(gut_asv, hos_asv))))

# ---- Panel A: every gut Staph ASV, where it is detected (gut by patient, + hospital) ----
want <- c(hosp, sepsamp)
rel  <- sweep(seqtab[want, gut_asv, drop=FALSE], 1, tot[want], "/")
long <- as.data.frame(rel) %>% mutate(SampleID = rownames(.)) %>%
  pivot_longer(-SampleID, names_to = "ASV", values_to = "rel") %>%
  filter(rel > 0) %>%
  mutate(compartment = ifelse(SampleID %in% hosp, "NICU environment", "Sepsis infant gut"),
         lab = ifelse(SampleID %in% hosp, SampleID, key$lab[match(SampleID, key$SampleID)]),
         shared = ifelse(ASV %in% shared, "Shared with environment", "Gut-only"))
# order ASVs: shared first (by total gut abundance), then gut-only
asv_ord <- long %>% group_by(ASV) %>%
  summarise(sh = first(shared), gutmax = max(rel[compartment=="Sepsis infant gut"], 0), .groups="drop") %>%
  arrange(sh != "Shared with environment", desc(gutmax)) %>% pull(ASV)
long$ASV <- factor(long$ASV, levels = rev(asv_ord))
lab_ord <- c(paste0(1:10,"HOSP"), sort(unique(long$lab[long$compartment=="Sepsis infant gut"])))
long$lab <- factor(long$lab, levels = lab_ord[lab_ord %in% long$lab])

pA <- ggplot(long, aes(lab, ASV)) +
  geom_point(aes(size = rel*100, colour = compartment, shape = shared), alpha = 0.85) +
  # Lab palette: navy = environment, Staph burnt orange (shared Venn colour) = sepsis gut
  scale_colour_manual(values = c("NICU environment"="#1B4F72","Sepsis infant gut"="#D35400"), name = NULL) +
  scale_shape_manual(values = c("Shared with environment"=16, "Gut-only"=1), name = NULL) +
  scale_size_continuous(range = c(2.5, 11), name = "Rel. ab. (%)") +
  labs(x = NULL, y = "Staphylococcus ASV (CoNS)") +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid.major = element_line(colour = "grey93"))

# ---- Panel B: Staphylococcus load by compartment incl. negative controls ----
grp <- list("Neg. controls" = neg, "NICU environment" = hosp, "Sepsis gut" = sepsamp)
loadd <- do.call(rbind, lapply(names(grp), function(g){
  s <- intersect(grp[[g]], rownames(seqtab))
  data.frame(group = g, SampleID = s,
             staph_rel = rowSums(seqtab[s, intersect(staph, colnames(seqtab)), drop=FALSE]) / tot[s])
}))
loadd$group <- factor(loadd$group, levels = c("Neg. controls","NICU environment","Sepsis gut"))
pB <- ggplot(loadd, aes(group, staph_rel*100)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey60") +
  geom_jitter(aes(colour = group), width = 0.12, height = 0, size = 2, alpha = 0.85) +
  scale_colour_manual(values = c("Neg. controls"="#85929E","NICU environment"="#1B4F72","Sepsis gut"="#D35400"),
                      guide = "none") +
  labs(x = NULL, y = "Total Staphylococcus (%)")

# auto A-B tags; panel descriptions go in the figure legend
fig <- pA / pB + plot_layout(heights = c(1.5, 1)) +
  plot_annotation(tag_levels = "A")
ggsave("Figure_sepsis_staph_shared_panel.png", fig, width = 11, height = 8.5, dpi = 300, bg = "white")
ggsave("Figure_sepsis_staph_shared_panel.svg", fig, width = 11, height = 8.5)

# ---- Corrected shared-ASV table ----
sh_tab <- long %>% filter(shared == "Shared with environment") %>%
  group_by(ASV) %>%
  summarise(hospital_samples = paste(sort(lab[compartment=="NICU environment"]), collapse=";"),
            gut_samples      = paste(sort(lab[compartment=="Sepsis infant gut"]), collapse=";"),
            max_gut_pct = round(max(rel[compartment=="Sepsis infant gut"])*100,3), .groups="drop")
write.csv(sh_tab, "sepsis_staph_shared_hospital_gut.csv", row.names = FALSE)
cat("\nCorrected shared-ASV table:\n"); print(as.data.frame(sh_tab))
cat("\nStaph load by group (%):\n")
print(loadd %>% group_by(group) %>% summarise(n=n(), mean=round(mean(staph_rel)*100,3), max=round(max(staph_rel)*100,3)))
cat("\nSaved: Figure_sepsis_staph_shared_panel.{png,svg}, sepsis_staph_shared_hospital_gut.csv\n")
