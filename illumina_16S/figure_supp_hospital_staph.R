# =====================================================================
# Supplementary Figure: NICU environment & Staphylococcus in late-onset-sepsis infants
#   A) Genus composition of the 10 NICU environmental samples
#   B) Staphylococcus load — negative controls vs environment vs sepsis gut
#   C) ASV-level traceability: gut Staphylococcus ASVs and overlap with the environment
# Run: Rscript figure_supp_hospital_staph.R
# =====================================================================
suppressMessages({
  library(readxl); library(dplyr); library(tidyr); library(ggplot2)
  library(phyloseq); library(patchwork)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).
theme_set(theme_classic(base_size = 11) +
          theme(plot.tag = element_text(face = "bold", size = 15)))
sep_ids <- c(9,16,32,34,37,38,43,44,48,55,62)

# ---- Build phyloseq ----
seqtab <- readRDS("seqtab.nochim_Neonatos02.rds")
taxa   <- as.data.frame(readRDS("taxa_neonatos02.rds"))
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))
nn <- as.character(rownames(seqtab)); isM <- grepl("^M", nn)
md[["Muestra tubo"]] <- as.character(md[["Muestra tubo"]]); md$SampleID <- as.character(md$SampleID)
nn[!isM] <- md$SampleID[match(nn[!isM], md[["Muestra tubo"]])]; rownames(seqtab) <- nn
taxa_g <- taxa
for (r in c("Phylum","Class","Order","Family","Genus")) {
  pr <- c("Kingdom","Phylum","Class","Order","Family")[which(c("Phylum","Class","Order","Family","Genus")==r)]
  taxa_g[[r]][is.na(taxa_g[[r]])] <- taxa_g[[pr]][is.na(taxa_g[[r]])]
}
colnames(seqtab) <- paste0("ASV", seq_len(ncol(seqtab)))
rownames(taxa) <- colnames(seqtab); rownames(taxa_g) <- colnames(seqtab)
tot <- rowSums(seqtab)
mdr <- md[match(rownames(seqtab), md$SampleID), ]; rownames(mdr) <- mdr$SampleID
ps <- phyloseq(otu_table(as.matrix(seqtab), taxa_are_rows = FALSE),
               tax_table(as.matrix(taxa_g)), sample_data(mdr))
ps <- subset_taxa(ps, Kingdom == "Bacteria" &
                    (is.na(Family)|Family!="Mitochondria") & (is.na(Order)|Order!="Chloroplast"))

csv <- read.csv("sample_data_neo_illuminamay2026.csv", check.names=FALSE, stringsAsFactors=FALSE)
csv$PatientID <- as.integer(csv$PatientID)
key  <- csv %>% filter(PatientID %in% sep_ids) %>% transmute(SampleID, lab = paste0("P", PatientID, ".", Timepoint))
sepsamp <- intersect(key$SampleID, rownames(seqtab))
hosp <- paste0(1:10,"HOSP"); neg <- c("CNEG HOSP","CNEG EXTRACCION")

# =========================== PANEL A ===========================
psh <- prune_samples(sample_names(ps) %in% hosp, ps); psh <- prune_taxa(taxa_sums(psh)>0, psh)
psh_r <- transform_sample_counts(tax_glom(psh,"Genus"), function(x) x/sum(x))
mh <- psmelt(psh_r)
top_h <- mh %>% group_by(Genus) %>% summarise(mn=mean(Abundance), .groups="drop") %>% arrange(desc(mn)) %>% head(12) %>% pull(Genus)
top_h <- union(top_h, "Staphylococcus")
mh$Genus2 <- factor(ifelse(mh$Genus %in% top_h, mh$Genus, "Other"))
ordh <- mh %>% filter(Genus2!="Other") %>% group_by(Genus2) %>% summarise(mn=mean(Abundance),.groups="drop") %>% arrange(desc(mn)) %>% pull(Genus2)
ordh <- c(setdiff(as.character(ordh),"Staphylococcus"), "Staphylococcus", "Other")
mh$Genus2 <- factor(mh$Genus2, levels=ordh)
mh$hs <- factor(mh$Sample, levels=paste0(1:10,"HOSP"))
palh <- setNames(c("#3C5488","#4DBBD5","#00A087","#8491B4","#91D1C2","#7E6148",
                   "#B09C85","#F39B7F","#E0BB4E","#6A9B5E","#C6749B","#7570B3","#B0A160"),
                 setdiff(ordh, c("Staphylococcus","Other")))
palh["Staphylococcus"] <- "#E64B35"; palh["Other"] <- "grey80"
pA <- ggplot(mh, aes(hs, Abundance, fill=Genus2)) +
  geom_col(width=0.85, colour="white", linewidth=0.12) +
  scale_fill_manual(values=palh, name="Genus") +
  scale_y_continuous(expand=c(0,0), labels=scales::percent) +
  labs(x="NICU environmental sample", y="Relative abundance") +
  theme(axis.text.x=element_text(angle=45,hjust=1), legend.key.size=unit(0.9,"lines"))

# =========================== PANEL B ===========================
staph <- rownames(taxa)[!is.na(taxa$Genus) & taxa$Genus=="Staphylococcus"]
grp <- list("Neg.\ncontrols"=neg, "NICU\nenvironment"=hosp, "Sepsis\ngut"=sepsamp)
loadd <- do.call(rbind, lapply(names(grp), function(g){
  s <- intersect(grp[[g]], rownames(seqtab))
  data.frame(group=g, staph_rel=rowSums(seqtab[s, intersect(staph,colnames(seqtab)), drop=FALSE])/tot[s])
}))
loadd$group <- factor(loadd$group, levels=c("Neg.\ncontrols","NICU\nenvironment","Sepsis\ngut"))
pB <- ggplot(loadd, aes(group, staph_rel*100)) +
  geom_boxplot(outlier.shape=NA, width=0.5, colour="grey60") +
  geom_jitter(aes(colour=group), width=0.12, height=0, size=2, alpha=0.85) +
  scale_colour_manual(values=c("Neg.\ncontrols"="grey55","NICU\nenvironment"="#3C5488","Sepsis\ngut"="#E64B35"), guide="none") +
  labs(x=NULL, y="Total Staphylococcus (%)")

# =========================== PANEL C ===========================
gut_asv <- staph[colSums(seqtab[sepsamp, staph, drop=FALSE]>0)>0]
hos_asv <- staph[colSums(seqtab[hosp,    staph, drop=FALSE]>0)>0]
shared  <- intersect(gut_asv, hos_asv)
want <- c(hosp, sepsamp)
rel <- sweep(seqtab[want, gut_asv, drop=FALSE], 1, tot[want], "/")
long <- as.data.frame(rel) %>% mutate(SampleID=rownames(.)) %>%
  pivot_longer(-SampleID, names_to="ASV", values_to="rel") %>% filter(rel>0) %>%
  mutate(compartment=ifelse(SampleID %in% hosp,"NICU environment","Sepsis infant gut"),
         lab=ifelse(SampleID %in% hosp, SampleID, key$lab[match(SampleID,key$SampleID)]),
         shared=ifelse(ASV %in% shared,"Shared with environment","Gut-only"))
asv_ord <- long %>% group_by(ASV) %>% summarise(sh=first(shared), gutmax=max(rel[compartment=="Sepsis infant gut"],0),.groups="drop") %>%
  arrange(sh!="Shared with environment", desc(gutmax)) %>% pull(ASV)
long$ASV <- factor(long$ASV, levels=rev(asv_ord))
lab_ord <- c(paste0(1:10,"HOSP"), sort(unique(long$lab[long$compartment=="Sepsis infant gut"])))
long$lab <- factor(long$lab, levels=lab_ord[lab_ord %in% long$lab])
pC <- ggplot(long, aes(lab, ASV)) +
  geom_point(aes(size=rel*100, colour=compartment, shape=shared), alpha=0.85) +
  scale_colour_manual(values=c("NICU environment"="#3C5488","Sepsis infant gut"="#E64B35"), name=NULL) +
  scale_shape_manual(values=c("Shared with environment"=16,"Gut-only"=1), name=NULL) +
  scale_size_continuous(range=c(2.5,10), name="Rel. ab. (%)") +
  labs(x=NULL, y="Staphylococcus ASV (CoNS)") +
  theme(axis.text.x=element_text(angle=45,hjust=1), panel.grid.major=element_line(colour="grey93"),
        legend.key.size=unit(0.9,"lines"))

# =========================== ASSEMBLE ===========================
top <- (pA | pB) + plot_layout(widths=c(2, 1))
fig <- (top / pC) + plot_layout(heights=c(1, 1.25)) +
  plot_annotation(tag_levels="A")   # figure title and panel descriptions go in the legend

ggsave("Figure_Supp_hospital_staph.png",  fig, width=13, height=10, dpi=300, bg="white")
ggsave("Figure_Supp_hospital_staph.svg",  fig, width=13, height=10)
ggsave("Figure_Supp_hospital_staph.tiff", fig, width=13, height=10, dpi=300, compression="lzw", bg="white")
cat(sprintf("Staph ASVs — gut:%d hospital:%d shared:%d gut-only:%d\n",
            length(gut_asv), length(hos_asv), length(shared), length(setdiff(gut_asv,hos_asv))))
cat("Saved: Figure_Supp_hospital_staph.{png,svg,tiff}\n")
