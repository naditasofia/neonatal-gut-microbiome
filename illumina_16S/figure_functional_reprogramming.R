# =====================================================================
# Figure: Functional Metabolic Reprogramming and Amine Management
# Dataset: Illumina 2026 -> PICRUSt2 (MetaCyc pathway predictions)
#   A) Global functional reprogramming: Aitchison (CLR) PCA of predicted
#      pathway profiles across T1 / T2 / AT + PERMANOVA
#   B) Functional ternary: pathway mean rel. abundance across T1 / T2 / AT
#      (Kruskal-Wallis FDR); focal + top pathways labelled
#   C) Focal pathways: catabolic (T1-enriched) vs symbiotic (T2-enriched)
#      HISDEG-PWY, LIPASYN-PWY | PWY-5005 (biotin II), PWY-6071 (PEA degr.)
#
# NOTE ON SAMPLE MAPPING:
#   The PICRUSt2 run used an input abundance table whose 157 samples were
#   renamed X1..X157 and included 2 samples not in the current 155-sample
#   seqtab. We recover the picrust-column -> real-sample mapping by matching
#   ASV *presence* patterns over the sequences shared by both tables
#   (optimal 1:1 assignment). Validated: recovered Stage counts are
#   T1=60, T2=59, AT=23, matching the taxonomic dataset exactly.
#
# STATISTICS: T1 and T2 are repeated samples of the same preterm infants.
#   Panel A: pairwise PERMANOVA (BH); T1-T2 permuted within infant.
#   Panels B-C: per-pathway rank-based linear mixed model,
#     rank(rel. abundance) ~ Stage + (1 | PatientID), likelihood-ratio test
#     vs the null model. Rank analogue of Kruskal-Wallis that accounts for
#     the T1/T2 pairing (KW assumed independent samples). Full-term infants
#     contribute one sample each (own random level).
# Run: Rscript figure_functional_reprogramming.R
# =====================================================================

suppressMessages({
  library(readxl); library(dplyr); library(tidyr)
  library(ggplot2); library(ggpubr); library(patchwork)
  library(ggrepel); library(vegan); library(MASS)
  library(permute); library(lme4)
})
# Working directory: the folder that holds the input files listed in README.md
# (set it before running, e.g. setwd("<path-to-inputs>")).
select <- dplyr::select   # MASS masks dplyr::select

theme_set(theme_classic(base_size = 12) +
          theme(plot.tag = element_text(face = "bold", size = 15)))
# Lab palette: navy / amber / teal for the T1 / T2 / AT stages (matches the Venn sets)
pal3 <- c("T1" = "#1B4F72", "T2" = "#F39C12", "AT" = "#1ABC9C")
lab3 <- c("T1" = "T1\n(admission)", "T2" = "T2\n(discharge)", "AT" = "AT\n(full-term)")

# =====================================================================
# 1. Recover picrust-sample -> real-sample -> Stage mapping
#    (presence-pattern matching over shared ASV sequences)
# =====================================================================
seqtab <- readRDS("seqtab.nochim_Neonatos02.rds")
md     <- as.data.frame(read_excel("sample_data_neo_illumina03.xlsx"))
md$`Muestra tubo` <- as.character(md$`Muestra tubo`)
md$SampleID       <- as.character(md$SampleID)

nn  <- as.character(rownames(seqtab)); isM <- grepl("^M", nn)
nn[!isM] <- md$SampleID[match(nn[!isM], md$`Muestra tubo`)]
stopifnot(!any(is.na(nn)))

pnorm  <- read.delim(gzfile("Picrust/picrust2_out/KO_metagenome_out/seqtab_norm.tsv.gz"),
                     check.names = FALSE, row.names = 1)
common <- intersect(colnames(seqtab), rownames(pnorm))
st <- seqtab[, common, drop = FALSE] > 0
pp <- pnorm[common, , drop = FALSE]   > 0

inter <- st %*% pp
uni   <- outer(rowSums(st), colSums(pp), "+") - inter
J     <- inter / uni
rownames(J) <- nn; colnames(J) <- colnames(pp)

# greedy optimal 1:1 assignment (real -> picrust column) by descending Jaccard
ord <- order(J, decreasing = TRUE)
ri  <- ((ord - 1) %% nrow(J)) + 1
ci  <- ((ord - 1) %/% nrow(J)) + 1
usedR <- logical(nrow(J)); usedC <- logical(ncol(J)); assignC <- rep(NA_integer_, nrow(J))
for (k in seq_along(ord)) {
  r <- ri[k]; c <- ci[k]
  if (!usedR[r] && !usedC[c]) { assignC[r] <- c; usedR[r] <- TRUE; usedC[c] <- TRUE
    if (all(usedR)) break }
}
map <- data.frame(picrust = colnames(J)[assignC], real = nn,
                  jaccard = J[cbind(seq_len(nrow(J)), assignC)],
                  stringsAsFactors = FALSE)

# Stage (T1 / T2 / AT) from real SampleID, same logic as the taxonomy scripts
tp <- md$Timepoint[match(map$real, md$SampleID)]
grp <- dplyr::case_when(
  grepl("MOCK|ZYMO|CNEG|NEG|CTRL", map$real, ignore.case = TRUE) ~ "Control",
  grepl("HOSP", map$real, ignore.case = TRUE)                    ~ "Hospital",
  grepl("^[0-9]+T$", map$real)                                   ~ "Term",
  grepl("^M", map$real)                                          ~ "Preterm",
  TRUE                                                           ~ "Other")
map$Stage <- dplyr::case_when(
  grp == "Term"                         ~ "AT",
  grp == "Preterm" & tp == "T1"         ~ "T1",
  grp == "Preterm" & tp == "T2"         ~ "T2",
  TRUE                                  ~ NA_character_)
map <- map[!is.na(map$Stage), ]
map$Stage <- factor(map$Stage, levels = c("T1", "T2", "AT"))
map$PatientID <- as.character(md$PatientID[match(map$real, md$SampleID)])
stopifnot(!any(is.na(map$PatientID)))
message(sprintf("Mapped analysis samples: %d (min Jaccard %.2f)", nrow(map), min(map$jaccard)))
print(table(Stage = map$Stage))

# =====================================================================
# 2. Load MetaCyc pathway abundances, restrict to mapped samples,
#    convert to per-sample relative abundance
# =====================================================================
pa  <- read.delim("Picrust/picrust2_out/pathways_out/path_abun_unstrat.tsv",
                  check.names = FALSE, row.names = 1)
pa  <- pa[, map$picrust, drop = FALSE]          # order columns to map
rel <- sweep(pa, 2, colSums(pa), "/")           # relative abundance per sample
colnames(rel) <- map$real
Stage   <- map$Stage
Patient <- map$PatientID

# Per-feature mixed-model test of Stage (random intercept per infant),
# likelihood-ratio test of Stage vs the intercept-only model.
lmm_stage_p <- function(y) {
  if (sd(y) == 0) return(NA_real_)
  d <- data.frame(y = y, Stage = Stage, Patient = factor(Patient))
  tryCatch(suppressMessages(suppressWarnings({
    full <- lme4::lmer(y ~ Stage + (1 | Patient), data = d, REML = FALSE)
    null <- lme4::lmer(y ~ 1     + (1 | Patient), data = d, REML = FALSE)
    anova(null, full)$`Pr(>Chisq)`[2]
  })), error = function(e) NA_real_)
}

# =====================================================================
# PANEL A — Global functional reprogramming (Aitchison PCA + PERMANOVA)
#   CLR-transform the pathway count table, then PCA (Euclidean on CLR =
#   Aitchison geometry), matching the taxonomic beta-diversity panel.
# =====================================================================
clr <- function(mat) {                     # mat: features x samples (counts)
  logm <- log(mat + 1)                     # pseudocount for zeros
  sweep(logm, 2, colMeans(logm), "-")      # subtract per-sample geometric mean
}
clrF  <- clr(as.matrix(pa))                # pathways x samples, CLR

# pairwise PERMANOVA on Aitchison distance; T1-T2 restricted to infants
# with both samples and permuted within infant; BH across comparisons
pw_perm <- function(a, b) {
  k <- Stage %in% c(a, b)
  if (setequal(c(a, b), c("T1", "T2")))
    k <- k & Patient %in% names(which(tapply(Stage, Patient, function(s) length(unique(s))) == 2))
  m <- data.frame(Stage = droplevels(Stage[k]), Patient = factor(Patient[k]))
  h <- if (setequal(c(a, b), c("T1", "T2"))) how(blocks = m$Patient, nperm = 999) else how(nperm = 999)
  set.seed(123)
  r <- vegan::adonis2(dist(t(clrF[, k])) ~ Stage, data = m, permutations = h)
  data.frame(cmp = paste0(a, "–", b), n = sum(k), R2 = r$R2[1], p = r$`Pr(>F)`[1])
}
permF <- rbind(pw_perm("T1", "T2"), pw_perm("T2", "AT"), pw_perm("T1", "AT"))
permF$p_adj <- p.adjust(permF$p, "BH")
message("Pairwise PERMANOVA, pathway Aitchison:"); print(permF)

pcaF  <- prcomp(t(clrF), center = TRUE, scale. = FALSE)
varF  <- (pcaF$sdev^2) / sum(pcaF$sdev^2)
dfA   <- data.frame(PC1 = pcaF$x[, 1], PC2 = pcaF$x[, 2], Stage = Stage)

pA <- ggplot(dfA, aes(PC1, PC2, color = Stage, fill = Stage)) +
  stat_ellipse(aes(group = Stage), type = "norm", linetype = 2,
               geom = "polygon", alpha = 0.08, show.legend = FALSE) +
  geom_point(size = 2.2, alpha = 0.85) +
  scale_color_manual(values = pal3,
    labels = c("T1 (admission)", "T2 (discharge)", "AT (full-term)")) +
  scale_fill_manual(values = pal3, guide = "none") +
  labs(x = sprintf("PC1 (%.1f%%)", 100 * varF[1]),
       y = sprintf("PC2 (%.1f%%)", 100 * varF[2]), color = NULL) +
  theme(legend.position = c(0.99, 0.99), legend.justification = c(1, 1),
        legend.background = element_rect(fill = scales::alpha("white", 0.6), color = NA))

# =====================================================================
# PANEL B — Functional ternary: pathway mean rel. abundance across T1/T2/AT
# Gut-plausibility filter (matches Figure 4): drop plant/phototroph off-target
# pathways and pathways below a 0.01% mean-abundance floor; a per-pathway
# rank-based mixed model (rank ~ Stage + (1 | PatientID), LRT, BH-FDR)
# marks significantly differential pathways.
# =====================================================================
infoB <- read.delim(gzfile("metacyc_pathways_info.txt.gz"), header = FALSE,
                    col.names = c("pathway", "name"), quote = "",
                    stringsAsFactors = FALSE)
ent <- c("&alpha;"="α","&beta;"="β","&gamma;"="γ","&delta;"="δ",
         "&Delta;"="Δ","&lambda;"="λ","&kappa;"="κ","&iota;"="ι","&rarr;"="→")
for (e in names(ent)) infoB$name <- gsub(e, ent[[e]], infoB$name, fixed = TRUE)
pdesc <- setNames(infoB$name, infoB$pathway)
excl_kw <- c("chlorophyll", "photorespiration", "photosynth", "photosystem",
             "thylakoid", "plastoquinol", "phytol", "rubisco", "calvin",
             "chlamydomonas", "cyanobacteria", "plant", "phototroph", "algae")
nmv <- pdesc[rownames(rel)]; nmv[is.na(nmv)] <- rownames(rel)[is.na(nmv)]
plantB <- grepl(paste(excl_kw, collapse = "|"), nmv, ignore.case = TRUE)
abundB <- rowMeans(rel) >= 1e-4
rel_g  <- rel[!plantB & abundB, , drop = FALSE]
message(sprintf("Ternary gut-plausibility filter: %d of %d pathways kept (dropped %d plant, %d low-abundance)",
                nrow(rel_g), nrow(rel), sum(plantB), sum(!abundB & !plantB)))

# per-pathway rank-based mixed model on relative abundance + BH-FDR over the
# gut-plausible set; reused by the LEfSe filter
lmm_p <- vapply(rownames(rel_g), function(pw) lmm_stage_p(rank(as.numeric(rel_g[pw, ]))),
                numeric(1))
meltB <- as.data.frame(t(rel_g)); meltB$Stage <- Stage
meltB <- meltB %>% pivot_longer(-Stage, names_to = "Pathway", values_to = "Abundance")
kwB <- data.frame(Pathway = names(lmm_p), kw_p = lmm_p) %>%
  mutate(kw_fdr = p.adjust(kw_p, "BH"))
ternB <- meltB %>% group_by(Pathway, Stage) %>%
  summarise(mean_ab = mean(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Stage, values_from = mean_ab) %>%
  left_join(kwB, by = "Pathway") %>%
  mutate(total = T1 + T2 + AT) %>% filter(total > 0) %>%
  mutate(Enriched = factor(c("T1","T2","AT")[max.col(cbind(T1,T2,AT))], levels = c("T1","T2","AT")),
         Sig = ifelse(!is.na(kw_fdr) & kw_fdr < 0.05, "FDR < 0.05", "n.s."),
         MeanAll = total / 3)
message(sprintf("Ternary: %d pathways plotted | significant (FDR<0.05): %d",
                nrow(ternB), sum(ternB$Sig == "FDR < 0.05")))

# ternary geometry (apex-up: T1 bottom-left, AT bottom-right, T2 top)
hT <- sqrt(3) / 2
to_xy <- function(p1, p2, p3) { s <- p1 + p2 + p3
  data.frame(x = (p3 / s) + 0.5 * (p2 / s), y = hT * (p2 / s)) }
ternB <- cbind(ternB, to_xy(ternB$T1, ternB$T2, ternB$AT))
cornB <- data.frame(x = c(0,1,0.5), y = c(0,0,hT), lab = c("T1","AT","T2"),
                    hj = c(1.3,-0.3,0.5), vj = c(1.2,1.2,-0.7), col = pal3[c("T1","AT","T2")])
glB <- do.call(rbind, lapply(c(.2,.4,.6,.8), function(k) rbind(
  cbind(to_xy(1-k,k,0), to_xy(0,k,1-k)),
  cbind(to_xy(k,1-k,0), to_xy(k,0,1-k)),
  cbind(to_xy(1-k,0,k), to_xy(0,1-k,k))))); names(glB) <- c("x","y","xend","yend")
edgB <- data.frame(x = c(0,1,0.5), y = c(0,0,hT), xend = c(1,0.5,0), yend = c(0,hT,0))

# =====================================================================
# LEfSe: discriminating pathways per group (LDA > 2) — computed before the
# ternary so the top-30 can be numbered on BOTH panels B (points) and C (bars).
#   Mixed-model filter (lmm_p < 0.05, replacing LEfSe's Kruskal-Wallis step,
#   which ignores the T1/T2 pairing) + MASS::lda effect size (same algorithm
#   as figure_ternary_lefse_pathways.R), on the gut-plausible pathway set.
# =====================================================================
Xm  <- t(as.matrix(rel_g)) * 1e6                 # samples x pathways, per-million
cls <- Stage
sig <- names(which(lmm_p[colnames(Xm)] < 0.05))
sig <- sig[apply(Xm[, sig, drop = FALSE], 2, function(v) sum(v > 0) >= 3)]
Xs  <- Xm[, sig, drop = FALSE]; Xl <- log10(Xs + 1)
cls_means <- t(apply(Xs, 2, function(v) tapply(v, cls, mean)))
enriched  <- colnames(cls_means)[max.col(cls_means)]
gm_range  <- apply(cls_means, 1, function(r) max(r) - min(r))
set.seed(123); n_boot <- 50
load_mat <- matrix(0, nrow = length(sig), ncol = n_boot, dimnames = list(sig, NULL))
cent_sep <- numeric(n_boot)
for (b in seq_len(n_boot)) {
  idx <- unlist(lapply(levels(cls), function(g) sample(which(cls == g), size = max(3, floor(sum(cls == g) * 2 / 3)))))
  Xb  <- Xl[idx, , drop = FALSE] + matrix(rnorm(length(idx) * length(sig), 0, 1e-6), nrow = length(idx))
  fit <- tryCatch(MASS::lda(Xb, grouping = cls[idx]), error = function(e) NULL)
  if (is.null(fit)) next
  w <- fit$scaling[, 1]; w <- w / sqrt(sum(w^2))
  ld <- as.numeric(Xs[, names(w), drop = FALSE] %*% w)
  cent_sep[b] <- diff(range(tapply(ld, cls, mean))); load_mat[names(w), b] <- abs(w)
}
eff   <- 0.5 * (gm_range[sig] + rowMeans(load_mat)[sig] * mean(cent_sep))
lefse <- data.frame(Pathway = sig, Enriched = factor(enriched, levels = c("T1","T2","AT")),
                    LDA = log10(1 + eff)) %>% arrange(desc(LDA)) %>% filter(LDA > 2)
lefse$Enriched <- droplevels(lefse$Enriched)
message(sprintf("LEfSe: %d pathways LDA>2 (T1=%d T2=%d AT=%d)", nrow(lefse),
                sum(lefse$Enriched == "T1"), sum(lefse$Enriched == "T2"), sum(lefse$Enriched == "AT")))

decode <- function(id) ifelse(id %in% names(pdesc),
  vapply(pdesc[id], function(s) paste(strwrap(s, width = 32), collapse = "\n"), character(1)), id)
# top 10 per group, numbered 1..30 by group (T1, T2, AT) then descending LDA
lefse_top <- lefse %>% group_by(Enriched) %>% slice_max(LDA, n = 10) %>% ungroup() %>%
  arrange(Enriched, desc(LDA)) %>% mutate(num = row_number(), name = decode(Pathway))
lefse_top$Description <- ifelse(lefse_top$Pathway %in% names(pdesc), pdesc[lefse_top$Pathway], lefse_top$Pathway)
write.csv(lefse_top[, c("num","Pathway","Description","Enriched","LDA")],
          "lefse_pathways_figure3_results.csv", row.names = FALSE)
# bar order: ascending LDA within group (so the highest-LDA bar is on top)
lefse_top <- lefse_top %>% arrange(Enriched, LDA)
lab_txt   <- paste0(lefse_top$num, ".  ", lefse_top$name)
lefse_top$Label <- factor(make.unique(lab_txt), levels = make.unique(lab_txt))
# positions of the 30 numbered pathways on the ternary
num_pts <- ternB %>% inner_join(dplyr::select(lefse_top, Pathway, num, GrpL = Enriched),
                                by = "Pathway")

# =====================================================================
# PANEL B — ternary (points unlabelled) with the 30 LEfSe pathways numbered
# =====================================================================
pB <- ggplot() +
  geom_segment(data = glB, aes(x, y, xend = xend, yend = yend),
               colour = "grey88", linewidth = 0.3) +
  geom_segment(data = edgB, aes(x, y, xend = xend, yend = yend),
               colour = "grey30", linewidth = 0.5) +
  geom_point(data = ternB, aes(x, y, size = MeanAll, colour = Enriched, alpha = Sig)) +
  ggrepel::geom_text_repel(data = num_pts, aes(x, y, label = num, colour = GrpL),
                           size = 2.7, fontface = "bold", seed = 7, show.legend = FALSE,
                           bg.color = "white", bg.r = 0.15, max.overlaps = Inf,
                           min.segment.length = 0, segment.size = 0.2, segment.colour = "grey65",
                           box.padding = 0.3, point.padding = 0.1) +
  geom_text(data = cornB, aes(x, y, label = lab, hjust = hj, vjust = vj),
            colour = cornB$col, fontface = "bold", size = 4.5) +
  scale_colour_manual(values = pal3, name = "Enriched in", limits = c("T1","T2","AT")) +
  scale_alpha_manual(values = c("FDR < 0.05" = 0.9, "n.s." = 0.22), name = "Mixed model") +
  scale_size_continuous(range = c(1.3, 10), name = "Mean rel. ab.",
                        labels = scales::percent_format(accuracy = 0.1)) +
  guides(colour = guide_legend(override.aes = list(size = 3.5, alpha = 1))) +
  coord_equal(clip = "off") +
  theme_void(base_size = 12) +
  theme(plot.tag = element_text(face = "bold", size = 15),
        plot.margin = margin(6, 6, 6, 14), legend.position = "right",
        legend.title = element_text(size = 9), legend.text = element_text(size = 8))

# =====================================================================
# PANEL C — LEfSe bars (numbered to match the ternary in panel B)
# =====================================================================
pC <- ggplot(lefse_top, aes(Label, LDA, fill = Enriched)) +
  geom_col(width = 0.7) + coord_flip() +
  facet_wrap(~ Enriched, scales = "free_y", nrow = 1) +   # T1 | T2 | AT, wide
  scale_fill_manual(values = pal3, guide = "none") +
  geom_hline(yintercept = 2, linetype = 2, colour = "grey50") +
  labs(x = NULL, y = "LDA score (log10)") +
  theme_classic(base_size = 12) +
  theme(strip.text = element_text(face = "bold"),
        axis.text.y = element_text(size = 7),
        plot.tag = element_text(face = "bold", size = 15))

# =====================================================================
# Compose + export  (auto A–C tags; panel descriptions and statistics go
# in the figure legend)
# =====================================================================
fig <- (pA | pB) / pC + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "A")

ggsave("Figure_functional_reprogramming.svg",  fig, width = 14, height = 11)
ggsave("Figure_functional_reprogramming.png",  fig, width = 14, height = 11,
       dpi = 300, bg = "white")
ggsave("Figure_functional_reprogramming.tiff", fig, width = 14, height = 11,
       dpi = 300, bg = "white", compression = "lzw")
message("\nSaved Figure_functional_reprogramming.{svg,png,tiff}")
