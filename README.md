# neonatal-gut-microbiome

R code that generates the figures of the manuscript

> **Microbiota maturation and ecological competition in very low birth weight preterm neonates**
> Laboratorio de Genómica Microbiana, Institut Pasteur de Montevideo, Uruguay.

Very low birth weight (VLBW) infants from a Uruguayan NICU were sampled at full
enteral feeding (T1) and at discharge (T2) and profiled by 16S rRNA gene
sequencing (Illumina, DADA2 → phyloseq), alongside full-term infants (FT) and
NICU environmental surfaces. Predicted metabolic potential (PICRUSt2), five
reprocessed public VLBW cohorts, and whole-genome-sequenced gut isolates with
cell-free supernatant assays complete the study.

This repository is the **code record** of the figures. Each script is
self-contained: it rebuilds its phyloseq object (or reads the result tables)
from the input files listed below, runs the statistics reported in the
manuscript, and writes the figure.

## Figure → script map

Figure numbers follow the manuscript.

| Figure | Content | Script |
|---|---|---|
| Fig. 1 | Alpha/beta diversity and genus-level taxonomic reprogramming, T1 / T2 / FT (paired tests within infant) | `illumina_16S/figure_combined.R` |
| Fig. 2 | Predicted functional reprogramming (PICRUSt2 MetaCyc pathways): CLR-PCA, ternary, focal pathways | `illumina_16S/figure_functional_reprogramming.R` |
| Fig. 3 | ASVs shared between NICU surfaces and infant guts: 4-set Venn and the shared-core ASVs per sample | `illumina_16S/figure_venn_composite_clean.R` |
| Fig. 4 | Clinical practice as a driver of the discharge community: envfit, antibiotic selection pressure, *Klebsiella* vs antibiotic days and mother's own milk | `illumina_16S/figure_clinical_practice.R` |
| Fig. 5 | The Uruguayan cohort among five reprocessed public VLBW cohorts (composition, Shannon, robust Aitchison PCoA, antibiotic days) | `public_cohorts/maturity_figure.R` |
| Fig. 6 | Isolate phylogeny (GTDB bac120) and activity of cell-free supernatants against *K. pneumoniae*: planktonic inhibition and biofilm | `isolates/plot_combined_figure_clean.R` (also writes the antiSMASH / CARD supplementary panel) |
| Supp. | NICU environment and *Staphylococcus* in late-onset-sepsis infants | `illumina_16S/figure_supp_hospital_staph.R` |
| Supp. | Diversity and composition including the hospital environment (Hospital / T1 / T2 / FT) | `illumina_16S/figure_diversity_reprogramming.R` |
| Supp. | Alpha/beta diversity by mother's-own-milk feeding class at T1 and T2 | `illumina_16S/figure_feeding_diversity.R` |
| Supp. | Gene-level AMR (CARD) and virulence (VFDB) profiles of the three *K. pneumoniae* targets | `isolates/plot_klebsiella_heatmap.R` |
| Supp. | antiSMASH and gutSMASH biosynthetic gene clusters of the isolates | `isolates/plot_smash_figure.R` |
| Panels | *Klebsiella* ASVs shared between NICU surfaces and patients; *Staphylococcus* shared panel in sepsis infants | `illumina_16S/figure_klebsiella_shared_hospital.R`, `illumina_16S/sepsis_staph_shared_panel.R` |

## Inputs

Run each script with the folder that holds its inputs as the working directory
(the former absolute `setwd()` calls were removed; a comment marks the spot).

**`illumina_16S/`** (one folder with):

- `seqtab.nochim_Neonatos02.rds`, `seqtab.nochim_Neonatos02_SampleID.rds` — DADA2 ASV count tables (raw tube names / resolved sample IDs)
- `taxa_neonatos02.rds` — DADA2 taxonomy (SILVA)
- `sample_data_neo_illumina03.xlsx`, `sample_data_neo_illumina04.xlsx`, `sample_data_neo_illuminamay2026.csv` — sample and clinical metadata (**not distributed**, see below)
- `Picrust/picrust2_out/` — PICRUSt2 output (`KO_metagenome_out/seqtab_norm.tsv.gz`, `pathways_out/path_abun_unstrat.tsv`) and `metacyc_pathways_info.txt.gz`
- `clinical_envfit_aitchison_T2.csv`, `venn_core_shared_all.csv` — intermediate result tables written by the analysis step of the same scripts' upstream pipeline

**`public_cohorts/`**: `rf_los_bpd_cohort_data.rds` (per-cohort genus matrices from one DADA2 + SILVA 138.2 reprocessing of the public runs), `sample_data_neo_illuminamay2026.csv`, `stlouis_validation/run_to_clinical.csv`, optional `toronto_validation/`. Public cohort accessions are given in the manuscript.

**`isolates/`**: a `data/` folder with `strain_manifest.tsv`, `mlst_all.tsv`, `clonal_groups.csv`, `neo_bac120.treefile` (IQ-TREE on GTDB-Tk bac120 alignment), `isolate_patient.csv`, `inhibition_by_replicate.csv`, `biofilm_OD595_raw.csv`, `antismash_regions.csv`, `abricate_combined.tsv`, and the gutSMASH / antiSMASH region tables. Scripts write to `figures/`.

## Data availability

- **16S rRNA reads** of infant and environmental samples: NCBI SRA, BioProject *to be added on acceptance* (`PRJNAXXXXXX` in the manuscript).
- **Isolate genome assemblies**: NCBI, BioProject *to be added*.
- **Clinical and sample-level metadata** are not distributed in this repository because they contain patient-level information. They are available from the corresponding author under the conditions of the ethics approval of the study.
- Public VLBW cohorts used in Fig. 5 were downloaded from their original archives and reprocessed; accessions are listed in the manuscript.

## Software environment

`R_environment.txt` lists the R and package versions on the analysis machine
(R 4.5.0; phyloseq 1.52.0, vegan 2.7.1, lme4 1.1.37, ggplot2 4.0.0, among others).
Genome-side inputs were produced with GTDB-Tk, IQ-TREE, abricate 1.0.1 (CARD, VFDB),
antiSMASH 8.0 and gutSMASH 2.0.1 as described in Methods.

## Statistics (summary)

T1 and T2 are repeated samples of the same infants. T1 vs T2 contrasts use
paired tests (Wilcoxon signed-rank on complete pairs; PERMANOVA with
permutations restricted within infant; rank-based linear mixed models with a
patient random intercept for per-feature tests). Contrasts with full-term
infants use unpaired tests. Alpha diversity uses rarefied counts; beta
diversity (Aitchison / CLR) and genus-level analyses use non-rarefied counts.
Multiple testing is controlled with Benjamini–Hochberg.

## Citation and license

MIT License (see `LICENSE`). Please cite the manuscript and this repository
(`CITATION.cff`). A versioned archive of this repository will be deposited in
Zenodo on acceptance.

Contact: Nadia Riera, nriera@pasteur.edu.uy
