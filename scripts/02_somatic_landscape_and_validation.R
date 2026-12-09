# ==============================================================================
# SCRIPT 02: SOMATIC MUTATIONAL LANDSCAPE & EXTERNAL MSK-IMPACT VALIDATION
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(max.print = 999999)

# 1. Load required libraries & Script 01 checkpoint
library(maftools)
library(tidyverse)
library(RColorBrewer)
library(readxl)
library(writexl)

load("data/processed/01_cohort_data.RData")

dir.create("results/figures/somatic/SCC",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/somatic/AA",   recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/somatic/CMSN", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/somatic",       recursive = TRUE, showWarnings = FALSE)

# Helper to serialize list columns before write_xlsx()
flatten_for_excel <- function(df) {
  df <- as.data.frame(df)
  for (col in names(df)) {
    if (is.list(df[[col]])) {
      df[[col]] <- vapply(df[[col]], function(x) paste(unlist(x), collapse = "; "), character(1))
    }
  }
  as_tibble(df)
}

# Standardized Set1 variant classification palette
col_onco <- RColorBrewer::brewer.pal(n = 8, name = "Set1")
names(col_onco) <- c(
  "Frame_Shift_Del", "Missense_Mutation", "Nonsense_Mutation", "Multi_Hit",
  "Frame_Shift_Ins", "In_Frame_Ins", "Splice_Site", "In_Frame_Del"
)

# ==============================================================================
# 2. BUILD SUBTYPE-SPECIFIC & UNIFIED MAF OBJECTS
# ==============================================================================
maftools.input.squamous <- read.maf(
  maf = maf_squamous %>% mutate(Tumor_Sample_Barcode = substr(Tumor_Sample_Barcode, 1, 12)),
  clinicalData = squamous_clinical %>% dplyr::rename(Tumor_Sample_Barcode = submitter_id)
)
maftools.input.adenomas <- read.maf(
  maf = maf_adenomas %>% mutate(Tumor_Sample_Barcode = substr(Tumor_Sample_Barcode, 1, 12)),
  clinicalData = adenomas_clinical %>% dplyr::rename(Tumor_Sample_Barcode = submitter_id)
)
maftools.input.cystic <- read.maf(
  maf = maf_cystic %>% mutate(Tumor_Sample_Barcode = substr(Tumor_Sample_Barcode, 1, 12)),
  clinicalData = cystic_clinical %>% dplyr::rename(Tumor_Sample_Barcode = submitter_id)
)
maf_combined <- read.maf(
  maf = maf_data_raw %>% mutate(Tumor_Sample_Barcode = substr(Tumor_Sample_Barcode, 1, 12)),
  clinicalData = clinical_curated %>% dplyr::rename(Tumor_Sample_Barcode = submitter_id)
)

capture.output(maftools.input.squamous, file = "results/tables/somatic/MAF_List_Squamous_Summary.txt")
capture.output(maftools.input.adenomas, file = "results/tables/somatic/MAF_List_Adenomas_Summary.txt")
capture.output(maftools.input.cystic,   file = "results/tables/somatic/MAF_List_Cystic_Summary.txt")

# Export sample & gene summaries (Supplementary Table S3 components)
maftools.squamous.sample.summary <- as.data.frame(getSampleSummary(maftools.input.squamous))
maftools.squamous.gene.summary   <- as.data.frame(getGeneSummary(maftools.input.squamous))
write_xlsx(maftools.squamous.sample.summary, "results/tables/somatic/MAF_Squamous_sample_summary.xlsx")
write_xlsx(maftools.squamous.gene.summary,   "results/tables/somatic/MAF_Squamous_gene_summary.xlsx")

maftools.adenomas.sample.summary <- as.data.frame(getSampleSummary(maftools.input.adenomas))
maftools.adenomas.gene.summary   <- as.data.frame(getGeneSummary(maftools.input.adenomas))
write_xlsx(maftools.adenomas.sample.summary, "results/tables/somatic/MAF_Adenomas_sample_summary.xlsx")
write_xlsx(maftools.adenomas.gene.summary,   "results/tables/somatic/MAF_Adenomas_gene_summary.xlsx")

maftools.cystic.sample.summary   <- as.data.frame(getSampleSummary(maftools.input.cystic))
maftools.cystic.gene.summary     <- as.data.frame(getGeneSummary(maftools.input.cystic))
write_xlsx(maftools.cystic.sample.summary,   "results/tables/somatic/MAF_Cystic_sample_summary.xlsx")
write_xlsx(maftools.cystic.gene.summary,     "results/tables/somatic/MAF_Cystic_gene_summary.xlsx")

# ==============================================================================
# 3. SQUAMOUS CELL CARCINOMA (SCC, n = 182) SOMATIC PROFILING
# ==============================================================================
pdf("results/figures/somatic/SCC/Summary_MAF_Squamous.pdf", width = 7, height = 5.5)
plotmafSummary(maf = maftools.input.squamous, addStat = "median", rmOutlier = TRUE, dashboard = TRUE, titvRaw = FALSE)
dev.off()

pdf("results/figures/somatic/SCC/Oncoplot_Squamous.pdf", width = 7.2, height = 4.11)
oncoplot(maf = maftools.input.squamous, top = 15, removeNonMutated = TRUE, sortByMutation = TRUE, colors = col_onco, draw_titv = FALSE)
dev.off()

pdf("results/figures/somatic/SCC/TiTv_Squamous.pdf", width = 7, height = 5)
squamous_titv <- titv(maf = maftools.input.squamous, plot = TRUE, useSyn = TRUE)
dev.off()

# Lollipop hotspot plots (Supplementary Table S4 components)
pdf("results/figures/somatic/SCC/1st_TTN_mutations.pdf", width = 8, height = 4.5)
TTN_squamous <- lollipopPlot(
  maf = maftools.input.squamous, gene = "TTN", AACol = "HGVSp_Short",
  labelPos = "28251", showMutationRate = TRUE, showDomainLabel = FALSE,
  printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(TTN_squamous, file = "results/tables/somatic/SCC_TTN_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/SCC/2nd_PIK3CA_mutations.pdf", width = 8, height = 4.5)
PIK3CA_squamous <- lollipopPlot(
  maf = maftools.input.squamous, gene = "PIK3CA", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  refSeqID = "NM_006218", proteinID = "P42336",
  labelPos = c(112, 542, 545, 726), printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(PIK3CA_squamous, file = "results/tables/somatic/SCC_PIK3CA_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/SCC/3rd_KMT2C_mutations.pdf", width = 8, height = 4.5)
KMT2C_squamous <- lollipopPlot(
  maf = maftools.input.squamous, gene = "KMT2C", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  labelPos = c(284, 430, 2161, 2481), printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(KMT2C_squamous, file = "results/tables/somatic/SCC_KMT2C_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

# Kataegis rainfall plot & TCGA cohort TMB benchmark
pdf("results/figures/somatic/SCC/Rainfall_plot_Squamous_2nd.pdf", width = 8, height = 4.5)
rainfallPlot(maftools.input.squamous, tsb = "TCGA-JW-A5VL", detectChangePoints = TRUE)
dev.off()

pdf("results/figures/somatic/SCC/Comparison_mutation_load_squamous.pdf", width = 9, height = 5)
laml.mutload.squa <- tcgaCompare(maf = maftools.input.squamous, cohortName = "Squamous", logscale = TRUE, capture_size = 50)
dev.off()
write_xlsx(flatten_for_excel(laml.mutload.squa$median_mutation_burden), "results/tables/somatic/Mutation_Load_TCGA_Cohorts_SCC.xlsx")

pdf("results/figures/somatic/SCC/VAF_Squamous.pdf", width = 7, height = 5)
plotVaf(maf = maftools.input.squamous)
dev.off()

# Co-occurrence / mutual exclusivity (Supplementary Table S6 components)
pdf("results/figures/somatic/SCC/Co_occurance_Squamous.pdf", width = 7, height = 6)
somatic_interactions_squamous <- somaticInteractions(maf = maftools.input.squamous, top = 20, pvalue = c(0.05, 0.1))
dev.off()
write_xlsx(as.data.frame(somatic_interactions_squamous), "results/tables/somatic/Somatic_interactions_squamous.xlsx")

# Positional clustering driver detection, drug-gene interactions & oncogenic pathways
pdf("results/figures/somatic/SCC/OncoDrive_Squamous.pdf", width = 7, height = 5)
squamous.sig <- oncodrive(maf = maftools.input.squamous, AACol = "HGVSp_Short", minMut = 5, pvalMethod = "zscore")
plotOncodrive(res = squamous.sig, fdrCutOff = 0.1, useFraction = TRUE, labelSize = 0.7)
dev.off()
write_xlsx(as.data.frame(squamous.sig), "results/tables/somatic/Driver_genes_clustering_SCC.xlsx")

pdf("results/figures/somatic/SCC/Drug_Squamous.pdf", width = 7, height = 5)
dgi.squamous <- drugInteractions(maf = maftools.input.squamous, fontSize = 0.75)
dev.off()
write_xlsx(as.data.frame(dgi.squamous), "results/tables/somatic/Drug_gene_interactions_squamous.xlsx")

# Helper for RTK-RAS pathway plot (handles small cohorts with <2 mutated pathway genes)
plot_rtk_ras <- function(maf_obj, out_pdf) {
  pdf(out_pdf, width = 8, height = 7)
  res <- try(plotPathways(maf = maf_obj, pathlist = "RTK-RAS"), silent = TRUE)
  if (inherits(res, "try-error")) {
    pw_genes <- c("ERBB2", "ERBB3", "ERBB4", "EGFR", "KRAS", "NRAS", "HRAS",
                  "BRAF", "RAF1", "MAP2K1", "MAPK1", "PIK3CA", "PTEN", "MET", "FGFR2", "FGFR3")
    oncoplot(maf = maf_obj, genes = pw_genes, removeNonMutated = TRUE, titleText = "RTK-RAS Signaling Pathway")
  }
  dev.off()
}

pdf("results/figures/somatic/SCC/OncogenicPathways_Squamous.pdf", width = 7, height = 5)
pw_squamous <- pathways(maf = maftools.input.squamous, plotType = "bar")
dev.off()
write_xlsx(as.data.frame(pw_squamous), "results/tables/somatic/OncogenicPathways_Squamous.xlsx")
plot_rtk_ras(maftools.input.squamous, "results/figures/somatic/SCC/OncogenicPathway_RTK-RAS_Squamous.pdf")

# ==============================================================================
# 4. ADENOMAS & ADENOCARCINOMAS (AA, n = 23) SOMATIC PROFILING
# ==============================================================================

pdf("results/figures/somatic/AA/Summary_MAF_Adenomas.pdf", width = 7, height = 5.5)
plotmafSummary(maf = maftools.input.adenomas, addStat = "median", rmOutlier = TRUE, dashboard = TRUE, titvRaw = FALSE)
dev.off()

pdf("results/figures/somatic/AA/Oncoplot_Adenomas.pdf", width = 7.2, height = 4.11)
oncoplot(maf = maftools.input.adenomas, top = 15, removeNonMutated = TRUE, sortByMutation = TRUE, colors = col_onco, draw_titv = FALSE)
dev.off()

pdf("results/figures/somatic/AA/TiTv_Adenomas.pdf", width = 7, height = 5)
adenomas_titv <- titv(maf = maftools.input.adenomas, plot = TRUE, useSyn = TRUE)
dev.off()

pdf("results/figures/somatic/AA/1st_PIK3CA_mutations.pdf", width = 8, height = 4.5)
PIK3CA_adenomas <- lollipopPlot(
  maf = maftools.input.adenomas, gene = "PIK3CA", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  refSeqID = "NM_006218", proteinID = "P42336",
  labelPos = c(542, 545), printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(PIK3CA_adenomas, file = "results/tables/somatic/AA_PIK3CA_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/AA/2nd_TTN_mutations.pdf", width = 8, height = 4.5)
TTN_adenomas <- lollipopPlot(
  maf = maftools.input.adenomas, gene = "TTN", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(TTN_adenomas, file = "results/tables/somatic/AA_TTN_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/AA/3rd_ERBB2_mutations.pdf", width = 8, height = 4.5)
ERBB2_adenomas <- lollipopPlot(
  maf = maftools.input.adenomas, gene = "ERBB2", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  labelPos = c(310), printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(ERBB2_adenomas, file = "results/tables/somatic/AA_ERBB2_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/AA/Rainfall_plot_Adenomas_1st.pdf", width = 8, height = 4.5)
rainfallPlot(maftools.input.adenomas, tsb = "TCGA-EK-A3GK", detectChangePoints = TRUE)
dev.off()

pdf("results/figures/somatic/AA/Comparison_mutation_load_adenomas.pdf", width = 9, height = 5)
laml.mutload.adenomas <- tcgaCompare(maf = maftools.input.adenomas, cohortName = "Adenomas", logscale = TRUE, capture_size = 50)
dev.off()
write_xlsx(flatten_for_excel(laml.mutload.adenomas$median_mutation_burden), "results/tables/somatic/Mutation_Load_TCGA_Cohorts_AA.xlsx")

pdf("results/figures/somatic/AA/VAF_Adenomas.pdf", width = 7, height = 5)
plotVaf(maf = maftools.input.adenomas)
dev.off()

pdf("results/figures/somatic/AA/Co_occurance_Adenomas.pdf", width = 7, height = 6)
somatic_interactions_adenomas <- somaticInteractions(maf = maftools.input.adenomas, top = 20, pvalue = c(0.05, 0.1))
dev.off()
write_xlsx(as.data.frame(somatic_interactions_adenomas), "results/tables/somatic/Somatic_interactions_adenomas.xlsx")

pdf("results/figures/somatic/AA/OncoDrive_Adenomas.pdf", width = 7, height = 5)
adenomas.sig <- oncodrive(maf = maftools.input.adenomas, AACol = "HGVSp_Short", minMut = 5, pvalMethod = "zscore")
plotOncodrive(res = adenomas.sig, fdrCutOff = 0.1, useFraction = TRUE, labelSize = 0.7)
dev.off()
write_xlsx(as.data.frame(adenomas.sig), "results/tables/somatic/Driver_genes_clustering_AA.xlsx")

pdf("results/figures/somatic/AA/Drug_Adenomas.pdf", width = 7, height = 5)
dgi.adenomas <- drugInteractions(maf = maftools.input.adenomas, fontSize = 0.75)
dev.off()
write_xlsx(as.data.frame(dgi.adenomas), "results/tables/somatic/Drug_gene_interactions_adenomas.xlsx")

pdf("results/figures/somatic/AA/OncogenicPathways_Adenomas.pdf", width = 7, height = 5)
pw_adenomas <- pathways(maf = maftools.input.adenomas, plotType = "bar")
dev.off()
write_xlsx(as.data.frame(pw_adenomas), "results/tables/somatic/OncogenicPathways_Adenomas.xlsx")
plot_rtk_ras(maftools.input.adenomas, "results/figures/somatic/AA/OncogenicPathway_RTK-RAS_Adenomas.pdf")

# ==============================================================================
# 5. CYSTIC, MUCINOUS & SEROUS NEOPLASMS (CMSN, n = 17) SOMATIC PROFILING
# ==============================================================================
pdf("results/figures/somatic/CMSN/Summary_MAF_Cystic.pdf", width = 7, height = 5.5)
plotmafSummary(maf = maftools.input.cystic, addStat = "median", rmOutlier = TRUE, dashboard = TRUE, titvRaw = FALSE)
dev.off()

pdf("results/figures/somatic/CMSN/Oncoplot_Cystic.pdf", width = 7.2, height = 4.11)
oncoplot(maf = maftools.input.cystic, top = 15, removeNonMutated = TRUE, sortByMutation = TRUE, colors = col_onco, draw_titv = FALSE)
dev.off()

pdf("results/figures/somatic/CMSN/TiTv_Cystic.pdf", width = 7, height = 5)
cystic_titv <- titv(maf = maftools.input.cystic, plot = TRUE, useSyn = TRUE)
dev.off()

pdf("results/figures/somatic/CMSN/1st_PIK3CA_mutations.pdf", width = 8, height = 4.5)
PIK3CA_cystic <- lollipopPlot(
  maf = maftools.input.cystic, gene = "PIK3CA", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  labelPos = c(542, 545), printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(PIK3CA_cystic, file = "results/tables/somatic/CMSN_PIK3CA_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/CMSN/2nd_TP53_mutations.pdf", width = 8, height = 4.5)
TP53_cystic <- lollipopPlot(
  maf = maftools.input.cystic, gene = "TP53", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  labelPos = c(27, 331), printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(TP53_cystic, file = "results/tables/somatic/CMSN_TP53_cystic.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/CMSN/3rd_LRP1B_mutations.pdf", width = 8, height = 4.5)
LRP1B_cystic <- lollipopPlot(
  maf = maftools.input.cystic, gene = "LRP1B", AACol = "HGVSp_Short",
  showMutationRate = TRUE, showDomainLabel = FALSE,
  printCount = TRUE, labelOnlyUniqueDoamins = FALSE
)
dev.off()
write.table(LRP1B_cystic, file = "results/tables/somatic/CMSN_LRP1B_mutations.txt", sep = ",", quote = FALSE, row.names = FALSE)

pdf("results/figures/somatic/CMSN/Comparison_mutation_load_cystic.pdf", width = 9, height = 5)
laml.mutload.cystic <- tcgaCompare(maf = maftools.input.cystic, cohortName = "Cystic", logscale = TRUE, capture_size = 50)
dev.off()
write_xlsx(flatten_for_excel(laml.mutload.cystic$median_mutation_burden), "results/tables/somatic/Mutation_Load_TCGA_Cohorts_CMSN.xlsx")

pdf("results/figures/somatic/CMSN/VAF_Cystic.pdf", width = 7, height = 5)
plotVaf(maf = maftools.input.cystic)
dev.off()

pdf("results/figures/somatic/CMSN/Co_occurance_Cystic.pdf", width = 7, height = 6)
somatic_interactions_cystic <- somaticInteractions(maf = maftools.input.cystic, top = 20, pvalue = c(0.05, 0.1))
dev.off()
write_xlsx(as.data.frame(somatic_interactions_cystic), "results/tables/somatic/Somatic_interactions_cystic.xlsx")

# Positional clustering driver detection (only generates PDF/Excel if FDR < 0.1 clusters exist)
cystic.sig <- oncodrive(maf = maftools.input.cystic, AACol = "HGVSp_Short", minMut = 5, pvalMethod = "zscore")

if (!is.null(cystic.sig) && nrow(cystic.sig) > 0 && any(cystic.sig$fdr < 0.1, na.rm = TRUE)) {
  write_xlsx(as.data.frame(cystic.sig), "results/tables/somatic/Driver_genes_clustering_CMSN.xlsx")
  pdf("results/figures/somatic/CMSN/OncoDrive_Cystic.pdf", width = 7, height = 5)
  plotOncodrive(res = cystic.sig, fdrCutOff = 0.1, useFraction = TRUE, labelSize = 0.7)
  dev.off()
} else {
  message("CMSN (n = 17): No significant positional driver clusters (FDR < 0.1); PDF skipped.")
}

pdf("results/figures/somatic/CMSN/Drug_Cystic.pdf", width = 7, height = 5)
dgi.cystic <- drugInteractions(maf = maftools.input.cystic, fontSize = 0.75)
dev.off()
write_xlsx(as.data.frame(dgi.cystic), "results/tables/somatic/Drug_gene_interactions_cystic.xlsx")

pdf("results/figures/somatic/CMSN/OncogenicPathways_Cystic.pdf", width = 7, height = 5)
pw_cystic <- pathways(maf = maftools.input.cystic, plotType = "bar")
dev.off()
write_xlsx(as.data.frame(pw_cystic), "results/tables/somatic/OncogenicPathways_Cystic.xlsx")
plot_rtk_ras(maftools.input.cystic, "results/figures/somatic/CMSN/OncogenicPathway_RTK-RAS_Cystic.pdf")

# ==============================================================================
# 6. EXTERNAL COHORT VALIDATION (TCGA-CESC vs. MSK-IMPACT, N = 177)
# ==============================================================================
target_genes <- c("PIK3CA", "KMT2D", "KMT2C", "KRAS", "ERBB2", "TP53")

calc_tcga_freq <- function(maf_obj, subtype_label) {
  n_tot <- as.numeric(maf_obj@summary[ID == "Samples", summary])
  gs <- as.data.frame(getGeneSummary(maf_obj))
  tibble(Gene = target_genes) %>%
    left_join(gs %>% dplyr::select(Hugo_Symbol, MutatedSamples), by = c("Gene" = "Hugo_Symbol")) %>%
    mutate(
      MutatedSamples = replace_na(MutatedSamples, 0),
      Group = subtype_label,
      Frequency = (MutatedSamples / n_tot) * 100
    ) %>%
    dplyr::select(Group, Gene, Frequency)
}

df_tcga_freq <- bind_rows(
  calc_tcga_freq(maftools.input.squamous, "TCGA-CESC: SCC (n = 182)"),
  calc_tcga_freq(maftools.input.adenomas, "TCGA-CESC: AA (n = 23)"),
  calc_tcga_freq(maftools.input.cystic,   "TCGA-CESC: CMSN (n = 17)")
)

# Read MSK-IMPACT validation sheet ("Mutated Genes" from Table_S2_Validation_set.xlsx)
msk_path <- ifelse(file.exists("data/msk_validation/Table_S2_Validation_set.xlsx"),
                   "data/msk_validation/Table_S2_Validation_set.xlsx",
                   "Table_S2_Validation_set.xlsx")
msk_mut_sheet <- read_excel(msk_path, sheet = "Mutated Genes")

df_msk_freq <- tibble(Gene = target_genes) %>%
  left_join(msk_mut_sheet %>% dplyr::select(Gene, Freq), by = "Gene") %>%
  transmute(
    Group = "MSK-IMPACT: All (n = 177)",
    Gene = Gene,
    Frequency = as.numeric(gsub("%", "", as.character(Freq)))
  ) %>%
  mutate(Frequency = ifelse(Frequency <= 1, Frequency * 100, Frequency))

df_val <- bind_rows(df_tcga_freq, df_msk_freq) %>%
  mutate(
    Group = factor(Group, levels = c(
      "TCGA-CESC: SCC (n = 182)",
      "TCGA-CESC: AA (n = 23)",
      "TCGA-CESC: CMSN (n = 17)",
      "MSK-IMPACT: All (n = 177)"
    )),
    Gene = factor(Gene, levels = target_genes)
  )

write_xlsx(df_val, "results/tables/somatic/TCGA_vs_MSK_Driver_Frequencies.xlsx")

# Unified TMB table across all 222 samples
tmb_data <- as.data.frame(tmb(maf_combined)) %>%
  mutate(case_id = substr(Tumor_Sample_Barcode, 1, 12)) %>%
  dplyr::select(case_id, total_perMB, total)

# Save RData checkpoint for downstream modules (Scripts 03–07)
save(
  maftools.input.squamous, maftools.input.adenomas, maftools.input.cystic, maf_combined,
  maftools.squamous.sample.summary, maftools.adenomas.sample.summary, maftools.cystic.sample.summary,
  maftools.squamous.gene.summary, maftools.adenomas.gene.summary, maftools.cystic.gene.summary,
  col_onco, df_val, tmb_data,
  file = "data/processed/02_somatic_objects.RData"
)

cat("Script 02 completed successfully. Somatic profiles and MSK validation saved.\n")