# ==============================================================================
# SCRIPT 06: MULTI-OMIC INTEGRATION, SSGSEA PATHWAY SCORING & TME PROFILING
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(max.print = 999999)

# 1. Load required libraries & checkpoints from Scripts 01–05
library(SummarizedExperiment)
library(DESeq2)
library(maftools)
library(GSVA)
library(msigdbr)
library(org.Hs.eg.db)
library(tidyverse)
library(ggpubr)
library(rstatix)
library(pheatmap)
library(RColorBrewer)
library(survival)
library(survminer)
library(writexl)

load("data/processed/01_cohort_data.RData")
load("data/processed/02_somatic_objects.RData")
load("data/processed/03_survival_and_rnaseq.RData")
load("data/processed/04_cnv_objects.RData")
load("data/processed/05_transcriptomics_objects.RData")

dir.create("results/figures/multiomics", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/multiomics",  recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 2. BUILD SYMBOL-LEVEL VST EXPRESSION MATRIX (N = 222 PRIMARY TUMORS)
# ==============================================================================
# Map Ensembl IDs to HGNC symbols directly from mat_vst_all rownames
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys      = rownames(mat_vst_all),
  column    = "SYMBOL",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

# Collapse duplicate Ensembl IDs to unique HGNC symbols by highest mean expression
vst_symbol_df <- as.data.frame(mat_vst_all) %>%
  rownames_to_column("Ensembl_Clean") %>%
  mutate(Symbol = unname(gene_symbols[Ensembl_Clean])) %>%
  filter(!is.na(Symbol), Symbol != "") %>%
  mutate(mean_expr = rowMeans(dplyr::select(., -Ensembl_Clean, -Symbol))) %>%
  group_by(Symbol) %>%
  slice_max(order_by = mean_expr, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  dplyr::select(-Ensembl_Clean, -mean_expr)

mat_vst_symbol <- vst_symbol_df %>%
  column_to_rownames("Symbol") %>%
  as.matrix()

# Harmonize sample column names to 12-character TCGA Case IDs
colnames(mat_vst_symbol) <- substr(colnames(mat_vst_symbol), 1, 12)
mat_vst_symbol <- mat_vst_symbol[, !duplicated(colnames(mat_vst_symbol)), drop = FALSE]

# ==============================================================================
# 3. SINGLE-SAMPLE GSEA (ssGSEA) — MSIGDB HALLMARK & TME IMMUNE SIGNATURES
# ==============================================================================
# 3.1 MSigDB Hallmark gene sets
hallmark_list <- msigdbr(species = "Homo sapiens", category = "H") %>%
  split(x = .$gene_symbol, f = .$gs_name)

# 3.2 Curated Tumor Microenvironment (TME) & Immune/Stromal Gene Signatures
tme_signatures <- list(
  CD8_T_Cells          = c("CD8A", "CD8B", "GZMA", "GZMB", "GZMK", "PRF1", "IFNG", "CXCL9", "CXCL10"),
  Cytotoxic_Activity   = c("GZMA", "PRF1", "GNLY", "GZMB", "GZMH", "NKG7", "KLRK1", "KLRD1"),
  T_Cell_Exhaustion    = c("PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT", "TOX", "ENTPD1", "BTLA"),
  Tregs                = c("FOXP3", "IL2RA", "CTLA4", "TNFRSF18", "IKZF2", "CCR8"),
  B_Cells              = c("CD19", "MS4A1", "CD79A", "CD79B", "BLK", "FCRL5", "PAX5"),
  NK_Cells             = c("NCAM1", "NCR1", "NKG7", "KLRB1", "KLRF1", "KIR2DL1", "KIR3DL1"),
  M1_Macrophages       = c("NOS2", "IL1B", "IL6", "TNF", "CD80", "CD86", "CXCL9", "CXCL10", "IRF5"),
  M2_Macrophages       = c("CD163", "MRC1", "MSR1", "ARG1", "IL10", "TGFB1", "CCL18", "CCL22"),
  Dendritic_Cells      = c("ITGAX", "CD83", "CD86", "HLA-DRA", "HLA-DRB1", "CLEC9A", "BATF3", "IRF8"),
  CAF_Stromal          = c("FAP", "ACTA2", "COL1A1", "COL1A2", "COL3A1", "PDGFRA", "PDGFRB", "PDPN", "POSTN"),
  Endothelial_Angio    = c("PECAM1", "VWF", "CDH5", "KDR", "FLT1", "ANGPT2", "ENG", "TIE1"),
  EMT_Program          = c("VIM", "CDH2", "SNAI1", "SNAI2", "TWIST1", "ZEB1", "ZEB2", "FN1", "MMP2", "MMP9"),
  APOBEC_Mutagenesis   = c("APOBEC3A", "APOBEC3B", "APOBEC3C", "APOBEC3D", "APOBEC3F", "APOBEC3G", "APOBEC3H")
)

# Compatible GSVA >= 1.50 (ssgseaParam) and legacy GSVA < 1.50 execution
run_ssgsea_compat <- function(expr_mat, gset_list) {
  if (exists("ssgseaParam", where = asNamespace("GSVA"), inherits = FALSE)) {
    param <- GSVA::ssgseaParam(exprData = expr_mat, geneSets = gset_list, normalize = TRUE)
    GSVA::gsva(param, verbose = FALSE)
  } else {
    GSVA::gsva(expr_mat, gset_list, method = "ssgsea", kcdf = "Gaussian", ssgsea.norm = TRUE, verbose = FALSE)
  }
}

ssgsea_hallmark <- run_ssgsea_compat(mat_vst_symbol, hallmark_list)
ssgsea_tme      <- run_ssgsea_compat(mat_vst_symbol, tme_signatures)

write_xlsx(
  as.data.frame(t(ssgsea_hallmark)) %>% rownames_to_column("Case_ID"),
  "results/tables/multiomics/ssGSEA_Hallmark_Scores.xlsx"
)
write_xlsx(
  as.data.frame(t(ssgsea_tme)) %>% rownames_to_column("Case_ID"),
  "results/tables/multiomics/ssGSEA_TME_Immune_Scores.xlsx"
)

# ==============================================================================
# 4. TME IMMUNE & STROMAL HEATMAP + SUBTYPE COMPARISON BOXPLOTS
# ==============================================================================
tme_long <- as.data.frame(t(ssgsea_tme)) %>%
  rownames_to_column("case_id") %>%
  inner_join(clinical_curated %>% dplyr::select(submitter_id, Subtype), by = c("case_id" = "submitter_id")) %>%
  pivot_longer(cols = -c(case_id, Subtype), names_to = "Signature", values_to = "ssGSEA_Score")

# Kruskal-Wallis & BH-adjusted p-values across subtypes for each TME signature
tme_stats <- tme_long %>%
  group_by(Signature) %>%
  kruskal_test(ssGSEA_Score ~ Subtype) %>%
  adjust_pvalue(method = "BH") %>%
  arrange(p.adj)

write_xlsx(tme_stats, "results/tables/multiomics/TME_Signature_Subtype_Stats.xlsx")

p_tme_box <- ggplot(tme_long, aes(x = Subtype, y = ssGSEA_Score, fill = Subtype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 0.9, alpha = 0.35) +
  facet_wrap(~Signature, scales = "free_y", ncol = 4) +
  scale_fill_manual(values = subtype_colors) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 2.8, label.y.npc = "top") +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", strip.text = element_text(face = "bold", size = 8.5)) +
  labs(
    title    = "Tumor Microenvironment (TME) & Immune Deconvolution Across CESC Subtypes",
    subtitle = "Single-sample GSEA (ssGSEA) enrichment scores (Kruskal-Wallis test)",
    x        = "Histological / Molecular Subtype",
    y        = "Normalized ssGSEA Score"
  )

ggsave("results/figures/multiomics/Boxplot_TME_Signatures_By_Subtype.pdf",
       plot = p_tme_box, width = 12, height = 10, device = "pdf")

# Heatmap of TME signatures ordered by Subtype
ordered_cases <- clinical_curated %>%
  filter(submitter_id %in% colnames(ssgsea_tme)) %>%
  arrange(Subtype)

mat_tme_heat <- ssgsea_tme[, ordered_cases$submitter_id, drop = FALSE]
annot_tme <- data.frame(
  Subtype   = ordered_cases$Subtype,
  row.names = ordered_cases$submitter_id
)

pdf("results/figures/multiomics/Heatmap_TME_Deconvolution.pdf", width = 10, height = 6.5)
pheatmap(
  mat_tme_heat,
  scale             = "row",
  annotation_col    = annot_tme,
  annotation_colors = list(Subtype = subtype_colors),
  cluster_cols      = FALSE,
  show_colnames     = FALSE,
  fontsize_row      = 9.5,
  color             = colorRampPalette(rev(brewer.pal(11, "RdYlBu")))(100),
  main              = "Tumor Microenvironment & Immune Architecture Across TCGA-CESC (N = 222)"
)
dev.off()

# ==============================================================================
# 5. UNIFIED MULTI-OMIC MASTER TABLE (CLINICAL + SNV + CNV + TMB + SSGSEA)
# ==============================================================================
key_drivers <- c("PIK3CA", "TTN", "KMT2C", "KMT2D", "KRAS", "ERBB2", "TP53", "LRP1B", "EP300", "FBXW7")

maf_df_clean <- maf_combined@data %>%
  as.data.frame() %>%
  mutate(case_id = substr(Tumor_Sample_Barcode, 1, 12)) %>%
  filter(Hugo_Symbol %in% key_drivers) %>%
  distinct(case_id, Hugo_Symbol) %>%
  mutate(Mut_Status = "Mutated") %>%
  pivot_wider(names_from = Hugo_Symbol, values_from = Mut_Status, names_prefix = "Mut_", values_fill = "WT")

multiomic_master <- clinical_curated %>%
  dplyr::rename(case_id = submitter_id) %>%
  left_join(tmb_data, by = "case_id") %>%
  left_join(maf_df_clean, by = "case_id") %>%
  left_join(
    ascat3_sheet %>% dplyr::select(-Subtype),
    by = c("case_id" = "Case_ID")
  ) %>%
  left_join(
    as.data.frame(t(ssgsea_tme)) %>% rownames_to_column("case_id"),
    by = "case_id"
  ) %>%
  left_join(
    as.data.frame(t(ssgsea_hallmark[c("HALLMARK_PI3K_AKT_MTOR_SIGNALING",
                                      "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
                                      "HALLMARK_INTERFERON_GAMMA_RESPONSE",
                                      "HALLMARK_G2M_CHECKPOINT",
                                      "HALLMARK_HYPOXIA"), , drop = FALSE])) %>%
      rownames_to_column("case_id"),
    by = "case_id"
  )

# Ensure all Mut_* columns have "WT" instead of NA for unmutated patients
mut_cols <- grep("^Mut_", names(multiomic_master), value = TRUE)
multiomic_master <- multiomic_master %>%
  mutate(across(all_of(mut_cols), ~ replace_na(.x, "WT")))

write_xlsx(multiomic_master, "results/tables/multiomics/Table_S7_Multiomic_Integrated_Master.xlsx")

# ==============================================================================
# 6. MULTI-OMIC CORRELATIONS: APOBEC SIGNATURE vs. TMB & PIK3CA ALTERATIONS
# ==============================================================================
# 6.1 APOBEC3A/B ssGSEA score vs. log10(TMB + 1) across subtypes
p_apobec_tmb <- ggplot(multiomic_master %>% filter(!is.na(total_perMB), !is.na(APOBEC_Mutagenesis)),
                       aes(x = APOBEC_Mutagenesis, y = log10(total_perMB + 1), color = Subtype)) +
  geom_point(alpha = 0.75, size = 2.2) +
  geom_smooth(method = "lm", se = TRUE, alpha = 0.15) +
  scale_color_manual(values = subtype_colors) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = "top") +
  theme_bw(base_size = 11) +
  labs(
    title    = "APOBEC Mutagenesis Transcriptomic Activity vs. Tumor Mutational Burden",
    subtitle = "Spearman rank correlation across TCGA-CESC histological subtypes",
    x        = "APOBEC3 Family ssGSEA Score",
    y        = "log10(TMB per Mb + 1)"
  )

ggsave("results/figures/multiomics/Scatter_APOBEC_vs_TMB.pdf",
       plot = p_apobec_tmb, width = 7.5, height = 5.5, device = "pdf")

# 6.2 Combined PIK3CA multi-omic activation (SNV + 3q26 Gain) vs. PI3K-AKT-mTOR Hallmark
multiomic_pik3ca <- multiomic_master %>%
  filter(!is.na(PIK3CA_3q26_Status), !is.na(HALLMARK_PI3K_AKT_MTOR_SIGNALING)) %>%
  mutate(
    PIK3CA_MultiOmic = case_when(
      Mut_PIK3CA == "Mutated" & PIK3CA_3q26_Status == "Amplification/Gain" ~ "Mut + 3q26 Gain",
      Mut_PIK3CA == "Mutated" & PIK3CA_3q26_Status != "Amplification/Gain" ~ "Mut Only",
      Mut_PIK3CA == "WT"      & PIK3CA_3q26_Status == "Amplification/Gain" ~ "3q26 Gain Only",
      TRUE ~ "Diploid / WT"
    ),
    PIK3CA_MultiOmic = factor(
      PIK3CA_MultiOmic,
      levels = c("Diploid / WT", "3q26 Gain Only", "Mut Only", "Mut + 3q26 Gain")
    )
  )

p_pik3ca_axis <- ggplot(multiomic_pik3ca, aes(x = PIK3CA_MultiOmic, y = HALLMARK_PI3K_AKT_MTOR_SIGNALING, fill = PIK3CA_MultiOmic)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.15, size = 1.4, alpha = 0.45) +
  scale_fill_brewer(palette = "YlOrRd") +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y.npc = "top") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none") +
  labs(
    title    = "Convergent Somatic & Copy-Number Activation of the PI3K-AKT-mTOR Axis",
    subtitle = "Stratified by PIK3CA SNV and 3q26 ASCAT3 Copy-Number Status (N = 222)",
    x        = "PIK3CA Multi-Omic Alteration Class",
    y        = "HALLMARK_PI3K_AKT_MTOR_SIGNALING (ssGSEA)"
  )

ggsave("results/figures/multiomics/Boxplot_PIK3CA_MultiOmic_Pathway_Score.pdf",
       plot = p_pik3ca_axis, width = 7.5, height = 5.5, device = "pdf")

# 6.3 Multivariable Cox Proportional Hazards Model (Subtype + TMB + Age + PIK3CA)
cox_df <- multiomic_master %>%
  filter(!is.na(overall_survival), overall_survival > 0, !is.na(deceased), !is.na(total_perMB)) %>%
  mutate(
    log_TMB    = log10(total_perMB + 1),
    Subtype    = factor(as.character(Subtype), levels = c("SCC", "AA", "CMSN")),
    Mut_PIK3CA = factor(as.character(Mut_PIK3CA), levels = c("WT", "Mutated"))
  ) %>%
  dplyr::select(overall_survival, deceased, Subtype, age_at_index, log_TMB, Mut_PIK3CA) %>%
  as.data.frame()

cox_fit <- coxph(Surv(overall_survival, deceased) ~ Subtype + age_at_index + log_TMB + Mut_PIK3CA, data = cox_df)
cox_summary <- broom::tidy(cox_fit, exponentiate = TRUE, conf.int = TRUE)
write_xlsx(cox_summary, "results/tables/multiomics/Multivariable_Cox_OS_Summary.xlsx")

pdf("results/figures/multiomics/Forest_Plot_Multivariable_Cox_OS.pdf", width = 8, height = 5)
print(ggforest(cox_fit, data = cox_df, main = "Multivariable Cox Proportional Hazards Model — Overall Survival"))
dev.off()

# Save checkpoint for final publication figure assembly (Script 07)
save(
  mat_vst_symbol, ssgsea_hallmark, ssgsea_tme, tme_long, tme_stats,
  multiomic_master, multiomic_pik3ca, cox_fit, cox_summary,
  p_tme_box, p_apobec_tmb, p_pik3ca_axis,
  file = "data/processed/06_multiomic_objects.RData"
)

cat("Script 06 completed successfully. TME ssGSEA, multi-omic master table, and Cox model saved.\n")