# ==============================================================================
# SCRIPT 03: KAPLAN-MEIER SURVIVAL & CLINICOPATHOLOGICAL TMB STRATIFICATION
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(timeout = max(1000000, getOption("timeout")))
options(max.print = 999999)

# 1. Load required libraries & checkpoints from Scripts 01–02
library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(survival)
library(survminer)
library(tidyverse)
library(rstatix)
library(ggpubr)
library(writexl)

load("data/processed/01_cohort_data.RData")
load("data/processed/02_somatic_objects.RData")

dir.create("results/figures/survival/SCC",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/survival/AA",   recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/survival/CMSN", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/survival",       recursive = TRUE, showWarnings = FALSE)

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

# ==============================================================================
# 2. PREPARE UNIFIED RNA-SEQ (STAR - COUNTS) & VST MATRICES (N = 222)
# ==============================================================================
query_transcriptome <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Transcriptome Profiling",
  experimental.strategy = "RNA-Seq",
  workflow.type = "STAR - Counts",
  data.type = "Gene Expression Quantification",
  sample.type = "Primary Tumor",
  access = "open",
  barcode = all_cases
)

# Uses files already cached on disk by Script 01 (downloads only if missing)
GDCdownload(query_transcriptome, method = "api", files.per.chunk = 10)
tcga_data_all <- GDCprepare(query_transcriptome, summarizedExperiment = TRUE)

counts_matrix_all <- assay(tcga_data_all, "unstranded")
gene_metadata_all <- as.data.frame(rowData(tcga_data_all))
col_metadata <- as.data.frame(colData(tcga_data_all)) %>%
  mutate(
    case_id = substr(sample, 1, 12),
    Subtype = case_when(
      case_id %in% squamous_vector ~ "SCC",
      case_id %in% adenomas_vector ~ "AA",
      case_id %in% cystic_vector   ~ "CMSN",
      TRUE ~ NA_character_
    ),
    Subtype = factor(Subtype, levels = c("SCC", "AA", "CMSN"))
  )

# Helper to compute subtype-specific VST matrix (matching your subtype DESeq2 VST workflow)
compute_subtype_vst <- function(subtype_cases, export_counts_path = NULL, export_meta_prefix = NULL) {
  idx <- which(col_metadata$case_id %in% subtype_cases)
  sub_counts <- counts_matrix_all[, idx, drop = FALSE]
  sub_coldata <- col_metadata[idx, , drop = FALSE]
  
  if (!is.null(export_counts_path)) {
    counts_df <- as.data.frame(sub_counts) %>% tibble::rownames_to_column("Genes.ID")
    write_xlsx(counts_df, export_counts_path)
  }
  if (!is.null(export_meta_prefix)) {
    write_xlsx(flatten_for_excel(gene_metadata_all), paste0(export_meta_prefix, "_gene_metadata.xlsx"))
    write_xlsx(flatten_for_excel(sub_coldata),       paste0(export_meta_prefix, "_coldata_metadata.xlsx"))
  }
  
  dds_sub <- DESeqDataSetFromMatrix(
    countData = sub_counts,
    colData   = sub_coldata,
    design    = ~ 1
  )
  keep_sub <- rowSums(counts(dds_sub)) >= 10
  dds_sub  <- dds_sub[keep_sub, ]
  vsd_sub  <- vst(dds_sub, blind = FALSE)
  return(assay(vsd_sub))
}

cesc_matrix_vst_squamous <- compute_subtype_vst(
  squamous_vector,
  export_counts_path = "results/tables/survival/counts_squamous.xlsx",
  export_meta_prefix = "results/tables/survival/squamous"
)
cesc_matrix_vst_adenomas <- compute_subtype_vst(adenomas_vector)
cesc_matrix_vst_cystic   <- compute_subtype_vst(cystic_vector)

# ==============================================================================
# 3. KAPLAN-MEIER SURVIVAL BY DRIVER GENE EXPRESSION (HIGH vs. LOW MEDIAN)
# ==============================================================================
plot_gene_km <- function(vst_mat, clin_df, target_gene, out_pdf) {
  gene_df <- vst_mat %>%
    as.data.frame() %>%
    tibble::rownames_to_column(var = "gene_id") %>%
    tidyr::pivot_longer(cols = -gene_id, names_to = "case_id", values_to = "counts") %>%
    dplyr::left_join(gene_metadata_all, by = "gene_id") %>%
    dplyr::filter(gene_name == target_gene)
  
  med_val <- median(gene_df$counts, na.rm = TRUE)
  gene_df <- gene_df %>%
    mutate(
      strata  = ifelse(counts >= med_val, "HIGH", "LOW"),
      case_id = substr(case_id, 1, 12)
    ) %>%
    distinct(case_id, .keep_all = TRUE) %>%
    inner_join(clin_df, by = c("case_id" = "submitter_id"))
  
  fit <- survfit(Surv(overall_survival, deceased) ~ strata, data = gene_df)
  p_km <- ggsurvplot(
    fit,
    data       = gene_df,
    pval       = TRUE,
    risk.table = TRUE,
    title      = paste0(target_gene, " mRNA Expression (Median Split)")
  )
  
  pdf(out_pdf, width = 7, height = 6, onefile = FALSE)
  print(p_km)
  dev.off()
  return(fit)
}

# --- 3.1 SCC (n = 182): TTN, PIK3CA, KMT2C ---
fit_ttn_squamous    <- plot_gene_km(cesc_matrix_vst_squamous, squamous_clinical, "TTN",    "results/figures/survival/SCC/KM_TTN.pdf")
fit_pik3ca_squamous <- plot_gene_km(cesc_matrix_vst_squamous, squamous_clinical, "PIK3CA", "results/figures/survival/SCC/KM_PIK3CA.pdf")
fit_kmt2c_squamous  <- plot_gene_km(cesc_matrix_vst_squamous, squamous_clinical, "KMT2C",  "results/figures/survival/SCC/KM_KMT2C.pdf")

# --- 3.2 AA (n = 23): TTN, PIK3CA, ERBB2 ---
fit_ttn_adenomas    <- plot_gene_km(cesc_matrix_vst_adenomas, adenomas_clinical, "TTN",    "results/figures/survival/AA/KM_TTN.pdf")
fit_pik3ca_adenomas <- plot_gene_km(cesc_matrix_vst_adenomas, adenomas_clinical, "PIK3CA", "results/figures/survival/AA/KM_PIK3CA.pdf")
fit_erbb2_adenomas  <- plot_gene_km(cesc_matrix_vst_adenomas, adenomas_clinical, "ERBB2",  "results/figures/survival/AA/KM_ERBB2.pdf")

# --- 3.3 CMSN (n = 17): PIK3CA, TP53, LRP1B ---
fit_pik3ca_cystic   <- plot_gene_km(cesc_matrix_vst_cystic,   cystic_clinical,   "PIK3CA", "results/figures/survival/CMSN/KM_PIK3CA.pdf")
fit_tp53_cystic     <- plot_gene_km(cesc_matrix_vst_cystic,   cystic_clinical,   "TP53",   "results/figures/survival/CMSN/KM_TP53.pdf")
fit_lrp1b_cystic    <- plot_gene_km(cesc_matrix_vst_cystic,   cystic_clinical,   "LRP1B",  "results/figures/survival/CMSN/KM_LRP1B.pdf")

# ==============================================================================
# 4. TMB SURVIVAL (KAPLAN-MEIER) & CLINICOPATHOLOGICAL STRATIFICATION
# ==============================================================================
run_tmb_clinical_suite <- function(sample_summary_df, clin_df, subtype_tag, y_pos_stat) {
  med_tmb <- median(sample_summary_df$total, na.rm = TRUE)
  
  tmb_clin <- sample_summary_df %>%
    mutate(
      strata  = ifelse(total >= med_tmb, "HIGH", "LOW"),
      case_id = substr(Tumor_Sample_Barcode, 1, 12)
    ) %>%
    inner_join(clin_df, by = c("case_id" = "submitter_id"))
  
  # 4.1 Kaplan-Meier OS stratified by TMB (High vs. Low)
  fit_tmb <- survfit(Surv(overall_survival, deceased) ~ strata, data = tmb_clin)
  p_tmb_km <- ggsurvplot(
    fit_tmb,
    data         = tmb_clin,
    palette      = "aaas",
    pval         = TRUE,
    risk.table   = TRUE,
    ggtheme      = theme_bw(),
    xlab         = "Time (days)",
    ylab         = "Survival rate",
    legend.labs  = c("High TMB", "Low TMB"),
    legend.title = ""
  )
  pdf(sprintf("results/figures/survival/%s/survival_rate_TMB_%s.pdf", subtype_tag, subtype_tag),
      width = 7, height = 6, onefile = FALSE)
  print(p_tmb_km)
  dev.off()
  
  # Helper for Wilcox boxplots (handles rare single-observation levels cleanly)
  plot_clin_box <- function(df_sub, group_col, x_label, out_file) {
    df_sub <- df_sub %>% filter(!is.na(.data[[group_col]]))
    n_levels <- length(unique(df_sub[[group_col]]))
    min_per_grp <- min(table(df_sub[[group_col]]))
    
    p <- ggboxplot(
      df_sub, x = group_col, y = "total", fill = group_col,
      palette = "Set1", xlab = x_label, ylab = "TMB", legend.title = x_label
    ) + theme_bw()
    
    if (n_levels >= 2 && min_per_grp >= 2) {
      stat_df <- df_sub %>%
        wilcox_test(as.formula(paste("total ~", group_col)), p.adjust.method = "none")
      p <- p + stat_pvalue_manual(stat_df, y.position = c(y_pos_stat), tip.length = 0.02)
    }
    ggsave(out_file, plot = p, height = 5, width = 4, dpi = 400, bg = "white", device = "pdf")
  }
  
  # 4.2 Age (<=60 vs >60)
  df_age <- tmb_clin %>%
    mutate(age_criteria = ifelse(age_at_index > 60, ">60", "<=60"))
  plot_clin_box(df_age, "age_criteria", "Age",
                sprintf("results/figures/survival/%s/age_%s.pdf", subtype_tag, subtype_tag))
  
  # 4.3 AJCC-T (T1-2 vs T3-4)
  df_t <- tmb_clin %>%
    mutate(AJCC_T = case_when(
      ajcc_pathologic_t %in% c("T1", "T1a", "T1a1", "T1b", "T1b1", "T1b2",
                               "T2", "T2a", "T2a1", "T2a2", "T2b") ~ "T1-2",
      ajcc_pathologic_t %in% c("T3", "T3a", "T3b", "T4") ~ "T3-4",
      TRUE ~ NA_character_
    ))
  plot_clin_box(df_t, "AJCC_T", "AJCC-T",
                sprintf("results/figures/survival/%s/AJCC-T_%s.pdf", subtype_tag, subtype_tag))
  
  # 4.4 AJCC-N (N0 vs N1)
  df_n <- tmb_clin %>%
    mutate(AJCC_N = case_when(
      ajcc_pathologic_n == "N0" ~ "N0",
      ajcc_pathologic_n == "N1" ~ "N1",
      TRUE ~ NA_character_
    ))
  plot_clin_box(df_n, "AJCC_N", "AJCC-N",
                sprintf("results/figures/survival/%s/AJCC-N_%s.pdf", subtype_tag, subtype_tag))
  
  # 4.5 AJCC-M (M0 vs M1)
  df_m <- tmb_clin %>%
    mutate(AJCC_M = case_when(
      ajcc_pathologic_m == "M0" ~ "M0",
      ajcc_pathologic_m == "M1" ~ "M1",
      TRUE ~ NA_character_
    ))
  plot_clin_box(df_m, "AJCC_M", "AJCC-M",
                sprintf("results/figures/survival/%s/AJCC-M_%s.pdf", subtype_tag, subtype_tag))
  
  return(tmb_clin)
}

squamous_TMB_clin <- run_tmb_clinical_suite(maftools.squamous.sample.summary, squamous_clinical, "SCC",  1810)
adenomas_TMB_clin <- run_tmb_clinical_suite(maftools.adenomas.sample.summary, adenomas_clinical, "AA",   1050)
cystic_TMB_clin   <- run_tmb_clinical_suite(maftools.cystic.sample.summary,   cystic_clinical,   "CMSN", 160)

# Save checkpoint for downstream modules (Scripts 04–07)
save(
  tcga_data_all, counts_matrix_all, gene_metadata_all, col_metadata,
  cesc_matrix_vst_squamous, cesc_matrix_vst_adenomas, cesc_matrix_vst_cystic,
  squamous_TMB_clin, adenomas_TMB_clin, cystic_TMB_clin,
  file = "data/processed/03_survival_and_rnaseq.RData"
)

cat("Script 03 completed successfully. KM survival and clinicopathological plots saved.\n")