# ==============================================================================
# SCRIPT 04: FOCAL CNV (GISTIC2.0) & GENE-LEVEL ASCAT3 DOSAGE INTEGRATION
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(timeout = max(1000000, getOption("timeout")))
options(max.print = 999999)

# 1. Load required libraries & checkpoints from Scripts 01–03
library(TCGAbiolinks)
library(SummarizedExperiment)
library(DESeq2)
library(maftools)
library(tidyverse)
library(ggpubr)
library(org.Hs.eg.db)
library(writexl)
library(openxlsx)

load("data/processed/01_cohort_data.RData")
load("data/processed/02_somatic_objects.RData")
load("data/processed/03_survival_and_rnaseq.RData")

dir.create("results/figures/cnv/GISTIC2", recursive = TRUE, showWarnings = FALSE)
dir.create("results/figures/cnv/ASCAT3",  recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/cnv",          recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 2. GISTIC v2.0.23 FOCAL CNV ANALYSIS ACROSS SUBTYPES (SCC, AA, CMSN)
# ==============================================================================
run_gistic_subtype <- function(subtype_tag, label_name, search_dirs) {
  gistic_dir <- search_dirs[file.exists(file.path(search_dirs, "all_lesions.conf_90.txt"))][1]
  
  if (is.na(gistic_dir)) {
    message(sprintf("[%s] GISTIC2.0 files not found locally in %s; skipping GISTIC2 plots.",
                    subtype_tag, paste(search_dirs, collapse = " or ")))
    return(NULL)
  }
  
  gistic_obj <- readGistic(
    gisticAllLesionsFile = file.path(gistic_dir, "all_lesions.conf_90.txt"),
    gisticAmpGenesFile    = file.path(gistic_dir, "amp_genes.conf_90.txt"),
    gisticDelGenesFile    = file.path(gistic_dir, "del_genes.conf_90.txt"),
    gisticScoresFile      = file.path(gistic_dir, "scores.gistic"),
    isTCGA                = TRUE
  )
  
  # Export GISTIC summary matrices
  write_xlsx(as.data.frame(gistic_obj@data),             sprintf("results/tables/cnv/2_Data_GISTIC_%s.xlsx", label_name))
  write_xlsx(as.data.frame(gistic_obj@cnv.summary),      sprintf("results/tables/cnv/3_CNV_Summary_%s.xlsx", label_name))
  write_xlsx(as.data.frame(gistic_obj@cytoband.summary), sprintf("results/tables/cnv/4_Cytoband_Summary_%s.xlsx", label_name))
  write_xlsx(as.data.frame(gistic_obj@gis.scores),       sprintf("results/tables/cnv/5_GISC_Scores_%s.xlsx", label_name))
  
  # Genome-wide focal GISTIC ChromPlot
  pdf(sprintf("results/figures/cnv/GISTIC2/Genome_Plot_%s.pdf", label_name), width = 9, height = 5)
  gisticChromPlot(gistic = gistic_obj, fdrCutOff = 0.05, markBands = "all")
  dev.off()
  
  # Cytoband Bubble Plot
  pdf(sprintf("results/figures/cnv/GISTIC2/Bubble_Plot_%s.pdf", label_name), width = 8, height = 6)
  gisticBubblePlot(gistic = gistic_obj)
  dev.off()
  
  return(gistic_obj)
}

gistic_squamous <- run_gistic_subtype(
  "SCC", "Squamous",
  c("data/gistic_files/SCC",
    "~/Escritorio/R/TCGA_2/GitHub/data/gistic_files/SCC")
)
gistic_adenomas <- run_gistic_subtype(
  "AA", "Adenomas",
  c("data/gistic_files/AA",
    "~/Escritorio/R/TCGA_2/GitHub/data/gistic_files/AA")
)
gistic_cystic <- run_gistic_subtype(
  "CMSN", "Cystic",
  c("data/gistic_files/CMSN",
    "~/Escritorio/R/TCGA_2/GitHub/data/gistic_files/CMSN")
)

# ==============================================================================
# 3. GDC GENE-LEVEL COPY NUMBER (ASCAT3) DOWNLOAD & PREPARATION (N = 222)
# ==============================================================================
query_cnv <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Copy Number Variation",
  data.type = "Gene Level Copy Number",
  workflow.type = "ASCAT3",
  access = "open",
  barcode = all_cases
)

GDCdownload(query_cnv, method = "api", files.per.chunk = 10)
cnv_se <- GDCprepare(query_cnv)

cnv_mat  <- assay(cnv_se)
row_meta <- as.data.frame(rowData(cnv_se))

# ==============================================================================
# 4. UNIFIED COHORT VST NORMALIZATION FOR CIS-DOSAGE TRANSCRIPT CORRELATION
# ==============================================================================
dds_all <- DESeqDataSetFromMatrix(
  countData = counts_matrix_all,
  colData   = col_metadata,
  design    = ~ Subtype
)
keep_all <- rowSums(counts(dds_all) >= 10) >= 15
dds_all  <- dds_all[keep_all, ]
vsd_all  <- vst(dds_all, blind = FALSE)

mat_vst_all <- assay(vsd_all)
rownames(mat_vst_all) <- gsub("\\..*", "", rownames(mat_vst_all))

target_symbols <- c("PIK3CA", "ERBB2", "KRAS", "KMT2C", "AKT1", "MTOR", "LDHA", "HK2", "SOX2", "MAPK1", "MAP2K1")
target_ensembl <- mapIds(
  org.Hs.eg.db,
  keys      = target_symbols,
  column    = "ENSEMBL",
  keytype   = "SYMBOL",
  multiVals = "first"
)

df_expr_base <- data.frame(
  case_id = col_metadata$case_id,
  Subtype = col_metadata$Subtype,
  stringsAsFactors = FALSE
)

for (i in seq_along(target_symbols)) {
  ens <- target_ensembl[i]
  if (!is.na(ens) && ens %in% rownames(mat_vst_all)) {
    df_expr_base[[target_symbols[i]]] <- mat_vst_all[ens, ]
  }
}

df_expr_base <- df_expr_base %>% distinct(case_id, .keep_all = TRUE)

# Helper to extract ASCAT3 integer copy-number calls for any driver gene
extract_ascat3_gene <- function(gene_symbol, fallback_ensembl) {
  if ("gene_name" %in% colnames(row_meta) && gene_symbol %in% row_meta$gene_name) {
    idx <- which(row_meta$gene_name == gene_symbol)[1]
  } else {
    idx <- grep(fallback_ensembl, rownames(cnv_mat))[1]
  }
  raw_vec <- cnv_mat[idx, ]
  data.frame(
    sample_id = names(raw_vec),
    CNV_Call  = as.numeric(raw_vec),
    stringsAsFactors = FALSE
  ) %>%
    mutate(case_id = substr(sample_id, 1, 12)) %>%
    distinct(case_id, .keep_all = TRUE)
}

# ==============================================================================
# 5. CIS-DOSAGE INTEGRATION: 3q26 (PIK3CA) & 17q12 (ERBB2)
# ==============================================================================

# --- 5.1 PIK3CA (3q26) Copy Number vs. mRNA Expression ---
df_pik3ca_cnv <- extract_ascat3_gene("PIK3CA", "ENSG00000121879")

df_cnv_plot <- df_expr_base %>%
  inner_join(df_pik3ca_cnv, by = "case_id") %>%
  mutate(
    CNV_Status = case_when(
      CNV_Call > 2  ~ "Amplification/Gain",
      CNV_Call == 2 ~ "Diploid",
      CNV_Call < 2  ~ "Deletion/Loss"
    )
  ) %>%
  filter(!is.na(CNV_Status)) %>%
  mutate(CNV_Status = factor(CNV_Status, levels = c("Deletion/Loss", "Diploid", "Amplification/Gain")))

p_cnv <- ggplot(df_cnv_plot, aes(x = CNV_Status, y = PIK3CA, fill = CNV_Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
  facet_wrap(~Subtype, scales = "free_x") +
  theme_bw() +
  scale_fill_manual(values = c(
    "Deletion/Loss"      = "#3182BD",
    "Diploid"            = "#9ECAE1",
    "Amplification/Gain" = "#DE2D26"
  )) +
  labs(
    title = "Impact of PIK3CA (3q26) Copy Number Alterations on mRNA Expression",
    x = "Copy Number Status (ASCAT3)",
    y = "PIK3CA Normalized Expression (vst)"
  ) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y.npc = "top")

ggsave("results/figures/cnv/ASCAT3/Boxplot_PIK3CA_CNV_vs_Expression.pdf",
       plot = p_cnv, width = 8.5, height = 4.5, device = "pdf")

# --- 5.2 ERBB2 (17q12) Copy Number vs. mRNA Expression ---
df_erbb2_cnv <- extract_ascat3_gene("ERBB2", "ENSG00000141736") %>%
  dplyr::rename(ERBB2_CNV = CNV_Call)

df_erbb2_plot <- df_expr_base %>%
  inner_join(df_erbb2_cnv, by = "case_id") %>%
  mutate(
    ERBB2_CNV_Status = case_when(
      ERBB2_CNV > 2  ~ "Amplification/Gain",
      ERBB2_CNV == 2 ~ "Diploid",
      ERBB2_CNV < 2  ~ "Deletion/Loss"
    )
  ) %>%
  filter(!is.na(ERBB2_CNV_Status)) %>%
  mutate(ERBB2_CNV_Status = factor(ERBB2_CNV_Status, levels = c("Deletion/Loss", "Diploid", "Amplification/Gain")))

p_erbb2_cnv <- ggplot(df_erbb2_plot, aes(x = ERBB2_CNV_Status, y = ERBB2, fill = ERBB2_CNV_Status)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7) +
  geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
  facet_wrap(~Subtype, scales = "free_x") +
  theme_bw() +
  scale_fill_manual(values = c(
    "Deletion/Loss"      = "#3182BD",
    "Diploid"            = "#9ECAE1",
    "Amplification/Gain" = "#DE2D26"
  )) +
  labs(
    title = "ERBB2 (17q12 locus) Copy Number Alterations vs. mRNA Expression",
    x = "ERBB2 Copy Number Status",
    y = "ERBB2 Expression (vst)"
  ) +
  stat_compare_means(method = "kruskal.test", label = "p.format", label.y.npc = "top")

ggsave("results/figures/cnv/ASCAT3/Boxplot_ERBB2_CNV_vs_Expression.pdf",
       plot = p_erbb2_cnv, width = 8.5, height = 4.5, device = "pdf")

# ==============================================================================
# 6. EXPORT INTERACTIVE ASCAT3 GENE-LEVEL CNV WORKBOOK
# ==============================================================================
ascat3_sheet <- df_cnv_plot %>%
  dplyr::select(
    Case_ID = case_id,
    Subtype,
    PIK3CA_3q26_CopyNumber = CNV_Call,
    PIK3CA_3q26_Status     = CNV_Status,
    PIK3CA_mRNA_VST        = PIK3CA
  ) %>%
  left_join(
    df_erbb2_plot %>%
      dplyr::select(
        Case_ID = case_id,
        ERBB2_17q12_CopyNumber = ERBB2_CNV,
        ERBB2_17q12_Status     = ERBB2_CNV_Status,
        ERBB2_mRNA_VST         = ERBB2
      ),
    by = "Case_ID"
  ) %>%
  distinct(Case_ID, .keep_all = TRUE)

wb_ascat3 <- createWorkbook()
addWorksheet(wb_ascat3, "ASCAT3_Gene_CNV")
writeDataTable(
  wb_ascat3,
  sheet      = "ASCAT3_Gene_CNV",
  x          = ascat3_sheet,
  tableStyle = "TableStyleMedium2",
  withFilter = TRUE
)
setColWidths(wb_ascat3, sheet = "ASCAT3_Gene_CNV", cols = 1:ncol(ascat3_sheet), widths = "auto")
saveWorkbook(wb_ascat3, "results/tables/cnv/ASCAT3_Gene_CNV.xlsx", overwrite = TRUE)

# Save RData checkpoint for downstream modules (Scripts 05–07)
save(
  gistic_squamous, gistic_adenomas, gistic_cystic,
  cnv_se, dds_all, vsd_all, mat_vst_all, df_expr_base,
  df_cnv_plot, df_erbb2_plot, p_cnv, p_erbb2_cnv, ascat3_sheet,
  file = "data/processed/04_cnv_objects.RData"
)

cat("Script 04 completed successfully. GISTIC2.0 and ASCAT3 cis-dosage outputs saved.\n")