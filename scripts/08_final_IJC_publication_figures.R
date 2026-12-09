# ==============================================================================
# SCRIPT 08: FINAL IJC PUBLICATION MEGA-FIGURES (FIGURES 1 TO 5, 600 DPI)
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(max.print = 999999)

# 1. Load required libraries & checkpoints from Scripts 01–06
library(SummarizedExperiment)
library(DESeq2)
library(maftools)
library(tidyverse)
library(readxl)
library(ggpubr)
library(pheatmap)
library(RColorBrewer)
library(org.Hs.eg.db)
library(msigdbr)
library(clusterProfiler)
library(ggplotify)
library(patchwork)
library(cowplot)
library(writexl)
library(openxlsx)

load("data/processed/01_cohort_data.RData")
load("data/processed/02_somatic_objects.RData")
load("data/processed/03_survival_and_rnaseq.RData")
load("data/processed/04_cnv_objects.RData")
load("data/processed/05_transcriptomics_objects.RData")
load("data/processed/06_multiomic_objects.RData")

dir.create("results/figures/final_IJC", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/final_IJC",  recursive = TRUE, showWarnings = FALSE)

# ==============================================================================
# 2. FIGURE 1: COMPLETE WORKFLOW, SUBTYPE ONCOPLOTS & MSK-IMPACT VALIDATION
# ==============================================================================

# --- Panel (A): Full-Width 3-Stage Multi-Omic Workflow ---
draw_box <- function(xmin, xmax, ymin, ymax, label, fill = "white", border = "#4A607A",
                     text_size = 3.1, fontface = "plain", text_color = "#111111") {
  list(
    annotate("rect", xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax,
             fill = fill, color = border, linewidth = 0.75),
    annotate("text", x = (xmin + xmax) / 2, y = (ymin + ymax) / 2, label = label,
             size = text_size, fontface = fontface, color = text_color,
             family = "sans", lineheight = 1.08)
  )
}

draw_arrow <- function(x1, y1, x2, y2, color = "#222222", lwd = 0.7) {
  annotate("segment", x = x1, y = y1, xend = x2, yend = y2,
           color = color, linewidth = lwd,
           arrow = arrow(length = unit(0.15, "cm"), type = "closed"))
}

p1a <- ggplot() +
  xlim(0, 100) + ylim(0, 100) +
  theme_void() +
  annotate("segment", x = 0.5, xend = 99.5, y = 79.5, yend = 79.5, linetype = "dashed", color = "#5C768D", linewidth = 0.55) +
  annotate("segment", x = 0.5, xend = 99.5, y = 41.5, yend = 41.5, linetype = "dashed", color = "#5E8C61", linewidth = 0.55) +
  annotate("text", x = 0.8, y = 89.5, label = "Data\nDownload", hjust = 0, fontface = "bold.italic", color = "#4A607A", size = 3.6, lineheight = 1.0) +
  annotate("text", x = 0.8, y = 60.5, label = "Data\nPreprocessing", hjust = 0, fontface = "bold.italic", color = "#9E4770", size = 3.6, lineheight = 1.0) +
  annotate("text", x = 0.8, y = 21.0, label = "Statistical &\nMulti-Omic\nAnalysis", hjust = 0, fontface = "bold.italic", color = "#4E7A51", size = 3.6, lineheight = 1.0) +
  
  # Section 1: Data Download
  draw_box(22, 48, 91.5, 99, "GDC Data Portal", fill = "#EBF2F7", border = "#4A607A", fontface = "bold", text_size = 3.4) +
  draw_box(22, 48, 81.5, 89, "TCGA-CESC Cases (n = 307)", fill = "#F8F9FA", border = "#4A607A", fontface = "bold", text_size = 3.1) +
  draw_arrow(35, 91.5, 35, 89) +
  
  draw_box(67, 95, 91.5, 99, "cBioPortal for Cancer Genomics", fill = "#EBF2F7", border = "#4A607A", fontface = "bold", text_size = 3.3) +
  draw_box(64, 80, 81.5, 89, "PanCancer Atlas\nCases (n = 297)", fill = "#F8F9FA", border = "#4A607A", fontface = "bold", text_size = 2.9) +
  draw_box(82, 99, 81.5, 89, "Validation Set\nMSK Cases (n = 177)", fill = "#FFF8E7", border = "#B07D2B", fontface = "bold", text_size = 2.9) +
  draw_arrow(76, 91.5, 72, 89) +
  draw_arrow(86, 91.5, 90.5, 89) +
  
  # Section 2: Data Preprocessing
  draw_arrow(35, 81.5, 35, 77.5) +
  draw_box(13, 57, 56, 77.5,
           "Multi-Omic Tri-Layer Cohort Filtering:\n• WES (Masked Somatic Mutation MAF)\n• Gene-Level CNV (ASCAT3) & RNA-seq (STAR Counts)\n• Primary Treatment-Naive Tumors, HPV16/18+ (n = 222)",
           fill = "#F9EBF2", border = "#9E4770", fontface = "bold", text_size = 2.95) +
  
  annotate("segment", x = 57, xend = 67.5, y = 66.5, yend = 66.5, color = "#222222", linewidth = 0.7) +
  draw_arrow(67.5, 66.5, 67.5, 81.5) +
  annotate("text", x = 62.2, y = 63.3, label = "same criteria", size = 2.65, fontface = "italic") +
  
  draw_box(13, 27, 43.5, 52.5, "Squamous cell\ncarcinomas (SCC)\nn = 182", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 2.9) +
  draw_box(28.2, 42.2, 43.5, 52.5, "Adenomas &\nadenocarcinomas (AA)\nn = 23", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 2.8) +
  draw_box(43.4, 57.4, 43.5, 52.5, "Cystic, mucinous &\nserous (CMSN)\nn = 17", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 2.8) +
  draw_arrow(24, 56, 20, 52.5) +
  draw_arrow(35, 56, 35.2, 52.5) +
  draw_arrow(46, 56, 50.4, 52.5) +
  
  draw_box(70, 97, 69, 77.5, "Segmentation (SEG) files\nn = 213", fill = "#F8F9FA", border = "#9E4770", fontface = "bold", text_size = 3.0) +
  draw_arrow(76, 81.5, 80, 77.5) +
  draw_box(66, 75.5, 57.5, 65, "SCC\nn = 173", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 2.85) +
  draw_box(77.5, 87, 57.5, 65, "AA\nn = 23", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 2.85) +
  draw_box(89, 98.5, 57.5, 65, "CMSN\nn = 17", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 2.85) +
  draw_arrow(76, 69, 70.8, 65) +
  draw_arrow(82.2, 69, 82.2, 65) +
  draw_arrow(89, 69, 93.8, 65) +
  
  draw_box(67, 87, 44.5, 52.5, "GISTIC v2.0.23", fill = "#EBF2F7", border = "#4A607A", fontface = "bold", text_size = 3.15) +
  draw_box(90.5, 99, 44.5, 52.5, "hg19", fill = "#F1F7ED", border = "#5E8C61", fontface = "bold", text_size = 3.1) +
  draw_arrow(70.8, 57.5, 73, 52.5) +
  draw_arrow(82.2, 57.5, 79, 52.5) +
  draw_arrow(93.8, 57.5, 84, 52.5) +
  draw_arrow(90.5, 48.5, 87, 48.5) +
  
  # Section 3: 4 Analytical Pillars
  draw_arrow(35.2, 43.5, 35.2, 39.5) +
  draw_arrow(77, 44.5, 77, 39.5) +
  
  draw_box(13, 33.5, 30.5, 38.5, "1. SNV, Drivers & TMB", fill = "#EBF2F7", border = "#4A607A", fontface = "bold", text_size = 3.05) +
  draw_box(13, 33.5, 16, 28.5, "maftools & MSK Validation:\nOncoplots, Lollipop Hotspots,\nCo-occurrence & KMT2C-TMB", fill = "white", border = "#7A8B99", text_size = 2.75) +
  draw_box(13, 33.5, 1.5, 14, "survival / survminer:\nKaplan-Meier OS & AJCC\nTNM Stage Stratification", fill = "white", border = "#7A8B99", text_size = 2.75) +
  draw_arrow(23.25, 30.5, 23.25, 28.5) +
  draw_arrow(23.25, 16, 23.25, 14) +
  
  draw_box(35, 55.5, 30.5, 38.5, "2. Focal & Gene-Level CNV", fill = "#FFF8E7", border = "#B07D2B", fontface = "bold", text_size = 3.05) +
  draw_box(35, 55.5, 16, 28.5, "GISTIC2.0 ChromPlots:\n3q26, 17q12, 8q24, 19q12\nSignificant Focal Peaks", fill = "white", border = "#B09A7A", text_size = 2.75) +
  draw_box(35, 55.5, 1.5, 14, "ASCAT3 Dosage Integration:\n3q26->PIK3CA & 17q12->ERBB2\nCis-Expression Regulation", fill = "white", border = "#B09A7A", text_size = 2.75) +
  draw_arrow(45.25, 30.5, 45.25, 28.5) +
  draw_arrow(45.25, 16, 45.25, 14) +
  
  draw_box(57, 77.5, 30.5, 38.5, "3. Transcriptomics & GSEA", fill = "#F9EBF2", border = "#9E4770", fontface = "bold", text_size = 3.05) +
  draw_box(57, 77.5, 16, 28.5, "DESeq2 (VST Normalization):\nTop-50 Lineage Clustering\n(Squamous vs. Mucinous)", fill = "white", border = "#9E7A8B", text_size = 2.75) +
  draw_box(57, 77.5, 1.5, 14, "clusterProfiler (GSEA):\nMSigDB Hallmark Pathways\n& KRAS-LDHA Glycolysis", fill = "white", border = "#9E7A8B", text_size = 2.75) +
  draw_arrow(67.25, 30.5, 67.25, 28.5) +
  draw_arrow(67.25, 16, 67.25, 14) +
  
  draw_box(79, 99.5, 30.5, 38.5, "4. TIME & Tri-Omic Map", fill = "#F1F7ED", border = "#4E7A51", fontface = "bold", text_size = 3.05) +
  draw_box(79, 99.5, 16, 28.5, "GSVA (ssGSEA Deconvolution):\nCD8+ T Cells, Tregs, M1/M2\n& Immune Checkpoints", fill = "white", border = "#7A997C", text_size = 2.75) +
  draw_box(79, 99.5, 1.5, 14, "Integrative Stratification:\nTMB-CD8 Uncoupling &\nActionable Subtype Axes", fill = "white", border = "#7A997C", text_size = 2.75) +
  draw_arrow(89.25, 30.5, 89.25, 28.5) +
  draw_arrow(89.25, 16, 89.25, 14)

# --- Panels (B), (C), (D): Unclipped Subtype Oncoplots ---
col_onco <- RColorBrewer::brewer.pal(n = 8, name = "Set1")
names(col_onco) <- c("Frame_Shift_Del", "Missense_Mutation", "Nonsense_Mutation",
                     "Multi_Hit", "Frame_Shift_Ins", "In_Frame_Ins",
                     "Splice_Site", "In_Frame_Del")

p1b <- as.ggplot(~oncoplot(
  maf = maftools.input.squamous, top = 15, removeNonMutated = TRUE,
  sortByMutation = TRUE, colors = col_onco, draw_titv = FALSE,
  fontSize = 0.60, gene_mar = 5.5, legendFontSize = 0.01, titleText = "SCC (n = 182)"
)) + theme(plot.margin = margin(2, 6, 0, 6))

p1c <- as.ggplot(~oncoplot(
  maf = maftools.input.adenomas, top = 15, removeNonMutated = TRUE,
  sortByMutation = TRUE, colors = col_onco, draw_titv = FALSE,
  fontSize = 0.60, gene_mar = 5.5, legendFontSize = 0.01, titleText = "AA (n = 23)"
)) + theme(plot.margin = margin(2, 6, 0, 6))

p1d <- as.ggplot(~oncoplot(
  maf = maftools.input.cystic, top = 15, removeNonMutated = TRUE,
  sortByMutation = TRUE, colors = col_onco, draw_titv = FALSE,
  fontSize = 0.60, gene_mar = 5.5, legendFontSize = 0.01, titleText = "CMSN (n = 17)"
)) + theme(plot.margin = margin(2, 6, 0, 6))

df_onco_leg <- tibble(
  Variant = factor(names(col_onco), levels = names(col_onco)),
  x = 1:8, y = 1
)
p_onco_legend <- ggplot(df_onco_leg, aes(x = x, y = y, fill = Variant)) +
  geom_tile(width = 0.6, height = 0.6) +
  scale_fill_manual(values = col_onco, name = "Variant Classification:   ") +
  theme_void() +
  theme(
    legend.position = "bottom",
    legend.margin = margin(t = 0, b = 2),
    legend.title = element_text(face = "bold", size = 9.5, margin = margin(r = 10)),
    legend.text = element_text(size = 8.5, margin = margin(r = 10)),
    legend.key.size = unit(0.36, "cm")
  ) +
  guides(fill = guide_legend(nrow = 1))

leg_grob <- cowplot::get_legend(p_onco_legend)
p_leg_wrapped <- wrap_elements(leg_grob) +
  plot_layout(tag_level = "new") +
  theme(plot.margin = margin(0, 0, 0, 0))

# --- Panel (E): External MSK-IMPACT Validation ---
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

# Locate Table_S2_Validation_set.xlsx automatically across standard project directories
val_candidates <- c(
  "Table_S2_Validation_set.xlsx",
  "Table S2 - Validation set_2.xlsx",
  "data/Table_S2_Validation_set.xlsx",
  "data/Table S2 - Validation set_2.xlsx",
  "~/Escritorio/R/TCGA_2/Table_S2_Validation_set.xlsx",
  "~/Escritorio/R/TCGA_2/GitHub/data/Table_S2_Validation_set.xlsx"
)
val_file <- val_candidates[file.exists(val_candidates)][1]
if (is.na(val_file)) stop("Table_S2_Validation_set.xlsx not found. Please place it in the working directory or data/.")

msk_mut_sheet <- read_excel(val_file, sheet = "Mutated Genes")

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

p1e <- ggplot(df_val, aes(x = Gene, y = Frequency, fill = Group)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.70, color = "black", linewidth = 0.35) +
  geom_text(aes(label = sprintf("%.1f%%", Frequency)),
            position = position_dodge(width = 0.78), vjust = -0.35, size = 2.8, family = "sans") +
  scale_fill_manual(values = c(
    "TCGA-CESC: SCC (n = 182)"  = "#E41A1C",
    "TCGA-CESC: AA (n = 23)"    = "#377EB8",
    "TCGA-CESC: CMSN (n = 17)"  = "#4DAF4A",
    "MSK-IMPACT: All (n = 177)" = "#FF7F00"
  )) +
  scale_y_continuous(limits = c(0, max(df_val$Frequency, na.rm = TRUE) + 6.5), expand = c(0, 0)) +
  theme_bw(base_family = "sans", base_size = 10) +
  labs(
    x = "Recurrent Driver Gene",
    y = "Mutation Frequency (%)",
    fill = "Cohort & Histological Group:  "
  ) +
  theme(
    axis.title = element_text(face = "bold", size = 9.5),
    axis.text.x = element_text(face = "bold.italic", size = 10, color = "black"),
    axis.text.y = element_text(size = 9, color = "black"),
    legend.position = "top",
    legend.margin = margin(t = 2, b = 4),
    legend.title = element_text(face = "bold", size = 9.5),
    legend.text = element_text(size = 9),
    plot.margin = margin(4, 8, 4, 8)
  ) +
  guides(fill = guide_legend(nrow = 1))

bottom_section <- (p_leg_wrapped / p1e) + plot_layout(heights = c(0.11, 1))

fig1_complete <- (p1a) / (p1b | p1c | p1d) / bottom_section +
  plot_layout(heights = c(1.65, 1.15, 0.88)) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"))

ggsave("results/figures/final_IJC/Figure_1_Complete_Landscape.pdf", fig1_complete, width = 14.5, height = 16, dpi = 600)
ggsave("results/figures/final_IJC/Figure_1_Complete_Landscape.png", fig1_complete, width = 14.5, height = 16, dpi = 600)

# ==============================================================================
# 3. FIGURE 2: TOP-50 VARIABLE TRANSCRIPTS HEATMAP & CLEAN GSEA LOLLIPOP PLOTS
# ==============================================================================
varianzas <- apply(assay(vsd_all), 1, var)
top50_indices <- head(order(varianzas, decreasing = TRUE), 50)
mat_top50 <- assay(vsd_all)[top50_indices, ]

gene_symbols_hm <- mapIds(
  org.Hs.eg.db,
  keys = gsub("\\..*", "", rownames(mat_top50)),
  column = "SYMBOL",
  keytype = "ENSEMBL",
  multiVals = "first"
)
rownames(mat_top50) <- ifelse(!is.na(gene_symbols_hm), gene_symbols_hm, rownames(mat_top50))

annotation_col <- data.frame(
  Subtype = col_metadata$Subtype,
  row.names = colnames(vsd_all)
)
annotation_colors <- list(
  Subtype = c(SCC = "#E41A1C", AA = "#377EB8", CMSN = "#4DAF4A")
)

hm_grob <- as.ggplot(pheatmap(
  mat_top50,
  scale = "row",
  annotation_col = annotation_col,
  annotation_colors = annotation_colors,
  show_colnames = FALSE,
  show_rownames = TRUE,
  fontsize_row = 6.5,
  treeheight_row = 20,
  treeheight_col = 20,
  color = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
  silent = TRUE
))

clean_gsea_plot <- function(gsea_obj, title_text) {
  df <- as.data.frame(gsea_obj@result) %>%
    arrange(p.adjust) %>%
    head(10) %>%
    mutate(
      Pathway = gsub("^HALLMARK_", "", Description),
      Pathway = gsub("_", " ", Pathway),
      Pathway = str_to_title(Pathway),
      Direction = ifelse(NES > 0, "Enriched", "Depleted")
    )
  
  ggplot(df, aes(x = NES, y = reorder(Pathway, NES), fill = -log10(p.adjust), size = setSize)) +
    geom_segment(aes(x = 0, xend = NES, y = Pathway, yend = Pathway), color = "grey60", linewidth = 0.7) +
    geom_point(shape = 21, color = "black", stroke = 0.6) +
    scale_fill_gradient(low = "#3182BD", high = "#DE2D26", name = "-log10(FDR)") +
    scale_size_continuous(range = c(2.5, 6), name = "Gene Set Size") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
    theme_bw(base_family = "sans", base_size = 9) +
    labs(title = title_text, x = "Normalized Enrichment Score (NES)", y = NULL) +
    theme(
      plot.title = element_text(size = 9.5, face = "bold", hjust = 0.5),
      axis.text.y = element_text(size = 8, color = "black"),
      legend.position = "right",
      legend.key.size = unit(0.35, "cm"),
      legend.title = element_text(size = 7.5, face = "bold"),
      legend.text = element_text(size = 7)
    )
}

p2b <- clean_gsea_plot(gsea_AA_vs_SCC,   "AA vs. SCC")
p2c <- clean_gsea_plot(gsea_CMSN_vs_SCC, "CMSN vs. SCC")
p2d <- clean_gsea_plot(gsea_CMSN_vs_AA,  "CMSN vs. AA")

fig2_v2 <- (hm_grob | (p2b / p2c / p2d)) +
  plot_layout(widths = c(1.05, 1.15)) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"))

ggsave("results/figures/final_IJC/Figure_2_Transcriptomics_GSEA_v2.pdf", fig2_v2, width = 15, height = 11, dpi = 600)
ggsave("results/figures/final_IJC/Figure_2_Transcriptomics_GSEA_v2.png", fig2_v2, width = 16, height = 11, dpi = 600)

# ==============================================================================
# 4. FIGURE 3: GENOME-TRANSCRIPTOME CIS-REGULATION (VIOLIN + BOXPLOT + JITTER)
# ==============================================================================
mut_pik3ca_cases <- unique(substr(subsetMaf(maf_combined, genes = "PIK3CA")@clinical.data$Tumor_Sample_Barcode, 1, 12))
mut_kras_cases   <- unique(substr(subsetMaf(maf_combined, genes = "KRAS")@clinical.data$Tumor_Sample_Barcode,   1, 12))
mut_erbb2_cases  <- unique(substr(subsetMaf(maf_combined, genes = "ERBB2")@clinical.data$Tumor_Sample_Barcode,  1, 12))
mut_kmt2c_cases  <- unique(substr(subsetMaf(maf_combined, genes = "KMT2C")@clinical.data$Tumor_Sample_Barcode,  1, 12))

df_multi_drivers <- df_expr_base %>%
  mutate(
    PIK3CA_status = factor(ifelse(case_id %in% mut_pik3ca_cases, "Mutant", "WT"), levels = c("WT", "Mutant")),
    KRAS_status   = factor(ifelse(case_id %in% mut_kras_cases,   "Mutant", "WT"), levels = c("WT", "Mutant")),
    ERBB2_status  = factor(ifelse(case_id %in% mut_erbb2_cases,  "Mutant", "WT"), levels = c("WT", "Mutant")),
    KMT2C_status  = factor(ifelse(case_id %in% mut_kmt2c_cases,  "Mutant", "WT"), levels = c("WT", "Mutant"))
  )

make_violin_panel <- function(data, x_var, y_var, fill_var, palette_vals, x_lab, y_lab, test_method = "wilcox.test", angle_x = 0) {
  ggplot(data, aes(x = .data[[x_var]], y = .data[[y_var]], fill = .data[[fill_var]])) +
    geom_violin(trim = FALSE, alpha = 0.45, color = NA) +
    geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.85, color = "black") +
    geom_jitter(width = 0.12, alpha = 0.45, size = 1.2) +
    facet_wrap(~Subtype, scales = "free_x") +
    scale_fill_manual(values = palette_vals) +
    stat_compare_means(method = test_method, label = "p.format", size = 3, label.y.npc = 0.95) +
    theme_bw(base_family = "sans", base_size = 9.5) +
    labs(x = x_lab, y = y_lab) +
    theme(
      legend.position = "none",
      strip.background = element_rect(fill = "#F0F0F0"),
      strip.text = element_text(face = "bold", size = 9),
      axis.title = element_text(face = "bold", size = 9),
      axis.text.x = element_text(angle = angle_x, hjust = ifelse(angle_x > 0, 1, 0.5), size = 8)
    )
}

p3a_v2 <- make_violin_panel(
  df_multi_drivers, "PIK3CA_status", "PIK3CA", "PIK3CA_status",
  c("WT" = "#4A90E2", "Mutant" = "#D0021B"),
  "PIK3CA Mutation Status", "PIK3CA Expression (vst)"
)

p3b_v2 <- make_violin_panel(
  df_cnv_plot, "CNV_Status", "PIK3CA", "CNV_Status",
  c("Deletion/Loss" = "#3182BD", "Diploid" = "#9ECAE1", "Amplification/Gain" = "#DE2D26"),
  "3q26 Copy Number (ASCAT3)", "PIK3CA Expression (vst)", angle_x = 20
)

# Compute facet-wise p-values safely for ERBB2 (Kruskal-Wallis for >=3 groups, Wilcoxon for 2 groups)
erbb2_pvals <- df_erbb2_plot %>%
  filter(!is.na(ERBB2_CNV_Status), !is.na(ERBB2)) %>%
  mutate(ERBB2_CNV_Status = droplevels(ERBB2_CNV_Status)) %>%
  group_by(Subtype) %>%
  summarise(
    n_groups = n_distinct(ERBB2_CNV_Status),
    p_val = if (n_groups >= 3) {
      kruskal.test(ERBB2 ~ ERBB2_CNV_Status)$p.value
    } else if (n_groups == 2) {
      wilcox.test(ERBB2 ~ ERBB2_CNV_Status)$p.value
    } else {
      NA_real_
    },
    y_pos = max(ERBB2, na.rm = TRUE) * 1.03,
    .groups = "drop"
  ) %>%
  filter(!is.na(p_val)) %>%
  mutate(label = sprintf("p = %.3g", p_val))

p3c_v2 <- ggplot(df_erbb2_plot, aes(x = ERBB2_CNV_Status, y = ERBB2, fill = ERBB2_CNV_Status)) +
  geom_violin(trim = FALSE, alpha = 0.45, color = NA) +
  geom_boxplot(width = 0.22, outlier.shape = NA, alpha = 0.85, color = "black") +
  geom_jitter(width = 0.12, alpha = 0.45, size = 1.2) +
  facet_wrap(~Subtype, scales = "free_x") +
  scale_fill_manual(values = c(
    "Deletion/Loss"      = "#3182BD",
    "Diploid"            = "#9ECAE1",
    "Amplification/Gain" = "#DE2D26"
  )) +
  geom_text(
    data = erbb2_pvals,
    aes(x = 1.3, y = y_pos, label = label),
    inherit.aes = FALSE,
    size = 3,
    family = "sans"
  ) +
  theme_bw(base_family = "sans", base_size = 9.5) +
  labs(x = "17q12 Copy Number (ASCAT3)", y = "ERBB2 Expression (vst)") +
  theme(
    legend.position = "none",
    strip.background = element_rect(fill = "#F0F0F0"),
    strip.text = element_text(face = "bold", size = 9),
    axis.title = element_text(face = "bold", size = 9),
    axis.text.x = element_text(angle = 20, hjust = 1, size = 8)
  )

p3d_v2 <- make_violin_panel(
  df_multi_drivers, "KRAS_status", "LDHA", "KRAS_status",
  c("WT" = "#4A90E2", "Mutant" = "#D0021B"),
  "KRAS Mutation Status", "LDHA Glycolytic Expression (vst)"
)

fig3_v2 <- (p3a_v2 | p3b_v2) / (p3c_v2 | p3d_v2) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"))

ggsave("results/figures/final_IJC/Figure_3_MultiOmic_CisRegulation_v2.pdf", fig3_v2, width = 13, height = 9, dpi = 600)
ggsave("results/figures/final_IJC/Figure_3_MultiOmic_CisRegulation_v2.png", fig3_v2, width = 13, height = 9, dpi = 600)

# ==============================================================================
# 5. FIGURE 4: IMMUNE MICROENVIRONMENT INFILTRATION & TMB CORRELATION
# ==============================================================================
immune_sets <- list(
  CD8_T_cells       = c("CD8A", "CD8B", "GZMA", "GZMB", "PRF1"),
  Cytotoxic_cells   = c("KLRK1", "NKG7", "GNLY", "GZMA", "GZMB"),
  Macrophage_M1     = c("NOS2", "IRF5", "STAT1", "CXCL9", "CXCL10"),
  Macrophage_M2     = c("CD163", "MRC1", "MSR1", "IL10", "TGFB1"),
  T_regulatory      = c("FOXP3", "IL2RA", "CTLA4", "IKZF2"),
  Immune_Checkpoint = c("CD274", "PDCD1", "CTLA4", "LAG3", "HAVCR2", "TIGIT")
)

calculate_ssgsea_ijc <- function(expr_mat, gene_sets, alpha = 0.25) {
  ranked_mat <- apply(expr_mat, 2, function(x) rank(x, ties.method = "average"))
  n_genes <- nrow(ranked_mat)
  
  scores <- matrix(0, nrow = length(gene_sets), ncol = ncol(expr_mat))
  rownames(scores) <- names(gene_sets)
  colnames(scores) <- colnames(expr_mat)
  
  for (i in seq_along(gene_sets)) {
    genes <- intersect(gene_sets[[i]], rownames(expr_mat))
    if (length(genes) < 2) next
    in_set <- rownames(expr_mat) %in% genes
    
    step_scores <- apply(ranked_mat, 2, function(r) {
      r_in <- r[in_set]^alpha
      sum_in <- sum(r_in)
      p_hit <- cumsum(sort(r_in, decreasing = TRUE)) / sum_in
      p_miss <- cumsum(!in_set) / (n_genes - length(genes))
      return(sum(p_hit) - sum(p_miss))
    })
    scores[i, ] <- step_scores
  }
  
  scores_norm <- t(apply(scores, 1, function(x) (x - min(x)) / (max(x) - min(x))))
  return(scores_norm)
}

immune_scores <- calculate_ssgsea_ijc(mat_vst_symbol, immune_sets)

df_immune_clean <- as.data.frame(t(immune_scores)) %>%
  rownames_to_column("case_id") %>%
  inner_join(df_multi_drivers %>% dplyr::select(case_id, Subtype), by = "case_id") %>%
  distinct(case_id, .keep_all = TRUE)

write_xlsx(df_immune_clean, "results/tables/final_IJC/Immune_Infiltration_ssGSEA.xlsx")

df_kmt2c_tmb <- df_multi_drivers %>%
  left_join(tmb_data, by = "case_id") %>%
  filter(!is.na(total))

df_tmb_immune <- df_immune_clean %>%
  left_join(tmb_data, by = "case_id") %>%
  filter(!is.na(total))

p4a_v2 <- make_violin_panel(df_kmt2c_tmb, "KMT2C_status", "total", "KMT2C_status",
                            c("WT" = "#4A90E2", "Mutant" = "#E67E22"),
                            "KMT2C Mutation Status", "Total Somatic Mutations (Log10)") +
  scale_y_log10()

p4b_v2 <- ggplot(df_tmb_immune, aes(x = total, y = CD8_T_cells)) +
  stat_density_2d(aes(fill = after_stat(level)), geom = "polygon", alpha = 0.18, show.legend = FALSE) +
  scale_fill_distiller(palette = "Greys", direction = 1) +
  geom_point(aes(color = Subtype), alpha = 0.85, size = 2.2) +
  geom_smooth(method = "lm", se = TRUE, color = "black", linetype = "dashed", linewidth = 0.8) +
  scale_x_log10() +
  scale_color_manual(values = c(SCC = "#E41A1C", AA = "#377EB8", CMSN = "#4DAF4A")) +
  stat_cor(method = "spearman", label.x.npc = "left", label.y.npc = 0.95, size = 3.2) +
  theme_bw(base_family = "sans", base_size = 9.5) +
  labs(x = "Tumor Mutational Burden (Log10 scale)", y = "CD8+ T-Cell Infiltration (ssGSEA)") +
  theme(legend.position = "bottom", axis.title = element_text(face = "bold", size = 9))

pvals_immune <- df_immune_clean %>%
  pivot_longer(cols = names(immune_sets), names_to = "Signature", values_to = "Score") %>%
  group_by(Signature) %>%
  summarise(p_val = kruskal.test(Score ~ Subtype)$p.value, .groups = "drop") %>%
  mutate(
    Signature_clean = gsub("_", " ", Signature),
    Sig_Label = case_when(
      p_val < 0.001 ~ sprintf("p = %.1e (***)", p_val),
      p_val < 0.01  ~ sprintf("p = %.4f (**)", p_val),
      p_val < 0.05  ~ sprintf("p = %.3f (*)", p_val),
      TRUE          ~ sprintf("p = %.2f (ns)", p_val)
    ),
    Is_Sig = ifelse(p_val < 0.05, "Significant (p < 0.05)", "Not significant")
  )

immune_summary <- df_immune_clean %>%
  pivot_longer(cols = names(immune_sets), names_to = "Signature", values_to = "Score") %>%
  group_by(Signature, Subtype) %>%
  summarise(Median_Score = median(Score, na.rm = TRUE), .groups = "drop") %>%
  mutate(Signature_clean = gsub("_", " ", Signature)) %>%
  left_join(pvals_immune, by = "Signature_clean")

p4c_v2 <- ggplot(immune_summary, aes(x = Subtype, y = Signature_clean)) +
  geom_point(aes(size = Median_Score, fill = Median_Score), shape = 21, color = "black", stroke = 0.8) +
  geom_text(
    data = distinct(immune_summary, Signature_clean, Sig_Label, Is_Sig),
    aes(x = 3.55, y = Signature_clean, label = Sig_Label,
        fontface = ifelse(Is_Sig == "Significant (p < 0.05)", "bold", "plain")),
    hjust = 0, size = 2.8, family = "sans", color = "black"
  ) +
  scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B", midpoint = 0.25, name = "Median ssGSEA") +
  scale_size_continuous(range = c(4, 10.5), name = "Infiltration Score") +
  scale_x_discrete(expand = expansion(add = c(0.5, 1.95))) +
  theme_bw(base_family = "sans", base_size = 9.5) +
  labs(x = "Histological Subtype", y = "TIME Signature") +
  theme(
    axis.title = element_text(face = "bold", size = 9),
    axis.text = element_text(size = 8.5, color = "black"),
    legend.position = "right",
    panel.grid.major.x = element_blank()
  )

fig4_v2 <- (p4a_v2 | p4b_v2 | p4c_v2) +
  plot_layout(widths = c(1.1, 1.05, 1.15)) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"))

ggsave("results/figures/final_IJC/Figure_4_TIME_Immunogenomics_v2.pdf", fig4_v2, width = 16, height = 5.5, dpi = 600)
ggsave("results/figures/final_IJC/Figure_4_TIME_Immunogenomics_v2.png", fig4_v2, width = 16, height = 5.5, dpi = 600)

# ==============================================================================
# 6. FIGURE 5: INTEGRATIVE MULTI-OMIC & THERAPEUTIC LANDSCAPE MAP
# ==============================================================================
df_fig5 <- df_multi_drivers %>%
  dplyr::select(case_id, Subtype, PIK3CA_status, KRAS_status, ERBB2_status, KMT2C_status, LDHA) %>%
  left_join(df_cnv_plot %>% dplyr::select(case_id, CNV_3q26 = CNV_Status), by = "case_id") %>%
  left_join(df_erbb2_plot %>% dplyr::select(case_id, CNV_17q12 = ERBB2_CNV_Status), by = "case_id") %>%
  left_join(df_immune_clean %>% dplyr::select(case_id, CD8_T_cells, T_regulatory, Immune_Checkpoint), by = "case_id") %>%
  left_join(tmb_data %>% dplyr::select(case_id, TMB = total), by = "case_id") %>%
  distinct(case_id, .keep_all = TRUE) %>%
  arrange(Subtype, desc(CNV_3q26), desc(KRAS_status), desc(KMT2C_status))

mat_continuous <- df_fig5 %>%
  mutate(Log10_TMB = log10(TMB + 1)) %>%
  dplyr::select(Log10_TMB, LDHA, CD8_T_cells, Immune_Checkpoint, T_regulatory) %>%
  as.matrix()

rownames(mat_continuous) <- df_fig5$case_id
mat_continuous_t <- t(scale(mat_continuous))
rownames(mat_continuous_t) <- c(
  "TMB (Log10)",
  "LDHA (Glycolysis)",
  "CD8+ T Cells (ssGSEA)",
  "Immune Checkpoints",
  "Regulatory T Cells (Tregs)"
)

annot_col_5 <- df_fig5 %>%
  dplyr::select(
    Subtype,
    `3q26 (PIK3CA)` = CNV_3q26,
    `17q12 (ERBB2)` = CNV_17q12,
    `PIK3CA Mut`    = PIK3CA_status,
    `KRAS Mut`      = KRAS_status,
    `KMT2C Mut`     = KMT2C_status
  ) %>%
  as.data.frame()
rownames(annot_col_5) <- df_fig5$case_id

annot_colors_5 <- list(
  Subtype = c(SCC = "#E41A1C", AA = "#377EB8", CMSN = "#4DAF4A"),
  `3q26 (PIK3CA)` = c("Deletion/Loss" = "#3182BD", "Diploid" = "#E0E0E0", "Amplification/Gain" = "#DE2D26"),
  `17q12 (ERBB2)` = c("Deletion/Loss" = "#3182BD", "Diploid" = "#E0E0E0", "Amplification/Gain" = "#FB6A4A"),
  `PIK3CA Mut`    = c(WT = "#F5F5F5", Mutant = "#2B2D42"),
  `KRAS Mut`      = c(WT = "#F5F5F5", Mutant = "#D90429"),
  `KMT2C Mut`     = c(WT = "#F5F5F5", Mutant = "#F77F00")
)

# Symmetric color scale breaks (-2.5 to +2.5) so extreme CD8+ outliers do not wash out contrast
hm_breaks <- seq(-2.5, 2.5, length.out = 101)

p5a <- as.ggplot(pheatmap(
  mat_continuous_t,
  cluster_cols      = FALSE,
  cluster_rows      = FALSE,
  annotation_col    = annot_col_5,
  annotation_colors = annot_colors_5,
  show_colnames     = FALSE,
  fontsize_row      = 9,
  color             = colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
  breaks            = hm_breaks,
  legend_breaks     = c(-2, -1, 0, 1, 2),
  legend_labels     = c("-2", "-1", "0", "1", "2"),
  na_col            = "#EEEEEE",
  silent            = TRUE
))

df_actionable <- df_fig5 %>%
  group_by(Subtype) %>%
  summarise(
    `3q26 Gain / PIK3CA`       = mean(CNV_3q26 == "Amplification/Gain" | PIK3CA_status == "Mutant", na.rm = TRUE) * 100,
    `KRAS Mut / Glycolysis`    = mean(KRAS_status == "Mutant", na.rm = TRUE) * 100,
    `17q12 Gain / ERBB2`       = mean(CNV_17q12 == "Amplification/Gain" | ERBB2_status == "Mutant", na.rm = TRUE) * 100,
    `KMT2C Mut (Hypermutator)` = mean(KMT2C_status == "Mutant", na.rm = TRUE) * 100,
    `High Checkpoint Niche`    = mean(Immune_Checkpoint > median(df_fig5$Immune_Checkpoint, na.rm = TRUE), na.rm = TRUE) * 100,
    `High Treg Niche`          = mean(T_regulatory > median(df_fig5$T_regulatory, na.rm = TRUE), na.rm = TRUE) * 100,
    .groups = "drop"
  ) %>%
  pivot_longer(-Subtype, names_to = "Biomarker", values_to = "Prevalence")

p5b <- ggplot(df_actionable, aes(x = Prevalence, y = reorder(Biomarker, Prevalence), fill = Subtype)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.65, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.1f%%", Prevalence)),
            position = position_dodge(width = 0.75), hjust = -0.15, size = 2.8, family = "sans") +
  scale_fill_manual(values = c(SCC = "#E41A1C", AA = "#377EB8", CMSN = "#4DAF4A")) +
  scale_x_continuous(limits = c(0, 105), expand = c(0, 0)) +
  theme_bw(base_family = "sans", base_size = 9.5) +
  labs(
    x = "Patients Harboring Alteration / Niche (%)",
    y = "Actionable Molecular Axis",
    fill = "Histological Subtype"
  ) +
  theme(
    legend.position = "bottom",
    axis.title = element_text(face = "bold", size = 9),
    axis.text = element_text(size = 8.5, color = "black")
  )

fig5_combined <- (p5a / p5b) +
  plot_layout(heights = c(1.35, 1)) +
  plot_annotation(tag_levels = "A", tag_prefix = "(", tag_suffix = ")") &
  theme(plot.tag = element_text(size = 12, face = "bold", family = "sans"))

ggsave("results/figures/final_IJC/Figure_5_Integrative_Therapeutic_Map.pdf", fig5_combined, width = 13, height = 10, dpi = 600)
ggsave("results/figures/final_IJC/Figure_5_Integrative_Therapeutic_Map.png", fig5_combined, width = 13, height = 10, dpi = 600)

cat("\n==============================================================================\n")
cat("SCRIPT 08 COMPLETED! Final 600-DPI IJC Manuscript Figures 1–5 saved in:\n")
cat("  -> results/figures/final_IJC/Figure_1_Complete_Landscape.{pdf,png}\n")
cat("  -> results/figures/final_IJC/Figure_2_Transcriptomics_GSEA_v2.{pdf,png}\n")
cat("  -> results/figures/final_IJC/Figure_3_MultiOmic_CisRegulation_v2.{pdf,png}\n")
cat("  -> results/figures/final_IJC/Figure_4_TIME_Immunogenomics_v2.{pdf,png}\n")
cat("  -> results/figures/final_IJC/Figure_5_Integrative_Therapeutic_Map.{pdf,png}\n")
cat("==============================================================================\n")