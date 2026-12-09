# ==============================================================================
# SCRIPT 05: TRANSCRIPTOMICS — PCA, DESEQ2 PAIRWISE DEGS & HALLMARK GSEA
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(max.print = 999999)

# 1. Load required libraries & checkpoints from Scripts 01–04
library(SummarizedExperiment)
library(DESeq2)
library(tidyverse)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(org.Hs.eg.db)
library(msigdbr)
library(clusterProfiler)
library(enrichplot)
library(writexl)

load("data/processed/01_cohort_data.RData")
load("data/processed/02_somatic_objects.RData")
load("data/processed/03_survival_and_rnaseq.RData")
load("data/processed/04_cnv_objects.RData")

dir.create("results/figures/transcriptomics", recursive = TRUE, showWarnings = FALSE)
dir.create("results/tables/transcriptomics",  recursive = TRUE, showWarnings = FALSE)

# Standardized subtype color palette
subtype_colors <- c(
  "SCC"  = "#E41A1C",
  "AA"   = "#377EB8",
  "CMSN" = "#4DAF4A"
)

# ==============================================================================
# 2. GLOBAL PCA ON VARIANCE-STABILIZED EXPRESSION (TOP 1,000 VARIABLE GENES)
# ==============================================================================
rv <- rowVars(assay(vsd_all))
select_top <- order(rv, decreasing = TRUE)[seq_len(min(1000, length(rv)))]
pca_res <- prcomp(t(assay(vsd_all)[select_top, ]))
percentVar <- round(100 * (pca_res$sdev^2 / sum(pca_res$sdev^2)), 1)

pca_df <- data.frame(
  PC1     = pca_res$x[, 1],
  PC2     = pca_res$x[, 2],
  Subtype = col_metadata$Subtype,
  case_id = col_metadata$case_id
)

p_pca <- ggplot(pca_df, aes(x = PC1, y = PC2, color = Subtype)) +
  geom_point(size = 2.6, alpha = 0.85) +
  stat_ellipse(level = 0.80, linewidth = 0.8, linetype = "dashed") +
  scale_color_manual(values = subtype_colors) +
  theme_bw(base_size = 12) +
  labs(
    title    = "Global Transcriptomic Architecture Across TCGA-CESC Subtypes",
    subtitle = "PCA of top 1,000 most variable genes (VST-normalized)",
    x        = paste0("PC1 (", percentVar[1], "% variance)"),
    y        = paste0("PC2 (", percentVar[2], "% variance)")
  )

ggsave("results/figures/transcriptomics/PCA_Subtypes_Top1000.pdf",
       plot = p_pca, width = 7, height = 5.5, device = "pdf")

# ==============================================================================
# 3. PAIRWISE DIFFERENTIAL EXPRESSION (DESEQ2)
# ==============================================================================
dds_de <- DESeq(dds_all)

# Map Ensembl IDs cleanly to HGNC symbols
ensembl_clean <- gsub("\\..*", "", rownames(dds_de))
gene_symbols <- mapIds(
  org.Hs.eg.db,
  keys      = ensembl_clean,
  column    = "SYMBOL",
  keytype   = "ENSEMBL",
  multiVals = "first"
)

extract_de_contrast <- function(dds_obj, contrast_vec, out_xlsx) {
  res <- results(dds_obj, contrast = contrast_vec, alpha = 0.05)
  res_df <- as.data.frame(res) %>%
    rownames_to_column("Ensembl_ID") %>%
    mutate(
      Ensembl_Clean = gsub("\\..*", "", Ensembl_ID),
      Symbol        = unname(gene_symbols[Ensembl_Clean]),
      Regulation    = case_when(
        !is.na(padj) & padj < 0.05 & log2FoldChange >=  1 ~ "Up",
        !is.na(padj) & padj < 0.05 & log2FoldChange <= -1 ~ "Down",
        TRUE ~ "NS"
      )
    ) %>%
    arrange(padj, desc(abs(log2FoldChange)))
  
  write_xlsx(res_df, out_xlsx)
  return(res_df)
}

res_AA_vs_SCC   <- extract_de_contrast(dds_de, c("Subtype", "AA", "SCC"),
                                       "results/tables/transcriptomics/DESeq2_AA_vs_SCC.xlsx")
res_CMSN_vs_SCC <- extract_de_contrast(dds_de, c("Subtype", "CMSN", "SCC"),
                                       "results/tables/transcriptomics/DESeq2_CMSN_vs_SCC.xlsx")
res_CMSN_vs_AA  <- extract_de_contrast(dds_de, c("Subtype", "CMSN", "AA"),
                                       "results/tables/transcriptomics/DESeq2_CMSN_vs_AA.xlsx")

# ==============================================================================
# 4. VOLCANO PLOTS FOR PAIRWISE SUBTYPE CONTRASTS
# ==============================================================================
plot_subtype_volcano <- function(res_df, title_txt, subtitle_txt, out_pdf) {
  df_v <- res_df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(
      neg_log10_padj = pmin(-log10(padj), 50),
      Label_Gene     = ifelse(
        !is.na(Symbol) & Symbol != "" & Regulation != "NS" &
          (abs(log2FoldChange) >= 2.5 | neg_log10_padj >= 12),
        Symbol, NA_character_
      )
    )
  
  # Cap labels to top 20 strongest DEGs to keep plot legible
  top_labels <- df_v %>%
    filter(!is.na(Label_Gene)) %>%
    arrange(padj, desc(abs(log2FoldChange))) %>%
    slice_head(n = 20) %>%
    pull(Ensembl_ID)
  
  df_v <- df_v %>%
    mutate(Label_Gene = ifelse(Ensembl_ID %in% top_labels, Symbol, NA_character_))
  
  p_vol <- ggplot(df_v, aes(x = log2FoldChange, y = neg_log10_padj, color = Regulation)) +
    geom_point(alpha = 0.65, size = 1.6) +
    geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    geom_text_repel(
      aes(label = Label_Gene),
      size          = 3.1,
      max.overlaps  = 25,
      box.padding   = 0.35,
      segment.color = "grey50",
      na.rm         = TRUE
    ) +
    scale_color_manual(values = c("Down" = "#3182BD", "NS" = "grey75", "Up" = "#DE2D26")) +
    theme_bw(base_size = 11) +
    labs(
      title    = title_txt,
      subtitle = subtitle_txt,
      x        = "log2 Fold Change",
      y        = "-log10(Adjusted P-value, capped at 50)"
    )
  
  ggsave(out_pdf, plot = p_vol, width = 7.5, height = 6, device = "pdf")
  return(p_vol)
}

p_vol_AA_SCC <- plot_subtype_volcano(
  res_AA_vs_SCC,
  "Differential Expression: Adenocarcinoma (AA) vs. Squamous (SCC)",
  "Threshold: |log2FC| >= 1, Benjamini-Hochberg FDR < 0.05",
  "results/figures/transcriptomics/Volcano_AA_vs_SCC.pdf"
)

p_vol_CMSN_SCC <- plot_subtype_volcano(
  res_CMSN_vs_SCC,
  "Differential Expression: Cystic/Mucinous/Serous (CMSN) vs. Squamous (SCC)",
  "Threshold: |log2FC| >= 1, Benjamini-Hochberg FDR < 0.05",
  "results/figures/transcriptomics/Volcano_CMSN_vs_SCC.pdf"
)

p_vol_CMSN_AA <- plot_subtype_volcano(
  res_CMSN_vs_AA,
  "Differential Expression: Cystic/Mucinous/Serous (CMSN) vs. Adenocarcinoma (AA)",
  "Threshold: |log2FC| >= 1, Benjamini-Hochberg FDR < 0.05",
  "results/figures/transcriptomics/Volcano_CMSN_vs_AA.pdf"
)

# ==============================================================================
# 5. UNSUPERVISED HEATMAP OF TOP 50 SUBTYPE-DISCRIMINATING DEGS
# ==============================================================================
top50_genes <- bind_rows(
  res_AA_vs_SCC   %>% filter(Regulation != "NS", !is.na(Symbol)) %>% slice_head(n = 25),
  res_CMSN_vs_SCC %>% filter(Regulation != "NS", !is.na(Symbol)) %>% slice_head(n = 25)
) %>%
  distinct(Ensembl_Clean, .keep_all = TRUE) %>%
  distinct(Symbol, .keep_all = TRUE) %>%
  slice_head(n = 50)

mat_heat <- mat_vst_all[top50_genes$Ensembl_Clean, , drop = FALSE]
rownames(mat_heat) <- top50_genes$Symbol

# Order columns cleanly by Subtype (SCC -> AA -> CMSN)
col_order <- order(col_metadata$Subtype)
mat_heat <- mat_heat[, col_order, drop = FALSE]

annot_col <- data.frame(
  Subtype   = col_metadata$Subtype[col_order],
  row.names = colnames(mat_heat)
)

pdf("results/figures/transcriptomics/Heatmap_Top50_Subtype_DEGs.pdf", width = 10, height = 8)
pheatmap(
  mat_heat,
  scale                   = "row",
  annotation_col          = annot_col,
  annotation_colors       = list(Subtype = subtype_colors),
  cluster_cols            = FALSE,
  show_colnames           = FALSE,
  fontsize_row            = 8,
  color                   = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
  main                    = "Top 50 Subtype-Discriminating Transcripts Across TCGA-CESC (N = 222)"
)
dev.off()

# ==============================================================================
# 6. MSIGDB HALLMARK GENE SET ENRICHMENT ANALYSIS (GSEA)
# ==============================================================================
hallmark_t2g <- msigdbr(species = "Homo sapiens", category = "H") %>%
  dplyr::select(gs_name, gene_symbol)

run_hallmark_gsea <- function(res_df, out_xlsx, out_pdf, title_txt) {
  ranked_df <- res_df %>%
    filter(!is.na(Symbol), Symbol != "", !is.na(stat)) %>%
    group_by(Symbol) %>%
    slice_max(order_by = abs(stat), n = 1, with_ties = FALSE) %>%
    ungroup() %>%
    arrange(desc(stat))
  
  gene_list <- ranked_df$stat
  names(gene_list) <- ranked_df$Symbol
  
  set.seed(42)
  gsea_res <- GSEA(
    geneList      = gene_list,
    TERM2GENE     = hallmark_t2g,
    pvalueCutoff  = 0.05,
    pAdjustMethod = "BH",
    verbose       = FALSE
  )
  
  gsea_df <- as.data.frame(gsea_res)
  write_xlsx(gsea_df, out_xlsx)
  
  if (nrow(gsea_df) > 0) {
    p_dot <- dotplot(gsea_res, showCategory = 15, split = ".sign") +
      facet_grid(. ~ .sign) +
      theme_bw(base_size = 10) +
      labs(title = title_txt)
    ggsave(out_pdf, plot = p_dot, width = 9.5, height = 6.5, device = "pdf")
  }
  return(gsea_res)
}

gsea_AA_vs_SCC <- run_hallmark_gsea(
  res_AA_vs_SCC,
  "results/tables/transcriptomics/GSEA_Hallmark_AA_vs_SCC.xlsx",
  "results/figures/transcriptomics/GSEA_Dotplot_AA_vs_SCC.pdf",
  "MSigDB Hallmark GSEA: AA vs. SCC"
)

gsea_CMSN_vs_SCC <- run_hallmark_gsea(
  res_CMSN_vs_SCC,
  "results/tables/transcriptomics/GSEA_Hallmark_CMSN_vs_SCC.xlsx",
  "results/figures/transcriptomics/GSEA_Dotplot_CMSN_vs_SCC.pdf",
  "MSigDB Hallmark GSEA: CMSN vs. SCC"
)

gsea_CMSN_vs_AA <- run_hallmark_gsea(
  res_CMSN_vs_AA,
  "results/tables/transcriptomics/GSEA_Hallmark_CMSN_vs_AA.xlsx",
  "results/figures/transcriptomics/GSEA_Dotplot_CMSN_vs_AA.pdf",
  "MSigDB Hallmark GSEA: CMSN vs. AA"
)

# Save checkpoint for downstream modules (Scripts 06–07)
save(
  subtype_colors, dds_de,
  res_AA_vs_SCC, res_CMSN_vs_SCC, res_CMSN_vs_AA,
  gsea_AA_vs_SCC, gsea_CMSN_vs_SCC, gsea_CMSN_vs_AA,
  p_pca, p_vol_AA_SCC, p_vol_CMSN_SCC, p_vol_CMSN_AA,
  file = "data/processed/05_transcriptomics_objects.RData"
)

cat("Script 05 completed successfully. PCA, DESeq2 DEGs, Heatmap, and Hallmark GSEA saved.\n")