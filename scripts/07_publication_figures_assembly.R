# ==============================================================================
# SCRIPT 07: PUBLICATION MAIN FIGURES ASSEMBLY (FIGURES 01 TO 05)
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(max.print = 999999)

# 1. Load required libraries & checkpoints from Scripts 01–06
library(tidyverse)
library(ggpubr)
library(patchwork)
library(cowplot)
library(ggplotify)
library(maftools)
library(survival)
library(survminer)
library(RColorBrewer)

load("data/processed/01_cohort_data.RData")
load("data/processed/02_somatic_objects.RData")
load("data/processed/03_survival_and_rnaseq.RData")
load("data/processed/04_cnv_objects.RData")
load("data/processed/05_transcriptomics_objects.RData")
load("data/processed/06_multiomic_objects.RData")

dir.create("results/figures/publication", recursive = TRUE, showWarnings = FALSE)

# Helper to export every main figure in both vector PDF and 300-dpi PNG
save_pub_figure <- function(plot_obj, fig_basename, width, height) {
  pdf_path <- file.path("results/figures/publication", paste0(fig_basename, ".pdf"))
  png_path <- file.path("results/figures/publication", paste0(fig_basename, ".png"))
  ggsave(pdf_path, plot = plot_obj, width = width, height = height, device = "pdf", bg = "white")
  ggsave(png_path, plot = plot_obj, width = width, height = height, dpi = 300, bg = "white")
  cat(sprintf("Saved %s (.pdf and 300-dpi .png)\n", fig_basename))
}

# ==============================================================================
# FIGURE 01: COHORT ARCHITECTURE & SOMATIC MUTATIONAL LANDSCAPE (N = 222)
# ==============================================================================
# Panel 1A: Subtype sample distribution & vital status
fig1_a <- clinical_curated %>%
  dplyr::select(submitter_id, Subtype, deceased) %>%
  mutate(
    Vital_Label = ifelse(as.logical(deceased), "Deceased", "Alive"),
    Subtype     = factor(as.character(Subtype), levels = c("SCC", "AA", "CMSN"))
  ) %>%
  dplyr::count(Subtype, Vital_Label) %>%
  ggplot(aes(x = Subtype, y = n, fill = Vital_Label)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.25) +
  geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3.3, fontface = "bold") +
  scale_fill_manual(values = c("Alive" = "#74ADD1", "Deceased" = "#D73027"), name = "Vital Status") +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "top") +
  labs(
    title = "TCGA-CESC Primary Cohort",
    x     = "Histological Subtype",
    y     = "Number of Patients (n)"
  )

# Panel 1B: Tumor Mutational Burden (TMB per Mb) across subtypes
fig1_b <- multiomic_master %>%
  filter(!is.na(total_perMB)) %>%
  mutate(Subtype = factor(Subtype, levels = c("SCC", "AA", "CMSN"))) %>%
  ggplot(aes(x = Subtype, y = total_perMB + 0.01, fill = Subtype)) +
  geom_violin(alpha = 0.35, trim = FALSE, color = NA) +
  geom_boxplot(width = 0.28, outlier.shape = NA, alpha = 0.85) +
  geom_jitter(width = 0.12, size = 1.0, alpha = 0.45) +
  scale_y_log10() +
  scale_fill_manual(values = subtype_colors) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 3.2, label.y.npc = "top") +
  theme_bw(base_size = 10.5) +
  theme(legend.position = "none") +
  labs(
    title = "Tumor Mutational Burden (TMB)",
    x     = "Histological Subtype",
    y     = "TMB (Mutations / Mb, log10)"
  )

# Panel 1C: Cohort-wide Oncoplot captured as grob
fig1_c <- as.ggplot(function() {
  oncoplot(
    maf              = maf_combined,
    top              = 15,
    clinicalFeatures = "Subtype",
    sortByAnnotation = TRUE,
    annotationColor  = list(Subtype = subtype_colors),
    fontSize         = 0.65,
    legendFontSize   = 0.9,
    titleFontSize    = 1.0
  )
})

# Panel 1D: Somatic interactions (co-occurrence & mutual exclusivity)
fig1_d <- as.ggplot(function() {
  somaticInteractions(
    maf     = maf_combined,
    top     = 12,
    pvalue  = c(0.05, 0.01),
    fontSize = 0.65
  )
})

fig1_top <- (fig1_a | fig1_b) + plot_layout(widths = c(1, 1.3))
fig1_bot <- (fig1_c | fig1_d) + plot_layout(widths = c(1.35, 1))

figure_01 <- (fig1_top / fig1_bot) +
  plot_layout(heights = c(1, 1.55)) +
  plot_annotation(
    tag_levels = "A",
    title      = "Figure 1. Clinicopathological Architecture and Somatic Driver Landscape of TCGA-CESC",
    theme      = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_pub_figure(figure_01, "Figure_01_Somatic_Landscape", width = 14, height = 11)

# ==============================================================================
# FIGURE 02: FOCAL CNV PEAKS & CIS-DOSAGE TRANSCRIPTIONAL REGULATION
# ==============================================================================
# Panel 2A: GISTIC2.0 Genome ChromPlot (SCC reference peak architecture, if available)
if (!is.null(gistic_squamous)) {
  fig2_a <- as.ggplot(function() {
    gisticChromPlot(gistic = gistic_squamous, fdrCutOff = 0.05, markBands = "all")
  })
} else {
  fig2_a <- ggplot() +
    annotate("text", x = 0.5, y = 0.5, label = "GISTIC2.0 Focal Peak Profile\n(3q26.32 Gain / 17q12 Gain)", size = 4.5) +
    theme_void()
}

# Panel 2B: Subtype frequencies of 3q26 (PIK3CA) & 17q12 (ERBB2) gains
fig2_b <- ascat3_sheet %>%
  dplyr::select(Subtype, PIK3CA_3q26_Status, ERBB2_17q12_Status) %>%
  pivot_longer(
    cols      = c(PIK3CA_3q26_Status, ERBB2_17q12_Status),
    names_to  = "Locus",
    values_to = "CNV_State"
  ) %>%
  filter(!is.na(CNV_State)) %>%
  mutate(
    Locus     = recode(Locus,
                       "PIK3CA_3q26_Status" = "3q26 (PIK3CA)",
                       "ERBB2_17q12_Status" = "17q12 (ERBB2)"),
    Subtype   = factor(Subtype, levels = c("SCC", "AA", "CMSN")),
    CNV_State = factor(CNV_State, levels = c("Deletion/Loss", "Diploid", "Amplification/Gain"))
  ) %>%
  dplyr::count(Locus, Subtype, CNV_State) %>%
  group_by(Locus, Subtype) %>%
  mutate(Pct = 100 * n / sum(n)) %>%
  ggplot(aes(x = Subtype, y = Pct, fill = CNV_State)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.2) +
  facet_wrap(~Locus) +
  scale_fill_manual(values = c(
    "Deletion/Loss"      = "#3182BD",
    "Diploid"            = "#9ECAE1",
    "Amplification/Gain" = "#DE2D26"
  ), name = "ASCAT3 State") +
  theme_bw(base_size = 10) +
  theme(legend.position = "top", strip.text = element_text(face = "bold")) +
  labs(
    title = "Driver Locus Copy-Number Distribution",
    x     = "Histological Subtype",
    y     = "Proportion of Tumors (%)"
  )

# Panels 2C & 2D: Cis-dosage expression plots from Script 04
fig2_c <- p_cnv +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(size = 10.5, face = "bold"))

fig2_d <- p_erbb2_cnv +
  theme(legend.position = "none", axis.text.x = element_text(angle = 20, hjust = 1),
        plot.title = element_text(size = 10.5, face = "bold"))

figure_02 <- ((fig2_a | fig2_b) + plot_layout(widths = c(1.3, 1))) /
  (fig2_c | fig2_d) +
  plot_annotation(
    tag_levels = "A",
    title      = "Figure 2. Focal Copy-Number Alterations and Cis-Dosage Transcriptional Regulation",
    theme      = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_pub_figure(figure_02, "Figure_02_CNV_CisDosage", width = 14, height = 10)

# ==============================================================================
# FIGURE 03: TRANSCRIPTOMIC DIVERGENCE & MSIGDB HALLMARK ENRICHMENT
# ==============================================================================
fig3_a <- p_pca +
  theme(legend.position = "top", plot.title = element_text(size = 10.5, face = "bold"))

fig3_b <- p_vol_AA_SCC +
  theme(legend.position = "top", plot.title = element_text(size = 10.5, face = "bold"))

fig3_c <- p_vol_CMSN_SCC +
  theme(legend.position = "top", plot.title = element_text(size = 10.5, face = "bold"))

# Panel 3D: Comparative Hallmark GSEA NES summary across all 3 pairwise contrasts
gsea_combined_df <- bind_rows(
  as.data.frame(gsea_AA_vs_SCC)   %>% mutate(Contrast = "AA vs. SCC"),
  as.data.frame(gsea_CMSN_vs_SCC) %>% mutate(Contrast = "CMSN vs. SCC"),
  as.data.frame(gsea_CMSN_vs_AA)  %>% mutate(Contrast = "CMSN vs. AA")
)

if (nrow(gsea_combined_df) > 0) {
  top_hallmarks <- gsea_combined_df %>%
    group_by(Description) %>%
    summarise(min_padj = min(p.adjust, na.rm = TRUE), .groups = "drop") %>%
    arrange(min_padj) %>%
    slice_head(n = 14) %>%
    pull(Description)
  
  fig3_d <- gsea_combined_df %>%
    filter(Description %in% top_hallmarks) %>%
    mutate(
      Pathway  = gsub("^HALLMARK_", "", Description),
      Pathway  = gsub("_", " ", Pathway),
      neg_log10_fdr = pmin(-log10(p.adjust), 10)
    ) %>%
    ggplot(aes(x = Contrast, y = reorder(Pathway, NES), size = neg_log10_fdr, color = NES)) +
    geom_point() +
    scale_color_gradient2(low = "#3182BD", mid = "grey90", high = "#DE2D26", midpoint = 0, name = "NES") +
    scale_size_continuous(range = c(2.5, 6.5), name = "-log10(FDR)") +
    theme_bw(base_size = 9.5) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1),
          plot.title  = element_text(size = 10.5, face = "bold")) +
    labs(
      title = "MSigDB Hallmark Pathway Enrichment",
      x     = "Pairwise Contrast",
      y     = NULL
    )
} else {
  fig3_d <- ggplot() + theme_void()
}

figure_03 <- (fig3_a | fig3_b) / (fig3_c | fig3_d) +
  plot_annotation(
    tag_levels = "A",
    title      = "Figure 3. Subtype-Specific Transcriptomic Architecture and Hallmark Pathway Programs",
    theme      = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_pub_figure(figure_03, "Figure_03_Transcriptomics_GSEA", width = 14, height = 11)

# ==============================================================================
# FIGURE 04: TUMOR MICROENVIRONMENT (TME) & MULTI-OMIC AXIS CONVERGENCE
# ==============================================================================
key_tme_panels <- c(
  "CD8_T_Cells", "Cytotoxic_Activity", "T_Cell_Exhaustion",
  "M1_Macrophages", "CAF_Stromal", "EMT_Program"
)

fig4_a <- tme_long %>%
  filter(Signature %in% key_tme_panels) %>%
  mutate(
    Signature = factor(Signature, levels = key_tme_panels),
    Subtype   = factor(Subtype, levels = c("SCC", "AA", "CMSN"))
  ) %>%
  ggplot(aes(x = Subtype, y = ssGSEA_Score, fill = Subtype)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.8) +
  geom_jitter(width = 0.14, size = 0.85, alpha = 0.35) +
  facet_wrap(~Signature, scales = "free_y", ncol = 3) +
  scale_fill_manual(values = subtype_colors) +
  stat_compare_means(method = "kruskal.test", label = "p.format", size = 2.9, label.y.npc = "top") +
  theme_bw(base_size = 10) +
  theme(legend.position = "none", strip.text = element_text(face = "bold", size = 8.5),
        plot.title = element_text(size = 11, face = "bold")) +
  labs(
    title = "Immune & Stromal Microenvironment Compartments (ssGSEA)",
    x     = "Histological Subtype",
    y     = "Normalized ssGSEA Score"
  )

fig4_b <- p_apobec_tmb +
  theme(legend.position = "top", plot.title = element_text(size = 10.5, face = "bold"))

fig4_c <- p_pik3ca_axis +
  theme(plot.title = element_text(size = 10.5, face = "bold"))

figure_04 <- fig4_a / (fig4_b | fig4_c) +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(
    tag_levels = "A",
    title      = "Figure 4. Tumor Microenvironment Deconvolution and Multi-Omic Pathway Convergence",
    theme      = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_pub_figure(figure_04, "Figure_04_TME_MultiOmic_Integration", width = 13.5, height = 10.5)

# ==============================================================================
# FIGURE 05: PROGNOSTIC STRATIFICATION & MULTIVARIABLE COX SURVIVAL MODEL
# ==============================================================================
# Panel 5A: Kaplan-Meier Overall Survival across histological subtypes
surv_subtype_df <- multiomic_master %>%
  filter(!is.na(overall_survival), overall_survival > 0, !is.na(deceased)) %>%
  mutate(Subtype = factor(Subtype, levels = c("SCC", "AA", "CMSN")))

fit_sub <- survfit(Surv(overall_survival, deceased) ~ Subtype, data = surv_subtype_df)
km_sub_obj <- ggsurvplot(
  fit_sub,
  data         = surv_subtype_df,
  palette      = unname(subtype_colors),
  pval         = TRUE,
  risk.table   = FALSE,
  ggtheme      = theme_bw(base_size = 10.5),
  xlab         = "Overall Survival Time (Days)",
  ylab         = "Overall Survival Probability",
  legend.title = "Subtype",
  legend.labs  = c("SCC", "AA", "CMSN"),
  title        = "Overall Survival by Histological Subtype"
)
fig5_a <- km_sub_obj$plot + theme(legend.position = "top", plot.title = element_text(face = "bold", size = 10.5))

# Panel 5B: Kaplan-Meier Overall Survival stratified by Cohort Median TMB
surv_tmb_df <- multiomic_master %>%
  filter(!is.na(overall_survival), overall_survival > 0, !is.na(deceased), !is.na(total_perMB)) %>%
  mutate(TMB_Group = ifelse(total_perMB >= median(total_perMB, na.rm = TRUE), "High TMB", "Low TMB"))

fit_tmb_all <- survfit(Surv(overall_survival, deceased) ~ TMB_Group, data = surv_tmb_df)
km_tmb_obj <- ggsurvplot(
  fit_tmb_all,
  data         = surv_tmb_df,
  palette      = c("#D95F02", "#1B9E77"),
  pval         = TRUE,
  risk.table   = FALSE,
  ggtheme      = theme_bw(base_size = 10.5),
  xlab         = "Overall Survival Time (Days)",
  ylab         = "Overall Survival Probability",
  legend.title = "TMB Strata",
  legend.labs  = c("High TMB", "Low TMB"),
  title        = "Overall Survival by Tumor Mutational Burden"
)
fig5_b <- km_tmb_obj$plot + theme(legend.position = "top", plot.title = element_text(face = "bold", size = 10.5))

# Panel 5C: Clean publication-grade Hazard Ratio Forest Plot from cox_summary
fig5_c <- cox_summary %>%
  mutate(
    Term_Label = recode(
      term,
      "SubtypeAA"         = "Subtype: AA (vs. SCC)",
      "SubtypeCMSN"       = "Subtype: CMSN (vs. SCC)",
      "age_at_index"      = "Age at Diagnosis (per year)",
      "log_TMB"           = "log10(TMB + 1)",
      "Mut_PIK3CAMutated" = "PIK3CA Mutated (vs. WT)"
    ),
    Sig_Label = sprintf("HR = %.2f (%.2f–%.2f), p = %.3f", estimate, conf.low, conf.high, p.value),
    Term_Label = factor(Term_Label, levels = rev(Term_Label))
  ) %>%
  ggplot(aes(x = estimate, y = Term_Label)) +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
  geom_errorbarh(aes(xmin = conf.low, xmax = conf.high), height = 0.22, linewidth = 0.8, color = "#2B5C8F") +
  geom_point(size = 3.2, color = "#DE2D26") +
  geom_text(aes(label = Sig_Label), vjust = -1.0, size = 3.1) +
  scale_x_log10() +
  theme_bw(base_size = 10.5) +
  labs(
    title    = "Multivariable Cox Proportional Hazards Model (Overall Survival)",
    subtitle = sprintf("Total events = %d / N = %d primary tumors", sum(cox_fit$nevent), cox_fit$n),
    x        = "Hazard Ratio (95% Confidence Interval, log10 scale)",
    y        = NULL
  )

figure_05 <- (fig5_a | fig5_b) / fig5_c +
  plot_layout(heights = c(1.15, 1)) +
  plot_annotation(
    tag_levels = "A",
    title      = "Figure 5. Clinical Prognostic Stratification and Multivariable Survival Modeling",
    theme      = theme(plot.title = element_text(face = "bold", size = 13))
  )

save_pub_figure(figure_05, "Figure_05_Survival_Prognostics", width = 12.5, height = 9.5)

cat("\n==============================================================================\n")
cat("ALL SCRIPTS (01–07) COMPLETED! Publication Figures 01–05 exported to:\n")
cat("  -> results/figures/publication/Figure_01_Somatic_Landscape.{pdf,png}\n")
cat("  -> results/figures/publication/Figure_02_CNV_CisDosage.{pdf,png}\n")
cat("  -> results/figures/publication/Figure_03_Transcriptomics_GSEA.{pdf,png}\n")
cat("  -> results/figures/publication/Figure_04_TME_MultiOmic_Integration.{pdf,png}\n")
cat("  -> results/figures/publication/Figure_05_Survival_Prognostics.{pdf,png}\n")
cat("==============================================================================\n")