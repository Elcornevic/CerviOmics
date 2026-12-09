# 📊 CerviOmics: Multi-Omic Bioinformatics Toolkit for HPV16/18-Positive Cervical Cancer

[![R Version](https://img.shields.io/badge/R-4.4.0-276DC3?style=flat&logo=r&logoColor=white)](https://www.r-project.org/)
[![Platform](https://img.shields.io/badge/Platform-x86__64--unknown--linux--gnu-FCC624?style=flat&logo=linux&logoColor=black)](https://ubuntu.com/)
[![Bioconductor](https://img.shields.io/badge/Bioconductor-TCGAbiolinks%20%7C%20maftools%20%7C%20DESeq2-87B13F?style=flat)](https://bioconductor.org/)
[![GISTIC2.0](https://img.shields.io/badge/CNV-GISTIC%20v2.0.23%20%7C%20ASCAT3-B07D2B?style=flat)](https://broadinstitute.github.io/gistic2/)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](https://opensource.org/licenses/MIT)

**CerviOmics** is a reproducible, end-to-end multi-omic bioinformatics framework for dissecting somatic mutational landscapes, focal and gene-level copy-number alterations (CNVs), lineage-specific transcriptomic reprogramming, and tumor immune microenvironment (TIME) heterogeneity across **HPV16/18-positive cervical cancer histological subtypes**.

---

## 🔬 Study Overview & Cohort Architecture

This repository accompanies the manuscript:
> **Cornejo-Villanueva, V. G.** *et al.* (2026). *Multi-omics of HPV16/18-positive cervical cancer reveals subtype-specific 3q26 amplifications and KRAS mutations divergently drive metabolic reprogramming and immune evasion.* Submitted to **International Journal of Cancer (IJC)**.

### Analyzed Cohorts
- **Discovery Cohort (`TCGA-CESC`, $N = 222$ primary treatment-naive HPV16/18+ tumors):**
  - **Squamous Cell Carcinoma (`SCC`):** $n = 182$ (WES/RNA-seq), $n = 173$ (GISTIC2.0 SEG)
  - **Adenomas and Adenocarcinomas (`AA`):** $n = 23$
  - **Cystic, Mucinous, and Serous Neoplasms (`CMSN`):** $n = 17$
- **External Validation Cohort (`MSK-IMPACT`, $N = 177$ cervical tumors):**
  - Retrieved via cBioPortal (`cervix_msk_2023`) to validate subtype-associated driver mutation frequencies (*PIK3CA*, *KMT2D*, *KMT2C*, *KRAS*, *ERBB2*, and *TP53*).

---

## 🧬 Multi-Omic Analytical Workflow

```mermaid
flowchart TD
    %% Styling
    classDef download fill:#EBF2F7,stroke:#4A607A,stroke-width:1.5px,color:#111;
    classDef preproc fill:#F9EBF2,stroke:#9E4770,stroke-width:1.5px,color:#111;
    classDef subtype fill:#F1F7ED,stroke:#5E8C61,stroke-width:1.5px,color:#111;
    classDef pillar fill:#FFF8E7,stroke:#B07D2B,stroke-width:1.5px,color:#111;

    subgraph S1 ["1. Data Acquisition"]
        GDC["GDC Data Portal<br/>(TCGA-CESC, n = 307)"]:::download
        CBIO["cBioPortal<br/>(PanCancer n = 297 | MSK n = 177)"]:::download
    end

    subgraph S2 ["2. Tri-Omic Cohort Filtering & Preprocessing"]
        FILT["Primary Treatment-Naive HPV16/18+ Tumors (n = 222)<br/>WES (MAF) • ASCAT3 Gene CNV • STAR RNA-Seq"]:::preproc
        SEG["PanCancer Atlas SEG Files<br/>(n = 213 | hg19)"]:::preproc
        SCC["SCC<br/>(n = 182)"]:::subtype
        AA["AA<br/>(n = 23)"]:::subtype
        CMSN["CMSN<br/>(n = 17)"]:::subtype
        GISTIC["GISTIC v2.0.23<br/>Focal CNV Peaks"]:::download

        GDC --> FILT
        FILT --> SCC & AA & CMSN
        FILT -. "same criteria" .-> CBIO
        CBIO --> SEG --> GISTIC
    end

    subgraph S3 ["3. Integrative Statistical & Multi-Omic Modules"]
        P1["<b>Module 1: Somatic & TMB</b><br/>maftools, Oncoplots, Lollipops,<br/>Co-occurrence & KM Survival"]:::pillar
        P2["<b>Module 2: CNV & Cis-Dosage</b><br/>GISTIC2.0 ChromPlots & ASCAT3<br/>3q26 (PIK3CA) / 17q12 (ERBB2)"]:::pillar
        P3["<b>Module 3: Transcriptomics</b><br/>DESeq2 VST Clustering, MSigDB<br/>Hallmark GSEA & KRAS–LDHA"]:::pillar
        P4["<b>Module 4: TIME Deconvolution</b><br/>GSVA (ssGSEA) CD8+ T, Tregs,<br/>M1/M2 & TMB–CD8 Uncoupling"]:::pillar

        SCC & AA & CMSN --> P1 & P3 & P4
        GISTIC --> P2
        FILT --> P2
    end
```

---

## 📂 Repository Structure

```text
CerviOmics/
├── CerviOmics_Master_Pipeline.Rmd                # One-click master R Markdown orchestrating Scripts 01–08
├── scripts/
│   ├── 01_cohort_curation_and_clinical_table.R   # GDC queries & HPV16/18+ clinical curation (n = 222)
│   ├── 02_somatic_mutation_profiling.R           # maftools dashboards, oncoplots, lollipops & MSK comparison
│   ├── 03_survival_and_rnaseq_download.R         # Kaplan-Meier OS & STAR-Counts RNA-seq retrieval
│   ├── 04_cnv_gistic2_and_ascat3_integration.R   # GISTIC2.0 focal peaks & ASCAT3 cis-dosage expression
│   ├── 05_transcriptomics_deseq2_and_gsea.R      # DESeq2 lineage DEGs & MSigDB Hallmark GSEA
│   ├── 06_multiomic_integration_and_tme.R        # GSVA ssGSEA TIME profiling & multi-omic integration
│   ├── 07_publication_figures_assembly.R         # Exploratory multi-panel summary figures
│   └── 08_final_IJC_publication_figures.R        # Final 600-DPI IJC manuscript figures (Figures 1–5)
├── data/
│   └── Table_S2_Validation_set.xlsx              # MSK-IMPACT validation summary tables (cBioPortal)
├── results/
│   ├── figures/final_IJC/                        # High-resolution vector/raster figures (600 DPI)
│   └── tables/                                   # Formatted supplementary tables (Tables S1–S8)
├── LICENSE
└── README.md
```

---

## 💻 Computational Environment & Dependencies

All analyses were executed on **`x86_64-unknown-linux-gnu`** (Ubuntu Linux) using **`R version 4.4.0`**.

### Core R / Bioconductor Packages
| Analytical Domain | Packages |
| :--- | :--- |
| **Data Retrieval & Wrangling** | `TCGAbiolinks`, `SummarizedExperiment`, `tidyverse`, `readxl`, `openxlsx`, `writexl` |
| **Somatic Genomics & CNV** | `maftools`, `RColorBrewer` |
| **Transcriptomics & Enrichment** | `DESeq2`, `clusterProfiler`, `msigdbr`, `org.Hs.eg.db`, `enrichplot` |
| **Immunogenomics (TIME)** | `GSVA` (`ssGSEA` method) |
| **Survival & Statistics** | `survival`, `survminer`, `rstatix`, `ggpubr`, `broom` |
| **Multi-Panel Visualization & Reporting** | `ggplot2`, `pheatmap`, `ComplexHeatmap`, `patchwork`, `ggplotify`, `cowplot`, `rmarkdown`, `knitr` |

### Quick Installation
```r
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(c(
  "TCGAbiolinks", "maftools", "DESeq2", "clusterProfiler",
  "org.Hs.eg.db", "enrichplot", "GSVA", "ComplexHeatmap", "SummarizedExperiment"
), update = FALSE, ask = FALSE)

install.packages(c(
  "tidyverse", "msigdbr", "survival", "survminer", "rstatix", "broom",
  "ggpubr", "pheatmap", "patchwork", "ggplotify", "cowplot",
  "openxlsx", "writexl", "readxl", "rmarkdown", "knitr"
))
```

---

## 🚀 Usage

1. **Clone the repository:**
   ```bash
   git clone [https://github.com/Elcornevic/CerviOmics.git](https://github.com/Elcornevic/CerviOmics.git)
   cd CerviOmics
   ```

2. **Automated End-to-End Execution via Master R Markdown (`CerviOmics_Master_Pipeline.Rmd`):**
   * **In RStudio:** Open `CerviOmics_Master_Pipeline.Rmd` and click **Knit** (or **Knit with Parameters** to toggle `force_rerun: true` for a full rebuild from raw GDC data).
   * **From the R console or terminal:**
     ```bash
     # Standard execution (reuses cached .RData checkpoints if present, otherwise runs all steps)
     Rscript -e 'rmarkdown::render("CerviOmics_Master_Pipeline.Rmd")'

     # Force a complete clean rebuild from scratch across all 8 modules
     Rscript -e 'rmarkdown::render("CerviOmics_Master_Pipeline.Rmd", params = list(force_rerun = TRUE, skip_script_07 = FALSE))'
     ```
   * Knitting `CerviOmics_Master_Pipeline.Rmd` automatically runs `scripts/01` through `scripts/08` inside isolated child environments, exports all supplementary tables and 600-DPI figures (`results/figures/final_IJC/`), and compiles a self-contained HTML execution and visual audit report (`CerviOmics_Master_Pipeline.html`).

3. **Modular Execution (Optional):**
   Individual modules in `scripts/01` through `scripts/08` can also be sourced sequentially in R (`>= 4.4.0`). Raw GDC/TCGA datasets are queried and cached automatically via `TCGAbiolinks`.

---

## 📬 Contact & Citation

**Victor Guillermo Cornejo Villanueva**  
*MSc(c) in Bioinformatics — Uppsala University / Helmholtz Centre for Infection Research (HZI)*  
*Bioinformatics Area Lead — Laboratorio de Fisiología Molecular (UNTRM)*  

If you use these scripts or workflows in your research, please cite this repository and the associated manuscript.
