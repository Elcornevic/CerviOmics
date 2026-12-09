
# ==============================================================================
# SCRIPT 01: GDC DATA DOWNLOAD & HPV16/18+ COHORT FILTERING (TCGA-CESC, N = 222)
# Author: Victor Guillermo Cornejo Villanueva
# Platform: x86_64-unknown-linux-gnu | R version 4.4.0
# Repository: https://github.com/Elcornevic/CerviOmics
# ==============================================================================

options(timeout = max(1000000, getOption("timeout")))
options(max.print = 999999)

# 1. Load required libraries
library(TCGAbiolinks)
library(tidyverse)
library(SummarizedExperiment)
library(writexl)

# Create repository output directories
dir.create("results/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("data/processed", recursive = TRUE, showWarnings = FALSE)

# Remove any partial .tar.gz archives from previous interrupted downloads
unlink(list.files(pattern = "\\.tar\\.gz$"))

# Helper to flatten nested list columns prior to write_xlsx()
flatten_for_excel <- function(df) {
  df %>%
    mutate(across(where(is.list), ~ sapply(., function(x) paste(unlist(x), collapse = "; "))))
}

# ==============================================================================
# 2. CURATED HPV16/18-POSITIVE PRIMARY TUMOR BARCODES (N = 222)
# ==============================================================================

# 2.1 Squamous Cell Carcinomas (SCC, n = 182 matched tumor/normal WES pairs)
barcodes_squamous <- c(
  'TCGA-VS-A94Y-01A-11D-A387-09,TCGA-VS-A94Y-10A-01D-A38A-09', 'TCGA-VS-A9V3-01A-11D-A42O-09,TCGA-VS-A9V3-10A-01D-A42R-09',
  'TCGA-UC-A7PD-01A-11D-A351-09,TCGA-UC-A7PD-11A-12D-A351-09', 'TCGA-MU-A8JM-01A-11D-A36J-09,TCGA-MU-A8JM-10A-01D-A36M-09',
  'TCGA-EA-A5O9-01A-11D-A28B-09,TCGA-EA-A5O9-10A-01D-A28E-09', 'TCGA-VS-A8QF-01A-21D-A37N-09,TCGA-VS-A8QF-10A-01D-A37N-09',
  'TCGA-C5-A1M8-01A-21D-A13W-08,TCGA-C5-A1M8-10A-01D-A13W-08', 'TCGA-VS-AA62-01A-11D-A42O-09,TCGA-VS-AA62-10A-01D-A42R-09',
  'TCGA-C5-A1BF-01B-11D-A13W-08,TCGA-C5-A1BF-10A-01D-A13W-08', 'TCGA-ZJ-AAX4-01A-11D-A42O-09,TCGA-ZJ-AAX4-10B-01D-A42R-09',
  'TCGA-UC-A7PF-01A-11D-A351-09,TCGA-UC-A7PF-11A-31D-A351-09', 'TCGA-C5-A0TN-01A-21D-A14W-08,TCGA-C5-A0TN-10B-01D-A14W-08',
  'TCGA-DG-A2KL-01A-11D-A17W-09,TCGA-DG-A2KL-10A-01D-A17W-09', 'TCGA-DS-A1OB-01A-11D-A16Y-08,TCGA-DS-A1OB-10A-01D-A14W-08',
  'TCGA-C5-A1BE-01B-11D-A13W-08,TCGA-C5-A1BE-10A-01D-A13W-08', 'TCGA-C5-A7CK-01A-11D-A32I-09,TCGA-C5-A7CK-10A-01D-A32I-09',
  'TCGA-DS-A7WI-01A-12D-A351-09,TCGA-DS-A7WI-10A-01D-A351-09', 'TCGA-VS-A94X-01A-11D-A387-09,TCGA-VS-A94X-10A-01D-A38A-09',
  'TCGA-C5-A8XH-01A-11D-A37N-09,TCGA-C5-A8XH-10A-01D-A37N-09', 'TCGA-VS-A8QM-01A-11D-A37N-09,TCGA-VS-A8QM-10A-01D-A37N-09',
  'TCGA-VS-A8EJ-01A-11D-A37N-09,TCGA-VS-A8EJ-10A-01D-A37N-09', 'TCGA-VS-A8QA-01A-11D-A37N-09,TCGA-VS-A8QA-10A-01D-A37N-09',
  'TCGA-C5-A1MN-01A-11D-A14W-08,TCGA-C5-A1MN-10A-01D-A14W-08', 'TCGA-MA-AA3Y-01A-11D-A387-09,TCGA-MA-AA3Y-10A-01D-A38A-09',
  'TCGA-C5-A1ML-01A-11D-A14W-08,TCGA-C5-A1ML-10A-01D-A14W-08', 'TCGA-C5-A1MP-01A-11D-A14W-08,TCGA-C5-A1MP-10A-01D-A14W-08',
  'TCGA-EA-A5ZF-01A-11D-A28B-09,TCGA-EA-A5ZF-10A-01D-A28E-09', 'TCGA-C5-A7X3-01A-11D-A351-09,TCGA-C5-A7X3-10A-01D-A351-09',
  'TCGA-EA-A439-01A-11D-A243-09,TCGA-EA-A439-10A-01D-A243-09', 'TCGA-MU-A5YI-01A-11D-A32I-09,TCGA-MU-A5YI-10A-01D-A32I-09',
  'TCGA-VS-A9UD-01A-11D-A42O-09,TCGA-VS-A9UD-10A-01D-A42R-09', 'TCGA-GH-A9DA-01A-21D-A37N-09,TCGA-GH-A9DA-10A-01D-A37N-09',
  'TCGA-EX-A1H5-01A-31D-A13W-08,TCGA-EX-A1H5-10A-01D-A13W-08', 'TCGA-EK-A2RC-01A-11D-A18J-09,TCGA-EK-A2RC-10A-01D-A18J-09',
  'TCGA-EK-A2RK-01A-11D-A18J-09,TCGA-EK-A2RK-10A-01D-A18J-09', 'TCGA-JX-A5QV-01A-22D-A28B-09,TCGA-JX-A5QV-10A-01D-A28E-09',
  'TCGA-C5-A907-01A-11D-A37N-09,TCGA-C5-A907-10A-01D-A37N-09', 'TCGA-EK-A2RO-01A-11D-A18J-09,TCGA-EK-A2RO-10A-01D-A18J-09',
  'TCGA-VS-A8EG-01A-11D-A36J-09,TCGA-VS-A8EG-10A-01D-A36M-09', 'TCGA-VS-A9UV-01A-11D-A42O-09,TCGA-VS-A9UV-10A-01D-A42R-09',
  'TCGA-DS-A5RQ-01A-11D-A28B-09,TCGA-DS-A5RQ-10A-01D-A28E-09', 'TCGA-VS-A9UY-01A-11D-A42O-09,TCGA-VS-A9UY-10A-01D-A42R-09',
  'TCGA-FU-A2QG-01A-11D-A18J-09,TCGA-FU-A2QG-10A-01D-A18J-09', 'TCGA-ZJ-A8QR-01A-11D-A37N-09,TCGA-ZJ-A8QR-10A-01D-A37N-09',
  'TCGA-VS-A8EK-01A-12D-A37N-09,TCGA-VS-A8EK-10A-01D-A37N-09', 'TCGA-C5-A8YQ-01A-11D-A37N-09,TCGA-C5-A8YQ-10A-01D-A37N-09',
  'TCGA-DS-A0VM-01A-11D-A10S-08,TCGA-DS-A0VM-10A-01D-A10S-08', 'TCGA-C5-A2LX-01A-11D-A18J-09,TCGA-C5-A2LX-10A-01D-A18J-09',
  'TCGA-EK-A3GN-01A-11D-A20U-09,TCGA-EK-A3GN-10A-01D-A20U-09', 'TCGA-JW-A5VK-01A-11D-A28B-09,TCGA-JW-A5VK-10A-01D-A28E-09',
  'TCGA-MA-AA3Z-01A-11D-A387-09,TCGA-MA-AA3Z-10A-01D-A38A-09', 'TCGA-C5-A7CO-01A-11D-A351-09,TCGA-C5-A7CO-10A-01D-A351-09',
  'TCGA-XS-A8TJ-01A-11D-A36J-09,TCGA-XS-A8TJ-10A-01D-A36M-09', 'TCGA-IR-A3LL-01A-11D-A20U-09,TCGA-IR-A3LL-10A-01D-A20U-09',
  'TCGA-DG-A2KJ-01A-11D-A18J-09,TCGA-DG-A2KJ-10A-01D-A18J-09', 'TCGA-JW-A852-01A-11D-A351-09,TCGA-JW-A852-10A-01D-A351-09',
  'TCGA-C5-A1BK-01B-11D-A13W-08,TCGA-C5-A1BK-10A-01D-A13W-08', 'TCGA-C5-A1BM-01A-11D-A13W-08,TCGA-C5-A1BM-10A-01D-A13W-08',
  'TCGA-MA-AA41-01A-11D-A387-09,TCGA-MA-AA41-10A-01D-A38A-09', 'TCGA-C5-A1M6-01A-11D-A13W-08,TCGA-C5-A1M6-10A-01D-A13W-08',
  'TCGA-C5-A7UH-01A-11D-A351-09,TCGA-C5-A7UH-10A-01D-A351-09', 'TCGA-EA-A411-01A-11D-A243-09,TCGA-EA-A411-10A-01D-A243-09',
  'TCGA-C5-A1BL-01A-11D-A13W-08,TCGA-C5-A1BL-10A-01D-A13W-08', 'TCGA-EK-A2PK-01A-11D-A18J-09,TCGA-EK-A2PK-10A-01D-A18J-09',
  'TCGA-VS-A9U5-01A-11D-A42O-09,TCGA-VS-A9U5-10A-01D-A42R-09', 'TCGA-VS-A954-01A-11D-A387-09,TCGA-VS-A954-10A-01D-A38A-09',
  'TCGA-C5-A8XI-01A-11D-A37N-09,TCGA-C5-A8XI-10A-01D-A37N-09', 'TCGA-FU-A5XV-01A-11D-A28B-09,TCGA-FU-A5XV-10A-01D-A28E-09',
  'TCGA-C5-A7X5-01A-11D-A36J-09,TCGA-C5-A7X5-10A-01D-A36M-09', 'TCGA-EA-A1QT-01A-11D-A14W-08,TCGA-EA-A1QT-10A-01D-A14W-08',
  'TCGA-VS-A958-01A-11D-A42O-09,TCGA-VS-A958-10A-01D-A42R-09', 'TCGA-C5-A905-01A-11D-A37N-09,TCGA-C5-A905-10A-01D-A37N-09',
  'TCGA-ZJ-A8QQ-01A-11D-A37N-09,TCGA-ZJ-A8QQ-10A-01D-A37N-09', 'TCGA-VS-A9UB-01A-22D-A42O-09,TCGA-VS-A9UB-10A-01D-A42R-09',
  'TCGA-VS-A953-01A-11D-A387-09,TCGA-VS-A953-10A-01D-A38A-09', 'TCGA-EA-A5FO-01A-21D-A28B-09,TCGA-EA-A5FO-10A-01D-A28E-09',
  'TCGA-ZJ-AAXA-01A-11D-A42O-09,TCGA-ZJ-AAXA-10A-01D-A42R-09', 'TCGA-C5-A7XC-01A-11D-A387-09,TCGA-C5-A7XC-10A-01D-A38A-09',
  'TCGA-DS-A0VN-01A-21D-A10S-08,TCGA-DS-A0VN-10A-01D-A10S-08', 'TCGA-C5-A901-01A-11D-A37N-09,TCGA-C5-A901-10A-01D-A37N-09',
  'TCGA-VS-A8EL-01A-11D-A37N-09,TCGA-VS-A8EL-10A-01D-A37N-09', 'TCGA-LP-A4AU-01A-32D-A243-09,TCGA-LP-A4AU-10A-01D-A243-09',
  'TCGA-EK-A2RB-01A-11D-A18J-09,TCGA-EK-A2RB-10A-01D-A18J-09', 'TCGA-MA-AA3W-01A-11D-A387-09,TCGA-MA-AA3W-10A-01D-A38A-09',
  'TCGA-VS-A8QC-01A-11D-A37N-09,TCGA-VS-A8QC-10A-01D-A37N-09', 'TCGA-VS-A9UC-01A-11D-A42O-09,TCGA-VS-A9UC-10A-01D-A42R-09',
  'TCGA-C5-A7CH-01A-11D-A33O-09,TCGA-C5-A7CH-10A-01D-A33O-09', 'TCGA-C5-A8XJ-01A-11D-A37N-09,TCGA-C5-A8XJ-10A-01D-A37N-09',
  'TCGA-MA-AA43-01A-11D-A42O-09,TCGA-MA-AA43-10A-01D-A45U-09', 'TCGA-JW-A5VJ-01A-11D-A28B-09,TCGA-JW-A5VJ-10A-01D-A28E-09',
  'TCGA-VS-A959-01A-11D-A42O-09,TCGA-VS-A959-10A-01D-A42R-09', 'TCGA-Q1-A5R2-01A-11D-A28B-09,TCGA-Q1-A5R2-10A-01D-A28E-09',
  'TCGA-BI-A20A-01A-11D-A14W-08,TCGA-BI-A20A-10A-01D-A14W-08', 'TCGA-C5-A7CL-01A-11D-A32I-09,TCGA-C5-A7CL-10A-01D-A32I-09',
  'TCGA-MY-A913-01A-11D-A37N-09,TCGA-MY-A913-10A-01D-A37N-09', 'TCGA-EK-A2RM-01A-21D-A18J-09,TCGA-EK-A2RM-10A-01D-A18J-09',
  'TCGA-VS-A957-01A-11D-A42O-09,TCGA-VS-A957-10A-01D-A42R-09', 'TCGA-C5-A7UI-01A-11D-A36J-09,TCGA-C5-A7UI-10B-01D-A36M-09',
  'TCGA-C5-A8YT-01A-11D-A37N-09,TCGA-C5-A8YT-10A-01D-A37N-09', 'TCGA-FU-A3NI-01A-11D-A21Q-09,TCGA-FU-A3NI-10A-01D-A21Q-09',
  'TCGA-EK-A2R7-01A-11D-A18J-09,TCGA-EK-A2R7-10A-01D-A18J-09', 'TCGA-Q1-A73O-01A-11D-A32I-09,TCGA-Q1-A73O-10B-01D-A32I-09',
  'TCGA-JW-A5VL-01A-11D-A28B-09,TCGA-JW-A5VL-10A-01D-A28E-09', 'TCGA-DS-A1OD-01A-11D-A14W-08,TCGA-DS-A1OD-10A-01D-A14W-08',
  'TCGA-ZJ-AAXU-01A-11D-A42O-09,TCGA-ZJ-AAXU-10A-01D-A42R-09', 'TCGA-C5-A7UE-01A-11D-A33O-09,TCGA-C5-A7UE-10A-01D-A33O-09',
  'TCGA-DG-A2KM-01A-11D-A17W-09,TCGA-DG-A2KM-10A-01D-A17W-09', 'TCGA-VS-A9UM-01A-11D-A42O-09,TCGA-VS-A9UM-10A-01D-A42R-09',
  'TCGA-C5-A1M7-01A-11D-A13W-08,TCGA-C5-A1M7-10A-01D-A13W-08', 'TCGA-C5-A7CJ-01A-11D-A32I-09,TCGA-C5-A7CJ-10A-01D-A32I-09',
  'TCGA-UC-A7PG-01A-11D-A42O-09,TCGA-UC-A7PG-11C-11D-A42R-09', 'TCGA-EA-A3HT-01A-61D-A21Q-09,TCGA-EA-A3HT-10A-01D-A21Q-09',
  'TCGA-C5-A7UC-01A-11D-A351-09,TCGA-C5-A7UC-10A-01D-A351-09', 'TCGA-VS-A8Q9-01A-12D-A37N-09,TCGA-VS-A8Q9-10A-01D-A37N-09',
  'TCGA-DS-A0VK-01A-21D-A10S-08,TCGA-DS-A0VK-10A-01D-A10S-08', 'TCGA-VS-A94Z-01A-11D-A387-09,TCGA-VS-A94Z-10A-01D-A38A-09',
  'TCGA-FU-A3HZ-01A-11D-A20U-09,TCGA-FU-A3HZ-10A-01D-A20U-09', 'TCGA-C5-A902-01A-11D-A37N-09,TCGA-C5-A902-10A-01D-A37N-09',
  'TCGA-EK-A2PI-01A-11D-A18J-09,TCGA-EK-A2PI-10A-01D-A18J-09', 'TCGA-HG-A2PA-01A-11D-A20U-09,TCGA-HG-A2PA-10B-01D-A20U-09',
  'TCGA-C5-A1MQ-01A-11D-A14W-08,TCGA-C5-A1MQ-10A-01D-A14W-08', 'TCGA-C5-A2LY-01A-31D-A18J-09,TCGA-C5-A2LY-10A-01D-A18J-09',
  'TCGA-HM-A3JJ-01A-21D-A21Q-09,TCGA-HM-A3JJ-10A-01D-A21Q-09', 'TCGA-MA-AA42-01A-12D-A387-09,TCGA-MA-AA42-10A-01D-A38A-09',
  'TCGA-DS-A0VL-01A-21D-A10S-08,TCGA-DS-A0VL-10A-01D-A10S-08', 'TCGA-VS-A9UU-01A-11D-A42O-09,TCGA-VS-A9UU-10B-01D-A42R-09',
  'TCGA-DR-A0ZL-01A-11D-A10S-08,TCGA-DR-A0ZL-10A-01D-A10S-08', 'TCGA-C5-A2LV-01A-11D-A18J-09,TCGA-C5-A2LV-10A-01D-A18J-09',
  'TCGA-VS-A9V2-01A-11D-A42O-09,TCGA-VS-A9V2-10A-01D-A42R-09', 'TCGA-BI-A0VS-01A-11D-A10S-08,TCGA-BI-A0VS-10A-01D-A10S-08',
  'TCGA-Q1-A6DT-01A-11D-A32I-09,TCGA-Q1-A6DT-10A-01D-A32I-09', 'TCGA-DS-A1OA-01A-11D-A16Y-08,TCGA-DS-A1OA-10A-01D-A16Y-08',
  'TCGA-LP-A4AX-01A-12D-A243-09,TCGA-LP-A4AX-10A-01D-A243-09', 'TCGA-EA-A43B-01A-81D-A243-09,TCGA-EA-A43B-10A-01D-A243-09',
  'TCGA-EK-A2IP-01A-11D-A17W-09,TCGA-EK-A2IP-10A-01D-A17W-09', 'TCGA-IR-A3L7-01A-21D-A20U-09,TCGA-IR-A3L7-10A-01D-A20U-09',
  'TCGA-FU-A3HY-01A-11D-A21Q-09,TCGA-FU-A3HY-10A-01D-A21Q-09', 'TCGA-BI-A0VR-01A-11D-A10S-08,TCGA-BI-A0VR-10A-01D-A10S-08',
  'TCGA-ZX-AA5X-01A-11D-A42O-09,TCGA-ZX-AA5X-10A-01D-A42R-09', 'TCGA-EK-A2H1-01A-11D-A17W-09,TCGA-EK-A2H1-10A-01D-A17W-09',
  'TCGA-FU-A23K-01A-11D-A16O-08,TCGA-FU-A23K-10A-01D-A16O-08', 'TCGA-VS-A9UJ-01A-11D-A42O-09,TCGA-VS-A9UJ-10A-01D-A42R-09',
  'TCGA-C5-A1BI-01B-11D-A13W-08,TCGA-C5-A1BI-10A-01D-A13W-08', 'TCGA-VS-A8EC-01A-11D-A36J-09,TCGA-VS-A8EC-10A-01D-A36M-09',
  'TCGA-VS-A8EI-01A-11D-A37N-09,TCGA-VS-A8EI-10A-01D-A37N-09', 'TCGA-EA-A3HU-01A-11D-A20U-09,TCGA-EA-A3HU-10B-01D-A20U-09',
  'TCGA-C5-A1MI-01A-11D-A14W-08,TCGA-C5-A1MI-10A-01D-A14W-08', 'TCGA-EK-A2RN-01A-12D-A20U-09,TCGA-EK-A2RN-10A-01D-A20U-09',
  'TCGA-RA-A741-01A-11D-A33O-09,TCGA-RA-A741-10B-01D-A33O-09', 'TCGA-LP-A5U3-01A-11D-A28B-09,TCGA-LP-A5U3-10A-01D-A28E-09',
  'TCGA-JW-AAVH-01A-11D-A387-09,TCGA-JW-AAVH-10A-01D-A38A-09', 'TCGA-VS-A94W-01A-12D-A37N-09,TCGA-VS-A94W-10A-01D-A37N-09',
  'TCGA-C5-A1MH-01A-11D-A14W-08,TCGA-C5-A1MH-10A-01D-A14W-08', 'TCGA-VS-A8EB-01A-11D-A36J-09,TCGA-VS-A8EB-10A-01D-A36M-09',
  'TCGA-C5-A8ZZ-01A-11D-A37N-09,TCGA-C5-A8ZZ-10A-01D-A37N-09', 'TCGA-WL-A834-01A-11D-A351-09,TCGA-WL-A834-10A-01D-A351-09',
  'TCGA-PN-A8MA-01A-11D-A36J-09,TCGA-PN-A8MA-10A-01D-A36M-09', 'TCGA-VS-A950-01A-11D-A42O-09,TCGA-VS-A950-10B-01D-A42R-09',
  'TCGA-Q1-A6DW-01A-11D-A32I-09,TCGA-Q1-A6DW-10B-01D-A32I-09', 'TCGA-VS-A9UH-01A-11D-A42O-09,TCGA-VS-A9UH-10A-01D-A42R-09',
  'TCGA-FU-A3YQ-01A-11D-A22X-09,TCGA-FU-A3YQ-10A-01D-A22X-09', 'TCGA-VS-A8EH-01A-11D-A36J-09,TCGA-VS-A8EH-10A-01D-A36M-09',
  'TCGA-FU-A3WB-01A-11D-A22X-09,TCGA-FU-A3WB-10A-01D-A22X-09', 'TCGA-VS-A9UL-01A-11D-A42O-09,TCGA-VS-A9UL-10A-01D-A42R-09',
  'TCGA-EA-A3HQ-01A-11D-A20U-09,TCGA-EA-A3HQ-10A-01D-A20U-09', 'TCGA-VS-A8Q8-01A-11D-A37N-09,TCGA-VS-A8Q8-10A-01D-A37N-09',
  'TCGA-EA-A3QE-01A-21D-A21Q-09,TCGA-EA-A3QE-10A-01D-A21Q-09', 'TCGA-EA-A3QD-01A-32D-A22X-09,TCGA-EA-A3QD-10A-01D-A22X-09',
  'TCGA-C5-A8YR-01A-12D-A37N-09,TCGA-C5-A8YR-10A-01D-A37N-09', 'TCGA-FU-A3TQ-01A-11D-A22X-09,TCGA-FU-A3TQ-10A-01D-A22X-09',
  'TCGA-Q1-A5R3-01A-11D-A28B-09,TCGA-Q1-A5R3-10B-01D-A28E-09', 'TCGA-C5-A1BJ-01A-11D-A13W-08,TCGA-C5-A1BJ-10A-01D-A13W-08',
  'TCGA-LP-A4AW-01A-11D-A243-09,TCGA-LP-A4AW-10A-01D-A243-09', 'TCGA-C5-A8XK-01A-11D-A37N-09,TCGA-C5-A8XK-10A-01D-A37N-09',
  'TCGA-DG-A2KK-01A-11D-A17W-09,TCGA-DG-A2KK-10A-01D-A17W-09', 'TCGA-VS-A9UI-01A-11D-A42O-09,TCGA-VS-A9UI-10A-01D-A42R-09',
  'TCGA-EX-A69L-01A-11D-A32I-09,TCGA-EX-A69L-10A-01D-A32I-09', 'TCGA-VS-A9U6-01A-11D-A42O-09,TCGA-VS-A9U6-10A-01D-A42R-09',
  'TCGA-EK-A2RE-01A-11D-A18J-09,TCGA-EK-A2RE-10A-01D-A18J-09', 'TCGA-MA-AA3X-01A-22D-A42O-09,TCGA-MA-AA3X-10A-01D-A42R-09',
  'TCGA-VS-A9U7-01A-11D-A42O-09,TCGA-VS-A9U7-10A-01D-A42R-09', 'TCGA-FU-A3TX-01A-11D-A22X-09,TCGA-FU-A3TX-10A-01D-A22X-09'
)

# 2.2 Adenomas and Adenocarcinomas (AA, n = 23 matched tumor/normal WES pairs)
barcodes_adenomas <- c(
  'TCGA-C5-A1MJ-01A-11D-A14W-08,TCGA-C5-A1MJ-10A-01D-A14W-08', 'TCGA-LP-A5U2-01A-11D-A28B-09,TCGA-LP-A5U2-10A-01D-A28E-09',
  'TCGA-EX-A1H6-01B-11D-A22X-09,TCGA-EX-A1H6-10A-01D-A22X-09', 'TCGA-C5-A2LS-01A-22D-A22X-09,TCGA-C5-A2LS-10A-01D-A22X-09',
  'TCGA-FU-A770-01A-11D-A33O-09,TCGA-FU-A770-10A-01D-A33O-09', 'TCGA-FU-A40J-01A-11D-A243-09,TCGA-FU-A40J-10A-01D-A243-09',
  'TCGA-C5-A1ME-01A-11D-A13W-08,TCGA-C5-A1ME-10A-01D-A13W-08', 'TCGA-C5-A1M9-01A-11D-A13W-08,TCGA-C5-A1M9-10A-01D-A13W-08',
  'TCGA-FU-A3EO-01A-11D-A20U-09,TCGA-FU-A3EO-11A-13D-A20U-09', 'TCGA-C5-A7CM-01A-11D-A33O-09,TCGA-C5-A7CM-10A-01D-A33O-09',
  'TCGA-JW-A69B-01A-11D-A32I-09,TCGA-JW-A69B-10A-01D-A32I-09', 'TCGA-EK-A3GK-01A-11D-A20U-09,TCGA-EK-A3GK-10A-01D-A20U-09',
  'TCGA-Q1-A73R-01A-11D-A33O-09,TCGA-Q1-A73R-10B-01D-A33O-09', 'TCGA-EK-A2RL-01A-11D-A18J-09,TCGA-EK-A2RL-10A-01D-A18J-09',
  'TCGA-UC-A7PI-01A-11D-A42O-09,TCGA-UC-A7PI-10A-01D-A42R-09', 'TCGA-DG-A2KH-01A-21D-A22X-09,TCGA-DG-A2KH-10A-01D-A22X-09',
  'TCGA-C5-A2M2-01A-21D-A18J-09,TCGA-C5-A2M2-10A-01D-A18J-09', 'TCGA-Q1-A73P-01A-11D-A32I-09,TCGA-Q1-A73P-10B-01D-A32I-09',
  'TCGA-JX-A3Q8-01A-11D-A21Q-09,TCGA-JX-A3Q8-10A-01D-A21Q-09', 'TCGA-IR-A3LF-01A-21D-A22X-09,TCGA-IR-A3LF-10A-01D-A22X-09',
  'TCGA-IR-A3LI-01A-11D-A20U-09,TCGA-IR-A3LI-10A-01D-A20U-09', 'TCGA-LP-A7HU-01A-11D-A33O-09,TCGA-LP-A7HU-10A-01D-A33O-09',
  'TCGA-C5-A2M1-01A-11D-A18J-09,TCGA-C5-A2M1-10A-01D-A18J-09'
)

# 2.3 Cystic, Mucinous, and Serous Neoplasms (CMSN, n = 17 matched tumor/normal WES pairs)
barcodes_cystic <- c(
  'TCGA-VS-A9UQ-01A-21D-A42O-09,TCGA-VS-A9UQ-10A-01D-A42R-09', 'TCGA-VS-A9V4-01A-12D-A42O-09,TCGA-VS-A9V4-10A-01D-A42R-09',
  'TCGA-VS-A9V5-01A-11D-A42O-09,TCGA-VS-A9V5-10A-01D-A42R-09', 'TCGA-Q1-A5R1-01A-11D-A28B-09,TCGA-Q1-A5R1-10A-01D-A28E-09',
  'TCGA-VS-A9V1-01A-11D-A42O-09,TCGA-VS-A9V1-10A-01D-A42R-09', 'TCGA-VS-A8QH-01A-11D-A37N-09,TCGA-VS-A8QH-10A-01D-A37N-09',
  'TCGA-Q1-A6DV-01A-11D-A32I-09,TCGA-Q1-A6DV-10A-01D-A32I-09', 'TCGA-DS-A7WH-01A-22D-A351-09,TCGA-DS-A7WH-10A-01D-A351-09',
  'TCGA-VS-A9UP-01A-11D-A42O-09,TCGA-VS-A9UP-10A-01D-A42R-09', 'TCGA-VS-A9UO-01A-11D-A42O-09,TCGA-VS-A9UO-10A-01D-A42R-09',
  'TCGA-C5-A7X8-01A-11D-A36J-09,TCGA-C5-A7X8-10A-01D-A36M-09', 'TCGA-VS-A952-01A-11D-A387-09,TCGA-VS-A952-10A-01D-A38A-09',
  'TCGA-VS-A9UT-01A-11D-A42O-09,TCGA-VS-A9UT-10A-01D-A42R-09', 'TCGA-VS-A9UZ-01A-11D-A42O-09,TCGA-VS-A9UZ-10A-01D-A42R-09',
  'TCGA-VS-A9UR-01A-11D-A42O-09,TCGA-VS-A9UR-10A-01D-A42R-09', 'TCGA-VS-A9V0-01A-11D-A42O-09,TCGA-VS-A9V0-10A-01D-A42R-09',
  'TCGA-C5-A3HF-01A-11D-A20U-09,TCGA-C5-A3HF-10A-01D-A20U-09'
)

# Extract 12-character patient Case IDs per subtype
squamous_vector <- substr(barcodes_squamous, 1, 12)
adenomas_vector <- substr(barcodes_adenomas, 1, 12)
cystic_vector   <- substr(barcodes_cystic, 1, 12)
all_cases       <- c(squamous_vector, adenomas_vector, cystic_vector)

# ==============================================================================
# 3. GDC PROJECT OVERVIEW & CLINICAL / TRANSCRIPTOME QUERIES
# ==============================================================================
gdcprojects <- getGDCprojects() %>% flatten_for_excel()
write_xlsx(gdcprojects, "results/tables/GDC_All_Projects_List.xlsx")

# Summary of TCGA-CESC cohort (307 total cases across categories)
getProjectSummary("TCGA-CESC")

# Query & download clinical supplements
query_TCGA_clinical <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Clinical",
  data.type = "Clinical Supplement"
)
output_query_TCGA_clinical <- getResults(query_TCGA_clinical) %>% flatten_for_excel()
write_xlsx(output_query_TCGA_clinical, "results/tables/Clinical_Data_TCGA-CESC.xlsx")
GDCdownload(query_TCGA_clinical, method = "api", files.per.chunk = 20)

# Query & download transcriptome profiling (STAR - Counts) for the 222 primary tumors
query_TCGA_transcriptome <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Transcriptome Profiling",
  experimental.strategy = "RNA-Seq",
  workflow.type = "STAR - Counts",
  data.type = "Gene Expression Quantification",
  sample.type = "Primary Tumor",
  access = "open",
  barcode = all_cases
)
output_query_TCGA_transcriptome <- getResults(query_TCGA_transcriptome) %>% flatten_for_excel()
write_xlsx(output_query_TCGA_transcriptome, "results/tables/TCGA_Transcriptome_Profiling_List.xlsx")

# Download in small 10-file chunks to prevent GDC connection drops
GDCdownload(query_TCGA_transcriptome, method = "api", files.per.chunk = 10)

# ==============================================================================
# 4. DOWNLOAD SUBTYPE-SPECIFIC SOMATIC MUTATION (WES MAF) FILES
# ==============================================================================

# --- 4.1 Squamous Cell Carcinoma (SCC, n = 182) ---
query_mutation_squamous <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Simple Nucleotide Variation",
  access = "open",
  barcode = barcodes_squamous
)
output_query_mutation_squamous <- getResults(query_mutation_squamous) %>% flatten_for_excel()
write_xlsx(output_query_mutation_squamous, "results/tables/TCGA_mutation_squamous_List.xlsx")
GDCdownload(query_mutation_squamous, method = "api", files.per.chunk = 20)
maf_squamous <- GDCprepare(query_mutation_squamous, summarizedExperiment = TRUE)
capture.output(maf_squamous, file = "data/processed/MAF_List_Squamous.txt")

# --- 4.2 Adenomas and Adenocarcinomas (AA, n = 23) ---
query_mutation_adenomas <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Simple Nucleotide Variation",
  access = "open",
  barcode = barcodes_adenomas
)
output_query_mutation_adenomas <- getResults(query_mutation_adenomas) %>% flatten_for_excel()
write_xlsx(output_query_mutation_adenomas, "results/tables/TCGA_mutation_adenomas_List.xlsx")
GDCdownload(query_mutation_adenomas, method = "api", files.per.chunk = 20)
maf_adenomas <- GDCprepare(query_mutation_adenomas, summarizedExperiment = TRUE)
capture.output(maf_adenomas, file = "data/processed/MAF_List_Adenomas.txt")

# --- 4.3 Cystic, Mucinous, and Serous Neoplasms (CMSN, n = 17) ---
query_mutation_cystic <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Simple Nucleotide Variation",
  access = "open",
  barcode = barcodes_cystic
)
output_query_mutation_cystic <- getResults(query_mutation_cystic) %>% flatten_for_excel()
write_xlsx(output_query_mutation_cystic, "results/tables/TCGA_mutation_cystic_List.xlsx")
GDCdownload(query_mutation_cystic, method = "api", files.per.chunk = 20)
maf_cystic <- GDCprepare(query_mutation_cystic, summarizedExperiment = TRUE)
capture.output(maf_cystic, file = "data/processed/MAF_List_Cystic.txt")

# --- 4.4 Unified Cohort MAF (N = 222) ---
query_maf_all <- GDCquery(
  project = "TCGA-CESC",
  data.category = "Simple Nucleotide Variation",
  data.type = "Masked Somatic Mutation",
  workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking",
  access = "open",
  barcode = all_cases
)
GDCdownload(query_maf_all, method = "api", files.per.chunk = 20)
maf_data_raw <- GDCprepare(query_maf_all)

# ==============================================================================
# 5. CURATE CLINICAL METADATA & EXPORT SUPPLEMENTARY TABLE S1
# ==============================================================================
library(jsonlite)
library(httr)

# Direct GDC API query for TCGA-CESC clinical fields (bypasses GDCquery_clinic bug)
gdc_url <- "https://api.gdc.cancer.gov/cases"
params <- list(
  filters = '{"op":"in","content":{"field":"project.project_id","value":["TCGA-CESC"]}}',
  fields = paste(c(
    "submitter_id",
    "demographic.vital_status",
    "demographic.days_to_death",
    "demographic.age_at_index",
    "demographic.race",
    "demographic.ethnicity",
    "diagnoses.days_to_last_follow_up",
    "diagnoses.primary_diagnosis",
    "diagnoses.ajcc_pathologic_stage",
    "diagnoses.ajcc_pathologic_t",
    "diagnoses.ajcc_pathologic_n",
    "diagnoses.ajcc_pathologic_m",
    "diagnoses.figo_stage"
  ), collapse = ","),
  format = "JSON",
  size = "500"
)

resp <- GET(gdc_url, query = params)
parsed <- fromJSON(content(resp, "text", encoding = "UTF-8"), flatten = TRUE)$data$hits

# Extract the primary diagnosis entry per patient (307 unique cases)
clinical_cesc <- parsed %>%
  mutate(
    vital_status = demographic.vital_status,
    days_to_death = as.numeric(demographic.days_to_death),
    age_at_index = as.numeric(demographic.age_at_index),
    days_to_last_follow_up = sapply(diagnoses, function(d) if (is.data.frame(d) && "days_to_last_follow_up" %in% names(d)) as.numeric(d$days_to_last_follow_up[1]) else NA_real_),
    primary_diagnosis = sapply(diagnoses, function(d) if (is.data.frame(d) && "primary_diagnosis" %in% names(d)) as.character(d$primary_diagnosis[1]) else NA_character_),
    ajcc_pathologic_stage = sapply(diagnoses, function(d) if (is.data.frame(d) && "ajcc_pathologic_stage" %in% names(d)) as.character(d$ajcc_pathologic_stage[1]) else NA_character_),
    ajcc_pathologic_t = sapply(diagnoses, function(d) if (is.data.frame(d) && "ajcc_pathologic_t" %in% names(d)) as.character(d$ajcc_pathologic_t[1]) else NA_character_),
    ajcc_pathologic_n = sapply(diagnoses, function(d) if (is.data.frame(d) && "ajcc_pathologic_n" %in% names(d)) as.character(d$ajcc_pathologic_n[1]) else NA_character_),
    ajcc_pathologic_m = sapply(diagnoses, function(d) if (is.data.frame(d) && "ajcc_pathologic_m" %in% names(d)) as.character(d$ajcc_pathologic_m[1]) else NA_character_),
    figo_stage = sapply(diagnoses, function(d) if (is.data.frame(d) && "figo_stage" %in% names(d)) as.character(d$figo_stage[1]) else NA_character_)
  ) %>%
  dplyr::select(-diagnoses) %>%
  flatten_for_excel() %>%
  distinct(submitter_id, .keep_all = TRUE)

clinical_cesc$deceased <- ifelse(clinical_cesc$vital_status == "Alive", FALSE, TRUE)
clinical_cesc$overall_survival <- ifelse(
  clinical_cesc$vital_status == "Alive",
  clinical_cesc$days_to_last_follow_up,
  clinical_cesc$days_to_death
)

clinical_curated <- clinical_cesc %>%
  filter(submitter_id %in% all_cases) %>%
  mutate(
    Subtype = case_when(
      submitter_id %in% squamous_vector ~ "SCC",
      submitter_id %in% adenomas_vector ~ "AA",
      submitter_id %in% cystic_vector   ~ "CMSN",
      TRUE ~ NA_character_
    ),
    Subtype = factor(Subtype, levels = c("SCC", "AA", "CMSN"))
  )

squamous_clinical <- clinical_curated %>% filter(Subtype == "SCC")
adenomas_clinical <- clinical_curated %>% filter(Subtype == "AA")
cystic_clinical   <- clinical_curated %>% filter(Subtype == "CMSN")

write_xlsx(clinical_cesc,    "results/tables/Clinical_Data_Information_to_Survival.xlsx")
write_xlsx(clinical_curated, "results/tables/Table_S1_Clinical_data.xlsx")
write_xlsx(squamous_clinical,"results/tables/Clinical_Data_Squamous.xlsx")
write_xlsx(adenomas_clinical,"results/tables/Clinical_Data_Adenomas.xlsx")
write_xlsx(cystic_clinical,  "results/tables/Clinical_Data_Cystic.xlsx")

# Save RData checkpoint for downstream modules (Scripts 02–07)
save(
  barcodes_squamous, barcodes_adenomas, barcodes_cystic,
  squamous_vector, adenomas_vector, cystic_vector, all_cases,
  maf_squamous, maf_adenomas, maf_cystic, maf_data_raw,
  clinical_curated, squamous_clinical, adenomas_clinical, cystic_clinical,
  file = "data/processed/01_cohort_data.RData"
)

cat("Script 01 completed successfully. Cohort sizes:\n")
print(table(clinical_curated$Subtype))
