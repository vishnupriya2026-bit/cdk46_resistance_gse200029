# Global options and directory configurations
options(stringsAsFactors = FALSE)

PROJECT_DIR <- getwd()
DATA_RAW    <- file.path(PROJECT_DIR, "data/raw")
DATA_PROC   <- file.path(PROJECT_DIR, "data/processed")
RES_TABLES  <- file.path(PROJECT_DIR, "results/tables")
RES_PLOTS   <- file.path(PROJECT_DIR, "results/plots")

GEO_ID      <- "GSE200029"
TARGET_5GENES <- c("E2F1", "CCNE1", "CDK2", "HK2", "LDHA")

PADJ_CUTOFF <- 0.05
LFC_CUTOFF  <- 1.0
