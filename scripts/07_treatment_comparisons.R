source("config.R")
library(DESeq2)
library(dplyr)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(tibble)

expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))
meta_data <- read.csv(file.path(DATA_PROC, "gse200029_metadata.csv"))

# Map Ensembl IDs to HGNC Symbols
clean_ensembl <- gsub("\\..*", "", rownames(expr_data))
symbol_map <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = clean_ensembl, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
gene_symbols <- ifelse(is.na(symbol_map), clean_ensembl, symbol_map)

# Deduplicate features by highest average expression
expr_df <- as.data.frame(expr_data)
expr_df$Symbol <- gene_symbols
expr_df$MeanExpr <- rowMeans(expr_data)
expr_df <- expr_df %>% group_by(Symbol) %>% filter(MeanExpr == max(MeanExpr)) %>% slice(1) %>% ungroup()

final_expr <- as.matrix(expr_df[, meta_data$geo_accession])
rownames(final_expr) <- expr_df$Symbol

# Full Multi-Group DESeq2 Model
col_data <- data.frame(
  row.names = meta_data$geo_accession,
  group = factor(meta_data$group)
)

message("Fitting full multi-arm DESeq2 model across all 15 samples...")
dds <- DESeqDataSetFromMatrix(countData = round(final_expr), colData = col_data, design = ~ group)
dds <- dds[rowSums(counts(dds) >= 10) >= (ncol(dds) * 0.2), ]
dds <- DESeq(dds)

# Key biomarkers to monitor across treatment arms
key_panel <- c("CD36", "CCNE1", "E2F1", "CLEC3A", "VCAN", "TIMP3", "FGFR1", "FGFR2", "FGFR3", "FGFR4")

# Contrast 1: Erdafitinib Mono vs Resistant Vehicle
res_erda <- as.data.frame(results(dds, contrast = c("group", "Resistant_Erdafitinib", "Resistant_Vehicle"))) %>%
  rownames_to_column("GeneSymbol") %>% filter(GeneSymbol %in% key_panel) %>% mutate(Comparison = "Erdafitinib_vs_Resistant_Veh")

# Contrast 2: Combo (Erdafitinib + 4-OHT) vs Resistant Vehicle
res_combo <- as.data.frame(results(dds, contrast = c("group", "Resistant_Combo", "Resistant_Vehicle"))) %>%
  rownames_to_column("GeneSymbol") %>% filter(GeneSymbol %in% key_panel) %>% mutate(Comparison = "Combo_vs_Resistant_Veh")

# Contrast 3: Combo vs 4-OHT Monotherapy
res_combo_vs_4oht <- as.data.frame(results(dds, contrast = c("group", "Resistant_Combo", "Resistant_4OHT"))) %>%
  rownames_to_column("GeneSymbol") %>% filter(GeneSymbol %in% key_panel) %>% mutate(Comparison = "Combo_vs_4OHT_Mono")

combined_treatment_res <- bind_rows(res_erda, res_combo, res_combo_vs_4oht) %>%
  dplyr::select(GeneSymbol, Comparison, log2FoldChange, stat, pvalue, padj)

write.csv(combined_treatment_res, file.path(RES_TABLES, "treatment_effects_key_genes.csv"), row.names = FALSE)

cat("\n=======================================================================\n")
cat("   THERAPEUTIC RESPONSE OF RESISTANCE DRIVERS TO FGFR / COMBO THERAPY  \n")
cat("=======================================================================\n")
print(combined_treatment_res)

message("\n[SUCCESS] Treatment arm comparisons saved to results/tables/treatment_effects_key_genes.csv")
