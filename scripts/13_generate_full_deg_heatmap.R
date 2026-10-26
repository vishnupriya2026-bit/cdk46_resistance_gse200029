source("config.R")

suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(pheatmap)
  library(RColorBrewer)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

message("Loading processed data and DEG results...")
expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))
meta_data <- read.csv(file.path(DATA_PROC, "gse200029_metadata.csv"))
res_df    <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))

# Map Ensembl IDs to HGNC Symbols
clean_ensembl <- gsub("\\..*", "", rownames(expr_data))
symbol_map <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = clean_ensembl, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
gene_symbols <- ifelse(is.na(symbol_map), clean_ensembl, symbol_map)

# Deduplicate features by highest average expression
expr_df <- as.data.frame(expr_data)
expr_df$Symbol <- gene_symbols
expr_df$MeanExpr <- rowMeans(expr_data)
expr_df <- expr_df %>%
  dplyr::group_by(Symbol) %>%
  dplyr::filter(MeanExpr == max(MeanExpr)) %>%
  dplyr::slice(1) %>%
  dplyr::ungroup()

final_expr <- as.matrix(expr_df[, meta_data$geo_accession])
rownames(final_expr) <- expr_df$Symbol

# Extract all 3,456 significant DEGs (padj < 0.05 and |log2FC| >= 1.0)
deg_genes <- res_df %>%
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) >= 1.0) %>%
  dplyr::pull(GeneSymbol)

all_degs <- intersect(deg_genes, rownames(final_expr))
message("Total DEGs mapped for heatmap: ", length(all_degs))

# Compute DESeq2 Normalized Counts
group_order <- c("Parental_Vehicle", "Resistant_Vehicle", "Resistant_4OHT", "Resistant_Erdafitinib", "Resistant_Combo")
col_data <- data.frame(
  row.names = meta_data$geo_accession,
  group = factor(meta_data$group, levels = group_order)
)

dds <- DESeqDataSetFromMatrix(countData = round(final_expr), colData = col_data, design = ~ group)
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

# Subset for all DEGs and compute Row Z-scores
heatmap_mat <- norm_counts[all_degs, ]
z_mat <- t(scale(t(log2(heatmap_mat + 1))))
z_mat[is.na(z_mat)] <- 0  # Handle zero variance rows if any

# Define sample annotations and group colors
annotation_col <- data.frame(
  Treatment_Group = factor(meta_data$group, levels = group_order),
  row.names = meta_data$geo_accession
)

ann_colors <- list(
  Treatment_Group = c(
    "Parental_Vehicle"      = "#377eb8",
    "Resistant_Vehicle"     = "#e41a1c",
    "Resistant_4OHT"        = "#4daf4a",
    "Resistant_Erdafitinib" = "#984ea3",
    "Resistant_Combo"       = "#ff7f00"
  )
)

# Output high-resolution PNG
png(file.path(RES_PLOTS, "deg_heatmap_all_3456.png"), width = 10, height = 12, units = "in", res = 300)
pheatmap(
  z_mat,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_colnames = TRUE,
  show_rownames = FALSE,  # Omitted for legibility across 3,456 rows
  fontsize_col = 10,
  main = paste0("Global Heatmap of All ", length(all_degs), " DEGs (Z-Score Normalized)")
)
dev.off()

message("[SUCCESS] Global DEG heatmap generated: results/plots/deg_heatmap_all_3456.png")
