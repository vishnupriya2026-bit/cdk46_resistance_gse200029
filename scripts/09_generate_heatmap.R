source("config.R")

required_pkgs <- c("DESeq2", "dplyr", "pheatmap", "RColorBrewer", "org.Hs.eg.db", "AnnotationDbi")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
  library(pkg, character.only = TRUE)
}

expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))
meta_data <- read.csv(file.path(DATA_PROC, "gse200029_metadata.csv"))
res_df    <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))

# Map Ensembl IDs to HGNC Symbols
clean_ensembl <- gsub("\\..*", "", rownames(expr_data))
symbol_map <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = clean_ensembl, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
gene_symbols <- ifelse(is.na(symbol_map), clean_ensembl, symbol_map)

# Deduplicate features by highest mean expression
expr_df <- as.data.frame(expr_data)
expr_df$Symbol <- gene_symbols
expr_df$MeanExpr <- rowMeans(expr_data)
expr_df <- expr_df %>% group_by(Symbol) %>% filter(MeanExpr == max(MeanExpr)) %>% slice(1) %>% ungroup()

final_expr <- as.matrix(expr_df[, meta_data$geo_accession])
rownames(final_expr) <- expr_df$Symbol

# Compute DESeq2 Normalized Counts
group_order <- c("Parental_Vehicle", "Resistant_Vehicle", "Resistant_4OHT", "Resistant_Erdafitinib", "Resistant_Combo")
col_data <- data.frame(
  row.names = meta_data$geo_accession,
  group = factor(meta_data$group, levels = group_order)
)

dds <- DESeqDataSetFromMatrix(countData = round(final_expr), colData = col_data, design = ~ group)
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

# Select Top 25 Upregulated & Top 25 Downregulated DEGs by padj
top_up <- res_df %>%
  filter(Expression_Status == "Up in Resistance") %>%
  arrange(padj) %>%
  head(25) %>%
  pull(GeneSymbol)

top_down <- res_df %>%
  filter(Expression_Status == "Down in Resistance") %>%
  arrange(padj) %>%
  head(25) %>%
  pull(GeneSymbol)

top_degs <- c(top_up, top_down)
top_degs <- intersect(top_degs, rownames(norm_counts))

# Subset Matrix & Compute Z-scores across rows
heatmap_matrix <- norm_counts[top_degs, ]
z_matrix <- t(scale(t(log2(heatmap_matrix + 1))))

# Set Sample Annotations and Colors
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

# Plot and Save Heatmap
png(file.path(RES_PLOTS, "deg_heatmap.png"), width = 10, height = 12, units = "in", res = 300)
pheatmap(
  z_matrix,
  annotation_col = annotation_col,
  annotation_colors = ann_colors,
  color = colorRampPalette(c("navy", "white", "firebrick3"))(100),
  cluster_rows = TRUE,
  cluster_cols = FALSE,
  show_colnames = TRUE,
  show_rownames = TRUE,
  fontsize_row = 8,
  fontsize_col = 9,
  main = "Top 50 Differentially Expressed Genes (Z-Score Normalized Expression)"
)
dev.off()

message("[SUCCESS] Heatmap generated and saved to results/plots/deg_heatmap.png")
