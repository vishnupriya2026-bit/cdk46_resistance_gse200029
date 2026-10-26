source("config.R")
library(DESeq2)
library(dplyr)
library(ggplot2)
library(ggrepel)
library(org.Hs.eg.db)
library(AnnotationDbi)

expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))
meta_data <- read.csv(file.path(DATA_PROC, "gse200029_metadata.csv"))

meta_data <- meta_data %>% filter(geo_accession %in% colnames(expr_data))
expr_data <- expr_data[, meta_data$geo_accession, drop = FALSE]

# Map Ensembl IDs to HGNC symbols
clean_ensembl <- gsub("\\..*", "", rownames(expr_data))
symbol_map <- suppressMessages(mapIds(org.Hs.eg.db, keys = clean_ensembl, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
gene_symbols <- ifelse(is.na(symbol_map), clean_ensembl, symbol_map)

expr_df <- as.data.frame(expr_data)
expr_df$Symbol <- gene_symbols
expr_df$MeanExpr <- rowMeans(expr_data)
expr_df <- expr_df %>% group_by(Symbol) %>% filter(MeanExpr == max(MeanExpr)) %>% slice(1) %>% ungroup()

final_expr <- as.matrix(expr_df[, meta_data$geo_accession])
rownames(final_expr) <- expr_df$Symbol

# Model: Resistant_Vehicle vs Parental_Vehicle
sub_meta <- meta_data %>% filter(group %in% c("Parental_Vehicle", "Resistant_Vehicle"))
sub_expr <- final_expr[, sub_meta$geo_accession]

col_data <- data.frame(
  row.names = sub_meta$geo_accession,
  group = factor(sub_meta$group, levels = c("Parental_Vehicle", "Resistant_Vehicle"))
)

message("Executing DESeq2 modeling...")
dds <- DESeqDataSetFromMatrix(countData = round(sub_expr), colData = col_data, design = ~ group)
dds <- dds[rowSums(counts(dds) >= 10) >= (ncol(dds) * 0.3), ]
dds <- DESeq(dds)
res <- results(dds, contrast = c("group", "Resistant_Vehicle", "Parental_Vehicle"))

res_df <- as.data.frame(res) %>%
  tibble::rownames_to_column(var = "GeneSymbol") %>%
  mutate(
    padj = ifelse(is.na(padj), 1, padj),
    Expression_Status = case_when(
      padj < PADJ_CUTOFF & log2FoldChange >= LFC_CUTOFF ~ "Up in Resistance",
      padj < PADJ_CUTOFF & log2FoldChange <= -LFC_CUTOFF ~ "Down in Resistance",
      TRUE ~ "Not Significant"
    )
  )

write.csv(res_df, file.path(RES_TABLES, "gse200029_paired_degs_all.csv"), row.names = FALSE)
target_results <- res_df %>% filter(GeneSymbol %in% TARGET_5GENES)
write.csv(target_results, file.path(RES_TABLES, "target_5gene_results.csv"), row.names = FALSE)

p_volcano <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj + 1e-300), color = Expression_Status)) +
  geom_point(alpha = 0.6, size = 1.5) +
  scale_color_manual(values = c("Up in Resistance" = "#d95f02", "Down in Resistance" = "#7570b3", "Not Significant" = "grey70")) +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed") +
  geom_text_repel(data = filter(res_df, GeneSymbol %in% TARGET_5GENES), aes(label = GeneSymbol), fontface = "bold", size = 4.5, color = "black") +
  theme_classic() +
  labs(title = "DESeq2: Resistant vs Parental T47D Cells", x = "Log2 Fold Change", y = "-Log10 Adjusted P-Value")

ggsave(file.path(RES_PLOTS, "volcano_paired_gse200029.png"), plot = p_volcano, width = 8, height = 6)
message("[SUCCESS] DESeq2 model completed successfully!")
