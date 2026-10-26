source("config.R")

required_pkgs <- c("DESeq2", "dplyr", "ggplot2", "tidyr", "org.Hs.eg.db", "AnnotationDbi")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
  library(pkg, character.only = TRUE)
}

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

# Calculate Normalized Counts via DESeq2 Size Factors
group_order <- c("Parental_Vehicle", "Resistant_Vehicle", "Resistant_4OHT", "Resistant_Erdafitinib", "Resistant_Combo")
col_data <- data.frame(
  row.names = meta_data$geo_accession,
  group = factor(meta_data$group, levels = group_order)
)

dds <- DESeqDataSetFromMatrix(countData = round(final_expr), colData = col_data, design = ~ group)
dds <- estimateSizeFactors(dds)
norm_counts <- counts(dds, normalized = TRUE)

# Filter key panel for trajectory plot
key_genes <- c("CD36", "CCNE1", "E2F1", "TIMP3", "FGFR2", "CLEC3A")
norm_sub <- norm_counts[rownames(norm_counts) %in% key_genes, , drop = FALSE]

norm_long <- as.data.frame(norm_sub) %>%
  tibble::rownames_to_column("GeneSymbol") %>%
  pivot_longer(cols = -GeneSymbol, names_to = "geo_accession", values_to = "NormCount") %>%
  left_join(meta_data, by = "geo_accession") %>%
  mutate(
    group = factor(group, levels = group_order),
    GeneSymbol = factor(GeneSymbol, levels = key_genes)
  )

# Plot 1: Key Gene Normalized Counts across Groups
p_expression <- ggplot(norm_long, aes(x = group, y = log2(NormCount + 1), fill = group)) +
  geom_boxplot(outlier.shape = NA, alpha = 0.7, color = "black") +
  geom_jitter(width = 0.15, size = 2, alpha = 0.9) +
  facet_wrap(~ GeneSymbol, scales = "free_y", ncol = 3) +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    legend.position = "none",
    strip.background = element_rect(fill = "grey92"),
    strip.text = element_text(face = "bold", size = 11)
  ) +
  labs(
    title = "Key Biomarker Expression Trajectories Across Treatment Arms",
    x = "Experimental Group",
    y = "Log2 (Normalized Counts + 1)"
  )

ggsave(file.path(RES_PLOTS, "treatment_arm_gene_expression.png"), plot = p_expression, width = 10, height = 7, dpi = 300)

# Plot 2: Treatment Effect LFC Forest Plot
treat_res <- read.csv(file.path(RES_TABLES, "treatment_effects_key_genes.csv"))
treat_res <- treat_res %>%
  mutate(
    Significance = ifelse(padj < 0.05, "Significant (padj < 0.05)", "Not Significant"),
    Comparison = factor(Comparison, levels = c("Erdafitinib_vs_Resistant_Veh", "Combo_vs_Resistant_Veh", "Combo_vs_4OHT_Mono"))
  )

p_lfc <- ggplot(treat_res, aes(x = log2FoldChange, y = GeneSymbol, color = Comparison, shape = Significance)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey50") +
  geom_point(size = 3.5, position = position_dodge(width = 0.5)) +
  scale_color_manual(values = c("Erdafitinib_vs_Resistant_Veh" = "#1b9e77", "Combo_vs_Resistant_Veh" = "#d95f02", "Combo_vs_4OHT_Mono" = "#7570b3")) +
  theme_classic(base_size = 11) +
  labs(
    title = "Therapeutic Response Effect Sizes Across Targeted Contrasts",
    x = "Log2 Fold Change",
    y = "Gene Target",
    color = "Contrast Comparison",
    shape = "Significance Status"
  ) +
  theme(legend.position = "bottom", legend.box = "vertical")

ggsave(file.path(RES_PLOTS, "treatment_contrast_forest_plot.png"), plot = p_lfc, width = 8, height = 6, dpi = 300)

message("\n[SUCCESS] Generated custom treatment plots:")
message("  1. results/plots/treatment_arm_gene_expression.png")
message("  2. results/plots/treatment_contrast_forest_plot.png")
