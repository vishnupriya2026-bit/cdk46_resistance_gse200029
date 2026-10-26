source("config.R")
suppressPackageStartupMessages({
  library(DESeq2)
  library(dplyr)
  library(ape)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))
meta_data <- read.csv(file.path(DATA_PROC, "gse200029_metadata.csv"))
res_df    <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))

# Map Ensembl IDs to HGNC Symbols
clean_ensembl <- gsub("\\..*", "", rownames(expr_data))
symbol_map <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = clean_ensembl, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
gene_symbols <- ifelse(is.na(symbol_map), clean_ensembl, symbol_map)

# Deduplicate features by highest average expression (using explicit dplyr::slice)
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

# Select Top 60 DEGs for clean legibility
top_genes <- res_df %>% 
  dplyr::arrange(padj) %>% 
  head(60) %>% 
  dplyr::pull(GeneSymbol)
top_genes <- intersect(top_genes, rownames(final_expr))

sub_expr <- log2(final_expr[top_genes, ] + 1)
gene_dist <- dist(sub_expr)

png(file.path(RES_PLOTS, "deg_phylogenetic_tree_detailed.png"), width = 10, height = 14, units = "in", res = 300)
plot(as.phylo(hclust(gene_dist)), type = "phylogram", cex = 0.8, edge.width = 1.5,
     main = "Hierarchical Expression Tree of Top 60 DEGs")
axisPhylo()
dev.off()

message("[SUCCESS] Saved detailed rectangular DEG tree to results/plots/deg_phylogenetic_tree_detailed.png")
