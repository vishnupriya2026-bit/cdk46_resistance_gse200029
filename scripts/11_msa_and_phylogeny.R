source("config.R")

required_pkgs <- c("msa", "Biostrings", "ape", "ggplot2", "dplyr", "DESeq2", "org.Hs.eg.db", "AnnotationDbi")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
  library(pkg, character.only = TRUE)
}

# --- Part 1: CD36 MSA Visualization Plot ---
message("1. Generating MSA Conservation Plot for CD36...")
target_gene <- "CD36"
fasta_file <- file.path(DATA_PROC, paste0(tolower(target_gene), "_orthologs.fasta"))

if (file.exists(fasta_file)) {
  seqs <- readAAStringSet(fasta_file)
  alignment <- msa(seqs, method = "ClustalW")
  aln_mat <- as.matrix(alignment)
  
  seq_len <- ncol(aln_mat)
  cons_score <- apply(aln_mat, 2, function(col) {
    valid_res <- col[col != "-"]
    if (length(valid_res) == 0) return(0)
    max(table(valid_res)) / length(col) * 100
  })
  
  df_msa <- data.frame(
    Position = 1:seq_len,
    Conservation = cons_score
  )
  
  p_msa <- ggplot(df_msa, aes(x = Position, y = Conservation)) +
    geom_line(color = "firebrick3", linewidth = 0.8) +
    geom_smooth(method = "loess", span = 0.1, color = "navy", se = FALSE) +
    theme_classic(base_size = 11) +
    labs(
      title = paste0("Multiple Sequence Alignment Conservation Profile: ", target_gene),
      subtitle = "Percentage identity across Homo sapiens, Mus musculus, and Rattus norvegicus orthologs",
      x = "Amino Acid Alignment Position",
      y = "Sequence Conservation (%)"
    )
  
  ggsave(file.path(RES_PLOTS, "cd36_msa_conservation_plot.png"), plot = p_msa, width = 9, height = 4.5, dpi = 300)
  message("Saved MSA plot to results/plots/cd36_msa_conservation_plot.png")

  # --- Part 2: Sequence Alignment Phylogenetic Tree ---
  message("2. Constructing Sequence Alignment Phylogenetic Tree...")
  n_seqs <- nrow(aln_mat)
  d_mat <- matrix(0, nrow = n_seqs, ncol = n_seqs)
  rownames(d_mat) <- rownames(aln_mat)
  colnames(d_mat) <- rownames(aln_mat)
  for(i in 1:n_seqs) {
    for(j in 1:n_seqs) {
      d_mat[i,j] <- sum(aln_mat[i,] != aln_mat[j,]) / seq_len
    }
  }
  phylo_tree <- nj(as.dist(d_mat))
  
  png(file.path(RES_PLOTS, "cd36_sequence_phylogenetic_tree.png"), width = 7, height = 5, units = "in", res = 300)
  plot(phylo_tree, main = paste0("Phylogenetic Tree of ", target_gene, " Orthologs"), 
       type = "phylogram", edge.width = 2, cex = 0.9)
  axisPhylo()
  dev.off()
  message("Saved sequence tree to results/plots/cd36_sequence_phylogenetic_tree.png")
}

# --- Part 3: DEG Expression Distance Phylogenetic Tree ---
message("3. Constructing Expression-Based DEG Phylogenetic Tree...")
expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))
meta_data <- read.csv(file.path(DATA_PROC, "gse200029_metadata.csv"))
res_df    <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))

clean_ensembl <- gsub("\..*", "", rownames(expr_data))
symbol_map <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = clean_ensembl , column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
gene_symbols <- ifelse(is.na(symbol_map), clean_ensembl, symbol_map)

expr_df <- as.data.frame(expr_data)
expr_df$Symbol <- gene_symbols
expr_df$MeanExpr <- rowMeans(expr_data)
expr_df <- expr_df %>% group_by(Symbol) %>% filter(MeanExpr == max(MeanExpr)) %>% slice(1) %>% ungroup()

final_expr <- as.matrix(expr_df[  meta_data$geo_accession])
rownames(final_expr) <- expr_df$Symbol

top_100_genes <- res_df %>% arrange(padj) %>% head(100) %>% pull(GeneSymbol)
top_100_genes <- intersect(top_100_genes, rownames(final_expr))

sub_expr <- log2(final_expr[top_100_genes, ] + 1)
gene_dist <- dist(sub_expr)

p