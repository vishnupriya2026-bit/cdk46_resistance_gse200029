source("config.R")

suppressPackageStartupMessages({
  library(msa)
  library(Biostrings)
  library(rentrez)
  library(ape)
  library(ggplot2)
  library(dplyr)
})

target_genes <- c("CCNE1", "E2F1", "TIMP3", "CLEC3A", "FGFR2")

for (gene in target_genes) {
  message("\n=======================================================")
  message(" Processing Multiple Sequence Alignment for: ", gene)
  message("=======================================================")
  
  query_term <- paste0(gene, "[Gene] AND (Homo sapiens[Organism] OR Mus musculus[Organism] OR Rattus norvegicus[Organism]) AND refseq[filter]")
  
  tryCatch({
    search_res <- entrez_search(db = "protein", term = query_term, retmax = 10)
    
    if (length(search_res$ids) < 3) {
      message("Skipping ", gene, ": fewer than 3 RefSeq orthologs found.")
      next
    }
    
    fasta_data <- entrez_fetch(db = "protein", id = search_res$ids[1:3], rettype = "fasta")
    fasta_file <- file.path(DATA_PROC, paste0(tolower(gene), "_orthologs.fasta"))
    writeLines(fasta_data, fasta_file)
    
    seqs <- readAAStringSet(fasta_file)
    alignment <- msa(seqs, method = "ClustalW")
    
    aln_file <- file.path(RES_TABLES, paste0(tolower(gene), "_msa_alignment.txt"))
    capture.output(print(alignment, show = "complete"), file = aln_file)
    
    aln_mat <- as.matrix(alignment)
    seq_len <- ncol(aln_mat)
    
    # Identify 100% conserved positions
    is_conserved <- apply(aln_mat, 2, function(col) {
      length(unique(col[col != "-"])) == 1 && !any(col == "-")
    })
    conserved_positions <- which(is_conserved)
    
    # Save CSV
    cons_df <- data.frame(
      Alignment_Position = conserved_positions,
      Conserved_Residue  = aln_mat[1, conserved_positions]
    )
    write.csv(cons_df, file.path(RES_TABLES, paste0(tolower(gene), "_conserved_positions.csv")), row.names = FALSE)
    
    # Generate Plot
    cons_score <- apply(aln_mat, 2, function(col) {
      valid_res <- col[col != "-"]
      if (length(valid_res) == 0) return(0)
      max(table(valid_res)) / length(col) * 100
    })
    
    df_msa <- data.frame(Position = 1:seq_len, Conservation = cons_score)
    
    p_msa <- ggplot(df_msa, aes(x = Position, y = Conservation)) +
      geom_line(color = "#377eb8", linewidth = 0.8) +
      geom_smooth(method = "loess", span = 0.1, color = "#e41a1c", se = FALSE) +
      theme_classic(base_size = 11) +
      labs(
        title = paste0("MSA Conservation Profile: ", gene),
        subtitle = "Percentage identity across Homo sapiens, Mus musculus, and Rattus norvegicus",
        x = "Amino Acid Alignment Position",
        y = "Sequence Conservation (%)"
      )
    
    ggsave(file.path(RES_PLOTS, paste0(tolower(gene), "_msa_conservation_plot.png")), plot = p_msa, width = 9, height = 4.5, dpi = 300)
    
    # Generate Sequence Tree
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
    
    png(file.path(RES_PLOTS, paste0(tolower(gene), "_sequence_phylogenetic_tree.png")), width = 7, height = 5, units = "in", res = 300)
    plot(phylo_tree, main = paste0("Phylogenetic Tree of ", gene, " Orthologs"), type = "phylogram", edge.width = 2, cex = 0.9)
    axisPhylo()
    dev.off()
    
    cat("Complete for ", gene, ": ", length(conserved_positions), "/", seq_len, " amino acids conserved (", round(length(conserved_positions)/seq_len*100, 1), "%)\n")
  }, error = function(e) {
    message("Error processing ", gene, ": ", e$message)
  })
}

message("\n[SUCCESS] Batch MSA complete for all key target genes!")
