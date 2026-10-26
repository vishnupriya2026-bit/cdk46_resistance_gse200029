source("config.R")

required_pkgs <- c("msa", "Biostrings", "ggplot2", "dplyr", "gridExtra")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

suppressPackageStartupMessages({
  library(msa)
  library(Biostrings)
  library(ggplot2)
  library(dplyr)
  library(gridExtra)
})

target_genes <- c("TIMP3", "CD36", "CCNE1", "E2F1", "CLEC3A", "FGFR2")

# Amino Acid Chemical Property Palette (Clustal / RasMol Scheme)
aa_colors <- c(
  "A" = "#e41a1c", "V" = "#e41a1c", "L" = "#e41a1c", "I" = "#e41a1c", "M" = "#e41a1c", "F" = "#e41a1c", "W" = "#e41a1c", # Hydrophobic (Red)
  "K" = "#377eb8", "R" = "#377eb8", "H" = "#377eb8", # Basic / Positive (Blue)
  "D" = "#4daf4a", "E" = "#4daf4a", # Acidic / Negative (Green)
  "S" = "#984ea3", "T" = "#984ea3", "N" = "#984ea3", "Q" = "#984ea3", # Polar / Uncharged (Purple)
  "C" = "#ff7f00", "G" = "#ff7f00", "P" = "#ff7f00", "Y" = "#ff7f00", # Special / Cysteine (Orange)
  "-" = "#ffffff"  # Gap (White)
)

for (gene in target_genes) {
  fasta_file <- file.path(DATA_PROC, paste0(tolower(gene), "_orthologs.fasta"))
  if (!file.exists(fasta_file)) next
  
  message("Generating Graphical MSA Alignment Plot for: ", gene)
  seqs <- readAAStringSet(fasta_file)
  alignment <- msa(seqs, method = "ClustalW")
  aln_mat <- as.matrix(alignment)
  
  n_seqs  <- nrow(aln_mat)
  seq_len <- ncol(aln_mat)
  
  # Format alignment matrix into long data frame
  df_list <- list()
  for (i in 1:n_seqs) {
    df_list[[i]] <- data.frame(
      Species  = rownames(aln_mat)[i],
      Position = 1:seq_len,
      Residue  = aln_mat[i, ]
    )
  }
  df_aln <- do.call(rbind, df_list)
  
  # Calculate Conservation Score per Position
  cons_score <- apply(aln_mat, 2, function(col) {
    valid_res <- col[col != "-"]
    if (length(valid_res) == 0) return(0)
    max(table(valid_res)) / length(col) * 100
  })
  df_cons <- data.frame(Position = 1:seq_len, Conservation = cons_score)
  
  # Top Panel: Identity Track
  p_top <- ggplot(df_cons, aes(x = Position, y = Conservation)) +
    geom_bar(stat = "identity", fill = "navy", width = 1) +
    theme_classic(base_size = 10) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
    labs(title = paste0("Graphical Multiple Sequence Alignment Profile: ", gene),
         y = "Identity %", x = NULL) +
    theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())
  
  # Bottom Panel: Alignment Tile Plot
  p_bottom <- ggplot(df_aln, aes(x = Position, y = Species, fill = Residue)) +
    geom_tile(color = "grey90", linewidth = 0.05) +
    scale_fill_manual(values = aa_colors, na.value = "grey80") +
    scale_x_continuous(expand = c(0, 0)) +
    theme_minimal(base_size = 10) +
    labs(x = "Amino Acid Position", y = NULL) +
    theme(
      legend.position = "bottom",
      legend.title = element_blank(),
      panel.grid = element_blank(),
      axis.text.y = element_text(face = "bold", size = 8)
    )
  
  # Export High-Res Plot
  plot_file <- file.path(RES_PLOTS, paste0(tolower(gene), "_visual_msa_alignment_plot.png"))
  png(plot_file, width = 11, height = 4.5, units = "in", res = 300)
  gridExtra::grid.arrange(p_top, p_bottom, heights = c(1, 2.2))
  dev.off()
  
  message("[SUCCESS] Saved graphical MSA plot to: ", plot_file)
}
