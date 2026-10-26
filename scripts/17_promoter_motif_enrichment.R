source("config.R")

required_pkgs <- c("Biostrings", "rentrez", "dplyr", "ggplot2", "AnnotationDbi", "org.Hs.eg.db")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
}

suppressPackageStartupMessages({
  library(Biostrings)
  library(rentrez)
  library(dplyr)
  library(ggplot2)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

message("1. Loading Top Upregulated Resistance Genes...")
res_df <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))

up_genes <- res_df %>%
  dplyr::filter(padj < 0.05 & log2FoldChange >= 1.0) %>%
  dplyr::arrange(padj) %>%
  head(20) %>%
  dplyr::pull(GeneSymbol)

# Define Position Weight Matrices (PWMs) for key resistance TFs
tf_pwms <- list(
  "E2F1"  = PWM(DNAStringSet(c("TTTCCCGC", "TTTCCGCC", "TTTCCCGC", "TTTGCCGC"))),
  "AP-1"  = PWM(DNAStringSet(c("TGACTCA",  "TGAGTCA",  "TGACTCA",  "TGACTTA"))),
  "FOXM1" = PWM(DNAStringSet(c("TAAACA",   "TAAACA",   "TAAATC",   "TAAACA"))),
  "ESR1"  = PWM(DNAStringSet(c("AGGTCACAGTGACCT", "AGGTCACAGTGACCC"))),
  "MYC"   = PWM(DNAStringSet(c("CACGTG",   "CACGTG",   "CATGCG",   "CACGTG")))
)

results_list <- list()

message("Fetching promoter regions via Entrez IDs and scanning TF motifs...")

for (i in seq_along(up_genes)) {
  gene <- up_genes[i]
  cat(sprintf("[%2d/%2d] Fetching promoter for: %-10s ... ", i, length(up_genes), gene))
  
  entrez_id <- suppressMessages(mapIds(org.Hs.eg.db, keys=gene, column="ENTREZID", keytype="SYMBOL", multiVals="first"))
  if (is.na(entrez_id)) {
    cat("Entrez ID not found.\n")
    next
  }
  
  tryCatch({
    Sys.sleep(0.3) # Rate limit compliance
    g_summary <- entrez_summary(db = "gene", id = entrez_id)
    
    genomic_acc <- g_summary$genomicinfo$chraccver[1]
    chr_start   <- g_summary$genomicinfo$chrstart[1]
    chr_stop    <- g_summary$genomicinfo$chrstop[1]
    
    if (is.null(genomic_acc) || is.na(chr_start)) {
      cat("No genomic coordinates in NCBI summary.\n")
      next
    }
    
    strand <- chr_stop >= chr_start
    if (strand) {
      p_start <- max(1, chr_start - 1000)
      p_stop  <- chr_start + 100
    } else {
      p_start <- max(1, chr_start - 100)
      p_stop  <- chr_start + 1000
    }
    
    Sys.sleep(0.3)
    seq_data <- entrez_fetch(db = "nuccore", id = genomic_acc, rettype = "fasta",
                             seqstart = p_start, seqstop = p_stop)
    lines <- unlist(strsplit(seq_data, "\n"))
    dna_seq <- DNAString(paste(lines[-1], collapse = ""))
    if (!strand) dna_seq <- reverseComplement(dna_seq)
    
    hits_count <- 0
    for (tf in names(tf_pwms)) {
      hits <- countPWM(tf_pwms[[tf]], dna_seq, min.score = "80%")
      hits_count <- hits_count + hits
      results_list[[length(results_list) + 1]] <- data.frame(
        Gene = gene,
        TF = tf,
        Motif_Hits = hits
      )
    }
    cat(sprintf("Done (%d motif hits).\n", hits_count))
  }, error = function(e) {
    cat(paste("Error:", e$message, "\n"))
  })
}

motif_df <- do.call(rbind, results_list)

if (!is.null(motif_df) && nrow(motif_df) > 0) {
  summary_df <- motif_df %>%
    dplyr::group_by(TF) %>%
    dplyr::summarise(
      Total_Hits = sum(Motif_Hits),
      Genes_With_Motif = sum(Motif_Hits > 0),
      Percent_Promoters = round((Genes_With_Motif / n_distinct(Gene)) * 100, 1)
    ) %>%
    dplyr::arrange(desc(Total_Hits))
  
  write.csv(summary_df, file.path(RES_TABLES, "promoter_motif_enrichment_summary.csv"), row.names = FALSE)
  
  p_motif <- ggplot(summary_df, aes(x = reorder(TF, Total_Hits), y = Total_Hits, fill = Percent_Promoters)) +
    geom_bar(stat = "identity", width = 0.7) +
    coord_flip() +
    scale_fill_gradient(low = "#377eb8", high = "#e41a1c") +
    theme_classic(base_size = 11) +
    labs(
      title = "Promoter Motif Enrichment in Upregulated Resistance Genes",
      subtitle = "TFBS frequency across promoter regions (-1000 bp to +100 bp TSS)",
      x = "Transcription Factor Motif",
      y = "Total Binding Motif Hits",
      fill = "% Promoters Hit"
    )
  
  ggsave(file.path(RES_PLOTS, "promoter_motif_enrichment.png"), plot = p_motif, width = 8, height = 5, dpi = 300)
  message("\n[SUCCESS] Promoter motif analysis complete!")
}
