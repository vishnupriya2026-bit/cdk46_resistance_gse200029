source("config.R")

suppressPackageStartupMessages({
  library(msa)
  library(Biostrings)
  library(rentrez)
})

target_gene <- "CD36"
message("Fetching NCBI protein sequences for ", target_gene, "...")

query_term <- paste0(target_gene, "[Gene] AND (Homo sapiens[Organism] OR Mus musculus[Organism] OR Rattus norvegicus[Organism]) AND refseq[filter]")
search_res <- entrez_search(db = "protein", term = query_term, retmax = 5)

fasta_data <- entrez_fetch(db = "protein", id = search_res$ids[1:3], rettype = "fasta")

fasta_file <- file.path(DATA_PROC, paste0(tolower(target_gene), "_orthologs.fasta"))
writeLines(fasta_data, fasta_file)

seqs <- readAAStringSet(fasta_file)

message("Executing ClustalW Alignment...")
alignment <- msa(seqs, method = "ClustalW")

aln_file <- file.path(RES_TABLES, paste0(tolower(target_gene), "_msa_alignment.txt"))
capture.output(print(alignment, show = "complete"), file = aln_file)

aln_mat <- as.matrix(alignment)
seq_len <- ncol(aln_mat)

is_conserved <- apply(aln_mat, 2, function(col) {
  length(unique(col[col != "-"])) == 1 && !any(col == "-")
})

conserved_positions <- which(is_conserved)

cat("\n=======================================================\n")
cat("   SEQUENCE ALIGNMENT COMPLETE FOR TARGET: ", target_gene, "\n")
cat("=======================================================\n")
cat("Total Alignment Length: ", seq_len, " amino acids\n")
cat("Fully Conserved Positions (100% Identity): ", length(conserved_positions), " / ", seq_len, " (", round(length(conserved_positions)/seq_len * 100, 1), "%)\n")

cons_df <- data.frame(
  Alignment_Position = conserved_positions,
  Conserved_Residue  = aln_mat[1, conserved_positions]
)
write.csv(cons_df, file.path(RES_TABLES, paste0(tolower(target_gene), "_conserved_positions.csv")), row.names = FALSE)

message("\n[SUCCESS] Alignment saved to results/tables/", tolower(target_gene), "_conserved_positions.csv")
