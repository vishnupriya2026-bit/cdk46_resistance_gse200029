res <- read.csv("results/tables/gse200029_paired_degs_all.csv")
target <- read.csv("results/tables/target_5gene_results.csv")

cat("\n=========================================\n")
cat("   DIFFERENTIAL EXPRESSION SUMMARY      \n")
cat("=========================================\n")
print(table(res$Expression_Status))

cat("\n=========================================\n")
cat("   5-GENE HYPOTHESIS PANEL PERFORMANCE  \n")
cat("=========================================\n")
print(target[, c("GeneSymbol", "log2FoldChange", "padj", "Expression_Status")])

cat("\n=========================================\n")
cat("   TOP 10 UPREGULATED DEGS IN RESISTANCE \n")
cat("=========================================\n")
top_up <- head(res[order(res$padj), c("GeneSymbol", "log2FoldChange", "padj")], 10)
print(top_up)
