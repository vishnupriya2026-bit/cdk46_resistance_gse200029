source("config.R")

suppressPackageStartupMessages({
  library(org.Hs.eg.db)
  library(AnnotationDbi)
  library(dplyr)
  library(ggplot2)
})

message("Loading DEG results and expression universe for domain enrichment...")
res_df    <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))
expr_data <- readRDS(file.path(DATA_PROC, "gse200029_expr.rds"))

# Extract all measured background genes and DEG list
clean_ensembl <- gsub("\\..*", "", rownames(expr_data))
bg_symbols    <- suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = clean_ensembl, column = "SYMBOL", keytype = "ENSEMBL", multiVals = "first"))
bg_symbols    <- na.omit(unique(bg_symbols))

deg_symbols <- res_df %>%
  dplyr::filter(padj < 0.05 & abs(log2FoldChange) >= 1.0) %>%
  dplyr::pull(GeneSymbol) %>%
  unique()

# Map HGNC Symbols to Entrez IDs
deg_entrez <- na.omit(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = deg_symbols, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))
bg_entrez  <- na.omit(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = bg_symbols, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))

message("Mapped ", length(deg_entrez), " DEGs out of ", length(bg_entrez), " background genes to Entrez IDs.")
message("Retrieving Molecular Function / Domain annotations...")

go_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys = bg_entrez, columns = c("GOALL", "ONTOLOGYALL"), keytype = "ENTREZID")
) %>% dplyr::filter(ONTOLOGYALL == "MF" & !is.na(GOALL))

# Hypergeometric ORA Calculation
N <- length(unique(bg_entrez))          # Total universe
n <- length(unique(deg_entrez))         # DEGs in universe

term_counts_bg  <- go_map %>% dplyr::group_by(GOALL) %>% dplyr::summarise(K = n_distinct(ENTREZID))
term_counts_deg <- go_map %>% dplyr::filter(ENTREZID %in% deg_entrez) %>% dplyr::group_by(GOALL) %>% dplyr::summarise(k = n_distinct(ENTREZID))

ora_df <- dplyr::inner_join(term_counts_deg, term_counts_bg, by = "GOALL") %>%
  dplyr::filter(k >= 5)

# Calculate Hypergeometric p-value using phyper
ora_df$pvalue <- phyper(ora_df$k - 1, ora_df$K, N - ora_df$K, n, lower.tail = FALSE)
ora_df$padj   <- p.adjust(ora_df$pvalue, method = "BH")
ora_df        <- ora_df %>% dplyr::arrange(padj)

# Retrieve GO Term Descriptions
go_terms <- suppressMessages(
  AnnotationDbi::select(GO.db::GO.db, keys = ora_df$GOALL, columns = "TERM", keytype = "GOID")
)
ora_df <- dplyr::left_join(ora_df, go_terms, by = c("GOALL" = "GOID"))

# Save enrichment results table
write.csv(ora_df, file.path(RES_TABLES, "deg_conserved_protein_domains.csv"), row.names = FALSE)

# Generate Dotplot for Top 20 Terms
top_20 <- ora_df %>% head(20)
top_20$TERM <- factor(top_20$TERM, levels = rev(top_20$TERM))

p_domain <- ggplot(top_20, aes(x = k/n, y = TERM, size = k, color = -log10(padj))) +
  geom_point() +
  scale_color_gradient(low = "blue", high = "red") +
  theme_classic(base_size = 11) +
  labs(
    title = "Enriched Conserved Domains & Functional Motifs (3,456 DEGs)",
    subtitle = "Hypergeometric Over-Representation Analysis (Molecular Function / Domains)",
    x = "Gene Ratio",
    y = "Functional Domain / GO Term",
    size = "Count",
    color = "-log10(p.adj)"
  )

ggsave(file.path(RES_PLOTS, "deg_conserved_domain_enrichment.png"), plot = p_domain, width = 9, height = 7, dpi = 300)

message("[SUCCESS] Saved enrichment table to results/tables/deg_conserved_protein_domains.csv and plot to results/plots/deg_conserved_domain_enrichment.png")
