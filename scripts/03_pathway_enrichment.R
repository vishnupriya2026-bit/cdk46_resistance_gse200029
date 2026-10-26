source("config.R")
library(org.Hs.eg.db)
library(GO.db)
library(dplyr)
library(ggplot2)

res_df <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))

up_genes  <- res_df %>% filter(Expression_Status == "Up in Resistance") %>% pull(GeneSymbol)
all_genes <- res_df$GeneSymbol

message("Mapping ", length(up_genes), " DEGs and ", length(all_genes), " background genes to Entrez IDs...")

entrez_up  <- na.omit(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = up_genes, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))
entrez_all <- na.omit(suppressMessages(AnnotationDbi::mapIds(org.Hs.eg.db, keys = all_genes, column = "ENTREZID", keytype = "SYMBOL", multiVals = "first")))

message("Fetching GO Biological Process mappings...")
go_bp_map <- suppressMessages(
  AnnotationDbi::select(org.Hs.eg.db, keys = unique(entrez_all), columns = c("GOALL", "ONTOLOGYALL"), keytype = "ENTREZID")
)
go_bp_map <- go_bp_map %>% filter(ONTOLOGYALL == "BP", !is.na(GOALL))

universe_entrez <- unique(go_bp_map$ENTREZID)
study_entrez    <- intersect(unique(entrez_up), universe_entrez)

N <- length(universe_entrez)
M <- length(study_entrez)

message("Calculating Hypergeometric p-values across GO BP terms...")
go_counts <- go_bp_map %>%
  group_by(GOALL) %>%
  summarise(
    Universe_Count = n_distinct(ENTREZID),
    Study_Count    = n_distinct(ENTREZID[ENTREZID %in% study_entrez]),
    .groups = 'drop'
  ) %>%
  filter(Study_Count >= 3)

term_map <- suppressMessages(
  AnnotationDbi::select(GO.db, keys = go_counts$GOALL, columns = "TERM", keytype = "GOID")
) %>% distinct(GOID, .keep_all = TRUE)

ora_results <- go_counts %>%
  left_join(term_map, by = c("GOALL" = "GOID")) %>%
  rename(Term = TERM) %>%
  mutate(
    pvalue = phyper(Study_Count - 1, Universe_Count, N - Universe_Count, M, lower.tail = FALSE),
    GeneRatio = paste0(Study_Count, "/", M),
    BgRatio = paste0(Universe_Count, "/", N),
    FoldEnrichment = (Study_Count / M) / (Universe_Count / N),
    padj = p.adjust(pvalue, method = "BH")
  ) %>%
  filter(!is.na(Term)) %>%
  arrange(padj)

write.csv(ora_results, file.path(RES_TABLES, "go_bp_enrichment_upregulated.csv"), row.names = FALSE)

top_plot_df <- head(ora_results, 15) %>%
  mutate(Term = factor(Term, levels = rev(Term)))

p_dot <- ggplot(top_plot_df, aes(x = FoldEnrichment, y = Term, size = Study_Count, color = -log10(padj))) +
  geom_point(alpha = 0.8) +
  scale_color_gradient(low = "blue", high = "red") +
  theme_bw() +
  labs(
    title = "GO Biological Processes Enriched in Resistance",
    x = "Fold Enrichment",
    y = "Biological Process",
    color = "-log10(adj P-value)",
    size = "Gene Count"
  )

ggsave(file.path(RES_PLOTS, "go_enrichment_dotplot.png"), plot = p_dot, width = 9, height = 7)

cat("\n=========================================\n")
cat("   TOP 10 ENRICHED GO BIOLOGICAL PROCESSES \n")
cat("=========================================\n")
print(head(ora_results[, c("GOALL", "Term", "GeneRatio", "FoldEnrichment", "padj")], 10))

message("\n[SUCCESS] Pathway enrichment complete!")
