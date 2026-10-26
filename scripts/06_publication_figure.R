source("config.R")

required_pkgs <- c("ggplot2", "dplyr", "patchwork", "stringr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager", repos = "https://cloud.r-project.org")
    BiocManager::install(pkg, update = FALSE, ask = FALSE)
  }
  library(pkg, character.only = TRUE)
}

res_df <- read.csv(file.path(RES_TABLES, "gse200029_paired_degs_all.csv"))
target_df <- read.csv(file.path(RES_TABLES, "target_5gene_results.csv"))

cell_cycle_terms <- read.csv(file.path(RES_TABLES, "go_cell_cycle_terms.csv"))
lipid_terms      <- read.csv(file.path(RES_TABLES, "go_lipid_metabolism_terms.csv"))
ecm_terms        <- read.csv(file.path(RES_TABLES, "go_ecm_migration_terms.csv"))

# Panel A: Volcano Plot
p1 <- ggplot(res_df, aes(x = log2FoldChange, y = -log10(padj + 1e-300), color = Expression_Status)) +
  geom_point(alpha = 0.5, size = 1.2) +
  scale_color_manual(values = c("Up in Resistance" = "#d95f02", "Down in Resistance" = "#7570b3", "Not Significant" = "grey75")) +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", color = "grey40") +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "grey40") +
  theme_classic(base_size = 11) +
  labs(title = "A. Transcriptomic Shifts in Resistance", x = "Log2 Fold Change", y = "-Log10 Adjusted P-Value", color = "Status") +
  theme(legend.position = "bottom")

# Panel B: 5-Gene Target Panel
target_df$GeneSymbol <- factor(target_df$GeneSymbol, levels = c("CCNE1", "E2F1", "CDK2", "HK2", "LDHA"))
p2 <- ggplot(target_df, aes(x = GeneSymbol, y = log2FoldChange, fill = Expression_Status)) +
  geom_col(width = 0.6, color = "black") +
  scale_fill_manual(values = c("Up in Resistance" = "#d95f02", "Not Significant" = "grey60")) +
  geom_hline(yintercept = 0, linetype = "solid") +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
  theme_classic(base_size = 11) +
  labs(title = "B. Hypothesis Panel Log2 Fold Change", x = "Target Gene", y = "Log2 Fold Change", fill = "Status") +
  theme(legend.position = "bottom")

# Panel C: Tripartite Pathway Enrichments
top_pathways <- rbind(
  head(cell_cycle_terms, 3) %>% mutate(Domain = "Cell Cycle / E2F"),
  head(lipid_terms, 3)      %>% mutate(Domain = "Lipid Metabolism"),
  head(ecm_terms, 3)        %>% mutate(Domain = "ECM & Adhesion")
) %>%
  mutate(Term = factor(Term, levels = rev(unique(Term))))

p3 <- ggplot(top_pathways, aes(x = FoldEnrichment, y = Term, fill = Domain)) +
  geom_col(width = 0.7, color = "black") +
  scale_fill_brewer(palette = "Set2") +
  theme_bw(base_size = 11) +
  labs(title = "C. Enriched Resistance Pathways", x = "Fold Enrichment", y = "", fill = "Pathway Domain") +
  theme(legend.position = "bottom")

# Combine Panels into Multi-Panel Figure
composite_plot <- (p1 | p2) / p3 + plot_layout(heights = c(1, 0.8))

ggsave(file.path(RES_PLOTS, "figure_1_cdk46_resistance.png"), plot = composite_plot, width = 12, height = 9, dpi = 300)

message("[SUCCESS] Generated publication composite figure: results/plots/figure_1_cdk46_resistance.png")
