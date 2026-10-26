source("config.R")
library(dplyr)
library(stringr)

ora_df <- read.csv(file.path(RES_TABLES, "go_bp_enrichment_upregulated.csv"))

# Domain 1: Cell Cycle & Proliferation
cell_cycle_terms <- ora_df %>%
  filter(str_detect(tolower(Term), "cell cycle|mitot|chromosome segregation|dna replication|e2f"))

# Domain 2: Lipid & Fatty Acid Metabolism
lipid_terms <- ora_df %>%
  filter(str_detect(tolower(Term), "lipid|fatty acid|lipoprotein|monocarboxylate|triglyceride"))

# Domain 3: ECM & Cell Motility
ecm_terms <- ora_df %>%
  filter(str_detect(tolower(Term), "extracellular matrix|cell adhesion|migration|motility|integrin"))

cat("\n===================================================\n")
cat("   1. CELL CYCLE & PROLIFERATION PATHWAYS (E2F/CCNE1) \n")
cat("===================================================\n")
print(head(cell_cycle_terms[, c("GOALL", "Term", "GeneRatio", "FoldEnrichment", "padj")], 5))

cat("\n===================================================\n")
cat("   2. LIPID & FATTY ACID METABOLIC PATHWAYS (CD36)  \n")
cat("===================================================\n")
print(head(lipid_terms[, c("GOALL", "Term", "GeneRatio", "FoldEnrichment", "padj")], 5))

cat("\n===================================================\n")
cat("   3. ECM & CELL ADHESION/MIGRATION PATHWAYS        \n")
cat("===================================================\n")
print(head(ecm_terms[, c("GOALL", "Term", "GeneRatio", "FoldEnrichment", "padj")], 5))

# Save targeted pathway subsets
write.csv(cell_cycle_terms, file.path(RES_TABLES, "go_cell_cycle_terms.csv"), row.names = FALSE)
write.csv(lipid_terms, file.path(RES_TABLES, "go_lipid_metabolism_terms.csv"), row.names = FALSE)
write.csv(ecm_terms, file.path(RES_TABLES, "go_ecm_migration_terms.csv"), row.names = FALSE)

message("\n[SUCCESS] Sub-cluster tables generated in results/tables/")
