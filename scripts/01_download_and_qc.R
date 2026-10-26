source("config.R")
library(GEOquery)
library(dplyr)
library(stringr)
library(data.table)

gse <- getGEO(GEO_ID, GSEMatrix = TRUE, destdir = DATA_RAW)[[1]]
pheno <- pData(gse)

cleaned_pheno <- pheno %>%
  select(geo_accession, title) %>%
  mutate(
    group = case_when(
      str_detect(title, "Parental.*treated with vehicle") ~ "Parental_Vehicle",
      str_detect(title, "resistant.*treated with vehicle") ~ "Resistant_Vehicle",
      str_detect(title, "resistant.*treated with 4-OHT") & !str_detect(title, "erdafitinib") ~ "Resistant_4OHT",
      str_detect(title, "resistant.*treated with erdafitinib \\+") ~ "Resistant_Combo",
      str_detect(title, "resistant.*treated with erdafitinib") ~ "Resistant_Erdafitinib",
      TRUE ~ "Other"
    )
  )

unpack_dir <- file.path(DATA_RAW, "unpacked")
extracted_files <- list.files(unpack_dir, full.names = TRUE)
extracted_files <- extracted_files[!grepl("GPL|soft|annot", extracted_files, ignore.case = TRUE)]

count_list <- list()
for (f in extracted_files) {
  gsm_id <- str_extract(basename(f), "GSM[0-9]+")
  dt <- data.table::fread(f, header = "auto")
  
  # Select gene ID (col 1) and actual read counts (last column)
  gene_col <- names(dt)[1]
  count_col <- names(dt)[ncol(dt)]
  
  sub_dt <- dt[, c(gene_col, count_col), with = FALSE]
  colnames(sub_dt) <- c("Gene", gsm_id)
  sub_dt[[gsm_id]] <- suppressWarnings(as.numeric(sub_dt[[gsm_id]]))
  sub_dt <- sub_dt[!is.na(sub_dt[[gsm_id]]) & !is.na(Gene) & Gene != "", ]
  count_list[[gsm_id]] <- unique(sub_dt, by = "Gene")
}

merged_dt <- Reduce(function(x, y) merge(x, y, by = "Gene", all = FALSE), count_list)
gene_names <- merged_dt$Gene

count_matrix <- as.matrix(merged_dt[, -1, with = FALSE])
rownames(count_matrix) <- gene_names
storage.mode(count_matrix) <- "numeric"

valid_samples <- intersect(colnames(count_matrix), cleaned_pheno$geo_accession)
count_matrix_clean <- count_matrix[, valid_samples, drop = FALSE]
cleaned_pheno <- cleaned_pheno %>% filter(geo_accession %in% valid_samples)

saveRDS(count_matrix_clean, file.path(DATA_PROC, "gse200029_expr.rds"))
write.csv(cleaned_pheno, file.path(DATA_PROC, "gse200029_metadata.csv"), row.names = FALSE)

message("[SUCCESS] Count matrix created.")
message("Samples: ", ncol(count_matrix_clean), " | Genes: ", nrow(count_matrix_clean))
print(head(count_matrix_clean[, 1:min(3, ncol(count_matrix_clean))]))
