source("config.R")

required_pkgs <- c("bio3d", "dplyr")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages({
  library(bio3d)
  library(dplyr)
})

message("Mapping Conserved Residues to 3D PDB Protein Structures...")

pdb_targets <- list(
  "FGFR2" = list(pdb_id = "3gqi", chain = "A"),
  "CCNE1" = list(pdb_id = "1w98", chain = "A"),
  "TIMP3" = list(pdb_id = "3cki", chain = "B")
)

for (gene in names(pdb_targets)) {
  info <- pdb_targets[[gene]]
  pdb_id <- info$pdb_id
  chain_id <- info$chain
  
  cons_csv <- file.path(RES_TABLES, paste0(tolower(gene), "_conserved_positions.csv"))
  if (!file.exists(cons_csv)) next
  
  cons_df <- read.csv(cons_csv)
  
  tryCatch({
    pdb_file <- get.pdb(pdb_id, path = DATA_PROC, split = FALSE, overwrite = FALSE)
    pdb_obj  <- read.pdb(pdb_file)
    
    ca_atoms  <- pdb_obj$atom[pdb_obj$atom$chain == chain_id & pdb_obj$atom$elety == "CA", ]
    res_nums  <- unique(ca_atoms$resno)
    
    mapped_positions <- intersect(cons_df$Alignment_Position, res_nums)
    
    if (length(mapped_positions) == 0) next
    
    mapped_df <- data.frame(
      Gene = gene,
      PDB_ID = toupper(pdb_id),
      Chain = chain_id,
      PDB_Residue_Number = mapped_positions
    )
    
    write.csv(mapped_df, file.path(RES_TABLES, paste0(tolower(gene), "_3d_conserved_mapping.csv")), row.names = FALSE)
    
    pml_file <- file.path(RES_PLOTS, paste0(tolower(gene), "_3d_structure_visualization.pml"))
    png_out  <- file.path(RES_PLOTS, paste0(tolower(gene), "_3d_structure_render.png"))
    
    pml_lines <- c(
      paste0("load ", pdb_file),
      "hide everything",
      "show cartoon",
      "color gray80, all",
      paste0("select conserved_residues, chain ", chain_id, " and resi ", paste(mapped_positions, collapse = "+")),
      "color red, conserved_residues",
      "show spheres, conserved_residues",
      "set sphere_scale, 0.4",
      "bg_color white",
      "ray 1200, 900",
      paste0("png ", png_out)
    )
    writeLines(pml_lines, pml_file)
    message("[SUCCESS] Generated PyMOL script with image export for: ", gene)
  }, error = function(e) {
    message("Error mapping ", gene, ": ", e$message)
  })
}
