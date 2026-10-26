source("config.R")

required_pkgs <- c("bio3d")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    install.packages(pkg, repos = "https://cloud.r-project.org")
  }
}

suppressPackageStartupMessages(library(bio3d))

pdb_in  <- file.path(DATA_PROC, "3cki.pdb")
pdb_out <- file.path(DATA_PROC, "timp3_receptor_clean.pdb")

if (!file.exists(pdb_in)) {
  message("Downloading 3CKI structure...")
  get.pdb("3cki", path = DATA_PROC, split = FALSE, overwrite = TRUE)
}

message("1. Reading PDB structure 3CKI...")
pdb <- read.pdb(pdb_in)

message("2. Extracting TIMP3 (Chain B protein atoms)...")
# Select Chain B protein atoms (excludes waters and heteroatoms/substrates)
timp3_inds <- atom.select(pdb, chain = "B", string = "protein")
timp3_pdb  <- trim.pdb(pdb, timp3_inds)

write.pdb(timp3_pdb, file = pdb_out)
message("[SUCCESS] Saved clean TIMP3 receptor structure to: ", pdb_out)

# 3. Compute Docking Grid Box Center from Conserved Binding Residues
cons_csv <- file.path(RES_TABLES, "timp3_3d_conserved_mapping.csv")

if (file.exists(cons_csv)) {
  map_df <- read.csv(cons_csv)
  
  # Filter coordinates for 100% evolutionarily conserved residues
  cons_atoms <- timp3_pdb$atom[timp3_pdb$atom$resno %in% map_df$PDB_Residue_Number, ]
  
  center_x <- mean(cons_atoms$x, na.rm = TRUE)
  center_y <- mean(cons_atoms$y, na.rm = TRUE)
  center_z <- mean(cons_atoms$z, na.rm = TRUE)
  
  cat("\n==================================================\n")
  cat(" RECOMMENDED AUTODOCK VINA GRID BOX PARAMETERS\n")
  cat("==================================================\n")
  cat(sprintf(" center_x = %.3f\n", center_x))
  cat(sprintf(" center_y = %.3f\n", center_y))
  cat(sprintf(" center_z = %.3f\n", center_z))
  cat(" size_x   = 22.0\n size_y   = 22.0\n size_z   = 22.0\n")
  cat("==================================================\n\n")
}
