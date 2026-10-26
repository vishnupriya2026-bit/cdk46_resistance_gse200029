#!/bin/bash
set -e

echo "1. Converting TIMP3 receptor to PDBQT format..."
obabel data/processed/timp3_receptor_clean.pdb -O data/processed/timp3_receptor.pdbqt -xr -vh

mkdir -p data/processed/ligands

echo "2. Downloading candidate ligands from PubChem..."
# Batimastat (CID 5362422) and Marimastat (CID 119031)
curl -k -s "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5362422/record/SDF?record_type=3d" -o data/processed/ligands/batimastat.sdf
curl -k -s "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/119031/record/SDF?record_type=3d" -o data/processed/ligands/marimastat.sdf

echo "3. Converting ligands to PDBQT format with 3D protonation..."
for sdf in data/processed/ligands/*.sdf; do
    base=$(basename "$sdf" .sdf)
    obabel "$sdf" -O "data/processed/ligands/${base}.pdbqt" --gen3d -p 7.4
    echo "[SUCCESS] Prepared ligand: ${base}.pdbqt"
done

echo "4. Writing AutoDock Vina configuration file..."
cat << 'CONF' > data/processed/vina_timp3_config.txt
receptor = data/processed/timp3_receptor.pdbqt

center_x = -20.857
center_y = 24.593
center_z = -13.394

size_x = 22.0
size_y = 22.0
size_z = 22.0

energy_range = 3
exhaustiveness = 16
num_modes = 9
CONF

echo "[SUCCESS] Vina configuration saved to data/processed/vina_timp3_config.txt"
