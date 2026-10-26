#!/bin/bash
mkdir -p results/docking

VINA_BIN="/home/priya_26phd0306/miniconda/envs/docking/bin/vina"

echo "=================================================="
echo " RUNNING AUTODOCK VINA DOCKING FOR TIMP3 RECEPTOR "
echo "=================================================="

for ligand in data/processed/ligands/*.pdbqt; do
    name=$(basename "$ligand" .pdbqt)
    echo "Docking ligand: $name ..."
    
    "$VINA_BIN" --config data/processed/vina_timp3_config.txt \
                --ligand "$ligand" \
                --out "results/docking/${name}_docked_poses.pdbqt" \
                --log "results/docking/${name}_vina_log.txt"
         
    best_score=$(grep -m 1 "  1 " "results/docking/${name}_vina_log.txt" | awk '{print $2}')
    echo "[RESULT] $name Top Binding Affinity: $best_score kcal/mol"
done

echo "=================================================="
echo " Docking complete! Log files in results/docking/  "
echo "=================================================="
