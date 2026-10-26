import os
import ssl
import urllib.request
from meeko import MoleculePreparation, PDBQTWriterLegacy, Polymer
from rdkit import Chem
from rdkit.Chem import AllChem

# Bypass SSL inspection for PubChem ligand retrieval under institutional firewall
ctx = ssl.create_default_context()
ctx.check_hostname = False
ctx.verify_mode = ssl.CERT_NONE

rec_pdb = "data/processed/timp3_receptor_clean.pdb"
rec_pdbqt = "data/processed/timp3_receptor.pdbqt"

print("1. Preparing TIMP3 Receptor PDBQT using Meeko...")
try:
    polymer = Polymer.from_pdb_file(rec_pdb)
    pdbqt_rec_str = polymer.write_pdbqt_string()
    with open(rec_pdbqt, "w") as f:
        f.write(pdbqt_rec_str)
    print(f"[SUCCESS] Saved clean receptor: {rec_pdbqt}")
except Exception as e:
    print(f"Fallback to Meeko CLI for receptor preparation: {e}")
    os.system(f"/home/priya_26phd0306/miniconda/envs/docking/bin/mk_prepare_receptor.py -i {rec_pdb} -o {rec_pdbqt}")

os.makedirs("data/processed/ligands", exist_ok=True)

ligands = {
    "batimastat": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/5362422/record/SDF?record_type=3d",
    "marimastat": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/119031/record/SDF?record_type=3d"
}

print("2. Downloading and preparing candidate ligands...")
for name, url in ligands.items():
    sdf_file = f"data/processed/ligands/{name}.sdf"
    pdbqt_file = f"data/processed/ligands/{name}.pdbqt"
    
    req = urllib.request.Request(url, headers={'User-Agent': 'Mozilla/5.0'})
    with urllib.request.urlopen(req, context=ctx) as response, open(sdf_file, 'wb') as out_file:
        out_file.write(response.read())
    
    suppl = Chem.SDMolSupplier(sdf_file)
    mol = next(suppl)
    mol = Chem.AddHs(mol, addCoords=True)
    AllChem.MMFFOptimizeMolecule(mol)
    
    preparator = MoleculePreparation()
    mol_setups = preparator.prepare(mol)
    for setup in mol_setups:
        pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
        if is_ok:
            with open(pdbqt_file, "w") as f:
                f.write(pdbqt_string)
            print(f"[SUCCESS] Prepared ligand PDBQT: {pdbqt_file}")
            break

config_text = """receptor = data/processed/timp3_receptor.pdbqt

center_x = -20.857
center_y = 24.593
center_z = -13.394

size_x = 22.0
size_y = 22.0
size_z = 22.0

energy_range = 3
exhaustiveness = 16
num_modes = 9
"""

with open("data/processed/vina_timp3_config.txt", "w") as f:
    f.write(config_text)
print("[SUCCESS] Vina config saved to data/processed/vina_timp3_config.txt")
