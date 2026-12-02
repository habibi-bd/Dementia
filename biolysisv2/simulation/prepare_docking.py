import os
import subprocess
from meeko import MoleculePreparation, PDBQTWriterLegacy
from rdkit import Chem

targets = {
    "CASP6": {"pdb": "3OD5", "lig": "ligands/CASP6_Emricasan.sdf"},
    "NSUN6": {"pdb": "5WY2", "lig": "ligands/NSUN6_Sinefungin.sdf"},
    "SOX9": {"pdb": "4EUW", "lig": "ligands/SOX9_Cardamonin.sdf"},
    "ZAK": {"pdb": "3ZFP", "lig": "ligands/ZAK_Sorafenib.sdf"},
}

os.makedirs("pdbqt_files", exist_ok=True)

for gene, files in targets.items():
    print(f"Preparing files for {gene}...")

    receptor_pdb = f"{files['pdb']}.pdb"
    receptor_pdbqt = f"pdbqt_files/{gene}_receptor.pdbqt"
    ligand_sdf = files["lig"]
    ligand_pdbqt = f"pdbqt_files/{gene}_ligand.pdbqt"

    # 1. Prepare Ligand (Meeko)
    mol = Chem.MolFromMolFile(ligand_sdf, removeHs=False)
    if mol is None:
        print(f"Error reading {ligand_sdf}")
        continue
    preparator = MoleculePreparation()
    mol_setups = preparator.prepare(mol)
    for setup in mol_setups:
        pdbqt_string, is_ok, error_msg = PDBQTWriterLegacy.write_string(setup)
        if is_ok:
            with open(ligand_pdbqt, "w") as f:
                f.write(pdbqt_string)

    # 2. Prepare Receptor (Meeko)
    # This uses the python script that comes with meeko
    subprocess.run(
        f"mk_prepare_receptor.py -i {receptor_pdb} -o {receptor_pdbqt} -p",
        shell=True,
        stdout=subprocess.DEVNULL,
    )

print("✅ All .pdbqt files are ready in the 'pdbqt_files' folder.")
