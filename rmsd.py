import numpy as np
import os
from Bio import PDB
from Bio.PDB import Superimposer
from Bio.PDB.MMCIFParser import MMCIFParser

def calculate_rmsd(coords1, coords2):
    diff = coords1 - coords2
    sq_diff = diff**2
    sum_sq_diff = np.sum(sq_diff, axis=1)
    dist_sq = np.sum(sum_sq_diff)
    n = coords1.shape[0]
    rmsd = np.sqrt(dist_sq / n)
    return rmsd

def get_backbone_atoms(chain):
    atoms = []
    for residue in chain:
        if PDB.is_aa(residue, standard=True):
            try:
                atoms.append(residue['N'])
                atoms.append(residue['CA'])
                atoms.append(residue['C'])
            except KeyError:
                continue
    return atoms
script_dir = os.path.dirname(os.path.abspath(__file__))

pdb_parser = PDB.PDBParser(QUIET=True)
cif_parser = MMCIFParser(QUIET=True)
ref_structure = pdb_parser.get_structure("Reference", os.path.join(script_dir, "7RN1.pdb"))
ref_chain = ref_structure[0]['A']
ref_atoms = get_backbone_atoms(ref_chain)
model_files = ["fold_bioinf_model_0.cif", "fold_bioinf_model_1.cif", "fold_bioinf_model_2.cif", "fold_bioinf_model_3.cif", "fold_bioinf_model_4.cif"]
model_files = [os.path.join(script_dir, f) for f in model_files]
results = {}
print(f"{'Model':<15} | {'RMSD (Manual)':<15}")
print("-" * 35)

for model_file in model_files:
    model_struct = cif_parser.get_structure(model_file, model_file)
    model_chain = list(model_struct.get_chains())[0]
    model_atoms = get_backbone_atoms(model_chain)
    limit = min(len(ref_atoms), len(model_atoms))
    ref_atoms_subset = ref_atoms[:limit]
    model_atoms_subset = model_atoms[:limit]
    sup = Superimposer()
    sup.set_atoms(ref_atoms_subset, model_atoms_subset)
    sup.apply(model_struct.get_atoms())
    ref_coords = np.array([atom.get_coord() for atom in ref_atoms_subset])
    model_coords = np.array([atom.get_coord() for atom in model_atoms_subset])
    rmsd_val = calculate_rmsd(ref_coords, model_coords)
    results[model_file] = rmsd_val
    print(f"{model_file:<15} | {rmsd_val:.4f}")
best_model = min(results, key=results.get)
worst_model = max(results, key=results.get)
print(f"\nNajlepszy model (min RMSD): {best_model}")
print(f"Najgorszy model (max RMSD): {worst_model}")