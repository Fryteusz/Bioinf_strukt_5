import math
import os
from Bio import PDB
HEAVY_BONDS = {
    'ALA': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('OXT', 'C')],
    'ARG': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD'), ('CD', 'NE'), ('NE', 'CZ'), ('CZ', 'NH1'), ('CZ', 'NH2'), ('OXT', 'C')],
    'ASN': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'OD1'), ('CG', 'ND2'), ('OXT', 'C')],
    'ASP': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'OD1'), ('CG', 'OD2'), ('OXT', 'C')],
    'CYS': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'SG'), ('OXT', 'C')],
    'GLN': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD'), ('CD', 'OE1'), ('CD', 'NE2'), ('OXT', 'C')],
    'GLU': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD'), ('CD', 'OE1'), ('CD', 'OE2'), ('OXT', 'C')],
    'GLY': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('OXT', 'C')],
    'HIS': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'ND1'), ('CG', 'CD2'), ('ND1', 'CE1'), ('CD2', 'NE2'), ('CE1', 'NE2'), ('OXT', 'C')],
    'ILE': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG1'), ('CB', 'CG2'), ('CG1', 'CD1'), ('OXT', 'C')],
    'LEU': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD1'), ('CG', 'CD2'), ('OXT', 'C')],
    'LYS': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD'), ('CD', 'CE'), ('CE', 'NZ'), ('OXT', 'C')],
    'MET': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'SD'), ('SD', 'CE'), ('OXT', 'C')],
    'PHE': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD1'), ('CG', 'CD2'), ('CD1', 'CE1'), ('CD2', 'CE2'), ('CE1', 'CZ'), ('CE2', 'CZ'), ('OXT', 'C')],
    'PRO': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD'), ('CD', 'N'), ('OXT', 'C')],
    'SER': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'OG'), ('OXT', 'C')],
    'THR': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'OG1'), ('CB', 'CG2'), ('OXT', 'C')],
    'TRP': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD1'), ('CG', 'CD2'), ('CD1', 'NE1'), ('CD2', 'CE2'), ('NE1', 'CE2'), ('CD2', 'CE3'), ('CE3', 'CZ3'), ('CZ3', 'CH2'), ('CH2', 'CZ2'), ('CZ2', 'CE2'), ('OXT', 'C')],
    'TYR': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG'), ('CG', 'CD1'), ('CG', 'CD2'), ('CD1', 'CE1'), ('CD2', 'CE2'), ('CE1', 'CZ'), ('CE2', 'CZ'), ('CZ', 'OH'), ('OXT', 'C')],
    'VAL': [('N', 'CA'), ('CA', 'C'), ('C', 'O'), ('CA', 'CB'), ('CB', 'CG1'), ('CB', 'CG2'), ('OXT', 'C')]
}
ACCEPTORS = {'O', 'OXT', 'OD1', 'OD2', 'OE1', 'OE2', 'OG', 'OG1', 'OH', 'SD', 'SG', 'ND1', 'NE2'}
DONOR_HEAVIES = {'N', 'ND1', 'ND2', 'NE', 'NE1', 'NE2', 'NH1', 'NH2', 'NZ', 'OG', 'OG1', 'OH', 'SG'}
AROMATICS = {'PHE', 'TYR', 'TRP', 'HIS'}
POS_RESIDUES = {'ARG', 'LYS', 'HIS'}
NEG_RESIDUES = {'ASP', 'GLU'}
POS_ATOMS = {'NZ', 'NH1', 'NH2', 'ND1', 'NE2'} 
NEG_ATOMS = {'OD1', 'OD2', 'OE1', 'OE2', 'OXT'}

RADIUS = {
    'H_POLAR': 1.10,     
    'H_DEF': 1.17,      
    'H_AROM': 1.00,       
    'C_DEFAULT': 1.70,
    'N_DEFAULT': 1.55,
    'O_DEFAULT': 1.52,
    'S_DEFAULT': 1.80
}

def build_top_map(bond_dict):
    exclusions = {}
    for res, bonds in bond_dict.items():
        adj = {}
        for a1, a2 in bonds:
            adj.setdefault(a1, []).append(a2)
            adj.setdefault(a2, []).append(a1)
        pairs = set()
        for a1, a2 in bonds: pairs.add(tuple(sorted((a1, a2))))
        for c, nbrs in adj.items():
            for i in range(len(nbrs)):
                for j in range(i+1, len(nbrs)):
                    pairs.add(tuple(sorted((nbrs[i], nbrs[j]))))
        for n1 in adj:
            for n2 in adj[n1]:
                for n3 in adj[n2]:
                    if n3 == n1: continue
                    for n4 in adj[n3]:
                        if n4 == n2: continue
                        pairs.add(tuple(sorted((n1, n4))))
        exclusions[res] = pairs
    return exclusions

TOP_MAP = build_top_map(HEAVY_BONDS)

def is_charged_atom(atom_data):
    name = atom_data['name']
    if name in POS_ATOMS or name in NEG_ATOMS:
        return True
    if atom_data['element'] == 'H':
        parent = atom_data.get('parent_heavy')
        if parent and (parent in POS_ATOMS or parent in NEG_ATOMS):
            return True
    return False

def clashscore(pdb_filename):
    parser = PDB.PDBParser(QUIET=True)
    try:
        structure = parser.get_structure('struct', pdb_filename)
    except IOError: return

    atoms = []
    residues = {}
    
    for atom in structure.get_atoms():
        if atom.get_parent().get_resname() == 'HOH': continue
        res = atom.get_parent()
        res_key = (res.get_parent().id, res.get_id()[1], res.get_resname())
        elem = atom.element
        if not elem and atom.get_name().startswith('H'): elem = 'H'
        
        atom_data = {
            'obj': atom,
            'coords': atom.get_coord(),
            'radius': 1.50,
            'element': elem,
            'name': atom.get_name().strip(),
            'res_key': res_key,
            'parent_heavy': None
        }
        atoms.append(atom_data)
        if res_key not in residues: residues[res_key] = []
        residues[res_key].append(atom_data)
#Wodory
    for res_key, atom_list in residues.items():
        hydrogens = [a for a in atom_list if a['element'] == 'H']
        heavies = [a for a in atom_list if a['element'] != 'H']
        for h in hydrogens:
            best_heavy = None
            min_dist = 99.9 
            for heavy in heavies:
                dist = math.sqrt(sum((h['coords'] - heavy['coords'])**2))
                if dist < 1.3 and dist < min_dist:
                    min_dist = dist
                    best_heavy = heavy
            if best_heavy:
                h['parent_heavy'] = best_heavy['name']
                if best_heavy['element'] in ['N', 'O', 'S']:
                    h['is_polar'] = True
                else:
                    h['is_polar'] = False
            else:
                 h['parent_heavy'] = 'UNKNOWN'
#Przypisywanie promieni
    for atom in atoms:
        elem = atom['element']
        name = atom['name']
        res_name = atom['res_key'][2]
        if elem == 'H':
            if atom.get('is_polar', False):
                atom['radius'] = RADIUS['H_POLAR']
            elif name in ['HA', '2HA', 'HA2', 'HA3', '1HA']:
                atom['radius'] = RADIUS['H_POLAR']
            else:
                if res_name in AROMATICS:
                    atom['radius'] = RADIUS['H_AROM']
                else:
                    atom['radius'] = RADIUS['H_DEF']
        elif elem == 'C':
            atom['radius'] = RADIUS['C_DEFAULT']
        elif elem == 'N': atom['radius'] = RADIUS['N_DEFAULT']
        elif elem == 'O': atom['radius'] = RADIUS['O_DEFAULT']
        elif elem == 'S': atom['radius'] = RADIUS['S_DEFAULT']
    total = len(atoms)
    found = []
    for i in range(total):
        for j in range(i+1, total):
            a1, a2 = atoms[i], atoms[j]
            if abs(a1['coords'][0]-a2['coords'][0]) > 3.5: continue
            if abs(a1['coords'][1]-a2['coords'][1]) > 3.5: continue
            if abs(a1['coords'][2]-a2['coords'][2]) > 3.5: continue
            dx = a1['coords'][0]-a2['coords'][0]
            dy = a1['coords'][1]-a2['coords'][1]
            dz = a1['coords'][2]-a2['coords'][2]
            dist = math.sqrt(dx**2+dy**2+dz**2)
            if dist < 1.2: continue
        #Relacje 1-2, 1-3, 1-4, bliźniaki
            if a1['res_key'] == a2['res_key']:
                res_name = a1['res_key'][2]
                n1 = a1['parent_heavy'] if a1['element'] == 'H' else a1['name']
                n2 = a2['parent_heavy'] if a2['element'] == 'H' else a2['name']
                if n1 and n2 and res_name in TOP_MAP:
                    if n1 == n2: continue
                    pair = tuple(sorted((n1, n2)))
                    if pair in TOP_MAP[res_name]: continue
          #Szkielet
            if a1['res_key'][0] == a2['res_key'][0] and abs(a1['res_key'][1]-a2['res_key'][1]) == 1:
                backbone_atoms = {'N', 'CA', 'C', 'O', 'HA', '1HA', '2HA'}
                rep1 = a1['parent_heavy'] if a1['element'] == 'H' else a1['name']
                rep2 = a2['parent_heavy'] if a2['element'] == 'H' else a2['name']
                if rep1 in backbone_atoms and rep2 in backbone_atoms:
                    if dist < 3.0: continue 
           #Prolina         
            if a1['res_key'][0] == a2['res_key'][0] and abs(a1['res_key'][1] - a2['res_key'][1]) == 1:
                r1_name, r2_name = a1['res_key'][2], a2['res_key'][2]
                n1, n2 = a1['name'], a2['name']
                ignore_pairs = {('C', 'CD'), ('CA', 'CD')}
                prev_atom, pro_atom = None, None
                if r2_name == 'PRO' and a2['res_key'][1] > a1['res_key'][1]:
                     prev_atom, pro_atom = n1, n2
                elif r1_name == 'PRO' and a1['res_key'][1] > a2['res_key'][1]:
                     prev_atom, pro_atom = n2, n1
                if prev_atom and pro_atom:
                     if (prev_atom, pro_atom) in ignore_pairs: continue
            #Wiązania wodorowe
            is_hbond = False
            if dist > 1.4:
                h, acc = None, None
                if a1['element'] == 'H' and a2['element'] in ['N', 'O', 'S']: h, acc = a1, a2
                elif a2['element'] == 'H' and a1['element'] in ['N', 'O', 'S']: h, acc = a2, a1
                if h and acc['name'] in ACCEPTORS:
                    if h.get('is_polar', False): is_hbond = True
            if is_hbond: continue
            if dist > 2.4 and a1['element'] in ['N', 'O'] and a2['element'] in ['N', 'O']:
                n1, n2 = a1['name'], a2['name']
                is_proxy = False
                if (n1 in DONOR_HEAVIES and n2 in ACCEPTORS) or (n2 in DONOR_HEAVIES and n1 in ACCEPTORS):
                     if dist > 2.2: is_proxy = True
                if is_proxy: continue
          #Mostki solne
            r1_name, r2_name = a1['res_key'][2], a2['res_key'][2]
            if r1_name in (POS_RESIDUES | NEG_RESIDUES) and r2_name in (POS_RESIDUES | NEG_RESIDUES):
                if is_charged_atom(a1) and is_charged_atom(a2):
                    continue
            overlap_raw = (a1['radius'] + a2['radius']) - dist
            if overlap_raw >= 0.4:
                c1, r1, n1, at1 = a1['res_key'][0], a1['res_key'][1], a1['res_key'][2], a1['name']
                c2, r2, n2, at2 = a2['res_key'][0], a2['res_key'][1], a2['res_key'][2], a2['name']
                fmt_str = f"{c1:<2} {r1:<4} {n1:<4} {at1:<4}   {c2:<2} {r2:<4} {n2:<4} {at2:<4} :{overlap_raw:.3f}"
                found.append({
                    'txt': fmt_str,
                    'overlap': overlap_raw
                })
    found.sort(key=lambda x: x['overlap'], reverse=True)
    print("\nZNALEZIONE CLASHE:")
    for c in found:
        print(c['txt'])
    score = (len(found) / total) * 1000 if total else 0
    print("-" * 50)
    print(f"CLASH SCORE: {score:.2f}")
script_dir = os.path.dirname(os.path.abspath(__file__))
clashscore(os.path.join(script_dir, '6ZX4_3_1FH.pdb'))
#clashscore(os.path.join(script_dir, '7RN1.pdb'))