import numpy as np
import os

class FragmentData:
    def __init__(self, name, anchor_idx, replace_vector_idx, atom_types, atom_points, level="Standard", comment=""):
        self.name = name
        self.anchor_idx = anchor_idx
        self.replace_vector_idx = replace_vector_idx
        self.level = level
        self.comment = comment
        
        self.atom_types = np.array(atom_types, dtype=int)
        self.atom_points = np.array(atom_points, dtype=float)
        
        # Center the fragment so that the anchor atom (C) is at (0, 0, 0).

        anchor_coords = self.atom_points[self.anchor_idx].copy()
        self.atom_points -= anchor_coords

class DB_dict:
    def __init__(self, name, dict, path=""):
        self.name = name
        self.dict = dict
        self.path = path

from modules.class_mol_data import SYMBOL_TO_Z

def parse_obd_file(file_path):
    """
    Read an *.obd database file that may contain multiple fragments in key-value-XYZ format.
    """
    frag_dict = {}
    if not os.path.exists(file_path):
        return frag_dict

    with open(file_path, 'r', encoding='cp1252') as f:
        lines = [line.strip() for line in f if line.strip() and not line.strip().startswith('#')]

    i = 0
    n_lines = len(lines)
    
    while i < n_lines:
        line = lines[i]
        
        # Find the start of a new fragment (for example, n_atom=...).
        if line.startswith("n_atom="):
            try:
                n_atom = int(line.split("=")[1])
                i += 1
                
                # Temporary variables for the block.
                frag_data = {
                    "name": "Unknown",
                    "anchor_idx": 0,
                    "replace_vector_idx": 1,
                    "level": "Ideal",
                    "comment": ""
                }
                
                # 1. Read the five parameter lines.
                param_count = 0
                while i < n_lines and param_count < 5:
                    param_line = lines[i]
                    # Stop if coordinate data has already started here (for example, a letter followed by a number).
                    if "=" not in param_line:
                        break
                        
                    key, val = param_line.split("=", 1)
                    key = key.strip()
                    val = val.strip().strip("'").strip('"') # Remove quotation marks.
                    
                    if key in ["anchor_idx", "replace_vector_idx"]:
                        frag_data[key] = int(val)
                    else:
                        frag_data[key] = val
                        
                    i += 1
                    param_count += 1
                
                # 2. Read the XYZ coordinate block (exactly n_atom lines).
                atom_types = []
                atom_points = []
                
                for _ in range(n_atom):
                    if i >= n_lines:
                        break
                    parts = lines[i].split()
                    if len(parts) >= 4:
                        symb = parts[0]
                        coords = [float(parts[1]), float(parts[2]), float(parts[3])]
                        
                        # Convert the symbol to an atomic number.
                        z_val = SYMBOL_TO_Z.get(symb, 6) # Fallback Carbon
                        atom_types.append(z_val)
                        atom_points.append(coords)
                    i += 1
                
                # Create a fragment object and store it in the dictionary.
                f_name = frag_data["name"]
                frag_dict[f_name] = FragmentData(
                    name=f_name,
                    anchor_idx=frag_data["anchor_idx"],
                    replace_vector_idx=frag_data["replace_vector_idx"],
                    atom_types=atom_types,
                    atom_points=atom_points,
                    level=frag_data["level"],
                    comment=frag_data["comment"]
                )
                
            except Exception as e:
                print(f"Error while parsing a fragment block at line {i}: {e}")
                i += 1
        else:
            i += 1
            
    return frag_dict

def initialize_fragment_database():
    fragment_dict = {}
     # --- Carboxylic Acid (-COOH) ---
    cooh_types = [6, 8, 8, 1, 1]
    cooh_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: C (anchor)
        [ 1.35228908,  0.00000000,  0.00000000],  # 1: O (=O)
        [-0.62862785,  1.02222167,  0.00000000],  # 2: O (-OH)
        [ 1.76849647,  0.89518943,  0.00000000],  # 3: H (-OH)
        [-0.34465098, -1.03251682, -0.00000000]   # 4: H (replacement H)
    ]
    fragment_dict["Carboxylic Acid (-COOH)"] = FragmentData(
        name="COOH", 
        anchor_idx=0, 
        replace_vector_idx=4, 
        atom_types=cooh_types, 
        atom_points=cooh_points,
        level='PM7',
        comment="carbocylic acid group"
    )
    # --- Aldehyde (-CHO) ---
    cho_types = [6, 8, 1, 1]
    cho_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: C (anchor)
        [ 1.20624969,  0.00000000,  0.00000000],  # 1: O (=O)
        [-0.56539205,  0.93410415,  0.00000000],  # 2: H (Aldehyd-H)
        [-0.56524695, -0.93417697, 0.00000000]   # 3: H (replacement H)
    ]
    fragment_dict["Aldehyde (-CHO)"] = FragmentData(
        name="CHO", 
        anchor_idx=0, 
        replace_vector_idx=3, 
        atom_types=cho_types, 
        atom_points=cho_points,
        level='PM7',
        comment="aldehyde group"
    )
    # --- Alkyne (-CCH) ---
    cch_types = [6, 6, 1, 1]
    cch_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: C (anchor)
        [ 1.20855427,  0.02000000,  0.0300000],  # 1: C (Dreifachbindung)
        [-1.02889277,  0.00606711,  0.00000000],  # 2: H (replacement H)
        [ 2.23744702,  0.00607300,  0.00000000]   # 3: H (Alkin-H)
    ]
    fragment_dict["Alkyne (-CCH)"] = FragmentData(
        name="CCH", 
        anchor_idx=0, 
        replace_vector_idx=2, 
        atom_types=cch_types, 
        atom_points=cch_points,
        level='PM7',
        comment="Alkyne"
    )
        # --- Vinyl / Double Bond (-CH=CH2) ---
    vinyl_types = [6, 6, 1, 1, 1, 1]
    vinyl_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: C (anchor)
        [ 1.32986054,  0.00000000,  0.00000000],  # 1: C (=C)
        [-0.59885810,  0.89854641, 0.00000000],  # 2: H (replacement H)
        [ 1.92824397,  0.89906237,  0.00000000],  # 3: H
        [ 1.92852532, -0.89876843,  0.00000000],  # 4: H
        [-0.59797426, -0.89934572,  0.00000000]   # 5: H
    ]
    fragment_dict["Vinyl (-CH=CH2)"] = FragmentData(
        name="CH=CH2", 
        anchor_idx=0, 
        replace_vector_idx=2, 
        atom_types=vinyl_types, 
        atom_points=vinyl_points,
        level='PM7',
        comment="Double Bond"
    )

    # --- Methyl (-CH3) [PM7 optimized] ---
    methyl_pm7_types = [6, 1, 1, 1, 1]
    methyl_pm7_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: C (anchor)
        [ 1.08518168,  0.00000000,  0.00000000],  # 1: H
        [-0.36177280,  1.02309377,  0.00000000],  # 2: H
        [-0.36169143, -0.51149885, -0.88605383],  # 3: H (replacement H)
        [-0.36175099, -0.51166379,  0.88595793]   # 4: H
    ]
    fragment_dict["Methyl (-CH3)"] = FragmentData(
        name="CH3", 
        anchor_idx=0, 
        replace_vector_idx=3, 
        atom_types=methyl_pm7_types, 
        atom_points=methyl_pm7_points,
        level='PM7',
        comment="Methyl"
    )

    # --- Cyclohexane (Cyclohexyl-Rest) ---
    cyhex_types = [6, 6, 1, 6, 1, 1, 6, 1, 1, 6, 1, 1, 6, 1, 1, 1, 1, 1]
    cyhex_points = [
        [-1.53415149,  0.13677533, -2.51954640],  # 0: C
        [ 0.00058165,  0.13677533, -2.51954640],  # 1: C
        [-1.91132499,  1.17586189, -2.51954640],  # 2: H
        [ 0.54092898,  0.75442680, -1.22210294],  # 3: C
        [ 0.37693085, -0.89719773, -2.62834005],  # 4: H
        [ 0.38082134,  0.69576167, -3.39323938],  # 5: H
        [ 0.00000000,  0.00000000,  0.00000000],  # 6: C (anchor)
        [ 1.64533705,  0.73480027, -1.22322757],  # 7: H
        [ 0.25155073,  1.82002088, -1.16445784],  # 8: H
        [-1.53496010,  0.00407938, -0.00036941],  # 9: C
        [ 0.37298641, -1.04091194, -0.00439926],  # 10: H
        [ 0.38098715,  0.45891507,  0.92989346],  # 11: H (replacement H)
        [-2.07385049, -0.61699493, -1.29623600],  # 12: C
        [-1.91658433, -0.55146098,  0.87486499],  # 13: H
        [-1.90886961,  1.03921515,  0.10491254],  # 14: H
        [-1.78164729, -1.68194879, -1.35278302],  # 15: H
        [-3.17829549, -0.59998681, -1.29632474],  # 16: H
        [-1.91323689, -0.32684626, -3.44812443]   # 17: H
    ]
    fragment_dict["Cyclohexane (Cyhex)"] = FragmentData(
        name="Cyhex", 
        anchor_idx=6, 
        replace_vector_idx=11, 
        atom_types=cyhex_types, 
        atom_points=cyhex_points,
        level='PM7',
        comment="Cyclohexane"
    )

    # --- Hydroxy (-OH) ---
    oh_pm7_types = [8, 1, 1]
    oh_pm7_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: O (anchor)
        [ 0.95512525,  0.00000000,  0.00000000],  # 1: H
        [-0.25521886,  0.92045520,  0.00000000]   # 2: H (replacement H)
    ]
    fragment_dict["Hydroxy (-OH)"] = FragmentData(
        name="OH", 
        anchor_idx=0, 
        replace_vector_idx=2, 
        atom_types=oh_pm7_types, 
        atom_points=oh_pm7_points,
        level='PM7',
        comment="hydroxy"
    )

    # --- Amino (-NH2) ---
    nh2_pm7_types = [7, 1, 1, 1]
    nh2_pm7_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: N (anchor)
        [ 0.97190539,  0.00000000,  0.00000000],  # 1: H
        [-0.48555236,  0.84305775,  0.00000000],  # 2: H (replacement H)
        [-0.48790650, -0.84054750, -0.00000002]   # 3: H
    ]
    fragment_dict["Amino (-NH2)"] = FragmentData(
        name="NH2", 
        anchor_idx=0, 
        replace_vector_idx=2, 
        atom_types=nh2_pm7_types, 
        atom_points=nh2_pm7_points,
        level='PM7',
        comment="amino"
    )

    # --- Nitro (-NO2) ---
    no2_types = [7, 8, 8, 1]
    no2_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: N (anchor)
        [ 1.21721060,  0.00000000,  0.00000000],  # 1: O
        [-0.69987206,  0.99645669,  0.00000000],  # 2: O
        [-0.46811110, -0.89865275,  0.00000000]   # 3: H (replacement H)
    ]
    fragment_dict["Nitro (-NO2)"] = FragmentData(
        name="NO2", 
        anchor_idx=0, 
        replace_vector_idx=3, 
        atom_types=no2_types, 
        atom_points=no2_points,
        level='PM7',
        comment="nitro"
    )

    # --- Phenyl (-C6H5) ---
    phenyl_types = [6, 6, 6, 6, 6, 6, 1, 1, 1, 1, 1, 1]
    phenyl_points = [
        [ 0.00047367, -2.41412679,  0.00000302],  # 0: C
        [ 1.39423047, -2.41412679,  0.00000302],  # 1: C
        [ 2.09091719, -1.20650744,  0.00000302],  # 2: C
        [ 1.39395832,  0.00056977,  0.00000213],  # 3: C
        [ 0.00000000,  0.00000000,  0.00000000],  # 4: C (anchor)
        [-0.69696300, -1.20705691, -0.00000209],  # 5: C
        [ 1.93962703, -3.35539979,  0.00000296],  # 6: H
        [ 3.17881986, -1.20714154,  0.00000372],  # 7: H
        [ 1.93792689,  0.94267321,  0.00000309],  # 8: H
        [-0.54456930,  0.94181703, -0.00000068],  # 9: H (replacement H)
        [-1.78498016, -1.20761826, -0.00000368],  # 10: H
        [-0.54336693, -3.35605505,  0.00000712]   # 11: H
    ]
    fragment_dict["Phenyl (-C6H5)"] = FragmentData(
        name="Phenyl", 
        anchor_idx=4, 
        replace_vector_idx=9, 
        atom_types=phenyl_types, 
        atom_points=phenyl_points,
        level='PM7',
        comment="phenyl"
    )

    # --- Thiol (-SH) ---
    sh_types = [16, 1, 1]
    sh_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: S (anchor)
        [ 1.33904616,  0.00000000,  0.00000000],  # 1: H
        [-0.15951073,  1.33121172, 0.00000000]   # 2: H (replacement H)
    ]
    fragment_dict["Thiol (-SH)"] = FragmentData(
        name="SH", 
        anchor_idx=0, 
        replace_vector_idx=2, 
        atom_types=sh_types, 
        atom_points=sh_points,
        level='PM7',
        comment="thiol"
    )

    # --- Nitrile (-CN) ---
    cn_types = [6, 7, 1]
    cn_points = [
        [ 0.00000000,  0.00000000,  0.00000000],  # 0: C (anchor)
        [ 1.15367450,  0.00000000,  0.00000000],  # 1: N
        [-1.04424628,  0.01075536, 0.00000000]   # 2: H (replacement H)
    ]
    fragment_dict["Nitrile (-CN)"] = FragmentData(
        name="CN", 
        anchor_idx=0, 
        replace_vector_idx=2, 
        atom_types=cn_types, 
        atom_points=cn_points,
        level='PM7',
        comment="nitrile"
    )


    return fragment_dict
