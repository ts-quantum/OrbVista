import re
import numpy as np

# Mapping of element symbols to atomic numbers for synchronization
from modules.sym_to_z import SYMBOL_TO_Z

def parse_orca_output(file_path, bq_sym='He'):
    """
    Parses an ORCA .out/.log file for geometry optimization steps and energies.
    Uses robust line-by-line processing and recognizes the 'ANGSTROEM' unit label.
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    trajectory_points = []
    atom_types = []
    energies = []

    in_coord_block = False
    step_points = []
    step_types = []

    for line in lines:
        stripped = line.strip()
        
        # 1. Extract energy values
        if "FINAL SINGLE POINT ENERGY" in line:
            tokens = stripped.split()
            energies.append(float(tokens[-1]))
        elif "Total Energy       :" in line or "E(tot)" in line:
            tokens = stripped.split()
            try:
                energies.append(float(tokens[-1]))
            except ValueError:
                pass

        # 2. Extract geometry blocks
        # FIX: Check only the prefix so that 'ANGSTROMS', 'ANGSTROM' 
        # and 'ANGSTROEM' are recognized consistently.
        # 2. Extract geometry blocks
        if "CARTESIAN COORDINATES" in line and "ANGSTR" in line.upper():
            in_coord_block = True
            step_points = []
            step_types = []
            continue

        # Process the current line while a coordinate block is active
        if in_coord_block:
            # FIX: End the block only after at least one atom has been read.
            # This prevents the separator below the header from terminating the block prematurely.
            if (stripped.startswith('-') or "CARTESIAN COORDINATES (A.U.)" in line) and len(step_points) > 0:
                trajectory_points.append(step_points)
                atom_types.append(step_types)
                in_coord_block = False
                continue
                
            tokens = stripped.split()
            
            # A valid atom line starts with an element symbol followed by three coordinates.
            # Ignore separator lines consisting only of hyphens.
            if len(tokens) >= 4 and not tokens[0].startswith('-') and not tokens[0].isdigit():
                sym = tokens[0]
                if sym == bq_sym:
                    sym = 'Bq'
                # Remove any numeric suffix from the element symbol, such as C1 -> C.
                sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
                
                z_val = SYMBOL_TO_Z.get(sym, 0)
                
                try:
                    coords = [float(tokens[1]), float(tokens[2]), float(tokens[3])]
                    step_types.append(z_val)
                    step_points.append(coords)
                except ValueError:
                    # Ignore unrelated text lines.
                    pass
            else:
                # Treat a blank line as the end of the block when no separator is present.
                if not stripped and len(step_points) > 0:
                    trajectory_points.append(step_points)
                    atom_types.append(step_types)
                    in_coord_block = False

    # =====================================================================
    # MINIMUM SYNCHRONIZATION (the common length)
    # =====================================================================

    min_steps = min(len(trajectory_points), len(atom_types), len(energies))

    trajectory_points = trajectory_points[:min_steps]
    atom_types = atom_types[:min_steps]
    energies = energies[:min_steps]
    return list(atom_types), np.array(trajectory_points, dtype=float), energies

def parse_orca_frequencies_2(file_path, fallback_types=None, fallback_points=None, fallback_energy=None):
    """
    Optimizes performance without data loss. Reads geometry, frequencies,
    vectors, and IR intensities in a single loop (section-isolated).
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
            lines = f.readlines()

    frequencies = []
    modes_dict = {}
    ir_mapping = {}

    trajectory_points = []
    atom_types = []
    
    # Keep all state flags strictly separate
    in_coord_block = False
    in_freq_block = False
    in_ir_block = False
    in_modes_block = False
    
    step_points = []
    step_types = []
    current_modes_in_block = []
    atom_index, coord_index = 0, 0
    energies = []

    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue

        # --- SECTION SWITCHES (mutually exclusive) ---
        if "CARTESIAN COORDINATES" in line and "ANGSTR" in line.upper():
            in_coord_block = True
            in_freq_block = False
            in_ir_block = False
            in_modes_block = False
            step_points, step_types = [], []
            continue

        elif "VIBRATIONAL FREQUENCIES" in line:
            in_coord_block = False
            in_freq_block = True
            in_ir_block = False
            in_modes_block = False
            continue

        elif "IR SPECTRUM" in line:
            in_coord_block = False
            in_freq_block = False
            in_ir_block = True
            in_modes_block = False
            continue

        elif "NORMAL MODES" in line:
            in_coord_block = False
            in_freq_block = False
            in_ir_block = False
            in_modes_block = True
            continue

        # 1. Extract energy values
        if "FINAL SINGLE POINT ENERGY" in line:
            energies.append(float(stripped.split()[-1]))
        elif "Total Energy       :" in line or "E(tot)" in line:
            try: energies.append(float(stripped.split()[-1]))
            except ValueError: pass

        # 2. READ THE GEOMETRY BLOCK
        if in_coord_block:
            if (stripped.startswith('-') or "CARTESIAN COORDINATES (A.U.)" in line) and len(step_points) > 0:
                trajectory_points.append(step_points)
                atom_types.append(step_types)
                in_coord_block = False
                continue
            tokens = stripped.split()
            if len(tokens) >= 4 and not tokens[0].startswith('-') and not tokens[0].isdigit():
                sym = tokens[0]
                sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
                z_val = SYMBOL_TO_Z.get(sym, 0)
                try:
                    coords = [float(tokens[1]), float(tokens[2]), float(tokens[3])]
                    step_types.append(z_val)
                    step_points.append(coords)
                except ValueError: pass

        # 3. READ FREQUENCIES
        elif in_freq_block:
            if "--------" in line: continue
            tokens = stripped.split()
            if len(tokens) >= 3 and tokens[0].replace(':', '').isdigit():
                frequencies.append(float(tokens[1]))
            if "IR SPECTRUM" in line or "NORMAL MODES" in line:
                in_freq_block = False

        # 4. READ IR INTENSITIES (dictionary hash lookup)
        elif in_ir_block:
            if "------" in line or "Mode" in line or "cm**-1" in line: continue
            tokens = stripped.split()
            if len(tokens) >= 4 and tokens[0].endswith(':'):
                try:
                    freq_val = float(tokens[1])
                    intensity_val = float(tokens[3])
                    ir_mapping[round(freq_val, 1)] = intensity_val
                except ValueError: pass

        # 5. READ NORMAL MODES
        elif in_modes_block:
            if "--------" in line: continue
            tokens = stripped.split()
            if len(tokens) > 0 and all(t.isdigit() for t in tokens):
                current_modes_in_block = [int(t) for t in tokens]
                for m_id in current_modes_in_block:
                    if m_id not in modes_dict: modes_dict[m_id] = []
                atom_index, coord_index = 0, 0
                continue
            if "IR SPECTRUM" in line or "THERMOCHEMISTRY" in line or "TIMINGS" in line:
                in_modes_block = False
                continue
            if len(tokens) >= len(current_modes_in_block) + 1:
                if tokens[0].isdigit() or ('.' in tokens[0] and coord_index > 0):
                    start_val_idx = 1 if tokens[0].isdigit() else 0
                    for col_idx, m_id in enumerate(current_modes_in_block):
                        val = float(tokens[start_val_idx + col_idx])
                        if coord_index == 0:
                            if len(modes_dict[m_id]) <= atom_index:
                                modes_dict[m_id].append([0.0, 0.0, 0.0])
                        modes_dict[m_id][atom_index][coord_index] = val
                    coord_index += 1
                    if coord_index > 2:
                        coord_index, atom_index = 0, atom_index + 1

    # === AUTOMATIC MERGING AT THE END ===
    intensities = []
    for f in frequencies:
        intensities.append(ir_mapping.get(round(f, 1), 0.0))

    # Safe fallbacks against None crashes
    safe_fallback_types = fallback_types if fallback_types is not None else []
    safe_fallback_points = fallback_points if fallback_points is not None else np.zeros((0, 3))
    safe_fallback_energy = fallback_energy if fallback_energy is not None else [0.0]

    final_types = atom_types[0] if atom_types else safe_fallback_types
    final_points = np.array(trajectory_points[0], dtype=float) if trajectory_points else np.array(safe_fallback_points, dtype=float)
    final_energy = energies if energies else safe_fallback_energy

    return frequencies, modes_dict, intensities, list(final_types), final_points, final_energy

def parse_orca_nics(file_path, bq_sym='He'):
    """
    Parses NICS values and 3x3 tensor matrices in a single 
    sequential pass, independent of array indices.
    """
    nics_values = []
    tensor_list = []
    
    inside_summary_table = False
    
    # Flags and buffers for the tensor state machine
    inside_tensor_block = False
    tensor_rows = []

    with open(file_path, 'r', encoding='utf-8') as f:
        for line in f:
            clean_line = line.strip()
            if not clean_line:
                continue

            # =====================================================================
            # BRANCH 1: PARSE THE ISOTROPIC SUMMARY TABLE
            # =====================================================================
            if "CHEMICAL SHIELDING SUMMARY" in clean_line:
                inside_summary_table = True
                continue

            if inside_summary_table and "PROPERTY" in clean_line:
                inside_summary_table = False
                # Do not use 'break'; the tensors are usually located elsewhere.

            if inside_summary_table:
                parts = clean_line.split()
                if len(parts) == 4:
                    atom_id, element, isotropic, anisotropy = parts
                    if element == bq_sym:
                        try:
                            # NICS = -Isotropic
                            nics_values.append(-float(isotropic))
                        except ValueError:
                            continue

            # =====================================================================
            # BRANCH 2: DYNAMIC PARSING OF THE 3x3 TENSOR MATRICES
            # =====================================================================
            # Step A: identify when the target nucleus block starts (e.g. "Nucleus  12He:")
            if "Nucleus" in clean_line and bq_sym in clean_line:
                inside_tensor_block = True
                tensor_rows = [] # Clear the buffer for the next three rows
                continue
                
            # Step B: when we are in the block and see the matrix start signal
            if inside_tensor_block:
                if "Total shielding tensor (ppm):" in clean_line:
                    # The next three matching lines are the matrix rows.
                    continue 
                
                # Step C: collect the 3 rows sequentially
                parts = clean_line.split()
                if len(parts) == 3: # A valid matrix row contains exactly three numbers.
                    try:
                        row = [float(x) for x in parts]
                        tensor_rows.append(row)
                        
                        # Once all three rows of the 3x3 matrix have been collected:
                        if len(tensor_rows) == 3:
                            tensor_matrix = np.array(tensor_rows)
                            tensor_list.append(tensor_matrix)
                            
                            # Reset the state immediately and wait for the next nucleus.
                            inside_tensor_block = False
                    except ValueError:
                        # Reset the state if an invalid line appears.
                        inside_tensor_block = False

    return tensor_list, nics_values

def parse_nwchem_output(file_path, bq_sym='bqH'):
    """
    Parses an NWChem output file for geometry optimization steps and energies.
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()

    # NWChem geometry blocks usually start with "Geometry \"geometry\""
    # and contain tables with "No.       Tag          Charge          X              Y              Z"
    coord_blocks = re.findall(
        r"Output coordinates in angstroms.*?\n\n(.*?)\n\n", 
        content, 
        re.DOTALL
    )
    
    # Capture NWChem energies (e.g. "Total DFT energy =" or "Total SCF energy =")
    energy_matches = re.findall(r"Total (?:DFT|SCF) energy\s+=\s+(-?\d+\.\d+)", content)
    energies = [float(e) for e in energy_matches]

    trajectory_points = []
    atom_types = []

    for block in coord_blocks:
        step_points = []
        step_types = []
        
        # Skip the table headers (lines with "---" etc.)
        lines = block.strip().split('\n')
        for line in lines:
            tokens = line.split()
            # Typical NWChem line: 1 C 6.00 0.000 0.000 0.000
            if len(tokens) >= 6 and tokens[0].isdigit():
                sym = tokens[1]
                if sym == bq_sym:
                    sym = 'Bq'
                # Remove any numeric suffix from the element symbol, such as C1 -> C.
                #sym = re.match(r"([A-Z][a-z]?)", sym).group(1)
                
                z_val = SYMBOL_TO_Z.get(sym, 0)
                coords = [float(tokens[3]), float(tokens[4]), float(tokens[5])]
                
                step_types.append(z_val)
                step_points.append(coords)
                
        if step_points:
            trajectory_points.append(step_points)
            atom_types.append(step_types)
    # =====================================================================
    # FIX: OPTIMIERUNGS-SYNCHRONISATION (Der kleinste gemeinsame Nenner)
    # =====================================================================
    # Determine the exact number of valid synchronized steps.
    # Since energies, trajectory_points, and atom_types were filled asynchronously,
    # trim all three lists sharply to the common minimum!
    min_steps = min(len(trajectory_points), len(atom_types), len(energies))
    
    # Trim excess ghost blocks/energies from FREQ or SP
    trajectory_points = trajectory_points[:min_steps]
    atom_types = atom_types[:min_steps]
    energies = energies[:min_steps]

    # Return as a clean 2D Python list for the types and 3D NumPy array for the points
    return list(atom_types), np.array(trajectory_points, dtype=float), energies

def parse_nwchem_frequencies_2(file_path):
    """
    Parses an NWChem file for projected frequencies,
    normal-mode vectors, equilibrium geometry, and energies.
    Returns the same five-part data structure as the ORCA frequency parser.
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    frequencies = []
    modes_dict = {}
    
    trajectory_points = []
    atom_types = []
    energies = []
    
    in_coord_block = False
    in_freq_block = False
    in_ir_block = False

    step_points = []
    step_types = []
    current_modes = []

    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue

        # 1. Extract energy values
        if "total dft energy" in line.lower() or "total scf energy" in line.lower():
            tokens = stripped.split()
            try:
                energies.append(float(tokens[-1]))
            except ValueError:
                pass

        # 2. Extract geometry blocks (a reliable scanner for your table layout)
        if "Output coordinates in angstroms" in line or "XYZ coordinates" in line or "Geometry \"geometry\"" in line:
            in_coord_block = True
            step_points = []
            step_types = []
            continue

        if in_coord_block:
            # When the block ends (next major NWChem section)
            if "Atomic Mass" in line or "Effective nuclear charge" in line or "Center of Mass" in line:
                if step_points and step_points not in trajectory_points:
                    trajectory_points.append(step_points)
                    atom_types.append(step_types)
                in_coord_block = False
                continue
                
            tokens = stripped.split()
            
            # Zeile 104 abfangen: Muss mindestens 6 Spalten haben und mit der Atom-ID starten
            if len(tokens) >= 6 and tokens[0].isdigit():
                sym = tokens[1]
                # Remove any numeric suffix from the element symbol, such as C1 -> C.
                sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
                z_val = SYMBOL_TO_Z.get(sym, 0)
                
                try:
                    # In this layout, X, Y, Z are exactly at token indices 3, 4, 5
                    coords = [float(tokens[3]), float(tokens[4]), float(tokens[5])]
                    step_types.append(z_val)
                    step_points.append(coords)
                except ValueError:
                    pass
            else:
                # Ensure block termination on blank lines or section changes without ending the block prematurely
                if step_points and (not stripped or stripped.startswith('---') or tokens[0] == "No."):
                    if step_points not in trajectory_points:
                        trajectory_points.append(step_points)
                        atom_types.append(step_types)

        # 3. PROJIZIERTE FREQUENZEN UND VEKTOREN JAGEN
        if "NORMAL MODE EIGENVECTORS IN CARTESIAN COORDINATES" in line or "Projected Frequencies expressed in cm-1" in line:
            in_freq_block = True
            continue
            
        if in_freq_block:
            if "Center of Mass" in line or "Property" in line or "NWChem" in line:
                in_freq_block = False
                break
                
            # Remove dashes to avoid the ValueError: '||'
            clean_line = stripped.replace('|', ' ')
            tokens = clean_line.split()
            if not tokens:
                continue
            
            # A) Capture the frequency values
            if tokens[0] == "P.Frequency":
                for val_str in tokens[1:]:
                    frequencies.append(float(val_str))
                continue
            
            # B) Capture the column headers with the mode IDs (e.g. "1   2   3   4   5   6")
            if all(t.isdigit() for t in tokens):
                current_modes = [int(t) - 1 for t in tokens]
                for m_id in current_modes:
                    if m_id not in modes_dict: 
                        modes_dict[m_id] = []
                continue

            # C) Parse the continuous line vectors (1 to 3*N)
            if tokens[0].isdigit() and len(tokens) >= len(current_modes) + 1:
                line_idx = int(tokens[0]) - 1
                atom_idx = line_idx // 3
                coord_idx = line_idx % 3
                
                # Determine the column index where the raw numeric values begin
                start_val_idx = 1
                if len(tokens) > 1:
                    check_str = tokens[1].replace('.', '').replace('-', '').replace('e','').replace('d','')
                    if not check_str.isdigit() and check_str != "":
                        start_val_idx = 2
                
                for col_idx, m_id in enumerate(current_modes):
                    if len(modes_dict[m_id]) <= atom_idx:
                        modes_dict[m_id].append([0.0, 0.0, 0.0])
                    try:
                        val = float(tokens[start_val_idx + col_idx])
                        modes_dict[m_id][atom_idx][coord_idx] = val
                    except (ValueError, IndexError): 
                        pass

        # [Your working NWChem geometry search logic remains untouched]
    
    # NEW: prepare the intensity list
    intensities = []

    # 3. Capture projected frequencies, vectors, and intensities
    for line in lines:
        stripped = line.strip()
        
        # Capture the Infra Red Intensities section in NWChem
        if "Infra Red Intensities" in line or "[(KM/mol)]" in line:
            in_freq_block = False # briefly silence the vector block if active
            in_ir_block = True
            continue
            
        if "NORMAL MODE EIGENVECTORS" in line:
            in_ir_block = False
            # This is where your working vector parser starts (unchanged)...
            
        if in_ir_block:
            if "---------------------------------" in line and len(intensities) > 0:
                in_ir_block = False
                continue
            
            clean_line = stripped.replace('|', ' ')
            tokens = clean_line.split()
            if not tokens: continue
            
            # Zeile auswerten: "7      285.745 ||    0.050129           1.157        48.868      15.087"
            if tokens[0].isdigit() and len(tokens) >= 5:
                try:
                    # In NWChem with removed dashes, the KM/mol value is exactly at index 4!
                    # (ID=0, Freq=1, atomic_units=2, debye=3, KM/mol=4)
                    km_mol_val = float(tokens[4])
                    intensities.append(km_mol_val)
                except ValueError:
                    pass

    if not energies: 
        energies = [0.0]
    
    # For pure FREQ files, extract the atoms from the first complete geometry block (index 0)
    final_types = atom_types[0] if atom_types else []
    final_points = trajectory_points[0] if len(trajectory_points) > 0 else np.zeros((0,3))

    return frequencies, modes_dict, intensities, list(final_types), np.array(final_points, dtype=float), energies

def parse_nwchem_nics(file_path, bq_sym='bqH'):
    """
    Parses isotropic NMR shielding values for all 'bq' atoms from NWChem.
    Returns a flat list of isotropic NICS values (NICS = -isotropic).
    """
    nics_iso_values = []
    tensor_list = []
    
    with open(file_path, 'r') as f:
        lines = f.readlines()
    
    for idx, line in enumerate(lines):
        # Locate the starting point of the bq atom
        # NWChem reduces all ghost atoms (e.g., bqH) to 'bq' in the shielding output.
        # Since only one Bq type is currently used, matching 'bq' is sufficient.
        if "Atom:" in line and 'bq' in line: # 
            try:
                # Scan the next 15 lines for the keyword "isotropic"
                for offset in range(1, 18):
                    check_line = lines[idx + offset]
                    if "isotropic =" in check_line:
                        # Example line: "           isotropic =      13.8832"
                        parts = check_line.split()
                        iso_value = float(parts[-1])
    
                        # Chemistry definition: NICS = -isotropic
                        nics_iso_values.append(-iso_value)
                        break
                # 2. Search the lines directly under "Total Shielding Tensor"
                tensor_start = None
                for offset in range(1, 15):
                    if "Total Shielding Tensor" in lines[idx + offset]:
                        tensor_start = idx + offset + 1
                        break

                if tensor_start is None:
                    continue

                # 3. Read the 3 lines of the 3x3 matrix
                row0 = [float(x) for x in lines[tensor_start].split()]
                row1 = [float(x) for x in lines[tensor_start+1].split()]
                row2 = [float(x) for x in lines[tensor_start+2].split()]

                tensor_matrix = np.array([row0, row1, row2])

                tensor_list.append(tensor_matrix)
            except (ValueError, IndexError):
                continue
    return tensor_list, nics_iso_values

def parse_mopac_out(file_path):
    """
    Parses a MOPAC .out/.log file for Cartesian coordinates.
    Collects the initial and final geometries as two frames for ts-quantum.
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    trajectory_points = []
    atom_types = []
    energies = []

    in_coord_block = False
    step_points = []
    step_types = []

    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue

        # 1. CAPTURE ENERGY (MOPAC uses "FINAL HEAT OF FORMATION")
        if "FINAL HEAT OF FORMATION" in line:
            tokens = stripped.split()
            try:
                # Extracts the value in kcal/mol (e.g. -42.1)
                energies.append(float(tokens[5]))
            except (ValueError, IndexError):
                pass

        # 2. CAPTURE GEOMETRY
        if "CARTESIAN COORDINATES" in line:
            in_coord_block = True
            step_points = []
            step_types = []
            continue

        if in_coord_block:
            tokens = stripped.split()
            # Typical MOPAC line: "1    H        0.000000000     0.000000000     0.000000000"
            # Length must be at least 5, and the first token must be the atom ID
            if len(tokens) >= 5 and tokens[0].isdigit():
                sym = tokens[1]
                sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
                if sym == 'XX': sym ='X'  # MOPAC sometimes uses 'XX' for dummy atoms; we normalize it to 'X'
                z_val = SYMBOL_TO_Z.get(sym, 0)
                
                try:
                    coords = [float(tokens[2]), float(tokens[3]), float(tokens[4])]
                    step_types.append(z_val)
                    step_points.append(coords)
                except ValueError:
                    pass
            else:
                # As soon as the block breaks due to text or separator lines
                if step_points:
                    trajectory_points.append(step_points)
                    # We store atom_types only once because the chemistry does not change
                    if not atom_types:
                        atom_types = step_types
                in_coord_block = False

    # Safety net if only 1 energy value was found (dummy value for the starting step)
    if len(energies) == 1 and len(trajectory_points) == 2:
        energies.insert(0, energies[0]) # Set the start energy equal to the end energy for visualization
    if not energies:
        energies = [0.0] * len(trajectory_points)

    return atom_types, trajectory_points, energies

def zmatrix_to_cartesian(zmat_data, atom_0=None, atom_1=None):
    """
    Converts a MOPAC Z-matrix to Cartesian coordinates in angstroms.
    Uses the standard mathematical triad method described by Bakken and Helgaker.
    """
    n_atoms = len(zmat_data)
    cart_coords = np.zeros((n_atoms, 3))
    
    if n_atoms == 0:
        return cart_coords

    # === ATOM 1: ORIGIN ===
    if atom_0 is not None:
        cart_coords[0] = np.array(atom_0)  # Uses the exact 3D position from the GUI
    else:
        cart_coords[0] = np.array([0.0, 0.0, 0.0])  # Standard-Fallback
        
    if n_atoms == 1:
        return cart_coords

    # === ATOM 2: Lies exactly at distance r on the X-axis ===
    r2 = zmat_data[1]["r"]
    if atom_1 is not None and atom_0 is not None:
        # Orientation preservation: we compute the previous direction vector between atoms 0 and 1
        v_dir = np.array(atom_1) - np.array(atom_0)
        v_dir_norm = v_dir / np.linalg.norm(v_dir)
        
        # Place atom 1 exactly at the new Z-matrix distance 'r2' along the OLD vector!
        cart_coords[1] = cart_coords[0] + r2 * v_dir_norm
    else:
        # Standard fallback: fix on the X-axis
        cart_coords[1] = cart_coords[0] + np.array([r2, 0.0, 0.0])
        
    if n_atoms == 2:
        return cart_coords

    # === ATOM 3: Spanned in the XY plane ===
    r3 = zmat_data[2]["r"]
    theta3 = np.radians(zmat_data[2]["theta"])
    i_r3 = zmat_data[2]["ref_r"] - 1
    i_t3 = zmat_data[2]["ref_theta"] - 1
    
    cos_t3 = np.cos(theta3)
    sin_t3 = np.sin(theta3)
    
    v_ref = cart_coords[i_r3] - cart_coords[i_t3]
    u_ref = v_ref / np.linalg.norm(v_ref)
    u_perpend = np.array([0.0, 1.0, 0.0])  # Atom 2 is fixed on the X axis
    
    cart_coords[2] = cart_coords[i_r3] - r3 * cos_t3 * u_ref + r3 * sin_t3 * u_perpend

    # === ATOM 4 BIS N: Mathematisch unfehlbares Dreibein ===
    for i in range(3, n_atoms):
        atom = zmat_data[i]
        r = atom["r"]
        theta = np.radians(atom["theta"])
        phi = np.radians(atom["phi"])
        
        i_r = atom["ref_r"] - 1
        i_t = atom["ref_theta"] - 1
        i_p = atom["ref_phi"] - 1
        
        p_r = cart_coords[i_r]
        p_t = cart_coords[i_t]
        p_p = cart_coords[i_p]
        
        # 1. Stamm-Achse (u_x): Richtungsvektor vom Bindungspartner T zum Zentralatom R
        v_tr = p_r - p_t
        u_x = v_tr / np.linalg.norm(v_tr)
        
        # 2. Hilfsachse (u_y): Richtungsvektor von P zu T (entlang der Kette nach hinten)
        v_pt = p_t - p_p
        u_pt = v_pt / np.linalg.norm(v_pt)
        
        # === CORRECTION: CANONICAL CROSS PRODUCT FOR RIGHT-HANDED SYSTEMS ===
        # We invert the order! u_pt x u_x ensures that the sign 
        # of the dihedral angle matches MOPAC's mathematical orientation exactly.
        cross_p = np.cross(u_pt, u_x)
        norm_cross = np.linalg.norm(cross_p)
        if norm_cross < 1e-7:
            u_z = np.array([0.0, 0.0, 1.0])
        else:
            u_z = cross_p / norm_cross
            
        # u_y completes the orthogonal triad
        u_y = np.cross(u_z, u_x)
        
        # Compute local coordinates relative to p_r
        # The bond angle is rotated through the supplementary angle (pi - theta)
        x_loc = r * np.cos(np.pi - theta)
        y_loc = r * np.sin(np.pi - theta) * np.cos(phi)
        z_loc = r * np.sin(np.pi - theta) * np.sin(phi)
        
        # Assemble the global coordinate
        cart_coords[i] = p_r + x_loc * u_x + y_loc * u_y + z_loc * u_z

    return cart_coords

def create_z_matrix_dict(lines):
    zmatrix_data = []
    step_types = []
    for line in lines:
        tokens = line.strip().split()
    
        # A full-angle MOPAC line alternates value and flag after the element symbol.
        # e.g. "H  1.09526676 +1  107.4753399 +1  -115.5422826 +1  3  2  1"
        # We process lines starting at length 7 (atom 2 has fewer references than atom 4)
        if len(tokens) >= 3 and tokens[0] in SYMBOL_TO_Z:
            sym = tokens[0]
            sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
            if sym == 'XX': 
                sym ='X'  # MOPAC sometimes uses 'XX' for dummy atoms; we normalize it to 'X'
            z_val = SYMBOL_TO_Z.get(sym, 0)
            step_types.append(z_val)
    
            try:
                # INDEX-SAFE COLUMN PARSING (flags are skipped!)
                r_val = float(tokens[1]) if len(tokens) > 1 else 0.0
                # tokens[2] is the flag for r (+1 or 0)
    
                theta_val = float(tokens[3]) if len(tokens) > 3 else 0.0
                # tokens[4] is the flag for theta
    
                phi_val = float(tokens[5]) if len(tokens) > 5 else 0.0
                # tokens[6] is the flag for phi
    
                # The rightmost columns contain integer atom references
                ref_r = int(tokens[7]) if len(tokens) > 7 else 0
                ref_theta = int(tokens[8]) if len(tokens) > 8 else 0
                ref_phi = int(tokens[9]) if len(tokens) > 9 else 0
    
                atom_entry = {
                    "sym": sym, "r": r_val, "theta": theta_val, "phi": phi_val,
                    "ref_r": ref_r, "ref_theta": ref_theta, "ref_phi": ref_phi
                }
                zmatrix_data.append(atom_entry)
            except (ValueError, IndexError):
                pass
    return zmatrix_data, step_types

def parse_mopac_arc(file_path):
    """
    Parses a MOPAC .arc file. Extracts Z-matrix rows using index-safe parsing 
    while handling MOPAC optimization flags (+1, 0, -1).
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        content = f.read()

    atom_types = []
    trajectory_points = []
    energies = []

    # Extract the energy from the ARC header (kcal/mol)
    energy_match = re.search(r"HEAT\s+=\s+(-?\d+\.\d+)", content)
    energies.append(float(energy_match.group(1)) if energy_match else 0.0)

    if "FINAL GEOMETRY OBTAINED" in content:
        parts = content.split("FINAL GEOMETRY OBTAINED")
        geo_block = parts[1]
        
        lines = geo_block.split('\n')
        zmatrix_data, step_types = create_z_matrix_dict(lines)
               
        if zmatrix_data:
            # Call the mathematically corrected triad transformation
            flat_cartesian_points = zmatrix_to_cartesian(zmatrix_data)
            trajectory_points.append(flat_cartesian_points)
            atom_types = step_types

    return atom_types, trajectory_points, energies

def parse_mopac_frequencies(file_path):
    """
    Parses a MOPAC .out/.log file for geometry and frequencies 
    and sequentially numbered displacement vectors.
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    frequencies = []
    modes_dict = {}
    intensities = [] # Temporary dummy or for transition dipoles
    
    trajectory_points = []
    atom_types = []
    energies = []

    in_coord_block = False
    in_vector_block = False
    in_desc_block = False
    
    step_points = []
    step_types = []
    current_modes = []

    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue

        # =====================================================================
        # SECTION 1: READ GEOMETRY
        # =====================================================================
        if "ORIENTATION OF MOLECULE IN FORCE CALCULATION" in line:
            in_coord_block = True
            step_points, step_types = [], []
            continue

        if in_coord_block:
            tokens = stripped.split()
            # Zeile: "1          H      -1.9639    1.2580   -1.8936"
            if len(tokens) >= 5 and tokens[0].isdigit():
                sym = tokens[1]
                sym = re.match(r"([A-Z][a-z]?)", sym).group(1) if re.match(r"([A-Z][a-z]?)", sym) else sym
                z_val = SYMBOL_TO_Z.get(sym, 0)
                try:
                    coords = [float(tokens[2]), float(tokens[3]), float(tokens[4])]
                    step_types.append(z_val)
                    step_points.append(coords)
                except ValueError: pass
            else:
                # FIX: we stop only after we have successfully read atoms!
                # This prevents blank lines or table headers at the beginning from terminating the scanner.
                if len(step_points) > 0:
                    trajectory_points.append(step_points)
                    atom_types = step_types
                    in_coord_block = False

        # =====================================================================
        # SECTION 2: READ FREQUENCIES (from DESCRIPTION OF VIBRATIONS)
        # =====================================================================
        if "DESCRIPTION OF VIBRATIONS" in line:
            in_desc_block = True
            continue

        if in_desc_block:
            if "MASS-WEIGHTED COORDINATE ANALYSIS" in line:
                in_desc_block = False
            
            tokens = stripped.split()
            
            # A) Capture the frequency (e.g. "FREQUENCY           185.85")
            if "FREQUENCY" in tokens:
                try:
                    freq_val = float(tokens[1])
                    frequencies.append(freq_val)
                    # Wir initialisieren einen Platzhalter in intensities, 
                    # which the next line immediately overwrites
                    intensities.append(0.0)
                except (ValueError, IndexError): 
                    pass

            # B) Capture the transition dipole moment and convert it directly to km/mol!
            if "TRANSITION" in tokens and "DIPOLE" in tokens:
                try:
                    # Reads the value after 'TRANSITION DIPOLE' (e.g. 0.0677)
                    dipole_val = float(tokens[2])
                    
                    # If we already have a frequency stored (it belongs to this mode)
                    if frequencies and intensities:
                        current_freq = frequencies[-1]

                        """
                        In infrared spectroscopy, the integrated IR intensity \\(A_{i}\\)
                        of a vibrational mode \\(i\\) is directly proportional to the square of the derivative
                        of the dipole moment with respect to the normal coordinate.
                        Ai[km/mol]=(π⋅NA/3⋅c2⋅10^10)⋅νi⋅|μi|2≈42.256⋅νi⋅|μi|2
                        """
                        # The physical conversion formula: 42.256 * frequency * (dipole**2)
                        # Important: for imaginary frequencies (negative values), use the magnitude (abs)!
                        km_mol_intensity = 42.256 * abs(current_freq) * (dipole_val ** 2)
                        
                        # Overwrite the last entry in intensities with the actual km/mol value
                        intensities[-1] = round(km_mol_intensity, 2)
                except (ValueError, IndexError): 
                    pass


        # =====================================================================
        # SECTION 3: READ VIBRATION VECTORS (modulo assignment)
        # =====================================================================
        if "MASS-WEIGHTED COORDINATE ANALYSIS" in line:
            in_vector_block = True
            continue

        if in_vector_block:
            if "DESCRIPTION OF VIBRATIONS" in line or "GRADIENT OF PHYSICAL DISPLACEMENTS" in line:
                in_vector_block = False
                continue

            tokens = stripped.split()
            
            # A) Find the column headers with the mode IDs ("Root No.       1         2 ...")
            if "Root" in tokens and "No." in tokens:
                # Mode IDs are zero-based for our dictionary (value - 1)
                current_modes = [int(t) - 1 for t in tokens[2:] if t.isdigit()]
                for m_id in current_modes:
                    if m_id not in modes_dict:
                        modes_dict[m_id] = []
                continue

            # B) Parse the continuous vectors (lines 1 to 3*N)
            if len(tokens) > 0 and tokens[0].isdigit() and len(tokens) >= len(current_modes) + 1:
                try:
                    line_idx = int(tokens[0]) - 1 # 0-basierter Index der X/Y/Z Kette
                    
                    atom_idx = line_idx // 3
                    coord_idx = line_idx % 3
                    
                    for col_idx, m_id in enumerate(current_modes):
                        if len(modes_dict[m_id]) <= atom_idx:
                            modes_dict[m_id].append([0.0, 0.0, 0.0])
                        
                        val = float(tokens[1 + col_idx])
                        modes_dict[m_id][atom_idx][coord_idx] = val
                except (ValueError, IndexError):
                    pass

    # Safe Fallbacks
    final_points = np.array(trajectory_points[0], dtype=float) if trajectory_points else np.zeros((0,3))
    if not energies:
        energies = [0.0]

    return frequencies, modes_dict, intensities, list(atom_types), final_points, energies

def parse_psi4_output(file_path):
    """
    Parses a Psi4 log file for symmetry-oriented 
    geometry steps and their corresponding total energies.
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    trajectory_points = []
    atom_types = []
    energies = []

    in_coord_block = False
    in_energy_block = False
    
    step_points = []
    step_types = []

    i = 0
    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue

        # =====================================================================
        # 1. Extract energy values
        # =====================================================================
        if "Step    Total Energy" in line:
            in_energy_block = True
            continue
            
        if in_energy_block:
            tokens = stripped.split()
            # e.g. Line: "1    -115.63023032   -1.16e+02 ..."
            # The first token is the step number, the second is the floating-point energy
            if len(tokens) >= 3 and tokens[0].isdigit() and "." in tokens[1]:
                try:
                    energies.append(float(tokens[1]))
                except ValueError:
                    pass
                in_energy_block = False # directly deactivate
                continue

        # =====================================================================
        # 2. Extract geometry blocks (Robust against API file-endings)
        # =====================================================================
        if "Geometry (in Angstrom)," in line:
            in_coord_block = True
            step_points = []
            step_types = []
            continue

        if in_coord_block:
            tokens = stripped.split()

            # Ignore table headers and separator lines while still inside the block
            if "CENTER" in stripped.upper() or stripped.startswith('---'):
                continue
            
            # Check if this is a valid Psi4 atom coordinate line
            # e.g. "N   0.501811280218    -1.321899398670    -0.000065436869    ..."
            if len(tokens) >= 4 and "CENTER" not in tokens[0].upper():
                raw_sym = tokens[0].capitalize()
                # Remove any numerical suffixes from the symbol (e.g. C1 -> C)
                match = re.match(r"^([A-Z][a-z]?)", raw_sym)
                sym = match.group(1) if match else raw_sym

                if sym in SYMBOL_TO_Z:
                    z_val = SYMBOL_TO_Z.get(sym, 0)
                
                    try:
                        coords = [float(tokens[1]), float(tokens[2]), float(tokens[3])]
                        step_types.append(z_val)
                        step_points.append(coords)
                    except ValueError:
                        pass
                continue
            
            # === THE SECURED TERMINATION GUARD ===
            # If the line is NOT a valid atom, but we have already collected points,
            # we check if we hit a typical divider or the end of the block.
            # We ignore the headers ('Center', '----') so we don't abort too early!
            elif step_points and "CENTER" not in stripped.upper() and not stripped.startswith('---'):
                # We hit a line that marks the official end of the coordinate table
                trajectory_points.append(step_points)                   
                if not atom_types:
                    atom_types = step_types
                in_coord_block = False

    
    # === SYNCHRONIZATION FOR THE RENDER ENGINE ===
    # Since atom_types was previously only a flat list for one step,
    # duplicate this array as a real NumPy array for EACH individual step!
    final_atom_types = []
    if atom_types:
        flat_types_array = np.array(atom_types, dtype=int).flatten()
        for _ in range(len(trajectory_points)):
            final_atom_types.append(np.copy(flat_types_array))

    # Ensure the points are also stored as NumPy arrays
    final_trajectory_points = [np.array(p, dtype=float) for p in trajectory_points]

    # Safety net for the initial geometry (step 0)
    if len(final_trajectory_points) > len(energies) and energies:
        energies.insert(0, energies[0])
    if not energies:
        energies = [0.0] * len(final_trajectory_points)

    # === API SYNCHRONIZATION CUT ===
    # Since Psi4 logs the initial geometry twice (at startup and step 1),
    # we cleanly slice off the redundant first element from all three arrays
    # to guarantee a flawless 1:1 match with the optimization steps.
    if len(final_trajectory_points) > 1:
        final_atom_types = final_atom_types[1:]
        final_trajectory_points = final_trajectory_points[1:]
        energies = energies[1:]
        
    return final_atom_types, final_trajectory_points, energies

def parse_psi4_frequencies(file_path):
    """
    Parses a Psi4 frequency file for geometry (Bohr -> angstroms) and wavenumbers,
    IR intensities and column-oriented normal-mode vectors (zero-based).
    """
    with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
        lines = f.readlines()

    frequencies = []
    intensities = []
    modes_dict = {}
    
    trajectory_points = []
    atom_types = []
    energies = [0.0]

    in_coord_block = False
    in_vib_block = False
    is_bohr = False
    
    step_points = []
    step_types = []
    current_modes = []
    atom_index = 0
    start_id_for_block = 0

    for line in lines:
        stripped = line.strip()
        if not stripped:
            continue

        # =====================================================================
        # 1. YOUR WORKING GEOMETRY BLOCK (alignment & Bohr fix)
        # =====================================================================
        if "Geometry (in Bohr)" in line or "Geometry (in Angstrom)" in line:
            if len(trajectory_points) > 0:
                in_coord_block = False
                continue
            in_coord_block = True
            is_bohr = "in Bohr" in line
            step_points, step_types = [], []
            continue

        if in_coord_block:
            if stripped.startswith('---') or "Center" in stripped.upper() or "MASS" in stripped.upper():
                continue
                
            if "Running in" in line or "Psi4 stopped" in line:
                if step_points:
                    trajectory_points.append(step_points)
                    atom_types = step_types
                    in_coord_block = False
                continue
                
            tokens = stripped.split()
            if len(tokens) >= 4 and tokens[0]:
                raw_sym = tokens[0].capitalize()
                
                match = re.match(r"^([A-Z][a-z]?)", raw_sym)
                sym = match.group(1) if match else raw_sym
                if sym in SYMBOL_TO_Z:
                    z_val = SYMBOL_TO_Z.get(sym, 0)
                
                    try:
                        raw_x = float(tokens[1])
                        raw_y = float(tokens[2])
                        raw_z = float(tokens[3])
                        
                        if is_bohr:
                            raw_x *= 0.52917721
                            raw_y *= 0.52917721
                            raw_z *= 0.52917721
                            
                        step_types.append(z_val)
                        step_points.append([raw_x, raw_y, raw_z])
                    except (ValueError, IndexError):
                        pass

        # =====================================================================
        # 2. FREQUENCIES, INTENSITIES, AND VECTORS (relative modes starting at 0)
        # =====================================================================
        if stripped.startswith("Vibration") and ("Freq" in stripped or len(stripped.split()) >= 2):
            in_vib_block = True
            tokens = stripped.split()
            
            # Record the actual numbers for column counting
            current_modes = [int(t) for t in tokens[1:] if t.isdigit()]
            
            # Calculate the start point: it corresponds to the number of modes collected so far
            start_id_for_block = len(frequencies)
            relative_modes = [start_id_for_block + i for i in range(len(current_modes))]
            
            for r_id in relative_modes:
                if r_id not in modes_dict:
                    modes_dict[r_id] = []
                    
            atom_index = 0
            continue

        if in_vib_block:
            if "==>" in line or "Psi4 exiting" in line:
                in_vib_block = False
                continue

            tokens = stripped.split()
            if not tokens: 
                continue

            if "Freq" in tokens and "[cm^-1]" in tokens:
                for val_str in tokens[2:]:
                    if 'i' in val_str: # '123.456i'
                        clean_val = val_str.strip('i')
                        frequencies.append(-abs(float(clean_val)))
                    else:
                        frequencies.append(float(val_str))
                continue

            if "IR" in tokens and "activ" in tokens:
                for val_str in tokens[3:]:
                    intensities.append(float(val_str))
                continue

            # INDEX FIX FOR THE VECTOR SCAN:
            # tokens[0] is the ID (e.g. "1"), tokens[1] is the element (e.g. "C" or "CL")
            if len(tokens) >= 5 and tokens[0].isdigit():
                raw_sym = tokens[1].capitalize()
                match = re.match(r"^([A-Z][a-z]?)", raw_sym)
                sym = match.group(1) if match else raw_sym

                if sym in SYMBOL_TO_Z:
                    start_val_idx = 2
                    
                    for col_idx, real_mode_num in enumerate(current_modes):
                        r_id = start_id_for_block + col_idx  # zero-based key for your main program!
                        
                        if len(modes_dict[r_id]) <= atom_index:
                            modes_dict[r_id].append([0.0, 0.0, 0.0])
                        
                        try:
                            # Jede Mode belegt 3 Spalten (dx, dy, dz) nebeneinander
                            idx = start_val_idx + (col_idx * 3)
                            dx = float(tokens[idx])
                            dy = float(tokens[idx + 1])
                            dz = float(tokens[idx + 2])
                            modes_dict[r_id][atom_index] = [dx, dy, dz]
                        except (ValueError, IndexError):
                            pass
                    
                    atom_index += 1
                
            if stripped.startswith('---') and atom_index > 0:
                pass

    # Extract the 2D array of the stationary ground state (frame 0)
    final_points = trajectory_points[0] if len(trajectory_points) > 0 else np.zeros((0,3))

    return frequencies, modes_dict, intensities, list(atom_types), np.array(final_points, dtype=float), energies

def parse_pyscf_nics(file_path, bq_sym='Ghost:He'):
    """
    Parses both the full molecular geometry and the 3x3 GIAO-NMR shielding tensors
    from the text output of the custom OrbVista-PySCF NICS script.
    Converts the user-defined bq_sym strictly back to 'Bq' for internal OrbVista compliance.
    """
    raw_points = []
    raw_types = []
    total_energy = 0.0
    
    tensor_list = []
    nics_iso = []

    with open(file_path, 'r') as f:
        lines = f.readlines()

    num_lines = len(lines)
    idx = 0

    while idx < num_lines:
        line = lines[idx]
        
        # =====================================================================
        # 1. PARSE TOTAL ELECTRONIC ENERGY
        # =====================================================================
        if "Electronic convergence achieved. Energy:" in line or "Total Energy =" in line:
            try:
                total_energy = float(line.split()[-2])
            except (ValueError, IndexError):
                pass
            idx += 1

        # =====================================================================
        # 2. PARSE MOLECULE GEOMETRY BLOCK
        # =====================================================================
        elif "####   Molecule Geometry" in line:
            idx += 2 # Skip the header borders to reach coordinate lines
            while idx < num_lines:
                geo_line = lines[idx].strip()
                if "####" in geo_line or geo_line == "":
                    break # End of geometry block
                
                tokens = geo_line.split()
                if len(tokens) >= 4 and not tokens[0].startswith('-') and not tokens[0].isdigit():
                    sym = tokens[0]
                    
                    # === THE CRITICAL BQ SYNCHRONIZER ===
                    if sym == bq_sym:
                        sym = 'Bq'
                    else:
                        match = re.match(r"([A-Z][a-z]?)", sym)
                        sym = match.group(1) if match else sym
                    
                    z_val = SYMBOL_TO_Z.get(sym, 0)
                    
                    try:
                        coords = [float(tokens[1]), float(tokens[2]), float(tokens[3])]
                        raw_types.append(z_val)
                        raw_points.append(coords)
                    except ValueError:
                        pass
                idx += 1
            idx += 1 # Advance past the geometry end banner safely

        # =====================================================================
        # 3. PARSE NICS SHIELDING TENSORS AND ISOTROPIC VALUES
        # =====================================================================
        # FIX: This block is now perfectly indented at the root level of the while-loop!
        elif "####   NICS Results" in line:
            in_nics_section = True
            
            # Explicit forward iteration prevents any infinite while-loop hangs
            for offset in range(1, num_lines - idx):
                current_global_idx = idx + offset
                if current_global_idx >= num_lines:
                    break
                    
                res_line = lines[current_global_idx]
                stripped_res = res_line.strip()
                
                # Check for the true table footer end
                if "####" in stripped_res and len(tensor_list) > 0 and "NICS" not in stripped_res:
                    in_nics_section = False
                    break
                
                # Extract data blocks for the single Bq vertices
                if "Ghost Atom" in stripped_res and "at Angstrom" in stripped_res:
                    try:
                        current_iso = None
                        matrix_start_idx = None
                        
                        for lookahead in range(1, 15):
                            check_idx = current_global_idx + lookahead
                            if check_idx >= num_lines:
                                break
                            check_line = lines[check_idx].strip()
                            
                            if "Isotropic Shielding (sigma):" in check_line:
                                iso_val = float(check_line.split()[-2])
                                current_iso = -iso_val  # NICS = -isotropic
                                
                            if "Full 3x3 GIAO Tensor Matrix" in check_line:
                                matrix_start_idx = check_idx + 1

                        if current_iso is not None and matrix_start_idx is not None:
                            nics_iso.append(current_iso)
                            
                            r0_str = lines[matrix_start_idx].replace('[', '').replace(']', '').split()
                            r1_str = lines[matrix_start_idx+1].replace('[', '').replace(']', '').split()
                            r2_str = lines[matrix_start_idx+2].replace('[', '').replace(']', '').split()
                            
                            row0 = [float(x) for x in r0_str]
                            row1 = [float(x) for x in r1_str]
                            row2 = [float(x) for x in r2_str]
                            
                            tensor_matrix = np.array([row0, row1, row2])
                            tensor_list.append(tensor_matrix)
                            
                    except (ValueError, IndexError):
                        pass
            
            # Zaps the outer master loop cleanly into the parsed state
            idx = num_lines
            continue
            
        else:
            # Safe increment for standard lines to prevent frozen pointers
            idx += 1

    # Pack into single-frame list structures to match OrbVista's multi-step conventions
    atom_types_out = [np.array(raw_types, dtype=int)]
    atom_points_out = [np.array(raw_points)]
    energies_out = [total_energy]

    return atom_types_out, atom_points_out, energies_out, tensor_list, nics_iso

def generate_vibration_trajectory(base_points, displacement_vectors, amplitude=0.4, steps=12):
    """
    Generates a synthetic sinusoidal trajectory from a static geometry and a displacement vector
    as a list of flat 2D arrays (Nx3).
    """
    # Safety check: we fetch the actual 2D array of the base geometry.
    # If base_points is still nested in a trajectory list [0], flatten it out.
    if isinstance(base_points, list):
        base_points = np.array(base_points[0], dtype=float)
    else:
        base_points = np.array(base_points, dtype=float)
        
    # If the array unexpectedly had an artificial 3D dimension (1, N, 3), 
    # we force it back here rigorously to the true 2D form (N, 3)!
    if base_points.ndim == 3:
        base_points = base_points[0]
        
    num_atoms = base_points.shape[0]
    traj_steps = []
    
    # A full vibration from 0 to 2*PI in 'steps' increments
    for s in range(steps):
        phase = (s / steps) * 2.0 * np.pi
        factor = amplitude * np.sin(phase)
        
        # A fresh, isolated coordinate block for this exact step (frame)
        step_coords = []

        for i in range(num_atoms):
            # We reliably extract the 3D coordinate of the i-th atom as [X, Y, Z]
            orig_coord = base_points[i, :3]
            disp_vec = np.array(displacement_vectors[i], dtype=float)[:3]
            
            # Compute the new displaced 3D coordinate
            new_coord = orig_coord + factor * disp_vec
            step_coords.append(new_coord)
            
        # Package the finished block as a separate 2D NumPy array (shape: Nx3)
        # This guarantees exactly two square brackets [[ per frame!
        traj_steps.append(np.array(step_coords, dtype=float))
        
    return traj_steps  # Returns a perfect list of real 2D arrays
