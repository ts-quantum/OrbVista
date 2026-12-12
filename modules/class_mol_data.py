import os, re
import numpy as np
import pyvista as pv
import pyscf.tools.molden as molden_tools
from pyscf import data, lib, gto
from cclib.io import ccread
import pickle, gzip

from modules.output_parser import (parse_orca_output, parse_nwchem_output, 
                           parse_orca_frequencies_2, parse_nwchem_frequencies_2, 
                           zmatrix_to_cartesian,
                           parse_mopac_arc, parse_mopac_out, parse_mopac_frequencies,
                           create_z_matrix_dict,
                           parse_psi4_output, parse_psi4_frequencies,
                           parse_nwchem_nics, parse_orca_nics, parse_pyscf_nics
                           )

from modules.sym_to_z import SYMBOL_TO_Z
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}

from PySide6.QtWidgets import QDialog, QVBoxLayout, QLabel, QComboBox, QDialogButtonBox

class NicsImportDialog(QDialog):
    def __init__(self, detected_solver="unknown", parent=None):
        super().__init__(parent)
        self.setWindowTitle("NICS Symbol Detection")
        
        layout = QVBoxLayout(self)
        layout.addWidget(QLabel("Which symbol was used for NICS probe points (Bq atoms)?"))
        
        # An editable ComboBox allows both selection AND custom text input
        self.combo = QComboBox()
        self.combo.setEditable(True)
        
        # default values for different QC Software
        defaults = ["Bq", "He", "bqH", "Gh", "Ghost:He"]
        
        if detected_solver == "ORCA":
            # He as default for ORCA
            defaults = ["He", "Bq", "bqH", "Gh", "GHOST-He"]
        elif detected_solver == "NWChem":
            # bqH as default for NWChem
            defaults = ["bq", "Bq", "He", "Gh", "GHOST-He"]
        elif detected_solver == "PySCF":
            defaults = ["GHOST-He", "He", "Bq", "bqH", "Gh"]
            
        self.combo.addItems(defaults)
        layout.addWidget(self.combo)
        
        # OK and Cancel Buttons
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        
    def get_selected_symbol(self):
        return self.combo.currentText().strip()

class MoleculeData:
    def __init__(self, *,  name=None, type=None, energies=None,
                 atoms=None, grid=None, atom_points=None, atom_types=None,
                 mol=None, mo_energy=None, mo_coeff=None, mo_occ=None,
                 orb_labels=None, spin=None, grid_values=None, surf_mesh=None,
                 grid_indices=None, frequencies=None, modes=None, types=None, 
                 points=None, en=None, intensities=None, tensor_list= None, nics_iso=None,
                 esp_link=None, is_gpaw=False, nics_stack=None
                 ):
        self.name = name
        self.atom_points = atom_points # set of coordinates per frame
        self.atom_types = atom_types # set of types per frame
        self.energies = energies or [] # energy per frame
        self.atoms=atoms
        self.grid=grid
        self.type=type
        self.mol=mol
        self.mo_energy=mo_energy
        self.mo_coeff=mo_coeff
        self.mo_occ=mo_occ
        self.orb_labels=orb_labels
        self.spin=spin
        self.grid_values = grid_values
        self.surf_mesh = surf_mesh
        self.grid_indices = grid_indices
        self.frequencies = frequencies
        self.modes = modes
        self.types = types
        self.points = points
        self.en = en
        self.intensities = intensities
        self.tensor_list = tensor_list
        self.nics_iso = nics_iso
        self.esp_link = esp_link
        self.is_gpaw = is_gpaw
        self.nics_stack = nics_stack

    @classmethod
    def from_xyz(cls, filepath):
        base = os.path.basename(filepath)
        atom_types = []
        atom_points = []
        energies = []
        
        with open(filepath, 'r') as f:
            lines = f.readlines()

        cursor = 0
        while cursor < len(lines):
            line = lines[cursor].strip()
            if not line:
                cursor += 1
                continue
                
            try:
                num_atoms = int(line)
                # --- Extract Energy from second line
                comment = lines[cursor + 1].strip()
                # Searches for float number also for scientific notation "E"
                energy_match = re.search(r"[-+]?\d*\.\d+([eE][-+]?\d+)?", comment)
                #energy_val = float(energy_match.group(0)) 
                if energy_match: 
                    energy_val = float(energy_match.group(0))
                else:
                    energy_val = 0.0
                energies.append(energy_val)

                # Read Atoms and Coordinates
                block = lines[cursor + 2 : cursor + 2 + num_atoms]
                types = []
                coords = []
                for entry in block:
                    parts = entry.split()
                    if len(parts) < 4: continue
                    symbol = parts[0].capitalize()
                    at_num = SYMBOL_TO_Z.get(symbol, 0)
                    types.append(at_num) 
                    coords.append([float(x) for x in parts[1:4]])

                atom_types.append(np.array(types))
                atom_points.append(np.array(coords))
                cursor += num_atoms + 2
                
                np_types = np.array(types)
                c_count = np.sum(np_types == 6)
                h_count = np.sum(np_types == 1)
                org_frac = (c_count + h_count) / num_atoms
                has_heavy_metal = np.any(np_types > 20)

                if org_frac < 0.2 and (num_atoms >= 32 or has_heavy_metal):
                    is_gpaw = True
                else:
                    is_gpaw = False

            except (ValueError, IndexError):
                break

        return cls(type='xyz', name=base, atom_types=atom_types, 
                   atom_points=atom_points, energies=energies, is_gpaw=is_gpaw)

    @classmethod
    def from_zma(cls, filepath):
        base = os.path.basename(filepath)
        with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
            content = f.read()
        
        atom_types = []
        atom_points = []
        energies = []
        
        # Extract energy from the ARC header (kcal/mol).
        energy_match = re.search(r"HEAT\s+=\s+(-?\d+\.\d+)", content)
        energies.append(float(energy_match.group(1)) if energy_match else 0.0)

        geo_block = content
    
        lines = geo_block.split('\n')
    
        zmatrix_data, step_types = create_z_matrix_dict(lines)

        if zmatrix_data:
            # Apply the mathematically corrected three-point transformation.
            flat_cartesian_points = zmatrix_to_cartesian(zmatrix_data)
            atom_points.append(flat_cartesian_points)
            atom_types = step_types
            sync_types = [np.array(atom_types, dtype=int).flatten() for _ in range(len(atom_points))]
            sync_points = [np.array(atom_points[i], dtype=float) for i in range(len(atom_points))]

        return cls(type='xyz', name=base, atom_types=sync_types, atom_points=sync_points, energies=energies)

    @classmethod
    def from_log(cls, filepath):
        ext = os.path.splitext(filepath)[1].lower()
        base = os.path.basename(filepath)
        atom_types = []
        atom_points = []
        energies = []
    
        if ext in ['.out', '.log', '.arc']:
            with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
                lines = f.read()
            # ---- ORCA BRANCH ----
            if "O R C A" in lines or "ORCA" in lines:
                has_freq = "VIBRATIONAL FREQUENCIES" in lines 
                has_opt = "GEOMETRY OPTIMIZATION CYCLE" in lines #or "CARTESIAN COORDINATES (A.U.)" in lines
                has_nics = "Total shielding tensor (ppm):" in lines or "CHEMICAL SHIELDING SUMMARY" in lines

                if has_opt and has_freq and not has_nics: 
                    atom_types, atom_points, energies = parse_orca_output(filepath)
                    frequencies, modes_dict, inten, _, _, _ = parse_orca_frequencies_2(filepath)
                    #eliminate last redundant step
                    atom_types = [np.array(t, dtype=int).flatten() for t in atom_types][:-1]
                    atom_points = [atom_points[i] for i in range(len(atom_points))][:-1]
                    energies = energies[:-1]  
                    # Use the last optimization point as the basis for frequency data.
                    types = atom_types[-1]
                    points = atom_points[-1]
                    en = energies[-1]
                    synchronized_atom_types = [np.array(types, dtype=int).flatten()]
                    synchronized_atom_points = [np.array(points, dtype=float)]

                    return cls(
                                        name=[base, base],
                                        type=['opt', 'freq'], 
                                        atom_types=[atom_types, synchronized_atom_types ],
                                        atom_points=[atom_points, synchronized_atom_points ],
                                        energies=[energies, en],
                                        frequencies=['', frequencies],
                                        modes=['', modes_dict],
                                        types=['', types],
                                        points=['', points],
                                        en=['' ,en],
                                        intensities=['',inten]
                                    )
                
                elif has_freq and not has_opt and not has_nics:

                    frequencies, modes_dict, intensities, types, points, en = parse_orca_frequencies_2(filepath)
                    
                    # 1. Store the geometry as a single step (frame 0)
                    # in an outer list to enforce a consistent structure.
                    synchronized_atom_types = [np.array(types, dtype=int).flatten()]
                    synchronized_atom_points = [np.array(points, dtype=float)]
                    
                    # 2. Protect against invalid energy data:
                    # If 'en' is a list of energy values, use the first entry.
                    if isinstance(en, (list, np.ndarray)):
                        single_energy = float(en[0]) if len(en) > 0 else 0.0
                    else:
                        try:
                            single_energy = float(en)
                        except (ValueError, TypeError):
                            single_energy = 0.0 # Safe fallback if no energy was found.

                    synchronized_energies = [single_energy]

                    return cls(
                        name=base, # Keep the name consistent for the steps.
                        type='freq',
                        atom_types=synchronized_atom_types,   
                        atom_points=synchronized_atom_points, 
                        energies=synchronized_energies,       
                        frequencies=frequencies, 
                        modes=modes_dict, 
                        types=types, 
                        points=points, 
                        en=en, 
                        intensities=intensities
                    )

                elif has_opt and not has_freq and not has_nics:
                    atom_types, atom_points, energies = parse_orca_output(filepath)
                    # eliminate last redundant step; no slicing for Single Points
                    slice_end = -1 if len(atom_types) > 1 else None
                    synchronized_atom_types = [np.array(t, dtype=int) for t in atom_types][:slice_end]
                    synchronized_atom_points = atom_points[:slice_end]
                    energies = energies[:slice_end]
                    return cls(
                        name=base, 
                        type='opt',
                        atom_types=synchronized_atom_types, 
                        atom_points=synchronized_atom_points, 
                        energies=energies
                    )
                elif has_nics:
                    # get user 'Bq' NICS symbol
                    dialog = NicsImportDialog(detected_solver="ORCA", parent=None)
                    if dialog.exec() == QDialog.DialogCode.Accepted:
                        nics_symbol = dialog.get_selected_symbol()
                    # conversion of 'nics_symbol' to 'Bq' in 'parse_orca_output'
                    atom_types, atom_points, energies = parse_orca_output(filepath, bq_sym=nics_symbol)

                    # eliminate last redundant step; no slicing for Single Points
                    slice_end = -1 if len(atom_types) > 1 else None
                    synchronized_atom_types = [np.array(t, dtype=int) for t in atom_types][:slice_end]

                    synchronized_atom_points = atom_points[:slice_end]
                    energies = energies[:slice_end]
                    tensor_list, nics_iso = parse_orca_nics(filepath, bq_sym=nics_symbol)
                    return cls(
                        name=base, 
                        type='nics',
                        atom_types=synchronized_atom_types, 
                        atom_points=synchronized_atom_points, 
                        energies=energies,
                        tensor_list=tensor_list,
                        nics_iso=nics_iso
                    )
            # --- NWCHEM BRANCH ---
            elif "Northwest Computational Chemistry Package" in lines or "NWChem" in lines:
                # Check whether both tasks are present in the file.
                has_nw_freq = "NORMAL MODE EIGENVECTORS" in lines or "Projected Frequencies" in lines
                #has_nw_opt = "Geometry Optimization" in lines or "Output coordinates in angstroms" in lines
                has_nw_opt = "Geometry Optimization" in lines 
                has_nw_nics = "Total Shielding Tensor" in lines or "isotropic =" in lines # NMR/NICS File detected
                # CASE A: Combined NWChem job (OPT + FREQ).
                if has_nw_opt and has_nw_freq and not has_nw_nics:
                    atom_types, atom_points, energies = parse_nwchem_output(filepath)
                    frequencies, modes_dict, intensities, _, _, _ = parse_nwchem_frequencies_2(filepath)

                    atom_types = atom_types[1:-1]
                    atom_types = [np.array(t, dtype=int).flatten() for t in atom_types]
                    atom_points = atom_points[1:-1]
                    energies = energies[1:-1]
                    
                    # Extract the last optimization point as the basis for frequency data.
                    types = atom_types[-1]
                    points = atom_points[-1]
                    en = energies[-1]
                    
                    # Store these as fixed one-element lists for frame 0 in the frequency object.
                    synchronized_atom_types = [np.array(types, dtype=int).flatten()]
                    synchronized_atom_points = [np.array(points, dtype=float)]
                    
                    return cls(
                        name=[base, base],
                        type=['opt', 'freq'], 
                        atom_types=[atom_types, synchronized_atom_types],
                        atom_points=[atom_points, synchronized_atom_points],
                        energies=[energies, en],
                        frequencies=['', frequencies],
                        modes=['', modes_dict],
                        types=['', types],
                        points=['', points],
                        en=['', en],
                        intensities=['',intensities]
                    )
                # CASE B: Frequency-only NWChem job.
                elif has_nw_freq and not has_nw_opt and not has_nw_nics:
                    frequencies, modes_dict, intensities, types, points, en = parse_nwchem_frequencies_2(filepath)
                    
                    synchronized_atom_types = [np.array(types, dtype=int).flatten()]
                    synchronized_atom_points = [points] if points.ndim == 2 else points
                    
                    return cls(
                        name=base, type='freq',
                        frequencies=frequencies, modes=modes_dict,
                        types=types, points=points, en=en,
                        atom_types=synchronized_atom_types, 
                        atom_points=synchronized_atom_points, 
                        energies=en,
                        intensities=intensities
                    )
                # CASE C: Geometry-only NWChem optimization.
                elif has_nw_opt and not has_nw_freq and not has_nw_nics:
                    atom_types, atom_points, energies = parse_nwchem_output(filepath)
                    if len(atom_types) > 1:  # no slicing for Single Points!
                        atom_types = atom_types[1:-1]
                        atom_points = atom_points[1:-1]
                        energies = energies[1:-1]

                    synchronized_atom_types = [np.array(t, dtype=int).flatten() for t in atom_types]
                    synchronized_atom_points = [atom_points[i] for i in range(len(atom_points))]

                    return cls(
                        name=base, type='opt',
                        atom_types=synchronized_atom_types, atom_points=synchronized_atom_points, energies=energies
                    )
                # CASE D: NICS File
                elif has_nw_nics:
                    # get user 'Bq' NICS symbol
                    dialog = NicsImportDialog(detected_solver="NWChem", parent=None)
                    if dialog.exec() == QDialog.DialogCode.Accepted:
                        nics_symbol = dialog.get_selected_symbol()
                    # conversion of 'nics_symbol' to 'Bq' in 'parse_orca_output'
                    atom_types, atom_points, energies = parse_nwchem_output(filepath, bq_sym=nics_symbol)
                    if len(atom_types) > 1:  # no slicing for Single Points!
                        atom_types = atom_types[1:-1]
                        atom_points = atom_points[1:-1]
                        energies = energies[1:-1]

                    synchronized_atom_types = [np.array(t, dtype=int).flatten() for t in atom_types]
                    synchronized_atom_points = [atom_points[i] for i in range(len(atom_points))]

                    tensor_list, nics_iso = parse_nwchem_nics(filepath)
                    return cls(
                        name=base, type='nics',
                        atom_types=synchronized_atom_types, atom_points=synchronized_atom_points, energies=energies,
                        tensor_list=tensor_list, nics_iso=nics_iso
                    )       
            # --- MOPAC BRANCH ----
            elif "MOPAC" in lines or "MASS-WEIGHTED COORDINATE" in lines:
                if "MASS-WEIGHTED COORDINATE" in lines:
                    # This is a MOPAC FORCE (frequency) file.
                    frequencies, modes_dict, intensities, types, points, en = parse_mopac_frequencies(filepath)
                    
                    sync_types = [np.array(types, dtype=int).flatten()]
                    sync_points = [points] if points.ndim == 2 else points
                    
                    return cls(
                        name=base, type='freq',
                        frequencies=frequencies, modes=modes_dict, intensities=intensities,
                        types=types, points=points, en=en,
                        atom_types=sync_types, atom_points=sync_points, energies=en
                    )
                else:
                    if ext == '.arc':
                        atom_types, atom_points, energies = parse_mopac_arc(filepath)
                    else:
                        atom_types, atom_points, energies = parse_mopac_out(filepath)
                        
                    if not atom_types:
                        return None
                    
                    # Package the data in the unified Qt/NumPy trajectory format.
                    sync_types = [np.array(atom_types, dtype=int).flatten() for _ in range(len(atom_points))]
                    sync_points = [np.array(atom_points[i], dtype=float) for i in range(len(atom_points))]
                    
                    return cls(
                        name=base, 
                        type='opt', # Treat it as an optimization trajectory in the GUI.
                        atom_types=sync_types, 
                        atom_points=sync_points, 
                        energies=energies
                    ) 
            # --- Psi4 BRANCH ----
            elif "Psi4" in lines or "==> Geometry <==" in lines or "Step    Total Energy" in lines or "==> Harmonic Vibrational Analysis <==" in lines:
                has_psi4_freq = "Vibrational Frequencies [cm^-1]" in lines or "Vibrational Analysis" in lines
                has_psi4_opt = "Geometry Convergence" in lines or "Step    Total Energy" in lines
                if has_psi4_opt and not has_psi4_freq:
                    atom_types, atom_points, energies = parse_psi4_output(filepath)
                    synchronized_atom_types = [np.array(t, dtype=int) for t in atom_types]
                    synchronized_atom_points = [atom_points[i] for i in range(len(atom_points))]
                    energies = energies

                    return cls(
                        name=base, 
                        type='opt',
                        atom_types=synchronized_atom_types, 
                        atom_points=synchronized_atom_points, 
                        energies=energies
                    )
                elif not has_psi4_opt and has_psi4_freq:
                    frequencies, modes_dict, intensities, types, points, en = parse_psi4_frequencies(filepath)
                    
                    sync_types = [np.array(types, dtype=int).flatten()]
                    sync_points = [points] if points.ndim == 2 else points

                    return cls(
                        name=base, type='freq',
                        frequencies=frequencies, modes=modes_dict, intensities=intensities,
                        types=types, points=points, en=en,
                        atom_types=sync_types, atom_points=sync_points, energies=en
                    )
                elif has_psi4_opt and has_psi4_freq:
                    # 1. Call the individual parsers directly.
                    atom_types, atom_points, energies_opt = parse_psi4_output(filepath)
                    frequencies, modes_dict, intensities, _, _, en_freq = parse_psi4_frequencies(filepath)

                    # freq parser does not reliably find optimized Geometry!
                    # use last atom_points from opt parser
                    types = atom_types[-1]
                    points = atom_points[-1]
                    # 2. Prepare the frequency geometry for frame 0.
                    # points is the static (N,3) array returned by the frequency parser.
                    sync_freq_types = [np.array(types, dtype=int).flatten()]
                    sync_points = [points] if points.ndim == 2 else points
                    
                    # 3. Pass through the combined package directly without slicing.
                    return cls(
                        name=[base, base],
                        type=['opt', 'freq'], 
                        atom_types=[atom_types, sync_freq_types],
                        atom_points=[atom_points, sync_points],
                        energies=[energies_opt, en_freq],
                        frequencies=['', frequencies],
                        modes=['', modes_dict],
                        types=['', types],
                        points=['', points],
                        en=['', en_freq],
                        intensities=['', intensities]
                    )
            # --- PySCF NICS -----
            elif "PySCF NICS Calculation" in lines or "OrbVista" in lines:
                # get user 'Bq' NICS symbol
                dialog = NicsImportDialog(detected_solver="PySCF", parent=None)
                if dialog.exec() == QDialog.DialogCode.Accepted:
                    nics_symbol = dialog.get_selected_symbol()
                # Directly parse geometry, energies and tensors in one clean sweep!
                atom_types, atom_points, energies, tensor_list, nics_iso = parse_pyscf_nics(filepath, bq_sym=nics_symbol)

                # Wrap and synchronize the datatype layouts for the 2D/3D Slicing core
                synchronized_atom_types = [np.array(t, dtype=int).flatten() for t in atom_types]
                synchronized_atom_points = [atom_points[i] for i in range(len(atom_points))]

                return cls(
                    name=base, type='nics',
                    atom_types=synchronized_atom_types, atom_points=synchronized_atom_points, energies=energies,
                    tensor_list=tensor_list, nics_iso=nics_iso
                )
            else:
                return cls(
                    name="error"
                )
        else:
            return cls(
                name="error"
            )
            
        # Solid State DFT dens and esp cubes
    
    @classmethod
    def from_gpaw_cube(cls, filepath):
        atom_types = []
        atom_points = []
        energies = []

        bohr_to_angstrom = 0.529177
        # Factor to convert from bohr^3 to angstrom^3 for volumetric data
        bohr3_to_angstrom3 = 1.0 / (bohr_to_angstrom**3) 
        fname = os.path.basename(filepath)
        
        with open(filepath, 'r') as f:
            lines = f.readlines()
            
        line3 = lines[2].split()
        num_atoms = abs(int(line3[0]))
        origin = np.array([float(x) for x in line3[1:4]]) * bohr_to_angstrom

        # read voxel matrix and grid shape
        voxel_matrix = np.zeros((3, 3))
        grid_shape = []
        for i in range(3):
            parts = lines[3 + i].split()
            grid_shape.append(int(parts[0]))
            voxel_matrix[i] = np.array([float(x) for x in parts[1:4]]) * bohr_to_angstrom

        # read atoms and coordinates
        points = []
        types = []
        for i in range(6, 6 + num_atoms):
            parts = lines[i].split()
            types.append(int(parts[0]))
            points.append([float(x) * bohr_to_angstrom for x in parts[2:5]])
        
        atom_points.append(np.array(points))
        atom_types.append(np.array(types))
        energies.append(0.0)  # Placeholder for energy, as it's not provided in the cube file

        # parse the grid values from the remaining lines
        data_words = []
        for line in lines[6 + num_atoms:]:
            data_words.extend(line.split())
        
        # make array and reshape to grid shape, then convert to Angstrom^3
        grid_values = np.array(data_words, dtype=float).reshape(grid_shape) * bohr3_to_angstrom3

            # --- FIX: create a meshgrid of integer indices and transform them to real space using the voxel matrix ---
        # use np.arange to create index arrays for each dimension
        a = np.arange(grid_shape[0])
        b = np.arange(grid_shape[1])
        c = np.arange(grid_shape[2])
        
        # create a meshgrid of indices for the 3D grid
        A, B, C = np.meshgrid(a, b, c, indexing='ij')
        points = np.stack([A, B, C], axis=-1)
        
        # multiply the index grid (Voxel Indices) by the voxel matrix to get real space coordinates, then add the origin
        # this transforms the grid indices into real space coordinates in Angstroms
        real_points = np.dot(points, voxel_matrix) + origin
        
        # create a PyVista StructuredGrid using the real space coordinates
        grid = pv.StructuredGrid(real_points[..., 0], real_points[..., 1], real_points[..., 2])
 
        # 'F'-Order makes sure the data is flattened in column-major order, which is often required for volumetric data in PyVista.
        grid['scalars'] = grid_values.flatten(order='F')

        return cls(
            name=fname,
            atom_points=atom_points,
            atom_types=np.array(atom_types),
            energies=energies,
            grid=grid,
            grid_values=grid_values,
            is_gpaw=True
        )

    @classmethod
    def from_cube(cls, filepath):
        atom_types = []
        atom_points = []
        energies = []

        bohr_to_angstrom = 0.529177
        fname = os.path.basename(filepath)
        
        with open(filepath, 'r') as f:
            lines = f.readlines()
        # Line 3: Number of Atoms and Origin
        line3 = lines[2].split()
        num_atoms = abs(int(line3[0]))
        # convert origin in cube file (bohr to angstrom)
        origin = np.array([float(x) for x in line3[1:4]]) * bohr_to_angstrom
        # Lines 4, 5, 6: Spacing for x, y, z
        # assumption: orthogonal grid
        spacing_x = float(lines[3].split()[1]) * bohr_to_angstrom
        spacing_y = float(lines[4].split()[2]) * bohr_to_angstrom
        spacing_z = float(lines[5].split()[3]) * bohr_to_angstrom
        spacing = [spacing_x, spacing_y, spacing_z]

        # read atoms from line 7 following
        points = []
        types = []
        for i in range(6, 6 + num_atoms):
            parts = lines[i].split()
            types.append(int(parts[0]))
            points.append([float(x) * bohr_to_angstrom for x in parts[2:5]])
        
        atom_points.append(np.array(points))
        atom_types.append(np.array(types))
        energies.append(0.0)  # Placeholder for energy, as it's not provided in the cube file

        # read grid via PyVista, but replace geometry
        reader = pv.get_reader(filepath)
        grid = reader.read(grid=True)
        
        # alignment
        grid.origin = origin
        grid.spacing = spacing

        return cls(
            name=fname,
            atom_points=atom_points,
            atom_types=np.array(atom_types),
            energies=energies,
            grid=grid
        )

    @classmethod
    def from_molden(cls, filepath):
        atom_types = []
        atom_points = []
        
        short_name = os.path.basename(filepath)
        mol, mo_energy, mo_coeff, mo_occ, orb_labels, spin = molden_tools.load(filepath)
        mol.build()
        points = mol.atom_coords() * 0.529177 
        types = [data.elements.charge(mol.atom_symbol(i))
                        for i in range(mol.natm)]
        atom_types.append(np.array(types))
        atom_points.append(np.array(points))
        return cls(
            name=short_name, 
            atom_points=atom_points,
            atom_types=atom_types,
            energies=[0.0],  # Placeholder for energy, as it's not provided in the molden file
            type="molden",
            mol=mol,
            mo_energy=mo_energy,
            mo_coeff=mo_coeff,
            mo_occ=mo_occ,
            orb_labels=orb_labels,
            spin=spin
        )

    @classmethod
    def fix_fchk_format(cls,filepath):
        import re
        import io    
        with open(filepath, 'r') as f:
            lines = f.readlines()
        fixed_lines = []
        for line in lines:
            # check and repair all lines containing data (if necessary)
            if line.startswith(" "):
                # look for number followed by sign (no e/E)
                # e.g.: 0.123-4.567 -> 0.123 -4.567
                line = re.sub(r'(\d)([+-]\d\.)', r'\1 \2', line)
                # Special case for 'lost' spaces with extreme exponents.
                # e.g.: 5.78e-02-4.48e-149 -> 5.78e-02 -4.48e-149
                line = re.sub(r'(e[+-]\d{2,3})([+-]\d\.)', r'\1 \2', line)
                
            fixed_lines.append(line)
            
        return io.StringIO("".join(fixed_lines))

    @classmethod
    def from_fchk(cls, filepath):
        atom_types = []
        atom_points = []
        # Apply fix
        fixed_file_stream = MoleculeData.fix_fchk_format(filepath)
        # 1. load data with cclib 
        data = ccread(fixed_file_stream)
        
        # 2. manually build PySCF molecule
        mol = gto.Mole()
        # Atoms from cclib (atomnos = atomic number, atomcoords in Angström)
        mol.atom = [[data.atomnos[i], data.atomcoords[-1][i]] for i in range(data.natom)]
        
        mol.basis = data.metadata.get('basis_set')

        mol.charge = data.charge
        mol.spin = data.mult - 1
        
        mol.cart = True 
        mol.build()

        n_ao_fchk = data.mocoeffs[0].shape[1]
        
        if mol.nao != n_ao_fchk:
            mol.cart = False
            mol.build()
            if mol.nao != n_ao_fchk:
                print(f"critical: Basis-Mismatch! PySCF AOs: {mol.nao}, FCHK AOs: {n_ao_fchk}")

        # 4. Data Extraction (Alpha/Beta Handling)
        is_uhf = len(data.homos) == 2
        if is_uhf:
            mo_coeff = [m.T for m in data.mocoeffs] # Transpose for (AO, MO)
            mo_energy = data.moenergies
            # Generate Occupation
            mo_occ = [np.zeros(len(e)) for e in mo_energy]
            mo_occ[0][:data.homos[0]+1] = 1.0
            mo_occ[1][:data.homos[1]+1] = 1.0
            orb_labels = [[f"Alpha MO {i}" for i in range(len(mo_energy[0]))],
                        [f"Beta MO {i}" for i in range(len(mo_energy[1]))]]
        else:
            mo_coeff = data.mocoeffs[0].T
            mo_energy = data.moenergies[0]
            mo_occ = np.zeros(len(mo_energy))
            mo_occ[:data.homos[0]+1] = 2.0
            orb_labels = [f"MO {i}" for i in range(len(mo_energy))]

        points = data.atomcoords[-1]
        types = data.atomnos.tolist()
        atom_types.append(np.array(types))
        atom_points.append(np.array(points))
        return cls(
            name=os.path.basename(filepath),
            atom_points=atom_points,
            atom_types=atom_types,
            energies=[0.0],
            type="molden",  #fchk
            mol=mol,
            mo_energy=mo_energy,
            mo_coeff=mo_coeff,
            mo_occ=mo_occ,
            orb_labels=orb_labels,
            spin=mol.spin
        )

    @classmethod
    def load_bdf(cls, filename):
        """Loads and decompresses the binary checkpoint directly back into memory within milliseconds."""
        with gzip.open(filename, 'rb') as f:
            return pickle.load(f) 