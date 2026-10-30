import pyvista as pv
pv.global_theme.allow_empty_mesh = True
import numpy as np
from pyscf import lib, dft, scf 
from PySide6.QtCore import QThread, Signal

import matplotlib
matplotlib.use('QtAgg')
import matplotlib.pyplot as plt
from matplotlib import colormaps
from PySide6 import QtWidgets, QtGui, QtCore
class ColormapDelegate(QtWidgets.QStyledItemDelegate):
    def paint(self, painter, option, index):
        # Basic Options (Background, Focus)
        self.initStyleOption(option, index)
        painter.save()
        # 1. Background
        option.widget.style().drawControl(QtWidgets.QStyle.CE_ItemViewItem, option, painter, option.widget)
        # 2. retriece data
        cmap_name = index.data(QtCore.Qt.DisplayRole)
        #PyQt6:
        #cmap_name = index.data(QtCore.Qt.ItemDataRole.DisplayRole)
        cmap = plt.get_cmap(cmap_name)
        # 3. draw colorbar
        rect = option.rect
        bar_width = 60
        margin = 5
        # Gradient (0.0 bis 1.0)
        gradient_rect = QtCore.QRect(rect.left() + margin, rect.top() + 2, bar_width, rect.height() - 4)
        grad = QtGui.QLinearGradient(gradient_rect.topLeft(), gradient_rect.topRight())
        # Generate support points for the gradient from Matplotlib.
        for x in np.linspace(0, 1, 10):
            rgba = cmap(x)
            color = QtGui.QColor.fromRgbF(rgba[0], rgba[1], rgba[2])
            grad.setColorAt(x, color)
        painter.fillRect(gradient_rect, grad)
        # 4. Text next to colorbar
        text_rect = QtCore.QRect(gradient_rect.right() + 10, rect.top(), rect.width() - bar_width - 20, rect.height())
        painter.drawText(text_rect, QtCore.Qt.AlignVCenter, cmap_name)
        #PyQt6
        #painter.drawText(text_rect, QtCore.Qt.AlignmentFlag.AlignVCenter, cmap_name)
        painter.restore()

# Molecule Structure Drawing
from collections import defaultdict
cpk_colors = defaultdict(lambda: "magenta")
cpk_colors.update({
    # --- 0. Dummy / Ghost / Special Atoms ---
    -3: "#DBF568F7", # Gh
    -2: "#B4C287F7", # Da
    -1: "#E9778AF7", # X
     0: "#15FBFBF7", # Bq

    # --- Period 1 ---
     1: "white",       # H
     2: "#D9FFFF",     # He (Helium - light blue/whitish)

    # --- Period 2 ---
     3: "#CC80FF",     # Li (Lithium - violet)
     4: "#C2FF00",     # Be (Beryllium - light green)
     5: "pink",        # B
     6: "gray",        # C
     7: "blue",        # N
     8: "red",         # O
     9: "orange",      # F
    10: "#B3E3F5",     # Ne (Neon - light blue)

    # --- Period 3 ---
    11: "#DEE219B0",   # Na
    12: "darkgreen",   # Mg
    13: "#BFA6A6",     # Al (Aluminium - silver-pink)
    14: "darkgrey",    # Si
    15: "brown",       # P
    16: "yellow",      # S
    17: "green",       # Cl
    18: "#80E1E6",     # Ar (Argon)

    # --- Period 4 (including transition metals) ---
    19: "#8F40D4",     # K (Potassium - violet)
    20: "#3DFF00",     # Ca (Calcium - light green)
    21: "#E6E6E6",     # Sc (Scandium)
    22: "gray",        # Ti (Titanium)
    23: "#A6A6AB",     # V (Vanadium)
    24: "darkcyan",    # Cr
    25: "#9C7AC7",     # Mn (Manganese)
    26: "darkorange",  # Fe
    27: "royalblue",   # Co
    28: "silver",      # Ni
    29: "chocolate",   # Cu
    30: "#7D80B2",     # Zn (Zinc)
    31: "#C28F8F",     # Ga (Gallium)
    32: "#668F8F",     # Ge (Germanium)
    33: "#BD80E3",     # As (Arsenic)
    34: "#FFA100",     # Se (Selenium)
    35: "darkred",     # Br
    36: "#5CB8D1",     # Kr (Krypton)

    # --- Period 5 ---
    37: "#702EB0",     # Rb (Rubidium)
    38: "#00FF00",     # Sr (Strontium)
    39: "#94FFFF",     # Y (Yttrium)
    40: "cadetblue",   # Zr
    41: "#73C2C9",     # Nb (Niobium)
    42: "#54B5B5",     # Mo (Molybdenum)
    43: "#3B9E9E",     # Tc (Technetium)
    44: "teal",        # Ru
    45: "deeppink",    # Rh
    46: "#006985",     # Pd (Palladium)
    47: "#E6E6E6",     # Ag (Silver)
    48: "#FFD98F",     # Cd (Cadmium)
    49: "#A67573",     # In (Indium)
    50: "#668080",     # Sn (Tin)
    51: "#9E51BA",     # Sb (Antimony)
    52: "#D47A00",     # Te (Tellurium)
    53: "darkviolet",  # I
    54: "#429EB0",     # Xe (Xenon)

    # --- Period 6 (including lanthanides & heavy metals) ---
    55: "#57178F",     # Cs (Caesium)
    56: "#00C200",     # Ba (Barium)
    57: "#70D4FF",     # La (Lanthanum)
    58: "#ffffc7",     # Ce (Cerium)
    59: "#d9ffc7",     # Pr (Praseodymium)
    60: "#c7ffc7",     # Nd (Neodymium)
    61: "#c7ffab",     # Pm (Promethium)
    62: "#c7ff8f",     # Sm (Samarium)
    63: "#c7ff66",     # Eu (Europium)
    64: "#c7ff3d",     # Gd (Gadolinium)
    65: "#c7ff17",     # Tb (Terbium)
    66: "#a3ff00",     # Dy (Dysprosium)
    67: "#b3e300",     # Ho (Holmium)
    68: "#00d900",     # Er (Erbium)
    69: "#00b500",     # Tm (Thulium)
    70: "#009c00",     # Yb (Ytterbium)
    71: "#008200",     # Lu (Lutetium)
    72: "#4dc2ff",     # Hf (Hafnium)
    73: "#4da6ff",     # Ta (Tantalum)
    74: "#0B0846CD",   # W
    75: "#2677ff",     # Re (Rhenium)
    76: "#2645ff",     # Os (Osmium)
    77: "#1715d4",     # Ir (Iridium)
    78: "lightgrey",   # Pt
    79: "#ffd123",     # Au (Gold)
    80: "#b8b8d1",     # Hg (Mercury)
    81: "#a6544d",     # Tl (Thallium)
    82: "#575961",     # Pb (Lead)
    83: "#9e4fb5",     # Bi (Bismuth)
    84: "#ab5c00",     # Po (Polonium)
    85: "#754f45",     # At (Astatine)
    86: "#428296",     # Rn (Radon)

    # --- Period 7 (actinides to uranium) ---
    87: "#420066",     # Fr (Francium)
    88: "#007d00",     # Ra (Radium)
    89: "#70abfa",     # Ac (Actinium)
    90: "#00baFF",     # Th (Thorium)
    91: "#00a1ff",     # Pa (Protactinium)
    92: "#008fff"      # U (Uranium)
})

# Bond Parameters (Covalent Radii in Angstroms)
cov_radii = {
    # --- Special / Dummy / Ghost Atoms ---
    -4: 1.00,  # XX
    -3: 1.00,  # Gh (Ghost atom)
    -2: 1.00,  # Da (Dummy atom)
    -1: 1.00,  # X (Extra point/axis)
     0: 0.00,  # Bq (Bucky-quark / Ghost for NICS)

    # --- Period 1 ---
     1: 0.31,  # H (Hydrogen)
     2: 0.28,  # He (Helium)

    # --- Period 2 ---
     3: 1.28,  # Li (Lithium)
     4: 0.96,  # Be (Beryllium)
     5: 0.82,  # B (Boron)
     6: 0.76,  # C (Carbon)
     7: 0.71,  # N (Nitrogen)
     8: 0.66,  # O (Oxygen)
     9: 0.57,  # F (Fluorine)
    10: 0.58,  # Ne (Neon)

    # --- Period 3 ---
    11: 1.66,  # Na (Sodium)
    12: 1.41,  # Mg (Magnesium)
    13: 1.21,  # Al (Aluminium)
    14: 1.11,  # Si (Silicon)
    15: 1.06,  # P (Phosphorus)
    16: 1.05,  # S (Sulfur)
    17: 1.02,  # Cl (Chlorine)
    18: 1.06,  # Ar (Argon)

    # --- Period 4 (including transition metals) ---
    19: 2.03,  # K (Potassium)
    20: 1.76,  # Ca (Calcium)
    21: 1.70,  # Sc (Scandium)
    22: 1.60,  # Ti (Titanium)
    23: 1.53,  # V (Vanadium)
    24: 1.39,  # Cr (Chromium)
    25: 1.39,  # Mn (Manganese)
    26: 1.32,  # Fe (Iron)
    27: 1.26,  # Co (Cobalt)
    28: 1.21,  # Ni (Nickel)
    29: 1.32,  # Cu (Copper)
    30: 1.22,  # Zn (Zinc)
    31: 1.22,  # Ga (Gallium)
    32: 1.20,  # Ge (Germanium)
    33: 1.19,  # As (Arsenic)
    34: 1.20,  # Se (Selenium)
    35: 1.20,  # Br (Bromine)
    36: 1.16,  # Kr (Krypton)

    # --- Period 5 ---
    37: 2.20,  # Rb (Rubidium)
    38: 1.95,  # Sr (Strontium)
    39: 1.90,  # Y (Yttrium)
    40: 1.48,  # Zr (Zirconium)
    41: 1.47,  # Nb (Niobium)
    42: 1.46,  # Mo (Molybdenum)
    43: 1.43,  # Tc (Technetium)
    44: 1.26,  # Ru (Ruthenium)
    45: 1.35,  # Rh (Rhodium)
    46: 1.39,  # Pd (Palladium)
    47: 1.45,  # Ag (Silver)
    48: 1.44,  # Cd (Cadmium)
    49: 1.42,  # In (Indium)
    50: 1.39,  # Sn (Tin)
    51: 1.39,  # Sb (Antimony)
    52: 1.38,  # Te (Tellurium)
    53: 1.39,  # I (Iodine)
    54: 1.40,  # Xe (Xenon)

    # --- Period 6 (including lanthanides & heavy metals) ---
    55: 2.44,  # Cs (Caesium)
    56: 2.15,  # Ba (Barium)
    57: 2.07,  # La (Lanthanum)
    58: 2.04,  # Ce (Cerium)
    59: 2.03,  # Pr (Praseodymium)
    60: 2.01,  # Nd (Neodymium)
    61: 1.99,  # Pm (Promethium)
    62: 1.98,  # Sm (Samarium)
    63: 1.98,  # Eu (Europium)
    64: 1.96,  # Gd (Gadolinium)
    65: 1.94,  # Tb (Terbium)
    66: 1.92,  # Dy (Dysprosium)
    67: 1.92,  # Ho (Holmium)
    68: 1.89,  # Er (Erbium)
    69: 1.90,  # Tm (Thulium)
    70: 1.87,  # Yb (Ytterbium)
    71: 1.87,  # Lu (Lutetium)
    72: 1.75,  # Hf (Hafnium)
    73: 1.70,  # Ta (Tantalum)
    74: 1.62,  # W (Tungsten)
    75: 1.51,  # Re (Rhenium)
    76: 1.44,  # Os (Osmium)
    77: 1.41,  # Ir (Iridium)
    78: 1.28,  # Pt (Platinum)
    79: 1.36,  # Au (Gold)
    80: 1.32,  # Hg (Mercury)
    81: 1.45,  # Tl (Thallium)
    82: 1.46,  # Pb (Lead)
    83: 1.48,  # Bi (Bismuth)
    84: 1.40,  # Po (Polonium)
    85: 1.50,  # At (Astatine)
    86: 1.50,  # Rn (Radon)

    # --- Period 7 (actinides to uranium) ---
    87: 2.60,  # Fr (Francium)
    88: 2.21,  # Ra (Radium)
    89: 2.15,  # Ac (Actinium)
    90: 2.06,  # Th (Thorium)
    91: 2.00,  # Pa (Protactinium)
    92: 1.96   # U (Uranium)
}
# Standard Radius for unknown elements
default_radius = 1.0

def draw_atom_labels(plotter, atom_points, show_labels=True):
    """
    Zeigt die Indizes (0 bis n-1) der Atome im PyVista-Plotter an.
    """
    # if labels are not to be shown or if there are no atom points, return None
    if not show_labels or atom_points is None or len(atom_points) == 0:
        return None

    # create labels as strings from 0 to n-1
    labels = [str(i) for i in range(len(atom_points))]
    
    # position the labels at the atom points
    label_actor = plotter.add_point_labels(
        atom_points, 
        labels,
        font_size=14,                  # consistent font size for readability
        text_color="white",            # consistent text color for contrast
        shape_color="black",           # background color for better visibility
        shape_opacity=0.4,             # slightly transparent background
        always_visible=True,           # labels remain visible regardless of camera angle
        name="atom_indices_labels"     # name for the label actor for easy reference
    )
    
    return label_actor

###### DRAW ########
def get_radius_by_group(atomic_number):
    # Definition of Atom Radii
    groups = {
        (-3,0): 0.13, #Gh, Da, X, Bq
        (1, 1): 0.2,    # Hydrogen
        (2, 2): 0.2,    # Helium
        (3, 10): 0.35,   # 2. Period (Li to Ne)
        (11, 18): 0.45,  # 3. Period (Na to Ar)
        (19, 36): 0.55,  # 4. Period (K to Kr)
        (37, 54): 0.65,  # 5. Period (Rb to Xe)
        (55, 86): 0.75, # 6. Period (Cs-Rn, incl. Pt, Au)
    }
    
    for (start, end), radius in groups.items():
        if start <= atomic_number <= end:
            return radius
    return 0.3  # Default value

dummy_type = {-1, -2, -3, -4}  # Include the MOPAC fallback dummy atom type
def get_bond_list(atom_points, atom_types, skip_dummy=False, is_gpaw=False):
    lines = []
    for i in range(len(atom_points)):
        type_i = int(atom_types[i])
        rad_i = cov_radii.get(type_i, default_radius)
        for j in range(i + 1, len(atom_points)):
            type_j = int(atom_types[j])
            rad_j = cov_radii.get(type_j, default_radius) 
            dist = np.linalg.norm(atom_points[i] - atom_points[j])
            corr = 0 if is_gpaw else 0.6
            bd_threshold = rad_i + rad_j + corr 
            if 0.6 < dist < bd_threshold and 0 not in {rad_i, rad_j}:
                if skip_dummy and (type_i in dummy_type or type_j in dummy_type):
                    continue
                # only indices of linked points are saved
                lines.append([2, i, j]) # 2: line conects two points 
    return lines

def draw_mol(atom_points, atom_types,  
             highlight_ids_4=[], highlight_ids_3=[], highlight_ids_2=[], highlight_ids=[],
             show_bq=True, show_atoms=True, is_gpaw=False):
    visual_objects = []
    atoms_poly = pv.PolyData(atom_points)
    
    # 1. Generate a luminosity mask for highlights
    is_highlighted = np.zeros(len(atom_points), dtype=bool)
    if highlight_ids: is_highlighted[highlight_ids] = True

    is_highlighted_2 = np.zeros(len(atom_points), dtype=bool)
    if highlight_ids_2: is_highlighted_2[highlight_ids_2] = True

    is_highlighted_3 = np.zeros(len(atom_points), dtype=bool)
    if highlight_ids_3: is_highlighted_3[highlight_ids_3] = True
    
    is_highlighted_4 = np.zeros(len(atom_points), dtype=bool)
    if highlight_ids_4: is_highlighted_4[highlight_ids_4] = True

    # 2. Loop over all Atom Types
    unique_types = np.unique(atom_types)
    for at_type in unique_types:
        # CAse 1: The user has chosen to hide atoms, so skip all atom types
        if not show_atoms:
            continue
        # Case 2: The user has chosen to hide Bq atoms, and the current atom type is Bq (0)
        if not show_bq and at_type == 0:
            continue

        r = get_radius_by_group(at_type)
        sphere_source = pv.Sphere(radius=r, theta_resolution=20, phi_resolution=20)

        # =====================================================================
        # E) HIGHLIGHT 4 (Cyan) -> Priority 1 (highest priority, overrides all other highlights)
        # =====================================================================
        mask_highlight_4 = (atom_types == at_type) & (is_highlighted_4)
        if np.any(mask_highlight_4):
            sub_atoms = atoms_poly.extract_points(mask_highlight_4)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            visual_objects.append((glyphs, {"color": "#0FF1EAAC", "specular": 0.5})) 

          # =====================================================================
        # D) HIGHLIGHT 3 (Green) -> Priority 2 (not in Cyan)
        # =====================================================================
        mask_highlight_3 = (atom_types == at_type) & (is_highlighted_3) & (~is_highlighted_4)
        if np.any(mask_highlight_3):
            sub_atoms = atoms_poly.extract_points(mask_highlight_3)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            visual_objects.append((glyphs, {"color": "#32DA32AC", "specular": 0.5})) 
        
        # =====================================================================
        # C) HIGHLIGHT 2 (Pink) -> Priority 3 (not in Cyan or Green)
        # =====================================================================
        mask_highlight_2 = (atom_types == at_type) & (is_highlighted_2) & (~is_highlighted_3) & (~is_highlighted_4)
        if np.any(mask_highlight_2):
            sub_atoms = atoms_poly.extract_points(mask_highlight_2)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            visual_objects.append((glyphs, {"color": "#DA32B0AC", "specular": 0.5})) 

        # =====================================================================
        # B) HIGHLIGHT 1 (Yellow) -> Priority 4 (not in Cyan, Green, or Pink)
        # =====================================================================
        mask_highlight = (atom_types == at_type) & (is_highlighted) & (~is_highlighted_2) & (~is_highlighted_3) & (~is_highlighted_4)
        if np.any(mask_highlight):
            sub_atoms = atoms_poly.extract_points(mask_highlight)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            visual_objects.append((glyphs, {"color": "#DADA32AC", "specular": 0.5})) 

        # =====================================================================
        # A) regular atoms (CPK colors) -> Priority 5 (not in any highlight mask)
        # =====================================================================
        mask_normal = (atom_types == at_type) & (~is_highlighted) & (~is_highlighted_2) & (~is_highlighted_3) & (~is_highlighted_4)
        if np.any(mask_normal):
            sub_atoms = atoms_poly.extract_points(mask_normal)
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            color = cpk_colors.get(at_type, "#FFFFFF")
            if at_type <= 0:
                visual_objects.append((glyphs, {"color": color, "specular": 0.5, "opacity": 0.5}))
            else:
                visual_objects.append((glyphs, {"color": color, "specular": 0.5}))

    # --- Bonds
    lines = get_bond_list(atom_points, atom_types, skip_dummy=True, is_gpaw=is_gpaw)

    tubes = None
    if lines:
        # Create PolyData-Object for lines
        bonds_poly = pv.PolyData(atom_points)
        bonds_poly.lines = np.hstack(lines)
        # convert lines into tubes
        tubes = bonds_poly.tube(radius=0.06)
        visual_objects.append((tubes, {"color": "lightgray", "specular": 0.3}))
    
    return visual_objects

# Orbital Plotting
def draw_orb(grid=None, iso=0.02):
    visual_objects = []
    if grid is None:
        return []

    # name
    name = grid.active_scalars_name 

    # 1. Generate Positive Lobe (directly from  Grid)
    pos_mesh = grid.contour([iso], scalars=name)
    if pos_mesh.n_points > 0:
        # smooting - only if mesh is not empty
        visual_objects.append(pos_mesh.smooth(n_iter=100))

    # 2. Generate Negative Lobe
    neg_mesh = grid.contour([-iso], scalars=name)
    if neg_mesh.n_points > 0:
        visual_objects.append(neg_mesh.smooth(n_iter=100))

    return visual_objects, grid
        
def draw_orb_molden(data_obj, orbital_index=0, spin_idx=0, iso_level=0.02,
                    nx=50, ny=50, nz=50, padding = 4):
    visual_objects = [] # list object for mesh and color
    # extract coordinates
    # PySCF uses Bohr, Angstrom is needed for plotting
    atom_coords_angstrom = data_obj.mol.atom_coords() * 0.529177 # conversion Bohr -> Angström

    # set Grid boundaries (in Angström)
    padding = padding
    xmin, ymin, zmin = np.min(atom_coords_angstrom, axis=0) - padding
    xmax, ymax, zmax = np.max(atom_coords_angstrom, axis=0) + padding

    # calculate Grid points (resolution nxxnyxnz)
    x = np.linspace(xmin, xmax, nx)
    y = np.linspace(ymin, ymax, ny)
    z = np.linspace(zmin, zmax, nz)

    # PySCF eval_gto uses coordinates in Bohr
    coords_angstrom = lib.cartesian_prod([x, y, z])
    coords_bohr = coords_angstrom / 0.529177

    # GTO-Werte at points (AO = Atomic Orbitals)
    # "GTOval" selects automatically "spherical" or "cartesian" depending on mol object
    ao_values = data_obj.mol.eval_gto("GTOval", coords_bohr)

     # Select the correct MO coefficients (handle RKS vs UKS/UHF)
    if isinstance(data_obj.mo_coeff, (list, tuple)):
        # UHF/UKS: Select coefficients for the specific spin channel
        target_coeffs = data_obj.mo_coeff[spin_idx][:, orbital_index]
    else:
        # RHF/RKS: Only one set of coefficients exists
        target_coeffs = data_obj.mo_coeff[:, orbital_index]

    # MO = Linear combination of AO (Dot product)
    mo_values = np.dot(ao_values, target_coeffs)

    # prepare data for PyVista
    grid_values = mo_values.reshape(nx, ny, nz)

    # create structured Grid
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij') ###
    grid = pv.StructuredGrid(X, Y, Z)

    # assign grid values
    grid_values = mo_values.reshape((nx, ny, nz), order='F')
    grid_values = np.transpose(grid_values, (0, 2, 1)) 
    #grid.point_data["values"] = grid_values.flatten()
    grid.point_data["values"]=mo_values.reshape((nx,ny,nz),order='F').ravel(order='C')

    # create two Mesh object and assign names
    iso_pos = grid.contour([iso_level], scalars="values")
    iso_neg = grid.contour([-iso_level], scalars="values")

    visual_objects.append((iso_pos))
    visual_objects.append((iso_neg)) 
       
    return visual_objects, grid

def get_validated_dm(mol, mo_coeff, mo_occ):
    """Generates the density matrix and corrects basis mismatch errors."""
    # 1. Case: UKS (Radical/Tupel) vs. RKS (Array)
    if isinstance(mo_occ, (list, tuple)):
        # mo_coeff[0] = Alpha Orbitals, mo_occ[0] = Alpha Occupation
        dm_a = scf.hf.make_rdm1(mo_coeff[0], mo_occ[0])
        dm_b = scf.hf.make_rdm1(mo_coeff[1], mo_occ[1])
        dm = dm_a + dm_b
        target_n = np.sum(mo_occ[0]) + np.sum(mo_occ[1])
    else:
        # RKS/RHF (Simple Array)
        dm = scf.hf.make_rdm1(mo_coeff, mo_occ)
        target_n = np.sum(mo_occ)
    
    # 2. Renormalization
    s = mol.intor('int1e_ovlp')
    current_n = np.trace(dm @ s)
    if not np.isclose(current_n, target_n, atol=1e-5):
        dm *= (target_n / current_n)
    return dm

def draw_dens(data_obj, iso_val=0.002, nx=50, ny=50, nz=50, padding = 4):
    mol = data_obj.mol
    to_ang = 0.529177249
    padding_ang = padding

    # 1. Alles in Bohr berechnen
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # Padding einheitlich umrechnen!
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Gitterachsen in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Dichte berechnen (PySCF braucht Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    dm = get_validated_dm(mol, data_obj.mo_coeff, data_obj.mo_occ)
    rho = dft.numint.NumInt().eval_rho(mol, ao_values, dm)
    
    # 4. PyVista Grid in Ångström für die Darstellung
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["rho"] = rho.reshape((nx, ny, nz), order='F').ravel(order='C')
    surf = grid.contour([iso_val], scalars="rho")

    visual_objects = [] # list object for mesh and color
    visual_objects.append((surf))
    visual_objects.append(pv.PolyData())

    return visual_objects, grid

# ESP Plotting
def draw_esp(grid_dens=None, grid_esp=None, iso_val=0.002):
    #extract iso-density surface
    surface = grid_dens.contour([iso_val])
    #project ESP values on surface
    mapped_surface = surface.sample(grid_esp)
    # 
    active_scalar = mapped_surface.active_scalars_name

    v_min=np.min(mapped_surface.active_scalars)
    v_max=np.max(mapped_surface.active_scalars)

    smoothed_surface = mapped_surface.smooth(n_iter=100)
    return smoothed_surface, v_min, v_max, active_scalar

def draw_esp_gpaw(dens_grid=None, esp_grid=None, iso_val=0.002):

    resampled_esp = dens_grid.sample(esp_grid)
    dens_grid['esp_values'] = resampled_esp['scalars'] / (1.0 / (0.529177**3))
    
    contour = dens_grid.contour(isosurfaces=[iso_val], scalars='scalars')
    contour = contour.compute_normals(cell_normals=False, flip_normals=True)

    #project ESP values on surface
    mapped_surface = contour.sample(esp_grid)
    # 
    active_scalar = mapped_surface.active_scalars_name

    v_min=np.min(mapped_surface.active_scalars)
    v_max=np.max(mapped_surface.active_scalars)

    smoothed_surface = mapped_surface.smooth(n_iter=100)
    return smoothed_surface, v_min, v_max, active_scalar

# sub procedures for ESP Mapping

def calculate_esp_on_surface(mol, dm, surf):   
    to_ang = 0.529177249
    points_bohr = surf.points / to_ang
    
    # --- 1. BLOCK: ELEKTRONs (multiprocessing) ---
    # int1e_grids automatically uses multiple Threads on C-Level
    v_mat = mol.intor('int1e_grids', grids=points_bohr) # Form: (n_pts, n_ao, n_ao)
    
    # extremely fast contraction via einsum 
    v_elec = -np.einsum('kij,ij->k', v_mat, dm)
    del v_mat # release RAM
    
    # --- 2. BLOCK: Nuclear Part (vectorized) ---
    at_coords = mol.atom_coords()
    at_charges = mol.atom_charges()
    # fast distance matrix without explicit loops
    diff = points_bohr[:, None, :] - at_coords[None, :, :]
    dists = np.sqrt(np.einsum('ijk,ijk->ij', diff, diff))
    v_nuc = np.sum(at_charges / dists, axis=1)
    
    return v_elec + v_nuc

class ESPWorkerThread(QThread):
    # Signal returns the result array and the original surface object.
    finished = Signal(object) 

    def __init__(self, dm, mol, surf):
        super().__init__()
        self.dm = dm 
        self.mol = mol
        self.surf = surf
        self._abort = False

    def abort(self):
        self._abort = True

    def run(self):
        # Exit Point 1
        if self._abort or self.isInterruptionRequested():
            return
        # Uses fast matrix logic (vectorized).
        # No basis errors occur as operations remain within the same memory space (thread).
        total_esp = calculate_esp_on_surface(self.mol, self.dm, self.surf)

        # Exit Point 2
        if self._abort or self.isInterruptionRequested():
            return

        self.finished.emit((total_esp, self.surf))

def prep_esp_molden(data_obj, iso_val=0.002, nx=50, ny=50, nz=50, padding=4):
    mol = data_obj.mol
    to_ang = 0.529177249
    padding_ang = padding

    # 1. Calculation in Bohr
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # Padding also in Bohr
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Grid Axes in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Calculate Density (PySCF uses Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    dm = get_validated_dm(mol, data_obj.mo_coeff, data_obj.mo_occ)
    rho = dft.numint.NumInt().eval_rho(mol, ao_values, dm)
    
    # 4. PyVista Grid in Ångström for visualization
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["rho"] = rho.reshape((nx, ny, nz), order='F').ravel(order='C')
    surf = grid.contour([iso_val], scalars="rho")
    surf = surf.decimate(0.5) 

    return mol, dm, surf, grid

def draw_spin(data_obj, iso_val=0.02, nx=50, ny=50, nz=50, padding=4):
    mol, mo_coeff, mo_occ = data_obj.mol, data_obj.mo_coeff, data_obj.mo_occ
    
    # Check if we have an unrestricted system (tuple/list for alpha and beta)
    if isinstance(mo_coeff, (list, tuple)):
        # UHF/UKS: Generate two density matrices and sum them up
        dm_alpha = scf.hf.make_rdm1(mo_coeff[0], mo_occ[0])
        dm_beta = scf.hf.make_rdm1(mo_coeff[1], mo_occ[1])
         # 2. Renormalization 
        s = mol.intor('int1e_ovlp')
        target_a = np.sum(mo_occ[0])
        target_b = np.sum(mo_occ[1])
        
        # correction factor for each channel
        dm_alpha *= (target_a / np.trace(dm_alpha @ s))
        dm_beta *= (target_b / np.trace(dm_beta @ s))
    else:
        # RHF/RKS: Generate standard density matrix
        dm_alpha=scf.hf.make_rdm1(mo_coeff, mo_occ)
        dm_beta=dm_alpha

    to_ang = 0.529177249
    padding_ang = padding

    # 1. Calculation in Bohr 
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # Padding also in Bohr
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Grid Axes in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Calculate (PySCF uses Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    # --- Density ---
    rho_alpha = dft.numint.NumInt().eval_rho(mol, ao_values, dm_alpha)
    rho_beta = dft.numint.NumInt().eval_rho(mol, ao_values, dm_beta)
    rho_spin = rho_alpha -  rho_beta

    # 4. PyVista Grid in Ångström (Visualization)
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["spin"] = rho_spin.reshape((nx, ny, nz), order='F').ravel(order='C')

    # create two Mesh object and assign names
    iso_pos = grid.contour([iso_val], scalars="spin")
    iso_neg = grid.contour([-iso_val], scalars="spin")

    visual_objects = [] # list object for mesh and color
    visual_objects.append((iso_pos))
    visual_objects.append((iso_neg)) 
       
    return visual_objects, grid
    
def draw_spin_mapped(data_obj, iso_val=0.002, nx=50, ny=50, nz=50, padding=4):
    mol, mo_coeff, mo_occ = data_obj.mol, data_obj.mo_coeff, data_obj.mo_occ
    
    # Check if we have an unrestricted system (tuple/list for alpha and beta)
    if isinstance(mo_coeff, (list, tuple)):
        # UHF/UKS: Generate two density matrices and sum them up
        dm_alpha = scf.hf.make_rdm1(mo_coeff[0], mo_occ[0])
        dm_beta = scf.hf.make_rdm1(mo_coeff[1], mo_occ[1])
         # 2. Renormalization
        s = mol.intor('int1e_ovlp')
        target_a = np.sum(mo_occ[0])
        target_b = np.sum(mo_occ[1])
        
        # correction factor
        dm_alpha *= (target_a / np.trace(dm_alpha @ s))
        dm_beta *= (target_b / np.trace(dm_beta @ s))
    else:
        # RHF/RKS: Generate standard density matrix
        dm_alpha=scf.hf.make_rdm1(mo_coeff, mo_occ)
        dm_beta=dm_alpha

    to_ang = 0.529177249
    padding_ang = padding

    # 1. Calculation in Bohr 
    at_coords_bohr = mol.atom_coords()
    pad_bohr = padding_ang / to_ang # Padding also in Bohr
    
    mins = np.min(at_coords_bohr, axis=0) - pad_bohr
    maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
    
    # 2. Grid Axes in Bohr
    x_b = np.linspace(mins[0], maxs[0], nx)
    y_b = np.linspace(mins[1], maxs[1], ny)
    z_b = np.linspace(mins[2], maxs[2], nz)
    
    # 3. Calculate Density (PySCF uses Bohr)
    coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
    ao_values = mol.eval_gto("GTOval", coords_bohr)
    # --- Density ---
    rho_alpha = dft.numint.NumInt().eval_rho(mol, ao_values, dm_alpha)
    rho_beta = dft.numint.NumInt().eval_rho(mol, ao_values, dm_beta)

    rho_spin = rho_alpha - rho_beta
    rho_total = rho_alpha + rho_beta # physical unit: e/Bohr^3

    # 4. PyVista Grid in Ångström (Visualization)
    X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
    grid = pv.StructuredGrid(X, Y, Z)
    grid.point_data["spin_abs"] = rho_spin.reshape((nx, ny, nz), order='F').ravel(order='C')
    grid.point_data["total_rho"] = rho_total.reshape((nx, ny, nz), order='F').ravel(order='C')

    # create geometry based on physical density
    surf = grid.contour([iso_val], scalars="total_rho")
    surf = surf.interpolate(grid)

    # Polarization: in percentage of alpha-spin
    surf.point_data["mapped_data"] = surf.point_data["spin_abs"] / iso_val
    v_min, v_max = -1.0, 1.0 # normalized scale

    return surf, v_min, v_max, "mapped_data"

    """
    Second Option: normalized relative to total spin 

        # 1. absolute number of unpaired electrons (S = n_a - n_b)
        n_unpaired = abs(n_a - n_b)
        
        # 2. avoid division by zero  (Singletts)
        if n_unpaired < 1e-6:
            n_unpaired = 1.0 

        # 3. Calculate densities (WITHOUT the previous n_a / n_b division)
        rho_alpha = dft.numint.NumInt().eval_rho(mol, ao_values, dm_alpha)
        rho_beta = dft.numint.NumInt().eval_rho(mol, ao_values, dm_beta)
        
        rho_total = rho_alpha + rho_beta
        # Normiere die Spindichte auf die Anzahl der ungepaarten Elektronen
        rho_spin_norm = (rho_alpha - rho_beta) / n_unpaired

        # 4. Mapping onto the Grid
        X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
        grid = pv.StructuredGrid(X, Y, Z)
        grid.point_data["total_rho"] = rho_total.reshape((nx, ny, nz), order='F').ravel(order='C')
        grid.point_data["spin_norm"] = rho_spin_norm.reshape((nx, ny, nz), order='F').ravel(order='C')

        # 5. Generate isosurface based on the true total density
        surf = grid.contour([iso_val], scalars="total_rho")
        surf = surf.interpolate(grid)

        # 6. Symmetric scaling for the visualization
        v_max = np.max(np.abs(surf.point_data["spin_norm"]))
        v_min = -v_max

        return surf, v_min, v_max, "spin_norm"
    """

