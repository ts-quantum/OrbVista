import matplotlib.cm as cm
import matplotlib.pyplot as plt
import numpy as np
import os
import pyvista as pv
from pathlib import Path
from collections import defaultdict
from pyscf import lib
from PySide6.QtCore import QThread, Signal
from PySide6.QtGui import QColor
from PySide6.QtWidgets import QDialog, QVBoxLayout, QLabel, QComboBox, QSpinBox, QDialogButtonBox
from modules.draw import get_validated_dm
from modules.draw import cpk_colors, cov_radii, default_radius, get_radius_by_group

def export_pov_header_mol_only(filename="test.inc", object_name="name"):
    base_name=os.path.splitext(os.path.basename(filename))[0]
    with open(filename, 'w') as f:
        f.write(f"""\
// created with OrbVista by Dr. Tobias Schulz
// MO Cube Object Object: #include "{base_name}.inc" into povray
//use "object{{{object_name}}}" in code
//
        """) 

def export_pov_header_mo(filename="test.inc", object_name="name", 
                       trans=0.66, color_pos="#F60505F3", 
                       color_neg="#1D09F0EF"):
    rgb_pos = pv.Color(color_pos).float_rgb
    rgb_neg = pv.Color(color_neg).float_rgb
    base_name=os.path.splitext(os.path.basename(filename))[0]
    with open(filename, 'w') as f:
        f.write(f"""\
// created with OrbVista by Dr. Tobias Schulz
// MO Cube Object Object: #include "{base_name}.inc" into povray
//use "object{{{object_name}}}" in code
//declare Variables
#declare trans = {trans}; //Mesh Transparency
#declare color_pos = rgb <{rgb_pos[0]:.3f}, {rgb_pos[1]:.3f}, {rgb_pos[2]:.3f}>;
#declare color_neg = rgb <{rgb_neg[0]:.3f}, {rgb_neg[1]:.3f}, {rgb_neg[2]:.3f}>;
// Pre-defined Finishes
#declare Fin_Std      = finish {{ phong 0.3 ambient 0.2 diffuse 0.6 }}
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
#declare OrbFinish = Fin_Glassy; 
//
        """) 

def export_pov_header_esp(filename="test.inc", object_name="name", trans=0.66, name="Colorbar"):
    base_name=os.path.splitext(os.path.basename(filename))[0]
    with open(filename, 'w') as f:
        f.write(f"""\
// created with OrbVista by Dr. Tobias Schulz
// ESP Surface Object: #include "{base_name}.inc" into povray
// use "object{{{object_name}}}" in code
// Scalar_Bar is also available as "{name}"
//declare Variables
#declare trans = {trans}; //Mesh Transparency
//
        """)

def export_pov_header_spin(filename="test.inc", object_name="name", 
                       trans=0.66, color_pos="#F60505F3", 
                       color_neg="#1D09F0EF"):
    rgb_pos = pv.Color(color_pos).float_rgb
    rgb_neg = pv.Color(color_neg).float_rgb
    base_name=os.path.splitext(os.path.basename(filename))[0]
    with open(filename, 'w') as f:
        f.write(f"""\
// created with OrbVista by Dr. Tobias Schulz
// Spin Density Object Object: #include "{base_name}.inc" into povray
//use "object{{{object_name}}}" in code
//declare Variables
#declare trans = {trans}; //Mesh Transparency
#declare color_pos = rgb <{rgb_pos[0]:.3f}, {rgb_pos[1]:.3f}, {rgb_pos[2]:.3f}>;
#declare color_neg = rgb <{rgb_neg[0]:.3f}, {rgb_neg[1]:.3f}, {rgb_neg[2]:.3f}>;
// Pre-defined Finishes
// 1. Die Presets definieren (mit umschließenden finish-Klammern)
#declare Fin_Std      = finish {{ phong 0.3 ambient 0.2 diffuse 0.6 }}
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// 2. Die Auswahl treffen (das macht dein Python-Export)
#declare OrbFinish = Fin_Glassy; 
//
        """) 

def export_pov_header_spin_mapped(filename="test.inc", object_name="name", trans=0.66, name="Colorbar"):
    base_name=os.path.splitext(os.path.basename(filename))[0]
    with open(filename, 'w') as f:
        f.write(f"""\
// created with OrbVista by Dr. Tobias Schulz
// Mapped Spin Density Object: #include "{base_name}.inc" into povray
// use "object{{{object_name}}}" in code
// Scalar_Bar is also available as "{name}"
//declare Variables
#declare trans = {trans}; //Mesh Transparency
//
        """)

def export_pov_header_mol(filename="test.inc"):
    with open(filename, 'a') as f:
        f.write(f"""\
//
// ---- Atom and Bond Section
//transparency
#declare trans_bd = 0;
#declare trans_atom = 0;
//atom radius
#declare atom_rad_special = 0.05;
#declare atom_rad_h = 0.24;
#declare atom_rad_2 = 0.35;
#declare atom_rad_3 = 0.42;
#declare atom_rad_def = 0.5;
#declare bond_rad = 0.08;
// predefined finishes:
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// Define Bond Finishes
#declare Fin_Bd_Std = finish {{ phong 0.2 ambient 0.2 }}
// Select bond Finish
#declare BdFinish = Fin_Bd_Std;
// Definde Atom finishes
#declare Fin_Atom_Std = finish {{ phong 0.6 specular 0.4 ambient 0.2 }}
// select Atom Finish
#declare AtomFinish = Fin_Atom_Std;
        """)

def export_pov_colorbar(filename="test.inc", cmap_name="bwr", clim=[-0.02,0.02],
                        height=2.0, radius=0.08, name="Colorbar", title="Legend" ):
    v_min, v_max = clim
    cmap = plt.get_cmap(cmap_name)
    num_samples = 10 
    
    # positional argument for text label
    text_offset_x = radius + 0.2
    font_name = "arial.ttf" # font must exist in POV-Ray path

    with open(filename, 'a') as f:
        f.write("\n// --- Colorbar with Labels ---\n")
        # 1. Cylinder
        f.write(f"#declare Bar = cylinder {{ <0, 0, 0>, <0, {height}, 0>, {radius}\n")
        f.write("  pigment { gradient y color_map {\n")
        for i in range(num_samples):
            frac = i / (num_samples - 1)
            rgba = cmap(frac)
            f.write(f"    [{frac:.3f} color rgb <{rgba[0]:.4f}, {rgba[1]:.4f}, {rgba[2]:.4f}>]\n")
        f.write(f"  }} scale <1, {height}, 1> }}\n")
        f.write("  finish { ambient 0.7 diffuse 0.3 }\n}\n")

        # 2. Text Label
        # text { ttf "font.ttf" "string" thickness, offset }
        label_min = f'text {{ ttf "{font_name}" "{v_min:.2f}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'
        label_max = f'text {{ ttf "{font_name}" "{v_max:.2f}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'
        label_legend = f'text {{ ttf "{font_name}" "{title}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'

        # 3. Combine Cylinder and Text Label
        f.write(f"#declare {name} = union {{\n")
        f.write("  object { Bar }\n")
        f.write(f"  object {{ {label_min} translate <{text_offset_x}, 0, 0> }}\n")
        f.write(f"  object {{ {label_max} translate <{text_offset_x}, {height - 0.2}, 0> }}\n")
        f.write(f"  object {{ {label_legend} translate <0, {height + 0.4}, 0> }}\n")
        f.write("}\n")

##############################################################
def export_pov_mol(points, atom_types, filename="test.inc", is_gpaw=False):
    #AtomsGroup
    with open(filename, 'a') as f:
        f.write(f"#declare AtomsGroup = union {{\n")
        for i, pos in enumerate(points):
            val = int(atom_types[i])

            # Fetch the raw color entry from your global cpk_colors dictionary
            raw_color = cpk_colors[val]
            
            # --- FIX: DETECT AND RE-ORDER 8-DIGIT HEX STRINGS (RGBA -> ARGB) ---
            if isinstance(raw_color, str) and raw_color.startswith("#"):
                clean_hex = raw_color.lstrip('#')
                if len(clean_hex) == 8:
                    # Slices out RRGGBB from the front and AA from the back, 
                    # then rearranges it to Qt's expected #AARRGGBB format
                    rgba_to_argb = "#" + clean_hex[6:8] + clean_hex[0:6]
                    q_color = QColor(rgba_to_argb)
                else:
                    q_color = QColor(raw_color)
            else:
                # Standard X11 string names ("white", "darkgreen") are processed normally
                q_color = QColor(raw_color)
            
            if q_color.isValid():
                # Extract normalized float RGB values directly from the Qt Engine (0.0 to 1.0)
                r = q_color.redF()
                g = q_color.greenF()
                b = q_color.blueF()
                rgb_str = f"<{r:.4f}, {g:.4f}, {b:.4f}>"
            else:
                # Emergency fallback to magenta if an entry is completely unparsable
                rgb_str = "<1.0000, 0.0000, 1.0000>"

            atomic_num = int(atom_types[i])
            match atomic_num:
                case _ if -10 <= atomic_num <= 0:
                    rad_var = "atom_rad_special"
                case 1: # Hydrogen
                    rad_var = "atom_rad_h"
                case _ if 3 <= atomic_num <= 10: # 2nd period (He-Ne)
                    rad_var = "atom_rad_2"
                case _ if 11 <= atomic_num <= 18: # 3rd period (Na-Ar)
                    rad_var = "atom_rad_3"
                case _: # every other element
                    rad_var = "atom_rad_def"

            f.write(f"  sphere {{ <{pos[0]:.4f}, {pos[1]:.4f}, {pos[2]:.4f}>, {rad_var}\n")
            f.write(f"    pigment {{ color rgb {rgb_str} filter trans_atom }}\n")
            f.write("    finish { AtomFinish }\n")
            f.write("  }\n")
        f.write("}\n")
    #BondsGroup
    with open(filename, 'a') as f:
        f.write(f"#declare BondsGroup = union {{\n")
        for i in range(len(points)):
            type_i = int(atom_types[i])
            rad_i = cov_radii.get(type_i, default_radius)
            for j in range(i + 1, len(points)):
                type_j = int(atom_types[j])
                rad_j = cov_radii.get(type_j, default_radius)
                corr = 0 if is_gpaw else 0.6
                bd_threshold = rad_i + rad_j + corr
                dist = np.linalg.norm(points[i] - points[j])
                # Threshold for Bonds in Angstrom
                if 0.6 < dist < bd_threshold:
                    p1 = points[i]
                    p2 = points[j]
                    f.write(f"  cylinder {{ <{p1[0]:.4f}, {p1[1]:.4f}, {p1[2]:.4f}>, "
                            f"<{p2[0]:.4f}, {p2[1]:.4f}, {p2[2]:.4f}>, bond_rad\n")
                    f.write("    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }\n")
                    f.write("    finish { BdFinish }\n")
                    f.write("  }\n")
        f.write("}\n")
   
##############################################################
def export_pov_mo(mesh1, mesh2, filename="test.inc", object_name="name"):
    #MeshObject 
    # Prepare 1. Mesh
    if mesh1.n_points > 0 and mesh1.n_cells > 0:
        mesh1 = mesh1.extract_surface(algorithm='dataset_surface').triangulate().compute_normals(cell_normals=False, point_normals=True)
        normals = mesh1.point_data["Normals"]
        verts = mesh1.points
        faces = mesh1.faces.reshape(-1, 4)[:, 1:]

        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_1 = mesh2 {{\n")
        
            # --- A. Vertex Vectors (coordinates)
            f.write("  vertex_vectors {\n")
            f.write(f"    {len(verts)},\n")
            for v in verts:
                f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
            f.write("  }\n")

            # --- B. Normal Vectors ---
            f.write("  normal_vectors {\n")
            f.write(f"    {len(normals)},\n")
            for n in normals:
                f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
            f.write("  }\n")

            # --- C. Point Indices (Geometry) ---
            f.write("  face_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")

            # --- D. Normal Indices (Smoothing) ---
            f.write("  normal_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")
        
            f.write("}\n")
    else:
    # in case one mesh is empty
        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_1 = union {{ }}\n")

    # Prepare 2. Mesh
    if mesh2.n_points > 0 and mesh2.n_cells > 0:
        mesh2 = mesh2.extract_surface(algorithm='dataset_surface').triangulate().compute_normals(cell_normals=False, point_normals=True)
        normals = mesh2.point_data["Normals"]
        verts = mesh2.points
        faces = mesh2.faces.reshape(-1, 4)[:, 1:]

        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_2 = mesh2 {{\n")
            
            # --- A. Vertex Vectors (coordinates) 
            f.write("  vertex_vectors {\n")
            f.write(f"    {len(verts)},\n")
            for v in verts:
                f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
            f.write("  }\n")

            # --- B. Normal Vectors ---
            f.write("  normal_vectors {\n")
            f.write(f"    {len(normals)},\n")
            for n in normals:
                f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
            f.write("  }\n")

            # --- C. Point Indices (Geometry) ---
            f.write("  face_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")

            # --- D. Normal Indices (Smooting) ---
            f.write("  normal_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
            f.write("  }\n")
            
            f.write("}\n")
    else:
        # in case the mesh is empty
        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_2 = union {{ }}\n")
 
# combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name} = union {{
    object {{AtomsGroup}}
    object {{BondsGroup}}
    object {{ MeshObject_1 texture {{ pigment {{ color color_pos filter trans }} finish {{OrbFinish}} }} }}
    object {{ MeshObject_2 texture {{ pigment {{ color color_neg filter trans }} finish {{OrbFinish}} }} }}
}}
        """)

##############################################################
def export_pov_esp(mesh, filename="test.inc", object_name="name", 
                   cmap_name="bwr", clim=[-0.02,0.02]):  
    #MeshObject
    # 1. Prepare Mesh Object
    mesh=mesh.mapper.dataset
    mesh = mesh.triangulate()
    verts = mesh.points
    faces = mesh.faces.reshape(-1, 4)[:, 1:]
    
    # 2. Calculate colors (mapping ESP values to RGB)
    # Assuming ESP values are stored in mesh.active_scalars.
    scalars = mesh.active_scalars
    norm = plt.Normalize(vmin=clim[0], vmax=clim[1])
    colormap = cm.get_cmap(cmap_name)
    
    # RGB Colors for each Vertex (0.0 bis 1.0 for POV-Ray)
    colors = colormap(norm(scalars))[:, :3] 

    # 1. Calculate normals in PyVista
    mesh = mesh.compute_normals(cell_normals=False, point_normals=True)
    normals = mesh.point_data["Normals"]

    with open(filename, 'a') as f:
        f.write(f"#declare MeshObject = mesh2 {{\n")
        
        # Vertices
        f.write("  vertex_vectors {\n")
        f.write(f"    {len(verts)},\n")
        for v in verts:
            f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
        f.write("  }\n")

        # write Normal Vectors
        f.write("  normal_vectors {\n")
        f.write(f"    {len(normals)},\n")
        for n in normals:
            f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
        f.write("  }\n")
        
        # 2. Textures (Colors per Vertex)
        f.write("  texture_list {\n")
        f.write(f"    {len(verts)},\n")
        for c in colors:
            # texture for each point
            f.write(f"    texture {{ pigment {{ color rgb <{c[0]:.4f}, {c[1]:.4f}, {c[2]:.4f}> filter trans }}  }}\n")
        f.write("  }\n")
        
        # 3. Faces with texture interpolation
        f.write("  face_indices {\n")
        f.write(f"    {len(faces)},\n")
        for face in faces:
            # The three values following the mesh index <v1, v2, v3>:
            # Represent the texture indices for EACH vertex.
            # POV-Ray automatically interpolates colors between them.
            f.write(f"    <{face[0]}, {face[1]}, {face[2]}>, {face[0]}, {face[1]}, {face[2]},\n")
        f.write("  }\n")
        
        f.write("}\n")

# combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms and Bonds
#declare {object_name} = union {{
    object {{AtomsGroup}}
    object {{BondsGroup}}
    object {{MeshObject}}
}}
        """)

def export_mol_only(filename="test.inc", object_name="name"): 
    # combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name} = union {{
    object {{AtomsGroup}}
    object {{BondsGroup}}
}}
        """)

###### BLENDER SCALEBAR ######
def create_3d_colorbar_group(v_min, v_max, mode, cmap_name="rainbow", height=1.5, width=0.15):
    """
    Creates a compact 3D colorbar. 
    Height reduced from 3.0 to 1.5, width from 0.3 to 0.15.
    """
    visuals = [] 
    
        # =====================================================================
    # 1. Solid 3D Colorbar (TRUE VOLUMETRIC BOX FOR PERFECT SHADING)
    # =====================================================================
    # We construct the scale bar directly as a true 3D solid cuboid (Box).
    # This guarantees closed geometry and perfect color maps on ALL 6 sides!
    thick_box = pv.Box(bounds=(
        3.5, 3.505,          # X-Ausdehnung: Hauchdünne Dicke von 0.005 Einheiten
        -height/2, height/2, # Y-Ausdehnung: Die volle vertikale Höhe der Skala
        -width/2, width/2    # Z-Ausdehnung: Die Breite der Skala im Raum
    ))
    
    # Extract the clean flat NumPy points array of the 3D solid box
    box_points = thick_box.points
    
    # Linear interpolation of color values along the vertical Y-axis (box_points[:, 1])
    # This precisely maps the color gradient symmetrically onto every face!
    y_min, y_max = np.min(box_points[:, 1]), np.max(box_points[:, 1])
    norm_values = np.interp(box_points[:, 1], (y_min, y_max), (v_min, v_max))
    
    # Inject the flawless 3D scalar mapping directly into the object attributes
    thick_box.point_data["cb_scalars"] = norm_values
    
    # Material name remains fully intact for your automatic Blender emission shader loops
    visuals.append((thick_box, "scale_bar_emit", {
        "scalars": "cb_scalars", 
        "cmap": cmap_name, 
        "clim": [v_min, v_max]
    }))

    # 2. Labels (Smaller text)
    label_args = {"color": "white", "smooth_shading": True}
    text_scale = 0.06  # Reduced from 0.25
    text_depth = 0.01
    
    # v_min Label (bottom)
    txt_min = pv.Text3D(f"{v_min:.2f}", depth=text_depth)
    txt_min.scale(text_scale)
    # Positions adjusted for smaller height
    txt_min.translate([3.7, -height/2, 0])
    visuals.append((txt_min, "lbl_min_emit", label_args))
    
    # v_max Label (top)
    txt_max = pv.Text3D(f"{v_max:.2f}", depth=text_depth)
    txt_max.scale(text_scale)
    txt_max.translate([3.7, height/2 - 0.1, 0])
    visuals.append((txt_max, "lbl_max_emit", label_args))
    
    # Title (above)
    title_str = mode
    txt_title = pv.Text3D(title_str, depth=text_depth)
    txt_title.scale(text_scale * 1)
    txt_title.translate([3.4, height/2 + 0.2, 0])
    visuals.append((txt_title, "lbl_title_emit", label_args))
    
    return visuals

##### CUBE EXPORT ##########

def save_cube(filename, mol, data_grid, nx=50, ny=50, nz=50, comment="Density"):
    # Constant
    to_bohr = 1.889726125 
    
    # 1. Header Values from  Bounds
    b = data_grid.bounds
    origin_bohr = np.array([b[0], b[2], b[4]]) * to_bohr
    
    # Calculate Spacing (Bohr)
    spacing_bohr = [
        ((b[1] - b[0]) / (nx - 1)) * to_bohr,
        ((b[3] - b[2]) / (ny - 1)) * to_bohr,
        ((b[5] - b[4]) / (nz - 1)) * to_bohr
    ]

    # --- Write CUBE FILE ---
    with open(filename, 'w') as f:
        f.write(f"Generated with PySCF-GUI\n")
        f.write(f"{comment}\n")
        
        # Atoms & Origin (Number of Atoms, x, y, z)
        f.write("%5d%12.6f%12.6f%12.6f\n" % (mol.natm, *origin_bohr))
        
        # Grid Definition (nx, dx, 0, 0), (ny, 0, dy, 0), (nz, 0, 0, dz)
        f.write("%5d%12.6f%12.6f%12.6f\n" % (nx, spacing_bohr[0], 0.0, 0.0))
        f.write("%5d%12.6f%12.6f%12.6f\n" % (ny, 0.0, spacing_bohr[1], 0.0))
        f.write("%5d%12.6f%12.6f%12.6f\n" % (nz, 0.0, 0.0, spacing_bohr[2]))
        
        # Atoms (Atomic Number, Charge, x, y, z) - Koordinates in Bohr
        for i in range(mol.natm):
            z = int(mol.atom_charge(i))
            c = mol.atom_coord(i) # PySCF yields Bohr
            f.write("%5d%12.6f%12.6f%12.6f%12.6f\n" % (z, float(z), *c))

        # --- DATA-FIX ---
        # IMPORTANT: PyVista grids often use (X, Y, Z) with Fortran order.
        # Cube files require (X, Y, Z) with C-order (Z as the fastest-varying index).
        scalar_name = data_grid.array_names[0]
        data_flat = data_grid.point_data[scalar_name]
        
        # Convert in 3D (nx, ny, nz)
        # If the meshgrid was created with indexing='ij':
        data_3d = data_flat.reshape((nx, ny, nz), order='F') 
        #data_3d_final = data_3d.transpose(2, 1, 0)
        
        # In Case Transpose from (X, Y, Z) to (X, Z, Y) is needed
        # most stable way for VMD/Avogadro:
        flat_to_write = data_3d.flatten(order='C')

        # Formatted export (6 values per line).
        for i, val in enumerate(flat_to_write):
            f.write("%13.5E" % val)
            if (i + 1) % 6 == 0:
                f.write("\n")
        if len(flat_to_write) % 6 != 0: f.write("\n")

def save_xyz(filename, mol):
    # Constants
    to_bohr = 1.889726125 
    
    # ---- XYZ FILE ----
    new_fname = Path(filename).with_suffix(".xyz")

    element_dic = defaultdict(lambda: "X", {
        1: "H",   # Hydrogen
        5: "B",   # Boron
        6: "C",   # Carbon
        7: "N",   # Nitrogen
        8: "O",   # Oxygen
        9: "F",   # Fluorine
        14: "Si", # Silicon
        15: "P",  # Phosphorus
        16: "S",  # Sulfur
        17: "Cl", # Chlorine
        35: "Br", # Bromine
        53: "I",  # Iodine
        21: "Sc", # Scandium
        22: "Ti", # Titanium
        23: "V",  # Vanadium
        24: "Cr", # Chromium
        25: "Mn", # Manganese
        26: "Fe", # Iron
        27: "Co", # Cobalt
        28: "Ni", # Nickel
        29: "Cu", # Copper
        30: "Zn", # Zinc
        46: "Pd", # Palladium
        47: "Ag", # Silver
        74: "W",  # Tungsten
        78: "Pt", # Platinum
        79: "Au", # Gold
        80: "Hg"  # Mercury
    })

    #corresponding xyz file
    with open(new_fname, 'w') as f:      
        # Header (Strict column format)
        f.write(f"{mol.natm}\n\n")
        
        # Atoms (Directly from  PySCF - Bohr!)
        for i in range(mol.natm):
            z = int(mol.atom_charge(i)) # guarantee integer value
            e_symb=element_dic.get(z,"X")
            # 1. Column Identifier (Int), 2. Column Charge (Float)
            ca = mol.atom_coord(i) / to_bohr # Bohr Coordinates from PySCF
            
            # EXACT FORMAT: 5-digit integer followed by 4x 12-digit floats
            f.write("%-2s %12.6f %12.6f %12.6f\n" % (e_symb, ca[0], ca[1], ca[2]))

class CubeWorkerThread(QThread):
    finished = Signal(str)  # returns filename
    error = Signal(str)

    def __init__(self, data_obj, filename, nx=50, ny=50, nz=50, padding=4):
        super().__init__()
        self.data_obj = data_obj
        self.filename = filename
        self.nx = nx
        self.ny = ny
        self.nz = nz
        self.padding = padding
        self._abort = False

    def abort(self):
        """Sets the flag to signal an early exit strategy between calculation stages."""
        self._abort = True

    def run(self):
        try:
            # Constant
            to_bohr = 1.889726125 

            # 1. Preparation (Multiprocessing via OpenMP)
            mol = self.data_obj.mol

            dm = get_validated_dm(mol, self.data_obj.mo_coeff, self.data_obj.mo_occ)

            # === Exit Point 1 ===
            if self._abort or self.isInterruptionRequested():
                print("CubeWorker aborted cleanly before grid definition.")
                return
            
            # 2. Grid Definition directly in BOHR (Standard for Cube-Files)
            # large padding to prevent cut-off
            padding_bohr = self.padding * to_bohr 
            at_coords_bohr = mol.atom_coords() # PySCF yields Bohr
            
            mins = np.min(at_coords_bohr, axis=0) - padding_bohr
            maxs = np.max(at_coords_bohr, axis=0) + padding_bohr
            
            xs = np.linspace(mins[0], maxs[0], self.nx)
            ys = np.linspace(mins[1], maxs[1], self.ny)
            zs = np.linspace(mins[2], maxs[2], self.nz)
            
            # Calculate Spacing (Bohr)
            spacing_bohr = [
                ((maxs[0] - mins[0]) / (self.nx - 1)) ,
                ((maxs[1] - mins[1]) / (self.ny - 1)) ,
                ((maxs[2] - mins[2]) / (self.nz - 1)) 
                ]
            
            # Generate all Grid Points
            grid_points = lib.cartesian_prod([xs, ys, zs])
            # === Exit Point 2 ===
            if self._abort or self.isInterruptionRequested():
                print("CubeWorker aborted cleanly before heavy ESP integration.")
                return
            
            # 3. ESP-Calculation
            v_mat = mol.intor('int1e_grids', grids=grid_points)
            v_elec = -np.einsum('kij,ij->k', v_mat, dm)

            # === Exit Point 3 ===
            if self._abort or self.isInterruptionRequested():
                print("CubeWorker aborted cleanly between electron and nuclear V-calculation.")
                return
            
            at_charges = mol.atom_charges()
            diff = grid_points[:, None, :] - at_coords_bohr[None, :, :]
            dists = np.sqrt(np.einsum('ijk,ijk->ij', diff, diff))
            v_nuc = np.sum(at_charges / dists, axis=1)
            
            v_tot_flat = v_elec + v_nuc
            # === Exit Point 4 ===
            if self._abort or self.isInterruptionRequested():
                print("CubeWorker aborted cleanly before transposing data grids.")
                return
            
            # --- Fix
            # PyVista/lib.cartesian_prod uses Fortran-style ordering (X-Y-Z)
            v_3d = v_tot_flat.reshape((self.nx, self.ny, self.nz), order='F')
            # Cube files require C-order (Z as the fastest-varying index).
            v_3d_final = v_3d.transpose(2, 1, 0) 
            final_data = v_3d_final.flatten(order='C')
            # === Exit Point 5 ===
            if self._abort or self.isInterruptionRequested():
                print("CubeWorker aborted cleanly before writing file to disk.")
                return

            # 4. Write Cube File
            self._write_cube_file(mol, final_data, mins, spacing_bohr)
            
            self.finished.emit(self.filename)
            
        except Exception as e:
            self.error.emit(str(e))

    def _write_cube_file(self, mol, data, origin, spacing):
        with open(self.filename, 'w') as f:
            f.write("ESP Cube File - Generated by BatchMol (Parallel)\n")
            f.write("Electrostatic Potential in Hartree (Atomic Units)\n")
            
            # NAtoms, Origin (Bohr)
            f.write(f"{mol.natm:5d} {origin[0]:12.6f} {origin[1]:12.6f} {origin[2]:12.6f}\n")
            
            # Grid Vectors (Number, Stepsize)
            f.write(f"{self.nx:5d} {spacing[0]:12.6f} {0.0:12.6f} {0.0:12.6f}\n")
            f.write(f"{self.ny:5d} {0.0:12.6f} {spacing[1]:12.6f} {0.0:12.6f}\n")
            f.write(f"{self.nz:5d} {0.0:12.6f} {0.0:12.6f} {spacing[2]:12.6f}\n")
            
            # Atoms (Z, Charge, x, y, z in Bohr)
            for i in range(mol.natm):
                z_num = int(mol.atom_charge(i)) # Ordnungszahl
                c = mol.atom_coord(i)
                f.write(f"{z_num:5d} {float(z_num):12.6f} {c[0]:12.6f} {c[1]:12.6f} {c[2]:12.6f}\n")
            
            # Data Blocks (6 values per Line)
            for i in range(0, len(data), 6):
                line_vals = data[i:i+6]
                f.write(" ".join(f"{v:13.5E}" for v in line_vals) + "\n")

##### FREQ Animation ########
class FreqStepDialog(QDialog):
    def __init__(self, n_steps=100, parent=None):  # Pass integer default
        super().__init__(parent)
        self.setWindowTitle("Vibrational Animation Setup")
        self.setMinimumWidth(250)
        layout = QVBoxLayout(self)

        layout.addWidget(QLabel("Select Mode for Vib Animation Export:"))

        self.combo = QComboBox(self)
        modes = ['Blender', 'POVRay', 'mp4']
        self.combo.addItems(modes)
        layout.addWidget(self.combo)

        layout.addWidget(QLabel("Enter Animation Steps per Period:"))

        # FIX: Using QSpinBox instead of QLineEdit ensures the user can ONLY enter integers!
        self.spin_box = QSpinBox(self)
        self.spin_box.setRange(10, 1000)
        self.spin_box.setSingleStep(10)
        self.spin_box.setValue(int(n_steps))
        layout.addWidget(self.spin_box)
        
        # OK and Cancel Buttons
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        
    def get_data(self):
        # FIX: Returns the clean integer directly without lowercase/uppercase string method issues!
        return self.combo.currentText().strip(), self.spin_box.value()

## BLD-OneFile
def draw_mol_bld(atom_points, atom_types):
    all_parts = []
    # create PolyData-Object from all points
    atoms_poly = pv.PolyData(atom_points)
    # add atom-tpye as scalar for coloring
    atoms_poly.point_data["colors"] = atom_types
    #sphere as template
    #sphere_source = pv.Sphere(radius=0.3, theta_resolution=20, phi_resolution=20)
    # color mapping:
    # glyph object contains original atom IDs, Lookup Table (LUT) can be used
    # loop over type  
    u_types = np.unique(atom_types)
    for atom_type in u_types:
        color = cpk_colors[atom_type]
        mask = atom_types == atom_type
        if np.any(mask):
            sub_atoms = atoms_poly.extract_points(mask)
            r=get_radius_by_group(atom_type)
            sphere_source = pv.Sphere(radius=r, theta_resolution=20, phi_resolution=20)   
            glyphs = sub_atoms.glyph(geom=sphere_source, scale=False, orient=False)
            
            rgb = (np.array(pv.Color(color).float_rgb) * 255).astype(np.uint8)
            colors_array = np.tile(rgb, (glyphs.n_points, 1))
            glyphs.point_data["RGB"] = colors_array
            all_parts.append(glyphs)
    
    # --- Bonds as single net
    lines = []
    for i in range(len(atom_points)):
        type_i = int(atom_types[i])
        rad_i = cov_radii.get(type_i, default_radius)
        for j in range(i + 1, len(atom_points)):
            type_j = int(atom_types[j])
            rad_j = cov_radii.get(type_j, default_radius) 
            dist = np.linalg.norm(atom_points[i] - atom_points[j])
            bd_threshold = rad_i + rad_j + 0.6
            if 0.6 < dist < bd_threshold:
                # only indices of linked points are saved
                lines.append([2, i, j]) # 2: line conects two points      
    tubes = None
    if lines:
        # Create PolyData-Object for lines
        bonds_poly = pv.PolyData(atom_points)
        bonds_poly.lines = np.hstack(lines)
        # convert lines into tubes
        tubes = bonds_poly.tube(radius=0.06)
        # bond color
        bond_rgb = (np.array(pv.Color("lightgray").float_rgb) * 255).astype(np.uint8)
        tubes.point_data["RGB"] = np.tile(bond_rgb, (tubes.n_points, 1))
        all_parts.append(tubes)
    # merge all meshes
    if not all_parts:
        return None 
    combined = all_parts[0].merge(all_parts[1:])
    return combined

class OneFileExportWorker(QThread):
    finished = Signal(str) # finish send 'script_name'
    error = Signal(str) # error send e

    def __init__(self, atom_points, atom_types, filename, name, script_name):
        super().__init__()
        self.atom_points = atom_points
        self.atom_types = atom_types
        self.filename = filename
        self.name = name
        self.script_name = script_name
        
        # FIX: Explicitly initialize the internal abort flag
        self._abort = False

    def abort(self):
        """Sets the flag to signal an early exit strategy."""
        self._abort = True

    def run(self):
        pl = None
        try:
            # We configure the off-screen plotter context safely inside the run thread
            pl = pv.Plotter(off_screen=True)
            length = len(self.atom_points)
            
            for i in range(length):
                # === THE LIFESAVING LOOP CHECK ===
                # We check both our custom abort flag AND the native Qt interruption trigger.
                # If either is active, we stop immediately!
                if self._abort or self.isInterruptionRequested():
                    # Clean up the graphics context before leaving to prevent VTK memory deadlocks
                    pl.close()
                    return  # Stop the thread execution right here without emitting 'finished'
                    
                pts = np.array(self.atom_points[i])
                types = self.atom_types[i]
                
                # Heavy geometry operation
                mesh = draw_mol_bld(pts, types)
                
                # Generate a unique name for the Blender script
                pl.add_mesh(mesh, name=f"{self.name}_{i:03d}", scalars="RGB", rgb=True)
                
            # Only export and finish if the loop successfully completed all frames
            pl.export_gltf(self.filename)
            pl.close()
            self.finished.emit(f'{self.script_name}')
            
        except Exception as e:
            # Safe cleanup guard if a regular crash happens during mesh drawing
            if pl is not None:
                try:
                    pl.close()
                except:
                    pass
            self.error.emit(str(e))

def generate_blender_script_one(script_name, ver_no='2.x'):

    blender_script = f"""# created with OrbVista {ver_no} (C) 2026 by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for OrbVista Blender Animation
# ==============================================================================
# A) Run This Script in Blender
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' use 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
# ==============================================================================
 
import bpy, re, os

# --- Helper: Natural Sort ---
def natural_key(text):
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', text)]

# 1. Protection & Controller Setup
protected_keywords = ["Camera", "Plane", "Cylinder", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY"]

if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.collection.objects.link(cntrl)
    cntrl.empty_display_type = 'ARROWS'
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. THE DUMMY KILLER: Hide all template dummies from the start
for obj in bpy.data.objects:
    if "DUMMY" in obj.name.upper():
        obj.scale = (0, 0, 0)
        obj.hide_render = True

# 3. Collect and Sort all imported Meshes
all_meshes = [o for o in bpy.data.objects if o.type == 'MESH' and not any(p.upper() in o.name.upper() for p in protected_keywords)]
all_meshes.sort(key=lambda o: natural_key(o.name))

# 4. Master Material Link & Animation
master_mat = bpy.data.materials.get("MASTER_Molecule")

for i, obj in enumerate(all_meshes):
    target_frame = i + 1 
    
    # Parenting & Transform-Fix
    obj.parent = cntrl
    obj.matrix_parent_inverse = cntrl.matrix_world.inverted()
    
    if master_mat:
        obj.data.materials.clear()
        obj.data.materials.append(master_mat)

    # --- Animation (Visibility via Scale) ---
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=target_frame - 1)
    
    # Show Geometry
    obj.scale = (1, 1, 1) if len(obj.data.vertices) > 0 else (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=target_frame)
    
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=target_frame + 1)
    
    # Constant interpolation
    if obj.animation_data and obj.animation_data.action:
        act = obj.animation_data.action
        if hasattr(act, "fcurves"):
            for fc in act.fcurves:
                for kp in fc.keyframe_points:
                    kp.interpolation = 'CONSTANT'

# 5. Scene Finalize
if all_meshes:
    bpy.context.scene.frame_end = len(all_meshes)
    bpy.context.scene.frame_set(1)
    print(f"One-File Sync complete: {{len(all_meshes)}} Frames ready. Dummies hidden.")
"""
    with open(script_name, "w") as f:
        f.write(blender_script)

## POVRay

def freq_export_pov_header(length, filename="test.inc", object_name="name", ver_no='2.x'):
    short_filename = os.path.basename(filename)
    with open(filename, 'w') as f:
        f.write(f"""\
// created with OrbVista {ver_no} (C)2026 Dr. Tobias Schulz
// IRC Trajectory as Array of Molecules
// #include "{short_filename}" into povray
// ---- use "object{{{object_name}[i]}}" in code
//declare molecule object array
#declare {object_name} = array[{length+1}];
//
// ---- Atom and Bond Section
//transparency
#declare trans_bd = 0;
#declare trans_atom = 0;
//atom radius
#declare atom_rad_h = 0.24;
#declare atom_rad_2 = 0.35;
#declare atom_rad_3 = 0.42;
#declare atom_rad_def = 0.5;
#declare bond_rad = 0.08;
// predefined finishes:
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// Define Bond Finishes
#declare Fin_Bd_Std = finish {{ phong 0.2 ambient 0.2 }}
// Select bond Finish
#declare BdFinish = Fin_Bd_Std;
// Definde Atom finishes
#declare Fin_Atom_Std = finish {{ phong 0.6 specular 0.4 ambient 0.2 }}
// select Atom Finish
#declare AtomFinish = Fin_Atom_Std;
///////////////////////////////////
        """) 

def freq_export_pov_mol(points, atom_types,filename="test.inc", object_name="name", idx=0):
    #AtomsGroup
    with open(filename, 'a') as f:
        f.write(f"//Begin of Section {idx}  \n")
        f.write(f"#declare AtomsGroup_{idx} = union {{\n")
        for i, pos in enumerate(points):
            val = int(atom_types[i])
            # get colors from Color Dictionary
            color_name = cpk_colors.get(val, "magenta")
            # Conversion of Names to RGB for POV-Ray 
            rgb = {"white": "<1,1,1>", "gray": "<.3,.3,.3>", "blue": "<0,0,1>", 
                "red": "<1,0,0>", "orange": "<1, 0.55, 0>", "yellow": "<1,1,0>", 
                "brown": "<1,0.65,0>", "darkred": "<0.5,0,0>", "green": "<0, 0.82,0>"}.get(color_name, "<1,0,1>")

            atomic_num = int(atom_types[i])
            match atomic_num:
                case 1: # Hydrogen
                    rad_var = "atom_rad_h"
                case _ if 3 <= atomic_num <= 10: # 2nd period (He-Ne)
                    rad_var = "atom_rad_2"
                case _ if 11 <= atomic_num <= 18: # 3rd period (Na-Ar)
                    rad_var = "atom_rad_3"
                case _: # every other element
                    rad_var = "atom_rad_def"

            f.write(f"  sphere {{ <{pos[0]:.4f}, {pos[1]:.4f}, {pos[2]:.4f}>, {rad_var}\n")
            f.write(f"    pigment {{ color rgb {rgb} filter trans_atom }}\n")
            f.write("    finish { AtomFinish }\n")
            f.write("  }\n")
        f.write("}\n")
    #BondsGroup
    with open(filename, 'a') as f:
        f.write(f"#declare BondsGroup_{idx} = union {{\n")
        for i in range(len(points)):
            type_i = int(atom_types[i])
            rad_i = cov_radii.get(type_i, default_radius)
            for j in range(i + 1, len(points)):
                type_j = int(atom_types[j])
                rad_j = cov_radii.get(type_j, default_radius) 
                bd_threshold = rad_i + rad_j + 0.6
                dist = np.linalg.norm(points[i] - points[j])
                # Threshold for Bonds in Angstrom
                if 0.6 < dist < bd_threshold:
                    p1 = points[i]
                    p2 = points[j]
                    f.write(f"  cylinder {{ <{p1[0]:.4f}, {p1[1]:.4f}, {p1[2]:.4f}>, "
                            f"<{p2[0]:.4f}, {p2[1]:.4f}, {p2[2]:.4f}>, bond_rad\n")
                    f.write("    pigment { color rgb <0.7, 0.7, 0.7> filter trans_bd }\n")
                    f.write("    finish { BdFinish }\n")
                    f.write("  }\n")
        f.write("}\n")
# combine all objects
    with open(filename, 'a') as f:
        f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name}[{idx}] = union {{
    object {{AtomsGroup_{idx}}}
    object {{BondsGroup_{idx}}}
}}
// End of Section {idx}
        """)


