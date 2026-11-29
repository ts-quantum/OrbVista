import numpy as np
import pyvista as pv
from scipy.interpolate import Rbf #### check!!!
from scipy.spatial import cKDTree
from PySide6.QtWidgets import QDialog, QVBoxLayout, QLabel, QComboBox, QDialogButtonBox

#### NICS INPUT GENERATOR
def cuboid(real_points, padding):
    """
    Calculates the oriented bounding box (OBB) along the principal inertia axes,
    the principal axes, and the ellipsoid.
    """
    # 1. Determine the geometric center
    center = np.mean(real_points, axis=0)
    
    # 2. Shift the points to the origin for the principal-axis transformation (PCA)
    shifted_points = real_points - center
    
    # 3. Calculate the covariance matrix and determine the eigenvectors (principal axes)
    # The columns of 'eigenvectors' are the molecule's actual 3D direction vectors.
    cov_matrix = np.cov(shifted_points, rowvar=False)
    _, eigenvectors = np.linalg.eigh(cov_matrix)
    
    # 4. Project the points into the local principal-axis coordinate system
    local_points = shifted_points @ eigenvectors
    
    # Get the minimum and maximum values in the local system
    min_l = local_points.min(axis=0)
    max_l = local_points.max(axis=0)
    
    # Calculate the semi-axes (a, b, c) in the local system and add the padding
    a = ((max_l[0] - min_l[0]) / 2.0) + padding
    b = ((max_l[1] - min_l[1]) / 2.0) + padding
    c = ((max_l[2] - min_l[2]) / 2.0) + padding
    
    # Determine the exact center of the oriented box.
    # It may differ slightly from the centroid for asymmetric structures.
    local_center = (min_l + max_l) / 2.0
    box_center = center + local_center @ eigenvectors.T

    # Build a 4x4 transformation matrix to rotate and translate the box into global space
    transform_matrix = np.eye(4)
    transform_matrix[:3, :3] = eigenvectors  # Rotation along the principal axes
    transform_matrix[:3, 3] = box_center     # Translation to the box center
    return a, b, c, transform_matrix, eigenvectors, box_center

def draw_nics_shell_geometry(real_points, N=40, padding=1.5):
    """
    Calculates the oriented bounding box (OBB) along the principal inertia axes,
    the principal axes, and the ellipsoid.
    """
    a, b, c, transform_matrix, _, _ = cuboid(real_points, padding)

    # === THE DEFINITIVE PYVISTA ELLIPSOID CONVERSION =========================
    # Verified Formula from hardware data: Bq = res^2 - 3*res + 4
    # Solving for res via pq-formula yields the perfect inverse:
    # res = (3 + sqrt(4 * N - 7)) / 2
    # =================================================================
    if N > 4:
        # Mathematisch exakte Auflösung berechnen und kaufmännisch runden
        res = int(np.round((3.0 + np.sqrt(4.0 * N - 7.0)) / 2.0))
    else:
        res = 3  # Absolutes Minimum für das Mesh
        
    # Sicherheitsgrenze nach unten (unter 2 stürzt PyVista ab)
    res = max(2, res)
    
    # =====================================================================
    # COMPONENT 1: The transparent, correctly rotated PyVista ellipsoid
    # =====================================================================
    # IMPORTANT: Create the ellipsoid at the origin (0, 0, 0) first
    ellipsoid_mesh = pv.ParametricEllipsoid(
        xradius=a, 
        yradius=b, 
        zradius=c, 
        center=[0.0, 0.0, 0.0],
        u_res=res,  
        v_res=res
    )
    
    # Apply the rotation to align the ellipsoid with the principal axes
    ellipsoid_mesh.transform(transform_matrix, inplace=True)
    
    return ellipsoid_mesh

def gen_bounding_plane(coords, n_x, n_y):
    # =====================================================================
    # 5. BUILD THE LOCAL 2D COORDINATE SYSTEM OF THE PLANE
    # =====================================================================
    
    p1, p2, p3 = coords[0], coords[1], coords[2]
    
    # 1. Define the first axis (U) along the line from P1 to P2
    u_vec = p2 - p1
    u_axis = u_vec / np.linalg.norm(u_vec)
    
    # 2. Calculate the normal (the plane's Z axis) using the cross product
    normal = np.cross(p2 - p1, p3 - p1)
    normal_axis = normal / np.linalg.norm(normal)
    
    # 3. The second axis (V) is perpendicular to U and the normal
    v_axis = np.cross(normal_axis, u_axis)
    
    # =====================================================================
    # 6. MIN/MAX PROJECTION: Project the three points into the 2D system
    # =====================================================================
    # Use P1 as the local origin (0, 0) of the plane
    local_u = [0.0, np.dot(p2 - p1, u_axis), np.dot(p3 - p1, u_axis)]
    local_v = [0.0, np.dot(p2 - p1, v_axis), np.dot(p3 - p1, v_axis)]
    
    # Get the exact minimum and maximum bounds of the three points in the 2D system
    min_u, max_u = min(local_u), max(local_u)
    min_v, max_v = min(local_v), max(local_v)
    
    # =====================================================================
    # 7. GENERATE THE REGULAR RECTANGULAR GRID IN 2D SPACE
    # =====================================================================
    
    u_vals = np.linspace(min_u, max_u, n_x)
    v_vals = np.linspace(min_v, max_v, n_y)
    
    # Build a meshgrid for the flat 2D matrix
    U, V = np.meshgrid(u_vals, v_vals)
    
    # =====================================================================
    # 8. TRANSFORM THE POINTS BACK INTO GLOBAL 3D SPACE
    # =====================================================================
    # Convert each 2D grid point back into actual XYZ coordinates
    grid_x = p1[0] + U * u_axis[0] + V * v_axis[0]
    grid_y = p1[1] + U * u_axis[1] + V * v_axis[1]
    grid_z = p1[2] + U * u_axis[2] + V * v_axis[2]
    
    # Build a PyVista StructuredGrid from the XYZ matrices.
    # It behaves visually like a pv.Plane but is custom-built.
    preview_plane_mesh = pv.StructuredGrid(grid_x, grid_y, grid_z)

    return preview_plane_mesh

def generate_iso_surface_nics_points(iso_mesh, n_points=150):
        """
        Projects homogeneous Fibonacci sphere vectors onto the computed real 
        electron density iso-surface to find the exact XYZ coordinates for Bq atoms.
        """

        # 2. Calculate the center of the molecule as the ray origin
        # We use the center of mass/bounds of the iso-surface mesh
        center = np.array(iso_mesh.center)

        # 3. Generate perfectly uniform direction vectors using a Fibonacci Sphere algorithm
        # This prevents any clustering effects at the molecular poles
        vectors = []
        phi = np.pi * (np.sqrt(5.0) - 1.0)  # Golden angle in radians

        for i in range(n_points):
            y = 1.0 - (i / float(n_points - 1)) * 2.0  # y goes from 1 to -1
            radius = np.sqrt(1.0 - y * y)              # Radius at y

            theta = phi * i  # Golden angle increment

            x = np.cos(theta) * radius
            z = np.sin(theta) * radius

            vectors.append([x, y, z])
            
        vectors = np.array(vectors)

        # 4. Ray-Tracing: Intersect each vector with the real quantum chemical surface
        bq_points = []
        max_distance = 50.0  # Large bounding radius for the ray calculation

        for vec in vectors:
            # Define a ray starting far outside, passing through the surface to the center
            stop_point = center + vec * max_distance
            start_point = center  # Ray shoots from the inside out

            # PyVista's high-performance hardware-accelerated ray tracer
            intersection_points, _ = iso_mesh.ray_trace(start_point, stop_point)

            if len(intersection_points) > 0:
                # We take the first intersection point where the ray breaks through the shell
                bq_points.append(intersection_points[0])
            else:
                # Fallback: If a highly irregular surface has a fold, find the nearest vertex
                # to prevent losing points on very complex structures
                closest_point_id = iso_mesh.find_closest_point(center + vec * 3.0)
                bq_points.append(iso_mesh.points[closest_point_id])

        nics_bq_points = np.array(bq_points)

        return nics_bq_points

def generate_radial_nics_points(center, normal, max_radius=3.0, rings=5, points_per_ring=12):
    """
    Generates a circular point grid in space, aligned with the ring plane
    defined by the center and normal vector.
    """

    # 1. Create two perpendicular vectors within the plane
    # Choose an arbitrary vector that is not parallel to the normal
    random_vec = np.array([1.0, 0.0, 0.0]) if abs(normal[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    # The cross product provides the first tangent vector in the plane
    u = np.cross(normal, random_vec)
    u /= np.linalg.norm(u)
    # Create the second perpendicular vector in the plane
    v = np.cross(normal, u)

    radial_points = []

    # 2. The center itself is the first point
    radial_points.append(center)

    # 3. Iterate over the rings with increasing radius
    for r_idx in range(1, rings + 1):
        # Distribute the radii evenly from near zero to max_radius
        radius = (r_idx / rings) * max_radius

        # Distribute points around this ring (angles from 0 to 2*pi)
        for p_idx in range(points_per_ring):
            angle = (p_idx / points_per_ring) * 2 * np.pi

            # Punkt in der lokalen Ebene berechnen
            local_point = center + radius * np.cos(angle) * u + radius * np.sin(angle) * v
            radial_points.append(local_point)

    return np.array(radial_points)

### NICS Plot Dialog
class NICS_Dialog(QDialog):
    def __init__(self, parent=None):  # Pass integer default
        super().__init__(parent)
        self.setWindowTitle("NICS Plot Setup")
        self.setMinimumWidth(250)
        layout = QVBoxLayout(self)

        layout.addWidget(QLabel("Select NICS Surface Type:"))

        self.combo_surf = QComboBox(self)
        surf = ['plane', 'ellipsoid', 'iso-surface']
        self.combo_surf.addItems(surf)
        layout.addWidget(self.combo_surf)

        layout.addWidget(QLabel("Select NICS Plot Type:"))

        self.combo_mode = QComboBox(self)
        mode = ['isotropic', 'zz']
        self.combo_mode.addItems(mode)
        layout.addWidget(self.combo_mode)
        
        # OK and Cancel Buttons
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        
    def get_data(self):
        # FIX: Returns the clean integer directly without lowercase/uppercase string method issues!
        return self.combo_surf.currentText().strip(), self.combo_mode.currentText().strip()

#### NICS Plot
def get_normal_for_point(i, global_control_pts):
    """
    Calculates the exact global normal vector of the flat slicing plane
    from the three extended control points. Safe against NaN values.
    """
    p1, p2, p3 = global_control_pts[0], global_control_pts[1], global_control_pts[2]
    v1 = p2 - p1
    v2 = p3 - p1
    
    normal = np.cross(v1, v2)
    norm = np.linalg.norm(normal)
    if norm < 1e-8:
        # Failsafe for coincident points, using the global Z axis
        return np.array([0.0, 0.0, 1.0])
        
    return normal / norm

def get_ellipsoid_normal_for_point(i, nics_points, center, halbachsen):
    """
    Calculates the exact local surface normal vector
    for point i on a curved ellipsoid surface.
    Safe against points at the molecular center.
    """
    point = nics_points[i]
    a, b, c = halbachsen
    
    # Mathematical gradient of the ellipsoid surface
    nx = 2 * (point[0] - center[0]) / (a ** 2)
    ny = 2 * (point[1] - center[1]) / (b ** 2)
    nz = 2 * (point[2] - center[2]) / (c ** 2)
    
    n_i = np.array([nx, ny, nz])
    
    # --- CORRECTION: NUMERICAL SAFETY NET ---
    norm = np.linalg.norm(n_i)
    if norm < 1e-7:
        # Failsafe: If the point is at the center, use the global Z axis
        # to prevent NaN values and keep the loop running.
        return np.array([0.0, 0.0, 1.0])
        
    return n_i / norm

def reconstruct_rbf_surface(nics_points, grid_resolution=40):
    """
    Reconstructs a perfectly smooth, organic surface from scattered NICS points
    using a 3D Radial Basis Function (RBF) distance field with explicit
    inner and outer boundary constraints to prevent surface blowing up.
    """

    # 1. Determine the geometric center of the point cloud
    center = nics_points.mean(axis=0)
    
    # 2. Prepare the RBF training data lists
    x_train = []
    y_train = []
    z_train = []
    d_train = []
    
    # CONDITION A: Real surface points get a value of 0.0
    for pt in nics_points:
        x_train.append(pt[0])
        y_train.append(pt[1])
        z_train.append(pt[2])
        d_train.append(0.0)
        
        # CONDITION B: Inject an outer ghost shell (Exterior Constraints)
        # calculate the vector from center to the surface point and push it outwards
        vec = pt - center
        norm = np.linalg.norm(vec)
        if norm > 0.001:
            # Push outwards by a safe shell distance of 0.8 Angstrom
            outer_pt = pt + (vec / norm) * 0.8
            x_train.append(outer_pt[0])
            y_train.append(outer_pt[1])
            z_train.append(outer_pt[2])
            d_train.append(1.0) # Outer space must strictly be positive!

    # CONDITION C: Inside anchor - Center point gets a value of -1.0
    x_train.append(center[0])
    y_train.append(center[1])
    z_train.append(center[2])
    d_train.append(-1.0)
    
    # 3. Initialize the 3D RBF Interpolator
    # 'linear' with a small smooth anchor is extremely stable against edge oscillations
    rbf_3d = Rbf(
        x_train, y_train, z_train, d_train,
        function='linear',
        smooth=1e-2
    )
    
    # 4. Create a clean, uniform 3D bounding box (ImageData) around the points
    mins = nics_points.min(axis=0) - 1.5
    maxs = nics_points.max(axis=0) + 1.5
    
    grid_x = np.linspace(mins[0], maxs[0], grid_resolution)
    grid_y = np.linspace(mins[1], maxs[1], grid_resolution)
    grid_z = np.linspace(mins[2], maxs[2], grid_resolution)
    
    X, Y, Z = np.meshgrid(grid_x, grid_y, grid_z, indexing='ij')
    
    # 5. Evaluate the RBF function on the entire 3D grid space
    flat_X = X.ravel()
    flat_Y = Y.ravel()
    flat_Z = Z.ravel()
    
    interpolated_field = rbf_3d(flat_X, flat_Y, flat_Z)
    
    # 6. Build the PyVista ImageData context
    grid = pv.ImageData()
    grid.dimensions = (grid_resolution, grid_resolution, grid_resolution)
    grid.spacing = (
        (maxs[0] - mins[0]) / (grid_resolution - 1),
        (maxs[1] - mins[1]) / (grid_resolution - 1),
        (maxs[2] - mins[2]) / (grid_resolution - 1)
    )
    grid.origin = mins
    grid.point_data["distance_field"] = interpolated_field.reshape(X.shape, order='F').ravel(order='C')
    
    # 7. Extract the isosurface precisely at 0.0 (where our real Bq points live!)
    smooth_surface = grid.contour([0.0], scalars="distance_field")
    
    return smooth_surface

# Alternative Surface Interpolation Method
def reconstruct_deformed_ellipsoid(nics_points, u_res=30, v_res=30):
    """
    Constructs a parametric ellipsoid and organically deforms its vertices
    to precisely morph into the shape of the scattered NICS points cloud.
    """
    # 1. Base Ellipsoid Definition (Your existing code)
    center = nics_points.mean(axis=0)
    a = np.abs(nics_points[:, 0] - center[0]).max()
    b = np.abs(nics_points[:, 1] - center[1]).max()
    c = np.abs(nics_points[:, 2] - center[2]).max()

    ellipsoid = pv.ParametricEllipsoid(
        xradius=a, yradius=b, zradius=c,
        center=center,
        u_res=u_res, v_res=v_res
    )
    
    # 2. Extract vertices for manipulation
    ellipsoid_pts = np.array(ellipsoid.points)
    
    # 3. Use an ultra-fast cKDTree to map spatial distances
    # This allows us to pull or push the ellipsoid shell towards the nearest real Bq point!
    tree = cKDTree(nics_points)
    
    # Find the single closest real Bq point for each high-res ellipsoid vertex
    distances, indices = tree.query(ellipsoid_pts)
    closest_bq_pts = nics_points[indices]
    
    # 4. Deform the mesh vertices smoothly
    # We calculate the vector from the molecule center to the ellipsoid vertex
    radial_vectors = ellipsoid_pts - center
    radial_lengths = np.linalg.norm(radial_vectors, axis=1, keepdims=True)
    
    # Prevent division by zero if a vertex lands exactly on the center
    radial_lengths[radial_lengths == 0] = 1.0
    radial_normals = radial_vectors / radial_lengths
    
    # Project the nearest true Bq position onto the radial vector 
    # to find the exact target shell radius at this spatial angle!
    target_vectors = closest_bq_pts - center
    target_radii = np.einsum('ij,ij->i', target_vectors, radial_normals)
    
    # Apply a gentle Gaussian distance blend (soft morphing) to keep it perfectly smooth
    # and prevent jagged spikes if points are scattered unevenly.
    blend_factor = np.exp(-distances**2 / (2 * 0.8**2))
    
    # Interpolate the new deformed coordinates
    deformed_radii = (1.0 - blend_factor) * radial_lengths.flatten() + blend_factor * target_radii
    deformed_pts = center + radial_normals * deformed_radii[:, None]
    
    # 5. Push the modified coordinates back into the PyVista container
    ellipsoid.points = deformed_pts
    
    # 6. Apply final light smoothing to iron out any micro-kinks from the morphing
    fine_plane = ellipsoid.clean().triangulate().smooth(n_iter=30, relaxation_factor=0.05)
    
    return fine_plane

def plot_nics_data(types, points, surface, modus, nics_tensor, nics_data):
    # All atoms loaded in the first step
    all_types = types
    all_points = points

    # Prepare lists for the indices
    real_indices = []
    nics_indices = []

    # Iterate over all atoms
    for i in range(len(all_types)):
        if str(all_types[i]) == '0': # 'Bq'
            nics_indices.append(i)
        else:
            real_indices.append(i)

    # 2. Build the coordinate arrays using the identified indices
    real_points = np.array([all_points[idx] for idx in real_indices])
    real_types = [all_types[idx] for idx in real_indices]
    nics_points = np.array([all_points[idx] for idx in nics_indices])

    if surface in {'plane', 'radial'}:
        # 1. Determine the exact geometric center
        center = nics_points.mean(axis=0)

        # =====================================================================
        # RIGID TRACKING VIA FULL COVARIANCE ANALYSIS (PCA)
        # =====================================================================
        centered_pts = nics_points - center
        cov_matrix = np.cov(centered_pts, rowvar=False)
        eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)
        
        # eigenvectors[:, 0] is the perfect normal vector (smallest variance)
        # eigenvectors[:, 2] is the longest main extension axis of the real points
        normal = eigenvectors[:, 0]
        u_vector = eigenvectors[:, 2]
        
        # Symmetrically construct the third orthogonal helper vector via cross product
        v_vector = np.cross(normal, u_vector)

        # =====================================================================
        # SPACE-INDEPENDENT SIZE CALCULATION
        # =====================================================================
        distances_to_center = np.linalg.norm(nics_points - center, axis=1)
        max_radius = distances_to_center.max() if len(distances_to_center) > 0 else 3.0
        safe_size = 1.8 * max_radius

        # 2. Create a standard baseline flat plane centered at the origin
        # pointing strictly upwards along the global Z-axis [0, 0, 1]
        fine_plane = pv.Plane(
            center=(0, 0, 0),
            direction=(0, 0, 1),
            i_size=safe_size,   
            j_size=safe_size,
            i_resolution=150,
            j_resolution=150
        )

        # =====================================================================
        # TRANSFORMS MATRIX COUPLING (LOCK INTERNAL ROTATION TO REAL AXES)
        # =====================================================================
        # construct a transformation matrix that maps the global Z-plane
        # exactly onto the true PCA coordinate matrix framework [u_vector, v_vector, normal]
        transformation_matrix = np.eye(4)
        transformation_matrix[0:3, 0] = u_vector  # Map local X to real row axis
        transformation_matrix[0:3, 1] = v_vector  # Map local Y to real column axis
        transformation_matrix[0:3, 2] = normal    # Map local Z to real normal axis
        transformation_matrix[0:3, 3] = center    # Inject the spatial translation shift

        # Apply the transformation matrix directly to the mesh points in-place
        fine_plane.transform(transformation_matrix, inplace=True)

    elif surface == 'ellipsoid': 
        # Determine the semi-axes for the high-resolution visualization ellipsoid
        center = nics_points.mean(axis=0)
        a = np.abs(nics_points[:, 0] - center[0]).max()
        b = np.abs(nics_points[:, 1] - center[1]).max()
        c = np.abs(nics_points[:, 2] - center[2]).max()

        fine_plane = pv.ParametricEllipsoid(
            xradius=a, yradius=b, zradius=c,
            center=center,
            u_res=100, v_res=100
        )

    elif surface in {'iso-surface', 'iso'}: 
        fine_plane = reconstruct_rbf_surface(nics_points, grid_resolution=30)
        #fine_plane = reconstruct_deformed_ellipsoid(nics_points) # alternative surface interpolation

    # --- VISUALIZATION ---
    if modus == 'zz':
        # Use the vector projection parser
        scalar_title = "NICS_zz (ppm)"
        # Calculate values individually for each point during plotting
        nics_data = []
        visual_objects = []

         # Pre-compute structural surface normals if we are mapping onto the real reconstructed shell
        if surface in {'iso-surface', 'iso'}:
            # This extracts the exact physical orthogonal vector for every vertex point!
            mesh_with_normals = fine_plane.compute_normals(cell_normals=False, point_normals=True)
            surface_normals = mesh_with_normals.point_data["Normals"]

        for i, tensor in enumerate(nics_tensor):
            # n_i is the normal vector specific to point i.
            # It is the same for all points on a flat plane.
            # For an ellipsoid, it is the local surface vector at the point.

            if surface in {'plane', 'radial'}:
                n_i = get_normal_for_point(i, nics_points) 
            elif surface == 'ellipsoid':
                n_i = get_ellipsoid_normal_for_point(i,nics_points,center,[a,b,c] )
            elif surface in {'iso-surface', 'iso'}:
                # === NEW: Use the true geometric surface normal of the reconstructed mesh ===
                # We find the closest vertex on the high-res mesh to our original Bq point
                closest_id = fine_plane.find_closest_point(nics_points[i])
                n_i = -1*surface_normals[closest_id]

            # === Visual Check - plot Normals as arrows ===
            arrow_mesh = pv.Arrow(
                start=nics_points[i], 
                direction=n_i, 
                scale=0.4, 
                tip_radius=0.04, 
                shaft_radius=0.015
            )
        
            # save arrow objects as Tupel
            visual_objects.append((arrow_mesh, "nics_zz_normal"))
                
            sigma_zz = np.dot(n_i.T, np.dot(tensor, n_i))
            nics_data.append(-sigma_zz)

    elif modus in {'isotropic', 'iso'}:
        visual_objects = []
        # Use the isotropic parser
        scalar_title = "NICS_Isotropic (ppm)"

    nics_array = np.array(nics_data)

    # 1. Build the 3D interpolator using only the actual 3D spatial points.
    # The molecule's orientation does not matter; RBF learns the actual 3D function.
    rbf_3d = Rbf(
        nics_points[:, 0], # Actual X coordinates from the log file
        nics_points[:, 1], # Actual Y coordinates from the log file
        nics_points[:, 2], # Actual Z coordinates from the log file
        nics_array,        # NICS values
        function='gaussian',
        epsilon=0.5,
        smooth=1e-4
    )

    # 3. Evaluate the 3D function at every point on the PyVista plane
    # fine_plane.points contains the actual XYZ coordinates of all grid points
    grid_xyz = fine_plane.points

    interpolated_values = rbf_3d(grid_xyz[:, 0], grid_xyz[:, 1], grid_xyz[:, 2])

    # 4. Assign the values directly as scalars
    fine_plane[scalar_title] = interpolated_values

    return fine_plane, scalar_title, min(nics_array), max(nics_array), visual_objects

# Tensor Representation
class Tensor_Dialog(QDialog):
    def __init__(self, parent=None):  # Pass integer default
        super().__init__(parent)
        self.setWindowTitle("NICS Tensor Representation Setup")
        self.setMinimumWidth(250)
        layout = QVBoxLayout(self)

        layout.addWidget(QLabel("Select Tensor Representation Type:"))

        self.tensor_type = QComboBox(self)
        surf = ['ellipsoid', 'dumbbell']
        self.tensor_type.addItems(surf)
        layout.addWidget(self.tensor_type)
        
        # OK and Cancel Buttons
        self.buttons = QDialogButtonBox(QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        layout.addWidget(self.buttons)
        
    def get_data(self):
        # FIX: Returns the clean integer directly without lowercase/uppercase string method issues!
        return self.tensor_type.currentText().strip()

def plot_tensor(types, points, tensor_list, type='ellipsoid', scale=1.0):
    """
    Generates 3D PyVista ellipsoid meshes representing NICS shielding tensors
    at dummy (Bq) positions, colored by directional eigenvalue interpolation.
    """
    # Filter for dummy (Bq) ghost atoms
    nics_mask = np.array(types) <= 0
    nics_points = points[nics_mask]
    
    ellipsoid_mesh = []
    all_eigenvalues = []  # Collect all signed eigenvalues for global min/max scaling
    
    for i in range(len(nics_points)):
        center = nics_points[i]
        # Convert magnetic shielding tensor (sigma) to NICS convention (-sigma)
        T_raw = -1.0 * np.array(tensor_list[i])
        
        # 1. Symmetrize the tensor and compute eigenvalues and eigenvectors
        T_sym = 0.5 * (T_raw + T_raw.T)
        eigenval, eigenvec = np.linalg.eigh(T_sym)
        all_eigenvalues.extend(eigenval)
        
        # 2. Enforce a right-handed coordinate system to prevent mesh reflection
        if np.linalg.det(eigenvec) < 0:
            eigenvec[:, 0] *= -1

        # 3. Compute normalized, strictly positive semi-axes radii for geometry
        s = np.sum(np.abs(eigenval))
        if s < 1e-8:
            s = 1.0  # Guard against division by zero

        raw_ratios = np.abs(eigenval) / s
        damped_ratios = 0.25 + 0.75*(raw_ratios / np.max(raw_ratios))
        r_x, r_y, r_z = damped_ratios * scale

        if type == 'ellipsoid':

            # 4. Generate a standard ellipsoid centered at the local origin (0, 0, 0)
            ellipsoid = pv.ParametricEllipsoid(
                xradius=r_x, yradius=r_y, zradius=r_z,
                center=(0.0, 0.0, 0.0),
                u_res=40, v_res=40
            )

            # 5. Directional color interpolation (computed in local origin coordinates)
            pts = ellipsoid.points
            w_x = (pts[:, 0] / r_x) ** 2
            w_y = (pts[:, 1] / r_y) ** 2
            w_z = (pts[:, 2] / r_z) ** 2
            
            # Assign interpolated tensor scalar values to each surface vertex
            tensor_scalars = w_x * eigenval[0] + w_y * eigenval[1] + w_z * eigenval[2]
            ellipsoid.point_data["NICS_Tensor"] = tensor_scalars

        elif type == 'dumbbell':
            # 1. base dumbbell along the z-axis
            rod = pv.Cylinder(
                center=(0, 0, 0),      
                direction=(0, 0, 1),   
                radius=0.04,            
                height=2.0,            
                resolution=30          
            )
            sphere = pv.Sphere(radius=0.2, center=(0, 0, 0), theta_resolution=20, phi_resolution=20)
            base_dumbbell = rod + sphere.translate((0, 0, 1.0), inplace=False) + sphere.translate((0, 0, -1.0), inplace=False)

            # 2. Z-dumbbel (Eigenvalue 2)
            db_z = base_dumbbell.scale(r_z, inplace=False)
            db_z.point_data["NICS_Tensor"] = np.full(db_z.n_points, eigenval[2])

            # 3. Y-dumbbell (Eigenvalue 1) -> rotate 90° around X 
            db_y = base_dumbbell.rotate_x(90, inplace=False).scale(r_y, inplace=False)
            db_y.point_data["NICS_Tensor"] = np.full(db_y.n_points, eigenval[1])

            # 4. X-dumbbell (Eigenvalue 0) -> rotate 90° around Y
            db_x = base_dumbbell.rotate_y(90, inplace=False).scale(r_x, inplace=False)
            db_x.point_data["NICS_Tensor"] = np.full(db_x.n_points, eigenval[0])

            # 5. Merge all three dumbbell including their eigenvalue colors
            ellipsoid = db_x.merge([db_y, db_z])
            
        # 6. 4x4-Transformationsmatrix für Rotation (Eigenvektoren) und Verschiebung (Bq-Zentrum)
        T_mat = np.eye(4)
        T_mat[0:3, 0:3] = eigenvec
        T_mat[0:3, 3] = center
        
        ellipsoid.transform(T_mat, inplace=True)
        ellipsoid_mesh.append(ellipsoid)

    # Determine global min and max across all signed eigenvalues
    if all_eigenvalues:
        v_min = float(np.min(all_eigenvalues))
        v_max = float(np.max(all_eigenvalues))
    else:
        v_min, v_max = -15.0, 15.0

    return ellipsoid_mesh, v_min, v_max
