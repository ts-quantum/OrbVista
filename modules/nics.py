import numpy as np
import pyvista as pv
from scipy.interpolate import Rbf #### check!!!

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

def draw_nics_shell_geometry(real_points, res=40, padding=1.5):
    """
    Calculates the oriented bounding box (OBB) along the principal inertia axes,
    the principal axes, and the ellipsoid.
    """
    a, b, c, transform_matrix, _, _ = cuboid(real_points, padding)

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

    if surface == 'plane':
        # 1. Determine the center and normal
        center = nics_points.mean(axis=0)
        normal = get_normal_for_point(0, nics_points)

        # =====================================================================
        # CORRECTION: SPACE-INDEPENDENT SIZE CALCULATION
        # =====================================================================
        # Instead of measuring along the global X/Y axes, calculate the actual 3D extent.
        # Measure the maximum 3D distance of all Bq points from their center.
        distances_to_center = np.linalg.norm(nics_points - center, axis=1)
        max_radius = distances_to_center.max() if len(distances_to_center) > 0 else 3.0
        
        # Safe square edge length in space
        safe_size = 1.8 * max_radius

        # Create a high-resolution 2D plane with the correct spatial orientation.
        # Its orientation is independent of the object's rotation.
        fine_plane = pv.Plane(
            center=center,
            direction=normal,
            i_size=safe_size,   # Quadratischer, unzerstörbarer Schutz
            j_size=safe_size,
            i_resolution=150,
            j_resolution=150
        )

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

    # --- VISUALISIERUNG ---
    if modus == 'zz':
        # Use the vector projection parser
        scalar_title = "NICS_zz (ppm)"
        # Calculate values individually for each point during plotting
        nics_data = []
        for i, tensor in enumerate(nics_tensor):
            # n_i is the normal vector specific to point i.
            # It is the same for all points on a flat plane.
            # For an ellipsoid, it is the local surface vector at the point.

            if surface == 'plane':
                n_i = get_normal_for_point(i, nics_points) 
            elif surface == 'ellipsoid':
                n_i = get_ellipsoid_normal_for_point(i,nics_points,center,[a,b,c] )
            sigma_zz = np.dot(n_i.T, np.dot(tensor, n_i))
            nics_data.append(-sigma_zz)
    elif modus == 'isotropic':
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

    return fine_plane, scalar_title, min(nics_array), max(nics_array)

