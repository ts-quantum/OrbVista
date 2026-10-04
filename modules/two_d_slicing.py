from PySide6 import QtWidgets, QtCore, QtGui
from PySide6.QtWidgets import QColorDialog, QMessageBox, QFileDialog
from PySide6.QtGui import QColor
from pyvistaqt import QtInteractor 
from qtpy import uic
import pyvista as pv
import numpy as np
import os, io
import matplotlib 
matplotlib.use('QtAgg')
from matplotlib.ticker import ScalarFormatter
from scipy.interpolate import Rbf
from mpl_toolkits.axes_grid1 import make_axes_locatable  # Falls nicht importiert

from modules.class_mpl_canvas import MplCanvas
from modules.sym_to_z import SYMBOL_TO_Z
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}
from modules.draw import (draw_mol, cpk_colors, cov_radii, default_radius)
from modules.nics import (cuboid, gen_bounding_plane)

class two_d_slicing(QtWidgets.QDialog):
    def __init__(self, parent, atm_types, atm_points, tensor_list, nics_iso):
        super().__init__(parent)
        uic.loadUi('./modules/two_d_slicing_win.ui', self) # Loads your modified UI

        # Separate real atom coordinates and indices from Bq coordinates (nics_points)
        all_types = atm_types
        all_points = atm_points
        real_indices = []
        nics_indices = []
        for i in range(len(all_types)):
            if str(all_types[i]) == '0': # separate 'Bq'
                nics_indices.append(i)
            else:
                real_indices.append(i)
        # Build the coordinate arrays using the determined indices
        self.atm_types = [all_types[idx] for idx in real_indices]
        self.atm_points = np.array([all_points[idx] for idx in real_indices])
        self.nics_points = np.array([all_points[idx] for idx in nics_indices])
        # retrieve NICS Data from Main GUI
        self.tensor_list = tensor_list
        self.nics_iso = nics_iso

        # Buttons
        self.add_bd_plane.clicked.connect(self.add_plane_clicked)
        self.reset_bd_plane.clicked.connect(self.reset_plane_clicked)
        self.plot.clicked.connect(self.plot_clicked)
        self.plot_zz.clicked.connect(self.plot_zz_clicked)
        self.transfer_exit.clicked.connect(self.transfer_exit_clicked)
        # set default
        self.add_bd_plane.setAutoDefault(False)
        self.add_bd_plane.setDefault(False)
        self.reset_bd_plane.setAutoDefault(False)
        self.reset_bd_plane.setDefault(False)
        self.plot.setAutoDefault(False)
        self.plot.setDefault(False)
        self.plot_zz.setAutoDefault(False)
        self.plot_zz.setDefault(False)
        self.transfer_exit.setAutoDefault(False)
        self.transfer_exit.setDefault(False)
        
        # 2. Create PyVista Plotter 
        plt = QtInteractor(self.three_d_view) 
        plt.set_background("#19135BED")
        plt.add_axes()
        # 3. Embed the plotter into the container layout.
        # Missing layout for vtk_container in the Designer:
        if self.three_d_view.layout() is None:
            layout = QtWidgets.QVBoxLayout(self.three_d_view)
            layout.setContentsMargins(0, 0, 0, 0)
            self.three_d_view.setLayout(layout)
        self.three_d_view.layout().addWidget(plt.interactor)
        interactor = plt.interactor
        interactor.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        interactor.customContextMenuRequested.connect(self.show_geo_menu)
        
        plt.enable_mesh_picking(
            callback=lambda mesh: self.on_atom_picked(mesh),
            show_message=False,
            show = False,
            left_clicking=True # Atom picking (masking) by left click
        )
        self.plotter = plt
        self.plotter.iren.add_observer("KeyPressEvent", lambda interactor, event: self.keyPressEvent(QtGui.QKeyEvent(
            QtCore.QEvent.Type.KeyPress, 
            QtCore.Qt.Key_Return if interactor.GetKeySym() in ['Return', 'KP_Enter', 'space'] else (
                QtCore.Qt.Key_Escape if interactor.GetKeySym() == 'Escape' else (
                    ord(interactor.GetKeySym()[0].upper()) if interactor.GetKeySym() else 0
                )
            ), 
            QtCore.Qt.KeyboardModifier.NoModifier,
            interactor.GetKeySym() if interactor.GetKeySym() else ""
        )))
        # Alternativer Weg: Direkt an das VTK-"MouseMoveEvent" koppeln
        self.plotter.iren.add_observer("MouseMoveEvent", lambda interactor, 
            event: self._on_mouse_move(interactor))

        self.highlight_ids=[]
        self.rosa_highlight_ids=[]
        
        # Transformation state for the state machine
        self.transform_mode = None  # C for Control Pts
        self.axis_lock = None      # Kann 'X', 'Y', 'Z' oder None (frei) sein
        
        # Stores the starting coordinates when the key is pressed
        self.initial_points = None
        self.mouse_start_pos = None
        self.initial_plane_mesh = None

        # 2D View
        self.profile_widgets = [self.two_d_view]
        self.profile_canvases = []
        # 2. 2D-Profile (Matplotlib)
        for widget in self.profile_widgets:
            canvas = MplCanvas(widget)
        
            ax = canvas.axes
            # Y-axis:  offset
            y_fmt = ScalarFormatter(useOffset=True)
            y_fmt.set_scientific(True)
            y_fmt.set_powerlimits((0, 0)) 
            ax.yaxis.set_major_formatter(y_fmt)
        
            # X-axis: no offset
            x_fmt = ScalarFormatter(useOffset=False)
            x_fmt.set_scientific(False)
            ax.xaxis.set_major_formatter(x_fmt)
        
            if widget.layout() is None:
                layout = QtWidgets.QVBoxLayout(widget)
                layout.setContentsMargins(5, 5, 5, 5) 
                widget.setLayout(layout)
            widget.layout().addWidget(canvas)
            self.profile_canvases.append(canvas)
        
        for canvas in self.profile_canvases:
             canvas.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
             canvas.customContextMenuRequested.connect(self.show_2d_menu)
        self.pl1 = [[] for _ in range(len(self.profile_widgets))]
        self.canvas = self.profile_canvases

        self._redraw_and_render(reset=True)

        self.c_map = "jet"
        self.opacity = 0.6
        cmaps = ["jet", "brg", "bwr", "gnuplot", "viridis", "plasma"]
        self.cmap_box.addItems(cmaps)
        self.cmap_box.setCurrentText(self.c_map)
        self.opacity_box.setValue(self.opacity)
        self.cmap_box.currentTextChanged.connect(self.cmap_changed)
        self.opacity_box.valueChanged.connect(self.opacity_changed)

    def transfer_exit_clicked(self):
        self.accept()

    def show_geo_menu(self, pos):
        widget = self.sender()
        plotter_idx = 0
        plotter = self.plotter
        # --- SAFETY FIX ---
        # 1. Stop all active VTK mouse events
        plotter.interactor.GetRenderWindow().GetInteractor().ExitCallback()
        # 2. Briefly release focus on the Qt side to ensure the menu takes priority
        widget.clearFocus()
        # ------------------

        menu = QtWidgets.QMenu(self)

        # 1. Define menu structure

        actions = {
                "Save Image": self.handle_save_geo_image,
                "Copy Image": self.handle_copy_geo_image,
                "Change Background": self.handle_change_bgr,
            }

        # 2. Dynamically add actions
        for label, func in actions.items():
            action = menu.addAction(label)
            # Store the function directly in the action object via lambda
            action.triggered.connect(lambda checked=False, f=func, idx=plotter_idx: f(idx))

        menu.exec_(widget.mapToGlobal(pos))
        # --- REFRESH ---
        # Explicitly return focus after the menu closes
        # 2. THE CRUCIAL FIX: We fire the official 'release' signal!
        # This simulates to VTK that the user has released the right mouse button.
        # As a result, the internal state machine IMMEDIATELY exits the zoom mode (dolly).
        
        if hasattr(plotter.iren, 'RightButtonReleaseEvent'):
            plotter.iren.RightButtonReleaseEvent()
        
        # 3. Additionally force the interactor style into the default state
        iren_style = plotter.iren.get_interactor_style()
        if iren_style is not None:
            if hasattr(iren_style, 'EndDolly'):
                iren_style.EndDolly()
            if hasattr(iren_style, 'EndInteraction'):
                iren_style.EndInteraction()
        
        plotter.iren.initialize()
        self.activateWindow()
        plotter.setFocus()
        widget.setFocus()
        plotter.render()

    def handle_save_geo_image(self, idx):
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image", "Image (*.png)")
        if path:
            self.plotter.screenshot(path)
            self.lineEdit.setText(f"3D image saved, {os.path.basename(path)}")

    def handle_copy_geo_image(self, idx):
        plotter = self.plotter
        
        try:
            # 2. Capture the current view as an RGB numpy array
            # 'return_img=True' prevents saving to a file on disk
            img_array = plotter.screenshot(None, return_img=True)
        
            # 3. FIX: Ensure the array is C-contiguous to avoid 'BufferError' in QImage
            img_array = np.ascontiguousarray(img_array)
        
            # 4. Create QImage from the numpy buffer
            height, width, _ = img_array.shape
            bytes_per_line = 3 * width
        
            # Using .copy() ensures the clipboard data persists after the function ends
            q_image = QtGui.QImage(
                img_array.data, 
                width, 
                height, 
                bytes_per_line, 
                QtGui.QImage.Format_RGB888
            ).copy()
        
            # 5. Push the image to the system clipboard
            QtWidgets.QApplication.clipboard().setImage(q_image)
            self.lineEdit.setText(f"3D View (without axes) copied to clipboard")
        
        except Exception as e:
            self.lineEdit.setText(f"Failed to copy image: {str(e)}", "error")
        
    def handle_change_bgr(self, idx):
           plotter = self.plotter
           
           # Select Main color
           bg_color = pv.Color(plotter.background_color).name
           color_bottom = QColorDialog.getColor(QColor(bg_color), self, "Choose Bottom Color/Main Color")
           
           if not color_bottom.isValid():
               return
           
           # Optional: select second color 
           msg = QMessageBox()
           msg.setWindowTitle("Background Style")
           msg.setText("Select second color for gradient?")
           msg.setStandardButtons(QMessageBox.Yes | QMessageBox.No)
           msg.setDefaultButton(QMessageBox.No)
           
           if msg.exec() == QMessageBox.Yes:
               color_top = QColorDialog.getColor(QColor("white"), self, "Select top color for gradient")
               if color_top.isValid():
                   # linear color gradient color_bottom zu color_top 
                   plotter.set_background(color_bottom.name(), top=color_top.name())
           else:
               # no gradient
               plotter.set_background(color_bottom.name())
           self.lineEdit.setText("background changed")
           plotter.render()

    def show_2d_menu(self, position):
        """
        Called when the user right-clicks on the 2D plotter.
        'position' is passed by the customContextMenuRequested signal.
        """
        widget = self.sender()
        if widget is None:
            return
            
        menu = QtWidgets.QMenu(self)

        # 1. Defined menu structure (easy to extend)
        actions = {
            "Save Image": self.handle_save_image,
            "Copy Image": self.handle_copy_image,
            "Change Background": self.handle_change_mpl_bgr,
        }

        # 2. Add actions dynamically
        # FIX: .items() returns (label, function), so we must unpack it!
        for label, function_ref in actions.items():
            action = menu.addAction(label)
            # FIX: bind the function reference via lambda to the triggered signal
            # We pass idx=0 (or a fixed identifier) so handle_save_image knows which view it is for.
            # dass es den 2D-Plot speichern soll.
            action.triggered.connect(lambda _, f=function_ref: f(0))

        # 3. FIX: show the menu at the exact global mouse position
        # exec_() is deprecated in modern PySide6/PyQt6; it is now called exec()
        global_pos = widget.mapToGlobal(position)
        menu.exec(global_pos)

    def handle_save_image(self,idx):
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image", "Image (*.png)")
        if path:
            self.profile_canvases[0].axes.figure.savefig(path)
            self.lineEdit.setText(f"2D Slice saved, {os.path.basename(path)}")

    def handle_copy_image(self, idx):
        canvas = self.profile_canvases[0]
        # In Puffer speichern
        buffer = io.BytesIO()
        canvas.figure.savefig(buffer, format='png', bbox_inches='tight')
        
        # In QImage umwandeln und in Clipboard laden
        image = QtGui.QImage.fromData(buffer.getvalue())
        QtWidgets.QApplication.clipboard().setImage(image)
        self.lineEdit.setText(f"2D Slice copied to clipboard")

    def is_color_light(self, qcolor):
        # RGB-Werte (0-255) holen
        r, g, b = qcolor.red(), qcolor.green(), qcolor.blue()
        
        # HSP luminance formula (accounts for human perception)
        # Werte > 127.5 gelten als "hell"
        brightness = (0.299 * r + 0.587 * g + 0.114 * b)
        return brightness > 127.5

    def handle_change_mpl_bgr(self, idx):
        color = QColorDialog.getColor(QColor("white"), self, "Select color")
        if color.isValid():
            canvas = self.profile_canvases[0]
            ax = canvas.axes
            text_color = "black" if self.is_color_light(color) else "white"
        
            # 1. Set the background colors for the figure and plot area
            canvas.figure.set_facecolor(color.name())
            ax.set_facecolor(color.name())
            
            # 2. Recolor ticks and axis labels
            ax.tick_params(colors=text_color, which='both')
        
            # 3. FIX: explicitly recolor the axis labels (X and Y)
            ax.xaxis.label.set_color(text_color)
            ax.yaxis.label.set_color(text_color)
            
            # 4. FIX: explicitly recolor the title
            ax.title.set_color(text_color)
        
            # Y-Offset (z.B. wissenschaftliche Notation 1e-5)
            ax.yaxis.get_offset_text().set_color(text_color)
        
            # Frame (Rahmenlinien des Plots)
            for spine in ax.spines.values():
                spine.set_edgecolor(text_color)
                
            # 5. FIX: recolor the grid lines
            # On a light background, use a subtle dark gray with transparency,
            # use the reliable white color on dark backgrounds.
            grid_color = "black" if text_color == "black" else "white"
            ax.grid(True, linestyle="--", alpha=0.15, color=grid_color)
            
            # 6. FIX: if a colorbar exists, recolor its ticks as well
            if hasattr(self, 'cbar_2d') and self.cbar_2d is not None:
                self.cbar_2d.ax.tick_params(colors=text_color)
                # If you use the "NICS (ppm)" label there, recolor it as well:
                # self.cbar_2d.ax.yaxis.label.set_color(text_color)
        
            canvas.draw()

    def cmap_changed(self, new_cmpa):
        self.c_map = new_cmpa
        self._redraw_and_render()

    def opacity_changed(self, new_op):
        self.opacity = new_op
        self._redraw_and_render()
    
    def on_atom_picked(self, mesh):  # select Atom for masking in geo_plotter
        # === ABSOLUTER SICHERHEITS-RESET ===
        # Sobald der Nutzer ein Atom neu anklickt, MUSS jeder alte 
        # Verschiebemodus im Hintergrund sofort terminiert und genullt werden!
        self.transform_mode = None
        self.axis_lock = None
        self.mouse_start_pos = None
        self.initial_points = None
        self.initial_plane_mesh = None

        # use true coordinates 
        picker = self.plotter.interactor.GetRenderWindow().GetInteractor().GetPicker()
        click_pos = np.array(picker.GetPickPosition())[:3]

        # =====================================================================
        # DECOUPLED CONTROL POINT PICKING (pure selection toggle)
        # =====================================================================
        if hasattr(self, 'global_control_pts') and self.global_control_pts is not None:
            # Measure the click distance to the 3 global control points
            diff_ctrl = self.global_control_pts - click_pos
            dist_sq_ctrl = np.sum(diff_ctrl**2, axis=1)
            closest_ctrl_idx = np.argmin(dist_sq_ctrl)
            min_ctrl_dist = np.sqrt(dist_sq_ctrl[closest_ctrl_idx])
            
            # Click targets the pink/yellow sphere precisely
            if min_ctrl_dist < 0.3:
                # TOGGLE LOGIC: if this exact point was already selected -> deselect it!
                if getattr(self, 'active_control_point_idx', None) == closest_ctrl_idx:
                    self.active_control_point_idx = None
                    # Falls noch ein Verschiebemodus aktiv war, auch den resetten
                    if getattr(self, 'transform_mode', None) == 'C':
                        self.transform_mode = None
                        self.axis_lock = None
                    self.lineEdit.setText("Control Point deselected. Regular interaction active.")
                
                else:
                    # Activate the point or switch to another point
                    self.active_control_point_idx = closest_ctrl_idx
                    # We remember the starting positions in case the user drags immediately
                    self.initial_control_pts = np.copy(self.global_control_pts)
                    self.lineEdit.setText(f"Control Point {closest_ctrl_idx + 1} focused. Press X, Y, Z for local axis lock or drag to move.")
                
                # Plotter aktualisieren, damit die Farbe umschaltet
                self._redraw_and_render(clear=True)
                return # IMPORTANT: completely skip the molecule atom selection logic!

        # get corresponding dataset
        all_coords = np.array(self.atm_points)

        # distance Check
        diff = all_coords - click_pos
        dist_sq = np.sum(diff**2, axis=1)
        picked_atom_idx = np.argmin(dist_sq)

        # YELLOW PLANE: the rigid bond axis (max 2 atoms for scenario 2)
        if picked_atom_idx in self.highlight_ids:
            self.highlight_ids.remove(picked_atom_idx)
        else:
            self.highlight_ids.append(picked_atom_idx)

        self._redraw_and_render()

        # --- FIX: return focus immediately to the Qt main window after the click ---
        self.activateWindow()
        self.setFocus()

    def _redraw_and_render(self,reset=False, clear=True):

        plotter = self.plotter
        if clear: plotter.clear_actors()

        if not hasattr(self,'highlight_ids'): self.highlight_ids=[]
        
        visual_objects = draw_mol(
            self.atm_points, 
            self.atm_types, 
            cpk_colors, 
            highlight_ids=self.highlight_ids,
            show_bq = False,
            show_atoms= True
        )
        for mesh, args in visual_objects:
            plotter.add_mesh(mesh, smooth_shading=True,reset_camera=reset, **args)


        # === IN DEINER ZENTRALEN _redraw_and_render METHODE ===
        # If the global control points exist, redraw them
        if hasattr(self, 'global_control_pts') and self.global_control_pts is not None:
            # We retrieve the currently selected index (fallback to -1 if nothing is selected)
            active_idx = getattr(self, 'active_control_point_idx', None)
            
            for idx in range(3):
                sphere = pv.Sphere(radius=0.18, center=self.global_control_pts[idx])
                
                # FIX: control it purely through the index!
                # If the current loop index matches the selected index,
                # the sphere lights up intensely yellow immediately; otherwise it stays pink.
                if active_idx is not None and idx == active_idx:
                    color = "#FFBB00"  # Bright yellow for the focus
                else:
                    color = "#FF0073"  # Strong pink/magenta for the passive points
                
                # IMPORTANT: keep pickable=True so the MeshPicker hits them again on the next click!
                self.plotter.add_mesh(sphere, color=color, name=f"control_point_{idx}", pickable=True)
                
        # === FIX: exclusive branch for surface rendering ===
        # If a computed fine_plane exists, draw ONLY that one (including automatic 2D refresh)
        if getattr(self, 'fine_plane', None) is not None and getattr(self, 'scalar_title', None) is not None:
            # If any remnants of the pink preview remain in the viewer, remove them as a safety measure
            if "preview_plane_mesh" in self.plotter.renderer.actors:
                self.plotter.remove_actor("preview_plane_mesh")
            if self.scalar_title == 'NICS_Iso (ppm)':     
                self.plot_clicked()
            elif self.scalar_title == 'NICS_zz (ppm)':
                self.plot_zz_clicked()
            
        # If no fine_plane exists, the pink preview plane may be drawn (e.g. while aligning)
        elif hasattr(self, 'preview_plane_mesh') and self.preview_plane_mesh is not None:
            self.plotter.add_mesh(
                self.preview_plane_mesh, 
                color="#FF0073", 
                opacity=0.4, 
                name="preview_plane_mesh"
            )

        plotter.render()

    def reset_bounding_plane_preview(self):
        """Deletes the control points and grid completely from Python and VTK."""
        # 1. Remove the actors directly from the PyVista plotter memory
        # This removes the geometries immediately from the screen!
        for idx in range(3):
            self.plotter.remove_actor(f"control_point_{idx}")
        self.plotter.remove_actor("preview_plane_mesh")
        
        # 2. Die Python-Variablen komplett auf None setzen (gibt den RAM frei)
        self.global_control_pts = None
        self.local_control_pts = None
        self.preview_plane_mesh = None
        self.fine_plane = None
        self.scalar_title = None
        self.highlight_ids = []
        
        # If you use the control flag for the move mode:
        self.plane_edit_mode = False

        self.plotter.remove_actor("nics_slicing_plane")
        
        # 3. Force the plotter to redraw immediately without stale artifacts
        self._redraw_and_render()

        canvas = self.profile_canvases[0]  # First canvas for the 2D profile
        ax = canvas.axes
        
        # Clear the old plot content to avoid overlaps while moving
        ax.clear()
        canvas.draw()

    def reset_plane_clicked(self):
        self.reset_bounding_plane_preview()

    def add_plane_clicked(self):
        padding = 0
        n_x = 10
        n_y = 10
        # 1. Retrieve the untouched OBB parameters of the real molecule
        # FIX: renamed variables to avoid name collisions with vectors a and b!
        box_a, box_b, box_c, transform_matrix, _, box_center = cuboid(self.atm_points, padding)
        
        # We keep the inertia system rigid in memory while the mode is active!
        self.current_obb_params = (box_a, box_b, box_c, transform_matrix, box_center)

        if len(self.highlight_ids) == 3:
            # 1. Die exakten 3 Atomkoordinaten holen
            atom_pts = np.array([self.atm_points[i] for i in self.highlight_ids])
            
            # 2. Compute the centroid (center) of the triangle
            plane_center = np.mean(atom_pts, axis=0)
            
            # 3. Expand points outward from the center
            # Factor 1.5 moves the points far enough beyond the atomic radii
            expansion_factor = 1.5
            
            expanded_pts = []
            for pt in atom_pts:
                # Direction vector from the center to the atom
                direction_vector = pt - plane_center
                # Move the point outward and add it to the list
                new_pt = plane_center + (direction_vector * expansion_factor)
                expanded_pts.append(new_pt)
                
            self.global_control_pts = np.array(expanded_pts)
            # =====================================================================
            # NEW AND CRITICAL: RECALCULATION OF THE LOCAL CONTROL POINTS
            # =====================================================================
            # We extract the pure 3x3 rotation matrix (eigenvectors) from transform_matrix
            R = transform_matrix[:3, :3]
            
            # We subtract box_center from the expanded global points
            # und multiplizieren mit R (entspricht der Multiplikation mit der Inversen/Transponierten)
            shifted_global = self.global_control_pts - box_center
            self.local_control_pts = shifted_global @ R
            # =====================================================================
            
            # For further processing (grid generation), we temporarily set the box center
            # temporarily to the centroid of the triangle
            box_center = plane_center
        else:
            # 2. Generate the 3 local starting points on the faces (using the box dimensions)
            self.local_control_pts = np.array([
                [0.0,   box_b,  box_c],  # Point 0 (upper face)
                [0.0,  -box_b, -box_c],  # Point 1 (lower face)
                [box_a, 0.0,    0.0]     # Point 2 (right face)
                ])
            # 3. Convert to global coordinates for the viewer
            ones = np.ones((3, 1))
            local_homogeneous = np.hstack([self.local_control_pts, ones])
            self.global_control_pts = (local_homogeneous @ transform_matrix.T)[:, :3]

        # 4. Draw the points as separate interactive spheres in the plotter
        for idx in range(3):
            sphere = pv.Sphere(radius=0.18, center=self.global_control_pts[idx])
            self.plotter.add_mesh(
                sphere, 
                color="#FF0073", 
                name=f"control_point_{idx}", 
                pickable=True                
            )
        coords = self.global_control_pts
        self.preview_plane_mesh = gen_bounding_plane(coords, n_x, n_y)
        
        # Im Plotter darstellen
        self.plotter.add_mesh(
            self.preview_plane_mesh, 
            color="#FF0073", 
            opacity=0.4, 
            name="preview_plane_mesh",
            show_edges=True # Zeigt das feine, perfekt eingerahmte Gitternetz!
        )
        self.plotter.render()

    def plot_3d(self, nics_points, nics_values, global_control_pts):

        scalar_title="NICS_Iso (ppm)"
        # =====================================================================
        # SCHRITT A: DER 3D-RAUM-INTERPOLATOR
        # =====================================================================
        # We train the RBF with the real, discrete 3D QM points.
        # 'thin_plate' is mathematically robust against irregular grids

        rbf_3d = Rbf(
            nics_points[:, 0], # X support points
            nics_points[:, 1], # Y support points
            nics_points[:, 2], # Z support points
            nics_values,       # Deine NICS-Isotrop-Werte
            function='gaussian',
            epsilon=0.5,
            smooth=1e-3
        )
        
        # =====================================================================
        # STEP B: GENERATE THE PLANE & CAPTURE COORDINATES
        # =====================================================================
        # We generate the high-resolution cutting plane (e.g. 100x100 points for smooth color gradients)
        # i_resolution and j_resolution control pixel density in the later 2D plot
        fine_plane = gen_bounding_plane(global_control_pts, n_x=100, n_y=100)
        bq_coords = fine_plane.points  # The actual XYZ points of the plane in space
        
        # =====================================================================
        # STEP C: EVALUATION ON THE PLANE (MATHEMATICAL SLICING)
        # =====================================================================
        # We feed the irregular plane points through the trained 3D field.
        # rbf_3d computes the NICS value for EACH point on the floating plane.
        interpolated_nics_on_plane = rbf_3d(bq_coords[:, 0], bq_coords[:, 1], bq_coords[:, 2])
        
        # =====================================================================
        # STEP D: MAP VALUES AS SCALARS ON THE MESH
        # =====================================================================
        # PyVista allows us to attach the values directly to the geometric object.
        # We name the field "NICS_Iso".
        fine_plane.point_data[scalar_title] = interpolated_nics_on_plane
        
        # Shoot the floating, color-coded membrane into 3D space
        m_in = min(nics_values)
        m_ax = max(nics_values)

        return fine_plane, m_in, m_ax, scalar_title

    def plot_3d_zz(self, nics_points, nics_tensor, global_control_pts):
        scalar_title = "NICS_zz (ppm)"
        nics_tensor = np.array(nics_tensor) # Shape: (N, 3, 3)

        # =====================================================================
        # STEP 1: EXTRACT THE 6 INDEPENDENT TENSOR COMPONENTS FOR RBF
        # =====================================================================
        # We train a separate 3D Rbf interpolator for each important tensor component.
        # This guarantees that we learn the real 3D tensor field in space!
        rbfs = {}
        components = {
            'xx': nics_tensor[:, 0, 0], 'yy': nics_tensor[:, 1, 1], 'zz': nics_tensor[:, 2, 2],
            'xy': nics_tensor[:, 0, 1], 'xz': nics_tensor[:, 0, 2], 'yz': nics_tensor[:, 1, 2]
        }
        
        for key, vals in components.items():
            rbfs[key] = Rbf(
                nics_points[:, 0], nics_points[:, 1], nics_points[:, 2],
                vals, function='gaussian', epsilon=0.5, smooth=1e-3
            )

        # =====================================================================
        # STEP 2: GENERATE THE PLANE & COMPUTE THE NATIVE SURFACE NORMAL
        # =====================================================================
        fine_plane = gen_bounding_plane(global_control_pts, n_x=100, n_y=100)
        bq_coords = fine_plane.points  # The actual XYZ points of the plane in space

        # Compute the unassailable, exact normal vector of your cutting plane!
        p1, p2, p3 = global_control_pts[0], global_control_pts[1], global_control_pts[2]
        n_axis = np.cross(p2 - p1, p3 - p1)
        n_axis /= np.linalg.norm(n_axis)  # Since p1, p2, p3 are expanded, the norm is NEVER zero!

        # =====================================================================
        # STEP 3: INTERPOLATE TENSOR COMPONENTS ONTO THE PLANE
        # =====================================================================
        # We evaluate the RBFs directly on the grid points of the floating plane
        interp_comps = {}
        for key, rbf_func in rbfs.items():
            interp_comps[key] = rbf_func(bq_coords[:, 0], bq_coords[:, 1], bq_coords[:, 2])

        # =====================================================================
        # STEP 4: VECTORIZED TENSOR PROJECTION AT THE CONTROL POINT (n^T * sigma * n)
        # =====================================================================
        # We build the projected NICS_zz value for each point using the mathematical formula:
        # sigma_zz = nx^2*xx + ny^2*yy + nz^2*zz + 2*nx*ny*xy + 2*nx*nz*xz + 2*ny*nz*yz
        nx, ny, nz = n_axis[0], n_axis[1], n_axis[2]
        
        sigma_zz_plane = (
            nx**2 * interp_comps['xx'] +
            ny**2 * interp_comps['yy'] +
            nz**2 * interp_comps['zz'] +
            2.0 * nx * ny * interp_comps['xy'] +
            2.0 * nx * nz * interp_comps['xz'] +
            2.0 * ny * nz * interp_comps['yz']
        )

        # In computational chemistry, NICS = -shielding tensor
        interpolated_nics_on_plane = -sigma_zz_plane

        # =====================================================================
        # STEP 5: BIND DATA TO THE MESH & CAPTURE DIMENSIONS
        # =====================================================================
        fine_plane.point_data[scalar_title] = interpolated_nics_on_plane

        # Determine the threshold values for clim (based on the real values of the plane)
        m_in = float(np.min(interpolated_nics_on_plane))
        m_ax = float(np.max(interpolated_nics_on_plane))

        return fine_plane, m_in, m_ax, scalar_title

    def plot_2d(self, real_points, real_types, fine_plane, scalars):
        # 1. Get the 3D coordinates and NICS values from the PyVista plane
        points_3d = fine_plane.points  # Shape: (N, 3)
        nics_values = fine_plane.point_data[scalars]  # Shape: (N,)
        
        # 2. Compute the center of the plane
        center = np.mean(points_3d, axis=0)
        shifted_points = points_3d - center
        
        # =====================================================================
        # FIX: STEP 3 - LOCK THE PROJECTION TO YOUR CONTROL POINTS
        # =====================================================================
        # We use your exact global_control_pts (p1, p2, p3) as rigid axis anchors!
        # This completely prevents the mathematical "sign flipping" of the SVD.
        coords = self.global_control_pts
        p1, p2, p3 = coords[0], coords[1], coords[2]
        
        # Local X-axis (U) along the line from point 1 to point 2
        u_vec = p2 - p1
        u_axis = u_vec / np.linalg.norm(u_vec)
        
        # Plane normal vector (Z-axis)
        normal_axis = np.cross(p2 - p1, p3 - p1)
        normal_axis /= np.linalg.norm(normal_axis)
        
        # Local Y-axis (V) orthogonal to U and the normal vector
        v_axis = np.cross(normal_axis, u_axis)
        v_axis /= np.linalg.norm(v_axis)
        
        # We now project the shifted 3D grid points onto these fixed axes
        u_coords = np.dot(shifted_points, u_axis)
        v_coords = np.dot(shifted_points, v_axis)
        # ====================================================================

        # Get the canvas and axes
        canvas = self.profile_canvases[0]
        ax = canvas.axes
        ax.clear()
        
        # 4. 2D-Konturplot mit tricontourf erstellen
        contour = ax.tricontourf(
            u_coords, v_coords, nics_values, 
            levels=100, cmap=self.c_map, vmin=self.m_in, vmax=self.m_ax
        )

        # adaptive text and grid_color
        current_bg_color = ax.get_facecolor()
        q_bg_color = QColor(
            int(current_bg_color[0] * 255), 
            int(current_bg_color[1] * 255), 
            int(current_bg_color[2] * 255)
        )
        text_color = "black" if self.is_color_light(q_bg_color) else "white"
        grid_color = "black" if text_color == "black" else "white"
        
        # 5. Adjust axis labels and styling
        if scalars == 'NICS_zz (ppm)':
            ax.set_title("NICS_zz (ppm) 2D Slice", color=text_color)
        else:
            ax.set_title("NICS_Iso (ppm) 2D Slice", color=text_color)
        ax.set_xlabel("X (Å)", color=text_color)
        ax.set_ylabel("Y (Å)", color=text_color)

        # Define fixed axis limits as variables so they remain absolutely synchronized at the top and bottom
        x_min, x_max = min(u_coords), max(u_coords)
        y_min, y_max = min(v_coords), max(v_coords)
        
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min, y_max)

        ax.set_aspect('equal', adjustable='box')
        ax.grid(True, linestyle="--", alpha=0.3, color=grid_color)
        ax.tick_params(colors=text_color)

        # =====================================================================
        # OPTIMIERUNG: COLORBAR FIXIEREN (VERHINDERT WANDERN NACH LINKS)
        # =====================================================================

        fig = canvas.figure
        
        # 1. Alten Balken sauber im RAM entfernen
        if hasattr(self, 'cbar_2d') and self.cbar_2d is not None:
            try:
                self.cbar_2d.remove()
            except Exception:
                pass

        # 2. Create a fixed axis immediately to the right of the plot (only once, if not already present)
        # divider ensures that the colorbar always keeps the exact height of the 2D plot
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("bottom", size="5%", pad=0.5) # 5% width, 0.5 Å spacing

        # 3. Draw the colorbar on the fixed axis (cax)
        self.cbar_2d = fig.colorbar(contour, cax=cax,orientation='horizontal')
        
        # --- FILIGRANES DESIGN & SCHRIFTVERKLEINERUNG ---
        # Titel der Colorbar verkleinern (fontsize=8)
        #self.cbar_2d.set_label("NICS (ppm)", color="white", fontweight="bold", fontsize=8, labelpad=5)
        
        # FIX: reduce the number label size (ticks) to keep them readable (labelsize=7)
        self.cbar_2d.ax.tick_params(colors=text_color, labelsize=7, pad=2)
        
        # Smooth color gradient without distracting edge lines
        self.cbar_2d.solids.set_edgecolor("none")
        # =====================================================================

        # =====================================================================
        # FIX: compute atoms and distances using the fixed axes
        # =====================================================================
        atom_shifted = real_points - center
        atom_u = np.dot(atom_shifted, u_axis)
        atom_v = np.dot(atom_shifted, v_axis)
        
        # Use the actual geometric normal vector for the exact distance!
        distances = np.abs(np.dot(atom_shifted, normal_axis))
        # =====================================================================

        # From here on, the rest of your excellent drawing code for atoms and bonds follows...
        d_plane = 0.8
        for i, element in enumerate(real_types):
            if distances[i] < d_plane:
                # === ADDITION: VIEWBOX CHECK AGAINST GHOST ATOMS ===
                # If the atom lies outside the axis limits, we skip it!
                if not (x_min <= atom_u[i] <= x_max) or not (y_min <= atom_v[i] <= y_max):
                    continue
                # =======================================================
                
                # The closer to the plane, the more opaque it is (control the alpha value)
                alpha_val = max(0.2, 1.0 - (distances[i] / d_plane))
                ax.scatter(
                    atom_u[i], atom_v[i], s=400,
                    color=cpk_colors.get(element, "black"), edgecolors="black",
                    linewidths=1.5, alpha=alpha_val, zorder=10
                )
                symb = Z_TO_SYMBOL.get(element)
                ax.text(
                    atom_u[i], atom_v[i], symb,
                    color="black" if symb == "H" else "white",
                    ha="center", va="center", fontweight="bold", fontsize=10, zorder=11
                )

        # 1. Generate the bond list dynamically from the 3D coordinates
        bonds = []
        num_atoms = len(real_points)
        
        for i in range(num_atoms):
            type_i = int(real_types[i])
            rad_i = cov_radii.get(type_i, default_radius)
            for j in range(i + 1, num_atoms):
                # Compute the Euclidean distance between atom i and atom j
                dist_3d = np.linalg.norm(real_points[i] - real_points[j])
                type_j = int(real_types[j])
                rad_j = cov_radii.get(type_j, default_radius) 
                bd_threshold = rad_i + rad_j + 0.6

                # adaptive bond threshold
                if 0.6 < dist_3d < bd_threshold and 0 not in {rad_i, rad_j}:
                    bonds.append((i, j))
        
        # 2. Now draw the bonds onto the Matplotlib axes (ax)
        for i, j in bonds:
            # Nur zeichnen, wenn beide Atome relativ nah an der Ebene sind
            if distances[i] < d_plane and distances[j] < d_plane:
                # Average transparency based on the distance to the plane
                avg_dist = (distances[i] + distances[j]) / 2.0
                alpha_val = max(0.1, 1.0 - (avg_dist / d_plane))
        
                ax.plot(
                    [atom_u[i], atom_u[j]], 
                    [atom_v[i], atom_v[j]], 
                    color="#d3d3d3",       # Hellgraue Bindungslinien
                    linewidth=3, 
                    linestyle="-",
                    alpha=alpha_val,
                    zorder=9               # Under the atoms, but above the color plane
                )
          
        # Important: redraw the canvas
        canvas.figure.tight_layout()
        canvas.draw()
        
    def plot_clicked(self):  # NICS iso Plot
        if not hasattr(self, 'global_control_pts') and self.global_control_pts is None:
            return
        
        self.fine_plane = None
        self.scalar_title = None
        self.plotter.remove_actor("nics_slicing_plane")
        if "preview_plane_mesh" in self.plotter.renderer.actors:
            self.plotter.remove_actor("preview_plane_mesh")
        
        nics_points = self.nics_points
        real_points = self.atm_points
        real_types = self.atm_types
        # Retrieve the matching NICS isotropic values from the GUI pipeline
        # (Make sure self.data_nics_iso has the same length as nics_indices!)
        nics_values = np.array(self.nics_iso)
        
        self.fine_plane, self.m_in, self.m_ax, self.scalar_title = self.plot_3d(nics_points, nics_values, self.global_control_pts)

        self.plotter.add_mesh(
            self.fine_plane,
            scalars=self.scalar_title,
            cmap=self.c_map,
            opacity=self.opacity,             # Slightly transparent so the molecule remains visible through it
            smooth_shading=True,
            clim=[self.m_in, self.m_ax],          
            name="nics_slicing_plane"
        )
        self.plotter.scalar_bar.GetTitleTextProperty().SetColor(0.5, 0.5, 0.5)
        self.plotter.scalar_bar.GetLabelTextProperty().SetColor(0.5, 0.5, 0.5)
        self.plotter.render()

        self.plot_2d(real_points, real_types, self.fine_plane, scalars="NICS_Iso (ppm)")

    def plot_zz_clicked(self): # NICS zz Plot
        if not hasattr(self, 'global_control_pts') and self.global_control_pts is None:
            return
        
        self.fine_plane = None
        self.scalar_title = None
        self.plotter.remove_actor("nics_slicing_plane")
        if "preview_plane_mesh" in self.plotter.renderer.actors:
            self.plotter.remove_actor("preview_plane_mesh")

        nics_points = self.nics_points
        real_points = self.atm_points
        real_types = self.atm_types
        # Retrieve the matching NICS isotropic values from the GUI pipeline
        # (Make sure self.data_nics_iso has the same length as nics_indices!)
        
        self.fine_plane, self.m_in, self.m_ax, self.scalar_title = self.plot_3d_zz(nics_points, self.tensor_list, self.global_control_pts)

        self.plotter.add_mesh(
            self.fine_plane,
            scalars=self.scalar_title,
            cmap=self.c_map,
            opacity=self.opacity,             # Slightly transparent so the molecule remains visible through it
            smooth_shading=True,
            clim=[self.m_in, self.m_ax],          
            name="nics_slicing_plane"
        )
        self.plotter.scalar_bar.GetTitleTextProperty().SetColor(0.5, 0.5, 0.5)
        self.plotter.scalar_bar.GetLabelTextProperty().SetColor(0.5, 0.5, 0.5)
        self.plotter.render()

        self.plot_2d(real_points, real_types, self.fine_plane, scalars=self.scalar_title)
        
    def keyPressEvent(self, event):
        # If no atoms are selected, a transformation makes no sense
        if not self.highlight_ids and getattr(self, 'active_control_point_idx', None) is None:
            super().keyPressEvent(event)
            return
        if self.highlight_ids and getattr(self, 'active_control_point_idx', None) is None:
            self.check_temp_key()

        key = event.key()
        key_text = event.text().lower() # Get the plain letter in lowercase


        if key == QtCore.Qt.Key_C or key_text == 'c':
            # Safety check: did the user actually select a sphere?
            if getattr(self, 'active_control_point_idx', None) is not None:
                self.transform_mode = 'C'
                self.axis_lock = None
                self.initial_points = np.copy(self.global_control_pts)
                if hasattr(self, 'preview_plane_mesh') and self.preview_plane_mesh is not None:
                    # .copy() erzeugt ein echtes, separates VTK-Gitter-Backup!
                    self.initial_plane_mesh = self.preview_plane_mesh.copy()
                else:
                    self.initial_plane_mesh = None
                self.mouse_start_pos = None
                self.lineEdit.setText("Control Point 'C' Mode active")
                self._redraw_and_render(clear=True)
                #return # <--- DIESES RETURN RETTET DIE AUSWAHL! Es blockiert jegliches Durchrutschen nach unten.

        # 2. Toggle axis locking (only when a mode is active)
        elif self.transform_mode in ['C']:
            if key == QtCore.Qt.Key_X:
                self.axis_lock = 'X'
                self.lineEdit.setText(f"{self.transform_mode} Mode: Locked to X-Axis")
            elif key == QtCore.Qt.Key_Y:
                self.axis_lock = 'Y'
                self.lineEdit.setText(f"{self.transform_mode} Mode: Locked to Y-Axis")
            elif key == QtCore.Qt.Key_Z:
                self.axis_lock = 'Z'
                self.lineEdit.setText(f"{self.transform_mode} Mode: Locked to Z-Axis")
                
            # Confirm with Enter / Space (fix the transformation)
            elif key in [QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter, QtCore.Qt.Key_Space]:
                
                # === SONDERFALL PLANE-MODUS BEI ENTER ===
                if self.transform_mode == 'C':
                    # 1. FIX: finally adapt the local points to the dragged global points!
                    # Before ending the mode, we map the final mouse movement to the local system
                    if hasattr(self, 'current_obb_params') and self.current_obb_params is not None:
                        # Retrieve the rigidly stored parameters (transform_matrix and box_center)
                        _, _, _, transform_matrix, box_center = self.current_obb_params
                        R = transform_matrix[:3, :3]
                        shifted_global = self.global_control_pts - box_center
                        self.local_control_pts = shifted_global @ R

                    # 2. Reset the status
                    self.transform_mode = None
                    self.axis_lock = None
                    self.mouse_start_pos = None
                    self.initial_points = None
                    self.initial_plane_mesh = None
                    self.active_control_point_idx = None # release the selected sphere visually again
                    
                    # 3. FIX: accept the event so Qt does NOT trigger the "Add Bd Plane" button!
                    event.accept()
                    
                    # 4. Refresh the update (now the updated local_control_pts will be used during grid construction)
                    self._redraw_and_render(reset=False)
                    self.lineEdit.setText("Plane orientation frozen. Ready for Bq generation.")
                    return # <--- Prevents the slip-through
                
                else:
                    return

            # Cancel with Escape (reset to the starting coordinates)
            elif key == QtCore.Qt.Key_Escape:
                
                # === SONDERFALL PLANE-MODUS BEI ESCAPE ===
                if self.transform_mode == 'C':
                    # If we copied the points completely into initial_points when activating,
                    # we restore the state before the last mouse drag here
                    if self.initial_points is not None:
                        self.global_control_pts = np.copy(self.initial_points)
                    
                    self.transform_mode = None
                    self.axis_lock = None
                    self.mouse_start_pos = None
                    self.initial_points = None
                    self.active_control_point_idx = None # Auswahl aufheben
                    self.preview_plane_mesh = self.initial_plane_mesh
                
                    self.lineEdit.setText("Plane editing canceled.")
                    # Redraw the structure without camera centering
                    self._redraw_and_render(reset=False)
                
                else:
                    return
        else:
            # Reiche alle anderen Tasten an Qt weiter
            super().keyPressEvent(event)

    def _on_mouse_move(self, interactor):

        if self.transform_mode is None:
            return
            
        # If we are NOT in plane mode, atoms must necessarily be selected
        if self.transform_mode != 'C' and not self.highlight_ids:
            return

        x_mouse, y_mouse = interactor.GetEventPosition()
        
        # Kamera einfrieren
        interactor.SetLastEventPosition(x_mouse, y_mouse)
        
        # Durch unseren Reset oben ist mouse_start_pos jetzt beim ersten Klick GARANTIERT None!
        if self.mouse_start_pos is None:
            self.mouse_start_pos = (x_mouse, y_mouse)
            return

        # The real delta is only computed from the SECOND frame onward (always cleanly from 0)
        dx_pixel = x_mouse - self.mouse_start_pos[0]
        dy_pixel = y_mouse - self.mouse_start_pos[1]

        # =====================================================================
        # SEPARATE MOUSE PATH: CONTROL POINT MOVEMENT AT THE BOX EDGES
        # =====================================================================
        idx = getattr(self, 'active_control_point_idx', None)
        
        if idx is not None and self.transform_mode == 'C':
            # =====================================================================
            # NEU: KAMERA-VEKTOREN-MATHEMATIK NACH GANZ OBEN ZIEHEN!
            # =====================================================================
            # (here we compute dx_pixel and dy_pixel in your usual way)
            camera = self.plotter.camera
            direction = np.array(camera.focal_point) - np.array(camera.position)
            direction_norm = direction / np.linalg.norm(direction)
            view_up = np.array(camera.up)
            view_right = np.cross(direction_norm, view_up)
            view_right /= np.linalg.norm(view_right)

            # The vector is available from the first moment for ALL modes!
            move_vector = (dx_pixel * view_right * 0.015) + (dy_pixel * view_up * 0.015)

            # 1. Retrieve the OBB parameters of the rigid molecular box from memory
            padding = 0
            box_a, box_b, box_c, transform_matrix, eigenvectors, box_center = cuboid(self.atm_points, padding)
            
            self.current_obb_params = (box_a, box_b, box_c, transform_matrix, box_center)
            
            # Read the direction vectors of the molecular principal axes (eigenvectors)
            axis_x = eigenvectors[:, 0]
            axis_y = eigenvectors[:, 1]
            axis_z = eigenvectors[:, 2]

            # 2. FIX: we always copy the state freshly from the untouched starting point!
            # This completely prevents the points from flying away exponentially.
            updated_control_pts = np.copy(self.initial_points)

            # 3. Local axis lock along the inertia axes vs. free camera dragging
            if self.axis_lock == 'X':
                updated_control_pts[idx] += axis_x * (dx_pixel * 0.015)
            elif self.axis_lock == 'Y':
                updated_control_pts[idx] += axis_y * (dy_pixel * 0.015)
            elif self.axis_lock == 'Z':
                updated_control_pts[idx] += axis_z * (dy_pixel * 0.015)
            else:
                # Free dragging based on your camera perspective
                updated_control_pts[idx] += move_vector

            # 4. CONSTRAINTS: reproject into the local OBB system to constrain walls
            inv_transform = np.linalg.inv(transform_matrix)
            glob_pt_hom = np.append(updated_control_pts[idx], 1.0)
            loc_pt = (glob_pt_hom @ inv_transform.T)[:3]
        
            # 5. Save values in the local memory
            self.local_control_pts[idx] = loc_pt
            
            # Global position in the permanent memory update
            # We update ONLY the active point; the other two remain in the state from initial_points
            self.global_control_pts = np.copy(updated_control_pts)
            loc_pt_hom = np.append(loc_pt, 1.0)
            self.global_control_pts[idx] = (loc_pt_hom @ transform_matrix.T)[:3]

            # =====================================================================
            # 6. Recalculate Integral Grid in 2D-SYSTEM (Projection)
            # =====================================================================
            coords = self.global_control_pts
            p1, p2, p3 = coords[0], coords[1], coords[2]
            
            u_vec = p2 - p1
            u_axis = u_vec / np.linalg.norm(u_vec)
            normal_axis = np.cross(p2 - p1, p3 - p1)
            normal_axis /= np.linalg.norm(normal_axis)
            v_axis = np.cross(normal_axis, u_axis)
            
            local_u = [0.0, np.dot(p2 - p1, u_axis), np.dot(p3 - p1, u_axis)]
            local_v = [0.0, np.dot(p2 - p1, v_axis), np.dot(p3 - p1, v_axis)]
            
            n_x = int(self.rect_x.text()) if hasattr(self, 'rect_x') else 10
            n_y = int(self.rect_y.text()) if hasattr(self, 'rect_y') else 10
            u_vals = np.linspace(min(local_u), max(local_u), n_x)
            v_vals = np.linspace(min(local_v), max(local_v), n_y)
            
            U, V = np.meshgrid(u_vals, v_vals)
            grid_x = p1[0] + U * u_axis[0] + V * v_axis[0]
            grid_y = p1[1] + U * u_axis[1] + V * v_axis[1]
            grid_z = p1[2] + U * u_axis[2] + V * v_axis[2]
            
            # Overwrite the visual preview mesh stored in memory
            self.preview_plane_mesh = pv.StructuredGrid(grid_x, grid_y, grid_z)
            
            # 7. REDRAW
            self._redraw_and_render(clear=True)
            return # MANDATORY: prevents the following molecule-move block from running!
 
        else:
            return
