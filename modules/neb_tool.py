from PySide6 import QtWidgets, QtCore, QtGui
from PySide6.QtWidgets import QFileDialog, QColorDialog, QMessageBox
from PySide6.QtGui import QColor
from pyvistaqt import QtInteractor 
import os, sys
import numpy as np
import vtk
import pyvista as pv
from scipy.spatial.distance import cdist
from scipy.optimize import linear_sum_assignment

from modules.draw import (draw_mol)
from modules.draw import draw_atom_labels
from modules.class_mol_data import (MoleculeData)
from modules.sym_to_z import SYMBOL_TO_Z
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}
from modules.mopac import xyz_to_mopac_zmat
from modules.neb_tool_win import Ui_Form

class NEB_Tool(QtWidgets.QDialog, Ui_Form):
    def __init__(self, parent, name, id):
        super().__init__(parent)
        self.setupUi(self) # 
        self.setWindowTitle("Nudged Elastic Band (NEB) Reaction Path Tool")
        # 1. Buttons
        self.reorder_buttons = [self.reorder_1, self.reorder_2]
        for i in range(2):
            # Connect Re-Order buttons to the start_reorder method with the correct plt_id
            self.reorder_buttons[i].clicked.connect(
                lambda _, plt_id=i: self.start_reorder(plt_id)
            )

        self.overlay.clicked.connect(lambda: self.overlay_clicked(force_reset=True))
        self.automapping.clicked.connect(self.automapping_clicked)
    
        self.interpolate_ts.clicked.connect(self.interpolate_ts_clicked)

        self.reactant_weight.valueChanged.connect(self.interpolate_ts_clicked)
        self.reactant_weight.setToolTip(
            "Hammond Postulate Weight Factor:\n"
            "1.00 = Pure Reactant State (Early TS)\n"
            "0.50 = Ideal Symmetric Midpoint\n"
            "0.00 = Pure Product State (Late TS)"
        )
        # 2. Create PyVista Plotter 
        self.geo_widgets = [self.input_view_1, self.input_view_2, self.overlay_view, self.ts_view]
        self.geo_plotters = []

        for i, widget in enumerate(self.geo_widgets):
            plt = QtInteractor(widget)
            if sys.platform.startswith("linux"):
                plt.setAttribute(QtCore.Qt.WidgetAttribute.WA_OpaquePaintEvent, True)
                plt.setAttribute(QtCore.Qt.WidgetAttribute.WA_NoSystemBackground, True)
                self.make_plotter_flicker_free(plt)
            plt.set_background("#19135B") # Background
            plt.add_axes()
            if widget.layout() is None:
                layout = QtWidgets.QVBoxLayout(widget)
                layout.setContentsMargins(0, 0, 0, 0)
                widget.setLayout(layout)
            widget.layout().addWidget(plt.interactor)
            self.geo_plotters.append(plt)
        
        for i, plt in enumerate(self.geo_plotters):
            interactor = plt.interactor
            interactor.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
            interactor.customContextMenuRequested.connect(self.show_geo_menu)
        
            if i in [0, 1]: plt.enable_mesh_picking(
                callback=lambda mesh, idx=i: self.on_atom_picked(mesh, idx),
                show_message=False,
                show = False,
                left_clicking=True # Atom picking (masking) by left click
            )
        # Forward all important keys, including Enter/Space/Escape, from PyVista to Qt
        # only for Overlay Plotter
        self.geo_plotters[2].iren.add_observer("KeyPressEvent", lambda interactor, event: self.keyPressEvent(QtGui.QKeyEvent(
            QtCore.QEvent.Type.KeyPress, 
            QtCore.Qt.Key_Return if interactor.GetKeySym() in ['Return', 'KP_Enter', 'space'] else (
                QtCore.Qt.Key_Escape if interactor.GetKeySym() == 'Escape' else (
                    ord(interactor.GetKeySym()[0].upper()) if interactor.GetKeySym() else 0
                )
            ), 
            QtCore.Qt.KeyboardModifier.NoModifier,
            interactor.GetKeySym() if interactor.GetKeySym() else ""
        )))
        # Alternative approach: connect directly to VTK's "MouseMoveEvent"
        self.geo_plotters[2].iren.add_observer("MouseMoveEvent", lambda interactor, event: self.on_overlay_mouse_move(interactor.GetEventPosition()))

        self.plotter_0, self.plotter_1, self.plotter_2, self.plotter_3 = self.geo_plotters

        self.data = {}
        self.id = {}
        self.highlight_ids = {}
        self.reordering_active = {}

        ##### Listen
        self.step_boxes = [self.input_1_step, self.input_2_step]
        self.file_boxes = [self.input_1_file, self.input_2_file]

        for i in range(2):
            # Connect file-box text changes directly to file_box_changed
            self.file_boxes[i].currentTextChanged.connect(
                lambda text, plt_id=i: self.file_box_changed(text, plt_id, -1)
            )
            # Connect step-box index changes directly to a short rendering routine
            self.step_boxes[i].currentIndexChanged.connect(
                lambda idx, plt_id=i: self._on_step_changed(idx, plt_id)
            )
        # get all imported files
        for box in self.file_boxes: box.blockSignals(True)
        names = list(self.parent().dataset_dict.keys())
        self.input_1_file.addItems(names)
        self.input_2_file.addItems(names)
        for box in self.file_boxes: box.blockSignals(False)

        if name != "":  # user has selected a file
            self.input_1_file.setCurrentText(name)
            self.file_box_changed(name, 0, id = -1)
        else: # no file selected when NEB_Tool was opened
            self.id[0] = 0

        self.highlight_ids[1] = []
        self.id[1] = 0
        self.input_2_file.setCurrentIndex(-1)
        self.reordering_active[0] = self.reordering_active[1] = False

        for btn in self.findChildren(QtWidgets.QPushButton):
            btn.setAutoDefault(False)
            btn.setDefault(False)
            btn.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        if self.focusWidget() is not None:
            self.focusWidget().clearFocus()
        self.setFocus()

    def make_plotter_flicker_free(self, plotter):
        """Bundles multiple render/update calls within one event cycle into a single frame."""
        original_render = plotter.render
        original_add_mesh = plotter.add_mesh
        original_clear_actors = plotter.clear_actors

        # Bind timer to 'self' (MainWindow) to ensure reliable execution in the Qt event loop
        render_timer = QtCore.QTimer(self)
        render_timer.setSingleShot(True)
        render_timer.setInterval(0)

        def execute_render():
            plotter.suppress_rendering = False
            original_render()
            plotter.update()  # Force QOpenGLWidget buffer swap on Linux/X11

        render_timer.timeout.connect(execute_render)

        def deferred_render(*args, **kwargs):
            # Render synchronously if a video export is currently active
            if getattr(plotter, "mwriter", None) is not None:
                return original_render(*args, **kwargs)
            if not render_timer.isActive():
                render_timer.start()

        def deferred_add_mesh(*args, **kwargs):
            # Prevent intermediate renders while adding individual meshes
            if getattr(plotter, "mwriter", None) is None:
                kwargs["render"] = False
            res = original_add_mesh(*args, **kwargs)
            deferred_render()
            return res

        def deferred_clear_actors(*args, **kwargs):
            # Prevent drawing an empty frame right after clearing actors
            plotter.suppress_rendering = True
            try:
                res = original_clear_actors(*args, **kwargs)
            finally:
                plotter.suppress_rendering = False
            deferred_render()
            return res

        plotter.render = deferred_render
        plotter.add_mesh = deferred_add_mesh
        plotter.clear_actors = deferred_clear_actors

    def closeEvent(self, event):
        """
        Intercepts the native OS close event to cleanly dismantle VTK render pipelines
        and prevent memory leaks from hijacking host RAM resources.
        """
        if hasattr(self, 'geo_plotters') and self.geo_plotters:
            for plt in self.geo_plotters:
                try:
                    plt.close()
                except Exception:
                    pass
        event.accept()

    def file_box_changed(self, name, plt_id, id):
        if name == "":
            return

        self.highlight_ids[plt_id] = []
        self.data[plt_id] = self.parent().dataset_dict.get(name)
        if self.data[plt_id] is None:
            return

        num_steps = len(self.data[plt_id].energies)
        step_list = [str(i) for i in range(num_steps)]
        
        # --- NEW: Determine the index dynamically ---
        # If id is -1, use the last step (num_steps - 1)
        if id == -1:
            self.id[plt_id] = num_steps - 1
        else:
            self.id[plt_id] = id

        # Safety check if the supplied index lies outside the new file
        if self.id[plt_id] >= num_steps:
            self.id[plt_id] = num_steps - 1

        # Populate the combo box
        self.step_boxes[plt_id].blockSignals(True)
        self.step_boxes[plt_id].clear()  
        self.step_boxes[plt_id].addItems(step_list)
        
        # Set the actual calculated index (never pass -1 to setCurrentIndex)
        self.step_boxes[plt_id].setCurrentIndex(self.id[plt_id])
        self.step_boxes[plt_id].blockSignals(False)
        self.reordering_active[plt_id] = False
        self._redraw_and_render(plt_id, step_id=self.id[plt_id])
        self.lineEdit.setText(f"ℹ️ Loaded {name} with {num_steps} step(s) in Viewport {plt_id+1}")

    def _on_step_changed(self, index, plt_id):
        if index < 0:  # Ignore invalid indices while clearing
            return
        self.id[plt_id] = index
        self.highlight_ids[plt_id] = []
        self._redraw_and_render(plt_id=plt_id, step_id=index)

    def transfer_temp_key(self, base_name, temp_types, temp_points, temp_energies, type):
        # look for free name in ComboBox
        names = [self.input_1_file.itemText(i) for i in range(self.input_1_file.count())]
        counter = 1
        while f"{base_name}_{counter}" in names:
            counter += 1
        temp_key = f"{base_name}_{counter}"

        # --- INTELLIGENT FORMAT SWITCH (SAVES BOTH WORLDS) --- #
        # If it is a raw 2D NumPy array (as with Plotters 2 and 3),
        # we need to wrap it as a 1-element list for the main GUI.
        # If it is already a list/trajectory (as with Plotters 0 and 1 after reordering),
        # we leave the structure exactly as it is!
        
        if isinstance(temp_points, np.ndarray) and temp_points.ndim == 2:
            # plotter 2 & 3: pack single frame
            final_types = [np.array(temp_types, dtype=int).flatten()]
            final_points = [np.array(temp_points, dtype=float)]
        else:
            # keep data structure for plotter 0 & 1
            final_types = temp_types
            final_points = temp_points

        temp_data = MoleculeData(
            type=type,
            name=temp_key,
            atom_types=final_types,
            atom_points=final_points,
            energies=temp_energies
        )
        
        # update dataset_dict in main GUI
        main_gui = self.parent()
        main_gui.dataset_dict[temp_key] = temp_data
        current_list = main_gui.list_model.stringList()
        current_list.append(temp_key)
        main_gui.list_model.setStringList(current_list) 
        
        # update local ComboBoxes (file_boxes)
        for box in self.file_boxes: 
            box.blockSignals(True)
            box.addItem(temp_key)
            box.blockSignals(False)

        return temp_key

    def _show_reorder_success_box(self, plt_id):
        """Called with a delay and forces PyVista to reload the trackball style."""

        QtWidgets.QMessageBox.information(
            self, 
            "Re-Ordering Finished", 
            f"Atom sequence for all {len(self.data[plt_id].atom_types[self.id[plt_id]])} atoms\n"
            f"successfully re-ordered, and this single step has been copied\n"
            f"to the new dataset."
        )

        mapping = self.highlight_ids[plt_id]
        
        self.reordering_active[plt_id] = False
        self.highlight_ids[plt_id]=[]

        """
        a) create new Molecule Object (only active Step) type "new_unsaved"
        b) save via right-click
        """
        # create new mol object only with active step:
        temp_types = [self.data[plt_id].atom_types[self.id[plt_id]][mapping]]
        temp_points = [self.data[plt_id].atom_points[self.id[plt_id]][mapping]]
        temp_energies = [self.data[plt_id].energies[self.id[plt_id]]]
        
        base_name=f"{self.data[plt_id].name}_reordered"
        temp_key = self.transfer_temp_key(base_name, temp_types, temp_points, temp_energies, type='new_unsaved')
        self.file_boxes[plt_id].setCurrentText(temp_key)
        
        # 1. Bring the main window to the front
        self.activateWindow()
        self.raise_()
        self.setFocus()
        
        # 2. Complete reset:
        # Force PyVista to apply the default camera rotation mode (trackball)
        # to the VTK window again, clearing any stuck picker mode.
        if hasattr(self.geo_plotters[plt_id], 'enable_trackball_style'):
            self.geo_plotters[plt_id].enable_trackball_style()
        
        # 3. Reinitialize the interactor and render the view
        if hasattr(self.geo_plotters[plt_id], 'iren') and self.geo_plotters[plt_id].iren is not None:
            self.geo_plotters[plt_id].iren.initialize()
            
        #self.geo_plotters[plt_id].render()
        self._redraw_and_render(plt_id, self.id[plt_id])

    def start_reorder(self, plt_id):
        if self.reordering_active[plt_id]: 
            """Called when the user clicks the Re-Order button."""
            self.reorder_buttons[plt_id].setText(f"Re-Order {plt_id+1}")
            QtWidgets.QMessageBox.information(
                self, 
                "Z-Matrix Re-Ordering", 
                "Re-ordering cancelled!"
            )
            self.reordering_active[plt_id] = False
            self.highlight_ids[plt_id] = []
            self._redraw_and_render(plt_id, self.id[plt_id], reset=False)
            return
            
        self.reorder_buttons[plt_id].setText("Cancel")
        # 1. Completely reset all previous markings in the 3D viewer
        self.highlight_ids[plt_id] = []
        
        self._redraw_and_render(plt_id, self.id[plt_id], reset=False)
        
        # 2. Das Kontroll-Flag aktivieren
        self.reordering_active[plt_id] = True
        
        # 3. Eine freundliche, professionelle Labor-Anweisung anzeigen
        QtWidgets.QMessageBox.information(
            self, 
            "Z-Matrix Re-Ordering", 
            f"Re-ordering mode active for Input {plt_id+1}!\n\n"
            "Please click on each atom in the 3D viewer "
            "in your desired sequence."
        )

    def _redraw_and_render(self, plt_id, step_id, reset=True):
        
        points = self.data[plt_id].atom_points[step_id]
        types = self.data[plt_id].atom_types[step_id]

        plotter = self.geo_plotters[plt_id]
        plotter.clear_actors()
        
        visual_objects = draw_mol(
            points, 
            types, 
            highlight_ids=self.highlight_ids[plt_id]
        )
        for mesh, args in visual_objects:
            plotter.add_mesh(mesh, smooth_shading=True, reset_camera=reset, **args)

        atom_points = self.data[plt_id].atom_points[step_id]
        draw_atom_labels(plotter, atom_points, show_labels=True)

        if self.reordering_active[plt_id] == True:
            count = len(self.highlight_ids[plt_id])
            if count == len(self.data[plt_id].atom_types[step_id]) and count > 1:  
                
                # --- DER ENTSCHEIDENDE GENERATIONEN-FIX ---
                # Wir rufen die MessageBox NICHT direkt auf, sondern verzögern sie um 0 ms!
                # This gives VTK time to finish processing the actual click.
                QtCore.QTimer.singleShot(0, lambda: self._show_reorder_success_box(plt_id))
                
        plotter.render()

    def on_atom_picked(self, mesh, idx):  # select Atom for masking in geo_plotter
        if idx > 1:
            return
        
        step = self.id[idx]

        # use true coordinates 
        picker = self.geo_plotters[idx].interactor.GetRenderWindow().GetInteractor().GetPicker()
        click_pos = np.array(picker.GetPickPosition())[:3]

        # get corresponding dataset
        all_coords = np.array(self.data[idx].atom_points[step])

        # distance Check
        diff = all_coords - click_pos
        dist_sq = np.sum(diff**2, axis=1)
        picked_atom_idx = np.argmin(dist_sq)

        # GELBE EBENE: Die starre Bindungsachse (max 2 Atome für Szenario 2)
        if picked_atom_idx in self.highlight_ids[idx]:
            self.highlight_ids[idx].remove(picked_atom_idx)
        else:
            self.highlight_ids[idx].append(picked_atom_idx)

        self._redraw_and_render(idx, step)

        # --- FIX: Immediately return focus to the main Qt window after the click ---
        self.activateWindow()
        self.setFocus()

    def show_geo_menu(self, pos):
        widget = self.sender()
        plotter_idx = [p.interactor for p in self.geo_plotters].index(widget)
        plotter = self.geo_plotters[plotter_idx]
        # --- SAFETY FIX ---
        # 1. Stop all active VTK mouse events
        plotter.interactor.GetRenderWindow().GetInteractor().ExitCallback()
        # 2. Briefly release focus on the Qt side to ensure the menu takes priority
        widget.clearFocus()
        # ------------------

        menu = QtWidgets.QMenu(self)

        # 1. Define menu structure
        #if plotter_idx > 1:   # currently no menu for Overlay or TS Plotter
        #    return
        if plotter_idx in {0, 1}:
            # Easily extendable here
            actions = {
                "💾 Save XYZ": self.handle_save_xyz,
                "💾 Save Z-Matrix": self.handle_save_z_ma,
                "👥 Copy Image": self.handle_copy_image,
                "📸 Save Image": self.handle_save_image,
                "🎨 Change Background": self.handle_change_bgr,
            }
        elif plotter_idx in {2,3}: # Overlay and TS Interpolation
            actions = {
                "✨ Create new Mol Object": self.handle_new_mol_obj,
                "💾 Save XYZ": self.handle_save_xyz,
                "💾 Save Z-Matrix": self.handle_save_z_ma,
                "👥 Copy Image": self.handle_copy_image,
                "📸 Save Image": self.handle_save_image,
                "🎨 Change Background": self.handle_change_bgr,
            }

        # 2. Dynamically add actions
        for label, func in actions.items():
            action = menu.addAction(label)
            # Store the function directly in the action object via lambda
            action.triggered.connect(lambda checked=False, f=func, idx=plotter_idx: f(idx))

        # 3. Validation (Gray out)
        if len(plotter.renderer.actors) <= 1:
            menu.setEnabled(False)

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

    def handle_new_mol_obj(self, idx):
        if len(self.geo_plotters[idx].renderer.actors) <= 1:
            return
        if idx == 3:
            default_name = "ts_suggestion"
        elif idx == 2:
            default_name = "overlay_aligned"

        # --- DATEN-EXTRAKTION FÜR DIE VIER PLOTTER-KANÄLE ---
        if idx == 3: # TS Plotter
            points = np.squeeze(np.array(self.ts_coords))
            types = np.squeeze(np.array(self.overlay_types_1))
            energies = [0.0]
            base_name = default_name
        
        elif idx == 2: # Overlay Plotter 
            # Use squeeze and flatten to guarantee 2D/1D arrays for writing
            points = np.squeeze(np.array(self.overlay_coords_2))
            types = np.squeeze(np.array(self.overlay_types_2))
            if points.ndim == 3: points = points[0] # If an extra wrapper is still present
            if types.ndim == 2: types = types[0]
            energies = [0.0]
            base_name = default_name
        # Transfer to main GUI
        _ = self.transfer_temp_key(base_name,types, points,energies, type='new_unsaved')

    def handle_save_xyz(self, idx):
        # Safety check for the first two plotters
        if idx in {0, 1} and self.data[idx] is None: 
            return
        if len(self.geo_plotters[idx].renderer.actors) <= 1:
            return
        # Standard-Name für den File-Dialog vordefinieren
        if idx == 3:
            default_name = "ts_suggestion"
        elif idx == 2:
            default_name = "overlay_aligned"
        else:
            default_name = self.data[idx].name
            
        path, _ = QFileDialog.getSaveFileName(
            None, 
            "Export XYZ File", 
            f'{default_name}.xyz', 
            "XYZ (*.xyz)"
        )
        if not path: # The user canceled
            return
            
        new_name = os.path.splitext(os.path.basename(path))[0]
        main_gui = self.parent()

        # --- DATEN-EXTRAKTION FÜR DIE VIER PLOTTER-KANÄLE ---
        if idx == 3: # TS Plotter
            j = 0
            points = np.squeeze(np.array(self.ts_coords))
            types = np.squeeze(np.array(self.overlay_types_1))
            energies = [0.0]
            base_name = default_name
            
        elif idx == 2: # Overlay Plotter 
            j = 0
            # Use squeeze and flatten to guarantee 2D/1D arrays for writing
            points = np.squeeze(np.array(self.overlay_coords_2))
            types = np.squeeze(np.array(self.overlay_types_2))
            if points.ndim == 3: points = points[0] # If an extra wrapper is still present
            if types.ndim == 2: types = types[0]
            energies = [0.0]
            base_name = default_name
            
        elif idx in {0, 1}:
            j = self.id[idx]
            points = self.data[idx].atom_points[j]
            types = self.data[idx].atom_types[j]
            energies = self.data[idx].energies

        # --- STATUS-TRANSFER IN DIE HAUPT-GUI ---
        if idx in {2, 3}:
            _ = self.transfer_temp_key(base_name,types, points,energies, type='new')
            
        elif idx in {0, 1}:
            name = self.data[idx].name
            if self.data[idx].type == 'new_unsaved': 
                self.data[idx].type = 'new'
                
            if name != new_name:
                main_gui.dataset_dict[new_name] = main_gui.dataset_dict.pop(name)
                self.data[idx].name = new_name
                
            if hasattr(self, 'data') and self.data[idx]:
                self.data[idx].name = new_name   
                
            current_list = main_gui.list_model.stringList()
            if name in current_list:
                l_idx = current_list.index(name)
                current_list[l_idx] = new_name
                main_gui.list_model.setStringList(current_list) 
                
            for box in self.file_boxes: 
                box.blockSignals(True)
            index = self.input_1_file.findText(name)
            if index >= 0:
                for box in self.file_boxes: 
                    box.setItemText(index, new_name)
            for box in self.file_boxes: 
                box.blockSignals(False)
                
            self.file_boxes[idx].setCurrentText(new_name)
        
        # --- PHYSIKALISCHER DATEI-EXPORT (.XYZ) ---
        with open(path, 'w') as f:
            try:
                n_atoms = len(types)
                f.write(f"{n_atoms}\n")
                
                # Absicherung, falls energies leer oder None ist
                energy = energies[j] if (energies and j < len(energies) and energies[j] is not None) else 0.0
                f.write(f"Energy: {energy:16.10f}\n")
                
                for i in range(n_atoms):
                    atom_coord = points[i]
                    at_num = types[i]
                    symbol = Z_TO_SYMBOL.get(int(at_num), "X") 
                    f.write(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")
                
                self.lineEdit.setText(f"✅ Export successful: {os.path.basename(path)}")
            except Exception as e:
                self.lineEdit.setText(f"❌ Error writing XYZ-File: {e}")

    def handle_save_z_ma(self, idx):
        # Safety check for the first two plotters
        if idx in {0, 1} and self.data[idx] is None: 
            return
        
        # Standard-Name für den File-Dialog vordefinieren
        if idx == 3:
            default_name = "ts_suggestion"
        elif idx == 2:
            default_name = "overlay_aligned"
        else:
            default_name = self.data[idx].name
        
        path, _ = QFileDialog.getSaveFileName(
            None, 
            "Export MOPAC Z-Matrix File", 
            f'{default_name}.mop', 
            "MOP (*.mop)"
        )
        if not path: # The user canceled
            return
        
        new_name = os.path.splitext(os.path.basename(path))[0]
        main_gui = self.parent()
        
        # --- DATA-EXTRACTION FOR ALL 4 PLOTTER CHANNELS  ---
        if idx == 3: # TS Plotter
            j = 0
            points = np.squeeze(np.array(self.ts_coords))
            types = np.squeeze(np.array(self.overlay_types_1))
            energies = [0.0]
            base_name = default_name
        
        elif idx == 2: # Overlay Plotter 
            j = 0
            # Use squeeze and flatten to guarantee 2D/1D arrays for writing
            points = np.squeeze(np.array(self.overlay_coords_2))
            types = np.squeeze(np.array(self.overlay_types_2))
            if points.ndim == 3: points = points[0] # If an extra wrapper is still present
            if types.ndim == 2: types = types[0]
            energies = [0.0]
            base_name = default_name
        
        elif idx in {0, 1}:
            j = self.id[idx]
            points = self.data[idx].atom_points[j]
            types = self.data[idx].atom_types[j]
            energies = self.data[idx].energies
        
        # --- STATUS-TRANSFER TO MAIN-GUI ---
        if idx in {2, 3}:
            _ = self.transfer_temp_key(base_name,types, points,energies, type='new')
        
        elif idx in {0, 1}:
            name = self.data[idx].name
            if self.data[idx].type == 'new_unsaved': 
                self.data[idx].type = 'new'
        
            if name != new_name:
                main_gui.dataset_dict[new_name] = main_gui.dataset_dict.pop(name)
                self.data[idx].name = new_name
        
            if hasattr(self, 'data') and self.data[idx]:
                self.data[idx].name = new_name   
        
            current_list = main_gui.list_model.stringList()
            if name in current_list:
                l_idx = current_list.index(name)
                current_list[l_idx] = new_name
                main_gui.list_model.setStringList(current_list) 
        
            for box in self.file_boxes: 
                box.blockSignals(True)
            index = self.input_1_file.findText(name)
            if index >= 0:
                for box in self.file_boxes: 
                    box.setItemText(index, new_name)
            for box in self.file_boxes: 
                box.blockSignals(False)
        
            self.file_boxes[idx].setCurrentText(new_name)
        
        # 6. Write XYZ-File  (use local NEB-Variables self.data[idx] and self.id[idx])
        num_atoms = len(types)
        xyz = [
            f"{num_atoms}\n",
            f"Converted from {new_name}\n"
        ]
        for i in range(num_atoms):
            atom_coord = points[i]
            at_num = types[i]
            symbol = Z_TO_SYMBOL.get(at_num, "X") 
            temp = f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n"
            xyz.append(temp)
        xyz_string = "".join(xyz)
        z_matrix = xyz_to_mopac_zmat(xyz_string)
        with open(path, 'w') as f:
            try:
                f.write(z_matrix)
                self.lineEdit.setText(f"✅ Export successful: {os.path.basename(path)}")
            except Exception as e:
                print(f"Error writing MOP-File: {e}")

    def handle_save_image(self, idx):
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image.png", "Image (*.png)")
        if path:
            self.geo_plotters[idx].screenshot(path)
            self.lineEdit.setText(f"✅ image saved, {os.path.basename(path)}")

    def handle_copy_image(self, idx):
        plotter = self.geo_plotters[idx]
        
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
            self.lineEdit.setText(f"ℹ️ 3D View {idx} copied to clipboard")
        
        except Exception as e:
            self.lineEdit.setText(f"❌ Failed to copy image: {str(e)}", "error")

    def handle_change_bgr(self, idx):
        plotter = self.geo_plotters[idx]
        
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
        plotter.render()

    def gen_formula(self, types):
        # 3. Determine frequencies using the NumPy approach (method 3)
        atom_num, quant = np.unique(types, return_counts=True)
        # 4. Translate into chemical symbols
        chem_comp = {}
        for a_n, q in zip(atom_num, quant):
            symbol = Z_TO_SYMBOL.get(a_n, f"Unknown({a_n})")
            chem_comp[symbol] = q
        # 5. Sort according to the Hill system (C first, then H, then the rest alphabetically)
        sortierte_symbole = sorted(
            chem_comp.keys(),
            key=lambda x: (0 if x == "C" else 1 if x == "H" else 2, x)
        )
        # 6. Build the molecular formula as text
        formula = ""
        for sym in sortierte_symbole:
            numbers = chem_comp[sym]
            # In chemistry, the "1" is not written for single atoms (e.g. H2O, not H2O1)
            if numbers > 1:
                formula += f"{sym}{numbers}"
            else:
                formula += sym

        return formula

    @staticmethod
    def get_standardized_principal_axes(real_points):
        """
        Calculates the principal axes of inertia and sorts them strictly by extent:
        Column 0 (X) = Longest axis
        Column 1 (Y) = Intermediate axis
        Column 2 (Z) = Shortest axis
        """
        center = np.mean(real_points, axis=0)
        shifted_points = real_points - center
        
        cov_matrix = np.cov(shifted_points, rowvar=False)
        eigenvalues, eigenvectors = np.linalg.eigh(cov_matrix)
        
        # Sort indices in decending order (largest eigenvalue first)
        idx = np.argsort(eigenvalues)[::-1]
        standardized_vectors = eigenvectors[:, idx]
        
        return standardized_vectors

    def overlay_clicked(self, force_reset=False):
        try: 
            # draw overlay in Plotter_3 (Index 2)
            plotter = self.geo_plotters[2] 
            plotter.clear()
            self.yellow_actors = []

            # =====================================================================
            # 🛡️ STAGE 0: DATA EXISTENCE SANITY CHECK (PREVENTS INDEX ERRORS)
            # =====================================================================
            # 1. Check if the master data containers are initialized and populated
            if not hasattr(self, 'data') or self.data is None or len(self.data) < 2:
                self.lineEdit.setText("❌ Error: At least one Viewport is empty. Please check input structures ")
                return
                
            # 2. Check if valid selection indices exist for both input views
            if not hasattr(self, 'id') or self.id is None or len(self.id) < 2:
                self.lineEdit.setText("❌ Error: Active structure selection is invalid or missing.")
                return
            
            # Extract basic chemical blueprints from the active frames immediately
            types1 = self.data[0].atom_types[self.id[0]]
            types2 = self.data[1].atom_types[self.id[1]]
            
            # =====================================================================
            # 🛡️ STAGE 1: CHEMICAL FORMULA INTEGRITY CHECK
            # =====================================================================
            # sort both atomic number arrays to check if the chemical composition
            # matches perfectly, regardless of index ordering.
            if types1 is None or types2 is None or len(types1) == 0 or len(types2) == 0:
                self.lineEdit.setText("❌ Error: One or both input views contain no atomic data points.")
                return
            
            if len(types1) != len(types2) or not np.array_equal(np.sort(types1), np.sort(types2)):
                # Generate clean formulas to print a highly descriptive error trace
                name1 = self.gen_formula(types1)
                name2 = self.gen_formula(types2)
                self.lineEdit.setText(f"❌ Chemical Mismatch: Cannot overlay '{name1}' with '{name2}'! Composition must be identical.")
                return

            # =====================================================================
            # 🛡️ STAGE 2: GEOMETRY PERSISTENCE SHIELD (PREVENTS RESET ON ENTER)
            # =====================================================================
            # Only pull coordinates and calculate the initial PCA alignments if we
            # do not have active manipulation matrices, or if a hard reset is triggered.
            if force_reset or not hasattr(self, 'overlay_coords_2') or self.overlay_coords_2 is None:
                coords1 = self.data[0].atom_points[self.id[0]]
                coords2 = self.data[1].atom_points[self.id[1]]
                
                # Center coordinates by shifting centroids to origin
                c_coords1 = coords1 - np.mean(coords1, axis=0)
                c_coords2 = coords2 - np.mean(coords2, axis=0)
                
                # Determine principal axes from your core cuboid tensor engine
                axes1 = NEB_Tool.get_standardized_principal_axes(c_coords1)
                axes2 = NEB_Tool.get_standardized_principal_axes(c_coords2)
                
                # Apply initial principal-axis transformation pass
                self.overlay_types_1 = types1
                self.overlay_types_2 = types2
                self.overlay_coords_1 = c_coords1 @ axes1
                self.overlay_coords_2 = c_coords2 @ axes2

            # =====================================================================
            # 3D MESH RENDERING PIPELINE (Runs smoothly using self.overlay_coords_2)
            # =====================================================================
            # 5. Draw structure 1 (original, transparent)
            obj1 = draw_mol(self.overlay_coords_1, self.overlay_types_1)
            for mesh, args in obj1:
                plotter.add_mesh(mesh, opacity=0.5, **args)
            
            # 6. Draw structure 2 (the movable yellow molecule)
            obj2 = draw_mol(self.overlay_coords_2, self.overlay_types_2)
            for mesh, args in obj2:
                highlight_args = {**args, "color": "yellow"} 
                actor = plotter.add_mesh(mesh, **highlight_args)
                self.yellow_actors.append(actor)

            self.geo_plotters[2].iren.add_observer(
                "MouseMoveEvent", 
                lambda interactor, event: self.on_overlay_mouse_move(interactor.GetEventPosition())
            )
            plotter.render()
            
            # State description printout
            if hasattr(self, 'transform_mode') and self.transform_mode is not None:
                # If we are currently active in a mode, do not override lines
                pass
            else:
                if force_reset:
                    self.lineEdit.setText(f"✅ Overlay created. Please align the yellow molecule manually. Press 'M' to move, 'R' to rotate\n(optionally select axes with 'X', 'Y', 'Z'). Then press 'Automapping' to finalize the mapping.")
        except Exception as e:
            self.lineEdit.setText(f"❌ Error during Overlay: {str(e)}")

    def find_mapping(self, coords_ref, coords_target, types_ref, types_target):
        """
        Finds the optimal mapping based solely on spatial proximity (3D distance)
        AFTER the user has aligned the molecules in the overlay.
        Well suited to chemical reactions involving bond breaking or formation.
        """
        # 1. Calculate the direct 3D distance between each atom in the reference and target
        # Shape of cost_matrix: (N, N)
        cost_matrix = cdist(coords_ref, coords_target, metric='euclidean')
        
        # 2. Element restriction (vectorized with NumPy)
        # If atom types differ (e.g. C paired with H), set the cost extremely high
        # types_ref[:, None] creates a column; types_target[None, :] creates a row
        type_mask = np.array(types_ref)[:, None] != np.array(types_target)[None, :]
        cost_matrix += type_mask * 1e6  # Heavily penalize incorrect element pairings

        # 3. Apply the Hungarian method (Kuhn-Munkres algorithm)
        # Find the assignment that minimizes the sum of all Euclidean distances
        _, col_ind = linear_sum_assignment(cost_matrix)
        
        return col_ind

    def automapping_clicked(self):
        """Called when the user presses the 'Automapping' button."""
        if not hasattr(self, 'overlay_coords_2') or self.overlay_coords_2 is None:
            self.lineEdit.setText("❌ Error: Please press 'Overlay' first and align structures manually")
            return
            
        try:
            # 1. Force the plain 2D shape (N, 3)
            # If it is a list, use its first element [0]
            if isinstance(self.overlay_coords_1, list):
                coords_ref = np.array(self.overlay_coords_1[0])
            else:
                coords_ref = np.array(self.overlay_coords_1)
                
            if isinstance(self.overlay_coords_2, list):
                coords_target = np.array(self.overlay_coords_2[0])
            else:
                coords_target = np.array(self.overlay_coords_2)

            # If the types (element symbols) are also nested in lists:
            if isinstance(self.overlay_types_1, list) and len(self.overlay_types_1) == 1:
                types_ref = self.overlay_types_1[0]
            else:
                types_ref = self.overlay_types_1

            if isinstance(self.overlay_types_2, list) and len(self.overlay_types_2) == 1:
                types_target = self.overlay_types_2[0]
            else:
                types_target = self.overlay_types_2

            # 2. Call the mapping routine
            mapping = self.find_mapping(coords_ref, coords_target, types_ref, types_target)
            
            # 3. Apply the mapping and wrap the result as a list for the plotter
            self.overlay_types_2 = [np.array(types_target)[mapping]]
            self.overlay_coords_2 = [coords_target[mapping]]
            
            # 4. Redraw the overlay view (plotter 3)
            #self.update_overlay_plotter()
            self.lineEdit.setText("✅ Automapping successfully applied!")
            
        except Exception as e:
            self.lineEdit.setText(f"❌ Error during Automapping: {str(e)}")

    def interpolate_ts_clicked(self):
        """Called when the user presses the 'Interpolate TS' button."""
        if not hasattr(self, 'overlay_coords_2') or self.overlay_coords_2 is None:
            self.lineEdit.setText("❌ Error: Please press 'Overlay' first and align structures manually")
            return
            
        try:
            # 1. Convert to NumPy arrays and pass them through squeeze()
            # This reliably turns (1, 11, 3) or [array((11,3))] into a plain (11, 3) array.
            coords_1 = np.squeeze(np.array(self.overlay_coords_1))
            coords_2 = np.squeeze(np.array(self.overlay_coords_2))
            
            # If coords_1 or coords_2 still have the wrong shape after squeeze(),
            # handle that case explicitly here:
            if coords_1.ndim != 2 or coords_1.shape[1] != 3:
                # Last resort: if it was a list of arrays, use the first one directly
                coords_1 = np.array(self.overlay_coords_1[0]).reshape(-1, 3)
            if coords_2.ndim != 2 or coords_2.shape[1] != 3:
                coords_2 = np.array(self.overlay_coords_2[0]).reshape(-1, 3)

            # Do the same for atom types (they must be a flat 1D array/list)
            types_1 = np.squeeze(np.array(self.overlay_types_1))
            if types_1.ndim > 1:
                types_1 = types_1.flatten()

            # 2. Calculate the mathematical midpoint (linear interpolation)
            # The checks above ensure that self.ts_coords has the shape (11, 3)
            weight = self.reactant_weight.value()
            self.ts_coords = weight * coords_1 + (1-weight) * coords_2
            
            # 3. In Plotter 4 (Index 3) zeichnen
            plotter_ts = self.geo_plotters[3]  # TS Suggestion Plotter
            plotter_ts.clear()
            
            # Jetzt übergeben wir ein garantiertes Nx3-Array an draw_mol
            obj_ts = draw_mol(self.ts_coords, types_1)
            for mesh, args in obj_ts:
                plotter_ts.add_mesh(mesh, **args)
                
            plotter_ts.render()
            if weight > 0.5:
                char_text = f"Early TS (biased {int(weight*100)}% towards Reactant)"
            elif weight < 0.5:
                char_text = f"Late TS (biased {int((1-weight)*100)}% towards Product)"
            else:
                char_text = "Symmetric TS (50:50 Ideal Midpoint)"

            self.lineEdit.setText(f"✅ TS generated: {char_text}")
            
        except Exception as e:
            self.lineEdit.setText(f"❌ Error during TS Interpolation: {str(e)}")

    def keyPressEvent(self, event):
        key = event.key()
        key_text = event.text().lower()
        plotter = self.geo_plotters[2] # The overlay plotter

        # ==================================================================
        # 1. ENTER / SPACE -> CONFIRM (APPLY) TRANSFORMATION
        # ==================================================================
        if key in [QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter, QtCore.Qt.Key_Space]:
            if hasattr(self, 'transform_mode') and self.transform_mode is not None:
                # Call APPLY (confirm) here, not cancel.
                self.apply_overlay_transformation()
                event.accept() # Prevent Qt from triggering the reorder button.
                return
            else:
                # If no mode is active, let Enter behave normally
                super().keyPressEvent(event)
                return
        # ==================================================================
        # 2. ESCAPE -> CANCEL TRANSFORMATION
        # ==================================================================
        elif key == QtCore.Qt.Key_Escape:
            if hasattr(self, 'transform_mode') and self.transform_mode is not None:
                self.cancel_overlay_transformation()
                event.accept() # Prevent the entire window from closing.
                return
            else:
                # If no mode is active, Escape closes the dialog
                super().keyPressEvent(event)
                return
        # ==================================================================

        #super().keyPressEvent(event)
        
        # Activate a mode
        if key_text == 'm':
            self.transform_mode = 'M'
            self.axis_lock = None
            self.mouse_start_pos = None
            # Disable PyVista's default camera controls
            plotter.iren.interactor.SetInteractorStyle(None) 
            self.lineEdit.setText("ℹ️ Overlay: Grab Mode (M). Press X,Y,Z to lock axis. Drag mouse to move. Enter to apply.")
            return

        elif key_text == 'r':
            self.transform_mode = 'R'
            self.axis_lock = None
            self.mouse_start_pos = None
            plotter.iren.interactor.SetInteractorStyle(None)
            self.lineEdit.setText("ℹ️ Overlay: Rotate Mode (R). Press X,Y,Z to lock axis. Drag mouse to rotate. Enter to apply.")
            return

        # Axis locks, matching the main GUI
        if hasattr(self, 'transform_mode') and self.transform_mode in ['M', 'R']:
            if key == QtCore.Qt.Key_X:
                self.axis_lock = 'X'
                self.lineEdit.setText(f"ℹ️ Overlay: Locked to X-Axis")
            elif key == QtCore.Qt.Key_Y:
                self.axis_lock = 'Y'
                self.lineEdit.setText(f"ℹ️ Overlay: Locked to Y-Axis")
            elif key == QtCore.Qt.Key_Z:
                self.axis_lock = 'Z'
                self.lineEdit.setText(f"ℹ️ Overlay: Locked to Z-Axis")

            # Confirm (Enter / Space) and commit the transformed points
            elif key in [QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter, QtCore.Qt.Key_Space]:
                self.apply_overlay_transformation()
                
            # Cancel (Escape) and reset the transformation
            elif key == QtCore.Qt.Key_Escape:
                self.cancel_overlay_transformation()

        super().keyPressEvent(event)

    def on_overlay_mouse_move(self, mouse_pos):
        if not hasattr(self, 'transform_mode') or self.transform_mode is None:
            return

        plotter = self.geo_plotters[2]

        # prevents camera view from jumping
        saved_cpos = plotter.camera_position

        if self.mouse_start_pos is None:
            self.mouse_start_pos = mouse_pos
            return

        # 1. Calculate the mouse displacement delta
        # Notice: We do NOT overwrite self.mouse_start_pos here anymore for the R-mode!
        dx = mouse_pos[0] - self.mouse_start_pos[0]
        dy = mouse_pos[1] - self.mouse_start_pos[1]

        # Fetch camera parameters for synchronized viewport operations
        camera = plotter.camera
        direction = np.array(camera.focal_point) - np.array(camera.position)
        direction_norm = direction / np.linalg.norm(direction)
        view_up = np.array(camera.up)
        view_right = np.cross(direction_norm, view_up)
        view_right /= np.linalg.norm(view_right)

        # --- MODE M: TRANSLATION (Inkrementell, funktioniert super!) ---
        if self.transform_mode == 'M':
            # For translation, we still need step-by-step movement, so we update the start pos
            self.mouse_start_pos = mouse_pos
            factor = 0.03
            
            trans_vector = dx * factor * view_right + dy * factor * view_up
            if self.axis_lock == 'X': trans_vector = np.array([dx * factor, 0.0, 0.0])
            elif self.axis_lock == 'Y': trans_vector = np.array([0.0, dy * factor, 0.0])
            elif self.axis_lock == 'Z': trans_vector = np.array([0.0, 0.0, dy * factor])

            for actor in self.yellow_actors:
                matrix = np.array(actor.user_matrix)
                matrix[0, 3] += trans_vector[0]
                matrix[1, 3] += trans_vector[2]  # Keep your verified coordinate mapping here
                matrix[2, 3] += trans_vector[1]
                actor.user_matrix = matrix

        # --- MODE R: ROTATION (HYBRID CUMULATIVE NUMPY MATRIX BLOCKS) ---
        elif self.transform_mode == 'R':
            factor = 0.02
            # 1. Direct step-by-step delta angle (immediate direction reversal!)
            angle_rad = dx * factor
            
            # Default: Rotate around hardware camera view axis (Screen-Z)
            rot_axis = direction_norm
            if self.axis_lock == 'X': rot_axis = np.array([1.0, 0.0, 0.0])
            elif self.axis_lock == 'Y': rot_axis = np.array([0.0, 1.0, 0.0])
            elif self.axis_lock == 'Z': rot_axis = np.array([0.0, 0.0, 1.0])

            # 2. Extract global center from the actors context safely
            if self.yellow_actors:
                all_centers = [np.array(act.GetCenter()) for act in self.yellow_actors]
                global_center = np.mean(all_centers, axis=0)
                
                # 3. Build a flawless mathematical 3x3 Rodrigues rotation matrix in NumPy
                u = rot_axis / np.linalg.norm(rot_axis)
                ux = np.array([
                    [0.0, -u[2], u[1]], 
                    [u[2], 0.0, -u[0]], 
                    [-u[1], u[0], 0.0]
                ])
                # Core rotation operator
                R_3x3 = np.eye(3) + np.sin(angle_rad) * ux + (1.0 - np.cos(angle_rad)) * np.dot(ux, ux)
                
                # Expand to a full affine 4x4 VTK-compliant transformation matrix
                R_4x4 = np.eye(4)
                R_4x4[0:3, 0:3] = R_3x3

                # 4. Apply the rotation localized around the shared global molecular center
                for actor in self.yellow_actors:
                    # Fetch the active cumulative state matrix from the C++ layer
                    current_matrix = np.array(actor.user_matrix)
                    
                    # Shift translation to local origin, multiply rotation, and shift back
                    T_center = np.eye(4)
                    T_center[0:3, 3] = -global_center
                    
                    T_return = np.eye(4)
                    T_return[0:3, 3] = global_center
                    
                    # Accumulate transformation safely in NumPy without C++ rounding degradation!
                    new_matrix = T_return @ R_4x4 @ T_center @ current_matrix
                    
                    # Pass the fresh state back to the VTK layer instantly
                    actor.user_matrix = new_matrix

            # 5. CRITICAL: Reset the start position to the current mouse position!
            # This enables instant direction reversal when you wiggle the mouse!
            self.mouse_start_pos = mouse_pos

        try: 
            # Here we override any drift calculated by VTK
            plotter.camera_position = saved_cpos     
        except:
            pass    
        # Prevents VTK from jittering the clipping plane on the subsequent render
        plotter.camera.reset_clipping_range()

        plotter.render()

    def apply_overlay_transformation(self):
        plotter = self.geo_plotters[2]
        
        # 1. Get the final VTK transformation matrix from the first yellow actor
        if self.yellow_actors:
            vtk_matrix = self.yellow_actors[0].GetMatrix()
            T = np.zeros((4, 4))
            for r in range(4):
                for c in range(4):
                    T[r, c] = vtk_matrix.GetElement(r, c)
            
            # 2. Apply the matrix to the NumPy coordinates.
            # Create homogeneous coordinates (N, 4)
            hom_coords = np.hstack([self.overlay_coords_2, np.ones((len(self.overlay_coords_2), 1))])
            # Calculate the transformed 3D points
            self.overlay_coords_2 = np.dot(hom_coords, T.T)[:, :3]

        # Clear the transformation state
        self.transform_mode = None
        self.axis_lock = None
        
        # Restore PyVista's default camera style (the mouse rotates the camera again)
        plotter.iren.interactor.SetInteractorStyle(vtk.vtkInteractorStyleTrackballCamera())
        self.lineEdit.setText("✅ Overlay transformed successfully. Ready for Automapping!")
        
        # Perform a complete redraw (rebuild the actor list cleanly)
        self.overlay_clicked()

    def cancel_overlay_transformation(self):
        plotter = self.geo_plotters[2]
        self.transform_mode = None
        self.axis_lock = None
        

        plotter.iren.interactor.SetInteractorStyle(vtk.vtkInteractorStyleTrackballCamera())
        self.lineEdit.setText("ℹ️ Transformation canceled.")
        
        # Redraw the original state and discard the modified actor matrices
        self.overlay_clicked()

# ==============================================================================
# ORBVISTA NEB WORKFLOW & SYNCHRONIZATION MANUAL (BLENDER-STYLE KEYMAP)
# ==============================================================================
# DUAL INPUT SELECTION & RENDERING:
# - Input 1 & Input 2 File Selectors : Loads standalone QM trajectories/single points (e.g. ORCA, NWChem, Psi4, XYZ, MOPAC).
# - Step Selection ComboBoxes         : Interactive frame indexing. 
#                                      Changing files automatically snaps to the LAST 
#                                      optimization step (essential for reactive endpoints).
#
# INTERACTIVE TRANSFORMS (VIEWPORT 3 - OVERLAY):
# - Key 'M' (Grab Mode)      : Deactivates standard camera tracking. Free 3D translation 
#                              of the yellow framework (Structure 2) parallel to the screen plane.
#                              -> Press X, Y, or Z to restrict translation to a single axis.
# - Key 'R' (Rotate Mode)    : Deactivates standard camera tracking. Starre 3D rotation 
#                              of the yellow framework around the common center of mass (0,0,0).
#                              -> Press X, Y, or Z to lock rotation to a specific inertial axis.
# - ENTER / SPACE            : Freezes the user's manual geometric alignment in the RAM sandbox.
# - ESCAPE                   : Cancels the transform state machine, snuffs out modified matrices, 
#                              re-activates normal camera rotation, and protects against Dialog reject.
#
# DYNAMIC RE-ORDERING & COUPLING ENGINE:
# - Reorder Buttons (1 & 2)  : Manual atom sequence indexing via interactive point picking.
# - Automapping Button       : Fires Hungarian (Kuhn-Munkres) assignment based on spatial 
#                              3D proximity AFTER the user's rough manual overlay alignment.
#                              Bypasses bond-topology changes, making it 100% immune to 
#                              bond-breaking or ring-forming reaction pathways.
# - Interpolate TS Button    : Generates linear midpoint interpolation (lambda = 0.5) 
#                              between aligned structures. Renders live in Viewport 4.
#
# DATA RETRIEVAL & INTEGRITY ACTIONS (NEW):
# - Right-Click Context Menu (Any Viewport):
# -> Viewport 1 & 2 : 
#           save xyz to file
#           save z-matrix to file
#           copy image to clipboard
#           save image to file
#           change background color
# -> Viewport 3 & 4 :
#           create new mol object (update dictionary w/o saving)
#           same as Viewport 1 & 2, but for the temporary, synchronized spatial alignments or the interpolated transition state suggestion directly from RAM.
#
# - Re-Order 1/2:
#            Permanently re-orders selected structure (only active step),
#            clones it into a 'new_unsaved' single-step object, and 
#            pushes it directly into the Main GUI Dataset Dict without disk write.
#            saving is available via Right-Click Context Menu
#
# - Overlay: 
#          used to manually align the two structures in 3D space.
#          structure in Viewport 1 is fixed, structure in Viewport 2 is movable (yellow).
# 
# - Automapping:
#          After the user has roughly aligned the two structures, this button
#          finds the optimal atom-to-atom mapping based solely on spatial proximity (3D distance) and re-orders the second structure accordingly.
#          This is particularly useful for chemical reactions involving bond breaking or formation, as it does not rely on bond topology.
#          no new mol Object is created, the re-ordered structure is stored in RAM and can be saved via Right-Click Context Menu.
#
# - Interpolate TS:
#          Generates a linear midpoint interpolation (lambda = 0.5) between the aligned structures  
#          no new mol Object is created, the interpolated structure is stored in RAM and can be saved via Right-Click Context Menu.    
#          
#          reactant weight can be adjusted via the spinbox (0.0 = fully product, 1.0 = fully reactant). The interpolated structure is updated in real-time in Viewport 4.
#
# FILE EXPORT WORKFLOW (XYZ / Z-MATRIX):
# - Export Dialog (Triggered via Right-Click Context Menu):
#   -> Saves local framework to physical file and dynamically sanitizes the GUI names.
#   -> If name changes, safely pops old references, binds 'new_unsaved' to verified 'new', 
#      and flushes updates to Main GUI QStringListModel & NEB file boxes simultaneously.
# ==============================================================================
