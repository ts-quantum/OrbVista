import time
import os
import platform
import sys
from pathlib import Path

import numpy as np
import vtk
import pyvista as pv
import matplotlib
matplotlib.use('QtAgg')
from matplotlib import colormaps
import matplotlib.pyplot as plt

from PySide6 import QtWidgets, QtCore, QtGui
from PySide6.QtWidgets import QFileDialog, QColorDialog, QMessageBox, QMenu, QApplication, QWidget
from PySide6.QtCore import QStringListModel, Qt, QEvent, QCoreApplication, QPointF
from PySide6.QtGui import QColor, QCursor, QMouseEvent, QEnterEvent, QPointingDevice
from pyvistaqt import QtInteractor

from modules.draw import (draw_mol, ColormapDelegate, cpk_colors, cov_radii, default_radius)
from modules.nics import plot_nics_data, plot_tensor
from modules.sym_to_z import SYMBOL_TO_Z
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}
from modules.bdf_win import Ui_Dialog

class BDF_Viewer(QtWidgets.QDialog, Ui_Dialog):
    def __init__(self, parent, bdf_dict):
        super().__init__(parent)
        self.setupUi(self) # 
        self.setWindowTitle("BDF Player")

        self.bdf_dict = bdf_dict

        # 2. Create PyVista Plotter 
        self.plotter = QtInteractor(self.plot_widget) 
        if sys.platform.startswith("linux"):
            self.plotter.setAttribute(QtCore.Qt.WidgetAttribute.WA_OpaquePaintEvent, True)
            self.plotter.setAttribute(QtCore.Qt.WidgetAttribute.WA_NoSystemBackground, True)
            self.make_plotter_flicker_free(self.plotter)
        self.plotter.set_background("#19135BED")
        self.plotter.theme.font.color = "#888888"
        self.sb_text_color = (0.5, 0.5, 0.5)
        self.plotter.add_axes()
        
        self.plotter.enable_ssao(radius=0.5, bias=0.01) # soft shadows
        self.plotter.enable_anti_aliasing('ssaa') # super sampling anti-aliasing
        #self.plotter.enable_lightkit()

        iren_style = self.plotter.iren.get_interactor_style()
        if iren_style is not None:
            # Entfernt die Standard-Rechtsklick-Zuweisung (Dolly/Zoom) auf C++/VTK-Ebene!
            iren_style.RemoveObservers("RightButtonPressEvent")
            iren_style.RemoveObservers("RightButtonReleaseEvent")
        
        # 3. Embed the plotter into the container layout.
        # Missing layout for vtk_container in the Designer:
        if self.plot_widget.layout() is None:
            layout = QtWidgets.QVBoxLayout(self.plot_widget)
            layout.addWidget(self.plotter.interactor)
        else:
            self.plot_widget.layout().addWidget(self.plotter.interactor)
        self.plotter.enable_depth_peeling(number_of_peels=4, occlusion_ratio=0.0)
        
        self.orb_mesh = []
        self.color_pos = "#E24040B1"
        self.color_neg = "#26BBD269"
        self.plotter.iren.add_observer("RightButtonPressEvent", self._on_right_click)
        self.plotter.picker = vtk.vtkPropPicker() 
        self.ESP_mesh = None
        
        #colorbox
        self.cmap.setItemDelegate(ColormapDelegate(self.cmap))
        # read all cmaps and hand over to list
        cmap_list = list(colormaps)
        #w/o reverse:
        cmap_list=[name for name in colormaps if not name.endswith('_r')]
        cmap_list.sort()
        
        self.cmap.addItems(cmap_list)
        self.cmap.currentTextChanged.connect(self.color_changed)
        self.color = "rainbow"
        self.cmap.setCurrentText(self.color)
        self.mesh_args = []
        self.sargs = dict(    # scale_bar properties
            title="ESP (Hartree)",
            title_font_size=18,
            label_font_size=14,
            shadow=False,               # no shadwo with dark background
            n_labels=5,
            fmt="%.3f",
            font_family="arial",
            color="white",              # title and label 
            position_x=0.85,     # 85% to the right (near the right edge)
            position_y=0.25,     # starts at 25% Height
            vertical=True               # Optional: vertical orientation
        )
        # check scalar bar
        self.show_scalebar.stateChanged.connect(self.scalar_bar)
        # Opacity
        self.opacity = 0.5
        self.spin_opacity.setValue(self.opacity*100)
        self.spin_opacity.valueChanged.connect(self.opacity_changed)
        # Metallic and Roughness
        self.metallic = 0.0
        self.spin_metallic.setValue(self.metallic)
        self.spin_metallic.valueChanged.connect(self.metallic_changed)
        self.roughness = 0.0
        self.spin_roughness.setValue(self.roughness)
        self.spin_roughness.valueChanged.connect(self.roughness_changed)
        # Video Quality
        self.spin_fps.setValue(20)
        self.spin_quality.setValue(10)
        ######
        self.progressBar.setTextVisible(True)
        self.progressBar.setAlignment(Qt.AlignCenter)
        self.abort.clicked.connect(self.abort_clicked)
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)
        
        self.file_view.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.list_model = QStringListModel()
        self.file_view.setModel(self.list_model)
        self.file_view.selectionModel().currentChanged.connect(self.file_select)

        self.step_view.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.step_model = QStringListModel()
        self.step_view.setModel(self.step_model)
        self.step_view.selectionModel().currentChanged.connect(self.step_select)

        self.data_ = []
        self.id = 0
        self.bdf_keys = list(self.bdf_dict.keys())
        strings = []
        for key in self.bdf_keys:
            temp = self.bdf_dict.get(key)
            label = f"{temp.name} ({temp.grid_topology})"
            strings.append(label)

        self.list_model.setStringList(strings)
        if strings:
            first_index = self.list_model.index(0, 0)
            selection_model = self.file_view.selectionModel()
            selection_model.select(first_index, QtCore.QItemSelectionModel.SelectionFlag.ClearAndSelect)
            selection_model.setCurrentIndex(first_index, QtCore.QItemSelectionModel.SelectionFlag.Current)
        # 
        # nics_grid: ellipsoid, plane, radial, iso, bq_zmat
        self.box_nics_grid.currentTextChanged.connect(self.nics_grid_changed)
        # nics_type: zz, iso | 'bq_zmat' only: ellipsoid, dumbbell
        self.box_nics_type.currentTextChanged.connect(self.nics_type_changed)
        #
        self.tensor_scaling.valueChanged.connect(self.tensor_scaling_changed)
        #
        
        self.show_scalebar.setChecked(True)
        self.autoscale.toggled.connect(self.autoscale_toggled)
        self.autoscale.setChecked(False)
        self.autoscale.setChecked(True) 
        self.show_axes.setChecked(True)
        self.show_axes.toggled.connect(self.axes_toggled)
        self.c_min.editingFinished.connect(self.clim_changed)
        self.c_max.editingFinished.connect(self.clim_changed)
        self.c_min.setText("")
        self.c_max.setText("")

        self.play.clicked.connect(self.play_clicked) 
        self.is_playing_0 = False
        self.animation_timer_0 = QtCore.QTimer()
        self.animation_timer_0.timeout.connect(self.next_animation_frame_0)
        self.animation_timer_0.setInterval(1)

        for btn in self.findChildren(QtWidgets.QPushButton):
            btn.setAutoDefault(False)
            btn.setDefault(False)
            btn.setFocusPolicy(QtCore.Qt.FocusPolicy.NoFocus)
        if self.focusWidget() is not None:
            self.focusWidget().clearFocus()
        self.setFocus()

        self.cmap_box.setVisible(False)
        self.nics_box.setVisible(False)

        self.file_select(self.list_model.index(0, 0))

        # reset font and stylesheet for groupBoxes and all widgets within
        default_font = QApplication.font()
        self.groupBox.setStyleSheet("")
        self.groupBox.setFont(default_font)
        for box in {self.groupBox, self.surf_box, self.nics_box, self.cmap_box}:
            box.setStyleSheet("")
            box.setFont(default_font)
            for child in box.findChildren(QWidget):
                child.setStyleSheet("")
                child.setFont(default_font)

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
            force = kwargs.pop("force", False)
            # Render synchronously if a video export is active or force=True is passed
            if force or getattr(plotter, "mwriter", None) is not None:
                return original_render(*args, **kwargs)
            if not render_timer.isActive():
                render_timer.start()

        def deferred_add_mesh(*args, **kwargs):
            # Immer render=False erzwingen (sowohl live als auch beim Video-Export)
            kwargs["render"] = False
            res = original_add_mesh(*args, **kwargs)
            deferred_render()
            return res

        def deferred_clear_actors(*args, **kwargs):
            was_suppressed = plotter.suppress_rendering
            plotter.suppress_rendering = True
            try:
                res = original_clear_actors(*args, **kwargs)
            finally:
                plotter.suppress_rendering = was_suppressed
            deferred_render()
            return res

        plotter.render = deferred_render
        plotter.add_mesh = deferred_add_mesh
        plotter.clear_actors = deferred_clear_actors
    
    # BDF Reader
    @staticmethod
    def _unpack_mesh(packed, scalar_name="Scalar"):
        if not packed:
            return None
        m = pv.PolyData(packed["vertices"], packed["faces"])
        if "scalars" in packed:
            m.point_data[scalar_name] = packed["scalars"]
        return m

    #  ----  General Procedures  -------
    def prep_esp(self,v_min,v_max,esp_mesh,act_scalars, scalar_title="ESP [a.u.]", remove = True):
        try:
            if remove == True:
                self.plotter.remove_scalar_bar()
        except:
            None
        if self.autoscale.isChecked() or self.c_min.text() == '' or self.c_max.text() == '':
            #with QtCore.QSignalBlocker(self.c_min), QtCore.QSignalBlocker(self.c_max):
            self.c_min.setText(str(round(v_min, 4)))
            self.c_max.setText(str(round(v_max, 4)))
            self.min = float(v_min)
            self.max = float(v_max)
        else:
            v_min=float(self.c_min.text())
            v_max=float(self.c_max.text())
            self.min = v_min
            self.max = v_max
        use_pbr = (self.metallic > 0.0) or (self.roughness > 0.0)
        mesh_args = {
            "mesh":esp_mesh,
            "scalars":act_scalars,
            "cmap":self.color, 
            "clim":[v_min, v_max], 
            "opacity":self.opacity,
            "smooth_shading":True,
            "split_sharp_edges":True,
            "pbr": use_pbr,                     # activate Physically Based Rendering
            "metallic":self.metallic,        # Metallic
            "roughness":self.roughness,      # Gloss-factor (0.0=glossy, 1.0=matte)
            }
        if use_pbr:
            mesh_args["ambient"] = 0.0
            mesh_args["diffuse"] = 1.0
 
        for light in self.plotter.renderer.lights:
            light.intensity = 0.6 if use_pbr else 0.5

        self.sargs["title"] = scalar_title
        self.sargs["title_font_size"] = 12
        self.sargs["label_font_size"] = 12
        self.sargs["shadow"] = False
        self.sargs["fmt"] = "%1.2e"

        if self.show_scalebar.isChecked():
            mesh_args["scalar_bar_args"] = self.sargs
            mesh_args["show_scalar_bar"] = True
        else:
            mesh_args["show_scalar_bar"] = False
        return mesh_args

    # change events and auto-plot for cmap, opacity and clim
    def color_changed(self,value):  # cmap for esp
        self.color=value
        if hasattr(self, 'mesh_args'):
            self.mesh_args['cmap'] = self.color
        if self.ESP_mesh is not None:
            mapper = self.ESP_mesh.mapper # retrieve mapper
            # create new Lookup Table (LUT), using data range from mesh
            s_range = mapper.dataset.get_data_range()
            lut = pv.LookupTable(cmap=self.color)
            lut.scalar_range = s_range
            # assign LUT to Mapper
            mapper.lookup_table = lut
            # update scale_bar
            for title, actor in self.plotter.scalar_bars.items():
                # actor is a vtkScalarBarActor
                verifizierter_titel = actor.GetTitle() 
            self.sargs["title"]=verifizierter_titel
            self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)
            self.plotter.render()

    def opacity_changed(self, value): # opacity 
        self.opacity = value / 100
        self.mesh_args['opacity'] = self.opacity
        for actor in self.plotter.renderer.actors.values():
            # only change opacity for surface meshes, not for atoms or other objects
            # '_is_surface' is a custom attribute we set when adding the mesh in _redraw_and_render()
            if getattr(actor, '_is_surface', False) and hasattr(actor, 'prop'):
                actor.prop.opacity = self.opacity
        self.plotter.render()

    def metallic_changed(self, value):
        self.metallic = value
        self._apply_pbr_props()

    def roughness_changed(self, value):
        self.roughness = value
        self._apply_pbr_props()

    def _apply_pbr_props(self):
        use_pbr = (self.metallic > 0.0) or (self.roughness > 0.0)
        self.mesh_args['metallic'] = self.metallic
        self.mesh_args['roughness'] = self.roughness
        self.mesh_args['pbr'] = use_pbr
        if use_pbr:
            self.mesh_args["ambient"] = 0.0
            self.mesh_args["diffuse"] = 1.0

        for light in self.plotter.renderer.lights:
            light.intensity = 0.6 if use_pbr else 0.5

        for actor in self.plotter.renderer.actors.values():
            if getattr(actor, '_is_surface', False) and hasattr(actor, 'prop'):
                actor.prop.interpolation = 'pbr' if use_pbr else 'phong'
                actor.prop.metallic = self.metallic
                actor.prop.roughness = self.roughness
                if use_pbr:
                    actor.prop.ambient = 0.0
                    actor.prop.diffuse = 1.0
        self.plotter.render()

    def autoscale_toggled(self, is_checked):
        self.c_min.setReadOnly(is_checked)
        self.c_max.setReadOnly(is_checked)

    def clim_changed(self):
        try:
            v_min = float(self.c_min.text())
            v_max = float(self.c_max.text())
        except ValueError:
            return # protect against invalid input

        if v_min > v_max:
            v_min, v_max = v_max, v_min
            with QtCore.QSignalBlocker(self.c_min), QtCore.QSignalBlocker(self.c_max):
                self.c_min.setText(str(round(v_min, 4)))
                self.c_max.setText(str(round(v_max, 4)))
        elif v_min == v_max:
            v_max = v_min + 1e-4
            with QtCore.QSignalBlocker(self.c_max):
                self.c_max.setText(str(round(v_max, 4)))

        self.min, self.max = v_min, v_max
        self.mesh_args['clim'] = [self.min, self.max]

        for actor in self.plotter.renderer.actors.values():
            if getattr(actor, '_is_surface', False) and hasattr(actor, 'mapper') and actor.mapper is not None:
                actor.mapper.scalar_range = (self.min, self.max)
        # synchronize the scalar bar range if it exists
        if hasattr(self.plotter, 'scalar_bars') and self.plotter.scalar_bars:
            for bar in self.plotter.scalar_bars.values():
                if bar.GetLookupTable() is not None:
                    bar.GetLookupTable().SetRange(self.min, self.max)

        self.plotter.render()

    # turn scalar_bar on/off
    def scalar_bar(self,state):  
        showit = (state==0)
        try:
            if showit:
                self.plotter.remove_scalar_bar()
            else:
                self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)
                self.plotter.scalar_bar.GetTitleTextProperty().SetColor(self.sb_text_color)
                self.plotter.scalar_bar.GetLabelTextProperty().SetColor(self.sb_text_color)
            self.plotter.render()
        except:
            None

    # turn axes on/off
    def axes_toggled(self, is_checked):
        if is_checked:
            self.plotter.add_axes()
        else:
            self.plotter.hide_axes()
        self.plotter.render()

# change color by right click
    def _on_right_click(self, interactor=None, event=None):
        # 1. Disable VTK's native right-click dolly/zoom behavior immediately
        style = self.plotter.iren.get_interactor_style()
        if hasattr(style, 'SetDollyMotionFactor'):
            style.SetDollyMotionFactor(0.0)
        self.plotter.iren.terminate_app()
        # Debounce/anti-bounce mechanism to suppress rapid consecutive clicks
        if hasattr(self, '_menu_closed_timestamp') and self._menu_closed_timestamp is not None:
            if time.time() - self._menu_closed_timestamp < 0.25:
                self._menu_closed_timestamp = None
                return
            self._menu_closed_timestamp = None 
        # Extract 2D display click positions from the window interactor
        click_pos = self.plotter.iren.get_event_position()
        # Execute standard VTK raycast picking at display coordinates
        #self.plotter.picker.PickProp(click_pos[0], click_pos[1], self.plotter.renderer)
        #picked_actor = self.plotter.picker.GetActor()
        cell_picker = vtk.vtkCellPicker()
        cell_picker.SetTolerance(0.01)
        cell_picker.Pick(click_pos[0], click_pos[1], 0.0, self.plotter.renderer)
        picked_actor = cell_picker.GetActor()
        #print("DEBUG click:", click_pos, "picked:", picked_actor, "orb_idx:", getattr(picked_actor, "_orbital_index", "MISSING"))

        world_pos = np.array(self.plotter.picker.GetPickPosition())[:3]   
        # --- 3D World Coordinate Compensation (Raycasting Core) ---
        focal_point = np.array(self.plotter.camera.focal_point)
        camera_pos = np.array(self.plotter.camera.position)
        coordinate = vtk.vtkCoordinate()
        coordinate.SetCoordinateSystemToDisplay()
        coordinate.SetValue(click_pos[0], click_pos[1], 0.0) 
        raw_world = coordinate.GetComputedWorldValue(self.plotter.renderer)
        computed_3d = np.array(raw_world)[:3]
        ray_dir = computed_3d - camera_pos
        ray_dir_norm = ray_dir / np.linalg.norm(ray_dir)
        # Identify if a transparent orbital mesh was hit by the raycast
        is_orbital_hit = False
        is_orbital_hit = (picked_actor is not None and getattr(picked_actor, "_orbital_index", None) is not None)

        # If click hit empty space or an orbital, project fallback 3D coordinates onto the focal plane
        if np.all(world_pos == 0.0) or is_orbital_hit:
            cam_dir = focal_point - camera_pos
            cam_dir_norm = cam_dir / np.linalg.norm(cam_dir)
            distance_to_plane = np.dot(focal_point - camera_pos, cam_dir_norm)
            proj_distance = distance_to_plane / np.dot(ray_dir_norm, cam_dir_norm)
            fallback_pos = camera_pos + ray_dir_norm * proj_distance
            if np.all(world_pos == 0.0):
                world_pos = fallback_pos
        # Initialize flat context menu with elegant custom dark layout styling
        menu = QMenu(self)
        bgr_color = "#19135B"
        bgr_sel_color = "#3b82f6"
        sol_color = "#3b82f6"
        sep_color = "#3b82f6"
        txt_color = "#f1f3f7"
        menu.setStyleSheet(
            f"QMenu {{ background-color: {bgr_color}; color: {txt_color}; border: 1px solid {sol_color}; font-weight: bold; }} "
            f"QMenu::item:selected {{ background-color: {bgr_sel_color}; color: {txt_color}; }}"
            f"QMenu::separator {{ height: 2px; background-color: {sep_color}; margin: 4px; }}"
        )
        action_map = {} 
        # SECTION 1: Orbital properties (Injected if an orbital layer is pierced)

        if is_orbital_hit:
            action_map[menu.addAction("🔮 Change Orbital Color")] = lambda: self._change_orbital_color(picked_actor)
        if len(self.plotter.scalar_bars) > 0:
            action_map[menu.addAction("🖍️ Change Colorbar Font Color")] = lambda: self._change_cb_font()
        action_map[menu.addAction("🎨 Change Background Color")] = self._change_background_color
        action_map[menu.addAction("💾 Save PNG Image")] = lambda: self.save_image()
        action_map[menu.addAction("🖼️ Copy Image")] = lambda: self.copy_image()
        action_map[menu.addAction("🎞️ Export MP4 Video")] = lambda: self.export(mode='mp4')
        action_map[menu.addAction("🎬 Export POV-Ray INC")] = lambda: self.export(mode='pov')
        action_map[menu.addAction("🎥 Export Blender GLB")] = lambda: self.export(mode='bld')
        # Execute menu modally at current screen cursor positions
        selected_action = menu.exec(QCursor.pos())  

        # NEU: VTK-Zoom sofort beenden, BEVOR der Export einen QFileDialog öffnet!
        if hasattr(self.plotter.iren, 'RightButtonReleaseEvent'):
            self.plotter.iren.RightButtonReleaseEvent()
        iren_style = self.plotter.iren.get_interactor_style()
        if iren_style is not None and hasattr(iren_style, 'EndDolly'):
            iren_style.EndDolly()    
        
        # Map out and fire corresponding dynamic callback from the dictionary
        if selected_action in action_map:
            action_map[selected_action]()
        # =====================================================================
        # QT-VTK HYBRID UNBLOCKING ENGINE
        # =====================================================================
        # 1. Force Qt to process all lingering window and menu events immediately.
        QCoreApplication.processEvents()
        # 2. Force the internal VTK state machine to drop any active interaction modes
        if hasattr(self.plotter.iren, 'RightButtonReleaseEvent'):
            self.plotter.iren.RightButtonReleaseEvent()
        iren_style = self.plotter.iren.get_interactor_style()
        if iren_style is not None:
            if hasattr(iren_style, 'EndDolly'): iren_style.EndDolly()
            if hasattr(iren_style, 'EndInteraction'): iren_style.EndInteraction()
        # 3. FIX: Fetch the TRUE underlying Qt QWidget wrapper instead of the pure C++ Iren!
        # PyVista stores the actual interactive QWidget canvas inside 'self.plotter.app_window' 
        # or as the direct parent of the interactor pipeline.
        qt_interactor_widget = None
        if hasattr(self.plotter, 'app_window'):
            qt_interactor_widget = self.plotter.app_window
        elif hasattr(self.plotter, 'iren') and hasattr(self.plotter.iren, 'GetContainerId'):
            # Fallback wrapper check for native VTK container bindings
            qt_interactor_widget = self.plotter.render_window.GetInteractor()
        
        # If those attributes differ in your pyvista setup, 'self.plotter' itself acts as the QWidget container
        if qt_interactor_widget is None:
            qt_interactor_widget = self.plotter
        
        # Now sendEvent succeeds perfectly because 'qt_interactor_widget' inherits from QObject!
        if qt_interactor_widget is not None:
            # 1. Fetch the active hardware mouse pointer device context from the OS window handles
            mouse_device = QPointingDevice.primaryPointingDevice()
            # 2. Instantiate QEnterEvent using strict position-based arguments:
            # Signature: QEnterEvent(localPos, scenePos, globalPos, device)
            null_pos = QPointF(0.0, 0.0)
            fake_enter = QEnterEvent(null_pos, null_pos, null_pos, mouse_device)
            # 3. Fire events safely down the pipeline
            QCoreApplication.sendEvent(qt_interactor_widget, fake_enter)
            fake_focus = QEvent(QEvent.Type.FocusIn)
            QCoreApplication.sendEvent(qt_interactor_widget, fake_focus)
        
        # 4. Update timestamps to clear anti-prell locks
        self._menu_closed_timestamp = time.time()
        
        # 5. Re-initialize and sync the core VTK interactor pipeline
        self.plotter.iren.initialize()
        if hasattr(self.plotter.iren, 'InvokeEvent'):
            self.plotter.iren.InvokeEvent("MouseMoveEvent")
        
        # 6. Force OS window handles to release focus constraints back to main process
        if hasattr(self.plotter.iren, 'ForceFocus'):
            self.plotter.iren.ForceFocus()
        self.activateWindow()
        self.plotter.setFocus()
        
        # 7. Final release signal injection to prevent sticky mouse buttons using the clean widget
        if qt_interactor_widget is not None and hasattr(qt_interactor_widget, 'mouseReleaseEvent'):
            # Safe conversion to floating point positions required by PySide6/Qt6
            local_pos = QPointF(float(click_pos[0]), float(click_pos[1]))
            global_pos = QPointF(QCursor.pos().x(), QCursor.pos().y())
            
            # Modern PySide6 signature explicitly separating local and global pointers
            fake_release = QMouseEvent(
                QEvent.Type.MouseButtonRelease,
                local_pos,
                global_pos,
                Qt.MouseButton.RightButton,
                Qt.MouseButton.RightButton,
                Qt.KeyboardModifier.NoModifier
            )
            qt_interactor_widget.mouseReleaseEvent(fake_release)
        # Trigger an immediate graphical update pass
        self.plotter.render()

    def _change_cb_font(self):
        initial_color = QColor.fromRgbF(*self.sb_text_color)
        color = QColorDialog.getColor(initial_color, self, "Select ScalarBar Text Color")
        if not color.isValid():
            return
        self.sb_text_color = color.getRgbF()[:3]

        for title in list(self.plotter.scalar_bars.keys()):
            self.plotter.remove_scalar_bar(title)

        if self.show_scalebar.isChecked():
            self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)
            # set the color of the scalar bar title and labels to a custom color
            self.plotter.scalar_bar.GetTitleTextProperty().SetColor(self.sb_text_color)
            self.plotter.scalar_bar.GetLabelTextProperty().SetColor(self.sb_text_color)
            
    def _open_color_dialog(self, initial_color, title, target_type, actor=None):
        """Central method for opening the non-modal dialog."""
        self._color_target = {"type": target_type, "actor": actor}
        
        # We store the selected color temporarily
        self._temp_selected_color = None 
        
        dialog = QColorDialog(QColor(initial_color), self.window())
        dialog.setWindowTitle(title)

        # CHANGE: We only remember the color if OK is clicked
        dialog.colorSelected.connect(self._store_selected_color)
        
        # At the end (whether OK or Cancel was chosen), we clean up the UI 
        # and start the follow-up dialogs there
        dialog.finished.connect(self._finalize_ui)
        
        dialog.exec()

    def _store_selected_color(self, color):
        """Temporarily stores the selected color while the dialog remains open."""
        if color.isValid():
            self._temp_selected_color = color

    def _finalize_ui(self):
        """Restores GUI responsiveness and processes follow-up dialogs with a short delay."""
        # IMPORTANT: We use a 50 ms single-shot timer.
        # This gives Qt time to destroy the old dialog cleanly in the background,
        # before the code for the next dialog (QMessageBox / ColorDialog) runs.
        if self._temp_selected_color is not None:
            # We pass the function as a lambda without executing it directly
            QtCore.QTimer.singleShot(50, lambda: self._apply_selected_color(self._temp_selected_color))
        else:
            # If canceled, refresh the UI immediately
            self.plotter.render()
            self.activateWindow()
            self.plotter.setFocus()

    def _apply_selected_color(self, color):
        """Executes the actual color change after dialog 1 is closed."""
        new_hex = color.name()
        new_rgb = color.getRgbF()[:3]
        
        if self._color_target["type"] == "orbital":
            actor = self._color_target["actor"]
            actor.GetProperty().SetColor(new_rgb)
            idx = getattr(actor, "_orbital_index", None)
            if idx == 0: self.color_pos = new_rgb
            elif idx == 1: self.color_neg = new_rgb
            try:
                actor.GetMapper().GetInput().field_data["chosen_color"] = [new_hex]
            except: pass
            
        elif self._color_target["type"] == "background":
            msg = QMessageBox(self)
            msg.setWindowTitle("Background Style")
            msg.setText("Select second color for gradient?")
            msg.setStandardButtons(QMessageBox.Yes | QMessageBox.No)
            msg.setDefaultButton(QMessageBox.No)
            
            if msg.exec() == QMessageBox.Yes:
                # Nothing blocks here anymore, because the 50 ms timer already cleaned up the UI!
                color_top = QColorDialog.getColor(QColor("white"), self, "Select top color for gradient")
                if color_top.isValid():
                    self.plotter.set_background(new_hex, top=color_top.name())
            else:
                self.plotter.set_background(new_hex)
        
        # Reset for the next click and reactivate the UI
        self._temp_selected_color = None
        self.plotter.render()
        self.activateWindow()
        self.plotter.setFocus()
    
    def _change_orbital_color(self, actor):
        rgb = actor.GetProperty().GetColor()
        initial_color = QColor.fromRgbF(*rgb).name()
        self._open_color_dialog(initial_color, "Select Orbital Color", "orbital", actor)
    
    def _change_background_color(self):
        bg_color = pv.Color(self.plotter.background_color).name
        self._open_color_dialog(bg_color, "Select Background Color", "background")
    ###### Image
    def save_image(self):
        f_name = f"{self.data_.name.split('.')[0]}"
        filename, _ = QFileDialog.getSaveFileName(
                    None, "Save Image", f"{f_name}.png", "PNG (*.png);;JPEG (*.jpg *.jpeg);;TIFF (*.tiff *.tif)"
                    )
        if not filename: 
            return
        try:
            self.plotter.screenshot(filename)
            self.lineEdit.setText(f"✅ Image saved: {filename}")
        except Exception as e:
            self.lineEdit.setText(f"❌ Error saving image: {e}")

    def copy_image(self):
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
            self.lineEdit.setText(f"✅ 3D View (without axes) copied to clipboard")
        
        except Exception as e:
            self.lineEdit.setText(f"❌ Failed to copy image: {str(e)}")
        
    ###### Export
    def export(self, mode='mp4'):

        f_name = f"{self.data_.name.split('.')[0]}"
        if mode == 'bld':
            header = "Export Blender *.glb"
            fname = "blender (*.glb)"
            ext = '.glb'
        elif mode == 'pov':
            header = "Export POVRay *.inc"
            fname = "POVRay (*.inc)"
            ext = '.inc'
        elif mode == 'mp4':
            header = "Export Video *.mp4"
            fname = "mp4 (*.mp4)"
            ext = '.mp4'
        filename, _ = QFileDialog.getSaveFileName(
                    None, header, f"{f_name}{ext}", fname
                    )
        if not filename: 
            return

        path_obj = Path(filename)
        

        # reset Flag:
        self.abort_export = False # abort option for non Thread-Worker tasks

        length = len(self.data_.atom_points)
        real_mask = np.array(self.data_.atom_types[0]) > 0

        if self.data_.bdf_type == 'nics':
            nics_grid = self.box_nics_grid.currentText()
            nics_type = self.box_nics_type.currentText()
            if nics_grid == 'bq_zmat':
                scale = self.tensor_scaling.value()

        if mode == 'bld':
            script_base = f"{path_obj.stem}_import_and_animate.py"
            script_name = path_obj.with_name(script_base)
            sb = f"{path_obj.stem}_scalebar.glb"
            sb_name = path_obj.with_name(sb)
            # Setup the progress bar for the synchronous export loop
            self.progressBar.setVisible(True)
            self.abort.setVisible(True)
            self.progressBar.setRange(0, length)
            self.progressBar.setValue(0)
                                
            if self.data_.bdf_type in {'nics', 'esp', 'spin-m'}:
                if self.data_.bdf_type == 'nics':
                    mode = nics_type
                else:
                    mode = self.data_.bdf_type
                v_min_final=self.min
                v_max_final=self.max
                # Scalabar
                cb_pl = pv.Plotter(off_screen=True)
                
                cb_group = self.create_3d_colorbar_group(v_min_final, v_max_final, mode, self.color)
                for mesh, base_name, kwargs in cb_group:
                    cb_pl.add_mesh(mesh, name=base_name, **kwargs)
                try:
                    cb_pl.export_gltf(sb_name)
                    self.lineEdit.setText(f"✅ Scalebar written: {sb}")
                except Exception as e:
                    self.lineEdit.setText(f"❌ Error writing Scalebar: {e}")
                finally:
                    cb_pl.close()
                    cb_pl.deep_clean()

            # Trajectory Export
            pl = pv.Plotter(off_screen=True) # one plotter for all frames
            try:
                for i in range(length):
                    # === THE SYNCHRONOUS SAFTEY NET ===
                    # If the user clicked the abort button, processEvents() caught it,
                    # and we can break the loop instantly!
                    if getattr(self, 'abort_export', False):
                        deleted_files = []
                        for f_path in (filename, sb_name, script_name):
                            if f_path and os.path.exists(f_path):
                                try:
                                    os.remove(f_path)
                                    deleted_files.append(os.path.basename(f_path))
                                except Exception as e:
                                    self.lineEdit.setText(f"❌ Could not delete temporary file {f_path}: {e}")
                        
                        self.lineEdit.setText(f"⚠️ Blender Export aborted. Safely deleted: {', '.join(deleted_files)}")
                        return  # Clean exit
                    
                    comb_mesh = self.draw_mol_bld(self.data_.atom_points[i][real_mask], self.data_.atom_types[i][real_mask], cpk_colors)
                    pl.add_mesh(comb_mesh, name=f"mol_{i:03d}", scalars="RGB", rgb=True, smooth_shading=True)

                    if self.data_.bdf_type == 'nics':
                        if nics_type in {'zz', 'iso'}:
                            nics_surf, scalar_title, _, _, _ = plot_nics_data(self.data_.atom_types[i], self.data_.atom_points[i], 
                                    nics_grid, nics_type, self.data_.tensor_list[i], self.data_.nics_iso[i])
                        elif nics_type in {'ellipsoid', 'dumbbell'}:
                            rep_type = nics_type
                            visual_obj, _, _ = plot_tensor(self.data_.atom_types[i], self.data_.atom_points[i], 
                                                                self.data_.tensor_list[i], rep_type, scale)
                            meshes_to_combine = [mesh for mesh in visual_obj]
                            nics_surf = meshes_to_combine[0].merge(meshes_to_combine[1:])
                            scalar_title="NICS_Tensor"
                    
                        if nics_grid in ['plane', 'radial']:
                    
                            # 1. Convert the StructuredGrid plane into a clean PolyData mesh
                            poly_plane = nics_surf.extract_surface(algorithm='dataset_surface')
                    
                            # 2. Compute the exact out-of-plane normal vector of your slice
                            # This ensures we extrude perfectly perpendicular to the plane angle!
                            # (Fallback to Z-axis if normals are not pre-calculated)
                            if "Normals" not in poly_plane.point_data:
                                poly_plane.compute_normals(inplace=True, cell_normals=False)
                    
                            mean_normal = np.mean(poly_plane.point_data["Normals"], axis=0)
                    
                            # 3. FIX: Extrude the flat sheet by a tiny fraction (0.005 Angstrom)
                            # This creates an ultra-thin volumetric wafer with a true top and bottom face.
                            # VTK cannot collapse this in the GLTF stream, forcing color tags on BOTH sides!
                            export_surface = poly_plane.extrude(vector=mean_normal * 0.005, capping=True)
                    
                        elif nics_grid in ['ellipsoid', 'iso', 'bq_zmat']:
                            # Extract the volumetric surface mesh (RBF shell or Inertia Ellipsoid)
                            # === THE DEFINITIVE OUTSIDE-OUT MESH FIX ===
                            # 1. Create a deep memory copy to ensure the interactive live-GUI remains completely untouched
                            export_surface = nics_surf.copy(deep=True)
                    
                            # 2. Triangulate all faces and merge duplicate vertices to clean up topological noise in RAM
                            # This converts the parametric grid into a flawless, unified triangular surface mesh
                            export_surface = export_surface.triangulate()
                            export_surface = export_surface.clean()
                    
                            # 3. Compute high-precision geometric surface normals on both cell and point datasets
                            export_surface.compute_normals(cell_normals=True, point_normals=True, inplace=True)
                    
                            # 4. CRITICAL GRAPHICS TRICK: Invert the surface normal vectors by 180 degrees!
                            # This forces the mathematical front faces to point OUTWARDS into space, ensuring that 
                            # Blender correctly intercepts lighting rays on the outer shell rather than rendering it inside-out.
                            #export_surface.flip_normals()
                            export_surface.flip_faces(inplace=True)
                    
                        mesh_args = {
                            "mesh":export_surface,
                            "scalars":scalar_title,
                            "cmap":self.color, 
                            "clim":[v_min_final, v_max_final], 
                            "opacity":self.opacity,
                            "smooth_shading":True
                        }
                        pl.add_mesh(name=f"surf_{i:03d}", **mesh_args)

                    elif self.data_.bdf_type in {'esp', 'spin-m'}:
                        esp_mesh = self._unpack_mesh(self.data_.surfaces[i], scalar_name="Scalar")
                        pl.add_mesh(esp_mesh, name=f"esp_{i:03d}", scalars="Scalar",
                            cmap=self.color, clim=[v_min_final, v_max_final], opacity=self.opacity)

                    elif self.data_.bdf_type in {'mo', 'spin'}:
                        surf_entry = self.data_.surfaces[i]
                        m1 = self._unpack_mesh(surf_entry["pos"])
                        m2 = self._unpack_mesh(surf_entry["neg"])
                        pl.add_mesh(m1, name=f"orb_pos_{i:03d}", color=self.color_pos)
                        pl.add_mesh(m2, name=f"orb_neg_{i:03d}", color=self.color_neg)
                        pl.add_mesh(pv.PolyData([0.0, 0.0, 0.0]), name=f"esp{i:03d}")

                    # Update the progress bar value live
                    self.progressBar.setValue(i + 1)
                    self.progressBar.setFormat(f"Writing Blender Frame {i+1} of {length}...")
                    
                    # === THE LIFESAVING UI REFRESH ===
                    # Forces Qt to repaint the progress bar instantly without locking the GUI!
                    QtWidgets.QApplication.processEvents()
                
                # 4. EXPORT
                pl.export_gltf(filename)
                pl.close()
                self.lineEdit.setText(f"\nDone! One-file GLB written to {filename}")
                
                # 5. SCRIPT GENERATION
                try:
                    if self.data_.bdf_type in {'nics', 'esp', 'spin-m'}:
                        self.generate_blender_script_esp_one(script_name)
                    elif self.data_.bdf_type in {'mo', 'spin'}:
                        self.generate_blender_script_one(script_name)
                    self.lineEdit.setText(f"Setup and Animate Blender-Script written: {script_name}")
                except Exception as e:
                    self.lineEdit.setText(f"Error writing Setup Script: {e}")
                self.lineEdit.setText(f"✅ Blender animation sequence successfully exported!")
            
            except Exception as e:
                self.lineEdit.setText(f"❌ Blender export failed: {e}")
            finally:
                # Final success message in any case
                self.progressBar.setRange(0, 100)
                self.progressBar.setValue(0)
                self.progressBar.setVisible(False)
                self.abort.setVisible(False)
                pl.close()
                pl.deep_clean()
        
        elif mode == 'pov':
            obj_name = path_obj.stem  # Descriptive name for the array inside the .inc code
        
            # Setup the progress bar for the synchronous export loop
            self.progressBar.setVisible(True)
            self.abort.setVisible(True)
            self.progressBar.setRange(0, length)
            self.progressBar.setValue(0)

            plotter = pv.Plotter(off_screen=True)
            # Call header function (writes the array declarations)
            try: 
                if self.data_.bdf_type in {'nics', 'esp', 'spin-m'}:
                    if self.data_.bdf_type == 'nics':
                        execution_type = nics_type
                    else:
                        execution_type = self.data_.bdf_type
                    cmap = self.color
                    v_min_final=self.min
                    v_max_final=self.max

                if self.data_.bdf_type == "mo":
                    self.header_mo(self.color_pos, self.color_neg, filename, obj_name, length, self.opacity)
                elif self.data_.bdf_type == "esp":
                    self.header_esp(filename, obj_name, length, self.opacity)
                    self.export_pov_colorbar(filename, cmap, [v_min_final, v_max_final], execution_type)
                elif self.data_.bdf_type == "spin":
                    self.header_spin(self.color_pos, self.color_neg, filename, obj_name, length, self.opacity)
                elif self.data_.bdf_type == "spin-m":
                    self.header_spin_mapped(filename, obj_name, length, self.opacity)
                    self.export_pov_colorbar(filename, cmap, [v_min_final, v_max_final], execution_type)
                elif self.data_.bdf_type == "nics":
                    self.header_esp(filename,obj_name, length, self.opacity)
                    self.export_pov_colorbar(filename, self.color, [v_min_final, v_max_final], nics_type)
                self.header_mol(filename) # export atom and bond section

                    # Loop over all frames and update the UI interactively
                for i in range(length):
                    # === THE SYNCHRONOUS SAFTEY NET ===
                    # If the user clicked the abort button, processEvents() caught it,
                    # and we can break the loop instantly!
                    if getattr(self, 'abort_export', False):
                        # Forcefully delete the half-written *.inc file from disk
                        if filename and os.path.exists(filename):
                            try:
                                os.remove(filename)
                            except Exception as e:
                                self.lineEdit.setText(f"❌ Could not delete temporary POVRay *.inc file: {e}")
                        self.lineEdit.setText(f"⚠️ POVRay Export aborted. ℹ️ Unfinished animation file safely deleted: {filename}")
                        return  # Clean exit

                    plotter.clear_actors()
                    self.export_pov_mol(self.data_.atom_points[i][real_mask], self.data_.atom_types[i][real_mask], cpk_colors=cpk_colors,
                                        filename=filename, idx=i)
                    
                    if self.data_.bdf_type in {'nics', 'esp', 'spin-m'}:

                        if self.data_.bdf_type == 'nics':
                            if nics_type in {'zz', 'iso'}:
                                nics_surf, scalar_title, _, _, _ = plot_nics_data(self.data_.atom_types[i], self.data_.atom_points[i], 
                                            nics_grid, nics_type, self.data_.tensor_list[i], self.data_.nics_iso[i])
                            elif nics_type in {'ellipsoid', 'dumbbell'}:
                                rep_type = nics_type
                                visual_obj, _, _ = plot_tensor(self.data_.atom_types[i], self.data_.atom_points[i], 
                                                                    self.data_.tensor_list[i], rep_type, scale)
                                meshes_to_combine = [mesh for mesh in visual_obj]
                                nics_surf = meshes_to_combine[0].merge(meshes_to_combine[1:])
                                scalar_title="NICS_Tensor"
                            mesh_args = {
                                "mesh":nics_surf,
                                "scalars":scalar_title,
                                "cmap":self.color, 
                                "clim":[v_min_final, v_max_final], 
                                "opacity":self.opacity,
                                "smooth_shading":True
                                }
                            nics_mesh = plotter.add_mesh(**mesh_args)
                            self.export_pov_esp(nics_mesh, filename=filename,object_name=obj_name, 
                                                                    cmap_name=self.color, clim=[v_min_final,v_max_final],idx=i)
                        elif self.data_.bdf_type in {'esp', 'spin-m'}:
                            esp_mesh = self._unpack_mesh(self.data_.surfaces[i], scalar_name="Scalar")
                            esp_actor = plotter.add_mesh(esp_mesh, scalars="Scalar", cmap=self.color,
                                                        clim=[v_min_final, v_max_final], opacity=self.opacity, smooth_shading=True)
                            self.export_pov_esp(esp_actor, filename=filename, object_name=obj_name,
                                                cmap_name=self.color, clim=[v_min_final, v_max_final], idx=i)

                    elif self.data_.bdf_type in {"mo", "spin"}:
                        surf_entry = self.data_.surfaces[i]
                        mesh1 = self._unpack_mesh(surf_entry.get("pos"))
                        mesh2 = self._unpack_mesh(surf_entry.get("neg"))
                        self.export_pov_mo(mesh1, mesh2, filename=filename, object_name=obj_name, idx=i)
                            
                    # Update the progress bar value live
                    self.progressBar.setValue(i + 1)
                    self.progressBar.setFormat(f"Writing POV-Ray Frame {i+1} of {length}...")
                    
                    # === THE LIFESAVING UI REFRESH ===
                    # Forces Qt to repaint the progress bar instantly without locking the GUI!
                    QtWidgets.QApplication.processEvents()
                
                # Final success message after the loop successfully finishes
                self.lineEdit.setText(f"✅ POV-Ray animation sequence successfully exported!")
            except Exception as e:
                self.lineEdit.setText(f"❌ POV-Ray export failed: {e}")
            finally:
                # Final success message in any case
                self.progressBar.setRange(0, 100)
                self.progressBar.setValue(0)
                self.progressBar.setVisible(False)
                self.abort.setVisible(False)
                plotter.close()
                plotter.deep_clean()

        elif mode == 'mp4':
            # 1. Load imageio ffmpeg plugin
            try:
                import imageio.plugins.ffmpeg
            except ImportError:
                pass

            # 2. Point imageio to bundled ffmpeg binary (critical for macOS & Windows)
            try:
                import imageio_ffmpeg
                os.environ["IMAGEIO_FFMPEG_EXE"] = imageio_ffmpeg.get_ffmpeg_exe()
            except Exception:
                if platform.system() in ("Darwin", "Windows"):
                    QMessageBox.critical(self, "Export Error", "Bundled FFmpeg binary not found.")
                    return

            plotter = self.plotter
            fps = self.spin_fps.value()
            qual = self.spin_quality.value()
            sys_platform = platform.system()
            is_linux = (sys_platform == "Linux")
            msg = ""

            if (sys_platform != "Darwin") and qual > 8:
                qual = 8
                msg = " (quality capped at 8 for cross-platform compatibility)"
                self.lineEdit.setText("⚠️ Quality parameter reduced to '8' for cross-platform compatibility")

            if sys_platform == "Darwin":
                # 3. Start Movie-Writer on macOS
                plotter.open_movie(filename, framerate=fps, quality=qual, macro_block_size=1)
            else:
                # Activate OpenGL context & render synchronously before reading image dimensions
                plotter.render_window.MakeCurrent()
                plotter.render_window.Render()
                h, w, _ = plotter.image.shape
                w_target, h_target = w // 2 * 2, h // 2 * 2
                plotter.open_movie(
                    filename,
                    framerate=fps,
                    quality=qual,
                    macro_block_size=None,
                )

            # ProgressBar
            self.progressBar.setVisible(True)
            self.abort.setVisible(True)
            self.progressBar.setFormat("Video Export started... %p%")
            self.progressBar.setRange(0, length)

            self.autoscale.setChecked(False)
            self._is_exporting = True

            if is_linux:
                plotter.setUpdatesEnabled(False)

            try:
                # 4. Iterate through frames
                for i in range(length):
                    if is_linux:
                        plotter.suppress_rendering = True

                    try:
                        plotter.clear_actors()

                        # === THE SYNCHRONOUS SAFETY NET ===
                        if getattr(self, 'abort_export', False):
                            if hasattr(plotter, 'mwriter') and plotter.mwriter is not None:
                                try:
                                    plotter.mwriter.close()
                                except Exception as e:
                                    self.lineEdit.setText(f"❌ Safe movie closure warning: {e}")

                            if filename and os.path.exists(filename):
                                try:
                                    os.remove(filename)
                                    self.lineEdit.setText(f"⚠️ MP4 Export aborted. Unfinished animation file safely deleted: {os.path.basename(filename)}")
                                except Exception as e:
                                    self.lineEdit.setText(f"⚠️ MP4 Export aborted. Could not delete temporary MP4 file: {e}")

                            self.progressBar.setRange(0, 100)
                            self.progressBar.setValue(0)
                            self.progressBar.setVisible(False)
                            self.abort.setVisible(False)
                            self._redraw_and_render(self.data_)
                            return

                        self.id = i

                        # Update the step_view to reflect the current frame in the GUI
                        idx = self.step_model.index(i, 0)
                        self.step_view.setCurrentIndex(idx)
                        self.step_view.scrollTo(idx)

                        # Calls your existing plot method untouched!
                        self.plot(reset=False)
                    finally:
                        if is_linux:
                            plotter.suppress_rendering = False

                    if sys_platform == "Darwin":
                        plotter.write_frame()
                    else:
                        plotter.render_window.MakeCurrent()
                        plotter.render_window.Render()
                        current_img = plotter.image
                        current_img = current_img[:h_target, :w_target]
                        plotter.mwriter.append_data(current_img)

                    # GUI Update
                    self.progressBar.setValue(i + 1)
                    QtWidgets.QApplication.processEvents()

            finally:
                self._is_exporting = False
                if is_linux:
                    plotter.setUpdatesEnabled(True)
                    plotter.update()

            # 5. Finish
            try:
                if hasattr(plotter, 'mwriter') and plotter.mwriter:
                    plotter.mwriter.close()
                else:
                    plotter.close()
                    plotter.render()
                self.lineEdit.setText(f"✅ MP4 Export completed.{msg}")
            except Exception as e:
                self.lineEdit.setText(f"❌ Error during MP4 Export: {e}")
            finally:
                # reset mwriter to reactivate make_flicker_free
                plotter.mwriter = None

            self.progressBar.setVisible(False)
            self.abort.setVisible(False)
            self._redraw_and_render(self.data_)

    def abort_clicked(self):
        self.abort_export = True

#############
    def file_select(self, current, previous=None):
        if not current.isValid():
            return

        # init
        self.plotter.set_background("#19135BED")
        self.sb_text_color = (0.5, 0.5, 0.5)
        
        self.nics_box.setVisible(False)
        self.cmap_box.setVisible(False)
        self.tensor_scaling.setVisible(False)
        self.label_7.setVisible(False)
        
        row = current.row()
        key = self.bdf_keys[row]
        self.data_ = self.bdf_dict[key]
        self.id = 0

        with QtCore.QSignalBlocker(self.autoscale):
            self.autoscale.setChecked(True)
        self.c_min.clear()
        self.c_max.clear()

        # 1. Block Signals of the ComboBoxes while populating (to prevent unnecessary plotting!)
        b_type = getattr(self.data_, 'bdf_type', 'nics')
        with QtCore.QSignalBlocker(self.box_nics_grid), QtCore.QSignalBlocker(self.box_nics_type):
            self.box_nics_grid.clear()
            self.box_nics_type.clear()

            if b_type == 'nics':
                self.nics_box.setVisible(True)
                grid_val = getattr(self.data_, 'grid_topology', '')
                self.box_nics_grid.addItems([grid_val])
                self.box_nics_grid.setCurrentText(grid_val)
                self._populate_nics_type(grid_val)
                if self.data_.grid_topology == 'bq_zmat':
                    self.tensor_scaling.setVisible(True)
                    self.label_7.setVisible(True)

            if b_type in {'nics', 'esp', 'spin-m'}:
                self.cmap_box.setVisible(True)

        # 2. Set the step_model with the correct number of steps based on the data
        #    update the step_view to select the first step (index 0) and trigger the plot update.
        strings = [f"step: {i}" for i in range(len(self.data_.atom_points))]
        self.step_model.setStringList(strings)
        
        if strings:
            first_index = self.step_model.index(0, 0)
            selection_model = self.step_view.selectionModel()
            # in case the first row was already selected, we force a re-selection to ensure the plot updates correctly.
            was_row_zero = (selection_model.currentIndex().row() == 0)
            selection_model.select(first_index, QtCore.QItemSelectionModel.SelectionFlag.ClearAndSelect)
            selection_model.setCurrentIndex(first_index, QtCore.QItemSelectionModel.SelectionFlag.Current)
            if was_row_zero:
                self.plot()

    def step_select(self, current, previous=None):
        if getattr(self, '_is_exporting', False) or not current.isValid():
            return
        self.id = current.row()
        self.plot()

    def _populate_nics_type(self, value):
        """populates box_nics_type without side effects."""
        self.box_nics_type.clear()
        if value in {'ellipsoid', 'plane', 'radial', 'iso'}:
            items = ['iso', 'zz']
        elif value == 'bq_zmat':
            items = ['ellipsoid', 'dumbbell']
        else:
            items = ['']
        self.box_nics_type.addItems(items)
        self.box_nics_type.setCurrentText(items[0])

    def nics_grid_changed(self, value):
        if not value:  # ignores empty intermediate states (.clear())
            return
        with QtCore.QSignalBlocker(self.box_nics_type):
            self._populate_nics_type(value)
        self.plot()

    def nics_type_changed(self, value):
        if not value:  # ignores empty intermediate states (.clear())
            return
        self.plot()

    def tensor_scaling_changed(self):
        self.plot(reset=False)

    def plot(self, reset=True):
        self.orb_mesh = []
        self.ESP_mesh = None

        if self.data_.bdf_type == 'nics':
            self.current_mode = 'nics'
            surf = self.box_nics_grid.currentText()
            mode = self.box_nics_type.currentText()

            if surf != 'bq_zmat':
                self.nics_mode = surf
                self.nics_plane, self.nics_scalar, self.min, self.max, _ = plot_nics_data(self.data_.atom_types[self.id], self.data_.atom_points[self.id], 
                            surf, mode, self.data_.tensor_list[self.id], self.data_.nics_iso[self.id])
                title = f"NICS iso [ppm]" if mode == 'iso' else f"NICS {mode} [ppm]"
                
            elif surf == 'bq_zmat':
                self.nics_mode = 'ellipsoid'
                scale = self.tensor_scaling.value()
                rep_type = mode
                visual_obj, self.min, self.max = plot_tensor(self.data_.atom_types[self.id], self.data_.atom_points[self.id], 
                                            self.data_.tensor_list[self.id], rep_type, scale)
                meshes_to_combine = [mesh for mesh in visual_obj]
                title = f"NICS Tensor [ppm]"
                
                self.nics_plane = meshes_to_combine[0].merge(meshes_to_combine[1:])
                self.nics_scalar = "NICS_Tensor"

            self.mesh_args = self.prep_esp(self.min, self.max, self.nics_plane, self.nics_scalar, title)
            self.ESP_mesh = self.nics_plane

        elif self.data_.bdf_type in {'esp', 'spin-m'}:

            surf_entry = self.data_.surfaces[self.id]
        
            esp_mesh = self._unpack_mesh(surf_entry, scalar_name="Scalar")

            if esp_mesh is not None:
                total_esp = esp_mesh.point_data["Scalar"]
                v_max = np.max(total_esp)
                v_min = np.min(total_esp)
                self.mesh_args = self.prep_esp(v_min, v_max, esp_mesh, "Scalar")
                self.ESP_mesh = esp_mesh
                self.current_mode = "esp"

        elif self.data_.bdf_type in {'mo', 'spin'}:

            use_pbr = (self.metallic > 0.0) or (self.roughness > 0.0)
            self.mesh_args={
                "smooth_shading":True,
                "split_sharp_edges":True,
                "opacity":self.opacity, 
                "pbr":use_pbr,                   # activate PBR 
                "metallic":self.metallic,        # Metallic
                "roughness":self.roughness,      # Gloss-factor
                "smooth_shading":True
            }
            if use_pbr:
                self.mesh_args["ambient"] = 0.0
                self.mesh_args["diffuse"] = 1.0

            for light in self.plotter.renderer.lights:
                light.intensity = 0.51 if use_pbr else 0.5

            surf_entry = self.data_.surfaces[self.id]

            mesh_pos = self._unpack_mesh(surf_entry.get("pos"))
            mesh_neg = self._unpack_mesh(surf_entry.get("neg"))
            
            if mesh_pos is not None:
                self.orb_mesh.append(mesh_pos)
            if mesh_neg is not None:
                self.orb_mesh.append(mesh_neg)
                
            self.current_mode = "orbital"

        self._redraw_and_render(self.data_, reset=reset)

##### Play/Pause
    def next_frame(self, dir=1):  # used for Animation
        if not self.data_ or not self.data_.atom_points:
            return

        max_rows = len(self.data_.atom_points)
        
        # 1. Aktuellen Index aus step_view holen (Fallback auf self.id)
        current_idx = self.step_view.currentIndex()
        current_row = current_idx.row() if current_idx.isValid() else getattr(self, 'id', 0)

        # 2. Nächsten Index berechnen (Endlosschleife)
        next_row = (current_row + dir) % max_rows
        self.id = next_row

        # 3. Auswahl und Markierung im step_view synchronisieren
        new_index = self.step_model.index(next_row, 0)
        selection_model = self.step_view.selectionModel()
        selection_model.select(new_index, QtCore.QItemSelectionModel.SelectionFlag.ClearAndSelect)
        selection_model.setCurrentIndex(new_index, QtCore.QItemSelectionModel.SelectionFlag.Current)
        self.step_view.scrollTo(new_index)
        
    def play_clicked(self): # Play/Pause 
        if not self.data_:
            return
        if self.is_playing_0:
            self.animation_timer_0.stop()
            self.is_playing_0 = False
        else:
            if self.autoscale.isChecked():
                with QtCore.QSignalBlocker(self.autoscale):
                    self.autoscale.setChecked(False)
            self.animation_timer_0.start(50)
            self.is_playing_0 = True
    def next_animation_frame_0(self):
        self.next_frame()
    def prev_animation_frame_0(self):
        self.next_frame(dir=-1)

##################
    def _redraw_and_render(self, data, reset=True, clear=True):
        
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<1:
            return  # Absolute failsafe: there is no molecule loaded!
        plotter = self.plotter
        # save camera position 
        if not reset: saved_cpos = self.plotter.camera_position

        #if clear and self.tabWidget.currentIndex() !=1: plotter.clear_actors()
        if clear: plotter.clear_actors()
        if not hasattr(self,'rosa_highlight_ids'): self.rosa_highlight_ids=[]
        if not hasattr(self,'highlight_ids'): self.highlight_ids=[] 
        
        visual_objects = draw_mol(
            data.atom_points[self.id], 
            data.atom_types[self.id], 
            show_bq = False,
            show_atoms=True,
            is_gpaw=data.is_gpaw
        )
        
        for mesh, args in visual_objects:
            plotter.add_mesh(mesh, smooth_shading=True,reset_camera=reset, **args)

        if self.orb_mesh is not None:
            mesh_args = self.mesh_args
            for i in range(len(self.orb_mesh)):
                mesh = self.orb_mesh[i]
                if mesh.n_points == 0:
                    continue 
                # first mesh is positive orbital lobe
                current_color = self.color_pos if i == 0 else self.color_neg
                clean_args = args.copy() if args else {}
                clean_args.pop('color', None)
                actor = self.plotter.add_mesh(mesh, color=current_color, **mesh_args, **clean_args)
                actor._is_orbital = True
                actor._is_surface = True
                actor._orbital_index = i 

        if self.ESP_mesh is not None:
            # 1. Check and clear existing scalar bars to prevent duplicate or frozen actors
            if hasattr(self, 'plotter') and hasattr(self.plotter, 'scalar_bars') and len(self.plotter.scalar_bars) > 0:
                self.plotter.remove_scalar_bar()
            # 2. Extract and modify the mesh arguments
            mesh_args = self.mesh_args.copy()  # Create a copy to prevent overriding original settings
            # FORCE PyVista to suppress its automatic scalar bar generation!
            mesh_args['show_scalar_bar'] = False 
            # 3. Re-add the 3D surface mesh safely
            self.ESP_mesh = self.plotter.add_mesh(**mesh_args)
            self.ESP_mesh._is_surface = True
            # 4. Freshly mount the scalar bar ONLY if the checkbox is actively checked
            if self.show_scalebar.isChecked():
                self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)
                # set the color of the scalar bar title and labels to a custom color
                self.plotter.scalar_bar.GetTitleTextProperty().SetColor(self.sb_text_color)
                self.plotter.scalar_bar.GetLabelTextProperty().SetColor(self.sb_text_color)

        if 'saved_cpos' in locals() and saved_cpos is not None:
            try: 
                # Here we override any drift calculated by VTK
                self.plotter.camera_position = saved_cpos     
            except:
                pass    
            # Prevents VTK from jittering the clipping plane on the subsequent render
            self.plotter.camera.reset_clipping_range()

        plotter.render()

##### POV Export
    def header_mo(self, rgb_pos,rgb_neg,o_file, obj_name, length,trans):
        if isinstance(rgb_pos, str):
            # QColor supports 6-digit (#RRGGBB) and 8-digit (#RRGGBBAA) hex strings directly!
            # Caution: Qt interprets 8-digit hex as #AARRGGBB, whereas PyVista/CSS uses #RRGGBBAA:
            hex_pos = rgb_pos[:7] if len(rgb_pos) == 9 else rgb_pos
            rgb_pos = QColor(hex_pos).getRgbF()[:3]
        else:
            rgb_pos = rgb_pos

        if isinstance(rgb_neg, str):
            hex_neg = rgb_neg[:7] if len(rgb_neg) == 9 else rgb_neg
            rgb_neg = QColor(hex_neg).getRgbF()[:3]
        else:
            rgb_neg = rgb_neg

        with open(o_file, 'w') as f:
            f.write(f"""\
// ---- created with OrbVista by Dr. Tobias Schulz
// ---- MO Cube Object Object: #include "{o_file}" in povray
// ---- use "object{{{obj_name}[i]}}" in code
//declare molecule object array
#declare {obj_name} = array[{length+1}];
// ---- declare Variables
//
// ---- Orbital Mesh Section
// transparency and color
#declare trans = {trans}; 
#declare color_pos = rgb <{rgb_pos[0]:.3f}, {rgb_pos[1]:.3f}, {rgb_pos[2]:.3f}>;
#declare color_neg = rgb <{rgb_neg[0]:.3f}, {rgb_neg[1]:.3f}, {rgb_neg[2]:.3f}>;
// 1. defined presets for orbital finishes
#declare Fin_Std      = finish {{ phong 0.3 ambient 0.2 diffuse 0.6 }}
#declare Fin_Glassy   = finish {{ phong 0.9 specular 0.8 reflection 0.1 roughness 0.001 }}
#declare Fin_Metallic = finish {{ phong 0.5 metallic 0.7 brilliance 2.0 diffuse 0.3 }}
#declare Fin_Matte    = finish {{ phong 0.0 ambient 0.1 diffuse 0.8 }}
// 2. select active orbital finish
#declare OrbFinish = Fin_Glassy; 
        """)

    def header_esp(self, o_file,obj_name, length,trans):
        with open(o_file, 'w') as f:
            f.write(f"""\
// ---- created with OrbVista by Dr. Tobias Schulz
// ----  MO Cube Object Object: #include "{o_file}" in povray
// ---- use "object{{{obj_name}[i]}}" in code
// Scalar_Bar is also available as "Colorbar"
//declare molecule object array
#declare {obj_name} = array[{length+1}];
// ---- declare Variables
//
//ESP Mesh Section Transparency
#declare trans = {trans}; 
        """)

    def header_spin(self, rgb_pos,rgb_neg,filename, object_name, length,trans):
        with open(filename, 'w') as f:
            f.write(f"""\
// ---- created with OrbVista by Dr. Tobias Schulz
// Spin Density Object Object: #include "{filename}" into povray
//use "object{{{object_name}}}" in code
//declare molecule object array
#declare {object_name} = array[{length+1}];
// ---- declare Variables
//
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

    def header_spin_mapped(self, filename, object_name, length, trans=0.66):
        with open(filename, 'w') as f:
            f.write(f"""\
// ---- created with OrbVista by Dr. Tobias Schulz
// Mapped Spin Density Object: #include "{filename}" into povray
// use "object{{{object_name}}}" in code
// Scalar_Bar is also available as "Colorbar"
//declare molecule object array
#declare {object_name} = array[{length+1}];
//---- declare Variables
//
#declare trans = {trans}; //Mesh Transparency
//
        """)

    def header_mol(self, o_file):
        with open(o_file, 'a') as f:
            f.write(f"""\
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
        """)

    def export_pov_colorbar(self, filename, cmap_name, clim, type, height=2.0, radius=0.08):
        """
        Creates Cylinder/Legend for ColorMapping v_min/v_max.
        """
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
            if type == "esp": title = "ESP(Hartree)"
            elif type == "spin-m": title = "Spindensity (au)"
            elif type == "zz": title = "NICS_zz (ppm)"
            elif type == "iso": title = "NICS_iso (ppm)"
            elif type in {'dumbbell', 'ellipsoid'}: title = "NICS Tensor [ppm]"
            else: title = "Title"
            label_legend = f'text {{ ttf "{font_name}" "{title}" 0.05, 0 pigment {{ rgb 1 }} finish {{ ambient 1 diffuse 0 }} scale 0.35 }}'

            # 3. Combine Cylinder and Text Label
            f.write("#declare Colorbar = union {\n")
            f.write("  object { Bar }\n")
            f.write(f"  object {{ {label_min} translate <{text_offset_x}, 0, 0> }}\n")
            f.write(f"  object {{ {label_max} translate <{text_offset_x}, {height - 0.2}, 0> }}\n")
            f.write(f"  object {{ {label_legend} translate <0, {height + 0.4}, 0> }}\n")
            f.write("}\n")
 
    def export_pov_esp(self, mesh,filename="test.inc", object_name="name", 
                    cmap_name="bwr", clim=[-0.02,0.02], idx=0):
        # 1. prepare Mesh Object
        mesh=mesh.mapper.dataset
        mesh = mesh.triangulate()
        verts = mesh.points
        faces = mesh.faces.reshape(-1, 4)[:, 1:]
        
        # 2. calculate colors (mapping of ESP values)
        # esp values in mesh.active_scalars 
        scalars = mesh.active_scalars
        norm = plt.Normalize(vmin=clim[0], vmax=clim[1])
        colormap = colormaps.get_cmap(cmap_name)
        
        # RGB colors for each Vertex (0.0 to 1.0 for POV-Ray)
        colors = colormap(norm(scalars))[:, :3] 

        # Calculate Normals in PyVista
        mesh = mesh.compute_normals(cell_normals=False, point_normals=True)
        normals = mesh.point_data["Normals"]

        with open(filename, 'a') as f:
            f.write(f"#declare MeshObject_{idx} = mesh2 {{\n")
            
            # Vertices
            f.write("  vertex_vectors {\n")
            f.write(f"    {len(verts)},\n")
            for v in verts:
                f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
            f.write("  }\n")

            # Normal Vectors
            f.write("  normal_vectors {\n")
            f.write(f"    {len(normals)},\n")
            for n in normals:
                f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
            f.write("  }\n")
            
            # Textures (Color per Vertex)
            f.write("  texture_list {\n")
            f.write(f"    {len(verts)},\n")
            for c in colors:
                # define Texture for each point
                f.write(f"    texture {{ pigment {{ color rgb <{c[0]:.4f}, {c[1]:.4f}, {c[2]:.4f}> filter trans }}  }}\n")
            f.write("  }\n")
            
            # Faces with Texture Interpolation
            f.write("  face_indices {\n")
            f.write(f"    {len(faces)},\n")
            for face in faces:
                # the three numbers following the Mesh Index <v1, v2, v3> 
                # are Textures for each Vertex, 
                # POV-Ray interpolates the color between Vertices
                f.write(f"    <{face[0]}, {face[1]}, {face[2]}>, {face[0]}, {face[1]}, {face[2]},\n")
            f.write("  }\n")
            
            f.write("}\n")

    # combine all objects
        with open(filename, 'a') as f:
            f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name}[{idx}] = union {{
    object {{AtomsGroup_{idx}}}
    object {{BondsGroup_{idx}}}
    object {{MeshObject_{idx}}}
}}
// End of Section {idx}
        """)

    def export_pov_mol(self, points, atom_types, cpk_colors=None,filename="test.inc", idx=0):
        #AtomsGroup
        with open(filename, 'a') as f:
            f.write(f"//Begin of Section {idx}  \n")
            f.write(f"#declare AtomsGroup_{idx} = union {{\n")
            for i, pos in enumerate(points):
                val = int(atom_types[i])
                if val <= 0: break # skip invalid atomic numbers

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

    def export_pov_mo(self, mesh1, mesh2, filename="test.inc", object_name="name", idx=0):
        #MeshObject
        # prepare 1. Mesh
        if mesh1.n_points > 0 and mesh1.n_cells > 0:
            mesh1 = mesh1.extract_surface(algorithm='dataset_surface').triangulate().compute_normals(cell_normals=False, point_normals=True)
            normals = mesh1.point_data["Normals"]
            verts = mesh1.points
            faces = mesh1.faces.reshape(-1, 4)[:, 1:]

            with open(filename, 'a') as f:
                f.write(f"#declare MeshObject_1_{idx} = mesh2 {{\n")
            
                # --- A. Vertex-Vector (coordinates) 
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
        # in case of an empty mesh 
            with open(filename, 'a') as f:
                f.write(f"#declare MeshObject_1_{idx} = union {{ }}\n")

        # prepare 2. Mesh 
        if mesh2.n_points > 0 and mesh2.n_cells > 0:
            mesh2 = mesh2.extract_surface(algorithm='dataset_surface').triangulate().compute_normals(cell_normals=False, point_normals=True)
            normals = mesh2.point_data["Normals"]
            verts = mesh2.points
            faces = mesh2.faces.reshape(-1, 4)[:, 1:]

            with open(filename, 'a') as f:
                f.write(f"#declare MeshObject_2_{idx} = mesh2 {{\n")
                
                # --- A. Vertex-Vectors (coordinates)
                f.write("  vertex_vectors {\n")
                f.write(f"    {len(verts)},\n")
                for v in verts:
                    f.write(f"    <{v[0]:.6f}, {v[1]:.6f}, {v[2]:.6f}>,\n")
                f.write("  }\n")

                # --- B. Normal-Vectors ---
                f.write("  normal_vectors {\n")
                f.write(f"    {len(normals)},\n")
                for n in normals:
                    f.write(f"    <{n[0]:.6f}, {n[1]:.6f}, {n[2]:.6f}>,\n")
                f.write("  }\n")

                # --- C. Point-Indices (Geometry) ---
                f.write("  face_indices {\n")
                f.write(f"    {len(faces)},\n")
                for face in faces:
                    f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
                f.write("  }\n")

                # --- D. Normal-Indices (Smoothing) ---
                f.write("  normal_indices {\n")
                f.write(f"    {len(faces)},\n")
                for face in faces:
                    f.write(f"    <{face[0]}, {face[1]}, {face[2]}>,\n")
                f.write("  }\n")
                
                f.write("}\n")
        else:
            # in case of an empty mesh
            with open(filename, 'a') as f:
                f.write(f"#declare MeshObject_2_{idx} = union {{ }}\n")
    
        # combine all objects
        with open(filename, 'a') as f:
            f.write(f"""\
// Combine Atoms, Bonds and Mesh 
#declare {object_name}[{idx}] = union {{
    object {{AtomsGroup_{idx}}}
    object {{BondsGroup_{idx}}}
    object {{ MeshObject_1_{idx} texture {{ pigment {{ color color_pos filter trans }} finish {{OrbFinish}} }} }}
    object {{ MeshObject_2_{idx} texture {{ pigment {{ color color_neg filter trans }} finish {{OrbFinish}} }} }}
}}
// End of Section {idx}
        """)

##### Blender Export
    def create_3d_colorbar_group(self, v_min, v_max, mode, cmap_name, height=1.5, width=0.15):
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
        if mode == "esp":
            title_str = "ESP [a.u.]"
        elif mode == "spin-m":
            title_str = "Spin [a.u.]"
        elif mode == "zz":
            title_str = "NICS_zz [ppm]"
        elif mode == "iso":
            title_str = "NICS_iso [ppm]"
        elif mode in {'ellipsoid', 'dumbbell'}:
            title_str = "NICS Tensor [ppm]"

        txt_title = pv.Text3D(title_str, depth=text_depth)
        txt_title.scale(text_scale * 1)
        txt_title.translate([3.4, height/2 + 0.2, 0])
        visuals.append((txt_title, "lbl_title_emit", label_args))
        
        return visuals

    def generate_blender_script_esp_one(self, script_path):
        
        blender_script = f"""# created with OrbVista by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for OrbVista Blender Animation (One File Mode)
# ==============================================================================
# Note: before running this script: adapt "Metallic", "Alpha", "Roughness" and
#       "Emission" in Section 3 (B) under "if bsdf..." to your liking
# 
# (A) Run this Script within Blender
#
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' uses 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
#
# 4. SCALEBAR:
#    Must be imported separately! Look for "*_scalebar.glb", position and scale
#    according to your needs
# ==============================================================================

import bpy, re, os

def natural_key(text):
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', text)]

# 1. Controller Setup
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.scene.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. Discovery & Sorting
protected = ["Camera", "Plane", "Sun", "World", "TRAJECTORY_CONTROL", "MASTER", "DUMMY", "STATIC_CB"]
container = bpy.data.objects.get("Renderer Node")

if container:
    all_objs = [child for child in container.children if child.type == 'MESH']
else:
    all_objs = [o for o in bpy.data.objects if o.type == 'MESH' and not any(p in o.name for p in protected)]

all_objs.sort(key=lambda o: natural_key(o.name))

# 3. Processing Slots (0=Mol, 1=Surf)
slots_per_frame = 2
for i, obj in enumerate(all_objs):
    frame_idx = (i // slots_per_frame) + 1
    slot_idx = i % slots_per_frame 
    
    obj.parent = cntrl
    
    # --- Material-Logic (Hybrid Pro) ---
    if slot_idx == 0:
        # Molecule -> Link to MASTER_Molecule
        mat = bpy.data.materials.get("MASTER_Molecule")
        if mat:
            obj.data.materials.clear()
            obj.data.materials.append(mat)
            obj.color = mat.diffuse_color
            
    elif slot_idx == 1 and len(obj.data.polygons) > 10:
        # ESP-Surface: Preserve Colors + Refine Properties
        if obj.data.materials:
            esp_mat = obj.data.materials[0]
            esp_mat.use_nodes = True
            esp_mat.blend_method = 'BLEND'  # Enable Transparency
            
            nodes = esp_mat.node_tree.nodes
            links = esp_mat.node_tree.links
            bsdf = nodes.get("Principled BSDF")
            
            if bsdf:
                # Adjust properties (Alpha, Metallic, Roughness)
                bsdf.inputs['Alpha'].default_value = 0.4
                bsdf.inputs['Metallic'].default_value = 0.3
                bsdf.inputs['Roughness'].default_value = 0.2
                
                # Link Base Color to Emission to make the rainbow glow
                if bsdf.inputs['Base Color'].is_linked:
                    source_socket = bsdf.inputs['Base Color'].links[0].from_socket
                    links.new(source_socket, bsdf.inputs['Emission Color'])
                
                if 'Emission Strength' in bsdf.inputs:
                    bsdf.inputs['Emission Strength'].default_value = 0.6

    # 4. Animation (Visibility via Scale)
    is_dummy = len(obj.data.polygons) == 0
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx - 1)
    obj.scale = (1, 1, 1) if not is_dummy else (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx)
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx + 1)

    # Constant Interpolation
    if obj.animation_data and obj.animation_data.action:
        act = obj.animation_data.action
        if hasattr(act, "fcurves"):
            for fc in act.fcurves:
                for kp in fc.keyframe_points: kp.interpolation = 'CONSTANT'

# 5. Timeline & Viewport
bpy.context.scene.frame_end = len(all_objs) // slots_per_frame
bpy.context.scene.frame_set(1)

for area in bpy.context.screen.areas:
    if area.type == 'VIEW_3D':
        for space in area.spaces:
            if space.type == 'VIEW_3D': space.shading.color_type = 'OBJECT'

print(f"Hybrid ESP Setup complete. Alpha and Emission applied to {{len(all_objs)//4}} frames.")
"""
        with open(script_path, "w") as f:
            f.write(blender_script)

    def generate_blender_script_one(self, script_path):
        blender_script = f"""# created with OrbVista by Dr. Tobias Schulz
# ==============================================================================
# USER GUIDE for OrbVista Blender Animation (One File Mode)
# ==============================================================================
# (A) Run this Script within Blender
#
# 1. GLOBAL VISUAL CONTROL: 
#    This script links all imported meshes to "MASTER" materials in your template.
#    Edit these materials in the 'Material Properties' tab to update ALL frames:
#    - 'MASTER_Molecule'  -> Controls atoms and bonds (mol_***)
#    - 'MASTER_Orb_Pos'   -> Controls positive lobes (orb_pos_***, spin_pos_***)
#    - 'MASTER_Orb_Neg'   -> Controls negative lobes (orb_neg_***, spin_neg_***)
#
# 2. RETAINING COLORS (CPK):
#    'MASTER_Molecule' uses 'Vertex Colors' (Color Attributes).
#    In the Shader Editor, ensure a 'Color Attribute' node is connected to the 
#    'Base Color' and 'Emission Color' of the Principled BSDF.
#
# 3. POSITIONING:
#    Select the 'TRAJECTORY_CONTROL' (Empty) to move, rotate, or scale the 
#    entire animation sequence simultaneously over your scene.
# ==============================================================================

import bpy, re, os

# --- Helper: Natural Sort (mesh_2 comes before mesh_10) ---
def natural_key(text):
    return [int(c) if c.isdigit() else c.lower() for c in re.split('(\\\\d+)', text)]

# 1. Controller Setup
if "TRAJECTORY_CONTROL" not in bpy.data.objects:
    cntrl = bpy.data.objects.new("TRAJECTORY_CONTROL", None)
    bpy.context.collection.objects.link(cntrl)
else:
    cntrl = bpy.data.objects["TRAJECTORY_CONTROL"]

# 2. Discovery and FORCE SORT
container = bpy.data.objects.get("Renderer Node")
if not container:
    all_objs = [o for o in bpy.data.objects if o.type == 'MESH' and "MASTER" not in o.name]
else:
    all_objs = [child for child in container.children if child.type == 'MESH']

# force correct order
all_objs.sort(key=lambda o: natural_key(o.name))

# 3. Processing Slots
slots_per_frame = 4
for i, obj in enumerate(all_objs):
    frame_idx = (i // slots_per_frame) + 1
    slot_idx = i % slots_per_frame 
    
    obj.parent = cntrl
    
    # Material Assignment
    m_names = ["MASTER_Molecule", "MASTER_Orb_Pos", "MASTER_Orb_Neg", "MASTER_Surface"]
    mat = bpy.data.materials.get(m_names[slot_idx])
    if mat:
        obj.data.materials.clear()
        obj.data.materials.append(mat)
        obj.color = mat.diffuse_color

    # Animation
    is_dummy = len(obj.data.polygons) == 0
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx - 1)
    obj.scale = (1, 1, 1) if not is_dummy else (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx)
    obj.scale = (0, 0, 0)
    obj.keyframe_insert(data_path="scale", frame=frame_idx + 1)

    # --- Constant Interpolation Fix ---
    if obj.animation_data and obj.animation_data.action:
        act = obj.animation_data.action
        if hasattr(act, "fcurves"):
            for fc in act.fcurves:
                for kp in fc.keyframe_points:
                    kp.interpolation = 'CONSTANT'

# 4. Viewport Fix
for area in bpy.context.screen.areas:
    if area.type == 'VIEW_3D':
        for space in area.spaces:
            if space.type == 'VIEW_3D': space.shading.color_type = 'OBJECT'

bpy.context.scene.frame_end = len(all_objs) // slots_per_frame
bpy.context.scene.frame_set(1)
print(f"Sorted {{len(all_objs)}} objects. Timeline ready.")
"""
        with open(script_path, "w") as f:
            f.write(blender_script)

    def get_radius_by_group(self, atomic_number):
        # Definition of periods (Start, End): Radius
        groups = {
            (-3,0): 0.13, #Gh, Da, X, Bq
            (1, 1): 0.2,    # Hydrogen
            (2, 2): 0.2,    # Helium
            (3, 10): 0.35,   # 2. Period (Li to Ne)
            (11, 18): 0.45,  # 3. Period (Na to Ar)
            (19, 36): 0.55,  # 4. Period (K to Kr)
            (37, 54): 0.65,  # 5. Period (Rb to Xe)
            (55, 86): 0.75,  # 6. Period (Cs-Rn, incl. Pt, Au)
        }
        
        for (start, end), radius in groups.items():
            if start <= atomic_number <= end:
                return radius
        return 0.3  # Default

    def draw_mol_bld(self, atom_points, atom_types, cpk_colors):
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
            #color = [atom_type]
            mask = (atom_types == atom_type)
            if np.any(mask):
                color = cpk_colors.get(atom_type, "#FFFFFF")
                # fallback / protection: If hex code has 8 characters (#RRGGBBAA), shorten to 6 characters
                if isinstance(color, str) and color.startswith("#") and len(color) == 9:
                    color = color[:7]  # remove last two digits
                
                sub_atoms = atoms_poly.extract_points(mask)
                r=self.get_radius_by_group(atom_type)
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

