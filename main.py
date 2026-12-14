import sys
import os
import platform
import io
import time
import subprocess
import math
import pickle
import copy
from pathlib import Path
from collections import deque

# Set Qt backend BEFORE importing pyvista or matplotlib across all platforms
os.environ["QT_API"] = "pyside6"
os.environ["PYVISTA_QT_API"] = "pyside6"

sys_platform = platform.system()

if sys_platform == "Darwin":
    base_dir = os.path.dirname(sys.executable)
    if base_dir not in sys.path:
        sys.path.insert(0, base_dir)
    os.environ["QT_LOGGING_RULES"] = "qt.qpa.mime.debug=false;*.debug=false"

elif sys_platform == "Linux":
    # 1. Define the path to the local conda environment (relative to script location)
    script_dir = os.path.dirname(os.path.abspath(__file__))
    env_path = os.path.abspath(os.path.join(script_dir, "..", "env"))

    # 2. Locate pip-installed PySide6 Qt directories dynamically
    py_ver = f"python{sys.version_info.major}.{sys.version_info.minor}"
    pip_qt_dir = os.path.join(env_path, "lib", py_ver, "site-packages", "PySide6", "Qt")
    pip_qt_lib = os.path.join(pip_qt_dir, "lib")

    # 3. Ensure bundled PySide6 Qt libraries take precedence over system/conda Qt libs
    # CRITICAL: Must happen BEFORE importing PySide6!
    if os.path.isdir(pip_qt_lib):
        current_ld = os.environ.get("LD_LIBRARY_PATH", "")
        if not current_ld.startswith(pip_qt_lib):
            os.environ["LD_LIBRARY_PATH"] = f"{pip_qt_lib}:{current_ld}".strip(":")
            os.execv(sys.executable, [sys.executable] + sys.argv)

    # 4. Dynamically locate the Qt plugin directory
    qt_plugin_candidates = [
        os.path.join(pip_qt_dir, "plugins"),
        os.path.join(env_path, "lib", "qt6", "plugins"),
        os.path.join(env_path, "lib", "qt", "plugins"),
    ]
    qt_plugin_path = next((p for p in qt_plugin_candidates if os.path.exists(p)), "")

    # 5. Configure environment variables for Qt (X11/xcb) and silent driver logging
    os.environ.update({
        "QT_QPA_PLATFORM": "xcb",
        "MESA_DEBUG": "silent",
        "LIBGL_DEBUG": "quiet",
        "VTK_SILENT": "1",
    })

    if qt_plugin_path:
        os.environ["QT_PLUGIN_PATH"] = qt_plugin_path
        os.environ["QT_QPA_PLATFORM_PLUGIN_PATH"] = os.path.join(qt_plugin_path, "platforms")

    # 6. Configure OpenGL context sharing, Double-Buffering & VSync for Linux/X11
    from PySide6 import QtCore, QtGui
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
    QtCore.QCoreApplication.setAttribute(QtCore.Qt.ApplicationAttribute.AA_UseDesktopOpenGL)

    fmt = QtGui.QSurfaceFormat()
    fmt.setSwapBehavior(QtGui.QSurfaceFormat.SwapBehavior.DoubleBuffer)
    fmt.setSwapInterval(1)
    QtGui.QSurfaceFormat.setDefaultFormat(fmt)

elif sys_platform == "Windows":
    os.environ["VTK_SILENT"] = "1"

# --- Core 3D & Scientific Imports (after Qt environment is configured) ---
import pyvista as pv
import vtk
import numpy as np
import psutil
import pyperclip
from pyscf import lib

if sys_platform == "Linux":
    pv.global_theme.multi_samples = 0

if sys_platform in ("Linux", "Windows"):
    vtk.vtkObject.GlobalWarningDisplayOff()
    vtk.vtkLogger.SetStderrVerbosity(vtk.vtkLogger.VERBOSITY_OFF)

from PySide6 import QtWidgets, QtGui, QtCore
from PySide6.QtWidgets import (
    QColorDialog, QMessageBox, QApplication,
    QFileDialog, QDialog, QMenu, QWidgetAction, QLabel
)
from PySide6.QtGui import QColor, QCursor, QMouseEvent, QEnterEvent, QPointingDevice
from PySide6.QtCore import (
    QStringListModel, Qt, QItemSelectionModel, QEvent,
    QThread, QCoreApplication, QPointF
)
from pyvistaqt import QtInteractor

import matplotlib
matplotlib.use('QtAgg')
from matplotlib import colormaps
from matplotlib.ticker import ScalarFormatter

# custom imports:
from modules.draw import (draw_mol, draw_atom_labels, get_bond_list, 
                          cov_radii, default_radius, 
                          draw_dens, draw_esp, draw_esp_gpaw,draw_orb_molden, draw_orb, draw_spin,
                          draw_spin_mapped, prep_esp_molden, ESPWorkerThread, ColormapDelegate)
from modules.export import (export_pov_colorbar, export_pov_esp, export_pov_mol, export_pov_header_esp,
                            export_pov_header_mo, export_pov_header_mol, export_pov_header_spin,
                            export_mol_only, export_pov_header_mol_only,
                            export_pov_header_spin_mapped, export_pov_mo, create_3d_colorbar_group,
                            save_cube, save_xyz,
                            CubeWorkerThread, OneFileExportWorker, FreqStepDialog, 
                            generate_blender_script_one, freq_export_pov_header, freq_export_pov_mol)
from modules.mopac import xyz_to_mopac_zmat
from modules.output_parser import (generate_vibration_trajectory)
from modules.neb_tool import NEB_Tool
from modules.nics import (cuboid, draw_nics_shell_geometry, NICS_Dialog, generate_radial_nics_points,
                  gen_bounding_plane, plot_nics_data, generate_iso_surface_nics_points,
                  plot_tensor, Tensor_Dialog)

from modules.gen_input import (gen_mopac, gen_orca, gen_nwchem, gen_psi4_api, gen_psi4_file, 
                               gen_pyscf_nics)
from modules.z_ma_editor import z_ma_editor
from modules.class_mol_data import (MoleculeData)
from modules.sym_to_z import SYMBOL_TO_Z
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}
from modules.class_frag_data import (initialize_fragment_database, 
        parse_obd_file, DB_dict, FragmentData)
from modules.class_mpl_canvas import MplCanvas
from modules.two_d_slicing import two_d_slicing
from modules.neb_tool import NEB_Tool
from modules.bdf_viewer import BDF_Viewer
from modules.ftir import IRSpecDialog

from modules.help import HelpWindow, CreditsWindow

from modules.main_window import Ui_MainWindow
import faulthandler
faulthandler.enable()
class OrbVista(QtWidgets.QMainWindow, Ui_MainWindow):

    def __init__(self):
        super().__init__()
        #Load the UI Page
        self.setupUi(self)
        self.setWindowTitle("OrbVista 2 - 'Unsaved Session'")
        self.menuBar().setNativeMenuBar(False)

        # 2. Create PyVista Plotter 
        self.plotter = QtInteractor(self.plot_widget) 
        # Prevents Qt from deleting the background during re-rendering
        if sys.platform.startswith("linux"):
            self.plotter.setAttribute(QtCore.Qt.WidgetAttribute.WA_OpaquePaintEvent, True)
            self.plotter.setAttribute(QtCore.Qt.WidgetAttribute.WA_NoSystemBackground, True)
            self.make_plotter_flicker_free(self.plotter)

        self.plotter.set_background("#19135BED")
        self.plotter.add_axes()
        self.show_axes.setChecked(True)
        self.show_axes.toggled.connect(self.axes_toggled)
        self.plotter.theme.font.color = "#888888"
        
        # 3. Embed the plotter into the container layout.
        # Missing layout for vtk_container in the Designer:
        if self.plot_widget.layout() is None:
            layout = QtWidgets.QVBoxLayout(self.plot_widget)
            layout.addWidget(self.plotter.interactor)
        else:
            self.plot_widget.layout().addWidget(self.plotter.interactor)
        self.plotter.enable_depth_peeling(number_of_peels=4, occlusion_ratio=0.0)
        # prepare for color picking (right-click) and initialize
        self.plotter.interactor.mouseDoubleClickEvent = self._on_qt_double_click
        
        self.plotter.iren.add_observer("RightButtonPressEvent", self._on_right_click)
        self.plotter.iren.add_observer("MouseMoveEvent", self._on_mouse_move)
        
        self.orb_mesh = []
        self.color_pos = "#E24040B1"
        self.color_neg = "#26BBD269"
        self.plotter.picker = vtk.vtkPropPicker() 
        self.ESP_mesh = None
       
        # Forces the PyVista interactor to forward ALL key events (including Enter/Space/Escape) to Qt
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
        # mesh picker
        self.plotter.enable_mesh_picking(
                callback=lambda mesh: self.on_atom_picked(mesh),
                show_message=False,
                show = False,
                left_clicking=True # Atom picking (masking) by left click
            )

        # Energy Profile / Step Selection
        self.profile_widgets = [self.profile_view]
        self.profile_canvases = [] # 0 = "profile view"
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
            canvas.mpl_connect('pick_event', self.on_step_picked)
            self.profile_canvases.append(canvas)
        
        for canvas in self.profile_canvases:
            canvas.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
            canvas.customContextMenuRequested.connect(self.show_2d_menu)
        #self.canvas = self.profile_canvases
        self.pl1 = [[] for _ in range(len(self.profile_widgets))]
        self.canvas = self.profile_canvases
        # play energy profile
        self.is_playing_0 = False
        self.animation_timer_0 = QtCore.QTimer()
        self.animation_timer_0.timeout.connect(self.next_animation_frame_0)

        self.next_step.clicked.connect(self.next_animation_frame_0)
        self.prev_step.clicked.connect(self.prev_animation_frame_0)

        #colorbox
        self.colorbox.setItemDelegate(ColormapDelegate(self.colorbox))
        # read all cmaps and hand over to list
        cmap_list = list(colormaps)
        #w/o reverse:
        cmap_list=[name for name in colormaps if not name.endswith('_r')]
        cmap_list.sort()

        self.sb_color = (0.5, 0.5, 0.5)  
        self.colorbox.addItems(cmap_list)
        self.colorbox.currentTextChanged.connect(self.color_changed)
        self.color = "rainbow"
        self.colorbox.setCurrentText(self.color)
        self.sargs = dict(    #s scale_bar properties
            title="ESP (Hartree)",
            title_font_size=18,
            label_font_size=14,
            shadow=False,               # no shadwo with dark background
            n_labels=5,
            fmt="%.3f",
            font_family="arial",
            color=self.sb_color,              # title and label 
            position_x=0.85,     # 85% to the right (near the right edge)
            position_y=0.25,     # starts at 25% Height
            vertical=True               # Optional: vertical orientation
        )
        #check scalar bar
        self.check_scalar_bar.stateChanged.connect(self.scalar_bar)
        ######
        self.progressBar.setTextVisible(True)
        self.progressBar.setAlignment(Qt.AlignCenter)

        self.file_view.setSelectionMode(QtWidgets.QAbstractItemView.ExtendedSelection)
        self.list_model = QStringListModel()
        self.list_model.dataChanged.connect(self._handle_rename_dict_update) # rename
        self.file_view.setModel(self.list_model)
        self.file_view.selectionModel().selectionChanged.connect(self.file_select)
        self.file_view.doubleClicked.connect(self.remove_item)
        # right-click menu
        self.file_view.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.file_view.customContextMenuRequested.connect(self.show_context_menu)
        #freq_view
        self.freq_view.setSelectionMode(QtWidgets.QAbstractItemView.SingleSelection)
        self.freq_model = QStringListModel()
        self.freq_view.setModel(self.freq_model)
        self.freq_view.clicked.connect(self.freq_select)
        self.amplitude.setValue(0.4)
        self.amplitude.valueChanged.connect(self.amplitude_changed)
        #mo_list
        self.mo_list_model = QStringListModel()
        self.mo_list.setModel(self.mo_list_model)
        #mo_list_beta
        self.mo_list_beta_model = QStringListModel()
        self.mo_list_beta.setModel(self.mo_list_beta_model)
        #
        self.mo_views = [self.mo_list, self.mo_list_beta]
        self.mo_models = [self.mo_list_model,self.mo_list_beta_model]
        for view in self.mo_views:
            view.setFont(QtGui.QFont("Courier New", 9))

        # =====================================================================
        # 📑 SAFE UTF-8 EMOJI INJECTION FOR MAIN MENUS & ACTIONS
        # =====================================================================
        # This bypasses the buggy C++ QString translation layer of PySide6 
        # to ensure absolute stability and completely prevent SegFaults.

        # File & Session Operations
        self.actionload_session.setText("📂 Load Session")
        self.actionsave_session.setText("💾 Save Session")
        self.actionerase_session.setText("✨ Clear Session")
        self.actionopen_DB.setText("🗄️ Open Fragment Database")
        self.actionQuit.setText("❌ Quit Application")
        
        # Structure & Log Ingestion
        self.actionread_xyz.setText("📥 Load XYZ File")
        self.actionread_z_ma.setText("📥 Load MOPAC Z-Matrix")
        self.actionread_log.setText("📥 Load Log File")
        self.actionLoad_molden_file.setText("📥 Load MOLDEN File")
        self.actionLoad_fchk_file.setText("📥 Load FCHK File")
        self.actionLoad_BDF.setText("🗄️ Load BDF File")
        
        # Volumetric Cube Ingestion (Gaussian/ORCA & GPAW)
        self.actionLoad_MO_cube.setText("📦 Load MO Cube")
        self.actionLoad_Dens_cube.setText("📦 Load Density Cube")
        self.actionLoad_ESP_cube.setText("📦 Load ESP Cube")
        self.actionLoad_gpaw_band_cube.setText("📦 Load Band Cube (GPAW)")
        self.actionLoad_gpaw_dens_cube.setText("📦 Load Density Cube (GPAW)")
        self.actionLoad_gpaw_esp_cube.setText("📦 Load ESP Cube (GPAW)")
        # Quantum Chemical Property Rendering (Cubes & Wavefunctions)
        self.action_draw_mo_cube.setText("🔮 MO/Dens/Band Cube")
        self.action_draw_esp_cube.setText("🎨 ESP Cube")
        self.action_draw_mo_molden.setText("🔮 Molecular Orbitals (Wavefunction)")
        self.action_draw_esp_molden.setText("🎨 Electrostatic Potential (Wavefunction)")
        self.action_draw_dens_molden.setText("🌌 Electron Density (Wavefunction)")
        self.action_draw_spin_dens.setText("🌀 Spin Density (Wavefunction)")
        self.action_draw_spin_mapped.setText("🎨 Mapped Spin Density (Wavefunction)")
        self.actionNICS.setText("🧲 Nucleus Independent Chemical Shift")
        self.actionTensor_Plot.setText("🛡 NICS Tensor Representation")
        
        # Export & Production Pipelines
        self.actionSave_Image.setText("📸 Save Image")
        self.action_export_povray.setText("🎬 Export to POV-Ray")
        self.action_export_blender.setText("🎨 Export to Blender")
        self.action_export_Cube.setText("📤 Export Standard Cube")
        self.action_export_esp_cube.setText("📤 Export ESP Cube")
        self.actionFreq_Anim.setText("🎞️ Export Vibration Animation")
        self.save_xyz.setText("📤 Export XYZ File")
        self.save_mopac.setText("📤 Export MOPAC Z-Matrix")
        
        # Auxiliary Analytical Modules & Documentation
        self.action2d_slicing.setText("✂️ 2D Plane Slicing")
        self.actionNEB_Tool.setText("🔗 NEB (Nudged Elastic Band) Tool")
        self.actionBDF_Viewer.setText("🎞️ BDF Player")
        # BDF
        self.actionHelp.setText("📘 Manual")
        self.actionCredits.setText("⚖️ Credits & About")

        #Event connector
        self.actionsave_session.triggered.connect(self.save_session)
        self.actionload_session.triggered.connect(self.load_session)
        self.actionerase_session.triggered.connect(self.erase_session)
        self.actionopen_DB.triggered.connect(self.open_db) ####
        self.actionQuit.triggered.connect(QApplication.instance().quit)
        
        self.actionread_xyz.triggered.connect(self.read_xyz)
        self.actionread_z_ma.triggered.connect(self.read_zma)
        self.actionread_log.triggered.connect(self.read_log)
        self.actionLoad_MO_cube.triggered.connect(self.load_mo_cube)
        self.actionLoad_Dens_cube.triggered.connect(self.load_dens_cube)
        
        self.actionLoad_gpaw_band_cube.triggered.connect(self.load_gpaw_band_cube)
        self.actionLoad_gpaw_dens_cube.triggered.connect(self.load_gpaw_dens_cube)
        self.actionLoad_gpaw_esp_cube.triggered.connect(self.load_gpaw_esp_cube)
        
        self.actionLoad_ESP_cube.triggered.connect(self.load_esp_cube)
        self.actionLoad_molden_file.triggered.connect(self.load_molden)
        self.actionLoad_fchk_file.triggered.connect(self.load_fchk)

        self.actionLoad_BDF.triggered.connect(self.load_bdf)
        
        self.action_draw_mo_cube.triggered.connect(self.draw_mo_cube)
        self.action_draw_esp_cube.triggered.connect(self.draw_esp_cube)
        
        self.action_draw_mo_molden.triggered.connect(self.draw_mo_molden)
        self.action_draw_esp_molden.triggered.connect(self.draw_esp_molden)
        self.action_draw_dens_molden.triggered.connect(self.draw_dens_molden)
        self.action_draw_spin_dens.triggered.connect(self.draw_spin_dens)
        self.action_draw_spin_mapped.triggered.connect(self.draw_spin_mapped)
        self.actionNICS.triggered.connect(self.plot_nics_clicked)
        self.actionTensor_Plot.triggered.connect(self.plot_tensor_clicked)
        
        self.actionSave_Image.triggered.connect(self.save_image)
        self.action_export_povray.triggered.connect(self.export_povray)
        self.action_export_blender.triggered.connect(self.export_blender)
        self.action_export_Cube.triggered.connect(self.export_cube)
        self.action_export_esp_cube.triggered.connect(self.export_esp_cube)
        self.actionFreq_Anim.triggered.connect(self.export_freq)
        
        self.actionHelp.triggered.connect(self.show_help)
        self.actionCredits.triggered.connect(self.credits)

        self.save_xyz.triggered.connect(self.save_xyz_clicked)
        self.save_mopac.triggered.connect(self.save_mopac_clicked)
        self.action2d_slicing.triggered.connect(self.open_2d_slicing)
        self.actionNEB_Tool.triggered.connect(self.neb_tool)
        self.actionBDF_Viewer.triggered.connect(self.bdf_viewer)

        self.clear.clicked.connect(self.clear_clicked)
        self.new_molecule.clicked.connect(self.new_molecule_clicked)

        self.abort.clicked.connect(self.abort_worker)

        self.toggle_play.clicked.connect(self.toggle)
        self.animate_freq.clicked.connect(self.toggle)
        self.change_atom.clicked.connect(self.change_atom_clicked)
        self.delete_atom.clicked.connect(self.delete_atom_clicked)
        self.add_atom.clicked.connect(self.add_atom_clicked)
        self.add_group.clicked.connect(self.add_group_clicked)
        self.repl_frag.clicked.connect(self.repl_frag_clicked)

        self.edit_z_ma.clicked.connect(self.edit_z_ma_clicked)
        self.re_order_z_ma.clicked.connect(self.re_order_z_ma_clicked)
        self.show_atm_no.toggled.connect(self.show_atm_no_toggled)

        ## NICS
        self.b_box_padding.valueChanged.connect(self.b_box_padding_changed)
        self.bounding_box.toggled.connect(self.bounding_box_changed)
        self.nics_ellipsoid_shell.clicked.connect(self.ellipsoid_shell_clicked)
        self.nics_dens.clicked.connect(self.nics_dens_clicked)
        self.nics_volume_grid.clicked.connect(self.volume_grid_clicked)
        self.nics_add_plane.clicked.connect(self.add_plane_clicked)
        self.nics_add_pts.clicked.connect(self.add_pts_clicked)
        self.nics_reset_plane.clicked.connect(self.reset_plane_clicked)
        self.clear_bqs.clicked.connect(self.clear_bqs_clicked)

        self.grid_type.addItems(['Rectangular', 'Radial'])
        self.grid_type.setCurrentText('Rectangular')
        self.grid_type.currentTextChanged.connect(self.grid_type_changed)
        ## NICS Plot
        self.show_bq = True
        self.show_atoms = True
        self.hide_bq.toggled.connect(self.hide_bq_changed)
        self.hide_atoms.toggled.connect(self.hide_atoms_changed)
        self.reset_nics_arrows()
        self.hide_nics_arrows.toggled.connect(self.hide_nics_arrows_changed)

        self.label_tensor_scale.setVisible(False)
        self.tensor_scaling.setVisible(False)
        self.tensor_scaling.setValue(1.0)
        self.tensor_scaling.valueChanged.connect(self.tensor_scaling_changed)

        ## Input Editor
        # Centralized lists to prevent redundant array allocations and ease maintenance
        self.STANDARD_BASIS = [
            "6-31G", "6-31G(d)", "6-31G(d,p)", "6-311G(d,p)",
            "def2-SVP", "def2-TZVP", "def2-TZVPP", "def2-QZVP",
            "cc-pVDZ", "cc-pVTZ"
        ]
        self.STANDARD_DFT = [
            "HF", "UHF", "ROHF",
            "B3LYP", "PBE0", "PBE", "BLYP", "TPSS", "M06-2X", "wB97X-D"
        ]
        self.gen_input.clicked.connect(self.gen_input_clicked)
        software=["ORCA", "NWChem", "Psi4 (Input File)", "Psi4 (Python API)", "MOPAC", "PySCF (NICS)"]
        self.software_select.addItems(software)
        self.software_select.currentTextChanged.connect(self.software_select_changed)
        self.software_select_changed('ORCA')

        self.charge.valueChanged.connect(self._update_multiplicity_on_charge_change)

        # Init tabWidget / stackedWidget
        self.tabWidget.setCurrentIndex(0)
        self.stackedWidget.setCurrentIndex(0)

        self.abort.setVisible(False)
        self.progressBar.setVisible(False)

        # Undo / Redo Function
        self.undo_stack = []
        self.redo_stack = []
        self.max_history_depth = 30
        self.undo.clicked.connect(self.undo_clicked)
        self.redo.clicked.connect(self.redo_clicked)

        # T-Mode Bidirectional Input
        self.lineEdit_2.textChanged.connect(self.lineEdit_2_changed)
        self.lineEdit_2.setVisible(False)
        self.geo_label.setVisible(False)

        # Atom box:
        # 1. Data structure
        structured_elements = {
            "--- Common Elements ---": ["H", "C", "N", "O", "S", "P"],
            "--- Special Atoms ---":   [("Gh", "Ghost Atom"), ("Da", "Dummy"), ("X", "Dummy"), ("Bq", "NICS default")],
            "--- Period 1 ---":        ["He"], # H in Common
            "--- Period 2 ---":        ["Li", "Be", "B", "F", "Ne"], # C, N, O in Common
            "--- Period 3 ---":        ["Na", "Mg", "Al", "Si", "Cl", "Ar"], # P, S in Common
            "--- Period 4 ---":        ["K", "Ca", "Sc", "Ti", "V", "Cr", "Mn", "Fe", "Co", "Ni", "Cu", "Zn", "Ga", "Ge", "As", "Se", "Br", "Kr"],
            "--- Period 5 ---":        ["Rb", "Sr", "Y", "Zr", "Nb", "Mo", "Tc", "Ru", "Rh", "Pd", "Ag", "Cd", "In", "Sn", "Sb", "Te", "I", "Xe"],
            "--- Period 6 ---":        ["Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm", "Eu", "Gd", "Tb", "Dy", "Ho", "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W", "Re", "Os", "Ir", "Pt", "Au", "Hg", "Tl", "Pb", "Bi", "Po", "At", "Rn"],
            "--- Period 7 ---":        ["Fr", "Ra", "Ac", "Th", "Pa", "U"]
        }

        # 2. Populate Box and disable separators
        for title, elements in structured_elements.items():
            # add separator headline
            self.atom_box.addItem(title)
            
            # disable headline in Qt-Menu
            last_index = self.atom_box.count() - 1
            self.atom_box.model().item(last_index).setEnabled(False)
            
            # add elements (per period)
            for item in elements:
                if isinstance(item, tuple):
                    # item is Tupel (symbol and description)
                    symbol, description = item
                    display_text = f"{symbol} ({description})"
                else:
                    # item is only symbol
                    symbol = item
                    display_text = item
                
                # display text for user, invisible 'symbol' as user_data
                self.atom_box.addItem(display_text, userData=symbol)

        # set default 'H'
        self.atom_box.setCurrentText("H")

        # Fragment box / Template Logic
        # 'self.bd_box'  Use of templates in molecule editor
        self.database_names = []
        self.database_list = {} # for main GUI, source for self.fragment_dict
        self.fragment_dict = {}
        self.db_box.currentTextChanged.connect(self.db_box_changed)
        # Now we can populate the ComboBox in the UI with the dictionary keys!
        # get default fragment database (from modules/class_frag_data.py)
        self.fragment_dict = initialize_fragment_database()
        self.database_list["default"] = DB_dict(
            name = "default",
            dict = self.fragment_dict.copy(),
            path="",
        )
        self.database_names.append("default")
        self.db_box.addItem("default")
        # load all .obd files App base directory
        base_dir = Path(__file__).resolve().parent
        files = [str(file.resolve()) for file in base_dir.rglob("*.obd")] #'rglob' = recursive glob
        files = sorted(
            str(file.resolve())
            for file in base_dir.rglob("*")
            if file.is_file() and file.suffix.lower() == ".obd"
        )
        self.open_frag_db(files)  # Load all .obd files in the modules directory
        # set default database as the current selection in the ComboBox
        self.db_box.setCurrentText("default")
        # 'self.select_db' Fragment/Template Editor
        self.save_to_db.clicked.connect(self.save_to_db_clicked)
        self.create_new_db.clicked.connect(self.create_new_db_clicked)
        self.open_db_processing.clicked.connect(self.open_db_processing_clicked) # open for processing
        self.delete_item.clicked.connect(self.delete_item_clicked)
        self.select_db.currentTextChanged.connect(self.select_db_changed)
        self.select_item.currentTextChanged.connect(self.select_item_changed)
        self.temp_names = []
        self.temp_list = {}
        self.temp_dict = {}

        self.copied_fragment = None

        self.ir_dialog = None
        self.plot_ir.clicked.connect(self.plot_ir_clicked)
        self.plot_ir.setText("📈 Plot IR Spec")
        ## Initialization of variables
        self.dataset_dict = {} # initialize dictionary for molecule files
        
        self.highlight_ids=[]
        self.rosa_highlight_ids=[]
        self.green_highlight_ids=[]
        self.cyan_highlight_ids=[]

        self.nics_stack = {} # Bq Point Input for BatchMol
        self.rep_type = None
        
        self.reordering_active = False
        
        # Transformation status for the state machine
        self.transform_mode = None  # Possible values are 'T' (Transform) or 'M' (Move)
        self.axis_lock = None      # Can be 'X', 'Y', 'Z' or None (free)
        
        # Storage for the initial coordinates when the key is pressed
        self.initial_points = None
        self.mouse_start_pos = None

        self.session_name = None
         
        #
        self.autoscale.toggled.connect(self.autoscale_toggled)
        self.autoscale.setChecked(False)
        self.autoscale.setChecked(True)
        self.input_v_min.editingFinished.connect(self.clim_changed)
        self.input_v_max.editingFinished.connect(self.clim_changed)
        self.input_v_min.setText("")
        self.input_v_max.setText("")
        self.lineEdit.setText("") # system message
        self.label.setText("") # Geometry label
        self.formula_label.setText("") # Formula
        
        # === GRID VARIABLES INITIALIZATION ===
        self.nx = self.ny = self.nz = 50
        self.padding = 4.0  # Float for QDoubleSpinBox
        self.iso_value = 0.02
        self.iso_value_m = 0.002
        self.opacity = 0.5

        # === UPDATE SPINBOXES WITH INITIAL VALUES ===
        # Doing this in __init__ overrides Qt Designer defaults and guarantees 
        # that the GUI and the Python code start with identical values!
        self.spin_nx.setValue(self.nx)
        self.spin_ny.setValue(self.ny)
        self.spin_nz.setValue(self.nz)

        self.spin_opacity.setValue(self.opacity*100)
        
        self.spin_padding.setValue(self.padding)
        self.spin_iso.setValue(self.iso_value)
        self.spin_iso_m.setValue(self.iso_value_m)

        # === CONNECT SPINBOXES DIRECTLY TO VARIABLES USING LAMBDAS ===
        # 1. Integers (nx, ny, nz) using QSpinBox
        self.spin_nx.valueChanged.connect(lambda val: setattr(self, 'nx', val))
        self.spin_ny.valueChanged.connect(lambda val: setattr(self, 'ny', val))
        self.spin_nz.valueChanged.connect(lambda val: setattr(self, 'nz', val))
        # Opacity
        self.spin_opacity.valueChanged.connect(self.opacity_changed)
        
        # 2. Doubles (padding, iso-values) using QDoubleSpinBox
        self.spin_padding.valueChanged.connect(lambda val: setattr(self, 'padding', val))
        self.spin_iso.valueChanged.connect(lambda val: setattr(self, 'iso_value', val))
        self.spin_iso_m.valueChanged.connect(lambda val: setattr(self, 'iso_value_m', val))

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

    #  ----  General Procedures  -------
    def prep_esp(self,v_min,v_max,esp_mesh,act_scalars, scalar_title="ESP [a.u.]", remove = True):
        try:
            if remove == True:
                self.plotter.remove_scalar_bar()
        except:
            None
        if self.autoscale.isChecked() or self.input_v_min.text() == '' or self.input_v_max.text() == '':
            self.input_v_min.setText(str(round(v_min, 4)))
            self.input_v_max.setText(str(round(v_max, 4)))
            self.v_min = float(v_min)
            self.v_max = float(v_max)
        else:
            v_min=float(self.input_v_min.text())
            v_max=float(self.input_v_max.text())
            self.v_min = v_min
            self.v_max = v_max
        mesh_args = {
            "mesh":esp_mesh,
            "scalars":act_scalars,
            "cmap":self.color, 
            "clim":[v_min, v_max], 
            "opacity":self.opacity,
            "smooth_shading":True
            }
        self.sargs["title"] = scalar_title
        
        self.sargs["color"] = self.sb_color

        if self.check_scalar_bar.isChecked():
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
                # Der Actor speichert den Text intern
                verifizierter_titel = actor.GetTitle() 
            self.sargs["title"]=verifizierter_titel
            self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)
            self.plotter.render()

    def opacity_changed(self, value): # opacity 
        self.opacity = value / 100
        self.mesh_args['opacity'] = self.opacity
        self._redraw_and_render(self.data_, reset=False)

    def autoscale_toggled(self, is_checked):
        if is_checked:
            self.input_v_min.setReadOnly(True)
            self.input_v_max.setReadOnly(True)
        else:
            self.input_v_min.setReadOnly(False)
            self.input_v_max.setReadOnly(False)

    def clim_changed(self):
        try:
            v_min = float(self.input_v_min.text())
            v_max = float(self.input_v_max.text())
        except ValueError:
            return # protect against invalid input

        if v_min > v_max:
            v_min, v_max = v_max, v_min
            with QtCore.QSignalBlocker(self.input_v_min), QtCore.QSignalBlocker(self.input_v_max):
                self.input_v_min.setText(str(round(v_min, 4)))
                self.input_v_max.setText(str(round(v_max, 4)))
        elif v_min == v_max:
            v_max = v_min + 1e-4
            with QtCore.QSignalBlocker(self.input_v_max):
                self.input_v_max.setText(str(round(v_max, 4)))

        self.v_min, self.v_max = v_min, v_max
        self.mesh_args['clim'] = [self.v_min, self.v_max]

        self._redraw_and_render(self.data_, reset=False)
    
    # turn scalar_bar on/off
    def scalar_bar(self,state):  
        showit = (state==0)
        try:
            if showit:
                self.plotter.remove_scalar_bar()
            else:
                self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)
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
        
######## Help and Credits
    def show_help(self):
        if not hasattr(self, 'help_win'):
            self.help_win = HelpWindow(self)
        self.help_win.show()
        self.help_win.raise_()

    def credits(self):
        if not hasattr(self, 'credits_win'):
            self.credits_win = CreditsWindow(self)
        self.credits_win.show()
        self.credits_win.raise_()
########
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
        self.plotter.picker.PickProp(click_pos[0], click_pos[1], self.plotter.renderer)
        picked_actor = self.plotter.picker.GetActor()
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
                
        # Hardcore geometric Ray-to-Atom distance matrix lookup (X-Ray view piercing through orbitals)
        picked_atom_idx = None
        if hasattr(self, 'data_') and self.data_ is not None:
            all_coords = self.data_.atom_points[self.id]
        else: 
            all_coords = []
        if len(all_coords) > 0:
            v = all_coords - camera_pos
            d_proj = np.dot(v, ray_dir_norm)
            v_sq = np.sum(v**2, axis=1)
            d_sq = np.maximum(v_sq - d_proj**2, 0.0)
            dists_to_ray = np.sqrt(d_sq)
            min_idx = np.argmin(dists_to_ray)
            # 0.65 Angstrom proximity filter to handle slight mouse offsets smoothly
            if dists_to_ray[min_idx] < 0.65:
                picked_atom_idx = min_idx
                world_pos = all_coords[picked_atom_idx]

        yellow = self.highlight_ids or []
        rosa = self.rosa_highlight_ids or []

        is_copy = False
        if len(yellow) > 0 and len(rosa) == 2:
            is_copy = True
                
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

        def add_custom_section(title_text):
            # Menu Separator
            # create a widget action to embed a real, fully styleable QLabel
            section_action = QWidgetAction(menu)
            label = QLabel(title_text)
        
            # This CSS maps exactly your desired look: background, padding and color
            bcolor = "#5346c9"
            tcolor = "#f4f5f7"
            sep_color = "#3b82f6"
            label.setStyleSheet(
                f"background-color: {bcolor}; color: {tcolor}; padding: 6px 12px; "
                "font-size: 11px; font-weight: bold; text-transform: uppercase; "
                f"border-bottom: 1px solid {sep_color};"
            )
        
            section_action.setDefaultWidget(label)
            menu.addAction(section_action)

        has_actions = False
        action_map = {}

        if len(self.plotter.scalar_bars) > 0:
            action_map[menu.addAction("🖍️ Change Colobar Font Color")] = lambda: self._change_scalebar_font()
            menu.addSeparator()  # Add boundary line separating sections
            
        # SECTION 1: Orbital properties (Injected if an orbital layer is pierced)
        if is_orbital_hit:
            action_map[menu.addAction("🔮 Change Orbital Color")] = lambda: self._change_orbital_color(picked_actor)
            has_actions = True
            
        # SECTION 2: Atom actions (Injected if an atom center is detected near the projection ray)
        if picked_atom_idx is not None and not is_copy:
            if has_actions:
                menu.addSeparator()  # Add boundary line separating sections
            self.highlight_ids = [picked_atom_idx]
            
            add_custom_section("✏️ Molecule Editor")
            action_map[menu.addAction(f"➕⚛️ Add Atom to this Center ({self.atom_box.currentText()})")] = self.add_atom_clicked
            
            action_map[menu.addAction(f"➕📦 Add Group here ({self.frag_box.currentText()})")] = self.add_group_clicked
            action_map[menu.addAction(f"🔄📦 Replace Atom with Fragment ({self.frag_box.currentText()})")] = self.repl_frag_clicked

            action_map[menu.addAction(f"🔄⚛️ Change & Adapt Bond to ({self.atom_box.currentText()})")] = self.change_atom_clicked
            action_map[menu.addAction(f"🏷️⚛️ Change Element Type Only to ({self.atom_box.currentText()})")] = self.change_atom_type_only
            action_map[menu.addAction("🗑️❌ Delete this Atom")] = self.delete_atom_clicked
            
            if self.copied_fragment is not None:
                add_custom_section("📋 Clipboard")
                action_map[menu.addAction(f"➕📋 Add Fragment from Clipboard ({self.copied_fragment.name})")] = lambda: self.add_group_clicked(paste=True)
                action_map[menu.addAction(f"🔄📋 Replace Atom with Fragment from Clipboard ({self.copied_fragment.name})")] = lambda: self.repl_frag_clicked(paste=True)
                action_map[menu.addAction(f"🗑️❌ Remove Fragment from Clipboard ({self.copied_fragment.name}) from Clipboard")] = lambda: self._remove_copied_fragment()
                
            has_actions = True
            
        # SECTION 3: Empty space fallback environment options
        if not has_actions and not is_copy:
            action_map[menu.addAction("🎨 Change Background Color")] = self._change_background_color
            self.highlight_ids = []
            add_custom_section("✏️ Molecule Editor")
            action_map[menu.addAction(f"✨⚛️ Spawn Atom at Click Position ({self.atom_box.currentText()})")] = lambda: self._spawn_atom_at_coordinates(world_pos, self.atom_box.currentText())
            
            template = self.fragment_dict.get(self.frag_box.currentText())
            action_map[menu.addAction(f"✨📦 Spawn Group at Click Position ({self.frag_box.currentText()})")] = lambda: self._spawn_group_at_coordinates(world_pos, template)
            
            if self.copied_fragment is not None:
                add_custom_section("📋 Clipboard")
                action_map[menu.addAction(f"✨📋 Paste Fragment at Click Position ({self.copied_fragment.name}-H)")] = lambda: self._spawn_group_at_coordinates(world_pos, self.copied_fragment)
                action_map[menu.addAction(f"🗑️❌ Remove Fragment ({self.copied_fragment.name}-H) from Clipboard")] = lambda: self._remove_copied_fragment()

        ##### SECTION 4: Copy Group Action (Injected if a valid copy state is detected)
        #### only active if two atoms are highlighted in rosa and at least one atom is highlighted in yellow
        if is_copy:
            add_custom_section("📋 Clipboard Option:")
            action_map[menu.addAction("📑 Copy Group")] = lambda: self._copy_group(yellow, rosa)
        
        #### SECTION 5
        keys = len(self.nics_stack) if self.nics_stack else 0
        selection = [int(self.data_.atom_types[self.id][i]) for i in yellow]
        bq_count = selection.count(0)

        is_stored_bq = (len(yellow) == 1 and self.nics_stack is not None and yellow[0] in self.nics_stack)
        is_new_4_sel = (len(yellow) == 4 and bq_count == 1)

        if is_stored_bq or is_new_4_sel or keys > 0:
            add_custom_section("🧲 Bq Position Helper")

        if is_stored_bq:
            bq_idx = yellow[0]
            entry = self.nics_stack[bq_idx]
            ref_indices = [int(entry['ref_phi']), int(entry['ref_theta']), int(entry['ref_r'])]
            # Nur die 3 Referenz-Atom-Indizes aus dem Stack-Eintrag holen:
            new_yellow = list(ref_indices[:3]) + [bq_idx]
            action_map[menu.addAction("✏️ Modify Local Z-Matrix in NICS-Stack")] = lambda: self._local_z_matrix(new_yellow)
            action_map[menu.addAction("🗑️ Remove Selected Bq from NICS-Stack")] = lambda: self._remove_from_nics_stack(bq_idx)
        elif is_new_4_sel:
            action_map[menu.addAction("✏️ Add Local Z-Matrix to NICS-Stack")] = lambda: self._local_z_matrix(yellow)

        if keys > 0:
            action_map[menu.addAction("📋 Copy NICS-Stack to Clipboard")] = lambda: self.copy_local_zmat()
            action_map[menu.addAction("💾 Write NICS-Stack as BatchMol Input")] = lambda: self.write_local_zmat()
            action_map[menu.addAction("🗑️ Clear NICS-Stack")] = lambda: self.reset_local_zmat()

        # Execute menu modally at current screen cursor positions
        selected_action = menu.exec(QCursor.pos())      
        
        # Map out and fire corresponding dynamic callback from the dictionary
        if selected_action is None:
            self.highlight_ids = yellow # reset yellow highlights
        elif selected_action in action_map:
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
        
    def _change_scalebar_font(self):
        initial_color = QColor.fromRgbF(*self.sb_color)
        color = QColorDialog.getColor(initial_color, self, "Select ScalarBar Text Color")
        if not color.isValid():
            return
        self.sb_text_color = color.getRgbF()[:3]
        self.sargs["color"] = self.sb_text_color
        self._redraw_and_render(self.data_, reset=False)

    def _open_color_dialog(self, initial_color, title, target_type, actor=None):
        """Central method for opening the non-modal dialog."""
        self._color_target = {"type": target_type, "actor": actor}
        
        # We store the selected color temporarily
        self._temp_selected_color = None 
        
        dialog = QColorDialog(QColor(initial_color), self)
        dialog.setWindowTitle(title)
        
        # CHANGE: We only remember the color if OK is clicked
        dialog.colorSelected.connect(self._store_selected_color)
        
        # At the end (whether OK or Cancel was chosen), we clean up the UI 
        # and start the follow-up dialogs there
        dialog.finished.connect(self._finalize_ui)
        
        dialog.show()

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
            if idx == 0: self.color_pos = new_hex
            elif idx == 1: self.color_neg = new_hex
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

    def _copy_group(self, yellow, rosa):
        # FIX A: Convert NumPy int64 types safely into clean Python standard integers
        clean_yellow = [int(idx) for idx in yellow]
        clean_rosa = [int(idx) for idx in rosa]
        
        self.lineEdit.setText(f"ℹ️ Generating dynamic template from group: yellow={clean_yellow}, rosa={clean_rosa}")
        
        # 1. Identify the anchor (overlap) and the master molecule's replacement target (only rosa)
        anchor_set = set(clean_yellow).intersection(set(clean_rosa))
        if not anchor_set:
            self.lineEdit.setText("❌ Error: No anchor atom found in the overlap of yellow and rosa!")
            return
        anchor_old_idx = list(anchor_set)[0]
        
        repl_set = set(clean_rosa).difference(set(clean_yellow))
        if not repl_set:
            self.lineEdit.setText("❌ Error: No replacement target atom found in rosa!")
            return
        repl_target_old_idx = list(repl_set)[0]
        
        # FIX B: Identify the active animation/trajectory frame index currently viewed in the UI.
        # Fallback to 0 if your GUI object holds a single system blueprint.
        f_idx = self.id
        
        # Fetch active frame coordinate arrays from the layered MoleculeData structure
        active_types = self.data_.atom_types[f_idx]
        active_points = self.data_.atom_points[f_idx]

        # 2. Build the Index Mapping and extract types/coordinates from the active frame arrays
        old_to_local = {}
        copy_types = []
        copy_points = []

        copy_idx = set(clean_yellow).union(set([repl_target_old_idx]))
        for local_idx, old_idx in enumerate(copy_idx):
            old_to_local[old_idx] = local_idx
            # Now indexing succeeds perfectly because we slice the sub-array of the active frame!
            copy_types.append(int(active_types[old_idx]))
            copy_points.append(list(active_points[old_idx]))

        anchor_idx = old_to_local[anchor_old_idx]
        repl_idx = old_to_local[repl_target_old_idx]

        copy_types[repl_idx] = 1 # set replacement target atom type to 1 (hydrogen) for the template

        # =====================================================================
        # DYNAMIC BOND LENGTH NORMALIZATION FOR THE VIRTUAL HYDROGEN VECTOR
        # =====================================================================
        # Extract 3D coordinates as standard NumPy arrays for rapid vector math
        pos_anchor = np.array(copy_points[anchor_idx])
        pos_repl = np.array(copy_points[repl_idx])
        
        # Calculate the raw directional bond vector pointing from Anchor -> Replacement
        bond_vector = pos_repl - pos_anchor
        current_distance = np.linalg.norm(bond_vector)
        
        if current_distance > 0.001:
            # Normalize vector to unit length and scale it to exactly 1.09 Ångström
            target_bond_length = 1.09
            normalized_vector = (bond_vector / current_distance) * target_bond_length
            
            # Recalculate and update the dynamic coordinates array in-place
            new_repl_pos = pos_anchor + normalized_vector
            copy_points[repl_idx] = new_repl_pos.tolist()
            self.lineEdit.setText(f"ℹ️ Geometry Engine: Rescaled virtual hydrogen bond distance from {current_distance:.3f} Å to {target_bond_length:.2f} Å.")
        else:
            self.lineEdit.setText("⚠️ Warning: Anchor and Replacement atoms occupy identical spatial coordinates. Distance scaling skipped.")

        # Extract fragment chemical formula string excluding the virtual vector guide element
        frag_types = np.delete(copy_types, repl_idx)
        name, _ = self.gen_formula(frag_types)
    
        # Instantiate the fully compatible FragmentData structure
        dynamic_fragment = FragmentData(
            name=str(name), 
            anchor_idx=anchor_idx, 
            replace_vector_idx=repl_idx, 
            atom_types=copy_types, 
            atom_points=copy_points,
            level='UserSelection',
            comment="Dynamically extracted group template tracking bond vectors"
        )

        self.copied_fragment = dynamic_fragment  # Store the name for potential paste operations

        self.remove_highlighted_atoms()  # Trigger the double-click event to refresh the UI and highlight the new fragment

    def _remove_copied_fragment(self):
        if self.copied_fragment is not None:
            self.lineEdit.setText(f"ℹ️ Removing copied fragment: {self.copied_fragment.name}")
            self.copied_fragment = None
            self.remove_highlighted_atoms()  # Refresh the UI to clear highlights
        else:
            self.lineEdit.setText("ℹ️ No Fragment to remove.")

    def _local_z_matrix(self, yellow):
        if hasattr(self, 'active_zma_dialog') and self.active_zma_dialog is not None:
            try:
                self.active_zma_dialog.close()
            except RuntimeError:
                pass

        clean_yellow = [int(idx) for idx in yellow]
        
        j = self.id  # Only current step
        active_points = self.data_.atom_points[j]
        active_types = self.data_.atom_types[j]

        is_applied = False
        initial_points = np.copy(self.data_.atom_points[j])

        # 1. Sort the global index list so the 3 real atoms come first and Bq is always last (index 3)
        real_indices = [idx for idx in clean_yellow if active_types[idx] > 0]
        bq_indices = [idx for idx in clean_yellow if active_types[idx] <= 0]
        ordered_yellow = real_indices + bq_indices

        # 2. Extract points and types using the sorted index list
        local_atoms = [active_points[i] for i in ordered_yellow]
        local_types = [active_types[i] for i in ordered_yellow]
        num_atoms = 4

        # 3. Build the mapping based on the sorted index list
        old_to_local = {}
        for local_idx, old_idx in enumerate(ordered_yellow):
            old_to_local[old_idx] = local_idx

        xyz = [
            f"{num_atoms}\n",
            "Converted from xyz\n"
        ]
        for i in range(num_atoms):
            atom_coord = local_atoms[i]
            at_num = local_types[i]
            symbol = Z_TO_SYMBOL.get(at_num, "Bq" if at_num <= 0 else "X")
            xyz.append(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")
        xyz_string = "".join(xyz)

        atom_0 = local_atoms[0]
        atom_1 = local_atoms[1]
        atom_2 = local_atoms[2]

        z_matrix = xyz_to_mopac_zmat(xyz_string)
        # bq is always put last in z-matrix, resulting click-order:
        # dihedral-ref, angle-ref, bond-ref

        z_matrix = "\n".join(z_matrix.splitlines()[3:])

        old_name = self.data_.name
        old_id = self.id

        dialog = z_ma_editor(self, z_matrix, atom_0, atom_1, atom_2, local_indices=ordered_yellow)
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        
        # non modal mode!!
        dialog.setWindowModality(QtCore.Qt.WindowModality.NonModal)
        
        # safe reference in main window
        self.active_zma_dialog = dialog
        dialog.destroyed.connect(lambda: setattr(self, 'active_zma_dialog', None))
        
        # 2. Callback for "Apply"
        def on_zma_accepted():
            nonlocal is_applied
            is_applied = True
            #updated_points = dialog.new_points
            #if not self.compare_coord(initial_points, updated_points):
                #self.check_temp_key()
                #self.data_.atom_points[j] = updated_points
                #self.dataset_dict[self.data_.name] = self.data_

            self.nics_stack[bq_indices[0]] = dialog.local_zmat_line[0]
            self.data_.nics_stack = self.nics_stack
            self.lineEdit.setText(f"✅ New local Z-Matrix added to NICS-Stack (Bq {bq_indices[0]})")

            # clean highlights and render
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_)
        
        # 3. Callback for Cancel (X) or Escape
        def on_zma_closed():
            if not is_applied:
                # delete 'base_name mod X' if it was created
                if self.data_.name != old_name:
                    model = self.file_view.model()
                    # search for new filename (now in self.data_.name)
                    matches = model.match(
                        model.index(0, 0),
                        QtCore.Qt.ItemDataRole.DisplayRole,
                        self.data_.name,
                        1,  # stop after first match
                        QtCore.Qt.MatchFlag.MatchExactly
                    )
            
                    if matches:
                        self.remove_item(matches[0], msg=False)
            
                    self.set_file_focus(old_name)
                    #self.id = old_id
                    self.plot_picked(self.data_, old_id)
                # alternative case (user created molecule)
                else: 
                    # restore initial coordinates
                    self.data_.atom_points[j] = initial_points
                    self.dataset_dict[self.data_.name] = self.data_
            
            # clean highlights and render
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_, reset=False)
            self.active_zma_dialog = None
        
        dialog.accepted.connect(on_zma_accepted)
        dialog.editor_closed.connect(on_zma_closed)
        dialog.show()

    def create_input(self):
        if not getattr(self, 'nics_stack', None):
            return "[]"
        
        rows = []
        for bq_id, entry in self.nics_stack.items():
            r_ref = int(entry['ref_r'])
            t_ref = int(entry['ref_theta'])
            p_ref = int(entry['ref_phi'])
            r_val = float(entry['r'])
            t_val = float(entry['theta'])
            p_val = float(entry['phi'])
            rows.append(f"[{r_ref}, {t_ref}, {p_ref}, {r_val:.5f}, {t_val:.5f}, {p_val:.5f}]")

        # returns clean string:
        # "[[2, 1, 6, 2.54010, 57.12518, -5.09014], [3, 0, 10, 3.15532, 73.44755, -7.99590]]"
        return '"[' + ", ".join(rows) + ']"'
    
    def copy_local_zmat(self):
        export_text = self.create_input()
        QtWidgets.QApplication.clipboard().setText(f"--zmat_pts={export_text}")
        if hasattr(self, 'lineEdit'):
            self.lineEdit.setText(f"📋 Copied {len(self.nics_stack)} NICS Z-Matrix point(s) to clipboard.")

    def write_local_zmat(self):
        path, _ = QFileDialog.getSaveFileName(
            None, 
            "Create BatchMol NICS Input", 
            f'params.txt', 
            "TXT (*.txt)"
            )
        if not path: # no file selected ("exit")
            return

        zmat_text = self.create_input()
        text = f"""# --- ORBVISTA HIGH-THROUGHPUT CONFIGURATION ---
--type nics-inp       # Generate the input grids
--nics_grid bq_zmat   # nics grid mode single bq points
--qc_target nwchem    # Target computational backend
-o bq_zmat_output     # Base name for outputs
## Bq Reference Pts and Parameters
--zmat_pts={zmat_text}
"""
        try:
            with open(path, 'w') as f:
                f.write(text)
            self.lineEdit.setText(f"✅ NICS Stack saved as BatchMol Input: {os.path.basename(path)}")
        except Exception as e:
            self.lineEdit.setText(f"❌ Error writing BatchMol Input: {e}")
    
    def reset_local_zmat(self):
        self.nics_stack = {}
        self.data_.nics_stack = None
        self.dataset_dict[self.data_.name].nics_stack = None
        self.lineEdit.setText(f"🗑️ NICS Stack cleared")

    def _remove_from_nics_stack(self, bq_idx):
        if self.nics_stack and bq_idx in self.nics_stack:
            del self.nics_stack[bq_idx]

            # if Stack is now empty, reset completely
            if len(self.nics_stack) == 0:
                self.nics_stack = {}
                self.data_.nics_stack = None
                self.dataset_dict[self.data_.name].nics_stack = None
            else:
                self.data_.nics_stack = self.nics_stack
                self.dataset_dict[self.data_.name].nics_stack = self.nics_stack

            # clean highlights and render
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_) 
            self.lineEdit.setText(f"🗑️ Removed Bq {bq_idx} from NICS-Stack")

# end color change by right click

##### Mpl 2D Rightclick Menu ####
## Step-View (Energy Profile, IR Spectrum) Right-Click Menu
    def show_2d_menu(self, position, active_canvas=None):
        """
        Called when the user right-clicks on the 2D plotter.
        """
        if active_canvas is not None:
            canvas = active_canvas
            plot_type = "ir"
        else:
            canvas = self.profile_canvases[0]
            plot_type = "energy"

        if canvas is None:
            return
            
        menu = QtWidgets.QMenu(self)

        # 1. Defined menu structure (easy to extend)
        actions = {
            "Save Image": self.handle_save_image,
            "Copy Image": self.handle_copy_image,
            "Save Data": self.handle_save_data,
            "Copy Data": self.handle_copy_data,
            "Change Background": self.handle_change_bgr,
            "Change Line Color": self.handle_change_line,
        }

        # 2. Add actions dynamically
        for label, function_ref in actions.items():
            action = menu.addAction(label)
            # FIX: We now pass the live canvas object and the type string instead of an index!
            action.triggered.connect(lambda _, f=function_ref, c=canvas, t=plot_type: f(c, t))

        # 3. CORRECTION: Show the menu at the exact global mouse position
        global_pos = canvas.mapToGlobal(position)
        menu.exec(global_pos)

    def handle_save_image(self, canvas, plot_type):
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image.png", "Image (*.png)")
        if path:
            # FIX: We save directly from the passed canvas object! Works for main UI and Dialogs seamlessly.
            canvas.axes.figure.savefig(path)
            
            # Use the descriptive string for your status line feedback
            if plot_type == "energy":
                self.lineEdit.setText(f"✅ Energy profile saved, {os.path.basename(path)}")
            elif plot_type == "ir":
                self.lineEdit.setText(f"✅ IR Spectrum saved, {os.path.basename(path)}")

    def handle_copy_image(self, canvas, plot_type):
        # save the figure to a bytes buffer in PNG format
        buffer = io.BytesIO()
        canvas.figure.savefig(buffer, format='png', bbox_inches='tight')
        
        # In QImage umwandeln und in Clipboard laden
        image = QtGui.QImage.fromData(buffer.getvalue())
        QtWidgets.QApplication.clipboard().setImage(image)
        if plot_type == "energy":
            self.lineEdit.setText(f"✅ Energy profile image copied to clipboard")
        elif plot_type == "ir":
            self.lineEdit.setText(f"✅ IR Spectrum image copied to clipboard")

    def handle_save_data(self, canvas, plot_type):
        # Suggest a dynamic filename based on the dataset
        default_name = f"{self.data_.name}_energy.txt" if plot_type == 'energy' else f"{self.data_.name}_ftir.txt"
        
        path, _ = QFileDialog.getSaveFileName(None, "Save Data", default_name, "Data Files (*.txt *.dat);;All Files (*)")
        if not path:
            return

        if plot_type == 'energy': # Energy profile
            if self.data_ is None: 
                return
            
            with open(path, 'w') as f:
                try:
                    # Comment line for metadata
                    f.write(f"# Energy Profile | File Name: {self.data_.name}\n")
                    # Header aligned perfectly to the right across the columns
                    f.write(f"{'Step':>6}\t{'Energy (au)':>18}\n")
                    
                    for i, energy in enumerate(self.data_.energies):
                        if energy is not None:
                            f.write(f"{i:6d}\t{energy:18.10f}\n")
                        else:
                            f.write(f"{i:6d}\t{'None':>18}\n")
                            
                    self.lineEdit.setText(f"✅ Energy profile saved to: {os.path.basename(path)}")
                except Exception as e:
                    self.lineEdit.setText(f"❌ Error writing energy profile: {e}")

        elif plot_type == 'ir': # FTIR Spectrum
            x, y, x_mode, y_mode, gamma, w_gauss = self.ir_dialog.get_ftir_data()

            y_unit = 'km/mol' if y_mode == "Absorbance" else ''
            # CORRECTION: Plain optical cm^-1 instead of LaTeX syntax for text files
            x_unit = 'cm^-1' if x_mode == "Wavenumber" else 'µm'
            
            with open(path, 'w') as f:
                try:
                    # Metadaten-Zeile als sauberer Kommentar
                    f.write(f"# FWHM: {gamma} | Voigt (G/L): {w_gauss} | File Name: {self.data_.name}\n")
                    
                    head_x = f"{x_mode} ({x_unit})"
                    head_y = f"{y_mode} ({y_unit})"
                    f.write(f"{head_x:>15}\t{head_y:>18}\n")
                    
                    for i in range(len(x)):
                        f.write(f"{x[i]:15.4f}\t{y[i]:18.6f}\n")
                        
                    self.lineEdit.setText(f"✅ FTIR Spectrum saved to: {os.path.basename(path)}")
                except Exception as e:
                    self.lineEdit.setText(f"❌ Error writing FTIR spectrum: {e}")

    def handle_copy_data(self, canvas, plot_type):
        if plot_type == 'energy': # Energy Profile
            # Perfectly aligned header (width 6 for the index, 18 for the energy)
            lines = [f"{'i':>6}\t{'Energy (au)':>18}"]
            for i, energy in enumerate(self.data_.energies):
                if energy is not None:
                    # Correct alignment: i right-aligned (6 characters), energy as float (18 characters, 10 decimal places)
                    lines.append(f"{i:6d}\t{energy:18.10f}")
                else:
                    lines.append(f"{i:6d}\t{'None':>18}")
                    
            output = "\n".join(lines)
            pyperclip.copy(output)
            self.lineEdit.setText(f"ℹ️ {self.data_.name} profile copied to clipboard")
            
        elif plot_type == 'ir': # FTIR Spectrum
            x, y, x_mode, y_mode, gamma, w_gauss = self.ir_dialog.get_ftir_data()
            
            y_unit = 'km/mol' if y_mode == "Absorbance" else ''
            x_unit = 'cm^-1' if x_mode == "Wavenumber" else 'µm'
            
            # Header 1: metadata
            lines = [f"# FWHM: {gamma} | Voigt (G/L): {w_gauss} | File: {self.data_.name}"]
            
            # Header 2: column headings perfectly aligned to the widths (15 characters for X, 18 for Y)
            head_x = f"{x_mode} ({x_unit})"
            head_y = f"{y_mode} ({y_unit})"
            lines.append(f"{head_x:>15}\t{head_y:>18}")
            
            # Datenzeilen ausrichten
            for i in range(len(x)):
                # X value (15 characters wide, 4 decimal places)
                # Y value (18 characters wide, 6 decimal places)
                lines.append(f"{x[i]:15.4f}\t{y[i]:18.6f}")
                
            output = "\n".join(lines)
            pyperclip.copy(output)
            self.lineEdit.setText(f"ℹ️ FTIR Spectrum {self.data_.name} copied to clipboard")

    def handle_change_bgr(self, canvas, plot_type):
        color = QColorDialog.getColor(QColor("white"), self, "Select color")
        if color.isValid():
            ax = canvas.axes
            text_color = "black" if self.is_color_light(color) else "white"

            # 1. Set the background colors for the figure and plotting area
            canvas.figure.set_facecolor(color.name())
            ax.set_facecolor(color.name())
        
            # 2. Recolor ticks and axis numbers
            ax.tick_params(colors=text_color, which='both')
        
            # 3. CORRECTION: Explicitly recolor axis labels (X and Y)
            ax.xaxis.label.set_color(text_color)
            ax.yaxis.label.set_color(text_color)
        
            # 4. CORRECTION: Explicitly recolor the title
            ax.title.set_color(text_color)
        
            # Y-Offset (z.B. wissenschaftliche Notation 1e-5)
            ax.yaxis.get_offset_text().set_color(text_color)
        
            # Frame (Rahmenlinien des Plots)
            for spine in ax.spines.values():
                spine.set_edgecolor(text_color)
        
            # 5. CORRECTION: Adjust grid lines to match the color scheme
            # For a light background, we use a subtle dark gray with transparency,
            # for a dark background, we use the reliable white.
            grid_color = "black" if text_color == "black" else "white"
            ax.grid(True, linestyle="--", alpha=0.15, color=grid_color)

            canvas.draw()

    def handle_change_line(self, canvas, plot_type):
        # We retrieve the current color as the default value if one is already set
        current_color = getattr(self, 'ftir_line_color', "#FF2600EA")
        
        color = QColorDialog.getColor(QColor(current_color), self, "Select Curve/Line Color")
        if color.isValid():
            ax = canvas.axes

            if plot_type == 'ir': 
                # 1. CORRECTION: Anchor the color rigidly in the class memory!
                self.ftir_line_color = color.name()
                
                # 2. Recolor the current line in the window immediately
                if ax.lines:
                    for line in ax.lines:
                        line.set_color(self.ftir_line_color)
            elif plot_type == 'energy':
                if ax.lines:
                    for line in ax.lines:
                        line.set_color(color.name())
            
            canvas.draw()
            self.lineEdit.setText("✅ Plot line color successfully updated.")

### Analysis ###
###### 2D Slicing ######
    def open_2d_slicing(self):
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<2:
            QMessageBox.information(self, "2D Slicing", f"No Molecule loaded")
            return  # Absolute failsafe: there is no molecule loaded!
        if self.data_.type not in {'gpaw_dens_cube', 'gpaw_band_cube', 'gpaw_esp_cube', 
                                   'dens_cube', 'mo_cube', 'esp_cube', 'molden'} and self.data_.type != 'nics':
            QMessageBox.information(self, "2D Slicing", f"Select one valid cube or molden file")
            return
        
        j = self.id  # only current step
        tenso_list = []
        nics_iso = []
        grid_data = []
        grid_points = []
        mode = ''
        molden_dict = {}
        atm_points = self.data_.atom_points[j]
        atm_types = self.data_.atom_types[j]
        if self.data_.type == 'nics':
            mode = 'nics'
            # Separate real atom coordinates and indices from Bq coordinates (nics_points)
            all_points = self.data_.atom_points[j]
            all_types = self.data_.atom_types[j]
            real_indices = []
            nics_indices = []
            
            for i in range(len(all_types)):
                if str(all_types[i]) == '0': # separate 'Bq'
                    nics_indices.append(i)
                else:
                    real_indices.append(i)
            # Build the coordinate arrays using the determined indices
            atm_types = [all_types[idx] for idx in real_indices]
            atm_points = np.array([all_points[idx] for idx in real_indices])
            grid_points = np.array([all_points[idx] for idx in nics_indices])
            tenso_list = self.data_.tensor_list
            nics_iso = self.data_.nics_iso
        elif self.data_.type in {'dens_cube', 'mo_cube', 'esp_cube'}:
            grid_points = self.data_.grid.points
            grid_data = self.data_.grid.active_scalars
            if self.data_.type == 'dens_cube':
                mode = 'rho_cube'
            elif self.data_.type == 'mo_cube':
                mode = 'mo_cube'
            elif self.data_.type == 'esp_cube':
                mode = 'esp_cube'
        elif self.data_.type in {'gpaw_dens_cube', 'gpaw_band_cube', 'gpaw_esp_cube'}:
            # === FORMAT UNIFICATION BEFORE INTERPOLATION WINDOW ===
            # Extract the absolute structural dimensions directly from PyVista's metadata
            # This bypasses the unique-array explosion before sending the data!
            nx, ny, nz = self.data_.grid.dimensions
    
            # Get the exact physical bounds of the GPAW molecule
            mins = self.data_.grid.points.min(axis=0)
            maxs = self.data_.grid.points.max(axis=0)
    
            # Reconstruct a mathematically perfect, unrotated orthogonal grid in space
            x = np.linspace(mins[0], maxs[0], nx)
            y = np.linspace(mins[1], maxs[1], ny)
            z = np.linspace(mins[2], maxs[2], nz)
    
            # Generate the perfectly aligned XYZ coordinate array
            # using 'ij' indexing to match the F-order layout of your plot_3d method
            X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    
            # Flatten the coordinates into the exact shape (N, 3) that plot_3d expects
            grid_points = np.stack([X.ravel(order='F'), Y.ravel(order='F'), Z.ravel(order='F')], axis=-1)
    
            # Pass the data values exactly 1:1 as a flat array
            grid_data = np.array(self.data_.grid.active_scalars)
            if self.data_.type == 'gpaw_dens_cube':
                mode = 'rho_cube'
            elif self.data_.type == 'gpaw_band_cube':
                mode = 'mo_cube'
            elif self.data_.type == 'gpaw_esp_cube':
                mode = 'esp_cube'     
        elif self.data_.type == 'molden':
            mode = 'molden'
            molden_dict = {'mol': self.data_.mol, 'mo_energy':self.data_.mo_energy, 
                           'mo_coeff': self.data_.mo_coeff, 'mo_occ':self.data_.mo_occ,
                           'orb_labels':self.data_.orb_labels, 'spin':self.data_.spin}
            
        # 1. Instantiate the 2D Slicing Dialog Window
        dialog = two_d_slicing(self, mode, atm_types, atm_points, grid_points, grid_data, tenso_list, nics_iso, molden_dict)
        
        # 2. Force Qt to trigger deep C++ widget destruction immediately upon window closure
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        
        result = dialog.exec()
        
        # --- HELPER FUNCTION FOR ATOMIC RESOURCE DISMANTLING ---
        def safe_dismantle_slicer(dlg):
            # A. Cleanly close the genuine PyVista 3D Plotter context
            if hasattr(dlg, 'plotter') and dlg.plotter is not None:
                try:
                    dlg.plotter.close()
                except Exception:
                    pass
            
            # B. Cleanly close and un-register the Matplotlib 2D Figure Canvas elements
            if hasattr(dlg, 'profile_canvases') and dlg.profile_canvases:
                for canvas in dlg.profile_canvases:
                    try:
                        import matplotlib.pyplot as plt
                        plt.close(canvas.figure) # Force matplotlib to release the figure from cache
                    except Exception:
                        pass

        # CASE A: The user confirmed and pressed APPLY / ACCEPT
        if result == QtWidgets.QDialog.DialogCode.Accepted:
            safe_dismantle_slicer(dialog)
            del dialog
            return
        
        # CASE B: User canceled or closed the window via 'X'
        else:
            safe_dismantle_slicer(dialog)
            del dialog

#### NEB Tool ######
    def neb_tool(self):
        # Sanity check for empty viewports before launching the structural interpolator
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id]) < 2:
            id = 0 
            name = ""
        else:  # Current active file slice
            id = self.id  
            name = self.data_.name

        # 1. Instantiate the modal dialog window
        dialog = NEB_Tool(self, name, id)
        
        # 2. FIX: Force Qt to trigger deep C++ widget destruction immediately upon window closure
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        
        # Execute modally
        result = dialog.exec()
                
        # CASE A: The user has edited the data and pressed APPLY / ACCEPT
        if result == QtWidgets.QDialog.DialogCode.Accepted:
            # Explicitly loop through and safely dismantle all active VTK/PyVista plotters
            if hasattr(dialog, 'geo_plotters') and dialog.geo_plotters:
                for plt in dialog.geo_plotters:
                    try:
                        plt.close() # Destroys the OpenGL context and releases RAM
                    except Exception:
                        pass
            
            # Wipe local references to invoke Python's Garbage Collector instantly
            del dialog
            return

        # CASE B: User canceled or closed the window via 'X'
        else:
            if hasattr(dialog, 'geo_plotters') and dialog.geo_plotters:
                for plt in dialog.geo_plotters:
                    try:
                        plt.close()
                    except Exception:
                        pass
            del dialog

#### BDF Viewer #####
    def bdf_viewer(self):
        # Sanity check for empty viewports before launching the structural interpolator
        ######
        bdf_dict = {
            key: data_obj
            for key, data_obj in self.dataset_dict.items()
            if getattr(data_obj, 'type', None) == 'bdf'
        }

        if not bdf_dict:
            QMessageBox.information(self, "BDF Player", "No BatchMol Data Files (BDF) found!")
            return
        
        dialog = BDF_Viewer(self, bdf_dict)
        # 2. FIX: Force Qt to trigger deep C++ widget destruction immediately upon window closure
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        
        # Execute 
        result = dialog.exec()

        # --- HELPER FUNCTION FOR ATOMIC RESOURCE DISMANTLING ---
        def safe_dismantle_dlg(dlg):
            # A. Cleanly close the genuine PyVista 3D Plotter context
            if hasattr(dlg, 'plotter') and dlg.plotter is not None:
                try:
                    dlg.plotter.close()
                except Exception:
                    pass

        # CASE A: The user confirmed and pressed APPLY / ACCEPT
        if result == QtWidgets.QDialog.DialogCode.Accepted:
            safe_dismantle_dlg(dialog)
            del dialog
            return
        
        # CASE B: User canceled or closed the window via 'X'
        else:
            safe_dismantle_dlg(dialog)
            del dialog

### Import and File Management
    def set_file_focus(self, key):
        start_index = self.list_model.index(0,0)
        matching_indices = self.list_model.match(
            start_index, 
            Qt.ItemDataRole.DisplayRole, 
            key, 
            1, 
            Qt.MatchFlag.MatchExactly
        )
        if matching_indices:
            idx = matching_indices[0]
            selection_model = self.file_view.selectionModel()
            selection_model.select(idx, selection_model.SelectionFlag.ClearAndSelect)
            selection_model.setCurrentIndex(idx, selection_model.SelectionFlag.Current)
            #self.file_select()

    def read_xyz(self):
        filters = "Trajectory files (*.xyz *.fxyz *.bxyz);; All Files (*.*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load Trajectory", "", filters
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None
            
            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_xyz(name)
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # track successful imports
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
            
            # Synchronisiere die GUI-Liste
            self.list_model.setStringList(current)
            
            # === 1. Error-DIALOG  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "XYZ Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )
            
            # === 2. SAFE FOCUS GUARD (prevents KeyError) ===
            if last_successful_key:
                # set gui focus to last imported file 
                # triggers "File selected" 
                self.set_file_focus(last_successful_key)
            elif current:
                # in case no import was successful, last existing element is selected
                self.set_file_focus(current[-1])

    def read_zma(self):
        filters = "Z-Matrix files (*.mop *.zma);; All Files (*.*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
        self, "Load Z-Matrix", "", filters)
        if files:
            current=self.list_model.stringList()
            failed_files = []
            last_successful_key = None
            for name in files:
                fname=os.path.basename(name)
                try:
                    new_data = MoleculeData.from_zma(name)
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # track successful imports
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
            # synchronize GUI List
            self.list_model.setStringList(current)
            # Error Message
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "Z-MATRIX Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )
            if last_successful_key:
                # set file_view focus on last imported file
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def read_log(self):
        filters = "QC Output files (*.log *.out *.arc);; All Files (*.*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(self, "Load QC Output", "", filters)
        
        if files:
            self.lineEdit.setText("ℹ️ Log file parser started ... ")
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for filepath in files:
                try: 
                    fname = os.path.basename(filepath)
                    
                    # 1. Fallback Equalizer: Catch your custom "error" marker object cleanly
                    raw_data = MoleculeData.from_log(filepath)
                    if not raw_data or raw_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid quantum chemistry file format")
                        continue

                    # 2. THE SPECIAL CASE: Unwrap combined multi-step jobs (e.g., opt/freq)
                    if isinstance(raw_data.type, list):
                        # Safely strip extensions to get a clean base string (e.g., 'pyridine')
                        base = os.path.splitext(fname)[0]
                        
                        # Build optimization data segment
                        opt_obj = MoleculeData(
                            name=f"{base}_opt",
                            type=raw_data.type[0],
                            atom_types=raw_data.atom_types[0],
                            atom_points=raw_data.atom_points[0],
                            energies=raw_data.energies[0]
                        )
                
                        # Build vibration data segment
                        freq_obj = MoleculeData(
                            name=f"{base}_freq",
                            type=raw_data.type[1],
                            atom_types=raw_data.atom_types[1],
                            atom_points=raw_data.atom_points[1],
                            frequencies=raw_data.frequencies[1],
                            modes=raw_data.modes[1],
                            types=raw_data.types[1],
                            points=raw_data.points[1],
                            energies=[raw_data.energies[1]],
                            en=[raw_data.en[1]],  
                            intensities=[raw_data.intensities[1]]
                        )
                        
                        # Feed both slices separately into your dictionary mapping layers
                        for obj in [opt_obj, freq_obj]:
                            # if dataset name already exists
                            if obj.name not in current:
                                self.dataset_dict[obj.name] = obj
                                current.append(obj.name)
                                # FIX A: Lock focus on the actually generated RAM key, NOT the raw filename!
                                last_successful_key = obj.name
                            else:
                                k_name = self.create_new_name(obj.name)  # Generate a unique name if a duplicate exists
                                self.dataset_dict[k_name] = obj
                                current.append(k_name)
                                last_successful_key = k_name

                    # 3. THE STANDARD CASE: Single type calculations (opt, freq, nics, SP, etc.)
                    else:
                        if fname not in current:
                            self.dataset_dict[fname] = raw_data
                            current.append(fname)
                            last_successful_key = fname
                        else:
                            k_name = self.create_new_name(fname)  # Generate a unique name if a duplicate exists
                            self.dataset_dict[k_name] = raw_data
                            current.append(k_name)
                            last_successful_key = k_name
                
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")

            # Synchronize layout list engine entries
            self.list_model.setStringList(current)  
            
            # === FIX B: CONDITIONAL POP-UP DIALOG ===
            # We strictly prevent empty critical boxes from flashing up on clean runs
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "LOG File Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )
            
            # === FIX C: SAFE FOCUS GUARD (KeyError Protection) ===
            if last_successful_key and last_successful_key in self.dataset_dict:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_mo_cube(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load MO Cube", "", "output file (*.cube)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_cube(name)
                    
                    # Guard
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid cube file format")
                        continue
                    new_data.type = "mo_cube"
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname

                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  #
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")

            # Sync GUI List
            self.list_model.setStringList(current)

            # === 1. Error Message ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "Cube Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD (KeyError) ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_dens_cube(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load Dens Cube", "", "output file (*.cube)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_cube(name)
                    
                    # Failsafe-Guard
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid cube file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname

                    new_data.type = "dens_cube"
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. Error Message ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "Density Cube Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_esp_cube(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load ESP Cube", "", "output file (*.cube)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_cube(name)
                    
                    # Guard
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid cube file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    new_data.type = "esp_cube"
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  #
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "ESP Cube Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_gpaw_band_cube(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load Band Cube", "", "output file (*.cube)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_gpaw_cube(name)
                    # Guard
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid GPAW cube file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    new_data.type = "gpaw_band_cube"
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "GPAW Band Cube Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_gpaw_dens_cube(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load GPAW Dens Cube", "", "output file (*.cube)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_gpaw_cube(name)
                    # Guard
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid GPAW cube file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    new_data.type = "gpaw_dens_cube"
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Synchronisiere die GUI-Liste
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "GPAW Density Cube Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_gpaw_esp_cube(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load GPAW ESP Cube", "", "output file (*.cube)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_gpaw_cube(name)
                    
                    # Guard
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid GPAW cube file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    new_data.type = "gpaw_esp_cube"
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "GPAW ESP Cube Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_molden(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load molden file", "", "output file (*.molden)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_molden(name)
                    # Guard
                    if not new_data:
                        failed_files.append(f"- {fname}: not a valid molden file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "Molden Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_fchk(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load fchk file", "", "output file (*.fchk)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.from_fchk(name)
                    
                    # Guard: if reading of the Formatted Checkpoint File failes
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid fchk file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "FCHK Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def load_bdf(self):
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load BDFfile", "", "output file (*.bdf)"
        )
        if files:
            current = self.list_model.stringList()
            failed_files = []
            last_successful_key = None

            for name in files:
                fname = os.path.basename(name)
                try:
                    new_data = MoleculeData.load_bdf(name)
                    new_data.is_gpaw = False
                    if getattr(new_data, 'is_gpaw', None) is None: new_data.is_gpaw = False
                    
                    # Guard: 
                    if not new_data or new_data.name == "error":
                        failed_files.append(f"- {fname}: not a valid bdf file format")
                        continue
                    # if dataset name already exists
                    if fname in current:
                        k_name = self.create_new_name(fname)
                    else:
                        k_name = fname
                    self.dataset_dict[k_name] = new_data
                    current.append(k_name)
                    last_successful_key = k_name  # 
                except Exception as e:
                    failed_files.append(f"- {fname}: {e}")
                        
            # Sync
            self.list_model.setStringList(current)

            # === 1. POP-UP  ===
            if failed_files:
                error_text = "\n".join(failed_files)
                QtWidgets.QMessageBox.critical(
                    self, 
                    "BDF Import Errors", 
                    f"The following file(s) failed to import:\n\n{error_text}"
                )

            # === 2. SAFE FOCUS GUARD  ===
            if last_successful_key:
                self.set_file_focus(last_successful_key)
            elif current:
                self.set_file_focus(current[-1])

    def remove_item(self, index, msg=True):
        """
        Removes a specific dataset from the workspace via double-click on the file view list,
        safely cleaning up dependencies and triggering a reset if the active file is deleted.
        """
        if not index.isValid():
            return
            
        item_name = index.data()
        
        # IF-WEICHE TRIMS REDUNDANCY: If the deleted item is the currently selected one,
        # we delegate the massive cleanup block directly to our robust rest_file_select()!
        if self.data_ is not None and self.data_.name == item_name:
            # Clear 3D canvas actors and 2D profile plotting vectors
            self.plotter.clear_actors()
            self.profile_canvases[0].axes.clear()
            self.profile_canvases[0].draw()
            
            # Reset standard label typography
            self.label.setText("No selection")
            self.lineEdit.setText("")
            
            # Symmetrically wipe all internal states, undo stacks, grids, and spectral windows
            self.rest_file_select()
            
        # Remove the dataset entry from the core Python RAM storage
        if item_name in self.dataset_dict:
            del self.dataset_dict[item_name]
            
        # Mutate the Qt list model to remove the graphical row dynamically
        self.file_view.model().removeRow(index.row())

        keys = list(self.dataset_dict.keys())
        if len(keys) >0:
            key = self.dataset_dict[keys[0]].name
            self.set_file_focus(key)
            txt = f"⚠️ Dataset '{item_name}' deleted, dataset '{key} selected"
        else:
            txt = f"⚠️ Dataset '{item_name}' deleted, create new Molecule to continue"

        if msg:
            self.lineEdit.setText(txt)
        else:
            self.lineEdit.setText(f"⚠️ Z-Matrix editing canceled")

    def is_color_light(self, qcolor):
        # Retrieve RGB values (0-255)
        r, g, b = qcolor.red(), qcolor.green(), qcolor.blue()
        
        # HSP luminance formula (accounts for human perception)
        # Values > 127.5 are considered "light"
        brightness = (0.299 * r + 0.587 * g + 0.114 * b)
        return brightness > 127.5

    def _reset_dialog_variable(self):
        """Verhindert, dass Python auf ein bereits gelöschtes C++-Objekt verweist."""
        self.ir_dialog = None

    def rest_file_select(self):
        self.plotter.set_background("#19135BED")

        self.highlight_ids = []
        self.rosa_highlight_ids = []
        self.green_highlight_ids = []
        self.cyan_highlight_ids = []
        self.freq_model.setStringList([]) # reset frequency list
        self.reset_bounding_plane_preview()

        self.orb_mesh = None
        self.mesh_args = []
        self.ESP_mesh = None
        self.current_mode = None
        self.nics_mode = ''
        self.nics_plane = None
        self.nics_scalar = ''
        self.sb_color = (0.5, 0.5, 0.5)
        
        # nics
        self.hide_bq.blockSignals(True)
        self.hide_bq.setChecked(False)
        self.hide_bq.blockSignals(False)
        self.show_bq = True
        self.reset_nics_arrows()

        with QtCore.QSignalBlocker(self.tensor_scaling):
            self.label_tensor_scale.setVisible(False)
            self.tensor_scaling.setVisible(False)
            self.tensor_scaling.setValue(1.0)
        self.rep_type = None

        self.input_v_min.setText("")
        self.input_v_max.setText("")
        self.autoscale.setChecked(True)
        self.mo_list_model.setStringList([]) # delete MO list
        self.mo_list_beta_model.setStringList([]) # delete beta MO list

        self.software_select_changed('ORCA') # Reset Input Generator

        # reset profile view
        canvas = self.profile_canvases[0]
        ax = canvas.axes
        ax.clear()
        canvas.figure.set_facecolor('#19135B')
        ax.set_facecolor('#19135B')
        canvas.draw()

        # rest undo/redo
        self.undo_stack = []
        self.redo_stack = []

        # reset NICS Stack for Bq Point Input (BatchMol)
        self.nics_stack = {}

        self.data_ = None
        self.id = None

        self.amplitude.setValue(0.4)
        #close potentially open IR Spec Dialog
        if self.ir_dialog is not None:
            try:
                self.ir_dialog.close() # Schließt das Fenster und triggert das Löschen
            except RuntimeError:
                pass # Falls es bereits im Hintergrund gelöscht wurde
            self.ir_dialog = None

        self.fine_plane = self.scalar_title = self.v_min = self.v_max = None
        self.plotter.clear_actors()

    def file_select(self):
        self.rest_file_select()

        selection = self.file_view.selectionModel().selectedIndexes()
        if len(selection) == 0: return

        # two files selected: check if they are a valid cube pair (dens + esp)
        if len(selection) == 2:
            items = [index.data() for index in selection]
            data_1 = self.dataset_dict.get(items[0])
            data_2 = self.dataset_dict.get(items[1])
            
            # check for valid cube pair: one must be density, the other ESP
            allowed_dens = {"dens_cube", "gpaw_dens_cube"}
            allowed_esp = {"esp_cube", "gpaw_esp_cube"}
            gpaw = {"gpaw_dens_cube", "gpaw_esp_cube"}
            
            if (data_1.type in allowed_dens or data_2.type in allowed_dens) and \
            (data_1.type in allowed_esp or data_2.type in allowed_esp):
                
                # indepent of order, dens cube is always data_1, esp cube is always data_2
                dens_data = data_1 if data_1.type in allowed_dens else data_2
                esp_data = data_1 if data_1.type in allowed_esp else data_2
                
                # Link data
                self.data_ = dens_data
                self.data_.esp_link = esp_data
                self.current_mode = 'combined_esp'
                if data_1.type in gpaw or data_2.type in gpaw:
                    self.data_.is_gpaw = True

                self.id = 0
                self.init(self.data_)
                #self.draw_esp_cube()  # Direkt unsere neue Zeichenroutine aufrufen
        
        elif len(selection) == 1:
            item = selection[0].data()
            self.data_ = self.dataset_dict.get(item)  
        if self.data_ is None: return

        # reset input window
        self.software_select.setCurrentText("ORCA")
        self.job_type_select.setCurrentText("opt")
        self.method_select.setCurrentText("HF")
        self.basis_select.setCurrentText("")
        self.charge.setValue(0)
        self.mem_edit.setText("2000")
        self.n_proc.setValue(8)
        
        # Case 1: Optimization or Trajectory File
        if self.data_.type == 'opt':
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ Trajectory '{self.data_.name}' loaded: Found {len(self.data_.energies)} optimization steps.")
            self.stackedWidget.setCurrentIndex(0)
        # Case 1b: XYZ File
        if self.data_.type in {'xyz', 'new', 'new_unsaved'}:
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ Molecular geometry '{self.data_.name}' successfully loaded from XYZ file.")
            self.stackedWidget.setCurrentIndex(0)

        if hasattr(self.data_, 'nics_stack') and self.data_.nics_stack is not None:
            self.nics_stack = self.data_.nics_stack

        # Case 2: Frequency File
        elif self.data_.type == 'freq':
            freq = self.data_.frequencies
            intensities = self.data_.intensities
            if isinstance(intensities, list) and len(intensities) > 0:
                if isinstance(intensities[0], list):
                    intensities = intensities[0]
            # Frequency files show equilibrium geometry by default 
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ Vibrational data '{self.data_.name}' successfully loaded.")

            # In both cases, automatically populate 'Select Freq' list in the interface!
            f_list = []
            for i, f in enumerate(freq):
                inst = intensities[i] if i < len(intensities) else 0.0
                label = f"mode {i:2d}: {f:7.1f} cm⁻¹ Int.: {inst:4.1f} km/mol"
                f_list.append(label)
            self.freq_model.setStringList(f_list)
            self.stackedWidget.setCurrentIndex(1)
            #######
        # Case 3: NICS
        elif self.data_.type == 'nics':
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ NICS data '{self.data_.name}' successfully loaded.")
            self.stackedWidget.setCurrentIndex(0)

        # Case 4: Cube Files (MO, Density, ESP, GPAW)
        elif self.data_.type in {'mo_cube', 'dens_cube', 'esp_cube', 'gpaw_band_cube', 'gpaw_dens_cube', 'gpaw_esp_cube'}:
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ CUBE file '{self.data_.name}' ({self.data_.type}) successfully loaded.")
            self.stackedWidget.setCurrentIndex(0)

        # Case 5: molden or fchk files
        elif self.data_.type == 'molden':
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ MOLDEN/FCHK File '{self.data_.name}' successfully loaded.")

            is_unrestricted = isinstance(self.data_.mo_energy[0],(list, tuple, np.ndarray))
            if is_unrestricted:  # UKS/UHF
                energy_sets = self.data_.mo_energy
                occ_sets = self.data_.mo_occ
            else: # closed shell
                energy_sets = [self.data_.mo_energy]
                occ_sets = [self.data_.mo_occ]
            for j in range(len(energy_sets)):
                energies = energy_sets[j]
                occs = occ_sets[j]
                orbital_strings = []
                for i in range(len(energies)):
                    e = energies[i]
                    occ = occs[i]
                    # Formatting: Index (3 digits), Energy (8.4f), Occupation (1.1f)
                    label = f"{i:3d}: {e:8.4f} Ha (Occ: {occ:1.1f})"
                    orbital_strings.append(label)
                self.mo_models[j].setStringList(orbital_strings)
            self.stackedWidget.setCurrentIndex(2)

        elif self.data_.type == 'bdf':
            self.id = 0
            self.init(self.data_)
            self.plot_picked(self.data_, 0)
            self.lineEdit.setText(f"✅ BatchMol Data File '{self.data_.name}' successfully loaded.")
            self.stackedWidget.setCurrentIndex(0)

        self._redraw_and_render(self.data_)

    # Plot IR Spectrum
    def plot_ir_clicked(self):
        if self.data_ is None or self.data_.type != 'freq':
            self.lineEdit.setText("⚠️ No frequency data loaded, cannot plot IR spectrum.")
            return
        # IR Spec.     
        self.ftir_line_color = "#FF2600EA" # reset
        # Create and launch the separate, safe IR window 
        # pass references to your existing menus and pick-handlers!
        self.ir_dialog = IRSpecDialog(
            parent=self, 
            data_object=self.data_, 
            context_menu_handler=self.show_2d_menu, 
            pick_handler=self.on_step_picked
        )
    
        # Event if user closes Dialog 'X'
        self.ir_dialog.destroyed.connect(self._reset_dialog_variable)
    
        # Open as non-modal window so the user can look at both 3D view and spectrum!
        self.ir_dialog.show()
    
        # Safely ensure PyVista mouse coordinates stay active
        self.mouse_start_pos = None
        if hasattr(self, 'plotter'):
            self.plotter.interactor.setFocus()
    
    # Context Menu 'File Select'
    def show_context_menu(self, position):
        # determine which item was right-clicked
        index = self.file_view.indexAt(position)
        
        # dont show menu if no valid item was clicked
        if not index.isValid():
            return
            
        # 4. create the context menu and add actions
        menu = QMenu(self)
        copy_xyz_action = menu.addAction("XYZ: Copy last step to clipboard")
        copy_zma_action = menu.addAction("Z-Matrix: Copy last step to clipboard")
        dublicate_data_action = menu.addAction("Dublicate Dataset")
        rename_data_action = menu.addAction("Rename Dataset")

        # Open the menu at the current mouse position (global)
        # mapToGlobal converts the ListView coordinates to screen coordinates
        action = menu.exec(self.file_view.mapToGlobal(position))

        # IMPORTANT: If the user closes the menu by clicking elsewhere
        if action is None:
            # We still need to restore the original selection,
            # because the right-click has already visually moved the bar!
            self.restore_original_selection()
            return
        
        # Read the dataset from the model (returns the text/path)
        item_data = index.data(Qt.ItemDataRole.DisplayRole)
        j = -1 # last point
        temp_data = self.dataset_dict.get(item_data)

        # safe guard: if the dataset is None, we do nothing
        if not temp_data:
            return
        
        n_atoms = len(temp_data.atom_types[j])
        xyz_block = []
        # loop through each atom and format the XYZ string
        for i in range(n_atoms):
            atom_coord = temp_data.atom_points[j][i]
            at_num = temp_data.atom_types[j][i]
            symbol = Z_TO_SYMBOL.get(at_num, "X") # 'X' Fallback
            xyz_block.append(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")
        full_xyz_string = "".join(xyz_block)
        
        # 5. Execute the action when "Copy" is selected
        if action == copy_xyz_action:
            pyperclip.copy(full_xyz_string)
            self.lineEdit.setText(f"ℹ️ Last Step of {temp_data.name} copy as xyz to clipboard")
        elif action == copy_zma_action:
            z_mat = xyz_to_mopac_zmat(full_xyz_string, header=False)
            if isinstance(z_mat, list):
                z_mat_string = "\n".join(z_mat)
            else:
                z_mat_string = z_mat
            pyperclip.copy(z_mat_string)
            self.lineEdit.setText(f"ℹ️ Last Step of {temp_data.name} copy as Z-Matrix to clipboard")
        elif action == dublicate_data_action:
            new_dataset = copy.deepcopy(temp_data)
            new_name = self.create_new_name(base_name=temp_data.name, spacer=" copy ")
            new_dataset.name = new_name
            #update File List
            current_files = self.list_model.stringList()
            # Add the names to the list and save them in the model
            current_files.append(new_name)
            self.list_model.setStringList(current_files)
            # Register new dataset under new_name
            self.dataset_dict[new_name] = new_dataset        
        elif action == rename_data_action:
            if index.isValid():
                self.file_view.edit(index)
                return
        # call procedure to restore original selection
        self.restore_original_selection()

    def _handle_rename_dict_update(self, top_left, bottom_right, roles=None):
        # terminate if name was not changed
        if roles and Qt.ItemDataRole.EditRole not in roles:
            return
            
        new_name = top_left.data(Qt.ItemDataRole.DisplayRole)

        # retrieve current key list from 'file_view'
        # which does not contain the old key anymore
        # but still in dataset_dict.keys()
        current_files = self.list_model.stringList()
        
        # find old key (now missing in list_model)
        old_name = None
        for key in self.dataset_dict.keys():
            if key not in current_files:
                old_name = key
                break

        # empty string
        if not new_name:
            if old_name:
                # block signal to prevent infinite loop
                self.list_model.blockSignals(True)
                
                # put back old name
                self.list_model.setData(top_left, old_name, Qt.ItemDataRole.EditRole)
                
                self.list_model.blockSignals(False)
                
            self.restore_original_selection()
            return
        
        # Update Dictionary (if old_name was found)
        if old_name and old_name != new_name:
            # exchange 'key' (= new_name) in dictionary
            self.dataset_dict[new_name] = self.dataset_dict.pop(old_name)
            # change property 'name' of data object under 'key'
            self.dataset_dict[new_name].name = new_name
            
        # clean-up
        self.restore_original_selection()

    def restore_original_selection(self):
        # Reset to original selection
        found_indexes = self.file_view.model().match(
        self.file_view.model().index(0, 0),  # starting index (first row, first column)
        Qt.ItemDataRole.DisplayRole,         # searching in the display role
        self.data_.name,                          # searching for the current dataset name
        1,                                   # Only 1 match required
        Qt.MatchFlag.MatchExactly            # Exact match
        )
        
        if found_indexes:
            target_index = found_indexes[0]    
            # Reset the internal focus pointer
            self.file_view.setCurrentIndex(target_index)
            # Reset the blue selection bar in the GUI
            self.file_view.selectionModel().select(
                target_index, 
                QItemSelectionModel.SelectionFlag.ClearAndSelect
            )

    def amplitude_changed(self):
        # check for dataset
        if not hasattr(self, 'data_') or not getattr(self.data_, 'modes', None):
            return

        index = self.freq_view.currentIndex()
        if index.isValid():
            self.freq_select(index)
        
    def freq_select(self, index):
        base_geometry = self.data_.points
        modes_dict = self.data_.modes
      
        n_mode = index.row()
        
        # By default, we select the first vibration mode 
        active_mode = n_mode if n_mode in modes_dict else list(modes_dict.keys())[0]

        n_steps = 24
        ampl = self.amplitude.value()
        # Generate the artificial vibration trajectory (n_steps)
        vib_trajectory = generate_vibration_trajectory(base_geometry, modes_dict[active_mode], amplitude=ampl, steps=n_steps)

        self.data_.atom_points = vib_trajectory

        # copy static atom types from the original data
        # as a NumPy array for each of the n_steps vibration frames.
        static_types = np.array(self.data_.types, dtype=int).flatten()
        self.data_.atom_types = [np.copy(static_types) for _ in range(len(vib_trajectory))]
        phase_array = np.linspace(0, 2 * np.pi, n_steps, endpoint=False)

        base_en = self.data_.en[0] if isinstance(self.data_.en, (list, np.ndarray)) else self.data_.en
        sinus_energies = base_en + np.sin(phase_array) * 0.5
        self.data_.energies = sinus_energies

        self.init(self.data_)
        self.plot_picked(self.data_, 0)

    def init(self, data_):
        n = len(data_.energies)
        x = range(n)
        y = data_.energies
        self.energy_profile(x,y)
        self.id = 0

        formula, mult = self.gen_formula(self.data_.atom_types[self.id])
        self.formula_label.setText(formula)
        self.mult.setValue(mult)
        self.reset_bounding_plane_preview()
        self._redraw_and_render(data_, reset=False)

    def plot_picked(self, data_, idx):  # select point in Energy Profile
        x = idx
        y = data_.energies[idx]

        self.draw_point(x, y, idx, data_)

    def draw_point(self, x, y, id, data_):
        self.update_point(x,y)
        try:
            plotter = self.plotter
            plotter.clear_actors() # clear PyVista Plotter 
            visual_objects = draw_mol(data_.atom_points[id], data_.atom_types[id])
            for mesh, args in visual_objects:
                    plotter.add_mesh(mesh, smooth_shading=True, **args)
            
            if self.bounding_box.isChecked():
                self.draw_bounding_box(self.plotter, self.data_.atom_points[self.id], self.data_.atom_types[self.id])
            
            plotter.render()
        except Exception as e:
            self.lineEdit.setText(f"❌ Error {e}")
            
    def energy_profile(self,x,y,tab=0):
        ax = self.profile_canvases[tab].axes 
        canvas = self.profile_canvases[tab]
        ax.clear()
        ax.plot(x,y,'o:', color='#00FFCC', markersize=4, picker=True, pickradius=5)
        # keep offset (y-axis) consistent
        bg_color_rgba = canvas.figure.get_facecolor()
        current_qcolor = QColor.fromRgbF(*bg_color_rgba)
        text_color = "black" if self.is_color_light(current_qcolor) else "white"
        ax.yaxis.get_offset_text().set_color(text_color)
        self.profile_canvases[tab].draw()

    def update_point(self, x, y, tab=0):
        # MatPlotLib Canvas (Energy Profile)
        ax = self.profile_canvases[tab].axes
        canvas = self.profile_canvases[tab]
        # remove previous point (if available) 
        if self.pl1[tab]:
            try:
                line = self.pl1[tab].pop(0) # Calls 2D Line Object
                line.remove()               # deletes it from MatPlotLib Canvas
            except (ValueError, IndexError, Exception):
                pass
        # Draw new point and save to self.pl1[tab]; tab - Plotter ID
        new_point_list = ax.plot(x, y, 'o', color="#FF0000", markersize=6, zorder=5)
        self.pl1[tab] = new_point_list 
        # keep offset (y-axis) consistent
        bg_color_rgba = canvas.figure.get_facecolor()
        current_qcolor = QColor.fromRgbF(*bg_color_rgba)
        text_color = "black" if self.is_color_light(current_qcolor) else "white"
        ax.yaxis.get_offset_text().set_color(text_color)
        # Refresh Plot Area
        self.profile_canvases[tab].draw()

    def on_step_picked(self, event):  # event procedure
        #clicked_canvas = event.canvas
        #tab = self.profile_canvases.index(clicked_canvas)
        idx = event.ind[0]
        self.highlight_ids = []
        self.rosa_highlight_ids = []
        self.id = idx
        self.plot_picked(self.data_, idx)

    def next_frame(self, idx, dir=1):  # used for Animation
        if self.pl1[idx]:
            # get_xdata() provides array, [0] retrieves first value
            line = self.pl1[idx][0]
            current_row = int(line.get_xdata()[0])
        else:
            current_row = 0
        if not self.data_:
            return
        max_rows = len(self.data_.energies)
        next_row = current_row + dir
        # Infinite Loop:
        if dir == 1:
            if next_row >= max_rows:
                next_row = 0  # End reached -> return to the start (0)
        elif dir == -1:
            if next_row < 0:
                next_row = max_rows - 1  # from 0 to last index (max_rows - 1)
        # =========================================================================
        # index in energy list (Energy Profile) -> triggers on_step_selected
        y = self.data_.energies[next_row]
        self.draw_point(next_row, y, next_row, self.data_)

    def toggle(self): # Play/Pause geo_plotter 
        if not self.data_:
            return
        if self.is_playing_0:
            self.animation_timer_0.stop()
            self.is_playing_0 = False
        else:
            self.animation_timer_0.start(50)
            self.is_playing_0 = True
    def next_animation_frame_0(self):
        self.next_frame(0)
    def prev_animation_frame_0(self):
        self.next_frame(0, dir=-1)

#### Save xyz, mopac etc.
    def save_xyz_clicked(self):
        if self.data_ is None: return
        name = self.data_.name
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export XYZ File", 
                    f'{name}.xyz', 
                    "XYZ (*.xyz)"
                    )
        if not path: # no file selected ("exit")
            return
        new_name=os.path.splitext(os.path.basename(path))[0]

        # rename only Molecules created within OrbVista
        if self.data_.type in {'new', 'new_unsaved'}: 
            # Update Dictionary
            if name != new_name:
                self.dataset_dict[new_name] = self.dataset_dict.pop(name)
                self.data_.name = new_name  
            if self.data_.type == 'new_unsaved': 
                self.dataset_dict[new_name].type = 'new'
            # Update ListBox
            current_list = self.list_model.stringList()
            if name in current_list:
                l_idx = current_list.index(name)
                current_list[l_idx] = new_name
                self.list_model.setStringList(current_list)

        # write xyz
        j = self.id  # only current step
        try:
            with open(path, 'w') as f:
                n_atoms = len(self.data_.atom_types[j])
                f.write(f"{n_atoms}\n")
                energy = self.data_.energies[j] if self.data_.energies[j] is not None else 0.0
                f.write(f"Energy: {energy:16.10f}\n")
                for i in range(n_atoms):
                    atom_coord = self.data_.atom_points[j][i]
                    at_num = self.data_.atom_types[j][i]
                    symbol = Z_TO_SYMBOL.get(at_num, "X") 
                    f.write(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")
            self.lineEdit.setText(f"✅ Saved Frame {self.id} ({self.data_.name}) ➔ {os.path.basename(path)}")
        except Exception as e:
            self.lineEdit.setText(f"❌ Error During XYZ File Export: {e}")

    def save_mopac_clicked(self):
        if self.data_ is None: return
        name = self.data_.name
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export MOPAC Z-Matrix", 
                    f'{name}.mop', 
                    "MOP (*.mop)"
                    )
        if not path: # no file selected ("exit")
            return
        new_name=os.path.splitext(os.path.basename(path))[0]

        # rename only Molecules created within OrbVista
        if self.data_.type in {'new', 'new_unsaved'}:
            #Update Dictionary
            if name != new_name:
                self.dataset_dict[new_name] = self.dataset_dict.pop(name)
                self.data_.name = new_name 
            if self.data_.type == 'new_unsaved': 
                self.dataset_dict[new_name].type = 'new'
            #Update ListBox
            current_list = self.list_model.stringList()
            if name in current_list:
                l_idx = current_list.index(name)
                current_list[l_idx] = new_name
                self.list_model.setStringList(current_list)

        #write z-matrix
        j = self.id  # only current step
        try:
            num_atoms = len(self.data_.atom_types[j])
            xyz = [
                f"{num_atoms}\n",
                f"Converted from {new_name}\n"
            ]
            for i in range(num_atoms):
                atom_coord = self.data_.atom_points[j][i]
                at_num = self.data_.atom_types[j][i]
                symbol = Z_TO_SYMBOL.get(at_num, "X") 
                temp = f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n"
                xyz.append(temp)
            xyz_string = "".join(xyz)
            z_matrix = xyz_to_mopac_zmat(xyz_string)
            with open(path, 'w') as f:
                f.write(z_matrix)
            self.lineEdit.setText(f"✅ Saved Frame {self.id} ({self.data_.name}) ➔ {os.path.basename(path)}")
        except Exception as e:
                self.lineEdit.setText(f"❌ Error During Z-Matrix Export: {e}")

#### Save and Load Session
    def save_session(self):
        keys = list(self.dataset_dict.keys())
        if len(keys) == 0:
            self.lineEdit.setText(f"⚠️ Empty Session cannot be saved")
            return

        current = "my_session.obv"
        if self.session_name != None:
            current = self.session_name
        path, _ = QFileDialog.getSaveFileName(
            self, "Save OrbVista Session", 
            current, 
            "OrbVista Session (*.obv)"
        )
        if not path:
            return

        self.session_name = path
        self.setWindowTitle(f"OrbVista 2 - {os.path.basename(path)}")
       
        # 1. safely retrieve the active dataset name, handling cases where self.data_ may not exist
        dataset = getattr(self, "data_", None)
        active_dataset_name = getattr(dataset, "name", "") if dataset else ""

        # 2. Build the session data dictionary with safe retrievals and conversions
        session_data = {
            "active_dataset": active_dataset_name,
            "active_step": int(self.id) if hasattr(self, 'id') else 0,
            "datasets": getattr(self, "dataset_dict", {}), 
            
            # Plotter state (if it exists)
            "highlight_ids": getattr(self, "highlight_ids", []),
            "rosa_highlight_ids": getattr(self, "rosa_highlight_ids", []),
            
            # Checkbox states (safe retrieval with hasattr)
            "bounding_box": self.bounding_box.isChecked() if hasattr(self, 'bounding_box') else False,
            "show_atm_no": self.show_atm_no.isChecked() if hasattr(self, 'show_atm_no') else False,
            
            # Conversion of control points to lists of floats for serialization
            "global_control_pts": [
                [float(coord) for coord in pt] for pt in getattr(self, "global_control_pts", []) or []
            ],
            "local_control_pts": [
                [float(coord) for coord in pt] for pt in getattr(self, "local_control_pts", []) or []
            ],
        }
     
        try:
            with open(path, 'wb') as f:
                pickle.dump(session_data, f, protocol=pickle.HIGHEST_PROTOCOL)
            self.lineEdit.setText(f"✅ Session successfully saved to: {os.path.basename(path)}")
        except Exception as e:
            self.lineEdit.setText(f"❌ Error saving session: {e}")

    def load_session(self):
        path, _ = QFileDialog.getOpenFileName(
            self, "Open OrbVista Session", 
            "", 
            "OrbVista Session (*.obv);;All Files (*.*)"
        )
        if not path:
            return

        # Default to replacing the session if the current session is empty
        reply = QMessageBox.StandardButton.No
        if len(self.dataset_dict) > 0:
            reply = QMessageBox.question(
                self,  # parent Widget
                "Load Session",
                f"Append '{Path(path).stem}.obv' to current session?\n(No = Erase current session, Cancel = Abort)",
                QMessageBox.StandardButton.Yes | QMessageBox.StandardButton.No | QMessageBox.StandardButton.Cancel,
                QMessageBox.StandardButton.Yes,  # default
            )
            if reply == QMessageBox.StandardButton.Cancel:
                return

        try:
            with open(path, 'rb') as f:
                session_data = pickle.load(f)

            loaded_datasets = session_data.get("datasets", {})
            active_name = session_data.get("active_dataset", "")

            if reply == QMessageBox.StandardButton.No:  # Erase current session
                self.session_name = path
                self.setWindowTitle(f"OrbVista 2 - {os.path.basename(path)}")
                
                # 1. retrieve the datasets dictionary from the session data (pickle dump)
                # Clears Session!!!
                self.dataset_dict = loaded_datasets
            else:  # Append to current session
                # Iterate through incoming datasets and prevent key collisions
                for k, val in loaded_datasets.items():
                    new_key = k
                    counter = 2
                    while new_key in self.dataset_dict:
                        new_key = f"{k} ({counter})"
                        counter += 1
                    val.name = new_key
                    self.dataset_dict[new_key] = val
                    if k == active_name:
                        active_name = new_key

            # 2. Extract the file list for the Qt list model
            current = list(self.dataset_dict.keys())
            self.list_model.setStringList(current)

            # 3. Restore the active state (which molecule was loaded? which step?)
            active_step = session_data.get("active_step", 0)
            if active_name in self.dataset_dict:
                self.data_ = self.dataset_dict[active_name]
                step_id = min(active_step, len(self.data_.energies) - 1) if getattr(self.data_, 'energies', None) else 0
                self.set_file_focus(active_name)
                self.plot_picked(self.data_, step_id)
                self.id = step_id

            # 1. read the GUI state (checkboxes) from the session data
            if "bounding_box" in session_data:
                self.bounding_box.setChecked(session_data["bounding_box"])
            if "show_atm_no" in session_data:
                self.show_atm_no.setChecked(session_data["show_atm_no"])

            # 2. restore the highlight IDs and ROSA highlight IDs from the session data
            self.highlight_ids = session_data.get("highlight_ids", [])
            self.rosa_highlight_ids = session_data.get("rosa_highlight_ids", [])

            # 3. load the global and local control points from the session data, converting them to NumPy arrays
            raw_pts = session_data.get("global_control_pts") or []
            raw_local_pts = session_data.get("local_control_pts") or []

            if len(raw_local_pts) > 0 or len(raw_pts) > 0:
                self.global_control_pts = [np.array(pt, dtype=float) for pt in raw_pts]
                self.local_control_pts = [np.array(pt, dtype=float) for pt in raw_local_pts]

                # 4. if control points are available, redraw the interactive spheres and the preview plane
                if len(self.global_control_pts) == 3:
                    # delete the old actors from the plotter to avoid duplicates
                    for idx in range(3):
                        self.plotter.remove_actor(f"control_point_{idx}")
                    self.plotter.remove_actor("preview_plane_mesh")

                    # redraw the control point spheres in the 3D plotter
                    for idx in range(3):
                        sphere = pv.Sphere(radius=0.18, center=self.global_control_pts[idx])
                        self.plotter.add_mesh(
                            sphere,
                            color="#FF0073",
                            name=f"control_point_{idx}",
                            pickable=True
                        )

                    # Retrieve the mathematical parameters (n_x and n_y must be class variables
                    # or default values, e.g. self.n_x, self.n_y)
                    n_x_val = getattr(self, 'n_x', 50)
                    n_y_val = getattr(self, 'n_y', 50)

                    # create the preview plane mesh based on the global control points
                    coords = self.global_control_pts
                    self.preview_plane_mesh = gen_bounding_plane(coords, n_x_val, n_y_val)

                    # add the preview plane mesh to the plotter with specified color and opacity
                    self.plotter.add_mesh(
                        self.preview_plane_mesh,
                        color="#FF0073",
                        opacity=0.4,
                        name="preview_plane_mesh",
                        show_edges=True
                    )

            self._redraw_and_render(self.data_)

            self.lineEdit.setText(f"✅ Session (Binary) '{os.path.basename(path)}' successfully loaded.")

        except Exception as e:
            self.lineEdit.setText(f"❌ Error loading binary session: {e}")

    def erase_session(self):
        """
        Flushes the active workspace, clearing all computational chemistry 
        datasets from RAM and wiping the graphical file list model symmetrically.
        """
        # 1. Clear the core data cache safely without dictionary mutation errors
        self.dataset_dict.clear()
        
        # 2. Wipe the UI file list display model cleanly
        if hasattr(self, 'file_view') and self.file_view.model() is not None:
            # If using a QStandardItemModel or QStringListModel, clear() is atomic and safe
            if hasattr(self.file_view.model(), 'clear'):
                self.file_view.model().clear()
            else:
                # Fallback: remove rows from bottom to top to prevent index shifting bugs
                model = self.file_view.model()
                model.removeRows(0, model.rowCount())

        # 3. Flush and reset the 3D canvas viewport systems completely
        if hasattr(self, 'plotter'):
            self.plotter.clear_actors()
            self.plotter.set_background("#19135BED")
            self.plotter.render()

        # 4. Trigger the comprehensive master reset routine to clean up ALL models,
        # labels, undo stacks, spectral dialogs, and tracking variables (self.data_ / self.id)
        self.rest_file_select()
        self.session_name = None
        self.setWindowTitle(f"OrbVista 2 - 'Unsaved Session'")
        
        # 5. Flash a descriptive success confirmation to the user
        if hasattr(self, 'lineEdit'):
            self.lineEdit.setText("🧹 Session cleared successfully. Workspace restored to a clean slate.")

###### NICS ######
    def b_box_padding_changed(self):
        if self.bounding_box.isChecked():
            if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<2:
                return  # Absolute failsafe: there is no molecule loaded!
            self._redraw_and_render(self.data_)
                    
    def draw_bounding_box(self, plotter, real_points, real_types):
        padding = self.b_box_padding.value()

        #ignore Bq Points for Bounding Box:
        if 0 in real_types:
            temp = []
            for i, at_num in enumerate(real_types):
                if at_num == 0: temp.append(i)
            real_points = np.delete(real_points, temp, axis=0)
            real_types = np.delete(real_types, temp, axis=0)
        
        a, b, c, transform_matrix, eigenvectors, box_center = cuboid(real_points, padding)
        # =====================================================================
        # The outer oriented bounding box (the perfectly rotated rectangle)
        # =====================================================================
        # We create a standard box at the origin with the local dimensions
        box_mesh = pv.Box(bounds=[-a, a, -b, b, -c, c])
         
        # Rotate the box magically in space!
        box_mesh.transform(transform_matrix, inplace=True)

        plotter.add_mesh(
            box_mesh, 
            color="orange", 
            style="wireframe",   # Nur die Kanten zeichnen
            line_width=1.5,
            opacity=0.5
        )

        # =====================================================================
        # The principal axes (the inner rotated vector cross)
        # =====================================================================
        # The directions now exactly match the columns of our eigenvectors!
        axis_a = eigenvectors[:, 0]
        axis_b = eigenvectors[:, 1]
        axis_c = eigenvectors[:, 2]
        
        line_x = pv.Line(box_center - a * axis_a, box_center + a * axis_a)
        line_y = pv.Line(box_center - b * axis_b, box_center + b * axis_b)
        line_z = pv.Line(box_center - c * axis_c, box_center + c * axis_c)

        plotter.add_mesh(line_x, color="red", line_width=3, label="Achse A")
        plotter.add_mesh(line_y, color="green", line_width=3, label="Achse B")
        plotter.add_mesh(line_z, color="blue", line_width=3, label="Achse C")

    def bounding_box_changed(self, checked):
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<2:
            return  # Absolute failsafe: there is no molecule loaded!
        self._redraw_and_render(self.data_)

    def clear_bqs_clicked(self):
        self.clear_bq()
    
    def clear_bq(self):
        if 0 in self.data_.atom_types[self.id]:
            temp = []
            for i, at_num in enumerate(self.data_.atom_types[self.id]):
                if at_num == 0: temp.append(i)
            self.data_.atom_points[self.id] = np.delete(self.data_.atom_points[self.id], temp, axis=0)
            self.data_.atom_types[self.id] = np.delete(self.data_.atom_types[self.id], temp, axis=0)
            self.plotter.clear_actors()
            self._redraw_and_render(self.data_, reset=False)

    def add_bq(self, bq_coords):
        # =====================================================================
        # STORAGE INSERT FOR THE MAIN GUI (avoid vstack in the loop)
        # =====================================================================
        # Small performance tip: since vstack in a loop is slow,
        # we stack all Bqs at the end in one go!
        num_bq = len(bq_coords)
        bq_sym = 'Bq' # Standard internal Bq symbol 
        at_num = SYMBOL_TO_Z.get(bq_sym, 0)
        
        self.data_.atom_points[self.id] = np.vstack([self.data_.atom_points[self.id], bq_coords])
        self.data_.atom_types[self.id] = np.append(self.data_.atom_types[self.id], [at_num] * num_bq)
        
        self._redraw_and_render(self.data_, clear=False)
#
    def reset_bounding_plane_preview(self):
        """Removes the control points and the grid completely from Python and VTK."""
        # 1. Remove the actors directly from PyVista plotter memory
        # This removes the geometries immediately from the screen!
        for idx in range(3):
            self.plotter.remove_actor(f"control_point_{idx}")
        self.plotter.remove_actor("preview_plane_mesh")
        
        # 2. Reset the Python variables completely to None (free RAM)
        self.global_control_pts = None
        self.local_control_pts = None
        self.preview_plane_mesh = None
        
        # If you use the control flag for move mode:
        self.plane_edit_mode = False
        
        # 3. Force the plotter to redraw immediately without leftover artifacts
        self.plotter.render()

    def reset_plane_clicked(self):
        self.clear_bq()
        self.reset_bounding_plane_preview()
        # remove yellow highlights
        self.highlight_ids = []
        self._redraw_and_render(self.data_) 

    def add_plane_clicked(self):
        self.clear_bq()
        self.check_temp_key()
        padding = self.nics_padding.value()
        n_x = self.plane_nx.value()
        n_y = self.plane_ny.value()
        # 1. Retrieve the untouched OBB parameters of the actual molecule
        # CORRECTION: Variables renamed to avoid name collisions with vectors a and b!
        box_a, box_b, box_c, transform_matrix, _, box_center = cuboid(self.data_.atom_points[self.id], padding)
        
        # We keep the inertia system fixed in memory while the mode is active!
        self.current_obb_params = (box_a, box_b, box_c, transform_matrix, box_center)
        
        if len(self.highlight_ids) == 3:
            # 1. Retrieve the exact 3 atom coordinates
            atom_pts = np.array([self.data_.atom_points[self.id][i] for i in self.highlight_ids])
        
            # 2. Calculate the centroid (center) of the triangle
            plane_center = np.mean(atom_pts, axis=0)
        
            # 3. Expand points outward from the center
            # A factor of 1.5 moves the points far enough beyond the atomic radii
            expansion_factor = 1.5
        
            expanded_pts = []
            for pt in atom_pts:
                # Vector from center to atom
                direction_vector = pt - plane_center
                # Move the point outward and add it to the list
                new_pt = plane_center + (direction_vector * expansion_factor)
                expanded_pts.append(new_pt)
        
            self.global_control_pts = np.array(expanded_pts)
            # =====================================================================
            # NEW & CRITICAL: INVERSE CALCULATION OF LOCAL CONTROL POINTS
            # =====================================================================
            # We extract the pure 3x3 rotation matrix (eigenvectors) from transform_matrix
            R = transform_matrix[:3, :3]
        
            # We subtract box_center from the expanded global points
            # and multiply by R (equivalent to multiplication by the inverse/transposed matrix)
            shifted_global = self.global_control_pts - box_center
            self.local_control_pts = shifted_global @ R
            # =====================================================================
        
            # For further processing (grid generation), we temporarily set the box center 
            # to the centroid of the triangle
            box_center = plane_center
        else:
            # 2. Generate the 3 local start points on the surfaces (using the box dimensions)
            self.local_control_pts = np.array([
                [0.0,   box_b,  box_c],  # Point 0 (upper surface)
                [0.0,  -box_b, -box_c],  # Point 1 (lower surface)
                [box_a, 0.0,    0.0]     # Point 2 (right surface)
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
        
        # add to plotter with a pink color and some transparency
        self.plotter.add_mesh(
            self.preview_plane_mesh, 
            color="#FF0073", 
            opacity=0.4, 
            name="preview_plane_mesh",
            show_edges=True # Shows the fine, perfectly framed grid!
        )
        self.plotter.render()

    def grid_type_changed(self, value):
        if value == 'Rectangular':
            self.label_x.setText('Points nx')
            self.label_y.setText('Points ny')
            self.plane_nx.setValue(10)
            self.plane_ny.setValue(10)
            self.nics_add_plane.setEnabled(True)
            self.nics_reset_plane.setEnabled(True)
        elif value == 'Radial':
            self.label_x.setText('Radii')
            self.label_y.setText('Pts. p. Radius')
            self.plane_nx.setValue(5) 
            self.plane_ny.setValue(10)
            self.nics_add_plane.setEnabled(False)
            self.nics_reset_plane.setEnabled(False)

    def add_pts_clicked(self):
        """
        Called when the user is satisfied with the position.
        Converts the visual preview plane into real Bq atoms.
        """
        
        if self.grid_type.currentText() == 'Rectangular':
            # Safety net: is there any valid preview plane at all?
            if not hasattr(self, 'preview_plane_mesh') or self.preview_plane_mesh is None:
                self.lineEdit.setText("❌ Error: No preview plane available. Create points first.")
                return

            self.clear_bq()

            # 1. Read the finished XYZ coordinates directly from the StructuredGrid
            # updated plane:
            n_x = self.plane_nx.value()
            n_y = self.plane_ny.value()
            updated_plane = gen_bounding_plane(self.global_control_pts, n_x, n_y)
            bq_coords = updated_plane.points

        elif self.grid_type.currentText() == 'Radial':  
            ## no bounding plane;
            ## NICS plane defined by 3 Atoms

            if len(self.highlight_ids) != 3:
                self.lineEdit.setText("❌ Error: Click on 3 Atoms to define plane")
                return
            
            self.check_temp_key()
            self.clear_bq()

            r_no = self.plane_nx.value()
            b_p_r = self.plane_ny.value()
            nics_padding = self.nics_padding.value()
            
            # 1. Retrieve the coordinates of the 3 selected atoms
            coords = [np.array(self.data_.atom_points[self.id][idx]) for idx in self.highlight_ids]
            # 2. Determine the center (centroid) efficiently with NumPy
            center = np.mean(coords, axis=0)
            # 3. Build the vectors (correction: v1 now correctly uses coords[0])
            v1, v2, v3 = coords[0], coords[1], coords[2]
            a = v2 - v1
            b = v2 - v3
            # 4. Cross product and normalization via NumPy (radically shortens the code)
            normal = np.cross(a, b)
            normal /= np.linalg.norm(normal)  # Normalizes the vector to length 1
            
            # =====================================================================
            # AUTOMATIC GEOMETRY DETECTION (intelligent size determination)
            # =====================================================================
            # retrieve all real atom coordinates (excluding Bqs) for the current step
            # Since clear_bq() runs above, data_.atom_points now contains only the real atoms.
            all_real_coords = np.array(self.data_.atom_points[self.id])
            
            # We calculate the actual 3D distance of each atom to the new plane center
            distances = np.linalg.norm(all_real_coords - center, axis=1)
            max_atom_distance = distances.max() if len(distances) > 0 else 3.0

            # Automatic radius handling
            r = max_atom_distance / 2 + nics_padding

            bq_coords = generate_radial_nics_points(center, normal, 
                        max_radius=r, rings=r_no, points_per_ring=b_p_r)
        
        # 2. Pass them to your existing clean function!
        # This adds the atoms to self.data_ and saves them in dataset_dict.
        self.add_bq(bq_coords)
        
        # 3. Remove the temporary pink spheres and preview mesh cleanly from VRAM
        # (using your infallible reset method from earlier!)
        #self.reset_bounding_plane_preview()
        
        # 4. Render the main window fresh and unmarked with the real Bqs
        self._redraw_and_render(self.data_, reset=False)
        
        self.lineEdit.setText(f"✅ Successfully generated {len(bq_coords)} Bq dummy atoms on the custom plane!")
#
    def ellipsoid_shell_clicked(self):
        if not hasattr(self, 'data_') or self.data_ is None:
            self.lineEdit.setText("⚠️ No Molecule loaded, could not generate Inertia Ellipsoid")
            return
        self.check_temp_key()
        self.clear_bq()
        N = self.shell_n_pts.value()
        nics_padding = self.nics_padding.value()
        ellipsoid_mesh = draw_nics_shell_geometry(self.data_.atom_points[self.id], 
                                                  N=N, padding=nics_padding)
        bq_coords = ellipsoid_mesh.points

        self.add_bq(bq_coords)
        self.lineEdit.setText(f"✅ Successfully generated {len(bq_coords)} Bq dummy atoms on ellipsoid shell!")

    def nics_dens_clicked(self):
        if not hasattr(self, 'orb_mesh') or not self.orb_mesh or self.orb_mesh[0] is None:
            QMessageBox.information(self, "NICS Mapping", "Please generate the Density Iso-Surface first!")
            return 
        N = self.shell_n_pts.value()
        bq_coords = generate_iso_surface_nics_points(self.orb_mesh[0], N)

        self.check_temp_key()
        self.clear_bq()

        self.add_bq(bq_coords)
        self.lineEdit.setText(f"✅ Successfully generated {len(bq_coords)} Bq dummy atoms on Iso Surface!")
        
        return
#
    def volume_grid_clicked(self):
        if not hasattr(self, 'data_') or self.data_ is None:
            self.lineEdit.setText("⚠️ No Molecule loaded, could not generate Volume Grid")
            return
        self.check_temp_key(inertia_align=True) # orient along principal inertia axes (z - longest axes)
        self.clear_bq()
        padding = self.nics_padding.value() ###
        a, b, c, transform_matrix, _, _ = cuboid(self.data_.atom_points[self.id], padding)
        n_x = self.vol_nx.value()
        n_y = self.vol_ny.value()
        n_z = self.vol_nz.value()
        x_local = np.linspace(-a,a,n_x)
        y_local = np.linspace(-b,b,n_y)
        z_local = np.linspace(-c,c,n_z)
        # create 3D coordinate grid in local coordinate system (Meshgrid)
        X_local, Y_local, Z_local = np.meshgrid(x_local, y_local, z_local, indexing='ij')
        
        # flatten 3D Grid to long column vectors (N, 3 Array)
        local_grid_points = np.vstack([X_local.ravel(), Y_local.ravel(), Z_local.ravel()]).T
        
        # =====================================================================
        # Transformation in global space
        # =====================================================================
        # For multiplication with the 4x4 matrix, we append a column of ones (homogeneous coordinates)
        ones = np.ones((len(local_grid_points), 1))
        local_grid_homogeneous = np.hstack([local_grid_points, ones])
        
        # Now transform (rotate + translate) all points at once!
        global_grid_homogeneous = local_grid_homogeneous @ transform_matrix.T
        
        # Remove the fourth column again to obtain pure XYZ coordinates
        bq_coords = global_grid_homogeneous[:, :3]

        self.add_bq(bq_coords)
        self.lineEdit.setText(f"✅ Successfully generated 3D Grid with {len(bq_coords)} Bq dummy atoms")

##### NICS Plot
    def hide_bq_changed(self, checked):
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<2:
            return  # Absolute failsafe: there is no molecule loaded!
        self.show_bq = not checked
        self._redraw_and_render(self.data_)

    def hide_atoms_changed(self, checked):
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<2:
            return  # Absolute failsafe: there is no molecule loaded!
        self.show_atoms = not checked
        self._redraw_and_render(self.data_)

    def reset_nics_arrows(self):
        self.combined_arrows = None
        self.arrow_mesh_config = {}  # empty dict
        
        self.hide_nics_arrows.setVisible(False)
        
        self.hide_nics_arrows.blockSignals(True)
        self.hide_nics_arrows.setChecked(False)
        self.hide_nics_arrows.blockSignals(False)

    def hide_nics_arrows_changed(self, checked):
        if hasattr(self, 'data_') and self.data_ is not None:
            self._redraw_and_render(self.data_)

    def plot_nics_clicked(self):
        if self.data_.type != 'nics':
            QMessageBox.information(self, "Plot", f"Select valid NICS output file")
            return

        meshes_to_combine = None
        nics_arrows = None
        self.reset_nics_arrows()

        dialog = NICS_Dialog(parent=self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            # surf: 'plane', 'ellipsoid', 'iso-surface'
            # mode: 'isotropic' or 'zz'
            surf, mode = dialog.get_data()
        else:
            # FIX: User cancelled the dialog -> stop execution cleanly without crashing!
            self.lineEdit.setText("⚠️ NICS Plot canceled")
            return
        
        self.plotter.clear_actors()
        # draw molecule structure
        visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id], show_bq=self.show_bq)
        for mesh, args in visual_objects:
                self.plotter.add_mesh(mesh, smooth_shading=True, **args)

        self.current_mode = 'nics'
        self.nics_mode = surf

        nics_surf, scalar_title, v_min, v_max, nics_arrows = plot_nics_data(self.data_.atom_types[self.id], self.data_.atom_points[self.id], 
                       surf, mode, self.data_.tensor_list, self.data_.nics_iso)

        
        self.nics_plane = nics_surf
        self.nics_scalar = scalar_title

        title = f"NICS iso [ppm]" if mode == 'isotropic' else f"NICS {mode} [ppm]"
        self.mesh_args = self.prep_esp(v_min, v_max, nics_surf, scalar_title, title)
        mesh_args = self.mesh_args
        self.ESP_mesh = self.plotter.add_mesh(**mesh_args)

        # list all nics arrows
        meshes_to_combine = [mesh for mesh, obj_type in nics_arrows if obj_type == "nics_zz_normal"]
        if nics_arrows and meshes_to_combine:
            self.hide_nics_arrows.setVisible(True)
            self.hide_nics_arrows.setChecked(False)
            # combine all arrows in the list to one VTK object
            self.combined_arrows = meshes_to_combine[0].merge(meshes_to_combine[1:]) 
            # add combined arrows 
            self.arrow_mesh_config = {
                'color': "#2ecc71",
                'ambient': 0.4, 
                'lighting':True,
                'opacity':0.7,
                'smooth_shading': True
            }
            self.plotter.add_mesh(self.combined_arrows, **self.arrow_mesh_config)

    def tensor_scaling_changed(self):
        if self.rep_type is not None:
            scaling = True
        else:
            scaling = False
        self.plot_tensor_clicked(scaling)

    def plot_tensor_clicked(self, scaling=False):
        if not scaling:
            dialog = Tensor_Dialog(parent=self)
            if dialog.exec() == QDialog.DialogCode.Accepted:
                # type: 'ellipsoid', 'dumbbell'
                self.rep_type = dialog.get_data()
            else:
                # FIX: User cancelled the dialog -> stop execution cleanly without crashing!
                self.lineEdit.setText("⚠️ NICS Tensor Plot canceled")
                return

        self.plotter.clear_actors()
        #
        self.label_tensor_scale.setVisible(True)
        self.tensor_scaling.setVisible(True)
        # draw molecule structure
        visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id], show_bq=self.show_bq)
        for mesh, args in visual_objects:
                self.plotter.add_mesh(mesh, smooth_shading=True, **args)

        scale = self.tensor_scaling.value()
        visual_obj, v_min, v_max = plot_tensor(self.data_.atom_types[self.id], self.data_.atom_points[self.id], 
                                    self.data_.tensor_list, self.rep_type, scale)
        meshes_to_combine = [mesh for mesh in visual_obj]
        
        title = f"NICS Tensor [ppm]"
        self.current_mode = 'nics'
        self.nics_mode = 'ellipsoid'

        tensor_surf = meshes_to_combine[0].merge(meshes_to_combine[1:])
        self.nics_plane = tensor_surf
        self.nics_scalar = "NICS_Tensor"

        self.mesh_args = self.prep_esp(v_min, v_max, self.nics_plane, self.nics_scalar, title)
        mesh_args = self.mesh_args
        self.ESP_mesh = self.plotter.add_mesh(**mesh_args)

##### Input Editor 
    def _update_multiplicity_on_charge_change(self, new_charge_val):
        """
        Slot triggered when the molecular charge spinbox changes. Recalculates
        the spin multiplicity dynamically via gen_formula and updates the UI.
        """
        # 1. Sanity check: Ensure atomic data is actually loaded in the active viewport
        if self.data_ is None or self.id is None:
            return

        try:
            # 2. Extract active atom types
            active_types = self.data_.atom_types[self.id]
            
            # 3. Call your core formula engine (it will read the fresh 'charge' value internally)
            # We unpack the tuple directly and safely grab the second element (multiplicity)
            _, calculated_mult = self.gen_formula(active_types)
            
            # 4. Update the multiplicity spinbox safely
            # We block signals temporarily to prevent any potential circular event ping-pong
            self.mult.blockSignals(True)
            self.mult.setValue(int(calculated_mult))
            self.mult.blockSignals(False)
            
        except Exception as e:
            if hasattr(self, 'lineEdit'):
                self.lineEdit.setText(f"⚠️ Multiplicity auto-update failed: {str(e)}")

    def software_select_changed(self, value):
        """
        Dynamically synchronizes Job Type, Method, and Basis ComboBoxes.
        Uses centralized class-level templates to minimize redundant arrays.
        """
        # Retrieve the shared templates safely
        basis = self.STANDARD_BASIS
        method = self.STANDARD_DFT
        self.edit_bq_sym.setText('Bq')

        if value == 'ORCA':
            job_type = ["opt", "freq", "ts", "opt/freq", "irc", "neb", "nics"]
            # ORCA supports GFN-xTB, so we extend the shared DFT list dynamically
            method = self.STANDARD_DFT + ["GFN-xTB"]
            self.edit_bq_sym.setText('He:')
            
        elif value == 'NWChem':
            job_type = ["opt", "freq", "ts", "opt/freq", "irc", "neb", "nics", "properties"]
            self.edit_bq_sym.setText('bqH')

        elif value == "Psi4 (Input File)":
            job_type = ["opt", "freq", "ts", "opt/freq", "irc", "properties"]
            
        elif value == "Psi4 (Python API)":
            job_type = ["opt", "freq", "ts", "opt/freq", "irc", "neb", "properties"]
            
        elif value == "PySCF (NICS)":
            job_type = ["nics"]
            self.edit_bq_sym.setText('Ghost:He')
            
        elif value == "MOPAC":
            job_type = ["opt", "force", "ts", "irc", "saddle"]
            method = ["AM1", "PM3", "PM7", "INDO"]
            basis = [""]

        else:
            job_type, method, basis = [], [], []

        # Refresh the UI layout safely
        self.job_type_select.clear()
        self.method_select.clear()
        self.basis_select.clear()

        self.job_type_select.addItems(job_type)
        self.method_select.addItems(method)
        self.basis_select.addItems(basis)

        # Failsafe Index Guard to prevent layout crashes
        if job_type:
            self.job_type_select.setCurrentText(job_type[0])
        if method:
            self.method_select.setCurrentText(method[0])
        if basis:
            self.basis_select.setCurrentText(basis[0])
            
    def gen_input_clicked(self):
        # Safety net: do we even have data loaded?
        if not hasattr(self, 'data_') or self.data_ is None:
            self.lineEdit.setText("⚠️ No Molecule loaded, could not generate Input")
            return
        
        j = self.id  # only the current step is relevant for the input file
        n_atoms = len(self.data_.atom_types[j])
        xyz_block = []
        
        # loop over all atoms in the current step and generate the XYZ block
        for i in range(n_atoms):
            atom_coord = self.data_.atom_points[j][i]
            at_num = self.data_.atom_types[j][i]

            bq_sym = self.edit_bq_sym.text() # custom Bq Symbol 
            if at_num == 0: symbol = bq_sym 
            else: symbol = Z_TO_SYMBOL.get(at_num, "X") # 'X' Fallback
            
            xyz_block.append(f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n")

        full_xyz_string = "".join(xyz_block)

        charge = self.charge.text()
        mult = self.mult.text()
        mem = self.mem_edit.text()
        n_proc = self.n_proc.text()
        software = self.software_select.currentText()
        job = self.job_type_select.currentText()
        method = self.method_select.currentText()
        basis = self.basis_select.currentText()

        # Call the respective text generator
        if software == 'ORCA':
            full_input = gen_orca(mem, n_proc, charge, mult, job, method, basis, full_xyz_string, bq_sym)
        elif software == 'NWChem': 
            full_input = gen_nwchem(mem, n_proc, charge, mult, job, method, basis, full_xyz_string, bq_sym)
        elif software == 'Psi4 (Input File)':
            full_input = gen_psi4_file(mem, n_proc, charge, mult, job, method, basis, full_xyz_string)
        elif software == 'Psi4 (Python API)':
            full_input = gen_psi4_api(mem, n_proc, charge, mult, job, method, basis, full_xyz_string)
        elif software == 'MOPAC':
            z_mat = xyz_to_mopac_zmat(full_xyz_string, header=False)
            full_input = gen_mopac(charge, mult, job, method, z_mat)
        elif software == 'PySCF (NICS)':
            full_input = gen_pyscf_nics(mem, n_proc, charge, mult, job, method, basis, full_xyz_string, bq_sym)

        # === LAUNCH SEPARATE DIALOG WINDOW ===
        # Open a clean modal popup dialog to present and edit the generated text.
        # This prevents Qt from corrupting the C++ VTK mouse event pipeline.
        dialog = QtWidgets.QDialog(self)
        dialog.setWindowTitle(f"Generated {software} Input Block")
        dialog.setMinimumSize(700, 500)
        
        dialog_layout = QtWidgets.QVBoxLayout(dialog)
        
        # Create the text area inside the popup so the user can inspect or edit it
        popup_text_edit = QtWidgets.QPlainTextEdit(dialog)
        popup_text_edit.setPlainText(full_input)
        dialog_layout.addWidget(popup_text_edit)
        
        # Add a standard layout for dialog buttons
        btn_box = QtWidgets.QDialogButtonBox(
            QtWidgets.QDialogButtonBox.StandardButton.Save | QtWidgets.QDialogButtonBox.StandardButton.Cancel,
            dialog
        )
        dialog_layout.addWidget(btn_box)
        
        # Connect standard dialog button actions
        btn_box.rejected.connect(dialog.reject)
        btn_box.accepted.connect(lambda: self.save_input_from_popup(popup_text_edit.toPlainText(), dialog))
        
        #dialog.exec() # Display modal window. Execution blocks here safely.
        dialog.show()  # Use show() instead of exec() to avoid blocking the main thread
        
        # === POST-DIALOG RECOVERY ===
        # Clean up custom application mouse triggers upon window closing.
        self.mouse_start_pos = None
        if hasattr(self, 'plotter') and self.plotter is not None:
            self.plotter.interactor.setFocus()

    def save_input_from_popup(self, text_content, dialog_window):
        """Opens a file dialog to save the final text block directly to disk."""
        # 2. call the native file dialog to select the save location and filename
        # offer typical file extensions based on the selected software
        software = self.software_select.currentText()
        std_filter = "Text Files (*.txt)"
        if software == 'ORCA':
            std_filter = "ORCA Input (*.inp)"
        elif software == 'NWChem':
            std_filter = "NWChem Input (*.nw)"
        elif software == 'Psi4 (Input File)':
            std_filter = "Psi4 Input (*.in)"
        elif software == 'Psi4 (Python API)':
            std_filter = "Psi4 Python (*.py)"
        elif software == 'MOPAC':
            std_filter = "MOPAC Input (*.mop)"
        file_path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self,
            "Save Quantum Chemistry Input File",
            "", # directory (default: current working directory)
            "ORCA Input (*.inp);;NWChem Input (*.nw);;MOPAC Input (*.mop);;Psi4 Input (*.in);;Psi4 Python (*.py);;Text Files (*.txt);;All Files (*)",
            std_filter
        )
        
        if file_path:
            try:
                with open(file_path, 'w', encoding='utf-8') as f:
                    f.write(text_content)
                dialog_window.accept()  # Close the popup safely upon successful write
                self.lineEdit.setText(f"✅ Input file '{os.path.basename(file_path)}' successfully written")
                
            except Exception as e:
                QtWidgets.QMessageBox.critical(self, "Save Error", f"Could not save file:\n{str(e)}")

#### Fragment Handling (for use in Molecule Editor)
    def open_frag_db(self, files):
        if files:
            for file in files:
                # 1. freshly parse the OBD file to get the dictionary (in case it was modified externally)
                temp = parse_obd_file(file)
                if not temp:
                    continue
                    
                fname = os.path.basename(file)
                clean_name, _ = os.path.splitext(fname)
                
                # 2. CHECK: Is the database already there? -> Now reload it cleanly instead of aborting!
                if clean_name in self.database_names:
                    # user informed that the database was reloaded from disk
                    self.lineEdit.setText(f"ℹ️ Database '{clean_name}' reloaded from disk.")
                else:
                    # If new, add it to the list and ComboBox
                    self.database_names.append(clean_name)
                    self.db_box.addItem(clean_name)
                  
                # 3. Overwrite the dictionary in RAM with the fresh file data
                self.database_list[clean_name] = DB_dict(
                    name=clean_name,
                    dict=temp,
                    path=file,
                )
                
                # 4. Select it in the ComboBox (automatically triggers loading into frag_box)
                self.db_box.setCurrentText(clean_name)

                if clean_name == self.db_box.currentText():
                    self.db_box_changed(clean_name)

    def open_db(self):
        filters = "Load Template DB (*.obd);; All Files (*.*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
            self, "Load Database", "", filters
        )
        self.open_frag_db(files)

    def db_box_changed(self, text):
        temp = self.database_list.get(text)
        self.fragment_dict = temp.dict.copy()
        self.frag_box.clear()
        keys = list(self.fragment_dict.keys())
        self.frag_box.addItems(keys)
        self.frag_box.setCurrentText(keys[0])

    ##### template management (modifying and creating template DBs)
    def select_db_changed(self, text):
        temp = self.temp_list.get(text)
        self.temp_dict = temp.dict.copy()
        keys = list(self.temp_dict.keys())
        self.select_item.clear()
        self.select_item.addItems(keys)
        try:
            self.select_item.setCurrentText(keys[0])
            self.lineEdit.setText(f"✅ Template Database {text} successfully loaded ")
        except:
            return
    
    def select_item_changed(self, text):
        self.rest_file_select()
        self.file_view.clearSelection()

        temp = self.temp_dict.get(text)
        self.data_ = MoleculeData(
            type="temp",
            atom_points = [temp.atom_points],
            atom_types = [temp.atom_types],
            energies = [0]
        )
        self.id = 0
        self.edit_group_name.setText(temp.name)
        self.edit_level.setText(temp.level)
        self.edit_comment.setText(temp.comment)
        self.highlight_ids = [temp.anchor_idx]
        self.rosa_highlight_ids = [temp.replace_vector_idx]
        self._redraw_and_render(self.data_)
    
    def create_new_db_clicked(self):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Create new template DB", 
                    'template_db', 
                    "OBD (*.obd)"
                    )
        if not path: # no file selected ("exit")
            return
        with open(path, 'w') as f:
            try:
                f.write(f"# OrbVista Template Database \n")
            except:
                return
        temp = {}
        fname = os.path.basename(path) # base file name
        clean_name, _ = os.path.splitext(fname)
        if clean_name in self.temp_names:
            return
        self.temp_list[clean_name] = DB_dict(
            name=clean_name,
            dict=temp,
            path=path
        )
        self.temp_names.append(clean_name)
        self.select_db.addItems([clean_name])
        self.select_db.setCurrentText(clean_name)
        self.select_item.clear()

    def open_db_processing_clicked(self):
        # open DB for processing
        filters = "Load Template DB (*.obd);; All Files (*.*)"
        files, _ = QtWidgets.QFileDialog.getOpenFileNames(
        self, "Load Database", "", filters)
        if files:
            for file in files:
                temp = parse_obd_file(file) # returns dict
                fname = os.path.basename(file) # base file name
                clean_name, _ = os.path.splitext(fname)
                self.temp_list[clean_name] = DB_dict(
                    name=clean_name,
                    dict=temp,
                    path=file,
                )
                if clean_name not in self.temp_names:
                    self.temp_names.append(clean_name)
                    self.select_db.addItem(clean_name)
                    self.select_db.setCurrentText(clean_name)
                else:
                    self.lineEdit.setText("⚠️ Template Database already imported")

    def save_to_db_clicked(self):
        if len(self.highlight_ids) != 1 or len(self.rosa_highlight_ids) != 1:
            self.lineEdit.setText("⚠️ Select anchor and replacement atoms")
            return
            
        a_idx = self.highlight_ids[0]
        r_idx = self.rosa_highlight_ids[0]
        name = self.edit_group_name.text().strip()
        
        if not name:
            self.lineEdit.setText("⚠️ Please enter a valid template name.")
            return

        # CHECK: Does the template already exist? -> MODIFY MODE!
        is_modify = False
        if name in self.temp_dict.keys():
            confirm = QMessageBox.question(
                self, "Template already exists",
                f"Template '{name}' already exists in Database {self.select_db.currentText()}. Overwrite (Modify)?",
                QMessageBox.Yes | QMessageBox.No
            )
            if confirm == QMessageBox.No:
                return
            is_modify = True

        # 1. update the in-memory dictionary with the new or modified template
        self.temp_dict[name] = FragmentData(
            name=name,
            anchor_idx=a_idx,
            replace_vector_idx=r_idx,
            atom_types=self.data_.atom_types[self.id],
            atom_points=self.data_.atom_points[self.id],
            level=self.edit_level.text(),
            comment=self.edit_comment.text()
        )
        
        # 2. synchronize self.temp_list
        dict_name = self.select_db.currentText()
        db_wrapper = self.temp_list.get(dict_name)
        temp_path = db_wrapper.path
        
        # update the wrapper's dictionary with the modified temp_dict
        db_wrapper.dict = self.temp_dict.copy()
        # 3. update the UI ComboBox: if it's a new template, add it; if it's a modification, just set the current text
        if not is_modify:
            self.select_item.addItems([name])
        self.select_item.setCurrentText(name)
        
        # 4. REWRITE THE ENTIRE FILE (handles append and modify in one go!)
        self.save_entire_obd_database(temp_path, self.temp_dict)
        
        action_text = "modified" if is_modify else "saved"
        self.lineEdit.setText(f"✅ Template '{name}' successfully {action_text}.")

    def save_entire_obd_database(self, file_path, frag_dict):
        """
        writes the entire OBD database to disk, overwriting the existing file.
        """
        with open(file_path, 'w', encoding='utf-8') as f:
            f.write("# OrbVista Template Database\n")
            for name, frag in frag_dict.items():
                n_atom = len(frag.atom_types)
                f.write(f"\nn_atom={n_atom}\n")
                f.write(f'name="{frag.name}"\n')
                f.write(f'anchor_idx={frag.anchor_idx}\n')
                f.write(f'replace_vector_idx={frag.replace_vector_idx}\n')
                f.write(f"level='{frag.level}'\n")
                f.write(f'comment="{frag.comment}"\n')
                
                for i in range(n_atom):
                    coord = frag.atom_points[i]
                    at_num = frag.atom_types[i]
                    symbol = Z_TO_SYMBOL.get(at_num, "X")
                    f.write(f"{symbol:2} {coord[0]:12.8f} {coord[1]:12.8f} {coord[2]:12.8f}\n")

    def delete_item_clicked(self):
        name = self.select_item.currentText()
        
        if not name or name not in self.temp_dict:
            self.lineEdit.setText("⚠️ No valid template selected for deletion.")
            return
            
        confirm = QMessageBox.question(
            self, "Delete Template",
            f"Delete Template '{name}' from Database {self.select_db.currentText()}?",
            QMessageBox.Yes | QMessageBox.No
        )
        
        if confirm == QMessageBox.Yes:
            # 1. Remove it from the in-memory dict
            del self.temp_dict[name]
            
            # 2. delete it from the ComboBox (GUI)
            self.select_item.removeItem(self.select_item.currentIndex())
             
            # 3. REWRITE THE ENTIRE FILE (the deleted item is simply gone)
            dict_name = self.select_db.currentText()
            db_wrapper = self.temp_list.get(dict_name)
            if db_wrapper and db_wrapper.path:
                self.save_entire_obd_database(db_wrapper.path, self.temp_dict)
                
            self.lineEdit.setText(f"ℹ️ Template '{name}' deleted.")

##### Molecule Editor
# undo/redo
    def push_to_history(self):
        """
        Saves a deep copy of the current molecular state onto the undo stack.
        Clears the redo stack to ensure linear history progression.
        """
        # no atom dataset loaded
        if not hasattr(self, 'data_') or self.data_ is None:
            return
            
       # 1. Create a truly independent deep copy of the complex nested arrays
        state_snapshot = {
            'points': copy.deepcopy(self.data_.atom_points),
            'types': copy.deepcopy(self.data_.atom_types)
        }
        
        # 2. Store copy in undo_stack
        self.undo_stack.append(state_snapshot)
        
        # 3. Limit History
        if len(self.undo_stack) > self.max_history_depth:
            self.undo_stack.pop(0)
            
        # 4. IMPORTANT: As soon as the user actively redraws, the 
        # alternative future (the redo stack) is rigorously cleared!
        self.redo_stack.clear()

    def undo_clicked(self):
        """Reverts the molecular structure to the previous state."""
        if not self.undo_stack:
            self.lineEdit.setText("ℹ️ Undo stack is empty.")
            return
            
        # 1. Save the CURRENT state to the redo stack 
        # so the user can jump forward again!
        current_snapshot = {
            'points': copy.deepcopy(self.data_.atom_points),
            'types': copy.deepcopy(self.data_.atom_types)
        }
        self.redo_stack.append(current_snapshot)
        
        # 2. Get last Geometry from Undo Stack
        previous_state = self.undo_stack.pop()
        
        # 3. Overwrite Structure in RAM
        self.data_.atom_points = previous_state['points']
        self.data_.atom_types = previous_state['types']

        # Update Dictionary
        self.dataset_dict[self.data_.name] = self.data_
        
        # RE-DRAW IN PYVISTA
        self._redraw_and_render(self.data_, reset=False)

    def redo_clicked(self):
        """Re-applies a previously undone molecular structure modification."""
        if not self.redo_stack:
            self.lineEdit.setText("ℹ️ Redo stack is empty.")
            return

        # 1. Put current state back to undo stack
        current_snapshot = {
            'points': copy.deepcopy(self.data_.atom_points),
            'types': copy.deepcopy(self.data_.atom_types)
        }
        self.undo_stack.append(current_snapshot)
        
        # 2. Retrieve current state from redo stack
        forward_state = self.redo_stack.pop()
        
        # 3. Overwrite Structur in RAM
        self.data_.atom_points = forward_state['points']
        self.data_.atom_types = forward_state['types']
        
        # Update Dictionary
        self.dataset_dict[self.data_.name] = self.data_
        
        # RE-DRAW IN PYVISTA
        self._redraw_and_render(self.data_, reset=False)
#######
    def clear_clicked(self):
        self.data_ = None
        self.id = None 
        self.highlight_ids = []
        self.rosa_highlight_ids = []
        self.freq_model.setStringList([]) # empty the frequency list
        self.file_view.setCurrentIndex(QtCore.QModelIndex())
        self.reset_bounding_plane_preview()

        # 1. clear the PyVista plotter completely (removes all actors and geometries)
        self.plotter.clear_actors()

        # 2. empty and update the profile canvas (if you have one) 2D Plotter
        self.profile_canvases[0].axes.clear()
        self.profile_canvases[0].draw()

        # 3. Reset the GUI labels and input fields
        self.label.setText("No selection")
        self.lineEdit.setText("")

        self.formula_label.setText("Chemical Formula")

        # 4. delete the selection in the file view (blue highlight) and reset the current index
        self.file_view.clearSelection()
        self.file_view.setCurrentIndex(QtCore.QModelIndex())
        
        # 5. final update of the PyVista plotter to ensure the screen is refreshed and shows an empty scene
        self.plotter.render()

    def new_molecule_clicked(self):
        # 1. Full UI and plotter reset via your clean clear procedure
        self.clear_clicked()
        
        # We start with completely empty lists/arrays for the first step (step 0)
        new_at_num = 1 # 
        # create a new MoleculeData object with the first atom (Hydrogen) at the origin
        # first atom starts at the origin (0,0,0) and is of type Hydrogen (atomic number 1)
        single_step_types = [np.array([new_at_num], dtype=int)]
        single_step_points = [np.array([[0.0, 0.0, 0.0]], dtype=float)]
        single_step_energies = [0.0]

        temp_key = self.create_new_name()
        self.id = 0
        temp_data = MoleculeData(
            type='new_unsaved',
            name=temp_key,
            atom_types=single_step_types,
            atom_points=single_step_points,
            energies=single_step_energies
        )
        self.create_new_molecule(temp_key, temp_data)
        self.init(self.data_)
        self.plot_picked(self.data_, 0)

    def create_new_molecule(self, key, temp_data):
        temp_highlight_ids = self.highlight_ids 
        temp_rosa_highlight_ids = self.rosa_highlight_ids
        #update File List
        current_files = self.list_model.stringList()
        # Add the names to the list and save them in the model
        current_files.append(key)
        self.list_model.setStringList(current_files)
        # Register new dataset under 'key'
        self.dataset_dict[key] = temp_data
        # Set GUI and Data Focus
        self.data_ = temp_data
        self.id = 0
        # We find the index of the newly added temp file in the model
        row_idx = current_files.index(key)
        new_model_index = self.list_model.index(row_idx, 0)
        # select the new index in the file view to highlight it in blue
        self.file_view.setCurrentIndex(new_model_index)
        self.set_file_focus(key)
        self.freq_model.setStringList([]) # reset frequency list
        self.init(self.data_)
        self.highlight_ids = temp_highlight_ids
        self.rosa_highlight_ids = temp_rosa_highlight_ids
        self._redraw_and_render(self.data_)
        
    def create_new_name(self, base_name="New_Molecule", spacer=" "):
        # base name can be customized, but defaults to "New_Molecule"
        #base_name = "New Molecule"
        counter = 1
        # Vorhandene Namen aus dem Modell abrufen
        current_files = self.list_model.stringList()
        # The loop runs until a free name is found
        while f"{base_name} {counter}" in current_files:
            counter += 1
        # combine the base name with the counter to create a unique temporary name
        temp_key = f"{base_name}{spacer}{counter}"
        return temp_key

    def check_temp_key(self, inertia_align=False):
        if self.data_.type in {'xyz', 'opt', 'freq', 'mo_cube', 'dens_cube', 'esp_cube', 'gpaw_dens_cube', 
            'gpaw_esp_cube', 'molden', 'combined_esp', 'nics' }:  # imported structures cannot be changed
            #create new molecule
            new_base_name = f'{self.data_.name} mod'
            new_name = self.create_new_name(new_base_name)
            if inertia_align: # orient molecule along principal inertia axes
                coords = self.data_.atom_points[self.id]
                axes = NEB_Tool.get_standardized_principal_axes(coords)
                aligned_coords = coords@axes
                new_coords = aligned_coords
            else:
                new_coords = self.data_.atom_points[self.id]
            temp_data = MoleculeData(
                        type='new_unsaved',
                        name=new_name,
                        atom_types=[self.data_.atom_types[self.id]],
                        atom_points=[new_coords],
                        energies=[0.0]
                    )
            self.create_new_molecule(new_name, temp_data) #updata dataset Dict and GUI File List
        else:
            self.push_to_history()

        if self.data_.type in {'new', 'new_unsaved'}:
            self.id = 0
            return

    def compare_coord(self, initial_points, updated_points, toleranz=1e-3):
        # 1. Safety check: are the data empty or None?
        if initial_points is None or updated_points is None:
            return False
            
        p1 = np.asarray(initial_points)
        p2 = np.asarray(updated_points)
        
        # 2. Check whether the arrays are actually 2-dimensional (e.g. [atoms, 3 coords])
        # and whether they have the same shape (same number of atoms)
        if p1.ndim != 2 or p2.ndim != 2 or p1.shape != p2.shape:
            return False
            
        # 3. calculate the pairwise distances between all atoms in both configurations
        diff1 = p1[:, np.newaxis, :] - p1[np.newaxis, :, :]
        dists1 = np.sqrt(np.sum(diff1 ** 2, axis=-1))
        
        diff2 = p2[:, np.newaxis, :] - p2[np.newaxis, :, :]
        dists2 = np.sqrt(np.sum(diff2 ** 2, axis=-1))
        
        return np.allclose(dists1, dists2, atol=toleranz)

#####
    def edit_z_ma_clicked(self):
        if not hasattr(self, 'data_') or self.data_ is None or self.data_ == [] or len(self.data_.atom_types[self.id])<2:
            return  # Absolute failsafe: there is no molecule loaded!
        if hasattr(self, 'active_zma_dialog') and self.active_zma_dialog is not None:
            try:
                self.active_zma_dialog.close()
            except RuntimeError:
                pass
        j = self.id  # only current step
        num_atoms = len(self.data_.atom_types[j])

        initial_points = np.copy(self.data_.atom_points[j])
        is_applied = False

        xyz = [
                    f"{num_atoms}\n",
                    f"Converted from xyz\n"
                ]
        for i in range(num_atoms):
            atom_coord = self.data_.atom_points[j][i]
            at_num = self.data_.atom_types[j][i]
            symbol = Z_TO_SYMBOL.get(at_num, "X") 
            temp = f"{symbol:2} {atom_coord[0]:12.8f} {atom_coord[1]:12.8f} {atom_coord[2]:12.8f}\n"
            xyz.append(temp)
        xyz_string = "".join(xyz)

        atom_0 = self.data_.atom_points[j][0]
        atom_1 = self.data_.atom_points[j][1]
        if len(self.data_.atom_points[j]) > 2:
            atom_2 = self.data_.atom_points[j][2]
        else:
            atom_2 = None

        z_matrix = xyz_to_mopac_zmat(xyz_string)
        z_matrix = "\n".join(z_matrix.splitlines()[3:])

        old_name = self.data_.name
        old_id = self.id

        dialog = z_ma_editor(self, z_matrix, atom_0, atom_1, atom_2)
        dialog.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        
        # non modal mode!!
        dialog.setWindowModality(QtCore.Qt.WindowModality.NonModal)
        
        # safe reference in main window
        self.active_zma_dialog = dialog
        dialog.destroyed.connect(lambda: setattr(self, 'active_zma_dialog', None))

        # 2. Callback for "Apply"
        def on_zma_accepted():
            nonlocal is_applied
            is_applied = True
            #updated_points = dialog.new_points
            #if not self.compare_coord(initial_points, updated_points):
                #self.check_temp_key()
                #self.data_.atom_points[j] = updated_points
                #self.dataset_dict[self.data_.name] = self.data_
            
            # clean highlights and render
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_)

        # 3. Callback for Cancel (X) or Escape
        def on_zma_closed():
            if not is_applied:
                # delete 'base_name mod X' if it was created
                if self.data_.name != old_name:
                    model = self.file_view.model()
                    # search for new filename (now in self.data_.name)
                    matches = model.match(
                        model.index(0, 0),
                        QtCore.Qt.ItemDataRole.DisplayRole,
                        self.data_.name,
                        1,  # stop after first match
                        QtCore.Qt.MatchFlag.MatchExactly
                    )

                    if matches:
                        self.remove_item(matches[0], msg=False)

                    self.set_file_focus(old_name)
                    #self.id = old_id
                    self.plot_picked(self.data_, old_id)
                # alternative case (user created molecule)
                else: 
                    # restore initial coordinates
                    self.data_.atom_points[j] = initial_points
                    self.dataset_dict[self.data_.name] = self.data_
            
            # clean highlights and render
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_, reset=False)
            self.active_zma_dialog = None

        dialog.accepted.connect(on_zma_accepted)
        dialog.editor_closed.connect(on_zma_closed)
        dialog.show()

    def re_order_z_ma_clicked(self):
        if not self.reordering_active:
            self.re_order_z_ma.setText("Cancel Reordering")
            """is called when the user clicks the "Re-Order Z-Matrix" button in the GUI."""
            # 1. total reset of all highlight IDs to ensure a clean start for the re-ordering process
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_, reset=False)
            
            # 2. activate the re-ordering mode flag so that the on_atom_picked method knows to handle clicks differently
            self.reordering_active = True
            
            # 3. show user instructions in a message box to guide them through the re-ordering process
            QtWidgets.QMessageBox.information(
                self, 
                "Z-Matrix Re-Ordering", 
                "Re-ordering mode active!\n\n"
                "Please click on each atom in the 3D viewer "
                "in your desired sequence."
            )
        else: # Re-Ordering is cancelled
            self.re_order_z_ma.setText("Re-order Z-Ma")
            self.highlight_ids = []
            self.rosa_highlight_ids = []
            self.green_highlight_ids = []
            self.cyan_highlight_ids = []
            self._redraw_and_render(self.data_, reset=False)
            self.reordering_active = False
            QtWidgets.QMessageBox.information(
                self, 
                "Z-Matrix Re-Ordering", 
                "Re-ordering cancelled!"
            )

    def remove_highlighted_atoms(self):
        self.highlight_ids = []
        self.rosa_highlight_ids = []
        self.green_highlight_ids = []
        self.cyan_highlight_ids = []
        if hasattr(self, 'data_') and self.data_ is not None:
            self._redraw_and_render(self.data_, reset=False)

    def _on_qt_double_click(self, event: QtGui.QMouseEvent):
        """
        Qt-native double-click event handler for the PyVista plotter.
        """
        self.remove_highlighted_atoms()
        
        # important: accept the event to prevent further propagation to other handlers
        event.accept()

    def on_atom_picked(self, mesh):  # select Atom for masking in geo_plotter
        # === absolute reset of all transformation modes and axis locks to prevent conflicts ===
        # as soon as the user clicks on an atom, we reset any previous transformation state
        self.transform_mode = None
        self.axis_lock = None
        self.mouse_start_pos = None
        self.initial_points = None

        # 1. Check whether Shift is held down
        # interactor.GetShiftKey() returns 1 when pressed, otherwise 0
        interactor = self.plotter.iren.interactor
        is_shift_active = bool(interactor.GetShiftKey()) if hasattr(interactor, 'GetShiftKey') else False
           
        # use true coordinates 
        picker = self.plotter.interactor.GetRenderWindow().GetInteractor().GetPicker()
        click_pos = np.array(picker.GetPickPosition())[:3]

        # =====================================================================
        # control point selection logic: if the user clicks on one of the 3 global control points, we handle it separately
        # =====================================================================
        if hasattr(self, 'global_control_pts') and self.global_control_pts is not None:
            # distance check to find the closest control point to the click position
            diff_ctrl = self.global_control_pts - click_pos
            dist_sq_ctrl = np.sum(diff_ctrl**2, axis=1)
            closest_ctrl_idx = np.argmin(dist_sq_ctrl)
            min_ctrl_dist = np.sqrt(dist_sq_ctrl[closest_ctrl_idx])
            
            # The click hits the pink/yellow sphere precisely
            if min_ctrl_dist < 0.3:
                # TOGGLE LOGIC: If this exact point was already selected -> deselect it!
                if getattr(self, 'active_control_point_idx', None) == closest_ctrl_idx:
                    self.active_control_point_idx = None
                    # reset the transformation mode and axis lock to None to return to regular interaction
                    if getattr(self, 'transform_mode', None) == 'C':
                        self.transform_mode = None
                        self.axis_lock = None
                    self.lineEdit.setText("ℹ️ Control Point deselected. Regular interaction active.")
                
                else:
                    # activate the clicked control point and store its index for future reference
                    self.active_control_point_idx = closest_ctrl_idx
                    # We remember the start positions in case the user drags immediately
                    self.initial_control_pts = np.copy(self.global_control_pts)
                    self.lineEdit.setText(f"ℹ️ Control Point {closest_ctrl_idx + 1} focused. Press X, Y, Z for local axis lock or drag to move.")
                
                # update the 3D viewer to reflect the selection state of the control points
                self._redraw_and_render(self.data_, clear=True)
                return # IMPORTANT: Skip the molecular atom selection entirely!

        # get corresponding dataset
        all_coords = np.array(self.data_.atom_points[self.id])

        # distance Check
        diff = all_coords - click_pos
        dist_sq = np.sum(diff**2, axis=1)
        picked_atom_idx = np.argmin(dist_sq)

        # 2. Logic switch for the two color planes
        if is_shift_active:
            # PINK PLANE: movable branch for torsion
            if picked_atom_idx in self.rosa_highlight_ids:
                self.rosa_highlight_ids.remove(picked_atom_idx)
            else:
                # prevent duplicates in the list of highlighted atoms
                #if picked_atom_idx not in self.highlight_ids:
                self.rosa_highlight_ids.append(picked_atom_idx)
        else:
            # YELLOW PLANE: the rigid bond axis (max 2 atoms for scenario 2)
            if picked_atom_idx in self.highlight_ids:
                self.highlight_ids.remove(picked_atom_idx)
            else:
                self.highlight_ids.append(picked_atom_idx)

        if (
            self.nics_stack
            and len(self.highlight_ids) == 1
            and self.data_ is not None
        ):
            sel_idx = int(self.highlight_ids[0])
            atom_types = self.data_.atom_types[self.id]

            if 0 <= sel_idx < len(atom_types) and int(atom_types[sel_idx]) == 0 and sel_idx in self.nics_stack:
                entry = self.nics_stack[sel_idx]
                ref_phi = int(entry['ref_phi'])
                ref_theta = int(entry['ref_theta'])
                ref_r = int(entry['ref_r'])

                # Nur setzen, wenn alle 3 Referenzindizes im gültigen Bereich liegen
                if all(0 <= idx < len(atom_types) for idx in (ref_phi, ref_theta, ref_r)):
                    self.green_highlight_ids = [ref_phi]
                    self.cyan_highlight_ids = [ref_theta]
                    self.rosa_highlight_ids = [ref_r]

        self._redraw_and_render(self.data_)

        self.update_geometry_output()
        # --- FIX: Immediately pass focus back to the Qt main window after the click ---
        self.activateWindow()
        self.setFocus()

    def _show_reorder_success_box(self, temp_key):
        """Called later and forces PyVista to reload the trackball style!"""
        QtWidgets.QMessageBox.information(
            self, 
            "Re-Ordering Finished", 
            f"Atom sequence for all {len(self.data_.atom_types[self.id])} atoms\n"
            f"successfully re-ordered, and this single step has been copied\n"
            f"to the new dataset: {temp_key}."
        )
        self.re_order_z_ma.setText("Re-order Z-Ma")
        self.highlight_ids = []
        self.rosa_highlight_ids = []
        self.green_highlight_ids = []
        self.cyan_highlight_ids = []
        self._redraw_and_render(self.data_, reset=False)
        self.reordering_active = False

        # 1. Hauptfenster im Betriebssystem nach vorne holen
        self.activateWindow()
        self.raise_()
        self.setFocus()
        
        # 2. DER ABSOLUTE RESET-HAMMER:
        # We force PyVista to reapply the default camera rotation mode (trackball)
        # to the VTK window. This kills any stuck picker mode!
        if hasattr(self.plotter, 'enable_trackball_style'):
            self.plotter.enable_trackball_style()
        
        # 3. wake up the interactor to ensure it is ready for new events
        if hasattr(self.plotter, 'iren') and self.plotter.iren is not None:
            self.plotter.iren.initialize()
            
        self.plotter.render()

    def update_geometry_output(self):
        count = len(self.highlight_ids)

        if count == len(self.data_.atom_types[self.id]) and count > 1:
            if not getattr(self, 'reordering_active', False):
                return

            mapping = self.highlight_ids

            # create new molecule object 
            # all steps are reordered!!!
            #temp_types = [step_types[mapping] for step_types in self.data_.atom_types]
            #temp_points = [step_points[mapping] for step_points in self.data_.atom_points]

            # create new mol object only with active step:
            temp_types = [self.data_.atom_types[self.id][mapping]]
            temp_points = [self.data_.atom_points[self.id][mapping]]
            temp_energies = [self.data_.energies[self.id]]
            
            temp_key = self.create_new_name(base_name=f"{self.data_.name}_reordered")
            
            temp_data = MoleculeData(
                type='new_unsaved',
                name=temp_key,
                atom_types=temp_types,
                atom_points=temp_points,
                energies=temp_energies
            )
            self.create_new_molecule(temp_key, temp_data)
            #####

            self.reordering_active = False
            self.highlight_ids=[]
            self._redraw_and_render(self.data_)

            # --- DER ENTSCHEIDENDE GENERATIONEN-FIX ---
            # delayed call to show the success message box after the GUI has fully processed the re-ordering
            QtCore.QTimer.singleShot(0, lambda: self._show_reorder_success_box(temp_key))

        # 0 atoms selected
        if count == 0:
            self.label.setText("No selection")
            self.lineEdit.setText("")
            return

        # Retrieve the coordinates of the selected atoms from the current IRC step
        coords = [np.array(self.data_.atom_points[self.id][idx]) for idx in self.highlight_ids]

        # 1 atom selected: show coordinates
        if count == 1:
            id1 = self.highlight_ids[0]
            c = coords[0]
            self.label.setText(f"Coordinates (ID {id1}) X: {c[0]:.3f} | Y: {c[1]:.3f} | Z: {c[2]:.3f}")

        # 2 atoms selected: distance
        elif count == 2:
            id1, id2 = self.highlight_ids
            distance = np.linalg.norm(coords[0] - coords[1])
            self.label.setText(f"Distance (ID {id1}, {id2}) {distance:.3f} Å")

        # 3 atoms selected: bond angle
        elif count == 3:
            id1, id2, id3 = self.highlight_ids
            # vectors from the central atom (id2) to the other two atoms (id1 and id3)
            v1 = coords[0] - coords[1]  # B -> A
            v2 = coords[2] - coords[1]  # B -> C
            
            cos_angle = np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2))
            angle = np.degrees(np.arccos(np.clip(cos_angle, -1.0, 1.0)))
            
            self.label.setText(f"Angle (ID {id1}-{id2}-{id3}) {angle:.2f}°")

        # 4 atoms selected: dihedral angle
        elif count == 4:
            id1, id2, id3, id4 = self.highlight_ids
            b0 = -1.0 * (coords[1] - coords[0])
            b1 = coords[2] - coords[1]
            b2 = coords[3] - coords[2]

            n1 = np.cross(b0, b1)
            n2 = np.cross(b1, b2)
            
            n1 /= np.linalg.norm(n1)
            n2 /= np.linalg.norm(n2)
            
            m1 = np.cross(n1, b1 / np.linalg.norm(b1))
            x = np.dot(n1, n2)
            y = np.dot(m1, n2)
            dihedral = np.degrees(np.arctan2(y, x))
            dihedral = (dihedral + 180.0)%180.0 - 180.0
            
            self.label.setText(f"Dihedral (ID {id1}-{id2}-{id3}-{id4}) {dihedral:.2f}°")

    def change_atom_clicked(self):
        count = len(self.highlight_ids)
        if count != 1:
            self.lineEdit.setText(f"ℹ️ Select only one atom!")
            return

        # 1. retrieve the new element symbol from the GUI and get its atomic number
        symbol = self.atom_box.currentText()
        at_num = SYMBOL_TO_Z.get(symbol, 0)
            
        new_cov_radius = cov_radii.get(at_num, default_radius)

        self.check_temp_key() # no change on imported structures --> triggers new molecule
        picked_atom_idx = self.highlight_ids[0]

        # 2. CALCULATE ADAPTIVE BOND LENGTH
        all_coords = self.data_.atom_points[self.id]
        all_types = self.data_.atom_types[self.id]
        
        if len(all_coords) > 1:
            # Position of the atom to be changed
            pos_A = all_coords[picked_atom_idx]
            
            # Calculate distances to ALL other atoms to find the direct bonding partner
            diffs = all_coords - pos_A
            dists_sq = np.sum(diffs**2, axis=1)
            
            # Set the atom's own index to infinity so it does not choose itself as a neighbor
            dists_sq[picked_atom_idx] = np.inf
            neighbor_idx = np.argmin(dists_sq)
            
            # positions and types of the nearest neighbor
            pos_B = all_coords[neighbor_idx]
            neighbor_at_num = all_types[neighbor_idx]
            neighbor_cov_radius = cov_radii.get(neighbor_at_num, default_radius)
            
            # calculate the vector from the neighbor to the picked atom and its current distance and normalized direction
            vector_BA = pos_A - pos_B
            current_dist = np.linalg.norm(vector_BA)
            
            if current_dist > 0.001:
                direction_vector = vector_BA / current_dist
                
                # Determine the new ideal bond length
                ideal_dist = neighbor_cov_radius + new_cov_radius
                
                # change the position of the picked atom to maintain the ideal bond length with its neighbor
                self.data_.atom_points[self.id][picked_atom_idx] = pos_B + direction_vector * ideal_dist

        # 3. TYP-MANIPULATION
        self.data_.atom_types[self.id][picked_atom_idx] = at_num

        # Reset the selection
        self.highlight_ids = []
        # Update Dictionary
        self.dataset_dict[self.data_.name] = self.data_
        # 4. RE-DRAW IN PYVISTA
        self._redraw_and_render(self.data_)

    def delete_atom_clicked(self):
        if not self.highlight_ids:
            return
        self.check_temp_key()

        all_coords = np.array(self.data_.atom_points[self.id], dtype=np.float64)
        all_types = np.array(self.data_.atom_types[self.id])
        num_atoms = len(all_coords)

        # generate a bond list for the current molecule to understand connectivity
        bond_list = get_bond_list(all_coords, all_types)
        count = len(self.highlight_ids)

        if count > 1: 
            # Multi-delete (no geometry relaxation)
            self.data_.atom_points[self.id] = np.delete(all_coords, self.highlight_ids, axis=0)
            self.data_.atom_types[self.id] = np.delete(all_types, self.highlight_ids, axis=0)
            self.highlight_ids = []
            self.dataset_dict[self.data_.name] = self.data_
            self._redraw_and_render(self.data_)
        else: 
            # === TARGETED DELETION OF A SINGLE ATOM (with geometry relaxation) ===
            del_idx = self.highlight_ids[0]

            # 1. Find the central atom to which the atom to be deleted is attached
            center_idx = None
            for b in bond_list:
                _, u, v = b
                if u == del_idx:
                    center_idx = v
                    break
                elif v == del_idx:
                    center_idx = u
                    break

            # Remove the atom from the arrays
            all_coords = np.delete(all_coords, del_idx, axis=0)
            all_types = np.delete(all_types, del_idx, axis=0)
            num_atoms = len(all_coords)

            # in case of an isolated atom (no bonds), we simply update the molecule without any geometry relaxation
            if center_idx is None:
                self.data_.atom_points[self.id] = all_coords
                self.data_.atom_types[self.id] = all_types
                self.highlight_ids = []
                self.dataset_dict[self.data_.name] = self.data_
                self._redraw_and_render(self.data_)
                return

            # Since an element was deleted, indices greater than del_idx must be reduced by 1
            if center_idx > del_idx:
                center_idx -= 1

            # Build a fresh bond_list for the reduced system
            bond_list = get_bond_list(all_coords, all_types)
            pos_C = all_coords[center_idx]

            # calculate the remaining neighbors of the central atom after deletion
            rem_neighbors = []
            for b in bond_list:
                _, u, v = b
                if u == center_idx:
                    rem_neighbors.append(v)
                elif v == center_idx:
                    rem_neighbors.append(u)

            # === NEW LOGIC: GEOMETRY RETREAT BASED ON THE ORIGINAL STATE ===
            # We determine how many neighbors the central atom had BEFORE deletion
            # Since the deleted atom has already been removed from all_coords, the 
            # number of neighbors BEFORE deletion is exactly: len(rem_neighbors) + 1
            num_neighbors_before = len(rem_neighbors) + 1

            # Case A: came from 5 neighbors (trigonal bipyramidal) -> back to 4 neighbors (sp3 tetrahedral, 109.5°)
            if num_neighbors_before == 5:
                idx_1, idx_2, idx_3 = rem_neighbors[0], rem_neighbors[1], rem_neighbors[2]
                scores = []
                for idx in [idx_1, idx_2, idx_3]:
                    sub_len = len(self._get_substituent_indices(center_idx, idx, bond_list, num_atoms))
                    scores.append((int(all_types[idx]) * 1000 + sub_len, idx))
                scores.sort(key=lambda x: x[0], reverse=True)
                
                idx_heavy1 = scores[0][1]
                idx_heavy2 = scores[1][1]
                idx_light  = scores[2][1]

                v_h1 = all_coords[idx_heavy1] - pos_C
                v_h2 = all_coords[idx_heavy2] - pos_C
                v_h1_n = v_h1 / np.linalg.norm(v_h1)
                v_h2_n = v_h2 / np.linalg.norm(v_h2)
                
                plane_normal = np.cross(v_h1_n, v_h2_n)
                plane_normal_norm = plane_normal / np.linalg.norm(plane_normal) if np.linalg.norm(plane_normal) > 0.001 else np.array([0.0, 0.0, 1.0])
                mid_heavy_vec = -(v_h1_n + v_h2_n)
                mid_heavy_vec /= np.linalg.norm(mid_heavy_vec)

                v_light_target = mid_heavy_vec 

                sub_light_indices = self._get_substituent_indices(center_idx, idx_light, bond_list, num_atoms)
                v_light_old = all_coords[idx_light] - pos_C
                v_light_old_n = v_light_old / np.linalg.norm(v_light_old)
                
                v_cross = np.cross(v_light_old_n, v_light_target)
                v_dot = np.dot(v_light_old_n, v_light_target)
                v_s = np.linalg.norm(v_cross)
                
                if v_s > 0.001:
                    vx = np.array([[0.0, -v_cross[2], v_cross[1]], 
                                   [v_cross[2], 0.0, -v_cross[0]], 
                                   [-v_cross[1], v_cross[0], 0.0]])
                    R = np.eye(3) + vx + np.dot(vx, vx) * ((1.0 - v_dot) / (v_s**2))
                    for idx in sub_light_indices:
                        all_coords[idx] = np.dot(R, all_coords[idx] - pos_C) + pos_C

            # Case B: came from 4 neighbors (tetrahedral) -> back to 3 neighbors (sp2 trigonal planar, 120°)
            elif num_neighbors_before == 4:
                idx_1, idx_2, idx_3 = rem_neighbors[0], rem_neighbors[1], rem_neighbors[2]
                
                # position all three neighbors relative to the central atom (in plane)
                v1 = all_coords[idx_1] - pos_C
                v2 = all_coords[idx_2] - pos_C
                v3 = all_coords[idx_3] - pos_C
                v1_n = v1 / np.linalg.norm(v1)
                v2_n = v2 / np.linalg.norm(v2)
                
                plane_normal = np.cross(v1_n, v2_n)
                plane_normal_norm = plane_normal / np.linalg.norm(plane_normal) if np.linalg.norm(plane_normal) > 0.001 else np.array([0.0, 0.0, 1.0])
                
                # force the remaining two substituents to be exactly 120° apart in the plane defined by the first substituent and the plane normal
                def rotate_around_axis(vector, axis, angle_deg):
                    rad = np.radians(angle_deg)
                    c, s = np.cos(rad), np.sin(rad)
                    ux = np.array([[0.0, -axis[2], axis[1]], [axis[2], 0.0, -axis[0]], [-axis[1], axis[0], 0.0]])
                    return c * vector + s * np.cross(axis, vector) + (1 - c) * np.dot(axis, vector) * axis

                # We take v1 as the fixed anchor and fan out v2 and v3 on a 120° grid
                v2_target = rotate_around_axis(v1_n, plane_normal_norm, 120)
                v3_target = rotate_around_axis(v1_n, plane_normal_norm, -120)
                
                for idx_sub, v_target in [(idx_2, v2_target), (idx_3, v3_target)]:
                    sub_indices = self._get_substituent_indices(center_idx, idx_sub, bond_list, num_atoms)
                    v_old = all_coords[idx_sub] - pos_C
                    v_old_n = v_old / np.linalg.norm(v_old)
                    v_cross = np.cross(v_old_n, v_target)
                    v_dot = np.dot(v_old_n, v_target)
                    v_s = np.linalg.norm(v_cross)
                    if v_s > 0.001:
                        vx = np.array([[0.0, -v_cross[2], v_cross[1]], [v_cross[2], 0.0, -v_cross[0]], [-v_cross[1], v_cross[0], 0.0]])
                        R = np.eye(3) + vx + np.dot(vx, vx) * ((1.0 - v_dot) / (v_s**2))
                        for idx in sub_indices:
                            all_coords[idx] = np.dot(R, all_coords[idx] - pos_C) + pos_C

            # Case C: came from 3 neighbors (trigonal planar) -> back to 2 neighbors (sp-linear, stretch to 180° perfectly)
            elif num_neighbors_before == 3:
                idx_remain1, idx_remain2 = rem_neighbors[0], rem_neighbors[1]
                
                # use the heavier substituent as the anchor and force the lighter one to be exactly opposite
                v1 = all_coords[idx_remain1] - pos_C
                v1_n = v1 / np.linalg.norm(v1)
                
                # The second fragment must be forced to exactly 180° opposite (alkyne linearization)
                v2_target = -1.0 * v1_n
                sub2_indices = self._get_substituent_indices(center_idx, idx_remain2, bond_list, num_atoms)
                
                v2_old = all_coords[idx_remain2] - pos_C
                v2_old_n = v2_old / np.linalg.norm(v2_old)
                
                v_cross = np.cross(v2_old_n, v2_target)
                v_dot = np.dot(v2_old_n, v2_target)
                v_s = np.linalg.norm(v_cross)
                
                if v_s > 0.001:
                    vx = np.array([[0.0, -v_cross[2], v_cross[1]], 
                                   [v_cross[2], 0.0, -v_cross[0]], 
                                   [-v_cross[1], v_cross[0], 0.0]])
                    R = np.eye(3) + vx + np.dot(vx, vx) * ((1.0 - v_dot) / (v_s**2))
                    for idx in sub2_indices:
                        all_coords[idx] = np.dot(R, all_coords[idx] - pos_C) + pos_C
                else:
                    dist2 = np.linalg.norm(v2)
                    all_coords[idx_remain2] = pos_C + v2_target * dist2

            # Write arrays back
            self.data_.atom_points[self.id] = all_coords
            self.data_.atom_types[self.id] = all_types
            self.highlight_ids = []
            self.dataset_dict[self.data_.name] = self.data_
            self._redraw_and_render(self.data_, reset=False)

    def change_atom_type_only(self):
        """Only swaps the element symbol while keeping the 3D coordinates fixed."""
        if not self.highlight_ids:
            return

        # get element symbol from the GUI and convert to atomic number
        symbol = self.atom_box.currentText()
        at_num = SYMBOL_TO_Z.get(symbol, 0)

        self.check_temp_key()
        picked_atom_idx = self.highlight_ids[0]

        # only change the atom type without altering the coordinates
        self.data_.atom_types[self.id][picked_atom_idx] = at_num
        # Update Dictionary
        self.dataset_dict[self.data_.name] = self.data_
        self.highlight_ids = []
        # Re-Draw 
        self._redraw_and_render(self.data_)

    def _get_substituent_indices(self, center_idx, neighbor_idx, bond_list, num_atoms):
        """Finds all atoms attached to the neighboring atom (substituent island),

        without taking the path back to the central atom."""
        
        # Extract the raw indices from your bond_list [[2, i, j], ...]
        adj = {i: [] for i in range(num_atoms)}
        for b in bond_list:
            _, u, v = b  # unpack the structure: [2, i, j]
            adj[u].append(v)
            adj[v].append(u)
            
        visited = {center_idx, neighbor_idx}
        queue = deque([neighbor_idx])
        substituent_atoms = [neighbor_idx]
        
        while queue:
            curr = queue.popleft()
            for nxt in adj[curr]:
                if nxt not in visited:
                    visited.add(nxt)
                    queue.append(nxt)
                    substituent_atoms.append(nxt)
                    
        return substituent_atoms

    def add_atom_clicked(self):
        # 1. get the new atom type from the GUI and convert to atomic number
        symbol = self.atom_box.currentText()
        new_at_num = SYMBOL_TO_Z.get(symbol, 0)
        #if new_at_num == 0: return

        # === NEW: CHECK FOR EMPTY SPACE ===
        # Falls keine Datei geladen ist (self.data_ ist None oder existiert nicht)
        if not hasattr(self, 'data_') or self.data_ is None:
            
            # create a new molecule with a single atom at the origin
            single_step_types = [np.array([new_at_num], dtype=int)]
            single_step_points = [np.array([[0.0, 0.0, 0.0]], dtype=float)]
            single_step_energies = [0.0]
            temp_key = self.create_new_name()

            temp_data = MoleculeData(
                type='new_unsaved',
                name=temp_key,
                atom_types=single_step_types,
                atom_points=single_step_points,
                energies=single_step_energies
            )
            
            self.create_new_molecule(temp_key, temp_data)
            self.plot_picked(self.data_, 0)

            return
            
        count = len(self.highlight_ids)
        # For coordinated attachment, exactly ONE central atom must be selected
        if count != 1:
            self.lineEdit.setText("⚠️ Please select exactly one central atom to which the new atom should be attached!")
            return
        
        new_cov_radius = cov_radii.get(new_at_num, default_radius)

        self.check_temp_key() #####
        center_idx = self.highlight_ids[0]

        all_coords = self.data_.atom_points[self.id]
        all_types = self.data_.atom_types[self.id]

        pos_C = all_coords[center_idx] # central atom position
        center_at_num = all_types[center_idx]
        center_cov_radius = cov_radii.get(center_at_num, default_radius)
        
        # ideal bond length is the sum of the covalent radii of the central atom and the new atom
        ideal_bond_len = center_cov_radius + new_cov_radius

        # 2. SIMPLIFIED SEARCH VIA THE BOND_LIST
        neighbor_vectors = []
        neighbor_indices = []  # save the indices of the neighbors for later use
        bond_list = get_bond_list(self.data_.atom_points[self.id], self.data_.atom_types[self.id])
                                
        for b in bond_list:
            _, u, v = b  # unpack the structure: [2, i, j]
            if u == center_idx:
                neighbor_indices.append(v)
            elif v == center_idx:
                neighbor_indices.append(u)

        # calculate direction vectors from the found indices
        for idx in neighbor_indices:
            diff = all_coords[idx] - pos_C
            dist = np.linalg.norm(diff)
            if dist > 0.001:
                neighbor_vectors.append(diff / dist)

        num_neighbors = len(neighbor_vectors)
        new_direction = np.array([0.0, 0.0, 1.0]) # Fallback

        # =====================================================================
        # BRANCH: Intelligent geometry completion (VSEPR)
        # =====================================================================
        
        # Case 1: exactly 1 existing neighbor -> linear (180°) or tetrahedral (109.5°) depending on the central atom's hybridization
        if num_neighbors == 1:
            v1 = np.array(neighbor_vectors[0]).flatten()
            if center_at_num == 6:
                ortho = np.cross(v1, [0.0, 0.0, 1.0])
                if np.linalg.norm(ortho) < 0.001:
                    ortho = np.cross(v1, [0.0, 1.0, 0.0])
                ortho /= np.linalg.norm(ortho)
                new_direction = (-1.0/3.0) * v1 + (math.sqrt(8.0)/3.0) * ortho
                new_direction /= np.linalg.norm(new_direction)
            else:
                new_direction = -v1

        # Case 2: exactly 2 existing neighbors -> perfectly trigonal planar (120°) via the PCA plane
        elif num_neighbors == 2:
            idx_1 = neighbor_indices[0]
            idx_2 = neighbor_indices[1]
            
            # --- 1. PRIORITY CHECK (which fragment is the heavy one?) ---
            # We calculate island sizes to decide when elements are the same (e.g. C)
            num_atoms = len(all_coords)
            len_sub1 = len(self._get_substituent_indices(center_idx, idx_1, bond_list, num_atoms))
            len_sub2 = len(self._get_substituent_indices(center_idx, idx_2, bond_list, num_atoms))
            
            # Score based on atomic number (type) and branch size
            score1 = int(all_types[idx_1]) * 1000 + len_sub1
            score2 = int(all_types[idx_2]) * 1000 + len_sub2
            
            if score1 >= score2:
                idx_heavy, idx_light = idx_1, idx_2
            else:
                idx_heavy, idx_light = idx_2, idx_1
                
            # Basis-Richtungsvektor zum schweren Fragment (bleibt FIX)
            v_heavy = all_coords[idx_heavy] - pos_C
            v_heavy_norm = v_heavy / np.linalg.norm(v_heavy)
            
            # --- 2. OBTAIN THE PHOENIX PLANE FROM THE PRINCIPAL AXES ---
            # calculate the covariance matrix of the three points (central atom + two neighbors), see cuboid
            center_mass = np.mean(all_coords, axis=0)
            shifted = all_coords - center_mass
            cov_matrix = np.cov(shifted, rowvar=False)
            _, eigenvectors = np.linalg.eigh(cov_matrix) # columns are the principal axes
            
            # look for the axis that is most perpendicular to the heavy vector to span a stable plane normal.
            best_dot = 1.0
            plane_normal = np.array([0.0, 0.0, 1.0]) # Fallback
            
            for col in range(3):
                axis = eigenvectors[:, col]
                dot_val = abs(np.dot(axis, v_heavy_norm))
                if dot_val < best_dot:
                    best_dot = dot_val
                    # The cross product of v_heavy and this axis gives the perfect normal of the molecular plane
                    cross_vec = np.cross(v_heavy_norm, axis)
                    if np.linalg.norm(cross_vec) > 0.001:
                        plane_normal = cross_vec / np.linalg.norm(cross_vec)

            # --- 3. compute the rotation matrices for the light atom and the new atom to achieve the desired 120° geometry ---
            # light atom rotates around the plane normal by +120° (+2π/3 rad)
            rad_light = np.radians(120.0)
            c_l, s_l = np.cos(rad_light), np.sin(rad_light)
            ux_l = np.array([[0, -plane_normal[2], plane_normal[1]], 
                             [plane_normal[2], 0, -plane_normal[0]], 
                             [-plane_normal[1], plane_normal[0], 0]])
            R_light = c_l * np.eye(3) + s_l * ux_l + (1 - c_l) * np.outer(plane_normal, plane_normal)
            
            # new atom rotates around the plane normal by -120° (-2π/3 rad)
            rad_new = np.radians(-120.0)
            c_n, s_n = np.cos(rad_new), np.sin(rad_new)
            ux_n = np.array([[0, -plane_normal[2], plane_normal[1]], 
                             [plane_normal[2], 0, -plane_normal[0]], 
                             [-plane_normal[1], plane_normal[0], 0]])
            R_new = c_n * np.eye(3) + s_n * ux_n + (1 - c_n) * np.outer(plane_normal, plane_normal)

            # --- 4. SET THE TARGET DIRECTION FOR THE NEW ATOM HERE ---
            new_direction = np.dot(R_new, v_heavy_norm)
            new_direction /= np.linalg.norm(new_direction)

            # --- 5. rotate the light atom's substituent island rigidly to align with the new ideal direction ---
            sub_light_indices = self._get_substituent_indices(center_idx, idx_light, bond_list, num_atoms)
            
            # save the distance from the central atom to the light atom before rotation
            dist_light = np.linalg.norm(all_coords[idx_light] - pos_C)
            # Ideal new direction vector for the light atom
            v_light_ideal = np.dot(R_light, v_heavy_norm)
            v_light_ideal /= np.linalg.norm(v_light_ideal)
            
            # Compute the required rotation matrix to align the old branch exactly onto v_light_ideal
            v_light_old = all_coords[idx_light] - pos_C
            v_light_old_norm = v_light_old / np.linalg.norm(v_light_old)
            
            v_cross = np.cross(v_light_old_norm, v_light_ideal)
            v_dot = np.dot(v_light_old_norm, v_light_ideal)
            v_s = np.linalg.norm(v_cross)
            
            if v_s > 0.001:
                vx = np.array([[0, -v_cross[2], v_cross[1]], [v_cross[2], 0, -v_cross[0]], [-v_cross[1], v_cross[0], 0]])
                R_ast = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot) / (v_s**2))
                
                # stiffly rotate the entire light substituent branch rigidly around the central atom to align with the ideal direction
                for idx in sub_light_indices:
                    local_pos = all_coords[idx] - pos_C
                    all_coords[idx] = np.dot(R_ast, local_pos) + pos_C
            else:
                # If it happens to already be perfect, force the exact position for H
                all_coords[idx_light] = pos_C + v_light_ideal * dist_light

        # case 3: exactly 3 existing neighbors -> out-of-plane adjustment (sp3 tetrahedral, 109.5°)
        elif num_neighbors == 3:
            idx_1 = neighbor_indices[0]
            idx_2 = neighbor_indices[1]
            idx_3 = neighbor_indices[2]
            
            num_atoms = len(all_coords)
            
            # --- 1. SELECTION BY TOPOLOGICAL PRIORITY ---
            len_sub1 = len(self._get_substituent_indices(center_idx, idx_1, bond_list, num_atoms))
            len_sub2 = len(self._get_substituent_indices(center_idx, idx_2, bond_list, num_atoms))
            len_sub3 = len(self._get_substituent_indices(center_idx, idx_3, bond_list, num_atoms))
            
            # Calculate the score: atomic number * 1000 + island size
            scores = [
                (int(all_types[idx_1]) * 1000 + len_sub1, idx_1),
                (int(all_types[idx_2]) * 1000 + len_sub2, idx_2),
                (int(all_types[idx_3]) * 1000 + len_sub3, idx_3)
            ]
            # Sort in descending order (highest priority first)
            scores.sort(key=lambda x: x[0], reverse=True)
            
            idx_heavy1 = scores[0][1]  # Highest priority (fixed reference 1)
            idx_heavy2 = scores[1][1]  # Second-highest priority (fixed reference 2)
            idx_light  = scores[2][1]  # Niedrigste Prio (WIRD BEWEGT)

            # --- 2. determine the plane defined by the two heaviest substituents
            v_h1 = all_coords[idx_heavy1] - pos_C
            v_h2 = all_coords[idx_heavy2] - pos_C
            v_h1_n = v_h1 / np.linalg.norm(v_h1)
            v_h2_n = v_h2 / np.linalg.norm(v_h2)
            
            # cross product to get the normal vector of the plane defined by the two heavy substituents
            plane_normal = np.cross(v_h1_n, v_h2_n)
            if np.linalg.norm(plane_normal) > 0.001:
                plane_normal_norm = plane_normal / np.linalg.norm(plane_normal)
            else:
                plane_normal_norm = np.array([0.0, 0.0, 1.0])
                
            # angle bisector of the two heavy substituents (points "out" of the plane)
            mid_heavy_vec = -(v_h1_n + v_h2_n)
            mid_heavy_vec /= np.linalg.norm(mid_heavy_vec)

            # --- 3. EXAKTE OUT-OF-PLANE-AUSLENKUNG (DIEDER) BERECHNEN ---
            # in a perfect tetrahedral geometry, the angle between the plane of the two heavy substituents and the new substituent is approximately 54.74°
            out_of_plane_angle = np.radians(54.74)
            cos_out = np.cos(out_of_plane_angle)
            sin_out = np.sin(out_of_plane_angle)
            
            # the new substituent's direction is a combination of the mid_heavy_vec and the plane normal, scaled by the cosine and sine of the out-of-plane angle
            new_direction = cos_out * mid_heavy_vec + sin_out * plane_normal_norm
            new_direction /= np.linalg.norm(new_direction)
            
            # the light substituent's target direction is the opposite of the new substituent's direction, ensuring proper tetrahedral geometry
            v_light_target = cos_out * mid_heavy_vec - sin_out * plane_normal_norm
            v_light_target /= np.linalg.norm(v_light_target)

            # --- 4. stiffly rotate the light substituent's branch to align with the new target direction ---
            sub_light_indices = self._get_substituent_indices(center_idx, idx_light, bond_list, num_atoms)
            dist_light = np.linalg.norm(all_coords[idx_light] - pos_C)
            
            v_light_old = all_coords[idx_light] - pos_C
            v_light_old_n = v_light_old / np.linalg.norm(v_light_old)
            
            # calculate the rotation matrix to align the old light substituent direction with the new target direction
            v_cross = np.cross(v_light_old_n, v_light_target)
            v_dot = np.dot(v_light_old_n, v_light_target)
            v_s = np.linalg.norm(v_cross)
            
            if v_s > 0.001:
                vx = np.array([[0, -v_cross[2], v_cross[1]], 
                               [v_cross[2], 0, -v_cross[0]], 
                               [-v_cross[1], v_cross[0], 0]])
                R_light_ast = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot) / (v_s**2))
                
                # rotate the entire light substituent branch rigidly around the central atom to align with the ideal direction
                for idx in sub_light_indices:
                    local_pos = all_coords[idx] - pos_C
                    all_coords[idx] = np.dot(R_light_ast, local_pos) + pos_C
            else:
                # fallback: if already aligned, just set the exact position for the light substituent
                all_coords[idx_light] = pos_C + v_light_target * dist_light

        # Case 4: exactly 4 existing neighbors -> transition from sp3 (tetrahedral) to sp3d (trigonal bipyramidal, 5-coordinate)
        elif num_neighbors == 4:
            idxs = [neighbor_indices[i] for i in range(4)]
            num_atoms = len(all_coords)
            
            # 1. Calculate priorities
            scores = []
            for idx in idxs:
                sub_len = len(self._get_substituent_indices(center_idx, idx, bond_list, num_atoms))
                scores.append((int(all_types[idx]) * 1000 + sub_len, idx))
            scores.sort(key=lambda x: x, reverse=True)
            
            # The two heaviest form the axial axis, the two lighter ones form the equatorial plane
            idx_ax1 = scores[0][1]
            idx_ax2 = scores[1][1]
            idx_eq1 = scores[2][1]
            idx_eq2 = scores[3][1]
            
            # --- 2. DEFINE THE AXIAL LINEAR AXIS ---
            # We take the vector to the heaviest fragment as the absolute rigid base
            v_ax1 = all_coords[idx_ax1] - pos_C
            v_ax1_n = v_ax1 / np.linalg.norm(v_ax1)
            
            # The second axial fragment must be forced to exactly 180° opposite!
            v_ax2_target = -1.0 * v_ax1_n
            sub_ax2_indices = self._get_substituent_indices(center_idx, idx_ax2, bond_list, num_atoms)
            
            v_ax2_old = all_coords[idx_ax2] - pos_C
            v_ax2_old_n = v_ax2_old / np.linalg.norm(v_ax2_old)
            
            v_cross_ax = np.cross(v_ax2_old_n, v_ax2_target)
            v_dot_ax = np.dot(v_ax2_old_n, v_ax2_target)
            v_s_ax = np.linalg.norm(v_cross_ax)
            
            if v_s_ax > 0.001:
                vx = np.array([[0, -v_cross_ax[2], v_cross_ax[1]], 
                               [v_cross_ax[2], 0, -v_cross_ax[0]], 
                               [-v_cross_ax[1], v_cross_ax[0], 0]])
                R_ax = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot_ax) / (v_s_ax**2))
                for idx in sub_ax2_indices:
                    all_coords[idx] = np.dot(R_ax, all_coords[idx] - pos_C) + pos_C

            # --- 3. BUILD AND NORMALIZE THE EQUATORIAL PLANE ---
            # We look for a stable first equatorial direction in the system
            v_eq1_old = all_coords[idx_eq1] - pos_C
            # project v_eq1_old flat onto the plane perpendicular to the axial axis to get a stable equatorial direction
            v_eq1_proj = v_eq1_old - np.dot(v_eq1_old, v_ax1_n) * v_ax1_n
            
            if np.linalg.norm(v_eq1_proj) > 0.001:
                v_eq1_target = v_eq1_proj / np.linalg.norm(v_eq1_proj)
            else:
                # fallback: if the projection is too small, we can choose an arbitrary orthogonal direction to the axial axis
                ortho = np.cross(v_ax1_n, [0.0, 0.0, 1.0])
                if np.linalg.norm(ortho) < 0.001:
                    ortho = np.cross(v_ax1_n, [0.0, 1.0, 0.0])
                v_eq1_target = ortho / np.linalg.norm(ortho)
                
            # helper function to rotate a vector around an arbitrary axis by a given angle
            def rotate_around_axis(vector, axis, angle_deg):
                rad = np.radians(angle_deg)
                c, s = np.cos(rad), np.sin(rad)
                ux = np.array([[0, -axis[2], axis[1]], 
                               [axis[2], 0, -axis[0]], 
                               [-axis[1], axis[0], 0]])
                return c * vector + s * np.cross(axis, vector) + (1 - c) * np.dot(axis, vector) * axis

            # Calculate the three equatorial directions at the perfect 120° angle
            v_eq2_target = rotate_around_axis(v_eq1_target, v_ax1_n, 120)
            new_direction = rotate_around_axis(v_eq1_target, v_ax1_n, -120)

            # --- 4. ROTATE THE EQUATORIAL BRANCHES CLEANLY ---
            # align Eq1
            sub_eq1_indices = self._get_substituent_indices(center_idx, idx_eq1, bond_list, num_atoms)
            v_eq1_old_n = v_eq1_old / np.linalg.norm(v_eq1_old)
            v_cross1 = np.cross(v_eq1_old_n, v_eq1_target)
            v_dot1 = np.dot(v_eq1_old_n, v_eq1_target)
            s1 = np.linalg.norm(v_cross1)
            if s1 > 0.001:
                vx1 = np.array([[0, -v_cross1[2], v_cross1[1]], [v_cross1[2], 0, -v_cross1[0]], [-v_cross1[1], v_cross1[0], 0]])
                R1 = np.eye(3) + vx1 + np.dot(vx1, vx1) * ((1 - v_dot1) / (s1**2))
                for idx in sub_eq1_indices:
                    all_coords[idx] = np.dot(R1, all_coords[idx] - pos_C) + pos_C

            # align Eq2
            sub_eq2_indices = self._get_substituent_indices(center_idx, idx_eq2, bond_list, num_atoms)
            v_eq2_old = all_coords[idx_eq2] - pos_C
            v_eq2_old_n = v_eq2_old / np.linalg.norm(v_eq2_old)
            v_cross2 = np.cross(v_eq2_old_n, v_eq2_target)
            v_dot2 = np.dot(v_eq2_old_n, v_eq2_target)
            s2 = np.linalg.norm(v_cross2)
            if s2 > 0.001:
                vx2 = np.array([[0, -v_cross2[2], v_cross2[1]], [v_cross2[2], 0, -v_cross2[0]], [-v_cross2[1], v_cross2[0], 0]])
                R2 = np.eye(3) + vx2 + np.dot(vx2, vx2) * ((1 - v_dot2) / (s2**2))
                for idx in sub_eq2_indices:
                    all_coords[idx] = np.dot(R2, all_coords[idx] - pos_C) + pos_C

        # Case 5: exactly 5 existing neighbors -> transition to sp3d2 (octahedral, 6-coordinate)
        elif num_neighbors == 5:
            # force octahedral geometry by identifying the heaviest substituent as the rigid anchor and arranging the others accordingly
            idxs = [neighbor_indices[i] for i in range(5)]
            num_atoms = len(all_coords)
            
            scores = []
            for idx in idxs:
                sub_len = len(self._get_substituent_indices(center_idx, idx, bond_list, num_atoms))
                scores.append((int(all_types[idx]) * 1000 + sub_len, idx))
            scores.sort(key=lambda x: x[0], reverse=True)
            
            # the heaviest substituent is chosen as the rigid anchor, and the new atom is placed exactly opposite to it to complete the octahedral axis
            idx_anchor = scores[0][1]
            v_anc = all_coords[idx_anchor] - pos_C
            v_anc_n = v_anc / np.linalg.norm(v_anc)
            
            # The new atom is placed exactly opposite the rigid anchor to complete the octahedral axis
            new_direction = -1.0 * v_anc_n
            
            # The remaining 4 substituents are pushed flat into the equatorial plane (90° to the anchor)
            # and arranged crosswise at a 90° separation
            ortho1 = np.cross(v_anc_n, [0.0, 0.0, 1.0])
            if np.linalg.norm(ortho1) < 0.001:
                ortho1 = np.cross(v_anc_n, [0.0, 1.0, 0.0])
            ortho1 /= np.linalg.norm(ortho1)
            ortho2 = np.cross(v_anc_n, ortho1)
            ortho2 /= np.linalg.norm(ortho2)
            
            targets = [ortho1, ortho2, -ortho1, -ortho2]
            for i in range(1, 5):
                idx_move = scores[i][1]
                v_target = targets[i-1]
                sub_indices = self._get_substituent_indices(center_idx, idx_move, bond_list, num_atoms)
                v_old = all_coords[idx_move] - pos_C
                v_old_n = v_old / np.linalg.norm(v_old)
                v_cross = np.cross(v_old_n, v_target)
                v_dot = np.dot(v_old_n, v_target)
                v_s = np.linalg.norm(v_cross)
                if v_s > 0.001:
                    vx = np.array([[0, -v_cross[2], v_cross[1]], [v_cross[2], 0, -v_cross[0]], [-v_cross[1], v_cross[0], 0]])
                    R = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot) / (v_s**2))
                    for idx in sub_indices:
                        all_coords[idx] = np.dot(R, all_coords[idx] - pos_C) + pos_C

        # Case 6 or more substituents -> fallback (simple radial push away from the center)
        else:
            # in case of 6 or more substituents, we simply push the new atom radially away from the center of mass of the existing neighbors
            sum_vec = np.zeros(3)
            for idx in neighbor_indices:
                diff = all_coords[idx] - pos_C
                if np.linalg.norm(diff) > 0.001:
                    sum_vec += diff / np.linalg.norm(diff)
            
            if np.linalg.norm(sum_vec) > 0.001:
                new_direction = -sum_vec / np.linalg.norm(sum_vec)
            else:
                new_direction = np.array([0.0, 0.0, 1.0])
        
        # 4. calculate new atom position based on the ideal bond length and the determined direction
        new_atom_pos = pos_C + new_direction * ideal_bond_len

        # 5. all_coords now contains the displaced positions of the old neighbors
        self.data_.atom_points[self.id] = np.vstack([all_coords, new_atom_pos.reshape(1, 3)])
        self.data_.atom_types[self.id] = np.append(all_types, new_at_num)
        
        # Reset the selection, 
        self.highlight_ids = []
        
        # Update Dictionary
        self.dataset_dict[self.data_.name] = self.data_
        
        # 6. RE-DRAW IN PYVISTA
        self._redraw_and_render(self.data_)

    def _spawn_atom_at_coordinates(self, coords, symbol,clear=True):
        """Spawn single Atom at a 3D coordinate in empty space"""
        at_num = SYMBOL_TO_Z.get(symbol, 0)
        # if at_num == 0: return
        
        # in case of empty space, we create a new molecule with a single atom at the clicked coordinates
        if not hasattr(self, 'data_') or self.data_ is None:

            single_step_types = [np.array([at_num], dtype=int)]
            single_step_points = [np.array([coords], dtype=float)] # exactly at the clicked coordinates
            single_step_energies = [0.0]
            temp_key = self.create_new_name()
            
            temp_data = MoleculeData(
                type='new_unsaved',
                name=temp_key,
                atom_types=single_step_types,
                atom_points=single_step_points,
                energies=single_step_energies
            )
            self.create_new_molecule(temp_key, temp_data)
            self.plot_picked(self.data_, 0)

        else:
            self.check_temp_key()
            # If a molecule already exists, we simply append the unbound atom to the arrays!
            self.data_.atom_points[self.id] = np.vstack([self.data_.atom_points[self.id], coords])
            self.data_.atom_types[self.id] = np.append(self.data_.atom_types[self.id], at_num)
            
            # Update Dictionary
            self.dataset_dict[self.data_.name] = self.data_
        # 6. RE-DRAW IN PYVISTA
        self._redraw_and_render(self.data_, clear)

    def _spawn_group_at_coordinates(self, coords, template):
        """spawns a predefined group of atoms (fragment) at the clicked coordinates in 3D space."""
        #template = self.fragment_dict.get(group_name)
        if template is None: return
        
        if not hasattr(self, 'data_') or self.data_ is None:
            fragment = copy.deepcopy(template)
            #new_points = np.delete(fragment.atom_points, fragment.replace_vector_idx, axis=0)
            #new_types = np.delete(fragment.atom_types, fragment.replace_vector_idx, axis=0)
            new_points = fragment.atom_points
            new_types = fragment.atom_types

            temp_key = self.create_new_name()
            temp_data = MoleculeData(
                type='new_unsaved',
                name=temp_key,
                atom_types=[new_types],
                atom_points=[new_points],
                energies=[0.0]
            )
            self.create_new_molecule(temp_key, temp_data)
            self.plot_picked(self.data_, 0)

        else:
            # shift the fragment's coordinates to the clicked position
            transformed_points = template.atom_points + coords
            self.check_temp_key()
            # Append to the existing system
            all_coords = self.data_.atom_points[self.id]
            all_types = self.data_.atom_types[self.id]
            self.data_.atom_points[self.id] = np.vstack([all_coords, transformed_points])
            self.data_.atom_types[self.id] = np.append(all_types, template.atom_types)
            
            # Update Dictionary
            self.dataset_dict[self.data_.name] = self.data_
        # 6. RE-DRAW IN PYVISTA
        self._redraw_and_render(self.data_)

    def add_group_clicked(self, paste = False):
        # 1. Retrieve the selected group template from the UI
        if not paste:
            group_name = self.frag_box.currentText()
            template = self.fragment_dict.get(group_name)
        else:
            template = self.copied_fragment

        if template is None: return

        count = len(self.highlight_ids)

        # Deep copy of the fragment for this operation
        fragment = copy.deepcopy(template)

        # === CHECK FOR EMPTY SPACE ===
        if not hasattr(self, 'data_') or self.data_ is None:
            new_points = fragment.atom_points
            new_types = fragment.atom_types
            single_step_types = [new_types]
            single_step_points = [new_points]
            single_step_energies = [0.0]
            temp_key = self.create_new_name()

            temp_data = MoleculeData(
                type='new_unsaved',
                name=temp_key,
                atom_types=single_step_types,
                atom_points=single_step_points,
                energies=single_step_energies
            )
            self.create_new_molecule(temp_key, temp_data)
            self.plot_picked(self.data_, 0)
            return

        all_coords = np.array(self.data_.atom_points[self.id], dtype=np.float64)
        all_types = np.array(self.data_.atom_types[self.id])

        # === VARIANTE A: LEERER RAUM / NICHTS MARKIERT ===
        if count == 0 or len(all_coords) == 0:
            new_points = fragment.atom_points
            new_types = fragment.atom_types
            self.data_.atom_points[self.id] = np.vstack([all_coords, new_points])
            self.data_.atom_types[self.id] = np.append(all_types, new_types)
            self.dataset_dict[self.data_.name] = self.data_
            self.highlight_ids = []
            self._redraw_and_render(self.data_)
            return

        # === Option B - exactly one atom is selected ===
        if count == 1:
            self.check_temp_key()

            center_idx = self.highlight_ids[0]
            pos_C = all_coords[center_idx]
            center_at_num = int(all_types[center_idx])
            
            # create fresh bond list to find the neighbors of the central atom
            bond_list = get_bond_list(all_coords, all_types)
            
            neighbor_indices = []
            for b in bond_list:
                _, u, v = b
                if u == center_idx: neighbor_indices.append(v)
                elif v == center_idx: neighbor_indices.append(u)

            neighbor_vectors = []
            for idx in neighbor_indices:
                diff = all_coords[idx] - pos_C
                dist = np.linalg.norm(diff)
                if dist > 0.001:
                    neighbor_vectors.append(diff / dist)
                    
            num_neighbors = len(neighbor_vectors)
            new_direction = np.array([0.0, 0.0, 1.0]) # Fallback

            # -----------------------------------------------------------------
            # Case 1: exactly 1 neighbor -> linear (180°) or terminal atom 
            # -----------------------------------------------------------------
            if num_neighbors == 1:
                v1 = np.array(neighbor_vectors[0]).flatten()
                if center_at_num == 6:  # Carbon -> bend away at an angle for the sp3 start
                    ortho = np.cross(v1, [0.0, 0.0, 1.0])
                    if np.linalg.norm(ortho) < 0.001:
                        ortho = np.cross(v1, [0.0, 1.0, 0.0])
                    ortho /= np.linalg.norm(ortho)
                    new_direction = (-1.0/3.0) * v1 + (math.sqrt(8.0)/3.0) * ortho
                else:
                    new_direction = -v1
                new_direction /= np.linalg.norm(new_direction)

            # -----------------------------------------------------------------
            # CASE 2: exactly 2 neighbors -> transition to trigonal planar (120°)
            # -----------------------------------------------------------------
            elif num_neighbors == 2:
                idx_1 = neighbor_indices[0]
                idx_2 = neighbor_indices[1]
                
                num_atoms = len(all_coords)
                
                # --- 1. PRIORITY CHECK (which fragment is the heavy one?) ---
                len_sub1 = len(self._get_substituent_indices(center_idx, idx_1, bond_list, num_atoms))
                len_sub2 = len(self._get_substituent_indices(center_idx, idx_2, bond_list, num_atoms))
                
                # Score based on atomic number and branch size
                score1 = int(all_types[idx_1]) * 1000 + len_sub1
                score2 = int(all_types[idx_2]) * 1000 + len_sub2
                
                if score1 >= score2:
                    idx_heavy, idx_light = idx_1, idx_2
                else:
                    idx_heavy, idx_light = idx_2, idx_1
                    
                # basis direction vector to the heavy fragment (remains FIXED)
                v_heavy = all_coords[idx_heavy] - pos_C
                v_heavy_norm = v_heavy / np.linalg.norm(v_heavy)
                
                # --- 2. DETERMINE THE MOLECULAR PLANE FROM THE CROSS PRODUCT OR FALLBACK ---
                v_light_old = all_coords[idx_light] - pos_C
                v_light_old_norm = v_light_old / np.linalg.norm(v_light_old)
                
                plane_normal = np.cross(v_heavy_norm, v_light_old_norm)
                plane_norm_len = np.linalg.norm(plane_normal)
                
                # Safety check for exactly linear arrangements (180° alkyne state)
                if plane_norm_len < 0.001:
                    ortho = np.cross(v_heavy_norm, [0.0, 0.0, 1.0])
                    if np.linalg.norm(ortho) < 0.001:
                        ortho = np.cross(v_heavy_norm, [0.0, 1.0, 0.0])
                    plane_normal_norm = ortho / np.linalg.norm(ortho)
                else:
                    plane_normal_norm = plane_normal / plane_norm_len
                
                # --- 3. calculate 120 ° rotation matrices for the light atom and the new atom to achieve the desired trigonal planar geometry ---
                # the light atom rotates around the plane normal by +120° (+2π/3 rad)
                rad_light = np.radians(120.0)
                c_l, s_l = np.cos(rad_light), np.sin(rad_light)
                ux_l = np.array([[0.0, -plane_normal_norm[2], plane_normal_norm[1]], 
                                 [plane_normal_norm[2], 0.0, -plane_normal_norm[0]], 
                                 [-plane_normal_norm[1], plane_normal_norm[0], 0.0]])
                R_light = c_l * np.eye(3) + s_l * ux_l + (1 - c_l) * np.outer(plane_normal_norm, plane_normal_norm)
                
                # new atom rotates around the plane normal by -120° (-2π/3 rad)
                rad_new = np.radians(-120.0)
                c_n, s_n = np.cos(rad_new), np.sin(rad_new)
                ux_n = np.array([[0.0, -plane_normal_norm[2], plane_normal_norm[1]], 
                                 [plane_normal_norm[2], 0.0, -plane_normal_norm[0]], 
                                 [-plane_normal_norm[1], plane_normal_norm[0], 0.0]])
                R_new = c_n * np.eye(3) + s_n * ux_n + (1 - c_n) * np.outer(plane_normal_norm, plane_normal_norm)
                
                # Set the target direction for the new fragment
                new_direction = np.dot(R_new, v_heavy_norm)
                new_direction /= np.linalg.norm(new_direction)
                
                # --- 4. rotate the light atom's substituent branch rigidly to align with the new ideal direction ---
                v_light_target = np.dot(R_light, v_heavy_norm)
                v_light_target /= np.linalg.norm(v_light_target)
                
                v_cross = np.cross(v_light_old_norm, v_light_target)
                v_dot = np.dot(v_light_old_norm, v_light_target)
                v_s = np.linalg.norm(v_cross)
                
                sub_light_indices = self._get_substituent_indices(center_idx, idx_light, bond_list, num_atoms)
                
                if v_s > 0.001:
                    vx = np.array([[0.0, -v_cross[2], v_cross[1]], 
                                   [v_cross[2], 0.0, -v_cross[0]], 
                                   [-v_cross[1], v_cross[0], 0.0]])
                    R_ast = np.eye(3) + vx + np.dot(vx, vx) * ((1.0 - v_dot) / (v_s**2))
                    
                    for idx in sub_light_indices:
                        all_coords[idx] = np.dot(R_ast, all_coords[idx] - pos_C) + pos_C
                else:
                    dist_light = np.linalg.norm(all_coords[idx_light] - pos_C)
                    all_coords[idx_light] = pos_C + v_light_target * dist_light

            # -----------------------------------------------------------------
            # Case 3: exactly 3 existing neighbors -> universal sp3-tetrahedral orientation (109.5°)
            # -----------------------------------------------------------------
            elif num_neighbors == 3:
                idx_1 = neighbor_indices[0]
                idx_2 = neighbor_indices[1]
                idx_3 = neighbor_indices[2]
                
                num_atoms = len(all_coords)
                
                # --- 1. SELECTION BY TOPOLOGICAL PRIORITY ---
                len_sub1 = len(self._get_substituent_indices(center_idx, idx_1, bond_list, num_atoms))
                len_sub2 = len(self._get_substituent_indices(center_idx, idx_2, bond_list, num_atoms))
                len_sub3 = len(self._get_substituent_indices(center_idx, idx_3, bond_list, num_atoms))
                
                scores = [
                    (int(all_types[idx_1]) * 1000 + len_sub1, idx_1),
                    (int(all_types[idx_2]) * 1000 + len_sub2, idx_2),
                    (int(all_types[idx_3]) * 1000 + len_sub3, idx_3)
                ]
                scores.sort(key=lambda x: x[0], reverse=True)
                
                # access the indices of the two heaviest substituents and the lightest one
                idx_heavy1 = scores[0][1]
                idx_heavy2 = scores[1][1]
                idx_light  = scores[2][1]

                # --- 2. determine the plane defined by the two heaviest substituents (reference)
                v_h1 = all_coords[idx_heavy1] - pos_C
                v_h2 = all_coords[idx_heavy2] - pos_C
                v_h1_n = v_h1 / np.linalg.norm(v_h1)
                v_h2_n = v_h2 / np.linalg.norm(v_h2)
                
                plane_normal = np.cross(v_h1_n, v_h2_n)
                if np.linalg.norm(plane_normal) > 0.001:
                    plane_normal_norm = plane_normal / np.linalg.norm(plane_normal)
                else:
                    plane_normal_norm = np.array([0.0, 0.0, 1.0])
                    
                mid_heavy_vec = -(v_h1_n + v_h2_n)
                mid_heavy_vec /= np.linalg.norm(mid_heavy_vec)

                # --- 3. calculate the exact out-of-plane angle (dieder) for the new substituent
                out_of_plane_angle = np.radians(54.74)
                cos_out = np.cos(out_of_plane_angle)
                sin_out = np.sin(out_of_plane_angle)
                
                new_direction = cos_out * mid_heavy_vec + sin_out * plane_normal_norm
                new_direction /= np.linalg.norm(new_direction)
                
                v_light_target = cos_out * mid_heavy_vec - sin_out * plane_normal_norm
                v_light_target /= np.linalg.norm(v_light_target)

                # --- 4. stiffly rotate the light substituent's branch to align with the new target direction
                sub_light_indices = self._get_substituent_indices(center_idx, idx_light, bond_list, num_atoms)
                dist_light = np.linalg.norm(all_coords[idx_light] - pos_C)
                
                v_light_old = all_coords[idx_light] - pos_C
                v_light_old_n = v_light_old / np.linalg.norm(v_light_old)
                
                v_cross = np.cross(v_light_old_n, v_light_target)
                v_dot = np.dot(v_light_old_n, v_light_target)
                v_s = np.linalg.norm(v_cross)
                
                if v_s > 0.001:
                    # FIX 2: EXACT ELEMENT INDEXING, [1], [2] FOR THE MATRIX!
                    vx = np.array([[0.0, -v_cross[2], v_cross[1]], 
                                   [v_cross[2], 0.0, -v_cross[0]], 
                                   [-v_cross[1], v_cross[0], 0.0]])
                    R_light_ast = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot) / (v_s**2))
                    
                    for idx in sub_light_indices:
                        all_coords[idx] = np.dot(R_light_ast, all_coords[idx] - pos_C) + pos_C
                else:
                    all_coords[idx_light] = pos_C + v_light_target * dist_light

            # -----------------------------------------------------------------
            # Case 4: exactly 4 existing neighbors -> perfect trigonal-bipyramidal geometry (sp3d)
            # -----------------------------------------------------------------
            elif num_neighbors == 4:
                idxs = [neighbor_indices[i] for i in range(4)]
                num_atoms = len(all_coords)
                
                # 1. Calculate priorities
                scores = []
                for idx in idxs:
                    sub_len = len(self._get_substituent_indices(center_idx, idx, bond_list, num_atoms))
                    scores.append((int(all_types[idx]) * 1000 + sub_len, idx))
                scores.sort(key=lambda x: x, reverse=True)
                
                # The two heaviest form the axial axis, the two lighter ones form the equatorial plane
                idx_ax1 = scores[0][1]
                idx_ax2 = scores[1][1]
                idx_eq1 = scores[2][1]
                idx_eq2 = scores[3][1]
                
                # --- 2. define the axial linear axis ---
                v_ax1 = all_coords[idx_ax1] - pos_C
                v_ax1_n = v_ax1 / np.linalg.norm(v_ax1)
                
                # Force the second axial fragment exactly 180° opposite
                v_ax2_target = -1.0 * v_ax1_n
                sub_ax2_indices = self._get_substituent_indices(center_idx, idx_ax2, bond_list, num_atoms)
                
                v_ax2_old = all_coords[idx_ax2] - pos_C
                v_ax2_old_n = v_ax2_old / np.linalg.norm(v_ax2_old)
                
                v_cross_ax = np.cross(v_ax2_old_n, v_ax2_target)
                v_dot_ax = np.dot(v_ax2_old_n, v_ax2_target)
                v_s_ax = np.linalg.norm(v_cross_ax)
                
                if v_s_ax > 0.001:
                    # ELEMENT INDEXING FIXED FOR AXIAL ROTATION
                    vx = np.array([[0.0, -v_cross_ax[2], v_cross_ax[1]], 
                                   [v_cross_ax[2], 0.0, -v_cross_ax[0]], 
                                   [-v_cross_ax[1], v_cross_ax[0], 0.0]])
                    R_ax = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot_ax) / (v_s_ax**2))
                    for idx in sub_ax2_indices:
                        all_coords[idx] = np.dot(R_ax, all_coords[idx] - pos_C) + pos_C

                # --- 3. BUILD THE EQUATORIAL PLANE ---
                v_eq1_old = all_coords[idx_eq1] - pos_C
                # project v_eq1_old flat into the plane perpendicular to the axial axis
                v_eq1_proj = v_eq1_old - np.dot(v_eq1_old, v_ax1_n) * v_ax1_n
                
                if np.linalg.norm(v_eq1_proj) > 0.001:
                    v_eq1_target = v_eq1_proj / np.linalg.norm(v_eq1_proj)
                else:
                    ortho = np.cross(v_ax1_n, [0.0, 0.0, 1.0])
                    if np.linalg.norm(ortho) < 0.001:
                        ortho = np.cross(v_ax1_n, [0.0, 1.0, 0.0])
                    v_eq1_target = ortho / np.linalg.norm(ortho)
                    
                # Helper function for Rodrigues rotation aroung axis
                def rotate_around_axis(vector, axis, angle_deg):
                    rad = np.radians(angle_deg)
                    c, s = np.cos(rad), np.sin(rad)
                    ux = np.array([[0.0, -axis[2], axis[1]], 
                                   [axis[2], 0.0, -axis[0]], 
                                   [-axis[1], axis[0], 0.0]])
                    return c * vector + s * np.cross(axis, vector) + (1 - c) * np.dot(axis, vector) * axis

                # Calculate the three equatorial directions at the perfect 120° angle
                v_eq2_target = rotate_around_axis(v_eq1_target, v_ax1_n, 120)
                new_direction = rotate_around_axis(v_eq1_target, v_ax1_n, -120)

                # --- 4. ROTATE THE EQUATORIAL BRANCHES CLEANLY ---
                # align eq 1
                sub_eq1_indices = self._get_substituent_indices(center_idx, idx_eq1, bond_list, num_atoms)
                v_eq1_old_n = v_eq1_old / np.linalg.norm(v_eq1_old)
                v_cross1 = np.cross(v_eq1_old_n, v_eq1_target)
                v_dot1 = np.dot(v_eq1_old_n, v_eq1_target)
                s1 = np.linalg.norm(v_cross1)
                if s1 > 0.001:
                    vx1 = np.array([[0.0, -v_cross1[2], v_cross1[1]], [v_cross1[2], 0.0, -v_cross1[0]], [-v_cross1[1], v_cross1[0], 0.0]])
                    R1 = np.eye(3) + vx1 + np.dot(vx1, vx1) * ((1 - v_dot1) / (s1**2))
                    for idx in sub_eq1_indices:
                        all_coords[idx] = np.dot(R1, all_coords[idx] - pos_C) + pos_C

                # align eq 2
                sub_eq2_indices = self._get_substituent_indices(center_idx, idx_eq2, bond_list, num_atoms)
                v_eq2_old = all_coords[idx_eq2] - pos_C
                v_eq2_old_n = v_eq2_old / np.linalg.norm(v_eq2_old)
                v_cross2 = np.cross(v_eq2_old_n, v_eq2_target)
                v_dot2 = np.dot(v_eq2_old_n, v_eq2_target)
                s2 = np.linalg.norm(v_cross2)
                if s2 > 0.001:
                    vx2 = np.array([[0.0, -v_cross2[2], v_cross2[1]], [v_cross2[2], 0.0, -v_cross2[0]], [-v_cross2[1], v_cross2[0], 0.0]])
                    R2 = np.eye(3) + vx2 + np.dot(vx2, vx2) * ((1 - v_dot2) / (s2**2))
                    for idx in sub_eq2_indices:
                        all_coords[idx] = np.dot(R2, all_coords[idx] - pos_C) + pos_C


            # -----------------------------------------------------------------
            # Case 5: exactly 5 existing neighbors -> transition to sp3d2 (octahedral, 6-coordinate)
            # -----------------------------------------------------------------
            elif num_neighbors == 5:
                idxs = [neighbor_indices[i] for i in range(5)]
                num_atoms = len(all_coords)
                
                scores = []
                for idx in idxs:
                    sub_len = len(self._get_substituent_indices(center_idx, idx, bond_list, num_atoms))
                    scores.append((int(all_types[idx]) * 1000 + sub_len, idx))
                scores.sort(key=lambda x: x, reverse=True)
                
                # The heaviest group remains rigid as the anchor
                idx_anchor = scores[0][1]
                v_anc = all_coords[idx_anchor] - pos_C
                v_anc_n = v_anc / np.linalg.norm(v_anc)
                
                # The new group fragment is placed exactly opposite to the anchor
                new_direction = -1.0 * v_anc_n
                
                # Arrange the remaining 4 substituents crosswise at a 90° separation in the equatorial plane
                ortho1 = np.cross(v_anc_n, [0.0, 0.0, 1.0])
                if np.linalg.norm(ortho1) < 0.001:
                    ortho1 = np.cross(v_anc_n, [0.0, 1.0, 0.0])
                ortho1 /= np.linalg.norm(ortho1)
                ortho2 = np.cross(v_anc_n, ortho1)
                ortho2 /= np.linalg.norm(ortho2)
                
                targets = [ortho1, ortho2, -ortho1, -ortho2]
                
                for i in range(1, 5):
                    idx_move = scores[i][1]
                    v_target = targets[i-1]
                    sub_indices = self._get_substituent_indices(center_idx, idx_move, bond_list, num_atoms)
                    
                    v_old = all_coords[idx_move] - pos_C
                    v_old_n = v_old / np.linalg.norm(v_old)
                    
                    v_cross = np.cross(v_old_n, v_target)
                    v_dot = np.dot(v_old_n, v_target)
                    v_s = np.linalg.norm(v_cross)
                    
                    if v_s > 0.001:
                        # ELEMENT INDEXING FOR OCTAHEDRAL PROPELLERS IS ABSOLUTELY CLEAN
                        vx = np.array([[0.0, -v_cross[2], v_cross[1]], 
                                       [v_cross[2], 0.0, -v_cross[0]], 
                                       [-v_cross[1], v_cross[0], 0.0]])
                        R = np.eye(3) + vx + np.dot(vx, vx) * ((1 - v_dot) / (v_s**2))
                        for idx in sub_indices:
                            all_coords[idx] = np.dot(R, all_coords[idx] - pos_C) + pos_C

            # -----------------------------------------------------------------
            # CASE 6 OR MORE: fallback (simple radial push away)
            # -----------------------------------------------------------------
            else:
                sum_vec = np.zeros(3)
                for idx in neighbor_indices:
                    diff = all_coords[idx] - pos_C
                    if np.linalg.norm(diff) > 0.001:
                        sum_vec += diff / np.linalg.norm(diff)
                
                if np.linalg.norm(sum_vec) > 0.001:
                    new_direction = -sum_vec / np.linalg.norm(sum_vec)
                else:
                    new_direction = np.array([0.0, 0.0, 1.0])

            # -----------------------------------------------------------------
            # from here docking and export
            # -----------------------------------------------------------------
            anchor_at_num = fragment.atom_types[fragment.anchor_idx].item()
            ideal_bond_len = (cov_radii.get(all_types[center_idx].item(), default_radius) + 
                            cov_radii.get(anchor_at_num, default_radius))
                            
            pos_dock = pos_C + new_direction * ideal_bond_len
            
            vec_frag = fragment.atom_points[fragment.replace_vector_idx] - fragment.atom_points[fragment.anchor_idx]
            vec_frag_norm = (vec_frag / np.linalg.norm(vec_frag)).flatten()
            
            v = np.cross(vec_frag_norm, -1 * new_direction)
            c = np.dot(vec_frag_norm, -1 * new_direction)
            s = np.linalg.norm(v)
            
            if s > 0.001:
                vx = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
                R = np.eye(3) + vx + np.dot(vx, vx) * ((1 - c) / (s**2))
            else:
                R = np.eye(3) if c > 0 else - np.eye(3)

            shifted_frag = fragment.atom_points - fragment.atom_points[fragment.anchor_idx]
            transformed_frag_points = np.dot(shifted_frag, R.T) + pos_dock
            
            transformed_frag_points = np.delete(transformed_frag_points, fragment.replace_vector_idx, axis=0)
            frag_types_clean = np.delete(fragment.atom_types, fragment.replace_vector_idx, axis=0)

            self.data_.atom_points[self.id] = np.vstack([all_coords, transformed_frag_points])
            self.data_.atom_types[self.id] = np.append(all_types, frag_types_clean)
            
            self.dataset_dict[self.data_.name] = self.data_
            self.highlight_ids = []
            self._redraw_and_render(self.data_)

    def repl_frag_clicked(self, paste=False):
        # For coordinated attachment, exactly ONE central atom must be selected
        if len(self.highlight_ids) != 1:
            self.lineEdit.setText("⚠️ Please chose one atom to replace by fragment")
            return

        if len(self.data_.atom_points[self.id]) <2:
            self.lineEdit.setText("⚠️ This operation only works with more than one atom")
            return

        if not paste:
            # 1. get fragment template from the UI
            frag_name = self.frag_box.currentText()
            fragment = self.fragment_dict.get(frag_name)
        else:
            fragment = self.copied_fragment

        if fragment is None:
            return

        self.check_temp_key()
        center_idx = self.highlight_ids

        all_coords = self.data_.atom_points[self.id]
        all_types = self.data_.atom_types[self.id]
        
        pos_H = all_coords[center_idx] # The H atom to be deleted
        
        # find the nearest neighbor to the selected H atom (the central atom to which the fragment will be attached)
        diffs = all_coords - pos_H
        dists_sq = np.sum(diffs**2, axis=1)
        dists_sq[center_idx] = np.inf
        neighbor_idx = np.argmin(dists_sq)
        pos_Zentral = all_coords[neighbor_idx] # e.g. the green chlorine atom
        
        # 1. calculate the normalized target vector (from the central atom to the H atom to be replaced)
        vec_ziel = pos_H - pos_Zentral 
        vec_ziel_norm = vec_ziel / np.linalg.norm(vec_ziel)
        vec_ziel_norm = vec_ziel_norm.flatten() # FIX: In flachen 1D-Vektor umwandeln

        # 2. calculate the normalized fragment vector (from the fragment's anchor atom to the atom that will replace the H atom)
        vec_frag = fragment.atom_points[fragment.replace_vector_idx] - fragment.atom_points[fragment.anchor_idx]
        vec_frag_norm = vec_frag / np.linalg.norm(vec_frag)
        vec_frag_norm = vec_frag_norm.flatten() # FIX: In flachen 1D-Vektor umwandeln

        # 3. calculate the rotation matrix to align the fragment's vector with the target vector
        # Cross product for the rotation axis, dot product for the angle
        v = np.cross(vec_frag_norm, -1*vec_ziel_norm)
        c = np.dot(vec_frag_norm, -1*vec_ziel_norm)
        s = np.linalg.norm(v)
        
        if s > 0.001:
            # cross product matrix (skew-symmetric) for Rodrigues' rotation formula
            vx = np.array([[0, -v[2], v[1]], 
                        [v[2], 0, -v[0]], 
                        [-v[1], v[0], 0]])
            # Rodrigues-Formel
            R = np.eye(3) + vx + np.dot(vx, vx) * ((1 - c) / (s**2))
        else:
            # in case of parallel or anti-parallel vectors, we can use the identity matrix or a 180° rotation
            R = np.eye(3) if c > 0 else -np.eye(3)

        # 4. calculate the ideal bond length based on covalent radii
        center_cov_radius = cov_radii.get(all_types[neighbor_idx].item(), default_radius)
        anchor_cov_radius = cov_radii.get(fragment.atom_types[fragment.anchor_idx].item(), default_radius)
        ideal_bond_len = center_cov_radius + anchor_cov_radius
        
        # New absolute position for the C anchor
        pos_anchor_neu = pos_Zentral + vec_ziel_norm * ideal_bond_len

        # 5. rotate the fragment's coordinates and translate them to the new anchor position
        # We exclude the replacement H atom (index 1) directly!
        valid_indices = [i for i in range(len(fragment.atom_points)) if i != fragment.replace_vector_idx]
        
        frag_points_local = fragment.atom_points[valid_indices]
        frag_types_local = fragment.atom_types[valid_indices]
        
        # stiffly rotate the fragment to align with the target vector and translate to the new anchor position
        transformed_frag_points = np.dot(frag_points_local, R.T) + pos_anchor_neu.reshape(1, 3)

        # Angle in radians (60 degrees)
        alpha = np.radians(60)
        cos_a = np.cos(alpha)
        sin_a = np.sin(alpha)
        u = vec_ziel_norm  # The rotation axis is our normalized bond axis
        
        # Skew-symmetric matrix for the cross product of the axis
        ux = np.array([[0, -u[2], u[1]],
                        [u[2], 0, -u[0]],
                        [-u[1], u[0], 0]])
        
        # Outer product of the axis
        u_tensor = np.outer(u, u)
        
        # Rodrigues rotation matrix for the 60° rotation around the bond axis
        R_staggered = cos_a * np.eye(3) + sin_a * ux + (1 - cos_a) * u_tensor
        
        # Shift points to the local origin of the new anchor, rotate them, and shift them back
        shifted_points = transformed_frag_points - pos_anchor_neu.reshape(1, 3)
        rotated_shifted = np.dot(shifted_points, R_staggered.T)
        transformed_frag_points = rotated_shifted + pos_anchor_neu.reshape(1, 3)
        # ==================================================================

        # 6. DELETE THE OLD H ATOM & EXPAND THE ARRAYS
        all_coords = np.delete(all_coords, center_idx, axis=0)
        all_types = np.delete(all_types, center_idx, axis=0)
        
        self.data_.atom_points[self.id] = np.vstack([all_coords, transformed_frag_points])
        self.data_.atom_types[self.id] = np.append(all_types, frag_types_local)

        # Update Dictionary
        self.dataset_dict[self.data_.name] = self.data_
        self.highlight_ids = []
        self._redraw_and_render(self.data_)

    def show_atm_no_toggled(self):
        self._redraw_and_render(self.data_)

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
            highlight_ids_4=self.cyan_highlight_ids,
            highlight_ids_3=self.green_highlight_ids,
            highlight_ids_2=self.rosa_highlight_ids,
            highlight_ids=self.highlight_ids,
            show_bq = self.show_bq,
            show_atoms=self.show_atoms,
            is_gpaw=data.is_gpaw
        )
        
        for mesh, args in visual_objects:
            plotter.add_mesh(mesh, smooth_shading=True,reset_camera=reset, **args)

        if self.bounding_box.isChecked():
            self.draw_bounding_box(self.plotter, self.data_.atom_points[self.id], self.data_.atom_types[self.id])

        if self.show_atm_no.isChecked():
            atom_points = self.data_.atom_points[self.id]
            draw_atom_labels(self.plotter, atom_points, show_labels=True)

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
                actor._orbital_index = i 

        if not self.hide_nics_arrows.isChecked():
            if hasattr(self, 'combined_arrows') and self.combined_arrows is not None:
                if self.arrow_mesh_config:  # dictionary is not empty
                    self.plotter.add_mesh(
                        self.combined_arrows, 
                        **self.arrow_mesh_config
                    )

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
            # 4. Freshly mount the scalar bar ONLY if the checkbox is actively checked
            if self.check_scalar_bar.isChecked():
                self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)

        # redraw control points (if any) and the preview plane (if any)
        if hasattr(self, 'global_control_pts') and self.global_control_pts is not None:
            # We retrieve the currently selected index (fallback to -1 if nothing is selected)
            active_idx = getattr(self, 'active_control_point_idx', None)

            for idx in range(3):
                sphere = pv.Sphere(radius=0.18, center=self.global_control_pts[idx])
                
                # CORRECTION: Control purely via index! 
                # If the current loop index matches the selected index,
                # sphere is drawn in bright yellow, otherwise in distinct pink/magenta.
                if active_idx is not None and idx == active_idx:
                    color = "#FFBB00"  # Bright yellow for focus
                else:
                    color = "#FF0073"  # Distinct pink/magenta for passive points
                
                # IMPORTANT: leave pickable=True so the mesh picker hits them again on the next click!
                self.plotter.add_mesh(sphere, color=color, name=f"control_point_{idx}", pickable=True, reset_camera=reset)
                
        # Drawing the preview plane remains completely unchanged
        if hasattr(self, 'preview_plane_mesh') and self.preview_plane_mesh is not None:
            self.plotter.add_mesh(self.preview_plane_mesh, color="#FF0073", opacity=0.4, name="preview_plane_mesh", reset_camera=reset)

        if 'saved_cpos' in locals() and saved_cpos is not None:
            try: 
                # Here we override any drift calculated by VTK
                self.plotter.camera_position = saved_cpos     
            except:
                pass    
            # Prevents VTK from jittering the clipping plane on the subsequent render
            self.plotter.camera.reset_clipping_range()

        plotter.render()

        formula, mult = self.gen_formula(data.atom_types[self.id])
        self.mult.setValue(mult)
        self.formula_label.setText(formula)

    def gen_formula(self, types):
        # 3. Determine frequencies using the NumPy approach (method 3)
        atom_num, quant = np.unique(types, return_counts=True)
        # 4. Translate into chemical symbols
        chem_comp = {}
        for a_n, q in zip(atom_num, quant):
            symbol = Z_TO_SYMBOL.get(a_n, f"Unknown({a_n})")
            chem_comp[symbol] = q
        # 5. Sort according to the Hill system (C first, then H, then the rest alphabetically)
        sorted_symbole = sorted(
            chem_comp.keys(),
            key=lambda x: (0 if x == "C" else 1 if x == "H" else 2, x)
        )
        # 6. Build the molecular formula as text
        formula = ""
        for sym in sorted_symbole:
            numbers = chem_comp[sym]
            # In chemistry, the "1" is not written for single atoms (e.g. H2O, not H2O1)
            if numbers > 1:
                formula += f"{sym}{numbers}"
            else:
                formula += sym
        # calculate Mult
        charge = self.charge.value()
        n_el = 0
        for a_n, q in zip(atom_num, quant):
            if int(a_n) > 0: n_el += int(a_n) * int(q) 
        n_el += charge
        if formula == "O2":
            mult = 3
        else:
            if n_el % 2 == 0:
                mult = 1
            else:
                mult = 2

        return formula, mult

#### Move and Rotate
    def _get_current_angle(self, points):
        # calculates bond angle for 3 pink atoms
        idx_R0, idx_R1, idx_R2 = self.rosa_highlight_ids[:3]
        v1 = points[idx_R0] - points[idx_R1]
        v2 = points[idx_R2] - points[idx_R1]
        norm_v1, norm_v2 = np.linalg.norm(v1), np.linalg.norm(v2)
        if norm_v1 < 0.001 or norm_v2 < 0.001:
            return 0.0
        dot_val = np.clip(np.dot(v1 / norm_v1, v2 / norm_v2), -1.0, 1.0)
        return np.degrees(np.arccos(dot_val))

    def _get_current_dihedral_4(self, points):
        # calculates dihedral angle with 4 pink atoms
        idx_R0, idx_R1, idx_R2, idx_R3 = self.rosa_highlight_ids[:4]
        b1 = points[idx_R1] - points[idx_R0]
        b2 = points[idx_R2] - points[idx_R1]
        b3 = points[idx_R3] - points[idx_R2]
        
        n1 = np.cross(b1, b2)
        n2 = np.cross(b2, b3)
        n1_len, n2_len = np.linalg.norm(n1), np.linalg.norm(n2)
        if n1_len > 0.001 and n2_len > 0.001:
            n1 /= n1_len
            n2 /= n2_len
            m1 = np.cross(n1, b2 / np.linalg.norm(b2))
            return np.degrees(np.arctan2(np.dot(m1, n2), np.dot(n1, n2)))
        return 0.0

    def _get_current_dihedral_2(self, points):
        # calculates dihedral angle between two pink atoms (including nearest neighbor search )
        idx_A = self.rosa_highlight_ids[0]
        idx_B = self.rosa_highlight_ids[1]
        pos_A = points[idx_A]
        
        idx_ref_A = None
        min_d = np.inf
        for i, coord in enumerate(points):
            if i in (idx_A, idx_B) or i in self.highlight_ids: 
                continue
            d = np.linalg.norm(coord - pos_A)
            if d < min_d and d < 2.2:
                min_d = d
                idx_ref_A = i
                
        idx_ref_B = self.highlight_ids[0] if len(self.highlight_ids) > 0 else None
        
        if idx_ref_A is not None and idx_ref_B is not None:
            p1, p2, p3, p4 = points[idx_ref_A], pos_A, points[idx_B], points[idx_ref_B]
            b1, b2, b3 = p2 - p1, p3 - p2, p4 - p3
            n1 = np.cross(b1, b2)
            n2 = np.cross(b2, b3)
            if np.linalg.norm(n1) > 0.001 and np.linalg.norm(n2) > 0.001:
                n1 /= np.linalg.norm(n1)
                n2 /= np.linalg.norm(n2)
                m1 = np.cross(n1, b2 / np.linalg.norm(b2))
                return np.degrees(np.arctan2(np.dot(m1, n2), np.dot(n1, n2))), True
        return 0.0, False

    def keyPressEvent(self, event):
        # If no atoms are selected, a transformation makes no sense
        if not self.highlight_ids and getattr(self, 'active_control_point_idx', None) is None:
            super().keyPressEvent(event)
            return
        if self.highlight_ids and getattr(self, 'active_control_point_idx', None) is None:
            #self.check_temp_key()
            pass
        #self.check_temp_key()
        key = event.key()
        key_text = event.text().lower() # Get the raw letter in lowercase

        if key == QtCore.Qt.Key_T or key_text == 't':
            # Safety check: we definitely need yellow atoms (the movable fragment)
            # and at least 2 pink atoms (the axis)
            if not self.highlight_ids or len(self.rosa_highlight_ids) < 1:
                self.lineEdit.setText("❌ Error: Please select a fragment (yellow) and at least 1 axis atom (pink)!")
                return

            self.transform_mode = 'T'
            self.axis_lock = None
            self.initial_points = np.copy(self.data_.atom_points[self.id])
            self.mouse_start_pos = None

            self.lineEdit_2.setVisible(True)
            self.geo_label.setVisible(True)
            # Fokus auf das Textfeld lenken
            self.lineEdit_2.setFocus()
            # Optional: Den aktuellen Text direkt markieren, damit man ihn sofort überschreiben kann
            self.lineEdit_2.selectAll() 

            num_rosa = len(self.rosa_highlight_ids)
            current_pts = self.data_.atom_points[self.id]

            if num_rosa == 1:
                self.lineEdit.setText("ℹ️ Translation Mode: 1 pink atom -> move along bond or Enter value directly below")
                frag_center = current_pts[self.highlight_ids].mean(axis=0)
                anker_point = current_pts[self.rosa_highlight_ids]
                dist = np.linalg.norm(frag_center - anker_point)
                self.geo_label.setText("distance [Å]")  # Fix: .setText() genutzt
                self.lineEdit_2.setText(f"{dist:.4f}")

            elif num_rosa == 2:
                self.lineEdit.setText("Torsion Mode: 2 pink atoms -> rotation about bond axis active.")
                val, success = self._get_current_dihedral_2(current_pts)
                self.geo_label.setText("dihedral [°]")
                self.lineEdit_2.setText(f"{val:.2f}" if success else "0.00")

            elif num_rosa == 3:
                self.lineEdit.setText("Angle Mode: 3 pink atoms -> bond angle adjustment active.")
                val = self._get_current_angle(current_pts)
                self.geo_label.setText("angle [°]")
                self.lineEdit_2.setText(f"{val:.2f}")

            elif num_rosa >= 4:
                self.lineEdit.setText(f"ℹ️ Dihedral Mode: {num_rosa} pink atoms -> dihedral plane rotation active.")
                val = self._get_current_dihedral_4(current_pts)
                self.geo_label.setText("dihedral [°]")
                self.lineEdit_2.setText(f"{val:.2f}")

        # 1. Activate the mode (now completely safe against ghost triggers)
        if key == QtCore.Qt.Key_M or key_text == 'm':
            self.transform_mode = 'M'
            self.axis_lock = None
            self.initial_points = np.copy(self.data_.atom_points[self.id])
            self.mouse_start_pos = None
            self.lineEdit.setText("ℹ️ Grab Mode active (Mouse). Drag to move. Enter to apply.")

        if key == QtCore.Qt.Key_C or key_text == 'c':
            # Safety check: did the user actually select a sphere?
            if getattr(self, 'active_control_point_idx', None) is not None:
                self.transform_mode = 'C'
                self.axis_lock = None
                self.initial_points = np.copy(self.global_control_pts)
                self.mouse_start_pos = None
                self.lineEdit.setText("ℹ️ Control Point 'C' Mode active")
                self._redraw_and_render(self.data_, reset=False, clear=True)
                #return #

        
        # 2. Toggle axis lock (only if a mode is active)
        elif self.transform_mode in ['M','T', 'C']:
            if key == QtCore.Qt.Key_X:
                self.axis_lock = 'X'
                self.lineEdit.setText(f"ℹ️ {self.transform_mode} Mode: Locked to X-Axis")
            elif key == QtCore.Qt.Key_Y:
                self.axis_lock = 'Y'
                self.lineEdit.setText(f"ℹ️ {self.transform_mode} Mode: Locked to Y-Axis")
            elif key == QtCore.Qt.Key_Z:
                self.axis_lock = 'Z'
                self.lineEdit.setText(f"ℹ️ {self.transform_mode} Mode: Locked to Z-Axis")
                
            # Confirm with Enter / Space (apply the transformation)
            elif key in [QtCore.Qt.Key_Return, QtCore.Qt.Key_Enter, QtCore.Qt.Key_Space]:
                
                # === SPECIAL CASE: PLANE MODE ON ENTER ===
                if self.transform_mode == 'C':
                    self.transform_mode = None
                    self.axis_lock = None
                    self.mouse_start_pos = None
                    self.initial_points = None
                    
                    # Release the selection sphere visually again (from yellow back to pink)
                    self.active_control_point_idx = None 
                    
                    # Refresh the grid and points in the plotter (WITHOUT camera reset!)
                    self._redraw_and_render(self.data_, reset=False)
                    self.lineEdit.setText("ℹ️ Plane orientation frozen. Ready for Bq generation.")
                
                else:
                    # YOUR EXISTING MOLECULE CODE ON ENTER
                    self.transform_mode = None
                    self.axis_lock = None
                    self.mouse_start_pos = None
                    self.initial_points = None
                    self.highlight_ids = [] 
                    self.rosa_highlight_ids = []

                    self.plotter.clear_actors()
                    self.dataset_dict[self.data_.name] = self.data_
                    self._redraw_and_render(self.data_, reset=False)
                    self.plotter.reset_camera()
                    self.plotter.render()
                    self.lineEdit.setText("✅ Transformation applied successfully. Select next atom.")

                    self.lineEdit_2.setVisible(False)
                    self.geo_label.setVisible(False)
                    
            # Cancel with Escape (reset to the starting coordinates)
            elif key == QtCore.Qt.Key_Escape:
                
                # === SPECIAL CASE: PLANE MODE ON ESCAPE ===
                if self.transform_mode == 'C':
                    # If we copied the points completely into initial_points when activating,
                    # we restore the state before the last mouse drag here
                    if self.initial_points is not None:
                        self.global_control_pts = np.copy(self.initial_points)
                    
                    self.transform_mode = None
                    self.axis_lock = None
                    self.mouse_start_pos = None
                    self.initial_points = None
                    self.active_control_point_idx = None # Clear the selection
                    
                    self.lineEdit.setText("ℹ️ Plane editing canceled.")
                    # Redraw the structure without recentering the camera
                    self._redraw_and_render(self.data_, reset=False)
                
                else:
                    # YOUR EXISTING MOLECULE CODE ON ESCAPE
                    if self.initial_points is not None:
                        self.data_.atom_points[self.id] = np.copy(self.initial_points)
                    
                    self.transform_mode = None
                    self.axis_lock = None
                    self.mouse_start_pos = None
                    self.initial_points = None
                    self.highlight_ids = []
                    self.rosa_highlight_ids = []

                    self.plotter.clear_actors()
                    self._redraw_and_render(self.data_, reset=True)
                    self.plotter.reset_camera()
                    self.plotter.render()
                    self.lineEdit.setText("ℹ️ Transformation canceled.")

                    self.lineEdit_2.setVisible(False)
                    self.geo_label.setVisible(False)

        else:
            # Pass all other keys through to Qt
            super().keyPressEvent(event)

    def _on_mouse_move(self, interactor, event):

        if self.transform_mode is None:
            return
            
        # If we are not in plane mode, atoms must be selected
        if self.transform_mode != 'C' and not self.highlight_ids:
            return

        x_mouse, y_mouse = interactor.GetEventPosition()
        
        # freeze camera
        interactor.SetLastEventPosition(x_mouse, y_mouse)
        
        # Due to our reset above, mouse_start_pos is guaranteed to be None on the first click!
        if self.mouse_start_pos is None:
            self.mouse_start_pos = (x_mouse, y_mouse)
            return

        # Only from the SECOND frame onward do we compute the real delta (always cleanly from 0)
        dx_pixel = x_mouse - self.mouse_start_pos[0]
        dy_pixel = y_mouse - self.mouse_start_pos[1]

        # =====================================================================
        # SEPARATE MOUSE LOGIC: CONTROL POINT MOVEMENT ALONG THE BOX WALLS
        # =====================================================================
        idx = getattr(self, 'active_control_point_idx', None)
        
        if idx is not None and self.transform_mode == 'C':
            # =====================================================================
            # NEU: KAMERA-VEKTOREN-MATHEMATIK NACH GANZ OBEN ZIEHEN!
            # =====================================================================
            # (Here we calculate dx_pixel and dy_pixel using your proven method)
            camera = self.plotter.camera
            direction = np.array(camera.focal_point) - np.array(camera.position)
            direction_norm = direction / np.linalg.norm(direction)
            view_up = np.array(camera.up)
            view_right = np.cross(direction_norm, view_up)
            view_right /= np.linalg.norm(view_right)

            # The vector is now available from the first moment for ALL modes!
            move_vector = (dx_pixel * view_right * 0.015) + (dy_pixel * view_up * 0.015)

            # 1. Retrieve the OBB parameters of the rigid molecule box from memory
            padding = self.nics_padding.value()
            box_a, box_b, box_c, transform_matrix, eigenvectors, box_center = cuboid(self.data_.atom_points[self.id], padding)
            
            self.current_obb_params = (box_a, box_b, box_c, transform_matrix, box_center)
            
            # Richtungsvektoren der molekularen Hauptachsen (Eigenvektoren) auslesen
            axis_x = eigenvectors[:, 0]
            axis_y = eigenvectors[:, 1]
            axis_z = eigenvectors[:, 2]

            # 2. CORRECTION: We always copy the state freshly from the untouched starting point!
            # This completely prevents the points from drifting away exponentially.
            updated_control_pts = np.copy(self.initial_points)

            # 3. Local axis lock along the inertial axes vs. free camera dragging
            if self.axis_lock == 'X':
                updated_control_pts[idx] += axis_x * (dx_pixel * 0.015)
            elif self.axis_lock == 'Y':
                updated_control_pts[idx] += axis_y * (dy_pixel * 0.015)
            elif self.axis_lock == 'Z':
                updated_control_pts[idx] += axis_z * (dy_pixel * 0.015)
            else:
                # Freies Ziehen basierend auf deiner Kamera-Perspektive
                updated_control_pts[idx] += move_vector

            # 4. CONSTRAINTS: Reproject into the local OBB system to constrain the walls
            inv_transform = np.linalg.inv(transform_matrix)
            glob_pt_hom = np.append(updated_control_pts[idx], 1.0)
            loc_pt = (glob_pt_hom @ inv_transform.T)[:3]
            
            # 5. Store values in the local memory
            self.local_control_pts[idx] = loc_pt
            
            # Update the global position in permanent storage
            # We update ONLY the active point; the other two remain at the initial_points state
            self.global_control_pts = np.copy(updated_control_pts)
            loc_pt_hom = np.append(loc_pt, 1.0)
            self.global_control_pts[idx] = (loc_pt_hom @ transform_matrix.T)[:3]

            # =====================================================================
            # 6. RECALCULATE THE LIVE INTEGRAL GRID IN THE 2D SYSTEM (your projection)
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
            
            # Override the visual preview mesh in memory
            self.preview_plane_mesh = pv.StructuredGrid(grid_x, grid_y, grid_z)
            
            # 7. PUSH THE REDRAW
            self._redraw_and_render(self.data_, clear=False, reset=False)
            return # REQUIRED: prevents the subsequent molecule-move block from firing!

        # =================================================================
        # === NEW MODE 'T': GEOMETRIC AXIS AND DIHEDRAL TORSION ===
        # =================================================================
        if self.transform_mode == 'T':
            self.check_temp_key()
            num_rosa = len(self.rosa_highlight_ids)
            updated_points = np.copy(self.initial_points)

            d_pixel = dx_pixel - dy_pixel # combines x and y movement!   
            # -------------------------------------------------------------
            # CASE A0: 1 pink atom -> translation along the bond axis
            # -------------------------------------------------------------
            if num_rosa == 1:
                frag_idx = self.highlight_ids
                frag_points = np.array([self.initial_points[idx] for idx in frag_idx])
                frag_center = frag_points.mean(axis=0)

                anker_point = self.initial_points[self.rosa_highlight_ids[0]]

                axis_vector = frag_center - anker_point
                move_vector = axis_vector * d_pixel * 0.01 # process mouse movement

                updated_points[self.highlight_ids] = self.initial_points[self.highlight_ids] - move_vector

                # calculate Live-Feedback 
                updated_frag_center = updated_points[self.highlight_ids].mean(axis=0)
                dist = np.linalg.norm(updated_frag_center - anker_point)
                
                self.geo_label.setText("distance [Å]")
                self.lineEdit_2.setText(f"{dist:.4f}")

            # -------------------------------------------------------------
            # CASE A: 2 pink atoms -> rotation about the free bond axis
            # -------------------------------------------------------------
            elif num_rosa == 2:
                theta = d_pixel * 0.01  # process mouse movement
                
                idx_A = self.rosa_highlight_ids[0]
                idx_B = self.rosa_highlight_ids[1]
                pos_A = self.initial_points[idx_A]
                pos_B = self.initial_points[idx_B]
                
                axis_vector = pos_B - pos_A
                norm_v = np.linalg.norm(axis_vector)
                if norm_v < 0.001: return
                u = axis_vector / norm_v
                
                ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
                R = np.eye(3) + np.sin(theta) * ux + (1.0 - np.cos(theta)) * np.dot(ux, ux)
                
                local_coords = self.initial_points[self.highlight_ids] - pos_A
                updated_points[self.highlight_ids] = np.dot(local_coords, R.T) + pos_A
                
                # use AUX procedure to calculate new values
                dihedral_deg, success = self._get_current_dihedral_2(updated_points)
                if success:
                    self.geo_label.setText("dihedral twist[°]")
                    self.lineEdit_2.setText(f"{dihedral_deg:.2f}")
                else:
                    self.geo_label.setText("dihedral twist [°]")
                    self.lineEdit_2.setText(f"{np.degrees(theta):.2f}")

            # -------------------------------------------------------------
            # CASE B: 3 pink atoms -> bond angle
            # -------------------------------------------------------------
            elif num_rosa == 3:
                theta = d_pixel * 0.01   # mouse movement
                
                idx_R0 = self.rosa_highlight_ids[0]
                idx_R1 = self.rosa_highlight_ids[1]  # Vertex
                idx_R2 = self.rosa_highlight_ids[2]
                
                v1 = self.initial_points[idx_R0] - self.initial_points[idx_R1]
                v2 = self.initial_points[idx_R2] - self.initial_points[idx_R1]
                
                plane_normal = np.cross(v1, v2)
                norm_v = np.linalg.norm(plane_normal)
                if norm_v < 0.001: return
                u = plane_normal / norm_v
                
                ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
                R = np.eye(3) + np.sin(theta) * ux + (1.0 - np.cos(theta)) * np.dot(ux, ux)
                
                local_coords = self.initial_points[self.highlight_ids] - self.initial_points[idx_R1]
                updated_points[self.highlight_ids] = np.dot(local_coords, R.T) + self.initial_points[idx_R1]
                
                # use AUX procedure
                angle_deg = self._get_current_angle(updated_points)
                self.geo_label.setText("new angle [°]:")
                self.lineEdit_2.setText(f"{angle_deg:.2f}")

            # -------------------------------------------------------------
            # CASE C: >= 4 pink atoms -> dihedral 
            # -------------------------------------------------------------
            elif num_rosa >= 4:
                theta = d_pixel * 0.01  # mouse movement
                
                idx_R1 = self.rosa_highlight_ids[1]
                idx_R2 = self.rosa_highlight_ids[2]
                pos_R1 = self.initial_points[idx_R1]
                pos_R2 = self.initial_points[idx_R2]
                
                axis_vector = pos_R2 - pos_R1
                norm_v = np.linalg.norm(axis_vector)
                if norm_v < 0.001: return
                u = axis_vector / norm_v
                
                ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
                R = np.eye(3) + np.sin(theta) * ux + (1.0 - np.cos(theta)) * np.dot(ux, ux)
                
                local_coords = self.initial_points[self.highlight_ids] - pos_R1
                updated_points[self.highlight_ids] = np.dot(local_coords, R.T) + pos_R1
                
                # use AUX procedures
                dihedral_deg = self._get_current_dihedral_4(updated_points)
                self.geo_label.setText("new dihedral [°]:")
                self.lineEdit_2.setText(f"{dihedral_deg:.2f}")

            # ---- Save Data and Render ----
            self.data_.atom_points[self.id] = updated_points
            self.dataset_dict[self.data_.name].atom_points[self.id] = self.data_.atom_points[self.id]
            self._redraw_and_render(self.data_, reset=False)

        else:
            self.check_temp_key()
            # 
            camera = self.plotter.camera
            direction = np.array(camera.focal_point) - np.array(camera.position)
            direction_norm = direction / np.linalg.norm(direction)
            view_up = np.array(camera.up)
            view_right = np.cross(direction_norm, view_up)
            view_right /= np.linalg.norm(view_right)

            move_vector = (dx_pixel * view_right * 0.015) + (dy_pixel * view_up * 0.015)

            updated_points = np.copy(self.initial_points)

            # Calculate the translation
            if self.transform_mode == 'M':
                if self.axis_lock == 'X': updated_points[self.highlight_ids, 0] += dx_pixel * 0.015
                elif self.axis_lock == 'Y': updated_points[self.highlight_ids, 1] += dy_pixel * 0.015
                elif self.axis_lock == 'Z': updated_points[self.highlight_ids, 2] += dy_pixel * 0.015
                else:
                    updated_points[self.highlight_ids] += move_vector
        
            # WRITE DIRECTLY TO MEMORY
            self.data_.atom_points[self.id] = updated_points
            self.dataset_dict[self.data_.name].atom_points[self.id] = self.data_.atom_points[self.id]
             
            # Redraw the entire molecule smoothly using your original function
            self._redraw_and_render(self.data_, reset=False)

    def lineEdit_2_changed(self):
        if self.transform_mode != 'T':
            return
        
        try:
            target_val = float(self.lineEdit_2.text().replace(',', '.'))
        except ValueError:
            return

        num_rosa = len(self.rosa_highlight_ids)
        current_points = self.data_.atom_points[self.id]
        updated_points = np.copy(current_points)
        
        # Flag - instant sync with mouse, overwrites initial_points; undermines 'ESC'
        sync_initial_points = True

        # -------------------------------------------------------------
        # CASE 1: Distance / Translation
        # -------------------------------------------------------------
        if num_rosa == 1:
            frag_idx = self.highlight_ids
            frag_center = current_points[frag_idx].mean(axis=0)
            anker_point = current_points[self.rosa_highlight_ids]
            
            axis_vector = frag_center - anker_point
            current_dist = np.linalg.norm(axis_vector)
            if current_dist < 0.001: return
            
            direction = axis_vector / current_dist
            move_vector = direction * (target_val - current_dist)
            
            updated_points[frag_idx] = current_points[frag_idx] + move_vector
            
            # 
            sync_initial_points = False

        # -------------------------------------------------------------
        # CASE 2: Torsion (2 pink)
        # -------------------------------------------------------------
        elif num_rosa == 2:
            idx_A, idx_B = self.rosa_highlight_ids[0], self.rosa_highlight_ids[1]
            u = (current_points[idx_B] - current_points[idx_A])
            norm_v = np.linalg.norm(u)
            if norm_v < 0.001: return
            u /= norm_v
            
            current_dihedral, success = self._get_current_dihedral_2(current_points)
            theta = np.radians((target_val - current_dihedral + 180) % 360 - 180) if success else np.radians(target_val)
            
            ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
            R = np.eye(3) + np.sin(theta) * ux + (1.0 - np.cos(theta)) * np.dot(ux, ux)
            
            updated_points[self.highlight_ids] = np.dot(current_points[self.highlight_ids] - current_points[idx_A], R.T) + current_points[idx_A]
            sync_initial_points = False
        # -------------------------------------------------------------
        # CASE 3: Angle (3 pink)
        # -------------------------------------------------------------
        elif num_rosa == 3:
            idx_R0, idx_R1, idx_R2 = self.rosa_highlight_ids[:3]
            v1 = current_points[idx_R0] - current_points[idx_R1]
            v2 = current_points[idx_R2] - current_points[idx_R1]
            
            plane_normal = np.cross(v1, v2)
            norm_v = np.linalg.norm(plane_normal)
            if norm_v < 0.001: return
            u = plane_normal / norm_v
            
            current_angle = self._get_current_angle(current_points)
            theta = np.radians(target_val - current_angle)
            
            ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
            R = np.eye(3) + np.sin(theta) * ux + (1.0 - np.cos(theta)) * np.dot(ux, ux)
            
            updated_points[self.highlight_ids] = np.dot(current_points[self.highlight_ids] - current_points[idx_R1], R.T) + current_points[idx_R1]
            sync_initial_points = False
        # -------------------------------------------------------------
        # CASE 4: Dihedral (>= 4 pink)
        # -------------------------------------------------------------
        elif num_rosa >= 4:
            idx_R1, idx_R2 = self.rosa_highlight_ids[1], self.rosa_highlight_ids[2]
            u = (current_points[idx_R2] - current_points[idx_R1])
            norm_v = np.linalg.norm(u)
            if norm_v < 0.001: return
            u /= norm_v
            
            current_dihedral = self._get_current_dihedral_4(current_points)
            theta = np.radians((target_val - current_dihedral + 180) % 360 - 180)
            
            ux = np.array([[0.0, -u[2], u[1]], [u[2], 0.0, -u[0]], [-u[1], u[0], 0.0]])
            R = np.eye(3) + np.sin(theta) * ux + (1.0 - np.cos(theta)) * np.dot(ux, ux)
            
            updated_points[self.highlight_ids] = np.dot(current_points[self.highlight_ids] - current_points[idx_R1], R.T) + current_points[idx_R1]

            sync_initial_points = False

        # ---- Save Data and Render ----
        self.data_.atom_points[self.id] = updated_points
        self.dataset_dict[self.data_.name].atom_points[self.id] = updated_points
        
        # optional syn
        if sync_initial_points:
            self.initial_points = np.copy(updated_points)
            
        self._redraw_and_render(self.data_, reset=False)

# ---- DRAW MO or ESP, Spin -----
    def draw_mo_cube(self):
        self.input_v_min.setEnabled(False) # relevant only for esp grid
        self.input_v_max.setEnabled(False)
        self.input_v_min.setText("")
        self.input_v_max.setText("")

        if self.data_.type in {"mo_cube", "dens_cube", "gpaw_band_cube", "gpaw_dens_cube"}:
            self.orb_mesh = []
            self.plotter.clear_actors()
            # plot molecule structure
            visual_objects = draw_mol(self.data_.atom_points[self.id], 
                                      self.data_.atom_types[self.id], is_gpaw=self.data_.is_gpaw)
            for mesh, args in visual_objects:
                    self.plotter.add_mesh(mesh, smooth_shading=True, **args)
            # plot density
            self.mesh_args={
                    "opacity":self.opacity, 
                    "pbr":True,            # activate PBR 
                    #"metallic":0.5,        # Metallic
                    "roughness":0.3,       # Gloss-factor
                    "smooth_shading":True
                    }
            mesh_args = self.mesh_args
            if self.data_.type in {"dens_cube", "gpaw_dens_cube"}:
                iso = self.iso_value_m
            elif self.data_.type in {"mo_cube", "gpaw_band_cube"}:
                iso = self.iso_value
            visual_objects_raw, self.grid = draw_orb(grid=self.data_.grid, iso=iso)

            # Check: Is it a single object or a MultiBlock
            if isinstance(visual_objects_raw, pv.MultiBlock):
                visual_objects = [visual_objects_raw[i] for i in range(visual_objects_raw.n_blocks)]
            elif hasattr(visual_objects_raw, "n_points"):
                # Single grid (Unstructured/Structured/ImageData)
                # Manually wrapping in a list to enable len() and iteration.
                visual_objects = [visual_objects_raw]
            else:
                visual_objects = list(visual_objects_raw)

            for i in range(len(visual_objects)):
                mesh = visual_objects[i]
                if mesh.n_points == 0:
                    continue 
                # first mesh is positive orbital lobe
                current_color = self.color_pos if i == 0 else self.color_neg
                args.pop('color', None)
                actor = self.plotter.add_mesh(mesh, color=current_color, **mesh_args, **args)
                actor._is_orbital = True
                actor._orbital_index = i 
                self.orb_mesh.append(mesh)
        else:
            QMessageBox.information(self, "Plot", f"selected data type:'{self.data_.type}' is not allowed for MO/Dens Cube Plot ")
    
    def draw_esp_cube(self):

        if not hasattr(self, 'data_') or self.data_ is None or self.current_mode != 'combined_esp':
            QMessageBox.information(self, "Error", f"Error, please select one DENS and one ESP cube")
            return
            
        self.plotter.clear_actors()
        
        # Plot molecule structure cleanly using the master data object
        visual_objects = draw_mol(self.data_.atom_points[0], self.data_.atom_types[0], is_gpaw=self.data_.is_gpaw)
        for mesh, args in visual_objects:
            self.plotter.add_mesh(mesh, smooth_shading=True, **args)
        
        # Branch using 'is_gpaw' flag carried inside self.data_
        if self.data_.is_gpaw:
            esp_mesh, vmin, vmax, active_scalar = draw_esp_gpaw(
                dens_grid=self.data_.grid, esp_grid=self.data_.esp_link.grid, iso_val=self.iso_value_m
            )
        else:
            esp_mesh, vmin, vmax, active_scalar = draw_esp(
                grid_dens=self.data_.grid, grid_esp=self.data_.esp_link.grid, iso_val=self.iso_value_m
            )
        
        mesh_args = self.prep_esp(vmin, vmax, esp_mesh, active_scalar)
        
        # Prevent PyVista from auto-generating its own messy scalar bar
        mesh_args['show_scalar_bar'] = False
        self.mesh_args = mesh_args  # Cache the arguments for your redraw pipeline
        
        self.ESP_mesh = self.plotter.add_mesh(**mesh_args)
        
        # Freshly mount the user-controlled scalar bar
        if hasattr(self.plotter, 'scalar_bars') and len(self.plotter.scalar_bars) > 0:
            self.plotter.remove_scalar_bar()
        if self.check_scalar_bar.isChecked():
            self.plotter.add_scalar_bar(mapper=self.ESP_mesh.mapper, **self.sargs)

    def draw_mo_molden(self):
        self.plotter.clear_actors()
        self.orb_mesh = []
        if self.data_.type in {"molden", "fchk"}:
            # draw molecule structure
            visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id])
            for mesh, args in visual_objects:
                    self.plotter.add_mesh(mesh, smooth_shading=True, **args)
            # plot mo
            tab = self.mo_tab.currentIndex()
            index = self.mo_views[tab].currentIndex()
            if index.isValid():
                orbital_index = index.row()
            else:  # nothing selected
                is_unrestricted = isinstance(self.data_.mo_occ,(list, tuple))
                if is_unrestricted:  # UKS/UHF
                    current_occ = self.data_.mo_occ[tab]
                    orbital_index = max([i for i, occ in enumerate(current_occ) if occ > 0.5], default=0)
                else: # closed shell
                    orbital_index = int(sum(self.data_.mo_occ)/2)-1 #select HOMO
                new_model_index = self.mo_views[tab].model().index(orbital_index, 0)
                self.mo_views[tab].setCurrentIndex(new_model_index)
            self.mesh_args={
                    "opacity":self.opacity, 
                    "pbr":True,            # activate PBR 
                    #"metallic":0.5,        # Metallic
                    "roughness":0.3,       # Gloss-factor
                    "smooth_shading":True
                }
            mesh_args = self.mesh_args
            visual_objects_raw, self.grid = draw_orb_molden(self.data_, orbital_index=orbital_index, 
                    spin_idx=tab, iso_level=self.iso_value, nx=self.nx, ny=self.ny, nz=self.nz, padding=self.padding)  

            if hasattr(visual_objects_raw, "n_blocks"):
            # It is a MultiBlock -> convert to a list of meshes.
                visual_objects = [visual_objects_raw[i] for i in range(visual_objects_raw.n_blocks)]
            else:
            # It is already a list or another iterable
                visual_objects = list(visual_objects_raw)

            for i, item in enumerate(visual_objects):
                # If draw_orb_molden returns a tuple (mesh, args):
                if isinstance(item, tuple):
                    mesh, args = item
                else:
                    # If it is the mesh itself:
                    mesh = item
                    args = {}
                # first mesh is positive orbital lobe
                current_color = self.color_pos if i == 0 else self.color_neg
                clean_args = args.copy() if args else {}
                clean_args.pop('color', None)
                actor = self.plotter.add_mesh(mesh, 
                                            color=current_color, 
                                            **mesh_args, **clean_args)
                actor._is_orbital = True
                actor._orbital_index = i 
                self.orb_mesh.append(mesh)
                self.current_mode = "orbital"
            self.plotter.render()
        else:
            QMessageBox.information(self, "Plot", f"selected data type:'{self.data_.type}' is not allowed for MO Plot ")

    def draw_dens_molden(self):
        self.plotter.clear_actors()
        self.orb_mesh = []
        if self.data_.type in {"molden", "fchk"}:
            # draw molecule structure
            visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id])
            for mesh, args in visual_objects:
                    self.plotter.add_mesh(mesh, smooth_shading=True, **args)
            # plot dens
            self.mesh_args={
                "opacity":self.opacity, 
                "pbr":True,            # activate PBR
                #"metallic":0.5,        # metallic
                "roughness":0.3,       # gloss-factor
                "smooth_shading":True
                }
            mesh_args = self.mesh_args
            visual_objects_raw, self.grid = draw_dens(self.data_, iso_val=self.iso_value_m, 
                            nx=self.nx, ny=self.ny, nz=self.nz, padding=self.padding)
            if hasattr(visual_objects_raw, "n_blocks"):
            # if multiblock, convert to list of meshes
                visual_objects = [visual_objects_raw[i] for i in range(visual_objects_raw.n_blocks)]
            else:
            # if it is already a list or another iterable
                visual_objects = list(visual_objects_raw)

            for i, item in enumerate(visual_objects):
                # in case draw_dens returns a tuple (mesh, args):
                if isinstance(item, tuple):
                    mesh, args = item
                else:
                    # in case it is the mesh itself:
                    mesh = item
                    args = {}
                # first mesh is positive orbital lobe
                current_color = self.color_pos if i == 0 else self.color_neg
                clean_args = args.copy() if args else {}
                clean_args.pop('color', None)
                actor = self.plotter.add_mesh(mesh, 
                                            color=current_color, 
                                            **mesh_args, **clean_args)
                actor._is_orbital = True
                actor._orbital_index = i 
                self.orb_mesh.append(mesh)
                self.current_mode = "orbital"
            self.plotter.render()
        else:
            QMessageBox.information(self, "Plot", f"selected data type:'{self.data_.type}' is not allowed for Dens Plot ")

    def draw_esp_molden(self):
        self.plotter.clear_actors()
        self.orb_mesh = []

        if self.data_.type == 'molden':
            self.current_mode = "esp"
            # draw molecule structure
            visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id])
            for mesh, args in visual_objects:
                    self.plotter.add_mesh(mesh, smooth_shading=True, **args)
            
            grid_dict = getattr(self.data_, 'grid_dict', None)
            esp_link = getattr(self.data_, 'esp_link', None)
            _is_grid_unchanged = False

            if isinstance(grid_dict, dict):
                if (self.nx == grid_dict.get('nx') and 
                    self.ny == grid_dict.get('ny') and 
                    self.nz == grid_dict.get('nz') and 
                    self.padding == grid_dict.get('padding') and
                    self.iso_value_m == grid_dict.get('iso_value_m')):
                    _is_grid_unchanged = True

            if esp_link is not None and _is_grid_unchanged:
                surf = pv.PolyData(esp_link["vertices"], esp_link["faces"])
                surf.point_data["ESP"] = esp_link["scalars"]
                v_min = float(np.min(esp_link["scalars"]))
                v_max = float(np.max(esp_link["scalars"]))
                self.mesh_args = self.prep_esp(v_min, v_max, surf, "ESP")
                self.ESP_mesh = self.plotter.add_mesh(**self.mesh_args)
                self.lineEdit.setText(f"✅ ESP Surface successfully loaded from cache for {self.data_.name}")
            else:
                self.progressBar.setVisible(True)
                self.abort.setVisible(True)
                self.lineEdit.setText(f"ℹ️ ESP Calculation started for {self.data_.name}")
                # 
                mol, dm, surf,_ = prep_esp_molden(self.data_, iso_val=self.iso_value_m, 
                            nx=self.nx, ny=self.ny, nz=self.nz, padding=self.padding)
            
                self.start_time = time.time() 
                self.progressBar.setRange(0,0)

                self.esp_thread = ESPWorkerThread(dm, mol, surf)
                self.esp_thread.finished.connect(self.on_esp_finished)
                self.esp_thread.start(QThread.HighestPriority)
            
        else:
            QMessageBox.information(self, "Plot", f"selected data type:'{self.data_.type}' is not allowed for ESP Plot ")

    def on_esp_finished(self, result_data):
        """This function is called after calculation is finished"""
        try:
            total_esp, surf = result_data
            # Attach result to mesh
            surf.point_data["ESP"] = total_esp
            #v_max = np.max(np.abs(total_esp))
            v_max = np.max(total_esp)
            v_min = np.min(total_esp)

            # Add Mesh to Plotter
            self.mesh_args = self.prep_esp(v_min, v_max, surf, "ESP")
            mesh_args = self.mesh_args
            self.ESP_mesh = self.plotter.add_mesh(**mesh_args)

            # store the ESP data in the data object for future reference
            scalar_name = "ESP"  # 
            packed = {
                "vertices": np.asarray(surf.points, dtype=np.float32),
                "faces": np.asarray(surf.faces, dtype=np.int32)
            }
            if scalar_name and scalar_name in surf.point_data:
                packed["scalars"] = np.asarray(surf.point_data[scalar_name], dtype=np.float32)
                self.data_.esp_link = packed  # Store the ESP data in the data object for future reference
                self.dataset_dict[self.data_.name].esp_link = packed  # Store in the dataset dictionary as well
                grid_dict = {'nx': self.nx, 'ny': self.ny, 'nz': self.nz, 
                             'padding': self.padding, 'iso_value_m': self.iso_value_m}
                self.data_.grid_dict = grid_dict
                self.dataset_dict[self.data_.name].grid_dict = grid_dict

            self.progressBar.setRange(0, 100)
            self.progressBar.setValue(100)
            self.progressBar.setVisible(False)
            self.abort.setVisible(False)
            self.lineEdit.setText(f"✅ ESP Calculation finished after {time.time() - self.start_time:.2f}s")
        except Exception as e:
            self.progressBar.setRange(0, 100)
            self.progressBar.setValue(100)
            self.progressBar.setVisible(False)
            self.abort.setVisible(False)
            self.lineEdit.setText(f"❌ Error during ESP Calculation: {e}")

    def abort_worker(self):  # one abort button for all ThreadWorker: 'esp', 'cube', 'freq'
        """Checks all potential threads and kills the one that is currently running."""
        # 1. Find which thread is currently active
        active_thread = None
        for thread_name in ['esp_thread', 'cube_thread', 'freq_thread']:
            if hasattr(self, thread_name):
                thread_obj = getattr(self, thread_name)
                if thread_obj is not None and thread_obj.isRunning():
                    active_thread = thread_obj
                    break  # Found the running thread, no need to look further

        self.abort_export = True

        # 2. If a running thread was found, forcefully but safely terminate it
        if active_thread is not None:
            # Tell the worker to ignore upcoming result signals
            active_thread.abort()
            
            # Request the thread to stop at the next loop checkpoint
            active_thread.requestInterruption()
            
            # 2. Give the C-backends of NumPy/PySCF a tiny moment (300ms) to hit the checkpoint.
            # If a massive matrix operation takes longer, we just let it bleed out safely 
            # in the background instead of forcing a dangerous C++ crash!
            active_thread.wait(300)

            # Reset the Progress Bar UI smoothly
            self.progressBar.setRange(0, 100)
            self.progressBar.setValue(0)
            self.progressBar.setVisible(False)
            self.abort.setVisible(False)
            self.lineEdit.setText("ℹ️ Action terminated by user")

    def draw_spin_dens(self):
        self.plotter.clear_actors()
        self.orb_mesh = []
        if self.data_.type == 'molden':
            # draw molecule structure
            visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id])
            for mesh, args in visual_objects:
                    self.plotter.add_mesh(mesh, smooth_shading=True, **args)
            # plot 
            self.mesh_args={
                    "opacity":self.opacity, 
                    "pbr":True,            # PBR 
                    #"metallic":0.5,        # Metallic
                    "roughness":0.3,       # Gloss
                    "smooth_shading":True
                }
            mesh_args = self.mesh_args
            visual_objects_raw, self.grid = draw_spin(self.data_, iso_val=self.iso_value,
                                nx=self.nx, ny=self.ny, nz=self.nz, padding=self.padding)  

            if hasattr(visual_objects_raw, "n_blocks"):
            # It is a MultiBlock -> convert to a list of meshes.
                visual_objects = [visual_objects_raw[i] for i in range(visual_objects_raw.n_blocks)]
            else:
            # It is already a list or another iterable.
                visual_objects = list(visual_objects_raw)

            for i, item in enumerate(visual_objects):
                # If draw_orb_molden returns a tuple (mesh, args):
                if isinstance(item, tuple):
                    mesh, args = item
                else:
                    # If it is the mesh itself:
                    mesh = item
                    args = {}
                # first mesh is positive orbital lobe
                current_color = self.color_pos if i == 0 else self.color_neg
                clean_args = args.copy() if args else {}
                clean_args.pop('color', None)
                actor = self.plotter.add_mesh(mesh, 
                                            color=current_color, 
                                            **mesh_args, **clean_args)
                actor._is_orbital = True
                actor._orbital_index = i 
                self.orb_mesh.append(mesh)
            self.current_mode = "spin"
            self.plotter.render()
        else:
            QMessageBox.information(self, "Plot", f"selected data type:'{self.data_.type}' is not allowed for this Plot ")

    def draw_spin_mapped(self):
        self.check_scalar_bar.Checked=False
        self.plotter.clear_actors()

        if self.data_.type == 'molden':
            self.current_mode = "spin-mapped"
            # draw molecule structure
            visual_objects = draw_mol(self.data_.atom_points[self.id], self.data_.atom_types[self.id])
            for mesh, args in visual_objects:
                    self.plotter.add_mesh(mesh, smooth_shading=True, **args)
            # plot esp surface
            surf, v_min, v_max, act_sc = draw_spin_mapped(self.data_, iso_val=self.iso_value_m, 
                        nx=self.nx, ny=self.ny, nz=self.nz, padding=self.padding)

            self.mesh_args = self.prep_esp(v_min, v_max, surf, act_sc, "SpinDens [e/bohr^3]")
            mesh_args = self.mesh_args
            self.ESP_mesh = self.plotter.add_mesh(**mesh_args)
        else:
            QMessageBox.information(self, "Plot", f"selected data type:'{self.data_.type}' is not allowed for this Plot ")

# ---- SAVE IMAGES ------
    def save_image(self):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Save Image", 
                    f'image.png', 
                    "Image (*.png)"
                    )
        if not path:  
            return
        self.plotter.screenshot(path)
        self.lineEdit.setText(f"✅ Image saved to: '{os.path.basename(path)}'")

# ---- EXPORT -----
    def export_povray(self):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export to Povray", 
                    f'povray.inc', 
                    "Include (*.inc)"
                    )
        if not path:  
            return
        raw_name=os.path.splitext(os.path.basename(path))[0]
        # Replace hyphens with underscores (since '-' is interpreted as a minus in POV-Ray!)
        # Additionally, filter out all special characters that are illegal in POV-Ray.
        clean_name = raw_name.replace("-", "_").replace(" ", "_")
        # Safety guard: If the name starts with a number, prepend "x"
        if clean_name[0].isdigit():
            clean_name = f"x{clean_name}"
        object = f"mol_{clean_name}"
        object_colorbar = f"cbar_{clean_name}"

        # Ensures that if self.id is out of bounds for any reason during a file transition,
        # it safely defaults back to the first available structure index (0).
        current_id = self.id if self.id < len(self.data_.atom_points) else 0
        #ignore Bq Points for Bounding Box:
        real_types = self.data_.atom_types[current_id]
        real_points = self.data_.atom_points[current_id]
        if self.hide_bq:
            temp = []
            for i, at_num in enumerate(real_types):
                if at_num == 0: temp.append(i)
            real_points = np.delete(real_points, temp, axis=0)
            real_types = np.delete(real_types, temp, axis=0)

        if self.data_.type == 'nics':
            if self.ESP_mesh is not None:
                _title = self.sargs.get("title", "Standard-Titel")
                export_pov_header_esp(filename=path, object_name=object, trans=0.66, name=object_colorbar)
                export_pov_header_mol(filename=path)
                export_pov_colorbar(filename=path, cmap_name=self.color, 
                    clim=[self.v_min, self.v_max], height=2.0, radius=0.08, 
                    name=object_colorbar, title=_title)
                export_pov_mol(real_points, real_types, filename=path)
                export_pov_esp(self.ESP_mesh, filename=path, object_name=object, 
                    cmap_name=self.color, clim=[self.v_min, self.v_max])
            else:
                # Safe fallback for the molecule only
                export_pov_header_mol_only(filename=path, object_name=object)
                export_pov_header_mol(filename=path)
                export_pov_mol(real_points, real_types, filename=path)
                export_mol_only(filename=path, object_name=object)

        if self.data_.type in  {'xyz' , 'opt' , 'freq' , 'new' , 'new_unsaved'}:
            export_pov_header_mol_only(filename=path, object_name=object)
            export_pov_header_mol(filename=path)
            export_pov_mol(real_points, real_types, filename=path, is_gpaw=self.data_.is_gpaw)
            export_mol_only(filename=path, object_name=object)
        if self.data_.type in {"mo_cube" , "gpaw_band_cube"}:
            # Initialize empty fallbacks to safely capture all states
            mesh1 = pv.PolyData()
            mesh2 = pv.PolyData()
            # Check if the list exists and has elements to prevent IndexError
            if hasattr(self, 'orb_mesh') and isinstance(self.orb_mesh, list):
                if len(self.orb_mesh) > 0 and self.orb_mesh[0] is not None:
                    mesh1 = self.orb_mesh[0]
                if len(self.orb_mesh) > 1 and self.orb_mesh[1] is not None:
                    mesh2 = self.orb_mesh[1]  # FIX: Corrected variable assignment to mesh2
                export_pov_header_mo(filename=path, object_name=object, 
                    trans=0.66, color_pos=self.color_pos, color_neg=self.color_neg)
                export_pov_header_mol(filename=path)
                export_pov_mol(real_points, real_types, filename=path, is_gpaw=self.data_.is_gpaw)
                export_pov_mo(mesh1, mesh2, filename=path, object_name=object)
            else:
                export_pov_header_mol_only(filename=path, object_name=object)
                export_pov_header_mol(filename=path)
                export_pov_mol(real_points, real_types, filename=path, is_gpaw=self.data_.is_gpaw)
                export_mol_only(filename=path, object_name=object)

        if self.data_.type in {"dens_cube" , "gpaw_dens_cube" , "esp_cube" , "gpaw_esp_cube"}:
            # Initialize with empty fallbacks
            mesh1 = pv.PolyData()
            mesh2 = pv.PolyData()  # Density files typically only use one lobe
            # Safe length check for the density mesh array
            if hasattr(self, 'orb_mesh') and isinstance(self.orb_mesh, list) and len(self.orb_mesh) > 0:
                if self.orb_mesh[0] is not None:
                    mesh1 = self.orb_mesh[0]
                export_pov_header_mo(filename=path, object_name=object, 
                    trans=0.66, color_pos=self.color_pos, color_neg=self.color_neg)
                export_pov_header_mol(filename=path)
                export_pov_mol(real_points, real_types, filename=path, is_gpaw=self.data_.is_gpaw)
                export_pov_mo(mesh1, mesh2, filename=path, object_name=object)
            else:
                export_pov_header_mol_only(filename=path, object_name=object)
                export_pov_header_mol(filename=path)
                export_pov_mol(real_points, real_types, filename=path, is_gpaw=self.data_.is_gpaw)
                export_mol_only(filename=path, object_name=object)

        if self.data_.type == "molden":
            if hasattr(self, "current_mode"):
                match self.current_mode:
                    case "esp":
                        # === CLEAN UNION ENFORCEMENT FOR ESP ===
                        # Only write mesh data and colorbars if the surface actually exists.
                        # This completely prevents AttributeErrors on self.v_min / self.v_max!
                        if self.ESP_mesh is not None:
                            export_pov_header_esp(filename=path, object_name=object, trans=0.66, name=object_colorbar)
                            export_pov_header_mol(filename=path)
                            export_pov_colorbar(filename=path, cmap_name=self.color, 
                                clim=[self.v_min, self.v_max], height=2.0, radius=0.08, 
                                name=object_colorbar, title="ESP [a.u.]")
                            export_pov_mol(real_points, real_types, filename=path)
                            export_pov_esp(self.ESP_mesh, filename=path, object_name=object, 
                                cmap_name=self.color, clim=[self.v_min, self.v_max])
                        else:
                            # Safe fallback for the molecule only
                            export_pov_header_mol_only(filename=path, object_name=object)
                            export_pov_header_mol(filename=path)
                            export_pov_mol(real_points, real_types, filename=path)
                            export_mol_only(filename=path, object_name=object)
                            
                    case "orbital":
                        # === CLEAN UNION ENFORCEMENT FOR ORBITALS ===
                        if hasattr(self, 'orb_mesh') and isinstance(self.orb_mesh, list) and len(self.orb_mesh) > 0:
                            mesh1 = self.orb_mesh[0]
                            mesh2 = self.orb_mesh[1] if len(self.orb_mesh) > 1 else pv.PolyData()
                            export_pov_header_mo(filename=path, object_name=object, 
                                trans=0.66, color_pos=self.color_pos, color_neg=self.color_neg)
                            export_pov_header_mol(filename=path)
                            export_pov_mol(real_points, real_types, filename=path)
                            export_pov_mo(mesh1, mesh2, filename=path, object_name=object)
                        else:
                            export_pov_header_mol_only(filename=path, object_name=object)
                            export_pov_header_mol(filename=path)
                            export_pov_mol(real_points, real_types, filename=path)
                            export_mol_only(filename=path, object_name=object)
                        
                    case "spin":
                        # === CLEAN UNION ENFORCEMENT FOR SPIN LOBES ===
                        if hasattr(self, 'orb_mesh') and isinstance(self.orb_mesh, list) and len(self.orb_mesh) > 0:
                            mesh1 = self.orb_mesh[0]
                            mesh2 = self.orb_mesh[1] if len(self.orb_mesh) > 1 else pv.PolyData()
                            export_pov_header_spin(filename=path, object_name=object, 
                                trans=0.66, color_pos=self.color_pos, color_neg=self.color_neg)
                            export_pov_header_mol(filename=path)
                            export_pov_mol(real_points, real_types, filename=path)
                            export_pov_mo(mesh1, mesh2, filename=path, object_name=object)
                        else:
                            export_pov_header_mol_only(filename=path, object_name=object)
                            export_pov_header_mol(filename=path)
                            export_pov_mol(real_points, real_types, filename=path)
                            export_mol_only(filename=path, object_name=object)
                        
                    case "spin-mapped":
                        # === CLEAN UNION ENFORCEMENT FOR SPIN-MAPPED DATA ===
                        if self.ESP_mesh is not None:
                            export_pov_header_spin_mapped(filename=path, object_name=object, trans=0.66, name=object_colorbar)
                            export_pov_header_mol(filename=path)
                            export_pov_colorbar(filename=path, cmap_name=self.color, 
                                clim=[self.v_min, self.v_max], height=2.0, radius=0.08, name=object_colorbar, title="Spin Dens [a.u.]")
                            export_pov_mol(real_points, real_types, filename=path)
                            export_pov_esp(self.ESP_mesh, filename=path, object_name=object, 
                                cmap_name=self.color, clim=[self.v_min, self.v_max])
                        else:
                            export_pov_header_mol_only(filename=path, object_name=object)
                            export_pov_header_mol(filename=path)
                            export_pov_mol(real_points, real_types, filename=path)
                            export_mol_only(filename=path, object_name=object)

        if self.current_mode == "combined_esp":
            # === SAFE GUARD COMBINED COOPERATIVE CUBES ===
            dens_data = self.data_
            if self.ESP_mesh is not None:
                export_pov_header_esp(filename=path, object_name=object, trans=0.66, name=object_colorbar)
                export_pov_header_mol(filename=path)
                export_pov_colorbar(filename=path, cmap_name=self.color, 
                        clim=[self.v_min,self.v_max], height=2.0, radius=0.08, name=object_colorbar, title="ESP [a.u.]" )
                export_pov_mol(dens_data.atom_points[0], dens_data.atom_types[0], filename=path, is_gpaw=self.data_.is_gpaw)
                export_pov_esp(self.ESP_mesh, filename=path, object_name=object, 
                            cmap_name=self.color, clim=[self.v_min,self.v_max])  
            else:
                export_pov_header_mol_only(filename=path, object_name=object)
                export_pov_header_mol(filename=path)
                # Notice we access index 0 directly to prevent crashes with array lengths
                export_pov_mol(dens_data.atom_points[0], dens_data.atom_types[0], filename=path, is_gpaw=self.data_.is_gpaw)
                export_mol_only(filename=path, object_name=object)

        self.lineEdit.setText(f"✅ POV-Ray export successful: Created '{raw_name}.inc'")

    def export_blender(self):
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export Blender Scene", 
                    "molecule_scene.glb", 
                    "glTF Binary (*.glb);;glTF JSON (*.gltf)"
                    )
        if not path:  
            return
        
        # Export the main 3D molecular structure and active meshes
        
        if self.data_.type != 'nics':
            self.plotter.hide_axes()
            self.plotter.render()
            self.plotter.export_gltf(path)
            if self.show_axes.isChecked():
                self.plotter.add_axes()
                self.plotter.render()


        else: # NICS Plot
            export_plotter = pv.Plotter(off_screen=True)
            current_id = self.id if self.id < len(self.data_.atom_points) else 0
            visual_objects = draw_mol(
                self.data_.atom_points[current_id], 
                self.data_.atom_types[current_id], 
                show_bq = False, # no Bq Export!
                show_atoms= True
            )
            for mesh, args in visual_objects:
                export_plotter.add_mesh(mesh, smooth_shading=True, **args)

            _title = self.sargs.get("title", "Standard-Titel")

            if self.nics_mode == 'plane':
                
                # 1. Convert the StructuredGrid plane into a clean PolyData mesh
                poly_plane = self.nics_plane.extract_surface(algorithm='dataset_surface')
            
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

            elif self.nics_mode == 'iso-surface' or self.nics_mode == 'ellipsoid':
                # Extract the volumetric surface mesh (RBF shell or Inertia Ellipsoid)
                # === THE DEFINITIVE OUTSIDE-OUT MESH FIX ===
                # 1. Create a deep memory copy to ensure the interactive live-GUI remains completely untouched
                export_surface = self.nics_plane.copy(deep=True)
                
                # 2. Triangulate all faces and merge duplicate vertices to clean up topological noise in RAM
                # This converts the parametric grid into a flawless, unified triangular surface mesh
                export_surface = export_surface.triangulate()
                export_surface = export_surface.clean()
                
                # 3. Compute high-precision geometric surface normals on both cell and point datasets
                export_surface.compute_normals(cell_normals=True, point_normals=True, inplace=True)
                
                # 4. CRITICAL GRAPHICS TRICK: Invert the surface normal vectors by 180 degrees!
                # This forces the mathematical front faces to point OUTWARDS into space, ensuring that 
                # Blender correctly intercepts lighting rays on the outer shell rather than rendering it inside-out.
                export_surface.flip_faces(inplace=True)

            self.mesh_args = self.prep_esp(self.v_min, self.v_max, export_surface, self.nics_scalar, "NICS", remove=False)
            mesh_args = self.mesh_args
            export_plotter.add_mesh(**mesh_args)
            export_plotter.export_gltf(path)
            export_plotter.close()

        # ColorBar Object
        name, ext = os.path.splitext(path)  # separates "C:/.../scene" and ".glb"
        cb_path = f"{name}_cb{ext}"         # insert "_cb"
        cb_group = None

        cb_pl = pv.Plotter(off_screen=True)
        # === THE CONSISTENT FIX: Evaluate the true active data type directly ===
        if hasattr(self, 'data_') and self.data_ is not None:
            
            # Condition 1: Check if an ESP mesh is actually plotted and visible
            if hasattr(self, 'ESP_mesh') and self.ESP_mesh is not None:
                
                if self.data_.type == 'molden':
                    if hasattr(self, "current_mode"):
                        if self.current_mode == 'esp':
                            cb_group = create_3d_colorbar_group(self.v_min, self.v_max, "ESP [a.u.]", self.color)
                        elif self.current_mode == 'spin-mapped':
                            cb_group = create_3d_colorbar_group(self.v_min, self.v_max, "Spin Dens [a.u.]", self.color)
                if hasattr(self, "current_mode"):
                    if self.current_mode == "combined_esp":
                        cb_group = create_3d_colorbar_group(self.v_min, self.v_max, "ESP [a.u.]", self.color)
                    if self.current_mode == "nics":
                        cb_group = create_3d_colorbar_group(self.v_min, self.v_max, _title, self.color)

                # If a valid colorbar group was created, add it to our off-screen plotter
                if cb_group:
                    for mesh, base_name, kwargs in cb_group:
                        cb_pl.add_mesh(mesh, name=f"{base_name}_emit", **kwargs)

        # Only compile and write the separate colorbar file if the group was successfully created
        if cb_group:
            cb_pl.export_gltf(cb_path)
            cb_pl.close()
            self.lineEdit.setText(f"✅ Blender Export successful: Created '{os.path.basename(path)}' and '{os.path.basename(cb_path)}'")
        else:
            # Clean up the off-screen plotter context to prevent memory leaks if no cb was drawn
            cb_pl.close()
            self.lineEdit.setText(f"✅ Blender Export successful: Created '{os.path.basename(path)}'")

    def export_cube(self):
        if not hasattr(self, 'grid') or self.grid is None:
            QMessageBox.information(self, "Cube Export", f"No Grid, please draw MO or Iso-Density first")
            return
        if not hasattr(self.data_.mol,'natm'):
            QMessageBox.information(self, "Cube Export", f"This Operation is only permitted from *.molden or *.fchk files")
            return
        if self.grid.n_points != self.nx * self.ny * self.nz:
            QMessageBox.information(self, "Cube Export", f"Grid mismatch, please draw MO or Iso-Density first")
            return
        path, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export Cube", 
                    "cube.cube", 
                    "cube (*.cube)"
                    )
        if not path:
            return
        
        save_cube(path, self.data_.mol, self.grid, nx=self.nx, ny=self.ny, nz=self.nz)
        save_xyz(path,self.data_.mol)

    def export_esp_cube(self):
        if self.data_.type != 'molden':
            QMessageBox.information(self, "Cube ESP Export", f"This Operation is only permitted from *.molden or *.fchk files")
            return  
        filename, _ = QFileDialog.getSaveFileName(
                    None, 
                    "Export Cube", 
                    "esp_cube.cube", 
                    "cube (*.cube)"
                    )
        if not filename: return
        
        # Set progress bar to indeterminate (marquee mode).
        self.progressBar.setVisible(True)
        self.abort.setVisible(True)
        self.progressBar.setRange(0, 0) 
        self.lineEdit.setText("ℹ️ Exporting Cube (Parallel)...")

        self.cube_thread = CubeWorkerThread(self.data_, filename, 
                nx=self.nx, ny=self.ny, nz=self.nz, padding=self.padding)
        self.cube_thread.finished.connect(self.on_cube_success)
        self.cube_thread.error.connect(self.on_cube_error)
        self.cube_thread.start()
        # user termination see: 'self.abort'

    def on_cube_success(self, fname):
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(100)
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)
        self.lineEdit.setText(f"✅ Saved: {fname}")

    def on_cube_error(self, err_msg):
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(0)
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)
        QtWidgets.QMessageBox.critical(self, "Export Error", err_msg)

    def export_freq(self):
        if self.data_.type != 'freq':
            QMessageBox.information(self, "Freq Animation Export", f"This Operation is only permitted from FREQ Jobs")
            return  

        # === NEW SAFETY NET: Verify if a vibrational mode is actively selected ===
        selection_model = self.freq_view.selectionModel()
        if not selection_model.hasSelection():
            QMessageBox.information(
                self, 
                "Selection Required", 
                "Please select a vibrational mode from the frequency list before exporting."
            )
            return

        # Launch the dialog to capture user setup
        dialog = FreqStepDialog(n_steps=100, parent=self)
        if dialog.exec() == QDialog.DialogCode.Accepted:
            mode, n_steps = dialog.get_data()
        else:
            # FIX: User cancelled the dialog -> stop execution cleanly without crashing!
            self.lineEdit.setText("ℹ️ Freq Animation Export canceled")
            return

        # Active index in 'freq_view'
        index = self.freq_view.selectionModel().currentIndex() 
        n_mode = index.row()
        if index.row() < 0: n_mode = 0 
        else: n_mode = index.row()
        
        # Fix string split for paths
        f_name = f"{self.data_.name.split('.')[0]}_mode_{n_mode}"

        if mode == 'Blender':
            header = "Export Blender *.glb"
            fname = "blender (*.glb)"
            ext = '.glb'
        elif mode == 'POVRay':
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
        script_base = f"{path_obj.stem}_import_and_animate.py"
        script_name = path_obj.with_name(script_base)

        # Active dataset
        base_geometry = self.data_.points
        modes_dict = self.data_.modes
        # === ULTIMATE KEY-ERROR SAFETY NET ===
        # Double check if the chosen n_mode actually exists in the dataset.
        # If the file is empty or the index is missing, we pick the first available key.
        if modes_dict:  # Verify that the dictionary is not empty
            active_mode = n_mode if n_mode in modes_dict else list(modes_dict.keys())[0]
        else:
            QMessageBox.warning(self, "Export Error", "No vibrational data found in this file.")
            return

        # Generate the artificial vibration trajectory
        ampl = self.amplitude.value()
        points = generate_vibration_trajectory(base_geometry, modes_dict[active_mode], amplitude=ampl, steps=n_steps)

        # Copy static atom types from the original data
        static_types = np.array(self.data_.types, dtype=int).flatten()
        types = [np.copy(static_types) for _ in range(len(points))]

        # reset Flag:
        self.abort_export = False # abort option for non Thread-Worker tasks

        if mode == 'Blender':
            # Thread submission UI setup
            self.progressBar.setVisible(True)
            self.abort.setVisible(True)
            self.progressBar.setRange(0, 0) 
            self.lineEdit.setText("ℹ️ Exporting vibrational mode animation (Blender *.glb)...")
            obj_name = 'mol'
            
            self.freq_thread = OneFileExportWorker(points, types, filename, obj_name, script_name)
            self.freq_thread.finished.connect(self.on_freq_success)
            self.freq_thread.error.connect(self.on_freq_error)
            self.freq_thread.start()
            # user termination see: 'self.abort'
        
        elif mode == 'POVRay':
            length = int(len(types))
            obj_name = path_obj.stem  # Descriptive name for the array inside the .inc code
            
            # Setup the progress bar for the synchronous export loop
            self.progressBar.setVisible(True)
            self.abort.setVisible(True)
            self.progressBar.setRange(0, length)
            self.progressBar.setValue(0)
            
            # Call header function (writes the array declarations)
            freq_export_pov_header(length, filename, obj_name)
            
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
                            self.lineEdit.setText(f"ℹ️ Unfinished animation file safely deleted: {filename}")
                        except Exception as e:
                            self.lineEdit.setText(f"❌ Could not delete temporary POVRay *.inc file: {e}")
                    # reset GUI
                    self.progressBar.setRange(0, 100)
                    self.progressBar.setValue(0)
                    self.progressBar.setVisible(False)
                    self.abort.setVisible(False)
                    self.lineEdit.setText("⚠️ POVRay Export aborted.")
                    return  # Clean exit

                freq_export_pov_mol(points[i], types[i], filename, obj_name, i+1)
                
                # Update the progress bar value live
                self.progressBar.setValue(i + 1)
                self.progressBar.setFormat(f"Writing POV-Ray Frame {i+1} of {length}...")
                
                # === THE LIFESAVING UI REFRESH ===
                # Forces Qt to repaint the progress bar instantly without locking the GUI!
                QtWidgets.QApplication.processEvents()
            
            # Final success message after the loop successfully finishes
            self.progressBar.setRange(0, 100)
            self.progressBar.setValue(100)
            self.progressBar.setVisible(False)
            self.abort.setVisible(False)
            self.lineEdit.setText(f"✅ POV-Ray animation sequence successfully exported!")
        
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
            length = len(points)
            fps = 20
            qual = 10
            sys_platform = platform.system()
            is_linux = (sys_platform == "Linux")

            if sys_platform != "Darwin":
                qual = 8  # Win and Linux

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
                                    self.lineEdit.setText(f"Unfinished animation file safely deleted: {os.path.basename(filename)}")
                                except Exception as e:
                                    self.lineEdit.setText(f"Could not delete temporary MP4 file: {e}")

                            self.progressBar.setRange(0, 100)
                            self.progressBar.setValue(0)
                            self.progressBar.setVisible(False)
                            self.abort.setVisible(False)
                            self.lineEdit.setText("⚠️ MP4 Export aborted.")
                            self._redraw_and_render(self.data_)
                            return

                        # Draw molecules
                        visual_objects = draw_mol(
                            points[i],
                            types[i],
                        )

                        for mesh, args in visual_objects:
                            plotter.add_mesh(
                                mesh,
                                reset_camera=False,
                                smooth_shading=True,
                                render=not is_linux,
                                **args
                            )
                    finally:
                        if is_linux:
                            plotter.suppress_rendering = False

                    if sys_platform == "Darwin":
                        plotter.write_frame()
                    else:
                        # Force VTK to draw the final frame into the buffer before reading it
                        plotter.render_window.MakeCurrent()
                        plotter.render_window.Render()
                        current_img = plotter.image
                        current_img = current_img[:h_target, :w_target]
                        plotter.mwriter.append_data(current_img)

                    # GUI Update
                    self.progressBar.setValue(i + 1)
                    QtWidgets.QApplication.processEvents()

            finally:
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
                self.lineEdit.setText("✅ MP4 Export completed.")
            except Exception as e:
                self.lineEdit.setText(f"❌ Error during MP4 Export: {e}")
            finally:
                # reset mwriter to reactivate make_flicker_free
                plotter.mwriter = None

            self.progressBar.setVisible(False)
            self.abort.setVisible(False)
            self._redraw_and_render(self.data_)

    def on_freq_success(self, s_name):
        generate_blender_script_one(s_name) 
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(100)
        self.lineEdit.setText(f"✅ Vibration animation successfully exported.")
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)

    def on_freq_error(self, e):
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(100)
        self.lineEdit.setText(f"❌ Error: {e}")
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)  

def get_optimal_cores():
    # 1. macOS (Apple Silicon Check)
    if platform.system() == "Darwin":
        try:
            # try to find Performance cores
            output = subprocess.check_output(['sysctl', '-n', 'hw.perflevel0.physicalcpu'], 
                                           stderr=subprocess.DEVNULL) 
            return max(1, int(output.strip()))
        except Exception:
            # in case sysctl fails
            pass

    # 2. Fallback for Windows, Linux und Intel-Macs
    # physical cores minus one
    cores = psutil.cpu_count(logical=False) or os.cpu_count() or 2
    return max(1, cores - 1)

if __name__ == '__main__':
    app = QtWidgets.QApplication(sys.argv) 
    try:
        n_threads = get_optimal_cores()
        lib.num_threads(n_threads)
        message = f"✅ Auto-Config: PySCF uses {n_threads} Threads."
    except Exception as e:
        message = f"❌ Could not set Threads automatically: {e}"
        
    window = OrbVista()
    window.lineEdit.setText(message)
    window.show() 

    if platform.system() == "Darwin":
        # macOS Fokus-Fix
        window.raise_()
        window.activateWindow()
    
    sys.exit(app.exec())

"""
#- check tempkey for cube, molden, fchk (create copy if modified) --> solved
#- redraw (keep surface during redraw) --> solved
#- adapt export --> solved
#- export freq animation / optimize mol_only --> solved
#- implement NICS Input for iso-density surface --> solved
#- 2D Slicing, implement MO, Dens, ESP, Spin (+ align opacity, cmap etc.) --> solved
#- Molecule Editor: 'undo' using  atom_point/types array structure --> solved
#- put StepView, FreqList, MOList on different Tabs?? --> solved
#- check export for above; NICS plot!! --> solved
#- check Psi4 input and implement CFOUR and/or PySCF GIAO --> solved
#- implement 'duplicate dataset' and 'rename dataset' in file_view --> solved
#- spinbox for opacity + invoke re-plot (opacity, clim changed) --> solved
#- group grid settings requiring user re-plot --> solved
#- clean-up input generator, set job, basis, etc. based on 'software_select' --> solved
#- re-implement radial pattern! (NICS) --> solved
#- hide progress bar; clean-up system messages.... --> solved
#- insert magnetic shield tensor ellipsoid (small number of NICS points) --> solved
#- implement local Z-Matrix for positioning of Bq Points --> solved
#- implement *.bdf parser and use *.bdf pipeline for rendering software independent animations
(use BatchMol to create *.bdf from  esp, mo, etc. and read with OrbVista)
(implement as separate window; listbox with all steps in bdf, selections
for cmap, opacity, clim etc., export options: mp4, glb, inc)
#- save esp mesh in main.py (for replotting, only if grid is unchanged) --> solved
#- implement button for FTIR --> solved
#- load obv - append session or replace? --> solved
- create html multi-page manual --> started


Roadmap for next Version:

- provide NMR Spectra plot for real atoms 
(- add '*'-logic for saved/unsaved 'new' molecules (also mind 'NEB Tool'))
- implement 'add monitor' for bond parameters, incl. export
- multiple Planes in 2D Slicing
- animate and export (mp4, povray, blender) iso value sweep
- animate and export (mp4, povray, blender) 2D Slicing, like CT Scan
- animate and export (mp4, povray, blender) MO Excitation (e.g. HOMO/LUMO) 
"""

# ==============================================================================
# ORBVISTA MOLECULE EDITOR MANUAL (BLENDER-STYLE KEYMAP)
# ==============================================================================
# SELECTION:
# - LMB Click          : Select/Toggle target atom/fragment (Yellow - Level 1)
# - SHIFT + LMB Click  : Select target geometry anchors/axis (Pink - Level 2)
# - DoubleClick        : Clear all highlights & restore standard camera auto-zoom
#
# MANIPULATION (BUTTONS / COMBOBOXES):
# - Delete Button      : Trims selected atoms from NumPy arrays instantly
# - Change Button      : Swaps element type & adapts bond length via covalent radii (from listbox above)
# - Add Atom Button    : Spawns VSEPR atom & auto-selects it for continuous clicking (from listbox above)
# - Add Group          :  adds selected group (from listbox above) via Rodrigues alignment
#                        (If nothing selected, spawns unbound guest e.g. H2O at 0,0,0)
# - Replace Frag       : substitutes selected atom by fragment (from listbox above)
#
# - Second Option      : RightClick Menu
#
# - Key 'M' (Move)    : Free translation of Yellow fragment parallel to screen plane
#                       optional: select (fix) one axis: x, y, z         
# - Key 'T' (free Transform)  : Advanced multi-level geometric rotation based on Pink atoms:
#    -> 1 Pink Atom    : Move Fragments (yellow) along Bond Vector (yellow_center - pink atom)
#    -> 2 Pink Atoms   : Bond Torsion / Ring Flop (Rigid rotation around covalent line)
#    -> 3 Pink Atoms   : Angle Bending (Rotates inside plane around middle vertex)
#    -> 4 Pink Atoms   : Dihedral Torsion (Adjusts absolute phase between 2 planes)
#
# - Key 'C'             : Control Points (Bounding Plane)
#
# CONFIRMATION:
# - ENTER / SPACE      : Merge arrays, destroy temporary layered masks & reset view
# - ESCAPE             : Cancel transformation & snap back to frozen initial points
# ==============================================================================
"""
=====================================================================
Fragment COPY & PASTE (CLIPBOARD)
=====================================================================

Goal: Allow users to isolate a quantum-mechanically optimized fragment 
directly from a running geometry optimization (OPT trajectory tab) and 
paste/attach it onto the same or a completely separate molecule in 
another tab, completely bypassing manual XYZ file editing.

Mathematical Logic (Dual-Layer Selection & Set Theory):
1. The user selects the complex group using the primary selection layer 
   (YELLOW).
2. The user defines the connectivity/valence axis using the secondary 
   selection layer (PINK). Exactly two atoms must be pink.

The Order-Independent Anchor-to-Replacement Discriminator:
- ANCHOR ATOM      = belongs to YELLOW and PINK group
                     (The bonding atom inside the copied fragment)
- REPLACEMENT ATOM = PINK only
                     (The framework atom indicating the exit vector)

Usage:
- copy highlighted group via right-click menu
- click on empty space to spawn group at custom position,
(Hydrogen Atom is automatically added to Anchor Atom)
- click on an atom to replace this atom with the copied group
- clear clipboard also via right-click menu (multiple paste 
operations possible)
- operation can be applied either in the same dataset or a 
completely different dataset
"""


# ==============================================================================
# ORBVISTA TEMPLATE & FRAGMENT WORKFLOW MANUAL (*.obd)
# ==============================================================================
#
# ARCHITECTURE OVERVIEW:
# The fragment system is strictly split into two independent domains:
# 1. Production World (Molecule Editor Tab):
#    - Uses stable, parsed databases (self.database_list, self.db_box).
#    - Acts as a read-only consumer of *.obd files or the built-in default library.
#    - Prioritizes master molecules; selecting a master resets the template box to " ".
#
# 2. Workshop World (Template Editor Tab):
#    - Isolated environment for creating, modifying, and deleting fragments.
#    - Operates on self.temp_list and self.temp_dict. Changes are written to disk
#      by completely rewriting the target *.obd file (Single Source of Truth).
#
# GEOMETRIC & INDEX CONVENTIONS FOR FRAGMENTS:
# To ensure the Rodrigues rotation algorithm and attachment logic work without 
# singularities or broken bonds, every template must follow these 3 rules:
#   - anchor_idx: The core bonding center of the fragment (e.g., C, O, N), 
#     ideally positioned near the origin [0.0, 0.0, 0.0]. Visualized in YELLOW.
#   - replace_vector_idx: The specific leaving group atom (usually the binding 
#     H-atom) that defines the attachment axis. Visualized in PINK.
#   - Context Rule: When attached to a highlighted atom, the binding H is removed. 
#     When clicked into empty space, the fragment is added as a fully saturated, 
#     independent molecule (e.g., H2O, CH4).
#
# WORKFLOW STEPS IN TEMPLATE EDITOR:
# 1. Load an existing *.obd database via 'Open DB (Processing)' or create a new one.
# 2. Select an existing template from the list (loads geometry, metadata, and 
#    automatically restores the yellow anchor & pink replacement highlights) 
#    or prepare a new structure in the viewer.
# 3. Define/Adjust attachment atoms in the 3D viewport:
#    - Normal Click on atom = Set Anchor Atom (Yellow)
#    - Shift + Click on atom = Set Replacement/Vector Atom (Pink)
# 4. Fill out Name, Level (e.g., PM7), and Comment.
# 5. Click 'Save to DB': Automatically detects if the name exists (asks for 'Modify') 
#    or appends it as new, then rewrites the *.obd file to disk.
# ==============================================================================

# ==============================================================================
# WORKFLOW: LOCAL Z-MATRIX NICS PLACEMENT & BATCHMOL STACK EXPORT (ORBVISTA)
# ==============================================================================
# 1. Selection & Context Menu ("Bq Position Helper"):
#    - Selecting 3 real reference atoms (Z > 0) and 1 dummy atom (Bq, Z <= 0)
#      enables "Add Local Z-Matrix to NICS-Stack" in the right-click menu.
#    - Indices are automatically sorted so the 3 anchor atoms occupy rows 1-3
#      and the target Bq atom is always placed at row 4 (index 3).
#    - Once at least one point is stored, additional menu actions appear to
#      copy '--zmat_pts="..."', write a BatchMol input file, or clear the stack.
#
# 2. Non-Modal Bidirectional Editing:
#    - z_ma_editor opens in non-modal mode (camera rotation/zoom remains active)
#      with rows 1-3 locked (read-only) and global 0-based indices displayed.
#    - Editing distance (r), angle (theta), or dihedral (phi) in row 4 updates
#      the Bq position live in 3D space using 3 anchor atoms (atom_0, atom_1, atom_2)
#      to preserve spatial orientation without reflection.
#    - Closing via (X) or Escape emits 'editor_closed' and restores the backup
#      coordinates (initial_points) while cleaning up temporary dataset entries.
#
# 3. Dataset & Session Persistence:
#    - Clicking "Apply" stores/overwrites the 6 parameters (ref_r, ref_theta,
#      ref_phi, r, theta, phi) in 'self.nics_stack[bq_id]' and syncs it directly
#      into the active 'MoleculeData' object ('self.data_.nics_stack').
#    - Switching between loaded datasets automatically restores the corresponding
#      NICS stack, and saving/loading OrbVista sessions preserves all stack entries.
#    - Since all references point strictly to real atoms (Z > 0), stack entries
#      are completely order-invariant and independent of each other.
# ==============================================================================
"""
Additional Note for Local Bq Z-Matrix:
Note on Atom Selection Order (Z-Matrix Bq Helper):
Because the dummy probe (Bq) is appended as the final entry of the internal 
Z-matrix, select the three reference atoms in reverse Z-matrix order:
1. Dihedral reference atom --> 2. Angle reference atom --> 3. Bond reference atom 
(closest anchor atom to the Bq probe).
"""


"""
=====================================================================
ORBVISTA GRAPHICAL USER INTERFACE (GUI) - MAIN MENU BAR STRUCTURE
=====================================================================

1. APP MENU (Application & Global State Control)
   Provides commands to manage the overall application lifecycle and persistent states.
   - Load Session      : Restores a previously saved visualization environment.
   - Save Session      : Dumps the complete state (camera view, active meshes, configs).
   - Clear Session       : Erase all datasets and start from scratch
   - Open Template DB  : Loads Template Database (*.obd) in Molecule Editor Tab; 
                         user-defined template databases can be created using 'Template Editor' Tab.
   - Quit              : Safely terminates the application.

2. FILE MENU (Data Ingestion & Import Pipeline)
   The primary entry point for reading atomistic geometries, electronic structure logs, and volumetric grids.
   - Load XYZ        : Imports Cartesian molecular geometries (single point or trajectory).
   - Load Z-MATRIX   : Reads internal coordinate topologies.
   - Load LOG File   : Parses standard output logs from quantum chemistry codes 
                         (ORCA, NWChem, Psi4, MOPAC, PySCF NICS - from OrbVista created inputs).
   - Load MO Cube      : Loads Gaussian-style CUBE grids containing Molecular Orbitals.
   - Load Density Cube : Loads CUBE grids for electron density distributions.
   - Load ESP Cube     : Loads CUBE grids containing Electrostatic Potentials.
   - Load Band Cube (GPAW) : Specialized volumetric grid loader for GPAW band structures.
   - Load Density Cube (GPAW) : Volumetric density loader tailored for GPAW outputs.
   - Load ESP Cube (GPAW)  : Volumetric ESP loader tailored for GPAW outputs.
   - Load MOLDEN File  : Ingests Molden formats for wavefunctions.
   - Load FCHK File    : Parses Gaussian Formatted Checkpoint files for structural analysis.
   - Load BDF File     : Open BatchMol DataFile (BDF) 
   
3. PLOT MENU (Visualization & Scalar/Vector Field Rendering)
   Maps loaded data onto specific visual 3D representations inside the PyVista canvas.
   - MO/Dens/Band (Cube) : Renders isosurfaces from loaded spatial volumetric CUBE grids.
   - ESP (Cube)        : Maps electrostatic potentials as colored isosurfaces or properties.
   - Molecular Orbitals (Wavefunction)   : Generates 3D Molecular Orbitals from parsed Molden/FCHK wavefunctions.
   - Electrostatic Potential (Wavefunction) : Computes and maps ESP properties from parsed wavefunctions.
   - Electron Density (Wavefunction)     : Renders total electron density boundaries from molecular structures.
   - Spin Density (Wavefunction)         : Renders alpha-beta electron spin polarization surfaces.
   - Mapped Spin Density (Wavefunction) : Projects spin densities as color-mapped fields onto other isosurfaces.
   - Nucleus Independent Chemical Shift   : Features specialized 3D layouts, supporting both dynamic 
                         Isosurfaces (ISO) and independent tensor maps (NICS_zz normal arrows).
   - NICS Tensor Representations
                
4. EXPORT MENU (File Conversion & Production-Ready Output)
   Handles downstream exporting for chemical data sharing or external high-fidelity rendering.
   - Export XYZ File    : Exports the current modified active coordinates as a standard XYZ file
                          (for trajectories: only currently active step).
                          automatic re-naming for OrbVista-generated molecules only!
   - Export MOPAC Z-Matrix : Converts the active configuration into a MOPAC-compliant Z-Matrix
                          (for trajectories: only currently active step).
   - Save Image         : Captures a high-resolution snapshot (*.png) of the active 3D viewport.
   - Export to POV-Ray   : Generates a ray-tracing scene file (*.inc) for POV-Ray rendering engines.
   - Export to Blender  : Exports the active scene as a mesh file (*.glb) optimized for Blender workflows.
   - Export Standard Cube : Dumps active grid data arrays back into a standard CUBE file.
   - Export ESP Cube    : Dumps modified electrostatic potential maps into a specialized CUBE file.
   - Export Vibration Animation : Compiles and exports structure trajectories for vibrational modes
                          (*.mp4, *.glb, *.inc).

5. ADVANCED MENU (Geometric Paths & Scalar Field Processing)
   Advanced toolsets for evaluation, geometric navigation, and structural processing.
   - 2D Plane Slicing   : Provides dynamic clipping planes to inspect inside 3D scalar fields
                          (interactive Slicing planes for ESP, MO, Density, NICS with 3D and 2D Viewport).
   - NEB (Nudged Elastic Band) Tool : Launches the NEB Helper Tool to prepare Inputs for NEB calculations,
                          synchronize Atom Order/Numbering (manually or automapping via Geometry Overlay),
                          and optionally suggests TS candidates via linear interpolation.
   - BDF Player         : Animate bdf files from OrbVista and export as mp4, blender (glb) and povray (inc) 

6. HELP MENU (Documentation & Attribution)
   User support and software release information.
   - User Manual        : Opens the comprehensive user guide.
   - Credits & About    : Displays authorship, license details, and software version history.
=====================================================================

"""
    