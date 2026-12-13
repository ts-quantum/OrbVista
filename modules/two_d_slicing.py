from PySide6 import QtWidgets, QtCore, QtGui
from PySide6.QtWidgets import QColorDialog, QMessageBox, QFileDialog
from PySide6.QtGui import QColor
from PySide6.QtCore import QStringListModel, QThread, Signal
from pyvistaqt import QtInteractor 
import pyvista as pv
import numpy as np
import os, io, sys
import matplotlib 
from matplotlib import colormaps
matplotlib.use('QtAgg')
from matplotlib.ticker import ScalarFormatter
from mpl_toolkits.axes_grid1 import make_axes_locatable  
from scipy.interpolate import Rbf, RegularGridInterpolator

from pyscf import lib, dft, scf

from modules.class_mpl_canvas import MplCanvas
from modules.sym_to_z import SYMBOL_TO_Z
Z_TO_SYMBOL = {v: k for k, v in SYMBOL_TO_Z.items()}
from modules.draw import (draw_mol, cpk_colors, cov_radii, default_radius, 
                          get_validated_dm, ColormapDelegate)
from modules.nics import (cuboid, gen_bounding_plane)
from modules.export import (export_pov_colorbar, export_pov_esp, export_pov_mol, export_pov_header_esp,
                            export_pov_header_mol, export_mol_only, export_pov_header_mol_only, create_3d_colorbar_group)
from modules.two_d_slicing_win import Ui_Form

class ESPWorkerThread(QThread):
    finished = Signal(object)  # returns final data
    error = Signal(str)
    abort = Signal(str)

    def __init__(self, molden_dict, molden_points, nx=50, ny=50, nz=50):
        super().__init__()
        self.molden_dict = molden_dict
        self.molden_points = molden_points
        self.nx = nx
        self.ny = ny
        self.nz = nz
        self._abort = False

    def on_abort(self):
        """Sets the flag to signal an early exit strategy between calculation stages."""
        self._abort = True

    def run(self):
        try:
            # 1. Preparation (Multiprocessing via OpenMP)
            mol = self.molden_dict['mol']
            mo_coeff = self.molden_dict['mo_coeff']
            mo_occ = self.molden_dict['mo_occ']
            
            # Conversion factor (Angstrom to Bohr)
            to_ang = 0.529177249

            dm = get_validated_dm(mol, mo_coeff, mo_occ)

            # === FIX 1: Convert input Angstrom coordinates to Bohr for PySCF chemistry ===
            # self.molden_points is in Angstrom, but PySCF internal integrals require Bohr!
            grid_points_bohr = self.molden_points / to_ang

            # === Exit Point 2 ===
            if self._abort or self.isInterruptionRequested():
                self.abort.emit("⚠️ CubeWorker aborted cleanly before heavy ESP integration.")
                return
            
            # 3. ESP-Calculation (Electronic Part)
            # v_mat expects the grid coordinates strictly in Bohr units!
            v_mat = mol.intor('int1e_grids', grids=grid_points_bohr)
            v_elec = -np.einsum('kij,ij->k', v_mat, dm)

            # === Exit Point 3 ===
            if self._abort or self.isInterruptionRequested():
                self.abort.emit("⚠️ CubeWorker aborted cleanly between electron and nuclear V-calculation.")
                return
            
            # 4. ESP-Calculation (Nuclear Part)
            at_coords_bohr = mol.atom_coords()  # Native Bohr array from PySCF
            at_charges = mol.atom_charges()
            
            # Compute Euclidean distances cleanly in Bohr space
            diff = grid_points_bohr[:, None, :] - at_coords_bohr[None, :, :]
            dists = np.sqrt(np.einsum('ijk,ijk->ij', diff, diff))
            
            # Safety guard: Prevent division by zero directly on exact nuclear positions
            dists[dists == 0] = 1e-6
            v_nuc = np.sum(at_charges / dists, axis=1)
            
            # Total Electrostatic Potential (atomic units: Hartree/e)
            v_tot_flat = v_elec + v_nuc
            
            # === Exit Point 4 ===
            if self._abort or self.isInterruptionRequested():
                self.abort.emit("⚠️ CubeWorker aborted cleanly before returning data.")
                return
            
            # === FIX 2: NO RESHAPE, NO TRANSPOSE! ===
            # Since self.molden_points is already perfectly aligned with PySCF's memory 
            # loop via yesterday's C-order grid fix, we can emit the flat array 1:1!
            # Your untouched plot_3d method will digest this instantly without displacement.
            final_data = v_tot_flat
            
            # Signal signature update: pass the raw clean array back to the main UI
            self.finished.emit(final_data)
            
        except Exception as e:
            self.error.emit(str(e))

class two_d_slicing(QtWidgets.QDialog, Ui_Form):
    def __init__(self, parent, mode, atm_types, atm_points, grid_points, 
                 grid_data, tensor_list, nics_iso, molden_dict):
        super().__init__(parent)
        self.setupUi(self)
        self.setWindowTitle("2D Slicing & Contour Plotting")
        self.atm_types = atm_types
        self.atm_points = atm_points
        self.grid_points = grid_points
        self.mode = mode

        #self.title_dict = {'nics': 'NICS_Iso (ppm)', 'rho': 'RHO', 'mo': 'Orbital', 'esp': 'ESP', 'spin': 'Spin'}
        #self.ax_title_dict = {'nics': 'NICS_Iso (ppm) 2D Slice', 'rho': 'RHO 2D Slice', 'mo': 'Orbital 2D Slice', 
        #                      'esp': 'ESP 2D Slice', 'spin': 'Spin 2D Slice'}
        self.title_dict = {
            'nics': 'NICS_iso [ppm]',
            'rho': 'Electron Density ρ [e/bohr³]',
            'mo': 'MO Wavefunction Ψ',
            'esp': 'Electrostatic Potential V_esp [Hartree/e]',
            'spin': 'Spin Density (ρα - ρβ) [e/bohr³]'
        }
        self.ax_title_dict = {
            'nics': '2D Isotropic Shielding Contour (NICS_iso) [ppm]',
            'rho': '2D Electron Density Contour (ρ) [e/bohr³]',
            'mo': '2D Molecular Orbital Contour (Ψ)', 
            'esp': '2D Electrostatic Potential Contour (ESP) [Hartree/e]', 
            'spin': '2D Spin Density Contour (ρα - ρβ) [e/bohr³]'
        }
        
        type_dict = {'nics':'nics', 'rho_cube':'rho','mo_cube':'mo','esp_cube':'esp'}
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)
        if self.mode == 'nics':
            # retrieve NICS Data from Main GUI
            self.tensor_list = tensor_list
            self.nics_iso = nics_iso
            self.type = 'nics'
            #self.label_8.setVisible(False)
            #self.label_9.setVisible(False)
            #self.c_min.setVisible(False)
            #self.c_max.setVisible(False)
            #self.autoscale.setVisible(False)
            self.label_10.setVisible(False) # Core Clip
            self.clip.setVisible(False) # lineEdit
        elif self.mode in {'rho_cube', 'mo_cube', 'esp_cube'}:
            self.plot_zz.setVisible(False)
            self.grid_data = grid_data
            self.type = type_dict[self.mode]
            if self.mode == 'rho_cube':
                self.plot.setText('Plot Rho')
            elif self.mode == 'mo_cube':
                self.plot.setText('Plot MO')
            elif self.mode == 'esp_cube':
                self.plot.setText('Plot ESP')
            if self.mode != 'esp_cube':
                self.label_10.setVisible(False)
                self.clip.setVisible(False)
            else:
                self.label_10.setVisible(True)
                self.clip.setVisible(True)
        elif self.mode == 'molden':
            self.plot_zz.setVisible(False)
            self.molden_dict = molden_dict
            nx, ny, nz, pad = self.get_grid_values()
            self.grid_points = self.generate_molden_base_grid(self.molden_dict['mol'],nx,ny,nz,pad)
            #
            self.molden_target_dict = {'Electron Density':'rho', 'Molecular Orbital':'mo', 
                                   'Electrostatic Potential':'esp', 'Spin Density':'spin'}
            self.molden_target_rev_dict = {v: k for k, v in self.molden_target_dict.items()}
            molden_target_list = list(self.molden_target_dict.keys())
            self.molden_target = 'rho'
            self.recalc_molden_grid.clicked.connect(self.recalc_grid_clicked)
            self.abort.clicked.connect(self.abort_clicked)
            self.type = self.molden_target
            self.molden_target_box.addItems(molden_target_list)
            self.molden_target_box.currentTextChanged.connect(self.molden_target_changed)
            self.molden_target_box.setCurrentText(self.molden_target)
            self.molden_target_changed(self.molden_target_box.currentText())
            #
            #mo_list
            self.mo_list_model = QStringListModel()
            self.mo_list.setModel(self.mo_list_model)
            #mo_list_beta
            self.mo_list_beta_model = QStringListModel()
            self.mo_list_beta.setModel(self.mo_list_beta_model)
            #
            self.mo_views = [self.mo_list, self.mo_list_beta]
            self.mo_models = [self.mo_list_model,self.mo_list_beta_model]
            for i, view in enumerate(self.mo_views):
                view.selectionModel().selectionChanged.connect(
                    lambda selected, deselected, idx=i: self.on_mo_list_changed(idx)
                )
            for view in self.mo_views:
                view.setFont(QtGui.QFont("Courier New", 9))
            mo_energy = self.molden_dict['mo_energy']
            mo_occ = self.molden_dict['mo_occ']
            is_unrestricted = isinstance(mo_energy[0],(list, tuple, np.ndarray))
            if is_unrestricted:  # UKS/UHF
                energy_sets = mo_energy
                occ_sets = mo_occ
            else: # closed shell
                energy_sets = [mo_energy]
                occ_sets = [mo_occ]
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
            
        if self.mode != 'molden':
            self.set_visibility(is_molden=False)
            self.scalar_title = self.title_dict[self.type]
            self.ax_title = self.ax_title_dict[self.type]

        # Buttons
        self.add_bd_plane.clicked.connect(self.add_plane_clicked)
        self.reset_bd_plane.clicked.connect(self.reset_plane_clicked)
        self.transfer_exit.clicked.connect(self.transfer_exit_clicked)

        self.plot.clicked.connect(self.plot_clicked)
        self.plot_zz.clicked.connect(self.plot_zz_clicked)
        
        self.clip.valueChanged.connect(self.clip_changed)
        self.autoscale.toggled.connect(self.autoscale_toggled)
        self.autoscale.setChecked(False)
        self.autoscale.setChecked(True) 
        self.c_min.returnPressed.connect(self.c_min_changed)
        self.c_max.returnPressed.connect(self.c_max_changed)

        self.show_axes.setChecked(True)
        self.show_axes.toggled.connect(self.axes_toggled)
        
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
        self.sb_text_color = (0.5, 0.5, 0.5)
        self.sargs = {
                    "fmt": "%1.2e",          # 2 decimal places in scientific notation (e.g., 2.50e-02)
                    "n_labels": 5,           # Exactly 5 evenly distributed ticks (Min, 3x Mid, Max)
                    "title_font_size": 12,   # 
                    "label_font_size": 12,   # 
                    "shadow": False,         #
                }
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
        if sys.platform.startswith("linux"):
            self.plotter.setAttribute(QtCore.Qt.WidgetAttribute.WA_OpaquePaintEvent, True)
            self.plotter.setAttribute(QtCore.Qt.WidgetAttribute.WA_NoSystemBackground, True)
            self.make_plotter_flicker_free(self.plotter)
        self.plotter.interactor.mouseDoubleClickEvent = self._on_qt_double_click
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
        # directly connect to mouse event
        self.plotter.iren.add_observer("MouseMoveEvent", lambda interactor, 
            event: self._on_mouse_move(interactor))

        self.highlight_ids=[]
        self.rosa_highlight_ids=[]

        self.show_cntr_pts = True
        self.check_control_pts.isChecked()
        self.check_control_pts.toggled.connect(self.check_control_pts_changed)
        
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

        self.opacity = 60/100
        self.opacity_box.setValue(self.opacity*100)
        self.opacity_box.valueChanged.connect(self.opacity_changed)
        self.cmap_box.setItemDelegate(ColormapDelegate(self.cmap_box))
        # read all cmaps and hand over to list
        cmaps = list(colormaps)
        #w/o reverse:
        cmaps=[name for name in colormaps if not name.endswith('_r')]
        cmaps.sort()
        self.c_map = "jet"
        self.cmap_box.addItems(cmaps)
        self.cmap_box.setCurrentText(self.c_map)
        self.cmap_box.currentTextChanged.connect(self.cmap_changed)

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


##########################################################################
    def transfer_exit_clicked(self):
        self.accept()

    def set_visibility(self, is_molden):
        molden_widgets = [
            #self.label_10, # Core Clip
            #self.clip, # lineEdit
            self.label_2, # Molden
            self.label_3,
            self.label_4,
            self.label_5,
            self.label_6,
            self.molden_target_box,
            self.recalc_molden_grid,
            self.sb_nx,
            self.sb_ny,
            self.sb_nz,
            self.sb_padding,
            self.mo_tab,
            self.mo_list,
            self.mo_list_beta,
        ]

        for widget in molden_widgets:
            if widget is not None:
                widget.setVisible(is_molden)
        return

##### Molden file handling
    def generate_molden_base_grid(self, mol, nx=45, ny=45, nz=45, padding=4.0):
        """
        Generates a perfectly aligned, unrotated 3D coordinates grid (Angstrom)
        directly from the PySCF molecule structure object.
        """
        to_ang = 0.529177249
        at_coords_bohr = mol.atom_coords()  # PySCF delivers Bohr
        pad_bohr = padding / to_ang
        
        mins = np.min(at_coords_bohr, axis=0) - pad_bohr
        maxs = np.max(at_coords_bohr, axis=0) + pad_bohr
        
        # Smooth axes definition in Bohr for PySCF
        x_b = np.linspace(mins[0], maxs[0], nx)
        y_b = np.linspace(mins[1], maxs[1], ny)
        z_b = np.linspace(mins[2], maxs[2], nz)
        
        # Build the exact meshgrid layout from draw_dens
        X, Y, Z = np.meshgrid(x_b * to_ang, y_b * to_ang, z_b * to_ang, indexing='ij')
        
        # Flatten using Fortran order ('F') to guarantee correct 1:1 spatial indexing
        molden_points = np.stack([X.ravel(order='F'), Y.ravel(order='F'), Z.ravel(order='F')], axis=-1)
        
        self.coords_bohr = lib.cartesian_prod([x_b, y_b, z_b])
        self.grid_shape = (nx, ny, nz)
        return molden_points

    def get_grid_values(self):
        nx=self.sb_nx.value()
        ny=self.sb_ny.value()
        nz=self.sb_nz.value()
        pad=self.sb_padding.value()
        return nx, ny, nz, pad

    def compute_molden_values(self, molden_dict, target_mode, nx, ny, nz, pad):
        """
        Computes the active 3D scalar values field on-the-fly using PySCF quantum chemistry.
        """
        mol = molden_dict['mol']
        dm = get_validated_dm(mol, molden_dict['mo_coeff'], molden_dict['mo_occ'])
        # Evaluate Atomic Orbitals (AO) at our Bohr grid points
        ao_values = mol.eval_gto("GTOval", self.coords_bohr)
        mo_occ = self.molden_dict['mo_occ']
        is_unrestricted = isinstance(mo_occ,(list, tuple))
        
        if target_mode == "rho":
            raw_rho = dft.numint.NumInt().eval_rho(mol, ao_values, dm)
            # === THE DEFINITIVE TRANSFORMATION FROM YOUR DRAW_DENS LOGIC ===
            # This lines up the PySCF memory loop with the PyVista grid space perfectly.
            # No more offsets, no more 180-degree flips!
            aligned_values = raw_rho.reshape((nx, ny, nz), order='F').ravel(order='C')
            
            return aligned_values
        
        elif target_mode == "mo":
            # Compute a single Molecular Orbital wavefunction layer
            
            tab = self.mo_tab.currentIndex()
            index = self.mo_views[tab].currentIndex()
            if index.isValid():
                orbital_index = index.row()
            else:  # nothing selected
                if is_unrestricted:  # UKS/UHF
                    current_occ = mo_occ[tab]
                    orbital_index = max([i for i, occ in enumerate(current_occ) if occ > 0.5], default=0)
                else: # closed shell
                    orbital_index = int(sum(mo_occ)/2)-1 #select HOMO
                new_model_index = self.mo_views[tab].model().index(orbital_index, 0)
                self.mo_views[tab].setCurrentIndex(new_model_index)

            # mo_coeff[:, mo_index] isolates the specific orbital vector   
            if is_unrestricted:
                 mo_values = np.dot(ao_values, molden_dict['mo_coeff'][tab][:, orbital_index])
            else:
                mo_values = np.dot(ao_values, molden_dict['mo_coeff'][:, orbital_index])
            mo_values_final = mo_values.reshape((nx,ny,nz),order='F').ravel(order='C')
            return mo_values_final
            
        elif target_mode == "spin":
            # For open-shell setups (UHF/UKS), calculate the difference grid (alpha - beta)
            # If spin data is restricted, this naturally falls back to zero
            if is_unrestricted:
                # UHF/UKS: Generate two density matrices and sum them up
                dm_alpha = scf.hf.make_rdm1(molden_dict['mo_coeff'][0], mo_occ[0])
                dm_beta = scf.hf.make_rdm1(molden_dict['mo_coeff'][1], mo_occ[1])
                 # 2. Renormalization 
                s = mol.intor('int1e_ovlp')
                target_a = np.sum(mo_occ[0])
                target_b = np.sum(mo_occ[1])
            
                # correction factor for each channel
                dm_alpha *= (target_a / np.trace(dm_alpha @ s))
                dm_beta *= (target_b / np.trace(dm_beta @ s))
            else:
                # RHF/RKS: Generate standard density matrix
                dm_alpha=scf.hf.make_rdm1(molden_dict['mo_coeff'], mo_occ)
                dm_beta=dm_alpha
            ao_values = mol.eval_gto("GTOval", self.coords_bohr)
            # --- Density ---
            rho_alpha = dft.numint.NumInt().eval_rho(mol, ao_values, dm_alpha)
            rho_beta = dft.numint.NumInt().eval_rho(mol, ao_values, dm_beta)
            rho_spin = rho_alpha -  rho_beta
            rho_spin_final = rho_spin.reshape((nx, ny, nz), order='F').ravel(order='C')

            return rho_spin_final
            
        elif target_mode == "esp":
            # Call your 1-second ThreadWorker here, or do a fast preview slice!
            self.progressBar.setVisible(True)
            self.abort.setVisible(True)
            self.progressBar.setRange(0, 0) 
            self.progressBar.setFormat("Generating ESP (Parallel)...")
            self.cube_thread = ESPWorkerThread(self.molden_dict, self.grid_points, 
                    nx=nx, ny=ny, nz=nz)
            self.cube_thread.finished.connect(self.on_esp_success)
            self.cube_thread.error.connect(self.on_esp_error)
            self.cube_thread.abort.connect(self.on_esp_abort)
            self.cube_thread.start()

    def abort_clicked(self):
        active_thread = self.cube_thread
        if active_thread is not None:
            # Tell the worker to ignore upcoming result signals
            active_thread.on_abort()
        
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
    def on_esp_abort(self, msg):
        self.lineEdit.setText(msg)

    def on_esp_success(self, final_data):
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(100)
        self.grid_data = final_data
        self.lineEdit.setText(f"✅ ESP Grid finished")
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)
        if hasattr(self, 'global_control_pts') and self.global_control_pts is not None:
            self.plot_clicked()
    
    def on_esp_error(self, err_msg):
        self.progressBar.setRange(0, 100)
        self.progressBar.setValue(0)
        self.lineEdit.setText(f"❌ Export Error: {err_msg}")
        self.progressBar.setVisible(False)
        self.abort.setVisible(False)
    
    def recalc_grid_clicked(self):
        nx, ny, nz, pad = self.get_grid_values()
        self.grid_points = self.generate_molden_base_grid(self.molden_dict['mol'], nx, ny, nz, pad)
        target = self.molden_target_rev_dict[self.molden_target]
        self.molden_target_changed(target)
        self.lineEdit.setText(f'✅ New grid calculated: {nx} x {ny} x {nz}')

    def on_mo_list_changed(self, tab):
        if self.molden_target == 'mo':
            nx, ny, nz, pad = self.get_grid_values()
            self.grid_data = self.compute_molden_values(self.molden_dict, self.molden_target, nx, ny, nz, pad)
            self.plot_clicked()
        else:
            return

    def molden_target_changed(self, new_target):
        self.molden_target=self.molden_target_dict[new_target]
        self.type = self.molden_target
        self.c_min.setText('')
        self.c_max.setText('')
        if self.type == 'rho':
            self.plot.setText('Plot RHO')
        elif self.type == 'mo':
            self.plot.setText('Plot MO')
        elif self.type == 'esp':
            self.plot.setText('Plot ESP')
        elif self.type == 'spin':
            self.plot.setText('Plot Spin')
        
        if self.type == 'esp':
            self.label_10.setVisible(True)
            self.clip.setVisible(True)
        else:
            self.label_10.setVisible(False)
            self.clip.setVisible(False)
        
        self.scalar_title = self.title_dict[self.molden_target]
        self.ax_title = self.ax_title_dict[self.molden_target]
        nx, ny, nz, pad = self.get_grid_values()
        self.grid_data = self.compute_molden_values(self.molden_dict, self.molden_target, nx, ny, nz, pad)
        if self.molden_target in ['mo', 'spin', 'rho']:
            if hasattr(self, 'global_control_pts') and self.global_control_pts is not None:
                self.plot_clicked()

###########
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
                "📸 Save Image": self.handle_save_geo_image,
                "👥 Copy Image": self.handle_copy_geo_image,
                "🎨 Change Background": self.handle_change_bgr,
                "🖍️ Change Colorbar Font Color": self.handle_cb_txt_color,
                "🎬 Export to POV-Ray": self.export_povray,
                "🎨 Export to Blender": self.export_blender,
            }
        if self.mode == 'molden': actions["📤 Export to Gaussian CUBE File"] = self.export_to_cube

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
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image.png", "Image (*.png)")
        if path:
            self.plotter.screenshot(path)
            self.lineEdit.setText(f"✅ 3D image saved, {os.path.basename(path)}")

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
            self.lineEdit.setText(f"✅ 3D View (without axes) copied to clipboard")
        
        except Exception as e:
            self.lineEdit.setText(f"❌ Failed to copy image: {str(e)}")
        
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
           plotter.render()

    def handle_cb_txt_color(self, idx=None):
        initial_color = QColor.fromRgbF(*self.sb_text_color)
        color = QColorDialog.getColor(initial_color, self, "Select ScalarBar Text Color")
        if not color.isValid():
            return
        self.sb_text_color = color.getRgbF()[:3]

        if self.plotter.scalar_bars:
            for sb in self.plotter.scalar_bars.values():
                sb.GetTitleTextProperty().SetColor(*self.sb_text_color)
                sb.GetLabelTextProperty().SetColor(*self.sb_text_color)
                sb.Modified()
            self.plotter.render()

    def export_povray(self, idx):
        path, _ = QFileDialog.getSaveFileName(None, "Export POV-Ray", "POV-Ray.inc", "povray (*.inc)")
        if path:
            raw_name=os.path.splitext(os.path.basename(path))[0]
            # Replace hyphens with underscores (since '-' is interpreted as a minus in POV-Ray!)
            # Additionally, filter out all special characters that are illegal in POV-Ray.
            clean_name = raw_name.replace("-", "_").replace(" ", "_")
            # Safety guard: If the name starts with a number, prepend "x"
            if clean_name[0].isdigit():
                clean_name = f"x{clean_name}"
            object = f"mol_{clean_name}"
            object_colorbar = f"cbar_{clean_name}"

            if getattr(self, 'fine_plane', None) is not None and getattr(self, 'scalar_title', None) is not None:
                # molecule and plane
                export_pov_header_esp(filename=path, object_name=object, trans=self.opacity, name=object_colorbar)
                export_pov_header_mol(filename=path)
                export_pov_colorbar(filename=path, cmap_name=self.c_map, 
                    clim=[self.m_in, self.m_ax], height=2.0, radius=0.08, name=object_colorbar, title=self.scalar_title)
                export_pov_mol(self.atm_points, self.atm_types, filename=path)
                export_pov_esp(self.mesh, filename=path, object_name=object, 
                    cmap_name=self.c_map, clim=[self.m_in, self.m_ax])
            else:
                # molecule only
                export_pov_header_mol_only(filename=path, object_name=object)
                export_pov_header_mol(filename=path)
                export_pov_mol(self.atm_points, self.atm_types, filename=path)
                export_mol_only(filename=path, object_name=object)
            self.lineEdit.setText(f"✅ POV-Ray export successful: Created '{raw_name}.inc'")

    def export_blender(self, idx):
        path, _ = QFileDialog.getSaveFileName(None, "Export Blender", "Blender.glb", "Blender (*.glb)")
        if path:
            # Export Molecular Structure and 2D Slice
            export_plotter = pv.Plotter(off_screen=True)
            visual_objects = draw_mol(
                self.atm_points, 
                self.atm_types, 
                show_bq = False,
                show_atoms= True
            )
            for mesh, args in visual_objects:
                export_plotter.add_mesh(mesh, smooth_shading=True, **args)

            # === EXPORT THE 2D SLICING PLANE ===
            if getattr(self, 'fine_plane', None) is not None and getattr(self, 'scalar_title', None) is not None:
                valid_titles = list(self.title_dict.values()) + ['NICS_zz (ppm)', 'NICS_zz [ppm]']
                
                if self.scalar_title in valid_titles:     
                    # === THE DEFINITIVE 3D EXTRUSION BALANCER FOR GLTF ===
                    # 1. Convert the StructuredGrid plane into a clean PolyData mesh
                    poly_plane = self.fine_plane.extract_surface(algorithm="dataset_surface")
                    
                    # 2. Compute the exact out-of-plane normal vector of your slice
                    # This ensures we extrude perfectly perpendicular to the plane angle!
                    # (Fallback to Z-axis if normals are not pre-calculated)
                    if "Normals" not in poly_plane.point_data:
                        poly_plane.compute_normals(inplace=True, cell_normals=False)
                    
                    mean_normal = np.mean(poly_plane.point_data["Normals"], axis=0)
                    
                    # 3. FIX: Extrude the flat sheet by a tiny fraction (0.005 Angstrom)
                    # This creates an ultra-thin volumetric wafer with a true top and bottom face.
                    # VTK cannot collapse this in the GLTF stream, forcing color tags on BOTH sides!
                    thick_plane = poly_plane.extrude(vector=mean_normal * 0.005, capping=True)
                    
                    # Inject the perfectly stable dual-sided wafer into the exporter scene
                    export_plotter.add_mesh(
                        thick_plane,
                        scalars=self.scalar_title,
                        cmap=self.c_map,
                        opacity=self.opacity,  
                        smooth_shading=True,
                        clim=[self.m_in, self.m_ax],          
                        name="nics_slicing_plane",
                    )

            export_plotter.export_gltf(path)
            export_plotter.close()

            # Export ScalarBar
            name, ext = os.path.splitext(path)  # separates "C:/.../scene" and ".glb"
            cb_path = f"{name}_cb{ext}"         # insert "_cb"
            cb_group = create_3d_colorbar_group(self.m_in, self.m_ax, self.scalar_title, self.c_map)
            cb_pl = pv.Plotter(off_screen=True)
            for mesh, base_name, kwargs in cb_group:
                cb_pl.add_mesh(mesh, name=f"{base_name}_emit", **kwargs)
            cb_pl.export_gltf(cb_path)
            cb_pl.close()

            f_name = os.path.splitext(os.path.basename(path))[0]
            self.lineEdit.setText(f"✅ Blender Export successful: Created {f_name}.glb and {f_name}_cb.glb")

    def export_to_cube(self, idx):
        """
        Universal export interface for volumetric Gaussian CUBE files.
        Dynamically adjusts headers for RHO, MO, Spin, and ESP grids.
        """
        # 1. Open the system save dialog
        default_name = f"{self.mode}_export.cube"
        path, _ = QFileDialog.getSaveFileName(None, "Export Gaussian CUBE File", default_name, "CUBE Files (*.cube)")
        if not path:
            return

        self.lineEdit.setText(f"ℹ️ Initializing universal CUBE export pipeline to: {path}...")

        (nx, ny, nz) = self.grid_shape

        # 2. Extract structural variables from your active MOLDEN dictionary
        mol = self.molden_dict['mol']
        to_bohr = 1.889726125  # Angstrom to Bohr conversion factor

        # 3. Calculate spatial bounds, origin and uniform spacing strictly in Bohr units
        # We fetch the boundaries directly from your verified self.grid_data (Angstrom)
        mins_ang = self.coords_bohr.min(axis=0) / to_bohr
        maxs_ang = self.coords_bohr.max(axis=0) / to_bohr
        
        origin_bohr = mins_ang * to_bohr
        
        # Use your grid dimensions (nx, ny, nz) from the active window setup
        spacing_bohr = [
            ((maxs_ang[0] - mins_ang[0]) / (nx - 1)) * to_bohr if nx > 1 else 1.0,
            ((maxs_ang[1] - mins_ang[1]) / (ny - 1)) * to_bohr if ny > 1 else 1.0,
            ((maxs_ang[2] - mins_ang[2]) / (nz - 1)) * to_bohr if nz > 1 else 1.0
        ]

        # 4. DYNAMIC MATRIX LAYOUT FIX FOR THIRD-PARTY VIEWERS (VMD/Avogadro)
        # We shape the active RAM data array into the true 3D dimensions,
        # then flatten back using 'C'-order to guarantee Z varies fastest in the file!
        v_3d = self.grid_data.reshape((nx, ny, nz), order='F')
        aligned_flat_data = v_3d.flatten(order='C')

        # 5. Determine context-dependent scientific comments for the file header
        if self.type == 'rho':
            title_1 = "Electron Density Cube File - Generated by OrbVista"
            title_2 = "Total Electron Density in atomic units (e/Bohr^3)"
        elif self.type == 'esp':
            title_1 = "Electrostatic Potential Cube File - Generated by OrbVista"
            title_2 = "Total ESP in Hartree (Atomic Units)"
        elif self.type == 'mo':
            title_1 = f"Molecular Orbital Cube File - Generated by OrbVista"
            title_2 = "Wavefunction Amplitude Psi (Atomic Units)"
        else:
            title_1 = "Volumetric Scalar Grid Data - Generated by OrbVista"
            title_2 = "Values in Atomic Units"

        # 6. Execute your working core write procedure with the aligned dataset
        try:
            with open(path, 'w') as f:
                f.write(f"{title_1}\n")
                f.write(f"{title_2}\n")
                
                # NAtoms, Origin (Bohr)
                f.write(f"{mol.natm:5d} {origin_bohr[0]:12.6f} {origin_bohr[1]:12.6f} {origin_bohr[2]:12.6f}\n")
                
                # Grid Vectors (Number, Stepsize in Bohr)
                f.write(f"{nx:5d} {spacing_bohr[0]:12.6f} {0.0:12.6f} {0.0:12.6f}\n")
                f.write(f"{ny:5d} {0.0:12.6f} {spacing_bohr[1]:12.6f} {0.0:12.6f}\n")
                f.write(f"{nz:5d} {0.0:12.6f} {0.0:12.6f} {spacing_bohr[2]:12.6f}\n")
                
                # Atoms (Z, Charge, x, y, z in Bohr)
                for i in range(mol.natm):
                    z_num = int(mol.atom_charge(i))  # Atomic number
                    c = mol.atom_coord(i)            # PySCF native Bohr coordinates
                    f.write(f"{z_num:5d} {float(z_num):12.6f} {c[0]:12.6f} {c[1]:12.6f} {c[2]:12.6f}\n")
                
                # Data Blocks (Strictly 6 scientific values per line)
                for i in range(0, len(aligned_flat_data), 6):
                    line_vals = aligned_flat_data[i:i+6]
                    f.write(" ".join(f"{v:13.5E}" for v in line_vals) + "\n")
            
            self.lineEdit.setText("✅ Universal Gaussian CUBE export successfully completed.")
           
        except Exception as e:
            self.lineEdit.setText(f"❌ Error during CUBE export: {str(e)}")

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
            "📸 Save Image": self.handle_save_image,
            "👥 Copy Image": self.handle_copy_image,
            "🎨 Change Background": self.handle_change_mpl_bgr,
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
        path, _ = QFileDialog.getSaveFileName(None, "Save Image", "image.png", "Image (*.png)")
        if path:
            self.profile_canvases[0].axes.figure.savefig(path)
            self.lineEdit.setText(f"✅ 2D Slice saved, {os.path.basename(path)}")

    def handle_copy_image(self, idx):
        canvas = self.profile_canvases[0]
        # In Puffer speichern
        buffer = io.BytesIO()
        canvas.figure.savefig(buffer, format='png', bbox_inches='tight')
        
        # In QImage umwandeln und in Clipboard laden
        image = QtGui.QImage.fromData(buffer.getvalue())
        QtWidgets.QApplication.clipboard().setImage(image)
        self.lineEdit.setText(f"ℹ️ 2D Slice copied to clipboard")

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
#######
    # turn axes on/off
    def axes_toggled(self, is_checked):
        if is_checked:
            self.plotter.add_axes()
        else:
            self.plotter.hide_axes()
        self.plotter.render()

    def cmap_changed(self, new_cmpa):
        self.c_map = new_cmpa
        self._redraw_and_render()

    def opacity_changed(self, new_op):
        self.opacity = new_op / 100
        self._redraw_and_render()
    
    def on_atom_picked(self, mesh):  # select Atom for masking in geo_plotter
        # reset all transformation modes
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
                    # reset any active transformation mode
                    if getattr(self, 'transform_mode', None) == 'C':
                        self.transform_mode = None
                        self.axis_lock = None
                    self.lineEdit.setText("ℹ️ Control Point deselected. Regular interaction active.")
                
                else:
                    # Activate the point or switch to another point
                    self.active_control_point_idx = closest_ctrl_idx
                    # We remember the starting positions in case the user drags immediately
                    self.initial_control_pts = np.copy(self.global_control_pts)
                    self.lineEdit.setText(f"ℹ️ Control Point {closest_ctrl_idx + 1} focused. Press X, Y, Z for local axis lock or drag to move.")
                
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

    def _on_qt_double_click(self, event: QtGui.QMouseEvent):
        """
        Qt-native double-click event handler for the PyVista plotter.
        """
        self.highlight_ids = []
        self._redraw_and_render()
        
        # important: accept the event to prevent further propagation to other handlers
        event.accept()

    def check_control_pts_changed(self):
        if self.show_cntr_pts:
            self.show_cntr_pts = False
        else:
            self.show_cntr_pts = True
        self._redraw_and_render()

    def _redraw_and_render(self, reset=False, clear=True):

        plotter = self.plotter
        if clear: plotter.clear_actors()

        if not hasattr(self,'highlight_ids'): self.highlight_ids=[]
        
        visual_objects = draw_mol(
            self.atm_points, 
            self.atm_types, 
            highlight_ids=self.highlight_ids,
            show_bq = False,
            show_atoms= True
        )
        for mesh, args in visual_objects:
            plotter.add_mesh(mesh, smooth_shading=True,reset_camera=reset, **args)

        # If the global control points exist, redraw them
        if hasattr(self, 'global_control_pts') and self.global_control_pts is not None and self.show_cntr_pts:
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
            if self.scalar_title in self.title_dict.values():     
                self.plot_clicked()
            elif self.scalar_title == 'NICS_zz [ppm]':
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
        self.c_min.setText('')
        self.c_max.setText('')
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
            if self.show_cntr_pts:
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

    def clip_changed(self, value):
        self.plot_clicked() # in 'esp' mode - update plot if clip is changed

    def autoscale_toggled(self, is_checked):
        self.c_min.setReadOnly(is_checked)
        self.c_max.setReadOnly(is_checked)

    def c_min_changed(self):
        self.plot_clicked()
    def c_max_changed(self):
        self.plot_clicked()
    
    def plot_3d(self, data_points, data_values, global_control_pts, scalar_title, type):
        if type == 'nics':
            # =====================================================================
            # SCHRITT A: DER 3D-RAUM-INTERPOLATOR
            # =====================================================================
            # We train the RBF with the real, discrete 3D QM points.
            # 'thin_plate' is mathematically robust against irregular grids

            rbf_3d = Rbf(
                data_points[:, 0], # X support points
                data_points[:, 1], # Y support points
                data_points[:, 2], # Z support points
                data_values,       # Deine NICS-Isotrop-Werte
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
            if self.autoscale.isChecked() == True or (self.c_min.text()=="" and self.c_max.text()==""):
                m_in = min(data_values)
                m_ax = max(data_values)
                self.c_min.setText(str(round(m_in,4)))
                self.c_max.setText(str(round(m_ax,4)))
            else: # user defined clim 
                m_in = float(self.c_min.text())
                m_ax = float(self.c_max.text())

        else: # 'rho', 'mo', 'esp', 'spin'
            # 1. Generate the geometric 2D target plane (100x100 points)
            fine_plane = gen_bounding_plane(global_control_pts, n_x=100, n_y=100)
            bq_coords = fine_plane.points  # The actual XYZ points of the plane in space
            # =====================================================================
            # PATH B: DENSE GRID DATA (ULTRA-FAST REGULAR GRID INTERPOLATION)
            # =====================================================================
            # 1. Extract the unique, sorted coordinate axes from data_points
            # Since data_points from the from_cube routine uses PyVista (Fortran) ordering,
            # we sort the unique values to get clean axis vectors.
            x_axes = np.sort(np.unique(data_points[:, 0]))
            y_axes = np.sort(np.unique(data_points[:, 1]))
            z_axes = np.sort(np.unique(data_points[:, 2]))
            
            nx, ny, nz = len(x_axes), len(y_axes), len(z_axes)
            
            # 2. Reshape the flat data_values array into the exact 3D matrix form.
            # Since we extracted the unique axes sorted, we use order='F'
            # to match the native PyVista array layout.
            v_3d = data_values.reshape((nx, ny, nz), order='F')
            
            # 3. Initialize the ultra-fast RegularGridInterpolator.
            # 'bounds_error=False' and 'fill_value=0.0' gracefully handle out-of-bounds points.
            fast_interp = RegularGridInterpolator(
                (x_axes, y_axes, z_axes), 
                v_3d, 
                method='linear', 
                bounds_error=False, 
                fill_value=0.0
            )
            # 4. Analyses all points on the plane
            values_on_plane = fast_interp(bq_coords)

            if type == 'rho':
                # 1. Remove low-level background noise in the vacuum
                threshold = 1e-4
                values_on_plane[values_on_plane < threshold] = 0.0
            
            # 2. Get true values for the current slice
            true_max = float(np.max(values_on_plane))
            m_ax = true_max
            m_in = float(np.min(values_on_plane))

            if self.autoscale.isChecked() == True or (self.c_min.text()=="" and self.c_max.text()==""):

                if type == 'rho':
                    # === ELECTRON DENSITY STRATEGY: PERCENTILE DYNAMICS ===
                    # Clip the top x% of values (the core peaks).
                    # This provides a perfectly scaled valence range for any geometry!
                    u_threshold = float(np.percentile(values_on_plane, 90.0))
                    
                    # Fallback to true_max if u_threshold drops too low due to excessive vacuum
                    if u_threshold < threshold:
                        u_threshold = true_max * 0.2
                        
                    m_in = 0.0
                    m_ax = u_threshold
                    # Smoothly clip values above the percentile threshold
                    values_on_plane = np.clip(values_on_plane, a_min=m_in, a_max=m_ax)

                if type == 'esp':
                    clip = self.clip.value()
                    # 1. Compute the upper clipping threshold based on the user percentile
                    u_threshold = float(np.percentile(values_on_plane, clip))
                    
                    # === THE UNBEATABLE SAFETY GUARD FOR ESP CLIPPING ===
                    # A maximum must never be less than the minimum!
                    # We force m_ax to be at least a tiny fraction larger than m_in.
                    if u_threshold <= m_in:
                        u_threshold = m_in + 1e-3
                        
                    m_ax = u_threshold
                    
                    # Smoothly clip core peaks within the 3D field
                    values_on_plane = np.clip(values_on_plane, a_min=m_in, a_max=m_ax)

                self.c_min.setText(str(round(m_in,4)))
                self.c_max.setText(str(round(m_ax,4)))

            else:
                m_in = float(self.c_min.text())
                m_ax = float(self.c_max.text())

            # Set the perfectly clipped values as active scalars on the plane
            fine_plane.point_data[scalar_title] = values_on_plane
        return fine_plane, m_in, m_ax
        
    def plot_3d_zz(self, nics_points, nics_tensor, global_control_pts):
        scalar_title = "NICS_zz [ppm]"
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
        if self.autoscale.isChecked() == True or (self.c_min.text()=="" and self.c_max.text()==""):
            m_in = float(np.min(interpolated_nics_on_plane))
            m_ax = float(np.max(interpolated_nics_on_plane))
            self.c_min.setText(str(round(m_in,4)))
            self.c_max.setText(str(round(m_ax,4)))
        else: # user defined clim 
            m_in = float(self.c_min.text())
            m_ax = float(self.c_max.text())

        return fine_plane, m_in, m_ax, scalar_title

    def plot_2d(self, real_points, real_types, fine_plane, scalars, ax_title):
        # 1. Get the 3D coordinates and values from the PyVista plane
        points_3d = fine_plane.points  
        data_values = fine_plane.point_data[scalars]  
        
        # 2. Compute the center and shift points
        center = np.mean(points_3d, axis=0)
        shifted_points = points_3d - center
        
        # Rigid axis anchors via global control points
        p1, p2, p3 = self.global_control_pts[0], self.global_control_pts[1], self.global_control_pts[2]
        
        u_vec = p2 - p1
        u_axis = u_vec / np.linalg.norm(u_vec)
        
        normal_axis = np.cross(p2 - p1, p3 - p1)
        normal_axis /= np.linalg.norm(normal_axis)
        
        v_axis = np.cross(normal_axis, u_axis)
        v_axis /= np.linalg.norm(v_axis)
        
        # Project onto initial plane axes
        u_coords = np.dot(shifted_points, u_axis)
        v_coords = np.dot(shifted_points, v_axis)
        
        # Get canvas and clear main axes
        canvas = self.profile_canvases[0]
        ax = canvas.axes
        fig = canvas.figure
        ax.clear()
        
        # Adaptive styling based on GUI theme
        current_bg_color = ax.get_facecolor()
        q_bg_color = QColor(int(current_bg_color[0] * 255), int(current_bg_color[1] * 255), int(current_bg_color[2] * 255))
        text_color = "black" if self.is_color_light(q_bg_color) else "white"
        grid_color = "black" if text_color == "black" else "white"
        
        # Calculate the actual physical spans for layout optimization
        x_span = max(u_coords) - min(u_coords)
        y_span = max(v_coords) - min(v_coords)
        
        is_portrait = y_span > x_span
        
        if is_portrait:
            # === THE AUTO-ROTATION EQUALIZER ===
            plot_x = v_coords
            plot_y = -u_coords  
            ax.set_ylabel("X (rotated) [Å]", color=text_color)
            ax.set_xlabel("Y [Å]", color=text_color)
            
            # Synchronize projections for atoms and bonds seamlessly!
            u_axis, v_axis = v_axis, -u_axis
            u_coords, v_coords = v_coords, -u_coords
        else:
            # Standard Landscape Layout
            plot_x = u_coords
            plot_y = v_coords
            ax.set_xlabel("X [Å]", color=text_color)
            ax.set_ylabel("Y [Å]", color=text_color)
            
        # Define limits strictly based on the optimized plot coordinates
        x_min, x_max = min(plot_x), max(plot_x)
        y_min, y_max = min(plot_y), max(plot_y)
        
        ax.set_xlim(x_min, x_max)
        ax.set_ylim(y_min, y_max)       
        ax.set_aspect('equal', adjustable='box')
        ax.grid(True, linestyle="--", alpha=0.3, color=grid_color)
        ax.tick_params(colors=text_color)
        ax.set_title(ax_title, color=text_color)
        
        # Create continuous 2D contour mapping
        contour = ax.tricontourf(
            plot_x, plot_y, data_values, 
            levels=100, cmap=self.c_map, vmin=self.m_in, vmax=self.m_ax
        )
        
        # === CRASH-SAFE COLORBAR AXIS HANDLING ===
        # We completely clear old colorbar tracking variables and axes to prevent 
        # append_axes grid leakage and memory overflow crashes during slider sweeps.
        if hasattr(self, 'cbar_2d') and self.cbar_2d is not None:
            try:
                self.cbar_2d.remove()
            except Exception:
                pass
        
        # Append a clean, non-leaking horizontal colorbar at the bottom layout
        divider = make_axes_locatable(ax)
        cax = divider.append_axes("bottom", size="5%", pad=0.4)
        
        ticks_to_show = np.linspace(self.m_in, self.m_ax, 5)
        self.cbar_2d = fig.colorbar(contour, cax=cax, orientation='horizontal', ticks=ticks_to_show, format="%1.2e")
        self.cbar_2d.ax.tick_params(colors=text_color, labelsize=7, pad=2)
        self.cbar_2d.solids.set_edgecolor("none")
        
        # --- ATOM PLOTTING ---
        atom_shifted = real_points - center
        atom_u = np.dot(atom_shifted, u_axis)
        atom_v = np.dot(atom_shifted, v_axis)     
        distances = np.abs(np.dot(atom_shifted, normal_axis))
        
        d_plane = 0.8
        for i, element in enumerate(real_types):
            if distances[i] < d_plane:
                # Synchronized boundary check using the rotated limits
                if not (x_min <= atom_u[i] <= x_max) or not (y_min <= atom_v[i] <= y_max):
                    continue
                    
                alpha_val = max(0.2, 1.0 - (distances[i] / d_plane))
                ax.scatter(
                    atom_u[i], atom_v[i], s=200, 
                    color=cpk_colors.get(element, "black"), 
                    edgecolors="black", linewidths=1.2, alpha=alpha_val, zorder=10
                )
                symb = Z_TO_SYMBOL.get(element, "X")
                ax.text(
                    atom_u[i], atom_v[i], symb, 
                    color="black" if symb == "H" else "white",
                    ha="center", va="center", fontweight="bold", fontsize=8, zorder=11
                )
                
        # --- DYNAMIC BOND MAPPING ---
        bonds = []
        num_atoms = len(real_points)
        for i in range(num_atoms):
            type_i = int(real_types[i])
            rad_i = cov_radii.get(type_i, default_radius)
            for j in range(i + 1, num_atoms):
                dist_3d = np.linalg.norm(real_points[i] - real_points[j])
                type_j = int(real_types[j])
                rad_j = cov_radii.get(type_j, default_radius) 
                bd_threshold = rad_i + rad_j + 0.6
                
                if 0.6 < dist_3d < bd_threshold and 0 not in {rad_i, rad_j}:
                    bonds.append((i, j))
                    
        for i, j in bonds:
            if distances[i] < d_plane and distances[j] < d_plane:
                avg_dist = (distances[i] + distances[j]) / 2.0
                alpha_val = max(0.1, 1.0 - (avg_dist / d_plane))
                ax.plot(
                    [atom_u[i], atom_u[j]], [atom_v[i], atom_v[j]], 
                    color="#d3d3d3", linewidth=3, linestyle="-", alpha=alpha_val, zorder=9
                )
                
        fig.tight_layout()
        canvas.draw()
     
    def plot_clicked(self):  # NICS iso Plot
        if not hasattr(self, 'global_control_pts') or self.global_control_pts is None:
            self.add_plane_clicked()
        
        self.fine_plane = None
        self.plotter.remove_actor("nics_slicing_plane")
        if "preview_plane_mesh" in self.plotter.renderer.actors:
            self.plotter.remove_actor("preview_plane_mesh")

        if self.mode == 'nics':
            # Retrieve the matching NICS isotropic values from the GUI pipeline
            # (Make sure self.data_nics_iso has the same length as nics_indices!)
            data_values = np.array(self.nics_iso)
            self.scalar_title = self.title_dict['nics']
        elif self.mode in {'rho_cube', 'mo_cube', 'esp_cube', 'molden'}:
            data_values = self.grid_data

        self.fine_plane, self.m_in, self.m_ax = self.plot_3d(self.grid_points, data_values, self.global_control_pts, self.scalar_title, self.type)

        ###

        self.mesh = self.plotter.add_mesh(
            self.fine_plane,
            scalars=self.scalar_title,
            cmap=self.c_map,
            opacity=self.opacity,  # Slightly transparent so the molecule remains visible through it
            smooth_shading=True,
            clim=[self.m_in, self.m_ax],          
            name="nics_slicing_plane",
            scalar_bar_args=self.sargs
        )
        self.plotter.scalar_bar.GetTitleTextProperty().SetColor(self.sb_text_color)
        self.plotter.scalar_bar.GetLabelTextProperty().SetColor(self.sb_text_color)
        self.plotter.render()
  
        self.plot_2d(self.atm_points, self.atm_types, self.fine_plane, self.scalar_title, self.ax_title)

    def plot_zz_clicked(self): # NICS zz Plot
        if not hasattr(self, 'global_control_pts') or self.global_control_pts is None:
            self.add_plane_clicked
        
        self.fine_plane = None
        self.scalar_title = None
        self.plotter.remove_actor("nics_slicing_plane")
        if "preview_plane_mesh" in self.plotter.renderer.actors:
            self.plotter.remove_actor("preview_plane_mesh")

        nics_points = self.grid_points
        real_points = self.atm_points
        real_types = self.atm_types
        # Retrieve the matching NICS isotropic values from the GUI pipeline
        # (Make sure self.data_nics_iso has the same length as nics_indices!)
        
        self.fine_plane, self.m_in, self.m_ax, self.scalar_title = self.plot_3d_zz(nics_points, self.tensor_list, self.global_control_pts)

        ###
        
        self.mesh = self.plotter.add_mesh(
            self.fine_plane,
            scalars=self.scalar_title,
            cmap=self.c_map,
            opacity=self.opacity,             # Slightly transparent so the molecule remains visible through it
            smooth_shading=True,
            clim=[self.m_in, self.m_ax],          
            name="nics_slicing_plane",
            scalar_bar_args=self.sargs
        )
        self.plotter.scalar_bar.GetTitleTextProperty().SetColor(self.sb_text_color)
        self.plotter.scalar_bar.GetLabelTextProperty().SetColor(self.sb_text_color)
        self.plotter.render()

        self.plot_2d(real_points, real_types, self.fine_plane, scalars=self.scalar_title, ax_title = "Out-of-Plane Shielding Contour (NICS_zz) [ppm]")

#### Mouse Event Handling     
    def keyPressEvent(self, event):
        # If no atoms are selected, a transformation makes no sense
        if not self.highlight_ids and getattr(self, 'active_control_point_idx', None) is None:
            super().keyPressEvent(event)
            return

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
                self.lineEdit.setText("ℹ️ Control Point 'C' Mode active")
                self._redraw_and_render(clear=True, reset=False)
                #return # <--- DIESES RETURN RETTET DIE AUSWAHL! Es blockiert jegliches Durchrutschen nach unten.

        # 2. Toggle axis locking (only when a mode is active)
        elif self.transform_mode in ['C']:
            if key == QtCore.Qt.Key_X:
                self.axis_lock = 'X'
                self.lineEdit.setText(f"ℹ️ {self.transform_mode} Mode: Locked to X-Axis")
            elif key == QtCore.Qt.Key_Y:
                self.axis_lock = 'Y'
                self.lineEdit.setText(f"ℹ️ {self.transform_mode} Mode: Locked to Y-Axis")
            elif key == QtCore.Qt.Key_Z:
                self.axis_lock = 'Z'
                self.lineEdit.setText(f"ℹ️ {self.transform_mode} Mode: Locked to Z-Axis")
                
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
                    self.lineEdit.setText("ℹ️ Plane orientation frozen. Ready for Plotting")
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
                
                    self.lineEdit.setText("ℹ️ Plane editing canceled.")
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
            self._redraw_and_render(clear=True, reset=False)
            return # MANDATORY: prevents the following molecule-move block from running!
 
        else:
            return

# =============================================================================
# ORBVISTA 2D-SLICING INTERFACE & DYNAMIC SCALING ENGINE
# =============================================================================
# This module provides a high-performance "Molecular CT" interface that allows
# users to freely manipulate a 2D cutting plane through 3D quantum chemical grids
# (including MO wavefunctions, electron densities, spin densities, and ESP fields).
#
# CORE CONTROLS & RENDERING PIPELINE:
# 1. Plane Manipulation: Users can actively position the cutting plane in 3D space 
#    by picking 3 reference atoms (Double-Click clears tags) or dragging the pink 
#    control points. The "show control pts" checkbox toggles widget visibility 
#    to ensure a clean canvas for high-quality figure exports.
#
# 2. Real-Time Probing: Volumetric data is sliced on-the-fly using a lightning-fast
#    scipy RegularGridInterpolator, yielding fluid 2D and 3D frame updates (< 1 ms).
#
# INTERLOCKING SCALARS & COLORBAR SCALING ENGINE:
# To balance the massive numerical contrast between atomic cores and valence spaces,
# the interface implements a dual-mode dynamic clipping and manual override system:
#
# - Autoscale Enabled: 
#   Automatically updates the "Min Value" and "Max Value" text fields at every 
#   slice displacement. 
#   * For Electron Density (RHO): Applies an upper percentile filter to flatten 
#     nuclear peaks and dynamically resolve chemical bonds.
#   * Failsafe Guard: Enforces a strict asymmetric constraint (m_in < m_ax). If an 
#     ESP percentile falls below the global minimum, it is automatically corrected 
#     to prevent rendering crashes in Matplotlib and VTK.
#
# - Autoscale Disabled: 
#   Freezes the color scale boundaries. The values inside "Min Value" and "Max Value" 
#   freeze and act as static threshold overrides, enabling rigorous side-by-side 
#   visual comparison of different molecular systems using an identical color profile.
#
# CORE CLIP (%) FUNCTIONALITY & MATHEMATICAL ENGINE:
# - Purpose: 
#   The "Core Clip (%)" spinbox provides a surgical filtering mechanic specifically 
#   designed for Electrostatic Potentials (ESP). Near the 
#   atomic centers, the positive nuclear charge spikes sharply towards infinity, 
#   completely overwhelming the color gradients of the chemical valence environment.
#
# - Mathematical Method (Percentile Filtering & Plateau Clipping):
#   Instead of discarding high values or setting them bluntly to zero (which would 
#   produce unphysical dark holes inside the atomic centers), OrbVista leverages a 
#   two-stage NumPy statistical optimization:
#   
#   1. Threshold Estimation: The spinbox value defines a strict statistical rank 
#      via 'np.percentile(values_on_plane, clip)'. For example, a clip setting of 
#      65% computes the threshold below which 65% of all active slice points reside, 
#      effectively shifting the colorbar's upper bound down into the valence region.
#
#   2. Plateau Clipping: The computed percentile is fed directly into 'np.clip()'. 
#      Every spatial coordinate exceeding this upper threshold is safely capped 
#      (flattened into a homogeneous color plateau matching the maximum red scale). 
#      This preserves the visual integrity of the atomic spheres while spreading 
#      the remaining color gradient across the subtle electrophilic/nucleophilic 
#      outer binding zones with maximum visual contrast.
#
# EXPORT EXTENSIONS (Context Menu):
# Supports immediate high-resolution PNG image captures. The backend architecture 
# is structured for seamless plug-in upgrades to POV-Ray, Blender scene exports, 
# and volumetric standard Gaussian CUBE file conversions.
# =============================================================================
