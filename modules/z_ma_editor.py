from PySide6 import QtWidgets, QtCore
from modules.output_parser import ( zmatrix_to_cartesian )
import re
from modules.z_ma_editor_win import Ui_Form
import numpy as np

class z_ma_editor(QtWidgets.QDialog, Ui_Form):
    editor_closed = QtCore.Signal() # closing signal ( 'x', Escape...)
    def __init__(self, parent, zma_text, atom_0, atom_1, atom_2, local_indices = None ):
        super().__init__(parent)
        self.setupUi(self) #

        self.local_indices = local_indices

        if self.local_indices is not None:
            self.setWindowTitle("Local Bq Z-Matrix Editor")
        else:
            self.setWindowTitle("Z-Matrix Editor") 

        self.atom_0 = atom_0
        self.atom_1 = atom_1
        self.atom_2 = atom_2
        
        # 1. Embed the grid layout directly into the scroll area matrix_container
        self.grid_layout = QtWidgets.QGridLayout(self.matrix_container)
        self.grid_layout.setSpacing(4)
        self.grid_layout.setContentsMargins(5, 5, 5, 5)
        
        # List of QLineEdit-Objectes: [[QLineEdit, QLineEdit, ...], ...]
        self.grid_widgets = []
        
        # 2. Populate the grid dynamically with the MOPAC rows
        self.populate_grid(zma_text)
        
        self.apply.clicked.connect(self.apply_clicked)

    def populate_grid(self, zma_text):
        lines = zma_text.splitlines()
        
        # Add table headers for orientation
        headers = ["No.", "Sym", "r (Å)", "F", "theta (°)", "F", "phi (°)", "F", "Ref_r", "Ref_theta", "Ref_phi"]
        for col_idx, text in enumerate(headers):
            lbl = QtWidgets.QLabel(text)
            # Bold text and centered in PySide6
            font = lbl.font()
            font.setBold(True)
            lbl.setFont(font)
            lbl.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            self.grid_layout.addWidget(lbl, 0, col_idx)

        # Loop over the data rows of the Z-matrix
        for row_idx, line in enumerate(lines):
            tokens = line.strip().split()
            if len(tokens) == 0:
                continue
                
            row_inputs = []
            grid_row = row_idx + 1 # +1 because of the header in row 0

            if self.local_indices:
                # use global Numbers
                no_label = QtWidgets.QLabel(f"{self.local_indices[row_idx]}")
            else:
                # IMPORTANT: use real 0-based numbering
                no_label = QtWidgets.QLabel(f"{row_idx}")
            no_label.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            no_label.setStyleSheet("font-weight: bold; color: #555555; min-width: 30px; max-width: 30px;")
            self.grid_layout.addWidget(no_label, grid_row, 0)

            # Generate 10 Columns (MOPAC Standard)
            for m_col in range(10):
                val_text = tokens[m_col] if m_col < len(tokens) else "0"
                # Translate local 1-based MOPAC references (cols 7, 8, 9) to global atom indices for display
                if m_col in (7, 8, 9):
                    try:
                        ref_val = int(val_text)
                        if ref_val > 0:
                            if self.local_indices is not None:
                                if ref_val <= len(self.local_indices):
                                    val_text = str(self.local_indices[ref_val - 1])
                            else:
                                val_text = str(ref_val - 1)
                        else:
                            val_text = "0"
                    except ValueError:
                        pass
                
                edit = QtWidgets.QLineEdit(val_text)
                
                # Real column index in the QGridLayout is m_col + 1
                col_idx = m_col + 1
                
                # --- FORMAT-STRUKTUR (Verschoben um +1) ---
                if col_idx == 2 or col_idx == 4 or col_idx == 6:  # r, theta, phi
                    w = 75
                    edit.setAlignment(QtCore.Qt.AlignmentFlag.AlignLeft)
                    align_css = "text-align: left;"
                elif col_idx == 1:                                # Sym
                    w = 45
                    edit.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
                    align_css = "text-align: center;"
                else:                                             # Flags und Referenzen
                    w = 35
                    edit.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
                    align_css = "text-align: center;"

                # The initial default stylesheet (white with exact CSS width)
                edit.setStyleSheet(
                    f"background-color: #FFFFFF; color: #000000; font-weight: normal; "
                    f"border: 1px solid #CCCCCC; min-width: {w}px; max-width: {w}px; {align_css}"
                )
                
                # --- EVENT FOR ATOM HIGHLIGHTING ON RE-CLICK ---
                edit.installEventFilter(self)
                edit.setProperty("atom_index", row_idx)
                edit.setProperty("column_index", col_idx)

                if col_idx == 2 or col_idx == 4 or col_idx == 6 :
                    edit.textEdited.connect(self.trigger_live_geometry_update)

                # Lock reference rows 1-3 in local Bq mode so only row 4 (Bq) is editable
                if self.local_indices is not None and row_idx < 3:
                    edit.setReadOnly(True)
                    edit.setStyleSheet(
                        f"background-color: #EFEFEF; color: #555555; font-weight: normal; "
                        f"border: 1px solid #CCCCCC; min-width: {w}px; max-width: {w}px; {align_css}"
                    )

                self.grid_layout.addWidget(edit, grid_row, col_idx)
                row_inputs.append(edit)
                
            self.grid_widgets.append(row_inputs)

        # Push the elements upward if the window is larger than the table
        self.grid_layout.addItem(QtWidgets.QSpacerItem(20, 40, QtWidgets.QSizePolicy.Policy.Minimum, QtWidgets.QSizePolicy.Policy.Expanding), len(lines) + 1, 0)

    # The PySide6 event filter captures focus when the user clicks into a field
    def eventFilter(self, obj, event):
        if event.type() == QtCore.QEvent.Type.FocusIn:
            row_idx = obj.property("atom_index")
            col_idx = obj.property("column_index")
            
            if row_idx is not None and col_idx is not None:
                # -------------------------------------------------------------
                # STEP 1: TOTAL RESET (Preserve locked color for rows 0-2 in local mode)
                # -------------------------------------------------------------
                self.parent().highlight_ids = []       
                self.parent().rosa_highlight_ids = []  
                self.parent().green_highlight_ids = [] 
                self.parent().cyan_highlight_ids = []  
                
                for r_idx, r_inputs in enumerate(self.grid_widgets):
                    is_locked = (self.local_indices is not None and r_idx < 3)
                    bg_col = "#EFEFEF" if is_locked else "#FFFFFF"
                    txt_col = "#555555" if is_locked else "#000000"
                    
                    for c_idx, edit_widget in enumerate(r_inputs):
                        real_c = c_idx + 1
                        w = 75 if real_c in [2, 4, 6] else (45 if real_c == 1 else 35)
                        edit_widget.setStyleSheet(
                            f"background-color: {bg_col}; color: {txt_col}; font-weight: normal; "
                            f"border: 1px solid #CCCCCC; min-width: {w}px; max-width: {w}px;"
                        )

                # -------------------------------------------------------------
                # STEP 2: YELLOW HIGHLIGHTING (Only index 0 = symbol column!)
                # -------------------------------------------------------------
                global_atom_id = self.local_indices[row_idx] if self.local_indices is not None else row_idx
                self.parent().highlight_ids = [global_atom_id]
                
                current_row_widgets = self.grid_widgets[row_idx]
                current_row_widgets[0].setStyleSheet(
                    "background-color: #FFFF99; color: #000000; font-weight: bold; "
                    "border: 1px solid #DADA32; min-width: 45px; max-width: 45px;"
                )

                # -------------------------------------------------------------
                # STEP 3: READ REFERENCES (0-based global indices) & HIGHLIGHT
                # -------------------------------------------------------------
                try:
                    text_r     = current_row_widgets[7].text().strip()
                    text_theta = current_row_widgets[8].text().strip()
                    text_phi   = current_row_widgets[9].text().strip()

                    ref_r     = int(text_r)     if (row_idx >= 1 and text_r.isdigit()) else -1
                    ref_theta = int(text_theta) if (row_idx >= 2 and text_theta.isdigit()) else -1
                    ref_phi   = int(text_phi)   if (row_idx >= 3 and text_phi.isdigit()) else -1
                    
                    # --- CASE A: Focus on distance 'r' or its flag (col 2 or 3) ---
                    if col_idx == 2 or col_idx == 3:
                        if ref_r >= 0:
                            self.parent().rosa_highlight_ids = [ref_r]
                            current_row_widgets[7].setStyleSheet(
                                "background-color: #FFCCFF; color: #000000; font-weight: bold; "
                                "border: 1px solid #DA32B0; min-width: 35px; max-width: 35px;"
                            )

                    # --- CASE B: Focus on angle 'theta' or its flag (col 4 or 5) ---
                    elif col_idx == 4 or col_idx == 5:
                        if ref_r >= 0:
                            self.parent().rosa_highlight_ids = [ref_r]
                            current_row_widgets[7].setStyleSheet(
                                "background-color: #FFCCFF; color: #000000; font-weight: normal; "
                                "min-width: 35px; max-width: 35px; border: 1px solid #CCCCCC;"
                            )
                        if ref_theta >= 0:
                            self.parent().cyan_highlight_ids = [ref_theta]
                            current_row_widgets[8].setStyleSheet(
                                "background-color: #CCFFFF; color: #000000; font-weight: bold; "
                                "border: 1px solid #0FF1EA; min-width: 35px; max-width: 35px;"
                            )

                    # --- CASE C: Focus on dihedral 'phi' or its flag (col 6 or 7) ---
                    elif col_idx == 6 or col_idx == 7:
                        if ref_r >= 0:
                            self.parent().rosa_highlight_ids = [ref_r]
                            current_row_widgets[7].setStyleSheet(
                                "background-color: #FFCCFF; color: #000000; font-weight: normal; "
                                "min-width: 35px; max-width: 35px; border: 1px solid #CCCCCC;"
                            )
                        if ref_theta >= 0:
                            self.parent().cyan_highlight_ids = [ref_theta]
                            current_row_widgets[8].setStyleSheet(
                                "background-color: #CCFFFF; color: #000000; font-weight: normal; "
                                "min-width: 35px; max-width: 35px; border: 1px solid #CCCCCC;"
                            )
                        if ref_phi >= 0:
                            self.parent().green_highlight_ids = [ref_phi]
                            current_row_widgets[9].setStyleSheet(
                                "background-color: #CCFFCC; color: #000000; font-weight: bold; "
                                "border: 1px solid #32DA32; min-width: 35px; max-width: 35px;"
                            )
                        
                except Exception as e:
                    print(f"Error in shifted grid parser: {e}")
                
                # Synchronous 3D rebuild of the molecule
                self.parent()._redraw_and_render(self.parent().data_, reset=False)
                
        return super().eventFilter(obj, event)

    def trigger_live_geometry_update(self):
        """
        Reads the grid live on every keystroke and 
        updates the 3D molecule in the main window immediately!
        """
        zmat_structure = []
        
        for r_idx, row_inputs in enumerate(self.grid_widgets):
            try:
                sym = row_inputs[0].text().upper()
                match = re.match(r"([A-Z]+)", sym)
                if match:
                    sym = match.group(1)
                
                # Read displayed 0-based global indices from columns 7, 8, 9
                raw_ref_r     = int(row_inputs[7].text()) if row_inputs[7].text().isdigit() else -1
                raw_ref_theta = int(row_inputs[8].text()) if row_inputs[8].text().isdigit() else -1
                raw_ref_phi   = int(row_inputs[9].text()) if row_inputs[9].text().isdigit() else -1

                # Translate back to 1-based local row indices for zmatrix_to_cartesian
                if self.local_indices is not None:
                    ref_r     = (self.local_indices.index(raw_ref_r) + 1)     if (r_idx >= 1 and raw_ref_r in self.local_indices) else 0
                    ref_theta = (self.local_indices.index(raw_ref_theta) + 1) if (r_idx >= 2 and raw_ref_theta in self.local_indices) else 0
                    ref_phi   = (self.local_indices.index(raw_ref_phi) + 1)   if (r_idx >= 3 and raw_ref_phi in self.local_indices) else 0
                else:
                    ref_r     = (raw_ref_r + 1)     if (r_idx >= 1 and raw_ref_r >= 0) else 0
                    ref_theta = (raw_ref_theta + 1) if (r_idx >= 2 and raw_ref_theta >= 0) else 0
                    ref_phi   = (raw_ref_phi + 1)   if (r_idx >= 3 and raw_ref_phi >= 0) else 0

                atom_entry = {
                    "sym": sym,
                    "r": float(row_inputs[1].text()) if row_inputs[1].text() else 0.0,
                    "theta": float(row_inputs[3].text()) if row_inputs[3].text() else 0.0,
                    "phi": float(row_inputs[5].text()) if row_inputs[5].text() else 0.0,
                    "ref_r": ref_r,
                    "ref_theta": ref_theta,
                    "ref_phi": ref_phi
                }
                zmat_structure.append(atom_entry)
            except ValueError:
                return
                
        new_cart_coords = zmatrix_to_cartesian(zmat_structure, self.atom_0, self.atom_1, self.atom_2)

        self.parent().check_temp_key()
        step_id = self.parent().id
        
        if self.local_indices is not None:
            # Update ONLY the 4 selected atoms (3 anchors + 1 Bq dummy atom)
            for local_i, global_i in enumerate(self.local_indices):
                self.parent().data_.atom_points[step_id][global_i] = new_cart_coords[local_i]
                self.parent().dataset_dict[self.parent().data_.name].atom_points[step_id][global_i] = new_cart_coords[local_i]
        else:
            self.parent().data_.atom_points[step_id] = new_cart_coords
            self.parent().dataset_dict[self.parent().data_.name].atom_points[step_id] = new_cart_coords
        
        self.parent()._redraw_and_render(self.parent().data_, reset=False)

    def apply_clicked(self):
        zmat_structure = []
        
        for r_idx, row_inputs in enumerate(self.grid_widgets):
            try:
                sym = row_inputs[0].text().upper()
                match = re.match(r"([A-Z]+)", sym)
                if match:
                    sym = match.group(1)
                
                raw_ref_r     = int(row_inputs[7].text()) if row_inputs[7].text().isdigit() else -1
                raw_ref_theta = int(row_inputs[8].text()) if row_inputs[8].text().isdigit() else -1
                raw_ref_phi   = int(row_inputs[9].text()) if row_inputs[9].text().isdigit() else -1

                if self.local_indices is not None:
                    ref_r     = (self.local_indices.index(raw_ref_r) + 1)     if (r_idx >= 1 and raw_ref_r in self.local_indices) else 0
                    ref_theta = (self.local_indices.index(raw_ref_theta) + 1) if (r_idx >= 2 and raw_ref_theta in self.local_indices) else 0
                    ref_phi   = (self.local_indices.index(raw_ref_phi) + 1)   if (r_idx >= 3 and raw_ref_phi in self.local_indices) else 0
                else:
                    ref_r     = (raw_ref_r + 1)     if (r_idx >= 1 and raw_ref_r >= 0) else 0
                    ref_theta = (raw_ref_theta + 1) if (r_idx >= 2 and raw_ref_theta >= 0) else 0
                    ref_phi   = (raw_ref_phi + 1)   if (r_idx >= 3 and raw_ref_phi >= 0) else 0

                atom_entry = {
                    "sym": sym,
                    "r": float(row_inputs[1].text()),
                    "theta": float(row_inputs[3].text()),
                    "phi": float(row_inputs[5].text()),
                    "ref_r": ref_r,
                    "ref_theta": ref_theta,
                    "ref_phi": ref_phi
                }
                zmat_structure.append(atom_entry)

                for col_idx, edit_widget in enumerate(row_inputs):
                    edit_widget.removeEventFilter(self)
                    real_col = col_idx + 1
                    if real_col in (2, 4, 6):
                        try:
                            edit_widget.textEdited.disconnect(self.trigger_live_geometry_update)
                        except (RuntimeError, TypeError):
                            pass

            except ValueError:
                QtWidgets.QMessageBox.warning(self, "Input Error", "Invalid numbers detected in the grid!")
                return
                
        local_new_coords = zmatrix_to_cartesian(zmat_structure, self.atom_0, self.atom_1)

        if self.local_indices is not None:
            step_id = self.parent().id
            full_coords = np.copy(self.parent().data_.atom_points[step_id])
            for local_i, global_i in enumerate(self.local_indices):
                full_coords[global_i] = local_new_coords[local_i]
            self.new_points = full_coords

            # Format the BatchMol Z-Matrix definition line from row 4 (index 3, the Bq atom)
            bq_row = self.grid_widgets[3]
            g_ref_r     = int(bq_row[7].text())
            g_ref_theta = int(bq_row[8].text())
            g_ref_phi   = int(bq_row[9].text())
            r_val       = float(bq_row[1].text())
            theta_val   = float(bq_row[3].text())
            phi_val     = float(bq_row[5].text())

            self.local_zmat_line = {}
            self.local_zmat_line[0] = {
                'ref_r': g_ref_r,
                'ref_theta': g_ref_theta,
                'ref_phi': g_ref_phi,
                'r': r_val,
                'theta': theta_val,
                'phi': phi_val
            }

            #self.batchmol_zmat_line = f"{g_ref_r}, {g_ref_theta}, {g_ref_phi}, {r_val:.4f}, {theta_val:.2f}, {phi_val:.2f}"
            #QtWidgets.QApplication.clipboard().setText(self.batchmol_zmat_line)
        else:
            self.new_points = local_new_coords

        self.accept()

    def closeEvent(self, event):  # terminate via (x)
        for row_inputs in self.grid_widgets:
            for edit_widget in row_inputs:
                try:
                    edit_widget.removeEventFilter(self)
                except RuntimeError:
                    pass
        self.editor_closed.emit()  # informs main window
        super().closeEvent(event)

    def reject(self):  # ESCAPE
        self.close()
