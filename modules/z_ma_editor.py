from PySide6 import QtWidgets, QtCore
from modules.output_parser import ( zmatrix_to_cartesian )
import re
from modules.z_ma_editor_win import Ui_Form

class z_ma_editor(QtWidgets.QDialog, Ui_Form):
    def __init__(self, parent, zma_text, atom_0, atom_1):
        super().__init__(parent)
        self.setupUi(self) #
        self.setWindowTitle("Z-Matrix Editor") 

        self.atom_0 = atom_0
        self.atom_1 = atom_1
        
        # 1. Embed the grid layout directly into the scroll area matrix_container
        self.grid_layout = QtWidgets.QGridLayout(self.matrix_container)
        self.grid_layout.setSpacing(4)
        self.grid_layout.setContentsMargins(5, 5, 5, 5)
        
        # Hier speichern wir die QLineEdit-Objekte: [[QLineEdit, QLineEdit, ...], ...]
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

            # IMPORTANT: numbering is 1-based for chemists, but corresponds to row_idx + 1
            no_label = QtWidgets.QLabel(f"{row_idx + 1}")
            no_label.setAlignment(QtCore.Qt.AlignmentFlag.AlignCenter)
            no_label.setStyleSheet("font-weight: bold; color: #555555; min-width: 30px; max-width: 30px;")
            self.grid_layout.addWidget(no_label, grid_row, 0)
            
            # Wir generieren exakt 10 Spalten (MOPAC-Standard)
            # Wir generieren nun die restlichen 10 editierbaren Spalten ab Index 1
            for m_col in range(10):
                val_text = tokens[m_col] if m_col < len(tokens) else "0"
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
                # STEP 1: TOTAL RESET (set all edited cells back to white)
                # -------------------------------------------------------------
                self.parent().highlight_ids = []       
                self.parent().rosa_highlight_ids = []  
                self.parent().green_highlight_ids = [] 
                self.parent().cyan_highlight_ids = []  
                
                for r_inputs in self.grid_widgets:
                    for c_idx, edit_widget in enumerate(r_inputs):
                        # c_idx is the index in row_inputs (0 to 9). The real column index in the grid is c_idx + 1
                        real_c = c_idx + 1
                        w = 75 if real_c in [2, 4, 6] else (45 if real_c == 1 else 35)
                        edit_widget.setStyleSheet(
                            f"background-color: #FFFFFF; color: #000000; font-weight: normal; "
                            f"border: 1px solid #CCCCCC; min-width: {w}px; max-width: {w}px;"
                        )

                # -------------------------------------------------------------
                # STEP 2: YELLOW HIGHLIGHTING (symbol field on real column 1, index 0)
                # -------------------------------------------------------------
                self.parent().highlight_ids = [row_idx]
                current_row_widgets = self.grid_widgets[row_idx]
                current_row_widgets[0].setStyleSheet(
                    "background-color: #FFFF99; color: #000000; font-weight: bold; "
                    "border: 1px solid #DADA32; min-width: 45px; max-width: 45px;"
                )

                # -------------------------------------------------------------
                # STEP 3: READ REFERENCES & HIGHLIGHT THEM IN PARALLEL
                # -------------------------------------------------------------
                try:
                    # Index-sicherer Zugriff auf die Widgets der Referenzen (Index 7, 8, 9 in der Liste!)
                    text_r     = current_row_widgets[7].text().strip()
                    text_theta = current_row_widgets[8].text().strip()
                    text_phi   = current_row_widgets[9].text().strip()

                    ref_r     = int(text_r) - 1 if text_r.isdigit() else -1
                    ref_theta = int(text_theta) - 1 if text_theta.isdigit() else -1
                    ref_phi   = int(text_phi) - 1 if text_phi.isdigit() else -1
                    
                    # --- FALL A: Fokus auf Abstand 'r' oder dessen Flag (Reale Spalte 2 oder 3) ---
                    if col_idx == 2 or col_idx == 3:
                        if ref_r >= 0:
                            self.parent().rosa_highlight_ids = [ref_r]
                            # Column 7 (index 7) is highlighted pink and bold
                            current_row_widgets[7].setStyleSheet(
                                "background-color: #FFCCFF; color: #000000; font-weight: bold; "
                                "border: 1px solid #DA32B0; min-width: 35px; max-width: 35px;"
                            )

                    # --- FALL B: Fokus auf Winkel 'theta' oder dessen Flag (Reale Spalte 4 oder 5) ---
                    elif col_idx == 4 or col_idx == 5:
                        if ref_r >= 0:
                            self.parent().rosa_highlight_ids = [ref_r]
                            current_row_widgets[7].setStyleSheet("background-color: #FFCCFF; color: #000000; font-weight: normal; min-width: 35px; max-width: 35px; border: 1px solid #CCCCCC;")
                        if ref_theta >= 0:
                            self.parent().cyan_highlight_ids = [ref_theta]
                            # Column 8 (index 8) is highlighted cyan and bold
                            current_row_widgets[8].setStyleSheet(
                                "background-color: #CCFFFF; color: #000000; font-weight: bold; "
                                "border: 1px solid #0FF1EA; min-width: 35px; max-width: 35px;"
                            )

                    # --- FALL C: Fokus auf Dieder 'phi' oder dessen Flag (Reale Spalte 6 oder 7) ---
                    elif col_idx == 6 or col_idx == 7:
                        if ref_r >= 0:
                            self.parent().rosa_highlight_ids = [ref_r]
                            current_row_widgets[7].setStyleSheet("background-color: #FFCCFF; color: #000000; font-weight: normal; min-width: 35px; max-width: 35px; border: 1px solid #CCCCCC;")
                        if ref_theta >= 0:
                            self.parent().cyan_highlight_ids = [ref_theta]
                            current_row_widgets[8].setStyleSheet("background-color: #CCFFFF; color: #000000; font-weight: normal; min-width: 35px; max-width: 35px; border: 1px solid #CCCCCC;")
                        if ref_phi >= 0:
                            self.parent().green_highlight_ids = [ref_phi]
                            # Column 9 (index 9) is highlighted green and bold
                            current_row_widgets[9].setStyleSheet(
                                "background-color: #CCFFCC; color: #000000; font-weight: bold; "
                                "border: 1px solid #32DA32; min-width: 35px; max-width: 35px;"
                            )
                        
                except Exception as e:
                    print(f"Error in shifted grid parser: {e}")
                
                # Synchronous 3D rebuild of the molecule
                self.parent()._redraw_and_render(self.parent().data_)
                
        return super().eventFilter(obj, event)

    def trigger_live_geometry_update(self):
        """
        Reads the grid live on every keystroke and 
        updates the 3D molecule in the main window immediately!
        """
        zmat_structure = []
        
        for row_inputs in self.grid_widgets:
            try:
                sym = row_inputs[1].text().upper()
                match = re.match(r"([A-Z]+)", sym)
                if match:
                    sym = match.group(1)
                
                atom_entry = {
                    "sym": sym,
                    "r": float(row_inputs[1].text()) if row_inputs[1].text() else 0.0,
                    "theta": float(row_inputs[3].text()) if row_inputs[3].text() else 0.0,
                    "phi": float(row_inputs[5].text()) if row_inputs[5].text() else 0.0,
                    "ref_r": int(row_inputs[7].text()) if row_inputs[7].text().isdigit() else 0,
                    "ref_theta": int(row_inputs[8].text()) if row_inputs[8].text().isdigit() else 0,
                    "ref_phi": int(row_inputs[9].text()) if row_inputs[9].text().isdigit() else 0
                }
                zmat_structure.append(atom_entry)
            except ValueError:
                # We ignore incomplete numbers (e.g. when the user is typing a minus sign or a decimal point)
                # in live mode to prevent crashes while typing!
                return
                
        # Perform the mathematical triad conversion
        new_cart_coords = zmatrix_to_cartesian(zmat_structure, self.atom_0, self.atom_1)

        self.parent().check_temp_key()
        # Die neuen Punkte direkt in die laufende Datenstruktur der Haupt-GUI pushen
        self.parent().data_.atom_points[self.parent().id] = new_cart_coords
        self.parent().dataset_dict[self.parent().data_.name].atom_points[self.parent().id] = new_cart_coords
        
        # Den 3D-Viewer sofort live updaten!
        self.parent()._redraw_and_render(self.parent().data_)

    def apply_clicked(self):
        zmat_structure = []
        
        for row_inputs in self.grid_widgets:
            try:
                sym = row_inputs[0].text().upper()
                match = re.match(r"([A-Z]+)", sym)
                if match: sym = match.group(1)
                
                atom_entry = {
                    "sym": sym,
                    "r": float(row_inputs[1].text()),      # Index 1: r (Spalte 2)
                    "theta": float(row_inputs[3].text()),  # Index 3: theta (Spalte 4)
                    "phi": float(row_inputs[5].text()),    # Index 5: phi (Spalte 6)
                    "ref_r": int(row_inputs[7].text()),    # Index 7: Ref_r
                    "ref_theta": int(row_inputs[8].text()),# Index 8: Ref_theta
                    "ref_phi": int(row_inputs[9].text())   # Index 9: Ref_phi
                }
                zmat_structure.append(atom_entry)

                # DISCONNECT FIX: disconnect exactly according to the real grid columns!
                for col_idx, edit_widget in enumerate(row_inputs):
                    edit_widget.removeEventFilter(self)
                    
                    real_col = col_idx + 1 # Real column number in the QGridLayout
                    if real_col == 2 or real_col == 4 or real_col == 6:
                        try:
                            edit_widget.textEdited.disconnect(self.trigger_live_geometry_update)
                        except (RuntimeError, TypeError):
                            pass

            except ValueError:
                QtWidgets.QMessageBox.warning(self, "Input Error", "Invalid numbers detected in the grid!")
                return
                
        self.new_points = zmatrix_to_cartesian(zmat_structure, self.atom_0, self.atom_1)
        self.accept()
