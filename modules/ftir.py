from PySide6.QtWidgets import QDialog, QVBoxLayout, QHBoxLayout, QLabel, QComboBox, QDoubleSpinBox, QDialogButtonBox
from modules.class_mpl_canvas import MplCanvas
from PySide6 import QtCore
import numpy as np
from PySide6.QtGui import QColor

class IRSpecDialog(QDialog):
    def __init__(self, parent, data_object, context_menu_handler, pick_handler):
        super().__init__(parent)
        self.setWindowTitle("Simulated FTIR Spectrum Analysis")
        self.setMinimumSize(850, 600)

        # === Object is destroyed after closing ===
        self.setAttribute(QtCore.Qt.WidgetAttribute.WA_DeleteOnClose)
        
        self.main_app = parent
        self.data_ = data_object

        # Create the main vertical layout
        main_layout = QVBoxLayout(self)
        main_layout.setContentsMargins(10, 10, 10, 10)

        # =====================================================================
        # 1. DYNAMIC CONTROL BAR (Replaces the widgets from your main GUI)
        # =====================================================================
        control_layout = QHBoxLayout()
        
        # Y-Axis Selection
        control_layout.addWidget(QLabel("Y-Axis:"))
        self.ftir_y_axis = QComboBox(self)
        self.ftir_y_axis.addItems(["Absorbance", "Transmittance"])
        control_layout.addWidget(self.ftir_y_axis)
        
        # X-Axis Selection
        control_layout.addWidget(QLabel("X-Axis:"))
        self.ftir_x_axis = QComboBox(self)
        self.ftir_x_axis.addItems(["Wavenumber", "Wavelength"])
        control_layout.addWidget(self.ftir_x_axis)
        
        # Shape (Gaussian/Lorentzian)
        control_layout.addWidget(QLabel("Shape (G/L):"))
        self.ftir_shape = QDoubleSpinBox(self)
        self.ftir_shape.setRange(0.0,  1.0)
        self.ftir_shape.setSingleStep(0.1)
        self.ftir_shape.setValue(0.9)
        control_layout.addWidget(self.ftir_shape)
        
        # FWHM Broadening
        control_layout.addWidget(QLabel("FWHM:"))
        self.ftir_fwhm = QDoubleSpinBox(self)
        self.ftir_fwhm.setRange(1.0, 500.0)
        self.ftir_fwhm.setSingleStep(5.0)
        self.ftir_fwhm.setValue(20.0)
        control_layout.addWidget(self.ftir_fwhm)
        
        main_layout.addLayout(control_layout)

        # =====================================================================
        # 2. MATPLOTLIB CANVAS EMBEDDING
        # =====================================================================
        # Re-use your custom MplCanvas class
        self.canvas = MplCanvas(self)
        ax = self.canvas.axes
        
        # Apply your exact scientific y-axis/x-axis formatters from __init__
        from matplotlib.ticker import ScalarFormatter
        y_fmt = ScalarFormatter(useOffset=True)
        y_fmt.set_scientific(True)
        y_fmt.set_powerlimits((0, 0)) 
        ax.yaxis.set_major_formatter(y_fmt)
        
        x_fmt = ScalarFormatter(useOffset=False)
        x_fmt.set_scientific(False)
        ax.xaxis.set_major_formatter(x_fmt)
        
        main_layout.addWidget(self.canvas)

        # =====================================================================
        # 3. HOOK UP OBSERVERS & MENUS (Maintains context menu and picking)
        # =====================================================================
        # Re-bind the click picker for matching step picking
        self.canvas.mpl_connect('pick_event', pick_handler)
        
        # Map the custom right-click context menu policy
        self.canvas.setContextMenuPolicy(QtCore.Qt.CustomContextMenu)
        self.canvas.customContextMenuRequested.connect(self._on_context_menu_requested)

        # Connect the control triggers to update the plot on user change
        self.ftir_x_axis.currentTextChanged.connect(self.draw_ftir)
        self.ftir_y_axis.currentTextChanged.connect(self.draw_ftir)
        self.ftir_shape.valueChanged.connect(self.draw_ftir)
        self.ftir_fwhm.valueChanged.connect(self.draw_ftir)

        # Render the initial plot
        self.draw_ftir()

    def _on_context_menu_requested(self, pos):
        """
        Intercepts the right-click on the dialog canvas and forwards it 
        to the main application's menu handler with the correct position.
        """
        # We forward the request to your existing main application menu handler.
        # We pass 'self.canvas' so your menu knows exactly which canvas was clicked!
        if hasattr(self.main_app, 'show_2d_menu'):
            self.main_app.show_2d_menu(pos, active_canvas=self.canvas)

    def get_ftir_data(self):
        """ Reuses your exact math block from the main code. """
        freq = self.data_.frequencies  
        intensities = self.data_.intensities 
        
        if isinstance(intensities, list) and len(intensities) > 0:
            if isinstance(intensities[0], list): intensities = intensities[0]
        if isinstance(freq, list) and len(freq) > 0:
            if isinstance(freq[0], list): freq = freq[0]    
        
        gamma = self.ftir_fwhm.value()  
        w_gauss = self.ftir_shape.value()
        y_mode = self.ftir_y_axis.currentText() 
        x_mode = self.ftir_x_axis.currentText() 
        
        if x_mode == "Wavelength": x = np.linspace(1.5, 25, 2000)
        else: x = np.linspace(200, 4000, 2000)
        y = np.zeros_like(x)
        
        def lorentz_normiert(x, x0, fwhm):
            return (1 / np.pi) * (0.5 * fwhm) / ((x - x0)**2 + (0.5 * fwhm)**2)
        def gauss_normiert(x, x0, fwhm):
            sigma = fwhm / (2 * np.sqrt(2 * np.log(2)))
            return (1 / (sigma * np.sqrt(2 * np.pi))) * np.exp(-((x - x0)**2) / (2 * sigma**2))
        
        if x_mode == "Wavelength":
            for x0, a in zip(freq, intensities):
                x0_wl = 10000.0 / x0
                gamma_wl = (10000.0 / (x0**2)) * gamma
                y += w_gauss * a * gauss_normiert(x, x0_wl, gamma_wl) + (1 - w_gauss) * a * lorentz_normiert(x, x0_wl, gamma_wl)
        else:
            for x0, a in zip(freq, intensities):
                y += w_gauss * a * gauss_normiert(x, x0, gamma) + (1 - w_gauss) * a * lorentz_normiert(x, x0, gamma)
        
        if y_mode == "Transmittance": y = 10**(-y)
        return x, y, x_mode, y_mode, gamma, w_gauss

    def draw_ftir(self):  
        """ Reuses your exact dynamic theming and axis rules. """
        x, y, x_mode, y_mode, _, _ = self.get_ftir_data()
        ax = self.canvas.axes 
        ax.clear() 

        # Theme color extraction
        bg_color_rgba = self.canvas.figure.get_facecolor()
        current_qcolor = QColor.fromRgbF(*bg_color_rgba)
        text_color = "black" if self.main_app.is_color_light(current_qcolor) else "white"      

        active_line_color = getattr(self.main_app, 'ftir_line_color', "#FF2600EA")
        ax.plot(x, y, '-', color=active_line_color, linewidth=1.5, picker=True, pickradius=5)

        if x_mode == "Wavelength":
            x_max = max(x) if len(x) > 0 else 25
            x_min = min(x) if len(x) > 0 else 2.5
            ax.set_xlim(x_min-0.5, x_max+1)
        else:
            x_max = max(x) if len(x) > 0 else 4000
            x_min = min(x) if len(x) > 0 else 400
            ax.set_xlim(x_max + 200, x_min - 200)
            
        if x_mode == "Wavelength": ax.set_xlabel("Wavelength / µm", color=text_color)
        else: ax.set_xlabel("Wavenumber / cm$^{-1}$", color=text_color)
        
        if y_mode == "Transmittance": ax.set_ylabel("Transmittance", color=text_color)
        else: ax.set_ylabel("Absorbance / km/mol", color=text_color)
        
        ax.tick_params(axis='both', colors=text_color, which='both')
        for spine in ax.spines.values(): spine.set_color(text_color)
        ax.yaxis.get_offset_text().set_color(text_color)
        ax.xaxis.get_offset_text().set_color(text_color)
        
        grid_color = "#FAF9F9EA" if text_color == "white" else "#35100AEA"
        ax.grid(True, linestyle=':', alpha=0.5, color=grid_color)
        
        self.canvas.figure.tight_layout()
        self.canvas.draw()
