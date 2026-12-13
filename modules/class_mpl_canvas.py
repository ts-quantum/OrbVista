from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure


class MplCanvas(FigureCanvas):
    def __init__(self, parent=None, width=5, height=4, dpi=100):
        # Dark Background
        fig = Figure(figsize=(width, height), dpi=dpi, facecolor='#19135B') 
        self.axes = fig.add_subplot(111)
        
        # Styling for dark themes
        self.axes.set_facecolor('#19135B')
        self.axes.tick_params(colors='white', labelsize=8)
        for spine in self.axes.spines.values():
            spine.set_color('white')
            
        super().__init__(fig)