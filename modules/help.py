import os
from PySide6.QtWidgets import QDialog, QVBoxLayout, QTextEdit
from PySide6.QtWebEngineWidgets import QWebEngineView # browser import
from PySide6.QtCore import QUrl

os.environ["QT_LOGGING_RULES"] = "*.warning=false"

class HelpWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("OrbVista Help & Manual")
        
        # set appropriate size
        self.resize(900, 600) 
        
        layout = QVBoxLayout(self)
        # browser fills complete space
        layout.setContentsMargins(0, 0, 0, 0)

        # 1. QWebEngineView
        self.browser = QWebEngineView()
        layout.addWidget(self.browser)

        # 2. define path
        aktueller_ordner = os.path.dirname(os.path.abspath(__file__))
        # path to handbook folder
        manual_ordner = os.path.join(aktueller_ordner, "./manual")
        startseiten_pfad = os.path.join(manual_ordner, "index.html")

        if os.path.exists(startseiten_pfad):
            # 3. Load file as real local html
            # browser handles site navigation without Python Code
            ziel_url = QUrl.fromLocalFile(startseiten_pfad)
            self.browser.setUrl(ziel_url)
        else:
            # failsafe - missing html document
            self.browser.setHtml(f"<h1>Manual file not found at:<br>{startseiten_pfad}</h1>")

class CreditsWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("OrbVista Credits")
        self.resize(600, 400)
        layout = QVBoxLayout(self)
        
        self.text_area = QTextEdit()
        self.text_area.setReadOnly(True)

        help_text_html = self.load_help_content()
        self.text_area.setHtml(help_text_html) 
        layout.addWidget(self.text_area)

    def load_help_content(self):
        file_path = os.path.join(os.path.dirname(__file__), "./credits.html")
        if os.path.exists(file_path):
            with open(file_path, "r", encoding="utf-8") as f:
                return f.read()
        return "<h1>Credits file not found.</h1>"