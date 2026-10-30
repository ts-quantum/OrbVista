import os
from PySide6.QtWidgets import QDialog, QVBoxLayout, QTextEdit
from PySide6.QtWebEngineWidgets import QWebEngineView # <-- WICHTIG: Den echten Browser importieren
from PySide6.QtCore import QUrl
os.environ["QT_LOGGING_RULES"] = "*.warning=false"

class HelpWindow(QDialog):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("OrbVista Help & Manual")
        
        # Etwas größer starten, da wir jetzt ein Seitenmenü haben
        self.resize(900, 600) 
        
        layout = QVBoxLayout(self)
        # Abstände des Layouts auf 0 setzen, damit der Browser den kompletten Platz ausfüllt
        layout.setContentsMargins(0, 0, 0, 0)

        # 1. Wir ersetzen QTextEdit durch die QWebEngineView
        self.browser = QWebEngineView()
        layout.addWidget(self.browser)

        # 2. Pfade definieren
        aktueller_ordner = os.path.dirname(os.path.abspath(__file__))
        # Pfad zu deinem Handbuch-Ordner
        manual_ordner = os.path.join(aktueller_ordner, "./manual")
        startseiten_pfad = os.path.join(manual_ordner, "index.html")

        if os.path.exists(startseiten_pfad):
            # 3. WICHTIG: Wir laden die Datei als echte lokale URL.
            # Dadurch weiß der Browser, wo der "manual"-Ordner liegt.
            # Wenn du jetzt in der Sidebar auf einen Link klickst, wechselt 
            # der Browser die Seite völlig automatisch, ohne weiteren Python-Code!
            ziel_url = QUrl.fromLocalFile(startseiten_pfad)
            self.browser.setUrl(ziel_url)
        else:
            # Fallback, falls die Datei fehlt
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