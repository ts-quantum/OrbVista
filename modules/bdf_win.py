# -*- coding: utf-8 -*-

################################################################################
## Form generated from reading UI file 'bdf_win.ui'
##
## Created by: Qt User Interface Compiler version 6.7.3
##
## WARNING! All changes made in this file will be lost when recompiling UI file!
################################################################################

from PySide6.QtCore import (QCoreApplication, QDate, QDateTime, QLocale,
    QMetaObject, QObject, QPoint, QRect,
    QSize, QTime, QUrl, Qt)
from PySide6.QtGui import (QBrush, QColor, QConicalGradient, QCursor,
    QFont, QFontDatabase, QGradient, QIcon,
    QImage, QKeySequence, QLinearGradient, QPainter,
    QPalette, QPixmap, QRadialGradient, QTransform)
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDialog,
    QDoubleSpinBox, QLabel, QLineEdit, QListView,
    QProgressBar, QPushButton, QSizePolicy, QWidget)

class Ui_Dialog(object):
    def setupUi(self, Dialog):
        if not Dialog.objectName():
            Dialog.setObjectName(u"Dialog")
        Dialog.resize(845, 679)
        self.plot_widget = QWidget(Dialog)
        self.plot_widget.setObjectName(u"plot_widget")
        self.plot_widget.setGeometry(QRect(200, 140, 621, 491))
        self.file_view = QListView(Dialog)
        self.file_view.setObjectName(u"file_view")
        self.file_view.setGeometry(QRect(20, 110, 161, 192))
        self.step_view = QListView(Dialog)
        self.step_view.setObjectName(u"step_view")
        self.step_view.setGeometry(QRect(20, 310, 161, 321))
        self.cmap = QComboBox(Dialog)
        self.cmap.setObjectName(u"cmap")
        self.cmap.setGeometry(QRect(200, 10, 104, 26))
        self.spin_opacity = QDoubleSpinBox(Dialog)
        self.spin_opacity.setObjectName(u"spin_opacity")
        self.spin_opacity.setGeometry(QRect(400, 10, 68, 24))
        self.label = QLabel(Dialog)
        self.label.setObjectName(u"label")
        self.label.setGeometry(QRect(120, 10, 60, 16))
        self.label_2 = QLabel(Dialog)
        self.label_2.setObjectName(u"label_2")
        self.label_2.setGeometry(QRect(330, 10, 71, 31))
        self.label_2.setWordWrap(True)
        self.label_3 = QLabel(Dialog)
        self.label_3.setObjectName(u"label_3")
        self.label_3.setGeometry(QRect(120, 50, 60, 16))
        self.label_4 = QLabel(Dialog)
        self.label_4.setObjectName(u"label_4")
        self.label_4.setGeometry(QRect(200, 50, 60, 16))
        self.c_min = QLineEdit(Dialog)
        self.c_min.setObjectName(u"c_min")
        self.c_min.setGeometry(QRect(120, 70, 61, 21))
        self.c_max = QLineEdit(Dialog)
        self.c_max.setObjectName(u"c_max")
        self.c_max.setGeometry(QRect(200, 70, 61, 21))
        self.autoscale = QCheckBox(Dialog)
        self.autoscale.setObjectName(u"autoscale")
        self.autoscale.setGeometry(QRect(290, 70, 87, 20))
        self.show_scalebar = QCheckBox(Dialog)
        self.show_scalebar.setObjectName(u"show_scalebar")
        self.show_scalebar.setGeometry(QRect(290, 50, 121, 20))
        self.play = QPushButton(Dialog)
        self.play.setObjectName(u"play")
        self.play.setGeometry(QRect(480, 10, 113, 32))
        self.progressBar = QProgressBar(Dialog)
        self.progressBar.setObjectName(u"progressBar")
        self.progressBar.setGeometry(QRect(200, 110, 291, 23))
        self.progressBar.setStyleSheet(u"\n"
"            QProgressBar {\n"
"                border: 2px solid grey;\n"
"                border-radius: 5px;\n"
"                text-align: center;\n"
"            }\n"
"            QProgressBar::chunk {\n"
"                background-color: #05B8CC; /* Ein kr\u00e4ftiges Blau/T\u00fcrkis */\n"
"                width: 20px;\n"
"            }\n"
"")
        self.progressBar.setValue(24)
        self.abort = QPushButton(Dialog)
        self.abort.setObjectName(u"abort")
        self.abort.setGeometry(QRect(500, 110, 113, 32))
        self.box_nics_grid = QComboBox(Dialog)
        self.box_nics_grid.setObjectName(u"box_nics_grid")
        self.box_nics_grid.setGeometry(QRect(620, 20, 104, 26))
        self.box_nics_type = QComboBox(Dialog)
        self.box_nics_type.setObjectName(u"box_nics_type")
        self.box_nics_type.setGeometry(QRect(620, 60, 104, 26))
        self.label_5 = QLabel(Dialog)
        self.label_5.setObjectName(u"label_5")
        self.label_5.setGeometry(QRect(620, 0, 71, 16))
        self.label_6 = QLabel(Dialog)
        self.label_6.setObjectName(u"label_6")
        self.label_6.setGeometry(QRect(620, 40, 71, 20))
        self.label_7 = QLabel(Dialog)
        self.label_7.setObjectName(u"label_7")
        self.label_7.setGeometry(QRect(620, 90, 60, 16))
        self.tensor_scaling = QDoubleSpinBox(Dialog)
        self.tensor_scaling.setObjectName(u"tensor_scaling")
        self.tensor_scaling.setGeometry(QRect(680, 90, 68, 24))
        self.tensor_scaling.setSingleStep(0.200000000000000)
        self.tensor_scaling.setValue(0.400000000000000)
        self.lineEdit = QLabel(Dialog)
        self.lineEdit.setObjectName(u"lineEdit")
        self.lineEdit.setGeometry(QRect(20, 639, 801, 31))
        self.lineEdit.setWordWrap(True)

        self.retranslateUi(Dialog)

        QMetaObject.connectSlotsByName(Dialog)
    # setupUi

    def retranslateUi(self, Dialog):
        Dialog.setWindowTitle(QCoreApplication.translate("Dialog", u"BDF Player", None))
        self.label.setText(QCoreApplication.translate("Dialog", u"Colormap", None))
        self.label_2.setText(QCoreApplication.translate("Dialog", u"Surface Opacity %", None))
        self.label_3.setText(QCoreApplication.translate("Dialog", u"Clim Min", None))
        self.label_4.setText(QCoreApplication.translate("Dialog", u"Clim Max", None))
        self.autoscale.setText(QCoreApplication.translate("Dialog", u"Autoscale", None))
        self.show_scalebar.setText(QCoreApplication.translate("Dialog", u"Show ScaleBar", None))
        self.play.setText(QCoreApplication.translate("Dialog", u"Play/Pause", None))
        self.abort.setText(QCoreApplication.translate("Dialog", u"abort", None))
        self.label_5.setText(QCoreApplication.translate("Dialog", u"--nics_grid", None))
        self.label_6.setText(QCoreApplication.translate("Dialog", u"--nics_type", None))
        self.label_7.setText(QCoreApplication.translate("Dialog", u"--scaling", None))
        self.lineEdit.setText("")
    # retranslateUi

