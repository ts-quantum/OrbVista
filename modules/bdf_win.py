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
    QDoubleSpinBox, QGridLayout, QGroupBox, QHBoxLayout,
    QLabel, QLineEdit, QListView, QProgressBar,
    QPushButton, QSizePolicy, QWidget)

class Ui_Dialog(object):
    def setupUi(self, Dialog):
        if not Dialog.objectName():
            Dialog.setObjectName(u"Dialog")
        Dialog.resize(845, 801)
        self.plot_widget = QWidget(Dialog)
        self.plot_widget.setObjectName(u"plot_widget")
        self.plot_widget.setGeometry(QRect(200, 240, 621, 491))
        self.file_view = QListView(Dialog)
        self.file_view.setObjectName(u"file_view")
        self.file_view.setGeometry(QRect(20, 240, 161, 192))
        self.step_view = QListView(Dialog)
        self.step_view.setObjectName(u"step_view")
        self.step_view.setGeometry(QRect(20, 450, 161, 281))
        self.play = QPushButton(Dialog)
        self.play.setObjectName(u"play")
        self.play.setGeometry(QRect(20, 202, 109, 32))
        self.progressBar = QProgressBar(Dialog)
        self.progressBar.setObjectName(u"progressBar")
        self.progressBar.setGeometry(QRect(309, 204, 531, 24))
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
        self.abort.setGeometry(QRect(226, 202, 75, 32))
        self.lineEdit = QLabel(Dialog)
        self.lineEdit.setObjectName(u"lineEdit")
        self.lineEdit.setGeometry(QRect(20, 750, 801, 31))
        self.lineEdit.setWordWrap(True)
        self.surf_box = QGroupBox(Dialog)
        self.surf_box.setObjectName(u"surf_box")
        self.surf_box.setGeometry(QRect(10, 10, 241, 181))
        font = QFont()
        font.setPointSize(14)
        self.surf_box.setFont(font)
        self.label_8 = QLabel(self.surf_box)
        self.label_8.setObjectName(u"label_8")
        self.label_8.setGeometry(QRect(0, 20, 171, 16))
        font1 = QFont()
        font1.setPointSize(10)
        self.label_8.setFont(font1)
        self.layoutWidget_1 = QWidget(self.surf_box)
        self.layoutWidget_1.setObjectName(u"layoutWidget_1")
        self.layoutWidget_1.setGeometry(QRect(0, 40, 241, 131))
        self.gridLayout = QGridLayout(self.layoutWidget_1)
        self.gridLayout.setObjectName(u"gridLayout")
        self.gridLayout.setContentsMargins(0, 0, 0, 0)
        self.label_2 = QLabel(self.layoutWidget_1)
        self.label_2.setObjectName(u"label_2")
        font2 = QFont()
        font2.setPointSize(12)
        self.label_2.setFont(font2)
        self.label_2.setWordWrap(True)

        self.gridLayout.addWidget(self.label_2, 0, 0, 1, 1)

        self.spin_opacity = QDoubleSpinBox(self.layoutWidget_1)
        self.spin_opacity.setObjectName(u"spin_opacity")
        self.spin_opacity.setDecimals(0)
        self.spin_opacity.setSingleStep(5.000000000000000)

        self.gridLayout.addWidget(self.spin_opacity, 0, 1, 1, 1)

        self.label_9 = QLabel(self.layoutWidget_1)
        self.label_9.setObjectName(u"label_9")
        self.label_9.setFont(font2)
        self.label_9.setWordWrap(True)

        self.gridLayout.addWidget(self.label_9, 1, 0, 1, 1)

        self.spin_metallic = QDoubleSpinBox(self.layoutWidget_1)
        self.spin_metallic.setObjectName(u"spin_metallic")
        self.spin_metallic.setDecimals(1)
        self.spin_metallic.setMaximum(1.000000000000000)
        self.spin_metallic.setSingleStep(0.100000000000000)

        self.gridLayout.addWidget(self.spin_metallic, 1, 1, 1, 1)

        self.label_10 = QLabel(self.layoutWidget_1)
        self.label_10.setObjectName(u"label_10")
        self.label_10.setFont(font2)
        self.label_10.setWordWrap(True)

        self.gridLayout.addWidget(self.label_10, 2, 0, 1, 1)

        self.spin_roughness = QDoubleSpinBox(self.layoutWidget_1)
        self.spin_roughness.setObjectName(u"spin_roughness")
        self.spin_roughness.setDecimals(1)
        self.spin_roughness.setMaximum(1.000000000000000)
        self.spin_roughness.setSingleStep(0.100000000000000)

        self.gridLayout.addWidget(self.spin_roughness, 2, 1, 1, 1)

        self.cmap_box = QGroupBox(Dialog)
        self.cmap_box.setObjectName(u"cmap_box")
        self.cmap_box.setGeometry(QRect(460, 10, 191, 181))
        self.cmap_box.setFont(font)
        self.layoutWidget_2 = QWidget(self.cmap_box)
        self.layoutWidget_2.setObjectName(u"layoutWidget_2")
        self.layoutWidget_2.setGeometry(QRect(0, 70, 181, 94))
        self.gridLayout_2 = QGridLayout(self.layoutWidget_2)
        self.gridLayout_2.setObjectName(u"gridLayout_2")
        self.gridLayout_2.setContentsMargins(0, 0, 0, 0)
        self.label_3 = QLabel(self.layoutWidget_2)
        self.label_3.setObjectName(u"label_3")
        font3 = QFont()
        font3.setPointSize(13)
        self.label_3.setFont(font3)

        self.gridLayout_2.addWidget(self.label_3, 0, 0, 1, 1)

        self.label_4 = QLabel(self.layoutWidget_2)
        self.label_4.setObjectName(u"label_4")
        self.label_4.setFont(font3)

        self.gridLayout_2.addWidget(self.label_4, 0, 1, 1, 1)

        self.c_min = QLineEdit(self.layoutWidget_2)
        self.c_min.setObjectName(u"c_min")

        self.gridLayout_2.addWidget(self.c_min, 1, 0, 1, 1)

        self.c_max = QLineEdit(self.layoutWidget_2)
        self.c_max.setObjectName(u"c_max")

        self.gridLayout_2.addWidget(self.c_max, 1, 1, 1, 1)

        self.show_scalebar = QCheckBox(self.layoutWidget_2)
        self.show_scalebar.setObjectName(u"show_scalebar")
        self.show_scalebar.setFont(font3)

        self.gridLayout_2.addWidget(self.show_scalebar, 2, 0, 1, 2)

        self.autoscale = QCheckBox(self.layoutWidget_2)
        self.autoscale.setObjectName(u"autoscale")
        self.autoscale.setFont(font3)

        self.gridLayout_2.addWidget(self.autoscale, 3, 0, 1, 2)

        self.layoutWidget_3 = QWidget(self.cmap_box)
        self.layoutWidget_3.setObjectName(u"layoutWidget_3")
        self.layoutWidget_3.setGeometry(QRect(0, 30, 182, 26))
        self.horizontalLayout_2 = QHBoxLayout(self.layoutWidget_3)
        self.horizontalLayout_2.setObjectName(u"horizontalLayout_2")
        self.horizontalLayout_2.setContentsMargins(0, 0, 0, 0)
        self.cmap = QComboBox(self.layoutWidget_3)
        self.cmap.setObjectName(u"cmap")

        self.horizontalLayout_2.addWidget(self.cmap)

        self.label = QLabel(self.layoutWidget_3)
        self.label.setObjectName(u"label")
        self.label.setFont(font3)

        self.horizontalLayout_2.addWidget(self.label)

        self.nics_box = QGroupBox(Dialog)
        self.nics_box.setObjectName(u"nics_box")
        self.nics_box.setGeometry(QRect(660, 10, 181, 181))
        self.nics_box.setFont(font3)
        self.label_7 = QLabel(self.nics_box)
        self.label_7.setObjectName(u"label_7")
        self.label_7.setGeometry(QRect(13, 129, 55, 16))
        self.label_5 = QLabel(self.nics_box)
        self.label_5.setObjectName(u"label_5")
        self.label_5.setGeometry(QRect(13, 21, 68, 16))
        self.box_nics_grid = QComboBox(self.nics_box)
        self.box_nics_grid.setObjectName(u"box_nics_grid")
        self.box_nics_grid.setGeometry(QRect(10, 43, 104, 26))
        self.box_nics_type = QComboBox(self.nics_box)
        self.box_nics_type.setObjectName(u"box_nics_type")
        self.box_nics_type.setGeometry(QRect(10, 97, 104, 26))
        self.tensor_scaling = QDoubleSpinBox(self.nics_box)
        self.tensor_scaling.setObjectName(u"tensor_scaling")
        self.tensor_scaling.setGeometry(QRect(13, 153, 68, 24))
        self.tensor_scaling.setSingleStep(0.200000000000000)
        self.tensor_scaling.setValue(0.400000000000000)
        self.label_6 = QLabel(self.nics_box)
        self.label_6.setObjectName(u"label_6")
        self.label_6.setGeometry(QRect(13, 75, 71, 16))
        self.groupBox = QGroupBox(Dialog)
        self.groupBox.setObjectName(u"groupBox")
        self.groupBox.setGeometry(QRect(270, 10, 171, 181))
        self.groupBox.setFont(font)
        self.label_11 = QLabel(self.groupBox)
        self.label_11.setObjectName(u"label_11")
        self.label_11.setGeometry(QRect(11, 41, 99, 16))
        self.label_12 = QLabel(self.groupBox)
        self.label_12.setObjectName(u"label_12")
        self.label_12.setGeometry(QRect(11, 99, 141, 32))
        self.label_12.setWordWrap(True)
        self.spin_fps = QDoubleSpinBox(self.groupBox)
        self.spin_fps.setObjectName(u"spin_fps")
        self.spin_fps.setGeometry(QRect(11, 65, 49, 24))
        self.spin_fps.setDecimals(0)
        self.spin_fps.setMinimum(15.000000000000000)
        self.spin_fps.setMaximum(60.000000000000000)
        self.spin_fps.setSingleStep(5.000000000000000)
        self.spin_fps.setValue(20.000000000000000)
        self.spin_quality = QDoubleSpinBox(self.groupBox)
        self.spin_quality.setObjectName(u"spin_quality")
        self.spin_quality.setGeometry(QRect(11, 139, 47, 24))
        self.spin_quality.setDecimals(0)
        self.spin_quality.setMinimum(2.000000000000000)
        self.spin_quality.setMaximum(10.000000000000000)
        self.spin_quality.setSingleStep(1.000000000000000)
        self.spin_quality.setValue(10.000000000000000)
        self.show_axes = QCheckBox(Dialog)
        self.show_axes.setObjectName(u"show_axes")
        self.show_axes.setGeometry(QRect(135, 206, 92, 20))

        self.retranslateUi(Dialog)

        QMetaObject.connectSlotsByName(Dialog)
    # setupUi

    def retranslateUi(self, Dialog):
        Dialog.setWindowTitle(QCoreApplication.translate("Dialog", u"BDF Player", None))
        self.play.setText(QCoreApplication.translate("Dialog", u"Play/Pause", None))
        self.abort.setText(QCoreApplication.translate("Dialog", u"abort", None))
        self.lineEdit.setText("")
        self.surf_box.setTitle(QCoreApplication.translate("Dialog", u"Surface Properties ", None))
        self.label_8.setText(QCoreApplication.translate("Dialog", u"(Viewport and Video Export Only)", None))
        self.label_2.setText(QCoreApplication.translate("Dialog", u"Surface Opacity % (100% = opaque)", None))
        self.label_9.setText(QCoreApplication.translate("Dialog", u"0.0 = Non-metal (plastic, wood), 1.0 = Raw metal", None))
        self.label_10.setText(QCoreApplication.translate("Dialog", u"Surface roughness (0.0 = mirror-like, 1.0 = completely matte)", None))
        self.cmap_box.setTitle(QCoreApplication.translate("Dialog", u"Color Map Properties", None))
        self.label_3.setText(QCoreApplication.translate("Dialog", u"Clim Min", None))
        self.label_4.setText(QCoreApplication.translate("Dialog", u"Clim Max", None))
        self.show_scalebar.setText(QCoreApplication.translate("Dialog", u"Show Colorbar", None))
        self.autoscale.setText(QCoreApplication.translate("Dialog", u"Autoscale", None))
        self.label.setText(QCoreApplication.translate("Dialog", u"Color Map", None))
        self.nics_box.setTitle(QCoreApplication.translate("Dialog", u"NICS Selection", None))
        self.label_7.setText(QCoreApplication.translate("Dialog", u"--scaling", None))
        self.label_5.setText(QCoreApplication.translate("Dialog", u"--nics_grid", None))
        self.label_6.setText(QCoreApplication.translate("Dialog", u"--nics_type", None))
        self.groupBox.setTitle(QCoreApplication.translate("Dialog", u"Video Export", None))
        self.label_11.setText(QCoreApplication.translate("Dialog", u"Framerate (FPS)", None))
        self.label_12.setText(QCoreApplication.translate("Dialog", u"Video Quality (2 = low, 5 = med, 10 = high)", None))
        self.show_axes.setText(QCoreApplication.translate("Dialog", u"Show Axes", None))
    # retranslateUi

