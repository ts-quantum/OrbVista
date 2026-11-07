# -*- coding: utf-8 -*-

################################################################################
## Form generated from reading UI file 'two_d_slicing_win.ui'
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
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDoubleSpinBox,
    QFormLayout, QGridLayout, QLabel, QLineEdit,
    QListView, QProgressBar, QPushButton, QSizePolicy,
    QSpinBox, QTabWidget, QWidget)

class Ui_Form(object):
    def setupUi(self, Form):
        if not Form.objectName():
            Form.setObjectName(u"Form")
        Form.resize(969, 568)
        self.layoutWidget_7 = QWidget(Form)
        self.layoutWidget_7.setObjectName(u"layoutWidget_7")
        self.layoutWidget_7.setGeometry(QRect(600, 500, 341, 36))
        self.gridLayout_5 = QGridLayout(self.layoutWidget_7)
        self.gridLayout_5.setObjectName(u"gridLayout_5")
        self.gridLayout_5.setContentsMargins(0, 0, 0, 0)
        self.progressBar = QProgressBar(self.layoutWidget_7)
        self.progressBar.setObjectName(u"progressBar")
        self.progressBar.setStyleSheet(u"\n"
"            QProgressBar {\n"
"                border: 2px solid grey;\n"
"                border-radius: 5px;\n"
"                text-align: center;\n"
"            }\n"
"            QProgressBar::chunk {\n"
"                background-color: #05B8CC; /* Ein kr\u00e4ftiges Blau/T\u00fcrkis */\n"
"                width: 20px;\n"
"            }")
        self.progressBar.setValue(0)

        self.gridLayout_5.addWidget(self.progressBar, 0, 0, 1, 1)

        self.abort = QPushButton(self.layoutWidget_7)
        self.abort.setObjectName(u"abort")

        self.gridLayout_5.addWidget(self.abort, 0, 1, 1, 1)

        self.check_control_pts = QCheckBox(Form)
        self.check_control_pts.setObjectName(u"check_control_pts")
        self.check_control_pts.setGeometry(QRect(8, 130, 151, 20))
        self.check_control_pts.setChecked(True)
        self.layoutWidget_6 = QWidget(Form)
        self.layoutWidget_6.setObjectName(u"layoutWidget_6")
        self.layoutWidget_6.setGeometry(QRect(240, 100, 211, 50))
        self.gridLayout_3 = QGridLayout(self.layoutWidget_6)
        self.gridLayout_3.setObjectName(u"gridLayout_3")
        self.gridLayout_3.setContentsMargins(0, 0, 0, 0)
        self.label_8 = QLabel(self.layoutWidget_6)
        self.label_8.setObjectName(u"label_8")

        self.gridLayout_3.addWidget(self.label_8, 0, 0, 1, 1)

        self.label_9 = QLabel(self.layoutWidget_6)
        self.label_9.setObjectName(u"label_9")

        self.gridLayout_3.addWidget(self.label_9, 0, 1, 1, 1)

        self.label_10 = QLabel(self.layoutWidget_6)
        self.label_10.setObjectName(u"label_10")

        self.gridLayout_3.addWidget(self.label_10, 0, 2, 1, 1)

        self.c_min = QLineEdit(self.layoutWidget_6)
        self.c_min.setObjectName(u"c_min")

        self.gridLayout_3.addWidget(self.c_min, 1, 0, 1, 1)

        self.c_max = QLineEdit(self.layoutWidget_6)
        self.c_max.setObjectName(u"c_max")

        self.gridLayout_3.addWidget(self.c_max, 1, 1, 1, 1)

        self.clip = QSpinBox(self.layoutWidget_6)
        self.clip.setObjectName(u"clip")
        self.clip.setSingleStep(5)
        self.clip.setValue(65)

        self.gridLayout_3.addWidget(self.clip, 1, 2, 1, 1)

        self.layoutWidget = QWidget(Form)
        self.layoutWidget.setObjectName(u"layoutWidget")
        self.layoutWidget.setGeometry(QRect(460, 40, 110, 91))
        self.formLayout_2 = QFormLayout(self.layoutWidget)
        self.formLayout_2.setObjectName(u"formLayout_2")
        self.formLayout_2.setContentsMargins(0, 0, 0, 0)
        self.label_6 = QLabel(self.layoutWidget)
        self.label_6.setObjectName(u"label_6")

        self.formLayout_2.setWidget(0, QFormLayout.LabelRole, self.label_6)

        self.molden_target_box = QComboBox(self.layoutWidget)
        self.molden_target_box.setObjectName(u"molden_target_box")

        self.formLayout_2.setWidget(1, QFormLayout.LabelRole, self.molden_target_box)

        self.recalc_molden_grid = QPushButton(self.layoutWidget)
        self.recalc_molden_grid.setObjectName(u"recalc_molden_grid")

        self.formLayout_2.setWidget(2, QFormLayout.LabelRole, self.recalc_molden_grid)

        self.autoscale = QCheckBox(Form)
        self.autoscale.setObjectName(u"autoscale")
        self.autoscale.setGeometry(QRect(368, 80, 87, 20))
        self.autoscale.setChecked(True)
        self.mo_tab = QTabWidget(Form)
        self.mo_tab.setObjectName(u"mo_tab")
        self.mo_tab.setGeometry(QRect(750, 10, 211, 131))
        self.tab_alpha = QWidget()
        self.tab_alpha.setObjectName(u"tab_alpha")
        self.mo_list = QListView(self.tab_alpha)
        self.mo_list.setObjectName(u"mo_list")
        self.mo_list.setGeometry(QRect(0, 0, 201, 101))
        self.mo_tab.addTab(self.tab_alpha, "")
        self.tab_beta = QWidget()
        self.tab_beta.setObjectName(u"tab_beta")
        self.mo_list_beta = QListView(self.tab_beta)
        self.mo_list_beta.setObjectName(u"mo_list_beta")
        self.mo_list_beta.setGeometry(QRect(0, 0, 201, 101))
        self.mo_tab.addTab(self.tab_beta, "")
        self.lineEdit = QLabel(Form)
        self.lineEdit.setObjectName(u"lineEdit")
        self.lineEdit.setGeometry(QRect(18, 510, 561, 41))
        self.lineEdit.setWordWrap(True)
        self.three_d_view = QWidget(Form)
        self.three_d_view.setObjectName(u"three_d_view")
        self.three_d_view.setGeometry(QRect(18, 160, 431, 331))
        self.layoutWidget_3 = QWidget(Form)
        self.layoutWidget_3.setObjectName(u"layoutWidget_3")
        self.layoutWidget_3.setGeometry(QRect(240, 20, 125, 60))
        self.formLayout = QFormLayout(self.layoutWidget_3)
        self.formLayout.setObjectName(u"formLayout")
        self.formLayout.setContentsMargins(0, 0, 0, 0)
        self.label = QLabel(self.layoutWidget_3)
        self.label.setObjectName(u"label")

        self.formLayout.setWidget(0, QFormLayout.LabelRole, self.label)

        self.opacity_box = QSpinBox(self.layoutWidget_3)
        self.opacity_box.setObjectName(u"opacity_box")
        self.opacity_box.setMinimum(1)
        self.opacity_box.setSingleStep(5)
        self.opacity_box.setValue(60)

        self.formLayout.setWidget(0, QFormLayout.FieldRole, self.opacity_box)

        self.layoutWidget_2 = QWidget(Form)
        self.layoutWidget_2.setObjectName(u"layoutWidget_2")
        self.layoutWidget_2.setGeometry(QRect(8, 20, 221, 100))
        self.gridLayout_2 = QGridLayout(self.layoutWidget_2)
        self.gridLayout_2.setObjectName(u"gridLayout_2")
        self.gridLayout_2.setContentsMargins(0, 0, 0, 0)
        self.transfer_exit = QPushButton(self.layoutWidget_2)
        self.transfer_exit.setObjectName(u"transfer_exit")

        self.gridLayout_2.addWidget(self.transfer_exit, 0, 0, 1, 1)

        self.plot = QPushButton(self.layoutWidget_2)
        self.plot.setObjectName(u"plot")

        self.gridLayout_2.addWidget(self.plot, 0, 1, 1, 1)

        self.add_bd_plane = QPushButton(self.layoutWidget_2)
        self.add_bd_plane.setObjectName(u"add_bd_plane")

        self.gridLayout_2.addWidget(self.add_bd_plane, 1, 0, 1, 1)

        self.plot_zz = QPushButton(self.layoutWidget_2)
        self.plot_zz.setObjectName(u"plot_zz")

        self.gridLayout_2.addWidget(self.plot_zz, 1, 1, 1, 1)

        self.reset_bd_plane = QPushButton(self.layoutWidget_2)
        self.reset_bd_plane.setObjectName(u"reset_bd_plane")

        self.gridLayout_2.addWidget(self.reset_bd_plane, 2, 0, 1, 1)

        self.layoutWidget_4 = QWidget(Form)
        self.layoutWidget_4.setObjectName(u"layoutWidget_4")
        self.layoutWidget_4.setGeometry(QRect(250, 50, 104, 49))
        self.gridLayout_4 = QGridLayout(self.layoutWidget_4)
        self.gridLayout_4.setObjectName(u"gridLayout_4")
        self.gridLayout_4.setContentsMargins(0, 0, 0, 0)
        self.label_7 = QLabel(self.layoutWidget_4)
        self.label_7.setObjectName(u"label_7")

        self.gridLayout_4.addWidget(self.label_7, 0, 0, 1, 1)

        self.cmap_box = QComboBox(self.layoutWidget_4)
        self.cmap_box.setObjectName(u"cmap_box")

        self.gridLayout_4.addWidget(self.cmap_box, 1, 0, 1, 1)

        self.two_d_view = QWidget(Form)
        self.two_d_view.setObjectName(u"two_d_view")
        self.two_d_view.setGeometry(QRect(468, 160, 471, 331))
        self.layoutWidget_1 = QWidget(Form)
        self.layoutWidget_1.setObjectName(u"layoutWidget_1")
        self.layoutWidget_1.setGeometry(QRect(580, 40, 161, 94))
        self.gridLayout = QGridLayout(self.layoutWidget_1)
        self.gridLayout.setObjectName(u"gridLayout")
        self.gridLayout.setContentsMargins(0, 0, 0, 0)
        self.label_2 = QLabel(self.layoutWidget_1)
        self.label_2.setObjectName(u"label_2")

        self.gridLayout.addWidget(self.label_2, 0, 0, 1, 1)

        self.sb_nx = QSpinBox(self.layoutWidget_1)
        self.sb_nx.setObjectName(u"sb_nx")
        self.sb_nx.setMinimum(1)
        self.sb_nx.setSingleStep(5)
        self.sb_nx.setValue(45)

        self.gridLayout.addWidget(self.sb_nx, 0, 1, 2, 1)

        self.label_5 = QLabel(self.layoutWidget_1)
        self.label_5.setObjectName(u"label_5")

        self.gridLayout.addWidget(self.label_5, 0, 2, 1, 1)

        self.sb_padding = QDoubleSpinBox(self.layoutWidget_1)
        self.sb_padding.setObjectName(u"sb_padding")
        self.sb_padding.setSingleStep(0.500000000000000)
        self.sb_padding.setValue(4.000000000000000)

        self.gridLayout.addWidget(self.sb_padding, 1, 2, 2, 1)

        self.label_3 = QLabel(self.layoutWidget_1)
        self.label_3.setObjectName(u"label_3")

        self.gridLayout.addWidget(self.label_3, 2, 0, 1, 1)

        self.sb_ny = QSpinBox(self.layoutWidget_1)
        self.sb_ny.setObjectName(u"sb_ny")
        self.sb_ny.setMinimum(1)
        self.sb_ny.setSingleStep(5)
        self.sb_ny.setValue(45)

        self.gridLayout.addWidget(self.sb_ny, 2, 1, 1, 1)

        self.label_4 = QLabel(self.layoutWidget_1)
        self.label_4.setObjectName(u"label_4")

        self.gridLayout.addWidget(self.label_4, 3, 0, 1, 1)

        self.sb_nz = QSpinBox(self.layoutWidget_1)
        self.sb_nz.setObjectName(u"sb_nz")
        self.sb_nz.setMinimum(1)
        self.sb_nz.setSingleStep(5)
        self.sb_nz.setValue(45)

        self.gridLayout.addWidget(self.sb_nz, 3, 1, 1, 1)


        self.retranslateUi(Form)

        self.mo_tab.setCurrentIndex(0)


        QMetaObject.connectSlotsByName(Form)
    # setupUi

    def retranslateUi(self, Form):
        Form.setWindowTitle(QCoreApplication.translate("Form", u"Form", None))
        self.abort.setText(QCoreApplication.translate("Form", u"abort", None))
        self.check_control_pts.setText(QCoreApplication.translate("Form", u"Show Control Pts", None))
        self.label_8.setText(QCoreApplication.translate("Form", u"Min ", None))
        self.label_9.setText(QCoreApplication.translate("Form", u"Max", None))
        self.label_10.setText(QCoreApplication.translate("Form", u"Core Clip (%)", None))
        self.label_6.setText(QCoreApplication.translate("Form", u"Molden Target", None))
        self.recalc_molden_grid.setText(QCoreApplication.translate("Form", u"Recalc Grid", None))
        self.autoscale.setText(QCoreApplication.translate("Form", u"Autoscale", None))
        self.mo_tab.setTabText(self.mo_tab.indexOf(self.tab_alpha), QCoreApplication.translate("Form", u"alpha", None))
        self.mo_tab.setTabText(self.mo_tab.indexOf(self.tab_beta), QCoreApplication.translate("Form", u"beta", None))
        self.lineEdit.setText(QCoreApplication.translate("Form", u"idle", None))
        self.label.setText(QCoreApplication.translate("Form", u"Opacity", None))
        self.transfer_exit.setText(QCoreApplication.translate("Form", u"Exit", None))
        self.plot.setText(QCoreApplication.translate("Form", u"Plot (iso)", None))
        self.add_bd_plane.setText(QCoreApplication.translate("Form", u"Add Plane", None))
        self.plot_zz.setText(QCoreApplication.translate("Form", u"Plot (zz)", None))
        self.reset_bd_plane.setText(QCoreApplication.translate("Form", u"Reset Plane", None))
        self.label_7.setText(QCoreApplication.translate("Form", u"Colormap", None))
        self.label_2.setText(QCoreApplication.translate("Form", u"nx", None))
        self.label_5.setText(QCoreApplication.translate("Form", u"padding", None))
        self.label_3.setText(QCoreApplication.translate("Form", u"ny", None))
        self.label_4.setText(QCoreApplication.translate("Form", u"nz", None))
    # retranslateUi

