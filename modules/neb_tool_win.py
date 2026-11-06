# -*- coding: utf-8 -*-

################################################################################
## Form generated from reading UI file 'neb_tool_win.ui'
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
from PySide6.QtWidgets import (QApplication, QComboBox, QDoubleSpinBox, QLabel,
    QPushButton, QSizePolicy, QWidget)

class Ui_Form(object):
    def setupUi(self, Form):
        if not Form.objectName():
            Form.setObjectName(u"Form")
        Form.resize(791, 747)
        self.input_1_step = QComboBox(Form)
        self.input_1_step.setObjectName(u"input_1_step")
        self.input_1_step.setGeometry(QRect(140, 40, 104, 26))
        self.input_view_2 = QWidget(Form)
        self.input_view_2.setObjectName(u"input_view_2")
        self.input_view_2.setGeometry(QRect(410, 70, 331, 271))
        self.input_1_file = QComboBox(Form)
        self.input_1_file.setObjectName(u"input_1_file")
        self.input_1_file.setGeometry(QRect(20, 40, 104, 26))
        self.input_view_1 = QWidget(Form)
        self.input_view_1.setObjectName(u"input_view_1")
        self.input_view_1.setGeometry(QRect(30, 70, 331, 271))
        self.overlay_view = QWidget(Form)
        self.overlay_view.setObjectName(u"overlay_view")
        self.overlay_view.setGeometry(QRect(30, 370, 331, 271))
        self.interpolate_ts = QPushButton(Form)
        self.interpolate_ts.setObjectName(u"interpolate_ts")
        self.interpolate_ts.setGeometry(QRect(630, 340, 113, 32))
        self.input_2_step = QComboBox(Form)
        self.input_2_step.setObjectName(u"input_2_step")
        self.input_2_step.setGeometry(QRect(530, 40, 104, 26))
        self.label_6 = QLabel(Form)
        self.label_6.setObjectName(u"label_6")
        self.label_6.setGeometry(QRect(410, 20, 221, 16))
        self.label_5 = QLabel(Form)
        self.label_5.setObjectName(u"label_5")
        self.label_5.setGeometry(QRect(20, 20, 221, 16))
        self.lineEdit = QLabel(Form)
        self.lineEdit.setObjectName(u"lineEdit")
        self.lineEdit.setGeometry(QRect(30, 650, 711, 41))
        self.reorder_2 = QPushButton(Form)
        self.reorder_2.setObjectName(u"reorder_2")
        self.reorder_2.setGeometry(QRect(640, 30, 113, 32))
        self.reorder_1 = QPushButton(Form)
        self.reorder_1.setObjectName(u"reorder_1")
        self.reorder_1.setGeometry(QRect(250, 30, 113, 32))
        self.ts_view = QWidget(Form)
        self.ts_view.setObjectName(u"ts_view")
        self.ts_view.setGeometry(QRect(410, 370, 331, 271))
        self.input_2_file = QComboBox(Form)
        self.input_2_file.setObjectName(u"input_2_file")
        self.input_2_file.setGeometry(QRect(410, 40, 104, 26))
        self.automapping = QPushButton(Form)
        self.automapping.setObjectName(u"automapping")
        self.automapping.setGeometry(QRect(220, 340, 113, 32))
        self.label = QLabel(Form)
        self.label.setObjectName(u"label")
        self.label.setGeometry(QRect(30, 350, 60, 16))
        self.label_2 = QLabel(Form)
        self.label_2.setObjectName(u"label_2")
        self.label_2.setGeometry(QRect(410, 350, 131, 16))
        self.overlay = QPushButton(Form)
        self.overlay.setObjectName(u"overlay")
        self.overlay.setGeometry(QRect(90, 340, 113, 32))
        self.reactant_weight = QDoubleSpinBox(Form)
        self.reactant_weight.setObjectName(u"reactant_weight")
        self.reactant_weight.setGeometry(QRect(530, 340, 68, 24))
        self.reactant_weight.setMaximum(1.000000000000000)
        self.reactant_weight.setSingleStep(0.100000000000000)
        self.reactant_weight.setValue(0.500000000000000)

        self.retranslateUi(Form)

        QMetaObject.connectSlotsByName(Form)
    # setupUi

    def retranslateUi(self, Form):
        Form.setWindowTitle(QCoreApplication.translate("Form", u"Form", None))
        self.interpolate_ts.setText(QCoreApplication.translate("Form", u"Interpolate TS", None))
        self.label_6.setText(QCoreApplication.translate("Form", u"INPUT2       File                           Step", None))
        self.label_5.setText(QCoreApplication.translate("Form", u"INPUT 1       File                           Step", None))
        self.lineEdit.setText(QCoreApplication.translate("Form", u"idle", None))
        self.reorder_2.setText(QCoreApplication.translate("Form", u"Re-Order 2", None))
        self.reorder_1.setText(QCoreApplication.translate("Form", u"Re-Order 1", None))
        self.automapping.setText(QCoreApplication.translate("Form", u"Automapping", None))
        self.label.setText(QCoreApplication.translate("Form", u"Overlay", None))
        self.label_2.setText(QCoreApplication.translate("Form", u"Reactant Weight:", None))
        self.overlay.setText(QCoreApplication.translate("Form", u"Overlay", None))
    # retranslateUi

