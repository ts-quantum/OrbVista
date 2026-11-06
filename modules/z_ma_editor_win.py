# -*- coding: utf-8 -*-

################################################################################
## Form generated from reading UI file 'z_ma_editor_win.ui'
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
from PySide6.QtWidgets import (QApplication, QPushButton, QScrollArea, QSizePolicy,
    QWidget)

class Ui_Form(object):
    def setupUi(self, Form):
        if not Form.objectName():
            Form.setObjectName(u"Form")
        Form.resize(672, 446)
        self.scrollArea = QScrollArea(Form)
        self.scrollArea.setObjectName(u"scrollArea")
        self.scrollArea.setGeometry(QRect(10, 40, 651, 391))
        self.scrollArea.setWidgetResizable(True)
        self.matrix_container = QWidget()
        self.matrix_container.setObjectName(u"matrix_container")
        self.matrix_container.setGeometry(QRect(0, 0, 649, 389))
        self.scrollArea.setWidget(self.matrix_container)
        self.apply = QPushButton(Form)
        self.apply.setObjectName(u"apply")
        self.apply.setGeometry(QRect(0, 0, 113, 32))

        self.retranslateUi(Form)

        QMetaObject.connectSlotsByName(Form)
    # setupUi

    def retranslateUi(self, Form):
        Form.setWindowTitle(QCoreApplication.translate("Form", u"Form", None))
        self.apply.setText(QCoreApplication.translate("Form", u"apply", None))
    # retranslateUi

