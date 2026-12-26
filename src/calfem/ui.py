# -*- coding: utf-8 -*-
"""
CALFEM UI module

Routines for interfacing wirt user interface toolkits.
"""

import os, sys

from qtpy.QtCore import Slot, Signal, QThread
from qtpy.QtWidgets import QApplication, QDialog, QWidget, QMainWindow
from qtpy.QtGui import QPixmap
from qtpy.uic import loadUi

g_inSpyder = False

if any('SPYDER' in name for name in os.environ):
    g_inSpyder = True
    
def init_qt_app():
    app = QApplication.instance()
    
    if app is None:
        print("No QApplication instance found. Creating one.")
        # if it does not exist then a QApplication is created
        app = QApplication(sys.argv)    
    else:
        print("QApplication instance found. Reusing.")

    return app
            
def loadUiWidget(uifilename, parent=None):
    """Load user interface file and return object model"""
    ui = loadUi(uifilename, parent)
    return ui

load_ui_widget = loadUiWidget
        
app_instance = init_qt_app
appInstance = app_instance
