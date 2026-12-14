# -*- coding: utf-8 -*-
"""QGIS plugin entry point."""

import os

from qgis.core import Qgis, QgsApplication
from qgis.PyQt.QtCore import QUrl
from qgis.PyQt.QtGui import QDesktopServices, QIcon
from qgis.PyQt.QtWidgets import QAction, QPushButton

from . import deps
from .provider import TopoToolboxProvider

PLUGIN_DIR = os.path.dirname(__file__)
MENU = "&TopoToolbox"


class TopoToolboxPlugin(object):

    def __init__(self, iface):
        self.iface = iface
        self.provider = None
        self.actions = []

    # Called by QGIS (also by qgis_process) for processing plugins
    def initProcessing(self):
        if self.provider is None:
            self.provider = TopoToolboxProvider()
            QgsApplication.processingRegistry().addProvider(self.provider)

    def initGui(self):
        self.initProcessing()
        icon = QIcon(os.path.join(PLUGIN_DIR, "icons", "topotoolbox.svg"))
        self._add_action(icon, "Install / check Python dependencies...",
                         self.show_dependencies)
        self._add_action(icon, "Open TopoToolbox in the Processing Toolbox",
                         self.open_toolbox)
        self._add_action(QIcon(), "pytopotoolbox documentation",
                         lambda: QDesktopServices.openUrl(QUrl(
                             "https://topotoolbox.github.io/pytopotoolbox/")))
        if not deps.is_available():
            self._warn_missing()

    def _add_action(self, icon, text, callback):
        action = QAction(icon, text, self.iface.mainWindow())
        action.triggered.connect(callback)
        self.iface.addPluginToMenu(MENU, action)
        self.actions.append(action)
        return action

    def _warn_missing(self):
        bar = self.iface.messageBar()
        widget = bar.createMessage(
            "TopoToolbox",
            "The Python package 'topotoolbox' is not installed, the "
            "algorithms are disabled.")
        button = QPushButton("Install...")
        button.clicked.connect(self.show_dependencies)
        widget.layout().addWidget(button)
        bar.pushWidget(widget, Qgis.MessageLevel.Warning, 15)

    def show_dependencies(self):
        from .deps_dialog import DependencyDialog
        dlg = DependencyDialog(self.iface.mainWindow())
        dlg.exec()
        if self.provider is not None:
            self.provider.refreshAlgorithms()

    def open_toolbox(self):
        from qgis.PyQt.QtWidgets import QDockWidget
        toolbox = self.iface.mainWindow().findChild(QDockWidget,
                                                    "ProcessingToolbox")
        if toolbox is None:
            self.iface.messageBar().pushMessage(
                "TopoToolbox", "Enable the core 'Processing' plugin to use "
                "the TopoToolbox algorithms.", Qgis.MessageLevel.Warning, 8)
            return
        toolbox.setVisible(True)
        toolbox.raise_()
        search = getattr(toolbox, "searchBox", None)
        if search is not None:
            search.setText("TopoToolbox")

    def unload(self):
        for action in self.actions:
            self.iface.removePluginMenu(MENU, action)
        self.actions = []
        if self.provider is not None:
            QgsApplication.processingRegistry().removeProvider(self.provider)
            self.provider = None
