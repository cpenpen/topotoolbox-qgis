# -*- coding: utf-8 -*-
"""Processing provider with all TopoToolbox algorithms."""

import os

from qgis.core import QgsProcessingProvider
from qgis.PyQt.QtGui import QIcon

from .algorithms import all_algorithms

PLUGIN_DIR = os.path.dirname(__file__)


class TopoToolboxProvider(QgsProcessingProvider):

    def loadAlgorithms(self):
        for cls in all_algorithms():
            self.addAlgorithm(cls())

    def id(self):
        return "topotoolbox"

    def name(self):
        return "TopoToolbox"

    def longName(self):
        try:
            from importlib.metadata import version
            return "TopoToolbox (pytopotoolbox {})".format(
                version("topotoolbox"))
        except Exception:
            return "TopoToolbox"

    def icon(self):
        return QIcon(os.path.join(PLUGIN_DIR, "icons", "topotoolbox.svg"))

    def svgIconPath(self):
        return os.path.join(PLUGIN_DIR, "icons", "topotoolbox.svg")
