# -*- coding: utf-8 -*-
"""TopoToolbox for QGIS - Processing provider for pytopotoolbox.

The folder is called ``topotoolbox_qgis`` on purpose: a plugin folder named
``topotoolbox`` would shadow the ``topotoolbox`` Python package.
"""


def classFactory(iface):  # pylint: disable=invalid-name
    from .plugin import TopoToolboxPlugin
    return TopoToolboxPlugin(iface)
