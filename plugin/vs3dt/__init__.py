"""VS3DT for QGIS: variably saturated flow, overland flow and solute transport in three dimensions."""


def classFactory(iface):
    from .plugin import Vs3dtPlugin

    return Vs3dtPlugin(iface)
