"""Run by QGIS at its start (QGIS --code vs3dt_start.py): opens the map of the United States and the windows of the guided setup."""
import os, sys
from qgis.utils import iface
from qgis.PyQt.QtCore import QTimer
_d = os.environ.get("VS3DT_TOOLS") or os.path.dirname(os.path.abspath(globals().get("__file__", ""))) 
if _d not in sys.path: sys.path.insert(0, _d)
def _go():
    import vs3dt_wizard
    vs3dt_wizard.start(iface)
QTimer.singleShot(800, _go)
