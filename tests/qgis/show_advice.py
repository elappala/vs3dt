"""New data for the calibration, in the guided setup of QGIS: qpy.sh show_advice.py <VS3DT folder with a finished small run> <run> <folder for pictures>"""
import os, sys, time, traceback
home, name, out = sys.argv[1:4]; sys.path.insert(0, os.path.join(home, "tools"))
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *; from qgis.PyQt.QtGui import QDesktopServices
app = QgsApplication([], True); app.initQgis(); bad = []; T = time.time(); shown = []; QDesktopServices.openUrl = staticmethod(lambda u: shown.append(u))
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
class I:
    def __init__(s): s.w = QMainWindow(); s.w.resize(1400, 900); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
try:
    import vs3dt_wizard as z; g = z.start(I()); g.resume(name); ok("the steps end with the new data", z.STEPS[-1][0] == "advice"); g.open("advice"); w = g.windows["advice"]; [q.setChecked(False) for q in w.kinds.values()]; w.go(); ok("it asks for a kind", "at least one" in w.note.text()); w.kinds["well"].setChecked(True); w.kinds["gauge"].setChecked(True); w.kinds["pumping"].setChecked(True); w.n.setValue(4); w.both.setChecked(False); w.go(); ok("the list is shown", "1. " in w.note.text(), w.note.text()[:200] or g.error[-400:])
    G = QgsProject.instance().layerTreeRoot().findGroup(f"VS3DT {name}, new data"); L = [q.layer() for q in G.findLayers()] if G else []; ok("the places and their worth are on the map", len(L) >= 2 and all(q.isValid() for q in L) and 1 <= L[0].featureCount() <= 4, [q.name() for q in L]); kinds = {f["test"] for f in L[0].getFeatures()}; ok("only the kinds that were asked for", kinds <= {"Observation well", "Stream gauge", "Pumping test"}, kinds); ok("the figure opens", len(shown) == 1 and os.path.exists(shown[0].toLocalFile())); ok("the step is marked as done", "places" in g.finished.get("advice", ""), g.finished.get("advice")); w.grab().save(f"{out}/advice_window.png")
except Exception: traceback.print_exc(); bad.append("stopped")
print("ALL PASS" if not bad else f"FAILED: {bad}", round(time.time() - T, 1), "s"); sys.stdout.flush(); os._exit(len(bad))
