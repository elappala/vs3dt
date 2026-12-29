"""Contour lines in QGIS: qpy.sh show_contours.py <run folder with maps, a copy: the lines are written in it> <picture.png>"""
import os, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *
from osgeo import gdal, ogr
import vs3dt_show as w
gdal.UseExceptions(); app = QgsApplication([], True); app.initQgis(); run, out = Path(sys.argv[1]).resolve(), sys.argv[2]; bad = []; T = time.time(); p = QgsProject.instance()
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
class I:
    def __init__(s): s.w = QMainWindow(); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
D = w.window(I(), run.parent); D.pick.findData(str(run)) < 0 and D.pick.addItem(run.name, str(run)); D.pick.setCurrentIndex(D.pick.findData(str(run))); D.changed(); D.tabs.setCurrentIndex([D.tabs.tabText(i) for i in range(D.tabs.count())].index("Contours")); ok("the maps of the run are listed", D.cmap.count() > 10, D.cmap.count())
def go(title, day=None, step=0.):
    D.cmap.setCurrentIndex(D.cmap.findText(title)); day is None or D.cday.setCurrentIndex(day); D.cstep.setValue(step); D.contours(); v = [l for l in p.mapLayers().values() if l.name().startswith("Contours: " + title)]; return v, D.cnote.text()
v, n = go("Water table elevation, m, last output"); ok("contours of the last output", len(v) == 1 and v[0].isValid() and v[0].featureCount() > 0 and v[0].labelsEnabled(), n)
v2, n = go("Water table elevation, m, last output", step=2.); ok("another interval replaces the lines", len(v2) == 1 and "every 2." in n and all(abs(f["value"] / 2 - round(f["value"] / 2)) < 1e-9 for f in v2[0].getFeatures()), n)
v3, n = go("Output: depth to water, m", 0); t = v3[0].temporalProperties(); ok("lines for each time", t.isActive() and t.startField() == "t0", n); s = {f["t0"].toString("yyyy-MM-dd") for f in v3[0].getFeatures()}; ok("each time has its lines", len(s) == len(D.cmaps["Output: depth to water, m"]["times"]), len(s))
r = QgsRasterLayer(str(next((run / "maps").glob("depth*.tif"))).replace("depth_to_water_m", "land_surface_m"), "my own map", "gdal"); r.isValid() and (p.addMapLayer(r), D.maps_()); v, n = go("Layer: my own map") if r.isValid() and D.cmap.findText("Layer: my own map") >= 0 else ([], "the map of the land surface is one of the run"); ok("a layer that belongs to the run is listed once", not v, n)
v, n = go("Water table elevation, m, last output", step=.0001); ok("far too many lines are refused", "No contours" in n, n)
v, n = go("Water table elevation, m, last output"); base = QgsRasterLayer(D.cmaps["Water table elevation, m, last output"]["file"], "x", "gdal"); import vs3dt_layers as q; q.style(base, "Viridis", False); m = QgsMapSettings(); m.setLayers([v[0], base]); m.setDestinationCrs(base.crs()); e = base.extent(); e.scale(1.05); m.setExtent(e); m.setOutputSize(QSize(700, 1000)); j = QgsMapRendererParallelJob(m); j.start(); j.waitForFinished(); j.renderedImage().save(out)
print("ALL PASS" if not bad else f"FAILED: {bad}", round(time.time() - T, 1), "s"); sys.stdout.flush(); os._exit(len(bad))
