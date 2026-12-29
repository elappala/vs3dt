"""Open a finished run with the window of vs3dt_show.py, without a screen: qpy.sh show_run.py <run folder, only read> <new empty folder>. Checks maps that are there, maps made again from the output, a run without setup.json, and an unfinished run."""
import os, shutil, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import numpy as np
from osgeo import gdal
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *
import vs3dt_show as w
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); out.mkdir(parents=True, exist_ok=True); gdal.UseExceptions(); bad = []; p = QgsProject.instance()
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
class I:
    def __init__(s): s.w = QMainWindow(); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
def take(name, drop=()):
    d = out / "runs" / name; shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.vtk", "plots", *drop)); return d
a = take("ready"); b = take("remade"); c = take("nosetup", ("setup.json", "maps", "qgis.json")); u = take("stopped"); [shutil.rmtree(b / "maps/time"), *(f.unlink() for f in (b / "maps").glob("*.tif"))]; (u / "model.lst").write_text("  1 0.1\n")
iface = I(); T = time.time(); D = w.window(iface, out / "runs"); names = [D.pick.itemText(i).split()[0] for i in range(D.pick.count())]; ok("finished runs are listed, the stopped one is not", sorted(names) == ["nosetup", "ready", "remade"], names)
D.named.setChecked(False)            # names would be written in the run
def go(d): p.clear(); D.pick.setCurrentIndex(D.pick.findData(str(d))); D.changed(); t = time.time(); D.do(); g = [n.name() for n in p.layerTreeRoot().children()]; q = [l for l in p.mapLayers().values()]; return g, q, D.note.text(), round(time.time() - t, 1)
before = {f: f.stat().st_mtime_ns for f in a.rglob("*") if f.is_file()}; g, q, note, s = go(a); ok("maps that are there: two groups", len(g) == 2, (g, note, f"{s} s")); ok("all layers can be read", all(l.isValid() for l in q), len(q)); ok("the run itself is not changed", all(f.stat().st_mtime_ns == t for f, t in before.items() if f.name != "date.geojson"))
R = [l for l in q if isinstance(l, QgsRasterLayer) and l.temporalProperties().isActive()]; n = {l.name(): l for l in R}; span = p.timeSettings().temporalRange(); ok("layers that change with time", len(R) >= 10, len(R)); first = span.begin().toString("yyyy-MM-dd"); ok("the first day is that of the run", first == w.about(a)["start"], (first, span.end().toString("yyyy-MM-dd"))); ok("the map shows the run", iface.c.extent().intersects(R[0].extent()) and iface.c.extent().width() < 3 * R[0].extent().width())
if (src / "qgis.json").exists():
    import json; J = json.loads((src / "qgis.json").read_text()); K = w.layers(a); X = {q["title"]: q for q in J["time"]["layers"]}; Y = {q["title"]: q for q in K["time"]["layers"]}; ok("the same time layers as the notebook", set(X) == set(Y), set(X) ^ set(Y)); ok("the same times", all([tuple(t) for t in X[k]["times"]] == Y[k]["times"] for k in X)); ok("the same range of colours", all(abs(X[k]["span"][i] - Y[k]["span"][i]) <= .1 * max(1e-6, X[k]["span"][1] - X[k]["span"][0]) for k in X for i in (0, 1)), {k: (X[k]["span"], Y[k]["span"]) for k in X if any(abs(X[k]["span"][i] - Y[k]["span"][i]) > .1 * (X[k]["span"][1] - X[k]["span"][0]) for i in (0, 1))})
g, q, note, s = go(b); ok("maps made again from the output", len(g) == 2 and all(l.isValid() for l in q), (note, f"{s} s")); E = {}
for f in sorted((b / "maps/time").glob("out_*.tif")):
    x, y = gdal.Open(str(a / "maps/time" / f.name)), gdal.Open(str(f)); ok(f"{f.stem}: same times", [x.GetRasterBand(i + 1).GetDescription() for i in range(x.RasterCount)] == [y.GetRasterBand(i + 1).GetDescription() for i in range(y.RasterCount)]); z = [np.where(m.ReadAsArray() == -9999, np.nan, m.ReadAsArray()) for m in (x, y)]; e = [abs(np.nanmean(z[0][i]) - np.nanmean(z[1][i])) for i in range(len(z[0]))] if z[0].ndim == 3 else [0]; E[f.stem] = max(e) / max(1e-9, float(np.nanstd(z[0]))); ok(f"{f.stem}: same values as the notebook", E[f.stem] < .1, f"mean differs by {E[f.stem]:.3f} of the spread")
D.pick.setCurrentIndex(D.pick.findData(str(c))); D.changed(); ok("a run without setup asks for day and place", D.day.isVisibleTo(D) and D.crs.isVisibleTo(D)); D.day.setDate(QDate.fromString(w.about(src)["start"], "yyyy-MM-dd")); D.crs.setCrs(QgsCoordinateReferenceSystem.fromWkt(w.about(src)["crs"])); g, q, note, s = go(c); ok("and then shows it", len(g) == 2, note)
try: w.show(u); ok("an unfinished run is refused", False)
except ValueError as e: ok("an unfinished run is refused", True, e)
D.grab().save(str(out / "window.png")); print("ALL PASS" if not bad else f"FAILED: {bad}", round(time.time() - T, 1), "s"); sys.stdout.flush(); os._exit(len(bad))
