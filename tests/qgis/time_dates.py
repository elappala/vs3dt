"""Does QGIS show the dates of a run at once? qpy.sh time_dates.py <qgis.json of a run> <new folder>. Checks the Temporal Controller for an open window and for a saved project, and draws two frames with the date label."""
import json, os, sys, types
from pathlib import Path
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtCore import *; from qgis.PyQt.QtGui import *; from qgis.PyQt.QtWidgets import *
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); out.mkdir(parents=True, exist_ok=True); bad = []
QW = (Path(__file__).resolve().parents[2] / "tools/vs3dt_layers.py").read_text(encoding="utf-8")
J = json.loads(src.read_text()); [q.update(show=True) for q in J["time"]["layers"] if "depth_to_water" in q["file"]]; p = QgsProject.instance(); p.setCrs(QgsCoordinateReferenceSystem.fromWkt(J["crs"]))
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x); c or bad.append(t)
def shown(w): app.processEvents(); return next(l.text() for l in w.findChildren(QLabel) if l.objectName() == "mCurrentRangeLabel"), [d.dateTime().toString("yyyy-MM-dd") for d in w.findChildren(QDateTimeEdit) if d.isVisibleTo(w)]
class Canvas:
    def __init__(s, w): s.w = w
    def mapCanvas(s): return s
    def temporalController(s): return s.w.temporalController()
import qgis.utils; first = J["range"][0][:10]; last = J["range"][1][:10]
w = QgsTemporalControllerWidget(); qgis.utils.iface = Canvas(w); ns = {"__name__": "x"}; exec(QW, ns); ok("no layer failed", not ns["add"](p, J)); t, d = shown(w); ok("open window: the first frame has its date", first in t, t); ok("open window: first and last day", d == [first, last], d)
f = out / "dates.qgz"; ok("project saved", p.write(str(f))); p.clear(); qgis.utils.iface = None; w2 = QgsTemporalControllerWidget(); p.read(str(f)); t, d = shown(w2); ok("saved project: the first frame has its date", first in t, t); ok("saved project: first and last day", d == [first, last], d)
lab = next((l for l in p.mapLayers().values() if l.name() == "Date"), None); ok("date label", lab is not None); c = w2.temporalController(); L = [n.layer() for n in p.layerTreeRoot().findLayers() if n.isVisible()]
for k in (0, 7):
    r = c.dateTimeRangeForFrameNumber(k); m = QgsMapSettings(); m.setLayers(L); m.setDestinationCrs(p.crs()); e = p.layerTreeRoot() and next(l for l in L if isinstance(l, QgsRasterLayer)).extent(); e.scale(1.2); m.setExtent(e); m.setOutputSize(QSize(560, 700)); m.setIsTemporal(True); m.setTemporalRange(r)
    x = m.expressionContext(); x.appendScopes([QgsExpressionContextUtils.globalScope(), QgsExpressionContextUtils.projectScope(p), QgsExpressionContextUtils.mapSettingsScope(m)]); m.setExpressionContext(x); q = QgsExpression(lab.labeling().settings().fieldName); ok(f"label of frame {k}", str(r.begin().date().year()) in str(q.evaluate(x)), q.evaluate(x)); m.setLayers([lab]); j = QgsMapRendererSequentialJob(m); j.start(); j.waitForFinished(); im = j.renderedImage().convertToFormat(QImage.Format.Format_RGB32); n = sum(im.pixelColor(a, b).lightness() < 100 for a in range(im.width()) for b in range(im.height() // 4)); ok(f"label of frame {k} is drawn", n > 100, f"{n} dark pixels"); m.setLayers(L); j = QgsMapRendererParallelJob(m); j.start(); j.waitForFinished(); j.renderedImage().save(str(out / f"frame{k}.png"))
print("ALL PASS" if not bad else f"FAILED: {bad}"); sys.stdout.flush(); os._exit(len(bad))
