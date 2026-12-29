"""Channel sections in the guided setup, without a screen: channels.py <name of a saved model> <table of sections> <folder for pictures>. Changes and runs that model, so give it a copy."""
import sys, os, json, re, time, traceback
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *
app = QgsApplication([], True); app.initQgis()
class I:
    def __init__(s): s.w = QMainWindow(); s.w.resize(1400, 900); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
name, table, out = sys.argv[1:4]
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True)
try:
    import numpy as np, vs3dt_wizard as z; os.makedirs(out, exist_ok=True); g = z.start(I(), new_project=False); ok("a new model gets trapezoids", g.state["channels"] == dict(side=2., usgs=True, file=None))
    s0 = json.loads((z.ROOT / "runs" / name / "setup.json").read_text()); g.resume(name); g.open("model"); w = g.windows["model"]; app.processEvents(); print("saved shape:", s0.get("channels"), "| window:", w.shape.currentText())
    if not s0.get("unfinished") and not s0.get("channels"): ok("an older model keeps its rectangles until you change it", w.shape.currentData() == "wide" and not w.side.isEnabled())
    w.shape.setCurrentIndex(0); ok("side slope can be set", w.side.isEnabled()); bad = os.path.join(out, "bad.csv"); open(bad, "w").write("name,x,y\na,1,2\n"); had = w.cfile; w.own(path=bad); ok("a bad table is refused", "can't be used" in w.note.text() and w.cfile == had, w.note.text())
    w.own(path=table); ok("the table is read", w.cfile == table, w.note.text().replace("<br>", " | ")); w.grab().save(out + "/model.png"); w.run_(); print("note:", w.note.text()); R = z.ROOT / "runs" / name; s = json.loads((R / "setup.json").read_text()); ok("saved with the model", s["channels"]["file"] == "data/channels/own_sections.csv" and s["channels"]["side"] == 2., s["channels"])
    t = (R / "model.inp").read_text(); ok("the program gets trapezoids", "channel_shape = 'trapezoid'" in t and "side_slope_file" in t and "bank_height_file" in t); ok("the run ended", "NORMAL END" in (R / "model.lst").read_text()[-400:]); L = [l.name() for l in QgsProject.instance().mapLayers().values()]; ok("sections on the map", "Channel sections" in L, L)
    b, y, d = (np.fromfile(R / f"{k}.bin", "<f8") for k in ("channel_width", "side_slope", "bank_height")); on = b > 0; ok("sizes make sense", (d[on] > 0).all() and (y[on] <= 10).all(), f"bed {b[on].min():.2f}-{b[on].max():.2f} m, depth {d[on].min():.2f}-{d[on].max():.2f} m, side {y[on].min():.2f}-{y[on].max():.2f}")
    print("\n".join(l for l in g.hub.log.toPlainText().split("\n") if re.search("hannel|ection|Stream|S-|rror|alance", l))[:5000])
except Exception: traceback.print_exc()
if g.error: print("LAST ERROR", g.error[-2500:])
sys.stdout.flush(); os._exit(0)
