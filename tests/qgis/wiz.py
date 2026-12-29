"""Drive the windows of the guided setup without a screen."""
import sys, os, time, traceback
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *
app = QgsApplication([], True); app.initQgis()
class I:
    def __init__(s): s.w = QMainWindow(); s.w.resize(1400, 900); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
name, lat, lon, a, b, geo, soil, out = sys.argv[1:9]; t = time.time()
STOPRUN = '''
import subprocess
if os.environ.get("VS3DT_STOP"):                      # stop the first run as soon as the program works, then run again
    alive = lambda: subprocess.run(["pgrep", "-f", os.environ["VS3DT_STOP"]], capture_output=True, text=True).stdout.split(); q = QTimer(); n = []
    def look():
        if alive() and w.work.isVisible(): n.append(len(alive())); q.stop(); w.work.stop.click()
    q.timeout.connect(look); q.start(200); w.run_(); q.stop(); time.sleep(1); tell("model"); print("STOPPED RUN", "PASS" if n and not alive() and "You stopped the run" in w.note.text() and w.body.isEnabled() else "FAIL", n, alive())
'''
def shot(w, n): app.processEvents(); w.grab().save(f"{out}/{n}.png")
def tell(k): w = g.windows.get(k); print(f"[{time.time()-t:5.0f} s] {k}: {w.note.text() if w else ''}"[:600], flush=True)
try:
    import vs3dt_wizard as z; os.makedirs(out, exist_ok=True); g = z.start(I()); assert QgsProject.instance().mapLayersByName("USGS Topo")
    w = g.windows["outlet"]; w.done_(); tell("outlet"); g.canvas.setDestinationCrs(QgsCoordinateReferenceSystem("EPSG:3857")); p = g.to_map().transform(QgsPointXY(float(lon), float(lat))); g.clicked(p); print(w.lat.text(), w.lon.text()); shot(w, "1"); w.done_()
    w = g.windows["elevation"]; w.table.rows or w.find(); shot(w, "2a"); w.make(); tell("elevation"); shot(w, "2"); assert g.state["shed"], g.error
    if os.environ.get("NEXT"):                         # "lon,lat" of the outlet of an adjacent watershed; FAR = a point whose watershed does not touch
        ok = lambda q, c, x="": print("PASS" if c else "FAIL", q, x, flush=True); one = g.state["shed"]; click = lambda t: (w.plus.click(), g.clicked(g.to_map().transform(QgsPointXY(*map(float, t.split(","))))), app.processEvents()); lines = lambda: next(l for l in QgsProject.instance().mapLayers().values() if l.name() == "Streams")
        ok("the stream has its name", bool(one["stream"]) and w.stream.text() == one["outlet_names"][0], one["stream"]); ok("names on the map", lines().labelsEnabled() and any(f["name"] for f in lines().getFeatures()))
        if os.environ.get("FAR"): click(os.environ["FAR"]); tell("elevation"); ok("one that does not touch is refused", g.state["shed"] is one and not g.state["adjacent"] and len(one["outlets"]) == 1)
        click(os.environ["NEXT"]); tell("elevation"); two = g.state["shed"]; ok("the neighbour is added", len(two["outlets"]) == 2 and two["area_km2"] > one["area_km2"], (round(one["area_km2"], 2), round(two["area_km2"], 2), two["outlet_names"])); shot(w, "2b"); shot(g.canvas, "2c"); ok("the first watershed stays the same", abs((two["basin"] == 1).sum() * (two["x"][1] - two["x"][0]) ** 2 / 1e6 / one["area_km2"] - 1) < .01); ok("the outlet stays where it was picked", g.state["lonlat"] == [round(float(lon), 6), round(float(lat), 6)] or tuple(g.state["lonlat"]) == (round(float(lon), 6), round(float(lat), 6)), g.state["lonlat"])
        w.remove(); ok("and removed again", len(g.state["shed"]["outlets"]) == 1 and abs(g.state["shed"]["area_km2"] / one["area_km2"] - 1) < .01); click(os.environ["NEXT"]); w.stream.setText("My Own Creek"); w.stream.editingFinished.emit(); app.processEvents(); two = g.state["shed"]; ok("your own name", two["outlet_names"][0] == "My Own Creek" and "My Own Creek" in {f["name"] for f in lines().getFeatures()}, two["stream"])
    g.open("soils"); w = g.windows["soils"]; w.radio[soil].setChecked(True); w.compare(); shot(w, "3"); w.done_()
    w = g.windows["geology"]; w.radio[geo].setChecked(True); w.read(); shot(w, "4"); w.table.item(0, 3).setText("abc"); w.done_(); tell("geology"); w.table.item(0, 3).setText("12.5"); w.done_()
    w = g.windows["weather"]; w.a.setDate(QDate.fromString(a, "yyyy-MM-dd")); w.by_end.setChecked(True); w.b.setDate(QDate.fromString(b, "yyyy-MM-dd")); print("days", w.n.value()); w.compare(); tell("weather"); shot(w, "5"); w.done_()
    w = g.windows["vegetation"]; w.read_ or w.read(); shot(w, "6"); w.done_(); 
    w = g.windows["model"]; w.name.setText(name); w.near.setValue(int(w.near.value() * 1.5)); w.far.setValue(int(w.far.value() * 1.5)); w.np.setValue(2); print(w.size.text()); shot(w, "7"); exec(STOPRUN); w.run_(); tell("model"); shot(g.hub, "8")
    print({k: v for k, v in g.finished.items()}); print(g.hub.log.toPlainText()[-2600:])
    L = QgsProject.instance().mapLayers().values(); print([(l.name(), l.isValid()) for l in L])
except Exception: traceback.print_exc()
if g.error: print("LAST ERROR", g.error[-1500:])
sys.stdout.flush(); os._exit(0)
