"""The Stop button of the guided setup, without a screen: qpy.sh stop.py <folder of a finished setup, runs/name> <new empty folder>. The first folder is only read."""
import json, os, shutil, sys, time, traceback
from pathlib import Path
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "tools"))
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); bad = []
class I:
    def __init__(s): s.w = QMainWindow(); s.w.resize(1400, 900); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
def ok(name, q, more=""): print("PASS" if q else "FAIL", name, more, flush=True); q or bad.append(name)
def after(s, f): QTimer.singleShot(int(s * 1000), f)
try:
    import vs3dt_wizard as z, vs3dt_sources as vs
    real = z.ROOT; z.ROOT = out; (out / "runs").mkdir(parents=True); shutil.copytree(src, out / "runs" / src.name, ignore=shutil.ignore_patterns("*.vtk", "*.vsb", "plots", "maps")); shutil.copy(real / "VS3DT_QGIS_Workflow.ipynb", out); (out / "tools").symlink_to(real / "tools"); (out / "bin").symlink_to(real / "bin")
    g = z.start(I()); g.state["lonlat"] = (-80., 35.); w = g.windows["outlet"]
    def hang(): time.sleep(20); return 1
    for name, act in (("Stop button in the window", lambda: w.work.stop.click()), ("Stop button in the setup window", lambda: g.hub.halt.click()), ("Esc key", lambda: w.reject()), ("close button", lambda: w.close())):
        seen = {}; after(1.2, lambda: (seen.update(on=w.work.isVisible(), body=w.body.isEnabled(), stop=w.work.stop.isEnabled(), text=w.work.what.text()), w.grab().save(str(out / "stop.png")), act())); t = time.time(); r = w.job("Reading a service that never answers", hang); t = time.time() - t
        ok(name, r is None and t < 2 and seen["on"] and seen["stop"] and not seen["body"] and w.isVisible() and w.body.isEnabled() and not w.work.isVisible() and "Stopped" in w.note.text() and not g.working, f"{t:.1f} s; {seen['text']!r}; {w.note.text()}")
    ok("next job works", w.job("Adding", lambda: 3) == 3)
    def tries(): return vs.get("http://127.0.0.1:9/x")
    after(1, lambda: w.work.stop.click()); t = time.time(); r = w.job("Waiting between tries", tries); ok("stop between tries", r is None and time.time() - t < 2)
    if (out / "runs" / src.name / "model.inp").exists():
        import subprocess, threading, vs3dt_tools as v
        exe = str(v.EXE); alive = lambda: [p for p in subprocess.run(["pgrep", "-f", "bin/vs3dt.* stopme.inp"], capture_output=True, text=True).stdout.split()]; d = out / "runs" / src.name; (d / "stopme.inp").write_text((d / "model.inp").read_text()); seen = {}
        after(4, lambda: (seen.update(n=len(alive()), text=w.work.what.text()), w.work.stop.click())); t = time.time(); r = w.job("Running", v.run, d / "stopme.inp", np_=2); t = time.time() - t; time.sleep(2); ok("a run ends with its processes", r is None and seen["n"] > 0 and not alive() and "day" in seen["text"], f"{seen['text']!r} {t:.1f} s, {seen['n']} processes before, {len(alive())} after")
    from osgeo import ogr
    D = ogr.Open(str(src / "data/watershed.gpkg")); L = D.GetLayer("boundary"); F = L.GetNextFeature(); import shapely; area = shapely.from_wkb(bytes(F.GetGeometryRef().ExportToWkb())); crs = L.GetSpatialRef().ExportToWkt(); q = area.bounds; m = 12000 if area.area > 1e9 else 300; g.state.update(name=src.name, shed=dict(bounds=(q[0] - m, q[1] - m, q[2] + m, q[3] + m), crs=crs, boundary=area, area_km2=area.area / 1e6), climate={}, dates=("2025-01-01", "2025-12-31")); g.NEED = {}
    opened = []; real_open = g.open; g.open("vegetation"); w = g.windows["vegetation"]; g.open = opened.append; t = time.time(); w.read_ or w.read(); print("land cover", round(time.time() - t, 1), "s", w.note.text())
    f = out / "runs" / src.name / "data/vegetation/root_limit.tif"; f.unlink(missing_ok=True); after(.1, lambda: (print(repr(w.work.what.text())), w.work.stop.click())); w.done_(); ok("stop the restrictive layers", not opened and not w.limit.isChecked() and "You stopped" in w.note.text(), w.note.text())
    time.sleep(3); ok("a stopped job writes nothing", not f.exists()); w.done_(); ok("go on without them", opened == ["model"] and "root_limit" not in g.state["vegetation"])
    w.limit.setChecked(True); t = time.time(); texts = []; c = QTimer(); c.timeout.connect(lambda: texts.append(w.work.what.text())); c.start(1000); after(.5, lambda: w.grab().save(str(out / "busy.png"))); w.done_(); c.stop(); ok("read the restrictive layers", f.exists() and "root_limit" in g.state["vegetation"], f"{area.area / 1e6:.0f} km2 in {time.time() - t:.1f} s; {texts[-2:]}")
    g.close()
except Exception: traceback.print_exc(); bad.append("error")
print("FAILED: " + ", ".join(bad) if bad else "ALL PASS"); sys.stdout.flush(); os._exit(bool(bad))
