"""Hydrographs from the window of vs3dt_show.py on a shortened copy (40 days) of a run with a USGS gauge: qpy.sh show_hydro.py <run, only read> <new empty folder>. About a minute. NP = most processes, when the computer is busy."""
import json, os, re, shutil, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import matplotlib; matplotlib.use("Agg")
import numpy as np
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *; from qgis.PyQt.QtGui import QDesktopServices
import vs3dt_show as w, vs3dt_hydro as hy, vs3dt_tools as v
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); bad = []; opened = []; QDesktopServices.openUrl = staticmethod(lambda u: opened.append(u.toLocalFile())); T0 = time.time(); p = QgsProject.instance()
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
class I:
    def __init__(s): s.w = QMainWindow(); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.resize(900, 700); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
d = out / "runs/short"; shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.vtk", "plots", "calibration", "model.vs*", "model_*")); q = json.loads((d / "setup.json").read_text()); q["processes"] = min(q.get("processes", 1), int(os.environ.get("NP", 99))); (d / "setup.json").write_text(json.dumps(q)); t = (d / "model.inp").read_text(); t = re.sub(r"tmax *= *.*", "tmax = 40.0", t, count=1); t = re.sub(r"tstart *= *.*", "tstart = -10.0", t, count=1); t = re.sub(r"(tper *= *)[\d.]+", r"\g<1>10.0", t, count=1); t = re.sub(r"^ *tout *=.*$", "  tout = 0.0, 40.0", t, flags=re.M); (d / "model.inp").write_text(t); v.run(d / "model.inp", json.loads((d / "setup.json").read_text())["processes"]); files = {f: f.read_bytes() for f in d.glob("*") if f.is_file()}
iface = I(); D = w.window(iface, out / "runs"); D.tabs.setCurrentIndex(1); app.processEvents(); C = iface.c
def wait(limit):
    a = time.time()
    while D.job is not None and time.time() - a < limit: app.processEvents(); time.sleep(.05)
    return D.job is None
D.hgo.click(); f = d / "hydrographs.csv"; ok("hydrographs of a finished run", f.exists() and (d / "plots/hydrographs.png").exists() and opened, D.hnote.text()); import csv
R = list(csv.DictReader(open(f))); names, Q = v.read_rows(d / "model_streamflow.csv"); q = Q[Q[:, 0] > 1e-9]; h = np.diff(np.r_[0., q[:, 0]]); day = [(q[(q[:, 0] > i + 1e-7) & (q[:, 0] <= i + 1 + 1e-7), 1] * h[(q[:, 0] > i + 1e-7) & (q[:, 0] <= i + 1 + 1e-7)]).sum() / 86400 for i in range(40)]; ok("40 days, with the flow of the program", len(R) == 40 and np.allclose([float(r["outlet_m3_s"]) for r in R], day, atol=2e-6), R[0]); ok("cfs beside m3/s", all(abs(float(r["outlet_cfs"]) - float(r["outlet_m3_s"]) * 35.3147) < 1e-3 for r in R)); ok("dates and rain", R[0]["date"] == w.about(src)["start"] and "rain_mm" in R[0])
D.hlog.setChecked(False); D.hgo.click(); ok("linear axis too", "Saved in" in D.hnote.text())
D.pgo.click(); ok("without points it asks for one", "Add at least" in D.pnote.text()); P = D.points; P.on.setChecked(True); app.processEvents(); ok("the streams are on the map", any(l.name() == "Streams" for l in p.mapLayers().values()) and C.mapTool() is P.tool)
shed, Z, crs = hy.watershed(d); L = hy.lines_of(shed); near = sorted(L, key=lambda l: abs(hy.drained(shed, *l[len(l) // 2]) - 6))[0]; low = max(L, key=lambda l: hy.drained(shed, *l[len(l) // 2])); X = QgsCoordinateTransform(QgsCoordinateReferenceSystem.fromWkt(crs), C.mapSettings().destinationCrs(), p)
def click(xy, off=0): P.click(X.transform(QgsPointXY(xy[0] + off, xy[1])))
click(near[len(near) // 2], 15); click(low[len(low) // 2]); b = shed["boundary"].bounds; click((b[2] + 3e4, b[3] + 3e4)); ok("two points; a click far from a stream is refused", len(P.points) == 2 and "No stream" in P.note.text(), P.points); click(low[len(low) // 2]); ok("the same place twice is refused", len(P.points) == 2)
click(L[0][0]); ok("three", len(P.points) == 3); P.table.selectRow(2); P.remove(); P.table.item(0, 0).setText('Upper, "fork"'); P.table.item(1, 0).setText("Outlet"); ok("names are made usable and different", [q["name"] for q in P.values()] == ["Upper fork", "Outlet (2)"], P.values()); ok("marks on the map", len(P.marks) == 2)
D.pgo.click(); a = time.time()
while time.time() - a < 3: app.processEvents(); time.sleep(.05)
D.grab().save(str(out / "running.png")); D.stop(); ok("Stop ends it and leaves no folder", wait(40) and not (out / "runs/short_points").exists() and "Stopped" in D.pnote.text(), D.pnote.text()); ok("the points are still there", len(P.points) == 2 and D.pgo.isEnabled())
D.pgo.click(); ok("the copy runs", wait(200) and (out / "runs/short_points/hydrographs.csv").exists(), D.pnote.text()); n = out / "runs/short_points"
if n.exists():
    a, A = v.read_rows(n / "model_streamflow.csv"); ok("outlet and gauge as before", A.shape[0] == Q.shape[0] and np.abs(A[:, :Q.shape[1]] - Q).max() < 1e-6 * Q[:, 1].max(), np.abs(A[:, :Q.shape[1]] - Q).max()); H = hy.read(n); k = [x["name"] for x in H["places"]]; ok("places in their order", k[0] == "Outlet" and k[-2:] == ["Upper fork", "Outlet (2)"] and len(k) == Q.shape[1] + 1, k); f = {x["name"]: x["flow"].sum() for x in H["places"]}; ok("volumes grow downstream", 0 < f["Upper fork"] < f["Outlet (2)"] < 1.1 * f["Outlet"], f); s = [(x["name"], x["area_km2"], x["model_km2"]) for x in json.loads((n / "hydrographs.json").read_text())["places"]]; ok("areas", all(x[2] for x in s), s)
    ok("points are a map layer", (n / "maps/hydrograph_points.geojson").exists() and "Hydrograph points" in [l["title"] for l in w.layers(n, last=False, time=False)["layers"]]); ok("its setup keeps the points", len(json.loads((n / "setup.json").read_text())["hydro_points"]) == 2); ok("it is the run chosen now", D.run() == n)
    m = hy.rerun(n, [dict(name="Third", lonlat=H["places"][-2]["lonlat"])]); B = v.read_rows(m / "model_streamflow.csv")[1]; ok("points can be added again; a point at the same place gives the same flow", m.name == "short_points2" and np.allclose(B[:, -1], B[:, -3], rtol=1e-9) and np.abs(B[:, :-1] - A).max() < 1e-6 * A[:, 1].max(), m.name)
ok("the first run is not changed", all(x.read_bytes() == y for x, y in files.items())); D.tabs.setCurrentIndex(1); app.processEvents(); app.processEvents(); ok("nothing overlaps", D.points.on.mapTo(D, QPoint(0, 0)).y() >= D.points.table.mapTo(D, QPoint(0, 0)).y() + D.points.table.height() and D.hnote.height() >= D.hnote.heightForWidth(D.hnote.width()), (D.points.height(), D.points.table.height(), D.hnote.height(), D.hnote.heightForWidth(D.hnote.width()))); D.grab().save(str(out / "window.png")); D.close(); ok("no marks are left", not P.marks); print("ALL PASS" if not bad else f"FAILED: {bad}", round(time.time() - T0), "s"); sys.stdout.flush(); os._exit(len(bad))
