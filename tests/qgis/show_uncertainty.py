"""Uncertainty of a finished, calibrated run from the window of vs3dt_show.py, on a shortened copy (30 days): qpy.sh show_uncertainty.py <calibrated run, only read> <new empty folder> [folder with spread.npz]. Two to five minutes."""
import json, os, re, shutil, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import matplotlib; matplotlib.use("Agg")
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *; from qgis.PyQt.QtGui import QDesktopServices
import vs3dt_show as w
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); bad = []; opened = []; QDesktopServices.openUrl = staticmethod(lambda u: opened.append(u.toLocalFile())); T = time.time()
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
class I:
    def __init__(s): s.w = QMainWindow(); s.c = QgsMapCanvas(); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
def take(name): d = out / "runs" / name; shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.vtk", "plots", "maps", "bands.csv", "draws.csv", "balance.csv", "importance.csv", "uncertainty.json", "trials.csv")); return d
d = take("short"); t = (d / "model.inp").read_text(); t = re.sub(r"tmax *= *.*", "tmax = 30.0", t, count=1); t = re.sub(r"tstart *= *.*", "tstart = -10.0", t, count=1); (d / "model.inp").write_text(t); s = json.loads((d / "setup.json").read_text()); y = int(s["climate"]["start"][:4]); s["climate"]["end"] = f"{y}-01-30"; (d / "setup.json").write_text(json.dumps(s)); len(sys.argv) > 3 and shutil.copy(Path(sys.argv[3]) / "spread.npz", d / "calibration")
# spin-up is one period of its own in the input: make it as short
m = re.search(r"(&period\s+tper *= *)([\d.]+)", (d / "model.inp").read_text()); (d / "model.inp").write_text(t.replace(m[0], f"{m[1]}10.0", 1) if float(m[2]) > 10 else t)
n = take("nogauge"); (n / "gauges.json").unlink(); q = take("notcalibrated"); (q / "calibration/best.json").unlink(); g = json.loads((q / "gauges.json").read_text()); g["calibration"] = {}; (q / "gauges.json").write_text(json.dumps(g)); files = {f: f.read_bytes() for f in d.glob("*") if f.is_file()}
D = w.window(I(), out / "runs"); D.show()
def choose(p): D.pick.setCurrentIndex(D.pick.findData(str(p))); D.changed(); app.processEvents(); return D.ugo.isEnabled(), D.unote.text()
def wait(limit):
    a = time.time()
    while D.job is not None and time.time() - a < limit: app.processEvents(); time.sleep(.05)
    return D.job is None
e, x = choose(n); ok("without a gauge it is not offered", not e and "gauge" in x, x); e, x = choose(q); ok("without a calibration it is not offered", not e and "calibrated" in x, x); e, x = choose(d); ok("a calibrated run: its factors are named", e and "rock_k" in x, x); ok("years of the run", (D.y0.value(), D.y1.value()) == (y, y))
D.n.setValue(8); D.par.setValue(4); D.draw(); a = time.time()
while time.time() - a < 6: app.processEvents(); time.sleep(.05)
D.stop(); ok("Stop ends it", wait(30), (D.unote.text(), f"{time.time() - a:.0f} s")); ok("and it can start again", D.ugo.isEnabled() and "Stopped" in D.unote.text())
D.draw(); ok("it finishes", wait(420), D.unote.text()); ok("figure is made and opened", (d / "plots/uncertainty.png").exists() and any(o.endswith("uncertainty.png") for o in opened))
u = json.loads((d / "calibration/uncertainty.json").read_text()) if (d / "calibration/uncertainty.json").exists() else {}; f = json.loads((src / "calibration/best.json").read_text())["factors"]; ok("the saved factors were used", u.get("factors") == f, u.get("factors")); ok("eight draws", u.get("runs") == 8, u.get("runs")); ok("the run itself is not changed", all(p.read_bytes() == b for p, b in files.items())); ok("no trial folders are left", not any((d / "calibration/trials").glob("*")) if (d / "calibration/trials").exists() else True)
D.grab().save(str(out / "window.png")); print("ALL PASS" if not bad else f"FAILED: {bad}", round(time.time() - T), "s"); sys.stdout.flush(); os._exit(len(bad))
