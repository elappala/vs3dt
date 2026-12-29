"""The slices of a finished run in QGIS, moved with mouse events of Qt: qpy.sh show_slices.py <run folder, only read> <picture.png>"""
import os, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
import numpy as np
from qgis.core import *; from qgis.gui import *; from qgis.PyQt.QtWidgets import *; from qgis.PyQt.QtCore import *; from qgis.PyQt.QtTest import QTest
import vs3dt_show as w
app = QgsApplication([], True); app.initQgis(); run, out = Path(sys.argv[1]).resolve(), sys.argv[2]; bad = []; T = time.time()
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
class I:
    def __init__(s): s.w = QMainWindow(); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.show()
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
D = w.window(I(), run.parent, "Slices"); ok("the window opens on the tab Slices", D.tabs.tabText(D.tabs.currentIndex()) == "Slices"); D.pick.findData(str(run)) < 0 and D.pick.addItem(run.name, str(run)); D.pick.setCurrentIndex(D.pick.findData(str(run))); D.changed()
D.cut.click(); ok("the slices open", len(D.cuts) == 1, D.snote.text()); W = D.cuts[0]; s = W.slicer; c = s.fig.canvas; QApplication.processEvents(); c.draw()
def at(ax, x, y): p = ax.transData.transform((x, y)); r = c.device_pixel_ratio; return QPoint(int(round(p[0] / r)), int(round((s.fig.bbox.height - p[1]) / r)))
def drag(ax, a, b, button=Qt.MouseButton.LeftButton):
    p, q = at(ax, *a), at(ax, *b); QTest.mousePress(c, button, Qt.KeyboardModifier.NoModifier, p); t = time.time()
    for i in range(1, 6): QTest.mouseMove(c, p + (q - p) * i / 5); QApplication.processEvents()
    t = (time.time() - t) / 5; QTest.mouseRelease(c, button, Qt.KeyboardModifier.NoModifier, q); QApplication.processEvents(); return t
x0, x1, y0, y1 = s.box; dx, dy = x1 - x0, y1 - y0; e = .012 * max(dx, dy); y = s.cy; t = drag(s.map, (x0 + .02 * dx, y), (x0 + .02 * dx, y + .1 * dy)); ok("the west-east line follows the mouse", abs(s.cy - y - .1 * dy) < e, f"{1000 * t:.0f} ms for each step")
x = s.cx; drag(s.map, (x, y0 + .02 * dy), (x - .1 * dx, y0 + .02 * dy)); ok("the south-north line follows the mouse", abs(s.cx - x + .1 * dx) < e)
b = list(s.ab[1]); drag(s.map, b, (b[0] - .08 * dx, b[1] - .08 * dy)); ok("the end B follows the mouse", np.allclose(s.ab[1], (b[0] - .08 * dx, b[1] - .08 * dy), atol=e)); drag(s.map, (x0 + .2 * dx, y0 + .8 * dy), (x0 + .8 * dx, y0 + .3 * dy), Qt.MouseButton.RightButton); ok("the right button draws a new line", np.allclose(s.ab, [(x0 + .2 * dx, y0 + .8 * dy), (x0 + .8 * dx, y0 + .3 * dy)], atol=e))
R, seen = s.R, []
for i, (k, t, u, _) in enumerate(s.V):
    s.pick.set_active(i); a = s.a[s.k][s.on]; z = (R.total_head(s.n) if k == "TOTAL" else R.get(k, s.n)).reshape(R.nz, -1)[s.k][s.on]; seen.append(np.array_equal(a, z, equal_nan=True) and s.map.get_title().startswith(t.split(",")[0]))
ok("every variable shows the numbers of the run", all(seen), ", ".join(q[1] for q in s.V)); e_, c_ = s.at["ab"]; i = np.where(np.isfinite(c_))[0]; m = (e_[i] + e_[i + 1]) / 2; q = np.array(s.ab); L = np.hypot(*(q[1] - q[0])); xy = q[0] + m[:, None] / L * (q[1] - q[0]); own = R.mesh.locate(*xy.T) if R.mesh is not None else None; own is not None and ok("the slice takes the cells under the line", np.array_equal(own, c_[i].astype(int)), f"{len(i)} cells")
n = s.n; s.sl["n"].set_val(1); ok("the time slider", s.n == 0 and n > 0); s.sl["n"].set_val(n + 1); s.pick.set_active(0); s.view3d(); QApplication.processEvents(); ok("the 3D view", s.solid is not None and len(s.solid.axes) >= 1); W.held[1].close(); QApplication.processEvents(); ok("the 3D view closes", s.solid is None); c.draw(); s.fig.savefig(out, dpi=90); W.close()
print("ALL PASS" if not bad else f"FAILED: {bad}", round(time.time() - T, 1), "s"); sys.stdout.flush(); os._exit(len(bad))
