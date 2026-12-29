"""Slices through a finished run, moved with the mouse. The same window for QGIS and ArcGIS Pro, and on its own:

    python vs3dt_slicer.py <run folder>

On the map: drag the west-east line, the south-north line, or line A-B (its ends, or its middle to move all of it). A click elsewhere brings the first two lines
there, and a drag with the right button draws a new line A-B. Dragging in the west-east slice moves the south-north line, and the other way round.
Buttons choose the variable: what the run has saved, with water quality and velocities. Sliders choose the time, the layer of the map and the depth of the slices."""
import datetime as dt, json, sys
from pathlib import Path
import numpy as np
sys.path[:0] = [d for d in [str(Path(__file__).resolve().parent)] if d not in sys.path]
import vs3dt_tools as v

UNIT = {"HEAD": "m", "THETA": "", "CONC": "", "TOTAL": "m", "SAT": "", "VX": "m/day", "VY": "m/day", "VZ": "m/day"}
ORDER = ("THETA", "SAT", "HEAD", "TOTAL", "DO", "NO3", "CL", "BOD", "CONC", "VX", "VY", "VZ")
COLORS = dict(we="#c2410c", sn="#7c3aed", ab="#111827")
HELP = "Drag a line on the map, or the ends or the middle of A-B. Click: both straight lines come here. Right button: draw a new line A-B."

def names_of(R):
    """The variables of a run: [(name in the file, title, unit, colours)]."""
    import vs3dt_quality as wq
    have = [*R.data[0], "TOTAL"]; out = []
    for k in [*(q for q in ORDER if q in have), *(q for q in have if q not in ORDER)]:
        q = k.lower()
        if q in wq.KEYS: r = wq.RAMP[q]; c = r[0].lower() if r[0] in ("Viridis", "Magma", "Plasma", "Inferno", "Cividis") else r[0]; out.append((k, wq.NAMES[q], "mg/L", f"{c}_r" if r[1] else c))
        else: out.append((k, v.LABEL.get(k, k.capitalize()), UNIT.get(k, ""), v.CMAP.get(k, "RdBu" if k.startswith("V") else "viridis")))
    return out
def first_day(run):
    for f in ("columns.json", "setup.json"):
        try: q = json.loads((run / f).read_text(encoding="utf-8")); return dt.datetime.fromisoformat(str(q.get("start") or (q.get("climate") or {})["start"])[:10])
        except (OSError, ValueError, KeyError, TypeError): pass
    return None
def streams(run):
    """Lines of the streams, from the data of the run; none when it has no such file."""
    try:
        from osgeo import ogr
        ogr.UseExceptions(); f = next(q for q in (run / "maps/watershed.gpkg", run / "data/watershed.gpkg") if q.exists()); d = ogr.Open(str(f)); L = d.GetLayerByName("streams"); out = []
        for q in L:
            g = q.GetGeometryRef(); out += [np.array(p.GetPoints())[:, :2] for p in ([g] if g.GetGeometryCount() == 0 else [g.GetGeometryRef(i) for i in range(g.GetGeometryCount())])]
        return out
    except Exception: return []

class Slicer:
    def __init__(s, run, fig, window=None):
        """fig: an empty figure that has a live canvas. window(title): makes another one for the 3D view."""
        from matplotlib.widgets import Button, RadioButtons, Slider
        s.run = Path(run); s.R = R = v.Results(s.run / "model.vsb"); s.fig, s.window = fig, window; s.V = names_of(R); s.iv = 0; s.n, s.k = len(R.times) - 1, 0; s.day0 = first_day(s.run); s.drag = None; s.solid = None; s.back = None; s.iso, s.lined = [], False
        x, y = R.x, R.y; on = R.active.any(0); s.box = (x[0], x[-1], y[0], y[-1])
        if R.mesh is not None: px, py = R.mesh.x[on], R.mesh.y[on]
        else: X, Y = np.meshgrid(R.xc, R.yc); px, py = X[on], Y[on]
        s.cx, s.cy = float(np.median(px)), float(np.median(py)); a, b = np.percentile(px, [15, 85]), np.percentile(py, [15, 85]); s.ab = [[float(a[0]), float(b[0])], [float(a[1]), float(b[1])]]
        s.number = np.broadcast_to(np.arange(int(np.prod(R.shape[1:]))).reshape(R.shape[1:]), R.shape).astype(float); s.zb = R.zb.reshape(R.nz + 1, -1); s.full = float(np.nanmax(R.zb[0] - R.zb[-1])); s.deep = s.full
        fig.clear(); s.map = fig.add_axes((.215, .33, .33, .60)); s.bar = fig.add_axes((.215, .235, .33, .018)); s.ax = dict(we=fig.add_axes((.61, .715, .37, .215)), sn=fig.add_axes((.61, .43, .37, .215)), ab=fig.add_axes((.61, .145, .37, .215)))
        h = min(.6, .043 * len(s.V) + .03); q = fig.add_axes((.01, .93 - h, .155, h)); q.set_title("Variable", fontsize=10, loc="left"); q.set_frame_on(False); s.pick = RadioButtons(q, [t for _, t, _, _ in s.V], active=0); [t.set_fontsize(9) for t in s.pick.labels]; s.pick.on_clicked(s.choose)
        s.sl = {}
        for i, (k, t, lo, hi, now, step) in enumerate((("n", "Time", 1, len(R.times), s.n + 1, 1), ("k", "Layer of the map", 1, R.nz, 1, 1), ("deep", "Slices down to, m", min(1., s.full / 2), s.full, s.full, None))):
            if hi > lo: s.sl[k] = Slider(fig.add_axes((.215, .155 - .042 * i, .27, .022)), t, lo, hi, valinit=now, valstep=step, valfmt="%d" if step else "%.1f"); s.sl[k].on_changed(lambda x, k=k: s.slide(k, x))
        s.go = {}
        for i, (t, f) in enumerate((("3D view", s.view3d), ("Save picture", s.save), ("Contours", s.contours))): s.go[t] = Button(fig.add_axes((.01, .20 - .055 * i, .095, .042)), t); s.go[t].on_clicked(lambda e, f=f: f())
        s.note = fig.text(.01, .012, HELP, fontsize=8.5, color="0.3"); s.says = fig.text(.61, .06, "", fontsize=9)
        from matplotlib.collections import LineCollection, PolyCollection
        from matplotlib.ticker import FuncFormatter
        g = R.mesh.polygons() if R.mesh is not None else [np.array([(x[i], y[j]), (x[i + 1], y[j]), (x[i + 1], y[j + 1]), (x[i], y[j + 1])]) for j in range(R.ny) for i in range(R.nx)]; s.on = np.where(on.ravel())[0]
        s.cells = s.map.add_collection(PolyCollection([g[i] for i in s.on], edgecolors="face", linewidths=.2)); L = streams(s.run); L and s.map.add_collection(LineCollection(L, colors="#1f6fd6", linewidths=.9, alpha=.8)); e = .02 * max(np.ptp(x), np.ptp(y)); s.map.set(xlim=(x[0] - e, x[-1] + e), ylim=(y[0] - e, y[-1] + e), aspect="equal"); s.map.set_anchor("C")
        t = max(np.ptp(x), np.ptp(y)) / 5; t = min((q * 10. ** p for p in range(1, 7) for q in (1, 2, 5)), key=lambda q: abs(q - t)); s.map.set_xticks(np.arange(x[0], x[-1] + 1, t)); s.map.set_yticks(np.arange(y[0], y[-1] + 1, t))
        s.map.xaxis.set_major_formatter(FuncFormatter(lambda q, _: f"{(q - x[0]) / 1000:g}")); s.map.yaxis.set_major_formatter(FuncFormatter(lambda q, _: f"{(q - y[0]) / 1000:g}")); s.map.set(xlabel="km", ylabel="km"); s.map.xaxis.set_label_coords(1.03, -.02)
        halo = dict(solid_capstyle="round"); s.line = dict(we=s.map.plot([], [], color=COLORS["we"], lw=2.2, **halo)[0], sn=s.map.plot([], [], color=COLORS["sn"], lw=2.2, **halo)[0], ab=s.map.plot([], [], color=COLORS["ab"], lw=2.2, marker="o", ms=8, mfc="white", mew=2, **halo)[0]); s.end = [s.map.annotate(t, (0, 0), xytext=(8, 6), textcoords="offset points", weight="bold", bbox=dict(fc="white", ec="none", alpha=.75, pad=1)) for t in "AB"]
        s.color(); s.paint(); s.move("we", "sn", "ab"); c = fig.canvas; s.ids = [c.mpl_connect(n, f) for n, f in (("button_press_event", s.press), ("motion_notify_event", s.motion), ("button_release_event", s.release), ("key_press_event", s.key))]; fig._vs3dt = s                  # keeps the controls alive

    # ---- values and colours
    @property
    def name(s): return s.V[s.iv][0]
    def values(s): return np.where(s.R.active, v.field(s.R, s.name, s.n), np.nan).reshape(s.R.nz, -1)
    def color(s):
        """One range for all times, so that colours can be compared."""
        import matplotlib as mpl
        T = sorted(set(np.linspace(0, len(s.R.times) - 1, min(12, len(s.R.times))).round().astype(int))); a = np.concatenate([np.where(s.R.active, v.field(s.R, s.name, i), np.nan).ravel()[::max(1, s.R.active.size // 200000)] for i in T]); kw, _ = v._look(s.name, a, {}); s.norm = kw.get("norm") or mpl.colors.Normalize(kw.get("vmin", 0), kw.get("vmax", 1)); s.cmap = mpl.colormaps[s.V[s.iv][3]]
        s.bar.clear(); s.fig.colorbar(mpl.cm.ScalarMappable(s.norm, s.cmap), cax=s.bar, orientation="horizontal"); s.bar.tick_params(labelsize=8); s.cells.set_cmap(s.cmap); s.cells.set_norm(s.norm)
    def when(s): t = float(s.R.times[s.n]); return f"day {t:g}" if s.day0 is None else f"{s.day0 + dt.timedelta(days=t):%Y-%m-%d}"
    def label(s): _, t, u, _ = s.V[s.iv]; return f"{t}, {u}" if u and u not in t else t
    def paint(s): s.a = s.values(); s.h = np.where(s.R.active, s.R.get("HEAD", s.n), np.nan).reshape(s.R.nz, -1) if "HEAD" in s.R.data[s.n] else None; s.cells.set_array(s.a[s.k, s.on]); s.map.set_title(f"{s.label()}\nlayer {s.k + 1}, {s.when()}" + s.isolines(), fontsize=10)
    def isolines(s):
        """Contour lines of the layer on the map, with a round interval. Returns the words for the title."""
        [q.remove() for q in s.iso]; s.iso = []                 # its labels go with it
        if not s.lined: return ""
        from matplotlib.tri import Triangulation
        from vs3dt_contour import interval, levels, text
        a = s.a[s.k, s.on]
        if not hasattr(s, "tri"):
            R = s.R; X, Y = (R.mesh.x, R.mesh.y) if R.mesh is not None else (q.ravel() for q in np.meshgrid(R.xc, R.yc)); x, y = X[s.on], Y[s.on]
            if len(x) < 4: return ""
            s.tri = Triangulation(x - x[0], y - y[0]); s.tri.x, s.tri.y = x, y; T = s.tri.triangles; d = np.max([np.hypot(x[T[:, i]] - x[T[:, j]], y[T[:, i]] - y[T[:, j]]) for i, j in ((0, 1), (1, 2), (2, 0))], axis=0); s.wide = d > 4 * np.median(d)          # no lines across a bay in the boundary
        ok = np.isfinite(a)
        if ok.sum() < 4 or np.ptp(a[ok]) < 1e-9: return ", no contours: one value"
        lo, hi = np.percentile(a[ok], [.5, 99.5]); step = interval(lo, hi) if hi > lo else interval(a[ok].min(), a[ok].max()); V = levels(a[ok].min(), a[ok].max(), step)
        if not V or len(V) > 200: return ", no contours"
        s.tri.set_mask(s.wide | ~ok[s.tri.triangles].all(1)); box = s.map.get_xlim(), s.map.get_ylim(); c = s.map.tricontour(s.tri, np.where(ok, a, 0.), levels=V, colors="#262626", linewidths=[1.5 if round(q / step) % 5 == 0 else .6 for q in V], linestyles="solid"); s.map.clabel(c, fontsize=7.5, fmt=lambda q: text(q, step)); s.map.set(xlim=box[0], ylim=box[1]); s.iso = [c]; return f", contours every {step:g}"
    def contours(s): s.lined = not s.lined; s.paint(); s.back = None; s.fig.canvas.draw_idle()

    # ---- the slices
    def path(s, w): x0, x1, y0, y1 = s.box; return dict(we=[(x0, s.cy), (x1, s.cy)], sn=[(s.cx, y0), (s.cx, y1)], ab=s.ab)[w]
    def move(s, *which):
        """Draw these slices again, and their lines on the map."""
        for w in which:
            p = s.path(w); s.line[w].set_data(*np.array(p).T); s.slice(w)
        [t.set(position=(8, 6)) or setattr(t, "xy", tuple(q)) for t, q in zip(s.end, s.ab)]; s.cross(); s.quick() if s.back is not None else s.fig.canvas.draw_idle()
    def moving(s): return [*s.line.values(), *s.end, *s.ax.values()]
    def still(s):
        """Keep a picture of all that does not move, so that a drag draws only the lines and the slices."""
        c = s.fig.canvas
        if not getattr(c, "supports_blit", False): return
        [q.set_visible(False) for q in s.moving()]; c.draw(); s.back = c.copy_from_bbox(s.fig.bbox); [q.set_visible(True) for q in s.moving()]; s.quick()
    def quick(s): c = s.fig.canvas; c.restore_region(s.back); [s.fig.draw_artist(q) for q in s.moving()]; c.blit(s.fig.bbox)
    def slice(s, w):
        from matplotlib.collections import PolyCollection
        ax = s.ax[w]; ax.clear(); e, _, c = v.section(s.R, s.number, line=s.path(w)); c = c[0]; ok = np.isfinite(c); i = np.where(ok)[0]; title = dict(we="West to east", sn="South to north", ab="A to B")[w]
        ax.set_title(title, fontsize=10, color=COLORS[w], loc="left", weight="bold"); ax.tick_params(labelsize=8); ax.set_ylabel("Elevation, m", fontsize=8); s.at = getattr(s, "at", {}); s.at[w] = (e, c)
        if not len(i): ax.text(.5, .5, "This line does not cross the model", transform=ax.transAxes, ha="center"); return
        c = c[i].astype(int); z, a = s.zb[:, c], s.a[:, c]; k, m = np.where(np.isfinite(a)); L, R = e[i][m], e[i + 1][m]
        ax.add_collection(PolyCollection(np.stack([np.stack([L, z[k, m]], 1), np.stack([R, z[k, m]], 1), np.stack([R, z[k + 1, m]], 1), np.stack([L, z[k + 1, m]], 1)], 1), array=a[k, m], cmap=s.cmap, norm=s.norm, edgecolors="face", linewidths=.2))
        g = np.full(len(e) - 1, np.nan); g[i] = z[0]; ax.step(e, np.r_[g, g[-1]], where="post", color="0.25", lw=.8)
        if s.h is not None:
            h = s.h[:, c]; zc = (z[1:] + z[:-1]) / 2; wet = np.nan_to_num(h, nan=-1.) >= 0; q = wet.argmax(0); j = np.arange(len(c)); u = np.maximum(q - 1, 0); below, above = h[q, j], h[u, j]; top = (q == 0) | ~np.isfinite(above)
            with np.errstate(all="ignore"): t = np.where(top, zc[q, j] + below, zc[q, j] + (zc[u, j] - zc[q, j]) * below / (below - above))
            t = np.where(wet.any(0), t, np.nan); y = np.full(len(e) - 1, np.nan); y[i] = t; ax.plot((e[1:] + e[:-1]) / 2, y, color="#0b3c8c", lw=1.5, label="Water table"); w == "we" and np.isfinite(t).any() and ax.legend(loc="upper right", bbox_to_anchor=(1, 1.19), fontsize=8, frameon=False)
        lo, hi = float((z[0] - np.minimum(s.deep, z[0] - z[-1])).min()), float(z[0].max()); ax.set(xlim=(e[i[0]], e[i[-1] + 1]), ylim=(lo - .03 * (hi - lo), hi + .06 * (hi - lo)))
        if w == "ab": ax.set_xlabel("Distance, m", fontsize=8)
    def cross(s):
        """Where the other straight line crosses each slice."""
        for w, d, o in (("we", s.cx - s.box[0], "sn"), ("sn", s.cy - s.box[2], "we")):
            [q.remove() for q in s.ax[w].lines if q.get_gid() == "cross"]; q = s.ax[w].axvline(d, color=COLORS[o], lw=1.4, ls="--"); q.set_gid("cross")

    # ---- mouse and controls
    def busy(s): return bool(getattr(getattr(s.fig.canvas, "toolbar", None), "mode", ""))          # zooming or panning with the toolbar
    def near(s, e):
        """What lies under the mouse on the map."""
        P = lambda q: s.map.transData.transform(q); m = np.array([e.x, e.y]); A, B = P(s.ab[0]), P(s.ab[1])
        for i, q in ((0, A), (1, B)):
            if np.hypot(*(m - q)) < 12: return i
        d = B - A; t = np.clip(np.dot(m - A, d) / max(np.dot(d, d), 1e-9), 0, 1)
        if np.hypot(*(m - A - t * d)) < 7: return "ab"
        x, y = P((s.cx, s.cy)); D = dict(sn=abs(m[0] - x), we=abs(m[1] - y)); w = min(D, key=D.get); return w if D[w] < 7 else None
    def clip(s, x, y): a, b, c, d = s.box; f = 1e-6; return float(np.clip(x, a + f * (b - a), b - f * (b - a))), float(np.clip(y, c + f * (d - c), d - f * (d - c)))
    def press(s, e):
        if s.busy() or e.xdata is None: return
        if e.inaxes is s.map:
            x, y = s.clip(e.xdata, e.ydata)
            if e.button == 3: s.ab = [[x, y], [x, y]]; s.drag = 1; return s.still()
            if e.button != 1: return
            s.drag = s.near(e); s.last = (x, y); s.still()
            if s.drag is None: s.cx, s.cy = x, y; s.drag = "both"; s.move("we", "sn")
        elif e.button == 1 and e.inaxes in (s.ax["we"], s.ax["sn"]): s.drag = "in_we" if e.inaxes is s.ax["we"] else "in_sn"; s.still(); s.motion(e)
    def motion(s, e):
        if s.drag is None: return s.tell(e)
        if e.xdata is None: return
        g = s.drag
        if g in ("in_we", "in_sn"):
            if e.inaxes is not s.ax[g[3:]]: return
            if g == "in_we": s.cx = s.clip(s.box[0] + e.xdata, s.cy)[0]; s.move("sn")
            else: s.cy = s.clip(s.cx, s.box[2] + e.xdata)[1]; s.move("we")
            return
        if e.inaxes is not s.map: return
        x, y = s.clip(e.xdata, e.ydata)
        if g == "we": s.cy = y; s.move("we")
        elif g == "sn": s.cx = x; s.move("sn")
        elif g == "both": s.cx, s.cy = x, y; s.move("we", "sn")
        elif g == "ab":
            d = np.subtract((x, y), s.last); q = [np.add(p, d) for p in s.ab]
            if all(np.allclose(s.clip(*p), p) for p in q): s.ab = [list(map(float, p)) for p in q]; s.last = (x, y); s.move("ab")
        else: s.ab[g] = [x, y]; np.hypot(*np.subtract(*s.ab)) > 0 and s.move("ab")
    def release(s, e):
        g, s.drag, s.back = s.drag, None, None
        if g is not None: s.fig.canvas.draw_idle()
        if g is not None and s.solid is not None: s.draw3d()
    def tell(s, e):
        """The value under the mouse."""
        t = ""
        if e.xdata is not None and e.inaxes is s.map:
            c = v.section(s.R, s.number, line=[(e.xdata, e.ydata), (e.xdata + 1e-3, e.ydata)], samples=1)[2][0][0]; t = "" if not np.isfinite(c) else f"Map: {s.a[s.k, int(c)]:.4g}"
        elif e.xdata is not None:
            for w, ax in s.ax.items():
                if e.inaxes is ax and w in getattr(s, "at", {}):
                    d, c = s.at[w]; i = int(np.clip(np.searchsorted(d, e.xdata) - 1, 0, len(c) - 1))
                    if np.isfinite(c[i]):
                        z = s.zb[:, int(c[i])]; k = int(np.searchsorted(-z, -e.ydata)) - 1
                        if 0 <= k < s.R.nz: t = f"{s.label()}: {s.a[k, int(c[i])]:.4g}   (layer {k + 1}, {z[0] - e.ydata:.2f} m deep)"
        if t != s.says.get_text(): s.says.set_text(t); s.fig.canvas.draw_idle()
    def redraw(s): s.paint(); s.move("we", "sn", "ab"); s.solid is not None and s.draw3d()
    def choose(s, t): s.iv = [q[1] for q in s.V].index(t); s.color(); s.redraw()
    def slide(s, k, x):
        if k == "deep": s.deep = float(x); return s.move("we", "sn", "ab")
        if int(x) - 1 == getattr(s, k): return
        setattr(s, k, int(x) - 1)
        if k == "k": s.cells.set_array(s.a[s.k, s.on]); s.map.set_title(f"{s.label()}\nlayer {s.k + 1}, {s.when()}", fontsize=10); s.fig.canvas.draw_idle()
        else: s.redraw()
    def key(s, e):
        """Arrow keys: earlier and later, the layer above and the layer below."""
        k, d = {"right": ("n", 1), "left": ("n", -1), "down": ("k", 1), "up": ("k", -1)}.get(e.key, (None, 0))
        if k in s.sl: q = s.sl[k]; q.set_val(float(np.clip(q.val + d, q.valmin, q.valmax)))
    def view3d(s):
        if s.window is None: return
        s.solid = s.window(f"VS3DT slices in 3D: {s.run.name}"); s.solid.canvas.mpl_connect("close_event", lambda e: setattr(s, "solid", None)); s.angle = (30, -60); s.draw3d()
    def draw3d(s):
        f = s.solid
        if f.axes: s.angle = (f.axes[0].elev, f.axes[0].azim)
        f.clear(); ax = f.add_subplot(projection="3d"); a = s.a.reshape(s.R.shape); v.plot_fence(s.R, a, lines=[s.path(w) for w in ("we", "sn", "ab") if np.hypot(*np.subtract(*s.path(w))) > 0], ax=ax, title=f"{s.label()}, {s.when()}", cmap=s.cmap, norm=s.norm, unit=s.label(), elev=s.angle[0], azim=s.angle[1]); f.canvas.draw_idle()
    def save(s):
        d = s.run / "plots"; d.mkdir(exist_ok=True); i = 1
        while (d / f"slices_{i}.png").exists(): i += 1
        s.fig.savefig(d / f"slices_{i}.png", dpi=160); s.note.set_text(f"Saved: {d / f'slices_{i}.png'}"); s.fig.canvas.draw_idle()

def open_qt(run, parent=None):
    """The slicer in a window of QGIS, or of another program with Qt. Returns the window."""
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as Canvas, NavigationToolbar2QT as Bar
    from matplotlib.figure import Figure
    from qgis.PyQt.QtCore import Qt
    from qgis.PyQt.QtWidgets import QDialog, QVBoxLayout
    held = []
    def window(title, size=(9, 6.5)):
        w = QDialog(parent); w.setWindowFlags(Qt.WindowType.Window); w.setWindowTitle(title); f = Figure(figsize=size); c = Canvas(f); c.setFocusPolicy(Qt.FocusPolicy.StrongFocus); b = QVBoxLayout(w); b.setContentsMargins(0, 0, 0, 0); b.addWidget(Bar(c, w)); b.addWidget(c, 1); w.resize(int(size[0] * 95), int(size[1] * 95)); w.finished.connect(lambda *_: f.canvas.callbacks.process("close_event", None)); w.show(); w.figure = f; held.append(w); return f
    f = window(f"VS3DT slices: {Path(run).name}", (13.5, 8.2)); w = held[0]; w.held = held; w.slicer = Slicer(run, f, window); return w
def main(run):
    import matplotlib
    for b in ("QtAgg", "TkAgg", "MacOSX"):
        try: matplotlib.use(b, force=True); import matplotlib.pyplot as plt; f = plt.figure(figsize=(13.5, 8.2)); break
        except Exception: pass
    else: raise SystemExit("This Python has no window system for figures.")
    def window(title): g = plt.figure(figsize=(9, 6.5)); g.canvas.manager.set_window_title(title); g.show(); return g
    [matplotlib.rcParams[f"keymap.{k}"].remove(q) for k, q in (("back", "left"), ("forward", "right")) if q in matplotlib.rcParams[f"keymap.{k}"]]; f.canvas.manager.set_window_title(f"VS3DT slices: {Path(run).name}"); Slicer(run, f, window); plt.show()
if __name__ == "__main__": main(sys.argv[1])
