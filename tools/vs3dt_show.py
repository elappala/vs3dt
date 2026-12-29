"""Open a finished run in QGIS: all its maps, also those that change with time. Nothing is downloaded or computed again by the model.

In QGIS: Plugins > VS3DT > Open a finished run. From the Python console or a notebook in QGIS:
    import sys; sys.path.insert(0, "/path/to/VS3DT/tools"); import vs3dt_show; vs3dt_show.show("/path/to/VS3DT/runs/my_area")
Maps that the notebook wrote are read as they are. Without them, or when the model is newer, they are made from the output files (model.vsb, model.vsu).
"""
import datetime as dt, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
ISO = "%Y-%m-%dT%H:%M:%S"
# file: title, colours, reversed, lowest value (None = 1 percent of the values)
MAPS = {"depth_to_water_m": ("Depth to water, m", "Blues", True, None), "water_table_m": ("Water table elevation, m", "Viridis", False, None), "moisture_0.1m": ("Moisture content 0.1 m deep", "YlGnBu", False, None), "moisture_0.5m": ("Moisture content 0.5 m deep", "YlGnBu", False, None),
        "moisture_1m": ("Moisture content 1 m deep", "YlGnBu", False, None), "irrigation_mm_a_year": ("Irrigation, mm a year", "YlGnBu", False, 0.), "concentration_top_1m": ("Largest concentration in the top metre", "Magma", True, None)}
TIME = {"in_rain_mm_d": ("Input: precipitation, mm/day", "Blues", False, 0.), "in_demand_mm_d": ("Input: evaporative demand, mm/day", "Oranges", False, 0.), "in_temperature_c": ("Input: mean temperature, degrees C", "RdYlBu", True, None),
        "out_moisture_0.1m": ("Output: moisture content 0.1 m deep", "YlGnBu", False, None), "out_moisture_0.5m": ("Output: moisture content 0.5 m deep", "YlGnBu", False, None), "out_moisture_1m": ("Output: moisture content 1 m deep", "YlGnBu", False, None),
        "out_depth_to_water_m": ("Output: depth to water, m", "Blues", True, 0.), "out_water_table_m": ("Output: water table elevation, m", "Viridis", False, None), "out_surface_depth_mm": ("Output: water on the surface, mm", "Blues", False, 0.),
        "out_flow_log10_L_s": ("Output: flow over land and in streams, log10 of L/s", "Blues", False, -3.), "out_infiltration_mm_d": ("Output: infiltration, mm/day", "Greens", False, 0.), "out_seepage_mm_d": ("Output: seepage to the surface, mm/day", "Purples", False, 0.),
        "out_recharge_mm_d": ("Output: net recharge, mm/day", "RdBu", False, None), "out_et_mm_d": ("Output: evapotranspiration, mm/day", "YlGn", False, 0.), "out_snow_mm": ("Output: snow, mm of water", "PuBu", False, 0.), "out_concentration": ("Output: largest concentration in the top metre", "Magma", True, 0.)}
import vs3dt_quality as _wq
MAPS.update(_wq.MAP_NAMES); TIME.update({f"out_{k}": ("Output: " + q[0], *q[1:]) for k, q in _wq.MAP_NAMES.items()})
POINTS = {"wq_stations": ("Water quality stations", {"name": "circle", "color": "46,139,87", "outline_color": "0,0,0", "size": "3.6"}), "hydrograph_points": ("Hydrograph points", {"name": "pentagon", "color": "122,31,162", "outline_color": "0,0,0", "size": "4"}), "usgs_gauges": ("USGS stream gauges", {"name": "triangle", "color": "224,123,0", "outline_color": "0,0,0", "size": "4.5"}), "discharges": ("Discharges into streams (NPDES)", {"name": "diamond", "color": "209,73,91", "size": "3.2"}),
          "land_application": ("Wastewater spread on land", {"name": "circle", "color": "120,170,60", "size": "3"}), "culverts": ("Culverts", {"name": "square", "color": "70,70,70", "size": "1.6"})}
SHED = (("outlet", "Outlet", "point", {"name": "star", "color": "255,0,0", "size": "4"}), ("streams", "Streams", "line", {"color": "31,111,214", "width": "0.5"}), ("boundary", "Watershed boundary", "polygon", {"style": "no", "outline_color": "0,0,0", "outline_width": "0.5"}))

def finished(run):
    """True when the model ran to its end and its output is there."""
    run = Path(run); f = run / "model.lst"
    if not (f.exists() and (run / "model.vsb").exists()): return False
    with open(f, "rb") as o: o.seek(0, 2); o.seek(max(0, o.tell() - 4000)); return b"NORMAL END" in o.read()
def runs(folder):
    """Finished runs in a folder, newest first: [(name, folder, last day of the run or None), ...]"""
    q = [d for d in Path(folder).glob("*") if d.is_dir() and finished(d)]; return [(d.name, d, about(d)["end"]) for d in sorted(q, key=lambda d: -(d / "model.vsb").stat().st_mtime)]
def about(run):
    """First and last day and coordinate system of a run, from setup.json or model_info.json. What is not known is None."""
    run = Path(run); s = json.loads((run / "setup.json").read_text(encoding="utf-8")) if (run / "setup.json").exists() else {}; i = json.loads((run / "model_info.json").read_text(encoding="utf-8")) if (run / "model_info.json").exists() else {}
    c = s.get("climate") or {}; a = str(c.get("start") or i.get("start") or "")[:10] or None; b = str(c.get("end") or i.get("end") or "")[:10] or None; crs = s.get("crs") or i.get("crs")
    if (a is None or crs is None) and (run / "qgis.json").exists(): J = json.loads((run / "qgis.json").read_text(encoding="utf-8")); a = a or str((J.get("range") or [""])[0])[:10] or None; b = b or str((J.get("range") or ["", ""])[1])[:10] or None; crs = crs or J.get("crs")
    return dict(start=a, end=b, crs=crs)
def have_maps(run):
    """True when the maps of the run are there and not older than its output."""
    run = Path(run); f = [*(run / "maps").glob("*.tif"), *(run / "maps/time").glob("out_*.tif")]; return bool(f) and any(q.parent.name == "time" for q in f) and min(q.stat().st_mtime for q in f) >= (run / "model.vsb").stat().st_mtime - 1

def unnamed(run):
    """True when the watershed of a run was made without the names of its streams."""
    import vs3dt_names as vn
    f = next((f for f in (Path(run) / "maps/watershed.gpkg", Path(run) / "data/watershed.gpkg") if f.exists()), None)
    try: return f is not None and vn.read_layers(f) is None
    except RuntimeError: return False
def make_maps(run, start, crs, tell=print):
    """Maps from the output files of the model: the last output, and every saved time."""
    import vs3dt_tools as v
    run = Path(run); M = run / "maps"; (M / "time").mkdir(parents=True, exist_ok=True); tell("Reading the output of the model"); R = v.Results(run / "model.vsb"); on = R.active.any(axis=0); day0 = dt.datetime.fromisoformat(str(start)[:10]); at = lambda t: (day0 + dt.timedelta(seconds=round(float(t) * 86400))).strftime("%Y-%m-%d %H:%M:%S")
    if R.mesh is not None: x0, y0, x1, y1 = R.mesh.bounds; fine = max(10., float(np.ceil(np.sqrt((x1 - x0) * (y1 - y0) / 4e6)))); coarse = max(fine, float(np.sqrt(np.percentile(R.mesh.area, 10))))
    else: fine = coarse = None
    N = [n for n, t in enumerate(R.times) if t > 1e-9]
    if not N: raise ValueError("This run has no output after its warm-up.")
    e = np.r_[0., R.times[N]]; names = [at(t) for t in e[1:]]; cut = lambda a: np.where(on, a, np.nan)
    def one(name, a): tell(MAPS[name][0]); v.save_raster(M / f"{name}.tif", cut(a), R, crs, cell=fine)
    def many(name, a): tell(TIME[name][0]); v.save_raster(M / f"time/{name}.tif", cut(np.asarray(a)), R, crs, cell=coarse, names=names)
    wt = {n: R.water_table(n) for n in N}; last = N[-1]; v.save_raster(M / "land_surface_m.tif", cut(R.zb[0]), R, crs, cell=fine); one("depth_to_water_m", np.maximum(R.zb[0] - wt[last], 0)); one("water_table_m", wt[last])
    for d in (.1, .5, 1.): one(f"moisture_{d:g}m", v.slice_depth(R, "THETA", d, last)); many(f"out_moisture_{d:g}m", [v.slice_depth(R, "THETA", d, n) for n in N])
    many("out_depth_to_water_m", [np.maximum(R.zb[0] - wt[n], 0) for n in N]); many("out_water_table_m", [wt[n] for n in N])
    if "CONC" in R.data[-1]: top = lambda n: np.max(np.where((R.zb[0] - R.zc) <= 1, np.nan_to_num(R.get("CONC", n)), 0), axis=0); one("concentration_top_1m", top(last)); many("out_concentration", [top(n) for n in N])
    q = {n: _wq.maps(R, n) for n in N}
    for k in q[last]: one(k, q[last][k]); many(f"out_{k}", [q[n][k] for n in N])
    if (run / "model.vsu").exists():
        S = v.Surface(R, run / "model.vsu"); K = [S.at(R.times[n]) for n in N]; has = set(S.names); many("out_surface_depth_mm", [1000 * S.get("DEPTH", m) for m in K]); many("out_flow_log10_L_s", [np.log10(np.maximum(S.get("FLOW", m) / 86.4, 1e-3)) for m in K])
        f = lambda *k: [1000 * sum(S.get(q, m) - S.get(q, m0) for q in k if q in has) / (b - a) for m0, m, a, b in zip([S.at(0.)] + K[:-1], K, e[:-1], e[1:])]
        for name, k in (("out_infiltration_mm_d", ("INFIL",)), ("out_seepage_mm_d", ("EXFIL",)), ("out_recharge_mm_d", ("RECHARGE",)), ("out_et_mm_d", ("CANEVAP", "SOILEVAP", "OPENEVAP", "TRANSP"))): many(name, f(*k))
        if "SNOW" in has and max(np.nanmax(S.get("SNOW", m)) for m in K) > 1e-6: many("out_snow_mm", [1000 * S.get("SNOW", m) for m in K])
    if R.mesh is not None: tell("Voronoi cells"); v.save_cells(M / "voronoi_cells.gpkg", R, crs, land_surface_m=R.zb[0], depth_to_water_m=np.maximum(R.zb[0] - wt[last], 0), moisture_layer1=R.get("THETA", last)[0])

def bands(f):
    """End of the time of each band, and the range of colours of a GeoTIFF: 1 to 99.5 percent of its values."""
    from osgeo import gdal
    d = gdal.Open(str(f)); q = [d.GetRasterBand(i + 1) for i in range(d.RasterCount)]; a = d.ReadAsArray().astype(float); a = a[a != q[0].GetNoDataValue()]; a = a[np.isfinite(a)]; lo, hi = (np.percentile(a, [1, 99.5]) if a.size else (0., 1.)); return [b.GetDescription() for b in q], float(lo), float(hi)
def layers(run, start=None, last=True, time=True):
    """What to show of a run, from the files in its folder maps, in the form that vs3dt_layers.add reads."""
    run = Path(run); M = run / "maps"; A = []; name = run.name; a = about(run); start = start or a["start"]; day0 = dt.datetime.fromisoformat(start) if start else None
    for k, (t, look) in POINTS.items():
        if (M / f"{k}.geojson").exists(): A.append(dict(kind="vector", file=str(M / f"{k}.geojson"), title=t, shape="point", look=look, show=True))
    g = next((f for f in (M / "watershed.gpkg", run / "data/watershed.gpkg") if f.exists()), None)
    if g is not None:
        from qgis.core import QgsVectorLayer
        A += [dict(kind="vector", file=f"{g}|layername={n}", title=t, shape=k, look=s, show=True, label="name" if n == "streams" else None) for n, t, k, s in SHED if QgsVectorLayer(f"{g}|layername={n}", n, "ogr").isValid()]
    if (M / "voronoi_cells.gpkg").exists(): A.append(dict(kind="vector", file=str(M / "voronoi_cells.gpkg"), title="Voronoi cells", shape="polygon", look={"style": "no", "outline_color": "110,110,110", "outline_width": "0.1"}, show=False))
    T, edge = [], []
    if time:
        for k, (t, ramp, inv, low) in TIME.items():
            f = M / f"time/{k}.tif"
            if not f.exists(): continue
            ends, lo, hi = bands(f); lo = lo if low is None else low; E = [dt.datetime.fromisoformat(q) for q in ends]
            first = E[0] - dt.timedelta(days=1) if k.startswith("in_") else day0 if day0 is not None and day0 < E[0] else E[0] - (E[1] - E[0] if len(E) > 1 else dt.timedelta(days=1)); B = [first] + E; edge += [B[0], B[-1]]
            T.append(dict(file=str(f), title=t, ramp=ramp, invert=inv, span=(lo, max(hi, lo + 1e-6)), times=[(x.strftime(ISO), y.strftime(ISO)) for x, y in zip(B[:-1], B[1:])], show=k == "out_depth_to_water_m"))
    if last:
        for k, (t, ramp, inv, low) in MAPS.items():
            f = M / f"{k}.tif"
            if f.exists(): _, lo, hi = bands(f); lo = lo if low is None else low; A.append(dict(file=str(f), title=t + ("" if k.startswith("irr") else ", last output"), ramp=ramp, invert=inv, span=(lo, max(hi, lo + 1e-6)), show=k == "depth_to_water_m" and not T))
    J = dict(group=f"VS3DT {name}", layers=A); z = next((f for f in (run / "data/dem.tif", M / "land_surface_m.tif") if f.exists()), None)
    if z is not None: J["terrain"] = str(z)
    if T:
        out = next((q for q in T if "/out_" in q["file"].replace("\\", "/")), T[0])["times"]; J["time"] = dict(group=f"VS3DT {name}, through time", layers=T); J["range"] = [min(edge).strftime(ISO), max(edge).strftime(ISO)]; J["step_days"] = float(np.median([(dt.datetime.fromisoformat(b) - dt.datetime.fromisoformat(a)).total_seconds() / 86400 for a, b in out]))
    return J
def show(run, start=None, crs=None, last=True, time=True, again=False, tell=print, names=False):
    """Put the maps of a finished run in the open QGIS project. Returns the number of maps and the titles that could not be read.
    names=True looks up the names of the streams at the USGS, for a run that was made without them."""
    from qgis.core import QgsProject
    import vs3dt_layers as q
    run = Path(run).expanduser().resolve(); a = about(run); start, crs = start or a["start"], crs or a["crs"]
    if not finished(run): raise ValueError(f"{run.name} has not run to its end, so there is no complete output to show.")
    if again or not have_maps(run):
        if not start or not crs: raise ValueError("The first day and the coordinate system of this run are not known. Give start= and crs=.")
        make_maps(run, start, crs, tell)
    if names and unnamed(run):
        import vs3dt_names as vn
        tell("Looking up the names of the streams"); vn.add_to_run(run)
    J = layers(run, start, last, time); tell("Adding the maps to the project"); bad = q.add(QgsProject.instance(), J); return len(J["layers"]) + len(J.get("time", {}).get("layers", ())) - len(bad), bad

# ------------------------------------------------------------------ uncertainty of a calibrated run
def calibrated(run):
    """What an uncertainty analysis of a finished run needs: (factors, None), or (None, why it cannot be done)."""
    run = Path(run); g, b = run / "gauges.json", run / "calibration/best.json"
    if not finished(run): return None, "it has not run to its end."
    if not g.exists() or not json.loads(g.read_text(encoding="utf-8")).get("gauges"): return None, "it has no USGS stream gauge, and the draws are judged by measured streamflow."
    f = json.loads(b.read_text(encoding="utf-8"))["factors"] if b.exists() else json.loads(g.read_text(encoding="utf-8")).get("calibration") or {}
    return (f, None) if f else (None, "it is not calibrated yet. Use step 9 of the guided setup first.")
def uncertainty(run, fit=None, n=32, parallel=None, log=print):
    """Draws of the soil and rock properties around the saved calibration of a run. fit = (first year, last year) for the judgement. Returns (case, result, figure file)."""
    import vs3dt_calibrate as vc
    f, why = calibrated(run)
    if f is None: raise ValueError(f"{Path(run).name}: {why}")
    case = vc.Case(run); fit = fit or years(run); u = vc.uncertainty(case, {**dict.fromkeys(vc.FACTORS, 1.), **f}, fit, None, n=n, parallel=parallel, log=log); return case, u, fit
def years(run):
    """Years for the fit, as in step 9 of the guided setup: without the first and the last year when there are enough."""
    a = about(run); a, b = int(a["start"][:4]), int((dt.date.fromisoformat(a["end"]) - dt.timedelta(days=0)).year); cut = max(a, b - 1) if b > a else b; return min(a + 1, cut), cut

# ------------------------------------------------------------------ the window
DIALOG = None
def window(iface, folder=None, tab=None):
    global DIALOG
    if DIALOG is not None: DIALOG.close()
    DIALOG = make_window(iface, Path(folder) if folder else HERE.parent / "runs"); [DIALOG.tabs.setCurrentIndex(i) for i in range(DIALOG.tabs.count()) if DIALOG.tabs.tabText(i) == tab]; DIALOG.show(); return DIALOG
def make_window(iface, folder):
    import collections, os, threading
    import vs3dt_contour as vc, vs3dt_hydro as hy
    from vs3dt_stop import Stopped, Token, use
    from qgis.PyQt.QtCore import QDate, Qt, QTimer, QUrl
    from qgis.PyQt.QtGui import QDesktopServices
    from qgis.PyQt.QtWidgets import QApplication, QCheckBox, QComboBox, QDateEdit, QDialog, QDockWidget, QDoubleSpinBox, QFileDialog, QGroupBox, QHBoxLayout, QLabel, QPushButton, QSpinBox, QTabWidget, QVBoxLayout, QWidget
    from qgis.core import QgsCoordinateReferenceSystem, QgsCoordinateTransform, QgsProject, QgsRasterLayer
    from qgis.gui import QgsProjectionSelectionWidget
    class Show(QDialog):
        def __init__(s):
            super().__init__(iface.mainWindow(), Qt.WindowType.Tool); s.setWindowTitle("VS3DT: open a finished run"); s.setMinimumWidth(430); b = QVBoxLayout(s); t = QLabel("Choose a run that is complete."); t.setWordWrap(True); b.addWidget(t)
            r = QHBoxLayout(); s.pick = QComboBox(); s.pick.setMinimumContentsLength(26); r.addWidget(s.pick, 1); q = QPushButton("Other folder ..."); q.setAutoDefault(False); q.clicked.connect(lambda *_: s.browse()); r.addWidget(q); b.addLayout(r); s.tabs = QTabWidget(); b.addWidget(s.tabs)
            def tab(name): w = QWidget(); s.tabs.addTab(w, name); return QVBoxLayout(w)
            b = tab("Maps"); t = QLabel("Puts the maps in the project. The model does not run again, and no weather or soil data are downloaded."); t.setWordWrap(True); b.addWidget(t)
            s.time = QCheckBox("Maps that change with time, for the Temporal Controller"); s.last = QCheckBox("Maps of the last output"); s.again = QCheckBox("Make the maps again from the output of the model"); s.named = QCheckBox("Look up the names of the streams at the USGS, and keep them in the run"); [(w.setChecked(w is not s.again), b.addWidget(w)) for w in (s.time, s.last, s.named, s.again)]
            s.ask = QLabel("This run does not say when it starts or where it is. Give its first day and its coordinate system:"); s.ask.setWordWrap(True); s.day = QDateEdit(QDate(2025, 1, 1)); s.day.setCalendarPopup(True); s.day.setDisplayFormat("yyyy-MM-dd"); s.crs = QgsProjectionSelectionWidget(); [b.addWidget(w) for w in (s.ask, s.day, s.crs)]
            s.note = hy.wrapped(); b.addWidget(s.note); r = QHBoxLayout(); s.figs = QPushButton("Open its figures"); s.figs.setAutoDefault(False); s.figs.clicked.connect(lambda *_: QDesktopServices.openUrl(QUrl.fromLocalFile(str(s.run() / "plots")))); r.addWidget(s.figs); r.addStretch(1); s.go = QPushButton("Show the maps"); s.go.setDefault(True); s.go.clicked.connect(lambda *_: s.do()); r.addWidget(s.go); b.addLayout(r); b.addStretch(1)
            s.d3 = QPushButton("3D view"); s.d3.setToolTip("The maps on the land surface"); s.gl = QPushButton("Globe view"); s.gl.setToolTip("The map that is on the screen now, on the relief of the land, on the globe. Press again for another map or date."); r = QHBoxLayout(); r.addWidget(QLabel("On the land surface")); r.addStretch(1); [(w.setAutoDefault(False), r.addWidget(w)) for w in (s.d3, s.gl)]; s.d3.clicked.connect(lambda *_: s.solid(False)); s.gl.clicked.connect(lambda *_: s.solid(True)); b.addLayout(r)
            b = tab("Contours"); s.cmap = QComboBox(); s.cmap.setMinimumContentsLength(30); s.cmap.currentIndexChanged.connect(lambda *_: s.dates()); r = QHBoxLayout(); r.addWidget(QLabel("Map")); r.addWidget(s.cmap, 1); b.addLayout(r); r = QHBoxLayout(); s.cday = QComboBox(); s.cday.setMinimumContentsLength(14); r.addWidget(QLabel("Time")); r.addWidget(s.cday, 1); b.addLayout(r)
            r = QHBoxLayout(); s.cstep = QDoubleSpinBox(); s.cstep.setDecimals(4); s.cstep.setRange(0., 1e6); s.cstep.setSpecialValueText("automatic"); s.cbase = QDoubleSpinBox(); s.cbase.setDecimals(3); s.cbase.setRange(-1e6, 1e6); s.csoft = QComboBox(); [s.csoft.addItem(t, k) for k, t, _ in vc.SMOOTH]; s.csoft.setCurrentIndex(1); [r.addWidget(w) for w in (QLabel("Interval"), s.cstep, QLabel("Counted from"), s.cbase)]; b.addLayout(r); r = QHBoxLayout(); r.addWidget(QLabel("Smoothing")); r.addWidget(s.csoft, 1); b.addLayout(r)
            s.cpic = QCheckBox("Also save a picture of the map with the contours"); s.cpic.setChecked(True); b.addWidget(s.cpic); s.cnote = hy.wrapped(); b.addWidget(s.cnote); r = QHBoxLayout(); r.addStretch(1); s.cgo = QPushButton("Draw the contours"); s.cgo.setAutoDefault(False); s.cgo.clicked.connect(lambda *_: s.contours()); r.addWidget(s.cgo); b.addLayout(r); b.addStretch(1); s.tabs.currentChanged.connect(lambda i: s.tabs.tabText(i) == "Contours" and s.maps_()); s.cmaps = {}
            b = tab("Slices"); t = QLabel("A map of the run with three cutting lines that you drag: west-east, south-north, and a line A-B in any direction. The slices follow the mouse. Choose the variable (moisture, pressure head, total head, velocities, and the water quality of the run), the time, and the layer of the map. The slices can also stand in a 3D view."); t.setWordWrap(True); b.addWidget(t); s.snote = hy.wrapped(); b.addWidget(s.snote); r = QHBoxLayout(); r.addStretch(1); s.cut = QPushButton("Open the slices"); s.cut.setAutoDefault(False); s.cut.clicked.connect(lambda *_: s.slices()); r.addWidget(s.cut); b.addLayout(r); b.addStretch(1); s.cuts = []
            b = tab("Hydrographs"); s.hnote = hy.wrapped(); s.hlog = QCheckBox("Logarithmic axis for the flow"); s.hlog.setChecked(True); r = QHBoxLayout(); r.addWidget(s.hlog); r.addStretch(1); s.hgo = QPushButton("Save and plot the hydrographs"); s.hgo.setAutoDefault(False); s.hgo.clicked.connect(lambda *_: s.hydrographs()); r.addWidget(s.hgo); b.addWidget(s.hnote); b.addLayout(r)
            s.more = QGroupBox("More places on the streams"); u = QVBoxLayout(s.more); s.pnote = hy.wrapped(); u.addWidget(s.pnote); s.points = hy.make_picker(iface, iface.mapCanvas(), lambda: s.streams(), lambda x, y: s.shed and hy.drained(s.shed, x, y), lambda: s.see()); u.addWidget(s.points); r = QHBoxLayout(); r.addStretch(1); s.phalt = QPushButton("Stop"); s.phalt.setAutoDefault(False); s.phalt.setEnabled(False); s.phalt.clicked.connect(lambda *_: s.stop()); s.pgo = QPushButton("Run a copy with these points"); s.pgo.setAutoDefault(False); s.pgo.clicked.connect(lambda *_: s.more_places()); r.addWidget(s.phalt); r.addWidget(s.pgo); u.addLayout(r); b.addWidget(s.more); b.addStretch(1); s.shed = None
            b = tab("Uncertainty")
            s.box = QWidget(); u = QVBoxLayout(s.box); u.setContentsMargins(0, 0, 0, 0); s.unote = hy.wrapped(); u.addWidget(s.unote); r = QHBoxLayout(); s.y0, s.y1, s.n, s.par = QSpinBox(), QSpinBox(), QSpinBox(), QSpinBox()
            for w, t, lo, hi, v in ((s.y0, "Years", 1980, 2100, 2025), (s.y1, "to", 1980, 2100, 2025), (s.n, "Draws", 8, 500, 32), (s.par, "At once", 1, 64, max(1, (os.cpu_count() or 2) - 2))): w.setRange(lo, hi); w.setValue(v); r.addWidget(QLabel(t)); r.addWidget(w); w.valueChanged.connect(lambda *_: s.guess())
            u.addLayout(r); r = QHBoxLayout(); r.addStretch(1); s.halt = QPushButton("Stop"); s.halt.setAutoDefault(False); s.halt.setEnabled(False); s.halt.clicked.connect(lambda *_: s.stop()); s.ugo = QPushButton("Run the uncertainty"); s.ugo.setAutoDefault(False); s.ugo.clicked.connect(lambda *_: s.draw()); r.addWidget(s.halt); r.addWidget(s.ugo); u.addLayout(r); b.addWidget(s.box); b.addStretch(1); s.job = None; s.said = collections.deque(); s.timer = QTimer(s); s.timer.timeout.connect(s.look); s.figure = None
            for n, d, e in runs(folder): s.pick.addItem(f"{n}  ({about(d)['start']} to {e})" if e and about(d)["start"] else n, str(d))
            s.pick.currentIndexChanged.connect(lambda *_: s.changed()); s.changed()
        def say(s, t): s.unote.setText(t)
        def run(s): return Path(s.pick.currentData()) if s.pick.count() else None
        def changed(s):
            d = s.run(); [w.setEnabled(d is not None) for w in (s.go, s.d3, s.gl)]
            if d is None: s.note.setText(f"No finished run in {folder}. Use Other folder to look elsewhere."); unknown = False; s.figs.setEnabled(False)
            else: a = about(d); s.figs.setEnabled((d / "plots").is_dir()); unknown = not have_maps(d) and not (a["start"] and a["crs"]); s.note.setText("Its maps are ready." if have_maps(d) else "Its maps are made from the output first. That takes seconds to a few minutes.")
            [w.setVisible(unknown) for w in (s.ask, s.day, s.crs)]; s.named.setVisible(d is not None and unnamed(d))
            if s.job is None:
                f, why = calibrated(d) if d is not None else (None, ""); s.box.setVisible(d is not None); [w.setEnabled(f is not None) for w in (s.y0, s.y1, s.n, s.par, s.ugo)]
                if f is not None: y = years(d); [(w.blockSignals(True), w.setValue(q), w.blockSignals(False)) for w, q in zip((s.y0, s.y1), y)]; s.guess()
                elif why: s.say(f"Not possible for this run: {why}")
                flow = d is not None and (d / "model_streamflow.csv").exists(); why = hy.ready(d) if d is not None else ""; s.shed = None; s.points.set([]); s.hgo.setEnabled(flow); s.more.setEnabled(d is not None and not why); m = hy.minutes(d) if d is not None and not why else None
                s.hnote.setText("Daily mean flow at the outlet, and at the gauges and points of this run: a table, statistics and a figure." if flow else "This run has no overland flow, so it has no streamflow." if d is not None else "")
                s.pnote.setText(f"Not possible for this run: {why}" if why else "Flow at a place is counted while the model runs, so new places need a new run. It is a copy of this one, in a folder of its own" + (f"; this run took {m:.0f} minutes." if m and m >= 1 else "."))
            s.adjustSize()
        def guess(s):
            if s.job is not None or s.run() is None: return
            f, _ = calibrated(s.run())
            if f is None: return
            q = s.run() / "calibration/best.json"; one = json.loads(q.read_text(encoding="utf-8")).get("seconds") if q.exists() else None; m = one and one * np.ceil((s.n.value() + 1) / s.par.value()) / 60
            s.say("Runs the model many times with other soil and rock properties, inside the ranges of the sources, around its saved calibration (" + ", ".join(f"{k} {v:.3g}" for k, v in f.items() if abs(v - 1) > 1e-6) + "). The run itself is not changed." + (f" About {m:.0f} minutes, from the time of its calibration runs." if m and m >= 1 else ""))
        def draw(s):
            d, fit, n, par = s.run(), (s.y0.value(), s.y1.value()), s.n.value(), s.par.value()
            if fit[1] < fit[0]: s.say("<b>The last year is before the first.</b>"); return
            s.begin(dict(run=d, say=s.say, done=s.drawn), lambda: uncertainty(d, fit, n, par, s.said.append))
        def buttons(s): return (s.y0, s.y1, s.n, s.par, s.ugo, s.pick, s.hgo, s.points, s.pgo, s.go, s.d3, s.gl)
        def begin(s, J, f):
            """One long job at a time, beside the window. J says where its text goes and what follows."""
            s.token = Token(); s.job = J; s.said.clear(); s.heard = ""; J["was"] = [w.isEnabled() for w in s.buttons()]; [w.setEnabled(False) for w in s.buttons()]; s.halt.setEnabled(True); s.phalt.setEnabled(True)
            def work():
                use(s.token)
                try: J["result"] = f()
                except Stopped: J["error"] = "Stopped."
                except Exception as e: J["error"] = str(e) or type(e).__name__
            s.thread = threading.Thread(target=work, daemon=True); s.thread.start(); s.timer.start(500)
        def stop(s):
            if s.job is not None: s.halt.setEnabled(False); s.phalt.setEnabled(False); s.token.stop(); s.job["say"]("Stopping ...")
        def look(s):
            while s.said: s.heard = str(s.said.popleft()).strip()
            if s.heard and not s.token.stopped: s.job["say"](s.heard + (f": {s.token.text}" if s.token.text and s.job["say"] != s.say else ""))
            if s.thread.is_alive(): return
            s.timer.stop(); J, s.job = s.job, None; [w.setEnabled(k) for w, k in zip(s.buttons(), J["was"])]; s.halt.setEnabled(False); s.phalt.setEnabled(False)
            if "result" not in J: J["say"](f"<b>{J.get('error', 'It ended without a result.')}</b>"); return
            J["done"](J)
        def drawn(s, J):
            import vs3dt_calibrate as vc; case, u, fit = J["result"]; g = vc.plot_uncertainty(case, u, fit); (J["run"] / "plots").mkdir(exist_ok=True); h = J["run"] / "plots/uncertainty.png"; g.savefig(h, dpi=160); s.figure = h; s.figs.setEnabled(True); q = u["balance"]["streamflow"]; w = q["good"] or q["all"]
            s.say(f"{u['runs']} runs, {u['good'] or 'none'} of them fit the gauge. Streamflow {w[0]:.0f} to {w[2]:.0f} mm a year (middle 90 percent of {'those that fit' if q['good'] else 'all runs'}), {q['calibrated']:.0f} as calibrated. The figure is plots/uncertainty.png, the tables are in the folder calibration of the run."); QDesktopServices.openUrl(QUrl.fromLocalFile(str(h)))
        def hydrographs(s, d=None):
            d = d or s.run(); QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try: r = hy.make(d, s.hlog.isChecked(), lambda *_: None)
            except Exception as e: s.hnote.setText(f"<b>No hydrographs.</b> {e}"); return
            finally: QApplication.restoreOverrideCursor()
            import matplotlib.pyplot as plt
            for g in r["figures"]: plt.close(g)
            S = r["rows"]; s.figs.setEnabled(True); s.hnote.setText("; ".join(f"{q['place']}: mean {q['mean_m3_s']:.3g} m³/s, highest {q['highest_m3_s']:.3g} on {q['day_of_highest']}" for q in S[:6]) + (f"; and {len(S) - 6} more" if len(S) > 6 else "") + f". Saved in {d.name}: hydrographs.csv, hydrograph_statistics.csv and plots/hydrographs.png."); s.adjustSize(); QDesktopServices.openUrl(QUrl.fromLocalFile(str(r["files"][2])))
        def streams(s):
            if s.shed is None: s.shed, _, s.where = hy.watershed(s.run())
            return hy.lines_of(s.shed), s.where
        def see(s):
            """The streams of the run on the map, to click on."""
            import vs3dt_layers as q
            d = s.run(); p = QgsProject.instance(); name = f"VS3DT {d.name}, streams"
            if any(l.name() == "Streams" and l.source().startswith(str(d.resolve())) for l in p.mapLayers().values()): return
            J = layers(d, last=False, time=False); J["group"] = name; J["layers"] = [l for l in J["layers"] if l["title"] in ("Outlet", "Streams", "Watershed boundary", "USGS stream gauges", "Hydrograph points")]; empty = not p.mapLayers(); q.add(p, J); L = next((l for l in p.mapLayers().values() if l.name() == "Watershed boundary" and l.source().startswith(str(d.resolve()))), None); c = iface.mapCanvas()
            if L is not None:
                if empty: p.setCrs(L.crs()); c.setDestinationCrs(L.crs())
                e = QgsCoordinateTransform(L.crs(), c.mapSettings().destinationCrs(), p).transformBoundingBox(L.extent()); e.scale(1.15); c.setExtent(e); c.refresh()
        def more_places(s):
            d, P = s.run(), s.points.values()
            if not P: s.pnote.setText("<b>Add at least one point on the map first.</b>"); return
            s.points.on.setChecked(False); s.begin(dict(run=d, say=s.pnote.setText, done=s.placed), lambda: hy.rerun(d, P, log=s.said.append))
        def placed(s, J):
            d = Path(J["result"]); s.pick.insertItem(0, d.name, str(d)); s.pick.setCurrentIndex(0); s.changed(); s.hydrographs(d); s.pnote.setText(f"The run with the new points is {d.name}. It is the run chosen above now.")
        def closeEvent(s, e):
            s.points.hide()
            if s.job is not None: s.token.stop(); s.thread.join(20); s.timer.stop(); s.job = None
            super().closeEvent(e)
        def browse(s):
            f = QFileDialog.getExistingDirectory(s, "Folder of a finished run", str(folder))
            if not f: return
            if not finished(f): s.note.setText(f"<b>{Path(f).name} holds no finished run.</b> Choose the folder that has model.vsb in it."); return
            i = s.pick.findData(str(Path(f)))
            if i < 0: s.pick.insertItem(0, Path(f).name, str(Path(f))); i = 0
            s.pick.setCurrentIndex(i); s.changed()
        def maps_(s):
            """The maps of the run, and the other raster layers of the project."""
            d = s.run(); old = s.cmap.currentText(); s.cmaps = {}
            if d is not None and have_maps(d): s.cmaps = {t: dict(L, own=True) for t, L in vc.maps(d).items()}
            for l in QgsProject.instance().mapLayers().values():
                if isinstance(l, QgsRasterLayer) and l.providerType() == "gdal" and l.source() not in {L["file"] for L in s.cmaps.values()}: s.cmaps[f"Layer: {l.name()}"] = dict(file=l.source(), times=None, own=False)
            s.cmap.blockSignals(True); s.cmap.clear(); s.cmap.addItems(list(s.cmaps)); s.cmap.setCurrentIndex(max(0, s.cmap.findText(old))); s.cmap.blockSignals(False); s.dates(); s.cgo.setEnabled(bool(s.cmaps)); s.cnote.setText("" if s.cmaps else "This run has no maps yet. Press Show the maps in the first tab.")
        def dates(s):
            T = (s.cmaps.get(s.cmap.currentText()) or {}).get("times"); s.cday.clear(); s.cday.setEnabled(bool(T))
            if T: s.cday.addItem("each time", None); [s.cday.addItem(f"{a[:10]} to {b[:10]}", i + 1) for i, (a, b) in enumerate(T)]; s.cday.setCurrentIndex(len(T))
        def contours(s):
            t = s.cmap.currentText(); L = s.cmaps.get(t); d = s.run()
            if L is None: return
            k = dict(step=s.cstep.value() or None, base=s.cbase.value(), soft=s.csoft.currentData(), save=s.cpic.isChecked(), log=lambda *_: None); QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                if L["own"]: i = s.cday.currentData(); r = vc.of_run(d, t, day=L["times"][i - 1][0] if L["times"] and i else None, all_times=bool(L["times"]) and i is None, **k)
                else: r = vc.of_layer(L["file"], Path(QgsProject.instance().homePath() or d or Path.home()) / "contours", t[7:], **k)
                vc.add_qgis(r, f"VS3DT {d.name}, contours" if L["own"] else "VS3DT contours"); text = f"{r['lines']:,} lines, every {r['step']:g}. They are in {r['file']}." + (f" The picture: {r['png']}." if r["png"] else "")
            except Exception as e: text = f"<b>No contours.</b> {e}"
            finally: QApplication.restoreOverrideCursor()
            s.cnote.setText(text)
        def slices(s):
            import vs3dt_slicer as vl
            if s.run() is None: s.snote.setText("<b>Choose a run first.</b>"); return
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try: s.cuts = [w for w in s.cuts if w.isVisible()] + [vl.open_qt(s.run(), iface.mainWindow())]; t = ""
            except Exception as e: t = f"<b>The slices could not be opened.</b> {e}"
            finally: QApplication.restoreOverrideCursor()
            s.snote.setText(t)
        def solid(s, globe):
            """The maps of the run in a 3D view or on the globe. Its maps are put in the project first when they are not there."""
            import vs3dt_globe as vg
            d, p = s.run(), QgsProject.instance(); L = vg.land(p, d)
            if L is None: s.do(); L = vg.land(p, d)
            if L is None: s.note.setText("<b>This run has no land surface that can be shown.</b> Tick to make its maps again, and try once more." if have_maps(d) else s.note.text()); return
            QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try:
                if globe: k, day = vg.globe(iface, L, d / "maps/globe"); t = "The map on the screen" + (f", {day}," if day else "") + " is on the relief of the globe. Press Globe view again after you change the map or the date."
                else: k, new = vg.local(iface, L); t = "The 3D view shows the maps that are ticked in the Layers panel, and follows the Temporal Controller." + (f" The project now uses {L.crs().authid()}, since a 3D view needs metres." if new else "")
                t += f" Heights are drawn {k:g} times too large." if k != 1 else " Heights are drawn to scale."
            except Exception as e: t = f"<b>No {'globe' if globe else '3D'} view.</b> {e}"
            finally: QApplication.restoreOverrideCursor()
            s.note.setText(t)
        def do(s):
            def tell(t): s.note.setText(t + " ..."); QApplication.processEvents()
            d = s.run(); empty = not QgsProject.instance().mapLayers(); a = about(d); start = a["start"] or s.day.date().toString("yyyy-MM-dd"); crs = a["crs"] or (s.crs.crs().toWkt() if s.crs.crs().isValid() else None)
            if not (s.time.isChecked() or s.last.isChecked()): s.note.setText("Tick at least one kind of map."); return
            s.go.setEnabled(False); QApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
            try: n, bad = show(d, start, crs, s.last.isChecked(), s.time.isChecked(), s.again.isChecked(), tell, s.named.isChecked()); text = f"{n} maps of {d.name} are in the project." + (f" Could not be read: {', '.join(bad)}." if bad else "") + (" Press play in the Temporal Controller." if s.time.isChecked() else "")
            except Exception as e: text = f"<b>The run could not be shown.</b> {e}"; n = 0
            finally: QApplication.restoreOverrideCursor(); s.go.setEnabled(True)
            s.note.setText(text)
            if not n: return
            p = QgsProject.instance(); L = next((l for l in p.mapLayers().values() if l.source().startswith(str(d.resolve() / "maps")) and isinstance(l, QgsRasterLayer)), None); c = iface.mapCanvas()
            if L is not None:
                if empty: p.setCrs(L.crs()); c.setDestinationCrs(L.crs())
                e = QgsCoordinateTransform(L.crs(), c.mapSettings().destinationCrs(), p).transformBoundingBox(L.extent()); e.scale(1.2); c.setExtent(e); c.refresh()
            k = next((w for w in iface.mainWindow().findChildren(QDockWidget) if "temporal" in (w.objectName() + w.windowTitle()).lower().replace(" ", "")), None) if s.time.isChecked() else None; k is not None and k.show()
    return Show()
