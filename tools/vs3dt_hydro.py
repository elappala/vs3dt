"""Hydrographs: daily flow at the outlet of a run, and at other places on its streams.

The program writes the flow at the outlet at every time step to model_streamflow.csv, so any finished run gives that hydrograph. Another place needs its
flow counted while the model runs. Set such points before the run (step 8 of the guided setup, or GAUGES in the notebook), or let rerun() run a copy of a
finished model with them.

    import vs3dt_hydro as h
    h.make("runs/my_area")                                         # hydrographs.csv, hydrograph_statistics.csv, plots/hydrographs.png
    h.rerun("runs/my_area", [dict(name="Upper fork", lonlat=(-79.10, 34.62))])      # a copy, runs/my_area_points, with one more place

A point moves to the nearest stream. Its flow is all surface water that leaves the area that drains to it, as for the USGS gauges."""
import datetime as dt, json, re, shutil, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
MOST = 50                                                          # gauges and points together, the limit of gauge_area_file
CFS = 35.3146667
BLUE, RED = "#1f6fd6", "#d1495b"

# ------------------------------------------------------------------ places
def lines_of(shed): return [np.array(l.coords)[:, :2] for l in shed["streams"]]
def snap(lines, x, y, within=100.):
    """The nearest point of the streams (their points are the cells of the DEM) within a distance: (x, y, metres moved), or None."""
    P = np.concatenate(lines) if len(lines) else np.zeros((0, 2))
    if not len(P): return None
    d = np.hypot(P[:, 0] - x, P[:, 1] - y); k = int(d.argmin()); return (float(P[k, 0]), float(P[k, 1]), float(d[k])) if d[k] <= within else None
def drained(shed, x, y): return float(shed["drained_km2"][int(np.abs(shed["y"] - y).argmin()), int(np.abs(shed["x"] - x).argmin())])
def clean(points):
    """Points with a name each, all different."""
    out, used = [], {"outlet"}
    for i, p in enumerate(points):
        n = re.sub(r'[,"\s]+', " ", str(p.get("name") or "")).strip() or f"Point {i + 1}"; k, m = n, 2
        while k.lower() in used: k = f"{n} ({m})"; m += 1
        used.add(k.lower()); out.append(dict(p, name=k))
    return out
def place(points, shed, z, crs, column, areas, within=100., log=print):
    """Points on the grid of a model. column(x, y) gives the column that holds a point; areas(mask) the share of each column under a mask of DEM cells.
    Returns the points on a stream, with x, y, cell, area_km2 (DEM), model_km2 and above (columns that drain to the point, or None: then the flow through its column counts)."""
    import vs3dt_sources as vs, vs3dt_watershed as ww
    L, out = lines_of(shed), []
    for p in clean(points):
        x, y = p["at"] if "at" in p else vs.transform([tuple(p["lonlat"])], 4326, crs)[0]; q = snap(L, x, y, max(within, 1.5 * abs(shed["x"][1] - shed["x"][0])))
        if q is None: log(f"  {p['name']}: no stream within {within:.0f} m, so it gets no hydrograph"); continue
        c = int(column(q[0], q[1]))
        if c < 0: log(f"  {p['name']} is outside the grid, so it gets no hydrograph"); continue
        out.append(dict(p, x=q[0], y=q[1], cell=c, lonlat=[round(float(v), 6) for v in vs.transform([q[:2]], crs, 4326)[0]], area_km2=drained(shed, *q[:2])))
    for p, m in zip(out, ww.above(z, shed, [(p["x"], p["y"]) for p in out], exact=True) if out else ()):
        share, size = areas(m); a = np.nan_to_num(share) > .5; a[p["cell"]] = True; k = float(size[a].sum()) / 1e6; near = .7 < k / max(p["area_km2"], 1e-9) < 1.4; p["above"] = a if near else None; p["model_km2"] = k if near else None      # a small area does not fit the columns: then count what runs through the column
        log(f"  {p['name']}: {p['area_km2']:.2f} km2 drain to it" + (f" ({k:.2f} in the model)" if near else "; too small an area for the grid, so the flow through its column counts"))
    return out
def outlets(shed, crs):
    """The outlets of an area of several watersheds as places, each with a hydrograph of its own."""
    import vs3dt_sources as vs
    n = shed.get("outlet_names") or [""] * len(shed["outlets"]); return [dict(name=f"{q or f'Watershed {k + 1}'}, outlet".replace(",", ""), at=tuple(p), lonlat=[round(float(v), 6) for v in vs.transform([p], crs, 4326)[0]]) for k, (q, p) in enumerate(zip(n, shed["outlets"]))]
def saved(run, points, usgs=(), start=None, climate=None, area_km2=None, stream=None, outlets=1):
    """hydrographs.json: what the columns of model_streamflow.csv are, in their order after time and outlet."""
    P = [dict(name=p["name"], kind="point", lonlat=list(map(float, p["lonlat"])), area_km2=p.get("area_km2"), model_km2=p.get("model_km2")) for p in points]; G = [dict(name=g["name"], kind="usgs", site=str(g["site"]), lonlat=list(map(float, g["lonlat"])), area_km2=g.get("area_km2"), model_km2=g.get("cell_km2")) for g in usgs]
    (Path(run) / "hydrographs.json").write_text(json.dumps(dict(start=start and str(start), climate=climate and str(climate), area_km2=area_km2, stream=stream or "", outlets=outlets, places=P + G), indent=1), encoding="utf-8")
def layer(run, points):
    """The points as a map layer, maps/hydrograph_points.geojson."""
    f = Path(run) / "maps/hydrograph_points.geojson"; f.parent.mkdir(exist_ok=True)
    if not points: f.unlink(missing_ok=True); return None
    f.write_text(json.dumps(dict(type="FeatureCollection", features=[dict(type="Feature", properties=dict(name=p["name"], area_km2=p.get("area_km2")), geometry=dict(type="Point", coordinates=list(map(float, p["lonlat"])))) for p in points])), encoding="utf-8"); return f

# ------------------------------------------------------------------ hydrographs
def read(run):
    """Daily mean flow of a finished run, m3/s: dict(days, start, date, rain, places). A place has name, kind, area_km2, flow, and seen (measured) at a USGS gauge."""
    import vs3dt_names as vn, vs3dt_show as show, vs3dt_tools as v
    run = Path(run); f = run / "model_streamflow.csv"
    if not f.exists(): raise ValueError(f"{run.name} has no overland flow, so it has no streamflow.")
    t = (run / "model.inp").read_text(); u = lambda k: (re.search(rf"^ *{k} *= *'?(\w+)", t, re.M) or ["", ""])[1].lower()
    if (u("lunit") or "m", u("tunit") or "d") != ("m", "d"): raise ValueError("Hydrographs need a model in metres and days.")
    head, D = v.read_rows(f); T = D[:, 0]; h = np.diff(np.r_[T[0], T]); h[0] = v.read_csv(run / "model_cycle.csv")["dt"][1]; ok = T > 1e-9
    if not ok.any() or T[-1] < 1: raise ValueError("This run has no whole day after its warm-up.")
    J = lambda n: json.loads((run / n).read_text(encoding="utf-8")) if (run / n).exists() else {}
    N = J("hydrographs.json"); P = N.get("places") or []; G = {g["column"]: dict(name=g["name"], kind="usgs", site=g["site"], area_km2=g["area_km2"], lonlat=g["lonlat"]) for g in J("gauges.json").get("gauges", [])}
    if len(P) != len(head) - 2: P = [G.get(k, dict(name=k.replace("_", " "), kind="point")) for k in head[2:]]
    s = J("setup.json"); a = N.get("area_km2") or s.get("area_km2") or (J("gauges.json").get("area_m2") or 0) / 1e6 or None; W = [dict(name="Outlet" if N.get("outlets", 1) == 1 else "All outlets", kind="outlet", area_km2=a)] + [dict(p) for p in P]
    for j, p in enumerate(W): e, q = v.daily(T[ok], D[ok, j + 1], h[ok]); p["flow"] = q / 86400
    n = len(e); start = show.about(run)["start"] or N.get("start"); day = dt.date.fromisoformat(start) if start else None; date = [day + dt.timedelta(i) for i in range(n)] if day else None; rain = None; c = s.get("climate") or dict(file=N.get("climate"))
    if day and c.get("file") and (run / c["file"]).exists():
        import vs3dt_sources as vs
        try: q = vs.read_climate(run / c["file"]); m = dict(zip([str(x)[:10] for x in q["date"]], np.asarray(q["rain"], float))); rain = np.array([m.get(str(x), np.nan) for x in date])
        except (ValueError, KeyError): pass
    for p in W:
        g = run / "data/gauges" / f"{p.get('site')}.csv"
        if p["kind"] == "usgs" and day and g.exists():
            import vs3dt_sources as vs
            m = {str(r["date"])[:10]: float(r["flow_m3_s"]) for r in vs.read_table(g) if r["flow_m3_s"] not in ("", None)}; p["seen"] = np.array([m.get(str(x), np.nan) for x in date])
    return dict(run=run.name, days=n, date=date, rain=rain, places=W, stream=N.get("stream") or vn.of_run(run))
def statistics(H):
    R = []; when = lambda i: str(H["date"][i]) if H["date"] else f"day {i + 1}"
    for p in H["places"]: q = p["flow"]; i = int(q.argmax()); V = float(q.sum() * 86400); a = p.get("model_km2") or p.get("area_km2"); R.append(dict(place=p["name"], kind=p["kind"], area_km2=round(a, 3) if a else "", mean_m3_s=round(float(q.mean()), 5), median_m3_s=round(float(np.median(q)), 5), lowest_m3_s=round(float(q.min()), 5), highest_m3_s=round(float(q[i]), 5), day_of_highest=when(i), volume_m3=round(V), depth_mm=round(V / a / 1000, 1) if a else "", days_without_flow=int((q < 1e-6).sum())))
    return R
def plot(H, places=None, log=True):
    """One panel for each place under the rain; m3/s on the left, cubic feet per second on the right."""
    import matplotlib.pyplot as plt
    from matplotlib.dates import AutoDateLocator, ConciseDateFormatter
    P = places or H["places"]; r = H["rain"] is not None; n = len(P); f, A = plt.subplots(n + r, 1, figsize=(10.5, (1.2 if r else .3) + 2.3 * max(n, 1.3)), sharex=True, squeeze=False, layout="constrained", height_ratios=[.55] * r + [1] * n); A = A[:, 0]; x = np.array(H["date"]) if H["date"] else np.arange(H["days"]) + .5
    if r: A[0].bar(x, H["rain"], width=1., color="#7fa8d9"); A[0].invert_yaxis(); A[0].set_ylabel("Rain,\nmm/day"); A[0].grid(axis="y", alpha=.25)
    for a, p in zip(A[r:], P):
        q, o = p["flow"], p.get("seen"); hi = max(float(q.max()), float(np.nanmax(o)) if o is not None and np.isfinite(o).any() else 0., 1e-6)
        if o is not None: a.plot(x, np.where(o > 0, o, np.nan) if log else o, color="k", lw=1.1, label="Measured (USGS)")
        a.plot(x, np.where(q > 0, q, np.nan) if log else q, color=RED if o is not None else BLUE, lw=1.4, label="VS3DT")
        for w, c in ((o, "k"), (q, RED if o is not None else BLUE)):      # a day of flow between two dry days has no line on a logarithmic axis
            if w is not None and log: g = np.r_[False, np.nan_to_num(w) > 0, False]; one = g[1:-1] & ~g[:-2] & ~g[2:]; a.plot(np.asarray(x)[one], np.asarray(w)[one], ".", color=c, ms=4)
        if log: k = np.concatenate([w[w > 0] for w in (q, o) if w is not None]); a.set_yscale("log"); a.set_ylim(max(hi * 1e-5, float(k.min()) / 2 if len(k) else 0), 2 * hi)
        else: a.set_ylim(min(0., 1.1 * float(q.min())), 1.08 * hi)
        w = p.get("model_km2") or p.get("area_km2"); a.set_title(p["name"] + (f" (USGS {p['site']})" if p["kind"] == "usgs" else "") + (f", {w:,.4g} km²" if w else ""), loc="left", fontsize=10); a.set_ylabel("Flow, m³/s"); a.grid(alpha=.25); b = a.secondary_yaxis("right", functions=(lambda q: q * CFS, lambda q: q / CFS)); b.set_ylabel("cfs")
        if o is not None: a.legend(frameon=False, fontsize=8, ncols=2, loc="upper right")
    if H["date"]: g = AutoDateLocator(); A[-1].xaxis.set_major_locator(g); A[-1].xaxis.set_major_formatter(ConciseDateFormatter(g))
    else: A[-1].set_xlabel("Days")
    A[-1].set_xlim(x[0], x[-1] if len(x) > 1 else None); f.suptitle("Daily mean flow, " + (f"{H['stream']} ({H['run']})" if H.get("stream") else H["run"]), fontsize=11); return f
PAGE = 6                                                           # places on one figure
def make(run, log=True, tell=print):
    """Daily hydrographs of a finished run: hydrographs.csv, hydrograph_statistics.csv and plots/hydrographs.png (more files for more than six places). Returns dict(hydrographs, rows, files, figures)."""
    import vs3dt_sources as vs
    run = Path(run); H = read(run); P = H["places"]; key = lambda p: re.sub(r"\W+", "_", p["name"]).strip("_").lower() or "place"; K, used = [], {}
    for p in P: k = key(p); used[k] = used.get(k, 0) + 1; K.append(k + (f"_{used[k]}" if used[k] > 1 else ""))
    rows = []
    for i in range(H["days"]):
        r = dict(date=str(H["date"][i])) if H["date"] else dict(day=i + 1)
        if H["rain"] is not None: r["rain_mm"] = "" if not np.isfinite(H["rain"][i]) else round(float(H["rain"][i]), 2)
        for p, k in zip(P, K):
            r[f"{k}_m3_s"] = round(float(p["flow"][i]), 6); r[f"{k}_cfs"] = round(float(p["flow"][i]) * CFS, 4)
            if "seen" in p: r[f"{k}_measured_m3_s"] = "" if not np.isfinite(p["seen"][i]) else round(float(p["seen"][i]), 6)
        rows.append(r)
    S = statistics(H); vs.write_table(run / "hydrographs.csv", rows); vs.write_table(run / "hydrograph_statistics.csv", S); (run / "plots").mkdir(exist_ok=True); [q.unlink() for q in (run / "plots").glob("hydrographs*.png")]; F, G = [], []
    for n in range(0, len(P), PAGE): g = plot(H, P[n:n + PAGE], log); f = run / "plots" / ("hydrographs.png" if n == 0 else f"hydrographs_{n // PAGE + 1}.png"); g.savefig(f, dpi=160); F.append(f); G.append(g)
    for s in S: tell(f"  {s['place']}: mean {s['mean_m3_s']:.3g} m3/s, highest {s['highest_m3_s']:.3g} on {s['day_of_highest']}")
    return dict(hydrographs=H, rows=S, files=[run / "hydrographs.csv", run / "hydrograph_statistics.csv", *F], figures=G)

# ------------------------------------------------------------------ more places in a finished run
OUTPUT = ("model.lst", "model.vsb", "model.vsu", "model.vsq", "scenarios", "quality_*", "model_*.csv", "*.vtk", "hydrograph*", "compare_*.csv", "fit.json", "qgis.json", "*.qgz", "calibration", "plots", "maps", "__pycache__")
def ready(run):
    """None when rerun() can add places to this run, or why not."""
    run = Path(run)
    if not (run / "model_streamflow.csv").exists(): return "it has no overland flow."
    if not ((run / "data/watershed.npz").exists() and (run / "data/dem.tif").exists()): return "it was not made with the guided setup, so its watershed is not saved with it."
    return None
def minutes(run):
    """Wall clock time of a finished run, minutes."""
    m = re.findall(r"wall clock +([\d.]+) s", (Path(run) / "model.lst").read_text(errors="replace")); return float(m[-1]) / 60 if m else None
def watershed(run):
    """Watershed, DEM cells and coordinate system, as the run used them."""
    import vs3dt_watershed as ww
    run = Path(run); z = np.load(run / "data/watershed.npz"); key = str(z["key"]); k = json.loads(key); shed = ww.load_shed(run / "data/watershed.npz", key); Z, _, _, crs = ww.read_dem(run / "data/dem.tif", 10., tuple(k[3][2:]), log=lambda *_: None)
    if shed is None or Z.shape != shed["mask"].shape: raise ValueError("The saved watershed does not fit the saved elevations.")
    return shed, Z, crs
def grid_of(run, shed):
    """The two functions that place() needs, from the grid of a run."""
    import vs3dt_voronoi as vv
    run = Path(run); t = (run / "model.inp").read_text(); X, Y = shed["x"], shed["y"]; c = X[1] - X[0]
    if re.search(r"^ *voronoi_file *=", t, re.M): m = vv.read_voronoi(run / "grid.vor"); return (lambda x, y: inside(m, x, y)), (lambda a: (m.cell_mean(np.where(shed["mask"], a * 1., np.nan), X, Y), m.area)), m.n, 1
    g = lambda k: float(re.search(rf"^ *{k} *= *([-\d.eEdD+]+)", t, re.M)[1]); nx, ny, d, x0, y0 = int(g("gnx")), int(g("gny")), g("dx"), g("x0"), g("y0"); return (*square(shed, nx, ny, d, x0, y0), nx, ny)
def inside(m, x, y):
    """Column of a Voronoi grid that holds a point; for a point just over the edge, as the outlet can be, the nearest column."""
    k = int(m.locate(np.array([x]), np.array([y]))[0])
    if k < 0: d = np.hypot(m.x - x, m.y - y); q = int(d.argmin()); k = q if d[q] < 1.5 * np.sqrt(m.area[q]) else -1
    return k
def square(shed, nx, ny, d, x0, y0):
    def column(x, y): i, j = int((x - x0) // d), int((y - y0) // d); return j * nx + i if 0 <= i < nx and 0 <= j < ny else -1
    def areas(a):
        j, i = np.nonzero(shed["mask"]); I, J = ((shed["x"][i] - x0) // d).astype(int), ((shed["y"][j] - y0) // d).astype(int); ok = (I >= 0) & (J >= 0) & (I < nx) & (J < ny); k = J[ok] * nx + I[ok]; n = np.bincount(k, minlength=nx * ny); c = shed["x"][1] - shed["x"][0]; out = n * c * c < .5 * d * d if c <= d else n == 0; return np.where(out, 0., np.bincount(k, (a[j, i] * 1.)[ok], nx * ny) / np.maximum(n, 1)), np.full(nx * ny, d * d)
    return column, areas
def rerun(run, points, name=None, processes=None, log=print):
    """Run a copy of a finished model with more places for hydrographs, runs/<name>. The model is the same, so its other results are the same too, to the accuracy of the solver. Returns the new folder."""
    import vs3dt_tools as v
    run = Path(run).resolve(); why = ready(run)
    if why: raise ValueError(f"{run.name}: {why}")
    old = json.loads((run / "hydrographs.json").read_text(encoding="utf-8"))["places"] if (run / "hydrographs.json").exists() else None; t = (run / "model.inp").read_text(); q = re.search(r"^ *gauges *= *(.*(?:\n[ \d,]+$)*)", t, re.M); g = [int(x) for x in re.findall(r"\d+", q[1])] if q else []; head = (run / "model_streamflow.csv").open().readline().strip().split(",")[2:]
    if old is None or len(old) != len(head): G = {k["column"]: k for k in (json.loads((run / "gauges.json").read_text(encoding="utf-8")).get("gauges", []) if (run / "gauges.json").exists() else [])}; old = [dict(name=G[k]["name"], kind="usgs", site=G[k]["site"], lonlat=G[k]["lonlat"], area_km2=G[k]["area_km2"], model_km2=G[k]["cell_km2"]) if k in G else dict(name=k, kind="point", lonlat=None) for k in head]
    have = {p["name"].lower() for p in old}; points = [dict(p, name=p["name"] if p["name"].lower() not in have else p["name"] + " (new)") for p in clean(points)]
    if not points: raise ValueError("Add at least one point.")
    if len(old) + len(points) > MOST: raise ValueError(f"A run can have at most {MOST} gauges and points together.")
    log("Finding the areas that drain to the points"); shed, Z, crs = watershed(run); column, areas, nx, ny = grid_of(run, shed); new = place(points, shed, Z, crs, column, areas, log=log)
    if not new: raise ValueError("None of the points is on a stream of this watershed.")
    n, base = 2, name or re.sub(r"_points\d*$", "", run.name) + "_points"; to = run.parent / base
    while to.exists(): to = run.parent / f"{base}{n}"; n += 1
    log(f"Copying the model to {to.name}"); shutil.copytree(run, to, ignore=shutil.ignore_patterns(*OUTPUT))
    try:
        bits = np.fromfile(run / "gauge_area.bin", "<f8") if re.search(r"^ *gauge_area_file *=", t, re.M) else np.zeros(nx * ny)
        for k, p in enumerate(new):
            if p["above"] is not None: bits = bits + p["above"] * 2. ** (len(old) + k)
        for p in new: g += [p["cell"] % nx + 1, p["cell"] // nx + 1]
        if q: t = t.replace(q[0], "", 1)
        t = re.sub(r"^ *gauge_area_file *=.*\n", "", t, flags=re.M); extra = f"\n  gauges = {', '.join(map(str, g))}"
        if bits.any(): bits.astype("<f8").tofile(to / "gauge_area.bin"); extra += "\n  gauge_area_file = 'gauge_area.bin'"
        t, k = re.subn(r"^(&surface\b.*)$", lambda m: m[1] + extra, t, count=1, flags=re.M | re.I)
        if not k: raise ValueError("The input of this run has no surface part.")
        (to / "model.inp").write_text(t); f = to / "setup.json"; s = json.loads(f.read_text(encoding="utf-8")) if f.exists() else None
        if s is not None: s["name"] = to.name; s["hydro_points"] = [dict(name=p["name"], lonlat=p["lonlat"]) for p in old if p["kind"] == "point" and p["lonlat"]] + [dict(name=p["name"], lonlat=p["lonlat"]) for p in new]; f.write_text(json.dumps(s, indent=2), encoding="utf-8")
        P = [p for p in old if p["kind"] == "point" and p["lonlat"]] + new; was = json.loads((run / "hydrographs.json").read_text(encoding="utf-8")) if (run / "hydrographs.json").exists() else {}; (to / "hydrographs.json").write_text(json.dumps(dict(was, places=old + [dict(name=p["name"], kind="point", lonlat=p["lonlat"], area_km2=p["area_km2"], model_km2=p["model_km2"]) for p in new]), indent=1), encoding="utf-8")
        log("Running the model"); v.run(to / "model.inp", processes or int((s or {}).get("processes") or 4))
    except BaseException: shutil.rmtree(to, ignore_errors=True); raise                    # a stopped or failed copy is of no use
    if (run / "maps").is_dir(): shutil.copytree(run / "maps", to / "maps", copy_function=shutil.copyfile)          # the same model gives the same maps
    layer(to, P); return to

# ------------------------------------------------------------------ choosing points on the map
def wrapped(text=""):
    """A label that keeps the height of its lines, also inside tabs and tables, which would cut it."""
    from qgis.PyQt.QtWidgets import QLabel
    class Text(QLabel):
        def fit(s): s.setMinimumHeight(s.heightForWidth(max(200, s.width())) if s.text() else 0)
        def setText(s, t): super().setText(t); s.fit(); w = s.window(); w is not s and w.isVisible() and w.adjustSize()
        def resizeEvent(s, e): super().resizeEvent(e); s.fit()
    q = Text(); q.setWordWrap(True); q.setText(text); return q
def make_picker(iface, canvas, streams, area=None, before=None):
    """A small table of points, with buttons to add them on the map and to remove them. streams() returns (list of stream lines, coordinate system as WKT); area(x, y) the km2 that drain to a place, or None."""
    from qgis.PyQt.QtCore import Qt
    from qgis.PyQt.QtGui import QColor
    from qgis.PyQt.QtWidgets import QAbstractItemView, QHBoxLayout, QHeaderView, QLabel, QPushButton, QTableWidget, QTableWidgetItem, QVBoxLayout, QWidget
    from qgis.core import QgsCoordinateReferenceSystem, QgsCoordinateTransform, QgsPointXY, QgsProject
    from qgis.gui import QgsMapToolEmitPoint, QgsVertexMarker
    class Picker(QWidget):
        def __init__(s):
            super().__init__(); s.points, s.marks, s.tool = [], [], None; b = QVBoxLayout(s); b.setContentsMargins(0, 0, 0, 0); s.table = QTableWidget(0, 3); s.table.setHorizontalHeaderLabels(["Name", "Drains, km²", "Latitude, longitude"]); s.table.verticalHeader().setVisible(False); s.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows); s.table.setFixedHeight(84); h = s.table.horizontalHeader(); h.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch); h.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents); b.addWidget(s.table)
            r = QHBoxLayout(); s.on = QPushButton("Add points on the map"); s.on.setCheckable(True); s.on.setAutoDefault(False); s.on.toggled.connect(s.switch); s.off = QPushButton("Remove"); s.off.setAutoDefault(False); s.off.clicked.connect(lambda *_: s.remove()); r.addWidget(s.on); r.addWidget(s.off); r.addStretch(1); b.addLayout(r); s.note = QLabel(""); s.note.setWordWrap(True); s.note.setAlignment(Qt.AlignmentFlag.AlignTop); s.note.setFixedHeight(2 * s.note.fontMetrics().lineSpacing() + 4); b.addWidget(s.note); s.setFixedHeight(84 + s.on.sizeHint().height() + s.note.height() + 2 * b.spacing() + 4); s.table.itemChanged.connect(s.renamed)
        def switch(s, on):
            if on:
                if before is not None: before()
                if s.tool is None: s.tool = QgsMapToolEmitPoint(canvas); s.tool.canvasClicked.connect(lambda p, *_: s.click(p)); s.tool.deactivated.connect(lambda: s.on.setChecked(False))
                canvas.setMapTool(s.tool); s.note.setText("Click on a stream. Press the button again when you have all points.")
            else: s.tool is not None and canvas.mapTool() is s.tool and canvas.unsetMapTool(s.tool); s.note.setText("")
        def crs(s, t): c = QgsCoordinateReferenceSystem(); c.createFromUserInput(str(t)); return c
        def way(s, crs): return QgsCoordinateTransform(canvas.mapSettings().destinationCrs(), s.crs(crs), QgsProject.instance())
        def click(s, p):
            L, crs = streams(); T = s.way(crs); a = T.transform(QgsPointXY(p)); b = T.transform(QgsPointXY(p.x() + 12 * canvas.mapUnitsPerPixel(), p.y())); q = snap(L, a.x(), a.y(), max(100., float(np.hypot(b.x() - a.x(), b.y() - a.y()))))
            if q is None: s.note.setText("<b>No stream of the watershed is near that place.</b> Click on a blue line."); return
            if any(np.hypot(o["x"] - q[0], o["y"] - q[1]) < 1 for o in s.points if "x" in o): s.note.setText("There is a point at that place already."); return
            if len(s.points) >= MOST - 10: s.note.setText(f"That is the largest number of points, {MOST - 10}."); return
            W = QgsCoordinateTransform(s.crs(crs), QgsCoordinateReferenceSystem("EPSG:4326"), QgsProject.instance()).transform(QgsPointXY(q[0], q[1])); used = {o["name"] for o in s.points}; n = 1
            while f"Point {n}" in used: n += 1
            s.points.append(dict(name=f"Point {n}", lonlat=[round(W.x(), 6), round(W.y(), 6)], x=q[0], y=q[1], km2=area(q[0], q[1]) if area else None)); s.fill(); s.note.setText(f"Point {n} is on the stream, {q[2]:.0f} m from your click. Double-click its name to change it.")
        def fill(s):
            s.table.blockSignals(True); s.table.setRowCount(len(s.points))
            for i, o in enumerate(s.points):
                for j, t in enumerate((o["name"], f"{o['km2']:.2f}" if o.get("km2") else "", f"{o['lonlat'][1]:.5f}, {o['lonlat'][0]:.5f}")):
                    w = QTableWidgetItem(t); j and w.setFlags(w.flags() & ~Qt.ItemFlag.ItemIsEditable); s.table.setItem(i, j, w)
            s.table.blockSignals(False); s.unmark(); T = QgsCoordinateTransform(QgsCoordinateReferenceSystem("EPSG:4326"), canvas.mapSettings().destinationCrs(), QgsProject.instance())
            for o in s.points: m = QgsVertexMarker(canvas); m.setColor(QColor("#7a1fa2")); m.setIconSize(13); m.setPenWidth(3); m.setCenter(T.transform(QgsPointXY(*o["lonlat"]))); s.marks.append(m)
        def renamed(s, w):
            if w.column() == 0: s.points[w.row()]["name"] = w.text().strip() or s.points[w.row()]["name"]
        def remove(s):
            k = {i.row() for i in s.table.selectedIndexes()}
            if not k: s.note.setText("Select a point in the table first."); return
            s.points = [o for i, o in enumerate(s.points) if i not in k]; s.fill()
        def set(s, points): s.points = [dict(p) for p in points or []]; s.fill()
        def values(s): return clean([dict(name=o["name"], lonlat=list(o["lonlat"])) for o in s.points])
        def unmark(s): [canvas.scene().removeItem(m) for m in s.marks]; s.marks = []
        def hideEvent(s, e): s.on.setChecked(False); s.unmark(); super().hideEvent(e)          # the marks are on the map only while the table is open
        def showEvent(s, e): s.fill(); super().showEvent(e)
    return Picker()
