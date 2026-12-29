"""The steps of the guided setup without windows: what the ArcGIS Pro tools run. It holds no ArcGIS or QGIS code.

    python -X utf8 vs3dt_steps.py <step> <file with the choices, JSON> <file for the answer, JSON>

The state of a model is runs/<name>/setup.json, the same file that the QGIS plugin writes, so a model can be started in one program and continued in the other.
While a step works, its text goes to the screen; lines that start with @@ tell how far it is. The step stops when a file <answer>.stop appears.
The answer is {"ok", "text", "error", "name", "layers", "figures", ...}. Next to setup.json each step leaves arcgis.json: the values that the tools offer next time."""
import datetime as dt, json, math, os, shutil, sys, threading, time, traceback
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent; ROOT = HERE.parent; RUNS = ROOT / "runs"
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))
import matplotlib; matplotlib.use("Agg")
import vs3dt_names as vn, vs3dt_sources as vs, vs3dt_watershed as ww
from vs3dt_stop import Stopped, Token, pool, use
STEPS = (("outlet", "Outlet"), ("elevation", "Elevation and watershed"), ("soils", "Soils"), ("geology", "Geologic units"), ("weather", "Dates and weather"), ("vegetation", "Vegetation and roots"), ("quality", "Water quality"), ("model", "Model and run"), ("calibrate", "Calibration and uncertainty"), ("manage", "Weather and land scenarios"), ("advice", "New data for the calibration"))
NEED = dict(soils="shed", geology="shed", weather="shed", vegetation="climate", quality="vegetation", model="vegetation", calibrate="vegetation", manage="vegetation", advice="vegetation")
LAYERS = [.1, .2, .3, .4, .5, 1., 1.5, 2., 4., 5.]
COLORS = ("#e8c37a", "#8fb9d9", "#b7d391", "#d99a8b", "#b9a3d0", "#f0dd8c", "#8fcabb", "#d5b08c", "#c9c9c9", "#e3a9c4", "#a5c0a0", "#9aa5d6")

def fresh(): return dict(name="", lonlat=None, adjacent=[], stream_name=None, snap_m=100., stream_km2=.1, shed=None, dem=None, dem_source="", soils="polaris", geology=None, soil_depth_m=2., dates=None, climate=None, spinup_days=1000, vegetation=None, roots_to_water=False, grid="voronoi", voronoi_m=None, cell_m=None, layers_m=list(LAYERS), water_table_m=1.5, kz_ratio=.5, processes=4, output_days=None, model="3D", quality=None, management=None, overland=True, manning_stream=.045, fill_m=.5, snow=True, channels=dict(side=2., usgs=True, file=None))
def titles(choices): return {q[0]: q[1] for q in choices}
def clean_name(t): return "".join(c if c.isalnum() or c in "-_" else "_" for c in str(t or "").strip())

class Model:
    """The state of one model."""
    def __init__(s, name, need=None):
        s.dir = RUNS / clean_name(name)
        if not clean_name(name) or not (s.dir / "data").is_dir(): raise ValueError(f"There is no model '{name}' in {RUNS}. Start with step 1.")
        s.state, s.steps = fresh(), {}; f = s.dir / "data/outlet.json"; s.start = json.loads(f.read_text(encoding="utf-8")) if f.exists() else {}
        if (s.dir / "data/dem.tif").exists() and (s.dir / "data/watershed.gpkg").exists():
            q, s.steps = vs.resume_setup(s.dir); s.state = {**fresh(), **{k: v for k, v in q.items() if v is not None or k == "geology"}}
        else: s.state.update({k: s.start[k] for k in ("lonlat", "snap_m", "stream_km2") if k in s.start})
        s.state["name"] = s.dir.name
        if need and not s.state[NEED[need]]: raise ValueError(f"First do the step '{dict(shed='Elevation and watershed', climate='Dates and weather', vegetation='Vegetation and roots')[NEED[need]]}' for {s.dir.name}.")
    def done(s, step, text): s.steps[step] = text; s.save()
    def save(s):
        q = dict(s.state); w = q.pop("shed"); q["outlet"] = [float(v) for v in vs.transform([q["lonlat"]], 4326, w["crs"])[0]]; q["more_outlets"] = [[float(v) for v in p] for p in vs.transform(q["adjacent"], 4326, w["crs"])] if q["adjacent"] else []
        q.update(stream=w.get("stream") or "", stream_official=w.get("official") or "", area_km2=w["area_km2"], crs=w["crs"], made=time.strftime("%Y-%m-%d"), steps=s.steps, unfinished=[n for k, n in (("climate", "weather"), ("vegetation", "vegetation"), ("voronoi_m", "model")) if not q[k]]); q.pop("dates"); vs.save_setup(s.dir, q); s.digest()
    def digest(s):
        """arcgis.json: what the tools of ArcGIS Pro need to fill in their panes, so that they need not load the state themselves."""
        q, w = s.state, s.state["shed"]; import vs3dt_show as sh
        o = dict(name=s.dir.name, steps=s.steps, lonlat=q["lonlat"], snap_m=q["snap_m"], stream_km2=q["stream_km2"], dem_rows=s.start.get("dem_rows", []), finished=sh.finished(s.dir))
        if w:
            near, far, high = grid_sizes(q); o.update(stream=(w.get("outlet_names") or [""])[0], area_km2=w["area_km2"], streams_m=float(sum(l.length for l in w["streams"])), outlets=len(w["outlets"]), adjacent=q["adjacent"], suggest=s.suggest(), near=near, far=far, layers=q["layers_m"] + ([10., 20.] if high > 100 and q["layers_m"] == LAYERS else []), relief_m=high, framework=vs.has_framework(*q["lonlat"]))
            o.update({k: q.get(k) for k in ("soils", "geology", "soil_depth_m", "climate", "spinup_days", "vegetation", "roots_to_water", "grid", "cell_m", "water_table_m", "kz_ratio", "processes", "overland", "manning_stream", "fill_m", "snow", "channels", "hydro_points", "management", "calibration")}); o.update({k: bool(q.get(k, "auto")) for k in ("culverts", "water_use", "usgs_gauge")}, output_days=q["output_days"] or (max(1, len(vs.span(*q["dates"])) // 12) if q["dates"] else 30))
        if q["vegetation"]:
            import vs3dt_quality as wq
            f = s.dir / "data/quality/land_loads.csv"; have = {int(x["code"]): x for x in vs.read_table(f)} if f.exists() else {}; z = wq.settings(q.get("quality")); o["quality"] = dict(on=bool(q.get("quality")), constituents=list(z["constituents"]), **{k: {c: float(z[k].get(c, 0.)) for c in wq.KEYS} for k in ("rain", "start", "irrigation", "effluent")}, loads=[have.get(x["code"], x) for x in wq.load_rows(q["vegetation"]["rows"])], rates={**wq.RATES, **z["rates"]}, portal=z["samples"] == "portal", own_file=z.get("own_file"))
        if o["finished"]:
            import vs3dt_hydro as hy, vs3dt_manage as vm
            o["places_why"] = hy.ready(s.dir); o["manage_why"] = vm.ready(s.dir); g = s.dir / "gauges.json"; o["flow"] = g.exists() and bool(json.loads(g.read_text(encoding="utf-8")).get("gauges")); o["samples"] = (s.dir / "wq_stations.json").exists()
            if not o["manage_why"]: c = json.loads((s.dir / "columns.json").read_text(encoding="utf-8")); z = np.load(s.dir / "columns.npz"); a = z["area"] * z["inside"]; part = (z["part"] * a).sum(1) / a.sum(); o["classes"] = [dict(code=int(k), name=n, percent=round(100 * float(p), 1)) for p, k, n in sorted(zip(part, z["codes"], c["classes"]), key=lambda x: -x[0])]; o["warnings"] = list(vm.warnings(s.dir)); o["scenarios"] = vm.scenarios(s.dir)
        (s.dir / "arcgis.json").write_text(json.dumps(plain(o)), encoding="utf-8"); return o
    def suggest(s):
        """The name of the model: that of its stream, unless you gave it one."""
        old = s.dir.name; t = vn.folder_name((s.state["shed"] or {}).get("stream"))
        if not t or not (old.startswith("watershed_") and old[10:].isdigit()): return old
        n, k = t, 2
        while (RUNS / n).exists(): n = f"{t}_{k}"; k += 1
        return n
    def rename(s, name):
        old, new = s.dir, RUNS / name
        if new.exists(): raise ValueError(f"runs/{name} exists already. Choose another name.")
        try: old.rename(new)
        except OSError as e: raise ValueError(f"The folder {old} can't be renamed: a program has a file in it open. Take the layers of this model out of the map, and try again. ({e})") from None
        fix = lambda v: {k: fix(q) for k, q in v.items()} if isinstance(v, dict) else [fix(q) for q in v] if isinstance(v, list) else str(new) + v[len(str(old)):] if isinstance(v, str) and v.startswith(str(old) + os.sep) else v
        for k in ("dem", "geology", "climate", "vegetation", "quality", "management", "channels"): s.state[k] = fix(s.state[k])
        s.state["shed"]["dem"] = s.state["dem"]; s.dir = new; s.state["name"] = name
    def forget(s):
        """A new watershed: what was read for the old one no longer fits."""
        for k in ("snap_run", "hydro_points"): s.state.pop(k, None)
        s.state.update(channels=dict(s.state["channels"], file=None), management=None, quality=s.state.get("quality") and dict(s.state["quality"], own_file=None), geology=None, climate=None, dates=None, vegetation=None, voronoi_m=None, cell_m=None, output_days=None); s.steps = {"outlet": "{1:.5f}, {0:.5f}".format(*s.state["lonlat"])}
    def shown(s): f = s.dir / "data/watershed.gpkg"; return [dict(file=str(f), layer=n, title=t, shape=k, look=q, show=True, label="name" if n == "streams" else None) for n, t, k, q in (("outlet", "Outlet", "point", dict(name="star", color="255,0,0", size="12")), ("streams", "Streams", "line", dict(color="31,111,214", width="1.7")), ("boundary", "Watershed boundary", "polygon", dict(style="no", outline_color="200,0,40", outline_width="2.2")))]

def plain(v):
    if isinstance(v, dict): return {str(k): plain(q) for k, q in v.items()}
    if isinstance(v, (list, tuple)): return [plain(q) for q in v]
    if isinstance(v, np.ndarray): return plain(v.tolist())
    if isinstance(v, np.generic): return plain(v.item())
    if isinstance(v, float) and not math.isfinite(v): return None
    return v if v is None or isinstance(v, (str, int, float, bool)) else str(v)
def grid_sizes(q):
    a = q["shed"]["area_km2"]; near = q["voronoi_m"][0] if q["voronoi_m"] else max(10., round(math.sqrt(a * 1e6 / 2500) / 2 / 5) * 5); far = q["voronoi_m"][1] if q["voronoi_m"] else near * 2.5; w = q["shed"]
    return near, far, w["relief_m"] if "relief_m" in w else float(np.ptp(np.percentile(w["filled"][w["mask"]], [2, 98])))
def edited(rows, values, keys, by):
    """Rows with the numbers that were changed in the pane. Rows are found by the text of their first column."""
    have = {str(v[0]): v[1:] for v in values or []}
    return [dict(r, **{k: float(x) for k, x in zip(keys, have.get(str(r[by]), ())) if x is not None and not (isinstance(r.get(k), float) and f"{float(x):.4g}" == f"{r[k]:.4g}")}) for r in rows]
def table(rows, columns):
    """A table for the messages."""
    f = lambda v: "" if v is None else f"{v:.4g}" if isinstance(v, float) else str(v); T = [[c[1] for c in columns]] + [[f(r.get(c[0]))[:44] for c in columns] for r in rows]; w = [max(len(t[j]) for t in T) for j in range(len(columns))]; return "\n".join("  ".join(x.ljust(k) for x, k in zip(t, w)).rstrip() for t in T)
def copied(path, to): to.parent.mkdir(parents=True, exist_ok=True); Path(path).resolve() != to.resolve() and shutil.copyfile(path, to); return str(to)

# ------------------------------------------------------------------ steps
def outlet(p):
    lon, lat = map(float, p["lonlat"])
    if not (-125.5 < lon < -66 and 24 < lat < 50): raise ValueError("The data sources cover the 48 adjoining states. Click a point there.")
    n = clean_name(p.get("name")); k = 1
    if n and (RUNS / n / "data/dem.tif").exists(): raise ValueError(f"runs/{n} exists already. Give another name, or go on with step 2 for that model.")
    while not n: n = f"watershed_{k}" if not (RUNS / f"watershed_{k}").exists() else ""; k += 1
    print("Looking for elevation models"); r = vs.dem_sources((lon - .03, lat - .025, lon + .03, lat + .025)); rows = [dict(key=q["key"], name=q["name"], res=q["res"], percent=round(100 * q["cover"]), detail=q.get("detail") or "") for q in r]; d = RUNS / n / "data"; d.mkdir(parents=True, exist_ok=True)
    (d / "outlet.json").write_text(json.dumps(plain(dict(lonlat=[lon, lat], snap_m=float(p["snap_m"]), stream_km2=float(p["stream_km2"]), dem_rows=rows))), encoding="utf-8"); Model(n).digest(); print(table(rows, (("name", "Elevation model"), ("res", "Cell, m"), ("percent", "Covers, %"), ("detail", "Surveys, newest first"))))
    return dict(name=n, text=f"The outlet of {n} is set at {lat:.5f}, {lon:.5f}. {len(rows)} elevation models cover it, best first. Next: step 2, Elevation and watershed.")
def line(w): return (f"{w['stream']}, " if w.get("stream") else "") + f"{w['area_km2']:.2f} km\u00b2, {w['dem_source']}"
def name_streams(m):
    w, d = m.state["shed"], m.dir / "data"
    try: vn.name(w, w["crs"], d / "stream_names.json", m.state["stream_name"])
    except Stopped: raise
    except Exception as e: print(f"The names of the streams could not be read: {e}"); vn.put(w, {}, w["crs"], m.state["stream_name"])
    ww.save_layers(d / "watershed.gpkg", w, w["crs"])
def elevation(p):
    m = Model(p["name"]); s = m.state; rows = m.start.get("dem_rows") or []; old = s["adjacent"]; more = [list(map(float, q)) for q in p["adjacent"]] if p.get("adjacent") is not None else old
    if p.get("dem"): key = next((r["key"] for r in rows if r["name"] == p["dem"]), p["dem"])
    else: rows = rows or vs.dem_sources((s["lonlat"][0] - .03, s["lonlat"][1] - .025, s["lonlat"][0] + .03, s["lonlat"][1] + .025)); key = rows[0]["key"]
    print("Building the watershed"); w = vs.find_watershed(*s["lonlat"], key, s["stream_km2"], s["snap_m"], folder=m.dir / "data", more=more, log=print); m.forget(); s.update(shed=w, dem=w["dem"], dem_source=w["dem_source"], adjacent=more)
    if p.get("stream_name") is not None: s["stream_name"] = p["stream_name"].strip() or None
    print("Looking up the names of the streams"); name_streams(m); n = None
    if not more:
        try: n = vs.nldi_check(*s["lonlat"], w)
        except Stopped: raise
        except Exception: pass
    t = f"{line(w)}, on {w['dem_cell']:g} m cells, with {sum(l.length for l in w['streams']) / 1000:.1f} km of streams. The outlet moved {w['moved_m']:.0f} m to the stream."
    if len(w["outlets"]) > 1: t += f" The area has {len(w['outlets'])} watersheds: " + ", ".join(f"{q or 'without a name'} {(w['basin'] == i + 1).sum() * (w['x'][1] - w['x'][0]) ** 2 / 1e6:.2f} km\u00b2" for i, q in enumerate(w["outlet_names"])) + ". Each keeps its own outlet and gets its own hydrograph."
    if more and len(w["outlets"]) <= len(more): t += " One of the points lies downstream of another, so its watershed holds the other one."
    if w.get("no_answer"): t += " The USGS service with the names of the streams did not answer."
    if n: t += f" The USGS basin of the same river reach has {n['area_km2']:.2f} km\u00b2, and {100 * n['overlap']:.0f} % of the two areas is shared. That basin ends at the lower end of the reach, so a difference is normal unless your point is there."
    if w["touches_edge"]: t += " WARNING: the watershed reaches the edge of the elevation model."
    m.done("elevation", line(w)); return dict(name=m.dir.name, text=t + " Check the map. Next: step 3, Soils.", layers=m.shown(), zoom=list(w["boundary"].bounds), crs=w["crs"])
def rename_stream(p):
    m = Model(p["name"], "soils"); t = (p.get("stream_name") or "").strip(); m.state["stream_name"] = t if t and t != m.state["shed"].get("official") else None; name_streams(m); m.done("elevation", line(m.state["shed"])); return dict(name=m.dir.name, text=f"The stream at the outlet: {m.state['shed'].get('stream') or 'without a name'}.", layers=m.shown())
def soils(p):
    m = Model(p["name"], "soils"); w = m.state["shed"]; T = titles(vs.SOILS)
    if p.get("compare"):
        import vs3dt_tools as v
        def one(k):
            try: raw = vs.soils(k, w["boundary"].bounds, w["crs"], (40, 40), log=lambda *a: None)
            except Exception as e: return dict(name=T[k], note=str(e))
            q = {n: np.median(a, axis=(1, 2)) for n, a in v.polaris_layers(raw, [.3, .7, 1.]).items()}; return dict(name=T[k], k1=float(q["ksat"][0]), k2=float(q["ksat"][2]), por=float(q["por"][2]), alpha=float(q["alpha"][2]), n=float(q["n"][2]))
        print("Reading three soil maps")
        with pool(3) as ex: r = list(ex.map(one, T))
        print(table(r, (("name", "Median of the watershed"), ("k1", "K, top 0.3 m, m/day"), ("k2", "K, 1-2 m, m/day"), ("por", "Porosity, 1-2 m"), ("alpha", "Alpha, 1-2 m, 1/m"), ("n", "n, 1-2 m"), ("note", ""))))
    about_source(vs.SOILS, p["source"]); m.state["soils"] = p["source"]; m.done("soils", T[p["source"]]); return dict(name=m.dir.name, text=f"Soils: {T[p['source']]}. Next: step 4, Geologic units.")
ROCK = ("k_m_day", "kz_ratio", "porosity", "residual", "ss_1_m", "alpha_1_m", "n")
def geology(p):
    m = Model(p["name"], "geology"); s, w, k = m.state, m.state["shed"], p["source"]; s["soil_depth_m"] = float(p["soil_depth_m"]); G = titles(vs.GEOLOGY)
    if k == "none": s["geology"] = None; m.done("geology", "no geology"); return dict(name=m.dir.name, text="No geology: the soil values reach down to the base. Next: step 5, Dates and weather.")
    about_source(vs.GEOLOGY, k); old = s["geology"]; new = p.get("again") or old is None or old["source"] != k
    if new:
        print("Reading geologic units"); r = vs.geology(k, w["bounds"], w["crs"], m.dir / "data/geology", log=print)
        try: c = vs.geologic_column(*s["lonlat"]) or []
        except Stopped: raise
        except Exception: c = []
        if c: print("Regional sequence, youngest first (Macrostrat, CC-BY 4.0). It stands for a large region:\n" + "\n".join(f"  {u['name']}: {u['rocks']}; {u['min_m']} to {u['max_m']} m thick; {u['age']}" for u in c[:14]))
    else: r = dict(old)
    rows = r["rows"] if new else edited(r["rows"], p.get("rows"), ROCK, "unit"); vs.write_table(r["table"], rows); a = {q: np.full((1,), z) for q, z in (("ksat", 1.), ("por", .4), ("thr", .05), ("alpha", 1.), ("n", 2.))}; [vs.apply_geology({q: z.copy() for q, z in a.items()}, {x["unit"]: np.ones(1)}, r["table"], 1., 0.) for x in rows]
    print(table(rows, (("unit", "Unit"), ("name", "Name"), ("rocks", "Main rocks"), ("top_m", "Top, m"), ("k_m_day", "K, m/day"), ("k_low", "K, low"), ("k_high", "K, high"), ("kz_ratio", "Kz/Kx"), ("porosity", "Porosity"), ("ss_1_m", "Ss, 1/m")))); s["geology"] = dict(r, rows=rows); m.done("geology", f"{len(rows)} units, {G[k]}")
    L = [dict(file=str(r["map"]), layer="units", title="Geologic units", shape="polygon", unique=dict(field="unit", items=[[x["unit"], x["name"], COLORS[i % len(COLORS)]] for i, x in enumerate(rows)]), transparency=45, show=True, bottom=True)] if str(r["map"]).endswith(".gpkg") else []
    return dict(name=m.dir.name, text=f"{len(rows)} units from {G[k]}. " + ("The values are published averages for a type of rock, and can be 10 to 100 times off at one place. To change them, open this tool again: the table then holds them." if new else "Your values are saved.") + " Next: step 5, Dates and weather.", layers=L)
def weather(p):
    m = Model(p["name"], "weather"); s = m.state; w = s["shed"]; pt = w["boundary"].representative_point(); at = tuple(map(float, vs.transform([(pt.x, pt.y)], w["crs"], 4326)[0])); s["spinup_days"] = int(p["spinup_days"]); f = m.dir / "data/climate"
    if p.get("own"): q = vs.read_climate(p["own"]); copied(p["own"], f / "climate.csv"); c = dict(file=str(f / "climate.csv"), hourly=None, rain="your file", eto="your file", start=str(q["date"][0]), end=str(q["date"][-1]), rain_mm=float(q["rain"].sum()), eto_mm=float(q["eto"].sum()))
    else:
        d = p["start"], p["end"]; print("Comparing rain sources with gauges"); r = vs.compare_rain(*at, *d, log=print); print(table(r["rows"], (("name", "Rain"), ("total", "Total, mm"), ("ratio", "Total / gauges"), ("r", "Daily correlation"), ("note", "Notes"))))
        if not r["data"]: raise ValueError("No source has data for all of these days. The notes in the table say why.")
        print("Gauges, with their distance and total: " + "; ".join(f"{g['name'].title()} ({g['km']:.0f} km, {np.nansum(g['rain']):.0f} mm)" for g in r["gauges"]) if r["gauges"] else "No gauge within 40 km has data for these days, so the sources are in their usual order.")
        k = next((x for x in r["rows"] if x["key"] == p.get("rain")), r["rows"][0])
        if k.get("total") is None: raise ValueError(f"{k['name']} has no data for these days. Choose another source or other dates.")
        if p.get("compare_only"): return dict(name=m.dir.name, text="Only compared: nothing was saved. The first row has the best match with the gauges.")
        print(f"Reading the weather: {k['name']}"); c = vs.climate(*at, *d, k["key"], p["eto"], f, r["data"], log=print)
    s.update(climate=c, dates=(c["start"], c["end"])); m.done("weather", f"{c['start']} to {c['end']}, {c['rain']}, rain {c['rain_mm']:.0f} mm"); return dict(name=m.dir.name, text=f"Weather from {c['start']} to {c['end']}: rain {c['rain_mm']:.0f} mm ({c['rain']}), reference evapotranspiration {c['eto_mm']:.0f} mm. Next: step 6, Vegetation and roots.")
PLANT = ("root_depth_m", "plant_cover", "crop_factor", "winter_share", "manning_n", "canopy_mm", "canopy_winter")
def vegetation(p):
    m = Model(p["name"], "vegetation"); s, w, old, k = m.state, m.state["shed"], m.state["vegetation"], p["source"]; new = p.get("again") or old is None or old["source"] != k; f = m.dir / "data/vegetation"
    about_source(vs.LANDCOVER, k)
    if new: print("Reading land cover"); r = vs.landcover(k, w["bounds"], w["crs"], f, int(s["dates"][0][:4]), log=print); r["rows"].sort(key=lambda q: -q["share_percent"])
    else: r = dict(old); r["rows"] = edited(r["rows"], p.get("rows"), PLANT, "name")
    veg = {a: b for a, b in r.items() if a != "root_limit"}; vs.write_table(veg["table"], veg["rows"]); vs.vegetation_maps(veg, w["bounds"], w["crs"], (50, 50)); vs.surface_maps(veg, w["bounds"], w["crs"], (50, 50)); note = ""
    if p.get("limit"):
        have = (old or {}).get("root_limit")
        if have and Path(have).exists() and not p.get("again"): veg["root_limit"] = have
        else:
            print("Reading restrictive layers")
            try: veg["root_limit"] = str(vs.restrictive_layers(w["bounds"], w["crs"], f / "root_limit.tif", w["boundary"], log=print))
            except Stopped: raise
            except Exception as e: note = f" WARNING: the restrictive layers could not be read ({e}), so roots are not limited by them. Run the tool again to try once more."
    print(table(veg["rows"], (("name", "Land cover"), ("share_percent", "Area, %"), ("root_depth_m", "Roots, m"), ("plant_cover", "Plant cover"), ("crop_factor", "Crop factor"), ("manning_n", "Manning n"), ("canopy_mm", "Leaves hold, mm")))); s.update(vegetation=veg, roots_to_water=bool(p.get("roots_to_water"))); m.done("vegetation", f"{titles(vs.LANDCOVER)[veg['source']]}, {veg['year']}")
    return dict(name=m.dir.name, text=f"Land cover of {veg['year']}, {len(veg['rows'])} kinds." + note + (" To change the numbers, open this tool again: the table then holds them." if new else "") + " Next: step 7, Water quality (optional), or step 8, Model and run.", layers=[dict(file=str(veg["map"]), title="Land cover", raster=True, plain=True, transparency=40, show=False, bottom=True)])
def quality(p):
    import vs3dt_quality as wq
    m = Model(p["name"], "quality"); s, d = m.state, m.dir / "data/quality"
    if not p["on"]: s["quality"] = None; m.done("quality", "left out"); return dict(name=m.dir.name, text="Water quality is left out. Next: step 8, Model and run.")
    if not p["constituents"]: raise ValueError("Choose at least one constituent, or turn the water quality off.")
    C = {k: {c: float(x) for c, x in zip(wq.KEYS, p[k])} for k in ("rain", "start", "irrigation", "effluent")}; old = s.get("quality"); f = d / "land_loads.csv"; have = {int(x["code"]): x for x in vs.read_table(f)} if f.exists() else {}; key = ("n_kg_ha_a", "cl_kg_ha_a", "bod_kg_ha_a"); L = edited([have.get(x["code"], x) for x in wq.load_rows(s["vegetation"]["rows"])], p.get("loads"), key, "name"); R = {**wq.RATES, **{k: float(v) for k, v in (p.get("rates") or {}).items()}}
    if any(C[k][c] < 0 for k in C for c in ("no3", "cl", "bod")) or any(x[c] < 0 for x in L for c in key) or any(v < 0 for v in R.values()) or C["start"]["do"] < 0: raise ValueError("Only the oxygen of rain, irrigation and treatment plants may be below 0 (saturated).")
    d.mkdir(parents=True, exist_ok=True); own = (old or {}).get("own_file") if p.get("own") is None else None
    if p.get("own"): n = len(wq.own(p["own"])); own = copied(p["own"], d / "own_samples.csv"); (d / "samples.json").unlink(missing_ok=True); print(f"{n} results of these constituents in your samples")
    vs.write_table(f, L); s["quality"] = {**(old or {}), "constituents": list(p["constituents"]), **C, "rates": {k: v for k, v in R.items() if abs(v - wq.RATES[k]) > 1e-12}, "samples": "portal" if p.get("portal") else None, "own_file": own or None}; t = ", ".join(wq.NAMES[k].split(",")[0].lower() for k in p["constituents"]); m.done("quality", t); return dict(name=m.dir.name, text=f"Water quality: {t}. The numbers are starting values, not measurements. Next: step 8, Model and run.")
def model(p):
    m = Model(p["name"], "model"); s, w = m.state, m.state["shed"]; name = clean_name(p.get("new_name")) or m.dir.name
    try: thick = [float(x) for x in str(p["layers"]).replace(";", ",").split(",") if x.strip()]; assert thick and min(thick) > 0
    except (ValueError, AssertionError): raise ValueError("The layer thicknesses must be numbers above 0, with commas between them.") from None
    if s["geology"] is None and "geology" not in m.steps: print("WARNING: step 4, Geologic units, is not done. The soil values reach down to the base of the model.")
    if name != m.dir.name: m.rename(name)
    c = dict(side=float(p["side"]) if p["trapezoid"] else None, usgs=bool(p["usgs_channels"]), file=None); f = p.get("sections")
    if f:
        import vs3dt_channels as vh
        from shapely.geometry import Point
        R = vh.own(f, w["crs"], print); far = sum(not w["boundary"].buffer(200).contains(Point(r["x"], r["y"])) for r in R); print(f"{len(R)} sections read" + (f"; WARNING: {far} of them lie outside the watershed" if far else "")); c["file"] = copied(f, m.dir / "data/channels/own_sections.csv")
    near = float(p["near"]); s.update(channels=c, hydro_points=[dict(name=str(q["name"]), lonlat=[float(v) for v in q["lonlat"]]) for q in p.get("points") or []], grid=p["grid"], voronoi_m=[near, max(near, float(p["far"]))], cell_m=float(p["cell"]), layers_m=thick, water_table_m=float(p["water_table_m"]), kz_ratio=float(p["kz_ratio"]), processes=int(p["processes"]), output_days=int(p["output_days"]), overland=bool(p["overland"]), manning_stream=float(p["manning_stream"]), fill_m=float(p["fill_m"]), snow=bool(p["snow"]), **{k: (s.get(k) or "auto") if p[k] else None for k in ("culverts", "water_use", "usgs_gauge")}); m.done("model", name)
    if not p.get("run"): return dict(name=name, text=f"Saved in {m.dir / 'setup.json'}. Tick Run the model to run it.")
    return dict(run_notebook(name), name=name)
def run_notebook(name):
    """Run the cells of the notebook with this setup. Its figures are saved, and the maps are returned."""
    nb = json.loads((ROOT / "VS3DT_QGIS_Workflow.ipynb").read_text(encoding="utf-8")); cells, head = [], ""
    for c in nb["cells"]:
        s = "".join(c["source"])
        if c["cell_type"] == "markdown": head = next((l.lstrip("# ") for l in s.split("\n") if l.startswith("## ")), head)
        elif not head.startswith(("11.", "13.", "14.", "15.")): cells.append((head, s))
    import matplotlib.pyplot as plt
    ns = {"__name__": "vs3dt_run"}; t0 = time.time(); said = None
    for i, (h, s) in enumerate(cells):
        if h != said: print(f"\n{h}"); said = h
        if i == 0:
            t = s.replace("SETUP     = None", f"SETUP     = {name!r}", 1).replace('VS3DT_DIR = "auto"', f"VS3DT_DIR = {str(ROOT)!r}", 1)
            if t.count(repr(name)) < 1 or repr(str(ROOT)) not in t: raise RuntimeError("The settings of the notebook have another form than this tool knows.")
            n = Model(name).state.get("processes"); a = 'PROCESSES = "auto"'; s = t.replace(a, f"PROCESSES = {int(n)}", 1) if n and a in t else t        # the number of the tool
        if h.startswith("12."):                                  # the maps are made here; the program that called puts them in its project
            a, b = s.find("\n    if IN_QGIS:\n        ns = "), s.find("\nelse: print(\"Maps need")
            if a < 0 or b < a: raise RuntimeError("The map part of the notebook has another form than this tool knows.")
            s = s[:a] + s[b:]
        exec(compile(s, f"notebook: {h}", "exec"), ns); plt.close("all")
    d = RUNS / name; Model(name).digest(); return dict(text=f"The run is complete, {(time.time() - t0) / 60:.1f} minutes. The figures are in {d / 'plots'}.", figures=[str(f) for n in ("hydrographs", "streamflow", "cycle") for f in (d / "plots").glob(f"{n}*.png")][:2], **maps(d))
def calibrate(p):
    import vs3dt_calibrate as vc
    m = Model(p["name"], "calibrate"); d = m.dir; band = bool(p["uncertainty"]); o = m.digest(); fit, chk = (int(p["fit"][0]), int(p["fit"][1])), tuple(map(int, p["check"])) if p.get("check") else None
    if not o["finished"] or not (o["flow"] or o["samples"]): raise ValueError("First run the model (step 8) with the USGS gauges ticked, or with water quality (step 7). Without a gauge or samples in the watershed, the model can't be calibrated this way.")
    if band and not o["flow"]: raise ValueError("The uncertainty needs a USGS gauge in the watershed, because the draws are judged by measured streamflow.")
    if fit[1] < fit[0]: raise ValueError("The last year of the fit is before the first.")
    chk = chk if chk and (chk[0] > fit[1] or chk[1] < fit[0]) else None; c, best, u = vc.session(d, fit, chk, int(p["rounds"]), int(p["draws"]) if band else 0, int(p["at_once"]), log=print, **({} if band else dict(what=p.get("what"))))
    G = [("uncertainty", vc.plot_uncertainty(c, u, fit))] if band else [("calibration", vc.plot_fit(c, best, fit, chk) if c.sites else None), ("calibration_quality", vc.plot_quality(c, best))]; h = d / "plots"; h.mkdir(exist_ok=True); F = []
    for n, g in G:
        if g is not None: g.savefig(h / f"{n}.png", dpi=160); F.append(str(h / f"{n}.png"))
    if band: q = u["balance"]["streamflow"]; w = q["good"] or q["all"]; return dict(name=d.name, figures=F, text=f"{u['runs']} runs, {u['good'] or 'none'} of them fit the gauge. Streamflow {w[0]:.0f} to {w[2]:.0f} mm a year (middle 90 percent), {q['calibrated']:.0f} as calibrated. The tables are in {d / 'calibration'}.")
    m.state["calibration"] = {k: round(q, 4) for k, q in best["factors"].items() if abs(q - 1) > 1e-6}; q = best.get("quality", {}).get("fit") or {}; t = ", ".join((["KGE " + format(best["fits"][c.sites[0]["site"]]["fit"]["kge"], ".2f")] if c.sites else []) + [f"{k.upper()} error {x['error']:.2g} mg/L" for k, x in q.items()]); m.done("calibrate", t)
    return dict(name=d.name, figures=F, text=f"{t}. Factors: " + ", ".join(f"{k} {v:g}" for k, v in m.state["calibration"].items()) + f". They are saved with the model: run it again (step 8) to use them. The tables are in {d / 'calibration'}.")
def area(p):
    """Add, change or remove one area of the land scenario."""
    import vs3dt_crops as vc, vs3dt_manage as vm
    m = Model(p["name"], "manage"); why = vm.ready(m.dir)
    if why: raise ValueError(f"Not possible yet for {m.dir.name}: {why}")
    old = m.state.get("management") or {}; A = [{**vm.EMPTY, **a} for a in old.get("areas") or []]; n = p["area"].strip() or "Area 1"; k = next((i for i, a in enumerate(A) if a["name"] == n), None)
    if p.get("remove"):
        if k is None: raise ValueError(f"There is no area '{n}'.")
        A.pop(k); t = f"The area '{n}' is removed."
    else:
        a = json.loads(json.dumps(vm.EMPTY)); a.update(name=n, classes=[int(c) for c in p.get("classes") or []], layer=p.get("layer"), polygons=[]); had = A[k] if k is not None else {}
        if p.get("keep_place") and not p.get("layer"): a.update(layer=had.get("layer"), polygons=had.get("polygons") or [])
        if not (a["classes"] or a["layer"] or a["polygons"]): raise ValueError(f"{n} has no place yet. Choose kinds of land cover, draw a field or give a layer.")
        if p.get("crop"): a["crop"] = p["crop"]; vc.find(a["crop"])
        if p.get("irrigation"):
            q = {**json.loads(json.dumps(vm.IRRIGATION)), **p["irrigation"]}
            if q.get("file"): b = vm.Base(m.dir); x = vm.given(dict(basis="daily", unit=q["unit"], file=q["file"]), b.start, b.days, n); q["file"] = copied(q["file"], m.dir / f"data/irrigation_{Path(q['file']).name}"); print(f"Irrigation on {int((x > 0).sum())} days of the run")
            a["irrigation"] = q
        quality_ = vm.has_quality(m.dir)
        if p.get("fertilizer") and not quality_: raise ValueError("Fertilizer needs a run with water quality (step 7).")
        a["fertilizer"], a["harvest"] = [{**vm.FERTILIZER, **f} for f in p.get("fertilizer") or []], [{**vm.HARVEST, **f} for f in p.get("harvest") or []]; A = A + [a] if k is None else A[:k] + [a] + A[k + 1:]; t = f"The area '{n}' is saved."
    m.state["management"] = dict(old, name=old.get("name") or "scenario_1", areas=A, weather=old.get("weather")); m.save(); print("Areas of the land scenario: " + (", ".join(a["name"] for a in A) or "none")); return dict(name=m.dir.name, text=t + " Next: Run a scenario.")
def scenario(p):
    import vs3dt_laptop as vp, vs3dt_scenario as vx, vs3dt_tools as v, vs3dt_manage as vm
    m = Model(p["name"], "manage"); d = m.dir; why = vm.ready(d); q = p.get("weather"); s = m.state
    if why: raise ValueError(f"Not possible yet for {d.name}: {why}")
    [print("WARNING:", t) for t in vm.warnings(d)]; n = clean_name(p["scenario"]) or "scenario_1"; old = s.get("management") or {}; A = [a for a in json.loads(json.dumps(old.get("areas") or [])) if any(a.get(k) for k in ("crop", "irrigation", "fertilizer", "harvest"))] if p.get("land", True) else []
    s["management"] = dict(old, name=n, areas=old.get("areas") or [], weather=q); m.save(); (d / "plots").mkdir(exist_ok=True); F = []
    def keep(f, name): h = d / f"plots/{name}.png"; f.savefig(h, dpi=160); F.append(str(h))
    if p.get("look"):
        if not q: raise ValueError("The scenario has the weather of the run: there is nothing to show.")
        if q.get("wet_year"): W = vx.find_wet(d, q, print); _, f = vx.preview_wet(None, None, None, None, q, print, W); t = f"The {q['wet_year']['percent']:g} % wet year is {W['year']}, number {W['number']} of {len(W['rows'])} from the driest."
        else: _, f = vx.preview(vs.read_climate(s["climate"]["file"]), q, d / "data/climate/weather_scenario.csv", print); t = f"The months are in {d / 'data/climate/weather_scenario.csv'}."
        keep(f, "weather_scenario"); return dict(name=d.name, text=t + " Only shown: the scenario was not run.", figures=F)
    if not A and not q: raise ValueError("Nothing is changed yet. Choose other weather, or give an area a crop, irrigation, fertilizer or a harvest (tool: Land area of a scenario).")
    r = Path(vx.run(d, n, A, q, vp.fast(v, log=print), print)); t = f"The scenario is in {r}."; wet = (q or {}).get("wet_year")
    if wet: _, f = vx.months(d, r.name, log=print); keep(f, f"water_table_months_{r.name}"); t += " The water table of each month is there too: water_table_months.csv, water_table_columns.csv and maps."
    if not (wet and wet["data"] == "monthly"): _, f = vx.compare(d, log=print); keep(f, "scenarios"); t += f" The comparison is in {d / 'scenarios/comparison.csv'}."
    m.done("manage", ", ".join(vm.scenarios(d))); return dict(name=d.name, text=t, figures=F)
def compare(p):
    import vs3dt_scenario as vx
    d = RUNS / clean_name(p["name"]); _, f = vx.compare(d, log=print); (d / "plots").mkdir(exist_ok=True); h = d / "plots/scenarios.png"; f.savefig(h, dpi=160); return dict(name=d.name, text=f"The table is in {d / 'scenarios/comparison.csv'}.", figures=[str(h)])

# ------------------------------------------------------------------ finished runs
def folder_of(p):
    import vs3dt_show as sh
    d = Path(p["folder"]) if p.get("folder") else RUNS / p["name"]
    if not sh.finished(d): raise ValueError(f"{d.name} has not run to its end, so there is no complete output to show.")
    return d.resolve()
def show(p):
    import vs3dt_show as sh
    d = folder_of(p); a = sh.about(d); start, crs = a["start"] or p.get("start"), a["crs"] or p.get("crs")
    if p.get("again") or not sh.have_maps(d):
        if not start or not crs: raise ValueError("The first day and the coordinate system of this run are not known. Give both.")
        sh.make_maps(d, start, crs, print)
    if p.get("names") and sh.unnamed(d): print("Looking up the names of the streams"); vn.add_to_run(d)
    r = maps(d, start, p.get("last", True), p.get("time", True)); return dict(name=d.name, text=f"{len(r['layers'])} maps of {d.name}.", **r)
def maps(d, start=None, last=True, time_=True):
    """The maps of a run in a form that ArcGIS Pro reads: points in a GeoPackage, and maps through time as one netCDF file for each variable."""
    import vs3dt_show as sh
    from osgeo import gdal, ogr
    gdal.UseExceptions(); d = Path(d); J = layers_(sh, d, start, last, time_); out = []; pts = d / "maps/arcgis_points.gpkg"; pts.unlink(missing_ok=True)
    for L in J["layers"] + J.get("time", {}).get("layers", []):
        f, _, sub = L["file"].partition("|layername="); q = dict(L, file=f, layer=sub or None, raster=L.get("kind") != "vector")
        if f.endswith(".geojson"): n = Path(f).stem; gdal.VectorTranslate(str(pts), f, format="GPKG", layerName=n, accessMode="update" if pts.exists() else None); q.update(file=str(pts), layer=n)
        elif f.endswith(".gpkg") and not sub: o = ogr.Open(f); q["layer"] = o.GetLayer(0).GetName(); o = None
        if L.get("times"): q["file"], q["variable"] = netcdf(f, L)
        out.append(q)
    r = dict(layers=out, group=J["group"], terrain=J.get("terrain"), range=J.get("range"), step_days=J.get("step_days"))
    if J.get("terrain"): t = gdal.Open(J["terrain"]); a = t.ReadAsArray().astype(float); v = t.GetRasterBand(1).GetNoDataValue(); a[a == v] = np.nan; import vs3dt_globe as vg; g = t.GetGeoTransform(); r["exaggeration"] = vg.exaggeration(a, abs(g[1]) * a.shape[1]); r["zoom"] = [g[0], g[3] + g[5] * a.shape[0], g[0] + g[1] * a.shape[1], g[3]]; r["crs"] = t.GetProjection()
    return r
def layers_(sh, d, start, last, time_):
    """vs3dt_show.layers asks QGIS whether a layer is in the watershed file; here GDAL answers."""
    import types
    from osgeo import gdal
    if "qgis.core" in sys.modules: return sh.layers(d, start, last, time_)
    class V:
        def __init__(s, src, *_): s.f, _, s.n = src.partition("|layername=")
        def isValid(s):
            try: return gdal.OpenEx(s.f, gdal.OF_VECTOR).GetLayerByName(s.n) is not None
            except RuntimeError: return False
    q, c = types.ModuleType("qgis"), types.ModuleType("qgis.core"); c.QgsVectorLayer = V; q.core = c; sys.modules.update({"qgis": q, "qgis.core": c})
    try: return sh.layers(d, start, last, time_)
    finally: sys.modules.pop("qgis"), sys.modules.pop("qgis.core")
def netcdf(tif, L):
    """One netCDF file with a time axis from a GeoTIFF with a band for each time. Each map holds from its time to the next. Returns (file, variable)."""
    from osgeo import gdal, osr
    from netCDF4 import Dataset
    tif = Path(tif); f = tif.with_suffix(".nc"); n = "".join(c if c.isalnum() else "_" for c in tif.stem); g = gdal.Open(str(tif)); A = g.ReadAsArray().astype("f4"); A = A[None] if A.ndim == 2 else A; v = g.GetRasterBand(1).GetNoDataValue(); G = g.GetGeoTransform(); s = osr.SpatialReference(); s.ImportFromWkt(g.GetProjection()); T = [[(dt.datetime.fromisoformat(x) - dt.datetime(1970, 1, 1)).total_seconds() / 86400 for x in t] for t in L["times"]]
    A = np.where(np.isfinite(A) & (A != v), A, np.float32(-9999.)); f.unlink(missing_ok=True)
    with Dataset(str(f), "w", format="NETCDF4") as o:
        o.Conventions = "CF-1.8"; o.createDimension("time", len(T)); o.createDimension("bnds", 2); o.createDimension("y", A.shape[1]); o.createDimension("x", A.shape[2])
        t = o.createVariable("time", "f8", ("time",)); t.units = "days since 1970-01-01 00:00:00"; t.calendar = "standard"; t.standard_name = "time"; t.axis = "T"; t.bounds = "time_bnds"; t[:] = [q[0] for q in T]; o.createVariable("time_bnds", "f8", ("time", "bnds"))[:] = T
        for k, m, c0, c in (("y", A.shape[1], G[3], G[5]), ("x", A.shape[2], G[0], G[1])): q = o.createVariable(k, "f8", (k,)); q.units = "m"; q.standard_name = f"projection_{k}_coordinate"; q.axis = k.upper(); q[:] = c0 + (np.arange(m) + .5) * c
        c = o.createVariable("crs", "i4", ()); [setattr(c, k, x) for k, x in s.ExportToCF1().items() if not k.startswith("_")] if hasattr(s, "ExportToCF1") else None; c.spatial_ref = c.crs_wkt = s.ExportToWkt(["FORMAT=WKT1_ESRI"]); q = o.createVariable(n, "f4", ("time", "y", "x"), zlib=True, complevel=4, fill_value=np.float32(-9999.)); q.long_name = L["title"]; q.grid_mapping = "crs"; q[:] = A
    return str(f), n
def advice(p):
    """The new measurements that would improve the calibration most."""
    import vs3dt_advice as va
    d = folder_of(p); r = va.recommend(d, int(p.get("n") or 10), p.get("goal") or "calibration", p.get("kinds") or None, int(p.get("zones") or 3), p.get("days"), p.get("at_once"), bool(p.get("both", True)))
    if p.get("name") and (d / "data/dem.tif").exists() and (d / "setup.json").exists(): Model(p["name"]).done("advice", f"{len(r['rows'])} places, first: {r['rows'][0]['test'].lower()}")
    return dict(name=d.name, group=f"VS3DT {d.name}, new data", crs=r["case"].crs, layers=va.layers(r), figures=[r["png"]], text=f"The list, best first, is above and in {r['csv']}; the places are on the map. The map of the worth shows where else the first one would do as well.")
def contours(p):
    """Contour lines of a map of a run, or of any raster file."""
    import vs3dt_contour as vc
    k = dict(step=p.get("step") or None, base=float(p.get("base") or 0), soft=p.get("soft") or "light", save=bool(p.get("save", True)))
    if p.get("raster"): r = vc.of_layer(p["raster"], p["out"], p["title"], **k); g = "VS3DT contours"
    else: d = folder_of(p); r = vc.of_run(d, p["map"], day=p.get("day"), all_times=bool(p.get("all_times")), **k); g = f"VS3DT {d.name}, contours"
    if not r["lines"]: raise ValueError(f"No contour line crosses this map with an interval of {r['step']:g}. Choose a smaller one.")
    return dict(text=f"{r['lines']:,} lines, every {r['step']:g}. They are in {r['file']}.", group=g, figures=[r["png"]] if r["png"] else [], layers=[dict(file=r["file"], layer="contours", title=r["title"], shape="line", look={"color": "40,40,40", "width": "0.2"}, main=r["step"], label="label", between=["t0", "t1"] if r["timed"] else None, show=True)])
def hydrographs(p):
    import vs3dt_hydro as hy
    d = folder_of(p); r = hy.make(d, bool(p.get("log", True)), print); S = r["rows"]; print(table(S, (("place", "Place"), ("mean_m3_s", "Mean, m3/s"), ("highest_m3_s", "Highest, m3/s"), ("day_of_highest", "Day of the highest")))); return dict(name=d.name, text=f"Hydrographs of {len(S)} places. Saved in {d}: hydrographs.csv, hydrograph_statistics.csv and plots/hydrographs.png.", figures=[str(r["files"][2])])
def places(p):
    import vs3dt_hydro as hy
    d = folder_of(p); to = Path(hy.rerun(d, [dict(name=q["name"], lonlat=q["lonlat"]) for q in p["points"]], log=print)); (to.parent == RUNS) and Model(to.name).digest(); r = hydrographs(dict(folder=str(to))); return dict(r, text=f"The run with the new points is {to.name}. " + r["text"], **maps(to))
def refresh(p): m = Model(p["name"]); m.digest(); return dict(name=m.dir.name, text="Loaded: " + "; ".join(f"{n.lower()} ({m.steps[k]})" for k, n in STEPS if k in m.steps) + ".", **(dict(layers=m.shown(), zoom=list(m.state["shed"]["boundary"].bounds), crs=m.state["shed"]["crs"]) if m.state["shed"] else {}))
def ramps():
    """The colours of the maps, eleven for each ramp, by their names in QGIS."""
    import matplotlib as mpl
    return {n.lower(): [[round(255 * float(x)) for x in mpl.colormaps[m](k / 10)[:3]] for k in range(11)] for n, m in [(k, k) for k in ("Blues", "YlGnBu", "Oranges", "RdYlBu", "Greens", "Purples", "RdBu", "YlGn", "PuBu", "RdYlGn", "Spectral", "Reds", "YlOrBr", "BuPu", "YlOrRd")] + [(k, k.lower()) for k in ("Viridis", "Magma", "Plasma", "Inferno", "Cividis")]}
def about_source(choices, k): n = next((q[2] for q in choices if q[0] == k and len(q) > 2), ""); n and print(f"{titles(choices)[k]}: {n}")
def choices(p=None):
    """tools/arcgis_choices.json: the sources, crops and rates, for the lists of the tools."""
    import vs3dt_advice as va, vs3dt_contour as vo, vs3dt_show as sh, vs3dt_crops as vc, vs3dt_laptop as vp, vs3dt_manage as vm, vs3dt_quality as wq, vs3dt_scenario as vx
    o = dict(soils=vs.SOILS, geology=vs.GEOLOGY, eto=vs.ETO, landcover=vs.LANDCOVER, rates=wq.RATES, crops=[dict(r, peak=vc.peak(r)) for r in vc.table()], units=list(vm.UNITS), wet_year=vx.WET_YEAR, irrigation=vm.IRRIGATION, fertilizer=vm.FERTILIZER, harvest=vm.HARVEST, cores=vp.fast_cores(), ramps=ramps(), smooth=[q[:2] for q in vo.SMOOTH], goals=list(va.GOALS.items()), measures=[(k, f"{q[0]}: {q[1][0].lower() + q[1][1:]}") for k, q in va.KINDS.items()], maps={**{f"{k}.tif": t if k.startswith("irr") else f"{t}, last output" for k, (t, *_) in sh.MAPS.items()}, "land_surface_m.tif": "Land surface, m", **{f"time/{k}.tif": t for k, (t, *_) in sh.TIME.items()}}); (HERE / "arcgis_choices.json").write_text(json.dumps(plain(o)), encoding="utf-8"); return dict(text="The lists are ready.")

DO = {f.__name__: f for f in (outlet, elevation, rename_stream, soils, geology, weather, vegetation, quality, model, calibrate, area, scenario, compare, show, contours, advice, hydrographs, places, refresh, choices)}
def main(step, asked, answer):
    token = Token(); use(token); stop = Path(str(answer) + ".stop"); end = threading.Event()
    def watch():
        old = ""
        while not end.wait(.5):
            if stop.exists() and not token.stopped: token.stop()
            if token.text and token.text != old: old = token.text; print("@@" + old, flush=True)
    threading.Thread(target=watch, daemon=True).start()
    try: r = dict(DO[step](json.loads(Path(asked).read_text(encoding="utf-8"))) or {}, ok=True)
    except Stopped: r = dict(ok=False, stopped=True, error="Stopped.")
    except (ValueError, FileNotFoundError) as e: r = dict(ok=False, error=str(e), trace=traceback.format_exc())
    except Exception as e: r = dict(ok=False, error=str(e) if isinstance(e, RuntimeError) and str(e) else f"{type(e).__name__}: {e}", trace=traceback.format_exc()); print(r["trace"])
    end.set(); Path(answer).write_text(json.dumps(plain(r)), encoding="utf-8"); sys.stdout.flush(); return r
if __name__ == "__main__":
    try: sys.stdout.reconfigure(encoding="utf-8", line_buffering=True)
    except AttributeError: pass
    os._exit(0 if main(*sys.argv[1:4])["ok"] else 1)                # a request that is still open does not keep the program alive
