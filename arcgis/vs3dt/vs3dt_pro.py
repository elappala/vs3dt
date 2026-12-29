# -*- coding: utf-8 -*-
"""What the VS3DT tools of ArcGIS Pro share: the VS3DT folder, the program that does a step, and the maps. Also used by the notebook."""
import hashlib, json, os, queue, shutil, subprocess, sys, tempfile, uuid, threading, time
from pathlib import Path
import arcpy
HERE = Path(__file__).resolve().parent; PAYLOAD = HERE / "program"; STAMP = ".vs3dt_plugin.json"; WIN = os.name == "nt"; EXE = ".exe" if WIN else ""
NOTE = Path(os.environ.get("APPDATA") or Path.home() / ".config") / "VS3DT" / "arcgis.json"
HIDE = dict(creationflags=0x08000000) if WIN else {}              # no black window

# ------------------------------------------------------------------ the VS3DT folder
def home():
    """The VS3DT folder that was chosen, or the usual one. None when neither holds the program."""
    c = [HERE.parent] if HERE.name == "tools" else []             # the copy in the VS3DT folder, for the notebook
    try: c.append(json.loads(NOTE.read_text(encoding="utf-8"))["home"])
    except (OSError, ValueError, KeyError): pass
    return next((str(d) for d in [*c, Path.home() / "VS3DT"] if (Path(d) / "tools/vs3dt_steps.py").exists()), None)
def need():
    h = home()
    if h is None: raise arcpy.ExecuteError("First run the tool 'Install or update VS3DT' (4 Program).")
    return Path(h)
def runs(): h = home(); return Path(h) / "runs" if h else None
def models(finished=False):
    """Names of the models, the newest first."""
    r = runs()
    if r is None or not r.is_dir(): return []
    q = [d for d in r.iterdir() if (d / "model.vsb").exists()] if finished else [d for d in r.iterdir() if (d / "data").is_dir() and ((d / "data/outlet.json").exists() or (d / "data/watershed.gpkg").exists())]; t = lambda d: max(f.stat().st_mtime for f in (d, d / "setup.json", d / "model.vsb") if f.exists())
    return [d.name for d in sorted(q, key=t, reverse=True)]
def lists():
    """Sources, crops and rates. The toolbox brings a copy, for the time before the program is installed."""
    h = home(); L = {}
    for f in [HERE / "arcgis_choices.json"] + ([Path(h) / "tools/arcgis_choices.json"] if h else []):     # an installed version that is older lacks the newer lists
        if f.exists(): L.update(json.loads(f.read_text(encoding="utf-8")))
    if L: return L
    raise RuntimeError("The file arcgis_choices.json of the toolbox is missing. Unpack the ZIP file again.")
def known(name):
    """What the last step left for the panes. A model of the QGIS plugin has it after the tool Continue a model, or is read here once."""
    r = runs(); d = r / name if r and name else None
    if d is None or not d.is_dir(): return {}
    f, s = d / "arcgis.json", [q for q in (d / "setup.json", d / "model.vsb") if q.exists()]
    if not f.exists() or any(q.stat().st_mtime > f.stat().st_mtime + 2 for q in s):
        try: work("refresh", dict(name=name), None, add=False)
        except Exception: pass
    try: return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError): return {}
def digest(f): return hashlib.sha256(Path(f).read_bytes()).hexdigest()
def place_of(folder):
    """The folder itself when it is a VS3DT folder or an empty one with that name, otherwise a folder VS3DT in it."""
    h = Path(folder); return h if (h / "tools/vs3dt_tools.py").exists() or h.name.lower() == "vs3dt" else h / "VS3DT"
def install(folder, compile_, messages):
    """Copy the program to the folder, or bring it up to date. Models in runs are never touched; a program file that you changed is kept beside the new one."""
    h = Path(folder); say = messages.addMessage; h.mkdir(parents=True, exist_ok=True); stamp = h / STAMP; mine = stamp.exists() or not (h / "tools/vs3dt_tools.py").exists(); old = json.loads(stamp.read_text(encoding="utf-8")) if stamp.exists() else {}; new = dict(old)
    if not PAYLOAD.is_dir(): raise arcpy.ExecuteError("The folder 'program' of the toolbox is missing. Unpack the ZIP file again.")
    for f in sorted(PAYLOAD.rglob("*")):
        if not f.is_file() or "__pycache__" in f.parts: continue
        rel = f.relative_to(PAYLOAD).as_posix(); to = h / rel; new[rel] = digest(f)
        if to.exists():
            now = digest(to)
            if now == new[rel]: continue
            if now != old.get(rel):
                k, n = to.with_name(f"{to.stem} (yours){to.suffix}"), 2
                while k.exists(): k = to.with_name(f"{to.stem} (yours {n}){to.suffix}"); n += 1
                to.rename(k); say(f"You had changed {rel}: your file is kept as {k.name}")
        to.parent.mkdir(parents=True, exist_ok=True); shutil.copyfile(f, to)
    for d in own_packages(): shutil.copytree(d, h / "python_packages", dirs_exist_ok=True)          # for the notebook, which looks there
    (h / "runs").mkdir(exist_ok=True); stamp.write_text(json.dumps(new, indent=1), encoding="utf-8"); NOTE.parent.mkdir(parents=True, exist_ok=True); NOTE.write_text(json.dumps(dict(home=str(h))), encoding="utf-8"); say(f"The program is in {h}")
    r = subprocess.run([python(), "-X", "utf8", str(HERE / "check_program.py"), str(h), "compile" if compile_ else "check"], capture_output=True, text=True, encoding="utf-8", errors="replace", env=environment(h), **HIDE); say((r.stdout + r.stderr).strip())
    if r.returncode: raise arcpy.ExecuteError("VS3DT is not ready. The lines above say what is missing.")
    work("choices", {}, messages, add=False); say("VS3DT is ready. Start with the tool 1. Watershed outlet."); return h

# ------------------------------------------------------------------ one step, in a program of its own
def python():
    """The Python of ArcGIS Pro. Inside ArcGIS Pro, sys.executable is ArcGIS Pro itself."""
    return str(next((f for f in (Path(sys.exec_prefix) / "python.exe", Path(sys.exec_prefix) / "bin/python3") if f.exists()), sys.executable))
def own_packages():
    """Folders with packages that this Python lacks. ArcGIS Pro 3.8 has no shapely, so the toolbox brings it, for each version of Python."""
    import importlib.util
    d = HERE / "packages" / f"py{sys.version_info[0]}{sys.version_info[1]}"; return [] if importlib.util.find_spec("shapely") or not d.is_dir() else [d]
def environment(h):
    e = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}; p = Path(sys.exec_prefix); e["PYTHONPATH"] = os.pathsep.join(str(d) for d in (Path(h) / "python_packages", HERE / "python_packages", *own_packages()) if d.is_dir()); e["PYTHONUTF8"] = "1"; e["PYTHONWARNINGS"] = "ignore::FutureWarning"; e["MPLBACKEND"] = "Agg"
    if WIN:
        e["PATH"] = os.pathsep.join([str(p), str(p / "Library/bin"), str(p / "Scripts"), e.get("PATH", "")])
        for k, d in (("GDAL_DATA", "Library/share/gdal"), ("PROJ_LIB", "Library/share/proj"), ("PROJ_DATA", "Library/share/proj")):
            if (p / d).is_dir(): e[k] = str(p / d)
    return e
def stop(p, flag):
    """Ask the step to stop, and end it with all that it started when it does not."""
    flag.write_text("stop"); t = time.time()
    while p.poll() is None and time.time() - t < 15: time.sleep(.2)
    if p.poll() is None: subprocess.run(["taskkill", "/PID", str(p.pid), "/T", "/F"], capture_output=True, **HIDE) if WIN else p.kill()
def work(step, asked, messages=None, add=True, drop=False):
    """Do one step. Its text goes to the messages, its maps to the map. Returns the answer; raises ExecuteError with the reason when the step fails."""
    h = need(); say = messages.addMessage if messages else lambda t: None; d = Path(tempfile.mkdtemp(prefix="vs3dt_")); a, b = d / "asked.json", d / "answer.json"; a.write_text(json.dumps(asked), encoding="utf-8")
    if drop: remove(h / "runs" / asked["name"], None if drop is True else drop)
    if messages: arcpy.env.autoCancelling = False; arcpy.SetProgressor("default", "Starting")
    p = subprocess.Popen([python(), "-X", "utf8", "-u", str(h / "tools/vs3dt_steps.py"), step, str(a), str(b)], cwd=str(h), env=environment(h), stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, encoding="utf-8", errors="replace", **HIDE); q = queue.Queue(); t = threading.Thread(target=lambda: [q.put(x) for x in p.stdout], daemon=True); t.start(); halted = False
    try:
        while t.is_alive() or not q.empty():
            try: x = q.get(timeout=.3).rstrip()
            except queue.Empty: x = None
            if x and messages:
                if x.startswith("@@"): arcpy.SetProgressorLabel(x[2:])
                elif x.startswith("WARNING"): messages.addWarningMessage(x)
                else: say(x); arcpy.SetProgressorLabel(x.strip()[:120])
            if messages and arcpy.env.isCancelled and not halted: halted = True; arcpy.SetProgressorLabel("Stopping"); stop(p, Path(str(b) + ".stop"))
        p.wait(30); r = json.loads(b.read_text(encoding="utf-8")) if b.exists() else dict(ok=False, error="Stopped." if halted else f"The program ended without an answer (code {p.returncode}).")
    finally:
        if p.poll() is None: stop(p, Path(str(b) + ".stop"))
        shutil.rmtree(d, ignore_errors=True)
    if not r["ok"]:
        if messages: messages.addErrorMessage(r["error"]); raise arcpy.ExecuteError
        raise arcpy.ExecuteError(r["error"])
    if r.get("text") and messages: (messages.addWarningMessage if "WARNING" in r["text"] else say)("\n" + r["text"])
    if add and r.get("layers"):
        bad = show(r)
        if bad and messages: messages.addWarningMessage("These maps could not be shown: " + "; ".join(bad))
    for f in r.get("figures") or []:
        say(f"Figure: {f}")
        if WIN and messages:
            try: os.startfile(f)
            except OSError: pass
    return r

def slices(place, messages=None):
    """The window with the slices, in a program of its own that goes on beside ArcGIS Pro."""
    h = need(); d = Path(place["folder"]) if place.get("folder") else h / "runs" / place["name"]
    if not (d / "model.vsb").exists(): raise arcpy.ExecuteError(f"{d.name} holds no finished run.")
    e = environment(h); e.pop("MPLBACKEND"); log = Path(tempfile.gettempdir()) / "vs3dt_slicer.txt"
    with open(log, "w") as o: p = subprocess.Popen([python(), "-X", "utf8", str(h / "tools/vs3dt_slicer.py"), str(d)], cwd=str(h), env=e, stdin=subprocess.DEVNULL, stdout=o, stderr=o, **HIDE)
    try: p.wait(6)
    except subprocess.TimeoutExpired: messages and messages.addMessage(f"The slices of {d.name} open in a window of their own. It may stand behind ArcGIS Pro."); return p
    if p.returncode: raise arcpy.ExecuteError("The window could not be opened: " + log.read_text(errors="replace")[-800:])
# ------------------------------------------------------------------ what was clicked or drawn
def template(kind): f = HERE / "templates" / f"{kind}.shp"; return str(f) if f.exists() else None
def points(value, start=0):
    """Clicked points: [{"name", "lonlat"}, ...]."""
    out = []; wgs = arcpy.SpatialReference(4326)
    if value is None: return out
    f = [x.name for x in arcpy.Describe(value).fields]; n = next((x for x in f if x.lower() == "name"), None)
    with arcpy.da.SearchCursor(value, ["SHAPE@", n] if n else ["SHAPE@"], spatial_reference=wgs) as c:
        for r in c:
            if r[0] is None: continue
            for g in r[0] if r[0].type == "multipoint" else [r[0].firstPoint]: out.append(dict(name=str((r[1] if n else None) or f"Point {start + len(out) + 1}"), lonlat=[round(g.X, 6), round(g.Y, 6)]))
    return out
def polygons(value, name, area):
    """Drawn fields or a polygon layer, saved as a shapefile with the model. None when there are none."""
    if value is None or int(arcpy.management.GetCount(value)[0]) == 0: return None
    f = need() / "runs" / name / "data" / f"management_{''.join(c if c.isalnum() else '_' for c in area)}.shp"
    if arcpy.Exists(str(f)): arcpy.management.Delete(str(f))
    arcpy.management.CopyFeatures(value, str(f)); return str(f)
def raster(value):
    """(file, name, folder for results) of a raster layer. A map inside a geodatabase is copied to a GeoTIFF first."""
    d = arcpy.Describe(value); f = d.catalogPath; o = Path(project().homeFolder) / "vs3dt_contours"; o.mkdir(exist_ok=True); name = getattr(d, "nameString", None) or d.name
    if not os.path.isfile(f): t = o / ("".join(c if c.isalnum() else "_" for c in name) + ".tif"); arcpy.management.Delete(str(t)) if arcpy.Exists(str(t)) else None; arcpy.management.CopyRaster(value, str(t)); f = str(t)
    return f, name, str(o)
def wkt(c):
    if c is None: return None
    s = c if isinstance(c, arcpy.SpatialReference) else arcpy.SpatialReference(); s is c or s.loadFromString(str(c)); return s.exportToString().split(";")[0] if s.name else None

# ------------------------------------------------------------------ maps
def _test(P=[]):
    """For tests without a window: the project in this variable, opened once."""
    if not P or P[0].filePath != os.environ["VS3DT_PROJECT"]: P[:] = [arcpy.mp.ArcGISProject(os.environ["VS3DT_PROJECT"])]
    return P[0]
def project(): return arcpy.mp.ArcGISProject("CURRENT") if not os.environ.get("VS3DT_PROJECT") else _test()
def the_map(p):
    m = p.activeMap
    if m is not None and m.mapType == "MAP": return m
    return next(iter(p.listMaps()), None) or p.createMap("VS3DT", "Map")
def source_of(l):
    try: return str(l.dataSource) if l.supports("DATASOURCE") else ""
    except Exception: return ""
def remove(folder, titles=None):
    """Take the layers of a run out of the maps, before their files are written again: Windows does not let a file be changed that a map has open."""
    try: p = project()
    except OSError: return                                       # a tool that runs outside ArcGIS Pro has no map
    b = str(Path(folder)).lower() + os.sep
    for m in p.listMaps():
        for l in m.listLayers():
            if not l.isGroupLayer and b in source_of(l).lower().replace("/", os.sep) and (titles is None or l.name in titles): m.removeLayer(l)
    arcpy.management.ClearWorkspaceCache()
def group(m, name):
    g = next((l for l in m.listLayers() if l.isGroupLayer and l.name == name), None)
    return g or m.createGroupLayer(name)
def show(r, m=None):
    """Put the layers of an answer in the map. A layer of the same name in the same group is replaced. Returns what could not be shown."""
    try: p = project()
    except OSError: return []
    m = m or the_map(p); G = r.get("group") or f"VS3DT setup {r.get('name', '')}".strip(); bad = []; timed = [L for L in r["layers"] if L.get("times")]; flat = [L for L in r["layers"] if not L.get("times")]
    for name, S in ((G, flat), (f"{G}, through time", timed)):
        if not S: continue
        g = group(m, name); old = {l.name: l for l in g.listLayers()}
        for L in reversed(S):                                   # each new layer goes on top
            try:
                if L["title"] in old: m.removeLayer(old.pop(L["title"]))
                l = make(m, L); at = m.addLayerToGroup(g, l, "BOTTOM" if L.get("bottom") else "TOP"); m.removeLayer(l); l = at[0] if at else next(q for q in g.listLayers() if q.name == L["title"]); l.visible = bool(L.get("show"))
            except Exception as e: bad.append(f"{L['title']} ({str(e).strip().splitlines()[-1] if str(e).strip() else type(e).__name__})")
    if r.get("zoom") and p.activeView is not None and hasattr(p.activeView, "camera"):
        a, b, c, d = r["zoom"]; s = arcpy.SpatialReference(); s.loadFromString(esri(r["crs"])); k = .08 * max(c - a, d - b)
        try: p.activeView.camera.setExtent(arcpy.Extent(a - k, b - k, c + k, d + k, spatial_reference=s).projectAs(m.spatialReference))
        except Exception: pass
    if r.get("range"): clock(p, r)
    if os.environ.get("VS3DT_PROJECT"): p.save()
    return bad
def esri(text):
    """A coordinate system in the form of Esri, from the text of GDAL."""
    try: from osgeo import osr; s = osr.SpatialReference(); s.ImportFromWkt(text); s.MorphToESRI(); return s.ExportToWkt()
    except ImportError: return text
def make(m, L):
    """One layer with its colours, at the top of the map."""
    if L.get("times"): n = f"vs3dt_{uuid.uuid4().hex[:12]}"; q = arcpy.md.MakeMultidimensionalRasterLayer(L["file"], n, L["variable"], "ALL").getOutput(0); l = m.addLayer(q, "TOP")[0]
    elif L.get("raster"): l = m.addDataFromPath(L["file"])
    else: l = m.addDataFromPath(os.path.join(L["file"], "main." + L["layer"]) if L.get("layer") else L["file"])
    l.name = L["title"]
    if L.get("transparency"): l.transparency = L["transparency"]
    if L.get("raster"): L.get("plain") or colours(l, L)
    elif L.get("unique"): unique(l, L["unique"])
    elif L.get("main"): heavy(l, L["main"])
    else: symbol(l, L)
    if L.get("label"):
        try: c = l.listLabelClasses()[0]; c.expression = f"$feature.{L['label']}"; c.visible = True; l.showLabels = True
        except (IndexError, AttributeError): pass
    if L.get("between"): l.enableTime(*L["between"])
    return l
def rgb(t, clear=100): c = [int(float(x)) for x in t.split(",")[:3]] if "," in t else [int(t.lstrip("#")[i:i + 2], 16) for i in (0, 2, 4)]; return {"RGB": c + [clear]}
def symbol(l, L):
    k, s = L.get("look") or {}, l.symbology; y = s.renderer.symbol; shape = L["shape"]
    if shape == "point":
        for n in (dict(star="Star 1", circle="Circle 1", triangle="Triangle 1", square="Square 1", diamond="Diamond 1", pentagon="Pentagon 1", cross2="X").get(k.get("name"), ""),):
            try: n and y.applySymbolFromGallery(n)
            except Exception: pass
        y.color = rgb(k.get("color", "0,0,0")); y.size = max(5., 2.8 * float(k.get("size", 3))) if float(k.get("size", 3)) < 8 else float(k["size"])
    elif shape == "line": y.color = rgb(k.get("color", "31,111,214")); y.size = max(1., 2.8 * float(k.get("width", .5))) if float(k.get("width", .5)) < 1 else float(k["width"])
    else: y.color = rgb("0,0,0", 0); y.outlineColor = rgb(k.get("outline_color", "0,0,0")); y.outlineWidth = max(.3, 2.8 * float(k.get("outline_width", .5))) if float(k.get("outline_width", .5)) < 1 else float(k["outline_width"])
    s.renderer.symbol = y; l.symbology = s
def unique(l, U):
    s = l.symbology; s.updateRenderer("UniqueValueRenderer"); s.renderer.fields = [U["field"]]; have = {str(k): (t, c) for k, t, c in U["items"]}
    for g in s.renderer.groups:
        for i in g.items:
            v = str(i.values[0][0])
            if v in have: i.label = have[v][0]; i.symbol.color = rgb(have[v][1]); i.symbol.outlineColor = rgb("90,90,90"); i.symbol.outlineWidth = .4
    l.symbology = s
def heavy(l, step):
    """Contour lines: each fifth line heavier."""
    s = l.symbology; s.updateRenderer("UniqueValueRenderer"); s.renderer.fields = ["main"]
    for g in s.renderer.groups:
        for i in g.items: m = str(i.values[0][0]) == "1"; i.symbol.color = rgb("40,40,40"); i.symbol.size = 1.5 if m else .5; i.label = f"each {step * (5 if m else 1):g}"
    l.symbology = s
def colours(l, L):
    """The colours of the map between two fixed values, the same for every time. The ramps are those of the QGIS plugin."""
    c = l.getDefinition("V3"); z = arcpy.cim.CreateCIMObjectFromClassName("CIMRasterStretchColorizer", "V3"); R = lists()["ramps"]; C = R.get(L["ramp"].lower(), R["viridis"]); C = C[::-1] if L.get("invert") else C; new = lambda n: arcpy.cim.CreateCIMObjectFromClassName(n, "V3")
    def colour(v): q = new("CIMRGBColor"); q.values = [*map(float, v), 100.]; return q
    ramp = new("CIMMultipartColorRamp"); P = []
    for a, b in zip(C[:-1], C[1:]): q = new("CIMLinearContinuousColorRamp"); q.fromColor, q.toColor = colour(a), colour(b); P.append(q)
    ramp.colorRamps = P; ramp.weights = [1.] * len(P); lo, hi = L.get("span") or span(L["file"]); z.colorRamp = ramp; z.stretchType = "MinimumMaximum"; z.statsType = "GlobalStats"; z.useCustomStretchMinMax = True; z.customStretchMin, z.customStretchMax = float(lo), float(hi); z.useGammaStretch = False; z.gammaValue = 1.
    z.stretchClasses = []
    for v, t in ((lo, f"{lo:.4g}"), ((lo + hi) / 2, ""), (hi, f"{hi:.4g}")): k = new("CIMRasterStretchClass"); k.value, k.label = float(v), t; z.stretchClasses.append(k)
    z.minLabel, z.maxLabel = f"{lo:.4g}", f"{hi:.4g}"; c.colorizer = z; l.setDefinition(c)
def span(f):
    import numpy as np
    r = arcpy.Raster(f); a = arcpy.RasterToNumPyArray(r, nodata_to_value=np.nan) if r.pixelType.startswith("F") else arcpy.RasterToNumPyArray(r).astype(float); a = a[np.isfinite(a)]
    if not a.size: return 0., 1.
    a, b = np.percentile(a, [1, 99.5]); return float(a), float(max(b, a + 1e-6))
def clock(p, r):
    """The time slider of the map: the days of the run, one step at a time."""
    import datetime as dt
    try: t = p.activeView.time
    except AttributeError: return
    try: a, b = (dt.datetime.fromisoformat(x) for x in r["range"]); step = max(1, round(r.get("step_days") or 1)); t.isTimeEnabled = True; t.startTime, t.endTime = a, min(b, a + dt.timedelta(step)); t.setTimeInclusion("INCLUDE_ONLY_START"); t.setTimeStep(step, "Days")
    except Exception: pass
def scene(r, globe, messages=None):
    """The maps of a run in a local scene or on the globe, on its own land surface."""
    p = project(); n = f"{r.get('group') or 'VS3DT'}, {'globe' if globe else '3D'}"; old = next((m for m in p.listMaps() if m.name == n), None)
    if old is not None: p.deleteItem(old)
    for kind in (("GLOBE", "GLOBAL_SCENE") if globe else ("SCENE", "LOCAL_SCENE")):          # the names differ between versions of ArcGIS Pro
        try: m = p.createMap(n, kind); break
        except ValueError: m = None
    if m is None: raise arcpy.ExecuteError("This version of ArcGIS Pro does not let a tool make a scene.")
    k = float(r.get("exaggeration") or 1.); d = m.getDefinition("V3"); new = lambda q: arcpy.cim.CreateCIMObjectFromClassName(q, "V3")
    if not globe: s = arcpy.SpatialReference(); s.loadFromString(esri(r["crs"])); m.spatialReference = s
    lost = []
    if r.get("terrain"):
        try: m = land(p, m, r["terrain"], k)
        except Exception as e: lost = [f"the land surface ({type(e).__name__} {e})"]; k = 1.
    bad = show(dict(r, zoom=None, range=None), m) + lost
    v = None if os.environ.get("VS3DT_PROJECT") else (m.openView(), p.activeView)[1]
    if r.get("range"): clock(p, r)
    try:
        s = arcpy.SpatialReference(); s.loadFromString(esri(r["crs"])); a, b, c, e = r["zoom"]; v.camera.setExtent(arcpy.Extent(a, b, c, e, spatial_reference=s).projectAs(m.spatialReference))
    except Exception: pass
    if os.environ.get("VS3DT_PROJECT"): p.save()
    if messages: messages.addMessage(f"The view is open: {n}." + (f" Heights are drawn {k:g} times too large." if k != 1 else " Heights are drawn to scale.")); bad and messages.addWarningMessage("These parts could not be shown: " + "; ".join(bad))
    return m
def land(p, m, f, k):
    """The elevation model of the run as the ground of a scene that is still empty. Python cannot give a ground its data, so the scene goes through a map file."""
    n = m.name; m.addDataFromPath(f); d = Path(tempfile.mkdtemp(prefix="vs3dt_")); x = d / "scene.mapx"
    try:
        m.exportToMAPX(str(x)); J = json.loads(x.read_text(encoding="utf-8-sig")); g = J["elevationSurfaceLayerDefinitions"][0]; L = J["layerDefinitions"]; u = [l["uRI"] for l in L]
        for l in L: l["name"] = "Land surface of the run"; l["visibility"] = True
        g["elevationSourceLayers"] = u; g["verticalExaggeration"] = k; g["elevationMode"] = "BaseGlobeSurface"; q = J["mapDefinition"]; q["layers"] = [a for a in q.get("layers", []) if a not in u]; q["name"] = n; x.write_text(json.dumps(J), encoding="utf-8"); m.name = n + " (old)"; new = p.importDocument(str(x)); p.deleteItem(m); return new
    finally: shutil.rmtree(d, ignore_errors=True)