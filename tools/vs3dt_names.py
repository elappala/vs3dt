"""Names of streams, from the USGS, and their places on the streams of a model.

The names are the official ones of the Geographic Names Information System (GNIS), read by location from the 3D Hydrography Program, or from NHDPlus High
Resolution where that does not answer. Only the corners of the area are sent. The answer is kept in a file, so a model can be opened again without a connection.

The streams of a model come from its elevation model and never lie exactly on the lines of the USGS. A named stream is one way downstream, so its name goes to
the one path along the streams of the model that follows its line best. Side streams that run beside it for a short way do not get its name.
"""
import json, time
from pathlib import Path
import numpy as np
WEB = "https://hydro.nationalmap.gov/arcgis/rest/services/"
SOURCES = [dict(name="USGS 3D Hydrography Program", url=WEB + "3DHP_all/MapServer/50/query", label="gnisidlabel", gnis="gnisid", path="levelpath", seq="hydrosequence", down="dnhydrosequence", next="dnlevelpath"),
           dict(name="USGS NHDPlus High Resolution", url=WEB + "NHDPlus_HR/MapServer/3/query", label="gnis_name", gnis="gnis_id", path="levelpathi", seq="hydroseq", down="dnhydroseq", next="dnlevelpat")]
NEAR = 90.                                                         # a stream of the model may lie this far from the line of the USGS, m

def _ask(s, lines=False, **k):
    """Features of one source; the service sends at most 2,000 at a time."""
    import vs3dt_sources as vs
    out = []; k = dict(f="json", outSR=4326, returnGeometry=str(lines).lower(), **k)
    for n in range(60):
        r = vs.get(s["url"], {**k, "resultOffset": len(out)}, timeout=60, tries=2)
        if "error" in r: raise RuntimeError(f"{s['name']} does not answer ({r['error'].get('message', '')})")
        out += r.get("features", [])
        if not r.get("exceededTransferLimit") or not r.get("features"): break
    return out
def _box(b): return dict(geometry=",".join(f"{q:.5f}" for q in b), geometryType="esriGeometryEnvelope", inSR=4326, spatialRel="esriSpatialRelIntersects")

def _downstream(s, a, most=8):
    """The first name on the way down from a flowline without a name, or None."""
    f = ",".join((s["label"], s["path"], s["seq"], s["down"], s["next"]))
    for _ in range(most):
        if not a.get(s["path"]) or not a.get(s["down"]): return None
        way = a[s["path"]] if a.get(s["next"]) == a[s["path"]] else a[s["next"]]
        if not way: return None
        Q = sorted((q["attributes"] for q in _ask(s, where=f"{s['path']}={int(way)} AND {s['seq']}<={int(a[s['down']])}", outFields=f)), key=lambda q: -q[s["seq"]])      # sequence numbers fall downstream
        if not Q: return None
        for q in Q:
            if q[s["label"]]: return q[s["label"]]
        a = Q[-1]
    return None

def lookup(shed, crs, log=print):
    """Named flowlines in and around a watershed: dict(source, read, streams=[dict(name, gnis, lines=[[[lon, lat], ...], ...])], into = name of the stream that the
    outlet's stream flows into, when it has no name itself). Raises RuntimeError when no service answers."""
    import vs3dt_sources as vs
    b = shed["boundary"].buffer(200).bounds; box = vs.to_box(b, crs, 4326); x, y = shed["outlet"]; near = vs.to_box((x - 150, y - 150, x + 150, y + 150), crs, 4326); why = None
    for s in SOURCES:
        try:
            N = {}
            for f in _ask(s, where=f"{s['label']} IS NOT NULL", outFields=f"{s['label']},{s['gnis']}", geometryPrecision=6, lines=True, **_box(box)):
                a = f["attributes"]; q = N.setdefault(str(a[s["gnis"]]), dict(name=a[s["label"]].strip(), gnis=str(a[s["gnis"]]), lines=[])); q["lines"] += [[[round(float(c), 6) for c in p[:2]] for p in l] for l in f["geometry"]["paths"] if len(l) > 1]
            o = _ask(s, outFields="*", **_box(near))
        except (RuntimeError, OSError, KeyError, ValueError) as e: why = e; continue
        if not N and not o: continue                                 # no streams of this source here
        into = None
        if o and not any(f["attributes"].get(s["label"]) for f in o):
            try: into = _downstream(s, max((f["attributes"] for f in o), key=lambda a: a.get("streamorder") or a.get("streamorde") or 0))
            except (RuntimeError, OSError, KeyError, ValueError): pass
        log(f"  {len(N)} named streams in and near the watershed, from the {s['name']}"); return dict(source=s["name"], read=time.strftime("%Y-%m-%d"), outlet=[float(x), float(y)], area=list(map(float, b)), streams=sorted(N.values(), key=lambda q: q["name"]), into=into)
    if why is not None: raise RuntimeError(f"The names of the streams could not be read: {why}")
    return dict(source=SOURCES[0]["name"], read=time.strftime("%Y-%m-%d"), outlet=[float(x), float(y)], area=list(map(float, b)), streams=[], into=None)

def tree(streams):
    """How stream lines hang together: the next line downstream (-1 = none), those that enter each, an order from the heads down, and the length of all streams above and with each, m."""
    key = lambda c: (round(c[0], 1), round(c[1], 1)); start = {}; n = len(streams); E = [(key(l.coords[0]), key(l.coords[-1])) for l in streams]
    for i, e in enumerate(E): start.setdefault(e[0], i)
    down = [start.get(e[1], -1) for e in E]; up = [[] for _ in E]; [up[d].append(i) for i, d in enumerate(down) if d >= 0 and d != i]; order, todo = [], [i for i in range(n) if down[i] < 0]
    while todo: i = todo.pop(); order.append(i); todo += up[i]        # from the outlet up
    order.reverse(); above = np.array([l.length for l in streams])
    for i in order:
        if down[i] >= 0 and down[i] != i: above[down[i]] += above[i]
    return down, up, order, above
def pieces(g):
    """The straight pieces of lines, for a fast search."""
    import shapely
    c, i = shapely.get_coordinates(shapely.get_parts(g), return_index=True); k = i[:-1] == i[1:]; return shapely.linestrings(np.stack([c[:-1][k], c[1:][k]], 1))
def match(streams, found, crs, near=NEAR):
    """Name of each stream line of the model ("" = none). Lines run downstream and are cut at the junctions, as delineate makes them."""
    import shapely, vs3dt_sources as vs
    from shapely.geometry import LineString, MultiLineString
    n = len(streams); out = [""] * n; best = np.zeros(n); whose = np.zeros(n)
    if not n or not found.get("streams"): return out
    down, up, order, above = tree(streams); long = np.array([l.length for l in streams]); m = np.maximum(3, (long // 40).astype(int)); own = np.repeat(np.arange(n), m); P0 = shapely.line_interpolate_point(np.array(streams, object)[own], np.concatenate([(np.arange(k) + .5) / k for k in m]), normalized=True); XY = shapely.get_coordinates(P0)
    near = near * np.clip(np.sqrt(above / 5e4), .6, 4.); far = near[own]; box = shapely.box(XY[:, 0].min() - 400, XY[:, 1].min() - 400, XY[:, 0].max() + 400, XY[:, 1].max() + 400)      # large rivers wander in wide valleys, so there the two lines lie farther apart
    for q in found["streams"]:
        g = [LineString(vs.transform(l, 4326, crs)) for l in q["lines"]]; g = MultiLineString([l for l in g if l.intersects(box)])
        if g.is_empty: continue
        b = g.bounds; k = np.flatnonzero((XY[:, 0] > b[0] - far) & (XY[:, 0] < b[2] + far) & (XY[:, 1] > b[1] - far) & (XY[:, 1] < b[3] + far))
        if not len(k): continue
        t = shapely.STRtree(pieces(g)); q_, d = t.query_nearest(P0[k], return_distance=True, all_matches=False); hit = np.zeros(len(XY), bool); hit[k[q_[0]]] = d <= far[k[q_[0]]]; share = np.bincount(own, hit, n) / m; gain = (2 * share - 1) * long       # metres beside the line less metres away from it
        sum_, way = gain.copy(), [-1] * n
        for i in order:
            u = max(up[i], key=lambda k: sum_[k], default=-1)
            if u >= 0 and sum_[u] > 0: sum_[i] += sum_[u]; way[i] = u
        i = int(np.argmax(sum_)); score = float(sum_[i]); P = []
        while i >= 0: P.append(i); i = way[i]
        if sum(share[k] * long[k] for k in P) < 2 * near[P[0]] and len(P) < n: continue      # it only touches the streams of the model
        for k in P:
            b = share[k] * long[k]
            if not out[k] or b > 1.1 * best[k] or b > .9 * best[k] and score > whose[k]: out[k] = q["name"]; best[k] = b; whose[k] = score      # as near as another: the name that is right for a longer way
    return out

def last_line(shed, outlet=None):
    """The stream line that ends at an outlet, the largest when more than one does, or -1."""
    if not shed["streams"]: return -1
    d = np.array([np.hypot(*(np.array(l.coords[-1])[:2] - (outlet or shed["outlet"]))) for l in shed["streams"]]); return int(np.argmax(np.where(d <= d.min() + 1, tree(shed["streams"])[3], -1.)))
def put(shed, found, crs, own=None):
    """Write the names into a watershed: names (one for each stream line, "" = none), outlet_names (of the stream at each outlet), stream (what to call the area, "" = not known)
    and official (the USGS name of the stream at the first outlet, "" = none). own = your name for that stream; it takes the place of the official one."""
    N = match(shed["streams"], found, crs); i = last_line(shed); o = N[i] if i >= 0 else ""; own = (own or "").strip()
    if own and i >= 0: N = [own if q == o and o else q for q in N]; N[i] = own
    more = [N[k] if k >= 0 else "" for k in (last_line(shed, q) for q in shed.get("outlets", [])[1:])]; first = own or o or (f"Tributary of {found['into']}" if found.get("into") else ""); q = list(dict.fromkeys(k for k in [first] + more if k))
    shed.update(names=N, official=o, outlet_names=[first] + more, stream=" and ".join([", ".join(q[:-1]), q[-1]] if len(q) > 1 else q)); return shed
def name(shed, crs, file=None, own=None, log=print):
    """Look the names up, or read them from the file where they were kept, and put them on the streams. Without an answer the streams stay without names."""
    f = Path(file) if file else None; found = None
    if f and f.exists():
        try: q = json.loads(f.read_text(encoding="utf-8")); a, c = q["area"], shed["boundary"].bounds; same = np.hypot(*(np.array(q["outlet"]) - shed["outlet"])) < 100 and c[0] >= a[0] - 1 and c[1] >= a[1] - 1 and c[2] <= a[2] + 1 and c[3] <= a[3] + 1; found = q if same else None
        except (ValueError, KeyError, TypeError): pass
    if found is None:
        try: found = lookup(shed, crs, log)
        except (RuntimeError, OSError) as e: log(f"  {e}. The maps show no names."); put(shed, {}, crs, own); shed["no_answer"] = True; return shed
        if f: f.parent.mkdir(parents=True, exist_ok=True); f.write_text(json.dumps(found, ensure_ascii=False), encoding="utf-8")
    put(shed, found, crs, own); shed.pop("no_answer", None); q = sorted({k for k in shed["names"] if k}); log(f"  Streams with a name: {', '.join(q) if q else 'none'}"); return shed
def folder_name(text):
    """A name for the folder of a model."""
    import unicodedata
    t = unicodedata.normalize("NFKD", text or "").encode("ascii", "ignore").decode(); return "_".join("".join(c if c.isalnum() or c == "-" else " " if c != "'" else "" for c in t).split())

# ------------------------------------------------------------------ files and figures
def read_layers(path):
    """(names of the stream lines, name of the watershed) from the GeoPackage of a watershed, or None when it was written without names."""
    from osgeo import gdal
    d = gdal.OpenEx(str(path), gdal.OF_VECTOR); L, B = d.GetLayerByName("streams"), d.GetLayerByName("boundary")
    if L is None or L.GetLayerDefn().GetFieldIndex("name") < 0: return None
    return [f["name"] or "" for f in L], next((f["name"] or "" for f in B), "") if B is not None and B.GetLayerDefn().GetFieldIndex("name") >= 0 else ""
def of_run(run):
    """What the watershed of a run is called, or ""."""
    for f in (Path(run) / "maps/watershed.gpkg", Path(run) / "data/watershed.gpkg"):
        if f.exists():
            try: q = read_layers(f)
            except RuntimeError: q = None
            if q and q[1]: return q[1]
    return ""
def add_to_run(run, log=print):
    """Look up the names for a run that was made without them, and write them into its map layers. Returns True when it has names now."""
    from osgeo import gdal, ogr
    from shapely import wkb
    import vs3dt_watershed as ww
    gdal.UseExceptions(); run = Path(run); f = next((q for q in (run / "maps/watershed.gpkg", run / "data/watershed.gpkg") if q.exists()), None)
    if f is None: return False
    if read_layers(f) is not None: return True
    d = gdal.OpenEx(str(f), gdal.OF_VECTOR); get = lambda n: [(wkb.loads(bytes(q.GetGeometryRef().ExportToWkb())), q["value"]) for q in d.GetLayerByName(n)]; crs = d.GetLayerByName("streams").GetSpatialRef().ExportToWkt(); (edge, area), (out, _) = get("boundary")[0], get("outlet")[0]
    w = dict(boundary=edge, area_km2=area, outlet=(out.x, out.y), outlets=[(q[0].x, q[0].y) for q in get("outlet")], streams=[q[0] for q in get("streams")]); d = None; name(w, crs, run / "data/stream_names.json", log=log)
    if w.get("no_answer"): return False
    t = f.with_name("watershed_new.gpkg"); ww.save_layers(t, w, crs); t.replace(f); return True
def write_on(ax, streams, names, size=8, least=.04):
    """The names on a matplotlib map, once for each stream, along its longest piece."""
    from matplotlib.patheffects import withStroke
    x0, x1 = sorted(ax.get_xlim()); y0, y1 = sorted(ax.get_ylim()); D = {}
    for l, q in zip(streams, names):
        if q: D.setdefault(q, []).append(np.array(l.coords)[:, :2])
    for q, L in D.items():
        inside = [p for p in (l[(l[:, 0] > x0) & (l[:, 0] < x1) & (l[:, 1] > y0) & (l[:, 1] < y1)] for l in L) if len(p) > 1]
        if not inside: continue
        p = max(inside, key=lambda p: np.hypot(*np.diff(p, axis=0).T).sum()); s = np.r_[0, np.cumsum(np.hypot(*np.diff(p, axis=0).T))]
        if s[-1] < least * max(x1 - x0, y1 - y0): continue
        at = lambda k: np.array([np.interp(k * s[-1], s, p[:, 0]), np.interp(k * s[-1], s, p[:, 1])]); a, m, b = at(.3), at(.5), at(.7); t = np.degrees(np.arctan2(b[1] - a[1], b[0] - a[0])); t = (t + 90) % 180 - 90
        ax.text(*m, q, rotation=t, rotation_mode="anchor", transform_rotates_text=True, ha="center", va="bottom", fontsize=size, style="italic", color="#0b3d91", clip_on=True, path_effects=[withStroke(linewidth=2.2, foreground="w")], zorder=6)
