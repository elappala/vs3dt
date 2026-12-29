"""Cross-sections of the streams as trapezoids: from measurements of the USGS, from your own table of surveyed or reported sections, and elsewhere from
the area that drains to the place. A section is bed width b, side slope z (horizontal to 1 vertical) and depth d of the bed below the banks, in metres."""
import json, math
from pathlib import Path
import numpy as np
import vs3dt_sources as vs
API = "https://api.waterdata.usgs.gov/ogcapi/v0/collections/channel-measurements/items"; FT = .3048; Z_MAX = 10.; REACH = 2.      # a section holds on its stream while the drained area is within this factor

def area(b, z, y): return (b + z * y) * y
def estimate(drained, width=(1.29, .6), depth=(.13, .4), side=2.):
    """Trapezoid of a stream by its drained area, km2. The two pairs give the width at the banks and the depth (QSWAT+). Where the sides would meet, the bed takes half of the width, as in SWAT."""
    a = np.maximum(np.asarray(drained, float), 1e-3); w, d = width[0] * a ** width[1], depth[0] * a ** depth[1]; b = w - 2 * side * d; b = np.where(b < .5 * w, .5 * w, b); return b, (w - b) / (2 * d), d
def fit_section(offset, elev):
    """Trapezoid of a surveyed section: the depth up to the lower bank, the same area there, and side slopes that follow the width at every level."""
    x, y = np.asarray(offset, float), np.asarray(elev, float); o = np.argsort(x, kind="stable"); x, y = x[o], y[o]; k = int(np.argmin(y))
    if len(x) < 3 or k in (0, len(x) - 1): raise ValueError("needs at least three points, with the lowest one between the banks")
    top = min(y[:k].max(), y[k + 1:].max()); d = float(top - y[k])
    if d < .05: raise ValueError("is less than 5 cm deep")
    l, r = int(np.flatnonzero(y[:k] >= top)[-1]), k + 1 + int(np.flatnonzero(y[k + 1:] >= top)[0]); xs = np.interp(np.linspace(0, 1, 2001), [0, 1], [x[l], x[r]]); g = np.interp(xs, x[l:r + 1], y[l:r + 1]) if (np.diff(x[l:r + 1]) > 0).all() else np.interp(xs, x[l:r + 1] + np.arange(r + 1 - l) * 1e-9, y[l:r + 1])
    h = y[k] + d * np.linspace(.05, 1, 20); dx = xs[1] - xs[0]; A = np.array([np.maximum(q - g, 0).sum() * dx for q in h]); Y = h - y[k]; T = np.array([(g < q).sum() * dx for q in h]); full = float(A[-1])
    M = np.r_[np.c_[np.ones(20), 2 * Y], ]; b, z = np.linalg.lstsq(M, T, rcond=None)[0]; z = float(np.clip(z, 0, Z_MAX)); b = full / d - z * d          # the area at the banks is kept
    if b < .1 * full / d: b = .1 * full / d; z = (full / d - b) / d
    return dict(bottom_width_m=round(float(b), 3), side_slope=round(float(z), 3), depth_m=round(d, 3), top_width_m=round(float(b + 2 * z * d), 3), surveyed_width_m=round(float(T[-1]), 3))
def fit_measured(width, area_):
    """Trapezoid from widths and areas of the water at discharge measurements: width**2 = b**2 + 4 z area. Medians, so that a few odd measurements do not matter.
    Returns b, z, and the depth that nine of ten measurements stay below; None if the measurements do not show a shape."""
    w, a = np.asarray(width, float), np.asarray(area_, float); ok = np.isfinite(w) & np.isfinite(a) & (w > 0) & (a > 0); w, a = w[ok], a[ok]
    if len(w): k = (w < 2 * np.median(w)) & (w > .3 * np.median(w)); w, a = w[k], a[k]         # floods over the banks, and ends of a dry stream
    if len(w) < 5: return None
    i, j = np.triu_indices(len(w), 1); far = np.abs(a[i] - a[j]) > .1 * np.median(a); s = np.median((w[i] ** 2 - w[j] ** 2)[far] / (a[i] - a[j])[far]) if far.any() else 0.; z = float(np.clip(s / 4, 0, Z_MAX)); b2 = float(np.median(w ** 2 - 4 * z * a))
    if b2 < (.1 * np.median(w)) ** 2: b2 = float((.1 * np.median(w)) ** 2); z = float(np.clip(np.median((w ** 2 - b2) / (4 * a)), 0, Z_MAX))
    b = math.sqrt(b2); y = 2 * a / (b + np.sqrt(b * b + 4 * z * a)); fit = b + 2 * z * y; return b, z, float(np.percentile(y, 90)), len(w), float(np.sqrt(np.mean((fit / w - 1) ** 2)))

def measured(shed, crs, width=(1.29, .6), depth=(.13, .4), log=print):
    """Channel sections at the USGS stations on the streams of a watershed, from the discharge measurements made there."""
    B = shed["boundary"].buffer(300).bounds; q = vs.to_box(B, crs, 4326); R = []; url, p = API, dict(f="json", limit=10000, bbox=",".join(f"{v:.5f}" for v in q), skipGeometry="true", properties="monitoring_location_id,field_visit_id,time,channel_width,channel_width_unit,channel_area,channel_area_unit,channel_location_distance,channel_location_distance_unit")
    while url: r = vs.get(url, p, timeout=120); R += [f["properties"] for f in r["features"]]; url, p = next((l["href"] for l in r.get("links", []) if l.get("rel") == "next"), None) if r["features"] else None, None
    def si(v, u, f): return float(v) * (f if (u or "").startswith("ft") else 1.) if v not in (None, "") else np.nan
    S = {}
    for r in R:
        d = si(r.get("channel_location_distance"), r.get("channel_location_distance_unit"), FT)
        if d > 150: continue                               # measured somewhere else on the stream
        S.setdefault(r["monitoring_location_id"], {}).setdefault(r["field_visit_id"], []).append((r["time"] or "", si(r.get("channel_width"), r.get("channel_width_unit"), FT), si(r.get("channel_area"), r.get("channel_area_unit"), FT ** 2)))
    if not S: return []
    L = vs.gauge_sites([k.split("-", 1)[1] for k in S if k.startswith("USGS-")]); out = []
    for s in L:
        g = vs.gauge_place(shed, crs, s); V = [v[0] for v in S["USGS-" + g["site"]].values() if len(v) == 1]; new = [v for v in V if v[0] >= "2000"]; V = new if len(new) >= 10 else V       # a visit with several channels was a flood over the banks
        if not g["use"]: continue
        f = fit_measured([v[1] for v in V], [v[2] for v in V])
        if f is None: log(f"  USGS {g['site']}: too few measurements of width and area"); continue
        b, z, y, n, e = f; est = depth[0] * g["model_km2"] ** depth[1]; out.append(dict(use=1, name=f"USGS {g['site']}", x=round(g["x"], 1), y=round(g["y"], 1), drained_km2=round(g["model_km2"], 2), bottom_width_m=round(b, 2), side_slope=round(z, 2), depth_m=round(max(y, est), 2), source=f"{n} USGS discharge measurements", misfit_percent=round(100 * e, 1), bank_from="measured water depths" if y >= est else "estimated"))
    return out

def own(path, crs, log=print):
    """Your own table (CSV, metres). Place: x, y in the coordinates of the model, or lon, lat. Either one row per section with bottom_width_m (or top_width_m), side_slope and
    depth_m, or one row per surveyed point with section, offset_m and elev_m. Optional: name, source, drained_km2."""
    R = vs.read_table(path); low = [{k.strip().lower(): v for k, v in r.items() if k} for r in R]; num = lambda r, *k: next((float(r[q]) for q in k if r.get(q) not in (None, "")), None); out = []
    if not low: raise ValueError(f"{Path(path).name} is empty")
    def place(r):
        x, y = num(r, "x"), num(r, "y")
        if x is None or y is None:
            a, b = num(r, "lon", "longitude"), num(r, "lat", "latitude")
            if a is None or b is None: raise ValueError("has no place. It needs x and y, or lon and lat")
            x, y = vs.transform([(a, b)], 4326, crs)[0][:2]
        return dict(x=round(float(x), 1), y=round(float(y), 1), **({"drained_km2": num(r, "drained_km2")} if num(r, "drained_km2") else {}))
    if "offset_m" in low[0]:
        G = {}
        for r in low: G.setdefault(str(r.get("section") or r.get("name")), []).append(r)
        for n, g in G.items():
            try: out.append(dict(use=1, name=n, **place(g[0]), **fit_section([float(r["offset_m"]) for r in g], [float(r["elev_m"] if "elev_m" in r else r["elevation_m"]) for r in g]), source=str(g[0].get("source") or "surveyed section")))
            except (ValueError, KeyError) as e:
                log(f"  Section {n} is left out: it {e}" if isinstance(e, ValueError) else f"  Section {n} is left out: column {e} is missing")
        if not out: raise ValueError(f"{Path(path).name} has no section that can be used. Each needs a place (x and y, or lon and lat) and points across the stream (offset_m, elev_m)")
        return out
    for i, r in enumerate(low):
        z, d, b, w = num(r, "side_slope"), num(r, "depth_m"), num(r, "bottom_width_m"), num(r, "top_width_m"); n = str(r.get("name") or r.get("section") or f"section {i + 1}")
        if d is None or d <= 0 or (b is None and w is None): raise ValueError(f"{Path(path).name}: {n} needs depth_m, and bottom_width_m or top_width_m")
        if z is None: z = max(0., (w - b) / (2 * d)) if b is not None and w is not None else 2.
        if b is None: b = max(w - 2 * z * d, .5 * w); z = (w - b) / (2 * d)
        if b <= 0 or z < 0: raise ValueError(f"{Path(path).name}: {n} needs a bed width above 0 and a side slope of 0 or more")
        try: spot = place(r)
        except ValueError as e: log(f"  Section {n} is left out: it {e}"); continue
        out.append(dict(use=1 if r.get("use") in (None, "") else int(bool(r["use"])), name=n, **spot, bottom_width_m=b, side_slope=round(z, 3), depth_m=d, source=str(r.get("source") or "your table")))
    if not out: raise ValueError(f"{Path(path).name}: no section has a place. Each needs x and y, or lon and lat")
    return out

def collect(folder, shed, crs, usgs=True, file=None, width=(1.29, .6), depth=(.13, .4), log=print):
    """All known sections, in data/channels/sections.csv. That table is read again when nothing else has changed, so you can edit it; use = 0 leaves a section out."""
    D = Path(folder); D.mkdir(parents=True, exist_ok=True); f, k = D / "sections.csv", D / "key.json"; F = Path(file) if file else None; key = json.dumps([1, [round(v, 1) for v in shed["boundary"].bounds], round(float(shed["area_km2"]), 3), bool(usgs), [F.name, F.stat().st_size, F.stat().st_mtime_ns] if F else None])
    if k.exists() and k.read_text() == key: return vs.read_table(f) if f.exists() else []
    R = own(F, crs, log) if F else []; ok = True
    if usgs:
        try: R += measured(shed, crs, width, depth, log)
        except (RuntimeError, OSError) as e: ok = False; log(f"No channel measurements of the USGS: {e}")
    f.unlink(missing_ok=True); k.unlink(missing_ok=True)
    if R: vs.write_table(f, [{**{q: "" for q in ("use", "name", "x", "y", "drained_km2", "bottom_width_m", "side_slope", "depth_m", "source")}, **r} for r in R])
    if ok: k.write_text(key)                               # after a failure the next run asks again
    return R

def assign(rows, x, y, stream, drained, down, within, width=(1.29, .6), depth=(.13, .4), side=2.):
    """Bed width, side slope and bank height of every column. A section holds along its own stream, up and down, while the drained area is within a factor of REACH, and changes
    with the drained area like the estimate; between two sections both count, the nearer one more. Everywhere else the estimate stands.
    Returns b, z, d, the kind of each column (0 = estimate, 1 = from sections), and the sections with their columns."""
    n = len(x); st = np.asarray(stream, bool).ravel(); A = np.maximum(np.asarray(drained, float).ravel(), 1e-3); down = np.asarray(down).ravel(); b, z, d = (np.where(st, q, 0.) for q in estimate(A, width, depth, side)); kind = np.zeros(n, int); w = np.flatnonzero(st); put = []; at = {}
    for r in rows:
        if r.get("use") in (0, "0") or not len(w): continue
        far = np.hypot(x[w] - float(r["x"]), y[w] - float(r["y"])); ok = far <= within
        if not ok.any(): continue
        a = r.get("drained_km2"); s = np.abs(np.log(A[w] / float(a))) + far / within * .1 if a not in (None, "") else far; c = int(w[np.argmin(np.where(ok, s, np.inf))]); put.append(dict(r, cell=c, model_km2=float(A[c]))); at.setdefault(c, []).append(r)
    if not at: return b, z, d, kind, put
    V = {c: [float(np.exp(np.mean([math.log(max(float(r[k]), 1e-3)) for r in q]))) for k in ("bottom_width_m", "depth_m")] + [float(np.mean([float(r["side_slope"]) for r in q]))] for c, q in at.items()}; near = {}
    for c in V:                                            # down the stream
        k, s = c, 0
        while True:
            near.setdefault(int(k), {}); near[int(k)][c] = s; q = int(down[k]); s += 1
            if q < 0 or q == k or not st[q] or A[q] > REACH * A[c] or q in V or s > n: break
            k = q
    for k in w:                                            # up the stream: the first section below this column
        q, s = int(k), 0
        while q not in V:
            r = int(down[q]); s += 1
            if r < 0 or r == q or not st[r] or A[r] > REACH * A[k] or s > n: q = -1; break
            q = r
        if q >= 0 and A[q] <= REACH * A[k]: near.setdefault(int(k), {})[q] = s
    for k, S in near.items():
        if k in V: S = {k: 0}
        m = np.array([1 / max(s, .01) for s in S.values()]); m /= m.sum(); f = [A[k] / A[c] for c in S]; b[k] = math.exp(sum(p * math.log(V[c][0] * g ** width[1]) for p, c, g in zip(m, S, f))); d[k] = math.exp(sum(p * math.log(V[c][1] * g ** depth[1]) for p, c, g in zip(m, S, f))); z[k] = sum(p * V[c][2] for p, c in zip(m, S)); kind[k] = 1
    return b, z, d, kind, put
