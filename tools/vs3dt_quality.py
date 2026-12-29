"""Water quality of a VS3DT model: dissolved oxygen, nitrate as nitrogen, chloride and BOD (ultimate, carbonaceous).

Settings and the loads of the land for the input, water quality samples from the Water Quality Portal (USGS, EPA and states) or your own file, the places of the
samples in the model, and how well the model follows them. The samples are in data/quality/samples.csv of a run:
date, station, name, lat, lon, kind (stream or well), depth_m, constituent (do, no3, cl, bod), mg_l, below (1 = below the detection limit, half of it is used), source."""
import csv, datetime as dt, io, json, math, os, re
from pathlib import Path
import numpy as np
import vs3dt_tools as v, vs3dt_sources as vs, vs3dt_hydro as hy

KEYS = ("do", "no3", "cl", "bod")
NAMES = dict(do="Dissolved oxygen", no3="Nitrate, as N", cl="Chloride", bod="BOD, ultimate")
BOD5 = 1.46                                                # ultimate / 5-day BOD, for a bottle rate of 0.23 per day
# Starting values, to be calibrated. Rates at 20 degrees C, per day; settling, denitrification in streams: m/day; oxygen demand: g/m2/day of the bed, mg/L/day in soil water
RATES = dict(k_bod_soil=.1, k_bod_water=.2, v_settle=.05, k_denit_soil=.02, v_denit_water=.05, soil_o2=.5, k_air=20., sod=1., kl_min=.5, reaeration=1., k_o2=.5, k_inhibit=.5, carbon_depth=1., carbon_deep=.02, k_litter=.00274, k_mineral=.00274)
DEFAULT = dict(constituents=list(KEYS), rain=dict(do=-1., no3=.25, cl=.5, bod=1.), start=dict(do=5., no3=.5, cl=8., bod=.5), irrigation=dict(do=-1., no3=1., cl=10., bod=1.), effluent=dict(do=6., no3=10., cl=60., bod=10.), uptake_no3=1., uptake_most=30., temperature=15., plant_n=4., residue_n=4., leach_depth=1., rates={}, samples="portal", own_file=None, sod_file=None)
# What the land adds to the top of the soil, kg per hectare and year (nitrogen, chloride, BOD). ASSUMED starting values for each kind of land cover, not measurements: edit them, or calibrate them
_L = {11: (0, 0, 0), 12: (0, 0, 0), 21: (12, 25, 15), 22: (12, 40, 25), 23: (12, 60, 35), 24: (12, 80, 45), 31: (2, 3, 2), 41: (2, 3, 5), 42: (2, 3, 5), 43: (2, 3, 5), 52: (2, 3, 4), 71: (3, 3, 5), 81: (15, 12, 15), 82: (35, 35, 10), 90: (1, 3, 8), 95: (1, 3, 8)}
def _like(code):
    """The NLCD class whose load a class of LANDFIRE gets."""
    if code in _L: return code
    return 82 if 60 <= code < 81 or 81 < code < 90 else 21 if code < 30 else 43 if 100 <= code < 200 else 52 if 200 <= code < 300 else 71
def load_rows(rows):
    """Table of loads for the rows of landcover_classes.csv."""
    return [dict(code=int(r["code"]), name=r["name"], share_percent=r.get("share_percent"), n_kg_ha_a=float(q[0]), cl_kg_ha_a=float(q[1]), bod_kg_ha_a=float(q[2])) for r in rows for q in (_L[_like(int(r["code"]))],)]

def settings(q=None):
    """The defaults with your own values in them."""
    q = dict(q) if isinstance(q, dict) else {}; out = {k: dict(d) if isinstance(d, dict) else list(d) if isinstance(d, list) else d for k, d in DEFAULT.items()}
    for k, x in q.items():
        if isinstance(out.get(k), dict) and isinstance(x, dict): out[k].update(x)
        else: out[k] = x
    bad = set(out["constituents"]) - set(KEYS) or set(out["rates"]) - set(RATES)
    if bad: raise ValueError(f"Water quality does not know {', '.join(sorted(bad))}")
    return out

def shares(codes, values):
    """What part of each cell belongs to each class: values(code) gives the share of a class in every cell."""
    return np.array([np.nan_to_num(np.asarray(values(c), float)).ravel() for c in codes])

def land_maps(rows, part):
    """Loads of the cells, g/m2 and day, from the table and the shares of the classes."""
    k = .1 / 365.25; t = np.array([[r["n_kg_ha_a"], r["cl_kg_ha_a"], r["bod_kg_ha_a"]] for r in rows], float)
    if (t < 0).any(): raise ValueError("A load of the land is below 0")
    return dict(zip(("no3", "cl", "bod"), k * t.T @ part))

def group(q, start=None, files=None, factors=None):
    """The items of the input group &quality. factors = calibration factors."""
    f = lambda k: (factors or {}).get(k, 1.); r = {**RATES, **q["rates"]}; m = dict(k_bod_soil="k_bod", k_bod_water="k_bod", k_denit_soil="k_denit", v_denit_water="k_denit", soil_o2="soil_o2", sod="sod", reaeration="reaeration"); w = lambda d: [float(d.get(k, 0.)) for k in KEYS]; start = start or q["start"]
    return dict(constituents=[k for k in KEYS if k in q["constituents"]], rain_conc=w(q["rain"]), init_conc=w(start), ground_conc=w(start), water_conc=np.array([w(q["irrigation"]), w(q["effluent"])]).T, uptake=[1., float(q["uptake_no3"]), 0., 0.], uptake_max=[1e30, float(q["uptake_most"]), 1e30, 1e30], temperature=float(q["temperature"]), plant_n=float(q["plant_n"]), residue_n=float(q["residue_n"]), leach_depth=float(q["leach_depth"]), **{k: float(x) * f(m[k]) if k in m else float(x) for k, x in r.items()}, **(files or {}))

# ------------------------------------------------------------------ samples
PORTAL = "https://www.waterqualitydata.us/"
ASK = {"Dissolved oxygen (DO)": "do", "Oxygen": "do", "Nitrate": "no3", "Nitrate + Nitrite": "no3", "Inorganic nitrogen (nitrate and nitrite)": "no3", "Inorganic nitrogen (nitrate and nitrite) ***retired***use Nitrate + Nitrite": "no3", "Chloride": "cl", "Biochemical oxygen demand, standard conditions": "bod", "Carbonaceous biochemical oxygen demand, standard conditions": "bod"}
def _mg(value, unit, species, what):
    """A result in mg/L of the constituent, or None if the unit is not one of mass per volume."""
    u = (unit or "").lower().replace(" ", ""); k = 1. if u.startswith(("mg/l", "mgn/l", "ppm")) else .001 if u.startswith(("ug/l", "ppb")) else None
    if k is None: return None
    s = (species or "").lower() + u
    if what == "no3" and "no3" in s: k /= 4.4268          # as nitrate -> as nitrogen
    return float(value) * k
def _kind(t): t = (t or "").lower(); return "well" if "well" in t or "ground" in t else "stream" if any(q in t for q in ("river", "stream", "canal", "ditch", "spring")) else None
def _num(t):
    try: return float(str(t).strip().lstrip("<>= "))
    except ValueError: return None

def portal(edge, crs, start, end, log=print):
    """Samples of the Water Quality Portal in the watershed between two dates."""
    import shapely
    b = vs.to_box(edge.buffer(200).bounds, crs, 4326); d = lambda q: vs.day(q).strftime("%m-%d-%Y"); p = dict(bBox=",".join(f"{q:.5f}" for q in b), startDateLo=d(start), startDateHi=d(end), characteristicName=list(ASK), sampleMedia=["Water"], mimeType="csv", providers=["NWIS", "STORET"])
    read = lambda u, **k: list(csv.DictReader(io.StringIO(vs.get(PORTAL + u, {**p, **k}, kind="text", timeout=170, tries=2)))); out = []; log("Asking the Water Quality Portal for samples; this can take two minutes")
    try:
        for r in read("wqx3/Result/search", dataProfile="narrow"):
            lim = [(_num(r.get(f"DetectionLimit_Measure{q}")), r.get(f"DetectionLimit_MeasureUnit{q}")) for q in "ABC" if _num(r.get(f"DetectionLimit_Measure{q}"))]; out.append((r["Location_Identifier"], r.get("Location_Name"), r.get("Location_Type"), r.get("Location_Latitude"), r.get("Location_Longitude"), r["Activity_StartDate"], r["Result_Characteristic"], r["Result_Measure"], r["Result_MeasureUnit"], r.get("Result_MethodSpeciation"), r.get("Result_ResultDetectionCondition"), max(lim, default=(None, None), key=lambda q: q[0]), r.get("Activity_Media"), r.get("Result_SampleFraction")))
    except (RuntimeError, KeyError, __import__("requests").HTTPError) as e:
        log(f"The new service of the portal gives nothing ({e}). Asking the old one, which has no USGS samples after early 2024"); S = {r["MonitoringLocationIdentifier"]: r for r in read("data/Station/search")}
        for r in read("data/Result/search", dataProfile="narrowResult"): s = S.get(r["MonitoringLocationIdentifier"], {}); out.append((r["MonitoringLocationIdentifier"], s.get("MonitoringLocationName"), s.get("MonitoringLocationTypeName"), s.get("LatitudeMeasure"), s.get("LongitudeMeasure"), r["ActivityStartDate"], r["CharacteristicName"], r["ResultMeasureValue"], r["ResultMeasure/MeasureUnitCode"], r["MethodSpecificationName"], r["ResultDetectionConditionText"], (None, None), "Water", r["ResultSampleFractionText"]))
    rows, seen = [], set()
    for st, name, typ, lat, lon, day, char, val, unit, spec, cond, lim, media, frac in out:
        what, kind, x = ASK.get(char), _kind(typ), _num(val); la, lo = _num(lat), _num(lon)
        if what is None or kind is None or la is None or lo is None or "bed" in (frac or "").lower(): continue
        low = x is None and bool(cond) and "below" in cond.lower() or x is None and "not detected" in (cond or "").lower()
        if low: x, unit = (None, None) if lim[0] is None else (lim[0] / 2, lim[1])
        if x is None: continue
        x = _mg(x, unit, spec, what)
        if x is None or x < 0: continue
        if what == "bod": x *= BOD5
        q = (st, day, what, round(x, 6))
        if q in seen: continue
        seen.add(q); rows.append(dict(date=day, station=st, name=name or st, lat=la, lon=lo, kind=kind, depth_m="", constituent=what, mg_l=round(x, 4), below=int(low), source="Water Quality Portal"))
    if rows:
        xy = np.array(vs.transform([(r["lon"], r["lat"]) for r in rows], 4326, crs)); ok = shapely.contains_xy(edge.buffer(150), xy[:, 0], xy[:, 1]); rows = [r for r, k in zip(rows, ok) if k]
    n = {k: sum(r["constituent"] == k for r in rows) for k in KEYS}; log(f"{len(rows)} results at {len({r['station'] for r in rows})} places in the watershed: " + ", ".join(f"{NAMES[k].lower()} {q}" for k, q in n.items())); return rows

ALIAS = dict(do=("do", "oxygen", "dissolved oxygen", "o2"), no3=("no3", "nitrate", "no3-n", "nitrate as n", "nitrate-n"), cl=("cl", "chloride"), bod=("bod", "bodu", "cbod", "ultimate bod"), bod5=("bod5", "cbod5", "5-day bod"))
def own(path):
    """Your own samples: a CSV with date, station, lat, lon, constituent, mg_l, and if you like name, kind (stream or well), depth_m, below (1 = mg_l is a detection limit; or write <0.02). Nitrate as nitrogen. 'bod5' is changed to ultimate BOD."""
    rows = []; T = vs.read_table(path); need = {"date", "station", "lat", "lon", "constituent", "mg_l"}
    if not T or need - set(T[0]): raise ValueError(f"{Path(path).name} needs the columns {', '.join(sorted(need))}" + (f"; it lacks {', '.join(sorted(need - set(T[0])))}" if T else ""))
    for n, r in enumerate(T, 2):
        c = str(r["constituent"]).strip().lower(); k = next((a for a, q in ALIAS.items() if c in q), None); x = _num(r["mg_l"])
        if k is None: continue                             # other constituents may be in the file
        if x is None or _num(r["lat"]) is None or _num(r["lon"]) is None: raise ValueError(f"{Path(path).name}, line {n}: lat, lon and mg_l must be numbers")
        try: day = str(vs.day(str(r["date"])[:10]))
        except ValueError: raise ValueError(f"{Path(path).name}, line {n}: write the date as 2025-04-30") from None
        low = str(r.get("below", "")).strip() in ("1", "yes", "true", "<") or str(r["mg_l"]).strip().startswith("<"); rows.append(dict(date=day, station=str(r["station"]), name=str(r.get("name") or r["station"]), lat=float(r["lat"]), lon=float(r["lon"]), kind="well" if "well" in str(r.get("kind", "")).lower() else "stream", depth_m=r.get("depth_m", ""), constituent="bod" if k == "bod5" else k, mg_l=round(x * (BOD5 if k == "bod5" else 1) * (.5 if low else 1), 4), below=int(low), source=Path(path).name))
    if not rows: raise ValueError(f"{Path(path).name} holds none of dissolved oxygen, nitrate, chloride and BOD"); 
    return rows

def samples(q, edge, crs, start, end, folder, log=print):
    """The samples of a run, read once and kept in data/quality/samples.csv. Delete that file to read them again."""
    f = Path(folder) / "samples.csv"; k = Path(folder) / "samples.json"; key = [str(start), str(end), q.get("samples"), q.get("own_file"), [round(b) for b in edge.bounds]]
    if f.exists() and k.exists() and json.loads(k.read_text()) == key: return vs.read_table(f)
    rows = []
    if q.get("own_file"): rows += own(q["own_file"]); log(f"{len(rows)} results from {Path(q['own_file']).name}")
    if q.get("samples") == "portal": rows += portal(edge, crs, start, end, log)
    Path(folder).mkdir(parents=True, exist_ok=True)
    if rows: vs.write_table(f, rows); k.write_text(json.dumps(key))
    return rows

def start_values(q, rows):
    """Concentrations of the groundwater at the start: the medians of the wells where there are at least three results, or else the settings."""
    s = dict(q["start"]); used = []
    for k in KEYS:
        a = [float(r["mg_l"]) for r in rows if r["kind"] == "well" and r["constituent"] == k]
        if len(a) >= 3: s[k] = float(np.median(a)); used.append(k)
    return s, used

def place(rows, crs, column, stream, x, y, inside, dz, lines, area, near=300., log=print):
    """The cell of each station. Streams: the point moves to the nearest stream of the map, at most `near` metres away, and takes the stream cell there, layer 1. Wells: the layer at their depth, or at 5 m."""
    x, y, stream, inside = (np.asarray(a).ravel() for a in (x, y, stream, inside)); area = np.asarray(area).ravel(); P, z = {}, np.cumsum(dz)
    for r in rows:
        if r["station"] in P: continue
        u = vs.transform([(float(r["lon"]), float(r["lat"]))], 4326, crs)[0]; d = _num(r.get("depth_m")); c, layer = -1, 0
        if r["kind"] == "stream":
            k = np.flatnonzero((stream > 0) & (inside > 0))
            q = hy.snap(lines, float(u[0]), float(u[1]), near) if len(k) else None
            if q is not None:
                c = int(column(float(q[0]), float(q[1])))
                if c < 0 or not (stream[c] > 0 and inside[c] > 0): h = np.hypot(x[k] - q[0], y[k] - q[1]); m = int(h.argmin()); c = int(k[m]) if h[m] <= 1.5 * np.sqrt(area[k[m]]) else -1
        else:
            c = int(column(float(u[0]), float(u[1]))); c = c if c >= 0 and inside[c] > 0 else -1; layer = int(np.searchsorted(z, 5. if d is None else d))
            if layer >= len(z): log(f"  {r['station']}: the well is deeper than the model"); c = -1
        P[r["station"]] = None if c < 0 else dict(station=r["station"], name=r["name"], kind=r["kind"], cell=c, layer=layer, lonlat=[float(r["lon"]), float(r["lat"])])
    out = [q for q in P.values() if q]; len(P) > len(out) and log(f"  {len(P) - len(out)} of {len(P)} places are not on a stream or in the ground of the model, and are left out"); return out

def bed_rows(path):
    """Oxygen demand of the stream bed at places: a CSV with lat, lon and sod (g/m2 and day at 20 degrees C), and if you like station."""
    T = vs.read_table(path); need = {"lat", "lon", "sod"}
    if not T or need - set(T[0]): raise ValueError(f"{Path(path).name} needs the columns lat, lon and sod")
    out = []
    for n, r in enumerate(T, 2):
        x = [_num(r[k]) for k in ("lat", "lon", "sod")]
        if None in x or x[2] < 0: raise ValueError(f"{Path(path).name}, line {n}: lat, lon and sod must be numbers, and sod not below 0")
        out.append(dict(station=f"{r.get('station') or 'place'} (line {n})", name="", kind="stream", lat=x[0], lon=x[1], sod=x[2]))
    return out
def bed_map(cells, values, down, stream, default):
    """The demand of every stream cell. A cell takes the value of the first place downstream of it; below the last place, that of the nearest place upstream;
    a branch without a place takes that of the stream it joins. Streams that meet none of them, and the land, get `default`. down = the next stream cell, or -1."""
    down, on = np.asarray(down).ravel(), np.asarray(stream).ravel() > 0; own = dict(zip((int(c) for c in cells), (float(x) for x in values))); known = {}
    def walk(c, stop):
        seen = []
        while c >= 0 and on[c] and c not in stop and len(seen) <= len(down): seen.append(c); c = int(down[c])
        return seen, c
    best = {}
    for c, x in own.items():                               # down from each place to the next one, or to the outlet
        s, end = walk(int(down[c]), own)
        if end < 0 or not on[end]:
            for k, q in enumerate(s):
                if q not in best or k < best[q][0]: best[q] = (k, x)
    known = {**{c: x for c, (_, x) in best.items()}, **own}
    for c in np.flatnonzero(on):
        s, end = walk(int(c), known); x = known.get(end, float(default)); known.update((q, x) for q in s)
    a = np.full(len(down), float(default)); k = np.fromiter(known, int, len(known)); a[k] = [known[q] for q in k]; return a

# ------------------------------------------------------------------ the model beside the samples
def stations(run):
    f = Path(run) / "wq_stations.json"; return json.loads(f.read_text(encoding="utf-8")) if f.exists() else dict(places=[], start=None)
def series(run, places, model="model"):
    """Daily mean concentration at each station: {station: {constituent: [day]}}."""
    Q = v.read_csv(Path(run) / f"{model}_quality.csv"); t = Q["time"]; h = np.diff(np.r_[t[0], t]); h[0] = h[1] if len(h) > 1 else 1.; ok = t > 1e-9; h = h[ok]; h[0] = min(h[0], t[ok][0]); out = {}
    for p in places: out[p["station"]] = {k: v.daily(t[ok], Q[c][ok], h)[1] for k in KEYS for c in [f"{k}_{p['i']}_{p['j']}_{p['layer'] + 1}"] if c in Q}
    return out
def pairs(run, rows=None, places=None, src=None):
    """Each sample beside the daily mean of the model. src = the run that holds the samples, for a trial in another folder."""
    src = Path(src or run); s = stations(src); places = places or s["places"]; rows = rows or vs.read_table(src / "data/quality/samples.csv"); d0 = vs.day(s["start"]); S = series(run, places); out = []
    for r in rows:
        m = S.get(str(r["station"]), {}).get(r["constituent"]); n = (vs.day(str(r["date"])) - d0).days
        if m is not None and 0 <= n < len(m): out.append(dict(date=str(r["date"]), station=str(r["station"]), kind=r["kind"], constituent=r["constituent"], sample=float(r["mg_l"]), below=int(r["below"] or 0), model=float(m[n])))
    return out
def fit(P, years=None):
    """For each constituent: number, means, typical error (root mean square), and that error over the spread of the samples (or a fifth of their mean, if that is larger).
    A sample below its detection limit holds half of the limit: the model has no error while it is below the limit too, and else its distance from the limit."""
    out = {}
    for k in KEYS:
        q = [p for p in P if p["constituent"] == k and (years is None or years[0] <= int(p["date"][:4]) <= years[1])]
        if len(q) < 3: continue
        s, m = np.array([p["sample"] for p in q]), np.array([p["model"] for p in q]); low = np.array([bool(p.get("below")) for p in q]); e = float(np.sqrt(np.mean(np.where(low, np.maximum(m - 2 * s, 0), m - s) ** 2))); size = max(float(s.std()), .2 * float(s.mean()), 1e-3); out[k] = dict(n=len(q), below=int(low.sum()), sample=float(s.mean()), model=float(m.mean()), error=e, relative=e / size)
    return out
def score(P, years=None):
    """1 = every sample is met; 0 = the typical error is as large as the spread of the samples. The constituents count the same. An error larger than the spread
    counts by its logarithm, so that one bad constituent does not drown the others, and still gains when it gets better. None without samples."""
    f = fit(P, years); return None if not f else 1 - float(np.mean([r if r <= 1 else 1 + np.log(r) for r in (q["relative"] for q in f.values())]))

BLUE, RED, GREY = "#1b6ca8", "#d1495b", "#6b6b6b"
def plot(run, P=None, most=3, src=None):
    """Concentrations at the stations with most samples, and all samples against the model."""
    import matplotlib.pyplot as plt
    src = Path(src or run); s = stations(src); P = pairs(run, src=src) if P is None else P; S = series(run, s["places"]); d0 = vs.day(s["start"]); keys = [k for k in KEYS if any(p["constituent"] == k for p in P)]; names = {p["station"]: p["name"] for p in s["places"]}
    if not keys: return None
    most = min(most, max(len({p['station'] for p in P if p['constituent'] == k}) for k in keys)); f, ax = plt.subplots(len(keys), most + 1, figsize=(4 * (most + 1), 2.5 * len(keys)), layout="constrained", squeeze=False)
    for a, k in zip(ax, keys):
        q = [p for p in P if p["constituent"] == k]; n = {t: sum(p["station"] == t for p in q) for t in {p["station"] for p in q}}; top = sorted(n, key=lambda t: (-n[t], t))[:most]
        for b, t in zip(a, top):
            m = S[t][k]; b.plot([d0 + dt.timedelta(i) for i in range(len(m))], m, color=BLUE, lw=1.1, label="VS3DT"); u = [p for p in q if p["station"] == t]; [b.plot([vs.day(p["date"]) for p in w], [p["sample"] * (1 + z) for p in w], "v" if z else "o", color=RED, mfc="none" if z else RED, ms=4, label="Below this detection limit" if z else "Samples") for z in (0, 1) for w in [[p for p in u if bool(p["below"]) == bool(z)]] if w]; b.set_title(names.get(t, t)[:42], fontsize=8, loc="left"); b.set_ylabel(NAMES[k] + ", mg/L", fontsize=8); b.set_ylim(0, 1.15 * max(max(p["sample"] * (2 if p["below"] else 1) for p in u), float(np.quantile(m, .98)), 1e-3)); b.tick_params(labelsize=7); b.xaxis.set_major_locator(__import__("matplotlib.dates").dates.AutoDateLocator(maxticks=5)); b.xaxis.set_major_formatter(__import__("matplotlib.dates").dates.ConciseDateFormatter(b.xaxis.get_major_locator()))
        [b.axis("off") for b in a[len(top):most]]; b = a[most]; x, y = [p["sample"] for p in q], [p["model"] for p in q]; e = max(max(x), float(np.quantile(y, .95)), 1e-3) * 1.05; b.plot([0, e], [0, e], color="0.6", lw=.8); b.plot(x, y, "o", color=GREY, ms=3, alpha=.7); b.set(xlim=(0, e), ylim=(0, e)); b.set_xlabel("Sample, mg/L", fontsize=8); b.set_ylabel("VS3DT, mg/L", fontsize=8); b.tick_params(labelsize=7); r = fit(P).get(k); b.set_title(f"All places: {len(q)} samples" + (f", typical error {r['error']:.2g}" if r else ""), fontsize=8, loc="left")
    hs = {t: h for a in ax[:, 0] for h, t in zip(*a.get_legend_handles_labels())}; ax[0, 0].legend(hs.values(), hs.keys(), frameon=False, fontsize=7); return f
def report(run, log=print):
    """quality_compare.csv and the figure of a finished run; returns (fit, figure)."""
    P = pairs(run)
    if not P: log("No sample lies in the days and at the places of this run"); return {}, None
    vs.write_table(Path(run) / "quality_compare.csv", [dict(p, model=round(p["model"], 4)) for p in P]); F = fit(P)
    for k, q in F.items(): log(f"{NAMES[k]:18s} {q['n']:4d} samples, mean {q['sample']:.3g} mg/L, model {q['model']:.3g}, typical error {q['error']:.3g} mg/L" + (f"; {q['below']} samples are below their detection limit" if q["below"] else ""))
    return F, plot(run, P)
def budget(run, model="model"):
    """What came in, left and changed since the first day, kg: {constituent: {path: kg}}."""
    B = v.read_csv(Path(run) / f"{model}_quality_balance.csv"); i = int(np.flatnonzero(B["time"] <= 1e-9)[-1]) if (B["time"] <= 1e-9).any() else None; g = lambda k: float(B[k][-1] - (B[k][i] if i is not None else 0.)) / 1000; out = {}
    for k in KEYS:
        q = {c[len(k) + 1:]: g(c) for c in B if c.startswith(k + "_") and not c.endswith("percent")}
        if q: out[k] = q
    out["error_percent"] = max(abs(float(B[c][-1])) for c in B if c.endswith("percent")); out["harvested_n"], out["plant_n"], out["residue_n"] = (g(c) for c in ("harvested_n", "plant_n", "residue_n")); return out

# ------------------------------------------------------------------ maps
RAMP = dict(do=("Viridis", False), no3=("YlOrRd", False), cl=("Purples", False), bod=("YlOrBr", False))
MAP_NAMES = {f"{k}_{w}": (f"{NAMES[k]}, {t}, mg/L", *RAMP[k], 0.) for k in KEYS for w, t in (("top", "top layer and streams"), ("water_table", "at the water table"))}
def maps(R, n):
    """Concentrations of one output for the maps: in the top layer, which holds the water of the streams too, and in the first saturated layer."""
    out = {}; h = R.get("HEAD", n); w = np.argmax(np.nan_to_num(h, nan=-1.) >= 0, axis=0); wet = (np.nan_to_num(h, nan=-1.) >= 0).any(axis=0)
    for k in KEYS:
        if k.upper() in R.data[n]: c = np.maximum(R.get(k.upper(), n), 0); out[f"{k}_top"] = c[0]; out[f"{k}_water_table"] = np.where(wet, np.take_along_axis(c, w[None], 0)[0], np.nan)
    return out
