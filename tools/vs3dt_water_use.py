"""Water that people bring to a watershed or take from it: irrigation, treated wastewater spread on land, and treatment plants that discharge into streams.

Which reports are used depends on the state that the watershed lies in (STATES). Where a state has no reader here, irrigation comes from the USGS (monthly means of
2011-2020 for every small watershed, HUC12). Discharges come from the monthly reports to the EPA (NPDES), in every state.
Everything lands in three tables in data/water_use, which can be edited or replaced by your own: irrigation.csv, land_application.csv, discharges.csv."""
import csv, datetime as dt, json, re
from pathlib import Path
import numpy as np
import vs3dt_sources as vs
from vs3dt_sources import get, day, to_box, transform, pool, write_table, read_table

HERE = Path(__file__).resolve().parent / "water_use"
MGAL, MGD, ACRE_FOOT = 3785.411784, 3785.411784, 1233.48184          # m3 in a million gallons, m3/day in a million gallons per day, m3 in an acre-foot
ECHO, WBD = "https://echodata.epa.gov/echo/", "https://hydro.nationalmap.gov/arcgis/rest/services/wbd/MapServer/6/query"
COUNTY = "https://tigerweb.geo.census.gov/arcgis/rest/services/TIGERweb/State_County/MapServer/1/query"
IRR = ("place", "year", "month", "m3", "source", "basis", "report")

# ---------------------------------------------------------------- places
def _polygons(url, boundary, crs, fields, where="1=1"):
    from shapely.geometry import Polygon
    b = to_box(boundary.bounds, crs, 4326); r = get(url, dict(geometry=",".join(f"{v:.5f}" for v in b), geometryType="esriGeometryEnvelope", inSR=4326, outSR=4326, outFields=",".join(fields), where=where, returnGeometry="true", maxAllowableOffset=.0003, f="json"), timeout=120); out = []
    for f in r.get("features", []):
        g = None
        for q in f["geometry"]["rings"]: p = Polygon(transform(q, 4326, crs)).buffer(0); g = p if g is None else g.symmetric_difference(p)      # a ring inside another one is a hole
        if g is not None and g.intersection(boundary).area > 1e4: out.append((*(str({k.lower(): v for k, v in f["attributes"].items()}[k.lower()]) for k in fields), g))
    return out
def counties(boundary, crs):
    """[(FIPS code, name, polygon), ...] of the counties that the watershed touches. The first two digits of the code are the state."""
    return _polygons(COUNTY, boundary, crs, ("GEOID", "BASENAME"))

def cropland(places, boundary, crs, year):
    """Cropland (National Land Cover class 82), km2, of each place (code, name, polygon), and the part in the watershed: {code: (all, inside)}."""
    import shapely
    gdal = vs._gdal()[0]
    def one(p):
        b = to_box(p[2].bounds, crs, 5070); w, h = (max(4, int((b[i + 2] - b[i]) / 60)) for i in (0, 1)); name = f"/vsimem/crop{p[0]}.tif"
        q = get("https://dmsdata.cr.usgs.gov/geoserver/mrlc_Land-Cover-Native_conus_year_data/wcs", dict(service="WCS", version="1.0.0", request="GetCoverage", coverage="Land-Cover-Native_conus_year_data", crs="EPSG:5070", bbox=",".join(f"{v:.0f}" for v in b), width=w, height=h, format="GeoTIFF", time=f"{min(2025, max(1985, int(year)))}-01-01T00:00:00.000Z"), kind="bytes", timeout=120)
        if q[:2] not in (b"II", b"MM"): raise RuntimeError("The land cover service answers with an error")
        gdal.FileFromMemBuffer(name, q); d = gdal.Open(name); G, a = d.GetGeoTransform(), d.ReadAsArray(); d = None; gdal.Unlink(name); j, i = np.nonzero(a == 82)
        if not len(i): return p[0], (0., 0.)
        xy = np.array(transform(np.c_[G[0] + (i + .5) * G[1], G[3] + (j + .5) * G[5]], 5070, crs)); k = shapely.contains_xy(p[2], xy[:, 0], xy[:, 1]); m = k & shapely.contains_xy(boundary, xy[:, 0], xy[:, 1]); s = abs(G[1] * G[5]) / 1e6; return p[0], (float(k.sum() * s), float(m.sum() * s))
    with pool(3) as ex: return dict(ex.map(one, places))

# ---------------------------------------------------------------- irrigation, by state. A reader returns (rows, codes of the places that it covers)
# rows: place = county code, HUC12 or "lon lat"; year = "" for every year without its own; m3 in that month for the whole place; basis = "reported" or "estimate"
def _south_carolina(C, boundary, crs, a, b, log):
    """Annual Water Use Report of the Department of Environmental Services: use of each month by county, wells and surface water."""
    T, out = read_table(HERE / "sc_2023_irrigation.csv"), []
    for f, n, _ in C:
        for r in T:
            if r["county"] == n: out.append(dict(place=f, year="", month=int(r["month"]), m3=round(float(r["million_gallons"]) * MGAL, 1), source="wells" if r["source"] == "GW" else "surface water", basis="reported", report=f"SC DES, 2023 Annual Water Use Report, {n} County; used for every year"))
    return out, [f for f, *_ in C]                                   # a county that is not in the table reported none

def _north_carolina(C, boundary, crs, a, b, log):
    """Farms that take a million gallons a day or more report each month (Water Withdrawal and Transfer Registration). The rest: the USGS estimate."""
    import requests
    U, s = "https://www.ncwater.org/WUDC/app/WWATR/report", requests.Session(); s.headers["User-Agent"] = "VS3DT"; s.get(U, timeout=60); ids, out = {}, []; hucs = [q[1].lower() for q in _polygons(WBD.replace("/6/", "/5/"), boundary, crs, ("huc10", "name"))]
    for f, n, _ in C:
        for y in range(a.year, min(b.year, dt.date.today().year - 1) + 1):
            t = s.post(U, data=dict(year=y, county=n, basin="", type="Agricultural", status=""), timeout=60).text
            for m in re.finditer(r"report/view/([^/\"]+)/\d+", t): ids.setdefault(m[1], (f, n))
    mo = "Jan Feb Mar Apr May Jun Jul Aug Sep Oct Nov Dec".split()
    for i, (f, n) in ids.items():
        A = {}
        for y in range(min(a.year, b.year - 4), b.year + 1):
            r = s.get(f"{U}/view/{i}/{y}", timeout=60)
            if r.status_code != 200: continue
            t = [x.strip() for x in re.sub("<[^>]*>", "\n", r.text).split("\n") if x.strip()]; k = [next((j for j, x in enumerate(t) if x.startswith(q)), None) for q in ("2-A.", "2-B.", "Section 3")]
            if None in k: continue
            v, wells, q = {}, {x for x in t[k[1]:k[2]]} & {"Well", "Stream", "River", "Pond", "Lake"}, t[k[0]:k[1]]
            for j, x in enumerate(q[:-2]):
                if x in mo:
                    try: v[mo.index(x) + 1] = float(q[j + 1]) * float(q[j + 2]) * MGAL
                    except ValueError: pass
            after = lambda key: t[t.index(key) + 1] if key in t else ""
            if len(v) == 12 and wells: A[y] = (v, "wells" if wells <= {"Well"} else "surface water" if "Well" not in wells else "wells and streams", after("Facility Name:"), after("Sub-Basin:"))
        if not A: continue
        name, basin = next(iter(A.values()))[2:]; stem = re.sub(r" (creek|river|swamp|\().*", "", basin.lower()); inside = any(stem and (stem in h or h.replace(" creek", "") in stem) for h in hucs)
        if not inside: log(f"  {name} ({n} County) lies in the basin of {basin}, outside the watershed"); continue
        for y, (v, w, *_) in A.items():
            if a.year <= y <= b.year: out += [dict(place="part " + f, year=y, month=m, m3=round(q, 1), source=w, basis="reported", report=f"NC DEQ, registration {i}, {name}, annual water use report {y}") for m, q in sorted(v.items())]
        out += [dict(place="part " + f, year="", month=m, m3=round(float(np.mean([v[0][m] for v in A.values()])), 1), source=next(iter(A.values()))[1], basis="estimate", report=f"NC DEQ, registration {i}, {name}: mean of {len(A)} reported years, for a year without a report") for m in range(1, 13)]
    return out, []                                                   # smaller farms are not in it, so the USGS estimate is used too

def _california(C, boundary, crs, a, b, log):
    """Diversions from streams that holders of water rights report each month (State Water Resources Control Board), at the point of diversion. Wells: the USGS estimate."""
    A = "https://data.ca.gov/api/3/action/datastore_search_sql"; x0, y0, x1, y1 = to_box(boundary.bounds, crs, 4326); pod, use = "835fb642-3cc7-468c-ba1b-caa9a3884151", "621c31ae-7ea0-4915-b7dc-dfcb7efc77b9"; from shapely.geometry import Point
    n = """CASE WHEN "%s" ~ '^-?[0-9.]+$' THEN CAST("%s" AS float) END"""; lat, lon = n % (("LATITUDE",) * 2), n % (("LONGITUDE",) * 2)
    R = get(A, dict(sql=f"""SELECT DISTINCT "APPL_ID","LATITUDE","LONGITUDE" FROM "{pod}" WHERE "USE_CODE"='Irrigation' AND {lat} BETWEEN {y0} AND {y1} AND {lon} BETWEEN {x0} AND {x1}"""), timeout=180)["result"]["records"]; P = {}
    for r in R:
        p = transform([(float(r["LONGITUDE"]), float(r["LATITUDE"]))], 4326, crs)[0]
        if boundary.contains(Point(p)): P.setdefault(r["APPL_ID"], f"{float(r['LONGITUDE']):.5f} {float(r['LATITUDE']):.5f}")
    out, ids = [], sorted(P)
    for k in range(0, len(ids), 80):
        L = ",".join(f"'{i}'" for i in ids[k:k + 80]); q = get(A, dict(sql=f"""SELECT "APPL_ID","YEAR","MONTH","AMOUNT","DIVERSION_TYPE" FROM "{use}" WHERE "APPL_ID" IN ({L}) AND "YEAR">={a.year - 3} AND "DIVERSION_TYPE" IN ('DIRECT','STORAGE')"""), timeout=180)["result"]["records"]; M = {}
        for r in q: key = (r["APPL_ID"], int(r["YEAR"]), int(r["MONTH"])); M[key] = M.get(key, 0.) + float(r["AMOUNT"] or 0) * ACRE_FOOT
        for (i, y, m), v in sorted(M.items()):
            if v > 0: out.append(dict(place=P[i], year=y if y >= a.year else "", month=m, m3=round(v / (1 if y >= a.year else max(1, len({k[1] for k in M if k[0] == i and k[1] < a.year}))), 1), source="surface water", basis="reported", report=f"California SWRCB, water right {i}, reported for {y}"))
    log(f"  {len(P)} water rights for irrigation take water inside the watershed"); return out, ["surface water"]

STATES = {"45": ("South Carolina", _south_carolina), "37": ("North Carolina", _north_carolina), "06": ("California", _california)}

def _usgs(boundary, crs, only=None, log=print):
    """Crop irrigation of every HUC12, mean of each month of 2011-2020 (USGS, doi 10.5066/P9LGISUM), for the part of the watershed in the states without own data."""
    z = np.load(HERE / "usgs_huc12_2011_2020.npz"); at = {h.decode(): i for i, h in enumerate(z["huc"])}; H = _polygons(WBD, boundary, crs, ("huc12", "name")); out = []
    for h, n, g in H:
        if h not in at or (only is not None and not g.intersection(only).area > 1e4): continue
        for m in range(12):
            for k, s in (("groundwater", "wells"), ("surface", "surface water")):
                v = float(z[k][m, at[h]]) * MGD * 30.4375
                if v > 0: out.append(dict(place=h, year="", month=m + 1, m3=round(v, 1), source=s, basis="estimate", report=f"USGS, crop irrigation of HUC12 {h} {n}, mean of 2011-2020"))
    return out, H

def irrigation(boundary, crs, start, end, log=print):
    """Irrigation reported to the state of each part of the watershed, and the estimate of the USGS elsewhere: rows of IRR, and the places they name."""
    from shapely.ops import unary_union
    a, b = day(start), day(end); C = counties(boundary, crs); R, places, gaps = [], {f: (f, n, g) for f, n, g in C}, []
    for st in sorted({f[:2] for f, *_ in C}):
        mine = [c for c in C if c[0][:2] == st]; reader = STATES.get(st); part = unary_union([c[2] for c in mine]).intersection(boundary); done = []
        if reader:
            log(f"  {reader[0]}: {', '.join(c[1] for c in mine)}")
            try: rows, done = reader[1](mine, boundary, crs, a, b, log); R += rows
            except vs.Stopped: raise
            except Exception as e: log(f"  No data from the state ({type(e).__name__}: {str(e)[:120]}); the estimate of the USGS is used")
        else: log(f"  State {st}: no reader for its reports; the estimate of the USGS is used")
        if set(done) != {c[0] for c in mine}: gaps.append((part, done, {r["report"][:40] for r in R if r["basis"] == "reported" and r["place"].startswith("part")}))
    if gaps:
        q, H = _usgs(boundary, crs, unary_union([g[0] for g in gaps]), log); places |= {h: (h, n, g.intersection(unary_union([k[0] for k in gaps]) if len(gaps) and len(C) else g)) for h, n, g in H}
        whole = {h: g for h, _, g in H}; skip = {s for g in gaps for s in g[1] if s in ("wells", "surface water")}
        for r in q:                                                  # only the part of the HUC12 that lies in those states
            s = places[r["place"]][2].area / whole[r["place"]].area; r["m3"] = round(r["m3"] * min(1., s) if s > 0 else 0., 1)
            if r["source"] not in skip and r["m3"] > 0: R.append(r)
        farms = {m: sum(r["m3"] for r in R if r["place"].startswith("part") and r["year"] == "" and r["month"] == m) for m in range(1, 13)}
        for m, f in farms.items():                                   # the USGS estimate covers the farms that report by themselves too
            w = [r for r in R if r["basis"] == "estimate" and r["report"].startswith("USGS") and r["source"] == "wells" and r["month"] == m]; t = sum(r["m3"] for r in w)
            if f > 0 and t > 0:
                for r in w: r["m3"] = round(r["m3"] * max(0., 1 - f / t), 1)
    return [r for r in R if r["m3"] > 0 or r["year"] != ""], places

# ---------------------------------------------------------------- treated wastewater on land (non-discharge permits)
def _nc_land(boundary, crs, log):
    from shapely.geometry import Point
    b = to_box(boundary.bounds, crs, 4326); r = get("https://services2.arcgis.com/kCu40SDxsCGcuUWO/arcgis/rest/services/NPDES_Non_Discharge_Permits_(View)/FeatureServer/0/query", dict(geometry=",".join(f"{v:.5f}" for v in b), geometryType="esriGeometryEnvelope", inSR=4326, outSR=4326, outFields="PERMITNUMBER,PERMIT_TYPE,PERMIT_STATUS,FACILITY", where="1=1", f="json"), timeout=90); T = {q["permit"]: q for q in read_table(HERE / "nc_2010_land_application.csv")}; out = []
    for f in r.get("features", []):
        p, (x, y) = f["attributes"], (f["geometry"]["x"], f["geometry"]["y"])
        if p["PERMIT_TYPE"] not in ("Wastewater Irrigation", "High-Rate Infiltration", "Other Non-Discharge Wastewater") or p["PERMIT_STATUS"] != "Active" or not boundary.contains(Point(transform([(x, y)], 4326, crs)[0])): continue
        q = T.get(p["PERMITNUMBER"]); out.append(dict(permit=p["PERMITNUMBER"], name=p["FACILITY"], lon=round(x, 6), lat=round(y, 6), m3_a_year=round(float(q["gallons_a_year"]) * MGAL / 1e6) if q else 0, acres=q["acres"] if q else "", report="NC DEQ permit list; volume applied in 2010 from the state's summary of land application, used for every year" if q else "NC DEQ permit list; no reported volume was found, so none is used. Fill in m3_a_year"))
    return out
LAND = {"37": _nc_land}

# ---------------------------------------------------------------- discharges into streams (NPDES), all states
def discharges(boundary, crs, start, end, log=print):
    """Mean flow of each month of the treatment plants in the watershed, from their discharge monitoring reports (EPA ECHO, parameter 50050).
    A plant whose reports hold no flow at all, and no code that says why, gets its permitted flow, and the line says so."""
    from shapely.geometry import Point
    box = to_box(boundary.bounds, crs, 4326); q = get(ECHO + "cwa_rest_services.get_facilities", dict(output="JSON", p_c1lon=round(box[0], 4), p_c1lat=round(box[1], 4), p_c2lon=round(box[2], 4), p_c2lat=round(box[3], 4), responseset=500), timeout=120)["Results"]; F, n = [], int(q.get("QueryRows") or 0)
    for page in range(1, (n - 1) // 500 + 2): F += get(ECHO + "cwa_rest_services.get_qid", dict(output="JSON", qid=q["QueryID"], pageno=page, qcolumns=",".join(map(str, range(1, 28)))), timeout=120)["Results"].get("Facilities", [])
    F = [f for f in F if re.match(r"^[A-Z]{2}\d{7}$", f["SourceID"] or "") and f.get("FacLat") and f.get("FacLong")]                     # permits of single plants, not general permits
    if not F: return []
    xy = transform([(float(f["FacLong"]), float(f["FacLat"])) for f in F], 4326, crs); F = [f for f, p in zip(F, xy) if boundary.contains(Point(p))]; a, b = day(start), day(end)
    def one(f):
        r = get(ECHO + "eff_rest_services.get_effluent_chart", dict(output="JSON", p_id=f["SourceID"], parameter_code="50050", start_date=a.strftime("%m/%d/%Y"), end_date=b.strftime("%m/%d/%Y")), timeout=120).get("Results", {}); M, L, said = {}, {}, False
        for o in r.get("PermFeatures") or []:
            for m in o.get("Parameters") or []:
                if "ffluent" not in (m.get("MonitoringLocationDesc") or ""): continue
                for d in m.get("DischargeMonitoringReports") or []:
                    v = d.get("DMRValueStdUnits") or d.get("DMRValueNmbr"); said |= bool(d.get("NODICode")); lim = d.get("LimitValueStdUnits") or d.get("LimitValueNmbr")
                    if lim and d.get("StatisticalBaseTypeCode") == "AVG" and (d.get("StdUnitDesc") or "MGD") == "MGD": L[o.get("PermFeatureNmbr")] = float(lim) * MGD
                    if v and d.get("StatisticalBaseTypeCode") == "AVG" and (d.get("StatisticalBaseDesc") or "")[:2] in ("MO", "30") and (d.get("StdUnitDesc") or "MGD") == "MGD": M.setdefault(dt.datetime.strptime(d["MonitoringPeriodEndDate"].title(), "%d-%b-%y").strftime("%Y-%m"), {})[o.get("PermFeatureNmbr")] = float(v) * MGD
        if not M and L and not said: return [dict(permit=f["SourceID"], name=f["CWPName"], lon=float(f["FacLong"]), lat=float(f["FacLat"]), month="", m3_a_day=round(sum(L.values()), 1), report="EPA ECHO: PERMITTED flow, since no measured flow was reported")]
        return [dict(permit=f["SourceID"], name=f["CWPName"], lon=float(f["FacLong"]), lat=float(f["FacLat"]), month=k, m3_a_day=round(sum(v.values()), 1), report="EPA ECHO, discharge monitoring report") for k, v in sorted(M.items())]
    with pool(3) as ex: return [r for q in ex.map(one, F) for r in q]

# ---------------------------------------------------------------- all together
def collect(boundary, crs, start, end, folder, log=print):
    """Finds the water use of a watershed and keeps it in tables in a folder. Tables that are there for the same place and dates are read again, with your changes."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); key = [[round(v) for v in boundary.bounds], str(start), str(end)]; f = folder / "key.json"
    if f.exists() and json.loads(f.read_text())["key"] == key: log(f"Water use from {folder}")
    else:
        log("Water use of people in the watershed:"); I, P = irrigation(boundary, crs, start, end, log); used = sorted({q for r in I for q in [r["place"].removeprefix("part ")] if q in P}); W = cropland([P[p] for p in used], boundary, crs, str(start)[:4])
        I = [r for r in I if r["place"] not in W or W[r["place"]][1] > 0]; T = {}
        L = []
        for st in sorted({p[:2] for p in P if len(p) == 5}):
            if st in LAND:
                try: L += LAND[st](boundary, crs, log)
                except vs.Stopped: raise
                except Exception as e: log(f"  No list of wastewater spread on land ({type(e).__name__})")
        try: D = discharges(boundary, crs, start, end, log)
        except vs.Stopped: raise
        except Exception as e: D = []; log(f"  No discharge reports ({type(e).__name__}: {str(e)[:100]})")
        head = lambda name, R, keys: write_table(folder / name, R) if R else (folder / name).write_text(",".join(keys) + "\n")
        head("irrigation.csv", I, IRR); head("land_application.csv", L, ("permit", "name", "lon", "lat", "m3_a_year", "acres", "report")); head("discharges.csv", D, ("permit", "name", "lon", "lat", "month", "m3_a_day", "report"))
        f.write_text(json.dumps(dict(key=key, places={p: dict(name=P[p][1], cropland_km2=W[p][0], in_watershed_km2=W[p][1], ring=[list(map(lambda q: [round(v) for v in q], g.exterior.coords)) for g in (P[p][2].geoms if hasattr(P[p][2], "geoms") else [P[p][2]]) if hasattr(g, "exterior")]) for p in used})))
    k = json.loads(f.read_text())["places"]; return dict(irrigation=read_table(folder / "irrigation.csv"), land=read_table(folder / "land_application.csv"), discharges=read_table(folder / "discharges.csv"), places=k)

def supply(use, crs, start, days, x, y, area, crop, stream, drains, wells="below", log=print):
    """Lines of supply_file (from, until, column from 0, layer, m3 a day, kind) for a model that starts on a date, and the totals.
    area = 0 outside the watershed, crop = share of cropland, stream = stream cells, drains = km2 above each cell. wells: "below" = wells reach deeper than the model, so their water is new to it;
    "model" = they take it from the lowest layer. Water from streams is taken from the largest stream cells of the place."""
    import shapely; from shapely.geometry import MultiPolygon, Polygon
    x, y, area, crop, drains = (np.asarray(a, float).ravel() for a in (x, y, area, crop, drains)); stream = np.asarray(stream).ravel() > 0; s0 = day(start); out, irr = [], np.zeros(len(x)); tot = dict(irrigation=0., reported=0., land=0., discharges=0., from_streams=0., from_wells=0.); months = []; m = s0.replace(day=1)
    while (m - s0).days < days: n = (m.replace(day=28) + dt.timedelta(4)).replace(day=1); months.append((m.year, m.month, max(0, (m - s0).days), min(days, (n - s0).days), (n - m).days)); m = n
    masks = {p: np.logical_or.reduce([shapely.contains_xy(Polygon(r), x, y) for r in q["ring"]]) for p, q in use["places"].items()}; H = {}
    for r in use["irrigation"]: H.setdefault((str(r["place"]), r["source"]), {}).setdefault(str(r["year"] if r["year"] is not None else "").split(".")[0], {}).setdefault(int(float(r["month"])), []).append(r)
    any_ = crop * area
    for (p, src), Y in H.items():
        code = p.split(".")[0].zfill(5) if p.replace(".", "").isdigit() and p not in masks else p
        q = use["places"].get(p) or use["places"].get(code) or use["places"].get(p.zfill(12)); mask = masks.get(p, masks.get(code, masks.get(p.zfill(12)))); share = 1.
        if q: share = min(1., q["in_watershed_km2"] / q["cropland_km2"]) if q["cropland_km2"] > 0 else 0.
        elif re.match(r"^-?[\d.]+ -?[\d.]+$", p): u = transform([tuple(map(float, p.split()))], 4326, crs)[0]; d = np.hypot(x - u[0], y - u[1]); mask = d <= max(1500., np.sort(d)[min(3, len(d) - 1)])
        else: mask = masks.get(p.removeprefix("part "), np.ones(len(x), bool))
        w = any_ * mask
        if w.sum() <= 0: w = area * mask                         # a coarse grid: every column of the place holds a stream
        if w.sum() <= 0: continue
        w = w / w.sum(); k = np.flatnonzero(w > 0); s = np.flatnonzero(stream & mask) if (stream & mask).any() else np.flatnonzero(stream); sw = drains[s] * (drains[s] >= np.quantile(drains[s], .8)) if len(s) else np.zeros(0)
        for yy, mm, t0, t1, nd in months:
            for r in (Y.get(str(yy)) or Y.get("") or {}).get(mm, []):
                v = float(r["m3"]) * share; q_ = v / nd
                if q_ <= 0 or t1 <= t0: continue
                out += [(t0, t1, int(c), 1, q_ * w[c], 1) for c in k]; V = q_ * (t1 - t0); irr[k] += V * w[k]; tot["irrigation"] += V; tot["reported"] += V * (r["basis"] == "reported")
                if src == "surface water" and sw.sum() > 0: out += [(t0, t1, int(c), 1, q_ * g, 3) for c, g in zip(s, sw / sw.sum()) if g > 0]; tot["from_streams"] += V
                elif src != "surface water" and wells == "model": out += [(t0, t1, int(c), 0, q_ * w[c], 3) for c in k]; tot["from_wells"] += V
    near = lambda r, ok: int(np.argmin(np.where(ok, np.hypot(x - (u := transform([(float(r["lon"]), float(r["lat"]))], 4326, crs)[0])[0], y - u[1]), np.inf)))
    for r in use["land"]:
        v = float(r["m3_a_year"] or 0) / 365.25
        if v > 0: dry = ~stream & (area > 0); c = near(r, dry if dry.any() else area > 0); out.append((0, days, c, 1, v, 1)); irr[c] += v * days; tot["land"] += v * days
    P = {}
    for r in use["discharges"]: P.setdefault(r["permit"], []).append(r)
    for R in P.values():
        if not stream.any(): break
        c, M = near(R[0], stream), {str(r["month"]): float(r["m3_a_day"]) for r in R}; mean = float(np.mean(list(M.values())))
        for yy, mm, t0, t1, _ in months:
            v = M.get(f"{yy}-{mm:02d}", mean)                        # a month without a report gets the mean of the plant
            if v > 0 and t1 > t0: out.append((t0, t1, c, 1, v, 2)); tot["discharges"] += v * (t1 - t0)
    k = 1000 / area.sum() * 365.25 / days; log(f"Water use, mm a year over the watershed: irrigation {tot['irrigation'] * k:.2f} ({100 * tot['reported'] / max(tot['irrigation'], 1e-9):.0f} % reported, the rest estimated), of it from streams {tot['from_streams'] * k:.2f}; wastewater on land {tot['land'] * k:.2f}; discharges into streams {tot['discharges'] * k:.2f}")
    return out, irr / area * 1000 * 365.25 / days, {q: v * k for q, v in tot.items()}

def write_supply(path, lines): Path(path).write_text(f"{len(lines)}\n" + "".join(f"{a:g} {b:g} {c + 1} {l} {q:.6g} {k}\n" for a, b, c, l, q, k in lines)); return Path(path).name
