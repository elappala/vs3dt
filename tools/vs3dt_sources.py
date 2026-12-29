"""Input data for VS3DT from public services, found by location: elevation, watershed, soils, geologic units, weather, land cover and roots.

No account or key is needed. Only coordinates and dates are sent. The sources cover the conterminous United States.
Every function that offers a choice returns a list with the best source first. Hydraulic properties of geologic units, crop factors
and rooting depths are published averages for a rock or plant type, not measurements at the site: they are starting values.
Rasters are a[j, i] with row 0 in the SOUTH, as in the rest of VS3DT. Needs numpy, requests, shapely and GDAL (all in QGIS).
"""
import csv, datetime as dt, io, json, math, os, threading, time, zipfile
from pathlib import Path
import numpy as np
import vs3dt_watershed as ww
from vs3dt_stop import check, pause, pool, status

CACHE = Path(__file__).resolve().parent.parent / "data_cache"      # large files that serve more than one model
AGENT = {"User-Agent": "VS3DT"}

def get(url, params=None, post=None, kind="json", timeout=60, tries=3):
    """One request, tried again after a short wait if the service is busy."""
    import requests
    for n in range(tries):
        check()
        try:
            r = requests.post(url, json=post, headers=AGENT, timeout=timeout) if post is not None else requests.get(url, params=params, headers=AGENT, timeout=timeout)
            if r.status_code < 500 and r.status_code != 429: r.raise_for_status(); return r.json() if kind == "json" else r.text if kind == "text" else r.content
            err = f"status {r.status_code}"
        except (requests.ConnectionError, requests.Timeout) as e: err = type(e).__name__
        except ValueError: err = "no readable answer"
        if n < tries - 1: pause(2 + 4 * n)
    raise RuntimeError(f"{url.split('/')[2]} does not answer ({err}). Try again later or choose another source")

def _gdal():
    from osgeo import gdal, ogr, osr
    gdal.UseExceptions(); ogr.UseExceptions(); osr.UseExceptions()
    for k, q in (("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR"), ("GDAL_HTTP_MAX_RETRY", "4"), ("GDAL_HTTP_RETRY_DELAY", "2"), ("GDAL_HTTP_CONNECTTIMEOUT", "20"), ("GDAL_HTTP_LOW_SPEED_LIMIT", "100"), ("GDAL_HTTP_LOW_SPEED_TIME", "45"), ("CPL_VSIL_CURL_ALLOWED_EXTENSIONS", "")): gdal.SetConfigOption(k, q or None)
    return gdal, ogr, osr

def srs(crs):
    osr = _gdal()[2]; s = osr.SpatialReference(); s.SetFromUserInput(f"EPSG:{crs}" if isinstance(crs, int) else str(crs)); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); return s
def transform(xy, a, b):
    """Points [(x, y), ...] from coordinate system a to b."""
    osr = _gdal()[2]; return np.array([p[:2] for p in osr.CoordinateTransformation(srs(a), srs(b)).TransformPoints([tuple(map(float, q)) for q in xy])])
def to_box(bounds, a, b): osr = _gdal()[2]; return tuple(osr.CoordinateTransformation(srs(a), srs(b)).TransformBounds(*map(float, bounds), 21))
def utm(lon, lat): return srs((26900 if -126 < lon < -66 and lat > 23 else 32600) + int((lon + 180) // 6) + 1).ExportToWkt()      # NAD83 / UTM in the conterminous US

def save_tif(path, a, bounds, crs, nodata=-9999., bands=None):
    """GeoTIFF of a[j, i] or a[band, j, i], row 0 in the south."""
    check()
    gdal = _gdal()[0]; a = np.asarray(a, "f8"); a = a[None] if a.ndim == 2 else a; nb, ny, nx = a.shape; Path(path).parent.mkdir(parents=True, exist_ok=True)
    d = gdal.GetDriverByName("GTiff").Create(str(path), nx, ny, nb, gdal.GDT_Float32, ["COMPRESS=DEFLATE", "TILED=YES", "PREDICTOR=3"]); d.SetGeoTransform((bounds[0], (bounds[2] - bounds[0]) / nx, 0, bounds[3], 0, (bounds[1] - bounds[3]) / ny)); d.SetProjection(srs(crs).ExportToWkt())
    for k in range(nb):
        b = d.GetRasterBand(k + 1); b.SetNoDataValue(nodata); b.WriteArray(np.where(np.isfinite(a[k]), a[k], nodata)[::-1])
        if bands: b.SetDescription(bands[k])
    d = None; return str(path)

def sample(path, x, y, crs, band=1):
    """Values of a raster at points (nearest pixel); NaN outside it."""
    gdal = _gdal()[0]; d = gdal.Open(str(path)); g = d.GetGeoTransform(); p = np.c_[np.ravel(x), np.ravel(y)]
    if not srs(crs).IsSame(srs(d.GetProjection())): p = transform(p, crs, d.GetProjection())
    b = d.GetRasterBand(band); a = b.ReadAsArray().astype(float); a[a == b.GetNoDataValue()] = np.nan
    i, j = np.floor((p[:, 0] - g[0]) / g[1]).astype(int), np.floor((p[:, 1] - g[3]) / g[5]).astype(int); ok = (i >= 0) & (j >= 0) & (i < a.shape[1]) & (j < a.shape[0]); r = np.full(len(p), np.nan); r[ok] = a[j[ok], i[ok]]; return r.reshape(np.shape(x))

# ------------------------------------------------------------------ elevation
NED13 = "https://prd-tnm.s3.amazonaws.com/StagedProducts/Elevation/13/TIFF/USGS_Seamless_DEM_13.vrt"
NAD83 = 4269
TNM = "https://tnmaccess.nationalmap.gov/api/v1/products"

def dem_sources(box):
    """Elevation models that cover a box (west, south, east, north) in degrees, best first: the finest that covers all of it, newest survey on top."""
    from shapely.geometry import box as B
    from shapely.ops import unary_union
    out, area = [], B(*box)
    for key, name, data in (("s1m", "USGS 3DEP seamless 1 m", "Seamless 1-meter DEM (Limited Availability)"), ("1m", "USGS 3DEP lidar 1 m", "Digital Elevation Model (DEM) 1 meter")):
        try: q = [i for i in get(TNM, dict(datasets=data, bbox=",".join(f"{v:.5f}" for v in box), outputFormat="JSON", max=300))["items"] if i.get("downloadURL", "").lower().endswith(".tif")]
        except RuntimeError: q = []
        if not q: continue
        q.sort(key=lambda i: (_year(i["title"]), i["publicationDate"])); g = unary_union([B(i["boundingBox"]["minX"], i["boundingBox"]["minY"], i["boundingBox"]["maxX"], i["boundingBox"]["maxY"]) for i in q])
        names = sorted({i["title"].split(" ", 5)[-1] if key == "1m" else i["title"] for i in q}, key=_year, reverse=True); out.append(dict(key=key, name=name, res=1., cover=g.intersection(area).area / area.area, detail=", ".join(names[:3]), date=max(i["publicationDate"] for i in q), urls=[i["downloadURL"] for i in q]))
    out.append(dict(key="13", name="USGS 3DEP 1/3 arc-second (10 m)", res=10., cover=1., detail="seamless national elevation, made from the best survey of each place", date="", urls=[]))
    out.sort(key=lambda s: (s["cover"] < .98, s["res"])); return out
def _year(t):
    y = [int(w) for w in t.replace("-", "_").replace(" ", "_").split("_") if len(w) == 4 and w.isdigit() and 1990 < int(w) < 2100]; return max(y or [0])

def dem_read(source, bounds, crs, cell):
    """z[j, i] in metres on square cells. Gaps of a lidar survey are filled from the 10 m model."""
    gdal = _gdal()[0]; nx, ny = int(round((bounds[2] - bounds[0]) / cell)), int(round((bounds[3] - bounds[1]) / cell)); nd = -1e30
    w = lambda s, how: gdal.Warp("", s, format="MEM", outputBounds=bounds, width=nx, height=ny, dstSRS=srs(crs).ExportToWkt(), resampleAlg=how, dstNodata=nd, outputType=gdal.GDT_Float64, multithread=True).ReadAsArray()
    a = w("/vsicurl/" + NED13, "average" if cell > 15 else "bilinear"); a = np.where(a <= nd / 2, np.nan, a)
    if source["urls"]:                                        # later files, the newer surveys, lie on top
        with pool(4) as ex: parts = list(ex.map(lambda u: w(["/vsicurl/" + u], "average" if cell > 1.5 * source["res"] else "bilinear"), source["urls"]))
        for b in parts: a = np.where(b <= nd / 2, a, b)
    return a[::-1]

def _reach(x, y, crs, stream_km2, snap, max_km2, log):
    """The watershed above one point on a 10 m model, to know how far the land reaches."""
    r = 5000.; B = [x - r, y - r, x + r, y + r]; ten = dict(key="13", res=10., urls=[]); quiet = lambda *a: None; last = None
    # A road fill or a pond can hide a branch when the box is small, since water then finds its way out over the edge of the box. So the box grows until the area stays the same.
    for n in range(14):
        w, h = B[2] - B[0], B[3] - B[1]; c = max(10., float(np.ceil(math.sqrt(w * h / 3e6) / 5) * 5)); B[2], B[3] = B[0] + round(w / c) * c, B[1] + round(h / c) * c
        z = dem_read(ten, B, crs, c); s = ww.delineate(z, B[:2], c, (x, y), stream_km2, max(snap, 1.5 * c), log=quiet); log(f"  Search box {w / 1000:.0f} x {h / 1000:.0f} km: {s['area_km2']:.1f} km2 drain to the point")
        if s["area_km2"] > max_km2: raise ValueError(f"More than {max_km2:g} km2 drain to this point. That is too large for one model of this kind: choose an outlet farther upstream")
        e = s["boundary"].bounds; far = max(2500., .5 * max(e[2] - e[0], e[3] - e[1])); room = min(e[0] - B[0], e[1] - B[1], B[2] - e[2], B[3] - e[3])
        if last is not None and abs(s["area_km2"] / last - 1) < .01 and room > .4 * far: break
        last = s["area_km2"]; add = max(far, .25 * max(w, h)); B = [min(B[0], e[0] - add), min(B[1], e[1] - add), max(B[2], e[2] + add), max(B[3], e[3] + add)]
    return s
def find_watershed(lon, lat, source=None, stream_km2=.1, snap=100., max_km2=3000., folder=None, log=print, more=(), shed=None):
    """Watershed above a point from national elevation data. A 10 m model finds how far the land reaches; the best model then gives the
    final boundary and streams. source = one entry of dem_sources, or a key ("1m", "13"), or None for the best.
    Returns the dict of vs3dt_watershed.delineate with crs, dem (path), dem_source, dem_cell and lonlat; writes dem.tif and watershed.gpkg in folder.
    more = [(lon, lat), ...], outlets of adjacent watersheds that are added to the area; shed = an earlier result for some of these points, so that only the reach of the new ones is looked for."""
    crs = shed["crs"] if shed else utm(lon, lat); at = [tuple(map(float, q)) for q in transform([(lon, lat), *more], 4326, crs)]; x, y = at[0]; e = None; last = 0.
    known = {(round(q[0], 5), round(q[1], 5)) for q in shed.get("reached", ())} if shed else set()
    if known: e, last = list(shed["boundary"].bounds), shed["area_km2"]
    for q, p in zip([(lon, lat), *more], at):
        if (round(q[0], 5), round(q[1], 5)) in known: continue
        s = _reach(*p, crs, stream_km2, snap, max_km2, log); b = s["boundary"].bounds; e = list(b) if e is None else [min(e[0], b[0]), min(e[1], b[1]), max(e[2], b[2]), max(e[3], b[3])]; last += s["area_km2"]
    if last > max_km2: raise ValueError(f"Together these watersheds have more than {max_km2:g} km2. That is too large for one model of this kind")
    pad = max(1000., .15 * max(e[2] - e[0], e[3] - e[1])); X, Y = [q[0] for q in at], [q[1] for q in at]; nested = False
    for n in range(5):
        b = [math.floor((min(e[0], *X) - pad) / 30) * 30, math.floor((min(e[1], *Y) - pad) / 30) * 30, math.ceil((max(e[2], *X) + pad) / 30) * 30, math.ceil((max(e[3], *Y) + pad) / 30) * 30]
        if source is None or isinstance(source, str):
            q = dem_sources(to_box(b, crs, 4326)); key = source; best = [s_ for s_ in q if s_["key"] == key] if key else q
            if not best: raise ValueError(f"The elevation source '{key}' has no data here")
            pick = best[0]
        else: pick = source
        area = (b[2] - b[0]) * (b[3] - b[1]); cell = next(c for c in (1., 2., 3., 5., 10., 15., 30., 50., 100.) if c >= pick["res"] and area / c**2 <= 8e6)
        b[2], b[3] = b[0] + math.ceil((b[2] - b[0]) / cell) * cell, b[1] + math.ceil((b[3] - b[1]) / cell) * cell
        log(f"  Reading {pick['name']} on {cell:g} m cells, {area / 1e6:.0f} km2 ..."); z = dem_read(pick, b, crs, cell); f = max(1, int(math.ceil(10 / cell)))
        ny, nx = z.shape[0] // f * f, z.shape[1] // f * f; zz = z[:ny, :nx].reshape(ny // f, f, nx // f, f).mean((1, 3)); s = ww.delineate(zz, b[:2], cell * f, (x, y), stream_km2, snap, log=log, more=at[1:]); nested = len(s["outlets"]) < len(at)
        if not s["touches_edge"] and (abs(s["area_km2"] / last - 1) < .02 or nested and s["area_km2"] <= last): break
        q = s["boundary"].bounds; e = [min(e[0], q[0]), min(e[1], q[1]), max(e[2], q[2]), max(e[3], q[3])]; last = s["area_km2"]; pad *= 1.6; log(f"  {s['area_km2']:.2f} km2 here, not the same as before: checking with a larger area")
    else: log("  WARNING: the area of the watershed still changes with the size of the map. Check its boundary, above all at roads and flat divides")
    s.update(crs=crs, dem_source=pick["name"], dem_detail=pick.get("detail", ""), dem_cell=cell, bounds=tuple(b), lonlat=(lon, lat), dem=None, reached=[(lon, lat), *map(tuple, more)])
    if folder: folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); s["dem"] = save_tif(folder / "dem.tif", z, b, crs); ww.save_layers(folder / "watershed.gpkg", s, crs)
    return s

def nldi_check(lon, lat, shed):
    """The USGS basin for the same river reach, to check a watershed. The USGS basin ends at the lower end of the reach, not at the point,
    so some difference is normal. Returns dict(name, area_km2, overlap, polygon) or None."""
    from shapely.geometry import shape
    from shapely.ops import transform as T
    try:
        f = get("https://api.water.usgs.gov/nldi/linked-data/comid/position", dict(coords=f"POINT({lon:.6f} {lat:.6f})"))["features"][0]["properties"]; g = shape(get(f"https://api.water.usgs.gov/nldi/linked-data/comid/{f['comid']}/basin", dict(f="json"))["features"][0]["geometry"]).buffer(0)
    except (RuntimeError, LookupError, ValueError, OSError): return None
    def move(px, py, pz=None): q = transform(np.c_[px, py], 4326, shed["crs"]); return q[:, 0], q[:, 1]
    p = T(move, g).buffer(0); return dict(name=f.get("name") or f"NHD reach {f['comid']}", area_km2=p.area / 1e6, overlap=p.intersection(shed["boundary"]).area / p.union(shed["boundary"]).area, polygon=p)

# ------------------------------------------------------------------ soils: all give the six depths and the units of the POLARIS files
SOILS = [("polaris", "POLARIS, 30 m", "van Genuchten values mapped from SSURGO and soil samples; the starting choice"),
         ("ssurgo", "SSURGO, USDA soil survey", "field-mapped units; conductivity from the survey, van Genuchten values by Rosetta 3"),
         ("soilgrids", "SoilGrids 2.0, 250 m", "world map by ISRIC; all hydraulic values by Rosetta 3, coarse for small watersheds")]
TEXTURE = {"clay": (.098, .459, -1.825, .098, 1.169), "clay loam": (.079, .442, -1.801, .151, .913), "loam": (.061, .399, -1.954, .168, 1.081), "loamy sand": (.049, .390, -1.459, .242, 2.022), "sand": (.053, .375, -1.453, .502, 2.808), "sandy clay": (.117, .385, -1.476, .082, 1.055),
           "sandy clay loam": (.063, .384, -1.676, .124, 1.120), "sandy loam": (.039, .387, -1.574, .161, 1.583), "silt": (.050, .489, -2.182, .225, 1.641), "silty clay": (.111, .481, -1.790, .121, .983), "silty clay loam": (.090, .482, -2.076, .182, 1.046), "silt loam": (.065, .439, -2.296, .221, 1.261)}
           # Rosetta class averages (USDA-ARS): theta_r, theta_s, log10 alpha 1/cm, log10 n, log10 Ks cm/day
DEPTHS = ((0, 5), (5, 15), (15, 30), (30, 60), (60, 100), (100, 200))

def texture(sand, clay):
    """USDA texture class from percent sand and clay."""
    si = 100 - sand - clay
    if si + 1.5 * clay < 15: return "sand"
    if si + 2 * clay < 30: return "loamy sand"
    if clay >= 40: return "silty clay" if si >= 40 else "sandy clay" if sand > 45 else "clay"
    if clay >= 35 and sand > 45: return "sandy clay"
    if clay >= 27: return "silty clay loam" if sand <= 20 else "clay loam" if sand <= 45 else "sandy clay loam"
    if clay >= 20 and si < 28 and sand > 45: return "sandy clay loam"
    if si >= 80 and clay < 12: return "silt"
    if si >= 50: return "silt loam"
    if clay >= 7 and sand <= 52 and si >= 28: return "loam"
    return "sandy loam"

def rosetta(rows, log=print):
    """Rosetta 3 for rows of (sand %, silt %, clay %[, bulk density g/cm3[, water content at 33 kPa, at 1500 kPa]]). Returns theta_r, theta_s,
    log10 alpha (1/cm), log10 n, log10 Ks (cm/day) per row. Without the service, class averages are used."""
    rows = [[round(float(v), 4) for v in r] for r in rows]; out = []
    try:
        for i in range(0, len(rows), 1000): out += get("https://www.handbook60.org/api/v1/rosetta/3", post=dict(soildata=rows[i:i + 1000]))["van_genuchten_params"]
        out = np.array(out, float)[:, :5]
        if np.isfinite(out).all(): return out
        raise ValueError
    except (RuntimeError, ValueError, KeyError, IndexError, OSError): log("  Rosetta does not answer: the averages of the texture classes are used"); return np.array([TEXTURE[texture(r[0], r[2])] for r in rows])

def _polaris_units(p, k=None):
    """Rosetta values, and conductivity in cm/hour if known, in the units of the POLARIS files."""
    return dict(theta_r=p[..., 0], theta_s=p[..., 1], alpha=p[..., 2] + math.log10(100 / 9.80665), n=10.0 ** p[..., 3], ksat=p[..., 4] - math.log10(24) if k is None else np.log10(k))

def sda(query, timeout=90, tries=3): t = get("https://SDMDataAccess.sc.egov.usda.gov/Tabular/post.rest", post=dict(format="JSON+COLUMNNAME", query=query), timeout=timeout, tries=tries).get("Table", []); return [dict(zip(t[0], r)) for r in t[1:]]

def ssurgo(bounds, crs, shape, log=print):
    """SSURGO polygons, horizons and limits on a grid: dict(raw as in polaris_download, root_limit_m, water_m, mukey, names)."""
    gdal, ogr, osr = _gdal(); b = to_box(bounds, crs, 4326); n = max(1, math.ceil((b[2] - b[0]) / .05)), max(1, math.ceil((b[3] - b[1]) / .05)); ex, ey = np.linspace(b[0], b[2], n[0] + 1), np.linspace(b[1], b[3], n[1] + 1); polys = {}
    def tile(q):
        i, j = q; w = f"polygon(({ex[i]} {ey[j]},{ex[i+1]} {ey[j]},{ex[i+1]} {ey[j+1]},{ex[i]} {ey[j+1]},{ex[i]} {ey[j]}))"
        return sda(f"SELECT mupolygonkey k, mukey, mupolygongeo.STAsText() g FROM mupolygon WHERE mupolygonkey IN (SELECT * FROM SDA_Get_Mupolygonkey_from_intersection_with_WktWgs84('{w}'))")
    with pool(4) as ex_:
        for m, t in enumerate(ex_.map(tile, [(i, j) for i in range(n[0]) for j in range(n[1])])):
            status(f"soil survey, map square {m + 1} of {n[0] * n[1]}")
            for r in t: polys[r["k"]] = (int(r["mukey"]), r["g"])
    if not polys: raise RuntimeError("SSURGO has no soil map here: choose another soil source")
    keys = sorted({p[0] for p in polys.values()}); sel = ",".join(map(str, keys)); log(f"  SSURGO: {len(polys)} polygons, {len(keys)} map units")
    H = sda(f"SELECT c.mukey, c.cokey, c.comppct_r pct, h.hzdept_r t, h.hzdepb_r b, h.ksat_r k, h.sandtotal_r sand, h.silttotal_r silt, h.claytotal_r clay, h.dbthirdbar_r bd, h.wthirdbar_r w3, h.wfifteenbar_r w15, h.wsatiated_r ws, h.om_r om FROM component c JOIN chorizon h ON h.cokey=c.cokey WHERE c.majcompflag='Yes' AND c.mukey IN ({sel}) ORDER BY c.cokey, h.hzdept_r")
    M = sda(f"SELECT m.mukey, m.muname, a.wtdepannmin wt, (SELECT MIN(r.resdept_r) FROM component c JOIN corestrictions r ON r.cokey=c.cokey WHERE c.mukey=m.mukey AND c.majcompflag='Yes') lim FROM mapunit m LEFT JOIN muaggatt a ON a.mukey=m.mukey WHERE m.mukey IN ({sel})")
    num = lambda v: float(v) if v not in (None, "") else np.nan
    H = [{k: num(q) if k not in ("mukey", "cokey") else int(q) for k, q in r.items()} for r in H]; H = [r for r in H if np.isfinite(r["t"] + r["b"]) and r["b"] > r["t"]]
    ok = [r for r in H if np.isfinite(r["sand"] + r["silt"] + r["clay"]) and abs(r["sand"] + r["silt"] + r["clay"] - 100) < 5]
    full = lambda r: [r["sand"], r["silt"], r["clay"]] + ([r["bd"]] if np.isfinite(r["bd"]) and .5 < r["bd"] < 2 else [])
    for size in (3, 4):
        s = [r for r in ok if len(full(r)) == size]
        for r, p in zip(s, rosetta([full(r) for r in s], log) if s else []): r["p"] = p
    peat = [r for r in H if "p" not in r and np.isfinite(r["ws"])]           # organic horizons have no texture: porosity from the survey, the rest as for loam
    for r in peat: r["p"] = np.array([.1, max(.4, r["ws"] / 100), *TEXTURE["loam"][2:]])
    if peat: log(f"  {len(peat)} organic horizons without texture take loam values for alpha and n")
    raw = {v: np.full((6, len(keys)), np.nan) for v in ("ksat", "theta_s", "theta_r", "alpha", "n")}
    for m, key in enumerate(keys):
        rows = [r for r in H if r["mukey"] == key and "p" in r]
        for d, (t, e) in enumerate(DEPTHS):
            w = np.array([max(0., min(e, r["b"]) - max(t, r["t"])) * (r["pct"] if np.isfinite(r["pct"]) else 1) for r in rows])
            if not w.sum(): continue
            q = [_polaris_units(r["p"], r["k"] * .36 if r["k"] > 0 else None) for r in rows]
            for v in raw: raw[v][d, m] = np.average([x[v] for x in q], weights=w)
    for v in raw:
        for d in range(1, 6): raw[v][d] = np.where(np.isnan(raw[v][d]), raw[v][d - 1], raw[v][d])       # below bedrock or a short record: the value above
    g = gdal.GetDriverByName("MEM").Create("", shape[1], shape[0], 1, gdal.GDT_Int32); g.SetGeoTransform((bounds[0], (bounds[2] - bounds[0]) / shape[1], 0, bounds[3], 0, (bounds[1] - bounds[3]) / shape[0])); g.SetProjection(srs(crs).ExportToWkt())
    d = gdal.GetDriverByName("Memory" if gdal.GetDriverByName("Memory") else "MEM").Create("", 0, 0, 0, gdal.GDT_Unknown); L = d.CreateLayer("p", srs(crs), ogr.wkbUnknown); L.CreateField(ogr.FieldDefn("m", ogr.OFTInteger)); T = osr.CoordinateTransformation(srs(4326), srs(crs))
    for key, wkt in polys.values(): f = ogr.Feature(L.GetLayerDefn()); o = ogr.CreateGeometryFromWkt(wkt); o.Transform(T); f.SetGeometry(o); f["m"] = keys.index(key) + 1; L.CreateFeature(f)
    gdal.RasterizeLayer(g, [1], L, options=["ATTRIBUTE=m"]); idx = g.ReadAsArray()[::-1] - 1; put = lambda a: np.where(idx >= 0, np.asarray(a, float)[..., np.maximum(idx, 0)], np.nan); by = {int(r["mukey"]): r for r in M}
    import vs3dt_tools as v
    R = {k: np.array([v._fill(q) if np.isfinite(q).any() else q for q in put(a)]) for k, a in raw.items()}
    if not np.isfinite(R["ksat"]).all(): raise RuntimeError("SSURGO has no soil properties here: choose another soil source")
    return dict(raw=R, root_limit_m=put([num(by[k]["lim"]) / 100 for k in keys]), water_m=put([num(by[k]["wt"]) / 100 for k in keys]), mukey=np.where(idx >= 0, np.array(keys)[np.maximum(idx, 0)], 0), names={k: by[k]["muname"] for k in keys})

def restrictive_layers(bounds, crs, path, area=None, cell=20., log=print):
    """GeoTIFF with the depth in metres of the shallowest restrictive layer of SSURGO; without data where there is none. Reads only the polygons that
    have such a layer, and only near the polygon area (shapely, in crs), so it takes a small part of the time of ssurgo()."""
    from shapely.geometry import box as B
    from shapely.ops import transform as move
    gdal, ogr, osr = _gdal(); b = to_box(bounds, crs, 4326); step = .1; T = osr.CoordinateTransformation(srs(4326), srs(crs)); n = [max(1, math.ceil((b[k + 2] - b[k]) / step)) for k in (0, 1)]; ex, ey = np.linspace(b[0], b[2], n[0] + 1), np.linspace(b[1], b[3], n[1] + 1); near = None
    if area is not None: U = osr.CoordinateTransformation(srs(crs), srs(4326)); near = move(lambda x, y: tuple(np.array(U.TransformPoints(np.c_[x, y].tolist()))[:, :2].T), area.simplify(100).buffer(500))
    tiles = [q for q in ((ex[i], ey[j], ex[i + 1], ey[j + 1]) for i in range(n[0]) for j in range(n[1])) if near is None or near.intersects(B(*q))]
    def tile(q):
        w = "polygon((" + ",".join(f"{x:.6f} {y:.6f}" for x, y in ((q[0], q[1]), (q[2], q[1]), (q[2], q[3]), (q[0], q[3]), (q[0], q[1]))) + "))"
        return sda(f"SELECT p.mupolygonkey k, p.mukey, p.mupolygongeo.Reduce(0.00005).STAsText() g FROM mupolygon p WHERE p.mupolygonkey IN (SELECT * FROM SDA_Get_Mupolygonkey_from_intersection_with_WktWgs84('{w}')) AND p.mukey IN (SELECT c.mukey FROM component c JOIN corestrictions r ON r.cokey=c.cokey WHERE c.majcompflag='Yes' AND r.resdept_r IS NOT NULL)", timeout=45, tries=2)
    polys = {}
    with pool(4) as ex_:
        for m, t in enumerate(ex_.map(tile, tiles)):
            status(f"soil survey, map square {m + 1} of {len(tiles)}")
            for r in t: polys[r["k"]] = (int(r["mukey"]), r["g"])
    log(f"  SSURGO: {len(polys)} polygons with a restrictive layer")
    lim = {int(r["mukey"]): float(r["lim"]) / 100 for r in sda(f"SELECT c.mukey, MIN(r.resdept_r) lim FROM component c JOIN corestrictions r ON r.cokey=c.cokey WHERE c.majcompflag='Yes' AND r.resdept_r IS NOT NULL AND c.mukey IN ({','.join(map(str, sorted({p[0] for p in polys.values()})))}) GROUP BY c.mukey", timeout=45, tries=2)} if polys else {}
    cell = max(cell, math.sqrt((bounds[2] - bounds[0]) * (bounds[3] - bounds[1]) / 2e7)); nx, ny = (max(2, int((bounds[k + 2] - bounds[k]) / cell)) for k in (0, 1))       # at most 20 million cells
    g = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Float64); g.SetGeoTransform((bounds[0], (bounds[2] - bounds[0]) / nx, 0, bounds[3], 0, (bounds[1] - bounds[3]) / ny)); g.SetProjection(srs(crs).ExportToWkt()); g.GetRasterBand(1).Fill(-1)
    d = gdal.GetDriverByName("Memory" if gdal.GetDriverByName("Memory") else "MEM").Create("", 0, 0, 0, gdal.GDT_Unknown); L = d.CreateLayer("p", srs(crs), ogr.wkbUnknown); L.CreateField(ogr.FieldDefn("m", ogr.OFTReal))
    for key, wkt in polys.values():
        o = ogr.CreateGeometryFromWkt(wkt)
        if o is None or o.IsEmpty(): continue
        f = ogr.Feature(L.GetLayerDefn()); o.Transform(T); f.SetGeometry(o); f["m"] = lim[key]; L.CreateFeature(f)
    gdal.RasterizeLayer(g, [1], L, options=["ATTRIBUTE=m"]); a = g.ReadAsArray()[::-1]; return save_tif(path, np.where(a >= 0, a, np.nan), bounds, crs)

def soilgrids(bounds, crs, shape, log=print):
    """SoilGrids sand, silt, clay and bulk density with Rosetta 3."""
    import vs3dt_tools as v
    gdal = _gdal()[0]; b = to_box(bounds, crs, 4326); p = .01; D = ("0-5cm", "5-15cm", "15-30cm", "30-60cm", "60-100cm", "100-200cm"); V = ("sand", "silt", "clay", "bdod")
    def one(q):
        name, d = q; u = f"https://maps.isric.org/mapserv?map=/map/{name}.map&SERVICE=WCS&VERSION=2.0.1&REQUEST=GetCoverage&COVERAGEID={name}_{d}_mean&FORMAT=GEOTIFF_INT16&SUBSET=long({b[0]-p:.5f},{b[2]+p:.5f})&SUBSET=lat({b[1]-p:.5f},{b[3]+p:.5f})&SUBSETTINGCRS=http://www.opengis.net/def/crs/EPSG/0/4326&OUTPUTCRS=http://www.opengis.net/def/crs/EPSG/0/4326"
        f = f"/vsimem/sg_{name}_{d}.tif"; gdal.FileFromMemBuffer(f, get(u, kind="bytes")); a = gdal.Warp("", f, format="MEM", outputBounds=bounds, width=shape[1], height=shape[0], dstSRS=srs(crs).ExportToWkt(), resampleAlg="near", dstNodata=-32768, outputType=gdal.GDT_Float64).ReadAsArray(); gdal.Unlink(f); a = np.where(a <= 0, np.nan, a)[::-1]
        if not np.isfinite(a).any(): raise RuntimeError("SoilGrids has no data here: choose another soil source")
        return v._fill(a)
    with pool(4) as ex: a = np.array(list(ex.map(one, [(n, d) for n in V for d in D]))).reshape(4, 6, *shape)
    s = a[:3] / a[:3].sum(0) * 100; q = np.round(np.stack([s[0], s[1], 100 - s[0] - s[1], a[3] / 100], -1), 1).reshape(-1, 4); u, inv = np.unique(q, axis=0, return_inverse=True); log(f"  SoilGrids: {len(u)} soils sent to Rosetta"); return _polaris_units(rosetta(u, log)[np.ravel(inv)].reshape(6, *shape, 5))

def soils(source, bounds, crs, shape, cache=None, log=print):
    """Soil maps from any source, in the form of vs3dt_tools.polaris_download. The cache also keeps the source, so a change of source reads again."""
    import vs3dt_tools as v
    if source == "polaris": return v.polaris_download(bounds, crs, shape, cache, log=log)
    if source not in ("ssurgo", "soilgrids"): raise ValueError(f"Unknown soil source '{source}'")
    if cache and Path(cache).exists():
        z = np.load(cache)
        if "bounds" in z.files and np.allclose(z["bounds"], bounds) and z["ksat"].shape[1:] == tuple(shape): log("  The soils are loaded already"); return {k: z[k] for k in v.POLARIS_VARS}
    raw = ssurgo(bounds, crs, shape, log)["raw"] if source == "ssurgo" else soilgrids(bounds, crs, shape, log)
    raw["n"] = np.clip(raw["n"], 1.001, 10)
    if cache: Path(cache).parent.mkdir(parents=True, exist_ok=True); np.savez_compressed(cache, bounds=np.array(bounds, float), **raw)
    return raw

# ------------------------------------------------------------------ geologic units and their properties
# permeability log10 m2 (mean, standard deviation): Gleeson and others 2011; porosity: Gleeson and others 2014 (GLHYMPS); specific storage 1/m: middle of the
# ranges of Domenico and Mifflin 1965; Kz/Kx, and alpha and n of rock, are assumed; alpha 1/m and n of loose sediment: Rosetta averages of sand, clay, sandy clay loam
ROCK = {"coarse sediment": (-10.9, 1.2, .28, 1.6e-4, .3, 3.52, 3.18, .14), "fine sediment": (-14.0, 1.8, .15, 1.1e-3, .1, 1.50, 1.25, .21), "mixed sediment": (-13.0, 2.0, .22, 4e-4, .1, 2.11, 1.33, .16),
        "sandstone": (-12.5, .9, .27, 1.5e-5, .3, 1., 1.5, .1), "shale and siltstone": (-16.5, 1.7, .12, 1.5e-5, .1, .5, 1.3, .1), "mixed sedimentary rock": (-15.2, 2.5, .19, 1.5e-5, .1, .7, 1.4, .1),
        "carbonate rock": (-11.8, 1.5, .06, 1.5e-5, .5, 1., 1.5, .1), "crystalline rock": (-14.1, 1.5, .01, 1.5e-5, 1., 1., 1.5, .1), "volcanic rock": (-12.5, 1.8, .09, 1.5e-5, .3, 1., 1.5, .1)}
ROCK_FIELDS = ("logk", "sd", "por", "ss", "kz_ratio", "alpha", "n", "thr")            # thr as a share of the porosity
LOOSE = ("coarse sediment", "fine sediment", "mixed sediment")
WORDS = [("shale and siltstone", "shale siltstone mudstone claystone argillite slate evaporite gypsum anhydrite phyllite"), ("sandstone", "sandstone conglomerate arkose arenite graywacke wacke quartzite orthoquartzite"),
         ("carbonate rock", "limestone dolostone dolomite chalk marble carbonate marl coquina travertine"), ("volcanic rock", "basalt andesite rhyolite dacite tuff volcanic lava latite trachyte pyroclastic ash ignimbrite volcaniclastic breccia cinder"),
         ("crystalline rock", "granite gneiss schist granitic granodiorite tonalite diorite gabbro plutonic metamorphic amphibolite migmatite syenite monzonite peridotite serpentinite ultramafic mylonite greenstone metavolcanic metasedimentary mafic felsic intrusive pegmatite granofels hornfels norite anorthosite diabase melange"),
         ("coarse sediment", "sand gravel cobbles boulders dune outwash beach"), ("fine sediment", "clay silt mud peat loess lacustrine marsh muck"), ("mixed sediment", "till alluvium alluvial colluvium unconsolidated surficial terrace glacial fan landslide drift")]
G_MU = 998.2 * 9.80665 / 1.002e-3 * 86400                                              # m2 -> m/day, water at 20 degrees C

def rock_class(liths, general="", name=""):
    """Hydraulic class of a unit from its main rock types. A name that says saprolite, colluvium, alluvium, till ... counts more than the rocks it came from."""
    if any(w in name.lower() for w in ("saprolite", "colluvi", "alluvi", "residuum", "regolith", "glacial till", "glacial drift", "landslide")): return "mixed sediment"
    def one(t):
        t = t.lower().replace("-", " ").replace(",", " ").split()
        for c, w in WORDS:
            if any(x.rstrip("s") in [y.rstrip("s") for y in w.split()] for x in t): return c
    c = [q for q in (one(t) for t in liths if t) if q] or [q for q in (one(t) for t in general.replace(",", ";").split(";") if t.strip()) if q]
    if not c: return "mixed sediment" if "unconsolidated" in general.lower() else "crystalline rock" if any(w in general.lower() for w in ("igneous", "metamorphic")) else "mixed sedimentary rock"
    s = set(c)
    if len(s) == 1: return c[0]
    if s <= set(LOOSE): return "mixed sediment"
    if s <= {"sandstone", "shale and siltstone"}: return "mixed sedimentary rock"
    return c[0]                                                 # the first is the most common rock of the unit

def rock_row(uid, name, liths, cls, **more):
    p = dict(zip(ROCK_FIELDS, ROCK[cls])); k = 10 ** p["logk"] * G_MU; s = 10 ** p["sd"]; f = lambda v: float(f"{v:.2g}")
    return {**dict(unit=uid, name=name, rocks=liths, rock_class=cls, k_m_day=f(k), k_low=f(k / s), k_high=f(k * s), kz_ratio=p["kz_ratio"], porosity=p["por"], residual=round(p["thr"] * p["por"], 3), ss_1_m=p["ss"], alpha_1_m=p["alpha"], n=p["n"], source="averages of the rock type"), **more}

SGMC = "https://services.arcgis.com/v01gqwM5QqNysAAi/ArcGIS/rest/services/SB_5888bf4fe4b05ccb964bab9d_USGS_SGMC_feature/FeatureServer/3/query"
GEOLOGY = [("framework", "USGS aquifer framework", "tops of aquifers and confining units with conductivity from a calibrated USGS model; only in some regions"),
           ("sgmc", "USGS State Geologic Map Compilation", "mapped surface units, 1:50,000 to 1:1,000,000; properties from the rock type"),
           ("macrostrat", "Macrostrat maps", "one best map for each place, from many surveys; properties from the rock type"), ("none", "No geology", "the deepest soil values continue to the base of the model")]

def _units_gpkg(path, feats, crs):
    """Polygons [(unit number, name, class, geojson geometry in degrees)] to a layer 'units'."""
    gdal, ogr, osr = _gdal(); Path(path).unlink(missing_ok=True); d = ogr.GetDriverByName("GPKG").CreateDataSource(str(path)); L = d.CreateLayer("units", srs(crs), ogr.wkbUnknown); T = osr.CoordinateTransformation(srs(4326), srs(crs))
    for n, t in (("unit", ogr.OFTInteger), ("name", ogr.OFTString), ("rock_class", ogr.OFTString)): L.CreateField(ogr.FieldDefn(n, t))
    for u, name, c, g in feats: o = ogr.CreateGeometryFromJson(json.dumps(g)); o.Transform(T); f = ogr.Feature(L.GetLayerDefn()); f.SetGeometry(o); f["unit"] = u; f["name"] = name; f["rock_class"] = c; L.CreateFeature(f)
    d = None; return str(path)

def geology_sgmc(bounds, crs, folder, log=print):
    b = to_box(bounds, crs, 4326); feats, off = [], 0
    while True:
        r = get(SGMC, dict(geometry=",".join(f"{v:.5f}" for v in b), geometryType="esriGeometryEnvelope", inSR=4326, outSR=4326, outFields="*", f="geojson", resultOffset=off, resultRecordCount=1000, maxAllowableOffset=.0001), timeout=90); feats += r.get("features", []); off += 1000
        if len(r.get("features", [])) < 1000: break
    rows, out = {}, []
    for f in feats:
        p = f["properties"]; key = p["UNIT_LINK"]
        if "water" in (p["UNIT_NAME"] or "").lower() and not p["MAJOR1"]: continue
        l = [p[f"MAJOR{i}"] for i in (1, 2, 3) if p.get(f"MAJOR{i}")]
        if key not in rows: rows[key] = rock_row(len(rows) + 1, f"{p['UNIT_NAME']} ({p['ORIG_LABEL']}, {p['STATE']})", ", ".join(l) or p["GENERALIZED_LITH"] or "", rock_class(l, p["GENERALIZED_LITH"] or "", p["UNIT_NAME"] or ""), age=(p["AGE_MIN"] or "").split(" - ")[-1])
        out.append((rows[key]["unit"], rows[key]["name"], rows[key]["rock_class"], f["geometry"]))
    if not rows: raise RuntimeError("The state geologic maps have no unit here")
    return list(rows.values()), _units_gpkg(Path(folder) / "geology.gpkg", out, crs)

def geology_macrostrat(bounds, crs, folder, log=print):
    """Macrostrat has no polygon download by box, so its units are read on a grid of points and turned into squares."""
    from shapely.geometry import box, mapping
    n = max(4, min(12, int(max(bounds[2] - bounds[0], bounds[3] - bounds[1]) // 500))); ex, ey = np.linspace(bounds[0], bounds[2], n + 1), np.linspace(bounds[1], bounds[3], n + 1); P = [(i, j) for j in range(n) for i in range(n)]; C = transform([((ex[i] + ex[i + 1]) / 2, (ey[j] + ey[j + 1]) / 2) for i, j in P], crs, 4326)
    def at(c): d = get("https://macrostrat.org/api/v2/geologic_units/map", dict(lat=f"{c[1]:.5f}", lng=f"{c[0]:.5f}", response="long"))["success"]["data"]; return min(d, key=lambda u: (float(u.get("b_age") or u.get("b_int_age") or 5000) - float(u.get("t_age") or u.get("t_int_age") or 0), -len(u.get("descrip") or ""))) if d else None      # several maps may answer: the one with the narrowest age
    with pool(6) as ex_: got = list(ex_.map(at, C))
    rows, out = {}, []
    for (i, j), d in zip(P, got):
        if not d or not (d.get("name") or d.get("lith")) or "water" in (d.get("name") or "").lower(): continue
        t = (d.get("lith") or "").replace("Major:", "").split("Minor:")[0].replace("{", "").replace("}", "").strip(" ,;"); key = d["name"]
        if key not in rows: rows[key] = rock_row(len(rows) + 1, key, t, rock_class([w for w in t.replace(";", ",").split(",")], t + " " + (d.get("descrip") or ""), key), age=d.get("best_int_name") or d.get("t_int_name") or "")
        q = transform([(ex[i], ey[j]), (ex[i + 1], ey[j]), (ex[i + 1], ey[j + 1]), (ex[i], ey[j + 1])], crs, 4326).tolist(); out.append((rows[key]["unit"], key, rows[key]["rock_class"], dict(type="Polygon", coordinates=[q + q[:1]])))
    if not rows: raise RuntimeError("Macrostrat has no unit here")
    return list(rows.values()), _units_gpkg(Path(folder) / "geology.gpkg", out, crs)

def geologic_column(lon, lat):
    """Units below a place, youngest first, from the regional column of Macrostrat: name, rocks, thickness range in metres. For information; a column stands for a large region."""
    d = get("https://macrostrat.org/api/v2/units", dict(lat=f"{lat:.5f}", lng=f"{lon:.5f}", response="long"))["success"]["data"]; d.sort(key=lambda u: float(u.get("t_age") or 0))
    return [dict(name=u.get("unit_name") or u.get("strat_name_long") or "", rocks=", ".join(x["name"] for x in u.get("lith", [])), min_m=u.get("min_thick"), max_m=u.get("max_thick"), age=f"{float(u.get('t_age') or 0):g} to {float(u.get('b_age') or 0):g} million years") for u in d]

PP1773 = [("Surficial aquifer", 0), ("Yorktown or Upper Floridan confining unit", 1), ("Yorktown or Upper Floridan aquifer", 0), ("Castle Hayne-Pungo River or Middle Floridan confining unit", 1), ("Castle Hayne-Pungo River or Middle Floridan aquifer", 0), ("Beaufort or Gordon confining unit", 1), ("Beaufort or Gordon aquifer", 0),
          ("Peedee or Crouch Branch confining unit", 1), ("Peedee or Crouch Branch aquifer", 0), ("Black Creek or McQueen Branch confining unit", 1), ("Black Creek or McQueen Branch aquifer", 0), ("Upper Cape Fear or Charleston confining unit", 1), ("Upper Cape Fear or Charleston aquifer", 0), ("Lower Cape Fear or Gramling confining unit", 1), ("Lower Cape Fear or Gramling aquifer", 0), ("Lower Cretaceous confining unit and aquifer", 1)]

def _sciencebase(item, name, sub, log=print):
    f = CACHE / sub / name
    if not f.exists():
        u = next(q.get("downloadUri") or q["url"] for q in get(f"https://www.sciencebase.gov/catalog/item/{item}", dict(format="json"))["files"] if q["name"] == name); log(f"  Downloading {name} from USGS ScienceBase, once"); f.parent.mkdir(parents=True, exist_ok=True); t = f.with_suffix(".part"); t.write_bytes(get(u, kind="bytes", timeout=300)); t.rename(f)
    return zipfile.ZipFile(f)

def has_framework(lon, lat): return -84 < lon < -75 and 31.5 < lat < 37                  # the coastal plain of the Carolinas; the grids decide

def geology_framework(bounds, crs, folder, log=print):
    """USGS Professional Paper 1773 (Campbell and Coes, 2010), Atlantic Coastal Plain of North and South Carolina: tops of 16 layers on 2-mile cells, and the
    horizontal conductivity of its calibrated model. Writes framework.tif (one band of top elevations in metres per unit; no value where a unit is missing)."""
    gdal = _gdal()[0]; x, y = (bounds[0] + bounds[2]) / 2, (bounds[1] + bounds[3]) / 2; lon, lat = transform([(x, y)], crs, 4326)[0]
    if not has_framework(lon, lat): raise RuntimeError("No aquifer framework is available here: choose a geologic map")
    Z = _sciencebase("63140610d34e36012efa3849", "pp1773_unit_alt_grid_asciis.zip", "pp1773", log); sp = "ESRI:102733"; nx, ny = (max(2, int(math.ceil((bounds[i + 2] - bounds[i]) / 200))) for i in (0, 1)); X, Y = np.meshgrid(bounds[0] + (np.arange(nx) + .5) * (bounds[2] - bounds[0]) / nx, bounds[1] + (np.arange(ny) + .5) * (bounds[3] - bounds[1]) / ny); P = transform(np.c_[X.ravel(), Y.ravel()], crs, sp); tops = []
    for k in range(1, 17):
        t = Z.read(f"pp1773_lay{k}t_ascii.txt").decode().split("\n"); h = {a.split()[0].lower(): float(a.split()[1]) for a in t[:6]}; a = np.array(" ".join(t[6:]).split(), float).reshape(int(h["nrows"]), int(h["ncols"]))[::-1]; a = np.where(a == h["nodata_value"], np.nan, a); c = h["cellsize"]
        u, w = (P[:, 0] - h["xllcorner"]) / c - .5, (P[:, 1] - h["yllcorner"]) / c - .5; i, j = np.floor(u).astype(int), np.floor(w).astype(int); r = np.zeros(len(P)); s = np.zeros(len(P))
        for dj in (0, 1):                                     # bilinear where the four values exist, else the mean of those that do
            for di in (0, 1):
                ii, jj = i + di, j + dj; ok = (ii >= 0) & (jj >= 0) & (ii < a.shape[1]) & (jj < a.shape[0]); q = np.full(len(P), np.nan); q[ok] = a[jj[ok], ii[ok]]; f = np.abs(1 - di - (u - i)) * np.abs(1 - dj - (w - j)); g = np.isfinite(q); r[g] += (q * f)[g]; s[g] += f[g]
        tops.append(np.where(s > .5, r / np.maximum(s, 1e-9), np.nan).reshape(ny, nx) * .3048)
    tops = np.array(tops)
    if not np.isfinite(tops[1:]).any() or not np.isfinite(tops[0]).any(): raise RuntimeError("The aquifer framework of the Carolinas ends short of this place: choose a geologic map")
    M = _sciencebase("63140610d34e36012efa384b", "model.zip", "pp1773", log); q = transform([(x, y)], crs, sp)[0] - (1157673.785, 405063.993); t = math.radians(42.957964853112); i, j = int((q[0] * math.cos(t) + q[1] * math.sin(t)) // 10560), int(-(-q[0] * math.sin(t) + q[1] * math.cos(t)) // 10560); rows = []
    for k, (name, clay) in enumerate(PP1773):
        if not np.isfinite(tops[k]).any(): continue
        r = rock_row(k + 1, name, "clay, silt" if clay else "sand", "fine sediment" if clay else "coarse sediment", band=k + 1, top_m=round(float(np.nanmedian(tops[k])), 1))
        if 0 <= j < 130 and 0 <= i < 275:
            a = np.array(M.read(f"model/StandardMODFLOW/HK{k + 1}.DAT").split(), float).reshape(130, 276)
            if a[j, 0] != j + 1: raise RuntimeError("The conductivity file of the USGS model has another layout than expected")
            if a[j, i + 1] > 0: r.update(k_m_day=float(f"{a[j, i + 1] * .3048:.3g}"), k_low="", k_high="", source="USGS PP 1773 calibrated model; other values are averages of the rock type")
        rows.append(r)
    save_tif(Path(folder) / "framework.tif", tops, bounds, crs, bands=[f"top of {n}" for n, _ in PP1773]); return rows, str(Path(folder) / "framework.tif")

def bedrock_depth(bounds, crs, folder):
    """Depth to bedrock, m, from SoilGrids 2017 (Shangguan and others), 250 m. Used only below units of hard rock."""
    gdal = _gdal()[0]; nx, ny = (max(2, int(math.ceil((bounds[i + 2] - bounds[i]) / 100))) for i in (0, 1)); a = gdal.Warp("", "/vsicurl/https://files.isric.org/soilgrids/former/2017-03-10/data/BDTICM_M_250m_ll.tif", format="MEM", outputBounds=bounds, width=nx, height=ny, dstSRS=srs(crs).ExportToWkt(), resampleAlg="bilinear", dstNodata=-1e30, outputType=gdal.GDT_Float64).ReadAsArray()[::-1]
    return save_tif(Path(folder) / "bedrock_depth.tif", np.where(a < 0, np.nan, a / 100), bounds, crs)

def geology(source, bounds, crs, folder, log=print):
    """Units and starting properties of a source of GEOLOGY. Writes geology_units.csv (edit it to change properties) and a map; returns dict(source, table, map, bedrock, rows)."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True)
    if source == "none": return dict(source="none", table=None, map=None, bedrock=None, rows=[])
    rows, path = dict(framework=geology_framework, sgmc=geology_sgmc, macrostrat=geology_macrostrat)[source](bounds, crs, folder, log); bed = None
    if any(r["rock_class"] not in LOOSE for r in rows): bed = bedrock_depth(bounds, crs, folder)
    write_table(folder / "geology_units.csv", rows); return dict(source=source, table=str(folder / "geology_units.csv"), map=path, bedrock=bed, rows=rows)

def write_table(path, rows):
    keys = list(dict.fromkeys(k for r in rows for k in r))
    with open(path, "w", newline="") as f: w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(rows)
    return str(path)
def read_table(path):
    def num(v):
        try: return int(v) if v.lstrip("-").isdigit() else float(v)
        except ValueError: return v
    with open(path, newline="") as f: return [{k: num(v or "") for k, v in r.items()} for r in csv.DictReader(f)]

def bed_shares(tops, top, thickness, soil_depth=2.):
    """Share of every model cell in each bed: {unit: [k, ...]}. tops = {unit: elevation of its top}, numbered from the top down, NaN where a bed is missing.
    The first unit reaches up to the soil; every unit ends where the next one starts."""
    one = (-1,) + (1,) * np.ndim(top); b = np.concatenate([[0], np.cumsum(thickness)]); up, lo, dz = b[:-1].reshape(one), b[1:].reshape(one), np.asarray(thickness, float).reshape(one); out, below, first = {}, np.full(np.shape(top), np.inf), min(tops)
    for u in sorted(tops, reverse=True): t = np.asarray(tops[u], float); d = np.maximum(0. if u == first else np.where(np.isfinite(t), top - t, np.inf), soil_depth) * np.ones(np.shape(top)); a = np.minimum(d, below); out[u] = np.clip(np.minimum(lo, below[None]) - np.maximum(up, a[None]), 0, None) / dz; below = a
    return out

def geology_cells(geo, x, y, top, thickness, crs, soil_depth=2.):
    """Share of every model cell in each unit: {unit number: [k, ...]}. What is left of a cell belongs to the soil: above soil_depth and, over hard rock,
    above bedrock. x, y, top have the shape of one layer. Shares keep thin confining beds that are thinner than a model layer."""
    one = (-1,) + (1,) * np.ndim(top); b = np.concatenate([[0], np.cumsum(thickness)]); up, lo, dz = b[:-1].reshape(one), b[1:].reshape(one), np.asarray(thickness, float).reshape(one); rows = read_table(geo["table"]); cut = lambda a, e: np.clip(np.minimum(lo, e) - np.maximum(up, a), 0, None) / dz       # share of a cell between depths a and e
    if geo["source"] == "framework":
        return bed_shares({r["unit"]: sample(geo["map"], x, y, crs, int(r["band"])) for r in rows}, top, thickness, soil_depth)
    gdal, ogr, _ = _gdal(); d = gdal.OpenEx(str(geo["map"]), gdal.OF_VECTOR); L = d.GetLayer(0); X, Y = np.asarray(x, float), np.asarray(y, float); c = max(10., math.sqrt((np.ptp(X) + 1) * (np.ptp(Y) + 1) / 4e6)); x0, y1 = X.min() - 5 * c, Y.max() + 5 * c; nx, ny = int((X.max() - x0) / c) + 6, int((y1 - Y.min()) / c) + 6
    m = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Int32); m.SetGeoTransform((x0, c, 0, y1, 0, -c)); m.SetProjection(srs(crs).ExportToWkt()); gdal.RasterizeLayer(m, [1], L, options=["ATTRIBUTE=unit"]); a = m.ReadAsArray()
    if not a.any(): raise ValueError("The geologic map does not reach the model")
    if (a == 0).any(): a = _nearest(a)      # water and gaps take the nearest unit
    u = a[((y1 - Y) / c).astype(int), ((X - x0) / c).astype(int)]; start = np.full(np.shape(top), float(soil_depth)); hard = np.isin(u, [r["unit"] for r in rows if r["rock_class"] not in LOOSE])
    if geo.get("bedrock") and hard.any(): q = sample(geo["bedrock"], x, y, crs); start = np.where(hard, np.fmax(q, soil_depth), start)
    f = cut(start[None], np.inf); return {int(n): f * (u == n)[None] for n in np.unique(u)}

def rock_factor(shares, table, factor=1.):
    """A calibration factor on the conductivity of the units, kept inside k_low and k_high of each unit: (factor of each cell, standard deviation of ln K).
    k_low and k_high are one standard deviation below and above the mean of the rock type; a unit without them has no limit, and a factor of 10 as its deviation."""
    s = tot = lim = 0.
    for r in read_table(table):
        if r["unit"] in shares:
            f = shares[r["unit"]]; has = all(r[q] not in ("", None) for q in ("k_low", "k_high")); up, dn = (math.log(float(r["k_high"]) / float(r["k_m_day"])), math.log(float(r["k_low"]) / float(r["k_m_day"]))) if has else (math.inf, -math.inf); d = (up - dn) / 2 if has else math.log(10)
            s = s + f * d; tot = tot + f; lim = lim + f * min(max(math.log(factor), dn), up)
    return np.exp(lim + (1 - tot) * math.log(factor)), s

def _nearest(a):
    """Zeros take the value of the nearest other pixel (steps of one pixel)."""
    a = a.copy()
    while (a == 0).any():
        p = np.pad(a, 1)
        for s in (p[1:-1, :-2], p[1:-1, 2:], p[:-2, 1:-1], p[2:, 1:-1]): a = np.where(a == 0, s, a)
    return a

def apply_geology(soil, shares, table, kz_ratio, ss):
    """Put the properties of the units into the soil arrays. In a cell with more than one material, conductivity along the layers is the mean by thickness, across them
    the harmonic mean; porosity and storage are means; residual, alpha and n are those of the thickest. Returns the kz_ratio and ss arrays."""
    rows = {r["unit"]: r for r in read_table(table)}; K = soil["ksat"]; most = np.clip(1 - sum(shares.values()), 0, 1); most[most < 1e-6] = 0; k, res, por, s = most * K, most / (K * kz_ratio), most * soil["por"], most * ss
    for u, f in shares.items():
        r = rows[u]
        if not (r["k_m_day"] > 0 and 0 <= r["residual"] < r["porosity"] < 1 and r["alpha_1_m"] > 0 and r["n"] > 1 and r["ss_1_m"] >= 0 and r["kz_ratio"] > 0): raise ValueError(f"Check the properties of '{r['name']}' in {table}")
        k = k + f * r["k_m_day"]; res = res + f / (r["k_m_day"] * r["kz_ratio"]); por = por + f * r["porosity"]; s = s + f * r["ss_1_m"]; m = f > most
        for a, q in (("thr", "residual"), ("alpha", "alpha_1_m"), ("n", "n")): soil[a] = np.where(m, r[q], soil[a])
        most = np.maximum(most, f)
    soil["ksat"], soil["por"] = k, por; soil["thr"] = np.minimum(soil["thr"], .8 * por); return 1 / (res * k), s

# ------------------------------------------------------------------ weather: daily rows from start to end, both included, millimetres and degrees C
RAIN = [("prism", "PRISM, 4 km", "daily from 1981, from gauges and radar; days end at 7 a.m. Eastern time", 1981), ("gridmet", "gridMET, 4 km", "daily from 1979 to about two days ago", 1979),
        ("daymet", "Daymet, 1 km", "daily from 1980 to the end of last year; no 31 December in leap years", 1980), ("aorc", "NOAA AORC, 1 km hourly", "hourly from 1979; keeps the strength of storms, so runoff is better, with more and slower steps", 1979)]
ETO = [("gridmet", "gridMET grass reference ET", "Penman-Monteith, from temperature, humidity, wind and sun"), ("prism", "Hargreaves from PRISM temperatures", "from temperature alone"), ("daymet", "Hargreaves from Daymet temperatures", "from temperature alone")]
GRIDMET = dict(rain=("pr", "precipitation_amount"), eto=("pet", "daily_mean_reference_evapotranspiration_grass"), tmin=("tmmn", "daily_minimum_temperature"), tmax=("tmmx", "daily_maximum_temperature"))
day = lambda d: d if isinstance(d, dt.date) and not isinstance(d, dt.datetime) else dt.date.fromisoformat(str(d)[:10])
def span(start, end): a, b = day(start), day(end); return [a + dt.timedelta(n) for n in range((b - a).days + 1)]

def end_date(start, end=None, days=None):
    """The last day of a simulation from an end date or a duration in days."""
    a = day(start); b = day(end) if end else a + dt.timedelta(int(days) - 1)
    if b < a: raise ValueError("The simulation ends before it starts")
    return b

def _full(name, D, got):
    miss = [d for d in D if d not in got]
    if miss:
        last = max((d for d in got), default=None); raise RuntimeError(f"{name} has no data for {len(miss)} of the days, the first on {miss[0]}" + (f". Its last day here is {last}" if last else ""))

def gridmet(lon, lat, start, end, what=("rain", "eto", "tmin", "tmax")):
    D = span(start, end); base = "http://thredds.northwestknowledge.net:8080/thredds/"
    def one(k):
        f, v = GRIDMET[k]; f = f"agg_met_{f}_1979_CurrentYear_CONUS.nc"; das = get(f"{base}dodsC/{f}.das", kind="text").split(v + " {")[1].split("}")[0]
        at = lambda n, z: next((float(l.split()[-1].rstrip(";")) for l in das.split("\n") if l.split()[1:2] == [n]), z); s, o = at("scale_factor", 1.), at("add_offset", 0.); unit = next((l.split('"')[1] for l in das.split("\n") if l.split()[1:2] == ["units"]), "")
        t = get(f"{base}ncss/grid/{f}", dict(var=v, latitude=lat, longitude=lon, time_start=str(D[0]), time_end=str(D[-1]), accept="csv"), kind="text", timeout=90); q = {}
        for l in t.strip().split("\n")[1:]:
            p = l.split(","); x = float(p[-1])
            if x < 32767: q[dt.date.fromisoformat(p[0][:10])] = x * s + o - (273.15 if unit == "K" else 0)
        _full("gridMET", D, q); return k, np.array([q[d] for d in D])
    with pool(4) as ex: return dict(date=D, **dict(ex.map(one, what)))

def prism(lon, lat, start, end):
    D = span(start, end); r = get("https://data.rcc-acis.org/GridData", post=dict(loc=f"{lon:.5f},{lat:.5f}", sdate=str(D[0]), edate=str(D[-1]), grid="21", elems="pcpn,maxt,mint"), timeout=90)
    if "data" not in r: raise RuntimeError("PRISM: " + str(r.get("error", "no data")))
    q = {day(x[0]): x[1:] for x in r["data"] if all(isinstance(v, (int, float)) and v > -900 for v in x[1:])}; _full("PRISM", D, q); a = np.array([q[d] for d in D], float); return dict(date=D, rain=a[:, 0] * 25.4, tmax=(a[:, 1] - 32) / 1.8, tmin=(a[:, 2] - 32) / 1.8)

def daymet(lon, lat, start, end):
    D = span(start, end); t = get("https://daymet.ornl.gov/single-pixel/api/data", dict(lat=f"{lat:.5f}", lon=f"{lon:.5f}", vars="prcp,tmax,tmin", start=str(D[0]), end=str(D[-1])), kind="text").split("\n"); n = next(i for i, l in enumerate(t) if l.startswith("year")); h = [c.split(" ")[0] for c in t[n].split(",")]; q = {}
    for l in t[n + 1:]:
        if l.strip(): p = dict(zip(h, map(float, l.split(",")))); q[dt.date(int(p["year"]), 1, 1) + dt.timedelta(int(p["yday"]) - 1)] = (p["prcp"], p["tmax"], p["tmin"])
    for d in D:                                               # Daymet years have 365 days
        if d.month == 12 and d.day == 31 and d not in q and d - dt.timedelta(1) in q: q[d] = (0., *q[d - dt.timedelta(1)][1:])
    _full("Daymet", D, q); a = np.array([q[d] for d in D]); return dict(date=D, rain=a[:, 0], tmax=a[:, 1], tmin=a[:, 2])

def aorc(lon, lat, start, end):
    """Hourly rain of NOAA's Analysis of Record for Calibration. Days are in local standard time. Returns rain (daily) and hourly [day, 24]."""
    gdal = _gdal()[0]; D = span(start, end); shift = int(round(lon / 15)); t0 = dt.datetime.combine(D[0], dt.time()) - dt.timedelta(hours=shift); N = 24 * len(D); T = [t0 + dt.timedelta(hours=n) for n in range(1, N + 1)]        # a value is the rain of the hour before its time
    jobs = []
    for y in sorted({t.year for t in T}):
        h = [int((t - dt.datetime(y, 1, 1)).total_seconds() // 3600) for t in T if t.year == y]; at = next(n for n, t in enumerate(T) if t.year == y); a = h[0]
        while a <= h[-1]: e = min(h[-1] + 1, (a // 144 + 1) * 144); jobs.append((y, a, e - a, at + a - h[0])); a = e
    def one(q):
        y, a, n, at = q
        try: m = gdal.OpenEx(f'ZARR:"/vsicurl/https://noaa-nws-aorc-v1-1-1km.s3.amazonaws.com/{y}.zarr/APCP_surface"', gdal.OF_MULTIDIM_RASTER).GetRootGroup().OpenMDArray("APCP_surface")
        except (RuntimeError, AttributeError): raise RuntimeError(f"AORC has no data for {y}") from None
        size = [d.GetSize() for d in m.GetDimensions()]; j, i = int(round((lat - 20) * 120)), int(round((lon + 130) * 120))
        if a + n > size[0]: raise RuntimeError(f"AORC ends before {D[-1]}")
        if not (0 <= j < size[1] and 0 <= i < size[2]): raise RuntimeError("AORC does not cover this place")
        x = m.ReadAsArray([a, j, i], [n, 1, 1]).ravel().astype(float); return at, np.where(x < 0, np.nan, x * (m.GetScale() or 1))
    H = np.full(N, np.nan); late = [q for q in jobs if q[0] > D[-1].year and N - q[3] <= 12]
    if late: jobs = [q for q in jobs if q not in late]; H[late[0][3]:] = 0          # the last hours of 31 December lie in the file of the next year, which may not exist yet
    with pool(4) as ex:
        for at, x in ex.map(one, jobs): H[at:at + len(x)] = x
    if np.isnan(H).any(): raise RuntimeError(f"AORC has gaps on {np.isnan(H.reshape(-1, 24)).any(1).sum()} of the days")
    return dict(date=D, rain=H.reshape(-1, 24).sum(1), hourly=H.reshape(-1, 24))

def hargreaves(lat, D, tmin, tmax):
    """Reference evapotranspiration, mm/day (Hargreaves and Samani 1985; radiation from FAO-56)."""
    J = np.array([d.timetuple().tm_yday for d in D]); f = math.radians(lat); s = .409 * np.sin(2 * np.pi * J / 365 - 1.39); w = np.arccos(np.clip(-math.tan(f) * np.tan(s), -1, 1)); Ra = 24 * 60 / np.pi * .082 * (1 + .033 * np.cos(2 * np.pi * J / 365)) * (w * math.sin(f) * np.sin(s) + math.cos(f) * np.cos(s) * np.sin(w))
    tmin, tmax = np.minimum(tmin, tmax), np.maximum(tmin, tmax); return np.maximum(0, .0023 * .408 * Ra * ((tmin + tmax) / 2 + 17.8) * np.sqrt(tmax - tmin))

def gauges(lon, lat, start, end, km=40., most=6):
    """Rain gauges with at least 90 % of the days: the nearest `most`, each dict(name, km, rain)."""
    D = span(start, end); p, q = km / 111., km / 111. / math.cos(math.radians(lat)); r = get("https://data.rcc-acis.org/MultiStnData", post=dict(bbox=[lon - q, lat - p, lon + q, lat + p], sdate=str(D[0]), edate=str(D[-1]), elems="pcpn", meta="name,ll"), timeout=90); out = []
    for s in r.get("data", []):
        def num(v): v = str(v[0] if isinstance(v, list) else v).strip(); v = "0" if v == "T" else v.rstrip("AS"); return float(v) * 25.4 if v.replace(".", "", 1).isdigit() else np.nan
        a = np.array([num(v) for v in s["data"]]); ll = s["meta"].get("ll"); 
        if ll is None or len(a) != len(D) or np.isfinite(a).mean() < .9: continue
        d = math.hypot((ll[0] - lon) * 111.2 * math.cos(math.radians(lat)), (ll[1] - lat) * 111.2)
        if d <= km: out.append(dict(name=s["meta"]["name"], km=d, rain=a))
    return sorted(out, key=lambda g: g["km"])[:most]

def compare_rain(lon, lat, start, end, log=print):
    """Every rain product beside the nearby gauges, best match first: dict(rows, gauges, data). The match counts the error of the total and the
    correlation of the days, with a shift of one day allowed since products end their day at different hours. Gauges are also an input of the products."""
    D = span(start, end); f = dict(prism=prism, gridmet=lambda *a: gridmet(*a, what=("rain",)), daymet=daymet, aorc=aorc)
    def one(k):
        try: return k, f[k](lon, lat, start, end)
        except (RuntimeError, ValueError, OSError, KeyError, IndexError) as e: return k, str(e)
    with pool(5) as ex:
        g = ex.submit(lambda: gauges(lon, lat, start, end)); got = dict(ex.map(one, [r[0] for r in RAIN]))
        try: G = g.result()
        except (RuntimeError, OSError): G = []
    rows, ref = [], None
    if G:
        a = np.array([q["rain"] for q in G]); w = 1 / (np.array([q["km"] for q in G]) + 2)[:, None] * np.isfinite(a); ref = np.where(w.sum(0) > 0, (np.nan_to_num(a) * w).sum(0) / np.maximum(w.sum(0), 1e-9), np.nan)
    for k, name, note, _ in RAIN:
        d = got[k]
        if isinstance(d, str): rows.append(dict(key=k, name=name, note=d, total=None, ratio=None, r=None, score=9.)); continue
        r = ratio = None; s = 5.
        if ref is not None and np.nanstd(ref) > 0 and len(D) >= 10 and d["rain"].std() > 0:
            def c(n): x, y = (d["rain"][n:], ref[:len(D) - n]) if n >= 0 else (d["rain"][:n], ref[-n:]); ok = np.isfinite(y); return float(np.corrcoef(x[ok], y[ok])[0, 1]) if ok.sum() > 5 and x[ok].std() > 0 and y[ok].std() > 0 else -1.
            r = max(c(n) for n in (-1, 0, 1)); ok = np.isfinite(ref); ratio = float(d["rain"][ok].sum() / ref[ok].sum()); s = abs(math.log(max(ratio, .01))) + 1 - r
        rows.append(dict(key=k, name=name, note=note, total=float(d["rain"].sum()), ratio=ratio, r=r, score=s))
    rows.sort(key=lambda q: q["score"]); return dict(rows=rows, gauges=G, gauge_total=None if ref is None else float(np.nansum(ref)), data={k: d for k, d in got.items() if not isinstance(d, str)})

def climate(lon, lat, start, end, rain="prism", eto="gridmet", folder=".", data=None, log=print):
    """Daily weather of a place. Writes climate.csv (date, rain_mm, eto_mm, tmin_c, tmax_c), and rain_hourly.csv with AORC. data = what compare_rain has read."""
    lo = {r[0]: r[3] for r in RAIN}[rain]
    if day(start).year < lo: raise ValueError(f"This rain source starts in {lo}")
    D = span(start, end); f = dict(prism=prism, daymet=daymet, aorc=aorc, gridmet=gridmet); data = data or {}; log(f"  Weather from {D[0]} to {D[-1]}, {len(D)} days")
    r = data.get(rain) or f[rain](lon, lat, start, end); e = gridmet(lon, lat, start, end, ("eto", "tmin", "tmax")) if eto == "gridmet" else data.get(eto) or f[eto](lon, lat, start, end)
    E = e["eto"] if eto == "gridmet" else hargreaves(lat, D, e["tmin"], e["tmax"]); folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); p = folder / "climate.csv"
    write_table(p, [dict(date=str(d), rain_mm=round(float(a), 3), eto_mm=round(float(b), 3), tmin_c=round(float(c), 2), tmax_c=round(float(g), 2)) for d, a, b, c, g in zip(D, r["rain"], E, e["tmin"], e["tmax"])]); h = folder / "rain_hourly.csv"; h.unlink(missing_ok=True)
    if "hourly" in r: write_table(h, [dict(date=str(d), **{f"h{n:02d}": round(float(q), 2) for n, q in enumerate(x)}) for d, x in zip(D, r["hourly"])])
    return dict(file=str(p), hourly=str(h) if "hourly" in r else None, rain=rain, eto=eto, start=str(D[0]), end=str(D[-1]), rain_mm=float(r["rain"].sum()), eto_mm=float(E.sum()))

def year_before(lon, lat, start, days=365):
    """Daily weather of the year before the start (gridMET), for the warm-up of a model: rain, eto (mm), tmin, tmax (degrees C)."""
    a = day(start); g = gridmet(lon, lat, a - dt.timedelta(days), a - dt.timedelta(1), ("rain", "eto", "tmin", "tmax")); return {k: np.asarray(g[k], float) for k in ("rain", "eto", "tmin", "tmax")}

def read_climate(path):
    """climate.csv, or your own file with the columns date, rain_mm, eto_mm and, if you like, tmin_c and tmax_c. Days must follow one another."""
    R = read_table(path)
    if not R or not {"date", "rain_mm", "eto_mm"} <= set(R[0]): raise ValueError(f"{path} needs the columns date, rain_mm and eto_mm")
    D = [day(r["date"]) for r in R]
    if any((b - a).days != 1 for a, b in zip(D, D[1:])): raise ValueError(f"{path}: days are missing or out of order")
    col = lambda k: np.array([float(r[k]) if r.get(k, "") != "" else np.nan for r in R]); a = dict(date=D, rain=col("rain_mm"), eto=col("eto_mm"), tmin=col("tmin_c"), tmax=col("tmax_c"))
    if np.isnan(a["rain"]).any() or np.isnan(a["eto"]).any() or (a["rain"] < 0).any(): raise ValueError(f"{path}: rain or reference evapotranspiration is missing on some days")
    return a

def weather_periods(clim, hourly=None, season=None):
    """Stress periods (days, rain m/day, evaporative demand m/day, transpiration demand m/day, mean temperature, number of the day). Demand goes on during rain. With hourly rain, each wet hour is a period."""
    season = np.ones(len(clim["rain"])) if season is None else season; out = []; T = (clim["tmin"] + clim["tmax"]) / 2 if "tmin" in clim else np.full(len(season), np.nan)
    H = None if hourly is None else [[float(r[f"h{n:02d}"]) for n in range(24)] for r in read_table(hourly)]
    for n, (r, e, s) in enumerate(zip(clim["rain"], clim["eto"], season)):
        q = (e / 1000, e * s / 1000, float(T[n]), n)
        if H is None or max(H[n]) <= 0: out.append((1., r / 1000, *q)); continue
        a = 0
        for b in range(1, 25):
            if b == 24 or H[n][a] > 0 or H[n][b] > 0: out.append(((b - a) / 24, H[n][a] * 24 / 1000, *q)); a = b
    return out

# ------------------------------------------------------------------ vegetation and roots
LANDCOVER = [("nlcd", "Annual NLCD, USGS, 30 m", "land cover of the year of the simulation, 1985 to 2025"), ("landfire", "LANDFIRE 2025 vegetation cover, 30 m", "trees, shrubs and herbs with the share of ground they cover")]
ROOT = {"succulent": .72, "deciduous needle-leaf tree": .78, "annual herb": .90, "perennial grass": 1.04, "annual grass": 1.06, "perennial herb": 1.20, "deciduous shrub": 1.76, "evergreen needle-leaf tree": 1.79, "evergreen shrub": 2.07, "deciduous broad-leaf tree": 3.71, "evergreen broad-leaf tree": 6.30}
        # mean of the observed maximum rooting depths, m: Fan and others 2017, as tabulated by Zell and Sanford 2020
_R = lambda *g: round(sum(ROOT[k] for k in g) / len(g), 2)
_T, _E, _S, _G = "deciduous broad-leaf tree", "evergreen needle-leaf tree", "deciduous shrub", "perennial grass"
# class: (name, plants, share of ground with plants, crop factor of the plants, share of transpiration that goes on in winter)
NLCD = {11: ("Open water", (), 0., 1.05, 1.), 12: ("Ice and snow", (), 0., .4, 1.), 21: ("Developed, open space", (_G,), .9, .9, .5), 22: ("Developed, low intensity", (_G,), .65, .9, .5), 23: ("Developed, medium intensity", (_G,), .35, .9, .5), 24: ("Developed, high intensity", (_G,), .1, .9, .5),
        31: ("Barren land", (), .05, 1., 1.), 41: ("Deciduous forest", (_T,), .85, 1., .3), 42: ("Evergreen forest", (_E,), .85, 1., 1.), 43: ("Mixed forest", (_T, _E), .85, 1., .65), 52: ("Shrub", (_S,), .6, .9, .5), 71: ("Grassland", (_G,), .75, .85, .4), 81: ("Pasture and hay", (_G,), .85, .95, .5),
        82: ("Cultivated crops", ("annual herb",), .7, 1.05, .2), 90: ("Woody wetlands", (_T,), .9, 1.1, .4), 95: ("Herbaceous wetlands", ("perennial herb",), .85, 1.15, .4)}

LF = {13: ("Developed, deciduous trees", (_T,), .6, 1., .3), 14: ("Developed, evergreen trees", (_E,), .6, 1., 1.), 15: ("Developed, mixed trees", (_T, _E), .6, 1., .65), 16: ("Developed, grass", (_G,), .8, .9, .5), 17: ("Developed, shrubs", (_S,), .7, .9, .5), 23: NLCD[23], 24: NLCD[24], 25: ("Roads", (_G,), .3, .9, .5)}

# class: (Manning n of overland flow, s/m^(1/3); water that wet leaves hold in summer, mm; share of it in winter)
SURF = {11: (.025, 0., 1.), 12: (.022, 0., 1.), 21: (.04, .4, .8), 22: (.10, .3, .8), 23: (.08, .15, .8), 24: (.15, .05, .8), 31: (.0275, 0., 1.), 41: (.16, 1.1, .6), 42: (.18, 1.4, 1.), 43: (.17, 1.2, .8), 52: (.10, .8, .6), 71: (.035, .5, .6), 81: (.0325, .6, .6), 82: (.0375, .7, .2), 90: (.12, 1.1, .6), 95: (.07, .7, .5)}
def surface_of(source, code):
    """Roughness and leaf storage of a land cover class. Roughness by NLCD class: table of the GRASS GIS wiki. Leaf storage: middle of the values compiled in the supplement of hess-2022-155."""
    code = int(code)
    if source == "nlcd": return SURF.get(code, (.05, .4, .8))
    if 110 <= code < 400: g, p = code // 100, code % 100 + 5; n, c, w = (SURF[43], SURF[52], SURF[71])[g - 1]; return n, round(c * min(1., p / 80), 2), w
    return {11: SURF[11], 12: SURF[12], 13: (.16, .8, .6), 14: (.18, 1., 1.), 15: (.17, .9, .8), 16: SURF[21], 17: (.10, .6, .6), 23: SURF[23], 24: SURF[24], 25: (.02, .1, .8), 31: SURF[31], 32: SURF[31], 100: SURF[31]}.get(code, SURF[22] if 13 <= code < 30 else SURF[82] if 60 <= code < 90 else (.05, .4, .8))

def landcover(source, bounds, crs, folder, year=2025, log=print):
    """Land cover map and its table of plant properties. Writes landcover.tif and landcover_classes.csv (edit it to change properties)."""
    gdal = _gdal()[0]; b = to_box(bounds, crs, 5070); b = [math.floor(b[0] / 30) * 30 - 60, math.floor(b[1] / 30) * 30 - 60, math.ceil(b[2] / 30) * 30 + 60, math.ceil(b[3] / 30) * 30 + 60]; w, h = int((b[2] - b[0]) / 30), int((b[3] - b[1]) / 30); year = min(2025, max(1985, int(year))); box = ",".join(f"{v:.0f}" for v in b)
    if max(w, h) > 8000: k = max(w, h) / 8000; w, h = int(w / k), int(h / k)
    if source == "nlcd": q = get("https://dmsdata.cr.usgs.gov/geoserver/mrlc_Land-Cover-Native_conus_year_data/wcs", dict(service="WCS", version="1.0.0", request="GetCoverage", coverage="Land-Cover-Native_conus_year_data", crs="EPSG:5070", bbox=box, width=w, height=h, format="GeoTIFF", time=f"{year}-01-01T00:00:00.000Z"), kind="bytes", timeout=120)
    elif source == "landfire": year = 2025; q = get("https://lfps.usgs.gov/arcgis/rest/services/Landfire_LF2025/LF2025_EVC_CONUS/ImageServer/exportImage", dict(bbox=box, bboxSR=5070, imageSR=5070, size=f"{w},{h}", format="tiff", pixelType="S16", interpolation="RSP_NearestNeighbor", f="image"), kind="bytes", timeout=120)
    else: raise ValueError(f"Unknown land cover source '{source}'")
    if q[:2] not in (b"II", b"MM"): raise RuntimeError("The land cover service answers with an error. Try again later or choose the other source")
    nx, ny = (max(2, int(math.ceil((bounds[i + 2] - bounds[i]) / 15))) for i in (0, 1)); gdal.FileFromMemBuffer("/vsimem/lc.tif", q); a = gdal.Warp("", "/vsimem/lc.tif", format="MEM", outputBounds=bounds, width=nx, height=ny, dstSRS=srs(crs).ExportToWkt(), resampleAlg="near", dstNodata=-9999, outputType=gdal.GDT_Float64).ReadAsArray(); gdal.Unlink("/vsimem/lc.tif"); a[a < 1] = -9999
    if source == "landfire":                                  # 110-199 tree, 210-299 shrub, 310-399 herb cover in percent: to classes of ten percent
        c = a.astype(int); g, p = c // 100, c % 100; a = np.where((g >= 1) & (g <= 3) & (p >= 10), g * 100 + p // 10 * 10, a)
    known = lambda c: c in NLCD if source == "nlcd" else True; codes, n = np.unique(a[a > 0].astype(int), return_counts=True); rows = []
    if not len(codes): raise RuntimeError("The land cover map has no data here")
    for c, m in zip(codes.tolist(), n.tolist()):
        c = int(c)
        if source == "nlcd": name, plants, cover, kc, winter = NLCD.get(c, ("Unknown", (_G,), .5, .9, .5))
        elif c >= 110 and c < 400: g, p = c // 100, c % 100 + 5; name, plants, kc, winter = (("Trees", (_T, _E), 1., .65), ("Shrubs", (_S,), .9, .5), ("Herbs and grass", (_G,), .85, .4))[g - 1]; name += f", {p - 5}-{p + 4} % cover"; cover = p / 100
        else: name, plants, cover, kc, winter = NLCD[11] if c == 11 else NLCD[12] if c == 12 else NLCD[31] if c in (31, 32, 100) else LF[c] if c in LF else NLCD[22] if 13 <= c < 30 else NLCD[82] if 60 <= c < 90 else ("Other", (_G,), .5, .9, .5)
        rough, leaf, bare = surface_of(source, c); rows.append(dict(code=c, name=name, share_percent=round(100 * m / int(n.sum()), 1), plants=" and ".join(plants), root_depth_m=_R(*plants) if plants else 0., plant_cover=cover, crop_factor=kc, winter_share=winter, manning_n=rough, canopy_mm=leaf, canopy_winter=bare))
    folder = Path(folder); f = save_tif(folder / "landcover.tif", np.where(a > 0, a, np.nan)[::-1], bounds, crs); write_table(folder / "landcover_classes.csv", rows); return dict(source=source, year=year, map=f, table=str(folder / "landcover_classes.csv"), rows=rows)

def vegetation_maps(veg, bounds, crs, shape, root_limit=None):
    """Rooting depth (m), and the factors that turn reference evapotranspiration into the demand of plants and of bare soil, on a grid."""
    gdal = _gdal()[0]; a = gdal.Warp("", str(veg["map"]), format="MEM", outputBounds=bounds, width=shape[1], height=shape[0], dstSRS=srs(crs).ExportToWkt(), resampleAlg="near", dstNodata=-9999, outputType=gdal.GDT_Float64).ReadAsArray()[::-1]; R = read_table(veg["table"]); rd, pt, pe = (np.full(shape, np.nan) for _ in range(3))
    for r in R:
        if not (0 <= r["plant_cover"] <= 1 and 0 <= r["root_depth_m"] < 60 and 0 <= r["crop_factor"] < 3 and 0 <= r["winter_share"] <= 1): raise ValueError(f"Check the plant properties of '{r['name']}' in {veg['table']}")
        m = a == r["code"]; rd[m] = r["root_depth_m"]; pt[m] = r["crop_factor"] * r["plant_cover"]; pe[m] = r["crop_factor"] * (1 - r["plant_cover"])
    from vs3dt_tools import _fill
    rd, pt, pe = (_fill(q) for q in (rd, pt, pe))
    if root_limit is not None: rd = np.fmin(rd, root_limit)
    return rd, pt, pe

def surface_maps(veg, bounds, crs, shape):
    """Manning roughness of the land, and the water that wet leaves hold in summer (m), on a grid."""
    gdal = _gdal()[0]; a = gdal.Warp("", str(veg["map"]), format="MEM", outputBounds=bounds, width=shape[1], height=shape[0], dstSRS=srs(crs).ExportToWkt(), resampleAlg="near", dstNodata=-9999, outputType=gdal.GDT_Float64).ReadAsArray()[::-1]; n, c = (np.full(shape, np.nan) for _ in range(2))
    for r in _leaves(veg):
        if not (.005 <= r["manning_n"] <= 2 and 0 <= r["canopy_mm"] < 20 and 0 <= r["canopy_winter"] <= 1): raise ValueError(f"Check the roughness and leaf storage of '{r['name']}' in {veg['table']}")
        m = a == r["code"]; n[m] = r["manning_n"]; c[m] = r["canopy_mm"] / 1000
    from vs3dt_tools import _fill
    return _fill(n), _fill(c)
def _leaves(veg):                                            # tables of version 1.2 lack the last three columns
    return [{**dict(zip(("manning_n", "canopy_mm", "canopy_winter"), surface_of(veg["source"], r["code"]))), **r} for r in read_table(veg["table"])]

def canopy_season(veg, clim):
    """Share of the summer leaf storage on each day, averaged over the land cover."""
    R = _leaves(veg); w = np.array([r["share_percent"] * r["canopy_mm"] for r in R]); q = np.array([r["canopy_winter"] for r in R]); g = _green(clim)
    return np.ones(len(clim["eto"])) if g is None or w.sum() == 0 else (w[:, None] * (q[:, None] + (1 - q[:, None]) * g[None])).sum(0) / w.sum()

def interception(clim, leaf_mm, demand, melt_mm=3.):
    """Daily count of leaves and snow, as in the model: mean evaporation from wet leaves (mm/day), and the snow on the ground at the end (mm).
    leaf_mm = leaf storage and demand = evaporative demand of the plants, mm/day, both by day."""
    t = (clim["tmin"] + clim["tmax"]) / 2; t = np.where(np.isfinite(t), t, 20.); can = snow = loss = 0.
    for p, c, e, q in zip(clim["rain"], np.broadcast_to(leaf_mm, len(t)), np.broadcast_to(demand, len(t)), t): f = min(1., max(0., (2 - q) / 2)); snow += f * p; snow -= min(snow, melt_mm * max(q, 0.)); keep = min(can + (1 - f) * p, c); ev = min(keep, e); can = keep - ev; loss += ev
    return loss / len(t), snow

def _green(clim):                                            # 0 at a 30-day mean temperature of 4 degrees C, 1 at 12 (assumed)
    t = (clim["tmin"] + clim["tmax"]) / 2
    if np.isnan(t).any(): return None
    c = np.cumsum(np.r_[0, t]); n = np.arange(1, len(t) + 1); a = np.maximum(0, n - 30); return np.clip(((c[n] - c[a]) / (n - a) - 4) / 8, 0, 1)

def season(veg, clim):
    """Share of the full transpiration demand on each day: from the winter share at a 30-day mean temperature of 4 degrees C to 1 at 12 degrees C (assumed), averaged over the land cover."""
    t = clim["eto"]; g = _green(clim)
    if g is None: return np.ones(len(t))
    R = read_table(veg["table"]); w = np.array([r["share_percent"] * r["crop_factor"] * r["plant_cover"] for r in R]); q = np.array([r["winter_share"] for r in R])
    return np.ones(len(t)) if w.sum() == 0 else (w[:, None] * (q[:, None] + (1 - q[:, None]) * g[None])).sum(0) / w.sum()

# ------------------------------------------------------------------ roads over streams: culverts
TIGER = "https://tigerweb.geo.census.gov/arcgis/rest/services/TIGERweb/Transportation/MapServer/"
NBI = "https://services.arcgis.com/xOi1kZaI0eWDREZv/arcgis/rest/services/NTAD_National_Bridge_Inventory/FeatureServer/0/query"
ROADS = ("S1100", "S1200", "S1400", "S1630", "S1640", "R1011")        # highways, streets, ramps, service roads and railroads; not private drives, alleys and tracks

def _barrier(z, side, near):
    """Height of the bank between the lowest places on the two sides of a road, on a small piece of a DEM, and the higher of these two places.
    Water takes the path with the lowest crest, so the exact place of the road does not matter."""
    from heapq import heapify, heappop, heappush
    ok = np.isfinite(z); a, b = (np.where(ok & (side == s) & ~near, z, np.inf) for s in (-1, 1))
    if not np.isfinite(a).any() or not np.isfinite(b).any(): return None
    i, j = np.unravel_index(np.argmin(a), z.shape), np.unravel_index(np.argmin(b), z.shape); best = np.full(z.shape, np.inf); best[i] = z[i]; H = [(z[i], i)]; heapify(H)
    while H:
        e, (r, c) = heappop(H)
        if (r, c) == tuple(j): break
        if e > best[r, c]: continue
        for m, n in ((r + 1, c), (r - 1, c), (r, c + 1), (r, c - 1), (r + 1, c + 1), (r + 1, c - 1), (r - 1, c + 1), (r - 1, c - 1)):
            if 0 <= m < z.shape[0] and 0 <= n < z.shape[1] and ok[m, n] and max(e, z[m, n]) < best[m, n]: best[m, n] = max(e, z[m, n]); heappush(H, (best[m, n], (m, n)))
    low = max(z[i], z[j]); return float(best[j] - low), float(low)

def road_crossings(streams, bounds, crs, least=.3, reach=150., dem="/vsicurl/" + NED13, log=print):
    """Places where roads and railroads cross streams, and whether the elevations still hold the road there.
    streams = lines in metres. National elevation models leave out bridges but keep the fill over culverts, so the fill is measured in the 10 m model at
    each place: where a bank of at least `least` metres stands in the way of the water, there is a culvert, unless the National Bridge Inventory has a bridge there.
    Returns dicts: x, y, road, fill_m, kind ("culvert", "bridge" or "open": nothing in the way), span_m and high_m from the inventory where it has the culvert."""
    from shapely import STRtree
    from shapely.geometry import LineString, Point
    gdal = _gdal()[0]; box = to_box(bounds, crs, 4326); env = dict(geometry=",".join(f"{v:.5f}" for v in box), geometryType="esriGeometryEnvelope", inSR=4326, outSR=4326, f="json"); lines = []
    def tiles(n): x, y = np.linspace(box[0], box[2], n + 1), np.linspace(box[1], box[3], n + 1); return [(x[i], y[j], x[i + 1], y[j + 1]) for i in range(n) for j in range(n)]
    def ask(url, b, **k):
        r = get(url, {**env, "geometry": ",".join(f"{v:.5f}" for v in b), **k}, timeout=180)
        if "features" not in r: raise RuntimeError(f"{url.split('/')[2]}: {r.get('error', 'no data')}")
        return r["features"]
    n = max(1, int(math.ceil((box[2] - box[0]) / .5))); status("Reading roads")
    with pool(4) as ex: got = [f for q in ex.map(lambda a: ask(f"{TIGER}{a[0]}/query", a[1], outFields="OID,MTFCC,NAME", returnGeometry="true"), [(k, t) for k in (2, 6, 8, 9) for t in tiles(n)]) for f in q]
    got = list({(f["attributes"].get("OID"), json.dumps(f["geometry"])[:200]): f for f in got if f["attributes"]["MTFCC"] in ROADS and f.get("geometry")}.values()); paths = [(np.array(p), f["attributes"]["NAME"] or "road") for f in got for p in f["geometry"]["paths"] if len(p) > 1]
    if not paths: return []
    xy = transform(np.concatenate([p for p, _ in paths]), 4326, crs); e = np.cumsum([len(p) for p, _ in paths])[:-1]; road = [LineString(q) for q in np.split(xy, e)]; T = STRtree(road); hits = []
    for m, l in enumerate(streams):
        for k in T.query(l, predicate="intersects"):
            g = l.intersection(road[k]); hits += [(p.x, p.y, int(k)) for p in (getattr(g, "geoms", None) or [g]) if p.geom_type == "Point"]
    out = []
    for x, y, k in sorted(hits, key=lambda h: -road[h[2]].length):                       # the two sides of a highway, or a winding stream, are one crossing
        if all(math.hypot(x - q["x"], y - q["y"]) > 100 for q in out): s = road[k].project(Point(x, y)); a, b = road[k].interpolate(max(0, s - 40)), road[k].interpolate(s + 40); out.append(dict(x=x, y=y, road=paths[k][1], way=math.atan2(b.y - a.y, b.x - a.x)))
    log(f"  {len(got):,} roads cross the streams at {len(out)} places")
    if not out: return []
    try: B = [f for q in tiles(n) for f in ask(NBI, q, outFields="STRUCTURE_TYPE_043B,STRUCTURE_LEN_MT_049,MAX_SPAN_LEN_MT_048,MAIN_UNIT_SPANS_045", returnGeometry="true") if f.get("geometry")]
    except (RuntimeError, OSError): B = []; log("  The National Bridge Inventory does not answer: the elevations alone decide")
    bxy = transform([(f["geometry"]["x"], f["geometry"]["y"]) for f in B], 4326, crs) if B else np.zeros((0, 2)); near = threading.local(); LL = transform([(q["x"], q["y"]) for q in out], crs, NAD83)
    def look(n):
        q = out[n]
        if not hasattr(near, "d"): near.d = gdal.Open(dem)
        d = near.d; g = d.GetGeoTransform(); lon, lat = LL[n]; my = 111200.; mx = my * math.cos(math.radians(lat)); i, j = (lon - g[0]) / g[1], (lat - g[3]) / g[5]; ri, rj = int(reach / abs(g[1]) / mx) + 1, int(reach / abs(g[5]) / my) + 1; i0, j0 = int(i) - ri, int(j) - rj
        if i0 < 0 or j0 < 0 or i0 + 2 * ri + 1 > d.RasterXSize or j0 + 2 * rj + 1 > d.RasterYSize: return None
        z = d.GetRasterBand(1).ReadAsArray(i0, j0, 2 * ri + 1, 2 * rj + 1).astype(float); z[z < -1000] = np.nan; X, Y = np.meshgrid((np.arange(z.shape[1]) + i0 + .5 - i) * g[1] * mx, (np.arange(z.shape[0]) + j0 + .5 - j) * g[5] * my); z[np.hypot(X, Y) > reach] = np.nan
        c = math.cos(q["way"]) * Y - math.sin(q["way"]) * X; return _barrier(z, np.sign(c), np.abs(c) < 15)
    with pool(8) as ex:
        R = []
        for n, r in enumerate(ex.map(look, range(len(out)))): R.append(r); status(f"Looking for road fill, place {n + 1} of {len(out)}")
    for q, r in zip(out, R):
        q["fill_m"] = round(r[0], 2) if r else None; q["bed_m"] = round(r[1], 2) if r else None; q["span_m"] = q["high_m"] = None; q["kind"] = "culvert" if r and r[0] >= least else "open"; q.pop("way")
        if len(B):
            far = np.hypot(bxy[:, 0] - q["x"], bxy[:, 1] - q["y"]); k = int(far.argmin())
            if far[k] < 120:
                a = B[k]["attributes"]
                if str(a["STRUCTURE_TYPE_043B"]) == "19": q["span_m"] = float(a["STRUCTURE_LEN_MT_049"] or 0) or None; q["high_m"] = min(3., float(a["MAX_SPAN_LEN_MT_048"] or 0)) or None
                else: q["kind"] = "bridge"
    return out

def culvert_sizes(rows, drained, width=(1.29, .41), high=1.2, coefficient=.65):
    """Width and height of the opening of each culvert. Where the bridge inventory does not have it, the opening is as wide as the stream, and `high` metres
    high or as high as the fill allows: an assumption, to be replaced by surveyed sizes. drained = km2 above each place."""
    for q, a in zip(rows, drained):
        q["drained_km2"] = round(float(a), 2); q["source"] = "bridge inventory" if q.get("span_m") else "assumed"; q["width_m"] = round(q["span_m"] or max(.6, width[0] * max(a, .01) ** width[1]), 2); q["height_m"] = round(q["high_m"] or max(.45, min(high, (q["fill_m"] or high) - .2)), 2); q["coefficient"] = coefficient
    return rows

# ------------------------------------------------------------------ streamflow measured by the USGS
NWIS = "https://waterservices.usgs.gov/nwis/"
CFS = .3048 ** 3
def _rdb(text): L = [l.split("\t") for l in text.split("\n") if l and l[0] != "#"]; return [dict(zip(L[0], r)) for r in L[2:]] if len(L) > 2 else []

def gauge_sites(sites):
    """The entries of USGS stations in the site file, by their numbers."""
    out = []
    for i in range(0, len(sites), 80): out += _rdb(get(NWIS + "site/", dict(format="rdb", sites=",".join(sites[i:i + 80]), siteOutput="expanded"), kind="text", timeout=90))
    return [r for r in out if r["site_tp_cd"].startswith("ST")]
def gauge_place(shed, crs, r, reach=500.):
    """A USGS station on the streams of a watershed. use = it lies there on a stream that drains nearly the area that the USGS gives; x, y = that place on the model's stream."""
    from shapely.geometry import Point
    B = shed["boundary"]; dx = float(shed["x"][1] - shed["x"][0]); o = Point(*shed["outlet"])
    x, y = transform([(float(r["dec_long_va"]), float(r["dec_lat_va"]))], 4326, crs)[0]; a = r.get("drain_area_va") or r.get("contrib_drain_area_va"); a = float(a) * 2.589988 if a else None; g = dict(site=r["site_no"], name=r["station_nm"].strip(), lonlat=(float(r["dec_long_va"]), float(r["dec_lat_va"])), at=(float(x), float(y)), area_km2=a, km=float(o.distance(Point(x, y)) / 1000), inside=bool(B.buffer(reach).contains(Point(x, y))), use=False)
    i, j = np.abs(shed["x"] - x).argmin(), np.abs(shed["y"] - y).argmin(); n = int(reach // dx) + 1; w = (slice(max(0, j - n), j + n + 1), slice(max(0, i - n), i + n + 1)); A = np.where(shed["mask"][w], shed["drained_km2"][w], 0.)
    if g["inside"] and A.size and A.max() > 0:
        X, Y = np.meshgrid(shed["x"][w[1]], shed["y"][w[0]]); far = np.hypot(X - x, Y - y); fit = np.where((A > 0) & (far <= reach), np.abs(np.log(np.maximum(A, 1e-9) / a)) if a else -A, np.inf); m = np.unravel_index(np.argmin(np.where(fit <= fit.min() + .02, far, np.inf)), A.shape)
        g.update(x=float(X[m]), y=float(Y[m]), model_km2=float(A[m]), use=bool(np.isfinite(fit[m])) and (a is None or .75 < A[m] / a < 1.33))
    return g
def stream_gauges(shed, crs, start, end, km=40., reach=500.):
    """USGS gauges with streamflow between two dates, in and around a watershed (the result of ww.delineate), as a list of dicts, the best for a comparison first.
    use = it lies in the watershed on a stream of the model that drains nearly the area that the USGS gives. x, y = that place on the model's stream."""
    B = shed["boundary"]; b = B.buffer(km * 1000).bounds; q = to_box(b, crs, 4326)
    try: R = _rdb(get(NWIS + "site/", dict(format="rdb", bBox=",".join(f"{v:.5f}" for v in q), siteType="ST", siteOutput="expanded", hasDataTypeCd="dv,iv", parameterCd="00060", startDT=str(day(start)), endDT=str(day(end))), kind="text", timeout=90))
    except __import__("requests").HTTPError as e:
        if e.response is not None and e.response.status_code == 404: return []       # the service says so when there are none
        raise
    out = [gauge_place(shed, crs, r, reach) for r in {r["site_no"]: r for r in R}.values()]
    return sorted(out, key=lambda g: (not g["use"], -(g.get("model_km2") or 0) if g["use"] else g["km"]))

def gauge_flow(site, start, end, file=None):
    """Daily mean streamflow of a USGS gauge, m3/s, as (days, flow), NaN where it is missing. From the daily values, or else the mean of the readings of the day
    (at least half of them). With a file, the values are kept there (date, flow_m3_s, status) and not read again."""
    D = span(start, end); q = {}; f = Path(file) if file else None
    if f and f.exists():
        R = read_table(f)
        if R and str(R[0]["date"]) <= str(D[0]) and str(R[-1]["date"]) >= str(D[-1]) and str(R[0].get("site")) .zfill(8) == str(site): q = {day(r["date"]): (float(r["flow_m3_s"]) if r["flow_m3_s"] != "" else np.nan) for r in R}; return D, np.array([q.get(d, np.nan) for d in D])
    def ask(kind, a, b, **k):
        try: return _rdb(get(NWIS + kind + "/", dict(format="rdb", sites=site, parameterCd="00060", startDT=a, endDT=b, **k), kind="text", timeout=120))
        except __import__("requests").HTTPError as e:
            if e.response is not None and e.response.status_code == 404: return []
            raise
    def values(r):
        for k in r:
            if k.endswith("_00060") or k.endswith("_00060_00003"):
                try: v = float(r[k])
                except (TypeError, ValueError): continue
                if v > -99999: return v * CFS, (r.get(k + "_cd") or "?")[0]
    for r in ask("dv", str(D[0]), str(D[-1]), statCd="00003"):
        v = values(r)
        if v: q[day(r["datetime"])] = v
    if sum(d in q for d in D) < .9 * len(D):
        y = sorted({d.year for d in D if d not in q}); T = {}
        with pool(4) as ex: parts = list(ex.map(lambda n: ask("iv", max(str(D[0]), f"{n}-01-01"), min(str(D[-1]), f"{n}-12-31")), y))
        for r in (r for p in parts for r in p):
            v = values(r)
            if v: t = dt.datetime.fromisoformat(r["datetime"]); T.setdefault((t - dt.timedelta(hours=r["tz_cd"].endswith("DT"))).date(), []).append(v)
        most = np.median([len(v) for v in T.values()]) if T else 0
        for d, v in T.items():
            if d not in q and len(v) >= most / 2: q[d] = (float(np.mean([a for a, _ in v])), "P" if any(c == "P" for _, c in v) else "A")
    if f and q: f.parent.mkdir(parents=True, exist_ok=True); write_table(f, [dict(date=str(d), flow_m3_s=round(q[d][0], 4) if d in q else "", status=q[d][1] if d in q else "", site=site) for d in D])
    return D, np.array([q[d][0] if d in q else np.nan for d in D])

def fit(model, seen):
    """How well daily flows agree: kge (Kling-Gupta, 2009), nse (Nash-Sutcliffe), log_nse (low flows), r, spread and volume (model / measured)."""
    m, o = np.asarray(model, float), np.asarray(seen, float); k = np.isfinite(o) & np.isfinite(m); m, o = m[k], o[k]
    if len(o) < 10 or o.std() == 0 or o.mean() <= 0: return None
    r = float(np.corrcoef(m, o)[0, 1]) if m.std() > 0 else 0.; a, b = float(m.std() / o.std()), float(m.mean() / o.mean()); e = .01 * o.mean(); lm, lo = np.log(np.maximum(m, 0) + e), np.log(np.maximum(o, 0) + e)
    return dict(kge=1 - math.sqrt((r - 1) ** 2 + (a - 1) ** 2 + (b - 1) ** 2), nse=float(1 - ((m - o) ** 2).sum() / ((o - o.mean()) ** 2).sum()), log_nse=float(1 - ((lm - lo) ** 2).sum() / ((lo - lo.mean()) ** 2).sum()), r=r, spread=a, volume=b, days=len(o))

# ------------------------------------------------------------------ the setup file of the guided setup
def save_setup(folder, s):
    """setup.json in a run folder. Paths inside the folder are kept relative, so that it can be moved."""
    folder = Path(folder).resolve(); folder.mkdir(parents=True, exist_ok=True)
    def rel(v):
        if isinstance(v, dict): return {k: rel(q) for k, q in v.items() if k != "rows"}
        if isinstance(v, (list, tuple)): return [rel(q) for q in v]
        if isinstance(v, np.generic): return v.item()
        if isinstance(v, (str, Path)) and str(v).startswith(str(folder) + os.sep): return Path(v).relative_to(folder).as_posix()          # the same on every system, so that a model can move
        return str(v) if isinstance(v, (Path, dt.date)) else v
    (folder / "setup.json").write_text(json.dumps(rel(s), indent=2)); return str(folder / "setup.json")
def saved_models(runs):
    """Run folders of the guided setup that hold at least a watershed: [(name, what they hold), ...], newest first."""
    out = []
    for f in Path(runs).glob("*/data/dem.tif"):
        d = f.parent
        if not (d / "watershed.gpkg").exists(): continue
        has = [n for n, q in (("geology", "geology/geology_units.csv"), ("weather", "climate/climate.csv"), ("vegetation", "vegetation/landcover_classes.csv")) if (d / q).exists()]; out.append((max(q.stat().st_mtime for q in [f, d / "watershed.gpkg", *d.glob("*/*.csv")]), d.parent.name, ", ".join(["watershed"] + has)))
    return [q[1:] for q in sorted(out, reverse=True)]

def resume_setup(folder, log=print):
    """The state of the guided setup from a run folder, so that data that are there are not read again. Uses setup.json; without it, or for steps that it
    lacks, the files in data/ themselves. Returns (state, {step: line of text})."""
    from shapely import wkb
    gdal, ogr, _ = _gdal(); folder = Path(folder).resolve(); D = folder / "data"; s = load_setup(folder) if (folder / "setup.json").exists() else {}; known = bool(s); s.pop("folder", None); steps = dict(s.pop("steps", None) or {}); half = s.pop("unfinished", None); had = bool(steps)
    if known and not half and not s.get("channels"): s["channels"] = dict(side=None, usgs=True, file=None)      # a finished model of before version 1.6 keeps its rectangular streams
    s["name"] = folder.name; s["dem"] = str(D / "dem.tif")
    d = gdal.Open(s["dem"]); g = d.GetGeoTransform(); b = (g[0], g[3] + g[5] * d.RasterYSize, g[0] + g[1] * d.RasterXSize, g[3]); G = gdal.OpenEx(str(D / "watershed.gpkg"), gdal.OF_VECTOR); crs = s.get("crs") or d.GetProjection()
    def layer(n): L = G.GetLayerByName(n); L.ResetReading(); return [(wkb.loads(bytes(f.GetGeometryRef().ExportToWkb())), f["value"]) for f in L]
    def names(n): L = G.GetLayerByName(n); L.ResetReading(); return [f["name"] or "" for f in L] if L.GetLayerDefn().GetFieldIndex("name") >= 0 else None
    (edge, area), (out, _) = layer("boundary")[0], layer("outlet")[0]; w = dict(boundary=edge, area_km2=float(area), outlet=(out.x, out.y), streams=[q[0] for q in layer("streams")], crs=crs, bounds=b, dem=s["dem"], dem_cell=abs(g[1]), dem_source=s.get("dem_source") or f"the saved elevation model ({abs(g[1]):g} m)", moved_m=0., touches_edge=False, outlets=[(q[0].x, q[0].y) for q in layer("outlet")])
    if names("streams") is not None: w.update(names=names("streams"), outlet_names=names("outlet"), stream=names("boundary")[0], official=s.get("stream_official") or "")
    x, y = np.linspace(b[0], b[2], 402)[1:-1], np.linspace(b[1], b[3], 402)[1:-1]; X, Y = np.meshgrid(x, y); import shapely; q = shapely.contains_xy(edge, X, Y); z = sample(s["dem"], X[q], Y[q], crs); w["relief_m"] = float(np.ptp(np.nanpercentile(z, [2, 98]))) if np.isfinite(z).any() else 0.
    s["shed"] = w; s["dem_source"] = w["dem_source"]
    if not s.get("lonlat"): s["lonlat"] = [round(float(v), 6) for v in transform([w["outlet"]], crs, 4326)[0]]; s["snap_run"] = 1.      # the point is on the stream already
    s["lonlat"] = tuple(s["lonlat"]); lat, lon = s["lonlat"][::-1]; steps.setdefault("outlet", f"{lat:.5f}, {lon:.5f}"); steps.setdefault("elevation", f"{w['area_km2']:.2f} km\u00b2, {w['dem_source']}")
    new = lambda p: p.exists() and p.stat().st_mtime >= (D / "dem.tif").stat().st_mtime - 2        # files that setup.json does not name; older than the elevation, they belong to another watershed
    if not s.get("soils"): k = next((q[0] for q in SOILS if list(D.glob(f"{q[0]}_*.npz"))), "polaris"); s["soils"] = k
    if known and not had and not s.get("geology"): steps["geology"] = "no geology"       # a finished setup of an older version
    t = D / "geology/geology_units.csv"
    if s.get("geology"): ok = all(Path(s["geology"][k]).exists() for k in ("table", "map"))
    else:
        ok = "geology" not in steps and new(t); m = D / "geology/framework.tif" if (D / "geology/framework.tif").exists() and new(D / "geology/framework.tif") else D / "geology/geology.gpkg"; ok = ok and m.exists(); bed = D / "geology/bedrock_depth.tif"
        if ok: s["geology"] = dict(source="framework" if m.suffix == ".tif" else "sgmc" if any(str(r["name"]).endswith(")") for r in read_table(t)) else "macrostrat", table=str(t), map=str(m), bedrock=str(bed) if m.suffix != ".tif" and new(bed) else None)
    if s.get("geology"):
        if ok: s["geology"]["rows"] = read_table(s["geology"]["table"]); steps.setdefault("geology", f"{len(s['geology']['rows'])} units, {dict((q[0], q[1]) for q in GEOLOGY)[s['geology']['source']]}")
        else: s["geology"] = None; steps.pop("geology", None)
    f = Path(s["climate"]["file"]) if s.get("climate") else D / "climate/climate.csv"; c = None
    if f.exists() and (s.get("climate") or new(f)):
        try: c = read_climate(f)
        except ValueError as e: log(f"  {e}")
    if c is None: s["climate"] = s["dates"] = None; steps.pop("weather", None)
    else:
        h = f.with_name("rain_hourly.csv"); k = s.get("climate") or dict(file=str(f), hourly=str(h) if h.exists() else None, rain="saved file", eto="saved file"); k.update(start=str(c["date"][0]), end=str(c["date"][-1]), rain_mm=float(c["rain"].sum()), eto_mm=float(c["eto"].sum())); s["climate"] = k; s["dates"] = (k["start"], k["end"]); steps.setdefault("weather", f"{k['start']} to {k['end']}, {k['rain']}, rain {k['rain_mm']:.0f} mm")
    t, m, r = (D / "vegetation" / n for n in ("landcover_classes.csv", "landcover.tif", "root_limit.tif"))
    if not s.get("vegetation") and new(t) and new(m) and c is not None: R = read_table(t); s["vegetation"] = dict(source="landfire" if any(q["code"] >= 100 or q["code"] in LF and q["code"] not in NLCD for q in R) else "nlcd", year=min(2025, max(1985, int(s["dates"][0][:4]))), map=str(m), table=str(t), **(dict(root_limit=str(r)) if new(r) else {}))
    v = s.get("vegetation")
    if v and all(Path(v[k]).exists() for k in ("map", "table")):
        v["rows"] = sorted(read_table(v["table"]), key=lambda q: -q["share_percent"])
        if v.get("root_limit") and not Path(v["root_limit"]).exists(): v.pop("root_limit")
        steps.setdefault("vegetation", f"{dict((q[0], q[1]) for q in LANDCOVER)[v['source']]}, {v['year']}")
    else: s["vegetation"] = None; steps.pop("vegetation", None)
    if {"geology", "weather", "vegetation"} & set(steps): steps.setdefault("soils", dict((q[0], q[1]) for q in SOILS)[s["soils"]])
    return s, steps

def load_setup(path):
    p = Path(path).expanduser(); p = p / "setup.json" if p.is_dir() else p; s = json.loads(p.read_text()); f = p.resolve().parent
    def ab(v):
        if isinstance(v, dict): return {k: ab(q) if k in ("dem", "map", "table", "bedrock", "file", "hourly", "root_limit", "own_file", "layer") or isinstance(q, dict) or (isinstance(q, list) and q and isinstance(q[0], dict)) else q for k, q in v.items()}
        if isinstance(v, list): return [ab(q) for q in v]
        return str(f / v) if isinstance(v, str) and v and not os.path.isabs(v) else v
    s = {k: ab(v) if isinstance(v, dict) or k == "dem" else v for k, v in s.items()}; s["folder"] = str(f); return s
