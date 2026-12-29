"""Watershed, streams and boundary from only a DEM and an outlet point. Needs numpy and shapely; reading a DEM file needs GDAL (all in QGIS).

Water is routed to the lowest of the eight neighbours. Out of a hollow it takes the path that needs the least rise, so ponds, road
fills and noise in the DEM don't stop it. Rasters are a[j, i] with row 0 in the SOUTH and column 0 in the west, as in the rest of VS3DT.
"""
from heapq import heapify, heappop, heappush
import numpy as np

def dem_frame(d, log=print):
    """Working coordinate system (WKT, always in metres), the DEM's corners in it (x0, y0, x1, y1), its cell size, and the factor that turns its elevations into metres."""
    from osgeo import gdal, osr
    if not d.GetProjection(): raise ValueError("The DEM has no coordinate system: set it in QGIS (right-click the layer > Layer CRS) and export the layer")
    s = osr.SpatialReference(wkt=d.GetProjection())
    if not s.IsProjected() or abs(s.GetLinearUnits() - 1) > 1e-6:
        g = d.GetGeoTransform(); w = osr.SpatialReference(); w.ImportFromEPSG(4326)
        for q in (s, w): q.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
        lon, lat, _ = osr.CoordinateTransformation(s, w).TransformPoint(g[0] + g[1] * d.RasterXSize / 2, g[3] + g[5] * d.RasterYSize / 2); u = osr.SpatialReference(); u.ImportFromEPSG((32600 if lat >= 0 else 32700) + min(60, int((lon + 180) // 6) + 1)); wkt = u.ExportToWkt(); log(f"The DEM is changed to {u.GetName()}, metres")
    else: wkt = d.GetProjection()
    v = gdal.Warp("", d, format="VRT", dstSRS=wkt); g = v.GetGeoTransform(); unit = (d.GetRasterBand(1).GetUnitType() or "").lower()
    f = .3048 if unit in ("ft", "foot", "feet") else 1200 / 3937 if unit in ("us-ft", "ftus", "us survey foot", "foot_us", "us survey feet") else 1.
    if f != 1: log("Elevations are changed from feet to metres")
    return wkt, (g[0], g[3] + g[5] * v.RasterYSize, g[0] + g[1] * v.RasterXSize, g[3]), abs(g[1]), f

def read_dem(path, cell=10., box=None, max_cells=4_000_000, log=print):
    """Read a DEM as metres on square cells of `cell` metres. Geographic coordinates or feet are turned into UTM and metres.
    Returns z[j, i], (x0, y0) of the south-west corner, cell, and the coordinate system as WKT. The cell grows when the DEM is very large."""
    from osgeo import gdal
    gdal.UseExceptions(); d = path if isinstance(path, gdal.Dataset) else gdal.Open(str(path)); wkt, full, res, f = dem_frame(d, log); b = tuple(box or full)
    cell = max(cell, res); area = (b[2] - b[0]) * (b[3] - b[1])
    if area / cell**2 > max_cells: cell = float(np.ceil(np.sqrt(area / max_cells))); log(f"Large DEM: the watershed is worked out on {cell:g} m cells")
    nx, ny = int((b[2] - b[0]) // cell), int((b[3] - b[1]) // cell); nd = -1e30
    a = gdal.Warp("", d, format="MEM", dstSRS=wkt, outputBounds=(b[0], b[1], b[0] + nx * cell, b[1] + ny * cell), width=nx, height=ny, resampleAlg="average" if cell > 1.5 * res else "bilinear", dstNodata=nd, outputType=gdal.GDT_Float64).ReadAsArray()
    return np.where(a <= nd / 2, np.nan, a * f)[::-1], (b[0], b[1]), float(cell), wkt

def route(z):
    """Fill hollows and give every cell the cell it drains to. Returns filled z, receiver (own number at the edge) and the order from the edge up."""
    ny, nx = z.shape; n = nx + 2; Z = np.full((ny + 2, n), np.nan); Z[1:-1, 1:-1] = z; f = Z.ravel(); ok = np.isfinite(f)
    nb = np.array([1, -1, n, -n, n + 1, n - 1, -n + 1, -n - 1]); idx = np.where(ok)[0]; edge = idx[(~ok[idx[:, None] + nb]).any(1)]
    w = f.tolist(); done = (~ok).tolist(); par = list(range(len(w))); order = []; H = [(w[i], i) for i in edge.tolist()]; heapify(H); N = nb.tolist()
    for _, i in H: done[i] = True
    while H:
        e, i = heappop(H); order.append(i)
        for d in N:
            q = i + d
            if not done[q]:
                done[q] = True; par[q] = i
                if w[q] < e: w[q] = e
                heappush(H, (w[q], q))
    W, order, rec = np.array(w), np.array(order), np.array(par); L = np.where(np.abs(nb) == 1, 1., np.where(np.abs(nb) == n, 1., np.sqrt(2.)))
    s = (W[idx, None] - W[idx[:, None] + nb]) / L; s = np.where(np.isfinite(s), s, -1.); k = s.argmax(1); down = s[np.arange(len(idx)), k] > 0; inner = np.ones(len(W), bool); inner[edge] = False; down &= inner[idx]
    rec[idx[down]] = idx[down] + nb[k[down]]                 # the steepest way down where there is one; the least-rise path elsewhere
    c = lambda a: (a // n - 1) * nx + a % n - 1              # numbers without the rim
    R = np.arange(ny * nx); R[c(idx)] = c(rec[idx]); return W.reshape(ny + 2, n)[1:-1, 1:-1], R, c(order)

def delineate(z, origin, cell, outlet=None, stream_km2=.1, snap=100., mask=None, log=print, more=()):
    """Watershed above an outlet (x, y). The outlet moves to the largest stream within `snap` metres.
    With mask[j, i] in place of an outlet, the area is the mask, and only its streams are worked out.
    more = outlets of adjacent watersheds that are added to the area, [(x, y), ...]. Each moves to a stream in the same way and stays an outlet of its own. One that lies
    upstream of another adds nothing and is left out. An added watershed must share a divide with the rest.
    Returns a dict: mask, area_km2, outlet (x, y), boundary (shapely Polygon), streams (list of LineStrings that run downstream, each cut at
    the junctions), stream_z (elevations of their points, never rising downstream), filled, drained_km2, touches_edge, outlets [(x, y), ...] with the
    first one in front, and basin[j, i], the number of the outlet that a cell drains to, from 1 (0 = outside)."""
    from shapely.geometry import LineString, box
    from shapely.ops import unary_union
    ny, nx = z.shape; x0, y0 = origin; xc, yc = x0 + (np.arange(nx) + .5) * cell, y0 + (np.arange(ny) + .5) * cell
    if mask is None: ox, oy = outlet
    else:
        mask = np.asarray(mask, bool) & np.isfinite(z); ox, oy = x0, y0
        if not mask.any(): raise ValueError("The DEM has no data inside the watershed")
    if not (x0 <= ox <= x0 + nx * cell and y0 <= oy <= y0 + ny * cell): raise ValueError(f"The outlet ({ox:.0f}, {oy:.0f}) is outside the DEM")
    F, R, order = route(z); r = R.tolist(); a = np.isfinite(z).ravel().astype(float).tolist()
    for i in order[::-1].tolist():
        if r[i] != i: a[r[i]] += a[i]
    A = np.array(a).reshape(ny, nx) * cell**2 / 1e6; D = np.hypot(xc[None] - ox, yc[:, None] - oy); near = D <= max(snap, .75 * cell) if mask is None else mask
    if not np.isfinite(z[near]).any(): raise ValueError("The DEM has no data at the outlet")
    o = int(np.argmax(np.where(near, A, -1))); O = [o]
    for x, y in (more if mask is None else ()):
        if not (x0 <= x <= x0 + nx * cell and y0 <= y <= y0 + ny * cell): raise ValueError(f"The added outlet ({x:.0f}, {y:.0f}) is outside the DEM")
        O.append(int(np.argmax(np.where(np.hypot(xc[None] - x, yc[:, None] - y) <= max(snap, .75 * cell), A, -1))))
    def below(i, S):                                         # True when water from cell i runs through one of the cells S
        while r[i] != i:
            i = r[i]
            if i in S: return True
        return False
    first = o; O = [q for q in dict.fromkeys(O) if not below(q, set(O) - {q})]; o = first if first in O else O[0]; O = [o] + [q for q in O if q != o]; W = [0] * (ny * nx)
    for k, q in enumerate(O): W[q] = k + 1
    for i in order.tolist():
        if W[r[i]] and not W[i]: W[i] = W[r[i]]
    N = np.array(W).reshape(ny, nx) if mask is None else mask * 1
    while len(O) > 1:                                        # every added watershed must touch the others along a divide
        P = np.pad(N, 1); T = np.zeros((len(O) + 1,) * 2, int)
        for a_, b_ in ((P[1:], P[:-1]), (P[:, 1:], P[:, :-1])): k = (a_ != b_) & (a_ > 0) & (b_ > 0); np.add.at(T, (a_[k], b_[k]), 1); np.add.at(T, (b_[k], a_[k]), 1)
        got = {1}; [got.update(int(q) for q in np.flatnonzero(T[c] >= 10)) for _ in O for c in list(got)]; lone = [k for k in range(2, len(O) + 1) if k not in got]
        if lone: raise ValueError("The watershed above the added point does not touch the area, or only at a corner. Add the ones that lie between them first")
        break
    m = N > 0; area = m.sum() * cell**2 / 1e6; j, i = divmod(o, nx); rim = ~np.isfinite(np.pad(z, 1, constant_values=np.nan)); e = rim[:-2, 1:-1] | rim[2:, 1:-1] | rim[1:-1, :-2] | rim[1:-1, 2:]; [e.__setitem__((slice(max(0, q // nx - 1), q // nx + 2), slice(max(0, q % nx - 1), q % nx + 2)), False) for q in O]; touch = bool((m & e).any())
    if mask is None: log(f"Outlet moved {D[j, i]:.0f} m to the stream, which drains {A[j, i]:.2f} km2")
    if touch and mask is None: log("WARNING: the watershed reaches the edge of the DEM, so part of it may be missing. Use a larger DEM")
    if m.sum() < 50: raise ValueError(f"The watershed has only {m.sum()} DEM cells ({area:.4f} km2). Is the outlet on a stream? Try a larger SNAP_M")
    b = []
    for q in range(ny):                                      # rows of cells joined into one polygon
        d = np.flatnonzero(np.diff(np.r_[False, m[q], False])); b += [box(x0 + s * cell, y0 + q * cell, x0 + t * cell, y0 + (q + 1) * cell) for s, t in zip(d[::2], d[1::2])]
    B = unary_union(b); B = B.buffer(.51 * cell, join_style=2).buffer(-.51 * cell, join_style=2) if B.geom_type != "Polygon" else B; B = max(B.geoms, key=lambda g: g.area) if B.geom_type != "Polygon" else B
    B = type(B)(B.exterior).simplify(cell * 1.5)
    S = (m & (A >= min(stream_km2, .5 * area))).ravel(); up = np.bincount(R[S & (np.arange(len(S)) != o)], minlength=len(S)); last = set(O); heads = np.flatnonzero(S & (up != 1)); lines, lz = [], []; f = F.ravel(); P = lambda q: (xc[q % nx], yc[q // nx])
    for h in heads.tolist():                                 # from every head and junction down to the next junction
        q = [h]
        while q[-1] not in last and S[r[q[-1]]] and r[q[-1]] != q[-1]:
            q.append(r[q[-1]])
            if up[q[-1]] != 1: break
        if len(q) > 1: lines.append(LineString([P(k) for k in q])); lz.append(f[q])
    return dict(mask=m, area_km2=float(area), outlet=(float(xc[i]), float(yc[j])), moved_m=float(D[j, i]) if mask is None else 0., boundary=B, streams=lines, stream_z=lz, filled=F, drained_km2=A, touches_edge=touch, x=xc, y=yc, outlets=[(float(xc[q % nx]), float(yc[q // nx])) for q in O], basin=N.astype(np.int16))

def above(z, shed, points, exact=False):
    """Cells that drain through each of some points (x, y) on streams of a watershed: a list of masks [j, i]. z = the DEM that shed = delineate(...) was made from.
    A point stands for the largest stream within one cell of it, or with exact=True for the cell that it is in. The ways of the water are those of delineate, so the area is the one of drained_km2."""
    ny, nx = z.shape; R, order = route(z)[1:]; r, up = R.tolist(), order.tolist(); A, x, y = shed["drained_km2"], shed["x"], shed["y"]; c = abs(x[1] - x[0]); out = []
    for px, py in points:
        o = int(np.abs(y - py).argmin()) * nx + int(np.abs(x - px).argmin()) if exact else int(np.argmax(np.where((np.abs(x[None] - px) <= 1.01 * c) & (np.abs(y[:, None] - py) <= 1.01 * c) & shed["mask"], A, -1))); W = [False] * (nx * ny); W[o] = True
        for i in up:
            if W[r[i]]: W[i] = True
        out.append(np.array(W).reshape(ny, nx) & shed["mask"])
    return out

def save_shed(path, w, key):
    """Keep the result of delineate, so that the next run need not work it out again."""
    n = [len(l.coords) for l in w["streams"]]; cat = lambda q, e: np.concatenate(q) if len(q) else np.zeros(e)
    np.savez(path, key=np.array(key), mask=w["mask"], filled=w["filled"], drained_km2=w["drained_km2"], x=w["x"], y=w["y"], boundary=np.array(w["boundary"].exterior.coords), n=np.array(n, int), lines=cat([np.array(l.coords) for l in w["streams"]], (0, 2)), stream_z=cat(w["stream_z"], 0), outlets=np.array(w["outlets"], float), basin=w["basin"], one=np.array([w["area_km2"], *w["outlet"], w["moved_m"], w["touches_edge"]], float))

def load_shed(path, key):
    """What save_shed kept, or None when it belongs to other settings or cannot be read."""
    from pathlib import Path
    from shapely.geometry import LineString, Polygon
    if not Path(path).exists(): return None
    try:
        with np.load(path) as z:
            if str(z["key"]) != key: return None
            z = {k: z[k] for k in z.files}
    except (OSError, ValueError, KeyError, EOFError, __import__("zipfile").BadZipFile): return None
    e = np.cumsum(z["n"])[:-1]; q = z["one"]; some = len(z["n"]) > 0
    return dict(mask=z["mask"], area_km2=float(q[0]), outlet=(float(q[1]), float(q[2])), moved_m=float(q[3]), boundary=Polygon(z["boundary"]), streams=[LineString(l) for l in np.split(z["lines"], e)] if some else [], stream_z=np.split(z["stream_z"], e) if some else [], filled=z["filled"], drained_km2=z["drained_km2"], touches_edge=bool(q[4]), x=z["x"], y=z["y"], outlets=[tuple(map(float, k)) for k in z["outlets"]] if "outlets" in z else [(float(q[1]), float(q[2]))], basin=z["basin"] if "basin" in z else z["mask"].astype(np.int16))

def smooth_lines(lines, cell):
    """Stream lines without the stair steps of the DEM cells. End points, and so the junctions, stay."""
    return [l.simplify(cell * 1.2) for l in lines]

def save_layers(path, w, crs):
    """GeoPackage with the layers boundary, streams and outlet, for QGIS. With the names of vs3dt_names, if the watershed has them."""
    from osgeo import ogr, osr
    from pathlib import Path
    ogr.UseExceptions(); Path(path).unlink(missing_ok=True); s = osr.SpatialReference(wkt=crs); d = ogr.GetDriverByName("GPKG").CreateDataSource(str(path))
    def layer(name, kind, rows, names=None):
        L = d.CreateLayer(name, s, kind); L.CreateField(ogr.FieldDefn("value", ogr.OFTReal)); names is None or L.CreateField(ogr.FieldDefn("name", ogr.OFTString)); L.StartTransaction()
        for k, (g, v) in enumerate(rows):
            f = ogr.Feature(L.GetLayerDefn()); f.SetGeometry(ogr.CreateGeometryFromWkb(bytes(g.wkb))); f["value"] = float(v)
            if names is not None: f["name"] = names[k]
            L.CreateFeature(f)
        L.CommitTransaction()
    from shapely.geometry import Point
    layer("boundary", ogr.wkbPolygon, [(w["boundary"], w["area_km2"])], [w["stream"]] if "stream" in w else None); layer("streams", ogr.wkbLineString, [(l, l.length) for l in w["streams"]], w.get("names")); O = w.get("outlets") or [w["outlet"]]; each = [float((w["basin"] == k + 1).sum()) * abs(w["x"][1] - w["x"][0]) ** 2 / 1e6 for k in range(len(O))] if "basin" in w else [w["area_km2"]] * len(O); layer("outlet", ogr.wkbPoint, list(zip([Point(*q) for q in O], each)), w.get("outlet_names")); d = None

def drain_beds(z, links, outlet, stream, drained, fill=.5, fall=1e-4, basin=None):
    """Make the land surface of a grid drain to its outlet cell, or to one of several. basin = the number of the watershed of each cell, for several outlets: a stream stays in its own. links = (cell a, cell b, face width, distance) of every pair of neighbours.
    Stream cells are joined to the outlet and cut down where their bed would rise downstream (road fills, noise of the DEM). Other hollows are filled
    when they are less than `fill` deep; deeper ones stay, and hold water. Returns z, stream, drained area of the stream cells, depth of the hollows
    that stay, and a dict with the largest cut, the numbers of hollows, and the slope of the stream above the outlet."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components, dijkstra
    shape = z.shape; z = np.array(z, float).ravel(); z0 = z.copy(); n = len(z); s = np.array(stream, bool).ravel(); A = np.where(s, np.array(drained, float).ravel(), 0.); a, b, w, d = (np.asarray(q) for q in links); ok = np.isfinite(z[a]) & np.isfinite(z[b]) & (w > 0); a, b, w, d = a[ok], b[ok], w[ok], d[ok]
    i, j, D, W = np.r_[a, b], np.r_[b, a], np.r_[d, d], np.r_[w, w]; O = np.atleast_1d(outlet).astype(int); root = np.zeros(n, bool); root[O] = True; s[O] = True; cost = D * (1 + .2 * D / W) * np.where(s[j], 1., 100.)
    if len(O) > 1 and basin is not None: g = np.asarray(basin).ravel(); cost = np.where(g[i] == g[j], cost, 1e6 * cost)
    far, par, src = dijkstra(coo_matrix((cost, (i, j)), (n, n)).tocsr(), indices=O, return_predecessors=True, min_only=True); L = coo_matrix((D, (i, j)), (n, n)).tocsr()
    lost = s & ~np.isfinite(far); s &= ~lost
    for c in np.flatnonzero(s).tolist():                     # cells between two pieces of a stream join it
        while not root[c] and not s[par[c]]: c = par[c]; s[c] = True
    for c in sorted(np.flatnonzero(s).tolist(), key=lambda q: -far[q]):
        if not root[c]: p = par[c]; z[p] = min(z[p], z[c] - fall * L[c, p]); A[p] = max(A[p], A[c])
    way = np.zeros(n)
    for c in sorted(np.flatnonzero(s).tolist(), key=lambda q: far[q]):
        if not root[c]: way[c] = way[par[c]] + L[c, par[c]]
    near = s & (way > 0) & (way <= max(500., np.sort(way[s])[min(5, s.sum() - 1)])); slope = float(np.clip(((z[near] - z[src[near]]) * way[near]).sum() / (way[near] ** 2).sum(), 5e-4, .1)) if near.any() else .001
    lev = z.copy(); done = s.copy(); H = [(z[c], c) for c in np.flatnonzero(s).tolist()]; heapify(H); P, J, V = L.indptr.tolist(), L.indices.tolist(), L.data.tolist()
    while H:
        e, c = heappop(H)
        for k in range(P[c], P[c + 1]):
            q = J[k]
            if not done[q]: done[q] = True; lev[q] = max(z[q], e + fall * V[k]); heappush(H, (lev[q], q))
    h = np.where(done & np.isfinite(z), lev - z, 0.); wet = h > 1e-9; m = wet[i] & wet[j]; k, c = connected_components(coo_matrix((np.ones(m.sum()), (i[m], j[m])), (n, n))); deep = np.zeros(k); np.maximum.at(deep, c, h); shut = wet & (deep[c] <= fill); z[shut] = lev[shut]; h[~wet | shut] = 0
    return z.reshape(shape), s.reshape(shape), A.reshape(shape), h.reshape(shape), dict(largest_cut_m=float(np.nanmax(z0[s] - z[s])), cells_filled=int(shut.sum()), hollows_kept=len(np.unique(c[h > 0])), outlet_slope=slope, not_joined=int(lost.sum() + (~done & np.isfinite(z)).sum()), down=np.where(s, par, -1))
