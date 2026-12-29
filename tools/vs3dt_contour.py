"""Contour lines of a raster map, for QGIS and ArcGIS Pro: with a round interval, labels, one set for each time, and a picture.

  lines(raster, out)         a GeoPackage with the lines; fields value, label, main (1 for each fifth line), and t0, t1 for maps through time
  picture(raster, png, ...)  the map with its colours, contour lines and labels"""
import datetime as dt, math
from pathlib import Path
import numpy as np
SMOOTH = (("none", "None: along the edges of the cells", 0.), ("light", "Light", 1.), ("strong", "Strong", 2.5))     # width of the filter, in cells of the map as they look

def interval(lo, hi, n=10):
    """A round interval (1, 2, 2.5 or 5 times a power of ten) that gives about n lines."""
    d = (hi - lo) / n
    if not d > 0 or not math.isfinite(d): return 1.
    p = 10. ** math.floor(math.log10(d)); return float(f"{min((q * p for q in (1, 2, 2.5, 5, 10)), key=lambda q: abs(math.log(q / d))):.12g}")
def levels(lo, hi, step, base=0.): a, b = math.ceil((lo - base) / step - 1e-9), math.floor((hi - base) / step + 1e-9); return [float(f"{base + k * step:.12g}") for k in range(a, b + 1)]
def read(f, band):
    b = f.GetRasterBand(band); a = b.ReadAsArray().astype(float); v = b.GetNoDataValue(); a[~np.isfinite(a) | (a == v if v is not None else False)] = np.nan; return a
def block(a):
    """Width of the flat patches of a map in pixels: a grid cell of the model covers several pixels."""
    n = []
    for q in (a, a.T):
        ok = np.isfinite(q[:, 1:]) & np.isfinite(q[:, :-1]); c = (ok & (np.abs(np.diff(q, axis=1)) > 0)).sum(); c and n.append(ok.sum() / c)
    return float(np.clip(min(n), 1, 60)) if n else 1.
def smooth(a, width):
    """A Gaussian filter that takes no values from outside the map, and does not move its edge."""
    if width <= 0: return a
    from scipy.ndimage import gaussian_filter as g
    on = np.isfinite(a); w = g(on.astype(float), width); return np.where(on, g(np.where(on, a, 0.), width) / np.maximum(w, 1e-12), np.nan)
def text(x, step):
    n = max(0, min(8, -math.floor(math.log10(step) + 1e-9))); n += round(step * 10 ** n, 6) % 1 > 1e-6; return f"{x:.{n}f}"
def prepare(raster, step=None, soft="light", bands=None):
    """(GDAL dataset, {band: smoothed values}, interval). The interval and the filter are the same for all times."""
    from osgeo import gdal
    gdal.UseExceptions(); f = gdal.Open(str(raster)); bands = bands or range(1, f.RasterCount + 1); A = {b: read(f, b) for b in bands}; k = {n: w for n, _, w in SMOOTH}[soft]
    if k: s = [block(a) for a in list(A.values())[:: max(1, len(A) // 6)]]; w = k * float(np.median(s)); A = {b: smooth(a, w) for b, a in A.items()}
    v = np.concatenate([a[np.isfinite(a)][:: max(1, a.size * len(A) // 2_000_000)] for a in A.values()])
    if not v.size: raise ValueError("This map holds no values.")
    lo, hi = np.percentile(v, [.5, 99.5]); step = float(step) if step else interval(lo, hi)
    if not step > 0: raise ValueError("The contour interval must be above 0.")
    n = (np.nanmax(v) - np.nanmin(v)) / step
    if n > 500: raise ValueError(f"An interval of {step:g} would give about {n:,.0f} lines. The map goes from {v.min():.4g} to {v.max():.4g}: choose a larger one, such as {interval(lo, hi):g}.")
    return f, A, step
def lines(raster, out, step=None, base=0., soft="light", band=None, times=None, log=print):
    """Write the contour lines. times: [(from, to), ...] for each band, as ISO texts. Returns dict(file, layer, step, lines, timed)."""
    from osgeo import gdal, ogr, osr
    from vs3dt_stop import check, status
    ogr.UseExceptions(); f, A, step = prepare(raster, step, soft, [band] if band else None); out = Path(out); out.parent.mkdir(parents=True, exist_ok=True); out.unlink(missing_ok=True); s = osr.SpatialReference(); s.ImportFromWkt(f.GetProjection()); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    G = f.GetGeoTransform(); D = ogr.GetDriverByName("GPKG").CreateDataSource(str(out)); L = D.CreateLayer("contours", s, ogr.wkbLineString); T = bool(times) and band is None
    for n, t in (("value", ogr.OFTReal), ("label", ogr.OFTString), ("main", ogr.OFTInteger)) + ((("t0", ogr.OFTDateTime), ("t1", ogr.OFTDateTime)) if T else ()): L.CreateField(ogr.FieldDefn(n, t))
    short = 6 * abs(G[1]); total = 0; m = ogr.GetDriverByName("MEM" if gdal.VersionInfo() >= "3110000" else "Memory"); L.StartTransaction()
    for i, (b, a) in enumerate(A.items()):
        check(); status(f"Contour lines, map {i + 1} of {len(A)}")
        if not np.isfinite(a).any(): continue
        V = levels(np.nanmin(a), np.nanmax(a), step, base)
        if not V: continue
        r = gdal.GetDriverByName("MEM").Create("", a.shape[1], a.shape[0], 1, gdal.GDT_Float64); r.SetGeoTransform(G); q = r.GetRasterBand(1); q.SetNoDataValue(-1e30); q.WriteArray(np.where(np.isfinite(a), a, -1e30)); d = m.CreateDataSource("x"); c = d.CreateLayer("c", s, ogr.wkbLineString); c.CreateField(ogr.FieldDefn("id", ogr.OFTInteger)); c.CreateField(ogr.FieldDefn("v", ogr.OFTReal))
        gdal.ContourGenerateEx(q, c, options=["ID_FIELD=0", "ELEV_FIELD=1", "NODATA=-1e30", "FIXED_LEVELS=" + ",".join(f"{x:.12g}" for x in V)])
        for z in c:
            g = z.GetGeometryRef()
            if g is None or g.Length() < short: continue                    # specks of a few pixels
            x = z.GetField("v"); k = round((x - base) / step); o = ogr.Feature(L.GetLayerDefn()); o.SetField("value", float(f"{x:.12g}")); o.SetField("label", text(x, step)); o.SetField("main", int(k % 5 == 0))
            if T: [o.SetField(n, t.replace("T", " ").replace("-", "/")) for n, t in zip(("t0", "t1"), times[b - 1])]
            o.SetGeometry(g); L.CreateFeature(o); total += 1
    L.CommitTransaction(); L = None; D = None
    log(f"{total:,} contour lines, every {step:g}, in {out}"); return dict(file=str(out), layer="contours", step=step, lines=total, timed=T)
def picture(raster, png, title, cmap="viridis", span=None, step=None, base=0., soft="light", band=1, run=None):
    """The map as a picture, with contour lines and labels."""
    from matplotlib.figure import Figure
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    f, A, step = prepare(raster, step, soft, [band]); raw, a = read(f, band), A[band]; G = f.GetGeoTransform(); ny, nx = a.shape; e = np.array([G[0], G[0] + nx * G[1], G[3] + ny * G[5], G[3]]) ; w, h = (e[1] - e[0]) / 1000, (e[3] - e[2]) / 1000; km = [0, w, 0, h]
    lo, hi = span or np.nanpercentile(raw, [1, 99.5]); s = min(9 / w, 8 / h); F = Figure(figsize=(max(5., w * s + 2), max(4., h * s + 1)), constrained_layout=True); FigureCanvasAgg(F); ax = F.add_subplot(); m = ax.imshow(raw, extent=km, cmap=cmap, vmin=lo, vmax=hi, interpolation="nearest"); V = levels(np.nanmin(a), np.nanmax(a), step, base)
    if V: x, y = (np.arange(nx) + .5) * w / nx, h - (np.arange(ny) + .5) * h / ny; c = ax.contour(x, y, np.ma.masked_invalid(a), levels=V, colors="k", linewidths=[1.3 if round((q - base) / step) % 5 == 0 else .6 for q in V]); ax.clabel(c, fmt=lambda q: text(q, step), fontsize=7)
    if run:
        from vs3dt_slicer import streams
        for q in streams(Path(run)): ax.plot((q[:, 0] - e[0]) / 1000, (q[:, 1] - e[2]) / 1000, color="#1f6fd6", lw=.8)
    ax.set(aspect="equal", xlabel="km", ylabel="km", title=title, xlim=(0, w), ylim=(0, h)); F.colorbar(m, ax=ax, shrink=.8, label=f"contour interval {step:g}"); Path(png).parent.mkdir(parents=True, exist_ok=True); F.savefig(png, dpi=180); return step
def maps(run):
    """The raster maps of a run, input and output: {title: dict(file, ramp, invert, span, times)}. Works without QGIS too."""
    import vs3dt_show as sh
    run = Path(run); M = run / "maps"; J = {}
    a = sh.about(run); day0 = dt.datetime.fromisoformat(a["start"]) if a["start"] else None
    for k, (t, ramp, inv, low) in sh.MAPS.items():
        f = M / f"{k}.tif"
        if f.exists(): _, lo, hi = sh.bands(f); J[t if k.startswith("irr") else f"{t}, last output"] = dict(file=str(f), ramp=ramp, invert=inv, span=(lo if low is None else low, hi), times=None)
    for f, t in ((M / "land_surface_m.tif", "Land surface, m"),):
        if f.exists(): _, lo, hi = sh.bands(f); J[t] = dict(file=str(f), ramp="RdYlGn", invert=True, span=(lo, hi), times=None)
    for k, (t, ramp, inv, low) in sh.TIME.items():
        f = M / f"time/{k}.tif"
        if not f.exists(): continue
        ends, lo, hi = sh.bands(f); E = [dt.datetime.fromisoformat(q) for q in ends]; first = E[0] - dt.timedelta(days=1) if k.startswith("in_") else day0 if day0 is not None and day0 < E[0] else E[0] - (E[1] - E[0] if len(E) > 1 else dt.timedelta(days=1)); B = [first] + E
        J[t] = dict(file=str(f), ramp=ramp, invert=inv, span=(lo if low is None else low, hi), times=[(x.strftime(sh.ISO), y.strftime(sh.ISO)) for x, y in zip(B[:-1], B[1:])])
    return J
def ramp(L): n = L["ramp"]; n = n.lower() if n in ("Viridis", "Magma", "Plasma", "Inferno", "Cividis") else n; return n + ("_r" if L["invert"] else "")
def of_run(run, title, step=None, base=0., soft="light", day=None, all_times=False, save=True, log=print):
    """Contour lines of one map of a run, by its title. day: the date to take, for a map through time; None = the last. Returns what lines gives, with title and picture."""
    J = maps(run); run = Path(run)
    if title not in J: raise ValueError(f"This run has no map '{title}'. It has: {'; '.join(J)}")
    L = J[title]; T = L["times"]; b, when = 1, ""
    if T:
        b = len(T) if day is None else next((i + 1 for i, (p, q) in enumerate(T) if p[:10] <= str(day)[:10] < q[:10] or (p[:10] == str(day)[:10])), None)
        if b is None: raise ValueError(f"This map goes from {T[0][0][:10]} to {T[-1][1][:10]}.")
        when = f", {T[b - 1][1][:10]}" if not all_times else ", through time"
    name = "".join(c if c.isalnum() else "_" for c in Path(L["file"]).stem) + ("_all_times" if T and all_times else f"_{T[b - 1][1][:10]}" if T else ""); r = lines(L["file"], run / f"maps/contours/{name}.gpkg", step, base, soft, None if T and all_times else b, T, log); r["title"] = f"Contours: {title}{when}"; r["png"] = None
    if save: r["png"] = str(run / f"plots/contours_{name}.png"); picture(L["file"], r["png"], title + (f", {T[b - 1][1][:10]}" if T else ""), ramp(L), L["span"], r["step"], base, soft, b, run); log(f"Picture: {r['png']}")
    return r
def of_layer(raster, out, title, step=None, base=0., soft="light", band=1, cmap="viridis", save=True, log=print):
    """Contour lines of any raster file. out: folder for the lines and the picture."""
    out = Path(out); name = "".join(c if c.isalnum() else "_" for c in title)[:60]; r = lines(raster, out / f"contours_{name}.gpkg", step, base, soft, band, None, log); r["title"] = f"Contours: {title}"; r["png"] = None
    if save: r["png"] = str(out / f"contours_{name}.png"); picture(raster, r["png"], title, cmap, None, r["step"], base, soft, band); log(f"Picture: {r['png']}")
    return r
def add_qgis(r, group):
    """The lines in the open QGIS project: each fifth line heavier, with labels, and with the times of the Temporal Controller."""
    from qgis.core import Qgis, QgsCategorizedSymbolRenderer, QgsLineSymbol, QgsPalLayerSettings, QgsProject, QgsRendererCategory, QgsTextBufferSettings, QgsTextFormat, QgsVectorLayer, QgsVectorLayerSimpleLabeling, QgsVectorLayerTemporalProperties
    p = QgsProject.instance(); root = p.layerTreeRoot(); src = f"{r['file']}|layername={r['layer']}"; p.removeMapLayers([i for i, l in p.mapLayers().items() if l.source() == src]); v = QgsVectorLayer(src, r["title"], "ogr")
    if not v.isValid(): raise RuntimeError(f"{r['file']} could not be read")
    v.setRenderer(QgsCategorizedSymbolRenderer("main", [QgsRendererCategory(k, QgsLineSymbol.createSimple({"color": "40,40,40", "width": w}), t) for k, w, t in ((1, "0.55", f"each {5 * r['step']:g}"), (0, "0.2", f"each {r['step']:g}"))]))
    s = QgsPalLayerSettings(); s.fieldName = "label"; s.placement = getattr(Qgis, "LabelPlacement", QgsPalLayerSettings).Line; t = QgsTextFormat(); t.setSize(8); b = QgsTextBufferSettings(); b.setEnabled(True); b.setSize(.8); t.setBuffer(b); s.setFormat(t); q = s.lineSettings(); q.setPlacementFlags(getattr(Qgis, "LabelLinePlacementFlag", None).OnLine if hasattr(Qgis, "LabelLinePlacementFlag") else q.placementFlags()); s.setLineSettings(q); v.setLabeling(QgsVectorLayerSimpleLabeling(s)); v.setLabelsEnabled(True)
    if r["timed"]: t = v.temporalProperties(); t.setMode(getattr(getattr(Qgis, "VectorTemporalMode", None), "FeatureDateTimeStartAndEndFromFields", None) or QgsVectorLayerTemporalProperties.ModeFeatureDateTimeStartAndEndFromFields); t.setStartField("t0"); t.setEndField("t1"); t.setIsActive(True)
    g = root.findGroup(group) or root.insertGroup(0, group); p.addMapLayer(v, False); g.insertLayer(0, v); return v
