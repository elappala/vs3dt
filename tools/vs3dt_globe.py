"""3D views of a run in QGIS, with its maps on the land surface. A normal 3D view takes the land surface from the terrain of the project, which vs3dt_layers.py sets, and every map lies on it.
The globe of QGIS is smooth and has no terrain, so there the relief is a layer of its own (3D Tiles), with a picture of the map on it."""
import json, math, struct
from pathlib import Path
import numpy as np
A, F = 6378137., 1 / 298.257223563; E2 = F * (2 - F)

def ecef(lon, lat, h):
    """Earth-centred x, y, z of points on WGS 84, m."""
    a, b = np.radians(lon), np.radians(lat); n = A / np.sqrt(1 - E2 * np.sin(b) ** 2); return np.stack([(n + h) * np.cos(b) * np.cos(a), (n + h) * np.cos(b) * np.sin(a), (n * (1 - E2) + h) * np.sin(b)], -1)
def exaggeration(z, width):
    """Vertical scale at which the relief is easy to see: about 6 % of the width of the area, from 1 to 20."""
    v = z[np.isfinite(z)]; d = float(np.percentile(v, 99) - np.percentile(v, 1)) if v.size else 0.
    return 1. if d <= 0 else float(min((1, 1.5, 2, 3, 4, 5, 6, 8, 10, 12, 15, 20), key=lambda k: abs(math.log(k * d / (.06 * width)))))
def write(folder, z, box, crs, image, scale=1., most=400):
    """folder/tileset.json and folder/surface.glb. z[j, i] = heights, first row in the south, over box (x0, y0, x1, y1) in crs; image = PNG file of the map over the same box, north up.
    Heights are drawn from the lowest point up, a little above the globe: the globe is at sea level, and high land would float far above its maps."""
    import vs3dt_sources as vs
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); ny, nx = z.shape; k = max(1, math.ceil(max(ny, nx) / most)); j, i = [np.unique(np.r_[np.arange(0, n, k), n - 1]) for n in (ny, nx)]
    cx, cy = (box[2] - box[0]) / nx, (box[3] - box[1]) / ny; x, y = box[0] + (i + .5) * cx, box[1] + (j + .5) * cy; X, Y = np.meshgrid(x, y); H = z[np.ix_(j, i)].astype(float); good = np.isfinite(H).ravel(); low = float(np.nanmin(H)); up = 10 + 2.5 * (2 * max(box[2] - box[0], box[3] - box[1])) ** 2 / 2**24          # the depth steps of the view grow with the square of the distance: less than two of them, and the globe shows through
    ll = vs.transform(np.c_[X.ravel(), Y.ravel()], crs, 4326); P = ecef(ll[:, 0], ll[:, 1], (np.where(good, H.ravel(), low) - low) * scale + up); mid = P[good].mean(0); q = P - mid; m, n = H.shape; g = q.reshape(m, n, 3)
    N = np.cross(np.gradient(g, axis=1), np.gradient(g, axis=0)).reshape(-1, 3); N /= np.maximum(np.linalg.norm(N, axis=1, keepdims=True), 1e-12); uv = np.c_[(X.ravel() - box[0]) / (box[2] - box[0]), 1 - (Y.ravel() - box[1]) / (box[3] - box[1])]
    c = np.arange(m * n).reshape(m, n); a, b, d, e = [v.ravel() for v in (c[:-1, :-1], c[:-1, 1:], c[1:, 1:], c[1:, :-1])]; T = np.r_[np.c_[a, b, d], np.c_[a, d, e]]; T = T[good[T].all(1)]
    turn = lambda v: np.c_[v[:, 0], v[:, 2], -v[:, 1]].astype("<f4")                  # glTF has y up
    parts = [turn(q).tobytes(), turn(N).tobytes(), uv.astype("<f4").tobytes(), T.astype("<u4").tobytes(), Path(image).read_bytes()]; views, blob = [], b""
    for v, t in zip(parts, (34962, 34962, 34962, 34963, None)): views.append(dict(buffer=0, byteOffset=len(blob), byteLength=len(v), **({"target": t} if t else {}))); blob += v + b"\0" * (-len(v) % 4)
    p = turn(q); acc = lambda v, n_, kind, t=5126, **o: dict(bufferView=v, componentType=t, count=n_, type=kind, **o); nv = len(p)
    J = dict(asset=dict(version="2.0"), extensionsUsed=["KHR_materials_unlit"], scene=0, scenes=[dict(nodes=[0])], nodes=[dict(mesh=0)], meshes=[dict(primitives=[dict(attributes=dict(POSITION=0, NORMAL=1, TEXCOORD_0=2), indices=3, material=0)])], materials=[dict(pbrMetallicRoughness=dict(baseColorTexture=dict(index=0), metallicFactor=0, roughnessFactor=1), doubleSided=True, extensions=dict(KHR_materials_unlit={}))],
             textures=[dict(source=0, sampler=0)], samplers=[dict(magFilter=9729, minFilter=9729, wrapS=33071, wrapT=33071)], images=[dict(bufferView=4, mimeType="image/png")], accessors=[acc(0, nv, "VEC3", min=p.min(0).tolist(), max=p.max(0).tolist()), acc(1, nv, "VEC3"), acc(2, nv, "VEC2"), acc(3, T.size, "SCALAR", 5125)], bufferViews=views, buffers=[dict(byteLength=len(blob))])
    s = json.dumps(J).encode(); s += b" " * (-len(s) % 4); (folder / "surface.glb").write_bytes(struct.pack("<4sII", b"glTF", 2, 28 + len(s) + len(blob)) + struct.pack("<I4s", len(s), b"JSON") + s + struct.pack("<I4s", len(blob), b"BIN\0") + blob)
    lo, hi = q[good].min(0), q[good].max(0); o, r = (lo + hi) / 2, (hi - lo) / 2; bound = dict(box=[*map(float, o), float(r[0]), 0, 0, 0, float(r[1]), 0, 0, 0, float(r[2])])
    (folder / "tileset.json").write_text(json.dumps(dict(asset=dict(version="1.0"), geometricError=1e6, root=dict(transform=[1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1, 0, *map(float, mid), 1], boundingVolume=bound, geometricError=0, refine="REPLACE", content=dict(uri="surface.glb"))))); return folder / "tileset.json"

# ------------------------------------------------------------------ in QGIS
def land(p, run=None):
    """The land surface layer of a run in project p, or that of the project's terrain."""
    from qgis.core import QgsRasterLayer
    if run is not None: b = str(Path(run).resolve()); return next((l for l in p.mapLayers().values() if isinstance(l, QgsRasterLayer) and l.name().startswith("Land surface") and l.source().startswith(b)), None)
    t = p.elevationProperties().terrainProvider(); return t.layer() if hasattr(t, "layer") else None
def heights(L, most=400):
    """Heights of a layer, first row in the south, on at most `most` cells each way, and its box and coordinate system."""
    import vs3dt_watershed as ww
    e = L.extent(); z, o, c, crs = ww.read_dem(L.source(), max(L.rasterUnitsPerPixelX(), max(e.width(), e.height()) / most)); return z, (o[0], o[1], o[0] + z.shape[1] * c, o[1] + z.shape[0] * c), crs
def local(iface, L):
    """A new 3D view that looks at the land surface from the south. A project in degrees gets the coordinates of the layer. Returns the vertical scale and whether that was done."""
    from qgis.core import QgsCoordinateTransform, QgsProject, QgsVector3D
    from qgis.PyQt.QtCore import QTimer
    import qgis._3d as q3
    p = QgsProject.instance(); new = p.crs().isGeographic() or not p.crs().isValid()
    if new: p.setCrs(L.crs())                              # QGIS makes no 3D view of a project in degrees
    crs = p.crs()
    z, box, _ = heights(L); k = exaggeration(z, L.extent().width()); e = QgsCoordinateTransform(L.crs(), crs, p).transformBoundingBox(L.extent()); shown(p, False)
    c = iface.createNewMapCanvas3D(free(iface, "VS3DT 3D view"))
    if c is None: raise ValueError("QGIS did not open a 3D view.")
    m = c.mapSettings(); m.setExtent(e)
    if hasattr(q3, "QgsDemTerrainSettings"): t = q3.QgsDemTerrainSettings(); t.setLayer(L); t.setVerticalScale(k); m.setTerrainSettings(t)
    else: m.setTerrainVerticalScale(k)
    m.setTerrainRenderingEnabled(True); at = QgsVector3D(e.center().x(), e.center().y(), float(np.nanmedian(z)) * k); far = 1.5 * max(e.width(), e.height())
    def look():
        try: cc = c.cameraController(); cc.setLookingAtMapPoint(at, far, 50, 0) if hasattr(cc, "setLookingAtMapPoint") else cc.resetView(far)
        except RuntimeError: pass                          # closed in the meantime
    look(); QTimer.singleShot(600, look); return k, new
def shown(p, on):
    """Show or hide the relief of the globe, which would cover the maps of a normal 3D view."""
    for l in p.mapLayers().values():
        if l.customProperty("vs3dt_globe"): n = p.layerTreeRoot().findLayer(l.id()); n is None or (n.setItemVisibilityCheckedParentRecursive(True) if on else n.setItemVisibilityChecked(False))
def free(iface, name):
    """A name that no open 3D view has."""
    n, k, used = name, 2, [c.objectName() for c in iface.mapCanvases3D()] if hasattr(iface, "mapCanvases3D") else []
    try: from qgis.core import QgsProject; used += [d.attribute("name") for d in QgsProject.instance().viewsManager().get3DViews()]
    except Exception: pass
    while n in used: n = f"{name} {k}"; k += 1
    return n
def picture(L, canvas, file, wide=2048):
    """The map as it is on the screen now, over the area of layer L, in the coordinates of L."""
    from qgis.core import QgsMapRendererParallelJob, QgsMapSettings, QgsProject
    from qgis.PyQt.QtCore import QSize
    from qgis.PyQt.QtGui import QColor
    p = QgsProject.instance(); e = L.extent(); f = wide / max(e.width(), e.height()); show = [l for l in canvas.layers() if not l.customProperty("vs3dt_globe")] or [L]
    m = QgsMapSettings(); m.setLayers(show); m.setDestinationCrs(L.crs()); m.setTransformContext(p.transformContext()); m.setExtent(e); m.setOutputSize(QSize(round(e.width() * f), round(e.height() * f))); m.setOutputDpi(120); m.setBackgroundColor(QColor(235, 235, 225)); c = p.createExpressionContext(); r = canvas.temporalRange() if hasattr(canvas, "temporalRange") else None
    if r is not None and not r.isInfinite(): m.setIsTemporal(True); m.setTemporalRange(r); c = canvas.mapSettings().expressionContext()
    m.setExpressionContext(c); j = QgsMapRendererParallelJob(m); j.start(); j.waitForFinished(); i = j.renderedImage()
    if not i.save(str(file)): raise ValueError(f"The picture of the map could not be written: {file}")
    return r.begin().toString("MMM d, yyyy") if r is not None and not r.isInfinite() else ""
def globe(iface, L, folder):
    """The map that is on the screen, on the relief of the land, in a globe view. Call it again for another map or date. Returns (vertical scale, date)."""
    import shutil, time
    from qgis.core import Qgis, QgsCoordinateReferenceSystem, QgsCoordinateTransform, QgsProject, QgsTiledSceneLayer, QgsTiledSceneWireframeRenderer, QgsFillSymbol, QgsLineSymbol
    from qgis.PyQt.QtCore import QTimer
    if not hasattr(Qgis, "SceneMode"): raise ValueError("The globe view needs QGIS 3.44 or newer. The 3D view works in this one.")
    import qgis._3d as q3
    p = QgsProject.instance(); folder = Path(folder); gone = [l.id() for l in p.mapLayers().values() if l.customProperty("vs3dt_globe")]; old = [d for d in folder.glob("relief_*") if d.is_dir()]
    new = folder / f"relief_{time.time_ns() // 1000000}"; new.mkdir(parents=True); day = picture(L, iface.mapCanvas(), new / "map.png"); z, box, crs = heights(L); k = exaggeration(z, box[2] - box[0]); e = L.extent(); t = write(new, z, box, crs, new / "map.png", k)
    T = QgsTiledSceneLayer(f"url={t.resolve().as_uri()}", "Map on the relief, for the globe" + (f", {day}" if day else ""), "cesiumtiles")
    if not T.isValid(): raise ValueError("QGIS could not read the relief layer.")
    T.setCustomProperty("vs3dt_globe", True); T.setRenderer3D(q3.QgsTiledSceneLayer3DRenderer()); w = QgsTiledSceneWireframeRenderer(); w.setFillSymbol(QgsFillSymbol.createSimple({"style": "no", "outline_style": "no"})); w.setLineSymbol(QgsLineSymbol.createSimple({"line_style": "no"})); T.setRenderer(w)      # nothing of it on the flat map
    p.addMapLayer(T, False); n = p.layerTreeRoot().findLayer(L.id()); g = n.parent() if n is not None else p.layerTreeRoot(); g.insertLayer(0, T); shown(p, True); [(n.setItemVisibilityChecked(False), n.setName("(earlier map on the relief)")) for n in map(p.layerTreeRoot().findLayer, gone) if n is not None]
    def clear(): [p.removeMapLayer(q) for q in gone if p.mapLayer(q) is not None]; [shutil.rmtree(d, ignore_errors=True) for d in old]
    QTimer.singleShot(1500, clear)                         # an open view still draws the old relief: it goes when the new one is there
    q = QgsCoordinateTransform(L.crs(), QgsCoordinateReferenceSystem("EPSG:4326"), p).transform(e.center()); far = float(1.5 * max(e.width(), e.height())); c = next((c for c in iface.mapCanvases3D() if c.mapSettings().sceneMode() == Qgis.SceneMode.Globe), None); opened = c is None
    if opened: c = iface.createNewMapCanvas3D(free(iface, "VS3DT globe view"), Qgis.SceneMode.Globe)
    if c is None: raise ValueError("QGIS did not open a globe view.")
    def look():
        try: cc = c.cameraController(); cc.resetGlobe(far, q.y(), q.x()); cc.globeUpdatePitchAngle(50)
        except RuntimeError: pass
    if opened: look(); QTimer.singleShot(600, look)
    return k, day
