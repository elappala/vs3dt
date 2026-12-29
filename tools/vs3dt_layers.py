"""Adds the maps of a run to a QGIS project: styles, times and the date label. Used by the notebook and by vs3dt_show.py."""
import sys, json, os
from qgis.core import *
from qgis.PyQt.QtCore import QDateTime, Qt
from qgis.PyQt.QtGui import QColor
def style(r, ramp, invert, span=None):
    b = r.dataProvider().bandStatistics(1, QgsRasterBandStats.Min | QgsRasterBandStats.Max) if not hasattr(Qgis, "RasterBandStatistic") else r.dataProvider().bandStatistics(1, Qgis.RasterBandStatistic.Min | Qgis.RasterBandStatistic.Max)
    lo, hi = span or (b.minimumValue, max(b.maximumValue, b.minimumValue + 1e-6)); c = QgsStyle.defaultStyle().colorRamp(ramp) or QgsStyle.defaultStyle().colorRamp("Spectral")
    if invert: c.invert()
    f = QgsColorRampShader(lo, hi); f.setColorRampItemList([QgsColorRampShader.ColorRampItem(lo + (hi - lo) * k / 10, c.color(k / 10), "%.3g" % (lo + (hi - lo) * k / 10)) for k in range(11)])
    s = QgsRasterShader(); s.setRasterShaderFunction(f); q = QgsSingleBandPseudoColorRenderer(r.dataProvider(), 1, s); q.setClassificationMin(lo); q.setClassificationMax(hi); r.setRenderer(q)
def write_names(r, field="name"):
    "The names of streams along their lines, once for each stream. The text may bend up to 60 degrees: with the 25 of QGIS few streams are straight enough"
    if r.fields().indexOf(field) < 0: return False
    s = QgsPalLayerSettings(); s.fieldName = field; s.placement = getattr(Qgis, "LabelPlacement", QgsPalLayerSettings).Curved; q = s.lineSettings(); q.setMergeLines(True); q.setPlacementFlags((getattr(Qgis, "LabelLinePlacementFlag", None) or QgsLabeling.LinePlacementFlag).AboveLine); s.setLineSettings(q); s.maxCurvedCharAngleIn, s.maxCurvedCharAngleOut = 60., -60.; t = QgsTextFormat(); f = t.font(); f.setItalic(True); t.setFont(f); t.setSize(9); t.setColor(QColor(11, 61, 145)); b = QgsTextBufferSettings(); b.setEnabled(True); b.setSize(.9); t.setBuffer(b); s.setFormat(t)
    r.setLabeling(QgsVectorLayerSimpleLabeling(s)); r.setLabelsEnabled(True); return True
def clock(r, L):
    "One band for each time: the Temporal Controller picks the band"
    t = r.temporalProperties(); D = lambda x: QDateTime.fromString(x, "yyyy-MM-ddTHH:mm:ss"); R = {}
    def utc(x): d = D(x); d.setTimeSpec(Qt.TimeSpec.UTC); return d
    for m, (a, b) in enumerate(L["times"]): R[m + 1] = QgsDateTimeRange(utc(a), utc(b), True, False)
    mode = getattr(getattr(Qgis, "RasterTemporalMode", None), "FixedRangePerBand", None)
    if mode is None: return False
    t.setMode(mode); t.setFixedRangePerBand(R); t.setIsActive(True); return True
def date_label(p, J, step):
    "The date of the moment, written on the map above the watershed"
    ref = next((q for q in p.mapLayers().values() if isinstance(q, QgsRasterLayer) and q.source() == J["time"]["layers"][0]["file"]), None)
    if ref is None: return
    e = ref.extent(); q = QgsCoordinateTransform(ref.crs(), QgsCoordinateReferenceSystem("EPSG:4326"), p.transformContext()).transform(QgsPointXY(e.center().x(), e.yMaximum() + .04 * e.height())); f = os.path.join(os.path.dirname(ref.source()), "date.geojson")
    with open(f, "w") as o: json.dump({"type": "FeatureCollection", "features": [{"type": "Feature", "properties": {"id": 1}, "geometry": {"type": "Point", "coordinates": [q.x(), q.y()]}}]}, o)      # in a file: a project does not keep the contents of a memory layer
    v = QgsVectorLayer(f, "Date", "ogr")
    if not v.isValid(): return
    v.renderer().setSymbol(QgsMarkerSymbol.createSimple({"name": "circle", "size": "0", "outline_style": "no", "color": "0,0,0,0"})); s = QgsPalLayerSettings(); s.isExpression = True; day = "'MMM d, yyyy'"
    s.fieldName = "if(@map_start_time is null, '', format_date(@map_start_time, " + day + ")" + (" || ' to ' || format_date(@map_end_time - to_interval('1 day'), " + day + ")" if step >= 2 else "") + ")"
    t = QgsTextFormat(); t.setSize(14); b = QgsTextBufferSettings(); b.setEnabled(True); b.setSize(1.2); t.setBuffer(b); s.setFormat(t); s.placement = getattr(Qgis, "LabelPlacement", QgsPalLayerSettings).OverPoint; v.setLabeling(QgsVectorLayerSimpleLabeling(s)); v.setLabelsEnabled(True)
    m = getattr(Qgis, "VectorTemporalMode", None); m = m.RedrawLayerOnly if m else QgsVectorLayerTemporalProperties.ModeRedrawLayerOnly; v.temporalProperties().setMode(m); v.temporalProperties().setIsActive(True); p.addMapLayer(v, False); p.layerTreeRoot().findGroup(J["time"]["group"]).insertLayer(0, v)
def land(p, g, f, title="Land surface, m"):
    "The elevation of the land, as a layer and as the terrain of the project: 3D views put every map on it. A terrain that you chose yourself stays"
    r = QgsRasterLayer(f, title, "gdal")
    if not r.isValid(): return False
    style(r, "RdYlGn", True); e = r.elevationProperties(); e.setEnabled(True); m = getattr(Qgis, "RasterElevationMode", None); m and hasattr(e, "setMode") and e.setMode(m.RepresentsElevationSurface); p.addMapLayer(r, False); g.addLayer(r).setItemVisibilityChecked(False); q = p.elevationProperties(); t = q.terrainProvider(); own = t.layer() if hasattr(t, "layer") else getattr(t, "meshLayer", lambda: None)()
    if own is None or own.name().startswith("Land surface"): t = QgsRasterDemTerrainProvider(); t.setLayer(r); q.setTerrainProvider(t)
    return True
def add(p, J):
    root = p.layerTreeRoot(); old = root.findGroup(J["group"])
    if old is not None: p.removeMapLayers([l.layerId() for l in old.findLayers()]); root.removeChildNode(old)
    g = root.insertGroup(0, J["group"]); bad = []
    for i, L in enumerate(J["layers"]):
        vec = L.get("kind") == "vector"; r = QgsVectorLayer(L["file"], L["title"], "ogr") if vec else QgsRasterLayer(L["file"], L["title"], "gdal")
        if not r.isValid(): bad.append(L["title"]); continue
        if vec: s = {"polygon": QgsFillSymbol, "line": QgsLineSymbol, "point": QgsMarkerSymbol}[L["shape"]].createSimple(L["look"]); r.renderer().setSymbol(s); L.get("label") and write_names(r, L["label"])
        else: style(r, L["ramp"], L["invert"], L.get("span"))
        if L.get("times") and not clock(r, L): print("This QGIS is older than 3.38: the layer", L["title"], "shows only its first time")
        p.addMapLayer(r, False); g.addLayer(r).setItemVisibilityChecked(L.get("show", False))
    if J.get("terrain") and not land(p, g, J["terrain"]): bad.append("Land surface")
    if "time" in J:                                # the second group, and the span and step of the Temporal Controller
        bad += add(p, J["time"]); D = [QDateTime.fromString(x, "yyyy-MM-ddTHH:mm:ss") for x in J["range"]]; [d.setTimeSpec(Qt.TimeSpec.UTC) for d in D]; q = QgsDateTimeRange(*D); s = p.timeSettings(); s.setTemporalRange(q); u = getattr(Qgis, "TemporalUnit", None); step = max(1., J["step_days"]); u and (s.setTimeStepUnit(u.Days), s.setTimeStep(step))
        on = getattr(getattr(Qgis, "TemporalNavigationMode", QgsTemporalNavigationObject), "Animated")
        for k, x in (("NavigationMode", int(getattr(on, "value", on))), ("StartDateTime", J["range"][0] + "Z"), ("EndDateTime", J["range"][1] + "Z")): p.writeEntry("TemporalControllerWidget", "/" + k, x)
        date_label(p, J, step)
        try:                                       # switched on, so that the panel shows the dates at once
            from qgis.utils import iface; c = iface.mapCanvas().temporalController(); c.setNavigationMode(on); c.setTemporalExtents(q); c.setFrameDuration(QgsInterval(step * 86400)); c.rewindToStart()
        except Exception as e: iface is None or print("Open the Temporal Controller (View > Panels) and press its green button to see the dates:", e)      # without a window the project holds the same
    return bad
