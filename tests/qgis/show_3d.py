"""3D and globe views of a finished run: QPA=cocoa qpy.sh show_3d.py <run folder, only read> <new empty folder>. Opens test windows for some seconds. The views of QGIS are made here as QGIS makes them."""
import ctypes, faulthandler, glob, os, shutil, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from qgis.PyQt.QtGui import *; from qgis.PyQt.QtCore import *
f = QSurfaceFormat(); f.setRenderableType(QSurfaceFormat.RenderableType.OpenGL); f.setDepthBufferSize(24); f.setSamples(4); f.setStencilBufferSize(8); f.setVersion(4, 1); f.setProfile(QSurfaceFormat.OpenGLContextProfile.CoreProfile); QSurfaceFormat.setDefaultFormat(f); QCoreApplication.setAttribute(Qt.ApplicationAttribute.AA_ShareOpenGLContexts)
import numpy as np
from qgis.core import *; from qgis.gui import *; from qgis._3d import *; from qgis.PyQt import sip; from qgis.PyQt.QtWidgets import *
import vs3dt_show as w, vs3dt_globe as vg
app = QgsApplication([], True); app.initQgis(); src, out = map(Path, sys.argv[1:3]); d = out / "runs" / "solid"; shutil.copytree(src, d, ignore=shutil.ignore_patterns("*.vtk", "plots", "globe", "calibration")); bad = []; p = QgsProject.instance(); faulthandler.enable()
def ok(t, c, x=""): print("PASS" if c else "FAIL", t, x, flush=True); c or bad.append(t)
def spin(s):
    a = time.time()
    while time.time() - a < s: app.processEvents(); time.sleep(.01)
lib = ctypes.CDLL(glob.glob(os.environ["QAPP"] + "/Contents/Frameworks/libqgis_3d*.dylib")[0]); put = lib._ZN14Qgs3DMapCanvas14setMapSettingsEP16Qgs3DMapSettings; put.argtypes = [ctypes.c_void_p] * 2; put.restype = None; hold = []
class S6(ctypes.Structure): _fields_ = [("d", ctypes.c_void_p), ("p", ctypes.c_void_p), ("n", ctypes.c_ssize_t)]
class S5(ctypes.Structure): _fields_ = [("ref", ctypes.c_int), ("size", ctypes.c_int), ("alloc", ctypes.c_uint), ("pad", ctypes.c_uint), ("off", ctypes.c_ssize_t), ("t", ctypes.c_uint16 * 400)]
def qs(t):                                                        # a QString, since Python cannot save the picture of a 3D view
    a = (ctypes.c_uint16 * (len(t) + 1))(*map(ord, t), 0); hold.append(a)
    if int(qVersion().split(".")[0]) >= 6: q = S6(None, ctypes.addressof(a), len(t)); hold.append(q); return ctypes.addressof(q)
    s = S5(-1, len(t), 0, 0, 24); [s.t.__setitem__(k, ord(x)) for k, x in enumerate(t)]; r = ctypes.c_void_p(ctypes.addressof(s)); hold.extend([s, r]); return ctypes.addressof(r)
def shot(c, n): s = lib._ZN14Qgs3DMapCanvas11saveAsImageERK7QStringS2_; s.argtypes = [ctypes.c_void_p] * 3; s.restype = None; f = str(out / n); s(sip.unwrapinstance(c), qs(f), qs("PNG")); spin(1.5); return QImage(f)
class I:
    def __init__(s): s.w = QMainWindow(); s.c = QgsMapCanvas(); s.w.setCentralWidget(s.c); s.w.resize(500, 400); s.w.show(); s.v = []; s.b = QgsLayerTreeMapCanvasBridge(p.layerTreeRoot(), s.c)
    def mainWindow(s): return s.w
    def mapCanvas(s): return s.c
    def mapCanvases3D(s): return s.v
    def createNewMapCanvas3D(s, name, mode=None):
        g = mode is not None and mode == Qgis.SceneMode.Globe; m = Qgs3DMapSettings(); m.setCrs(QgsCoordinateReferenceSystem("EPSG:4978") if g else p.crs()); m.setTransformContext(p.transformContext()); m.setPathResolver(p.pathResolver()); m.setLayers(s.c.layers()); m.setTerrainRenderingEnabled(True); m.setBackgroundColor(QColor(60, 60, 90))
        if not g: e = s.c.extent(); m.setExtent(e); m.setOrigin(QgsVector3D(e.center().x(), e.center().y(), 0)); m.setLightSources([QgsDirectionalLightSettings()]); m.configureTerrainFromProject(p.elevationProperties(), e) if hasattr(m, "configureTerrainFromProject") else None
        c = Qgs3DMapCanvas(); c.resize(700, 480); put(sip.unwrapinstance(c), sip.unwrapinstance(m)); sip.transferto(m, None); c.show(); s.v.append(c); s.c.layersChanged.connect(lambda: c.mapSettings().setLayers(s.c.layers())); return c
def colours(i): q = [(c.red(), c.green(), c.blue()) for c in (QColor(i.pixel(x, y)) for x in range(0, i.width(), 9) for y in range(0, i.height(), 9))]; return len({tuple(v // 16 for v in c) for c in q})
face = I(); D = w.window(face, out / "runs"); D.do(); app.processEvents(); L = vg.land(p, d); ok("the land surface is in the project", L is not None and L.isValid()); ok("and it is the terrain of the project", vg.land(p) is not None and vg.land(p).id() == L.id()); own = [f for f in d.rglob("*") if f.is_file()]
D.solid(False); print(D.note.text()); spin(4); a = shot(face.v[0], "view3d.png") if face.v else QImage(); ok("a 3D view with the maps on it", len(face.v) == 1 and "No 3D" not in D.note.text() and colours(a) > 25, colours(a) if not a.isNull() else "")
D.solid(True); print(D.note.text()); spin(5); T = [l for l in p.mapLayers().values() if l.customProperty("vs3dt_globe")]; ok("the relief layer for the globe", len(T) == 1 and T[0].isValid(), T and T[0].name()); b = shot(face.v[-1], "globe.png") if len(face.v) > 1 else QImage(); ok("a globe view with the map on the relief", len(face.v) == 2 and not b.isNull() and colours(b) > 25, colours(b) if not b.isNull() else "")
print(D.note.text()) ; r = p.timeSettings().temporalRange(); face.c.setTemporalRange(QgsDateTimeRange(r.begin(), r.begin().addDays(2))); D.solid(True); spin(4); T = [l for l in p.mapLayers().values() if l.customProperty("vs3dt_globe")]; ok("pressed again: one relief layer with the date, the same view", len(T) == 1 and r.begin().toString("MMM d, yyyy") in T[0].name() and len(face.v) == 2 and len(list((d / "maps/globe").glob("relief_*"))) == 1); m = QgsMapSettings(); m.setLayers(T); m.setDestinationCrs(L.crs()); m.setExtent(L.extent()); m.setOutputSize(QSize(200, 200)); m.setBackgroundColor(QColor("white")); j = QgsMapRendererSequentialJob(m); j.start(); j.waitForFinished(); ok("it does not cover the flat map", colours(j.renderedImage()) == 1)
z, box, crs = vg.heights(L); k = vg.exaggeration(z, box[2] - box[0]); ok("vertical scale", 1 <= k <= 20, k); f = out / "p.qgz"; ok("saved with the project", p.write(str(f))); p.clear(); p.read(str(f)); ok("and there after opening it again", vg.land(p) is not None and all(l.isValid() for l in p.mapLayers().values()), [l.name() for l in p.mapLayers().values() if not l.isValid()])
face.v.clear(); print("ALL PASS" if not bad else f"FAILED: {bad}"); sys.stdout.flush(); os._exit(len(bad))
