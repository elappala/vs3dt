"""Check that QGIS shows the right band of the time-enabled layers: run through qpy.sh with the .qgz or the maps folder of a run."""
import sys, os, json, glob
from qgis.core import *; from qgis.PyQt.QtCore import *; from qgis.PyQt.QtGui import *
import numpy as np
from osgeo import gdal
gdal.UseExceptions()
app = QgsApplication([], False); app.initQgis(); ns = {"__name__": "x"}; exec(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../tools/vs3dt_layers.py"), encoding="utf-8").read(), ns)
bad = 0
for f in sorted(glob.glob(sys.argv[1] + "/time/*.tif")):
    d = gdal.Open(f); n = d.RasterCount; ends = [d.GetRasterBand(m + 1).GetDescription().replace(" ", "T") for m in range(n)]; t0 = QDateTime.fromString(sys.argv[2], "yyyy-MM-dd").toString("yyyy-MM-ddTHH:mm:ss"); when = list(zip([t0] + ends[:-1], ends)); r = QgsRasterLayer(f, "x", "gdal"); A = d.ReadAsArray(); A = A if A.ndim == 3 else A[None]; g = A[:, :, :]; ok = g[0] != -9999; lo, hi = float(np.percentile(g[:, ok], 1)), float(np.percentile(g[:, ok], 99.5)); hi = max(hi, lo + 1e-6)
    ns["style"](r, "Greys", False, (lo, hi)); assert ns["clock"](r, dict(times=when)); p = QgsMapSettings(); p.setLayers([r]); p.setDestinationCrs(r.crs()); p.setExtent(r.extent()); w, h = d.RasterXSize, d.RasterYSize; p.setOutputSize(QSize(3 * w, 3 * h)); p.setIsTemporal(True); worst = 0
    for m in {0, n // 2, n - 1}:
        a, b = (QDateTime.fromString(x, "yyyy-MM-ddTHH:mm:ss") for x in when[m]); [x.setTimeSpec(Qt.TimeSpec.UTC) for x in (a, b)]; mid = a.addSecs(a.secsTo(b) // 2); p.setTemporalRange(QgsDateTimeRange(mid, mid)); j = QgsMapRendererSequentialJob(p); j.start(); j.waitForFinished(); im = j.renderedImage().convertToFormat(QImage.Format.Format_RGB32); q = im.constBits(); q.setsize(im.sizeInBytes() if hasattr(im, "sizeInBytes") else im.byteCount()); px = np.frombuffer(q, np.uint8).reshape(3 * h, -1, 4)[1::3, 1:3 * w:3, 0].astype(float)
        c = QgsStyle.defaultStyle().colorRamp("Greys"); want = np.interp(np.clip((g[m] - lo) / (hi - lo), 0, 1), np.linspace(0, 1, 11), [c.color(k / 10).blue() for k in range(11)]); worst = max(worst, float(np.percentile(np.abs(px - want)[ok], 98)))
    bad += worst > 4; print(f"{os.path.basename(f):34s}{n:4d} bands, largest difference of the drawn colour {worst:.1f} of 255")
print("PASS" if not bad else "FAIL"); sys.stdout.flush(); os._exit(int(bad > 0))
