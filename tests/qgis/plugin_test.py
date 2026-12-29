"""Run the notebook's cells the way the QGIS Notebook plugin does, inside a QGIS application."""
import sys, json, traceback, os, time
from io import StringIO
from qgis.core import *
app = QgsApplication([], True); app.initQgis(); nb = json.load(open(sys.argv[1])); os.chdir("/")
class I: pass
ns = {"__name__": "__main__", "iface": I(), "QgsProject": QgsProject}; edits = dict(a.split("=>") for a in sys.argv[2:])
for n, c in enumerate(nb["cells"]):
    if c["cell_type"] != "code": continue
    s = "".join(c["source"])
    for a, b in edits.items(): s = s.replace(a, b)
    o = sys.stdout; sys.stdout = StringIO(); t = time.time()
    try:
        try: eval(s, ns)
        except SyntaxError: exec(s, ns)
        out = sys.stdout.getvalue(); sys.stdout = o; print(f"--- cell {n} ok {time.time()-t:.1f}s\n{out[-900:]}")
    except Exception: sys.stdout = o; print("--- cell", n, "FAILED"); traceback.print_exc(); break
p = QgsProject.instance(); print("layers in project:", [l.name() for l in p.mapLayers().values()], "valid", all(l.isValid() for l in p.mapLayers().values()))
import matplotlib; print(matplotlib.get_backend(), "windows", len(ns["plt"].get_fignums()) if "plt" in ns else 0)
sys.stdout.flush(); os._exit(0)
