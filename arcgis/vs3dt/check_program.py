"""Checks the Python packages and the VS3DT program: python check_program.py <VS3DT folder> check|compile"""
import importlib, os, sys
from pathlib import Path
home = Path(sys.argv[1]); sys.path.insert(0, str(home / "tools")); bad = []
print(f"Python {sys.version.split()[0]}")
for n in ("numpy", "scipy", "matplotlib", "shapely", "osgeo.gdal", "netCDF4"):
    try: m = importlib.import_module(n); v = getattr(m, "__version__", ""); print(f"  {n} {v}"); n == "shapely" and int(v.split(".")[0]) < 2 and bad.append("shapely 2 or later")
    except ImportError as e: bad.append(n.split(".")[0]); print(f"  {n}: {e}")
if bad: print("Missing in the Python of ArcGIS Pro: " + ", ".join(bad)); sys.exit(1)
if os.name != "nt": sys.exit(0)
import vs3dt_windows as w
if sys.argv[2] == "compile": w.compile_all()
sys.exit(0 if w.check() else 1)
