#!/usr/bin/env python3
"""Make VS3DT_ArcGIS_Workflow.ipynb from the QGIS notebook: python3 arcgis/make_arcgis_notebook.py <QGIS notebook> <new notebook>

Only what touches the GIS program differs. Every replacement must be found exactly, so a change of the QGIS notebook that this file doesn't know stops it."""
import json, sys
nb = json.load(open(sys.argv[1], encoding="utf-8")); T = ["".join(c["source"]) for c in nb["cells"]]
def sub(old, new, count=1):
    n = sum(t.count(old) for t in T); assert n == count, f"found {n} times, not {count}: {old[:80]}"
    T[:] = [t.replace(old, new) for t in T]
def part(start, stop, new):
    i = next(k for k, t in enumerate(T) if start in t); a = T[i].index(start); b = T[i].index(stop, a); T[i] = T[i][:a] + new + T[i][b:]
# ---- text
sub("# VS3DT: build, run and look at a model from QGIS", "# VS3DT: build, run and look at a model from ArcGIS Pro")
sub("| 11 | Interactive slicer |", "| 11 | Interactive slicer, in a window of its own |")
sub("| 12 | Maps and time-enabled layers into QGIS |", "| 12 | Maps and time-enabled layers into ArcGIS Pro |")
part("**In QGIS:** open it", "**The guided setup**", "**In ArcGIS Pro:** first add the toolbox VS3DT.pyt and run its tool *Install or update VS3DT*. Then open this notebook from the Catalog pane (Notebooks > Add Notebook, in the VS3DT folder) and run the cells from the top. Figures appear under the cells, and every figure is also saved in the run's `plots` folder.\n\n")
part("**The guided setup**", "**Or by hand in QGIS:**", "**The guided setup** finds everything for you. Use the tools 1 to 8 of the toolbox VS3DT: you click an outlet on the map, and the tools offer the sources of elevation, soils, geology, weather and vegetation. They can build and run the model themselves, or you put the name that you gave the model in SETUP below.\n\n")
part("**Or by hand in QGIS:**", "Set SOURCE and SECTION to None.", "**Or by hand:** add the DEM to the map, make a point feature class with one point on the stream at the outlet, and put the two layer names in DEM and OUTLET. ")
part("In QGIS a window opens with", "Drag a line, or the ends", "A window opens beside ArcGIS Pro, with a map and three cutting lines: west-east, south-north, and a line A-B in any direction. The notebook goes on meanwhile. ")
i = next(k for k, t in enumerate(T) if "The plugin opens the same window" in t); T[i] = T[i][:T[i].index("The plugin opens the same window")] + "The toolbox opens the same window for any finished run: tool *Move slices through a run*."
sub("## 12. Maps and time-enabled layers into QGIS", "## 12. Maps and time-enabled layers into ArcGIS Pro")
part("Each layer is one GeoTIFF with a band", "A band covers", "Each layer is one netCDF file with a time axis, and ArcGIS Pro shows the map of the moment. Use the time slider at the top of the map view, or the Time tab: it holds the first and the last day of the run. Press play. ")
part("This needs QGIS 3.38", "\n\nWrites GeoTIFFs", "")
part("In QGIS they are added", "Your project file", "They are added to the active map of the open project, in a group named after the run, which replaces the layers of an earlier run of that name. ")
sub("use the guided setup (Plugins > VS3DT)", "use the guided setup (tools 1 to 8 of the toolbox VS3DT)"); sub("draw SECTION as a line layer in QGIS", "draw SECTION as a line feature class")
# ---- settings
sub("# --- Area. A name in the QGIS Layers panel, or a file ---", "# --- Area. The name of a layer in the map, or a file ---"); sub("or the name of a line layer in QGIS.", "or the name of a line layer in the map."); sub("# --- Time-enabled layers for the Temporal Controller of QGIS (section 12) ---", "# --- Time-enabled layers for the time slider of ArcGIS Pro (section 12) ---"); sub("# layer = a polygon layer in QGIS, or a file", "# layer = a polygon layer in the map, or a file")
sub('# the VS3DT folder. "auto" = the folder of this notebook, ~/VS3DT', '# the VS3DT folder. "auto" = the one of the tool "Install or update VS3DT"')
# ---- code
part("try:\n    from qgis.core import QgsProject", "import matplotlib.pyplot as plt", '''def _find():
    note = Path(os.environ.get("APPDATA") or Path.home() / ".config") / "VS3DT" / "arcgis.json"
    c = [Path(VS3DT_DIR).expanduser()] if VS3DT_DIR != "auto" else ([Path(json.loads(note.read_text(encoding="utf-8"))["home"])] if note.exists() else []) + [Path.cwd(), Path("~/VS3DT").expanduser()]
    for d in c:
        if (d / "tools/vs3dt_tools.py").exists(): return d.resolve()
    raise FileNotFoundError("Run the tool 'Install or update VS3DT' of the toolbox, or set VS3DT_DIR to the folder that holds tools/vs3dt_tools.py")
ROOT = _find(); sys.path[:0] = [str(d) for d in (ROOT / "tools", ROOT / "python_packages") if d.is_dir() and str(d) not in sys.path]
try:
    import arcpy, vs3dt_pro as pro
    try: arcpy.mp.ArcGISProject("CURRENT"); IN_PRO = True
    except OSError: IN_PRO = False                 # a notebook outside ArcGIS Pro, with the Python of ArcGIS Pro
except ImportError: IN_PRO = False
''')
part("if not v.EXE.exists():\n", "_processes = PROCESSES", 'if os.name == "nt":                                # the coordinate systems of GDAL\n    _p = Path(sys.exec_prefix) / "Library/share"; osr.SetPROJSearchPaths([str(_p / "proj")]); gdal.SetConfigOption("GDAL_DATA", str(_p / "gdal"))\nif not v.EXE.exists(): raise FileNotFoundError(f"{v.EXE} is missing. Run the tool \'Install or update VS3DT\' of the toolbox")\n')
sub('"""Save a figure, and open it: in a window in QGIS, under the cell in Jupyter."""', '"""Save a figure, and show it under the cell."""'); sub("    if IN_QGIS: f.show()\n    else: plt.show()\n", "    plt.show()\n")
sub('"""Path or source of a QGIS layer name, or of a file (relative to the VS3DT folder)."""', '"""File of a layer in the maps of the project, or a file (relative to the VS3DT folder)."""')
part("    if IN_QGIS:\n        for L in Qgs", "    f = Path(str(name).split", '''    if IN_PRO:
        for L in (l for m in arcpy.mp.ArcGISProject("CURRENT").listMaps() for l in m.listLayers(str(name))):
            f = DATA / ("layer_" + "".join(c if c.isalnum() else "_" for c in str(name)) + (".tif" if L.isRasterLayer else ".shp"))          # a copy, since GDAL does not read every kind of geodatabase
            if arcpy.Exists(str(f)): arcpy.management.Delete(str(f))
            arcpy.management.CopyRaster(L, str(f)) if L.isRasterLayer else arcpy.management.CopyFeatures(L, str(f)); return str(f)
''')
sub("is neither a layer in the QGIS project nor a file", "is neither a layer in the ArcGIS project nor a file"); sub('"\\nInside QGIS:", IN_QGIS)', '"\\nInside ArcGIS Pro:", IN_PRO)')
i = next(k for k, t in enumerate(T) if t.startswith('if MODEL == "3D" and IN_QGIS: import vs3dt_slicer')); T[i] = '''if MODEL == "3D":
    py = next((str(f) for f in (Path(sys.exec_prefix) / "pythonw.exe", Path(sys.exec_prefix) / "bin/python3") if f.exists()), sys.executable)      # inside ArcGIS Pro, sys.executable is ArcGIS Pro itself
    subprocess.Popen([py, "-X", "utf8", str(ROOT / "tools/vs3dt_slicer.py"), str(RUN)], cwd=ROOT); print("The slicer opens in a window of its own")'''
sub('QW = (ROOT / "tools/vs3dt_layers.py").read_text(encoding="utf-8")\n', "")
sub('if MODEL == "3D":\n    day = f"day', 'if MODEL == "3D":\n    if IN_PRO: pro.remove(RUN)                     # Windows does not let a file be changed that a map has open\n    day = f"day')
part("    if IN_QGIS:\n        ns = ", "else: print(\"Maps need", '''    if IN_PRO: r = pro.work("show", dict(folder=str(RUN), time=bool(TIME_LAYERS), last=True), None); print(f"{len(r['layers'])} maps added to the project")
    else: print("The maps are in", MAPS, "\\nOpen them in ArcGIS Pro with the tool 'Open a finished run'")
''')
left = [(k, l[:120]) for k, t in enumerate(T) for l in t.split("\n") if "qgis" in l.lower()]; assert not left, left
for c, t in zip(nb["cells"], T):
    c["source"] = t.splitlines(True)
    if c["cell_type"] == "code": compile(t, "cell", "exec"); c["outputs"], c["execution_count"] = [], None
nb["metadata"]["kernelspec"] = dict(display_name="ArcGISPro", language="Python", name="python3"); json.dump(nb, open(sys.argv[2], "w", encoding="utf-8"), indent=1, ensure_ascii=False); print("made", sys.argv[2])
