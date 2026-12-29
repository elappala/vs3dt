import nbformat as nf
C=[]; md=lambda s:C.append(nf.v4.new_markdown_cell(s.strip())); py=lambda s:C.append(nf.v4.new_code_cell(s.strip("\n")))
md("""
# VS3DT: build, run and look at a model from QGIS

**A DEM and an outlet point are enough.** The notebook works out the watershed and its streams from them, makes a rectangular or a Voronoi grid whose columns follow the land surface, reads van Genuchten soils from **POLARIS** or another source, adds geologic units, daily weather, land cover and rooting depths if you wish, builds a **VS3DT** model in one, two or three dimensions, runs it on several cores, and shows maps, sections, 3-D blocks and slices of the grid.

| Section | What it does |
|---|---|
| 1 | Settings: the only cell you need to edit |
| 2 | Start-up and checks |
| 3 | Watershed, land surface and grid |
| 4 | Soils and geologic units |
| 5 | Weather, vegetation and boundaries, and a look at a weather scenario |
| 6 | Write the input and run VS3DT |
| 7 | The hydrologic cycle and streamflow |
| 8 | Maps (2-D): layer, depth or elevation |
| 9 | Vertical slices: row, column or any line |
| 10 | 3-D views: cut block and standing slices |
| 11 | Interactive slicer |
| 12 | Maps and time-enabled layers into QGIS |
| 13 | Calibration to a USGS gauge and to water quality samples, and uncertainty |
| 14 | Scenarios of weather and land management: irrigation, fertilizer, harvests, wastewater, biosolids, crops from the SWAT+ database, land cover change, cover crops and tillage on areas that you choose |
| 15 | VS3DT beside ParFlow and MODFLOW 6 |

**In QGIS:** open it with the Notebook plugin (Plugins > Notebook) and run the cells from the top. That panel shows text only, so each figure opens in its own window, where 3-D views can be turned with the mouse. **In Jupyter or VS Code:** figures appear under the cells. Every figure is also saved in the run's `plots` folder.

The settings below build an example watershed from its DEM and outlet on a Voronoi grid, as an example.

**The guided setup** finds everything for you. Open `VS3DT_Start.command` in the VS3DT folder: QGIS opens on a map of the United States, you click an outlet, and small windows offer the sources of elevation, soils, geology, weather and vegetation. It can build and run the model itself, or you put the name that you gave the model in SETUP below.

**Or by hand in QGIS:** add the DEM to the project, make a point layer with one point on the stream at the outlet (Layer > Create Layer > New Temporary Scratch Layer is fine), and put the two layer names in DEM and OUTLET. Set SOURCE and SECTION to None. Everything else can stay as it is.
""")
md("## 1. Settings: edit this cell")
py('''
VS3DT_DIR = "auto"        # the VS3DT folder. "auto" = the folder of this notebook, ~/VS3DT
SETUP     = None          # the name of a model made with the guided setup, such as "my_area". Its choices replace the settings below
RUN_NAME  = "coastal_example"   # folder under VS3DT/runs. A run with the same name is replaced

# --- Area. A name in the QGIS Layers panel, or a file ---
DEM       = "../dem.tiff"       # elevation, m. A DEM in degrees or feet is changed to UTM metres
OUTLET    = "../outlet.shp"     # point layer with the watershed outlet, or (x, y) in the DEM's coordinates. None = use WATERSHED
SNAP_M    = 100.0         # the outlet moves to the largest stream within this distance, m
STREAM_KM2 = 0.10         # a stream starts where this much land drains to one place, km2
MORE_OUTLETS = []         # [(x, y), ...] in the DEM's coordinates: outlets of adjacent watersheds that are added to the area. Each keeps its own outlet
STREAM_NAMES = True       # True = the names of the streams are read from the USGS once and written on the maps
STREAM_NAME = None        # your own name for the stream at the outlet, in place of the official one
WATERSHED = None          # only without OUTLET: polygon layer, or a raster with values above 0 inside. None = the whole box
BOX       = None          # (xmin, ymin, xmax, ymax) in the DEM's coordinates to use a part. None = all of the DEM

# --- Grid. Layers follow the land surface in both kinds ---
GRID      = "voronoi"     # "voronoi" = polygons, small along the streams; "rectangular" = square cells of CELL_M
VORONOI_M = (30.0, 80.0)  # width of the Voronoi cells along the streams and far from them, m
CELL_M    = 50.0          # size of the square cells, m
LAYERS_M  = [.1, .2, .3, .4, .5, 1., 1.5, 2., 4., 5.]     # layer thicknesses from the land surface down, m

# --- Dimensions ---
MODEL     = "3D"          # "3D"; "2D" = a vertical section along SECTION; "1D" = one column at the first point of SECTION
SECTION   = None          # [(x, y), (x, y), ...], or the name of a line layer in QGIS. None = across the middle of the area. Also used for the slices of section 9

# --- Soils ---
SOILS     = "polaris"     # "polaris", "ssurgo" or "soilgrids": downloaded for this area and kept in the run's data folder. Or a saved .npz from an earlier run
K_X       = 1.0           # multiplier on the POLARIS conductivity
KZ_RATIO  = 0.5           # vertical / horizontal conductivity
DEEP_K    = {8: .4, 9: .4, 10: .4}     # {layer number: conductivity, m/day} where POLARIS (0 to 2 m) does not apply. {} = the 1-2 m value
MIN_N     = 1.1           # smallest van Genuchten n
SS        = 1e-5          # specific storage, 1/m
AIR_ENTRY_M = 0.02        # smallest suction at which the soil starts to drain, m. Without it, soils with n below 2 can stop the solver near saturation

# --- Geologic units below the soil (optional). They replace DEEP_K ---
GEOLOGY   = None          # "framework" (USGS aquifers, only in some regions), "sgmc" (state geologic maps) or "macrostrat". Properties: data/geology/geology_units.csv
SOIL_DEPTH_M = 2.0        # the soil values reach this deep. Over hard rock they reach down to bedrock

# --- Weather: one line per period: (days, rain m/day, potential evaporation m/day, potential transpiration m/day) ---
PERIODS   = [(2, .030, 0, 0), (8, 0, .001, .003), (1, .060, 0, 0), (9, 0, .001, .003)]
RAIN_CSV  = None          # or a daily file with columns date, rain_in; with CSV_START, CSV_END, and PET_M_DAY for the days without rain
CSV_START, CSV_END, PET_M_DAY = "2026-10-01", "2026-10-31", .003
CLIMATE   = None          # daily weather from START on, in place of PERIODS: "best" (compared with nearby gauges), "prism", "gridmet", "daymet", "aorc" (hourly rain), or a CSV with date, rain_mm, eto_mm
START, END, DAYS = "2025-09-01", None, 30       # first day, and the last day or the number of days
ETO       = "gridmet"     # reference evapotranspiration: "gridmet", or "prism" or "daymet" for Hargreaves from temperature
WEATHER_SCENARIO = None   # other weather for a scenario beside the finished model (section 14); section 5 shows its months. Needs CLIMATE. The run itself keeps its weather
                          # dict(rain=.8, warmer_c=2.) = 20 % less rain and 2 degrees C warmer. Each can also be twelve numbers, January to December. et = factor on the evaporative demand; without it, the demand follows warmer_c
                          # dict(wet_year=dict(percent=80, years=30, data="daily")) = the 80 % wet year of the last 30 years or more, from the rain source of CLIMATE, day by day
                          # dict(wet_year=dict(percent=80, years=30, data="monthly", steady_days=1000)) = its twelve months, each near steady state, for the depth and elevation of the water table in each month
                          # warmup=True gives the warm-up the changed weather too, for a climate that has lasted
VEGETATION = None         # "nlcd" or "landfire": rooting depth and water demand by land cover, in place of ROOT_M. Properties: data/vegetation/landcover_classes.csv
ROOTS_TO_WATER = False    # True = no roots below the starting water table
ROOT_M    = 0.9           # rooting depth, m
WATER_TABLE_M = 1.5       # depth to the water table at the start, m

# --- Water on the land surface: runoff, streams, snow and wet leaves ---
OVERLAND  = True          # True = water runs over the land and down the streams, and can soak in on its way. False = it leaves the model where it stands
WAVE      = "diffusive"   # "diffusive" (with backwater) or "kinematic" (as in ParFlow)
MANNING   = 0.10          # roughness of the land, s/m^(1/3). With VEGETATION it comes from the land cover: column manning_n of landcover_classes.csv
MANNING_STREAM = 0.045    # roughness of the streams
STREAM_WIDTH, STREAM_DEPTH = (1.29, .6), (.13, .4)      # width and bank height of a stream, m: a * (drained km2) ** b. These are the defaults of QSWAT+, for streams without a known section
CHANNEL_SIDE = 2.0        # streams are trapezoids: metres across for each metre up the bank (an assumption where no section is known). None = wide rectangles without friction on the banks, as before version 1.6
CHANNEL_SECTIONS = ["auto"]  # known sections of the streams: "auto" = from the discharge measurements of the USGS in the watershed; or the path of your own table of surveyed or reported sections; both may stand in the list. They come into data/channels/sections.csv, which you can edit
FILL_M    = 0.5           # hollows of the land surface up to this deep are filled; deeper ones stay and hold water
CANOPY_MM = 1.0           # water that wet leaves hold, mm. With VEGETATION it comes from the land cover: column canopy_mm
SNOW      = True          # snow falls and melts by the daily temperature of CLIMATE
MELT_MM   = 3.0           # snowmelt, mm per day and degree C
LAPSE     = -6.5          # change of temperature with height, degrees C per km, from the mean height of the watershed
CULVERTS  = None          # "auto" = roads over streams are found, and get a culvert where the elevations still hold the road fill. Or your own table with x, y, width_m, height_m, fill_m. None = no culverts
CULVERT_HIGH_M = 1.2      # height of a culvert whose size is not in the National Bridge Inventory (an assumption); it is as wide as the stream
USGS_GAUGE = None         # "auto" = compare with the USGS stream gauges inside the watershed; or a site number such as "02132500"; None = no comparison
WATER_USE = None          # "auto" = irrigation, wastewater spread on land and discharges of treatment plants, from the reports to the state of the watershed, the USGS and the EPA. They come into tables in data/water_use, which you can edit. None = no water use
WELLS     = "below"       # irrigation wells: "below" = they reach deeper than the model, so their water is new to it; "model" = they take it from the lowest layer
CALIBRATION = {}          # factors found by calibration (tools/vs3dt_calibrate.py): et, roots, soil_k, rock_k, rock_por, land_n, stream_n, and for the water quality k_bod, k_denit, sod, reaeration, soil_o2, no3_load, cl_load, bod_load. {"et": .7} takes 70 % of the evaporative demand
GAUGES    = []            # [(x, y, "name"), ...] in the DEM's coordinates: places on streams that get a hydrograph too, besides the outlet. Each moves to the nearest stream within 100 m
LOG_FLOW  = True          # hydrographs with a logarithmic axis; False = linear

SPINUP_DAYS = 0           # warm-up before the first day, on the average weather of the year before it (or of PERIODS), so that the water table finds its own level. 1000 is a good value; 0 = none

# --- Solute (optional): rain that falls inside SOURCE carries concentration 1 ---
TRANSPORT = True
SOURCE    = (500., 900., 1000., 1300.)       # (xmin, ymin, xmax, ymax), or the name of a polygon layer. None = no solute
DISPERSIVITY_M = (5., .5, .05)                           # longitudinal, transverse horizontal, transverse vertical

# --- Water quality (optional): dissolved oxygen, nitrate as nitrogen, chloride and BOD, in the soil, the groundwater and the streams ---
QUALITY   = None          # True = with the starting values of tools/vs3dt_quality.py (DEFAULT, RATES) and samples from the Water Quality Portal. Or your own values:
                          # {"constituents": ["do", "no3"], "rain": {"no3": .3}, "start": {"cl": 12}, "irrigation": {...}, "effluent": {"no3": 8}, "rates": {"k_denit_soil": .05}, "own_file": "samples.csv", "sod_file": "bed.csv"}
                          # sod_file: oxygen demand of the stream bed at places, a CSV with lat, lon and sod (g/m2 and day). It holds from each place up to the next one. rates["sod"] is for streams without one
                          # What the land adds, kg per ha and year, is in data/quality/land_loads.csv after the first run: edit it, and run again. Needs MODEL = "3D" and VEGETATION

# --- Run ---
PROCESSES = "auto"        # "auto" = one for each fast core of this computer (8 on an M1 Max), also for models of the guided setup. Or your own number
OUTPUT_DAYS = 2           # save the fields this often, and at the end of each period

# --- Time-enabled layers for the Temporal Controller of QGIS (section 12) ---
TIME_LAYERS = True        # one layer for every input and output that changes with time
TIME_PIXEL_M = None       # size of their pixels, m. None = the size of the cells along the streams
''')
md("## 2. Start-up and checks")
py('''
import os, sys, json, shutil, subprocess, time, glob, importlib
from pathlib import Path
import numpy as np

try:
    from qgis.core import QgsProject, QgsApplication
    IN_QGIS = QgsApplication.instance() is not None and globals().get("iface") is not None
except ImportError: IN_QGIS = False
def _find():
    c = [Path(VS3DT_DIR).expanduser()] if VS3DT_DIR != "auto" else [Path.cwd(), Path("~/VS3DT").expanduser()]
    if IN_QGIS and VS3DT_DIR == "auto" and QgsProject.instance().homePath(): h = Path(QgsProject.instance().homePath()); c += [h, h / "VS3DT"]
    for d in c:
        if (d / "tools/vs3dt_tools.py").exists(): return d.resolve()
    raise FileNotFoundError("Set VS3DT_DIR to the folder that holds tools/vs3dt_tools.py")
ROOT = _find(); sys.path[:0] = [str(ROOT / "tools")] if str(ROOT / "tools") not in sys.path else []
import matplotlib
if IN_QGIS: matplotlib.use("QtAgg", force=True)
import matplotlib.pyplot as plt
import vs3dt_tools as v, vs3dt_voronoi as vv, vs3dt_watershed as ww, vs3dt_sources as vs, vs3dt_water_use as wu, vs3dt_hydro as hy, vs3dt_names as vn, vs3dt_quality as wq
for _m in (vv, ww, v, vs): importlib.reload(_m)
from osgeo import gdal, ogr, osr
gdal.UseExceptions(); ogr.UseExceptions()
if not v.EXE.exists():
    print("Compiling VS3DT ..."); r = subprocess.run(["make", "all" if shutil.which("mpif90") or os.path.exists("/opt/homebrew/bin/mpif90") else "serial"], cwd=ROOT, capture_output=True, text=True); importlib.reload(v)
    if r.returncode: raise RuntimeError(r.stderr[-1500:] + "\\nVS3DT needs: brew install gcc open-mpi")
_processes = PROCESSES
if SETUP:                                          # the choices of the guided setup
    _s = vs.load_setup(ROOT / "runs" / SETUP if (ROOT / "runs" / str(SETUP)).exists() else SETUP)
    if _s.get("unfinished"): raise ValueError(f"The guided setup of '{SETUP}' is not finished ({', '.join(_s['unfinished'])}). Continue it in the first window of the guided setup")
    RUN_NAME, DEM, OUTLET, SNAP_M, STREAM_KM2, WATERSHED, BOX = Path(_s["folder"]).name, _s["dem"], tuple(_s["outlet"]), _s.get("snap_run") or _s["snap_m"], _s["stream_km2"], None, None; MORE_OUTLETS, STREAM_NAMES, STREAM_NAME = _s.get("more_outlets") or [], _s.get("stream_names", True), _s.get("stream_name")
    GRID, VORONOI_M, CELL_M, LAYERS_M, MODEL, SECTION = _s["grid"], tuple(_s["voronoi_m"]), _s["cell_m"], _s["layers_m"], _s["model"], None; SOILS, KZ_RATIO, DEEP_K, GEOLOGY, SOIL_DEPTH_M = _s["soils"], _s["kz_ratio"], {}, _s["geology"] or None, _s["soil_depth_m"]
    RAIN_CSV, CLIMATE, START, END, VEGETATION, ROOTS_TO_WATER, WATER_TABLE_M = None, _s["climate"], _s["climate"]["start"], _s["climate"]["end"], _s["vegetation"] or None, _s["roots_to_water"], _s["water_table_m"]; SPINUP_DAYS = _s["spinup_days"]; TRANSPORT, SOURCE, PROCESSES, OUTPUT_DAYS = False, None, _s["processes"], _s["output_days"]
    OVERLAND, WAVE, FILL_M, MANNING_STREAM, SNOW, MELT_MM, LAPSE, GAUGES, CULVERTS, CULVERT_HIGH_M, USGS_GAUGE, WATER_USE, WELLS, CALIBRATION = _s.get("overland", True), _s.get("wave", "diffusive"), _s.get("fill_m", .5), _s.get("manning_stream", .045), _s.get("snow", True), _s.get("melt_mm", 3.), _s.get("lapse", -6.5), _s.get("hydro_points") or [], _s.get("culverts", "auto"), _s.get("culvert_high_m", 1.2), _s.get("usgs_gauge", "auto"), _s.get("water_use", "auto"), _s.get("wells", "below"), _s.get("calibration") or {}; QUALITY = _s.get("quality") or None; STREAM_WIDTH, STREAM_DEPTH = tuple(_s.get("stream_width", (1.29, .6))), tuple(_s.get("stream_depth", (.13, .4))); _c = _s.get("channels") or {}; CHANNEL_SIDE, CHANNEL_SECTIONS = _c.get("side"), (["auto"] if _c.get("usgs") else []) + ([_c["file"]] if _c.get("file") else [])
import vs3dt_laptop as vp; PROCESSES = vp.fast(v, _processes if _processes == "auto" or not SETUP else PROCESSES)      # the parallel version of VS3DT, compiled for this computer the first time
RUN = ROOT / "runs" / RUN_NAME; PLOTS = RUN / "plots"; MAPS = RUN / "maps"; DATA = RUN / "data"
for d in (PLOTS, MAPS, DATA): d.mkdir(parents=True, exist_ok=True)

def show(fig, name):
    """Save a figure, and open it: in a window in QGIS, under the cell in Jupyter."""
    f = fig if hasattr(fig, "savefig") else fig.figure; f.savefig(PLOTS / f"{name}.png", dpi=160, bbox_inches="tight")
    if IN_QGIS: f.show()
    else: plt.show()
    print("Saved", PLOTS / f"{name}.png")
def source(name):
    """Path or source of a QGIS layer name, or of a file (relative to the VS3DT folder)."""
    if IN_QGIS:
        for L in QgsProject.instance().mapLayersByName(str(name)):
            if L.providerType() != "memory": return L.source()
            from qgis.core import QgsVectorFileWriter                    # a scratch layer lives only in QGIS: save a copy
            o = QgsVectorFileWriter.SaveVectorOptions(); o.driverName = "GPKG"; o.layerName = "layer"; f = DATA / ("".join(c if c.isalnum() else "_" for c in str(name)) + ".gpkg"); f.unlink(missing_ok=True)
            e = QgsVectorFileWriter.writeAsVectorFormatV3(L, str(f), QgsProject.instance().transformContext(), o)
            if e[0] != QgsVectorFileWriter.NoError: raise RuntimeError(f"Could not save the layer '{name}': {e[1]}")
            return str(f)
    f = Path(str(name).split("|")[0]).expanduser(); f = f if f.is_absolute() else ROOT / f
    if not f.exists(): raise FileNotFoundError(f"'{name}' is neither a layer in the QGIS project nor a file ({f})")
    return str(f) + (str(name)[str(name).index("|"):] if "|" in str(name) else "")
def open_vector(name):
    s = source(name); path, _, opt = s.partition("|"); d = gdal.OpenEx(path, gdal.OF_VECTOR); opts = dict(o.split("=", 1) for o in opt.split("|") if "=" in o)
    return d, d.GetLayerByName(opts["layername"]) if "layername" in opts else d.GetLayer(int(opts.get("layerid", 0)))
print("VS3DT:", v.EXE, "\\nRun folder:", RUN, "\\nInside QGIS:", IN_QGIS)
''')
md("""
## 3. Watershed, land surface and grid

With an OUTLET, water is routed over the DEM to the lowest neighbour, and out of hollows along the path that rises least. All land that drains to the outlet is the model area. Check the map below against what you know of the area: culverts and ditches that the DEM does not show can move the boundary.

Every column takes the average elevation of the DEM in its cell, and stream cells take the elevation of the stream. The layers follow that surface. Arrays are ordered [layer, row, column] with row 0 in the south; on a Voronoi grid there is one row, and the column is the cell number.
""")
py("""
ds = gdal.Open(source(DEM).split("|")[0]); CRS, full, RES, FEET = ww.dem_frame(ds); sr = osr.SpatialReference(wkt=CRS); sr.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
VOR = GRID.lower().startswith("v") and MODEL == "3D"; SOLUTE = TRANSPORT and SOURCE is not None; LAY = np.array(LAYERS_M, float); NZ = len(LAY)
if GRID.lower().startswith("v") and not VOR: print("A 2D or 1D model uses cells of CELL_M")
def warp(src, how, b, nx, ny, nodata=-1e30):
    a = gdal.Warp("", src, format="MEM", outputBounds=b, width=nx, height=ny, dstSRS=CRS, resampleAlg=how, dstNodata=nodata, outputType=gdal.GDT_Float64).ReadAsArray(); return np.where(a <= nodata / 2, np.nan, a)[::-1]
def burn(name, b, nx, ny):
    '1 inside the polygons of a layer, on a raster with row 0 in the south.'
    d, L = open_vector(name); m = gdal.GetDriverByName("MEM").Create("", nx, ny, 1, gdal.GDT_Byte); m.SetGeoTransform((b[0], (b[2] - b[0]) / nx, 0, b[3], 0, (b[1] - b[3]) / ny)); m.SetProjection(CRS)
    w = gdal.GetDriverByName("Memory" if gdal.GetDriverByName("Memory") else "MEM").Create("", 0, 0, 0, gdal.GDT_Unknown); q = w.CreateLayer("p", sr, ogr.wkbUnknown); a = L.GetSpatialRef(); t = None
    if a is not None: a = a.Clone(); a.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); t = osr.CoordinateTransformation(a, sr)
    L.ResetReading()
    for f in L:
        o = f.GetGeometryRef()
        if o is None: continue
        o = o.Clone(); o.FlattenTo2D()
        if t: o.Transform(t)
        k = ogr.Feature(q.GetLayerDefn()); k.SetGeometry(o); q.CreateFeature(k)
    if not q.GetFeatureCount(): raise ValueError(f"The layer '{name}' is empty")
    gdal.RasterizeLayer(m, [1], q, burn_values=[1]); return m.ReadAsArray()[::-1].astype(float)
def points(name):
    'Points of the first feature of a layer, in the coordinates of the model.'
    d, L = open_vector(name); f = L.GetNextFeature()
    if f is None: raise ValueError(f"The layer '{name}' is empty")
    if L.GetFeatureCount() > 1: print(f"Note: '{name}' has {L.GetFeatureCount()} features; the first one is used")
    q = f.GetGeometryRef().Clone(); a = L.GetSpatialRef()
    if a is not None: a = a.Clone(); a.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); q.Transform(osr.CoordinateTransformation(a, sr))
    q = q if q.GetPointCount() else q.GetGeometryRef(0); return np.array([q.GetPoint_2D(i) for i in range(q.GetPointCount())])
def to_model(xy):
    'Points typed in the coordinates of the DEM, in those of the model (the same unless the DEM is in degrees or feet).'
    a = osr.SpatialReference(wkt=ds.GetProjection()); a.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); return np.array(xy, float) if a.IsSame(sr) else np.array([q[:2] for q in osr.CoordinateTransformation(a, sr).TransformPoints([tuple(map(float, q)) for q in xy])])
box = BOX or full
if BOX: q = to_model([BOX[:2], BOX[2:]]); box = (*q[0], *q[1])

# the watershed and its streams, on DEM cells of 10 m (or the DEM's own size, if that is larger)
Z, org, DC, _ = ww.read_dem(ds, 10., box); zx, zy = org[0] + (np.arange(Z.shape[1]) + .5) * DC, org[1] + (np.arange(Z.shape[0]) + .5) * DC; zb = (org[0], org[1], org[0] + Z.shape[1] * DC, org[1] + Z.shape[0] * DC)
if OUTLET is not None: xy = points(OUTLET)[0] if isinstance(OUTLET, str) else to_model([OUTLET])[0]; MORE = [tuple(map(float, q)) for q in to_model(MORE_OUTLETS)] if len(MORE_OUTLETS) else []
if OUTLET is not None:                              # kept in data/watershed.npz, and worked out again only after a change
    _f = Path(source(DEM).split("|")[0]); SHED_KEY = json.dumps([1, _f.stat().st_size, _f.stat().st_mtime_ns, [round(float(q), 2) for q in (*xy, *box)], STREAM_KM2, SNAP_M, DC, *([[[round(v_, 2) for v_ in q] for q in MORE]] if MORE else [])]); SHED = ww.load_shed(DATA / "watershed.npz", SHED_KEY)
    if SHED: print("The watershed is worked out already")
    else: SHED = ww.delineate(Z, org, DC, xy, STREAM_KM2, SNAP_M, more=MORE); ww.save_shed(DATA / "watershed.npz", SHED, SHED_KEY)
else:
    m = np.isfinite(Z)
    if WATERSHED:
        try: w = gdal.Open(source(WATERSHED).split("|")[0]); m &= np.nan_to_num(warp(w, "near", zb, Z.shape[1], Z.shape[0])) > 0
        except RuntimeError: m &= burn(WATERSHED, zb, Z.shape[1], Z.shape[0]) > 0
    if not m.any(): raise ValueError("No cells are inside the watershed: check WATERSHED and BOX")
    SHED = ww.delineate(Z, org, DC, None, STREAM_KM2, mask=m)
EDGE = SHED["boundary"]; STREAMS = ww.smooth_lines(SHED["streams"], DC); OUTLETS = np.array(SHED["outlets"] if OUTLET is not None else [SHED["outlet"]])
if STREAM_NAMES: vn.name(SHED, CRS, DATA / "stream_names.json", STREAM_NAME)          # SHED["names"]: one for each stream line
NAMES = SHED.get("names") or [""] * len(STREAMS); print(f"The area is the watershed of {SHED['stream']}") if SHED.get("stream") else None
ww.save_layers(MAPS / "watershed.gpkg", SHED, CRS); print(f"Watershed {SHED['area_km2']:.2f} km2, {sum(l.length for l in STREAMS) / 1000:.1f} km of streams")

# the grid
if VOR:
    near, far = VORONOI_M; near = max(near, DC); _k = DATA / "grid_key.json"; key = json.dumps([1, SHED_KEY, near, far]) if OUTLET is not None else None
    if key and _k.exists() and (RUN / "grid.vor").exists() and _k.read_text() == key + str((RUN / "grid.vor").stat().st_size): mesh = vv.read_voronoi(RUN / "grid.vor"); print(f"The Voronoi grid is there already: {mesh.n:,} cells")
    else:
        mesh, _ = vv.make_voronoi(EDGE.simplify(near / 2), STREAMS, near, far); vv.write_voronoi(RUN / "grid.vor", mesh)
        if key: _k.write_text(key + str((RUN / "grid.vor").stat().st_size))
    NX, NY, AREA = mesh.n, 1, mesh.area[None]; BOUNDS = mesh.bounds; top = mesh.cell_mean(np.where(SHED["mask"], Z, np.nan), zx, zy)[None]; inside = np.ones((1, NX), bool); X0, Y0 = 0., 0.; cx, cy = mesh.x[None], mesh.y[None]
    cell_of = lambda x, y: (np.zeros(np.shape(x), int), mesh.locate(x, y))
else:
    e = EDGE.bounds if OUTLET is not None or WATERSHED else (box[0], box[1], box[2], box[3]); X0, Y0 = (box[i] + np.floor((e[i] - box[i]) / CELL_M) * CELL_M for i in (0, 1)); NX, NY = (max(1, int(np.ceil((e[i + 2] - o) / CELL_M - 1e-6))) for i, o in ((0, X0), (1, Y0))); BOUNDS = (X0, Y0, X0 + NX * CELL_M, Y0 + NY * CELL_M)
    xc, yc = X0 + (np.arange(NX) + .5) * CELL_M, Y0 + (np.arange(NY) + .5) * CELL_M; cx, cy = np.meshgrid(xc, yc); AREA = np.full((NY, NX), CELL_M**2); top = warp(ds, "average" if CELL_M > 1.5 * RES else "bilinear", BOUNDS, NX, NY) * FEET
    X, Y = np.meshgrid(zx, zy); jj, ii = ((Y - Y0) // CELL_M).astype(int), ((X - X0) // CELL_M).astype(int); ok = SHED["mask"] & (ii >= 0) & (jj >= 0) & (ii < NX) & (jj < NY); share = np.bincount(jj[ok] * NX + ii[ok], minlength=NX * NY).reshape(NY, NX) * DC**2 / CELL_M**2
    inside = np.isfinite(top) & (share >= .5 if DC <= CELL_M else share > 0)
    def cell_of(x, y): j, i = np.floor((np.asarray(y) - Y0) / CELL_M).astype(int), np.floor((np.asarray(x) - X0) / CELL_M).astype(int); bad = (i < 0) | (j < 0) | (i >= NX) | (j >= NY); return j, np.where(bad, -1, i)
if not inside.any(): raise ValueError("No cells are inside the watershed: check the settings of the area")
q = np.concatenate([np.array(l.coords) for l in SHED["streams"]] or [np.zeros((0, 2))]); ze = np.concatenate(SHED["stream_z"] or [[]]); STREAM = np.zeros(top.shape, bool)
if len(q):                                          # stream cells: the mean elevation of the stream line in the cell, if that is lower
    j, i = cell_of(q[:, 0], q[:, 1]); ok = i >= 0; n = j[ok] * NX + i[ok]; c = np.bincount(n, minlength=NX * NY); s = np.bincount(n, ze[ok], NX * NY); STREAM = (c > 0).reshape(top.shape) & inside; top = np.where(STREAM, np.fmin(top, (s / np.maximum(c, 1)).reshape(top.shape)), top)

OVER = bool(OVERLAND); HOLLOW = np.zeros(top.shape); CHW = np.zeros(top.shape); CHZ = np.zeros(top.shape); CHD = np.full(top.shape, 1.); OUTW = np.zeros(top.shape); SECTIONS = []; BANK, OUT_SLOPE = 1., .01; CULV, CROSS = [], []
if OVER and MODEL == "3D":                          # beds that fall to the outlet, so that streams run
    if VOR: LINKS = mesh.faces()
    else: g = np.arange(NX * NY).reshape(NY, NX); a, b = np.r_[g[:, :-1].ravel(), g[:-1].ravel()], np.r_[g[:, 1:].ravel(), g[1:].ravel()]; LINKS = a, b, np.full(len(a), CELL_M), np.full(len(a), CELL_M)
    def out_cell(p): j, i = cell_of(*map(np.asarray, p)); ok = np.where(inside.ravel(), np.hypot(cx.ravel() - p[0], cy.ravel() - p[1]), np.inf); return int(j * NX + i) if i >= 0 and inside.ravel()[int(j * NX + i)] else int(np.argmin(ok))
    OC = [out_cell(p) for p in OUTLETS]; EACH = [float((SHED["basin"] == k + 1).sum()) * DC**2 / 1e6 for k in range(len(OC))] if len(OC) > 1 else [SHED["area_km2"]]; BASIN = None
    if len(OC) > 1:                                 # the watershed of every column; stream columns take that of their stream
        near_ = lambda x, y: SHED["basin"][np.clip(np.round((y - zy[0]) / DC).astype(int), 0, len(zy) - 1), np.clip(np.round((x - zx[0]) / DC).astype(int), 0, len(zx) - 1)]; BASIN = near_(cx.ravel(), cy.ravel()).copy(); j, i = cell_of(q[:, 0], q[:, 1]); ok = i >= 0; T_ = np.zeros((NX * NY, len(OC) + 1)); np.add.at(T_, (j[ok] * NX + i[ok], near_(q[ok, 0], q[ok, 1])), 1); BASIN = np.where(T_.sum(1) > 0, T_.argmax(1), BASIN)
        for k, c in enumerate(OC): BASIN[c] = k + 1
    jz, iz = (np.clip(((q[:, n] - org[n]) / DC).astype(int), 0, m - 1) for n, m in ((1, Z.shape[0]), (0, Z.shape[1]))); j, i = cell_of(q[:, 0], q[:, 1]); ok = i >= 0; n = j[ok] * NX + i[ok]; DR = np.zeros(NX * NY); np.maximum.at(DR, n, SHED["drained_km2"][jz, iz][ok]); raw_z = Z[jz, iz][ok]; c = np.bincount(n, minlength=NX * NY); s = np.bincount(n, np.where(np.isfinite(raw_z), raw_z, ze[ok]), NX * NY); t0_ = np.where((c > 0).reshape(top.shape) & inside, (s / np.maximum(c, 1)).reshape(top.shape), top)
    for c, a in zip(OC, EACH): DR[c] = max(DR[c], a)
    top, STREAM, DR, HOLLOW, BED = ww.drain_beds(np.where(inside, t0_, np.nan), LINKS, OC, STREAM, DR, FILL_M, basin=BASIN)
    CHW = np.where(STREAM, STREAM_WIDTH[0] * np.maximum(DR, 1e-3) ** STREAM_WIDTH[1], 0.); BANK = STREAM_DEPTH[0] * max(EACH) ** STREAM_DEPTH[1]; OUTW.flat[OC] = np.sqrt(AREA.flat[OC]); OUT_SLOPE = BED["outlet_slope"]
    if CHANNEL_SIDE is not None:                    # trapezoids, from known sections where there are any
        import vs3dt_channels as vh
        _l = [CHANNEL_SECTIONS] if isinstance(CHANNEL_SECTIONS, str) else list(CHANNEL_SECTIONS or []); _o = [q for q in _l if q != "auto"]; ROWS = vh.collect(DATA / "channels", SHED, CRS, "auto" in _l, source(_o[0]) if _o else None, STREAM_WIDTH, STREAM_DEPTH)
        _b, _z, _d, KNOWN, SECTIONS = vh.assign(ROWS, cx.ravel(), cy.ravel(), STREAM, DR, BED["down"], 3 * (VORONOI_M[1] if VOR else CELL_M), STREAM_WIDTH, STREAM_DEPTH, CHANNEL_SIDE); CHW, CHZ, CHD = (q.reshape(top.shape) for q in (_b, _z, _d)); WTOP = CHW + 2 * CHZ * CHD; BANK = float(CHD.flat[OC[int(np.argmax(EACH))]])
        print(f"Channels are trapezoids: beds {CHW[STREAM].min():.1f} to {CHW.max():.1f} m wide, {CHD[STREAM].min():.2f} to {CHD[STREAM].max():.2f} m deep, side slopes {CHZ[STREAM].min():.1f} to {CHZ[STREAM].max():.1f}. {len(SECTIONS)} known sections set {(KNOWN > 0).sum():,} of {STREAM.sum():,} stream columns; the others are estimated from the drained area")
        for q in SECTIONS: print(f"  {q['name']}: bed {float(q['bottom_width_m']):.2f} m, side slope {float(q['side_slope']):.2f}, depth {float(q['depth_m']):.2f} m, {q['model_km2']:.2f} km2 ({q['source']})")
        _m = {}; [_m.setdefault(q["cell"], []).append(q) for q in SECTIONS]
        for q in _m.values():
            if len(q) > 1: print(f"  Note: {', '.join(str(k['name']) for k in q)} lie in the same cell, which takes their mean. If they are on different streams, use smaller cells, or give drained_km2 in your table")
        if len(ROWS) > len(SECTIONS): print(f"  {len(ROWS) - len(SECTIONS)} sections are not used: too far from the streams of the model, or use = 0 in data/channels/sections.csv")
        _n = int((STREAM & (WTOP > np.sqrt(np.asarray(AREA, float)))).sum())
        if _n: print(f"Note: at {_n:,} stream columns the channel is wider than the cell, which cuts it off. Use larger cells along the streams")
    else: WTOP = CHW; CHD = np.where(STREAM, BANK, 1.)
    print(f"Streams: {STREAM.sum():,} columns, {WTOP[STREAM].min():.1f} to {WTOP.max():.1f} m wide at the banks; beds cut by at most {BED['largest_cut_m']:.2f} m so that they fall to the outlet (slope there {OUT_SLOPE:.4f}). {BED['cells_filled']:,} columns in small hollows filled; {BED['hollows_kept']} hollows deeper than {FILL_M:g} m stay" + (f" (the deepest {HOLLOW.max():.1f} m)" if HOLLOW.any() else ""))
    CULV, CROSS = [], []
    if CULVERTS:
        f = DATA / "culverts/culverts.csv"; _k = f.with_name("key.json"); key = json.dumps([1, [round(q, 1) for q in EDGE.bounds], STREAM_KM2, len(SHED["streams"])])
        if CULVERTS != "auto": CROSS = [{"kind": "culvert", "coefficient": .65, **q} for q in vs.read_table(source(CULVERTS))]
        elif f.exists() and _k.exists() and _k.read_text() == key: CROSS = vs.read_table(f); print("The crossings of roads and streams are there already")       # with your changes, if any
        else:
            try:
                CROSS = vs.road_crossings(SHED["streams"], EDGE.bounds, CRS); j, i = cell_of(np.array([q["x"] for q in CROSS]), np.array([q["y"] for q in CROSS])) if CROSS else ([], []); vs.culvert_sizes(CROSS, [DR.ravel()[b * NX + a] if a >= 0 else 0. for a, b in zip(i, j)], STREAM_WIDTH, CULVERT_HIGH_M)
                if CROSS: f.parent.mkdir(exist_ok=True); vs.write_table(f, CROSS); _k.write_text(key)
            except (RuntimeError, OSError) as e: print(f"No culverts: {e}")
        rows = [q for q in CROSS if q["kind"] == "culvert"]; two = {}; _w = np.flatnonzero(STREAM.ravel())
        for q in rows:                               # the face between the stream cell of the culvert and the next one downstream
            c = int(_w[np.argmin(np.hypot(cx.ravel()[_w] - q["x"], cy.ravel()[_w] - q["y"]))]); d_ = int(BED["down"][c])
            if d_ >= 0 and d_ != c and STREAM.ravel()[d_] and np.hypot(cx.ravel()[c] - q["x"], cy.ravel()[c] - q["y"]) < 1.5 * (VORONOI_M[1] if VOR else CELL_M): two.setdefault((c, d_), []).append(q)
        for (c, d_), Q_ in two.items(): h_ = min(q["height_m"] for q in Q_); CULV.append((c + 1, d_ + 1, sum((q["width_m"] * q["height_m"] / h_) ** -2. for q in Q_) ** -.5, h_, min(q.get("coefficient") or .65 for q in Q_), max(q["fill_m"] or 0 for q in Q_)))      # culverts in a row between the same cells add their head losses
        if CROSS: n_ = lambda k: sum(q["kind"] == k for q in CROSS); print(f"Roads cross the streams at {len(CROSS)} places: {n_('culvert')} culverts, where the fill of the road is still in the elevations; {n_('bridge')} bridges and {n_('open')} places without a fill, which stay open. The culverts lie between {len(CULV)} pairs of cells" + (f"; {sum(q.get('source') == 'bridge inventory' for q in rows)} have sizes from the bridge inventory, the others are assumed" if CULVERTS == "auto" else ""))
    if BED["not_joined"]: print(f"Note: {BED['not_joined']} columns have no way to the outlet")
def across():
    'A line across the middle of the area, along its shorter direction.'
    p = np.c_[cx[inside], cy[inside]]; c = p.mean(0); d = np.linalg.svd(np.cov((p - c).T))[0][:, 1]; t = np.linspace(-1, 1, 2001) * np.hypot(*np.ptp(p, axis=0)); j, i = cell_of(c[0] + t * d[0], c[1] + t * d[1]); ok = (i >= 0) & inside[np.clip(j, 0, NY - 1), np.clip(i, 0, NX - 1)]
    e = np.flatnonzero(np.diff(np.r_[False, ok, False])); k = np.argmax(e[1::2] - e[::2]); r = c + t[[e[2 * k], e[2 * k + 1] - 1], None] * d; return r if r[0, 0] <= r[1, 0] else r[::-1]
LINE = across() if SECTION is None else points(SECTION) if isinstance(SECTION, str) else to_model(SECTION)
j, i = cell_of(*LINE[0]); outside = i < 0 or not inside[j, i]
if outside: print("Note: the first point of SECTION is outside the active cells")
print(f"{'Voronoi' if VOR else 'Rectangular'} grid: {inside.sum():,} columns x {NZ} layers = {inside.sum() * NZ:,} cells, {STREAM.sum():,} columns on streams; land surface {np.nanmin(top[inside]):.1f} to {np.nanmax(top[inside]):.1f} m; model depth {LAY.sum():g} m")
def cell_map(a, ax, **k):
    'Map of an array over the cells, before the model has run.'
    if not VOR: return ax.pcolormesh(np.arange(NX + 1) * CELL_M + X0, np.arange(NY + 1) * CELL_M + Y0, np.where(inside, a, np.nan), **k)
    from matplotlib.collections import PolyCollection
    m = ax.add_collection(PolyCollection(mesh.polygons(), array=np.ravel(a), edgecolors="face", linewidths=.2, **k)); ax.set(xlim=(BOUNDS[0], BOUNDS[2]), ylim=(BOUNDS[1], BOUNDS[3])); return m
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5), layout="constrained")
for a in ax:
    p = cell_map(top, a, cmap="gist_earth"); STREAMS and a.plot(*np.concatenate([np.r_[np.array(l.coords), [[np.nan] * 2]] for l in STREAMS]).T, color="#1f6fd6", lw=1.2, label="Streams"); a.plot(*EDGE.exterior.xy, color="k", lw=1, label="Watershed"); a.plot(*LINE.T, "r-", lw=1.5, label="Section"); a.plot(*OUTLETS.T, "r*", ms=13, label="Outlet" if len(OUTLETS) == 1 else "Outlets"); a.set_aspect("equal"); a.ticklabel_format(useOffset=False, style="plain")
ax[0].legend(fontsize=8, loc="upper right"); ax[0].set_title("Land surface of the model, m"); w = 12 * (VORONOI_M[1] if VOR else CELL_M); o = SHED["outlet"]; ax[1].set(xlim=(o[0] - w, o[0] + w), ylim=(o[1] - .8 * w, o[1] + .8 * w), title="The grid near the outlet"); [vn.write_on(a, STREAMS, NAMES) for a in ax]; p.set_edgecolor("0.35"); p.set_linewidth(.3); fig.colorbar(p, ax=ax, shrink=.8); show(fig, "watershed_and_grid")
""")
md("""
## 4. Soils and geologic units

POLARIS maps conductivity, porosity, residual moisture content and the van Genuchten alpha and n at 30 m for six depths down to 2 m. In its files conductivity and alpha are logarithms, but **n is not**. Each model layer takes the average of the depths that it spans. SSURGO and SoilGrids are turned into the same form with the Rosetta 3 functions.

Geologic units, if GEOLOGY is set, take over below SOIL_DEPTH_M. Their first properties are published averages for the type of rock, which can be wrong by a factor of 10 to 100 at a given place: change them in `geology_units.csv` when you have local data, and run the cells again from here. The file is not replaced while GEOLOGY stays the same.
""")
py('''
_b = EDGE.bounds if VOR else BOUNDS                 # the watershed itself, so that other cell sizes use the same soil file
PX = 15. * np.ceil(np.sqrt((_b[2] - _b[0]) * (_b[3] - _b[1]) / 225 / 2e6)) if VOR else CELL_M      # 15 m, or more for a large watershed: at most 2 million pixels
if VOR: _b = (np.floor(_b[0] / PX) * PX, np.floor(_b[1] / PX) * PX, _b[2], _b[3])
SB = (_b[0], _b[1], _b[0] + np.ceil((_b[2] - _b[0]) / PX - 1e-6) * PX, _b[1] + np.ceil((_b[3] - _b[1]) / PX - 1e-6) * PX); SHAPE = (int(round((SB[3] - SB[1]) / PX)), int(round((SB[2] - SB[0]) / PX)))      # a Voronoi grid takes the mean of the pixels
if SOILS in [q[0] for q in vs.SOILS]: raw = vs.soils(SOILS, SB, CRS, SHAPE, cache=DATA / f"{SOILS}_{'voronoi' if VOR else 'rectangular'}.npz")
else: raw = {k: a for k, a in np.load(Path(source(SOILS))).items() if k != "bounds"}
if raw["ksat"].shape[1:] == SHAPE and VOR: raw = {k: mesh.cell_mean(a, SB[0] + (np.arange(SHAPE[1]) + .5) * PX, SB[1] + (np.arange(SHAPE[0]) + .5) * PX)[:, None] for k, a in raw.items()}
if raw["ksat"].shape[1:] != (NY, NX): raise ValueError("The soil file belongs to another grid: use SOILS = 'polaris'")
soil = v.polaris_layers(raw, LAY); soil["ksat"] = soil["ksat"] * K_X; soil["n"] = np.maximum(soil["n"], MIN_N)
kz, ss = np.full_like(soil["ksat"], KZ_RATIO), np.full_like(soil["ksat"], SS)
if GEOLOGY is None:
    for k, q in DEEP_K.items(): soil["ksat"][k - 1] = q
else:
    geo = GEOLOGY; f = DATA / "geology/source.json"
    if isinstance(geo, str):                       # keep a table that you may have edited
        key = [GEOLOGY, [round(q) for q in SB]]; geo = json.loads(f.read_text()) if f.exists() else {}
        if geo.get("key") != key: geo = vs.geology(GEOLOGY, SB, CRS, DATA / "geology"); geo = {**{k: q for k, q in geo.items() if k != "rows"}, "key": key}; f.write_text(json.dumps(geo))
    shares = vs.geology_cells(geo, cx, cy, np.where(np.isfinite(top), top, np.nanmedian(top)), LAY, CRS, SOIL_DEPTH_M); kz, ss = vs.apply_geology(soil, shares, geo["table"], KZ_RATIO, SS); w = (AREA * inside)[None] * LAY[:, None, None]
    print(f"Geologic units ({geo['source']}), and their share of the model:"); [print(f"  {100 * float((shares[r['unit']] * w).sum() / w.sum()):5.1f} %  {r['name'][:70]:70s} {r['rock_class']:22s} K {r['k_m_day']:g} m/day" + (f" (usual range {r['k_low']:g} to {r['k_high']:g})" if r["k_low"] != "" else "")) for r in vs.read_table(geo["table"]) if r["unit"] in shares and (shares[r["unit"]] * w).any()]
print("Layer   depth, m      K, m/day  porosity  residual  alpha, 1/m     n      (medians)")
for k, (a, e) in enumerate(zip(np.r_[0, LAY.cumsum()[:-1]], LAY.cumsum())): print(f"{k+1:4d} {a:6.2f}-{e:5.2f} " + " ".join(f"{np.median(soil[q][k][inside]):{f}}" for q, f in (("ksat", "11.3g"), ("por", "9.3f"), ("thr", "9.3f"), ("alpha", "10.2f"), ("n", "9.2f"))))
fig, ax = plt.subplots(2, 2, figsize=(10, 7), layout="constrained")
for a, (q, t, c) in zip(ax.flat, (("ksat", "Conductivity, log10 of m/day", "viridis"), ("alpha", "van Genuchten alpha, 1/m", "magma"), ("n", "van Genuchten n", "cividis"), ("por", "Porosity", "YlGnBu"))): m = cell_map(np.log10(soil[q][0]) if q == "ksat" else soil[q][0], a, cmap=c); a.set_aspect("equal"); a.set_title(t + ", top layer", fontsize=10); a.set_xticks([]); a.set_yticks([]); fig.colorbar(m, ax=a, shrink=.8)
show(fig, "soils")
''')
md("""
## 5. Weather, vegetation and boundaries

With OVERLAND, water that the soil can't take runs over the land to the streams and out at the outlet, and soaks in again where the soil has room. Seepage from the soil feeds the streams between storms. Without it, that water leaves the model where it stands. The sides and the base are closed.

Rain wets the leaves first, and that water evaporates before the roots supply the rest of the demand. In the cold it falls as snow, which melts later by the degree-day method.

With CLIMATE set, each day is a period, and with hourly rain each wet hour. The reference evapotranspiration is split into the demand of plants and of bare soil by land cover, and goes on during rain. 
""")
py('''
clim, days_season = None, 1.
if CLIMATE:
    lon, lat = vs.transform([EDGE.representative_point().coords[0]], CRS, 4326)[0]
    if isinstance(CLIMATE, dict): cl = CLIMATE
    elif CLIMATE == "best" or CLIMATE in [q[0] for q in vs.RAIN]:
        END = str(vs.end_date(START, END, DAYS)); f = DATA / "climate/source.json"; key = [CLIMATE, ETO, str(START), END, round(lon, 3), round(lat, 3)]; cl = json.loads(f.read_text()) if f.exists() else {}
        if cl.get("key") != key:
            c = vs.compare_rain(lon, lat, START, END) if CLIMATE == "best" else dict(rows=[dict(key=CLIMATE)], data=None)
            for q in c["rows"]:
                if q.get("total") is not None: print(f"  {q['name']:26s}{q['total']:8.0f} mm" + (f", {q['ratio']:.2f} x the gauges, daily correlation {q['r']:.2f}" if q["r"] is not None else ""))
            cl = dict(vs.climate(lon, lat, START, END, c["rows"][0]["key"], ETO, DATA / "climate", c["data"]), key=key); f.write_text(json.dumps(cl))
    else: cl = dict(file=source(CLIMATE), hourly=None, rain="your file")
    clim = vs.read_climate(cl["file"]); START, END = str(clim["date"][0]), str(clim["date"][-1]); print(f"Weather ({cl['rain']}), {START} to {END}: rain {clim['rain'].sum():.0f} mm, reference evapotranspiration {clim['eto'].sum():.0f} mm")
ROUGH, LEAF, LEAF_DAY = np.full((NY, NX), MANNING), np.full((NY, NX), CANOPY_MM / 1000), np.ones(len(clim["rain"]) if clim else 1)
ROOTS, PETF, PEVF = np.full((NY, NX), ROOT_M), np.full((NY, NX), .75), np.full((NY, NX), .25)      # without a land cover map, plants take three quarters of the demand
if VEGETATION:
    veg = VEGETATION; f = DATA / "vegetation/source.json"
    if isinstance(veg, str):
        key = [VEGETATION, str(START)[:4], [round(q) for q in SB]]; veg = json.loads(f.read_text()) if f.exists() else {}
        if veg.get("key") != key: veg = vs.landcover(VEGETATION, SB, CRS, DATA / "vegetation", str(START)[:4]); veg = {**{k: q for k, q in veg.items() if k != "rows"}, "key": key}; f.write_text(json.dumps(veg))
    p = SHAPE if VOR else (NY * 3, NX * 3); lim = None
    if veg.get("root_limit"): q = np.meshgrid(SB[0] + (np.arange(p[1]) + .5) * (SB[2] - SB[0]) / p[1], SB[1] + (np.arange(p[0]) + .5) * (SB[3] - SB[1]) / p[0]); lim = vs.sample(veg["root_limit"], *q, CRS)
    q = vs.vegetation_maps(veg, SB, CRS, p, lim); ROOTS, PETF, PEVF = (mesh.cell_mean(a, SB[0] + (np.arange(p[1]) + .5) * PX, SB[1] + (np.arange(p[0]) + .5) * PX)[None] if VOR else a.reshape(NY, 3, NX, 3).mean((1, 3)) for a in q)
    if clim: days_season = vs.season(veg, clim)
    q = vs.surface_maps(veg, SB, CRS, p); ROUGH, LEAF = (mesh.cell_mean(a, SB[0] + (np.arange(p[1]) + .5) * PX, SB[1] + (np.arange(p[0]) + .5) * PX)[None] if VOR else a.reshape(NY, 3, NX, 3).mean((1, 3)) for a in q); LEAF_DAY = vs.canopy_season(veg, clim) if clim else np.ones(1)
    print(f"Land cover ({veg['source']}, {veg['year']}):"); [print(f"  {r['share_percent']:5.1f} %  {r['name']:30s} roots {r['root_depth_m']:g} m") for r in sorted(vs.read_table(veg["table"]), key=lambda r: -r["share_percent"])[:8]]
if ROOTS_TO_WATER: ROOTS = np.minimum(ROOTS, WATER_TABLE_M)
if clim: periods = vs.weather_periods(clim, cl.get("hourly"), np.broadcast_to(days_season, len(clim["rain"])))
elif RAIN_CSV:
    import pandas as pd
    d = pd.read_csv(source(RAIN_CSV), parse_dates=["date"]).set_index("date").rain_in[CSV_START:CSV_END] * .0254
    if d.isna().any() or len(d) != (pd.Timestamp(CSV_END) - pd.Timestamp(CSV_START)).days + 1: raise ValueError("Days are missing in RAIN_CSV")
    periods = [(1, float(r), 0 if r > 0 else PET_M_DAY * .25, 0 if r > 0 else PET_M_DAY * .75) for r in d]
else: periods = PERIODS
if VEGETATION and not clim: periods = [(a, b, c + d, c + d) for a, b, c, d in (q[:4] for q in periods)]      # PERIODS give both demands; the land cover splits their sum
split = clim is not None or bool(VEGETATION); warm = []; SNOW0 = 0.
if SPINUP_DAYS > 0:
    d = sum(q[0] for q in periods); m = [sum(q[0] * q[n] for q in periods) / d for n in (1, 2, 3)]
    if clim and cl["rain"] != "your file":
        f = DATA / "climate/before.json"; key = [str(START), round(lon, 3), round(lat, 3)]; b = json.loads(f.read_text()) if f.exists() else {}
        if b.get("key") != key or "tmin" not in b: b = dict({k: a.tolist() for k, a in vs.year_before(lon, lat, START).items()}, key=key); f.parent.mkdir(exist_ok=True); f.write_text(json.dumps(b))
        b = {k: np.array(a) for k, a in b.items() if k != "key"}; e = b["eto"] * (vs.season(veg, b) if VEGETATION else .75); m = [b["rain"].mean() / 1000, b["eto"].mean() / 1000, e.mean() / 1000]
        if OVER:                                   # the warm-up has steady rain, so what the leaves evaporate is counted day by day here and taken off
            w = AREA * inside; f1 = float((PETF * w).sum() / w.sum()); wet, SNOW0 = vs.interception(b, 1000 * float((LEAF * w).sum() / w.sum()) * (vs.canopy_season(veg, b) if VEGETATION else 1.), e * f1, MELT_MM); SNOW0 = SNOW0 / 1000 if SNOW else 0.; m = [m[0] - wet / 1000, m[1], max(0., m[2] - wet / 1000 / max(f1, .05))]
            print(f"In the year before, wet leaves evaporated {wet:.2f} mm/day" + (f"; {1000 * SNOW0:.0f} mm of snow lies at the start" if SNOW0 > 0 else ""))
    warm = [(float(SPINUP_DAYS), *m)]; print(f"Warm-up of {SPINUP_DAYS:g} days with {m[0] * 1000:.2f} mm/day of rain and a demand of {m[1] * 1000:.2f} mm/day")
if split:
    fig, ax = plt.subplots(1, 2, figsize=(13, 4), layout="constrained", width_ratios=(1.5, 1)); e = np.cumsum([q[0] for q in periods]); ax[0].bar(e - np.array([q[0] for q in periods]) / 2, [q[1] * 1000 for q in periods], [q[0] for q in periods], color="#1f6fd6", label="rain"); w = AREA * inside; ax[0].plot(e, [1000 * (q[2] * (PEVF * w).sum() + q[3] * (PETF * w).sum()) / w.sum() for q in periods], color="#2a9d6f", lw=1.5, label="demand for evapotranspiration"); ax[0].set(xlabel="Days" + (f" from {START}" if clim else ""), ylabel="mm/day"); ax[0].legend(frameon=False)
    m = cell_map(ROOTS, ax[1], cmap="YlGn"); ax[1].set_aspect("equal"); ax[1].set_xticks([]); ax[1].set_yticks([]); ax[1].set_title("Rooting depth, m"); fig.colorbar(m, ax=ax[1], shrink=.8); show(fig, "weather_and_roots")
# USGS stream gauges in the watershed, for the comparison in section 7
SEEN = []
if USGS_GAUGE and clim and OVER and MODEL == "3D":
    try:
        near_ = vs.stream_gauges(SHED, CRS, START, END); use = [g for g in near_ if g["use"]] if USGS_GAUGE == "auto" else [g for g in near_ if g["site"] == str(USGS_GAUGE) and "x" in g]
        for g in use:
            _w = np.flatnonzero(STREAM.ravel()); far_ = np.hypot(cx.ravel()[_w] - g["x"], cy.ravel()[_w] - g["y"]); n = np.where(far_ < 3 * (VORONOI_M[1] if VOR else CELL_M), np.abs(np.log(np.maximum(DR.ravel()[_w], 1e-6) / g["model_km2"])) * 10 + far_ / 1000, np.inf); k = int(np.argmin(n))
            if not np.isfinite(n[k]): continue
            D_, q = vs.gauge_flow(g["site"], START, END, DATA / f"gauges/{g['site']}.csv")
            if np.isfinite(q).sum() >= 10: SEEN.append(dict(g, cell=int(_w[k]), flow=q, cell_km2=float(DR.ravel()[_w[k]]))); print(f"USGS {g['site']} {g['name']}: {g['area_km2'] or 0:.0f} km2 (the model has {SEEN[-1]['cell_km2']:.0f} there), {np.isfinite(q).sum()} days, mean {np.nanmean(q):.2f} m3/s")
        if SEEN:                                     # a gauge measures the whole valley, so the model counts all surface water that leaves the area above it
            for g, m in zip(SEEN, ww.above(Z, SHED, [(g["x"], g["y"]) for g in SEEN])):
                if VOR: a = mesh.cell_mean(np.where(SHED["mask"], m * 1., np.nan), zx, zy)
                else: _j, _i = np.nonzero(SHED["mask"]); q = cell_of(SHED["x"][_i], SHED["y"][_j]); _k = q[0] * NX + q[1]; _ok = (q[0] >= 0) & (q[0] < NY) & (q[1] >= 0) & (q[1] < NX); a = np.bincount(_k[_ok], (m[_j, _i] * 1.)[_ok], NX * NY) / np.maximum(np.bincount(_k[_ok], minlength=NX * NY), 1)
                g["above"] = np.nan_to_num(a) > .5; g["above"][g["cell"]] = True; print(f"  {g['site']}: the model counts the water that leaves {float((g['above'] * (mesh.area if VOR else CELL_M ** 2)).sum()) / 1e6:,.0f} km2")
        if not SEEN and near_: print(f"No USGS gauge with streamflow in this period lies on a stream of the watershed. The nearest is {near_[0]['site']}, {near_[0]['name']}, {near_[0]['km']:.0f} km from the outlet, on another stream or below it")
    except (RuntimeError, OSError) as e: print(f"No comparison with a stream gauge: {e}")
# more places with a hydrograph
PLACES = []
if OVER and MODEL == "3D" and len(OC) > 1: q = hy.outlets(SHED, CRS); GAUGES = q + [g for g in GAUGES if not isinstance(g, dict) or g.get("name") not in [k["name"] for k in q]]       # a hydrograph for each of the outlets; the flow at the outlet is their sum
if GAUGES and OVER and MODEL == "3D":
    q = [g if isinstance(g, dict) else dict(name=g[2] if len(g) > 2 else None, at=tuple(to_model([g[:2]])[0])) for g in GAUGES]; print("Places for hydrographs:"); most = hy.MOST - len(SEEN); len(q) > most and print(f"  Only the first {most} are used")
    column_, areas_ = ((lambda x, y: hy.inside(mesh, x, y)), (lambda a: (mesh.cell_mean(np.where(SHED["mask"], a * 1., np.nan), zx, zy), mesh.area))) if VOR else hy.square(SHED, NX, NY, CELL_M, X0, Y0)
    PLACES = hy.place(q[:most], SHED, Z, CRS, column_, areas_)
# irrigation, wastewater on land, and discharges into streams, by the reports to the state and the EPA
USE = SUPPLY = None
if WATER_USE and clim and OVER and MODEL == "3D":
    try:
        USE = wu.collect(EDGE, CRS, START, END, DATA / "water_use"); crop = np.where(STREAM, 0., 1.)
        if VEGETATION:                                # share of cropland in each cell
            p = SHAPE if VOR else (NY * 3, NX * 3); q = np.meshgrid(SB[0] + (np.arange(p[1]) + .5) * (SB[2] - SB[0]) / p[1], SB[1] + (np.arange(p[0]) + .5) * (SB[3] - SB[1]) / p[0]); a = vs.sample(veg["map"], *q, CRS); a = np.nan_to_num(((a >= 60) & (a < 90) & (a != 81) if veg["source"] == "landfire" else a == 82) * 1.)
            crop = mesh.cell_mean(a, SB[0] + (np.arange(p[1]) + .5) * PX, SB[1] + (np.arange(p[0]) + .5) * PX)[None] if VOR else a.reshape(NY, 3, NX, 3).mean((1, 3))
        SUPPLY, IRRIGATED, USED = wu.supply(USE, CRS, START, sum(q[0] for q in periods), cx, cy, AREA * inside, np.where(inside, np.nan_to_num(crop), 0.), STREAM & inside, DR, WELLS); IRRIGATED = IRRIGATED.reshape(NY, NX)
        if SUPPLY:
            fig, ax = plt.subplots(figsize=(7, 5.5), layout="constrained"); m = cell_map(IRRIGATED, ax, cmap="YlGnBu"); fig.colorbar(m, ax=ax, shrink=.8, label="mm a year"); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([]); ax.set_title("Irrigation, and the plants that discharge into streams"); q = {k["permit"]: k for k in USE["discharges"]}.values()
            if q: xy = np.array(vs.transform([(float(k["lon"]), float(k["lat"])) for k in q], 4326, CRS)); ax.plot(*xy.T, "^", color="#e07b00", mec="k", ms=8, label="Discharge (NPDES)"); ax.legend(frameon=False, loc="lower left")
            show(fig, "water_use")
    except (RuntimeError, OSError) as e: print(f"No water use: {e}")
# the kinds of land in each column, for the loads of the land and for the management step
PART = CODES = None; WQ = None
if VEGETATION and MODEL == "3D":
    p = SHAPE if VOR else (NY * 3, NX * 3); q = np.meshgrid(SB[0] + (np.arange(p[1]) + .5) * (SB[2] - SB[0]) / p[1], SB[1] + (np.arange(p[0]) + .5) * (SB[3] - SB[1]) / p[0]); _a = vs.sample(veg["map"], *q, CRS); COVER = [r for r in vs.read_table(veg["table"]) if (_a == r["code"]).any()]; CODES = [int(r["code"]) for r in COVER]
    PART = wq.shares(CODES, lambda c: mesh.cell_mean((_a == c) * 1., SB[0] + (np.arange(p[1]) + .5) * PX, SB[1] + (np.arange(p[0]) + .5) * PX) if VOR else ((_a == c) * 1.).reshape(NY, 3, NX, 3).mean((1, 3)))
# water quality: loads of the land, samples and their places
if QUALITY and MODEL != "3D": print("Water quality needs MODEL = '3D', so it is left out")
elif QUALITY and not VEGETATION: raise ValueError("Water quality needs VEGETATION, for what the land adds")
elif QUALITY:
    WQ = wq.settings(QUALITY); (DATA / "quality").mkdir(exist_ok=True); f = DATA / "quality/land_loads.csv"; old_ = {int(r["code"]): r for r in vs.read_table(f)} if f.exists() else {}; rows = [old_.get(r["code"], r) for r in wq.load_rows(COVER)]; vs.write_table(f, rows); LOADS = wq.land_maps(rows, PART); LOADS = {k: a * inside.ravel() for k, a in LOADS.items()}; print("What the land adds, kg per ha and year: " + ", ".join(f"{wq.NAMES[k].split(',')[0].lower()} {float((a * AREA.ravel()).sum() / (AREA * inside).sum()) * 3652.5:.1f}" for k, a in LOADS.items()) + f". The table is {f}")
    if clim is not None and np.isfinite(clim["tmin"]).all() and "temperature" not in (QUALITY if isinstance(QUALITY, dict) else {}): WQ["temperature"] = round(float(((clim["tmin"] + clim["tmax"]) / 2).mean()), 1)
    if WQ.get("own_file") and not os.path.isabs(str(WQ["own_file"])): WQ["own_file"] = str(next((q for q in (RUN / WQ["own_file"], ROOT / WQ["own_file"]) if q.exists()), WQ["own_file"]))
    SAMPLES, WSTART, WPLACES, BEDSOD = [], WQ["start"], [], None; column_ = (lambda x, y: hy.inside(mesh, x, y)) if VOR else hy.square(SHED, NX, NY, CELL_M, X0, Y0)[0]
    if WQ.get("sod_file"):
        f = next((q for q in (RUN / str(WQ["sod_file"]), ROOT / str(WQ["sod_file"])) if q.exists()), None)
        if f is None: raise FileNotFoundError(f"QUALITY sod_file: {WQ['sod_file']} was not found")
        q = {r["station"]: r for r in wq.bed_rows(f)}; p = wq.place(list(q.values()), CRS, column_, STREAM, cx, cy, inside, LAY, [np.array(l.coords)[:, :2] for l in STREAMS], np.asarray(AREA, float))
        if not p: raise ValueError(f"{f.name}: none of the places is on a stream of the model")
        base = float({**wq.RATES, **WQ["rates"]}["sod"]); BEDSOD = wq.bed_map([r["cell"] for r in p], [q[r["station"]]["sod"] for r in p], BED["down"], STREAM, base); WQ["rates"] = {**WQ["rates"], "sod": base or 1.}; BEDSOD = BEDSOD / (base or 1.); print(f"The oxygen demand of the stream bed follows {len(p)} places of {f.name}")
    if clim:
        try: SAMPLES = wq.samples(WQ, EDGE, CRS, START, END or clim["date"][-1], DATA / "quality")
        except (RuntimeError, OSError) as e: print(f"No water quality samples: {e}")
    if SAMPLES:
        WSTART, q = wq.start_values(WQ, SAMPLES); q and print("The groundwater starts with the median of the wells for " + ", ".join(wq.NAMES[k].lower() for k in q))
        WPLACES = wq.place(SAMPLES, CRS, column_, STREAM, cx, cy, inside, LAY, [np.array(l.coords)[:, :2] for l in STREAMS], np.asarray(AREA, float))
        for q in WPLACES: q.update(i=int(q["cell"] % NX + 1), j=int(q["cell"] // NX + 1))
# reduce to a section or a column
A = {**soil, "kz": kz, "ss": ss, "roots": ROOTS[None], "petf": PETF[None], "pevf": PEVF[None], "area": AREA[None], "top": top[None], "rough": ROUGH[None], "leaf": LEAF[None], "width": CHW[None], "side": CHZ[None], "deep": CHD[None], "outlet": OUTW[None], "warmer": (LAPSE / 1000 * (top - (np.nan_to_num(top) * AREA * inside).sum() / (AREA * inside).sum()))[None], "active": np.broadcast_to(inside, (NZ, NY, NX)).astype(float)}; src = np.zeros((NY, NX))
if SOLUTE and isinstance(SOURCE, str): src = mesh.cell_mean(burn(SOURCE, zb, Z.shape[1], Z.shape[0]), zx, zy)[None] if VOR else burn(SOURCE, BOUNDS, NX * 5, NY * 5).reshape(NY, 5, NX, 5).mean((1, 3))      # share of the cell inside the source
elif SOLUTE: q = to_model([SOURCE[:2], SOURCE[2:]]).ravel(); src = ((cx >= q[0]) & (cx <= q[2]) & (cy >= q[1]) & (cy <= q[3])).astype(float)
if SOLUTE and not (src * inside).any(): print("WARNING: SOURCE is outside the model, so no solute enters")
A["src"] = src[None]; nx, ny, x0, y0 = NX, NY, X0, Y0
if MODEL != "3D":
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(LINE, axis=0).T))]; nx = 1 if MODEL == "1D" else max(3, int(s[-1] // CELL_M)); at = [0.] if MODEL == "1D" else (np.arange(nx) + .5) * CELL_M
    i, j = ((np.interp(at, s, LINE[:, 0]) - X0) // CELL_M).astype(int), ((np.interp(at, s, LINE[:, 1]) - Y0) // CELL_M).astype(int)
    if i.min() < 0 or j.min() < 0 or i.max() >= NX or j.max() >= NY: raise ValueError("SECTION leaves the grid")
    A = {k: a[:, j, i][:, None] for k, a in A.items()}; ny, x0, y0 = 1, 0., 0.
on = A["active"][0] > 0
if not on.any(): raise ValueError("No active cells on SECTION")
if OVER and MODEL != "3D": z = np.r_[np.inf, A["top"][0, 0], np.inf]; A["outlet"] = np.where((z[1:-1] <= z[:-2]) & (z[1:-1] <= z[2:]), CELL_M, 0.)[None, None]      # a section or column has an outlet at every low point
cell_area = A["area"][0]; fill = lambda a: np.where(on, a, np.nanmedian(np.where(on, a, np.nan)))      # inactive cells need a number, which is not used
full_ = f"1 {nx} 1 {ny} 0 0"; per = []
for days, rain, pev, pet, *more in warm + periods:
    if OVER:                                       # rain falls on the leaves and the snow, not on the soil
        cold = more[0] if more else np.nan; first = warm and not per; bc = [f"EVAP {full_} 0"] if pev > 0 else []; bc += [f"FLUX {i+1} {i+1} {j+1} {j+1} 0 0 0 CIN {A['src'][0, j, i]:.4g}" for j, i in np.argwhere((A["src"][0] > 0) & on)] if SOLUTE else []
        per.append(dict(tper=float(days), dt0=min(.01, days / 20), tmlt=1.4, dtmax=20. if first else .25, dtmin=1e-7, clear=True, evap=pev > 0, plants=pet > 0, pev_now=float(pev), pet_now=float(pet), precip_now=float(rain), canopy=not first, canopy_now=float(LEAF_DAY[more[1]]) if more else 1., **(dict(water_temp=max(.5, float(cold))) if WQ and not SNOW and np.isfinite(cold) else {}), **(dict(temp_now=float(cold)) if SNOW and np.isfinite(cold) else {}), bc=bc)); continue
    bc = []
    if rain > 0: bc.append(f"FLUX {full_} {rain:.8g}" + (" CIN 0" if SOLUTE else "")); bc += [f"FLUX {i+1} {i+1} {j+1} {j+1} 0 0 {rain:.8g} CIN {A['src'][0, j, i]:.4g}" for j, i in np.argwhere((A["src"][0] > 0) & on)]
    else: bc.append(f"SEEP {full_} 0")
    dry = rain == 0 or split or (warm and not per); bc += [f"EVAP {full_} 0"] if pev > 0 and dry else []
    per.append(dict(tper=float(days), dt0=min(.01, days / 20), tmlt=1.4, dtmax=.25 if per or not warm else 20., dtmin=1e-7, pond=0., clear=True, evap=pev > 0 and dry, plants=pet > 0 and dry, pev_now=float(pev), pet_now=float(pet), bc=bc))
total = sum(p[0] for p in periods); print(f"{MODEL} model, {on.sum():,} columns x {NZ} layers; {len(periods)} periods, {total:g} days, rain {sum(p[0] * p[1] for p in periods) * 1000:.0f} mm")
''')
md("""
### Weather scenario

WEATHER_SCENARIO in section 1 changes the rain, the evaporative demand and the temperature, evenly or by month, to try wet, dry or warmer conditions. This cell only shows its months beside the weather of the run, and saves them in `data/climate/weather_scenario.csv`. The scenario itself runs in section 14, alone or together with land management, so the model stays as it is and the two can be compared.

**The 80 % wet year.** With `wet_year`, the rain of at least the last 30 complete years is read from the weather source of the run, and the wet year is the driest one whose rain is at or above that of 80 % of them. `data="daily"` runs its days. `data="monthly"` runs each of its months as one long period with the mean rain and demand of that month, close to a steady state. Both give the depth and the elevation of the water table for each month, as tables, a figure and maps. In the monthly mode, each month shows where the water table would settle if that weather lasted. Steady rain also runs off less than storms do, so these water tables tend to be high.

Without `et`, the demand rises with the temperature by the temperature term of the Hargreaves equation, about 3 % for each degree C at 15 degrees C. Changes of humidity, wind, sun and growing season are not in it.
""")
py('''
import vs3dt_scenario as vx; importlib.reload(vx)
if WEATHER_SCENARIO and clim is None: raise ValueError("WEATHER_SCENARIO needs daily weather: set CLIMATE")
if WEATHER_SCENARIO and WEATHER_SCENARIO.get("wet_year"): _, fig = vx.preview_wet((lon, lat), cl.get("rain"), cl.get("eto") or ETO, DATA / "climate", WEATHER_SCENARIO); show(fig, "weather_scenario")
elif WEATHER_SCENARIO: _, fig = vx.preview(clim, WEATHER_SCENARIO, DATA / "climate/weather_scenario.csv"); show(fig, "weather_scenario")
else: print("Not asked for: WEATHER_SCENARIO is None")
''')
md("## 6. Write the input and run VS3DT")
py('''
for f in glob.glob(str(RUN / "model*")): os.remove(f)
W = lambda n, a: v.write_array(RUN / f"{n}.bin", a)
CAL = dict(et=1., roots=1., soil_k=1., rock_k=1., rock_por=1., land_n=1., stream_n=1., k_bod=1., k_denit=1., sod=1., reaeration=1., soil_o2=1., no3_load=1., cl_load=1., bod_load=1.); bad = set(CALIBRATION) - set(CAL)
if bad: raise ValueError(f"CALIBRATION does not know {bad}")
CAL.update(CALIBRATION); deep = (LAY.cumsum() - LAY / 2 > SOIL_DEPTH_M)[:, None, None]; B_ = dict(A); B_["ksat"] = A["ksat"] * np.where(deep, CAL["rock_k"] if GEOLOGY is None or CAL["rock_k"] == 1 or MODEL != "3D" else vs.rock_factor(shares, geo["table"], CAL["rock_k"])[0], CAL["soil_k"]); B_["por"] = np.clip(A["por"] * np.where(deep, CAL["rock_por"], 1.), .02, .75); B_["thr"] = np.minimum(A["thr"], .8 * B_["por"]); B_["petf"] = A["petf"] * CAL["et"]; B_["pevf"] = A["pevf"] * CAL["et"]; B_["roots"] = A["roots"] * CAL["roots"]; B_["rough"] = A["rough"] * CAL["land_n"]
if CALIBRATION: print("Calibration factors: " + ", ".join(f"{k} {q:g}" for k, q in CALIBRATION.items()))
files = {"ksat_file": W("ksat", fill(B_["ksat"])), "por_file": W("por", fill(B_["por"])), "thr_file": W("thr", fill(B_["thr"])), "alpha_file": W("alpha", fill(A["alpha"])), "n_file": W("n", fill(A["n"])), "kz_ratio_file": W("kz_ratio", fill(A["kz"])), "ss_file": W("ss", fill(A["ss"]))}; W("top", fill(A["top"])); W("active", A["active"])
surface = None
if OVER:
    COUNTED = PLACES + SEEN; GCELLS = [[g["cell"] % NX + 1, g["cell"] // NX + 1] for g in COUNTED]; q = [g["above"] * 2. ** k for k, g in enumerate(COUNTED) if g["above"] is not None]; GAREA = sum(q) if q else None; hy.saved(RUN, PLACES, SEEN, START if clim else None, os.path.relpath(_s["climate"]["file"], RUN) if SETUP and clim and _s.get("climate") else None, float(SHED["area_km2"]), stream=SHED.get("stream"), outlets=len(OUTLETS))
    if CULV and MODEL == "3D": (RUN / "culverts.txt").write_text(f"{len(CULV)}\\n" + "".join(f"{a} {b} {w:.4g} {h:.4g} {c:.4g} {r:.4g}\\n" for a, b, w, h, c, r in CULV))
    if SUPPLY: wu.write_supply(RUN / "supply.txt", SUPPLY)
    surface = dict(wave=WAVE, manning_file=W("manning", fill(B_["rough"][0])), channel_manning=MANNING_STREAM * CAL["stream_n"], channel_width_file=W("channel_width", np.where(on, A["width"][0], 0.)), **(dict(channel_shape="trapezoid", side_slope_file=W("side_slope", np.where(on, A["side"][0], 0.)), bank_height_file=W("bank_height", np.where(on, A["deep"][0], 1.))) if CHANNEL_SIDE is not None else dict(bank_height=float(BANK))), outlet_width_file=W("outlet_width", np.where(on, A["outlet"][0], 0.)), outlet_slope=float(OUT_SLOPE), canopy_file=W("canopy", fill(A["leaf"][0])), melt_factor=MELT_MM / 1000, snow_start=float(SNOW0), temp_offset_file=W("temperature_offset", fill(A["warmer"][0])), gauges=[q for c in GCELLS for q in c] or None, gauge_area_file=W("gauge_area", GAREA.reshape(on.shape)) if GAREA is not None else None, culvert_file="culverts.txt" if CULV and MODEL == "3D" else None, supply_file="supply.txt" if SUPPLY else None)
quality = None; [(RUN / n).unlink(missing_ok=True) for n in ("no3_land.bin", "cl_land.bin", "bod_land.bin", "sod_factor.bin", "wq_stations.json", "quality_compare.csv")]
if WQ:
    q = {f"{k}_land_file": W(f"{k}_land", (LOADS[k] * CAL[f"{k}_load"]).reshape(on.shape)) for k in ("no3", "cl", "bod") if k in WQ["constituents"]}
    if BEDSOD is not None: q["sod_factor_file"] = W("sod_factor", BEDSOD.reshape(on.shape))
    quality = wq.group(WQ, WSTART, q, CAL)
    if WPLACES: (RUN / "wq_stations.json").write_text(json.dumps(dict(start=str(START), places=WPLACES)), encoding="utf-8")
if MODEL == "3D": np.savez_compressed(RUN / "columns.npz", x=cx.ravel(), y=cy.ravel(), area=np.asarray(AREA, float).ravel(), inside=(inside * 1.).ravel(), stream=(STREAM * 1.).ravel(), drains=np.nan_to_num(DR).ravel(), codes=np.array(CODES or [], int), part=PART if PART is not None else np.zeros((0, NX * NY))); (RUN / "columns.json").write_text(json.dumps(dict(start=str(START) if clim else None, crs=vs.srs(CRS).ExportToWkt(), classes=[r["name"] for r in COVER] if PART is not None else [], calibration=dict(CALIBRATION))), encoding="utf-8")      # for the management step
else: [(RUN / n).unlink(missing_ok=True) for n in ("columns.npz", "columns.json")]
size = {} if VOR else dict(gnx=nx, gny=ny); plan = dict(voronoi_file="grid.vor") if VOR else dict(dx=CELL_M, dy=CELL_M, x0=float(x0), y0=float(y0))
inp = v.write_input(RUN / "model.inp", dict(title=RUN_NAME, lunit="m", tunit="d", munit="g", nz=NZ, tmax=float(total), tstart=-float(SPINUP_DAYS), transport=SOLUTE, **size), dict(dz=LAY, top_file="top.bin", active_file="active.bin", **plan),
    dict(function="vg", default_material=1, air_entry=AIR_ENTRY_M), [dict(id=1, kx=1., ky_ratio=1., kz_ratio=KZ_RATIO, ss=SS, por=.4, thr=.05, alpha=1., n=2., al=DISPERSIVITY_M[0], ath=DISPERSIVITY_M[1], atv=DISPERSIVITY_M[2], dm=1e-4)], soil_arrays=files, solver=dict(weighting="upstream", advection="tvd"),
    initial=dict(kind="watertable", wt_depth=WATER_TABLE_M, hmin=-3., conc=0.), et=dict(npv=1, etcyc=1000., pev=.001, sres=2 / LAY[0], ha=-100., pet=.003, rtdep=ROOT_M, rtbot=.5, rttop=3., hroot=-80., **(dict(rtdep_file=W("roots", fill(B_["roots"][0])), pet_factor_file=W("pet_factor", fill(B_["petf"][0])), pev_factor_file=W("pev_factor", fill(B_["pevf"][0]))) if split else {})), surface=surface, output=dict(tout=np.unique(np.round(np.r_[[0.] * len(warm), np.arange(OUTPUT_DAYS, total + 1e-9, OUTPUT_DAYS), total], 9)), vtk=total <= 100, each_period=clim is None, **(dict(obs=sorted({(q['i'], q['j'], q['layer'] + 1) for q in WPLACES})) if WQ and WPLACES else {})), periods=per, quality=quality)
if SEEN or (WQ and WPLACES): (RUN / "gauges.json").write_text(json.dumps(dict(start=str(START), area_m2=float((cell_area * on).sum()), soil_depth_m=float(SOIL_DEPTH_M), crs=vs.srs(CRS).ExportToWkt(), calibration=CAL, x=cx.ravel().round(1).tolist(), y=cy.ravel().round(1).tolist(), gauges=[dict(site=g["site"], name=g["name"], area_km2=g["area_km2"], cell_km2=g["cell_km2"], lonlat=list(g["lonlat"]), column=f"gauge_{g['cell'] % NX + 1}_{g['cell'] // NX + 1}") for g in SEEN])))      # for the calibration
t0 = time.time(); log = v.run(inp, 1 if MODEL != "3D" else PROCESSES); R = v.Results(inp)
ON = on.reshape(R.shape[1:])
print("\\n".join(log.strip().splitlines()[-8:])); print(f"Finished in {time.time() - t0:.1f} s. {len(R.times)} sets of fields, days " + ", ".join(f"{t:g}" for t in R.times[:40]))
''')
md("""
## 7. The hydrologic cycle and streamflow

Every part of the cycle since the first day, as a depth over the watershed: rain and snow; evaporation from leaves, soil and open water; transpiration; streamflow; and the gain of water on the leaves, in snow, on the surface, in the soil and in the groundwater. What comes in equals what leaves plus what stays. The files `model_cycle.csv` and `model_streamflow.csv` hold the same numbers for every time step.

**Hydrographs.** The daily mean flow at the outlet, at the USGS gauges in the watershed and at the places in GAUGES is saved in `hydrographs.csv`, with the rain, in m³/s and cubic feet per second. `hydrograph_statistics.csv` has the mean, the highest flow and its day, and the volume. The figure is `plots/hydrographs.png`.
""")
py('''
B = v.read_csv(RUN / "model_balance.csv"); s0 = float(B["cum_storage"][B["time"] <= 1e-9][-1]) if warm else 0.; ok = B["time"] > 1e-9; B = {k: np.asarray(a)[ok] for k, a in B.items()}; B["cum_storage"] = B["cum_storage"] - s0; area = cell_area[on].sum(); mm = 1000 / area; dt = B["dt"]; tot = lambda q: float((B[q] * dt).sum() * mm)
if OVER:
    C = v.cycle(RUN / "model", area, since=0.); v.print_cycle(C); print(f"Error of the water balance: {B['cum_error_percent'][-1]:.2e} %" + (f"; of the solute balance: {B['solute_error_percent'][-1]:.2e} %" if "solute_error_percent" in B else ""))
    Q = v.read_csv(RUN / "model_streamflow.csv"); fig, ax = plt.subplots(figsize=(8.5, 5.4), layout="constrained"); v.plot_cycle(C, ax, title=f"The water of {RUN_NAME}, {C['days']:g} days"); show(fig, "hydrologic_cycle")
    t, dtq = Q["time"], np.diff(np.r_[Q["time"][0], Q["time"]]); dtq[0] = v.read_csv(RUN / "model_cycle.csv")["dt"][1]; ok = t > 1e-9; fig, ax = plt.subplots(2, 1, figsize=(10, 5.4), layout="constrained", sharex=True, height_ratios=(1, 2.4)); e = np.cumsum([p[0] for p in periods]); ax[0].bar(e - np.array([p[0] for p in periods]) / 2, [p[1] * 1000 for p in periods], [p[0] for p in periods], color="#1f6fd6"); ax[0].set(ylabel="Rain, mm/day"); ax[0].invert_yaxis()
    for k in Q:
        if k != "outlet": continue
        d_, q_ = v.daily(t[ok], Q[k][ok], dtq[ok]); ax[1].step(d_, q_ / 86.4, where="pre", lw=1.8, label=k.replace("_", " ") + ", daily mean"); 
        if k == "outlet": ax[1].plot(t[ok], Q[k][ok] / 86.4, color="0.6", lw=.6, zorder=0, label="outlet, every step"); FLOW = q_ / 86.4
    hi = max(1e-3, float(Q["outlet"][ok].max()) / 86.4) if len(FLOW) else 1.; ax[1].set(xlabel="Days" + (f" from {START}" if clim else ""), ylabel="Streamflow, L/s", yscale="log", ylim=(max(hi * 1e-5, float(np.min(FLOW)) / 3 if len(FLOW) and np.min(FLOW) > 0 else hi * 1e-5), hi * 2)); ax[1].legend(frameon=False, fontsize=8); show(fig, "streamflow")
    print(f"Streamflow at the outlet, daily means: {FLOW.min():.3g} to {FLOW.max():.3g} L/s, mean {FLOW.mean():.3g} L/s" if len(FLOW) else "")
if OVER and total >= 1:                           # daily hydrographs of the outlet, the USGS gauges and your own places, as a table and a figure
    HG = hy.make(RUN, LOG_FLOW); [show(g, f.stem) for g, f in zip(HG["figures"], [f for f in HG["files"] if f.suffix == ".png"])]; print(f"Hydrographs: {RUN / 'hydrographs.csv'}")
if OVER and SEEN:                                 # the model beside the USGS gauges
    from matplotlib.dates import AutoDateLocator, ConciseDateFormatter
    fig = plt.figure(figsize=(13, 3.4 + 2.6 * len(SEEN)), layout="constrained"); gs = fig.add_gridspec(len(SEEN), 2, width_ratios=(1, 1.7)); a = fig.add_subplot(gs[:, 0]); cell_map(top, a, cmap="gist_earth", alpha=.45); STREAMS and a.plot(*np.concatenate([np.r_[np.array(l.coords), [[np.nan] * 2]] for l in STREAMS]).T, color="#1f6fd6", lw=.8); a.plot(*EDGE.exterior.xy, color="k", lw=1); a.plot(*OUTLETS.T, "r*", ms=14, label="Outlet of the model")
    q = np.array([(q["x"], q["y"]) for q in CROSS if q["kind"] == "culvert"]); len(q) and a.plot(*q.T, "s", color="0.25", ms=2.5, label="Culverts")
    for g, m in zip(SEEN, "^vD<>ph" * 9): a.plot(*g["at"], m, color="#e07b00", mec="k", ms=11, label=f"USGS {g['site']}"); a.annotate(g["site"], g["at"], (9, 5), textcoords="offset points", fontsize=9, fontweight="bold", path_effects=[__import__("matplotlib.patheffects").patheffects.withStroke(linewidth=3, foreground="w")])
    a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); a.legend(fontsize=8, loc="lower left", bbox_to_anchor=(0, -.12), ncols=2, frameon=False); a.set_title("USGS stream gauges in the watershed", fontsize=10); FIT = []
    for n, g in enumerate(SEEN):
        k = f"gauge_{g['cell'] % NX + 1}_{g['cell'] // NX + 1}"; d_, q_ = v.daily(t[ok], Q[k][ok], dtq[ok]); q_ = q_ / 86400; m = min(len(q_), len(g["flow"])); q_, o = q_[:m], g["flow"][:m]; F = vs.fit(q_, o); a = fig.add_subplot(gs[n, 1]); a.plot(clim["date"][:m], o, color="k", lw=1.4, label="USGS, measured"); a.plot(clim["date"][:m], q_, color="#d1495b", lw=1.4, label="VS3DT"); lo = max(1e-3, float(np.nanmin(o)) / 5); a.set(yscale="log", ylim=(lo, 2 * max(np.nanmax(o), q_.max())), ylabel="Daily mean flow, m\u00b3/s"); a.xaxis.set_major_formatter(ConciseDateFormatter(AutoDateLocator())); a.legend(frameon=False, fontsize=8)
        vs.write_table(RUN / f"compare_{g['site']}.csv", [dict(date=str(x), measured_m3_s="" if not np.isfinite(y) else round(float(y), 4), model_m3_s=round(float(z), 4)) for x, y, z in zip(clim["date"], o, q_)])
        if F: FIT.append(dict(site=g["site"], name=g["name"], **{k: round(q, 3) for k, q in F.items()})); a.set_title(f"{g['name']}\\nmodel / measured volume {F['volume']:.2f}, Kling-Gupta {F['kge']:.2f}, Nash-Sutcliffe {F['nse']:.2f}, r {F['r']:.2f}", fontsize=9); print(f"USGS {g['site']}: volume {F['volume']:.2f} x the measured, Kling-Gupta {F['kge']:.2f}, Nash-Sutcliffe {F['nse']:.2f} ({F['log_nse']:.2f} for the logarithms), correlation {F['r']:.2f}, {F['days']} days")
    show(fig, "gauges"); (RUN / "fit.json").write_text(json.dumps(FIT, indent=1))
rain = sum(p[0] * p[1] for p in periods) * 1000; stor = float(B["cum_storage"][-1]) * mm; evap, trans = tot("evaporation_out"), tot("transpiration_out")
if WQ:                                            # what each constituent did, and the samples
    q = wq.budget(RUN); KG = 10000 / area * 365.25 / total; print(f"\\nWater quality, kg per ha and year (error of the balance {q['error_percent']:.1e} %)\\n{'':20s}" + "".join(f"{t:>12s}" for t in ("rain", "irrigation", "discharges", "land", "residue", "streams", "plants", "reactions")))
    for k in wq.KEYS:
        if k in q: print(f"{wq.NAMES[k]:20s}" + "".join(f"{q[k][t] * KG:12.2f}" for t in ("in_rain", "in_irrigation", "in_discharge", "in_land", "in_residue", "out_stream", "out_uptake", "reactions")))
    if WPLACES:
        WFIT, g = wq.report(RUN); (RUN / "quality_fit.json").write_text(json.dumps(WFIT, indent=1))
        if g is not None: show(g, "water_quality")
    else: print("There are no water quality samples in the area and the days of this run")
rows = [("Rain", rain), ("Evaporation from the soil", -evap), ("Transpiration", -trans), ("Water leaving at the land surface (runoff and seepage)", -(rain - evap - trans - stor)), ("Gain in stored water", stor)]
if not OVER:
  for a, b_ in rows: print(f"{a:56s}{b_:9.1f} mm")
  print(f"Error of the water balance: {B['cum_error_percent'][-1]:.2e} %" + (f"; of the solute balance: {B['solute_error_percent'][-1]:.2e} %" if "solute_error_percent" in B else ""))
  fig, ax = plt.subplots(figsize=(8, 3.4), layout="constrained"); ax.plot(B["time"], B["cum_storage"] * mm, color="#1f6fd6", lw=2, label="gain in stored water"); ax.plot(B["time"], np.cumsum((B["evaporation_out"] + B["transpiration_out"]) * dt) * mm, color="#2a9d6f", lw=2, label="evapotranspiration"); ax.set(xlabel="Days", ylabel="mm"); ax.legend(frameon=False); show(fig, "water_balance")
''')
md("""
## 8. Maps (2-D)

`plot_map` cuts the model by layer (`k`, from 0), by `depth` below the land surface or at an `elevation`. Fields: `THETA` moisture content, `HEAD` pressure head, `TOTAL` total head, `CONC` concentration. `n` picks the output time (-1 = last).
""")
py('''
if MODEL == "3D":
    WHEN = R.at(periods[0][0]); fig, ax = plt.subplots(2, 2, figsize=(12, 8.5), layout="constrained")
    v.plot_map(R, "THETA", k=0, n=WHEN, ax=ax[0, 0], title=f"Moisture content, layer 1, day {R.times[WHEN]:g}"); v.plot_map(R, "THETA", depth=.75, ax=ax[0, 1], title=f"Moisture content 0.75 m deep, day {R.times[-1]:g}")
    dry = np.isfinite(R.zb[0]) & ~np.isfinite(R.water_table(-1)); dry = dry[R.active[0] > 0] if np.shape(R.active) == np.shape(R.zc) else dry
    if dry.mean() > .01: print(f"The water table lies below the base of the model in {100 * dry.mean():.0f} % of the columns, which are empty in the maps. Add deeper layers if it matters")
    v.plot_map(R, np.maximum(R.zb[0] - R.water_table(-1), 0), ax=ax[1, 0], cmap="YlGnBu_r", unit="m", title=f"Depth to water, day {R.times[-1]:g}")
    z = float(np.nanpercentile(np.where(ON, R.zb[0], np.nan), 40)) - 1.5; v.plot_map(R, "CONC" if SOLUTE else "HEAD", **(dict(depth=.3, vmin=0) if SOLUTE else dict(elevation=z)), ax=ax[1, 1])
    for a in ax.flat: a.set_xticks([]); a.set_yticks([]); a.set(xlabel="", ylabel="")
    show(fig, "maps")
    if OVER:
        from matplotlib.colors import LogNorm
        S = v.Surface(R); n = int(np.argmax([np.nansum(S.get("FLOW", m)) if S.times[m] > 0 else -1 for m in range(len(S.times))])); fig, ax = plt.subplots(2, 2, figsize=(12, 8.5), layout="constrained"); flow = S.get("FLOW", n) / 86.4; hi = max(float(np.nanmax(flow)), 1e-3)
        v.plot_map(R, np.maximum(flow, hi * 1e-5), ax=ax[0, 0], cmap="Blues", norm=LogNorm(hi * 1e-5, hi), unit="L/s", title=f"Flow over the land and in streams, day {S.times[n]:g}"); v.plot_map(R, 1000 * S.get("DEPTH", n), ax=ax[0, 1], cmap="YlGnBu", unit="mm", vmin=0, vmax=max(1., float(np.nanpercentile(1000 * S.get("DEPTH", n), 98))), title=f"Depth of water on the surface, day {S.times[n]:g}")
        v.plot_map(R, 1000 * S.total("RECHARGE", -1, 0), ax=ax[1, 0], cmap="RdBu", unit="mm", **dict(zip(("vmin", "vmax"), (lambda q: (-q, q))(max(1., float(np.nanpercentile(abs(1000 * S.total("RECHARGE", -1, 0)), 95)))))), title=f"Net recharge in {S.times[-1]:g} days (red: groundwater leaves)"); v.plot_map(R, 1000 * sum(S.total(q, -1, 0) for q in ("CANEVAP", "SOILEVAP", "OPENEVAP", "TRANSP")), ax=ax[1, 1], cmap="YlGn", unit="mm", title=f"Evapotranspiration in {S.times[-1]:g} days")
        for a in ax.flat: a.set_xticks([]); a.set_yticks([]); a.set(xlabel="", ylabel="")
        show(fig, "surface_maps")
else:
    fig, ax = plt.subplots(figsize=(6, 5), layout="constrained")
    for n, t in enumerate(R.times): ax.plot(R.get("THETA", n)[:, 0, nx // 2], R.zc[:, 0, nx // 2], color=plt.cm.viridis(n / max(1, len(R.times) - 1)), label=f"day {t:g}")
    ax.set(xlabel="Moisture content", ylabel="Elevation, m", title="Profile in the middle column"); ax.legend(fontsize=7, frameon=False); show(fig, "profiles")
''')
md("""
## 9. Vertical slices

`plot_section` cuts along a row, a column or any line, and draws the true shape of the layers and the water table. `grid=True` shows the cells. `maxdepth` zooms in on the upper ground.
""")
py('''
if MODEL == "3D":
    w = A["src"][0] * on; w = w if w.any() else on * 1.; at = [float((q * w * AREA).sum() / (w * AREA).sum()) for q in (cx, cy)]; ROW, COL = (int(np.clip(np.searchsorted(e, q, "right") - 1, 0, len(e) - 2)) for e, q in ((R.y, at[1]), (R.x, at[0])))      # slices through the middle of the source. Rows and columns count from 0; a Voronoi grid has up to 200 slice positions each way
    fig, ax = plt.subplots(4, 1, figsize=(11, 13), layout="constrained")
    v.plot_section(R, "THETA", row=ROW, ax=ax[0], maxdepth=5); v.plot_section(R, "HEAD", col=COL, ax=ax[1], unit="m", grid=True); v.plot_section(R, "THETA", line=LINE, ax=ax[2], maxdepth=5, title="Moisture content along SECTION"); v.plot_section(R, "CONC" if SOLUTE else "TOTAL", row=ROW, ax=ax[3], maxdepth=5)
else:
    fig, ax = plt.subplots(2, 1, figsize=(11, 7), layout="constrained"); v.plot_section(R, "THETA", row=0, ax=ax[0], grid=True); v.plot_section(R, "HEAD", row=0, ax=ax[1], unit="m")
show(fig, "sections")
''')
md("""
## 10. 3-D views

`plot_3d` draws the model as a block; `cut=(column, row)`, or `cut=(x, y)` on a Voronoi grid, takes away the south-east corner so that the inside shows. `plot_fence` stands slices along rows, columns and lines in their true places. If PyVista is installed (`pip install pyvista`), `v.pyvista_grid(R)` gives a grid for its own slicing tools, and ParaView opens the `.vtk` files in the run folder.
""")
py('''
if MODEL == "3D":
    a = v.plot_3d(R, "THETA", cut=(at[0], at[1]) if VOR else (COL, ROW), grid=False, title=f"Moisture content, day {R.times[-1]:g}, corner removed"); show(a, "block")
    a = v.plot_fence(R, "HEAD", rows=[ROW], cols=[COL], lines=[LINE], unit="m", title="Pressure head on three slices"); show(a, "fence")
else: print("The model has", MODEL, "dimensions: see section 9")
''')
md("""
## 11. Interactive slicer

In QGIS a window opens with a map and three cutting lines: west-east, south-north, and a line A-B in any direction. Drag a line, or the ends of A-B, and the slices follow. A click on the map brings the straight lines there, and a drag with the right button draws a new line A-B. Buttons choose the variable (moisture, heads, velocities and the water quality of the run), and sliders choose the time, the layer of the map and the depth of the slices. **3D view** shows the slices standing in their places. The plugin opens the same window for any finished run: Plugins > VS3DT > Move slices through a run.

In Jupyter there is a simpler version, which needs a live window: run `%matplotlib qt` or `%matplotlib widget` first, otherwise you get a still picture.
""")
py('''
if MODEL == "3D" and IN_QGIS: import vs3dt_slicer; VIEW = vs3dt_slicer.open_qt(RUN)      # keep the name VIEW: it holds the window
elif MODEL == "3D": VIEW = v.slice_viewer(R, "THETA", row=ROW, col=COL); show(VIEW, "slicer")      # keep the name VIEW: it holds the controls
''')
md("""
## 12. Maps and time-enabled layers into QGIS

With TIME_LAYERS, a second group holds the inputs and outputs that change with time: rain, evaporative demand and temperature for every day; and moisture, depth to water, water on the surface, flow, infiltration, recharge, evapotranspiration, snow and concentration for every saved time. Each layer is one GeoTIFF with a band for each time, and QGIS shows the band of the moment. Open the Temporal Controller (clock button, or View > Panels): it shows the first and the last day of the run and the dates of the frame. Press play. The dates are also written on the map above the watershed; untick the layer Date to hide them. A band covers the time from the output before it up to its own: moisture, depth and the like are the state at the end of that time, and the parts of the cycle are the mean over it, in mm/day. This needs QGIS 3.38 or later; an older QGIS shows the first band only.

Writes GeoTIFFs for the last output, the watershed, streams and outlet, and for a Voronoi grid its cells with the results as columns. In QGIS they are added to the open project in a group named after the run, which replaces an earlier group of that name. Elsewhere a new project, `vs3dt_<run>.qgz`, is written in the run folder. Your project file is not saved for you.
""")
py('''
QW = (ROOT / "tools/vs3dt_layers.py").read_text(encoding="utf-8")
if MODEL == "3D":
    day = f"day {R.times[-1]:g}"; layers = []
    def put(name, a, title, ramp, invert=False): v.save_raster(MAPS / f"{name}.tif", np.where(ON, a, np.nan), R, CRS, cell=max(10., float(np.ceil(np.sqrt((BOUNDS[2] - BOUNDS[0]) * (BOUNDS[3] - BOUNDS[1]) / 4e6))))); layers.append(dict(file=str(MAPS / f"{name}.tif"), title=f"{title}, {day}", ramp=ramp, invert=invert))
    f = MAPS / "watershed.gpkg"
    for n, t, k, s in (("outlet", "Outlet", "point", {"name": "star", "color": "255,0,0", "size": "4"}), ("streams", "Streams", "line", {"color": "31,111,214", "width": "0.5"}), ("boundary", "Watershed boundary", "polygon", {"style": "no", "outline_color": "0,0,0", "outline_width": "0.5"})): layers.append(dict(kind="vector", file=f"{f}|layername={n}", title=t, shape=k, look=s, show=True, label="name" if n == "streams" else None))
    def points_(name, title, rows, look):
        fc = dict(type="FeatureCollection", features=[dict(type="Feature", properties={k: (float(q) if isinstance(q, np.floating) else q) for k, q in r.items() if isinstance(q, (str, int, float, np.floating))}, geometry=dict(type="Point", coordinates=[float(c) for c in ll])) for r, ll in rows]); (MAPS / f"{name}.geojson").write_text(json.dumps(fc)); layers.insert(0, dict(kind="vector", file=str(MAPS / f"{name}.geojson"), title=title, shape="point", look=look, show=True))
    if CROSS: q = [r for r in CROSS if r["kind"] == "culvert"]; q and points_("culverts", "Culverts", list(zip(q, vs.transform([(r["x"], r["y"]) for r in q], CRS, 4326))), {"name": "square", "color": "70,70,70", "size": "1.6"})
    if SECTIONS: points_("channel_sections", "Channel sections", [(dict(name=str(r["name"]), **{k: float(r[k]) for k in ("bottom_width_m", "side_slope", "depth_m", "model_km2")}, source=str(r["source"])), p) for r, p in zip(SECTIONS, vs.transform([(float(r["x"]), float(r["y"])) for r in SECTIONS], CRS, 4326))], {"name": "cross2", "color": "180,0,90", "outline_color": "180,0,90", "size": "3.2"})
    if USE and USE["discharges"]: q = {k["permit"]: k for k in USE["discharges"]}; points_("discharges", "Discharges into streams (NPDES)", [(dict(permit=k, name=r["name"], mean_m3_a_day=float(np.mean([float(z["m3_a_day"]) for z in USE["discharges"] if z["permit"] == k]))), (float(r["lon"]), float(r["lat"]))) for k, r in q.items()], {"name": "diamond", "color": "209,73,91", "size": "3.2"})
    if USE and USE["land"]: points_("land_application", "Wastewater spread on land", [({k: r[k] for k in ("permit", "name", "m3_a_year")}, (float(r["lon"]), float(r["lat"]))) for r in USE["land"]], {"name": "circle", "color": "120,170,60", "size": "3"})
    if SEEN: points_("usgs_gauges", "USGS stream gauges", [({**{k: g[k] for k in ("site", "name", "area_km2")}, **next((f_ for f_ in FIT if f_["site"] == g["site"]), {})}, g["lonlat"]) for g in SEEN], {"name": "triangle", "color": "224,123,0", "outline_color": "0,0,0", "size": "4.5"})
    if WQ and WPLACES: points_("wq_stations", "Water quality stations", [(dict(station=g["station"], name=g["name"], kind=g["kind"], samples=sum(str(z["station"]) == str(g["station"]) for z in SAMPLES)), g["lonlat"]) for g in WPLACES], {"name": "circle", "color": "46,139,87", "outline_color": "0,0,0", "size": "3.6"})
    if PLACES: points_("hydrograph_points", "Hydrograph points", [(dict(name=g["name"], area_km2=g["area_km2"]), g["lonlat"]) for g in PLACES], {"name": "pentagon", "color": "122,31,162", "outline_color": "0,0,0", "size": "4"})
    if VOR:
        q = v.save_cells(MAPS / "voronoi_cells.gpkg", R, CRS, land_surface_m=R.zb[0], depth_to_water_m=np.maximum(R.zb[0] - R.water_table(-1), 0), moisture_layer1=R.get("THETA")[0], stream=STREAM[0] * 1., k_layer1_m_d=soil["ksat"][0, 0], **(dict(conc_layer1=R.get("CONC")[0]) if SOLUTE else {})); layers.append(dict(kind="vector", file=str(q), title="Voronoi cells", shape="polygon", look={"style": "no", "outline_color": "110,110,110", "outline_width": "0.1"}, show=False))
    if SUPPLY: put("irrigation_mm_a_year", IRRIGATED, "Irrigation, mm a year", "YlGnBu"); layers[-1]["title"] = "Irrigation, mm a year"
    put("depth_to_water_m", np.maximum(R.zb[0] - R.water_table(-1), 0), "Depth to water, m", "Blues", True); layers[-1]["show"] = True; put("water_table_m", R.water_table(-1), "Water table elevation, m", "Viridis")
    for d in (.1, .5, 1.): put(f"moisture_{d:g}m", v.slice_depth(R, "THETA", d), f"Moisture content {d:g} m deep", "YlGnBu")
    if SOLUTE: put("concentration_top_1m", np.where(ON, np.max(np.where((R.zb[0] - R.zc) <= 1, np.nan_to_num(R.get("CONC")), 0), axis=0), np.nan), "Largest concentration in the top metre", "Magma", True)
    if WQ: [put(k, a, wq.MAP_NAMES[k][0], wq.MAP_NAMES[k][1], wq.MAP_NAMES[k][2]) for k, a in wq.maps(R, -1).items()]
    v.save_raster(MAPS / "land_surface_m.tif", np.where(ON, R.zb[0], np.nan), R, CRS, cell=max(10., float(np.ceil(np.sqrt((BOUNDS[2] - BOUNDS[0]) * (BOUNDS[3] - BOUNDS[1]) / 4e6)))))
    J = dict(group=f"VS3DT {RUN_NAME}", layers=layers, terrain=str(DATA / "dem.tif" if (DATA / "dem.tif").exists() else MAPS / "land_surface_m.tif")); TIMES = []
    if TIME_LAYERS:                                # one GeoTIFF for each variable, one band for each time
        import datetime as dt
        day0 = dt.datetime.fromisoformat(str(START)); at_ = lambda t: (day0 + dt.timedelta(seconds=round(float(t) * 86400))).isoformat(timespec="seconds"); PXT = float(TIME_PIXEL_M or (VORONOI_M[0] if VOR else CELL_M)); (MAPS / "time").mkdir(exist_ok=True); [f.unlink() for f in (MAPS / "time").glob("*.tif")]
        if not clim: print(f"Without CLIMATE, day 0 of the time layers is START, {START}")
        def series(name, a, edges, title, ramp, invert=False, low=None):
            a = np.asarray(a, float); a = np.where(ON, a, np.nan); q = np.nanpercentile(a, [1, 99.5]); lo, hi = (q[0] if low is None else low), q[1]; when = [(at_(x), at_(y)) for x, y in zip(edges[:-1], edges[1:])]
            v.save_raster(MAPS / f"time/{name}.tif", a, R, CRS, cell=PXT, names=[y.replace("T", " ") for _, y in when]); TIMES.append(dict(file=str(MAPS / f"time/{name}.tif"), title=title, ramp=ramp, invert=invert, times=when, span=(float(lo), float(max(hi, lo + 1e-6)))))
        # inputs, day by day
        e = np.r_[0, np.cumsum([p[0] for p in periods])]; days_ = np.unique(np.r_[np.arange(0, total, 1.), total]); k_ = [np.minimum(np.diff(np.interp(days_, e, np.r_[0, np.cumsum([p[0] * p[n] for p in periods])])) / np.diff(days_), np.inf) for n in (1, 2, 3)]; one = np.ones(R.zb.shape[1:]); f2 = lambda a: a.reshape(R.zb.shape[1:])
        series("in_rain_mm_d", 1000 * k_[0][(...,) + (None,) * one.ndim] * one, days_, "Input: precipitation, mm/day", "Blues", low=0.)
        ev = (PEVF, PETF) if split else (np.ones((NY, NX)), np.ones((NY, NX))); series("in_demand_mm_d", 1000 * (k_[1][(...,) + (None,) * one.ndim] * f2(ev[0]) + k_[2][(...,) + (None,) * one.ndim] * f2(ev[1])), days_, "Input: evaporative demand, mm/day", "Oranges", low=0.)
        if clim is not None and np.isfinite(clim["tmin"]).all(): T_ = (clim["tmin"] + clim["tmax"]) / 2; series("in_temperature_c", T_[(...,) + (None,) * one.ndim] + f2(np.nan_to_num(A["warmer"][0])), np.arange(len(T_) + 1.), "Input: mean temperature, degrees C", "RdYlBu", True)
        # outputs, at every saved time
        N = [n for n, t in enumerate(R.times) if t > 1e-9]; e = np.r_[0., R.times[N]]
        for d in (.1, .5, 1.): series(f"out_moisture_{d:g}m", [v.slice_depth(R, "THETA", d, n) for n in N], e, f"Output: moisture content {d:g} m deep", "YlGnBu")
        series("out_depth_to_water_m", [np.maximum(R.zb[0] - R.water_table(n), 0) for n in N], e, "Output: depth to water, m", "Blues", True, 0.); series("out_water_table_m", [R.water_table(n) for n in N], e, "Output: water table elevation, m", "Viridis")
        if OVER:
            M_ = [S.at(R.times[n]) for n in N]; series("out_surface_depth_mm", [1000 * S.get("DEPTH", m) for m in M_], e, "Output: water on the surface, mm", "Blues", low=0.); series("out_flow_log10_L_s", [np.log10(np.maximum(S.get("FLOW", m) / 86.4, 1e-3)) for m in M_], e, "Output: flow over land and in streams, log10 of L/s", "Blues", low=-3.)
            f = lambda *k: [1000 * sum(S.get(q, m) - S.get(q, m0) for q in k) / (b_ - a_) for m0, m, a_, b_ in zip([S.at(0.)] + M_[:-1], M_, e[:-1], e[1:])]
            series("out_infiltration_mm_d", f("INFIL"), e, "Output: infiltration, mm/day", "Greens", low=0.); series("out_seepage_mm_d", f("EXFIL"), e, "Output: seepage to the surface, mm/day", "Purples", low=0.); series("out_recharge_mm_d", f("RECHARGE"), e, "Output: net recharge, mm/day", "RdBu"); series("out_et_mm_d", f("CANEVAP", "SOILEVAP", "OPENEVAP", "TRANSP"), e, "Output: evapotranspiration, mm/day", "YlGn", low=0.)
            if max(np.nanmax(S.get("SNOW", m)) for m in M_) > 1e-6: series("out_snow_mm", [1000 * S.get("SNOW", m) for m in M_], e, "Output: snow, mm of water", "PuBu", low=0.)
        if SOLUTE: series("out_concentration", [np.max(np.where((R.zb[0] - R.zc) <= 1, np.nan_to_num(R.get("CONC", n)), 0), axis=0) for n in N], e, "Output: largest concentration in the top metre", "Magma", True, 0.)
        if WQ: q = [wq.maps(R, n) for n in N]; [series(f"out_{k}", [z[k] for z in q], e, "Output: " + wq.MAP_NAMES[k][0], wq.MAP_NAMES[k][1], wq.MAP_NAMES[k][2], 0.) for k in q[-1]]
        [q.update(show=True) for q in TIMES if "depth_to_water" in q["file"]]; [q.update(show=False) for q in layers if q["title"].startswith("Depth to water")]; J["time"] = dict(group=f"VS3DT {RUN_NAME}, through time", layers=TIMES); J["range"] = [at_(0), at_(total)]; J["step_days"] = float(np.median(np.diff(e))); print(f"{len(TIMES)} time-enabled layers, {J['range'][0][:10]} to {J['range'][1][:10]}, in {MAPS / 'time'}")
    if IN_QGIS:
        ns = {"__name__": "vs3dt_qgis"}; exec(QW, ns); bad = ns["add"](QgsProject.instance(), J); print(f"{len(layers) + len(TIMES) - len(bad)} maps added to the project" + (f"; failed: {bad}" if bad else ""))
    else:
        exe = next((f"{a}/Contents/MacOS/python" for a in sorted(glob.glob("/Applications/QGIS*.app"), key=len) if os.path.exists(f"{a}/Contents/MacOS/python")), None)
        if exe is None: print("QGIS was not found. The GeoTIFFs are in", MAPS)
        else:
            J.update(project=str(RUN / f"vs3dt_{RUN_NAME}.qgz"), crs=CRS); (RUN / "qgis.json").write_text(json.dumps(J)); (RUN / "qgis_worker.py").write_text(QW + "J = json.load(open(sys.argv[1])); app = QgsApplication([], False); app.initQgis(); p = QgsProject.instance(); p.setCrs(QgsCoordinateReferenceSystem.fromWkt(J['crs'])); bad = add(p, J); ok = p.write(J['project']); print('OK' if ok and not bad else 'PROBLEM', len(p.mapLayers()), 'maps', bad); sys.stdout.flush(); os._exit(0 if ok and not bad else 1)\\n")
            env = {k: q for k, q in os.environ.items() if not k.startswith(("PYTHON", "CONDA", "GDAL", "PROJ"))}; res = Path(exe).parents[1] / "Resources/qgis"; env.update(QT_QPA_PLATFORM="offscreen", **{k: str(d) for k, d in (("GDAL_DATA", res / "gdal"), ("PROJ_DATA", res / "proj"), ("PROJ_LIB", res / "proj")) if d.exists()})
            r = subprocess.run([exe, str(RUN / "qgis_worker.py"), str(RUN / "qgis.json")], capture_output=True, text=True, env=env, timeout=300); print(r.stdout.strip()[-400:] or r.stderr[-1000:]); print("QGIS project:", J["project"])
else: print("Maps need MODEL = '3D'")
''')
md("""
## 13. Calibration and uncertainty

Needs a finished run with a USGS gauge (`USGS_GAUGE = "auto"` in section 1), or with water quality samples (`QUALITY`), or both. Set `CALIBRATE = True` for a pattern search over the factors, `FIT_TO` to choose what it follows, and `DRAWS = 32` to see what the ranges of POLARIS and of the rock types leave open. Each does many runs side by side, so use a coarse grid. The methods are in the users manual. Afterwards put the factors that it prints in `CALIBRATION` in section 1, and run the notebook again.
""")
py('''
CALIBRATE, DRAWS = False, 0
FIT_TO = None              # "flow", "quality" or "both". None = all that the run has data for. A good order is the flow first, then the quality
FIT_YEARS, CHECK_YEARS, ROUNDS, AT_ONCE = None, None, 3, None        # years as (2024, 2025). None = the last year but one, or the last if there are only two; and the last year for the check
if (CALIBRATE or DRAWS) and not (RUN / "gauges.json").exists(): print("This run has neither a USGS gauge nor water quality samples in it")
elif CALIBRATE or DRAWS:
    import vs3dt_calibrate as vc
    _y = sorted({int(q) for q in vc.Case(RUN).years}); fit_ = FIT_YEARS or ((_y[max(0, len(_y) - 2)],) * 2 if len(_y) > 2 else (_y[-1],) * 2); check_ = CHECK_YEARS or ((_y[-1],) * 2 if len(_y) > 2 else None)
    if CALIBRATE: case_, best_, _ = vc.session(RUN, fit_, check_, ROUNDS, 0, AT_ONCE, what=FIT_TO); case_.sites and show(vc.plot_fit(case_, best_, fit_, check_), "calibration"); best_.get("pairs") and show(vc.plot_quality(case_, best_), "calibration_quality"); print("CALIBRATION =", {k: round(q, 4) for k, q in best_["factors"].items() if abs(q - 1) > 1e-6})
    if DRAWS: case_, _, unc_ = vc.session(RUN, fit_, check_, ROUNDS, DRAWS, AT_ONCE); show(vc.plot_uncertainty(case_, unc_, fit_), "uncertainty")
else: print("Not asked for: CALIBRATE is False and DRAWS is 0")
''')
md("""
## 14. Scenarios of weather and land management

Runs after the model is built and calibrated. A scenario is a copy of the finished run in which you change the weather (WEATHER_SCENARIO in section 1), the use of the land in areas that you choose, or both; the run itself does not change. An area is one or more kinds of land cover (the numbers in `data/vegetation/landcover_classes.csv`; 82 is cultivated crops in the NLCD), polygons, a polygon layer, or both together. Each area can hold any of these:

| Item | What it does |
|---|---|
| `irrigation`, `fertilizer`, `harvest` | as before |
| `wastewater` | Water arrives every day, and a pond keeps it on wet or freezing days, out of season, and after the yearly limit of nitrogen. Tells how large the pond must be |
| `biosolids` | Plant-available nitrogen from the dry matter and its nitrogen, cut to your limit, and moved to a dry day |
| `crop` | A crop from the pick list below, from the plant database of SWAT+: roots, water on leaves, and water demand through its season |
| `cover_to` | The land becomes another kind of land cover: roots, water demand, roughness, water on leaves, and loads |
| `cover_crop` | Green plants in the off season; at the end, their nitrogen stays on the field |
| `tillage` | Roughness of the field, residue that slows evaporation, and a change of the topsoil's conductivity if you know one |

Fertilizer, biosolids and the water quality of irrigation and wastewater need a run with QUALITY. `crop`, `cover_to`, `cover_crop` and `tillage` need VEGETATION. With the monthly wet year only these four can be used, since its periods are not days of a calendar. All items and their sources are at the top of `tools/vs3dt_scenario.py` and `tools/vs3dt_manage.py`. The starting values are general ones: put in the numbers of your permit, laboratory and fields.

To compare several scenarios, change the name in SCENARIO and run the cell again: the table and the figure show all that are complete.
""")
py('''
# The pick list of crops: put the name of one into crop= of an area below, or write crop="ask" to choose when the cell runs
import vs3dt_crops as vc; vc.show()
''')
py('''
SCENARIO = None            # a name, such as "crops_irrigated", runs the areas below, and WEATHER_SCENARIO if it is set, beside the finished model. For the weather alone, set AREAS = []
AREAS = [dict(name="Crops", classes=[82], layer=None,                                      # layer = a polygon layer in QGIS, or a file
              irrigation=dict(basis="monthly", unit="mm", months=[0, 0, 0, 20, 40, 60, 70, 50, 20, 0, 0, 0], source="below", water=dict(do=-1., no3=1., cl=10., bod=1.)),      # the method is your choice. "monthly" = your twelve amounts. Also basis="demand", amount=25, first="04-15", last="09-15" = computed: what the crop asks and the rain does not give, at most amount a week; basis="annual", amount=250, first="04-15", last="09-15"; basis="daily", amount=3 with first and last; or basis="daily", file="irrigation.csv" with the columns date and amount. unit = "mm" or "inches". source = "below" (deep wells), "model" (its lowest layer) or "stream"
              fertilizer=[dict(date="04-20", n_kg_ha=100., cl_kg_ha=40., days=10.)],         # each year on this day. "2025-04-20" = once
              harvest=[dict(date="09-20", take=.6, residue=.3, cover_after=.2, regrow_days=45.)])]
# More that an area can hold. Take away the # and put the lines you need into the dict of an area above, or make a new area:
#   wastewater=dict(amount_week=25., most_day=12., unit="mm", first="01-01", last="12-31", rain_stop_mm=6., n_limit_kg_ha=200., water=dict(do=2., no3=10., cl=60., bod=10.))      # no3 = plant-available nitrogen, mg/L
#   biosolids=[dict(date="04-01", dry_t_ha=5., nh4_percent=.5, organic_n_percent=4., mineral_share=.2, n_limit_kg_ha=120.)]      # % of dry matter
#   crop="corn"                                                                            # a name from the pick list above, or "ask" to choose from a list when the cell runs. Or dict(name="corn", plant="04-10", harvest="09-01", root_depth_m=1.2)
#   cover_to=42                                                                            # evergreen forest. Or your own values: dict(code=42, root_depth_m=2., manning_n=.2)
#   cover_crop=dict(plant="10-01", end="04-15", cover=.6, residue=.8)
#   tillage=dict(kind="no-till", residue_cover=.6)                                         # "conventional", "reduced" or "no-till"; also soil_k=1.5, depth_m=.2
import vs3dt_manage as vm, vs3dt_scenario as vx
if SCENARIO:
    for q in AREAS: q["layer"] = source(q["layer"]) if q.get("layer") else None
    print("\\n".join(vm.warnings(RUN))); vx.run(RUN, SCENARIO, AREAS, WEATHER_SCENARIO, PROCESSES); wet_ = (WEATHER_SCENARIO or {}).get("wet_year")
    if wet_: _, fig = vx.months(RUN, SCENARIO); show(fig, "water_table_months")
    if not (wet_ and wet_.get("data") == "monthly"): _, fig = vx.compare(RUN); show(fig, "scenarios")      # months near steady state are not years, so they have no place in this comparison
else: print("Not asked for: SCENARIO is None")
''')
md("""
## 15. VS3DT beside ParFlow and MODFLOW 6

The same 61 days of a coastal plain watershed in the three programs. The site data are not part of this package; the users manual gives the results.
""")
py('''
F = ROOT / "comparison/watershed_results.json"
if F.exists():
    q = json.loads(F.read_text()); print(f"{q['cells']:,} cells, {q['days']} days, net rain {q['net_rain_mm']:.0f} mm\\n\\n{'':12s}{'outflow, mm':>13s}{'storage gain, mm':>18s}{'median depth to water, m':>26s}")
    for k in ("VS3DT", "ParFlow", "MODFLOW 6"): print(f"{k:12s}{q[k]['outflow_mm']:13.1f}{q[k]['storage_gain_mm']:18.1f}{q[k]['median_depth_to_water_m']:26.2f}")
    print("\\nDifference in pressure head over all cells and days")
    for k in q:
        if " - " in k: print(f"  {k:24s} rms {q[k]['head_rms_m_all_days']:.3f} m; {q[k]['head_within_5cm_percent']:.0f} % of values within 5 cm")
    print("\\nRun time, seconds"); [print(f"  {k:32s}{t:7.0f}") for k, t in q["seconds"].items()]
    for n in ("watershed_depth_to_water", "watershed_flows"):
        im = plt.imread(ROOT / f"comparison/figures/{n}.png"); fig = plt.figure(figsize=(11, 11 * im.shape[0] / im.shape[1])); ax = fig.add_axes((0, 0, 1, 1)); ax.imshow(im); ax.axis("off"); show(fig, n)
else: print("Not run yet:", F)
F = ROOT / "comparison/watershed_voronoi_results.json"
if F.exists():
    q = json.loads(F.read_text()); d = q["VS3DT - MODFLOW 6"]; print(f"\\nThe same watershed on a Voronoi grid of {q['cells']:,} cells\\n" + "\\n".join(f"  {k:12s} outflow {q[k]['outflow_mm']:.1f} mm, storage gain {q[k]['storage_gain_mm']:.1f} mm" for k in ("VS3DT", "MODFLOW 6")) + f"\\n  heads: rms difference {d['head_rms_m_all_days']:.3f} m, {d['head_within_5cm_percent']:.1f} % within 5 cm\\n  seconds: " + ", ".join(f"{k} {t:.0f}" for k, t in q["seconds"].items()))
    im = plt.imread(ROOT / "comparison/figures/watershed_voronoi.png"); fig = plt.figure(figsize=(11, 11 * im.shape[0] / im.shape[1])); ax = fig.add_axes((0, 0, 1, 1)); ax.imshow(im); ax.axis("off"); show(fig, "watershed_voronoi")
''')
md("""
## What to do next

- **Your own area:** use the guided setup (`VS3DT_Start.command`), or put the names of your DEM layer and your outlet point layer in DEM and OUTLET, and set SOURCE and SECTION to None. If you already have a watershed polygon, set OUTLET to None and use WATERSHED.
- **Watershed not right?** Move the outlet point onto the stream, change SNAP_M, or use a DEM that reaches farther. The log warns you when the watershed touches the edge of the DEM.
- **A quick look first:** set `MODEL = "2D"`, and draw SECTION as a line layer in QGIS.
- **Trouble with convergence, and every input item:** see `doc/VS3DT_Users_Manual.pdf`.
- **Before you rely on results,** halve the layer thickness near the surface once and see whether the answer changes.
""")
import sys
if "--plugin" in sys.argv:                       # the notebook of the QGIS plugin: no example area, and no comparison with other programs
    n = next(i for i, c in enumerate(C) if c.source.startswith("## 15.")); del C[n:n + 2]; t = C[0].source; a = t.index("The settings below build"); t = t[:a] + t[t.index("**The guided setup**"):]; C[0].source = "\n".join(l for l in t.split("\n") if not l.startswith("| 15 |")).replace("Open `VS3DT_Start.command` in the VS3DT folder: QGIS opens on a map of the United States, you click", "Choose Plugins > VS3DT > Guided setup in QGIS: a map of the United States opens, you click")
    for c in C:
        for a, b in (('"coastal_example"   # folder', '"my_area"          # folder'), ('"../dem.tiff"    ', '"my_dem"         '), ('"../outlet.shp"  ', '"my_outlet"      '), ("SOURCE    = (500., 900., 1000., 1300.)       #", "SOURCE    = None          #"), ("TRANSPORT = True", "TRANSPORT = False"), ("DEEP_K    = {8: .4, 9: .4, 10: .4}     #", "DEEP_K    = {}            #"), ("use the guided setup (`VS3DT_Start.command`)", "use the guided setup (Plugins > VS3DT)")): c.source = c.source.replace(a, b)
nb=nf.v4.new_notebook(cells=C,metadata={"kernelspec":{"display_name":"Python 3","language":"python","name":"python3"},"language_info":{"name":"python"}}); nf.write(nb,sys.argv[1])
