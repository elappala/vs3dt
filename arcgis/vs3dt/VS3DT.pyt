# -*- coding: utf-8 -*-
"""VS3DT for ArcGIS Pro: a Python toolbox with the guided setup of a watershed model, its runs, and their maps, hydrographs, calibration and scenarios.

The panes only collect the choices. tools/vs3dt_steps.py in the VS3DT folder does the work in a program of its own, so that ArcGIS Pro stays free
and a step can be cancelled. The VS3DT folder is outside the toolbox, and an update never touches a model in it."""
import datetime, importlib, json, os, sys
from pathlib import Path
import arcpy
HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path: sys.path.insert(0, HERE)
import vs3dt_pro as pro
importlib.reload(pro)
MONTHS = ("Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec")
CON = (("do", "Dissolved oxygen"), ("no3", "Nitrate (as nitrogen)"), ("cl", "Chloride"), ("bod", "BOD (ultimate, carbonaceous)"))
WAYS = (("run", "As in the run"), ("change", "Changed rain, demand and temperature"), ("daily", "A wet year of the record, day by day"), ("monthly", "A wet year of the record, each month near steady state"))
BASIS = (("demand", "Computed from crop demand, at most this each week"), ("daily", "My amount each day"), ("monthly", "My amount each month"), ("annual", "My amount each year"))
WATER = (("below", "Wells deeper than the model"), ("model", "The lowest layer of the model"), ("stream", "The larger streams"))
GRIDS = (("voronoi", "Voronoi polygons, small along streams"), ("rectangular", "Square cells"))
FIT = (("flow", "Streamflow of the USGS gauge"), ("quality", "Water quality samples"), ("both", "Streamflow and water quality, each for half"))
RATES = dict(k_bod_soil="Loss of BOD in the soil, per day", k_bod_water="Loss of BOD in streams, per day", v_settle="Settling of BOD in streams, m/day", k_denit_soil="Denitrification in the soil, per day", v_denit_water="Denitrification in streams, m/day", soil_o2="Oxygen use of the soil, mg/L of its water a day", sod="Oxygen use of the stream bed, g/m2 a day", reaeration="Reaeration of streams, times O'Connor-Dobbins", kl_min="Smallest reaeration, m/day", k_air="Exchange of soil water with air, per day", k_o2="Oxygen at which use of it is halved, mg/L", k_inhibit="Oxygen at which denitrification is halved, mg/L", carbon_depth="Depth over which soil carbon falls off, m", carbon_deep="Share of it that stays at depth, 0-1", k_litter="Turnover of plants to litter, per day", k_mineral="Release of nitrogen from litter, per day")

# ------------------------------------------------------------------ help for the panes
def par(name, title, kind="GPString", need=False, value=None, pick=None, group=None, many=False, columns=None, out=False):
    p = arcpy.Parameter(name=name, displayName=title, datatype=kind, parameterType="Derived" if out else "Required" if need else "Optional", direction="Output" if out else "Input", multiValue=many)
    if columns: p.columns = columns
    if group: p.category = group
    if pick is not None: p.filter.type = "ValueList"; p.filter.list = list(pick)
    if value is not None: p.value = value
    return p
def low(p, a, b): p.filter.type = "Range"; p.filter.list = [a, b]; return p
def names(C): return [c[1] for c in C]
def key(C, text): return next((c[0] for c in C if c[1] == text), None)
def title(C, k): return next((c[1] for c in C if c[0] == k), None)
class Tool:
    """What the tools share."""
    label = ""; description = ""; category = ""; step = ""; canRunInBackground = False
    def __init_subclass__(cls, **k):
        """The values of a model fill the pane, but never replace what a script or ModelBuilder gave in the same call."""
        super().__init_subclass__(**k); f = cls.__dict__.get("updateParameters"); g = cls.__dict__.get("execute")
        if g is not None:
            def execute(self, parameters, messages):                       # an error message ends the tool as failed; an exception would add a page of Python to it
                try: return g(self, parameters, messages)
                except arcpy.ExecuteError as e: str(e).strip() and messages.addErrorMessage(str(e).strip())
            cls.execute = execute
        if f is None: return
        def update(self, parameters):
            given = [(p, p.values if p.multiValue or p.datatype == "Value Table" else p.valueAsText) for p in parameters if p.name != "model" and p.altered and not p.hasBeenValidated and p.valueAsText]; f(self, parameters)
            for p, v in given:
                if (p.values if p.multiValue or p.datatype == "Value Table" else p.valueAsText) != v:
                    try: p.value = v
                    except (ValueError, RuntimeError): pass
        cls.updateParameters = update
    def isLicensed(self): return True
    def updateMessages(self, parameters): return
    def updateParameters(self, parameters): return
    def postExecute(self, parameters): return
    def model(self, finished=False): return par("model", "Model", need=True, pick=pro.models(finished))
    def filled(self, P, force=False):
        """The values of the chosen model, once: when another model is chosen. None when nothing has to be filled in."""
        p = P["model"]
        if not p.altered or p.hasBeenValidated or not p.valueAsText: return None
        return pro.known(p.valueAsText)
    @staticmethod
    def named(parameters): return {p.name: p for p in parameters}
def rows_of(p): return [[None if x in ("", None) else x for x in r] for r in (p.values or [])]
def number(p, other=None): return other if p.value is None else float(p.value)

SETUP, RESULTS, LAND, PROGRAM = "1 Guided setup", "2 Finished runs", "3 Scenarios", "4 Program"

class Toolbox:
    def __init__(self): self.label = "VS3DT"; self.alias = "vs3dt"; self.tools = [Outlet, Elevation, Neighbour, Soils, Geology, Weather, Vegetation, Quality, Model, Calibrate, Advice, Show, Contours, Slices, Scene, Hydrographs, Places, Area, Scenario, Compare, Program, Refresh]

class Outlet(Tool):
    label = "1. Watershed outlet"; category = SETUP
    description = "Click the point on your stream where the water leaves your area. The point moves to the largest stream within the distance. The tool then lists the elevation models that cover the place."
    def getParameterInfo(self):
        a = par("point", "Outlet: click one point on the map", "GPFeatureRecordSetLayer", need=True); a.filter.list = ["Point"]; a.value = pro.template("point")
        return [a, par("name", "Name of the model (empty: named after its stream in step 8)"), low(par("snap_m", "Move to a stream within, m", "GPDouble", True, 100.), 1, 2000), low(par("stream_km2", "A stream starts where this much land drains, km2", "GPDouble", True, .1), .001, 50), par("out", "Model", out=True)]
    def execute(self, parameters, messages):
        P = self.named(parameters); q = pro.points(P["point"].value)
        if len(q) != 1: raise arcpy.ExecuteError(f"Click exactly one point for the outlet. There are {len(q)}.")
        r = pro.work("outlet", dict(lonlat=q[0]["lonlat"], name=P["name"].valueAsText or "", snap_m=P["snap_m"].value, stream_km2=P["stream_km2"].value), messages); P["out"].value = r["name"]

class Elevation(Tool):
    label = "2. Elevation and watershed"; category = SETUP
    description = "Builds the watershed and its streams from the elevation model. The models are in order, best first. To move the outlet, start again with step 1."
    def getParameterInfo(self): return [self.model(), par("dem", "Elevation model (empty: the best one)"), par("stream_name", "Your own name for the stream (empty: the official one)")]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P)
        if s: P["dem"].filter.list = [r["name"] for r in s.get("dem_rows", [])]; P["dem"].value = P["dem"].filter.list[0] if P["dem"].filter.list else None
    def execute(self, parameters, messages): P = self.named(parameters); pro.work("elevation", dict(name=P["model"].valueAsText, dem=P["dem"].valueAsText, adjacent=[], stream_name=P["stream_name"].valueAsText or ""), messages, drop=True)

class Neighbour(Tool):
    label = "2b. Adjacent watersheds and name of the stream"; category = SETUP
    description = "Optional. Adds watersheds that share a divide with yours: click where each neighbouring stream leaves its watershed. Or gives the stream at the outlet your own name. The area is built again, so steps 3 to 7 have to follow."
    def getParameterInfo(self):
        a = par("points", "Outlets of adjacent watersheds: click on the map", "GPFeatureRecordSetLayer"); a.filter.list = ["Point"]; a.value = pro.template("point")
        return [self.model(), par("do", "What to do", need=True, value="Add these watersheds", pick=["Add these watersheds", "Remove the last one", "Only change the name of the stream"]), a, par("dem", "Elevation model (empty: the best one)"), par("stream_name", "Your own name for the stream (empty: the official one)")]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P); P["points"].enabled = P["do"].valueAsText == "Add these watersheds"
        if s: P["dem"].filter.list = [r["name"] for r in s.get("dem_rows", [])]; P["stream_name"].value = s.get("stream") or None
    def execute(self, parameters, messages):
        P = self.named(parameters); n = P["model"].valueAsText; do = P["do"].valueAsText; t = P["stream_name"].valueAsText or ""; old = pro.known(n).get("adjacent") or []
        if do.startswith("Only"): return pro.work("rename_stream", dict(name=n, stream_name=t), messages, drop=True)
        new = old[:-1] if do.startswith("Remove") else old + [q["lonlat"] for q in pro.points(P["points"].value)]
        if new == old: raise arcpy.ExecuteError("Click at least one point." if do.startswith("Add") else "There is no adjacent watershed to remove.")
        pro.work("elevation", dict(name=n, dem=P["dem"].valueAsText, adjacent=new, stream_name=t), messages, drop=True)

class Soils(Tool):
    label = "3. Soils, 0 to 2 m"; category = SETUP
    description = "POLARIS is the starting choice. Compare the sources to see how far they agree in your watershed: the table is in the messages."
    def getParameterInfo(self): C = pro.lists()["soils"]; return [self.model(), par("source", "Soil map", need=True, value=C[0][1], pick=names(C)), par("compare", "Compare the sources", "GPBoolean", value=False)]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P)
        if s and s.get("soils"): P["source"].value = title(pro.lists()["soils"], s["soils"])
    def execute(self, parameters, messages): P = self.named(parameters); pro.work("soils", dict(name=P["model"].valueAsText, source=key(pro.lists()["soils"], P["source"].valueAsText), compare=bool(P["compare"].value)), messages)

class Geology(Tool):
    label = "4. Geologic units below the soil"; category = SETUP
    description = "Reads the units. Run it once to read them; the table then holds the published averages. Change any value that you know better, and run it again to save it."
    COL = ("k_m_day", "kz_ratio", "porosity", "residual", "ss_1_m", "alpha_1_m", "n")
    def getParameterInfo(self): C = [*pro.lists()["geology"]]; return [self.model(), par("source", "Source", need=True, pick=names(C)), low(par("soil_depth_m", "The soil values reach down to, m (over hard rock: to bedrock)", "GPDouble", True, 2.), .1, 30), par("rows", "Units", "GPValueTable", columns=[["GPString", "Unit", "ReadOnly"], ["GPString", "Name", "ReadOnly"]] + [["GPDouble", t] for t in ("K, m/day", "Kz/Kx", "Porosity", "Residual", "Ss, 1/m", "Alpha, 1/m", "n")]), par("again", "Read the units again, and drop your changes", "GPBoolean", value=False)]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P); C = pro.lists()["geology"]
        if s:
            g = s.get("geology"); P["source"].value = title(C, g["source"] if g else "none" if "geology" in s.get("steps", {}) else "framework" if s.get("framework") else "sgmc"); P["soil_depth_m"].value = s.get("soil_depth_m", 2.)
            P["rows"].values = [[str(r["unit"]), str(r["name"])[:80]] + [r.get(k) for k in self.COL] for r in g["rows"]] if g and g.get("rows") else None
    def updateMessages(self, parameters):
        P = self.named(parameters); s = pro.known(P["model"].valueAsText) if P["model"].valueAsText else {}
        if key(pro.lists()["geology"], P["source"].valueAsText) == "framework" and not s.get("framework", True): P["source"].setErrorMessage("This source covers only the coastal plain of the Carolinas.")
    def execute(self, parameters, messages): P = self.named(parameters); pro.work("geology", dict(name=P["model"].valueAsText, source=key(pro.lists()["geology"], P["source"].valueAsText), soil_depth_m=P["soil_depth_m"].value, rows=[[r[0], *r[2:]] for r in rows_of(P["rows"])], again=bool(P["again"].value)), messages, drop=("Geologic units",))

class Weather(Tool):
    label = "5. Dates and weather"; category = SETUP
    description = "Reads the weather. The rain sources are compared with nearby gauges, and the best match is used unless you choose one."
    BEST = "The best match with the gauges"; RAIN = (("prism", "PRISM"), ("aorc", "AORC, hourly"), ("daymet", "Daymet"), ("gridmet", "gridMET"))
    def getParameterInfo(self):
        y = datetime.date.today().year - 1; E = [(e[0], f"{e[1]}: {e[2]}") for e in pro.lists()["eto"]]
        return [self.model(), par("start", "First day", "GPDate", value=datetime.datetime(y, 1, 1)), low(par("days", "Duration, days (empty: give the last day)", "GPLong", value=366 if y % 4 == 0 else 365), 1, 20000), par("end", "Last day", "GPDate"), par("rain", "Rain", need=True, value=self.BEST, pick=[self.BEST] + names(self.RAIN)), par("eto", "Reference evapotranspiration", need=True, value=E[0][1], pick=names(E)), low(par("spinup_days", "Warm-up on the average weather of the year before, days", "GPLong", True, 1000), 0, 20000), par("compare_only", "Only compare the rain sources, and save nothing", "GPBoolean", value=False), par("own", "Or use my own file: a CSV with date, rain_mm, eto_mm", "DEFile")]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P); c = (s or {}).get("climate")
        if s: P["spinup_days"].value = s.get("spinup_days", 1000)
        if c: a, b = (datetime.datetime.fromisoformat(str(c[k])[:10]) for k in ("start", "end")); P["start"].value = a; P["days"].value = (b - a).days + 1; P["rain"].value = title(self.RAIN, c.get("key")) or self.BEST
        P["end"].enabled = P["days"].value is None
        for k in ("start", "days", "rain", "eto", "compare_only"): P[k].enabled = not P["own"].valueAsText
    def updateMessages(self, parameters):
        P = self.named(parameters)
        if not P["own"].valueAsText and P["days"].value is None and P["end"].value is None: P["end"].setErrorMessage("Give the duration or the last day.")
    def execute(self, parameters, messages):
        P = self.named(parameters); a = P["start"].value
        if P["own"].valueAsText: d = dict(own=P["own"].valueAsText)
        else:
            if a is None: raise arcpy.ExecuteError("Give the first day.")
            b = a + datetime.timedelta(int(P["days"].value) - 1) if P["days"].value is not None else P["end"].value
            if b < a: raise arcpy.ExecuteError("The last day is before the first.")
            E = [(e[0], f"{e[1]}: {e[2]}") for e in pro.lists()["eto"]]; d = dict(start=a.strftime("%Y-%m-%d"), end=b.strftime("%Y-%m-%d"), rain=key(self.RAIN, P["rain"].valueAsText), eto=key(E, P["eto"].valueAsText), compare_only=bool(P["compare_only"].value))
        pro.work("weather", dict(d, name=P["model"].valueAsText, spinup_days=P["spinup_days"].value), messages)

class Vegetation(Tool):
    label = "6. Vegetation and rooting depth"; category = SETUP
    description = "Reads the land cover, with rooting depths, crop factors, roughness and the rain that leaves hold. Run it once to read them; the table then holds the numbers. Change any of them, and run it again."
    COL = ("root_depth_m", "plant_cover", "crop_factor", "winter_share", "manning_n", "canopy_mm", "canopy_winter")
    def getParameterInfo(self): C = pro.lists()["landcover"]; return [self.model(), par("source", "Land cover", need=True, value=C[0][1], pick=names(C)), par("rows", "Kinds of land cover", "GPValueTable", columns=[["GPString", "Land cover", "ReadOnly"], ["GPDouble", "Area, %", "ReadOnly"]] + [["GPDouble", t] for t in ("Roots, m", "Plant cover, 0-1", "Crop factor", "Winter share, 0-1", "Manning n", "Leaves hold, mm", "Share in winter")]), par("limit", "Roots stop at the shallowest restrictive layer of the soil survey (SSURGO)", "GPBoolean", value=True), par("roots_to_water", "Roots stop at the starting water table", "GPBoolean", value=False), par("again", "Read the land cover again, and drop your changes", "GPBoolean", value=False)]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P); v = (s or {}).get("vegetation")
        if s: P["roots_to_water"].value = bool(s.get("roots_to_water")); P["rows"].values = [[r["name"], r["share_percent"]] + [r.get(k) for k in self.COL] for r in v["rows"]] if v and v.get("rows") else None
        if v: P["source"].value = title(pro.lists()["landcover"], v["source"]); P["limit"].value = bool(v.get("root_limit"))
    def execute(self, parameters, messages): P = self.named(parameters); pro.work("vegetation", dict(name=P["model"].valueAsText, source=key(pro.lists()["landcover"], P["source"].valueAsText), rows=[[r[0], *r[2:]] for r in rows_of(P["rows"])], limit=bool(P["limit"].value), roots_to_water=bool(P["roots_to_water"].value), again=bool(P["again"].value)), messages, drop=("Land cover",))

class Quality(Tool):
    label = "7. Water quality (optional)"; category = SETUP
    description = "Dissolved oxygen, nitrate, chloride and BOD move with the water through the soil, the groundwater and the streams, and react there. The numbers are starting values, not measurements: calibrate them with samples in step 9."
    IN = (("rain", "Rain"), ("start", "Groundwater at the start"), ("irrigation", "Irrigation"), ("effluent", "Treatment plants"))
    def getParameterInfo(self): return [self.model(), par("on", "Calculate the water quality", "GPBoolean", value=True), par("constituents", "Constituents", many=True, pick=names(CON), value=names(CON)), par("conc", "What comes in, mg/L (oxygen of -1: saturated)", "GPValueTable", columns=[["GPString", "Water", "ReadOnly"]] + [["GPDouble", t] for t in ("Oxygen", "Nitrate-N", "Chloride", "BOD")]), par("loads", "What the land adds, kg/ha a year", "GPValueTable", columns=[["GPString", "Land cover", "ReadOnly"]] + [["GPDouble", t] for t in ("Nitrogen", "Chloride", "BOD")]), par("rates", "Rates at 20 degrees C", "GPValueTable", columns=[["GPString", "Rate", "ReadOnly"], ["GPDouble", "Value"]], group="Rates"), par("portal", "Read samples from the Water Quality Portal (USGS, EPA and the states)", "GPBoolean", value=True), par("own", "My own samples: a CSV with date, station, lat, lon, constituent, mg_l", "DEFile")]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P); q = (s or {}).get("quality"); k = ("do", "no3", "cl", "bod")
        if q: P["constituents"].values = [t for c, t in CON if c in q["constituents"]]; P["conc"].values = [[t] + [q[a][c] for c in k] for a, t in self.IN]; P["loads"].values = [[r["name"], r["n_kg_ha_a"], r["cl_kg_ha_a"], r["bod_kg_ha_a"]] for r in q["loads"]]; P["rates"].values = [[t, q["rates"][a]] for a, t in RATES.items()]; P["portal"].value = q["portal"]; P["own"].value = q.get("own_file")
        for n in ("constituents", "conc", "loads", "rates", "portal", "own"): P[n].enabled = bool(P["on"].value)
    def execute(self, parameters, messages):
        P = self.named(parameters); back = {t: a for a, t in RATES.items()}; C = {r[0]: r[1:] for r in rows_of(P["conc"])}; d = dict(name=P["model"].valueAsText, on=bool(P["on"].value))
        if d["on"]:
            if set(C) != set(names(self.IN)): raise arcpy.ExecuteError("Choose the model again: the table of concentrations is not complete.")
            d.update(constituents=[key(CON, t) for t in (P["constituents"].values or [])], loads=rows_of(P["loads"]), rates={back[r[0]]: r[1] for r in rows_of(P["rates"])}, portal=bool(P["portal"].value), own=P["own"].valueAsText or "", **{a: [float(x or 0) for x in C[t]] for a, t in self.IN})
        pro.work("quality", d, messages)

class Model(Tool):
    label = "8. Model and run"; category = SETUP
    description = "The grid follows the land surface. Smaller cells take more time: start coarse, then refine. Tick Run the model to run it now; its figures and maps follow."
    def getParameterInfo(self):
        a = par("points", "Hydrographs at the outlet, and at these points on the streams: click on the map", "GPFeatureRecordSetLayer"); a.filter.list = ["Point"]; a.value = pro.template("point"); W, S = "Water and land surface", "Shape of the streams"
        return [self.model(), par("new_name", "Name of the model"), par("grid", "Grid", need=True, value=GRIDS[0][1], pick=names(GRIDS)), low(par("near", "Voronoi cells along streams, m", "GPDouble", True, 30.), 1, 5000), low(par("far", "Voronoi cells far from streams, m", "GPDouble", True, 80.), 1, 10000), low(par("cell", "Square cells, m", "GPDouble", True, 80.), 1, 10000), par("layers", "Layer thicknesses from the top, m", need=True, value="0.1, 0.2, 0.3, 0.4, 0.5, 1, 1.5, 2, 4, 5"), low(par("processes", "Processes", "GPLong", True, pro.lists().get("cores", 4)), 1, 64), low(par("output_days", "Save the fields every, days", "GPLong", True, 30), 1, 10000), low(par("water_table_m", "Depth to water before the warm-up, m", "GPDouble", True, 1.5), 0, 200), low(par("kz_ratio", "Kz/Kx of the soil", "GPDouble", True, .5), .001, 10),
                par("overland", "Water runs over the land and in streams", "GPBoolean", value=True, group=W), low(par("manning_stream", "Manning n of the streams", "GPDouble", True, .045, group=W), .01, .3), low(par("fill_m", "Fill hollows up to this deep, m", "GPDouble", True, .5, group=W), 0, 20), par("snow", "Snow, by the daily temperature", "GPBoolean", value=True, group=W), par("culverts", "Culverts where roads cross streams", "GPBoolean", value=True, group=W), par("water_use", "Irrigation, wastewater and discharges, from the state, the USGS and the EPA", "GPBoolean", value=True, group=W), par("usgs_gauge", "Compare with the USGS stream gauges in the watershed", "GPBoolean", value=True, group=W),
                par("trapezoid", "Trapezoids (off: wide rectangles, as before version 1.6)", "GPBoolean", value=True, group=S), low(par("side", "Side slope where none is known", "GPDouble", True, 2., group=S), 0, 10), par("usgs_channels", "Use channels measured at USGS stations in the watershed", "GPBoolean", value=True, group=S), par("sections", "My own surveyed or reported sections: a CSV", "DEFile", group=S), a, par("keep_points", "Keep the points that the model has already", "GPBoolean", value=True), par("run", "Run the model now", "GPBoolean", value=True), par("out", "Model", out=True)]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P)
        if s and s.get("suggest"):
            c = s.get("channels") or dict(side=None, usgs=True); P["new_name"].value = s["suggest"]; P["grid"].value = title(GRIDS, s["grid"]); P["near"].value, P["far"].value, P["cell"].value = float(s["near"]), float(s["far"]), float(s.get("cell_m") or s["far"]); P["layers"].value = ", ".join(f"{x:g}" for x in s["layers"])
            for k in ("water_table_m", "kz_ratio", "overland", "manning_stream", "fill_m", "snow", "culverts", "water_use", "usgs_gauge", "output_days"): P[k].value = s[k]
            P["trapezoid"].value = c["side"] is not None; P["side"].value = 2. if c["side"] is None else float(c["side"]); P["usgs_channels"].value = bool(c.get("usgs")); P["sections"].value = c.get("file")
        v = key(GRIDS, P["grid"].valueAsText) == "voronoi"; P["near"].enabled = P["far"].enabled = v; P["cell"].enabled = not v; on = bool(P["overland"].value)
        for k in ("manning_stream", "fill_m", "snow", "culverts", "water_use", "usgs_gauge", "trapezoid", "points"): P[k].enabled = on
        for k in ("side", "usgs_channels", "sections"): P[k].enabled = on and bool(P["trapezoid"].value)
    def updateMessages(self, parameters):
        P = self.named(parameters); s = pro.known(P["model"].valueAsText) if P["model"].valueAsText else {}
        try: T = [float(x) for x in P["layers"].valueAsText.replace(";", ",").split(",") if x.strip()]; assert min(T) > 0
        except (ValueError, AssertionError, AttributeError): return P["layers"].setErrorMessage("The layer thicknesses must be numbers above 0, with commas between them.")
        if not s.get("area_km2") or None in (P["near"].value, P["far"].value, P["cell"].value): return
        a = s["area_km2"] * 1e6; near, far = P["near"].value, max(P["near"].value, P["far"].value); band = min(a, s["streams_m"] * 2 * near); n = band / near ** 2 + (a - band) / (.75 * far) ** 2 if P["grid"].valueAsText == GRIDS[0][1] else a / P["cell"].value ** 2; k = P["near"] if P["near"].enabled else P["cell"]
        if n * len(T) > 5e5: k.setWarningMessage(f"About {n:,.0f} columns and {n * len(T):,.0f} cells: a large model. Expect hours for a year of days.")
        if s["layers"] and len(s["layers"]) > 10 and s.get("relief_m", 0) > 100: P["layers"].setWarningMessage(f"The land rises {s['relief_m']:.0f} m, where the water table is often deep, so the layers go down to {sum(T):g} m. About {n:,.0f} columns and {n * len(T):,.0f} cells.")
    def execute(self, parameters, messages):
        P = self.named(parameters); n = P["model"].valueAsText; s = pro.known(n); d = {k: P[k].value for k in ("near", "far", "cell", "processes", "output_days", "water_table_m", "kz_ratio", "manning_stream", "fill_m", "side")}; d.update({k: bool(P[k].value) for k in ("overland", "snow", "culverts", "water_use", "usgs_gauge", "trapezoid", "usgs_channels", "run")})
        old = (s.get("hydro_points") or []) if P["keep_points"].value else []; r = pro.work("model", dict(d, name=n, new_name=P["new_name"].valueAsText or "", grid=key(GRIDS, P["grid"].valueAsText), layers=P["layers"].valueAsText, sections=P["sections"].valueAsText, points=old + pro.points(P["points"].value, len(old))), messages, drop=True); P["out"].value = r["name"]

class Calibrate(Tool):
    label = "9. Calibration and uncertainty"; category = SETUP
    description = "Runs the finished model many times beside each other, with other factors, and keeps those that follow the measured streamflow, the water quality samples or both best. Fit the flow first, run the model again (step 8), and then fit the quality. Use a coarse grid. Cancel ends it at once."
    def getParameterInfo(self): y = datetime.date.today().year - 1; Y = lambda n, t, need=True: low(par(n, t, "GPLong", need), 1980, 2100); return [self.model(True), par("do", "What to do", need=True, value="Calibrate", pick=["Calibrate", "Uncertainty"]), par("what", "Fit to", pick=names(FIT)), Y("fit0", "Fit to the years from"), Y("fit1", "to"), Y("chk0", "Check on the years from", False), Y("chk1", "to (check)", False), low(par("rounds", "Rounds of the search", "GPLong", True, 3), 1, 6), low(par("draws", "Draws for the uncertainty", "GPLong", True, 32), 8, 500), low(par("at_once", "Runs at the same time", "GPLong", True, max(1, (os.cpu_count() or 2) - 2)), 1, 64)]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P); c = (s or {}).get("climate")
        if s: on = [t for k, t in FIT if dict(flow=s.get("flow"), quality=s.get("samples"), both=s.get("flow") and s.get("samples"))[k]]; P["what"].filter.list = on; P["what"].value = on[0] if on else None
        if c: a, b = int(c["start"][:4]), int(c["end"][:4]); cut = max(a, b - 1) if b > a else b; P["fit0"].value, P["fit1"].value, P["chk0"].value, P["chk1"].value = min(a + 1, cut), cut, b, b
        u = P["do"].valueAsText == "Uncertainty"; P["draws"].enabled = u; P["rounds"].enabled = P["what"].enabled = not u
    def execute(self, parameters, messages): P = self.named(parameters); c = (P["chk0"].value, P["chk1"].value); pro.work("calibrate", dict(name=P["model"].valueAsText, uncertainty=P["do"].valueAsText == "Uncertainty", what=key(FIT, P["what"].valueAsText), fit=[P["fit0"].value, P["fit1"].value], check=None if None in c else c, rounds=P["rounds"].value, draws=P["draws"].value, at_once=P["at_once"].value), messages)

class Advice(Tool):
    label = "9b. New data for the calibration"; category = SETUP
    description = "Says which new measurements would improve the calibration most: where, what to measure, and by which test. The model runs with each uncertain input a step up and a step down. From how much each place responds comes how much a measurement there would tell. Each line of the list adds to those above it. Calibrate as far as the present data allow first."
    def getParameterInfo(self): L = pro.lists(); G, M = L["goals"], L["measures"]; return [self.model(True), par("goal", "Make more certain", need=True, value=G[0][1], pick=names(G)), par("kinds", "Possible measurements (empty: all)", pick=names(M), many=True), low(par("n", "Number of recommendations", "GPLong", True, 10), 1, 50), low(par("zones", "Parts of the watershed with their own soil error", "GPLong", True, 3), 1, 8), low(par("days", "Days of the run to use, at most", "GPLong", True, 730), 30, 20000), par("both", "Two runs for each input, up and down (better, twice the time)", "GPBoolean", value=True), low(par("at_once", "Runs at the same time", "GPLong", True, max(1, (os.cpu_count() or 2) - 2)), 1, 64)]
    def execute(self, parameters, messages): P = self.named(parameters); L = pro.lists(); pro.work("advice", dict(name=P["model"].valueAsText, goal=key(L["goals"], P["goal"].valueAsText), kinds=[key(L["measures"], str(t)) for t in P["kinds"].values or []], n=P["n"].value, zones=P["zones"].value, days=P["days"].value, both=bool(P["both"].value), at_once=P["at_once"].value), messages)

# ------------------------------------------------------------------ finished runs
class Run(Tool):
    category = RESULTS
    def run(self): return [par("run", "Finished run", pick=pro.models(True)), par("folder", "Or the folder of a run", "DEFolder")]
    @staticmethod
    def place(P):
        if P["folder"].valueAsText: return dict(folder=P["folder"].valueAsText)
        if P["run"].valueAsText: return dict(name=P["run"].valueAsText)
        raise arcpy.ExecuteError("Choose a run or its folder.")
class Show(Run):
    label = "Open a finished run"
    description = "Puts the maps of a run in the map. The model does not run again. Maps through time follow the time slider."
    def getParameterInfo(self): return self.run() + [par("time", "Maps that change with time", "GPBoolean", value=True), par("last", "Maps of the last output", "GPBoolean", value=True), par("names", "Look up the names of the streams at the USGS, and keep them in the run", "GPBoolean", value=False), par("again", "Make the maps again from the output of the model", "GPBoolean", value=False), par("start", "First day, only for a run that does not say it", "GPDate"), par("crs", "Coordinate system, only for a run that does not say it", "GPCoordinateSystem"), par("scene", "Also open a 3D view", "GPBoolean", value=False)]
    def execute(self, parameters, messages):
        P = self.named(parameters); d = P["start"].value; c = P["crs"].value; r = pro.work("show", dict(self.place(P), time=bool(P["time"].value), last=bool(P["last"].value), names=bool(P["names"].value), again=bool(P["again"].value), start=d and d.strftime("%Y-%m-%d"), crs=pro.wkt(c)), messages)
        if P["scene"].value: pro.scene(r, False, messages)
class Contours(Run):
    label = "Contour lines on a map"
    description = "Draws labelled contour lines on an input or output map of a run, or on any raster layer. Each fifth line is heavier. The lines are saved with the run, and a picture of the map with its contours too. Lines for each time follow the time slider."
    def getParameterInfo(self): S = pro.lists()["smooth"]; return self.run() + [par("map", "Map of the run", pick=[]), par("layer", "Or any raster layer", "GPRasterLayer"), par("which", "Time, for a map that changes", value="The last output", pick=["The last output", "One day", "Each time"]), par("day", "The day", "GPDate"), low(par("step", "Interval (empty: a round number that gives about 10 lines)", "GPDouble"), 1e-9, 1e9), par("base", "Counted from", "GPDouble", value=0.), par("soft", "Smoothing", need=True, value=S[1][1], pick=names(S)), par("save", "Also save a picture of the map with the contours", "GPBoolean", value=True)]
    def updateParameters(self, parameters):
        P = self.named(parameters)
        if any(P[k].altered and not P[k].hasBeenValidated for k in ("run", "folder")):
            try: d = Path(self.place(P).get("folder") or pro.runs() / P["run"].valueAsText); P["map"].filter.list = [t for f, t in pro.lists()["maps"].items() if (d / "maps" / f).exists()]
            except arcpy.ExecuteError: pass
        P["which"].enabled = bool(P["map"].valueAsText) and P["map"].valueAsText.startswith(("Input:", "Output:")); P["day"].enabled = P["which"].enabled and P["which"].valueAsText == "One day"
    def updateMessages(self, parameters):
        P = self.named(parameters)
        if (P["run"].valueAsText or P["folder"].valueAsText) and not P["map"].filter.list and not P["layer"].valueAsText: P["map"].setErrorMessage("This run has no maps yet. First use the tool Open a finished run.")
    def execute(self, parameters, messages):
        P = self.named(parameters); d = dict(step=P["step"].value, base=P["base"].value or 0., soft=key(pro.lists()["smooth"], P["soft"].valueAsText), save=bool(P["save"].value))
        if P["layer"].valueAsText: f, t, o = pro.raster(P["layer"].value); d.update(raster=f, title=t, out=o)
        elif P["map"].valueAsText: w = P["which"].valueAsText if P["which"].enabled else ""; d.update(self.place(P), map=P["map"].valueAsText, all_times=w == "Each time", day=P["day"].value.strftime("%Y-%m-%d") if w == "One day" and P["day"].value else None)
        else: raise arcpy.ExecuteError("Choose a map of a run, or a raster layer.")
        pro.work("contours", d, messages)
class Slices(Run):
    label = "Move slices through a run"
    description = "Opens a window with a map and three cutting lines that you drag: west-east, south-north, and a line A-B in any direction. The slices follow the mouse. Buttons choose the variable: moisture, heads, velocities and the water quality of the run."
    def getParameterInfo(self): return self.run()
    def execute(self, parameters, messages): pro.slices(self.place(self.named(parameters)), messages)
class Scene(Run):
    label = "3D or globe view of a run"
    description = "The maps of a run on the land surface, in a local scene, or on the globe. Heights are drawn larger where the land is flat."
    def getParameterInfo(self): return self.run() + [par("kind", "View", need=True, value="3D view (local scene)", pick=["3D view (local scene)", "Globe view (global scene)"])]
    def execute(self, parameters, messages): P = self.named(parameters); r = pro.work("show", dict(self.place(P), time=True, last=True), messages, add=False); pro.scene(r, P["kind"].valueAsText.startswith("Globe"), messages)
class Hydrographs(Run):
    label = "Hydrographs of a run"
    description = "Daily mean flow at the outlet, and at the gauges and points of this run: a table, statistics and a figure."
    def getParameterInfo(self): return self.run() + [par("log", "Logarithmic axis for the flow", "GPBoolean", value=True)]
    def execute(self, parameters, messages): P = self.named(parameters); pro.work("hydrographs", dict(self.place(P), log=bool(P["log"].value)), messages)
class Places(Run):
    label = "Hydrographs at more places"
    description = "Flow at a place is counted while the model runs, so new places need a new run. It is a copy of this one, in a folder of its own."
    def getParameterInfo(self): a = par("points", "Points on the streams: click on the map", "GPFeatureRecordSetLayer", need=True); a.filter.list = ["Point"]; a.value = pro.template("point"); return self.run() + [a]
    def execute(self, parameters, messages):
        P = self.named(parameters); q = pro.points(P["points"].value)
        if not q: raise arcpy.ExecuteError("Click at least one point.")
        pro.work("places", dict(self.place(P), points=q), messages)

# ------------------------------------------------------------------ scenarios
class Area(Tool):
    label = "10a. Land area of a scenario"; category = LAND
    description = "Gives one area of the watershed a crop, irrigation, fertilizer and harvests. Run it once for each area. The same name changes an area that is there. Then run the scenario with 10b."
    NEW = ""
    def getParameterInfo(self):
        L = pro.lists(); I = L["irrigation"]; a = par("fields", "Fields: draw polygons on the map, or choose a polygon layer", "GPFeatureRecordSetLayer"); a.filter.list = ["Polygon"]; a.value = pro.template("polygon"); C, W, F = "Crop", "Irrigation", "Fertilizer and harvest"; w = {**dict(do=-1., no3=0., cl=0., bod=0.), **I.get("water", {})}
        return [self.model(True), par("area", "Name of the area", need=True, value="Area 1"), par("remove", "Remove this area", "GPBoolean", value=False), par("classes", "Kinds of land cover", many=True, pick=[]), a, par("keep_place", "Keep the fields that this area has already", "GPBoolean", value=True),
                par("crop", "Crop (empty: as the land is now)", pick=[f"{c['description']} ({c['name']})" for c in L["crops"]], group=C), par("plant", "Planted (month-day)", group=C), par("reap", "Harvested (month-day)", group=C), low(par("root", "Depth of the roots, m", "GPDouble", group=C), .05, 59), low(par("lai", "Leaf area index, full growth", "GPDouble", group=C), .1, 12), low(par("kcb", "Demand at full growth / reference", "GPDouble", group=C), .05, 1.99),
                par("irrigate", "Irrigate this area", "GPBoolean", value=False, group=W), par("basis", "Method", value=title(BASIS, I["basis"]) or BASIS[0][1], pick=names(BASIS), group=W), par("unit", "Unit", value=I["unit"], pick=L["units"], group=W), low(par("amount", "Amount", "GPDouble", value=float(I["amount"]), group=W), 0, 100000), par("first", "From (month-day)", value=I["first"], group=W), par("last", "To (month-day)", value=I["last"], group=W), par("months", "Amount of each month", "GPValueTable", columns=[["GPString", "Month", "ReadOnly"], ["GPDouble", "Amount"]], group=W), par("file", "Or a CSV with date and amount, day by day", "DEFile", group=W), par("source", "Water from", value=title(WATER, I["source"]) or WATER[0][1], pick=names(WATER), group=W), par("water", "Water quality of it, mg/L (oxygen of -1: saturated)", "GPValueTable", columns=[["GPDouble", t] for t in ("Oxygen", "Nitrate-N", "Chloride", "BOD")], group=W), par("replace", "In place of the irrigation that the run has here", "GPBoolean", value=bool(I.get("replace", True)), group=W),
                par("fertilizer", "Fertilizer. Dates: 04-20 is every year, 2025-04-20 only once", "GPValueTable", columns=[["GPString", "Date"]] + [["GPDouble", t] for t in ("Nitrogen, kg/ha", "Chloride, kg/ha", "BOD, kg/ha", "Released over, days", "Depth, m")], group=F), par("harvest", "Harvest", "GPValueTable", columns=[["GPString", "Date"]] + [["GPDouble", t] for t in ("Taken away, 0-1", "Left as residue, 0-1", "Plants left, 0-1", "Grown back in, days")], group=F)]
    FERT = ("date", "n_kg_ha", "cl_kg_ha", "bod_kg_ha", "days", "depth_m"); CUT = ("date", "take", "residue", "cover_after", "regrow_days")
    @staticmethod
    def crop(text): return next((c for c in pro.lists()["crops"] if f"{c['description']} ({c['name']})" == text), None)
    def updateParameters(self, parameters):
        P = self.named(parameters); L = pro.lists(); s = pro.known(P["model"].valueAsText) if P["model"].valueAsText else {}
        if P["months"].values is None or not P["months"].values: P["months"].values = [[m, float(x)] for m, x in zip(MONTHS, L["irrigation"]["months"])]
        if not P["water"].values: w = {**dict(do=-1., no3=0., cl=0., bod=0.), **L["irrigation"].get("water", {})}; P["water"].values = [[float(w[k]) for k in ("do", "no3", "cl", "bod")]]
        if P["model"].altered and not P["model"].hasBeenValidated: P["classes"].filter.list = [f"{c['code']} {c['name']} ({c['percent']} %)" for c in s.get("classes", [])]
        if (P["model"].altered and not P["model"].hasBeenValidated) or (P["area"].altered and not P["area"].hasBeenValidated):
            a = next((x for x in ((s.get("management") or {}).get("areas") or []) if x["name"] == P["area"].valueAsText), None)
            if a:
                P["classes"].values = [t for t in P["classes"].filter.list if int(t.split()[0]) in a["classes"]] or None; q = a.get("crop"); q = dict(name=q) if isinstance(q, str) else q or {}; c = next((x for x in L["crops"] if x["name"] == q.get("name")), None); P["crop"].value = f"{c['description']} ({c['name']})" if c else None
                if c: self.numbers(P, {**c, "kcb": c["peak"], **{k: v for k, v in q.items() if v is not None}})
                i = a.get("irrigation"); P["irrigate"].value = bool(i)
                if i: P["basis"].value, P["unit"].value, P["amount"].value, P["first"].value, P["last"].value, P["file"].value, P["source"].value, P["replace"].value = title(BASIS, i["basis"]), i["unit"], float(i["amount"]), i["first"], i["last"], i.get("file"), title(WATER, i["source"]), bool(i["replace"]); P["months"].values = [[m, float(x)] for m, x in zip(MONTHS, i["months"])]; P["water"].values = [[float(i["water"][k]) for k in ("do", "no3", "cl", "bod")]]
                P["fertilizer"].values = [[f[k] for k in self.FERT] for f in a.get("fertilizer") or []] or None; P["harvest"].values = [[f[k] for k in self.CUT] for f in a.get("harvest") or []] or None
        elif P["crop"].altered and not P["crop"].hasBeenValidated:
            c = self.crop(P["crop"].valueAsText); self.numbers(P, {**c, "kcb": c["peak"]} if c else None)
        c = self.crop(P["crop"].valueAsText); year = c is not None and c["type"] != "perennial"; P["plant"].enabled = P["reap"].enabled = year
        for k in ("root", "lai", "kcb"): P[k].enabled = c is not None
        on, b = bool(P["irrigate"].value), key(BASIS, P["basis"].valueAsText); t = b == "daily" and bool(P["file"].valueAsText)
        for k in ("basis", "unit", "source", "water", "replace"): P[k].enabled = on
        for k in ("amount", "first", "last"): P[k].enabled = on and b != "monthly" and not t
        P["months"].enabled = on and b == "monthly"; P["file"].enabled = on and b == "daily"
    @staticmethod
    def numbers(P, c):
        for k, n in (("plant", "plant"), ("reap", "harvest"), ("root", "root_depth_m"), ("lai", "lai"), ("kcb", "kcb")): P[k].value = (c.get(n) or None) if c else None
    def updateMessages(self, parameters):
        P = self.named(parameters); s = pro.known(P["model"].valueAsText) if P["model"].valueAsText else {}
        if s.get("manage_why"): P["model"].setErrorMessage(f"Not possible yet for {s['name']}: {s['manage_why']}")
        elif s.get("warnings"): P["model"].setWarningMessage(" ".join(s["warnings"]))
    def execute(self, parameters, messages):
        P = self.named(parameters); n = P["model"].valueAsText; c = self.crop(P["crop"].valueAsText); d = dict(name=n, area=P["area"].valueAsText, remove=bool(P["remove"].value), classes=[int(t.split()[0]) for t in P["classes"].values or []], keep_place=bool(P["keep_place"].value))
        if not d["remove"]:
            d["layer"] = pro.polygons(P["fields"].value, n, d["area"])
            if c:
                q = dict(name=c["name"]); [q.update({k: round(float(P[a].value), 4)}) for a, k, x in (("root", "root_depth_m", c["root_depth_m"]), ("lai", "lai", c["lai"]), ("kcb", "kcb", c["peak"])) if P[a].value is not None and abs(P[a].value - x) > 6e-3]
                if c["type"] != "perennial": [q.update({k: P[a].valueAsText.strip()}) for a, k in (("plant", "plant"), ("reap", "harvest")) if P[a].valueAsText and P[a].valueAsText.strip() != c[k]]
                d["crop"] = q
            if P["irrigate"].value: w = rows_of(P["water"])[0]; b = key(BASIS, P["basis"].valueAsText); d["irrigation"] = dict(basis=b, unit=P["unit"].valueAsText, amount=number(P["amount"], 0.), months=[float(r[1] or 0) for r in rows_of(P["months"])], file=P["file"].valueAsText if b == "daily" else None, first=P["first"].valueAsText or "", last=P["last"].valueAsText or "", source=key(WATER, P["source"].valueAsText), replace=bool(P["replace"].value), water={k: float(x or 0) for k, x in zip(("do", "no3", "cl", "bod"), w)})
            d["fertilizer"], d["harvest"] = [[{k: x for k, x in zip(K, r) if x is not None} for r in rows_of(P[t])] for t, K in (("fertilizer", self.FERT), ("harvest", self.CUT))]
        pro.work("area", d, messages)

class Scenario(Tool):
    label = "10b. Run a scenario of weather and land"; category = LAND
    description = "Runs other weather, the land areas of 10a, or both, beside the finished model, which itself stays as it is."
    def getParameterInfo(self):
        w = pro.lists()["wet_year"]; G = "Wet year"; C = "Changed weather"
        return [self.model(True), par("scenario", "Name of the scenario", need=True, value="scenario_1"), par("land", "Use the land areas of 10a", "GPBoolean", value=True), par("way", "Weather", need=True, value=WAYS[0][1], pick=names(WAYS)), low(par("percent", "At least as wet as this % of the years", "GPDouble", value=float(w["percent"]), group=G), 1, 100), low(par("years", "From the last ... years", "GPLong", value=int(w["years"]), group=G), 30, 45), low(par("steady_days", "Length of each month's period, days", "GPLong", value=int(w["steady_days"]), group=G), 30, 100000),
                par("change", "Changes by month", "GPValueTable", columns=[["GPString", "Month", "ReadOnly"], ["GPDouble", "Rain, % of now"], ["GPDouble", "Warmer by, degrees C"]], group=C), low(par("et", "Own evaporative demand, % of now (empty: it follows the temperature)", "GPDouble", group=C), 1, 1000), par("warmup", "The warm-up gets the changes too, for a climate that has lasted", "GPBoolean", value=False, group=C), par("look", "Only show this weather, and run nothing", "GPBoolean", value=False)]
    def updateParameters(self, parameters):
        P = self.named(parameters); s = self.filled(P)
        if not P["change"].values: P["change"].values = [[m, 100., 0.] for m in MONTHS]
        q = ((s or {}).get("management") or {}) if s else {}
        if q:
            P["scenario"].value = q.get("name") or "scenario_1"; w = q.get("weather") or {}; y = w.get("wet_year"); P["way"].value = title(WAYS, y["data"] if y else "change" if w else "run"); two = lambda x, one: [float(x)] * 12 if isinstance(x, (int, float)) else x or [one] * 12
            if y: P["percent"].value, P["years"].value, P["steady_days"].value = float(y["percent"]), int(y["years"]), int(y["steady_days"])
            elif w: P["change"].values = [[m, 100 * a, b] for m, a, b in zip(MONTHS, two(w.get("rain"), 1.), two(w.get("warmer_c"), 0.))]; P["et"].value = 100 * float(w["et"]) if isinstance(w.get("et"), (int, float)) else None; P["warmup"].value = bool(w.get("warmup"))
        k = key(WAYS, P["way"].valueAsText); P["percent"].enabled = P["years"].enabled = k in ("daily", "monthly"); P["steady_days"].enabled = k == "monthly"; P["change"].enabled = P["et"].enabled = P["warmup"].enabled = k == "change"; P["look"].enabled = k != "run"
    updateMessages = Area.updateMessages
    def execute(self, parameters, messages):
        P = self.named(parameters); k = key(WAYS, P["way"].valueAsText); w = None
        if k in ("daily", "monthly"): w = dict(wet_year=dict(percent=P["percent"].value, years=int(P["years"].value), data=k, steady_days=float(P["steady_days"].value)))
        elif k == "change": R = rows_of(P["change"]); one = lambda a: a[0] if len(set(a)) == 1 else a; w = dict(rain=one([round(float(r[1]) / 100, 6) for r in R]), warmer_c=one([float(r[2] or 0) for r in R]), et=None if P["et"].value is None else round(P["et"].value / 100, 6), warmup=bool(P["warmup"].value))
        pro.work("scenario", dict(name=P["model"].valueAsText, scenario=P["scenario"].valueAsText, land=bool(P["land"].value), weather=w, look=bool(P["look"].value) and k != "run"), messages)
class Compare(Tool):
    label = "10c. Compare the scenarios"; category = LAND; description = "A table and a figure of all scenarios of a run beside the run itself."
    def getParameterInfo(self): return [self.model(True)]
    def execute(self, parameters, messages): pro.work("compare", dict(name=parameters[0].valueAsText), messages)

# ------------------------------------------------------------------ program
class Program(Tool):
    label = "Install or update VS3DT"; category = PROGRAM
    description = "The first step after the toolbox is added. Copies the program to a folder of yours, which also holds the models, and checks it. An update never touches a model. A folder of the QGIS plugin can be used too."
    def getParameterInfo(self): return [par("folder", "Your VS3DT folder, or the place where the folder VS3DT will be made", "DEFolder", need=True, value=pro.home() or os.path.expanduser("~")), par("compile", "Compile the program from its source, with gfortran", "GPBoolean", value=False)]
    def execute(self, parameters, messages): pro.install(pro.place_of(parameters[0].valueAsText), bool(parameters[1].value), messages)
class Refresh(Tool):
    label = "Continue a model"; category = SETUP
    description = "Reads a model whose data are loaded already, also one of the QGIS plugin, puts its watershed on the map, and fills in the other tools with its values."
    def getParameterInfo(self): return [self.model()]
    def execute(self, parameters, messages): pro.work("refresh", dict(name=parameters[0].valueAsText), messages)
