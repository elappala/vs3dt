"""Land management in a finished VS3DT model: irrigation, fertilizer and harvests on areas that you choose, as scenarios beside the model as it is.

A scenario is a list of areas. Each area is kinds of land cover, polygons, or both (the kinds inside the polygons):

    area = dict(name="Corn south of the road", classes=[82], polygons=[[(x, y), ...]], layer=None,
                irrigation=dict(basis="monthly", unit="mm", months=[0, 0, 0, 20, 40, 60, 70, 50, 20, 0, 0, 0], source="below", replace=True, water=dict(do=-1, no3=2, cl=15, bod=1)),
                fertilizer=[dict(date="04-20", n_kg_ha=100., cl_kg_ha=40., bod_kg_ha=0., days=10, depth_m=0.)],
                harvest=[dict(date="09-20", take=.6, residue=.3, cover_after=.2, regrow_days=45)])

The method of irrigation is your choice. unit = "mm" or "inches", and basis is one of
    "demand"     computed: what the crop asks of each week and the rain does not give, at most amount a week, from first to last
    "daily"      amount = depth on each day from first to last, every year; or file = a CSV with the columns date and amount, for each day by itself
    "monthly"    months = twelve depths, January to December, each spread evenly over the days of its month
    "annual"     amount = depth a year, spread evenly over the days from first to last

Dates are "mm-dd" for every year of the run, or "yyyy-mm-dd" for one. Nitrogen of fertilizer counts as nitrate: give the part that turns into nitrate, and the days over which it does.

    import vs3dt_manage as vm
    new = vm.run("runs/my_area", "corn_irrigated", [area]); vm.compare("runs/my_area", new)

The run itself is not changed: a scenario is a copy of it in runs/<name>/scenarios/<scenario>."""
import calendar, datetime as dt, json, os, re, shutil
from pathlib import Path
import numpy as np
import vs3dt_tools as v, vs3dt_sources as vs, vs3dt_quality as wq
from vs3dt_stop import check

EMPTY = dict(name="Area 1", classes=[], polygons=[], layer=None, irrigation=None, fertilizer=[], harvest=[])
RAIN_USED = .8                                             # demand: share of the rain that counts against what the crop asks (an assumption)
UNITS = dict(mm=.001, inches=.0254)
IRRIGATION = dict(basis="annual", unit="mm", amount=0., months=[0.] * 12, file=None, first="04-15", last="09-15", source="below", replace=True, water=dict(do=-1., no3=1., cl=10., bod=1.))
FERTILIZER = dict(date="04-20", n_kg_ha=100., cl_kg_ha=0., bod_kg_ha=0., days=10., depth_m=0.)
HARVEST = dict(date="09-20", take=.6, residue=.3, cover_after=.2, regrow_days=45.)

def ready(run):
    """None when scenarios can be made from this run, or why not."""
    run = Path(run)
    if not (run / "model.inp").exists(): return "it has not been built yet."
    if not (run / "columns.npz").exists() or not (run / "columns.json").exists(): return "it was made with an older version, or without a map of its columns. Run it once more."
    f = run / "model.lst"
    if not f.exists() or "NORMAL END" not in f.read_text(errors="replace")[-3000:]: return "it has not run to its end."
    if not (run / "model_streamflow.csv").exists(): return "water does not run over its land, so there is no place for irrigation in it."
    if json.loads((run / "columns.json").read_text(encoding="utf-8")).get("start") is None: return "it has no dates."
    return None
def warnings(run):
    """What to know before a scenario is made: things that weaken it but do not stop it."""
    run, out = Path(run), []; b = run / "calibration/best.json"; now = json.loads((run / "columns.json").read_text(encoding="utf-8")).get("calibration") or {}
    if b.exists():
        f = {k: q for k, q in json.loads(b.read_text(encoding="utf-8"))["factors"].items() if abs(q - 1) > 1e-6}
        if any(abs(f.get(k, 1.) - now.get(k, 1.)) > .01 * f.get(k, 1.) for k in set(f) | set(now)): out.append("The factors of the last calibration are not in this run yet. Run the model again to use them.")
    elif not now: out.append("This model is not calibrated, so read the results as differences, with care.")
    if not has_quality(run): out.append("This run has no water quality, so fertilizer cannot be used; irrigation and harvests can.")
    return out
def has_quality(run): return re.search(r"^&quality\b", (Path(run) / "model.inp").read_text(), re.M) is not None

class Base:
    """What a scenario needs from the finished run."""
    def __init__(self, run):
        self.run = d = Path(run).resolve(); why = ready(d)
        if why: raise ValueError(f"{d.name}: {why}")
        c = json.loads((d / "columns.json").read_text(encoding="utf-8")); z = np.load(d / "columns.npz"); self.x, self.y, self.area, self.inside, self.stream, self.codes, self.part = (z[k] for k in ("x", "y", "area", "inside", "stream", "codes", "part")); self.names = dict(zip(map(int, self.codes), c["classes"])); self.start, self.crs, self.n = vs.day(c["start"]), c["crs"], len(self.x); self.drains = z["drains"]
        self.text = (d / "model.inp").read_text(); g = lambda k: re.search(rf"^ *{k} *= *(.*)$", self.text, re.M); self.dz = np.array([float(q) for q in g("dz")[1].replace(",", " ").split()]); self.days = float(g("tmax")[1]); self.quality = has_quality(d)
        self.years = range(self.start.year, (self.start + dt.timedelta(self.days - 1)).year + 1); f = lambda n: np.fromfile(d / f"{n}.bin", "<f8") if (d / f"{n}.bin").exists() else np.ones(self.n)
        self.petf, self.pevf = f("pet_factor"), f("pev_factor"); wide = np.nan_to_num(f("channel_width")) if (d / "channel_width.bin").exists() else np.zeros(self.n)
        if re.search(r"^ *side_slope_file *=", self.text, re.M): wide = wide + 2 * f("side_slope") * f("bank_height")      # a trapezoid: its width at the banks
        self.channel = np.where(self.stream > 0, np.clip(wide / np.sqrt(self.area), 0, 1), 0.)        # share of a column that the stream itself covers
    def weather(self):
        """Daily rain and demand of the plants, m, from the periods of the input."""
        P = [np.array([float(q) for q in re.findall(rf"^ *{k} *= *(\S+)", self.text, re.M)]) for k in ("tper", "pet_now", "precip_now")]
        if len({len(p) for p in P}) != 1: raise ValueError("The periods of this run cannot be read")
        t = float((re.search(r"^ *tstart *= *(\S+)", self.text, re.M) or [0, "0"])[1]); e = t + np.r_[0, np.cumsum(P[0])]; day = np.arange(int(self.days) + 1); return [np.diff(np.interp(day, e, np.r_[0, np.cumsum(P[0] * p)])) for p in (P[2], P[1])]
    def dates(self, text):
        """Days after the start for a date, once for every year if it has no year."""
        t = str(text).strip()
        try: D = [vs.day(t)] if len(t) > 5 else [vs.day(f"{y}-{t}") for y in self.years]
        except ValueError:
            if t == "02-29": D = [vs.day(f"{y}-02-28") for y in self.years]
            else: raise ValueError(f"'{t}' is not a date. Write 04-20 for every year, or 2025-04-20 for one") from None
        return [q for q in ((d - self.start).days for d in D) if 0 <= q < self.days]
    def share(self, a):
        """What part of each column belongs to an area."""
        import shapely
        from shapely.geometry import Point, Polygon
        w = np.asarray(self.inside, float) * (1 - self.channel)        # the stream itself is not land
        if a.get("classes"):
            bad = [c for c in a["classes"] if int(c) not in self.names]
            if bad: raise ValueError(f"The land cover of this model has no class {bad[0]}")
            w = w * np.clip(sum(self.part[list(self.codes).index(int(c))] for c in a["classes"]), 0, 1)
        P = [Polygon(q) for q in a.get("polygons") or [] if len(q) > 2] + (polygons(a["layer"], self.crs) if a.get("layer") else [])
        if not P and not a.get("classes"): raise ValueError(f"{a['name']}: choose kinds of land cover, or a polygon")
        if P:
            u = shapely.make_valid(shapely.unary_union([p.buffer(0) for p in P])); m = shapely.contains_xy(u, self.x, self.y) * 1.
            if not (m * w).any():                          # a field smaller than the cells: its part of the nearest one
                c = u.representative_point(); k = int(np.argmin(np.where(w > 0, np.hypot(self.x - c.x, self.y - c.y), np.inf))); far = np.hypot(self.x[k] - c.x, self.y[k] - c.y)
                if far < 2 * np.sqrt(self.area[k]): m[k] = min(1., u.area / self.area[k])
            w = w * m
        if not (w * self.area).sum() > 0: raise ValueError(f"{a['name']}: no part of this area is inside the model")
        return w

def polygons(path, crs):
    """The polygons of a map file, in the coordinates of the model."""
    from shapely import wkb
    gdal = vs._gdal()[0]; osr = vs._gdal()[2]; f, _, o = str(path).partition("|"); q = dict(k.split("=", 1) for k in o.split("|") if "=" in k); D = gdal.OpenEx(f, gdal.OF_VECTOR); L = D.GetLayerByName(q["layername"]) if "layername" in q else D.GetLayer(int(q.get("layerid", 0))); s = L.GetSpatialRef(); t = None
    if s is not None: s = s.Clone(); s.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER); t = osr.CoordinateTransformation(s, vs.srs(crs))
    out = []; L.ResetReading()
    for k in L:
        g = k.GetGeometryRef()
        if g is None: continue
        g = g.Clone(); g.FlattenTo2D(); t and g.Transform(t); p = wkb.loads(bytes(g.ExportToWkb()))
        if p.geom_type in ("Polygon", "MultiPolygon"): out.append(p)
    if not out: raise ValueError(f"{Path(f).name} holds no polygon")
    return out

def given(q, start, days, name="Area", weather=None):
    """Irrigation of each day, m, by the method that was chosen (see the top of this file). weather = daily rain and demand of the crop, m, for "demand"."""
    q = {**IRRIGATION, **q}; out = np.zeros(int(days)); day = [start + dt.timedelta(i) for i in range(len(out))]
    if q["basis"] not in ("demand", "daily", "monthly", "annual"): raise ValueError(f"{name}: the irrigation can be 'demand', 'daily', 'monthly' or 'annual'")
    if q["unit"] not in UNITS: raise ValueError(f"{name}: the unit of the irrigation can be 'mm' or 'inches'")
    k = UNITS[q["unit"]]
    if q["basis"] == "monthly":
        M = [float(x) for x in q["months"]]
        if len(M) != 12 or min(M) < 0: raise ValueError(f"{name}: give twelve monthly amounts, none below 0")
        out[:] = [M[d.month - 1] * k / calendar.monthrange(d.year, d.month)[1] for d in day]
    elif q["basis"] == "daily" and q["file"]:
        f = Path(q["file"]); at = {d: i for i, d in enumerate(day)}; seen = set()
        if not f.exists(): raise ValueError(f"{name}: the file {f} is not there")
        T = vs.read_table(f)
        if not T or {"date", "amount"} - set(T[0]): raise ValueError(f"{f.name} needs the columns date and amount")
        for n, r in enumerate(T, 2):
            try: d, x = vs.day(str(r["date"])[:10]), float(r["amount"])
            except (ValueError, TypeError): raise ValueError(f"{f.name}, line {n}: write a date as 2025-04-30, and a number") from None
            if x < 0 or d in seen: raise ValueError(f"{f.name}, line {n}: " + ("the amount is below 0" if x < 0 else "this date is there twice"))
            seen.add(d)
            if d in at: out[at[d]] = x * k
    else:
        x = float(q["amount"])
        if x < 0: raise ValueError(f"{name}: the amount of irrigation is below 0")
        for y in range(day[0].year - 1, day[-1].year + 1):     # a winter season may have begun in the year before
            try: a, b = (vs.day(f"{y}-{str(q[n]).strip()}") for n in ("first", "last"))
            except ValueError: raise ValueError(f"{name}: write the first and last day of the irrigation as month-day, such as 04-15") from None
            if b < a: b = vs.day(f"{y + 1}-{str(q['last']).strip()}")
            out[max(0, (a - start).days):max(0, (b - start).days + 1)] = x * k / dict(demand=7, daily=1).get(q["basis"], (b - a).days + 1)
        if q["basis"] == "demand":                         # so far the most that is allowed; week by week, only what is missing
            rain, pet = weather
            for w in (slice(i, i + 7) for i in range(0, len(out), 7)):
                m = out[w] > 0
                if m.any(): out[w] *= min(1., max(0., (pet[w] * m).sum() - RAIN_USED * (rain[w] * m).sum()) / out[w].sum())
    if not out.any(): raise ValueError(f"{name}: no irrigation falls in the days of this run. Enter an amount above 0, or turn the irrigation off")
    return out

def build(run, name, areas, log=print):
    """Writes a scenario and returns its folder. Nothing in the run changes."""
    b = Base(run); name = "".join(c if c.isalnum() or c in "-_" else "_" for c in str(name).strip())
    if not name: raise ValueError("Give the scenario a name")
    if not areas: raise ValueError("Add at least one area")
    supply, apply, cut, cover, waters, info = [], [], [], [], [], []; clear = np.zeros(b.n, bool); bare = np.zeros(b.n)
    for a in areas:
        a = {**EMPTY, **a}; w = b.share(a); k = np.flatnonzero(w > 0); m2 = w * b.area; wet = float(m2[b.stream > 0].sum() / m2.sum()); row = dict(area=a["name"], hectares=round(float(m2.sum()) / 1e4, 2), irrigation_mm_a=0., n_kg_ha_a=0., cl_kg_ha_a=0., harvests=0)
        if a["irrigation"]:
            q = {**IRRIGATION, **a["irrigation"]}
            if q["source"] not in ("below", "stream", "model"): raise ValueError(f"{a['name']}: irrigation can come from 'below', 'model' or 'stream'")
            I = given(q, b.start, b.days, a["name"], (lambda r, p: (r, p * float((b.petf * m2).sum() / m2.sum())))(*b.weather()) if q["basis"] == "demand" else None); waters.append(q["water"]); u = 3 + len(waters)
            if q["replace"]: clear[k] = True
            e = np.flatnonzero(np.diff(np.r_[-1., I, -1.]) != 0); s = np.flatnonzero((b.stream > 0) & (b.inside > 0)); s = s[b.drains[s] >= np.quantile(b.drains[s], .8)] if len(s) else s
            if q["source"] == "stream" and not len(s): raise ValueError("This model has no streams to take water from")
            for t0, t1 in zip(e[:-1], e[1:]):
                if I[t0] <= 0: continue
                supply += [(int(t0), int(t1), int(c), 1, I[t0] * m2[c], 1, u) for c in k]; V = I[t0] * m2.sum()
                if q["source"] == "stream": supply += [(int(t0), int(t1), int(c), 1, V * g, 3, 3) for c, g in zip(s, b.drains[s] / b.drains[s].sum())]
                elif q["source"] == "model": supply += [(int(t0), int(t1), int(c), 0, I[t0] * m2[c], 3, 3) for c in k]
            row["irrigation_mm_a"] = round(float(I.sum()) * 1000 * 365.25 / b.days, 1)
        if a["fertilizer"]:
            if not b.quality: raise ValueError("Fertilizer needs a run with water quality. Turn it on in the water quality step, and run the model again")
            bare = np.maximum(bare, w)
            for f in a["fertilizer"]:
                f = {**FERTILIZER, **f}; layer = int(min(np.searchsorted(np.cumsum(b.dz), f["depth_m"], "right"), len(b.dz) - 1)); n = max(1., float(f["days"]))
                if min(f["n_kg_ha"], f["cl_kg_ha"], f["bod_kg_ha"], f["depth_m"]) < 0: raise ValueError(f"{a['name']}: an amount of fertilizer is below 0")
                for d0 in b.dates(f["date"]):
                    t1 = min(b.days, d0 + n); apply += [(d0, t1, int(c), layer + 1, s, f[g] * .1 * m2[c] / n) for s, g in ((2, "n_kg_ha"), (3, "cl_kg_ha"), (4, "bod_kg_ha")) if f[g] > 0 for c in k]
                    for g in ("n_kg_ha", "cl_kg_ha"): row[g + "_a"] += f[g] * (t1 - d0) / n * 365.25 / b.days
            row["n_kg_ha_a"], row["cl_kg_ha_a"] = round(row["n_kg_ha_a"], 1), round(row["cl_kg_ha_a"], 1)
        for h in a["harvest"]:
            h = {**HARVEST, **h}
            if not (0 <= h["take"] <= 1 and 0 <= h["residue"] <= 1 and h["take"] + h["residue"] <= 1 + 1e-9): raise ValueError(f"{a['name']}: the shares taken away and left as residue must lie between 0 and 1, and be at most 1 together")
            if not (0 <= h["cover_after"] <= 1 and h["regrow_days"] >= 0): raise ValueError(f"{a['name']}: the cover after a harvest must lie between 0 and 1")
            D = b.dates(h["date"]); row["harvests"] += len(D); R = float(h["regrow_days"]); steps = 6 if R > 0 else 1
            for d0 in D:
                if b.quality: cut += [(d0, int(c), h["take"] * w[c], h["residue"] * w[c]) for c in k]
                for j in range(steps):                     # the plants grow back in equal steps; half of the demand they leave goes to the soil (an assumption)
                    t0, t1 = d0 + j * R / steps, min(b.days, d0 + (j + 1) * R / steps if R > 0 else b.days); f = h["cover_after"] + (1 - h["cover_after"]) * (j + .5) / steps if R > 0 else h["cover_after"]
                    if t1 > t0: cover += [(t0, t1, int(c), 1 - (1 - f) * w[c], 1 + .5 * (1 - f) * w[c] * min(10., b.petf[c] / max(b.pevf[c], .02))) for c in k]
        if wet > .3 and (a["irrigation"] or a["fertilizer"]): log(f"  {a['name']}: {100 * wet:.0f} % of this area lies in columns that hold a stream too, because the grid is coarse. There, fertilizer and irrigation reach the stream too easily. A finer grid along the streams makes this better")
        row["percent_beside_streams"] = round(100 * wet, 1); info.append(row)
    check(); to = b.run / "scenarios" / name; shutil.rmtree(to, ignore_errors=True); to.mkdir(parents=True); t = b.text
    for q in b.run.iterdir():
        if q.suffix in (".bin", ".txt", ".vor"):
            if q.name in ("supply.txt", "no3_land.bin", "cl_land.bin", "bod_land.bin"): shutil.copyfile(q, to / q.name)
            else:
                try: os.link(q, to / q.name)
                except OSError: shutil.copyfile(q, to / q.name)
    old = [l.split() for l in (b.run / "supply.txt").read_text().splitlines()[1:]] if re.search(r"^ *supply_file *=", t, re.M) else []; old = [l for l in old if l]
    vol = lambda L: sum((float(l[1]) - float(l[0])) * float(l[4]) for l in L if l[5] == "1"); gone = lambda l: l[5] == "1" and clear[int(l[2]) - 1]; had, total = vol([l for l in old if gone(l)]), vol(old); old = [l for l in old if not gone(l)]
    if had > 0:                                            # the withdrawals of a run are all for its irrigation: they fall by the same share
        old = [l if l[5] != "3" else l[:4] + [f"{float(l[4]) * (1 - had / total):.6g}"] + l[5:] for l in old]; old = [l for l in old if float(l[4]) != 0]; log(f"  The irrigation that the run had in these areas, {had * 365.25 / b.days:,.0f} m3 a year, is replaced, and what it took from streams and from the lowest layer falls by the same {100 * had / total:.0f} %")
    def surface(t, item): t, n = re.subn(r"^(&surface\b.*)$", lambda m: m[1] + "\n  " + item, t, count=1, flags=re.M); return t if n else (_ for _ in ()).throw(ValueError("The input of this run has no surface part"))
    def quality(t, item): return re.sub(r"^(&quality\b.*)$", lambda m: m[1] + "\n  " + item, t, count=1, flags=re.M)
    if supply or old:
        (to / "supply.txt").write_text(f"{len(old) + len(supply)}\n" + "".join(" ".join(l[:6]) + (f" {l[6] if len(l) > 6 else l[5]}" if b.quality else "") + "\n" for l in old) + "".join(f"{a:g} {c:g} {d + 1} {l} {q:.6g} {k}" + (f" {u}" if b.quality else "") + "\n" for a, c, d, l, q, k, u in supply))
        if not re.search(r"^ *supply_file *=", t, re.M): t = surface(t, "supply_file = 'supply.txt'")
    elif re.search(r"^ *supply_file *=", t, re.M): t = re.sub(r"^ *supply_file *=.*\n", "", t, flags=re.M)
    write = lambda n, L, f: (to / n).write_text(f"{len(L)}\n" + "".join(f(q) for q in L))
    if cover: write("cover.txt", cover, lambda q: f"{q[0]:g} {q[1]:g} {q[2] + 1} {q[3]:.5g} {q[4]:.5g}\n"); t = surface(t, "cover_file = 'cover.txt'")
    if b.quality:
        if waters:
            m = re.search(r"^ *water_conc *= *(.*)$", t, re.M); W = [float(q) for q in m[1].replace(",", " ").split()]; W = (W + [-1., 0., 0., 0.] * 3)[:12] if len(W) < 12 else W[:12]
            for q in waters: q = {**IRRIGATION["water"], **q}; W += [float(q[k]) for k in wq.KEYS]
            if len(W) > 200: raise ValueError("A scenario can have at most 47 irrigated areas")
            t = t.replace(m[0], "  water_conc = " + ", ".join(f"{q:g}" for q in W))
        if supply or old: t = re.sub(r"^ *supply_water *=.*\n", "", t, flags=re.M); t = quality(t, "supply_water = .true.")
        if apply: write("applied.txt", apply, lambda q: f"{q[0]:g} {q[1]:g} {q[2] + 1} {q[3]} {q[4]} {q[5]:.6g}\n"); t = quality(t, "applications_file = 'applied.txt'")
        if cut: write("harvest.txt", cut, lambda q: f"{q[0]:g} {q[1] + 1} {q[2]:.5g} {q[3]:.5g}\n"); t = quality(t, "harvest_file = 'harvest.txt'")
        if bare.any():                                     # the given fertilizer takes the place of the load that the land cover stands for
            for n in ("no3_land", "cl_land"):
                if (to / f"{n}.bin").exists(): v.write_array(to / f"{n}.bin", np.fromfile(b.run / f"{n}.bin", "<f8") * (1 - bare))
    (to / "model.inp").write_text(t); (to / "scenario.json").write_text(json.dumps(dict(name=name, run=b.run.name, areas=areas, applied=info), indent=1), encoding="utf-8")
    for r in info: log(f"  {r['area']}: {r['hectares']:,.1f} ha" + (f", irrigation {r['irrigation_mm_a']:.0f} mm a year" if r["irrigation_mm_a"] else "") + (f", fertilizer {r['n_kg_ha_a']:.0f} kg N and {r['cl_kg_ha_a']:.0f} kg chloride per ha and year" if r["n_kg_ha_a"] or r["cl_kg_ha_a"] else "") + (f", {r['harvests']} harvest{'s' * (r['harvests'] > 1)}" if r["harvests"] else ""))
    return to

def run(folder, name, areas, processes=None, log=print):
    """Build and run a scenario. Returns its folder."""
    log(f"Writing the scenario {name}"); to = build(folder, name, areas, log); s = Path(folder) / "setup.json"; n = processes or (int(json.loads(s.read_text(encoding="utf-8")).get("processes") or 4) if s.exists() else 4); log("Running the scenario"); v.run(to / "model.inp", n); return to
def scenarios(folder): return sorted(p.parent.name for p in Path(folder).glob("scenarios/*/scenario.json") if (p.parent / "model.lst").exists() and "NORMAL END" in (p.parent / "model.lst").read_text(errors="replace")[-3000:])

# ------------------------------------------------------------------ results
def results(d, base):
    """The numbers of one run or scenario that a comparison shows: [(what, unit, value), ...], since the first day."""
    d = Path(d); A = float((base.area * base.inside).sum()); C = v.cycle(d / "model", A, since=0.); q, s, k = C["fluxes"], C["stores"], 365.25 / C["days"]; Q = v.read_csv(d / "model_streamflow.csv"); t = Q["time"]; h = np.diff(np.r_[t[0], t]); h[0] = v.read_csv(d / "model_cycle.csv")["dt"][1]; ok = t > 1e-9; flow = v.daily(t[ok], Q["outlet"][ok], h[ok])[1] / 86400
    out = [("Irrigation", "mm/year", q.get("irrigation", 0.) * k), ("Evapotranspiration", "mm/year", sum(q[n] for n in ("canopy_evap", "soil_evap", "open_water_evap", "transpiration")) * k), ("Recharge, net", "mm/year", q["recharge"] * k), ("Streamflow", "mm/year", q["stream_outflow"] * k), ("Change of groundwater", "mm/year", s["groundwater"] * k), ("Mean flow at the outlet", "m³/s", float(flow.mean())), ("Low flow (exceeded 90 % of days)", "m³/s", float(np.quantile(flow, .1)))]
    if (d / "model_quality_balance.csv").exists():
        B = wq.budget(d); V = float(q["stream_outflow"]) / 1000 * A; ha = A / 1e4; y = k
        for n in wq.KEYS:
            if n in B:
                if V > 0: out.append((f"{wq.NAMES[n]}, mean of the stream water", "mg/L", B[n]["out_stream"] * 1000 / V))
                out.append((f"{wq.NAMES[n]}, load of the streams", "kg/year", B[n]["out_stream"] * y))
        if "no3" in B: out += [("Nitrogen given as fertilizer", "kg/ha/year", B["no3"]["in_applied"] / ha * y), ("Nitrogen taken up by plants", "kg/ha/year", B["no3"]["out_uptake"] / ha * y), ("Nitrogen harvested", "kg/ha/year", B["harvested_n"] / ha * y), ("Nitrogen lost by denitrification", "kg/ha/year", -B["no3"]["reactions"] / ha * y)]
        L = leaching(d, base); out += [(f"{t} below the roots", "kg/ha/year", float((x * base.area * base.inside).sum()) / A * 10 * y) for t, x in L.items()]
    return out
def leaching(d, base):
    """Nitrate-nitrogen and chloride that pass the depth leach_depth since the first day, g/m2, by column."""
    b = (Path(d) / "model.vsq").read_bytes(); nx, ny, nv = np.frombuffer(b, "<i4", 3, 8); a = np.frombuffer(b, "<f8", offset=24 + 8 * int(nv)).reshape(-1, 1 + int(nv * nx * ny)); i = int(np.abs(a[:, 0]).argmin()) if a[0, 0] < 0 else 0; m = (a[-1, 1:] - a[i, 1:]).reshape(int(nv), -1); return {"Nitrogen leached": m[0], "Chloride leached": m[1]}
def compare(folder, names=None, log=print):
    """Table and figure of scenarios beside the run: scenarios/comparison.csv, scenarios/comparison.png. names = scenario names or folders; None = all that are complete."""
    import matplotlib.pyplot as plt
    b = Base(folder); names = [Path(n).name for n in ([names] if isinstance(names, (str, Path)) else names or scenarios(folder))]
    if not names: raise ValueError("No scenario has run yet")
    R = {"As it is": results(b.run, b), **{n: results(b.run / "scenarios" / n, b) for n in names}}; first = R["As it is"]; keys = list(dict.fromkeys((w, u) for r in R.values() for w, u, _ in r)); val = {n: {w: x for w, _, x in r} for n, r in R.items()}
    rows = [dict(result=w, unit=u, **{n: float(f"{val[n][w]:.4g}") if w in val[n] else "" for n in R}) for w, u in keys]; vs.write_table(b.run / "scenarios/comparison.csv", rows)
    log(" " * 46 + "".join(f"{n[:13]:>14}" for n in R))
    for r in rows: log(f"{r['result']:46s}" + "".join(f"{r[n] if r[n] != '' else '-':>14}" for n in R) + f"  {r['unit']}")
    qual = [k for k in wq.KEYS if any(w.startswith(wq.NAMES[k] + ", mean") for w, _ in keys)]; col = ["#6b6b6b", "#1b6ca8", "#d1495b", "#2e8b57", "#e07b00", "#8a5fbf", "#4aa3a2"]; f, ax = plt.subplots(2, max(2, len(qual)), figsize=(3.5 * max(2, len(qual)), 6.4), layout="constrained", squeeze=False)
    from matplotlib.dates import AutoDateLocator, ConciseDateFormatter
    a = ax[0, 0]
    for (n, _), c in zip(R.items(), col * 3):
        d = b.run if n == "As it is" else b.run / "scenarios" / n; Q = v.read_csv(d / "model_streamflow.csv"); t = Q["time"]; h = np.diff(np.r_[t[0], t]); h[0] = v.read_csv(d / "model_cycle.csv")["dt"][1]; ok = t > 1e-9; q = v.daily(t[ok], Q["outlet"][ok], h[ok])[1] / 86400; a.plot([b.start + dt.timedelta(i) for i in range(len(q))], np.maximum(q, 1e-6), color=c, lw=1, label=n)
    a.set_yscale("log"); top = a.get_ylim()[1]; a.set_ylim(top * 1e-5, top); a.set_title("Flow at the outlet, m³/s", fontsize=9, loc="left"); a.legend(frameon=False, fontsize=7); a.xaxis.set_major_locator(AutoDateLocator(maxticks=5)); a.xaxis.set_major_formatter(ConciseDateFormatter(a.xaxis.get_major_locator())); a.tick_params(labelsize=7)
    def bars(a, items, title):
        for i, (n, c) in enumerate(zip(R, col * 3)): a.barh(np.arange(len(items)) + (i - (len(R) - 1) / 2) * .8 / len(R), [val[n].get(w, 0.) for w, _ in items], .8 / len(R), color=c)
        a.set_yticks(range(len(items)), [t for _, t in items], fontsize=7); a.invert_yaxis(); a.set_title(title, fontsize=9, loc="left"); a.tick_params(labelsize=7); a.axvline(0, color="0.4", lw=.6)
    bars(ax[0, 1], [("Irrigation", "Irrigation"), ("Evapotranspiration", "Evapotr."), ("Recharge, net", "Recharge"), ("Streamflow", "Streamflow")], "Water, mm a year")
    if len(qual) > 2 or qual: ax.shape[1] > 2 and bars(ax[0, 2], [("Nitrogen given as fertilizer", "Fertilizer"), ("Nitrogen taken up by plants", "Uptake"), ("Nitrogen harvested", "Harvest"), ("Nitrogen lost by denitrification", "Denitrif."), ("Nitrogen leached below the roots", "Leaching")], "Nitrogen, kg/ha a year")
    [q.axis("off") for q in ax[0, 3 if ax.shape[1] > 2 and qual else 2:]]
    for a, k in zip(ax[1], qual): a.bar(range(len(R)), [val[n].get(wq.NAMES[k] + ", mean of the stream water", 0.) for n in R], color=(col * 3)[:len(R)]); a.set_xticks(range(len(R)), R, fontsize=7, rotation=20, ha="right"); a.set_title(f"{wq.NAMES[k]}, stream, mg/L", fontsize=9, loc="left"); a.tick_params(labelsize=7)
    [q.axis("off") for q in ax[1, len(qual):]]; f.savefig(b.run / "scenarios/comparison.png", dpi=160); return rows, f
def difference(folder, name):
    """Maps of what a scenario changes, for QGIS: difference of nitrogen leached and of recharge, as (title, unit, values by column)."""
    b = Base(folder); d = b.run / "scenarios" / name; out = []
    if (d / "model.vsq").exists(): new, old = leaching(d, b), leaching(b.run, b); out += [(f"{k}, change", "g/m2", new[k] - old[k]) for k in new]
    return out
