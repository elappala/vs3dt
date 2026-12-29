"""Scenarios of weather and of land beside a finished VS3DT run: more than vs3dt_manage.py holds, and built on it.

Weather, for the whole watershed. Each item is one number, or twelve, January to December:

    weather = dict(rain=.8, et=None, warmer_c=2., warmup=False)
        rain      factor on the rain
        et        factor on the evaporative demand. None = it follows warmer_c by the temperature term of Hargreaves, (T + warmer_c + 17.8) / (T + 17.8)
        warmer_c  degrees C added to the temperature: snow and melt, the demand (see et), and the reactions of the water quality
        wet_year  dict(percent=80, years=30, data="daily", steady_days=1000): the weather of a wet year in place of that of the run; see below. The items above then change this year
        warmup    True = the warm-up gets the mean of the changes too, for a climate that has lasted. False = both runs start from the same state

The wet year. From the rain source of the run (PRISM, gridMET or Daymet; PRISM in place of hourly AORC and of your own file), the totals of at least the last 30 complete calendar years
are put in order. The wet year is the driest one whose rain is at or above that of percent % of the years: number 24 of 30 for 80. It is a real year, with its own days.
        data="daily"    the model runs through the days of that year, after the same warm-up
        data="monthly"  each month is one long period of steady_days with the mean rain and demand of that month, so that the water table comes close to a steady state with it. Water quality is left out.
                        Each month then shows where the water table would settle if that weather lasted, not where it is in that month. Steady rain also runs off less than storms do, so the water table tends to be high.
                        Things with a date (irrigation, fertilizer, harvest, wastewater, biosolids) have no meaning here and are refused; crop, cover_crop, cover_to and tillage work.
Both give the water table at the end of each month: water_table_months.csv and .png, water_table_columns.csv, and maps/water_table_depth_m.tif and water_table_elevation_m.tif with a band for each month.
With "monthly", the table also tells how much the water table still moved in the last tenth of each period; give more steady_days where that is too much.

Land. An area is as in vs3dt_manage.py (classes, polygons, layer, irrigation, fertilizer, harvest), and can also hold:

    wastewater = dict(amount_week=25., most_day=12., unit="mm", first="01-01", last="12-31", rain_stop_mm=6., freeze_stop=True, n_limit_kg_ha=None, water=dict(do=2., no3=10., cl=60., bod=10.))
        The water arrives every day of the run, amount_week over the area. A pond keeps what cannot be spread: outside first to last, on days with more than rain_stop_mm
        of rain and the day after, on days with a mean temperature at or below 0 degrees C, and when the nitrogen of the calendar year has reached n_limit_kg_ha.
        On the other days the pond is emptied by at most most_day. no3 is the plant-available nitrogen, mg/L. The largest pond and what is left in it are reported.
    biosolids = [dict(date="04-01", dry_t_ha=5., no3_percent=0., nh4_percent=.5, organic_n_percent=4., mineral_share=.2, nh4_kept=.5, cl_kg_ha=0., bod_kg_ha=0., days=60., depth_m=0., n_limit_kg_ha=None, rain_stop_mm=6., wait_days=14)]
        Plant-available nitrogen = dry matter x (nitrate + nh4_kept x ammonium + mineral_share x organic nitrogen), each in % of dry matter. mineral_share is for the first year:
        about .4 without stabilization, .3 aerobically and .2 anaerobically digested, .1 composted (EPA guidance). nh4_kept is about .5 on the surface and 1 injected.
        What the organic nitrogen gives in later years is not counted. A wet day moves the date to the next dry one, at most wait_days later. With n_limit_kg_ha the rate is cut to it.
    cover_to = 42, or dict(code=42, root_depth_m=2., manning_n=.2, ...)
        The land becomes another kind of land cover: roots, demand of plants and bare soil, roughness, water on leaves, and what the land adds to the water. The numbers come from
        data/vegetation/landcover_classes.csv and data/quality/land_loads.csv of the run, or the starting values of VS3DT for a kind that the watershed does not have.
    crop = "corn", or dict(name="corn", plant="04-10", harvest="09-01", kcb=1.15, root_depth_m=1.2, lai=5.), or "ask" for a pick list
        The land is planted with this crop, from the plant database of SWAT+; see vs3dt_crops.py for the list and for where each number comes from. It sets roots, water on leaves, and the demand of plants and soil
        through the year. A harvest without a date takes that of the crop. Not together with cover_to.
    cover_crop = dict(plant="10-01", end="04-15", cover=.6, crop_factor=.9, full_after_days=45., residue=.8)
        Green plants in the off season: cover = share of the ground at full growth, reached in equal steps. At the end, the share residue of the nitrogen in the plants stays on the field.
    tillage = dict(kind="no-till", residue_cover=.6, soil_k=1., depth_m=.2)          or manning_n = your own number in place of kind
        kind sets the roughness by TR-55: "conventional" .06 (residue on up to 20 % of the ground), "reduced" and "no-till" .17 (on more). residue_cover = share of the ground under residue: evaporation
        from the soil falls by 5 % for each 10 % (FAO-56). soil_k = factor on the conductivity down to depth_m. Studies disagree on it, so it stays 1 unless you give it. All hold for the whole run.

    import vs3dt_scenario as vx
    new = vx.run("runs/my_area", "dry_no_till", areas, weather)

What this leaves out: in VS3DT the seasons of all plants but those of crop and cover_crop follow the mean of the watershed, and neither they nor the leaves change with warmer_c."""
import contextlib, datetime as dt, json, math, os, re, shutil
from pathlib import Path
import numpy as np
import vs3dt_tools as v, vs3dt_sources as vs, vs3dt_manage as vm, vs3dt_crops as vc

WEATHER = dict(rain=1., et=None, warmer_c=0., warmup=False, wet_year=None)
WET_YEAR = dict(percent=80., years=30, data="daily", steady_days=1000.)
WASTEWATER = dict(amount_week=25., most_day=12., unit="mm", first="01-01", last="12-31", rain_stop_mm=6., freeze_stop=True, n_limit_kg_ha=None, water=dict(do=2., no3=10., cl=60., bod=10.))
BIOSOLIDS = dict(date="04-01", dry_t_ha=5., no3_percent=0., nh4_percent=.5, organic_n_percent=4., mineral_share=.2, nh4_kept=.5, cl_kg_ha=0., bod_kg_ha=0., days=60., depth_m=0., n_limit_kg_ha=None, rain_stop_mm=6., wait_days=14)
COVER_CROP = dict(plant="10-01", end="04-15", cover=.6, crop_factor=.9, full_after_days=45., residue=.8)
TILLAGE = dict(kind="conventional", manning_n=None, residue_cover=0., soil_k=1., depth_m=.2)
ROUGHNESS = {"conventional": .06, "reduced": .17, "no-till": .17}                 # TR-55, sheet flow on cultivated soil
NEW = ("wastewater", "biosolids", "cover_to", "crop", "cover_crop", "tillage")
MAPS = dict(roots="roots", petf="pet_factor", pevf="pev_factor", rough="manning", leaf="canopy")

def _with(default, q, what):
    """The defaults with your values in them; a name that does not exist is an error, not silence."""
    bad = set(q) - set(default)
    if bad: raise ValueError(f"{what} does not know {', '.join(sorted(bad))}. It knows {', '.join(default)}")
    return {**default, **q}

# ------------------------------------------------------------------ weather
def _twelve(x, what, least=None):
    a = np.atleast_1d(np.asarray(x, float))
    if a.size not in (1, 12) or not np.isfinite(a).all(): raise ValueError(f"{what}: give one number, or twelve, January to December")
    if least is not None and (a < least).any(): raise ValueError(f"{what} must not be below {least:g}")
    return np.broadcast_to(a, 12).astype(float)

def settings(weather):
    q = _with(WEATHER, weather or {}, "The weather scenario"); q["rain"] = _twelve(q["rain"], "rain", 0.); q["warmer_c"] = _twelve(q["warmer_c"], "warmer_c")
    if q["wet_year"] is not None: q["wet_year"] = wet_settings(q["wet_year"])
    if q["et"] is not None: q["et"] = _twelve(q["et"], "et", .01)
    return q

def _demand(q, month, t):
    """Factor on the evaporative demand for months 0 to 11 at the mean temperatures t."""
    if q["et"] is not None: return q["et"][month]
    d = q["warmer_c"][month]; t = np.asarray(t, float); f = np.maximum(t + d + 17.8, 1.) / np.maximum(t + 17.8, 1.); f = np.where(d == 0, 1., f)
    if not np.isfinite(f).all(): raise ValueError("The weather of this run has no temperature, so give et as a number")
    return f

def change(clim, weather):
    """Daily weather (from vs.read_climate) with the scenario in it."""
    q = settings(weather); m = np.array([d.month - 1 for d in clim["date"]]); d = q["warmer_c"][m]
    return dict(clim, rain=clim["rain"] * q["rain"][m], eto=clim["eto"] * _demand(q, m, (clim["tmin"] + clim["tmax"]) / 2), tmin=clim["tmin"] + d, tmax=clim["tmax"] + d)

def preview(clim, weather, path=None, log=print):
    """Table and figure of the months, now and in the scenario."""
    import matplotlib.pyplot as plt
    new = change(clim, weather); key = np.array([(d.year, d.month) for d in clim["date"]]); rows = []
    for y, m in dict.fromkeys(map(tuple, key.tolist())):
        k = (key == (y, m)).all(1); t = lambda c: round(float(((c["tmin"] + c["tmax"]) / 2)[k].mean()), 1)
        rows.append(dict(month=f"{y}-{m:02d}", days=int(k.sum()), rain_mm=round(float(clim["rain"][k].sum()), 1), rain_scenario_mm=round(float(new["rain"][k].sum()), 1), eto_mm=round(float(clim["eto"][k].sum()), 1), eto_scenario_mm=round(float(new["eto"][k].sum()), 1), mean_c=t(clim), mean_scenario_c=t(new)))
    log(f"{'Month':9s}{'rain, mm':>10s}{'scenario':>10s}{'demand, mm':>12s}{'scenario':>10s}{'mean, C':>10s}{'scenario':>10s}")
    for r in rows: log(f"{r['month']:9s}{r['rain_mm']:10.0f}{r['rain_scenario_mm']:10.0f}{r['eto_mm']:12.0f}{r['eto_scenario_mm']:10.0f}{r['mean_c']:10.1f}{r['mean_scenario_c']:10.1f}")
    s = lambda k: sum(r[k] for r in rows); log(f"{'Total':9s}{s('rain_mm'):10.0f}{s('rain_scenario_mm'):10.0f}{s('eto_mm'):12.0f}{s('eto_scenario_mm'):10.0f}")
    if path: Path(path).parent.mkdir(parents=True, exist_ok=True); vs.write_table(path, rows)
    f, ax = plt.subplots(1, 2, figsize=(12, 3.8), layout="constrained"); x = np.arange(len(rows))
    for a, k, t in ((ax[0], "rain", "Rain, mm a month"), (ax[1], "eto", "Reference evapotranspiration, mm a month")):
        a.bar(x - .2, [r[f"{k}_mm"] for r in rows], .4, color="#8a8a8a", label="as it is"); a.bar(x + .2, [r[f"{k}_scenario_mm"] for r in rows], .4, color="#1b6ca8", label="scenario"); n = max(1, len(x) // 12)
        a.set_xticks(x[::n], [r["month"] for r in rows][::n], rotation=45, ha="right", fontsize=8); a.set_title(t, fontsize=10, loc="left"); a.spines[["top", "right"]].set_visible(False)
    ax[0].legend(frameon=False, fontsize=8); return rows, f

_ITEM = lambda k: re.compile(rf"^( *{k} *= *)(\S+)(.*)$", re.M)
def _get(block, k): m = _ITEM(k).search(block); return float(m[2].rstrip(",").lower().replace("d", "e")) if m else None
def _set(block, k, f): return _ITEM(k).sub(lambda m: m[1] + repr(float(f(float(m[2].rstrip(",").lower().replace("d", "e"))))) + m[3], block, count=1)

def periods(text):
    """The input before the first period, and for each period (first day, days, text)."""
    i = [m.start() for m in re.finditer(r"^&period\b", text, re.M)] + [len(text)]; t = _get(text[:i[0]], "tstart") or 0.; out = []
    for a, b in zip(i, i[1:]): n = _get(text[a:b], "tper"); out.append((t, n, text[a:b])); t += n
    return text[:i[0]], out

def weather_text(text, start, weather):
    """The input of a run with the weather of the scenario."""
    q = settings(weather); head, P = periods(text); now = [p for p in P if p[0] > -1e-6]; out = []; seen = np.array([(start + dt.timedelta(int(t + 1e-6))).month - 1 for t, _, _ in now]); n = np.array([d for _, d, _ in now])
    temp = lambda b: next((x for x in (_get(b, "temp_now"), _get(b, "water_temp")) if x is not None), np.nan)
    et = np.array([float(_demand(q, m, temp(b))) for m, (_, _, b) in zip(seen, now)]); r, e = (np.array([_get(b, k) or 0. for _, _, b in now]) for k in ("precip_now", "pev_now")); mean = lambda f, w: float((f * w * n).sum() / (w * n).sum()) if (w * n).sum() > 0 else 1.
    before = (mean(q["rain"][seen], r), mean(et, e), float((q["warmer_c"][seen] * n).sum() / n.sum())); k = 0
    for t, _, b in P:
        if t > -1e-6: f = (q["rain"][seen[k]], et[k], q["warmer_c"][seen[k]]); k += 1
        elif q["warmup"]: f = before
        else: out.append(b); continue
        b = _set(b, "precip_now", lambda x: x * f[0]); b = _set(b, "pev_now", lambda x: x * f[1]); b = _set(b, "pet_now", lambda x: x * f[1]); b = _set(b, "temp_now", lambda x: x + f[2]); out.append(_set(b, "water_temp", lambda x: max(.5, x + f[2])))
    if before[2]: head = _set(head, "temperature", lambda x: x + before[2])
    return head + "".join(out)

# ------------------------------------------------------------------ the wet year
def wet_settings(q):
    q = _with(WET_YEAR, q if isinstance(q, dict) else {}, "wet_year")
    if q["data"] not in ("daily", "monthly"): raise ValueError("The data of the wet year can be 'daily' or 'monthly'")
    if not 0 < q["percent"] <= 100 or q["years"] < 30 or q["steady_days"] < 30: raise ValueError("wet_year: percent lies between 0 and 100, years is at least 30, and steady_days at least 30")
    return q

def wet_year(lonlat, source, eto, folder, percent=80., years=30, log=print):
    """Finds the wet year and reads its days: dict(clim, year, rows, source). Kept in folder, so that the years are read only once."""
    folder = Path(folder); folder.mkdir(parents=True, exist_ok=True); src = source if source in ("prism", "gridmet", "daymet") else "prism"; last = dt.date.today().year - 1; first = last - int(years) + 1; f = folder / "wet_year_months.csv"; note = folder / "wet_year.json"
    if src != source: log(f"  The years are compared with PRISM, not with {'hourly AORC, which would take very long' if source == 'aorc' else 'your own file'}")
    if first < {r[0]: r[3] for r in vs.RAIN}[src]: raise ValueError(f"{src} does not go back {years:g} years")
    key = [src, round(lonlat[0], 3), round(lonlat[1], 3), first, last]; had = json.loads(note.read_text()) if note.exists() else {}
    if had.get("key") != key or not f.exists():
        log(f"  Reading the rain of {first} to {last} ({src})"); R = vs.gridmet(*lonlat, f"{first}-01-01", f"{last}-12-31", ("rain",)) if src == "gridmet" else getattr(vs, src)(*lonlat, f"{first}-01-01", f"{last}-12-31"); y = np.array([d.year for d in R["date"]]); m = np.array([d.month for d in R["date"]])
        vs.write_table(f, [dict(year=k, **{f"m{n:02d}": round(float(R["rain"][(y == k) & (m == n)].sum()), 2) for n in range(1, 13)}, rain_mm=round(float(R["rain"][y == k].sum()), 1)) for k in range(first, last + 1)]); note.write_text(json.dumps(dict(key=key)))
    rows = sorted(vs.read_table(f), key=lambda r: r["rain_mm"]); n = max(1, math.ceil(percent / 100 * len(rows) - 1e-9)); r = rows[n - 1]; year = int(r["year"]); p = folder / f"wet_year_{year}_{src}_{eto}.csv"
    if not p.exists():
        a, b = f"{year}-01-01", f"{year}-12-31"; R = getattr(vs, src)(*lonlat, a, b)
        try: E = vs.gridmet(*lonlat, a, b, ("eto", "tmin", "tmax")) if eto == "gridmet" else getattr(vs, eto)(*lonlat, a, b); e = E["eto"] if eto == "gridmet" else vs.hargreaves(lonlat[1], R["date"], E["tmin"], E["tmax"])
        except (RuntimeError, OSError) as x:
            if eto != "gridmet" or src == "gridmet": raise
            log(f"  WARNING: gridMET does not answer, so the demand of {year} is computed from the temperatures of {src} (Hargreaves), unlike in the run. Run this again later for gridMET ({str(x)[:80]})"); E = R; e = vs.hargreaves(lonlat[1], R["date"], R["tmin"], R["tmax"]); p = folder / f"wet_year_{year}_{src}_hargreaves.csv"
        vs.write_table(p, [dict(date=str(d), rain_mm=round(float(x), 3), eto_mm=round(float(q), 3), tmin_c=round(float(c), 2), tmax_c=round(float(g), 2)) for d, x, q, c, g in zip(R["date"], R["rain"], e, E["tmin"], E["tmax"])])
    log(f"  The {percent:g} % wet year of {first} to {last} is {year}: {r['rain_mm']:.0f} mm of rain, number {n} of {len(rows)} from the driest. The mean is {np.mean([q['rain_mm'] for q in rows]):.0f} mm")
    return dict(clim=vs.read_climate(p), year=year, rows=rows, source=src, number=n)

def _wet_of(run, b, q, log):
    """The wet year of a run: at the middle of its watershed, from its own source of weather."""
    f, s = run / "setup.json", run / "data/climate/source.json"; c = json.loads(f.read_text(encoding="utf-8")).get("climate") if f.exists() else json.loads(s.read_text()) if s.exists() else None; c = c if isinstance(c, dict) else {}
    w = b.area * b.inside; at = vs.transform([(float((b.x * w).sum() / w.sum()), float((b.y * w).sum() / w.sum()))], b.crs, 4326)[0]; g = run / "data/climate/wet_year.json"; had = json.loads(g.read_text())["key"] if g.exists() else None
    if had and abs(had[1] - at[0]) < .3 and abs(had[2] - at[1]) < .3: at = had[1:3]                  # the point of the preview in the notebook, so that both find the same year
    return wet_year((float(at[0]), float(at[1])), c.get("rain", "your file"), c.get("eto") or "gridmet", run / "data/climate", q["percent"], q["years"], log)

def find_wet(run, weather, log=print):
    """The wet year of a finished run, for the windows: the slow part of preview_wet, without a figure."""
    q = wet_settings(weather["wet_year"]); b = vm.Base(run); return _wet_of(b.run, b, q, log)

def preview_wet(lonlat, source, eto, folder, weather, log=print, W=None):
    """Table and figure of the wet year beside the others. W = what find_wet gave, so that nothing is read again."""
    import matplotlib.pyplot as plt
    q = wet_settings(weather["wet_year"]); W = W or wet_year(lonlat, source, eto, folder, q["percent"], q["years"], log); c = change(W["clim"], {k: x for k, x in weather.items() if k != "wet_year"}); m = np.array([d.month for d in c["date"]]); mean = [np.mean([r[f"m{n:02d}"] for r in W["rows"]]) for n in range(1, 13)]; rain, eto_ = ([float(c[k][m == n].sum()) for n in range(1, 13)] for k in ("rain", "eto"))
    log(f"{'Month':9s}{'rain, mm':>10s}{'mean year':>11s}{'demand, mm':>12s}"); [log(f"{W['year']}-{n + 1:02d}  {rain[n]:10.0f}{mean[n]:11.0f}{eto_[n]:12.0f}") for n in range(12)]; log(f"{'Total':9s}{sum(rain):10.0f}{sum(mean):11.0f}{sum(eto_):12.0f}")
    f, ax = plt.subplots(1, 2, figsize=(12, 3.8), layout="constrained"); R = sorted(W["rows"], key=lambda r: r["year"]); ax[0].bar([r["year"] for r in R], [r["rain_mm"] for r in R], color=["#1b6ca8" if r["year"] == W["year"] else "#b5b5b5" for r in R]); ax[0].set_title(f"Rain of the years, mm. {q['percent']:g} % wet year: {W['year']}", fontsize=10, loc="left"); x = np.arange(12)
    ax[1].bar(x - .2, mean, .4, color="#b5b5b5", label=f"rain, mean of {len(R)} years"); ax[1].bar(x + .2, rain, .4, color="#1b6ca8", label=f"rain, {W['year']}"); ax[1].plot(x, eto_, color="#2a9d6f", lw=1.8, marker="o", ms=3, label=f"reference evapotranspiration, {W['year']}"); ax[1].set_xticks(x, "JFMAMJJASOND"); ax[1].set_title("Months, mm", fontsize=10, loc="left"); ax[1].legend(frameon=False, fontsize=8); [a.spines[["top", "right"]].set_visible(False) for a in ax]; return W, f

def _month_supply(L, start, days, spans):
    """Irrigation, discharges and withdrawals of a run on the days of another year: the mean of each calendar month (of all days for a month that the run does not have)."""
    M = np.array([(start + dt.timedelta(i)).month for i in range(int(days))]); out = []; G = {}
    for l in L: G.setdefault((l[2], l[3], *l[5:]), []).append((float(l[0]), float(l[1]), float(l[4])))
    for k, P in G.items():
        a = np.zeros(len(M))
        for t0, t1, q in P: i = np.arange(len(M)); a += q * np.clip(np.minimum(t1, i + 1) - np.maximum(t0, i), 0, 1)
        for t0, t1, m in spans:
            q = float(a[M == m].mean() if (M == m).any() else a.mean())
            if q > 0: out.append(f"{t0:g} {t1:g} {k[0]} {k[1]} {q:.6g} {' '.join(k[2:])}")
    return out

def _stage(run, weather, log):
    """The run with the weather of the wet year, in a folder of links that is taken away again: the ground on which the rest of the scenario is built."""
    q = wet_settings(weather["wet_year"]); b = vm.Base(run); W = _wet_of(run, b, q, log); c = change(W["clim"], {k: x for k, x in weather.items() if k != "wet_year"}); D = c["date"]; steady = q["data"] == "monthly"; T = (c["tmin"] + c["tmax"]) / 2; month = np.array([d.month for d in D]); ends = np.r_[0, np.cumsum([(month == m).sum() for m in range(1, 13)])]
    f = run / "data/vegetation/landcover_classes.csv"; veg = dict(table=str(f), source="nlcd" if all(int(k) in vs.NLCD for k in b.codes) else "landfire"); S, leaf = (vs.season(veg, c), vs.canopy_season(veg, c)) if f.exists() else (np.ones(len(D)), np.ones(len(D)))
    head, P = periods(b.text); warm = [t for a, _, t in P if a < -1e-6]; day = next(t for a, _, t in P if a > -1e-6); days = 12 * float(q["steady_days"]) if steady else float(len(D)); out = []
    if not steady:
        for r, e, s, l, t in zip(c["rain"], c["eto"], S, leaf, T): out.append(_put(day, tper=1., precip_now=r / 1000, pev_now=e / 1000, pet_now=e * s / 1000, canopy_now=l, temp_now=t, water_temp=max(.5, t)))
        spans = [(float(ends[m]), float(ends[m + 1]), m + 1) for m in range(12)]; tout = ends[1:].astype(float)
    else:
        L = float(q["steady_days"]); spans = [(m * L, (m + 1) * L, m + 1) for m in range(12)]; tout = np.array([x for a, e, _ in spans for x in (e - .1 * L, e)]); w = b.area * b.inside; f1 = max(.05, float((b.petf * w).sum() / w.sum())); g = run / "canopy.bin"; mm = 1000 * float((np.fromfile(g, "<f8") * w).sum() / w.sum()) if g.exists() else 0.; melt = _get(b.text, "melt_factor")
        for m in range(12):                                # steady rain would keep the leaves wet all the time, so what they evaporate is counted by day and taken off, as in the warm-up of the notebook
            i = slice(ends[m], ends[m + 1]); one = {k: c[k][i] for k in ("rain", "eto", "tmin", "tmax")}; one.update(tmin=np.maximum(one["tmin"], 3.), tmax=np.maximum(one["tmax"], 3.)); wet, _ = vs.interception(one, mm * leaf[i], one["eto"] * S[i] * f1, 1000 * (melt or .003)); p, e, s = one["rain"].mean(), one["eto"].mean(), (one["eto"] * S[i]).mean()
            t = _put(day, tper=L, dtmax=20., precip_now=max(0., p - wet) / 1000, pev_now=e / 1000, pet_now=max(0., s - wet / f1) / 1000, canopy_now=1.); t = re.sub(r"^ *canopy *=.*$", "  canopy = .false.", t, flags=re.M); out.append(re.sub(r"^ *(temp_now|water_temp) *=.*\n", "", t, flags=re.M))
        head = re.sub(r"^&quality\b.*?^/\n", "", head, flags=re.M | re.S)
        if (T[np.r_[0:59]] < 0).mean() > .5: log("  WARNING: the winter of this place is cold. The monthly mode has no snow: what falls in a month soaks in or runs off in that month")
    head = _set(_set(head, "tmax", lambda x: days), "temperature", lambda x: round(float(T.mean()), 1)); start = _get(head, "tstart") or 0.; head = re.sub(r"^( *tout *= *).*$", lambda m: m[1] + ", ".join(repr(float(x)) for x in np.r_[[0.] if start < 0 else [], tout]), head, count=1, flags=re.M); head = re.sub(r"^ *each_period *=.*$", "  each_period = .false.", head, flags=re.M); head = re.sub(r"^ *obs *=.*\n", "", head, flags=re.M) if steady else head
    to = run / "scenarios/.stage"; shutil.rmtree(to, ignore_errors=True); to.mkdir(parents=True)
    for p in run.iterdir():
        if p.is_file() and (p.suffix in (".bin", ".txt", ".vor", ".npz") or p.name in ("model.lst", "model_streamflow.csv")) and p.name != "supply.txt":
            try: os.link(p, to / p.name)
            except OSError: shutil.copyfile(p, to / p.name)
    if re.search(r"^ *supply_file *=", head, re.M): S_ = _month_supply([l.split() for l in (run / "supply.txt").read_text().splitlines()[1:] if l.strip()], b.start, b.days, spans); (to / "supply.txt").write_text(f"{len(S_)}\n" + "".join(l + "\n" for l in S_))
    if os.name == "nt": import _winapi; _winapi.CreateJunction(str((run / "data").resolve()), str(to / "data"))      # Windows allows links only to administrators, junctions to all
    else: os.symlink(run / "data", to / "data")
    C = json.loads((run / "columns.json").read_text(encoding="utf-8")); C["start"] = str(D[0]); (to / "columns.json").write_text(json.dumps(C), encoding="utf-8"); (to / "model.inp").write_text(head + "".join(warm + out))
    info = dict(year=W["year"], percent=q["percent"], number=W["number"], years=len(W["rows"]), source=W["source"], data=q["data"], steady_days=q["steady_days"] if steady else None, spans=spans, rain_mm=round(float(c["rain"].sum()), 1), eto_mm=round(float(c["eto"].sum()), 1)); (to / "wet_year.json").write_text(json.dumps(dict(info, date=[str(d) for d in D], mean_c=T.round(3).tolist(), ends=ends.tolist()))); return to, info

def _put(block, **items):
    for k, x in items.items(): block = _set(block, k, lambda _, x=x: x)
    return block

def months(run, name, log=print, cell=None):
    """The water table at the end of each month of a wet year scenario: files, and the rows of the table and the figure."""
    import matplotlib.pyplot as plt
    run = Path(run).resolve(); d = run / "scenarios" / name; I = json.loads((d / "scenario.json").read_text(encoding="utf-8")).get("wet_year")
    if not I: raise ValueError(f"{name} is not a wet year scenario")
    b = vm.Base(run); R = v.Results(d / "model.vsb"); on = b.inside > 0; w = (b.area * on)[on]; top = R.zb[0].ravel(); wt = lambda t: np.where(on, R.water_table(R.at(t)).ravel(), np.nan); E = np.array([wt(e) for _, e, _ in I["spans"]]); Z = np.maximum(top - E, 0.); L = I["steady_days"]; Q = v.read_csv(d / "model_streamflow.csv"); names = [f"{I['year']}-{m:02d}" for *_, m in I["spans"]]; rows = []
    def mean(a, k): ok = np.isfinite(a[k][on]); return float((a[k][on][ok] * w[ok]).sum() / w[ok].sum()) if ok.any() else np.nan
    for k, (t0, t1, _) in enumerate(I["spans"]):
        z = Z[k][on]; ok = np.isfinite(z); r = dict(month=names[k], depth_mean_m=round(mean(Z, k), 3), **{f"depth_{n}_m": round(float(np.quantile(z[ok], q)), 3) if ok.any() else "" for n, q in (("p10", .1), ("median", .5), ("p90", .9))}, elevation_mean_m=round(mean(E, k), 3), share_within_half_m_percent=round(100 * float(w[ok & (z < .5)].sum() / w.sum()), 1), no_water_table_percent=round(100 * float(w[~ok].sum() / w.sum()), 1))
        if L: x = np.abs(E[k] - wt(t1 - .1 * L))[on]; g = np.isfinite(x); r.update(still_moving_mean_m=round(float((x[g] * w[g]).sum() / w[g].sum()), 4), still_moving_most_m=round(float(x[g].max()), 3))
        i = (Q["time"] > (t1 - .1 * L if L else t0) + 1e-9) & (Q["time"] <= t1 + 1e-9); h = np.diff(np.r_[0., Q["time"]])[i]; r["outlet_m3_s"] = float(f"{(Q['outlet'][i] * h).sum() / h.sum() / 86400:.4g}"); rows.append(r)
    vs.write_table(d / "water_table_months.csv", rows); at = np.flatnonzero(on); vs.write_table(d / "water_table_columns.csv", [dict(column=int(i) + 1, x=round(float(b.x[i]), 1), y=round(float(b.y[i]), 1), land_m=round(float(top[i]), 3), **{f"{n}_{m}": round(float(a[k, i]), 3) if np.isfinite(a[k, i]) else "" for n, a in (("depth", Z), ("elevation", E)) for k, m in enumerate(names)}) for i in at])
    cell = cell or max(10., float(np.sqrt(b.area[on].min())) / 2); [v.save_raster(d / f"maps/{n}.tif", a.reshape(12, *R.shape[1:]), R, b.crs, cell=cell if R.mesh is not None else None, names=names) for n, a in (("water_table_depth_m", Z), ("water_table_elevation_m", E))]
    log(f"Water table at the end of each month, {'near steady state with the mean weather of the month' if L else 'daily run'}, {I['percent']:g} % wet year {I['year']}\n{'Month':9s}{'depth, m: mean':>15s}{'10 %':>8s}{'median':>8s}{'90 %':>8s}{'elevation, m':>14s}{'outlet, m3/s':>14s}" + (f"{'still moving, m: mean':>23s}{'most':>8s}" if L else ""))
    for r in rows: log(f"{r['month']:9s}{r['depth_mean_m']:15.2f}{r['depth_p10_m']:8.2f}{r['depth_median_m']:8.2f}{r['depth_p90_m']:8.2f}{r['elevation_mean_m']:14.2f}{r['outlet_m3_s']:14.3g}" + (f"{r['still_moving_mean_m']:23.3f}{r['still_moving_most_m']:8.2f}" if L else ""))
    if L and max(r["still_moving_mean_m"] for r in rows) > .02: log(f"  WARNING: the water table still moved by more than 2 cm on average in the last {.1 * L:g} days of some months. Give more than {L:g} steady_days to come closer to a steady state")
    f, ax = plt.subplots(3, 4, figsize=(13, 10), layout="constrained"); hi = float(np.nanquantile(Z[:, on], .95)); at_ = (b.x[on], b.y[on]); size = max(1.5, 30000 / on.sum())
    for a, z, r in zip(ax.flat, Z, rows): m = a.scatter(*at_, c=z[on], s=size, cmap="Blues_r", vmin=0, vmax=hi, linewidths=0); a.set_aspect("equal"); a.set_xticks([]); a.set_yticks([]); a.set_title(f"{r['month']}   mean {r['depth_mean_m']:.2f} m", fontsize=9, loc="left"); a.spines[:].set_visible(False)
    f.colorbar(m, ax=ax, shrink=.6, label="Depth to the water table, m", extend="max"); f.suptitle(f"{name}: {I['percent']:g} % wet year {I['year']}, " + ("months near steady state" if L else "end of each month"), fontsize=11, x=.01, ha="left"); f.savefig(d / "water_table_months.png", dpi=160); return rows, f

# ------------------------------------------------------------------ land
def kind_of_land(run, codes, want):
    """Properties of a kind of land cover: from the tables of the run, or the starting values; want = its number, or a dict with code and your own values."""
    own = dict(want) if isinstance(want, dict) else dict(code=want); code = int(own.pop("code")); keys = ("root_depth_m", "plant_cover", "crop_factor", "manning_n", "canopy_mm", "n_kg_ha_a", "cl_kg_ha_a", "bod_kg_ha_a"); bad = set(own) - set(keys)
    if bad: raise ValueError(f"cover_to does not know {', '.join(sorted(bad))}. It knows code, {', '.join(keys)}")
    import vs3dt_quality as wq
    f, g = Path(run) / "data/vegetation/landcover_classes.csv", Path(run) / "data/quality/land_loads.csv"; r = next((q for q in vs.read_table(f) if int(q["code"]) == code), None) if f.exists() else None
    if r is None:
        if code not in vs.NLCD or not (all(int(c) in vs.NLCD for c in codes) or "plant_cover" in own): raise ValueError(f"No properties are known for the land cover {code}. Kinds in this model: {', '.join(map(str, codes))}" + ("; also " + ", ".join(map(str, vs.NLCD)) if all(int(c) in vs.NLCD for c in codes) else ""))
        name, plants, cover, kc, _ = vs.NLCD[code]; r = dict(code=code, name=name, root_depth_m=vs._R(*plants) if plants else 0., plant_cover=cover, crop_factor=kc)
    r = {**dict(zip(("manning_n", "canopy_mm"), vs.surface_of("nlcd" if code in vs.NLCD else "landfire", code))), **r}
    r = {**wq.load_rows([r])[0], **r, **(next((q for q in vs.read_table(g) if int(q["code"]) == code), {}) if g.exists() else {}), **own}
    if not (0 <= r["plant_cover"] <= 1 and 0 <= r["root_depth_m"] < 60 and 0 <= r["crop_factor"] < 3 and .005 <= r["manning_n"] <= 2 and 0 <= r["canopy_mm"] < 20 and min(r[k] for k in keys[5:]) >= 0): raise ValueError(f"Check the properties of the land cover {code}")
    return r

def _maps_of(r, cal):
    """What a kind of land means in the maps of a run, with the calibration factors of the run."""
    c = lambda k: float(cal.get(k, 1.)); return dict(roots=r["root_depth_m"] * c("roots"), petf=r["crop_factor"] * r["plant_cover"] * c("et"), pevf=r["crop_factor"] * (1 - r["plant_cover"]) * c("et"), rough=r["manning_n"] * c("land_n"), leaf=r["canopy_mm"] / 1000)
def _loads_of(r, cal): return {k: r[f"{n}_kg_ha_a"] * .1 / 365.25 * float(cal.get(f"{k}_load", 1.)) for k, n in (("no3", "n"), ("cl", "cl"), ("bod", "bod"))}      # g/m2 and day

def _base(areas, weather):
    """The run as a scenario sees it: with the weather and the lasting changes of the land in it. The class keeps what has to be written."""
    class Changed(vm.Base):
        def __init__(self, run):
            super().__init__(run); self.old_text = self.text; f = self.run / "wet_year.json"; self.wet = json.loads(f.read_text()) if f.exists() else None; self.dates_ = [vs.day(d) for d in self.wet["date"]] if self.wet else [self.start + dt.timedelta(i) for i in range(int(self.days))]
            self.cal = json.loads((self.run / "columns.json").read_text(encoding="utf-8")).get("calibration") or {}
            if weather: self.text = weather_text(self.text, self.start, weather)
            self.maps, self.loads, self.soil_k = {}, {}, None; f = lambda n: np.fromfile(self.run / f"{n}.bin", "<f8") if (self.run / f"{n}.bin").exists() else None; first = {k: f(n) for k, n in MAPS.items()}
            if any(a.get(k) is not None for a in areas for k in ("cover_to", "tillage", "cover_crop")) and any(q is None for q in first.values()): raise ValueError("This run has no maps of roots, demand and roughness, so its land cover cannot change. It needs VEGETATION")
            new = {k: None if q is None else q.copy() for k, q in first.items()}; total = np.zeros(self.n); load = {k: 0. for k in ("no3", "cl", "bod")}; deep = first["roots"]; wt = _get(self.text, "wt_depth"); limit = None
            if deep is not None and wt and deep[self.inside > 0].max() <= wt + 1e-9: limit = np.full(self.n, wt)         # ROOTS_TO_WATER was on
            if (self.run / "data/vegetation/root_limit.tif").exists() and any(a.get("cover_to") for a in areas):
                q = vs.sample(str(self.run / "data/vegetation/root_limit.tif"), self.x, self.y, self.crs); q = np.where(np.isfinite(q) & (q > 0), q, np.inf); limit = q if limit is None else np.minimum(limit, q)
            self.area_petf, self.area_pevf = {}, {}
            for n, a in enumerate(areas):
                if not a.get("cover_to"): continue
                w = self.share(a); total += w; r = kind_of_land(self.run, self.codes, a["cover_to"]); to = _maps_of(r, self.cal); q = _loads_of(r, self.cal); was, had = first, None
                if a.get("classes"):                       # what these kinds of land have now; without kinds, the mean of the column
                    p = np.array([self.part[list(self.codes).index(int(c))] for c in a["classes"]]); s = np.maximum(p.sum(0), 1e-9); R = [kind_of_land(self.run, self.codes, int(c)) for c in a["classes"]]; M = [_maps_of(k, self.cal) for k in R]; was = {k: sum(p[i] * m[k] for i, m in enumerate(M)) / s for k in MAPS}; L = [_loads_of(k, self.cal) for k in R]; had = {k: sum(p[i] * m[k] for i, m in enumerate(L)) / s for k in load}
                if limit is not None: to["roots"] = np.minimum(to["roots"], limit * float(self.cal.get("roots", 1.))); was = {**was, "roots": np.minimum(was["roots"], np.maximum(limit * float(self.cal.get("roots", 1.)), 0))}
                for k in MAPS: new[k] = new[k] + w * (to[k] - was[k])
                self.area_petf[n], self.area_pevf[n] = (np.broadcast_to(to[k], self.n) for k in ("petf", "pevf"))
                if not (a.get("fertilizer") or a.get("biosolids")):     # else the given amounts stand for all that is added there
                    for k in load:
                        now = np.fromfile(self.run / f"{k}_land.bin", "<f8") if (self.run / f"{k}_land.bin").exists() else 0.; load[k] = load[k] + w * (q[k] - (had[k] if had else now))
            if (total > 1.01).any(): raise ValueError("Two areas with cover_to share the same land. Each piece of land can change to one kind only")
            for a in areas:
                if a.get("tillage") is None: continue
                q = _with(TILLAGE, a["tillage"], f"{a['name']}: tillage"); w = self.share(a); n = q["manning_n"]
                if n is None and q["kind"] not in ROUGHNESS: raise ValueError(f"{a['name']}: the tillage can be {', '.join(ROUGHNESS)}, or give manning_n")
                n = float(ROUGHNESS[q["kind"]] if n is None else n)
                if not (.005 <= n <= 2 and 0 <= q["residue_cover"] <= 1 and .01 <= q["soil_k"] <= 100 and q["depth_m"] > 0): raise ValueError(f"{a['name']}: check the numbers of the tillage")
                new["rough"] = new["rough"] * (1 - w) + w * n * float(self.cal.get("land_n", 1.)); new["pevf"] = new["pevf"] * (1 - w * .5 * q["residue_cover"])
                if q["soil_k"] != 1:
                    if self.soil_k is None: self.soil_k = np.ones((len(self.dz), self.n))
                    top = np.r_[0, np.cumsum(self.dz)[:-1]]; part = np.clip((q["depth_m"] - top) / self.dz, 0, 1)       # a layer that is tilled in part changes in part
                    self.soil_k *= 1 + part[:, None] * w[None] * (q["soil_k"] - 1)
            for k in MAPS:
                if new[k] is None or np.array_equal(new[k], first[k]): continue
                self.maps[k] = np.maximum(new[k], .005 if k == "rough" else 0.)
            self.loads = {k: q for k, q in load.items() if np.any(q)}
            self.petf, self.pevf = self.maps.get("petf", self.petf), self.maps.get("pevf", self.pevf)
        def temperature(self):
            """Mean temperature of each calendar day, or None."""
            if self.wet: return np.array(self.wet["mean_c"])
            _, P = periods(self.text); T = np.full(int(self.days), np.nan)
            for t, n, b in P:
                x = _get(b, "temp_now")
                if t > -1e-6 and x is not None: T[int(t + 1e-6):max(int(t + 1e-6) + 1, int(t + n + 1e-6))] = x
            return T if np.isfinite(T).all() else None
        def season(self):
            """Demand of the plants as a share of the reference, by day."""
            _, P = periods(self.text); S = np.ones(int(self.days))
            for t, n, b in P:
                e, p = _get(b, "pev_now"), _get(b, "pet_now")
                if t > -1e-6 and e: S[int(t + 1e-6):max(int(t + 1e-6) + 1, int(t + n + 1e-6))] = p / e
            return np.maximum(S, .02)
    return Changed

def spread(q, start, rain_mm, temperature=None, name="Area"):
    """Wastewater: depth spread on each day, mm, and the water in the pond at the end of each day, mm over the area."""
    q = _with(WASTEWATER, q, f"{name}: wastewater"); q["water"] = _with(WASTEWATER["water"], q["water"], f"{name}: the water of the wastewater")
    if q["unit"] not in vm.UNITS: raise ValueError(f"{name}: the unit of the wastewater can be 'mm' or 'inches'")
    k = vm.UNITS[q["unit"]] * 1000; come, most = q["amount_week"] * k / 7, q["most_day"] * k; limit = np.inf if q["n_limit_kg_ha"] is None else float(q["n_limit_kg_ha"]); nitrogen = max(0., float(q["water"]["no3"])) * .01        # kg/ha for each mm
    if come <= 0 or most <= 0 or limit < 0: raise ValueError(f"{name}: the amounts of wastewater must be above 0")
    try: a, b = (vs.day(f"2024-{str(q[n]).strip()}").timetuple()[1:3] for n in ("first", "last"))
    except ValueError: raise ValueError(f"{name}: write the first and last day of the wastewater as month-day, such as 03-01") from None
    out, pond, held, given, year = np.zeros(len(rain_mm)), np.zeros(len(rain_mm)), 0., 0., None
    for i in range(len(out)):
        d = start + dt.timedelta(i); m = (d.month, d.day); held += come
        if d.year != year: year, given = d.year, 0.
        ok = (a <= m <= b if a <= b else m >= a or m <= b) and rain_mm[max(0, i - 1):i + 1].max() <= q["rain_stop_mm"] and not (q["freeze_stop"] and temperature is not None and temperature[i] <= 0)
        if ok: out[i] = min(held, most, (limit - given) / nitrogen if nitrogen > 0 else np.inf); out[i] = max(0., out[i]); held -= out[i]; given += out[i] * nitrogen
        pond[i] = held
    return q, out, pond

def _biosolids(q, b, rain_mm, name, log):
    """Biosolids as fertilizer of vs3dt_manage."""
    q = _with(BIOSOLIDS, q, f"{name}: biosolids"); s = [q[k] for k in ("no3_percent", "nh4_percent", "organic_n_percent")]
    if min(q["dry_t_ha"], *s) < 0 or sum(s) > 100 or not (0 <= q["mineral_share"] <= 1 and 0 <= q["nh4_kept"] <= 1): raise ValueError(f"{name}: check the numbers of the biosolids")
    n = q["dry_t_ha"] * 10 * (s[0] + q["nh4_kept"] * s[1] + q["mineral_share"] * s[2]); f = 1.
    if q["n_limit_kg_ha"] is not None and n > q["n_limit_kg_ha"]: f = q["n_limit_kg_ha"] / n; log(f"  {name}: {q['dry_t_ha']:g} t of biosolids per ha would give {n:.0f} kg/ha of plant-available nitrogen. They are cut to {q['dry_t_ha'] * f:.2f} t/ha for the limit of {q['n_limit_kg_ha']:g} kg/ha")
    out = []
    for d0 in b.dates(q["date"]):
        d = next((d for d in range(d0, min(len(rain_mm), d0 + int(q["wait_days"]) + 1)) if rain_mm[max(0, d - 1):d + 1].max() <= q["rain_stop_mm"]), None); day = b.start + dt.timedelta(d0)
        if d is None: log(f"  {name}: no dry day for the biosolids within {q['wait_days']} days of {day}, so they are left out"); continue
        if d != d0: log(f"  {name}: {day} is too wet for the biosolids, so they are spread on {b.start + dt.timedelta(d)}")
        out.append(dict(date=str(b.start + dt.timedelta(d)), n_kg_ha=n * f, cl_kg_ha=q["cl_kg_ha"] * f, bod_kg_ha=q["bod_kg_ha"] * f, days=q["days"], depth_m=q["depth_m"]))
    return out

def _green(b, a, crop, cover):
    """What the plants and the soil of an area ask of the reference on each calendar day, by its crop and its cover crop (nan = as the land has it), and the days on which a cover crop stands."""
    D = b.dates_; p, e, stand = np.full(len(D), np.nan), np.full(len(D), np.nan), np.zeros(len(D), bool); et = float(b.cal.get("et", 1.))
    if crop: T = b.temperature(); lai = vc.leaf_area(crop, D, T if T is not None else np.full(len(D), 20.)); p, e = vc.demand(crop, lai)
    if cover is not None:
        for i, d in enumerate(D):
            for y in (d.year - 1, d.year):
                t0 = vs.day(f"{y}-{cover['plant']}"); t1 = vs.day(f"{y}-{cover['end']}"); t1 = t1 if t1 > t0 else vs.day(f"{y + 1}-{cover['end']}")
                if t0 <= d < t1: g = cover["cover"] * min(1., ((d - t0).days + .5) / max(1., cover["full_after_days"])); q = cover["crop_factor"] * g; stand[i] = True; p[i], e[i] = (np.fmax(p[i], q), np.fmin(e[i], cover["crop_factor"] * (1 - g)))
    return p * et, e * et, stand

def _cover_lines(b, w, p, e, own_petf, own_pevf, step=10):
    """Lines of cover_file that bring the demand of an area to p and e, and the times of these lines. own_ = what the area has now, by column."""
    S = b.season(); k = np.flatnonzero(w > 0); lines, stands = [], []; base, bare = np.maximum(b.petf, 1e-6), np.maximum(b.pevf, 1e-6); on = np.isfinite(p)
    if b.wet and b.wet["steady_days"]: parts = [(t0, t1, slice(b.wet["ends"][m - 1], b.wet["ends"][m])) for t0, t1, m in b.wet["spans"]]
    else: cut = np.flatnonzero(np.diff(np.r_[False, on, False].astype(int)) != 0); parts = [(float(x), float(min(x + step, c)), slice(x, min(x + step, c))) for a, c in zip(cut[::2], cut[1::2]) for x in range(a, c, step)]
    for t0, t1, i in parts:
        g = on[i]
        if not g.any(): continue
        s = float(S[int(t0):max(int(t0) + 1, int(t1))].mean()); g_ = float(g.mean()); fp = 1 + w * g_ * (np.nanmean(p[i]) / s - own_petf) / base; fs = 1 + w * g_ * (np.nanmean(e[i]) - own_pevf) / bare          # crops are green when the plants of the watershed rest, so their season replaces the mean one
        stands.append((t0, t1)); lines += [(t0, t1, int(c), max(0., float(fp[c])), min(20., max(0., float(fs[c])))) for c in k]
    return lines, stands

def _outside(line, stands):
    """The parts of a line of cover_file that lie outside the days of a cover crop: the crop before it no longer counts."""
    parts = [(line[0], line[1])]
    for a, b in stands: parts = [q for t0, t1 in parts for q in ((t0, min(t1, a)), (max(t0, b), t1)) if q[1] - q[0] > 1e-9]
    return [(t0, t1, *line[2:]) for t0, t1 in parts]

@contextlib.contextmanager
def _swap(cls):
    old = vm.Base; vm.Base = cls
    try: yield
    finally: vm.Base = old

def _fresh(path, a):
    """Writes a map of a scenario. The file may be a hard link to the one of the run, so it is taken away first: the run must not change."""
    path.unlink(missing_ok=True); v.write_array(path, a)

def build(run, name, areas=(), weather=None, log=print):
    """Writes a scenario beside the run and returns its folder. Nothing in the run changes, except that the days of wastewater come into data/management."""
    run = Path(run).resolve(); name = "".join(c if c.isalnum() or c in "-_" else "_" for c in str(name).strip()); areas = [{**vm.EMPTY, **json.loads(json.dumps(a))} for a in areas or []]
    if not name: raise ValueError("Give the scenario a name")
    if not areas and not weather: raise ValueError("Give the scenario a change of the weather, or at least one area")
    for a in areas: _with({**vm.EMPTY, **{k: None for k in NEW}, "layer_id": None}, a, a["name"])
    for a in areas:
        if not a.get("crop"): continue
        if a.get("cover_to"): raise ValueError(f"{a['name']}: give crop or cover_to, not both")
        if a["crop"] == "ask" or (isinstance(a["crop"], dict) and a["crop"].get("name") == "ask"): a["crop"] = {**(a["crop"] if isinstance(a["crop"], dict) else {}), "name": vc.pick(f"Crop for {a['name']}")}
        a["_crop"] = vc.find(a["crop"]); a["cover_to"] = vc.land(a["_crop"])
        for h in a["harvest"]:
            if not h.get("date"):
                if not a["_crop"]["harvest"]: raise ValueError(f"{a['name']}: a lasting crop needs a date for each harvest")
                h["date"] = a["_crop"]["harvest"]
    real, info, wet = run, None, bool(weather) and weather.get("wet_year") is not None; steady = wet and settings(weather)["wet_year"]["data"] == "monthly"
    if steady:
        for a in areas:
            bad = [k for k in ("irrigation", "fertilizer", "harvest", "wastewater", "biosolids") if a.get(k) or (k == "wastewater" and a.get(k) is not None)]
            if bad: raise ValueError(f"{a['name']}: {', '.join(bad)} cannot be used with the monthly wet year, whose periods are near steady state. Take it out, or use data='daily'")
    if wet: run, info = _stage(run, weather, log); weather_ = None
    else: weather_ = weather
    try: to = _build(run, real, name, areas, weather_, steady, log)
    finally:
        if wet: shutil.rmtree(run, ignore_errors=True)
    if wet: s = json.loads((to / "scenario.json").read_text(encoding="utf-8")); s.update(run=real.name, wet_year=info); (to / "scenario.json").write_text(json.dumps(s, indent=1), encoding="utf-8")
    s = json.loads((to / "scenario.json").read_text(encoding="utf-8")); s["weather"] = weather; (to / "scenario.json").write_text(json.dumps(s, indent=1), encoding="utf-8"); return to

def _build(run, real, name, areas, weather, steady, log):
    cls = _base(areas, weather); b = cls(run); rain = b.weather()[0] * 1000; T = b.temperature(); plain, notes, crops = [], [], []
    if weather:
        _, P = periods(b.text); _, O = periods(b.old_text); s = lambda P, k: sum(n * (_get(q, k) or 0.) for t, n, q in P if t > -1e-6) * 1000 * 365.25 / b.days
        log(f"  Weather: rain {s(O, 'precip_now'):.0f} to {s(P, 'precip_now'):.0f} mm a year, evaporative demand {s(O, 'pev_now'):.0f} to {s(P, 'pev_now'):.0f} mm a year"); notes.append(dict(what="weather", rain_mm_a=round(s(P, "precip_now"), 1), demand_mm_a=round(s(P, "pev_now"), 1)))
    for n, a in enumerate(areas):
        old = {k: q for k, q in a.items() if k in vm.EMPTY}; old["fertilizer"] = list(old["fertilizer"]); old["harvest"] = list(old["harvest"])
        for q in a.get("biosolids") or []: old["fertilizer"] += _biosolids(q, b, rain, a["name"], log)
        if a.get("_crop"): r = a["_crop"]; log(f"  {a['name']}: planted with {r['description']} ({r['name']}), " + (f"{r['plant']} to {r['harvest']}" if r["type"] != "perennial" else "lasting") + f", roots {r['root_depth_m']:g} m, leaf area index {r['lai']:g}, peak demand {vc.peak(r):.2f} of the reference ({'FAO-56' if r['kcb'] else 'SWAT rule'})")
        elif a.get("cover_to"): r = kind_of_land(run, b.codes, a["cover_to"]); log(f"  {a['name']}: becomes {r['name'].lower()} ({r['code']})")
        if a.get("tillage") is not None: q = _with(TILLAGE, a["tillage"], f"{a['name']}: tillage"); log(f"  {a['name']}: roughness {ROUGHNESS.get(q['kind']) if q['manning_n'] is None else q['manning_n']:g}, residue on {100 * q['residue_cover']:.0f} % of the ground, conductivity x {q['soil_k']:g} down to {q['depth_m']:g} m")
        crop = a.get("_crop")
        if crop and a.get("cover_crop") is None: w = b.share(a); p, e, _ = _green(b, a, crop, None); L, stands = _cover_lines(b, w, p, e, b.area_petf[n], b.area_pevf[n]); crops.append((L, stands, set(np.flatnonzero(w > 0).tolist())))
        if a.get("cover_crop") is not None:
            q = _with(COVER_CROP, a["cover_crop"], f"{a['name']}: cover_crop")
            if not (0 < q["cover"] <= 1 and 0 < q["crop_factor"] < 3 and 0 <= q["residue"] <= 1): raise ValueError(f"{a['name']}: check the numbers of the cover crop")
            w = b.share(a); own, bare = b.area_petf.get(n), b.area_pevf.get(n)
            if own is None and a.get("classes"): p = np.array([b.part[list(b.codes).index(int(c))] for c in a["classes"]]); own, bare = (sum(p[i] * _maps_of(kind_of_land(run, b.codes, int(c)), b.cal)[k] for i, c in enumerate(a["classes"])) / np.maximum(p.sum(0), 1e-9) for k in ("petf", "pevf"))
            p, e, stand = _green(b, a, crop, q); L, stands = _cover_lines(b, w, p, e, b.petf if own is None else own, b.pevf if bare is None else bare); crops.append((L, stands, set(np.flatnonzero(w > 0).tolist())))
            if not stand.any(): raise ValueError(f"{a['name']}: the cover crop does not stand in the days of this run")
            log(f"  {a['name']}: cover crop on {int(stand.sum())} days of the {'year' if steady else 'run'}" + ("; its end is counted as a harvest that takes nothing away" if b.quality and q["residue"] > 0 else ""))
            if b.quality and q["residue"] > 0: old["harvest"].append(dict(date=q["end"], take=0., residue=q["residue"], cover_after=1., regrow_days=0.))
        plain.append(old)
        if a.get("wastewater") is not None:
            q, depth, pond = spread(a["wastewater"], b.start, rain, T, a["name"])
            if not depth.any(): raise ValueError(f"{a['name']}: no wastewater can be spread on any day of this run")
            f = real / "data/management" / f"{name}_{n + 1}_wastewater.csv"; f.parent.mkdir(parents=True, exist_ok=True); vs.write_table(f, [dict(date=str(b.start + dt.timedelta(i)), amount=round(float(x), 4), pond_mm=round(float(p), 2)) for i, (x, p) in enumerate(zip(depth, pond))])
            m2 = float((b.share(a) * b.area).sum()); y = 365.25 / b.days; note = dict(what="wastewater", area=a["name"], spread_mm_a=round(float(depth.sum()) * y, 1), n_kg_ha_a=round(float(depth.sum()) * max(0., q["water"]["no3"]) * .01 * y, 1), days_with=int((depth > 0).sum()), largest_pond_m3=round(float(pond.max()) * m2 / 1000), left_in_pond_m3=round(float(pond[-1]) * m2 / 1000), table=str(f)); notes.append(note)
            log(f"  {a['name']}: wastewater on {note['days_with']} of {len(depth)} days, {note['spread_mm_a']:.0f} mm and {note['n_kg_ha_a']:.0f} kg/ha of nitrogen a year. The pond must hold {note['largest_pond_m3']:,.0f} m3; {note['left_in_pond_m3']:,.0f} m3 are left at the end")
            plain.append({**{k: q for k, q in old.items() if k in ("classes", "polygons", "layer")}, "name": f"{a['name']}, wastewater", "irrigation": dict(basis="daily", unit="mm", file=str(f), source="below", replace=False, water=q["water"]), "fertilizer": [], "harvest": []})
    if not plain: plain = [dict(name="Whole watershed", classes=[int(c) for c in b.codes] if len(b.codes) else [], polygons=[] if len(b.codes) else [_box(b)])]
    with _swap(cls): to = vm.build(run, name, plain, log)
    if run != real: new = real / "scenarios" / name; shutil.rmtree(new, ignore_errors=True); os.replace(to, new); to = new
    for k, q in b.maps.items(): _fresh(to / f"{MAPS[k]}.bin", q)
    if b.soil_k is not None: _fresh(to / "ksat.bin", np.fromfile(run / "ksat.bin", "<f8").reshape(b.soil_k.shape) * b.soil_k)
    for k, q in b.loads.items():
        f = to / f"{k}_land.bin"
        if f.exists(): _fresh(f, np.maximum(0., np.fromfile(f, "<f8") + q))
    if crops:
        t = (to / "model.inp").read_text(); f = to / "cover.txt"; old = [(float(q[0]), float(q[1]), int(q[2]) - 1, float(q[3]), float(q[4])) for q in (l.split() for l in f.read_text().splitlines()[1:])] if re.search(r"^ *cover_file *=", t, re.M) else []
        for _, stands, cells in crops: old = [p for l in old for p in (_outside(l, stands) if l[2] in cells else [l])]
        old = [l for l in old if abs(l[3] - 1) + abs(l[4] - 1) > 1e-9] + [l for L, _, _ in crops for l in L]; f.unlink(missing_ok=True); f.write_text(f"{len(old)}\n" + "".join(f"{a:g} {c:g} {i + 1} {p:.5g} {s:.5g}\n" for a, c, i, p, s in old))
        if not re.search(r"^ *cover_file *=", t, re.M): (to / "model.inp").write_text(re.sub(r"^(&surface\b.*)$", lambda m: m[1] + "\n  cover_file = 'cover.txt'", t, count=1, flags=re.M))
    s = json.loads((to / "scenario.json").read_text(encoding="utf-8")); s.update(areas=[{k: q for k, q in a.items() if k != "_crop" and not (k == "cover_to" and a.get("_crop"))} for a in areas], weather=weather, notes=notes); (to / "scenario.json").write_text(json.dumps(s, indent=1), encoding="utf-8"); return to

def _box(b): r = 2 * float(np.sqrt(b.area.max())); x0, x1, y0, y1 = b.x.min() - r, b.x.max() + r, b.y.min() - r, b.y.max() + r; return [(x0, y0), (x1, y0), (x1, y1), (x0, y1)]

def run(folder, name, areas=(), weather=None, processes=4, log=print):
    """Build and run a scenario. Returns its folder."""
    log(f"Writing the scenario {name}"); to = build(folder, name, areas, weather, log); log("Running the scenario"); v.run(to / "model.inp", processes); return to

def compare(folder, names=None, log=print):
    """vs3dt_manage.compare without the scenarios whose periods are months near steady state: their sums are not those of a year."""
    d = Path(folder) / "scenarios"; info = lambda n: json.loads((d / n / "scenario.json").read_text(encoding="utf-8")).get("wet_year") or {}
    names = [n for n in ([names] if isinstance(names, str) else names or vm.scenarios(folder)) if info(n).get("data") != "monthly"]
    if not names: raise ValueError("No scenario to compare yet: one with steady months has its own table and figure of the water table")
    for n in names:
        if info(n): log(f"  {n} is the year {info(n)['year']}. In the figure its flow stands on the dates of the run")
    return vm.compare(folder, names, log)
