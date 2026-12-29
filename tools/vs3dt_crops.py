"""Crops for the land management scenarios, from the plant database of SWAT+.

tools/plants/swatplus_plants.plt is the file refdata/Ames_sub1/plants.plt of github.com/swat-model/swatplus (LGPL 2.1), unchanged. You can put your own plants.plt there.
From it: rooting depth (rt_dp_max), leaf area index (lai_pot) and its course over the heat units (frac_hu1, lai_max1, frac_hu2, lai_max2, hu_lai_decl, tmp_base), and the days to maturity.

What SWAT+ does not have, or has in another form:
    water demand at full growth   KCB, the basal crop coefficients for mid-season of FAO-56, table 17 (the middle of a range). Crops that are not in that table: 1, times LAI / 3 up to an LAI of 3, as in SWAT
    demand through the season     in proportion to LAI up to 3 (the rule of SWAT for transpiration)
    evaporation from the soil     exp(-.65 LAI) of the reference, with the light extinction coefficient of SWAT
    water on the leaves           .2 mm for each unit of LAI (Dickinson 1984)
    lasting plants                full growth after the heat units of the first 120 days above the base temperature (an assumption for stands that are established), kept until the cold; cuts are not in it
    dates                         DATES and the types below: general assumptions, so give your own
    roughness and loads           of cultivated crops, pasture or trees in VS3DT

    crop = "corn", or "corn_grain", or dict(name="corn", plant="04-10", harvest="09-01", kcb=1.15, root_depth_m=1.2, lai=5.)"""
import datetime as dt, math
from pathlib import Path
import numpy as np

FILE = Path(__file__).resolve().parent / "plants/swatplus_plants.plt"
KCB = dict(corn=1.15, poco=1.15, csil=1.15, scrn=1.1, soyb=1.1, cotp=1.125, cots=1.125, barl=1.1, wbar=1.1, oats=1.1, swht=1.1, dwht=1.1, wwht=1.1, rye=1.1, trit=1.1, grsg=1., sghy=1.1, pmil=.95, rice=1.15, cana=1.025, canp=1.025, sunf=1.025, flax=1.05, pnut=1.1,
           alfa=1.15, berm=.95, past=.9, spas=.9, wpas=.9, ryeg=1., clva=1.1, clvr=1.1, clvs=1.1, sgbt=1.15, pota=1.1, spot=1.1, crrt=.95, cabg=.95, broc=.95, cauf=.95, celr=.95, lett=.9, spin=.9, radi=.85, onio=.95, garl=.9, toma=1.1, pepr=1., eggp=1., cucm=.95, cant=.75, wmel=.95, hmel=1.,
           strw=.8, grap=.8, sugc=1.2, appl=.9, almd=.85, waln=1.05, oliv=.65, peas=1.1, fpea=1.1, lent=1.05, lima=1.1, ptbn=1.1, grbn=1., mung=1., cwps=1., mint=1.1, coff=.9, bana=1.1, cass=1.)
EVERGREEN = {"oran", "oliv", "cash", "bana", "coct", "coco", "coff", "oilp", "papa", "pinp", "plan"}
ORCHARD = EVERGREEN | {"orcd", "almd", "appl", "waln"}
NOT_CROPS = {"frsd", "frse", "frst", "rngb", "rnge", "riwf", "riwn", "rubr", "euca", "mesq", "mapl", "oak", "pine", "popl", "will", "aspr", "wetw", "wetf", "wetm", "wetn", "cocb", "part", "grar"}      # for these, use cover_to
DATES = {k: ("10-15", "06-10") for k in ("wwht", "wbar", "rye", "trit")} | dict(ryeg=("10-01", "05-01"))      # sown in fall
SOWN = dict(warm_annual="05-01", cold_annual="03-15")
OWN = ("name", "plant", "harvest", "kcb", "root_depth_m", "lai")

def table():
    """The crops of the pick list: [dict(name, description, type, root_depth_m, lai, days, plant, harvest, kcb, from_), ...], by description."""
    L = [l.split() for l in FILE.read_text().splitlines()[1:] if l.strip()]; h = L[0]; out = []
    for l in L[1:]:
        r = dict(zip(h, l)); k = r["name"]
        if k in NOT_CROPS: continue
        t = r["plnt_typ"].removesuffix("_tuber"); q = {n: float(r[n]) for n in ("lai_pot", "frac_hu1", "lai_max1", "frac_hu2", "lai_max2", "hu_lai_decl", "tmp_base", "lai_min")}; days = int(float(r["days_mat"])); p = e = None
        if t != "perennial" or k == "cabg":
            t = "cold_annual" if k == "cabg" else t; p, e = DATES.get(k, (SOWN[t], None))                    # SWAT+ lists cabbage as a perennial with 90 days to maturity
            if e is None: d = dt.date(2023, *map(int, p.split("-"))) + dt.timedelta(days or 110); e = f"{d:%m-%d}"
        out.append(dict(name=k, description=" ".join(l[len(h) - 1:]).replace("_", " "), type=t, root_depth_m=float(r["rt_dp_max"]), lai=q["lai_pot"], plant=p, harvest=e, kcb=KCB.get(k), curve=q))
    return sorted(out, key=lambda r: r["description"].lower())

def show(log=print):
    """Prints the pick list."""
    log(f"{'No.':>4s}  {'name':6s}{'crop':34s}{'roots, m':>9s}{'LAI':>6s}  {'planted':9s}{'harvest':9s}{'peak demand / reference':s}")
    for n, r in enumerate(table(), 1): log(f"{n:4d}  {r['name']:6s}{r['description'][:33]:34s}{r['root_depth_m']:9.1f}{r['lai']:6.1f}  {r['plant'] or 'lasting':9s}{r['harvest'] or '':9s}" + (f"{r['kcb']:.2f} FAO-56" if r["kcb"] else f"{min(1., r['lai'] / 3):.2f} SWAT rule"))

def pick(title="Crop"):
    """Asks for a crop: a pick list in QGIS, a number or name elsewhere. Returns its name."""
    T = table(); L = [f"{r['description']} ({r['name']})" for r in T]
    try:
        from qgis.PyQt.QtWidgets import QApplication, QInputDialog
        if QApplication.instance() is not None:
            s, ok = QInputDialog.getItem(None, title, "Crop, from the plant database of SWAT+:", L, next((i for i, r in enumerate(T) if r["name"] == "corn"), 0), False)
            if not ok: raise ValueError("No crop was chosen")
            return T[L.index(s)]["name"]
    except ImportError: pass
    show(); s = input(f"{title}: number or name of the crop: ").strip(); return T[int(s) - 1]["name"] if s.isdigit() and 0 < int(s) <= len(T) else find(s)["name"]

def find(crop):
    """One crop with your own values in it."""
    q = dict(crop) if isinstance(crop, dict) else dict(name=crop); bad = set(q) - set(OWN)
    if bad: raise ValueError(f"crop does not know {', '.join(sorted(bad))}. It knows {', '.join(OWN)}")
    s = str(q.pop("name", "")).strip().lower().replace("_", " "); T = table(); r = next((r for r in T if s in (r["name"], r["description"].lower())), None)
    if r is None: near = [f"{r['name']} ({r['description']})" for r in T if s and s in r["description"].lower()]; raise ValueError(f"'{s}' is not in the pick list of crops" + (f". Did you mean {', '.join(near[:6])}?" if near else ". vs3dt_crops.show() prints the list"))
    r = {**r, **q}
    if r["type"] != "perennial":
        for k in ("plant", "harvest"):
            try: dt.date(2023, *map(int, str(r[k]).split("-")))
            except (ValueError, TypeError): raise ValueError(f"{r['name']}: write the {k} date as month-day, such as 04-15") from None
        if r["plant"] == r["harvest"]: raise ValueError(f"{r['name']}: the crop is planted and harvested on the same day")
    if not (0 < r["root_depth_m"] < 60 and 0 < r["lai"] <= 12 and (r["kcb"] is None or 0 < r["kcb"] < 2)): raise ValueError(f"{r['name']}: check the numbers of the crop")
    return r

def peak(r): return r["kcb"] if r["kcb"] else min(1., r["lai"] / 3)
def land(r):
    """The crop as a kind of land cover for vs3dt_scenario: its values at full growth."""
    return dict(code=41 if r["name"] in ORCHARD else 81 if r["type"] == "perennial" else 82, root_depth_m=r["root_depth_m"], canopy_mm=.2 * r["lai"], plant_cover=peak(r) / (peak(r) + .3), crop_factor=peak(r) + .3)      # .3 for the soil only gives the factors of the season something to multiply

def leaf_area(r, dates, tmean):
    """Leaf area index on each of the dates, by the heat units of SWAT. tmean = mean temperature of these days."""
    c = r["curve"]; dates = list(dates); known = dict(zip(dates, map(float, tmean))); doy = np.array([min(365, d.timetuple().tm_yday) for d in dates]); u = np.unique(doy); mean = np.array([np.mean(np.asarray(tmean)[doy == k]) for k in u]); year = np.interp(np.arange(1, 366), u, mean, period=365)
    T = lambda d: known.get(d, year[min(365, d.timetuple().tm_yday) - 1]); out = np.zeros(len(dates))              # days outside the dates take the mean of their day of the year
    if r["name"] in EVERGREEN: return np.full(len(dates), r["lai"])
    f1, l1, f2, l2 = c["frac_hu1"], c["lai_max1"], c["frac_hu2"], c["lai_max2"]; g = lambda f, l: math.log(f / l - f); b = (g(f1, l1) - g(f2, l2)) / (f2 - f1); a = g(f1, l1) + b * f1; at = {d: i for i, d in enumerate(dates)}
    def grow(D, lasting=False):
        h = np.array([max(0., T(d) - c["tmp_base"]) for d in D]); n = h[:120].sum() if lasting else h.sum(); top = c["hu_lai_decl"]; f = np.cumsum(h) / n if n > 0 else np.arange(1, len(D) + 1) / len(D); f = np.minimum(f, top if lasting else 1.); up = f / (f + np.exp(a - b * f)); peak_ = top / (top + math.exp(a - b * top)) if top < 1 else 1.
        L = r["lai"] * np.where((f > top) & (top < 1), peak_ * (1 - f) / max(1 - top, 1e-9), up)
        for d, x in zip(D, L):
            if d in at: out[at[d]] = max(out[at[d]], x)
    for y in range(dates[0].year - 1, dates[-1].year + 1):
        if r["type"] == "perennial":                       # green while the mean of 30 days is above the base temperature
            D = [dt.date(y, 1, 1) + dt.timedelta(i) for i in range(365)]; t = np.array([T(d) for d in D]); m = np.convolve(np.r_[t[-15:], t, t[:15]], np.ones(31) / 31, "valid"); on = np.flatnonzero(m > c["tmp_base"]); len(on) and grow(D[on[0]:on[-1] + 1], True)
        else:
            p, e = (dt.date(y, *map(int, r[k].split("-"))) for k in ("plant", "harvest"))
            if e <= p: e = dt.date(y + 1, *map(int, r["harvest"].split("-")))
            grow([p + dt.timedelta(i) for i in range((e - p).days)])
    return np.maximum(out, c["lai_min"] if r["type"] == "perennial" else 0.)

def demand(r, lai):
    """Demand of the plants and of the soil as shares of the reference evapotranspiration."""
    return peak(r) * np.minimum(1., lai / 3) / min(1., r["lai"] / 3), np.exp(-.65 * lai)
