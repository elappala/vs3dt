"""Calibration of a finished VS3DT run against USGS stream gauges, and the uncertainty that the soils and the rocks leave in it.

Works on a run folder of the notebook or the plugin that has the gauges of the USGS in it (gauges.json). It never changes that folder except for the new folder
calibration in it; trials run in a folder of their own.

    import vs3dt_calibrate as vc
    case = vc.Case("runs/my_area")
    best = vc.calibrate(case, fit=(2024, 2025), check=(2026, 2026))
    vc.uncertainty(case, best["factors"], n=32, fit=(2024, 2025))

Each factor multiplies the values that the sources gave: et (demand for evapotranspiration), roots (rooting depth), soil_k and rock_k (conductivity of the soil and
of the layers below it), rock_por (porosity of the layers below the soil), land_n and stream_n (Manning roughness).

With water quality in the run, samples in data/quality/samples.csv can be fitted too, alone or with the flow (what = "quality" or "both"). The factors for it are
k_bod and k_denit (loss of BOD and of nitrate), sod and soil_o2 (oxygen that the stream bed and the soil use), reaeration, and no3_load, cl_load and bod_load (what the land adds).
A run without a USGS gauge can be calibrated to samples alone."""
import csv, datetime as dt, json, math, os, re, shutil, time
from pathlib import Path
import numpy as np
import vs3dt_tools as v, vs3dt_sources as vs, vs3dt_quality as wq
from vs3dt_stop import check, pool

FLOW = ("et", "roots", "soil_k", "rock_k", "rock_por", "land_n", "stream_n")
QUALITY = dict(k_bod=("bod", "do"), k_denit=("no3",), sod=("do",), reaeration=("do",), soil_o2=("do", "no3"), no3_load=("no3",), cl_load=("cl",), bod_load=("bod", "do"))         # factor: the constituents that show it
FACTORS = FLOW + tuple(QUALITY)
LIMITS = dict(et=(.5, 1.2), roots=(.3, 1.5), soil_k=(.1, 10.), rock_k=(.01, 100.), rock_por=(.6, 1.8), land_n=(.3, 10.), stream_n=(.5, 10.), k_bod=(.1, 10.), k_denit=(.05, 20.), sod=(.1, 8.), reaeration=(.3, 3.), soil_o2=(.05, 10.), no3_load=(.05, 10.), cl_load=(.05, 20.), bod_load=(.05, 20.))
STEP = dict(et=1.08, roots=1.4, soil_k=2., rock_k=2., rock_por=1.25, land_n=1.7, stream_n=1.6, k_bod=1.8, k_denit=2.2, sod=1.8, reaeration=1.4, soil_o2=2., no3_load=1.8, cl_load=1.8, bod_load=2.)
Z90 = 3.29                                                 # width of the middle 90 % of a normal distribution, in standard deviations

def case_rock(case, factor):
    """Factor on the conductivity of every cell below the soil, inside the range of its rock type."""
    g = case.setup.get("geology")
    if not isinstance(g, dict): return np.full(case.nz * case.n, float(factor))
    if not hasattr(case, "rocks"):
        g = {k: str(case.folder / q) if k in ("table", "map", "bedrock") and q and not os.path.isabs(q) else q for k, q in g.items()}; case.rocks = vs.geology_cells(g, case.x, case.y, case.top, case.dz, case.crs, case.soil_depth); case.table = g["table"]
    return np.broadcast_to(vs.rock_factor(case.rocks, case.table, float(factor))[0], (case.nz, case.n)).ravel()

def score(model, seen):
    """What the search makes as large as it can: the mean of the Kling-Gupta efficiency of the flow and of its square root, which gives low flows more weight."""
    a, b = vs.fit(model, seen), vs.fit(np.sqrt(np.maximum(model, 0)), np.sqrt(np.maximum(seen, 0))); return -9. if a is None or b is None else .5 * (a["kge"] + b["kge"])

def bare(d, setup):
    """What gauges.json would hold, for a run without gauges."""
    c, z = json.loads((d / "columns.json").read_text(encoding="utf-8")), np.load(d / "columns.npz"); return dict(area_m2=float((z["area"] * z["inside"]).sum()), start=c["start"], soil_depth_m=setup.get("soil_depth_m", 2.), x=z["x"].tolist(), y=z["y"].tolist(), crs=c["crs"], gauges=[], calibration=c.get("calibration") or {})
class Case:
    """A finished or written run: its arrays, its gauges and their measured flow, and its water quality samples."""
    def __init__(self, folder, exe=None, need=True):
        """need=False: also a run without a gauge and without samples, for the advice on new data."""
        self.folder = d = Path(folder).resolve(); self.exe = Path(exe or v.EXE); t = (d / "model.inp").read_text(); g = lambda k: re.search(rf"^ *{k} *= *(.*)$", t, re.M)
        self.text, self.dz = t, np.array([float(q) for q in g("dz")[1].replace(",", " ").split()]); self.nz = len(self.dz); self.tmax = float(g("tmax")[1]); a = np.fromfile(d / "top.bin", "<f8"); self.n = a.size; self.setup = json.loads((d / "setup.json").read_text()) if (d / "setup.json").exists() else {}
        c = json.loads((d / "gauges.json").read_text()) if need or (d / "gauges.json").exists() else bare(d, self.setup); self.area, self.start, self.soil_depth = c["area_m2"], vs.day(c["start"]), c["soil_depth_m"]; self.x, self.y, self.top = np.array(c["x"]), np.array(c["y"]), a; self.crs = c["crs"]; self.now = {**dict.fromkeys(FACTORS, 1.), **c.get("calibration", {})}
        self.deep = np.cumsum(self.dz) - self.dz / 2 > self.soil_depth; self.sites = []
        for q in c["gauges"]:
            D, f = [], []
            for r in vs.read_table(d / "data/gauges" / f"{q['site']}.csv"): D.append(vs.day(str(r["date"]))); f.append(float(r["flow_m3_s"]) if r["flow_m3_s"] not in ("", None) else np.nan)
            m = dict(zip(D, f)); self.sites.append(dict(q, seen=np.array([m.get(self.start + dt.timedelta(i), np.nan) for i in range(int(self.tmax))])))
        f = d / "data/quality/samples.csv"; self.places = wq.stations(d)["places"]; self.samples = vs.read_table(f) if f.exists() and self.places and re.search(r"^&quality\b", t, re.M) else []; self.weight = 0. if not self.samples else 1. if not self.sites else .5
        if need and not self.sites and not self.samples: raise ValueError("This run has neither a USGS gauge nor water quality samples in it")
        self.years = np.array([(self.start + dt.timedelta(i)).year for i in range(int(self.tmax))]); self.out = d / "calibration"; self.out.mkdir(exist_ok=True)

    def read(self, name): return np.fromfile(self.folder / f"{name}.bin", "<f8")

    def write(self, to, factors, draw=None, quick=True, until=None):
        """A copy of the run with other factors. draw = {name: array of factors, or of additions for n}, from spread(). until = last day, if not the whole run."""
        to = Path(to); shutil.rmtree(to, ignore_errors=True); to.mkdir(parents=True); f = {k: float(factors.get(k, self.now[k])) / self.now[k] for k in FACTORS}; deep = np.repeat(self.deep, self.n); draw = draw or {}
        new = dict(ksat=np.where(deep, case_rock(self, factors.get("rock_k", self.now["rock_k"])) / case_rock(self, self.now["rock_k"]), f["soil_k"]) * draw.get("k", 1.), por=np.where(deep, f["rock_por"], 1.), pet_factor=f["et"], pev_factor=f["et"], roots=f["roots"], manning=f["land_n"], alpha=draw.get("alpha", 1.), no3_land=f["no3_load"], cl_land=f["cl_load"], bod_land=f["bod_load"])
        for q in self.folder.iterdir():
            if q.suffix == ".bin" or q.suffix == ".txt" or q.name == "grid.vor":
                if q.stem in new or q.stem in ("n", "thr"): shutil.copyfile(q, to / q.name)
                else:
                    try: os.link(q, to / q.name)
                    except OSError: shutil.copyfile(q, to / q.name)
        put = lambda n, a: np.asarray(a, "<f8").tofile(to / f"{n}.bin")
        for n, k in new.items():
            if (to / f"{n}.bin").exists() and np.any(np.asarray(k) != 1): put(n, self.read(n) * k)
        por = np.clip(self.read("por") * new["por"] * draw.get("por", 1.), .02, .75); put("por", por); put("thr", np.minimum(self.read("thr"), .8 * por)); put("n", np.maximum(self.read("n") + draw.get("n", 0.), min(1.1, self.read("n").min())))
        t = re.sub(r"(channel_manning *= *)(\S+)", lambda m: f"{m[1]}{float(m[2]) * f['stream_n']:.6g}", self.text)
        for n, k in dict(k_bod_soil="k_bod", k_bod_water="k_bod", k_denit_soil="k_denit", v_denit_water="k_denit", sod="sod", soil_o2="soil_o2", reaeration="reaeration").items(): t = re.sub(rf"^( *{n} *= *)(\S+)", lambda m: f"{m[1]}{float(m[2]) * f[k]:.6g}", t, flags=re.M)
        if quick: t = t.replace("dtmax = 0.25", "dtmax = 0.5").replace("  dt0 = 0.01\n", "  dt0 = 0.05\n")          # a longer largest time step
        end = min(self.tmax, until or self.tmax); t = re.sub(r"^ *tmax *= *.*$", f"  tmax = {end:g}", t, flags=re.M); (to / "model.inp").write_text(re.sub(r"^ *tout *= *.*$", f"  tout = {end:g}", t, flags=re.M)); return to

    def flows(self, run):
        """Daily flow at each gauge, m3/s, in a finished trial, NaN after its end."""
        if not self.sites: return []
        Q = v.read_csv(Path(run) / "model_streamflow.csv"); t = Q["time"]; h = np.diff(np.r_[t[0], t]); h[0] = v.read_csv(Path(run) / "model_cycle.csv")["dt"][1]; ok = t > 1e-9
        def full(q): a = np.full(len(self.years), np.nan); n = min(len(a), len(q)); a[:n] = q[:n]; return a
        return [full(v.daily(t[ok], Q[s["column"]][ok], h[ok])[1] / 86400) for s in self.sites]

    def water(self, run, years=None):
        """Parts of the water balance of the run, mm a year."""
        since = 0. if years is None else float(np.flatnonzero(self.years >= years[0])[0]); until = None if years is None else float(np.flatnonzero(self.years <= years[1])[-1] + 1); c = v.cycle(Path(run) / "model", self.area, since=since, until=until); k = 365.25 / c["days"]; q, s = c["fluxes"], c["stores"]
        return dict(rain=q["precipitation"] * k, evapotranspiration=sum(q[n] for n in ("canopy_evap", "soil_evap", "open_water_evap", "transpiration")) * k, streamflow=q["stream_outflow"] * k, recharge=q["recharge"] * k, storage_gain=sum(s.values()) * k)

    def pick(self, years): return (self.years >= years[0]) & (self.years <= years[1])

def trials(case, todo, fit, checks=None, parallel=None, keep=False, log=print, quick=True, weight=None):
    """Runs trials side by side, one core each. todo = [(name, factors[, draw]), ...]. Returns a list of results in the same order; adds them to calibration/trials.csv.
    weight = share of the water quality in the score, 0 to 1. None = half, or all of it without a gauge."""
    weight = case.weight if weight is None else weight
    parallel = parallel or max(1, (os.cpu_count() or 2) - 2); exe = case.exe.with_name("vs3dt_serial" + case.exe.suffix); exe = exe if exe.exists() else case.exe; k = case.pick(fit); kc = case.pick(checks) if checks else None; until = float(np.flatnonzero(case.years <= max(fit[1], checks[1] if checks else 0))[-1] + 1)     # no need to run on after the last year that is judged
    def one(a):
        name, f = a[:2]; d = case.out / "trials" / name; t = time.time(); r = dict(name=name, factors={q: float(f.get(q, case.now[q])) for q in FACTORS})
        try:
            case.write(d, f, a[2] if len(a) > 2 else None, quick, until); v.run(d / "model.inp", 1, 1, exe)
            q = case.flows(d); s1 = score(q[0][k], case.sites[0]["seen"][k]) if q else 0.; s2 = 0.
            if case.samples and (weight > 0 or not q): P = wq.pairs(d, case.samples, case.places, case.folder); s2 = wq.score(P, fit); s2 = -9. if s2 is None else s2; r["quality"] = dict(fit=wq.fit(P, fit), check=wq.fit(P, checks) if checks else {}); r["pairs"] = P
            r.update(flow=q, water=case.water(d, fit), score=(1 - weight) * s1 + weight * s2, fits={s["site"]: dict(fit=vs.fit(x[k], s["seen"][k]), check=vs.fit(x[kc], s["seen"][kc]) if checks else None) for s, x in zip(case.sites, q)})
        except RuntimeError as e: r.update(score=-9., error=str(e)[-300:])
        r["seconds"] = round(time.time() - t); m = r.get("fits", {}).get(case.sites[0]["site"], {}).get("fit") if case.sites else None; w = r.get("quality", {}).get("fit")
        log(f"  {name:14s} " + (f"score {r['score']:6.3f}, KGE {m['kge']:.2f}, volume {m['volume']:.2f}, low flows {m['log_nse']:.2f}; " if m else f"score {r['score']:6.3f}; " if w else f"stopped: {r.get('error', '')[:120]}; ") + (", ".join(f"{q} error {x['error']:.2g} mg/L" for q, x in w.items()) + "; " if w else "") + ", ".join(f"{q} {x:.3g}" for q, x in r["factors"].items() if x != 1))
        if not keep: shutil.rmtree(d, ignore_errors=True)
        return r
    with pool(parallel) as ex: R = list(ex.map(one, todo))
    f = case.out / "trials.csv"; rows = vs.read_table(f) if f.exists() else []
    for r in R: rows.append(dict(name=r["name"], score=round(r["score"], 4), **{q: round(x, 5) for q, x in r["factors"].items()}, **{f"{s}_{p}_{q}": round(z[q], 3) for s, w in r.get("fits", {}).items() for p, z in w.items() if z for q in ("kge", "nse", "log_nse", "volume")}, **{q: round(x, 1) for q, x in r.get("water", {}).items()}, **{f"{q}_error": round(x["error"], 4) for q, x in r.get("quality", {}).get("fit", {}).items()}, seconds=r["seconds"]))
    vs.write_table(f, rows); return R

def limits(case, soil=True):
    """Range of each factor. The conductivity of the soil stays inside the 5 and 95 % values of POLARIS, as a median over the area.
    The rock may get a factor of 0.01 to 100, but each unit stays between its k_low and k_high (rock_factor)."""
    L = {k: tuple(q) for k, q in LIMITS.items()}; s = spread(case) if soil else None      # the spread of POLARIS is read from the internet
    if s: L["soil_k"] = tuple(round(float(np.exp(q * Z90 / 2 * np.median(s["ln_k"][~case.deep]))), 3) for q in (-1, 1))
    return L

def calibrate(case, fit, check=None, start=None, rounds=3, parallel=None, only=None, log=print, what=None):
    """what = "flow", "quality" or "both"; None = all that the run has data for. Pattern search. Each round tries every factor a step up and a step down, then the steps that helped, all together and the best three; the steps get smaller when
    a round brings little. The gauge with the largest basin is fitted; the other gauges, and the years of check, only judge the result."""
    what = what or ("both" if case.sites and case.samples else "quality" if case.samples else "flow")
    if what != "quality" and not case.sites: raise ValueError("This run has no USGS gauge in it, so only its water quality can be fitted")
    if what != "flow" and not case.samples: raise ValueError("This run has no water quality samples at its places and in its days, so only its flow can be fitted")
    seen = {r["constituent"] for r in case.samples if fit[0] <= int(str(r["date"])[:4]) <= fit[1]}; weight = dict(flow=0., quality=1., both=.5)[what]
    if what != "flow" and not seen: raise ValueError(f"No water quality sample is from the years {fit[0]} to {fit[1]}")
    only = only or (FLOW if what != "quality" else ()) + (tuple(k for k, q in QUALITY.items() if seen & set(q)) if what != "flow" else ())
    L = limits(case, "soil_k" in only); now = {**case.now, **(start or {})}; clip = lambda f: {k: float(np.clip(q, *L[k])) for k, q in f.items()}; now = clip(now); step = {k: math.log(q) for k, q in STEP.items()}; log("Fit to " + " and ".join(([case.sites[0]["site"]] if what != "quality" else []) + (["the samples of " + ", ".join(sorted(seen))] if what != "flow" else [])) + f" in {fit[0]}-{fit[1]}; ranges: " + ", ".join(f"{k} {a:.3g}-{b:.3g}" for k, (a, b) in L.items() if k in only))
    best = None
    for r in range(1, rounds + 1):
        T = [(f"r{r}_{k}_{'up' if s > 0 else 'down'}", clip({**now, k: now[k] * math.exp(s * step[k])})) for k in only for s in (1, -1)]; T = [q for q in T if q[1] != now]; R = trials(case, ([] if best else [("start", now)]) + T, fit, check, parallel, log=log, weight=weight); up = {}          # the start runs beside the first round
        if best is None: best = R.pop(0)
        for q in R:
            k = next(n for n in only if q["name"].startswith(f"r{r}_{n}_"))
            if q["score"] > best["score"] and q["score"] > up.get(k, best)["score"]: up[k] = q
        w = sorted(up, key=lambda k: -up[k]["score"]); C = []
        for n, m in (("best2", 2), ("best3", 3), ("all", len(w))):
            if m <= len(w) and m > 1 and not any(len(w[:m]) == len(c[2]) for c in C): C.append((f"r{r}_{n}", {**now, **{k: up[k]["factors"][k] for k in w[:m]}}, w[:m]))
        R += trials(case, [c[:2] for c in C], fit, check, parallel, log=log, weight=weight) if C else []; q = max(R, key=lambda q: q["score"]); gain = q["score"] - best["score"]
        if gain > 0: best, now = q, q["factors"]
        log(f"Round {r}: score {best['score']:.3f}")
        if gain < .02: step = {k: s / 2 for k, s in step.items()}
        elif best["score"] < .5: step = {k: s * 1.7 for k, s in step.items()}        # still far away: longer steps
    if best["score"] < .5: log("The model does not follow the measurements well yet. Calibrate again from here (start = best['factors']), or look for something that is missing in it")
    best["years"], best["what"] = list(fit), what; save(case, "best", best); return best

def save(case, name, r):
    (case.out / f"{name}.json").write_text(json.dumps({k: q for k, q in r.items() if k not in ("flow", "pairs")}, indent=1)); r.get("pairs") and vs.write_table(case.out / f"{name}_quality.csv", [dict(p, model=round(p["model"], 4)) for p in r["pairs"]])
    if not r["flow"]: return
    D = [case.start + dt.timedelta(i) for i in range(len(r["flow"][0]))]
    vs.write_table(case.out / f"{name}_flow.csv", [dict(date=str(d), **{f"model_{s['site']}": round(float(q[i]), 4) for s, q in zip(case.sites, r["flow"])}, **{f"seen_{s['site']}": "" if not np.isfinite(s["seen"][i]) else round(float(s["seen"][i]), 4) for s in case.sites}) for i, d in enumerate(D)])

# ------------------------------------------------------------------ uncertainty
def spread(case):
    """Standard deviations of the inputs in every cell, [layer, column]: ln K, ln alpha, n and ln porosity. Soil: from the 5 and 95 % maps of POLARIS. Rock: from
    k_low and k_high of geology_units.csv, which are one standard deviation below and above the mean of the rock type. Kept in calibration/spread.npz."""
    f = case.out / "spread.npz"
    if f.exists(): z = np.load(f); return {k: z[k] if k != "rock" else bool(z[k]) for k in z.files}
    from scipy.spatial import cKDTree
    c = 100.; b = (math.floor(case.x.min() / c) * c - c, math.floor(case.y.min() / c) * c - c, math.ceil(case.x.max() / c) * c + c, math.ceil(case.y.max() / c) * c + c); s = (int(round((b[3] - b[1]) / c)), int(round((b[2] - b[0]) / c))); X, Y = np.meshgrid(b[0] + (np.arange(s[1]) + .5) * c, b[1] + (np.arange(s[0]) + .5) * c)
    own = cKDTree(np.c_[case.x, case.y]).query(np.c_[X.ravel(), Y.ravel()])[1]; m = np.bincount(own, minlength=case.n); mid = (((case.y - b[1]) / c).astype(int) * s[1] + ((case.x - b[0]) / c).astype(int)); mean = lambda a: np.where(m > 0, np.bincount(own, a.ravel(), case.n) / np.maximum(m, 1), a.ravel()[mid]); lay = {}
    for q in ("p5", "p95"):
        raw = v.polaris_download(b, case.crs, s, cache=case.out / f"polaris_{q}.npz", stat=q); raw["n"] = np.maximum(raw["n"], 1.05); lay[q] = v.polaris_layers({k: np.array([mean(a) for a in A])[:, None] for k, A in raw.items()}, case.dz)
    d = lambda k, log, top: np.clip(((np.log(lay["p95"][k]) - np.log(lay["p5"][k])) if log else lay["p95"][k] - lay["p5"][k]).reshape(case.nz, case.n) / Z90, 0, top); out = dict(ln_k=d("ksat", True, 1.5), ln_alpha=d("alpha", True, 1.), n=d("n", False, .3), ln_por=d("por", True, .25)); g = case.setup.get("geology"); rock = False          # the maps of the 5 % values have gaps with values that are too low
    if isinstance(g, dict) and case.deep.any():
        g = {k: str(case.folder / q) if k in ("table", "map", "bedrock") and q and not os.path.isabs(q) else q for k, q in g.items()}; S = case.rocks = vs.geology_cells(g, case.x, case.y, case.top, case.dz, case.crs, case.soil_depth); case.table = g["table"]; W = sum(S.values()); u = vs.rock_factor(S, g["table"])[1]; out["ln_k"] = u + (1 - W) * out["ln_k"]; rock = True
        for k in ("ln_alpha", "n", "ln_por"): out[k] = out[k] * (1 - W)
    np.savez_compressed(f, **out, rock=rock); return dict(out, rock=rock)

def draws(case, n, seed=1):
    """n sets of properties by Latin hypercube sampling. One random number moves a property up or down over the whole watershed, by its own standard deviation in
    each cell; that is the widest case, since errors that differ from place to place would cancel in part. The soil stays inside the 5 and 95 % maps
    of POLARIS, the rock between k_low and k_high. Conductivities are factors on the values of the sources, not on the calibrated ones."""
    from statistics import NormalDist
    g, s, N = np.random.default_rng(seed), spread(case), NormalDist(); names = ("soil K", "soil alpha", "soil n", "soil porosity") + (("rock K",) if s["rock"] else ()); deep = case.deep[:, None]
    U = np.array([(g.permutation(n) + g.random(n)) / n for _ in names]).T; cut = [N.cdf(1.) if q == "rock K" else .95 for q in names]; Z = np.array([[N.inv_cdf(1 - c + (2 * c - 1) * u) for u, c in zip(r, cut)] for r in U]); out = []
    for z in Z: q = dict(zip(names, z)); out.append((q, dict(k=np.exp(s["ln_k"] * np.where(deep, q.get("rock K", q["soil K"]), q["soil K"])).ravel(), alpha=np.exp(s["ln_alpha"] * q["soil alpha"]).ravel(), n=(s["n"] * q["soil n"]).ravel(), por=np.exp(s["ln_por"] * q["soil porosity"]).ravel())))
    return names, out

def uncertainty(case, factors, fit, check=None, n=32, seed=1, parallel=None, least=None, log=print):
    """Runs n draws of the soil and rock properties; the other factors stay as calibrated. Two bands come out: of all draws (what the soil and rock data alone leave open), and of the draws that still fit the
    gauge, with a Kling-Gupta efficiency of at least `least` (by default 0.2 below the calibrated model, and never below 0.3). Writes draws.csv, bands.csv, balance.csv and importance.csv."""
    if not case.sites: raise ValueError("The uncertainty needs a USGS gauge in the run, because the draws are judged by measured streamflow")
    names, D = draws(case, n, seed); R = trials(case, [("calibrated", factors)] + [(f"draw{i + 1:03d}", {**factors, "soil_k": 1., **({"rock_k": 1.} if "rock K" in names else {})}, d) for i, (_, d) in enumerate(D)], fit, check, parallel, log=log, weight=0.); base, R = R[0], R[1:]; ok = [i for i, r in enumerate(R) if "flow" in r]; site = case.sites[0]["site"]
    if "flow" not in base or len(ok) < 5: raise RuntimeError("Too few runs finished for an analysis")
    kge = np.array([R[i]["fits"][site]["fit"]["kge"] for i in ok]); least = max(.3, base["fits"][site]["fit"]["kge"] - .2) if least is None else least; good = kge >= least; Z = np.array([[D[i][0][q] for q in names] for i in ok]); out = dict(names=names, base=base, runs=len(ok), good=int(good.sum()), least=float(least), bands={}, balance={}, importance={})
    rows = []
    for g, s in enumerate(case.sites):
        F = np.array([R[i]["flow"][g] for i in ok]); B = dict(all=np.quantile(F, (.05, .5, .95), axis=0), good=np.quantile(F[good], (.05, .5, .95), axis=0) if good.sum() >= 3 else None); o = s["seen"][:F.shape[1]]; k = np.isfinite(o) & case.pick(fit)[:F.shape[1]]; out["bands"][s["site"]] = dict(B, inside={q: float(((o >= b[0]) & (o <= b[2]))[k].mean()) for q, b in B.items() if b is not None})
        rows.append({f"{s['site']}_{q}_{p}": b[j] for q, b in B.items() if b is not None for j, p in enumerate(("p5", "p50", "p95"))})
    keys = {k: a for r in rows for k, a in r.items()}; vs.write_table(case.out / "bands.csv", [dict(date=str(case.start + dt.timedelta(i)), **{k: round(float(a[i]), 4) for k, a in keys.items()}) for i in range(len(next(iter(keys.values()))))])
    vs.write_table(case.out / "draws.csv", [dict(draw=i + 1, **{q: round(D[i][0][q], 3) for q in names}, kge=round(float(e), 3), fits=bool(e >= least), **{q: round(x, 1) for q, x in R[i]["water"].items()}) for i, e in zip(ok, kge)])
    for q in base["water"]: a = np.array([R[i]["water"][q] for i in ok]); out["balance"][q] = dict(calibrated=base["water"][q], all=np.quantile(a, (.05, .5, .95)).tolist(), good=np.quantile(a[good], (.05, .5, .95)).tolist() if good.sum() >= 3 else None)
    vs.write_table(case.out / "balance.csv", [dict(part=q, calibrated=round(b["calibrated"], 1), **{f"{w}_{p}": round(b[w][j], 1) for w in ("all", "good") if b[w] for j, p in enumerate(("p5", "p50", "p95"))}) for q, b in out["balance"].items()])
    rank = lambda a: np.argsort(np.argsort(a, axis=0), axis=0).astype(float); low = np.array([np.quantile(R[i]["flow"][0][case.pick(fit)], .1) for i in ok]); peak = np.array([R[i]["flow"][0][case.pick(fit)].max() for i in ok])
    for t, a in (("streamflow", np.array([R[i]["water"]["streamflow"] for i in ok])), ("low flow", low), ("peak flow", peak), ("fit (KGE)", kge)):        # rank correlation of each input with each result
        out["importance"][t] = {q: float(np.corrcoef(rank(Z[:, j]), rank(a))[0, 1]) for j, q in enumerate(names)}
    vs.write_table(case.out / "importance.csv", [dict(result=t, **{q: round(x, 2) for q, x in r.items()}) for t, r in out["importance"].items()]); (case.out / "uncertainty.json").write_text(json.dumps({**{k: q for k, q in out.items() if k not in ("bands", "base")}, "factors": factors, "inside": {s: b["inside"] for s, b in out["bands"].items()}}, indent=1))
    log(f"{len(ok)} runs, {good.sum()} of them fit the gauge (KGE of at least {least:.2f})"); return out

def session(folder, fit, check=None, rounds=2, n=0, parallel=None, log=print, what=None):
    """What the window of the plugin does: a calibration (n = 0), or n draws around the last one. Returns (case, best run, uncertainty)."""
    case = Case(folder); f = case.out / "best.json"; start = json.loads(f.read_text())["factors"] if f.exists() else None          # a second calibration goes on from the first
    if not n: return case, calibrate(case, fit, check, start, rounds=rounds, parallel=parallel, log=log, what=what), None
    now = json.loads(f.read_text())["factors"] if f.exists() else case.now; return case, None, uncertainty(case, now, fit, check, n=n, parallel=parallel, log=log)

# ------------------------------------------------------------------ figures
BLUE, RED, GREY, LIGHT = "#1b6ca8", "#d1495b", "#6b6b6b", "#a9c9e3"
def plot_fit(case, r, fit, check=None):
    """Measured and calculated daily flow at every gauge, with the years used for the fit and for the check."""
    import matplotlib.pyplot as plt
    f, ax = plt.subplots(len(case.sites), 1, figsize=(11, 3. * len(case.sites)), layout="constrained", sharex=True, squeeze=False)
    for g, (a, s, q) in enumerate(zip(ax[:, 0], case.sites, r["flow"])):
        D = [case.start + dt.timedelta(i) for i in range(len(q))]; a.plot(D, s["seen"][:len(q)], color="k", lw=1.1, label="Measured (USGS)"); a.plot(D, np.maximum(q, 1e-3), color=BLUE, lw=1.1, label="VS3DT"); a.set_yscale("log"); p = s["seen"][np.isfinite(s["seen"])]; a.set_ylim(.4 * max(p.min(), .02), 1.8 * max(p.max(), np.nanmax(q))); a.set_ylabel("m³/s"); w = r["fits"][s["site"]]; a.set_title(f"{s['site']} {s['name']}, {s['area_km2'] or 0:,.0f} km²" + ("" if g == 0 else " (not used for the fit)"), fontsize=10, loc="left"); a.grid(alpha=.25)
        for y, t, c in ((fit, "Fit", "#e9f1f8"), (check, "Check", "#f6efe2")):
            m = w["fit" if t == "Fit" else "check"]
            if y and m: x0, x1 = dt.date(y[0], 1, 1), min(dt.date(y[1], 12, 31), D[-1]); a.axvspan(x0, x1, color=c, zorder=0, lw=0); a.text(x0 + (x1 - x0) / 2, .97, f"{t}: KGE {m['kge']:.2f}, volume {m['volume']:.2f}", transform=a.get_xaxis_transform(), ha="center", va="top", fontsize=8.5)
    ax[0, 0].legend(frameon=False, fontsize=8, loc="lower left", ncols=2); return f

def plot_uncertainty(case, u, fit):
    """Bands of the flow, the water balance with its range, and which input matters for what."""
    import matplotlib.pyplot as plt
    f = plt.figure(figsize=(12, 7.6), layout="constrained"); G = f.add_gridspec(2, 2, height_ratios=(1.25, 1)); a = f.add_subplot(G[0, :]); s = case.sites[0]; b = u["bands"][s["site"]]; k = case.pick(fit)[:b["all"].shape[1]]; D = np.array([case.start + dt.timedelta(i) for i in range(len(k))])[k]; lo = lambda q: np.maximum(q[k], 1e-3)
    a.fill_between(D, lo(b["all"][0]), lo(b["all"][2]), color="#dfe6ec", lw=0, label="All draws, middle 90 %")
    if b["good"] is not None: a.fill_between(D, lo(b["good"][0]), lo(b["good"][2]), color=LIGHT, lw=0, label="Draws that fit the gauge")
    a.plot(D, lo(u["base"]["flow"][0]), color=BLUE, lw=1.1, label="Calibrated"); a.plot(D, s["seen"][:len(k)][k], color="k", lw=1., label="Measured (USGS)"); p = s["seen"][np.isfinite(s["seen"])]; a.set_yscale("log"); a.set_ylim(.2 * max(p.min(), .02), 2 * p.max()); a.set_ylabel("m³/s"); a.legend(frameon=False, fontsize=8, ncols=4, loc="upper left", bbox_to_anchor=(0, -.07)); a.set_title(f"{s['site']} {s['name']}: {100 * b['inside']['all']:.0f} % of the measured days lie in the band of all draws", fontsize=10, loc="left"); a.grid(alpha=.25)
    a = f.add_subplot(G[1, 0]); N = dict(evapotranspiration="Evapotranspiration", streamflow="Streamflow", recharge="Recharge, net", storage_gain="Gain in storage")
    for i, (q, t) in enumerate(N.items()):
        w = u["balance"][q]; a.plot([w["all"][0], w["all"][2]], [i, i], color="#c3ccd4", lw=9, solid_capstyle="butt", label="All draws" if i == 0 else None); w["good"] and a.plot([w["good"][0], w["good"][2]], [i, i], color=LIGHT, lw=9, solid_capstyle="butt", label="Draws that fit" if i == 0 else None); a.plot(w["calibrated"], i, "o", color=BLUE, label="Calibrated" if i == 0 else None)
    a.set_yticks(range(len(N)), N.values()); a.invert_yaxis(); a.set_xlabel("mm a year"); a.set_title("Water balance, middle 90 %", fontsize=10, loc="left"); a.legend(frameon=False, fontsize=8); a.grid(axis="x", alpha=.25)
    a = f.add_subplot(G[1, 1]); M = np.array([[r[q] for q in u["names"]] for r in u["importance"].values()]); m = a.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto"); a.set_xticks(range(len(u["names"])), [q[0].upper() + q[1:] for q in u["names"]], fontsize=8); a.set_yticks(range(len(M)), [q[0].upper() + q[1:] for q in u["importance"]]); [a.text(j, i, f"{x:.2f}", ha="center", va="center", fontsize=8, color="w" if abs(x) > .6 else "k") for (i, j), x in np.ndenumerate(M)]; f.colorbar(m, ax=a, shrink=.8); a.set_title("Rank correlation of each input with each result", fontsize=10, loc="left"); return f


def plot_quality(case, r):
    """The samples against the best trial, for the years of the fit and of the check."""
    import matplotlib.pyplot as plt
    P = r.get("pairs") or []; keys = [k for k in wq.KEYS if any(p["constituent"] == k for p in P)]
    if not keys: return None
    f, ax = plt.subplots(1, len(keys), figsize=(3.6 * len(keys), 3.7), layout="constrained", squeeze=False)
    for a, k in zip(ax[0], keys):
        q = [p for p in P if p["constituent"] == k]; e = 1.05 * max(max(p["sample"] for p in q), float(np.quantile([p["model"] for p in q], .95)), 1e-3); a.plot([0, e], [0, e], color="0.6", lw=.8)
        for t, c, y in (("fit", BLUE, None), ("check", RED, None)):
            m = r["quality"][t].get(k)
            if m: a.plot([], [], "o", ms=4, color=c, label=f"{t}: {m['n']} samples, error {m['error']:.2g} mg/L")
        years = r.get("years"); a.scatter([p["sample"] for p in q], [p["model"] for p in q], s=14, color=[BLUE if not years or years[0] <= int(p["date"][:4]) <= years[1] else RED for p in q], alpha=.8); a.set(xlim=(0, e), ylim=(0, e), xlabel="Sample, mg/L", ylabel="VS3DT, mg/L"); a.set_title(wq.NAMES[k], fontsize=10, loc="left"); a.legend(frameon=False, fontsize=7, loc="upper left"); a.grid(alpha=.25)
    return f
