"""Which new data would improve the calibration of a VS3DT run most: where, what, how to measure it and when.

    import vs3dt_advice as va
    r = va.recommend("runs/my_area", n=10)

How it works. The model runs once as it is, and once or twice more for each uncertain input: with that input a step up, and a step down. The change of the results in
every column gives the sensitivity of each measurement that could be made there. The inputs start with the uncertainty that their sources leave (POLARIS, the range of each rock
unit, the ranges of the calibration), and the streamflow and samples that the run already has make it smaller. Then each possible measurement is judged by how much it would
lower what is left of the uncertainty (Bayes' rule for a linear model, as in the data worth of PREDUNC and OPR-PPR). The best one is taken, and the search starts again
with it in hand, so that the list holds measurements that add to each other and not ten of the same kind.

The new measurements need no values: only where they are, and how large their errors are (KINDS). What comes out is therefore a plan for the field work, not a new calibration.
The model has to be a fair picture of the area first: calibrate as far as the present data allow, and then use this."""
import datetime as dt, json, math, os, re, shutil, time
from pathlib import Path
import numpy as np
import vs3dt_calibrate as vc, vs3dt_tools as v, vs3dt_sources as vs, vs3dt_quality as wq
from vs3dt_stop import check, pool

# kind: (name, what to measure, how, error that all values of one place share, error of each value). Errors of flow and concentration are of the logarithm (0.1 = 10 %)
KINDS = dict(
    well=("Observation well", "Water level", "A well with a screen across the water table and a logger. Survey its top.", .30, .10),
    gauge=("Stream gauge", "Streamflow", "A water-level logger with a rating curve from 6 to 10 flow measurements, some of them at low flow.", .10, .15),
    moisture=("Soil moisture sensors", "Water content of the top metre", "Sensors at three or more depths in the top metre, calibrated for this soil.", .03, .02),
    et=("Evapotranspiration station", "Actual evapotranspiration", "An eddy covariance or Bowen ratio station over even land cover.", .10, .15),
    stream_sample=("Stream samples", "Water quality of the stream", "A sample each month, some at high flow, with the streamflow at the same time.", .15, .30),
    well_sample=("Well samples", "Water quality at the water table", "A sample each season from a well with a short screen at the water table, after purging.", .30, .30),
    pumping=("Pumping test", "Conductivity and storage", "Pump at a constant rate for 24 to 72 hours, with at least one observation well, and measure the recovery too.", .40, 0.),
    slug=("Slug test", "Conductivity near the well", "Rising and falling head tests, three or more in each well, with different first displacements.", .95, 0.),
    infiltration=("Infiltration tests", "Conductivity of the soil", "Ring or tension infiltrometers at about 10 spots within 50 m, and a permeameter for the deeper soil.", .45, 0.))
TESTS = ("pumping", "slug", "infiltration")                 # the errors of the tests hold the differences in conductivity from place to place inside a unit too
GOALS = dict(calibration="All uncertain inputs", streamflow="Mean streamflow", low_flow="Low streamflow", recharge="Recharge", water_table="Mean water table")
WORDS = dict(et="demand for evapotranspiration", roots="rooting depth", rock_por="porosity of the rock", land_n="roughness of the land", stream_n="roughness of the streams", k_bod="loss of BOD", k_denit="loss of nitrate", sod="oxygen use of the stream bed", reaeration="reaeration", soil_o2="oxygen use of the soil", no3_load="nitrate from the land", cl_load="chloride from the land", bod_load="BOD from the land")

class Plan:
    """The uncertain inputs of a run, with their standard deviations (of the logarithm) and the way each one changes the input files."""
    def __init__(s, case, zones=3, log=print):
        s.case = c = case; P = []; L = vc.LIMITS; sd = lambda k: math.log(L[k][1] / L[k][0]) / vc.Z90; deep = np.repeat(c.deep, c.n); s.inside = c.inside
        try: k = vc.spread(c)["ln_k"]
        except Exception as e: log(f"The spread of the soil maps could not be read ({str(e)[:80]}): a standard deviation of 0.8 of ln K is used"); k = np.full((c.nz, c.n), .8)
        z = near(c.x, c.y, min(zones, max(1, int(s.inside.sum()) // 4)), s.inside) if (~c.deep).any() else np.zeros(c.n, int); s.zone = z
        for i in range(z.max() + 1):
            if (~c.deep).any(): m = np.zeros((c.nz, c.n)); m[~c.deep] = z == i; P.append(dict(key=f"soil_k{i + 1}", name="conductivity of the soil" + (f", {side(c, z == i)}" if z.max() else ""), sd=float(np.clip(np.median(k[~c.deep][:, z == i]), .3, 1.5)), mask=m, group="soil"))
        if c.deep.any():
            vc.case_rock(c, 1.); S = getattr(c, "rocks", None)
            if S:
                names = {r["unit"]: r for r in vs.read_table(c.table)}; W = {u: np.asarray(a).reshape(c.nz, c.n) * c.deep[:, None] for u, a in S.items()}; tot = sum(a[:, s.inside].sum() for a in W.values()); W = {u: a for u, a in sorted(W.items(), key=lambda q: -q[1][:, s.inside].sum())[:5] if tot and a[:, s.inside].sum() > .02 * tot}
                for u, a in W.items(): r = names[u]; has = all(r.get(q) not in ("", None) for q in ("k_low", "k_high")); P.append(dict(key=f"rock_k{u}", name=f"conductivity of {str(r.get('name') or r.get('rock') or 'unit ' + str(u))[:60]}", sd=float(np.clip(math.log(float(r["k_high"]) / float(r["k_low"])) / 2 if has else math.log(10), .3, 2.5)), mask=a, group="rock"))
            if not any(p["group"] == "rock" for p in P): m = np.zeros((c.nz, c.n)); m[c.deep] = 1; P.append(dict(key="rock_k", name="conductivity below the soil", sd=math.log(10) / 2, mask=m, group="rock"))
        wet = re.search(r"^&quality\b", c.text, re.M)
        for q in ("et", "roots", "rock_por", "land_n", "stream_n") + (tuple(vc.QUALITY) if wet else ()):
            if q == "rock_por" and not c.deep.any(): continue
            P.append(dict(key=q, name=WORDS[q], sd=sd(q), mask=None, group="quality" if q in vc.QUALITY else "flow"))
        s.P = P
    def step(s, p): return min(p["sd"], math.log(vc.STEP["soil_k" if p["mask"] is not None else p["key"]]))
    def write(s, to, p, d, times, until):
        c = s.case; f = dict(c.best); draw = None
        if p is not None and p["mask"] is not None: draw = dict(k=np.exp(p["mask"] * d).ravel())
        elif p is not None: f[p["key"]] = f.get(p["key"], 1.) * math.exp(d)
        c.write(to, f, draw, True, until); t = (to / "model.inp").read_text(); t = re.sub(r"^ *tout *= *.*$", "  tout = " + ", ".join(f"{q:g}" for q in times), t, flags=re.M); t = re.sub(r"^ *vtk *= *.*$", "  vtk = .false.", t, flags=re.M); (to / "model.inp").write_text(t)

def near(x, y, n, inside):
    """Zones of about equal size, each a piece of the watershed (k-means of the place)."""
    if n < 2: return np.zeros(len(x), int)
    q = np.c_[x, y][inside]; C = [q[np.argmin(q.sum(1))]]
    while len(C) < n: C.append(q[np.argmax(np.min([((q - c) ** 2).sum(1) for c in C], axis=0))])
    C = np.array(C)
    for _ in range(50): z = ((q[:, None] - C) ** 2).sum(2).argmin(1); C = np.array([q[z == i].mean(0) if (z == i).any() else C[i] for i in range(n)])
    return ((np.c_[x, y][:, None] - C) ** 2).sum(2).argmin(1)
def side(c, m):
    """North, southeast, centre ... : where a zone lies in the watershed."""
    i = c.inside; dx = (c.x[m & i].mean() - c.x[i].mean()) / max(np.ptp(c.x[i]), 1); dy = (c.y[m & i].mean() - c.y[i].mean()) / max(np.ptp(c.y[i]), 1); a = "north" if dy > .1 else "south" if dy < -.1 else ""; b = "east" if dx > .1 else "west" if dx < -.1 else ""; return (a + b or "centre") + " part"

def open_case(folder):
    """The run as a case of the calibration. It needs no gauge and no samples: what is there counts as data in hand."""
    d = Path(folder).resolve()
    for f in ("model.inp", "model.vsb", "model.vsu", "columns.npz", "columns.json"):
        if not (d / f).exists(): raise ValueError(f"{d.name} is not a finished run of a watershed ({f} is missing). First run the model (step 8).")
    c = vc.Case(d, need=False); z = np.load(d / "columns.npz"); c.inside = z["inside"] > 0; c.on = c.inside & (np.fromfile(d / "active.bin", "<f8").reshape(-1, c.n)[0] > 0 if (d / "active.bin").exists() and (d / "active.bin").stat().st_size % (8 * c.n) == 0 else True); c.width, c.stream, c.drains = z["area"], z["stream"] > 0, z["drains"]; c.best = dict(c.now); f = d / "calibration/best.json"
    if f.exists(): c.best.update(json.loads(f.read_text())["factors"])
    return c

def results(run, c, times):
    """What could be measured, in every column at every time: arrays [time, column]."""
    R = v.Results(run / "model.vsb"); S = v.Surface(R); I = [R.at(t) for t in times]; J = [S.at(t) for t in times]; top = R.zb[0].ravel(); g = lambda n, j: S.get(n, j).ravel(); w = np.where(~c.shallow[:, None], 0., c.dz[:, None]); w = w / w.sum(); o = {}
    o["well"] = np.array([R.water_table(i).ravel() for i in I]); q = np.array([g("FLOW", j) for j in J]); o["flow"] = q; o["moisture"] = np.array([(R.get("THETA", i).reshape(c.nz, -1) * w).sum(0) for i in I]); E = np.array([sum(g(n, j) for n in ("CANEVAP", "SOILEVAP", "OPENEVAP", "TRANSP")) for j in [S.at(0.)] + J]); o["et"] = np.diff(E, axis=0)
    for i in I:
        for k, a in wq.maps(R, i).items(): o.setdefault(k, []).append(a.ravel())
    for k in list(o): o[k] = np.asarray(o[k], float)
    T = v.read_csv(run / "model_streamflow.csv"); t = T["time"]; h = np.diff(np.r_[t[0], t]); ok = (t > 1e-9) & (t <= times[-1] + 1e-6); out = T[[k for k in T if k != "time"][0]]; day = v.daily(t[ok], out[ok], np.maximum(h[ok], 1e-12))[1]; a = (c.width * c.on); tab = np.where(np.isfinite(o["well"]), o["well"], top)
    o["predict"] = np.array([np.log(max(day.mean(), 1e-9)), np.log(max(np.quantile(day, .1), 1e-3 * day.mean(), 1e-9)), (g("RECHARGE", J[-1]) * a).sum() / a.sum() * 1000, (tab * a).sum() / a.sum()]); return o

def runs(plan, times, until, parallel, both=True, log=print):
    """The base run and the trials, side by side, one core each: (base, {parameter number: (up or None, down or None)})."""
    c = plan.case; exe = c.exe.with_name("vs3dt_serial" + c.exe.suffix); exe = exe if exe.exists() else c.exe; jobs = [("base", None, 0.)] + [(f"{p['key']}_{n}", i, s) for i, p in enumerate(plan.P) for n, s in (("up", 1.), ("down", -1.))[:2 if both else 1]]; home = c.out / "advice_trials"; t0 = time.time(); done = []; log(f"{len(jobs)} runs of {until:g} days, {parallel} at the same time, one core each")
    def one(j):
        name, i, s = j; d = home / name; t = time.time(); check()
        try: p = None if i is None else plan.P[i]; plan.write(d, p, 0. if p is None else s * plan.step(p), times, until); v.run(d / "model.inp", 1, 1, exe); r = results(d, c, times); e = ""
        except RuntimeError as x: r, e = None, str(x)[-160:]
        shutil.rmtree(d, ignore_errors=True); done.append(1); left = (time.time() - t0) / len(done) * (len(jobs) - len(done)); log(f"  {name:16s} {time.time() - t:5.0f} s" + (f"  stopped: {e}" if e else "") + f"   ({len(done)} of {len(jobs)}, about {max(1, round(left / 60))} min left)"); return r
    try:
        with pool(parallel) as ex: R = list(ex.map(one, jobs))
    finally: shutil.rmtree(home, ignore_errors=True)
    if R[0] is None: raise RuntimeError("The model did not finish with its present inputs, so nothing can be compared with it")
    D = {}
    for (_, i, s), r in zip(jobs[1:], R[1:]): D.setdefault(i, {})[s] = r
    return R[0], {i: (q.get(1.), q.get(-1.)) for i, q in D.items()}

def slopes(plan, base, D, get):
    """Change of get(result) for one standard deviation of each input: [..., input]."""
    b = get(base); out = np.zeros(b.shape + (len(plan.P),))
    for i, p in enumerate(plan.P):
        u, d = D[i]; k = p["sd"] / plan.step(p); out[..., i] = 0 if u is None and d is None else k * ((get(u) - get(d)) / 2 if u is not None and d is not None else get(u) - b if d is None else b - get(d))
    return out

def information(H, bias, each):
    """HᵀR⁻¹H of a series [time, column, input] whose values share one error (bias) and have one of their own (each): [column, input, input]. Values that are missing do not count."""
    ok = np.isfinite(H).all(2); H = np.where(ok[..., None], H, 0.) / each; m = ok.sum(0); g = bias ** 2 / each ** 2; s = H.sum(0); return np.einsum("tci,tcj->cij", H, H) - (g / (1 + g * m))[:, None, None] * np.einsum("ci,cj->cij", s, s)

def recommend(folder, n=10, goal="calibration", kinds=None, zones=3, days=None, parallel=None, both=True, apart=None, log=print):
    """The n measurements that improve the calibration most, best first. goal: one of GOALS. kinds: names from KINDS, None = all that the run can judge. days: length of the
    runs, None = the whole run, at most two years. both = False: one run for each input instead of two, faster and rougher. apart: least distance between two places of the same kind, m."""
    if goal not in GOALS: raise ValueError(f"goal is one of {', '.join(GOALS)}")
    c = open_case(folder); c.shallow = np.cumsum(c.dz) - c.dz / 2 <= 1.; c.shallow[0] = True; until = float(min(c.tmax, days or 730)); m = max(3, min(24, int(until // 15) or 3)); times = np.unique(np.round(np.linspace(until / m, until, m), 2)); plan = Plan(c, zones, log); P = plan.P; N = len(P); parallel = int(parallel or max(1, (os.cpu_count() or 2) - 2)); log(f"{N} uncertain inputs: " + "; ".join(f"{p['name']} (factor {math.exp(p['sd']):.2g})" for p in P))
    base, D = runs(plan, times, until, parallel, both, log); lost = [P[i]["name"] for i, q in D.items() if q == (None, None)]; lost and log("Not judged, because the runs stopped: " + ", ".join(lost)); far = apart or max(3 * float(np.sqrt(np.median(c.width[c.on]))), .1 * math.sqrt(c.width[c.on].sum())); I = np.eye(N)
    q0 = 1e-3 * np.nanmax(base["flow"].mean(0)) + 1e-12; ln = lambda k, z: (lambda r: np.log(np.maximum(r[k], 0) + z)); wet = np.isfinite(base["well"]); H, ok, what = {}, {}, {}; dry = np.where(wet.mean(0) >= .7, 1., np.nan)
    H["well"] = slopes(plan, base, D, lambda r: r["well"]); ok["well"] = c.on & ~c.stream & np.isfinite(dry); H["gauge"] = slopes(plan, base, D, ln("flow", q0)); river = c.on & c.stream & (base["flow"].mean(0) > 5 * q0); ok["gauge"] = river; H["moisture"] = slopes(plan, base, D, lambda r: r["moisture"]); ok["moisture"] = c.on & ~c.stream; e0 = .05 * float(np.nanmean(base["et"])) + 1e-12; H["et"] = slopes(plan, base, D, ln("et", e0)); ok["et"] = c.on & ~c.stream; info = {k: information(np.where(ok[k][None, :, None], H[k], 0.), *KINDS[k][3:]) for k in H}
    have = [k for k in wq.KEYS if f"{k}_top" in base]
    for kind, w, on, step in (("stream_sample", "top", river, 30.), ("well_sample", "water_table", ok["well"], 90.)):
        if have:
            pick = np.zeros(len(times), bool); last = -1e9
            for i, t in enumerate(times):
                if t - last >= step - 1e-6: pick[i] = True; last = t
            G = 0.; own = {}
            for k in have: z = .05 * float(np.nanmean(base[f"{k}_{w}"][:, on])) + 1e-9 if on.any() else 1.; h = slopes(plan, base, D, ln(f"{k}_{w}", z)); h[~pick] = np.nan; a = information(h, *KINDS[kind][3:]); own[k] = a; G = G + a
            info[kind], ok[kind], what[kind] = G, on, own
    thick = lambda M: M * c.dz[:, None]; h = v.Results(c.folder / "model.vsb").get("HEAD", -1).reshape(c.nz, -1); sat = np.nan_to_num(h, nan=-1.) >= 0; first = np.where(sat.any(0), sat.argmax(0), c.nz - 1); k_ = np.arange(c.nz)[:, None]
    for kind, use in (("pumping", sat), ("slug", sat & (k_ >= first) & (k_ <= first + 1)), ("infiltration", np.repeat(~c.deep[:, None], c.n, 1))):       # the share of each input in the conductivity that a test finds: weighted by the transmissivity
        T = np.where(use, thick(c.read("ksat").reshape(c.nz, c.n)), 0.); T = T / np.maximum(T.sum(0), 1e-30); h = np.array([(T * p["mask"]).sum(0) * p["sd"] if p["mask"] is not None else np.zeros(c.n) for p in P]).T; info[kind] = np.einsum("ci,cj->cij", h, h) / KINDS[kind][3] ** 2; ok[kind] = c.on & ~c.stream & (use.any(0))
        if kind == "pumping":
            for i, p in enumerate(P):
                if p["key"] == "rock_por": info[kind][:, i, i] += (p["sd"] / .3) ** 2 * (T * c.deep[:, None]).sum(0)
    ask = [k for k in KINDS if k in info and ok[k].any() and (kinds is None or k in kinds)]
    if not ask: raise ValueError("None of these measurements can be made in this run: it has no streams, no water table or no water quality for them")
    now = I.copy(); held = []                                                                 # the data in hand
    for s in c.sites:
        seen = np.array([np.isfinite(s["seen"][min(int(t) - 1, len(s["seen"]) - 1)]) for t in np.maximum(times, 1)])
        j = np.flatnonzero(river); near_ = j[np.argmin(np.abs(np.log(np.maximum(c.drains[j], 1e-9) / max(s.get("cell_km2") or s.get("area_km2") or c.drains.max(), 1e-9))))] if len(j) else None
        if near_ is not None and seen.any(): a = H["gauge"][:, [near_]].copy(); a[~seen] = np.nan; now += information(a, *KINDS["gauge"][3:])[0]; held.append(f"streamflow at {s['site']}")
    if have and c.samples:
        for p in c.places:
            i = int(p["j"] - 1) * 0 + int(p["i"]) - 1 if c.n > 1 else 0; kind, w = ("stream_sample", "top") if 0 <= i < c.n and c.stream[i] else ("well_sample", "water_table"); R_ = [r for r in c.samples if str(r["station"]) == str(p["station"])]
            for k in {r["constituent"] for r in R_} & set(have):
                t = np.array([(vs.day(str(r["date"])) - c.start).days for r in R_ if r["constituent"] == k]); t = t[(t >= 0) & (t < until)]
                if len(t) and 0 <= i < c.n: z = .05 * float(np.nanmean(base[f"{k}_{w}"])) + 1e-9; a = slopes(plan, base, D, ln(f"{k}_{w}", z))[:, [i]]; m_ = np.zeros(len(times), bool); m_[[int(np.abs(times - q).argmin()) for q in t]] = True; a[~m_] = np.nan; now += information(a, *KINDS[kind][3:])[0]; held.append(f"{k.upper()} at {p['station']}")
    Y = slopes(plan, base, D, lambda r: r["predict"])                                          # [prediction, input]
    W = I / N if goal == "calibration" else (lambda y: np.outer(y, y) / max(float(y @ y), 1e-30))(Y[list(GOALS).index(goal) - 1]); prior = 1.; left = lambda C: np.einsum("...ij,ji->...", C, W); C = np.linalg.inv(now); start = float(left(C)); worth = {}; rows = []; free = {k: ok[k].copy() for k in ask}; good = np.nan_to_num
    if goal != "calibration" and not np.any(Y[list(GOALS).index(goal) - 1]): raise ValueError(f"{GOALS[goal]} does not change with any of these inputs")
    def after(M, C): return left(np.linalg.inv(np.linalg.inv(C)[None] + good(M)))
    for r in range(int(n)):
        check(); best = None; L0 = float(left(C))
        for k in ask:
            if not free[k].any(): continue
            j = np.flatnonzero(free[k]); L = after(info[k][j], C)
            if r == 0: a = np.full(c.n, np.nan); a[j] = 100 * (1 - L / L0); worth[k] = a
            q = int(L.argmin())
            if best is None or L[q] < best[0] - 1e-12: best = (float(L[q]), k, int(j[q]), L, j)
        if best is None or best[0] > L0 * .995: break                                          # less than half a percent: not worth a trip
        L1, k, i, L, j = best; new = np.linalg.inv(np.linalg.inv(C) + good(info[k][i])); drop = 1 - np.diag(new) / np.diag(C); top = [int(q) for q in np.argsort(-drop)[:3] if drop[q] > .05][:3]; like = j[(L0 - L) >= .9 * (L0 - L1)]
        rows.append(dict(rank=r + 1, kind=k, test=KINDS[k][0], measure=KINDS[k][1] + (": " + best_of(what[k], i, C, left, good) if k in what else ""), column=i, x=float(c.x[i]), y=float(c.y[i]), screen=screen(c, k, i, sat, first), gain=100 * (1 - L1 / L0), left=100 * L1 / start, tells="; ".join(P[q]["name"] for q in top), when=season(H.get(k), i, C, KINDS[k], left, times, c.start) if k in H else "", often=dict(well="logger, each day", gauge="logger, each 15 minutes", moisture="logger, each hour", et="each half hour", stream_sample="each month", well_sample="each season").get(k, "once"), like=len(like), how=KINDS[k][2], same=like))
        C = new; far_ = np.hypot(c.x - c.x[i], c.y - c.y[i]) < far; free[k] &= ~far_
        if k == "pumping": free.get("slug", far_)[far_] = False
        if k == "infiltration" or k == "slug": free[k][far_] = False
    if not rows: raise ValueError("No new measurement would lower the uncertainty by more than half a percent. Choose more kinds, or another goal.")
    curve = [abs(float(q)) for i, p in enumerate(P) for q in [bend(base, *D[i])] if np.isfinite(q)]; H_ = {k: H[k] for k in H}
    out = dict(case=c, plan=plan, goal=goal, rows=rows, worth=worth, held=held, start=start, before=np.sqrt(np.diag(np.linalg.inv(now))), after=np.sqrt(np.diag(C)), curve=float(np.median(curve)) if curve else None, times=times, until=until, sense={k: np.sqrt(np.nanmean(np.where(ok[k][None, :, None], H[k], np.nan) ** 2, axis=(0, 1))) / KINDS[k][4] for k in H if ok[k].any()}, runs=1 + sum(2 if both else 1 for _ in P)); save(out, log); return out

def best_of(own, i, C, left, good):
    """The constituents of a sample, the most useful first."""
    L = {k: float(left(np.linalg.inv(np.linalg.inv(C) + good(a[i])))) for k, a in own.items()}; return ", ".join(dict(do="oxygen", no3="nitrate", cl="chloride", bod="BOD").get(k, k) for k in sorted(L, key=L.get)[:3])
def season(H, i, C, kind, left, times, start):
    """The months in which a value tells most."""
    if H is None: return ""
    h = np.nan_to_num(H[:, i]); s2 = kind[3] ** 2 + kind[4] ** 2; g = np.array([float(left(np.linalg.inv(np.linalg.inv(C) + np.outer(a, a) / s2))) for a in h]); g = float(left(C)) - g; m = {}
    for t, q in zip(times, g): m.setdefault((start + dt.timedelta(float(t))).month, []).append(q)
    if len(m) < 6: return ""                             # a shorter run says nothing about the season
    m = {k: np.mean(q) for k, q in m.items()}; b = sorted(m, key=m.get, reverse=True)[:3]
    return "" if m[b[0]] < 1.3 * np.mean(list(m.values())) else ", ".join(dt.date(2000, k, 1).strftime("%B") for k in sorted(b))
def screen(c, k, i, sat, first):
    """Depths of the screen or of the test, m below the land."""
    e = np.r_[0, np.cumsum(c.dz)]; f = int(first[i])
    if k in ("well", "well_sample", "slug"): return f"{e[max(0, f - (k == 'well'))]:.1f} to {e[min(c.nz, f + 2)]:.1f}"
    if k == "pumping": return f"{e[f]:.1f} to {e[-1]:.1f}"
    if k == "moisture": return "0 to 1"
    return f"0 to {e[int((~c.deep).sum())]:.1f}" if k == "infiltration" else ""
def bend(b, u, d):
    """How far the water table and the flow are from a straight line between the trials: 0 = straight, 1 = the two sides differ as much as they respond."""
    if u is None or d is None: return np.nan
    f = lambda r: np.nan_to_num(np.r_[(r["well"] - b["well"]).ravel(), (np.log(np.maximum(r["flow"], 1e-9)) - np.log(np.maximum(b["flow"], 1e-9))).ravel()]); a, e = f(u), f(d); q = np.abs(a - e).sum(); return np.abs(a + e).sum() / q if q > 1e-6 else np.nan

def save(o, log=print):
    """calibration/advice: the list as CSV and as points, the maps of the worth, the figure and the text."""
    c, rows = o["case"], o["rows"]; d = c.out / "advice"; d.mkdir(parents=True, exist_ok=True); [f.unlink() for q in ("*.tif", "*.csv", "*.png", "*.txt") for f in d.glob(q)]; from osgeo import ogr, osr
    s = vs.srs(c.crs); g = osr.SpatialReference(); g.ImportFromEPSG(4326); [q.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER) for q in (s, g)]; w = osr.CoordinateTransformation(s, g)
    for r in rows: r["lon"], r["lat"] = w.TransformPoint(r["x"], r["y"])[:2]
    cols = ("rank", "test", "measure", "lat", "lon", "x", "y", "screen", "often", "when", "gain", "left", "tells", "like", "how"); nice = lambda r: {k: round(r[k], dict(lat=6, lon=6).get(k, 1)) if isinstance(r[k], float) else r[k] for k in cols}; vs.write_table(d / "recommendations.csv", [nice(r) for r in rows])
    f = d / "recommendations.gpkg"; f.unlink(missing_ok=True); D = ogr.GetDriverByName("GPKG").CreateDataSource(str(f)); L = D.CreateLayer("recommendations", s, ogr.wkbPoint)
    for k in cols: L.CreateField(ogr.FieldDefn(k, ogr.OFTInteger if k in ("rank", "like") else ogr.OFTReal if k in ("lat", "lon", "x", "y", "gain", "left") else ogr.OFTString))
    for r in rows:
        q = ogr.Feature(L.GetLayerDefn()); p = ogr.Geometry(ogr.wkbPoint); p.AddPoint_2D(r["x"], r["y"]); q.SetGeometry(p); [q.SetField(k, a) for k, a in nice(r).items()]; L.CreateFeature(q); q = None
    L = D = None; R = v.Results(c.folder / "model.vsb"); cell = max(5., float(np.sqrt(c.width[c.on].min())) / 2); o["maps"] = {}
    for k, a in o["worth"].items(): p = d / f"worth_{k}.tif"; v.save_raster(p, a.reshape(R.shape[1:]), R, c.crs, cell=cell if R.mesh is not None else None); o["maps"][k] = str(p)
    vs.write_table(d / "inputs.csv", [dict(input=p["name"], factor_sources=round(math.exp(p["sd"]), 2), factor_now=round(math.exp(p["sd"] * b), 2), factor_after=round(math.exp(p["sd"] * a), 2), **{f"shown_by_{k}": round(float(q[i]), 2) for k, q in o["sense"].items()}) for i, (p, b, a) in enumerate(zip(o["plan"].P, o["before"], o["after"]))])
    o["text"] = report(o); (d / "recommendations.txt").write_text(o["text"], encoding="utf-8"); o["folder"], o["points"], o["csv"] = d, str(f), str(d / "recommendations.csv"); import matplotlib; fig = plot(o); o["png"] = str(d / "recommendations.png"); fig.savefig(o["png"], dpi=160); log(o["text"])

def report(o):
    c = o["case"]; T = [f"New data that would improve {'the calibration' if o['goal'] == 'calibration' else GOALS[o['goal']].lower() + ' as the model gives it'} of {c.folder.name} most, best first", ""]
    for r in o["rows"]: T += [f"{r['rank']}. {r['test']} at {r['lat']:.5f}, {r['lon']:.5f}", f"   Measure: {r['measure'][0].lower() + r['measure'][1:]}" + (f", {r['screen']} m deep" if r["screen"] else "") + f"; {r['often']}" + (f". Most useful in {r['when']}" if r["when"] else "") + ".", f"   Lowers the uncertainty that is left by {r['gain']:.0f} %, to {r['left']:.0f} % of today's." + (f" Tells most about: {r['tells']}." if r["tells"] else ""), f"   {r['how']}", ""]
    T += ["Data in hand: " + (", ".join(o["held"]) if o["held"] else "none in this run") + ".", f"{o['runs']} runs of {o['until']:g} days. The uncertainty is the variance of the inputs" + ("." if o["goal"] == "calibration" else " as it shows in this result."), "The maps of the worth show how good each other place is: a place with nearly the same value does as well, so choose by access and permission."]
    if o["curve"] is not None and o["curve"] > .5: T.append(f"Caution: the results do not follow the inputs in a straight line (a measure of {o['curve']:.1f}, where 0 is straight), so take the order as a guide. In such a run the places hold up, but the gains can be up to about twice too large. Use this again after the first new data are in the calibration.")
    if o["goal"] == "calibration" and not o["held"]: T.append("This run has no measurements in it yet, so the order rests on the uncertainty of the maps and tables alone.")
    return "\n".join(T)

def plot(o):
    """The places on the map of the watershed, and what each one adds."""
    from matplotlib.figure import Figure
    c, rows = o["case"], o["rows"]; f = Figure(figsize=(12.5, max(6., .5 * len(rows) + 2.5)), layout="constrained"); a, b = f.subplots(1, 2, width_ratios=(1, 1.15)); w = c.inside;
    from matplotlib.collections import PolyCollection
    from matplotlib.lines import Line2D
    R = v.Results(c.folder / "model.vsb"); x, y = R.x, R.y; g = R.mesh.polygons() if R.mesh is not None else [np.array([(x[i], y[j]), (x[i + 1], y[j]), (x[i + 1], y[j + 1]), (x[i], y[j + 1])]) for j in range(R.ny) for i in range(R.nx)]; on = np.flatnonzero(w); e = np.ptp(c.top[w]) or 1.
    a.add_collection(PolyCollection([g[i] for i in on], array=c.top[on], cmap="Greys_r", clim=(c.top[w].min() - 1.2 * e, c.top[w].max() + .1 * e), edgecolors="face", lw=.2)); a.add_collection(PolyCollection([g[i] for i in np.flatnonzero(w & c.stream)], facecolors="#5b9bd5", edgecolors="face", lw=.2)); a.autoscale_view(); a.margins(.04)
    done = {}
    for r in rows: done.setdefault((round(r["x"], 1), round(r["y"], 1)), []).append(str(r["rank"]))
    for (x, y), t in done.items(): a.annotate(", ".join(t), (x, y), xytext=(7, 7), textcoords="offset points", fontsize=10, weight="bold", bbox=dict(boxstyle="round,pad=.15", fc="w", ec="none", alpha=.85))
    a.scatter([r["x"] for r in rows], [r["y"] for r in rows], c=vc.RED, s=70, ec="w", lw=1.5, zorder=4, label="Recommended places"); a.set_aspect("equal"); a.set_axis_off(); a.legend(handles=[Line2D([], [], marker="o", ls="", ms=8, color=vc.RED, label="Recommended places"), Line2D([], [], marker="s", ls="", ms=8, color="#5b9bd5", label="Streams")], frameon=False, fontsize=9, loc="lower center", ncols=2, bbox_to_anchor=(.5, -.06)); a.set_title("Where", loc="left", fontsize=11)
    y = np.arange(len(rows)); L = [100.] + [r["left"] for r in rows]; b.barh(y, L[1:], color=vc.LIGHT, height=.42); b.barh(y, np.array(L[:-1]) - L[1:], left=L[1:], color=vc.BLUE, height=.42); b.set_yticks(y, [f"{r['rank']}. {r['test']}" for r in rows]); b.set_ylim(len(rows) - .35, -.5); b.set_xlim(0, 100); b.set_xlabel("Uncertainty that is left, % of today's"); [b.spines[k].set_visible(False) for k in ("top", "right", "left")]; b.tick_params(length=0); b.set_title("What each one adds to those above it (dark: what it takes away)", loc="left", fontsize=11); [b.text(0, i + .36, "Tells about: " + "; ".join(t.split(" (")[0] for t in r["tells"].split("; ")[:2]) if r["tells"] else "", va="center", fontsize=8, color="#444") for i, r in enumerate(rows)]; return f
def layers(o):
    """What the map shows: the places, and the worth of each kind of measurement everywhere (the kinds in the list; the best one switched on)."""
    first = [r["kind"] for r in o["rows"]]; return [dict(file=o["points"], layer="recommendations", title="Recommended measurements", shape="point", look={"name": "circle", "color": "209,73,91", "size": "4"}, label="rank", show=True)] + [dict(raster=True, file=o["maps"][k], title=f"Worth of: {KINDS[k][0].lower()}, % less uncertainty", ramp="YlGnBu", invert=False, times=None, show=k == first[0]) for k in dict.fromkeys(first)]
def add_qgis(o):
    from qgis.core import QgsMarkerSymbol, QgsPalLayerSettings, QgsProject, QgsRasterLayer, QgsTextBufferSettings, QgsTextFormat, QgsVectorLayer, QgsVectorLayerSimpleLabeling
    import vs3dt_layers as vl
    p = QgsProject.instance(); root = p.layerTreeRoot(); name = f"VS3DT {o['case'].folder.name}, new data"; g = root.findGroup(name); g and root.removeChildNode(g); g = root.insertGroup(0, name)
    for L in layers(o):
        if L.get("raster"): q = QgsRasterLayer(L["file"], L["title"], "gdal"); vl.style(q, L["ramp"], L["invert"])
        else:
            q = QgsVectorLayer(f"{L['file']}|layername={L['layer']}", L["title"], "ogr"); q.renderer().setSymbol(QgsMarkerSymbol.createSimple(dict(L["look"], outline_color="white"))); s = QgsPalLayerSettings(); s.fieldName = L["label"]; t = QgsTextFormat(); t.setSize(11); b = QgsTextBufferSettings(); b.setEnabled(True); t.setBuffer(b); s.setFormat(t); q.setLabeling(QgsVectorLayerSimpleLabeling(s)); q.setLabelsEnabled(True); q.setDisplayExpression("\"rank\" || '. ' || \"test\"")
        if not q.isValid(): raise RuntimeError(f"{L['file']} could not be read")
        p.addMapLayer(q, False); g.addLayer(q).setItemVisibilityChecked(L["show"])
    return g
