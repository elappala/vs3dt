#!/usr/bin/env python3
"""VS3DT test problems. Builds, runs and checks every problem; writes results.json and one figure per problem.

    python3 run_tests.py                 all problems, several at a time
    python3 run_tests.py t05 t09         chosen problems
Set VS2DT to the original program to repeat the comparisons with it; they are skipped without it."""
import json, os, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
T = Path(__file__).resolve().parent; sys.path.insert(0, str(T.parent / "tools"))
import vs3dt_tools as v, vs3dt_voronoi as vv, vs3dt_watershed as ww
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4", "legend.frameon": False, "savefig.dpi": 170})
BLUE, RED, GREY, GREEN = "#1b6ca8", "#d1495b", "#555555", "#2e8b57"
VS2DT = os.environ.get("VS2DT", "")
rms = lambda a: float(np.sqrt(np.nanmean(np.square(a))))
def fig(name, *a, **k): f, ax = plt.subplots(*a, constrained_layout=True, **k); f._out = T / "figures" / f"{name}.png"; f._out.parent.mkdir(exist_ok=True); return f, ax
def save(f): f.savefig(f._out); plt.close(f)
def old(folder):
    if not VS2DT: return False
    subprocess.run([VS2DT], cwd=folder, capture_output=True, timeout=600, check=True); return True
def balance(p): b = v.read_csv(str(p)[:-3] + "_balance.csv"); return abs(float(b["cum_error_percent"][-1]))
def polaris_site():
    """Six-depth POLARIS profile kept with the tests (file units), Coastal Plain of North Carolina."""
    z = np.load(T / "data" / "polaris_site.npz"); return {k: z[k] for k in v.POLARIS_VARS}

# ------------------------------------------------------------------ 1-D
def t01():
    "1-D infiltration into dry soil (Celia and others, 1990)"
    d = T / "t01_celia"; mat = dict(kx=.00922, por=.368, thr=.102, alpha=.0335, n=2.)
    def make(name, nz, dz, dtmax, solver):
        return v.write_input(d / f"{name}.in", dict(title="Celia and others (1990) infiltration", lunit="cm", tunit="s", nz=nz, tmax=86400.), dict(dx=1., dy=1., dz=dz), dict(function="vg"), [mat],
            solver=solver, initial=dict(kind="head", value=-1000.), output=dict(vtk=False, tout=[21600., 43200., 86400.]),
            periods=[dict(tper=86400., dt0=1., dtmax=dtmax, tmlt=1.2, bc=["PHEAD 1 1 1 1 1 1 -75", f"PHEAD 1 1 1 1 {nz} {nz} -1000"])])
    a = make("celia", 101, 1., 120., dict(method="newton")); b = make("celia_picard", 101, 1., 120., dict(method="picard")); f = make("celia_fine", 1001, .1, 60., dict(method="newton"))
    for p in (a, b, f): v.run(p)
    A, B, F = (v.Results(p) for p in (a, b, f)); za, zf = -A.zc[:, 0, 0] - .5, -F.zc[:, 0, 0] - .05
    e = [rms(A.get("THETA", n)[:, 0, 0] - np.interp(za, zf, F.get("THETA", n)[:, 0, 0])) for n in (1, 2, 3)]; vol = [float(v.read_csv(str(p)[:-3] + "_balance.csv")["cum_storage"][-1]) for p in (a, f)]
    ff, ax = fig("t01", figsize=(5.2, 3.6))
    for n, lab in ((1, "6 h"), (2, "12 h"), (3, "24 h")): ax.plot(F.get("HEAD", n)[:, 0, 0], zf, color=BLUE, label="VS3DT, 0.1 cm cells" if n == 1 else None); ax.plot(A.get("HEAD", n)[::3, 0, 0], za[::3], "o", ms=3, color=RED, label="VS3DT, 1 cm cells" if n == 1 else None)
    r = dict(rms_theta=e, infiltration_cm=vol[0], infiltration_fine_cm=vol[1], picard_vs_newton_cm=rms(A.get("HEAD") - B.get("HEAD")), balance_percent=max(map(balance, (a, b, f))))
    w = d / "vs2dt"; v.write_vs2dt(w, "celia", [1.], [1.] * 101, np.ones((101, 1), int), [(1, .00922, 0, .368, .0335, .102, 2.)], [dict(tper=86400, dt0=1, dtmax=120, bc=[(1, 1, 1, 1, 1, -75), (101, 101, 1, 1, 1, -1000)])], -1000., 86400, [21600, 43200, 86400], units=("cm", "s", "g"), eps=1e-4)
    if old(w):
        q = v.read_vs2dt(w, 101, 1)
        for n in range(3): ax.plot(q[n][1][::6, 0], za[::6], "x", color=GREY, ms=5, label="VS2DT 3.3, 1 cm cells" if n == 0 else None)
        th = lambda h: .102 + .266 / np.sqrt(1 + (.0335 * np.maximum(-h, 0)) ** 2); r["vs2dt_rms_theta"] = [rms(th(q[n][1][:, 0]) - np.interp(za, zf, F.get("THETA", n + 1)[:, 0, 0])) for n in range(3)]
        r["vs3dt_minus_vs2dt_rms_theta"] = rms(A.get("THETA")[:, 0, 0] - th(q[-1][1][:, 0]))
    ax.set(xlabel="Pressure head, cm", ylabel="Depth, cm", ylim=(70, 0)); ax.legend(); save(ff); r["pass"] = max(e) < .01 and r["balance_percent"] < 1e-3; return r

def gardner(x, y, z, t, a, b, L, al, hr, Ks, dth):
    """Exact solution for Gardner soil in a box (after Tracy, 2006): sides and base at hr, wetted top. a or b = None drops that direction.
    z is height above the base."""
    s, k2 = 1., 0.
    if a: s = s * np.sin(np.pi * x / a); k2 += (np.pi / a) ** 2
    if b: s = s * np.sin(np.pi * y / b); k2 += (np.pi / b) ** 2
    be = np.sqrt(al ** 2 / 4 + k2); c = al * dth / Ks; h0 = 1 - np.exp(al * hr); w = np.sinh(be * z) / np.sinh(be * L)
    if t is not None:
        for k in range(1, 400):
            l = k * np.pi / L; w = w + 2 / L * (-1) ** k * l / (l * l + be * be) * np.sin(l * z) * np.exp(-(be * be + l * l) * t / c)
    return np.log(np.maximum(np.exp(al * hr) + h0 * s * np.exp(al / 2 * (L - z)) * w, 1e-300)) / al

def box(d, name, n, nz, times, two=False, three=False, steady=False, dtmax=1e30, np_=1, solver=None):
    L, al, hr, Ks = 1., 2., -1., .5; dx, dz = 1 / (n - 1) if n > 1 else 1., L / (nz - 1); nx, ny = (n if two or three else 1), (n if three else 1)
    x, y = np.arange(nx) * dx, np.arange(ny) * dx; s = np.ones((ny, nx))
    if two or three: s = s * np.sin(np.pi * x)[None]
    if three: s = s * np.sin(np.pi * y)[:, None]
    top = np.log(np.exp(al * hr) + (1 - np.exp(al * hr)) * np.clip(s, 0, 1)) / al
    bc = [f"PHEAD 1 {nx} 1 {ny} {nz} {nz} {hr}"]
    if nx > 1: bc += [f"PHEAD 1 1 1 {ny} 1 {nz} {hr}", f"PHEAD {nx} {nx} 1 {ny} 1 {nz} {hr}"]
    if ny > 1: bc += [f"PHEAD 1 {nx} 1 1 1 {nz} {hr}", f"PHEAD 1 {nx} {ny} {ny} 1 {nz} {hr}"]
    ij = [(i, j) for j in range(ny) for i in range(nx) if (nx == 1 or 0 < i < nx - 1) and (ny == 1 or 0 < j < ny - 1)]
    bc += [f"PHEAD {i+1} {i+1} {j+1} {j+1} 1 1 {top[j, i]:.15g}" for i, j in ij]; te = times[-1]
    p = v.write_input(d / f"{name}.in", dict(title="Gardner soil, exact solution", gnx=nx, gny=ny, nz=nz, tmax=te), dict(dx=dx, dy=dx, dz=dz, x0=-dx / 2, y0=-dx / 2, top=L + dz / 2), dict(function="gardner"),
        [dict(kx=Ks, por=.45, thr=.15, alpha=al)], solver=dict(hclose=1e-7, rclose=1e-8, lintol=1e-4, **(solver or {})), initial=dict(kind="head", value=hr), output=dict(vtk=False, tout=times),
        periods=[dict(tper=te, dt0=1e-5, dtmax=dtmax, tmlt=1.2, bc=bc)])
    out = v.run(p, np_); R = v.Results(p); X, Y = np.meshgrid(R.xc, R.yc); Z = R.zc; er = []
    for q, t in enumerate(times): er.append(rms(R.get("HEAD", q + 1) - gardner(X[None], Y[None], Z, None if steady else t, 1. if nx > 1 else None, 1. if ny > 1 else None, L, al, hr, Ks, .3)))
    return p, R, er, out

def t02():
    "1-D transient infiltration, Gardner soil, exact solution"
    d = T / "t02_gardner_1d"; ts = [.02, .05, .1, .3]; p, R, e, _ = box(d, "gardner1d", 1, 101, ts, dtmax=1e-4); f, ax = fig("t02", figsize=(5.2, 3.6)); z = np.linspace(0, 1, 300)
    for q, t in enumerate(ts): ax.plot(gardner(0, 0, z, t, None, None, 1., 2., -1., .5, .3), z, color=BLUE, label="Exact" if q == 0 else None); ax.plot(R.get("HEAD", q + 1)[::5, 0, 0], R.zc[::5, 0, 0], "o", ms=3.5, color=RED, label="VS3DT" if q == 0 else None)
    ax.set(xlabel="Pressure head, m", ylabel="Height above base, m"); ax.legend(); save(f); b = balance(p); return dict(rms_head_m=e, balance_percent=b, **{"pass": max(e) < .02 and b < 1e-3})

def t03():
    "1-D transport with sorption and decay, exact solution"
    from math import erfc
    d = T / "t03_transport_1d"; n, dx, th, q, al, lam, kd, rho, tt = 201, .01, .3, .03, .02, .02, .1, 1.5, 12.; vv = q / th; D = al * vv; Rf = 1 + rho * kd / th; mu = lam * Rf; u = vv * np.sqrt(1 + 4 * mu * D / vv ** 2)
    ex = lambda x: .5 * (np.exp((vv - u) * x / 2 / D) * erfc((Rf * x - u * tt) / (2 * np.sqrt(D * Rf * tt))) + np.exp((vv + u) * x / 2 / D) * erfc((Rf * x + u * tt) / (2 * np.sqrt(D * Rf * tt))))
    res, C = {}, {}
    for sch in ("upstream", "tvd", "central"):
        p = v.write_input(d / f"{sch}.in", dict(title=f"One-dimensional transport, {sch}", gnx=n, transport=True, tmax=tt), dict(dx=dx, dz=1., x0=-dx / 2), dict(function="vg", sorption="freundlich"),
            [dict(kx=1., por=th, thr=.05, alpha=1., n=2., al=al, rhob=rho, s1=kd, decay=lam)], solver=dict(advection=sch, tweight=1. if sch == "upstream" else .5, ctol=1e-8, rclose=1e-9, hclose=1e-8, lintol=1e-6), initial=dict(kind="head", value=1.), output=dict(vtk=False),
            periods=[dict(tper=tt, dt0=.02, dtmax=.02, tmlt=1., bc=[f"WELL 1 1 1 1 1 1 {q} CFIX 1.0", f"PHEAD {n} {n} 1 1 1 1 1."])])
        v.run(p); R = v.Results(p); C[sch] = R.get("CONC")[0, 0]; res[f"rms_{sch}"] = rms(C[sch] - np.array([ex(x) for x in R.xc])); s = v.read_csv(d / f"{sch}_balance.csv"); res[f"solute_error_percent_{sch}"] = abs(float(s["solute_error_percent"][-1]))
    f, ax = fig("t03", figsize=(5.2, 3.3)); ax.plot(R.xc, [ex(x) for x in R.xc], color=BLUE, label="Exact")
    for s, c, m in (("upstream", GREY, "x"), ("tvd", RED, "o"), ("central", GREEN, "+")): ax.plot(R.xc[::5], C[s][::5], m, ms=4, color=c, label=f"VS3DT, {s}")
    ax.set(xlabel="Distance, m", ylabel="Concentration, C/C0", xlim=(0, 1.5)); ax.legend(); save(f); res["pass"] = res["rms_tvd"] < .01 and res["rms_central"] < .005 and max(res[k] for k in res if "percent" in k) < .01; return res

def t04():
    "1-D column with POLARIS soils: rain, evaporation, roots, free drainage"
    d = T / "t04_polaris_column"; raw = polaris_site(); th = [.05, .10, .15, .30, .40, 1.0]; P = v.polaris_layers(raw, th, "m/d"); nz, dz = 80, .025
    k0 = np.searchsorted(np.cumsum(th), (np.arange(nz) + .5) * dz); mats = [dict(kx=P["ksat"][m], ss=1e-4, por=P["por"][m], thr=P["thr"][m], alpha=P["alpha"][m], n=P["n"][m]) for m in range(6)]
    ends = np.cumsum([3, .25, 6.75, .5, 9.5, .25, 9.75]); rain = [0, .12, 0, .10, 0, .20, 0]; per, pv, t0 = [], [], 0.
    for te, r in zip(ends, rain):
        c = dict(tper=float(te - t0), dt0=1e-4, dtmax=.02, tmlt=1.3); t0 = te
        per.append(dict(c, pond=.02, evap=not r, plants=True, bc=[f"FLUX 1 1 1 1 1 1 {r}" if r else "NONE 1 1 1 1 1 1 0", "EVAP 1 1 1 1 1 1 0", f"DRAIN 1 1 1 1 {nz} {nz} 0"])); pv.append(dict(c, pond=.02, bc=[(1, 1, 1, 1, 2 if r else 5, r), (nz, nz, 1, 1, 7, 0)]))
    et = dict(pev=.002, sres=4., ha=-100., pet=.004, rtdep=.6, rtbot=2., rttop=10., hroot=-80.)
    p = v.write_input(d / "column.in", dict(title="POLARIS soil column, Coastal Plain, NC", nz=nz, tmax=30.), dict(dx=1., dy=1., dz=dz), dict(function="vg"), mats, zones=[dict(id=int(m) + 1, k1=k + 1, k2=k + 1) for k, m in enumerate(k0)],
        initial=dict(kind="head", value=-1.), et=dict(npv=1, etcyc=1., **et), output=dict(vtk=False, tout=[3.25, 10.5, 20.25, 30.], obs=[(1, 1, 5), (1, 1, 21), (1, 1, 61)]), periods=per)
    v.run(p); R = v.Results(p); b = v.read_csv(d / "column_balance.csv"); o = v.read_csv(d / "column_obs.csv"); w = d / "vs2dt"
    v.write_vs2dt(w, "polaris column", [1.], [dz] * nz, k0[:, None] + 1, [(1, m["kx"], m["ss"], m["por"], m["alpha"], m["thr"], m["n"]) for m in mats], pv, -1., 30., [3.25, 10.5, 20.25, 30.], et=et)
    r = dict(balance_percent=balance(p), rain_m=float(np.sum(b["surface_flux_in"] * b["dt"])), evaporation_m=float(np.sum(b["evaporation_out"] * b["dt"])), transpiration_m=float(np.sum(b["transpiration_out"] * b["dt"])), drainage_m=float(np.sum(b["gravity_drains_out"] * b["dt"])))
    f, ax = fig("t04", 1, 2, figsize=(8.4, 3.6))
    for k, c in ((5, BLUE), (21, GREEN), (61, RED)): ax[0].plot(o["time"], o[f"theta_1_1_{k}"], color=c, label=f"{(k-.5)*dz:.2f} m deep")
    ax[0].set(xlabel="Days", ylabel="Moisture content"); ax[0].legend()
    for q, c, s in ((3.25, BLUE, "3.25 d"), (20.25, GREEN, "20.25 d"), (30., RED, "30 d")): ax[1].plot(R.get("THETA", R.at(q))[:, 0, 0], -R.zc[:, 0, 0], color=c, label=f"VS3DT, {s}")
    if old(w):
        q = v.read_vs2dt(w, nz, 1); r["vs3dt_minus_vs2dt_rms_head_m"] = [rms(R.get("HEAD", R.at(t))[:, 0, 0] - next(a for a in q if abs(a[0] - t) < 1e-3)[1][:, 0]) for t in (3.25, 10.5, 20.25, 30.)]
        for t, n in ((3.25, 1), (20.25, 3), (30., 4)):
            hh = next(a for a in q if abs(a[0] - t) < 1e-3)[1][:, 0]; M = [mats[m] for m in k0]; tt = [m["thr"] + (m["por"] - m["thr"]) * (1 + (m["alpha"] * max(-h, 0)) ** m["n"]) ** (1 / m["n"] - 1) for m, h in zip(M, hh)]; ax[1].plot(tt[::4], -R.zc[::4, 0, 0], "x", ms=4, color=GREY, label="VS2DT 3.3" if n == 1 else None)
    ax[1].set(xlabel="Moisture content", ylabel="Depth, m", ylim=(2, 0)); ax[1].legend(fontsize=8); save(f); r["pass"] = r["balance_percent"] < 1e-2 and max(r.get("vs3dt_minus_vs2dt_rms_head_m", [0])) < .1; return r

# ------------------------------------------------------------------ 2-D
def t05():
    "2-D wetting, Gardner soil, exact solution"
    d = T / "t05_gardner_2d"; ts = [.05, .15]; p, R, e, _ = box(d, "gardner2d", 41, 41, ts, two=True, dtmax=5e-4); f, ax = fig("t05", 1, 2, figsize=(8, 3.6), sharey=True); X, Z = np.meshgrid(R.xc, R.zc[:, 0, 0]); lv = [-.95, -.8, -.6, -.4, -.2, -.1]
    for q, a in enumerate(ax): a.contour(X, Z, gardner(X, 0, Z, ts[q], 1., None, 1., 2., -1., .5, .3), lv, colors=BLUE); a.contour(X, Z, R.get("HEAD", q + 1)[:, 0], lv, colors=RED, linestyles="dotted", linewidths=2); a.set(title=f"t = {ts[q]} d", xlabel="x, m")
    ax[0].set_ylabel("Height, m"); ax[0].plot([], color=BLUE, label="Exact"); ax[0].plot([], ":", color=RED, lw=2, label="VS3DT"); ax[0].legend(loc="lower left"); save(f); b = balance(p); return dict(rms_head_m=e, balance_percent=b, **{"pass": max(e) < .03 and b < 1e-3})

def t06():
    "2-D seepage through an earth dam (VS2DT flow example 1)"
    d = T / "t06_dam"; nx, nz = 52, 24; on = np.zeros((nz, nx), int)
    for k in range(nz): on[k, 23 - k:28 + k] = 1            # triangle of the example (rows 2-25 of VS2DT)
    v.write_array(d / "active.bin", on[:, None, :]); seep = [(k, 27 + k) for k in range(nz)][::-1]
    up = [(k, np.where(on[k])[0][0]) for k in range(nz) if (k + .5) * .5 >= 2.]; wl = -2.; toe = (nz - 1, 44, 49)
    p = v.write_input(d / "dam.in", dict(title="Seepage through an earth dam", gnx=nx, nz=nz, tmax=2000.), dict(dx=1., dz=.5, active_file="active.bin"), dict(function="vg"), [dict(kx=.0086, por=.38, alpha=.25, thr=.05, n=3.8)],
        initial=dict(kind="watertable", water_table=-12., hmin=-12.), output=dict(vtk=True, tout=[100., 500., 2000.]), periods=[dict(tper=2000., dt0=.01, dtmax=10., tmlt=1.2, bc=[f"THEAD {i+1} {i+1} 1 1 {k+1} {k+1} {wl}" for k, i in up] + [f"THEAD {toe[1]+1} {toe[2]+1} 1 1 {nz} {nz} -12."] + [f"SEEP {i+1} {i+1} 1 1 {k+1} {k+1} 0" for k, i in seep])])
    v.run(p); R = v.Results(p); r = dict(balance_percent=balance(p)); f, ax = fig("t06", 2, 1, figsize=(7.4, 5.4), sharex=True)
    for a, n in zip(ax, (1, 3)): v.plot_section(R, "HEAD", row=0, n=n, ax=a, title=f"Pressure head at {R.times[n]:g} days, m", vmin=-6, vmax=8, cmap="RdYlBu"); a.grid(False)
    w = d / "vs2dt"; v.write_vs2dt(w, "dam", [1.] * nx, [.5] * nz, on, [(1, .0086, 0, .38, .25, .05, 3.8)], [dict(tper=2000, dt0=.01, dtmax=10., dtmin=1e-5, dsmax=1., pond=100., seep=[seep], bc=[(k + 1, k + 1, i + 1, i + 1, 4, wl) for k, i in up] + [(nz, nz, toe[1] + 1, toe[2] + 1, 4, -12.)])], ("wt", 12., -12.), 2000., [100., 500., 2000.])
    if old(w):
        q = v.read_vs2dt(w, nz, nx); m = on > 0; r["vs3dt_minus_vs2dt_rms_head_m"] = [rms((R.get("HEAD", n + 1)[:, 0] - q[n][1])[m]) for n in range(3)]
        for a, n in zip(ax, (0, 2)): a.contour(R.xc, R.zc[:, 0, 20], np.where(m, q[n][1], np.nan), [0], colors="k", linestyles="dashed"); a.plot([], "k--", label="Water table, VS2DT 3.3"); a.legend(loc="upper right", fontsize=8)
    b = v.read_csv(d / "dam_balance.csv"); r["seepage_m3_per_d"] = float(b["seepage_faces_out"][-1]); save(f); r["pass"] = r["balance_percent"] < 1e-2 and max(r.get("vs3dt_minus_vs2dt_rms_head_m", [0])) < .15; return r

def t07():
    "Infiltration from a disc: radial section against the full 3-D grid, POLARIS topsoil"
    d = T / "t07_disc"; P = v.polaris_layers(polaris_site(), [.5], "m/d"); m = dict(kx=P["ksat"][0], por=P["por"][0], thr=P["thr"][0], alpha=P["alpha"][0], n=P["n"][0]); ra, te, h0 = .1, .02, -.02; per = lambda bc: [dict(tper=te, dt0=1e-6, dtmax=2e-4, tmlt=1.2, bc=bc)]; out = dict(vtk=False)
    p = v.write_input(d / "radial.in", dict(title="Disc infiltration, radial", gnx=80, nz=80, radial=True, tmax=te), dict(dx=.005, dz=.005), dict(function="vg"), [m], initial=dict(kind="head", value=-1.), output=out, periods=per([f"PHEAD 1 {round(ra/.005)} 1 1 1 1 {h0}"])); v.run(p)
    n = 40; dx = .01; xc = (np.arange(n) + .5) * dx; q = v.write_input(d / "quarter3d.in", dict(title="Disc infiltration, one quarter in 3-D", gnx=n, gny=n, nz=n, tmax=te), dict(dx=dx, dy=dx, dz=[.005] * 20 + [.015] * 20), dict(function="vg"), [m], initial=dict(kind="head", value=-1.), output=out,
        periods=per([f"PHEAD {i+1} {i+1} {j+1} {j+1} 1 1 {h0}" for j in range(n) for i in range(n) if np.hypot(xc[i], xc[j]) <= ra])); v.run(q, 2)
    A, B = v.read_csv(d / "radial_balance.csv"), v.read_csv(d / "quarter3d_balance.csv"); ia, ib = float(A["cum_in"][-1]), 4 * float(B["cum_in"][-1]); R, Q = v.Results(p), v.Results(q); r = dict(volume_radial_m3=ia, volume_3d_m3=ib, difference_percent=100 * (ib / ia - 1), balance_percent=max(balance(p), balance(q)))
    w = d / "vs2dt"; t = np.ones((80, 80), int); v.write_vs2dt(w, "disc", [.005] * 80, [.005] * 80, t, [(1, m["kx"], 0, m["por"], m["alpha"], m["thr"], m["n"])], [dict(tper=te, dt0=1e-6, dtmax=2e-4, dtmin=1e-10, bc=[(1, 1, 1, 20, 1, h0)])], -1., te, [te], rad=True, eps=1e-5)
    f, ax = fig("t07", 1, 2, figsize=(8.4, 3.5)); ax[0].plot(A["time"] * 1440, A["cum_in"] * 1e3, color=BLUE, label="Radial section"); ax[0].plot(B["time"][::6] * 1440, 4e3 * B["cum_in"][::6], "o", ms=3, color=RED, label="3-D grid"); ax[0].set(xlabel="Minutes", ylabel="Infiltration, litres"); ax[0].legend()
    lv = [-.9, -.5, -.2, -.1]; ax[1].contour(R.xc, -R.zc[:, 0, 0], R.get("HEAD")[:, 0], lv, colors=BLUE); ax[1].contour(Q.xc, -Q.zc[:, 0, 0], Q.get("HEAD")[:, 0], lv, colors=RED, linestyles="dotted", linewidths=2)
    if old(w): h = v.read_vs2dt(w, 80, 80)[-1][1]; ax[1].contour(R.xc, -R.zc[:, 0, 0], h, lv, colors="k", linestyles="dashed", linewidths=.8); r["radial_vs3dt_minus_vs2dt_rms_head_m"] = rms(R.get("HEAD")[:, 0] - h)
    for c, s, l in ((BLUE, "-", "Radial section"), (RED, ":", "3-D grid"), ("k", "--", "VS2DT 3.3, radial")): ax[1].plot([], [], s, color=c, label=l)
    ax[1].set(xlabel="Distance from centre, m", ylabel="Depth, m", ylim=(.3, 0), xlim=(0, .35)); ax[1].legend(fontsize=8, loc="lower right"); save(f); r["pass"] = abs(r["difference_percent"]) < 5 and r["balance_percent"] < 1e-2; return r

def t08():
    "2-D trench in layered POLARIS soil with a solute"
    d = T / "t08_trench"; th = [.05, .10, .15, .30, .40, 1.0]; P = v.polaris_layers(polaris_site(), th, "m/d"); nx, nz, dx, dz = 60, 40, .05, .05; k0 = np.searchsorted(np.cumsum(th), (np.arange(nz) + .5) * dz)
    mats = [dict(kx=P["ksat"][m], ss=0., por=P["por"][m], thr=P["thr"][m], alpha=P["alpha"][m], n=P["n"][m], al=.05, ath=.005, dm=1e-4) for m in range(6)]; W, q = 10, .15; bc = lambda c: [f"FLUX 1 {W} 1 1 1 1 {q} CIN {c}", f"PHEAD 1 {nx} 1 1 {nz} {nz} 0.025"]
    S = dict(title="Trench with a solute, POLARIS soils", gnx=nx, nz=nz, transport=True, tmax=6.); G = dict(dx=dx, dz=dz); Z = [dict(id=int(m) + 1, k1=k + 1, k2=k + 1) for k, m in enumerate(k0)]; ini = dict(kind="watertable", water_table=-1.95, hmin=-1.)
    mk = lambda n, adv, w: v.write_input(d / f"{n}.in", S, G, dict(function="vg"), mats, zones=Z, solver=dict(advection=adv, tweight=w), initial=ini, output=dict(tout=[2., 4., 6.]), periods=[dict(tper=2., dt0=1e-3, dtmax=.02, tmlt=1.2, pond=.1, bc=bc(1.)), dict(tper=4., dt0=1e-3, dtmax=.02, tmlt=1.2, pond=.1, bc=bc(0.))])
    p, p2 = mk("trench", "upstream", 1.), mk("trench_tvd", "tvd", .5); v.run(p); v.run(p2); R, R2 = v.Results(p), v.Results(p2); b = v.read_csv(d / "trench_balance.csv"); r = dict(balance_percent=max(balance(p), balance(p2)), solute_error_percent=abs(float(b["solute_error_percent"][-1])))
    w = d / "vs2dt"; v.write_vs2dt(w, "trench", [dx] * nx, [dz] * nz, np.repeat(k0[:, None] + 1, nx, 1), [(1, m["kx"], 0, m["por"], m["alpha"], m["thr"], m["n"]) for m in mats], [dict(tper=t, dt0=1e-3, dtmax=.02, pond=.1, bc=[(1, 1, 1, W, 2, q, 0, c), (nz, nz, 1, nx, 1, .025, 0, 0.)]) for t, c in ((2., 1.), (4., 0.))], ("wt", 1.95, -1.), 6., [2., 4., 6.], trans=dict(cis=False, cit=False, sorp=False, eps1=1e-6, ht=[(.05, .005, 1e-4, 0, 0, 0, 1)] * 6))
    f, ax = fig("t08", 1, 2, figsize=(8.6, 3.5), sharey=True); lv = [.1, .3, .5, .7, .9]
    for a, n in zip(ax, (1, 3)): v.plot_section(R, "CONC", row=0, n=n, ax=a, title=f"Concentration at {R.times[n]:g} days", vmin=0, vmax=1, water_table=False); a.grid(False)
    if old(w):
        g = v.read_vs2dt(w, nz, nx, True); g = [next(x for x in g if abs(x[0] - t) < 1e-6) for t in (2., 4., 6.)]; r["vs3dt_minus_vs2dt_rms_head_m"] = [rms(R.get("HEAD", n + 1)[:, 0] - g[n][1]) for n in range(3)]; r["vs3dt_minus_vs2dt_rms_conc"] = [rms(R.get("CONC", n + 1)[:, 0] - g[n][2]) for n in range(3)]
        for a, n in zip(ax, (0, 2)): a.contour(R.xc, R.zc[:, 0, 0], g[n][2], lv, colors="k", linewidths=.8, linestyles="dashed"); a.plot([], "k--", lw=.8, label="VS2DT 3.3"); a.legend(loc="lower right")
    save(f); r["pass"] = r["balance_percent"] < .01 and r["solute_error_percent"] < .05 and max(r.get("vs3dt_minus_vs2dt_rms_conc", [0])) < .02; return r

# ------------------------------------------------------------------ 3-D
def t09():
    "3-D wetting, Gardner soil, exact solution (after Tracy, 2006)"
    d = T / "t09_gardner_3d"; e = {}; ts = [.05]
    for n in (11, 21, 41): p, R, x, _ = box(d, f"steady{n}", n, n, [5.], three=True, steady=True, np_=2 if n > 21 else 1); e[n] = x[0]
    p, R, x, _ = box(d, "transient", 21, 21, ts, three=True, dtmax=5e-4, np_=2); o = [float(np.log2(e[11] / e[21])), float(np.log2(e[21] / e[41]))]
    f, ax = fig("t09", 1, 2, figsize=(8.4, 3.5)); N = 10; ax[0].plot(gardner(.5, .5, np.linspace(0, 1, 200), ts[0], 1., 1., 1., 2., -1., .5, .3), np.linspace(0, 1, 200), color=BLUE, label="Exact"); ax[0].plot(R.get("HEAD", 1)[:, N, N], R.zc[:, N, N], "o", ms=3.5, color=RED, label="VS3DT, 21 x 21 x 21"); ax[0].set(xlabel="Pressure head at the centre, m", ylabel="Height, m", title=f"t = {ts[0]} d"); ax[0].legend()
    h = np.array([1 / (n - 1) for n in e]); ax[1].loglog(h, list(e.values()), "o-", color=RED, label="VS3DT"); ax[1].loglog(h, e[41] * (h / h[-1]) ** 2, "--", color=GREY, label="Second order"); ax[1].set(xlabel="Cell size, m", ylabel="RMS head error, m", title="Steady flow"); ax[1].legend(); save(f)
    return dict(steady_rms_head_m=e, order=o, transient_rms_head_m=x, balance_percent=balance(p), **{"pass": o[-1] > 1.7 and x[0] < .05})

def t10():
    "3-D plume in flow oblique to the grid, exact solution"
    d = T / "t10_plume"; n = (60, 50, 40); h = .5; vel = np.array([.10, .06, .04]); th, Ks, al, at = .3, 10., .5, .05; t0, t1 = 20., 60.; G = vel * th / Ks; x, y = (np.arange(n[0]) + .5) * h, (np.arange(n[1]) + .5) * h; z = -(np.arange(n[2]) + .5) * h; s = np.linalg.norm(vel); u = vel / s
    Z, Y, X = np.meshgrid(z, y, x, indexing="ij"); c0 = np.array([7., 7., -14.]); vup = np.array([vel[0], vel[1], vel[2]])
    def ex(t):
        r = np.stack([X - c0[0] - vup[0] * (t - t0), Y - c0[1] - vup[1] * (t - t0), Z - c0[2] - vup[2] * (t - t0)]); l = np.tensordot(u, r, 1); q2 = (r ** 2).sum(0) - l ** 2; return (t0 / t) ** 1.5 * np.exp(-l ** 2 / (4 * al * s * t) - q2 / (4 * at * s * t))
    v.write_array(d / "conc0.bin", ex(t0)); H = 50 - (G[0] * X + G[1] * Y + G[2] * Z); v.write_array(d / "head0.bin", H); ed = np.zeros(n[::-1], bool); ed[0] = ed[-1] = True; ed[:, 0] = ed[:, -1] = True; ed[:, :, 0] = ed[:, :, -1] = True; k, j, i = np.where(ed)
    (d / "sides.txt").write_text("\n".join(f"THEAD {a+1} {a+1} {b+1} {b+1} {c+1} {c+1} {q:.12g}" for a, b, c, q in zip(i, j, k, H[ed]))); r = {}; f, ax = fig("t10", 1, 2, figsize=(8.8, 3.6)); E = ex(t1); r["mass_check"] = None
    def one(sch):
        p = v.write_input(d / f"{sch}.in", dict(title="Plume oblique to the grid", gnx=n[0], gny=n[1], nz=n[2], transport=True, tmax=t1 - t0), dict(dx=h, dy=h, dz=h), dict(function="vg"), [dict(kx=Ks, por=th, thr=.05, alpha=1., n=2., al=al, ath=at)], solver=dict(advection=sch, tweight=.5, hclose=1e-8, rclose=1e-9, lintol=1e-6), initial=dict(kind="totalhead", head_file="head0.bin", conc_file="conc0.bin"), output=dict(vtk=False), periods=[dict(tper=t1 - t0, dt0=.5, dtmax=.5, tmlt=1., sterr=1e-6, bc=["FILE sides.txt"])])
        v.run(p, 2); return v.Results(p)
    for sch in ("tvd", "central"):
        R = one(sch); C = R.get("CONC"); r[f"peak_{sch}"] = float(C.max()); r[f"rms_over_peak_{sch}"] = rms((C - E)[E > .01 * E.max()]) / float(E.max()); m = C * h ** 3; r[f"centre_error_m_{sch}"] = float(np.linalg.norm([(m * q).sum() / m.sum() - (E * q).sum() / E.sum() for q in (X, Y, Z)]))
        w = lambda A: [float((A * np.tensordot(q, np.stack([X, Y, Z]) - np.array([(A * g).sum() / A.sum() for g in (X, Y, Z)])[:, None, None, None], 1) ** 2).sum() / A.sum()) for q in (u, np.array([-u[1], u[0], 0]) / np.hypot(u[0], u[1]))]; r[f"variance_along_across_{sch}"] = w(C)
    r["variance_along_across_exact"] = w(E); r["peak_exact"] = float(E.max()); r.pop("mass_check"); kk = np.unravel_index(E.argmax(), E.shape); lv = np.array([.05, .2, .5, .8]) * E.max()
    ax[0].contour(x, y, E[kk[0]], lv, colors=BLUE); ax[0].contour(x, y, C[kk[0]], lv, colors=RED, linestyles="dotted", linewidths=2); ax[0].set(aspect="equal", xlabel="x, m", ylabel="y, m", title="Map through the plume centre"); ax[1].contour(x, z, E[:, kk[1]], lv, colors=BLUE); ax[1].contour(x, z, C[:, kk[1]], lv, colors=RED, linestyles="dotted", linewidths=2); ax[1].set(aspect="equal", xlabel="x, m", ylabel="Elevation, m", title="Vertical section"); ax[0].plot([], color=BLUE, label="Exact"); ax[0].plot([], ":", lw=2, color=RED, label="VS3DT"); ax[0].legend(loc="lower right", fontsize=8); save(f)
    r["pass"] = r["rms_over_peak_central"] < .05 and r["centre_error_m_central"] < .05; return r

def hillslope(d, name, periods, solver=None, transport=True, np_=4, out=None, threads=1):
    z = np.load(T / "data" / "hillslope.npz"); raw = {k: z[k] for k in v.POLARIS_VARS}; top = z["dem"]; ny, nx = top.shape; th = [.05, .10, .15, .30, .40, 1.0, 1.0, 1.5, 2.0, 2.5, 3.0, 3.0]; P = v.polaris_layers(raw, th, "m/d")
    for k, a in (("ksat", P["ksat"]), ("alpha", P["alpha"]), ("n", P["n"]), ("por", P["por"]), ("thr", P["thr"]), ("top", top)): v.write_array(d / f"{k}.bin", a)
    S = dict(title="Hillslope and stream, POLARIS soils", gnx=nx, gny=ny, nz=len(th), transport=transport, tmax=sum(p["tper"] for p in periods)); depth = np.where(z["stream"] > 0, .2, np.minimum(2.5, .25 + .35 * (top - z["low"]))); v.write_array(d / "wt.bin", top - depth)
    return v.write_input(d / f"{name}.in", S, dict(dx=float(z["cell"]), dy=float(z["cell"]), dz=th, top_file="top.bin", x0=float(z["x0"]), y0=float(z["y0"])), dict(function="vg", air_entry=.02), [dict(ss=1e-4, kz_ratio=.2, al=10., ath=1., atv=.1, dm=1e-4)], soil_arrays=dict(ksat_file="ksat.bin", por_file="por.bin", thr_file="thr.bin", alpha_file="alpha.bin", n_file="n.bin"),
        solver=dict(advection="tvd", weighting="upstream", **(solver or {})), initial=dict(kind="watertable", wt_file="wt.bin", hmin=-2.), et=dict(npv=1, etcyc=1., pev=.001, sres=4., ha=-100., pet=.003, rtdep=1., rtbot=1., rttop=5., hroot=-80.), output=out or dict(tout=[2., 5., 10., 20.]), periods=periods), z

def t11():
    "3-D hillslope with terrain-following layers and cell-by-cell POLARIS soils"
    d = T / "t11_hillslope"; z = np.load(T / "data" / "hillslope.npz"); s = np.argwhere(z["stream"] > 0); f0 = z["field"]; rec = [f"SEEP 1 {f0.shape[1]} 1 {f0.shape[0]} 1 1 0"]; ch = [f"SEEP {i+1} {i+1} {j+1} {j+1} 1 4 0" for j, i in s]
    rain = np.where(f0 > 0, .03, .03); v.write_array(d / "rain.bin", rain[None]); fl = "\n".join(f"FLUX {i+1} {i+1} {j+1} {j+1} 1 1 0.03 CIN {1.0 if f0[j,i] > 0 else 0.0}" for j in range(f0.shape[0]) for i in range(f0.shape[1])); d.mkdir(exist_ok=True); (d / "rain.txt").write_text(fl)
    base = dict(dt0=1e-3, dtmax=.25, tmlt=1.3, pond=0., plants=True, evap=False); per = [dict(base, tper=2., bc=["FILE rain.txt"] + ch), dict(base, tper=18., evap=True, bc=rec + ch + [f"EVAP 1 {f0.shape[1]} 1 {f0.shape[0]} 1 1 0"])]
    p, z = hillslope(d, "hillslope", per); t = time.time(); v.run(p, 4); wall = time.time() - t; R = v.Results(p); b = v.read_csv(d / "hillslope_balance.csv"); r = dict(cells=int(R.nx * R.ny * R.nz), balance_percent=balance(p), solute_error_percent=abs(float(b["solute_error_percent"][-1])), wall_s_4_processes=wall, cum_in_m3=float(b["cum_in"][-1]), steps=len(b["time"]))
    f = plt.figure(figsize=(9.6, 7.2), constrained_layout=True); ax = f.subplots(2, 2); f._out = T / "figures" / "t11.png"; R.x, R.y = R.x - R.x[0], R.y - R.y[0]; dw = R.zb[0] - R.water_table(2)
    v.plot_map(R, dw, ax=ax[0, 0], title="Depth to water at 5 days, m", cmap="YlGnBu_r", unit="m"); v.plot_map(R, "THETA", depth=.2, n=1, ax=ax[0, 1], title="Moisture content, 0.2 m deep, 2 days"); j = int(np.argmax(f0.sum(1))); v.plot_section(R, "THETA", row=j, n=2, ax=ax[1, 0], title="Moisture content, west-east slice, 5 days"); v.plot_section(R, "CONC", row=j, n=4, ax=ax[1, 1], title="Solute, west-east slice, 20 days", vmin=0, vmax=1)
    for a in ax.flat: a.grid(False)
    save(f); a = v.plot_3d(R, "THETA", n=1, cut=(R.nx // 2, R.ny // 2), title="Moisture content at 2 days, corner removed"); a.figure.savefig(T / "figures" / "t11_3d.png", bbox_inches="tight"); plt.close(a.figure); r["pass"] = r["balance_percent"] < .05 and r["solute_error_percent"] < .5; return r

# ------------------------------------------------------------------ Voronoi grids
def edge_cells(m):
    "cells with a side on the outer edge of the grid"
    c = {}
    for i, q in enumerate(m.cells):
        for a, b in zip(q, np.roll(q, -1)): c.setdefault((min(a, b), max(a, b)), []).append(i)
    return np.unique([i for o in c.values() if len(o) == 1 for i in o])

def t12():
    "Voronoi grid: 3-D wetting, Gardner soil, exact solution (after Tracy, 2006)"
    d = T / "t12_voronoi_gardner"; L, al, hr, Ks, dth = 1., 2., -1., .5, .3; e, size, bal = {}, {}, []; E = lambda x, y, z, t: gardner(x, y, z, t, 1., 1., L, al, hr, Ks, dth)
    def make(name, h, nz, t, dtmax, solver=None):
        m, _ = vv.make_voronoi([(0, 0), (1, 0), (1, 1), (0, 1)], near=h, far=h, log=lambda s: None); vv.write_voronoi(d / f"{name}.vor", m); dz = L / (nz - 1); z = L - np.arange(nz) * dz; rim = edge_cells(m); te = t or 5.
        ex = np.array([E(m.x, m.y, q, None) for k, q in enumerate(z)]); bc = [f"PHEAD 1 {m.n} 1 1 {nz} {nz} {hr}"] + [f"PHEAD {i+1} {i+1} 1 1 1 1 {ex[0, i]:.15g}" for i in range(m.n)]
        if t is None: bc += [f"PHEAD {i+1} {i+1} 1 1 {k+1} {k+1} {ex[k, i]:.15g}" for i in rim for k in range(nz)]
        p = v.write_input(d / f"{name}.in", dict(title="Gardner soil on a Voronoi grid, exact solution", nz=nz, tmax=te), dict(voronoi_file=f"{name}.vor", dz=dz, top=L + dz / 2), dict(function="gardner"), [dict(kx=Ks, por=.45, thr=.15, alpha=al)], solver=dict(hclose=1e-7, rclose=1e-8, lintol=1e-4, **(solver or {})),
            initial=dict(kind="head", value=hr), output=dict(vtk=False), periods=[dict(tper=te, dt0=1e-5, dtmax=dtmax, tmlt=1.2, bc=bc)]); return p, m, ex
    for n in (10, 20, 40):
        p, m, ex = make(f"steady{n}", 1 / n, n + 1, None, 1e30); v.run(p, 2 if n > 20 else 1); R = v.Results(p); e[n] = rms(R.get("HEAD") - ex); size[n] = float(np.sqrt(m.area.mean())); bal.append(balance(p))
    H = {}                                                                             # every solver and number of processes on the middle grid
    for name, np_, th, s in (("p1", 1, 1, None), ("p4", 4, 1, None), ("omp4", 1, 4, None), ("ilu", 2, 1, dict(precond="ilu")), ("line", 2, 1, dict(precond="line")), ("picard", 2, 1, dict(method="picard"))):
        p, m, ex = make(name, .05, 21, None, 1e30, s); v.run(p, np_, th); H[name] = v.Results(p).get("HEAD")
    o = [float(np.log(e[a] / e[b]) / np.log(size[a] / size[b])) for a, b in ((10, 20), (20, 40))]; f, ax = fig("t12", 1, 2, figsize=(8.6, 3.8)); p = d / "steady20.in"; R = v.Results(p); v.plot_map(R, "HEAD", k=5, ax=ax[0], grid=True, title="Pressure head 0.25 m deep, m"); ax[0].grid(False)
    s = np.array([size[n] for n in e]); ax[1].loglog(s, list(e.values()), "o-", color=RED, label="VS3DT, Voronoi"); ax[1].loglog(s, e[40] * (s / s[-1]) ** 2, "--", color=GREY, label="Second order"); ax[1].set(xlabel="Cell size, m", ylabel="RMS head error, m", title="Steady flow"); ax[1].legend(); save(f)
    r = dict(steady_rms_head_m=e, cell_size_m=size, order=o, balance_percent=max(bal), largest_difference_from_one_process_m={k: float(np.abs(a - H["p1"]).max()) for k, a in H.items() if k != "p1"}); r["pass"] = e[40] < 1e-3 and o[-1] > 1.2 and max(r["largest_difference_from_one_process_m"].values()) < 1e-5 and r["balance_percent"] < .01; return r

def t13():
    "Voronoi grid: 3-D plume in uniform flow, exact solution"
    d = T / "t13_voronoi_plume"; h = .5; nz = 40; vel = np.array([.10, .06, .04]); th, Ks, al, at = .3, 10., .5, .05; t0, t1 = 20., 60.; G = vel * th / Ks; s = np.linalg.norm(vel); u = vel / s
    m, _ = vv.make_voronoi([(0, 0), (30, 0), (30, 25), (0, 25)], near=h, far=h, log=lambda q: None); vv.write_voronoi(d / "plume.vor", m); z = -(np.arange(nz) + .5) * h; Z = np.repeat(z[:, None], m.n, 1); X, Y = np.broadcast_to(m.x, Z.shape), np.broadcast_to(m.y, Z.shape); V = m.area * h
    def ex(t):
        r = np.stack([X - 7 - vel[0] * (t - t0), Y - 7 - vel[1] * (t - t0), Z + 14 - vel[2] * (t - t0)]); l = np.tensordot(u, r, 1); q2 = (r ** 2).sum(0) - l ** 2; return (t0 / t) ** 1.5 * np.exp(-l ** 2 / (4 * al * s * t) - q2 / (4 * at * s * t))
    H = 50 - (G[0] * X + G[1] * Y + G[2] * Z); v.write_array(d / "conc0.bin", ex(t0)); v.write_array(d / "head0.bin", H); ed = np.zeros(Z.shape, bool); ed[0] = ed[-1] = True; ed[:, edge_cells(m)] = True
    (d / "sides.txt").write_text("\n".join(f"THEAD {i+1} {i+1} 1 1 {k+1} {k+1} {H[k, i]:.12g}" for k, i in np.argwhere(ed))); E = ex(t1); r = {}; f, ax = fig("t13", 1, 2, figsize=(8.8, 3.6))
    for sch in ("tvd", "central"):
        p = v.write_input(d / f"{sch}.in", dict(title="Plume on a Voronoi grid", nz=nz, transport=True, tmax=t1 - t0), dict(voronoi_file="plume.vor", dz=h), dict(function="vg"), [dict(kx=Ks, por=th, thr=.05, alpha=1., n=2., al=al, ath=at)], solver=dict(advection=sch, tweight=.5, hclose=1e-8, rclose=1e-9, lintol=1e-6), initial=dict(kind="totalhead", head_file="head0.bin", conc_file="conc0.bin"), output=dict(vtk=False),
            periods=[dict(tper=t1 - t0, dt0=.5, dtmax=.5, tmlt=1., sterr=1e-6, bc=["FILE sides.txt"])]); v.run(p, 2); R = v.Results(p); C = R.get("CONC"); M = C * V; g = lambda A, q: (A * V * q).sum() / (A * V).sum()
        r[f"peak_{sch}"] = float(C.max()); r[f"rms_over_peak_{sch}"] = rms((C - E)[E > .01 * E.max()]) / float(E.max()); r[f"centre_error_m_{sch}"] = float(np.linalg.norm([g(C, q) - g(E, q) for q in (X, Y, Z)])); r[f"mass_error_percent_{sch}"] = float(100 * (M.sum() / (ex(t0) * V).sum() - 1))
        w = lambda A: [float(g(A, np.tensordot(q, np.stack([X - g(A, X), Y - g(A, Y), Z - g(A, Z)]), 1) ** 2)) for q in (u, np.array([-u[1], u[0], 0]) / np.hypot(u[0], u[1]))]; r[f"variance_along_across_{sch}"] = w(C)
    inner = ~ed; r["flow_error_percent"] = float(100 * np.hypot(R.get("VX") - th * vel[0], R.get("VY") - th * vel[1])[inner].max() / (th * np.hypot(*vel[:2]))); r["variance_along_across_exact"] = w(E); r["peak_exact"] = float(E.max()); k = int(np.unravel_index(E.argmax(), E.shape)[0]); lv = np.array([.05, .2, .5, .8]) * E.max(); rw = int(np.argmin(abs(R.yc - g(E, Y))))
    import matplotlib.tri as tri
    a = tri.Triangulation(m.x, m.y); ax[0].tricontour(a, E[k], lv, colors=BLUE); ax[0].tricontour(a, C[k], lv, colors=RED, linestyles="dotted", linewidths=2); ax[0].set(aspect="equal", xlabel="x, m", ylabel="y, m", title="Map through the plume centre"); v.plot_section(R, "CONC", row=rw, ax=ax[1], water_table=False, vmin=0, vmax=float(C.max()), title="West-east section, concentration"); ax[1].grid(False); ax[0].plot([], color=BLUE, label="Exact"); ax[0].plot([], ":", lw=2, color=RED, label="VS3DT"); ax[0].legend(loc="lower right", fontsize=8); save(f)
    r["pass"] = r["rms_over_peak_central"] < .06 and r["centre_error_m_central"] < .1 and abs(r["mass_error_percent_central"]) < .1; return r

def t14():
    "Watershed, streams and Voronoi grid from only a DEM and an outlet"
    d = T / "t14_dem_outlet"; c = 10.; nx, ny = 240, 200; x, y = (np.arange(nx) + .5) * c, (np.arange(ny) + .5) * c; X, Y = np.meshgrid(x, y); rng = np.random.default_rng(3)
    z = 20 + .004 * (2400 - X) + .03 * np.minimum(abs(Y - 500), abs(Y - 1500)); z += rng.uniform(-.02, .02, z.shape)       # two valleys that fall to the east, with noise that makes hollows
    z[:, 118:122] += np.where(np.abs(Y[:, 118:122] - 500) < 60, 1.5, 0)                       # a road fill across the valley
    lines = []; w = ww.delineate(z, (0., 0.), c, (2000., 530.), .1, 60., log=lines.append); exact = (2000 * 1000) / 1e6; m, on = vv.make_voronoi(w["boundary"], ww.smooth_lines(w["streams"], c), 30., 80., log=lines.append); f, ax = fig("t14", 1, 2, figsize=(9.6, 4.2))
    top = m.cell_mean(np.where(w["mask"], z, np.nan), w["x"], w["y"]); LAY = [.2, .3, .5, 1, 2, 4]; vv.write_voronoi(d / "grid.vor", m); v.write_array(d / "top.bin", top); S = dict(nz=len(LAY), tmax=100.); G = dict(voronoi_file="grid.vor", dz=LAY, top_file="top.bin"); M = [dict(kx=2., kz_ratio=.2, ss=1e-5, por=.42, thr=.05, alpha=4., n=1.6)]
    p = v.write_input(d / "still.in", dict(title="Still water under sloping layers", **S), G, dict(function="vg"), M, solver=dict(weighting="upstream", hclose=1e-7, rclose=1e-9, lintol=1e-6), initial=dict(kind="totalhead", value=20.), output=dict(vtk=False), periods=[dict(tper=100., dt0=.1, dtmax=10., tmlt=1.5)]); v.run(p, 2); R = v.Results(p); still = float(np.abs(R.total_head() - 20.).max()); q = float(max(np.abs(R.get(n)).max() for n in ("VX", "VY", "VZ")))
    p = v.write_input(d / "rain.in", dict(title="Rain on a watershed from a DEM and an outlet", **S), G, dict(function="vg"), M, solver=dict(weighting="upstream"), initial=dict(kind="watertable", wt_depth=1., hmin=-3.), output=dict(vtk=True, tout=[10., 100.]), periods=[dict(tper=10., dt0=.01, dtmax=.5, pond=0., bc=[f"FLUX 1 {m.n} 1 1 0 0 .02"]), dict(tper=90., dt0=.01, dtmax=5., clear=True, bc=[f"SEEP 1 {m.n} 1 1 0 0 0"])]); v.run(p, 4); R = v.Results(p)
    r = dict(area_km2=w["area_km2"], exact_area_km2=exact, stream_km=sum(l.length for l in w["streams"]) / 1000, columns=m.n, grid_area_error_percent=float(100 * (m.area.sum() / 1e6 / exact - 1)), still_water_head_change_m=still, still_water_largest_velocity_m_per_d=q, balance_percent=balance(p))
    v.plot_map(R, R.zb[0], ax=ax[0], grid=True, cmap="gist_earth", unit="m", title="Land surface, grid and streams"); [ax[0].plot(*l.xy, color=BLUE, lw=1.6) for l in w["streams"]]; ax[0].plot(*w["outlet"], "*", color=RED, ms=13); v.plot_map(R, np.fmax(R.zb[0] - R.water_table(), 0), ax=ax[1], cmap="YlGnBu_r", unit="m", title="Depth to water after 100 days"); [a.grid(False) for a in ax]; save(f)
    r["pass"] = abs(r["area_km2"] / exact - 1) < .03 and abs(r["grid_area_error_percent"]) < 3 and still < 1e-6 and q < 1e-6 and r["balance_percent"] < .01; return r

def t15():
    "Rooting depth and plant demand by column, on two processes, against single columns"
    d = T / "t15_vegetation"; root, pt, pe = np.array([[.3, 1., 3.], [0., 1.8, .7]]), np.array([[.4, .85, 1.1], [0., 1., .6]]), np.array([[.6, .15, .1], [1.05, 0., .3]]); dz = [.05, .1, .15, .2, .5, .5, 1., 1.5]; nz = len(dz)
    et = dict(npv=1, etcyc=1., pev=.002, sres=40., ha=-100., pet=.005, rtbot=.5, rttop=3., hroot=-80.); M = [dict(kx=.5, ss=1e-5, por=.42, thr=.05, alpha=3., n=1.6)]; S = dict(solver=dict(weighting="upstream", hclose=1e-7, rclose=1e-9), initial=dict(kind="watertable", wt_depth=2.5, hmin=-3.), output=dict(vtk=False, tout=[30.]))
    per = lambda nx, ny: [dict(tper=10., dt0=.001, dtmax=.1, tmlt=1.3, evap=True, plants=True, bc=[f"FLUX 1 {nx} 1 {ny} 0 0 {q}", f"EVAP 1 {nx} 1 {ny} 0 0 0"]) for q in (0., .004, 0.)]
    f = {n: v.write_array(d / f"{n}.bin", a) for n, a in (("rtdep", root), ("pet", pt), ("pev", pe))}
    p = v.write_input(d / "map.in", dict(title="Vegetation by column", nz=nz, gnx=3, gny=2, tmax=30.), dict(dx=1e5, dy=1e5, dz=dz), dict(function="vg"), M, et=dict(et, rtdep=.9, rtdep_file=f["rtdep"], pet_factor_file=f["pet"], pev_factor_file=f["pev"]), periods=per(3, 2), **S); v.run(p, 2); R = v.Results(p); H = R.get("HEAD"); b = v.read_csv(d / "map_balance.csv"); worst, E, W = 0., 0., np.zeros((2, 3))
    for j in range(2):
        for i in range(3):
            q = v.write_input(d / f"one_{j}{i}.in", dict(title="One column", nz=nz, tmax=30.), dict(dx=1e5, dy=1e5, dz=dz), dict(function="vg"), M, et=dict(et, rtdep=root[j, i], pet=.005 * pt[j, i], pev=.002 * pe[j, i]), periods=per(1, 1), **S); v.run(q); worst = max(worst, float(np.abs(v.Results(q).get("HEAD")[:, 0, 0] - H[:, j, i]).max())); c = v.read_csv(str(q)[:-3] + "_balance.csv"); W[j, i] = float((c["transpiration_out"] * c["dt"]).sum()); E += W[j, i]
    both = float((b["transpiration_out"] * b["dt"]).sum()); r = dict(largest_head_difference_m=worst, transpiration_difference_percent=100 * abs(both / E - 1), transpiration_mm=(W / 1e10 * 1000).round(1).tolist(), balance_percent=balance(p)); g, ax = fig("t15", figsize=(6.4, 3.6)); z = -(np.cumsum(dz) - np.array(dz) / 2)
    for (j, i), k in zip(((1, 0), (0, 0), (0, 1), (0, 2)), (GREY, RED, GREEN, BLUE)): ax.plot(H[:, j, i], z, color=k, marker="o", ms=3, label=f"roots {root[j, i]:g} m, demand x {pt[j, i]:g}")
    ax.set(xlabel="Pressure head after 30 days, m", ylabel="Elevation, m"); ax.legend(fontsize=8); save(g); r["pass"] = worst < 1e-3 and r["transpiration_difference_percent"] < .05 and r["balance_percent"] < .01; return r

def t16():
    "Thin clay bed inside a thick model layer, and rain of hourly and daily weather"
    import csv, vs3dt_sources as q
    d = T / "t16_geology"; d.mkdir(exist_ok=True); dz = [.5, 1.5, 3., 5., 5., 5.]; b = np.cumsum(dz); one = np.ones((1, 1)); soil = dict(ksat=np.full((6, 1, 1), 1.), por=np.full((6, 1, 1), .4), thr=np.full((6, 1, 1), .05), alpha=np.full((6, 1, 1), 3.), n=np.full((6, 1, 1), 1.8))
    rows = [q.rock_row(1, "Sand", "sand", "coarse sediment"), q.rock_row(2, "Clay bed", "clay", "fine sediment"), q.rock_row(3, "Sand below", "sand", "coarse sediment")]; rows[0].update(k_m_day=10., kz_ratio=.5); rows[1].update(k_m_day=1e-3, kz_ratio=.2); rows[2].update(k_m_day=8., kz_ratio=.25); q.write_table(d / "units.csv", rows)
    A = q.bed_shares({1: 21. * one, 2: 13.3 * one, 3: 12.9 * one}, 20. * one, dz, 2.); kz, ss = q.apply_geology(soil, A, d / "units.csv", .5, 1e-5); total = float(np.abs(sum(A.values())[:, 0, 0] - [0, 0, 1, 1, 1, 1]).max())      # clay from 6.7 to 7.1 m, inside the layer from 5 to 10 m
    f = {k + "_file": v.write_array(d / f"{k}.bin", a) for k, a in (("ksat", soil["ksat"]), ("kz_ratio", kz), ("ss", ss), ("por", soil["por"]), ("thr", soil["thr"]), ("alpha", soil["alpha"]), ("n", soil["n"]))}
    p = v.write_input(d / "bed.in", dict(title="Flow across a thin clay bed", nz=6, tmax=2000.), dict(dx=1., dy=1., dz=dz), dict(function="vg"), [dict(kx=1., por=.4, thr=.05, alpha=3., n=1.8)], soil_arrays=f, solver=dict(hclose=1e-8, rclose=1e-10), initial=dict(kind="head", value=5.), output=dict(vtk=False), periods=[dict(tper=2000., dt0=.01, dtmax=100., tmlt=1.5, bc=["THEAD 1 1 1 1 1 1 5.", "THEAD 1 1 1 1 6 6 2."])]); v.run(p); B = v.read_csv(d / "bed_balance.csv"); names = [k for k in B if "head" in k and k.endswith("_in")]; flow = float(B[names[0]][-1])
    top, low = .25, b[4] + 2.5; beds = ((0, 2, .5), (2, 6.7, 5.), (6.7, 7.1, 2e-4), (7.1, 20.5, 2.)); exact = 3. / sum(max(0., min(low, z1) - max(top, z0)) / k for z0, z1, k in beds); H = np.zeros((3, 24)); H[0, 5:8] = 4, 10, 2; H[2, 0] = 7; D = dict(rain=H.sum(1), eto=np.array([3., 4., 2.])); q.write_table(d / "hourly.csv", [dict(date=f"2026-01-0{n + 1}", **{f"h{m:02d}": x for m, x in enumerate(h)}) for n, h in enumerate(H)]); P, Q = q.weather_periods(D), q.weather_periods(D, d / "hourly.csv"); rain = [sum(a[0] * a[1] for a in w) * 1000 for w in (P, Q)]; demand = [sum(a[0] * a[2] for a in w) * 1000 for w in (P, Q)]
    r = dict(flow_m_per_d=flow, exact_flow_m_per_d=exact, flow_error_percent=100 * abs(flow / exact - 1), share_error=total, rain_mm=rain, demand_mm=demand, hourly_periods=len(Q)); g, ax = fig("t16", figsize=(5., 3.6)); h = v.Results(p).total_head()[:, 0, 0]; ax.plot(h, 20 - (b - np.array(dz) / 2), "o-", color=BLUE, label="VS3DT layers"); ax.axhspan(12.9, 13.3, color=RED, alpha=.5, lw=0, label="clay bed, 0.4 m"); [ax.axhline(20 - e, color="#bbbbbb", lw=.6) for e in b]; ax.set(xlabel="Total head, m", ylabel="Elevation, m"); ax.grid(False); ax.legend(); save(g)
    r["pass"] = r["flow_error_percent"] < .1 and total < 1e-9 and max(abs(x - 23) for x in rain) < 1e-9 and max(abs(x - 9) for x in demand) < 1e-9; return r

# ------------------------------------------------------------------ water on the land surface
def t17():
    "Runoff from a sloping plane, exact kinematic-wave solution"
    from scipy.optimize import brentq
    d = T / "t17_plane"; L, S0, n, i, Tr = 100., .01, .02, .48, 1 / 24; a = 86400 * S0 ** .5 / n; r = dict(rms_percent_of_peak={}, peak_error_percent={}); bal = []; f, ax = fig("t17", figsize=(5.6, 3.5))      # 20 mm/h for one hour
    def exact(t):
        tc = (L / (a * i ** (2 / 3))) ** .6
        return a * (i * min(t, tc)) ** (5 / 3) if t <= Tr else a * brentq(lambda h: L - (a * h ** (5 / 3) / i + 5 / 3 * a * h ** (2 / 3) * (t - Tr)), 0, i * min(Tr, tc)) ** (5 / 3)
    for wave in ("kinematic", "diffusive"):
        for nx, dt in ((50, 2e-3), (200, 2e-4)):
            per = lambda q: dict(tper=Tr, dt0=dt / 100, tmlt=1.3, dtmax=dt, precip_now=q); p = v.write_input(d / f"{wave}{nx}.in", dict(title="Runoff from a plane", gnx=nx, gny=1, nz=2, tmax=2 * Tr), dict(dx=L / nx, dy=1., dz=.1, top_file=v.write_array(d / f"top{nx}.bin", 10 - S0 * (np.arange(nx) + .5)[None] * L / nx)), dict(function="vg"), [dict(kx=1e-9, por=.3, thr=.05, alpha=1., n=2., ss=0.)],
                solver=dict(weighting="upstream", rclose=1e-8, hclose=1e-7), initial=dict(kind="head", value=0.), surface=dict(wave=wave, manning=n, outlet=[nx, 1, 1.], outlet_slope=S0), output=dict(vtk=False), periods=[per(i), per(0.)]); v.run(p)
            s = v.read_csv(str(p)[:-3] + "_streamflow.csv"); e = np.array([exact(t) for t in s["time"]]); r["rms_percent_of_peak"][f"{wave} {nx}"] = 100 * rms(s["outlet"] - e) / e.max(); r["peak_error_percent"][f"{wave} {nx}"] = 100 * abs(s["outlet"].max() / (i * L) - 1); bal.append(balance(p))
        ax.plot(s["time"] * 1440, s["outlet"] / 1440, color=BLUE if wave == "kinematic" else GREEN, ls="-" if wave == "kinematic" else "--", label=f"VS3DT, {wave}, 200 cells")
    ax.plot(s["time"][::20] * 1440, e[::20] / 1440, "o", ms=3.5, color=RED, label="Exact"); ax.set(xlabel="Minutes", ylabel="Outflow per metre of width, m²/min"); ax.legend(); save(f)
    r["balance_percent"] = max(bal); q = r["rms_percent_of_peak"]; r["pass"] = q["kinematic 200"] < 1.5 and q["diffusive 200"] < 1.5 and max(r["peak_error_percent"].values()) < .5 and r["balance_percent"] < 1e-3; return r

def t18():
    "Overland flow and soil together, against ParFlow (hillslope of Kollet and Maxwell, 2006, and a V catchment)"
    sys.path.insert(0, str(T.parent / "comparison")); import overland as o
    o.W = T / "t18_overland"; z = np.load(T / "data" / "overland_parflow.npz"); r = dict(rms_percent_of_peak={}, balance_percent=0.); f, ax = fig("t18", 2, 2, figsize=(8.8, 5.8))
    for k, (a, (name, c)) in enumerate(zip(ax.flat, o.CASES.items())):
        t, q, b = o.vs3dt(name, c, "kinematic"); tp, qp = z[f"{k}0"], z[f"{k}1"]; u, m = (60., "m³/s") if c.get("vee") else (1., "m³/min"); r["rms_percent_of_peak"][name] = 100 * rms(np.interp(tp, t, q) - qp) / float(qp.max()); r["balance_percent"] = max(r["balance_percent"], float(b))
        t2, q2, _ = o.vs3dt(name, c, "diffusive"); a.plot(tp[::2], qp[::2] / u, "o", ms=3.5, color=RED, label="ParFlow"); a.plot(t, q / u, color=BLUE, label="VS3DT, kinematic"); a.plot(t2, q2 / u, "--", color=GREEN, label="VS3DT, diffusive"); a.set(title=name[0].upper() + name[1:], xlabel="Minutes", ylabel="Outflow, " + m); a.legend(fontsize=8)
    save(f); q = r["rms_percent_of_peak"]; r["pass"] = max(q.values()) < 1.2 and r["balance_percent"] < .01; return r

def t19():
    "The whole hydrologic cycle: rain, snow, canopy, runoff, soil, groundwater and solute on both kinds of grid"
    d = T / "t19_cycle"; L = 400.; c = 20.; n = int(L / c); X, Y = np.meshgrid((np.arange(n) + .5) * c, (np.arange(n) + .5) * c); land = lambda x, y: 20 + .02 * y + .06 * np.abs(x - 190); dz = [.1, .2, .3, .4, 1., 2., 3.]; nz = len(dz); m, _ = vv.make_voronoi([(0, 0), (L, 0), (L, L), (0, L)], near=c, far=c, log=lambda s: None); vv.write_voronoi(d / "grid.vor", m)
    W = [(1, .030, -4.), (3, .002, -2.), (3, 0., 5.), (2, .025, 9.), (1, .060, 14.), (6, 0., 18.), (2, .008, 16.), (6, 0., 20.)]; pet, pev, cap, warm, mf = .004, .002, .0015, 1.5, .004; r = dict(balance_percent=0., solute_error_percent=0., closure_mm=0.); out = {}
    def make(name, vor, np_, transport=True):
        x, y = (m.x[None], m.y[None]) if vor else (X, Y); q = land(x, y); q = q - q.min() + 20; o = int(np.argmin(np.hypot(x - 190, y).ravel())); ch = np.where(np.abs(x - 190) < c * .75, 2., 0.); w = lambda k, a: v.write_array(d / f"{name}_{k}.bin", a); size = {} if vor else dict(gnx=n, gny=n); off = -.0065 * (q - q.min()) * 10
        p = v.write_input(d / f"{name}.in", dict(title="The hydrologic cycle of a small valley", nz=nz, tmax=sum(a[0] for a in W), transport=transport, **size), dict(dz=dz, top_file=w("top", q), **(dict(voronoi_file="grid.vor") if vor else dict(dx=c, dy=c))), dict(function="vg", air_entry=.02), [dict(kx=.3, kz_ratio=.5, ss=1e-5, por=.42, thr=.05, alpha=3., n=1.6, al=2., ath=.2, atv=.02)], solver=dict(weighting="upstream"),
            initial=dict(kind="watertable", wt_depth=.6, hmin=-3., conc=1.), et=dict(npv=1, etcyc=1000., pev=.001, sres=20., ha=-100., pet=.003, rtdep=.9, rtbot=.5, rttop=3., hroot=-80.), surface=dict(manning=.1, channel_width_file=w("ch", ch), bank_height=.4, hollow_depth=.002, outlet=[o % q.shape[1] + 1, o // q.shape[1] + 1, 2.], outlet_slope=.02, canopy=cap, melt_factor=mf, temp_offset_file=w("off", off)), output=dict(vtk=False),
            periods=[dict(tper=float(t), dt0=1e-3, dtmax=.05, tmlt=1.3, evap=True, plants=True, pev_now=pev, pet_now=pet, precip_now=P, temp_now=C, bc=["EVAP 1 %d 1 %d 0 0 0" % (q.shape[1], q.shape[0]), "FLUX 1 %d 1 %d 0 0 0 CIN 0.5" % (q.shape[1], q.shape[0])] if not k else []) for k, (t, P, C) in enumerate(W)])
        v.run(p, np_); R = v.Results(p); A = float(m.area.sum()) if vor else L * L; C = v.cycle(p, A); b = v.read_csv(str(p)[:-3] + "_balance.csv"); r["balance_percent"] = max(r["balance_percent"], balance(p)); r["closure_mm"] = max(r["closure_mm"], abs(C["other"]))
        if transport: r["solute_error_percent"] = max(r["solute_error_percent"], abs(float(b["solute_error_percent"][-1])))
        snow, can, ec, me = np.zeros(q.shape), np.zeros(q.shape), np.zeros(q.shape), np.zeros(q.shape)                # the same snow and leaves, worked out here on their own
        for t, P, C0 in W: tc = C0 + off; f = np.clip((2 - tc) / 2, 0, 1); g = np.minimum(snow + f * P * t, mf * np.maximum(tc, 0) * t); snow = snow + f * P * t - g; me += g; s = np.minimum(can + (1 - f) * P * t, cap); e = np.minimum(s, pet * t); can = s - e; ec += e
        S = v.Surface(R); w = (m.area[None] if vor else np.full(q.shape, c * c)); out[name] = dict(C=C, R=R, S=S, p=p, area=A, bucket=max(float(np.abs(S.get("CANEVAP") - ec).max()), float(np.abs(S.get("MELT") - me).max()), float(np.abs(S.get("SNOW") - snow).max())) * 1000, maps=abs(1000 * float((S.get("INFIL") * w).sum()) / A - C["fluxes"]["infiltration"])); return out[name]
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(3) as ex: list(ex.map(lambda a: make(*a), (("square", False, 1), ("square4", False, 4), ("voronoi", True, 2))))
    a, b, w = out["square"], out["square4"], out["voronoi"]; r["snow_and_canopy_against_separate_sum_mm"] = max(q["bucket"] for q in out.values()); r["map_against_total_mm"] = max(q["maps"] for q in out.values()); r["one_or_four_processes_mm"] = max(abs(a["C"]["fluxes"][k] - b["C"]["fluxes"][k]) for k in a["C"]["fluxes"]); r["cycle_mm"] = {k: {**{q: round(x, 2) for q, x in o["C"]["fluxes"].items()}, **{q + " gain": round(x, 2) for q, x in o["C"]["stores"].items()}} for k, o in out.items() if k != "square4"}
    f, ax = plt.subplots(1, 2, figsize=(10, 4.4), constrained_layout=True, width_ratios=(1.25, 1)); f._out = T / "figures" / "t19.png"; v.plot_cycle(w["C"], ax[0], title="Twenty-four days on the Voronoi grid"); [ax[1].plot(s["time"], s["outlet"] / 86.4, color=k, label=l) for o, k, l in ((a, RED, "square cells"), (w, BLUE, "Voronoi cells")) for s in [v.read_csv(str(o["p"])[:-3] + "_streamflow.csv")]]; ax[1].set(xlabel="Days", ylabel="Streamflow at the outlet, L/s", yscale="log", ylim=(1e-2, None)); ax[1].legend(); save(f)
    r["pass"] = r["balance_percent"] < .01 and r["solute_error_percent"] < .05 and r["closure_mm"] < .01 and r["snow_and_canopy_against_separate_sum_mm"] < 1e-3 and r["map_against_total_mm"] < .01 and r["one_or_four_processes_mm"] < .01; return r

def t20():
    "A culvert under a road: head loss, water over the road, and the same result on 1 and 3 processes and on a Voronoi grid"
    d = T / "t20_culvert"; n, c, ch, W, H, C = 12, 100., 5., 1.5, 1.2, .65; dz = [.1, .2, .5]; X = np.repeat(np.arange(n + 1.) * c, 2); m = vv.Mesh((np.arange(n) + .5) * c, np.full(n, c / 2), X, np.tile([0., c], n + 1), [[2 * i, 2 * i + 2, 2 * i + 3, 2 * i + 1] for i in range(n)]); r = dict(flow_error_percent={}, balance_percent=0.); keep = {}
    f, ax = fig("t20", figsize=(7.5, 3.6)); x = (np.arange(n) + .5) * c; zb = 20 - .0005 * x; ax.plot(x, zb, color="k", lw=2, label="Bed of the stream")
    def one(name, flow, road, np_=1, vor=False, culvert=True):
        o = np.argsort(m.x) if vor else np.arange(n); inv = np.argsort(o); w = lambda k, a: v.write_array(d / f"{name}_{k}.bin", a[inv][None]); (d).mkdir(exist_ok=True); (d / f"{name}.txt").write_text(f"1\n{o[5] + 1} {o[6] + 1} {W} {H} {C} {road}\n"); first = np.zeros(n); first[0] = 1; end = np.zeros(n); end[-1] = c
        if vor: vv.write_voronoi(d / "grid.vor", m)
        p = v.write_input(d / f"{name}.in", dict(title="Culvert", nz=3, tmax=4., transport=False, **({} if vor else dict(gnx=n, gny=1))), dict(dz=dz, top_file=w("top", zb), **(dict(voronoi_file="grid.vor") if vor else dict(dx=c, dy=c))), dict(function="vg"), [dict(kx=1e-7, ss=1e-6, por=.4, thr=.05, alpha=2., n=1.6)], initial=dict(kind="watertable", wt_depth=0., hmin=-1.), solver=dict(weighting="upstream"),
            surface=dict(manning=.1, channel_manning=.04, channel_width_file=w("w", np.full(n, ch)), bank_height=1., precip_factor_file=w("p", first), outlet_width_file=w("out", end), outlet_slope=.0005, **(dict(culvert_file=f"{name}.txt") if culvert else {})), output=dict(tout=[4.], vtk=False), periods=[dict(tper=4., dt0=1e-5, tmlt=1.3, dtmax=.02, precip_now=flow * 86400 / c**2, bc=[])])
        v.run(p, np_); h = v.Results(p).get("HEAD")[0].ravel()[o]; r["balance_percent"] = max(r["balance_percent"], balance(p)); s = ((zb[5] + h[5]) - (zb[6] + h[6])) / c; hf = h[5]; K = ch / .04 * hf ** (5 / 3); A = C * W * min(hf, H) * np.sqrt(2 * 9.81 * c); q = np.sqrt(s) / np.sqrt(1 / K**2 + (1 / A**2 if culvert else 0)); side = max(1., road if culvert else 0); q += (c - ch) / .1 * max(0, hf - side) ** (5 / 3) * np.sqrt(s)
        keep[name] = h; r["flow_error_percent"][name] = 100 * abs(q / flow - 1); return h
    a = one("open", 1.5, 0, culvert=False); b = one("low", 1.5, 3.); e = one("flood", 9., 1.8); one("flood3", 9., 1.8, 3); g = one("voronoi", 9., 1.8, 2, True)
    for h, l, k in ((a, "1.5 m³/s, no road", GREEN), (b, "1.5 m³/s, culvert", BLUE), (e, "9 m³/s, culvert, and water over the road", RED)): ax.plot(x, zb + h, color=k, label=l)
    ax.bar([600], [1.8], width=14, bottom=[zb[5]], color="0.6", label="Road"); ax.set(xlabel="Distance, m", ylabel="Elevation, m"); ax.legend(fontsize=7, frameon=False); save(f)
    r["one_or_three_processes_m"] = float(abs(keep["flood3"] - e).max()); r["voronoi_against_square_m"] = float(abs(g - e).max()); r["raised_by_the_culvert_m"] = float(b[5] - a[5]); r["pass"] = max(r["flow_error_percent"].values()) < .1 and r["balance_percent"] < .01 and r["one_or_three_processes_m"] < 1e-4 and r["voronoi_against_square_m"] < 1e-3 and b[5] > a[5] + .05; return r

def t21():
    "Irrigation, a discharge into a stream and withdrawals: given volumes against the balance, a stream that runs dry, and 1 against 3 processes"
    d = T / "t21_supply"; d.mkdir(exist_ok=True); n, c = 9, 50.; dz = [.1, .3, .6, 2., 4.]; X = np.arange(n) * c; Z = 10 + .002 * (n * c - X); Z = np.tile(Z, (3, 1)); Z[[0, 2]] += .5; first = np.zeros((3, n)); first[1, 0] = 1; end = np.zeros((3, n)); end[1, -1] = 5.; ch = np.zeros((3, n)); ch[1] = 5.
    cell = lambda i, j: i + 1 + j * n; L = [(1.25, 3.5, cell(3, 0), 1, 20., 1), (2., 4., cell(4, 0), 1, 10., 1), (0., 5., cell(1, 1), 1, 10000., 2), (1., 3., cell(5, 2), 0, 15., 3), (2., 4., cell(6, 1), 1, 50., 3)]; want = dict(irrigation=20 * 2.25 + 10 * 2, discharges=50000., withdrawals=15 * 2 + 50 * 2); r = {}
    def one(name, np_, lines):
        (d / f"{name}.txt").write_text(f"{len(lines)}\n" + "".join(" ".join(map(str, q)) + "\n" for q in lines)); w = lambda k, a: v.write_array(d / f"{name}_{k}.bin", a)
        p = v.write_input(d / f"{name}.in", dict(title="Water use", nz=5, tmax=5., transport=False, gnx=n, gny=3), dict(dz=dz, dx=c, dy=c, top_file=w("top", Z)), dict(function="vg"), [dict(kx=.1, ss=1e-5, por=.4, thr=.05, alpha=2., n=1.6)], initial=dict(kind="watertable", wt_depth=.5, hmin=-2.), solver=dict(weighting="upstream"),
            surface=dict(manning=.1, channel_manning=.04, channel_width_file=w("w", ch), bank_height=1., outlet_width_file=w("out", end), outlet_slope=.002, supply_file=f"{name}.txt"), output=dict(tout=[5.], vtk=False), periods=[dict(tper=1., dt0=1e-4, tmlt=1.3, dtmax=.1, precip_now=0., bc=[]) for _ in range(5)])
        v.run(p, np_); q = v.cycle(p, 1., scale=1.)["fluxes"]; return q, balance(p), v.Results(p).get("HEAD")[0]
    a, b, h = one("supply", 1, L); a3, b3, h3 = one("supply3", 3, L); dry, bd, _ = one("dry", 1, [L[2][:4] + (500., 2), (0., 5., cell(6, 1), 1, 5000., 3)])
    r["volume_error_percent"] = {k: 100 * abs(a[k] / want[k] - 1) for k in want}; r["one_or_three_processes_m"] = float(abs(h - h3).max()); r["balance_percent"] = max(b, b3, bd); r["dry_stream_gives_m3_of_25000_asked"] = dry["withdrawals"]
    r["pass"] = max(r["volume_error_percent"].values()) < .01 and r["one_or_three_processes_m"] < 1e-5 and r["balance_percent"] < .01 and 0 < dry["withdrawals"] < 2500; return r
def t22():
    "A gauge that counts the water of the whole valley: steady rain, a stream that leaves its banks, on 1 and 3 processes and on a Voronoi grid"
    d = T / "t22_gauge"; d.mkdir(exist_ok=True); n, c, rain = 12, 100., .05; cx, cy = np.meshgrid((np.arange(n) + .5) * c, (np.arange(3) + .5) * c); cx, cy = cx.ravel(), cy.ravel(); zb = 20 - .0005 * cx + .1 * (np.abs(cy - 150) > 1); ch = np.where(np.abs(cy - 150) < 1, 5., 0.); above = (cx < 600) * 1.; end = np.where(cx > 1100, c, 0.); want = rain * c * c * above.sum(); r = dict(want_m3_d=want, error_percent={}, column_only_percent=0., balance_percent=0.)
    k = np.arange(13) * c; V = np.array([(a, b) for b in np.arange(4) * c for a in k]); m = vv.Mesh(cx, cy, V[:, 0], V[:, 1], [[a + b * 13, a + 1 + b * 13, a + 14 + b * 13, a + 13 + b * 13] for b in range(3) for a in range(12)]); g0 = int(np.argmin(np.hypot(cx - 550, cy - 150)))
    def one(name, np_=1, vor=False, whole=True):
        o = np.arange(36) if not vor else np.arange(36); w = lambda q, a: v.write_array(d / f"{name}_{q}.bin", a[None] if vor else a.reshape(3, n))
        if vor: vv.write_voronoi(d / "grid.vor", m); o = np.array([int(np.argmin(np.hypot(cx - x, cy - y))) for x, y in zip(m.x, m.y)])
        f = lambda a: a[o]; i = int(np.flatnonzero(o == g0)[0]); p = v.write_input(d / f"{name}.in", dict(title="Gauge", nz=3, tmax=3., transport=False, **({} if vor else dict(gnx=n, gny=3))), dict(dz=[.1, .2, .5], top_file=w("top", f(zb)), **(dict(voronoi_file="grid.vor") if vor else dict(dx=c, dy=c))), dict(function="vg"), [dict(kx=1e-7, ss=1e-6, por=.4, thr=.05, alpha=2., n=1.6)], initial=dict(kind="watertable", wt_depth=0., hmin=-1.), solver=dict(weighting="upstream"),
            surface=dict(manning=.1, channel_manning=.04, channel_width_file=w("w", f(ch)), bank_height=.2, outlet_width_file=w("out", f(end)), outlet_slope=.0005, gauges=[i + 1, 1] if vor else [i % n + 1, i // n + 1], **(dict(gauge_area_file=w("above", f(above))) if whole else {})), output=dict(tout=[3.], vtk=False), periods=[dict(tper=3., dt0=1e-5, tmlt=1.3, dtmax=.02, precip_now=rain, bc=[])])
        v.run(p, np_); q = v.read_csv(str(p)[:-3] + "_streamflow.csv"); r["balance_percent"] = max(r["balance_percent"], balance(p)); return float(q[next(a for a in q if a.startswith("gauge"))][-1])
    for name, a in (("square", {}), ("three", dict(np_=3)), ("voronoi", dict(vor=True)), ("voronoi3", dict(vor=True, np_=3))): r["error_percent"][name] = 100 * abs(one(name, **a) / want - 1)
    r["column_only_percent"] = 100 * one("column", whole=False) / want; r["pass"] = max(r["error_percent"].values()) < .1 and r["balance_percent"] < .01 and r["column_only_percent"] < 95; return r

def worst_quality(p): b = v.read_csv(str(p)[:-3] + "_quality_balance.csv"); return max(float(np.abs(b[k][-1])) for k in b if k.endswith("error_percent"))
def t23():
    "Water quality in groundwater: loss of nitrate at a constant rate against the exact solution, and chloride against the single solute"
    d = T / "t23_quality_soil"; n, dz = 200, .05; q, por, al, k, c0 = .1, .4, .1, .15, 10.
    p = v.write_input(d / "column.in", dict(title="Nitrate loss in a saturated column", nz=n, tmax=60., transport=True), dict(dx=1., dy=1., dz=dz), dict(function="vg"), [dict(kx=1., ss=1e-5, por=por, thr=.05, alpha=2., n=1.6, al=al, ath=.01, atv=.01, dm=1e-5)],
        solver=dict(advection="tvd", tweight=1.), initial=dict(kind="watertable", wt_depth=-.5, conc=0.), output=dict(vtk=False, tout=[20., 60.]), quality=dict(constituents=["no3", "cl"], rain_conc=[-1., c0, 7., 0.], k_denit_soil=k, k_inhibit=1e9, carbon_depth=1e9, temperature=20., plant_n=0., residue_n=0.),
        periods=[dict(tper=60., dt0=.01, dtmax=.05, tmlt=1.2, pond=5., bc=[f"FLUX 1 1 1 1 0 0 {q} CIN 7", f"PHEAD 1 1 1 1 {n} {n} {(1 - q) * n * dz + .5}"])])
    v.run(p); R = v.Results(p); z = (np.arange(n) + .5) * dz; u = q / por; D = al * u + 1e-5; g = np.sqrt(u * u + 4 * k * D); exact = c0 * 2 * u / (u + g) * np.exp((u - g) * z / (2 * D)); m = R.get("NO3")[:, 0, 0]; r = dict(nitrate_rms_mg_l=rms((m - exact)[:-3]), chloride_against_single_solute_mg_l=float(np.abs(R.get("CL", 1) - R.get("CONC", 1)).max()), front_mg_l=[float(R.get("CL", 1).min()), float(R.get("CL", 1).max())], quality_error_percent=worst_quality(p))
    f, ax = fig("t23", figsize=(4.8, 3.6)); ax.plot(exact, z, color=BLUE, label="Exact"); ax.plot(m[::6], z[::6], "o", ms=3, color=RED, label="VS3DT"); ax.invert_yaxis(); ax.set(xlabel="Nitrate, mg/L as N", ylabel="Depth, m"); ax.legend(); save(f)
    r["pass"] = r["nitrate_rms_mg_l"] < .03 and r["chloride_against_single_solute_mg_l"] < 1e-4 and r["quality_error_percent"] < 1e-3; return r

def t24():
    "Water quality in a stream: oxygen and BOD below a discharge against Streeter and Phelps (1925)"
    d = T / "t24_streeter_phelps"; d.mkdir(exist_ok=True); n, c, ch, Q, S, man, days = 200, 200., 5., .8, .0005, .04, 6.; x = (np.arange(n) + .5) * c; w = lambda k, a: v.write_array(d / f"{k}.bin", np.asarray(a, float)[None]); end = np.zeros(n); end[-1] = ch
    (d / "supply.txt").write_text(f"1\n0 {days} 1 1 {Q * 86400} 2 7\n"); water = np.zeros((4, 7)); water[:, 6] = [5., 3., 40., 20.]; kd, vs_, sod, t20 = .4, .1, .5, 20.
    def one(name, np_=1, **more):
        p = v.write_input(d / f"{name}.in", dict(title="Streeter and Phelps", nz=2, gnx=n, gny=1, tmax=days, transport=False), dict(dz=[.02, .1], top_file=w("top", 50 - S * x), dx=c, dy=c), dict(function="vg"), [dict(kx=1e-8, ss=1e-7, por=.05, thr=.01, alpha=2., n=1.6)], solver=dict(weighting="upstream"), initial=dict(kind="watertable", wt_depth=0., hmin=-1.),
            surface=dict(manning=.1, channel_manning=man, channel_width_file=w("w", np.full(n, ch)), bank_height=2., outlet_width_file=w("out", end), outlet_slope=S, supply_file="supply.txt", gauges=[100, 1, 200, 1]), output=dict(tout=[days], vtk=False), periods=[dict(tper=days, dt0=1e-4, tmlt=1.3, dtmax=.04, precip_now=0., bc=[])],
            quality=dict(supply_water=True, water_conc=water, temperature=t20, k_bod_water=kd, k_bod_soil=0., v_settle=vs_, sod=sod, soil_o2=0., k_air=0., k_denit_soil=0., v_denit_water=.1, k_o2=1e-6, k_inhibit=1e9, kl_min=.01, plant_n=0., residue_n=0., **more))
        v.run(p, np_); return p, v.Results(p)
    p, R = one("stream"); _, R3 = one("stream3", 3); b0, b1 = 60, 4.; fac = np.where(np.arange(n) < b0, 1., b1); _, RB = one("stream_bed", 3, sod_factor_file=w("bed", fac)); h = R.get("HEAD")[0, 0]; dep = (Q * man / (ch * np.sqrt(S))) ** .6; u = Q / ch / dep; t = (x + c / 2) / u / 86400; sat = 14.652 - .41022 * t20 + .007991 * t20 ** 2 - .000077774 * t20 ** 3
    k2 = 3.93 * np.sqrt(u / dep) / dep; kr = kd + vs_ / dep; L = water[3, 6] * np.exp(-kr * t); D0 = sat - water[0, 6]; D = kd * water[3, 6] / (k2 - kr) * (np.exp(-kr * t) - np.exp(-k2 * t)) + D0 * np.exp(-k2 * t) + sod / dep / k2 * (1 - np.exp(-k2 * t)); N = water[1, 6] * np.exp(-.1 / dep * t); g = lambda k, q=R: q.get(k)[0, 0]
    DB = D + (b1 - 1) * sod / dep / k2 * (1 - np.exp(-k2 * np.maximum(t - b0 * c / u / 86400, 0)))      # below cell 60 the bed uses four times as much
    r = dict(two_beds_oxygen_rms=rms(g("DO", RB) - (sat - DB)), two_beds_lowest_oxygen=[float(g("DO", RB).min()), float((sat - DB).min())], depth_m=dep, velocity_m_s=u, lowest_oxygen=[float(g("DO").min()), float((sat - D).min())], oxygen_rms=rms(g("DO") - (sat - D)), bod_rms=rms(g("BOD") - L), nitrate_rms=rms(g("NO3") - N), chloride_worst=float(np.abs(g("CL") - 40).max()), one_or_three_processes=max(float(np.abs(g(k) - g(k, R3)).max()) for k in ("DO", "NO3", "CL", "BOD")), quality_error_percent=worst_quality(p))
    f, ax = fig("t24", figsize=(6.4, 3.4))
    for k, e, col, lab in (("DO", sat - D, BLUE, "Dissolved oxygen"), ("BOD", L, RED, "BOD"), ("NO3", N, GREEN, "Nitrate")): ax.plot(x / 1000, e, color=col, label=lab + ", exact"); ax.plot(x[::10] / 1000, g(k)[::10], "o", ms=3.5, color=col, label=lab + ", VS3DT")
    ax.set(xlabel="Distance below the discharge, km", ylabel="mg/L"); ax.legend(ncols=3, fontsize=7); save(f)
    r["pass"] = r["oxygen_rms"] < .1 and r["two_beds_oxygen_rms"] < .1 and r["bod_rms"] < .1 and r["nitrate_rms"] < .03 and r["chloride_worst"] < .05 and r["one_or_three_processes"] < 1e-3 and r["quality_error_percent"] < .01; return r

def t25():
    "Fertilizer, crops, harvest and regrowth on a field beside a stream: the nitrogen and chloride budgets, on 1 and 3 processes and on a Voronoi grid"
    d = T / "t25_field"; d.mkdir(exist_ok=True); L, c = 400., 40.; n = int(L / c); X, Y = np.meshgrid((np.arange(n) + .5) * c, (np.arange(n) + .5) * c); m, _ = vv.make_voronoi([(0, 0), (L, 0), (L, L), (0, L)], near=c, far=c, log=lambda s: None); vv.write_voronoi(d / "grid.vor", m); land = lambda x, y: 20 + .01 * y + .03 * np.abs(x - 180); dz = [.1, .2, .3, .5, 1., 2.]; days = 60; r = dict(quality_error_percent=0., nitrogen_pools_g=0., harvest_share_error=0., applied_error_percent=0.); out = {}
    def one(name, vor=False, np_=1, field=True):
        x, y = (m.x, m.y) if vor else (X.ravel(), Y.ravel()); A = m.area if vor else np.full(n * n, c * c); w = lambda k, a: v.write_array(d / f"{name}_{k}.bin", a[None] if vor else a.reshape(n, n)); o = int(np.argmin(np.hypot(x - 180, y))); on = ~((x > 300) & (y > 300)); crop = np.flatnonzero((x > 230) & on); end = np.zeros(len(x)); end[o] = 2.
        ap = [f"10 11 {i + 1} 1 2 {10 * A[i]:.8g}" for i in crop] + [f"10 11 {i + 1} 1 3 {8 * A[i]:.8g}" for i in crop] if field else []; hv = [f"40 {i + 1} 0.6 0.3" for i in crop] if field else []; cv = [f"40 50 {i + 1} 0.2 1.5" for i in crop] if field else []; [(d / f"{name}_{k}.txt").write_text("\n".join([str(len(a))] + a) + "\n") for k, a in (("applied", ap), ("harvest", hv), ("cover", cv))]
        p = v.write_input(d / f"{name}.in", dict(title="A field", nz=6, tmax=float(days), transport=False, **({} if vor else dict(gnx=n, gny=n))), dict(dz=dz, top_file=w("top", land(x, y)), active_file=v.write_array(d / f"{name}_on.bin", np.repeat((on * 1.)[None], 6, 0).reshape((6, 1, len(x)) if vor else (6, n, n))), **(dict(voronoi_file="grid.vor") if vor else dict(dx=c, dy=c))), dict(function="vg", air_entry=.02), [dict(kx=.5, kz_ratio=.5, ss=1e-5, por=.42, thr=.05, alpha=3., n=1.6, al=1., ath=.1, atv=.01, dm=1e-4)], solver=dict(weighting="upstream"),
            initial=dict(kind="watertable", wt_depth=.3, hmin=-3.), et=dict(npv=1, etcyc=1000., pev=.001, sres=20., ha=-100., pet=.003, rtdep=.8, rtbot=.5, rttop=3., hroot=-80.), surface=dict(manning=.1, channel_width_file=w("ch", np.where(np.abs(x - 180) < c * .6, 2., 0.)), bank_height=.4, outlet_width_file=w("out", end), outlet_slope=.01, gauges=[o + 1, 1] if vor else [o % n + 1, o // n + 1], cover_file=f"{name}_cover.txt"), output=dict(vtk=False, tout=[40., 60.], each_period=False),
            quality=dict(init_conc=[6., 0., 0., 0.], rain_conc=[-1., .3, .5, 1.], land=[0., 1e-3, 0., 2e-3], applications_file=f"{name}_applied.txt", harvest_file=f"{name}_harvest.txt"), periods=[dict(tper=1., dt0=.02, dtmax=.25, tmlt=1.5, evap=True, plants=True, pev_now=.001, pet_now=.003, precip_now=.03 if k % 4 == 0 else 0., bc=[f"EVAP 1 {len(x) if vor else n} 1 {1 if vor else n} 0 0 0"] if k == 0 else []) for k in range(days)])
        v.run(p, np_); b = v.read_csv(str(p)[:-3] + "_quality_balance.csv"); R = v.Results(p); S = v.Surface(R, str(p)[:-3] + ".vsq"); G = lambda k, q=-1: S.get(k, q).ravel(); r["quality_error_percent"] = max(r["quality_error_percent"], worst_quality(p)); want = 4 * A[on].sum() * 2 + b["no3_out_uptake"][-1] - b["no3_in_residue"][-1]
        r["nitrogen_pools_g"] = max(r["nitrogen_pools_g"], abs(float(want - b["plant_n"][-1] - b["residue_n"][-1] - b["harvested_n"][-1])))
        if field: r["applied_error_percent"] = max(r["applied_error_percent"], abs(100 * float(b["no3_in_applied"][-1]) / (10 * A[crop].sum()) - 100), abs(100 * float(b["cl_in_applied"][-1]) / (8 * A[crop].sum()) - 100)); k40 = np.flatnonzero(b["time"] < 39.9999)[-1]; share = G("NHARVEST", S.at(60.))[crop] / (G("NHARVEST", S.at(60.))[crop] + 0 + G("NPLANT", S.at(40.))[crop] + 0); r["harvest_share_error"] = max(r["harvest_share_error"], float(np.abs(share - .6 / .7).max()))
        out[name] = dict(p=p, b=b, R=R, S=S, q=v.read_csv(str(p)[:-3] + "_quality.csv"), et=v.cycle(p, A.sum())["fluxes"]["transpiration"], out={k: float(b[k + "_out_stream"][-1]) / A.sum() for k in ("no3", "cl", "do", "bod")})
    from concurrent.futures import ThreadPoolExecutor
    with ThreadPoolExecutor(2) as ex: list(ex.map(lambda a: one(**a), (dict(name="square"), dict(name="square3", np_=3), dict(name="voronoi", vor=True, np_=2), dict(name="bare", field=False))))
    a, a3 = out["square"], out["square3"]; r["one_or_three_processes_mg_l"] = max(float(np.nanmax(np.abs(a["R"].get(k) - a3["R"].get(k)))) for k in ("DO", "NO3", "CL", "BOD")); r["leaving_g_m2"] = {k: {q: round(z, 4) for q, z in o["out"].items()} for k, o in out.items() if k != "square3"}; r["transpiration_mm"] = {k: round(o["et"], 2) for k, o in out.items()}; r["lowest_mg_l"] = min(float(np.nanmin(o["R"].get(k))) for o in out.values() for k in ("DO", "NO3", "CL", "BOD"))
    f, ax = plt.subplots(1, 2, figsize=(9, 3.4), constrained_layout=True); f._out = T / "figures" / "t25.png"; [ax[0].plot(o["q"]["time"], next(z for q, z in o["q"].items() if q.startswith("no3_")), color=k, label=l) for o, k, l in ((a, RED, "square cells"), (out["voronoi"], BLUE, "Voronoi cells"), (out["bare"], GREY, "no fertilizer"))]; ax[0].set(xlabel="Days", ylabel="Nitrate in the stream, mg/L as N"); ax[0].legend(); B = a["b"]; [ax[1].plot(B["time"], B[k] / 1000, label=l) for k, l in (("no3_in_applied", "applied"), ("no3_out_uptake", "taken up"), ("harvested_n", "harvested"), ("plant_n", "in plants"), ("no3_out_stream", "in the stream water"))]; ax[1].set(xlabel="Days", ylabel="Nitrogen, kg"); ax[1].legend(fontsize=7); save(f)
    r["pass"] = r["quality_error_percent"] < .01 and r["nitrogen_pools_g"] < 1 and r["applied_error_percent"] < .001 and r["harvest_share_error"] < 1e-6 and r["one_or_three_processes_mg_l"] < .01 and out["bare"]["et"] > a["et"] and a["out"]["no3"] > out["bare"]["out"]["no3"] and r["lowest_mg_l"] > -.01; return r

def t26():
    "Trapezoidal streams: depth, storage and a culvert against Manning's formula, on both kinds of grid"
    d = T / "t26_trapezoid"; d.mkdir(exist_ok=True); n, c, S, man, days = 60, 50., .001, .04, 3.; x = (np.arange(n) + .5) * c; w = lambda k, a: v.write_array(d / f"{k}.bin", np.asarray(a, float)[None]); r = dict(depth_error_mm={}, storage_error_percent={}, balance_percent=0.); from scipy.optimize import brentq
    import vs3dt_voronoi as vv
    def flow(b, z, y, shape="trapezoid", bank=9.):
        s = min(y, bank); A = (b + z * s) * s + (b + 2 * z * s) * (y - s); return A * (A / (b + 2 * s * np.sqrt(1 + z * z))) ** (2 / 3) * np.sqrt(S) / man if shape == "trapezoid" else b * y ** (5 / 3) * np.sqrt(S) / man
    q = np.linspace(0, n * c, n + 1); vv.write_voronoi(d / "grid.vor", vv.Mesh(x, np.full(n, c / 2), np.r_[q, q], np.r_[np.zeros(n + 1), np.full(n + 1, c)], [np.array([i, i + 1, n + 2 + i, n + 1 + i]) for i in range(n)]))
    def one(name, b, z, Q, bank=9., shape="trapezoid", vor=False, np_=1, culvert=None, slope0=S):
        end = np.zeros(n); end[-1] = c; (d / f"{name}.txt").write_text(f"1\n0 {days} 1 1 {Q * 86400} 2\n"); culvert and (d / f"{name}_c.txt").write_text(f"1\n30 31 {culvert[0]} {culvert[1]} .65 9\n")
        p = v.write_input(d / f"{name}.in", dict(title="Stream", nz=2, tmax=days, transport=False, **({} if vor else dict(gnx=n, gny=1))), dict(dz=[.02, .1], top_file=w("top", 50 - S * x), **(dict(voronoi_file="grid.vor") if vor else dict(dx=c, dy=c))), dict(function="vg"), [dict(kx=1e-9, ss=1e-8, por=.01, thr=.001, alpha=2., n=1.6)], solver=dict(weighting="upstream"), initial=dict(kind="watertable", wt_depth=0., hmin=-1.),
            surface=dict(manning=.1, channel_manning=man, channel_width_file=w(f"{name}_b", np.full(n, b)), outlet_width_file=w("out", end), outlet_slope=S, supply_file=f"{name}.txt", gauges=[30, 1], **(dict(channel_shape=shape, side_slope_file=w(f"{name}_z", np.full(n, z)), bank_height_file=w(f"{name}_d", np.full(n, bank))) if shape == "trapezoid" else dict(bank_height=bank)), **(dict(culvert_file=f"{name}_c.txt") if culvert else {})), output=dict(tout=[days], vtk=False), periods=[dict(tper=days, dt0=1e-4, tmlt=1.4, dtmax=.05, precip_now=0., bc=[])])
        v.run(p, np_); R = v.Results(p); h = R.get("HEAD")[0].ravel(); r["balance_percent"] = max(r["balance_percent"], abs(float(v.read_csv(str(p)[:-3] + "_balance.csv")["cum_error_percent"][-1]))); return h, v.read_csv(str(p)[:-3] + "_balance.csv")
    C = [("narrow", 2., 1.5, 1.), ("wide_flow", 4., 2., 8.), ("steep_banks", 3., 0., 4.), ("v_like", .2, 3., 1.5)]; H = {}
    for name, b, z, Q in C:
        e = brentq(lambda y: flow(b, z, y) - Q, 1e-4, 9); h, _ = one(name, b, z, Q); H[name] = e, h; r["depth_error_mm"][name] = 1000 * float(np.abs(h - e).max()); B = v.read_csv(d / f"{name}_balance.csv"); sto = float(np.sum(B["storage_rate"] * B["dt"])); r["storage_error_percent"][name] = 100 * abs(sto / (n * c * (b + z * e) * e) - 1)
    e = brentq(lambda y: flow(2., 1.5, y) - 1., 1e-4, 9); a, _ = one("polygons", 2., 1.5, 1., vor=True); a3, _ = one("polygons3", 2., 1.5, 1., vor=True, np_=3); r["depth_error_mm"]["polygons"] = 1000 * float(np.abs(a - e).max()); r["one_or_three_processes_m"] = float(np.abs(a - a3).max())
    e = brentq(lambda y: flow(3., 0., y, "wide") - 4., 1e-4, 9); a, _ = one("rectangle", 3., 0., 4., shape="wide"); r["depth_error_mm"]["wide rectangle"] = 1000 * float(np.abs(a - e).max())
    # a culvert: the loss of head at the throat, with the water below it at normal depth
    h, _ = one("culvert", 2., 1.5, 1., culvert=(1., .5)); u, l = h[29], h[30]; hf = u; sl = (S * c + u - l) / c; Ks = flow(2., 1.5, hf) / np.sqrt(S); cc = .65 * 1. * min(hf, .5) * np.sqrt(2 * 9.81 * c); r["culvert_flow_error_percent"] = 100 * abs(float(np.sqrt(sl) / np.sqrt(1 / Ks ** 2 + 1 / cc ** 2)) - 1); r["head_behind_culvert_m"] = float(u)
    f, ax = plt.subplots(1, 2, figsize=(9, 3.3), constrained_layout=True); f._out = T / "figures" / "t26.png"; Y = np.linspace(.02, 2.2, 80)
    for (name, b, z, Q), k in zip(C, (BLUE, RED, GREEN, GREY)): ax[0].plot([flow(b, z, y) for y in Y], Y, color=k, label=f"bed {b:g} m, side slope {z:g}"); ax[0].plot(Q, H[name][1].mean(), "o", color=k)
    ax[0].set(xlabel="Flow, m³/s", ylabel="Depth, m", xlim=(0, 14)); ax[0].legend(fontsize=7, title="lines Manning, dots VS3DT", title_fontsize=7); ax[1].plot(x, 50 - S * x, color="k", lw=1, label="bed"); ax[1].plot(x, 50 - S * x + h, color=BLUE, label="water, with a culvert"); ax[1].plot(x, 50 - S * x + H["narrow"][1], "--", color=RED, label="water, without"); ax[1].set(xlabel="Distance, m", ylabel="Elevation, m"); ax[1].legend(fontsize=7); save(f)
    r["pass"] = max(r["depth_error_mm"].values()) < 1 and max(r["storage_error_percent"].values()) < 1 and r["balance_percent"] < .01 and r["one_or_three_processes_m"] < 1e-6 and r["culvert_flow_error_percent"] < .5; return r

def t27():
    "Known channel sections: trapezoids from surveys and discharge measurements, and their reach along the streams"
    import vs3dt_channels as c, tempfile
    g = np.random.default_rng(3); y = g.uniform(.3, 2, 60); A = c.area(5, 2, y); W = 5 + 4 * y; b, z, *_ = c.fit_measured(W, A); r = dict(exact_fit=float(max(abs(b - 5), abs(z - 2)))); b, z, *_ = c.fit_measured(np.r_[W * g.normal(1, .05, 60), [90, 100, 120]], np.r_[A * g.normal(1, .05, 60), [40, 50, 60]]); r["fit_with_noise_and_floods"] = [round(b, 2), round(z, 2)]
    s = c.fit_section([0, 4, 9, 13, 30], [3, 0, 0, 2, 2]); xs = np.linspace(0, 13, 200001); ys = np.interp(xs, [0, 4, 9, 13], [3, 0, 0, 2]); r["survey_area_error_percent"] = 100 * abs(c.area(s["bottom_width_m"], s["side_slope"], s["depth_m"]) / (np.maximum(2 - ys, 0).sum() * (xs[1] - xs[0])) - 1)
    # a main stream of 40 columns, 1 to 9 km2, and a side stream of 10 that joins at column 20
    n = 50; down = np.r_[np.arange(1, 40), 39, np.arange(41, 50), 20]; DA = np.r_[np.linspace(1, 9, 40), np.linspace(.1, .5, 10)]; X = np.r_[np.arange(40) * 50., np.full(10, 1000.)]; Y = np.r_[np.zeros(40), 500 - 50. * np.arange(10)]; on = np.ones(n, bool); E = c.estimate(DA)
    b, z, d, k, p = c.assign([dict(use=1, name="a", x=500., y=4., bottom_width_m=3., side_slope=1., depth_m=1.), dict(use=1, name="far", x=500., y=900., bottom_width_m=9., side_slope=1., depth_m=1.), dict(use=0, name="off", x=1500., y=0., bottom_width_m=9., side_slope=1., depth_m=1.)], X, Y, on, DA, down, 100.); i = 10; hit = np.flatnonzero(k)
    r["value_at_section"] = [float(b[i]), float(z[i]), float(d[i])]; r["columns_set"] = [int(hit.min()), int(hit.max())]; within = (DA[:40] <= 2 * DA[i]) & (DA[:40] >= DA[i] / 2); ok = len(p) == 1 and np.allclose(r["value_at_section"], [3, 1, 1]) and (np.flatnonzero(within) == hit).all() and np.allclose(b[k == 0], E[0][k == 0])
    b2, *_ = c.assign([dict(use=1, name="a", x=500., y=0., bottom_width_m=3., side_slope=1., depth_m=1.), dict(use=1, name="b", x=900., y=0., bottom_width_m=6., side_slope=1., depth_m=1.)], X, Y, on, DA, down, 100.); ok &= bool((np.diff(b2[10:19]) > 0).all()) and abs(b2[18] - 6) < 1e-9
    with tempfile.TemporaryDirectory() as t:
        f = Path(t) / "s.csv"; f.write_text("name,x,y,top_width_m,side_slope,depth_m,source\nreport,10,20,7,1.5,1,A report\nlost,,,7,1.5,1,\n"); q = c.own(f, 26917, lambda *_: None); ok &= len(q) == 1 and q[0]["bottom_width_m"] == 4.
        f.write_text("section,x,y,offset_m,elev_m\n" + "".join(f"s,1,2,{a},{e}\n" for a, e in zip([0, 4, 9, 13], [2, 0, 0, 2]))); q = c.own(f, 26917); ok &= abs(q[0]["bottom_width_m"] - 5) < .01 and abs(q[0]["side_slope"] - 2) < .01
        f.write_text("name,x,y\na,1,2\n")
        try: c.own(f, 26917); ok = False
        except ValueError: pass
    r["pass"] = bool(ok) and r["exact_fit"] < 1e-6 and abs(r["fit_with_noise_and_floods"][0] - 5) < .7 and abs(r["fit_with_noise_and_floods"][1] - 2) < .4 and r["survey_area_error_percent"] < .5; return r

ALL = dict(t01=t01, t02=t02, t03=t03, t04=t04, t05=t05, t06=t06, t07=t07, t08=t08, t09=t09, t10=t10, t11=t11, t12=t12, t13=t13, t14=t14, t15=t15, t16=t16, t17=t17, t18=t18, t19=t19, t20=t20, t21=t21, t22=t22, t23=t23, t24=t24, t25=t25, t26=t26, t27=t27)
def go(k):
    t = time.time()
    try: r = ALL[k]()
    except Exception as e: import traceback; r = {"pass": False, "error": traceback.format_exc()[-1800:]}
    r["title"], r["seconds"] = ALL[k].__doc__, round(time.time() - t, 1); r["pass"] = bool(r["pass"]); return k, r
if __name__ == "__main__":
    names = sys.argv[1:] or list(ALL); F = T / "results.json"; res = json.loads(F.read_text()) if F.exists() else {}
    with ProcessPoolExecutor(int(os.environ.get("VS3DT_TEST_JOBS", 4))) as ex:
        for k, r in ex.map(go, names): res[k] = r; print(k, "PASS" if r["pass"] else "FAIL", json.dumps({a: b for a, b in r.items() if a not in ("pass",)}, default=float)[:1500], flush=True)
    F.write_text(json.dumps(dict(sorted(res.items())), indent=1, default=float)); sys.exit(not all(res[k]["pass"] for k in names))
