"""Overland flow in VS3DT and ParFlow on the same grids: the hillslope of Kollet and Maxwell (2006) and a tilted V catchment.
  python3 overland.py            all cases; results in overland_results.json and figures/overland.png
Needs ParFlow, in the folder that the environment variable PARFLOW_DIR names. Test t18 uses its saved results and does not need ParFlow."""
import json, os, shutil, struct, subprocess, sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "tools")); import vs3dt_tools as v
PF = Path(os.environ.get("PARFLOW_DIR", "~/parflow")).expanduser(); PFMPI = shutil.which("mpirun") or "mpirun"

def pfb_write(path, a, P, Q):
    """ParFlow binary file and its .dist index. a is [k from the base, j, i]."""
    a = np.asarray(a, ">f8"); nz, ny, nx = a.shape; cut = lambda n, p: np.cumsum([0] + [n // p + (i < n % p) for i in range(p)]); X, Y = cut(nx, P), cut(ny, Q); off = [0]
    with open(path, "wb") as f:
        f.write(struct.pack(">3d3i3di", 0, 0, 0, nx, ny, nz, 1., 1., 1., P * Q))
        for q in range(Q):
            for p in range(P):
                s = a[:, Y[q]:Y[q+1], X[p]:X[p+1]]; f.write(struct.pack(">9i", X[p], Y[q], 0, s.shape[2], s.shape[1], nz, 1, 1, 1)); f.write(s.tobytes()); off.append(f.tell())
    Path(f"{path}.dist").write_text("".join(f"{o}\n" for o in off[:-1]))

def pfb_read(path):
    b = Path(path).read_bytes(); nx, ny, nz = struct.unpack(">3i", b[24:36]); n = struct.unpack(">i", b[60:64])[0]; a = np.empty((nz, ny, nx)); p = 64
    for _ in range(n):
        x, y, z0, sx, sy, sz = struct.unpack(">6i", b[p:p+24]); p += 36; c = sx * sy * sz; a[z0:z0+sz, y:y+sy, x:x+sx] = np.frombuffer(b, ">f8", c, p).reshape(sz, sy, sx); p += 8 * c
    return a

H = Path(__file__).resolve().parent; W = H / "overland"
P = lambda **k: dict(dict(nx=40, ny=1, dx=10., dy=10., nz=50, dz=.1, ks=.04164, por=.4, sres=.2, alpha=1., n=2., ss=5e-4, wt=1., rain=.0198, wet=200 / 60, dry=100 / 60, dt=1 / 60, out=5 / 60), **k)
hill = dict(sx=.0005, sy=0., man=3.31e-3 * 60)                                 # n in s/m^(1/3); time in hours
CASES = {"saturation excess, water table 0.5 m": P(wt=.5, **hill), "saturation excess, water table 1.0 m": P(**hill), "infiltration excess, water table 1.0 m": P(ks=.0004164, **hill),
         "tilted V catchment": P(nx=81, ny=50, dx=20., dy=20., nz=2, dz=.05, ks=1e-10, wt=0., rain=.0108, wet=1.5, dry=1.5, vee=True, man=.015, manc=.15, sx=.05, sy=.02)}

def ground(c):
    "Land surface and roughness; row 1 is the south. Water leaves at the last column, or at the southern edge of the V"
    nx, ny = c["nx"], c["ny"]; man = np.full((ny, nx), c["man"]); x, y = (np.arange(nx) + .5) * c["dx"], (np.arange(ny) + .5) * c["dy"]
    if c.get("vee"):
        m = nx // 2; man[:, m] = c["manc"]; z = c["sy"] * y[:, None] + c["sx"] * c["dx"] * np.maximum(abs(np.arange(nx) - m) - 0., 0)[None]; s = np.zeros((ny, nx)); s[:, :m] = -c["sx"]; s[:, m + 1:] = c["sx"]
        return z + 10, man, s, np.full((ny, nx), c["sy"]), [(i + 1, 1, c["dx"]) for i in range(nx)], c["sy"]      # ParFlow lets water out along the whole southern edge
    return np.broadcast_to(10 - c["sx"] * x, (ny, nx)).copy(), man, np.full((ny, nx), -c["sx"]), np.zeros((ny, nx)), [(nx, 1, c["dy"])], c["sx"]

def vs3dt(name, c, wave):
    d = W / name / wave; d.mkdir(parents=True, exist_ok=True); z, man, _, _, out, so = ground(c); T = c["wet"] + c["dry"]; nx, ny, nz = c["nx"], c["ny"], c["nz"]; ow = np.zeros((ny, nx))
    for i, j, w in out: ow[j - 1, i - 1] = w
    per = lambda t, r: dict(tper=t, dt0=c["dt"] / 10, tmlt=1.3, dtmax=c["dt"], precip_now=r)
    p = v.write_input(d / "m.inp", dict(title=name[:60], lunit="m", tunit="h", gnx=nx, gny=ny, nz=nz, tmax=T), dict(dx=c["dx"], dy=c["dy"], dz=c["dz"], top_file=v.write_array(d / "top.bin", z)), dict(function="vg"),
        [dict(kx=c["ks"], por=c["por"], thr=c["por"] * c["sres"], alpha=c["alpha"], n=c["n"], ss=c["ss"])], solver=dict(npicard=0, weighting="upstream", rclose=1e-8, hclose=1e-6), initial=dict(kind="watertable", wt_depth=c["wt"] + (c["dz"] / 2 if c["wt"] == 0 else 0)),
        surface=dict(wave=wave, manning_file=v.write_array(d / "man.bin", man), outlet_width_file=v.write_array(d / "outlet.bin", ow), outlet_slope=so), output=dict(vtk=False), periods=[per(c["wet"], c["rain"]), per(c["dry"], 0.)])
    v.run(p, 2 if ny > 1 else 1); s = v.read_csv(str(p)[:-4] + "_streamflow.csv"); b = v.read_csv(str(p)[:-4] + "_balance.csv"); return s["time"] * 60, s["outlet"] / 60, abs(b["cum_error_percent"][-1])

def parflow(name, c):
    d = W / name / "parflow"; shutil.rmtree(d, ignore_errors=True); d.mkdir(parents=True); z, man, sx, sy, out, so = ground(c); nx, ny, nz = c["nx"], c["ny"], c["nz"]; T = c["wet"] + c["dry"]; nt = round(T / c["dt"]); f = lambda n, a: pfb_write(d / f"{n}.pfb", a, 1, 1)
    depth = (np.arange(nz) + .5) * c["dz"]; h0 = np.broadcast_to((depth - c["wt"] - (c["dz"] / 2 if c["wt"] == 0 else 0))[::-1, None, None], (nz, ny, nx)); f("start", h0.copy()); f("sx", sx[None].copy()); f("sy", sy[None].copy()); f("man", man[None] / 3600)
    K = {"FileVersion": 4, "Process.Topology.P": 1, "Process.Topology.Q": 1, "Process.Topology.R": 1, "ComputationalGrid.Lower.X": 0., "ComputationalGrid.Lower.Y": 0., "ComputationalGrid.Lower.Z": 0., "ComputationalGrid.DX": c["dx"], "ComputationalGrid.DY": c["dy"], "ComputationalGrid.DZ": c["dz"], "ComputationalGrid.NX": nx, "ComputationalGrid.NY": ny, "ComputationalGrid.NZ": nz,
         "GeomInput.Names": "box", "GeomInput.box.InputType": "Box", "GeomInput.box.GeomName": "domain", "Geom.domain.Lower.X": 0., "Geom.domain.Lower.Y": 0., "Geom.domain.Lower.Z": 0., "Geom.domain.Upper.X": nx * c["dx"], "Geom.domain.Upper.Y": ny * c["dy"], "Geom.domain.Upper.Z": nz * c["dz"], "Geom.domain.Patches": "left right front back bottom top", "Domain.GeomName": "domain",
         "Geom.Perm.Names": "domain", "Geom.domain.Perm.Type": "Constant", "Geom.domain.Perm.Value": c["ks"], "Perm.TensorType": "TensorByGeom", "Geom.Perm.TensorByGeom.Names": "domain", **{f"Geom.domain.Perm.TensorVal{q}": 1. for q in "XYZ"},
         "SpecificStorage.Type": "Constant", "SpecificStorage.GeomNames": "domain", "Geom.domain.SpecificStorage.Value": c["ss"], "Geom.Porosity.GeomNames": "domain", "Geom.domain.Porosity.Type": "Constant", "Geom.domain.Porosity.Value": c["por"],
         "Phase.Names": "water", "Phase.water.Density.Type": "Constant", "Phase.water.Density.Value": 1., "Phase.water.Viscosity.Type": "Constant", "Phase.water.Viscosity.Value": 1., "Phase.water.Mobility.Type": "Constant", "Phase.water.Mobility.Value": 1., "Contaminants.Names": "", "Geom.Retardation.GeomNames": "", "Gravity": 1.,
         "Phase.RelPerm.Type": "VanGenuchten", "Phase.RelPerm.GeomNames": "domain", "Geom.domain.RelPerm.Alpha": c["alpha"], "Geom.domain.RelPerm.N": c["n"], "Phase.Saturation.Type": "VanGenuchten", "Phase.Saturation.GeomNames": "domain", "Geom.domain.Saturation.Alpha": c["alpha"], "Geom.domain.Saturation.N": c["n"], "Geom.domain.Saturation.SRes": c["sres"], "Geom.domain.Saturation.SSat": 1.,
         "TimingInfo.BaseUnit": c["dt"], "TimingInfo.StartCount": 0, "TimingInfo.StartTime": 0., "TimingInfo.StopTime": T, "TimingInfo.DumpInterval": -round(c["out"] / c["dt"]), "TimeStep.Type": "Constant", "TimeStep.Value": c["dt"], "Wells.Names": "",
         "Cycle.Names": "constant rain", "Cycle.constant.Names": "alltime", "Cycle.constant.alltime.Length": 1, "Cycle.constant.Repeat": -1, "Cycle.rain.Names": "wet dry", "Cycle.rain.Repeat": 1, "Cycle.rain.wet.Length": round(c["wet"] / c["dt"]), "Cycle.rain.dry.Length": round(c["dry"] / c["dt"]),
         "BCPressure.PatchNames": "left right front back bottom top", "Patch.top.BCPressure.Type": "OverlandFlow" if c.get("vee") else "OverlandKinematic", "Patch.top.BCPressure.Cycle": "rain", "Patch.top.BCPressure.wet.Value": -c["rain"], "Patch.top.BCPressure.dry.Value": 0., **{f"Patch.{q}.BCPressure.{a}": b for q in ("left", "right", "front", "back", "bottom") for a, b in (("Type", "FluxConst"), ("Cycle", "constant"), ("alltime.Value", 0.))},
         "TopoSlopesX.Type": "PFBFile", "TopoSlopesX.GeomNames": "domain", "TopoSlopesX.FileName": "sx.pfb", "TopoSlopesY.Type": "PFBFile", "TopoSlopesY.GeomNames": "domain", "TopoSlopesY.FileName": "sy.pfb", "Mannings.Type": "PFBFile", "Mannings.GeomNames": "domain", "Mannings.FileName": "man.pfb",
         "PhaseSources.water.Type": "Constant", "PhaseSources.water.GeomNames": "domain", "PhaseSources.water.Geom.domain.Value": 0., "ICPressure.Type": "PFBFile", "ICPressure.GeomNames": "domain", "Geom.domain.ICPressure.FileName": "start.pfb", "KnownSolution": "NoKnownSolution",
         "Solver": "Richards", "Solver.MaxIter": 250000, "Solver.TerrainFollowingGrid": True, "Solver.Nonlinear.MaxIter": 100, "Solver.Nonlinear.ResidualTol": 1e-7, "Solver.Nonlinear.StepTol": 1e-25, "Solver.Nonlinear.EtaChoice": "EtaConstant", "Solver.Nonlinear.EtaValue": 1e-3, "Solver.Nonlinear.UseJacobian": True, "Solver.Nonlinear.DerivativeEpsilon": 1e-16, "Solver.Nonlinear.Globalization": "LineSearch",
         "Solver.Linear.KrylovDimension": 70, "Solver.Linear.MaxRestarts": 2, "Solver.Linear.Preconditioner": "PFMG", "Solver.MaxConvergenceFailures": 8, "Solver.PrintPressure": True, "Solver.PrintSaturation": False, "Solver.PrintSubsurfData": False, "Solver.PrintMask": False}
    (d / "w.pfidb").write_text(f"{len(K)}\n" + "".join(f"{len(a)}\n{a}\n{len(str(b))}\n{b}\n" for a, b in K.items())); r = subprocess.run([PFMPI, "-np", "1", PF / "bin/parflow", "w"], cwd=d, env=dict(os.environ, PARFLOW_DIR=str(PF)), capture_output=True, text=True)
    F = sorted(d.glob("w.out.press.*.pfb")); 
    if r.returncode or len(F) < 2: raise RuntimeError("ParFlow stopped: " + (r.stdout + r.stderr)[-900:] + ((d / "w.out.txt").read_text()[-900:] if (d / "w.out.txt").exists() else ""))
    tt = np.array([float(l.split()[1]) for l in (d / "w.out.log").read_text().split("\n") if len(l.split()) == 6 and l.split()[0].isdigit()])      # times of the files, from the log
    q = []
    if c.get("vee"):                                      # impermeable: outflow is the rain less the gain of water on the surface
        S = np.array([np.maximum(pfb_read(g)[-1], 0).sum() for g in F]) * c["dx"] * c["dy"]; r = c["rain"] * nx * ny * c["dx"] * c["dy"]; q = (r * np.diff(np.minimum(tt, c["wet"])) - np.diff(S)) / np.diff(tt)
        return np.r_[0, (tt[1:] + tt[:-1]) / 2] * 60, np.r_[0, q] / 60, None
    for g in F: h = pfb_read(g)[-1]; q.append(sum(max(h[j - 1, i - 1], 0) ** (5 / 3) * w * so**.5 / (man[j - 1, i - 1] / 3600) for i, j, w in out))
    return tt * 60, np.array(q) / 60, None

def main():
    jobs = {(n, k): (parflow, n, c) if k == "ParFlow" else (vs3dt, n, c, k) for n, c in CASES.items() for k in ("ParFlow", "kinematic", "diffusive")}
    with ThreadPoolExecutor(6) as ex: R = {k: ex.submit(j[0], *j[1:]) for k, j in jobs.items()}; R = {k: f.result() for k, f in R.items()}
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt; plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4", "legend.frameon": False})
    f, ax = plt.subplots(2, 2, figsize=(9, 6), constrained_layout=True); out = {}
    for a, (n, c) in zip(ax.flat, CASES.items()):
        tp, qp, _ = R[n, "ParFlow"]; u, m = (60., "m³/s") if c.get("vee") else (1., "m³/min"); a.plot(tp[::2], qp[::2] / u, "o", ms=3.5, color="#d1495b", label="ParFlow"); o = {"parflow_peak": qp.max() / u, "parflow_volume_m3": float(np.trapezoid(qp, tp))}
        for k, col in (("kinematic", "#1b6ca8"), ("diffusive", "#2e8b57")):
            t, q, e = R[n, k]; a.plot(t, q / u, color=col, label="VS3DT, " + k, ls="-" if k == "kinematic" else "--"); o[k] = dict(peak=q.max() / u, volume_m3=float(np.sum(q * np.diff(np.r_[0, t]))), rms_percent_of_peak=100 * float(np.sqrt(np.mean((np.interp(tp, t, q) - qp) ** 2)) / qp.max()), balance_percent=float(e))
        rain = c["rain"] * c["wet"] * c["nx"] * c["dx"] * c["ny"] * c["dy"]; o["rain_m3"] = rain; out[n] = o; a.set(title=n[0].upper() + n[1:], xlabel="Minutes", ylabel="Outflow, " + m); a.legend(fontsize=8)
    np.savez_compressed(H.parent / "tests/data/overland_parflow.npz", **{f"{k}{m}": R[n, "ParFlow"][m] for k, n in enumerate(CASES) for m in (0, 1)})      # for test t18
    (H / "figures").mkdir(exist_ok=True); f.savefig(H / "figures/overland.png", dpi=170); (H / "overland_results.json").write_text(json.dumps(out, indent=1)); print(json.dumps(out, indent=1))
if __name__ == "__main__": main()
