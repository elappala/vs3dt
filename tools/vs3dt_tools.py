"""Python tools for VS3DT: write input, run, read results, POLARIS soils, slices and 3-D views.

Needs numpy and matplotlib. GDAL (in QGIS) or rasterio is used for rasters; PyVista, if present, for 3-D windows.
Arrays are ordered [layer k, row j, column i]; k = 0 is the top layer and j = 0 is the south (lowest y) row.
On a Voronoi grid (vs3dt_voronoi.py) they are ordered [layer k, cell i], and rows and columns of the plots are
vertical planes at 200 even steps across the model.
"""
import os, shutil, subprocess, sys, time
from pathlib import Path
import numpy as np
if str(Path(__file__).resolve().parent) not in sys.path: sys.path.insert(0, str(Path(__file__).resolve().parent))
from vs3dt_stop import check, pool, status

HERE = Path(__file__).resolve().parent
_B = HERE.parent / "bin"; _X = ".exe" if os.name == "nt" else ""
EXE = next((_B / (n + _X) for n in ("vs3dt", "vs3dt_serial") if (_B / (n + _X)).exists()), _B / ("vs3dt" + _X))      # with MPI, or with threads only
if str(HERE) not in sys.path: sys.path.insert(0, str(HERE))

# ------------------------------------------------------------------ input
def _fmt(v):
    if isinstance(v, (bool, np.bool_)): return ".true." if v else ".false."
    if isinstance(v, (int, np.integer)): return str(int(v))
    if isinstance(v, (float, np.floating)): return repr(float(v))
    if isinstance(v, (str, Path)): return "'" + str(v).replace("'", "''") + "'"
    return ", ".join(_fmt(x) for x in np.asarray(v).ravel(order="F").tolist())

def group(name, **kw):
    """One namelist group as text. obs = [(i, j, k), ...] counts from 1."""
    out = []
    for k, v in kw.items():
        if v is None: continue
        if k == "obs": v = np.asarray(v, int).T
        out.append(f"  {k} = {_fmt(v)}")
    return f"&{name}\n" + "\n".join(out) + "\n/\n"

def write_input(path, simulation, grid, soil, materials=(), zones=(), tables=(), soil_arrays=None, solver=None,
                initial=None, et=None, surface=None, output=None, periods=(), quality=None):
    """Write a VS3DT input file. Every argument is a dict of namelist items; a period may hold 'bc', a list of records."""
    t = ["! VS3DT input written by vs3dt_tools.py\n", group("simulation", **simulation), group("grid", **grid)]
    if solver: t.append(group("solver", **solver))
    t.append(group("soil", **{"nmat": len(materials), **soil}))
    t += [group("material", **m) for m in materials] + [group("table", **m) for m in tables] + [group("zone", **z) for z in zones]
    for n, g in (("soil_arrays", soil_arrays), ("initial", initial), ("et", et), ("surface", surface), ("quality", quality), ("output", output)):
        if g: t.append(group(n, **g))
    for p in periods:
        p = dict(p); bc = p.pop("bc", [])
        t.append(group("period", **p))
        t += [b if isinstance(b, str) else " ".join(str(x) for x in b) for b in bc]
        t = [x if x.endswith("\n") else x + "\n" for x in t] + ["END\n"]
    path = Path(path); path.parent.mkdir(parents=True, exist_ok=True); path.write_text("".join(t)); return path

def write_array(path, a):
    """Save a [k, j, i] or [j, i] array as the raw 8-byte file that VS3DT reads (name must end in .bin)."""
    a = np.asarray(a, "<f8")
    if not np.isfinite(a).all(): raise ValueError(f"{path}: the array holds missing values")
    Path(path).parent.mkdir(parents=True, exist_ok=True); a.ravel(order="C").tofile(path); return Path(path).name

def _progress(inp):
    """A function that tells how far a run is, from the last line of its water balance."""
    import re
    t = inp.read_text(errors="replace"); q = lambda k, e: float((re.search(rf"^\s*{k}\s*=\s*([-+.\deEdD]+)", t, re.M | re.I) or [0, e])[1].lower().replace("d", "e")); last, first = q("tmax", "0"), q("tstart", "0"); f = inp.with_name(inp.stem + "_balance.csv"); start = time.time()
    def tell():
        try:
            if f.stat().st_mtime < start - 1: return                     # of an earlier run
            with open(f, "rb") as h: h.seek(max(0, f.stat().st_size - 2000)); L = h.read().decode(errors="replace").split("\n")
            d = float(L[-2].split(",")[0])
        except (OSError, ValueError, IndexError): return
        status(f"warm-up, day {d - first:,.0f} of {-first:,.0f}" if d < 0 else f"day {d:,.0f} of {last:,.0f}")
    return tell

def _own_mpirun(exe):
    """The mpirun of the MPI that this program was compiled with, where vs3dt_laptop noted it. Another one would start copies that do not know of each other."""
    import json
    try: return str(Path(json.loads((exe.parent / "made.json").read_text())["mpi"]) / "mpirun")
    except (OSError, ValueError, KeyError, TypeError): return None

def run(inp, np_=1, threads=1, exe=None, quiet=True, timeout=None):
    """Run VS3DT on np_ processes; returns the screen text. Raises RuntimeError with the message if it stops."""
    inp = Path(inp).resolve(); exe = Path(exe or EXE)
    if not exe.exists(): raise FileNotFoundError(f"{exe} is missing: run 'make' in {exe.parents[1]}")
    if os.name == "nt": import vs3dt_windows as w; mpirun = w.mpiexec()                   # Microsoft MPI
    else: mpirun = next((m for m in (_own_mpirun(exe), "/opt/homebrew/bin/mpirun", "/usr/local/bin/mpirun", shutil.which("mpirun")) if m and os.path.exists(m)), None)
    serial = exe.with_name("vs3dt_serial" + exe.suffix)
    if serial.exists() and (np_ > 1 or os.name == "nt") and mpirun is None: exe = serial      # without its MPI library, Windows can't start the other one at all
    if exe.stem == "vs3dt_serial": threads, np_ = max(threads, np_), 1                      # the version without MPI shares the work between threads
    cmd = [str(exe), inp.name]
    if np_ > 1:
        if mpirun is None: raise FileNotFoundError("mpirun was not found; use np_=1 or install Open MPI (Windows: Microsoft MPI)")
        cmd = ([mpirun, "-n", str(np_)] if os.name == "nt" else [mpirun, "-np", str(np_), "--bind-to", "none"]) + cmd
    env = {k: v for k, v in os.environ.items() if not k.startswith(("DYLD_", "PYTHON", "OMPI_", "PMIX_"))}
    env["OMP_NUM_THREADS"] = str(threads)
    if (exe.parent / "lib").is_dir(): env["DYLD_LIBRARY_PATH"] = str(exe.parent / "lib")       # the Fortran library that fits, where the one of Open MPI does not (vs3dt_laptop.starts)
    day = _progress(inp); p = subprocess.Popen(cmd, cwd=inp.parent, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, **({"creationflags": 0x08000000} if os.name == "nt" else {})); end = None if timeout is None else time.time() + timeout
    try:
        while True:
            try: out, err = p.communicate(timeout=.3); break
            except subprocess.TimeoutExpired:
                check(); day()
                if end is not None and time.time() > end: raise
    except BaseException:                                                                  # Stop, or too long: the program ends too
        w.end(p) if os.name == "nt" else p.terminate()
        try: p.communicate(timeout=5)
        except subprocess.TimeoutExpired: p.kill(); p.communicate()
        raise
    if p.returncode or "NORMAL END" not in out: raise RuntimeError((out[-1500:] + err[-1500:]).strip())
    if not quiet: print(out)
    return out

# ------------------------------------------------------------------ results
class Results:
    """Field file (*.vsb). r.times; r.get('HEAD', n) gives the array of output n (negative counts from the end)."""
    def __init__(self, path):
        path = Path(path)
        if path.suffix != ".vsb": path = path.with_suffix(".vsb")
        self.path = path; b = path.read_bytes()
        if b[:8] not in (b"VS3DT001", b"VS3DT002"): raise ValueError(f"{path} is not a VS3DT field file")
        self.mesh = None; self.nx, self.ny, self.nz = np.frombuffer(b, "<i4", 3, 8); p = 20
        def take(n):
            nonlocal p
            a = np.frombuffer(b, "<f8", n, p); p += 8 * n; return a
        if b[7:8] == b"2":                 # Voronoi grid: nx is the number of vertical planes for plots, not of cells
            from vs3dt_voronoi import Mesh
            n = int(self.nx); nv, nc = map(int, np.frombuffer(b, "<i4", 2, p)); p += 8; vx, vy, x, y = take(nv), take(nv), take(n), take(n)
            q = np.frombuffer(b, "<i4", n + 1 + nc, p); p += 4 * (n + 1 + nc + (n + 1 + nc) % 2); self.mesh = Mesh(x, y, vx, vy, np.split(q[n + 1:] - 1, q[1:n] - 1))
            self.nx, self.ny = 200, max(1, min(200, int(round(200 * np.ptp(vy) / np.ptp(vx))))); self.x, self.y = np.linspace(vx.min(), vx.max(), self.nx + 1), np.linspace(vy.min(), vy.max(), self.ny + 1); self.shape = (self.nz, n)
        else: self.x, self.y = take(self.nx + 1), take(self.ny + 1); self.shape = (self.nz, self.ny, self.nx)
        n = int(np.prod(self.shape)); self.zb = take(n // self.nz * (self.nz + 1)).reshape(self.nz + 1, *self.shape[1:])   # layer boundaries, 0 = top
        self.xc, self.yc = (self.x[1:] + self.x[:-1]) / 2, (self.y[1:] + self.y[:-1]) / 2
        self.zc = (self.zb[1:] + self.zb[:-1]) / 2; self.times, self.data = [], []
        while p < len(b):
            t = float(take(1)[0]); nv = int(np.frombuffer(b, "<i4", 1, p)[0]); p += 4; d = {}
            for _ in range(nv):
                name = b[p:p + 8].decode().strip(); p += 8; d[name] = take(n).reshape(self.shape)
            self.times.append(t); self.data.append(d)
        self.times = np.array(self.times); self.active = self.data[0]["THETA"] > 0
    def at(self, t):
        """Index of the output nearest to time t."""
        return int(np.abs(self.times - t).argmin())
    def get(self, name, n=-1):
        a = np.where(self.active, self.data[n][name], np.nan); return a
    def total_head(self, n=-1): return self.get("HEAD", n) + self.zc
    def water_table(self, n=-1):
        """Elevation where the pressure head is zero, following each column down from the land surface."""
        h, zc = self.get("HEAD", n).reshape(self.nz, -1), self.zc.reshape(self.nz, -1); wt = np.full(h.shape[1], np.nan)
        for i in range(h.shape[1]):
            c, z = h[:, i], zc[:, i]; w = np.where(c >= 0)[0]
            if not len(w): continue
            k = w[0]
            wt[i] = z[k] + c[k] if k == 0 or not np.isfinite(c[k-1]) else z[k] + (z[k-1] - z[k]) * c[k] / (c[k] - c[k-1])
        return wt.reshape(self.shape[1:])

def read_rows(path):
    """Names of the columns of an output file, and its numbers [row, column]."""
    import re
    with open(path) as f: names = f.readline().strip().split(","); L = [re.sub(r"(\d)([-+]\d{3})(?=\s*(,|$))", r"\1E\2", l) for l in f]        # Fortran leaves out the E of an exponent with three digits
    return names, np.atleast_2d(np.genfromtxt(L, delimiter=","))
def read_csv(path):
    """Observation or balance file as a dict of columns."""
    names, a = read_rows(path); return {n: a[:, i] for i, n in enumerate(names)}

# ------------------------------------------------------------------ POLARIS soils
POLARIS_URL = "http://hydrology.cee.duke.edu/POLARIS/PROPERTIES/v1.0/{v}/{stat}/{d}/lat{a}{a1}_lon{o}{o1}.tif"
POLARIS_DEPTHS = [("0_5", 0, .05), ("5_15", .05, .15), ("15_30", .15, .30), ("30_60", .30, .60), ("60_100", .60, 1.0), ("100_200", 1.0, 2.0)]
POLARIS_VARS = ("ksat", "alpha", "n", "theta_s", "theta_r")
KPA_PER_M = 9.80665                    # pressure of one metre of water
KS_TO = {"m/d": .24, "m/h": .01, "m/s": .01 / 3600, "cm/h": 1.0, "cm/d": 24.0}

def polaris_convert(raw, k_unit="m/d"):
    """POLARIS file units -> VS3DT units (metres).
    ksat is log10(cm/hr) and alpha is log10(1/kPa); n, theta_s and theta_r are NOT logarithms (POLARIS Readme)."""
    p = dict(ksat=10.0 ** raw["ksat"] * KS_TO[k_unit], alpha=10.0 ** raw["alpha"] * KPA_PER_M,
             n=np.array(raw["n"], float), por=np.array(raw["theta_s"], float), thr=np.array(raw["theta_r"], float))
    if np.nanmin(p["n"]) <= 1 or np.nanmax(p["n"]) > 10: raise ValueError("POLARIS n is outside 1 to 10: check the units")
    return p

def _reader():
    try:
        from osgeo import gdal; gdal.UseExceptions(); return "gdal", gdal
    except ImportError:
        import rasterio; return "rasterio", rasterio

def polaris_download(bounds, crs, shape, cache=None, stat="mean", log=print):
    """Six-depth POLARIS maps on a grid. bounds = (xmin, ymin, xmax, ymax) in crs; shape = (ny, nx).
    Returns {variable: [6, ny, nx]} in file units with row 0 in the south. A cache (.npz) avoids a second download."""
    if cache and Path(cache).exists():
        z = np.load(cache)
        if "bounds" in z.files and np.allclose(z["bounds"], bounds) and z["ksat"].shape[1:] == tuple(shape):
            log("  The soils are loaded already"); return {v: z[v] for v in POLARIS_VARS}
    from osgeo import gdal, osr
    gdal.UseExceptions(); gdal.SetConfigOption("GDAL_HTTP_MAX_RETRY", "4"); gdal.SetConfigOption("GDAL_DISABLE_READDIR_ON_OPEN", "EMPTY_DIR"); [gdal.SetConfigOption(k, q) for k, q in (("GDAL_HTTP_CONNECTTIMEOUT", "20"), ("GDAL_HTTP_LOW_SPEED_LIMIT", "100"), ("GDAL_HTTP_LOW_SPEED_TIME", "45"))]
    s, w = osr.SpatialReference(), osr.SpatialReference(); s.SetFromUserInput(crs); w.ImportFromEPSG(4326)
    for q in (s, w): q.SetAxisMappingStrategy(osr.OAMS_TRADITIONAL_GIS_ORDER)
    lo = osr.CoordinateTransformation(s, w).TransformBounds(*bounds, 21)
    tiles = [(a, o) for a in range(int(np.floor(lo[1])), int(np.floor(lo[3])) + 1) for o in range(int(np.floor(lo[0])), int(np.floor(lo[2])) + 1)]
    def one(v):
        rows = []
        for d, _, _ in POLARIS_DEPTHS:
            src = ["/vsicurl/" + POLARIS_URL.format(v=v, stat=stat, d=d, a=a, a1=a + 1, o=o, o1=o + 1) for a, o in tiles]
            r = gdal.Warp("", src, format="MEM", outputBounds=bounds, width=shape[1], height=shape[0], dstSRS=s.ExportToWkt(),
                          resampleAlg="average", srcNodata=-9999, dstNodata=-9999, outputType=gdal.GDT_Float64)
            a = r.ReadAsArray(); a = np.where(a < -9000, np.nan, a)[::-1]
            if not np.isfinite(a).any(): raise RuntimeError(f"POLARIS has no {v} here (it covers the conterminous United States)")
            rows.append(_fill(a))
        return np.array(rows)
    with pool(5) as ex: out = dict(zip(POLARIS_VARS, ex.map(one, POLARIS_VARS)))
    log("  POLARIS: five properties read at six depths")
    if cache: Path(cache).parent.mkdir(parents=True, exist_ok=True); np.savez_compressed(cache, bounds=np.array(bounds, float), **out)
    return out

def _fill(a):                          # missing cells (water, towns) take the mean of their neighbours
    a = a.copy()
    while np.isnan(a).any():
        check(); p = np.pad(a, 1, constant_values=np.nan)
        s = np.stack([p[1 + dj:p.shape[0] - 1 + dj, 1 + di:p.shape[1] - 1 + di] for dj in (-1, 0, 1) for di in (-1, 0, 1)])
        ok = np.isfinite(s); m = np.where(ok, s, 0).sum(0) / np.maximum(ok.sum(0), 1); hole = np.isnan(a) & ok.any(0); a[hole] = m[hole]
    return a

def polaris_layers(raw, thickness, k_unit="m/d"):
    """Average the six POLARIS depths into model layers of the given thickness (m, top first). ksat and alpha are averaged
    as logarithms, as in the ParFlow notebook. Layers below 2 m take the 1-2 m value."""
    b = np.concatenate([[0], np.cumsum(thickness)]); out = {v: [] for v in raw}
    for t, e in zip(b[:-1], b[1:]):
        w = np.array([max(0.0, min(e, z1) - max(t, z0)) for _, z0, z1 in POLARIS_DEPTHS])
        if w.sum() <= 0: w[-1] = 1
        for v in raw: out[v].append(np.tensordot(w / w.sum(), raw[v], 1))
    return polaris_convert({v: np.array(a) for v, a in out.items()}, k_unit)

# ------------------------------------------------------------------ slices and plots
LABEL = {"HEAD": "Pressure head", "THETA": "Moisture content", "CONC": "Concentration", "TOTAL": "Total head", "SAT": "Saturation",
         "VX": "Darcy velocity, x", "VY": "Darcy velocity, y", "VZ": "Darcy velocity, upward"}
CMAP = {"HEAD": "RdYlBu", "THETA": "YlGnBu", "CONC": "magma_r", "TOTAL": "viridis", "SAT": "YlGnBu"}

def field(r, name, n=-1):
    """Named field, or an array [k, j, i] passed straight through."""
    if not isinstance(name, str): return np.asarray(name, float)
    return r.total_head(n) if name.upper() == "TOTAL" else r.get(name.upper(), n)

def _look(name, a, kw):
    kw = dict(kw); nm = name.upper() if isinstance(name, str) else ""
    kw.setdefault("cmap", CMAP.get(nm, "RdBu" if nm.startswith("V") else "viridis"))
    if "norm" not in kw and "vmin" not in kw and np.isfinite(a).any():
        lo, hi = np.nanpercentile(a, [1, 99])
        if nm == "HEAD" and lo < 0 < hi:
            from matplotlib.colors import TwoSlopeNorm
            kw["norm"] = TwoSlopeNorm(0, lo, hi)
        elif hi > lo: kw["vmin"], kw["vmax"] = lo, hi
    return kw, LABEL.get(nm, "Value")

def slice_layer(r, name, k=0, n=-1): return field(r, name, n)[k]

def slice_depth(r, name, depth, n=-1):
    """Map of the cells that hold a given depth below the land surface."""
    a, d = field(r, name, n), r.zb[0] - r.zb; k = np.clip((d[1:] < depth).sum(0), 0, r.nz - 1)
    return np.where(depth <= d[-1], np.take_along_axis(a, k[None], 0)[0], np.nan)

def slice_elevation(r, name, z, n=-1):
    """Horizontal cut at elevation z; cells above the land surface or below the model are blank."""
    a = field(r, name, n); inside = (z <= r.zb[:-1]) & (z > r.zb[1:]); k = inside.argmax(0)
    return np.where(inside.any(0), np.take_along_axis(a, k[None], 0)[0], np.nan)

def section(r, name, row=None, col=None, line=None, n=-1, samples=400):
    """Vertical slice along a row (j), a column (i) or a line [(x, y), (x, y), ...].
    Returns distance edges, layer boundaries [k, m] and values [k, m]."""
    a = field(r, name, n)
    if r.mesh is not None:
        if row is not None: line = [(r.x[0], r.yc[row]), (r.x[-1], r.yc[row])]
        if col is not None: line = [(r.xc[col], r.y[0]), (r.xc[col], r.y[-1])]
        p = np.asarray(line, float); s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))]); f = np.linspace(0, s[-1], 4 * samples + 1); m = (f[1:] + f[:-1]) / 2
        c = r.mesh.locate(np.interp(m, s, p[:, 0]), np.interp(m, s, p[:, 1])); g = np.r_[0, np.where(np.diff(c))[0] + 1]; c = c[g]        # one strip for every cell crossed
        return np.r_[f[g], f[-1]], r.zb[:, c], np.where(c < 0, np.nan, a[:, c])
    if row is not None: return r.x - r.x[0], r.zb[:, row, :], a[:, row, :]
    if col is not None: return r.y - r.y[0], r.zb[:, :, col], a[:, :, col]
    p = np.asarray(line, float); s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))])
    e = np.linspace(0, s[-1], samples + 1); m = (e[1:] + e[:-1]) / 2
    x, y = np.interp(m, s, p[:, 0]), np.interp(m, s, p[:, 1])
    i, j = np.searchsorted(r.x, x, "right") - 1, np.searchsorted(r.y, y, "right") - 1
    out = (i < 0) | (j < 0) | (i >= r.nx) | (j >= r.ny); i, j = np.clip(i, 0, r.nx - 1), np.clip(j, 0, r.ny - 1)
    return e, r.zb[:, j, i], np.where(out, np.nan, a[:, j, i])

def plot_map(r, name, k=None, depth=None, elevation=None, n=-1, ax=None, grid=False, title=None, unit="", colorbar=True, **kw):
    """Map view of a layer (k), a depth below land surface, or an elevation. name may also be a [j, i] array."""
    import matplotlib.pyplot as plt
    if not isinstance(name, str) and np.ndim(name) == r.zb.ndim - 1: a, w = np.asarray(name, float), ""
    elif depth is not None: a, w = slice_depth(r, name, depth, n), f"at depth {depth:g}"
    elif elevation is not None: a, w = slice_elevation(r, name, elevation, n), f"at elevation {elevation:g}"
    else: a, w = slice_layer(r, name, k or 0, n), f"in layer {(k or 0) + 1}"
    ax = ax or plt.subplots(figsize=(7, 5), constrained_layout=True)[1]; kw, lab = _look(name, a, kw)
    if r.mesh is not None:
        from matplotlib.collections import PolyCollection
        g = r.mesh.polygons(); on = np.where(np.isfinite(a))[0]; nm = kw.pop("norm", None) or plt.Normalize(kw.pop("vmin", None), kw.pop("vmax", None))
        m = ax.add_collection(PolyCollection([g[q] for q in on], array=a[on], norm=nm, edgecolors="0.45" if grid else "face", linewidths=.25, **kw)); ax.set(xlim=(r.x[0], r.x[-1]), ylim=(r.y[0], r.y[-1]))
    else: m = ax.pcolormesh(r.x, r.y, np.ma.masked_invalid(a), edgecolors="0.6" if grid else "none", linewidth=.2 if grid else 0, **kw)
    ax.set(aspect="equal", xlabel="x", ylabel="y", title=title or f"{lab} {w}"); ax.ticklabel_format(useOffset=False, style="plain")
    if colorbar: ax.figure.colorbar(m, ax=ax, label=unit or lab, shrink=.8)
    return ax

def plot_section(r, name, row=None, col=None, line=None, n=-1, ax=None, grid=False, water_table=True, title=None, unit="", colorbar=True, maxdepth=None, **kw):
    """Vertical slice, drawn with the true shape of the layers. grid=True draws the cells; maxdepth shows only the ground
    down to that depth below the lowest point of the land surface on the slice."""
    import matplotlib.pyplot as plt
    from matplotlib.collections import PolyCollection
    e, z, a = section(r, name, row, col, line, n); ax = ax or plt.subplots(figsize=(9, 3.8), constrained_layout=True)[1]; kw, lab = _look(name, a, kw)
    nk, m = a.shape; k, i = np.where(np.isfinite(a)); zz = z
    ed = np.concatenate([zz[:, :1], (zz[:, 1:] + zz[:, :-1]) / 2, zz[:, -1:]], 1) if line is None and r.mesh is None else None
    L, R = (ed[:, :-1], ed[:, 1:]) if ed is not None else (zz, zz)          # smooth layer lines along rows and columns
    v = np.stack([np.stack([e[i], L[k, i]], 1), np.stack([e[i + 1], R[k, i]], 1), np.stack([e[i + 1], R[k + 1, i]], 1), np.stack([e[i], L[k + 1, i]], 1)], 1)
    norm = kw.pop("norm", None) or plt.Normalize(kw.pop("vmin", None), kw.pop("vmax", None))
    pc = PolyCollection(v, array=a[k, i], cmap=kw["cmap"], norm=norm, edgecolors="0.45" if grid and (line is None or r.mesh is not None) else "face", linewidths=.25)
    ax.add_collection(pc); ax.autoscale_view()
    if maxdepth and len(i): ax.set_ylim(z[0, i].min() - maxdepth, z[0, i].max() + .05 * maxdepth)
    if water_table and "HEAD" in r.data[n]:
        h, x = section(r, "HEAD", row, col, line, n)[2], (e[1:] + e[:-1]) / 2; zc = (z[1:] + z[:-1]) / 2; w = np.full(m, np.nan)
        for q in range(m):
            s = np.where(h[:, q] >= 0)[0]
            if len(s):
                t = s[0]; w[q] = zc[t, q] + h[t, q] if t == 0 or not np.isfinite(h[t-1, q]) else zc[t, q] + (zc[t-1, q] - zc[t, q]) * h[t, q] / (h[t, q] - h[t-1, q])
        if np.isfinite(w).any(): ax.plot(x, w, color="#0b3c8c", lw=1.6, label="Water table"); ax.legend(loc="lower right", fontsize=8, frameon=True)
    w = f"at y = {r.yc[row]:.0f}" if r.mesh is not None and row is not None else f"at x = {r.xc[col]:.0f}" if r.mesh is not None and col is not None else f"along row {row + 1}" if row is not None else f"along column {col + 1}" if col is not None else "along the line"
    ax.set(xlabel="Distance", ylabel="Elevation", title=title or f"{lab} {w}")
    if colorbar: ax.figure.colorbar(pc, ax=ax, label=unit or lab, shrink=.9)
    return ax

def _corners(r):                       # layer boundaries at the cell corners
    p = np.pad(r.zb, ((0, 0), (1, 1), (1, 1)), mode="edge"); return (p[:, 1:, 1:] + p[:, :-1, 1:] + p[:, 1:, :-1] + p[:, :-1, :-1]) / 4

def plot_3d(r, name, n=-1, cut=None, zscale=None, ax=None, grid=True, title=None, unit="", elev=28, azim=-60, colorbar=True, **kw):
    """Block view of the model coloured by a field. cut=(i, j) removes the block of cells with column >= i and row < j,
    so the inside of the model shows. Works with matplotlib alone."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    if r.mesh is not None: return _block_voronoi(r, name, n, cut, zscale, ax, grid, title, unit, elev, azim, colorbar, kw)
    a = field(r, name, n); on = np.isfinite(a) & r.active
    if cut is not None: on = on.copy(); on[:, :cut[1], cut[0]:] = False
    z = _corners(r); kw, lab = _look(name, a, kw); norm = kw.pop("norm", None) or plt.Normalize(kw.pop("vmin", None), kw.pop("vmax", None))
    if zscale is None: zscale = .35 * max(np.ptp(r.x), np.ptp(r.y)) / max(np.ptp(z), 1e-30)
    p = np.pad(on, 1); X, Y = r.x, r.y; polys, vals = [], []
    P = lambda i, j, k: np.stack([X[i], Y[j], z[k, j, i] * zscale], 1)
    for (dk, dj, di), c in {(-1, 0, 0): ((0,0,0),(1,0,0),(1,1,0),(0,1,0)), (1, 0, 0): ((0,0,1),(1,0,1),(1,1,1),(0,1,1)),
                            (0, -1, 0): ((0,0,0),(1,0,0),(1,0,1),(0,0,1)), (0, 1, 0): ((0,1,0),(1,1,0),(1,1,1),(0,1,1)),
                            (0, 0, -1): ((0,0,0),(0,1,0),(0,1,1),(0,0,1)), (0, 0, 1): ((1,0,0),(1,1,0),(1,1,1),(1,0,1))}.items():
        nb = p[1 + dk:p.shape[0] - 1 + dk, 1 + dj:p.shape[1] - 1 + dj, 1 + di:p.shape[2] - 1 + di]
        k, j, i = np.where(on & ~nb)
        if len(k): polys.append(np.stack([P(i + q[0], j + q[1], k + q[2]) for q in c], 1)); vals.append(a[k, j, i])
    polys, vals = np.concatenate(polys), np.concatenate(vals)
    ax = ax or plt.figure(figsize=(9, 6.5)).add_subplot(projection="3d"); cm = plt.get_cmap(kw["cmap"])
    ax.add_collection3d(Poly3DCollection(polys, facecolors=cm(norm(vals)), edgecolors=(0, 0, 0, .18) if grid else "none", linewidths=.2))
    ax.set(xlim=(X[0], X[-1]), ylim=(Y[0], Y[-1]), zlim=(z.min() * zscale, z.max() * zscale), xlabel="x", ylabel="y", zlabel="Elevation", title=title or lab)
    ax.set_box_aspect((np.ptp(X), np.ptp(Y), np.ptp(z) * zscale)); ax.view_init(elev, azim)
    t = np.linspace(z.min(), z.max(), 4); ax.set_zticks(t * zscale, [f"{q:.3g}" for q in t]); ax.ticklabel_format(axis="x", useOffset=False, style="plain"); ax.ticklabel_format(axis="y", useOffset=False, style="plain")
    if colorbar: ax.figure.colorbar(plt.cm.ScalarMappable(norm, cm), ax=ax, label=unit or lab, shrink=.6, pad=.12)
    return ax

def _block_voronoi(r, name, n, cut, zscale, ax, grid, title, unit, elev, azim, colorbar, kw):
    """Block view of a Voronoi grid; cut=(x, y) removes the cells whose point lies east of x and south of y."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    m, a = r.mesh, field(r, name, n); on = np.isfinite(a) & r.active
    if cut is not None: on = on & ~((m.x > cut[0]) & (m.y < cut[1]))
    kw, lab = _look(name, a, kw); norm = kw.pop("norm", None) or plt.Normalize(kw.pop("vmin", None), kw.pop("vmax", None)); cm = plt.get_cmap(kw["cmap"])
    if zscale is None: zscale = .35 * max(np.ptp(r.x), np.ptp(r.y)) / max(np.ptp(r.zb), 1e-30)
    z = np.zeros((r.nz + 1, len(m.vx))); c = np.zeros(len(m.vx)); f = np.concatenate(m.cells); own = np.repeat(np.arange(m.n), [len(q) for q in m.cells]); np.add.at(c, f, 1)
    for k in range(r.nz + 1): np.add.at(z[k], f, r.zb[k, own])
    z = z / np.maximum(c, 1) * zscale; polys, vals, e = [], [], {}
    for i, q in enumerate(m.cells):
        k = np.where(on[:, i])[0]
        if len(k): polys.append(np.c_[m.vx[q], m.vy[q], z[k[0], q]]); vals.append(a[k[0], i])
        for s, t in zip(q, np.roll(q, -1)): e.setdefault((min(s, t), max(s, t)), []).append(i)
    for (s, t), o in e.items():                                   # sides that stand free
        for i, j in ((o[0], o[-1]), (o[-1], o[0]))[:len(o)]:
            for k in np.where(on[:, i] & ~(on[:, j] if len(o) > 1 else False))[0]: polys.append(np.array([(m.vx[s], m.vy[s], z[k, s]), (m.vx[t], m.vy[t], z[k, t]), (m.vx[t], m.vy[t], z[k + 1, t]), (m.vx[s], m.vy[s], z[k + 1, s])])); vals.append(a[k, i])
    ax = ax or plt.figure(figsize=(9, 6.5)).add_subplot(projection="3d"); col = cm(norm(np.array(vals)))
    w = max(map(len, polys)); polys = np.array([np.r_[q, np.repeat(q[-1:], w - len(q), 0)] for q in polys])        # polygons of one length: matplotlib fails on mixed ones
    ax.add_collection3d(Poly3DCollection(polys, facecolors=col, edgecolors=(0, 0, 0, .18) if grid else col, linewidths=.2)); _axes3d(ax, r, zscale, title or lab, elev, azim)
    if colorbar: ax.figure.colorbar(plt.cm.ScalarMappable(norm, cm), ax=ax, label=unit or lab, shrink=.6, pad=.12)
    return ax

def _axes3d(ax, r, zscale, title, elev, azim):
    z0, z1 = np.nanmin(r.zb), np.nanmax(r.zb); ax.set(xlim=(r.x[0], r.x[-1]), ylim=(r.y[0], r.y[-1]), zlim=(z0 * zscale, z1 * zscale), xlabel="x", ylabel="y", zlabel="Elevation", title=title)
    ax.set_box_aspect((np.ptp(r.x), np.ptp(r.y), (z1 - z0) * zscale)); ax.view_init(elev, azim); t = np.linspace(z0, z1, 4); ax.set_zticks(t * zscale, [f"{q:.3g}" for q in t]); ax.ticklabel_format(axis="x", useOffset=False, style="plain"); ax.ticklabel_format(axis="y", useOffset=False, style="plain")

def plot_fence(r, name, rows=(), cols=(), lines=(), n=-1, zscale=None, ax=None, title=None, unit="", elev=30, azim=-60, colorbar=True, grid=False, **kw):
    """3-D view of vertical slices standing in their true places: rows and columns (from 0) and lines [(x, y), ...]."""
    import matplotlib.pyplot as plt
    from mpl_toolkits.mplot3d.art3d import Poly3DCollection
    a = field(r, name, n); kw, lab = _look(name, a, kw); norm = kw.pop("norm", None) or plt.Normalize(kw.pop("vmin", None), kw.pop("vmax", None)); cm = plt.get_cmap(kw["cmap"])
    if zscale is None: zscale = .35 * max(np.ptp(r.x), np.ptp(r.y)) / max(np.ptp(r.zb), 1e-30)
    if not (len(rows) or len(cols) or len(lines)): rows, cols = [r.ny // 2], [r.nx // 2]
    polys, vals = [], []
    def wall(px, py, z, q):                # px, py at the edges of the slice; z [k+1, m]; q [k, m]
        k, i = np.where(np.isfinite(q))
        polys.append(np.stack([np.stack([px[i + s], py[i + s], z[k + t, i] * zscale], 1) for s, t in ((0, 0), (1, 0), (1, 1), (0, 1))], 1)); vals.append(q[k, i])
    for j in rows: e, z, q = section(r, name, row=j, n=n); wall(e + r.x[0], np.full(len(e), r.yc[j]), z, q)
    for i in cols: e, z, q = section(r, name, col=i, n=n); wall(np.full(len(e), r.xc[i]), e + r.y[0], z, q)
    for p in lines:
        p = np.asarray(p, float); e, z, q = section(r, name, line=p, n=n, samples=200); s = np.concatenate([[0], np.cumsum(np.hypot(*np.diff(p, axis=0).T))]); wall(np.interp(e, s, p[:, 0]), np.interp(e, s, p[:, 1]), z, q)
    ax = ax or plt.figure(figsize=(9, 6.5)).add_subplot(projection="3d"); polys, vals = np.concatenate(polys), np.concatenate(vals)
    ax.add_collection3d(Poly3DCollection(polys, facecolors=cm(norm(vals)), edgecolors=(0, 0, 0, .25) if grid else cm(norm(vals)), linewidths=.2))
    X, Y = np.meshgrid(r.xc, r.yc)
    if r.mesh is None: top = np.where(r.active.any(0), r.zb[0], np.nan)
    else: c = r.mesh.locate(X, Y); top = np.where((c >= 0) & r.active.any(0)[c], r.zb[0][c], np.nan)
    if min(r.nx, r.ny) > 1: ax.plot_wireframe(X, Y, top * zscale, color="0.5", lw=.3, rcount=25, ccount=25)      # land surface
    z0, z1 = np.nanmin(r.zb), np.nanmax(r.zb); ax.set(xlim=(r.x[0], r.x[-1]), ylim=(r.y[0], r.y[-1]), zlim=(z0 * zscale, z1 * zscale), xlabel="x", ylabel="y", zlabel="Elevation", title=title or f"{lab}, vertical slices")
    ax.set_box_aspect((np.ptp(r.x), np.ptp(r.y), (z1 - z0) * zscale)); ax.view_init(elev, azim); t = np.linspace(z0, z1, 4); ax.set_zticks(t * zscale, [f"{q:.3g}" for q in t]); ax.ticklabel_format(axis="x", useOffset=False, style="plain"); ax.ticklabel_format(axis="y", useOffset=False, style="plain")
    if colorbar: ax.figure.colorbar(plt.cm.ScalarMappable(norm, cm), ax=ax, label=unit or lab, shrink=.6, pad=.12)
    return ax

def slice_viewer(r, name="THETA", n=-1, k=0, row=None, col=None):
    """Map and two vertical slices with sliders for time, layer, row and column, and buttons for the variable.
    Clicking the map moves both slices. The sliders need a live window (QGIS, or %matplotlib widget or qt in Jupyter);
    elsewhere it is a still picture of the slices asked for. Returns the figure."""
    import matplotlib.pyplot as plt
    from matplotlib.widgets import RadioButtons, Slider
    st = dict(name=name, n=n % len(r.times), k=k, row=r.ny // 2 if row is None else row, col=r.nx // 2 if col is None else col)
    f = plt.figure(figsize=(12, 7.2)); axs = [f.add_axes(b) for b in ((.085, .30, .40, .62), (.56, .66, .36, .26), (.56, .30, .36, .26))]; cx = f.add_axes((.94, .30, .012, .6)); names = [v for v in ("THETA", "HEAD", "TOTAL", "CONC") if v == "TOTAL" or v in r.data[0]]
    at = lambda c, key: f"{'Row' if c == 'y' else 'Column'} {st[key] + 1}" if r.mesh is None else f"{c} = {(r.yc if c == 'y' else r.xc)[st[key]]:.0f}"
    def draw(*_):
        a = np.stack([field(r, st["name"], q) for q in sorted({0, st["n"], len(r.times) - 1})]); kw, lab = _look(st["name"], a, {}); cx.clear()
        for q in axs: q.clear()
        plot_map(r, st["name"], k=st["k"], n=st["n"], ax=axs[0], colorbar=False, title=f"{lab}, layer {st['k'] + 1}, time {r.times[st['n']]:g}", **kw); axs[0].axhline(r.yc[st["row"]], color="k", lw=1); axs[0].axvline(r.xc[st["col"]], color="k", lw=1)
        plot_section(r, st["name"], row=st["row"], n=st["n"], ax=axs[1], colorbar=False, title=f"{at('y', 'row')} (west to east)", **kw); plot_section(r, st["name"], col=st["col"], n=st["n"], ax=axs[2], colorbar=False, title=f"{at('x', 'col')} (south to north)", **kw)
        f.colorbar(axs[0].collections[0], cax=cx, label=lab); f.canvas.draw_idle()
    S = {}
    for q, (key, lab, hi) in enumerate((("n", "Time", len(r.times)), ("k", "Layer", r.nz), ("row", "Row", r.ny), ("col", "Column", r.nx))):
        if hi < 2: continue
        s = Slider(f.add_axes((.27, .16 - .04 * q, .6, .025)), lab, 1, hi, valinit=st[key] + 1, valstep=1, valfmt="%d"); s.on_changed(lambda v, key=key: (st.__setitem__(key, int(v) - 1), draw())); S[key] = s
    B = RadioButtons(f.add_axes((.03, .03, .15, .16)), [LABEL[v] for v in names], active=names.index(name) if name in names else 0); B.on_clicked(lambda t: (st.__setitem__("name", names[[LABEL[v] for v in names].index(t)]), draw()))
    def click(e):
        if e.inaxes is axs[0] and e.xdata is not None and not getattr(f.canvas.toolbar, "mode", ""):
            for key, ed, x in (("col", r.x, e.xdata), ("row", r.y, e.ydata)):
                if key in S: S[key].set_val(int(np.clip(np.searchsorted(ed, x), 1, len(ed) - 1)))
    f.canvas.mpl_connect("button_press_event", click); f._vs3dt = (S, B); draw(); return f           # keep the controls alive

def pyvista_grid(r, n=-1, zscale=1.0):
    """The model as a PyVista grid with every field, for interactive slicing (grid.slice_orthogonal(), grid.clip(...))."""
    import pyvista as pv
    if r.mesh is not None:
        m = r.mesh; nv = len(m.vx); z = np.zeros((r.nz + 1, nv)); c = np.zeros(nv); f = np.concatenate(m.cells); own = np.repeat(np.arange(m.n), [len(q) for q in m.cells]); np.add.at(c, f, 1)
        for k in range(r.nz + 1): np.add.at(z[k], f, r.zb[k, own])
        w = []; z = z / np.maximum(c, 1) * zscale
        for k in range(r.nz):
            for q in m.cells:
                t, b = q + k * nv, q + (k + 1) * nv; s = [[len(q), *t], [len(q), *b[::-1]]] + [[4, t[p], b[p], b[p - 1], t[p - 1]] for p in range(len(q))]; s = [x for y in s for x in y]; w += [len(s) + 1, len(q) + 2, *s]
        g = pv.UnstructuredGrid(np.array(w), np.full(m.n * r.nz, 42), np.c_[np.tile(m.vx, r.nz + 1), np.tile(m.vy, r.nz + 1), z.ravel()])
        for v in list(r.data[n]) + ["TOTAL"]: g.cell_data[v] = field(r, v, n).ravel()
        g.cell_data["active"] = r.active.astype(np.uint8).ravel(); return g.threshold(.5, scalars="active")
    z = _corners(r) * zscale; X, Y = np.meshgrid(r.x, r.y); K = r.nz + 1
    g = pv.StructuredGrid(np.broadcast_to(X, z.shape).copy().transpose(2, 1, 0), np.broadcast_to(Y, z.shape).copy().transpose(2, 1, 0), z.transpose(2, 1, 0))
    for v in list(r.data[n]) + ["TOTAL"]: g.cell_data[v] = field(r, v, n).ravel(order="C")
    g.cell_data["active"] = r.active.astype(np.uint8).ravel(); return g.threshold(.5, scalars="active")

# ------------------------------------------------------------------ rasters for QGIS
def save_cells(path, r, crs, layer="cells", **maps):
    """Save the outlines of a Voronoi grid with one column for every map given (name=array over the cells) as a GeoPackage for QGIS."""
    from osgeo import ogr, osr
    ogr.UseExceptions(); path = Path(path); path.parent.mkdir(parents=True, exist_ok=True); s = osr.SpatialReference(); s.SetFromUserInput(crs); path.unlink(missing_ok=True)
    d = ogr.GetDriverByName("GPKG").CreateDataSource(str(path)); L = d.CreateLayer(layer, s, ogr.wkbPolygon); m = r.mesh if hasattr(r, "mesh") else r; L.CreateField(ogr.FieldDefn("cell", ogr.OFTInteger))
    for k in maps: L.CreateField(ogr.FieldDefn(k, ogr.OFTReal))
    d.StartTransaction()
    for i, p in enumerate(m.polygons()):
        f = ogr.Feature(L.GetLayerDefn()); f["cell"] = i + 1
        for k, a in maps.items():
            if np.isfinite(a[i]): f[k] = float(a[i])
        f.SetGeometry(ogr.CreateGeometryFromWkt("POLYGON ((" + ", ".join(f"{x:.4f} {y:.4f}" for x, y in np.r_[p, p[:1]]) + "))")); L.CreateFeature(f)
    d.CommitTransaction(); d = None; return path

def save_raster(path, a, r, crs, cell=None, names=None):
    """Save a [j, i] map as a GeoTIFF (uniform dx and dy), or a stack [time, j, i] as one band for each time. A map on a Voronoi grid is sampled on square pixels of size cell."""
    a = np.asarray(a, float); a = a[None] if a.ndim == r.zb.ndim - 1 else a
    if r.mesh is not None:
        from types import SimpleNamespace
        x0, y0, x1, y1 = r.mesh.bounds; cell = cell or np.sqrt(r.mesh.area.min()) / 2; nx, ny = int(np.ceil((x1 - x0) / cell)), int(np.ceil((y1 - y0) / cell)); x, y = x0 + cell * np.arange(nx + 1), y0 + cell * np.arange(ny + 1)
        if ("map", cell) not in r.mesh._seen: r.mesh._seen["map", cell] = r.mesh.locate(*np.meshgrid((x[1:] + x[:-1]) / 2, (y[1:] + y[:-1]) / 2))      # once for all maps
        c = r.mesh._seen["map", cell]; a = np.where(c >= 0, a[:, c], np.nan); r = SimpleNamespace(x=x, y=y, nx=nx, ny=ny, mesh=None)
    dx, dy = np.diff(r.x), np.diff(r.y)
    if np.ptp(dx) > 1e-6 * dx[0] or np.ptp(dy) > 1e-6 * dy[0]: raise ValueError("a GeoTIFF needs uniform dx and dy")
    b = np.where(np.isfinite(a), a, -9999).astype("float32")[:, ::-1]; Path(path).parent.mkdir(parents=True, exist_ok=True); kind, lib = _reader()
    if kind == "gdal":
        from osgeo import osr
        s = osr.SpatialReference(); s.SetFromUserInput(crs); d = lib.GetDriverByName("GTiff").Create(str(path), int(r.nx), int(r.ny), len(b), lib.GDT_Float32, ["COMPRESS=DEFLATE", "PREDICTOR=2", "INTERLEAVE=BAND", "BIGTIFF=IF_SAFER"])
        d.SetGeoTransform((r.x[0], dx[0], 0, r.y[-1], 0, -dy[0])); d.SetProjection(s.ExportToWkt())
        for m, x in enumerate(b): q = d.GetRasterBand(m + 1); q.SetNoDataValue(-9999); q.WriteArray(x); names and q.SetDescription(str(names[m]))
        d.FlushCache(); d = None
    else:
        from rasterio.transform import from_origin
        with lib.open(path, "w", driver="GTiff", width=r.nx, height=r.ny, count=len(b), dtype="float32", crs=crs, transform=from_origin(r.x[0], r.y[-1], dx[0], dy[0]), nodata=-9999, compress="deflate") as o: o.write(b); names and [o.set_band_description(m + 1, str(q)) for m, q in enumerate(names)]
    return Path(path)

# ------------------------------------------------------------------ original VS2DT (for comparisons)
def write_vs2dt(folder, title, dx, dz, tex, mats, periods, init, tmax, tout, func=1, trans=None, wus=.5, eps=1e-5, hmax=.7, et=None, rad=False, units=("m", "d", "g"), numt=100000):
    """Write a VS2DT 3.3 data set for a section. dx, dz without the VS2DT border; tex [k, i], 0 = inactive.
    mats: [(Kz/Kx, Kx, Ss, porosity, alpha, thr, n)]; init: pressure head or ('wt', depth, hmin). Returns the folder."""
    f = Path(folder); f.mkdir(parents=True, exist_ok=True); nx, nz = len(dx), len(dz); B = lambda b: "T" if b else "F"
    L = [title[:78], f"{tmax} 0. 0.", f"{units[0]:4s}{units[1]:4s}{units[2]:4s}", f"{nx+2} {nz+2}", f"{len(periods)} -{numt}", f"{B(rad)} T {B(trans)}"]
    if trans: L.append(f"{B(trans.get('cis', False))} {B(trans.get('cit', False))} {B(trans.get('sorp', False))}")
    L += ["F F T F F", "F F F F F", "0 1.0", " ".join(f"{v:.10g}" for v in [dx[0], *dx, dx[-1]]), "0 1.0", " ".join(f"{v:.10g}" for v in [dz[0], *dz, dz[-1]]),
          f"{len(tout)}", " ".join(f"{t:.10g}" for t in tout), f"{eps} {hmax} {wus}" + (f" {trans['eps1']}" if trans else ""), "2 300", "T",
          f"{len(mats)+1} {len(mats[0])-1}" + (" 6" if trans else "") if not trans else f"{len(mats)+1} {len(mats[0])-1} 7", f"{func}" + (f" {trans.get('ads', 1)}" if trans else "")]
    L += ["1", "1. " + "0. " * (len(mats[0]) - 1)] + (["0. " * 7] if trans else [])
    for m, q in enumerate(mats): L += [str(m + 2), " ".join(f"{v:.10g}" for v in q)] + ([" ".join(f"{v:.10g}" for v in trans["ht"][m])] if trans else [])
    t = np.pad(np.where(np.asarray(tex) > 0, np.asarray(tex) + 1, 1), 1, constant_values=1); L += ["0"] + [" ".join(map(str, q)) for q in t]
    L += [f"2 1.0", f"{init[1]} {init[2]}"] if isinstance(init, tuple) else [f"0 {init}"]
    L.append("T T" if et else "F F")
    if et: L += [f"1 {tmax*10}"] + [str(et[k]) for k in ("pev", "sres", "ha", "pet", "rtdep", "rtbot", "rttop", "hroot")]
    if trans: L.append(f"0 {trans.get('c0', 0)}")
    for p in periods:
        L += [f"{p['tper']} {p['dt0']}", f"{p.get('tmlt',1.2)} {p['dtmax']} {p.get('dtmin',1e-8)} 0.1", f"{p.get('dsmax',1e6)} 0.0", f"{p.get('pond',0.0)}", "F", f"{B(et)} {B(et)} {B(p.get('seep'))}"]
        if p.get("seep"):
            L += [str(len(p["seep"]))]
            for face in p["seep"]: L += [f"{len(face)} 0"] + [f"{k+1} {i+1}" for k, i in face]
        L += ["1"] + [" ".join(map(str, (k1 + 1, k2 + 1, i1 + 1, i2 + 1, *rest))) for k1, k2, i1, i2, *rest in p["bc"]] + ["-999999 /"]
    L += ["-999999 /", "End"]; (f / "vs2dt.dat").write_text("\n".join(L) + "\n")
    (f / "vs2dt.fil").write_text("vs2dt.dat\nvs2dt.out\nfile07.out\nvariables.out\nbalance.out\nobs.out\n#\n"); return f

def read_vs2dt(folder, nz, nx, trans=False):
    """Pressure heads (and concentrations) of file 8 as [(time, head[k, i], conc)] without the border."""
    w = (Path(folder) / "variables.out").read_text().split(); out, i, n = [], 0, (nz + 2) * (nx + 2)
    while i < len(w):
        if w[i] != "TIME": i += 1; continue
        t = float(w[i + 2]); i += 4; g = lambda a: np.array(a, float).reshape(nz + 2, nx + 2)[1:-1, 1:-1]
        h = g(w[i:i + n]); i += n; c = None
        if trans: c = g(w[i:i + n]); i += n
        out.append((t, h, c))
    return out

# ------------------------------------------------------------------ land surface and the hydrologic cycle
SURFACE = {"DEPTH": "Depth of water on the surface", "FLOW": "Flow over the land surface", "SNOW": "Snow, water equivalent", "CANOPY": "Water on the leaves", "PRECIP": "Precipitation", "CANEVAP": "Evaporation from wet leaves", "MELT": "Snowmelt", "INFIL": "Infiltration", "EXFIL": "Seepage to the surface",
           "RECHARGE": "Recharge", "SOILEVAP": "Evaporation from the soil", "OPENEVAP": "Evaporation from open water", "TRANSP": "Transpiration"}

class Surface:
    """Maps of the land surface (*.vsu), in the shape of a layer of the Results r. s.get('DEPTH', n) is the state of output n;
    s.total('INFIL', n, since=0) is the depth of water that has passed between time since and output n."""
    def __init__(self, r, path=None):
        b = Path(path or r.path.with_suffix(".vsu")).read_bytes()
        if b[:8] != b"VS3DTS01": raise ValueError("This is not a VS3DT surface file")
        nx, ny, nv, _ = map(int, np.frombuffer(b, "<i4", 4, 8)); self.names = [b[24 + 8 * m:32 + 8 * m].decode().strip() for m in range(nv)]; a = np.frombuffer(b, "<f8", offset=24 + 8 * nv).reshape(-1, 1 + nv * nx * ny)
        self.times = a[:, 0]; self.data = a[:, 1:].reshape(-1, nv, *r.shape[1:]); self.on = r.active[0]
    def at(self, t): return int(np.abs(self.times - t).argmin())
    def get(self, name, n=-1): return np.where(self.on, self.data[n][self.names.index(name.upper())], np.nan)
    def total(self, name, n=-1, since=None): return self.get(name, n) - (0 if since is None else self.get(name, self.at(since)))

def cycle(path, area, since=None, until=None, scale=1000.):
    """Every part of the hydrologic cycle between two times, as depths over the area (mm for a model in metres).
    Returns {'fluxes': {name: depth}, 'stores': {name: change}, 'other': ...}: precipitation = losses + gains of the stores + other."""
    c = read_csv(str(Path(path).with_suffix("")) + "_cycle.csv"); t = c["time"]; a = t[0] if since is None else since; e = t[-1] if until is None else until; f = scale / area; i0, i1 = (int(np.abs(t - q).argmin()) for q in (a, e)); m = slice(i0 + 1, i1 + 1)
    q = {k: float((c[k][m] * c["dt"][m]).sum() * f) for k in c if k not in ("time", "dt") and not k.endswith("_store")}; s = {k[:-6]: float((c[k][i1] - c[k][i0]) * f) for k in c if k.endswith("_store")}
    return dict(fluxes=q, stores=s, other=q["precipitation"] + q.get("irrigation", 0.) + q.get("discharges", 0.) - q.get("withdrawals", 0.) - sum(q[k] for k in ("canopy_evap", "soil_evap", "open_water_evap", "transpiration", "stream_outflow")) - sum(s.values()), days=float(t[i1] - t[i0]))

def cycle_rows(c):
    """The hydrologic cycle as (name, depth, 'in' | 'out' | 'store' | 'inside') for a table or a figure."""
    q, s = c["fluxes"], c["stores"]; R = [("Precipitation", q["precipitation"], "in"), ("Evaporation from wet leaves", q["canopy_evap"], "out"), ("Evaporation from the soil", q["soil_evap"], "out"), ("Evaporation from open water", q["open_water_evap"], "out"), ("Transpiration", q["transpiration"], "out"), ("Streamflow out", q["stream_outflow"], "out")]
    if q.get("irrigation"): R.insert(1, ("Irrigation", q["irrigation"], "in"))
    if q.get("discharges"): R.insert(1 + bool(q.get("irrigation")), ("Discharges of treatment plants", q["discharges"], "in"))
    if q.get("withdrawals"): R.append(("Withdrawals from wells and streams", q["withdrawals"], "out"))
    R += [(f"Gain in {n}", s[k], "store") for k, n in (("canopy", "water on the leaves"), ("snow", "snow"), ("surface_water", "surface water"), ("soil_water", "soil water"), ("groundwater", "groundwater"))]
    if abs(c["other"]) > 1e-3 * max(1, q["precipitation"]): R.append(("Other boundaries", c["other"], "out"))
    return R + [(n, q[k], "inside") for k, n in (("snowfall", "Snowfall, part of precipitation"), ("snowmelt", "Snowmelt"), ("infiltration", "Infiltration"), ("exfiltration", "Seepage from soil to surface"), ("recharge", "Recharge of the groundwater, net"))]

def print_cycle(c, unit="mm"):
    for w, t in (("in", "Into the model"), ("out", "Out of the model"), ("store", "Kept in the model"), ("inside", "Passed on inside the model")):
        print(t); [print(f"  {n:42s}{q:10.1f} {unit}") for n, q, k in cycle_rows(c) if k == w]

def plot_cycle(c, ax=None, unit="mm", title="The water of the watershed"):
    """Bars of every part of the hydrologic cycle."""
    import matplotlib.pyplot as plt
    R = cycle_rows(c); ax = ax or plt.subplots(figsize=(8, 5.2), constrained_layout=True)[1]; col = dict(zip(("in", "out", "store", "inside"), ("#1b6ca8", "#d1495b", "#2e8b57", "#9a9a9a"))); y, ticks, last = 0., [], None
    for n, q, k in R:
        y += 1.6 if last not in (None, k) else 1; last = k; ticks.append(y); ax.barh(y, q, color=col[k], height=.75)
        ax.annotate(f"{q:.1f}", (max(q, 0), y), (4, 0), textcoords="offset points", va="center", fontsize=8)
    ax.set_yticks(ticks, [r[0] for r in R]); ax.invert_yaxis(); ax.axvline(0, color="0.3", lw=.8); ax.set(xlabel=unit, title=title); ax.margins(x=.12); ax.grid(False); [ax.spines[s].set_visible(False) for s in ("top", "right")]
    ax.legend([plt.Rectangle((0, 0), 1, 1, color=col[k]) for k in col], ["in", "out", "gain in storage", "inside the model"], frameon=False, fontsize=8, loc="upper center", bbox_to_anchor=(.4, -.09), ncols=4); return ax

def daily(t, q, dt, since=0.):
    """Mean of a rate for each whole time unit (day) after a time: (end of the day, rate)."""
    t, q, dt = (np.asarray(a, float) for a in (t, q, dt)); e = np.arange(np.floor(since + 1e-9), t[-1] + 1e-6); v = np.interp(e, np.r_[t[0] - dt[0], t], np.r_[0, np.cumsum(q * dt)]); return e[1:], np.diff(v)
