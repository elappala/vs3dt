"""Runs an example and compares its streamflow with the saved result.

  python3 examples/run_example.py little_washita/storm            a few seconds
  python3 examples/run_example.py little_washita/weather          a few seconds
  python3 examples/run_example.py platte_river 1y                 under a minute
  python3 examples/run_example.py platte_river 69y                several minutes
Add a number for the MPI processes, 4 if left out. Compile the program with make first. Needs numpy."""
import os, shutil, subprocess, sys, time, zipfile
from pathlib import Path
import numpy as np
H = Path(__file__).resolve().parent; B = H.parent / "bin"
def main(a):
    if not a or a[0] in ("-h", "--help"): print(__doc__); return 0
    n = int(a.pop()) if a[-1].isdigit() else 4; d = H / a[0]; tag = a[1] if len(a) > 1 else ("1y" if a[0].startswith("platte") else ""); name = "model" + (f"_{tag}" if tag else ""); inp = d / f"{name}.inp"; exp = d / ("expected_" + (f"{tag}_" if tag else "") + "streamflow.csv")
    if not inp.exists(): print(f"{inp} was not found"); return 2
    if tag == "69y":
        with zipfile.ZipFile(d / "flux_69y.zip") as z: z.extractall(d)
    mpirun = shutil.which("mpirun"); env = dict(os.environ)
    if (B / "vs3dt").exists() and mpirun: cmd = [mpirun, "-np", str(n), str(B / "vs3dt"), inp.name]; env["OMP_NUM_THREADS"] = "1"
    elif (B / "vs3dt_serial").exists(): cmd = [str(B / "vs3dt_serial"), inp.name]; env.setdefault("OMP_NUM_THREADS", str(n))
    else: print("Compile the program first: make, or make serial"); return 2
    t = time.time(); r = subprocess.run(cmd, cwd=d, env=env, capture_output=True, text=True)
    if r.returncode or "NORMAL END" not in r.stdout: print((r.stdout + r.stderr)[-2000:]); return 1
    q, e = (np.loadtxt(f, delimiter=",", skiprows=1, ndmin=2) for f in (d / f"{name}_streamflow.csv", exp)); ok = q.shape == e.shape; x = float(np.abs(q - e)[:, 1:].max() / np.abs(e[:, 1:]).max()) if ok else np.inf
    print(f"{a[0]} {tag}: {time.time() - t:.1f} s, {len(q)} steps. Largest difference from the saved streamflow: {100 * x:.2g} percent of the peak. {'OK' if x < 1e-3 else 'DIFFERENT'}"); return int(x >= 1e-3)
if __name__ == "__main__": sys.exit(main(sys.argv[1:]))
