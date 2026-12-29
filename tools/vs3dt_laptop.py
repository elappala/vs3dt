"""Makes the notebook use this computer well: a parallel (MPI) version of VS3DT, and one process for each fast core.

The program of the plugin, bin/vs3dt_serial, shares its work between threads. The MPI version is faster, but it needs an mpirun of the same MPI that it was
compiled with, and a computer can hold several (Anaconda brings MPICH, for example). So this version lives in a folder of its own, bin/mpi, with a note of its mpirun,
and the plugin does not see it. It is compiled again when the source changes.

    import vs3dt_tools as v, vs3dt_laptop as vp
    PROCESSES = vp.fast(v)"""
import hashlib, json, os, re, shutil, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FOLDER = ROOT / "bin/mpi"
SOURCES = ["vs3dt_par.F90"] + [f"vs3dt_{n}.f90" for n in ("data", "soil", "vor", "linsol", "input", "surf", "flow", "tran", "qual", "out", "main")]
OPTIONS = "-O3 -mcpu=native -fopenmp -ffree-line-length-none -std=f2018".split()

def _ask(*cmd, env=None):
    try: r = subprocess.run([str(c) for c in cmd], capture_output=True, text=True, timeout=30, env=env); return r.stdout.strip() if r.returncode == 0 else ""
    except (OSError, subprocess.SubprocessError): return ""

def fast_cores():
    """Number of fast (performance) cores; without that knowledge, half of the logical ones."""
    if os.name == "nt": import vs3dt_windows as w; return w.cores()
    n = _ask("/usr/sbin/sysctl", "-n", "hw.perflevel0.physicalcpu"); return int(n) if n.isdigit() else max(1, (os.cpu_count() or 2) // 2)

def _environment(mpi):
    """Without the libraries of QGIS, and with the compiler of Homebrew."""
    e = {k: q for k, q in os.environ.items() if not k.startswith(("DYLD_", "PYTHON", "OMPI_", "PMIX_"))}
    e["PATH"] = os.pathsep.join([str(mpi), "/opt/homebrew/bin", "/usr/local/bin", "/usr/bin", "/bin", "/usr/sbin", "/sbin"]); sdk = _ask("/usr/bin/xcrun", "--show-sdk-path")
    if sdk: e["SDKROOT"] = sdk
    return e

def _open_mpi():
    """Folders that hold both mpif90 and mpirun of Open MPI."""
    c = [Path("/opt/homebrew/bin"), Path("/usr/local/bin"), *sorted(Path.home().glob("PFTree/OMPI*/bin"), reverse=True)]; w = shutil.which("mpif90"); c += [Path(w).parent] if w else []
    return [d for d in c if os.access(d / "mpif90", os.X_OK) and os.access(d / "mpirun", os.X_OK) and "Open MPI" in _ask(d / "mpirun", "--version", env=_environment(d))]

def starts(exe, mpi):
    """Starts the program once, without a model, with the mpirun in the folder mpi. Returns "" when that works, or what went wrong.

    That it compiles is not enough. An Open MPI can look for the Fortran library in /usr/local/lib, where many Macs still have one for Intel processors.
    Then the library of the compiler is linked in the folder lib beside the program, and vs3dt_tools.run lets the program look there first."""
    exe = Path(exe); lib = exe.parent / "lib"; env = _environment(mpi); t = "it does not start"
    for _ in range(5):
        if lib.is_dir(): env["DYLD_LIBRARY_PATH"] = str(lib)
        try: r = subprocess.run([str(Path(mpi) / "mpirun"), "-np", "1", str(exe)], capture_output=True, text=True, timeout=60, env=env)
        except (OSError, subprocess.SubprocessError) as e: return str(e)
        t = r.stdout + r.stderr
        if "usage: vs3dt" in t: return ""
        m = re.search(r"Library not loaded: \S*?(lib(?:gfortran|quadmath|gomp|gcc_s)[\w.]*\.dylib)", t)
        if sys.platform != "darwin" or m is None or (lib / m[1]).exists(): break
        good = _ask(Path(mpi) / "mpif90", f"-print-file-name={m[1]}", env=env)
        if not os.path.isabs(good) or not os.path.exists(good): break
        lib.mkdir(exist_ok=True); (lib / m[1]).unlink(missing_ok=True); os.symlink(os.path.realpath(good), lib / m[1])
    return t.strip()[:600]

def _digest(): return hashlib.sha256(b"".join((ROOT / "src" / n).read_bytes() for n in SOURCES)).hexdigest()

def build(log=print):
    """Compiles bin/mpi/vs3dt if it is missing or older than the source. Returns the folder of its mpirun, or None when it can't be made."""
    note = FOLDER / "made.json"; exe = FOLDER / "vs3dt"; key = _digest()
    if note.exists() and exe.exists():
        q = json.loads(note.read_text())
        if q["source"] == key and os.access(Path(q["mpi"]) / "mpirun", os.X_OK) and not starts(exe, q["mpi"]): return Path(q["mpi"])
    for d in _open_mpi():
        log(f"Compiling the parallel version of VS3DT with {d / 'mpif90'}"); work = FOLDER / "build"; work.mkdir(parents=True, exist_ok=True); new = FOLDER / "vs3dt_new"
        r = subprocess.run([str(d / "mpif90"), *OPTIONS, f"-J{work}", "-o", str(new), *[str(ROOT / "src" / n) for n in SOURCES]], cwd=work, capture_output=True, text=True, env=_environment(d))
        why = r.stderr.strip()[-300:]
        if r.returncode == 0:
            os.replace(new, exe); why = starts(exe, d)
            if not why: note.write_text(json.dumps(dict(source=key, mpi=str(d)), indent=1)); return d
            exe.unlink(); note.unlink(missing_ok=True)
        log(f"  That did not work: {why}")
    return None

def fast(v, processes="auto", log=print):
    """Lets vs3dt_tools (v) run the parallel version where there is one, and returns the number of processes. processes = "auto" or your own number."""
    n = fast_cores() if processes == "auto" else int(processes)
    if os.name == "nt":                                                                    # the program brings both versions
        import vs3dt_windows as w
        if w.mpiexec() and (ROOT / "bin/vs3dt.exe").exists(): v.EXE = ROOT / "bin/vs3dt.exe"; log(f"Runs use {n} processes (Microsoft MPI, {fast_cores()} cores)")
        else: v.EXE = ROOT / "bin/vs3dt_serial.exe"; log(f"Runs use {n} threads" + ("" if w.mpiexec() else ": Microsoft MPI is not installed"))
        return n
    mpi = build(log)
    if mpi is not None:                                                                    # vs3dt_tools.run reads its mpirun in made.json, whatever else this computer has
        v.EXE = FOLDER / "vs3dt"; p = os.environ.get("PATH", "").split(os.pathsep)
        if p[0] != str(mpi): os.environ["PATH"] = os.pathsep.join([str(mpi), *p])
        log(f"Runs use {n} processes (MPI, {fast_cores()} fast cores)")
    else: log(f"Runs use {n} threads: no Open MPI was found that fits")
    return n
