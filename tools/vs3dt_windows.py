"""VS3DT on Windows: the version with several processes (MPI), the version with threads, and the compiler.

Microsoft MPI is free, and installs mpiexec and msmpi.dll. Its Fortran interface is an old one, so src/windows/mpi_f08.f90 connects VS3DT to its C interface,
and src/windows/msmpi.def names the functions. The Microsoft MPI SDK is not needed. Without Microsoft MPI the version with threads runs.

  python vs3dt_windows.py check      what is there, and a short run of each version
  python vs3dt_windows.py compile    compile both versions with gfortran (MinGW-w64, from MSYS2 or WinLibs)"""
import os, re, shutil, subprocess, sys, tempfile, time
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent; BIN = ROOT / "bin"; WIN = os.name == "nt"
HIDE = dict(creationflags=0x08000000) if WIN else {}

def mpiexec():
    """mpiexec of Microsoft MPI, or None. Other programs bring an mpiexec of their own (Intel, Anaconda), which can't start this version."""
    c = [os.environ.get("MSMPI_BIN"), *(os.path.join(os.environ[k], "Microsoft MPI", "Bin") for k in ("ProgramFiles", "ProgramW6432") if os.environ.get(k))]
    return next((str(Path(d) / "mpiexec.exe") for d in c if d and (Path(d) / "mpiexec.exe").exists()), None)
def cores():
    """Physical cores. The logical ones of hyper-threading do not make VS3DT faster."""
    try: import ctypes; k = ctypes.windll.kernel32; n = ctypes.c_ulong(0); k.GetLogicalProcessorInformationEx(0, None, ctypes.byref(n)); b = ctypes.create_string_buffer(n.value); assert k.GetLogicalProcessorInformationEx(0, b, ctypes.byref(n))
    except (AttributeError, AssertionError, OSError, ImportError): return max(1, (os.cpu_count() or 2) // 2)
    p = m = 0                                                   # one record for each core: relation, size, ...
    while p < n.value: m += 1; p += int.from_bytes(b.raw[p + 4:p + 8], "little")
    return max(1, m)
def end(p):
    """End a run with all its processes. Ending mpiexec alone could leave some."""
    subprocess.run(["taskkill", "/PID", str(p.pid), "/T", "/F"], capture_output=True, **HIDE)
def compiler():
    c = [shutil.which("gfortran"), *(rf"{d}\bin\gfortran.exe" for d in (r"C:\msys64\ucrt64", r"C:\msys64\mingw64", r"C:\mingw64", r"C:\winlibs\mingw64", r"C:\MinGW", r"C:\TDM-GCC-64", r"C:\Strawberry\c"))]
    for f in c:
        if f and Path(f).exists():
            r = subprocess.run([f, "-dumpmachine"], capture_output=True, text=True, **HIDE)
            if r.stdout.startswith(("x86_64", "aarch64")): return f             # a 32-bit compiler does not do
    return None
def sources(): return re.search(r"^SRC\s*:= (.*)$", (ROOT / "Makefile").read_text(encoding="utf-8"), re.M).group(1).split()
def compile_all(log=print, fc=None, march="native"):
    """Both versions, with the Fortran libraries inside, so that they need no other file."""
    fc = fc or compiler()
    if fc is None: raise RuntimeError("The Fortran compiler gfortran (64 bit) was not found. Install MSYS2 from www.msys2.org, and in its UCRT64 window: pacman -S mingw-w64-ucrt-x86_64-gcc-fortran")
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}; env["PATH"] = os.pathsep.join([str(Path(fc).parent), env.get("PATH", "")]); BIN.mkdir(exist_ok=True); src = [str(ROOT / "src" / n) for n in sources()]; w = ROOT / "src/windows"
    with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as t:
        def call(c):
            r = subprocess.run([str(x) for x in c], cwd=t, capture_output=True, text=True, env=env, **HIDE)
            if r.returncode: raise RuntimeError(r.stderr[-1500:] or f"{c[0]} ended with code {r.returncode}")
        opts = ["-O3", f"-march={march}", "-fopenmp", "-ffree-line-length-none", "-std=f2018", "-static"]; name = Path(fc).name; tool = Path(fc).with_name(name.replace("gfortran", "dlltool"))
        call([tool if tool.exists() else "dlltool", "-d", w / "msmpi.def", "-l", Path(t) / "libmsmpi.a"])
        for out, a, z in (("vs3dt_serial.exe", ["-DNO_MPI", *src], []), ("vs3dt.exe", [w / "mpi_f08.f90", *src], [f"-L{t}", "-lmsmpi"])):
            m = Path(t) / Path(out).stem; m.mkdir(); new = BIN / f"new_{out}"; call([fc, *opts, f"-J{m}", "-o", new, *a, *z]); os.replace(new, BIN / out); log(f"bin\\{out} is ready")
def check(log=print):
    """A short run of each version, which must give the same water balance. True when VS3DT can be used."""
    ex = ROOT / "doc/check_run.inp"; n = cores(); m = mpiexec(); ok = {}; log(f"{n} cores. " + (f"Microsoft MPI: {m}" if m else "Microsoft MPI is not installed: runs use threads. The version with MPI is faster on large models. It is free: search for 'Microsoft MPI' at microsoft.com, and install msmpisetup.exe."))
    for name, exe, before in (("threads", BIN / "vs3dt_serial.exe", []), ("MPI", BIN / "vs3dt.exe", [m, "-n", str(min(n, 4))])):
        if name == "MPI" and m is None: continue
        if not exe.exists(): log(f"bin\\{exe.name} is missing"); continue
        with tempfile.TemporaryDirectory(ignore_cleanup_errors=True) as t:
            shutil.copyfile(ex, Path(t) / "check_run.inp"); s = time.time()
            try: r = subprocess.run([*before, str(exe), "check_run.inp"], cwd=t, capture_output=True, text=True, timeout=300, env=dict(os.environ, OMP_NUM_THREADS="1" if before else str(min(n, 4))), **HIDE); text = r.stdout + r.stderr
            except (OSError, subprocess.SubprocessError) as e: r = None; text = str(e)
            good = r is not None and r.returncode == 0 and "NORMAL END" in text; b = Path(t) / "check_run_balance.csv"; ok[name] = b.read_text().split("\n")[-2] if good and b.exists() else None
            log(f"The version with {name} works: test run of {time.time() - s:.1f} s" if ok[name] else f"The version with {name} does not work here: {text.strip()[-300:]}")
    good = [k for k, v in ok.items() if v]
    if len(good) == 2:
        import math
        a, b = ([float(x) for x in ok[k].split(",")] for k in good); d = max(abs(x - y) / max(abs(x), abs(y), 1e-3) for x, y in zip(a[:-1], b[:-1]) if math.isfinite(x) and math.isfinite(y)); log(f"Largest difference between the two in the water balance: {100 * d:.2g} %")
    return bool(good)

if __name__ == "__main__":
    if "compile" in sys.argv: compile_all(march="x86-64" if "public" in sys.argv else "native")
    sys.exit(0 if check() else 1)
