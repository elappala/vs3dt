#!/usr/bin/env python3
"""Make the ZIP file of the ArcGIS Pro toolbox: python3 arcgis/build_toolbox.py  ->  arcgis/dist/vs3dt-arcgis-<version>.zip

The programs for Windows (bin/vs3dt.exe with MPI, bin/vs3dt_serial.exe with threads) are taken from arcgis/windows_bin. Make them on Windows with
python tools/vs3dt_windows.py compile public. Without them the tool "Install or update VS3DT" can compile the source."""
import hashlib, importlib.util, json, re, shutil, subprocess, sys, tempfile, zipfile
from pathlib import Path
A = Path(__file__).resolve().parent; ROOT = A.parent; DIST = A / "dist"; PATCH = "0"
spec = importlib.util.spec_from_file_location("build_plugin", ROOT / "plugin/build_plugin.py"); bp = importlib.util.module_from_spec(spec); spec.loader.exec_module(bp); VERSION = f"{bp.VERSION}.{PATCH}"

def make():
    with tempfile.TemporaryDirectory() as t:
        d = Path(t) / "VS3DT_ArcGIS"; shutil.copytree(A / "vs3dt", d, ignore=shutil.ignore_patterns("__pycache__", ".*", "program", "*.pyt.xml")); p = d / "program"; bp.payload(p, False)            # the same program files as the QGIS plugin
        for f in ("vs3dt_steps.py", "vs3dt_windows.py", "vs3dt_slicer.py", "arcgis_choices.json"): shutil.copyfile(ROOT / "tools" / f, p / "tools" / f)
        shutil.copyfile(A / "vs3dt/vs3dt_pro.py", p / "tools/vs3dt_pro.py"); shutil.copyfile(ROOT / "tools/arcgis_choices.json", d / "arcgis_choices.json"); shutil.copytree(ROOT / "src/windows", p / "src/windows"); (p / "doc").mkdir(exist_ok=True)
        for f in ("VS3DT_Users_Manual.pdf", "check_run.inp"): shutil.copyfile(ROOT / "doc" / f, p / "doc" / f)
        subprocess.run([sys.executable, str(A / "make_arcgis_notebook.py"), str(p / "VS3DT_QGIS_Workflow.ipynb"), str(p / "VS3DT_ArcGIS_Workflow.ipynb")], check=True); shutil.copyfile(ROOT / "LICENSE", d / "LICENSE")
        for f in sorted((A / "wheels").glob("shapely-*-win_amd64.whl")):          # from pypi.org; ArcGIS Pro 3.8 has no shapely
            with zipfile.ZipFile(f) as q: q.extractall(d / "packages" / ("py" + re.search(r"-cp(\d+)-win", f.name)[1]), [m for m in q.namelist() if "/tests/" not in m])
        if (A / "windows_bin").is_dir():
            note = json.loads((A / "windows_bin/made.json").read_text()); assert note["source"] == digest(), "the Windows programs are older than the source: compile them again"
            (p / "bin").mkdir(); [shutil.copyfile(f, p / "bin" / f.name) for f in (A / "windows_bin").iterdir() if f.suffix in (".exe", ".dll")]
        DIST.mkdir(exist_ok=True); z = DIST / f"vs3dt-arcgis-{VERSION}.zip"
        with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as o: [o.write(f, f.relative_to(t).as_posix()) for f in sorted(d.rglob("*")) if f.is_file()]
    return z
def digest(): return hashlib.sha256(b"".join(f.read_bytes() for f in sorted([*(ROOT / "src").glob("*.[fF]90"), *(ROOT / "src/windows").glob("*")]))).hexdigest()
def check(z):
    import ast, json                                               # the lists of the panes must hold everything that the step "choices" makes now
    c = next(q for q in ast.parse((ROOT / "tools/vs3dt_steps.py").read_text(encoding="utf-8")).body if isinstance(q, ast.FunctionDef) and q.name == "choices"); want = {k.arg for q in ast.walk(c) if isinstance(q, ast.Assign) and getattr(q.targets[0], "id", "") == "o" for k in q.value.keywords}
    old = want - set(json.loads((ROOT / "tools/arcgis_choices.json").read_text(encoding="utf-8")))
    if old or not want: sys.exit(f"tools/arcgis_choices.json is out of date ({', '.join(sorted(old))}). Run the step 'choices' of tools/vs3dt_steps.py, and build again.")
    n = zipfile.ZipFile(z).namelist(); need = ["VS3DT.pyt", "vs3dt_pro.py", "check_program.py", "README.md", "LICENSE", "arcgis_choices.json", "templates/point.shp", "program/VS3DT_ArcGIS_Workflow.ipynb", "program/tools/vs3dt_steps.py", "program/tools/vs3dt_pro.py", "program/src/windows/mpi_f08.f90", "program/doc/check_run.inp"]; bad = [f"{f} is missing" for f in need if f"VS3DT_ArcGIS/{f}" not in n]
    bad += [] if any("/packages/py" in f for f in n) else ["no shapely: the toolbox does not work in ArcGIS Pro 3.8"]
    bad += ["no Windows programs: users have to compile"] if "VS3DT_ArcGIS/program/bin/vs3dt.exe" not in n else []; return bad
if __name__ == "__main__":
    if "--digest" in sys.argv: print(digest()); sys.exit()
    z = make(); bad = check(z); print(f"{z.relative_to(ROOT)}  {z.stat().st_size / 1e6:.1f} MB  " + ("; ".join(bad) or "OK")); sys.exit(int(bool(bad)))
