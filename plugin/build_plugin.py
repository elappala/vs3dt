#!/usr/bin/env python3
"""Make the ZIP files of the QGIS plugin.

  python3 plugin/build_plugin.py            dist/vs3dt-<version>-mac.zip     with the program for Apple silicon and the manual, for "Install from ZIP"
                                            dist/vs3dt-<version>-source.zip  without compiled programs, as the QGIS plugin repository asks
  python3 plugin/build_plugin.py --public   also checks what the repository asks for: links and e-mail in plugin/settings.json
"""
import json, os, re, shutil, subprocess, sys, tempfile, zipfile
from pathlib import Path
P = Path(__file__).resolve().parent; ROOT = P.parent; DIST = P / "dist"; SRC = P / "vs3dt"
VERSION = "1.9"                                                   # of the plugin. The Fortran program keeps its own number in src/vs3dt_data.f90, which is 1.7 now
MACOS = "13.0"                                                    # oldest macOS that the packaged program is built for
PATCH = "0"                                                       # goes up with each change of the plugin alone
S = json.loads((P / "settings.json").read_text())
ABOUT = """Builds a model of a watershed from a point on a map. Floating windows offer the sources of elevation, soils, geology, weather and vegetation in the United States, and VS3DT works out the water in the soil and the groundwater, overland and stream flow, evaporation, transpiration, snow and water quality (dissolved oxygen, nitrate, chloride and BOD). A calibrated model can test irrigation, fertilizer and harvests on chosen areas. Results come back as maps, including time-enabled layers for the Temporal Controller.
    VS3DT is a Fortran program that this plugin compiles on your computer at the first start. It needs the free compiler gfortran (macOS: brew install gcc. Linux: package gfortran. Windows: MSYS2). Tested on macOS with Apple silicon only.
    The setup reads public data over the internet: USGS, USDA, NOAA, PRISM, gridMET, Daymet, POLARIS, SoilGrids, Macrostrat, LANDFIRE, the Census Bureau, the EPA and the water agencies of some states. VS3DT is a development of the USGS programs VS2D and VS2DT, and not a USGS release."""

def metadata():
    L = ["[general]", "name=VS3DT", "qgisMinimumVersion=3.38", "qgisMaximumVersion=4.99", "description=Watershed models of soil water, groundwater, streams and water quality in three dimensions, from a point on a map. Requires gfortran.", f"about={ABOUT}", f"version={VERSION}.{PATCH}", f"author={S['author']}", f"email={S['email']}", f"homepage={S['homepage']}", f"repository={S['repository']}", f"tracker={S['tracker']}",
         "tags=hydrology,groundwater,watershed,soil,runoff,richards,vs2dt,solute transport,raster,temporal", "category=Plugins", "icon=icon.png", "hasProcessingProvider=no", "experimental=True", "deprecated=False", "license=GPL-2.0-or-later", "changelog=1.9.0 The oxygen demand of the stream bed can differ from reach to reach: a file of places in the notebook, sod_file, or the input item sod_factor_file.\n    1.8.1 On a Mac with an old Intel library in /usr/local/lib, the version with several processes compiled but did not start. It now finds the right library, or the version with threads is used.\n    1.8.0 The last window of the guided setup, now Weather and land scenarios, offers other weather (changed rain, demand and temperature, or a wet year from the record, by day or as months near steady state) and the crops of the SWAT+ plant database. Its scenarios use one process for each fast core.\n    1.7.0 New in the notebook (not yet in the windows of the guided setup): weather scenarios, with changed rain, demand and temperature or a wet year from at least 30 years of record, by day or as steady months with maps of the water table; land management with crops from the SWAT+ plant database, cover crops, tillage, changes of land cover, wastewater and biosolids. Runs from the notebook use one process for each fast core.\n    1.6.1 The manual has a new section on what trapezoidal streams change in a calibration, with the Little Pee Dee River as the example. 1.6.0 Corrected: the source could not be compiled with version 1.5.0. Streams are trapezoids, with friction on the banks and a bank height for each column. Their sizes come from discharge measurements of the USGS in the watershed, from your own table of surveyed or reported sections, and elsewhere from the drained area. The program for the Mac now also starts on older versions of macOS.\n    1.5.0 Water quality: dissolved oxygen, nitrate, chloride and BOD in the soil, the groundwater and the streams, with samples from the Water Quality Portal. Calibration to water quality samples, alone or with streamflow. Land management after calibration: irrigation, fertilizer and harvests on chosen areas, as scenarios beside the model. Corrected: on coarse grids some irrigation was left out, and wastewater on land could stop a model with square cells.\n    1.4.4 Names of the streams from the USGS on the maps. Adjacent watersheds in one model, each with its own outlet and hydrograph. The land surface as terrain, with 3D and globe views of the maps.\n    1.4.3 Finished runs can be opened, with maps, hydrographs at chosen points and uncertainty. The Temporal Controller shows the dates.\n    1.4.0 Comparison with USGS stream gauges, calibration and uncertainty. Culverts under roads. Irrigation, land-applied wastewater and permitted discharges.\n    1.3.2 Saved models can be continued, and data that are loaded are not read again. Large watersheds are prepared faster. The windows show the day of the run. The faster version with MPI is compiled by itself where MPI is installed.\n    1.3.1 Stop buttons for downloads and runs, with the time and progress. Restrictive layers are read much faster.\n    1.3.0 First version as a QGIS plugin"]
    return "\n".join(L) + "\n"

def standalone(to):
    """The program with threads, with the Fortran libraries inside, so that it runs without Homebrew.

    It is built for M1 and later, and for macOS 13 and later. Where it does not start, the plugin compiles the source instead."""
    env = dict(os.environ, MACOSX_DEPLOYMENT_TARGET=MACOS, SDKROOT=subprocess.run(["xcrun", "--show-sdk-path"], capture_output=True, text=True).stdout.strip()); fc = "/opt/homebrew/bin/gfortran"; src = [str(ROOT / "src" / n) for n in re.search(r"^SRC\s*:= (.*)$", (ROOT / "Makefile").read_text(), re.M).group(1).split()]
    with tempfile.TemporaryDirectory() as t:
        for n in ("libgfortran.a", "libgomp.a", "libquadmath.a"): os.symlink(subprocess.run([fc, f"-print-file-name={n}"], capture_output=True, text=True).stdout.strip(), f"{t}/{n}")
        subprocess.run([fc, "-O3", "-mcpu=apple-m1", f"-mmacosx-version-min={MACOS}", "-fopenmp", "-ffree-line-length-none", "-std=f2018", "-DNO_MPI", "-static-libgfortran", "-static-libgcc", f"-L{t}", f"-J{t}", "-o", str(to), *src], check=True, env=env)
    libs = [l.split()[0] for l in subprocess.run(["otool", "-L", str(to)], capture_output=True, text=True).stdout.splitlines()[1:]]; assert all(l.startswith("/usr/lib/") for l in libs), libs

def payload(d, full):
    (d / "tools").mkdir(parents=True); (d / "src").mkdir(); (d / "doc").mkdir()
    for f in ("vs3dt_stop.py", "vs3dt_slicer.py", "vs3dt_contour.py", "vs3dt_advice.py", "vs3dt_windows.py", "vs3dt_tools.py", "vs3dt_voronoi.py", "vs3dt_watershed.py", "vs3dt_sources.py", "vs3dt_wizard.py", "vs3dt_start.py", "vs3dt_water_use.py", "vs3dt_calibrate.py", "vs3dt_layers.py", "vs3dt_show.py", "vs3dt_hydro.py", "vs3dt_names.py", "vs3dt_globe.py", "vs3dt_quality.py", "vs3dt_manage.py", "vs3dt_channels.py", "vs3dt_scenario.py", "vs3dt_crops.py", "vs3dt_laptop.py"): shutil.copyfile(ROOT / "tools" / f, d / "tools" / f)
    shutil.copytree(ROOT / "tools/water_use", d / "tools/water_use"); shutil.copytree(ROOT / "tools/plants", d / "tools/plants", ignore=shutil.ignore_patterns(".*"))
    for f in (ROOT / "src").glob("*.[fF]90"): shutil.copyfile(f, d / "src" / f.name)
    shutil.copyfile(ROOT / "Makefile", d / "Makefile"); subprocess.run([sys.executable, "-W", "ignore", str(ROOT / "tools/make_notebook.py"), str(d / "VS3DT_QGIS_Workflow.ipynb"), "--plugin"], check=True)
    if full: (d / "bin").mkdir(); standalone(d / "bin/vs3dt_serial"); shutil.copyfile(ROOT / "doc/VS3DT_Users_Manual.pdf", d / "doc/VS3DT_Users_Manual.pdf")
    else: (d / "doc").rmdir()

def make(kind):
    with tempfile.TemporaryDirectory() as t:
        d = Path(t) / "vs3dt"; shutil.copytree(SRC, d, ignore=shutil.ignore_patterns("__pycache__", ".*", "program")); (d / "metadata.txt").write_text(metadata(), encoding="utf-8"); payload(d / "program", kind == "mac"); DIST.mkdir(exist_ok=True); z = DIST / f"vs3dt-{VERSION}.{PATCH}-{kind}.zip"; z.unlink(missing_ok=True)
        with zipfile.ZipFile(z, "w", zipfile.ZIP_DEFLATED, compresslevel=9) as o: [o.write(f, f.relative_to(t)) for f in sorted(d.rglob("*")) if f.is_file()]
    return z

def check(z, public):
    bad = []; n = zipfile.ZipFile(z).namelist(); own = zipfile.ZipFile(z)
    if z.stat().st_size > 25e6: bad.append("larger than 25 MB")
    if any(p.startswith((".", "__")) and p != "__init__.py" for f in n for p in f.split("/")): bad.append("hidden or cache files")
    for f in ("metadata.txt", "__init__.py", "LICENSE", "README.md", "icon.png"):
        if f"vs3dt/{f}" not in n: bad.append(f"{f} is missing")
    made = re.search(r"^SRC\s*:= (.*)$", (ROOT / "Makefile").read_text(), re.M).group(1).split(); own_list = eval(re.search(r"^SOURCES = (.*?\n\])", own.read("vs3dt/plugin.py").decode(), re.M | re.S).group(1))
    if own_list != made: bad.append("SOURCES in plugin.py is not the list of the Makefile")
    if any(f"vs3dt/program/src/{f}" not in n for f in made): bad.append("a source file is missing")
    if public:
        if any(own.read(f)[:4] in (b"\xcf\xfa\xed\xfe", b"\x7fELF", b"MZ\x90\x00") for f in n): bad.append("holds a compiled program")
        bad += [f"'{k}' in plugin/settings.json is empty" for k in ("email", "homepage", "repository", "tracker") if not S[k]]
    return bad

if __name__ == "__main__":
    fail = False
    for kind in ("mac", "source"):
        z = make(kind); bad = check(z, "--public" in sys.argv and kind == "source"); fail |= bool(bad); print(f"{z.relative_to(ROOT)}  {z.stat().st_size / 1e6:.1f} MB  " + ("; ".join(bad) or "OK"))
    sys.exit(int(fail))
