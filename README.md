[README.md](https://github.com/user-attachments/files/36942924/README.md)
# VS3DT

Variably saturated flow, overland and stream flow, and solute transport, with dissolved oxygen, nitrate, chloride and BOD, in one, two and three dimensions, on rectangular or Voronoi grids with layers that follow the land surface. Developed from the USGS programs VS2D and VS2DT. It is not a USGS release.

| Folder or file | Contents |
|---|---|
| `doc/VS3DT_Users_Manual.pdf` | Users manual: theory, input, output, tests, comparisons |
| `doc/watershed_3d.py` | Draws a 3-D picture of a Voronoi watershed model with soil saturation and streamflow, like the one on the first page of the manual |
| `VS3DT_Start.command` | Opens QGIS on a map of the United States. Click an outlet, choose the data sources in floating windows, and run a model |
| `VS3DT_QGIS_Workflow.ipynb` | Builds, runs and shows a model from QGIS or Jupyter. A DEM and an outlet point are enough |
| `src/`, `Makefile` | Fortran 2018 source. `make` compiles it |
| `bin/` | The compiled program. `make` creates it |
| `tools/vs3dt_tools.py` | Python functions: input, POLARIS soils, results, maps, slices, 3-D views |
| `tools/vs3dt_voronoi.py` | Makes, writes and reads Voronoi grids |
| `tools/vs3dt_watershed.py` | Watershed and streams from a DEM and an outlet |
| `tools/vs3dt_sources.py` | Elevation, soils, geology, weather, vegetation, road culverts and stream gauges from public services |
| `tools/vs3dt_water_use.py`, `tools/water_use/` | Irrigation, wastewater on land and discharges, from the reports of the state, the USGS and the EPA |
| `tools/vs3dt_channels.py` | Streams as trapezoids: sections from USGS discharge measurements, from your own table, and from the drained area |
| `tools/vs3dt_names.py`, `vs3dt_globe.py` | Official names of the streams; 3D and globe views in QGIS |
| `tools/vs3dt_quality.py` | Dissolved oxygen, nitrate, chloride and BOD: loads of the land, samples, comparison |
| `tools/vs3dt_manage.py` | Land management after calibration: irrigation, fertilizer and harvests on chosen areas, as scenarios |
| `tools/vs3dt_scenario.py` | Scenarios of weather (changed, or a wet year of the record) and more land management: crops, cover crops, tillage, changes of land cover, wastewater and biosolids |
| `tools/vs3dt_crops.py`, `tools/plants/` | The pick list of crops, from the plant database of SWAT+ (LGPL 2.1) |
| `tools/vs3dt_laptop.py` | Compiles the MPI version in `bin/mpi` and uses one process for each fast core |
| `tools/vs3dt_calibrate.py` | Calibration to USGS stream gauges and to water quality samples, and uncertainty from POLARIS and the rock types |
| `tools/vs3dt_advice.py` | Which new measurements would improve the calibration most: where, what and by which test |
| `tools/vs3dt_slicer.py`, `vs3dt_contour.py` | Cross sections that you move with the mouse; contour lines on input and output maps |
| `tools/vs3dt_steps.py` | The steps of the guided setup without windows: what the ArcGIS Pro tools run |
| `tools/vs3dt_windows.py`, `src/windows/` | VS3DT with Microsoft MPI on Windows |
| `tools/vs3dt_wizard.py`, `vs3dt_start.py` | The floating windows of the guided setup |
| `tools/vs3dt_stop.py` | The Stop button: ends downloads and runs |
| `data_cache/` | Created when needed: large source files that serve more than one model. It may be deleted |
| `tests/` | Twenty-seven test problems. `python3 tests/run_tests.py` runs them in about two minutes |
| `comparison/` | Results of a coastal plain watershed in VS3DT, ParFlow and MODFLOW 6 Richards, and on a Voronoi grid in VS3DT and MODFLOW 6. The site data are not included. `overland.py`: runoff in VS3DT and ParFlow |
| `examples/` | Two watershed models ready to run: the Platte River in Nebraska and the Little Washita in Oklahoma |
| `plugin/` | Source of the QGIS plugin. `python3 plugin/build_plugin.py` makes the ZIP files |
| `arcgis/` | Source of the ArcGIS Pro toolbox and its notebook. `python3 arcgis/build_toolbox.py` makes the ZIP file. It needs two things that are not kept here: the Windows programs in `arcgis/windows_bin`, and the shapely wheels for Windows from pypi.org in `arcgis/wheels` |
| `runs/` | Created when needed: models made by the notebook and the guided setup |

## Add the plugin to QGIS

1. In QGIS (3.38 or later, or QGIS 4) choose **Plugins > Manage and Install Plugins > Install from ZIP**.
2. Choose the ZIP file, from the Releases page of this repository, and click **Install Plugin**. QGIS shows a warning that it shows for every ZIP file.
   - `vs3dt-1.9.0-mac.zip` for a Mac with Apple silicon: the program is inside.
   - `vs3dt-1.9.0-source.zip` for any other computer: the program is compiled there at the first start.
3. Click the watershed button in the toolbar. The first time, choose where the program and your models are kept.

**The compiler.** Where gfortran and Open MPI are installed, the plugin also compiles the MPI version, which is several times faster on large models. The source package needs gfortran on the computer that runs QGIS, once:

| Computer | Install |
|---|---|
| Mac | `brew install gcc` (Homebrew: https://brew.sh) |
| Linux | `sudo apt install gfortran`, or `sudo dnf install gcc-gfortran` |
| Windows | MSYS2 (https://www.msys2.org), then `pacman -S mingw-w64-ucrt-x86_64-gcc-fortran`, and add `C:\msys64\ucrt64\bin` to PATH |

Then choose **Plugins > VS3DT > Compile the VS3DT program**. The plugin has not been tested on Linux or Windows.

## Add the toolbox to ArcGIS Pro

You need ArcGIS Pro 3.x on Windows. VS3DT's own Python code finds the watershed and the streams and draws the contour lines. Spatial Analyst and 3D Analyst are not needed, also not for the 3D scene. Administrator rights and a compiler are not needed either: the program is in the ZIP file, and so is the Python package shapely, which ArcGIS Pro 3.8 lacks.

1. Unzip `vs3dt-arcgis-1.9.0.zip`, from the Releases page, to a folder that stays, such as `Documents`. Keep the files of the folder `VS3DT_ArcGIS` together.
2. In ArcGIS Pro, open a project with a map. In the Catalog pane (**View > Catalog Pane**), right-click **Toolboxes**, choose **Add Toolbox**, and choose `VS3DT.pyt` in that folder.
3. In the toolbox, open **4 Program** and run **Install or update VS3DT**. It makes the folder for the program and your models, and tests the program.
4. Start with **1. Watershed outlet** under **1 Guided setup**, and follow the numbers.

To use several processes, install the free Microsoft MPI (`msmpisetup.exe` from microsoft.com). Without it, VS3DT uses threads. More is in [`arcgis/vs3dt/README.md`](arcgis/vs3dt/README.md) and in the manual.

## Without the plugin

**Compile:** `brew install gcc open-mpi`, then `make` in this folder.

**Run:** `mpirun -np 4 bin/vs3dt model.inp`

**Try an example:** `python3 examples/run_example.py little_washita/storm` takes a few seconds. See [`examples/`](examples/).

The comparison with VS2DT 3.3 in the tests runs only when the environment variable `VS2DT` holds the path of that program.

## Status, license and feedback

Author: Eric Lappala, Eagle Resources, P.A. Claude, an AI model made by Anthropic, was used to develop and test VS3DT and to prepare the users manual.

VS3DT is new. It is not a USGS release and has had no independent review. The QGIS plugin has been tested only on Macs with Apple silicon, and the ArcGIS Pro toolbox with ArcGIS Pro 3.8.1 in Windows 11 on a virtual machine. The manual lists its test problems and limits.

License: GPL-2.0-or-later, see `LICENSE`. `tools/plants/swatplus_plants.plt` comes from [SWAT+](https://github.com/swat-model/swatplus) under LGPL 2.1. The Little Washita example comes from the [ParFlow short course](https://github.com/hydroframe/parflow_python_shortcourse) under GPL-3.0. The Platte River example comes from public USGS data. The ArcGIS package also holds [shapely](https://github.com/shapely/shapely) (BSD-3-Clause) with GEOS (LGPL 2.1), and the OpenMP library of the Intel compiler. Their licenses are in the package.

Please report problems and suggestions under **Issues**.
