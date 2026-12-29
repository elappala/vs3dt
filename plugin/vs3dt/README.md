# VS3DT for QGIS

Builds and runs a model of a watershed from a point on a map: water in the soil and the groundwater, water that runs over the land and in streams, evaporation, transpiration, snow, and water quality: dissolved oxygen, nitrate, chloride and BOD.

VS3DT is a three-dimensional development of the USGS programs VS2D and VS2DT. It is not a USGS release.

## Start

1. Click the watershed button in the toolbar, or choose **Plugins > VS3DT > Guided setup of a watershed model**.
2. The first time, choose the folder for the program and your models. `VS3DT` in your home folder is offered.
3. If the program is not there yet, the plugin compiles it. That needs the free compiler gfortran (macOS: `brew install gcc`).
4. Click an outlet on a stream in the United States and follow the windows: elevation, soils, geology, weather, vegetation, water quality (optional), model, calibration and uncertainty, and at last scenarios of weather and land.

The setup is saved after every step. To go on after a restart, choose the model in the first window and press **Continue**: steps whose data are loaded are skipped.

**Stop** in a window gives up a download or a run that takes too long. The choices made before stay.

The data come from public services, so you need the internet for the setup. Outside the United States, use the notebook `VS3DT_QGIS_Workflow.ipynb` with your own DEM.

## Gauges, culverts, water use and calibration

Tick boxes in the window "Model and run" add culverts where roads cross streams, irrigation, wastewater and discharges from the reports of the state, the USGS and the EPA, and a comparison with the USGS stream gauges in the watershed. The tables in `runs/<name>/data` show the source of every number, and which ones are estimates. The last window calibrates a finished model to the gauge, and shows how uncertain the result is because of the soils and rocks. Use a coarse grid for it.

## Shape of the streams

Streams are trapezoids. The window "Model and run" offers three sources for their width, side slope and depth:

- **USGS stations in the watershed.** The shape comes from the widths and areas of the discharge measurements made there.
- **Your own table** of surveyed or reported sections: a CSV file in metres. One row per section with `name, x, y, bottom_width_m, side_slope, depth_m` (`top_width_m` may stand in place of the bed width, and `lon, lat` in place of `x, y`), or one row per surveyed point with `section, x, y, offset_m, elev_m`.
- **The drained area**, for all other streams. These are estimates.

A known section counts along its own stream while the drained area is between half and twice that at the section. `runs/<name>/data/channels/sections.csv` holds the sections. You can edit it. Models made before version 1.6 keep their rectangular streams until you choose trapezoids.

## Water quality and land management

The window "Water quality" is optional. It adds dissolved oxygen, nitrate, chloride and BOD in the soil, the groundwater and the streams, and reads samples from the Water Quality Portal or your own CSV. Its loads and rates are starting values: the calibration window can fit them to the samples. Fit the streamflow first.

The window "Weather and land scenarios" works on a model that is built and calibrated. Choose kinds of land cover, draw fields or use a polygon layer, give them irrigation, fertilizer and harvests, and run them as a scenario. The irrigation can be computed from crop demand, or be your own amounts by day, month or year, in mm or inches. The table and the figure in `runs/<name>/scenarios` compare the scenarios with the model as it is.

## Weather and land scenarios

The last window works on a finished model. Its page "Weather" keeps the weather of the run, changes its rain, demand and temperature for the year or by month, or takes a wet year from at least 30 years of record, day by day or with each month near steady state. **Show this weather** draws it before you run. A wet year gives the depth and the elevation of the water table for each month, as tables, a figure and maps in `runs/<name>/scenarios/<scenario>`.

Its page "Land" gives areas a crop, irrigation, fertilizer and harvests. The crops come from `plants.plt` of SWAT+ (github.com/swat-model/swatplus), unchanged, under the GNU Lesser General Public License 2.1. Their dates are general assumptions: put in your own.

Cover crops, tillage, changes of land cover, wastewater and biosolids are in the notebook only: Plugins > VS3DT > Open the notebook folder, section 14.

## Time-enabled layers

The names of the streams come from the USGS. After the watershed is built, the window "Elevation and watershed" can add adjacent watersheds, each with its own outlet and hydrograph.

The buttons "3D view" and "Globe view" of the window "Open a finished run" show the maps on the land surface.

To see a complete run again, choose Plugins > VS3DT > Open a finished run. The same window saves and plots hydrographs at the outlet and at points that you add, and runs the uncertainty analysis of a calibrated run with a USGS gauge. After a run, the group "VS3DT (name), through time" holds rain, moisture, water table, streamflow and more. Open the Temporal Controller (View > Panels), which shows the dates, and press play. The dates are also written on the map above the watershed.

## Your files

Models are in `runs/` in the VS3DT folder. Updating or removing the plugin does not change them.

## License

GNU General Public License, version 2 or later. See `LICENSE`.
