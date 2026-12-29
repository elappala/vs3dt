# Little Washita, Oklahoma

A watershed model of 615 km2 with 1 km cells and 10 layers, 0.1 m thick at the surface and 1,000 m at the base. It uses the same soils, starting pressures and terrain slopes as the Little Washita example of the ParFlow short course.

![The model, with one corner cut away](watershed.png)

- `storm/`: 10 mm/h of rain for 6 hours, then 114 dry hours. Diffusive wave, VS3DT's normal settings.
- `weather/`: five days of hourly weather, with evapotranspiration calculated by VS3DT.
- `Little_Washita_VS3DT_ParFlow.pdf`: comparison with ParFlow 3.13.0.

## Comparison with ParFlow

![Outflow and surface water in the storm](storm_flow.png)

In the storm, the peak outflow is 70.7 m3/s in VS3DT and 50.4 m3/s in ParFlow. Total outflow is close: 9.9 and 9.6 mm. The codes use land slope differently in overland flow. With ParFlow's slope rule in a test copy of VS3DT, the total outflows differ by 2 parts per million. The PDF gives the details and the limits. Neither model was compared with measured streamflow.

## Source and license

The inputs were made from the [ParFlow short course](https://github.com/hydroframe/parflow_python_shortcourse) of HydroFrame, exercise `little_washita`. They were converted to VS3DT's format in December 2026: the land surface was fitted to the ParFlow slopes, and the weather was turned into rain and reference evapotranspiration. The short course is under GPL-3.0, and so are the model inputs in this folder. See `LICENSE_parflow_short_course`.
