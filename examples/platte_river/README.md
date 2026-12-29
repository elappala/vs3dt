# Platte River, Nebraska

The Platte River valley and the aquifer around it, from about Overton to Grand Island: 130 by 85 km with 1 km cells and 22 layers, 243,100 cells in all. It is a section of the U.S. Geological Survey model of the Northern High Plains aquifer.

- `model_1y.inp`: the first year, with the fluxes in `flux/`.
- `model_69y.inp`: 1940 to 2009, in 138 seasons. The run script unpacks the fluxes from `flux_69y.zip`.
- `expected_*_streamflow.csv`: saved results, in m3/d, for the total outflow and seven gauges. Six are on the Platte from west to east, and the last is on the Loup.

## How it was made

- **From the USGS model:** the aquifer base and conductivity, recharge, wells, evapotranspiration, drains, flow through the sides of the section, the water that streams bring in, streambed elevations, and the starting water table.
- **Computed by VS3DT:** groundwater, soil water, overland flow, and the flow of the Platte and the other streams, with the kinematic wave.
- **Assumed:** the soil moisture curve and the ratio of vertical to horizontal conductivity. The rivers fill whole 1 km cells, with a Manning's n of 0.2 to make up for that width. Stream depths are therefore not realistic.
- **Changed:** the land surface was adjusted so that water drains to the streams. Withdrawals that thin columns could not supply were shared with the columns around them.

VS3DT's 69-year water table differs from that of the USGS model by 0.93 m (RMS) at the end, in 2009. The mean gain of the streams from groundwater is 72.0 ft3/s, against 66.3 in the USGS model. The balance closes to better than 0.00001 percent.

## Source

Public data of the U.S. Geological Survey, changed as described above. This is not a USGS product, and the USGS has not reviewed it.

- Peterson, S.M., Flynn, A.T., and Traylor, J.P., 2016, Groundwater-flow model of the northern High Plains aquifer in Colorado, Kansas, Nebraska, South Dakota, and Wyoming: U.S. Geological Survey Scientific Investigations Report 2016-5153, https://doi.org/10.3133/sir20165153
- Peterson, S.M., Flynn, A.T., and Traylor, J.P., 2016, MODFLOW-NWT groundwater flow model used to evaluate conditions in the Northern High Plains Aquifer in Colorado, Kansas, Nebraska, South Dakota, and Wyoming: U.S. Geological Survey data release, https://doi.org/10.5066/F7JS9NKD
