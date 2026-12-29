# VS3DT for ArcGIS Pro

A toolbox that builds, runs and shows VS3DT watershed models in ArcGIS Pro, with the same steps as the QGIS plugin. It also holds a Python notebook.

You need ArcGIS Pro 3.x on Windows, and an internet connection for the data of steps 1 to 7. VS3DT's own Python code finds the watershed and the streams and draws the contour lines. Spatial Analyst and 3D Analyst are not needed, also not for the 3D scene. Administrator rights are not needed either. ArcGIS Pro 3.8 lacks the Python package shapely, so the toolbox brings it. Nothing is changed in ArcGIS Pro itself.

## Add the toolbox to ArcGIS Pro

1. Unzip `vs3dt-arcgis-<version>.zip` to a folder that stays, such as `Documents`. You get a folder `VS3DT_ArcGIS`. Keep its files together. If Windows marked the ZIP file as blocked, right-click it first, choose **Properties**, tick **Unblock**, and press OK.
2. Start ArcGIS Pro and open a project with a map, or make a new one with the **Map** template.
3. Open the Catalog pane: **View** tab > **Catalog Pane**.
4. In the Catalog pane, right-click **Toolboxes** and choose **Add Toolbox**. Go to the folder `VS3DT_ArcGIS`, choose `VS3DT.pyt`, and press OK.
5. Open the toolbox VS3DT > **4 Program** and double-click **Install or update VS3DT**. Accept your user folder, or choose another place on a local disk, and press **Run**. The tool makes a folder `VS3DT` there, which holds the program and your models. If you already have a VS3DT folder, also one of the QGIS plugin, choose that folder itself. **View Details** shows a short test run.
6. Go to **1 Guided setup** and open **1. Watershed outlet**. Then follow the tools in the order of their numbers.

**In every new project:** in the Catalog pane, right-click the toolbox VS3DT and choose **Add To New Projects**.

**Update:** unzip the new version over the old folder, right-click the toolbox, choose **Refresh**, and run **Install or update VS3DT** again. Your models are never touched. A program file that you changed is kept beside the new one.

**Remove:** right-click the toolbox and choose **Remove From Project**. Then delete the folder `VS3DT_ArcGIS`. Your models stay in the VS3DT folder until you delete them.

## Several processors

VS3DT uses several processes at the same time when **Microsoft MPI** is installed. It is free: search for *Microsoft MPI* at microsoft.com, and install `msmpisetup.exe` (the SDK is not needed). Without it, VS3DT uses threads, which is slower on large models. **Install or update VS3DT** says which of the two you have.

## The tools

| Group | Tools |
|---|---|
| 1 Guided setup | Outlet; elevation and watershed; adjacent watersheds; soils; geologic units; weather; vegetation; water quality; model and run; calibration and uncertainty; new data for the calibration (9b: where to measure, what, and by which test); continue a model |
| 2 Finished runs | Open a finished run (maps, also through time); contour lines; slices that you move with the mouse; 3D and globe view; hydrographs, also at more places |
| 3 Scenarios | Land areas with crops, irrigation, fertilizer and harvests; run a scenario of weather and land; compare the scenarios |
| 4 Program | Install or update VS3DT |

Steps 4, 6 and 7 read their numbers first and show them in a table. Open the tool again to change them. Press **Cancel** to stop a step.

## The notebook

`VS3DT_ArcGIS_Workflow.ipynb` is in your VS3DT folder. In the Catalog pane, right-click **Notebooks** > **Add Notebook**, choose it, and open it. Put the name of a model that you made with the tools in `SETUP`, or fill in the settings yourself, and run the cells from the top.

## When something does not work

- **The toolbox has a red mark:** a file is missing beside `VS3DT.pyt`. Unzip the whole ZIP file again.
- **"First run the tool Install or update VS3DT":** step 5 was not done, or its folder was moved.
- **A file is in use:** a map of this model is open in another project or program. Close it and run the step again.
- **A tool does not list your model:** close the tool and open it again.
