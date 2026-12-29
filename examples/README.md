# Examples

Two watershed models, ready to run, made from public data. Compile the program first (`make` in the main folder). The run script needs Python with numpy.

| Example | Command | Size | Time* |
|---|---|---|---|
| [Little Washita](little_washita/), Oklahoma: a storm | `python3 examples/run_example.py little_washita/storm` | 6,150 active cells, 5 days | 1 second |
| Little Washita: five days of weather | `python3 examples/run_example.py little_washita/weather` | the same | 1 second |
| [Platte River](platte_river/), Nebraska: one year | `python3 examples/run_example.py platte_river 1y` | 243,100 cells, 1 year | 15 seconds |
| Platte River: 69 years | `python3 examples/run_example.py platte_river 69y` | 243,100 cells, 1940-2009 | 5 to 20 minutes |

*On an Apple M1 Max, with 2 to 8 processes. Add a number at the end of the command for the number of processes; 4 is used if you leave it out.

The script runs the model, compares its streamflow with the saved result, and prints `OK` when they agree within 0.1 percent of the peak. The results stay in the folder of the example. The manual explains the files.

These models show how to use VS3DT. They were not calibrated with VS3DT, and they should not be used for decisions about water.
