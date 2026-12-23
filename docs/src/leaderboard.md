# Leaderboard

ClimaCoupler.jl compares the monthly averages of a simulation against observations: bias
maps with zonal means, global RMSEs against those of CMIP models (the leaderboard), and
biases on pressure levels. `postprocess` makes all of them for runs longer than the
three-month spinup and saves them in the artifacts folder.

All of them are built on [`SimOutput.CoupledModelEvaluation`](@ref), which loads and pairs
the simulation and observational data of each variable.

## Making the standard plots

```julia
import ClimaCoupler: SimOutput, Plotting
import CairoMakie, GeoMakie, Makie, Poppler_jll, Printf  # loads ClimaCouplerMakieExt

model_eval = SimOutput.CoupledModelEvaluation("output/amip/clima_atmos"; spinup = 3)
Plotting.make_all_plots(model_eval, "plots")
SimOutput.write_rmses(joinpath("plots", "leaderboard_rmse.csv"), model_eval)
```

[`Plotting.make_all_plots`](@ref) saves these figures:

| File | Content | Made by |
|---|---|---|
| `bias_<group>_annual.png` | annual bias maps of a group of variables | [`Plotting.make_bias_plots`](@ref) |
| `bias_<group>_seasonal.png` | the same for each season | [`Plotting.make_bias_plots`](@ref) |
| `bias_leaderboard.png` | RMSE box plots and the leaderboard heatmap of `pr`, `rsut`, and `rlut` | [`Plotting.make_leaderboard_plot`](@ref) |
| `bias_pfull_levels.png` | bias maps at 850, 500, and 250 hPa | [`Plotting.make_pressure_level_bias_plots`](@ref) |
| `bias_pfull_lat.png` | latitude–pressure biases of the zonal means | [`Plotting.make_lat_pressure_bias_plots`](@ref) |

The groups are those of `get_compare_vars_biases_groups` in `src/Plotting.jl`. The two
pressure-level figures are made only if the output has a variable of
`get_compare_vars_biases_pfull` on pressure levels.
[`SimOutput.write_rmses`](@ref) writes the RMSEs behind the leaderboard to a CSV file.

Each `make_*` function saves one figure and returns it, and can also be called on its own,
for example:

```julia
Plotting.make_bias_plots(
    model_eval,
    "radiation.png",
    ["rsut", "rlut"];
    seasons = ["DJF", "JJA"],
)
Plotting.make_pressure_level_bias_plots(
    model_eval,
    "ta.png",
    ["ta"];
    pressure_levels = [700.0, 300.0],
    season = "JJA",
)
```

## Making your own figure

The `make_*` functions build their figures from `plot_*!` functions, each of which draws
one part of a figure into a grid position, such as `fig[1, 1]`, in a layout of its own:
[`Plotting.plot_bias_map!`](@ref),
[`Plotting.plot_zonal_means!`](@ref), [`Plotting.plot_rmse_boxplot!`](@ref),
[`Plotting.plot_leaderboard!`](@ref), and [`Plotting.plot_lat_pressure_bias!`](@ref):

```julia
fig = CairoMakie.Figure()
Plotting.plot_bias_map!(fig[1, 1], model_eval, "pr", "JJA")
Plotting.plot_zonal_means!(fig[1, 2], model_eval, "pr", "JJA")
Plotting.plot_rmse_boxplot!(fig[2, 1], model_eval, "pr")
CairoMakie.resize_to_layout!(fig)
CairoMakie.save("pr.png", fig)
```

!!! note "Resize the figure before saving it"
    Every `plot_*!` function except `plot_lat_pressure_bias!` fixes its own size in pixels,
    so call `resize_to_layout!` on the figure before saving it, as above.

## Color ranges

The bias plots take the color range of their variable from a table in `src/Plotting.jl`:

| Plot | Table |
|---|---|
| bias maps | `get_compare_vars_biases_plot_extrema` |
| bias maps at a pressure level | `get_compare_vars_biases_plot_extrema_pfull` |
| latitude–pressure biases | `get_compare_vars_biases_heatmap_extrema_pfull` |

A variable without an entry gets a range symmetric about zero up to its largest absolute
bias. When you add a variable, consider adding its range, as `"short_name" => (low, high)`,
to the tables of the plots it appears in. To use another range, pass `colorrange` to
[`Plotting.plot_bias_map!`](@ref) or [`Plotting.plot_lat_pressure_bias!`](@ref).

## Adding a variable

To compare a variable defined over longitude, latitude, and time, add a loader for the
simulation to [`SimOutput.get_sim_var_dict`](@ref) and one for the observations to
[`SimOutput.get_obs_var_dict`](@ref), under the same short name. Each maps the short name to
a function that returns an
[`OutputVar`](https://clima.github.io/ClimaAnalysis.jl/stable/var/).

!!! tip "Dates and units"
    Observational and simulational data should be preprocessed for dates and units. When
    preprocessing data, we follow the convention that the first day corresponds to the
    monthly average for that month. For observational data, you should check the convention
    being followed and preprocess the dates if necessary.

    The start date passed to the observation loader is used to adjust the times of the
    observations to the start date of the simulation.

    Units should be the same between the simulation and observational data.

To plot it with the standard figures, add it to a group of `get_compare_vars_biases_groups`
in `src/Plotting.jl`, or make a new group. The figures are named after their group.
Optionally, set the color range of its bias maps (see [Color ranges](@ref)).

To add a variable to the leaderboard, add its
[`RMSEVariable`](https://clima.github.io/ClimaAnalysis.jl/stable/rmse_var/) to
[`SimOutput.get_rmse_var_dict`](@ref), with the CliMA model and its units added, and pass
its short name to [`Plotting.make_leaderboard_plot`](@ref) and
[`SimOutput.write_rmses`](@ref). It is assumed that the `RMSEVariable` contains only the
columns "DJF", "MAM", "JJA", "SON", and "ANN".

Variables on pressure levels have their loaders in
[`SimOutput.get_sim_var_in_pfull_dict`](@ref) and
[`SimOutput.get_obs_var_in_pfull_dict`](@ref), and are listed in
`get_compare_vars_biases_pfull` in `src/Plotting.jl`. Their dimensions are longitude,
latitude, time, and pressure, in no particular order, with pressure in hPa. Optionally, set
their color ranges (see [Color ranges](@ref)).

## Preprocessing

Every plot gets its data from [`SimOutput.paired_vars`](@ref), which returns the time
averages of the simulation and the observations of a variable over the whole year or a
season. The first call for a variable:

1. loads the monthly averages of the simulation and the observations;
2. drops the spinup months of the simulation and the months without observations;
3. for variables on pressure levels, drops the levels of the simulation at or above the top
   level of the observations, which would need extrapolation;
4. resamples the observations onto the simulation grid;
5. sets the simulation to NaN where the observations are NaN;
6. averages both over the whole year and over each season.

!!! note "Caching"
    The results are cached in the `CoupledModelEvaluation`, so each variable is loaded and
    preprocessed only once.

## Missing data

- A variable that is not in the output or has no observations is skipped with a warning.
- If the observations cover only part of the simulation after spinup, the comparison is over
  the months with observations, with a warning. Without any overlap, the variable is
  skipped with a warning.
- Seasons without a month of the simulation are skipped, and are `NaN` in the RMSEs.
- A spinup as long as the simulation is an error.

Each warning is given once, the first time the variable is requested. The `make_*`
functions leave skipped variables and seasons out of their figures, and save no figure,
returning `nothing`, if none is left. The `plot_*!` functions throw an error for them.
