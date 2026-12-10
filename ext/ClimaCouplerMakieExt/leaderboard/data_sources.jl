import ClimaAnalysis
import ClimaUtilities.ClimaArtifacts: @clima_artifact

"""
    get_compare_vars_biases_groups()

Return an array of pairs of a group name and an array of short names.

This determines which variables are grouped on the bias plots, which are named after their
group.
"""
function get_compare_vars_biases_groups()
    compare_vars_biases_groups = [
        "water" => ["pr", "prw", "clt"],
        "toa" => ["rsdt", "rsut", "rlut"],
        "surface_radiation" => ["rsds", "rsus", "rlds", "rlus"],
        "clear_sky" => ["rsutcs", "rlutcs", "rsdscs", "rsuscs", "rldscs"],
        "surface" => ["ts", "hfss", "hfls"],
    ]
    return compare_vars_biases_groups
end

"""
    get_compare_vars_biases_plot_extrema()

Return a dictionary mapping short names to ranges for the bias plots. This is
used by the function `compute_leaderboard`.

To add a variable to the leaderboard, add a key-value pair to the dictionary
`compare_vars_biases_plot_extrema` whose key is a short name key is the same
short name in `sim_var_dict` and the value is a tuple, where the first element
is the lower bound and the last element is the upper bound for the bias plots.
"""
function get_compare_vars_biases_plot_extrema()
    compare_vars_biases_plot_extrema = Dict(
        "pr" => (-5.0, 5.0),
        "rsdt" => (-2.0, 2.0),
        "rsut" => (-50.0, 50.0),
        "rlut" => (-50.0, 50.0),
        "rsutcs" => (-20.0, 20.0),
        "rlutcs" => (-20.0, 20.0),
        "rsds" => (-50.0, 50.0),
        "rsus" => (-10.0, 10.0),
        "rlds" => (-50.0, 50.0),
        "rlus" => (-50.0, 50.0),
        "rsdscs" => (-10.0, 10.0),
        "rsuscs" => (-10.0, 10.0),
        "rldscs" => (-20.0, 20.0),
        "hfss" => (-50.0, 50.0),
        "hfls" => (-50.0, 50.0),
        "ts" => (-5.0, 5.0),
        "prw" => (-10.0, 10.0),
        "clt" => (-50.0, 50.0),
    )
    return compare_vars_biases_plot_extrema
end

"""
    get_rmse_var_dict()

Return a dictionary mapping short names to `RMSEVariable` containing information about
RMSEs of models for the short name of the variable. This is used by the function
`compute_leaderboard`.
"""
function get_rmse_var_dict()
    # Load data into RMSEVariables
    rmse_var_pr = ClimaAnalysis.read_rmses(
        joinpath(@clima_artifact("cmip_model_rmse"), "pr_rmse_amip_pr_amip_5yr.csv"),
        "pr",
        units = "mm / day",
    )
    rmse_var_rsut = ClimaAnalysis.read_rmses(
        joinpath(@clima_artifact("cmip_model_rmse"), "rsut_rmse_amip_rsut_amip_5yr.csv"),
        "rsut",
        units = "W m^-2",
    )
    rmse_var_rlut = ClimaAnalysis.read_rmses(
        joinpath(@clima_artifact("cmip_model_rmse"), "rlut_rmse_amip_rlut_amip_5yr.csv"),
        "rlut",
        units = "W m^-2",
    )

    # Add models and units for CliMA
    rmse_var_pr = ClimaAnalysis.add_model(rmse_var_pr, "CliMA")
    ClimaAnalysis.add_unit!(rmse_var_pr, "CliMA", "mm / day")

    rmse_var_rsut = ClimaAnalysis.add_model(rmse_var_rsut, "CliMA")
    ClimaAnalysis.add_unit!(rmse_var_rsut, "CliMA", "W m^-2")

    rmse_var_rlut = ClimaAnalysis.add_model(rmse_var_rlut, "CliMA")
    ClimaAnalysis.add_unit!(rmse_var_rlut, "CliMA", "W m^-2")

    # Store the rmse vars in a dictionary
    rmse_var_dict = ClimaAnalysis.Var.OrderedDict(
        "pr" => rmse_var_pr,
        "rsut" => rmse_var_rsut,
        "rlut" => rmse_var_rlut,
    )
    return rmse_var_dict
end

"""
    get_sim_var_in_pfull_dict(diagnostics_folder_path)

Return a dictionary mapping short names to `OutputVar` containing preprocessed
simulation data in pressure space. This is used by `compute_pfull_leaderboard`.

To add a variable for the leaderboard, add a key-value pair to the dictionary
`sim_var_dict` whose key is the short name of the variable and the value is an
anonymous function that returns a `OutputVar`. For each variable, any
preprocessing should be done in the corresponding anonymous function which
includes unit conversion.

The variable should have only four dimensions: latitude, longitude, time, and
pressure. The units of pressure should be in hPa.
"""
function get_sim_var_in_pfull_dict(diagnostics_folder_path)
    available_short_names =
        ClimaAnalysis.available_vars(ClimaAnalysis.SimDir(diagnostics_folder_path))
    sim_var_pfull_dict = Dict{String, Any}()

    short_names =
        get_short_names_monthly_averages(diagnostics_folder_path; pressure_coords = true)
    available_short_names = intersect(short_names, Set(["ta", "hur", "hus"]))
    for short_name in short_names
        short_name in available_short_names && (
            sim_var_pfull_dict[short_name] =
                () -> begin
                    sim_var = get(
                        ClimaAnalysis.SimDir(diagnostics_folder_path),
                        short_name = short_name,
                        reduction = "average",
                        period = "1M",
                        coord_type = "pressure",
                    )
                    sim_var = ClimaAnalysis.convert_dim_units(
                        sim_var,
                        "pfull",
                        "hPa";
                        conversion_function = x -> 0.01 * x,
                    )

                    (ClimaAnalysis.units(sim_var) == "") && (
                        sim_var = ClimaAnalysis.convert_units(
                            sim_var,
                            "%";
                            conversion_function = x -> 100 * x,
                        )
                    )
                    (ClimaAnalysis.units(sim_var) == "kg kg^-1") && (
                        sim_var = ClimaAnalysis.convert_units(
                            sim_var,
                            "g kg^-1";
                            conversion_function = x -> 1000 * x,
                        )
                    )

                    return sim_var
                end
        )
    end
    return sim_var_pfull_dict
end

"""
    get_obs_var_in_pfull_dict()

Return a dictionary mapping short names to `OutputVar` containing preprocessed
observational data in pressure coordinates. This is used by
`compute_pfull_leaderboard`.

To add a variable for the leaderboard, add a key-value pair to the dictionary
`obs_var_dict` whose key is the short name of the variable and the value is an anonymous
function that returns a `OutputVar`. The function must take in a start date
which is used to align the times in the observational data to match the
simulation data. The short name must be the same as in `sim_var_pfull_dict` in
the function `get_sim_var_in_pfull_dict`. Any preprocessing is done in the
function which includes unit conversion and shifting the dates.

The variable should have only four dimensions: latitude, longitude, time, and
pressure. The units of pressure should be in hPa.
"""
function get_obs_var_in_pfull_dict()
    artifact_path = joinpath(
        @clima_artifact("era5_monthly_averages_pressure_levels_1979_2024"),
        "era5_monthly_averages_pressure_levels_197901-202410.nc",
    )
    short_names_pairs = [("ta", "t"), ("hus", "q")]
    obs_var_dict = Dict{String, Any}()
    for (short_name, era5_short_name) in short_names_pairs
        obs_var_dict[short_name] =
            (start_date) -> begin
                obs_var = ClimaAnalysis.OutputVar(artifact_path, era5_short_name)
                ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
                ClimaAnalysis.set_reference_date!(obs_var, start_date)
                (ClimaAnalysis.units(obs_var) == "kg kg**-1") && (
                    obs_var = ClimaAnalysis.convert_units(
                        obs_var,
                        "g kg^-1";
                        conversion_function = x -> 1000 * x,
                    )
                )
                obs_var = ClimaAnalysis.Var.convert_dim_units(
                    obs_var,
                    "pressure_level",
                    "hPa";
                    conversion_function = x -> 0.01 * x,
                )
                return obs_var
            end
    end

    obs_var_dict["hur"] =
        (start_date) -> begin
            obs_var = ClimaAnalysis.OutputVar(artifact_path, "r")
            ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
            ClimaAnalysis.set_reference_date!(obs_var, start_date)
            obs_var = ClimaAnalysis.Var.convert_dim_units(
                obs_var,
                "pressure_level",
                "hPa";
                conversion_function = x -> 0.01 * x,
            )
            return obs_var
        end
    return obs_var_dict
end

"""
    get_compare_vars_biases_plot_extrema_pfull()

Return a dictionary mapping short names to ranges for the bias plots. This is
used by the function `compute_pfull_leaderboard`.

To add a variable to the leaderboard, add a key-value pair to the dictionary
`compare_vars_biases_plot_extrema` whose key is a short name key is the same
short name in `sim_var_pfull_dict` in the function `get_sim_var_pfull_dict` and
the value is a tuple, where the first element is the lower bound and the last
element is the upper bound for the bias plots. A variable without an entry gets a
range symmetric about zero from the largest bias at each pressure level.
"""
function get_compare_vars_biases_plot_extrema_pfull()
    compare_vars_biases_plot_extrema = Dict("ta" => (-5.0, 5.0), "hur" => (-40.0, 40.0))
    return compare_vars_biases_plot_extrema
end

"""
    get_compare_vars_biases_heatmap_extrema_pfull()

Return a dictionary mapping short names to ranges for the heatmaps. This is
used by the function `compute_pfull_leaderboard`.

To add a variable to the leaderboard, add a key-value pair to the dictionary
`compare_vars_biases_heatmap_extrema` whose key is a short name key is the same
short name in `sim_var_pfull_dict` in the function `get_sim_var_pfull_dict` and
the value is a tuple, where the first element is the lower bound and the last
element is the upper bound for the bias plots.
"""
function get_compare_vars_biases_heatmap_extrema_pfull()
    compare_vars_biases_heatmap_extrema =
        Dict("ta" => (-10.0, 10.0), "hur" => (-40.0, 40.0), "hus" => (-1.0, 1.0))
    return compare_vars_biases_heatmap_extrema
end

"""
    get_short_names_of_monthly_averages(diagnostics_folder_path)

Get all the short names of the monthly averages.

If `pressure_coords` is `true`, then get all the short names of the monthly
averages in pressure coordinates.
"""
function get_short_names_monthly_averages(diagnostics_folder_path; pressure_coords = false)
    available_short_names = Set{String}()
    simdir = ClimaAnalysis.SimDir(diagnostics_folder_path)
    desired_coord = pressure_coords ? "pressure" : nothing
    for short_name in ClimaAnalysis.available_vars(simdir)
        for reduction in ClimaAnalysis.available_reductions(simdir; short_name)
            for period in ClimaAnalysis.available_periods(simdir; short_name, reduction)
                for coord in ClimaAnalysis.available_coord_types(
                    simdir;
                    short_name,
                    reduction,
                    period,
                )
                    if reduction == "average" && period == "1M" && coord == desired_coord
                        push!(available_short_names, short_name)
                    end
                end
            end
        end
    end
    return available_short_names
end
