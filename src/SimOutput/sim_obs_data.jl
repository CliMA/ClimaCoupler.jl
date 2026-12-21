import ClimaAnalysis
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import Dates

export get_sim_var_dict, get_obs_var_dict

# Tuple of short names for loading simulation and observational data
const sim_obs_short_names_rad = [
    ("rsdt", "solar_mon"),
    ("rsut", "toa_sw_all_mon"),
    ("rlut", "toa_lw_all_mon"),
    ("rsutcs", "toa_sw_clr_t_mon"),
    ("rlutcs", "toa_lw_clr_t_mon"),
    ("rsds", "sfc_sw_down_all_mon"),
    ("rsus", "sfc_sw_up_all_mon"),
    ("rlds", "sfc_lw_down_all_mon"),
    ("rlus", "sfc_lw_up_all_mon"),
    ("rsdscs", "sfc_sw_down_clr_t_mon"),
    ("rsuscs", "sfc_sw_up_clr_t_mon"),
    ("rldscs", "sfc_lw_down_clr_t_mon"),
]

const sim_obs_short_names_sf = [("hfss", "msshf"), ("hfls", "mslhf")]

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

"""
    get_sim_var_dict(diagnostics_folder_path)

Return a dictionary mapping short names to `OutputVar` containing preprocessed
simulation data. This is used by [`CoupledModelEvaluation`](@ref).

To add a variable for the leaderboard, add a key-value pair to the dictionary
`sim_var_dict` whose key is the short name of the variable and the value is an
anonymous function that returns a `OutputVar`. For each variable, any
preprocessing should be done in the corresponding anonymous function which
includes unit conversion.

The variable should have only three dimensions: latitude, longitude, and time.
"""
function get_sim_var_dict(diagnostics_folder_path)
    available_short_names = get_short_names_monthly_averages(diagnostics_folder_path)
    # Dict for loading in simulation data
    sim_var_dict = Dict{String, Any}()
    # Add "pr" and the necessary preprocessing
    "pr" in available_short_names && (
        sim_var_dict["pr"] =
            () -> begin
                sim_var = get(
                    ClimaAnalysis.SimDir(diagnostics_folder_path),
                    short_name = "pr",
                    reduction = "average",
                    period = "1M",
                    coord_type = nothing,
                )
                sim_var = ClimaAnalysis.convert_units(
                    sim_var,
                    "mm/day",
                    conversion_function = x -> x .* Float32(-86400),
                )
                return sim_var
            end
    )

    short_names = first.(vcat(sim_obs_short_names_rad, sim_obs_short_names_sf))
    for short_name in [short_names; "prw"; "clt"; "ts"]
        short_name in available_short_names && (
            sim_var_dict[short_name] =
                () -> begin
                    sim_var = get(
                        ClimaAnalysis.SimDir(diagnostics_folder_path),
                        short_name = short_name,
                        reduction = "average",
                        period = "1M",
                        coord_type = nothing,
                    )
                    return sim_var
                end
        )
    end
    return sim_var_dict
end

"""
    get_obs_var_dict()

Return a dictionary mapping short names to `OutputVar` containing preprocessed
observational data. This is used by [`CoupledModelEvaluation`](@ref).

To add a variable for the leaderboard, add a key-value pair to the dictionary
`obs_var_dict` whose key is the short name of the variable and the value is an
anonymous function that returns a `OutputVar`. The function must take in a
start date which is used to align the times in the observational data to match
the simulation data. The short name must be the same as in `sim_var_dict` in the
function `sim_var_dict`. For each variable, any preprocessing is done in the
corresponding anonymous function which includes unit conversion and shifting the
dates.

The variable should have only three dimensions: latitude, longitude, and time.
"""
function get_obs_var_dict()
    obs_var_dict = Dict{String, Any}()
    obs_var_dict["pr"] =
        (start_date) -> begin
            obs_var = ClimaAnalysis.OutputVar(
                joinpath(@clima_artifact("precipitation_obs"), "precip.mon.mean.nc"),
                "precip",
            )
            ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
            ClimaAnalysis.set_reference_date!(obs_var, start_date)
            return obs_var
        end

    obs_var_dict["prw"] =
        (start_date) -> begin
            obs_var = ClimaAnalysis.OutputVar(
                joinpath(
                    @clima_artifact("era5_monthly_averages_atmos_single_level_1979_2024"),
                    "era5_monthly_averages_atmos_single_level_197901-202410.nc",
                ),
                "tcw",
            )
            ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
            ClimaAnalysis.set_reference_date!(obs_var, start_date)
            (ClimaAnalysis.units(obs_var) == "kg m**-2") &&
                (obs_var = ClimaAnalysis.set_units(obs_var, "kg m^-2"))
            return obs_var
        end

    obs_var_dict["clt"] =
        (start_date) -> begin
            obs_var = ClimaAnalysis.OutputVar(
                joinpath(
                    @clima_artifact("radiation_obs"),
                    "CERES_SYN1deg-Month_Terra-Aqua-NOAA20_Ed4.2_Subset_200003-202512.nc",
                ),
                "cldarea_total_mon",
            )
            ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
            ClimaAnalysis.set_reference_date!(obs_var, start_date)
            (ClimaAnalysis.units(obs_var) == "percent") &&
                (obs_var = ClimaAnalysis.set_units(obs_var, "%"))
            return obs_var
        end

    # Sea surface temperature in K where the observed sea-ice concentration is at most 15%,
    # and NaN elsewhere
    obs_var_dict["ts"] =
        (start_date) -> begin
            hadley(field, name) = ClimaAnalysis.OutputVar(
                joinpath(
                    @clima_artifact("historical_sst_sic"),
                    "MODEL.$field.HAD187001-198110.OI198111-202206.nc",
                ),
                name,
            )
            sst = hadley("SST", "SST")
            ice = hadley("ICE", "SEAICE")
            data = @. ifelse(ice.data > 15, NaN32, sst.data)
            obs_var = ClimaAnalysis.convert_units(ClimaAnalysis.remake(sst; data), "K")
            ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
            ClimaAnalysis.set_reference_date!(obs_var, start_date)
            return ClimaAnalysis.apply_landmask(obs_var)
        end

    for (sim_name, obs_name) in sim_obs_short_names_sf
        obs_var_dict[sim_name] =
            (start_date) -> begin
                obs_var = ClimaAnalysis.OutputVar(
                    joinpath(
                        @clima_artifact(
                            "era5_monthly_averages_surface_single_level_1979_2024"
                        ),
                        "era5_monthly_averages_surface_single_level_197901-202410.nc",
                    ),
                    obs_name,
                )
                ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
                ClimaAnalysis.set_reference_date!(obs_var, start_date)
                (ClimaAnalysis.units(obs_var) == "W m**-2") && (
                    obs_var = ClimaAnalysis.convert_units(
                        obs_var,
                        "W m^-2",
                        conversion_function = units -> units * -1.0,
                    )
                )
                return obs_var
            end
    end

    for (sim_name, obs_name) in sim_obs_short_names_rad
        obs_var_dict[sim_name] =
            (start_date) -> begin
                obs_var = ClimaAnalysis.OutputVar(
                    joinpath(
                        @clima_artifact("radiation_obs"),
                        "CERES_EBAF_Ed4.2.1_Subset_200003-202512.nc",
                    ),
                    obs_name,
                )
                ClimaAnalysis.transform_dates!(obs_var, Dates.firstdayofmonth)
                ClimaAnalysis.set_reference_date!(obs_var, start_date)
                # Convert from W m-2 to W m^-2
                ClimaAnalysis.units(obs_var) == "W m-2" ?
                obs_var = ClimaAnalysis.set_units(obs_var, "W m^-2") :
                error("Did not expect $(ClimaAnalysis.units(obs_var)) for the units")
                return obs_var
            end
    end
    return obs_var_dict
end

"""
    get_sim_var_in_pfull_dict(diagnostics_folder_path)

Return a dictionary mapping short names to `OutputVar` containing preprocessed
simulation data in pressure space. This is used by
[`CoupledModelEvaluation`](@ref).

To add a variable for the leaderboard, add a key-value pair to the dictionary
`sim_var_dict` whose key is the short name of the variable and the value is an
anonymous function that returns a `OutputVar`. For each variable, any
preprocessing should be done in the corresponding anonymous function which
includes unit conversion.

The variable should have only four dimensions: latitude, longitude, time, and
pressure. The units of pressure should be in hPa.
"""
function get_sim_var_in_pfull_dict(diagnostics_folder_path)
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
[`CoupledModelEvaluation`](@ref).

To add a variable for the leaderboard, add a key-value pair to the dictionary
`obs_var_dict` whose key is the short name of the variable and the value is an
anonymous function that returns a `OutputVar`. The function must take in a start
date which is used to align the times in the observational data to match the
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
    get_rmse_var_dict()

Return a dictionary mapping short names to `RMSEVariable` containing information
about RMSEs of models for the short name of the variable. This is used by the
function [`rmse_variable`](@ref).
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
