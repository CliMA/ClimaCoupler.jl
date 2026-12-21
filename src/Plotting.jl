"""
    Plotting

Module providing plotting functionality for ClimaCoupler simulations.

The actual implementations are provided by the `ClimaCouplerMakieExt` extension
when Makie.jl and related packages are loaded.
"""
module Plotting

import ClimaComms
import ClimaAnalysis as CAN
import Dates

import ..Interfacer
import ..SimOutput

export postprocess

function make_diagnostics_plots end

function make_ocean_diagnostics_plots end

function debug end

function debug_plot_fields end

function debug_plot! end

function print_extrema end

function plot_global_conservation end

function make_bias_plots end

function make_leaderboard_plot end

function make_pressure_level_bias_plots end

function make_lat_pressure_bias_plots end

function plot_bias_map! end

function plot_zonal_means! end

function plot_rmse_boxplot! end

function plot_leaderboard! end

function plot_lat_pressure_bias! end

# Maps required packages (as a tuple) to the functions provided by that extension
extension_fns = [
    (:Makie, :CairoMakie, :GeoMakie, :Poppler_jll, :Printf) => [
        :make_diagnostics_plots,
        :make_ocean_diagnostics_plots,
        :debug,
        :debug_plot_fields,
        :debug_plot!,
        :print_extrema,
        :plot_global_conservation,
        :make_bias_plots,
        :make_leaderboard_plot,
        :make_pressure_level_bias_plots,
        :make_lat_pressure_bias_plots,
        :plot_bias_map!,
        :plot_zonal_means!,
        :plot_rmse_boxplot!,
        :plot_leaderboard!,
        :plot_lat_pressure_bias!,
    ],
    (:Makie, :CairoMakie, :GeoMakie, :Poppler_jll, :Printf, :Oceananigans) =>
        [:debug_plot!, :print_extrema],
]

"""
    is_pkg_loaded(pkg::Symbol)

Check if `pkg` is loaded or not.
"""
function is_pkg_loaded(pkg::Symbol)
    return any(k -> Symbol(k.name) == pkg, keys(Base.loaded_modules))
end

function __init__()
    # Register error hint if a package is not loaded
    if isdefined(Base.Experimental, :register_error_hint)
        Base.Experimental.register_error_hint(MethodError) do io, exc, _argtypes, _kwargs
            for (required_pkgs, fns) in extension_fns
                if Symbol(exc.f) in fns
                    missing_pkgs = [pkg for pkg in required_pkgs if !is_pkg_loaded(pkg)]
                    if !isempty(missing_pkgs)
                        pkg_list = join(string.(missing_pkgs), ", ")
                        print(io, "\nImport $pkg_list to enable `$(exc.f)`.";)
                    end
                end
            end
        end
    end
end

"""
    make_all_plots(
        model_eval::SimOutput.CoupledModelEvaluation,
        output_dir::AbstractString,
    )

Save the standard figures comparing the simulation against observations to
`output_dir`, which is created if it doesn't exist. See
[Making the standard plots](@ref) for the list of figures.
"""
function make_all_plots(
    model_eval::SimOutput.CoupledModelEvaluation,
    output_dir::AbstractString,
)
    mkpath(output_dir)
    for (group, short_names) in get_compare_vars_biases_groups()
        make_bias_plots(
            model_eval,
            joinpath(output_dir, "bias_$(group)_annual.png"),
            short_names,
        )
        make_bias_plots(
            model_eval,
            joinpath(output_dir, "bias_$(group)_seasonal.png"),
            short_names;
            seasons = ["MAM", "JJA", "SON", "DJF"],
        )
    end
    make_leaderboard_plot(model_eval, joinpath(output_dir, "bias_leaderboard.png"))

    pressure_output = SimOutput.get_short_names_monthly_averages(
        model_eval.diagnostics_path;
        pressure_coords = true,
    )
    pressure_short_names = filter(in(pressure_output), get_compare_vars_biases_pfull())
    if !isempty(pressure_short_names)
        make_pressure_level_bias_plots(
            model_eval,
            joinpath(output_dir, "bias_pfull_levels.png"),
            pressure_short_names,
        )
        make_lat_pressure_bias_plots(
            model_eval,
            joinpath(output_dir, "bias_pfull_lat.png"),
            pressure_short_names,
        )
    end
    return nothing
end

"""
    postprocess(cs; conservation_softfail = false)

Process the results after a simulation has completed, including generating
plots, checking conservation, and other diagnostics.
All postprocessing is performed using the root process only, if applicable.

When `conservation_softfail` is true, throw an error if conservation of water
and/or energy is not respected.

The postprocessing includes:
- Energy and water conservation checks (if running SlabPlanet with checks enabled)
- Animations (if not running in MPI)
- AMIP plots of the final state of the model
- Error against observations
- Optional additional atmosphere diagnostics plots
- Plots of useful coupler and component model fields for debugging
"""
function postprocess(cs::Interfacer.CoupledSimulation; conservation_softfail = false)
    # Only perform postprocessing on root process and if diagnostics handler exists
    if !ClimaComms.iamroot(ClimaComms.context(cs)) || isnothing(cs.diags_handler)
        return nothing
    end

    (;
        coupler_output_dir,
        atmos_output_dir,
        land_output_dir,
        ocean_output_dir,
        artifacts_dir,
    ) = cs.dir_paths

    # Plot generic diagnostics
    @info "Plotting diagnostics for coupler, atmos, land, and ocean"
    make_diagnostics_plots(coupler_output_dir, artifacts_dir, output_prefix = "coupler_")
    make_diagnostics_plots(atmos_output_dir, artifacts_dir, output_prefix = "atmos_")
    make_diagnostics_plots(land_output_dir, artifacts_dir, output_prefix = "land_")

    # Note: slab ocean doesn't have diagnostics, so we only handle Oceananigans here
    make_ocean_diagnostics_plots(ocean_output_dir, artifacts_dir, output_prefix = "ocean_")

    # Plot all model states and coupler fields (useful for debugging)
    ClimaComms.context(cs) isa ClimaComms.SingletonCommsContext && debug(cs, artifacts_dir)

    # Helper function to find a tuple of (short_name, reduction, period, coord_type)
    # whose period is "1M".
    function find_first_1M_tuple(simdir)
        for short_name in CAN.available_vars(simdir)
            for reduction in CAN.available_reductions(simdir; short_name)
                for period in CAN.available_periods(simdir; short_name, reduction)
                    period == "1M" || continue
                    for coord_type in
                        CAN.available_coord_types(simdir; short_name, reduction, period)
                        return (short_name, reduction, period, coord_type)
                    end
                end
            end
        end
        return nothing
    end

    # Leaderboard requires global spatial data; skip in column / SCM mode.
    if !Interfacer.is_column_mode(cs)
        simdir = CAN.SimDir(atmos_output_dir; cache = false)
        first_1M_tuple = find_first_1M_tuple(simdir)
        if !isempty(simdir) && !isnothing(first_1M_tuple)
            # Make sure we have enough data to compute the leaderboard.
            short_name, reduction, period, coord_type = first_1M_tuple
            var_1M = get(simdir; short_name, reduction, period, coord_type)
            start_date = first(CAN.dates(var_1M))
            end_date = last(CAN.dates(var_1M))
            spinup = 3
            if end_date >= start_date + Dates.Month(spinup)
                model_eval = SimOutput.CoupledModelEvaluation(atmos_output_dir; spinup)
                make_all_plots(model_eval, artifacts_dir)
                SimOutput.write_rmses(
                    joinpath(artifacts_dir, "leaderboard_rmse.csv"),
                    model_eval,
                )
            end
        end
    end

    # Perform conservation checks if they exist
    if !isnothing(cs.conservation_checks)
        @info "Conservation Check Plots"
        plot_global_conservation(
            cs.conservation_checks.energy,
            cs,
            conservation_softfail,
            figname1 = joinpath(artifacts_dir, "total_energy_bucket.png"),
            figname2 = joinpath(artifacts_dir, "total_energy_log_bucket.png"),
        )
        plot_global_conservation(
            cs.conservation_checks.water,
            cs,
            conservation_softfail,
            figname1 = joinpath(artifacts_dir, "total_water_bucket.png"),
            figname2 = joinpath(artifacts_dir, "total_water_log_bucket.png"),
        )
    end

    # Close all diagnostics file writers
    !isnothing(cs.diags_handler) &&
        map(diag -> close(diag.output_writer), cs.diags_handler.scheduled_diagnostics)

    return nothing
end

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

Return a dictionary mapping short names to the color ranges of their bias maps,
as `(low, high)`. See the "Color ranges" section of the "Leaderboard" page in the
ClimaCoupler documentation.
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
    get_compare_vars_biases_plot_extrema_pfull()

Return a dictionary mapping short names to the color ranges of their bias maps at
a pressure level, as `(low, high)`. See the "Color ranges" section of the
"Leaderboard" page in the ClimaCoupler documentation.
"""
function get_compare_vars_biases_plot_extrema_pfull()
    compare_vars_biases_plot_extrema = Dict("ta" => (-5.0, 5.0), "hur" => (-40.0, 40.0))
    return compare_vars_biases_plot_extrema
end

"""
    get_compare_vars_biases_heatmap_extrema_pfull()

Return a dictionary mapping short names to the color ranges of their
latitude–pressure bias plots, as `(low, high)`. See the "Color ranges" section
of the "Leaderboard" page in the ClimaCoupler documentation.
"""
function get_compare_vars_biases_heatmap_extrema_pfull()
    compare_vars_biases_heatmap_extrema =
        Dict("ta" => (-10.0, 10.0), "hur" => (-40.0, 40.0), "hus" => (-1.0, 1.0))
    return compare_vars_biases_heatmap_extrema
end

"""
    get_compare_vars_biases_pfull()

Return the short names of the variables compared on pressure levels. This is used by the
function `make_all_plots`, which plots those that the simulation output has on pressure
levels, in this order, as the rows of the pressure-level figures.

To add a variable, add its short name here, and its loaders to `get_sim_var_in_pfull_dict`
and `get_obs_var_in_pfull_dict`.
"""
function get_compare_vars_biases_pfull()
    return ["ta", "hus", "hur"]
end

end
