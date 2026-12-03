import ClimaAnalysis
import GeoMakie
import CairoMakie
import Dates
import Statistics
import ClimaCoupler: SimOutput

"""
    compute_leaderboard(leaderboard_base_path, diagnostics_folder_path, spinup)

Plot the biases and a leaderboard of various variables defined over longitude, latitude, and
time.

The argument `leaderboard_base_path` is the path to save the leaderboards and bias plots,
`diagnostics_folder_path` is the path to the simulation data, and `spinup` is the number
of months to remove from the beginning of the simulation.

Loading and preprocessing simulation data is done by `get_sim_var_dict`. Loading and
preprocessing observational data is done by `get_obs_var_dict`. The ranges of the bias plots
are determined by `get_compare_vars_biases_plot_extrema`. The groups of variables plotted on
the bias plots are determined by `get_compare_vars_biases_groups()`. Loading the RMSEs from
other models is done by `get_rmse_var_dict`. See the functions defined in data_sources.jl.
"""
function Plotting.compute_leaderboard(
    leaderboard_base_path,
    diagnostics_folder_path,
    spinup, # months
)
    @info "Error against observations"

    # Get the comparison data from the simulation and observations
    sim_var_dict = SimOutput.get_sim_var_dict(diagnostics_folder_path)
    obs_var_dict = SimOutput.get_obs_var_dict()
    compare_vars_biases_plot_extrema = get_compare_vars_biases_plot_extrema()
    rmse_var_dict = get_rmse_var_dict()
    compare_vars_biases_groups = get_compare_vars_biases_groups()

    # Set up dict for storing simulation and observational data after processing
    sim_obs_comparsion_dict = Dict()
    seasons = ["ANN", "MAM", "JJA", "SON", "DJF"]

    # Print dates for debugging
    _, var_func = first(sim_var_dict)
    var = var_func()
    @info "Working with dates:"
    @info ClimaAnalysis.dates(var)

    for short_name in keys(sim_var_dict)
        # Simulation data
        sim_var = sim_var_dict[short_name]()

        # Observational data
        obs_var = obs_var_dict[short_name](sim_var.attributes["start_date"])

        # Remove first spin_up_months from simulation
        spinup_cutoff_date = first(ClimaAnalysis.dates(sim_var)) + spinup * Dates.Month(1)
        ClimaAnalysis.dates(sim_var)[end] >= spinup_cutoff_date &&
            (sim_var = ClimaAnalysis.window(sim_var, "time", left = spinup_cutoff_date))

        obs_var = ClimaAnalysis.resampled_as(obs_var, sim_var; nan_threshold = 0.5)
        # Compare only where there are observations
        sim_var = ClimaAnalysis.remake(
            sim_var;
            data = ifelse.(isnan.(obs_var.data), NaN32, sim_var.data),
        )
        obs_var_seasons = ClimaAnalysis.split_by_season(obs_var)
        sim_var_seasons = ClimaAnalysis.split_by_season(sim_var)

        # Add annual to start of seasons
        obs_var_seasons = (obs_var, obs_var_seasons...)
        sim_var_seasons = (sim_var, sim_var_seasons...)

        # Take time average
        obs_var_seasons = (
            !ClimaAnalysis.isempty(obs_var) ? ClimaAnalysis.average_time(obs_var) : obs_var for obs_var in obs_var_seasons
        )
        sim_var_seasons = (
            !ClimaAnalysis.isempty(sim_var) ? ClimaAnalysis.average_time(sim_var) : sim_var for sim_var in sim_var_seasons
        )

        # Save observation and simulation data
        sim_obs_comparsion_dict[short_name] = Dict(
            season => (sim_var_s, obs_var_s) for (season, sim_var_s, obs_var_s) in
            zip(seasons, sim_var_seasons, obs_var_seasons)
        )
    end

    # If there is no monthly data available, skip the leaderboard
    if isempty(sim_obs_comparsion_dict)
        @warn "No monthly data available. Leaderboard will not be made."
        return nothing
    end

    # Filter seasons to remove seasons with no dates
    _, var = first(sim_obs_comparsion_dict)
    filter!(season -> !ClimaAnalysis.isempty(var[season][1]), seasons)

    # Plot annual plots
    for (group_name, compare_vars_biases) in compare_vars_biases_groups
        # Plot all the variables that we can
        compare_vars_biases =
            filter(x -> x in keys(sim_obs_comparsion_dict), compare_vars_biases)
        length(compare_vars_biases) > 0 || continue

        fig_bias = CairoMakie.Figure()
        for (row, short_name) in enumerate(compare_vars_biases)
            sim_var, obs_var = sim_obs_comparsion_dict[short_name]["ANN"]
            if !ClimaAnalysis.isempty(sim_var)
                colorrange = get(compare_vars_biases_plot_extrema, short_name) do
                    (-1, 1) .* maximum(abs, ClimaAnalysis.bias(sim_var, obs_var).data)
                end
                plot_bias!(
                    CairoMakie.GridLayout(fig_bias[row, 1]),
                    sim_var,
                    obs_var,
                    colorrange,
                )
            end
        end
        CairoMakie.rowgap!(fig_bias.layout, 10)
        CairoMakie.resize_to_layout!(fig_bias)
        CairoMakie.save(
            joinpath(leaderboard_base_path, "bias_$(group_name)_annual.png"),
            fig_bias,
        )
    end

    # Plot plots with all the seasons (not annual)
    seasons_no_ann = filter(season -> season != "ANN", seasons)
    for (group_name, compare_vars_biases) in compare_vars_biases_groups
        # Plot all the variables that we can
        compare_vars_biases =
            filter(x -> x in keys(sim_obs_comparsion_dict), compare_vars_biases)
        length(compare_vars_biases) > 0 || continue

        fig_all_seasons = CairoMakie.Figure()
        for (col, season) in enumerate(seasons_no_ann)
            CairoMakie.Label(
                fig_all_seasons[0, col],
                season,
                tellwidth = false,
                fontsize = 30,
            )
            for (row, short_name) in enumerate(compare_vars_biases)
                sim_var, obs_var = sim_obs_comparsion_dict[short_name][season]
                if !ClimaAnalysis.isempty(sim_var)
                    colorrange = get(compare_vars_biases_plot_extrema, short_name) do
                        (-1, 1) .* maximum(abs, ClimaAnalysis.bias(sim_var, obs_var).data)
                    end
                    plot_bias!(
                        CairoMakie.GridLayout(fig_all_seasons[row, col]),
                        sim_var,
                        obs_var,
                        colorrange,
                    )
                end
            end
        end
        CairoMakie.rowgap!(fig_all_seasons.layout, 10)
        CairoMakie.resize_to_layout!(fig_all_seasons)
        CairoMakie.save(
            joinpath(leaderboard_base_path, "bias_$(group_name)_seasonal.png"),
            fig_all_seasons,
        )
    end

    # Add RMSE for the CliMA model and for each season
    rmse_var_dict = filter(pair -> first(pair) in keys(sim_var_dict), rmse_var_dict)
    rmse_var_names = keys(rmse_var_dict)
    for short_name in rmse_var_names
        for season in seasons
            !ClimaAnalysis.isempty(sim_obs_comparsion_dict[short_name][season][1]) && (
                rmse_var_dict[short_name]["CliMA", season] = ClimaAnalysis.global_rmse(
                    sim_obs_comparsion_dict[short_name][season]...,
                )
            )
        end
    end
    write_rmses(joinpath(leaderboard_base_path, "leaderboard_rmse.csv"), rmse_var_dict)

    # Plot box plots
    fig_leaderboard = CairoMakie.Figure(; fontsize = 20)
    for (loc, short_name) in enumerate(rmse_var_names)
        ClimaAnalysis.Visualize.plot_boxplot!(
            fig_leaderboard,
            rmse_var_dict[short_name],
            ploc = (loc, 1),
            best_and_worst_category_name = "ANN",
        )
        ax = only(CairoMakie.contents(fig_leaderboard[loc, 1]))
        # The legend beside the axis
        delete!(last(filter(block -> block isa CairoMakie.Legend, fig_leaderboard.content)))
        CairoMakie.Legend(fig_leaderboard[loc, 2], ax; framevisible = false, halign = :left)
        CairoMakie.xlims!(
            ax,
            0.5,
            length(ClimaAnalysis.category_names(rmse_var_dict[short_name])) + 0.5,
        )
        CairoMakie.rowsize!(fig_leaderboard.layout, loc, 250)
        sim_var = sim_obs_comparsion_dict[short_name]["ANN"][1]
        ax.title = "$(uppercasefirst(variable_name(sim_var))) ($short_name)"
        ax.ylabel =
            CairoMakie.rich("Global RMSE (", unit_label(ClimaAnalysis.units(sim_var)), ")")
    end

    # Plot leaderboard
    heatmap_row = length(rmse_var_dict) + 1
    ClimaAnalysis.Visualize.plot_leaderboard!(
        fig_leaderboard,
        (rmse_var_dict[short_name] for short_name in rmse_var_names)...,
        best_category_name = "ANN",
        ploc = (heatmap_row, 1),
    )
    # Square heatmap cells, beside a left-aligned colorbar
    for ax in CairoMakie.contents(fig_leaderboard[heatmap_row, 1])
        ax.aspect = nothing
    end
    only(CairoMakie.contents(fig_leaderboard[heatmap_row, 2])).halign = :left
    CairoMakie.rowsize!(fig_leaderboard.layout, heatmap_row, 60 * length(rmse_var_dict))
    CairoMakie.colsize!(fig_leaderboard.layout, 1, 600)
    CairoMakie.rowgap!(fig_leaderboard.layout, 10)
    CairoMakie.resize_to_layout!(fig_leaderboard)
    CairoMakie.save(
        joinpath(leaderboard_base_path, "bias_leaderboard.png"),
        fig_leaderboard,
    )
end

"""
    plot_bias!(layout, sim_var, obs_var, colorrange)

Plot `sim_var` minus `obs_var` in `layout`: an Equal Earth map with a colorbar spanning
`colorrange`, and to its right the zonal means of both variables on the map's latitudes. The
title gives the variable's name, global RMSE, and global bias.
"""
function plot_bias!(layout, sim_var, obs_var, colorrange)
    bias_var = ClimaAnalysis.bias(sim_var, obs_var)
    units = unit_label(ClimaAnalysis.units(sim_var))
    rmse = number_label(ClimaAnalysis.global_rmse(sim_var, obs_var))
    global_bias = number_label(bias_var.attributes["global_bias"])
    title = CairoMakie.rich(
        "SIM − OBS mean $(variable_name(sim_var)) ($(ClimaAnalysis.short_name(sim_var)))\nRMSE: $rmse ",
        units,
        ", Global: $global_bias ",
        units,
    )
    colormap = CairoMakie.to_colormap(:vik)
    ClimaAnalysis.Visualize.heatmap2D_on_globe!(
        layout,
        bias_var;
        more_kwargs = Dict(
            :axis => Dict(
                :title => title,
                :limits => ((-180, 180), (-90, 90)),
                :yticks => -90:30:90,
                :xticklabelsvisible => false,
                :yticklabelsvisible => false,
                :xgridcolor => (:black, 0.2),
                :ygridcolor => (:black, 0.2),
            ),
            # The end colors as clip colors, so that the colorbar shows saturation triangles
            :plot => Dict(
                :colormap => colormap,
                :colorrange => colorrange,
                :lowclip => first(colormap),
                :highclip => last(colormap),
            ),
            :cb => Dict(:label => units),
        ),
    )

    # Zonal means on the map's Equal Earth vertical coordinate
    to_equal_earth =
        GeoMakie.create_transform("+proj=eqearth", "+proj=longlat +datum=WGS84")
    equal_earth_y(latitude) = to_equal_earth((0.0, latitude))[2]
    ax = CairoMakie.Axis(
        layout[1, 3];
        xlabel = CairoMakie.rich("Zonal mean (", units, ")"),
        limits = (nothing, equal_earth_y.((-90, 90))),
        yticks = equal_earth_y.(-90:30:90),
        yticklabelsvisible = false,
    )
    for (var, label, color) in ((sim_var, "SIM", :red), (obs_var, "OBS", :black))
        global_mean = ClimaAnalysis.average_lonlat(var; weighted = true).data[]
        zonal_mean = ClimaAnalysis.average_lon(var)
        CairoMakie.lines!(
            ax,
            zonal_mean.data,
            equal_earth_y.(ClimaAnalysis.latitudes(zonal_mean));
            color,
            label = "$label: $(number_label(global_mean; sigdigits = 4))",
        )
    end
    CairoMakie.Legend(
        layout[1, 3, CairoMakie.Top()],
        ax;
        orientation = :horizontal,
        framevisible = false,
    )
    map_width = 600
    map_height = map_width * equal_earth_y(90) / first(to_equal_earth((180.0, 0.0)))
    CairoMakie.colsize!(layout, 1, map_width)
    CairoMakie.colsize!(layout, 3, 250)
    CairoMakie.rowsize!(layout, 1, map_height)
    return nothing
end

"""
    variable_name(var)

Return the long name of `var` up to its first comma, in lowercase apart from acronyms such
as TOA. For example, `"TOA Outgoing Shortwave Radiation, average within 1 Month"` becomes
`"TOA outgoing shortwave radiation"`.
"""
function variable_name(var)
    words = split(first(split(ClimaAnalysis.long_name(var), ",")))
    return join((word == uppercase(word) ? word : lowercase(word) for word in words), " ")
end

"""
    unit_label(units)

Return `units` as Makie rich text, with exponents such as the `-2` in `"W m^-2"` as
superscripts.
"""
function unit_label(units)
    parts = Any[]
    position = 1
    for m in eachmatch(r"\^(-?\d+)", units)
        push!(parts, units[position:(m.offset - 1)])
        push!(parts, CairoMakie.superscript(replace(m[1], "-" => "−")))
        position = m.offset + length(m.match)
    end
    return CairoMakie.rich(parts..., units[position:end])
end

"""
    number_label(x; sigdigits = 3)

Return `x` rounded to `sigdigits` significant digits as a string, with a minus sign rather
than a hyphen.
"""
number_label(x; sigdigits = 3) = replace(string(round(x; sigdigits)), "-" => "−")

"""
    write_rmses(path, rmse_var_dict)

Write the global RMSE of CliMA and the median and best RMSE of the other models for each
variable and season in `rmse_var_dict` to the CSV file `path`, so the numbers behind the
leaderboard plot can be followed as a time series across runs.

The columns are `short_name`, `season`, `rmse`, `other_models_median_rmse`,
`other_models_best_rmse`, `n_other_models`, and `units`. The median and best are over the
other models only. RMSEs that weren't computed are `NaN`.
"""
function write_rmses(path, rmse_var_dict)
    open(path, "w") do io
        println(
            io,
            "short_name,season,rmse,other_models_median_rmse,",
            "other_models_best_rmse,n_other_models,units",
        )
        for short_name in sort(collect(keys(rmse_var_dict)))
            rmse_var = rmse_var_dict[short_name]
            others = filter(!=("CliMA"), ClimaAnalysis.model_names(rmse_var))
            units = get(ClimaAnalysis.rmse_units(rmse_var), "CliMA", "")
            for season in ClimaAnalysis.category_names(rmse_var)
                other_rmses = filter(!isnan, [rmse_var[model, season] for model in others])
                median_rmse = isempty(other_rmses) ? NaN : Statistics.median(other_rmses)
                best_rmse = isempty(other_rmses) ? NaN : minimum(other_rmses)
                row = (
                    short_name,
                    season,
                    rmse_var["CliMA", season],
                    median_rmse,
                    best_rmse,
                    length(other_rmses),
                    "\"$units\"",
                )
                println(io, join(row, ","))
            end
        end
    end
    return nothing
end

"""
    compute_pfull_leaderboard(leaderboard_base_path, diagnostics_folder_path, spinup)

Plot the biases and a leaderboard of various variables defined over longitude, latitude,
time, and pressure levels.

The argument `leaderboard_base_path` is the path to save the leaderboards and bias plots,
`diagnostics_folder_path` is the path to the simulation data, and `spinup` is the number
of months to remove from the beginning of the simulation.

Loading and preprocessing simulation data is done by `get_sim_var_in_pfull_dict`. Loading
and preprocessing observational data is done by `get_obs_var_in_pfull_dict`. The ranges of
the bias plots is defined by `get_compare_vars_biases_plot_extrema_pfull`. See the functions
defined in data_sources.jl for more information.
"""
function Plotting.compute_pfull_leaderboard(
    leaderboard_base_path,
    diagnostics_folder_path,
    spinup,
)
    @info "Error against observations for variables in pressure coordinates"

    sim_var_pfull_dict = get_sim_var_in_pfull_dict(diagnostics_folder_path)
    if isempty(sim_var_pfull_dict)
        @warn "No diagnostics in pressure coordinates found. Leaderboard for diagnostics in pressure coordinates will not be made."
        return nothing
    end
    obs_var_pfull_dict = get_obs_var_in_pfull_dict()

    # Print dates for debugging
    _, get_var = first(sim_var_pfull_dict)
    var = get_var()
    @info "Working with dates:"
    @info ClimaAnalysis.dates(var)

    # Set up dict for storing simulation and observational data after processing
    sim_obs_comparsion_dict = Dict()

    for short_name in keys(sim_var_pfull_dict)
        sim_var = sim_var_pfull_dict[short_name]()
        obs_var = obs_var_pfull_dict[short_name](sim_var.attributes["start_date"])

        # Check units for pressure are in hPa
        ClimaAnalysis.dim_units(sim_var, ClimaAnalysis.pressure_name(sim_var)) != "hPa" &&
            error("Units of pressure should be hPa for $short_name simulation data")
        ClimaAnalysis.dim_units(obs_var, ClimaAnalysis.pressure_name(obs_var)) != "hPa" &&
            error("Units of pressure should be hPa for $short_name simulation data")

        # Remove first spin_up_months from simulation
        spinup_cutoff_date = first(ClimaAnalysis.dates(sim_var)) + spinup * Dates.Month(1)
        ClimaAnalysis.dates(sim_var)[end] >= spinup_cutoff_date &&
            (sim_var = ClimaAnalysis.window(sim_var, "time", left = spinup_cutoff_date))

        # Restrain the pressure levels so we can resample
        min_pfull = ClimaAnalysis.pressures(obs_var)[1]
        sim_pressures = ClimaAnalysis.pressures(sim_var)
        greater_than_min_pfull_idx = findfirst(x -> x > min_pfull, sim_pressures)
        sim_var = ClimaAnalysis.window(
            sim_var,
            "pfull",
            left = sim_pressures[greater_than_min_pfull_idx],
        )

        # Resample over lat, lon, time, and pressures
        obs_var = ClimaAnalysis.resampled_as(obs_var, sim_var)

        # Take time average
        sim_var = ClimaAnalysis.average_time(sim_var)
        obs_var = ClimaAnalysis.average_time(obs_var)

        # Save observation and simulation data
        sim_obs_comparsion_dict[short_name] = (; sim = sim_var, obs = obs_var)
    end

    # Slicing only uses the nearest value, so we also need to keep track of the
    # actual pressure levels that we get when slicing
    target_p_lvls = [850.0, 500.0, 250.0]
    real_p_lvls = []

    # Get units for pressure for plotting
    p_units = ClimaAnalysis.dim_units(first(sim_obs_comparsion_dict)[2].sim, "pfull")

    # Figure whose columns are pressure levels and rows are variables
    compare_vars_biases_plot_extrema_pfull = get_compare_vars_biases_plot_extrema_pfull()
    fig_bias_pfull_vars = CairoMakie.Figure()
    for (row_idx, short_name) in enumerate(keys(sim_obs_comparsion_dict))
        for (col_idx, p_lvl) in enumerate(target_p_lvls)
            # Slice at pressure level using nearest value rather interpolating
            sim_var = ClimaAnalysis.slice(
                sim_obs_comparsion_dict[short_name].sim,
                pressure_level = p_lvl,
            )
            obs_var = ClimaAnalysis.slice(
                sim_obs_comparsion_dict[short_name].obs,
                pressure_level = p_lvl,
            )

            # Get the actual pressure level that we slice at
            push!(real_p_lvls, parse(Float64, sim_var.attributes["slice_pressure_level"]))

            plot_bias!(
                CairoMakie.GridLayout(fig_bias_pfull_vars[row_idx, col_idx]),
                sim_var,
                obs_var,
                compare_vars_biases_plot_extrema_pfull[short_name],
            )
        end
    end

    # Plot label for the pressure levels
    for (col_idx, p_lvl) in enumerate(real_p_lvls[begin:length(target_p_lvls)])
        CairoMakie.Label(
            fig_bias_pfull_vars[0, col_idx],
            "$(round(Int, p_lvl)) $p_units",
            tellwidth = false,
            fontsize = 30,
        )
    end
    CairoMakie.rowgap!(fig_bias_pfull_vars.layout, 10)
    CairoMakie.resize_to_layout!(fig_bias_pfull_vars)

    # Define figure with at most four columns and the necessary number of rows for
    # all the variables
    num_vars = length(sim_obs_comparsion_dict)
    num_cols = min(4, num_vars)
    num_rows = ceil(Int, num_vars / 4)
    fig_lat_pres = CairoMakie.Figure(size = (650 * num_cols, 450 * num_rows))

    # Initialize ranges for colorbar
    compare_vars_biases_heatmap_extrema_pfull =
        get_compare_vars_biases_heatmap_extrema_pfull()
    colormap = CairoMakie.to_colormap(:vik)

    # Take zonal mean and plot lat - pressure heatmap
    for (idx, short_name) in enumerate(keys(sim_obs_comparsion_dict))
        # Compute where the figure should be placed
        # Goes from 1 -> (1,1), 2 -> (1,2), ..., 4 -> (1,4), 5 -> (2,1)
        # for idx -> (col_idx, row_idx)
        row_idx = div(idx - 1, 4) + 1
        col_idx = 1 + rem(idx - 1, 4)

        # Take zonal mean (average along lon arithmetically)
        sim_var = ClimaAnalysis.average_lon(sim_obs_comparsion_dict[short_name].sim)
        obs_var = ClimaAnalysis.average_lon(sim_obs_comparsion_dict[short_name].obs)
        bias_var = ClimaAnalysis.remake(sim_var; data = sim_var.data .- obs_var.data)

        units = unit_label(ClimaAnalysis.units(sim_var))
        ClimaAnalysis.Visualize.heatmap2D!(
            fig_lat_pres[row_idx, col_idx],
            bias_var,
            more_kwargs = Dict(
                :axis => Dict(
                    :title => "SIM − OBS zonal mean $(variable_name(sim_var)) ($short_name)",
                    :xlabel => "Latitude",
                    :ylabel => "Pressure ($p_units)",
                    :xticks => -90:30:90,
                    :yreversed => true,
                ),
                # The end colors as clip colors, so that the colorbar shows saturation triangles
                :plot => Dict(
                    :colormap => colormap,
                    :colorrange =>
                        compare_vars_biases_heatmap_extrema_pfull[short_name],
                    :lowclip => first(colormap),
                    :highclip => last(colormap),
                ),
                :cb => Dict(:label => units),
            ),
        )
    end

    # Save figures
    CairoMakie.save(
        joinpath(leaderboard_base_path, "bias_pfull_levels.png"),
        fig_bias_pfull_vars,
    )
    CairoMakie.save(joinpath(leaderboard_base_path, "bias_pfull_lat.png"), fig_lat_pres)
end

if abspath(PROGRAM_FILE) == @__FILE__
    if length(ARGS) < 2
        error(
            "Usage: julia leaderboard.jl <Filepath to save leaderboard and bias plots> <Filepath to simulation data>",
        )
    end
    leaderboard_base_path = ARGS[begin]
    diagnostics_folder_path = ARGS[begin + 1]
    compute_leaderboard(leaderboard_base_path, diagnostics_folder_path, 3)
    compute_pfull_leaderboard(leaderboard_base_path, diagnostics_folder_path, 3)
end
