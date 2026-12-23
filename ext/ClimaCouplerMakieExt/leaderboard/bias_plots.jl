import ClimaAnalysis
import GeoMakie
import CairoMakie
import Makie
import ClimaCoupler: Plotting, SimOutput

const ZONAL_MEAN_WIDTH = 250

"""
    symmetric_colorrange(data)

Return a color range symmetric about zero, from minus to plus the largest
absolute value in `data`, ignoring NaNs.
"""
function symmetric_colorrange(data)
    return (-1, 1) .* maximum(x -> isnan(x) ? zero(x) : abs(x), data)
end

"""
    equal_earth_y_and_map_height()

Return a function from latitude to the vertical coordinate of the Equal Earth
projection, and the height of a map `MAP_WIDTH` wide in that projection.
"""
function equal_earth_y_and_map_height()
    transform = GeoMakie.create_transform("+proj=eqearth", "+proj=longlat +datum=WGS84")
    equal_earth_y(latitude) = transform((0.0, latitude))[2]
    map_height = MAP_WIDTH * equal_earth_y(90) / first(transform((180.0, 0.0)))
    return equal_earth_y, map_height
end

"""
    number_label(x; sigdigits = 3)

Return `x` rounded to `sigdigits` significant digits as a string, with a minus
sign rather than a hyphen.
"""
function number_label(x; sigdigits = 3)
    return replace(string(round(x; sigdigits)), "-" => "−")
end

"""
    Plotting.plot_bias_map!(
        place::Union{Makie.GridPosition, Makie.GridSubposition},
        model_eval::SimOutput.CoupledModelEvaluation,
        short_name::AbstractString,
        season::AbstractString;
        pressure_level::Union{Nothing, Real} = nothing,
        colorrange = nothing,
    )

Plot the bias (simulation minus observations) of `short_name` averaged over
`season` on an Equal Earth map with a colorbar, in `place`. The title gives the
global RMSE and the global bias.

If `pressure_level` (in hPa) is given, the bias is plotted at the pressure level
nearest to it. For the default `colorrange`, see [Color ranges](@ref).
"""
function Plotting.plot_bias_map!(
    place::Union{Makie.GridPosition, Makie.GridSubposition},
    model_eval::SimOutput.CoupledModelEvaluation,
    short_name::AbstractString,
    season::AbstractString;
    pressure_level::Union{Nothing, Real} = nothing,
    colorrange = nothing,
)
    coord_type = isnothing(pressure_level) ? nothing : "pressure"
    sim, obs = get_pair(model_eval, short_name, season; coord_type, pressure_level)
    layout = Makie.GridLayout(place)
    bias_var = ClimaAnalysis.bias(sim, obs)
    ranges = if isnothing(pressure_level)
        Plotting.get_compare_vars_biases_plot_extrema()
    else
        Plotting.get_compare_vars_biases_plot_extrema_pfull()
    end
    colorrange = something(
        colorrange,
        get(ranges, short_name, nothing),
        symmetric_colorrange(bias_var.data),
    )
    units = unit_label(ClimaAnalysis.units(sim))
    rmse = number_label(ClimaAnalysis.global_rmse(sim, obs))
    global_bias = number_label(bias_var.attributes["global_bias"])
    title = CairoMakie.rich(
        "SIM − OBS mean $(variable_name(sim)) ($short_name)\nRMSE: $rmse ",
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
    _, map_height = equal_earth_y_and_map_height()
    CairoMakie.colsize!(layout, 1, MAP_WIDTH)
    CairoMakie.rowsize!(layout, 1, map_height)
    return nothing
end

"""
    Plotting.plot_zonal_means!(
        place::Union{Makie.GridPosition, Makie.GridSubposition},
        model_eval::SimOutput.CoupledModelEvaluation,
        short_name::AbstractString,
        season::AbstractString;
        pressure_level::Union{Nothing, Real} = nothing,
    )

Plot the zonal means of the simulation and the observations of `short_name`
averaged over `season` in `place`, with their global means in the legend. The
latitudes are placed as on the Equal Earth map of [`plot_bias_map!`](@ref
Plotting.plot_bias_map!), so that the two line up side by side.

If `pressure_level` (in hPa) is given, the zonal means are taken at the pressure
level nearest to it.
"""
function Plotting.plot_zonal_means!(
    place::Union{Makie.GridPosition, Makie.GridSubposition},
    model_eval::SimOutput.CoupledModelEvaluation,
    short_name::AbstractString,
    season::AbstractString;
    pressure_level::Union{Nothing, Real} = nothing,
)
    coord_type = isnothing(pressure_level) ? nothing : "pressure"
    sim, obs = get_pair(model_eval, short_name, season; coord_type, pressure_level)
    layout = Makie.GridLayout(place)
    equal_earth_y, map_height = equal_earth_y_and_map_height()
    units = unit_label(ClimaAnalysis.units(sim))
    ax = CairoMakie.Axis(
        layout[1, 1];
        xlabel = CairoMakie.rich("Zonal mean (", units, ")"),
        limits = (nothing, equal_earth_y.((-90, 90))),
        yticks = equal_earth_y.(-90:30:90),
        yticklabelsvisible = false,
    )
    for (var, label, color) in ((sim, "SIM", :red), (obs, "OBS", :black))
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
        layout[1, 1, CairoMakie.Top()],
        ax;
        orientation = :horizontal,
        framevisible = false,
    )
    CairoMakie.colsize!(layout, 1, ZONAL_MEAN_WIDTH)
    CairoMakie.rowsize!(layout, 1, map_height)
    return nothing
end

"""
    Plotting.plot_lat_pressure_bias!(
        place::Union{Makie.GridPosition, Makie.GridSubposition},
        model_eval::SimOutput.CoupledModelEvaluation,
        short_name::AbstractString,
        season::AbstractString;
        colorrange = nothing,
    )

Plot the bias (simulation minus observations) of the zonal mean of `short_name`
averaged over `season` against latitude and pressure, with a colorbar, in
`place`. For the default `colorrange`, see [Color ranges](@ref).
"""
function Plotting.plot_lat_pressure_bias!(
    place::Union{Makie.GridPosition, Makie.GridSubposition},
    model_eval::SimOutput.CoupledModelEvaluation,
    short_name::AbstractString,
    season::AbstractString;
    colorrange = nothing,
)
    sim, obs = get_pair(model_eval, short_name, season; coord_type = "pressure")
    layout = Makie.GridLayout(place)
    sim = ClimaAnalysis.average_lon(sim)
    obs = ClimaAnalysis.average_lon(obs)
    bias_var = ClimaAnalysis.remake(sim; data = sim.data .- obs.data)
    colorrange = something(
        colorrange,
        get(Plotting.get_compare_vars_biases_heatmap_extrema_pfull(), short_name, nothing),
        symmetric_colorrange(bias_var.data),
    )
    pressure_units = ClimaAnalysis.dim_units(sim, ClimaAnalysis.pressure_name(sim))
    colormap = CairoMakie.to_colormap(:vik)
    ClimaAnalysis.Visualize.heatmap2D!(
        layout,
        bias_var;
        more_kwargs = Dict(
            :axis => Dict(
                :title => "SIM − OBS zonal mean $(variable_name(sim)) ($short_name)",
                :xlabel => "Latitude",
                :ylabel => "Pressure ($pressure_units)",
                :xticks => -90:30:90,
                :yreversed => true,
            ),
            # The end colors as clip colors, so that the colorbar shows saturation triangles
            :plot => Dict(
                :colormap => colormap,
                :colorrange => colorrange,
                :lowclip => first(colormap),
                :highclip => last(colormap),
            ),
            :cb => Dict(:label => unit_label(ClimaAnalysis.units(sim))),
        ),
    )
    return nothing
end

"""
    Plotting.make_bias_plots(
        model_eval::SimOutput.CoupledModelEvaluation,
        file_name::AbstractString,
        short_names;
        seasons = ["ANN"],
    )

Save to `file_name` a figure with a row for each variable in `short_names` and a
column for each season in `seasons`. Each panel is a bias map beside the zonal
means (see [`plot_bias_map!`](@ref Plotting.plot_bias_map!) and
[`plot_zonal_means!`](@ref Plotting.plot_zonal_means!)).
"""
function Plotting.make_bias_plots(
    model_eval::SimOutput.CoupledModelEvaluation,
    file_name::AbstractString,
    short_names;
    seasons = ["ANN"],
)
    short_names =
        filter(name -> any(s -> has_pair(model_eval, name, s), seasons), short_names)
    seasons = filter(s -> any(name -> has_pair(model_eval, name, s), short_names), seasons)
    isempty(short_names) && return nothing
    fig = CairoMakie.Figure()
    for (col, season) in enumerate(seasons)
        CairoMakie.Label(fig[0, col], season; tellwidth = false, fontsize = 30)
        for (row, short_name) in enumerate(short_names)
            has_pair(model_eval, short_name, season) || continue
            cell = CairoMakie.GridLayout(fig[row, col])
            Plotting.plot_bias_map!(cell[1, 1], model_eval, short_name, season)
            Plotting.plot_zonal_means!(cell[1, 2], model_eval, short_name, season)
        end
    end
    CairoMakie.rowgap!(fig.layout, 10)
    CairoMakie.resize_to_layout!(fig)
    CairoMakie.save(file_name, fig)
    return fig
end

"""
    Plotting.make_pressure_level_bias_plots(
        model_eval::SimOutput.CoupledModelEvaluation,
        file_name::AbstractString,
        short_names;
        pressure_levels = [850.0, 500.0, 250.0],
        season::AbstractString = "ANN",
    )

Save to `file_name` a figure with a row for each variable in `short_names` and a
column for each pressure level in `pressure_levels` (in hPa), with the data
averaged over `season`. Each panel is a bias map beside the zonal means at the
output pressure level nearest to the requested one, which labels the column.
"""
function Plotting.make_pressure_level_bias_plots(
    model_eval::SimOutput.CoupledModelEvaluation,
    file_name::AbstractString,
    short_names;
    pressure_levels = [850.0, 500.0, 250.0],
    season::AbstractString = "ANN",
)
    short_names = filter(
        name -> has_pair(model_eval, name, season; coord_type = "pressure"),
        short_names,
    )
    isempty(short_names) && return nothing
    sim, _ = SimOutput.paired_vars(
        model_eval,
        first(short_names),
        season;
        coord_type = "pressure",
    )
    output_levels = ClimaAnalysis.pressures(sim)
    fig = CairoMakie.Figure()
    for (col, pressure_level) in enumerate(pressure_levels)
        level = argmin(p -> abs(p - pressure_level), output_levels)
        CairoMakie.Label(
            fig[0, col],
            "$(round(Int, level)) hPa";
            tellwidth = false,
            fontsize = 30,
        )
        for (row, short_name) in enumerate(short_names)
            cell = CairoMakie.GridLayout(fig[row, col])
            Plotting.plot_bias_map!(
                cell[1, 1],
                model_eval,
                short_name,
                season;
                pressure_level,
            )
            Plotting.plot_zonal_means!(
                cell[1, 2],
                model_eval,
                short_name,
                season;
                pressure_level,
            )
        end
    end
    CairoMakie.rowgap!(fig.layout, 10)
    CairoMakie.resize_to_layout!(fig)
    CairoMakie.save(file_name, fig)
    return fig
end

"""
    Plotting.make_lat_pressure_bias_plots(
        model_eval::SimOutput.CoupledModelEvaluation,
        file_name::AbstractString,
        short_names;
        season::AbstractString = "ANN",
    )

Save to `file_name` a figure with a latitude–pressure bias plot (see
[`plot_lat_pressure_bias!`](@ref Plotting.plot_lat_pressure_bias!)) for each
variable in `short_names`, averaged over `season`, with at most four plots per
row.
"""
function Plotting.make_lat_pressure_bias_plots(
    model_eval::SimOutput.CoupledModelEvaluation,
    file_name::AbstractString,
    short_names;
    season::AbstractString = "ANN",
)
    short_names = filter(
        name -> has_pair(model_eval, name, season; coord_type = "pressure"),
        short_names,
    )
    isempty(short_names) && return nothing
    num_cols = min(4, length(short_names))
    num_rows = cld(length(short_names), 4)
    fig = CairoMakie.Figure(size = (650 * num_cols, 450 * num_rows))
    for (i, short_name) in enumerate(short_names)
        row, col = fldmod1(i, 4)
        Plotting.plot_lat_pressure_bias!(fig[row, col], model_eval, short_name, season)
    end
    CairoMakie.save(file_name, fig)
    return fig
end
