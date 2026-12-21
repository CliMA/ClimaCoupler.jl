import ClimaAnalysis
import CairoMakie
import Makie
import ClimaCoupler: Plotting, SimOutput

"""
    Plotting.plot_rmse_boxplot!(
        place::Union{Makie.GridPosition, Makie.GridSubposition},
        model_eval::SimOutput.CoupledModelEvaluation,
        short_name::AbstractString,
    )

Plot a box plot of the global RMSEs of other models for `short_name` in each
season, with the simulation and the best and worst models over the whole year
(`"ANN"`) marked on it, in `place`, with a legend to the right.

An error is thrown if `short_name` can't be compared over the whole year or has
no RMSEs of other models (see [`SimOutput.rmse_variable`](@ref)).
"""
function Plotting.plot_rmse_boxplot!(
    place::Union{Makie.GridPosition, Makie.GridSubposition},
    model_eval::SimOutput.CoupledModelEvaluation,
    short_name::AbstractString,
)
    sim, _ = get_pair(model_eval, short_name, "ANN")
    layout = Makie.GridLayout(place)
    rmse_var = SimOutput.rmse_variable(model_eval, short_name)
    ClimaAnalysis.Visualize.plot_boxplot!(
        layout,
        rmse_var;
        best_and_worst_category_name = "ANN",
        plot_legend = false,
    )
    ax = Makie.content(layout[1, 1])
    CairoMakie.Legend(layout[1, 2], ax; framevisible = false, halign = :left)
    CairoMakie.xlims!(ax, 0.5, length(ClimaAnalysis.category_names(rmse_var)) + 0.5)
    CairoMakie.ylims!(ax; low = 0)
    ax.title = "$(uppercasefirst(variable_name(sim))) ($short_name)"
    ax.ylabel = CairoMakie.rich("Global RMSE (", unit_label(ClimaAnalysis.units(sim)), ")")
    CairoMakie.colsize!(layout, 1, MAP_WIDTH)
    CairoMakie.rowsize!(layout, 1, 250)
    return nothing
end

"""
    Plotting.plot_leaderboard!(
        place::Union{Makie.GridPosition, Makie.GridSubposition},
        model_eval::SimOutput.CoupledModelEvaluation,
        short_names,
    )

Plot a heatmap of the global RMSEs of the simulation and of the best model over
the whole year (`"ANN"`) for each variable in `short_names` and each season, in
`place`, with a colorbar to the right. The RMSEs of each variable are divided by
its median RMSE (see `ClimaAnalysis.Visualize.plot_leaderboard!`).

An error is thrown if a variable can't be compared over the whole year or has no
RMSEs of other models (see [`SimOutput.rmse_variable`](@ref)).
"""
function Plotting.plot_leaderboard!(
    place::Union{Makie.GridPosition, Makie.GridSubposition},
    model_eval::SimOutput.CoupledModelEvaluation,
    short_names,
)
    foreach(short_name -> get_pair(model_eval, short_name, "ANN"), short_names)
    layout = Makie.GridLayout(place)
    rmse_vars =
        [SimOutput.rmse_variable(model_eval, short_name) for short_name in short_names]
    ClimaAnalysis.Visualize.plot_leaderboard!(
        layout,
        rmse_vars...;
        best_category_name = "ANN",
    )
    # Square heatmap cells, beside a left-aligned colorbar
    for ax in Makie.contents(layout[1, 1])
        ax.aspect = nothing
    end
    Makie.content(layout[1, 2]).halign = :left
    CairoMakie.colsize!(layout, 1, MAP_WIDTH)
    CairoMakie.rowsize!(layout, 1, 60 * length(short_names))
    return nothing
end

"""
    Plotting.make_leaderboard_plot(
        model_eval::SimOutput.CoupledModelEvaluation,
        file_name::AbstractString,
        short_names = ["pr", "rsut", "rlut"],
    )

Save to `file_name` a figure with an RMSE box plot for each variable in
`short_names` (see [`plot_rmse_boxplot!`](@ref Plotting.plot_rmse_boxplot!)),
and the heatmap of all of them below (see [`plot_leaderboard!`](@ref
Plotting.plot_leaderboard!)).

Variables that can't be compared over the whole year (`"ANN"`) are left out, and
an error is thrown if a variable has no RMSEs of other models.
"""
function Plotting.make_leaderboard_plot(
    model_eval::SimOutput.CoupledModelEvaluation,
    file_name::AbstractString,
    short_names = ["pr", "rsut", "rlut"],
)
    short_names = filter(name -> has_pair(model_eval, name, "ANN"), short_names)
    isempty(short_names) && return nothing
    fig = CairoMakie.Figure(; fontsize = 20)
    # Left-aligned, so that the plots line up whatever the width of their legends
    for (row, short_name) in enumerate(short_names)
        boxplot_layout = CairoMakie.GridLayout(fig[row, 1]; halign = :left)
        Plotting.plot_rmse_boxplot!(boxplot_layout[1, 1], model_eval, short_name)
    end
    heatmap_layout = CairoMakie.GridLayout(fig[length(short_names) + 1, 1]; halign = :left)
    Plotting.plot_leaderboard!(heatmap_layout[1, 1], model_eval, short_names)
    CairoMakie.rowgap!(fig.layout, 10)
    CairoMakie.resize_to_layout!(fig)
    CairoMakie.save(file_name, fig)
    return fig
end
