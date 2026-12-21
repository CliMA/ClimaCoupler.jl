import ClimaAnalysis
import Dates
import Statistics

const SEASONS = ("ANN", "DJF", "MAM", "JJA", "SON")
const VarPair = Tuple{ClimaAnalysis.OutputVar, ClimaAnalysis.OutputVar}
# (short_name, coord_type, season), with coord_type as in ClimaAnalysis.SimDir
const PairKey = Tuple{String, Union{String, Nothing}, String}

"""
    CoupledModelEvaluation

A struct for evaluating the coupled model against observations and comparing
against other models.
"""
struct CoupledModelEvaluation
    """Path to the folder with the diagnostics of the simulation."""
    diagnostics_path::String

    """Number of months at the start of the simulation to remove for the
    comparison."""
    spinup::Int

    """A dictionary mapping `(short_name, coord_type, season)` to the simulation
    and observational data of the variable averaged over the season, or to
    `nothing` if they can't be compared. The simulation and observational data are
    preprocessed."""
    seasonal_pairs::Dict{PairKey, Union{Nothing, VarPair}}
end

"""
    CoupledModelEvaluation(diagnostics_path::AbstractString; spinup::Integer = 3)

Construct a `CoupledModelEvaluation` for the diagnostics in `diagnostics_path`,
leaving out the first `spinup` months of the simulation.
"""
function CoupledModelEvaluation(diagnostics_path::AbstractString; spinup::Integer = 3)
    return CoupledModelEvaluation(
        diagnostics_path,
        spinup,
        Dict{PairKey, Union{Nothing, VarPair}}(),
    )
end

"""
    paired_vars(
        model_eval::CoupledModelEvaluation,
        short_name::AbstractString,
        season::AbstractString;
        coord_type::Union{Nothing, AbstractString} = nothing,
        pressure_level::Union{Nothing, Real} = nothing,
    )

Return the simulation and observational `OutputVar`s of `short_name`,
preprocessed and averaged over `season`, as `(sim, obs)`, or `nothing` if they
can't be compared.

`season` is one of `"ANN"`, `"DJF"`, `"MAM"`, `"JJA"`, and `"SON"`. `coord_type`
is `nothing` for the native coordinates and `"pressure"` for pressure levels. If
`pressure_level` (in hPa) is given, `coord_type` must be `"pressure"`, and the
variables are sliced at the pressure level nearest to it.

See [Preprocessing](@ref) and [Missing data](@ref) for more information.
"""
function paired_vars(
    model_eval::CoupledModelEvaluation,
    short_name::AbstractString,
    season::AbstractString;
    coord_type::Union{Nothing, AbstractString} = nothing,
    pressure_level::Union{Nothing, Real} = nothing,
)
    season in SEASONS || error("season ($season) must be one of $SEASONS")
    coord_type in (nothing, "pressure") ||
        error("coord_type ($coord_type) must be nothing or \"pressure\"")
    isnothing(pressure_level) ||
        coord_type == "pressure" ||
        error("pressure_level ($pressure_level) needs coord_type = \"pressure\"")
    key = (short_name, coord_type, season)
    # Cache all seasons at once, failures as nothing, so a variable loads and warns once
    if !haskey(model_eval.seasonal_pairs, key)
        vars = load_vars(model_eval.diagnostics_path, short_name, coord_type)
        monthly = isnothing(vars) ? nothing : make_monthly_pair(vars...; model_eval.spinup)
        for s in SEASONS
            model_eval.seasonal_pairs[(short_name, coord_type, s)] =
                isnothing(monthly) ? nothing : average_over_season(monthly..., s)
        end
    end
    pair = model_eval.seasonal_pairs[key]
    isnothing(pair) && return nothing
    isnothing(pressure_level) && return pair
    return map(var -> ClimaAnalysis.slice(var; pressure_level), pair)
end

"""
    load_vars(
        diagnostics_path::AbstractString,
        short_name::AbstractString,
        coord_type::Union{Nothing, AbstractString},
    )

Return the monthly simulation and observational `OutputVar`s of `short_name` as
`(sim, obs)`, or `nothing` with a warning if either is missing.

They come from `get_sim_var_dict` and `get_obs_var_dict`, or from
`get_sim_var_in_pfull_dict` and `get_obs_var_in_pfull_dict` if `coord_type` is
`"pressure"`. The observations stay on their own grid.
"""
function load_vars(
    diagnostics_path::AbstractString,
    short_name::AbstractString,
    coord_type::Union{Nothing, AbstractString},
)
    if isnothing(coord_type)
        name = short_name
        sim_vars = get_sim_var_dict(diagnostics_path)
        obs_vars = get_obs_var_dict()
    elseif coord_type == "pressure"
        name = "$short_name on pressure levels"
        sim_vars = get_sim_var_in_pfull_dict(diagnostics_path)
        obs_vars = get_obs_var_in_pfull_dict()
    else
        error("coord_type ($coord_type) must be nothing or \"pressure\"")
    end
    if !haskey(sim_vars, short_name)
        @warn "Skipping $name: no monthly averages in $diagnostics_path"
        return nothing
    end
    if !haskey(obs_vars, short_name)
        @warn "Skipping $name: no observations"
        return nothing
    end
    sim = sim_vars[short_name]()
    obs = obs_vars[short_name](sim.attributes["start_date"])
    return sim, obs
end

"""
    make_monthly_pair(
        sim::ClimaAnalysis.OutputVar,
        obs::ClimaAnalysis.OutputVar;
        spinup::Integer,
    )

Return the monthly simulation and observational `OutputVar`s preprocessed for
comparison as `(sim, obs)`, or `nothing` if they can't be compared.

A list of the preprocessing steps and what happens when data is missing, are in
the "Preprocessing" and "Missing data" sections of the "Leaderboard" page in the
ClimaCoupler documentation.
"""
function make_monthly_pair(
    sim::ClimaAnalysis.OutputVar,
    obs::ClimaAnalysis.OutputVar;
    spinup::Integer,
)
    short_name = ClimaAnalysis.short_name(sim)

    sim_dates = ClimaAnalysis.dates(sim)

    # Remove spinup
    spinup_end = first(sim_dates) + Dates.Month(spinup)
    first_index = findfirst(>=(spinup_end), sim_dates)
    isnothing(first_index) && error(
        "A spinup of $spinup months leaves no month of $short_name, which goes from $(first(sim_dates)) to $(last(sim_dates))",
    )
    sim = ClimaAnalysis.window(sim, "time"; left = first_index, by = ClimaAnalysis.Index())

    # Keep only the months of `sim` that have observations
    sim_dates = ClimaAnalysis.dates(sim)
    obs_dates = ClimaAnalysis.dates(obs)
    first_index = findfirst(>=(first(obs_dates)), sim_dates)
    last_index = findlast(<=(last(obs_dates)), sim_dates)
    if isnothing(first_index) || isnothing(last_index) || first_index > last_index
        @warn "Skipping $short_name: the observations ($(first(obs_dates)) to $(last(obs_dates))) don't overlap the simulation after spinup ($(first(sim_dates)) to $(last(sim_dates)))"
        return nothing
    end
    if first_index > 1 || last_index < length(sim_dates)
        @warn "Comparing $short_name only over the months with observations, $(sim_dates[first_index]) to $(sim_dates[last_index])"
        sim = ClimaAnalysis.window(
            sim,
            "time";
            left = first_index,
            right = last_index,
            by = ClimaAnalysis.Index(),
        )
    end

    if ClimaAnalysis.has_pressure(sim)
        for var in (sim, obs)
            units = ClimaAnalysis.dim_units(var, ClimaAnalysis.pressure_name(var))
            units == "hPa" || error("Pressure of $short_name must be in hPa, not $units")
        end
        # Levels above the top observed level would need extrapolation
        top_observed = minimum(ClimaAnalysis.pressures(obs))
        top_index = findfirst(>(top_observed), ClimaAnalysis.pressures(sim))
        sim = ClimaAnalysis.window(
            sim,
            ClimaAnalysis.pressure_name(sim);
            left = top_index,
            by = ClimaAnalysis.Index(),
        )
    end

    obs = ClimaAnalysis.resampled_as(obs, sim; nan_threshold = 0.5)
    nan = eltype(sim.data)(NaN)
    sim = ClimaAnalysis.remake(sim; data = ifelse.(isnan.(obs.data), nan, sim.data))
    return sim, obs
end

"""
    average_over_season(
        sim::ClimaAnalysis.OutputVar,
        obs::ClimaAnalysis.OutputVar,
        season::AbstractString,
    )

Return the time averages of `sim` and `obs` over the months in `season` as
`(sim, obs)`, or `nothing` if no month of `sim` is in `season`.

`season` is `"ANN"` for all the months, or one of `"DJF"`, `"MAM"`, `"JJA"`, and
`"SON"`. `sim` and `obs` must have the same dates, as they do after
`make_monthly_pair`.
"""
function average_over_season(
    sim::ClimaAnalysis.OutputVar,
    obs::ClimaAnalysis.OutputVar,
    season::AbstractString,
)
    if season != "ANN"
        sim = only(ClimaAnalysis.split_by_season(sim; seasons = (season,)))
        obs = only(ClimaAnalysis.split_by_season(obs; seasons = (season,)))
        isempty(sim) && return nothing
    end
    return ClimaAnalysis.average_time(sim), ClimaAnalysis.average_time(obs)
end

"""
    rmse_variable(model_eval::CoupledModelEvaluation, short_name::AbstractString)

Return the `RMSEVariable` of `short_name` with the global RMSEs of other models
and of the simulation, as the model `"CliMA"`, for each season.

The RMSEs of other models come from [`get_rmse_var_dict`](@ref), and an error is
thrown if it has none for `short_name`. The RMSEs of the simulation are computed
from [`paired_vars`](@ref), and are NaN for seasons that can't be compared.
"""
function rmse_variable(model_eval::CoupledModelEvaluation, short_name::AbstractString)
    rmse_vars = get_rmse_var_dict()
    haskey(rmse_vars, short_name) || error("No RMSEs of other models for $short_name")
    rmse_var = rmse_vars[short_name]
    for season in ClimaAnalysis.category_names(rmse_var)
        pair = paired_vars(model_eval, short_name, season)
        isnothing(pair) || (rmse_var["CliMA", season] = ClimaAnalysis.global_rmse(pair...))
    end
    return rmse_var
end

"""
    write_rmses(
        path::AbstractString,
        model_eval::CoupledModelEvaluation,
        short_names = ["pr", "rsut", "rlut"],
    )

Write the global RMSE of the simulation, and the median and best global RMSE of
the other models, for each variable in `short_names` and each season to the CSV
file `path`.

The columns are `short_name`, `season`, `rmse`, `other_models_median_rmse`,
`other_models_best_rmse`, `n_other_models`, and `units`. The median and best
RMSE are over the other models with an RMSE for that season. RMSEs that can't be
computed are NaN. Variables that can't be compared over the whole year (`"ANN"`)
are left out.
"""
function write_rmses(
    path::AbstractString,
    model_eval::CoupledModelEvaluation,
    short_names = ["pr", "rsut", "rlut"],
)
    short_names =
        filter(name -> !isnothing(paired_vars(model_eval, name, "ANN")), short_names)
    open(path, "w") do io
        println(
            io,
            "short_name,season,rmse,other_models_median_rmse,",
            "other_models_best_rmse,n_other_models,units",
        )
        for short_name in sort(short_names)
            rmse_var = rmse_variable(model_eval, short_name)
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
