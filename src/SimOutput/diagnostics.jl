import ClimaDiagnostics as CD
import ClimaCoupler: Interfacer, TimeManager, Utilities
import Dates

export diagnostics_setup, get_reduction

"""
    get_reduction(::Val{:instantaneous}) = nothing
    get_reduction(::Val{:average}) = (+)
    get_reduction(::Val{:max}) = max
    get_reduction(::Val{:min}) = min

Helper that maps a reduction-type symbol to the `reduction_time_func` expected by
`ClimaDiagnostics.ScheduledDiagnostic`.
"""
get_reduction(::Val{:instantaneous}) = nothing
get_reduction(::Val{:average}) = (+)
get_reduction(::Val{:max}) = max
get_reduction(::Val{:min}) = min
get_reduction(val) = error(
    "Diagnostic reduction $val not supported. " *
    "Supported reductions are: `:instantaneous`, `:average`, `:max`, `:min`.",
)

#### Diagnostics orchestration and setup functions

"""
    CD.orchestrate_diagnostics(cs::CoupledSimulation)

Compute and output coupled diagnostics.
"""
function CD.orchestrate_diagnostics(cs::Interfacer.CoupledSimulation)
    ## wrap the current CoupledSimulation fields and time in a NamedTuple to match the ClimaDiagnostics interface
    cs_nt = (; u = cs.fields, p = nothing, t = cs.t[], step = round(cs.t[] / cs.Δt_cpl))
    !isnothing(cs.diags_handler) && CD.orchestrate_diagnostics(cs_nt, cs.diags_handler)
    return nothing
end

"""
    Interfacer.reinitialize_diagnostics!(cs::CoupledSimulation)

Compute the instantaneous diagnostics of the component models and the coupler
from their current states and caches, and replace their first output.

The first output is written when the diagnostics are set up, before a checkpoint
is restored and before the initial exchange. Call this after both and before the
first step.
"""
function Interfacer.reinitialize_diagnostics!(cs::Interfacer.CoupledSimulation)
    foreach(Interfacer.reinitialize_diagnostics!, cs.model_sims)
    isnothing(cs.diags_handler) ||
        CD.reinitialize!(cs.diags_handler, cs.fields, nothing, cs.t[])
    return nothing
end

"""
    diagnostics_setup(fields, output_dir, start_date, t_start,
                      coupler_diagnostics_period, coupled_dt;
                      reduction = :average)

Set up the default diagnostics for an AMIP simulation, using ClimaDiagnostics.
The diagnostics are saved to NetCDF files. They are the turbulent energy
fluxes, the screen-level (2 m) specific humidity `huss`, and the land, ocean,
and sea-ice area fractions.

`coupler_diagnostics_period` is a `Dates.Period` controlling the output cadence
of the turbulent energy flux, `huss`, and ocean/ice fraction diagnostics.

`reduction` controls the temporal reduction applied to the turbulent energy
flux and `huss` diagnostics. Supported values are `:average` (default),
`:instantaneous`, `:max`, and `:min` (see `get_reduction`). Area fraction
diagnostics are always output instantaneously.

Return a DiagnosticsHandler object to coordinate the diagnostics.
"""
function diagnostics_setup(
    fields,
    output_dir,
    start_date,
    t_start,
    coupler_diagnostics_period,
    coupled_dt;
    reduction::Symbol = :average,
)
    # Create a list to hold the scheduled diagnostics
    scheduled_diags = []

    # Create output writer (shared across all diagnostics since they all live on the boundary space)
    boundary_space = axes(fields.F_lh)
    global_attribs = Utilities.diagnostics_global_attribs(start_date)
    netcdf_writer =
        CD.Writers.NetCDFWriter(boundary_space, output_dir; start_date, global_attribs)

    #### Turbulent energy fluxes diagnostic

    # Create the diagnostic for turbulent energy fluxes
    F_turb_energy_diag = CD.DiagnosticVariable(;
        short_name = "F_turb_energy",
        long_name = "Turbulent energy fluxes",
        standard_name = "F_turb_energy",
        units = "W m^-2",
        comments = "Turbulent energy fluxes are calculated as the sum of sensible and latent heat fluxes,
                    weighted by surface simulation area.",
        compute! = (out, state, cache, time) -> begin
            if isnothing(out)
                return state.F_sh .+ state.F_lh
            else
                out .= state.F_sh .+ state.F_lh
            end
        end,
    )

    # Schedule diagnostics to compute at every step and output at the configured period.
    # All schedules here are seeded with t_start so that a restarted simulation
    # stays on the same calendar boundaries as the original run (see
    # TimeManager.calendar_dt_schedule). Schedules are stateful, so each diagnostic
    # gets fresh instances.
    reduction_time_func = get_reduction(Val(reduction))
    # `pre_output_hook!` is only needed to finalize the running mean for `:average`;
    # all other reductions don't require post-processing.
    pre_output_hook! = reduction == :average ? CD.average_pre_output_hook! : nothing
    schedule_reduced_diag(var) = CD.ScheduledDiagnostic(
        variable = var,
        output_writer = netcdf_writer,
        reduction_time_func = reduction_time_func,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = TimeManager.calendar_dt_schedule(
            coupler_diagnostics_period,
            start_date,
            t_start,
        ),
        pre_output_hook! = pre_output_hook!,
    )

    push!(scheduled_diags, schedule_reduced_diag(F_turb_energy_diag))

    #### Screen-level specific humidity diagnostic

    huss_diag = CD.DiagnosticVariable(;
        short_name = "huss",
        long_name = "Near-Surface Specific Humidity",
        standard_name = "specific_humidity",
        units = "kg kg^-1",
        comments = "Specific humidity 2 m above the apparent sink for heat, " *
                   "from the Monin-Obukhov profiles of each surface, area-weighted.",
        compute! = (out, state, cache, time) -> begin
            if isnothing(out)
                return copy(state.q_2m)
            else
                out .= state.q_2m
            end
        end,
    )
    push!(scheduled_diags, schedule_reduced_diag(huss_diag))

    #### Land area fraction diagnostic (only at beginning of the simulation since it's static)

    # Create the diagnostic for land fraction
    land_fraction_diag = CD.DiagnosticVariable(;
        short_name = "sftlf",
        long_name = "Percentage of the Grid Cell Occupied by Land (Including Lakes)",
        standard_name = "land_area_fraction",
        units = "%",
        comments = "Percentage of each grid cell that is land",
        compute! = (out, state, cache, time) -> begin
            if isnothing(out)
                return 100 .* state.land_area_fraction
            else
                out .= 100 .* state.land_area_fraction
            end
        end,
    )

    # Schedule the land fraction to save and output at the first step only
    compute_sched = TimeManager.OnceSchedule()
    output_sched = TimeManager.OnceSchedule()
    land_fraction_diag_sched = CD.ScheduledDiagnostic(
        variable = land_fraction_diag,
        output_writer = netcdf_writer,
        compute_schedule_func = compute_sched,
        output_schedule_func = output_sched,
    )

    push!(scheduled_diags, land_fraction_diag_sched)

    #### Ocean area fraction diagnostic

    # Create the diagnostic for ocean fraction
    ocean_fraction_diag = CD.DiagnosticVariable(;
        short_name = "sftof",
        long_name = "Sea Area Percentage",
        standard_name = "sea_area_fraction",
        units = "%",
        comments = "Percentage of each grid cell that is ocean",
        compute! = (out, state, cache, time) -> begin
            if isnothing(out)
                return 100 .* state.ocean_area_fraction
            else
                out .= 100 .* state.ocean_area_fraction
            end
        end,
    )

    # Schedule the ocean fraction to save and output at diagnostic frequency
    # since it can change in time with evolving sea ice
    compute_sched =
        TimeManager.calendar_dt_schedule(coupler_diagnostics_period, start_date, t_start)
    output_sched =
        TimeManager.calendar_dt_schedule(coupler_diagnostics_period, start_date, t_start)
    ocean_fraction_diag_sched = CD.ScheduledDiagnostic(
        variable = ocean_fraction_diag,
        output_writer = netcdf_writer,
        compute_schedule_func = compute_sched,
        output_schedule_func = output_sched,
    )

    push!(scheduled_diags, ocean_fraction_diag_sched)

    #### Ice area fraction diagnostic

    # Create the diagnostic for ice fraction
    ice_fraction_diag = CD.DiagnosticVariable(;
        short_name = "siconca",
        long_name = "Sea-Ice Area Percentage (Atmospheric Grid)",  # technically this is on the exchange grid, but this was the closest CMIP standard name
        standard_name = "sea_ice_area_fraction",
        units = "%",
        comments = "Percentage of each grid cell that is ice",
        compute! = (out, state, cache, time) -> begin
            if isnothing(out)
                return 100 .* state.ice_area_fraction
            else
                out .= 100 .* state.ice_area_fraction
            end
        end,
    )

    # Schedule the ice fraction to save and output at diagnostic frequency
    compute_sched =
        TimeManager.calendar_dt_schedule(coupler_diagnostics_period, start_date, t_start)
    output_sched =
        TimeManager.calendar_dt_schedule(coupler_diagnostics_period, start_date, t_start)
    ice_fraction_diag_sched = CD.ScheduledDiagnostic(
        variable = ice_fraction_diag,
        output_writer = netcdf_writer,
        compute_schedule_func = compute_sched,
        output_schedule_func = output_sched,
    )

    push!(scheduled_diags, ice_fraction_diag_sched)

    # Create the diagnostics handler containing the scheduled diagnostics
    diags_handler =
        CD.DiagnosticsHandler(scheduled_diags, fields, nothing, t_start, dt = coupled_dt)

    return diags_handler
end
