import ClimaComms
import ClimaCore as CC
import ClimaDiagnostics as CD
import ClimaCoupler: Interfacer, TimeManager, Utilities
import Dates

export diagnostics_setup, get_reduction, refresh_restart_diagnostics!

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

#### Restart: first instantaneous records

"""
    refresh_restart_diagnostics!(cs::Interfacer.CoupledSimulation)

Recompute the instantaneous diagnostics of a restarted run at its start time
and overwrite the records written for that time.

`ClimaDiagnostics.DiagnosticsHandler` evaluates every diagnostic when it is
constructed and writes the instantaneous (non-reduced) ones as their first
record. The component integrators and the coupler diagnostics handler are
constructed before [`Checkpointer.restart!`](@ref) restores the checkpointed
state, so those first records hold the initial condition of the configuration,
not the restored state. Call this after the restart and after any cache update
that follows it: each instantaneous diagnostic of each component integrator
(see `diagnostics_handlers`) and of `cs.diags_handler` is recomputed from the
current state, cache, and time and written in place of its first record, so the
output keeps one record per time. Time-reduced diagnostics are left alone:
their accumulators start empty and the construction-time evaluation does not
enter them.
"""
function refresh_restart_diagnostics!(cs::Interfacer.CoupledSimulation)
    for sim in cs.model_sims
        hasproperty(sim, :integrator) || continue
        integrator = sim.integrator
        for handler in diagnostics_handlers(integrator)
            refresh_instantaneous_records!(
                handler,
                integrator.u,
                integrator.p,
                integrator.t,
            )
        end
    end
    isnothing(cs.diags_handler) ||
        refresh_instantaneous_records!(cs.diags_handler, cs.fields, nothing, cs.t[])
    return nothing
end

"""
    diagnostics_handlers(integrator)

Return the `ClimaDiagnostics.DiagnosticsHandler`s attached to `integrator`, i.e.
those captured by the callbacks added by
`ClimaDiagnostics.IntegratorWithDiagnostics` (`DiagnosticsCallback`). Return an
empty vector when `integrator` has no discrete callbacks.
"""
function diagnostics_handlers(integrator)
    handlers = CD.DiagnosticsHandler[]
    (
        hasproperty(integrator, :callback) &&
        hasproperty(integrator.callback, :discrete_callbacks)
    ) || return handlers
    for callback in integrator.callback.discrete_callbacks
        hasproperty(callback, :affect!) || continue
        affect! = callback.affect!
        hasproperty(affect!, :diagnostics_handler) || continue
        handler = affect!.diagnostics_handler
        handler isa CD.DiagnosticsHandler && push!(handlers, handler)
    end
    return handlers
end

"""
    refresh_instantaneous_records!(handler::CD.DiagnosticsHandler, u, p, t)

For every instantaneous diagnostic of `handler`, recompute its value from
`(u, p, t)` into the handler storage and overwrite the record its writer holds
for time `t` (`overwrite_record!`).

Pressure-level diagnostics interpolate on the pressure field of their
`RealPressureLevelsMethod`, which refreshes its interpolation weights only when
the time changes. The weights computed at construction belong to the initial
pressure, so each distinct pressure interpolator is force-updated from the
restored pressure before the diagnostics are recomputed at the same `t`.
"""
function refresh_instantaneous_records!(handler::CD.DiagnosticsHandler, u, p, t)
    updated = IdDict{Any, Nothing}()
    for diag_index in handler.scheduled_diagnostics_keys
        diag = handler.scheduled_diagnostics[diag_index]
        isnothing(diag.reduction_time_func) || continue
        writer = diag.output_writer
        if writer isa CD.Writers.NetCDFWriter &&
           writer.z_sampling_method isa CD.Writers.RealPressureLevelsMethod
            pfull_intp = writer.z_sampling_method.pfull_intp
            if !haskey(updated, pfull_intp)
                CD.Interpolators.force_update!(pfull_intp, t)
                updated[pfull_intp] = nothing
            end
        end
        storage = handler.storage[diag_index]
        CD.compute_field!(storage, diag, u, p, t)
        overwrite_record!(writer, storage, diag, u, p, t)
    end
    return nothing
end

"""
    overwrite_record!(writer, field, diagnostic, u, p, t)

Replace the record of `diagnostic` for time `t` in `writer` with `field`.

The NetCDF writer appends a record on every write, so its method interpolates
`field` as `ClimaDiagnostics` does and writes it into the last record, which
must be at `t`. The fallback runs `interpolate_field!` on non-point spaces (a
no-op for `AbstractWriter` unless overridden) and calls `write_field!`, which
replaces the record for writers that key records by time (`DictWriter`,
`HDF5Writer`) and does nothing for `DummyWriter`.
"""
function overwrite_record!(writer, field, diagnostic, u, p, t)
    axes(field) isa Union{CC.Spaces.PointSpace, CC.Spaces.MultiPointSpace} ||
        CD.Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
    CD.Writers.write_field!(writer, field, diagnostic, u, p, t, t)
    return nothing
end

function overwrite_record!(writer::CD.Writers.NetCDFWriter, field, diagnostic, u, p, t)
    # Interpolation is collective, so every rank participates; only root writes.
    space = axes(field)
    point_space = space isa Union{CC.Spaces.PointSpace, CC.Spaces.MultiPointSpace}
    if point_space
        ClimaComms.iamroot(ClimaComms.context(field)) &&
            (writer.preallocated_output_arrays[diagnostic] = copy(parent(field)))
    else
        CD.Writers.interpolate_field!(writer, field, diagnostic, u, p, t)
    end
    ClimaComms.iamroot(ClimaComms.context(field)) || return nothing

    values = writer.preallocated_output_arrays[diagnostic]
    ClimaComms.device(field) isa ClimaComms.CUDADevice && (values = Array(values))
    space isa CC.Spaces.PointSpace && (values = values[])
    space isa CC.Spaces.MultiPointSpace && (values = vec(values))

    suffix =
        writer.z_sampling_method isa CD.Writers.RealPressureLevelsMethod ? "_pressure" : ""
    output_path = joinpath(
        writer.output_dir,
        "$(CD.ScheduledDiagnostics.output_short_name(diagnostic))$(suffix).nc",
    )
    haskey(writer.open_files, output_path) ||
        error("No open NetCDF file $output_path to overwrite at t = $t")
    nc = writer.open_files[output_path]
    v = nc[diagnostic.variable.short_name]
    n_records = size(v, 1)
    n_records >= 1 && nc["time"].var[n_records] == float(t) ||
        error("Last record of $output_path is not at t = $(float(t)); cannot overwrite it")
    colons = ntuple(_ -> Colon(), ndims(v) - 1)
    v[n_records, colons...] = values
    push!(writer.unsynced_datasets, nc)
    return nothing
end
