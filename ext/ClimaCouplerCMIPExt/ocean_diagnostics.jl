import Dates

"""
    to_clock_interval(interval, clock_time)

Convert `interval` to a type compatible with the model clock's time representation.

- If `clock_time` is a `Float64` (seconds-based clock) and `interval` is a
  `Dates.FixedPeriod`, the interval is converted to seconds (`Float64`).
- If `clock_time` is a `Dates.DateTime` and `interval` is a `Dates.Period`,
  the interval is returned unchanged.
- If `clock_time` is a `Float64` and `interval` is already a `Real`, it is
  returned as `Float64`.
- Variable-length periods (`Dates.Month`, `Dates.Year`) cannot be converted to
  seconds and will throw an error when `clock_time` is a `Float64`.

This lets callers always pass human-readable `Dates.Period` values (e.g.
`Dates.Day(1)`) and have the correct type resolved at runtime based on the
model clock.
"""
to_clock_interval(interval::Dates.FixedPeriod, ::Float64) = Dates.toms(interval) / 1000.0
to_clock_interval(interval::Dates.Period, ::Float64) = error(
    "Cannot convert a $(typeof(interval)) to Float64 seconds: month and year " *
    "lengths are variable. Use a fixed period (Day, Hour, Minute, Second) " *
    "or pass the interval directly in seconds.",
)
to_clock_interval(interval::Dates.Period, ::Dates.DateTime) = interval
to_clock_interval(interval::Real, ::Float64) = Float64(interval)
to_clock_interval(interval::Real, ::Dates.DateTime) = error(
    "Cannot use a numeric (seconds) interval with a DateTime clock. " *
    "Pass a Dates.Period instead.",
)

"""
    diagnostic_schedule(mode, interval)

Return an Oceananigans output schedule corresponding to `mode`:
- `:average` → `OC.AveragedTimeInterval(interval)`
- `:instantaneous` → `OC.TimeInterval(interval)`

Throws for any other value.
"""
function diagnostic_schedule(mode::Symbol, interval)
    if mode === :average
        return OC.AveragedTimeInterval(interval)
    elseif mode === :instantaneous
        return OC.TimeInterval(interval)
    else
        error("Unknown diagnostic mode `$(mode)`. Expected `:average` or `:instantaneous`.")
    end
end

# The explicit surface momentum flux τ plus the implicit coefficient λ times the top-cell
# velocity u
@inline surface_momentum_flux(i, j, k, grid, τ, λ, u) =
    @inbounds τ[i, j, 1] + λ[i, j, 1] * u[i, j, size(grid, 3)]

"""
    add_ocean_diagnostics!(ocean_sim::OceananigansSimulation;
                           output_dir = joinpath("output_active", "clima_ocean"),
                           interval = Dates.Day(1),
                           interval_3d = interval,
                           mode = :average,
                           filename_prefix = "ocean")

Attach output writers to the underlying Oceananigans simulation inside an `OceananigansSimulation`.
Two writers are added to `ocean_sim.ocean.output_writers`, both with the same `mode`:

1. **Surface diagnostics** (`<prefix>_surface.jld2`), every `interval`: 2D fields —
   SST, SSS, SSH, surface velocities, squared surface fields for variance, surface momentum/heat/freshwater fluxes.
2. **3D field diagnostics** (`<prefix>_fields.jld2`), every `interval_3d`: full 3D temperature, salinity, velocity
   (and TKE if a `:e` tracer is present).

Each writer starts a new part file (`_part2`, `_part3`, …) once its file reaches 2 GiB.

`mode` selects the reduction:
- `:average` uses `Oceananigans.AveragedTimeInterval` (time-averaged fields).
- `:instantaneous` uses `Oceananigans.TimeInterval` (snapshots).

`interval` and `interval_3d` accept either a `Dates.Period` or a `Real` number of seconds.
The value is automatically converted to match the model clock's time type via [`to_clock_interval`](@ref):
a `Dates.Period` is converted to seconds for Float64 clocks, or kept as-is for DateTime clocks.

!!! note
    `tauuo`, `tauvo`, `hfds`, and `wfo` here are the *combined* surface fluxes on the ocean (atmosphere + sea-ice contributions),
    not the atmosphere-only contribution, and `hfds` is split into the shortwave absorbed below the surface and the rest.
    Sensible/latent heat (`hfss`/`hfls`) are not stored as standalone fields in CMIP — they are folded into `oc_flux_T` inside `update_turbulent_fluxes!` — and are therefore omitted.
"""
function add_ocean_diagnostics!(
    ocean_sim::OceananigansSimulation;
    output_dir = joinpath("output_active", "clima_ocean"),
    interval = Dates.Day(1),
    interval_3d = interval,
    mode = :average,
    filename_prefix = "ocean",
)
    ocean = ocean_sim.ocean
    Nz = size(ocean.model.grid, 3)
    clock_time = ocean.model.clock.time
    resolved_interval = to_clock_interval(interval, clock_time)

    T, S = ocean.model.tracers.T, ocean.model.tracers.S
    u, v, w = ocean.model.velocities
    η = ocean.model.free_surface.displacement

    JT = ocean_sim.surface_forcing.T
    Js = ocean_sim.surface_forcing.S
    Jʷ = ocean_sim.surface_forcing.η
    Jˢʷ = ocean_sim.surface_forcing.shortwave

    # Each computed field gets its own FieldStatus, seeded with the clock time so the status
    # holds the clock's time type
    computed_field_status() = OC.Fields.FieldStatus(clock_time)

    (; u_coefficient, v_coefficient) = ocean_sim.surface_forcing
    grid = ocean.model.grid
    τx = OC.Field(
        OC.KernelFunctionOperation{OC.Face, OC.Center, Nothing}(
            surface_momentum_flux,
            grid,
            ocean_sim.surface_forcing.u,
            u_coefficient,
            u,
        );
        status = computed_field_status(),
    )
    τy = OC.Field(
        OC.KernelFunctionOperation{OC.Center, OC.Face, Nothing}(
            surface_momentum_flux,
            grid,
            ocean_sim.surface_forcing.v,
            v_coefficient,
            v,
        );
        status = computed_field_status(),
    )

    surface_indices = (:, :, Nz)
    sea_surface_temperature = OC.Field(T; indices = surface_indices)
    sea_surface_salinity = OC.Field(S; indices = surface_indices)
    sea_surface_zonal_velocity = OC.Field(u; indices = surface_indices)
    sea_surface_meridional_velocity = OC.Field(v; indices = surface_indices)
    sea_surface_temperature_squared =
        OC.Field(T * T; indices = surface_indices, status = computed_field_status())
    sea_surface_salinity_squared =
        OC.Field(S * S; indices = surface_indices, status = computed_field_status())
    sea_surface_height_squared = OC.Field(η * η; status = computed_field_status())

    surface_outputs = Dict{Symbol, Any}(
        :sea_surface_temperature => sea_surface_temperature,
        :sea_surface_salinity => sea_surface_salinity,
        :sea_surface_height => η,
        :sea_surface_zonal_velocity => sea_surface_zonal_velocity,
        :sea_surface_meridional_velocity => sea_surface_meridional_velocity,
        :sea_surface_temperature_squared => sea_surface_temperature_squared,
        :sea_surface_salinity_squared => sea_surface_salinity_squared,
        :sea_surface_height_squared => sea_surface_height_squared,
        :zonal_wind_stress => τx,
        :meridional_wind_stress => τy,
        :surface_heat_flux => JT,
        :surface_salinity_flux => Js,
        :surface_freshwater_flux => Jʷ,
        :surface_shortwave_heat_flux => Jˢʷ,
    )

    schedule = diagnostic_schedule(mode, resolved_interval)

    ocean.output_writers[:surface_diagnostics] = OC.JLD2Writer(
        ocean.model,
        surface_outputs;
        schedule,
        filename = joinpath(output_dir, filename_prefix * "_surface"),
        file_splitting = OC.FileSizeLimit(2OC.Units.GiB),
        overwrite_files = true,
    )

    field_outputs = Dict{Symbol, Any}(
        :temperature => T,
        :salinity => S,
        :zonal_velocity => u,
        :meridional_velocity => v,
        :vertical_velocity => w,
    )

    if haskey(ocean.model.tracers, :e)
        field_outputs[:turbulent_kinetic_energy] = ocean.model.tracers.e
    end

    ocean.output_writers[:field_diagnostics] = OC.JLD2Writer(
        ocean.model,
        field_outputs;
        schedule = diagnostic_schedule(mode, to_clock_interval(interval_3d, clock_time)),
        filename = joinpath(output_dir, filename_prefix * "_fields"),
        file_splitting = OC.FileSizeLimit(2OC.Units.GiB),
        overwrite_files = true,
    )

    @info "Ocean diagnostics attached:" *
          " surface ($(length(surface_outputs)) fields, $mode, every $interval)," *
          " 3D ($(length(field_outputs)) fields, $mode, every $interval_3d)"

    return nothing
end
