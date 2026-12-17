"""
    FluxCalculator

This modules contains abstract types and functions to calculate surface fluxes in the coupler,
or to call flux calculating functions from the component models.
"""
module FluxCalculator

import LazyBroadcast: @lazy
import StaticArrays
import SurfaceFluxes as SF
import SurfaceFluxes.Parameters as SFP
import Thermodynamics as TD
import Thermodynamics.Parameters as TDP
import ClimaCore as CC
import NVTX
import ..Interfacer, ..Utilities

export turbulent_fluxes!,
    get_surface_params,
    update_turbulent_fluxes!,
    compute_surface_fluxes!,
    ocean_seaice_fluxes!,
    FluxAccumulator,
    accumulate!,
    accumulate_coupler_fields!,
    push_and_reset!,
    push_ready_accumulators!,
    reset!

function turbulent_fluxes!(cs::Interfacer.CoupledSimulation; slow_frozen::Bool = false)
    turbulent_fluxes!(
        cs.fields,
        cs.model_sims,
        cs.thermo_params,
        cs.flux_accumulators;
        slow_frozen,
    )
    push_ready_accumulators!(
        cs.model_sims,
        cs.flux_accumulators,
        cs.t[] + cs.Δt_cpl;
        slow_frozen,
    )
    return nothing
end

"""
    turbulent_fluxes!(cs::CoupledSimulation; slow_frozen = false)
    turbulent_fluxes!(fields, model_sims, thermo_params, flux_accumulators = (;); slow_frozen = false)

Compute turbulent fluxes and screen-level temperature (`T_2m`) and vapor specific
humidity (`q_2m`), storing the results in `fields` as area-weighted sums.

Implicit-flux surfaces (which compute fluxes in their own `step!`) add their
screen-level values here via [`add_screen_level_values!`](@ref).

For any surface present in `flux_accumulators`, the per-surface flux is added to
that surface's `FluxAccumulator` instead of being pushed directly to the surface
via `update_turbulent_fluxes!`. The area-weighted combined `cs.fields.F_*` fields
(which the atmosphere reads) are updated every call regardless.

Args:
- `csf`: [Field of NamedTuple] containing coupler fields.
- `model_sims`: [NamedTuple] containing `AbstractComponentSimulation`s.
- `thermo_params`: [TD.Parameters.ThermodynamicsParameters] the thermodynamic parameters.
- `flux_accumulators`: [NamedTuple] of `FluxAccumulator`s keyed by surface
    simulation name (the same keys as `model_sims`). Entries are only present
    for slow explicit surfaces; the default empty NamedTuple disables
    accumulation entirely.

(NB: Radiation surface fluxes are calculated by the atmosphere.)
"""
function turbulent_fluxes!(
    csf,
    model_sims,
    thermo_params,
    flux_accumulators = (;);
    slow_frozen::Bool = false,
)
    atmos_sim = model_sims.atmos_sim
    flux_names = (:F_turb_ρτxz, :F_turb_ρτyz, :F_lh, :F_sh, :F_turb_moisture, :T_2m, :q_2m)
    cache_names = map(Interfacer.slow_cache_name, flux_names)

    # Reset the coupler fields will compute. We need to do this because we will compute
    # area-weighted averages
    for p in flux_names
        fill!(getproperty(csf, p), 0)
    end

    # Under `overlap_slow_surfaces`, the overlapped surfaces go first, into the zeroed
    # fields, so that their share can be cached, and restored while their step is in flight.
    have_cache = all(q -> hasproperty(csf, q), cache_names)
    if slow_frozen
        for (p, q) in zip(flux_names, cache_names)
            getproperty(csf, p) .= getproperty(csf, q)
        end
    elseif have_cache
        for (name, sim) in pairs(model_sims)
            sim isa Interfacer.AbstractImplicitFluxSimulation && continue
            Interfacer.is_overlapped(sim) || continue
            accumulator = get(flux_accumulators, name, nothing)
            compute_surface_fluxes!(csf, sim, atmos_sim, thermo_params, accumulator)
        end
        for (p, q) in zip(flux_names, cache_names)
            getproperty(csf, q) .= getproperty(csf, p)
        end
    end

    # Compute the surface fluxes for each surface model and add them to `csf`.
    for (name, sim) in pairs(model_sims)
        # If the simulation is an implicit flux simulation, the fluxes are computed in the
        # component model's `step!` function, so we only add its screen-level values here.
        # They were evaluated right after its last step (see `step_model_sims!`) from the
        # flux solves of that step, which used the atmospheric state of the previous
        # exchange; the surfaces computed below use the current state.
        if sim isa Interfacer.AbstractImplicitFluxSimulation
            add_screen_level_values!(csf, sim)
            continue
        end
        have_cache && Interfacer.is_overlapped(sim) && continue
        # `accumulator` is `nothing` for fast surfaces (and for atmos, which is
        # also iterated but whose `compute_surface_fluxes!` is a no-op).
        accumulator = get(flux_accumulators, name, nothing)
        compute_surface_fluxes!(csf, sim, atmos_sim, thermo_params, accumulator)
    end
    return nothing
end

"""
    SCREEN_HEIGHT

Conventional 2 m screen height [m] above the apparent sink for heat (`d + z0h`)
for near-surface air temperature and humidity diagnostics.
"""
const SCREEN_HEIGHT = 2

# Conventional 10 m anemometer height [m] above the apparent sink for momentum,
# passed to `SurfaceFluxes.screen_level_values` (whose wind output is unused).
const ANEMOMETER_HEIGHT = 10

"""
    add_screen_level_values!(csf, area_fraction, T_2m, q_2m)
    add_screen_level_values!(csf, sim)

Add the air temperature `T_2m` [K] and vapor specific humidity `q_2m` [kg/kg] at
`SCREEN_HEIGHT` above the apparent sink for heat to `csf.T_2m` and `csf.q_2m`,
weighted by `area_fraction`.

Each implicit flux simulation, whose fluxes the component model computes in its
`step!`, defines the two-argument method, which adds its area-weighted values.
"""
function add_screen_level_values!(csf, area_fraction, T_2m, q_2m)
    # Multiplying by `area_fraction` is not sufficient because the values may
    # be NaN where the area fraction is zero.
    @. csf.T_2m += ifelse(iszero(area_fraction), zero(csf.T_2m), T_2m * area_fraction)
    @. csf.q_2m += ifelse(iszero(area_fraction), zero(csf.q_2m), q_2m * area_fraction)
    return nothing
end

"""
    FluxAccumulator{F, D}

Time-accumulator for the fluxes between a surface model and the atmosphere,
used for slow surfaces (having `dt > Δt_cpl`) whose fluxes are computed explicitly.
The `F_*` fields hold the running sum of per-surface (not area-weighted) turbulent fluxes
computed at each coupling step, and `coupler_fields` holds the running sum of the coupler
fields the surface declares in `FieldExchanger.accumulated_coupler_fields` (radiative and
precipitation fluxes, and for some surfaces the near-surface atmospheric state).

`n_steps` counts the coupling steps in the turbulent-flux sum and `n_coupler_steps` those
in the coupler-field sum; they differ while an overlapped surface's step is in flight.

Used by `turbulent_fluxes!` to push the time-averaged flux to a
slow surface just before it steps. Allocated only for slow explicit
surfaces; fast surfaces and implicit-flux surfaces do not have an accumulator.
"""
struct FluxAccumulator{F <: CC.Fields.Field, D <: NamedTuple}
    F_lh::F
    F_sh::F
    F_turb_moisture::F
    F_turb_ρτxz::F
    F_turb_ρτyz::F
    coupler_fields::D
    n_steps::Base.RefValue{Int}
    n_coupler_steps::Base.RefValue{Int}
end

"""
    FluxAccumulator(boundary_space, field_names = ())

Construct a zero-initialized `FluxAccumulator` whose fields live on the coupler
boundary space (no regridding is needed during accumulation).

`field_names` are the coupler field names read in `update_sim!` to time-average, not the
turbulent fluxes in `F_*`.
"""
function FluxAccumulator(boundary_space, field_names = ())
    coupler_fields = NamedTuple{Tuple(field_names)}(
        Tuple(CC.Fields.zeros(boundary_space) for _ in field_names),
    )
    return FluxAccumulator(
        CC.Fields.zeros(boundary_space),
        CC.Fields.zeros(boundary_space),
        CC.Fields.zeros(boundary_space),
        CC.Fields.zeros(boundary_space),
        CC.Fields.zeros(boundary_space),
        coupler_fields,
        Ref(0),
        Ref(0),
    )
end

"""
    accumulate_coupler_fields!(acc::FluxAccumulator, csf)

Add each declared coupler field in `csf` into the accumulator. Called from
`FieldExchanger.update_model_sims!`, once per coupling step alongside `accumulate!`.
Increments `n_coupler_steps`, which is this sum's own divisor.
"""
function accumulate_coupler_fields!(acc::FluxAccumulator, csf)
    names = keys(acc.coupler_fields)
    add_fields!(values(acc.coupler_fields), map(name -> getproperty(csf, name), names))
    acc.n_coupler_steps[] += 1
    return nothing
end

"""
    accumulate!(acc::FluxAccumulator, fields)

Add the per-surface turbulent fluxes in the NamedTuple `fields` (`F_lh`,
`F_sh`, `F_turb_moisture`, `F_turb_ρτxz`, `F_turb_ρτyz`) into the accumulator
and increment `n_steps`. Called once per coupling step from
`update_flux_fields!` for each slow surface, in place of the direct
`update_turbulent_fluxes!` push.
"""
function accumulate!(acc::FluxAccumulator, fields)
    add_fields!(
        (acc.F_lh, acc.F_sh, acc.F_turb_moisture, acc.F_turb_ρτxz, acc.F_turb_ρτyz),
        (
            fields.F_lh,
            fields.F_sh,
            fields.F_turb_moisture,
            fields.F_turb_ρτxz,
            fields.F_turb_ρτyz,
        ),
    )
    acc.n_steps[] += 1
    return nothing
end

"""
    same_layout(fields...)

Whether all `fields` are ClimaCore `Field`s on the same space, so that one
`DataLayouts.foreach_point` kernel can update them together.
"""
same_layout(fields...) =
    all(field -> field isa CC.Fields.Field, fields) &&
    all(field -> axes(field) == axes(first(fields)), fields)

"""
    add_fields!(dsts::Tuple, srcs::Tuple)

`dsts[i] .+= srcs[i]` for all `i`, in one kernel launch when all fields share a
space, and one broadcast per field otherwise.
"""
function add_fields!(dsts::Tuple, srcs::Tuple)
    isempty(dsts) && return nothing
    if same_layout(dsts..., srcs...)
        CC.DataLayouts.foreach_point(
            map(CC.Fields.field_values, dsts),
            map(CC.Fields.field_values, srcs);
            shmem = Val(:none),
        ) do dst_pts, src_pts
            map((dst, src) -> (dst[] += src[]; nothing), dst_pts, src_pts)
        end
    else
        foreach((dst, src) -> (dst .+= src), dsts, srcs)
    end
    return nothing
end

"""
    push_and_reset!(sim, acc::FluxAccumulator)

Compute the time-averaged flux (dividing the accumulator fields in-place by
`n_steps`), push it to the surface via `update_turbulent_fluxes!(sim, ...)`,
then zero the accumulator. A no-op if `n_steps` is zero.
"""
function push_and_reset!(sim, acc::FluxAccumulator)
    n = acc.n_steps[]
    iszero(n) && return nothing
    # In-place division avoids allocating
    @. acc.F_lh /= n
    @. acc.F_sh /= n
    @. acc.F_turb_moisture /= n
    @. acc.F_turb_ρτxz /= n
    @. acc.F_turb_ρτyz /= n
    fields = (;
        F_lh = acc.F_lh,
        F_sh = acc.F_sh,
        F_turb_moisture = acc.F_turb_moisture,
        F_turb_ρτxz = acc.F_turb_ρτxz,
        F_turb_ρτyz = acc.F_turb_ρτyz,
    )
    update_turbulent_fluxes!(sim, fields)
    reset!(acc)
    return nothing
end

"""
    reset!(acc::FluxAccumulator)

Zero all accumulator fields and the step counter. Called by `push_and_reset!` after
pushing the averaged fluxes to the surface.
"""
function reset!(acc::FluxAccumulator)
    for name in keys(acc.coupler_fields)
        fill!(acc.coupler_fields[name], 0)
    end
    fill!(acc.F_lh, 0)
    fill!(acc.F_sh, 0)
    fill!(acc.F_turb_moisture, 0)
    fill!(acc.F_turb_ρτxz, 0)
    fill!(acc.F_turb_ρτyz, 0)
    acc.n_steps[] = 0
    acc.n_coupler_steps[] = 0
    return nothing
end

"""
    push_ready_accumulators!(model_sims, flux_accumulators, t_next; force = false, slow_frozen = false)

For each surface model present in `flux_accumulators`, check whether the surface will
step at time `t_next`. If so, push the time-averaged coupler fluxes via `update_sim!`
and the time-averaged turbulent fluxes via `push_and_reset!`.

Called by `turbulent_fluxes!(cs)` with `t_next = cs.t[] + cs.Δt_cpl`
immediately after accumulation.

Pass `slow_frozen = true` to skip the overlapped surfaces, whose step is in flight.

Pass `force = true` to skip the `will_step` check and unconditionally push
every non-empty accumulator to its surface. This is used during initialization
to populate slow-surface BCs before the simulation starts.
"""
function push_ready_accumulators!(
    model_sims,
    flux_accumulators,
    t_next;
    force::Bool = false,
    slow_frozen::Bool = false,
)
    for name in keys(flux_accumulators)
        sim, acc = model_sims[name], flux_accumulators[name]
        slow_frozen && Interfacer.is_overlapped(sim) && continue
        (force || Interfacer.will_step(sim, t_next)) || continue
        n_coupler = acc.n_coupler_steps[]
        # Pushed here rather than from `push_and_reset!`, which a surface may specialize,
        # and before it so a surface that resets its flux boundary conditions in
        # `update_sim!` does not discard the turbulent push.
        if !iszero(n_coupler) && !isempty(acc.coupler_fields)
            for field_name in keys(acc.coupler_fields)
                acc.coupler_fields[field_name] ./= n_coupler
            end
            Interfacer.update_sim!(sim, acc.coupler_fields)
        end
        push_and_reset!(sim, acc)
    end
    return nothing
end

"""
    get_surface_fluxes(surface_fluxes_params, u_int, T_int, ..., config,
                       update_T_sfc_cb, update_q_vap_sfc;
                       roughness_inputs, scheme, solver_opts, flux_specs)

Uses SurfaceFluxes.jl to calculate turbulent surface fluxes, and the air temperature `T_2m`
and vapor specific humidity `q_2m` at `SCREEN_HEIGHT` above the apparent sink for heat
from the profiles of the same solve. Fluxes are computed over the entire surface, even
where the relevant surface model is not present.

`update_T_sfc_cb` and `update_q_vap_sfc` are positional so they participate in
broadcast (they may vary per element).  The remaining extended-API arguments
(`roughness_inputs`, `scheme`, `solver_opts`, `flux_specs`) are keyword arguments.
"""
function get_surface_fluxes(
    surface_fluxes_params::SF.Parameters.SurfaceFluxesParameters,
    u_int,
    T_int,
    q_tot_int,
    q_liq_int,
    q_ice_int,
    ρ_int,
    h_int,
    u_sfc,
    T_sfc,
    q_vap_sfc,
    h_sfc,
    d,
    config,
    update_T_sfc_cb = nothing,
    update_q_vap_sfc = nothing;
    roughness_inputs = nothing,
    scheme = SF.PointValueScheme(),
    solver_opts = nothing,
    flux_specs = nothing,
)
    FT = eltype(surface_fluxes_params)
    Φ_sfc = SFP.grav(surface_fluxes_params) * h_sfc
    Δz = h_int - h_sfc

    inputs = SF.build_surface_flux_inputs(
        T_int,
        q_tot_int,
        q_liq_int,
        q_ice_int,
        ρ_int,
        T_sfc,
        q_vap_sfc,
        Φ_sfc,
        Δz,
        d,
        u_int,
        u_sfc,
        config,
        roughness_inputs,
        isnothing(flux_specs) ? SF.FluxSpecs{FT}() : flux_specs,
        update_T_sfc_cb,
        update_q_vap_sfc,
    )
    outputs = SF.surface_fluxes(surface_fluxes_params, inputs, scheme, solver_opts)
    # The wind at the anemometer height, the third value, is unused.
    screen = SF.screen_level_values(
        surface_fluxes_params,
        outputs,
        inputs,
        SCREEN_HEIGHT,
        ANEMOMETER_HEIGHT,
        scheme,
    )

    (; shf, lhf, evaporation, ρτxz, ρτyz, T_sfc) = outputs

    return (;
        F_turb_ρτxz = ρτxz,
        F_turb_ρτyz = ρτyz,
        F_sh = shf,
        F_lh = lhf,
        F_turb_moisture = evaporation,
        T_sfc_new = T_sfc,
        T_2m = screen.T,
        q_2m = screen.q,
    )
end

"""
    get_surface_params(atmos_sim::Interfacer.AbstractAtmosSimulation)

Returns the surface parameters of type `SF.Parameters.SurfaceFluxesParameters`.

TODO: in the future this may not need to depend on the atmos sim, but
here retaining the dependency until we know how EDMF boundary conditions will
be handled (for consistency of parameters).
"""
function get_surface_params(atmos_sim::Interfacer.AbstractAtmosSimulation)
    return error(
        "get_surface_params is required to be dispatched on $(nameof(atmos_sim)), but no method defined",
    )
end

"""
    update_turbulent_fluxes!(sim::Interfacer.AbstractComponentSimulation, fields::NamedTuple)

Updates the fluxes in the simulation `sim` with the fluxes in `fields`.

For surface models, this should be the fluxes computed between the surface model and the atmosphere.
For atmosphere models, this should be the area-weighted sum of fluxes across all surface models.
"""
function update_turbulent_fluxes!(sim::Interfacer.AbstractComponentSimulation, fields)
    return error(
        "update_turbulent_fluxes! is required to be dispatched on $(nameof(sim)), but no method defined",
    )
end

update_turbulent_fluxes!(sim::Interfacer.AbstractSurfaceStub, fields::NamedTuple) = nothing

"""
    compute_surface_fluxes!(csf, sim, atmos_sim, thermo_params)

This function computes surface fluxes between the input component model
simulation and the atmosphere.

Update the input coupler surface fields `csf` in-place with the computed fluxes
for this model. These are then summed using area-weighting across all surface
models to get the total fluxes.

Since the fluxes are computed between the input model and the atmosphere, this
function does nothing if called on an atmosphere model simulation.

The function for AbstractImplicitFluxSimulation is a placeholder that does nothing. Currently,
the only AbstractImplicitFluxSimulation is ClimaLandSimulation, for which compute_surface_fluxes!
is defined in the component model. We can extend this function for other AbstractImplicitFluxSimulation
in the future.

# Arguments
- `csf`: [CC.Fields.Field] containing a NamedTuple of turbulent flux and screen-level
  fields: `F_turb_ρτxz`, `F_turb_ρτyz`, `F_lh`, `F_sh`, `F_turb_moisture`, `T_2m`, `q_2m`.
- `sim`: [Interfacer.AbstractComponentSimulation] the surface simulation to compute fluxes for.
- `atmos_sim`: [Interfacer.AbstractAtmosSimulation] the atmosphere simulation to compute fluxes with.
- `thermo_params`: [TD.Parameters.ThermodynamicsParameters] the thermodynamic parameters.

The roughness model is obtained from the simulation via `get_field(sim, Val(:roughness_model))`.
Ocean simulations return `:coare3`, while land and ice simulations return `:constant` (the default).
"""
function compute_surface_fluxes!(
    csf,
    sim::Interfacer.AbstractAtmosSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    # do nothing for atmos model
    return nothing
end

function compute_surface_fluxes!(
    csf,
    sim::Interfacer.AbstractImplicitFluxSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    # do nothing for implicit flux surface model
    return nothing
end

NVTX.@annotate function compute_surface_fluxes!(
    csf,
    sim::Interfacer.AbstractSurfaceSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    boundary_space = axes(csf)
    FT = CC.Spaces.undertype(boundary_space)
    surface_fluxes_params = FluxCalculator.get_surface_params(atmos_sim)

    # Atmosphere fields are stored in coupler fields so we only regrid them once per timestep
    # `_int` refers to atmos state of center level 1
    uv_int = StaticArrays.SVector.(csf.u_int, csf.v_int)

    # compute surface humidity from the surface temperature, surface density, and phase
    Interfacer.get_field!(csf.scalar_temp1, sim, Val(:surface_temperature))
    T_sfc = csf.scalar_temp1

    # TODO: This is not accurate - we shouldn't assume condensate is 0.
    ρ_sfc = SF.surface_density.(
        surface_fluxes_params,
        csf.T_atmos,
        csf.ρ_atmos,
        T_sfc,
        csf.height_int .- csf.height_sfc,
        csf.q_tot_atmos,
        0, # q_liq
        0, # q_ice
    )

    # Ocean (`:coare3`) surfaces are seawater.
    if Interfacer.get_field(sim, Val(:roughness_model)) === :coare3
        csf.scalar_temp2 .= TD.q_vap_saturation_seawater.(thermo_params, T_sfc, ρ_sfc)
    else
        csf.scalar_temp2 .= TD.q_vap_saturation.(thermo_params, T_sfc, ρ_sfc, 0, 0)
    end
    q_sfc = csf.scalar_temp2

    # Set SurfaceFluxConfig containing models for roughness and gustiness
    roughness_params = get_roughness_params(csf, sim)
    gustiness_spec = SF.ConstantGustinessSpec(FT(1))
    config = @lazy SF.SurfaceFluxConfig.(roughness_params, gustiness_spec)

    # Set surface velocity to zero for now
    uv_sfc = @lazy @. (uv_int * FT(0))
    fluxes = FluxCalculator.get_surface_fluxes.(
        surface_fluxes_params,
        uv_int,
        csf.T_atmos,
        csf.q_tot_atmos,
        csf.q_liq_atmos,
        csf.q_ice_atmos,
        csf.ρ_atmos,
        csf.height_int, # h_int
        uv_sfc,
        T_sfc,
        q_sfc,
        csf.height_sfc, # h_sfc
        FT(0), # d
        config,
    )

    # Update the coupler fields and surface simulation with the fluxes
    update_flux_fields!(csf, sim, fluxes, accumulator)
    return nothing
end

"""
    update_flux_fields!(csf, sim::Interfacer.AbstractSurfaceSimulation, fluxes, accumulator = nothing)

Update the surface simulation `sim` with the values stored in `fluxes`,
without any area-weighting. Then, update the coupler fields `csf` with
the area-weighted fluxes and screen-level values `T_2m` and `q_2m`.

If `accumulator` is a `FluxAccumulator` (i.e. `sim` is a slow surface), the
per-surface fluxes are added to the accumulator instead of being pushed
directly to the surface's boundary conditions. The
area-weighted contribution to `csf.F_*` (which the atmosphere reads each
coupling step) is updated unconditionally.

# Arguments
- `csf`: [CC.Fields.Field] containing a NamedTuple of turbulent flux and screen-level
    fields: `F_turb_ρτxz`, `F_turb_ρτyz`, `F_lh`, `F_sh`, `F_turb_moisture`, `T_2m`, `q_2m`.
- `sim`: [Interfacer.AbstractComponentSimulation] the surface simulation to update.
- `fluxes`: [NamedTuple] containing the fluxes to update the surface simulation with.
- `accumulator`: optional `FluxAccumulator` for slow surfaces; `nothing` (default)
    updates the surface immediately.
"""
function update_flux_fields!(
    csf,
    sim::Interfacer.AbstractSurfaceSimulation,
    fluxes,
    accumulator = nothing,
)
    (; F_turb_ρτxz, F_turb_ρτyz, F_sh, F_lh, F_turb_moisture) = fluxes
    area_fraction = Interfacer.get_field(sim, Val(:area_fraction))

    # Zero out fluxes where the area fraction is zero
    # Multiplying by `area_fraction` is not sufficient because the fluxes may
    # be NaN where the area fraction is zero.
    fields = (; F_turb_ρτxz, F_turb_ρτyz, F_lh, F_sh, F_turb_moisture)
    mask_by_area_fraction!(values(fields), area_fraction)

    # update the fluxes, which are now area fraction-masked, of this surface model
    if isnothing(accumulator)
        FluxCalculator.update_turbulent_fluxes!(sim, fields)
    else
        accumulate!(accumulator, fields)
    end

    # update fluxes in the coupler fields
    # add the flux contributing from this surface to the coupler field
    # note that the fluxes are area-weighted here when we provide them to the atmosphere
    add_area_weighted_fluxes!(csf, area_fraction, fields, fluxes.T_2m, fluxes.q_2m)
    return nothing
end

"""
    mask_by_area_fraction!(fluxes::Tuple, area_fraction)

Set each field in `fluxes` to zero where `area_fraction ≈ 0`, in one kernel launch
when all fields share a space.
"""
function mask_by_area_fraction!(fluxes::Tuple, area_fraction)
    if same_layout(area_fraction, fluxes...)
        CC.DataLayouts.foreach_point(
            map(CC.Fields.field_values, fluxes),
            CC.Fields.field_values(area_fraction);
            shmem = Val(:none),
        ) do flux_pts, area_fraction_pt
            a = area_fraction_pt[]
            map(flux_pts) do flux
                flux[] = ifelse(a ≈ 0, zero(flux[]), flux[])
                return nothing
            end
        end
    else
        foreach(fluxes) do flux
            @. flux = ifelse(area_fraction ≈ 0, zero(flux), flux)
        end
    end
    return nothing
end

"""
    add_area_weighted_fluxes!(csf, area_fraction, fields, T_2m, q_2m)

Add the `area_fraction`-weighted turbulent fluxes in `fields` to the coupler fields
`csf.F_*`, and the screen-level values `T_2m` and `q_2m` as in
[`add_screen_level_values!`](@ref), in one kernel launch when all fields share a
space.
"""
function add_area_weighted_fluxes!(csf, area_fraction, fields, T_2m, q_2m)
    names = (:F_turb_ρτxz, :F_turb_ρτyz, :F_lh, :F_sh, :F_turb_moisture)
    dsts = map(name -> getproperty(csf, name), names)
    srcs = map(name -> getproperty(fields, name), names)
    screen_dsts = (csf.T_2m, csf.q_2m)
    screen_srcs = (T_2m, q_2m)
    if same_layout(area_fraction, dsts..., srcs..., screen_dsts..., screen_srcs...)
        CC.DataLayouts.foreach_point(
            map(CC.Fields.field_values, dsts),
            map(CC.Fields.field_values, srcs),
            map(CC.Fields.field_values, screen_dsts),
            map(CC.Fields.field_values, screen_srcs),
            CC.Fields.field_values(area_fraction);
            shmem = Val(:none),
        ) do dst_pts, src_pts, screen_dst_pts, screen_src_pts, area_fraction_pt
            a = area_fraction_pt[]
            map((dst, src) -> (dst[] += src[] * a; nothing), dst_pts, src_pts)
            # Multiplying by `area_fraction` is not sufficient because the values
            # may be NaN where the area fraction is zero.
            map(screen_dst_pts, screen_src_pts) do dst, src
                dst[] += ifelse(iszero(a), zero(dst[]), src[] * a)
                return nothing
            end
        end
    else
        foreach(dsts, srcs) do dst, src
            @. dst += src * area_fraction
        end
        add_screen_level_values!(csf, area_fraction, T_2m, q_2m)
    end
    return nothing
end

"""
    get_roughness_params(csf, sim)

Return the roughness parameters for the simulation, based on the roughness model.
"""
function get_roughness_params(csf, sim)
    roughness_model = Interfacer.get_field(sim, Val(:roughness_model))
    return get_roughness_params(csf, sim, Val(roughness_model))
end

"""
    get_roughness_params(csf, sim, ::Val{:coare3})

Return COARE3 roughness parameters from the simulation.
"""
get_roughness_params(csf, sim, ::Val{:coare3}) =
    Interfacer.get_field(sim, Val(:coare3_roughness_params))

"""
    get_roughness_params(csf, sim, ::Val{:constant})

Load momentum and buoyancy roughness from the simulation into csf scratch fields
and return element-wise `ConstantRoughnessParams`.
"""
function get_roughness_params(csf, sim, ::Val{:constant})
    Interfacer.get_field!(csf.scalar_temp3, sim, Val(:roughness_momentum))
    z0m = csf.scalar_temp3
    Interfacer.get_field!(csf.scalar_temp4, sim, Val(:roughness_buoyancy))
    z0b = csf.scalar_temp4
    return @lazy SF.ConstantRoughnessParams.(z0m, z0b)
end

"""
    get_roughness_params(csf, sim, roughness_model)

Fallback for unknown roughness model; errors.
"""
get_roughness_params(csf, sim, roughness_model) =
    error("Unknown roughness_model: $roughness_model. Must be :coare3 or :constant")


"""
    ocean_seaice_fluxes!(cs::CoupledSimulation)
    ocean_seaice_fluxes!(ocean_sim, ice_sim)

Compute the fluxes between the ocean and sea ice simulations.
This function does nothing by default - it should be extended
for any ocean and sea ice models that support flux calculations.

The `CoupledSimulation` method runs on the ocean/sea-ice cadence, not the coupling one.
"""
function ocean_seaice_fluxes!(cs::Interfacer.CoupledSimulation)
    (haskey(cs.model_sims, :ocean_sim) && haskey(cs.model_sims, :ice_sim)) || return nothing
    ocean_sim = cs.model_sims.ocean_sim
    # The ocean and sea ice are required to share a timestep, so either answers for both.
    Interfacer.will_step(ocean_sim, cs.t[] + cs.Δt_cpl) || return nothing
    ocean_seaice_fluxes!(ocean_sim, cs.model_sims.ice_sim)
    return nothing
end
function ocean_seaice_fluxes!(
    ocean_sim::Union{Interfacer.AbstractOceanSimulation, Interfacer.AbstractSurfaceStub},
    ice_sim::Union{Interfacer.AbstractSeaIceSimulation, Interfacer.AbstractSurfaceStub},
)
    return nothing
end

end # module
