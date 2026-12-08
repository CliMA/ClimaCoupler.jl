# FluxCalculator

This module contains the infrastructure to compute turbulent fluxes.

## How are fluxes computed?

The key function that computes surface fluxes is
[`FluxCalculator.turbulent_fluxes!`](@ref). This function computes
turbulent fluxes and ancillary quantities, such as the Obukhov length, using
[SurfaceFluxes.jl](https://github.com/CliMA/SurfaceFluxes.jl). Generally, this
function is called at the end of each coupling step.

All the quantities computed in `turbulent_fluxes!` are calculated
separately for each surface model using the
[`FluxCalculator.compute_surface_fluxes!`](@ref) function. This function can be
extended by component models if they need specific type of flux calculation, and
a default is provided for models that can use the standard flux calculation.

The default method of [`FluxCalculator.compute_surface_fluxes!`](@ref), in turn,
calls [`FluxCalculator.get_surface_fluxes`](@ref). This function uses a thermal
state obtained by using the model surface temperature, extrapolates atmospheric
density adiabatically to the surface, and with the surface humidity (if
available, if not, assuming a saturation specific humidity for liquid phase).
`compute_surface_fluxes!` also updates the component internal fluxes fields via
[`FluxCalculator.update_turbulent_fluxes!`](@ref), and adds the area-weighted
contribution from this component model to the `CoupledSimulation` fluxes fields.

Any extension of `FluxCalculator.compute_surface_fluxes!` for a particular
surface model is also expected to update both the component models' internal
fluxes and the CoupledSimulation object's fluxes fields.

[`FluxCalculator.compute_surface_fluxes!`](@ref) sets:
- the flux of momenta, `F_turb_ρτxz`, `F_turb_ρτyz`;
- the flux of energy due to latent heat, `F_lh`;
- the flux of energy due to sensible heat, `F_sh`;
- the flux of moisture, `F_turb_moisture`;

!!! note

    [`FluxCalculator.compute_surface_fluxes!`](@ref) always returns the area weighted sum, even if this is not necessarily the most meaningful operation for a given quantity (e.g., for the Obukhov length). This can be improved in the future, if you know how, please open an issue.

Note also that [`FluxCalculator.turbulent_fluxes!`](@ref) only
computes turbulent fluxes, not radiative fluxes. Currently, these are computed
within the atmospheric model.

## Turbulent flux accumulation for slow surfaces

When a surface model's own timestep is larger than the coupling timestep
(e.g. `dt_ocean > Δt_cpl`), pushing a fresh flux to it every coupling step is wasteful:
the surface only consumes its boundary fluxes when it steps, and the intermediate writes
are typically overwritten by the next coupling step exchange. For correctness and
conservation, it is also better to feed the surface a time-average of the per-coupling-step
fluxes rather than a single instantaneous snapshot.

To support this, the coupler allocates a [`FluxCalculator.FluxAccumulator`](@ref)
for each slow explicit surface (see [`Interfacer.sim_dt`](@ref),
[`Interfacer.will_step`](@ref)), and:

- Each coupling step, [`FluxCalculator.turbulent_fluxes!`](@ref) calls
  [`FluxCalculator.accumulate!`](@ref) on the accumulator instead of writing the
  flux directly to the surface via `update_turbulent_fluxes!`. The area-weighted
  combined fields in the CoupledSimulation `fields` NamedTuple, which get sent to the
  atmosphere, are still updated every call.
- [`FluxCalculator.turbulent_fluxes!`](@ref) also calls
  [`FluxCalculator.push_ready_accumulators!`](@ref), which checks if the surface is
  about to step and if so, divides the accumulator by `n_steps`, writes the time-averaged
  flux to the surface boundary conditions, and zeros the accumulator.

Accumulators are not allocated for fast surfaces (`sim_dt ≤ Δt_cpl`),
`AbstractSurfaceStub`s, or `AbstractImplicitFluxSimulation`s (which compute
their own fluxes inside `step!`).

## Coupler flux accumulation for slow surfaces

The same argument applies to the fluxes a surface reads in
[`FieldExchanger.update_sim!`](@ref) — radiation and precipitation, and for the bucket
land model the near-surface atmospheric state. A slow surface takes one step covering
many coupling steps, so an instantaneous sample of `SW_d` scaled up to the surface's
timestep does not carry the energy the atmosphere actually lost over that interval.

The same accumulator carries them, under the same step count and the same push:

- Each coupling step, [`FieldExchanger.update_model_sims!`](@ref) calls `update_sim!` as
  usual and additionally calls [`FluxCalculator.accumulate_coupler_fields!`](@ref) for the fields
  the surface declared in [`FieldExchanger.accumulated_coupler_fields`](@ref).
- [`FluxCalculator.push_ready_accumulators!`](@ref) then pushes the averaged coupler fields
  through `update_sim!` before the turbulent push, overwriting the instantaneous values
  written that step. Both sums are divided by the same `n_steps`, which only
  [`FluxCalculator.accumulate!`](@ref) increments.

`update_sim!` keeps running every coupling step because a surface that computes its own
turbulent fluxes reads the atmospheric state it writes.

## Ice-ocean fluxes

[`FluxCalculator.ocean_seaice_fluxes!`](@ref) runs on the ocean/sea-ice cadence rather
than the coupling cadence. `compute_sea_ice_ocean_fluxes!` takes a single `Δt` and its
result is consumed by one ocean step and one sea-ice step; its frazil half also clamps
supercooled ocean temperature in place, so recomputing it every coupling step would leave
the ice reading a value computed against an ocean that had already been clamped. The
`CoupledSimulation` method therefore assembles the interface fluxes on the coupling step
that precedes the shared step, and `dt_ocean == dt_seaice` is required when coupling
Oceananigans to ClimaSeaIce so that shared cadence exists.

## Screen-level temperature and humidity

`turbulent_fluxes!` stores the air temperature `T_2m` [K] and specific humidity
`q_2m` [kg/kg] at the screen level, 2 m above the apparent sink for heat
(`d + z0h`), in the coupler fields, area-weighted over the surfaces like the
fluxes. For every surface whose fluxes the coupler computes,
`get_surface_fluxes` evaluates them from the Monin-Obukhov profiles of the
SurfaceFluxes solve (`SurfaceFluxes.screen_level_values`), interpolating toward
the interior vapor specific humidity (`q_tot - q_liq - q_ice`), on the boundary
space and on the exchange grid alike.

The land models use ClimaLand's reconstruction of the profiles of their flux
solves (`ClimaLand.screen_level_values`), which interpolates toward the land
driver humidity `q_tot_atmos` to stay consistent with ClimaLand's own flux
solves. For the integrated land model, `T_2m` and `q_2m` are its `t2m` and
`q2m` diagnostics, the means over soil, snow, and canopy weighted by area and
heat conductance. They are evaluated right after each land step, while the
land simulation's cache field `p.drivers` still holds the atmospheric forcing
of its flux solves (whenever `dt_land <= Δt_cpl`), and kept on the
`ClimaLandSimulation` until `turbulent_fluxes!` adds them to the coupler
fields, because `exchange!` overwrites `p.drivers` in between. Their forcing is
therefore one coupling step older than that of the other surfaces, which use the
current atmospheric state, and the atmosphere, which receives `T_2m` before it
steps, reads them one coupling step after the land fluxes of the same land step.
No atmospheric tendency reads `T_2m`, so the lag affects only the `tas` and
`huss` output. The bucket computes its fluxes and profile state in one
`ClimaLand.turbulent_fluxes_at_a_point` solve per coupling step and evaluates
`ClimaLand.screen_level_values` into a pre-allocated buffer.
[`FluxCalculator.add_screen_level_values!`](@ref) adds the values of a surface,
weighted by its area fraction.

The atmosphere receives `T_2m`, which ClimaAtmos reports as `tas`, and the
coupler diagnostics include `q_2m` as `huss`.

## FluxCalculator API

```@docs
    FluxCalculator.turbulent_fluxes!
    FluxCalculator.ocean_seaice_fluxes!
    FluxCalculator.compute_surface_fluxes!
    FluxCalculator.get_surface_fluxes
    FluxCalculator.update_turbulent_fluxes!
    FluxCalculator.update_flux_fields!
    FluxCalculator.get_roughness_params
    FluxCalculator.FluxAccumulator
    FluxCalculator.accumulate!
    FluxCalculator.accumulate_coupler_fields!
    FluxCalculator.push_and_reset!
    FluxCalculator.push_ready_accumulators!
    FluxCalculator.reset!
    FluxCalculator.SCREEN_HEIGHT
    FluxCalculator.add_screen_level_values!
```
