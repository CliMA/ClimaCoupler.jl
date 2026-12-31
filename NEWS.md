ClimaCoupler.jl Release Notes
============================

`main`
-------

#### First instantaneous diagnostics match the starting state
The first output of each instantaneous diagnostic of the atmosphere, the land, and the
coupler is recomputed after the initial exchange or the restart, with
`ClimaDiagnostics.reinitialize!`. Before, it was written when the diagnostics were set up:
restarted runs wrote the initial condition of the configuration, and fresh runs wrote zero
turbulent fluxes and screen-level humidity. ClimaDiagnostics 0.4.2 is required.

#### Leaderboard: `CoupledModelEvaluation`
The bias plots, the leaderboard, and `leaderboard_rmse.csv` are built on
`SimOutput.CoupledModelEvaluation`, which loads and pairs the simulation and observational
data of each variable once. `Plotting.make_all_plots` saves the standard figures, the
`make_*` functions save one figure each, and the `plot_*!` functions draw one part of a
figure. File names and the CSV are unchanged. ClimaAnalysis 0.5.26 is required.
  - **Breaking:** `Plotting.compute_leaderboard` and `Plotting.compute_pfull_leaderboard`
    are removed.
  - Variables missing from the output or without observations are skipped with a warning,
    and runs longer than the observations are compared over the overlap instead of failing.

#### Calibration forward model
  - `CalibrationTools.member_config` builds the configuration of a member, and each member
    saves it to `coupler_config.yml` in its directory.
  - **Breaking:** `CalibrationTools.update_timespan!` and
    `CalibrationTools.add_parameter_filepath!` are removed. Use
    `CalibrationTools.member_config`.
  - `checkpoint_dt` is read from the model YAML instead of being fixed at 10 days.
  - **Breaking:** the parameter sweep in `experiments/calibration/param_sweep` is removed.
  - Fixed the dates of calibrations with several `sample_date_ranges`. Iteration `i`
    simulated range `i + 1`, but was compared against range `i`.
  - **Breaking:** `CalibrateConfig` has one entry in `sample_date_ranges` per iteration, without
    the extra one at the end. Observations generated before this change have to be generated
    again.

#### The CMIP ocean and sea ice follow the OMIP setup
The Oceananigans ocean and ClimaSeaIce follow the OMIP setup of ClimaOcean (`OneDegree`) and
NumericalEarth, with COARE3 atmosphere–ocean fluxes in place of OMIP's Large & Yeager fluxes.
The compat entries drop Oceananigans 0.119 and require SeawaterPolynomials 0.4.
  - The ocean's bottom drag is semi-implicit. `ocean_simulation` builds only the configuration
    the coupler runs, and `OceananigansSimulation` keeps the fields the coupler writes to force
    the ocean in `surface_forcing`.
  - **Breaking:** `ocean_simulation(grid; ...)` requires `clock`, `stop_time`, `Δt`, `closure`,
    `free_surface`, `reference_density`, `momentum_advection`, and `tracer_advection`, keeps
    only `bottom_drag_coefficient` as optional, and drops `tracers`, `coriolis`,
    `rotation_rate`, `gravitational_acceleration`, `equation_of_state`, `timestepper`,
    `forcing`, `boundary_conditions`, `additional_surface_fluxes`, `biogeochemistry`,
    `radiative_forcing`, `materialize_buoyancy_gradients`, `warn`, and `verbose`;
    `ocean_simulation(arch, ocean_grid; ...)` drops `closure` and `Nz`, which `simple_ocean`
    sets.
  - Precipitation, evaporation, land runoff, and the melt and growth of sea ice change the
    ocean's volume through its z-star free surface, instead of its salinity through a virtual
    salt flux. The freshwater carries no salt. Precipitation and runoff enter at the sea surface
    temperature, evaporation takes its heat through the turbulent heat flux, ice melted at its
    base enters at the ice–ocean interface temperature, and other meltwater at 0 °C. The ocean
    supplies the heat that melts the snow falling on open water.
  - The ocean absorbs the shortwave below its surface, in a red band that decays over 0.35 m and
    a blue-green band that decays over 23 m, the clearest open-ocean water (Jerlov type I).
  - The ocean is forced by the gradient of the atmospheric pressure, taken at the atmosphere's
    lowest level.
  - The sea ice–ocean interface follows the OMIP setup: the ocean loses only the turbulent heat
    flux to the ice (the conduction through the ice was counted twice), with a transfer
    coefficient of 0.0057 and a friction velocity from the ice–ocean stress. Frazil forms at the
    depth-dependent freezing point, and the ice–ocean drag on the ocean is semi-implicit.
  - The atmosphere–ocean fluxes use the wind relative to the ocean's surface current.
  - The atmosphere sees the potential temperature of the ocean's top cells as the sea surface
    temperature, converted from the ocean's conservative temperature.
  - The ocean models drop their fixed roughness lengths, which COARE3 never read:
    `PrescribedOceanSimulation` and `OceanSlabParameters` no longer take `z0m` and `z0b`.
  - The ocean has OMIP's 100 levels (1.5 m at the surface), CATKE with diffusivities capped at 3
    m² s⁻¹, constant background diffusivity and viscosity of 1e-5 and 3e-5 m² s⁻¹, a Redi
    diffusivity of 800 m² s⁻¹, a 50-day biharmonic timescale, implicit vertical advection above
    a CFL of 1, 300 barotropic substeps, and an emissivity of 1.
  - `simple_ocean` is the ocean of the coarse runs: the simplified closure on 10 exponentially
    spaced levels, with 150 barotropic substeps and the active-cells map. The
    `ocean_vertical_levels` option is removed.
  - The sea ice–ocean drag coefficient is 5.5e-3, with the ocean velocity averaged over the top
    6 m, the ice is held by landfast basal stress over shallow bathymetry, its velocity vanishes
    on coastlines (no slip, replacing the side drag), and the EVP solver takes 150 substeps.
  - Ice and snow conduct heat as four uniformly distributed thickness categories, in the ice
    thermodynamics and in the skin-temperature balance.
  - The sea-ice roughness lengths are 5e-4 m for momentum and 5e-5 m for heat and moisture.
  - The sea-ice albedo follows CCSM3: it depends on the ice and snow thickness and darkens as
    the surface nears melting.
  - **Breaking:** CMIP checkpoints written before this change cannot be restored with
    `restart_cache = true`.

v0.4.0
-------

#### Restarted CMIP runs match uninterrupted runs
The Oceananigans ocean and ClimaSeaIce checkpoint a cache with the forcing the coupler writes for
their next step, the running flux sums on the exchange grid, and the ocean–sea ice interface
temperature, so a CMIP restart with `restart_cache = true` continues the run it restarts from.
  - The coupler calls `update_state!` before the ocean steps. The ocean–sea ice fluxes set
    freezing ocean temperatures to the freezing point after the ocean's last `update_state!`, so
    the first stage of the next step used halos, pressure, closure diffusivities, and momentum
    tendencies from before that change. Results change where frazil ice forms.
  - **Breaking:** CMIP checkpoints written before this change cannot be restored with
    `restart_cache = true`.

#### Restarts without the cache recompute the atmosphere's precomputed quantities
A restart with `restart_cache = false` restored the atmosphere's prognostic state but kept the
precomputed quantities (e.g., temperature and wind) of the initial condition, which the initial
exchange and the first diagnostics then used. They are now recomputed from the restored state.

#### Prescribed-ocean albedo parameters from the coupled parameter dictionary
`PrescribedOceanSimulation` reads `ocean_subsurface_reflectance` and `water_refractive_index`
from `coupled_param_dict` and stores them in its cache, and `Interfacer.set_albedos!` builds
`ClimaAtmos.RegressionFunctionAlbedo` from them. Before, the albedo model used its built-in
defaults and ignored these parameters. The ClimaParams defaults (`0.0` and `1.34`) equal the
built-in ones, so results do not change unless a parameter file overrides them.
ClimaParams defines `ocean_subsurface_reflectance` from version 1.3.9, so the compat entries
require ClimaParams 1.3.9.

`PrescribedOceanSimulation` also stores the insolation parameters from `coupled_param_dict`,
which the atmosphere already uses, instead of building ClimaParams defaults at every call, and
`Interfacer.set_albedos!` updates the albedos in place without allocating.

#### Hemisphere-symmetric pack and MIZ sea-ice albedo
Updated prescribed sea-ice broadband albedo to apply the hemisphere-symmetric
pack and marginal-ice-zone (MIZ) concentration ramp unconditionally in both
hemispheres (`α_cold_nh = 0.78`, `α_melt_nh = 0.55`, `α_cold_sh = 0.68`,
`α_melt_sh = 0.62`, `α_thin = 0.45`, `sic_pack = 0.85`), removing the
`--seaice_sh_miz_albedo` / `sh_miz_albedo` option
([#2272](https://github.com/CliMA/ClimaCoupler.jl/pull/2272)).

#### Require ClimaCore 1.2
The exchange-grid fluxes use ClimaCore's weighted DSS (`Utilities.apply_dss!`) instead of a
scalar version built on ClimaCore's internal DSS functions, which ClimaCore 1.2 removes. The
weighted DSS of ClimaCore 1.2 reads no local geometry for scalar fields, so the compat entries
require ClimaCore 1.2.

#### Checkpoint every model cache with `CacheIterator`
The caches of the land, prescribed ocean, and prescribed sea-ice simulations are checkpointed
object by object with `Checkpointer.CacheIterator`, as the atmosphere cache already was, instead
of as a whole cache.
  - **Breaking:** `Checkpointer.restore_cache!` has one method for all component models, which
    receives the vector of objects saved by `Checkpointer.get_model_cache_to_checkpoint`.
    Component models no longer define their own.
  - **Breaking:** `Checkpointer.restart_model_cache!` and `Checkpointer.restore_cache!` take the
    comms context as a third argument.
  - **Breaking:** land, prescribed ocean, and prescribed sea-ice cache checkpoints written before
    this change cannot be restored with `restart_cache = true`.

#### Screen-level temperature and humidity
`turbulent_fluxes!` stores the air temperature `T_2m` and specific humidity `q_2m` 2 m above
the apparent sink for heat in the coupler fields, area-weighted over the surfaces. Over
surfaces whose fluxes the coupler computes, they come from the profiles of the SurfaceFluxes
solve (`SurfaceFluxes.screen_level_values`, hence SurfaceFluxes 1.5 or later); over land,
from ClimaLand's reconstruction of the profiles of its flux solves
(`ClimaLand.screen_level_values`; ClimaLand 1.17.1 or later evaluates the `t2m` and `q2m` of
the integrated land model without allocating). `ClimaAtmosSimulation` receives `T_2m` (hence
ClimaAtmos 0.43.2 or later), so `tas` in coupled runs reports the 2 m air temperature, and
the coupler diagnostics include `huss`. Coupler checkpoints written before this change lack
`T_2m` and `q_2m` and cannot be restored.

#### Seawater saturation specific humidity over ocean
The surface specific humidity over ocean (`:coare3` roughness) surfaces is
`Thermodynamics.q_vap_saturation_seawater`: the saturation specific humidity over liquid water
times the mole fraction of water in seawater (the ClimaParams parameter
`mole_fraction_of_water_in_seawater`, 0.98), for the lowering of the saturation vapor pressure
by sea salt (Raoult's law), as in the ClimaOcean OMIP configuration. It uses the saturation
vapor pressure over liquid water below 0 °C too. The latent heat flux over ocean is lower for
the same atmospheric and surface state.

#### Add land runoff to the ocean
`FieldExchanger.import_runoff!` integrates runoff leaving the integrated land model (surface plus
subsurface) over the land area each coupling step and spreads it uniformly over the ocean
surface as the coupler field `F_runoff`. `OceananigansSimulation` applies this as a freshwater
flux alongside rain. Land models provide runoff through `Interfacer.get_field(sim, Val(:runoff))`,
which defaults to `nothing` (no runoff). Coupler checkpoints written before this change have no
`F_runoff` and cannot be restored.

#### Leaderboard: zonal means and three more comparisons
Each bias map in `compute_leaderboard` has the zonal means of the simulation and the
observations beside it. The variables are grouped by theme (e.g., `bias_water_annual.png`
and `bias_water_seasonal.png`). Three more variables are compared: `prw` with ERA5 total
column water, `clt` with CERES SYN1deg total cloud area fraction, and `ts` with Hadley/OI
SST where the observed sea-ice concentration is at most 15%.

#### Use GPCP Version 3.3 for precipitation observations
The `precipitation_obs` artifact is now GPCP Version 3.3 monthly precipitation on a
0.5° grid from January 1983 to November 2025, replacing GPCP Version 2.3 on a 2.5° grid
from January 1979 to September 2024.

#### Surface-fraction updates and cache restarts
`FieldExchanger.update_surface_fractions!` and `OceananigansSimulation`'s
`align_surface_fractions!` update the ice and ocean area fractions in place and
check that the area fractions sum to 1 at initialization only, which removes
two global reductions from each coupling step.

`Checkpointer.restore!` sets mutable scalar `Ref`s in a model cache, such as
the ClimaAtmos staleness flags, to their checkpointed values, which fixes
`restart_cache` restarts that failed when a flag had changed. Existing cache
checkpoints remain restorable. `Checkpointer` skips
`ClimaComms.AbstractGraphContext` objects by type.

#### Concurrent and overlapped component stepping
`step_concurrently` steps sea ice then ocean in a task of their own while the
calling task steps land then atmosphere. Component models opt in to this with
`Interfacer.is_overlapped`. This feature is meant to be used with multiple threads
and on a GPU, though the savings are minimal on a single GPU due to shared compute.

`overlap_slow_surfaces`, which requires `step_concurrently`, runs each ocean/sea
ice step across the `k = dt_ocean / dt_cpl` coupling steps it spans rather than
blocking on it within one. While that step is in flight the coupler holds the
ocean and sea ice state it last read, so the atmosphere sees each ocean step
`k − 1` coupling steps later (one step when `k = 1`).

Both default to `false`. `CoupledSimulation` has a new `schedule` field, an
`Interfacer.SteppingSchedule`, passed before `flux_accumulators`.

`FluxAccumulator` divides its coupler-field sums by their own count,
`n_coupler_steps`, so the push at initialization averages the two exchanges it
follows rather than summing them.

#### Average ClimaAtmos precipitation over the atmosphere steps of a coupling step
The `liquid_precipitation` and `snow_precipitation` that `ClimaAtmosSimulation` passes to the surfaces
are the mean over the atmosphere steps taken in one coupling step, not just the last value.

#### Component parameter defaults (behavior change)
All components now share one set of parameters: ClimaParams defaults, then ClimaAtmos
and ClimaLand defaults (overlapping names error), then `coupler_toml`.
- Land: ClimaLand's default parameters now take precedence over ClimaParams defaults, which
  changes land physics.
- Atmosphere: ClimaAtmos's `toml/default_parameters.toml` is now included in the shared
  defaults. Setting `toml` in an atmosphere config file is
  no longer supported; use `coupler_toml` instead.

#### Use `update_constrain_state_every: "step"` for 0M ProgEDMF
`config/atmos_configs/climaatmos_progedmf.yml` sets `update_constrain_state_every: "step"` (the previous
ClimaAtmos default). With `"stage"` (the default since CliMA/ClimaAtmos.jl#4968), coupled 1° 0M ProgEDMF
weather forecasts crash within hours.

The nightly and weekly AMIP configs (0M and 1M ProgEDMF) use `dt: "180secs"` and `dt_cpl: "180secs"` (previously 120 s).

#### Non-negative control-volume weights for exchange-grid fluxes (contd.)
- [#2160](https://github.com/CliMA/ClimaCoupler.jl/pull/2160): Fluxes into ocean and sea-ice
  cells are divided by the ocean's cell area, so the step from the polygons to the cells
  conserves their global integral.

#### Prescribed sea ice: melt-dependent albedo, 0 °C surface melting point, and hemispheric thickness
- [#2217](https://github.com/CliMA/ClimaCoupler.jl/pull/2217): `PrescribedIceSimulation`
  changes its physics and its `IceSlabParameters` API.
  - The surface albedo ramps linearly from `α_cold = 0.78` (cold, snow-covered ice) to
    `α_melt = 0.55` (melt ponds) over the `ΔT_melt = 3` K below `T_freeze`, instead of
    a constant `α = 0.65`. The albedo is evaluated once per coupling step and held fixed
    while the ice steps, so the atmosphere and the ice absorb the same shortwave.
  - `T_freeze` is now the melting point of the ice surface and defaults to 273.15 K
    (was 271.2 K, the freezing point of seawater). The surface temperature is capped at
    `T_freeze`, which caps the bulk temperature at `(T_base + T_freeze) / 2`.
  - The thickness is prescribed by hemisphere: `h_nh = 2` m for latitudes ≥ 0 and
    `h_sh = 1` m for latitudes < 0, instead of a single `h = 2` m.
  - **Breaking:** the `IceSlabParameters` fields and keyword arguments `h` and `α` are
    removed; use `h_nh`/`h_sh` and `α_cold`/`α_melt`/`ΔT_melt`.
  - **Breaking:** the sea-ice cache gains `α_sfc` and `h_ice`, so cache checkpoints
    written before this change cannot be restored with `restart_cache = true`.

#### Prescribed sea ice: hemispheric melt albedo and freezing-point start for new ice
- [#2245](https://github.com/CliMA/ClimaCoupler.jl/pull/2245): `PrescribedIceSimulation`
  changes its physics and its `IceSlabParameters` API.
  - The melt albedo at `T_sfc = T_freeze` is set by hemisphere: `α_melt_nh = 0.55`
    (melt ponds) for latitudes ≥ 0 and `α_melt_sh = 0.72` (wet snow, which largely
    persists through the Antarctic summer) for latitudes < 0.
  - Ice-free cells hold `T_bulk = T_base`, the freezing point of seawater, at
    initialization and after each daily SIC update, so newly formed ice starts at
    `T_sfc = T_base` instead of a stale or fallback temperature.
  - **Breaking:** the `IceSlabParameters` field and keyword argument `α_melt` is replaced
    by `α_melt_nh` and `α_melt_sh`.

#### Move CI and the experiment environments to Julia 1.13 and CUDA 6
Buildkite runs Julia 1.13.3, and the experiment environments ship `Manifest-v1.13.toml` instead of
`Manifest-v1.11.toml`. The AMIP and CMIP environments require CUDA 6.

#### Update to ClimaDiagnostics v0.4
Time-reduced diagnostics no longer include the initial state, so the first window of the coupler and
atmosphere diagnostics is no longer `NaN` for fields such as shortwave fluxes. NetCDF diagnostics no
longer have `date` and `date_bnds`, and `time` is in seconds since `start_date`. `DictWriter` and
`HDF5Writer` save time-reduced diagnostics at the start of their window.

#### Fix land restarts
Restarted runs with a ClimaLand model now start the land model at the restart time instead of
`t = 0` when not using `ITime`.

#### Fix restart time when restart options are set after loading the config
`CoupledSimulation(config_dict)` now updates `t_start` from `restart_t` (or the latest checkpoint
when `detect_restart_files` is set), so restart options set after `get_coupler_config_dict` no
longer restart the checkpointed state at the original `t_start`. `Checkpointer.restart!` errors if
the coupled simulation does not start at the checkpoint time. Non-`ITime` runs with a prescribed
ocean no longer error with `UndefVarError: Dates`.

#### RMSE check removed
The `rmse_check` option, the `rmse_check` keyword of `postprocess`, and
`SimOutput.test_rmse_thresholds` and `SimOutput.get_rmse_thresholds` are removed. The check
only logged whether each RMSE was below its threshold and never failed a run. The RMSEs of
each run are in `leaderboard_rmse.csv` among the run's artifacts. A config file that still
sets `rmse_check` is accepted, and the key is ignored.
  - **Breaking:** calls to `postprocess` with `rmse_check`, and to `test_rmse_thresholds` or
    `get_rmse_thresholds`, fail.

v0.3.0
-------

#### Checkpoints do not save or restore ClimaCore spaces
Cache checkpoints skip ClimaCore spaces and grids, which remain unchanged during
simulations, so they no longer store the local geometry of every field's space.

#### Split ocean and sea-ice output files by size
The Oceananigans and ClimaSeaIce output writers start a new part file when a file reaches 2 GiB, instead of
every 15 days, so output less frequent than every 15 days no longer stores a copy of the grid with every record.

#### Set `dz_top` for the stretched atmosphere grids
ClimaAtmos stretches vertical grids with ClimaCore's two-scale
`BoundaryLayerHyperbolicTangentStretching` (CliMA/ClimaAtmos.jl#4949), which admits a range of
`z_elem` set by `dz_bottom`, `dz_top` (3000 m by default), `z_pbl`, and `z_max`. The configs whose
grids lie outside that range for the default `dz_top` now set `dz_top` just above the top spacing
the single-scale stretching gives them, which keeps their grids close to their current spacing.
ClimaAtmos versions without the two-scale stretching ignore the key.

#### Non-negative control-volume weights for exchange-grid fluxes
- [#2152](https://github.com/CliMA/ClimaCoupler.jl/pull/2152): The polygon → SE-node scatter
  weights each polygon by its area inside control volumes around the nodes, so masked flux
  transfers stay bounded without the flux clamp or `cov_cutoff`. The wet, sea-ice and
  open-ocean area fractions are the DSS'd coverages of these weights.

#### Add ocean config options
New `ocean_float_type` (`Float64` by default) and `ocean_vertical_levels` (60 by default) options set the
Oceananigans float type and number of levels.

#### Reflect diffuse shortwave with the diffuse albedo over the Oceananigans ocean
The ocean now imports the diffuse shortwave as the coupler field `SW_d_diffuse`, averaged with the
other radiation when the ocean steps more slowly than the coupler. Coupler checkpoints written before
this change have no `SW_d_diffuse` and cannot be restored.

#### Separate output interval for 3D ocean diagnostics
The new `ocean_3d_diagnostic_interval` option sets how often the 3D ocean fields (`ocean_fields.jld2`)
are written, while `ocean_diagnostic_interval` sets the surface fields (`ocean_surface.jld2`). It defaults
to `ocean_diagnostic_interval`.

#### Average the sea-ice skin emission and temperature over the coupling window
A sea ice stepping more slowly than the coupler solves the skin balance on every coupling step, each with
its own `Tₛ`, but was pushed a top heat flux that mixed window means of the absorbed radiation and of the
turbulent fluxes with the emission `σϵTₛ⁴` of the last coupling step only, while ClimaSeaIce computed the
conductive flux from that same last `Tₛ`. The balance holds on every step, so on average it holds only for
the mean of `σϵTₛ⁴` and the mean of `Tₛ` (the conductive flux is linear in `Tₛ` while `R` and `Tᵢ` are
frozen), and the mismatch left a Stefan residual of about 3.5 W m⁻² for each kelvin `Tₛ` drifts within
the window. `ClimaSeaIceSimulation` now accumulates both after every skin-temperature diagnosis, and
`compute_ice_top_heat_flux!` builds `Jᵃ` from the mean emission and writes the mean `Tₛ` to
`top_surface_temperature` before the ice steps. A sea ice stepping every coupling step is unchanged.
Covered by `experiments/test/sea_ice_fluxes_test.jl`.

#### Weight the sea-ice top heat flux by the ice concentration
`external_heat_fluxes.top` was handed to ClimaSeaIce as a per-ice-area flux, but ClimaSeaIce reads it
as a grid-cell mean: `SeaIceThermodynamics/thermodynamic_time_step.jl` recovers the per-ice flux as
`Qui / ℵ`, and forms the volume tendency from `Qui - Qbi` whose bottom half already carries the
concentration. The ice therefore absorbed `1/ℵ` times the energy it should, and the surface-melt
residual `δQ = Qui/ℵ - Qis` was `Jᵃ(1/ℵ - 1)` instead of zero at skin equilibrium — a spurious melt
term that grows without bound as the concentration falls. Both writes to the Field (the absorbed
radiative part in `update_sim!` and the emission plus turbulent part in
`compute_ice_top_heat_flux!`) are now weighted by `ℵ`, matching NumericalEarth's
`_assemble_net_sea_ice_fluxes!` and `_apply_air_sea_ice_radiative_fluxes!`. The momentum stresses
stay per unit ice area, as they are there. Covered by
`experiments/test/sea_ice_fluxes_test.jl`.

#### Scale the sea-ice skin-temperature fluxes by the surface density
The turbulent fluxes inside the `update_T_sfc` callback were scaled by the interior air density
`inputs.ρ_int`, while `SurfaceFluxes` scales the fluxes it finally returns by the surface density. The
skin balance therefore converged to a temperature that does not satisfy the balance formed from the
fluxes actually handed to the atmosphere and to the ice, leaving a residual of a few percent of the
turbulent flux — 36 W m⁻² over thin ice — which ClimaSeaIce turns into surface melt. Both fluxes are
now evaluated at the surface density that the callback already computes for the saturation humidity.
`experiments/test/skin_temperature_test.jl` drives one column through the real `SurfaceFluxes` solve
and asserts the residual `Jᵃ(Tₛ) + (Tₛ - Tᵢ)/R` vanishes, over a range of column states and from
several initial guesses.

#### Time-average the fluxes a slow surface is driven with
A surface stepping more slowly than the coupler (`dt_ocean = 1800s` against `dt_cpl = 360s`
in the CMIP configurations) now receives the radiative and precipitation fluxes averaged
over its own timestep, matching the treatment the turbulent fluxes already had. `SW_d`,
`LW_d`, `P_liq` and `P_snow` were sampled on the last coupling step before the surface
stepped and applied for the whole step, so the atmosphere lost `Σ Rᵢ Δt_cpl` while the
ocean gained `R_last dt_ocean`. Each surface declares what it needs averaged through
`FieldExchanger.accumulated_coupler_fields`, and the existing `FluxAccumulator` carries
them under the same step count and the same push as the turbulent fluxes.

#### Run the ice-ocean fluxes on the ice-ocean cadence
`FluxCalculator.ocean_seaice_fluxes!` ran once per coupling step, but
`compute_sea_ice_ocean_fluxes!` takes a single `Δt` and its result is consumed by one ocean
step and one sea-ice step. Its frazil half also clamps supercooled ocean temperature in
place, so with `dt_cpl < dt_seaice` the first call of a window released the frazil heat and
every later call recomputed zero against the already-clamped ocean, overwriting it: the
energy left the ocean and reached nothing. The interface fluxes are now assembled on the
coupling step that precedes the shared ocean/sea-ice step. **`dt_ocean == dt_seaice` is now
required** when coupling Oceananigans to ClimaSeaIce, so that shared cadence exists; every
existing CMIP configuration already satisfies it.

#### Log setup and first-step timings.
`CoupledSimulation` setup now logs the wall time, allocations, and compile
time of each phase (atmosphere, land, ocean, sea ice, coupler fields,
diagnostics, initial exchange) through the new `Utilities.@timed_log` macro,
and `run!` logs the two warmup coupling steps the same way instead of running
them silently. Reported SYPD and walltime are unchanged.

#### Support non-00Z `start_date` for subseasonal / WeatherQuest ICs.
`start_date` now accepts `YYYYMMDD-HHMM` (in addition to `YYYYMMDD`), matching
ClimaAtmos. Subseasonal ERA5 land/SST/SIC/albedo/bucket paths use that HHMM
instead of always `_0000`, so 12Z (and other) initializations find the correct
WeatherQuest files.

#### Remove land and coupler space flexibility.
The `h_elem_coupler`, `nh_poly_coupler`, and `share_surface_space` configuration
options have been removed. The coupler boundary space is now always the
atmosphere's horizontal surface space (or, in single-column mode, a `PointSpace`),
and the land model is always built on it. This was done because a conservative
SE -> SE regridder has not been written yet, and the interpolation implementation
was slow. `Interfacer.remap!` now errors when asked to remap between two distinct
spectral-element spaces.

#### Route rain through sea-ice.
The ocean now receives `P_liq + (1 - ℵ) P_snow`; rain drains through the ice
instead of ponding on it (and being lost) while snow can still accumulate on
the ice.

#### Exchange (intersection) grid for CMIP surface fractions and fluxes. PR [#2051](https://github.com/CliMA/ClimaCoupler.jl/pull/2051)
When coupling to an Oceananigans ocean, ClimaCoupler now builds the exchange
grid — the polygons where the cubed-sphere spectral elements intersect the
ocean's `TripolarGrid` cells (via ConservativeRegridding's operator API) —
and uses it to
(1) derive land/ocean/ice area fractions from the ocean's
bathymetric wet mask (DSS'd nodal coverage ratio), so fractions and flux
weights are consistent with where the ocean actually has wet cells
(2) compute ocean and sea-ice turbulent fluxes per polygon, with per-polygon
sea-ice-concentration weighting, conservative aggregation to both grids, and
GPU-resident, allocation-free per-step application. Controlled by the new
`use_intersection_grid` configuration option (default `true`; automatically
disabled for column and distributed setups).

The ice skin-temperature Newton solve now linearizes turbulent fluxes as well
as longwave emission, limits each iteration to a ±5 K update, and falls back
to the previous guess if the update is NaN.

This PR also addresses a boundary condition bug in the
sea-ice component, using the diagnosed skin temperature to compute the radiative emission term.(Previously the incorrect energy balance would result in rapid ice melt).

#### Update to use ClimaCore v0.16
The compat entries now require ClimaCore 0.16, ClimaAtmos 0.42.9, ClimaLand
1.12.1, ClimaDiagnostics 0.3.9, and ClimaUtilities 0.1.32.

ClimaCore 0.16 has a Makie extension, so ClimaCoreMakie is no longer a
dependency of ClimaCoupler or of the AMIP/CMIP experiment environments. All
calls are now though `ClimaCore.Visualize`.

v0.2.3
-------

#### Add `OrSchedule`, `PowerOfTwoSchedule`, `cs.step`, and a `walltime_debug` flag.
Callback schedules now receive `(; t, step)` instead of just `(; t)`, so any
`ClimaDiagnostics` schedule can be used as a coupler callback. `step` is a new
`CoupledSimulation` field that counts the coupling steps of the current run,
restarting from 1 after a restart. The new `walltime_debug` config flag (default
`false`) also reports the walltime on the steps that are a power of two, in
addition to every `walltime_dt`.

#### Remove ClimaOcean dependency PR[#2039](https://github.com/CliMA/ClimaCoupler.jl/pull/2039), PR[#2059](https://github.com/CliMA/ClimaCoupler.jl/pull/2059)
The ocean and sea-ice setup previously provided by ClimaOcean (ocean/sea-ice
simulation construction, closures, sea-ice/ocean flux computations, ORCA grid
support, and ocean initial-condition data handling) now lives directly in
ClimaCoupler's CMIP extension. `ClimaOcean` has been dropped from the
dependencies and extension list of both `ClimaCoupler` and the CMIP experiment
environment; CMIP runs now depend only on `Oceananigans` and `ClimaSeaIce`.
Ocean initial-condition data are loaded from ClimaCoupler artifacts, and the
simulation start date is more flexible.

#### Adapt to the redesigned RRTMGP 0.22 / ClimaAtmos 0.42 radiation API.
The atmosphere radiation cache now holds an `RRTMGP.RRTMGPSolver`; coupler flux and albedo
accesses go through `RRTMGP` getters (e.g. `RRTMGP.sw_flux_dn`, `RRTMGP.surface_emissivity`),
and the radiation method is queried via `RRTMGP.radiation_method`.

#### Use artifacts for EN4 temperature/salinity initial conditions PR[#2034](https://github.com/CliMA/ClimaCoupler.jl/pull/2034)
The EN4 initial-condition data used by the ocean and sea-ice models are now
provided as an artifact instead of being downloaded at run time.

#### Add per-component progress callbacks PR[#2021](https://github.com/CliMA/ClimaCoupler.jl/pull/2021)
New config arguments `--atmos_progress_interval`, `--land_progress_interval`,
`--seaice_progress_interval`, and `--ocean_progress_interval` control how often
each component prints progress information. All default to `"never"`.
This is a breaking config change for `ocean_progress_interval`, which used to be
an integer iteration count and is now a time-interval string (e.g. `"10days"`).

#### Add `--ocean_grid` config argument PR[#2001](https://github.com/CliMA/ClimaCoupler.jl/pull/2001)
Selects the horizontal grid of the Oceananigans ocean model, either
`one_deg_tripolar` (default) or the higher-resolution `orca` grid, which is now
used in the CMIP longrun configurations.

#### Add a snow model to the sea-ice model PR[#1998](https://github.com/CliMA/ClimaCoupler.jl/pull/1998)

#### Walltime reporter revamped PR[#2026](https://github.com/CliMA/ClimaCoupler.jl/pull/2026)

v0.2.2
-------

#### Add model run number and commit hash as global NetCDF attributes PR[#1985](https://github.com/CliMA/ClimaCoupler.jl/pull/1985)
Diagnostic NetCDF files now carry `start_date`, and, when available,
`buildkite_build_number` and `commit_hash` as global (file-level) attributes,
making it easier to trace output back to the run and code version that
produced it.

#### Update to use ClimaOcean#0.10.0. [#1971](https://github.com/CliMA/ClimaCoupler.jl/pull/1971)
Enables the 1 deg. TripolarGrid configuration as the default, with the updated spectral element <-> finite-volume regridding method (ConservativeRegridding0.2.5).

#### Remove all diagnostic EDMF jobs PR[#1988](https://github.com/CliMA/ClimaCoupler.jl/pull/1988)
ClimaAtmos.jl v0.39.5 is the last one to support `turbconv_model: diagnostic_edmfx`.

v0.2.0
-------

#### Turbulent flux time-averaging for slow surface models PR[#1945](https://github.com/CliMA/ClimaCoupler.jl/pull/1945)
For surface simulations whose own timestep is larger than the coupling
timestep (e.g. `dt_ocean > Δt_cpl` or `dt_seaice > Δt_cpl`), the coupler now
accumulates the per-surface turbulent fluxes (`F_lh`, `F_sh`,
`F_turb_moisture`, `F_turb_ρτxz`, `F_turb_ρτyz`) every coupling step and
pushes the time-average to the surface only immediately before it steps.
This replaces the previous behavior of pushing an instantaneous flux every
coupling step, only one of which (the last one before each component step)
was actually used by the surface. The area-weighted combined `cs.fields.F_*`
fields read by the atmosphere are unchanged (still instantaneous per
coupling step). The new `FluxCalculator.FluxAccumulator`s are checkpointed
alongside the rest of the coupled simulation state.

This is a behavior change for CMIP configs that already have `dt_ocean` or
`dt_seaice > dt_cpl`
(`config/ci_configs/cmip_oceananigans_climaseaice*.yml`,
`config/longrun_configs/`); their CI outputs will differ from prior
baselines. Integrated land at `dt_land > Δt_cpl` is out of scope for this change
and continues to use the previous behavior (it is an `AbstractImplicitFluxSimulation`
and computes its own fluxes inside its `step!`).

#### Conservative regridding used with lat-long grids PR[#1919](https://github.com/CliMA/ClimaCoupler.jl/pull/1919)
Enables conservative regridding in CMIP runs with lat-long grids.
This uses the FV `value-per-element` approximation, and is a precursor
to more consistent regridding methods to be introduced in future versions
of ConservativeRegridding.jl[PR#99](https://github.com/JuliaGeo/ConservativeRegridding.jl/pull/99)

#### Configurable land and coupler diagnostics output frequency and reduction PR[#1991](https://github.com/CliMA/ClimaCoupler.jl/pull/1939)
Adds new config options to control the period and reduction type of land and
coupler diagnostics, matching the existing options for ocean and sea-ice:
- `land_diagnostics_period` (default `"monthly"`) and
  `land_diagnostics_reduction` (default `"average"`)
- `coupler_diagnostics_period` (default `nothing`, falls back to the
  auto-derived `get_diag_period`) and `coupler_diagnostics_reduction`
  (default `"average"`)

Also fixes the calls to `ClimaLand.default_diagnostics` in the ClimaLand
extension to pass `outdir` positionally, so the dispatched method actually
produces land diagnostics instead of falling through to the no-op fallback.

#### Update SST, SIC at monthly frequency PR[#1926](https://github.com/CliMA/ClimaCoupler.jl/pull/1926)
For prescribed ocean and sea ice models, read in SST and SIC
data monthly instead of at the model timestep. These data have
monthly averages, so it doesn't make sense to interpolate them
to more than daily.

#### Remove perfect model calibration experiment PR[#1835](https://github.com/CliMA/ClimaCoupler.jl/pull/1835)
Remove some GPU jobs from CI to reduce impact of long wait times.
Also deletes the perfect model calibration altogether, which is
not planned to be developed further.

#### Remove `experiments/ClimaCore` PR[#1704](https://github.com/CliMA/ClimaCoupler.jl/pull/1809)
The `experiments/ClimaCore/` directory and its coupling examples
(heat diffusion and sea breeze) have been removed.

#### Add an extension for CMIP models PR[#1704](https://github.com/CliMA/ClimaCoupler.jl/pull/1704)
This extension contains the methods that extend the ClimaCoupler.jl interface
for the Oceananigans and ClimaSeaIce models.

#### Move simple component models into Models module PR[#1692](https://github.com/CliMA/ClimaCoupler.jl/pull/1692)
Move slab ocean, prescribed ocean, and prescribed sea ice from experiments/
into src/.

#### Enable COARE3 roughness parameterization PR[#1689](https://github.com/CliMA/ClimaCoupler.jl/pull/1689)
Allows :constant (land, ice) or :coare3 (ocean) aerodynamic roughness parameterization.

#### Rename abstract component types PR[#1688](https://github.com/CliMA/ClimaCoupler.jl/pull/1688)
To follow abstract type naming convention. For example, `XModelSimulation` is now
`AbstractXSimulation`.

#### Add generic component model constructors PR[#1683](https://github.com/CliMA/ClimaCoupler.jl/pull/1683)
In preparation for adding extensions for each component model, generalize the component
model constructor interface and extend it for each component. This PR also drops
support for running CMIP with prescribed sea ice since it isn't physically correct.

#### Change Oceananigans model setup to avoid GPU parameter memory limits PR[#1685](https://github.com/CliMA/ClimaCoupler.jl/pull/1685)
After updating to Oceananigans 0.102+, we started hitting parameter memory limits
on P100s. This PR simplifies the ocean model to avoid them. Note that this model setup
may be less accurate and we may want to make longrun ocean setups more complex.

#### Remove `pkgversion` checks for unsupported versions PR[#1684](https://github.com/CliMA/ClimaCoupler.jl/pull/1684)
We kept some `pkgversion` if/else branches around to maintain compatibility
with previous versions of upstream packages. This PR removes these checks for
versions we no longer support.

#### Add a SimCoordinator module PR[#1676](https://github.com/CliMA/ClimaCoupler.jl/pull/1676)
Move the functions `run!(cs)` and `step!(cs)` into a new module, SimCoordinator.
These are exported at the top-level ClimaCoupler.jl, so they can continue to be used
as before. This PR also moves `postprocess(cs)` into the Plotting module.

#### Update interfaces to surface flux calculator PR[#1646](https://github.com/CliMA/ClimaCoupler.jl/pull/1646)
Uses new interface in SurfaceFluxes v0.15 to calculate surface fluxes. For the bucket model, call the
turbulent_fluxes! function in ClimaLand directly for surface flux calculation.

#### Change default simulation output directory PR[#1653](https://github.com/CliMA/ClimaCoupler.jl/pull/1653)
Changes the default output directory from `experiments/ClimaEarth/output/` to `output`.
The internal structure within the output directory remains the same.

#### Update interfaces to surface-flux calculator to support dynamic roughness PR[#1567](https://github.com/CliMA/ClimaCoupler.jl/pull/1567)
Adds the `roughness_model` argument to the surface-flux input constructor. Default
behaviour is the `SF.ScalarRoughness()` type. Upcoming changes will account for the
value of the `roughness_model` to be inferred from the mask value (e.g. prescribed
aerodynamic roughness over land, and computed as a function of shear over oceans).

#### Remove the `bucket_ic_august.nc` initial condition file PR[#1564](https://github.com/CliMA/ClimaCoupler.jl/pull/1564)
Remove the file `experiments/ClimaEarth/input/bucket_ic_august.nc`, which
was originally added for DYAMOND simulations and is no longer needed.
We still keep the config file option `bucket_initial_condition`.

#### Add an option `restart_cache` PR[#1548](https://github.com/CliMA/ClimaCoupler.jl/pull/1548)
Adds an option so that if restart files are available, we can choose to
restart the state only (`restart_cache` false), or to restart both the state
and the cache (`restart_cache` true). `restart_cache` is true by default.

#### Remove `FluxCalculator.surface_inputs` helper function PR[#1543](https://github.com/CliMA/ClimaCoupler.jl/pull/1543)
We can simplify the flux calculation by calling `SF.ValuesOnly` directly.
Since we now remap all quantities onto the boundary space when we compute
fluxes, there's no need to access the underlying data layouts of ClimaCore Fields.

#### Provide `SW_d`, `LW_d` to surface models instead of `F_radiative` PR[#1518](https://github.com/CliMA/ClimaCoupler.jl/pull/1518)
This allows us to correctly compute radiative flux over surface models by
computing each contribution individually (`SW_u, SW_d, LW_u, LW_d`).

#### Change some closures used in the Oceananigans model PR[#1524](https://github.com/CliMA/ClimaCoupler.jl/pull/1524)
Per ocean team recommendation, we changed some closures to be non-default.

#### Change the behavior of `detect_restart_file` PR[#1515](https://github.com/CliMA/ClimaCoupler.jl/pull/1515)
Users now only need to specify `restart_dir` and `restart_t` to restart a simulation from a specific file, and do
not need to set `detect_restart_file` to true. `detect_restart_file` is used for detecting restart file automatically.

#### Fixes for sea ice PR[#1519](https://github.com/CliMA/ClimaCoupler.jl/pull/1519)
Don't weight fluxes by area fraction when passing them to the surface models,
only when providing them to the atmosphere.
Zero out tendencies of prescribed sea ice and slab ocean where the area
fraction is zero.
For now, use binary area fractions for all surface models, until we correctly
handle area fraction weighting.

#### Use `update_turbulent_fluxes!` instead of `update_field!` for atmosphere PR[#1511](https://github.com/CliMA/ClimaCoupler.jl/pull/1511)
Instead of using an `update_field!` method that dispatches on `::Val{:turbulent_fluxes}`
to update turbulent fluxes in the atmosphere, we switch to using a function `update_turbulent_fluxes!`.
This is consistent with what we do for surface models.

This PR also removes area fraction weighting in the default radiative flux update
in FluxCalculator.jl.

#### Replace `TD.PhaseEquil_ρTq` with `TD.PhaseNonEquil_ρTq` PR[#1506](https://github.com/CliMA/ClimaCoupler.jl/pull/1506)
This should be more physically correct.

#### Use individual surface model temperatures to compute turbulent fluxes PR[#1498](https://github.com/CliMA/ClimaCoupler.jl/pull/1498)
We use a partitioned approach to computing turbulent fluxes, so we should be using
the individual surface temperature (and humidity, air density, etc) for each component
model. Previously we were using a combined surface temperature across all surface models.
This change doesn't affect simulations using integer area fractions, but will affect simulations
with fractional area fractions.

This PR also adds ensures that the area fraction of an OceananigansSimulation
never exceeds the latitude limits when using a LatitudeLongitudeGrid. Note that
this simulation requires running with an ice model, which is used to fill in
the polar regions.

#### Combine LW fluxes to get surface temperature for radiation PR[#1492](https://github.com/CliMA/ClimaCoupler.jl/issues/1492)
Previously, we combined the temperatures of each surface models directly using an
area-weighted sum. Now, we instead compute the longwave flux for each component, compute
the area fraction-weighted sum of those, and then convert the total flux back to get
surface temperature. This temperature is then provided to the atmosphere for radiation.

#### Remove coarse nightly CMIP PR[#1485](https://github.com/CliMA/ClimaCoupler.jl/pull/1485)
To avoid depending on the main branch of too many packages in the nightly pipeline,
we remove the CMIP nightly run and will only test AMIP nightly.

#### Use JuliaFormatter; remove .dev folder PR[#1484](https://github.com/CliMA/ClimaCoupler.jl/pull/1484)
Use JuliaFormatter to format the repo, rather than the previous `.dev/juliaformat.jl`.
The `.dev/` folder is removed, and a documentation page about contributing to
ClimaCoupler.jl is added.

#### Correctly set land domain with `share_surface_space = true` PR[#1464](https://github.com/CliMA/ClimaCoupler.jl/pull/1464)
Previously, we passed but did not use arguments related to the vertical resolution
in `make_land_domain`. Now we correctly use the provided `dz_tuple` and `n_elements_vert`.

#### Add option `detect_restart_files` PR[#1463](https://github.com/CliMA/ClimaCoupler.jl/pull/1463)
Add a CLI option to signal whether restart files should be automatically used
to restart a simulation. This is false by default.

#### Remove ED/EDMF aquaplanet longruns PR[#1461](https://github.com/CliMA/ClimaCoupler.jl/pull/1461)
Removes the ED-only and diag. EDMF aquaplanet longruns.
These can be run manually as needed for debugging, rather than running every week.
Also increases the RMSE limit for `rsutcs` from 7.4 to 10.8.

#### Remove `atmos_config_repo` PR[#1448](https://github.com/CliMA/ClimaCoupler.jl/pull/1448)
ClimaCoupler doesn't depend on configuration files in ClimaAtmos anymore. All the atmosphere
configuration files are now specified in ClimaCoupler.

#### Remove bucket `get_new_cache` PR[#1437](https://github.com/CliMA/ClimaCoupler.jl/pull/1437)

As of ClimaLand v0.16.2, total energy and and water are always stored in the bucket cache.
This PR removes the `get_new_cache`, which allocated space for the energy field,
and instead accesses the cached fields directly.

#### Add option for integrated land spun up IC. PR[#1318](https://github.com/CliMA/ClimaCoupler.jl/pull/1318)

Adds a boolean flag `land_spun_up_ic` that allows the user to request reading integrated land
initial conditions from a saved simulation, rather than setting them with default values.
If this option is true, the land/sea mask must be used, since the spun-up ICs are only defined
over land (i.e. this cannot be used in the `slabplanet_terra` mode). The default is true.

#### Use EN4 dataset for ocean initial conditions and forcing PR[#1425](https://github.com/CliMA/ClimaCoupler.jl/pull/1425)

Use EN4 instead of ECCO for ocean initial conditions and forcing, to avoid
authentication requirements.

#### Don't plot constant fields in debug plots PR[#1417](https://github.com/CliMA/ClimaCoupler.jl/pull/1417)

Heatmaps are no longer generated for spatially constant fields in our debug plots.
This is done to avoid errors when generating the plots.

#### Add aquaplanets; longrun fixes PR[#1411](https://github.com/CliMA/ClimaCoupler.jl/pull/1411)

Add 2 aquaplanet longruns using slab ocean and atmosphere with ED only and diag.
EDMF respectively. Also removes the atmos standalone longrun, and increases
the conservation RSE threshold.

#### Remove intermediate checkpoints PR[#1397](https://github.com/CliMA/ClimaCoupler.jl/pull/1397)

Throughout the simulation, the previous checkpoint is now deleted whenever a new
one is saved. The most recent checkpoint will always be available, so restarting
is still supported. The field `prev_checkpoint_t` in the CoupledSimulation object
is used to remove intermediate checkpoints.

#### Remove `dt_save_state_to_disk` and `dt_save_to_sol` options PR[#1394](https://github.com/CliMA/ClimaCoupler.jl/pull/1394)

`dt_save_state_to_disk` was unused and is removed from all configs in this
commit. Note that ClimaAtmos does have an option with this name, but we
pass `checkpoint_dt` to it. `dt_save_to_sol` is also removed as an option,
in favor of using our more robust checkpointing infrastructure via `checkpoint_dt`.

#### Misc. interface cleanup PR[#1341](https://github.com/CliMA/ClimaCoupler.jl/pull/1341)

Including:
- Remove `ρ_sfc` from surface model caches
- Remove `F_radiative` from `add_coupler_fields` since it's a default
- Remove atmosphere `get_field` method for `thermo_state_int`, since it's now constructed on the boundary space
- Update Interfacer docs
- `comms_ctx` and `boundary_space` are no longer in the `CoupledSimulation` object. Use accessor functions instead.

#### Construct thermo states from exchanged T, q, ρ. PR[#1293](https://github.com/CliMA/ClimaCoupler.jl/pull/1293)

Instead of exchanging atmosphere and surface thermo states, exchange T, q, ρ
and use these to construct the thermo states. This will be necessary as we
run with models on different grids and require real remapping.

#### Allow < 3 surface models. PR[#1286](https://github.com/CliMA/ClimaCoupler.jl/pull/1286)

Previously, land, ocean, and sea ice were all required to be defined, and the
area fraction of a model would be set to 0 to exclude it. Now, a `CoupledSimulation`
can be created with fewer than 4 components in `model_sims`.

#### Change signature for `turbulent_fluxes!`. PR[#1327](https://github.com/CliMA/ClimaCoupler.jl/pull/1327)

`FluxCalculator.turbulent_fluxes!` can now be called in two ways:
```julia
turbulent_fluxes!(coupled_simulation::CoupledSimulation)
turbulent_fluxes!(coupler_fields, model_sims, thermo_params)
```
The previous signature was
```julia
turbulent_fluxes!(model_sims, coupler_fields, boundary_space, thermo_params)
```
The new signature simplifies calling the function, ensures that the mutating
convention is respected (`turbulent_fluxes!` mutates `coupler_fields`), and
removes unnecessary arguments and type restrictions.

Similarly, `get_surface_fluxes!` was renamed to `get_surface_fluxes`.

#### Simplify initial component model exchange. PR[#1305](https://github.com/CliMA/ClimaCoupler.jl/pull/1305)

Surface humidity is now computed from the atmosphere state and surface temperature,
rather than sometimes computing it and sometimes retrieving it from a model cache.
This allows us to simplify the initial component exchange, since we don't need
to `step!` component models to get them to compute humidity. Without `step!`,
we can also remove `reinit!`.

#### Add `get_field` with `remap`. PR[#1314](https://github.com/CliMA/ClimaCoupler.jl/pull/1314)

PR [#1314](https://github.com/CliMA/ClimaCoupler.jl/pull/1314) introduces a new
method for `get_field`: `get_field(sim, Val(), target_space)`. This new method
automatically remaps onto `target_space`. Currently, only trivial remapping is
supported (ie, the same behavior as `dummmy_remap`).

Similarly, `get_field!(target_field, sim, Val())` gets the field in-place.

#### Turbulent energy flux is split into LHF, SHF. PR[#1309](https://github.com/CliMA/ClimaCoupler.jl/pull/1309)
Previously, we have exchanged the combined turbulent energy flux `F_turb_energy`;
This PR splits up the exchanged quantity into `F_lh` and `F_sh`.
This is helpful because some component models store the two fluxes separately,
and those that use the combined quantity can easily be updated with the sum.

#### Rename bucket-specific options. PR[#1310](https://github.com/CliMA/ClimaCoupler.jl/pull/1310)

`land_albedo_type` is now `bucket_albedo_type`, and `land_initial_condition` is now `bucket_initial_condition`.

#### Rename bucket-specific options. PR[#1306](https://github.com/CliMA/ClimaCoupler.jl/pull/1306)

`Interfacer.name` was removed. Use `nameof` instead.

#### Test AMIP with integrated land model. PR[#1254](https://github.com/CliMA/ClimaCoupler.jl/pull/1254)

The integrated ClimaLand model can now be used in coupled simulations.
A short run of AMIP using the full land model is now tested in our regular
Buildkite pipeline, and the restarts test uses the full land model
rather than the bucket.

This PR adds the config option `land_model`, which can be set to either
`bucket` or `integrated` to choose which land model to run with.

#### Remove `nans_to_zero`. PR[#1278](https://github.com/CliMA/ClimaCoupler.jl/pull/1278)

Instead of zeroing out all NaNs in a surface field, we zero out all values
where the area fraction is 0, which is logically what we want to do.

#### Removed `SurfaceScheme`. PR[#1280](https://github.com/CliMA/ClimaCoupler.jl/pull/1280)

The `BulkScheme` option for computing fluxes was removed. Now, fluxes
are always computed with the `MoninObukhovScheme`.

#### Removed `CombinedStateFluxes`. PR[#1276](https://github.com/CliMA/ClimaCoupler.jl/pull/1276)

The `CombinedStateFluxes` option for computing fluxes was removed. Now, fluxes
are always computed with the option formerly known as `PartitionedStateFluxes`
(no longer an option). Related code was also removed, such as the
`atmos_turbulent_fluxes_most!` or `combined_turbulent_fluxes!` functions,
and the `TurbulentFluxPartition` types.

The `partitioned_turbulent_fluxes!` function was renamed to `turbulent_fluxes!`.

As a result of this, the signature of certain functions has changed:
`update_sim`, `update_model_sims!`, `import_atmos_fields!`, and
`import_combined_surface_fields!` no longer take the `turbulent_fluxes` argument.


#### Remove `area_mask`, `binary_mask`, `mono_surface`. [PR#1268](https://github.com/CliMA/ClimaCoupler.jl/pull/1268/files)
Removes all uses of `area_mask`, as multiplying quantities by both `area_fraction`
and `area_mask` will potentially lead to physically inaccurate results.
It also defeats the purpose of maintaining that the sum of surface models'
area fractions is 1 at all points. See issue [#1255](https://github.com/CliMA/ClimaCoupler.jl/issues/1255) for more details.
The function `Utilities.binary_mask` is also removed, as it's now unused.
The option `mono_surface` is no longer supported, as it was rarely exercised
and did not do what it was documented to do. All simulations now have
behavior equivalent to using `mono_surface: false` previously.

#### Remove `EisenmanSeaIce`. PR[#1284](https://github.com/CliMA/ClimaCoupler.jl/pull/1284)

The `EisenmanSeaIce` was removed. The last commit that contains this model is
[a3b32d1](https://github.com/CliMA/ClimaCoupler.jl/commit/a3b32d169137f7dad2edf33fd2f5e29ebd6d5356).
Please refer to this commit if you are interested in running this model. The
function `FluxCalculator.differentiate_turbulent_fluxes!` was no longer needed
and was removed.

#### Removed hierarchy experiments. PR[#1277](https://github.com/CliMA/ClimaCoupler.jl/pull/1277)

The hierarchy experiments have been removed. The last commit that contains them
is
[a6557a3](https://github.com/CliMA/ClimaCoupler.jl/commit/a6557a3bd5853e099429c6f3dda4644c3e28c0d0).

#### Switch to `PartitionedStateFluxes` by default. PR[#1117](https://github.com/CliMA/ClimaCoupler.jl/pull/1117)

Fixed `PartitionedStateFluxes` option. Now `PartitionedStateFluxes` is the
default: instead of combining the surface states and computing fluxes once, we
compute surface fluxes for each component and combine them. Results might be
different.

#### Split `setup_and_run` in multiple functions. PR[#1251](https://github.com/CliMA/ClimaCoupler.jl/pull/1251)

`setup_and_run` was split into three functions:
- `CoupledSimulation`, which takes a dictionary of a file path and constructs a coupled simulation
- `run!`, which evolves the model
- `postprocess`, which makes plots

In addition to this, `step!` was introduced to take a single step forward with
the coupled simulation.

The function `setup_and_run` is still available.

This change also renames `calendar_dt` to `diagnostics_dt` to make it clearer
that it refers to diagnostics.

#### Some misc. cleanup PR[#1244](https://github.com/CliMA/ClimaCoupler.jl/pull/1244)
Changes include
- Land simulation constructors no longer take in `domain_type`, which was unused.
- `SurfaceModelSimulation`s no longer have a `domain` field, which were unused.
- `CoupledSimulation` now stores the current time as `t`, and does not store the
current date. Its `dates` field is replaced with `date0`.
- `TimeManager` `strdate_to_datetime` and `datetime_to_strdate` are removed, which were unused.

#### Add support for relative parameter filepaths PR[#1228](https://github.com/CliMA/ClimaCoupler.jl/pull/1228)
Changed TOML parameter file handling to prepend the `pkgdir(ClimaCoupler)`
if no file is found at the relative filepath. Before this change, all files
were assumed to be within the `ClimaCoupler` or `ClimaAtmos` repositories.

#### Add support for parameter files in `BucketSimulation` PR[#1217](https://github.com/CliMA/ClimaCoupler.jl/pull/1217)
Add a keyword argument `parameter_files` to `BucketSimulation` to enable
calibration in a coupled simulation, passed via the `"coupler_toml"` argument.

#### Add `ClimaLandSimulation` object PR[#1199](https://github.com/CliMA/ClimaCoupler.jl/pull/1199)
Add methods to support running `ClimaLand.LandModel` in a coupled simulation.
Also add tests to verify the constructor setup and taking a step.
This type is not yet tested within a coupled simulation, but much
of the necessary software infrastructure is added in this PR.

#### Add default `get_field` methods for surface models PR[#1210](https://github.com/CliMA/ClimaCoupler.jl/pull/1210)
Add default methods for `get_field` methods that are commonly
not extended for surface models. These return reasonable default
values, and can be extended by surface models that won't use the
defaults (e.g. the full land model).

#### Add coupler fields based on simulation type PR[#1207](https://github.com/CliMA/ClimaCoupler.jl/pull/1207)
Previously, the coupler fields were hardcoded to be the same for all
simulations, independent of what components were included. Now, each
component model specifies the coupler fields it requires for coupling,
and these are used to construct the set of coupler fields.
TOA radiation and net precipitation are added only if conservation is enabled.
The coupler fields are also now stored as a ClimaCore Field of NamedTuples,
rather than as a NamedTuple of ClimaCore Fields.

#### Restart simulations with JLD2 files PR[#1179](https://github.com/CliMA/ClimaCoupler.jl/pull/1179)

`ClimaCoupler` can now use `JLD2` files to save state and cache for its model
component, allowing it to restart from saved checkpoints. Some restrictions
apply:

- The number of MPI processes has to remain the same across checkpoints
- Restart files are generally not portable across machines, julia versions, and package versions
- Adding/changing new component models will probably require adding/changing code

Please, refer to the
[documentation](https://clima.github.io/ClimaCoupler.jl/dev/checkpointer/) for
more information.

#### Remove extra `get_field` functions PR[#1203](https://github.com/CliMA/ClimaCoupler.jl/pull/1203)
Removes the `get_field` functions for `air_density` for all models, which
were unused except for the `BucketSimulation` method, which is replaced by a
function call to `extrapolate_ρ_to_sfc`. Also removes the `get_field` function
for `ClimaAtmosSimulation` `air_temperature`, which was unused.

#### Coupler fields surface variable names all use `_sfc` PR[#1195](https://github.com/CliMA/ClimaCoupler.jl/pull/1195)
`T_S`, `z0m_S`, and `z0b_S` are renamed to `T_sfc`, `z0m_sfc`, and `z0b_sfc`.
This makes them consistent with the other surface fields, e.g. `ρ_sfc` and `q_sfc`.

#### Driver function `setup_and_run` added PR[#1178](https://github.com/CliMA/ClimaCoupler.jl/pull/1178)
A new function `setup_and_run` is added, which takes in a path to a config file,
and contains all the code to initialize component models and run the simulation.
This function is needed for calibration to easily run multiple simulations
with different parameters. This function is moved to a different file
`experiments/ClimaEarth/setup_run.jl`, so it can be included by the `run_amip.jl`
driver, or by another driver used for calibration.

#### Postprocessing no longer uses `sim_mode` PR[#1153](https://github.com/CliMA/ClimaCoupler.jl/pull/1153)
Postprocessing now consists of a single function that's used for all simulation
modes. Note that now all available diagnostics will be plotted at the end of
the simulation, where before we specified a subset to plot based on the
simulation type.
This PR also removes the `plot_diagnostics` config option. `use_coupler_diagnostics`
should be used instead.

#### PrescribedOceanSimulation added, includes SST update PR[#1144](https://github.com/CliMA/ClimaCoupler.jl/pull/1144)
This PR is similar to #1141 below, but applies to SST rather than SIC.
SST is now updated within `PrescribedOceanSimulation` methods, rather
than in the driver. This new simulation type reads in prescribed SST data
and stores it directly in its cache without any processing.
Note that this PR results in changed order of operations and slightly different
behavior for AMIP simulations - see the PR description for more details.

#### Prescribed SIC updated in PrescribedIceSimulation PR[#1141](https://github.com/CliMA/ClimaCoupler.jl/pull/1141)
Previously, SIC was read in directly from the driver during init and in the
coupling loop. Now, it is read internally within the `PrescribedIceSimulation`
object initialization and `step!`. Note that this results in changed order of
operations and slightly different behavior for AMIP simulations - see the PR
description for more details.

#### CO2 is now updated by ClimaAtmos directly PR[#1143](https://github.com/CliMA/ClimaCoupler.jl/pull/1143)

Previously, CO2 was read in directly from the driver during init and in the
coupling loop. Now, it is read internally by ClimaAtmos. Note that this results
in changed order of operations and slightly different behavior for AMIP
simulations - see the PR description for more details.


#### Simplified callbacks PR [#1121](https://github.com/CliMA/ClimaCoupler.jl/pull/1121)

Callbacks were also reworked, and the previous system was removed. Here is an example of the
new way to create a callback that runs every month:
```julia
import ClimaCouper.TimeManager: Callback, maybe_trigger_callback
import ClimaDiagnostics.Schedules: EveryCalendarDtSchedule # This will be moved to ClimaUtilities
import Dates

start_date = Dates.DateTime(1912, 4, 15)
func(cs) = println(maxima(cs.fields.T_s))
schedule = EveryCalendarDtSchedule(Dates.Month(1); start_date)
callback = Callback(schedule, func)

# Then, call it with
maybe_trigger_callback(callback, cs)
```

#### Constructor renaming PR[#1135](https://github.com/CliMA/ClimaCoupler.jl/pull/1135)

Simulation constructor functions have been renamed to use the simulation name
itself, following general convention for constructor naming. For example,
`atmos_init` is now `ClimaAtmosSimulation`, and `bucket_init` is now `BucketSimulation`.

### Maintenance

#### Experiment-related tests moved into `experiments/`

Tests for code in the `experiments/` folder, including for component models and
debug plotting have been moved into the `experiments/ClimaEarth/` and
`experiments/ClimaCore` folders. This allows us to remove packages from the `test/`
environment and keep the `experiments/` environments more self-contained.
Github Actions have been added for the new `experiments/ClimaCore/` tests.

v0.1.2
-------
### ClimaEarth features

#### Read bucket initial conditions from NetCDF files

Added functionality to allow the bucket initial conditions to be overwritten by interpolated NetCDF datasets.
To use this feature from the YAML interface, just pass the path of the file to `land_initial_condition`.
We expect the file to contain the following variables:
`W`, for subsurface water storage (2D),
`Ws`, for surface water content (2D),
`T`, for soil temperature (3D),
`S`, for snow water equivalent (2D).

#### Sea-surface temperature and sea ice concentration data can now be automatically downloaded

Sea-surface temperature and sea ice concentration require external files. Now, a
low-resolution version of such files is automatically downloaded when a
higher-resolution version is not available. Please, refer to
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts) for more information.

#### A higher resolution land-sea mask is now used and automatically downloaded - PR [#1006](https://github.com/CliMA/ClimaCoupler.jl/pull/1006)

A 60 arcsecond land-sea mask constructed from topographic data is now used.
Topographic data is automatically downloaded and a land-sea mask is constructed
by identifying where elevation is greater than 0. Note, this can lead to
misidentification of ocean in some areas of the globe that are inland but below
sea level (Dead Sea, Death Valley, ...).

#### Leaderboard for variables over longitude, latitude, time, and pressure - PR [#1094](https://github.com/CliMA/ClimaCoupler.jl/pull/1094)

As a part of the post processing pipeline, bias plots for variables at the
pressure levels of 850.0, 500.0, 250.0 hPa and bias plots over latitude and
pressure levels are being created.

### Breaking changes

#### `hourly_checkpoint_dt` is now just `checkpoint_dt` - PR[#1121](https://github.com/CliMA/ClimaCoupler.jl/pull/1121)

Previously, the checkpointing frequency had to be specified in hours and it was
not possible to checkpoint with smaller frequencies. Now, the argument
`hourly_checkpoint_dt` was renamed to `checkpoint_dt` and any frequency can be
specified (e.g., "2months", "200secs").

### Code cleanup

#### Abstract types representing simulation modes & postprocessing changes - PR [#1120](https://github.com/CliMA/ClimaCoupler.jl/pull/1120)

The available simulation modes are now represented by the following abstract types:

- `ClimaCoupler.Interfacer.AMIPMode`
- `ClimaCoupler.Interfacer.SlabplanetMode`
- `ClimaCoupler.Interfacer.SlabplanetAquaMode`
- `ClimaCoupler.Interfacer.SlabplanetTerraMode`

All of the above types are subtypes of the abstract
`ClimaCoupler.Interfacer.AbstractSlabplanetSimulationMode`, and all of them except
`ClimaCoupler.Interfacer.AMIPMode` are subtypes of `ClimaCoupler.Interfacer.AbstractSlabplanetSimulationMode`.

These types are used in `experiments/ClimaEarth/run_amip.jl` instead of representing the
simulation mode as a string.

The postprocessing in `experiments/ClimaEarth/run_amip.jl` is now moved into functions in
the new `experiments/ClimaEarth/user_io/postprocessing.jl`. When the simulation is complete,
`postprocess_sim` is called using the type representing the simulation mode for dispatch.
`postprocess_sim` has one method for all slabplanet simulation modes and another for the AMIP
simulation mode. All postprocessing common to all simulation modes is done in the `common_postprocessing`
function, which is called by both `postprocess_sim` methods.

#### Output path updates - PRs [#1058][1], [#1106][2], [#1123][3]

[1]: https://github.com/CliMA/ClimaCoupler.jl/pull/1058
[2]: https://github.com/CliMA/ClimaCoupler.jl/pull/1106
[3]: https://github.com/CliMA/ClimaCoupler.jl/pull/1123
Previously, ClimaEarth simulation outputs were saved in a path
`experiments/ClimaEarth/output/$mode_name/$job_id/artifacts/`. Now, `ClimaEarth`
creates output folders with an increment (increasing the counter every time the
simulation is run). This is in preparation to restarts. The output now looks
like
```
coupler_output_dir_amip/
├── checkpoints
│       └── checkpoints for the various models
├── artifacts
│       └── plots produced by the postprocessing step
├── output_0000/
│   ├── clima_atmos/
│   │   └── output of the atmos model
│   └── clima_land/
│   │   └── output of the land model
│   └── coupler/
│   │   └── output of coupler quantities
│   └── ocean/
│       └── output of the ocean model
├── output_0001/
│   └── ... component model outputs in their folders ...
├── output_0002/
│   └── ... component model outputs in their folders ...
└── output_active -> output_0002/
```
Note that any external scripts that assume an output path will need to be updated.

#### Remove ClimaCoupler.Diagnostics module - PR [#953](https://github.com/CliMA/ClimaCoupler.jl/pull/953)

The ClimaCoupler Diagnostics module had become redundant with
ClimaDiagnostics.jl, a package designed to provide robust
diagnostics across the CliMA ecosystem.
Here we remove ClimaCoupler.Diagnostics and instead use
ClimaDiagnostics.

We're able to retrieve most of the diagnostics
we want directly from ClimaAtmos and ClimaLand, but also want
some that come from coupler-computed quantities, such as
`F_turb_energy`. In this PR we add this coupler quantity
to our output diagnostics using the ClimaDiagnostics interface.

This PR also removes the AMIP paperplots function, but this
functionality is replaced by the generalized `make_plots` function.


#### Remove ClimaCoupler.Regridder module - PR [#1109](https://github.com/CliMA/ClimaCoupler.jl/pull/1109)
This PR removes the Regridder module. Most of the functions that were
inside the module are available in [ClimaUtilities](https://github.com/CliMA/ClimaUtilities.jl/). Some functions were moved
to other modules, and some unused functions were deleted.

The functions:
- `ClimaCoupler.Regridder.dummmy_remap!`
- `ClimaCoupler.Regridder.update_surface_fractions!`
- `ClimaCoupler.Regridder.combine_surfaces!`
- `ClimaCoupler.Regridder.binary_mask`

are now:
- `ClimaCoupler.FieldExchanger.dummmy_remap!`
- `ClimaCoupler.FieldExchanger.update_surface_fractions!`
- `ClimaCoupler.FieldExchanger.combine_surfaces!`
- `ClimaCoupler.Utilities.binary_mask`

The following functions were removed from ClimaCoupler and have an equivalent in [ClimaUtilities](https://github.com/CliMA/ClimaUtilities.jl/tree/main):

- `ClimaCoupler.Regridder.write_to_hdf5`
- `ClimaCoupler.Regridder.read_from_hdf5`
- `ClimaCoupler.Regridder.hdwrite_regridfile_rll_to_cgll`
- `ClimaCoupler.Regridder.reshape_cgll_sparse_to_field!`
- `ClimaCoupler.Regridder.get_time`

Note that the the `hdwrite_regridfile_rll_to_cgll` in [ClimaUtilities](https://github.com/CliMA/ClimaUtilities.jl/tree/main) does not support 3d fields, but the removed function from the Regridder module did.

The following functions were deleted and do not have an equivalent in [ClimaUtilities](https://github.com/CliMA/ClimaUtilities.jl/tree/main):

- `ClimaCoupler.Regridder.remap_field_cgll_to_rll`
- `ClimaCoupler.Regridder.land_fraction`
- `ClimaCoupler.Regridder.combine_surfaces_from_sol!`
- `ClimaCoupler.Regridder.write_datafile_cc`
- `ClimaCoupler.Regridder.read_remapped_field`
- `ClimaCoupler.Regridder.get_coords`

All the above functions can be found in commit
`9e5bf061f34659188485f066bc322c77bcc0f1fa`

#### Remove PostProcessor module - PR [#1022](https://github.com/CliMA/ClimaCoupler.jl/pull/1022)
After switching to use ClimaDiagnostics.jl and ClimaAnalysis.jl
for our diagnostics, the PostProcessor module is not needed.
This PR follows directly from the Diagnostics module removal.

### Maintenance
- Update to JuliaFormatter v2. PR [#1024](https://github.com/CliMA/ClimaCoupler.jl/pull/1024)
- Update CI to use Julia v1.11. Introduce Manifest files for Julia 1.11, in addition to the existing generic Manifests. PR [#1026](https://github.com/CliMA/ClimaCoupler.jl/pull/1026)

#### Various ClimaEarth cleanup - PR [#1070](https://github.com/CliMA/ClimaCoupler.jl/pull/1070)
This PR does a few cleanup tasks in the experiments/ClimaEarth/ directory:
- Update the ClimaEarth README.
- Delete the `viz_explorer.jl`, which was previously used to create animations of simulation fields, but is not currently being used. Note that these animations will no longer appear in buildkite output.
- Move functions in the `io_helpers.jl` file to the Utilities module and delete this file.
This should not change any behavior.
- Move `checkpoint_sims` function to the Checkpointer module and delete the `user_logging.jl` file.
This should not change any behavior.
