# Interfacer
This module contains functions that define the interface for coupling
component models, as well as stub objects that contain prescribed fields.
Here we explain each type of component model, and the functions that must
be implemented to use a component model with ClimaCoupler.jl

## Coupled simulation
A `CoupledSimulation` stores info for ESM run and contains each of the
component model simulations. We currently require that each `CoupledSimulation`
contains one `atmos_sim`, and at least one surface simulation (`land_sim`,
`ocean_sim`, and/or `ice_sim`). If a simulation surface type is not needed
for a given run, it may be omitted.

## Component simulations
Individual component model simulations fall under `AbstractComponentSimulation`,
which together combine to make the `CoupledSimulation`.
We have two types of `AbstractComponentSimulation`s: `AbstractAtmosSimulation` and
`AbstractSurfaceSimulation`. The two have different requirements,
which are detailed below. `AbstractSurfaceSimulation` is further divided into
`AbstractSeaIceSimulation`, `AbstractLandSimulation`, and `AbstractOceanSimulation`,
representing the 3 currently-supported options for surface models.

### AbstractComponentSimulation - required functions
A component model simulation should be implemented as a struct that is a concrete subtype
of a `AbstractComponentSimulation`. This struct should contain all of the
information needed to run that simulation.

Each `AbstractComponentSimulation` must extend the following functions to be able
to use our coupler. For some existing models, these are defined within
ClimaCoupler.jl `Models` module, or within package extensions. Note that the dispatch
`::AbstractComponentSimulation` in the function definitions given below should
be replaced with the particular component model extending these functions.
- constructor: construct and return an instance of the `AbstractComponentSimulation`,
and perform all initialization. This function should return a simulation that
is ready to be stepped in the coupled simulation. The interface for this
function varies across component models.

- `step!(::AbstractComponentSimulation, t)`: A function to update the
simulation in-place with values calculate for time `t`. For the
models we currently have implemented, this is a simple wrapper around
the `step!` function implemented in ClimaTimeSteppers.jl.

### AbstractComponentSimulation - optional functions
- `Checkpointer.get_model_prog_state(::AbstractComponentSimulation)`:
A function that returns the state vector of the simulation at its current
state. This is used for checkpointing the simulation.

- `Checkpointer.get_model_cache(::AbstractComponentSimulation)`:
A function that returns the cache of the simulation at its current state.
This is used for checkpointing the simulation.

- `Checkpointer.get_cache_ignore(::AbstractComponentSimulation)`:
A function that returns the set of names of the cache fields that are not
saved. This is used together with `get_model_cache` for checkpointing the
simulation.

- `get_field(::AbstractComponentSimulation, ::Val{property})`:
Default `get_field` functions are provided for `energy`, `water`, and `runoff` fields,
described in the table below, and the defaults return `nothing`.
`energy` and `water` are used to track conservation; to check conservation throughout
a simulation, these functions must be extended for all models being run.
`runoff` is passed from the land model to the ocean by `FieldExchanger.import_runoff!`.

| Coupler name | Description                                    | Units      | Default value |
|--------------|------------------------------------------------|------------|---------------|
| `energy`     | vertically integrated energy per surface area  | J m⁻²      | `nothing`     |
| `water`      | vertically integrated water per surface area   | kg m⁻²     | `nothing`     |
| `runoff`     | water leaving the land surface, per land area  | kg m⁻² s⁻¹ | `nothing`     |

- `add_coupler_fields!(coupler_field_names, ::AbstractComponentSimulation)`:
A set of default coupler exchange fields is initialized for each coupled simulation,
but depending on the component models being run, additional coupler fields may
be required. For example, the integrated land model requires the concentration
of atmospheric CO2 for photosynthesis calculations, but the slab ocean does not.
`add_coupler_fields!` is extended for any component model simulation that requires
coupler fields in addition to the defaults, allowing us to allocate space for and
exchange the extra fields only when necessary. All coupler fields are defined on the
boundary space.
  - Any additional fields specified here will likely also require an `update_field!`
method defined for this component model, so the coupler can update the component.
They may also require a new method of `import_atmos_fields!` or `combine_surfaces!`
to update the coupler fields from the component model that computes the field.

The default coupler exchange fields are the following, defined in
`default_coupler_fields()` in the Interfacer module:

| Coupler name          | Description                                                 | Units      |
|-----------------------|-------------------------------------------------------------|------------|
| `land_area_fraction`  | area fraction of the land model                             | -          |
| `ocean_area_fraction` | area fraction of the ocean model                            | -          |
| `ice_area_fraction`   | area fraction of the sea-ice model                          | -          |
| `T_atmos`             | atmosphere temperature at the bottom layer                  | K          |
| `q_tot_atmos`         | atmosphere total humidity at the bottom layer               | kg kg⁻¹    |
| `q_liq_atmos`         | atmosphere liquid humidity at the bottom layer              | kg kg⁻¹    |
| `q_ice_atmos`         | atmosphere ice humidity at the bottom layer                 | kg kg⁻¹    |
| `ρ_atmos`             | atmosphere air density at the bottom layer                  | kg m⁻³     |
| `height_int`          | height at the bottom cell center of the atmosphere space    | m          |
| `height_sfc`          | height at the bottom face of the atmosphere space           | m          |
| `F_lh`                | latent heat flux                                            | W m⁻²      |
| `F_sh`                | sensible heat flux                                          | W m⁻²      |
| `F_turb_moisture`     | turbulent moisture flux                                     | kg m⁻² s⁻¹ |
| `F_turb_ρτxz`         | turbulent momentum flux in the zonal direction              | kg m⁻¹ s⁻² |
| `F_turb_ρτyz`         | turbulent momentum flux in the meridional direction         | kg m⁻¹ s⁻² |
| `SW_d`                | downward SW flux at the surface                             | W m⁻²      |
| `LW_d`                | downward LW flux at the surface                             | W m⁻²      |
| `emissivity`          | surface emissivity                                          | -          |
| `T_sfc`               | surface temperature, averaged across components             | K          |
| `T_2m`                | screen-level (2 m) air temperature, area-weighted           | K          |
| `q_2m`                | screen-level (2 m) specific humidity, area-weighted         | kg kg⁻¹    |
| `P_liq`               | liquid precipitation                                        | kg m⁻² s⁻¹ |
| `P_snow`              | snow precipitation                                          | kg m⁻² s⁻¹ |
| `scalar_temp1`        | a surface scalar field used for intermediate calculations   | -          |
| `scalar_temp2`        | a surface scalar field used for intermediate calculations   | -          |
| `scalar_temp3`        | a surface scalar field used for intermediate calculations   | -          |
| `scalar_temp4`        | a surface scalar field used for intermediate calculations   | -          |

!!! note "What should be stored in the coupler exchange fields?"
    In general, the coupler fields should contain exchange fields for fluxes, including
    turbulent fluxes, radiative fluxes, and precipitation. They also hold any quantities
    that a component model requires from another component. For example, the atmosphere needs
    surface temperature and emissivity from the surface models to compute radiation, so the
    coupler allocates space to exchange them.
    The coupler exchange fields may also hold quantities from components that are used to
    compute turbulent fluxes. As a general rule, we tend to store such quantities that come
    from the atmosphere model, but access them when needed for surface models. This is because we
    compute fluxes indvidually for the interface between each surface and the atmosphere
    model. As a result, the atmosphere quantities are used for each of these calculations,
    so storing them in the coupler fields allows us to avoid regridding them to the coupler
    space multiple times per coupling timestep.

- `update_sim!(::AbstractComponentSimulation, csf)`: A
function to update each of the fields of the component model simulation
that are updated by the coupler. ClimaCoupler.jl provides defaults of
this function for both `AbstractAtmosSimulation` and
`AbstractSurfaceSimulation` that update each of the fields expected by
the coupler. This function will need to be extended for any model
that requires additional fields (specified via `add_coupler_fields!`).

- `set_cache!(sim::AbstractComponentSimulation)`: A function to perform any
initialization of the component model caches that isn't done during the model
simulation initialization, and that must be done after the initial exchange.
This is necessary, for example, when component models have cache
interdependencies that must be handled in a specific order.
Cache variables that are computed as part of the tendencies do not need to be set here.

- `sim_dt(sim::AbstractComponentSimulation)`: Returns the component model's own
timestep in seconds as a `Float64`. Used by the coupler to detect slow surfaces
(those with `sim_dt > Δt_cpl`) and allocate `FluxCalculator.FluxAccumulator`s
for them. The default implementation returns `Float64(float(sim.integrator.dt))`,
which is correct for ClimaTimeSteppers-style integrators. Components that
store their timestep elsewhere (e.g. `OceananigansSimulation`,
`ClimaSeaIceSimulation`) extend this method.

- `will_step(sim::AbstractComponentSimulation, t)`: Returns `true` when calling
`Interfacer.step!(sim, t)` would advance the component by at least one of its
own steps. The default implementation compares `t` against
`sim.integrator.t` using `sim_dt`. Used by
[`FluxCalculator.push_ready_accumulators!`](@ref) to write the time-averaged
flux to a slow surface before it steps. Component models that need different
step-boundary detection logic can override this method.

- `is_overlapped(sim::AbstractComponentSimulation)`: Returns `true` for a model in
the ocean/sea ice group stepped in its own task under `step_concurrently` and
`overlap_slow_surfaces`. Defaults to `false`; Oceananigans and ClimaSeaIce opt in.

- `progress(sim::AbstractComponentSimulation, cs)`: Print progress statistics
from the component model simulation. This is called by a coupler callback with
a frequency controlled by the `<component>_progress_interval` config options.
If this function is not extended for a component model, a warning is raised
once and no progress is printed.

### AbstractAtmosSimulation - required functions
In addition to the functions required for a general
`AbstractComponentSimulation`, an `AbstractAtmosSimulation` requires the
following functions to retrieve and update its fields.
- `get_field(::AbstractAtmosSimulation. ::Val{property})`: This getter
function returns the value of the field property for the simulation
in its current state. For an `AbstractAtmosSimulation`, it must be extended
for the following properties:

| Coupler name                | Description                                                               | Units      |
|-----------------------------|---------------------------------------------------------------------------|------------|
| `air_density`               | air density at the bottom cell centers of the atmosphere                  | kg m⁻³     |
| `air_pressure`              | air pressure at the bottom cell centers of the atmosphere                 | Pa         |
| `air_temperature`           | air temperature at the bottom cell centers of the atmosphere              | K          |
| `height_int`                | height at the bottom cell center of the atmosphere space                  | m          |
| `height_sfc`                | height at the bottom face of the atmosphere space                         | m          |
| `liquid_precipitation`      | liquid precipitation at the surface, mean over the last coupling step     | kg m⁻² s⁻¹ |
| `SW_d`                      | downwelling shortwave radiation at the surface                            | W m⁻²      |
| `LW_d`                      | downwelling longwave radiation at the surface                             | W m⁻²      |
| `radiative_energy_flux_toa` | net radiative flux at the top of the atmosphere                           | W m⁻²      |
| `snow_precipitation`        | snow precipitation at the surface, mean over the last coupling step       | kg m⁻² s⁻¹ |
| `specific_humidity`         | specific humidity at the bottom cell centers of the atmosphere            | kg kg⁻¹    |
| `turbulent_energy_flux`     | aerodynamic turbulent surface fluxes of energy (sensible and latent heat) | W m⁻²      |
| `turbulent_moisture_flux`   | aerodynamic turbulent surface fluxes of energy (evaporation)              | kg m⁻² s⁻¹ |
| `u_int`                     | zonal wind velocity vector at the first internal model level              | m s⁻¹      |
| `v_int`                     | meridional wind velocity vector at the first internal model level         | m s⁻¹      |

- `update_field!(::AbstractAtmosSimulation. ::Val{property}, field)`:
A function to update the value of property in the component model
simulation, using the values in `field`. This update should
be done in place. If this function isn't extended for a property,
that property will remain constant throughout the simulation
and a warning will be raised.
This function is expected to be extended for the
following properties, and may also be extended for any additional
properties needed by a component model.

| Coupler name             | Description                                              | Units |
|--------------------------|----------------------------------------------------------|-------|
| `emissivity`             | surface emissivity                                       |       |
| `surface_direct_albedo`  | bulk direct surface albedo over the whole surface space  |       |
| `surface_diffuse_albedo` | bulk diffuse surface albedo over the whole surface space |       |
| `surface_temperature`    | temperature over the combined surface space              | K     |
| `turbulent_fluxes`       | turbulent fluxes                                         | W m⁻² |

- `atmos_default_config_dict()`:
Return a dictionary of default configuration options for the atmosphere mode. The default
method is only defined when the ClimaCouplerClimaAtmosExt extension is loaded, and returns
the default configuration dictionary for ClimaAtmos. If `ClimaAtmos.jl` is not loaded, users
must define this function themselves.

- `default_parameter_files(::Val{model_type})`:
Return the default parameter TOML files for a component model. Defaults to `String[]`;
component extensions specialize this for models with bundled default parameter files.

### AbstractAtmosSimulation - required functions to run with the ClimaLandSimulation

Coupling with the integrated `ClimaLandSimulation` requires the following functions, in addition
to the functions required for coupling with a general `AbstractSurfaceSimulation`.

- `get_field(::AbstractAtmosSimulation. ::Val{property})`:
This getter function must be extended
for the following properties:

| Coupler name        | Description                                                    | Units   |
|---------------------|----------------------------------------------------------------|---------|
| `co2`               | global mean co2                                                | ppm     |
| `diffuse_fraction`  | fraction of downwards shortwave flux that is direct            |         |
| `LW_d`              | downwards longwave flux                                        | W m⁻²   |
| `SW_d`              | downwards shortwave flux                                       | W m⁻²   |

!!! note
    `co2`, `diffuse_fraction`, `LW_d` and `SW_d` will not be present in a `ClimaAtmosSimulation`
    if the model is setup with no radiation. Because of this, a `ClimaAtmosSimulation` must have
    radiation enabled if running with the full `ClimaLand` model.

### AbstractSurfaceSimulation - required functions
Analogously to the `AbstractAtmosSimulation`, an `AbstractSurfaceSimulation`
requires additional functions to those required for a general `AbstractComponentSimulation`.
- `get_field(::AbstractSurfaceSimulation, ::Val{property})`: This getter
function returns the value of the field property for the simulation at
the current time. For an `AbstractSurfaceSimulation`, it must be extended
for the following properties:

| Coupler name             | Description                                                    | Units   |
|--------------------------|----------------------------------------------------------------|---------|
| `area_fraction`          | fraction of the simulation grid surface area this model covers |         |
| `roughness_buoyancy`     | aerodynamic roughness length for buoyancy                      | m       |
| `roughness_momentum`     | aerodynamic roughness length for momentum                      | m       |
| `surface_direct albedo`  | bulk direct surface albedo                                     |         |
| `surface_diffuse albedo` | bulk diffuse surface albedo                                    |         |
| `surface_temperature`    | surface temperature                                            | K       |
| `ice_concentration`      | sea ice concentration (*sea ice models only*)                  |         |

!!! note
    `area_fraction` is expected to be defined on the boundary space of the simulation,
    while all other fields will likely be on the simulation's own space.

!!! note "Sea ice concentration vs. area fraction"
    Sea ice models are expected to provide both `area_fraction` and
    `ice_concentration`. This may seem redundant, but there are subtle
    differences between the two. `ice_concentration` is internal to the ice
    model and may be determined via a prognostic variable, prescribed data, etc.
    `area_fraction` is defined at the coupler level and may follow some
    constraints that don't apply to `ice_concentration`. For example, we require
    that surface model area fractions sum to 1 at all points; this constraint is
    enforced for `area_fraction`, but not for `ice_concentration`. Additionally,
    since `area_fraction` is a coupler-defined concept, it is defined on the
    coupler boundary space, whereas `ice_concentration` exists on the model's
    space. Generally, `ice_concentration` and `area_fraction` should largely
    agree, with differences only arising from `area_fraction` corrections and
    the fields existing on different spaces.

- `update_field!(::AbstractSurfaceSimulation, ::Val{property}, field)`:
A function to update the value of property in the component model
simulation, using the values in `field` passed from the coupler
This update should be done in place. If this function
isn't extended for a property,
that property will remain constant throughout the simulation
and a warning will be raised.
This function is expected to be extended for the
following properties, and may also be extended for any additional
properties needed by a component model.

| Coupler name                                  | Description                                                                  | Units      |
|-----------------------------------------------|------------------------------------------------------------------------------|------------|
| `area_fraction`                               | fraction of the simulation grid surface area this model covers               |            |
| `liquid_precipitation`                        | liquid precipitation at the surface                                          | kg m⁻² s⁻¹ |
| `SW_d`                                        | downwelling shortwave radiation at the surface                               | W m⁻²      |
| `LW_d`                                        | downwelling longwave radiation at the surface                                | W m⁻²      |
| `snow_precipitation`                          | snow precipitation at the surface                                            | kg m⁻² s⁻¹ |
| `turbulent_energy_flux`                       | aerodynamic turbulent surface fluxes of energy (sensible and latent heat)    | W m⁻²      |
| `turbulent_moisture_flux`                     | aerodynamic turbulent surface fluxes of energy (evaporation)                 | kg m⁻² s⁻¹ |

!!! note
    `update_field!(::AbstractSurfaceSimulation, ::Val{:area_fraction}, field)` is
    not required to be extended for land models, since they're assumed to have a
    constant area fraction.

### AbstractSurfaceSimulation - optional functions
- `get_field(::AbstractSurfaceSimulation, ::Val{property})`:
For some quantities, default `get_field` functions are provided, which may be
overwritten or used as-is. These currently include the following:

| Coupler name             | Description                                                                 | Units | Default value |
|--------------------------|-----------------------------------------------------------------------------|-------|---------------|
| `emissivity`             | measure of how much energy a surface radiates                              |       |             1 |
| `height_disp`            | displacement height relative to the surface                                | m     |             0 |
| `roughness_model`        | roughness parameterization for surface flux calculations                    |       | `:constant`   |
| `coare3_roughness_params`| COARE3 roughness params Field on exchange grid (when `roughness_model` is `:coare3`) |       | -             |

!!! note "Roughness model option"
    Default is `:constant`. Use `:coare3` for dynamic ocean roughness; then provide `coare3_roughness_params` via `get_field`.


- `update_turbulent_fluxes!(::AbstractComponentSimulation, fields::NamedTuple)`:
This function updates the turbulent fluxes of the component model simulation
at this point in horizontal space. The values are updated using the energy
and moisture turbulent fluxes stored in fields which are calculated by the
coupler.

### Prescribed surface conditions - SurfaceStub
- `SurfaceStub` is an `AbstractSurfaceSimulation`, but it only contains required
  data in `<surface_stub>.cache`, e.g., for the calculation of surface fluxes
  through a prescribed surface state. This model is intended to be used for
  testing or as a simple stand-in model. The above adapter functions are already
  predefined for `AbstractSurfaceStub`, which is extended by `SurfaceStub` in
  the `surface_stub.jl` file, with the cache variables specified as:

```
get_field(sim::AbstractSurfaceStub, ::Val{:area_fraction}) = sim.cache.area_fraction
get_field(sim::AbstractSurfaceStub, ::Val{:roughness_buoyancy}) = sim.cache.z0b
get_field(sim::AbstractSurfaceStub, ::Val{:roughness_momentum}) = sim.cache.z0m
get_field(sim::AbstractSurfaceStub, ::Val{:surface_direct_albedo}) = sim.cache.α_direct
get_field(sim::AbstractSurfaceStub, ::Val{:surface_diffuse_albedo}) = sim.cache.α_diffuse
get_field(sim::AbstractSurfaceStub, ::Val{:surface_temperature}) = sim.cache.T_sfc
```
and with the corresponding `update_field!` functions
```
function update_field!(sim::AbstractSurfaceStub, ::Val{:area_fraction}, field::ClimaCore.Fields.Field)
    sim.cache.area_fraction .= field # `area_fraction` is on the boundary space, so it doesn't need remapping
end
function update_field!(sim::AbstractSurfaceStub, ::Val{:surface_temperature}, field::ClimaCore.Fields.Field)
    Interfacer.remap!(sim.cache.T_sfc, field)
end
function update_field!(sim::AbstractSurfaceStub, ::Val{:surface_direct_albedo}, field::CC.Fields.Field)
    Interfacer.remap!(sim.cache.α_direct, field)
end
function update_field!(sim::AbstractSurfaceStub, ::Val{:surface_diffuse_albedo}, field::CC.Fields.Field)
    Interfacer.remap!(sim.cache.α_diffuse, field)
end
```

## Interfacer API
```@docs
    Interfacer.CoupledSimulation
    Interfacer.current_date
    Interfacer.default_coupler_fields
    Interfacer.AbstractAtmosSimulation
    Interfacer.AbstractSurfaceSimulation
    Interfacer.AbstractComponentSimulation
    Interfacer.AbstractSurfaceStub
    Interfacer.SurfaceStub
    Interfacer.get_field
    Interfacer.update_field!
    Interfacer.AbstractSlabplanetSimulationMode
    Interfacer.AMIPMode
    Interfacer.SubseasonalMode
    Interfacer.SlabplanetMode
    Interfacer.SlabplanetAquaMode
    Interfacer.SlabplanetTerraMode
    Interfacer.set_cache!
    Interfacer.remap
    Interfacer.remap!
    Interfacer.boundary_space
    Interfacer.get_atmos_height_delta
    Interfacer.reinitialize_diagnostics!
```

## Interfacer Internal Functions and Types

```@docs
    Interfacer.AbstractSimulation
    Interfacer.AbstractSimulationMode
```
