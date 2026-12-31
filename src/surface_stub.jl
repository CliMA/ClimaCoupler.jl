"""
    AbstractSurfaceStub

An abstract type representing a simple stand-in surface model.
Any concrete type extending this abstract type should have a `cache` field that
contains the necessary fields for the simulation, at minimum the following:
    - `T_sfc` (surface temperature [K])
    - `z0m` (roughness length for momentum [m]; `:constant` roughness only)
    - `z0b` (roughness length for tracers [m]; `:constant` roughness only)
    - `α_direct` (direct albedo)
    - `α_diffuse` (diffuse albedo)
    - `area_fraction` (fraction of the grid cell covered by the ocean)
    - `phase` (phase of the water used to calculate surface humidity)
    - `thermo_params` (thermodynamic parameters)
"""
abstract type AbstractSurfaceStub <: AbstractSurfaceSimulation end

"""
    SurfaceStub

On object containing simulation-like info, used as a stub or for prescribed data.
"""
struct SurfaceStub{I} <: AbstractSurfaceStub
    cache::I
end

## Extensions of Interfacer.jl functions

"""
    get_field(::AbstractSurfaceStub, ::Val)

A getter function, that should not allocate. If undefined, it returns a descriptive error.
"""
get_field(sim::AbstractSurfaceStub, ::Val{:area_fraction}) = sim.cache.area_fraction
get_field(sim::AbstractSurfaceStub, ::Val{:energy}) = nothing
get_field(sim::AbstractSurfaceStub, ::Val{:roughness_buoyancy}) = sim.cache.z0b
get_field(sim::AbstractSurfaceStub, ::Val{:roughness_momentum}) = sim.cache.z0m
get_field(sim::AbstractSurfaceStub, ::Val{:surface_direct_albedo}) = sim.cache.α_direct
get_field(sim::AbstractSurfaceStub, ::Val{:surface_diffuse_albedo}) = sim.cache.α_diffuse
get_field(sim::AbstractSurfaceStub, ::Val{:surface_temperature}) = sim.cache.T_sfc

"""
    get_field(::AbstractSurfaceStub, ::Val{:coare3_roughness_params})

Return cached COARE3 roughness params when present in the stub's cache (e.g. PrescribedOceanSimulation).
"""
function get_field(sim::AbstractSurfaceStub, ::Val{:coare3_roughness_params})
    if :coare3_roughness_params in propertynames(sim.cache)
        return getproperty(sim.cache, :coare3_roughness_params)
    else
        return get_field_error(sim, Val(:coare3_roughness_params))
    end
end

"""
    update_field!(sim::AbstractSurfaceStub, ::Val{:area_fraction}, field::CC.Fields.Field)

Updates the specified value in the cache of `SurfaceStub`.
"""
function update_field!(
    sim::AbstractSurfaceStub,
    ::Val{:area_fraction},
    field::CC.Fields.Field,
)
    sim.cache.area_fraction .= field
    return nothing
end
function update_field!(
    sim::AbstractSurfaceStub,
    ::Val{:surface_temperature},
    field::CC.Fields.Field,
)
    Interfacer.remap!(sim.cache.T_sfc, field)
end
function update_field!(
    sim::AbstractSurfaceStub,
    ::Val{:surface_direct_albedo},
    field::CC.Fields.Field,
)
    Interfacer.remap!(sim.cache.α_direct, field)
end
function update_field!(
    sim::AbstractSurfaceStub,
    ::Val{:surface_diffuse_albedo},
    field::CC.Fields.Field,
)
    Interfacer.remap!(sim.cache.α_diffuse, field)
end
update_field!(::AbstractSurfaceStub, ::Val{:liquid_precipitation}, field) = nothing
update_field!(::AbstractSurfaceStub, ::Val{:SW_d}, field) = nothing
update_field!(::AbstractSurfaceStub, ::Val{:LW_d}, field) = nothing
update_field!(::AbstractSurfaceStub, ::Val{:snow_precipitation}, field) = nothing
update_field!(::AbstractSurfaceStub, ::Val{:turbulent_energy_flux}, field) = nothing
update_field!(::AbstractSurfaceStub, ::Val{:turbulent_moisture_flux}, field) = nothing

set_albedos!(model::AbstractSurfaceStub, _...) =
    @error "Interfacer.set_albedos! is not defined for $(typeof(model))"


## Extensions of FieldExchanger.jl functions

"""
    step!(::AbstractSurfaceStub, t)

The stub surface simulation is not updated by this function.
Extends `ClimaTimeSteppers.step!`.
"""
step!(::AbstractSurfaceStub, ::Float64) = nothing
step!(::AbstractSurfaceStub, ::ITime) = nothing

"""
    sim_dt(::AbstractSurfaceStub)

Surface stubs (e.g. prescribed data) do not have an integrator timestep. We
return 0.
"""
sim_dt(::AbstractSurfaceStub) = 0.0

"""
    will_step(::AbstractSurfaceStub, t)

Surface stubs never step (`step!` is a no-op), so this always returns `false`.
"""
will_step(::AbstractSurfaceStub, t) = false
