import ClimaUtilities.TimeVaryingInputs: TimeVaryingInput, evaluate!
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import ClimaUtilities.TimeManager: date
import Interpolations # triggers InterpolationsExt in ClimaUtilities
import Thermodynamics as TD
import ClimaCoupler: Checkpointer, FieldExchanger, Interfacer
import ClimaCore as CC
import SurfaceFluxes as SF
import Insolation
import StaticArrays as SA
import Dates
import ClimaComms
import ..Checkpointer, ..FieldExchanger, ..Interfacer, ..TimeManager

"""
    PrescribedOceanSimulation{C}

Sea surface temperature (SST) is prescribed and read in directly from a file
at each timestep.

Ocean roughness follows the https://github.com/NOAA-GFDL/ice_param/blob/main/ocean_rough.F90#L47.

The cache is expected to contain the following variables:
- `T_sfc` (surface temperature [K])
- `z0m` (roughness length for momentum [m])
- `z0b` (roughness length for tracers [m])
- `α_direct` (direct albedo)
- `α_diffuse` (diffuse albedo)
- `u_int`, `v_int` (the surface wind)
- `start_date`
- `area_fraction` (fraction of the grid cell covered by the ocean)
- `phase` (phase of the water used to calculate surface humidity)
- `thermo_params` (thermodynamic parameters)
- `insolation_params` (insolation parameters from `coupled_param_dict`)
- `albedo_model` (cached `ClimaAtmos.RegressionFunctionAlbedo`, or `nothing`
  when `ClimaAtmos` is not loaded)
- `SST_timevaryinginput` (TimeVaryingInput object containing SST data)
- `t` (the current time)
- `coare3_roughness_params` (COARE3 roughness params Field, allocated once for reuse)
"""
struct PrescribedOceanSimulation{C} <: Interfacer.AbstractSurfaceStub
    cache::C
end

"""
    Interfacer.OceanSimulation(::Type{FT}, ::Val{:prescribed}; kwargs...)

Extension of the generic OceanSimulation constructor for the prescribed ocean model.
"""
function Interfacer.OceanSimulation(::Type{FT}, ::Val{:prescribed}; kwargs...) where {FT}
    return PrescribedOceanSimulation(FT; kwargs...)
end

"""
    PrescribedOceanSimulation(::Type{FT}; kwargs...)

Initialize the `PrescribedOceanSimulation` object with all required cache fields,
and reading in prescribed SST data.

# Required positional arguments
- `FT::Type{<:AbstractFloat}`: The floating point type

# Required keyword arguments
- `boundary_space`: The space on which the simulation is defined
- `start_date`: Start date for the simulation
- `tspan`: A tuple containing the start and end times of the simulation
- `coupled_param_dict`: Dictionary of coupled parameters
- `thermo_params`: Thermodynamics parameters
- `comms_ctx`: Communication context

# Optional keyword arguments
- `z0m`: Momentum roughness length (default: `FT(5.8e-5)`)
- `z0b`: Buoyancy roughness length (default: `FT(5.8e-5)`)
- `beta`: Beta parameter (default: `FT(1)`)
- `α_direct_val`: Direct albedo value (default: `FT(0.06)`)
- `α_diffuse_val`: Diffuse albedo value (default: `FT(0.06)`)
- `ocean_subsurface_reflectance`: Dimensionless subsurface volume reflectance
  `R_sub` `[-]` in `[0, 1]` for `ClimaAtmos.RegressionFunctionAlbedo` (default:
  `nothing`, throwing `ArgumentError` if outside `[0, 1]`, non-finite, or
  boolean). Resolution precedence: explicit keyword argument, then
  `coupled_param_dict["ocean_subsurface_reflectance"]` when present in
  `coupled_param_dict.override_dict` (e.g., via `coupler_toml`), then
  `FT(0.007)`.
- `sst_path::Union{Nothing, String}`: Path to SST data file (default: `nothing`)
- `sst_adjustment`: Adjustment to add to SST after conversion to Kelvin (default: `FT(0)`)

The SST is read from the file specified by `sst_path`. If `sst_path` is `nothing`,
the model will use the default path from `ClimaArtifacts`.
"""
function PrescribedOceanSimulation(
    ::Type{FT};
    boundary_space,
    start_date,
    tspan,
    coupled_param_dict,
    thermo_params,
    comms_ctx,
    z0m = FT(5.8e-5),
    z0b = FT(5.8e-5),
    α_direct_val = FT(0.06),
    α_diffuse_val = FT(0.06),
    ocean_subsurface_reflectance = nothing,
    sst_path::Union{Nothing, String} = nothing,
    sst_adjustment = FT(0),
    extra_kwargs...,
) where {FT}
    R_sub = _resolve_ocean_subsurface_reflectance(
        FT,
        ocean_subsurface_reflectance,
        coupled_param_dict,
    )
    # Read in initial SST data
    sst_data =
        isnothing(sst_path) ?
        try
            joinpath(
                @clima_artifact("historical_sst_sic", comms_ctx),
                "MODEL.SST.HAD187001-198110.OI198111-202206.nc",
            )
        catch
            @warn "Using lowres SST. If you want the higher resolution version, you have to obtain it from ClimaArtifacts"
            joinpath(
                @clima_artifact("historical_sst_sic_lowres", comms_ctx),
                "MODEL.SST.HAD187001-198110.OI198111-202206_lowres.nc",
            )
        end : sst_path
    @info "PrescribedOcean: using SST file" sst_data

    C_to_K = coupled_param_dict["temperature_water_freeze"]
    SST_timevaryinginput = TimeVaryingInput(
        sst_data,
        "SST",
        boundary_space;
        start_date,
        file_reader_kwargs = (;
            preprocess_func = (data) -> data + C_to_K + sst_adjustment,
        ), ## convert Celsius to Kelvin and apply adjustment
    )

    SST_init = zeros(boundary_space)
    t_start = first(tspan)
    evaluate!(SST_init, SST_timevaryinginput, t_start)

    # Create a schedule to update the SST daily. The data provides monthly
    # averages, so it doesn't make sense to update the SST more frequently than daily.
    SST_schedule = TimeManager.calendar_dt_schedule("1days", start_date, t_start)

    # COARE3 roughness params (allocated once, reused each timestep)
    coare3_roughness_params = CC.Fields.Field(SF.COARE3RoughnessParams{FT}, boundary_space)
    coare3_roughness_params .= SF.COARE3RoughnessParams{FT}()

    insolation_params = Insolation.Parameters.InsolationParameters(coupled_param_dict)
    albedo_model = ocean_albedo_model(FT, R_sub)

    # Create the cache
    cache = (;
        T_sfc = SST_init,
        z0m = z0m,
        z0b = z0b,
        α_direct = ones(boundary_space) .* α_direct_val,
        α_diffuse = ones(boundary_space) .* α_diffuse_val,
        u_int = zeros(boundary_space),
        v_int = zeros(boundary_space),
        area_fraction = ones(boundary_space),
        phase = TD.Liquid(),
        thermo_params,
        insolation_params,
        albedo_model,
        SST_timevaryinginput,
        SST_schedule,
        start_date,
        t = Ref(t_start),
        coare3_roughness_params,
    )
    return PrescribedOceanSimulation(cache)
end

function _resolve_ocean_subsurface_reflectance(
    ::Type{FT},
    ocean_subsurface_reflectance,
    coupled_param_dict,
) where {FT}
    raw = if !isnothing(ocean_subsurface_reflectance)
        ocean_subsurface_reflectance
    elseif hasproperty(coupled_param_dict, :override_dict) &&
           !isnothing(coupled_param_dict.override_dict) &&
           haskey(coupled_param_dict.override_dict, "ocean_subsurface_reflectance")
        coupled_param_dict["ocean_subsurface_reflectance"]
    else
        FT(0.007)
    end
    (!(raw isa Bool) && raw isa Real && zero(FT) <= raw <= one(FT)) || throw(
        ArgumentError(
            "ocean_subsurface_reflectance must be a finite number in [0, 1]; got $raw",
        ),
    )
    return FT(raw)
end

"""
    ocean_albedo_model(::Type{FT}, R_sub::Real = FT(0.007))

Return the cached ocean albedo model for `PrescribedOceanSimulation`. The base
varargs fallback returns `nothing` when `ClimaAtmos` is not loaded;
`ClimaCouplerClimaAtmosExt` extends this method to return
`ClimaAtmos.RegressionFunctionAlbedo{FT}(; R_sub = FT(R_sub))`.
"""
ocean_albedo_model(_...) = nothing

## Extensions of Interfacer and FieldExchanger functions

Interfacer.get_field(sim::PrescribedOceanSimulation, ::Val{:surface_direct_albedo}) =
    sim.cache.α_direct
Interfacer.get_field(sim::PrescribedOceanSimulation, ::Val{:surface_diffuse_albedo}) =
    sim.cache.α_diffuse
Interfacer.get_field(sim::PrescribedOceanSimulation, ::Val{:emissivity}) =
    eltype(sim.cache.T_sfc)(1)
Interfacer.get_field(sim::PrescribedOceanSimulation, ::Val{:roughness_model}) = :coare3
Interfacer.get_field(sim::PrescribedOceanSimulation, ::Val{:coare3_roughness_params}) =
    sim.cache.coare3_roughness_params

function Interfacer.update_field!(
    sim::PrescribedOceanSimulation,
    ::Val{:u_int},
    field::CC.Fields.Field,
)
    Interfacer.remap!(sim.cache.u_int, field)
end

function Interfacer.update_field!(
    sim::PrescribedOceanSimulation,
    ::Val{:v_int},
    field::CC.Fields.Field,
)
    Interfacer.remap!(sim.cache.v_int, field)
end

"""
    Interfacer.step!(sim::PrescribedOceanSimulation, t)

Update the cached surface temperature field using the prescribed data
at the frequency specified by the schedule (daily by default).
Also updates the current time in the simulation cache.

`EveryCalendarDtSchedule` expects an integrator-like object with a `.t` field
so we wrap `t` in a NamedTuple.
"""
function Interfacer.step!(sim::PrescribedOceanSimulation, t::Float64)
    sim.cache.SST_schedule((; t)) &&
        evaluate!(sim.cache.T_sfc, sim.cache.SST_timevaryinginput, t)
    sim.cache.t[] = t
end
function Interfacer.step!(sim::PrescribedOceanSimulation, t::ITime)
    sim.cache.SST_schedule((; t)) &&
        evaluate!(sim.cache.T_sfc, sim.cache.SST_timevaryinginput, t)
    sim.cache.t[] = t
end

function Checkpointer.get_model_cache(sim::PrescribedOceanSimulation)
    return sim.cache
end

"""
Extend Interfacer.add_coupler_fields! to add the fields required for PrescribedOceanSimulation.

The fields added are:
- `:u_int` (for water albedo calculation)
- `:v_int` (for water albedo calculation)
"""
function Interfacer.add_coupler_fields!(coupler_field_names, ::PrescribedOceanSimulation)
    ocean_coupler_fields = [:u_int, :v_int]
    push!(coupler_field_names, ocean_coupler_fields...)
end

# Parameters and times are set by the restarted run
function Checkpointer.get_cache_ignore(::PrescribedOceanSimulation)
    return Set([
        :thermo_params,
        :insolation_params,
        :albedo_model,
        :t,
        :SST_schedule,
        :start_date,
    ])
end

"""
    FieldExchanger.update_sim!(::PrescribedOceanSimulation, csf)

Update the wind velocity (needed for the turbulent flux calculation) and the
direct and diffuse albedos of the ocean.
"""
function FieldExchanger.update_sim!(sim::PrescribedOceanSimulation, csf)
    Interfacer.update_field!(sim, Val(:u_int), csf.u_int)
    Interfacer.update_field!(sim, Val(:v_int), csf.v_int)

    # Update the direct and diffuse albedos with the new atmospheric wind
    Interfacer.set_albedos!(sim, sim.cache.t[])
end

"""
    FieldExchanger.import_atmos_fields!(csf, sim::PrescribedOceanSimulation, atmos_sim)

Import wind from atmos.
"""
function FieldExchanger.import_atmos_fields!(csf, sim::PrescribedOceanSimulation, atmos_sim)
    Interfacer.get_field!(csf.u_int, atmos_sim, Val(:u_int))
    Interfacer.get_field!(csf.v_int, atmos_sim, Val(:v_int))
end

# this method uses varagrs so when ClimaCouplerClimaAtmosExt is loaded,
# it will add a method that has more specific arguments. This prevents method overwriting
Interfacer.set_albedos!(model::PrescribedOceanSimulation, _...) =
    @error "The default `Interfacer.set_albedos!` for PrescribedOceanSimulation requires ClimaAtmos.jl to be loaded. Please make sure the extension is correctly loaded, or define `set_albedos!`"
