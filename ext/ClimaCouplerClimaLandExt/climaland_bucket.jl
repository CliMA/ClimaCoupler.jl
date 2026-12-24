###
### Functions required by ClimaCoupler.jl for a AbstractSurfaceSimulation
###
"""
    BucketSimulation{M, I, A, FB, SB, OW}

The bucket model simulation object.

It contains the following objects:
- `model::M`: The `ClimaLand.Bucket.BucketModel`.
- `integrator::I`: The integrator used in timestepping this model.
- `area_fraction::A`: A ClimaCore Field on the boundary space representing the surface area fraction of this component model.
- `flux_buffer::FB`: A ClimaCore Field of NamedTuples on the bucket surface space holding
    the turbulent fluxes and Monin-Obukhov profile state (`T_sfc`, `q_sfc`, `ustar`, `ζ`,
    `Δz_eff`) from `CL.turbulent_fluxes_at_a_point` each coupling step. A bucket that steps
    every coupling step (`dt_land <= Δt_cpl`) copies these fluxes into its cache field
    `p.bucket.turbulent_fluxes` and steps with them. A bucket that steps less often
    (`dt_land > Δt_cpl`) steps with the time average of the fluxes of the coupling steps
    since its last step: its `FluxCalculator.FluxAccumulator` sums them, and pushes the
    average into `p.bucket.turbulent_fluxes` just before the bucket steps, so between
    bucket steps the fluxes of each coupling step stay in `flux_buffer`.
- `screen_buffer::SB`: A ClimaCore Field of `NamedTuple{(:T, :q, :u, :g_h)}` on the bucket
    surface space holding the output of `CL.screen_level_values`.
- `output_writer::OW`: The diagnostic file writer.
"""
struct BucketSimulation{
    M <: CL.Bucket.BucketModel,
    I,
    A <: CC.Fields.Field,
    FB <: CC.Fields.Field,
    SB <: CC.Fields.Field,
    OW,
} <: Interfacer.AbstractLandSimulation
    model::M
    integrator::I
    area_fraction::A
    flux_buffer::FB
    screen_buffer::SB
    output_writer::OW
end

"""
    Interfacer.LandSimulation(::Type{FT}, ::Val{:bucket}; kwargs...)

Extension of the generic LandSimulation constructor for the bucket model.
"""
function Interfacer.LandSimulation(::Type{FT}, ::Val{:bucket}; kwargs...) where {FT}
    return BucketSimulation(FT; kwargs...)
end

"""
    BucketSimulation

Initializes the bucket model variables.
"""
function BucketSimulation(
    ::Type{FT};
    dt::TT,
    tspan::Tuple{TT, TT},
    start_date::Dates.DateTime,
    output_dir::String,
    area_fraction,
    surface_space,
    nelements_vert::Int = 10,
    depth::FT = FT(3.5),
    dz_tuple::Tuple{FT, FT} = FT.((1, 0.05)),
    atmos_h,
    initial_T,
    use_land_diagnostics::Bool = true,
    land_diagnostics_period::Symbol = :monthly,
    land_diagnostics_reduction::Symbol = :average,
    albedo_type::String = "map_static",
    bucket_initial_condition::String = "",
    era5_albedo_file_path::Union{Nothing, String} = nothing,
    coupled_param_dict = LP.create_toml_dict(FT),
    gustiness::FT = FT(1),
    dt_drivers::ITime = ITime(3600),
    extra_kwargs...,
) where {FT, TT <: Union{Float64, ITime}}
    toml_dict = coupled_param_dict

    # Note that this does not take into account topography of the surface, which is OK for this land model.
    # But it must be taken into account when computing surface fluxes, for Δz.
    domain = make_land_domain(surface_space, depth; nelements_vert, dz_tuple)
    # In global mode this is the space we were handed; in column mode ClimaLand
    # builds its own `PointSpace` for the column, so take it from the domain.
    surface_space = domain.space.surface

    if albedo_type == "map_static" # Read in albedo from static data file (default type)
        # By default, this uses a file containing bareground albedo without a time component. Snow albedo is specified separately.
        albedo = CL.Bucket.PrescribedBaregroundAlbedo(toml_dict, surface_space)
    elseif albedo_type == "map_temporal" # Read in albedo from data file containing data over time
        # By default, this uses a file containing linearly-interpolated monthly data of clear-sky albedo, generated from CERES.
        albedo = CL.Bucket.PrescribedSurfaceAlbedo{FT}(
            start_date,
            surface_space;
            albedo_file_path = CL.Artifacts.ceres_albedo_dataset_path(),
            varname = "sw_alb_clr",
        )
    elseif albedo_type == "era5" # Read in albedo from ERA5 processed file
        # File path is inferred from start_date following the naming convention: albedo_processed_YYYYMMDD_HHMM.nc
        (isnothing(era5_albedo_file_path) || isempty(era5_albedo_file_path)) &&
            error("era5 albedo type requires era5_albedo_file_path to be specified")
        @info "Using ERA5 albedo from" era5_albedo_file_path
        albedo = CL.Bucket.PrescribedSurfaceAlbedo{FT}(
            start_date,
            surface_space;
            albedo_file_path = era5_albedo_file_path,
            varname = "sw_alb_clr",
            time_interpolation_method = LinearInterpolation(),
        )
    elseif albedo_type == "function" # Use prescribed function of lat/lon for surface albedo
        function α_bareground(coordinate_point)
            (; lat) = coordinate_point
            return typeof(lat)(0.38)
        end
        α_snow = toml_dict["alpha_snow"] # snow albedo
        albedo =
            CL.Bucket.PrescribedBaregroundAlbedo{FT}(α_snow, α_bareground, surface_space)
    else
        error("invalid albedo type $albedo_type")
    end

    # This is the timescale on which snow exponentially damps to zero, in the case where all
    # the snow would melt in time `τc`. It prevents us from having to specially time step in cases where
    # all the snow melts in a single timestep.
    τc = FT(float(dt))
    params = CL.Bucket.BucketModelParameters(toml_dict; albedo, τc)

    # Move the atmosphere height and initial temperature onto the bucket surface
    # space, where we compute fluxes for this land model. In global mode the
    # spaces match, so this is just a rewrap.
    atmos_h = Interfacer.remap(surface_space, atmos_h)
    initial_T = Interfacer.remap(surface_space, initial_T)

    args = (
        params,
        CL.CoupledAtmosphere{FT, typeof(atmos_h)}(atmos_h, gustiness),
        CL.CoupledRadiativeFluxes{FT}(),
        domain,
    )
    model = CL.Bucket.BucketModel{FT, typeof.(args)...}(args...)

    # Overwrite initial conditions with interpolated values from a netcdf file if provided.
    # We expect the file to contain the following variables:
    # - `W`, for subsurface water storage (2D),
    # - `Ws`, for surface water content (2D),
    # - `T`, for soil temperature (3D),
    # - `S`, for snow water equivalent (2D).
    if !isempty(bucket_initial_condition)
        @info "ClimaLand Bucket using land IC file" bucket_initial_condition
        set_ic! =
            CL.Simulations.make_set_initial_state_from_file(bucket_initial_condition, model)
    else
        set_ic! =
            (Y, p, t, model) -> _coupler_set_ic!(
                Y,
                p,
                t,
                model,
                initial_T,
                CL.Simulations.make_set_initial_state_from_atmos_and_parameters(model),
            )
    end

    # Add diagnostics
    if use_land_diagnostics
        global_attribs = Utilities.diagnostics_global_attribs(start_date)
        output_writer = CD.Writers.NetCDFWriter(
            domain.space.subsurface,
            output_dir;
            start_date,
            global_attribs,
        )
        diagnostics = CL.default_diagnostics(
            model,
            start_date,
            output_dir;
            output_writer = output_writer,
            reduction_period = land_diagnostics_period,
            reduction_type = land_diagnostics_reduction,
            dt = float(dt),
            date_last = start_date + Dates.Second(float(tspan[1])),
        )
    else
        diagnostics = nothing
        output_writer = nothing
    end

    # `tspan` can start at a non-zero time when restarting, so start the land model there
    if dt isa ITime
        t0, tf, Δt = tspan..., dt
    else
        t0, tf, Δt = promote(ITime.((tspan..., dt); epoch = start_date)...)
    end

    # Choose the timestepping algorithm
    timestepper = CTS.ExplicitAlgorithm(CTS.RK4())
    simulation = CL.Simulations.LandSimulation(
        t0,
        tf,
        Δt,
        model;
        outdir = output_dir,
        set_ic!,
        user_callbacks = (),
        diagnostics,
        timestepper,
        updateat = dt_drivers,
    )

    # Scratch buffers for the bucket's turbulent fluxes, profile state, and
    # screen-level values, computed from one solve per coupling step.
    flux_names = propertynames(simulation._integrator.p.bucket.turbulent_fluxes)
    buf_names = (flux_names..., :T_sfc, :q_sfc, :ustar, :ζ, :Δz_eff)
    flux_buffer =
        CC.Fields.zeros(NamedTuple{buf_names, NTuple{length(buf_names), FT}}, surface_space)
    screen_buffer =
        CC.Fields.zeros(NamedTuple{(:T, :q, :u, :g_h), NTuple{4, FT}}, surface_space)

    return BucketSimulation(
        model,
        simulation._integrator,
        area_fraction,
        flux_buffer,
        screen_buffer,
        output_writer,
    )
end

# extensions required by Interfacer
Interfacer.get_field(sim::BucketSimulation, ::Val{:area_fraction}) = sim.area_fraction
Interfacer.update_field!(sim::BucketSimulation, ::Val{:area_fraction}, field) =
    sim.area_fraction .= field
Interfacer.get_field(sim::BucketSimulation, ::Val{:emissivity}) =
    CL.surface_emissivity(sim.model, sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::BucketSimulation, ::Val{:roughness_buoyancy}) =
    sim.model.parameters.z_0b
Interfacer.get_field(sim::BucketSimulation, ::Val{:roughness_momentum}) =
    sim.model.parameters.z_0m
Interfacer.get_field(sim::BucketSimulation, ::Val{:surface_direct_albedo}) =
    CL.surface_albedo(sim.model, sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::BucketSimulation, ::Val{:surface_diffuse_albedo}) =
    CL.surface_albedo(sim.model, sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::BucketSimulation, ::Val{:surface_temperature}) =
    CL.component_temperature(sim.model, sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::BucketSimulation, ::Val{:roughness_model}) = :constant

"""
    Interfacer.get_field(sim::BucketSimulation, ::Val{:energy})

Extension of Interfacer.get_field that provides the total energy contained in the bucket,
computed from the temperature of the bucket and also including the latent heat of fusion
of frozen water in the snow.

This method is required by the ConservationChecker to check energy conservation.
"""
Interfacer.get_field(sim::BucketSimulation, ::Val{:energy}) =
    sim.integrator.p.bucket.total_energy

"""
    Interfacer.get_field(sim::BucketSimulation, ::Val{:water})

Extension of Interfacer.get_field that provides the total water contained in the bucket.
The total water contained in the bucket is the sum of the subsurface water storage `W`,
the snow water equivalent `σS`, and surface water content `Ws`.

This method is required by the ConservationChecker to check water conservation.
"""
function Interfacer.get_field(sim::BucketSimulation, ::Val{:water})
    ρ_cloud_liq = CL.LP.ρ_cloud_liq(sim.model.parameters.earth_param_set)
    return sim.integrator.p.bucket.total_water .* ρ_cloud_liq # kg water / m2
end

"""
    Interfacer.progress(land_sim::BucketSimulation, cs)

Extension of `Interfacer.progress` for the bucket land model.

Output some useful stats with a frequency determined by the `land_progress_interval`
config option.
"""
function Interfacer.progress(land_sim::BucketSimulation, cs)
    (; u, p) = land_sim.integrator
    F_turb = p.bucket.turbulent_fluxes.lhf .+ p.bucket.turbulent_fluxes.shf

    (T_sfc_min, T_sfc_max) = (minimum(p.bucket.T_sfc), maximum(p.bucket.T_sfc))
    (W_min, W_max) = (minimum(u.bucket.W), maximum(u.bucket.W))
    σS_max = maximum(u.bucket.σS)
    (F_turb_min, F_turb_max) = (minimum(F_turb), maximum(F_turb))

    if ClimaComms.iamroot(ClimaComms.context(cs))
        @info "Land | time: $(Interfacer.current_date(cs, land_sim.integrator.t)), iteration: $(land_sim.integrator.step), " *
              "extrema(T_sfc): ($(round(T_sfc_min, digits = 2)), $(round(T_sfc_max, digits = 2))) K, " *
              "extrema(W): ($(round(W_min, sigdigits = 3)), $(round(W_max, sigdigits = 3))) m, " *
              "maximum(σS): $(round(σS_max, sigdigits = 3)) m, " *
              "extrema(F_turb): ($(round(F_turb_min, sigdigits = 3)), $(round(F_turb_max, sigdigits = 3))) W/m²"
    end
    return nothing
end

function Interfacer.update_field!(
    sim::BucketSimulation,
    ::Val{:liquid_precipitation},
    field,
)
    ρ_liq = LP.ρ_cloud_liq(sim.model.parameters.earth_param_set)
    Interfacer.remap!(sim.integrator.p.drivers.P_liq, field ./ ρ_liq)
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:SW_d}, field)
    Interfacer.remap!(sim.integrator.p.drivers.SW_d, field)
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:LW_d}, field)
    Interfacer.remap!(sim.integrator.p.drivers.LW_d, field)
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:air_temperature}, field)
    Interfacer.remap!(sim.integrator.p.drivers.T, field)
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:air_pressure}, field)
    Interfacer.remap!(sim.integrator.p.drivers.P, field)
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:air_humidity}, field)
    Interfacer.remap!(sim.integrator.p.drivers.q, field)
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:air_velocity}, u_int, v_int)
    Interfacer.remap!(sim.integrator.p.bucket.scratch1, u_int)
    Interfacer.remap!(sim.integrator.p.bucket.scratch2, v_int)
    sim.integrator.p.drivers.u .= StaticArrays.SVector.(
        sim.integrator.p.bucket.scratch1,
        sim.integrator.p.bucket.scratch2,
    )
end
function Interfacer.update_field!(sim::BucketSimulation, ::Val{:snow_precipitation}, field)
    ρ_liq = LP.ρ_cloud_liq(sim.model.parameters.earth_param_set)
    Interfacer.remap!(sim.integrator.p.drivers.P_snow, field ./ ρ_liq)
end


Interfacer.close_output_writers(sim::BucketSimulation) =
    isnothing(sim.output_writer) || close(sim.output_writer)

Interfacer.reinitialize_diagnostics!(sim::BucketSimulation) =
    CD.reinitialize!(sim.integrator)

"""
   FieldExchanger.import_atmos_fields!(csf, sim::BucketSimulation, atmos_sim)

Import non-default coupler fields from the atmosphere simulation into the coupler fields.
These include the diffuse fraction of light, shortwave and longwave downwelling radiation,
air pressure, and CO2 concentration.

The default coupler fields will be imported by the default method implemented in
FieldExchanger.jl.
"""
function FieldExchanger.import_atmos_fields!(csf, sim::BucketSimulation, atmos_sim)
    Interfacer.get_field!(csf.P_atmos, atmos_sim, Val(:air_pressure))
    return nothing
end

"""
Extend Interfacer.add_coupler_fields! to add the fields required for BucketSimulation.

The fields added are:
- `:P_atmos`
"""
function Interfacer.add_coupler_fields!(coupler_field_names, ::BucketSimulation)
    bucket_coupler_fields = [:P_atmos]
    push!(coupler_field_names, bucket_coupler_fields...)
end

## Extend functions for land-specific flux calculation
"""
    compute_surface_fluxes!(csf, sim::BucketSimulation, atmos_sim, thermo_params, accumulator = nothing)

This function computes surface fluxes between the bucket simulation and the atmosphere.

The bucket computes its turbulent fluxes into its own cache fields rather than into the
coupler fields, so we cannot use the generic `FluxCalculator.update_flux_fields!`. Instead:

1. Compute the turbulent fluxes and Monin-Obukhov profile state into `sim.flux_buffer` via
   `CL.turbulent_fluxes_at_a_point`. For a bucket that steps every coupling step
   (`dt_land <= Δt_cpl`), copy the flux fields into `p.bucket.turbulent_fluxes`. For one
   that steps less often, `p.bucket.turbulent_fluxes` keeps the time-averaged fluxes it
   steps with until the accumulator pushes the next average (see `flux_buffer` in
   `BucketSimulation`).
2. Remap each flux component to the coupler boundary space, including the
   `vapor_flux` (m/s) → `F_turb_moisture` (kg/m²/s) unit conversion. For a bucket that
   steps less often than the coupler, also add the fluxes to the accumulator.
3. Reconstruct `T_2m` and `q_2m` from the same solve into `sim.screen_buffer` via
   `CL.screen_level_values`, remap them, and add them to `csf` with
   `FluxCalculator.add_screen_level_values!`.

# Arguments
- `csf`: [CC.Fields.Field] containing a NamedTuple of turbulent flux and screen-level
  fields: `F_turb_ρτxz`, `F_turb_ρτyz`, `F_lh`, `F_sh`, `F_turb_moisture`, `T_2m`, `q_2m`.
- `sim`: [BucketSimulation] the bucket simulation to compute fluxes for.
- `atmos_sim`: [Interfacer.AbstractAtmosSimulation] the atmosphere simulation to compute fluxes with.
- `thermo_params`: [ClimaParams.ThermodynamicParameters] the thermodynamic parameters for the simulation.
- `accumulator`: `FluxAccumulator` for a bucket with `dt_land > Δt_cpl`; `nothing` (default)
  for one that steps every coupling step.
"""
function FluxCalculator.compute_surface_fluxes!(
    csf,
    sim::BucketSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    Y, p, model = sim.integrator.u, sim.integrator.p, sim.model
    buf = sim.flux_buffer

    coupled_atmos = sim.model.atmos
    T_sfc = CL.component_temperature(model, Y, p)
    q_sfc = CL.component_specific_humidity(model, Y, p)
    roughness_model = CL.surface_roughness_model(model, Y, p)
    update_T_sfc = CL.get_update_surface_temperature_function(model, Y, p)
    update_q_sfc = CL.get_update_surface_humidity_function(model, Y, p)
    h_sfc = CL.surface_height(model, Y, p)
    displ = CL.surface_displacement_height(model, Y, p)
    update_∂T_sfc∂T = CL.get_∂T_sfc∂T_function(model, Y, p)
    update_∂q_sfc∂T = CL.get_∂q_sfc∂T_function(model, Y, p)
    earth_param_set = CL.get_earth_param_set(model)
    gustiness = SF.ConstantGustinessSpec(coupled_atmos.gustiness)

    buf .= CL.turbulent_fluxes_at_a_point.(
        Val(propertynames(buf)),
        p.drivers.P,
        p.drivers.T,
        p.drivers.q,
        p.drivers.u,
        coupled_atmos.h,
        T_sfc,
        q_sfc,
        roughness_model,
        update_T_sfc,
        update_q_sfc,
        h_sfc,
        displ,
        update_∂T_sfc∂T,
        update_∂q_sfc∂T,
        gustiness,
        SF.ReferenceAboveSurface(),
        earth_param_set,
    )

    # A bucket that steps every coupling step steps with these fluxes. One that
    # steps less often keeps the time-averaged fluxes in `p.bucket.turbulent_fluxes`
    # until the accumulator pushes the next average.
    if isnothing(accumulator)
        flux_names = Val(propertynames(p.bucket.turbulent_fluxes))
        p.bucket.turbulent_fluxes .= CL.select_fluxes.(flux_names, buf)
    end

    # Per-component: remap bucket-space src into `csf.scalar_temp1`, area-mask, add the
    # area-weighted contribution to `csf.F_*`, and (slow case) also add the masked value
    # to the accumulator.
    area_fraction = Interfacer.get_field(sim, Val(:area_fraction))

    Interfacer.remap!(csf.scalar_temp1, buf.lhf)
    @. csf.scalar_temp1 =
        ifelse(area_fraction ≈ 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_lh += csf.scalar_temp1 * area_fraction
    isnothing(accumulator) || (@. accumulator.F_lh += csf.scalar_temp1)

    Interfacer.remap!(csf.scalar_temp1, buf.shf)
    @. csf.scalar_temp1 =
        ifelse(area_fraction ≈ 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_sh += csf.scalar_temp1 * area_fraction
    isnothing(accumulator) || (@. accumulator.F_sh += csf.scalar_temp1)

    # vapor_flux (m/s) → F_turb_moisture (kg/m²/s) unit conversion
    ρ_liq = LP.ρ_cloud_liq(sim.model.parameters.earth_param_set)
    Interfacer.remap!(csf.scalar_temp1, buf.vapor_flux .* ρ_liq)
    @. csf.scalar_temp1 =
        ifelse(area_fraction ≈ 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_turb_moisture += csf.scalar_temp1 * area_fraction
    isnothing(accumulator) || (@. accumulator.F_turb_moisture += csf.scalar_temp1)

    Interfacer.remap!(csf.scalar_temp1, buf.ρτxz)
    @. csf.scalar_temp1 =
        ifelse(area_fraction ≈ 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_turb_ρτxz += csf.scalar_temp1 * area_fraction
    isnothing(accumulator) || (@. accumulator.F_turb_ρτxz += csf.scalar_temp1)

    Interfacer.remap!(csf.scalar_temp1, buf.ρτyz)
    @. csf.scalar_temp1 =
        ifelse(area_fraction ≈ 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_turb_ρτyz += csf.scalar_temp1 * area_fraction
    isnothing(accumulator) || (@. accumulator.F_turb_ρτyz += csf.scalar_temp1)

    FT = eltype(p.drivers.T)
    sim.screen_buffer .= CL.screen_level_values.(
        buf.T_sfc,
        buf.q_sfc,
        buf.ustar,
        buf.ζ,
        buf.Δz_eff,
        model.parameters.z_0m,
        model.parameters.z_0b,
        p.drivers.T,
        p.drivers.q,
        FT(FluxCalculator.SCREEN_HEIGHT),
        FT(FluxCalculator.ANEMOMETER_HEIGHT),
        earth_param_set,
    )
    Interfacer.remap!(csf.scalar_temp1, sim.screen_buffer.T)
    Interfacer.remap!(csf.scalar_temp2, sim.screen_buffer.q)
    FluxCalculator.add_screen_level_values!(
        csf,
        area_fraction,
        csf.scalar_temp1,
        csf.scalar_temp2,
    )

    isnothing(accumulator) || (accumulator.n_steps[] += 1)

    return nothing
end

"""
    FluxCalculator.update_turbulent_fluxes!(sim::BucketSimulation, fields)

Push the time-averaged coupler-boundary-space turbulent fluxes from a slow bucket's
`FluxAccumulator` back into the bucket's BC fields in `p.bucket.turbulent_fluxes`. Called
by `push_and_reset!` immediately before each bucket step. (Fast buckets skip this entirely:
`compute_surface_fluxes!` copies the fluxes from `sim.flux_buffer` into
`p.bucket.turbulent_fluxes` directly.)

Remaps each component from boundary space to bucket surface space, and applies the
F_turb_moisture (kg/m²/s) → vapor_flux (m/s) unit conversion.
"""
function FluxCalculator.update_turbulent_fluxes!(sim::BucketSimulation, fields)
    bucket_dest = sim.integrator.p.bucket.turbulent_fluxes
    Interfacer.remap!(bucket_dest.lhf, fields.F_lh)
    Interfacer.remap!(bucket_dest.shf, fields.F_sh)
    ρ_liq = LP.ρ_cloud_liq(sim.model.parameters.earth_param_set)
    Interfacer.remap!(bucket_dest.vapor_flux, fields.F_turb_moisture ./ ρ_liq) # TODO: account for sublimation
    Interfacer.remap!(bucket_dest.ρτxz, fields.F_turb_ρτxz)
    Interfacer.remap!(bucket_dest.ρτyz, fields.F_turb_ρτyz)
    return nothing
end


"""
    FieldExchanger.accumulated_coupler_fields(sim::BucketSimulation)

The bucket reads the near-surface atmospheric state in `update_sim!` alongside
radiation and precipitation, so a bucket stepping more slowly than the coupler
must have all of them averaged over its timestep.
"""
function FieldExchanger.accumulated_coupler_fields(::BucketSimulation)
    return (:SW_d, :LW_d, :P_liq, :P_snow, :T_atmos, :P_atmos, :q_tot_atmos, :u_int, :v_int)
end

"""
    update_sim!(sim::BucketSimulation, csf)

Updates the surface component model cache with the current coupler fields besides turbulent fluxes.

# Arguments
- `sim`: [Interfacer.AbstractSurfaceSimulation] containing a surface model simulation object.
- `csf`: [NamedTuple] containing coupler fields.
"""
function FieldExchanger.update_sim!(sim::BucketSimulation, csf)
    # radiative fluxes
    Interfacer.update_field!(sim, Val(:SW_d), csf.SW_d)
    Interfacer.update_field!(sim, Val(:LW_d), csf.LW_d)

    # precipitation
    Interfacer.update_field!(sim, Val(:liquid_precipitation), csf.P_liq)
    Interfacer.update_field!(sim, Val(:snow_precipitation), csf.P_snow)

    # Update fields for turbulent flux calculations
    # For the BucketSimulation, the coupler uses CL.turbulent_fluxes to calculate surface fluxes,
    # so we need to update the following fields in p.drivers in the bucket cache.
    Interfacer.update_field!(sim, Val(:air_velocity), csf.u_int, csf.v_int)
    Interfacer.update_field!(sim, Val(:air_temperature), csf.T_atmos)
    Interfacer.update_field!(sim, Val(:air_pressure), csf.P_atmos)
    Interfacer.update_field!(sim, Val(:air_humidity), csf.q_tot_atmos)
    return nothing
end

"""
    Interfacer.set_cache!(sim::BucketSimulation, csf)

Set cache variables that cannot be initialized before the initial exchange.
This must be called after radiation, so that `p.drivers`
is filled with the initial radiation fluxes, and these can be propagated
to the rest of the cache (e.g. in canopy radative transfer).

This function does not set all the cache variables, because many are computed
as part of the tendendencies.
"""
function Interfacer.set_cache!(sim::BucketSimulation, csf)
    bucket_set_initial_cache! = CL.make_set_initial_cache(sim.model)
    bucket_set_initial_cache!(sim.integrator.p, sim.integrator.u, sim.integrator.t)

    return nothing
end

"""
    Checkpointer.get_model_prog_state(sim::BucketSimulation)

Extension of Checkpointer.get_model_prog_state to get the model state.
"""
function Checkpointer.get_model_prog_state(sim::BucketSimulation)
    return sim.integrator.u.bucket
end

function Checkpointer.get_model_cache(sim::BucketSimulation)
    return sim.integrator.p
end

function Checkpointer.get_cache_ignore(::BucketSimulation)
    return Set([:rc, :params, :dss_buffer_2d, :dss_buffer_3d])
end

# Additional BucketSimulation getter methods for plotting debug fields
Interfacer.get_field(sim::BucketSimulation, ::Val{:σS}) = sim.integrator.u.bucket.σS
Interfacer.get_field(sim::BucketSimulation, ::Val{:Ws}) = sim.integrator.u.bucket.Ws
Interfacer.get_field(sim::BucketSimulation, ::Val{:W}) = sim.integrator.u.bucket.W

Plotting.debug_plot_fields(sim::BucketSimulation) =
    (:area_fraction, :surface_temperature, :σS, :Ws, :W)
