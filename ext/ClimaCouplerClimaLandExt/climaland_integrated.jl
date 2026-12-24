"""
    ClimaLandSimulation{M, I, A, S, OW}

The integrated ClimaLand model simulation object.

It contains the following objects:
- `model::M`: The `ClimaLand.LandModel`.
- `integrator::I`: The integrator used in timestepping this model.
- `area_fraction::A`: A ClimaCore Field on the boundary space representing the surface area fraction of this component model.
- `T_2m::S`: Screen-level air temperature [K] on the land surface space, ClimaLand's `t2m`
  diagnostic of the last land step.
- `q_2m::S`: Screen-level specific humidity [kg/kg] on the land surface space, ClimaLand's
  `q2m` diagnostic of the last land step.
- `output_writer::OW`: The diagnostic output writer.

ClimaLand evaluates `t2m` and `q2m` on demand from the flux solves stored in its cache and
the atmospheric forcing in its cache field `p.drivers`. The coupler evaluates them right
after each land step, while `p.drivers` still holds the forcing of those solves (when the
land steps every coupling step), and keeps them in `T_2m` and `q_2m` because `exchange!`
overwrites `p.drivers` before `turbulent_fluxes!` adds them to the coupler fields.
"""
struct ClimaLandSimulation{
    M <: CL.LandModel,
    I,
    A <: CC.Fields.Field,
    S <: CC.Fields.Field,
    OW,
} <: Interfacer.AbstractImplicitFluxSimulation
    model::M
    integrator::I
    area_fraction::A
    T_2m::S
    q_2m::S
    output_writer::OW
end

"""
    Interfacer.LandSimulation(::Type{FT}, ::Val{:integrated}; kwargs...)

Extension of the generic LandSimulation constructor for the integrated ClimaLand model.
"""
function Interfacer.LandSimulation(::Type{FT}, ::Val{:integrated}; kwargs...) where {FT}
    return ClimaLandSimulation(FT; kwargs...)
end

"""
    ClimaLandSimulation(
        ::Type{FT};
        dt::TT,
        tspan::Tuple{TT, TT},
        start_date::Dates.DateTime,
        output_dir::String,
        area_fraction,
        surface_space,
        nelements_vert::Int = 15,
        depth::FT = FT(15),
        dz_tuple::Tuple{FT, FT} = FT.((3.0, 0.05)),
        surface_elevation = nothing,
        land_spun_up_ic::Bool = true,
        atmos_h,
        initial_T,
        use_land_diagnostics::Bool = true,
        coupled_param_dict = LP.create_toml_dict(FT),
        era5_initial_condition_dir::Union{Nothing,String} = nothing,
        lai_source::String = "modis_monthly",
        gustiness::FT = FT(1),
        dt_drivers::ITime = ITime(3600),
    ) where {FT, TT <: Union{Float64, ITime}}

Creates a ClimaLandSimulation object containing a land domain,
a ClimaLand.LandModel, and an integrator.

This type of model contains a canopy model, soil model, snow model, and
soil CO2 model. Specific details about the complexity of the model
can be found in the ClimaLand.jl documentation.

`dt_drivers` is a number of seconds (as an ITime) describing how often to
update the zenith angle. The CouplerSimulation setup sets this equal to
the callback period that the atmosphere uses to update radiation.

# Arguments
- `era5_initial_condition_dir = nothing`: Directory of ERA5 initial conditions. Unless
  `land_spun_up_ic` is set, the land starts from the ERA5-Land state of `start_date` in it,
  with its snow. Without it, the land starts from the atmosphere's state with no snow.
- `lai_source::String = "modis_monthly"`: Source for leaf area index data. Options:
  - `"modis_monthly"`: Time-varying LAI from full MODIS monthly data (default)
  - `"modis_monthly_climatology"`: Time-varying LAI from MODIS monthly climatology (uses PeriodicCalendar)
"""
function ClimaLandSimulation(
    ::Type{FT};
    dt::TT,
    tspan::Tuple{TT, TT},
    start_date::Dates.DateTime,
    output_dir::String,
    area_fraction,
    surface_space,
    nelements_vert::Int = 15,
    depth::FT = FT(15),
    dz_tuple::Tuple{FT, FT} = FT.((3.0, 0.05)),
    surface_elevation = nothing,
    land_spun_up_ic::Bool = true,
    atmos_h,
    initial_T,
    use_land_diagnostics::Bool = true,
    land_diagnostics_period::Symbol = :monthly,
    land_diagnostics_reduction::Symbol = :average,
    coupled_param_dict = LP.create_toml_dict(FT),
    era5_initial_condition_dir::Union{Nothing, String} = nothing,
    lai_source::String = "modis_monthly",
    gustiness::FT = FT(1),
    dt_drivers::ITime = ITime(3600),
    extra_kwargs...,
) where {FT, TT <: Union{Float64, ITime}}
    toml_dict = coupled_param_dict

    # Note that this does not take into account topography of the surface, which is OK for this land model.
    # But it must be taken into account when computing surface fluxes, for Δz.
    domain = @timed_log "ClimaLand: created domain" make_land_domain(
        surface_space,
        depth;
        nelements_vert,
        dz_tuple,
    )
    # In global mode this is the space we were handed; in column mode ClimaLand
    # builds its own `PointSpace` for the column, so take it from the domain.
    surface_space = domain.space.surface
    subsurface_space = domain.space.subsurface

    # Move the atmosphere height and initial temperature onto the land surface
    # space, where we compute fluxes for this land model. In global mode the
    # spaces match, so this is just a rewrap.
    atmos_h = Interfacer.remap(surface_space, atmos_h)
    initial_T = Interfacer.remap(surface_space, initial_T)
    # If provided, move surface elevation to the surface space; otherwise use zero elevation
    if isnothing(surface_elevation)
        surface_elevation = CC.Fields.zeros(surface_space)
    else
        surface_elevation = Interfacer.remap(surface_space, surface_elevation)
    end
    # `tspan` can contain non-zero values (e.g. (720.0, 900.0)) when restarting
    sim_start_date = start_date + Dates.Second(float(tspan[1]))
    sim_stop_date = start_date + Dates.Second(float(tspan[2]))

    # Set up atmosphere and radiation forcing
    forcing = (;
        atmos = CL.CoupledAtmosphere{FT, typeof(atmos_h)}(atmos_h, gustiness),
        radiation = CL.CoupledRadiativeFluxes{FT}(
            sim_start_date;
            latitude = CC.Fields.coordinate_field(domain.space.surface).lat,
            longitude = CC.Fields.coordinate_field(domain.space.surface).long,
            toml_dict,
        ),
    )

    # Set up leaf area index (LAI)
    if lai_source == "modis_monthly"
        # Full monthly MODIS LAI data
        LAI = @timed_log "ClimaLand: read MODIS LAI" CL.prescribed_lai_modis(
            surface_space,
            sim_start_date,
            sim_stop_date;
            time_interpolation_method = LinearInterpolation(),
        )
    elseif lai_source == "modis_monthly_climatology"
        # MODIS LAI monthly climatology
        LAI = CL.prescribed_climatological_lai_modis(
            surface_space,
            LinearInterpolation(PeriodicCalendar(Dates.Year(1), Dates.DateTime(2000))),
        )
    else
        error(
            "Unknown lai_source: $lai_source. Must be \"modis_monthly\" or \"modis_monthly_climatology\"",
        )
    end

    prognostic_land_components = (:canopy, :snow, :soil, :soilco2)
    model = @timed_log "ClimaLand: constructed LandModel" CL.LandModel{FT}(
        forcing,
        LAI,
        toml_dict,
        domain,
        dt;
        prognostic_land_components,
    )

    # Set up diagnostics
    if use_land_diagnostics
        global_attribs = Utilities.diagnostics_global_attribs(start_date)
        output_writer = CD.Writers.NetCDFWriter(
            subsurface_space,
            output_dir;
            start_date,
            global_attribs,
        )
        diagnostics = @timed_log "ClimaLand: set up diagnostics" CL.default_diagnostics(
            model,
            start_date,
            output_dir;
            output_writer = output_writer,
            output_vars = :short,
            reduction_period = land_diagnostics_period,
            reduction_type = land_diagnostics_reduction,
            dt = float(dt),
            date_last = sim_start_date,
        )
    else
        output_writer = nothing
        diagnostics = nothing
    end

    # Define functions to set initial conditions
    if !land_spun_up_ic && !isnothing(era5_initial_condition_dir)
        land_ic_path = Input.era5_paths(era5_initial_condition_dir, start_date).land_ic_path
        isfile(land_ic_path) || error(
            "No ERA5-Land initial condition at $land_ic_path. Fetch it with " *
            "ClimaCoupler.Input.ERA5.fetch_initial_conditions(start_date; dir).",
        )
        @info "ClimaLand: using land IC file" land_ic_path
        set_ic_land! = CL.Simulations.make_set_initial_state_from_era5land(land_ic_path)
        extrapolation_bc =
            (Interpolations.Periodic(), Interpolations.Flat(), Interpolations.Flat())
        interpolation_method = Interpolations.Linear() # this matches the Linear interpolation used in the land IC function as well
        surface_T = SpaceVaryingInput(
            land_ic_path,
            "skt",
            domain.space.surface;
            regridder_type = :InterpolationsRegridder,
            regridder_kwargs = (; extrapolation_bc, interpolation_method),
        )
    elseif land_spun_up_ic
        # Use artifact spun-up initial conditions
        ic_path = CL.Artifacts.soil_ic_2008_50m_path()
        @info "ClimaLand: using land IC file" ic_path
        set_ic_land! =
            @timed_log "ClimaLand: read spun-up initial condition" CL.Simulations.make_set_initial_state_from_file(
                ic_path,
                model;
                enforce_constraints = true,
            )
        surface_T = initial_T
    else
        set_ic_land! =
            CL.Simulations.make_set_initial_state_from_atmos_and_parameters(model)
        surface_T = initial_T
    end
    set_ic! =
        (Y, p, t, model) ->
            _coupler_set_ic!(Y, p, t, model, surface_T, surface_elevation, set_ic_land!)
    # `tspan` can start at a non-zero time when restarting, so start the land model there
    if dt isa ITime
        t0, tf, Δt = tspan..., dt
    else
        t0, tf, Δt = promote(ITime.((tspan..., dt); epoch = start_date)...)
    end
    simulation =
        @timed_log "ClimaLand: initialized LandSimulation" CL.Simulations.LandSimulation(
            t0,
            tf,
            Δt,
            model;
            outdir = output_dir,
            set_ic!,
            user_callbacks = (),
            diagnostics,
            updateat = dt_drivers,
        )

    # Initialize the surface emissivity so the atmosphere can compute radiation.
    # Otherwise, it's initialized to 0 which causes NaNs in the radiation calculation.
    @. simulation._integrator.p.ϵ_sfc = FT(1)

    # Initialize the surface temperature so the atmosphere can compute radiation.
    @. simulation._integrator.p.T_sfc = simulation._integrator.u.canopy.energy.T

    return ClimaLandSimulation(
        simulation.model,
        simulation._integrator,
        area_fraction,
        CC.Fields.zeros(surface_space),
        CC.Fields.zeros(surface_space),
        output_writer,
    )
end

###############################################################################
### Functions required by ClimaCoupler.jl for a AbstractSurfaceSimulation
###############################################################################

Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:area_fraction}) = sim.area_fraction
Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:area_fraction}, field) =
    sim.area_fraction .= field
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:emissivity}) = sim.integrator.p.ϵ_sfc
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:energy}) =
    CL.total_energy(sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:surface_direct_albedo}) =
    CL.surface_albedo(sim.model, sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:surface_diffuse_albedo}) =
    CL.surface_albedo(sim.model, sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:water}) =
    CL.total_water(sim.integrator.u, sim.integrator.p)
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:surface_temperature}) =
    sim.integrator.p.T_sfc
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:roughness_model}) = :constant
"""
    Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:runoff})

Return the total (surface plus subsurface) soil runoff as a liquid water mass flux
[kg m⁻² s⁻¹]. The result is stored in the land cache's `scratch1`, which land
updates overwrite.
"""
function Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:runoff})
    (; u, p) = sim.integrator
    (; parameters, boundary_conditions) = sim.model.soil
    ρ_liq = LP.ρ_cloud_liq(parameters.earth_param_set)
    runoff = CL.Soil.Runoff.get_total_runoff(boundary_conditions.top.runoff, u, p)
    p.scratch1 .= ρ_liq .* runoff
    return p.scratch1
end

# Update fields stored in land drivers
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:diffuse_fraction}, field)
    Interfacer.remap!(sim.integrator.p.drivers.frac_diff, field)
end
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:air_temperature}, field)
    Interfacer.remap!(sim.integrator.p.drivers.T, field)
end
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:air_pressure}, field)
    Interfacer.remap!(sim.integrator.p.drivers.P, field)
end
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:air_humidity}, field)
    Interfacer.remap!(sim.integrator.p.drivers.q, field)
end
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:c_co2}, field)
    Interfacer.remap!(sim.integrator.p.drivers.c_co2, field)
end
function Interfacer.update_field!(
    sim::ClimaLandSimulation,
    ::Val{:liquid_precipitation},
    field,
)
    # Arbitrarily take parameters from the soil (they are the same for all land sub-components)
    ρ_liq = (LP.ρ_cloud_liq(sim.model.soil.parameters.earth_param_set))
    Interfacer.remap!(sim.integrator.p.drivers.P_liq, field ./ ρ_liq)
end
function Interfacer.update_field!(
    sim::ClimaLandSimulation,
    ::Val{:snow_precipitation},
    field,
)
    # Arbitrarily take parameters from the soil (they are the same for all land sub-components)
    ρ_liq = (LP.ρ_cloud_liq(sim.model.soil.parameters.earth_param_set))
    Interfacer.remap!(sim.integrator.p.drivers.P_snow, field ./ ρ_liq)
end
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:LW_d}, field)
    Interfacer.remap!(sim.integrator.p.drivers.LW_d, field)
end
function Interfacer.update_field!(sim::ClimaLandSimulation, ::Val{:SW_d}, field)
    Interfacer.remap!(sim.integrator.p.drivers.SW_d, field)
end
function Interfacer.update_field!(
    sim::ClimaLandSimulation,
    ::Val{:air_velocity},
    u_int,
    v_int,
)
    Interfacer.remap!(sim.integrator.p.scratch1, u_int)
    Interfacer.remap!(sim.integrator.p.scratch2, v_int)
    sim.integrator.p.drivers.u .=
        StaticArrays.SVector.(sim.integrator.p.scratch1, sim.integrator.p.scratch2)
end


Interfacer.close_output_writers(sim::ClimaLandSimulation) =
    isnothing(sim.output_writer) || close(sim.output_writer)

Interfacer.reinitialize_diagnostics!(sim::ClimaLandSimulation) =
    CD.reinitialize!(sim.integrator)

function FieldExchanger.update_sim!(sim::ClimaLandSimulation, csf)
    # update fields for radiative transfer
    Interfacer.update_field!(sim, Val(:diffuse_fraction), csf.diffuse_fraction)
    Interfacer.update_field!(sim, Val(:SW_d), csf.SW_d)
    Interfacer.update_field!(sim, Val(:LW_d), csf.LW_d)

    # update fields for canopy conductance and photosynthesis
    Interfacer.update_field!(sim, Val(:c_co2), csf.c_co2)
    Interfacer.update_field!(sim, Val(:air_temperature), csf.T_atmos)
    Interfacer.update_field!(sim, Val(:air_pressure), csf.P_atmos)
    Interfacer.update_field!(sim, Val(:air_humidity), csf.q_tot_atmos)

    # precipitation
    Interfacer.update_field!(sim, Val(:liquid_precipitation), csf.P_liq)
    Interfacer.update_field!(sim, Val(:snow_precipitation), csf.P_snow)

    # Update fields for turbulent flux calculations
    # For the IntegratedSimulation, the land step computes surface fluxes,
    # so we need to update the following fields in p.drivers in the land cache.
    Interfacer.update_field!(sim, Val(:air_velocity), csf.u_int, csf.v_int)
end

"""
   FieldExchanger.import_atmos_fields!(csf, sim::ClimaLandSimulation, atmos_sim)

Import non-default coupler fields from the atmosphere simulation into the coupler fields.
These include the diffuse fraction of light, shortwave and longwave downwelling radiation,
air pressure, and CO2 concentration.

The default coupler fields will be imported by the default method implemented in
FieldExchanger.jl.
"""
function FieldExchanger.import_atmos_fields!(csf, sim::ClimaLandSimulation, atmos_sim)
    Interfacer.get_field!(csf.diffuse_fraction, atmos_sim, Val(:diffuse_fraction))
    Interfacer.get_field!(csf.SW_d, atmos_sim, Val(:SW_d))
    Interfacer.get_field!(csf.LW_d, atmos_sim, Val(:LW_d))
    Interfacer.get_field!(csf.P_atmos, atmos_sim, Val(:air_pressure))
    # CO2 is a scalar for now so it doesn't need remapping
    csf.c_co2 .= Interfacer.get_field(atmos_sim, Val(:co2))
    return nothing
end

"""
Extend Interfacer.add_coupler_fields! to add the fields required for ClimaLandSimulation.

The fields added are:
- `:diffuse_fraction` (for radiative transfer)
- `:c_co2` (for photosynthesis, biogeochemistry)
- `:P_atmos` (for canopy conductance)
- `:T_atmos` (for canopy conductance)
- `:q_tot_atmos` (for canopy conductance)
- `P_liq` (for moisture fluxes)
- `P_snow` (for moisture fluxes)
"""
function Interfacer.add_coupler_fields!(coupler_field_names, ::ClimaLandSimulation)
    land_coupler_fields =
        [:diffuse_fraction, :c_co2, :P_atmos, :T_atmos, :q_tot_atmos, :P_liq, :P_snow]
    push!(coupler_field_names, land_coupler_fields...)
end

function Checkpointer.get_model_prog_state(sim::ClimaLandSimulation)
    return sim.integrator.u
end

function Checkpointer.get_model_cache(sim::ClimaLandSimulation)
    return sim.integrator.p
end

function Checkpointer.get_cache_ignore(::ClimaLandSimulation)
    return Set([
        :dss_buffer_2d,
        :dss_buffer_3d,
        :scratch1,
        :scratch2,
        :scratch3,
        :sfc_scratch,
        :subsfc_scratch,
    ])
end

## Extend functions for land-specific flux calculation
"""
    compute_surface_fluxes!(csf, sim::ClimaLandSimulation, atmos_sim, thermo_params, accumulator = nothing)

This function computes surface fluxes between the integrated land model
simulation and the atmosphere.

Update the input coupler surface fields `csf` in-place with the computed fluxes
for this model. These are then summed using area-weighting across all surface
models to get the total fluxes. Fluxes where the area fraction is zero are set to zero.

The integrated land model requires fluxes to be computed implicitly, so they are
computed in the land model's internal `step!` function, where they can be solved for
at the same time as canopy temperature. As a result, this function does not actually compute
the fluxes, and some inputs are unused. However, it does access them from the land cache, combine
them to get the total fluxes for the integrated land model, and update the coupler fields in-place.

Because the integrated land model is composed of multiple sub-components, the
fluxes are computed for each sub-component and then combined here to get the total for this model.
The land model cache contains the computed fluxes for each sub-component. This function also
updates `sim.T_2m` and `sim.q_2m` from the Monin-Obukhov profiles of the sub-component flux
solves.

# Arguments
- `csf`: [CC.Fields.Field] containing a NamedTuple of turbulent flux and screen-level
  fields: `F_turb_ρτxz`, `F_turb_ρτyz`, `F_lh`, `F_sh`, `F_turb_moisture`, `T_2m`, `q_2m`.
- `sim`: [ClimaLandSimulation] the integrated land simulation to compute fluxes for.
- `atmos_sim`: [Interfacer.AbstractAtmosSimulation] the atmosphere simulation to compute fluxes with.
- `thermo_params`: [ClimaParams.ThermodynamicParameters] the thermodynamic parameters for the simulation.
"""
function FluxCalculator.compute_surface_fluxes!(
    csf,
    sim::ClimaLandSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    p = sim.integrator.p

    # The fluxes for each land component have already been updated in the land model cache
    # by the call to `CL.turbulent_fluxes!` in the land model's `step!` function.
    # So we can just combine them here.
    soil_dest = p.soil.turbulent_fluxes
    snow_dest = p.snow.turbulent_fluxes
    canopy_dest = p.canopy.turbulent_fluxes

    # Get area fraction of the land model (min = 0, max = 1)
    area_fraction = Interfacer.get_field(sim, Val(:area_fraction))

    # Combine turbulent energy fluxes from each component of the land model
    # Use temporary variables to avoid allocating
    Interfacer.remap!(
        csf.scalar_temp1,
        canopy_dest.lhf .+ soil_dest.lhf .* (1 .- p.snow.snow_cover_fraction) .+
        p.snow.snow_cover_fraction .* snow_dest.lhf,
    )
    Interfacer.remap!(
        csf.scalar_temp2,
        canopy_dest.shf .+ soil_dest.shf .* (1 .- p.snow.snow_cover_fraction) .+
        p.snow.snow_cover_fraction .* snow_dest.shf,
    )

    # Zero out the fluxes where the area fraction is zero
    @. csf.scalar_temp1 =
        ifelse(area_fraction == 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.scalar_temp2 =
        ifelse(area_fraction == 0, zero(csf.scalar_temp2), csf.scalar_temp2)

    # Update the coupler field in-place
    @. csf.F_lh += csf.scalar_temp1 * area_fraction
    @. csf.F_sh += csf.scalar_temp2 * area_fraction

    # Combine turbulent moisture fluxes from each component of the land model
    # Note that we multiply by ρ_liq to convert from m s-1 to kg m-2 s-1
    ρ_liq = (LP.ρ_cloud_liq(sim.model.soil.parameters.earth_param_set))
    Interfacer.remap!(
        csf.scalar_temp1,
        (
            canopy_dest.vapor_flux .+
            (soil_dest.vapor_flux_liq .+ soil_dest.vapor_flux_ice) .*
            (1 .- p.snow.snow_cover_fraction) .+
            p.snow.snow_cover_fraction .* snow_dest.vapor_flux
        ) .* ρ_liq,
    )
    @. csf.scalar_temp1 =
        ifelse(area_fraction == 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_turb_moisture += csf.scalar_temp1 * area_fraction

    # Combine turbulent momentum fluxes from each component of the land model
    # Note that we exclude the canopy component here for now, since we can have nonzero momentum fluxes
    #  where there is zero LAI. This should be fixed in ClimaLand.
    Interfacer.remap!(
        csf.scalar_temp1,
        soil_dest.ρτxz .* (1 .- p.snow.snow_cover_fraction) .+
        p.snow.snow_cover_fraction .* snow_dest.ρτxz,
    )
    @. csf.scalar_temp1 =
        ifelse(area_fraction == 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_turb_ρτxz += csf.scalar_temp1 * area_fraction

    Interfacer.remap!(
        csf.scalar_temp1,
        soil_dest.ρτyz .* (1 .- p.snow.snow_cover_fraction) .+
        p.snow.snow_cover_fraction .* snow_dest.ρτyz,
    )
    @. csf.scalar_temp1 =
        ifelse(area_fraction == 0, zero(csf.scalar_temp1), csf.scalar_temp1)
    @. csf.F_turb_ρτyz += csf.scalar_temp1 * area_fraction

    # The screen-level values are reconstructed here so that when land steps
    # each coupling step (`dt_land <= Δt_cpl`), `p.drivers` still matches the
    # flux solves of the completed step before `exchange!` overwrites it.
    update_screen_level!(sim)

    return nothing
end

# Store in `sim.T_2m` and `sim.q_2m` ClimaLand's screen-level temperature and
# humidity of the last land step, its `t2m` and `q2m` diagnostics: the mean over
# soil, canopy, and snow, weighted by area fraction and heat conductance, of the
# profiles of their flux solves.
function update_screen_level!(sim::ClimaLandSimulation)
    (; u, p) = sim.integrator
    CL.Diagnostics.compute_screen_level!(sim.T_2m, u, p, Val(:T), sim.model)
    CL.Diagnostics.compute_screen_level!(sim.q_2m, u, p, Val(:q), sim.model)
    return nothing
end

"""
    FluxCalculator.add_screen_level_values!(csf, sim::ClimaLandSimulation)

Add the area-weighted screen-level values cached on `sim` (`sim.T_2m`, `sim.q_2m`)
from the Monin-Obukhov profiles of the last land step's flux solves to `csf.T_2m`
and `csf.q_2m`, remapping them to the boundary space in `csf.scalar_temp1` and
`csf.scalar_temp2`.
"""
function FluxCalculator.add_screen_level_values!(csf, sim::ClimaLandSimulation)
    Interfacer.remap!(csf.scalar_temp1, sim.T_2m)
    Interfacer.remap!(csf.scalar_temp2, sim.q_2m)
    FluxCalculator.add_screen_level_values!(
        csf,
        Interfacer.get_field(sim, Val(:area_fraction)),
        csf.scalar_temp1,
        csf.scalar_temp2,
    )
    return nothing
end

"""
    Interfacer.set_cache!(sim::ClimaLandSimulation, csf)

Set cache variables that cannot be initialized before the initial exchange.
This must be called after radiation, so that `p.drivers`
is filled with the initial radiation fluxes, and these can be propagated
to the rest of the cache (e.g. in canopy radative transfer).

This function does not set all the cache variables, because many are computed
as part of the tendendencies.
"""
function Interfacer.set_cache!(sim::ClimaLandSimulation, csf)
    land_set_initial_cache! = CL.make_set_initial_cache(sim.model)
    land_set_initial_cache!(sim.integrator.p, sim.integrator.u, sim.integrator.t)

    # Set the land model's coupled atmosphere height to the atmospheric height delta,
    # which is constant over the simulation.
    Interfacer.remap!(sim.model.soil.boundary_conditions.top.atmos.h, csf.height_delta)
    Interfacer.remap!(sim.model.canopy.boundary_conditions.atmos.h, csf.height_delta)
    Interfacer.remap!(sim.model.snow.boundary_conditions.atmos.h, csf.height_delta)
    update_screen_level!(sim)
    return nothing
end

"""
    Interfacer.progress(land_sim::ClimaLandSimulation, cs)

Extension of `Interfacer.progress` for the integrated ClimaLand model.

Output some useful stats with a frequency determined by the `land_progress_interval`
config option.
"""
function Interfacer.progress(land_sim::ClimaLandSimulation, cs)
    p = land_sim.integrator.p

    F_turb_snow =
        (p.snow.turbulent_fluxes.lhf .+ p.snow.turbulent_fluxes.shf) .*
        p.snow.snow_cover_fraction
    F_turb_soil =
        p.bare_soil_fraction .* (p.soil.turbulent_fluxes.lhf .+ p.soil.turbulent_fluxes.shf)
    F_turb_canopy = p.canopy.turbulent_fluxes.shf .+ p.canopy.turbulent_fluxes.lhf

    (snow_min, snow_max) = (minimum(F_turb_snow), maximum(F_turb_snow))
    (soil_min, soil_max) = (minimum(F_turb_soil), maximum(F_turb_soil))
    (canopy_min, canopy_max) = (minimum(F_turb_canopy), maximum(F_turb_canopy))
    (LW_u_min, LW_u_max) = (minimum(p.LW_u), maximum(p.LW_u))
    (SW_u_min, SW_u_max) = (minimum(p.SW_u), maximum(p.SW_u))

    if ClimaComms.iamroot(ClimaComms.context(cs))
        @info "Land | time: $(Interfacer.current_date(cs, land_sim.integrator.t)), iteration: $(land_sim.integrator.step), " *
              "extrema(F_turb_snow): ($(round(snow_min, sigdigits = 3)), $(round(snow_max, sigdigits = 3))) W/m², " *
              "extrema(F_turb_soil): ($(round(soil_min, sigdigits = 3)), $(round(soil_max, sigdigits = 3))) W/m², " *
              "extrema(F_turb_canopy): ($(round(canopy_min, sigdigits = 3)), $(round(canopy_max, sigdigits = 3))) W/m², " *
              "extrema(LW_u): ($(round(LW_u_min, sigdigits = 3)), $(round(LW_u_max, sigdigits = 3))) W/m², " *
              "extrema(SW_u): ($(round(SW_u_min, sigdigits = 3)), $(round(SW_u_max, sigdigits = 3))) W/m²"
    end
    return nothing
end

# Additional ClimaLand getter methods for plotting debug fields
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:soil_water}) =
    sim.integrator.u.soil.ϑ_l
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:soil_ice}) = sim.integrator.u.soil.θ_i
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:soil_energy}) =
    sim.integrator.u.soil.ρe_int
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:canopy_temp}) =
    sim.integrator.u.canopy.energy.T
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:canopy_water}) =
    sim.integrator.u.canopy.hydraulics.ϑ_l
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:snow_energy}) =
    sim.integrator.u.snow.U
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:snow_water_equiv}) =
    sim.integrator.u.snow.S
Interfacer.get_field(sim::ClimaLandSimulation, ::Val{:snow_liquid_water}) =
    sim.integrator.u.snow.S_l

Plotting.debug_plot_fields(sim::ClimaLandSimulation) = (
    :area_fraction,
    :surface_direct_albedo,
    :surface_diffuse_albedo,
    :surface_temperature,
    :soil_water,
    :soil_ice,
    :soil_energy,
    :canopy_temp,
    :canopy_water,
    :snow_energy,
    :snow_water_equiv,
    :snow_liquid_water,
)
