using ClimaSeaIce.SeaIceThermodynamics.HeatBoundaryConditions:
    IceWaterThermalEquilibrium, PrescribedTemperature, get_tracer
import ClimaComms
import NVTX
import SurfaceFluxes as SF
import SurfaceFluxes.Parameters as SFP
import Thermodynamics as TD
import Dates
import ClimaUtilities.TimeManager: ITime, date, counter, period
import ClimaUtilities.ClimaArtifacts: @clima_artifact
using StaticArrays

"""
    ClimaSeaIceSimulation{SIM, A, REMAP, NT, IP, MDT, SA}

The ClimaCoupler simulation object used to run with ClimaSeaIce.
This type is used by the coupler to indicate that this simulation
is a surface/sea ice simulation for dispatch.

It contains the following objects:
- `ice::SIM`: The ClimaSeaIce simulation object; under MPI, the latitude slab of this process,
    or `nothing` on the ranks without the sea ice when the exchange is on the root rank.
- `area_fraction::A`: A ClimaCore Field representing the surface area fraction of this component model on the exchange grid.
- `remapping::REMAP`: Objects needed to remap from the exchange (spectral) grid to Oceananigans spaces.
- `ocean_ice_interface::NT`: A NamedTuple containing fluxes between the ocean and sea ice, computed at each coupling step,
                             the interfacial temperature and salinity, and the flux formulation used to compute the fluxes.
- `ice_properties::IP`: A NamedTuple of sea ice properties: Stefan–Boltzmann constant `σ`
    and Celsius offset `C_to_K` (water freezing point in K).
- `model_Δt::MDT`: The sea ice timestep.
- `skin_accumulator::SA`: A NamedTuple with the running sums of the diagnosed skin temperature
    `surface_temperature` [°C] and of the skin emission `surface_emission` [W m⁻²], and the
    number of contributions `n_steps`. See `accumulate_skin_state!`.
- `clock::CLK`: The sea ice model clock.
"""
struct ClimaSeaIceSimulation{SIM, A, REMAP, NT, IP, MDT, SA, CLK} <:
       Interfacer.AbstractSeaIceSimulation
    ice::SIM
    area_fraction::A
    remapping::REMAP
    ocean_ice_interface::NT
    ice_properties::IP
    model_Δt::MDT
    skin_accumulator::SA
    clock::CLK
end

"""
    skin_accumulator(grid)

Zero-initialized skin accumulator for a `ClimaSeaIceSimulation` on `grid`.
"""
skin_accumulator(grid) = (;
    surface_temperature = OC.Field{OC.Center, OC.Center, Nothing}(grid),
    surface_emission = OC.Field{OC.Center, OC.Center, Nothing}(grid),
    n_steps = Ref(0),
)

"""
    Interfacer.SeaIceSimulation(::Type{FT}, ::Val{:clima_seaice}; kwargs...)

Extension of the generic SeaIceSimulation constructor for ClimaSeaIce.
"""
function Interfacer.SeaIceSimulation(::Type{FT}, ::Val{:clima_seaice}; kwargs...) where {FT}
    return ClimaSeaIceSimulation(FT; kwargs...)
end

"""
    ClimaSeaIceSimulation()

Creates a ClimaSeaIceSimulation object containing a model, an integrator, and
a surface area fraction field.

If a start date is provided, we initialize the sea ice concentration and thickness
using the ECCO4Monthly dataset. If no start date is provided, we initialize with zero sea ice.

The top heat boundary condition is `PrescribedTemperature`: the coupler iteratively
diagnoses T_sfc via the `update_T_sfc_cb` closure passed to `FluxCalculator.get_surface_fluxes!`
and writes it back to the ice model after each flux computation (see `compute_surface_fluxes!`).

# Arguments
- `ocean`: [OceananigansSimulation] the ocean simulation to couple with.
- `output_dir`: [String] the directory to save output files.
- `start_date`: [Date] the start date to initialize the sea ice concentration and thickness.
- `coupled_param_dict`: [Dict{String, Any}] the coupled parameters.
- `dt`: [Float64] the time step.
"""
function ClimaSeaIceSimulation(
    ::Type{FT};
    ocean,
    output_dir,
    start_date = nothing,
    coupled_param_dict = CP.create_toml_dict(FT),
    dt = 5 * 60.0, # 5 minutes
    seaice_diagnostic_interval = "1days",
    seaice_diagnostic_mode = :average,
    extra_kwargs...,
) where {FT}
    # Get sea ice properties from coupled parameters
    ice_properties = (;
        σ = coupled_param_dict["stefan_boltzmann_constant"],
        C_to_K = coupled_param_dict["temperature_water_freeze"],
    )

    # Since ocean and sea ice share the same grid, we can also share the remapping objects
    remapping = ocean.remapping

    # Create a dummy area fraction that will get overwritten in `update_surface_fractions!`
    area_fraction = CC.Fields.zeros(axes(ocean.area_fraction))

    clock = deepcopy(ocean.clock)
    isnothing(ocean.ocean) && return ClimaSeaIceSimulation(
        nothing,
        area_fraction,
        remapping,
        nothing,
        ice_properties,
        dt,
        nothing,
        clock,
    )

    # Initialize the sea ice with the same grid as the ocean
    grid = ocean.ocean.model.grid

    ice = sea_ice_simulation(
        grid,
        ocean.ocean;
        clock,
        stop_time = ocean.ocean.stop_time,
        Δt = float(dt),
        advection = CSI.IncrementalRemapping(),
    )

    ocean_ice_flux_formulation = ThreeEquationHeatFlux(ice)
    interface_temperature = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    interface_salinity = OC.Field{OC.Center, OC.Center, Nothing}(grid)

    # Initialize model_Δt so that time stepping works properly
    model_Δt = dt

    # Initialize nonzero sea ice if start date provided
    if !isnothing(start_date)
        set_sea_ice_initial_conditions!(ice.model, start_date)
    end

    # Allocate space for the sea ice-ocean (io) fluxes
    io_bottom_heat_flux = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    io_frazil_heat_flux = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    io_salt_flux = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    io_freshwater_flux = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    x_momentum = OC.Field{OC.Face, OC.Center, Nothing}(grid)
    y_momentum = OC.Field{OC.Center, OC.Face, Nothing}(grid)

    ocean_ice_fluxes = (
        interface_heat = io_bottom_heat_flux,
        frazil_heat = io_frazil_heat_flux,
        salt = io_salt_flux,
        freshwater = io_freshwater_flux,
        x_momentum = x_momentum,
        y_momentum = y_momentum,
    )

    # `compute_sea_ice_ocean_fluxes!` expects a NamedTuple containing fluxes,
    # flux_formulation, temperature, and salinity.
    ocean_ice_interface = (;
        fluxes = ocean_ice_fluxes,
        flux_formulation = ocean_ice_flux_formulation,
        temperature = interface_temperature,
        salinity = interface_salinity,
    )

    sim = ClimaSeaIceSimulation(
        ice,
        area_fraction,
        remapping,
        ocean_ice_interface,
        ice_properties,
        model_Δt,
        skin_accumulator(grid),
        clock,
    )

    # Polygon skin temperatures [K] until the first skin-temperature solve
    if remapping.use_exchange_grid
        T_sfc_new = remapping.ice_flux_state.T_sfc_new
        T_top = top_thermodynamics(sim).top_surface_temperature
        gather_cells_to_polys!(
            T_sfc_new,
            remapping.exchange_grid,
            vec(OC.interior(T_top, :, :, 1)),
        )
        T_sfc_new .+= eltype(T_sfc_new)(ice_properties.C_to_K)
    end

    seaice_diagnostic_interval == "never" || add_seaice_diagnostics!(
        sim;
        output_dir,
        interval = TimeManager.time_to_period(seaice_diagnostic_interval),
        mode = seaice_diagnostic_mode,
    )

    # Ensure ocean temperature is above freezing where there is sea ice
    above_freezing_ocean_temperature!(ocean.ocean, grid, ice)
    return sim
end

"""
    Interfacer.progress(ice_sim::ClimaSeaIceSimulation, cs)

Extension of `Interfacer.progress` for ClimaSeaIce.

Output some sea-ice stats at a frequency determined by the `seaice_progress_interval` config option.
"""
function Interfacer.progress(ice_sim::ClimaSeaIceSimulation, cs)
    ice = ice_sim.ice
    isnothing(ice) && return nothing
    model = ice.model

    h_max = maximum(model.ice_thickness)
    a_max = maximum(model.ice_concentration)
    (T_sfc_min, T_sfc_max) = extrema(model.ice_thermodynamics.top_surface_temperature)
    u_max = maximum(abs, model.velocities.u)
    v_max = maximum(abs, model.velocities.v)

    @info "Sea-ice | time: $(Interfacer.current_date(cs, model.clock.time)), iteration: $(OC.iteration(ice)), " *
          "maximum(h): $(round(h_max, digits = 2)) m, maximum(a): $(round(a_max, digits = 2)), " *
          "extrema(T_sfc): ($(round(T_sfc_min, digits = 2)), $(round(T_sfc_max, digits = 2))) ᵒC, " *
          "maximum(u): ($(round(u_max, sigdigits = 2)), $(round(v_max, sigdigits = 2))) m/s"
    return nothing
end

###############################################################################
### Functions required by ClimaCoupler.jl for a AbstractSurfaceSimulation
###############################################################################

# Timestep the simulation forward to time `t`
NVTX.@annotate function Interfacer.step!(sim::ClimaSeaIceSimulation, t::Float64)
    # `round(Int, ...)` tolerates floating point drift less than `model_dt / 2`
    n_steps = round(Int, (t - sim.clock.time) / sim.model_Δt)
    for _ in 1:n_steps
        step_model!(sim.ice, sim.clock, sim.model_Δt)
    end
    return nothing
end

NVTX.@annotate function Interfacer.step!(sim::ClimaSeaIceSimulation, t::ITime)
    Δt_msec = date(t) - sim.clock.time
    model_Δt_msec = counter(sim.model_Δt) * Dates.Millisecond(period(sim.model_Δt))
    n_steps = div(Δt_msec, model_Δt_msec) # integer division; exact for Millisecond periods
    for _ in 1:n_steps
        step_model!(sim.ice, sim.clock, float(sim.model_Δt))
    end
    return nothing
end

Interfacer.is_overlapped(::ClimaSeaIceSimulation) = true

Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:area_fraction}) = sim.area_fraction
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:ice_concentration}) =
    sim.ice.model.ice_concentration
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:ice_thickness}) =
    sim.ice.model.ice_thickness
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:snow_thickness}) =
    sim.ice.model.snow_thickness
# Internal temperature in Kelvin (same convention as :surface_temperature)
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:internal_temperature}) =
    sim.ocean_ice_interface.temperature + sim.ice_properties.C_to_K

# TODO better values for roughness
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:roughness_model}) = :constant
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:roughness_buoyancy}) =
    eltype(sim.ice.model)(5.8e-5)
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:roughness_momentum}) =
    eltype(sim.ice.model)(5.8e-5)
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:emissivity}) = 1.0
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:surface_direct_albedo}) = 0.7
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:surface_diffuse_albedo}) = 0.7

top_thermodynamics(sim::ClimaSeaIceSimulation) =
    isnothing(sim.ice.model.snow_thermodynamics) ? sim.ice.model.ice_thermodynamics :
    sim.ice.model.snow_thermodynamics

# Surface temperature from last timestep (Celsius → Kelvin)
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:surface_temperature}) =
    sim.ice_properties.C_to_K + top_thermodynamics(sim).top_surface_temperature

"""
    Interfacer.get_field!(target_field, sim::ClimaSeaIceSimulation, ::Val{:surface_temperature})

Ice surface temperature on the boundary space, from which the atmosphere computes the
emitted longwave. With the exchange grid it is the SIC-weighted control-volume transfer
of `T⁴` of each polygon's last diagnosed skin temperature, so that the ice area fraction
times `ϵσT⁴` integrates to the emission charged to the ice, `Σ_k b_area_k SIC_k ϵσT_k⁴`.
"""
function Interfacer.get_field!(
    target_field,
    sim::ClimaSeaIceSimulation,
    ::Val{:surface_temperature},
)
    remapping = sim.remapping
    if !remapping.use_exchange_grid
        surface_temperature = Interfacer.get_field(sim, Val(:surface_temperature))
        Interfacer.remap!(target_field, surface_temperature, remapping)
        return nothing
    end
    if remapping.exchange_on_root
        isnothing(sim.ice) ||
            ice_emission_temperature!(remapping.exchange_fields.scalar_temp, sim)
        scatter_from_root!(target_field, remapping, :scalar_temp)
    else
        ice_emission_temperature!(target_field, sim)
    end
    return nothing
end

# The SIC-weighted control-volume transfer of the skin temperature's `T⁴` onto `field`
function ice_emission_temperature!(field, sim::ClimaSeaIceSimulation)
    remapping = sim.remapping
    is = remapping.ice_flux_state
    fs = is.fluxes
    @. fs.scratch2 = is.T_sfc_new^4
    gather_cells_to_polys!(
        fs.scratch1,
        remapping.exchange_grid,
        vec(OC.interior(sim.ice.model.ice_concentration, :, :, 1)),
    )
    emission_temperature!(field, remapping, fs.scratch2, fs.scratch1)
    return field
end

"""
    FluxCalculator.compute_surface_fluxes!(csf, sim::ClimaSeaIceSimulation, atmos_sim, thermo_params)

Compute surface fluxes for `ClimaSeaIceSimulation`, iteratively diagnosing T_sfc
via the per-column `update_T_sfc_cb` closure (from `ClimaCouplerCMIPExt.update_T_sfc`) to satisfy
the skin-temperature flux balance.

The diagnosed T_sfc is written back to ClimaSeaIce's `top_surface_temperature`
(used by `PrescribedTemperature`) so the ice thermodynamics stays consistent.
"""
NVTX.@annotate function FluxCalculator.compute_surface_fluxes!(
    csf,
    sim::ClimaSeaIceSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    remapping = sim.remapping
    if !remapping.use_exchange_grid
        _compute_ice_boundary_fluxes!(csf, sim, atmos_sim, thermo_params, accumulator)
        return nothing
    end
    if remapping.exchange_on_root
        gather_to_root!(remapping, csf, (:SW_d, :LW_d))
        isnothing(sim.ice) || compute_ice_exchange_fluxes!(
            sim,
            remapping.exchange_fields,
            atmos_sim,
            thermo_params,
        )
        for name in keys(remapping.flux_fields)
            scatter_from_root!(remapping.flux_fields[name], remapping, name)
        end
        fluxes = remapping.flux_fields
    else
        compute_ice_exchange_fluxes!(sim, csf, atmos_sim, thermo_params)
        fluxes = remapping.flux_scratch
    end
    FluxCalculator.update_flux_fields!(csf, sim, fluxes, accumulator)
    return nothing
end

function _compute_ice_boundary_fluxes!(
    csf,
    sim::ClimaSeaIceSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    boundary_space = axes(csf)
    FT = CC.Spaces.undertype(boundary_space)
    surface_fluxes_params = FluxCalculator.get_surface_params(atmos_sim)

    uv_int = StaticArrays.SVector.(csf.u_int, csf.v_int)

    # Sea ice parameters for `update_T_sfc_cb` (load into boundary-space scratch Fields first
    # to avoid GPU scalar indexing when building the closure)

    # Conductive resistance of the column R = h_ice/k_ice + h_snow/k_snow [m² K W⁻¹].
    # Snow and ice add in series; with no snow layer (or h_snow = 0) this reduces to h_ice/k_ice.
    ice_heat_flux = sim.ice.model.ice_thermodynamics.internal_heat_flux
    k_ice =
        hasfield(typeof(ice_heat_flux), :conductivity) ? FT(ice_heat_flux.conductivity) :
        convert(FT, 2) # default conductivity [W m⁻¹ K⁻¹]
    Interfacer.get_field!(csf.scalar_temp1, sim, Val(:ice_thickness))
    R = csf.scalar_temp1
    snow_thermo = sim.ice.model.snow_thermodynamics
    if isnothing(snow_thermo)
        R .= R ./ k_ice
    else
        k_snow = FT(snow_thermo.internal_heat_flux.conductivity)
        Interfacer.get_field!(csf.scalar_temp2, sim, Val(:snow_thickness))
        R .= R ./ k_ice .+ csf.scalar_temp2 ./ k_snow
    end

    Interfacer.get_field!(csf.scalar_temp2, sim, Val(:internal_temperature))
    Interfacer.get_field!(csf.scalar_temp3, sim, Val(:emissivity))
    Interfacer.get_field!(csf.scalar_temp4, sim, Val(:surface_direct_albedo))
    T_i = csf.scalar_temp2
    ϵ = csf.scalar_temp3
    α_albedo = csf.scalar_temp4
    σ = FT(sim.ice_properties.σ)
    SW_d = csf.SW_d
    LW_d = csf.LW_d
    T_melt = FT(sim.ice_properties.C_to_K) # Melting temperature (freezing point of water)

    # Build element-wise `update_T_sfc_cb` closures (each closes over local ice parameters)
    update_T_sfc_cb =
        ClimaCouplerCMIPExt.update_T_sfc.(R, T_i, σ, ϵ, SW_d, LW_d, α_albedo, T_melt)

    # Surface temperature guess from last timestep
    Interfacer.get_field!(csf.scalar_temp1, sim, Val(:surface_temperature))
    T_sfc = csf.scalar_temp1

    # Surface humidity
    ρ_sfc = SF.surface_density.(
        surface_fluxes_params,
        csf.T_atmos,
        csf.ρ_atmos,
        T_sfc,
        csf.height_int .- csf.height_sfc,
        csf.q_tot_atmos,
        0,
        0,
    )
    csf.scalar_temp2 .= TD.q_vap_saturation.(thermo_params, T_sfc, ρ_sfc, 0, 0)
    q_sfc = csf.scalar_temp2

    # Roughness and gustiness configuration
    gustiness = ones(boundary_space)
    roughness_params = FluxCalculator.get_roughness_params(csf, sim)
    config = SF.SurfaceFluxConfig.(roughness_params, SF.ConstantGustinessSpec.(gustiness))

    fluxes = FluxCalculator.get_surface_fluxes.(
        surface_fluxes_params,
        uv_int,
        csf.T_atmos,
        csf.q_tot_atmos,
        csf.q_liq_atmos,
        csf.q_ice_atmos,
        csf.ρ_atmos,
        csf.height_int,
        uv_int .* FT(0),
        T_sfc,
        q_sfc,
        csf.height_sfc,
        FT(0),
        config,
        update_T_sfc_cb,
    )

    area_fraction = Interfacer.get_field(sim, Val(:area_fraction))

    # Write diagnosed T_sfc back to ClimaSeaIce (Kelvin → Celsius, only where ice exists)
    # before `update_flux_fields!` so an immediate turbulent push builds Jᵃ with this T.
    csf.scalar_temp2 .= ifelse.(
        area_fraction .≈ 0,
        zero(FT),
        fluxes.T_sfc_new .- FT(sim.ice_properties.C_to_K),
    )
    Interfacer.remap!(sim.remapping.scratch_field_oc1, csf.scalar_temp2, sim.remapping)
    remapped_T_sfc = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)

    ice_concentration = sim.ice.model.ice_concentration
    top_sfc_T = top_thermodynamics(sim).top_surface_temperature
    OC.interior(top_sfc_T, :, :, 1) .= ifelse.(
        OC.interior(ice_concentration, :, :, 1) .> 0,
        remapped_T_sfc,
        OC.interior(top_sfc_T, :, :, 1),
    )
    emission = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
    accumulate_skin_state!(sim, skin_emission!(emission, sim))

    FluxCalculator.update_flux_fields!(csf, sim, fluxes, accumulator)

    return nothing
end

"""
    FluxCalculator.update_turbulent_fluxes!(sim::ClimaSeaIceSimulation, fields)

Update the turbulent fluxes in the simulation using the values stored in the coupler fields.
These include latent heat flux, sensible heat flux, momentum fluxes, and moisture flux.

The input `fields` are per unit surface area of this model.

Note that currently the moisture flux has no effect on the sea ice model, which has
constant salinity.

A note on sign conventions:
SurfaceFluxes and ClimaSeaIce both use the convention that a positive flux is an upward flux.
No sign change is needed during the exchange, except for moisture/salinity fluxes:
SurfaceFluxes provides moisture moving from atmosphere to ocean as a negative flux at the surface,
and ClimaSeaIce represents moisture moving from atmosphere to ocean as a positive salinity flux,
so a sign change is needed when we convert from moisture to salinity flux.
"""
function FluxCalculator.update_turbulent_fluxes!(sim::ClimaSeaIceSimulation, fields)
    if sim.remapping.use_exchange_grid
        # The exchange-grid path pushes the per-polygon fluxes currently held
        # in `sim.remapping.ice_flux_state` (`fields` is ignored: the
        # boundary-space fields are a coarser view of the same fluxes).
        isnothing(sim.ice) || push_exchange_fluxes_to_ice!(sim)
    else
        _update_ice_turbulent_fluxes_boundary!(sim, fields)
    end
    return nothing
end

"""
    skin_emission!(emission, sim::ClimaSeaIceSimulation)

Write the emission `σϵTₛ⁴` [W m⁻²] of each cell's `top_surface_temperature` into `emission`.
"""
function skin_emission!(emission, sim::ClimaSeaIceSimulation)
    Tₛ = OC.interior(top_thermodynamics(sim).top_surface_temperature, :, :, 1)
    FT = eltype(Tₛ)
    σ = FT(sim.ice_properties.σ)
    C_to_K = FT(sim.ice_properties.C_to_K)
    ϵ = FT(Interfacer.get_field(sim, Val(:emissivity)))
    @. emission = σ * ϵ * (Tₛ + C_to_K)^4
    return emission
end

"""
    accumulate_skin_state!(sim::ClimaSeaIceSimulation, emission)

Add the skin temperature just diagnosed into `top_surface_temperature`, and the skin
`emission` [W m⁻²] per unit ice area of each cell, to `sim.skin_accumulator`. Called once per
coupling step, after the write-back and before the turbulent fluxes are pushed or
accumulated.
"""
function accumulate_skin_state!(sim::ClimaSeaIceSimulation, emission)
    acc = sim.skin_accumulator
    OC.interior(acc.surface_temperature, :, :, 1) .+=
        OC.interior(top_thermodynamics(sim).top_surface_temperature, :, :, 1)
    OC.interior(acc.surface_emission, :, :, 1) .+= emission
    acc.n_steps[] += 1
    return nothing
end

"""
    average_and_reset_skin_accumulator!(sim::ClimaSeaIceSimulation)

Return the window-mean skin emission [W m⁻²] per unit ice area, and write the
window-mean skin temperature into `top_surface_temperature` where there is ice.
The conductive flux `(Tₛ − Tᵢ)/R` is linear in `Tₛ` and `R`, `Tᵢ` are frozen until the ice
steps, so the mean temperature gives the mean conductive flux of the window.

With no contributions, the emission is evaluated from the current `top_surface_temperature`.
The returned array is overwritten by the next call.
"""
function average_and_reset_skin_accumulator!(sim::ClimaSeaIceSimulation)
    acc = sim.skin_accumulator
    T_sfc_C = top_thermodynamics(sim).top_surface_temperature
    n = acc.n_steps[]

    Tₛ = OC.interior(T_sfc_C, :, :, 1)
    ΣTₛ = OC.interior(acc.surface_temperature, :, :, 1)
    emission = OC.interior(acc.surface_emission, :, :, 1)
    if iszero(n)
        skin_emission!(emission, sim)
    else
        ℵ = OC.interior(sim.ice.model.ice_concentration, :, :, 1)
        Tₛ .= ifelse.(ℵ .> 0, ΣTₛ ./ n, Tₛ)
        emission ./= n
    end
    fill!(ΣTₛ, 0)
    acc.n_steps[] = 0
    return emission
end

"""
    compute_ice_top_heat_flux!(sim, remapped_F_lh, remapped_F_sh)

Complete the ice top heat flux Field as the skin-balance net upward flux

    Jᵃ = σϵTₛ⁴ − (1−α)SW↓ − ϵLW↓ + F_sh + F_lh

The absorbed radiative part `−(1−α)SW↓ − ϵLW↓` is written in `update_sim!`.
This adds surface emission and the turbulent fluxes. At skin equilibrium
`Jᵃ = Q_conductive`, so the Stefan residual vanishes; when `Tₛ` is capped at `T_melt`,
the residual drives melt. On the exchange grid, each term arrives as
`r_c = Σ_{k ∈ c} b_area_k / A_c` times its `b_area`-weighted polygon mean, so at equilibrium
the residual is about `(r_c − 1) Q_conductive`.

Every term of `Jᵃ` is averaged over the same coupling steps: the emission is the mean of
`σϵTₛ⁴` from `average_and_reset_skin_accumulator!`, which also sets
`top_surface_temperature` to the mean `Tₛ` so the conductive flux matches.

`Jᵃ` is per unit ice area; the Field is a grid-cell mean, so it is weighted by `ℵ`.
"""
function compute_ice_top_heat_flux!(
    sim::ClimaSeaIceSimulation,
    remapped_F_lh,
    remapped_F_sh,
)
    emission = average_and_reset_skin_accumulator!(sim)

    si_flux_heat = sim.ice.model.external_heat_fluxes.top
    if si_flux_heat isa OC.Field
        ℵ = OC.interior(sim.ice.model.ice_concentration, :, :, 1)
        OC.interior(si_flux_heat, :, :, 1) .+=
            ℵ .* (emission .+ remapped_F_lh .+ remapped_F_sh)
    end
    fill!(emission, 0)
    return nothing
end

function _update_ice_turbulent_fluxes_boundary!(sim::ClimaSeaIceSimulation, fields)
    (; F_lh, F_sh, F_turb_ρτxz, F_turb_ρτyz) = fields
    grid = sim.ice.model.grid

    # We only need to provide momentum fluxes if the sea ice model has dynamics
    if !isnothing(sim.ice.model.dynamics)
        # Convert the momentum fluxes from contravariant to Cartesian basis
        contravariant_to_cartesian!(
            sim.remapping.temp_uv_vec,
            F_turb_ρτxz,
            F_turb_ρτyz,
            sim.remapping.uv_basis,
        )
        F_turb_ρτxz_uv = sim.remapping.temp_uv_vec.components.data.:1
        F_turb_ρτyz_uv = sim.remapping.temp_uv_vec.components.data.:2

        # Remap momentum fluxes onto reduced 2D Center, Center Oceananigans scratch fields
        Interfacer.remap!(sim.remapping.scratch_field_oc1, F_turb_ρτxz_uv, sim.remapping) # zonal momentum flux
        Interfacer.remap!(sim.remapping.scratch_field_oc2, F_turb_ρτyz_uv, sim.remapping) # meridional momentum flux

        # Rename for clarity; these are now Center, Center Oceananigans fields
        F_turb_ρτxz_cell = sim.remapping.scratch_field_oc1
        F_turb_ρτyz_cell = sim.remapping.scratch_field_oc2

        # Set the momentum flux BCs at the correct locations using the remapped scratch fields
        # Note that this requires the sea ice model to always be run with dynamics turned on
        si_flux_u = sim.ice.model.dynamics.external_momentum_stresses.top.u
        si_flux_v = sim.ice.model.dynamics.external_momentum_stresses.top.v
        set_from_extrinsic_vector!(
            (; u = si_flux_u, v = si_flux_v),
            grid,
            F_turb_ρτxz_cell,
            F_turb_ρτyz_cell,
        )
    end

    # Remap turbulent heat fluxes and complete
    # Jᵃ = σϵT⁴ − (1−α)SW − ϵLW + F_sh + F_lh (radiative part from update_sim!).
    Interfacer.remap!(sim.remapping.scratch_field_oc1, F_lh, sim.remapping) # latent heat flux
    Interfacer.remap!(sim.remapping.scratch_field_oc2, F_sh, sim.remapping) # sensible heat flux
    remapped_F_lh = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
    remapped_F_sh = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)
    compute_ice_top_heat_flux!(sim, remapped_F_lh, remapped_F_sh)

    return nothing
end

"""
    exchange_ice_fraction!(ice_fraction, remapping, sim::ClimaSeaIceSimulation)

Sea-ice area fraction on the boundary space: the exchange-grid coverage of
the per-polygon ice concentration. Uses the ocean flux state's `scratch1` as
per-polygon scratch.
"""
function exchange_ice_fraction!(ice_fraction, remapping, sim::ClimaSeaIceSimulation)
    if remapping.exchange_on_root
        isnothing(sim.ice) ||
            ice_fraction_coverage!(remapping.exchange_fields.scalar_temp, remapping, sim)
        scatter_from_root!(ice_fraction, remapping, :scalar_temp)
    else
        ice_fraction_coverage!(ice_fraction, remapping, sim)
    end
    return ice_fraction
end

# The exchange-grid coverage of the per-polygon ice concentration on `field`
function ice_fraction_coverage!(field, remapping, sim::ClimaSeaIceSimulation)
    eg = remapping.exchange_grid
    sic = remapping.ocean_flux_state.scratch1
    gather_cells_to_polys!(
        sic,
        eg,
        vec(OC.interior(sim.ice.model.ice_concentration, :, :, 1)),
    )
    flux_weight_coverage!(field, eg, sic, remapping.flux_dss_buffer)
    return field
end

"""
    compute_ice_exchange_fluxes!(sim::ClimaSeaIceSimulation, csf, atmos_sim, thermo_params)

Compute atmosphere-ice turbulent fluxes on the exchange (intersection) grid:
one SurfaceFluxes evaluation with skin-temperature diagnosis per polygon with
ice, with the atmospheric state gathered from the SE nodes of the coupler
fields `csf` and the ice state (concentration, thickness, interface temperature,
previous surface temperature) read directly from the owning cell of the
shared ocean/ice grid.

The per-polygon fluxes are aggregated to the boundary space as an
ice-concentration-weighted average (consistent with the ice area fraction the
coupler multiplies them by). The diagnosed surface temperature is written
back to ClimaSeaIce's `top_surface_temperature` (Kelvin → Celsius, only where
ice exists).
"""
NVTX.@annotate function compute_ice_exchange_fluxes!(
    sim::ClimaSeaIceSimulation,
    csf,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    is = remapping.ice_flux_state
    fs = is.fluxes
    FT = eltype(fs.T_sfc)
    grid = sim.ice.model.grid
    C_to_K = FT(sim.ice_properties.C_to_K)
    surface_fluxes_params = FluxCalculator.get_surface_params(atmos_sim)

    # Atmospheric state, including the downwelling radiation entering the
    # skin-temperature balance.
    gather_atmos_state_to_polys!(fs, eg, csf, remapping.temp_uv_vec, remapping.uv_basis)
    gather_downward_flux!(fs.SW_d, remapping, csf.SW_d)
    gather_downward_flux!(fs.LW_d, remapping, csf.LW_d)

    # Ice state from the owning cells. Conductive resistance
    # R = h_ice/k_ice + h_snow/k_snow (series; reduces to h_ice/k_ice with no
    # snow layer).
    gather_cells_to_polys!(
        fs.sic,
        eg,
        vec(OC.interior(sim.ice.model.ice_concentration, :, :, 1)),
    )
    gather_cells_to_polys!(is.R, eg, vec(OC.interior(sim.ice.model.ice_thickness, :, :, 1)))
    ice_heat_flux = sim.ice.model.ice_thermodynamics.internal_heat_flux
    k_ice =
        hasfield(typeof(ice_heat_flux), :conductivity) ? FT(ice_heat_flux.conductivity) :
        convert(FT, 2) # default conductivity [W m⁻¹ K⁻¹]
    snow_thermo = sim.ice.model.snow_thermodynamics
    if isnothing(snow_thermo)
        is.R ./= k_ice
    else
        k_snow = FT(snow_thermo.internal_heat_flux.conductivity)
        gather_cells_to_polys!(
            fs.scratch1,
            eg,
            vec(OC.interior(sim.ice.model.snow_thickness, :, :, 1)),
        )
        @. is.R = is.R / k_ice + fs.scratch1 / k_snow
    end
    gather_cells_to_polys!(
        is.T_i,
        eg,
        vec(OC.interior(sim.ocean_ice_interface.temperature, :, :, 1)),
    )
    is.T_i .+= C_to_K
    # Surface temperature guess from the last timestep.
    gather_cells_to_polys!(
        fs.T_sfc,
        eg,
        vec(OC.interior(top_thermodynamics(sim).top_surface_temperature, :, :, 1)),
    )
    fs.T_sfc .+= C_to_K

    # Constant roughness, uniform radiative properties: scalar kernel args.
    config = SF.SurfaceFluxConfig(
        SF.ConstantRoughnessParams(
            FT(Interfacer.get_field(sim, Val(:roughness_momentum))),
            FT(Interfacer.get_field(sim, Val(:roughness_buoyancy))),
        ),
        SF.ConstantGustinessSpec(FT(1)),
    )
    σ = FT(sim.ice_properties.σ)
    ϵ = FT(Interfacer.get_field(sim, Val(:emissivity)))
    α_albedo = FT(Interfacer.get_field(sim, Val(:surface_direct_albedo)))
    T_melt = C_to_K # melting temperature (freezing point of water)

    compute_ice_polygon_fluxes!(
        is,
        surface_fluxes_params,
        thermo_params,
        config,
        σ,
        ϵ,
        α_albedo,
        T_melt,
    )

    # The ice fluxes apply to the ice-covered part of each polygon.
    scatter_poly_fluxes_to_boundary!(remapping, eg, fs, fs.sic)

    # Write the diagnosed T_sfc back before `update_flux_fields!` so an
    # immediate turbulent push builds Jᵃ with this T.
    T_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
    scatter_polys_to_cells!(T_cells, eg, is.T_sfc_new, eg.area, eg.oc_wet_area)
    mirror_fold_partners!(T_cells, grid)
    top_sfc_T = top_thermodynamics(sim).top_surface_temperature
    ice_concentration = sim.ice.model.ice_concentration
    OC.interior(top_sfc_T, :, :, 1) .= ifelse.(
        OC.interior(ice_concentration, :, :, 1) .> 0,
        OC.interior(remapping.scratch_field_oc1, :, :, 1) .- C_to_K,
        OC.interior(top_sfc_T, :, :, 1),
    )
    # Skin emission of each polygon, scattered to the cells as a flux.
    @. fs.scratch1 = σ * ϵ * is.T_sfc_new^4
    emission = OC.interior(remapping.scratch_field_oc1, :, :, 1)
    scatter_polys_to_cells!(vec(emission), eg, fs.scratch1)
    mirror_fold_partners!(vec(emission), grid)
    accumulate_skin_state!(sim, emission)
    return nothing
end

"""
    push_exchange_fluxes_to_ice!(sim::ClimaSeaIceSimulation)

Push the per-polygon ice turbulent fluxes currently held in
`sim.remapping.ice_flux_state` into the ClimaSeaIce boundary conditions
(momentum stresses when dynamics are active; complete top heat flux Jᵃ).
The momentum stresses are per unit ice area; the heat flux is a grid-cell mean.
"""
NVTX.@annotate function push_exchange_fluxes_to_ice!(sim::ClimaSeaIceSimulation)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    fs = remapping.ice_flux_state.fluxes
    grid = sim.ice.model.grid

    if !isnothing(sim.ice.model.dynamics)
        τu_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
        τv_cells = vec(OC.interior(remapping.scratch_field_oc2, :, :, 1))
        scatter_polys_to_cells!(τu_cells, eg, fs.F_τu)
        scatter_polys_to_cells!(τv_cells, eg, fs.F_τv)
        mirror_fold_partners!(τu_cells, grid)
        mirror_fold_partners!(τv_cells, grid)
        si_flux_u = sim.ice.model.dynamics.external_momentum_stresses.top.u
        si_flux_v = sim.ice.model.dynamics.external_momentum_stresses.top.v
        set_from_extrinsic_vector!(
            (; u = si_flux_u, v = si_flux_v),
            grid,
            remapping.scratch_field_oc1,
            remapping.scratch_field_oc2,
        )
    end

    # Scatter F_lh / F_sh to cells and complete Jᵃ (emission + radiative from
    # update_sim! + turbulent), consistent with the skin-temperature balance.
    F_lh_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
    F_sh_cells = vec(OC.interior(remapping.scratch_field_oc2, :, :, 1))
    scatter_polys_to_cells!(F_lh_cells, eg, fs.F_lh)
    scatter_polys_to_cells!(F_sh_cells, eg, fs.F_sh)
    mirror_fold_partners!(F_lh_cells, grid)
    mirror_fold_partners!(F_sh_cells, grid)
    compute_ice_top_heat_flux!(
        sim,
        OC.interior(remapping.scratch_field_oc1, :, :, 1),
        OC.interior(remapping.scratch_field_oc2, :, :, 1),
    )
    return nothing
end

"""
    FluxCalculator.push_and_reset!(sim::ClimaSeaIceSimulation, acc)

Slow-surface push for the exchange-grid path: time-average the per-polygon
ice flux accumulators, push them to the ClimaSeaIce boundary conditions, and
reset both the per-polygon and the boundary-space accumulators. Falls back to
the generic boundary-space behavior when the exchange grid is not active.
"""
function FluxCalculator.push_and_reset!(
    sim::ClimaSeaIceSimulation,
    acc::FluxCalculator.FluxAccumulator,
)
    if !sim.remapping.use_exchange_grid
        return invoke(
            FluxCalculator.push_and_reset!,
            Tuple{Any, FluxCalculator.FluxAccumulator},
            sim,
            acc,
        )
    end
    iszero(acc.n_steps[]) && return nothing
    if !isnothing(sim.ice)
        average_and_reset_exchange_accumulators!(sim.remapping.ice_flux_state.fluxes)
        push_exchange_fluxes_to_ice!(sim)
    end
    # Keep the (unused but still accumulated) boundary-space accumulator in
    # sync so its averages stay well-defined.
    FluxCalculator.reset!(acc)
    return nothing
end

function Interfacer.update_field!(sim::ClimaSeaIceSimulation, ::Val{:area_fraction}, field)
    sim.area_fraction .= field
    return nothing
end

"""
    FieldExchanger.update_sim!(sim::ClimaSeaIceSimulation, csf)

Update the sea ice simulation with the provided fields, which have been filled in
by the coupler.

Update the portion of the surface_fluxes for T that is due to radiation, and the snow
precipitation that drives snow accumulation. The rest will be updated in `update_turbulent_fluxes!`.

When the exchange grid is active, the work is done per polygon in
[`push_exchange_radiation_to_ice!`](@ref); the fallback below remaps with
`sim.remapping`, whose regridder is unaware of the immersed mask.

A note on sign conventions:
ClimaAtmos and ClimaSeaIce both use the convention that a positive flux is an upward flux.
No sign change is needed during the exchange for radiation. Precipitation is the exception:
ClimaAtmos provides snowfall as a negative (downward) mass flux at the surface, while
ClimaSeaIce expects `snowfall` as a positive accumulation rate, so the sign is flipped.
"""
function FieldExchanger.update_sim!(sim::ClimaSeaIceSimulation, csf)
    if sim.remapping.use_exchange_grid
        if sim.remapping.exchange_on_root
            gather_to_root!(sim.remapping, csf, (:SW_d, :LW_d, :P_snow))
            isnothing(sim.ice) ||
                push_exchange_radiation_to_ice!(sim, sim.remapping.exchange_fields)
        else
            push_exchange_radiation_to_ice!(sim, csf)
        end
        return nothing
    end
    ice_concentration = sim.ice.model.ice_concentration

    # Absorbed radiative part of Jᵃ (upward positive): −(1−α)SW↓ − ϵLW↓, weighted to a cell mean.
    # Emission σϵTₛ⁴ and turbulent fluxes are added in
    # `compute_ice_top_heat_flux!` after Tₛ is diagnosed, so the Field holds
    # the full skin-balance net flux when the ice steps.
    si_flux_heat = sim.ice.model.external_heat_fluxes.top
    if si_flux_heat isa OC.Field
        # Remap radiative fluxes onto scratch fields (separate buffers so SW is not overwritten by LW)
        Interfacer.remap!(sim.remapping.scratch_field_oc1, csf.SW_d, sim.remapping) # shortwave radiation
        remapped_SW_d = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)

        Interfacer.remap!(sim.remapping.scratch_field_oc2, csf.LW_d, sim.remapping) # longwave radiation
        remapped_LW_d = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)

        α = Interfacer.get_field(sim, Val(:surface_direct_albedo)) # scalar
        ϵ = Interfacer.get_field(sim, Val(:emissivity)) # scalar

        ℵ = OC.interior(ice_concentration, :, :, 1)
        OC.interior(si_flux_heat, :, :, 1) .=
            ℵ .* (-(1 .- α) .* remapped_SW_d .- ϵ .* remapped_LW_d)
    end

    # Snow precipitation drives snow accumulation (sign flip: downward atmospheric mass 
    # flux to positive `snowfall`).
    snowfall = sim.ice.model.snowfall
    if snowfall isa OC.Field
        Interfacer.remap!(sim.remapping.scratch_field_oc1, csf.P_snow, sim.remapping)
        remapped_P_snow = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
        OC.interior(snowfall, :, :, 1) .=
            (OC.interior(ice_concentration, :, :, 1) .> 0) .* (.-remapped_P_snow)
    end
    return nothing
end

"""
    push_exchange_radiation_to_ice!(sim::ClimaSeaIceSimulation, csf)

Exchange-grid form of the radiative and snowfall part of
[`FieldExchanger.update_sim!`](@ref): gather the downwelling radiation and
snowfall from the coupler fields `csf` onto the polygons and scatter them onto the
ClimaSeaIce forcing fields, so only wet polygons contribute and dry cells
receive exactly nothing. The heat flux is a grid-cell mean and the snowfall
is per unit ice area, as in the boundary-space path; the absorbed radiation
written here is completed into the full skin balance
`Jᵃ = σϵTₛ⁴ − (1−α)SW↓ − ϵLW↓ + F_sh + F_lh` by
[`compute_ice_top_heat_flux!`](@ref).
"""
NVTX.@annotate function push_exchange_radiation_to_ice!(sim::ClimaSeaIceSimulation, csf)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    fs = remapping.ice_flux_state.fluxes
    grid = sim.ice.model.grid
    FT = eltype(fs.T_sfc)
    α = FT(Interfacer.get_field(sim, Val(:surface_direct_albedo))) # scalar
    ϵ = FT(Interfacer.get_field(sim, Val(:emissivity))) # scalar

    gather_cells_to_polys!(
        fs.sic,
        eg,
        vec(OC.interior(sim.ice.model.ice_concentration, :, :, 1)),
    )

    # Absorbed radiative part of Jᵃ (upward positive): −(1−α)SW↓ − ϵLW↓, weighted to a cell mean.
    si_flux_heat = sim.ice.model.external_heat_fluxes.top
    if si_flux_heat isa OC.Field
        gather_downward_flux!(fs.SW_d, remapping, csf.SW_d)
        gather_downward_flux!(fs.LW_d, remapping, csf.LW_d)
        @. fs.scratch1 = fs.sic * (-(1 - α) * fs.SW_d - ϵ * fs.LW_d)
        heat_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
        scatter_polys_to_cells!(heat_cells, eg, fs.scratch1)
        mirror_fold_partners!(heat_cells, grid)
        OC.interior(si_flux_heat, :, :, 1) .=
            OC.interior(remapping.scratch_field_oc1, :, :, 1)
    end

    # Snow precipitation drives snow accumulation (sign flip: downward
    # atmospheric mass flux to positive `snowfall`).
    snowfall = sim.ice.model.snowfall
    if snowfall isa OC.Field
        gather_downward_flux!(fs.P_snow, remapping, csf.P_snow)
        @. fs.scratch1 = (fs.sic > 0) * -fs.P_snow
        snow_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
        scatter_polys_to_cells!(snow_cells, eg, fs.scratch1)
        mirror_fold_partners!(snow_cells, grid)
        OC.interior(snowfall, :, :, 1) .= OC.interior(remapping.scratch_field_oc1, :, :, 1)
    end
    return nothing
end

"""
    ocean_seaice_fluxes!(ocean_sim::OceananigansSimulation, ice_sim::ClimaSeaIceSimulation)

Compute the fluxes between the ocean and sea ice, storing them in the `ocean_ice_fluxes`
fields of the ocean and sea ice simulations.

This function assumes both simulations share the same grid, so no remapping is done.

Both simulations have had their atmospheric fluxes updated already in this timestep
(see `update_sim!` and `update_turbulent_fluxes!`), so we add the contributions from the
ocean-sea ice interactions to the existing fluxes, rather than overwriting all fluxes.

!!! note
    This function must be called after the turbulent fluxes have been updated in both
    simulations. Here only the contributions from the sea ice/ocean interactions
    are added to the fluxes.
"""
function FluxCalculator.ocean_seaice_fluxes!(
    ocean_sim::OceananigansSimulation,
    ice_sim::ClimaSeaIceSimulation,
)
    isnothing(ocean_sim.ocean) && return nothing
    grid = ocean_sim.ocean.model.grid
    ocean_properties = ocean_sim.ocean_properties
    ice_concentration = Interfacer.get_field(ice_sim, Val(:ice_concentration))

    # Update the sea ice concentration in the ocean simulation
    ocean_sim.ice_concentration .= ice_concentration

    # Compute the fluxes and store them in the both simulations
    compute_sea_ice_ocean_fluxes!(
        ice_sim.ocean_ice_interface,
        ocean_sim.ocean,
        ice_sim.ice,
        ocean_properties;
        Δt = ice_sim.ice.Δt,
    )

    ## Update the internals of the sea ice model
    # Set the bottom heat flux to the sum of the frazil and interface heat fluxes
    bottom_heat_flux = ice_sim.ice.model.external_heat_fluxes.bottom

    Qf = ice_sim.ocean_ice_interface.fluxes.frazil_heat        # frazil heat flux
    Qi = ice_sim.ocean_ice_interface.fluxes.interface_heat     # interfacial heat flux
    bottom_heat_flux .= Qf .+ Qi

    ## Update the internals of the ocean model
    ρₒ⁻¹ = 1 / ocean_sim.ocean_properties.reference_density
    cₒ = ocean_sim.ocean_properties.heat_capacity

    # Compute fluxes for u, v, T, and S from momentum, heat, and freshwater fluxes
    oc_flux_u = surface_flux(ocean_sim.ocean.model.velocities.u)
    oc_flux_v = surface_flux(ocean_sim.ocean.model.velocities.v)

    ρτxio = ice_sim.ocean_ice_interface.fluxes.x_momentum # sea_ice - ocean zonal momentum flux
    ρτyio = ice_sim.ocean_ice_interface.fluxes.y_momentum # sea_ice - ocean meridional momentum flux

    # Update the momentum flux contributions from ocean/sea ice fluxes
    arch = OC.Architectures.architecture(grid)
    OC.Utils.launch!(
        arch,
        grid,
        :xy,
        _add_ocean_ice_stress!,
        oc_flux_u,
        oc_flux_v,
        grid,
        ρτxio,
        ρτyio,
        ρₒ⁻¹,
        ice_concentration,
    )

    # The heat and salt fluxes already include the SIC masking, so we don't need to
    # multiply by SIC here.
    oc_flux_T = surface_flux(ocean_sim.ocean.model.tracers.T)
    heat_flux = OC.interior(ocean_sim.remapping.scratch_field_oc1, :, :, 1)
    heat_flux .= OC.interior(Qi, :, :, 1) .* ρₒ⁻¹ ./ cₒ
    OC.interior(oc_flux_T, :, :, 1) .+= heat_flux

    oc_flux_S = surface_flux(ocean_sim.ocean.model.tracers.S)
    surface_salinity = OC.interior(ocean_sim.ocean.model.tracers.S, :, :, grid.Nz)
    Jˢ = OC.interior(ice_sim.ocean_ice_interface.fluxes.salt, :, :, 1)
    Jʷ = OC.interior(ice_sim.ocean_ice_interface.fluxes.freshwater, :, :, 1)
    salt_flux = OC.interior(ocean_sim.remapping.scratch_field_oc2, :, :, 1)
    salt_flux .= Jˢ .+ surface_salinity .* Jʷ
    OC.interior(oc_flux_S, :, :, 1) .+= salt_flux

    return nothing
end

"""
    _add_ocean_ice_stress!(oc_flux_u, oc_flux_v, grid, ρτxio, ρτyio, ρₒ⁻¹, ice_concentration)

Add the contribution from the ocean-ice stress to the surface fluxes for each
component of the ocean velocity (u and v).

Arguments:
- `oc_flux_u`: [Field] the surface flux for the ocean zonal velocity.
- `oc_flux_v`: [Field] the surface flux for the ocean meridional velocity.
- `grid`: [Grid] the grid used by ocean and ice.
- `ρτxio`: [Field] the ice-ocean zonal momentum flux.
- `ρτyio`: [Field] the ice-ocean meridional momentum flux.
- `ρₒ⁻¹`: [Float] the inverse of the ocean reference density.
- `ice_concentration`: [Field] the sea ice concentration.
"""
@kernel function _add_ocean_ice_stress!(
    oc_flux_u,
    oc_flux_v,
    grid,
    ρτxio,
    ρτyio,
    ρₒ⁻¹,
    ice_concentration,
)
    i, j = @index(Global, NTuple)

    # ℑxᶠᵃᵃ: interpolate faces to centers
    oc_flux_u[i, j, 1] +=
        ρτxio[i, j, 1] * ρₒ⁻¹ * OC.Operators.ℑxᶠᵃᵃ(i, j, 1, grid, ice_concentration)
    oc_flux_v[i, j, 1] +=
        ρτyio[i, j, 1] * ρₒ⁻¹ * OC.Operators.ℑyᵃᶠᵃ(i, j, 1, grid, ice_concentration)
end

# Additional ClimaSeaIceSimulation getter methods for plotting debug fields
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:u}) = sim.ice.model.velocities.u
Interfacer.get_field(sim::ClimaSeaIceSimulation, ::Val{:v}) = sim.ice.model.velocities.v

"""
    Plotting.debug_plot_fields(sim::ClimaSeaIceSimulation)

Return the fields to include in debug plots for a ClimaSeaIce simulation.
This includes the area fraction, surface temperature, ice concentration, ice thickness, and
zonal and meridional velocity fields. Note that if the sea ice model does not have dynamics,
the velocity fields will be zero.

These plots are not polished, and are intended for debugging.
"""
Plotting.debug_plot_fields(sim::ClimaSeaIceSimulation) =
    (:area_fraction, :surface_temperature, :ice_concentration, :ice_thickness, :u, :v)
