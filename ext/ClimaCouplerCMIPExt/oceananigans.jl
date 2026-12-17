import ClimaComms
import NVTX
import SurfaceFluxes as SF
import Thermodynamics as TD
import ClimaUtilities.TimeManager: ITime, date, counter, period
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import Dates
import Oceananigans.TimeSteppers: AdaptiveVerticallyImplicitDiscretization

"""
    OceananigansSimulation{SIM, F, A, OPROP, REMAP, SIC, MDT}

The ClimaCoupler simulation object used to run with Oceananigans.
This type is used by the coupler to indicate that this simulation
is a surface/ocean simulation for dispatch.

It contains the following objects:
- `ocean::SIM`: The Oceananigans simulation object.
- `surface_forcing::F`: The fields the coupler writes to force the ocean (see `ocean_surface_forcing`).
- `area_fraction::A`: A ClimaCore Field representing the surface area fraction of this component model on the exchange grid.
- `ocean_properties::OPROP`: A NamedTuple of ocean properties and parameters (including COARE3 roughness params).
- `remapping::REMAP`: Objects needed to remap from the exchange (spectral) grid to Oceananigans spaces.
- `ice_concentration::SIC`: An Oceananigans Field representing the sea ice concentration on the ocean/sea ice grid.
"""
struct OceananigansSimulation{SIM, F, A, OPROP, REMAP, SIC, MDT} <:
       Interfacer.AbstractOceanSimulation
    ocean::SIM
    surface_forcing::F
    area_fraction::A
    ocean_properties::OPROP
    remapping::REMAP
    ice_concentration::SIC
    model_Δt::MDT
end

"""
    Interfacer.OceanSimulation(::Type{FT}, ::Val{:oceananigans}; kwargs...)

Extension of the generic OceanSimulation constructor for the Oceananigans ocean model.
FT is accepted for consistency with other ocean models but is not used.
"""
function Interfacer.OceanSimulation(::Type{FT}, ::Val{:oceananigans}; kwargs...) where {FT}
    return OceananigansSimulation(FT; kwargs...)
end

"""
    horizontal_ocean_grid(arch, ocean_grid; z, halo, active_cells_map, minimum_depth, interpolation_passes)

Build the immersed ocean grid named by `ocean_grid`, either `:one_deg_tripolar` or `:orca`.

Both grids come with pre-generated bathymetry: the tripolar grid from the
`tripolar_one_degree_bathymetry` artifact, generated with the `minimum_depth`, `major_basins` and
`interpolation_passes` given here (validated against the artifact rather than applied), and the eORCA1
mesh from the `orca_one_grid` artifact.

`active_cells_map` is exposed because tripolar immersed grids with `active_cells_map = true` exceed the
4 KiB CUDA kernel parameter limit on sm_60 (P100) even with a minimal closure; disabling the map keeps
the tripolar grid while staying within the limit.
"""
function horizontal_ocean_grid(
    arch,
    ocean_grid::Symbol;
    z,
    Nz,
    halo = (5, 5, 5),
    active_cells_map = true,
    minimum_depth = 10,
    interpolation_passes = 10,
)
    if ocean_grid == :orca
        @info "Using ORCA1 ocean grid"
        return ORCAOneGrid(arch; Nz, z, halo, active_cells_map)
    end

    @info "Using one-degree tripolar ocean grid"
    grid = OC.TripolarGrid(arch; size = (360, 180, Nz), z, halo)

    bottom_height = tripolar_one_degree_bottom_height(
        grid;
        minimum_depth,
        major_basins = 2,
        interpolation_passes,
    )

    return OC.ImmersedBoundaryGrid(
        grid,
        OC.GridFittedBottom(bottom_height);
        active_cells_map,
    )
end

"""
    ocean_simulation(arch, ocean_grid; simple_ocean, clock, stop_time, depth, Nz, kwargs...)

Build an Oceananigans `Simulation` on either the standard one-degree tripolar grid
or the NEMO eORCA1 mesh (`orca`).

Only the grid depends on `ocean_grid`; every other aspect of the simulation is shared.
With `simple_ocean`, or `Nz` of 10 or fewer, the ocean has `Nz` exponentially spaced levels and
`simplified_ocean_closure`. Otherwise it follows ClimaOcean's `OneDegree` OMIP configuration: 100 levels
(1.5 m at the surface, at most 100 m), `default_one_degree_closure`, and 300 barotropic substeps.

`depth` defaults to 5500 m, matching the EN4 vertical extent.
"""
function ocean_simulation(
    arch,
    ocean_grid::Symbol;
    simple_ocean,
    clock,
    stop_time,
    depth = 5500,
    Nz = 60,
    momentum_advection = OC.WENOVectorInvariant(
        order = 5,
        time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 1),
    ),
    tracer_advection = OC.WENO(
        order = 7,
        time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 1),
    ),
    kwargs...,
)
    if simple_ocean || Nz <= 10
        closure = simplified_ocean_closure()
        z = OC.ExponentialDiscretization(Nz, -depth, 0; mutable = true)
        substeps = simple_ocean ? 70 : 150
    else
        closure = default_one_degree_closure()
        reference_z = OC.ReferenceToStretchedDiscretization(;
            extent = depth,
            constant_spacing = 1.5,
            constant_spacing_extent = 1.5,
            maximum_spacing = 100,
            stretching = OC.LinearStretching(0.0749),
            rounding_digits = 4,
        )
        Nz = length(reference_z)
        z = OC.Grids.MutableVerticalDiscretization(reference_z)
        substeps = 300
    end
    active_cells_map = !simple_ocean
    grid = horizontal_ocean_grid(arch, ocean_grid; z, Nz, active_cells_map)

    free_surface = OC.SplitExplicitFreeSurface(grid; substeps)

    return ocean_simulation(
        grid;
        clock,
        stop_time,
        momentum_advection,
        tracer_advection,
        free_surface,
        closure,
        kwargs...,
    )
end

"""
    OceananigansSimulation(; kwargs...)

Creates an OceananigansSimulation object containing a model, an integrator, and
a surface area fraction field.
This type is used to indicate that this simulation is an ocean simulation for
dispatch in coupling.

# Required keyword arguments
- `boundary_space`: The boundary space of the coupled simulation
- `start_date`: Start date for the simulation
- `output_dir`: Directory for output files

# Optional keyword arguments
- `simple_ocean`: Whether to use a simple ocean model setup (default: `false`)
- `ocean_grid`: Horizontal grid for Oceananigans (`:one_deg_tripolar` or `:orca`, default: `:one_deg_tripolar`)
- `depth`: Maximum ocean depth in metres (default: 5500 m for EN4 compatibility)
- `Nz`: Number of vertical levels of the simplified ocean (default: 60); with neither `simple_ocean`
  nor 10 or fewer levels, the ocean has OMIP's 100 levels instead
- `dt`: Time step (default: `1800.0` seconds, or 30 minutes)
- `comms_ctx`: Communication context (default: `ClimaComms.context()`)
- `FT_ocean`: Float type for the ocean simulation (default: `Float64`)
- `coupled_param_dict`: Coupled parameter dictionary (default: created from `ClimaParams.create_toml_dict(FT)`)
- `ocean_diagnostic_interval`: Interval for ocean surface diagnostics (default: `"1days"`)
- `ocean_3d_diagnostic_interval`: Interval for 3D ocean diagnostics (default: `ocean_diagnostic_interval`)
- `ocean_diagnostic_mode`: Mode for ocean diagnostics (default: `:average`)

Specific details about the default model configuration
can be found in the documentation for `ocean_simulation`.
"""
function OceananigansSimulation(
    ::Type{FT};
    boundary_space,
    start_date,
    tspan,
    output_dir,
    simple_ocean = false,
    ocean_grid = :one_deg_tripolar,
    use_intersection_grid = true,
    depth = 5500,
    Nz = 60,
    dt = 1800.0, # 30 minutes
    comms_ctx = ClimaComms.context(),
    FT_ocean = Float64, # Use Float64 for the ocean to avoid precision issues
    coupled_param_dict = CP.create_toml_dict(FT_ocean),
    ocean_diagnostic_interval = "1days",
    ocean_3d_diagnostic_interval = ocean_diagnostic_interval,
    ocean_diagnostic_mode = :average,
    extra_kwargs...,
) where {FT}
    arch = comms_ctx.device isa ClimaComms.CUDADevice ? OC.GPU() : OC.CPU()
    OC.Oceananigans.defaults.FloatType = FT_ocean

    # Use ClimaParams for Oceananigans planetary constants
    OC.Oceananigans.defaults.gravitational_acceleration =
        coupled_param_dict["gravitational_acceleration"]
    OC.Oceananigans.defaults.planet_rotation_rate =
        coupled_param_dict["angular_velocity_planet_rotation"]
    OC.Oceananigans.defaults.planet_radius = coupled_param_dict["planet_radius"]

    # Create ocean simulation
    simple_ocean && @info "Using simpler ocean setup; to be used for software testing only."

    if tspan[1] isa ITime
        # create a model clock that uses DateTime, for compatibility with ITime.
        clock = OC.TimeSteppers.Clock(time = start_date)
        stop_time = Dates.DateTime(tspan[2])
    elseif tspan[1] isa Float64
        clock = OC.TimeSteppers.Clock{Float64}(time = tspan[1])
        stop_time = tspan[2]
    else
        error("Unsupported time type: $(typeof(tspan[1]))")
    end


    # Get some ocean properties and parameters (including COARE3 roughness params)
    ocean_properties = (;
        reference_density = coupled_param_dict["density_ocean_reference"],
        heat_capacity = coupled_param_dict["specific_heat_ocean"],
        σ = coupled_param_dict["stefan_boltzmann_constant"],
        C_to_K = coupled_param_dict["temperature_water_freeze"],
        latent_heat_of_fusion = coupled_param_dict["latent_heat_sublimation_at_reference"] -
                                coupled_param_dict["latent_heat_vaporization_at_reference"],
        coare3_roughness_params = SF.COARE3RoughnessParams{FT}(),
    )

    ocean = ocean_simulation(
        arch,
        ocean_grid;
        clock,
        stop_time,
        simple_ocean,
        depth,
        Nz,
        Δt = float(dt),
        # need to pass ρ₀ explicitly because it isn't in `Oceananigans.defaults`:
        reference_density = ocean_properties.reference_density,
    )

    # Set initial condition to the EN4 state estimate at start_date (monthly)
    set_ocean_initial_conditions!(ocean.model, start_date)

    # Construct the remapper object and allocate scratch space
    grid = ocean.model.grid
    remapping = construct_remapper(grid, boundary_space; use_intersection_grid)

    # Initialize with 0 ice concentration; this will be updated in `resolve_area_fractions!`
    # if the ocean is coupled to a non-prescribed sea ice model.
    ice_concentration = OC.Field{OC.Center, OC.Center, Nothing}(grid)

    # Create a dummy area fraction that will get overwritten in `update_surface_fractions!`
    area_fraction = ones(boundary_space)

    sim = OceananigansSimulation(
        ocean,
        ocean_surface_forcing(ocean),
        area_fraction,
        ocean_properties,
        remapping,
        ice_concentration,
        dt,
    )

    add_ocean_diagnostics!(
        sim;
        output_dir,
        interval = TimeManager.time_to_period(ocean_diagnostic_interval),
        interval_3d = TimeManager.time_to_period(ocean_3d_diagnostic_interval),
        mode = ocean_diagnostic_mode,
    )

    return sim
end

"""
    Interfacer.progress(ocean_sim::OceananigansSimulation, cs)

Extension of `Interfacer.progress` for Oceananigans.

Print some statistics with a frequency determined by the `ocean_progress_interval` config option.
"""
function Interfacer.progress(ocean_sim::OceananigansSimulation, cs)
    ocean = ocean_sim.ocean
    model = ocean.model

    (Tmin, Tmax) = extrema(model.tracers.T)
    (Smin, Smax) = extrema(model.tracers.S)
    (ηmin, ηmax) = extrema(model.free_surface.displacement)
    umax = maximum(abs, model.velocities.u)
    vmax = maximum(abs, model.velocities.v)
    wmax = maximum(abs, model.velocities.w)
    if ClimaComms.iamroot(ClimaComms.context(cs))
        @info "Ocean | time: $(Interfacer.current_date(cs, model.clock.time)), iteration: $(OC.iteration(ocean)), " *
              "extrema(η): ($(round(ηmin, sigdigits=2)), $(round(ηmax, sigdigits=2))) " *
              "extrema(T, S): ($(round(Tmin, digits=2)), $(round(Tmax, digits=2))) ᵒC, " *
              "($(round(Smin, digits=2)), $(round(Smax, digits=2))) psu " *
              "maximum(u): ($(round(umax, sigdigits=2)), $(round(vmax, sigdigits=2)), $(round(wmax, sigdigits=2))) m/s"
    end
    return nothing
end

"""
    convert_regridder_eltype(::Type{FT}, regridder) where {FT}

Convert the element type of a ConservativeRegridding.Regridder's internal arrays
to the specified float type `FT`.
"""
function convert_regridder_eltype(::Type{FT}, regridder) where {FT}
    new_intersections = SparseArrays.SparseMatrixCSC{FT}(regridder.intersections)
    return CR.Regridder(
        new_intersections,
        FT.(regridder.dst_areas),
        FT.(regridder.src_areas),
        FT.(regridder.dst_temp),
        FT.(regridder.src_temp),
    )
end

"""
    underlying_grid(grid)

Strip an `ImmersedBoundaryGrid` wrapper if present; `ConservativeRegridding`
operates on the underlying lat/lon (or tripolar / orthogonal-shell) grid and
is unaware of the immersed mask. Raw grids pass through unchanged so that
`construct_remapper` is callable for any grid type accepted by the
`Interfacer.remap` method dispatch in `oceananigans_helpers.jl`.
"""
underlying_grid(grid::OC.ImmersedBoundaryGrid) = grid.underlying_grid
underlying_grid(grid) = grid


"""
    construct_remapper(grid_oc, boundary_space;
                       use_intersection_grid = true)

Construct the two sparse regridders needed to remap between an Oceananigans
grid and a ClimaCore boundary space, plus remapping scratch space:

* `remapper_oc_to_cc` — FV → SE per-element L2 projection
  (`fv_to_se_l2_projection`); the SE finalizer applies `weighted_dss!`;
* `remapper_cc_to_oc` — SE → FV polygon-intersection cell averages
  (`se_to_fv_principled`); mean-preserving, preserves constants exactly.

The `Interfacer.remap!` methods in `oceananigans_helpers.jl` accept
`CC.Fields.Field` directly as source or destination; for low-level use, call
`CR.regrid!(dst, remapper, src)`.

When `use_intersection_grid = true` and the setup supports it (a
`SpectralElementSpace2D` boundary space on a single process), the returned
NamedTuple additionally carries the device-resident [`ExchangeGrid`](@ref),
the static `wet_ocean_fraction` field (DSS'd nodal wet coverage), the
per-polygon flux states and boundary-space flux scratch, and
`use_exchange_grid::Bool` indicating the exchange-grid path is active.
"""
function construct_remapper(grid_oc, boundary_space; use_intersection_grid = true)
    grid_oc_underlying_cpu = OC.on_architecture(OC.CPU(), underlying_grid(grid_oc))
    boundary_space_cpu = CC.Adapt.adapt(Array, boundary_space)

    FT_cc = CC.Spaces.undertype(boundary_space_cpu)
    R = CC.Spaces.topology(boundary_space_cpu).mesh.domain.radius
    manifold = CR.Spherical(; radius = FT_cc(R))

    # FV → SE per-element L2 projection
    remapper_oc_to_cc = CR.Regridder(
        manifold,
        boundary_space_cpu,
        grid_oc_underlying_cpu;
        normalize = false,
        threaded = false,
    )

    # SE → FV principled polygon-intersection operator
    remapper_cc_to_oc = CR.Regridder(
        manifold,
        grid_oc_underlying_cpu,
        boundary_space_cpu;
        normalize = false,
        threaded = false,
    )

    # Convert sparse matrix element types to match the simulation's float type,
    # then move both remappers to the architecture of `grid_oc`.
    remapper_oc_to_cc = convert_regridder_eltype(FT_cc, remapper_oc_to_cc)
    remapper_cc_to_oc = convert_regridder_eltype(FT_cc, remapper_cc_to_oc)

    arch = OC.architecture(grid_oc)
    remapper_oc_to_cc = OC.Architectures.on_architecture(arch, remapper_oc_to_cc)
    remapper_cc_to_oc = OC.Architectures.on_architecture(arch, remapper_cc_to_oc)

    FT = CC.Spaces.undertype(boundary_space)

    # Construct three 2D Oceananigans Center/Center fields to use as scratch space while remapping
    scratch_field_oc1 = OC.Field{OC.Center, OC.Center, Nothing}(grid_oc)
    scratch_field_oc2 = OC.Field{OC.Center, OC.Center, Nothing}(grid_oc)
    scratch_field_oc3 = OC.Field{OC.Center, OC.Center, Nothing}(grid_oc)

    # Allocate space for a Field of UVVectors, which we need for remapping momentum fluxes
    temp_uv_vec = CC.Fields.Field(CC.Geometry.UVVector{FT}, boundary_space)

    # Exchange (intersection) grid: geometry built on CPU, applied on device.
    # Only supported for a process-local spectral-element boundary space; the
    # column (PointSpace) and distributed setups fall back to the regridder-
    # only path.
    use_exchange_grid =
        use_intersection_grid &&
        boundary_space isa CC.Spaces.SpectralElementSpace2D &&
        ClimaComms.context(boundary_space) isa ClimaComms.SingletonCommsContext
    if use_exchange_grid
        exchange_grid_cpu = build_exchange_grid(boundary_space, grid_oc)
        wet_ocean_fraction = wet_ocean_fraction_field(boundary_space, exchange_grid_cpu)
        exchange_grid = on_device(arch, exchange_grid_cpu)

        # Per-polygon flux scratch, boundary-space flux scratch fields (in the
        # layout `update_flux_fields!` expects), the boundary-space nodal
        # coverage of the current flux weight (`scatter_poly_fluxes_to_boundary!`
        # fills it each step), and a shared DSS buffer.
        ocean_flux_state = ExchangeFluxState{FT}(arch, exchange_grid_cpu.n_poly)
        ice_flux_state = IceExchangeState{FT}(arch, exchange_grid_cpu.n_poly)
        weight_cov_scratch = CC.Fields.zeros(boundary_space)
        flux_scratch = (;
            F_turb_ρτxz = CC.Fields.zeros(boundary_space),
            F_turb_ρτyz = CC.Fields.zeros(boundary_space),
            F_sh = CC.Fields.zeros(boundary_space),
            F_lh = CC.Fields.zeros(boundary_space),
            F_turb_moisture = CC.Fields.zeros(boundary_space),
            T_2m = CC.Fields.zeros(boundary_space),
            q_2m = CC.Fields.zeros(boundary_space),
        )
        flux_dss_buffer = Utilities.init_dss_buffer(flux_scratch.F_sh)
    else
        exchange_grid = nothing
        wet_ocean_fraction = nothing
        ocean_flux_state = nothing
        ice_flux_state = nothing
        weight_cov_scratch = nothing
        flux_scratch = nothing
        flux_dss_buffer = nothing
    end
    uv_basis = uv_basis_coefficients(boundary_space)

    # `TripolarGrid` covers the full sphere by construction, so no polar
    # masking is needed on either the OC or CC side. The FV → SE projection
    # has no structural-zero "no-data" nodes to repair, and `weighted_dss!`
    # operates on a fully-physical SE field.
    return (;
        remapper_oc_to_cc,
        remapper_cc_to_oc,
        scratch_field_oc1,
        scratch_field_oc2,
        scratch_field_oc3,
        temp_uv_vec,
        exchange_grid,
        wet_ocean_fraction,
        ocean_flux_state,
        ice_flux_state,
        weight_cov_scratch,
        flux_scratch,
        flux_dss_buffer,
        uv_basis,
        use_exchange_grid,
    )
end

"""
    FieldExchanger.resolve_area_fractions!(ocean_sim, ice_sim, land_fraction)

Sync the ice concentration field on the ocean simulation with the ice
simulation's concentration so that it can be used for weighting flux updates.

With a `TripolarGrid` covering the full sphere there is no polar band to
exclude from physical contribution; previously this routine forced land
fraction to 1 (and ice / ocean fractions to 0) for `|lat| ≥ 78°` on a
`LatitudeLongitudeGrid`, which is no longer needed.
"""
function FieldExchanger.resolve_area_fractions!(
    ocean_sim::OceananigansSimulation,
    ice_sim,
    land_fraction,
)
    ice_sim isa ClimaSeaIceSimulation && (
        ocean_sim.ice_concentration .=
            Interfacer.get_field(ice_sim, Val(:ice_concentration))
    )
    return nothing
end

"""
    exchange_ice_fraction!(ice_fraction, remapping, ice_sim)

Sea-ice area fraction on the boundary space: the ice model's concentration.
"""
exchange_ice_fraction!(ice_fraction, remapping, ice_sim) =
    Interfacer.get_field!(ice_fraction, ice_sim, Val(:ice_concentration))

"""
    FieldExchanger.align_surface_fractions!(ocean_sim::OceananigansSimulation,
                                            cs::Interfacer.CoupledSimulation) -> Bool

Ocean-bathymetry-authoritative surface fractions on the exchange grid.

The static wet-ocean fraction (`remapping.wet_ocean_fraction`, the DSS'd
coverage of the wet exchange-grid polygons) partitions each boundary node
into wet and land parts. Sea ice and open ocean subdivide the wet part;
land fills the remainder:

    ice   = clamp(ice_coverage, 0, wet)
    ocean = wet - ice
    land  = 1 - wet

so the three fractions sum to 1 identically, with `ice_coverage` from
`exchange_ice_fraction!`.

Returns `false` (falling back to the legacy ETOPO-based update) when the
exchange grid is not active.
"""
function FieldExchanger.align_surface_fractions!(
    ocean_sim::OceananigansSimulation,
    cs::Interfacer.CoupledSimulation,
)
    ocean_sim.remapping.use_exchange_grid || return false
    # Without a land model nothing can absorb the `1 - wet` remainder, so the
    # legacy residual update (ocean = 1 - ice) is the only consistent choice.
    haskey(cs.model_sims, :land_sim) || return false

    FT = CC.Spaces.undertype(Interfacer.boundary_space(cs))
    wet_fraction = ocean_sim.remapping.wet_ocean_fraction

    if haskey(cs.model_sims, :ice_sim)
        ice_sim = cs.model_sims.ice_sim
        ice_fraction = cs.fields.scalar_temp3
        exchange_ice_fraction!(ice_fraction, ocean_sim.remapping, ice_sim)
        @. ice_fraction = clamp(ice_fraction, FT(0), wet_fraction)
        Interfacer.update_field!(ice_sim, Val(:area_fraction), ice_fraction)
    else
        cs.fields.scalar_temp3 .= FT(0)
        ice_fraction = cs.fields.scalar_temp3
    end

    @. cs.fields.scalar_temp2 = max(wet_fraction - ice_fraction, FT(0))
    ocean_fraction = cs.fields.scalar_temp2
    Interfacer.update_field!(ocean_sim, Val(:area_fraction), ocean_fraction)

    @. cs.fields.scalar_temp1 = max(FT(1) - wet_fraction, FT(0))
    land_fraction = cs.fields.scalar_temp1
    Interfacer.update_field!(cs.model_sims.land_sim, Val(:area_fraction), land_fraction)
    cs.fields.land_area_fraction .= land_fraction

    if haskey(cs.model_sims, :ice_sim)
        FieldExchanger.resolve_area_fractions!(
            ocean_sim,
            cs.model_sims.ice_sim,
            land_fraction,
        )
    end

    cs.fields.ice_area_fraction .= ice_fraction
    cs.fields.ocean_area_fraction .= ocean_fraction

    # Checking that the area fractions sum to 1 takes two global reductions,
    # so the check runs at initialization.
    if iszero(cs.step[])
        @assert minimum(ice_fraction .+ land_fraction .+ ocean_fraction) ≈ FT(1)
        @assert maximum(ice_fraction .+ land_fraction .+ ocean_fraction) ≈ FT(1)
    end
    return true
end

###############################################################################
### Functions required by ClimaCoupler.jl for a AbstractSurfaceSimulation
###############################################################################

# Timestep the simulation forward to time `t`. This may not actually do anything.
NVTX.@annotate function Interfacer.step!(sim::OceananigansSimulation, t::Float64)
    # `round(Int, ...)` tolerates floating point drift less than `model_dt / 2`
    n_steps = round(Int, (t - sim.ocean.model.clock.time) / sim.model_Δt)
    n_steps > 0 && prepare_ocean_step!(sim)
    for _ in 1:n_steps
        OC.time_step!(sim.ocean, sim.model_Δt)
    end
    return nothing
end

NVTX.@annotate function Interfacer.step!(sim::OceananigansSimulation, t::ITime)
    Δt_msec = date(t) - sim.ocean.model.clock.time
    model_Δt_msec = counter(sim.model_Δt) * Dates.Millisecond(period(sim.model_Δt))
    n_steps = div(Δt_msec, model_Δt_msec) # integer division; exact for Millisecond periods
    n_steps > 0 && prepare_ocean_step!(sim)
    for _ in 1:n_steps
        OC.time_step!(sim.ocean, float(sim.model_Δt))
    end
    return nothing
end

# Zero the freshwater flux on dry columns, fill its halos and those of the barotropic
# potential, and recompute the ocean's halos, tendencies, and diagnostics from its state.
function prepare_ocean_step!(sim::OceananigansSimulation)
    OC.ImmersedBoundaries.mask_immersed_field!(sim.surface_forcing.η)
    OC.fill_halo_regions!(sim.surface_forcing.η)
    OC.fill_halo_regions!(sim.surface_forcing.barotropic_potential)
    OC.TimeSteppers.update_state!(sim.ocean.model)
    return nothing
end

Interfacer.is_overlapped(::OceananigansSimulation) = true

Interfacer.get_field(sim::OceananigansSimulation, ::Val{:area_fraction}) = sim.area_fraction

# TODO: Better values for these, read from ClimaParams
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:roughness_model}) = :coare3
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:coare3_roughness_params}) =
    Ref(sim.ocean_properties.coare3_roughness_params)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:emissivity}) =
    eltype(sim.ocean.model)(1)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:surface_direct_albedo}) =
    eltype(sim.ocean.model)(0.06)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:surface_diffuse_albedo}) =
    eltype(sim.ocean.model)(0.06)

"""
    FieldExchanger.import_atmos_fields!(csf, sim::OceananigansSimulation, atmos_sim)

Import `csf.SW_d_diffuse` [W m⁻²], the diffuse part of the downwelling shortwave
`csf.SW_d`, which open water reflects with its diffuse albedo, and `csf.P_atmos` [Pa], the
air pressure at the atmosphere's lowest level.
"""
function FieldExchanger.import_atmos_fields!(csf, ::OceananigansSimulation, atmos_sim)
    Interfacer.get_field!(csf.SW_d_diffuse, atmos_sim, Val(:diffuse_fraction))
    csf.SW_d_diffuse .*= csf.SW_d
    Interfacer.get_field!(csf.P_atmos, atmos_sim, Val(:air_pressure))
    return nothing
end

Interfacer.add_coupler_fields!(coupler_field_names, ::OceananigansSimulation) =
    push!(coupler_field_names, :SW_d_diffuse, :F_runoff, :P_atmos)

FieldExchanger.accumulated_coupler_fields(::OceananigansSimulation) =
    (:SW_d, :SW_d_diffuse, :LW_d, :P_liq, :P_snow, :F_runoff, :P_atmos)

"""
    extrinsic_surface_velocity!(uₑ, vₑ, model)

Fill `uₑ` and `vₑ` with the eastward and northward velocity [m s⁻¹] of the top cells of the
ocean `model`, at cell centers.
"""
function extrinsic_surface_velocity!(uₑ, vₑ, model)
    grid = model.grid
    arch = OC.Architectures.architecture(grid)
    # All columns, dry ones included, since the result is remapped to the boundary space
    columns = OC.Utils.KernelParameters(1:size(grid, 1), 1:size(grid, 2))
    OC.Utils.launch!(
        arch,
        grid,
        columns,
        _extrinsic_surface_velocity!,
        uₑ,
        vₑ,
        grid,
        model.velocities,
    )
    return nothing
end

@kernel function _extrinsic_surface_velocity!(uₑ, vₑ, grid, velocities)
    i, j = @index(Global, NTuple)
    kᴺ = size(grid, 3)
    u = OC.Operators.ℑxᶜᵃᵃ(i, j, kᴺ, grid, velocities.u)
    v = OC.Operators.ℑyᵃᶜᵃ(i, j, kᴺ, grid, velocities.v)
    @inbounds uₑ[i, j, 1], vₑ[i, j, 1] = OC.Operators.extrinsic_vector(i, j, kᴺ, grid, u, v)
end

"""
    FluxCalculator.surface_velocity(csf, sim::OceananigansSimulation)

Return the velocity of the top cells of the ocean, remapped to the boundary space in the basis
of `csf.u_int` and `csf.v_int`.
"""
function FluxCalculator.surface_velocity(csf, sim::OceananigansSimulation)
    remapping = sim.remapping
    uₑ, vₑ = remapping.scratch_field_oc1, remapping.scratch_field_oc2
    extrinsic_surface_velocity!(uₑ, vₑ, sim.ocean.model)
    Interfacer.remap!(csf.scalar_temp3, uₑ, remapping)
    Interfacer.remap!(csf.scalar_temp4, vₑ, remapping)
    uv = remapping.temp_uv_vec
    uv.components.data.:1 .= csf.scalar_temp3
    uv.components.data.:2 .= csf.scalar_temp4
    cartesian_to_contravariant!(csf.scalar_temp3, csf.scalar_temp4, uv, remapping.uv_basis)
    return @lazy @. StaticArrays.SVector(csf.scalar_temp3, csf.scalar_temp4)
end

"""
    surface_temperature!(field, sim::OceananigansSimulation)

Fill `field` with the potential temperature [K] of the top cells of the ocean, and return it.
"""
function surface_temperature!(field, sim::OceananigansSimulation)
    grid = sim.ocean.model.grid
    arch = OC.Architectures.architecture(grid)
    (; T, S) = sim.ocean.model.tracers
    C_to_K = sim.ocean_properties.C_to_K
    # All columns, dry ones included, since the result is remapped to the boundary space
    columns = OC.Utils.KernelParameters(1:size(grid, 1), 1:size(grid, 2))
    OC.Utils.launch!(arch, grid, columns, _surface_temperature!, field, grid, T, S, C_to_K)
    return field
end

@kernel function _surface_temperature!(θ, grid, Θ, S, C_to_K)
    i, j = @index(Global, NTuple)
    kᴺ = size(grid, 3)
    @inbounds θ[i, j, 1] = θ_from_Θ(max(0, S[i, j, kᴺ]), Θ[i, j, kᴺ]) + C_to_K
end

Interfacer.get_field(sim::OceananigansSimulation, ::Val{:surface_temperature}) =
    surface_temperature!(sim.remapping.scratch_field_oc1, sim)

"""
    FluxCalculator.update_turbulent_fluxes!(sim::OceananigansSimulation, fields)

Update the turbulent fluxes in the simulation using the values computed at this time step.
These include latent heat flux, sensible heat flux, momentum fluxes, and moisture flux.

Rather than setting the surface fluxes and overwriting previous values, this function adds only
the contributions from the turbulent fluxes. `update_sim!` sets the surface fluxes due to
radiation and precipitation. Additional contributions may be made in `ocean_seaice_fluxes!`.
An exception is the momentum fluxes, which are set directly here since they are not updated
in `update_sim!`.

A note on sign conventions:
SurfaceFluxes and Oceananigans both use the convention that a positive flux is an upward flux,
except for the ocean's freshwater volume flux, which is positive into the ocean, so the
evaporation is subtracted from it.
"""
function FluxCalculator.update_turbulent_fluxes!(sim::OceananigansSimulation, fields)
    if sim.remapping.use_exchange_grid
        # The exchange-grid path pushes the per-polygon fluxes currently held
        # in `sim.remapping.ocean_flux_state` (`fields` is ignored: the
        # boundary-space fields are a coarser view of the same fluxes).
        push_exchange_fluxes_to_ocean!(sim)
    else
        _update_turbulent_fluxes_boundary!(sim, fields)
    end
    return nothing
end

function _update_turbulent_fluxes_boundary!(sim::OceananigansSimulation, fields)
    (; F_lh, F_sh, F_turb_ρτxz, F_turb_ρτyz, F_turb_moisture) = fields
    (; reference_density, heat_capacity) = sim.ocean_properties
    grid = sim.ocean.model.grid
    ice_concentration_field = sim.ice_concentration

    # Convert the momentum fluxes from contravariant to Cartesian basis
    contravariant_to_cartesian!(
        sim.remapping.temp_uv_vec,
        F_turb_ρτxz,
        F_turb_ρτyz,
        sim.remapping.uv_basis,
    )
    F_turb_ρτxz_uv = sim.remapping.temp_uv_vec.components.data.:1
    F_turb_ρτyz_uv = sim.remapping.temp_uv_vec.components.data.:2

    # Remap momentum fluxes onto reduced 2D Center, Center fields
    Interfacer.remap!(sim.remapping.scratch_field_oc1, F_turb_ρτxz_uv, sim.remapping) # zonal momentum flux
    Interfacer.remap!(sim.remapping.scratch_field_oc2, F_turb_ρτyz_uv, sim.remapping) # meridional momentum flux
    # Rename for clarity; these are now cell-centered (Center, Center) Oceananigans fields
    F_turb_ρτxz_oc = sim.remapping.scratch_field_oc1
    F_turb_ρτyz_oc = sim.remapping.scratch_field_oc2

    # Weight by (1 - sea ice concentration)
    ice_concentration = OC.interior(ice_concentration_field, :, :, 1)
    OC.interior(F_turb_ρτxz_oc, :, :, 1) .=
        OC.interior(F_turb_ρτxz_oc, :, :, 1) .* (1.0 .- ice_concentration) ./
        reference_density
    OC.interior(F_turb_ρτyz_oc, :, :, 1) .=
        OC.interior(F_turb_ρτyz_oc, :, :, 1) .* (1.0 .- ice_concentration) ./
        reference_density

    # Set the momentum flux BCs at the correct locations using the remapped scratch fields
    oc_flux_u = sim.surface_forcing.u
    oc_flux_v = sim.surface_forcing.v
    set_from_extrinsic_vector!(
        (; u = oc_flux_u, v = oc_flux_v),
        grid,
        F_turb_ρτxz_oc,
        F_turb_ρτyz_oc,
    )

    # Remap the latent and sensible heat fluxes using scratch arrays
    Interfacer.remap!(sim.remapping.scratch_field_oc1, F_lh, sim.remapping) # latent heat flux
    Interfacer.remap!(sim.remapping.scratch_field_oc2, F_sh, sim.remapping) # sensible heat flux

    # Rename for clarity; recall F_turb_energy = F_lh + F_sh
    remapped_F_lh = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
    remapped_F_sh = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)

    oc_flux_T = sim.surface_forcing.T
    OC.interior(oc_flux_T, :, :, 1) .+=
        (1.0 .- ice_concentration) .* (remapped_F_lh .+ remapped_F_sh) ./
        (reference_density * heat_capacity)

    # Evaporation from open water, whose heat the turbulent heat flux above already carries
    Interfacer.remap!(sim.remapping.scratch_field_oc1, F_turb_moisture, sim.remapping) # moisture flux
    evaporation = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
    evaporation .*= (1 .- ice_concentration) ./ reference_density
    OC.interior(sim.surface_forcing.η, :, :, 1) .-= evaporation
    return nothing
end

"""
    FluxCalculator.compute_surface_fluxes!(csf, sim::OceananigansSimulation,
                                           atmos_sim, thermo_params,
                                           accumulator = nothing)

Compute atmosphere-ocean turbulent fluxes on the exchange (intersection)
grid: one SurfaceFluxes evaluation per polygon, with the atmospheric state
gathered from the SE nodes and the SST read directly from the owning ocean
cell. The per-polygon fluxes are aggregated to the boundary space (see
`scatter_poly_fluxes_to_boundary!`) and handed to
`FluxCalculator.update_flux_fields!`, which applies the (exchange-grid
derived) area-fraction weighting for the coupler sums and triggers the
ocean-side push or the accumulator.

Falls back to the generic boundary-space computation when the exchange grid
is not active.
"""
NVTX.@annotate function FluxCalculator.compute_surface_fluxes!(
    csf,
    sim::OceananigansSimulation,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
    accumulator = nothing,
)
    remapping = sim.remapping
    if !remapping.use_exchange_grid
        return invoke(
            FluxCalculator.compute_surface_fluxes!,
            Tuple{
                Any,
                Interfacer.AbstractSurfaceSimulation,
                Interfacer.AbstractAtmosSimulation,
                Any,
                Any,
            },
            csf,
            sim,
            atmos_sim,
            thermo_params,
            accumulator,
        )
    end

    FT = CC.Spaces.undertype(axes(csf))
    eg = remapping.exchange_grid
    fs = remapping.ocean_flux_state
    surface_fluxes_params = FluxCalculator.get_surface_params(atmos_sim)

    # Gather the atmospheric and ocean-surface state onto the polygons.
    gather_atmos_state_to_polys!(fs, eg, csf, remapping.temp_uv_vec, remapping.uv_basis)
    θ = surface_temperature!(remapping.scratch_field_oc1, sim)
    gather_cells_to_polys!(fs.T_sfc, eg, vec(OC.interior(θ, :, :, 1)))
    uₑ, vₑ = remapping.scratch_field_oc1, remapping.scratch_field_oc2
    extrinsic_surface_velocity!(uₑ, vₑ, sim.ocean.model)
    gather_cells_to_polys!(fs.u_sfc, eg, vec(OC.interior(uₑ, :, :, 1)))
    gather_cells_to_polys!(fs.v_sfc, eg, vec(OC.interior(vₑ, :, :, 1)))
    gather_cells_to_polys!(fs.sic, eg, vec(OC.interior(sim.ice_concentration, :, :, 1)))

    # COARE3 roughness is spatially uniform, so the whole flux configuration
    # is a scalar kernel argument.
    config = SF.SurfaceFluxConfig(
        sim.ocean_properties.coare3_roughness_params,
        SF.ConstantGustinessSpec(FT(1)),
    )
    compute_ocean_polygon_fluxes!(fs, surface_fluxes_params, thermo_params, config)

    # The ocean fluxes apply to the open-water part of each polygon.
    @. fs.scratch2 = 1 - fs.sic
    scatter_poly_fluxes_to_boundary!(remapping, eg, fs, fs.scratch2)
    FluxCalculator.update_flux_fields!(csf, sim, remapping.flux_scratch, accumulator)
    return nothing
end

"""
    push_exchange_fluxes_to_ocean!(sim::OceananigansSimulation)

Push the per-polygon turbulent fluxes currently held in
`sim.remapping.ocean_flux_state` into the ocean boundary conditions, with the
sea-ice-concentration weighting applied *per polygon* (rather than per ocean
cell after remapping, as in the boundary-space path). Sign and scaling
conventions match `_update_turbulent_fluxes_boundary!`: momentum sets the
velocity flux BCs, heat and salinity accumulate onto the tracer flux BCs.
"""
NVTX.@annotate function push_exchange_fluxes_to_ocean!(sim::OceananigansSimulation)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    fs = remapping.ocean_flux_state
    (; reference_density, heat_capacity) = sim.ocean_properties
    grid = sim.ocean.model.grid

    # Momentum (UV basis): weight by open-ocean fraction per polygon, scatter
    # to cells, mirror the tripolar fold, then rotate/stagger onto the C-grid.
    @. fs.scratch1 = fs.F_τu * (1 - fs.sic) / reference_density
    @. fs.scratch2 = fs.F_τv * (1 - fs.sic) / reference_density
    τu_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
    τv_cells = vec(OC.interior(remapping.scratch_field_oc2, :, :, 1))
    scatter_polys_to_cells!(τu_cells, eg, fs.scratch1)
    scatter_polys_to_cells!(τv_cells, eg, fs.scratch2)
    mirror_fold_partners!(τu_cells, grid)
    mirror_fold_partners!(τv_cells, grid)
    oc_flux_u = sim.surface_forcing.u
    oc_flux_v = sim.surface_forcing.v
    set_from_extrinsic_vector!(
        (; u = oc_flux_u, v = oc_flux_v),
        grid,
        remapping.scratch_field_oc1,
        remapping.scratch_field_oc2,
    )

    # Heat: (1 - SIC)-weighted turbulent heat flux per polygon.
    @. fs.scratch1 =
        (1 - fs.sic) * (fs.F_lh + fs.F_sh) / (reference_density * heat_capacity)
    heat_cells = vec(OC.interior(remapping.scratch_field_oc3, :, :, 1))
    scatter_polys_to_cells!(heat_cells, eg, fs.scratch1)
    mirror_fold_partners!(heat_cells, grid)
    oc_flux_T = sim.surface_forcing.T
    OC.interior(oc_flux_T, :, :, 1) .+= OC.interior(remapping.scratch_field_oc3, :, :, 1)

    # Evaporation (upward positive) from open water, whose heat the turbulent heat flux above
    # already carries.
    @. fs.scratch1 = (1 - fs.sic) * fs.F_moisture / reference_density
    evaporation_cells = vec(OC.interior(remapping.scratch_field_oc3, :, :, 1))
    scatter_polys_to_cells!(evaporation_cells, eg, fs.scratch1)
    mirror_fold_partners!(evaporation_cells, grid)
    evaporation = OC.interior(remapping.scratch_field_oc3, :, :, 1)
    OC.interior(sim.surface_forcing.η, :, :, 1) .-= evaporation
    return nothing
end

"""
    FluxCalculator.push_and_reset!(sim::OceananigansSimulation, acc)

Slow-surface push for the exchange-grid path: time-average the *per-polygon*
flux accumulators into the flux-state outputs, push them to the ocean
boundary conditions, and reset both the per-polygon and the boundary-space
accumulators. Falls back to the generic boundary-space behavior when the
exchange grid is not active.
"""
function FluxCalculator.push_and_reset!(
    sim::OceananigansSimulation,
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
    fs = sim.remapping.ocean_flux_state
    average_and_reset_exchange_accumulators!(fs) || return nothing
    push_exchange_fluxes_to_ocean!(sim)
    # Keep the (unused but still accumulated) boundary-space accumulator in
    # sync so its averages stay well-defined.
    FluxCalculator.reset!(acc)
    return nothing
end

function Interfacer.update_field!(sim::OceananigansSimulation, ::Val{:area_fraction}, field)
    sim.area_fraction .= field
    return nothing
end

"""
    FieldExchanger.update_sim!(sim::OceananigansSimulation, csf)

Update the ocean simulation with the provided fields, which have been filled in
by the coupler.

Set the shortwave absorbed below the surface, the part of the surface temperature flux due to
longwave radiation and to the snow that melts in the ocean, the freshwater flux of
precipitation and land runoff, and the barotropic potential of the atmospheric pressure. The
rest will be updated in `update_turbulent_fluxes!`.

This function sets the surface fluxes directly, overwriting any previous values.
Additional contributions will be made in `update_turbulent_fluxes!` and `ocean_seaice_fluxes!`.

When the exchange grid is active, the work is done per polygon in
[`push_exchange_radiation_to_ocean!`](@ref); the fallback below remaps with
`sim.remapping`, whose regridder is unaware of the immersed mask.

A note on sign conventions:
ClimaAtmos and Oceananigans both use the convention that a positive flux is an upward flux,
except for the ocean's freshwater volume flux, which is positive into the ocean. ClimaAtmos
provides precipitation as a negative flux at the surface, so its sign is flipped.
"""
function FieldExchanger.update_sim!(sim::OceananigansSimulation, csf)
    (; reference_density, heat_capacity) = sim.ocean_properties
    grid = sim.ocean.model.grid
    Nz = grid.Nz
    ice_concentration = OC.interior(sim.ice_concentration, :, :, 1)

    # Reset fluxes to 0 at the start of the step
    oc_flux_T = sim.surface_forcing.T
    OC.interior(oc_flux_T, :, :, 1) .= 0
    oc_flux_S = sim.surface_forcing.S
    OC.interior(oc_flux_S, :, :, 1) .= 0

    if sim.remapping.use_exchange_grid
        return push_exchange_radiation_to_ocean!(sim, csf)
    end

    Interfacer.remap!(sim.surface_forcing.barotropic_potential, csf.P_atmos, sim.remapping)
    OC.interior(sim.surface_forcing.barotropic_potential, :, :, 1) ./= reference_density

    # Remap the shortwave and its diffuse part, then overwrite the shortwave with the part
    # open water absorbs: the direct beam is reflected with the direct albedo and the
    # diffuse part with the diffuse albedo
    α_direct = Interfacer.get_field(sim, Val(:surface_direct_albedo)) # scalar
    α_diffuse = Interfacer.get_field(sim, Val(:surface_diffuse_albedo)) # scalar
    Interfacer.remap!(sim.remapping.scratch_field_oc3, csf.SW_d, sim.remapping)
    Interfacer.remap!(sim.remapping.scratch_field_oc2, csf.SW_d_diffuse, sim.remapping)
    remapped_SW_d = OC.interior(sim.remapping.scratch_field_oc3, :, :, 1)
    remapped_SW_d_diffuse = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)
    remapped_SW_absorbed = remapped_SW_d # overwritten in place
    remapped_SW_absorbed .=
        (1 - α_direct) .* (remapped_SW_d .- remapped_SW_d_diffuse) .+
        (1 - α_diffuse) .* remapped_SW_d_diffuse

    Interfacer.remap!(sim.remapping.scratch_field_oc2, csf.LW_d, sim.remapping)
    remapped_LW_d = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)

    # Update only the part due to radiative fluxes. For the full update, the component due
    # to latent and sensible heat is missing and will be updated in update_turbulent_fluxes.
    σ = sim.ocean_properties.σ
    ϵ = Interfacer.get_field(sim, Val(:emissivity)) # scalar

    OC.interior(sim.surface_forcing.shortwave, :, :, 1) .=
        .-(1 .- ice_concentration) .* remapped_SW_absorbed ./ (reference_density * heat_capacity)
    θ = OC.interior(surface_temperature!(sim.remapping.scratch_field_oc3, sim), :, :, 1)
    rad_T_flux = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
    rad_T_flux .=
        .-(1 .- ice_concentration) .* ϵ .* (remapped_LW_d .- σ .* θ .^ 4) ./ (reference_density * heat_capacity)
    OC.interior(oc_flux_T, :, :, 1) .+= rad_T_flux

    # Remap precipitation fields onto scratch arrays; rename for clarity
    Interfacer.remap!(sim.remapping.scratch_field_oc1, csf.P_liq, sim.remapping) # liquid precipitation
    remapped_P_liq = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)

    Interfacer.remap!(sim.remapping.scratch_field_oc2, csf.P_snow, sim.remapping) # snow precipitation
    remapped_P_snow = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)

    Interfacer.remap!(sim.remapping.scratch_field_oc3, csf.F_runoff, sim.remapping) # runoff
    remapped_runoff = OC.interior(sim.remapping.scratch_field_oc3, :, :, 1)

    # The ocean melts the snow that falls on open water
    ℒᶠ = sim.ocean_properties.latent_heat_of_fusion
    OC.interior(oc_flux_T, :, :, 1) .-=
        ℒᶠ .* (1 .- ice_concentration) .* remapped_P_snow ./
        (reference_density * heat_capacity)

    # Rain and runoff drain through ice while snow can accumulate there. The freshwater
    # enters at the sea surface temperature.
    Jʷ = OC.interior(sim.surface_forcing.η, :, :, 1)
    Jʷ .= remapped_P_liq .+ (1 .- ice_concentration) .* remapped_P_snow .+ remapped_runoff
    Jʷ ./= -reference_density
    OC.interior(sim.surface_forcing.freshwater_heat_content, :, :, 1) .=
        OC.interior(sim.ocean.model.tracers.T, :, :, Nz) .* Jʷ
    return nothing
end

"""
    push_exchange_radiation_to_ocean!(sim::OceananigansSimulation, csf)

Exchange-grid form of [`FieldExchanger.update_sim!`](@ref): gather the downwelling
radiation, precipitation, runoff, and air pressure onto the polygons, weight radiation
and snow by the open-water fraction `(1 - SIC)` *per polygon*, and scatter the result onto
the absorbed shortwave, the temperature flux, the freshwater flux, and the barotropic
potential. Only wet polygons exist, so dry cells receive exactly nothing. Assumes the
temperature flux has just been zeroed.
"""
NVTX.@annotate function push_exchange_radiation_to_ocean!(sim::OceananigansSimulation, csf)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    fs = remapping.ocean_flux_state
    grid = sim.ocean.model.grid
    Nz = grid.Nz
    FT = eltype(fs.T_sfc)
    ρ_ref = FT(sim.ocean_properties.reference_density)
    c_p = FT(sim.ocean_properties.heat_capacity)
    σ = FT(sim.ocean_properties.σ)
    α_direct = FT(Interfacer.get_field(sim, Val(:surface_direct_albedo))) # scalar
    α_diffuse = FT(Interfacer.get_field(sim, Val(:surface_diffuse_albedo))) # scalar
    ϵ = FT(Interfacer.get_field(sim, Val(:emissivity))) # scalar

    # `update_sim!` runs before `compute_surface_fluxes!` in a coupling step,
    # so the surface state gathered there is one step stale here: re-gather.
    θ = surface_temperature!(remapping.scratch_field_oc3, sim)
    gather_cells_to_polys!(fs.T_sfc, eg, vec(OC.interior(θ, :, :, 1)))
    gather_cells_to_polys!(fs.sic, eg, vec(OC.interior(sim.ice_concentration, :, :, 1)))
    gather_nodes_to_polys!(fs.SW_d, eg, se_nodal_vec(csf.SW_d))
    SW_d_diffuse = fs.scratch2
    gather_nodes_to_polys!(SW_d_diffuse, eg, se_nodal_vec(csf.SW_d_diffuse))
    gather_nodes_to_polys!(fs.LW_d, eg, se_nodal_vec(csf.LW_d))
    gather_nodes_to_polys!(fs.P_liq, eg, se_nodal_vec(csf.P_liq))
    gather_nodes_to_polys!(fs.P_snow, eg, se_nodal_vec(csf.P_snow))

    # The direct beam is reflected with the direct albedo and the diffuse part with the
    # diffuse albedo, and the rest is absorbed below the surface.
    @. fs.scratch1 =
        -(1 - fs.sic) *
        ((1 - α_direct) * (fs.SW_d - SW_d_diffuse) + (1 - α_diffuse) * SW_d_diffuse) /
        (ρ_ref * c_p)
    shortwave_cells = vec(OC.interior(sim.surface_forcing.shortwave, :, :, 1))
    scatter_polys_to_cells!(shortwave_cells, eg, fs.scratch1)
    mirror_fold_partners!(shortwave_cells, grid)

    # The ocean also melts the snow that falls on open water
    ℒᶠ = FT(sim.ocean_properties.latent_heat_of_fusion)
    @. fs.scratch1 =
        -(1 - fs.sic) * (ϵ * (fs.LW_d - σ * fs.T_sfc^4) + ℒᶠ * fs.P_snow) / (ρ_ref * c_p)
    rad_cells = vec(OC.interior(remapping.scratch_field_oc3, :, :, 1))
    scatter_polys_to_cells!(rad_cells, eg, fs.scratch1)
    mirror_fold_partners!(rad_cells, grid)
    oc_flux_T = sim.surface_forcing.T
    OC.interior(oc_flux_T, :, :, 1) .+= OC.interior(remapping.scratch_field_oc3, :, :, 1)

    runoff = fs.scratch2
    gather_nodes_to_polys!(runoff, eg, se_nodal_vec(csf.F_runoff))

    # Rain and runoff drain through ice while snow can accumulate there. The freshwater
    # enters at the sea surface temperature.
    @. fs.scratch1 = -(fs.P_liq + (1 - fs.sic) * fs.P_snow + runoff) / ρ_ref
    freshwater_cells = vec(OC.interior(remapping.scratch_field_oc3, :, :, 1))
    scatter_polys_to_cells!(freshwater_cells, eg, fs.scratch1)
    mirror_fold_partners!(freshwater_cells, grid)
    Jʷ = OC.interior(sim.surface_forcing.η, :, :, 1)
    Jʷ .= OC.interior(remapping.scratch_field_oc3, :, :, 1)
    OC.interior(sim.surface_forcing.freshwater_heat_content, :, :, 1) .=
        OC.interior(sim.ocean.model.tracers.T, :, :, Nz) .* Jʷ

    gather_nodes_to_polys!(fs.scratch1, eg, se_nodal_vec(csf.P_atmos))
    potential_cells = vec(OC.interior(sim.surface_forcing.barotropic_potential, :, :, 1))
    scatter_polys_to_cells_normalized!(potential_cells, eg, fs.scratch1)
    mirror_fold_partners!(potential_cells, grid)
    potential_cells ./= ρ_ref
    return nothing
end

# Additional OceananigansSimulation getter methods for plotting debug fields
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:salinity}) =
    sim.ocean.model.tracers.S
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:u}) = sim.ocean.model.velocities.u
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:v}) = sim.ocean.model.velocities.v
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:free_surface_displacement}) =
    sim.ocean.model.free_surface.displacement

"""
    Plotting.debug_plot_fields(sim::OceananigansSimulation)

Return the fields to include in debug plots for an Oceananigans simulation.
This includes the area fraction, surface temperature, salinity, velocity, and
free surface displacement. These plots are not polished, and are intended for debugging.
"""
Plotting.debug_plot_fields(sim::OceananigansSimulation) =
    (:area_fraction, :surface_temperature, :salinity, :u, :v, :free_surface_displacement)
