import ClimaComms
import NVTX
import SurfaceFluxes as SF
import Thermodynamics as TD
import ClimaUtilities.TimeManager: ITime, date, counter, period
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import Dates

"""
    OceananigansSimulation{SIM, A, OPROP, REMAP, SIC}

The ClimaCoupler simulation object used to run with Oceananigans.
This type is used by the coupler to indicate that this simulation
is a surface/ocean simulation for dispatch.

It contains the following objects:
- `ocean::SIM`: The Oceananigans simulation object; under MPI, the latitude slab of this process,
    or `nothing` on the ranks without the ocean when the exchange is on the root rank.
- `area_fraction::A`: A ClimaCore Field representing the surface area fraction of this component model on the exchange grid.
- `ocean_properties::OPROP`: A NamedTuple of ocean properties and parameters (including COARE3 roughness params).
- `remapping::REMAP`: Objects needed to remap from the exchange (spectral) grid to Oceananigans spaces.
- `ice_concentration::SIC`: An Oceananigans Field representing the sea ice concentration on the ocean/sea ice grid.
- `model_Δt::MDT`: The ocean timestep.
- `clock::CLK`: The ocean model clock.
"""
struct OceananigansSimulation{SIM, A, OPROP, REMAP, SIC, MDT, CLK} <:
       Interfacer.AbstractOceanSimulation
    ocean::SIM
    area_fraction::A
    ocean_properties::OPROP
    remapping::REMAP
    ice_concentration::SIC
    model_Δt::MDT
    clock::CLK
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
    horizontal_ocean_grid(arch, ocean_grid; z, halo, active_cells_map, minimum_depth,
                          interpolation_passes, context)

Build the immersed ocean grid named by `ocean_grid`: `:one_deg_tripolar` (360 × 180),
`:half_deg_tripolar` (720 × 360), `:quarter_deg_tripolar` (1440 × 720), `:orca` (eORCA1),
`:half_deg_orca` (eORCA05) or `:quarter_deg_orca` (eORCA025).

All grids come with pre-generated bathymetry: the tripolar grids from the
`tripolar_one_degree_bathymetry`, `tripolar_half_degree_bathymetry` and
`tripolar_quarter_degree_bathymetry` artifacts, generated with the `minimum_depth`, `major_basins`
and `interpolation_passes` given here (validated against the file rather than applied), and the eORCA
meshes from the `orca_one_grid`, `orca_half_grid` and `orca_quarter_grid` artifacts.

The half- and quarter-degree artifacts are lazy, downloaded on first use by the root of `context`, which
must be the processes that build this grid.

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
    context = ClimaComms.SingletonCommsContext(),
)
    if ocean_grid == :orca
        @info "Using ORCA1 ocean grid"
        return ORCAGrid(arch; Nz, z, halo, active_cells_map)
    elseif ocean_grid == :half_deg_orca
        @info "Using ORCA05 ocean grid"
        mesh_path = orca_grid_path("orca_half_grid", context)
        return ORCAGrid(arch; Nz, z, halo, active_cells_map, mesh_path)
    elseif ocean_grid == :quarter_deg_orca
        @info "Using ORCA025 ocean grid"
        mesh_path = orca_grid_path("orca_quarter_grid", context)
        return ORCAGrid(arch; Nz, z, halo, active_cells_map, mesh_path)
    end

    if ocean_grid == :half_deg_tripolar
        @info "Using half-degree tripolar ocean grid"
        size = (720, 360, Nz)
        bathymetry = "tripolar_half_degree_bathymetry"
    elseif ocean_grid == :quarter_deg_tripolar
        @info "Using quarter-degree tripolar ocean grid"
        size = (1440, 720, Nz)
        bathymetry = "tripolar_quarter_degree_bathymetry"
    else
        @info "Using one-degree tripolar ocean grid"
        size = (360, 180, Nz)
        bathymetry = "tripolar_one_degree_bathymetry"
    end
    grid = OC.TripolarGrid(arch; size, z, halo)

    bottom_height = tripolar_bottom_height(
        grid,
        bathymetry;
        context,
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
    ocean_simulation(arch, ocean_grid; simple_ocean, closure, clock, stop_time, depth, kwargs...)

Build an Oceananigans `Simulation` on either the standard one-degree tripolar grid
or the NEMO eORCA1 mesh (`orca`).

Only the grid depends on `ocean_grid`; every other aspect of the simulation is shared.

`depth` defaults to 5500 m, matching the EN4 vertical extent.
"""
function ocean_simulation(
    arch,
    ocean_grid::Symbol;
    simple_ocean,
    closure,
    clock,
    stop_time,
    context = ClimaComms.SingletonCommsContext(),
    depth = 5500,
    Nz = 60,
    momentum_advection = OC.WENOVectorInvariant(
        order = 5,
        time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 0.4),
    ),
    tracer_advection = OC.WENO(
        order = 7,
        time_discretization = AdaptiveVerticallyImplicitDiscretization(cfl = 0.4),
    ),
    kwargs...,
)
    substeps = simple_ocean ? 70 : 150

    active_cells_map = !simple_ocean
    zstar = true

    z = OC.ExponentialDiscretization(Nz, -depth, 0; mutable = zstar)
    grid = horizontal_ocean_grid(arch, ocean_grid; z, Nz, active_cells_map, context)

    # Extended halos would be deeper than a latitude slab, so a distributed
    # grid fills its halos every substep instead.
    extend_halos = !(grid isa OC.DistributedComputations.DistributedGrid)
    free_surface = OC.SplitExplicitFreeSurface(grid; substeps, extend_halos)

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
- `ocean_grid`: Horizontal grid for Oceananigans (`:one_deg_tripolar`, `:half_deg_tripolar`, `:quarter_deg_tripolar`, `:orca`, `:half_deg_orca` or `:quarter_deg_orca`, default: `:one_deg_tripolar`)
- `depth`: Maximum ocean depth in metres (default: 5500 m for EN4 compatibility)
- `Nz`: Number of vertical levels (default: 60); 10 or fewer use `simplified_ocean_closure`
- `dt`: Time step (default: `1800.0` seconds, or 30 minutes)
- `comms_ctx`: Communication context; with several processes the ocean is split into one latitude slab per process (default: `ClimaComms.context()`)
- `exchange_on_root`: Whether, with several processes, the ocean and the exchange grid live on the root rank only (default: `false`)
- `component_groups`: With the component split (`ocean_ranks > 0`), the process groups (a
  `ClimaCoupler.ComponentGroups.ComponentGroupInfo`): the ocean is built on the ocean group only,
  split over its processes, and `comms_ctx` and `boundary_space` are this process's group's
  (default: `nothing`)
- `FT_ocean`: Float type for the ocean simulation (default: `Float64`)
- `coupled_param_dict`: Coupled parameter dictionary (default: created from `ClimaParams.create_toml_dict(FT)`)
- `ocean_diagnostic_interval`: Interval for ocean surface diagnostics (default: `"1days"`);
  `"never"` attaches no ocean diagnostics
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
    exchange_on_root = false,
    component_groups = nothing,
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
    device_arch = comms_ctx.device isa ClimaComms.CUDADevice ? OC.GPU() : OC.CPU()
    nprocs = ClimaComms.nprocs(comms_ctx)
    split = !isnothing(component_groups)
    # On one process the exchange is on the root already
    exchange_on_root = !split && exchange_on_root && nprocs > 1
    exchange_on_root &&
        !use_intersection_grid &&
        error("exchange_on_root needs use_intersection_grid: true")
    split && !use_intersection_grid && error("ocean_ranks needs use_intersection_grid: true")
    # Whether this process holds (a slab of) the ocean
    has_ocean =
        split ? ComponentGroups.is_ocean_rank(component_groups) :
        !(exchange_on_root && !ClimaComms.iamroot(comms_ctx))
    # With the split, `comms_ctx` is the group's, so the ocean is split over the ocean group
    arch =
        !has_ocean || nprocs == 1 || exchange_on_root ? device_arch :
        OC.Distributed(
            device_arch;
            partition = OC.Partition(1, nprocs),
            # The ocean and sea ice halo exchanges get their own communicator, so their
            # messages never match the atmosphere's when the two step concurrently.
            communicator = MPI.Comm_dup(comms_ctx.mpicomm),
        )
    OC.Oceananigans.defaults.FloatType = FT_ocean

    # Use ClimaParams for Oceananigans planetary constants
    OC.Oceananigans.defaults.gravitational_acceleration =
        coupled_param_dict["gravitational_acceleration"]
    OC.Oceananigans.defaults.planet_rotation_rate =
        coupled_param_dict["angular_velocity_planet_rotation"]
    OC.Oceananigans.defaults.planet_radius = coupled_param_dict["planet_radius"]

    # Create ocean simulation
    simple_ocean && @info "Using simpler ocean setup; to be used for software testing only."
    closure =
        simple_ocean || Nz <= 10 ? simplified_ocean_closure() : default_one_degree_closure()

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


    # Precompute COARE3 roughness parameters
    # (These live on the coupler's exchange grid, so they must use `FT`)
    coare3_roughness_params = CC.Fields.Field(SF.COARE3RoughnessParams{FT}, boundary_space)
    coare3_roughness_params .= SF.COARE3RoughnessParams{FT}()

    # Get some ocean properties and parameters (including COARE3 roughness params)
    ocean_properties = (;
        reference_density = coupled_param_dict["density_ocean_reference"],
        heat_capacity = coupled_param_dict["specific_heat_ocean"],
        σ = coupled_param_dict["stefan_boltzmann_constant"],
        C_to_K = coupled_param_dict["temperature_water_freeze"],
        coare3_roughness_params,
    )

    if !has_ocean
        ocean = grid = ice_concentration = nothing
    else
        # Only the root builds the ocean under exchange_on_root, so it fetches artifacts alone
        context = exchange_on_root ? ClimaComms.SingletonCommsContext() : comms_ctx
        ocean = ocean_simulation(
            arch,
            ocean_grid;
            context,
            clock,
            stop_time,
            simple_ocean,
            closure,
            depth,
            Nz,
            # need to pass ρ₀ explicitly because it isn't in `Oceananigans.defaults`:
            reference_density = ocean_properties.reference_density,
        )
        ocean.Δt = float(dt)

        # Set initial condition to the EN4 state estimate at start_date (monthly)
        set_ocean_initial_conditions!(ocean.model, start_date)
        grid = ocean.model.grid

        # Initialize with 0 ice concentration; this will be updated in `resolve_area_fractions!`
        # if the ocean is coupled to a non-prescribed sea ice model.
        ice_concentration = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    end

    # Construct the remapper object and allocate scratch space
    remapping =
        split ? construct_split_remapper(grid, boundary_space, component_groups) :
        exchange_on_root ? construct_root_remapper(grid, boundary_space) :
        construct_remapper(grid, boundary_space; use_intersection_grid)

    # Create a dummy area fraction that will get overwritten in `update_surface_fractions!`
    area_fraction = ones(boundary_space)

    sim = OceananigansSimulation(
        ocean,
        area_fraction,
        ocean_properties,
        remapping,
        ice_concentration,
        dt,
        clock,
    )

    isnothing(ocean) || ocean_diagnostic_interval == "never" || add_ocean_diagnostics!(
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
    isnothing(ocean) && return nothing
    model = ocean.model

    (Tmin, Tmax) = extrema(model.tracers.T)
    (Smin, Smax) = extrema(model.tracers.S)
    (ηmin, ηmax) = extrema(model.free_surface.displacement)
    umax = maximum(abs, model.velocities.u)
    vmax = maximum(abs, model.velocities.v)
    wmax = maximum(abs, model.velocities.w)
    @info "Ocean | time: $(Interfacer.current_date(cs, model.clock.time)), iteration: $(OC.iteration(ocean)), " *
          "extrema(η): ($(round(ηmin, sigdigits=2)), $(round(ηmax, sigdigits=2))) " *
          "extrema(T, S): ($(round(Tmin, digits=2)), $(round(Tmax, digits=2))) ᵒC, " *
          "($(round(Smin, digits=2)), $(round(Smax, digits=2))) psu " *
          "maximum(u): ($(round(umax, sigdigits=2)), $(round(vmax, sigdigits=2)), $(round(wmax, sigdigits=2))) m/s"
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
`Interfacer.remap` method dispatch in `climaocean_helpers.jl`.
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

Under MPI these are ConservativeRegridding's distributed regridders: each
process keeps the rows of the entries it stores and receives the source values
those rows use.

The `Interfacer.remap!` methods in `climaocean_helpers.jl` accept
`CC.Fields.Field` directly as source or destination; for low-level use, call
`CR.regrid!(dst, remapper, src)`.

When `use_intersection_grid = true` and the boundary space is a
`SpectralElementSpace2D`, the returned NamedTuple additionally carries the
device-resident [`ExchangeGrid`](@ref) of this process, the static
`wet_ocean_fraction` field (DSS'd nodal wet coverage), the per-polygon flux
states and boundary-space flux scratch, and `use_exchange_grid::Bool`
indicating the exchange-grid path is active.
"""
function construct_remapper(grid_oc, boundary_space; use_intersection_grid = true)
    context = ClimaComms.context(boundary_space)
    use_exchange_grid =
        use_intersection_grid && boundary_space isa CC.Spaces.SpectralElementSpace2D
    use_exchange_grid ||
        context isa ClimaComms.SingletonCommsContext ||
        error(
            "The regridder-based exchange runs on one process; set use_intersection_grid: true",
        )
    FT = CC.Spaces.undertype(boundary_space)
    R = CC.Spaces.topology(boundary_space).mesh.domain.radius
    manifold = CR.Spherical(; radius = FT(R))
    arch = OC.architecture(grid_oc)

    if context isa ClimaComms.SingletonCommsContext
        grid_oc_underlying_cpu = OC.on_architecture(OC.CPU(), underlying_grid(grid_oc))
        boundary_space_cpu = single_process_space(boundary_space)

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
        remapper_oc_to_cc = convert_regridder_eltype(FT, remapper_oc_to_cc)
        remapper_cc_to_oc = convert_regridder_eltype(FT, remapper_cc_to_oc)
        remapper_oc_to_cc = OC.Architectures.on_architecture(arch, remapper_oc_to_cc)
        remapper_cc_to_oc = OC.Architectures.on_architecture(arch, remapper_cc_to_oc)
    else
        # The distributed regridders are built on the device of `boundary_space`.
        remapper_oc_to_cc = CR.Regridder(
            manifold,
            boundary_space,
            underlying_grid(grid_oc);
            normalize = false,
            threaded = false,
        )
        remapper_cc_to_oc = CR.Regridder(
            manifold,
            underlying_grid(grid_oc),
            boundary_space;
            normalize = false,
            threaded = false,
        )
    end

    # Construct three 2D Oceananigans Center/Center fields to use as scratch space while remapping
    scratch_field_oc1 = OC.Field{OC.Center, OC.Center, Nothing}(grid_oc)
    scratch_field_oc2 = OC.Field{OC.Center, OC.Center, Nothing}(grid_oc)
    scratch_field_oc3 = OC.Field{OC.Center, OC.Center, Nothing}(grid_oc)

    # Allocate space for a Field of UVVectors, which we need for remapping momentum fluxes
    temp_uv_vec = CC.Fields.Field(CC.Geometry.UVVector{FT}, boundary_space)

    # Exchange (intersection) grid: geometry built on CPU, applied on device.
    if use_exchange_grid
        exchange_grid_cpu = build_exchange_grid(boundary_space, grid_oc)
        wet_ocean_fraction = wet_ocean_fraction_field(boundary_space, exchange_grid_cpu)
        exchange_grid = on_device(arch, exchange_grid_cpu)

        # Per-polygon flux scratch, boundary-space flux scratch fields (in the
        # layout `update_flux_fields!` expects), the boundary-space nodal
        # coverage of the current flux weight (`scatter_poly_fluxes_to_boundary!`
        # fills it each step), a copy of each downward flux for its DSS, and a
        # shared DSS buffer.
        ocean_flux_state = ExchangeFluxState{FT}(arch, exchange_grid_cpu.n_poly)
        ice_flux_state = IceExchangeState{FT}(arch, exchange_grid_cpu.n_poly)
        weight_cov_scratch = CC.Fields.zeros(boundary_space)
        downward_flux_scratch = (;
            SW_d = CC.Fields.zeros(boundary_space),
            SW_d_diffuse = CC.Fields.zeros(boundary_space),
            LW_d = CC.Fields.zeros(boundary_space),
            P_liq = CC.Fields.zeros(boundary_space),
            P_snow = CC.Fields.zeros(boundary_space),
        )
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
        # Buffers that DSS several fields with one exchange: the coverage with the
        # scattered fluxes, the coverage with one emission temperature, and each set
        # of downward fluxes gathered by `gather_downward_fluxes!`.
        if isnothing(flux_dss_buffer)
            scattered_flux_dss_buffer = nothing
            coverage_pair_dss_buffer = nothing
            downward_dss_buffers = nothing
        else
            scattered_flux_dss_buffer = CC.Spaces.create_dss_buffer(
                weight_cov_scratch,
                scattered_flux_fields(flux_scratch)...,
            )
            coverage_pair_dss_buffer =
                CC.Spaces.create_dss_buffer(weight_cov_scratch, flux_scratch.F_sh)
            downward_dss_buffers = (;
                all = CC.Spaces.create_dss_buffer(values(downward_flux_scratch)...),
                radiation = CC.Spaces.create_dss_buffer(
                    downward_flux_scratch.SW_d,
                    downward_flux_scratch.LW_d,
                ),
            )
        end
    else
        exchange_grid = nothing
        wet_ocean_fraction = nothing
        ocean_flux_state = nothing
        ice_flux_state = nothing
        weight_cov_scratch = nothing
        downward_flux_scratch = nothing
        flux_scratch = nothing
        flux_dss_buffer = nothing
        scattered_flux_dss_buffer = nothing
        coverage_pair_dss_buffer = nothing
        downward_dss_buffers = nothing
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
        downward_flux_scratch,
        flux_scratch,
        flux_dss_buffer,
        scattered_flux_dss_buffer,
        coverage_pair_dss_buffer,
        downward_dss_buffers,
        uv_basis,
        # Resolved once: `Base.get_extension` builds a `PkgId` and is type-unstable
        mirror_fold! = get_ConservativeRegriddingOCExt().mirror_fold_partners!,
        use_exchange_grid,
        exchange_on_root = false,
    )
end

"""
    construct_root_remapper(grid_oc, boundary_space)

[`construct_remapper`](@ref) with the exchange on the root rank (`grid_oc` is
`nothing` elsewhere). The root builds it on a single-process replica of
`boundary_space` holding the gathered inputs and its outputs (`exchange_fields`).
Every rank holds the scattered `wet_ocean_fraction` and `flux_fields`, a staging
field (`local_scratch`) and each rank's data length (`rank_counts`).
"""
function construct_root_remapper(grid_oc, boundary_space)
    context = ClimaComms.context(boundary_space)
    local_scratch = CC.Fields.zeros(boundary_space)
    rank_counts = MPI.Allgather(length(parent(local_scratch)), context.mpicomm)
    wet_ocean_fraction = CC.Fields.zeros(boundary_space)
    flux_fields = (;
        F_turb_ρτxz = CC.Fields.zeros(boundary_space),
        F_turb_ρτyz = CC.Fields.zeros(boundary_space),
        F_sh = CC.Fields.zeros(boundary_space),
        F_lh = CC.Fields.zeros(boundary_space),
        F_turb_moisture = CC.Fields.zeros(boundary_space),
        T_2m = CC.Fields.zeros(boundary_space),
        q_2m = CC.Fields.zeros(boundary_space),
    )
    remapping = if ClimaComms.iamroot(context)
        space = single_process_space(boundary_space, ClimaComms.device(context))
        root = construct_remapper(grid_oc, space)
        names = exchange_field_names()
        exchange_fields = (;
            NamedTuple{names}(map(_ -> CC.Fields.zeros(space), names))...,
            root.flux_scratch...,
        )
        exchange_fields.scalar_temp .= root.wet_ocean_fraction
        # `wet_ocean_fraction` replaces the root's, which is on the replica
        (;
            root...,
            exchange_fields,
            wet_ocean_fraction,
            flux_fields,
            local_scratch,
            rank_counts,
            exchange_on_root = true,
        )
    else
        (;
            exchange_fields = nothing,
            wet_ocean_fraction,
            flux_fields,
            local_scratch,
            rank_counts,
            use_exchange_grid = true,
            exchange_on_root = true,
        )
    end
    scatter_from_root!(wet_ocean_fraction, remapping, :scalar_temp)
    return remapping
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
    isnothing(ocean_sim.ocean) && return nothing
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
    n_steps = round(Int, (t - sim.clock.time) / sim.model_Δt)
    for _ in 1:n_steps
        step_model!(sim.ocean, sim.clock, sim.model_Δt)
    end
    return nothing
end

NVTX.@annotate function Interfacer.step!(sim::OceananigansSimulation, t::ITime)
    Δt_msec = date(t) - sim.clock.time
    model_Δt_msec = counter(sim.model_Δt) * Dates.Millisecond(period(sim.model_Δt))
    n_steps = div(Δt_msec, model_Δt_msec) # integer division; exact for Millisecond periods
    for _ in 1:n_steps
        step_model!(sim.ocean, sim.clock, float(sim.model_Δt))
    end
    return nothing
end

Interfacer.is_overlapped(::OceananigansSimulation) = true

Interfacer.get_field(sim::OceananigansSimulation, ::Val{:area_fraction}) = sim.area_fraction

# TODO: Better values for these, read from ClimaParams
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:roughness_model}) = :coare3
# The ocean's float type, also on the ranks without the ocean
ocean_float_type(sim::OceananigansSimulation) = typeof(sim.ocean_properties.σ)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:coare3_roughness_params}) =
    sim.ocean_properties.coare3_roughness_params
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:roughness_buoyancy}) =
    ocean_float_type(sim)(5.8e-5)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:roughness_momentum}) =
    ocean_float_type(sim)(5.8e-5)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:emissivity}) =
    ocean_float_type(sim)(0.97)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:surface_direct_albedo}) =
    ocean_float_type(sim)(0.06)
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:surface_diffuse_albedo}) =
    ocean_float_type(sim)(0.06)

"""
    FieldExchanger.import_atmos_fields!(csf, sim::OceananigansSimulation, atmos_sim)

Import `csf.SW_d_diffuse` [W m⁻²], the diffuse part of the downwelling shortwave
`csf.SW_d`, which open water reflects with its diffuse albedo. With the exchange on
the root rank, also gather the near-surface atmospheric state the ocean and sea-ice
turbulent fluxes read onto it.
"""
function FieldExchanger.import_atmos_fields!(csf, sim::OceananigansSimulation, atmos_sim)
    Interfacer.get_field!(csf.SW_d_diffuse, atmos_sim, Val(:diffuse_fraction))
    csf.SW_d_diffuse .*= csf.SW_d
    sim.remapping.exchange_on_root && gather_to_root!(
        sim.remapping,
        csf,
        (
            :T_atmos,
            :q_tot_atmos,
            :q_liq_atmos,
            :q_ice_atmos,
            :ρ_atmos,
            :u_int,
            :v_int,
            :height_int,
            :height_sfc,
        ),
    )
    return nothing
end

Interfacer.add_coupler_fields!(coupler_field_names, ::OceananigansSimulation) =
    push!(coupler_field_names, :SW_d_diffuse, :F_runoff)

FieldExchanger.accumulated_coupler_fields(::OceananigansSimulation) =
    (:SW_d, :SW_d_diffuse, :LW_d, :P_liq, :P_snow, :F_runoff)

# NOTE: This is 3D, but it will be remapped to 2D
Interfacer.get_field(sim::OceananigansSimulation, ::Val{:surface_temperature}) =
    sim.ocean.model.tracers.T + sim.ocean_properties.C_to_K # convert from Celsius to Kelvin

"""
    Interfacer.get_field!(target_field, sim::OceananigansSimulation, ::Val{:surface_temperature})

Open-water surface temperature on the boundary space, from which the atmosphere computes
the emitted longwave. With the exchange grid it is the `(1 - SIC)`-weighted
control-volume transfer of `T⁴`, so that the open-ocean area fraction times `ϵσT⁴`
integrates to the emission `(1 - SIC) ϵσT⁴` the ocean loses on each polygon.
"""
function Interfacer.get_field!(
    target_field,
    sim::OceananigansSimulation,
    ::Val{:surface_temperature},
)
    remapping = sim.remapping
    if !remapping.use_exchange_grid
        surface_temperature = Interfacer.get_field(sim, Val(:surface_temperature))
        Interfacer.remap!(target_field, surface_temperature, remapping)
        return nothing
    end
    if remapping.exchange_on_root
        isnothing(sim.ocean) ||
            ocean_emission_temperature!(remapping.exchange_fields.scalar_temp, sim)
        scatter_from_root!(target_field, remapping, :scalar_temp)
    else
        ocean_emission_temperature!(target_field, sim)
    end
    return nothing
end

# The `(1 - SIC)`-weighted control-volume transfer of the SST's `T⁴` onto `field`
function ocean_emission_temperature!(field, sim::OceananigansSimulation)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    fs = remapping.ocean_flux_state
    C_to_K = eltype(fs.scratch1)(sim.ocean_properties.C_to_K)
    Nz = sim.ocean.model.grid.Nz
    gather_cells_to_polys!(
        (fs.scratch1, fs.scratch2),
        eg,
        (
            vec(OC.interior(sim.ocean.model.tracers.T, :, :, Nz)),
            vec(OC.interior(sim.ice_concentration, :, :, 1)),
        ),
    )
    @. fs.scratch1 = (fs.scratch1 + C_to_K)^4
    @. fs.scratch2 = 1 - fs.scratch2
    emission_temperature!(field, remapping, fs.scratch1, fs.scratch2)
    return field
end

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
SurfaceFluxes and Oceananigans both use the convention that a positive flux is an upward flux.
No sign change is needed during the exchange, except for moisture/salinity fluxes:
SurfaceFluxes provides moisture moving from atmosphere to ocean as a negative flux at the surface,
and Oceananigans represents moisture moving from atmosphere to ocean as a positive salinity flux,
so a sign change is needed when we convert from moisture to salinity flux.
"""
function FluxCalculator.update_turbulent_fluxes!(sim::OceananigansSimulation, fields)
    if sim.remapping.use_exchange_grid
        # The exchange-grid path pushes the per-polygon fluxes currently held
        # in `sim.remapping.ocean_flux_state` (`fields` is ignored: the
        # boundary-space fields are a coarser view of the same fluxes).
        isnothing(sim.ocean) || push_exchange_fluxes_to_ocean!(sim)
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
    oc_flux_u = surface_flux(sim.ocean.model.velocities.u)
    oc_flux_v = surface_flux(sim.ocean.model.velocities.v)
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

    # TODO: Note, SW radiation penetrates the surface. Right now, we just put
    # everything on the surface, but later we will need to account for this.
    oc_flux_T = surface_flux(sim.ocean.model.tracers.T)
    OC.interior(oc_flux_T, :, :, 1) .+=
        (1.0 .- ice_concentration) .* (remapped_F_lh .+ remapped_F_sh) ./
        (reference_density * heat_capacity)

    # Add the part of the salinity flux that comes from the moisture flux, we also need to
    # add the component due to precipitation (that was done with the radiative fluxes)
    Interfacer.remap!(sim.remapping.scratch_field_oc1, F_turb_moisture, sim.remapping) # moisture flux
    remapped_moisture = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)

    oc_flux_S = surface_flux(sim.ocean.model.tracers.S)
    surface_salinity = OC.interior(sim.ocean.model.tracers.S, :, :, grid.Nz)
    OC.interior(oc_flux_S, :, :, 1) .-=
        (1.0 .- ice_concentration) .* surface_salinity .*
        (remapped_moisture ./ reference_density)
    return nothing
end

"""
    FluxCalculator.compute_surface_fluxes!(csf, sim::OceananigansSimulation,
                                           atmos_sim, thermo_params,
                                           accumulator = nothing)

Compute atmosphere-ocean turbulent fluxes on the exchange (intersection)
grid with [`compute_ocean_exchange_fluxes!`](@ref) and hand them to
`FluxCalculator.update_flux_fields!`, which applies the (exchange-grid
derived) area-fraction weighting for the coupler sums and triggers the
ocean-side push or the accumulator. With the exchange on the root rank, the
fluxes are computed there from the gathered coupler fields and scattered to
the boundary space first.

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
    if remapping.exchange_on_root
        isnothing(sim.ocean) || compute_ocean_exchange_fluxes!(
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
        compute_ocean_exchange_fluxes!(sim, csf, atmos_sim, thermo_params)
        fluxes = remapping.flux_scratch
    end
    FluxCalculator.update_flux_fields!(csf, sim, fluxes, accumulator)
    return nothing
end

"""
    compute_ocean_exchange_fluxes!(sim::OceananigansSimulation, csf, atmos_sim, thermo_params)

One SurfaceFluxes evaluation per polygon, with the atmospheric state gathered
from the SE nodes of the coupler fields `csf` and the SST read directly from
the owning ocean cell. The per-polygon fluxes are aggregated to the boundary
space (see `scatter_poly_fluxes_to_boundary!`).
"""
NVTX.@annotate function compute_ocean_exchange_fluxes!(
    sim::OceananigansSimulation,
    csf,
    atmos_sim::Interfacer.AbstractAtmosSimulation,
    thermo_params,
)
    remapping = sim.remapping
    eg = remapping.exchange_grid
    fs = remapping.ocean_flux_state
    FT = eltype(fs.T_sfc)
    surface_fluxes_params = FluxCalculator.get_surface_params(atmos_sim)

    # Gather the atmospheric and ocean-surface state onto the polygons.
    gather_atmos_state_to_polys!(fs, eg, csf, remapping.temp_uv_vec, remapping.uv_basis)
    Nz = size(sim.ocean.model.grid, 3)
    gather_cells_to_polys!(
        (fs.T_sfc, fs.sic),
        eg,
        (
            vec(OC.interior(sim.ocean.model.tracers.T, :, :, Nz)),
            vec(OC.interior(sim.ice_concentration, :, :, 1)),
        ),
    )
    fs.T_sfc .+= FT(sim.ocean_properties.C_to_K)

    # COARE3 roughness is spatially uniform, so the whole flux configuration
    # is a scalar kernel argument.
    config = SF.SurfaceFluxConfig(
        SF.COARE3RoughnessParams{FT}(),
        SF.ConstantGustinessSpec(FT(1)),
    )
    compute_ocean_polygon_fluxes!(fs, surface_fluxes_params, thermo_params, config)

    # The ocean fluxes apply to the open-water part of each polygon.
    @. fs.scratch2 = 1 - fs.sic
    scatter_poly_fluxes_to_boundary!(remapping, eg, fs, fs.scratch2)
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
    scatter_polys_to_cells!((τu_cells, τv_cells), eg, (fs.scratch1, fs.scratch2))
    mirror_fold_partners!(τu_cells, grid, remapping)
    mirror_fold_partners!(τv_cells, grid, remapping)
    oc_flux_u = surface_flux(sim.ocean.model.velocities.u)
    oc_flux_v = surface_flux(sim.ocean.model.velocities.v)
    set_from_extrinsic_vector!(
        (; u = oc_flux_u, v = oc_flux_v),
        grid,
        remapping.scratch_field_oc1,
        remapping.scratch_field_oc2,
    )

    # Heat: (1 - SIC)-weighted turbulent heat flux per polygon. Salinity: moisture
    # flux (upward positive) per polygon, multiplied by the local surface salinity
    # at the cell level.
    @. fs.scratch1 =
        (1 - fs.sic) * (fs.F_lh + fs.F_sh) / (reference_density * heat_capacity)
    @. fs.scratch2 = (1 - fs.sic) * fs.F_moisture / reference_density
    heat_cells = vec(OC.interior(remapping.scratch_field_oc1, :, :, 1))
    moisture_cells = vec(OC.interior(remapping.scratch_field_oc2, :, :, 1))
    scatter_polys_to_cells!((heat_cells, moisture_cells), eg, (fs.scratch1, fs.scratch2))
    mirror_fold_partners!(heat_cells, grid, remapping)
    mirror_fold_partners!(moisture_cells, grid, remapping)
    oc_flux_T = surface_flux(sim.ocean.model.tracers.T)
    OC.interior(oc_flux_T, :, :, 1) .+= OC.interior(remapping.scratch_field_oc1, :, :, 1)
    oc_flux_S = surface_flux(sim.ocean.model.tracers.S)
    surface_salinity = OC.interior(sim.ocean.model.tracers.S, :, :, grid.Nz)
    OC.interior(oc_flux_S, :, :, 1) .-=
        surface_salinity .* OC.interior(remapping.scratch_field_oc2, :, :, 1)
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
    iszero(acc.n_steps[]) && return nothing
    if !isnothing(sim.ocean)
        average_and_reset_exchange_accumulators!(sim.remapping.ocean_flux_state)
        push_exchange_fluxes_to_ocean!(sim)
    end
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

Update the portion of the surface_fluxes for T and S that is due to radiation,
precipitation, and land runoff. The rest will be updated in `update_turbulent_fluxes!`.

This function sets the surface fluxes directly, overwriting any previous values.
Additional contributions will be made in `update_turbulent_fluxes!` and `ocean_seaice_fluxes!`.

When the exchange grid is active, the work is done per polygon in
[`push_exchange_radiation_to_ocean!`](@ref); the fallback below remaps with
`sim.remapping`, whose regridder is unaware of the immersed mask.

A note on sign conventions:
ClimaAtmos and Oceananigans both use the convention that a positive flux is an upward flux.
No sign change is needed during the exchange, except for precipitation/salinity fluxes.
ClimaAtmos provides precipitation as a negative flux at the surface, and
Oceananigans represents precipitation as a positive salinity flux,
so a sign change is needed when we convert from precipitation to salinity flux.
"""
function FieldExchanger.update_sim!(sim::OceananigansSimulation, csf)
    if sim.remapping.use_exchange_grid
        if sim.remapping.exchange_on_root
            gather_to_root!(
                sim.remapping,
                csf,
                (:SW_d, :SW_d_diffuse, :LW_d, :P_liq, :P_snow, :F_runoff),
            )
            isnothing(sim.ocean) ||
                push_exchange_radiation_to_ocean!(sim, sim.remapping.exchange_fields)
        else
            push_exchange_radiation_to_ocean!(sim, csf)
        end
        return nothing
    end

    (; reference_density, heat_capacity) = sim.ocean_properties
    grid = sim.ocean.model.grid
    Nz = grid.Nz
    ice_concentration = OC.interior(sim.ice_concentration, :, :, 1)

    # Reset fluxes to 0 at the start of the step
    oc_flux_T = surface_flux(sim.ocean.model.tracers.T)
    OC.interior(oc_flux_T, :, :, 1) .= 0
    oc_flux_S = surface_flux(sim.ocean.model.tracers.S)
    OC.interior(oc_flux_S, :, :, 1) .= 0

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
    (; σ, C_to_K) = sim.ocean_properties
    ϵ = Interfacer.get_field(sim, Val(:emissivity)) # scalar

    # Compute radiative contribution.
    rad_T_flux = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)
    rad_T_flux .=
        (1.0 .- ice_concentration) .* (
            .-remapped_SW_absorbed .-
            ϵ * (
                remapped_LW_d .-
                σ .* (C_to_K .+ OC.interior(sim.ocean.model.tracers.T, :, :, Nz)) .^ 4
            )
        ) ./ (reference_density * heat_capacity)
    OC.interior(oc_flux_T, :, :, 1) .+= rad_T_flux

    # Remap precipitation fields onto scratch arrays; rename for clarity
    Interfacer.remap!(sim.remapping.scratch_field_oc1, csf.P_liq, sim.remapping) # liquid precipitation
    remapped_P_liq = OC.interior(sim.remapping.scratch_field_oc1, :, :, 1)

    Interfacer.remap!(sim.remapping.scratch_field_oc2, csf.P_snow, sim.remapping) # snow precipitation
    remapped_P_snow = OC.interior(sim.remapping.scratch_field_oc2, :, :, 1)

    Interfacer.remap!(sim.remapping.scratch_field_oc3, csf.F_runoff, sim.remapping) # runoff
    remapped_runoff = OC.interior(sim.remapping.scratch_field_oc3, :, :, 1)

    # Rain and runoff drain through ice while snow can accumulate there.
    # Note the negative sign here to account for the sign change from precipitation to salinity flux
    OC.interior(oc_flux_S, :, :, 1) .-=
        OC.interior(sim.ocean.model.tracers.S, :, :, Nz) .*
        (remapped_P_liq .+ (1.0 .- ice_concentration) .* remapped_P_snow .+ remapped_runoff) ./
        reference_density
    return nothing
end

"""
    push_exchange_radiation_to_ocean!(sim::OceananigansSimulation, csf)

Exchange-grid form of the radiative and freshwater part of
[`FieldExchanger.update_sim!`](@ref): zero the tracer flux BCs, gather the
downwelling radiation, precipitation, and runoff from the coupler fields `csf`
onto the polygons, weight radiation and snow by the open-water fraction
`(1 - SIC)` *per polygon*, and scatter the result onto the tracer flux BCs.
Only wet polygons exist, so dry cells receive exactly nothing.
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
    C_to_K = FT(sim.ocean_properties.C_to_K)
    α_direct = FT(Interfacer.get_field(sim, Val(:surface_direct_albedo))) # scalar
    α_diffuse = FT(Interfacer.get_field(sim, Val(:surface_diffuse_albedo))) # scalar
    ϵ = FT(Interfacer.get_field(sim, Val(:emissivity))) # scalar

    oc_flux_T = surface_flux(sim.ocean.model.tracers.T)
    OC.interior(oc_flux_T, :, :, 1) .= 0
    oc_flux_S = surface_flux(sim.ocean.model.tracers.S)
    OC.interior(oc_flux_S, :, :, 1) .= 0

    # `update_sim!` runs before `compute_surface_fluxes!` in a coupling step,
    # so the surface state gathered there is one step stale here: re-gather.
    gather_cells_to_polys!(
        (fs.T_sfc, fs.sic),
        eg,
        (
            vec(OC.interior(sim.ocean.model.tracers.T, :, :, Nz)),
            vec(OC.interior(sim.ice_concentration, :, :, 1)),
        ),
    )
    fs.T_sfc .+= C_to_K
    SW_d_diffuse = fs.scratch2
    gather_downward_fluxes!(
        (;
            fs.SW_d,
            SW_d_diffuse,
            fs.LW_d,
            fs.P_liq,
            fs.P_snow,
        ),
        remapping,
        csf,
    )

    # TODO: Note, SW radiation penetrates the surface. Right now, we just put
    # everything on the surface, but later we will need to account for this.
    # The direct beam is reflected with the direct albedo and the diffuse part with the
    # diffuse albedo.
    @. fs.scratch1 =
        (1 - fs.sic) * (
            -(1 - α_direct) * (fs.SW_d - SW_d_diffuse) - (1 - α_diffuse) * SW_d_diffuse -
            ϵ * (fs.LW_d - σ * fs.T_sfc^4)
        ) / (ρ_ref * c_p)
    rad_cells = vec(OC.interior(remapping.scratch_field_oc3, :, :, 1))
    scatter_polys_to_cells!(rad_cells, eg, fs.scratch1)
    mirror_fold_partners!(rad_cells, grid, remapping)
    OC.interior(oc_flux_T, :, :, 1) .+= OC.interior(remapping.scratch_field_oc3, :, :, 1)

    runoff = fs.scratch2
    gather_nodes_to_polys!(runoff, eg, se_nodal_vec(csf.F_runoff))

    # Rain and runoff drain through ice while snow can accumulate there. Note the
    # negative sign below to account for the sign change from precipitation to
    # salinity flux.
    @. fs.scratch1 = (fs.P_liq + (1 - fs.sic) * fs.P_snow + runoff) / ρ_ref
    precip_cells = vec(OC.interior(remapping.scratch_field_oc3, :, :, 1))
    scatter_polys_to_cells!(precip_cells, eg, fs.scratch1)
    mirror_fold_partners!(precip_cells, grid, remapping)
    oc_flux_S = surface_flux(sim.ocean.model.tracers.S)
    OC.interior(oc_flux_S, :, :, 1) .-=
        OC.interior(sim.ocean.model.tracers.S, :, :, Nz) .*
        OC.interior(remapping.scratch_field_oc3, :, :, 1)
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
