"""
    ComponentGroups

Split the MPI processes of a coupled run by component (`ocean_ranks > 0`).

The first `nprocs - ocean_ranks` processes (the *atmosphere group*) run the
atmosphere and land; the last `ocean_ranks` processes (the *ocean group*) run the
ocean, sea ice and exchange grid. World rank 0 is in the atmosphere group, so the
root-only logging and output-directory setup behave as before.

Both groups run the same coupling loop. Each holds its own copy of the boundary
space, the same mesh and element order partitioned over its own processes, and
stand-ins for the components it does not run:

- on the atmosphere group, the ocean and sea ice hold no state (`ocean === nothing`),
  as on the non-root ranks under `exchange_on_root`;
- on the ocean group, the atmosphere and land are [`RemoteAtmosSimulation`](@ref)
  and [`RemoteLandSimulation`](@ref), which do nothing.

Wherever `exchange_on_root` gathers coupler fields to the root or scatters results
from it, the split instead moves element blocks between the two partitions
(`ClimaCouplerCMIPExt.GroupTransfer`), so the ocean group runs the ordinary
distributed exchange over its own processes. The groups therefore step their
components concurrently, on different GPUs, and meet only at those transfers.

Not supported yet: checkpointing and restarts, coupler diagnostics, and the
conservation checks.
"""
module ComponentGroups

import ClimaComms
import ClimaCore as CC
import ..Interfacer, ..FluxCalculator, ..FieldExchanger

export ComponentGroupInfo, is_atmos_rank, is_ocean_rank

"""
    ComponentGroupInfo

- `role`: `:atmos` or `:ocean`, the group of this process
- `world_context`: the MPI context of all processes
- `context`: the context of this process's group (a `SingletonCommsContext` when
  the group has one process)
- `world_comm`: a duplicate of the world communicator, for the transfers between
  the groups
- `n_atmos`, `n_ocean`: the number of processes in each group
"""
struct ComponentGroupInfo{W, C, M}
    role::Symbol
    world_context::W
    context::C
    world_comm::M
    n_atmos::Int
    n_ocean::Int
end

is_atmos_rank(groups::ComponentGroupInfo) = groups.role === :atmos
is_ocean_rank(groups::ComponentGroupInfo) = groups.role === :ocean

# The groups of this run, or `nothing` when every component runs on every process
const CURRENT = Ref{Any}(nothing)

"""
    writes_run_artifacts()

Whether this process writes the run-level artifacts (`sypd.txt` and the like). With
the component split only the atmosphere group does, so the two groups never race
for the same files.
"""
writes_run_artifacts() = isnothing(CURRENT[]) || is_atmos_rank(CURRENT[])

"""
    split_groups(world_context, n_ocean) -> ComponentGroupInfo

Split the processes of `world_context` into the atmosphere and ocean groups.
Implemented in `ClimaCouplerCMIPExt`, which loads MPI.
"""
function split_groups end

"""
    bcast_from_atmos_root(groups, obj)

Broadcast `obj` from world rank 0 (the atmosphere group's root) to every process.
Implemented in `ClimaCouplerCMIPExt`.
"""
function bcast_from_atmos_root end

"""
    setup(world_context, config_dict) -> Union{Nothing, ComponentGroupInfo}

The component groups requested by `config_dict["ocean_ranks"]`, or `nothing` when
it is 0. Records them in `CURRENT`.
"""
function setup(world_context, config_dict)
    n_ocean = get(config_dict, "ocean_ranks", 0)
    if n_ocean <= 0
        CURRENT[] = nothing
        return nothing
    end
    world_context isa ClimaComms.SingletonCommsContext && error(
        "ocean_ranks = $n_ocean needs an MPI run (CLIMACOMMS_CONTEXT=MPI) with more than \
         $n_ocean processes",
    )
    hasmethod(split_groups, Tuple{typeof(world_context), Int}) || error(
        "ocean_ranks needs ClimaCouplerCMIPExt; load MPI, Oceananigans, ClimaSeaIce, \
         ClimaAtmos, ConservativeRegridding, KernelAbstractions and Adapt first",
    )
    get(config_dict, "exchange_on_root", false) &&
        error("ocean_ranks and exchange_on_root cannot both be set")
    get(config_dict, "use_intersection_grid", true) ||
        error("ocean_ranks needs use_intersection_grid: true")
    get(config_dict, "ocean_model", "") == "oceananigans" ||
        error("ocean_ranks needs ocean_model: oceananigans")
    groups = split_groups(world_context, Int(n_ocean))
    CURRENT[] = groups
    @info "Component split: atmosphere and land on $(groups.n_atmos) process(es), \
           ocean and sea ice on $(groups.n_ocean)"
    return groups
end

"""
    group_boundary_space(groups, boundary_space)

The boundary space of this process's group. The atmosphere group already has it
(`boundary_space`, from the atmosphere); the ocean group builds the same mesh,
element order and quadrature over its own processes, from the atmosphere root's
copy. Collective over all processes.
"""
function group_boundary_space(groups::ComponentGroupInfo, boundary_space)
    spec = if is_atmos_rank(groups) && ClimaComms.iamroot(groups.world_context)
        grid = CC.Spaces.grid(boundary_space)
        topology = grid.topology
        (;
            topology.mesh,
            topology.elemorder,
            topology.orderindex,
            grid.quadrature_style,
            grid.enable_bubble,
            grid.discretization,
        )
    else
        nothing
    end
    spec = bcast_from_atmos_root(groups, spec)
    is_atmos_rank(groups) && return boundary_space

    topology = CC.Topologies.Topology2D(
        groups.context,
        spec.mesh,
        spec.elemorder,
        nothing,
        spec.orderindex,
    )
    grid = CC.Grids.SpectralElementGrid2D(
        topology,
        spec.quadrature_style;
        enable_bubble = spec.enable_bubble,
        discretization = spec.discretization,
    )
    return CC.Spaces.SpectralElementSpace2D(grid)
end

###############################################################################
### Stand-ins for the atmosphere and land on the ocean group
###############################################################################

"""
    RemoteAtmosSimulation(dt, surface_fluxes_params)

The atmosphere on the ocean group, where it does not run. It steps and updates
nothing, and imports nothing into the coupler fields: the ocean and sea ice read
the atmospheric state that the transfers bring from the atmosphere group. It
provides the surface-flux parameters, which the exchange-grid fluxes need.
"""
struct RemoteAtmosSimulation{SFP} <: Interfacer.AbstractAtmosSimulation
    dt::Float64
    surface_fluxes_params::SFP
end

Interfacer.step!(::RemoteAtmosSimulation, t::Union{Float64, Interfacer.ITime}) = nothing
Interfacer.sim_dt(sim::RemoteAtmosSimulation) = sim.dt
Interfacer.get_field!(target_field, ::RemoteAtmosSimulation, ::Val) = nothing
Interfacer.progress(::RemoteAtmosSimulation, cs) = nothing
FieldExchanger.update_sim!(::RemoteAtmosSimulation, csf) = nothing
FluxCalculator.update_turbulent_fluxes!(::RemoteAtmosSimulation, fields) = nothing
FluxCalculator.get_surface_params(sim::RemoteAtmosSimulation) = sim.surface_fluxes_params

"""
    RemoteLandSimulation(dt, area_fraction)

The land on the ocean group, where it does not run. It keeps the land area
fraction, which the surface-fraction update sets, and otherwise does nothing.
"""
struct RemoteLandSimulation{A} <: Interfacer.AbstractImplicitFluxSimulation
    dt::Float64
    area_fraction::A
end

Interfacer.step!(::RemoteLandSimulation, t::Union{Float64, Interfacer.ITime}) = nothing
Interfacer.sim_dt(sim::RemoteLandSimulation) = sim.dt
Interfacer.progress(::RemoteLandSimulation, cs) = nothing
Interfacer.get_field(sim::RemoteLandSimulation, ::Val{:area_fraction}) = sim.area_fraction
function Interfacer.update_field!(sim::RemoteLandSimulation, ::Val{:area_fraction}, field)
    sim.area_fraction .= field
    return nothing
end
function Interfacer.get_field!(target_field, sim::RemoteLandSimulation, ::Val{:area_fraction})
    target_field .= sim.area_fraction
    return nothing
end
# Emissivity 1 keeps the (unused) combined surface temperature of the ocean group finite
function Interfacer.get_field!(target_field, ::RemoteLandSimulation, ::Val{:emissivity})
    fill!(target_field, 1)
    return nothing
end
function Interfacer.get_field!(target_field, ::RemoteLandSimulation, ::Val)
    fill!(target_field, 0)
    return nothing
end
FieldExchanger.update_sim!(::RemoteLandSimulation, csf) = nothing
FluxCalculator.update_turbulent_fluxes!(::RemoteLandSimulation, fields) = nothing
FluxCalculator.add_screen_level_values!(csf, ::RemoteLandSimulation) = nothing

end # module ComponentGroups
