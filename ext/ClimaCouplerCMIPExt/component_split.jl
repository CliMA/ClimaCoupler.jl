#=
# Component split

With `ocean_ranks > 0` (see `ClimaCoupler.ComponentGroups`) the atmosphere and land
run on one group of processes and the ocean, sea ice and exchange grid on another.
Each group holds the boundary space partitioned over its own processes, in the
contiguous, rank-ordered element blocks ClimaCore always uses, so a boundary field
moves between the groups as element blocks: each process exchanges the overlap of
its block with each block of the other group, in one `MPI.Alltoallv!` over all
processes.

The split reuses the `exchange_on_root` code paths. Where those gather coupler
fields to the root, the atmosphere group sends them to the ocean group's
`exchange_fields`; where they scatter results from the root, the ocean group sends
them back. On the ocean group the exchange itself is the ordinary one, built by
`construct_remapper` over the ocean group's processes.
=#

import MPI
import KernelAbstractions

function ComponentGroups.split_groups(
    world_context::ClimaComms.MPICommsContext,
    n_ocean::Int,
)
    comm = world_context.mpicomm
    nprocs = MPI.Comm_size(comm)
    rank = MPI.Comm_rank(comm)
    n_atmos = nprocs - n_ocean
    n_atmos >= 1 || error(
        "ocean_ranks = $n_ocean leaves no process for the atmosphere ($nprocs processes)",
    )
    # World rank 0 is on the atmosphere group (root-only logging, output directories)
    role = rank < n_atmos ? :atmos : :ocean
    group_comm = MPI.Comm_split(comm, role === :atmos ? 0 : 1, rank)
    n_group = role === :atmos ? n_atmos : n_ocean
    device = ClimaComms.device(world_context)
    context =
        n_group == 1 ? ClimaComms.SingletonCommsContext(device) :
        ClimaComms.MPICommsContext(device, group_comm)
    return ComponentGroups.ComponentGroupInfo(
        role,
        world_context,
        context,
        MPI.Comm_dup(comm),
        n_atmos,
        n_ocean,
    )
end

ComponentGroups.bcast_from_atmos_root(groups::ComponentGroups.ComponentGroupInfo, obj) =
    MPI.bcast(obj, 0, groups.world_comm)

"""
    GroupTransfer

The element-block exchange of scalar boundary fields between the two groups.
`counts[r]` and `displs[r]` (in values) locate, in this process's data, the part
it exchanges with world rank `r - 1`: the overlap of the two processes' element
blocks, nonzero only for processes of the other group. The same counts serve both
directions, as sends on one side and receives on the other.
"""
struct GroupTransfer{B}
    comm::MPI.Comm
    on_ocean::Bool
    counts::Vector{Cint}
    displs::Vector{Cint}
    no_counts::Vector{Cint}
    empty::B
end

function GroupTransfer(groups::ComponentGroups.ComponentGroupInfo, local_scratch)
    comm = groups.world_comm
    nprocs = MPI.Comm_size(comm)
    elements = CC.Spaces.grid(axes(local_scratch)).topology.local_elem_gidx
    data = parent(local_scratch)
    values_per_element = length(data) ÷ length(elements)
    on_ocean = ComponentGroups.is_ocean_rank(groups)

    blocks = reshape(
        MPI.Allgather(Int[on_ocean, first(elements), last(elements)], comm),
        3,
        nprocs,
    )
    counts = zeros(Cint, nprocs)
    displs = zeros(Cint, nprocs)
    for r in 1:nprocs
        Bool(blocks[1, r]) == on_ocean && continue
        overlap = intersect(elements, blocks[2, r]:blocks[3, r])
        isempty(overlap) && continue
        counts[r] = length(overlap) * values_per_element
        displs[r] = (first(overlap) - first(elements)) * values_per_element
    end
    # Both groups partition the same elements, so each value goes to exactly one process
    sum(counts) == length(data) || error(
        "component split: this process's elements are not covered by the other group \
         (exchanges $(sum(counts)) of $(length(data)) values)",
    )
    return GroupTransfer(comm, on_ocean, counts, displs, zeros(Cint, nprocs), similar(data, 0))
end

# Drain this task's stream so MPI never races a kernel that reads or writes the buffer
_sync(data) = KernelAbstractions.synchronize(KernelAbstractions.get_backend(data))

_alltoallv!(t::GroupTransfer, send, send_counts, send_displs, recv, recv_counts, recv_displs) =
    MPI.Alltoallv!(
        MPI.VBuffer(send, send_counts, send_displs),
        MPI.VBuffer(recv, recv_counts, recv_displs),
        t.comm,
    )

"""
    transfer_to_ocean_group!(remapping, csf, name)

Send the atmosphere group's coupler field `csf.name` into the ocean group's
`remapping.exchange_fields.name`. Collective over all processes.
"""
function transfer_to_ocean_group!(remapping, csf, name::Symbol)
    t = remapping.transfer
    if t.on_ocean
        dest = parent(getproperty(remapping.exchange_fields, name))
        _sync(dest)
        _alltoallv!(t, t.empty, t.no_counts, t.no_counts, dest, t.counts, t.displs)
    else
        staging = remapping.local_scratch
        staging .= getproperty(csf, name)
        _sync(parent(staging))
        _alltoallv!(t, parent(staging), t.counts, t.displs, t.empty, t.no_counts, t.no_counts)
    end
    return nothing
end
transfer_to_ocean_group!(remapping, csf, names::Tuple) =
    foreach(name -> transfer_to_ocean_group!(remapping, csf, name), names)

"""
    transfer_to_atmos_group!(field, remapping, name)

Send the ocean group's `remapping.exchange_fields.name` into `field` on the
atmosphere group. The ocean group copies it into its own `field` too, so both
groups hold the same coupler state. Collective over all processes.
"""
function transfer_to_atmos_group!(field, remapping, name::Symbol)
    t = remapping.transfer
    if t.on_ocean
        source = getproperty(remapping.exchange_fields, name)
        _sync(parent(source))
        _alltoallv!(t, parent(source), t.counts, t.displs, t.empty, t.no_counts, t.no_counts)
        field === source || (field .= source)
    else
        staging = remapping.local_scratch
        _sync(parent(staging))
        _alltoallv!(t, t.empty, t.no_counts, t.no_counts, parent(staging), t.counts, t.displs)
        field .= staging
    end
    return nothing
end

"""
    construct_split_remapper(grid_oc, boundary_space, groups)

The remapping object of the component split, shaped like `construct_root_remapper`'s
so the `exchange_on_root` code paths run unchanged. On the ocean group
(`grid_oc` is the ocean group's grid) it is the ordinary remapper over the ocean
group's processes, plus the `exchange_fields` the atmospheric inputs arrive in. On
the atmosphere group (`grid_oc === nothing`) it holds only the fields the results
arrive in. Both hold a [`GroupTransfer`](@ref) (`transfer`).
"""
function construct_split_remapper(grid_oc, boundary_space, groups)
    local_scratch = CC.Fields.zeros(boundary_space)
    transfer = GroupTransfer(groups, local_scratch)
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
    remapping = if ComponentGroups.is_ocean_rank(groups)
        own = construct_remapper(grid_oc, boundary_space)
        names = exchange_field_names()
        exchange_fields = (;
            NamedTuple{names}(map(_ -> CC.Fields.zeros(boundary_space), names))...,
            own.flux_scratch...,
        )
        exchange_fields.scalar_temp .= own.wet_ocean_fraction
        (;
            own...,
            exchange_fields,
            wet_ocean_fraction,
            flux_fields,
            local_scratch,
            transfer,
            exchange_on_root = true,
        )
    else
        (;
            exchange_fields = nothing,
            wet_ocean_fraction,
            flux_fields,
            local_scratch,
            transfer,
            use_exchange_grid = true,
            exchange_on_root = true,
        )
    end
    scatter_from_root!(wet_ocean_fraction, remapping, :scalar_temp)
    return remapping
end
