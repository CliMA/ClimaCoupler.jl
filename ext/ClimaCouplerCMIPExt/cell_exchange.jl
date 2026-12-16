#=
# Cell exchange

A polygon's ocean cell may be stored on another process. Gathers pull the cells
this process's polygons use; scatters push partial sums back to each cell's
owner, which adds them in process order. On one process nothing is exchanged.
=#

"""
    CellExchange

Buffers and `ClimaComms` graph contexts for exchanging ocean-cell values between
processes. Cells are indexed by *slot*: `1:n_local` are the stored cells, the
rest are cells read from other processes, grouped by process.

- `pull` (`pull_cells!`): send `sent` (stored cells others need, at
  `send_slots`), receive into `remote`.
- `push` (`push_partials!`): send `remote_partial` (partial sums for other
  processes' cells), receive into `returned`, located per stored cell by the
  CSR `returned_ptr`, `returned_pos`.
- `plan`: peer processes and message lengths.

The buffers hold up to `length(pull)` fields per cell, field index fastest, so the
`N` fields sent to one process are contiguous; `pull[N]` and `push[N]` exchange
`N` fields in one message per process.
"""
struct CellExchange{C, P, VI, VF, G}
    context::C
    plan::P
    n_local::Int
    send_slots::VI
    returned_ptr::VI
    returned_pos::VI
    sent::VF
    remote::VF
    remote_partial::VF
    returned::VF
    pull::G
    push::G
end

function CellExchange(
    context,
    plan,
    n_local,
    max_fields,
    send_slots,
    returned_ptr,
    returned_pos,
    sent,
    remote,
    remote_partial,
    returned,
)
    (; send_pids, send_lengths, recv_pids, recv_lengths) = plan
    pull = ntuple(
        n -> ClimaComms.graph_context(
            context,
            sent,
            n .* send_lengths,
            send_pids,
            remote,
            n .* recv_lengths,
            recv_pids,
        ),
        max_fields,
    )
    push = ntuple(
        n -> ClimaComms.graph_context(
            context,
            remote_partial,
            n .* recv_lengths,
            recv_pids,
            returned,
            n .* send_lengths,
            send_pids,
        ),
        max_fields,
    )
    return CellExchange(
        context,
        plan,
        n_local,
        send_slots,
        returned_ptr,
        returned_pos,
        sent,
        remote,
        remote_partial,
        returned,
        pull,
        push,
    )
end

"""
    CellExchange(FT, context, plan, n_local, max_fields)

A zeroed `CellExchange` on the CPU with `FT` buffers for up to `max_fields` fields
per exchange, for the `plan` of [`plan_cell_exchange`](@ref).
"""
function CellExchange(::Type{FT}, context, plan, n_local, max_fields) where {FT}
    send_slots = Int32.(plan.send_slots)
    returned_ptr, returned_pos = _build_csr(plan.send_slots, n_local)
    n_send, n_recv = length(send_slots), sum(plan.recv_lengths; init = 0)
    return CellExchange(
        context,
        plan,
        n_local,
        max_fields,
        send_slots,
        returned_ptr,
        returned_pos,
        zeros(FT, max_fields * n_send),
        zeros(FT, max_fields * n_recv),
        zeros(FT, max_fields * n_recv),
        zeros(FT, max_fields * n_send),
    )
end

# The graph contexts are bound to the buffers, so they are rebuilt on the new ones.
Adapt.adapt_structure(to, cx::CellExchange) = CellExchange(
    cx.context,
    cx.plan,
    cx.n_local,
    length(cx.pull),
    Adapt.adapt(to, cx.send_slots),
    Adapt.adapt(to, cx.returned_ptr),
    Adapt.adapt(to, cx.returned_pos),
    Adapt.adapt(to, cx.sent),
    Adapt.adapt(to, cx.remote),
    Adapt.adapt(to, cx.remote_partial),
    Adapt.adapt(to, cx.returned),
)

"""
    plan_cell_exchange(context, grid_oc, n_cells, used_cells) -> (slot, owned, plan)

The slot of each of the `n_cells` global ocean cells (numbered `i` fastest) that
this process stores or whose number is in `used_cells`, the global numbers of the
cells it stores, in slot order, and the processes and message lengths of the
exchange. Collective over `context`.
"""
function plan_cell_exchange(context, grid_oc, n_cells, used_cells)
    pid, nprocs = ClimaComms.mypid(context), ClimaComms.nprocs(context)
    owned, owner = CR.local_indices(grid_oc, n_cells, pid)
    needed = [Int[] for _ in 1:nprocs]
    for c in sort!(unique(used_cells))
        push!(needed[owner(c)], c)
    end
    incoming = get_ConservativeRegriddingCCExt().incoming_requests(context, needed)
    plan = CR.exchange_plan(needed, incoming, owned, pid)

    slot = Dict(c => s for (s, c) in enumerate(owned))
    s = length(owned)
    for p in plan.recv_pids, c in needed[p]
        slot[c] = s += 1
    end
    return slot, owned, plan
end

# dst[N (i-1) + j] = srcs[j][slots[i]]: field j of the i-th sent cell
@kernel function _copy_slots_kernel!(dst, srcs::NTuple{N, Any}, slots) where {N}
    i = @index(Global)
    @inbounds begin
        c = slots[i]
        foreach((src, j) -> (dst[N * (i - 1) + j] = src[c]), srcs, ntuple(identity, Val(N)))
    end
end

"""
    pull_cells!(cx::CellExchange, cell_values::Tuple)

Receive into `cx.remote` the values of the cells this process uses from the
others, sending them the values in `cell_values` of the cells they use. Each
element of `cell_values` is one field; the received field `j` of remote cell `r`
is `cx.remote[N (r-1) + j]` for `N` fields.
"""
function pull_cells!(cx::CellExchange, cell_values::NTuple{N, Any}) where {N}
    N <= length(cx.pull) ||
        error("A CellExchange moves at most $(length(cx.pull)) fields at once, not $N.")
    isempty(cx.sent) && isempty(cx.remote) && return cx.remote
    backend = KernelAbstractions.get_backend(cx.sent)
    isempty(cx.sent) || launch_kernel!(
        _copy_slots_kernel!,
        backend,
        length(cx.send_slots),
        cx.sent,
        cell_values,
        cx.send_slots,
    )
    KernelAbstractions.synchronize(backend)
    ClimaComms.start(cx.pull[N])
    ClimaComms.finish(cx.pull[N])
    return cx.remote
end

"""
    push_partials!(cx::CellExchange, n_fields)

Send the `n_fields` fields of `cx.remote_partial` to the processes storing those
cells and receive the partial sums of the stored cells into `cx.returned`, laid
out as in [`pull_cells!`](@ref).
"""
function push_partials!(cx::CellExchange, n_fields)
    isempty(cx.remote_partial) && isempty(cx.returned) && return cx.returned
    KernelAbstractions.synchronize(KernelAbstractions.get_backend(cx.remote_partial))
    ClimaComms.start(cx.push[n_fields])
    ClimaComms.finish(cx.push[n_fields])
    return cx.returned
end
