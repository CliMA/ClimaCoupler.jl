#=
# Exchange on the root rank

With `exchange_on_root`, the ocean, sea ice and exchange grid live on the root
rank, on a single-process replica of the boundary space. Each rank stores a
contiguous, rank-ordered block of elements, so a field gathered in rank order is
in the replica's element order.
=#

import MPI

# The coupler fields the exchange reads and one scratch field
exchange_field_names() = (
    :T_atmos,
    :q_tot_atmos,
    :q_liq_atmos,
    :q_ice_atmos,
    :ρ_atmos,
    :u_int,
    :v_int,
    :height_int,
    :height_sfc,
    :SW_d,
    :SW_d_diffuse,
    :LW_d,
    :P_liq,
    :P_snow,
    :F_runoff,
    :scalar_temp,
)

"""
    gather_to_root!(remapping, csf, name::Symbol)
    gather_to_root!(remapping, csf, names::Tuple)

Gather the coupler field `csf.name` into `remapping.exchange_fields.name` on the
root rank.
"""
function gather_to_root!(remapping, csf, name::Symbol)
    # With the component split, the "root" is the ocean group (see component_split.jl)
    hasproperty(remapping, :transfer) && return transfer_to_ocean_group!(remapping, csf, name)
    staging = remapping.local_scratch
    staging .= getproperty(csf, name)
    context = ClimaComms.context(axes(staging))
    recvbuf = if ClimaComms.iamroot(context)
        exchange_field = getproperty(remapping.exchange_fields, name)
        MPI.VBuffer(parent(exchange_field), remapping.rank_counts)
    else
        nothing
    end
    KernelAbstractions.synchronize(KernelAbstractions.get_backend(parent(staging)))
    MPI.Gatherv!(parent(staging), recvbuf, context.mpicomm; root = 0)
    return nothing
end
gather_to_root!(remapping, csf, names::Tuple) =
    foreach(name -> gather_to_root!(remapping, csf, name), names)

"""
    scatter_from_root!(field, remapping, name::Symbol)

Scatter `remapping.exchange_fields.name` from the root rank into the
boundary-space `field`.
"""
function scatter_from_root!(field, remapping, name::Symbol)
    hasproperty(remapping, :transfer) &&
        return transfer_to_atmos_group!(field, remapping, name)
    staging = remapping.local_scratch
    context = ClimaComms.context(axes(staging))
    sendbuf = if ClimaComms.iamroot(context)
        exchange_field = getproperty(remapping.exchange_fields, name)
        MPI.VBuffer(parent(exchange_field), remapping.rank_counts)
    else
        nothing
    end
    KernelAbstractions.synchronize(KernelAbstractions.get_backend(parent(staging)))
    MPI.Scatterv!(sendbuf, parent(staging), context.mpicomm; root = 0)
    field .= staging
    return nothing
end
