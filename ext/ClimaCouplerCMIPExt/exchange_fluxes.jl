#=
# Per-polygon turbulent fluxes on the exchange grid

One `SurfaceFluxes.surface_fluxes` evaluation per exchange-grid polygon, from
atmospheric state gathered off the SE nodes and surface state read from the
owning FV cell, aggregated conservatively to both sides:

- to the FV grid with per-polygon sea-ice-concentration weighting;
- to the SE boundary space via the control-volume scatter, `weighted_dss!`,
  then division by the DSS'd coverage of the flux weight (which is also the
  surface's area fraction). Dividing only after DSS avoids averaging real
  coastal fluxes with no-data zeros from dry neighbor elements.

Momentum is handled in the global UV (east/north) basis — whose components
are DSS-safe scalars — and converted to the local CT1/CT2 components expected
in `csf.F_turb_ρτxz/yz` only at the very end. All per-step operations run on
the compute device.
=#

import StaticArrays
import NVTX
import ClimaComms

"""
    ExchangeFluxState{FT, VF}

Device-resident per-polygon scratch for the exchange-grid flux computation of
one surface model (one instance for the ocean, one for sea ice): the gathered
atmospheric and surface state (momentum in the UV basis; downwelling
radiation `SW_d`/`LW_d` and precipitation `P_liq`/`P_snow`; `T_sfc` in [K]),
the flux outputs (`F_*`), the screen-level air temperature `T_2m` [K] and
vapor specific humidity `q_2m` [kg/kg], running time accumulators for the slow-surface path
(`acc_*`, with `n_acc` counting contributions), and two generic scratch
vectors.
"""
struct ExchangeFluxState{FT, VF <: AbstractVector{FT}}
    T_atmos::VF
    q_tot::VF
    q_liq::VF
    q_ice::VF
    ρ_atmos::VF
    u_atmos::VF
    v_atmos::VF
    height_int::VF
    height_sfc::VF
    SW_d::VF
    LW_d::VF
    P_liq::VF
    P_snow::VF
    T_sfc::VF
    sic::VF
    F_sh::VF
    F_lh::VF
    F_moisture::VF
    F_τu::VF
    F_τv::VF
    T_2m::VF
    q_2m::VF
    acc_F_sh::VF
    acc_F_lh::VF
    acc_F_moisture::VF
    acc_F_τu::VF
    acc_F_τv::VF
    scratch1::VF
    scratch2::VF
    n_acc::Base.RefValue{Int}
end

Adapt.@adapt_structure ExchangeFluxState

# CPU-resident, zero-initialized flux state. Every field is a per-polygon
# vector except the trailing `n_acc` counter, so allocate one vector per field
# and cap it with the counter.
function _cpu_exchange_flux_state(FT, n_poly::Int)
    n_vec = fieldcount(ExchangeFluxState) - 1
    return ExchangeFluxState{FT, Vector{FT}}(
        ntuple(_ -> zeros(FT, n_poly), n_vec)...,
        Ref(0),
    )
end

ExchangeFluxState{FT}(arch, n_poly::Int) where {FT} =
    on_device(arch, _cpu_exchange_flux_state(FT, n_poly))

"""
    IceExchangeState{FT, VF}

Per-polygon scratch for the sea-ice exchange-grid flux computation: the
common [`ExchangeFluxState`](@ref) plus the ice-specific inputs of the
skin-temperature flux balance (`R` — conductive resistance, `T_i` — ice
internal/interface temperature [K]; the downwelling radiation comes from
`fluxes`) and the diagnosed surface temperature output `T_sfc_new` [K].
"""
struct IceExchangeState{FT, VF <: AbstractVector{FT}}
    fluxes::ExchangeFluxState{FT, VF}
    R::VF
    T_i::VF
    T_sfc_new::VF
end

Adapt.@adapt_structure IceExchangeState

function IceExchangeState{FT}(arch, n_poly::Int) where {FT}
    n_vec = fieldcount(IceExchangeState) - 1 # ice-specific vectors (all but `fluxes`)
    state = IceExchangeState(
        _cpu_exchange_flux_state(FT, n_poly),
        ntuple(_ -> zeros(FT, n_poly), n_vec)...,
    )
    return on_device(arch, state)
end

"""
    average_and_reset_exchange_accumulators!(fs::ExchangeFluxState) -> Bool

Write the time-averaged accumulated fluxes into the flux-state outputs
(`F_*`), zero the accumulators and the contribution counter. Returns `false`
without touching anything when no contributions have been accumulated.
"""
function average_and_reset_exchange_accumulators!(fs::ExchangeFluxState)
    n = fs.n_acc[]
    iszero(n) && return false
    @. fs.F_sh = fs.acc_F_sh / n
    @. fs.F_lh = fs.acc_F_lh / n
    @. fs.F_moisture = fs.acc_F_moisture / n
    @. fs.F_τu = fs.acc_F_τu / n
    @. fs.F_τv = fs.acc_F_τv / n
    fill!(fs.acc_F_sh, 0)
    fill!(fs.acc_F_lh, 0)
    fill!(fs.acc_F_moisture, 0)
    fill!(fs.acc_F_τu, 0)
    fill!(fs.acc_F_τv, 0)
    fs.n_acc[] = 0
    return true
end

"""
    gather_atmos_state_to_polys!(fs::ExchangeFluxState, eg::ExchangeGrid, csf,
                                 temp_uv_vec, uv_basis)

Gather the atmospheric near-surface state from the coupler fields (SE nodal)
onto the exchange-grid polygons. `csf.u_int`/`csf.v_int` are converted from
the local CT1/CT2 basis to the global UV basis before gathering, so
per-polygon winds and stresses are basis-consistent across the nodes a
polygon touches. `uv_basis` is the output of [`uv_basis_coefficients`](@ref).
"""
NVTX.@annotate function gather_atmos_state_to_polys!(
    fs::ExchangeFluxState,
    eg::ExchangeGrid,
    csf,
    temp_uv_vec,
    uv_basis,
)
    contravariant_to_cartesian!(temp_uv_vec, csf.u_int, csf.v_int, uv_basis)
    u_uv = temp_uv_vec.components.data.:1
    v_uv = temp_uv_vec.components.data.:2
    gather_nodes_to_polys!(
        (
            fs.u_atmos,
            fs.v_atmos,
            fs.T_atmos,
            fs.q_tot,
            fs.q_liq,
            fs.q_ice,
            fs.ρ_atmos,
            fs.height_int,
            fs.height_sfc,
        ),
        eg,
        (
            se_nodal_vec(u_uv),
            se_nodal_vec(v_uv),
            se_nodal_vec(csf.T_atmos),
            se_nodal_vec(csf.q_tot_atmos),
            se_nodal_vec(csf.q_liq_atmos),
            se_nodal_vec(csf.q_ice_atmos),
            se_nodal_vec(csf.ρ_atmos),
            se_nodal_vec(csf.height_int),
            se_nodal_vec(csf.height_sfc),
        ),
    )
    return nothing
end

# SurfaceFluxes evaluation for one polygon. Mirrors the nodal computation in
# `FluxCalculator.compute_surface_fluxes!` (surface density and saturation
# humidity from the atmospheric state, zero surface velocity, zero
# displacement height), but with scalar inputs so it can run inside a kernel.
@inline function _polygon_surface_fluxes(
    surface_fluxes_params,
    thermo_params,
    config,
    T_atmos,
    q_tot,
    q_liq,
    q_ice,
    ρ_atmos,
    u_atmos,
    v_atmos,
    height_int,
    height_sfc,
    T_sfc,
)
    FT = typeof(T_atmos)
    ρ_sfc = SF.surface_density(
        surface_fluxes_params,
        T_atmos,
        ρ_atmos,
        T_sfc,
        height_int - height_sfc,
        q_tot,
        FT(0), # q_liq
        FT(0), # q_ice
    )
    q_sfc = TD.q_vap_saturation_seawater(thermo_params, T_sfc, ρ_sfc)
    uv_int = StaticArrays.SVector(u_atmos, v_atmos)
    return FluxCalculator.get_surface_fluxes(
        surface_fluxes_params,
        uv_int,
        T_atmos,
        q_tot,
        q_liq,
        q_ice,
        ρ_atmos,
        height_int,
        zero(uv_int), # u_sfc
        T_sfc,
        q_sfc,
        height_sfc,
        FT(0), # d
        config,
    )
end

# The flux-state vectors as a NamedTuple, for passing to GPU kernels (the
# struct itself holds a host `RefValue` and cannot be a kernel argument).
@inline _kernel_state(fs::ExchangeFluxState) = (;
    fs.T_atmos,
    fs.q_tot,
    fs.q_liq,
    fs.q_ice,
    fs.ρ_atmos,
    fs.u_atmos,
    fs.v_atmos,
    fs.height_int,
    fs.height_sfc,
    fs.T_sfc,
    fs.sic,
    fs.F_sh,
    fs.F_lh,
    fs.F_moisture,
    fs.F_τu,
    fs.F_τv,
    fs.T_2m,
    fs.q_2m,
    fs.acc_F_sh,
    fs.acc_F_lh,
    fs.acc_F_moisture,
    fs.acc_F_τu,
    fs.acc_F_τv,
)

@inline function _store_ocean_polygon_fluxes!(fs, k, out)
    @inbounds begin
        fs.F_sh[k] = out.F_sh
        fs.F_lh[k] = out.F_lh
        fs.F_moisture[k] = out.F_turb_moisture
        fs.F_τu[k] = out.F_turb_ρτxz
        fs.F_τv[k] = out.F_turb_ρτyz
        fs.T_2m[k] = out.T_2m
        fs.q_2m[k] = out.q_2m
        fs.acc_F_sh[k] += out.F_sh
        fs.acc_F_lh[k] += out.F_lh
        fs.acc_F_moisture[k] += out.F_turb_moisture
        fs.acc_F_τu[k] += out.F_turb_ρτxz
        fs.acc_F_τv[k] += out.F_turb_ρτyz
    end
    return nothing
end

@kernel function _ocean_polygon_fluxes_kernel!(
    fs,
    surface_fluxes_params,
    thermo_params,
    config,
)
    k = @index(Global)
    @inbounds out = _polygon_surface_fluxes(
        surface_fluxes_params,
        thermo_params,
        config,
        fs.T_atmos[k],
        fs.q_tot[k],
        fs.q_liq[k],
        fs.q_ice[k],
        fs.ρ_atmos[k],
        fs.u_atmos[k],
        fs.v_atmos[k],
        fs.height_int[k],
        fs.height_sfc[k],
        fs.T_sfc[k],
    )
    _store_ocean_polygon_fluxes!(fs, k, out)
end

"""
    compute_ocean_polygon_fluxes!(fs::ExchangeFluxState, surface_fluxes_params,
                                  thermo_params, config)

Run the SurfaceFluxes evaluation for every exchange-grid polygon, storing the
flux outputs and adding them to the running time accumulators (fused), then
incrementing `fs.n_acc`.
"""
NVTX.@annotate function compute_ocean_polygon_fluxes!(
    fs::ExchangeFluxState,
    surface_fluxes_params,
    thermo_params,
    config,
)
    backend = KernelAbstractions.get_backend(fs.F_sh)
    launch_kernel!(
        _ocean_polygon_fluxes_kernel!,
        backend,
        length(fs.F_sh),
        _kernel_state(fs),
        surface_fluxes_params,
        thermo_params,
        config,
    )
    fs.n_acc[] += 1
    return nothing
end

@inline _kernel_state(is::IceExchangeState) = merge(
    _kernel_state(is.fluxes),
    (; is.R, is.T_i, is.fluxes.SW_d, is.fluxes.LW_d, is.T_sfc_new),
)

# SurfaceFluxes evaluation with skin-temperature diagnosis for one sea-ice
# polygon. Polygons without ice short-circuit to zero flux. Mirrors the nodal
# computation in the boundary-space `compute_surface_fluxes!` for
# `ClimaSeaIceSimulation`.
@inline function _polygon_ice_fluxes(
    surface_fluxes_params,
    thermo_params,
    config,
    σ,
    ϵ,
    α_albedo,
    T_melt,
    T_atmos,
    q_tot,
    q_liq,
    q_ice,
    ρ_atmos,
    u_atmos,
    v_atmos,
    height_int,
    height_sfc,
    T_sfc_guess,
    sic,
    R,
    T_i,
    SW_d,
    LW_d,
)
    FT = typeof(T_atmos)
    if sic <= 0
        z = FT(0)
        return (;
            F_turb_ρτxz = z,
            F_turb_ρτyz = z,
            F_sh = z,
            F_lh = z,
            F_turb_moisture = z,
            T_sfc_new = T_sfc_guess,
            T_2m = z,
            q_2m = z,
        )
    end
    update_T_sfc_cb = update_T_sfc(R, T_i, σ, ϵ, SW_d, LW_d, α_albedo, T_melt)
    ρ_sfc = SF.surface_density(
        surface_fluxes_params,
        T_atmos,
        ρ_atmos,
        T_sfc_guess,
        height_int - height_sfc,
        q_tot,
        FT(0),
        FT(0),
    )
    q_sfc = TD.q_vap_saturation(thermo_params, T_sfc_guess, ρ_sfc, FT(0), FT(0))
    uv_int = StaticArrays.SVector(u_atmos, v_atmos)
    return FluxCalculator.get_surface_fluxes(
        surface_fluxes_params,
        uv_int,
        T_atmos,
        q_tot,
        q_liq,
        q_ice,
        ρ_atmos,
        height_int,
        zero(uv_int),
        T_sfc_guess,
        q_sfc,
        height_sfc,
        FT(0), # d
        config,
        update_T_sfc_cb,
    )
end

@inline function _store_ice_polygon_fluxes!(vecs, k, out)
    _store_ocean_polygon_fluxes!(vecs, k, out)
    @inbounds vecs.T_sfc_new[k] = out.T_sfc_new
    return nothing
end

@inline function _ice_polygon_fluxes_at(
    vecs,
    k,
    surface_fluxes_params,
    thermo_params,
    config,
    σ,
    ϵ,
    α_albedo,
    T_melt,
)
    @inbounds out = _polygon_ice_fluxes(
        surface_fluxes_params,
        thermo_params,
        config,
        σ,
        ϵ,
        α_albedo,
        T_melt,
        vecs.T_atmos[k],
        vecs.q_tot[k],
        vecs.q_liq[k],
        vecs.q_ice[k],
        vecs.ρ_atmos[k],
        vecs.u_atmos[k],
        vecs.v_atmos[k],
        vecs.height_int[k],
        vecs.height_sfc[k],
        vecs.T_sfc[k],
        vecs.sic[k],
        vecs.R[k],
        vecs.T_i[k],
        vecs.SW_d[k],
        vecs.LW_d[k],
    )
    _store_ice_polygon_fluxes!(vecs, k, out)
    return nothing
end

@kernel function _ice_polygon_fluxes_kernel!(
    vecs,
    surface_fluxes_params,
    thermo_params,
    config,
    σ,
    ϵ,
    α_albedo,
    T_melt,
)
    k = @index(Global)
    _ice_polygon_fluxes_at(
        vecs,
        k,
        surface_fluxes_params,
        thermo_params,
        config,
        σ,
        ϵ,
        α_albedo,
        T_melt,
    )
end

"""
    compute_ice_polygon_fluxes!(is::IceExchangeState, surface_fluxes_params,
                                thermo_params, config, σ, ϵ, α_albedo, T_melt)

Run the SurfaceFluxes evaluation with skin-temperature diagnosis for every
exchange-grid polygon with ice (`sic > 0`), storing the flux outputs, the
diagnosed `T_sfc_new`, and adding the fluxes to the running accumulators,
then incrementing `is.fluxes.n_acc`.
"""
NVTX.@annotate function compute_ice_polygon_fluxes!(
    is::IceExchangeState,
    surface_fluxes_params,
    thermo_params,
    config,
    σ,
    ϵ,
    α_albedo,
    T_melt,
)
    backend = KernelAbstractions.get_backend(is.fluxes.F_sh)
    launch_kernel!(
        _ice_polygon_fluxes_kernel!,
        backend,
        length(is.fluxes.F_sh),
        _kernel_state(is),
        surface_fluxes_params,
        thermo_params,
        config,
        σ,
        ϵ,
        α_albedo,
        T_melt,
    )
    is.fluxes.n_acc[] += 1
    return nothing
end

"""
    cartesian_to_contravariant!(ρτxz, ρτyz, uv_field, uv_basis)
    cartesian_to_contravariant!(ρτxz, ρτyz, uv_field)

Convert a `UVVector` field into the local CT1/CT2 unit-basis components
expected by the coupler flux fields (`csf.F_turb_ρτxz/yz`). Exact inverse of
`contravariant_to_cartesian!`. The 4-argument form applies precomputed
[`uv_basis_coefficients`](@ref); the 3-argument form builds them on the fly.
"""
cartesian_to_contravariant!(ρτxz, ρτyz, uv_field) =
    cartesian_to_contravariant!(ρτxz, ρτyz, uv_field, uv_basis_coefficients(axes(ρτxz)))

function cartesian_to_contravariant!(ρτxz, ρτyz, uv_field, uv_basis)
    a = parent(ρτxz)
    b = parent(ρτyz)
    u = parent(uv_field.components.data.:1)
    v = parent(uv_field.components.data.:2)
    p11 = parent(uv_basis.u_to_ct1)
    p12 = parent(uv_basis.v_to_ct1)
    p21 = parent(uv_basis.u_to_ct2)
    p22 = parent(uv_basis.v_to_ct2)
    @. a = p11 * u + p12 * v
    @. b = p21 * u + p22 * v
    return nothing
end

"""
    gather_downward_fluxes!(poly_values::NamedTuple, remapping, csf)

Gather the fluxes the atmosphere hands down (radiation, precipitation) onto the
polygons: for each name in `poly_values`, `csf.<name>` goes into `poly_values.<name>`.

Start with a weighted DSS of a copy of each field (in `remapping.downward_flux_scratch`,
under the same name), so that the element copies of each shared node agree without
changing `Σ_n (WJ)_n g_n`. Then apply the transpose gather with `tweight` to all fields
in one kernel launch. The polygons then receive exactly the atmosphere's share
`Σ_n (WJ)_n α_n g_n` for any area fraction `α` built from the scatter and DSS'd (as the
surface fractions are).
"""
function gather_downward_fluxes!(
    poly_values::NamedTuple{names},
    remapping,
    csf,
) where {names}
    nodals = values(NamedTuple{names}(remapping.downward_flux_scratch))
    copy_fields!(nodals, map(name -> getproperty(csf, name), names))
    dss_fields!(
        nodals,
        downward_dss_buffer(get(remapping, :downward_dss_buffers, nothing), Val(names)),
        remapping.flux_dss_buffer,
    )
    eg = remapping.exchange_grid
    gather_nodes_to_polys!(values(poly_values), eg, map(se_nodal_vec, nodals), eg.tweight)
    return poly_values
end

# The `MultiDSSBuffer` built for a set of downward fluxes, in the order of
# `downward_flux_scratch`, or `nothing` for a set without one (DSS'd field by field).
downward_dss_buffer(buffers, ::Val) = nothing
downward_dss_buffer(
    buffers::NamedTuple,
    ::Val{(:SW_d, :SW_d_diffuse, :LW_d, :P_liq, :P_snow)},
) = buffers.all
downward_dss_buffer(buffers::NamedTuple, ::Val{(:SW_d, :LW_d)}) = buffers.radiation

"""
    dss_fields!(fields::Tuple, multi_buffer, buffer)

Weighted DSS of every field in `fields`. With a `MultiDSSBuffer` built for these
fields, all of them share one exchange (one device synchronization and one message
per neighboring process); otherwise each field is DSS'd on its own with `buffer`.
Does nothing when `buffer` is `nothing` (a space that needs no DSS).
"""
function dss_fields!(fields::Tuple, multi_buffer, buffer)
    isnothing(buffer) && return nothing
    if isnothing(multi_buffer)
        foreach(field -> Utilities.apply_dss!(field, buffer), fields)
    else
        CC.Spaces.weighted_dss!(fields => multi_buffer)
    end
    return nothing
end

"""
    copy_fields!(dsts::Tuple, srcs::Tuple)

`dsts[i] .= srcs[i]` for all `i`, in one kernel launch. All fields must have the
same layout (the coupler boundary space).
"""
function copy_fields!(dsts::Tuple, srcs::Tuple)
    CC.DataLayouts.foreach_point(
        map(CC.Fields.field_values, dsts),
        map(CC.Fields.field_values, srcs);
        shmem = Val(:none),
    ) do dst_pts, src_pts
        map((dst, src) -> (dst[] = src[]; nothing), dst_pts, src_pts)
    end
    return nothing
end

"""
    normalize_by_coverage!(dsts::Tuple, cov)

`dst .= ifelse.(cov .> 0, dst ./ cov, 0)` for every field in `dsts`, in one kernel
launch.
"""
function normalize_by_coverage!(dsts::Tuple, cov)
    z = zero(CC.Spaces.undertype(axes(cov)))
    CC.DataLayouts.foreach_point(
        map(CC.Fields.field_values, dsts),
        CC.Fields.field_values(cov);
        shmem = Val(:none),
    ) do dst_pts, cov_pt
        c = cov_pt[]
        map(dst -> (dst[] = ifelse(c > 0, dst[] / c, z); nothing), dst_pts)
    end
    return nothing
end

"""
    flux_weight_coverage!(field, eg::ExchangeGrid, weight, buffer)

Nodal coverage of the per-polygon flux weight `weight ∈ [0, 1]` on the SE
boundary space: the control-volume scatter of `weight` followed by
`weighted_dss!`. With `weight = sic` this is the sea-ice area fraction, with
`1 - sic` the open-ocean one.
"""
function flux_weight_coverage!(field, eg::ExchangeGrid, weight, buffer)
    scatter_polys_to_nodes!(se_nodal_vec(field), eg, weight)
    Utilities.apply_dss!(field, buffer)
    return field
end

# DSS a coverage-weighted scatter and divide by the coverage
function _dss_and_normalize!(field, cov, buffer, z)
    Utilities.apply_dss!(field, buffer)
    @. field = ifelse(cov > 0, field / cov, z)
    return nothing
end

"""
    scatter_poly_fluxes_to_boundary!(remapping, eg::ExchangeGrid,
                                     fs::ExchangeFluxState, weight)

Aggregate per-polygon fluxes and screen-level values onto the SE boundary space
as a `weight`-weighted average, filling the `remapping.flux_scratch` fields for
`FluxCalculator.update_flux_fields!`. `weight` selects the sub-surface the
fluxes apply to — `1 - sic` for open ocean, `sic` for sea ice — so the nodal
result is a per-unit-*weighted*-area value.
"""
NVTX.@annotate function scatter_poly_fluxes_to_boundary!(
    remapping,
    eg::ExchangeGrid,
    fs::ExchangeFluxState,
    weight,
)
    fx = remapping.flux_scratch
    cov = remapping.weight_cov_scratch
    scatter_polys_to_nodes!(se_nodal_vec(cov), eg, weight)

    dsts = scattered_flux_fields(fx)
    srcs = (fs.F_sh, fs.F_lh, fs.F_moisture, fs.F_τu, fs.F_τv, fs.T_2m, fs.q_2m)
    scatter_polys_to_nodes!(map(se_nodal_vec, dsts), eg, srcs, weight)
    # The coverage and the seven fields are DSS'd with one exchange, then each
    # field is divided by the DSS'd coverage.
    dss_fields!(
        (cov, dsts...),
        get(remapping, :scattered_flux_dss_buffer, nothing),
        remapping.flux_dss_buffer,
    )
    normalize_by_coverage!(dsts, cov)

    parent(remapping.temp_uv_vec.components.data.:1) .= parent(fx.F_turb_ρτxz)
    parent(remapping.temp_uv_vec.components.data.:2) .= parent(fx.F_turb_ρτyz)
    cartesian_to_contravariant!(
        fx.F_turb_ρτxz,
        fx.F_turb_ρτyz,
        remapping.temp_uv_vec,
        remapping.uv_basis,
    )
    return nothing
end

"""
    emission_temperature!(field, remapping, T⁴, weight)

Temperature on the SE boundary space whose fourth power is the `weight`-weighted
control-volume average of the per-polygon `T⁴`,
`(Σ_k sweight[n,k] w_k T⁴_k / Σ_k sweight[n,k] w_k)^(1/4)` after DSS, and 0 where
`weight` covers nothing. When the surface's area fraction is the DSS'd coverage of
`weight`, it times `ϵσT⁴` integrates to `Σ_k b_area_k w_k ϵσT⁴_k`. Overwrites `T⁴`.
"""
function emission_temperature!(field, remapping, T⁴, weight)
    eg = remapping.exchange_grid
    cov = remapping.weight_cov_scratch
    FT = CC.Spaces.undertype(axes(field))
    scatter_polys_to_nodes!(se_nodal_vec(cov), eg, weight)
    @. T⁴ = weight * T⁴
    scatter_polys_to_nodes!(se_nodal_vec(field), eg, T⁴)
    # The coverage and the field share one exchange.
    dss_fields!(
        (cov, field),
        get(remapping, :coverage_pair_dss_buffer, nothing),
        remapping.flux_dss_buffer,
    )
    @. field = ifelse(cov > 0, sqrt(sqrt(field / cov)), zero(FT))
    return field
end

# The fields `scatter_poly_fluxes_to_boundary!` fills, in the order of the
# sources it scatters and of `scattered_flux_dss_buffer` after the coverage.
scattered_flux_fields(fx) =
    (fx.F_sh, fx.F_lh, fx.F_turb_moisture, fx.F_turb_ρτxz, fx.F_turb_ρτyz, fx.T_2m, fx.q_2m)
