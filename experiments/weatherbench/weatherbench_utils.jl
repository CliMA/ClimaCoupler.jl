# Code shared by compute_scores.jl (stage 1) and plot_report.jl (stage 2): reading model
# output and verification data, log-pressure vertical interpolation, horizontal regridding to
# the 1° verification grid, masking, area-weighted scores, the cache and provenance.

import ClimaAnalysis
import NCDatasets
import JLD2
import Dates
import TOML
import Statistics: mean, cor

const DAY = 86400.0
const NLEADS = 10              # forecast days
const STATE_VARS = ["zg", "ta", "husv", "ua", "va"]
const SCORE_LEVELS = [850, 500, 250]   # hPa

# Surface/TOA daily-mean variables compared against ERA5 (obs name => model short_name).
# `prc` (ERA5 convective precipitation) is compared with the model updraft precipitation
# `prup`.
const FLUX_VARS = [
    "pr",
    "prc",
    "hfls",
    "hfss",
    "tauu",
    "tauv",
    "rsdt",
    "rsut",
    "rlut",
    "rsds",
    "rlds",
    "rsus",
    "rlus",
    "clt",
    "lwp",
    "iwp",
    "prw",
    "ts",
    "cape",
]
model_name(v) = v == "prc" ? "prup" : v

# ClimaAtmos `tauu`/`tauv` are the surface turbulent flux of horizontal momentum
# (ρ⟨w'u'⟩, from `sfc_conditions.ρ_flux_uₕ`), which is negative under westerlies, while ERA5
# metss/mntss are the stress exerted on the surface (positive eastward under westerlies).
# The model is multiplied by this sign before comparing; the pattern correlation for both
# signs is logged to check it.
const MODEL_TAU_SIGN = -1.0

# Display units: (scale applied to both model and obs after conversion, unit string)
const DISPLAY = Dict(
    "zg" => (1.0, "m"),
    "ta" => (1.0, "K"),
    "husv" => (1e3, "g/kg"),
    "ua" => (1.0, "m/s"),
    "va" => (1.0, "m/s"),
    "pr" => (1.0, "mm/day"),
    "prc" => (1.0, "mm/day"),
    "hfls" => (1.0, "W/m2"),
    "hfss" => (1.0, "W/m2"),
    "tauu" => (1.0, "Pa"),
    "tauv" => (1.0, "Pa"),
    "rsdt" => (1.0, "W/m2"),
    "rsut" => (1.0, "W/m2"),
    "rlut" => (1.0, "W/m2"),
    "rsds" => (1.0, "W/m2"),
    "rlds" => (1.0, "W/m2"),
    "rsus" => (1.0, "W/m2"),
    "rlus" => (1.0, "W/m2"),
    "clt" => (1.0, "%"),
    "lwp" => (1.0, "kg/m2"),
    "iwp" => (1.0, "kg/m2"),
    "prw" => (1.0, "kg/m2"),
    "ts" => (1.0, "K"),
    "cape" => (1.0, "J/kg"),
)
dscale(v) = DISPLAY[v][1]
dunits(v) = DISPLAY[v][2]

logmsg(msg) = (println("[weatherbench] ", msg); flush(stdout))

########################################################################################
# Verification data (ERA5 / GPCP / WB2), see ClimaArtifacts era5_weatherbench_20200101_1deg
########################################################################################

"""
    read_ordered(ds, name, order)

Read variable `name` from an open NCDataset as a Float32 array with dimensions permuted to
`order` (a vector of dimension names). Fill values are returned as NaN.
"""
function read_ordered(ds, name, order)
    v = ds[name]
    dn = collect(NCDatasets.dimnames(v))
    raw = v[ntuple(_ -> Colon(), ndims(v))...]
    a = Float32.(replace(raw, missing => NaN32))
    perm = [findfirst(==(d), dn) for d in order]
    any(isnothing, perm) && error("$name has dims $dn, expected $order")
    return permutedims(a, perm)
end

hours_since(ts, start) = [Dates.value(t - start) / 3.6e6 for t in ts]

struct Obs
    lon::Vector{Float64}
    lat::Vector{Float64}
    plev::Vector{Float64}                 # hPa
    pl::Dict{String, Array{Float32, 4}}   # (lon, lat, plev, lead 0..10) -> index lead + 1
    ps::Array{Float32, 3}                 # (lon, lat, lead 0..10), Pa
    sfc::Dict{String, Array{Float32, 3}}  # (lon, lat, day 1..10), model conventions
    gpcp::Array{Float32, 3}               # (lon, lat, day 1..10), mm/day
    imerg::Union{Nothing, Array{Float32, 3}}  # as gpcp, NaN poleward of IMERG_MAXLAT; nothing if absent
    wb2::Vector{NamedTuple}               # rows of wb2_reference_rmse.csv
    sources::Dict{String, String}
end

function read_obs(obs_dir, start::Dates.DateTime)
    plfile = joinpath(obs_dir, "era5_pl_00z_1deg.nc")
    sfcfile = joinpath(obs_dir, "era5_sfc_daily_1deg.nc")
    gpcpfile = joinpath(obs_dir, "gpcp_daily_1deg.nc")
    imergfile = joinpath(obs_dir, "imerg_daily_1deg.nc")
    wb2file = joinpath(obs_dir, "wb2_reference_rmse.csv")
    sources = Dict{String, String}()
    pl = Dict{String, Array{Float32, 4}}()
    local lon, lat, plev, ps
    NCDatasets.NCDataset(plfile) do ds
        lon = Float64.(ds["lon"][:])
        lat = Float64.(ds["lat"][:])
        plev = Float64.(ds["pressure_level"][:])
        h = hours_since(ds["time"][:], start)
        h == 24.0 .* (0:NLEADS) || error("unexpected times in $plfile: $h")
        for v in STATE_VARS
            haskey(ds, v) || continue
            pl[v] = read_ordered(ds, v, ["lon", "lat", "pressure_level", "time"])
        end
        ps = read_ordered(ds, "ps", ["lon", "lat", "time"])
        sources["era5_pl"] = get(ds.attrib, "source", plfile)
    end
    issorted(lat) || error("expected ascending latitude in $plfile")
    sfc = Dict{String, Array{Float32, 3}}()
    NCDatasets.NCDataset(sfcfile) do ds
        h = hours_since(ds["time"][:], start)
        h == 24.0 .* (0:(NLEADS - 1)) || error("unexpected times in $sfcfile: $h")
        Float64.(ds["lon"][:]) ≈ lon || error("grid mismatch in $sfcfile")
        for v in FLUX_VARS
            haskey(ds, v) || continue
            sfc[v] = read_ordered(ds, v, ["lon", "lat", "time"])
        end
        sources["era5_sfc"] = get(ds.attrib, "source", sfcfile)
    end
    gpcp = NCDatasets.NCDataset(gpcpfile) do ds
        h = hours_since(ds["time"][:], start)
        h == 24.0 .* (0:(NLEADS - 1)) || error("unexpected times in $gpcpfile: $h")
        sources["gpcp"] = get(ds.attrib, "source", gpcpfile)
        read_ordered(ds, "pr", ["lon", "lat", "time"])
    end
    imerg = if isfile(imergfile)
        NCDatasets.NCDataset(imergfile) do ds
            h = hours_since(ds["time"][:], start)
            h == 24.0 .* (0:(NLEADS - 1)) || error("unexpected times in $imergfile: $h")
            Float64.(ds["lon"][:]) ≈ lon && Float64.(ds["lat"][:]) ≈ lat ||
                error("grid mismatch in $imergfile")
            sources["imerg"] = get(ds.attrib, "source", imergfile)
            a = read_ordered(ds, "pr", ["lon", "lat", "time"])
            # IMERG over snow/ice (poleward of ~60°) is unreliable: score it on 60S-60N only.
            a[:, abs.(lat) .> IMERG_MAXLAT, :] .= NaN32
            a
        end
    else
        logmsg("no IMERG file at $imergfile; IMERG precipitation reference skipped")
        nothing
    end
    wb2 = isfile(wb2file) ? read_wb2_csv(wb2file) : NamedTuple[]
    isempty(wb2) && logmsg("no WB2 reference CSV at $wb2file")
    return Obs(lon, lat, plev, pl, ps, sfc, gpcp, imerg, wb2, sources)
end

"""Latitude band (|lat| <= IMERG_MAXLAT) over which IMERG is used as a precipitation truth."""
const IMERG_MAXLAT = 60.0
const IMERG_LABEL = "IMERG (60S–60N)"

"""Precipitation truths: (name, (lon, lat, day) array in mm/day)."""
function pr_truths(obs::Obs)
    t = Tuple{String, Array{Float32, 3}}[("ERA5", obs.sfc["pr"]), ("GPCP", obs.gpcp)]
    isnothing(obs.imerg) || push!(t, ("IMERG", obs.imerg))
    return t
end

function read_wb2_csv(path)
    rows = NamedTuple[]
    header = nothing
    for line in eachline(path)
        (isempty(strip(line)) || startswith(line, "#")) && continue
        f = split(line, ',')
        if isnothing(header)
            header = f
            continue
        end
        r = Dict(zip(header, f))
        push!(
            rows,
            (;
                model = String(r["model"]),
                var = String(r["var"]),
                level = isempty(r["level_hpa"]) ? 0 :
                        round(Int, parse(Float64, r["level_hpa"])),
                region = String(r["region"]),
                lead = parse(Int, r["lead_day"]),
                rmse = parse(Float64, r["rmse"]),
                # older files have no bias column
                bias = haskey(r, "bias") && !isempty(r["bias"]) ?
                       parse(Float64, r["bias"]) : NaN,
            ),
        )
    end
    return rows
end

"""WB2 reference `field` (:rmse or :bias) vs lead (NaN where absent), in display units."""
function wb2_curve(obs::Obs, model, var, level, region; field = :rmse)
    y = fill(NaN, NLEADS)
    for r in obs.wb2
        if r.model == model &&
           r.var == var &&
           r.level == level &&
           r.region == region &&
           1 <= r.lead <= NLEADS
            y[r.lead] = getfield(r, field) * dscale(var)
        end
    end
    return y
end

########################################################################################
# Model output
########################################################################################

"""
    atmos_output_dir(dir)

Accept a run directory (containing `output_active/`), an `output_active`/`output_XXXX`
directory, or a `clima_atmos` directory, and return the directory holding `clima_atmos/`.
"""
function atmos_output_dir(dir)
    dir = normpath(abspath(dir))
    for cand in (joinpath(dir, "output_active"), dir)
        isdir(joinpath(cand, "clima_atmos")) && return cand
    end
    basename(rstrip(dir, '/')) == "clima_atmos" && return dirname(rstrip(dir, '/'))
    error("no clima_atmos output found under $dir")
end

"""
    load_model_var(atmos_dir, short_name, reduction)

Load a daily (`1d`) diagnostic with ClimaAnalysis. Returns `nothing` (and logs) when the
diagnostic was not written. A fresh `SimDir` is used per call so that ClimaAnalysis does not
keep every variable cached in memory.
"""
function load_model_var(atmos_dir, short_name, reduction)
    simdir = ClimaAnalysis.SimDir(atmos_dir)
    if !(short_name in ClimaAnalysis.available_vars(simdir)) ||
       !(reduction in ClimaAnalysis.available_reductions(simdir; short_name))
        return nothing
    end
    periods = ClimaAnalysis.available_periods(simdir; short_name, reduction)
    period = findfirst(p -> p in ("1d", "1days", "86400s"), collect(periods))
    isnothing(period) && return nothing
    return ClimaAnalysis.get(
        simdir;
        short_name,
        reduction,
        period = collect(periods)[period],
    )
end

"""Data of an OutputVar permuted to (lon, lat, [z,] time), with lon, lat, time (s)."""
function var_array(var)
    names = collect(keys(var.dims))
    lonn = only(filter(n -> n in ("lon", "long", "longitude"), names))
    latn = only(filter(n -> n in ("lat", "latitude"), names))
    tn = only(filter(n -> n in ("time", "t"), names))
    rest = filter(n -> !(n in (lonn, latn, tn)), names)
    order = vcat(lonn, latn, rest, tn)
    perm = [findfirst(==(n), names) for n in order]
    data = permutedims(Float32.(var.data), perm)
    return data, Float64.(var.dims[lonn]), Float64.(var.dims[latn]), Float64.(var.dims[tn])
end

########################################################################################
# Horizontal interpolation (bilinear, periodic in longitude)
########################################################################################

# `ClimaAnalysis.resampled_as` does the same for OutputVars. Here the fields are plain arrays
# that were already interpolated to pressure levels on the model grid (`to_pressure_levels`),
# and one set of weights is reused for every variable, level and time.

struct Bilinear
    identity::Bool
    i0::Vector{Int}
    i1::Vector{Int}
    wi::Vector{Float64}
    j0::Vector{Int}
    j1::Vector{Int}
    wj::Vector{Float64}
end

function _interval(x, xs)
    j = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
    w = clamp((x - xs[j]) / (xs[j + 1] - xs[j]), 0.0, 1.0)
    return j, j + 1, w
end

function Bilinear(src_lon, src_lat, dst_lon, dst_lat)
    if length(src_lon) == length(dst_lon) &&
       length(src_lat) == length(dst_lat) &&
       isapprox(mod.(src_lon, 360), dst_lon; atol = 1e-3) &&
       isapprox(src_lat, dst_lat; atol = 1e-3)
        return Bilinear(true, Int[], Int[], Float64[], Int[], Int[], Float64[])
    end
    issorted(src_lon) && issorted(src_lat) || error("source grid must be ascending")
    lo = src_lon[1]
    i0, i1, wi = Int[], Int[], Float64[]
    for x in dst_lon
        xx = lo + mod(x - lo, 360.0)
        if xx <= src_lon[end]
            a, b, w = _interval(xx, src_lon)
        else # periodic gap between last and first source longitude
            a, b = length(src_lon), 1
            w = (xx - src_lon[end]) / (src_lon[1] + 360.0 - src_lon[end])
        end
        push!(i0, a), push!(i1, b), push!(wi, w)
    end
    j0, j1, wj = Int[], Int[], Float64[]
    for y in dst_lat
        a, b, w = _interval(y, src_lat)
        push!(j0, a), push!(j1, b), push!(wj, w)
    end
    return Bilinear(false, i0, i1, wi, j0, j1, wj)
end

"""Regrid an array whose first two dims are (lon, lat); trailing dims are carried over."""
function regrid(B::Bilinear, a::AbstractArray{T}) where {T}
    B.identity && return Array(a)
    rest = size(a)[3:end]
    out = Array{T}(undef, length(B.i0), length(B.j0), rest...)
    for c in CartesianIndices(rest), (jj, j0) in enumerate(B.j0)
        j1, wj = B.j1[jj], B.wj[jj]
        for (ii, i0) in enumerate(B.i0)
            i1, wi = B.i1[ii], B.wi[ii]
            out[ii, jj, c] =
                (1 - wj) * ((1 - wi) * a[i0, j0, c] + wi * a[i1, j0, c]) +
                wj * ((1 - wi) * a[i0, j1, c] + wi * a[i1, j1, c])
        end
    end
    return out
end

########################################################################################
# Vertical interpolation in log(p)
########################################################################################

"""
    interp_column_logp!(out, col, pcol, ptargets)

Interpolate one model column `col` given at full-level pressures `pcol` (Pa, decreasing with
index) to pressures `ptargets` (Pa), linearly in log(p). Targets below the lowest model
level (p > pcol[1]) or above the model top are NaN. They are not extrapolated: over steep
orography the 1° ERA5 surface pressure can lie below the model surface, and extrapolating
from the lowest two (closely spaced) levels there gives values off by 100 K. Through the
NaN, these points drop out of the scores for both model and ERA5 (common mask). This is why
`ClimaAnalysis.Atmos.to_pressure_coordinates`, which extrapolates, is not used.
"""
function interp_column_logp!(out, col, pcol, ptargets)
    nz = length(pcol)
    for (k, p) in enumerate(ptargets)
        lp = log(p)
        if p > pcol[1] || p < pcol[nz]
            out[k] = NaN
        else
            # find j with pcol[j] >= p > pcol[j+1] (pcol decreasing)
            lo, hi = 1, nz
            while hi - lo > 1
                mid = (lo + hi) >>> 1
                pcol[mid] >= p ? (lo = mid) : (hi = mid)
            end
            l1, l2 = log(pcol[lo]), log(pcol[hi])
            out[k] = col[lo] + (lp - l1) * (col[hi] - col[lo]) / (l2 - l1)
        end
    end
    return out
end

"""Interpolate (lon, lat, z, t) model data to pressure levels, giving (lon, lat, p, t)."""
function to_pressure_levels(data, pfull, ptargets)
    nx, ny, nz, nt = size(data)
    size(pfull) == size(data) || error("pfull and data sizes differ")
    out = Array{Float32}(undef, nx, ny, length(ptargets), nt)
    col = Vector{Float64}(undef, nz)
    pcol = Vector{Float64}(undef, nz)
    tmp = Vector{Float64}(undef, length(ptargets))
    for t in 1:nt, j in 1:ny, i in 1:nx
        @inbounds for k in 1:nz
            col[k] = data[i, j, k, t]
            pcol[k] = pfull[i, j, k, t]
        end
        interp_column_logp!(tmp, col, pcol, ptargets)
        @inbounds for k in eachindex(ptargets)
            out[i, j, k, t] = tmp[k]
        end
    end
    return out
end

########################################################################################
# One model run on the verification grid
########################################################################################

struct ModelRun
    label::String
    dir::String
    state::Dict{String, Array{Float32, 4}}  # (lon, lat, plev, lead 1..10), display units
    state0::Dict{String, Array{Float32, 3}} # (lon, lat, plev) at lead 0 (initial state), display units
    flux::Dict{String, Array{Float32, 3}}   # (lon, lat, day 1..10), obs conventions
    sftlf::Union{Nothing, Matrix{Float32}}  # land %, on obs grid
end

"""Indices into the model time axis for leads/days 1..NLEADS (0 where missing)."""
function lead_indices(times, offset_days)
    idx = zeros(Int, NLEADS)
    for k in 1:NLEADS
        i = findfirst(t -> isapprox(t, (k + offset_days) * DAY; atol = 60), times)
        idx[k] = isnothing(i) ? 0 : i
    end
    return idx
end

function select_times(a::AbstractArray{T, N}, idx) where {T, N}
    sz = (size(a)[1:(N - 1)]..., length(idx))
    out = fill(T(NaN), sz)
    for (k, i) in enumerate(idx)
        i == 0 && continue
        selectdim(out, N, k) .= selectdim(a, N, i)
    end
    return out
end

function load_run(label, dir, obs::Obs)
    outdir = atmos_output_dir(dir)
    atmos = joinpath(outdir, "clima_atmos")
    logmsg("[$label] reading $atmos")
    state = Dict{String, Array{Float32, 4}}()
    state0 = Dict{String, Array{Float32, 3}}()
    flux = Dict{String, Array{Float32, 3}}()
    ptargets = obs.plev .* 100.0

    pvar = load_model_var(atmos, "pfull", "inst")
    if isnothing(pvar)
        logmsg("[$label] no pfull_1d_inst: skipping all pressure-level (state) scores")
    else
        pfull, lon, lat, t = var_array(pvar)
        pvar = nothing
        B = Bilinear(lon, lat, obs.lon, obs.lat)
        idx = lead_indices(t, 0)
        i0 = findfirst(x -> isapprox(x, 0; atol = 60), t)
        isnothing(i0) &&
            logmsg("[$label] no 00Z snapshot at lead 0: initial-state maps skipped")
        any(==(0), idx) &&
            logmsg("[$label] missing 00Z snapshots for leads $(findall(==(0), idx))")
        for v in STATE_VARS
            mv = load_model_var(atmos, v, "inst")
            if isnothing(mv)
                logmsg("[$label] $(v)_1d_inst not found: skipping $v")
                continue
            end
            data, _, _, tv = var_array(mv)
            mv = nothing
            tv == t || error("[$label] $v and pfull have different times")
            onp = to_pressure_levels(data, pfull, ptargets)
            data = nothing
            state[v] = regrid(B, select_times(onp, idx)) .* Float32(dscale(v))
            isnothing(i0) || (
                state0[v] =
                    regrid(B, onp[:, :, :, i0:i0])[:, :, :, 1] .* Float32(dscale(v))
            )
        end
        pfull = nothing
        GC.gc()
    end

    for v in FLUX_VARS
        mv = load_model_var(atmos, model_name(v), "average")
        if isnothing(mv)
            logmsg("[$label] $(model_name(v))_1d_average not found: skipping $v")
            continue
        end
        data, lon, lat, t = var_array(mv)
        B = Bilinear(lon, lat, obs.lon, obs.lat)
        # daily averages are stamped at the window start: day k <-> t = (k - 1) days
        idx = lead_indices(t, -1)
        a = regrid(B, select_times(data, idx))
        if v in ("pr", "prc")
            a .*= -Float32(DAY)          # kg m-2 s-1, negative down -> mm/day positive
        elseif v in ("tauu", "tauv")
            a .*= Float32(MODEL_TAU_SIGN)
        end
        flux[v] = a .* Float32(dscale(v))
    end

    sftlf = nothing
    sfile = joinpath(outdir, "clima_coupler", "sftlf_once_inst.nc")
    if isfile(sfile)
        sftlf = NCDatasets.NCDataset(sfile) do ds
            a = read_ordered(ds, "sftlf", ["lon", "lat", "time"])[:, :, 1]
            lon = Float64.(ds["lon"][:])
            lat = Float64.(ds["lat"][:])
            regrid(Bilinear(lon, lat, obs.lon, obs.lat), a)
        end
        # accept fractions as well as percentages
        maximum(sftlf) <= 1.0001 && (sftlf .*= 100)
    end
    return ModelRun(label, dir, state, state0, flux, sftlf)
end

"""Land percentage on the obs grid from the ClimaAnalysis land-sea mask (fallback)."""
function climaanalysis_land_percent(lon, lat)
    ones_var = ClimaAnalysis.OutputVar(
        ["lon" => collect(Float64, lon), "lat" => collect(Float64, lat)],
        ones(Float64, length(lon), length(lat)),
    )
    mask = ClimaAnalysis.generate_land_mask(1.0, 0.0)
    return Float32.(100 .* mask(ones_var).data)
end

########################################################################################
# Scores
########################################################################################

coslat_weights(lon, lat) = [cosd(y) for _ in lon, y in lat]

function regions(lon, lat, land_pct)
    L = [y for _ in lon, y in lat]
    land = land_pct .>= 50
    return Dict(
        "global" => trues(length(lon), length(lat)),
        "tropics" => abs.(L) .<= 20,
        "nh_extratropics" => L .>= 20,
        "sh_extratropics" => L .<= -20,
        "land" => land,
        "ocean" => .!land,
    )
end
const STATE_REGIONS = ["global", "tropics", "nh_extratropics", "sh_extratropics"]
const FLUX_REGIONS = vcat(STATE_REGIONS, ["land", "ocean"])

"""
Area-weighted (rmse, bias, mean model, mean obs) over the points of `sel` where both `m` and
`o` are finite. Unlike `ClimaAnalysis.global_rmse`/`global_bias` (whole globe, one 2D
OutputVar), this takes a region mask and the common NaN mask of model and obs.
"""
function wstats(m, o, w, sel)
    s = s2 = sw = sm = so = 0.0
    @inbounds for i in eachindex(m, o, w, sel)
        sel[i] || continue
        a, b = m[i], o[i]
        (isfinite(a) && isfinite(b)) || continue
        d = a - b
        s += w[i] * d
        s2 += w[i] * d^2
        sw += w[i]
        sm += w[i] * a
        so += w[i] * b
    end
    sw == 0 && return (rmse = NaN, bias = NaN, mean_model = NaN, mean_obs = NaN)
    return (rmse = sqrt(s2 / sw), bias = s / sw, mean_model = sm / sw, mean_obs = so / sw)
end

"""Mask (lon, lat, plev, lead) below ground: true where ERA5 ps >= p + 10 hPa."""
function above_ground_mask(obs::Obs)
    nx, ny, _ = size(obs.ps)
    m = falses(nx, ny, length(obs.plev), NLEADS)
    for k in 1:NLEADS, (ip, p) in enumerate(obs.plev), j in 1:ny, i in 1:nx
        m[i, j, ip, k] = obs.ps[i, j, k + 1] >= (p + 10) * 100
    end
    return m
end

"""ERA5 state on pressure levels for leads 1..10 in display units, below ground -> NaN."""
function obs_state(obs::Obs, v, agmask)
    a = obs.pl[v][:, :, :, 2:(NLEADS + 1)] .* Float32(dscale(v))
    a[.!agmask] .= NaN32
    return a
end

function masked_state(run::ModelRun, v, agmask)
    a = copy(run.state[v])
    a[.!agmask] .= NaN32
    return a
end

"""Mean over the last dimension, ignoring non-finite values (NaN where none are finite)."""
function nanmean_last(a)
    N = ndims(a)
    s = zeros(Float64, size(a)[1:(N - 1)])
    n = zeros(Int, size(a)[1:(N - 1)])
    for k in axes(a, N)
        sl = selectdim(a, N, k)
        for i in eachindex(sl)
            x = sl[i]
            isfinite(x) && (s[i] += x; n[i] += 1)
        end
    end
    return Float32.(ifelse.(n .> 0, s ./ max.(n, 1), NaN))
end
"""Mean over leads `days` of a (..., lead) array; points missing any lead are NaN-ignored."""
meandays(a, days) = nanmean_last(selectdim(a, ndims(a), days))

"""
    compute_scores(obs, run, land)

Area-weighted RMSE and bias of `run` against ERA5 (state at `SCORE_LEVELS`, fluxes) and,
for precipitation, also against GPCP and IMERG, per region and lead. Returns a vector of
rows `(; run, var, level, region, lead, rmse, bias, units, truth)` (level 0 for 2D fields).
"""
function compute_scores(obs::Obs, run::ModelRun, land)
    rows = NamedTuple[]
    w = coslat_weights(obs.lon, obs.lat)
    regs = regions(obs.lon, obs.lat, land)
    agmask = above_ground_mask(obs)
    for v in STATE_VARS
        haskey(run.state, v) && haskey(obs.pl, v) || continue
        m = masked_state(run, v, agmask)
        o = obs_state(obs, v, agmask)
        for lev in SCORE_LEVELS
            ip = findfirst(==(lev), obs.plev)
            for reg in STATE_REGIONS, k in 1:NLEADS
                s = wstats(view(m, :, :, ip, k), view(o, :, :, ip, k), w, regs[reg])
                push!(
                    rows,
                    (;
                        run = run.label,
                        var = v,
                        level = lev,
                        region = reg,
                        lead = k,
                        s.rmse,
                        s.bias,
                        units = dunits(v),
                        truth = "ERA5",
                    ),
                )
            end
        end
    end
    for v in FLUX_VARS
        haskey(run.flux, v) && haskey(obs.sfc, v) || continue
        # IMERG is NaN poleward of 60°, so its rows are scores over region ∩ 60S-60N
        truths = v == "pr" ? pr_truths(obs) : [("ERA5", obs.sfc[v])]
        for (tname, o) in truths, reg in FLUX_REGIONS, k in 1:NLEADS
            s = wstats(view(run.flux[v], :, :, k), view(o, :, :, k), w, regs[reg])
            push!(
                rows,
                (;
                    run = run.label,
                    var = v,
                    level = 0,
                    region = reg,
                    lead = k,
                    s.rmse,
                    s.bias,
                    units = dunits(v),
                    truth = tname,
                ),
            )
        end
    end
    return rows
end

########################################################################################
# Cache written by compute_scores.jl and read by plot_report.jl
########################################################################################

"""
Write the stage-1 cache: verification data `obs` and model `run` on the 1° grid, land
percentage, score rows and provenance (a NamedTuple, see compute_scores.jl).
"""
save_cache(path, obs::Obs, run::ModelRun, land, rows, prov) =
    JLD2.jldsave(path; obs, run, land, rows, prov)

"""Read a cache written by `save_cache` as a NamedTuple (obs, run, land, rows, prov)."""
function load_cache(path)
    d = JLD2.load(path)
    return (;
        obs = d["obs"],
        run = d["run"],
        land = d["land"],
        rows = d["rows"],
        prov = d["prov"],
    )
end

########################################################################################
# Command line
########################################################################################

"""
    parse_cli(args, defaults, usage)

Split `args` into options (`--key value` or `--key=value`, keys of `defaults`) and
positional arguments. Returns (options, positional).
"""
function parse_cli(args, defaults, usage)
    opts = Dict{String, String}(defaults)
    positional = String[]
    i = 1
    while i <= length(args)
        a = args[i]
        if startswith(a, "--")
            key = a[3:end]
            if occursin('=', key)
                key, val = split(key, '='; limit = 2)
            else
                i += 1
                i <= length(args) || error("missing value for $a\n$usage")
                val = args[i]
            end
            haskey(opts, key) || error("unknown option --$key\n$usage")
            opts[key] = val
        else
            push!(positional, a)
        end
        i += 1
    end
    return opts, positional
end

########################################################################################
# Provenance
########################################################################################

"""Short git HEAD of the repository containing `path`, with "-dirty" if tracked files are modified
(and `mark_dirty`)."""
function git_rev(path; mark_dirty = true)
    try
        rev = strip(read(`git -C $path rev-parse --short=7 HEAD`, String))
        dirty =
            mark_dirty &&
            !isempty(
                strip(read(`git -C $path status --porcelain --untracked-files=no`, String)),
            )
        return dirty ? "$rev-dirty" : rev
    catch
        return "unknown"
    end
end

"""
Commit (7 characters) whose tree is `tree` in the depot's Pkg clone of `url` (where `Pkg.add`
of a branch clones to), or `tree:<tree>` if not found: the Manifest records only the tree.
"""
function clone_commit(url, tree)
    for depot in DEPOT_PATH
        clone = joinpath(depot, "clones", string(hash(url)))
        isdir(clone) || continue
        try
            for line in eachline(`git -C $clone log --all --format="%H %T"`)
                commit, t = split(line)
                t == tree && return commit[1:7]
            end
        catch
        end
    end
    return "tree:$(tree[1:7])"
end

"""
    package_revisions(manifest)

Packages of `manifest` that are not registered releases (added from a branch or developed
from a path), plus ClimaAtmos and ClimaCore, as `name => revision` pairs. Revisions are
`0.42.1` (release), `0.42.1 main@abc1234` (branch), `0.42.1 commit@abc1234` (commit) or
`0.42.1 dev@abc1234` (path).
"""
function package_revisions(manifest)
    (isnothing(manifest) || !isfile(manifest)) && return Pair{String, String}[]
    deps = get(TOML.parsefile(manifest), "deps", Dict{String, Any}())
    unregistered(entries) = any(e -> haskey(e, "repo-rev") || haskey(e, "path"), entries)
    names = [n for (n, es) in deps if n != "ClimaCoupler" && unregistered(es)]
    names =
        unique(vcat(filter(n -> haskey(deps, n), ["ClimaAtmos", "ClimaCore"]), sort(names)))
    function revision(e)
        v = get(e, "version", "?")
        if haskey(e, "path")
            p =
                isabspath(e["path"]) ? e["path"] :
                normpath(joinpath(dirname(manifest), e["path"]))
            return "$v dev@$(git_rev(p))"
        elseif haskey(e, "repo-rev")
            rev = contains(e["repo-rev"], r"^[0-9a-f]{40}$") ? "commit" : e["repo-rev"]
            return "$v $rev@$(clone_commit(e["repo-url"], e["git-tree-sha1"]))"
        end
        return v
    end
    return [n => revision(first(deps[n])) for n in names]
end

"""Manifest of the active project (the versioned `Manifest-vX.Y.toml` if present)."""
function default_manifest()
    proj = Base.active_project()
    isnothing(proj) && return nothing
    d = dirname(proj)
    for f in ("Manifest-v$(VERSION.major).$(VERSION.minor).toml", "Manifest.toml")
        isfile(joinpath(d, f)) && return joinpath(d, f)
    end
    return nothing
end
