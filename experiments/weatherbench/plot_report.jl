# Stage 2 of the WeatherBench-style verification of a 10-day coupled forecast: the PDF report.
# Reads only the cache written by compute_scores.jl (no model output, no verification data),
# so the plots can be changed and re-made in minutes.
#
# Usage (from the ClimaCoupler root):
#
#   julia --project=experiments/AMIP experiments/weatherbench/plot_report.jl \
#       [--out-dir <dir>] [--reference <cache>] <cache>
#
# Output: <out-dir>/weatherbench_report.pdf (default <out-dir>: `artifacts/` next to <cache>).
# With `--reference` (a cache of another run of the same case and verification data), the
# reference run is overlaid on the line plots, RMSE differences are shown in the zonal
# cross-sections and a scorecard page (% RMSE change) is added. Two "Evolution" pages show
# maps of the main run at leads 0, 1, 3, 5 and 10 days.
#
# Methods: see compute_scores.jl.

import CairoMakie
import CairoMakie: Makie
import GeoMakie
import Poppler_jll
import Dates
import Printf: @sprintf

include(joinpath(@__DIR__, "weatherbench_utils.jl"))

const USAGE = "usage: plot_report.jl [--out-dir <dir>] [--reference <cache>] <cache>"

########################################################################################
# Plot style
########################################################################################

const PAGE_SIZE = (1400, 990)      # landscape, ≈ A4 aspect ratio
# strong colours for the model runs (1 = run, 2 = reference), muted ones for the references
const RUN_COLORS =
    [Makie.RGBf(0.05, 0.36, 0.66), Makie.RGBf(0.91, 0.42, 0.05), Makie.RGBf(0.0, 0.6, 0.5)]
runcolor(i) = RUN_COLORS[mod1(i, length(RUN_COLORS))]
const RUN_LW = 2.2
const RUN_MS = 7
const OBS_DARK = Makie.RGBf(0.18, 0.31, 0.36)   # dark slate: IMERG lines
const REF_LW = 1.6
const REF_STYLE = Dict(
    "hres" => (color = Makie.RGBf(0.45, 0.47, 0.5), linestyle = :dash),
    "graphcast" => (color = Makie.RGBf(0.62, 0.5, 0.75), linestyle = :dash),
    "ERA5" => (color = :black, linestyle = :solid),
    "GPCP" => (color = :gray50, linestyle = :dot),
    "IMERG" => (color = OBS_DARK, linestyle = :dashdot),
    # observational spread: RMSE / bias of one precipitation product against another
    # (neutral greys, never a run colour)
    "GPCP vs ERA5" => (color = :gray25, linestyle = :dot),
    "IMERG vs GPCP" => (color = OBS_DARK, linestyle = :dashdot),
)
const OBS_SPREAD_LABEL = Dict(
    "GPCP vs ERA5" => "obs: GPCP vs ERA5 (not a forecast)",
    "IMERG vs GPCP" => "obs: IMERG vs GPCP, 60S–60N (not a forecast)",
)
const WB2_LABEL =
    Dict("hres" => "IFS HRES (WB2, 1.5°)", "graphcast" => "GraphCast (WB2, 1.5°)")
const REGION_TITLE = Dict(
    "global" => "global",
    "tropics" => "tropics 20S–20N",
    "nh_extratropics" => "NH extratropics 20N–90N",
    "sh_extratropics" => "SH extratropics 20S–90S",
    "land" => "land",
    "ocean" => "ocean",
)
const VAR_LABEL = Dict("zg" => "Z", "ta" => "T", "husv" => "q", "ua" => "U", "va" => "V")
varname(v, lev) = lev == 0 ? v : "$(VAR_LABEL[v])$lev"
"""Units for plot labels (scores.csv keeps the ASCII units of `dunits`)."""
punits(v) = replace(dunits(v), "m2" => "m²")
vartitle(v, lev) = "$(varname(v, lev)) [$(punits(v))]"
# headline variables (pr is scored against ERA5)
const HEADLINE =
    [("zg", 500), ("ta", 850), ("ta", 500), ("husv", 850), ("ua", 250), ("pr", 0)]

const DIVERGING = Dict("pr" => :BrBG, "prc" => :BrBG, "husv" => :BrBG)
divmap(v) = get(DIVERGING, v, Makie.Reverse(:RdBu))
const SEQUENTIAL = :lajolla   # perceptual (Crameri), 0 = near white
const BETTER_WORSE = Makie.Reverse(:RdBu)   # negative (run better) = blue
"""`n` discrete colours of colormap `cm` (a Symbol or Makie.Reverse of one)."""
discrete(cm, n) =
    cm isa Makie.Reverse ? Makie.cgrad(cm.data, n; categorical = true, rev = true) :
    Makie.cgrad(cm, n; categorical = true)

const THEME = Makie.Theme(
    fontsize = 13,
    Axis = (
        titlesize = 13,
        titlefont = :bold,
        xticklabelsize = 11,
        yticklabelsize = 11,
        xgridcolor = (:black, 0.07),
        ygridcolor = (:black, 0.07),
    ),
    Colorbar = (ticklabelsize = 11, labelsize = 12),
    Legend = (framevisible = false, labelsize = 12),
)

fmtnum(x) =
    !isfinite(x) ? "–" :
    abs(x) >= 100 ? @sprintf("%.0f", x) :
    abs(x) >= 10 ? @sprintf("%.1f", x) : @sprintf("%.2f", x)
"""2 significant figures, never in exponent notation."""
function fmtsig(x)
    isfinite(x) || return "–"
    x == 0 && return "0"
    y = round(x; sigdigits = 2)
    d = max(0, 1 - floor(Int, log10(abs(y))))
    return @sprintf("%.*f", d, y)
end

"""Symmetric color limit: 98th percentile of |x| over finite entries of the arrays."""
function symlim(arrays...; q = 0.98)
    v = Float64[]
    for a in arrays, x in a
        isfinite(x) && push!(v, abs(x))
    end
    isempty(v) && return 1.0
    sort!(v)
    lim = v[clamp(round(Int, q * length(v)), 1, length(v))]
    return lim > 0 ? lim : 1.0
end

const COASTLINES = Ref{Any}(nothing)
function coastlines()
    if isnothing(COASTLINES[])
        COASTLINES[] = try
            GeoMakie.coastlines()
        catch err
            logmsg("coastlines unavailable ($(typeof(err))); maps without coastlines")
            missing
        end
    end
    return COASTLINES[]
end

########################################################################################
# Page helpers
########################################################################################

"""Start a page: returns (figure, body grid). The title goes on top, a footer at the bottom."""
function new_page(ctx, title; size = PAGE_SIZE)
    fig = Makie.Figure(; size, figure_padding = (24, 24, 12, 16))
    Makie.Label(
        fig[1, 1],
        title;
        fontsize = 18,
        font = :bold,
        halign = :left,
        tellwidth = false,
    )
    body = Makie.GridLayout(fig[2, 1])
    return fig, body
end

function save_page!(ctx, fig, name; fit = false)
    n = length(ctx.pages) + 1
    Makie.Label(
        fig[3, 1],
        "$(ctx.footer)  |  page $n";
        fontsize = 10,
        color = :gray40,
        halign = :left,
        tellwidth = false,
    )
    # pages of fixed-size panels: shrink the page to the content (no white bands between rows)
    fit && Makie.resize_to_layout!(fig)
    path = joinpath(ctx.tmpdir, @sprintf("page_%02d.pdf", n))
    CairoMakie.save(path, fig)
    push!(ctx.pages, path)
    logmsg("page $n: $name")
end

skip!(ctx, msg) = (push!(ctx.skipped, msg); logmsg("skipped: $msg"))

na_panel!(pos, text) =
    Makie.Label(pos, text; color = :gray50, tellwidth = false, tellheight = false)

"""Legend entries for the model run(s), optional WB2 models, observational-spread lines
(`spread`: keys of OBS_SPREAD_LABEL) and extra (label => element) pairs."""
function series_legend!(
    pos,
    ctx;
    wb2 = false,
    spread = String[],
    extra = [],
    orientation = :horizontal,
)
    els, labs = Any[], String[]
    for (i, r) in enumerate(ctx.runs)
        push!(
            els,
            [
                Makie.LineElement(color = runcolor(i), linewidth = RUN_LW),
                Makie.MarkerElement(
                    color = runcolor(i),
                    marker = :circle,
                    markersize = RUN_MS,
                ),
            ],
        )
        push!(labs, i == 1 ? r.label : "$(r.label) (reference)")
    end
    if wb2
        for m in ("hres", "graphcast")
            push!(els, Makie.LineElement(; REF_STYLE[m]..., linewidth = REF_LW))
            push!(labs, WB2_LABEL[m])
        end
    end
    for k in spread
        push!(els, Makie.LineElement(; REF_STYLE[k]..., linewidth = REF_LW))
        push!(labs, OBS_SPREAD_LABEL[k])
    end
    for (lab, el) in extra
        push!(els, el)
        push!(labs, lab)
    end
    nbanks = orientation == :horizontal && length(els) > 5 ? 2 : 1
    Makie.Legend(
        pos,
        els,
        labs;
        orientation,
        nbanks,
        tellwidth = orientation == :vertical,
        tellheight = orientation == :horizontal,
        patchsize = (28, 10),
        colgap = 18,
        labelsize = 12,
    )
end

lead_axis(pos; title, xlabel = false, ylabel = "", from0 = false) = Makie.Axis(
    pos;
    title,
    ylabel,
    xticks = 1:NLEADS,
    xlabel = xlabel ? "lead [days]" : "",
    titlesize = 12,
    titlegap = 4,
    topspinevisible = false,
    rightspinevisible = false,
    xticklabelsize = 10,
    yticklabelsize = 10,
    xminorgridvisible = false,
    yautolimitmargin = (0.08, 0.08),
    limits = ((0.5, NLEADS + 0.5), from0 ? (0, nothing) : nothing),
)

zero_line!(ax) = Makie.hlines!(ax, [0]; color = :gray40, linewidth = 0.9)

"""Small in-panel legend for line styles (black lines)."""
style_legend!(ax, pairs; position = :lt) = Makie.axislegend(
    ax,
    [Makie.LineElement(color = :black; linestyle = ls) for (_, ls) in pairs],
    first.(pairs);
    position,
    framevisible = false,
    labelsize = 10,
    patchsize = (18, 8),
    padding = (2, 2, 2, 2),
    rowgap = 0,
)

function score_curve(ctx, label, v, lev, reg, truth, field)
    y = fill(NaN, NLEADS)
    for r in ctx.rows
        if r.run == label &&
           r.var == v &&
           r.level == lev &&
           r.region == reg &&
           r.truth == truth
            y[r.lead] = getfield(r, field)
        end
    end
    return y
end

"""Plot the score of every run vs lead; returns false if no run has the variable."""
function runs_vs_lead!(
    ax,
    ctx,
    v,
    lev,
    reg,
    truth,
    field;
    linestyle = :solid,
    marker = :circle,
)
    any_ = false
    for (i, r) in enumerate(ctx.runs)
        y = score_curve(ctx, r.label, v, lev, reg, truth, field)
        all(isnan, y) && continue
        Makie.lines!(ax, 1:NLEADS, y; color = runcolor(i), linestyle, linewidth = RUN_LW)
        Makie.scatter!(ax, 1:NLEADS, y; color = runcolor(i), marker, markersize = RUN_MS)
        any_ = true
    end
    any_ || logmsg("no $(varname(v, lev)) ($reg, vs $truth) in output: empty panel")
    return any_
end

function wb2_vs_lead!(ax, ctx, v, lev, reg; field = :rmse)
    for m in ("hres", "graphcast")
        y = wb2_curve(ctx.obs, m, v, lev, reg; field)
        all(isnan, y) || Makie.lines!(ax, 1:NLEADS, y; REF_STYLE[m]..., linewidth = REF_LW)
    end
end

"""Daily `field` (:rmse or :bias) of precipitation product `a` against product `b` in `reg`."""
obs_curve(ctx, a, b, reg, field) = [
    getfield(
        wstats(view(a, :, :, k), view(b, :, :, k), ctx.weights, ctx.regions[reg]),
        field,
    ) for k in 1:NLEADS
]

"""Observational spread of daily precipitation: `key` in keys(OBS_SPREAD_LABEL)."""
function obs_spread_vs_lead!(ax, ctx, key, reg; field = :rmse)
    obs = ctx.obs
    a, b =
        key == "GPCP vs ERA5" ? (obs.gpcp, obs.sfc["pr"]) :
        isnothing(obs.imerg) ? (nothing, nothing) : (obs.imerg, obs.gpcp)
    isnothing(a) && return false
    Makie.lines!(
        ax,
        1:NLEADS,
        obs_curve(ctx, a, b, reg, field);
        REF_STYLE[key]...,
        linewidth = REF_LW,
    )
    return true
end

"""Equirectangular map axis (longitudes -180..180) with coastlines; returns (axis, heatmap)."""
function map_axis!(pos, ctx, data; title, ticklabels = true, titlesize = 13, colors...)
    ax = Makie.Axis(
        pos;
        title,
        titlesize,
        aspect = Makie.DataAspect(),
        xticks = -180:90:180,
        yticks = -60:60:60,
        xticklabelsize = 10,
        yticklabelsize = 10,
        xticklabelsvisible = ticklabels,
        yticklabelsvisible = ticklabels,
        xticksvisible = ticklabels,
        yticksvisible = ticklabels,
        xtickformat = xs -> ["$(round(Int, x))°" for x in xs],
        ytickformat = ys -> ["$(round(Int, y))°" for y in ys],
    )
    lons = [x >= 180 ? x - 360 : x for x in ctx.lon]
    p = sortperm(lons)
    hm = Makie.heatmap!(
        ax,
        lons[p],
        ctx.lat,
        data[p, :];
        colors...,
        nan_color = :gray85,
        rasterize = 2,
    )
    cl = coastlines()
    ismissing(cl) || Makie.lines!(ax, cl; color = :black, linewidth = 0.4)
    Makie.limits!(ax, -180, 180, -90, 90)
    return ax, hm
end

"""Equirectangular map panel (longitudes -180..180) with a horizontal colorbar below."""
function map_panel!(pos, ctx, data; title, colormap, colorrange, cblabel)
    gl = Makie.GridLayout(pos)
    ax, hm = map_axis!(gl[1, 1], ctx, data; title, colormap, colorrange)
    Makie.Colorbar(
        gl[2, 1],
        hm;
        vertical = false,
        label = cblabel,
        flipaxis = false,
        width = Makie.Relative(0.55),
        height = 8,
    )
    # map height follows its width, so the colorbar sits right below the map
    Makie.rowsize!(gl, 1, Makie.Aspect(1, 0.5))
    Makie.rowgap!(gl, 4)
    return ax
end

"""Bias map with symmetric diverging colors; the title carries the area-weighted mean."""
function bias_map!(pos, ctx, v, b; name, days)
    # the pole rows (|lat| = 89.5) carry a remapping artefact: mask them before the limits
    b = copy(b)
    b[:, abs.(ctx.lat) .> 89] .= NaN
    gm = wstats(b, zero(b), ctx.weights, isfinite.(b)).bias
    lim = symlim(b)
    map_panel!(
        pos,
        ctx,
        b;
        title = "$name, days $(first(days))–$(last(days)) (mean $(fmtsig(gm)) $(punits(v)))",
        colormap = divmap(v),
        colorrange = (-lim, lim),
        cblabel = "bias [$(punits(v))]",
    )
end

function zonal_mean(a; minfrac = 0.5)
    nx = size(a, 1)
    out = fill(NaN, size(a)[2:end]...)
    for c in CartesianIndices(size(a)[2:end])
        s, n = 0.0, 0
        for i in 1:nx
            x = a[i, c]
            isfinite(x) && (s += x; n += 1)
        end
        n >= minfrac * nx && (out[c] = s / n)
    end
    return out
end

state_bias(ctx, run, v, lev, days) = begin
    haskey(run.state, v) || return nothing
    ip = findfirst(==(lev), ctx.obs.plev)
    m = masked_state(run, v, ctx.agmask)[:, :, ip, :]
    meandays(m .- ctx.obs_state[v][:, :, ip, :], days)
end
flux_bias(ctx, run, v, days; truth = ctx.obs.sfc[v]) = begin
    haskey(run.flux, v) || return nothing
    meandays(run.flux[v] .- truth, days)
end

########################################################################################
# Report pages
########################################################################################

"""1: title, provenance, headline global RMSE and bias tables (days 1, 3, 5, 10)."""
function page_title(ctx)
    fig, body = new_page(ctx, "WeatherBench-style 10-day forecast verification")
    p = ctx.prov
    pkgs = Dict(p.packages)
    others = ["$n $r" for (n, r) in p.packages if !(n in ("ClimaAtmos", "ClimaCore"))]
    info = [
        "Run" => "$(ctx.run.label)  ($(ctx.cache))",
        "Reference" =>
            isnothing(ctx.ref) ? "none" : "$(ctx.ref.label)  ($(ctx.ref_cache))",
        "Forecast start" => "$(Dates.format(ctx.start, "yyyy-mm-dd")) 00Z, leads 1–$NLEADS days",
        "Build" => "$(p.build), scored on $(p.date)",
        "ClimaCoupler" => p.coupler,
        "ClimaAtmos" => get(pkgs, "ClimaAtmos", "unknown"),
        "ClimaCore" => get(pkgs, "ClimaCore", "unknown"),
    ]
    # three packages per line
    for i in 1:3:length(others)
        push!(
            info,
            (i == 1 ? "Other packages" : "") => join(others[i:min(i + 2, end)], ";  "),
        )
    end
    append!(
        info,
        [
            "Truth" =>
                "ERA5 1° (state: 00Z snapshots; fluxes: daily means), GPCP v3.2 1°" *
                (isnothing(ctx.obs.imerg) ? "" : ", IMERG V07B 1° (60S–60N)") *
                "; IFS HRES / GraphCast scores from WeatherBench2 at 1.5°",
            "Verification data" => p.obs_dir,
            "Created" => "$(Dates.format(Dates.now(), "yyyy-mm-dd HH:MM")), julia $(VERSION)",
        ],
    )
    for n in p.notes
        push!(info, "Note" => n)
    end
    isnothing(ctx.ref) ||
        push!(info, "Note" => "the reference run's versions are not shown")
    ig = Makie.GridLayout(body[1, 1:2]; halign = :left)
    for (i, (k, v)) in enumerate(info)
        Makie.Label(ig[i, 1], k; font = :bold, halign = :left, fontsize = 12)
        Makie.Label(ig[i, 2], v; halign = :left, fontsize = 12)
    end
    Makie.colgap!(ig, 16)
    Makie.rowgap!(ig, 3)

    days = [1, 3, 5, 10]
    headers = vcat(["variable", "forecast"], ["day $d" for d in days])
    sources = [(r.label, :run) for r in ctx.runs]
    function table!(c, title, field, srcs)
        Makie.Label(
            body[2, c],
            title;
            font = :bold,
            fontsize = 15,
            halign = :left,
            tellwidth = false,
        )
        tg = Makie.GridLayout(body[3, c]; halign = :left, valign = :top)
        for (j, h) in enumerate(headers)
            Makie.Label(tg[1, j], h; font = :bold, halign = j <= 2 ? :left : :right)
        end
        row = 2
        for (gi, (v, lev)) in enumerate(HEADLINE)
            isodd(gi) && Makie.Box(
                tg[row:(row + length(srcs) - 1), 1:length(headers)];
                color = (:gray, 0.12),
                strokevisible = false,
            )
            Makie.Label(
                tg[row, 1],
                v == "pr" ? "pr vs ERA5 [mm/day]" : vartitle(v, lev);
                halign = :left,
                font = :bold,
            )
            for (sname, kind) in srcs
                ishres = kind == :hres
                y =
                    ishres ? wb2_curve(ctx.obs, "hres", v, lev, "global") :
                    score_curve(ctx, sname, v, lev, "global", "ERA5", field)
                Makie.Label(
                    tg[row, 2],
                    sname;
                    halign = :left,
                    color = ishres ? :gray40 :
                            runcolor(findfirst(r -> r.label == sname, ctx.runs)),
                )
                for (j, d) in enumerate(days)
                    Makie.Label(
                        tg[row, 2 + j],
                        fmtnum(y[d]);
                        halign = :right,
                        color = ishres ? :gray40 : :black,
                    )
                end
                row += 1
            end
        end
        Makie.colgap!(tg, 24)
        Makie.rowgap!(tg, 2)
    end
    table!(
        1,
        "Global RMSE vs ERA5",
        :rmse,
        vcat(sources, [("IFS HRES (WB2, 1.5°)", :hres)]),
    )
    table!(2, "Global-mean bias vs ERA5 (model − ERA5)", :bias, sources)
    Makie.rowgap!(body, 1, 30)
    Makie.rowgap!(body, 2, 6)
    Makie.colgap!(body, 50)
    Makie.Box(body[4, 1:2]; visible = false)   # takes up the remaining height
    save_page!(ctx, fig, "title")
end

"""2: global RMSE vs lead, 4 state variables × 3 levels, plus precipitation."""
function page_rmse_global(ctx)
    fig, body = new_page(ctx, "Global RMSE vs lead time (truth: ERA5)")
    reg = "global"
    has_imerg = !isnothing(ctx.obs.imerg)
    spread = has_imerg ? ["GPCP vs ERA5", "IMERG vs GPCP"] : ["GPCP vs ERA5"]
    series_legend!(body[1, 1:4], ctx; wb2 = true, spread)
    vars = ["zg", "ta", "husv", "ua"]
    for (iv, v) in enumerate(vars), (il, lev) in enumerate(SCORE_LEVELS)
        ax = lead_axis(
            body[iv + 1, il];
            title = vartitle(v, lev),
            xlabel = iv == length(vars),
            from0 = true,
        )
        runs_vs_lead!(ax, ctx, v, lev, reg, "ERA5", :rmse) &&
            wb2_vs_lead!(ax, ctx, v, lev, reg)
    end
    ax = lead_axis(body[2, 4]; title = "pr vs ERA5 [mm/day]", from0 = true)
    if runs_vs_lead!(ax, ctx, "pr", 0, reg, "ERA5", :rmse)
        wb2_vs_lead!(ax, ctx, "pr", 0, reg)
        obs_spread_vs_lead!(ax, ctx, "GPCP vs ERA5", reg)
    end
    ax = lead_axis(
        body[3, 4];
        title = has_imerg ? "pr vs GPCP / IMERG [mm/day]" : "pr vs GPCP [mm/day]",
        from0 = true,
    )
    if runs_vs_lead!(ax, ctx, "pr", 0, reg, "GPCP", :rmse)
        if has_imerg
            runs_vs_lead!(
                ax,
                ctx,
                "pr",
                0,
                reg,
                "IMERG",
                :rmse;
                linestyle = :dash,
                marker = :utriangle,
            )
            obs_spread_vs_lead!(ax, ctx, "IMERG vs GPCP", reg)
            style_legend!(
                ax,
                ["vs GPCP" => :solid, "vs IMERG 60S–60N" => :dash];
                position = :rb,
            )
        end
    end
    Makie.Label(
        body[4:5, 4],
        "Dashed grey/lilac: WeatherBench2 models,\nscored at 1.5° against WB2 ERA5.\n\n" *
        "Grey/slate obs lines are not forecasts:\nthey are the RMSE of one observed\n" *
        "precipitation product against another\n(same day, same 1° grid). Daily 1° pr\n" *
        "differs between products by about as\nmuch as a 5–10 day forecast differs\n" *
        "from ERA5, so pr RMSE against any single\nproduct is a loose skill measure.";
        fontsize = 11,
        color = :gray30,
        halign = :left,
        valign = :top,
        justification = :left,
        tellwidth = false,
        tellheight = false,
    )
    Makie.rowgap!(body, 1, 4)
    Makie.colgap!(body, 18)
    save_page!(ctx, fig, "global RMSE vs lead")
end

"""3: regional RMSE vs lead for the headline variables (regions as columns)."""
function page_rmse_regional(ctx)
    fig, body = new_page(ctx, "Regional RMSE vs lead time (truth: ERA5)")
    vars = [("zg", 500), ("ta", 850), ("husv", 850), ("ua", 250), ("pr", 0)]
    regs = ["tropics", "nh_extratropics", "sh_extratropics"]
    series_legend!(body[1, 1:length(regs)], ctx; wb2 = true, spread = ["GPCP vs ERA5"])
    for (c, reg) in enumerate(regs)
        Makie.Label(
            body[2, c],
            REGION_TITLE[reg];
            font = :bold,
            fontsize = 14,
            tellwidth = false,
        )
    end
    for (iv, (v, lev)) in enumerate(vars), (c, reg) in enumerate(regs)
        ax = lead_axis(
            body[iv + 2, c];
            title = v == "pr" ? "pr vs ERA5 [mm/day]" : vartitle(v, lev),
            xlabel = iv == length(vars),
            from0 = true,
        )
        if runs_vs_lead!(ax, ctx, v, lev, reg, "ERA5", :rmse)
            wb2_vs_lead!(ax, ctx, v, lev, reg)
            v == "pr" && obs_spread_vs_lead!(ax, ctx, "GPCP vs ERA5", reg)
        end
    end
    Makie.rowgap!(body, 6)
    Makie.colgap!(body, 24)
    save_page!(ctx, fig, "regional RMSE vs lead")
end

"""4: global and tropical bias vs lead for the headline variables."""
function page_bias_vs_lead(ctx)
    fig, body = new_page(
        ctx,
        "Bias vs lead time (model − ERA5; pr panels also show the GPCP − ERA5 obs offset)",
    )
    series_legend!(
        body[1, 1:length(HEADLINE)],
        ctx;
        wb2 = true,
        extra = [
            "GPCP − ERA5 (obs spread)" =>
                Makie.LineElement(; REF_STYLE["GPCP vs ERA5"]..., linewidth = REF_LW),
        ],
    )
    for (ir, reg) in enumerate(("global", "tropics"))
        Makie.Label(
            body[2ir, 1:length(HEADLINE)],
            REGION_TITLE[reg];
            font = :bold,
            fontsize = 14,
            halign = :left,
            tellwidth = false,
        )
        for (c, (v, lev)) in enumerate(HEADLINE)
            ax = lead_axis(body[2ir + 1, c]; title = vartitle(v, lev), xlabel = ir == 2)
            zero_line!(ax)
            if runs_vs_lead!(ax, ctx, v, lev, reg, "ERA5", :bias)
                wb2_vs_lead!(ax, ctx, v, lev, reg; field = :bias)
                v == "pr" &&
                    obs_spread_vs_lead!(ax, ctx, "GPCP vs ERA5", reg; field = :bias)
            end
        end
    end
    Makie.rowgap!(body, 8)
    Makie.colgap!(body, 18)
    save_page!(ctx, fig, "bias vs lead")
end

"""
RMSE over longitude and the 00Z snapshots of `days`, per (latitude band, level). Bands are
`binwidth` degrees wide (1 = native rows); squared errors are pooled within a band. NaN where
fewer than `minfrac` of the points are above ground. Returns (band edges, RMSE).
"""
function zonal_rmse(lat, m, o, ip, days; minfrac = 0.5, binwidth = 1)
    nx = size(m, 1)
    edges = collect(-90.0:binwidth:90.0)
    nb = length(edges) - 1
    band = [clamp(searchsortedlast(edges, y), 1, nb) for y in lat]
    s = zeros(nb, length(ip))
    n = zeros(Int, nb, length(ip))
    tot = zeros(Int, nb)
    for j in eachindex(lat)
        tot[band[j]] += nx * length(days)
    end
    for (kk, k) in enumerate(ip), j in eachindex(lat), d in days, i in 1:nx
        x = m[i, j, k, d] - o[i, j, k, d]
        isfinite(x) && (s[band[j], kk] += x^2; n[band[j], kk] += 1)
    end
    out = [
        n[b, kk] >= minfrac * tot[b] && tot[b] > 0 ? sqrt(s[b, kk] / n[b, kk]) : NaN for
        b in 1:nb, kk in eachindex(ip)
    ]
    return edges, out
end

"""Nice upper limit ≥ `lim` and step for about `n` discrete colour levels."""
function nice_levels(lim; n = 10)
    raw = lim / n
    mag = 10.0^floor(log10(raw))
    step = mag * first(m for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    top = step * ceil(lim / step - 1e-9)
    return top, round(Int, top / step)
end

"""Filled-contour levels on (0, top) for an RMSE limit `lim` (values above: darkest colour)."""
function seq_levels(lim; n = 10)
    top, nl = nice_levels(lim; n)
    return (
        levels = collect(range(0, top; length = nl + 1)),
        colormap = SEQUENTIAL,
        extendhigh = :auto,
    )
end

"""Symmetric filled-contour levels (blue = negative) for a limit `lim`."""
function div_levels(lim; n = 10, colormap = BETTER_WORSE)
    top, nl = nice_levels(lim; n = n ÷ 2)
    return (
        levels = collect(range(-top, top; length = 2nl + 1)),
        colormap,
        extendlow = :auto,
        extendhigh = :auto,
    )
end

"""Latitude × pressure section as filled contours of band-centre values; grey where masked."""
function section_panel!(
    pos,
    plev,
    (latedges, data);
    title,
    ylabel = true,
    xlabel = true,
    colors...,
)
    latc = (latedges[1:(end - 1)] .+ latedges[2:end]) ./ 2
    ax = Makie.Axis(
        pos;
        title,
        yreversed = true,
        ylabel = ylabel ? "p [hPa]" : "",
        xlabel = xlabel ? "latitude" : "",
        xticks = -90:30:90,
        yticks = [925, 850, 700, 500, 300, 200, 100],
        backgroundcolor = :gray80,
        xgridvisible = false,
        ygridvisible = false,
        limits = ((first(latc), last(latc)), (minimum(plev), maximum(plev))),
    )
    return Makie.contourf!(ax, latc, plev, data; colors...)
end

"""5: zonal-mean RMSE cross-sections (lat × p), 00Z snapshots of days 3–5."""
function page_zonal_error(ctx)
    obs = ctx.obs
    days = 3:5
    ip = sort(findall(p -> 100 <= p <= 925, obs.plev); by = i -> obs.plev[i])
    plev = obs.plev[ip]
    vars = [
        v for v in ("ta", "husv", "ua", "zg") if
        haskey(ctx.run.state, v) && haskey(ctx.obs_state, v)
    ]
    isempty(vars) && return skip!(ctx, "zonal RMSE sections: no state variables")
    sec(r, v; binwidth = 1) =
        haskey(r.state, v) ?
        zonal_rmse(
            ctx.lat,
            masked_state(r, v, ctx.agmask),
            ctx.obs_state[v],
            ip,
            days;
            binwidth,
        ) : nothing
    title =
        "Zonal-mean RMSE vs ERA5, 00Z snapshots of days $(first(days))–$(last(days))" *
        "  (grey: < 50% of points above ground)"
    fig, body = new_page(ctx, title)
    if isnothing(ctx.ref)
        for (n, v) in enumerate(vars)
            r, c = (n - 1) ÷ 2 + 1, 2 * ((n - 1) % 2) + 1
            s = sec(ctx.run, v; binwidth = 2.5)
            hm = section_panel!(
                body[r, c],
                plev,
                s;
                title = "$(ctx.run.label): $(VAR_LABEL[v]) RMSE [$(punits(v))], 2.5° bands",
                seq_levels(symlim(s[2]; q = 0.995))...,
                ylabel = c == 1,
                xlabel = r == 2,
            )
            Makie.Colorbar(body[r, c + 1], hm)
        end
    else
        for (c, v) in enumerate(vars)
            s_run = sec(ctx.run, v; binwidth = 2.5)
            s_ref = sec(ctx.ref, v; binwidth = 2.5)
            lim = symlim(s_run[2], something(s_ref, s_run)[2]; q = 0.995)
            local hm
            for (r, (lab, s)) in enumerate(((ctx.run.label, s_run), (ctx.ref.label, s_ref)))
                isnothing(s) && (na_panel!(body[r, c], "$lab: no $v"); continue)
                hm = section_panel!(
                    body[r, c],
                    plev,
                    s;
                    title = "$lab: $(VAR_LABEL[v]) RMSE (2.5° bands)",
                    seq_levels(lim)...,
                    ylabel = c == 1,
                    xlabel = false,
                )
            end
            Makie.Colorbar(
                body[3, c],
                hm;
                vertical = false,
                flipaxis = false,
                label = "$(VAR_LABEL[v]) RMSE [$(punits(v))]",
                width = Makie.Relative(0.8),
                height = 8,
            )
            if isnothing(s_ref)
                na_panel!(body[4, c], "no reference $v")
                continue
            end
            # difference on 5° bands: at 1° the sign flips from row to row (sampling noise)
            e, a = sec(ctx.run, v; binwidth = 5)
            _, b = sec(ctx.ref, v; binwidth = 5)
            d = a .- b
            dl = symlim(d)
            hm = section_panel!(
                body[4, c],
                plev,
                (e, d);
                title = "$(VAR_LABEL[v]): run − reference (5° bands)",
                div_levels(dl)...,
                ylabel = c == 1,
            )
            Makie.Colorbar(
                body[5, c],
                hm;
                vertical = false,
                flipaxis = false,
                label = "ΔRMSE [$(punits(v))], blue = run better",
                width = Makie.Relative(0.8),
                height = 8,
            )
        end
        Makie.rowgap!(body, 6)
    end
    save_page!(ctx, fig, "zonal RMSE sections")
end

"""6: headline bias maps, mean of days 3–5."""
function page_bias_maps(ctx)
    days = 3:5
    run = ctx.run
    fig, body = new_page(ctx, "$(run.label): bias maps")
    panels = [
        ("T850 (00Z) vs ERA5", "ta", state_bias(ctx, run, "ta", 850, days)),
        ("q850 (00Z) vs ERA5", "husv", state_bias(ctx, run, "husv", 850, days)),
        ("Z500 (00Z) vs ERA5", "zg", state_bias(ctx, run, "zg", 500, days)),
        (
            "pr (daily mean) vs GPCP",
            "pr",
            flux_bias(ctx, run, "pr", days; truth = ctx.obs.gpcp),
        ),
    ]
    for (n, (name, v, b)) in enumerate(panels)
        pos = body[(n - 1) ÷ 2 + 1, (n - 1) % 2 + 1]
        if isnothing(b)
            na_panel!(pos, "$v: not in output")
            logmsg("bias maps: no $v in output")
        else
            bias_map!(pos, ctx, v, b; name, days)
        end
    end
    save_page!(ctx, fig, "bias maps")
end

const EVOLUTION_LEADS = [0, 1, 3, 5, 10]

evolution_title(ctx, what) =
    "Evolution: $what" *
    (isnothing(ctx.ref) ? "" : "  (run $(ctx.run.label) only; reference not shown)")

"""Bias of `run` vs ERA5 at pressure level `lev` for 00Z lead `k` (0 = initial state), below ground NaN."""
function snapshot_bias(ctx, run, v, lev, k)
    ip = findfirst(==(lev), ctx.obs.plev)
    if k == 0
        haskey(run.state0, v) || return nothing
        b = run.state0[v][:, :, ip] .- ctx.obs.pl[v][:, :, ip, 1] .* Float32(dscale(v))
        b[ctx.obs.ps[:, :, 1] .< (lev + 10) * 100] .= NaN32
    else
        haskey(run.state, v) || return nothing
        b = masked_state(run, v, ctx.agmask)[:, :, ip, k] .- ctx.obs_state[v][:, :, ip, k]
    end
    b[:, abs.(ctx.lat) .> 89] .= NaN32    # pole-row remapping artefact (as in bias_map!)
    return b
end

"""Row label on the left of a map row."""
row_label!(pos, text) = Makie.Label(
    pos,
    text;
    rotation = π / 2,
    font = :bold,
    fontsize = 13,
    tellheight = false,
)

"""Index of `x` in bins with inner edges `edges` (1..length(edges)+1), NaN for non-finite."""
binindex(x, edges) = isfinite(x) ? Float32(searchsortedlast(edges, x) + 1) : NaN32

"""Colorbar for data binned with `binindex` (`edges` at the bin boundaries)."""
binned_colorbar!(pos, hm, edges; label) = Makie.Colorbar(
    pos,
    hm;
    height = Makie.Relative(0.85),
    width = 10,
    label,
    ticks = (1.5:1:(length(edges) + 0.5), [fmtsig(e) for e in edges]),
    ticklabelsize = 10,
)

"""Size the grid of map panels: label column, `ncols` maps of width `w` (height w/2), colorbar column."""
function size_map_grid!(body, nrows, ncols, w)
    for c in 1:ncols
        Makie.colsize!(body, c + 1, Makie.Fixed(w))
    end
    for r in 1:nrows
        Makie.rowsize!(body, r + 1, Makie.Fixed(w / 2))
    end
    Makie.colgap!(body, 8)
    Makie.rowgap!(body, 1, 2)
    for r in 2:nrows
        Makie.rowgap!(body, r, 26)    # room for the panel titles
    end
end

"""A: 00Z bias vs ERA5 maps of the headline state variables at leads 0, 1, 3, 5, 10 days."""
function page_evolution_state(ctx)
    run = ctx.run
    rows = [("zg", 500), ("ta", 850), ("husv", 850), ("ua", 250)]
    rows =
        [(v, lev) for (v, lev) in rows if haskey(run.state, v) && haskey(ctx.obs_state, v)]
    isempty(rows) && return skip!(ctx, "evolution of state biases: no state variables")
    fig, body = new_page(
        ctx,
        evolution_title(ctx, "00Z bias vs ERA5 (model − ERA5); lead 0 = initial state"),
    )
    for (c, k) in enumerate(EVOLUTION_LEADS)
        Makie.Label(
            body[1, c + 1],
            k == 0 ? "lead 0 (initial)" : "day $k";
            font = :bold,
            fontsize = 14,
            tellwidth = false,
        )
    end
    for (r, (v, lev)) in enumerate(rows)
        maps = [snapshot_bias(ctx, run, v, lev, k) for k in EVOLUTION_LEADS]
        # colour limit from day 5 (day 10 would wash out the early leads); larger values are clipped
        kl = findlast(
            k -> k <= 5 && !isnothing(maps[findfirst(==(k), EVOLUTION_LEADS)]),
            EVOLUTION_LEADS,
        )
        lim = isnothing(kl) ? symlim(filter(!isnothing, maps)...) : symlim(maps[kl])
        cm = Makie.to_colormap(divmap(v))
        colors =
            (colormap = cm, colorrange = (-lim, lim), lowclip = cm[1], highclip = cm[end])
        row_label!(body[r + 1, 1], vartitle(v, lev))
        local hm = nothing
        for (c, (k, b)) in enumerate(zip(EVOLUTION_LEADS, maps))
            if isnothing(b)
                na_panel!(body[r + 1, c + 1], k == 0 ? "no lead-0 output" : "no data")
                continue
            end
            gm = wstats(b, zero(b), ctx.weights, isfinite.(b)).bias
            _, hm = map_axis!(
                body[r + 1, c + 1],
                ctx,
                b;
                title = "mean $(fmtsig(gm)) $(punits(v))",
                titlesize = 11,
                ticklabels = false,
                colors...,
            )
        end
        isnothing(hm) || Makie.Colorbar(
            body[r + 1, length(EVOLUTION_LEADS) + 2],
            hm;
            height = Makie.Relative(0.85),
            width = 10,
            label = punits(v),
            ticklabelsize = 10,
        )
    end
    size_map_grid!(body, length(rows), length(EVOLUTION_LEADS), 250)
    save_page!(ctx, fig, "evolution: state biases"; fit = true)
end

"""B: daily-mean precipitation of the run and GPCP, and their difference, on days 1, 3, 5, 10."""
function page_evolution_precip(ctx)
    run = ctx.run
    haskey(run.flux, "pr") ||
        return skip!(ctx, "evolution of precipitation: no pr in output")
    days = [1, 3, 5, 10]
    fig, body = new_page(ctx, evolution_title(ctx, "daily-mean precipitation vs GPCP"))
    for (c, d) in enumerate(days)
        Makie.Label(
            body[1, c + 1],
            "day $d";
            font = :bold,
            fontsize = 14,
            tellwidth = false,
        )
    end
    # log bins; below 0.5 mm/day is white
    edges = Float32[0.5, 1, 2, 4, 8, 16, 32, 64]
    nb = length(edges) + 1
    pcm = Makie.cgrad(
        vcat([Makie.RGBAf(1, 1, 1, 1)], Makie.resample_cmap(:rain, nb - 1)),
        nb;
        categorical = true,
    )
    # run − GPCP in symmetric log bins, white centre band (|Δ| < 1 mm/day)
    dedges = Float32[-32, -16, -8, -4, -2, -1, 1, 2, 4, 8, 16, 32]
    nd = length(dedges) + 1
    dcols = Makie.resample_cmap(:BrBG, nd)
    dcols[(nd + 1) ÷ 2] = Makie.RGBAf(1, 1, 1, 1)
    dcm = Makie.cgrad(dcols, nd; categorical = true)
    for (r, name) in enumerate((run.label, "GPCP", "$(run.label) − GPCP"))
        row_label!(body[r + 1, 1], name)
        local hm
        for (c, d) in enumerate(days)
            m, o = run.flux["pr"][:, :, d], ctx.obs.gpcp[:, :, d]
            if r < 3
                a = r == 1 ? m : o
                gm = wstats(a, zero(a), ctx.weights, isfinite.(a)).bias
                _, hm = map_axis!(
                    body[r + 1, c + 1],
                    ctx,
                    binindex.(a, Ref(edges));
                    title = "mean $(fmtsig(gm)) mm/day",
                    titlesize = 11,
                    ticklabels = false,
                    colormap = pcm,
                    colorrange = (0.5, nb + 0.5),
                )
            else
                s = wstats(m, o, ctx.weights, isfinite.(m) .& isfinite.(o))
                _, hm = map_axis!(
                    body[r + 1, c + 1],
                    ctx,
                    binindex.(m .- o, Ref(dedges));
                    title = "bias $(fmtsig(s.bias)), RMSE $(fmtsig(s.rmse)) mm/day",
                    titlesize = 11,
                    ticklabels = false,
                    colormap = dcm,
                    colorrange = (0.5, nd + 0.5),
                )
            end
        end
        binned_colorbar!(
            body[r + 1, length(days) + 2],
            hm,
            r < 3 ? edges : dedges;
            label = "mm/day",
        )
    end
    size_map_grid!(body, 3, length(days), 300)
    save_page!(ctx, fig, "evolution: precipitation"; fit = true)
end

"""Area-weighted frequency of daily pr in bins `edges` over region `sel`, days 1..10."""
function pr_histogram(ctx, a, sel, edges)
    h = zeros(length(edges) - 1)
    tot = 0.0
    for k in 1:NLEADS, j in axes(a, 2), i in axes(a, 1)
        sel[i, j] || continue
        x = a[i, j, k]
        isfinite(x) || continue
        tot += ctx.weights[i, j]
        b = searchsortedlast(edges, x)
        1 <= b < length(edges) && (h[b] += ctx.weights[i, j])
    end
    h ./= max(tot, eps())
    h[h .<= 0] .= NaN
    return h
end

"""7: daily precipitation intensity distribution, global and tropics."""
function page_precip(ctx)
    obs = ctx.obs
    haskey(ctx.run.flux, "pr") || return skip!(ctx, "precipitation page: no pr in output")
    fig, body = new_page(ctx, "Precipitation: daily intensity distribution, days 1–$NLEADS")
    edges = collect(0.0:2.5:150.0)
    truths = [("ERA5", obs.sfc["pr"]), ("GPCP", obs.gpcp)]
    # IMERG is NaN poleward of 60°: its histogram is normalized over region ∩ 60S-60N
    isnothing(obs.imerg) || push!(truths, ("IMERG", obs.imerg))
    for (ic, reg) in enumerate(("global", "tropics"))
        ax = Makie.Axis(
            body[1, ic];
            title = "daily pr frequency, $(REGION_TITLE[reg])",
            yscale = log10,
            xlabel = "pr [mm/day]",
            ylabel = ic == 1 ? "area fraction per 2.5 mm/day" : "",
        )
        for (i, r) in enumerate(ctx.runs)
            haskey(r.flux, "pr") || continue
            Makie.stairs!(
                ax,
                edges[1:(end - 1)],
                pr_histogram(ctx, r.flux["pr"], ctx.regions[reg], edges);
                step = :post,
                color = runcolor(i),
                linewidth = 1.5,
            )
        end
        for (t, a) in truths
            Makie.stairs!(
                ax,
                edges[1:(end - 1)],
                pr_histogram(ctx, a, ctx.regions[reg], edges);
                step = :post,
                REF_STYLE[t]...,
                linewidth = 1.2,
            )
        end
    end
    extra = [
        (t == "IMERG" ? IMERG_LABEL : t) => Makie.LineElement(; REF_STYLE[t]...) for
        (t, _) in truths
    ]
    series_legend!(body[2, :], ctx; extra)
    save_page!(ctx, fig, "precipitation")
end

"""Row of bias maps for `vars` (days `days`) on top of a row of line panels from `lower!`."""
function maps_and_lines_page(ctx, title, vars, days, lower!; legend_extra = [])
    avail = [v for v in vars if haskey(ctx.run.flux, v) && haskey(ctx.obs.sfc, v)]
    missing_ = setdiff(vars, avail)
    isempty(missing_) ||
        logmsg("$title: no $(join(missing_, ", ")) in output or ERA5; panels skipped")
    isempty(avail) && return skip!(ctx, "$title: none of $(join(vars, ", ")) available")
    fig, body = new_page(ctx, title)
    for (c, v) in enumerate(avail)
        bias_map!(
            body[1, c],
            ctx,
            v,
            flux_bias(ctx, ctx.run, v, days);
            name = "$(ctx.run.label): $v",
            days,
        )
        lower!(body[2, c], v)
    end
    series_legend!(body[3, :], ctx; extra = legend_extra)
    Makie.rowsize!(body, 2, Makie.Relative(0.55))   # maps keep the height their width needs
    save_page!(ctx, fig, title)
end

"""8: TOA radiation and total cloud cover."""
function page_radiation_clouds(ctx)
    days = 2:5
    zonal_panel!(pos, v) = begin
        ax = Makie.Axis(
            pos;
            title = "$v zonal mean, days $(first(days))–$(last(days)) [$(punits(v))]",
            xlabel = "latitude",
            xticks = -90:30:90,
            limits = ((-90, 90), nothing),
        )
        Makie.lines!(
            ax,
            ctx.lat,
            vec(zonal_mean(meandays(ctx.obs.sfc[v], days)));
            REF_STYLE["ERA5"]...,
        )
        for (i, r) in enumerate(ctx.runs)
            haskey(r.flux, v) || continue
            Makie.lines!(
                ax,
                ctx.lat,
                vec(zonal_mean(meandays(r.flux[v], days)));
                color = runcolor(i),
                linewidth = 1.5,
            )
        end
    end
    maps_and_lines_page(
        ctx,
        "TOA radiation and cloud cover vs ERA5 (daily means)",
        ["rsut", "rlut", "clt"],
        days,
        zonal_panel!;
        legend_extra = ["ERA5" => Makie.LineElement(; REF_STYLE["ERA5"]...)],
    )
end

"""9: surface turbulent fluxes: bias maps and land/ocean bias vs lead."""
function page_surface(ctx)
    lead_panel!(pos, v) = begin
        ax = lead_axis(pos; title = "$v bias, land / ocean [$(punits(v))]", xlabel = true)
        Makie.hlines!(ax, [0]; color = :gray60, linewidth = 0.8)
        runs_vs_lead!(ax, ctx, v, 0, "land", "ERA5", :bias)
        runs_vs_lead!(ax, ctx, v, 0, "ocean", "ERA5", :bias; linestyle = :dot)
    end
    maps_and_lines_page(
        ctx,
        "Surface fluxes vs ERA5 (daily means)",
        ["hfls", "hfss", "tauu"],
        2:5,
        lead_panel!;
        legend_extra = [
            "land" => Makie.LineElement(color = :black),
            "ocean" => Makie.LineElement(color = :black, linestyle = :dot),
        ],
    )
end

"""10: scorecard of % RMSE change of the run vs the reference."""
function page_scorecard(ctx)
    run, ref = ctx.run, ctx.ref
    leads = [1, 3, 5, 10]
    rowspec = [(v, lev, "ERA5") for v in STATE_VARS for lev in SCORE_LEVELS]
    append!(rowspec, [("pr", 0, "ERA5"), ("pr", 0, "GPCP")])
    isnothing(ctx.obs.imerg) || push!(rowspec, ("pr", 0, "IMERG"))
    colspec = [(reg, k) for reg in STATE_REGIONS for k in leads]
    M = fill(NaN, length(colspec), length(rowspec))
    for (ir, (v, lev, truth)) in enumerate(rowspec), (ic, (reg, k)) in enumerate(colspec)
        ya = score_curve(ctx, ref.label, v, lev, reg, truth, :rmse)[k]
        yb = score_curve(ctx, run.label, v, lev, reg, truth, :rmse)[k]
        M[ic, ir] = 100 * (yb - ya) / ya
    end
    rlabels = [lev == 0 ? "pr vs $truth" : varname(v, lev) for (v, lev, truth) in rowspec]
    fig, body = new_page(ctx, "Scorecard: RMSE change of $(run.label) vs $(ref.label) [%]")
    nl = length(leads)
    # row ir is drawn at y = nr - ir + 1 (first row on top); region names above the top row
    nr = length(rowspec)
    ypos(ir) = nr - ir + 1
    ax = Makie.Axis(
        body[1, 1];
        xticks = (1:length(colspec), ["day $k" for (_, k) in colspec]),
        yticks = (ypos.(1:nr), rlabels),
        xaxisposition = :top,
        xgridvisible = false,
        ygridvisible = false,
    )
    # binned colors: |change| < 2, 5, 10, 20, 40, >= 40 %
    edges = [-40, -20, -10, -5, -2, 2, 5, 10, 20, 40]
    nbin = length(edges) + 1
    binof(x) = isfinite(x) ? Float64(searchsortedlast(edges, x) + 1) : NaN
    B = binof.(M)
    cmap = Makie.cgrad(:RdBu, nbin; categorical = true, rev = true)
    hm = Makie.heatmap!(
        ax,
        1:length(colspec),
        ypos.(nr:-1:1),
        B[:, nr:-1:1];
        colormap = cmap,
        colorrange = (0.5, nbin + 0.5),
        nan_color = :gray90,
    )
    mid = (nbin + 1) / 2
    for ic in 1:length(colspec), ir in 1:nr
        isfinite(M[ic, ir]) || continue
        Makie.text!(
            ax,
            ic,
            ypos(ir);
            text = @sprintf("%.0f", M[ic, ir]),
            align = (:center, :center),
            fontsize = 11,
            color = abs(B[ic, ir] - mid) >= 4 ? :white : :black,
        )
    end
    for x in (nl + 0.5):nl:(length(colspec) - 0.5)
        Makie.vlines!(ax, [x]; color = :black, linewidth = 1.5)
    end
    # thin rules between variable groups
    for ir in 1:(nr - 1)
        rowspec[ir][1] == rowspec[ir + 1][1] ||
            Makie.hlines!(ax, [ypos(ir) - 0.5]; color = :black, linewidth = 0.8)
    end
    for (n, reg) in enumerate(STATE_REGIONS)
        Makie.text!(
            ax,
            (n - 1) * nl + (nl + 1) / 2,
            nr + 0.95;
            text = REGION_TITLE[reg],
            font = :bold,
            align = (:center, :center),
            fontsize = 13,
        )
    end
    Makie.ylims!(ax, 0.5, nr + 1.4)
    Makie.Colorbar(
        body[1, 2],
        hm;
        label = "% RMSE change (blue = run better)",
        ticks = (1.5:1:(nbin - 0.5), string.(edges)),
    )
    save_page!(ctx, fig, "scorecard")
end

"""Merge the page PDFs into `path` (as in ClimaCouplerMakieExt) and remove them."""
function merge_pages(pages, path)
    Poppler_jll.pdfunite() do unite
        run(Cmd([unite, pages..., path]))
    end
    rm.(pages; force = true)
    return path
end

########################################################################################
# Main
########################################################################################

"""Copy of `run` and its score rows with label `label`."""
relabel(run, rows, label) = (
    ModelRun(label, run.dir, run.state, run.state0, run.flux, run.sftlf),
    [merge(r, (; run = label)) for r in rows],
)

function main(args)
    t0 = time()
    opts, positional = parse_cli(args, Dict("out-dir" => "", "reference" => ""), USAGE)
    length(positional) == 1 || error(USAGE)
    cache = abspath(only(positional))
    outdir = mkpath(
        isempty(opts["out-dir"]) ? joinpath(dirname(cache), "artifacts") : opts["out-dir"],
    )

    logmsg("reading $cache")
    (; obs, run, land, rows, prov) = load_cache(cache)
    ref, ref_cache = nothing, nothing
    if !isempty(opts["reference"])
        ref_cache = abspath(opts["reference"])
        logmsg("reading reference $ref_cache")
        r = load_cache(ref_cache)
        label = r.run.label == run.label ? "$(r.run.label) (reference)" : r.run.label
        ref, ref_rows = relabel(r.run, r.rows, label)
        rows = vcat(rows, ref_rows)
    end
    runs = isnothing(ref) ? [run] : [run, ref]

    agmask = above_ground_mask(obs)
    obs_state_d =
        Dict(v => obs_state(obs, v, agmask) for v in STATE_VARS if haskey(obs.pl, v))
    atmos = first(split(get(Dict(prov.packages), "ClimaAtmos", "unknown"), " dev@"))
    footer =
        run.label *
        (isnothing(ref) ? "" : " vs reference $(ref.label)") *
        "  |  start $(Dates.format(prov.start, "yyyy-mm-dd")) 00Z  |  build $(prov.build)" *
        "  |  ClimaCoupler $(prov.coupler)  |  ClimaAtmos $atmos"

    tmpdir = mktempdir(outdir; prefix = "pages_")
    ctx = (;
        obs,
        run,
        ref,
        runs,
        cache,
        ref_cache,
        start = prov.start,
        outdir,
        tmpdir,
        footer,
        prov,
        pages = String[],
        skipped = String[],
        rows,
        weights = coslat_weights(obs.lon, obs.lat),
        regions = regions(obs.lon, obs.lat, land),
        agmask,
        obs_state = obs_state_d,
        lon = obs.lon,
        lat = obs.lat,
    )

    Makie.with_theme(THEME) do
        page_title(ctx)
        page_rmse_global(ctx)
        page_rmse_regional(ctx)
        page_bias_vs_lead(ctx)
        page_zonal_error(ctx)
        page_bias_maps(ctx)
        page_evolution_state(ctx)
        page_evolution_precip(ctx)
        page_precip(ctx)
        page_radiation_clouds(ctx)
        page_surface(ctx)
        isnothing(ref) || page_scorecard(ctx)
    end
    report = merge_pages(ctx.pages, joinpath(outdir, "weatherbench_report.pdf"))
    rm(tmpdir; recursive = true, force = true)
    isempty(ctx.skipped) || logmsg("skipped: $(join(ctx.skipped, "; "))")
    logmsg(@sprintf("done: %s (%d pages, %.1f s)", report, length(ctx.pages), time() - t0))
end

main(ARGS)
