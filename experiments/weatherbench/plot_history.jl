# Plot the WeatherBench scores of several builds (the wxscores_*.csv files written by
# compute_scores.jl): global RMSE vs ERA5 of the headline variables, one column per case,
# one point per build, one line per lead day. history.sh downloads the files of recent
# nightly builds and calls this script.
#
# Usage: julia --project=experiments/AMIP experiments/weatherbench/plot_history.jl <csv_dir> [<output.pdf>]

import CairoMakie
import CairoMakie: Makie

const HEADLINE = [
    ("zg", "500", "Z500 [m]"),
    ("ta", "850", "T850 [K]"),
    ("husv", "850", "q850 [g/kg]"),
    ("ua", "250", "U250 [m/s]"),
    ("pr", "", "pr vs ERA5 [mm/day]"),
]
const LEADS = [1, 3, 5, 10]
const LEAD_COLORS = Makie.resample_cmap(:viridis, length(LEADS) + 1)[1:length(LEADS)]

"""Rows (Dicts of strings) of all CSV files in `dir`, global RMSE vs ERA5 only."""
function read_scores(dir)
    rows = Dict{String, String}[]
    for f in sort(filter(endswith(".csv"), readdir(dir; join = true)))
        lines = readlines(f)
        header = split(first(lines), ',')
        for line in lines[2:end]
            r = Dict(zip(header, split(line, ',')))
            r["region"] == "global" && r["truth"] == "ERA5" && push!(rows, r)
        end
    end
    return rows
end

"""Short ClimaAtmos revision from the `upstream` column, e.g. "0.42.1 main@abc1234" -> "abc1234"."""
function atmos_rev(upstream)
    m = match(r"ClimaAtmos ([^;]+)", upstream)
    return isnothing(m) ? "?" : last(split(m[1], '@'))
end

"""A build: (build number, date, ClimaCoupler commit, ClimaAtmos revision)."""
buildkey(r) = (r["build"], r["date"], r["coupler_commit"], atmos_rev(r["upstream"]))

"""Builds of one case, sorted by build number (local runs last) then date."""
function builds_of(rows, case)
    keys_ = unique(buildkey(r) for r in rows if r["case"] == case)
    order(b) = (something(tryparse(Int, b[1]), typemax(Int)), b[2])
    return sort(keys_; by = order)
end

function main(args)
    (1 <= length(args) <= 2) || error("usage: plot_history.jl <csv_dir> [<output.pdf>]")
    dir = args[1]
    out = length(args) == 2 ? args[2] : joinpath(dir, "weatherbench_history.pdf")
    rows = read_scores(dir)
    cases = sort(unique(r["case"] for r in rows))
    isempty(cases) && return println("no scores in $dir: no history plot")

    fig = Makie.Figure(; size = (700 * length(cases) + 100, 1250), fontsize = 12)
    Makie.Label(
        fig[0, 1:length(cases)],
        "WeatherBench nightly: global RMSE vs ERA5 per build";
        fontsize = 18,
        font = :bold,
        tellwidth = false,
    )
    for (c, case) in enumerate(cases)
        builds = builds_of(rows, case)
        x = 1:length(builds)
        ticks = (
            x,
            [
                "$(b[2][5:6])-$(b[2][7:8])\n#$(b[1])\ncpl $(b[3])\natm $(b[4])" for
                b in builds
            ],
        )
        for (iv, (v, lev, title)) in enumerate(HEADLINE)
            ax = Makie.Axis(
                fig[iv, c];
                title = "$case: $title",
                xticks = ticks,
                xticklabelsize = 8,
                xticklabelsvisible = iv == length(HEADLINE),
                topspinevisible = false,
                rightspinevisible = false,
            )
            for (il, k) in enumerate(LEADS)
                y = fill(NaN, length(builds))
                for r in rows
                    sel = (r["case"], r["variable"], r["level_hpa"], r["lead_day"])
                    sel == (case, v, lev, string(k)) || continue
                    y[findfirst(==(buildkey(r)), builds)] = parse(Float64, r["rmse"])
                end
                Makie.scatterlines!(
                    ax,
                    x,
                    y;
                    color = LEAD_COLORS[il],
                    markersize = 6,
                    label = "day $k",
                )
            end
            iv == 1 &&
                c == 1 &&
                Makie.axislegend(
                    ax;
                    position = :lt,
                    orientation = :horizontal,
                    framevisible = false,
                )
        end
    end
    Makie.Label(
        fig[length(HEADLINE) + 1, 1:length(cases)],
        "x labels: build date (MM-DD), build number, ClimaCoupler (cpl) and ClimaAtmos (atm) commits. " *
        "Upstream packages are their main branches on the build date.";
        fontsize = 10,
        color = :gray40,
        tellwidth = false,
    )
    mkpath(dirname(abspath(out)))
    CairoMakie.save(out, fig)
    println(
        "wrote $out ($(length(cases)) cases, $(length(unique(r["build"] for r in rows))) builds)",
    )
end

main(ARGS)
