# Stage 1 of the WeatherBench-style verification of a 10-day coupled forecast: interpolate the
# model output to the 1° verification grid and score it against ERA5, GPCP and IMERG. Writes
#   - <cache> (JLD2): verification data and model fields on the 1° grid, scores and
#     provenance. plot_report.jl reads only this file.
#   - <out-dir>/wxscores_<build>_<YYYYMMDD>_<sha7>.csv: the scores, one row per (variable,
#     level, region, truth, lead day). history.sh collects these files from nightly builds.
#
# Usage (from the ClimaCoupler root):
#
#   julia --project=experiments/AMIP experiments/weatherbench/compute_scores.jl \
#       --case <name> [--obs-dir <dir>] [--out-dir <dir>] [--cache <file>] \
#       [--start-date 2020-01-01] [--manifest <Manifest.toml>] <run_dir>
#
# <run_dir> is a coupler run directory containing `output_active/clima_atmos` (or the
# `output_active` / `clima_atmos` directory itself). --case labels the run (e.g. 0m, 1m).
# --obs-dir: verification data (era5_pl_00z_1deg.nc, era5_sfc_daily_1deg.nc, gpcp_daily_1deg.nc,
# imerg_daily_1deg.nc, wb2_reference_rmse.csv); default: the era5_weatherbench_20200101_1deg
# artifact (made by ClimaArtifacts `era5_weatherbench_20200101_1deg/create_verification_data.py`).
# --out-dir: default <run_dir>/artifacts. --cache: default <run_dir>/weatherbench_cache.jld2.
# --manifest: the Manifest the run used, for the package revisions (default: the active project's).
# The build number is BUILDKITE_BUILD_NUMBER ("local" outside Buildkite), the ClimaCoupler
# commit the git HEAD of this checkout.
#
# Methods: model 00Z snapshots (`*_1d_inst`) are interpolated from model levels to ERA5
# pressure levels linearly in log(p) using `pfull`, then bilinearly to the 1° verification
# grid. Daily means (`*_1d_average`, stamped at the start of the averaging window) are
# compared with ERA5/GPCP/IMERG daily means of the same day. Levels with ERA5 ps < p + 10 hPa,
# or below the lowest model level (no extrapolation), are masked for model and ERA5. Scores
# are cos(lat)-weighted. Variables missing from a run are skipped with a log line. WB2
# reference scores are computed at 1.5°.

import ClimaUtilities.ClimaArtifacts: @clima_artifact
import Dates
import Printf: @sprintf

include(joinpath(@__DIR__, "weatherbench_utils.jl"))

const USAGE =
    "usage: compute_scores.jl --case <name> [--obs-dir <dir>] [--out-dir <dir>] [--cache <file>] " *
    "[--start-date <yyyy-mm-dd>] [--manifest <toml>] <run_dir>"

"""Write the per-build score CSV; returns its path."""
function write_scores_csv(outdir, rows, prov)
    path = joinpath(
        outdir,
        "wxscores_$(prov.build)_$(prov.date)_$(first(prov.coupler, 7)).csv",
    )
    upstream = replace(join(["$n $r" for (n, r) in prov.packages], "; "), ',' => ' ')
    open(path, "w") do io
        println(
            io,
            "build,date,coupler_commit,upstream,case,variable,level_hpa,region,truth,lead_day,rmse,bias,units",
        )
        for r in rows
            lev = r.level == 0 ? "" : string(r.level)
            println(
                io,
                join(
                    [
                        prov.build,
                        prov.date,
                        prov.coupler,
                        upstream,
                        prov.case,
                        r.var,
                        lev,
                        r.region,
                        r.truth,
                        r.lead,
                        @sprintf("%.6g", r.rmse),
                        @sprintf("%.6g", r.bias),
                        r.units,
                    ],
                    ",",
                ),
            )
        end
    end
    logmsg("wrote $path ($(length(rows)) rows)")
    return path
end

function main(args)
    t0 = time()
    defaults = Dict(
        "case" => "",
        "obs-dir" => "",
        "out-dir" => "",
        "cache" => "",
        "start-date" => "2020-01-01",
        "manifest" => "",
    )
    opts, positional = parse_cli(args, defaults, USAGE)
    (isempty(opts["case"]) || length(positional) != 1) && error(USAGE)
    run_dir = only(positional)
    case = opts["case"]
    start = Dates.DateTime(opts["start-date"])
    outdir =
        mkpath(isempty(opts["out-dir"]) ? joinpath(run_dir, "artifacts") : opts["out-dir"])
    cache =
        isempty(opts["cache"]) ? joinpath(run_dir, "weatherbench_cache.jld2") :
        opts["cache"]

    obs_dir =
        isempty(opts["obs-dir"]) ? @clima_artifact("era5_weatherbench_20200101_1deg") :
        opts["obs-dir"]
    logmsg("reading verification data from $obs_dir")
    obs = read_obs(obs_dir, start)
    for (k, v) in sort(collect(obs.sources))
        logmsg("source $k: $(first(split(v, "; files:")))")
    end
    run = load_run(case, run_dir, obs)
    if isnothing(run.sftlf)
        land = climaanalysis_land_percent(obs.lon, obs.lat)
        logmsg("land mask: ClimaAnalysis land-sea mask (no sftlf in the run)")
    else
        land = run.sftlf
        logmsg("land mask: sftlf of the run")
    end

    # sign check for the momentum flux
    for v in ("tauu", "tauv")
        haskey(run.flux, v) || continue
        m, o = vec(meandays(run.flux[v], 1:NLEADS)), vec(meandays(obs.sfc[v], 1:NLEADS))
        ok = isfinite.(m) .& isfinite.(o)
        logmsg(
            "$v pattern correlation with ERA5 after sign $(MODEL_TAU_SIGN): $(round(cor(m[ok], o[ok]), digits = 3))",
        )
    end

    rows = compute_scores(obs, run, land)

    manifest = isempty(opts["manifest"]) ? default_manifest() : opts["manifest"]
    in_ci = haskey(ENV, "BUILDKITE_BUILD_NUMBER")
    notes =
        in_ci ? String[] :
        [
            "not a Buildkite build: ClimaCoupler and developed packages are their current checkouts, " *
            "which may differ from the run's code",
        ]
    prov = (;
        case,
        build = get(ENV, "BUILDKITE_BUILD_NUMBER", "local"),
        date = Dates.format(Dates.now(Dates.UTC), "yyyymmdd"),
        # CI edits Project.toml (add_upstream_packages.jl), so "-dirty" would always be added
        coupler = git_rev(@__DIR__; mark_dirty = !in_ci),
        packages = package_revisions(manifest),
        manifest = something(manifest, "none"),
        obs_dir = abspath(obs_dir),
        start,
        notes,
    )
    foreach(((n, r),) -> logmsg("$n $r"), prov.packages)

    csv = write_scores_csv(outdir, rows, prov)
    save_cache(cache, obs, run, land, rows, prov)
    logmsg("wrote $cache")

    # headline numbers
    score(v, lev, truth, field) = Dict(
        r.lead => getfield(r, field) for r in rows if
        r.var == v && r.level == lev && r.region == "global" && r.truth == truth
    )
    for (v, lev, k) in (("ta", 850, 3), ("zg", 500, 5), ("husv", 850, 3), ("ua", 250, 5))
        y = get(score(v, lev, "ERA5", :rmse), k, NaN)
        logmsg(@sprintf("global RMSE %s%d day %d: %.3f %s", v, lev, k, y, dunits(v)))
    end
    for t in first.(pr_truths(obs))
        y, b = score("pr", 0, t, :rmse), score("pr", 0, t, :bias)
        logmsg(
            @sprintf(
                "global pr vs %s day 1/5: RMSE %.2f/%.2f bias %.2f/%.2f mm/day",
                t,
                get(y, 1, NaN),
                get(y, 5, NaN),
                get(b, 1, NaN),
                get(b, 5, NaN)
            )
        )
    end
    logmsg(@sprintf("done: %s, %s (%.1f s)", csv, cache, time() - t0))
end

main(ARGS)
