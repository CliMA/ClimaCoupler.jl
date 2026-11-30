# WeatherBench-style forecast verification

This directory scores a 10-day coupled forecast from 2020-01-01 00Z against ERA5, GPCP and
IMERG, with IFS HRES and GraphCast scores from WeatherBench2 for reference, and writes a PDF report.
The nightly pipeline runs it (see [.buildkite/README.md](../../.buildkite/README.md)).

| file | what it does |
|---|---|
| `ci_config.jl`, `ci_overrides.yml` | write the nightly config: `config/weather_configs/weatherbench_progedmf_<case>.yml` with the overrides on top (no machine paths, report diagnostics) |
| `compute_scores.jl` | stage 1: model output → 1° fields and scores → `weatherbench_cache.jld2` + `wxscores_<build>_<YYYYMMDD>_<sha7>.csv` |
| `plot_report.jl` | stage 2: cache → `weatherbench_report.pdf` |
| `history.sh`, `plot_history.jl` | scores of recent nightly builds (Buildkite API) → `weatherbench_history.pdf` |
| `weatherbench_utils.jl` | code shared by the two stages |

## Verification data

The data is the `era5_weatherbench_20200101_1deg` artifact (made by ClimaArtifacts
`era5_weatherbench_20200101_1deg/create_verification_data.py`), read with `@clima_artifact`. Until it
has a download URL, it needs an `Overrides.toml` entry in a depot on `JULIA_DEPOT_PATH`:

```toml
# <depot>/artifacts/Overrides.toml
0618127bc0e5351c869f7e993f497a798be7b8de = "/path/to/era5_weatherbench_20200101_1deg"
```

Alternatively, pass the directory with `--obs-dir` to `compute_scores.jl`.

## Running locally

From the ClimaCoupler root, with an environment that has ClimaAnalysis, CairoMakie, GeoMakie,
NCDatasets, Poppler_jll, JLD2, ClimaUtilities and YAML (`experiments/AMIP` has all of them):

```bash
# 1. the forecast (GPU), as in the nightly pipeline
julia --project=experiments/AMIP experiments/weatherbench/ci_config.jl 0m output/weatherbench_0m.yml
julia --project=experiments/AMIP experiments/AMIP/run_simulation.jl \
    --config_file output/weatherbench_0m.yml --job_id weatherbench_0m

# 2. stage 1, once per run (about 1-2 minutes on one CPU core)
julia --project=experiments/AMIP experiments/weatherbench/compute_scores.jl --case 0m output/weatherbench_0m

# 3. stage 2, as often as needed (about 2 minutes including compilation)
julia --project=experiments/AMIP experiments/weatherbench/plot_report.jl \
    output/weatherbench_0m/weatherbench_cache.jld2
```

Stage 1 writes `output/weatherbench_0m/weatherbench_cache.jld2` (about 0.5 GB, not uploaded) and
`output/weatherbench_0m/artifacts/wxscores_*.csv`. Stage 2 writes
`output/weatherbench_0m/artifacts/weatherbench_report.pdf`. Run directories made outside this
pipeline work too: pass `--out-dir`, `--cache` and the run's `--manifest` (see the header of
`compute_scores.jl`).

To compare two runs, add the cache of the second one:
`plot_report.jl --reference <other_cache.jld2> <cache.jld2>`. This adds the reference to the line plots
and RMSE-difference sections, and adds a scorecard page.

### Changing the plots

Stage 2 reads only the cache, so plot changes need neither the model output nor stage 1. To
skip the package loading and compilation on each try, keep a REPL open and re-include the script:

```julia
julia> push!(ARGS, "output/weatherbench_0m/weatherbench_cache.jld2")
julia> include("experiments/weatherbench/plot_report.jl")   # first time ~2 minutes, then ~20 s per edit
```

## Score CSV

Each build writes one `wxscores_<build>_<YYYYMMDD>_<sha7>.csv` (build number, scoring date, ClimaCoupler
commit). It has one row per variable, pressure level, region, truth and lead day, with the columns
`build,date,coupler_commit,upstream,case,variable,level_hpa,region,truth,lead_day,rmse,bias,units`.
`upstream` lists ClimaAtmos and ClimaCore, plus every package that was added from a branch or developed
from a path. Each entry has its version and commit, for example `ClimaAtmos 0.43.0 main@abc1234`. Scores
are in the units of the `units` column (the plot units).

## History

`history.sh` lists recent builds of the nightly pipeline on `main` with the Buildkite REST API
and keeps the scheduled ones. It downloads their score CSVs and plots them with `plot_history.jl`.
Nothing is stored between builds. The pipeline slug, the step key and the number of builds are set
at the top of the script. It needs `BUILDKITE_API_TOKEN`. Without the token, or with fewer than two
builds of scores, it skips the plot. To plot any set of score CSVs:
`julia --project=experiments/AMIP experiments/weatherbench/plot_history.jl <csv_dir> history.pdf`.

If the Buildkite artifacts are not kept long enough, a fallback is to also copy each CSV to a
shared directory on the cluster, as ClimaLand's ILAMB pipeline does, and plot from there. This
fallback is not implemented.

## Initial conditions

`ci_overrides.yml` leaves `era5_initial_condition_dir` unset, so the initial conditions come from
the `wxquest_initial_conditions` artifact when it has the start date. Otherwise
ClimaInitialConditions fetches them from the Copernicus Climate Data Store (CDS) into its cache
(see `Input.resolve_era5_dir`), which needs CDS credentials.

The artifact does not have 2020-01-01 yet, so the nightly WeatherBench jobs run only in builds
with `RUN_WEATHERBENCH` set. To run them every night, add the 2020-01-01 files to the
`wxquest_initial_conditions` artifact, made the same way as the ones used to tune
`weatherbench_progedmf_<case>.yml` (`era5_ic_full_pressure: true`). Then remove the `if:` of the
WeatherBench group in `.buildkite/nightly/pipeline.yml`. Initial conditions fetched from the CDS
differ from those, so they would give different scores.
