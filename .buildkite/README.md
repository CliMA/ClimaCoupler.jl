# ClimaCoupler.jl Buildkite Pipelines

ClimaCoupler.jl has a number of Buildkite pipelines that are run regularly.
More information about each of them is provided here.


# [ClimaCoupler-CI](https://buildkite.com/clima/climacoupler-ci)
- Triggered for each PR; must pass for PR to be merged
- Walltime (approx.): 45 minutes
- Runs on Caltech Central cluster
- Configuration file location: `config/ci_configs/`

This pipeline focuses on running unit tests in different setups, as well as small
integration tests with different configurations. This includes running the
ClimaCoupler.jl test suite on GPU,
some unit tests with MPI, and short coupled AMIP and slabplanet simulations.

Most of the coupled simulations run for a few timesteps (300-800 seconds), but
there are some longer ones that run for 10 days, and a coarse run that runs for
30 days of simulation time. The resolution of these simulations ranges from 4 to
16 horizontal elements. The simulations test all options for turbulent flux partitioning,
float types, albedo specification, and land surface types. Simulations are run on both
CPU and GPU; those run on GPU are labeled as such.

We try to limit runtime of simulations in this pipeline to minimize its overall runtime
and increase our development speed. As a general rule, it's best not to add any run
that increases the overall runtime of this pipeline. This can most easily be achieved by
reducing simulation length or resolution.

## [ClimaCoupler-ClearDepot](https://buildkite.com/clima/climacoupler-cleardepot)
The `ClimaCoupler-CI` pipeline uses a shared depot to cache some packages and reduce precompilation time.
The depot is a folder that contains downloaded and compiled julia packages and artifacts and it is shared across
different runs of the same pipeline. While this is helpful to decrease walltime of that pipeline, the depot sometimes
gets corrupted and needs to be reset. The `ClimaCoupler-ClearDepot` pipeline can be
manually triggered to reset the depot.

# [ClimaCoupler - Coarse Nightly AMIP](https://buildkite.com/clima/climacoupler-coarse-nightly-amip)
- Scheduled daily Sunday-Thursday at 6pm PST (2am UTC +1 day)
- Walltime (approx.): 13 hours
- Runs on Caltech Clima node (4 GPUs)
- Configuration file location: `config/nightly_configs/`

This pipeline runs nightly on Monday - Thursday (4x per week), and includes the
following simulations, all with prognostic EDMF and integrated land:
- coarse AMIP with 0-moment microphysics (366 days)
- coarse AMIP with 1-moment microphysics (279 days)
- AMIP with 1-moment microphysics at 16 horizontal elements (20 minutes)
- CMIP with 0-moment microphysics, an Oceananigans ocean, and ClimaSeaIce (186 days;
  uses `config/longrun_configs/cmip_progedmf_land.yml`)
These simulation lengths are chosen with the goal of each simulation finishing
within 14 hours of wallclock time, so they can successfully run overnight.

The pipeline also has a WeatherBench-style 10-day forecast from 2020-01-01
(`config/weather_configs/weatherbench_progedmf_<case>.yml`), alternating by night: 1-moment
microphysics on even UTC days of the year, 0-moment on odd ones. For now it runs only in builds
with `RUN_WEATHERBENCH` set (any value), because the 2020-01-01 initial conditions are not in the
`wxquest_initial_conditions` artifact yet. Its wallclock time on the Clima node has not been
measured (the 1-moment case takes 43,200 steps on one GPU).

After the forecast, a CPU job scores it against ERA5, GPCP and IMERG. It uploads
`weatherbench_report.pdf` and the scores `wxscores_<build>_<date>_<commit>.csv`. A `soft_fail`
job then plots the scores of recent scheduled builds (`weatherbench_history.pdf`), downloading them
with the Buildkite API (needs `BUILDKITE_API_TOKEN`). See
[experiments/weatherbench/README.md](../experiments/weatherbench/README.md).

This pipeline uses the main branches of many CliMA packages and its main goal is
to monitor stability of coarse AMIP and CMIP simulations and to catch potential problems
early. This pipeline is scheduled, but it can also be used to test out configuration changes
in a smaller test case before running higher resolution global AMIP runs.

Two build environment variables are used for downstream testing:
- `DOWNSTREAM_CI`: run only the AMIP at 16 horizontal elements, e.g. to test
  upstream changes. To use this, set this to an non-empty string.
- `NEW_T_END`: set `t_end` of the coarse nightly AMIPs and CMIP, e.g. `96mins`.
  To use this, set this to a valid `t_end`.

`RUN_WEATHERBENCH` (any value) runs the WeatherBench jobs, and `WEATHERBENCH_CASE` (`0m` or `1m`)
chooses their case. `DOWNSTREAM_CI` also skips the WeatherBench jobs.

> _Note:_  This configuration is under development and frequently changing.

# [ClimaCoupler - CPU/GPU Benchmarks](https://buildkite.com/clima/climacoupler-cpu-gpu-benchmarks)
- Scheduled weekly Sunday at 12am PST (8am UTC)
- Walltime (approx.): 16 hours
- Runs on Caltech Clima node (all GPUs)
- Configuration file location: `config/benchmarks_configs/`

This pipeline includes the following runs, each on both CPU and GPU:
- ClimaAtmos without diagnostic EDMF
- ClimaAtmos with diagnostic EDMF
- Coupled AMIP with diagnostic EDMF
- Coupled AMIP with diagnostic EDMF and IO

Each of the runs has a simulation length of 12 hours, and a resolution of 30
elements in the horizontal and 63 in the vertical with a 55km atmosphere top.

The goal of this pipeline is to be able to compare performance of uncoupled atmosphere
runs vs coupled AMIP runs, and to see the performance impact of slow things like
computationally-intensive parameterizations or diagnostics.

This pipeline also produces a table showing useful comparison metrics for each of
the above runs, such as SYPD or maximum memory usage. This table is sent to the
CliMA Slack `#coupler-report` channel upon successful completion of all runs.

For more information, see [.buildkite/benchmarks/README.md](benchmarks/README.md).

# [ClimaCoupler-AMIP](https://buildkite.com/clima/climacoupler-amip)
- Scheduled weekly Monday at 8pm PST (4am UTC +1 day)
- Walltime (approx.): 80 hours
- Runs on Caltech Clima node (1 GPU)
- Configuration file location: `config/amip_configs/`

This pipeline runs the target AMIP configuration that we're currently working to stabilize.
The simulation runs for 3 years and has a resolution of 16
elements in the horizontal and 63 in the vertical
and includes diagnostic EDMF in the atmosphere. It is run on 1 GPU.

# [ClimaCoupler - Time to First Step](https://buildkite.com/clima/climacoupler-time-to-first-step)
- Triggered manually or by upstream repos
- Walltime (approx.): 1 hour
- Runs on Caltech Clima node (1 GPU)
- Configuration file: `config/amip_configs/amip.yml`

This pipeline measures the wall time to load packages, set up, and take the
first coupling step of the flagship AMIP simulation. The timings are shown as a
build annotation and saved to `output/ttfs_amip/artifacts/time_to_first_step.md`.

To run with changes to upstream packages, set `UPSTREAM_PACKAGES` to a
space-separated list of entries (see [add_upstream_packages.jl](add_upstream_packages.jl)):
- `Name`, the main branch: `ClimaAtmos`
- `Name@version`, a registered version: `ClimaAtmos@0.42.14`
- `Name#rev`, a branch, tag, or commit: `ClimaAtmos#your_branch`
- `url#rev`, a branch, tag, or commit of a fork: `https://github.com/your_user/ClimaAtmos.jl#your_branch`

The nightly pipeline accepts the same variable. When `UPSTREAM_PACKAGES` is set,
a second job measures the same packages at their main branches, and the
annotation shows the change in each phase. The build fails if the total grows by more than
`TTFS_REGRESSION_THRESHOLD` (default `0.1`, i.e. 10%).

An upstream repo can trigger it from its own pipeline with:
```yaml
- trigger: "climacoupler-time-to-first-step"
  label: ":rocket: ClimaCoupler time to first step"
  async: true
  build:
    branch: main
    env:
      UPSTREAM_PACKAGES: "ClimaAtmos#${BUILDKITE_COMMIT}"
```

# [ClimaCoupler-LongRuns](https://buildkite.com/clima/climacoupler-longruns)
- Scheduled weekly Sunday at 12am PST (8am UTC)
- Walltime (approx.): 24 hours
- Runs on Caltech Central cluster
- Configuration file location: `config/longruns/`

This pipeline provides a set of simulations of increasing physical and computational complexity.

We have a set of AMIP mode simulations, which run the atmosphere, slab ocean,
prescribed sea ice, and either bucket or integrated land model. Unless stated otherwise,
they are using the bucket land model. They also test a various complexities in the
atmosphere configuration, which affects the stability and SYPD of the simulations, among
other things.

Next we have a set of CMIP simulations. These are similar to the AMIP simulations, but
use the Oceananigans.jl ocean model instead of a slab ocean.

Finally, we have a calibration longrun experiment, which exercises the calibration
pipeline for the coupled system.

The resolution of runs in this pipeline is typically 16 horizontal elements,
unless otherwise specified. All simulations in this pipeline run on GPU on the
`clima` queue.
