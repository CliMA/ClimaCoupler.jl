# # CMIP Time-to-First-Step Driver

#=
## Overview

This script measures the wall time to load packages, set up a coupled
simulation, and take its first coupling step. Julia startup is not included.
The timings are written to `time_to_first_step.md` and
`time_to_first_step.csv` in the artifacts directory.

It is the CMIP counterpart of `experiments/AMIP/time_to_first_step.jl` and
reports the same phases, so the two are directly comparable.

Setting `TTFS_WARMUP=1` loads `CMIPWarmup` before anything else, which brings in
the precompiled images from `experiments/warmup`. That cost is charged to
"Load packages", so the total stays an honest launch-to-first-step figure for
both arms. Run that arm against the warmup project, which owns the images:

```bash
# Without the warmup images
julia --project=experiments/CMIP experiments/CMIP/time_to_first_step.jl \
    --config_file config/longrun_configs/cmip_progedmf_land.yml

# With them
TTFS_WARMUP=1 julia --project=experiments/warmup \
    experiments/CMIP/time_to_first_step.jl \
    --config_file config/longrun_configs/cmip_progedmf_land.yml
```
=#

const USE_WARMUP = get(ENV, "TTFS_WARMUP", "") == "1"

# `@eval` keeps compilation of each timed call inside its own timed region.
load_time = @elapsed begin
    USE_WARMUP && @eval using CMIPWarmup
    include("code_loading.jl")
end

import ClimaCoupler: CoupledSimulation, Input, step!
import ClimaCoupler.Utilities: @timed_log, format_duration

# Get the configuration file from the command line (or manually set it here)
config_file = Input.parse_commandline(Input.argparse_settings())["config_file"]

setup_time = @elapsed @eval cs = CoupledSimulation(config_file)
step_time = @elapsed @eval @timed_log "First coupling step" step!(cs)

timings = [
    "Load packages" => load_time,
    "Set up CoupledSimulation" => setup_time,
    "First coupling step" => step_time,
    "Total" => load_time + setup_time + step_time,
]

open(joinpath(cs.dir_paths.artifacts_dir, "time_to_first_step.md"), "w") do io
    println(io, "### Time to first step: `$config_file`\n")
    println(io, "Warmup images: `$(USE_WARMUP ? "yes" : "no")`\n")
    upstream_packages = get(ENV, "UPSTREAM_PACKAGES", "")
    isempty(upstream_packages) || println(io, "Upstream packages: `$upstream_packages`\n")
    println(io, "| Phase | Wall time |")
    println(io, "|---|---|")
    for (phase, seconds) in timings
        println(io, "| $phase | $(format_duration(seconds)) |")
    end
end

open(joinpath(cs.dir_paths.artifacts_dir, "time_to_first_step.csv"), "w") do io
    println(io, "phase,seconds,warmup")
    for (phase, seconds) in timings
        println(io, "$phase,$seconds,$(USE_WARMUP)")
    end
end
