#!/bin/bash
# Measure time to first step of the flagship CMIP longrun, with and without the
# precompiled warmup images.
#
# Usage: measure_cmip.sh JOB_ID [--warmup]
#
# The two arms must differ only in whether the warmup images exist, so each job
# gets its own depot: a shared one would let the warmup arm's images serve the
# baseline arm and erase the very difference being measured.
set -euo pipefail

job_id=$1
shift
use_warmup=""
[ "${1:-}" = "--warmup" ] && use_warmup=1

export JULIA_DEPOT_PATH="${CI_BUILD_DIR:-$PWD}/depot/${job_id}:${JULIA_DEPOT_PATH:-}"
config_name="cmip_progedmf_1m.yml"
config="${CONFIG_PATH:-config/longrun_configs}/${config_name}"
export TTFS_CONFIG_NAME="$config_name"

# Each arm resolves in its own depot (above), so the pipeline's own
# `add_upstream_packages.jl` step does not reach either of them. Without this, setting
# UPSTREAM_PACKAGES would move the driver's environment while the warmup images were
# still built against the registered versions, and the warmup arm would quietly
# degrade into a second baseline.
add_upstream() {
    if [ -n "${UPSTREAM_PACKAGES:-}" ]; then
        echo "--- Add upstream packages: $UPSTREAM_PACKAGES"
        julia --project="$1" .buildkite/add_upstream_packages.jl
    fi
}

if [ -n "$use_warmup" ]; then
    project="experiments/warmup"
    echo "--- Instantiate warmup env"
    add_upstream "$project"
    julia --project="$project" -e 'using Pkg; Pkg.instantiate(;verbose=true)'

    # This is the warmup build itself: each package runs its workload on the GPU
    # and caches the result. One task at a time -- each holds a full simulation
    # in GPU memory.
    #
    # `h_elem` is a runtime element count, not a type parameter, so building at 8
    # caches exactly what a production run at 16 needs, and builds faster. The
    # measurement below still runs the production config at its own `h_elem`, so
    # a first step that compiles nothing also demonstrates that independence.
    echo "--- Build warmup images (the cost this approach pays up front)"
    CLIMACOMMS_DEVICE=CUDA JULIA_NUM_PRECOMPILE_TASKS=1 WARMUP_H_ELEM=8 \
        julia --project="$project" -e 'using Pkg; Pkg.precompile(timing=true)'

    echo "--- Check the images are usable"
    julia --project="$project" experiments/warmup/check_warmup.jl

    export TTFS_WARMUP=1
else
    project="experiments/CMIP"
    echo "--- Instantiate CMIP env"
    add_upstream "$project"
    julia --project="$project" -e 'using Pkg; Pkg.instantiate(;verbose=true)'
    echo "--- Precompile packages (the status quo: packages cached, no warmup)"
    julia --project="$project" -e 'using Pkg; Pkg.precompile()'
fi

julia --project="$project" -e 'using Pkg; Pkg.status()'

echo "--- Measure time to first step (warmup=${use_warmup:-0})"
srun --cpu-bind=threads --cpus-per-task=4 julia --threads=3 --color=yes \
    --project="$project" experiments/CMIP/time_to_first_step.jl \
    --config_file "$config" --job_id "$job_id"
