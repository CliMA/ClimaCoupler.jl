#!/bin/bash
# Print the node-class key for a warmup depot, e.g. `sm8-znver3`.
#
#     export JULIA_DEPOT_PATH="$WARMUP_DEPOT_ROOT/$(experiments/warmup/depot_key.sh):$JULIA_DEPOT_PATH"
#
# Warmup images are built for one class of node and cannot move to another, because
# both halves of the generated code are pinned to the hardware:
#
#   * CPU. `JULIA_CPU_TARGET` defaults to `native`, so an image carries the build
#     host's instruction set.
#   * GPU. CUDA.jl assembles cubin, not a fat binary with forward-compatible PTX, and
#     `cubin_compatible` requires the same compute-capability major.
#
# Julia does not police this. The CPU target is not part of the package-image cache
# path, so two targets collide on one filename in a shared depot, the second build is
# a silent no-op, and `Base.isprecompiled` reports the surviving image as usable.
# Keying the depot is therefore not an optimisation -- it is what keeps one class's
# images from being picked up by another.
set -euo pipefail

# `|| true`: under `set -e` a failing substitution aborts the assignment itself, and
# these checks exist to report the failure rather than exit 127 with nothing said.
caps=$(nvidia-smi --query-gpu=compute_cap --format=csv,noheader 2>/dev/null | tr -d ' ' | sort -u || true)
if [ -z "$caps" ]; then
    echo "depot_key.sh: no GPU reported by nvidia-smi; warmup images are GPU-only" >&2
    exit 1
fi
if [ "$(echo "$caps" | wc -l)" -ne 1 ]; then
    echo "depot_key.sh: mixed compute capabilities on this node ($(echo $caps | tr '\n' ' '))" >&2
    echo "depot_key.sh: one image set cannot serve them; pin the job to one GPU type" >&2
    exit 1
fi
# Cubin is compatible across a compute-capability major, so the major is the key.
cc_major=${caps%%.*}

# `Sys.CPU_NAME` is what `JULIA_CPU_TARGET=native` resolves to, so it is the exact
# granularity the images are built at.
cpu=$(${JULIA:-julia} --startup-file=no -e 'print(Sys.CPU_NAME)' 2>/dev/null || true)
if [ -z "$cpu" ]; then
    echo "depot_key.sh: could not read Sys.CPU_NAME from ${JULIA:-julia}" >&2
    exit 1
fi

echo "sm${cc_major}-${cpu}"
