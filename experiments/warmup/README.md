# Precompilation workloads

Building a `CoupledSimulation` and taking the first `step!` takes tens of minutes, almost all
of it single-core compilation repeated on every launch. These packages run a short,
production-configured coupled simulation while they precompile, so that code is saved in
package images and a run starts in minutes. Building the images takes ~95 min, once.

**Use it** for repeated launches of unedited code: CI, long runs, production, calibration.
**Don't** while editing ClimaCoupler, ClimaAtmos or ClimaCore: every edit invalidates the
images and triggers a ~95 min rebuild. That is why this is a separate environment, not a
dependency of `experiments/CMIP` or `experiments/AMIP`.

## Usage

```bash
# 1. Build. CUDA is required (otherwise the images hold CPU code); one task at a time,
#    since each build holds a ~9 GB simulation on the GPU.
CLIMACOMMS_DEVICE=CUDA JULIA_NUM_PRECOMPILE_TASKS=1 \
  julia --project=experiments/warmup -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

# 2. Check. Always run: a failed workload does not fail Pkg.precompile().
julia --project=experiments/warmup experiments/warmup/check_warmup.jl

# 3. Run. `use_warmup.jl` checks the images are usable in this process, then loads
#    CMIPWarmup (and with it every image). Note the absence of `--check-bounds=yes`.
CLIMACOMMS_DEVICE=CUDA julia --project=experiments/warmup \
  -e 'include("experiments/warmup/use_warmup.jl"); include("experiments/CMIP/run_simulation.jl")' \
  -- --config_file <your config>.yml
```

On a GPU too small for one coupled simulation, add `WARMUP_H_ELEM=8` to step 1. `h_elem`
only sets array sizes, so these images still serve production runs at `h_elem = 16`.

## What invalidates the images

A run that compiles different code silently recompiles from scratch.

* **Model configuration.** `configs/*.yml` mirror production; model choices (float type,
  topography, gravity-wave model, ...) are part of the compiled types.
* **Vertical resolution.** `z_elem` is a type parameter (`Nv` in `VIJFH{FT, Nv, ...}`), so
  there is no `z_elem` override.
* **Package versions.** `Manifest-v1.13.toml` is `experiments/CMIP/Manifest-v1.13.toml` plus
  the warmup packages. When the CMIP manifest changes, re-seed and rebuild:

  ```bash
  cp experiments/CMIP/Manifest-v1.13.toml experiments/warmup/Manifest-v1.13.toml
  julia --project=experiments/warmup -e 'using Pkg; Pkg.resolve()'
  ```

* **Julia's cache flags.** Images are built with `check_bounds=0`, so a run passing
  `--check-bounds=yes` rejects every one of them. Every CMIP job in
  `.buildkite/pipeline.yml` passes it, so a command copied from there and repointed at
  this environment gets a full rebuild. `-O0` is fine; only `--check-bounds` matters.
* **Node class.** See "Where the images can run" below.

`check_config_drift.jl` and `check_version_drift.jl` catch the first and third, at build
time. They cannot catch the last two, which are properties of the consuming run rather
than of anything on disk -- the flags come from its command line and the node from where
it is scheduled.

Step 3 covers all of them at once. `using CMIPWarmup` on an unusable image does not fail:
Julia rebuilds, which re-runs every workload for ~95 min, and the run then proceeds
normally, so the only symptom is a launch that was meant to be fast and wasn't.
`use_warmup.jl` asks `Base.isprecompiled` first -- it loads nothing, costs no measurable
time, and answers for this process -- and errors instead, naming what it would rebuild.

## Where the images can run

An image set is built for one class of node and cannot move to another. Both halves of
the generated code are pinned to the hardware:

* **CPU.** `JULIA_CPU_TARGET` defaults to `native`, so an image carries the build host's
  instruction set.
* **GPU.** CUDA.jl assembles cubin rather than a fat binary with forward-compatible PTX,
  and `cubin_compatible` requires the same compute-capability major. One set covers a
  whole generation (all of Ampere, say) and nothing beyond it.

**Julia does not check this.** The CPU target is not part of the package-image cache
path, so two targets collide on one filename in a shared depot: the second build is a
silent no-op, and `Base.isprecompiled` then reports the surviving image as usable. That
is why `check_warmup.jl` cannot catch a wrong-node image, and why the depot has to be
keyed instead.

`depot_key.sh` prints the key -- compute-capability major and `Sys.CPU_NAME`, the two
things the images are actually built at:

```bash
$ experiments/warmup/depot_key.sh
sm8-znver3
```

### Build once, run many

Where launches outnumber rebuilds -- CI suites, calibration ensembles, a production
campaign pinned to a release -- build one set per node class into a shared depot and
point runs at it:

```bash
export CLIMA_WARMUP_DEPOT_ROOT=/your/site/warmup-depots   # site policy, not set here
depot="$CLIMA_WARMUP_DEPOT_ROOT/$(experiments/warmup/depot_key.sh)"

# Append, do not prepend. Julia searches every depot for a usable cache but writes new
# ones to DEPOT_PATH[1], so the shared depot can stay read-only and anything stale or
# missing rebuilds into the caller's own depot instead of failing.
export JULIA_DEPOT_PATH="${JULIA_DEPOT_PATH:-$HOME/.julia}:$depot"
```

Only the node class needs to be in the key. Everything else that invalidates an image --
source edits, config drift, package versions -- Julia already tracks through
`include_dependency`, so a stale set is detected and recompiled rather than used.

One constraint decides whether a shared depot is reachable at all: **the cache path
includes the active project path**, so the same package built from two checkouts lands in
two separate caches. Buildkite checks out to
`.../climacoupler-ci/$BUILDKITE_BUILD_NUMBER/climacoupler-ci`, which changes every build,
so a prebuilt depot is invisible to CI until the warmup environment is reached through a
stable path. A symlink is enough; Julia records the project path it was given rather than
resolving it.

The same constraint is why a depot is a poor unit to hand to someone else: it is valid
only against one checkout path, one Julia build and one manifest. A container pins all
three at once, so that -- rather than a depot tarball -- is the shape a distributable
prebuilt environment would take.

## Packages

| package | caches | depends on |
|---|---|---|
| `CouplerWarmupCommon` | shared setup for the component workloads | ClimaCoupler |
| `AtmosWarmupSetup` | `ClimaAtmos.get_simulation` | — |
| `AtmosWarmupExplicit` | explicit tendencies (`remaining_tendency!`) | Setup |
| `AtmosWarmupStep` | implicit solve, Jacobian, timestepper | Setup, Explicit |
| `OceanWarmup` | the Oceananigans ocean as the coupler builds it | Setup |
| `LandWarmup` | ClimaLand as the coupler builds it | Setup |
| `SeaIceWarmup` | ClimaSeaIce (needs a built ocean) | Setup, Ocean |
| `CMIPWarmup` | the coupled `run!`: field exchange, fluxes, exchange grid | all of the above |

A package image cannot exceed ~2 GiB, hence the split. Edges follow the call graph so each
package reuses the code cached beneath it; removing one pushes a package over the limit.
Every output and physics schedule is shortened to fire at least once, since code behind a
schedule that never fires is never compiled.

## Troubleshooting

`check_warmup.jl` reports a workload that threw (recorded in `workload_report.txt`), an image
over the size limit (stale on disk despite `status = ok`), and an image that cached almost
nothing. Fix the lowest failing package in the table first, since the packages above it then
cache its code themselves. Delete the affected images before rebuilding: Pkg considers an
image from a failed workload up to date.

Timings, image sizes and limits are in [`precompile_info.md`](precompile_info.md).
