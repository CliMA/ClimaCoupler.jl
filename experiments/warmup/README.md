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
#    `allow_autoprecomp=false` keeps instantiate from precompiling on its own, so the
#    build happens once, under the settings below. The kwarg is not `precompile=false`,
#    which does not exist and fails with a `FieldError`.
CLIMACOMMS_DEVICE=CUDA JULIA_NUM_PRECOMPILE_TASKS=1 \
  julia --project=experiments/warmup \
  -e 'using Pkg; Pkg.instantiate(; allow_autoprecomp=false); Pkg.precompile(timing=true)'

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
* **Package versions.** `Manifest-v1.13.toml` is `experiments/CMIP/Manifest-v1.13.toml`
  plus the warmup packages, *pinned* to one known CMIP manifest rather than tracking it
  continuously. `pin.toml` records which one. See "Keeping up with experiments/CMIP".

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

## Keeping up with experiments/CMIP

The warmup environment is re-seeded from `experiments/CMIP` on the **monthly
sprint-review cadence**, not on every change there, and is pinned in between.

The reason is that CMIP's manifest moves whenever CompatHelper or a feature PR lands.
Chasing each move would mean re-seeding, rebuilding (~95 min on a GPU) and re-verifying
every time, and until somebody did, the warmup check would be red on every unrelated
PR. Batching that into the sprint review keeps the work proportionate to its value.

Pinning also buys insulation. On 2026-12-22, CMIP picked up ConservativeRegridding
0.2.24, whose Oceananigans extension defines a method Oceananigans' own extension
already defines; Julia forbids method overwriting during precompilation, so the
extension cannot be built and nothing that imports the CMIP trigger set can be
precompiled at all. A pinned warmup is unaffected until someone chooses to move.

The cost of pinning is that a drifted warmup gives no speedup: Julia validates a package
image against its dependencies, so a run on versions the images were not built against
discards all of them and recompiles. `check_version_drift.jl` reports this but does not
fail on it, because between sprint reviews it is the expected state:

```bash
# report (CI): says whether the images would be used, exits 0 on a pending re-sync
julia --project=experiments/CMIP experiments/warmup/check_version_drift.jl

# enforce (sprint review): same report, non-zero while a re-sync is outstanding
julia --project=experiments/CMIP experiments/warmup/check_version_drift.jl --strict
```

It still fails outright on a missing pin, a violated version floor, and on manifests that
disagree *although CMIP has not moved* -- which means one of them was edited by hand, so
the images match neither environment.

Re-seeding is one command, which also records the new pin:

```bash
julia --project=experiments/CMIP experiments/warmup/sync_warmup_env.jl
```

Then rebuild (step 1) and verify (`check_warmup.jl`, `use_warmup.jl`). Re-seeding alone
leaves the images built against the old versions, so it is not finished until they are
rebuilt.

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

Three ways a build reports success without having built anything:

* **`Pkg.precompile` exits 0 when an *extension* fails to precompile.** Extensions are
  optional, so Pkg treats it as a warning -- but a package that imports the extension's
  trigger set then fails hard, and the workloads above it never run. Grep the build log
  for `✗`, `not available with flags` and `Method overwriting` rather than trusting the
  exit code.
* **`workload_report.txt` is not rewritten when the workload does not run.** A stale
  `status = ok` from a previous build reads exactly like a fresh one. Check its mtime.
* **A caught workload failure leaves a current-looking image.** Pkg will never rebuild it;
  delete it first, as above.

Timings, image sizes and limits are in [`precompile_info.md`](precompile_info.md).
