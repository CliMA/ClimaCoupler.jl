# Re-seed the warmup environment from experiments/CMIP and record the pin.
#
#     julia --project=experiments/CMIP experiments/warmup/sync_warmup_env.jl
#
# This is the sprint-review step. The warmup environment is a copy of the
# experiments/CMIP manifest plus the warmup packages, pinned to one known CMIP manifest
# and moved deliberately rather than tracking every bump -- see `check_version_drift.jl`
# for why, and `README.md` for the cadence.
#
# Re-seeding alone is not enough: the images were built against the old versions and are
# discarded by any run on the new ones. Rebuild and check them afterwards, as the README
# describes. This script says so when it finishes rather than leaving it implied.

using TOML
using SHA
using Dates

const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const MANIFEST = "Manifest-v$(VERSION.major).$(VERSION.minor).toml"
const RUN_MANIFEST = joinpath(REPO, "experiments", "CMIP", MANIFEST)
const WARM_DIR = joinpath(REPO, "experiments", "warmup")
const WARM_MANIFEST = joinpath(WARM_DIR, MANIFEST)
const PIN = joinpath(WARM_DIR, "pin.toml")

isfile(RUN_MANIFEST) || (println("missing manifest: ", RUN_MANIFEST); exit(1))

manifest_hash(path) = bytes2hex(open(sha256, path))

# Record the hash of the CMIP manifest as it is *now*, before `Pkg.resolve` has a chance
# to touch anything, so the pin names exactly the file that was copied.
cmip_hash = manifest_hash(RUN_MANIFEST)

println("seeding ", relpath(WARM_MANIFEST, REPO), " from ", relpath(RUN_MANIFEST, REPO))
cp(RUN_MANIFEST, WARM_MANIFEST; force = true)

println("resolving the warmup environment")
run(`$(Base.julia_cmd()) --project=$WARM_DIR -e 'using Pkg; Pkg.resolve()'`)

open(PIN, "w") do io
    println(io, "# The experiments/CMIP manifest this warmup environment was seeded from.")
    println(io, "#")
    println(io, "# `check_version_drift.jl` reads this to tell \"CMIP has moved on since")
    println(io, "# the pin\", which is expected between sprint reviews, from \"the two")
    println(io, "# manifests disagree although CMIP has not moved\", which means one of")
    println(io, "# them was hand-edited and the images match neither.")
    println(io, "#")
    println(io, "# Written by experiments/warmup/sync_warmup_env.jl. Do not edit by hand:")
    println(io, "# the hash has to name a manifest that was actually copied.")
    println(io)
    println(io, "synced_on = ", repr(string(Dates.today())))
    println(io, "cmip_manifest_sha256 = ", repr(cmip_hash))
end
println("recorded pin at ", relpath(PIN, REPO))

println()
println("The images are now stale: they were built against the previous versions and a")
println("run on the new ones discards them. Rebuild and verify before relying on them:")
# JULIA_NUM_PRECOMPILE_TASKS=1 is not optional here, and omitting it fails in a way
# that looks like a code problem rather than a build one: the workloads each initialise
# CUDA, several run at once on a many-core machine, and they exhaust the GPU. The
# reports then read "Out of GPU memory trying to allocate 7.406 MiB" -- an absurd
# figure that invites a hunt for a leak, when the cause is simply concurrency.
println("  CLIMACOMMS_DEVICE=CUDA JULIA_NUM_PRECOMPILE_TASKS=1 \\")
println("    julia --project=experiments/warmup \\")
println(
    "    -e 'using Pkg; Pkg.instantiate(; allow_autoprecomp=false); Pkg.precompile(timing=true)'",
)
println("  julia --project=experiments/warmup experiments/warmup/check_warmup.jl")
println("  julia --project=experiments/warmup experiments/warmup/use_warmup.jl")
