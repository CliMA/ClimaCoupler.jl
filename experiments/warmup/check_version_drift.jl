# Check the warmup environment against experiments/CMIP.
#
#     julia --project=experiments/CMIP experiments/warmup/check_version_drift.jl
#     julia --project=experiments/CMIP experiments/warmup/check_version_drift.jl --strict
#
# The warmup images are only used by a run whose packages resolve to the versions they
# were built against: Julia validates a package image against its dependencies, so a
# single changed version silently discards the lot and the run recompiles from scratch.
# This script reports whether that has happened.
#
# It does not fail on drift by default. The warmup environment is *pinned* to a known
# experiments/CMIP manifest and re-synced on the monthly sprint-review cadence, not on
# every bump: CMIP's manifest moves whenever CompatHelper or a feature PR lands, and
# failing here would turn every unrelated PR red until somebody re-seeded the warmup.
# Pinning also buys insulation -- on 2026-12-22 CMIP picked up ConservativeRegridding
# 0.2.24, whose Oceananigans extension collides with Oceananigans' own and cannot be
# precompiled at all; a pinned warmup is unaffected until someone chooses to move.
#
# So: drift is reported loudly and exits 0, and `--strict` (or `WARMUP_STRICT_SYNC=1`)
# turns it into a failure. Use `--strict` at the sprint review, where re-syncing is the
# business at hand. Genuine errors -- a missing manifest, a violated version floor, a
# manifest edited by hand without re-recording the pin -- always exit non-zero.

using TOML
using SHA
using Dates

const REPO = normpath(joinpath(@__DIR__, "..", ".."))
const MANIFEST = "Manifest-v$(VERSION.major).$(VERSION.minor).toml"
const PIN = joinpath(REPO, "experiments", "warmup", "pin.toml")

const STRICT = ("--strict" in ARGS) || get(ENV, "WARMUP_STRICT_SYNC", "") == "1"

# How long a pin may stand before the report calls it overdue. The cadence is monthly;
# the slack covers a sprint review that slips a week.
const CADENCE_DAYS = 45

# Packages allowed to differ, with the reason. Only build-time tooling belongs here.
const ALLOWED =
    Dict("PrecompileTools" => "a build-time tool that does not appear in the cached code")

"Minimum version of each listed package, checked in both environments."
const FLOORS = Dict("PrecompileTools" => (VERSION >= v"1.12" ? v"1.3" : v"0"))

"""
    versions(path)

Return a `Dict` of package name => version string for the manifest at `path`.
"""
function versions(path)
    deps = get(TOML.parsefile(path), "deps", Dict{String, Any}())
    out = Dict{String, String}()
    for (name, entries) in deps, entry in entries
        haskey(entry, "version") && (out[name] = entry["version"])
    end
    out
end

"""
    is_stdlib(name)

Whether `name` ships with Julia. A standard library's manifest entry records whatever
Julia resolved the environment, so two manifests written by different patch releases
disagree on `OpenBLAS_jll`, `p7zip_jll` and friends while nothing differs at run time:
both environments load the running Julia's copy. Comparing those entries reports drift
that cannot affect whether an image is used.

Skipping them hides the one thing about a patch release that *does* matter, so
`julia_version` is compared separately below.
"""
is_stdlib(name) = isdir(joinpath(Sys.STDLIB, name))

"""
    manifest_julia(path)

The Julia that last resolved the manifest at `path`, or `nothing` if it is unrecorded.

This is not a package version, and it is not covered by the comparison below: the
stdlib entries that would reveal it are filtered out as noise, correctly, because
nothing differs at run time. Images are another matter. A `.ji`/`.so` is keyed to the
exact Julia build that wrote it, so a warmup built under one patch release is rejected
whole by a run on another -- no error, just every image silently unused, which is the
failure this whole environment exists to prevent.
"""
manifest_julia(path) = get(TOML.parsefile(path), "julia_version", nothing)

"Hex SHA-256 of a file, used to tell 'CMIP has moved' from 'someone edited a manifest'."
manifest_hash(path) = bytes2hex(open(sha256, path))

const RUN_MANIFEST = joinpath(REPO, "experiments", "CMIP", MANIFEST)
const WARM_MANIFEST = joinpath(REPO, "experiments", "warmup", MANIFEST)

for p in (RUN_MANIFEST, WARM_MANIFEST)
    isfile(p) || (println("missing manifest: ", p); exit(1))
end

run_julia, warm_julia = manifest_julia(RUN_MANIFEST), manifest_julia(WARM_MANIFEST)
julia_differs = run_julia !== nothing && warm_julia !== nothing && run_julia != warm_julia

run_versions, warm_versions = versions(RUN_MANIFEST), versions(WARM_MANIFEST)
shared = sort!(collect(intersect(keys(run_versions), keys(warm_versions))))

differing = [
    (n, run_versions[n], warm_versions[n]) for
    n in shared if run_versions[n] != warm_versions[n]
]
mismatched = filter(t -> !haskey(ALLOWED, first(t)) && !is_stdlib(first(t)), differing)

println("compared $(length(shared)) packages present in both environments")
julia_differs ||
    run_julia === nothing ||
    println("both manifests were resolved by Julia ", run_julia)
for (name, runv, warmv) in differing
    haskey(ALLOWED, name) || continue
    println("  allowed: ", name, " CMIP ", runv, ", warmup ", warmv)
    println("    ", ALLOWED[name])
end

# Floors are a correctness property of each environment on its own, not a sync question,
# so they fail whatever the pin says.
floor_failures = String[]
for (name, floor) in FLOORS,
    (env, vs) in (("experiments/CMIP", run_versions), ("warmup", warm_versions))

    haskey(vs, name) || continue
    if VersionNumber(vs[name]) < floor
        push!(floor_failures, "$env has $name $(vs[name]), below the $floor floor")
    end
end

# The pin records the experiments/CMIP manifest the warmup was last seeded from. It lets
# this script separate "CMIP has moved on, as expected between sprint reviews" from
# "these manifests disagree although CMIP has not moved", which means one of them was
# edited by hand and the images match neither.
pin = isfile(PIN) ? TOML.parsefile(PIN) : nothing
pinned_hash = pin === nothing ? nothing : get(pin, "cmip_manifest_sha256", nothing)
synced_on = pin === nothing ? nothing : get(pin, "synced_on", nothing)
current_hash = manifest_hash(RUN_MANIFEST)
cmip_moved = pinned_hash === nothing ? true : pinned_hash != current_hash

if pin === nothing
    println()
    println("No pin recorded at experiments/warmup/pin.toml.")
    println("The warmup environment must record the CMIP manifest it was seeded from.")
    println("Re-seed and record it with:")
    println("  julia --project=experiments/CMIP experiments/warmup/sync_warmup_env.jl")
    exit(1)
end

if synced_on !== nothing
    age = try
        Dates.value(Dates.today() - Date(string(synced_on)))
    catch
        nothing
    end
    if age !== nothing
        overdue = age > CADENCE_DAYS ? "  (overdue -- cadence is monthly)" : ""
        println(
            "pinned to the experiments/CMIP manifest of $synced_on, $age days ago$overdue",
        )
    end
end

status = 0

if !isempty(floor_failures)
    println()
    println("$(length(floor_failures)) version floor failure(s):")
    foreach(f -> println("  ", f), floor_failures)
    status = 1
end

if isempty(mismatched)
    println("Warmup and experiments/CMIP agree on every shared package version.")
    if cmip_moved
        # The manifest changed in a way that does not move any shared package version --
        # a comment, a new CMIP-only dependency, formatting. Record it so the pin stays
        # meaningful, but nothing is stale.
        println("The CMIP manifest has changed since the pin, but no shared version moved.")
        println(
            "Refresh the pin at your convenience: experiments/warmup/sync_warmup_env.jl",
        )
    end
elseif !cmip_moved
    println()
    println("$(length(mismatched)) version mismatch(es) although the CMIP manifest has")
    println("not changed since the pin. One of the two manifests was edited by hand, so")
    println("the warmup images match neither environment. This is an error, not drift:")
    for (name, runv, warmv) in mismatched
        println("  ", rpad(name, 28), "CMIP ", rpad(runv, 12), "warmup ", warmv)
    end
    status = 1
else
    println()
    println("experiments/CMIP has moved since the pin: $(length(mismatched)) shared")
    println("package version(s) differ. The warmup images will not be used by a run")
    println("there until the environment is re-synced and the images rebuilt.")
    for (name, runv, warmv) in mismatched
        println("  ", rpad(name, 28), "CMIP ", rpad(runv, 12), "warmup ", warmv)
    end
    println()
    println("Expected between sprint reviews; re-sync at the next one:")
    println("  julia --project=experiments/CMIP experiments/warmup/sync_warmup_env.jl")
    println("then rebuild the images and check them (see experiments/warmup/README.md).")
    if STRICT
        println()
        println("--strict: treating the pending re-sync as a failure.")
        status = 1
    end
end

if julia_differs
    println()
    println("The two environments were resolved by different Julia versions:")
    println("  experiments/CMIP  ", run_julia)
    println("  warmup            ", warm_julia)
    println("Precompiled images are keyed to the exact Julia build that wrote them, so")
    println("a run on $run_julia rejects every image this warmup built -- silently, and")
    println("whatever the package versions say. Re-seed *with the Julia CMIP uses*:")
    println(
        "  julia +$run_julia --project=experiments/CMIP experiments/warmup/sync_warmup_env.jl",
    )
    status = 1
end

exit(status)
