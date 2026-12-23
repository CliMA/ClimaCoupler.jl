# Load the warmup images, failing fast if this process cannot use them.
#
#     julia --project=experiments/warmup \
#       -e 'include("experiments/warmup/use_warmup.jl"); include("experiments/CMIP/run_simulation.jl")' \
#       -- --config_file <your config>.yml
#
# `using CMIPWarmup` on an unusable image does not fail: Julia quietly rebuilds, which
# runs every workload again and costs ~95 min. The run then proceeds as if nothing
# happened, so the cost shows up only as a launch that was supposed to be fast and
# wasn't. `Base.isprecompiled` asks the question up front -- it loads nothing and
# evaluates against *this* process's cache flags and depot, which is the only place the
# answer exists.
#
# `check_warmup.jl` cannot cover this. It runs after a build, where the flags, depot and
# node of the eventual consumer are all still unknown.
#
# Set `WARMUP_ALLOW_REBUILD=1` to downgrade the error to a warning and rebuild anyway.

const WARMUP_PACKAGES = [
    "AtmosWarmupSetup",
    "AtmosWarmupExplicit",
    "AtmosWarmupStep",
    "OceanWarmup",
    "LandWarmup",
    "SeaIceWarmup",
    "CMIPWarmup",
]

"""
    unusable_warmup_packages()

Return the warmup packages this process would have to rebuild, as `(name, reason)` pairs.
Empty means every image is usable as-is.
"""
function unusable_warmup_packages()
    problems = Tuple{String, String}[]
    for pkg in WARMUP_PACKAGES
        id = Base.identify_package(pkg)
        if isnothing(id)
            push!(problems, (pkg, "not in the active project ($(Base.active_project()))"))
        elseif !Base.isprecompiled(id)
            push!(problems, (pkg, "no usable image for this process"))
        end
    end
    return problems
end

let problems = unusable_warmup_packages()
    if !isempty(problems)
        # The cache flags are the cause people hit most, and the least visible, so print
        # them: they are a property of the command line, not of anything on disk.
        flags = Base.CacheFlags()
        lines = ["The warmup images cannot be used by this process:"]
        for (pkg, why) in problems
            push!(lines, "  - $pkg: $why")
        end
        append!(
            lines,
            [
                "",
                "Loading them anyway would silently rebuild (~95 min) and then run normally,",
                "so this is an error rather than a warning.",
                "",
                "This process: $flags",
                "Images are built with check_bounds=0, so `--check-bounds=yes` rejects them.",
                "Every CMIP job in .buildkite/pipeline.yml passes it; this run must not.",
                "",
                "Other causes, in the order they are worth checking:",
                "  - config or package drift since the build",
                "      julia --project=experiments/CMIP experiments/warmup/check_config_drift.jl",
                "      julia --project=experiments/CMIP experiments/warmup/check_version_drift.jl",
                "  - a depot built for a different node class (see 'Where the images can run'",
                "    in experiments/warmup/README.md, and experiments/warmup/depot_key.sh)",
                "  - no build yet in DEPOT_PATH[1] ($(DEPOT_PATH[1]))",
                "",
                "Set WARMUP_ALLOW_REBUILD=1 to proceed and pay for the rebuild.",
            ],
        )
        message = join(lines, "\n")
        if get(ENV, "WARMUP_ALLOW_REBUILD", "") == "1"
            @warn message
        else
            error(message)
        end
    end
end

using CMIPWarmup
