# Check that a warmup build produced usable images.
#
#     julia --project=experiments/warmup experiments/warmup/check_warmup.jl
#
# Exits non-zero on failures `Pkg.precompile()` does not report: a workload that threw, a
# failed link (an oversized image leaves a stale one behind) or an image below `MIN_MIB`.

using TOML

const PACKAGES = [
    "AtmosWarmupSetup",
    "AtmosWarmupExplicit",
    "AtmosWarmupStep",
    "OceanWarmup",
    "LandWarmup",
    "SeaIceWarmup",
    "CMIPWarmup",
]

# Minimum image size per package, loose enough to survive version drift. Packages high in
# the DAG cache only their increment, so their floors are small.
const MIN_MIB = Dict(
    "AtmosWarmupSetup" => 300,
    "AtmosWarmupExplicit" => 150,
    "AtmosWarmupStep" => 150,
    "OceanWarmup" => 200,
    "LandWarmup" => 200,
    "SeaIceWarmup" => 25,
    "CMIPWarmup" => 75,
)

"""
    image_for(pkg)

Return `(image, candidates, reasons)`: the package image the *active* project would load
for `pkg` or `nothing`, every image on disk for that package, and -- when none is usable
-- Julia's own reasons for rejecting them.

Resolve through the package's identity rather than scanning the depot by modification
time. Several environments can share one depot -- the "build once, run many" layout in
the README does exactly that -- and they write their images into the same directory, so
the newest `.so` there is frequently another project's. Picking by mtime reported a
different environment's image sizes, which is the one number this script exists to check.

`find_all_in_cache_path` narrows to this package and `stale_cachefile` judges each entry
against the active project, which is the same question `Base.isprecompiled` answers for
the `fresh` column. Its `reasons` distinguish the cases that look alike from outside:
"different source file path" is another project's image, while a dependency or source
change is our own image gone stale.
"""
function image_for(pkg)
    id = Base.identify_package(pkg)
    id === nothing && return (nothing, String[], String[])
    src = Base.locate_package(id)
    src === nothing && return (nothing, String[], String[])
    candidates = Base.find_all_in_cache_path(id)
    why = String[]
    for ji in candidates
        reasons = Dict{String, Int}()
        if Base.stale_cachefile(src, ji; reasons) === true
            append!(why, keys(reasons))
            continue
        end
        so = replace(ji, r"\.ji$" => ".so")
        isfile(so) && return (so, candidates, String[])
    end
    return (nothing, candidates, unique(why))
end

"""
    report_fields(path)

Parse a `workload_report.txt` into a `key => value` dict. Missing file yields an empty
dict, which the caller reports as a failure.
"""
function report_fields(path)
    fields = Dict{String, String}()
    isfile(path) || return fields
    for line in eachline(path)
        parts = split(line, " = "; limit = 2)
        length(parts) == 2 && (fields[strip(parts[1])] = strip(parts[2]))
    end
    return fields
end

"""
    is_usable(pkg)

Whether Julia would load `pkg` from its image instead of recompiling it.

This asks Julia rather than comparing modification times. `include_dependency` tracks
file *contents*, so rewriting a file without changing it -- a rebase, a checkout --
leaves the image valid, and an mtime comparison would report a false stale and send
someone into a needless rebuild. It also covers dependencies an mtime walk misses,
such as the parameter files `depend_on_config` registers.
"""
function is_usable(pkg)
    project = joinpath(@__DIR__, pkg, "Project.toml")
    isfile(project) || return false
    uuid = get(TOML.parsefile(project), "uuid", nothing)
    uuid === nothing && return false
    return Base.isprecompiled(Base.PkgId(Base.UUID(uuid), pkg))
end

failures = String[]
println(
    rpad("package", 24),
    rpad("image", 12),
    rpad("fresh", 8),
    rpad("device", 12),
    "workload",
)
println("-"^80)
for pkg in PACKAGES
    so, candidates, why = image_for(pkg)
    fields = report_fields(joinpath(@__DIR__, pkg, "workload_report.txt"))
    status = get(fields, "status", "(no report)")
    device = get(fields, "device", "(no report)")
    if so === nothing
        foreign = "different source file path" in why
        label = isempty(candidates) ? "MISSING" : (foreign ? "OTHER ENV" : "UNUSABLE")
        println(rpad(pkg, 24), rpad(label, 12), rpad("-", 8), rpad(device, 12), status)
        push!(
            failures,
            isempty(candidates) ?
            "$pkg: no image (did the link fail? check for `out of range`)" :
            "$pkg: $(length(candidates)) image(s) on disk, none loadable here " *
            "($(join(sort(why), "; ")))",
        )
        continue
    end
    mib = round(filesize(so) / 2^20, digits = 0)
    # A stale image means the link failed after the workload ran: the old image survives.
    fresh = is_usable(pkg)
    floor_mib = get(MIN_MIB, pkg, 0)
    big_enough = mib >= floor_mib
    println(
        rpad(pkg, 24),
        rpad("$(Int(mib)) MiB", 12),
        rpad(fresh ? "yes" : "STALE", 8),
        rpad(device, 12),
        status,
    )
    fresh || push!(failures, "$pkg: Julia would recompile this -- the link likely failed")
    big_enough || push!(
        failures,
        "$pkg: image is $(Int(mib)) MiB, under the $(floor_mib) MiB floor -- the workload " *
        "ran but cached little or nothing (check PrecompileTools >= 1.3)",
    )
    status == "ok" || push!(failures, "$pkg: workload did not succeed -- status = $status")
    # A CPU build is the quietest way to get useless images: every check above passes,
    # the images are a plausible size, and a production run on a GPU then recompiles
    # everything. `Pkg.add` or an `instantiate` that precompiles without
    # `CLIMACOMMS_DEVICE=CUDA` reaches here, so test the device the workload actually ran
    # on rather than trusting the caller to have set it.
    device == "CUDA" || push!(
        failures,
        "$pkg: workload ran on device = $device, not CUDA -- the image holds CPU code " *
        "and a GPU run would recompile it all (rebuild with CLIMACOMMS_DEVICE=CUDA)",
    )
end

println()
if isempty(failures)
    println("All warmup packages usable.")
else
    println("UNUSABLE ($(length(failures))):")
    foreach(f -> println("  - ", f), failures)
    println(
        "\nA failure low in the DAG makes the packages above it re-cache its content, which",
    )
    println("can push them over the 2 GiB limit. Fix the lowest failure first and rebuild.")
    exit(1)
end
