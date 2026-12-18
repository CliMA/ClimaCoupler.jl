"""
    Utilities

This module contains functions, objects, and constants used by various
modules in the coupler.
"""
module Utilities

import ClimaComms
import ClimaCore as CC
import Dates
import Logging
import ClimaUtilities.OutputPathGenerator: generate_output_path

export get_device,
    get_comms_context,
    show_memory_usage,
    setup_output_dirs,
    time_to_seconds,
    parse_date,
    format_start_date,
    integral,
    create_boundary_space,
    diagnostics_global_attribs,
    @timed_log

"""
    get_device(config_dict)

Returns the device on which the model is being run

# Arguments
- `config_dict`: dictionary containing a "device" flag which decides which device to run on
"""
function get_device(config_dict)
    if config_dict["device"] == "auto"
        return ClimaComms.device()
    elseif config_dict["device"] == "CUDADevice"
        return ClimaComms.CUDADevice()
    elseif config_dict["device"] == "CPUMultiThreaded" || Threads.nthreads() > 1
        return ClimaComms.CPUMultiThreaded()
    else
        return ClimaComms.CPUSingleThreaded()
    end
end


"""
    get_comms_context(config_dict)

Sets up the appropriate ClimaComms context for the device the model is to be run on,
choosing from the following options:
    - CPU single threaded
    - CPU with MPI
    - GPU

If no device is passed to `ClimaComms.context()` then `ClimaComms` automatically
selects the device from which this code is called.

# Arguments
`config_dict`: dictionary containing a "device" flag which decides which device context is needed
"""
function get_comms_context(config_dict)
    device = get_device(config_dict)
    comms_ctx = ClimaComms.context(device)
    ClimaComms.init(comms_ctx)

    if pkgversion(ClimaComms) < v"0.6.6"
        # For older versions of ClimaComms, we have to manually ensure that logging only
        # happens on the root process when using multiple processes
        ClimaComms.iamroot(comms_ctx) || Logging.disable_logging(Logging.AboveMaxLevel)
    end

    if comms_ctx isa ClimaComms.SingletonCommsContext
        @info "Setting up single-process ClimaCoupler run on device: $(nameof(typeof(device)))."
    else
        @info "Setting up distributed ClimaCoupler run on " nprocs =
            ClimaComms.nprocs(comms_ctx) device = "$(nameof(typeof(device)))"
    end

    return comms_ctx
end

"""
    format_duration(seconds)

Return `seconds` as a short human-readable string: milliseconds below one
second, seconds below one minute, otherwise minutes and seconds.
"""
function format_duration(seconds::Real)
    seconds < 1 && return string(round(seconds * 1e3, digits = 1), " ms")
    seconds < 60 && return string(round(seconds, digits = 2), " s")
    minutes = floor(Int, seconds / 60)
    return string(minutes, " min ", round(seconds - 60 * minutes, digits = 1), " s")
end

"""
    device_sync()

Wait for any work queued on the default device to finish. A no-op on CPU.
"""
device_sync() = ClimaComms.sync(Returns(nothing), ClimaComms.device())

"""
    @timed_log "message" expr

Evaluate `expr` and return its value, logging `message` with the wall time,
the allocated memory, and the time spent compiling during the evaluation, e.g.
`"Initialized atmosphere simulation (41.3 s, 1.2 GiB, compile 37.9 s)"`.

The device is synchronized before the clock stops, so that work queued on a
GPU is counted against the expression that queued it rather than against a
later one. Logging is already restricted to the root process by ClimaComms.

The value is returned so the macro can wrap the right-hand side of an
assignment: `atmos_sim = @timed_log "Initialized atmosphere" make_atmos()`.
"""
macro timed_log(message, ex)
    quote
        # Base.@timed only reports compile time on Julia 1.11 and later, so it
        # is measured here. The counter keeps its value once tracking is off.
        Base.cumulative_compile_timing(true)
        local compile_before = Base.cumulative_compile_time_ns()
        local stats = try
            @timed begin
                local value = $(esc(ex))
                device_sync()
                value
            end
        finally
            Base.cumulative_compile_timing(false)
        end
        local compile_seconds =
            (Base.cumulative_compile_time_ns()[1] - compile_before[1]) / 1e9
        @info string(
            $(esc(message)),
            " (",
            format_duration(stats.time),
            ", ",
            Base.format_bytes(stats.gcstats.allocd),
            ", compile ",
            format_duration(compile_seconds),
            ")",
        )
        stats.value
    end
end

"""
    show_memory_usage()

Display and return the maximum resident set size (RSS) memory footprint on the
CPU of this process since it began.
"""
function show_memory_usage()
    cpu_max_rss_GB = ""
    cpu_max_rss_GB = string(round(Sys.maxrss() / 1e9, digits = 3)) * " GiB"
    @info "Memory in use: $(cpu_max_rss_GB)"
    return cpu_max_rss_GB
end

"""
    setup_output_dirs(output_dir_root = pwd(),
        artifacts_dir = joinpath(output_dir, "artifacts"),
        checkpoints_dir = joinpath(output_dir, "checkpoints"),
        regrid_dir = nothing,
        comms_ctx,
    )

Create output directories for the experiment. If `comms_ctx` is provided,
only the root process will create the directories.
By default, the artifacts and checkpoints directories are created inside the
root output directory with the names `artifacts/` and `checkpoints/`.
The regrid directory is by default created as a temporary directory inside the
root output directory and is automatically deleted when the process exits.

`ClimaUtilities.OutputPathGenerator` is used so that simulations can be re-run and re-started.
The output path looks like:
```
coupler_output_dir_amip/
├── checkpoints
│       └── checkpoints for the various models
├── artifacts
│       └── plots produced by the postporcessing step
├── regrid_tmp_<random_tempdir>/
│       └── temporary files used for regridding
├── output_0000/
│   ├── atmos/
│   │   └── output of the atmos model
│   └── ocean/
│       └── output of the ocean model
├── output_0001/
│   └── ... component model outputs in their folders ...
├── output_0002/
│   └── ... component model outputs in their folders ...
└── output_active -> output_0002/
```

# Arguments
- `output_dir::String`: The directory where the output files will be stored.
        Default is the current directory.
- `artifacts_dir::String`: The directory where plots (from postprocessing and conservation checks) will be stored.
        Default is `output_dir/artifacts/`.
- `checkpoint_dir::String`: The directory where the checkpoint files will be stored.
        Default is `output_dir/checkpoints/`.
- `regrid_dir::String`: The directory where the regridded files will be stored.
        Default is `output_dir/regrid_tmp_<random_tempdir>/`.
- `comms_ctx::Union{Nothing, ClimaComms.AbstractCommsContext}`: The communicator context.
        If provided, only the root process will create the directories.

# Returns
- A NamedTuple with the paths to output directories for each component and the coupler,
as well as paths toartifacts, regrid, and checkpoints directories.
"""
function setup_output_dirs(;
    output_dir_root = pwd(),
    artifacts_dir = joinpath(output_dir_root, "artifacts"),
    checkpoints_dir = joinpath(output_dir_root, "checkpoints"),
    regrid_dir = nothing,
    comms_ctx,
)
    output_dir_root = generate_output_path(output_dir_root, context = comms_ctx)

    # Make component-specific output directories, and one for the coupler
    atmos_output_dir = joinpath(output_dir_root, "clima_atmos")
    land_output_dir = joinpath(output_dir_root, "clima_land")
    ocean_output_dir = joinpath(output_dir_root, "clima_ocean")
    ice_output_dir = joinpath(output_dir_root, "clima_seaice")
    coupler_output_dir = joinpath(output_dir_root, "clima_coupler")

    if ClimaComms.iamroot(comms_ctx)
        mkpath(atmos_output_dir)
        mkpath(land_output_dir)
        mkpath(ocean_output_dir)
        mkpath(ice_output_dir)
        mkpath(coupler_output_dir)

        mkpath(artifacts_dir)
        mkpath(checkpoints_dir)
        # If no regrid_dir is provided, create a temporary directory
        # Note this must be done on the root process because `mktempdir` chooses a random name
        regrid_dir =
            isnothing(regrid_dir) ? mktempdir(; prefix = "regrid_tmp_") : mkpath(regrid_dir)
    end
    regrid_dir = ClimaComms.bcast(comms_ctx, regrid_dir)

    @info "Output directories $(output_dir_root)"
    @info "Coupler artifacts directory $(artifacts_dir)"
    @info "Coupler checkpoint directory $(checkpoints_dir)"
    return (;
        output_dir_root,
        atmos_output_dir,
        land_output_dir,
        ocean_output_dir,
        ice_output_dir,
        coupler_output_dir,
        artifacts_dir,
        regrid_dir,
        checkpoints_dir,
    )
end

"""
    time_to_seconds(s::String)

Convert a string to seconds. The string should be in the format `numberunit`, where `unit` is one of `secs`, `mins`, `hours`, or `days`.

# Arguments
- `s::String`: The string to convert to seconds.

# Returns
- The number of seconds represented by the string.
"""
function time_to_seconds(s::String)
    factor = Dict("secs" => 1, "mins" => 60, "hours" => 60 * 60, "days" => 60 * 60 * 24)
    s == "Inf" && return Inf
    if count(occursin.(keys(factor), Ref(s))) != 1
        error("Bad format for flag $s. Examples: [`10secs`, `20mins`, `30hours`, `40days`]")
    end
    for match in keys(factor)
        occursin(match, s) || continue
        return parse(Float64, first(split(s, match))) * factor[match]
    end
    error("Uncaught case in computing time from given string.")
end

"""
    parse_date(date_str)

Parse a date string into a `Dates.DateTime`. Supported formats match ClimaAtmos:

  - `yyyymmdd` (interpreted as 00:00 UTC)
  - `yyyymmdd-HHMM`
"""
function parse_date(date_str::AbstractString)
    date_format_mapping = Dict(
        r"^\d{8}$" => Dates.dateformat"yyyymmdd",
        r"^\d{8}-\d{4}$" => Dates.dateformat"yyyymmdd-HHMM",
    )
    for (pattern, format) in date_format_mapping
        !isnothing(match(pattern, date_str)) && return Dates.DateTime(date_str, format)
    end
    error(
        "Date string $date_str does not match any of the allowed formats: yyyymmdd or yyyymmdd-HHMM",
    )
end
parse_date(dt::Dates.DateTime) = dt

"""
    format_start_date(dt)

Format a `Dates.DateTime` for coupler/`start_date` config strings.
Uses `yyyymmdd` at midnight and `yyyymmdd-HHMM` otherwise, matching [`parse_date`](@ref).
"""
function format_start_date(dt::Dates.DateTime)
    if Dates.hour(dt) == 0 && Dates.minute(dt) == 0
        return Dates.format(dt, Dates.dateformat"yyyymmdd")
    else
        return Dates.format(dt, Dates.dateformat"yyyymmdd-HHMM")
    end
end

"""
    diagnostics_global_attribs(start_date)

Build a dictionary of global (file-level) attributes to attach to the diagnostic
NetCDF files produced by the coupler. These are passed to the `global_attribs`
keyword of `ClimaDiagnostics.Writers.NetCDFWriter` and stored as metadata in
every NetCDF file, which is useful when visualizing or sharing output.

Always includes the simulation `start_date`. When running on Buildkite, also
includes the build number (the "model run number") read from the
`BUILDKITE_BUILD_NUMBER` environment variable; this is omitted on local runs
where that variable is not set.

Also includes the git commit hash of the code being run, read from the
`BUILDKITE_COMMIT` environment variable on Buildkite or, on local runs, from
`git rev-parse HEAD`. It is omitted if neither source is available (e.g. when
the working directory is not a git repository).

The returned dictionary maps `String` keys to `String` values, as required by
`NetCDFWriter`.
"""
function diagnostics_global_attribs(start_date)
    attribs = Dict{String, String}("start_date" => string(start_date))
    build_number = get(ENV, "BUILDKITE_BUILD_NUMBER", "")
    isempty(build_number) || (attribs["buildkite_build_number"] = build_number)
    commit_hash = get(ENV, "BUILDKITE_COMMIT", "")
    if isempty(commit_hash)
        # Fall back to querying git directly on local runs
        commit_hash = try
            readchomp(`git rev-parse HEAD`)
        catch
            ""
        end
    end
    isempty(commit_hash) || (attribs["commit_hash"] = commit_hash)
    return attribs
end

"""
    integral(field)

Return the integral (a scalar) for `field` along its spatial dimensions.
"""
function integral(field::CC.Fields.Field)
    if axes(field) isa CC.Spaces.SpectralElementSpace2D
        # ClimaCore #1578, if field comes from Fields.level
        # TODO: This should be fixed in ClimaCore
        rad_grid = CC.Spaces.grid(axes(field))
        if rad_grid isa CC.Grids.LevelGrid
            if rad_grid.level isa CC.Utilities.PlusHalf
                # FaceSpace
                return sum(field ./ CC.Fields.Δz_field(field) .* 2)
            else
                # Center
                return sum(field ./ CC.Fields.Δz_field(field))
            end
        else
            return sum(field)
        end
    else
        return sum(field)
    end
end

function integral(field::AbstractArray)
    return sum(field)
end

"""
    local_integral!(dest, field)

Write the integral of `field` over the part of the domain owned by this process
into `dest`, a one-element array on the same device as `field`. The quadrature
weights are the same as in [`integral`](@ref).

Unlike [`integral`](@ref), the result stays on the device and is not reduced
across processes, so on a GPU this queues kernels without waiting for them.
Follow with `ClimaComms.allreduce!` for the global integral on more than one
process.

`field` is overwritten with the weighted integrand.
"""
function local_integral!(dest, field::CC.Fields.Field)
    FT = eltype(field)
    WJ = CC.Fields.local_geometry_field(axes(field)).WJ
    grid = CC.Spaces.grid(axes(field))
    # Level spaces carry the 3D Jacobian, so divide out Δz as `integral` does
    # (ClimaCore #1578).
    if axes(field) isa CC.Spaces.SpectralElementSpace2D && grid isa CC.Grids.LevelGrid
        scale = grid.level isa CC.Utilities.PlusHalf ? FT(2) : FT(1)
        Δz = CC.Fields.Δz_field(field)
        @. field *= WJ / Δz * scale
    else
        @. field *= WJ
    end
    data = parent(field)
    sum!(reshape(dest, ntuple(_ -> 1, ndims(data))), data)
    return dest
end

"""
    _column_boundary_space(::Type{FT}, latlon, comms_ctx) where {FT}

Create a `PointSpace` with lat/long coordinates for use as a single-column
boundary space. Constructs a minimal extruded domain with `LatPoint`/`LongPoint`
intervals centered at the given coordinates, then extracts the top face level
as a `PointSpace`.

The resulting `PointSpace` has `LatLongZPoint` coordinates (with `.lat`, `.long`,
and `.z`), so `SpaceVaryingInput`, `TimeVaryingInput`, insolation calculations,
and coordinate-dependent physics all work correctly.

# Arguments
- `FT`: floating-point type
- `latlon`: tuple of `(latitude, longitude)` in degrees
- `comms_ctx`: ClimaComms context
"""
function _column_boundary_space(::Type{FT}, latlon, comms_ctx) where {FT}
    lat, long = FT.(latlon)
    device = ClimaComms.device(comms_ctx)

    # Build a small non-degenerate horizontal domain centered at (lat, long).
    # GL{1} gives 1 quadrature point per element, located at the interval center.
    offset = FT(0.2)
    domain_x = CC.Domains.IntervalDomain(
        CC.Geometry.LatPoint(lat - offset),
        CC.Geometry.LatPoint(lat + offset);
        boundary_names = (:north, :south),
    )
    domain_y = CC.Domains.IntervalDomain(
        CC.Geometry.LongPoint(long - offset),
        CC.Geometry.LongPoint(long + offset);
        boundary_names = (:west, :east),
    )
    plane = CC.Domains.RectangleDomain(domain_x, domain_y)
    mesh = CC.Meshes.RectilinearMesh(plane, 1, 1)
    topology = CC.Topologies.Topology2D(comms_ctx, mesh)
    quad = CC.Spaces.Quadratures.GL{1}()
    hspace = CC.Spaces.SpectralElementSpace2D(topology, quad)

    # Minimal vertical domain
    z_sfc = FT(0)
    vertdomain = CC.Domains.IntervalDomain(
        CC.Geometry.ZPoint(z_sfc - FT(1)),
        CC.Geometry.ZPoint(z_sfc);
        boundary_names = (:bottom, :top),
    )
    vertmesh = CC.Meshes.IntervalMesh(vertdomain; nelems = 2)
    vert_center_space = CC.Spaces.CenterFiniteDifferenceSpace(device, vertmesh)
    center_extruded = CC.Spaces.ExtrudedFiniteDifferenceSpace(hspace, vert_center_space)

    # Extract the top face level as a PointSpace.
    # level(FaceFiniteDifferenceSpace, PlusHalf) → PointSpace
    face_extruded = CC.Spaces.face_space(center_extruded)
    face_column = CC.Spaces.column(face_extruded, 1, 1, 1)
    point_space = CC.Spaces.level(face_column, CC.Utilities.half)

    return point_space
end

"""
    create_boundary_space(::Type{FT}, domain_type, atmos_sim, comms_ctx; column_latlon = nothing)

Construct the 2D boundary space used for coupler field exchange.

The boundary space is typically the atmosphere's surface space. If
`domain_type == "column"`, we use a `PointSpace` with lat/long coordinates.

# Arguments
- `FT`: floating-point type
- `domain_type`: `"global"` or `"column"`
- `atmos_sim`: atmosphere simulation providing the surface space
- `comms_ctx`: ClimaComms context
- `column_latlon`: `(lat, lon)` tuple, required when `domain_type == "column"`
"""
function create_boundary_space(
    ::Type{FT},
    domain_type,
    atmos_sim,
    comms_ctx;
    column_latlon = nothing,
) where {FT}
    if domain_type == "column"
        return _column_boundary_space(FT, column_latlon, comms_ctx)
    else
        return CC.Spaces.horizontal_space(atmos_sim.domain.face_space)
    end
end

"""
    init_dss_buffer(field::CC.Fields.Field)
    init_dss_buffer(field_object::Union{CC.Fields.FieldVector, NamedTuple})

Initialize a DSS buffer for the given Field or FieldVector object. DSS only
applies to spectral-element (horizontal) spaces. If the object is defined on a
space with no horizontal spectral-element direction (a `PointSpace` or a column
`FiniteDifferenceSpace`), return `nothing`.
"""
function init_dss_buffer(field::CC.Fields.Field)
    space = axes(field)
    if space isa CC.Spaces.PointSpace || space isa CC.Spaces.AbstractFiniteDifferenceSpace
        return nothing
    else
        return CC.Spaces.create_dss_buffer(field)
    end
end
function init_dss_buffer(field_object::Union{CC.Fields.FieldVector, NamedTuple})
    buffers = map(
        key -> init_dss_buffer(getproperty(field_object, key)),
        propertynames(field_object),
    )
    all(isnothing, buffers) && return nothing
    return NamedTuple{propertynames(field_object)}(buffers)
end

"""
    apply_dss!(field::Union{CC.Fields.Field, CC.Fields.FieldVector}, buffer)

Apply DSS to the given Field or FieldVector object.
If the object is defined on a `PointSpace`, return `nothing`.
"""
function apply_dss!(field::Union{CC.Fields.Field, CC.Fields.FieldVector}, buffer)
    if isnothing(buffer)
        return nothing
    else
        return CC.Spaces.weighted_dss!(field, buffer)
    end
end

end # module
