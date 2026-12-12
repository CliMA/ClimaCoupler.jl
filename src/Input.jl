"""
    Input

Module for parsing command-line arguments and configuration files.
"""
module Input

import ArgParse
import YAML
import Dates
import ClimaComms
import ClimaInitialConditions.ERA5
import ClimaUtilities.TimeManager: ITime
import ClimaUtilities.SpaceVaryingInputs: SpaceVaryingInput
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import ClimaCore as CC
import ClimaCoupler
import ..Checkpointer
import ..Interfacer
import ..TimeManager
import ..Utilities

export argparse_settings,
    parse_commandline,
    get_coupler_config_dict,
    atmos_default_config_dict,
    get_coupler_args,
    get_land_fraction,
    get_era5_filepaths

const MODE_NAME_DICT = Dict(
    "amip" => Interfacer.AMIPMode,
    "cmip" => Interfacer.CMIPMode,
    "slabplanet" => Interfacer.SlabplanetMode,
    "slabplanet_aqua" => Interfacer.SlabplanetAquaMode,
    "slabplanet_terra" => Interfacer.SlabplanetTerraMode,
    "subseasonal" => Interfacer.SubseasonalMode,
)

"""
    argparse_settings()

Create and return an `ArgParseSettings` object with all command-line arguments
for ClimaCoupler simulations. Each option should include an argument type,
a default value, and a brief help string including the valid values for this option.
"""
function argparse_settings()
    s = ArgParse.ArgParseSettings()
    ArgParse.@add_arg_table! s begin
        ### ClimaCoupler flags
        # Simulation-identifying information
        "--config_file"
        help = "A yaml file used to set the configuration of the coupled model [\"config/ci_configs/amip_default.yml\" (default)]"
        arg_type = String
        default = joinpath(pkgdir(ClimaCoupler), "config/ci_configs/amip_default.yml")
        "--job_id"
        help = "A unique identifier for this run, defaults to the config file name"
        arg_type = String
        default = nothing
        "--print_config_dict"
        help = "Boolean flag indicating whether to print the final configuration dictionary [`true` (default), `false`]"
        arg_type = Bool
        default = true
        "--mode_name"
        help = "Mode of coupled simulation. [`cmip`, `amip` (default), `subseasonal`, `slabplanet`, `slabplanet_aqua`, `slabplanet_terra`]"
        arg_type = String
        default = "amip"
        "--coupler_toml"
        help = "An optional list of paths to toml files used to overwrite the default model parameters."
        arg_type = Vector{String}
        default = String[]
        # Computational simulation setup information
        "--unique_seed"
        help = "Boolean flag indicating whether to set the random number seed to a unique value [`false` (default), `true`]"
        arg_type = Bool
        default = false
        "--FLOAT_TYPE"
        help = "Floating point precision  [`Float64` (default), `Float32`]"
        arg_type = String
        default = "Float64"
        "--device"
        help = "Device type to use [\"auto\" (default), \"CPUSingleThreaded\", \"CPUMultiThreaded\", \"CUDADevice\"]"
        arg_type = String
        default = "auto"
        # Time information
        "--use_itime"
        help = "Boolean flag indicating whether to use ITime (integer time) or not (will use Float64) [`true` (default), `false`]"
        arg_type = Bool
        default = true
        "--t_end"
        help = "End time of the simulation [\"800secs\"; allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        default = "800secs"
        "--t_start"
        help = "Start time of the simulation [\"0secs\" (default); allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        default = "0secs"
        "--start_date"
        help = "Start date of the simulation, in format \"YYYYMMDD\" or \"YYYYMMDD-HHMM\" [\"20000101\" (default)]"
        arg_type = String
        default = "20000101"
        "--dt_cpl"
        help = "Coupling time step in seconds [400 (default); allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        default = "400secs"
        "--dt"
        help = "Component model time step [allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        default = "400secs"
        "--step_concurrently"
        help = "Step the component models concurrently if possible"
        arg_type = Bool
        default = false
        "--overlap_slow_surfaces"
        help = "Run each ocean/sea ice step across the coupling steps it spans, so the atmosphere sees a lagged ocean (requires `step_concurrently`)"
        arg_type = Bool
        default = false
        "--dt_atmos"
        help = "Atmos simulation time step (alternative to `dt`; no default) [allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        "--dt_land"
        help = "Land simulation time step (alternative to `dt`; no default) [allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        "--dt_ocean"
        help = "Ocean simulation time step (alternative to `dt`; no default) [allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        "--dt_seaice"
        help = "Sea ice simulation time step (alternative to `dt`; no default) [allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Inf\"]"
        arg_type = String
        "--checkpoint_dt"
        help = "Time interval for checkpointing [\"90days\" (default)]"
        arg_type = String
        default = "90days"
        "--walltime_dt"
        help = "Time interval for walltime reporting [nothing (default): a tenth of the simulation length, at most 30 days and at least one coupling step; allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\", \"never\"]"
        arg_type = String
        default = nothing
        "--walltime_debug"
        help = "Boolean flag indicating whether to also report the walltime on every coupling step whose number is a power of two (1, 2, 4, 8, ...), in addition to the `walltime_dt` interval [`false` (default), `true`]"
        arg_type = Bool
        default = false
        # Space information
        "--h_elem"
        help = "Number of horizontal elements to use for the atmosphere horizontal space [16 (default)]"
        arg_type = Int
        default = 16
        "--nh_poly"
        help = "Polynomial order to use for the atmosphere horizontal space [3 (default)]"
        arg_type = Int
        default = 3
        # Restart information
        "--detect_restart_files"
        help = "Boolean flag indicating whether to automatically use restart files if available [`false` (default), `true`]"
        arg_type = Bool
        default = false
        "--restart_dir"
        help = "Directory containing restart files"
        arg_type = String
        default = nothing
        "--restart_t"
        help = "Time in seconds rounded to the nearest index to use at `t_start` for restarted simulation [nothing (default)]"
        arg_type = Int
        default = nothing
        "--restart_cache"
        help = "Boolean flag indicating whether to read the cache from the restart file if available [`true` (default), `false`]"
        arg_type = Bool
        default = true
        "--save_cache"
        help = "Boolean flag indicating whether to save the state and cache or only the state when checkpointing [`true` (default), `false`]"
        arg_type = Bool
        default = true
        # Diagnostics information
        "--use_coupler_diagnostics"
        help = "Boolean flag indicating whether to compute and output coupler diagnostics [`true` (default), `false`]"
        arg_type = Bool
        default = true
        "--coupler_diagnostics_period"
        help = "Time interval between coupler diagnostic outputs. If not set, the period is derived from the simulation duration. [allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\"]"
        arg_type = String
        default = nothing
        "--coupler_diagnostics_reduction"
        help = "Reduction mode for coupler diagnostic outputs. [`average` (default), `instantaneous`, `max`, `min`]"
        arg_type = String
        default = "average"
        # Physical simulation information
        "--evolving_ocean"
        help = "Boolean flag indicating whether to use a dynamic slab ocean model, as opposed to constant surface temperatures [`true` (default), `false`]"
        arg_type = Bool
        default = true
        # Conservation and RMSE check information
        "--energy_check"
        help = "Boolean flag indicating whether to check energy conservation [`false` (default), `true`]"
        arg_type = Bool
        default = false
        "--conservation_softfail"
        help = "Boolean flag indicating whether to soft fail on conservation errors [`false` (default), `true`]"
        arg_type = Bool
        default = false
        "--rmse_check"
        help = "Boolean flag indicating whether to check RMSE of some physical fields [`false` (default), `true`]"
        arg_type = Bool
        default = false
        # Output information
        "--coupler_output_dir"
        help = "Directory to save output files. Note that TempestRemap fails if interactive and paths are too long. [\"output\" (default)]"
        arg_type = String
        default = "output"
        # ClimaAtmos specific
        "--surface_setup"
        help = "Triggers ClimaAtmos into the coupled mode [`PrescribedSurface` (default), `DefaultMoninObukhov`]" # retained here for standalone Atmos benchmarks
        arg_type = String
        default = "PrescribedSurface"
        "--atmos_config_file"
        help = "An optional YAML file used to overwrite the default model parameters."
        arg_type = String
        default = nothing
        "--atmos_progress_interval"
        help = "Time interval for printing atmosphere progress information [\"never\" (default); allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\", \"never\"]"
        arg_type = String
        default = "never"
        "--albedo_model"
        help = "Type of albedo model. [`ConstantAlbedo`, `RegressionFunctionAlbedo`, `CouplerAlbedo` (default)]"
        arg_type = String
        default = "CouplerAlbedo"
        "--extra_atmos_diagnostics"
        help = "List of dictionaries containing information about additional atmosphere diagnostics to output [nothing (default)]"
        arg_type = Vector{Dict{Any, Any}}
        default = Dict{Any, Any}[]
        # ClimaLand specific
        "--land_model"
        help = "Land model to use. [`bucket` (default), `integrated`, `nothing`]"
        arg_type = String
        default = "bucket"
        "--use_land_diagnostics"
        help = "Boolean flag indicating whether to compute and output land model diagnostics [`true` (default), `false`]"
        arg_type = Bool
        default = true
        "--land_progress_interval"
        help = "Time interval for printing land progress information [\"never\" (default); allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\", \"never\"]"
        arg_type = String
        default = "never"
        "--land_diagnostics_period"
        help = "Time interval between land diagnostic outputs. ClimaLand only supports a fixed set of periods: [`1months` (default), `10days`, `1days`, `1hours`, `30mins`]"
        arg_type = String
        default = "1months"
        "--land_diagnostics_reduction"
        help = "Reduction type for land diagnostic outputs. [`average` (default), `instantaneous`, `max`, `min`]"
        arg_type = String
        default = "average"
        "--land_spun_up_ic"
        help = "Boolean flag to indicate whether to use integrated land initial conditions from spun up state [`true` (default), `false`]"
        arg_type = Bool
        default = false
        "--era5_land_psi_match_frac"
        help = "Blend weight in [0, 1] for bounded HTESSEL-to-vanGenuchten matric-potential matching of ERA5-Land soil moisture and canopy-water equilibration to root-zone soil pressure head [`0.0` (default)]"
        arg_type = Float64
        default = 0.0
        "--lai_source"
        help = "Source for leaf area index data. [`modis_monthly` (default), `modis_monthly_climatology`]"
        arg_type = String
        default = "modis_monthly"
        # BucketModel specific
        "--bucket_albedo_type"
        help = "Access bucket surface albedo information from data file. [`map_static` (default), `function`, `map_temporal`, `era5`]"
        arg_type = String
        default = "map_static" # to be replaced by land config file, when available
        "--bucket_initial_condition"
        help = "A file path for a NetCDF file (read documentation about requirements)"
        arg_type = String
        default = ""
        "--era5_initial_condition_dir"
        help = "Directory containing ERA5 initial condition files (subseasonal mode). Filenames inferred from start_date. Missing files are fetched from the Copernicus Climate Data Store by ClimaInitialConditions.jl. If unset, uses the wxquest_initial_conditions artifact when it has the date, otherwise the ClimaInitialConditions cache (CLIMA_INITIAL_CONDITIONS_CACHE_DIR or a Scratch.jl dir) [none (default)]"
        arg_type = String
        default = nothing
        # Ocean model specific
        "--ocean_model"
        help = "Ocean model to use. [`prescribed` (default), `oceananigans`, `slab`, `nothing`]"
        arg_type = String
        default = "prescribed"
        "--simple_ocean"
        help = "Boolean flag indicating whether to use a simpler ocean model setup with Oceananigans [`false` (default), `true`]"
        arg_type = Bool
        default = false
        "--ocean_grid"
        help = "Horizontal grid for Oceananigans ocean model. [`one_deg_tripolar` (default), `orca`]"
        arg_type = String
        default = "one_deg_tripolar"
        "--ocean_float_type"
        help = "Float type of the Oceananigans ocean model. [`Float64` (default), `Float32`]"
        arg_type = String
        default = "Float64"
        "--ocean_vertical_levels"
        help = "Number of vertical levels of the Oceananigans ocean model. [`60` (default)]"
        arg_type = Int
        default = 60
        "--use_intersection_grid"
        help = "Boolean flag indicating whether to use the atmosphere-ocean intersection (exchange) grid for surface fractions and ocean/sea-ice fluxes with Oceananigans. Automatically disabled for unsupported setups (column mode, distributed runs). [`true` (default), `false`]"
        arg_type = Bool
        default = true
        "--sst_adjustment"
        help = "Adjustment to add to prescribed SST after conversion to Kelvin (default: 0.0)"
        arg_type = Float64
        default = 0.0
        "--ocean_progress_interval"
        help = "Time interval for printing ocean progress information [\"never\" (default); allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\", \"never\"]"
        arg_type = String
        default = "never"
        "--ocean_diagnostic_interval"
        help = "Time interval between ocean surface diagnostic outputs [\"1days\" (default), allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\"]"
        arg_type = String
        default = "1days"
        "--ocean_3d_diagnostic_interval"
        help = "Time interval between 3D ocean diagnostic outputs [`ocean_diagnostic_interval` (default), same formats]"
        arg_type = String
        default = nothing
        "--ocean_diagnostic_mode"
        help = "Reduction mode for ocean diagnostic outputs. [`average` (default) uses `AveragedTimeInterval`, `instantaneous` uses `TimeInterval`]"
        arg_type = String
        default = "average"
        # Ice model specific
        "--ice_model"
        help = "Sea ice model to use. [`prescribed` (default), `clima_seaice`, `nothing`]"
        arg_type = String
        default = "prescribed"
        "--seaice_diagnostic_interval"
        help = "Time interval between sea-ice diagnostic outputs [\"1days\" (default), allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\"]"
        arg_type = String
        default = "1days"
        "--seaice_diagnostic_mode"
        help = "Reduction mode for sea-ice diagnostic outputs. [`average` (default) uses `AveragedTimeInterval`, `instantaneous` uses `TimeInterval`]"
        arg_type = String
        default = "average"
        "--seaice_progress_interval"
        help = "Time interval for printing sea-ice progress information [\"never\" (default); allowed formats: \"Nsecs\", \"Nmins\", \"Nhours\", \"Ndays\", \"Nmonths\", \"never\"]"
        arg_type = String
        default = "never"
        "--land_fraction_source"
        help = "Source for land fraction data. [`etopo` (default) uses ETOPO-derived landsea_mask artifact, `era5` uses ERA5 land fraction artifact]"
        arg_type = String
        default = "etopo"
        "--binary_area_fraction"
        help = "Boolean flag indicating whether to use binary (thresholded) area fractions for land and ice [`true` (default), `false`]. When true, land fraction > eps becomes 1, and ice fraction > 0.5 becomes 1."
        arg_type = Bool
        default = true
        # Single-column model (SCM) settings
        "--domain_type"
        help = "Domain type for the simulation. [`global` (default), `column`]"
        arg_type = String
        default = "global"
        "--column_latlon"
        help = "Latitude and longitude (degrees) for SCM column as [lat, lon]. Latitude should be in the range [-90, 90] and longitude should be in [-180, 180]. [[0.0, 0.0] (default)]"
        arg_type = Vector{Float64}
        default = [0.0, 0.0]
        "--scm_surface_type"
        help = "Select the surface type for SCM runs. [`ocean` (default), `land`, `sea_ice`]."
        arg_type = String
        default = "ocean"
    end
    return s
end

"""
    parse_commandline(settings)

Parse command-line arguments using the provided `ArgParseSettings` object.

# Arguments
- `settings`: An `ArgParse.ArgParseSettings` object containing the command-line arguments to parse

# Returns
- A dictionary of parsed command-line arguments
"""
parse_commandline(settings) = ArgParse.parse_args(ARGS, settings)

"""
    get_coupler_config_dict(config_file)

Read in the configuration file and job ID from the command line.
A dictionary is constructed from the input configuration file and returned.

Since the atmosphere model also uses a configuration file, we read in the atmosphere
configuration file specified in the coupler configuration file (if any), and overwrite
it with the coupler configuration.

The order of priority for overwriting configuration options from lowest to highest is:
    1. ClimaAtmos defaults
    2. ClimaCoupler defaults (defined in `Input.argparse_settings()`)
    3. Command line arguments provided to ClimaCoupler
    4. ClimaAtmos configuration file (if specified in coupler config file)
    5. ClimaCoupler configuration file

# Returns
- `config_dict`: A dictionary mapping configuration keys to the specified settings
"""
function get_coupler_config_dict(config_file)
    # Get the coupler default configuration dictionary, overwritten by any command line arguments
    # Typically the command line arguments are only `config_file` and `job_id`
    coupler_default_cli = parse_commandline(argparse_settings())

    # Extract the job ID from the command line arguments, or from the config file name if not provided
    job_id = coupler_default_cli["job_id"]
    coupler_default_cli["job_id"] =
        isnothing(job_id) ? splitext(basename(config_file))[1] : job_id

    # Load the coupler config file into a dictionary
    coupler_config_dict = YAML.load_file(config_file)

    # Get ClimaAtmos default configuration dictionary. If ClimaCouplerClimaAtmosExt is
    # not loaded or and the user has not defined `atmos_default_config_dict()`, an empty
    # dictionary will be returned and a warning will be issued.
    atmos_default = atmos_default_config_dict()
    atmos_config_file = merge(coupler_default_cli, coupler_config_dict)["atmos_config_file"]
    if isnothing(atmos_config_file)
        @info "Using Atmos default configuration"

        # Merge the atmos default config, coupler default config + command line inputs,
        #  and user-provided coupler config
        config_dict = merge(atmos_default, coupler_default_cli, coupler_config_dict)
    else
        @info "Using Atmos configuration from ClimaCoupler in $atmos_config_file"
        atmos_config_dict =
            YAML.load_file(joinpath(pkgdir(ClimaCoupler), atmos_config_file))

        # Merge the atmos default config, coupler default config + command line inputs,
        #  user-provided atmos config, and user-provided coupler config
        config_dict = merge(
            atmos_default,
            coupler_default_cli,
            atmos_config_dict,
            coupler_config_dict,
        )
    end

    # Select the correct timestep for each component model based on which are available
    parse_component_dts!(config_dict)
    update_t_start_for_restarts!(config_dict)

    return config_dict
end

"""
    atmos_default_config_dict(...)

Return a dictionary of default configuration options for the atmosphere model. The default
method is only defined when the ClimaCouplerClimaAtmosExt extension is loaded. If the extension
is not loaded, this fallback method throws a warning and returns an empty dictionary.
"""
function atmos_default_config_dict(_...)
    # this method uses varagrs so when ClimaCouplerClimaAtmosExt is loaded,
    # it will add a method that has no args, which is more specific that this method.
    @warn "Using an empty default atmos config dict. ClimaAtmos.jl is required to be loaded
    to use the default `atmos_default_config_dict()` method. Please make sure the extension
    is correctly loaded, or define `atmos_default_config_dict()`."
    return Dict()
end

"""
    update_t_start_for_restarts!(config_dict)

Update `t_start` in `config_dict` for restarts.

If the user specifies to restart via `detect_restart_files` but a restart time
`restart_t` isn't specified, the restart time is inferred from the checkpointed
files. Otherwise, the provided `restart_t` is used.

If the simulation is not restarting, the input `config_dict` is unchanged.
"""
function update_t_start_for_restarts!(config_dict)
    # Update t_start for restarts
    (; detect_restart_files, output_dir_root, restart_dir, restart_t) =
        get_coupler_args(config_dict)
    # Checkpoint directory is hardcoded and can be wrong if
    # Utilities.setup_output_dirs is updated
    checkpoints_dir = joinpath(output_dir_root, "checkpoints")
    if detect_restart_files
        isnothing(restart_t) &&
            (restart_t = Checkpointer.t_start_from_checkpoint(checkpoints_dir))
        isnothing(restart_dir) && (restart_dir = checkpoints_dir)
    end
    should_restart = !isnothing(restart_t) && !isnothing(restart_dir)
    if should_restart
        # We only support a round number of seconds
        isinteger(float(restart_t)) ||
            error("Cannot restart from a non integer number of seconds")
        restart_t_int = Int(float(restart_t))
        config_dict["t_start"] = "$(restart_t_int)secs"
    end
    return nothing
end

"""
    get_coupler_args(config_dict)

Extract the necessary arguments from the coupled configuration dictionary.

# Arguments
- `config_dict`: A dictionary mapping configuration keys to the specified settings

# Returns
- A NamedTuple of all arguments needed for the coupled simulation
"""
function get_coupler_args(config_dict::Dict)
    # Vector of TOML files containing model parameters
    # We need to modify this Dict entry to be consistent with ClimaAtmos TOML files
    config_dict["coupler_toml"] = map(config_dict["coupler_toml"]) do file
        isfile(file) ? file : joinpath(pkgdir(ClimaCoupler), file)
    end
    parameter_files = config_dict["coupler_toml"]

    # Make a copy so that we don't modify the original input
    config_dict = copy(config_dict)

    # Simulation-identifying information; Print `config_dict` if requested
    config_dict["print_config_dict"] && @info(config_dict)
    job_id = config_dict["job_id"]
    mode_name = config_dict["mode_name"]
    sim_mode = MODE_NAME_DICT[mode_name]
    use_itime = config_dict["use_itime"]

    # Computational simulation setup information
    random_seed = config_dict["unique_seed"] ? time_ns() : 1234
    FT = config_dict["FLOAT_TYPE"] == "Float64" ? Float64 : Float32

    # Time information
    t_end = Float64(Utilities.time_to_seconds(config_dict["t_end"]))
    t_start = Float64(Utilities.time_to_seconds(config_dict["t_start"]))
    start_date = Utilities.parse_date(config_dict["start_date"])
    Δt_cpl = Float64(Utilities.time_to_seconds(config_dict["dt_cpl"]))

    if use_itime
        t_end = ITime(t_end, epoch = start_date)
        t_start = ITime(t_start, epoch = start_date)
        # A period of Dates.Second(1) is passed when initializing Δt_cpl to
        # ensure consistent Δt_cpl for when restarting a simulation. ITime
        # automatically choose the appropriate period based on time value. For
        # example, the result ITime(0) gives a period of 1 second, but
        # ITime(120) gives a period of 1 minute.
        Δt_cpl = ITime(Int64(Δt_cpl), period = Dates.Second(1), epoch = start_date)
        times = promote(
            t_end,
            t_start,
            Δt_cpl,
            ITime.(values(config_dict["component_dt_dict"]))...,
        )
        t_end, t_start, Δt_cpl = (times[1], times[2], times[3])
        component_dt_dict = Dict(
            component => first(promote(ITime(dt), t_end)) for
            (component, dt) in config_dict["component_dt_dict"]
        )
    else
        component_dt_dict = config_dict["component_dt_dict"]
    end

    step_concurrently = config_dict["step_concurrently"]
    overlap_slow_surfaces = config_dict["overlap_slow_surfaces"]
    overlap_slow_surfaces &&
        !step_concurrently &&
        error("overlap_slow_surfaces requires step_concurrently")

    # Save solution to integrator.sol at the beginning and end
    saveat = [t_start, t_end]

    # Checkpointing information
    checkpoint_dt = config_dict["checkpoint_dt"]

    # Walltime reporting information
    walltime_dt = get(config_dict, "walltime_dt", nothing)
    if isnothing(walltime_dt)
        # default to a tenth of the simulation length (capped at 30 days, but never
        # shorter than one coupling step)
        walltime_dt_secs = max(min(float(t_end - t_start) / 10, 2592000.0), float(Δt_cpl))
        walltime_dt = "$(walltime_dt_secs)secs"
    end
    walltime_debug = get(config_dict, "walltime_debug", false)

    # Atmos progress reporting information
    atmos_progress_interval = config_dict["atmos_progress_interval"]

    # Restart information
    detect_restart_files = config_dict["detect_restart_files"]
    restart_dir = config_dict["restart_dir"]
    restart_t = config_dict["restart_t"]
    restart_cache = config_dict["restart_cache"]
    save_cache = config_dict["save_cache"]

    # Diagnostics information
    use_coupler_diagnostics = config_dict["use_coupler_diagnostics"]
    coupler_diagnostics_reduction = Symbol(config_dict["coupler_diagnostics_reduction"])
    # If no coupler diagnostics period is specified, auto-derive from the simulation duration
    coupler_diagnostics_period = config_dict["coupler_diagnostics_period"]
    if isnothing(coupler_diagnostics_period)
        (_, coupler_diagnostics_period) = get_diag_period(t_start, t_end)
    else
        coupler_diagnostics_period = TimeManager.time_to_period(coupler_diagnostics_period)
    end

    # Physical simulation information
    evolving_ocean = config_dict["evolving_ocean"]

    # Conservation information
    energy_check = config_dict["energy_check"]
    conservation_softfail = config_dict["conservation_softfail"]
    rmse_check = config_dict["rmse_check"]

    # Output information
    output_dir_root = joinpath(config_dict["coupler_output_dir"], job_id)

    # ClimaLand-specific information
    land_model = Val(Symbol(config_dict["land_model"]))
    use_land_diagnostics = config_dict["use_land_diagnostics"]
    land_spun_up_ic = config_dict["land_spun_up_ic"]
    era5_land_psi_match_frac = _validate_era5_land_psi_match_frac(
        get(config_dict, "era5_land_psi_match_frac", 0.0),
    )
    lai_source = config_dict["lai_source"]
    bucket_albedo_type = config_dict["bucket_albedo_type"]
    bucket_initial_condition = config_dict["bucket_initial_condition"]
    land_diagnostics_period =
        land_diagnostics_period_to_symbol(config_dict["land_diagnostics_period"])
    land_diagnostics_reduction = Symbol(config_dict["land_diagnostics_reduction"])
    land_progress_interval = config_dict["land_progress_interval"]

    # Initial condition setting
    era5_initial_condition_dir = config_dict["era5_initial_condition_dir"]

    # Ocean model-specific information
    ocean_model = Val(Symbol(config_dict["ocean_model"]))
    simple_ocean = config_dict["simple_ocean"]
    ocean_grid = Symbol(lowercase(config_dict["ocean_grid"]))
    ocean_float_type = config_dict["ocean_float_type"] == "Float64" ? Float64 : Float32
    ocean_vertical_levels = config_dict["ocean_vertical_levels"]
    use_intersection_grid = config_dict["use_intersection_grid"]
    sst_adjustment = FT(config_dict["sst_adjustment"])
    ocean_progress_interval = config_dict["ocean_progress_interval"]
    ocean_diagnostic_interval = config_dict["ocean_diagnostic_interval"]
    ocean_3d_diagnostic_interval =
        something(config_dict["ocean_3d_diagnostic_interval"], ocean_diagnostic_interval)
    ocean_diagnostic_mode = Symbol(config_dict["ocean_diagnostic_mode"])

    # Ice model-specific information
    ice_model = Val(Symbol(config_dict["ice_model"]))
    seaice_diagnostic_interval = config_dict["seaice_diagnostic_interval"]
    seaice_diagnostic_mode = Symbol(config_dict["seaice_diagnostic_mode"])
    seaice_progress_interval = config_dict["seaice_progress_interval"]

    # SCM settings
    domain_type = config_dict["domain_type"]
    column_latlon = Tuple(config_dict["column_latlon"])
    scm_surface_type = config_dict["scm_surface_type"]

    # Validate column lat/lon values
    if domain_type == "column"
        lat = first(column_latlon)
        lon = last(column_latlon)
        @assert lat >= -90 && lat <= 90 "Latitude must be between -90 and 90 degrees"
        @assert lon >= -180 && lon <= 180 "Longitude must be between -180 and 180 degrees"
    end

    # SCM mode: no file-based land ICs available; use programmatic defaults
    if domain_type == "column" && isempty(scm_surface_type)
        error(
            "domain_type=\"column\" requires `scm_surface_type` to be set to \"land\", " *
            "\"ocean\", or \"sea_ice\". This selects the active surface type for the column.",
        )
    end

    ocean_model, ice_model, land_model = validate_model_types_for_mode(
        sim_mode,
        ocean_model,
        ice_model,
        land_model;
        domain_type,
        scm_surface_type,
    )

    # Land fraction source
    land_fraction_source = config_dict["land_fraction_source"]

    # Binary area fraction
    binary_area_fraction = config_dict["binary_area_fraction"]

    return (;
        job_id,
        sim_mode,
        random_seed,
        FT,
        t_end,
        t_start,
        start_date,
        Δt_cpl,
        component_dt_dict,
        step_concurrently,
        overlap_slow_surfaces,
        saveat,
        checkpoint_dt,
        walltime_dt,
        walltime_debug,
        atmos_progress_interval,
        detect_restart_files,
        restart_dir,
        restart_t,
        restart_cache,
        save_cache,
        use_coupler_diagnostics,
        coupler_diagnostics_period,
        coupler_diagnostics_reduction,
        evolving_ocean,
        energy_check,
        conservation_softfail,
        rmse_check,
        output_dir_root,
        land_model,
        land_spun_up_ic,
        era5_land_psi_match_frac,
        lai_source,
        use_land_diagnostics,
        land_diagnostics_period,
        land_diagnostics_reduction,
        land_progress_interval,
        bucket_albedo_type,
        parameter_files,
        era5_initial_condition_dir,
        bucket_initial_condition,
        ocean_model,
        simple_ocean,
        ocean_grid,
        ocean_float_type,
        ocean_vertical_levels,
        use_intersection_grid,
        sst_adjustment,
        ocean_progress_interval,
        ocean_diagnostic_interval,
        ocean_3d_diagnostic_interval,
        ocean_diagnostic_mode,
        ice_model,
        seaice_diagnostic_interval,
        seaice_diagnostic_mode,
        seaice_progress_interval,
        land_fraction_source,
        binary_area_fraction,
        domain_type,
        column_latlon,
        scm_surface_type,
    )
end

### Helper functions used in argument parsing ###

"""
    _validate_era5_land_psi_match_frac(val) -> Float64

Validate that `val` is a non-boolean, finite real number in `[0, 1]`, throwing
`ArgumentError` otherwise. Return `val` as a `Float64` with `-0.0` normalized to
`0.0`.
"""
function _validate_era5_land_psi_match_frac(val)
    if val isa Real && !(val isa Bool)
        frac = Float64(val)
        if isfinite(frac) && 0.0 <= frac <= 1.0
            return iszero(frac) ? 0.0 : frac
        end
    end
    throw(
        ArgumentError(
            "era5_land_psi_match_frac must be a finite number in [0, 1]; " *
            "got $(repr(val))",
        ),
    )
end

"""
    get_diag_period(t_start, t_end)

Determine the frequency at which to average and output diagnostics based on the
simulation start and end times.

The default periods are:
- 1 month for simulations longer than 90 days
- 10 days for simulations longer than 30 days
- 1 day for simulations longer than 1 day
- 1 hour for simulations shorter than 1 day

# Arguments
- `t_start`: The start time of the simulation
- `t_end`: The end time of the simulation

# Returns
- `period`: A String of how often to average and output diagnostics
- `diagnostics_dt`: A DateTime interval representing the period
"""
function get_diag_period(t_start, t_end)
    sim_duration = float(t_end - t_start)
    secs_per_day = 86400
    if sim_duration >= 90 * secs_per_day
        # if duration >= 90 days, take monthly means
        period = "1months"
        diagnostics_dt = Dates.Month(1)
    elseif sim_duration >= 30 * secs_per_day
        # if duration >= 30 days, take means over 10 days
        period = "10days"
        diagnostics_dt = Dates.Day(10)
    elseif sim_duration >= secs_per_day
        # if duration >= 1 day, take daily means
        period = "1days"
        diagnostics_dt = Dates.Day(1)
    else
        # if duration < 1 day, take hourly means
        period = "1hours"
        diagnostics_dt = Dates.Hour(1)
    end
    return (period, diagnostics_dt)
end

"""
    land_diagnostics_period_to_symbol(period_str)

Translate the user-facing `land_diagnostics_period` time-string (e.g. `"1hours"`)
to the corresponding ClimaLand `reduction_period` symbol expected by
`ClimaLand.default_diagnostics` (e.g. `:hourly`).

ClimaLand's diagnostics API only accepts a fixed set of period symbols
(see `ClimaLand.Diagnostics.get_period`), but the rest of the coupler uses
human-readable time strings, so this helper bridges the two.
"""
const _LAND_DIAGNOSTICS_PERIOD_SYMBOLS = Dict(
    "30mins" => :halfhourly,
    "1hours" => :hourly,
    "1days" => :daily,
    "10days" => :tendaily,
    "1months" => :monthly,
)
function land_diagnostics_period_to_symbol(period_str::AbstractString)
    haskey(_LAND_DIAGNOSTICS_PERIOD_SYMBOLS, period_str) || error(
        "Unsupported land_diagnostics_period: \"$period_str\". " *
        "ClimaLand only supports: $(join(sort(collect(keys(_LAND_DIAGNOSTICS_PERIOD_SYMBOLS))), ", ")).",
    )
    return _LAND_DIAGNOSTICS_PERIOD_SYMBOLS[period_str]
end

"""
    parse_component_dts!(config_dict)

Check which timesteps are specified in the config file, and use them to choose
the correct timestep for each component model.
If all component timesteps `dt_\$component` are specified in the config file, use those
and remove `dt` if it was provided.
Otherwise, use the generic component timestep `dt` specified in the config file.
If some (but not all) component timesteps and the generic timestep `dt` are specified,
use the generic timestep and remove the others from the config dict.

The timestep for each component model is stored in the `component_dt_dict` field of the config dict.

# Arguments
- `config_dict`: A dictionary mapping configuration keys to the specified settings
"""
function parse_component_dts!(config_dict)
    # Retrieve coupling timestep
    Δt_cpl = Float64(Utilities.time_to_seconds(config_dict["dt_cpl"]))

    # Specify component model names
    component_dt_names = ["dt_atmos", "dt_land", "dt_ocean", "dt_seaice"]
    component_dt_dict = Dict{String, typeof(Δt_cpl)}()
    # check if all component dt's are specified
    if all(
        key -> haskey(config_dict, key) && !isnothing(config_dict[key]),
        component_dt_names,
    )
        # when all component dt's are specified, ignore the dt field
        if haskey(config_dict, "dt")
            @warn "Removing dt in favor of individual component dt's"
            delete!(config_dict, "dt")
        end
        for key in component_dt_names
            component_dt = Float64(Utilities.time_to_seconds(config_dict[key]))
            # ensure either that the coupler dt is an integer multiple of the atmos dt
            # or that the atmos dt is an integer multiple of the coupler dt,
            # to ensure consistent coupling time steps and compability with legacy configs
            assertion =
                isapprox(Δt_cpl % component_dt, 0.0) || isapprox(component_dt % Δt_cpl, 0.0)
            @assert assertion "Coupler's and each model's time steps must be integer multiples of each other\n dt_cpl = $Δt_cpl\n $key = $component_dt"
            component_dt_dict[key] = component_dt
        end
    else
        # when not all component dt's are specified, use the dt field
        @assert haskey(config_dict, "dt") "dt or (dt_atmos, dt_land, dt_ocean, and dt_seaice) must be specified"
        for key in component_dt_names
            if haskey(config_dict, key) && !isnothing(config_dict[key])
                @warn "Removing $key from config in favor of dt because not all component dt's are specified"
            end
            delete!(config_dict, key)
            component_dt_dict[key] = Float64(Utilities.time_to_seconds(config_dict["dt"]))
        end
    end

    # The ocean and sea ice exchange fluxes through one interface computation that takes
    # a single Δt and is consumed by one step of each.
    if get(config_dict, "ocean_model", nothing) == "oceananigans" &&
       get(config_dict, "ice_model", nothing) == "clima_seaice"
        dt_ocean, dt_seaice = component_dt_dict["dt_ocean"], component_dt_dict["dt_seaice"]
        @assert dt_ocean == dt_seaice "dt_ocean and dt_seaice must be equal, found $dt_ocean and $dt_seaice"
    end

    config_dict["component_dt_dict"] = component_dt_dict
    return nothing
end


"""
    get_land_fraction(boundary_space, comms_ctx; land_fraction_source = "etopo", binary_area_fraction = true, domain_type = "global", scm_surface_type = "ocean")

Read and remap the land-sea fraction field onto the coupler boundary grid.

# Arguments
- `boundary_space`: The boundary space onto which to remap the land fraction.
- `comms_ctx`: The communications context.
- `land_fraction_source`: Source of land fraction data. Either "etopo" (default) or "era5".
- `binary_area_fraction`: If true (default), threshold land fraction to binary (0 or 1).
- `mode_name`: The name of the simulation mode.
- `domain_type`: The type of domain. Either "global" or "column".
- `scm_surface_type`: The surface type for SCM runs. Either "land", "ocean", or "sea_ice".

# Returns
- A field containing land fraction values (0 to 1) on the boundary space.
  In the terraplanet mode, the land fraction is 1 over the entire surface.

Note:
Land-sea Fraction
    This is a static field that contains the area fraction of land and sea, ranging from 0 to 1.
    If applicable, sea ice is included in the sea fraction at this stage.
    Note that land-sea area fraction is different to the land-sea mask, which is a binary field
    (masks are used internally by the coupler to indicate passive cells that are not populated by a given component model).

    Two sources are supported via the `land_fraction_source` config option:
    - "etopo": ETOPO-derived binary land-sea mask (landsea_mask_60arcseconds artifact)
    - "era5": ERA5 land fraction field (era5_land_fraction artifact)
"""
function get_land_fraction(
    boundary_space,
    comms_ctx;
    land_fraction_source::String = "etopo",
    binary_area_fraction::Bool = true,
    sim_mode = Interfacer.AMIPMode,
    domain_type = "global",
    scm_surface_type = "ocean",
)
    # SCM column: land vs sea fraction follows `scm_surface_type`
    if domain_type == "column"
        if scm_surface_type == "land"
            return ones(boundary_space)
        else
            return zeros(boundary_space)
        end
    end

    sim_mode <: Interfacer.SlabplanetTerraMode && return ones(boundary_space)
    if land_fraction_source == "era5"
        land_fraction_data = joinpath(
            @clima_artifact("era5_land_fraction", comms_ctx),
            "era5_land_fraction.nc",
        )
        land_fraction = SpaceVaryingInput(land_fraction_data, "lsm", boundary_space)
    elseif land_fraction_source == "etopo"
        land_fraction_data = joinpath(
            @clima_artifact("landsea_mask_60arcseconds", comms_ctx),
            "landsea_mask.nc",
        )
        land_fraction = SpaceVaryingInput(land_fraction_data, "landsea", boundary_space)
    else
        error(
            "Unknown land_fraction_source: $land_fraction_source. Must be \"etopo\" or \"era5\".",
        )
    end

    FT = CC.Spaces.undertype(boundary_space)
    # Ensure land fraction is finite/not NaN and clamp to [0, 1]
    land_fraction = ifelse.(isfinite.(land_fraction), land_fraction, FT(0))
    land_fraction = max.(min.(land_fraction, FT(1)), FT(0))

    if binary_area_fraction
        land_fraction = ifelse.(land_fraction .> eps(FT), FT(1), FT(0))
    else
        land_fraction = ifelse.(land_fraction .> eps(FT), land_fraction, FT(0))
    end

    return land_fraction
end

"""
    validate_model_types_for_mode(sim_mode, ocean_model, ice_model, land_model;
        domain_type = "global", scm_surface_type = nothing)

Validate and correct model types based on simulation mode requirements and
domain type. For SCM (`domain_type == "column"`), applies `scm_surface_type`
surface selection and rejects unsupported component models.
Issues warnings and returns updated model types if they don't match the expected values.

# Returns
- `(ocean_model, ice_model, land_model)`: Tuple of validated model types
"""
function validate_model_types_for_mode(
    sim_mode,
    ocean_model,
    ice_model,
    land_model;
    domain_type = "global",
    scm_surface_type = "ocean",
)
    # SCM case: choose surface type based on `scm_surface_type`
    if domain_type == "column"
        return _apply_scm_surface_type(scm_surface_type, ocean_model, ice_model, land_model)
    end

    # Global case: validate surface model types based on simulation mode
    expected_ocean = ocean_model
    expected_ice = ice_model
    expected_land = land_model

    if sim_mode <: Interfacer.AMIPMode
        # AMIP: prescribed ocean, prescribed ice
        expected_ocean = Val(:prescribed)
        expected_ice = Val(:prescribed)
    elseif sim_mode <: Interfacer.CMIPMode
        # CMIP: Oceananigans ocean, ClimaSeaIce ice
        expected_ocean = Val(:oceananigans)
        expected_ice = Val(:clima_seaice)
    elseif sim_mode <: Interfacer.SlabplanetMode
        # slabplanet: slab ocean, no ice
        expected_ocean = Val(:slab)
        expected_ice = Val(:nothing)
    elseif sim_mode <: Interfacer.SlabplanetAquaMode
        # slabplanet_aqua: slab ocean, no ice, no land
        expected_ocean = Val(:slab)
        expected_ice = Val(:nothing)
        expected_land = Val(:nothing)
    elseif sim_mode <: Interfacer.SlabplanetTerraMode
        # slabplanet_terra: no ocean, no ice
        expected_ocean = Val(:nothing)
        expected_ice = Val(:nothing)
    end

    # Check and update ocean model
    if ocean_model != expected_ocean
        exp_model_name = typeof(expected_ocean).parameters[1]
        actual_model_name = typeof(ocean_model).parameters[1]
        @warn "Simulation mode $(nameof(sim_mode)) requires ocean_model=$(exp_model_name), but got $(actual_model_name). Updating to required value."
        ocean_model = expected_ocean
    end

    # Check and update ice model
    if ice_model != expected_ice
        exp_model_name = typeof(expected_ice).parameters[1]
        actual_model_name = typeof(ice_model).parameters[1]
        @warn "Simulation mode $(nameof(sim_mode)) requires ice_model=$(exp_model_name), but got $(actual_model_name). Updating to required value."
        ice_model = expected_ice
    end

    # Check and update land model (only for slabplanet_aqua)
    if land_model != expected_land
        exp_model_name = typeof(expected_land).parameters[1]
        actual_model_name = typeof(land_model).parameters[1]
        @warn "Simulation mode $(nameof(sim_mode)) requires land_model=$(exp_model_name), but got $(actual_model_name). Updating to required value."
        land_model = expected_land
    end

    # Perform some final model consistency checks
    ocean_model == Val(:slab) &&
        @assert ice_model == Val(:nothing) "Slab ocean model cannot be used with a sea ice model"
    ice_model == Val(:clima_seaice) &&
        @assert ocean_model == Val(:oceananigans) "ClimaSeaIce sea ice model requires Oceananigans ocean model"

    return ocean_model, ice_model, land_model
end


"""
    _apply_scm_surface_type(scm_surface_type, ocean_model, ice_model, land_model)

Override component model selections based on `scm_surface_type`.
When running an SCM with a specified surface type, only the corresponding
component model is active; the others are set to `:nothing`.
"""
function _apply_scm_surface_type(scm_surface_type, ocean_model, ice_model, land_model)
    if scm_surface_type == "land"
        ocean_model = Val(:nothing)
        ice_model = Val(:nothing)
    elseif scm_surface_type == "ocean"
        land_model = Val(:nothing)
        ice_model = Val(:nothing)
    elseif scm_surface_type == "sea_ice"
        land_model = Val(:nothing)
        ocean_model = Val(:nothing)
    else
        error(
            "Unknown scm_surface_type: \"$scm_surface_type\". " *
            "Must be \"land\", \"ocean\", or \"sea_ice\".",
        )
    end
    @info "SCM surface type: scm_surface_type=$scm_surface_type → " *
          "land_model=$land_model, ocean_model=$ocean_model, ice_model=$ice_model"


    # Reject unsupported component models in column mode
    if ocean_model == Val(:oceananigans)
        error(
            "Oceananigans ocean model is not supported with domain_type=\"column\". " *
            "Use ocean_model=\"slab\" or ocean_model=\"prescribed\", or a different surface type instead.",
        )
    end
    if ice_model == Val(:clima_seaice)
        error(
            "ClimaSeaIce model is not supported with domain_type=\"column\". " *
            "Use ice_model=\"prescribed\", or a different surface type instead.",
        )
    end
    return ocean_model, ice_model, land_model
end

"""
    era5_paths(dir, start_date)

The ERA5 initial condition files for `start_date` in `dir`.
"""
era5_paths(dir, start_date) = (;
    sst_path = joinpath(dir, ERA5.sst_filename(start_date)),
    sic_path = joinpath(dir, ERA5.sic_filename(start_date)),
    land_ic_path = joinpath(dir, ERA5.land_filename(start_date)),
    albedo_path = joinpath(dir, ERA5.albedo_filename(start_date)),
    era5_bucket_path = joinpath(dir, ERA5.bucket_filename(start_date)),
)

"""
    resolve_era5_dir(era5_initial_condition_dir, start_date)

Return `era5_initial_condition_dir` if it is not `nothing`. Otherwise return the
`wxquest_initial_conditions` ClimaArtifact if it has the files for `start_date`,
and the ClimaInitialConditions cache (`ERA5.cache_dir()`) if not.
"""
function resolve_era5_dir(era5_initial_condition_dir, start_date)
    isnothing(era5_initial_condition_dir) || return era5_initial_condition_dir
    artifact = try
        @clima_artifact("wxquest_initial_conditions")
    catch
        nothing
    end
    if !isnothing(artifact) && all(isfile, era5_paths(artifact, start_date))
        return artifact
    end
    return ERA5.cache_dir()
end

"""
    get_era5_filepaths(era5_initial_condition_dir, start_date, bucket_initial_condition, comms_ctx)

Return the ERA5 initial condition file paths for a subseasonal run starting at
`start_date`, fetching the files if needed. Filenames include hour/minute, e.g.
`sst_processed_20191231_1200.nc`.

The directory comes from `resolve_era5_dir`. If it lacks the files, they are
fetched from the Copernicus Climate Data Store into it by
`ClimaInitialConditions.ERA5`. The fetch runs on the root rank only, with a barrier
after. Errors if the files are still missing.

# Arguments
- `era5_initial_condition_dir`: Directory containing ERA5 initial condition files, or `nothing`
- `start_date`: The start date of the simulation (DateTime)
- `bucket_initial_condition`: User-specified bucket IC path (empty string if not specified)
- `comms_ctx`: The communications context

# Returns
A NamedTuple with fields:
- `sst_path`: Path to SST file
- `sic_path`: Path to sea ice concentration file
- `land_ic_path`: Path to land initial condition file
- `albedo_path`: Path to albedo file
- `bucket_initial_condition`: Path to bucket IC (user-specified if provided, otherwise ERA5-derived)
"""
function get_era5_filepaths(
    era5_initial_condition_dir,
    start_date,
    bucket_initial_condition,
    comms_ctx,
)
    dir = resolve_era5_dir(era5_initial_condition_dir, start_date)
    paths = era5_paths(dir, start_date)
    all_present() = all(isfile, paths)
    if !all_present()
        if ClimaComms.iamroot(comms_ctx)
            @info "ERA5 initial conditions incomplete, fetching from CDS" dir start_date
            ERA5.fetch_initial_conditions(start_date; dir)
        end
        ClimaComms.barrier(comms_ctx)
    end
    all_present() || error(
        "ERA5 initial condition files missing from $dir: " *
        "$(join(basename.(filter(!isfile, collect(paths))), ", ")). " *
        "Check that start_date lands on the hour and the CDS fetch succeeded.",
    )

    # Use ERA5-derived bucket IC if user didn't specify one
    isempty(bucket_initial_condition) && (bucket_initial_condition = paths.era5_bucket_path)

    (; sst_path, sic_path, land_ic_path, albedo_path) = paths
    return (; sst_path, sic_path, land_ic_path, albedo_path, bucket_initial_condition)
end

end # module Input
