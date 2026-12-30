"""
    CalibrationTools

This module contains utilities to simplify calibration experiments of a coupled
simulation.
"""
module CalibrationTools

import Dates

import ClimaAnalysis
import ClimaAnalysis: NCCatalog
import ClimaCoupler
import ClimaCoupler.Utilities
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import ClimaDiagnostics
import ClimaUtilities.TimeManager: ITime

# TODO: Remove this once the name is added to ClimaAnalysis
push!(ClimaAnalysis.Var.ALTITUDE_NAMES, "height")

"""
    Observable{F}

One loss field of a calibration. See the `Observable` constructor.
"""
struct Observable{F}
    "Name of the observable in the loss"
    name::String

    "Function from an `OutputVar` to an `OutputVar`, applied to the observation and the
    model output alike"
    reduce::F

    "Model error as a fraction of the reduced observable's mean across covariance dates"
    model_error_fraction::Union{Nothing, Float64}

    "Per-entry error scale in the field's units, for independent diagonal noise"
    noise_sd::Union{Nothing, Float64}

    "Short name of the field the observable is computed from, by default `name`"
    field::String

    "Effective observation count (block weight in effective-entry units), or `nothing` to
    count every entry"
    effective_entries::Union{Nothing, Float64}
end

"""
    Observable(; name, field = name, reduce,
               model_error_fraction = nothing, noise_sd = nothing,
               effective_entries = nothing)

One loss observable. `field` names the underlying field in `default_data_loader` and
`model_var`, and `reduce` maps each `[start, stop)` window of observations and model output
after regridding and coverage masking.

Give exactly one of `model_error_fraction` (`SVDplusD` covariance across
`covariance_date_ranges` with model error as a fraction of the mean) and `noise_sd`
(diagonal covariance in physical units). Setting `effective_entries` scales the block's
covariance by `n_entries / effective_entries` so it counts as `effective_entries`
independent observations; `nothing` leaves it unscaled.
"""
function Observable(;
    name,
    reduce,
    model_error_fraction = nothing,
    noise_sd = nothing,
    field = name,
    effective_entries = nothing,
)
    obs_name = String(name)
    obs_field = String(field)
    isnothing(model_error_fraction) == isnothing(noise_sd) &&
        error("Observable $obs_name needs exactly one of model_error_fraction and noise_sd")
    isnothing(effective_entries) ||
        effective_entries > 0 ||
        error(
            "Observable $obs_name needs positive effective_entries, got $effective_entries",
        )
    to_float(x) = isnothing(x) ? nothing : Float64(x)
    return Observable(
        obs_name,
        reduce,
        to_float(model_error_fraction),
        to_float(noise_sd),
        obs_field,
        to_float(effective_entries),
    )
end

"""
    mean_pattern_seasonal_observables(
        name;
        field = name,
        global_mean_sd,
        annual_pattern_fraction,
        seasonal_cycle_fraction,
        effective_entries,
    )

Return three `Observable`s of `field`: its global mean over each window, with noise
`global_mean_sd`; the pattern of its time mean, with model error `annual_pattern_fraction`;
and its seasonal cycle, with model error `seasonal_cycle_fraction`. They are named
`\$(name)_global_mean`, `\$(name)_annual_pattern`, and `\$(name)_seasonal_cycle`, and each
counts as `effective_entries` observations.
"""
function mean_pattern_seasonal_observables(
    name;
    field = name,
    global_mean_sd,
    annual_pattern_fraction,
    seasonal_cycle_fraction,
    effective_entries,
)
    return [
        Observable(;
            name = "$(name)_global_mean",
            field,
            reduce = global_mean ∘ time_mean,
            noise_sd = global_mean_sd,
            effective_entries,
        ),
        Observable(;
            name = "$(name)_annual_pattern",
            field,
            reduce = remove_global_mean ∘ time_mean,
            model_error_fraction = annual_pattern_fraction,
            effective_entries,
        ),
        Observable(;
            name = "$(name)_seasonal_cycle",
            field,
            reduce = seasonal_anomaly,
            model_error_fraction = seasonal_cycle_fraction,
            effective_entries,
        ),
    ]
end

"""
    struct CalibrateConfig{SPINUP <: Dates.Period, PRIORS}

A configuration struct for keeping track of multiple fields that are of interest
to a user running calibration, or that are needed in multiple places (e.g., for
ensemble members and generating observations).
"""
struct CalibrateConfig{SPINUP <: Dates.Period, PRIORS}
    "Configuration file to use for ClimaCoupler simulation"
    config_file::String

    "Settings that replace those of `config_file` in every member"
    config_overrides::Dict{String, Any}

    "The loss fields"
    observables::Vector{Observable}

    "Pressure levels (Pa) kept from fields on pressure levels"
    pressure_levels::Vector{Float64}

    "The number of iterations to run the calibration for"
    n_iterations::Int64

    "The target `[start, stop)` date window of each iteration, which also sets the start and
    end dates of its simulations"
    sample_date_ranges::Vector{NTuple{2, Dates.DateTime}}

    "The `[start, stop)` date windows whose observations estimate the noise covariance"
    covariance_date_ranges::Vector{NTuple{2, Dates.DateTime}}

    "The amount of time to run a simulation before the start of its target date range"
    spinup::SPINUP

    "The directory to store the iterations and members of the calibration."
    output_dir::String

    "An integer value for ensuring calibrations are the same between multiple
    calibrations with the same settings"
    rng_seed::Int64

    "The prior distribution of the calibrated parameters"
    priors::PRIORS

    "Walltime of each worker job, in minutes"
    worker_walltime::Int64
end

"""
    CalibrateConfig(;
        config_file,
        config_overrides = Dict{String, Any}(),
        observables,
        pressure_levels = 100.0 .* [200.0, 500.0, 850.0],
        n_iterations::Integer,
        sample_date_ranges,
        covariance_date_ranges = [],
        spinup::Dates.Period,
        output_dir,
        rng_seed = 42,
        priors,
        worker_walltime = 350,
    )

Initializes a `CalibrateConfig`, which holds everything a calibration experiment needs.

Keyword arguments
=====================

- `config_file`: Configuration file to use for ClimaCoupler simulation.

- `config_overrides`: Settings that replace those of `config_file` in every member, such as
  the diagnostics that the observables need. With them, a calibration can run the
  configuration file of a model as it is.

- `observables`: The loss fields, one `Observable` each, at least one. A field's observation
  comes from `default_data_loader()` and its model output from `model_var`.

- `pressure_levels`: Pressure levels (Pa) kept from fields on pressure levels.

- `n_iterations`: The number of iterations to run the calibration for.

- `sample_date_ranges`: Target `[start, stop)` windows (start included, stop excluded),
  cycled one per iteration. Each member runs from `start - spinup` to `stop`, and
  [`slice_window`](@ref) slices `[start, stop)` before `reduce` runs.

- `covariance_date_ranges`: The `[start, stop)` windows whose observations estimate the
  noise covariance, using the same window span as `sample_date_ranges`. Required to generate
  observations.

- `spinup`: The amount of time to run the simulation before the start date
  determined by `sample_date_ranges`.

- `output_dir`: The location to save the calibration at.

- `rng_seed`: An integer to ensure that calibration runs with the same settings
  are the same.

- `priors`: The prior distribution of the calibrated parameters, as built by
  `EnsembleKalmanProcesses.combine_distributions`.

- `worker_walltime`: Walltime of each worker job, in minutes. It must cover
  `n_iterations` member runs.
"""
function CalibrateConfig(;
    config_file,
    config_overrides = Dict{String, Any}(),
    observables,
    pressure_levels = 100.0 .* [200.0, 500.0, 850.0],
    n_iterations::Integer,
    sample_date_ranges,
    covariance_date_ranges = [],
    spinup::Dates.Period,
    output_dir,
    rng_seed = 42,
    priors,
    worker_walltime = 350,
)
    isfile(config_file) || error("Configuration file ($config_file) does not exist")
    isempty(observables) && error("The config needs at least one observable")
    isnothing(priors) && error("The config needs priors")
    isempty(sample_date_ranges) &&
        error("Cannot run calibration with no date ranges for the samples")

    sign(spinup) == -1 && error("The period to spin up ($spinup) by should be positive")

    n_iterations > 0 || error("The number of iterations ($n_iterations) should be positive")

    # Typed, so that an empty list (no covariance dates) still matches the field type.
    to_datetimes(ranges) = NTuple{2, Dates.DateTime}[
        (Dates.DateTime(first(r)), Dates.DateTime(last(r))) for r in ranges
    ]
    targets = to_datetimes(sample_date_ranges)
    sample_date_ranges = [targets[mod1(i, length(targets))] for i in 1:n_iterations]
    covariance_date_ranges = to_datetimes(covariance_date_ranges)

    for (start_date, stop_date) in vcat(sample_date_ranges, covariance_date_ranges)
        start_date < stop_date || error(
            "The start date ($start_date) should be before the stop date ($stop_date)",
        )
    end

    names = [o.name for o in observables]
    allunique(names) || error("Observables repeat a name: $names")

    return CalibrateConfig(
        config_file,
        Dict{String, Any}(config_overrides),
        Vector{Observable}(observables),
        Float64.(pressure_levels),
        n_iterations,
        sample_date_ranges,
        covariance_date_ranges,
        spinup,
        output_dir,
        rng_seed,
        priors,
        worker_walltime,
    )

end

observation_vector_path(output_dir) = joinpath(output_dir, "observation_vec.jld2")
coverage_mask_path(output_dir) = joinpath(output_dir, "coverage_masks.jld2")

"""
    generate_observations(config::CalibrateConfig; data_loader = default_data_loader())

Build the coverage masks and the observation of each target window of `config` from the
data in `data_loader`, and save them to `config.output_dir`. Does nothing if the
observations are there already, as when a calibration is resumed: delete them to build
them again.

Import ClimaAtmos, ClimaCalibrate, and EnsembleKalmanProcesses to use it.
"""
function generate_observations end

"""
    add_workers(config::CalibrateConfig[, n]; kwargs...)

Add `n` workers to run the members of `config`, by default one per member, and load the
code of a member on them.

Each worker runs on one GPU with `time = config.worker_walltime`, and is relaunched when
its job ends. `kwargs` are passed to `ClimaCalibrate.add_workers` and replace these
settings: call `add_workers` once for each kind of worker, such as each type of GPU.

Import ClimaAtmos, ClimaCalibrate, and EnsembleKalmanProcesses to use it.
"""
function add_workers end

"""
    calibrate(
        config::CalibrateConfig;
        backend = ClimaCalibrate.WorkerBackend(),
        emulate_diagnostics = false,
    )

Run the calibration of `config` with unscented EKI, and return the final
`EnsembleKalmanProcess`. A calibration that stopped resumes from its last completed
iteration.

The observations have to exist, see [`generate_observations`](@ref). The members run on
`backend`, by default on the workers of [`add_workers`](@ref). After each iteration, its
plots are saved in the directory of the iteration, see [`plot_iteration`](@ref). With
`emulate_diagnostics`, the members write diagnostics with the right metadata but
meaningless values instead of running, to test the pipeline.

Import ClimaAtmos, ClimaCalibrate, and EnsembleKalmanProcesses to use it.
"""
function calibrate end

"""
    plot_iteration(config::CalibrateConfig, ekp, prior, output_dir, iteration)

Plot `iteration` of the calibration of `config` in `output_dir`. [`calibrate`](@ref) calls
it after each iteration.

Import CairoMakie, ClimaCalibrate, EnsembleKalmanProcesses, and GeoMakie to use it. The
workers do not need them.
"""
function plot_iteration end

"""
    simulation_dates(config::CalibrateConfig, iteration)

Return the start and stop dates of the simulations of `iteration`.

These are the dates of its target window, with the start moved back by `config.spinup`.
"""
function simulation_dates(config::CalibrateConfig, iteration)
    start_date, stop_date = config.sample_date_ranges[iteration]
    return (start_date - config.spinup, stop_date)
end

"""
    AbstractDataLoader

Supertypes for all data loaders.

`AbstractDataLoader`s have to provide two functions: `available_vars` and
`Base.get`.

`AbstractDataLoader` load preprocessed data as `OutputVar`s that can be broadly
used for any kind of calibration.
"""
abstract type AbstractDataLoader end

"""
    available_vars(data_loader::AbstractDataLoader)

Return the available preprocessed variables in `data_loader`.
"""
available_vars(data_loader::AbstractDataLoader) = data_loader.available_vars

function Base.show(io::IO, data_loader::AbstractDataLoader)
    vars = sort(collect(data_loader.available_vars))
    printstyled(io, nameof(typeof(data_loader)), bold = true, color = :green)
    print(io, ": ")
    print(io, join(vars, ", "))
end

function preprocess(data_loader::AbstractDataLoader, _, ::Val{varname}) where {varname}
    error(
        "No preprocessing function is found for $varname. Add a method for preprocess(::$(typeof(data_loader)), ::Val{:$varname}) that preprocess this variable as a OutputVar",
    )
end

"""
    CompositeDataLoader

A struct for loading multiple variables from multiple data loaders. Accepts both concrete
`AbstractDataLoader` instances and `AbstractDataLoader` types (constructed lazily on first
use of one of their variables).
"""
struct CompositeDataLoader <: AbstractDataLoader
    varname_to_loaders::Dict{String, Union{AbstractDataLoader, Type{<:AbstractDataLoader}}}
    available_vars::Set{String}
end

"""
    CompositeDataLoader(loaders...; varname_to_loader = Dict())

Construct a `CompositeDataLoader` from `AbstractDataLoader` instances or types. Passing a
type (such as `CERESDataLoader`) defers constructing the loader and resolving its artifact
until one of its variables is requested.

Use `varname_to_loader` to resolve variable names shared by multiple loaders.
"""
function CompositeDataLoader(
    loaders::Union{AbstractDataLoader, Type{<:AbstractDataLoader}}...;
    varname_to_loader = Dict(),
)
    varname_to_loaders =
        Dict{String, Union{AbstractDataLoader, Type{<:AbstractDataLoader}}}(
            varname_to_loader,
        )
    for (varname, loader) in varname_to_loaders
        loader_name = loader isa Type ? nameof(loader) : nameof(typeof(loader))
        varname in available_vars(loader) ||
            error("$varname is not available in $loader_name")
    end

    if length(loaders) != 1
        all_varnames = available_vars.(loaders)
        shared_varnames = intersect(all_varnames...)
        setdiff!(shared_varnames, keys(varname_to_loaders))
        if !isempty(shared_varnames)
            error("There are shared variable names between data loaders")
        end
    end

    for loader in loaders
        for varname in available_vars(loader)
            varname in keys(varname_to_loaders) && continue
            varname_to_loaders[varname] = loader
        end
    end
    return CompositeDataLoader(varname_to_loaders, Set(keys(varname_to_loaders)))
end

"""
    find_source_loader(loader::CompositeDataLoader, short_name::String)

Find (and lazily construct if needed) the loader for `short_name` in `loader`.
"""
function find_source_loader(loader::CompositeDataLoader, short_name::String)
    (; varname_to_loaders) = loader
    short_name in keys(varname_to_loaders) || error(
        "$short_name is not available for this composite data loader. Use available_vars to see all available variables",
    )
    entry = varname_to_loaders[short_name]
    if entry isa Type
        instance = entry()
        for (k, v) in varname_to_loaders
            v === entry && (varname_to_loaders[k] = instance)
        end
        return instance
    end
    return entry
end

"""
    get(loader::CompositeDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name`.
"""
Base.get(loader::CompositeDataLoader, short_name::String) =
    get(find_source_loader(loader, short_name), short_name)

function Base.show(io::IO, data_loader::CompositeDataLoader)
    printstyled(io, "CompositeDataLoader", bold = true, color = :green)
    for entry in unique(values(data_loader.varname_to_loaders))
        print(io, "\n  ")
        if entry isa Type
            printstyled(io, nameof(entry), bold = true, color = :green)
            print(io, ": ", join(sort(collect(available_vars(entry))), ", "))
        else
            show(io, entry)
        end
    end
end

"""
    ERA5DataLoader

A struct for loading preprocessed ERA5 data as `OutputVar`s.
"""
struct ERA5DataLoader <: AbstractDataLoader
    """A catalog built from NetCDF files, designed to initialize `OutputVar`s.
    See ClimaAnalysis documentation for more information about NCCatalog."""
    catalog::NCCatalog

    """A list of available variables to load."""
    available_vars::Set{String}
end

const ERA5_TO_CLIMA_NAMES =
    ["mslhf" => "hfls", "msshf" => "hfss", "msuwswrf" => "rsus", "msuwlwrf" => "rlus"]
const STANDARD_UNITS = Dict(
    "W m**-2" => "W m^-2",
    "W m-2" => "W m^-2",
    "kg kg**-1" => "unitless",
    "%" => "unitless",
)

"""
    ERA5DataLoader(; era5_to_clima_names = ERA5_TO_CLIMA_NAMES)

Construct a data loader which you can used to load preprocessed ERA5 monthly
time-averaged data in `OutputVar`, where
- the short name, sign of the data, and units match CliMA conventions
- the latitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th),
- units match the variables in the output of the CliMA diagnostics.

The ERA5 data comes from the
`era5_monthly_averages_surface_single_level_1979_2024` artifact. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/era5_monthly_averages_single_level_1979_2024)
for more information about this artifact.

The keyword argument `era5_to_clima_names` is a vector of pairs mapping
ERA5 name to CliMA name.
"""
function ERA5DataLoader(; era5_to_clima_names = ERA5_TO_CLIMA_NAMES)
    artifact_dir = @clima_artifact"era5_monthly_averages_surface_single_level_1979_2024"
    flux_file = joinpath(
        artifact_dir,
        "era5_monthly_averages_surface_single_level_197901-202410.nc",
    )

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, flux_file, era5_to_clima_names...)
    return ERA5DataLoader(catalog, Set(last.(era5_to_clima_names)))
end

"""
    get(loader::ERA5DataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the ERA5
dataset.
"""
function Base.get(loader::ERA5DataLoader, short_name::String)
    (; catalog, available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, add it to ERA5_TO_CLIMA_NAMES as a pair mapping ERA5 name to CliMA name and create a new ERA5DataLoader",
    )
    var = get(catalog, short_name; var_kwargs = (shift_by = Dates.firstdayofmonth,))
    return preprocess(loader, var, Val(Symbol(short_name)))
end

"""
    preprocess(::ERA5DataLoader, var, ::Val{varname}) where {varname}

Preprocess `var` with short name `varname`.
"""
preprocess(::ERA5DataLoader, var, ::Val{:hfls}) = _preprocess_var(var; flip_sign = true)
preprocess(::ERA5DataLoader, var, ::Val{:hfss}) = _preprocess_var(var; flip_sign = true)
preprocess(::ERA5DataLoader, var, ::Val{:rsus}) = _preprocess_var(var)
preprocess(::ERA5DataLoader, var, ::Val{:rlus}) = _preprocess_var(var)

function _preprocess_var(var; flip_sign = false)
    short_name = ClimaAnalysis.short_name(var)

    # Gaps are NaN, not missing
    replace!(var, missing => NaN)
    flip_sign && replace!(val -> -val, var)
    issorted(ClimaAnalysis.latitudes(var)) ||
        ClimaAnalysis.reverse_dim!(var, ClimaAnalysis.latitude_name(var))

    # Longitudes in ERA5 dataset is 0 to 360 degrees, but longitudes in CliMA
    # diagnostics range from -180 to 180 degrees
    var = ClimaAnalysis.shift_longitude(var, -180.0, 180.0)

    var_units = ClimaAnalysis.units(var)
    var_units in keys(STANDARD_UNITS) &&
        (var = ClimaAnalysis.set_units(var, STANDARD_UNITS[var_units]))

    # Functions in ClimaAnalysis can mutate the short name. Calibration uses
    # short names to check the observational and simulation data, so we keep the
    # same short name as before.
    ClimaAnalysis.set_short_name!(var, short_name)
    return var
end

"""
    CERESDataLoader

A struct for loading preprocessed CERES data as `OutputVar`s.
"""
struct CERESDataLoader <: AbstractDataLoader
    """A catalog built from NetCDF files, designed to initialize `OutputVar`s.
    See ClimaAnalysis documentation for more information about NCCatalog."""
    catalog::NCCatalog

    """A list of available variables to load."""
    available_vars::Set{String}
end

const CERES_TO_CLIMA_NAMES = [
    "toa_sw_all_mon" => "rsut",
    "toa_sw_clr_t_mon" => "rsutcs",
    "toa_lw_all_mon" => "rlut",
    "toa_lw_clr_t_mon" => "rlutcs",
    "toa_net_all_mon" => "rtmt",
]
const CERES_DERIVED_VARS = Set(["swcre", "lwcre"])

"""
    CERESDataLoader(; ceres_to_clima_names = CERES_TO_CLIMA_NAMES)

Construct a data loader which you can used to load preprocessed CERES monthly
time-averaged TOA radiation data in `OutputVar`, where
- the short name and units match CliMA conventions,
- the latitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th).

In addition to the variables in `CERES_TO_CLIMA_NAMES`, the following derived
cloud radiative effect (CRE) variables are available:
- `swcre = rsutcs - rsut` (shortwave cloud radiative effect)
- `lwcre = rlutcs - rlut` (longwave cloud radiative effect)

The CERES data comes from the `radiation_obs` artifact. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/radiation_obs)
for more information about this artifact.

The keyword argument `ceres_to_clima_names` is a vector of pairs mapping
CERES name to CliMA name.
"""
function CERESDataLoader(; ceres_to_clima_names = CERES_TO_CLIMA_NAMES)
    artifact_dir = @clima_artifact("radiation_obs")
    ceres_file = joinpath(artifact_dir, "CERES_EBAF_Ed4.2.1_Subset_200003-202512.nc")

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, ceres_file, ceres_to_clima_names...)
    all_vars = Set(last.(ceres_to_clima_names)) ∪ CERES_DERIVED_VARS
    return CERESDataLoader(catalog, all_vars)
end

"""
    get(loader::CERESDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the CERES
dataset.
"""
function Base.get(loader::CERESDataLoader, short_name::String)
    (; available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, add it to CERES_TO_CLIMA_NAMES as a pair mapping CERES name to CliMA name and create a new CERESDataLoader",
    )
    return _get(loader, Val(Symbol(short_name)))
end

# Helper functions to support getting swcre and lwcre
function _get(loader::CERESDataLoader, ::Val{short_name}) where {short_name}
    var = get(
        loader.catalog,
        string(short_name);
        var_kwargs = (shift_by = Dates.firstdayofmonth,),
    )
    return preprocess(loader, var, Val(short_name))
end

function _get(loader::CERESDataLoader, ::Val{:swcre})
    rsutcs = get(loader, "rsutcs")
    rsut = get(loader, "rsut")
    result = rsutcs - rsut
    ClimaAnalysis.set_short_name!(result, "swcre")
    return preprocess(loader, result, Val(:swcre))
end

function _get(loader::CERESDataLoader, ::Val{:lwcre})
    rlutcs = get(loader, "rlutcs")
    rlut = get(loader, "rlut")
    result = rlutcs - rlut
    ClimaAnalysis.set_short_name!(result, "lwcre")
    return preprocess(loader, result, Val(:lwcre))
end

"""
    preprocess(::CERESDataLoader, var, ::Val{varname}) where {varname}

Preprocess `var` with short name `varname`.
"""
preprocess(::CERESDataLoader, var, ::Val{:rsut}) = _preprocess_var(var)
preprocess(::CERESDataLoader, var, ::Val{:rsutcs}) = _preprocess_var(var)
preprocess(::CERESDataLoader, var, ::Val{:rlut}) = _preprocess_var(var)
preprocess(::CERESDataLoader, var, ::Val{:rlutcs}) = _preprocess_var(var)
preprocess(::CERESDataLoader, var, ::Val{:rtmt}) = _preprocess_var(var)
# These variables don't require more postprocessing so we return them as it
preprocess(::CERESDataLoader, var, ::Val{:swcre}) = var
preprocess(::CERESDataLoader, var, ::Val{:lwcre}) = var

"""
    GPCPLoader

A struct for loading preprocessed GPCP data as `OutputVar`s.
"""
struct GPCPDataLoader <: AbstractDataLoader
    catalog::NCCatalog
    available_vars::Set{String}
end

const GPCP_TO_CLIMA_NAMES = ["precip" => "pr"]

"""
    GPCPDataLoader(; gpcp_to_clima_names = GPCP_TO_CLIMA_NAMES)

Construct a data loader which you can used to load preprocessed GPCP monthly
time-averaged precipitation data in `OutputVar`, where
- the short name and sign of the data match CliMA conventions
- the longitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th).

The GPCP data comes from the
`precipitation_obs` artifact. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/precipitation_obs)
for more information about this artifact.

Note that the units of precipitation or `pr` are `mm/day` from this dataset. In
CliMA, the units of `pr` are `kg m^-2 s^-1`.

The keyword argument `gpcp_to_clima_names` is a vector of pairs mapping
GPCP name to CliMA name.
"""
function GPCPDataLoader(; gpcp_to_clima_names = GPCP_TO_CLIMA_NAMES)
    artifact_dir = @clima_artifact("precipitation_obs")
    precip_file = joinpath(artifact_dir, "precip.mon.mean.nc")

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, precip_file, gpcp_to_clima_names...)
    return GPCPDataLoader(catalog, Set(last.(gpcp_to_clima_names)))
end

"""
    get(loader::GPCPDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the GPCP
dataset.
"""
function Base.get(loader::GPCPDataLoader, short_name::String)
    (; catalog, available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, pass it to gpcp_to_clima_names as a pair mapping GPCP name to CliMA name and create a new GPCPDataLoader",
    )
    var = get(catalog, short_name; var_kwargs = (shift_by = Dates.firstdayofmonth,))
    return preprocess(loader, var, Val(Symbol(short_name)))
end

preprocess(::GPCPDataLoader, var, ::Val{:pr}) = _preprocess_var(var, flip_sign = true)

"""
    ERA5PressureLevelDataLoader

A struct for loading preprocessed ERA5 data on pressure levels as `OutputVar`s.
"""
struct ERA5PressureLevelDataLoader <: AbstractDataLoader
    catalog::NCCatalog
    available_vars::Set{String}
end

const ERA5_PRESSURE_LEVEL_TO_CLIMA_NAMES = ["t" => "ta", "q" => "hus", "r" => "hur"]

"""
    ERA5PressureLevelDataLoader(;
        era5_pressure_level_to_clima_names = ERA5_PRESSURE_LEVEL_TO_CLIMA_NAMES)

Construct a data loader which you can used to load preprocessed monthly
time-averaged ERA5 data on pressure levels in `OutputVar`, where
- the short name and sign of the data match CliMA conventions,
- the latitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th).

Note that the units of unitless `OutputVar`s are `"unitless"` rather than the
empty string as ClimaAnalysis consider the empty string as missing units.

The ERA5 data comes from the `era5_monthly_averages_pressure_levels_1979_2024`
artifact. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/era5_monthly_averages_pressure_levels_1979_2024)
for more information about this artifact.

The keyword argument `era5_pressure_level_to_clima_names` is a vector of pairs mapping
ERA5 name to CliMA name.
"""
function ERA5PressureLevelDataLoader(;
    era5_pressure_level_to_clima_names = ERA5_PRESSURE_LEVEL_TO_CLIMA_NAMES,
)
    artifact_dir = @clima_artifact"era5_monthly_averages_pressure_levels_1979_2024"
    era5_file =
        joinpath(artifact_dir, "era5_monthly_averages_pressure_levels_197901-202410.nc")

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, era5_file, era5_pressure_level_to_clima_names...)
    return ERA5PressureLevelDataLoader(
        catalog,
        Set(last.(era5_pressure_level_to_clima_names)),
    )
end

"""
    get(loader::ERA5PressureLevelDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the ERA5
pressure levels dataset.
"""
function Base.get(loader::ERA5PressureLevelDataLoader, short_name::String)
    (; catalog, available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, pass it to era5_pressure_level_to_clima_names as a pair mapping ERA5 name to CliMA name and create a new ERA5PressureLevelDataLoader",
    )
    var = get(catalog, short_name; var_kwargs = (shift_by = Dates.firstdayofmonth,))
    return preprocess(loader, var, Val(Symbol(short_name)))
end

preprocess(::ERA5PressureLevelDataLoader, var, ::Val{:ta}) = _preprocess_var(var)
preprocess(::ERA5PressureLevelDataLoader, var, ::Val{:hus}) = _preprocess_var(var)
function preprocess(::ERA5PressureLevelDataLoader, var, ::Val{:hur})
    var = _preprocess_var(var)
    # Convert from percentages (e.g. 120%) to decimal (1.20)
    var = ClimaAnalysis.convert_units(var, "unitless", conversion_function = x -> 0.01 * x)
    return var
end

"""
    ModisDataLoader

A struct for loading preprocessed MODIS data on pressure levels as `OutputVar`s.
"""
struct ModisDataLoader <: AbstractDataLoader
    catalog::NCCatalog
    available_vars::Set{String}
end

const MODIS_TO_CLIMA_NAMES = ["lwp" => "lwp", "iwp" => "clivi"]

"""
    ModisDataLoader(;
        modis_to_clima_names = MODIS_TO_CLIMA_NAMES,
    )

Construct a data loader which you can used to load preprocessed monthly time-averaged
MODIS data on single levels in `OutputVar`, where
- the short name and sign of the data match CliMA conventions,
- the latitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th).

For `lwp` and `clivi`, there are `NaN`s in the data. These `NaN`s was imputted
with mean of the non-`NaN` data for the dataset.

The MODIS data comes from the `modis_lwp_iwp` artifact. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/modis_lwp_iwp/)
for more information about this artifact.

The keyword argument `modis_to_clima_names` is a vector of pairs mapping
MODIS name to CliMA name.
"""
function ModisDataLoader(; modis_to_clima_names = MODIS_TO_CLIMA_NAMES)
    artifact_dir = @clima_artifact"modis_lwp_iwp"
    modis_file = joinpath(artifact_dir, "modis_lwp_iwp.nc")

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, modis_file, modis_to_clima_names...)
    return ModisDataLoader(catalog, Set(last.(modis_to_clima_names)))
end

"""
    get(loader::ModisDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the MODIS
dataset.
"""
function Base.get(loader::ModisDataLoader, short_name::String)
    (; catalog, available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, pass it to modis_to_clima_names as a pair mapping ERA5 name to CliMA name and create a new ModisDataLoader",
    )
    var = get(catalog, short_name; var_kwargs = (shift_by = Dates.firstdayofmonth,))
    return preprocess(loader, var, Val(Symbol(short_name)))
end

function preprocess(::ModisDataLoader, var, ::Union{Val{:clivi}, Val{:lwp}})
    var = _preprocess_var(var)
    not_nans = filter(!isnan, var.data)
    global_mean = sum(not_nans) / length(not_nans)
    @info "$(ClimaAnalysis.short_name(var)): Imputing global mean $global_mean for NaNs"
    replace!(x -> isnan(x) ? global_mean : x, var)
    return var
end

"""
    CalipsoDataLoader

A struct for loading preprocessed CALIPSO/CloudSat cloud fraction data on altitude
levels as `OutputVar`s.
"""
struct CalipsoDataLoader <: AbstractDataLoader
    catalog::NCCatalog
    available_vars::Set{String}
end

const CALIPSO_TO_CLIMA_NAMES = ["cloud_fraction_on_levels" => "cl"]

"""
    CalipsoDataLoader(; calipso_to_clima_names = CALIPSO_TO_CLIMA_NAMES)

Construct a data loader which you can used to load preprocessed monthly CALIPSO/CloudSat
cloud fraction on altitude levels in `OutputVar`, where
- the short name and units match CliMA conventions,
- the latitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th),
- values are fractions in [0, 1]

The CALIPSO/CloudSat data comes from the `calipso_cloudsat` artifact, which
repackages the 3S-GEOPROF-COMB dataset. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/calipso_cloudsat)
for more information about this artifact.

The keyword argument `calipso_to_clima_names` is a vector of pairs mapping
CALIPSO/CloudSat variable name to CliMA name.
"""
function CalipsoDataLoader(; calipso_to_clima_names = CALIPSO_TO_CLIMA_NAMES)
    artifact_dir = @clima_artifact("calipso_cloudsat")
    monthly_file = joinpath(artifact_dir, "radarlidar_monthly_2.5x2.5.nc")

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, monthly_file, calipso_to_clima_names...)
    return CalipsoDataLoader(catalog, Set(last.(calipso_to_clima_names)))
end

"""
    get(loader::CalipsoDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the
CALIPSO/CloudSat dataset.
"""
function Base.get(loader::CalipsoDataLoader, short_name::String)
    (; catalog, available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, pass it to calipso_to_clima_names as a pair mapping CALIPSO/CloudSat name to CliMA name and create a new CalipsoDataLoader",
    )
    var = get(catalog, short_name; var_kwargs = (shift_by = Dates.firstdayofmonth,))
    return preprocess(loader, var, Val(Symbol(short_name)))
end

"""
    preprocess(::CalipsoDataLoader, var, ::Val{varname}) where {varname}

Preprocess `var` with short name `varname`.
"""
function preprocess(::CalipsoDataLoader, var, ::Val{:cl})
    # Select "All cases" doop. The axis is ["DO-OP observable", "All cases"], so this is
    # index 2. Index 1 is the daylight-only subset, which reads 0.05-0.08 lower than All
    # cases, while the model's `cl` covers the full diurnal cycle.
    var = ClimaAnalysis.slice(var; doop = 2, by = ClimaAnalysis.Index())
    var = _preprocess_var(var)
    # Convert from percentage (0–100) to fraction (0–1)
    var = ClimaAnalysis.convert_units(var, "unitless"; conversion_function = x -> x / 100)
    # Impute missing and NaN values with the global mean in one pass
    T = nonmissingtype(eltype(var.data))
    valid = filter(x -> !ismissing(x) && !isnan(x), vec(var.data))
    global_mean = T(sum(valid) / length(valid))
    @info "$(ClimaAnalysis.short_name(var)): Imputing global mean $global_mean for missing/NaN values"
    return ClimaAnalysis.remake(
        var;
        data = map(x -> (ismissing(x) || isnan(x)) ? global_mean : T(x), var.data),
    )
end

"""
    MACDataLoader

A struct for loading preprocessed MAC data on pressure levels as `OutputVar`s.
"""
struct MACDataLoader <: AbstractDataLoader
    catalog::NCCatalog
    available_vars::Set{String}
end

const MAC_TO_CLIMA_NAMES = ["cloudlwp" => "lwp"]

"""
    MACDataLoader(;
        mac_to_clima_names = MAC_TO_CLIMA_NAMES,
    )

Construct a data loader which you can used to load preprocessed monthly time-averaged
MAC data on single levels in `OutputVar`, where
- the short name and sign of the data match CliMA conventions,
- the latitudes are shifted to be -180 to 180 degrees,
- the times are at the start of the time period (e.g. the time average of
  January is on the first of January instead of January 15th).

The dataset contains missing values (the file's `_FillValue`). Unlike the
MODIS and CALIPSO loaders, these are left in place and not imputed.

The MAC data comes from the `mac_lwp` artifact. See
[ClimaArtifacts](https://github.com/CliMA/ClimaArtifacts/tree/main/mac_lwp/)
for more information about this artifact.

The keyword argument `mac_to_clima_names` is a vector of pairs mapping
MAC name to CliMA name.
"""
function MACDataLoader(; mac_to_clima_names = MAC_TO_CLIMA_NAMES)
    artifact_dir = @clima_artifact"mac_lwp"
    mac_file = joinpath(artifact_dir, "mac_lwp.nc")

    catalog = NCCatalog()
    ClimaAnalysis.add_file!(catalog, mac_file, mac_to_clima_names...)
    return MACDataLoader(catalog, Set(last.(mac_to_clima_names)))
end

"""
    get(loader::MACDataLoader, short_name::String)

Get the preprocessed `OutputVar` with the name `short_name` from the MAC
dataset.
"""
function Base.get(loader::MACDataLoader, short_name::String)
    (; catalog, available_vars) = loader
    short_name in available_vars || error(
        "$short_name is not available to load. To add this variable, pass it to mac_to_clima_names as a pair mapping var name to CliMA name and create a new MACDataLoader",
    )
    var = get(catalog, short_name; var_kwargs = (shift_by = Dates.firstdayofmonth,))
    return preprocess(loader, var, Val(Symbol(short_name)))
end

function preprocess(::MACDataLoader, var, ::Union{Val{:iwp}, Val{:lwp}})
    var = _preprocess_var(var)
    var = ClimaAnalysis.convert_units(var, "kg m^-2", conversion_function = x -> 0.001 * x)
    return drop_empty_times(var)
end

"""
    drop_empty_times(var; max_nan_frac = 0.99)

Drop the times of `var` whose data is more than `max_nan_frac` `NaN`.

A month with essentially no retrievals is not an observation, and it poisons anything that
takes a mask across times: MAC `lwp` has one such month (1988-01, 99.97% `NaN`) against a
median of 49.9% for the rest, which is just its ocean mask. Unifying the `NaN` mask over
the record without dropping it leaves the field entirely empty.

The default is not sensitive. MAC's other months span 47.2% to 56.1% `NaN`, so every
threshold from 0.6 to 0.99 drops that one month and nothing else. Lowering it past the
gap, to 0.55, would drop two further months that are merely below average, which trades
samples for area and is a different decision from dropping empty ones.
"""
function drop_empty_times(var; max_nan_frac = 0.99)
    ClimaAnalysis.has_time(var) || return var
    n_times = length(ClimaAnalysis.times(var))
    keep = filter(1:n_times) do index
        slice = ClimaAnalysis.view_select(var; by = ClimaAnalysis.Index(), time = index)
        count(isnan, slice.data) / length(slice.data) <= max_nan_frac
    end
    length(keep) == n_times && return var
    isempty(keep) && error(
        "Every time of $(ClimaAnalysis.short_name(var)) is more than $(100max_nan_frac)% NaN",
    )
    @info "Dropping $(n_times - length(keep)) empty time(s) from $(ClimaAnalysis.short_name(var))"
    return ClimaAnalysis.select(var; by = ClimaAnalysis.Index(), time = keep)
end

available_vars(::Type{ERA5DataLoader}) = Set(last.(ERA5_TO_CLIMA_NAMES))
available_vars(::Type{CERESDataLoader}) =
    Set(last.(CERES_TO_CLIMA_NAMES)) ∪ CERES_DERIVED_VARS
available_vars(::Type{GPCPDataLoader}) = Set(last.(GPCP_TO_CLIMA_NAMES))
available_vars(::Type{ERA5PressureLevelDataLoader}) =
    Set(last.(ERA5_PRESSURE_LEVEL_TO_CLIMA_NAMES))
available_vars(::Type{ModisDataLoader}) = Set(last.(MODIS_TO_CLIMA_NAMES))
available_vars(::Type{CalipsoDataLoader}) = Set(last.(CALIPSO_TO_CLIMA_NAMES))
available_vars(::Type{MACDataLoader}) = Set(last.(MAC_TO_CLIMA_NAMES))

"""
    default_data_loader()

Lazy `CompositeDataLoader` for all default calibration observations. Each underlying loader
and its artifact are resolved only when one of its variables is requested.
"""
function default_data_loader()
    return CompositeDataLoader(
        ERA5PressureLevelDataLoader,
        ERA5DataLoader,
        CERESDataLoader,
        ModisDataLoader,
        MACDataLoader,
        GPCPDataLoader;
        # MODIS also provides `lwp`; MAC's is the one used.
        varname_to_loader = Dict("lwp" => MACDataLoader),
    )
end

"""
    model_var(simdir, short_name)

The model's time averages of `short_name` from the diagnostics in `simdir`, as a vector of
`OutputVar`s, in the units and sign convention of the observation of the same name in
`default_data_loader`. A field output on both pressure and altitude coordinates gives one
`OutputVar` for each.

The averaging period is the one the model configuration sets for the field (see
[`average_period`](@ref)), and it has to match the time resolution of the observations.

Fields the model does not output directly, or outputs in other units, have their own method
on `Val(Symbol(short_name))`: add one alongside the observation's loader for a new field.
"""
model_var(simdir, short_name::String) = model_var(simdir, Val(Symbol(short_name)))

function model_var(simdir, ::Val{short_name}) where {short_name}
    name = string(short_name)
    period = average_period(simdir, name)
    coord_types = ClimaAnalysis.available_coord_types(
        simdir;
        short_name = name,
        reduction = "average",
        period,
    )
    return [
        get(simdir; short_name = name, reduction = "average", period, coord_type) for
        coord_type in coord_types
    ]
end

"""
    average_period(simdir, short_name)

The period over which the diagnostics in `simdir` average `short_name`, for example `"1M"`.
Errors unless there is exactly one. Set the period in the model configuration: by default,
simulations shorter than 90 days average over less than a month.
"""
function average_period(simdir, short_name)
    periods = ClimaAnalysis.available_periods(simdir; short_name, reduction = "average")
    length(periods) == 1 || error(
        "The diagnostics average $short_name over multiple periods $periods. The calibration \
        can not assume which one to use, so set it in the model configuration.",
    )
    return only(periods)
end

time_average(simdir, name) = get(
    simdir;
    short_name = name,
    reduction = "average",
    period = average_period(simdir, name),
)

"""
    radiative_flux_combination(var, short_name)

`var`, a sum or difference of radiative fluxes such as `rsutcs - rsut`, named
`short_name`, as a one-element vector. Arithmetic on `OutputVar`s keeps the units only when
every input has the same units, so this errors unless all of the fluxes were in W m^-2.
"""
function radiative_flux_combination(var, short_name)
    units = ClimaAnalysis.units(var)
    units == "W m^-2" ||
        error("$short_name is made from fluxes not all in W m^-2 (got units \"$units\")")
    ClimaAnalysis.set_short_name!(var, short_name)
    return [var]
end

# These are fluxes at the top of the atmosphere, so they have no vertical coordinate.
model_var(simdir, ::Val{:swcre}) = radiative_flux_combination(
    time_average(simdir, "rsutcs") - time_average(simdir, "rsut"),
    "swcre",
)
model_var(simdir, ::Val{:lwcre}) = radiative_flux_combination(
    time_average(simdir, "rlutcs") - time_average(simdir, "rlut"),
    "lwcre",
)
# Net downward radiation at the top of the atmosphere.
model_var(simdir, ::Val{:rtmt}) = radiative_flux_combination(
    time_average(simdir, "rsdt") - time_average(simdir, "rsut") -
    time_average(simdir, "rlut"),
    "rtmt",
)

# The model's precipitation is kg m^-2 s^-1. GPCP is mm/day, and its loader gives it the
# model's sign convention, so only the magnitude is converted.
function model_var(simdir, ::Val{:pr})
    pr = time_average(simdir, "pr")
    units = ClimaAnalysis.units(pr)
    units == "kg m^-2 s^-1" || error("Expected pr in kg m^-2 s^-1, got \"$units\"")
    pr.data .*= 86400
    ClimaAnalysis.set_units!(pr, "mm/day")
    return [pr]
end

"""
    regrid_to_model_levels(obs_var, model_altitudes)

Regrid `obs_var` from dataset altitude levels to `model_altitudes` using a
Gaussian-weighted average along the altitude dimension.

For each model level `k` with altitude `z_k`, the regridded value is:

    obs(z_k) = sum_i w_i(k) * obs(z_i)

where the sum is over all dataset levels `i` with altitude `z_i`, and the
normalized weight is:

    w_i(k) = exp(-(z_i - z_k)^2 / (2 * sigma_k^2)) / Z_k
    Z_k     = sum_j exp(-(z_j - z_k)^2 / (2 * sigma_k^2))

The bandwidth `sigma_k` is half the spacing between neighboring model levels:

    sigma_k = 0.5 * (z_{k+1} - z_{k-1})   (interior levels)
    sigma_1 = 0.5 * (z_2 - z_1)            (lower boundary)
    sigma_K = 0.5 * (z_K - z_{K-1})        (upper boundary)

All other dimensions (lon, lat, time, …) are left unchanged; only the altitude
axis is replaced by `model_altitudes`.

`obs_var` must have an altitude dimension. `model_altitudes` should be in the
same units as the altitude coordinate of `obs_var` (meters above mean sea
level for the CALIPSO/CloudSat dataset).
"""
function regrid_to_model_levels(obs_var::ClimaAnalysis.OutputVar, model_altitudes)
    ClimaAnalysis.has_altitude(obs_var) || error(
        "obs_var with short name $(short_name(obs_var)) is missing the altitude dimension",
    )
    alt_name = ClimaAnalysis.altitude_name(obs_var)
    alt_axis = obs_var.dim2index[alt_name]
    z_i = ClimaAnalysis.altitudes(obs_var)
    z_k = model_altitudes
    K = length(z_k)

    # Compute sigma for each model level (half the central finite difference)
    sigmas = map(1:K) do k
        if k == 1
            0.5 * (z_k[2] - z_k[1])
        elseif k == K
            0.5 * (z_k[K] - z_k[K - 1])
        else
            0.5 * (z_k[k + 1] - z_k[k - 1])
        end
    end

    # Allocate output array with model altitude size along alt_axis
    out_shape = ntuple(i -> i == alt_axis ? K : size(obs_var.data, i), ndims(obs_var.data))
    out_data = zeros(eltype(obs_var.data), out_shape)

    # For each model level k, compute normalized Gaussian weights over all
    # dataset levels and accumulate the weighted sum into the corresponding
    # slice of out_data
    for k in 1:K
        weights = @. exp(-(z_i - z_k[k])^2 / (2 * sigmas[k]^2))
        weights ./= sum(weights)
        out_k = selectdim(out_data, alt_axis, k)
        for (i, w) in enumerate(weights)
            out_k .+= w .* selectdim(obs_var.data, alt_axis, i)
        end
    end

    new_dims = copy(obs_var.dims)
    new_dims[alt_name] = model_altitudes
    return ClimaAnalysis.remake(obs_var; dims = new_dims, data = out_data)
end

"""
    member_config(
        config_file;
        start_date,
        stop_date,
        parameter_file,
        output_dir,
        overrides = Dict{String, Any}(),
    )

Return the configuration dictionary of one ensemble member.

The member runs from `start_date` to `stop_date` with the parameters in `parameter_file`. It
writes to `output_dir` and resumes from the checkpoints it finds there. Its diagnostics are
in [`member_diagnostics_dir`](@ref). Every other setting comes from the coupler configuration
in `config_file`, with the settings in `overrides` replaced.
"""
function member_config(
    config_file;
    start_date,
    stop_date,
    parameter_file,
    output_dir,
    overrides = Dict{String, Any}(),
)
    config_dict = ClimaCoupler.Input.get_coupler_config_dict(config_file; overrides)
    config_dict["start_date"] = Utilities.format_start_date(start_date)
    config_dict["t_end"] = "$(Dates.value(Dates.Second(stop_date - start_date)))secs"
    # Later files take precedence, so the member's parameters come last
    config_dict["coupler_toml"] = [config_dict["coupler_toml"]; parameter_file]
    config_dict["job_id"] = member_job_id(config_file)
    config_dict["coupler_output_dir"] = output_dir
    config_dict["detect_restart_files"] = true
    return config_dict
end

"""
    member_diagnostics_dir(config_file, output_dir)

Return the directory with the diagnostics of the member that [`member_config`](@ref)
configures with the same `config_file` and `output_dir`. A member that resumed from a
checkpoint has its diagnostics in several `output_XXXX` folders there, which
`ClimaAnalysis.SimDir` joins.
"""
member_diagnostics_dir(config_file, output_dir) =
    joinpath(output_dir, member_job_id(config_file))

member_job_id(config_file) = first(splitext(basename(config_file)))

"""
    setup_and_emulate_diagnostics(config_dict::AbstractDict; dt = "86400secs")

Set up and emulate producing the diagnostics of the coupled model simulation
specified by the `config_dict`. Returns the `CoupledSimulation` after simulating
the diagnostics.

This is analogous to [`SimCoordinator.setup_and_run`](@ref) and is meant a
drop-in replacement for starting a simulation that will produce only
diagnostics. Note this function is primarily intended for testing, not running
or viewing meaningful simulations.

By default, the size of the time step will be set to one day.

!!! note "Atmos diagnostics"
    This only supports simulating the creation of atmos diagnostics.

!!! note "Emulation"
    Since no actual time steps are taken, the values in the `CoupledSimulation`
    might be nonsensical.
"""
function setup_and_emulate_diagnostics(config_dict::AbstractDict; dt = "86400secs")
    config_dict["dt"] = dt
    cs = ClimaCoupler.Interfacer.CoupledSimulation(config_dict)
    emulate_diagnostics!(cs)
    return cs
end

"""
    emulate_diagnostics!(cs::ClimaCoupler.Interfacer.CoupledSimulation)

Emulate producing diagnostics for `cs`.

This only produces diagnostics for the atmos model because the calibration of
the coupled model currently uses only atmos variables.
"""
function emulate_diagnostics!(cs::ClimaCoupler.Interfacer.CoupledSimulation)
    t_end = cs.tspan[end]
    emulate_diagnostics!(cs.model_sims.atmos_sim, t_end)
end

"""
    emulate_diagnostics!(sim, t_end)

Emulate producing diagnostics for the component model `sim`.

There is only support for emulating diagnostics of the `ClimaAtmosSimulation`.
"""
function emulate_diagnostics!(sim, t_end)
    (; integrator, output_writers) = sim
    diagnostics_handler =
        integrator.callback.discrete_callbacks[end].affect!.diagnostics_handler
    while sim.integrator.t < t_end
        sim.integrator.t += integrator.dt
        ClimaDiagnostics.orchestrate_diagnostics(integrator, diagnostics_handler)
    end
    # Since the simulation never actually ran, we need to manually close the
    # writers ourselves
    foreach(close, output_writers)
    return nothing
end

include(joinpath(@__DIR__, "CalibrationTools", "reductions.jl"))

end
