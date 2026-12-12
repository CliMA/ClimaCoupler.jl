# Input

The `Input` module provides functions for parsing command-line arguments and loading
configuration files for ClimaCoupler simulations.

## Providing Configuration Options

ClimaCoupler simulations have a variety of configuration options, which are
described in the section [Available Configuration Options](#available-configuration-options) below.

Users can configure a coupled simulation through 2 main entry points:
command-line arguments and configuration files. Each method, and the
priority between them, is explained here.

Note that all of these configuration are optional; a default AMIP simulation
can be set up with the 0-argument constructor `CoupledSimulation()`.

### Configuration Files

Configuration files are YAML files that specify simulation parameters. They can be
used to specify a valid setting for any configuration option.

Note that since the atmosphere model has many configuration options on its own,
we also support providing an atmosphere-specific configuration file. As a result,
multiple configuration files can be used together:

- **Coupler config file** (`--config_file`): Main configuration file for the coupled simulation
- **Atmos config file** (`--atmos_config_file`): Optional ClimaAtmos-specific configuration
- **TOML parameter files** (`--coupler_toml`): One or more TOML files containing model parameters

All components share one set of parameters, built in layers where later layers take
precedence:

1. ClimaParams defaults
2. Component defaults: ClimaAtmos's `toml/default_parameters.toml` and, when the land model
   is ClimaLand, ClimaLand's `toml/default_parameters.toml` (duplicates between them error)
3. The `coupler_toml` files, in the order given

Sometimes, the coupler config file includes options that are not defined in ClimaCoupler.jl,
but affect only the atmosphere model. For example `output_default_diagnostics` controls
only the atmosphere diagnostics, despite its generic name. The full set of options used by
the atmosphere model can be found in the [ClimaAtmos.jl docs](https://clima.github.io/ClimaAtmos.jl/stable/config/).

When multiple config files are specified, values in the coupler config file will take
precedence over those in the atmosphere config file. This is explained in more detail
in the [Precendence of Config Files and CLI Arguments](#precendence-of-config-files-and-cli-arguments)
section below.

### Parameter TOML Files

Analogous to configuration files, which specify simulation options such as component models or
parameterizations to use, ClimaCoupler also accepts optional TOML files of parameter values.

If a TOML file is provided, the default parameter values will be overwritten by the values
specified in the TOML. If no TOML file is provided, default parameter values will be used.

Parameter overrides for coupled runs must be passed via `coupler_toml`; setting `toml` in
an atmosphere config file is not supported.

### Command-Line Input (CLI) Arguments

Command-line arguments can be provided when running a simulation:

```bash
julia run_simulation.jl --config_file="path/to/config.yml" --job_id="amip_default"
```

Typically, we rely mostly on configuration files, and provide only the `config_file`
and `job_id` via CLI arguments, though if desired any input can be specified in the command line.
All available options and their defaults can be viewed by running with `--help`.

### Precendence of Config Files and CLI Arguments

Users have the ability to specify arguments via both CLI arguments and configuration
files for any given simulation. If this is done, the options are merged
with the following precedence (from lowest to highest priority):

1. **ClimaAtmos defaults** - Default values from the ClimaAtmos package
2. **ClimaCoupler defaults** - Default values defined in [`argparse_settings()`](@ref)
3. **Command-line arguments** - Arguments passed via the command line
4. **ClimaAtmos configuration file** - YAML file specified via `--atmos_config_file` or in the coupler config file
5. **ClimaCoupler configuration file** - YAML file specified via `--config_file` (default: `config/ci_configs/amip_default.yml`)

## Available Configuration Options

The following table lists all available command-line arguments organized by category:

#### Simulation-identifying information

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--config_file` | String | `config/ci_configs/amip_default.yml` | Any valid file path | YAML file used to set the configuration of the coupled model |
| `--job_id` | String | `nothing` | Any string | A unique identifier for this run, defaults to the config file name |
| `--print_config_dict` | Bool | `true` | `true`, `false` | Whether to print the final configuration dictionary |
| `--mode_name` | String | `"amip"` | `cmip`, `amip`, `subseasonal`, `slabplanet`, `slabplanet_aqua`, `slabplanet_terra` | Mode of coupled simulation |
| `--coupler_toml` | Vector{String} | `[]` | Any list of valid TOML file paths | Optional list of paths to TOML files used to overwrite default model parameters |

Note: the `mode_name` determines which Julia environment to use. Use `experiments/AMIP` for all modes except `cmip`, which requires `experiments/CMIP`. See the [Julia Environments](@ref) section in Models for details.

#### Computational simulation setup

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--unique_seed` | Bool | `false` | `true`, `false` | Whether to set the random number seed to a unique value |
| `--FLOAT_TYPE` | String | `"Float64"` | `Float64`, `Float32` | Floating point precision |
| `--device` | String | `"auto"` | `auto`, `CPUSingleThreaded`, `CPUMultiThreaded`, `CUDADevice` | Device type to control running on CPU or GPU |
| `--step_concurrently` | Bool | `false` | `true`, `false` | Step sea ice and ocean in their own task while land and atmosphere step; only worthwhile on a GPU. See [SimCoordinator](@ref) |
| `--overlap_slow_surfaces` | Bool | `false` | `true`, `false` | Run each ocean/sea ice step across the coupling steps it spans, so the atmosphere sees a lagged ocean; requires `step_concurrently`. See [SimCoordinator](@ref) |

#### Time information

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--use_itime` | Bool | `true` | `true`, `false` | Whether to use ClimaUtilities ITime (integer time) or Float64 |
| `--t_end` | String | `"800secs"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | End time of the simulation, relative to the start date |
| `--t_start` | String | `"0secs"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Start time of the simulation, relative to the start date |
| `--start_date` | String | `"20000101"` | `"YYYYMMDD"` or `"YYYYMMDD-HHMM"` | Start date (and optional UTC time) of the simulation |
| `--dt_cpl` | String | `"400secs"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Coupling time step |
| `--dt` | String | `"400secs"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Component model time step (used if individual component dt's not specified) |
| `--dt_atmos` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Atmos simulation time step (alternative to `dt`) |
| `--dt_land` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Land simulation time step (alternative to `dt`) |
| `--dt_ocean` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Ocean simulation time step (alternative to `dt`) |
| `--dt_seaice` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Sea ice simulation time step (alternative to `dt`) |
| `--checkpoint_dt` | String | `"90days"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Inf"` | Time interval for checkpointing |
| `--walltime_dt` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"`, `"never"` | Time interval for walltime reporting. Defaults to a tenth of the simulation length, at most 30 days. Set to `"never"` to disable. |
| `--walltime_debug` | Bool | `false` | `true`, `false` | Also report the walltime on every coupling step whose number is a power of two (1, 2, 4, 8, ...), in addition to the `walltime_dt` interval. If `walltime_dt` is `"never"`, this is the only reporting. |

Note: If any component model-specific timestep is specified, _all_ component-model
specific timesteps should be specified, rather than only `dt`.

#### Space information

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--h_elem` | Int | `16` | Any positive integer | Number of horizontal elements to use for the atmosphere horizontal space, which is also the coupler boundary space |
| `--nh_poly` | Int | `3` | Any non-negative integer | Polynomial order to use for the atmosphere horizontal space, which is also the coupler boundary space |

#### Restart information

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--detect_restart_files` | Bool | `false` | `true`, `false` | Whether to automatically use restart files if available |
| `--restart_dir` | String | `nothing` | Any valid directory path | Directory containing restart files |
| `--restart_t` | Int | `nothing` | Any integer (seconds) | Time in seconds rounded to nearest index to use at `t_start` for restarted simulation |
| `--restart_cache` | Bool | `true` | `true`, `false` | Whether to read the cache from the restart file if available |
| `--save_cache` | Bool | `true` | `true`, `false` | Whether to save the state and cache or only the state when checkpointing |

#### Diagnostics and output

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--use_coupler_diagnostics` | Bool | `true` | `true`, `false` | Whether to compute and output coupler diagnostics |
| `--coupler_diagnostics_period` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"` | Time interval between coupler diagnostic outputs. If unset, the period is auto-derived from the simulation duration. |
| `--coupler_diagnostics_reduction` | String | `"average"` | `average`, `instantaneous`, `max`, `min` | Reduction mode for coupler diagnostic outputs |
| `--coupler_output_dir` | String | `"output"` | Any valid directory path | Directory to save output files |



#### Conservation and RMSE checks

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--energy_check` | Bool | `false` | `true`, `false` | Whether to check energy conservation |
| `--conservation_softfail` | Bool | `false` | `true`, `false` | Whether to soft fail on conservation errors |
| `--rmse_check` | Bool | `false` | `true`, `false` | Whether to check RMSE of some physical fields |

#### ClimaAtmos specific

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--surface_setup` | String | `"PrescribedSurface"` | `PrescribedSurface`, `DefaultMoninObukhov` | Triggers ClimaAtmos into coupled mode |
| `--atmos_config_file` | String | `nothing` | Any valid file path | Optional YAML file used to overwrite default model parameters |
| `--atmos_progress_interval` | String | `"never"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"`, `"never"` | Time interval for printing atmosphere progress information. Set to `"never"` to disable. |
| `--albedo_model` | String | `"CouplerAlbedo"` | `ConstantAlbedo`, `RegressionFunctionAlbedo`, `CouplerAlbedo` | Type of albedo model |
| `--extra_atmos_diagnostics` | Vector{Dict{Any, Any}} | `[]` | List of dictionaries | List of dictionaries containing information about additional atmosphere diagnostics to output |

#### ClimaLand specific

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--land_model` | String | `"bucket"` | `bucket`, `integrated` | Land model to use |
| `--use_land_diagnostics` | Bool | `true` | `true`, `false` | Whether to compute and output land model diagnostics |
| `--land_progress_interval` | String | `"never"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"`, `"never"` | Time interval for printing land progress information. Set to `"never"` to disable. |
| `--land_diagnostics_period` | String | `"1months"` | `"30mins"`, `"1hours"`, `"1days"`, `"10days"`, `"1months"` | Time interval between land diagnostic outputs. ClimaLand's diagnostics API only accepts a fixed set of periods, so the values listed here are the only supported options. |
| `--land_diagnostics_reduction` | String | `"average"` | `average`, `instantaneous`, `max`, `min` | Reduction type for land diagnostic outputs |
| `--land_spun_up_ic` | Bool | `false` | `true`, `false` | Whether to use integrated land initial conditions from spun up state |
| `--era5_land_psi_match_frac` | Float64 | `0.0` | Finite value in `[0, 1]` | Blend weight for bounded HTESSEL-to-`vanGenuchten` matric-potential matching of ERA5-Land soil moisture and canopy-water equilibration to root-zone soil pressure head when initializing the integrated land model from ERA5-Land (`land_spun_up_ic = false` and `era5_initial_condition_dir` set). `0.0` uses raw ERA5-Land `swvl` and saturated canopy water. |
| `--lai_source` | String | `"modis_monthly"` | `modis_monthly`, `modis_monthly_climatology` | Source for leaf area index data. `modis_monthly` uses full MODIS monthly data, `modis_monthly_climatology` uses MODIS monthly climatology with periodic calendar |
| `--bucket_albedo_type` | String | `"map_static"` | `map_static`, `function`, `map_temporal`, `era5` | Access bucket surface albedo information from data file. Use `era5` for ERA5-derived processed albedo files (requires `era5_initial_condition_dir`) |
| `--bucket_initial_condition` | String | `""` | Any valid file path | File path for a NetCDF file (read documentation about requirements). In subseasonal mode, automatically inferred from `era5_initial_condition_dir` if not specified |
| `--era5_initial_condition_dir` | String | `nothing` | Any valid directory path | Directory containing ERA5 initial condition files (subseasonal mode). Filenames inferred from `start_date`. Missing files are fetched from the Copernicus Climate Data Store by [ClimaInitialConditions.jl](https://github.com/CliMA/ClimaInitialConditions.jl) |
| `--land_fraction_source` | String | `"etopo"` | `etopo`, `era5` | Source for land fraction data. `etopo` uses ETOPO-derived landsea_mask artifact (binary), `era5` uses ERA5/IFS land fraction artifact (0.0 - 1.0), which includes large inland seas and lakes. |
| `--binary_area_fraction` | Bool | `true` | `true`, `false` | Whether to use binary (thresholded) area fractions for land and ice. When true, land fraction > eps becomes 1, and ice fraction > 0.5 becomes 1 |

#### Ice model specific

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--ice_model` | String | `"prescribed"` | `prescribed`, `clima_seaice`, `nothing` | Sea ice model to use. `clima_seaice` requires `ocean_model = "oceananigans"` |
| `--seaice_progress_interval` | String | `"never"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"`, `"never"` | Time interval for printing sea-ice progress information (ClimaSeaIce only). Set to `"never"` to disable. |
| `--seaice_diagnostic_interval` | String | `"1days"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"` | Time interval between sea-ice diagnostic outputs (ClimaSeaIce only) |
| `--seaice_diagnostic_mode` | String | `"average"` | `average`, `instantaneous` | Reduction mode for sea-ice diagnostic outputs. `average` uses `AveragedTimeInterval`, `instantaneous` uses `TimeInterval` |


#### Ocean model specific

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--ocean_model` | String | `"prescribed"` | `prescribed`, `oceananigans`, `slab`, `nothing` | Ocean model to use |
| `--evolving_ocean` | Bool | `true` | `true`, `false` | Whether to use a dynamic slab ocean model, as opposed to constant surface temperatures |
| `--simple_ocean` | Bool | `false` | `true`, `false` | Whether to use a simpler ocean model setup with Oceananigans |
| `--ocean_grid` | String | `"one_deg_tripolar"` | `one_deg_tripolar`, `orca` | Horizontal grid for the Oceananigans ocean model |
| `--ocean_float_type` | String | `"Float64"` | `Float64`, `Float32` | Float type of the Oceananigans ocean model |
| `--ocean_vertical_levels` | Int | `60` | Any positive integer | Number of vertical levels of the Oceananigans ocean model |
| `--use_intersection_grid` | Bool | `true` | `true`, `false` | Whether to use the atmosphere-ocean intersection (exchange) grid for surface fractions and ocean/sea-ice fluxes with Oceananigans. Automatically disabled for column runs and distributed (MPI) runs |
| `--sst_adjustment` | Float64 | `0.0` | Any real number | Adjustment added to the prescribed SST after conversion to Kelvin |
| `--ocean_progress_interval` | String | `"never"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"`, `"never"` | Time interval for printing ocean progress information. Set to `"never"` to disable. |
| `--ocean_diagnostic_interval` | String | `"1days"` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"` | Time interval between ocean surface diagnostic outputs (Oceananigans only) |
| `--ocean_3d_diagnostic_interval` | String | `nothing` | `"Nsecs"`, `"Nmins"`, `"Nhours"`, `"Ndays"`, `"Nmonths"` | Time interval between 3D ocean diagnostic outputs (Oceananigans only). Defaults to `ocean_diagnostic_interval` |
| `--ocean_diagnostic_mode` | String | `"average"` | `average`, `instantaneous` | Reduction mode for ocean diagnostic outputs. `average` uses `AveragedTimeInterval`, `instantaneous` uses `TimeInterval` |

#### Single-column model (SCM) settings

| Argument | Type | Default | Valid Options | Description |
|----------|------|---------|---------------|-------------|
| `--domain_type` | String | `"global"` | `global`, `column` | Domain type for the simulation. Use `column` for single-column model runs |
| `--column_latlon` | Vector{Float64} | `[0.0, 0.0]` | `[lat, lon]` in degrees | Latitude within [-90, 90] and longitude within [-180, 180] for the SCM column location |
| `--scm_surface_type` | String | `nothing` | `land`, `ocean`, `sea_ice` (required for `column`) | Select SCM surface model: enables exactly one of land, ocean, or sea ice. Ignored for global runs. |

## Input API

```@docs
Input.argparse_settings
Input.parse_commandline
Input.get_coupler_config_dict
Input.get_coupler_args
Input.get_land_fraction
```
