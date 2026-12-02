import ClimaCoupler
import ClimaCoupler: CalibrationTools
import ClimaCalibrate
import ClimaUtilities
import EnsembleKalmanProcesses as EKP
import EnsembleKalmanProcesses.ParameterDistributions as PD
using Dates

include(joinpath(pkgdir(ClimaCoupler), "experiments", "AMIP", "code_loading.jl"))

import Pkg
import Statistics

"""
    CouplerModelInterface <: ClimaCalibrate.AbstractModelInterface

A model interface struct for running the AMIP calibration pipeline.

See the ClimaCalibrate.jl documentation for the methods that
`CouplerModelInterface` should implement.
"""
struct CouplerModelInterface{C} <: ClimaCalibrate.AbstractModelInterface
    "The calibration configuration"
    config::C

    "Whether the `forward_model` emulates the diagnostics instead of running the
    simulation. The diagnostics have the correct metadata, but the values may be
    nonsensical, so this is only for testing the pipeline."
    emulate_diagnostics::Bool
end

"""
    CouplerModelInterface(config; emulate_diagnostics = false)

Construct a `CouplerModelInterface` from the calibration config `config`.
"""
CouplerModelInterface(config; emulate_diagnostics = false) =
    CouplerModelInterface(config, emulate_diagnostics)

"""
    ClimaCalibrate.forward_model(interface::CouplerModelInterface, iter, member)

Run a coupled model simulation.

This function may be called in parallel depending on the ClimaCalibrate backend
used.
"""
function ClimaCalibrate.forward_model(interface::CouplerModelInterface, iter, member)
    Pkg.status()
    (; config) = interface
    config_dict = ClimaCoupler.Input.get_coupler_config_dict(config.config_file)
    output_dir_root = config.output_dir

    (; sample_date_ranges, spinup, extend) = config
    start_date = first(sample_date_ranges[iter + 1]) - spinup
    end_date = last(sample_date_ranges[iter + 1]) + extend
    CalibrationTools.update_timespan!(config_dict, start_date, end_date)

    if haskey(ENV, "CLIMA_FILES")
        f = ClimaCalibrate.SharedFiles.BucketFiles(ENV["CLIMA_FILES"])
        ic_files = ClimaCalibrate.SharedFiles.BucketFiles(
            f.endpoint,
            f.bucket,
            "era5_initial_conditions",
        )
        ic_dir = ClimaCoupler.Input.ERA5.cache_dir()
        for name in ClimaCoupler.Input.ERA5.output_filenames(start_date)
            path = joinpath(ic_dir, name)
            isfile(path) || ClimaCalibrate.SharedFiles.download(ic_files, name, path)
        end
        config_dict["era5_initial_condition_dir"] = ic_dir
    end

    # Set member parameter file
    sampled_parameter_file = ClimaCalibrate.parameter_path(output_dir_root, iter, member)
    CalibrationTools.add_parameter_filepath!(config_dict, sampled_parameter_file)

    # Set member output directory
    member_output_dir =
        ClimaCalibrate.path_to_ensemble_member(output_dir_root, iter, member)
    config_dict["coupler_output_dir"] = member_output_dir
    config_dict["detect_restart_files"] = true
    config_dict["checkpoint_dt"] = "10days"

    ClimaCoupler.Input.update_t_start_for_restarts!(config_dict)

    @info "Simulation dates" start_date end_date

    if interface.emulate_diagnostics
        @info "Emulating diagnostics for test calibration"
        CalibrationTools.setup_and_emulate_diagnostics(config_dict)
    else
        ClimaCoupler.SimCoordinator.setup_and_run(config_dict)
    end
    # Close FileReaders' cached NetCDF handles and promote the 1D ERA5 IC so later
    # iterations on this worker reuse it instead of trying to overwrite an open file.
    ClimaUtilities.FileReaders.close_all_ncfiles()
    if haskey(config_dict, "era5_initial_condition_dir")
        ic_dir = config_dict["era5_initial_condition_dir"]
        stamp = Dates.format(start_date, "yyyymmdd_HHMM")
        ic_1d = joinpath(ic_dir, "era5_init_$(stamp).nc")
        ic_cached = joinpath(ic_dir, "era5_init_processed_internal_$(stamp).nc")
        isfile(ic_1d) && !isfile(ic_cached) && mv(ic_1d, ic_cached)
    end
    GC.gc(true)
    @info "Completed member $member"
    return nothing
end

"""
    ClimaCalibrate.model_interface_filepath(::CouplerModelInterface)

Return a filepath to the definition of the `CouplerModelInterface` struct and
all its associated methods.

This is required to use the `ClimaCalibrate.HPCBackend`s.
"""
function ClimaCalibrate.model_interface_filepath(::CouplerModelInterface)
    return @__FILE__
end

include(
    joinpath(
        pkgdir(ClimaCoupler),
        "experiments",
        "calibration",
        "amip",
        "observation_map.jl",
    ),
)

include(
    joinpath(
        pkgdir(ClimaCoupler),
        "experiments",
        "calibration",
        "amip",
        "post_analyze_iteration.jl",
    ),
)

# The config of this run and the interface this file evaluates to. With
# TEST_CALIBRATION set, the test config runs one iteration of emulated
# diagnostics.
const TEST_CALIBRATION = haskey(ENV, "TEST_CALIBRATION")
include(
    joinpath(
        pkgdir(ClimaCoupler),
        "experiments",
        "calibration",
        "amip",
        "config",
        TEST_CALIBRATION ? "pipeline_test.jl" : "son2010_cre_toa.jl",
    ),
)
CouplerModelInterface(CALIBRATE_CONFIG; emulate_diagnostics = TEST_CALIBRATION)
