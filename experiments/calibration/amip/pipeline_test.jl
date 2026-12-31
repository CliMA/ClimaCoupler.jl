# One-iteration CPU test of the calibration pipeline, run by Buildkite. It uses only one
# prior and emulates the diagnostics of the members instead of running them: the
# diagnostics have the correct metadata, but the values may be nonsensical. Every iteration
# follows the same structure, so completing one catches most errors of a full calibration.

using Dates: DateTime, Day
# These load the calibration pipeline of CalibrationTools
import CairoMakie
import ClimaAtmos
import ClimaCalibrate
import EnsembleKalmanProcesses
import GeoMakie

import ClimaCoupler
import ClimaCoupler: CalibrationTools
import EnsembleKalmanProcesses.ParameterDistributions as PD

config = CalibrationTools.CalibrateConfig(;
    config_file = joinpath(
        pkgdir(ClimaCoupler),
        "config",
        "amip_configs",
        "amip_calibration.yml",
    ),
    # Coarse enough for CI, and with the pressure-level output of the observables
    config_overrides = Dict(
        "h_elem" => 4,
        "dt" => "180secs",
        "dt_cpl" => "180secs",
        "dt_seaice" => "180secs",
        "mode_name" => "subseasonal",
        "land_temperature_anomaly" => "nothing",
        "extra_atmos_diagnostics" => [
            Dict(
                "short_name" => [
                    "tas",
                    "pr",
                    "mslp",
                    "rsut",
                    "rsutcs",
                    "rlut",
                    "rlutcs",
                    "rsdt",
                    "lwp",
                ],
                "period" => "monthly",
                "reduction_time" => "average",
            ),
            Dict(
                "short_name" => ["ta", "hur", "pfull"],
                "period" => "monthly",
                "reduction_time" => "average",
                "pressure_coordinates" => true,
                "compute_every" => "6hours",
            ),
        ],
    ),
    observables = [
        CalibrationTools.Observable(
            name = "ta",
            reduce = CalibrationTools.zonal_average,
            model_error_fraction = 0.05,
        ),
        CalibrationTools.Observable(
            name = "hur",
            reduce = CalibrationTools.zonal_average,
            model_error_fraction = 0.05,
        ),
    ],
    pressure_levels = 100.0 .* [200.0, 500.0, 850.0],  # Pa
    n_iterations = 1,
    # October 2010 has initial conditions in the wxquest_initial_conditions artifact. The
    # noise covariance is the spread over ten Octobers; identical dates would give none.
    sample_date_ranges = [(DateTime(2010, 10, 1), DateTime(2010, 11, 1))],
    covariance_date_ranges = [(DateTime(y, 10, 1), DateTime(y, 11, 1)) for y in 2001:2010],
    spinup = Day(0),
    # On Derecho, it is preferable to save the calibration output to scratch.
    output_dir = joinpath(pkgdir(ClimaCoupler), "amip_calibration"),
    priors = PD.combine_distributions([
        PD.constrained_gaussian("precipitation_timescale", 1200, 300, 300, 2400),
    ]),
    worker_walltime = 60,
)

if abspath(PROGRAM_FILE) == @__FILE__
    CalibrationTools.generate_observations(config)
    # The members run one after another in this process, so that CI does not submit Slurm
    # jobs from inside its own allocation
    CalibrationTools.calibrate(
        config;
        backend = ClimaCalibrate.JuliaBackend(),
        emulate_diagnostics = true,
    )
end
