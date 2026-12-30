# One-year calibration on rsut, rlut, net TOA radiation, and pr against CERES and GPCP
# (Dec 2009 to Nov 2010, 1-month spinup from 2009-11-01).

using Dates: DateTime, Month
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
    # Error scales are baseline h_elem = 12 RMSE against CERES and GPCP (fraction =
    # baseline_RMSE / observed_RMS). effective_entries = 29 gives all 10 blocks equal weight.
    observables = [
        CalibrationTools.mean_pattern_seasonal_observables(
            "rsut";
            global_mean_sd = 12.6,
            annual_pattern_fraction = 0.42,
            seasonal_cycle_fraction = 0.10,
            effective_entries = 29,
        )
        CalibrationTools.mean_pattern_seasonal_observables(
            "rlut";
            global_mean_sd = 4.8,
            annual_pattern_fraction = 0.187,
            seasonal_cycle_fraction = 0.187,
            effective_entries = 29,
        )
        CalibrationTools.mean_pattern_seasonal_observables(
            "pr";
            global_mean_sd = 0.85,
            annual_pattern_fraction = 0.316,
            seasonal_cycle_fraction = 0.534,
            effective_entries = 29,
        )
        # Net TOA radiation, whose noise is the RMSE of the h_elem = 16 longrun against CERES
        CalibrationTools.Observable(;
            name = "rtmt_global_mean",
            field = "rtmt",
            reduce = CalibrationTools.global_mean ∘ CalibrationTools.time_mean,
            noise_sd = 12.9,
            effective_entries = 29,
        )
    ],
    # ~10.7 h per 13-month GPU member.
    n_iterations = 3,
    worker_walltime = 12 * 60,
    sample_date_ranges = [(DateTime(2009, 12, 1), DateTime(2010, 12, 1))],
    covariance_date_ranges = [
        (DateTime(y, 12, 1), DateTime(y + 1, 12, 1)) for y in 2000:2022
    ],
    spinup = Month(1),
    output_dir = joinpath(pkgdir(ClimaCoupler), "amip_calibration_year2010_rsut_rlut_pr"),
    # sgs_variance defaults are tuned for h_elem 16-60, so prior centers use h_elem 12 values.
    priors = PD.combine_distributions([
        PD.constrained_gaussian(
            "cloud_liquid_water_specific_humidity_autoconversion_threshold_stratiform_scale",
            3.0,
            1.0,
            1.0,
            10.0,
        ),
        PD.constrained_gaussian(
            "cloud_ice_specific_humidity_autoconversion_threshold",
            5e-6,
            3.6e-6,
            1e-6,
            5e-5,
        ),
        PD.constrained_gaussian("ice_cloud_effective_radius", 2.5e-5, 7.5e-6, 1e-5, 5e-5),
        PD.constrained_gaussian("entr_coeff", 0.30, 0.09, 0.0, 0.55),
        PD.constrained_gaussian(
            "rain_autoconversion_timescale",
            1200.0,
            430.0,
            100.0,
            10000.0,
        ),
        PD.constrained_gaussian(
            "sgs_variance_horizontal_scale_factor",
            0.219,
            0.15,
            0.0,
            1.8,
        ),
        PD.constrained_gaussian(
            "sgs_variance_vertical_velocity_floor",
            0.2,
            0.15,
            0.0,
            2.5,
        ),
    ]),
)

if abspath(PROGRAM_FILE) == @__FILE__
    CalibrationTools.generate_observations(config)
    CalibrationTools.add_workers(config)
    CalibrationTools.calibrate(config)
end
