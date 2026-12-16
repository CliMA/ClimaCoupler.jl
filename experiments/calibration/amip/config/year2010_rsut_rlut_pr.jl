# One-year calibration on rsut, rlut, and pr against CERES and GPCP (Dec 2009 to Nov 2010,
# 1-month spinup from 2009-11-01).

using Dates: DateTime, Month
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import EnsembleKalmanProcesses.ParameterDistributions as PD

function mean_pattern_seasonal_observables(
    name;
    field = name,
    global_mean_sd,
    annual_pattern_fraction,
    seasonal_cycle_fraction,
    effective_entries,
)
    return [
        CalibrationTools.Observable(;
            name = "$(name)_global_mean",
            field,
            reduce = CalibrationTools.global_mean ∘ CalibrationTools.time_mean,
            noise_sd = global_mean_sd,
            effective_entries,
        ),
        CalibrationTools.Observable(;
            name = "$(name)_annual_pattern",
            field,
            reduce = CalibrationTools.remove_global_mean ∘ CalibrationTools.time_mean,
            model_error_fraction = annual_pattern_fraction,
            effective_entries,
        ),
        CalibrationTools.Observable(;
            name = "$(name)_seasonal_cycle",
            field,
            reduce = CalibrationTools.seasonal_anomaly,
            model_error_fraction = seasonal_cycle_fraction,
            effective_entries,
        ),
    ]
end

const CALIBRATE_CONFIG = CalibrationTools.CalibrateConfig(;
    config_file = joinpath(
        pkgdir(ClimaCoupler),
        "config",
        "amip_configs",
        "amip_calibration.yml",
    ),
    # Error scales are baseline h_elem = 12 RMSE against CERES and GPCP (fraction =
    # baseline_RMSE / observed_RMS). effective_entries = 29 gives all 9 blocks equal weight.
    observables = [
        mean_pattern_seasonal_observables(
            "rsut";
            global_mean_sd = 12.6,
            annual_pattern_fraction = 0.42,
            seasonal_cycle_fraction = 0.10,
            effective_entries = 29,
        )
        mean_pattern_seasonal_observables(
            "rlut";
            global_mean_sd = 4.8,
            annual_pattern_fraction = 0.187,
            seasonal_cycle_fraction = 0.187,
            effective_entries = 29,
        )
        mean_pattern_seasonal_observables(
            "pr";
            global_mean_sd = 0.85,
            annual_pattern_fraction = 0.316,
            seasonal_cycle_fraction = 0.534,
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
