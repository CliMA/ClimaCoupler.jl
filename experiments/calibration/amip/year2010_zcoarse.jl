# One-year calibration of the coarse z atmosphere on rsut, rlut, net TOA radiation, and pr
# against CERES and GPCP (Mar 2010 to Feb 2011, 2-month spinup from 2010-01-01).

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
        "longrun_configs",
        "amip_progedmf_1m_zcoarse.yml",
    ),
    config_overrides = Dict(
        "strict_params" => false,
        # Only the monthly fields of the loss and the bias plots
        "output_default_diagnostics" => false,
        "use_coupler_diagnostics" => false,
        "use_land_diagnostics" => false,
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
        ],
    ),
    # Error scales are the RMSE of the 63-level h_elem = 12 baseline against CERES and GPCP
    # (fraction = baseline_RMSE / observed_RMS). effective_entries = 29 gives all 10 blocks
    # equal weight.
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
    # ~1.5 h per 14-month member on an H100 (22 SYPD), and a worker runs two members an
    # iteration when fewer workers than members start
    n_iterations = 4,
    worker_walltime = 12 * 60,
    # The wxquest_initial_conditions artifact has an ERA5 initial condition for 2010-01-01
    sample_date_ranges = [(DateTime(2010, 3, 1), DateTime(2011, 3, 1))],
    covariance_date_ranges = [
        (DateTime(y, 3, 1), DateTime(y + 1, 3, 1)) for y in 2000:2022
    ],
    spinup = Month(2),
    output_dir = joinpath(pkgdir(ClimaCoupler), "amip_calibration_year2010_zcoarse"),
    # The sgs_variance prior centers are the ClimaAtmos defaults, which are tuned for h_elem
    # 16 to 60.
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
            1.24,
            0.15,
            0.0,
            1.8,
        ),
        PD.constrained_gaussian(
            "sgs_variance_vertical_velocity_floor",
            1.08,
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
