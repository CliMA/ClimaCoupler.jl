# SON 2010 calibration of the simple_atmos configuration (EDMF edonly, 0M microphysics):
# zonal-mean cloud radiative effects and global-mean net TOA radiation. Members start
# 2010-07-01 (July and August are spinup) and end 2010-12-01.

seasonal_zonal = seasonal_average ∘ zonal_average
seasonal_global = seasonal_average ∘ global_mean

const CALIBRATE_CONFIG = CalibrationTools.CalibrateConfig(;
    config_file = joinpath(
        pkgdir(ClimaCoupler),
        "config",
        "amip_configs",
        "amip_simple_atmos_calibration.yml",
    ),
    observables = [
        CalibrationTools.Observable(
            name = "swcre",
            reduce = seasonal_zonal,
            model_error_fraction = 0.316,
        ),
        CalibrationTools.Observable(
            name = "lwcre",
            reduce = seasonal_zonal,
            model_error_fraction = 0.187,
        ),
        CalibrationTools.Observable(
            name = "rtmt",
            reduce = seasonal_global,
            noise_sd = 0.2,
        ),
    ],
    n_iterations = 4,
    sample_date_ranges = [(DateTime(2010, 9, 1), DateTime(2010, 9, 1))],
    covariance_date_ranges = [(DateTime(y, 9, 1), DateTime(y, 9, 1)) for y in 2001:2010],
    extend = Month(3),
    spinup = Month(2),
    output_dir = joinpath(pkgdir(ClimaCoupler), "amip_calibration_son2010_simple_atmos"),
    priors = EKP.combine_distributions([
        PD.constrained_gaussian("precipitation_timescale", 1200, 400, 200, 5000),
        PD.constrained_gaussian(
            "supersaturation_precipitation_threshold",
            0.02,
            0.01,
            0.0,
            0.1,
        ),
        PD.constrained_gaussian("cloud_fraction_steepness_scale", 0.5, 0.2, 0.1, 2.0),
        PD.constrained_gaussian("cloud_fraction_eps_rel", 0.05, 0.025, 0.0, 0.2),
        PD.constrained_gaussian("mixing_length_tke_l_inf", 200, 75, 20, 1000),
    ]),
)
