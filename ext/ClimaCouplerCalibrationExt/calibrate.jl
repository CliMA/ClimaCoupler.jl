"""
    prefetch_era5_initial_conditions(config)

Download the WeatherModel ERA5 initial conditions of the members of `config` that are not
cached yet, so that members running in parallel do not race on the same cache file.
"""
function prefetch_era5_initial_conditions(config)
    config_dict = ClimaCoupler.Input.get_coupler_config_dict(
        config.config_file;
        overrides = config.config_overrides,
    )
    get(config_dict, "initial_condition", nothing) == "WeatherModel" || return nothing
    target_levels = collect(0.0:300.0:Float64(config_dict["z_max"]))
    era5_dir = get(config_dict, "era5_initial_condition_dir", nothing)
    for (start_date, _) in unique(config.sample_date_ranges)
        ClimaAtmos.weather_model_data_path(
            start_date - config.spinup,
            target_levels,
            era5_dir,
        )
    end
    return nothing
end

function CalibrationTools.add_workers(
    config::CalibrationTools.CalibrateConfig,
    # `calibrate` uses the symmetric unscented process: 2p + 1 members for p parameters
    n = 2 * ndims(config.priors) + 1;
    kwargs...,
)
    defaults = (;
        device = :gpu,
        time = config.worker_walltime,
        max_relaunches = max(config.n_iterations - 1, 1) * n,
        env = ["CLIMACOMMS_CONTEXT" => "SINGLETON", "CLIMACOMMS_DEVICE" => "CUDA"],
    )
    site_defaults =
        ClimaCalibrate.backend_type() == ClimaCalibrate.DerechoBackend ?
        (; workers_per_node = 4) : (; mem = "32GB")
    ClimaCalibrate.add_workers(n; defaults..., site_defaults..., kwargs...)
    ClimaCalibrate.@worker_setup include($MEMBER_CODE)
    return nothing
end

function CalibrationTools.calibrate(
    config::CalibrationTools.CalibrateConfig;
    backend = ClimaCalibrate.WorkerBackend(),
    emulate_diagnostics = false,
)
    # Members may run in this process, and JLD2 has to read the observations as streams
    # here too. Only the latest world age sees the member code.
    Base.include(Main, MEMBER_CODE)
    return Base.invokelatest(run_calibration, config, backend, emulate_diagnostics)
end

function run_calibration(config, backend, emulate_diagnostics)
    (; output_dir, sample_date_ranges, rng_seed, priors, observables, n_iterations) = config

    observation_vector_filepath = CalibrationTools.observation_vector_path(output_dir)
    isfile(observation_vector_filepath) || error(
        "No observations at $observation_vector_filepath. Generate them with `CalibrationTools.generate_observations(config)`",
    )
    observation_vector = JLD2.load_object(observation_vector_filepath)

    # One target per iteration, in order.
    minibatch_size = 1
    obs_series = ClimaCalibrate.observation_series_from_samples(
        observation_vector,
        minibatch_size,
        [string(Dates.year(start_date)) for (start_date, _) in sample_date_ranges],
    )

    per_window_entries = [effective_entries(obs, observables) for obs in observation_vector]
    allequal(per_window_entries) || error(
        "All observations in observation_vector must have the same effective_entries, got $per_window_entries",
    )

    rng = Random.MersenneTwister(rng_seed)

    ekp = EKP.EnsembleKalmanProcess(
        obs_series,
        EKP.TransformUnscented(priors, impose_prior = true);
        verbose = true,
        rng,
        scheduler = EffectiveEntriesController(first(per_window_entries) * minibatch_size),
    )

    emulate_diagnostics || prefetch_era5_initial_conditions(config)
    interface = CouplerModelInterface(config; emulate_diagnostics)
    return ClimaCalibrate.calibrate(
        backend,
        ekp,
        interface,
        n_iterations,
        priors,
        output_dir,
    )
end
