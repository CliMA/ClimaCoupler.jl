import Dates
import Random
import ClimaAtmos
import ClimaCalibrate
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import EnsembleKalmanProcesses as EKP
import JLD2

model_interface_filepath = joinpath(@__DIR__, "model_interface.jl")
include(model_interface_filepath)
include(joinpath(@__DIR__, "step_size_rule.jl"))

# Pre-fetch missing WeatherModel ERA5 initial conditions before parallel workers start,
# so workers do not race on the same cache file.
function prefetch_era5_initial_conditions(config)
    config_dict = ClimaCoupler.Input.get_coupler_config_dict(config.config_file)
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

if abspath(PROGRAM_FILE) == @__FILE__
    test_calibration = haskey(ENV, "TEST_CALIBRATION")
    config_dir = joinpath(@__DIR__, "config")
    config_path =
        test_calibration ? joinpath(config_dir, "pipeline_test.jl") :
        get(ENV, "CALIBRATION_CONFIG", joinpath(config_dir, "year2010_rsut_rlut_pr.jl"))
    @info "Using calibration configuration in: $config_path"
    config = Base.include(Module(), config_path)
    (; output_dir, sample_date_ranges, rng_seed, priors, observables, n_iterations) = config
    mkpath(output_dir)

    observation_vector_filepath = CalibrationTools.observation_vector_path(output_dir)
    isfile(observation_vector_filepath) || error(
        "No observations at $observation_vector_filepath. Generate them for this config with generate_observations.jl",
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

    coupler_model_interface =
        CouplerModelInterface(config; emulate_diagnostics = test_calibration)

    # The smoke test runs the members serially in this process so that CI does
    # not submit Slurm jobs from inside its own allocation. A full calibration
    # puts one ensemble member on each GPU.
    backend = if test_calibration
        ClimaCalibrate.JuliaBackend()
    else
        prefetch_era5_initial_conditions(config)
        n_ens = EKP.get_N_ens(ekp)
        worker_kwargs =
            ClimaCalibrate.backend_type() == ClimaCalibrate.DerechoBackend ?
            (; workers_per_node = 4) : (; mem = "32GB")
        ClimaCalibrate.add_workers(
            n_ens;
            device = :gpu,
            time = config.worker_walltime,
            max_relaunches = max(n_iterations - 1, 1) * n_ens,
            env = ["CLIMACOMMS_CONTEXT" => "SINGLETON", "CLIMACOMMS_DEVICE" => "CUDA"],
            worker_kwargs...,
        )
        ClimaCalibrate.@worker_setup include($model_interface_filepath)
        ClimaCalibrate.WorkerBackend()
    end

    eki = ClimaCalibrate.calibrate(
        backend,
        ekp,
        coupler_model_interface,
        n_iterations,
        priors,
        output_dir,
    )
end
