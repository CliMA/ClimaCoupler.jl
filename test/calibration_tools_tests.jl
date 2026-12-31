import Test: @test, @testset, @test_throws, @test_logs
import Artifacts
import Dates
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import ClimaAnalysis
import ClimaAnalysis: Template

# TODO: Remove this once the name is added to ClimaAnalysis
push!(ClimaAnalysis.Var.ALTITUDE_NAMES, "height")

@testset "Calibrate config" begin
    config_file = joinpath(pkgdir(ClimaCoupler), "experiments", "test", "amip_test.jl")
    valid_config_args = (;
        config_file,
        observables = [
            CalibrationTools.Observable(
                name = "pr",
                reduce = identity,
                model_error_fraction = 0.1,
            ),
            CalibrationTools.Observable(name = "rtmt", reduce = identity, noise_sd = 0.2),
        ],
        n_iterations = 3,
        sample_date_ranges = [["2010-01", "2010-02"], ["2011-01", "2011-02"]],
        spinup = Dates.Week(1),
        output_dir = ".",
        rng_seed = 42,
        # CalibrateConfig only checks that priors are given.
        priors = :test_priors,
    )
    config = CalibrationTools.CalibrateConfig(; valid_config_args...)

    # The targets are used in order, one per iteration.
    @test config.sample_date_ranges ==
          [(Dates.DateTime(y, 1), Dates.DateTime(y, 2)) for y in (2010, 2011, 2010)]

    function make_calibrate_config(; kwargs...)
        CalibrationTools.CalibrateConfig(; valid_config_args..., kwargs...)
    end

    @test_throws ErrorException make_calibrate_config(
        config_file = "this_does_not_exist.yml",
    )

    @test_throws ErrorException make_calibrate_config(sample_date_ranges = [])
    @test_throws ErrorException make_calibrate_config(observables = [])
    @test_throws ErrorException make_calibrate_config(priors = nothing)

    @test_throws ErrorException make_calibrate_config(spinup = -Dates.Week(1))

    @test_throws ErrorException make_calibrate_config(
        sample_date_ranges = [["2010-01", "2010-01"]],
    )
    @test_throws ErrorException make_calibrate_config(
        sample_date_ranges = [["2010-02", "2010-01"], ["2011-02", "2011-01"]],
    )

    @test_throws ErrorException make_calibrate_config(n_iterations = -1)

    # Each observable needs a name, a reduce function and exactly one of
    # model_error_fraction and noise_sd, and names may not repeat.
    @test_throws UndefKeywordError CalibrationTools.Observable(
        name = "pr",
        model_error_fraction = 0.1,
    )
    @test_throws ErrorException CalibrationTools.Observable(name = "pr", reduce = identity)
    @test_throws ErrorException CalibrationTools.Observable(
        name = "pr",
        reduce = identity,
        model_error_fraction = 0.1,
        noise_sd = 0.2,
    )
    @test_throws ErrorException make_calibrate_config(
        observables = [
            CalibrationTools.Observable(name = "pr", reduce = identity, noise_sd = 0.2),
            CalibrationTools.Observable(name = "pr", reduce = identity, noise_sd = 0.1),
        ],
    )

    pr = CalibrationTools.Observable(name = "pr", reduce = identity, noise_sd = 0.2)
    @test pr.field == "pr"
    @test isnothing(pr.effective_entries)
    @test_throws ErrorException CalibrationTools.Observable(
        name = "pr",
        reduce = identity,
        noise_sd = 0.2,
        effective_entries = 0,
    )
end

@testset "Observables of a mean, pattern, and seasonal cycle" begin
    observables = CalibrationTools.mean_pattern_seasonal_observables(
        "rsut";
        global_mean_sd = 12.6,
        annual_pattern_fraction = 0.42,
        seasonal_cycle_fraction = 0.1,
        effective_entries = 29,
    )
    names = [o.name for o in observables]
    @test names == ["rsut_global_mean", "rsut_annual_pattern", "rsut_seasonal_cycle"]
    @test all(o -> o.field == "rsut" && o.effective_entries == 29, observables)
    @test observables[1].noise_sd == 12.6
    @test [o.model_error_fraction for o in observables[2:3]] == [0.42, 0.1]
end

@testset "Per-window primitive reductions" begin
    # 13 monthly means: November 2009 spinup plus December 2009 to November 2010.
    spinup_date = Dates.DateTime(2009, 11, 1)
    start_date = Dates.DateTime(2009, 12, 1)
    months = [spinup_date + Dates.Month(m) for m in 0:12]
    raw_data = rand(13, 6, 6)
    raw_data[1, :, :] .= 1000.0
    var =
        Template.TemplateVar() |>
        Template.add_attribs(short_name = "rsut", start_date = string(spinup_date)) |>
        Template.add_time_dim(
            dim = [Float64(Dates.value(Dates.Second(d - spinup_date))) for d in months],
            units = "s",
        ) |>
        Template.add_lon_dim(dim = collect(0.0:60.0:300.0)) |>
        Template.add_lat_dim(dim = collect(-75.0:30.0:75.0)) |>
        Template.add_data(data = raw_data) |>
        Template.initialize

    year_window = (start_date, start_date + Dates.Year(1))
    windowed = CalibrationTools.slice_window(var, year_window)
    @test length(ClimaAnalysis.dates(windowed)) == 12
    @test first(ClimaAnalysis.dates(windowed)) == start_date

    seasons = CalibrationTools.seasonal_average(windowed)
    annual = CalibrationTools.time_mean(windowed)
    global_part = (CalibrationTools.global_mean ∘ CalibrationTools.time_mean)(windowed)
    pattern = (CalibrationTools.remove_global_mean ∘ CalibrationTools.time_mean)(windowed)
    anomaly = CalibrationTools.seasonal_anomaly(windowed)

    @test ClimaAnalysis.dates(annual) == [start_date]
    @test ClimaAnalysis.dates(anomaly) == ClimaAnalysis.dates(seasons)
    @test abs(only(CalibrationTools.global_mean(pattern).data)) < 1e-12
    @test maximum(abs, sum(anomaly.data; dims = 1)) < 1e-12
    @test anomaly.data .+ pattern.data .+ global_part.data ≈ seasons.data

    zonal = CalibrationTools.zonal_average(windowed)
    zonal_pattern = CalibrationTools.remove_global_mean(zonal)
    @test maximum(abs, CalibrationTools.global_mean(zonal_pattern).data) < 1e-12

    monthly_anom = CalibrationTools.remove_time_mean(
        CalibrationTools.slice_window(var, (start_date, start_date + Dates.Month(4))),
    )
    @test maximum(abs, sum(monthly_anom.data; dims = 1)) < 1e-12

    @test_throws ErrorException CalibrationTools.slice_window(
        var,
        (Dates.DateTime(2020, 1, 1), Dates.DateTime(2021, 1, 1)),
    )
    @test_throws ErrorException CalibrationTools.seasonal_average(
        CalibrationTools.slice_window(var, (start_date, start_date + Dates.Month(1))),
    )
    @test_throws ErrorException CalibrationTools.seasonal_average(
        CalibrationTools.slice_window(var, (start_date, start_date + Dates.Month(10))),
    )
    @test_throws ErrorException CalibrationTools.seasonal_average(
        CalibrationTools.slice_window(
            var,
            (Dates.DateTime(2010, 1, 1), Dates.DateTime(2010, 12, 1)),
        ),
    )

    rsut_observables = [
        CalibrationTools.Observable(;
            name = "rsut_global_mean",
            field = "rsut",
            reduce = CalibrationTools.global_mean ∘ CalibrationTools.time_mean,
            noise_sd = 12.6,
            effective_entries = 29,
        ),
        CalibrationTools.Observable(;
            name = "rsut_annual_pattern",
            field = "rsut",
            reduce = CalibrationTools.remove_global_mean ∘ CalibrationTools.time_mean,
            model_error_fraction = 0.42,
            effective_entries = 29,
        ),
        CalibrationTools.Observable(;
            name = "rsut_seasonal_cycle",
            field = "rsut",
            reduce = CalibrationTools.seasonal_anomaly,
            model_error_fraction = 0.10,
            effective_entries = 29,
        ),
    ]
    @test isnothing(CalibrationTools.coverage_mask(var, [year_window]))
    var_with_nan = ClimaAnalysis.remake(var; data = copy(var.data))
    var_with_nan.data[2, 1, 1] = NaN
    cmask = CalibrationTools.coverage_mask(var_with_nan, [year_window])
    @test !isnothing(cmask)
    masked_var = cmask(var)
    @test all(isnan, masked_var.data[:, 1, 1])
    @test !any(isnan, masked_var.data[:, 2, 2])

    var_4d_data = rand(13, 6, 6, 2)
    var_4d =
        Template.TemplateVar() |>
        Template.add_attribs(short_name = "ta", start_date = string(spinup_date)) |>
        Template.add_time_dim(
            dim = [Float64(Dates.value(Dates.Second(d - spinup_date))) for d in months],
            units = "s",
        ) |>
        Template.add_lon_dim(dim = collect(0.0:60.0:300.0)) |>
        Template.add_lat_dim(dim = collect(-75.0:30.0:75.0)) |>
        Template.add_pfull_dim(dim = [50000.0, 85000.0]) |>
        Template.add_data(data = var_4d_data) |>
        Template.initialize
    @test isnothing(CalibrationTools.coverage_mask(var_4d, [year_window]))
    var_4d_nan = ClimaAnalysis.remake(var_4d; data = copy(var_4d.data))
    var_4d_nan.data[2, 1, 1, 1] = NaN
    @test_throws r"only supports 3D" CalibrationTools.coverage_mask(
        var_4d_nan,
        [year_window],
    )
    reduced =
        [CalibrationTools.reduce_window(var, o, year_window) for o in rsut_observables]
    @test [ClimaAnalysis.short_name(v) for v in reduced] == ["rsut_global_mean", "rsut_annual_pattern", "rsut_seasonal_cycle"]
    @test reduced[1].data ≈ global_part.data
    masked_out = CalibrationTools.reduce_window(
        var,
        rsut_observables[1],
        year_window;
        mask = v -> ClimaAnalysis.OutputVar(
            v.attributes,
            v.dims,
            v.dim_attributes,
            2 .* v.data,
        ),
    )
    @test masked_out.data ≈ 2 .* global_part.data
end

# The pipeline is in ClimaCouplerCalibrationExt, which needs these packages
if all(
    pkg -> !isnothing(Base.find_package(pkg)),
    ["ClimaAtmos", "ClimaCalibrate", "EnsembleKalmanProcesses"],
)
    import ClimaAtmos
    import ClimaCalibrate
    import ClimaCalibrate: ObservationRecipe, SampleBuilder
    import EnsembleKalmanProcesses as EKP
    import EnsembleKalmanProcesses.ParameterDistributions as PD
    const CalibrationExt = Base.get_extension(ClimaCoupler, :ClimaCouplerCalibrationExt)
    import .CalibrationExt:
        EffectiveEntriesController,
        build_observation_vector,
        effective_entries,
        make_observation_vector,
        model_error_covariance

    @testset "EffectiveEntriesController and model_error_covariance" begin
        start_date = Dates.DateTime(2009, 12, 1)
        months = [start_date + Dates.Month(m) for m in 0:35]
        # 3 years of synthetic data whose spatial pattern crosses zero (latitudinal dipole).
        lats = collect(-75.0:30.0:75.0)
        lons = collect(0.0:60.0:300.0)
        data = [
            Float64(
                l / 75.0 + 0.1 * sin(t) * (1 + 0.2 * l / 75.0) + 0.05 * cos(lon + 0.3 * t),
            ) for t in 1:length(months), lon in lons, l in lats
        ]
        var =
            Template.TemplateVar() |>
            Template.add_attribs(
                short_name = "rsut",
                units = "W m^-2",
                start_date = string(start_date),
            ) |>
            Template.add_time_dim(
                dim = [Float64(Dates.value(Dates.Second(d - start_date))) for d in months],
                units = "s",
            ) |>
            Template.add_lon_dim(dim = lons, units = "degrees_east") |>
            Template.add_lat_dim(dim = lats, units = "degrees_north") |>
            Template.add_data(data = data) |>
            Template.initialize

        cov_ranges =
            [(start_date + Dates.Year(y), start_date + Dates.Year(y + 1)) for y in 0:2]
        target_ranges = [first(cov_ranges)]

        pattern_reduce = CalibrationTools.remove_global_mean ∘ CalibrationTools.time_mean
        global_reduce = CalibrationTools.global_mean ∘ CalibrationTools.time_mean
        pattern_obs = CalibrationTools.Observable(;
            name = "rsut_annual_pattern",
            field = "rsut",
            reduce = pattern_reduce,
            model_error_fraction = 0.5,
            effective_entries = 18.0,
        )
        global_obs = CalibrationTools.Observable(;
            name = "rsut_global_mean",
            field = "rsut",
            reduce = global_reduce,
            noise_sd = 2.0,
            effective_entries = 18.0,
        )
        reduce_pattern_window(v, r) = CalibrationTools.reduce_window(v, pattern_obs, r)
        reduce_global_window(v, r) = CalibrationTools.reduce_window(v, global_obs, r)

        pattern_windows = [reduce_pattern_window(var, r) for r in cov_ranges]
        samples = SampleBuilder.build_samples(
            reshape(pattern_windows, 1, :);
            ignore_dims = ("time",),
        )
        cov_unfloored = ObservationRecipe.covariance(
            model_error_covariance(;
                rank = 1,
                beta = 0.5,
                sigma = 1e-3,
                floor_mean = false,
            ),
            samples,
        )
        cov_floored = ObservationRecipe.covariance(
            model_error_covariance(; rank = 1, beta = 0.5, sigma = 1e-3, floor_mean = true),
            samples,
        )
        @test minimum(cov_floored.diag_cov.diag) > minimum(cov_unfloored.diag_cov.diag)

        obs_unscaled = only(
            make_observation_vector(
                var,
                target_ranges;
                covariance_date_ranges = cov_ranges,
                reduce_window = reduce_pattern_window,
                beta = 0.5,
                rank = 1,
            ),
        )
        obs_scaled = only(
            make_observation_vector(
                var,
                target_ranges;
                covariance_date_ranges = cov_ranges,
                reduce_window = reduce_pattern_window,
                beta = 0.5,
                rank = 1,
                effective_entries = 18.0,
            ),
        )
        n_entries = length(only(EKP.get_samples(obs_unscaled)))
        factor = n_entries / 18.0
        @test only(EKP.get_covs(obs_scaled)).diag_cov.diag ≈
              factor .* only(EKP.get_covs(obs_unscaled)).diag_cov.diag

        observables = [pattern_obs]
        @test effective_entries(obs_scaled, observables) == 18.0
        unscaled_map = [
            CalibrationTools.Observable(;
                name = "rsut_annual_pattern",
                field = "rsut",
                reduce = pattern_reduce,
                model_error_fraction = 0.5,
            ),
        ]
        @test effective_entries(obs_unscaled, unscaled_map) == Float64(n_entries)
        obs_scalar = only(
            make_observation_vector(
                var,
                target_ranges;
                reduce_window = reduce_global_window,
                noise_sd = 2.0,
            ),
        )
        obs_scalar_scaled = only(
            make_observation_vector(
                var,
                target_ranges;
                reduce_window = reduce_global_window,
                noise_sd = 2.0,
                effective_entries = 18.0,
            ),
        )
        unscaled_scalar = [
            CalibrationTools.Observable(;
                name = "rsut_global_mean",
                field = "rsut",
                reduce = global_reduce,
                noise_sd = 2.0,
            ),
        ]
        scaled_scalar = [global_obs]
        @test effective_entries(obs_scalar, unscaled_scalar) == 1.0
        @test effective_entries(
            EKP.combine_observations([obs_scaled, obs_scalar]),
            [observables[1], unscaled_scalar[1]],
        ) == 19.0
        @test_throws ErrorException effective_entries(
            EKP.combine_observations([obs_unscaled, obs_scalar_scaled]),
            [unscaled_map[1], scaled_scalar[1]],
        )

        prior = PD.constrained_gaussian("p", 1.0, 0.5, 0.0, 2.0)
        ekp = EKP.EnsembleKalmanProcess(
            obs_scaled,
            EKP.TransformUnscented(prior; impose_prior = true);
            scheduler = EffectiveEntriesController(18.0),
        )
        y = EKP.get_obs(ekp)
        offsets = reshape(collect(range(0.2, 0.8; length = EKP.get_N_ens(ekp))), 1, :)
        g = reshape(y, :, 1) .+ offsets
        EKP.update_ensemble!(ekp, g)
        @test length(EKP.get_Δt(ekp)) == 1
        @test isfinite(only(EKP.get_Δt(ekp))) && only(EKP.get_Δt(ekp)) > 0

        # SON zonal mean plus global-mean scalar, and calendar-year (Jan-Dec) mean + pattern.
        config_file = joinpath(pkgdir(ClimaCoupler), "experiments", "test", "amip_test.jl")
        son_ranges =
            [(Dates.DateTime(y, 9, 1), Dates.DateTime(y, 12, 1)) for y in 2010:2012]
        son_cfg = CalibrationTools.CalibrateConfig(;
            config_file,
            observables = [
                CalibrationTools.Observable(;
                    name = "rsut_zonal",
                    field = "rsut",
                    reduce = CalibrationTools.seasonal_average ∘
                             CalibrationTools.zonal_average,
                    model_error_fraction = 0.3,
                ),
                CalibrationTools.Observable(;
                    name = "rsut_global",
                    field = "rsut",
                    reduce = CalibrationTools.seasonal_average ∘
                             CalibrationTools.global_mean,
                    noise_sd = 0.2,
                ),
            ],
            n_iterations = 1,
            sample_date_ranges = [first(son_ranges)],
            covariance_date_ranges = son_ranges,
            spinup = Dates.Month(1),
            output_dir = ".",
            priors = prior,
        )
        son_obs = build_observation_vector([var], Dict{String, Any}(), son_cfg)
        @test length(son_obs) == 1
        @test effective_entries(first(son_obs), son_cfg.observables) ==
              Float64(length(EKP.get_obs(first(son_obs))))

        cal_months = [Dates.DateTime(2010, 1, 1) + Dates.Month(m) for m in 0:35]
        cal_var =
            Template.TemplateVar() |>
            Template.add_attribs(
                short_name = "rsut",
                units = "W m^-2",
                start_date = "2010-01-01T00:00:00",
            ) |>
            Template.add_time_dim(
                dim = [
                    Float64(Dates.value(Dates.Second(d - Dates.DateTime(2010, 1, 1)))) for
                    d in cal_months
                ],
                units = "s",
            ) |>
            Template.add_lon_dim(dim = lons, units = "degrees_east") |>
            Template.add_lat_dim(dim = lats, units = "degrees_north") |>
            Template.add_data(data = data) |>
            Template.initialize
        cal_ranges =
            [(Dates.DateTime(y, 1, 1), Dates.DateTime(y + 1, 1, 1)) for y in 2010:2012]
        cal_cfg = CalibrationTools.CalibrateConfig(;
            config_file,
            observables = [
                CalibrationTools.Observable(;
                    name = "rsut_global_mean",
                    field = "rsut",
                    reduce = global_reduce,
                    noise_sd = 12.6,
                    effective_entries = 10,
                ),
                CalibrationTools.Observable(;
                    name = "rsut_annual_pattern",
                    field = "rsut",
                    reduce = pattern_reduce,
                    model_error_fraction = 0.42,
                    effective_entries = 10,
                ),
            ],
            n_iterations = 1,
            sample_date_ranges = [first(cal_ranges)],
            covariance_date_ranges = cal_ranges,
            spinup = Dates.Month(1),
            output_dir = ".",
            priors = prior,
        )
        cal_obs = build_observation_vector([cal_var], Dict{String, Any}(), cal_cfg)
        @test effective_entries(first(cal_obs), cal_cfg.observables) == 20.0
    end
end

@testset "Member simulations" begin
    config_file =
        joinpath(pkgdir(ClimaCoupler), "config", "amip_configs", "amip_calibration.yml")
    october = (Dates.DateTime(2010, 10), Dates.DateTime(2010, 11))
    november = (Dates.DateTime(2010, 11), Dates.DateTime(2010, 12))
    config = CalibrationTools.CalibrateConfig(;
        config_file,
        observables = [
            CalibrationTools.Observable(name = "pr", reduce = identity, noise_sd = 0.1),
        ],
        n_iterations = 3,
        sample_date_ranges = [october, november],
        spinup = Dates.Month(1),
        output_dir = ".",
        priors = :test_priors,
    )

    # Each iteration simulates its own target window, starting one spinup earlier.
    @test CalibrationTools.simulation_dates(config, 1) ==
          (Dates.DateTime(2010, 9), Dates.DateTime(2010, 11))
    @test CalibrationTools.simulation_dates(config, 2) ==
          (Dates.DateTime(2010, 10), Dates.DateTime(2010, 12))
    @test CalibrationTools.simulation_dates(config, 3) ==
          CalibrationTools.simulation_dates(config, 1)

    start_date, stop_date = CalibrationTools.simulation_dates(config, 1)
    config_dict = CalibrationTools.member_config(
        config_file;
        start_date,
        stop_date,
        parameter_file = "parameters.toml",
        output_dir = "member_001",
    )
    @test config_dict["start_date"] == "20100901"
    @test config_dict["t_end"] == "$(61 * 86400)secs"
    @test config_dict["coupler_toml"] == ["parameters.toml"]
    @test config_dict["coupler_output_dir"] == "member_001"
    @test config_dict["detect_restart_files"]
    @test config_dict["checkpoint_dt"] == "10days"

    @test CalibrationTools.member_diagnostics_dir(config_file, "member_001") ==
          joinpath("member_001", config_dict["job_id"])

    # Overrides replace the settings of the configuration file, but not the member's dates
    config_dict = CalibrationTools.member_config(
        config_file;
        start_date,
        stop_date,
        parameter_file = "parameters.toml",
        output_dir = "member_001",
        overrides = Dict("h_elem" => 4, "start_date" => "20000101"),
    )
    @test config_dict["h_elem"] == 4
    @test config_dict["start_date"] == "20100901"

    # A start at noon, with a model configuration that has its own parameter file.
    noon = Dates.DateTime(2019, 12, 31, 12)
    config_dict = CalibrationTools.member_config(
        joinpath(dirname(config_file), "amip_simple_atmos_calibration.yml");
        start_date = noon,
        stop_date = noon + Dates.Day(1),
        parameter_file = "parameters.toml",
        output_dir = "member_001",
    )
    @test config_dict["start_date"] == "20191231-1200"
    @test config_dict["t_end"] == "86400secs"
    # Later files take precedence, so the member's parameters have to be last
    @test basename.(config_dict["coupler_toml"]) == ["simple_atmos.toml", "parameters.toml"]
end

"""
    check_conventions(var, varname)

Check the variable with the name `varname` that
- the short name is the same as `varname`,
- no value is missing,
- the longitudes range between -180 and 180,
- the dates are monthly.
"""
function check_conventions(var, varname)
    @test ClimaAnalysis.short_name(var) == varname
    @test !any(ismissing, var.data)
    lons = ClimaAnalysis.longitudes(var)
    @test all(lon -> -180.0 <= lon <= 180.0, lons)
    var_dates = ClimaAnalysis.dates(var)
    @test all(Dates.day.(var_dates) .== 1)
    return nothing
end

"""
    artifact_on_disk(name)

Check if the artifact exists on disk given the `name` of the artifact.
"""
function artifact_on_disk(name)
    artifacts_toml = joinpath(pkgdir(ClimaCoupler), "Artifacts.toml")
    hash = Artifacts.artifact_hash(name, artifacts_toml)
    return Artifacts.artifact_exists(hash)
end

@testset "ERA5 data loader" begin
    data_loader = CalibrationTools.ERA5DataLoader()

    varnames = last.(CalibrationTools.ERA5_TO_CLIMA_NAMES)

    @test CalibrationTools.available_vars(data_loader) == Set(varnames)

    irradiance_varnames = Set(["hfls", "hfss", "rsus", "rlus"])
    @test issubset(irradiance_varnames, varnames)

    for varname in varnames
        var = get(data_loader, varname)
        check_conventions(var, varname)
        if ClimaAnalysis.short_name(var) in irradiance_varnames
            @test ClimaAnalysis.units(var) == "W m^-2"
        end
    end

    @test_throws ErrorException get(data_loader, "idk")
end

@testset "CERES data loader" begin
    artifact_on_disk("radiation_obs") || return
    data_loader = CalibrationTools.CERESDataLoader()

    direct_varnames = last.(CalibrationTools.CERES_TO_CLIMA_NAMES)
    all_varnames = Set(vcat(direct_varnames, collect(CalibrationTools.CERES_DERIVED_VARS)))

    @test CalibrationTools.available_vars(data_loader) == all_varnames

    for varname in all_varnames
        var = get(data_loader, varname)
        check_conventions(var, varname)
        @test ClimaAnalysis.units(var) == "W m^-2"
    end

    swcre = get(data_loader, "swcre")
    rsutcs = get(data_loader, "rsutcs")
    rsut = get(data_loader, "rsut")
    @test swcre.data ≈ rsutcs.data .- rsut.data

    lwcre = get(data_loader, "lwcre")
    rlutcs = get(data_loader, "rlutcs")
    rlut = get(data_loader, "rlut")
    @test lwcre.data ≈ rlutcs.data .- rlut.data

    @test_throws ErrorException get(data_loader, "idk")
end

@testset "Calipso data loader" begin
    artifact_on_disk("calipso_cloudsat") || return
    data_loader = CalibrationTools.CalipsoDataLoader()

    varnames = last.(CalibrationTools.CALIPSO_TO_CLIMA_NAMES)
    @test CalibrationTools.available_vars(data_loader) == Set(varnames)

    for varname in varnames
        var = get(data_loader, varname)
        check_conventions(var, varname)
        @test ClimaAnalysis.units(var) == "unitless"
        @test all(0 .<= var.data .<= 1)
        @test !haskey(var.dims, "doop")
    end

    @test_throws ErrorException get(data_loader, "idk")
end

@testset "regrid_to_model_levels" begin

    # Construct a simple synthetic OutputVar with an altitude dimension
    # dims: (lon=2, altitude=5)
    lons = [0.0, 1.0]
    z_i = [0.0, 1000.0, 2000.0, 3000.0, 4000.0]
    # data: cloud fraction = 0.5 everywhere
    data = fill(0.5f0, length(lons), length(z_i))
    obs_var =
        Template.TemplateVar() |>
        Template.add_attribs(short_name = "cl", units = "unitless") |>
        Template.add_lon_dim(dim = lons) |>
        Template.add_z_dim(dim = z_i) |>
        Template.add_data(data = data) |>
        Template.initialize

    # Regrid to 3 model levels
    model_alts = [500.0, 2000.0, 3500.0]
    result = CalibrationTools.regrid_to_model_levels(obs_var, model_alts)

    @test size(result.data, 1) == length(lons)
    @test size(result.data, 2) == 3
    @test ClimaAnalysis.altitudes(result) == model_alts
    # Since data is constant 0.5, weighted average should also be 0.5
    @test all(result.data .≈ 0.5f0)

    # Test with real CALIPSO data
    if artifact_on_disk("calipso_cloudsat")
        cl_var = get(CalibrationTools.CalipsoDataLoader(), "cl")
        z_obs = ClimaAnalysis.altitudes(cl_var)
        # Pick 5 evenly-spaced model levels within the observed altitude range
        model_alts = collect(range(first(z_obs), last(z_obs), length = 5))
        result_calipso = CalibrationTools.regrid_to_model_levels(cl_var, model_alts)
        @test length(ClimaAnalysis.altitudes(result_calipso)) == 5
        @test ClimaAnalysis.altitudes(result_calipso) ≈ model_alts
        @test all(0 .<= result_calipso.data .<= 1)
    end
end

@testset "Other data loaders" begin
    data_loader_and_name_list = []
    gpcp_data_loader = CalibrationTools.GPCPDataLoader()
    gpcp_varnames = last.(CalibrationTools.GPCP_TO_CLIMA_NAMES)
    push!(data_loader_and_name_list, (gpcp_data_loader, gpcp_varnames))

    # This is not automatically downloaded
    if artifact_on_disk("era5_monthly_averages_pressure_levels_1979_2024")
        era5_pressure_level_data_loader = CalibrationTools.ERA5PressureLevelDataLoader()
        era5_pressure_level_names =
            last.(CalibrationTools.ERA5_PRESSURE_LEVEL_TO_CLIMA_NAMES)
        push!(
            data_loader_and_name_list,
            (era5_pressure_level_data_loader, era5_pressure_level_names),
        )
    end

    modis_data_loader = CalibrationTools.ModisDataLoader()
    modis_names = last.(CalibrationTools.MODIS_TO_CLIMA_NAMES)
    push!(data_loader_and_name_list, (modis_data_loader, modis_names))

    for (data_loader, varnames) in data_loader_and_name_list
        @test CalibrationTools.available_vars(data_loader) == Set(varnames)
        for varname in varnames
            var = get(data_loader, varname)
            check_conventions(var, varname)
        end
        @test_throws ErrorException get(data_loader, "idk")
    end
end

const _LAZY_A_CONSTRUCTED = Ref(0)
const _LAZY_B_CONSTRUCTED = Ref(0)

struct _LazyTestLoaderA <: CalibrationTools.AbstractDataLoader
    available_vars::Set{String}
end
CalibrationTools.available_vars(::Type{_LazyTestLoaderA}) = Set(["a1", "a2", "shared"])
function _LazyTestLoaderA()
    _LAZY_A_CONSTRUCTED[] += 1
    return _LazyTestLoaderA(CalibrationTools.available_vars(_LazyTestLoaderA))
end
Base.get(::_LazyTestLoaderA, name::String) = "A:$name"

struct _LazyTestLoaderB <: CalibrationTools.AbstractDataLoader
    available_vars::Set{String}
end
CalibrationTools.available_vars(::Type{_LazyTestLoaderB}) = Set(["b1", "shared"])
function _LazyTestLoaderB()
    _LAZY_B_CONSTRUCTED[] += 1
    return _LazyTestLoaderB(CalibrationTools.available_vars(_LazyTestLoaderB))
end
Base.get(::_LazyTestLoaderB, name::String) = "B:$name"

@testset "Lazy CompositeDataLoader" begin
    _LAZY_A_CONSTRUCTED[] = 0
    _LAZY_B_CONSTRUCTED[] = 0

    @test_throws r"shared variable names" CalibrationTools.CompositeDataLoader(
        _LazyTestLoaderA,
        _LazyTestLoaderB,
    )
    @test_throws r"is not available in" CalibrationTools.CompositeDataLoader(
        _LazyTestLoaderA;
        varname_to_loader = Dict("missing" => _LazyTestLoaderA),
    )

    cdl = CalibrationTools.CompositeDataLoader(
        _LazyTestLoaderA,
        _LazyTestLoaderB;
        varname_to_loader = Dict("shared" => _LazyTestLoaderB),
    )
    @test CalibrationTools.available_vars(cdl) == Set(["a1", "a2", "b1", "shared"])
    @test occursin("CompositeDataLoader", sprint(show, cdl))
    @test _LAZY_A_CONSTRUCTED[] == 0
    @test _LAZY_B_CONSTRUCTED[] == 0

    loader_a1 = CalibrationTools.find_source_loader(cdl, "a1")
    @test loader_a1 isa _LazyTestLoaderA
    @test _LAZY_A_CONSTRUCTED[] == 1
    @test _LAZY_B_CONSTRUCTED[] == 0
    @test get(cdl, "a2") == "A:a2"
    @test _LAZY_A_CONSTRUCTED[] == 1

    @test get(cdl, "shared") == "B:shared"
    @test _LAZY_B_CONSTRUCTED[] == 1
    @test CalibrationTools.find_source_loader(cdl, "b1") ===
          CalibrationTools.find_source_loader(cdl, "shared")
    @test _LAZY_B_CONSTRUCTED[] == 1

    default_dl = CalibrationTools.default_data_loader()
    @test "rsut" in CalibrationTools.available_vars(default_dl)
    @test "pr" in CalibrationTools.available_vars(default_dl)
    @test "lwp" in CalibrationTools.available_vars(default_dl)
    @test all(entry -> entry isa Type, values(default_dl.varname_to_loaders))
end

@testset "Composite data loader" begin
    era5_data_loader1 = CalibrationTools.ERA5DataLoader()
    era5_data_loader2 = CalibrationTools.ERA5DataLoader()
    gpcp_data_loader = CalibrationTools.GPCPDataLoader()

    composite_data_loader = CalibrationTools.CompositeDataLoader(era5_data_loader1)
    composite_data_loader2 =
        CalibrationTools.CompositeDataLoader(era5_data_loader1, gpcp_data_loader)
    varname_to_loader = Dict(
        v => era5_data_loader1 for v in CalibrationTools.available_vars(era5_data_loader1)
    )
    composite_data_loader3 = CalibrationTools.CompositeDataLoader(
        era5_data_loader1,
        era5_data_loader2;
        varname_to_loader,
    )

    @test CalibrationTools.available_vars(composite_data_loader) ==
          CalibrationTools.available_vars(era5_data_loader1)
    @test CalibrationTools.available_vars(composite_data_loader2) ==
          union(CalibrationTools.available_vars.([era5_data_loader1, gpcp_data_loader])...)
    @test CalibrationTools.available_vars(composite_data_loader3) ==
          CalibrationTools.available_vars(era5_data_loader1)

    rsus_from_e5dl = get(era5_data_loader1, "rsus")
    for cdl in (composite_data_loader, composite_data_loader2, composite_data_loader3)
        @test CalibrationTools.find_source_loader(cdl, "rsus") isa
              CalibrationTools.ERA5DataLoader
        rsus_from_cdl = get(cdl, "rsus")

        @test rsus_from_cdl.data == rsus_from_e5dl.data
        @test ClimaAnalysis.times(rsus_from_cdl) == ClimaAnalysis.times(rsus_from_e5dl)
        @test ClimaAnalysis.longitudes(rsus_from_cdl) ==
              ClimaAnalysis.longitudes(rsus_from_e5dl)
        @test ClimaAnalysis.latitudes(rsus_from_cdl) ==
              ClimaAnalysis.latitudes(rsus_from_e5dl)
    end


    @test_throws r"shared variable names" CalibrationTools.CompositeDataLoader(
        era5_data_loader1,
        era5_data_loader2,
    )

    @test_throws r"is not available in" CalibrationTools.CompositeDataLoader(
        era5_data_loader1,
        era5_data_loader2;
        varname_to_loader = Dict("idk" => era5_data_loader1),
    )

end
