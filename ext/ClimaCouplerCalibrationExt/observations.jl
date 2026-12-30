function covariance_scale(samples, effective_entries)
    isnothing(effective_entries) && return 1.0
    n_entries = size(SampleBuilder.get_samples(samples), 1)
    return n_entries / effective_entries
end

function check_nonoverlapping_ranges(date_ranges)
    sorted = sort(collect(date_ranges); by = first)
    for (left, right) in zip(sorted[1:(end - 1)], sorted[2:end])
        last(left) <= first(right) || error(
            "Covariance date ranges $left and $right overlap, so the samples built from " *
            "them share time slices and are not independent.",
        )
    end
    return nothing
end

"""
    model_error_covariance(; rank, beta, sigma, floor_mean = false)

`SVDplusModelErrorCovariance`, flooring the squared mean at its median
(`QuantileDiagonal(0.5, ...)`) when `floor_mean` is true so zero crossings in anomaly maps
do not dominate the loss.
"""
function model_error_covariance(; rank, beta, sigma, floor_mean = false)
    floor_mean || return ObservationRecipe.SVDplusModelErrorCovariance(; rank, beta, sigma)
    mean_squared = ObservationRecipe.ModelErrorScaleDiagonal(1.0)
    floor = max.(
        sigma^2 .*
        ObservationRecipe.QuantileDiagonal(0.5, ObservationRecipe.VarianceDiagonal()),
        ObservationRecipe.QuantileDiagonal(0.5, mean_squared),
    )
    diagonal =
        ObservationRecipe.ResidualVarianceDiagonal(rank) .+
        ObservationRecipe.ScalarDiagonal(float.(vcat(beta))) .^ 2 .*
        max.(mean_squared, floor)
    return ObservationRecipe.SVDplusDCovariance(diagonal; rank)
end

"""
    make_observation_vector(var, sample_date_ranges; covariance_date_ranges = sample_date_ranges, reduce_window = CalibrationTools.slice_window, beta = 0.05, rank = 2, sigma = 1e-3, use_latitude_weights = true, min_cosd_lat = 0.1, noise_sd = nothing, effective_entries = nothing, FT = Float32)

Build one `EKP.Observation` per `[start, stop)` window in `sample_date_ranges`, applying
`reduce_window(var, date_range)` per window. Uses diagonal noise `noise_sd` when given,
otherwise an `SVDplusD` covariance estimated across `covariance_date_ranges` (flooring
zero-crossing means at their median), scaled by `n_entries / effective_entries` when
`effective_entries` is set.
"""
function make_observation_vector(
    var,
    sample_date_ranges;
    covariance_date_ranges = sample_date_ranges,
    reduce_window = CalibrationTools.slice_window,
    beta = 0.05,
    rank = 2,
    sigma = 1e-3,
    use_latitude_weights = true,
    min_cosd_lat = 0.1,
    noise_sd = nothing,
    effective_entries = nothing,
    FT = Float32,
)
    if !isnothing(noise_sd)
        return map(sample_date_ranges) do date_range
            reduced = reduce_window(var, date_range)
            samples = SampleBuilder.build_samples([reduced]; FT)
            scale = covariance_scale(samples, effective_entries)
            cov = ObservationRecipe.DiagonalCovariance(
                ObservationRecipe.ScalarDiagonal(scale * noise_sd^2),
            )
            ObservationRecipe.observation(cov, samples, 1)
        end
    end
    check_nonoverlapping_ranges(covariance_date_ranges)
    reduced_windows = [reduce_window(var, r) for r in covariance_date_ranges]
    samples = SampleBuilder.build_samples(
        reshape(reduced_windows, 1, :);
        FT,
        ignore_dims = ("time",),
    )
    @info "Built covariance samples" samples
    sample_mean = Statistics.mean(SampleBuilder.get_samples(samples); dims = 2)
    floor_mean = any(<(0), sample_mean) && any(>(0), sample_mean)
    first_reduced = first(reduced_windows)
    @info "Using SVDplusD covariance matrix with" name =
        ClimaAnalysis.short_name(first_reduced) beta rank sigma floor_mean use_latitude_weights min_cosd_lat effective_entries
    covar_estimator = model_error_covariance(; rank, beta, sigma, floor_mean)

    weighted_samples = samples
    use_latitude_weights &&
        ClimaAnalysis.has_latitude(first_reduced) &&
        (
            weighted_samples =
                weighted_samples |> SampleBuilder.LatitudeWeighting(; min_cosd_lat)
        )
    !isnothing(effective_entries) && (
        weighted_samples =
            weighted_samples |> SampleBuilder.PerCollectionWeighting(
                sqrt(covariance_scale(samples, effective_entries)),
            )
    )
    return map(sample_date_ranges) do date_range
        i = findfirst(==(date_range), covariance_date_ranges)
        isnothing(i) && error(
            "The target $date_range is not one of the covariance_date_ranges, which the \
            observation is taken from",
        )
        ObservationRecipe.observation(covar_estimator, weighted_samples, i)
    end
end

"""
    build_observation_vector(raw_vars, coverage_masks, config)

Build one combined `EKP.Observation` per target window from `raw_vars`, with one noise
covariance block per observable in `config.observables`.
"""
function build_observation_vector(raw_vars, coverage_masks, config)
    vars_by_field = Dict(ClimaAnalysis.short_name(v) => v for v in raw_vars)
    per_observable = map(config.observables) do o
        haskey(vars_by_field, o.field) ||
            error("No variable for field $(o.field) (observable $(o.name))")
        var = vars_by_field[o.field]
        mask = get(coverage_masks, o.field, nothing)
        make_observation_vector(
            var,
            config.sample_date_ranges;
            covariance_date_ranges = config.covariance_date_ranges,
            reduce_window = (v, r) -> CalibrationTools.reduce_window(v, o, r; mask),
            beta = something(o.model_error_fraction, 0.0),
            noise_sd = o.noise_sd,
            effective_entries = o.effective_entries,
        )
    end
    has_scaled = any(o -> !isnothing(o.effective_entries), config.observables)
    entry_counts = Int[]
    for (o, obs_vec) in zip(config.observables, per_observable)
        n_entries = length(EKP.get_obs(first(obs_vec)))
        push!(entry_counts, n_entries)
        m_i = isnothing(o.effective_entries) ? Float64(n_entries) : o.effective_entries
        if !isnothing(o.noise_sd)
            effective_sd = round(o.noise_sd * sqrt(n_entries / m_i); sigdigits = 3)
            @info "Observable summary" name = o.name entries = n_entries effective_entries =
                m_i noise_sd = o.noise_sd effective_sd
        else
            @info "Observable summary" name = o.name entries = n_entries effective_entries =
                m_i model_error_fraction = o.model_error_fraction
        end
    end
    if !has_scaled && any(==(1), entry_counts) && any(>(100), entry_counts)
        @warn "Combining a 1-entry observable with a $(maximum(entry_counts))-entry " *
              "observable while effective_entries is nothing gives the scalar negligible " *
              "weight. Set effective_entries on each observable to balance them."
    end
    return [
        EKP.combine_observations([obs[i] for obs in per_observable]) for
        i in eachindex(first(per_observable))
    ]
end

"""
    lonlat_regridder(config_dict)

Return a function that resamples an `OutputVar` to the longitudes and latitudes of the
diagnostics of the coupler configuration `config_dict`.
"""
function lonlat_regridder(config_dict)
    if !isnothing(get(config_dict, "netcdf_interpolation_num_points", nothing))
        (nlon, nlat, _) = tuple(config_dict["netcdf_interpolation_num_points"]...)
    else
        h_elem = get(config_dict, "h_elem", 12)
        nlon = h_elem * 4 * 3
        nlat = nlon ÷ 2
        @info "Using model grid from h_elem=$h_elem: $(nlon)×$(nlat)"
    end
    lon_vals = range(-180, 180, nlon)
    lat_vals = range(-90, 90, nlat)
    return var -> ClimaAnalysis.resampled_as(var; longitude = lon_vals, latitude = lat_vals)
end

function CalibrationTools.generate_observations(
    config::CalibrationTools.CalibrateConfig;
    data_loader = CalibrationTools.default_data_loader(),
)
    (; observables, sample_date_ranges, covariance_date_ranges, output_dir) = config
    observation_vector_filepath = CalibrationTools.observation_vector_path(output_dir)
    if isfile(observation_vector_filepath)
        @info "Using the observations in $observation_vector_filepath"
        return nothing
    end
    if any(o -> !isnothing(o.model_error_fraction), observables)
        length(unique(covariance_date_ranges)) >= 3 ||
            error("The config needs at least 3 distinct covariance_date_ranges")
    end
    mkpath(output_dir)

    vars = map(unique(o.field for o in observables)) do field
        source_data_loader = CalibrationTools.find_source_loader(data_loader, field)
        @info "Retrieving $field from $(typeof(source_data_loader))"
        return get(source_data_loader, field)
    end

    vars = CalibrationTools.select_pressure_levels.(vars, Ref(config.pressure_levels))
    regridder = lonlat_regridder(
        ClimaCoupler.Input.get_coupler_config_dict(
            config.config_file;
            overrides = config.config_overrides,
        ),
    )
    vars = regridder.(vars)

    mask_date_ranges = unique(vcat(sample_date_ranges, covariance_date_ranges))
    coverage_masks = Dict{String, Any}()
    for var in vars
        mask = CalibrationTools.coverage_mask(var, mask_date_ranges)
        isnothing(mask) || (coverage_masks[ClimaAnalysis.short_name(var)] = mask)
    end

    JLD2.save_object(CalibrationTools.coverage_mask_path(output_dir), coverage_masks)
    observation_vec = build_observation_vector(vars, coverage_masks, config)
    JLD2.save_object(observation_vector_filepath, observation_vec)

    for (i, obs) in enumerate(observation_vec)
        @info "Observation $i"
        @info ObservationRecipe.reconstruct_vars(obs)
    end
    return observation_vec
end
