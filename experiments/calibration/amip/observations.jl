import Statistics
import ClimaAnalysis
import ClimaCalibrate: ObservationRecipe, SampleBuilder
import ClimaCoupler: CalibrationTools
import EnsembleKalmanProcesses as EKP

function covariance_scale(samples, effective_entries)
    isnothing(effective_entries) && return 1.0
    n_entries = size(SampleBuilder.get_samples(samples), 1)
    return n_entries / effective_entries
end

function check_nonoverlapping_ranges(date_ranges)
    sorted = sort(collect(date_ranges); by = first)
    for (left, right) in zip(sorted[1:(end - 1)], sorted[2:end])
        last(left) <= first(right) || @warn(
            "Covariance date ranges $left and $right overlap, so the samples built from " *
            "them share time slices and are not independent.",
            maxlog = 1,
        )
    end
    return nothing
end

"""
    model_error_covariance(; rank, beta, sigma, floor_mean = false)

`SVDplusModelErrorCovariance`, flooring the squared mean at its spatial median when
`floor_mean` is true so zero crossings in anomaly maps do not dominate the loss.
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
