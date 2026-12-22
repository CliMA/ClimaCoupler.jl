_dim_index(var::ClimaAnalysis.OutputVar, name::AbstractString) =
    findfirst(==(name), collect(ClimaAnalysis.dim_names(var)))

"""
    select_pressure_levels(
        var::ClimaAnalysis.OutputVar,
        pressure_levels::Union{Vector, AbstractFloat},
    )

Select `pressure_levels` from `var` if pressure is a dimension of `var`. Passing a vector
keeps the pressure dimension, while passing a scalar drops it.
"""
function select_pressure_levels(
    var::ClimaAnalysis.OutputVar,
    pressure_levels::Union{Vector, AbstractFloat},
)
    if ClimaAnalysis.has_pressure(var)
        @info "Selecting pressure levels: $(pressure_levels) for $(ClimaAnalysis.short_name(var))"
        var = ClimaAnalysis.select(
            var;
            by = ClimaAnalysis.MatchValue(),
            pressure_level = pressure_levels,
        )
    end
    return var
end

"""
    slice_window(var::ClimaAnalysis.OutputVar, date_range)

Slice `var` to the timestamps `d` inside the `[start, stop)` window `date_range` (start
included, stop excluded). Errors if `var` has no timestamps in the window.
"""
function slice_window(var::ClimaAnalysis.OutputVar, date_range)
    start, stop = date_range
    dates = ClimaAnalysis.dates(var)
    keep = findall(d -> start <= d < stop, dates)
    isempty(keep) &&
        error("$(ClimaAnalysis.short_name(var)) has no values in [$start, $stop)")
    return ClimaAnalysis.select(var; by = ClimaAnalysis.Index(), time = keep)
end

"""
    zonal_average(var::ClimaAnalysis.OutputVar)

Average `var` over longitude, ignoring `NaN`s. Errors if `var` has no longitude dimension.
"""
function zonal_average(var::ClimaAnalysis.OutputVar)
    ClimaAnalysis.has_longitude(var) ||
        error("Variable $(ClimaAnalysis.short_name(var)) has no longitude")
    @info "Zonal (longitude) averaging $(ClimaAnalysis.short_name(var))"
    return ClimaAnalysis.average_lon(var; ignore_nan = true)
end

"""
    global_mean(var::ClimaAnalysis.OutputVar)

The area-weighted horizontal mean of `var`, ignoring `NaN`s. Averages over longitude and
latitude when both are present, or over latitude alone (weighted by `cosd(lat)`) when
longitude is absent.
"""
function global_mean(var::ClimaAnalysis.OutputVar)
    ClimaAnalysis.has_latitude(var) ||
        error("Variable $(ClimaAnalysis.short_name(var)) has no latitude")
    ClimaAnalysis.has_longitude(var) &&
        return ClimaAnalysis.average_lonlat(var; ignore_nan = true, weighted = true)
    return ClimaAnalysis.average_lat(var; ignore_nan = true, weighted = true)
end

"""
    remove_global_mean(var::ClimaAnalysis.OutputVar)

`var` minus its horizontal mean (`global_mean(var)`) at each remaining coordinate, ignoring
`NaN`s: the spatial pattern of the field without its global offset. Works on fields with or
without longitude and on pressure-level fields.
"""
function remove_global_mean(var::ClimaAnalysis.OutputVar)
    mean = global_mean(var)
    dim_names = collect(ClimaAnalysis.dim_names(var))
    dropped = Set{String}()
    ClimaAnalysis.has_longitude(var) && push!(dropped, ClimaAnalysis.longitude_name(var))
    ClimaAnalysis.has_latitude(var) && push!(dropped, ClimaAnalysis.latitude_name(var))
    mean_shape =
        ntuple(d -> dim_names[d] in dropped ? 1 : size(var.data, d), ndims(var.data))
    data = var.data .- reshape(mean.data, mean_shape)
    return ClimaAnalysis.remake(var; data)
end

"""
    time_mean(var::ClimaAnalysis.OutputVar)

Average `var` over all timestamps in the current `[start, stop)` window, ignoring `NaN`s,
and keep a length-1 time dimension dated by the window's first timestamp.
"""
function time_mean(var::ClimaAnalysis.OutputVar)
    position = _dim_index(var, ClimaAnalysis.time_name(var))
    avg = ClimaAnalysis.average_time(var; ignore_nan = true)
    kept = ClimaAnalysis.select(var; by = ClimaAnalysis.Index(), time = [1])
    shape = ntuple(d -> d == position ? 1 : size(var.data, d), ndims(var.data))
    return ClimaAnalysis.remake(kept; data = reshape(avg.data, shape))
end

"""
    remove_time_mean(var::ClimaAnalysis.OutputVar)

`var` minus its window time mean (`time_mean(var)`) at every point: the time anomaly within
the current `[start, stop)` window, ignoring `NaN`s.
"""
function remove_time_mean(var::ClimaAnalysis.OutputVar)
    mean = time_mean(var)
    return ClimaAnalysis.remake(var; data = var.data .- mean.data)
end

"""
    seasonal_average(var::ClimaAnalysis.OutputVar)

Average `var` over each meteorological season (DJF, MAM, JJA, SON) in the current window,
dated by each season's first month. Errors if any season bin does not cover all three
months (for example a partial window or a January-to-December calendar year that splits
DJF).
"""
function seasonal_average(var::ClimaAnalysis.OutputVar)
    @info "Seasonal averaging $(ClimaAnalysis.short_name(var))"
    seasons = filter(!isempty, ClimaAnalysis.split_by_season_across_time(var))
    for s in seasons
        n_months = length(unique(Dates.yearmonth.(ClimaAnalysis.dates(s))))
        n_months == 3 || error(
            "$(ClimaAnalysis.short_name(var)) season $(s.attributes["season"]) " *
            "$(s.attributes["year"]) has $n_months month(s), expected 3. " *
            "Use [start, stop) windows aligned to 3-month seasons (DJF, MAM, JJA, SON).",
        )
    end
    return ClimaAnalysis.average_season_across_time(var)
end

"""
    seasonal_anomaly(var::ClimaAnalysis.OutputVar)

Compute `remove_time_mean(seasonal_average(var))`: average `var` into 3-month seasons in
the time window, then subtract the single time-mean field across those seasons at every
spatial point (not a per-season multi-year climatology). On a complete December-to-November
year, the four seasonal anomalies sum to zero at every point.
"""
seasonal_anomaly(var::ClimaAnalysis.OutputVar) = (remove_time_mean ∘ seasonal_average)(var)

function renamed(var::ClimaAnalysis.OutputVar, name)
    attributes = copy(var.attributes)
    attributes["short_name"] = name
    return ClimaAnalysis.remake(var; attributes)
end

"""
    reduce_window(var::ClimaAnalysis.OutputVar, observable, date_range; mask = nothing)

Slice `var` to `[start, stop)` `date_range`, apply `mask` if given, run `observable.reduce`,
and set the result's `short_name` to `observable.name` so multiple observables derived from
the same `field` stay distinct in EKP.
"""
function reduce_window(var::ClimaAnalysis.OutputVar, observable, date_range; mask = nothing)
    windowed = slice_window(var, date_range)
    masked = isnothing(mask) ? windowed : mask(windowed)
    reduced = observable.reduce(masked)
    return ClimaAnalysis.short_name(reduced) == observable.name ? reduced :
           renamed(reduced, observable.name)
end

"""
    coverage_mask(var::ClimaAnalysis.OutputVar, date_ranges)

Return a longitude-latitude mask setting points missing at any date in the `[start, stop)`
`date_ranges` to `NaN`, or `nothing` if `var` has no missing points. Apply identically to
observations and simulations before spatial reductions.

`var` must have a time dimension. When missing values are present, `var` must be a 3D
`(longitude, latitude, time)` field because the mask is 2D in longitude and latitude.
"""
function coverage_mask(var::ClimaAnalysis.OutputVar, date_ranges)
    keep = findall(
        date -> any(range -> first(range) <= date < last(range), date_ranges),
        ClimaAnalysis.dates(var),
    )
    isempty(keep) && error(
        "None of the date ranges $(date_ranges) are in $(ClimaAnalysis.short_name(var)), check them against the observational data.",
    )

    # One coverage for every date in use: missing at any of them is missing at all of them.
    in_use = ClimaAnalysis.select(var; by = ClimaAnalysis.Index(), time = keep)
    ClimaAnalysis.propagate_nans!(in_use)
    slice = ClimaAnalysis.select(in_use; by = ClimaAnalysis.Index(), time = 1)
    uncovered = isnan.(slice.data)
    any(uncovered) || return nothing

    (
        ClimaAnalysis.has_longitude(slice) &&
        ClimaAnalysis.has_latitude(slice) &&
        ndims(slice.data) == 2
    ) || error(
        "coverage_mask only supports 3D (longitude, latitude, time) fields with missing " *
        "values, got $(ClimaAnalysis.short_name(var)) with dimensions " *
        "$(collect(ClimaAnalysis.dim_names(var))).",
    )
    @info "Coverage mask for $(ClimaAnalysis.short_name(var))" missing_fraction =
        round(count(uncovered) / length(uncovered); digits = 3)
    return ClimaAnalysis.generate_lonlat_mask(
        ClimaAnalysis.remake(slice; data = Float64.(.!uncovered)),
        NaN,
        1,
    )
end
