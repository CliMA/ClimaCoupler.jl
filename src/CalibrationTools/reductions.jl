"""
    select_pressure_levels(var, pressure_levels::Union{Vector, AbstractFloat})

Select the `pressure_levels` from `var` if pressure is a dimension of `var`.
"""
function select_pressure_levels(var, pressure_levels::Union{Vector, AbstractFloat})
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
    slice_window(var, date_range)

Slice `var` to the timestamps `d` inside the `[start, stop)` window `date_range` (start
included, stop excluded). Errors if `var` has no timestamps in the window.
"""
function slice_window(var, date_range)
    start, stop = date_range
    dates = ClimaAnalysis.dates(var)
    keep = findall(d -> start <= d < stop, dates)
    isempty(keep) &&
        error("$(ClimaAnalysis.short_name(var)) has no values in [$start, $stop)")
    return ClimaAnalysis.select(var; by = ClimaAnalysis.Index(), time = keep)
end

"""
    zonal_average(var)

Average `var` over longitude, ignoring `NaN`s. Errors if `var` has no longitude dimension.
"""
function zonal_average(var)
    ClimaAnalysis.has_longitude(var) ||
        error("Variable $(ClimaAnalysis.short_name(var)) has no longitude")
    @info "Zonal (longitude) averaging $(ClimaAnalysis.short_name(var))"
    return ClimaAnalysis.average_lon(var; ignore_nan = true)
end

"""
    global_mean(var)

The area-weighted horizontal mean of `var`, ignoring `NaN`s. Averages over longitude and
latitude when both are present, or latitude alone (weighted by `cosd(lat)`) after
`zonal_average`.
"""
function global_mean(var)
    ClimaAnalysis.has_latitude(var) ||
        error("Variable $(ClimaAnalysis.short_name(var)) has no latitude")
    ClimaAnalysis.has_longitude(var) &&
        return ClimaAnalysis.average_lonlat(var; ignore_nan = true, weighted = true)
    return ClimaAnalysis.average_lat(var; ignore_nan = true, weighted = true)
end

"""
    remove_global_mean(var)

`var` minus its horizontal mean (`global_mean(var)`) at each remaining coordinate, ignoring
`NaN`s: the spatial pattern of the field without its global offset. Composes cleanly after
`zonal_average` and on pressure-level fields.
"""
function remove_global_mean(var)
    mean = global_mean(var)
    dropped = Set{Int}()
    ClimaAnalysis.has_longitude(var) &&
        push!(dropped, var.dim2index[ClimaAnalysis.longitude_name(var)])
    ClimaAnalysis.has_latitude(var) &&
        push!(dropped, var.dim2index[ClimaAnalysis.latitude_name(var)])
    mean_shape = ntuple(d -> d in dropped ? 1 : size(var.data, d), ndims(var.data))
    data = var.data .- reshape(mean.data, mean_shape)
    return ClimaAnalysis.OutputVar(var.attributes, var.dims, var.dim_attributes, data)
end

"""
    time_mean(var)

Average `var` over all timestamps in the current `[start, stop)` window, ignoring `NaN`s,
and keep a length-1 time dimension dated by the window's first timestamp.
"""
function time_mean(var)
    position = var.dim2index[ClimaAnalysis.time_name(var)]
    avg = ClimaAnalysis.average_time(var; ignore_nan = true)
    kept = ClimaAnalysis.select(var; by = ClimaAnalysis.Index(), time = [1])
    shape = ntuple(d -> d == position ? 1 : size(var.data, d), ndims(var.data))
    return ClimaAnalysis.OutputVar(
        kept.attributes,
        kept.dims,
        kept.dim_attributes,
        reshape(avg.data, shape),
    )
end

"""
    remove_time_mean(var)

`var` minus its window time mean (`time_mean(var)`) at every point: the time anomaly within
the current `[start, stop)` window, ignoring `NaN`s.
"""
function remove_time_mean(var)
    mean = time_mean(var)
    data = var.data .- mean.data
    return ClimaAnalysis.OutputVar(var.attributes, var.dims, var.dim_attributes, data)
end

"""
    seasonal_average(var)

Average `var` over each meteorological season (DJF, MAM, JJA, SON) in the current window,
dated by each season's first month. Errors if any season bin does not cover all three
months (for example a partial window or a January-to-December calendar year that splits
DJF).
"""
function seasonal_average(var)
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
    seasonal_anomaly(var)

Each season's mean minus the window's seasonal mean (`remove_time_mean ∘ seasonal_average`).
On a complete December-to-November year, the four seasonal anomalies sum to zero at every
point.
"""
seasonal_anomaly(var) = (remove_time_mean ∘ seasonal_average)(var)

function renamed(var, name)
    attributes = copy(var.attributes)
    attributes["short_name"] = name
    return ClimaAnalysis.OutputVar(attributes, var.dims, var.dim_attributes, var.data)
end

"""
    reduce_window(var, observable, date_range; mask = nothing)

Slice `var` to `[start, stop)` `date_range`, apply `mask` if given, run `observable.reduce`,
and rename the result to `observable.name`.
"""
function reduce_window(var, observable, date_range; mask = nothing)
    windowed = slice_window(var, date_range)
    masked = isnothing(mask) ? windowed : mask(windowed)
    reduced = observable.reduce(masked)
    return observable.field == observable.name ? reduced : renamed(reduced, observable.name)
end

"""
    coverage_mask(var, date_ranges)

Return a longitude-latitude mask setting points missing at any date in the `[start, stop)`
`date_ranges` to `NaN`, or `nothing` if `var` has no missing points. Apply identically to
observations and simulations before spatial reductions.
"""
function coverage_mask(var, date_ranges)
    tname = ClimaAnalysis.time_name(var)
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
    uncovered = isnan.(Array(selectdim(in_use.data, in_use.dim2index[tname], 1)))
    any(uncovered) || return nothing

    dims = empty(var.dims)
    dim_attributes = empty(var.dim_attributes)
    for name in filter(!=(tname), collect(keys(var.dims)))
        dims[name] = var.dims[name]
        haskey(var.dim_attributes, name) &&
            (dim_attributes[name] = var.dim_attributes[name])
    end
    @info "Coverage mask for $(ClimaAnalysis.short_name(var))" missing_fraction =
        round(count(uncovered) / length(uncovered); digits = 3)
    return ClimaAnalysis.generate_lonlat_mask(
        ClimaAnalysis.OutputVar(
            deepcopy(var.attributes),
            dims,
            dim_attributes,
            Float64.(.!uncovered),
        ),
        NaN,
        1,
    )
end
