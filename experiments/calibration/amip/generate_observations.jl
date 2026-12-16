if abspath(PROGRAM_FILE) == @__FILE__
    # Prevent MPI from being used when generating observations.
    ENV["CLIMACOMMS_CONTEXT"] = "SINGLETON"
end

import ClimaAnalysis
import ClimaCalibrate: ObservationRecipe
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import JLD2

include(joinpath(@__DIR__, "observations.jl"))

function get_lonlat_regridder(config_file)
    config_dict = ClimaCoupler.Input.get_coupler_config_dict(config_file)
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

"""
    generate_observations(config; data_loader = CalibrationTools.default_data_loader())

Build and save the coverage masks and observation vector for `config` to
`config.output_dir`.
"""
function generate_observations(config; data_loader = CalibrationTools.default_data_loader())
    (; observables, sample_date_ranges, covariance_date_ranges, output_dir) = config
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
    lonlat_regridder = get_lonlat_regridder(config.config_file)
    vars = lonlat_regridder.(vars)

    mask_date_ranges = unique(vcat(sample_date_ranges, covariance_date_ranges))
    coverage_masks = Dict{String, Any}()
    for var in vars
        mask = CalibrationTools.coverage_mask(var, mask_date_ranges)
        isnothing(mask) || (coverage_masks[ClimaAnalysis.short_name(var)] = mask)
    end

    JLD2.save_object(CalibrationTools.coverage_mask_path(output_dir), coverage_masks)
    observation_vec = build_observation_vector(vars, coverage_masks, config)
    JLD2.save_object(CalibrationTools.observation_vector_path(output_dir), observation_vec)

    for (i, obs) in enumerate(observation_vec)
        @info "Observation $i"
        @info ObservationRecipe.reconstruct_vars(obs)
    end
    return observation_vec
end

if abspath(PROGRAM_FILE) == @__FILE__
    config_dir = joinpath(@__DIR__, "config")
    config_path =
        haskey(ENV, "TEST_CALIBRATION") ? joinpath(config_dir, "pipeline_test.jl") :
        get(ENV, "CALIBRATION_CONFIG", joinpath(config_dir, "year2010_rsut_rlut_pr.jl"))
    @info "Using calibration configuration in: $config_path"
    generate_observations(Base.include(Module(), config_path))
end
