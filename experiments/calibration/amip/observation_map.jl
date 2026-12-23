import JLD2
import ClimaAnalysis
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import ClimaCalibrate
import ClimaCalibrate: EnsembleBuilder
import ClimaCalibrate.Checker: SequentialIndicesChecker
import EnsembleKalmanProcesses as EKP

# Override JLD2's default_iotype to use IOStream instead of MmapIO
# This avoids Bus errors from memory-mapped files on Lustre filesystem
JLD2.default_iotype() = IOStream

function set_unitless_units!(var)
    if ClimaAnalysis.units(var) == ""
        var.attributes["units"] = "unitless"
    end
    return var
end

function observable(config, name)
    i = findfirst(o -> o.name == name, config.observables)
    isnothing(i) && error("$name is not one of the config's observables")
    return config.observables[i]
end

function mask_and_reduce(vars, coverage_masks, config, date_range; names = nothing)
    selected =
        isnothing(names) ? config.observables : [observable(config, name) for name in names]
    values = ClimaAnalysis.OutputVar[]
    for o in selected
        matched = false
        for var in vars
            field = ClimaAnalysis.short_name(var)
            field == o.field || continue
            matched = true
            mask = get(coverage_masks, field, nothing)
            push!(values, CalibrationTools.reduce_window(var, o, date_range; mask))
        end
        matched || error("No variable for field $(o.field) (observable $(o.name))")
    end
    return values
end

function preprocess_sim_vars(vars, config, date_range; names = nothing)
    vars = set_unitless_units!.(vars)
    vars = CalibrationTools.select_pressure_levels.(vars, Ref(config.pressure_levels))
    coverage_fp = CalibrationTools.coverage_mask_path(config.output_dir)
    coverage_masks =
        isfile(coverage_fp) ? JLD2.load_object(coverage_fp) : Dict{String, Any}()
    isfile(coverage_fp) ||
        @warn "No coverage masks found, so the simulation will be averaged \
over points the observation does not cover. Regenerate the observations to create \
them." coverage_fp
    return mask_and_reduce(vars, coverage_masks, config, date_range; names)
end

function load_and_preprocess_vars(
    simdir::ClimaAnalysis.SimDir,
    short_names,
    config,
    date_range,
)
    vars = []
    for short_name in unique(observable(config, name).field for name in short_names)
        append!(vars, CalibrationTools.model_var(simdir, short_name))
    end
    return preprocess_sim_vars(vars, config, date_range; names = short_names)
end

function process_member_data!(
    g_ens_builder,
    diagnostics_folder_path,
    col_idx,
    config,
    date_range,
)
    short_names = EnsembleBuilder.missing_short_names(g_ens_builder, col_idx)
    @info "Short names: $short_names"

    simdir = ClimaAnalysis.SimDir(diagnostics_folder_path)
    vars = load_and_preprocess_vars(simdir, short_names, config, date_range)

    for variable in vars
        EnsembleBuilder.fill_g_ens_col!(
            g_ens_builder,
            col_idx,
            variable;
            checkers = (SequentialIndicesChecker(),),
            verbose = true,
        )
    end

    return vars
end

get_job_id(config::ClimaCoupler.CalibrationTools.CalibrateConfig) =
    replace(basename(config.config_file), ".yml" => "")

"""
    ClimaCalibrate.observation_map(interface::CouplerModelInterface, iteration)

Compute the G ensemble matrix from the forward model outputs.
"""
function ClimaCalibrate.observation_map(interface::CouplerModelInterface, iteration)
    (; config) = interface
    (; output_dir) = config
    date_range = config.sample_date_ranges[iteration]
    ekp = JLD2.load_object(ClimaCalibrate.ekp_path(output_dir, iteration))

    g_ens_builder = EnsembleBuilder.GEnsembleBuilder(ekp)
    job_id = get_job_id(config)

    for m in 1:EKP.get_N_ens(ekp)
        member_path = ClimaCalibrate.path_to_ensemble_member(output_dir, iteration, m)
        simdir_path = joinpath(member_path, job_id, "output_active")
        @info "Processing member $m: $simdir_path"
        try
            process_member_data!(g_ens_builder, simdir_path, m, config, date_range)
        catch e
            @error "Ensemble member $m failed" exception = (e, catch_backtrace())
            # Fill failed member column with NaN so EKP can handle the failure
            EnsembleBuilder.fill_g_ens_col!(g_ens_builder, m, NaN)
        end
    end

    g_ens = EnsembleBuilder.get_g_ensemble(g_ens_builder)
    # Too many NaNs - abort (90% threshold like subseasonal)
    if count(isnan, g_ens) > 0.9 * length(g_ens)
        error("Too many NaNs")
    end
    EnsembleBuilder.is_complete(g_ens_builder) ||
        error("G ensemble matrix is not completed")

    return g_ens
end
