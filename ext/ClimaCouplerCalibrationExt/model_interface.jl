"""
    CouplerModelInterface <: ClimaCalibrate.AbstractModelInterface

A model interface struct for running the AMIP calibration pipeline.

See the ClimaCalibrate.jl documentation for the methods that
`CouplerModelInterface` should implement.
"""
struct CouplerModelInterface{C} <: ClimaCalibrate.AbstractModelInterface
    "The calibration configuration"
    config::C

    "Whether the `forward_model` emulates the diagnostics instead of running the
    simulation. The diagnostics have the correct metadata, but the values may be
    nonsensical, so this is only for testing the pipeline."
    emulate_diagnostics::Bool
end

"""
    CouplerModelInterface(config; emulate_diagnostics = false)

Construct a `CouplerModelInterface` from the calibration config `config`.
"""
CouplerModelInterface(config; emulate_diagnostics = false) =
    CouplerModelInterface(config, emulate_diagnostics)

"""
    ClimaCalibrate.forward_model(interface::CouplerModelInterface, iter, member)

Run a coupled model simulation.

The configuration of the simulation is saved to `coupler_config.yml` in the directory of the
ensemble member.

This function may be called in parallel depending on the ClimaCalibrate backend
used.
"""
function ClimaCalibrate.forward_model(interface::CouplerModelInterface, iter, member)
    (; config) = interface
    start_date, stop_date = CalibrationTools.simulation_dates(config, iter)
    member_dir = ClimaCalibrate.path_to_ensemble_member(config.output_dir, iter, member)
    config_dict = CalibrationTools.member_config(
        config.config_file;
        start_date,
        stop_date,
        parameter_file = ClimaCalibrate.parameter_path(config.output_dir, iter, member),
        output_dir = member_dir,
        overrides = config.config_overrides,
    )
    YAML.write_file(joinpath(member_dir, "coupler_config.yml"), config_dict)

    @info "Simulation dates" start_date stop_date

    if interface.emulate_diagnostics
        @info "Emulating diagnostics for test calibration"
        CalibrationTools.setup_and_emulate_diagnostics(config_dict)
    else
        ClimaCoupler.SimCoordinator.setup_and_run(config_dict)
    end
    @info "Completed member $member"
    return nothing
end

const MEMBER_CODE = joinpath(@__DIR__, "member_code.jl")

"""
    ClimaCalibrate.model_interface_filepath(::CouplerModelInterface)

Return the path to the file that loads the code of a member, including the definition of
`CouplerModelInterface` and its methods.

This is required to use the `ClimaCalibrate.HPCBackend`s.
"""
ClimaCalibrate.model_interface_filepath(::CouplerModelInterface) = MEMBER_CODE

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

    for m in 1:EKP.get_N_ens(ekp)
        member_path = ClimaCalibrate.path_to_ensemble_member(output_dir, iteration, m)
        simdir_path =
            CalibrationTools.member_diagnostics_dir(config.config_file, member_path)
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

"""
    ClimaCalibrate.analyze_iteration(
        interface::CouplerModelInterface,
        ekp,
        g_ensemble,
        prior,
        output_dir,
        iteration,
    )

Log the ensemble spread of `iteration`, and plot it with
`CalibrationTools.plot_iteration`. ClimaCalibrate catches a failure of this function, so
the calibration continues either way.
"""
function ClimaCalibrate.analyze_iteration(
    interface::CouplerModelInterface,
    ekp,
    g_ensemble,
    prior,
    output_dir,
    iteration,
)
    @info "Ensemble spread: $(scalar_spread(ekp))"
    CalibrationTools.plot_iteration(interface.config, ekp, prior, output_dir, iteration)
    return nothing
end

"""
    scalar_spread(ekp)

Compute the mean over ensemble members of the squared Euclidean distance of the
forward model outputs from the ensemble mean.
"""
function scalar_spread(ekp)
    g_mean_final = EKP.get_g_mean_final(ekp)
    g_final = EKP.get_g_final(ekp)
    sq_dists = [sum((col .- g_mean_final) .^ 2) for col in eachcol(g_final)]
    return Statistics.mean(sq_dists)
end
