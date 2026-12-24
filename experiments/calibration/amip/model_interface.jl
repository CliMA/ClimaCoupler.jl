import ClimaCoupler
import ClimaCoupler: CalibrationTools
import ClimaCalibrate

include(joinpath(pkgdir(ClimaCoupler), "experiments", "AMIP", "code_loading.jl"))

import Pkg
import Statistics
import YAML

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
    Pkg.status()
    (; config) = interface
    start_date, stop_date = CalibrationTools.simulation_dates(config, iter)
    member_dir = ClimaCalibrate.path_to_ensemble_member(config.output_dir, iter, member)
    config_dict = CalibrationTools.member_config(
        config.config_file;
        start_date,
        stop_date,
        parameter_file = ClimaCalibrate.parameter_path(config.output_dir, iter, member),
        output_dir = member_dir,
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

"""
    ClimaCalibrate.model_interface_filepath(::CouplerModelInterface)

Return a filepath to the definition of the `CouplerModelInterface` struct and
all its associated methods.

This is required to use the `ClimaCalibrate.HPCBackend`s.
"""
function ClimaCalibrate.model_interface_filepath(::CouplerModelInterface)
    return @__FILE__
end

include(
    joinpath(
        pkgdir(ClimaCoupler),
        "experiments",
        "calibration",
        "amip",
        "observation_map.jl",
    ),
)

include(
    joinpath(
        pkgdir(ClimaCoupler),
        "experiments",
        "calibration",
        "amip",
        "post_analyze_iteration.jl",
    ),
)
