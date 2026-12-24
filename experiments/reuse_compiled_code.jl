# Save the code that a launch compiles, so that later launches load it. How to use this:
# "Reusing compiled code" in `docs/src/performance.md`.
#
# Julia only keeps compiled code for packages. When it compiles a package, it runs the code
# in it, and saves everything that this compiles in a file. So we write a package that sets
# up a simulation and takes a few coupling steps, and compile it in a second Julia process.
# A launch that loads this package has the compiled code. If the model code, a package, or
# an option of Julia changed, Julia refuses the file, and the launch compiles as usual.
#
# Julia can't save more than 2 GiB in one file, so there are two packages, `Setup_<id>` and
# `Steps_<id>`. They are in `experiments/<AMIP or CMIP>/compiled_code/<id>`. The id is the
# name that the user chose, plus the device. While they are saved, the folder is `<id>_new`.
#
# To remove this feature, delete this file, the lines that `git grep compiled_code` finds,
# and `PrecompileTools` in the `experiments/AMIP` and `experiments/CMIP` projects.

import ClimaComms
ClimaComms.@import_required_backends
import ClimaCoupler: Input, Utilities
import FileWatching.Pidfile: trymkpidlock
import Logging: Debug, with_logger
import Test: TestLogger
import YAML

"""
    reuse_compiled_code(config_file)

Load the compiled code with the name that the option `reuse_compiled_code` has, and save it
first if there is none. If this doesn't work, say why. The launch then compiles as usual.
"""
function reuse_compiled_code(config_file)
    settings = compiled_code_settings(config_file)
    isnothing(settings) && return nothing
    (; name, id, folder, device_is_supported) = settings
    folder in LOAD_PATH && return nothing # an earlier run in this session has loaded it
    if !device_is_supported
        @warn "Compiled code can only be reused on one GPU or one CPU thread. This launch \
               compiles as usual."
        return nothing
    end
    try
        if !is_saved(folder, id)
            isdir("$(folder)_new") && error(
                "It isn't complete. Another launch is saving it, or saving it failed.",
            )
            save_compiled_code(config_file)
        end
        push!(LOAD_PATH, folder) # where Julia finds the packages
        push!(DEPOT_PATH, folder) # and their compiled files
        check_compiled_code(folder, id)
        Base.require(Main, Symbol("Steps_$id"))
        @info "Using the compiled code \"$name\", $(saved_with(folder, id)). This launch \
               only compiles what that run didn't need. $(how_to_save(config_file))"
    catch exception
        exception isa InterruptException && rethrow()
        @warn "The compiled code \"$name\" can't be used. This launch compiles as usual.\n\
               $(sprint(showerror, exception))\n$(how_to_save(config_file))"
    end
    return nothing
end

"""
    save_compiled_code(config_file)

Save the code that a run with `config_file` compiles, without starting the run. The option
`reuse_compiled_code`, in this file or on the command line, gives the name. If there is code
with this name, it is replaced when the new code is complete.
"""
function save_compiled_code(config_file)
    settings = compiled_code_settings(config_file)
    isnothing(settings) && error("Set the option `reuse_compiled_code` to a name first.")
    (; name, id, folder, device_is_supported, steps) = settings
    device_is_supported ||
        error("Compiled code can only be reused on one GPU or one CPU thread.")
    replaces =
        is_saved(folder, id) ? " It will replace the code $(saved_with(folder, id))." : ""
    mkpath(dirname(folder))
    # A lock that was not renewed for 10 s is from a process that was killed
    lock = trymkpidlock("$folder.lock"; stale_age = 10)
    lock == false && error("Another process is saving the compiled code \"$name\" now.")
    try
        @info "Compiling the code \"$name\" in a second Julia process and saving it in \
               $folder. This takes longer than the start of an ordinary run.$replaces"
        new_folder = "$(folder)_new"
        rm(new_folder; recursive = true, force = true)
        compile_packages(new_folder, id, abspath(config_file), steps)
        # Other runs may use the old files. Renaming them always works, and Julia deletes
        # the temporary folder when this process exits.
        ispath(folder) && mv(folder, joinpath(mktempdir(dirname(folder)), id))
        mv(new_folder, folder)
    finally
        close(lock)
    end
    @info "Saved the code compiled in the setup and the first $steps coupling steps."
    return nothing
end

# The options for `config_file`, or `nothing` if `reuse_compiled_code` is off
function compiled_code_settings(config_file)
    command_line = Input.parse_commandline(Input.argparse_settings())
    options = merge(command_line, YAML.load_file(config_file))
    name = string(options["reuse_compiled_code"])
    name in ("", "false", "nothing") && return nothing
    device = Utilities.get_device(options)
    device_is_supported =
        !(device isa ClimaComms.CPUMultiThreaded) &&
        ClimaComms.context(device) isa ClimaComms.SingletonCommsContext
    # The id is part of the names of the packages, which can't have other characters
    id = replace("$(name)_$(nameof(typeof(device)))", r"\W" => "_")
    folder = joinpath(dirname(Base.active_project()), "compiled_code", id)
    return (; name, id, folder, device_is_supported, steps = options["compiled_code_steps"])
end

is_saved(folder, id) = isfile(joinpath(folder, "Steps_$id.jl"))

# The first line of the package `Steps_<id>` says which run the code is from
saved_with(folder, id) = chopprefix(readline(joinpath(folder, "Steps_$id.jl")), "# ")

function how_to_save(config_file)
    call = "save_compiled_code($(repr(abspath(config_file))))"
    script = "include($(repr(@__FILE__))); $call"
    command = `julia --project=$(dirname(Base.active_project())) -e $script -- $ARGS`
    return "To save it again, run\n\n  $(strip(string(command), '`'))\n\nin a shell, or \
            call $call in an open Julia session."
end

"""
    compile_packages(folder, id, config_file, steps)

Write the packages `Setup_<id>` and `Steps_<id>` and compile them in a second Julia process.

`@compile_workload` marks the call whose compiled code Julia saves. `Steps_<id>` loads
`Setup_<id>`, so its file only has the code that is new. Both have the same packages loaded
as a run, because a package that is loaded later can make Julia discard compiled code.
"""
function compile_packages(folder, id, config_file, steps)
    code_loading = joinpath(dirname(Base.active_project()), "code_loading.jl")
    inputs = "$(repr(config_file)), $(repr(ARGS))"
    # Julia writes the two compiled packages to the first depot, which is `folder`. Other
    # packages that it compiles and files that it downloads belong in the usual depot.
    use_usual_depot = "push!(DEPOT_PATH, popfirst!(DEPOT_PATH))"
    setup_package = """
        module Setup_$id
        $use_usual_depot
        include($(repr(code_loading)))
        include($(repr(@__FILE__)))
        import PrecompileTools
        PrecompileTools.@compile_workload run_first_steps($inputs, 0)
        end
        """
    steps_package = """
        # saved with $config_file on $(Libc.strftime("%Y-%m-%d %H:%M", time()))
        module Steps_$id
        import Setup_$id
        $use_usual_depot
        import PrecompileTools
        PrecompileTools.@compile_workload Setup_$id.run_first_steps($inputs, $steps)
        end
        """
    script = """
        push!(LOAD_PATH, $(repr(folder)))
        pushfirst!(DEPOT_PATH, $(repr(folder)))
        import Steps_$id
        exit(Base.isprecompiled(Base.PkgId("Steps_$id")) ? 0 : 1)
        """
    mkpath(folder)
    write(joinpath(folder, "Setup_$id.jl"), setup_package)
    write(joinpath(folder, "Steps_$id.jl"), steps_package)
    project = Base.active_project()
    command = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $script`
    success(pipeline(command; stdout, stderr)) || error(
        "The code could not be saved. The error of the second Julia process is printed \
         above. If the model caused it, it also stops a run. If there is no error, the \
         model code changed in the meantime, or a package has `__precompile__(false)`.",
    )
    return nothing
end

# Set up the simulation as a run does, and take the first coupling steps
function run_first_steps(config_file, command_line, steps)
    copy!(ARGS, command_line)
    config_dict = Input.get_coupler_config_dict(config_file)
    overrides = (
        "coupler_output_dir" => mktempdir(),
        # Julia can hang when two tasks compile at the same time
        "step_concurrently" => false,
        "overlap_slow_surfaces" => false,
    )
    for (option, value) in overrides
        haskey(config_dict, option) ||
            error("`run_first_steps` sets the option `$option`, which doesn't exist.")
        config_dict[option] = value
    end
    cs = CoupledSimulation(config_dict)
    foreach(_ -> step!(cs), 1:steps)
    return nothing
end

# Throw an error with the reason if Julia refuses the saved code
function check_compiled_code(folder, id)
    logger = TestLogger(; min_level = Debug)
    usable = with_logger(() -> Base.isprecompiled(Base.PkgId("Steps_$id")), logger)
    usable && return nothing
    isempty(logger.logs) &&
        error("It was saved with another version of Julia or is not complete.")
    # Julia logs each file it looks at, the one it refuses last
    error("The model code, a package, or an option of Julia is not the same as when it \
           was $(saved_with(folder, id)) ($(last(logger.logs).message)).")
end
