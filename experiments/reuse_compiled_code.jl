# Save the code that a run compiles, so that later launches load it instead of compiling it
# again. For users: "Reusing compiled code" in `docs/src/performance.md`.
#
# How it works: Julia compiles a function when it is first called, and forgets the result
# when it exits. Only for packages does it keep compiled code in a file. So we write a tiny
# package that sets up the simulation and takes a few coupling steps, and load it once in a
# second Julia process: Julia then saves everything that this compiles. A launch that loads
# the package gets the compiled code back without running the steps. Julia checks by itself
# that the file still fits. If the model code, a package, or an option of Julia changed, it
# refuses the file and the launch compiles as usual.
#
# Julia can't save more than 2 GiB in one file, and a GPU run comes close to that. So there
# are two packages, one for the setup and one for the coupling steps. The second loads the
# first and saves only what is new.
#
# Each name has one folder, `experiments/<AMIP or CMIP>/compiled_code/<name>_<device>`, with
# the packages and their compiled files. While they are written, it is called `..._new`.
#
# To remove this feature, delete this file, the lines that `git grep compiled_code` finds,
# and `PrecompileTools` in the `experiments/AMIP` and `experiments/CMIP` projects.

import ClimaComms
ClimaComms.@import_required_backends
import ClimaCoupler: Input, Utilities
import FileWatching.Pidfile: trymkpidlock
import Logging
import YAML

"""
    reuse_compiled_code(config_file)

If the option `reuse_compiled_code` is a name, load the compiled code saved under this name,
or save it first if there is none.

This never replaces saved code, because saving takes longer than compiling. It says which run
the code is from, or why it doesn't fit, and how to save it again with `save_compiled_code`.
"""
function reuse_compiled_code(config_file)
    settings = compiled_code_settings(config_file)
    isnothing(settings) && return nothing
    (; name, folder, package, package_file, supported) = settings
    # Nothing is left to load for a second run in the same process, such as the next member
    # of a calibration
    folder in LOAD_PATH && return nothing
    if !supported
        @warn "Compiled code can only be reused on one GPU or one CPU thread. This launch \
               compiles as usual."
        return nothing
    end

    call = "save_compiled_code($(repr(abspath(config_file))))"
    script = "include($(repr(@__FILE__))); $call"
    options = isempty(ARGS) ? `` : `-- $ARGS`
    command = `julia --project=$(dirname(Base.active_project())) -e $script $options`
    how_to_save = "To save it again, run\n\n  $(strip(string(command), '`'))\n\nin a shell, \
                   or call $call in an open Julia session."

    if !isfile(package_file)
        if isdir("$(folder)_new")
            @warn "The compiled code \"$name\" isn't complete. Another launch is still saving \
                   it, or saving it failed. This launch compiles as usual. $how_to_save"
            return nothing
        end
        try
            save_compiled_code(config_file)
        catch exception
            exception isa InterruptException && rethrow()
            @warn "The compiled code \"$name\" could not be saved. This launch compiles as \
                   usual. If the model caused the error, it comes up again. $how_to_save" exception
            return nothing
        end
    end

    push!(LOAD_PATH, folder) # where Julia finds the packages
    push!(DEPOT_PATH, folder) # and their compiled files
    reason = why_unusable(package)
    if isempty(reason)
        Base.require(Main, Symbol(package))
        @info "Using the compiled code \"$name\", $(saved_with(package_file)). This launch \
               only compiles what that run didn't need. $how_to_save"
    else
        @warn "The compiled code \"$name\", $(saved_with(package_file)), can't be used, \
               because $reason This launch compiles as usual. $how_to_save"
    end
    return nothing
end

"""
    save_compiled_code(config_file)

Save the code that a run with `config_file` compiles, under the name that the option
`reuse_compiled_code` has in this file or on the command line. Code that was saved under this
name before is replaced.

This starts a second Julia process for the first steps of the run, but not the run itself.
The code saved before stays until the new code is complete. So it is still there if saving
fails, and runs that use it are not disturbed.
"""
function save_compiled_code(config_file)
    settings = compiled_code_settings(config_file)
    isnothing(settings) && error("Set the option `reuse_compiled_code` to a name first.")
    (; name, id, folder, package, package_file, supported, steps) = settings
    supported || error("Compiled code can only be reused on one GPU or one CPU thread.")
    replaces =
        isfile(package_file) ? " It will replace the code $(saved_with(package_file))." : ""
    mkpath(dirname(folder))
    is_saved = trymkpidlock("$folder.lock"; stale_age = 10) do
        @info "Compiling the code \"$name\" in a second Julia process and saving it in \
               $folder. This takes up to three times as long as the start of an \
               ordinary run.$replaces"
        new_folder = "$(folder)_new"
        rm(new_folder; recursive = true, force = true)
        write_packages(new_folder, id, abspath(config_file), steps)
        # Julia writes compiled files to the first entry of `DEPOT_PATH`
        script = """
        push!(LOAD_PATH, $(repr(new_folder)))
        pushfirst!(DEPOT_PATH, $(repr(new_folder)))
        import $package
        exit(Base.isprecompiled(Base.PkgId($(repr(package)))) ? 0 : 1)
        """
        project = Base.active_project()
        command = `$(Base.julia_cmd()) --startup-file=no --project=$project -e $script`
        success(pipeline(command; stdout, stderr)) ||
            error("The second Julia process failed. Its error is printed above.")
        # A run that uses the old files still needs them. They are deleted when this process
        # exits, and the run keeps what it has open.
        ispath(folder) && mv(folder, mktempdir(dirname(folder)); force = true)
        mv(new_folder, folder)
        true
    end
    is_saved || error("Another process is saving the compiled code \"$name\" right now.")
    @info "Saved the code compiled in the setup and the first $steps coupling steps."
    return nothing
end

"""
    compiled_code_settings(config_file)

Return the `name` of the compiled code, the same with the device as an `id` for file names,
its `folder`, the `package` to load and its `package_file`, whether the device is `supported`,
and the number of `steps` to compile. Return `nothing` if the option is off.
"""
function compiled_code_settings(config_file)
    command_line = Input.parse_commandline(Input.argparse_settings())
    options = merge(command_line, YAML.load_file(config_file))
    name = string(options["reuse_compiled_code"])
    name in ("", "false", "nothing") && return nothing
    device = Utilities.get_device(options)
    supported =
        !(device isa ClimaComms.CPUMultiThreaded) &&
        ClimaComms.context(device) isa ClimaComms.SingletonCommsContext
    id = replace("$(name)_$(nameof(typeof(device)))", r"\W" => "_")
    folder = joinpath(dirname(Base.active_project()), "compiled_code", id)
    package = "CompiledCode_$(id)_steps"
    package_file = joinpath(folder, "$package.jl")
    steps = options["compiled_code_steps"]
    return (; name, id, folder, package, package_file, supported, steps)
end

saved_with(package_file) = chopprefix(readline(package_file), "# ")

"""
    write_packages(folder, id, config_file, steps)

Write the packages whose loading compiles the setup and the coupling steps for `config_file`.
`@compile_workload` marks the calls whose compiled code Julia saves.

They load what a run loads, because a package loaded later could replace some of the saved
code. The models step one after another, because Julia can hang when two tasks compile at
the same time.
"""
function write_packages(folder, id, config_file, steps)
    mkpath(folder)
    code_loading = joinpath(dirname(Base.active_project()), "code_loading.jl")
    parts = (("setup", "", 0), ("steps", "import CompiledCode_$(id)_setup", steps))
    for (part, import_previous, steps_in_part) in parts
        write(
            joinpath(folder, "CompiledCode_$(id)_$part.jl"),
            """
            # saved with $config_file on $(Libc.strftime("%Y-%m-%d %H:%M", time()))
            module CompiledCode_$(id)_$part
            $import_previous
            # The first depot is the folder of this package. Downloads belong in the usual one.
            push!(DEPOT_PATH, popfirst!(DEPOT_PATH))
            include($(repr(code_loading)))
            import PrecompileTools
            PrecompileTools.@compile_workload begin
                copy!(ARGS, $(repr(ARGS)))
                config_dict = Input.get_coupler_config_dict($(repr(config_file)))
                config_dict["coupler_output_dir"] = mktempdir()
                config_dict["step_concurrently"] = false
                config_dict["overlap_slow_surfaces"] = false
                cs = CoupledSimulation(config_dict)
                foreach(_ -> step!(cs), 1:$steps_in_part)
            end
            end
            """,
        )
    end
    return nothing
end

"""
    why_unusable(package)

Return why Julia refuses the code saved for `package`, or an empty string if it accepts it.
"""
function why_unusable(package)
    messages = IOBuffer()
    logger = Logging.SimpleLogger(messages, Logging.Debug)
    usable = Logging.with_logger(() -> Base.isprecompiled(Base.PkgId(package)), logger)
    usable && return ""
    # Julia logs each file it looks at, the one it refuses last
    details = last(split(String(take!(messages)), "Debug: "))
    isempty(details) &&
        return "it was saved with another version of Julia or is not complete."
    julia_reason = first(split(details, '\n'))
    return "the model code, a package, or an option of Julia changed ($julia_reason)."
end
