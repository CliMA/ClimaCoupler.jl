# Helpers `include`d by each warmup package (rather than a shared dependency, which would
# change the package graph described in README.md).

"""
    warmup_dir()

Return the path to `experiments/warmup`.
"""
warmup_dir() = @__DIR__

"""
    repo_dir()

Return the repository root.
"""
repo_dir() = normpath(joinpath(@__DIR__, "..", ".."))

"""
    config_path(name)

Return the path to the config `name` in `experiments/warmup/configs`.
"""
config_path(name) = joinpath(warmup_dir(), "configs", name)

"""
    build_sim(outdir)

Build the atmosphere simulation from `configs/atmos_warmup.yml`, writing output to `outdir`.
"""
function build_sim(outdir)
    cfg = YAML.load_file(config_path("atmos_warmup.yml"))
    cfg["output_dir"] = outdir
    # The atmosphere config carries no `toml`: a coupled run rejects one (#2242). Any
    # parameter file belongs in `cmip_warmup.yml` under `coupler_toml`, and is applied
    # here so the standalone runs cache the parameters the coupled run uses, from one
    # source rather than a second copy that could drift.
    #
    # Production currently supplies none -- `coupler_toml` was removed from the coupled
    # config and `toml/amip_progedmf_1m.toml` deleted on 2026-12-17 -- so `files` is
    # empty and no `toml` is set. The path is kept because production may add one back,
    # and because `depend_on_config` must still rebuild on a parameter edit if it does.
    coupled = YAML.load_file(config_path("cmip_warmup.yml"))
    files = get(coupled, "coupler_toml", String[])
    # Parameter files are given relative to the repository root.
    isempty(files) ||
        (cfg["toml"] = [isabspath(f) ? f : joinpath(repo_dir(), f) for f in files])
    return CA.get_simulation(CA.AtmosConfig(cfg; job_id = "atmos_warmup"))
end

"""
    warmup_config(outdir)

Load `configs/cmip_warmup.yml` as a coupler config dict, with relative paths resolved and
output written to `outdir`.
"""
function warmup_config(outdir)
    cfg = YAML.load_file(config_path("cmip_warmup.yml"))
    cfg["coupler_output_dir"] = outdir
    cfg["job_id"] = "warmup"
    for key in ("atmos_config_file",)
        v = get(cfg, key, nothing)
        v isa AbstractString && !isabspath(v) && (cfg[key] = joinpath(repo_dir(), v))
    end
    # `get_atmos_config_dict` merges the coupler config over the atmosphere config, so an
    # override set here wins without rewriting the atmosphere file. `h_elem` is a runtime
    # element count, not a type parameter, so a smaller one caches what production needs.
    h_elem = get(ENV, "WARMUP_H_ELEM", "")
    isempty(h_elem) || (cfg["h_elem"] = parse(Int, h_elem))
    tmp = joinpath(outdir, "cmip_warmup_resolved.yml")
    YAML.write_file(tmp, cfg)
    return Input.get_coupler_config_dict(tmp)
end

"""
    depend_on_config(names...)

`include_dependency` each named config in `configs/` and every parameter file it
references, so editing either rebuilds the image.

The parameter files matter because ClimaAtmos puts parameter values in types to cut
register pressure (ClimaAtmos #4879, #4947, released in 0.43.0). A value edited in a
`toml/*.toml` therefore changes the cached code, but the config path is unchanged, so
`check_config_drift.jl` still reports a match. Without this, that edit would leave every
image stale with no rebuild and no warning.
"""
function depend_on_config(names...)
    for name in names
        path = config_path(name)
        include_dependency(path)
        cfg = YAML.load_file(path)
        for key in ("toml", "coupler_toml")
            for file in get(cfg, key, String[])
                file isa AbstractString || continue
                include_dependency(isabspath(file) ? file : joinpath(repo_dir(), file))
            end
        end
    end
end

"""
    write_report(path, status; h_elem_override = "")

Write the workload `status`, any `h_elem_override` and the device to `path`. Never throws.
"""
function write_report(path, status; h_elem_override = "")
    try
        open(path, "w") do io
            println(io, "status = ", status)
            isempty(h_elem_override) || println(
                io,
                "h_elem override = ",
                h_elem_override,
                " (type-neutral; see README)",
            )
            println(io, "device = ", get(ENV, "CLIMACOMMS_DEVICE", "(unset)"))
        end
    catch
    end
end
