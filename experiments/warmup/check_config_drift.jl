# Check that the warmup configs still match the production configs.
#
#     julia --project=experiments/warmup experiments/warmup/check_config_drift.jl
#
# Model selections are type parameters, so a drifted config yields images production
# cannot use. Exits non-zero on any difference not in `ATMOS_EXPECTED` or `CMIP_EXPECTED`.

using YAML

const REPO = normpath(joinpath(@__DIR__, "..", ".."))

# Deviations we intend. Each key maps to the reason it differs; anything else is drift.
const ATMOS_EXPECTED = Dict(
    # `initial_condition` used to be listed here as `DecayingProfile`, on the grounds that
    # `WeatherModel` needs a cluster-only ERA5 artifact. The warmup now builds on the
    # cluster, where that artifact is present, and the deviation was costing roughly half
    # the residual compile left in `get_simulation`: `DecayingProfile` never reaches the
    # ERA5 read and regrid, so no image cached it.
    # `t_end` was listed here as "the workload runs briefly". It is not a free runtime
    # value: ClimaAtmos picks its default diagnostics from the simulation duration
    # (`frequency_averages` in `src/diagnostics/default_diagnostics.jl`), bucketed at
    # 1 hour, 1 day, 30 days and 90 days. Those accumulators are part of the diagnostics
    # handler's type and so of the `CoupledSimulation` type, so a `t_end` in a different
    # bucket than production yields images a real launch cannot use -- measured at 415 s,
    # essentially all the residual compile. Both configs now carry production's `t_end`
    # and shorten the run by other means, so any difference here is real drift.
    # The coupler applies these itself in `get_atmos_config_dict`, so a standalone
    # atmosphere workload has to replicate them or it caches the wrong types.
    # Production's atmosphere config was changed on 2026-12-17: `dt` went to 360secs and
    # `dt_cloud_fraction` was dropped. Neither reaches a coupled run -- the coupled config
    # supplies both and is merged over the atmosphere config, and `parse_component_dts!`
    # deletes `dt` outright in favour of `dt_atmos`. So the warmup atmosphere tracks the
    # coupled config here, and `coupler_override_drift` cross-checks it against that.
    "dt" => "coupler override",
    "dt_cloud_fraction" => "coupler override",
    "surface_setup" => "coupler override",
    "toml" => "coupler override",
    "albedo_model" => "coupler override",
    "log_progress" => "coupler override",
    "output_dir_style" => "coupler override",
    "FLOAT_TYPE" => "coupler override",
    "topography" => "coupler override",
    "topo_smoothing" => "coupler override",
)

const CMIP_EXPECTED = Dict(
    "atmos_config_file" => "points at the warmup atmosphere config",
    # Shortened so every schedule fires at least once during the short run; `time_to_period`
    # maps all of these to `Dates.Millisecond`, so the schedule type is preserved.
    "checkpoint_dt" => "shortened so the schedule fires",
    "dt_cloud_fraction" => "shortened so the schedule fires",
    "coupler_diagnostics_period" => "shortened so the schedule fires",
    "dt_rad" => "shortened so the schedule fires",
    "land_diagnostics_period" => "shortened so the schedule fires",
    "ocean_diagnostic_interval" => "shortened so the schedule fires",
    "seaice_diagnostic_interval" => "shortened so the schedule fires",
    "extra_atmos_diagnostics" => "periods shortened so the schedule fires",
)

"""
    drift(production, warmup, expected)

Return sorted `(key, reason)` pairs where the config dicts differ, skipping `expected` keys.
"""
function drift(production, warmup, expected)
    issues = Tuple{String, String}[]
    for key in union(keys(production), keys(warmup))
        haskey(expected, key) && continue
        inprod, inwarm = haskey(production, key), haskey(warmup, key)
        if inprod && !inwarm
            push!(
                issues,
                (
                    key,
                    "missing from the warmup config (production has $(repr(production[key])))",
                ),
            )
        elseif inwarm && !inprod
            push!(issues, (key, "only in the warmup config ($(repr(warmup[key])))"))
        elseif production[key] != warmup[key]
            push!(
                issues,
                (key, "production $(repr(production[key])), warmup $(repr(warmup[key]))"),
            )
        end
    end
    sort!(issues, by = first)
end

const PAIRS = [
    (
        "atmosphere",
        joinpath(REPO, "config", "atmos_configs", "climaatmos_progedmf_1m.yml"),
        joinpath(REPO, "experiments", "warmup", "configs", "atmos_warmup.yml"),
        ATMOS_EXPECTED,
    ),
    (
        "coupled",
        joinpath(REPO, "config", "longrun_configs", "cmip_progedmf_1m.yml"),
        joinpath(REPO, "experiments", "warmup", "configs", "cmip_warmup.yml"),
        CMIP_EXPECTED,
    ),
]

"""
    coupler_override_drift(atmos, coupled)

Return `(key, why)` pairs where a value the atmosphere config replicates from the coupler
disagrees with the coupled config. `drift` skips these keys, since they must differ from
the production atmosphere config.
"""
function coupler_override_drift(atmos, coupled)
    issues = Tuple{String, String}[]
    for (key, reason) in ATMOS_EXPECTED
        reason == "coupler override" || continue
        haskey(coupled, key) || continue   # not every override is a coupled-config key
        haskey(atmos, key) || begin
            push!(
                issues,
                (
                    key,
                    "coupled config sets $(repr(coupled[key])), atmosphere config omits it",
                ),
            )
            continue
        end
        atmos[key] == coupled[key] || push!(
            issues,
            (key, "atmosphere $(repr(atmos[key])), coupled $(repr(coupled[key]))"),
        )
    end
    sort!(issues, by = first)
end

total = sum(PAIRS) do (label, prodpath, warmpath, expected)
    issues = drift(YAML.load_file(prodpath), YAML.load_file(warmpath), expected)
    println(
        label,
        ": ",
        isempty(issues) ? "matches production" : "$(length(issues)) drifted",
    )
    for (key, why) in issues
        println("  ", rpad(key, 32), why)
    end
    length(issues)
end

# The cross-check above runs on the warmup configs themselves, not against production.
let atmos = YAML.load_file(PAIRS[1][3]), coupled = YAML.load_file(PAIRS[2][3])
    issues = coupler_override_drift(atmos, coupled)
    println(
        "coupler overrides: ",
        isempty(issues) ? "atmosphere config agrees with the coupled config" :
        "$(length(issues)) disagree",
    )
    for (key, why) in issues
        println("  ", rpad(key, 32), why)
    end
    global total += length(issues)
end

println()
if total == 0
    println("Warmup configs match production apart from the recorded deviations.")
else
    println(
        "$total drifted setting(s). Either update the warmup config to match production,",
    )
    println(
        "or, if the difference is intentional, record it in this script with its reason.",
    )
    println(
        "Settings that are type parameters (gravity-wave model, microphysics, turbconv,",
    )
    println("radiation mode) silently invalidate the whole cache when they drift.")
    exit(1)
end
