# Write the config of the nightly WeatherBench case: weatherbench_progedmf_<case>.yml with
# ci_overrides.yml on top (top-level keys of the overrides replace those of the base config).
#
# Usage: julia --project=experiments/AMIP experiments/weatherbench/ci_config.jl <0m|1m> <output.yml>

import YAML

case, out = ARGS
case in ("0m", "1m") || error("case must be 0m or 1m, got $case")
root = joinpath(@__DIR__, "..", "..")
base = YAML.load_file(
    joinpath(root, "config", "weather_configs", "weatherbench_progedmf_$case.yml"),
)
overrides = YAML.load_file(joinpath(@__DIR__, "ci_overrides.yml"))
mkpath(dirname(abspath(out)))
YAML.write_file(out, merge(base, overrides))
@info "Wrote $out"
