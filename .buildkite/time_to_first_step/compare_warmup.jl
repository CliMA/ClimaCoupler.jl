#=
Compare time to first step with and without the precompiled warmup images and
write a markdown table of the speedup in each phase.

```bash
julia .buildkite/time_to_first_step/compare_warmup.jl baseline.csv warmup.csv speedup.md
```

Unlike `compare.jl` this never errors: it reports a measurement rather than
guarding against a regression.
=#

function read_timings(path)
    map(readlines(path)[2:end]) do line
        fields = split(line, ',')
        String(fields[1]) => parse(Float64, fields[2])
    end
end

baseline_path, warmup_path, output_path = ARGS
baseline = Dict(read_timings(baseline_path))
warmup = read_timings(warmup_path)

"Format seconds as `m:ss` alongside the raw value, which is what a reader wants."
function pretty(seconds)
    minutes, secs = divrem(round(Int, seconds), 60)
    minutes == 0 ? "$(round(seconds, digits = 1)) s" : "$(minutes)m $(lpad(secs, 2, '0'))s"
end

open(output_path, "w") do io
    println(io, "### Launch to first step: warmup images vs. baseline\n")
    # Name the config from the environment rather than hardcoding it: the hardcoded
    # name outlived the config itself once already, which would mislabel the results
    # rather than fail.
    config = get(ENV, "TTFS_CONFIG_NAME", "cmip_progedmf_1m.yml")
    println(io, "Config: `$config`. Both arms on the same node and GPU,")
    println(
        io,
        "each with its own depot, differing only in whether the warmup images exist.\n",
    )
    println(io, "| Phase | Without warmup | With warmup | Speedup |")
    println(io, "|---|---|---|---|")
    for (phase, seconds) in warmup
        b = baseline[phase]
        speedup = seconds > 0 ? b / seconds : Inf
        println(
            io,
            "| $phase | $(pretty(b)) | $(pretty(seconds)) | $(round(speedup, digits = 1))x |",
        )
    end
    total_b, total_w = baseline["Total"], Dict(warmup)["Total"]
    println(
        io,
        "\n**$(pretty(total_b)) to $(pretty(total_w)) — ",
        "$(round(total_b / total_w, digits = 1))x faster, ",
        "$(pretty(total_b - total_w)) saved per launch.**",
    )
end

print(read(output_path, String))
