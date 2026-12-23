"""
    AtmosWarmupExplicit

Precompilation workload caching the explicit tendencies, `ClimaAtmos.remaining_tendency!`.
"""
module AtmosWarmupExplicit

import ClimaAtmos as CA
import ClimaComms
ClimaComms.@import_required_backends
import ClimaTimeSteppers
import YAML
# Layered: reuse the code cached by the warmup packages beneath this one.
import AtmosWarmupSetup
using PrecompileTools

include(joinpath(@__DIR__, "..", "..", "warmup_utils.jl"))

# Rebuild the image when a config it reads changes, not only when the source does.
# `cmip_warmup.yml` is listed because `build_sim` reads it for a `coupler_toml` parameter
# file; production supplies none today, but if one returns a parameter edit must rebuild
# this image rather than leave it silently stale.
depend_on_config("atmos_warmup.yml", "cmip_warmup.yml")

@setup_workload begin
    outdir = mktempdir(; cleanup = true)
    @compile_workload begin
        status = "not attempted"
        try
            sim = build_sim(outdir)
            integ = sim.integrator
            Yₜ = similar(integ.u)
            CA.remaining_tendency!(Yₜ, Yₜ, integ.u, integ.p, integ.t)
            status = "ok"
        catch err
            status = "FAILED: " * first(sprint(showerror, err), 300)
        end
        write_report(joinpath(@__DIR__, "..", "workload_report.txt"), status)
    end
end

end # module
