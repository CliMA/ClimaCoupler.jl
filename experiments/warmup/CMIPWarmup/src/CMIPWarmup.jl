"""
    CMIPWarmup

Precompilation workload caching a coupled `ClimaCoupler.run!`: field exchange, fluxes and
the exchange grid. Loading it loads every other warmup image.
"""
module CMIPWarmup

import ClimaCoupler
import ClimaCoupler: Interfacer, Input, Utilities
import ClimaUtilities.TimeManager: ITime
import Oceananigans, ClimaSeaIce, KernelAbstractions, ConservativeRegridding, Adapt
import ClimaLand, ClimaAtmos
import ClimaComms
ClimaComms.@import_required_backends
import YAML
using CouplerWarmupCommon
# Layered: reuse the code cached by the warmup packages beneath this one.
import AtmosWarmupSetup
import AtmosWarmupExplicit
import AtmosWarmupStep
import OceanWarmup
import LandWarmup
import SeaIceWarmup
using PrecompileTools

include(joinpath(@__DIR__, "..", "..", "warmup_utils.jl"))

# Coupling steps the workload takes. `cmip_warmup.yml` carries production's `t_end` so the
# atmosphere builds production's default diagnostics (see the comment there); this is what
# actually bounds the run. 18 steps at `dt_cpl = 120secs` is 36 min of simulated time,
# which still covers the longest schedule the workload needs to fire -- the 30-minute land
# diagnostics period -- so coverage is unchanged from the old `t_end: 2160secs`.
const WORKLOAD_STEPS = 18

# Rebuild the image when a config it reads changes, not only when the source does.
depend_on_config("cmip_warmup.yml", "atmos_warmup.yml")

@setup_workload begin
    @compile_workload begin
        status = "not attempted"
        try
            outdir = mktempdir(; cleanup = true)
            config_dict = warmup_config(outdir)
            cs = ClimaCoupler.CoupledSimulation(config_dict)
            # Construct with production's `t_end`, then shorten. The duration selects the
            # atmosphere's default diagnostics and so belongs to the `CoupledSimulation`
            # type, but the value itself is not a type parameter -- `tspan` is a
            # `Vector{ITime}` -- so shortening it here keeps production's type and still
            # runs briefly. Verified: with this `t_end` the warmup's type is byte-identical
            # to production's; with the old one it differed and cost 415 s on launch.
            cs.tspan[end] = cs.tspan[begin] + WORKLOAD_STEPS * cs.Δt_cpl
            # `run!`, not `step!`, to also cache teardown and output closing. It reads the
            # shortened `tspan`, its own `precompile` default included.
            ClimaCoupler.run!(cs)
            status = "ok"
        catch err
            status = "FAILED: " * first(sprint(showerror, err), 300)
        end
        write_report(
            joinpath(@__DIR__, "..", "workload_report.txt"),
            status;
            h_elem_override = get(ENV, "WARMUP_H_ELEM", ""),
        )
    end
end

end # module
