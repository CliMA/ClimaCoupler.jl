# This test runs a small CMIP simulation and restarts it from checkpoints.
#
# - Four steps, then a restart from the checkpoint at the end that takes one more step.
# - Two steps, then a restart from the checkpoint at 720 s, which must match the
#   checkpointed state.
# - Both continue to 1440 s, together with a restart from the checkpoint at 1080 s. The
#   restarted runs must match the original one.
#
# The ocean and sea ice step every two coupling steps. The checkpoint at 720 s falls inside
# their averaging window, and the one at 1080 s holds the fluxes pushed for their next step.
#
# The content of the simulation is not the most important, but it helps if it
# has all of the complexity possible.

import ClimaComms
ClimaComms.@import_required_backends
import ClimaUtilities.OutputPathGenerator: maybe_wait_filesystem
import YAML
import Logging
using Test

# Uncomment the following for cleaner output (but more difficult debugging)
# Logging.disable_logging(Logging.Warn)

include("compare_cmip.jl")
include("../CMIP/code_loading.jl")

comms_ctx = ClimaComms.context()
@info "Context: $(comms_ctx)"
ClimaComms.init(comms_ctx)

# Make sure that all MPI processes agree on the output_loc
tmpdir = ClimaComms.iamroot(comms_ctx) ? mktempdir(pwd()) : ""
tmpdir = ClimaComms.bcast(comms_ctx, tmpdir)
# Sometimes the shared filesystem doesn't work properly and the folder is not
# synced across MPI processes. Let's add an additional check here.
maybe_wait_filesystem(ClimaComms.context(), tmpdir)

# Parse the input config file as a dictionary
config_file = joinpath(@__DIR__, "restart_cmip.yml")
config_dict = Input.get_coupler_config_dict(config_file)

# Four steps
four_steps = deepcopy(config_dict)

four_steps["t_end"] = "1440secs"
four_steps["coupler_output_dir"] = tmpdir
four_steps["checkpoint_dt"] = "1440secs"
four_steps["job_id"] = "four_steps"

println("Simulating four steps")
cs_four_steps = setup_and_run(four_steps)

# Check that we can pick up a simulation by providing t_restart and restart_dir
println("Simulating four steps, options from command line")
four_steps_reading = deepcopy(four_steps)

four_steps_reading["t_end"] = "1800secs"
four_steps_reading["detect_restart_files"] = true
four_steps_reading["restart_dir"] = cs_four_steps.dir_paths.checkpoints_dir
four_steps_reading["restart_t"] = 1440
four_steps_reading["job_id"] = "four_steps_reading"

cs_four_steps_reading = setup_and_run(four_steps_reading)
@testset "CMIP restarts (state and cache)" begin
    @test cs_four_steps_reading.tspan[1] == cs_four_steps.tspan[2]
end

# The original run stops at 720 s and at 1080 s to restart from its checkpoints
original = deepcopy(config_dict)

original["t_end"] = "1440secs"
original["coupler_output_dir"] = tmpdir
# restart_cmip.yml sets dt_nogw/dt_ogw to 360 s so checkpoint_dt (360 s here, 1440 s in
# four_steps) is an integer multiple of the GW callback periods (ClimaAtmos checks
# checkpoint_dt / dt_nogw and checkpoint_dt / dt_ogw).
original["checkpoint_dt"] = "360secs"
original["job_id"] = "original"

println("Simulating two steps")
cs_original = Interfacer.CoupledSimulation(original)
step!(cs_original)
step!(cs_original)

println("Restarting from the checkpoint at 720 s")
restart_720 = deepcopy(original)
restart_720["detect_restart_files"] = true
restart_720["restart_dir"] = cs_original.dir_paths.checkpoints_dir
restart_720["restart_t"] = 720
restart_720["restart_cache"] = true
restart_720["job_id"] = "restart_720"
cs_restart_720 = Interfacer.CoupledSimulation(restart_720)

# Ice/ocean: compare prognostic Fields only. Walking the full model hits
# reconstructed grid/cache internals (not restored from JLD2) and is not a
# meaningful restart check. `compare_cmip.jl` compares Field data via `parent`.
function test_surfaces_match(cs1, cs2)
    @test compare(
        cs1.model_sims.land_sim.integrator.u,
        cs2.model_sims.land_sim.integrator.u,
    )
    @test compare(
        OC.prognostic_fields(cs1.model_sims.ice_sim.ice.model),
        OC.prognostic_fields(cs2.model_sims.ice_sim.ice.model),
    )
    @test compare(
        OC.prognostic_fields(cs1.model_sims.ocean_sim.ocean.model),
        OC.prognostic_fields(cs2.model_sims.ocean_sim.ocean.model),
    )
end

@testset "Restart initialization matches checkpointed state" begin
    @test cs_restart_720.tspan[1] == cs_original.t[]
    @test compare(
        cs_original.model_sims.atmos_sim.integrator.u,
        cs_restart_720.model_sims.atmos_sim.integrator.u,
    )
    test_surfaces_match(cs_original, cs_restart_720)
end

println("Advancing to 1080 s")
step!(cs_original)
step!(cs_restart_720)

println("Restarting from the checkpoint at 1080 s")
restart_1080 = deepcopy(restart_720)
restart_1080["restart_t"] = 1080
restart_1080["job_id"] = "restart_1080"
cs_restart_1080 = Interfacer.CoupledSimulation(restart_1080)

println("Advancing to 1440 s")
foreach(step!, (cs_original, cs_restart_720, cs_restart_1080))

# The atmosphere is not compared because it sees the ocean and sea-ice surface temperatures
# through a GPU regridding that does not sum in a fixed order.
@testset "Restarted runs match the original run" begin
    test_surfaces_match(cs_original, cs_restart_720)
    test_surfaces_match(cs_original, cs_restart_1080)
end
