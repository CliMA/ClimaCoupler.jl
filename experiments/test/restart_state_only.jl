# This test runs a small AMIP simulation and restarts it from its state only.
#
# - The first time the simulation is run for two steps
# - The second time the simulation is restarted from the first one and run for one step
# - The third time the simulation is restarted from the first one, but not advanced
#
# Since the caches are not read from the restart file, the results will not be
# bit-wise identical to running the simulation without restarting. This test
# checks that the second simulation does not error, and that the third one recomputes
# the atmosphere's precomputed quantities from the restored state.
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

include("compare_amip.jl")
include("../AMIP/code_loading.jl")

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
config_file = joinpath(@__DIR__, "amip_test.yml")
config_dict = Input.get_coupler_config_dict(config_file)

# Four steps
two_steps = deepcopy(config_dict)

two_steps["dt"] = "180secs"
two_steps["dt_cpl"] = "180secs"
two_steps["t_end"] = "360secs"
two_steps["dt_rad"] = "180secs"
two_steps["checkpoint_dt"] = "360secs"
two_steps["coupler_output_dir"] = tmpdir
two_steps["job_id"] = "two_steps"
two_steps["save_cache"] = false

println("Simulating two steps")
cs_two_steps = setup_and_run(two_steps)

@testset "Cache files should not exist" begin
    checkpoints_dir = joinpath(tmpdir, two_steps["job_id"], "checkpoints")
    checkpoint_files = filter!(isfile, readdir(checkpoints_dir, join = true))
    are_not_cache_files = .!occursin.("cache", basename.(checkpoint_files))
    @test all(are_not_cache_files)
end

# Check that we can pick up a simulation by providing t_restart and restart_dir
println("Simulating two steps, options from command line")
two_steps_reading = deepcopy(two_steps)

two_steps_reading["t_end"] = "540secs"
two_steps_reading["detect_restart_files"] = true
two_steps_reading["restart_dir"] = cs_two_steps.dir_paths.checkpoints_dir
two_steps_reading["restart_t"] = 360
two_steps_reading["restart_cache"] = false
two_steps_reading["job_id"] = "two_steps_reading"
two_steps_reading["save_cache"] = false

cs_two_steps_reading = setup_and_run(two_steps_reading)
@testset "AMIP restarts (state only)" begin
    @test cs_two_steps_reading.tspan[1] == cs_two_steps.tspan[2]
end

println("Restarting from checkpoint, initialization only")
restart_init = deepcopy(two_steps_reading)
restart_init["t_end"] = "360secs" # equal to the restart t_start
restart_init["job_id"] = "restart_init"
cs_restart_init = Interfacer.CoupledSimulation(restart_init)
@testset "Atmosphere temperature matches the restored state" begin
    ᶜT(cs) = parent(cs.model_sims.atmos_sim.integrator.p.precomputed.ᶜT)
    @test ᶜT(cs_restart_init) == ᶜT(cs_two_steps)
end
