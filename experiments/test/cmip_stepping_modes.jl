# Run the integrated-land CMIP configuration with concurrent stepping, then with
# overlapped stepping, in one process.
#
# The two configurations differ only in `overlap_slow_surfaces`, and almost all of the
# time in each run is compilation, so running them together compiles the shared code once
# and needs one GPU instead of two. The second run starts even if the first one fails.

using Test

include("../CMIP/code_loading.jl")

const CONFIG_DIR = joinpath(pkgdir(ClimaCoupler), "config", "ci_configs")

# In a function, so that the simulation can be freed when it returns
function run_config(config_name)
    config_file = joinpath(CONFIG_DIR, "$config_name.yml")
    config_dict = Input.get_coupler_config_dict(config_file)
    config_dict["job_id"] = "gpu_$config_name"
    # Read this first, since setting up the simulation can modify `config_dict`
    conservation_softfail = config_dict["conservation_softfail"]

    cs = CoupledSimulation(config_dict)
    run!(cs)
    postprocess(cs; conservation_softfail)
    return true
end

@testset "CMIP stepping modes" begin
    @testset "$config_name" for config_name in (
        "cmip_oceananigans_climaseaice",
        "cmip_oceananigans_climaseaice_overlap",
    )
        println("--- $config_name")
        @test run_config(config_name)
        # Release the simulation's GPU memory before the next one is built
        GC.gc()
    end
end
