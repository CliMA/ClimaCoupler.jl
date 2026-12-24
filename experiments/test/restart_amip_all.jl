# Run both AMIP restart tests in one process.
#
# Almost all of the time in each test is compilation, and both use `amip_test.yml`, so
# running them together compiles the shared code once and needs one GPU instead of two.
# Each test runs in its own module, and a failure in the first does not skip the second.

using SafeTestsets
using Test

@testset "AMIP restarts" begin
    @safetestset "State and cache" begin
        include("restart_amip.jl")
    end
    # Release the simulations of the first test before starting the second
    GC.gc()
    @safetestset "State only" begin
        include("restart_state_only.jl")
    end
end
