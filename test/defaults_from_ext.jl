# This file contains tests for functions that can be used without the ClimaCouplerClimaAtmosExt
# extension, but have different behavior when the extension is not loaded because the
# extension defines additonal defaults.

using Test
import ClimaCoupler
import ClimaCoupler: Input, Interfacer, Models, SimCoordinator

if isnothing(Base.get_extension(ClimaCoupler, :ClimaCouplerClimaAtmosExt))
    @testset "atmos_default_config_dict and set_albedos! with and without ClimaAtmos loaded" begin
        @test_logs (:warn, r"ClimaAtmos") @test Input.atmos_default_config_dict() == Dict()
        @test Interfacer.default_parameter_files(Val(:climaatmos)) == String[]
        @test isnothing(Models.ocean_albedo_model(Float32))
        @test isnothing(Models.ocean_albedo_model(Float64))
        # the error thrown for a PrescribedOceanSimulation should tell the user to load ClimaAtmos or define their own set_albedos!
        @test_logs (:error, r"ClimaAtmos") Interfacer.set_albedos!(
            Models.PrescribedOceanSimulation(nothing),
            nothing,
        )
        fallback_method =
            which(Interfacer.set_albedos!, (Models.PrescribedOceanSimulation, Nothing))
        # # this fallback should not tell the user to load ClimaAtmos, since it is not specific to PrescribedOceanSimulation
        @test_logs (:error, r"SurfaceStub") Interfacer.set_albedos!(
            Interfacer.SurfaceStub(nothing),
            nothing,
        )

        # # now load in ClimaAtmos and make sure the correct method is called instead of the fallback
        import ClimaAtmos
        atmos_default = Input.atmos_default_config_dict()
        @test atmos_default isa Dict && !isempty(atmos_default)
        @test Interfacer.default_parameter_files(Val(:climaatmos)) ==
              [ClimaAtmos.Parameters.DEFAULT_PARAMS_FILEPATH]
        coupled_pd = SimCoordinator.build_coupled_param_dict(
            Float64,
            Interfacer.default_parameter_files(Val(:climaatmos)),
        )
        @test coupled_pd["zd_rayleigh"] == 40000.0
        # test that the method being called when ClimaAtmos is loaded is different
        atmos_default_set_albedos! =
            which(Interfacer.set_albedos!, (Models.PrescribedOceanSimulation, Nothing))
        @test atmos_default_set_albedos! != fallback_method
        @test Models.ocean_albedo_model(Float32) ==
              ClimaAtmos.RegressionFunctionAlbedo{Float32}(; R_sub = Float32(0.007))
        @test Models.ocean_albedo_model(Float32, 0.005) ==
              ClimaAtmos.RegressionFunctionAlbedo{Float32}(; R_sub = Float32(0.005))
        @test Models.ocean_albedo_model(Float64, 0.005) ==
              ClimaAtmos.RegressionFunctionAlbedo{Float64}(; R_sub = 0.005)
        @test Models.ocean_albedo_model(Float64, 0) ==
              ClimaAtmos.RegressionFunctionAlbedo{Float64}(; R_sub = 0.0)
    end
else
    @info "ClimaCouplerClimaAtmosExt is loaded, skipping tests for fallbacks used when the extension is not loaded."
end
