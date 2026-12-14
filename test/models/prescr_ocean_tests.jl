using Test
import Dates
import ClimaCore as CC
import Thermodynamics.Parameters as TDP
import ClimaParams as CP # required for TDP
import ClimaCoupler
import ClimaCoupler.Interfacer
import ClimaUtilities.TimeVaryingInputs: TimeVaryingInput, evaluate!
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import Thermodynamics as TD
import ClimaCoupler.Models
import ClimaAtmos # loads ClimaCouplerClimaAtmosExt, which defines `set_albedos!`

FT = Float32

@testset "PrescribedOceanSimulation name" begin
    sim = Models.PrescribedOceanSimulation((;))
    @test nameof(sim) == "PrescribedOceanSimulation"
end

@testset "PrescribedOceanSimulation constructor" begin
    coupled_param_dict = CP.create_toml_dict(FT)
    thermo_params = TDP.ThermodynamicsParameters(coupled_param_dict)

    space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = coupled_param_dict["planet_radius"], # in meters
        n_quad_points = 4,
        h_elem = 4,
    )
    start_date = Dates.DateTime(2000, 1, 1)
    tspan = (0.0, 1.0)
    area_fraction = CC.Fields.ones(space)
    comms_ctx = nothing

    # Construct simulation object
    sim = Models.PrescribedOceanSimulation(
        FT;
        boundary_space = space,
        start_date,
        tspan,
        coupled_param_dict,
        thermo_params,
        comms_ctx,
    )

    # Read in initial SST data
    sst_data = try
        joinpath(
            @clima_artifact("historical_sst_sic", comms_ctx),
            "MODEL.SST.HAD187001-198110.OI198111-202206.nc",
        )
    catch error
        @warn "Using lowres SST. If you want the higher resolution version, you have to obtain it from ClimaArtifacts"
        joinpath(
            @clima_artifact("historical_sst_sic_lowres", comms_ctx),
            "MODEL.SST.HAD187001-198110.OI198111-202206_lowres.nc",
        )
    end

    C_to_K = coupled_param_dict["temperature_water_freeze"]
    SST_timevaryinginput = TimeVaryingInput(
        sst_data,
        "SST",
        space;
        start_date,
        file_reader_kwargs = (; preprocess_func = (data) -> data + C_to_K,), ## convert Celsius to Kelvin
    )
    SST_expected = zeros(space)
    evaluate!(SST_expected, SST_timevaryinginput, tspan[1])

    @test sim isa Interfacer.AbstractSurfaceStub
    # Check that the cache is correctly initialized
    @test sim.cache.T_sfc == SST_expected
    @test sim.cache.z0m == FT(5.8e-5)
    @test sim.cache.z0b == FT(5.8e-5)
    @test sim.cache.α_direct == ones(space) .* FT(0.06)
    @test sim.cache.α_diffuse == ones(space) .* FT(0.06)
    @test sim.cache.area_fraction == area_fraction
    @test sim.cache.phase == TD.Liquid()
    @test sim.cache.thermo_params == thermo_params
    @test !isnothing(sim.cache.SST_timevaryinginput)

    # Test `Interfacer.get_field` function
    @test Interfacer.get_field(sim, Val(:area_fraction)) == sim.cache.area_fraction
    @test Interfacer.get_field(sim, Val(:roughness_buoyancy)) == sim.cache.z0b
    @test Interfacer.get_field(sim, Val(:roughness_momentum)) == sim.cache.z0m
    @test Interfacer.get_field(sim, Val(:surface_direct_albedo)) == sim.cache.α_direct
    @test Interfacer.get_field(sim, Val(:surface_diffuse_albedo)) == sim.cache.α_diffuse
    @test Interfacer.get_field(sim, Val(:surface_temperature)) == sim.cache.T_sfc

    # A run restarted at a day boundary updates the SST at the next one, as an
    # uninterrupted run does
    day = 86400.0
    restarted_sim = Models.PrescribedOceanSimulation(
        FT;
        boundary_space = space,
        start_date,
        tspan = (day, 3 * day),
        coupled_param_dict,
        thermo_params,
        comms_ctx,
    )
    @test !restarted_sim.cache.SST_schedule((; t = day + 120))
    @test restarted_sim.cache.SST_schedule((; t = 2 * day))

    # The albedo uses `ocean_subsurface_reflectance` from the parameter dict:
    # α = α_s + (1 - α_s) R_sub, where α_s is the albedo with R_sub = 0
    R_sub = FT(0.007)
    sim_R_sub = Models.PrescribedOceanSimulation(
        FT;
        boundary_space = space,
        start_date,
        tspan,
        coupled_param_dict = CP.create_toml_dict(
            FT;
            override_file = Dict(
                "ocean_subsurface_reflectance" =>
                    Dict("value" => R_sub, "type" => "float"),
            ),
        ),
        thermo_params,
        comms_ctx,
    )
    for s in (sim, sim_R_sub)
        s.cache.u_int .= FT(5)
        Interfacer.set_albedos!(s, 0.0)
    end
    α_s = Array(parent(sim.cache.α_direct))
    @test Array(parent(sim_R_sub.cache.α_direct)) ≈ @. α_s + (1 - α_s) * R_sub
end
