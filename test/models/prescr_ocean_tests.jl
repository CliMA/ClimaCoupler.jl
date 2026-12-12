using Test
import Dates
import ClimaComms
import ClimaCore as CC
import Thermodynamics.Parameters as TDP
import ClimaParams as CP # required for TDP
import ClimaCoupler
import ClimaCoupler.Checkpointer
import ClimaCoupler.Interfacer
import ClimaCoupler.SimCoordinator
import ClimaUtilities.TimeManager: ITime
import ClimaUtilities.TimeVaryingInputs: TimeVaryingInput, evaluate!
import ClimaUtilities.ClimaArtifacts: @clima_artifact
import Thermodynamics as TD
import Insolation
import LinearAlgebra
import StaticArrays
import ClimaAtmos
import ClimaCoupler.Models

# Function barrier for zero-allocation CPU checks on Interfacer.set_albedos!.
@noinline function _alloc_set_albedos(sim, t)
    Interfacer.set_albedos!(sim, t)
    return @allocated Interfacer.set_albedos!(sim, t)
end

@testset "PrescribedOceanSimulation name" begin
    sim = Models.PrescribedOceanSimulation((;))
    @test nameof(sim) == "PrescribedOceanSimulation"
end

@testset "PrescribedOceanSimulation constructor ($FT)" for FT in (Float32, Float64)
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
    @test sim.cache.insolation_params ==
          Insolation.Parameters.InsolationParameters(coupled_param_dict)
    @test sim.cache.albedo_model ==
          ClimaAtmos.RegressionFunctionAlbedo{FT}(; R_sub = FT(0.007))
    @test !isnothing(sim.cache.SST_timevaryinginput)

    # Cached immutable parameters/models are excluded from cache checkpoints.
    ignored = Checkpointer.get_cache_ignore(sim)
    @test :insolation_params in ignored && :albedo_model in ignored
    cache_vec = Checkpointer.get_model_cache_to_checkpoint(sim)
    @test length(cache_vec) == 9
    @test !any(x -> x isa Dates.DateTime || x isa StaticArrays.SVector, cache_vec)

    # Custom solar constant, coupler_toml override, and explicit kwarg
    # precedence: explicit kwarg > override_dict > FT(0.007).
    custom_param_dict = CP.create_toml_dict(FT)
    custom_param_dict.data["total_solar_irradiance"]["value"] = FT(1365.0)
    sim_custom = Models.PrescribedOceanSimulation(
        FT;
        boundary_space = space,
        start_date,
        tspan,
        coupled_param_dict = custom_param_dict,
        thermo_params,
        comms_ctx,
        ocean_subsurface_reflectance = FT(0.005),
    )
    @test sim_custom.cache.insolation_params.tot_solar_irrad == FT(1365.0)
    @test sim_custom.cache.albedo_model.R_sub == FT(0.005)

    # Round-trip restore_cache! across sims with differing ignored parameters.
    sim_custom.cache.α_direct .= FT(0.25)
    Checkpointer.restore_cache!(sim_custom, cache_vec, ClimaComms.context(space))
    @test sim_custom.cache.α_direct == sim.cache.α_direct
    @test sim_custom.cache.insolation_params.tot_solar_irrad == FT(1365.0)
    @test sim_custom.cache.albedo_model.R_sub == FT(0.005)

    mktempdir() do tmpdir
        ovr_file = joinpath(tmpdir, "rsub_ovr.toml")
        write(ovr_file, "[ocean_subsurface_reflectance]\nvalue = 0.012\ntype = \"float\"\n")
        ovr_dict = SimCoordinator.build_coupled_param_dict(
            FT,
            Interfacer.default_parameter_files(Val(:climaatmos)),
            [ovr_file],
        )
        sim_ovr = Models.PrescribedOceanSimulation(
            FT;
            boundary_space = space,
            start_date,
            tspan,
            coupled_param_dict = ovr_dict,
            thermo_params,
            comms_ctx,
        )
        @test sim_ovr.cache.albedo_model.R_sub == FT(0.012)
        sim_kw = Models.PrescribedOceanSimulation(
            FT;
            boundary_space = space,
            start_date,
            tspan,
            coupled_param_dict = ovr_dict,
            thermo_params,
            comms_ctx,
            ocean_subsurface_reflectance = 0.003,
        )
        @test sim_kw.cache.albedo_model.R_sub == FT(0.003)

        ovr_zero_file = joinpath(tmpdir, "rsub_zero.toml")
        write(
            ovr_zero_file,
            "[ocean_subsurface_reflectance]\nvalue = 0.0\ntype = \"float\"\n",
        )
        ovr_zero_dict = SimCoordinator.build_coupled_param_dict(
            FT,
            Interfacer.default_parameter_files(Val(:climaatmos)),
            [ovr_zero_file],
        )
        sim_ovr_zero = Models.PrescribedOceanSimulation(
            FT;
            boundary_space = space,
            start_date,
            tspan,
            coupled_param_dict = ovr_zero_dict,
            thermo_params,
            comms_ctx,
        )
        @test sim_ovr_zero.cache.albedo_model.R_sub == zero(FT)
    end

    for bad_rsub in (-0.01, 1.01, NaN, Inf, -Inf, true)
        @test_throws ArgumentError Models.PrescribedOceanSimulation(
            FT;
            boundary_space = space,
            start_date,
            tspan,
            coupled_param_dict,
            thermo_params,
            comms_ctx,
            ocean_subsurface_reflectance = bad_rsub,
        )
    end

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

    # Test set_albedos! guard, wind dependence, R_sub relation, and ITime.
    sim_nomodel = Models.PrescribedOceanSimulation((; sim.cache..., albedo_model = nothing))
    @test_throws ErrorException Interfacer.set_albedos!(sim_nomodel, 0.0)

    sim_zero = Models.PrescribedOceanSimulation(
        FT;
        boundary_space = space,
        start_date,
        tspan,
        coupled_param_dict,
        thermo_params,
        comms_ctx,
        ocean_subsurface_reflectance = FT(0),
    )
    Interfacer.set_albedos!(sim, 0.0)
    α_dir_calm = copy(Array(parent(sim.cache.α_direct)))

    coords = CC.Fields.coordinate_field(space)
    lg = CC.Fields.local_geometry_field(space)
    u_amp, v_amp = FT(12), FT(6)
    uv_cov = @. CC.Geometry.Covariant12Vector(
        CC.Geometry.UVVector(u_amp * cosd(coords.lat), v_amp * sind(coords.long)),
        lg,
    )
    sim.cache.u_int .= uv_cov.components.data.:1
    sim.cache.v_int .= uv_cov.components.data.:2
    sim_zero.cache.u_int .= sim.cache.u_int
    sim_zero.cache.v_int .= sim.cache.v_int

    Interfacer.set_albedos!(sim, 0.0)
    Interfacer.set_albedos!(sim_zero, 0.0)
    α_dir = copy(Array(parent(sim.cache.α_direct)))
    α_dif = copy(Array(parent(sim.cache.α_diffuse)))
    α_dir0 = Array(parent(sim_zero.cache.α_direct))
    α_dif0 = Array(parent(sim_zero.cache.α_diffuse))
    @test α_dir != α_dir_calm
    @test all(x -> zero(FT) <= x <= one(FT), α_dir)
    @test all(x -> zero(FT) <= x <= one(FT), α_dif)
    @test α_dir ≈ α_dir0 .+ (one(FT) .- α_dir0) .* FT(0.007)
    @test α_dif ≈ α_dif0 .+ (one(FT) .- α_dif0) .* FT(0.007)

    # Verify against reference ClimaAtmos albedo functions on host.
    lats = Array(parent(coords.lat))
    lons = Array(parent(coords.long))
    w_h = Array(
        parent(
            @. LinearAlgebra.norm(
                CC.Geometry.Covariant12Vector(sim.cache.u_int, sim.cache.v_int),
            )
        ),
    )
    α_dir_fn = ClimaAtmos.surface_albedo_direct(sim.cache.albedo_model)
    α_dif_fn = ClimaAtmos.surface_albedo_diffuse(sim.cache.albedo_model)
    ref_dir = similar(α_dir)
    ref_dif = similar(α_dif)
    for idx in eachindex(lats)
        μ = max(
            Insolation.insolation(
                start_date,
                lats[idx],
                lons[idx],
                sim.cache.insolation_params,
            ).μ,
            eps(FT),
        )
        ref_dir[idx] = α_dir_fn(zero(FT), μ, w_h[idx])
        ref_dif[idx] = α_dif_fn(zero(FT), μ, w_h[idx])
    end
    if ClimaComms.device(space) isa ClimaComms.CUDADevice
        @test isapprox(α_dir, ref_dir; rtol = 64 * eps(FT))
        @test isapprox(α_dif, ref_dif; rtol = 64 * eps(FT))
    else
        @test α_dir == ref_dir
        @test α_dif == ref_dif
    end

    # Non-zero ITime matches Float64 elapsed seconds and differs from t = 0.0.
    Interfacer.set_albedos!(sim, 43200.0)
    α_dir_12h_f64 = copy(Array(parent(sim.cache.α_direct)))
    α_dif_12h_f64 = copy(Array(parent(sim.cache.α_diffuse)))
    Interfacer.set_albedos!(sim, ITime(43200, Dates.Second(1), start_date))
    @test Array(parent(sim.cache.α_direct)) == α_dir_12h_f64
    @test Array(parent(sim.cache.α_diffuse)) == α_dif_12h_f64
    @test α_dir_12h_f64 != α_dir

    if ClimaComms.device(space) isa ClimaComms.CPUSingleThreaded &&
       Base.JLOptions().check_bounds != 1 &&
       Base.JLOptions().code_coverage == 0
        @test _alloc_set_albedos(sim, 0.0) == 0
        @test _alloc_set_albedos(sim, ITime(43200, Dates.Second(1), start_date)) == 0
    end
end
