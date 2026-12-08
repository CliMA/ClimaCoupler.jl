using Test
import ClimaCore as CC
import ClimaAtmos as CA
import ClimaCoupler
import ClimaCoupler: FieldExchanger, FluxCalculator, Interfacer
import Dates
import Thermodynamics.Parameters as TDP
import ClimaParams as CP # to load TDP extension
import ClimaComms
ClimaComms.@import_required_backends

exp_dir = joinpath(pkgdir(ClimaCoupler), "experiments")

import ClimaAtmos
# Needed to construct ClimaAtmosSimulation
ClimaAtmosExt = Base.get_extension(ClimaCoupler, :ClimaCouplerClimaAtmosExt)

# To load ClimaCouplerClimaLandExt
import ClimaLand as CL
import NCDatasets

FT = Float32

@testset "ClimaLandSimulation constructor" begin
    coupled_param_dict = CP.create_toml_dict(FT)

    dt = Float64(450)
    tspan = (Float64(0), 3.0dt)
    start_date = Dates.DateTime(2008)
    output_dir = pwd()
    boundary_space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = coupled_param_dict["planet_radius"], # in meters
        n_quad_points = 4,
        h_elem = 4,
    )
    area_fraction = CC.Fields.ones(boundary_space)
    atmos_h = CC.Fields.zeros(boundary_space) .+ 2
    coord = CC.Fields.coordinate_field(boundary_space)
    initial_T = CC.Fields.zeros(boundary_space) .+ 276.85 .+ 40 .* cosd.(coord.lat) .^ 4
    # Construct simulation object
    land_sim = Interfacer.LandSimulation(
        FT,
        Val(:integrated);
        dt,
        tspan,
        start_date,
        output_dir,
        area_fraction,
        surface_space = boundary_space,
        atmos_h,
        initial_T,
    )

    # Try taking a timestep
    Interfacer.step!(land_sim, dt)

    # Check that the simulation object is correctly initialized
    @test nameof(land_sim) == "ClimaLandSimulation"
    @test land_sim.area_fraction == area_fraction

    # Check that the state is correctly initialized
    state_names = propertynames(land_sim.integrator.u)
    @test :canopy in state_names
    @test :soil in state_names
    @test :snow in state_names
    @test :soilco2 in state_names

    # Check that the cache is correctly initialized
    cache_names = propertynames(land_sim.integrator.p)
    @test :canopy in cache_names
    @test :soil in cache_names
    @test :snow in cache_names
    @test :soilco2 in cache_names
    @test :drivers in cache_names

    # Check that the drivers are correctly initialized
    driver_names = propertynames(land_sim.integrator.p.drivers)
    @test driver_names ==
          (:P_liq, :P_snow, :c_co2, :T, :P, :q, :u, :SW_d, :LW_d, :cosθs, :frac_diff)
    atmos = land_sim.model.soil.boundary_conditions.top.atmos
    @test atmos == land_sim.model.canopy.boundary_conditions.atmos
    @test atmos == land_sim.model.snow.boundary_conditions.atmos
    # Remap atmos_h to the same space as atmos.h for type comparison
    atmos_h_remapped = Interfacer.remap(axes(atmos.h), atmos_h)
    @test atmos.h == atmos_h_remapped
    #@test typeof(atmos.h) == typeof(atmos_h_remapped)
    @test atmos.gustiness == FT(1)
    # Newer ClimaLand versions also store the height `reference` convention
    @test issubset((:h, :gustiness), propertynames(atmos))
end

@testset "ClimaLandSimulation flux calculations" begin
    coupled_param_dict = CP.create_toml_dict(FT)
    thermo_params = TDP.ThermodynamicsParameters(coupled_param_dict)

    dt = Float64(120)
    tspan = (Float64(0), 3.0dt)
    start_date = Dates.DateTime(2008)
    output_dir = pwd()

    # Construct atmos and land simulation objects
    atmos_config_file =
        joinpath(exp_dir, "test", "component_model_tests", "climaatmos_coarse_short.yml")
    atmos_config = CA.AtmosConfig(atmos_config_file; job_id = "atmos_land_flux_test")
    atmos_sim = ClimaAtmosExt.ClimaAtmosSimulation(atmos_config)

    boundary_space = CC.Spaces.horizontal_space(atmos_sim.domain.face_space)
    area_fraction = CC.Fields.ones(boundary_space)
    atmos_h = CC.Fields.zeros(boundary_space) .+ 2
    initial_T = Interfacer.get_field(boundary_space, atmos_sim, Val(:air_temperature))
    land_sim = Interfacer.LandSimulation(
        FT,
        Val(:integrated);
        dt,
        tspan,
        start_date,
        output_dir,
        area_fraction,
        surface_space = boundary_space,
        atmos_h,
        initial_T,
    )
    model_sims = (; land_sim = land_sim, atmos_sim = atmos_sim)

    # Initialize the coupler fields so we can perform exchange
    coupler_field_names = Interfacer.default_coupler_fields()
    map(sim -> Interfacer.add_coupler_fields!(coupler_field_names, sim), values(model_sims))
    coupler_fields = Interfacer.init_coupler_fields(FT, coupler_field_names, boundary_space)

    cs = Interfacer.CoupledSimulation{FT}(
        nothing, # start_date
        coupler_fields,
        nothing, # conservation_checks
        tspan,
        dt,
        Ref(tspan[1]),
        Ref(0), # step
        Ref(-1), # prev_checkpoint_t
        model_sims,
        (;), # callbacks
        (;), # dir_paths
        thermo_params, # thermo_params
        nothing, # diags_handler
        true, # save_cache
        Interfacer.SteppingSchedule(false, false), # schedule
        (;), # flux_accumulators
    )

    # Step the atmosphere once to get non-zero wind and humidity so the fluxes are non-zero
    Interfacer.step!(atmos_sim, dt)

    # Exchange the initial conditions between atmosphere and land
    # This also tests the `get_field`, `update_field!` and `update_model_sims!` methods for `ClimaLandSimulation`
    FieldExchanger.import_static_fields!(coupler_fields, model_sims)
    FieldExchanger.exchange!(cs)

    # Initialize land cache after drivers are exchanged. This sets
    # `p.snow.T_sfc` (used as the SurfaceFluxes ≥1.2 initial guess for the snow
    # skin-temperature Newton update) and updates aux / boundary-flux cache
    # variables.
    Interfacer.set_cache!(land_sim, coupler_fields)

    # Compute the turbulent fluxes for each sub-component as the land model does,
    # with the atmospheric height set by `set_cache!`; the soil and snow fluxes
    # come from their skin temperature solves, not from `CL.turbulent_fluxes!`
    update_boundary_fluxes! = CL.make_update_boundary_fluxes(land_sim.model)
    update_boundary_fluxes!(
        land_sim.integrator.p,
        land_sim.integrator.u,
        land_sim.integrator.t,
    )

    # Combine the surface fluxes from each sub-component and update the coupler fields
    FluxCalculator.compute_surface_fluxes!(
        coupler_fields,
        land_sim,
        atmos_sim,
        thermo_params,
    )

    # Check that the fluxes have been changed
    zero_field = CC.Fields.zeros(boundary_space)
    @test coupler_fields.F_turb_ρτxz != zero_field
    @test coupler_fields.F_turb_ρτyz != zero_field
    @test coupler_fields.F_lh != zero_field
    @test coupler_fields.F_sh != zero_field
    @test coupler_fields.F_turb_moisture != zero_field

    # Check that the fluxes don't contain any NaNs
    @test !any(isnan, coupler_fields.F_turb_ρτxz)
    @test !any(isnan, coupler_fields.F_turb_ρτyz)
    @test !any(isnan, coupler_fields.F_lh)
    @test !any(isnan, coupler_fields.F_sh)
    @test !any(isnan, coupler_fields.F_turb_moisture)

    # Check that drivers in cache got updated
    for driver in propertynames(land_sim.integrator.p.drivers)
        # Snow and liquid precipitation are zero with this setup
        if !(driver in [:P_liq, :P_snow])
            @test getproperty(land_sim.integrator.p.drivers, driver) != zero_field
        end
    end
end

@testset "_merge_land_toml_dict keeps ClimaLand defaults for FT=$FT" for FT in
                                                                         (Float32, Float64)
    LandExt = Base.get_extension(ClimaCoupler, :ClimaCouplerClimaLandExt)
    land_defaults = CL.Parameters.create_toml_dict(FT)
    value(dict, key) = dict.data[key]["value"]
    write_toml(path, entries) = open(path, "w") do io
        for (k, v) in entries
            println(io, "[$k]\nvalue = $v\ntype = \"float\"\n")
        end
    end

    # Parameters that ClimaParams and ClimaLand define with different defaults
    cpl_defaults = CP.create_toml_dict(FT)
    shared = [
        k for k in keys(land_defaults.data) if haskey(cpl_defaults.data, k) &&
            !isequal(value(land_defaults, k), value(cpl_defaults, k))
    ]
    @test !isempty(shared)
    @test "canopy_emissivity" in shared && "soil_scalar_roughness_length" in shared

    # Without coupler overrides, every ClimaLand default survives
    merged = LandExt._merge_land_toml_dict(FT, cpl_defaults)
    @test all(k -> value(merged, k) == value(land_defaults, k), shared)

    mktempdir() do dir
        # An explicit coupler override reaches the land model; the other
        # ClimaLand defaults are kept
        cpl_file = joinpath(dir, "coupler.toml")
        write_toml(cpl_file, ("canopy_emissivity" => 0.95,))
        cpl = CP.create_toml_dict(FT; override_file = cpl_file)
        merged = LandExt._merge_land_toml_dict(FT, cpl)
        @test FT(value(merged, "canopy_emissivity")) == FT(0.95)
        @test all(
            k -> value(merged, k) == value(land_defaults, k),
            filter(!=("canopy_emissivity"), shared),
        )

        # `land_toml` takes precedence over the coupler override for its keys
        land_file = joinpath(dir, "land.toml")
        write_toml(
            land_file,
            ("canopy_emissivity" => 0.99, "soil_scalar_roughness_length" => 0.01),
        )
        merged = LandExt._merge_land_toml_dict(FT, cpl, [land_file])
        @test FT(value(merged, "canopy_emissivity")) == FT(0.99)
        @test FT(value(merged, "soil_scalar_roughness_length")) == FT(0.01)
        @test value(merged, "michaelis_constant") ==
              value(land_defaults, "michaelis_constant")
    end
end
