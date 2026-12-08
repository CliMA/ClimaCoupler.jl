import Test: @test, @testset, @test_throws
import StaticArrays
import ClimaCore as CC
import ClimaParams
import Thermodynamics as TD
import Thermodynamics.Parameters as TDP
import SurfaceFluxes as SF
import SurfaceFluxes.Parameters.SurfaceFluxesParameters
import SurfaceFluxes.UniversalFunctions as UF
import ClimaCoupler: FieldExchanger, FluxCalculator, Interfacer

# simple generic atmos model
struct DummySimulation{S, C} <: Interfacer.AbstractAtmosSimulation
    state::S
    cache::C
end

struct DummySimulation2{C} <: Interfacer.AbstractAtmosSimulation
    cache::C
end

# atmos sim object and extensions
struct TestAtmos{P, D, I} <: Interfacer.AbstractAtmosSimulation
    params::P
    domain::D
    integrator::I
end
struct TestAtmos2 <: Interfacer.AbstractAtmosSimulation end

Interfacer.get_field(sim::TestAtmos, ::Val{:air_temperature}) = sim.integrator.T
Interfacer.get_field(sim::TestAtmos, ::Val{:total_specific_humidity}) = sim.integrator.q
Interfacer.get_field(sim::TestAtmos, ::Val{:liquid_specific_humidity}) =
    CC.Fields.zeros(axes(sim.integrator.q))
Interfacer.get_field(sim::TestAtmos, ::Val{:ice_specific_humidity}) =
    CC.Fields.zeros(axes(sim.integrator.q))
Interfacer.get_field(sim::TestAtmos, ::Val{:air_density}) = sim.integrator.ρ
Interfacer.get_field(sim::TestAtmos, ::Val{:height_int}) = sim.integrator.p.z
Interfacer.get_field(sim::TestAtmos, ::Val{:height_sfc}) = sim.integrator.p.height_sfc
Interfacer.get_field(sim::TestAtmos, ::Val{:u_int}) = sim.integrator.p.u
Interfacer.get_field(sim::TestAtmos, ::Val{:v_int}) = sim.integrator.p.v
Interfacer.get_field(sim::TestAtmos, ::Val{:SW_d}) = CC.Fields.zeros(axes(sim.integrator.T))
Interfacer.get_field(sim::TestAtmos, ::Val{:LW_d}) = CC.Fields.zeros(axes(sim.integrator.T))
Interfacer.get_field(sim::TestAtmos, ::Val{:liquid_precipitation}) =
    CC.Fields.zeros(axes(sim.integrator.T))
Interfacer.get_field(sim::TestAtmos, ::Val{:snow_precipitation}) =
    CC.Fields.zeros(axes(sim.integrator.T))
FieldExchanger.update_sim!(sim::TestAtmos, fields) = nothing

function FluxCalculator.update_turbulent_fluxes!(sim::TestAtmos, fields)
    (; F_turb_ρτxz, F_lh, F_sh, F_turb_moisture) = fields
    ρ_int = sim.integrator.ρ
    @. sim.integrator.p.energy_bc = F_lh + F_sh
    @. sim.integrator.p.ρq_tot_bc = F_turb_moisture
    @. sim.integrator.p.uₕ_bc = F_turb_ρτxz / ρ_int # x-component only for this test
    return nothing
end

function get_thermo_params(sim::TestAtmos)
    FT = sim.params.FT
    thermo_params = TDP.ThermodynamicsParameters(FT)
    return thermo_params
end

function FluxCalculator.get_surface_params(sim::TestAtmos)
    FT = sim.params.FT
    sf_params = SurfaceFluxesParameters(FT, UF.BusingerParams)
    return sf_params
end

# ocean sim object and extensions
struct TestOcean{M, I} <: Interfacer.AbstractSurfaceSimulation
    model::M
    integrator::I
end

Interfacer.get_field(sim::TestOcean, ::Val{:surface_temperature}) = sim.integrator.T
Interfacer.get_field(sim::TestOcean, ::Val{:roughness_momentum}) = sim.integrator.p.z0m
Interfacer.get_field(sim::TestOcean, ::Val{:roughness_buoyancy}) = sim.integrator.p.z0b
Interfacer.get_field(sim::TestOcean, ::Val{:area_fraction}) = sim.integrator.p.area_fraction
Interfacer.get_field(
    sim::TestOcean,
    ::Union{Val{:surface_direct_albedo}, Val{:surface_diffuse_albedo}},
) = sim.integrator.p.α
Interfacer.get_field(sim::TestOcean, ::Val{:emissivity}) = eltype(sim.integrator.T)(1)

function FluxCalculator.update_turbulent_fluxes!(sim::TestOcean, fields::NamedTuple)
    (; F_lh, F_sh) = fields
    @. sim.integrator.p.F_aero = F_lh + F_sh
end

# simple surface sim object and extensions
struct DummySurfaceSimulation3{M, I} <: Interfacer.AbstractSurfaceSimulation
    model::M
    integrator::I
end

Interfacer.get_field(sim::DummySurfaceSimulation3, ::Val{:surface_temperature}) =
    sim.integrator.T
Interfacer.get_field(sim::DummySurfaceSimulation3, ::Val{:area_fraction}) =
    sim.integrator.p.area_fraction
Interfacer.get_field(sim::DummySurfaceSimulation3, ::Val{:emissivity}) =
    eltype(sim.integrator.T)(1)

for FT in (Float32, Float64)
    @testset "calculate correct fluxes: dry for FT=$FT" begin
        boundary_space = CC.CommonSpaces.CubedSphereSpace(
            FT;
            radius = FT(6.371e6), # in meters
            n_quad_points = 4,
            h_elem = 4,
        )

        params = (; FT = FT)

        # atmos
        p = (;
            energy_bc = zeros(boundary_space),
            ρq_tot_bc = zeros(boundary_space),
            uₕ_bc = ones(boundary_space),
            z = ones(boundary_space),
            height_sfc = zeros(boundary_space),
            u = ones(boundary_space),
            v = ones(boundary_space),
        )
        Y_init = (;
            ρ = ones(boundary_space) .* FT(1.2),
            T = ones(boundary_space) .* FT(310),
            q = zeros(boundary_space),
        )
        integrator = (; Y_init..., p = p)
        atmos_sim = TestAtmos(params, nothing, integrator)

        # ocean
        p = (;
            F_aero = zeros(boundary_space),
            z0m = FT(0.01),
            z0b = FT(0.01),
            α = ones(boundary_space) .* FT(0.5),
            q = zeros(boundary_space),
            area_fraction = ones(boundary_space) .* FT(0.5),
        )
        Y_init = (; T = ones(boundary_space) .* FT(300))
        integrator = (; Y_init..., p = p)
        ocean_sim = TestOcean(nothing, integrator)

        # ocean
        ocean_sim2 = TestOcean(nothing, integrator)

        model_sims = (; atmos_sim, ocean_sim, ocean_sim2)

        coupler_cache_additional = [:surface_direct_albedo, :surface_diffuse_albedo, :P_net]

        coupler_cache_names = Interfacer.default_coupler_fields()
        push!(coupler_cache_names, coupler_cache_additional...)
        fields = Interfacer.init_coupler_fields(FT, coupler_cache_names, boundary_space)

        # import static fields into the coupler fields
        FieldExchanger.import_static_fields!(fields, model_sims)

        # import atmosphere properties into coupler fields
        FieldExchanger.import_atmos_fields!(fields, model_sims)

        # import surface properties into coupler fields
        FieldExchanger.import_combined_surface_fields!(fields, model_sims)

        # calculate turbulent fluxes
        thermo_params = get_thermo_params(atmos_sim)
        FluxCalculator.turbulent_fluxes!(fields, model_sims, thermo_params)

        # Calling turbulent_fluxes! twice without any FluxAccumulators must not
        # double-count: the area-weighted coupler `csf.F_*` fields are zeroed
        # at the start of each call, so the final values should equal a single call.
        FluxCalculator.turbulent_fluxes!(fields, model_sims, thermo_params)

        # Compute expected fluxes
        # Get atmosphere properties
        height_int = Interfacer.get_field(atmos_sim, Val(:height_int))
        uv_int = StaticArrays.SVector.(
            Interfacer.get_field(atmos_sim, Val(:u_int)),
            Interfacer.get_field(atmos_sim, Val(:v_int)),
        )
        surface_fluxes_params = FluxCalculator.get_surface_params(atmos_sim)

        # Get surface properties
        height_sfc = Interfacer.get_field(atmos_sim, Val(:height_sfc))
        z0m = Interfacer.get_field(ocean_sim, Val(:roughness_momentum))
        z0b = Interfacer.get_field(ocean_sim, Val(:roughness_buoyancy))
        gustiness = FT(1)

        T_sfc = Interfacer.get_field(ocean_sim, Val(:surface_temperature))
        q_sfc = zeros(boundary_space)
        ρ_sfc = SF.surface_density.(
            surface_fluxes_params,
            fields.T_atmos,
            fields.ρ_atmos,
            T_sfc,
            height_int .- height_sfc,
            fields.q_tot_atmos,
            0, # q_liq
            0, # q_ice
        )
        q_sfc .= TD.q_vap_saturation.(thermo_params, T_sfc, ρ_sfc, 0, 0)

        config = SF.SurfaceFluxConfig.(
            SF.ConstantRoughnessParams.(z0m, z0b),
            SF.ConstantGustinessSpec.(gustiness),
        )

        fluxes_expected = FluxCalculator.get_surface_fluxes.(
            surface_fluxes_params,
            uv_int,
            atmos_sim.integrator.T,
            atmos_sim.integrator.q,
            0, # q_liq
            0, # q_ice
            atmos_sim.integrator.ρ,
            height_int,
            StaticArrays.SVector.(0, 0), # uv_sfc
            T_sfc,
            q_sfc,
            height_sfc,
            0, # d
            Ref(config),
        )

        # Compare expected and computed fluxes
        @test fields.F_turb_ρτxz ≈ fluxes_expected.F_turb_ρτxz
        @test fields.F_turb_ρτyz ≈ fluxes_expected.F_turb_ρτyz
        @test fields.F_lh ≈ fluxes_expected.F_lh
        @test fields.F_sh ≈ fluxes_expected.F_sh
        @test fields.F_turb_moisture ≈ fluxes_expected.F_turb_moisture
    end

    @testset "get_surface_params for FT=$FT" begin
        sf_params = SurfaceFluxesParameters(FT, UF.BusingerParams)

        @test FluxCalculator.get_surface_params(TestAtmos((; FT = FT), [], [])) == sf_params
        sim = DummySimulation([], [])
        @test_throws ErrorException(
            "get_surface_params is required to be dispatched on $(nameof(sim)), but no method defined",
        ) FluxCalculator.get_surface_params(DummySimulation([], []))
    end

    @testset "update_turbulent_fluxes! for FT=$FT" begin
        sim = DummySurfaceSimulation3([], [])
        @test_throws ErrorException(
            "update_turbulent_fluxes! is required to be dispatched on $(nameof(sim)), but no method defined",
        ) FluxCalculator.update_turbulent_fluxes!(sim, (;)) == ErrorException
    end
end

@testset "SurfaceStub update_turbulent_fluxes!" begin
    FT = Float32
    @test isnothing(
        FluxCalculator.update_turbulent_fluxes!(Interfacer.SurfaceStub(FT(0)), (;)),
    )
end

# Minimal recording surface sim used only by the FluxAccumulator tests below.
# `update_turbulent_fluxes!` copies each pushed field into `received` so the
# tests can assert that the pushed values match the expected time-average.
mutable struct RecordingSurface{F} <: Interfacer.AbstractSurfaceSimulation
    received::F
    push_count::Int
end
function FluxCalculator.update_turbulent_fluxes!(sim::RecordingSurface, fields)
    sim.received.F_lh .= fields.F_lh
    sim.received.F_sh .= fields.F_sh
    sim.received.F_turb_moisture .= fields.F_turb_moisture
    sim.received.F_turb_ρτxz .= fields.F_turb_ρτxz
    sim.received.F_turb_ρτyz .= fields.F_turb_ρτyz
    sim.push_count += 1
    return nothing
end

@testset "FluxAccumulator behavior" begin
    for FT in (Float32, Float64)
        boundary_space = CC.CommonSpaces.CubedSphereSpace(
            FT;
            radius = FT(6.371e6),
            n_quad_points = 4,
            h_elem = 4,
        )

        acc = FluxCalculator.FluxAccumulator(boundary_space)
        # Fresh accumulator: zero fields and zero step counter.
        @test acc.n_steps[] == 0
        @test all(parent(acc.F_lh) .== 0)
        @test all(parent(acc.F_sh) .== 0)
        @test all(parent(acc.F_turb_moisture) .== 0)
        @test all(parent(acc.F_turb_ρτxz) .== 0)
        @test all(parent(acc.F_turb_ρτyz) .== 0)

        # Build four sets of per-surface fluxes with known values; accumulate them.
        contributions = [FT(1), FT(3), FT(5), FT(7)]
        for c in contributions
            fields = (;
                F_lh = ones(boundary_space) .* c,
                F_sh = ones(boundary_space) .* (c + FT(10)),
                F_turb_moisture = ones(boundary_space) .* (c + FT(20)),
                F_turb_ρτxz = ones(boundary_space) .* (c + FT(30)),
                F_turb_ρτyz = ones(boundary_space) .* (c + FT(40)),
            )
            FluxCalculator.accumulate!(acc, fields)
        end
        @test acc.n_steps[] == length(contributions)
        expected_sum_lh = sum(contributions)
        @test all(parent(acc.F_lh) .≈ expected_sum_lh)
        @test all(parent(acc.F_sh) .≈ expected_sum_lh + 4 * FT(10))
        @test all(parent(acc.F_turb_moisture) .≈ expected_sum_lh + 4 * FT(20))
        @test all(parent(acc.F_turb_ρτxz) .≈ expected_sum_lh + 4 * FT(30))
        @test all(parent(acc.F_turb_ρτyz) .≈ expected_sum_lh + 4 * FT(40))

        # push_and_reset! divides by n, pushes the averaged values to the
        # surface, and zeros the accumulator.
        received = (;
            F_lh = zeros(boundary_space),
            F_sh = zeros(boundary_space),
            F_turb_moisture = zeros(boundary_space),
            F_turb_ρτxz = zeros(boundary_space),
            F_turb_ρτyz = zeros(boundary_space),
        )
        sim = RecordingSurface(received, 0)
        FluxCalculator.push_and_reset!(sim, acc)
        @test sim.push_count == 1
        n = length(contributions)
        @test all(parent(sim.received.F_lh) .≈ expected_sum_lh / n)
        @test all(parent(sim.received.F_sh) .≈ (expected_sum_lh + 4 * FT(10)) / n)
        @test all(
            parent(sim.received.F_turb_moisture) .≈ (expected_sum_lh + 4 * FT(20)) / n,
        )
        @test all(parent(sim.received.F_turb_ρτxz) .≈ (expected_sum_lh + 4 * FT(30)) / n)
        @test all(parent(sim.received.F_turb_ρτyz) .≈ (expected_sum_lh + 4 * FT(40)) / n)
        # Reset state
        @test acc.n_steps[] == 0
        @test all(parent(acc.F_lh) .== 0)

        # push_and_reset! with n_steps == 0 is a no-op (doesn't divide by zero,
        # doesn't push).
        FluxCalculator.push_and_reset!(sim, acc)
        @test sim.push_count == 1  # unchanged

        # A second accumulate-then-push cycle behaves the same as the first.
        for c in (FT(2), FT(4))
            fields = (;
                F_lh = ones(boundary_space) .* c,
                F_sh = ones(boundary_space) .* (c + FT(10)),
                F_turb_moisture = ones(boundary_space) .* (c + FT(20)),
                F_turb_ρτxz = ones(boundary_space) .* (c + FT(30)),
                F_turb_ρτyz = ones(boundary_space) .* (c + FT(40)),
            )
            FluxCalculator.accumulate!(acc, fields)
        end
        FluxCalculator.push_and_reset!(sim, acc)
        @test sim.push_count == 2
        @test all(parent(sim.received.F_lh) .≈ FT(3))  # mean of 2 and 4
        @test acc.n_steps[] == 0
    end
end

# Call `turbulent_fluxes!` with a FluxAccumulator, verify the per-surface flux is
# accumulated each call, then `push_and_reset!` averages the contributions and pushes
# to the surface model.
@testset "turbulent_fluxes! with FluxAccumulator" begin
    for FT in (Float32, Float64)
        boundary_space = CC.CommonSpaces.CubedSphereSpace(
            FT;
            radius = FT(6.371e6),
            n_quad_points = 4,
            h_elem = 4,
        )

        params = (; FT = FT)
        p_atmos = (;
            energy_bc = zeros(boundary_space),
            ρq_tot_bc = zeros(boundary_space),
            uₕ_bc = ones(boundary_space),
            z = ones(boundary_space),
            height_sfc = zeros(boundary_space),
            u = ones(boundary_space),
            v = ones(boundary_space),
        )
        Y_atmos = (;
            ρ = ones(boundary_space) .* FT(1.2),
            T = ones(boundary_space) .* FT(310),
            q = zeros(boundary_space),
        )
        atmos_sim = TestAtmos(params, nothing, (; Y_atmos..., p = p_atmos))

        # Slow ocean: gets accumulator. We will run `turbulent_fluxes!` three
        # times with a slowly increasing T_sfc, then verify push_and_reset!
        # averages the three flux contributions correctly.
        p_ocean = (;
            F_aero = zeros(boundary_space),
            z0m = FT(0.01),
            z0b = FT(0.01),
            α = ones(boundary_space) .* FT(0.5),
            q = zeros(boundary_space),
            area_fraction = ones(boundary_space) .* FT(1),
        )
        ocean_sim = TestOcean(nothing, (; T = ones(boundary_space) .* FT(300), p = p_ocean))

        model_sims = (; atmos_sim, ocean_sim)

        # Build coupler fields and the accumulator for the slow ocean.
        coupler_cache_names = Interfacer.default_coupler_fields()
        push!(coupler_cache_names, :surface_direct_albedo, :surface_diffuse_albedo, :P_net)
        fields = Interfacer.init_coupler_fields(FT, coupler_cache_names, boundary_space)
        FieldExchanger.import_static_fields!(fields, model_sims)
        FieldExchanger.import_atmos_fields!(fields, model_sims)
        FieldExchanger.import_combined_surface_fields!(fields, model_sims)

        ocean_acc = FluxCalculator.FluxAccumulator(boundary_space)
        flux_accumulators = (; ocean_sim = ocean_acc)
        thermo_params = get_thermo_params(atmos_sim)

        # Snapshot F_aero before any flux computation: it should be zero
        # initially. The slow-surface branch should leave it untouched until
        # `push_and_reset!` runs.
        @test all(parent(ocean_sim.integrator.p.F_aero) .== 0)

        # Three coupling-step calls of turbulent_fluxes!. Vary ocean T_sfc so
        # each call produces a different per-surface flux, exercising the
        # averaging path.
        for (i, Tsfc) in enumerate((FT(300), FT(302), FT(304)))
            ocean_sim.integrator.T .= Tsfc
            FluxCalculator.turbulent_fluxes!(
                fields,
                model_sims,
                thermo_params,
                flux_accumulators,
            )
            @test ocean_acc.n_steps[] == i
            # F_aero must still be zero because the slow-surface push has not
            # happened yet — fluxes went into the accumulator only.
            @test all(parent(ocean_sim.integrator.p.F_aero) .== 0)
        end

        # Capture the running-sum values before the divide so we can compute
        # the expected mean and compare to what gets pushed.
        sum_lh = copy(parent(ocean_acc.F_lh))
        sum_sh = copy(parent(ocean_acc.F_sh))
        n = ocean_acc.n_steps[]
        @test n == 3

        FluxCalculator.push_and_reset!(ocean_sim, ocean_acc)

        # After push_and_reset!, the slow surface received the time-averaged
        # F_lh + F_sh in its F_aero BC (per TestOcean's update_turbulent_fluxes!).
        expected_F_aero = sum_lh ./ n .+ sum_sh ./ n
        @test parent(ocean_sim.integrator.p.F_aero) ≈ expected_F_aero
        @test ocean_acc.n_steps[] == 0
        @test all(parent(ocean_acc.F_lh) .== 0)
    end
end

# The accumulator must also time-average the radiative and precipitation fluxes a slow
# surface reads in `update_sim!`, not just the turbulent fluxes. Without this, a surface
# stepping at dt > Δt_cpl is driven by an instantaneous sample of SW_d, LW_d, P_liq and
# P_snow taken on the last coupling step before it steps.
mutable struct FluxRecordingSurface{F} <: Interfacer.AbstractSurfaceSimulation
    received::F
    turbulent_count::Int
end
function FieldExchanger.update_sim!(sim::FluxRecordingSurface, csf)
    sim.received.SW_d .= csf.SW_d
    sim.received.P_liq .= csf.P_liq
    return nothing
end
function FluxCalculator.update_turbulent_fluxes!(sim::FluxRecordingSurface, fields)
    sim.received.F_lh .= fields.F_lh
    sim.turbulent_count += 1
    return nothing
end

# An overlapped surface, whose step is in flight; pushing to it is an error.
struct FrozenSurface <: Interfacer.AbstractSurfaceSimulation end
Interfacer.is_overlapped(::FrozenSurface) = true
FieldExchanger.update_sim!(::FrozenSurface, csf) = error("pushed to a surface in flight")

@testset "a frozen step still pushes to the slow surfaces that are not overlapped" begin
    FT = Float64
    boundary_space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = FT(6.371e6),
        n_quad_points = 4,
        h_elem = 4,
    )
    csf = Interfacer.init_coupler_fields(
        FT,
        Interfacer.default_coupler_fields(),
        boundary_space,
    )
    csf.SW_d .= FT(3)
    field_names = (:SW_d, :LW_d, :P_liq, :P_snow)
    accs = (;
        land = FluxCalculator.FluxAccumulator(boundary_space, field_names),
        ocean = FluxCalculator.FluxAccumulator(boundary_space, field_names),
    )
    foreach(acc -> FluxCalculator.accumulate_coupler_fields!(acc, csf), accs)
    received = (;
        SW_d = CC.Fields.zeros(boundary_space),
        P_liq = CC.Fields.zeros(boundary_space),
        F_lh = CC.Fields.zeros(boundary_space),
    )
    sims = (; land = FluxRecordingSurface(received, 0), ocean = FrozenSurface())
    FluxCalculator.push_ready_accumulators!(
        sims,
        accs,
        0.0;
        force = true,
        slow_frozen = true,
    )
    @test all(parent(sims.land.received.SW_d) .≈ FT(3))
end

# A surface may specialize `push_and_reset!` to push through its own machinery and then
# call `reset!` (the CMIP exchange-grid path does). The averaged coupler fluxes must
# still reach it, so they are pushed by `push_ready_accumulators!`, which is the single
# unspecialized gate, rather than from inside `push_and_reset!`.
mutable struct SpecializedPushSurface{I, F} <: Interfacer.AbstractSurfaceSimulation
    integrator::I
    received::F
end
function FieldExchanger.update_sim!(sim::SpecializedPushSurface, csf)
    sim.received.SW_d .= csf.SW_d
    return nothing
end
FluxCalculator.push_and_reset!(
    sim::SpecializedPushSurface,
    acc::FluxCalculator.FluxAccumulator,
) = FluxCalculator.reset!(acc)

@testset "push_ready_accumulators! pushes coupler fluxes past a specialized push" begin
    for FT in (Float32, Float64)
        boundary_space = CC.CommonSpaces.CubedSphereSpace(
            FT;
            radius = FT(6.371e6),
            n_quad_points = 4,
            h_elem = 4,
        )
        csf = Interfacer.init_coupler_fields(
            FT,
            Interfacer.default_coupler_fields(),
            boundary_space,
        )
        sim = SpecializedPushSurface(
            (; t = 0.0, dt = 600.0),
            (; SW_d = CC.Fields.zeros(boundary_space)),
        )
        acc = FluxCalculator.FluxAccumulator(
            boundary_space,
            FieldExchanger.accumulated_coupler_fields(sim),
        )
        zero_turbulent = (;
            F_lh = CC.Fields.zeros(boundary_space),
            F_sh = CC.Fields.zeros(boundary_space),
            F_turb_moisture = CC.Fields.zeros(boundary_space),
            F_turb_ρτxz = CC.Fields.zeros(boundary_space),
            F_turb_ρτyz = CC.Fields.zeros(boundary_space),
        )
        for c in (FT(2), FT(6))
            csf.SW_d .= c
            FluxCalculator.accumulate_coupler_fields!(acc, csf)
            FluxCalculator.accumulate!(acc, zero_turbulent)
        end

        FluxCalculator.push_ready_accumulators!((; sim), (; sim = acc), 600.0)
        @test all(parent(sim.received.SW_d) .≈ FT(4))
        @test acc.n_steps[] == 0
        @test all(parent(acc.coupler_fields.SW_d) .== 0)
    end
end

@testset "coupler and turbulent fluxes are averaged and reset together" begin
    for FT in (Float32, Float64)
        boundary_space = CC.CommonSpaces.CubedSphereSpace(
            FT;
            radius = FT(6.371e6),
            n_quad_points = 4,
            h_elem = 4,
        )
        field_names = (:SW_d, :LW_d, :P_liq, :P_snow)
        acc = FluxCalculator.FluxAccumulator(boundary_space, field_names)
        @test all(all(parent(acc.coupler_fields[name]) .== 0) for name in field_names)

        csf = Interfacer.init_coupler_fields(
            FT,
            Interfacer.default_coupler_fields(),
            boundary_space,
        )
        contributions = (FT(1), FT(4), FT(10))
        for c in contributions
            csf.SW_d .= c
            csf.P_liq .= c + FT(200)
            FluxCalculator.accumulate_coupler_fields!(acc, csf)
            FluxCalculator.accumulate!(
                acc,
                (;
                    F_lh = ones(boundary_space) .* c,
                    F_sh = zeros(boundary_space),
                    F_turb_moisture = zeros(boundary_space),
                    F_turb_ρτxz = zeros(boundary_space),
                    F_turb_ρτyz = zeros(boundary_space),
                ),
            )
        end
        @test all(parent(acc.coupler_fields.SW_d) .≈ sum(contributions))

        received = (;
            SW_d = CC.Fields.zeros(boundary_space),
            P_liq = CC.Fields.zeros(boundary_space),
            F_lh = CC.Fields.zeros(boundary_space),
        )
        sim = FluxRecordingSurface(received, 0)
        FluxCalculator.push_ready_accumulators!((; sim), (; sim = acc), 0.0; force = true)

        # Each sum is averaged over the steps it accumulated.
        n = length(contributions)
        @test all(parent(sim.received.SW_d) .≈ sum(contributions) / n)
        @test all(parent(sim.received.P_liq) .≈ (sum(contributions) + 3 * FT(200)) / n)
        @test all(parent(sim.received.F_lh) .≈ sum(contributions) / n)
        @test sim.turbulent_count == 1

        # Both windows are closed together.
        @test acc.n_steps[] == 0
        @test all(all(parent(acc.coupler_fields[name]) .== 0) for name in field_names)
        @test all(parent(acc.F_lh) .== 0)
    end
end

# `compute_sea_ice_ocean_fluxes!` takes a single `Δt` and its result is consumed by one
# ocean step and one sea-ice step, so `ocean_seaice_fluxes!` runs on that cadence rather
# than on every coupling step.
mutable struct SteppingOcean{I} <: Interfacer.AbstractOceanSimulation
    integrator::I
end
struct CountingSeaIce <: Interfacer.AbstractSeaIceSimulation
    call_count::Base.RefValue{Int}
end
FluxCalculator.ocean_seaice_fluxes!(::SteppingOcean, ice_sim::CountingSeaIce) =
    (ice_sim.call_count[] += 1; nothing)

@testset "ocean_seaice_fluxes! runs on the ocean/sea-ice cadence" begin
    ice_sim = CountingSeaIce(Ref(0))
    ocean_sim = SteppingOcean((; t = 0.0, dt = 600.0))
    cs = Interfacer.CoupledSimulation{Float64}(
        nothing,                    # start_date
        nothing,                    # fields
        nothing,                    # conservation_checks
        nothing,                    # tspan
        200.0,                      # Δt_cpl
        Ref(0.0),                   # t
        Ref(0),                     # step
        Ref(-1),                    # prev_checkpoint_t
        (; ocean_sim, ice_sim),
        (;),                        # callbacks
        (;),                        # dir_paths
        nothing,                    # thermo_params
        nothing,                    # diags_handler
        true,                       # save_cache
        Interfacer.SteppingSchedule(false, false), # schedule
        (;),                        # flux_accumulators
    )

    # Coupling steps strictly inside the window: neither component steps at t + Δt_cpl.
    for t in (0.0, 200.0)
        cs.t[] = t
        FluxCalculator.ocean_seaice_fluxes!(cs)
        @test ice_sim.call_count[] == 0
    end

    # t + Δt_cpl = 600 is when both components step, so the fluxes are assembled once.
    cs.t[] = 400.0
    FluxCalculator.ocean_seaice_fluxes!(cs)
    @test ice_sim.call_count[] == 1

    cs.t[] = 600.0
    ocean_sim.integrator = (; t = 600.0, dt = 600.0)
    FluxCalculator.ocean_seaice_fluxes!(cs)
    @test ice_sim.call_count[] == 1
end

# COARE3 ocean and constant-roughness sea-ice stubs for the
# ocean_salinity_q_factor dispatch. `O` marks an ocean that is overlapped
# (stepped across coupling steps), so `turbulent_fluxes!` computes its fluxes in
# the cached first pass.
struct TestCoare3Ocean{I, O} <: Interfacer.AbstractSurfaceSimulation
    integrator::I
end
TestCoare3Ocean(integrator; overlapped = false) =
    TestCoare3Ocean{typeof(integrator), overlapped}(integrator)
Interfacer.is_overlapped(::TestCoare3Ocean{I, O}) where {I, O} = O
Interfacer.get_field(sim::TestCoare3Ocean, ::Val{:surface_temperature}) = sim.integrator.T
Interfacer.get_field(sim::TestCoare3Ocean, ::Val{:area_fraction}) =
    sim.integrator.p.area_fraction
Interfacer.get_field(sim::TestCoare3Ocean, ::Val{:roughness_model}) = :coare3
Interfacer.get_field(sim::TestCoare3Ocean, ::Val{:coare3_roughness_params}) =
    sim.integrator.p.coare3_roughness_params
FluxCalculator.update_turbulent_fluxes!(sim::TestCoare3Ocean, fields::NamedTuple) =
    (@. sim.integrator.p.F_lh = fields.F_lh; nothing)

struct TestConstantIce{I} <: Interfacer.AbstractSurfaceSimulation
    integrator::I
end
Interfacer.get_field(sim::TestConstantIce, ::Val{:surface_temperature}) = sim.integrator.T
Interfacer.get_field(sim::TestConstantIce, ::Val{:roughness_momentum}) =
    sim.integrator.p.z0m
Interfacer.get_field(sim::TestConstantIce, ::Val{:roughness_buoyancy}) =
    sim.integrator.p.z0b
Interfacer.get_field(sim::TestConstantIce, ::Val{:area_fraction}) =
    sim.integrator.p.area_fraction
Interfacer.get_field(sim::TestConstantIce, ::Val{:roughness_model}) = :constant
FluxCalculator.update_turbulent_fluxes!(sim::TestConstantIce, fields::NamedTuple) =
    (@. sim.integrator.p.F_lh = fields.F_lh; nothing)

@testset "ocean_salinity_q_factor (:coare3 only, default 0.98) for FT=$FT" for FT in (
    Float32,
    Float64,
)
    boundary_space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = FT(6.371e6),
        n_quad_points = 4,
        h_elem = 2,
    )
    p_atm = (;
        energy_bc = zeros(boundary_space),
        ρq_tot_bc = zeros(boundary_space),
        uₕ_bc = ones(boundary_space),
        z = ones(boundary_space) .* FT(15),
        height_sfc = zeros(boundary_space),
        u = ones(boundary_space) .* FT(7),
        v = ones(boundary_space) .* FT(2),
    )
    Y_atm = (;
        ρ = ones(boundary_space) .* FT(1.2),
        T = ones(boundary_space) .* FT(298),
        q = ones(boundary_space) .* FT(0.015),
    )
    atmos_sim = TestAtmos((; FT = FT), nothing, (; Y_atm..., p = p_atm))
    thermo_params = get_thermo_params(atmos_sim)
    sf_params = FluxCalculator.get_surface_params(atmos_sim)

    coare3_rp = CC.Fields.Field(SF.COARE3RoughnessParams{FT}, boundary_space)
    coare3_rp .= SF.COARE3RoughnessParams{FT}()

    make_ocean(overlapped) = TestCoare3Ocean(
        (;
            T = ones(boundary_space) .* FT(300),
            p = (;
                area_fraction = ones(boundary_space) .* FT(0.6),
                coare3_roughness_params = coare3_rp,
                F_lh = zeros(boundary_space),
            ),
        );
        overlapped,
    )
    make_ice() = TestConstantIce((;
        T = ones(boundary_space) .* FT(270),
        p = (;
            z0m = FT(1e-3),
            z0b = FT(1e-3),
            area_fraction = ones(boundary_space) .* FT(0.4),
            F_lh = zeros(boundary_space),
        ),
    ))

    flux_names = (:F_turb_ρτxz, :F_turb_ρτyz, :F_lh, :F_sh, :F_turb_moisture)
    function run_flux(salinity_arg; overlapped = false)
        ocean_sim = make_ocean(overlapped)
        ice_sim = make_ice()
        model_sims = (; atmos_sim, ocean_sim, ice_sim)
        # The overlapped path runs only when the coupler fields hold the slow
        # caches.
        names = Interfacer.default_coupler_fields()
        overlapped && append!(names, Interfacer.slow_cache_name.(collect(flux_names)))
        fields = Interfacer.init_coupler_fields(FT, names, boundary_space)
        FieldExchanger.import_static_fields!(fields, model_sims)
        FieldExchanger.import_atmos_fields!(fields, model_sims)
        if isnothing(salinity_arg)
            FluxCalculator.turbulent_fluxes!(fields, model_sims, thermo_params)
        else
            FluxCalculator.turbulent_fluxes!(
                fields,
                model_sims,
                thermo_params;
                ocean_salinity_q_factor = salinity_arg,
            )
        end
        return (;
            fields,
            ocean_F_lh = ocean_sim.integrator.p.F_lh,
            ice_F_lh = ice_sim.integrator.p.F_lh,
        )
    end
    same(a, b) = all(parent(a) .=== parent(b))

    res_default = run_flux(nothing)
    res_one = run_flux(FT(1))
    res_098 = run_flux(FT(0.98))

    # The default is 0.98: omitting the factor is bitwise identical to passing
    # it.
    @test Interfacer.DEFAULT_OCEAN_SALINITY_Q_FACTOR == 0.98
    for fname in flux_names
        @test same(
            getproperty(res_default.fields, fname),
            getproperty(res_098.fields, fname),
        )
    end
    @test same(res_default.ocean_F_lh, res_098.ocean_F_lh)

    # Sea ice (:constant roughness) is unaffected by the factor.
    @test same(res_098.ice_F_lh, res_one.ice_F_lh)

    # The ocean (:coare3) sees exactly 0.98 q_sat with the default, and the
    # unscaled q_sat with a factor of 1.
    T_ocn = ones(boundary_space) .* FT(300)
    ρ_sfc = SF.surface_density.(
        sf_params,
        res_098.fields.T_atmos,
        res_098.fields.ρ_atmos,
        T_ocn,
        res_098.fields.height_int .- res_098.fields.height_sfc,
        res_098.fields.q_tot_atmos,
        0,
        0,
    )
    q_sat = TD.q_vap_saturation.(thermo_params, T_ocn, ρ_sfc, 0, 0)
    uv_int = StaticArrays.SVector.(res_098.fields.u_int, res_098.fields.v_int)
    cfg_coare = SF.SurfaceFluxConfig.(coare3_rp, SF.ConstantGustinessSpec(FT(1)))
    ocean_fluxes(q_sfc) = FluxCalculator.get_surface_fluxes.(
        sf_params,
        uv_int,
        res_098.fields.T_atmos,
        res_098.fields.q_tot_atmos,
        res_098.fields.q_liq_atmos,
        res_098.fields.q_ice_atmos,
        res_098.fields.ρ_atmos,
        res_098.fields.height_int,
        uv_int .* FT(0),
        T_ocn,
        q_sfc,
        res_098.fields.height_sfc,
        FT(0),
        cfg_coare,
    )
    expected_ocn = ocean_fluxes(FT(0.98) .* q_sat)
    @test same(res_098.ocean_F_lh, expected_ocn.F_lh)
    @test same(res_one.ocean_F_lh, ocean_fluxes(q_sat).F_lh)
    @test all(parent(res_098.ocean_F_lh) .< parent(res_one.ocean_F_lh))

    # The overlapped (cached first-pass) ocean receives the same factor: its
    # fluxes and the combined fields equal the non-overlapped run, and the
    # cached share of F_lh is the ocean's area-weighted flux alone.
    res_098_ovl = run_flux(FT(0.98); overlapped = true)
    @test same(res_098_ovl.ocean_F_lh, res_098.ocean_F_lh)
    @test same(res_098_ovl.ice_F_lh, res_098.ice_F_lh)
    for fname in flux_names
        @test parent(getproperty(res_098_ovl.fields, fname)) ≈
              parent(getproperty(res_098.fields, fname))
    end
    @test parent(res_098_ovl.fields.slow_F_lh) ≈ parent(FT(0.6) .* expected_ocn.F_lh)
    @test all(
        parent(res_098_ovl.ocean_F_lh) .<
        parent(run_flux(FT(1); overlapped = true).ocean_F_lh),
    )
end
