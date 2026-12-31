import Oceananigans.Models.HydrostaticFreeSurfaceModels.SplitExplicitFreeSurfaces:
    maybe_extend_halos
import Oceananigans.Forcings:
    surface_radiative_flux,
    transmitted_fraction,
    transmitted_fraction_derivative,
    transmitted_thickness
import Oceananigans.Operators: active_weighted_ℑxyᶠᶜᶜ, active_weighted_ℑxyᶜᶠᶜ, ∂xᶠᶜᶜ, ∂yᶜᶠᶜ
import Oceananigans.OrthogonalSphericalShellGrids: north_fold_boundary_condition
import Oceananigans.Grids: peripheral_node
import Oceananigans.Operators: Δz

const TEOS10EquationOfState =
    OC.BuoyancyFormulations.SeawaterPolynomials.TEOS10.TEOS10EquationOfState
const θᴾ_from_θ = OC.BuoyancyFormulations.SeawaterPolynomials.TEOS10.θᴾ_from_θ

@inline default_planet_rotation_rate() = OC.defaults.planet_rotation_rate

default_stop_time(grid, clock) =
    clock.time isa Number ? Inf : Dates.DateTime(9999, 12, 31, 23, 59, 59)

#####
##### Barotropic potential forcing
#####

struct XDirection end
struct YDirection end

struct BarotropicPotentialForcing{D, P}
    direction::D
    potential::P
end

Adapt.adapt_structure(to, bpf::BarotropicPotentialForcing) = BarotropicPotentialForcing(
    Adapt.adapt(to, bpf.direction),
    Adapt.adapt(to, bpf.potential),
)

const XDirectionBPF = BarotropicPotentialForcing{<:XDirection}
const YDirectionBPF = BarotropicPotentialForcing{<:YDirection}

@inline (bpf::XDirectionBPF)(i, j, k, grid, clock, fields) =
    -∂xᶠᶜᶜ(i, j, k, grid, bpf.potential)
@inline (bpf::YDirectionBPF)(i, j, k, grid, clock, fields) =
    -∂yᶜᶠᶜ(i, j, k, grid, bpf.potential)

#####
##### Penetrating shortwave
#####

"""
    TwoColorRadiation(grid)

Shortwave radiation absorbed below the ocean surface in two bands that decay with depth by
Beer's law, ``I(z) = I₀ [ϵ₁ exp(κ₁ z) + (1 - ϵ₁) exp(κ₂ z)]``, with `surface_flux` the
temperature flux ``-I₀ / (ρ₀ cₚ)`` [°C m s⁻¹] of the shortwave entering the ocean, positive
upward. The first band is red, with ``ϵ₁ = 0.58`` and ``κ₁ = 1 / 0.35`` m⁻¹ (Manizza et al.,
2005); the second is blue-green, with ``κ₂ = 1 / 23`` m⁻¹, Jerlov water type I (Paulson and
Simpson, 1977).
"""
struct TwoColorRadiation{FT, J} <: OC.Forcings.AbstractRadiativeForcing
    first_color_fraction::FT
    first_absorption_coefficient::FT
    second_absorption_coefficient::FT
    surface_flux::J
end

function TwoColorRadiation(grid)
    FT = eltype(grid)
    surface_flux = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    return TwoColorRadiation(FT(0.58), FT(1 / 0.35), FT(1 / 23), surface_flux)
end

Adapt.adapt_structure(to, R::TwoColorRadiation) = TwoColorRadiation(
    R.first_color_fraction,
    R.first_absorption_coefficient,
    R.second_absorption_coefficient,
    Adapt.adapt(to, R.surface_flux),
)

@inline surface_radiative_flux(i, j, grid, R::TwoColorRadiation) =
    @inbounds R.surface_flux[i, j, 1]

@inline function transmitted_fraction(i, j, grid, R::TwoColorRadiation, d)
    ϵ₁ = R.first_color_fraction
    κ₁ = R.first_absorption_coefficient
    κ₂ = R.second_absorption_coefficient
    return ϵ₁ * exp(-κ₁ * d) + (1 - ϵ₁) * exp(-κ₂ * d)
end

@inline function transmitted_fraction_derivative(i, j, grid, R::TwoColorRadiation, d)
    ϵ₁ = R.first_color_fraction
    κ₁ = R.first_absorption_coefficient
    κ₂ = R.second_absorption_coefficient
    return -ϵ₁ * κ₁ * exp(-κ₁ * d) - (1 - ϵ₁) * κ₂ * exp(-κ₂ * d)
end

@inline function transmitted_thickness(i, j, grid, R::TwoColorRadiation, h)
    ϵ₁ = R.first_color_fraction
    κ₁ = R.first_absorption_coefficient
    κ₂ = R.second_absorption_coefficient
    return -ϵ₁ * expm1(-κ₁ * h) / κ₁ - (1 - ϵ₁) * expm1(-κ₂ * h) / κ₂
end

#####
##### Boundary conditions
#####

@inline ϕ²(i, j, k, grid, ϕ) = @inbounds ϕ[i, j, k]^2
@inline spᶠᶜᶜ(i, j, k, grid, Φ) =
    @inbounds sqrt(Φ.u[i, j, k]^2 + active_weighted_ℑxyᶠᶜᶜ(i, j, k, grid, ϕ², Φ.v))
@inline spᶜᶠᶜ(i, j, k, grid, Φ) =
    @inbounds sqrt(Φ.v[i, j, k]^2 + active_weighted_ℑxyᶜᶠᶜ(i, j, k, grid, ϕ², Φ.u))

# The quadratic drag -μ |u| u is carried entirely by the implicit coefficient λ = -μ |u|
@inline u_bottom_drag_coefficient(i, j, grid, clock, Φ, μ) = -μ * spᶠᶜᶜ(i, j, 1, grid, Φ)
@inline v_bottom_drag_coefficient(i, j, grid, clock, Φ, μ) = -μ * spᶜᶠᶜ(i, j, 1, grid, Φ)
@inline u_immersed_drag_coefficient(i, j, k, grid, clock, Φ, μ) =
    -μ * spᶠᶜᶜ(i, j, k, grid, Φ)
@inline v_immersed_drag_coefficient(i, j, k, grid, clock, Φ, μ) =
    -μ * spᶜᶠᶜ(i, j, k, grid, Φ)

implicit_drag(coefficient, μ) =
    OC.IMEXFluxBoundaryCondition(0, coefficient; discrete_form = true, parameters = μ)

# Tracer surface fluxes: the flux `J` the coupler writes, plus the freshwater exchange
# cᴺ Jʷ - Jᶜ. The z-star volume change Jʷ carries in tracer at the ocean's own
# concentration, which cᴺ Jʷ removes, so the freshwater brings in only its content Jᶜ.
@inline T_surface_flux(i, j, grid, clock, fields, p) =
    @inbounds p.J[i, j, 1] + fields.T[i, j, size(grid, 3)] * p.Jʷ[i, j, 1] - p.Jᴴ[i, j, 1]
@inline S_surface_flux(i, j, grid, clock, fields, p) =
    @inbounds p.J[i, j, 1] + fields.S[i, j, size(grid, 3)] * p.Jʷ[i, j, 1]

vector_component_boundary_conditions(grid, loc) =
    OC.FieldBoundaryConditions(grid, loc; north = north_fold_boundary_condition(grid, -1))

hasclosure(closure, ClosureType) = closure isa ClosureType
hasclosure(closure_tuple::Tuple, ClosureType) =
    any(hasclosure(c, ClosureType) for c in closure_tuple)

ocean_surface_salinity(::Nothing) = 0

function ocean_surface_salinity(ocean::OC.Simulation{<:OC.HydrostaticFreeSurfaceModel})
    kᴺ = size(ocean.model.grid, 3)
    return view(parent(ocean.model.tracers.S), :, :, kᴺ:kᴺ)
end

# Thickness-weighted mean over the top `H` of the wet column, or the top cell where the column
# holds no water
@inline function surface_layer_average(i, j, k, grid, ℓx, ℓy, c, H)
    kᴺ = size(grid, 3)
    ∫c = zero(grid)
    ∫z = zero(grid)
    z = zero(grid)
    for k′ in kᴺ:-1:1
        Δzₖ =
            Δz(i, j, k′, grid, ℓx, ℓy, OC.Center()) *
            !peripheral_node(i, j, k′, grid, ℓx, ℓy, OC.Center())
        δ = min(Δzₖ, max(zero(grid), H - z))
        ∫c += δ * @inbounds c[i, j, k′]
        ∫z += δ
        z += Δzₖ
    end
    return ifelse(∫z > 0, ∫c / ∫z, @inbounds c[i, j, kᴺ])
end

@inline surface_layer_uᶠᶜᵃ(i, j, k, grid, u, H) =
    surface_layer_average(i, j, k, grid, OC.Face(), OC.Center(), u, H)
@inline surface_layer_vᶜᶠᵃ(i, j, k, grid, v, H) =
    surface_layer_average(i, j, k, grid, OC.Center(), OC.Face(), v, H)

"""
    surface_layer_velocities(ocean, H)

The ocean velocities [m s⁻¹] averaged over the top `H` [m], as computed `Field`s.
"""
surface_layer_velocities(::Nothing, H) = (OC.Fields.ZeroField(), OC.Fields.ZeroField())

function surface_layer_velocities(ocean::OC.Simulation{<:OC.HydrostaticFreeSurfaceModel}, H)
    grid = ocean.model.grid
    (; u, v) = ocean.model.velocities
    H = convert(eltype(grid), H)
    uᴴ = OC.Field(
        OC.KernelFunctionOperation{OC.Face, OC.Center, Nothing}(
            surface_layer_uᶠᶜᵃ,
            grid,
            u,
            H,
        );
        boundary_conditions = vector_component_boundary_conditions(
            grid,
            (OC.Face(), OC.Center(), nothing),
        ),
    )
    vᴴ = OC.Field(
        OC.KernelFunctionOperation{OC.Center, OC.Face, Nothing}(
            surface_layer_vᶜᶠᵃ,
            grid,
            v,
            H,
        );
        boundary_conditions = vector_component_boundary_conditions(
            grid,
            (OC.Center(), OC.Face(), nothing),
        ),
    )
    OC.compute!(uᴴ)
    OC.compute!(vᴴ)
    return uᴴ, vᴴ
end

"""
    ocean_simulation(grid; clock, stop_time, Δt, closure, free_surface, reference_density,
                     momentum_advection, tracer_advection, bottom_drag_coefficient = 0.003)

Construct a hydrostatic ocean `Simulation` on the z-star `grid`, with a TEOS-10 equation of
state, spherical Coriolis, a semi-implicit quadratic bottom drag with coefficient
`bottom_drag_coefficient`, shortwave absorbed below the surface (`TwoColorRadiation`), and
surface forcing fields for the coupler to write.

- `reference_density`: reference seawater density [kg m⁻³] of the equation of state.
- `free_surface`: a `SplitExplicitFreeSurface`.
"""
function ocean_simulation(
    grid;
    clock,
    stop_time,
    Δt,
    closure,
    free_surface,
    reference_density,
    momentum_advection,
    tracer_advection,
    bottom_drag_coefficient = 0.003,
)
    FT = eltype(grid)
    μ = convert(FT, bottom_drag_coefficient)

    τˣ = OC.Field{OC.Face, OC.Center, Nothing}(
        grid;
        boundary_conditions = vector_component_boundary_conditions(
            grid,
            (OC.Face(), OC.Center(), nothing),
        ),
    )
    τʸ = OC.Field{OC.Center, OC.Face, Nothing}(
        grid;
        boundary_conditions = vector_component_boundary_conditions(
            grid,
            (OC.Center(), OC.Face(), nothing),
        ),
    )
    λˣ = OC.Field{OC.Face, OC.Center, Nothing}(grid)
    λʸ = OC.Field{OC.Center, OC.Face, Nothing}(grid)
    Jᵀ = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    Jˢ = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    Jᴴ = OC.Field{OC.Center, OC.Center, Nothing}(grid)

    # The barotropic substeps read the freshwater volume flux in the extended halos
    TX, TY, _ = OC.Grids.topology(grid)
    η_grid = maybe_extend_halos(TX, TY, grid, free_surface.substepping)
    Jʷ = OC.Field{OC.Center, OC.Center, Nothing}(η_grid)

    barotropic_potential = OC.Field{OC.Center, OC.Center, Nothing}(grid)
    forcing = (;
        u = BarotropicPotentialForcing(XDirection(), barotropic_potential),
        v = BarotropicPotentialForcing(YDirection(), barotropic_potential),
        η = Jʷ,
        T = TwoColorRadiation(grid),
    )

    boundary_conditions = (;
        u = OC.FieldBoundaryConditions(
            top = OC.IMEXFluxBoundaryCondition(τˣ, λˣ),
            bottom = implicit_drag(u_bottom_drag_coefficient, μ),
            immersed = OC.ImmersedBoundaries.ImmersedBoundaryCondition(
                bottom = implicit_drag(u_immersed_drag_coefficient, μ),
            ),
        ),
        v = OC.FieldBoundaryConditions(
            top = OC.IMEXFluxBoundaryCondition(τʸ, λʸ),
            bottom = implicit_drag(v_bottom_drag_coefficient, μ),
            immersed = OC.ImmersedBoundaries.ImmersedBoundaryCondition(
                bottom = implicit_drag(v_immersed_drag_coefficient, μ),
            ),
        ),
        T = OC.FieldBoundaryConditions(
            top = OC.FluxBoundaryCondition(
                T_surface_flux;
                discrete_form = true,
                parameters = (; J = Jᵀ, Jʷ, Jᴴ),
            ),
        ),
        S = OC.FieldBoundaryConditions(
            top = OC.FluxBoundaryCondition(
                S_surface_flux;
                discrete_form = true,
                parameters = (; J = Jˢ, Jʷ),
            ),
        ),
    )

    tracers = (:T, :S)
    tracer_advection = (; T = tracer_advection, S = tracer_advection)
    if hasclosure(closure, CATKEVerticalDiffusivity)
        tracer_advection = merge(tracer_advection, (; e = nothing))
    end

    equation_of_state = TEOS10EquationOfState(; reference_density)
    buoyancy = OC.SeawaterBuoyancy(;
        gravitational_acceleration = OC.defaults.gravitational_acceleration,
        equation_of_state,
    )

    ocean_model = OC.HydrostaticFreeSurfaceModel(
        grid;
        clock,
        buoyancy,
        closure,
        tracer_advection,
        momentum_advection,
        tracers,
        timestepper = :SplitRungeKutta3,
        free_surface,
        coriolis = OC.HydrostaticSphericalCoriolis(;
            rotation_rate = default_planet_rotation_rate(),
        ),
        forcing,
        boundary_conditions,
    )

    return OC.Simulation(ocean_model; Δt, stop_time)
end

"""
    ocean_surface_forcing(ocean)

The fields the coupler writes to force `ocean` at its surface:
- `u`, `v`: the explicit kinematic momentum fluxes [m² s⁻²], positive upward;
- `u_coefficient`, `v_coefficient`: the implicit coefficients λ [m s⁻¹] of the momentum
  fluxes, which add λ times the top-cell velocity;
- `T`, `S`: the temperature [°C m s⁻¹] and salinity [g kg⁻¹ m s⁻¹] fluxes, positive upward;
- `η`: the freshwater volume flux [m s⁻¹], positive into the ocean;
- `freshwater_heat_content`: the temperature carried by that freshwater [°C m s⁻¹];
- `shortwave`: the temperature flux of the shortwave absorbed below the surface [°C m s⁻¹],
  positive upward;
- `barotropic_potential`: the air pressure at the atmosphere's lowest level divided by the
  reference density [m² s⁻²].
"""
function ocean_surface_forcing(ocean)
    (; velocities, tracers, forcing) = ocean.model
    u_top = velocities.u.boundary_conditions.top.condition
    v_top = velocities.v.boundary_conditions.top.condition
    T_top = tracers.T.boundary_conditions.top.condition.parameters
    S_top = tracers.S.boundary_conditions.top.condition.parameters
    return (;
        u = u_top.explicit_flux,
        v = v_top.explicit_flux,
        u_coefficient = u_top.implicit_coefficient,
        v_coefficient = v_top.implicit_coefficient,
        T = T_top.J,
        S = S_top.J,
        η = S_top.Jʷ,
        freshwater_heat_content = T_top.Jᴴ,
        shortwave = forcing.T.surface_flux,
        barotropic_potential = forcing.u.potential,
    )
end
