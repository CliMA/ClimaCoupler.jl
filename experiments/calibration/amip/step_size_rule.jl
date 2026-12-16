import EnsembleKalmanProcesses as EKP
import LinearAlgebra
import Statistics

"""
    EffectiveEntriesController(effective_entries)

Like `EKP.DataMisfitController`, but uses `effective_entries` instead of the raw
observation count when choosing the step size (never terminates).

To prevent repeated bias across spatially correlated grid points from collapsing the
ensemble, we pair two steps:

1. Scale each covariance block by grid points divided by effective entries (during
   observation generation).
2. Scale the step size here by the total effective entries per iteration (accounting for
   minibatch size) rather than the raw grid point count.
"""
struct EffectiveEntriesController{FT <: AbstractFloat} <: EKP.LearningRateScheduler
    effective_entries::FT
end

function EKP.calculate_timestep!(
    ekp::EKP.EnsembleKalmanProcess,
    g::AbstractMatrix,
    Δt_new::Union{Nothing, AbstractFloat},
    scheduler::EffectiveEntriesController,
)
    isnothing(Δt_new) ||
        @info "EffectiveEntriesController chooses its own step, ignoring Δt_new = $Δt_new"
    diff = g .- reshape(EKP.get_obs(ekp), :, 1)
    X = EKP.lmul_obs_noise_cov_inv(ekp, diff)
    Φ = [LinearAlgebra.dot(diff[:, j], X[:, j]) / 2 for j in 1:size(g, 2)]
    m = scheduler.effective_entries
    Φ_mean = Statistics.mean(Φ)
    Φ_var = Statistics.var(Φ)
    Δt_mean = Φ_mean > 0 ? m / (2 * Φ_mean) : 1.0
    Δt_var = Φ_var > 0 ? sqrt(m / (2 * Φ_var)) : Δt_mean
    Δt = max(Δt_mean, Δt_var)
    push!(EKP.get_Δt(ekp), Δt)
    return nothing
end

"""
    effective_entries(observation, observables)

Total effective observation count across `observables`. Returns the raw length when all
observables are unscaled (`nothing`), and errors if an unscaled multi-entry observable is
mixed with scaled ones.
"""
function effective_entries(observation::EKP.Observation, observables::AbstractVector)
    samples = EKP.get_samples(observation)
    length(observables) == length(samples) ||
        error("$(length(observables)) observables for $(length(samples)) covariance blocks")
    all(o -> isnothing(o.effective_entries), observables) &&
        return Float64(length(EKP.get_obs(observation)))
    total = 0.0
    for (s, o) in zip(samples, observables)
        if isnothing(o.effective_entries)
            length(s) == 1 || error(
                "Multi-entry observable $(o.name) ($(length(s)) entries) must set effective_entries when mixed with scaled observables",
            )
            total += 1.0
        else
            total += Float64(o.effective_entries)
        end
    end
    return total
end
