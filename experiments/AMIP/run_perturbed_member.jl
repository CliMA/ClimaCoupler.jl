# # Initial-condition ensemble member driver
#
# Runs one member of an initial-condition ensemble. Identical to `run_simulation.jl`
# except that, before time stepping, the atmospheric temperature is perturbed by a
# small random relative amount: T -> T * (1 + ε * r), with r ~ U(-1, 1) drawn
# independently at every grid point from an RNG seeded by the member index.
#
# Usage (one process per member):
#   julia --project=experiments/AMIP experiments/AMIP/run_perturbed_member.jl \
#       --config_file config/nightly_configs/amip_coarse_progedmf_1m_land.yml \
#       --job_id amip_coarse_progedmf_1m_land_mem03 \
#       --member 3 [--ic_rel_perturbation 1e-6]
#
# Member 0 is left unperturbed (the control). Each member needs its own `--job_id`
# so that output and checkpoint directories do not collide.
#
# The perturbation is applied only on a fresh start, not on restart from a checkpoint.

include("code_loading.jl")

import Random
import Thermodynamics as TD
import ClimaCore as CC

# Pull our two extra flags out of ARGS before ClimaCoupler's parser sees them,
# because ClimaCoupler's parser rejects unknown arguments.
function pop_arg!(args, name, T, default)
    i = findfirst(==(name), args)
    isnothing(i) && return default
    val = parse(T, args[i + 1])
    deleteat!(args, i:(i + 1))
    return val
end
member = pop_arg!(ARGS, "--member", Int, 0)
ε = pop_arg!(ARGS, "--ic_rel_perturbation", Float64, 1e-6)

config_file = Input.parse_commandline(Input.argparse_settings())["config_file"]
config_dict = Input.get_coupler_config_dict(config_file)

# Detect whether this run will restart from a checkpoint. If it does, the
# perturbed state is already in the checkpoint, so it must not be perturbed again.
t_start_orig = config_dict["t_start"]
Input.update_t_start_for_restarts!(config_dict)
restarting = config_dict["t_start"] != t_start_orig

cs = CoupledSimulation(config_dict)

"""
    perturb_temperature!(atmos_sim, thermo_params, ε, member)

Add δ(ρe_tot) = ρ c_vd T ε r to the grid-mean total energy, which is the change in
ρe_tot from changing T by T ε r at fixed ρ, q, and velocity (using c_vd in place of
the moist c_vm; the difference does not matter for seeding an ensemble).
The noise is drawn on the CPU from `Xoshiro(member)` and copied to the device, so it
is reproducible and independent of the global RNG that ClimaCoupler seeds.
"""
function perturb_temperature!(atmos_sim, thermo_params, ε, member)
    integrator = atmos_sim.integrator
    Y = integrator.u
    p = integrator.p
    FT = eltype(Y)

    # Make sure the cached temperature matches the current state.
    ClimaAtmos.set_precomputed_quantities!(Y, p, integrator.t)
    ᶜT = p.precomputed.ᶜT

    rng = Random.Xoshiro(member)
    noise = similar(Y.c.ρ)
    noise_parent = parent(noise)
    copyto!(noise_parent, FT(2) .* rand(rng, FT, size(noise_parent)) .- FT(1))

    cv_d = FT(TD.Parameters.cv_d(thermo_params))
    @. Y.c.ρe_tot += Y.c.ρ * cv_d * ᶜT * FT(ε) * noise

    # Refresh the cache so the first coupler exchange sees the perturbed state.
    ClimaAtmos.set_precomputed_quantities!(Y, p, integrator.t)
    return nothing
end

if member != 0 && !restarting
    @info "Perturbing atmospheric temperature: member = $member, relative ε = $ε"
    perturb_temperature!(cs.model_sims.atmos_sim, cs.thermo_params, ε, member)
elseif restarting
    @info "Restarting from checkpoint; initial-condition perturbation not reapplied"
else
    @info "Member 0: control run, no perturbation"
end

run!(cs)

postprocess(
    cs;
    conservation_softfail = config_dict["conservation_softfail"],
    rmse_check = config_dict["rmse_check"],
)
