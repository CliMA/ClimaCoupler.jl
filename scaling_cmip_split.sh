#!/bin/bash -l

# CMIP scaling run with the GPUs split by component: OCEAN_RANKS processes run the
# ocean, sea ice and exchange grid, the rest run the atmosphere and land
# (--ocean_ranks, see src/ComponentGroups.jl). One GPU per process.
#
#   sbatch scaling_cmip_split.sh                                  # 4 GPUs, 2 + 2
#   sbatch --export=ALL,OCEAN_RANKS=3 scaling_cmip_split.sh       # 1 atmosphere + 3 ocean
#   sbatch --ntasks=8 --export=ALL,OCEAN_RANKS=4 scaling_cmip_split.sh
#   sbatch --export=ALL,OCEAN_RANKS=0 scaling_cmip_split.sh       # no split, for comparison
#
# Options (pass with --export=ALL,NAME=value):
#   OCEAN_RANKS=2          processes for the ocean group (0 = every component everywhere);
#                          the atmosphere group gets the other SLURM_NTASKS - OCEAN_RANKS
#   CONFIG=config/scaling/cmip_he30_quarter_deg_orca.yml
#   T_END=2days            simulated time; the first two coupling steps compile and are
#                          not timed (2 days = 480 coupling steps at dt_cpl = 360 s)
#   NSYS=false             true profiles each rank with Nsight Systems instead
#                          (experiments/CMIP/profile_simulation.jl, PROFILE_STEPS steps)
#   PROFILE_STEPS=20       coupling steps captured when NSYS=true
#   GPU_BIND=closest       each process sees only its own GPU, with CPUs on its socket
#   SCALING_DEPOT          Julia depot to use (as in precompile_cmip.sh)
#
# Every job writes to its own directory, output/<job name>_<Slurm job ID>/, and
# artifacts/MANIFEST.txt records the job, the split, the GPUs and the commit.
#
#SBATCH --job-name=cmip_he30_quarter_split
#SBATCH --nodes=1
#SBATCH --ntasks=4
#SBATCH --gpus-per-task=1
#SBATCH --cpus-per-task=8
#SBATCH --hint=nomultithread
#SBATCH --gres-flags=enforce-binding
#SBATCH --mem=0
#SBATCH --time=3:00:00
#SBATCH --output=slurm-%x-%j.out
#SBATCH --error=slurm-%x-%j.err
#SBATCH --mail-type=END,FAIL
##SBATCH --mail-user=

# CPU layout: 8 physical cores per process (the node's share per GPU), one thread per
# core, on the socket of the process's GPU. With 4 logical CPUs the ocean task shared a
# core with the main thread and slowed every ocean step (jobs 285756 vs 285881).

set -euo pipefail
: "${SLURM_JOB_ID:?submit this script with sbatch}"

# Fill these in:
CLIMACOMMON_MODULEPATH=""   # directory holding the climacommon modulefiles
CLIMACOMMON_MODULE=""       # e.g. climacommon/<version>
if [ -z "$CLIMACOMMON_MODULEPATH" ] || [ -z "$CLIMACOMMON_MODULE" ]; then
    echo "ERROR: set CLIMACOMMON_MODULEPATH and CLIMACOMMON_MODULE at the top of $0" >&2
    exit 1
fi
export MODULEPATH="${CLIMACOMMON_MODULEPATH}:${MODULEPATH:-}"
module load "$CLIMACOMMON_MODULE"

export OPENBLAS_NUM_THREADS=1
export JULIA_MAX_NUM_PRECOMPILE_FILES=100
export SLURM_KILL_BAD_EXIT=1
if [ -n "${SCALING_DEPOT:-}" ]; then
    export JULIA_DEPOT_PATH="${SCALING_DEPOT}"
fi

OCEAN_RANKS="${OCEAN_RANKS:-2}"
CONFIG_FILE="${CONFIG:-config/scaling/cmip_he30_quarter_deg_orca.yml}"
T_END="${T_END:-2days}"
NSYS="${NSYS:-false}"
GPU_BIND="${GPU_BIND:-closest}"
NTASKS="${SLURM_NTASKS:?}"

if [ "$OCEAN_RANKS" -ge "$NTASKS" ]; then
    echo "ERROR: OCEAN_RANKS=${OCEAN_RANKS} leaves no process for the atmosphere (ntasks ${NTASKS})" >&2
    exit 1
fi
if [ ! -f "$CONFIG_FILE" ]; then
    echo "ERROR: no config file ${CONFIG_FILE}" >&2
    exit 1
fi

# ConservativeRegridding.jl comes from the local checkout next to this repository
export CONSERVATIVE_REGRIDDING_PATH="${CONSERVATIVE_REGRIDDING_PATH:-../ConservativeRegridding.jl}"
if [ ! -f "${CONSERVATIVE_REGRIDDING_PATH}/Project.toml" ]; then
    echo "ERROR: no ConservativeRegridding.jl checkout at ${CONSERVATIVE_REGRIDDING_PATH}" >&2
    exit 1
fi

# One output directory per job
JOB_ID="${SLURM_JOB_NAME}_${SLURM_JOB_ID}"
ART="output/${JOB_ID}/artifacts"
if [ -e "output/${JOB_ID}" ]; then
    echo "ERROR: output/${JOB_ID} already exists; refusing to mix runs" >&2
    exit 1
fi

# Precompile once, outside srun and without the MPI/CUDA ClimaComms variables
# (precompile workloads call `ClimaComms.context`; see precompile_cmip.sh)
unset CLIMACOMMS_CONTEXT CLIMACOMMS_DEVICE
julia --project=experiments/CMIP/ -e '
ENV["CLIMACOMMS_CONTEXT"] = "SINGLETON"
ENV["CLIMACOMMS_DEVICE"] = "CPU"
using Pkg
Pkg.instantiate(; verbose = true)
Pkg.precompile(; strict = true)
'

export CLIMACOMMS_CONTEXT="MPI"
export CLIMACOMMS_DEVICE="CUDA"

RUN_ARGS=(--config_file "$CONFIG_FILE" --job_id "$JOB_ID" --ocean_ranks "$OCEAN_RANKS")
if [ "$NSYS" = "true" ]; then
    export PROFILE_STEPS="${PROFILE_STEPS:-20}"
    mkdir -p "$ART"
    # nsys stores the full environment in each report; drop the data-download credentials
    SCRUB=()
    for v in $(compgen -e | grep -E '^ECCO_' || true); do
        SCRUB+=(-u "$v")
    done
    LAUNCH=(env "${SCRUB[@]}"
        nsys profile --force-overwrite=false --start-later=true --capture-range=cudaProfilerApi
        --kill=none --trace=nvtx,mpi,cuda,osrt --cuda-memory-usage=true
        --output="${ART}/report_rank%q{SLURM_PROCID}"
        julia --threads=3 --project=experiments/CMIP/ experiments/CMIP/profile_simulation.jl)
else
    RUN_ARGS+=(--t_end "$T_END")
    LAUNCH=(julia --threads=3 --project=experiments/CMIP/ experiments/CMIP/run_simulation.jl)
fi

# Ranks 0 .. NTASKS-OCEAN_RANKS-1 run the atmosphere and land, the rest the ocean and
# sea ice. --hint=nomultithread binds each process to whole cores (srun rejects
# --cpu-bind combined with --hint).
srun -K --gpu-bind="${GPU_BIND}" "${LAUNCH[@]}" "${RUN_ARGS[@]}"

# Record what ran where
mkdir -p "$ART"
MANIFEST="${ART}/MANIFEST.txt"
{
    echo "job_id:        ${SLURM_JOB_ID}"
    echo "job_name:      ${SLURM_JOB_NAME}"
    echo "output_dir:    output/${JOB_ID}"
    echo "node:          $(hostname)"
    echo "finished:      $(date -Is)"
    echo "config:        ${CONFIG_FILE}"
    echo "split:         $((NTASKS - OCEAN_RANKS)) atmosphere+land, ${OCEAN_RANKS} ocean+sea ice (ntasks ${NTASKS})"
    echo "flags:         T_END=${T_END}, NSYS=${NSYS}, GPU_BIND=${GPU_BIND}"
    echo "slurm_gpus:    ${SLURM_JOB_GPUS:-unknown}"
    echo "cpus_per_task: ${SLURM_CPUS_PER_TASK:-unknown}"
    echo "git_commit:    $(git rev-parse HEAD 2>/dev/null || echo unknown)$(git diff --quiet 2>/dev/null || echo ' (dirty)')"
    echo "gpus by rank:"
    srun -K --gpu-bind="${GPU_BIND}" bash -c \
        'echo "  rank ${SLURM_PROCID}: CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset} $(nvidia-smi --query-gpu=pci.bus_id,name --format=csv,noheader | tr "\n" " ")"' |
        sort -t: -k1,1V
} > "$MANIFEST"
cat "$MANIFEST"

if [ "$NSYS" != "true" ]; then
    for f in sypd.txt walltime_per_step.txt max_rss_gib.txt; do
        echo "${f}: $(cat "${ART}/${f}")"
    done
fi
