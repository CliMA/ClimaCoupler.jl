#=
## Logging
When Julia 1.10+ is used interactively, stacktraces contain reduced type information to make them shorter.
Given that ClimaCore objects are heavily parametrized, non-abbreviated stacktraces are hard to read,
so we force abbreviated stacktraces even in non-interactive runs.
(See also `Base.type_limited_string_from_context()`)
=#

redirect_stderr(IOContext(stderr, :stacktrace_types_limited => Ref(true)))

#=
## Package Loading
Import all packages needed to run CMIP coupled simulations.
This file can be included from the REPL to load everything needed
to set up and run a simulation interactively.
=#

using ClimaCoupler

# Trigger ClimaCouplerMakieExt
using CairoMakie, GeoMakie, Makie, Poppler_jll, Printf

# Trigger ClimaCouplerCMIPExt
import Oceananigans, ClimaSeaIce, KernelAbstractions, ConservativeRegridding, Adapt

# Trigger ClimaCouplerClimaLandExt
import ClimaLand

# Trigger ClimaCouplerClimaAtmosExt
import ClimaAtmos

import ClimaComms
ClimaComms.@import_required_backends

#=
## MPI Thread Support
Oceananigans and `step_concurrently` call MPI from several threads, which needs
`MPI_THREAD_MULTIPLE`; `ClimaComms.init` would use `:serialized`, so MPI and the
root-only logger are initialized here first.
=#
import MPI
let comms_ctx = ClimaComms.context()
    if comms_ctx isa ClimaComms.MPICommsContext && !MPI.Initialized()
        MPI.Init(threadlevel = :multiple)
        Base.CoreLogging.global_logger(ClimaComms.OnlyRootLogger(comms_ctx))
    end
end
