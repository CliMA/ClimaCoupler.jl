# Performance Tips

## A note on initialization and precompilation time

Because ClimaCoupler.jl depends on a large number of packages, precompilation can take
a very long time the first time a simulation is run, or any time packages need to be
precompiled. For CMIP simulations in particular, which load additional heavy dependencies,
this can take **up to 40 minutes**. Subsequent runs reuse the precompiled cache and start much faster.

The suggestions in this page aim to reduce this initialization time, as
well as reducing runtime.

## Reusing compiled code

Most of the time between the start of a run and its first coupling step goes into compiling
the model, and every launch compiles it again. With the option `reuse_compiled_code`, you
give the compiled code a name. The first launch with this name saves the code, and later
launches load it.

```bash
julia --project=experiments/AMIP experiments/AMIP/run_simulation.jl \
    --config_file config/amip_configs/amip.yml --reuse_compiled_code my_amip
```

Use this same command for every launch. There is no other step before a simulation. You can
also write `reuse_compiled_code: "my_amip"` in the configuration file.

**What you see.** The first launch prints `Compiling the code "my_amip" in a second Julia
process and saving it`. When the code is saved, the run starts. Saving takes longer than an
ordinary start. Later launches skip most of the compilation and print

```
┌ Info: Using the compiled code "my_amip", saved with /home/me/ClimaCoupler.jl/config/amip_configs/amip.yml on 2026-12-23 17:04. This launch only compiles what that run didn't need. [...]
```

If several launches with the same name start at the same time, the first one saves the code
and the others compile as usual. Nothing is damaged.

**When it pays off.** Use it if you launch the same model more than a few times without
editing its code or updating packages in between.

### What the saved code depends on

A change of the configuration is fine, see "One name for several configurations" below.
After one of the following changes, a launch can't use the saved code. It prints a warning
and compiles as usual, until you save the code again.

- You edited ClimaCoupler or one of its packages, even if you undid the edit.
- You updated a package, or added one with `Pkg.develop`.
- You use another version of Julia, other options of Julia such as `--check-bounds=yes`, or
  another kind of machine.

Each copy of the repository has its own saved code, also two git worktrees with the same
source. AMIP and CMIP, and CPU and GPU, are saved separately as well. The option works on
one GPU, with any number of Julia threads, or on one CPU thread. Runs with MPI or with
several CPU threads can't use it.

If you work with many copies of the repository, Julia can delete a file that the saved code
needs, although you changed nothing. By default, it only keeps the 10 most recently used
compiled files of each package. To keep more, add this line to your `~/.bashrc`.

```bash
export JULIA_MAX_NUM_PRECOMPILE_FILES=30
```

Every Julia session needs this setting, because a session without it can still delete a
file. More files need more disk space in `~/.julia`.

### One name for several configurations

Different configurations can share a name. The saved code comes from one run, the first one
with this name or the one that you gave to `save_compiled_code`. It doesn't have to be from
exactly the configuration that you launch. A launch loads the code that fits, compiles the
rest each time, and gives the same results as without the option.

How much fits depends on the change. For example, restarts and runs with other dates or
parameters load nearly everything, while another number of vertical levels compiles much of
the atmosphere again. With another land model or microphysics scheme, a run still loads most
of its code. With a very different atmosphere setup, the saved code still helps, but much
more is compiled at every launch. If you launch such a run often, give it its own name.

### In a Julia session

Write the name in the configuration file, start `julia --project=experiments/AMIP` in the
top folder of the repository, and call `reuse_compiled_code` before you set up the
simulation.

```julia
using Revise # only if you edit code, and always before the model
include("experiments/AMIP/code_loading.jl")
include("experiments/reuse_compiled_code.jl")

config_file = "config/amip_configs/amip.yml"
reuse_compiled_code(config_file)
cs = CoupledSimulation(config_file)
step!(cs) # or run!(cs) for the whole simulation
```

### Editing code

This section is only about edits of the source. A change of the configuration doesn't need
any of it.

After an edit of ClimaCoupler, or of a component such as ClimaAtmos or ClimaLand that you
added with `Pkg.develop`, a new Julia session can't use the saved code. So keep one session
open while you edit, and let [Revise](https://timholy.github.io/Revise.jl) pick up the
changes. Start it with the lines above. After an edit, run the last two lines again. Julia
only compiles what depends on the edit. For most functions that is little, but for a basic
function of ClimaCore it is almost everything.

- `Pkg.develop` changes the path of a package, so save the code once more after it.
- When you are done editing and plan more than a few launches, call
  `save_compiled_code(config_file)`.
- If you start a new session after each edit, leave the option off.

### Saving the code without a run

The function `save_compiled_code` saves the code for a configuration file and doesn't start
a run. If there is code with the same name, it is replaced. Most runs don't need this
function. Call it in these cases.

- **Before an ensemble or many jobs**, so that all of them can use the code.
- **When launches can't use the saved code anymore**, and you plan more than a few launches.
  A launch never replaces saved code.
- **When launches still compile for minutes.** The line `Set up CoupledSimulation (...,
  compile ...)` shows the time. This happens if the configuration has changed a lot since
  the code was saved.

```bash
julia --project=experiments/AMIP -e 'include("experiments/reuse_compiled_code.jl");
    save_compiled_code("config/amip_configs/amip.yml")' -- --reuse_compiled_code my_amip
```

If the configuration file contains the name, leave out the part after `--`, or make the same
two calls in a Julia session. Every launch prints this command with its own paths and name,
ready to copy. Start it with the same options of Julia as your runs. On a cluster, call it
in a job on the same kind of machine as the runs, with roughly 25 GB of memory. Runs can use
the old code until the new code is complete. If the function fails, the old code is still
there.

### If it doesn't work

The run then compiles as usual, as if the option was not set. The launch prints `The
compiled code "my_amip" can't be used` and a reason.

| Reason | What to do |
|:--- |:--- |
| The model code, a package, or an option of Julia is not the same | Nothing for a few runs. For many runs, save the code again. Julia's own reason is in parentheses. If you changed nothing, see the hint for many copies of the repository above. |
| The code could not be saved | Look for the error above the message. An error of the model also stops an ordinary run. Fix it, and save the code again. With `Method overwriting is not permitted`, a package can't be compiled ahead of time. The warning before it names the package. Another version of this package may work. |
| It isn't complete | Another launch is saving it, or was stopped while it did. If no launch is saving it, save the code again. |

### Good to know

- The saved code is in `experiments/AMIP/compiled_code` or `experiments/CMIP/compiled_code`,
  in one folder of a few GB for each name and device. Git ignores it.
- Code that first runs after the saved steps is compiled during the simulation. If that
  takes long, increase `compiled_code_steps` (10 by default) and save the code again.

## CPU vs GPU performance

CliMA models are primarily tuned for best performance on GPUs, but all simulation types
can run on CPU. The right choice depends on the simulation type:

- **Slabplanet and AMIP** are feasible on CPU and are commonly used for development and
  testing on a laptop or single workstation node.
- **CMIP** is prohibitively slow on CPU due to the combined cost of all the component
  models. While it is technically possible to run on CPU, we strongly recommend using a GPU.

The compute device is controlled by the `device` configuration option. See [Input](@ref)
for details.

### Reference performance numbers

The numbers below were last updated **6 March 2026** and they come from the
buildkite longrun and regular CI pipelines. The turbulence convection (TC)
scheme used in the atmosphere is noted as it has a strong impact on performance.
All runs use 0-moment microphysics, which also greatly affects performance.

| Configuration | Hardware                       | Resolution                                            | SYPD  | TC scheme       | Source                      |
|---------------|--------------------------------|-------------------------------------------------------|-------|-----------------|-----------------------------|
| Slabplanet    | 1 CPU (1 core, Intel Ice Lake) | ~2.8° / h_elem = 8                                    | 0.034 | ED only         | longrun                     |
| AMIP          | 1 CPU (1 core, Intel Ice Lake) | ~3.8° / h_elem = 6                                    | 0.276 | vert. diff only | Float64 + hourly checkpoint |
| AMIP          | 1 GPU (A100)                   | ~1.4° / h_elem = 16                                   | 1.996 | ED only         | longrun                     |
| CMIP          | 1 GPU (A100)                   | ~1.4° / h_elem = 16 (atmos/land), ~1° (ocean/sea ice) | 1.017 | ED only         | longrun                     |

!!! note
    SYPD (simulated years per day) is the standard metric for climate model throughput.
    Higher is better. Resolution is given as approximate grid spacing at the equator.

## Compiler optimization flags

Because `CoupledSimulation` is a complex data structure that contains many component
models and their associated caches, constructing and initializing it can take significant
time. Much of this is spent on Julia's just-ahead-of-time compilation — for background
on how Julia precompilation works, see the
[Julia precompilation tutorial](https://julialang.org/blog/2021/01/precompile_tutorial/).

Julia's `-O` flag controls the compiler optimization level (default: `2`). It accepts
values `0`, `1`, `2`, and `3`, where higher values allow more aggressive specialization
during compilation.

**For very short runs (≤15 coupling steps)**, passing `-O0` is recommended. At this
scale the overall runtime is dominated by compilation time, and reducing the optimization
level significantly shortens the startup cost. This is useful when iterating quickly
on initialization logic or debugging:

```bash
julia -O0 --project=experiments/AMIP experiments/AMIP/run_simulation.jl
```

**For longer runs**, the default optimization level (`-O2`) is recommended, as the
compilation overhead becomes negligible relative to the simulation runtime and the
generated code runs faster.
