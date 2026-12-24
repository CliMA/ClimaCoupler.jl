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

You can also write `reuse_compiled_code: "my_amip"` in the configuration file.

**What you see.** The first launch prints `Compiling the code "my_amip" in a second Julia
process and saving it`. When the code is saved, the run starts. Later launches print

```
┌ Info: Using the compiled code "my_amip", saved with /home/me/ClimaCoupler.jl/config/amip_configs/amip.yml on 2026-12-23 17:04. This launch only compiles what that run didn't need. [...]
```

The first launch takes up to three times as long as usual until the first coupling step ends.
Later launches are much faster. For the AMIP configuration
`config/longrun_configs/amip_progedmf_1m_land.yml` on an A100 GPU, the first coupling step ends
1.5 minutes after the start instead of 17. For an AMIP run with `h_elem = 4` on one CPU core, it
ends after 2 minutes instead of 11.

**Is this for me?**

- Yes, if you launch the same model at least four times without editing its code or updating
  packages in between. Restarts, other dates, other parameters, and other output directories
  are fine, because a launch only compiles what these changes affect.
- No, for a single run, or if you edit code between launches. After an edit, a launch says
  that it can't use the saved code and compiles as usual.

### Saving the code before a run, or again

A launch only saves code if there is none with this name. It never replaces saved code by
itself. The function `save_compiled_code` does both. It saves the code for a configuration
file without starting the run, and replaces what was saved under the same name. Call it from
the top folder of the repository.

```bash
julia --project=experiments/AMIP -e 'include("experiments/reuse_compiled_code.jl");
    save_compiled_code("config/amip_configs/amip.yml")' -- --reuse_compiled_code my_amip
```

If the configuration file contains the name, leave out the part after `--`. In a Julia session
that has loaded `experiments/AMIP/code_loading.jl`, the same two calls work. Every launch
prints this command with its own paths and name, ready to copy. If you start your runs with
other options of Julia, such as `--check-bounds=yes`, start this command with the same ones.

Call the function in these cases.

- **Before an ensemble or many jobs.** If they start before the code is saved, the first one
  saves it and the others compile as usual.
- **When launches can't use the saved code anymore**, because you edited the model or updated a
  package, and you plan at least four more launches.
- **When launches still compile for minutes.** The line `Set up CoupledSimulation (...,
  compile ...)` shows the time. This happens if the configuration has changed a lot since the
  code was saved.

On a cluster, call it in a job on the same kind of machine as the runs, with at least 25 GB of
memory. The code for a GPU and the code for a CPU are saved separately. The old code stays
until the new code is complete. So you can call the function while other runs use the old
code, and if it fails, the old code is still there.

### One name for several configurations

Any run in the same checkout can use a name, as long as the environment (AMIP or CMIP) and the
device are the same. The code comes from one run, the first one with this name or the one that
you gave to `save_compiled_code`. Another configuration under this name gives the same results
as without the option. It loads what both have in common and compiles the rest at every launch.

Runs that differ in dates or parameters have most of the code in common. For a run with other
component models or another atmosphere setup, use another name.

### If it doesn't work

None of these cases stops a run. It compiles as usual, as if the option was not set.

| The launch prints | What to do |
|:--- |:--- |
| The compiled code can't be used, because the model code, a package, or an option of Julia changed | Nothing for a few runs. For many runs, save the code again. Julia's own reason is in parentheses. An edit that you undo still counts as a change. |
| The compiled code could not be saved | Look for the error above the message. An error of the model also stops an ordinary run. Fix it, and save the code again. |
| The compiled code isn't complete | Another launch is saving it, or was stopped while it did. If no launch is saving it, save the code again. |
| Compiled code can only be reused on one GPU or one CPU thread | Runs with MPI or with several CPU threads can't use this option. |

### Good to know

- The saved code is in `experiments/AMIP/compiled_code` or `experiments/CMIP/compiled_code`,
  in one folder of 1 to 3 GB for each name and device. Git ignores it.
- Code that first runs after the saved steps is compiled during the simulation. If that
  takes long, increase `compiled_code_steps` (10 by default) and save the code again.
- With [Revise](https://timholy.github.io/Revise.jl), load Revise first, as usual. The saved
  code makes the start of the session faster, and an edit during the session only compiles
  what depends on it. The next session after an edit compiles everything again, so this
  helps most if you keep a session open.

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
