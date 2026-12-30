# ClimaCoupler Calibration Experiments

The `amip` experiment calibrates parameters of the coupled AMIP model against
satellite observations. Each calibration is a script that builds one
`CalibrationTools.CalibrateConfig`, which holds the whole experiment: the model YAML file,
the loss fields, the dates, the priors, and the run settings. The loss fields are one
`CalibrationTools.Observable` each:

```julia
observables = [
    CalibrationTools.Observable(
        name = "swcre",
        reduce = CalibrationTools.seasonal_average ∘ CalibrationTools.zonal_average,
        model_error_fraction = 0.3,
    ),
    CalibrationTools.Observable(
        name = "rtmt",
        reduce = CalibrationTools.seasonal_average ∘ CalibrationTools.global_mean,
        noise_sd = 0.2,
    ),
]
```

`reduce` maps an `OutputVar` to an `OutputVar` on each `[start, stop)` window of the
observations and model output (`CalibrationTools.reduce_window`). See the `Observable`
and `CalibrateConfig` docstrings for error scales, `effective_entries`, and date windows.

To calibrate on a new field, add its observation loader to `default_data_loader` and, if
needed, a `model_var` method in `src/CalibrationTools.jl`.

`config_file` can be the YAML file of a model as it is: `config_overrides` replaces its
settings in every member, such as the diagnostics that the observables need.

## Calibrations

- `year2010_rsut_rlut_pr.jl`: one-year calibration on rsut, rlut, and pr
  (Dec 2009 to Nov 2010, 1 month spinup, covariance over Dec 2000 to Nov 2023) split into
  global mean, annual pattern, and seasonal cycle with `effective_entries = 29` each, and
  on global-mean net TOA radiation (`rtmt`), also with `effective_entries = 29`.
- `year2010_zcoarse.jl`: the same loss for the coarse z atmosphere of
  `config/longrun_configs/amip_progedmf_1m_zcoarse.yml` (Mar 2010 to Feb 2011, 2 month
  spinup).
- `son2010_simple_atmos.jl`: SON 2010 calibration of `simple_atmos` on zonal-mean cloud
  radiative effects and global-mean net TOA radiation.
- `pipeline_test.jl`: single-iteration CPU test of the pipeline on October 2010 `ta` and
  `hur`, with emulated diagnostics.

## Running a calibration

Run the script of the calibration:

```bash
julia --project=experiments/AMIP experiments/calibration/amip/year2010_rsut_rlut_pr.jl
```

Run this way, it ends with the three steps of a calibration, from `CalibrationTools`:

```julia
CalibrationTools.generate_observations(config)
CalibrationTools.add_workers(config)
CalibrationTools.calibrate(config)
```

`generate_observations` saves the observations to `config.output_dir`, unless they are
there already. `add_workers` starts one worker with a GPU per member, and its keyword
arguments go to `ClimaCalibrate.add_workers`: call it once for each kind of worker, such as
each type of GPU.
`calibrate` runs the iterations, and resumes a calibration that stopped. These functions
are in an extension of ClimaCoupler, so each script first imports ClimaAtmos,
ClimaCalibrate, and EnsembleKalmanProcesses. It also imports CairoMakie and GeoMakie for the
plots of each iteration.

`include` a script to build its `config` without running the steps, for example to add
other workers or to analyze a calibration in the REPL.
