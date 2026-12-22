# ClimaCoupler Calibration Experiments

The `amip` experiment calibrates parameters of the coupled AMIP model against
satellite observations. A config file builds one `CalibrationTools.CalibrateConfig` named
`CALIBRATE_CONFIG`, which holds the whole experiment: the model YAML file, the loss fields,
the dates, the priors, and the run settings. The loss fields are one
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

## Configs:

- `year2010_rsut_rlut_pr.jl`: default. One-year calibration on rsut, rlut, and pr
  (Dec 2009 to Nov 2010, 1 month spinup, covariance over Dec 2000 to Nov 2023) split into
  global mean, annual pattern, and seasonal cycle with `effective_entries = 29` each.
- `pipeline_test.jl`: single-iteration CPU smoke test on October 2010 `ta` and `hur`
  (enable with `TEST_CALIBRATION=1`).

Set `CALIBRATION_CONFIG` to run another config file.

## Running a calibration

### Generate observations

Before running a calibration, you need to generate the observations with:


```bash
julia --project=experiments/AMIP experiments/calibration/amip/generate_observations.jl
```

### Run calibration

Then, you can run the calibration with

```bash
julia --project=experiments/AMIP experiments/calibration/amip/run_calibration.jl
```
