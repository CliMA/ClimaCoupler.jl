"""
    ClimaCouplerCalibrationExt

The pipeline of a calibration with `CalibrationTools`: generating the observations, running
the members of each iteration, and comparing their output with the observations. The plots
of each iteration are in `ClimaCouplerCalibrationMakieExt`.

This extension is loaded when ClimaAtmos, ClimaCalibrate, and EnsembleKalmanProcesses are
loaded with either `import` or `using`.
"""
module ClimaCouplerCalibrationExt

import Dates
import LinearAlgebra
import Random
import Statistics

import ClimaAnalysis
import ClimaAtmos
import ClimaCalibrate
import ClimaCalibrate: EnsembleBuilder, ObservationRecipe, SampleBuilder
import ClimaCalibrate.Checker: SequentialIndicesChecker
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import EnsembleKalmanProcesses as EKP
import JLD2
import YAML

include("ClimaCouplerCalibrationExt/observations.jl")
include("ClimaCouplerCalibrationExt/step_size_rule.jl")
include("ClimaCouplerCalibrationExt/model_interface.jl")
include("ClimaCouplerCalibrationExt/calibrate.jl")

end
