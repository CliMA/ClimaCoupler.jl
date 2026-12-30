"""
    ClimaCouplerCalibrationMakieExt

The plots of each iteration of a calibration with `CalibrationTools`. They are not in
`ClimaCouplerCalibrationExt`, so that the workers that run the members do not load Makie.

This extension is loaded when CairoMakie, ClimaCalibrate, EnsembleKalmanProcesses, and
GeoMakie are loaded with either `import` or `using`.
"""
module ClimaCouplerCalibrationMakieExt

import CairoMakie
import ClimaAnalysis
import ClimaCalibrate
import ClimaCoupler
import ClimaCoupler: CalibrationTools
import EnsembleKalmanProcesses as EKP
import GeoMakie

include("ClimaCouplerCalibrationMakieExt/plots.jl")

end
