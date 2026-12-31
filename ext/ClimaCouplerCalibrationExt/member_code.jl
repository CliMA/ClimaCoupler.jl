# The code of a calibration member: the coupler with its atmosphere and land extensions,
# this extension, and the ClimaComms backend of the device. Every process that runs members
# includes this file. It is not part of the extension because precompiled modules cannot
# overwrite methods of other packages.
import ClimaCoupler
import ClimaAtmos
import ClimaLand
import ClimaCalibrate
import EnsembleKalmanProcesses
import ClimaComms
ClimaComms.@import_required_backends

# Memory-mapped files cause bus errors on Lustre file systems, so JLD2 reads files as
# streams
import JLD2
JLD2.default_iotype() = IOStream
