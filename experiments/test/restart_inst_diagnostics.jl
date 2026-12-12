# This test checks the first instantaneous diagnostic records of a restarted
# AMIP simulation. Instantaneous atmosphere diagnostics are written every 360 s.
#
# - The reference simulation runs four steps (t = 0 to 720 s).
# - A second simulation runs two steps (to 360 s) and checkpoints; it is then
#   restarted from that checkpoint and run to 720 s.
#
# The diagnostics handlers of the restarted simulation are constructed before
# the checkpoint is restored, so their first records (t = 360 s) are rewritten
# by `SimOutput.refresh_restart_diagnostics!`. The rewritten record must equal,
# bit for bit, the record written at 360 s by the run that wrote the checkpoint.
# Against the uninterrupted reference, the restarted records agree to the
# tolerance of the restart test (`compare_amip.jl`: 100 eps relative), as
# restarts reproduce the state only to that tolerance.

import ClimaComms
ClimaComms.@import_required_backends
import ClimaUtilities.OutputPathGenerator: maybe_wait_filesystem
import NCDatasets
using Test

include("../AMIP/code_loading.jl")

comms_ctx = ClimaComms.context()
ClimaComms.init(comms_ctx)
tmpdir = ClimaComms.iamroot(comms_ctx) ? mktempdir(pwd()) : ""
tmpdir = ClimaComms.bcast(comms_ctx, tmpdir)
maybe_wait_filesystem(comms_ctx, tmpdir)

config_dict = Input.get_coupler_config_dict(joinpath(@__DIR__, "amip_test.yml"))
config_dict["dt"] = "180secs"
config_dict["dt_cpl"] = "180secs"
config_dict["dt_rad"] = "180secs"
config_dict["checkpoint_dt"] = "360secs"
config_dict["coupler_output_dir"] = tmpdir
config_dict["output_default_diagnostics"] = false
config_dict["extra_atmos_diagnostics"] = [
    Dict(
        "short_name" => ["ta", "hus", "ua"],
        "period" => "360secs",
        "reduction_time" => "inst",
    ),
]

reference = deepcopy(config_dict)
reference["t_end"] = "720secs"
reference["job_id"] = "inst_reference"
cs_reference = setup_and_run(reference)

restarted = deepcopy(config_dict)
restarted["t_end"] = "360secs"
restarted["job_id"] = "inst_restarted"
cs_first = setup_and_run(restarted)
restarted["t_end"] = "720secs"
restarted["detect_restart_files"] = true
cs_restarted = setup_and_run(restarted)

"""
    inst_records(atmos_output_dir, short_name)

Return `(times, values)` of the instantaneous diagnostic `short_name` written
in `atmos_output_dir`.
"""
function inst_records(atmos_output_dir, short_name)
    files = filter(readdir(atmos_output_dir)) do file
        startswith(file, "$(short_name)_") && occursin("inst", file) && endswith(file, ".nc")
    end
    length(files) == 1 || error("Expected one $short_name inst file, found $files")
    return NCDatasets.NCDataset(joinpath(atmos_output_dir, only(files))) do nc
        (Array(nc["time"].var), Array(nc[short_name].var))
    end
end

relerr(a, b) = maximum(abs.(a .- b)) / maximum(abs.(b))

# NetCDFWriter writes and closes files on the root rank only.
if ClimaComms.iamroot(comms_ctx)
    @testset "Restarted first instantaneous records" begin
        @test float(cs_restarted.tspan[1]) == 360
        for short_name in ("ta", "hus", "ua")
            t_ref, v_ref = inst_records(cs_reference.dir_paths.atmos_output_dir, short_name)
            t_1st, v_1st = inst_records(cs_first.dir_paths.atmos_output_dir, short_name)
            t_rst, v_rst = inst_records(cs_restarted.dir_paths.atmos_output_dir, short_name)
            @test t_ref == [0, 360, 720]
            @test t_1st == [0, 360]
            @test t_rst == [360, 720]
            # Time is the first dimension.
            c = ntuple(_ -> Colon(), ndims(v_ref) - 1)
            @info "$short_name record errors" rst1_vs_checkpoint_run =
                relerr(v_rst[1, c...], v_1st[2, c...]) rst1_vs_initial =
                relerr(v_rst[1, c...], v_1st[1, c...]) rst1_vs_reference =
                relerr(v_rst[1, c...], v_ref[2, c...]) rst2_vs_reference =
                relerr(v_rst[2, c...], v_ref[3, c...])
            # Record 1 of the restart equals the 360 s state bit for bit.
            @test v_rst[1, c...] == v_1st[2, c...]
            @test v_rst[1, c...] != v_1st[1, c...]
            # Continuation matches the uninterrupted run to restart tolerance.
            @test relerr(v_rst[1, c...], v_ref[2, c...]) <= 100eps(eltype(v_ref))
            @test relerr(v_rst[2, c...], v_ref[3, c...]) <= 100eps(eltype(v_ref))
        end
    end
end
ClimaComms.barrier(comms_ctx)
