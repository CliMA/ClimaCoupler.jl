using Test
import ClimaCoupler: Interfacer, SimOutput
import ArgParse
import ClimaComms
ClimaComms.@import_required_backends
import ClimaCore as CC
import ClimaDiagnostics as CD
import Dates
import NCDatasets

@testset "get_reduction" begin
    @test isnothing(SimOutput.get_reduction(Val(:instantaneous)))
    @test SimOutput.get_reduction(Val(:average)) == (+)
    @test SimOutput.get_reduction(Val(:max)) == max
    @test SimOutput.get_reduction(Val(:min)) == min
    @test_throws ErrorException SimOutput.get_reduction(Val(:not_a_reduction))
end

@testset "get_benchmark_args" begin
    # Test with empty ARGS (should use defaults)
    # We need to temporarily set ARGS
    old_args = ARGS
    try
        empty!(ARGS)
        push!(ARGS, "--job_id_coupled", "test_coupled")
        args = SimOutput.get_benchmark_args()
        @test args["job_id_coupled"] == "test_coupled"
        @test isnothing(args["job_id_atmos"])
        @test args["coupler_output_dir"] == "output"
    finally
        empty!(ARGS)
        append!(ARGS, old_args)
    end
end

@testset "get_run_info" begin
    test_output_dir = mktempdir()
    parsed_args = Dict(
        "job_id_coupled" => "test_coupled",
        "job_id_atmos" => "test_atmos",
        "job_id_coupled_io" => "test_coupled_io",
        "job_id_atmos_progedmf" => "test_atmos_progedmf",
        "job_id_coupled_progedmf_coarse" => "test_coarse",
        "job_id_coupled_progedmf_fine" => "test_fine",
        "coupler_output_dir" => test_output_dir,
    )

    # Test each run type
    for (run_type, expected_job_id) in [
        ("coupled", "test_coupled"),
        ("atmos", "test_atmos"),
        ("coupled_io", "test_coupled_io"),
        ("atmos_progedmf", "test_atmos_progedmf"),
        ("coupled_progedmf_coarse", "test_coarse"),
        ("coupled_progedmf_fine", "test_fine"),
    ]
        job_id, artifacts_dir = SimOutput.get_run_info(parsed_args, run_type)
        @test job_id == expected_job_id
        @test artifacts_dir == joinpath(test_output_dir, expected_job_id, "artifacts")
    end

    # Test invalid run type
    @test_throws ErrorException SimOutput.get_run_info(parsed_args, "invalid_type")

    # Test missing job_id
    parsed_args_no_job =
        Dict("job_id_coupled" => nothing, "coupler_output_dir" => test_output_dir)
    @test_throws ErrorException SimOutput.get_run_info(parsed_args_no_job, "coupled")
end

@testset "append_table_data" begin
    # Create a temporary directory with sypd.txt
    test_dir = mktempdir()
    artifacts_dir = joinpath(test_dir, "artifacts")
    mkpath(artifacts_dir)

    # Write test SYPD value
    sypd_value = 123.456789
    open(joinpath(artifacts_dir, "sypd.txt"), "w") do f
        println(f, sypd_value)
    end

    # Test appending data
    initial_data = [
        ["Column1" "Column2" "Column3"]
        ["" "" ""]
    ]
    setup_id = "Test Setup"
    job_id = "test_job"

    result = SimOutput.append_table_data(initial_data, setup_id, job_id, artifacts_dir)

    @test size(result) == (4, 3) # 4 rows, 3 columns
    @test result[1, :] == ["Column1", "Column2", "Column3"]
    @test result[3, :] == [setup_id, "job ID:", job_id]
    @test result[:, 1] == ["Column1", "", "Test Setup", ""]
    @test result[4, 2] == "SYPD:"
    @test result[4, 3] == round(sypd_value, digits = 4)
end

@testset "diagnostics_setup schedules huss" begin
    FT = Float64
    space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = FT(6.371e6),
        n_quad_points = 2,
        h_elem = 2,
    )
    start_date = Dates.DateTime(2010, 1, 1)

    fields = Interfacer.init_coupler_fields(FT, Interfacer.default_coupler_fields(), space)
    fields.q_2m .= FT(0.012)
    handler =
        SimOutput.diagnostics_setup(fields, mktempdir(), start_date, 0.0, "1days", 360.0)
    names = [d.variable.short_name for d in handler.scheduled_diagnostics]
    @test "huss" in names
    huss = only(filter(d -> d.variable.short_name == "huss", handler.scheduled_diagnostics))
    out = huss.variable.compute!(nothing, fields, nothing, 0.0)
    @test out !== fields.q_2m
    @test all(parent(out) .== FT(0.012))
    fields.q_2m .= FT(0.015)
    huss.variable.compute!(out, fields, nothing, 0.0)
    @test all(parent(out) .== FT(0.015))
    foreach(d -> close(d.output_writer), handler.scheduled_diagnostics)
end

@testset "refresh_instantaneous_records! rewrites the start-time records" begin
    # A restarted run constructs its diagnostics handlers from the initial
    # condition and then restores the checkpointed state. The refresh must
    # replace the start-time instantaneous records with the restored values,
    # without adding records or touching time reductions.
    FT = Float64
    space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = FT(6.371e6),
        n_quad_points = 4,
        h_elem = 4,
    )
    state = (; a = CC.Fields.ones(space))
    variable = CD.DiagnosticVariable(;
        short_name = "a",
        long_name = "test field",
        units = "1",
        compute! = (out, u, p, t) -> isnothing(out) ? copy(u.a) : (out .= u.a),
    )
    output_dir = mktempdir()
    nc_writer = CD.Writers.NetCDFWriter(space, output_dir; num_points = (16, 8))
    dict_writer = CD.Writers.DictWriter()
    inst_nc = CD.ScheduledDiagnostic(;
        variable,
        output_writer = nc_writer,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = CD.Schedules.EveryStepSchedule(),
    )
    inst_dict = CD.ScheduledDiagnostic(;
        variable,
        output_writer = dict_writer,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = CD.Schedules.EveryStepSchedule(),
    )
    average = CD.ScheduledDiagnostic(;
        variable,
        output_writer = dict_writer,
        reduction_time_func = (+),
        pre_output_hook! = CD.average_pre_output_hook!,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = CD.Schedules.EveryStepSchedule(),
    )
    t0 = FT(0)
    handler =
        CD.DiagnosticsHandler([inst_nc, inst_dict, average], state, nothing, t0; dt = FT(1))

    # The handlers attached to an integrator are found through its callbacks.
    integrator = (;
        u = state,
        p = nothing,
        t = t0,
        callback = (; discrete_callbacks = (CD.DiagnosticsCallback(handler),)),
    )
    handlers = SimOutput.diagnostics_handlers(integrator)
    @test length(handlers) == 1 && handlers[1] === handler
    @test isempty(SimOutput.diagnostics_handlers((; u = state, t = t0)))

    # "Restore" a different state and refresh the start-time records.
    state.a .= 2
    SimOutput.refresh_instantaneous_records!(handler, state, nothing, t0)
    @test all(parent(dict_writer[inst_dict.output_short_name][t0]) .== 2)
    @test all(parent(handler.accumulators[3]) .== 0)
    @test handler.counters == [0, 0, 0]

    # The NetCDF writer only overwrites a record at the requested time.
    @test_throws ErrorException SimOutput.refresh_instantaneous_records!(
        handler,
        state,
        nothing,
        t0 + 1,
    )

    close(nc_writer)
    NCDatasets.NCDataset(joinpath(output_dir, "$(inst_nc.output_short_name).nc")) do nc
        @test size(nc["a"], 1) == 1
        @test nc["time"].var[1] == t0
        # Spectral-element remapping reproduces a constant only to rounding.
        @test all(isapprox.(nc["a"][1, :, :], 2; rtol = 10eps(FT)))
    end
end

@testset "refresh_instantaneous_records! re-interpolates pressure-level records" begin
    # The restart restores the pressure field in place at the start time. The
    # pressure interpolator, built from the initial pressure, must be refreshed
    # so the rewritten record matches a handler built from the restored
    # pressure.
    FT = Float64
    space = CC.CommonSpaces.ColumnSpace(
        FT;
        z_min = 0,
        z_max = 10000,
        z_elem = 20,
        staggering = CC.Grids.CellCenter(),
    )
    z = CC.Fields.coordinate_field(space).z
    pressure_levels = FT[40000, 60000, 80000]
    variable = CD.DiagnosticVariable(;
        short_name = "zc",
        long_name = "height",
        units = "m",
        compute! = (out, u, p, t) -> isnothing(out) ? copy(u.zc) : (out .= u.zc),
    )
    function pressure_handler(pfull, state, t0)
        z_sampling_method = CD.Writers.RealPressureLevelsMethod(pfull, t0; pressure_levels)
        output_dir = mktempdir()
        writer = CD.Writers.NetCDFWriter(
            CD.Writers.pressure_space(z_sampling_method),
            output_dir;
            z_sampling_method,
        )
        diag = CD.ScheduledDiagnostic(;
            variable,
            output_writer = writer,
            compute_schedule_func = CD.Schedules.EveryStepSchedule(),
            output_schedule_func = CD.Schedules.EveryStepSchedule(),
        )
        handler = CD.DiagnosticsHandler([diag], state, nothing, t0; dt = FT(1))
        return handler,
        writer,
        joinpath(output_dir, "$(diag.output_short_name)_pressure.nc")
    end
    read_records(path) = NCDatasets.NCDataset(nc -> Array(nc["zc"].var), path)

    t0 = FT(0)
    state = (; zc = copy(z))
    p0 = FT(1e5)
    H_init = FT(8000)
    H_restored = FT(7000)
    pfull = @. p0 * exp(-z / H_init)      # initial-condition pressure
    handler, writer, path = pressure_handler(pfull, state, t0)
    stale = Array(writer.open_files[path]["zc"].var)
    initial = SimOutput.diagnostics_handlers((;
        u = state,
        t = t0,
        callback = (; discrete_callbacks = (CD.DiagnosticsCallback(handler),)),
    ))
    @test only(initial) === handler

    @. pfull = p0 * exp(-z / H_restored)  # "restored" pressure, same field
    SimOutput.refresh_instantaneous_records!(handler, state, nothing, t0)
    close(writer)

    expected_handler, expected_writer, expected_path =
        pressure_handler(copy(pfull), state, t0)
    close(expected_writer)
    refreshed, expected = read_records(path), read_records(expected_path)
    @test size(refreshed, 1) == 1
    @test refreshed == expected
    # Construction-time weights (8 km scale height) place levels higher than
    # the restored 7 km scale height.
    @test refreshed != stale
    @test all(refreshed[1, :] .< stale[1, :])
end

@testset "refresh_restart_diagnostics! updates component and coupler handlers" begin
    FT = Float64
    pt_space = CC.Spaces.PointSpace(ClimaComms.context(), CC.Geometry.ZPoint(FT(0)))
    comp_state = (; a = CC.Fields.ones(pt_space))
    cpl_fields = (; b = CC.Fields.ones(pt_space))
    var_a = CD.DiagnosticVariable(;
        short_name = "a",
        long_name = "component field",
        units = "1",
        compute! = (out, u, p, t) -> isnothing(out) ? copy(u.a) : (out .= u.a),
    )
    var_b = CD.DiagnosticVariable(;
        short_name = "b",
        long_name = "coupler field",
        units = "1",
        compute! = (out, u, p, t) -> isnothing(out) ? copy(u.b) : (out .= u.b),
    )
    output_dir = mktempdir()
    nc_writer = CD.Writers.NetCDFWriter(pt_space, output_dir)
    cpl_writer = CD.Writers.DictWriter()
    dummy_writer = CD.Writers.DummyWriter()
    comp_diag = CD.ScheduledDiagnostic(;
        variable = var_a,
        output_writer = nc_writer,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = CD.Schedules.EveryStepSchedule(),
    )
    dummy_diag = CD.ScheduledDiagnostic(;
        variable = var_a,
        output_writer = dummy_writer,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = CD.Schedules.EveryStepSchedule(),
    )
    cpl_diag = CD.ScheduledDiagnostic(;
        variable = var_b,
        output_writer = cpl_writer,
        compute_schedule_func = CD.Schedules.EveryStepSchedule(),
        output_schedule_func = CD.Schedules.EveryStepSchedule(),
    )
    t0 = FT(360)
    comp_handler = CD.DiagnosticsHandler(
        [comp_diag, dummy_diag],
        comp_state,
        nothing,
        t0;
        dt = FT(180),
    )
    cpl_handler = CD.DiagnosticsHandler([cpl_diag], cpl_fields, nothing, t0; dt = FT(180))
    integrator = (;
        u = comp_state,
        p = nothing,
        t = t0,
        callback = (; discrete_callbacks = (CD.DiagnosticsCallback(comp_handler),)),
    )
    model_sims = (; atmos_sim = (; integrator), stub_sim = Interfacer.SurfaceStub([]))
    make_cs(diags_handler) = Interfacer.CoupledSimulation{FT}(
        nothing,
        cpl_fields,
        nothing,
        [t0, FT(720)],
        FT(180),
        Ref(t0),
        Ref(0),
        Ref(-1),
        model_sims,
        (),
        (;),
        nothing,
        diags_handler,
        false,
        Interfacer.SteppingSchedule(false, false),
        (;),
    )

    comp_state.a .= FT(5)
    cpl_fields.b .= FT(7)
    SimOutput.refresh_restart_diagnostics!(make_cs(cpl_handler))
    @test all(parent(cpl_writer[cpl_diag.output_short_name][t0]) .== FT(7))

    # Coupler diagnostics disabled (`diags_handler = nothing`).
    comp_state.a .= FT(9)
    SimOutput.refresh_restart_diagnostics!(make_cs(nothing))
    close(nc_writer)
    NCDatasets.NCDataset(joinpath(output_dir, "$(comp_diag.output_short_name).nc")) do nc
        @test size(nc["a"]) == (1,)
        @test nc["time"].var[1] == t0
        @test nc["a"][1] == FT(9)
    end
end
