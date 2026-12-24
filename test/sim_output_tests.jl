using Test
import ClimaAnalysis
import ClimaCore as CC
import ClimaCoupler: Interfacer, SimOutput
import ArgParse
import Dates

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

@testset "reinitialize_diagnostics!" begin
    FT = Float64
    space = CC.CommonSpaces.CubedSphereSpace(
        FT;
        radius = FT(6.371e6),
        n_quad_points = 2,
        h_elem = 2,
    )
    start_date = Dates.DateTime(2010, 1, 1)
    t_start = Δt_cpl = 360.0
    output_dir = mktempdir()

    fields = Interfacer.init_coupler_fields(FT, Interfacer.default_coupler_fields(), space)
    fields.q_2m .= FT(0.012)
    diags_handler = SimOutput.diagnostics_setup(
        fields,
        output_dir,
        start_date,
        t_start,
        "1days",
        Δt_cpl;
        reduction = :instantaneous,
    )
    cs = Interfacer.CoupledSimulation{FT}(
        start_date,
        fields,
        nothing,                                        # conservation_checks
        (t_start, 2t_start),                            # tspan
        Δt_cpl,
        Ref(t_start),                                   # t
        Ref(0),                                         # step
        Ref(-1),                                        # prev_checkpoint_t
        (; ocean_sim = Interfacer.SurfaceStub((;))),    # model_sims
        (),                                             # callbacks
        (;),                                            # dir_paths
        nothing,                                        # thermo_params
        diags_handler,
        false,                                          # save_cache
        Interfacer.SteppingSchedule(false, false),
        (;),                                            # flux_accumulators
    )

    # Change the fields after the first output, as a restart does
    fields.q_2m .= FT(0.015)
    Interfacer.reinitialize_diagnostics!(cs)
    foreach(d -> close(d.output_writer), diags_handler.scheduled_diagnostics)

    huss = get(ClimaAnalysis.SimDir(output_dir); short_name = "huss")
    @test ClimaAnalysis.times(huss) == [t_start]
    @test all(isapprox(FT(0.015)), huss.data)
end
