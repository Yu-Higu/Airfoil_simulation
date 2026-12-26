# ======================================================================
# Airfoil Simulation Regression Test Suite (Standard Array Version)
# ======================================================================

using Test
using Printf
using HDF5
import CUDA
using AirfoilSimulation
include(joinpath(@__DIR__, "..", "src", "Visualization.jl"))
using .Visualization

module GPURegressionSupport
include(joinpath(@__DIR__, "..", "src", "AirfoilSimulation_GPU.jl"))
end

const TEST_SETTING = "test_setting.dat"
const TEST_WING = "test_wing.dat"

mktempdir() do test_dir
    cd(test_dir) do
        println("Starting Airfoil Simulation Regression Tests (Standard Array)...")

        t_start = time()

        @testset "Airfoil Simulation Regression Test Suite" begin

            @testset "Field output number formatting" begin
                scratch = Vector{UInt8}(undef, 64)
                for (value, width, digits) in (
                    (0.0, 13, 5), (-0.0, 13, 5), (1.234567, 13, 5),
                    (-0.000123456, 13, 5), (1.0e-300, 13, 5),
                    (1.0e308, 13, 5), (Inf, 13, 5), (-Inf, 13, 5),
                    (NaN, 13, 5), (9.99, 8, 1), (Inf, 2, 5), (-Inf, 2, 5),
                )
                    io = IOBuffer()
                    AirfoilSimulation.write_fE(io, value, width, digits)
                    @test String(take!(io)) == AirfoilSimulation.fE(value, width, digits)

                    io = IOBuffer()
                    AirfoilSimulation.write_fE(io, value, width, digits, scratch)
                    @test String(take!(io)) == AirfoilSimulation.fE(value, width, digits)

                    output = Vector{UInt8}(undef, 64)
                    formatted_end = AirfoilSimulation.format_fE!(
                        output, 1, value, width, digits, scratch)
                    @test String(output[1:(formatted_end - 1)]) ==
                        AirfoilSimulation.fE(value, width, digits)
                end

                for value in (0.0, -0.0, 1.234567890123456, -1.0e-200, Inf, NaN)
                    io = IOBuffer()
                    AirfoilSimulation.write_seed_value(io, value, scratch)
                    @test String(take!(io)) == @sprintf("%.16e\n", value)
                end

            end

            # テスト実行環境の準備とダミーデータの作成
            @testset "0. Environment Setup" begin
                mkpath("TEXTDATA")
                @test isdir("TEXTDATA")

                open(TEST_SETTING, "w") do io
                    println(io, "32      ! IG (X grid count)")
                    println(io, "16      ! JG (Y grid count)")
                    println(io, "0       ! IGS")
                    println(io, "100.0   ! RE")
                    println(io, "5.0     ! DEG (AOA)")
                    println(io, "0.001   ! DT")
                    println(io, "2       ! NC (Total steps reduced for fast regression)")
                    println(io, "1       ! NG (Output interval)")
                    println(io, "5.0     ! XL")
                    println(io, "5.0     ! YL")
                    println(io, "'test_wing.dat' ! NWING")
                end
                @test isfile(TEST_SETTING)

                open(TEST_WING, "w") do io
                    println(io, "Test Wing Header")
                    println(io, "  0.00000  0.00000  0.00000")
                    println(io, "  0.25000  0.02000 -0.02000")
                    println(io, "  0.50000  0.03000 -0.03000")
                    println(io, "  0.75000  0.01000 -0.01000")
                    println(io, "  1.00000  0.00000  0.00000")
                end
                @test isfile(TEST_WING)
            end

            # 設定ファイルおよび翼形状ファイルの読み込み関数のテスト
            @testset "1. Setting and Wing Reader Tests" begin
                p = read_setting(TEST_SETTING)
                @test p.IG == 32
                @test p.JG == 16
                @test p.RE == 100.0
                @test p.DEG == 5.0
                @test p.DT == 0.001
                @test p.NC == 2
                @test p.NWING == "test_wing.dat"

                xt, yt, yb = read_wing(TEST_WING)
                @test length(xt) == 5
                @test xt[1] == 0.0
                @test xt[5] == 1.0
            end

            # 標準配列（1始まり）への移行に伴うアサーションの更新
            @testset "2. Allocation & Standard Array Dimension Tests" begin
                p = read_setting(TEST_SETTING)
                S = allocate_sim(p)
                @test S.IG == 32
                @test S.JG == 16
                # 標準配列（1始まり）のインデックス範囲を確認
                @test axes(S.U, 1) == 1:(p.IG+2)
                @test axes(S.P, 1) == 1:(p.IG+9)
                @test all(S.BETA .== 1.0)
                @test axes(S.ROWMAX) == (1:p.JG,)
                @test axes(S.RHS) == (1:p.IG, 1:p.JG)
            end

            # 座標変換、メッシュ生成、および翼面の内外判定（BETA）のテスト
            @testset "3. Mesh Generation & Beta Calculation Tests" begin
                p = read_setting(TEST_SETTING)
                S = allocate_sim(p)
                err = calbeta!(S)
                @test err == 0
                @test size(S.PDPHI) == (p.IG + 1, p.JG + 1)
            end

            @testset "Summary output can skip an already-written field" begin
                S = allocate_sim(read_setting(TEST_SETTING))
                calbeta!(S)
                output(S, 5, 0.0; write_field=false)
                @test isfile("TEXTDATA/output.dat")
                @test !isfile("TEXTDATA/fields.h5")

                output(S, 5, 0.0)
                @test HDF5.h5open("TEXTDATA/fields.h5", "r") do file
                    haskey(file["steps"], "000005")
                end
            end

            @testset "HDF5 field output retains Float64 values and grid layout" begin
                S = allocate_sim(read_setting(TEST_SETTING))
                calbeta!(S)
                AirfoilSimulation.initialize_field_file(S)
                write_puv(S, 10, 0.125)
                HDF5.h5open("TEXTDATA/fields.h5", "r") do file
                    grid = file["grid"]
                    step = file["steps"]["000010"]
                    @test size(read(grid["xx"])) == (S.IG,)
                    @test size(read(grid["yy"])) == (S.JG,)
                    beta_x = read(grid["beta_x"])
                    beta_y = read(grid["beta_y"])
                    @test size(beta_x) == (S.IG, S.JG)
                    @test size(beta_y) == (S.IG, S.JG)
                    @test eltype(beta_x) == Float64
                    @test eltype(beta_y) == Float64
                    @test eltype(read(grid["xx"])) == Float64
                    @test eltype(read(grid["yy"])) == Float64
                    @test read(grid["xx"]) == S.XX[5:(S.IG + 4)]
                    @test read(grid["yy"]) == S.YY[5:(S.JG + 4)]
                    for field in ("p", "uc", "vc")
                        values = read(step[field])
                        @test eltype(values) == Float64
                        @test size(values) == (S.IG, S.JG)
                    end
                    @test !haskey(step, "vort")
                    step_time = read(attributes(step)["time"])
                    @test typeof(step_time) == Float64
                    @test step_time == 0.125
                    @test read(step["p"])[1, 1] == S.P[6, 4]
                    @test read(step["uc"])[1, 1] ==
                        (S.U[2, 2, 1] + S.U[1, 2, 1]) * 0.5
                    @test read(step["vc"])[1, 1] ==
                        (S.U[2, 2, 2] + S.U[2, 1, 2]) * 0.5
                    vort = Visualization.read_field("TEXTDATA/fields.h5", 10, :vort)
                    @test size(vort) == (S.IG, S.JG)
                    expected_vort = Visualization.derive_field((
                        uc=read(step["uc"]), vc=read(step["vc"]),
                        xx=read(grid["xx"]), yy=read(grid["yy"])), :vort)
                    @test vort == expected_vort
                end
            end

            # 境界条件の適用と、発散値・揚抗力計算（UBC）の数値的健全性テスト
            @testset "4. Boundary Condition & UBC Tests" begin
                p = read_setting(TEST_SETTING)
                S = allocate_sim(p)
                calbeta!(S)

                DIV, CFL, USUM, CL, CD = ubc!(S, 0)
                @test isfinite(DIV)
                @test isfinite(CFL)
                @test isfinite(USUM)
                @test isfinite(CL)
                @test isfinite(CD)
            end

            # 時間積分スキームとポアソン方程式ソルバーの結合テスト
            @testset "5. Time-Integration & Poisson Solver (Smoke Test)" begin
                p = read_setting(TEST_SETTING)
                S = allocate_sim(p)
                calbeta!(S)

                fs0!(S)
                ncount_1 = fs2!(S)
                @test ncount_1 > 0

                fs1!(S)
                ncount_2 = fs2!(S)
                @test ncount_2 > 0
            end

            @testset "GPU multigrid convergence stays on device" begin
                if CUDA.functional()
                    GPU = GPURegressionSupport.AirfoilSimulation
                    p = GPU.read_setting(TEST_SETTING)
                    S = GPU.allocate_sim(p)
                    GPU.calbeta!(S)
                    fill!(S.RHS,1.0)

                    cycles,residual=GPU.mg_solve!(S,S.RHS;
                        tolerance=Inf,max_cycles=3)
                    @test cycles == 1
                    @test isfinite(residual)
                    @test residual >= 0.0
                    direct_residual=GPU.gpu_mg_residual!(first(S.MG_CACHE[].levels))
                    @test isapprox(residual,direct_residual;rtol=8eps(Float64),atol=0.0)

                    cycles,residual=GPU.mg_solve!(S,S.RHS;
                        tolerance=0.0,max_cycles=2)
                    @test cycles == 2
                    @test isfinite(residual)

                    copied_state=deepcopy(S)
                    copied_cache=copied_state.MG_CACHE[]
                    @test copied_cache.graph === nothing
                    @test copied_cache.executable === nothing
                    @test copied_cache.result !== S.MG_CACHE[].result
                    copied_cycles,copied_residual=GPU.mg_solve!(
                        copied_state,copied_state.RHS;tolerance=Inf,max_cycles=3)
                    @test copied_cycles == 1
                    @test isfinite(copied_residual)

                    nan_rhs=zeros(size(S.RHS))
                    nan_rhs[1,1]=NaN
                    copyto!(S.RHS,nan_rhs)
                    cycles,residual=GPU.mg_solve!(S,S.RHS;
                        tolerance=1.0e-4,max_cycles=3)
                    @test cycles == 3
                    @test isnan(residual)

                    cycles,residual=GPU.mg_solve!(S,S.RHS;
                        tolerance=1.0e-4,max_cycles=0)
                    @test cycles == 0
                    @test residual == Inf

                    cpu_gpu_state=GPU.allocate_sim(p)
                    GPU.calbeta!(cpu_gpu_state)
                    cpu_state=merge(GPU.host_state(cpu_gpu_state;reuse=false),
                        (MG_CACHE=Ref{Any}(nothing),))
                    fill!(cpu_state.RHS,1.0)
                    cpu_cycles,cpu_residual=GPU.mg_solve!(
                        cpu_state,cpu_state.RHS;tolerance=Inf,max_cycles=3)
                    @test cpu_cycles == 1
                    @test isfinite(cpu_residual)

                    deferred_state=GPU.allocate_sim(p)
                    GPU.calbeta!(deferred_state)
                    GPU.fs0!(deferred_state)
                    @test GPU.fs2_for_run!(deferred_state) === nothing
                    deferred_cycles=GPU.gpu_collect_run_results!(deferred_state)
                    @test deferred_cycles > 0
                else
                    @test_skip CUDA.functional()
                end
            end

        end

        t_elapsed = time() - t_start
        @printf("Regression Tests Completed in %.4f seconds.\n", t_elapsed)
        println("--------------------------------------------------------")
    end
end


