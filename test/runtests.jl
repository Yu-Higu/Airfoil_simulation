# ======================================================================
# Airfoil Simulation Regression Test Suite (Standard Array Version)
# ======================================================================

using Test
using Printf
using AirfoilSimulation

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
                @test !isfile("TEXTDATA/puv_field0005.dat")

                output(S, 5, 0.0)
                @test isfile("TEXTDATA/puv_field0005.dat")
            end

            @testset "Field output preserves formatted values across chunks" begin
                S = allocate_sim(read_setting(TEST_SETTING))
                calbeta!(S)
                expected = IOBuffer()
                for i in 1:S.IG, j in 1:S.JG
                    u, p, beta = S.U, S.P, S.BETA
                    vort = -((u[i + 1, j + 1, 1] + u[i, j + 1, 1]) * 0.5 -
                        (u[i + 1, j, 1] + u[i, j, 1]) * 0.5) / S.DY[j + 4] +
                        ((u[i + 1, j + 1, 2] + u[i + 1, j, 2]) * 0.5 -
                        (u[i, j + 1, 2] + u[i, j, 2]) * 0.5) / S.DX[i + 4]
                    values = (
                        S.XX[i + 4], S.YY[j + 4], p[i + 5, j + 3],
                        (u[i + 1, j + 1, 1] + u[i, j + 1, 1]) * 0.5,
                        (u[i + 1, j + 1, 2] + u[i + 1, j, 2]) * 0.5,
                        (beta[i + 1, j + 1, 2] + beta[i + 1, j, 2]) * 0.5,
                        (beta[i + 1, j + 1, 1] + beta[i, j + 1, 1]) * 0.5,
                        vort,
                    )
                    for value in values
                        print(expected, AirfoilSimulation.fE(value, 13, 5))
                    end
                    println(expected)
                end

                write_puv(S, 10)
                @test read("TEXTDATA/puv_field0010.dat", String) == String(take!(expected))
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

        end

        t_elapsed = time() - t_start
        @printf("Regression Tests Completed in %.4f seconds.\n", t_elapsed)
        println("--------------------------------------------------------")
    end
end
