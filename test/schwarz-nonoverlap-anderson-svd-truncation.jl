# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# SVD memory adaptation of Anderson acceleration (`anderson truncation: svd`;
# Sambataro and Tezaur, Sec. 3.3): the history is cut to its newest r_ϵ + 1
# columns when the effective rank r_ϵ of the trace differences anchored at the
# newest column, t_j - t_k (their eq. 28), the number of singular values above
# ϵ σ_1, is less than the number of differences.

using Random
using YAML

@testset "Schwarz Anderson SVD Truncation Ranks" begin
    # Effective and stable ranks from the singular values.
    r, stable = Norma.anderson_svd_ranks([2.0, 1.0, 1.0e-7], 1.0e-6)
    @test r == 2
    @test stable ≈ (4.0 + 1.0 + 1.0e-14) / 4.0
    @test Norma.anderson_svd_ranks([1.0, 1.0e-6], 1.0e-6)[1] == 1   # strictly above ϵ σ_1
    @test Norma.anderson_svd_ranks(Float64[], 1.0e-6) == (0, 0.0)
    @test Norma.anderson_svd_ranks([0.0, 0.0], 1.0e-6) == (0, 0.0)

    # Minimum-norm least squares, as MATLAB's pinv.
    A = [1.0 2.0; 2.0 4.0; 0.0 0.0]   # rank 1
    b = [1.0, 0.0, 3.0]
    @test Norma.pinv_solve(A, b) ≈ pinv(A) * b
    B = [1.0 0.0; 0.0 2.0; 1.0 1.0]
    @test Norma.pinv_solve(B, b) ≈ B \ b
end

@testset "Schwarz Anderson SVD Truncation Step" begin
    # Traces t_1 = 0, t_2 = e_1, t_3 = e_1 + 1e-7 e_2: both the consecutive
    # differences (e_1, 1e-7 e_2) and the anchored ones (-e_1 - 1e-7 e_2,
    # -1e-7 e_2) have singular values 1 and 1e-7. The condition number 1e7 is
    # below ANDERSON_CONDITION_LIMIT, so the condition truncation keeps the
    # three columns; the effective rank at ϵ = 1e-6 is 1, so the SVD truncation
    # keeps the newest two.
    e1, e2 = [1.0, 0.0, 0.0], [0.0, 1.0, 0.0]
    xs = [[0.0, 0.0, 0.0], [1.0, -1.0, 0.5], [0.5, 2.0, -1.0]]
    ts = [zeros(3), e1, e1 .+ 1.0e-7 .* e2]
    β, depth = 0.5, 10
    function run_steps(truncation, columns)
        history = Norma.AndersonHistory()
        x_new = Float64[]
        for j in columns
            x_new = Norma.anderson_step!(history, xs[j], xs[j] .+ ts[j], ts[j], β, depth; truncation=truncation)
        end
        return history, x_new
    end
    h_condition, _ = run_steps(:condition, 1:3)
    @test length(h_condition.T) == 3
    h_svd, x_svd = run_steps(:svd, 1:3)
    @test length(h_svd.T) == 2
    @test h_svd.T == ts[2:3]
    # The truncated step is the step of a history holding the newest two columns.
    _, x_two = run_steps(:condition, 2:3)
    @test x_svd ≈ x_two

    # The rank is that of the anchored differences: with t_2 = (-1, δ, 0) and
    # t_3 = (0, δ, 0), δ = 1.5e-6, the consecutive differences have the
    # singular-value ratio δ/2 = 7.5e-7 (rank 1 at ϵ = 1e-6) and the anchored
    # ones δ = 1.5e-6 (rank 2), so the SVD truncation keeps the three columns.
    δ = 1.5e-6
    ts_anchor = [zeros(3), [-1.0, δ, 0.0], [0.0, δ, 0.0]]
    history = Norma.AndersonHistory()
    for j in 1:3
        Norma.anderson_step!(history, xs[j], xs[j] .+ ts_anchor[j], ts_anchor[j], β, depth; truncation=:svd)
    end
    @test length(history.T) == 3

    # SVD cut followed by the condition check (`svd+condition`): with
    # t_3 = e_1 + 1e-11 e_2 the anchored differences have singular values 1 and
    # 1e-11. At ϵ = 1e-12 the effective rank is 2, so the SVD cut keeps the
    # three columns, but the condition number 1e11 exceeds
    # ANDERSON_CONDITION_LIMIT, so the condition check then drops the oldest,
    # and the step is that of the newest two columns.
    ts_cond = [zeros(3), e1, e1 .+ 1.0e-11 .* e2]
    function run_cond(truncation, columns)
        history = Norma.AndersonHistory()
        x_new = Float64[]
        for j in columns
            x_new = Norma.anderson_step!(
                history, xs[j], xs[j] .+ ts_cond[j], ts_cond[j], β, depth; truncation=truncation, svd_threshold=1.0e-12
            )
        end
        return history, x_new
    end
    @test length(run_cond(:svd, 1:3)[1].T) == 3
    h_both, x_both = run_cond(:svd_condition, 1:3)
    @test length(h_both.T) == 2
    @test x_both ≈ run_cond(:svd, 2:3)[2]
    @test Norma.anderson_truncation_label(:svd_condition, 1.0e-6) == "svd+condition (ϵ = 1.0e-06)"

    # Equal residuals (zero differences): rank 0, one column, the step x + β f.
    history = Norma.AndersonHistory()
    x, f = [1.0, 2.0, 3.0], [0.5, 0.5, 0.5]
    Norma.anderson_step!(history, x, x .+ f, f, β, depth; truncation=:svd)
    x_new = Norma.anderson_step!(history, x, x .+ f, f, β, depth; truncation=:svd)
    @test length(history.T) == 1
    @test x_new ≈ x .+ β .* f

    # Well-conditioned differences: both truncations take the same step.
    xs_r = [randn(Random.MersenneTwister(j), 12) for j in 1:5]
    G(x) = 0.5 .* x .+ 0.1 .* tanh.(x) .+ 1.0
    h1, h2 = Norma.AndersonHistory(), Norma.AndersonHistory()
    a, c = Float64[], Float64[]
    for x in xs_r
        g = G(x)
        a = Norma.anderson_step!(h1, x, g, g .- x, β, depth; truncation=:condition)
        c = Norma.anderson_step!(h2, x, g, g .- x, β, depth; truncation=:svd)
    end
    @test a ≈ c
end

@testset "Schwarz Anderson SVD Truncation Diagnostics" begin
    # The recorder is off by default and records one entry per step when on.
    history = Norma.AndersonHistory()
    empty!(Norma.ANDERSON_DIAGNOSTIC_LOG)
    G(x) = 0.5 .* x .+ 1.0
    x = zeros(4)
    for (k, on) in enumerate((false, true, true, true))
        Norma.ANDERSON_DIAGNOSTICS[] = on
        g = G(x)
        x = Norma.anderson_step!(history, x, g, g .- x, 0.5, 10; truncation=:svd)
    end
    Norma.ANDERSON_DIAGNOSTICS[] = false
    log = copy(Norma.ANDERSON_DIAGNOSTIC_LOG)
    empty!(Norma.ANDERSON_DIAGNOSTIC_LOG)
    @test length(log) == 3
    @test all(entry -> entry.rank >= 0 && entry.cond >= 1.0, log)
end

@testset "Schwarz Nonoverlap Static Inclusion Split Anderson SVD Truncation" begin
    # The inclusion of the Inclusion Split Anderson test (four relaxed
    # interfaces, depth 20, mixing 0.2), with the SVD truncation.
    src = "../examples/nonoverlap/static-same-step/matrix-inclusion-split/"
    files = ["inclusion.yaml", "disk.yaml", "matrix.yaml", "disk.g", "matrix.g"]
    for file in files
        cp(src * file, file; force=true)
    end
    params = YAML.load_file("inclusion.yaml"; dicttype=Norma.Parameters)
    params["name"] = "inclusion.yaml"
    params["anderson truncation"] = "svd"
    sim = Norma.run(params)
    for file in vcat(files, ["disk.e", "matrix.e"])
        rm(file; force=true)
    end
    @test sim.controller.anderson_truncation == :svd
    @test sim.controller.anderson_svd_threshold == 1.0e-6
    @test sim.failed == false
    @test sim.controller.converged == true
    @test 0 < sim.controller.schwarz_iters[1] <= 35
end

@testset "Schwarz Anderson SVD Truncation Input" begin
    function expect_abort(f)
        Norma.NORMA_TEST_MODE[] = true
        try
            @test_throws Norma.NormaAbortException f()
        finally
            Norma.NORMA_TEST_MODE[] = false
        end
    end
    src = "../examples/nonoverlap/static-same-step/cuboids-robin-robin"
    main = "cuboids.yaml"
    files = ["cuboid-1.yaml", "cuboid-2.yaml"]
    for overrides in (
        Dict{String,Any}("relaxation" => "anderson", "anderson truncation" => "rank"),
        Dict{String,Any}("anderson truncation" => "svd"),
        Dict{String,Any}("relaxation" => "aitken secant", "anderson truncation" => "svd"),
        Dict{String,Any}("relaxation" => "anderson", "anderson svd threshold" => 1.0e-8),
        Dict{String,Any}("relaxation" => "anderson", "anderson truncation" => "condition+svd"),
        Dict{String,Any}("relaxation" => "anderson", "anderson truncation" => "svd", "anderson svd threshold" => 0.0),
        Dict{String,Any}("relaxation" => "anderson", "anderson truncation" => "svd", "anderson svd threshold" => 1.0),
    )
        for file in vcat([main], files)
            cp(joinpath(src, file), file; force=true)
        end
        params = YAML.load_file(main; dicttype=Norma.Parameters)
        params["name"] = main
        merge!(params, overrides)
        try
            expect_abort(() -> Norma.create_simulation(params))
        finally
            for file in vcat([main], files)
                rm(file; force=true)
            end
        end
    end
end
