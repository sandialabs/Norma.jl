# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

using StaticArrays

@testset "Barycentric Shape Functions" begin
    @testset "D=2, N=3 (tri3)" begin
        ξ = @SVector [1 / 3, 1 / 3]
        N, dN, ddN = Norma.barycentric_shape_functions(Val(2), Val(3), ξ)
        @test isapprox(sum(N), 1.0; atol=1e-12)
        @test size(dN) == (2, 3)
        @test size(ddN) == (2, 2, 3)
    end

    @testset "D=3, N=4 (tetra4)" begin
        ξ = @SVector [1 / 4, 1 / 4, 1 / 4]
        N, dN, ddN = Norma.barycentric_shape_functions(Val(3), Val(4), ξ)
        @test isapprox(sum(N), 1.0; atol=1e-12)
        @test size(dN) == (3, 4)
        @test size(ddN) == (3, 3, 4)
    end

    @testset "D=3, N=10 (tetra10)" begin
        ξ = @SVector [0.1, 0.2, 0.3]
        N, dN, ddN = Norma.barycentric_shape_functions(Val(3), Val(10), ξ)
        @test isapprox(sum(N), 1.0; atol=1e-12)
        @test size(dN) == (3, 10)
        @test size(ddN) == (3, 3, 10)
    end
end

@testset "Lagrangian Shape Functions" begin
    @testset "D=1, N=2 (bar2)" begin
        ξ = @SVector [0.0]
        N, dN, ddN = Norma.lagrangian_shape_functions(Val(1), Val(2), ξ)
        @test isapprox(sum(N), 1.0; atol=1e-12)
        @test size(dN) == (1, 2)
        @test size(ddN) == (1, 1, 2)
    end

    @testset "D=2, N=4 (quad4)" begin
        ξ = @SVector [0.0, 0.0]
        N, dN, ddN = Norma.lagrangian_shape_functions(Val(2), Val(4), ξ)
        @test isapprox(sum(N), 1.0; atol=1e-12)
        @test size(dN) == (2, 4)
        @test size(ddN) == (2, 2, 4)
    end

    @testset "D=3, N=8 (hex8)" begin
        ξ = @SVector [0.0, 0.0, 0.0]
        N, dN, ddN = Norma.lagrangian_shape_functions(Val(3), Val(8), ξ)
        @test isapprox(sum(N), 1.0; atol=1e-12)
        @test size(dN) == (3, 8)
        @test size(ddN) == (3, 3, 8)
    end
end

# BAR3 and QUAD9: each function is one at its node and zero at the others, the
# first and second derivatives agree with central differences, and the default
# rule integrates ξ₁⁴ exactly.
@testset "Quadratic Lagrangian Shape Functions" begin
    nodes = Dict(Norma.BAR3 => [-1.0 1.0 0.0], Norma.QUAD9 => [-1.0 1 1 -1 0 1 0 -1 0; -1 -1 1 1 -1 0 1 0 0])
    for (element_type, ξ_nodes) in nodes
        D, NN = size(ξ_nodes)
        @test reduce(hcat, [Norma.interpolate(element_type, ξ_nodes[:, a])[1] for a in 1:NN]) ≈ [a == b for a in 1:NN, b in 1:NN]
        ξ = [0.3, -0.7][1:D]
        N, dN, ddN = Norma.interpolate(element_type, ξ)
        @test sum(N) ≈ 1.0
        h = 1.0e-6
        for i in 1:D
            step = h * (1:D .== i)
            Np, dNp, _ = Norma.interpolate(element_type, ξ + step)
            Nm, dNm, _ = Norma.interpolate(element_type, ξ - step)
            @test dN[i, :] ≈ (Np - Nm) / 2h atol = 1.0e-9
            @test ddN[:, i, :] ≈ (dNp - dNm) / 2h atol = 1.0e-8
        end
        N_points, _, w = Norma.isoparametric(element_type, Norma.default_num_int_pts(element_type))
        ξ₁ = vec(ξ_nodes[1, :]' * N_points)
        @test sum(w .* ξ₁ .^ 4) ≈ 2.0^D / 5
    end
end

@testset "Barycentric Quadrature And Interpolation" begin
    @testset "Tri3 1 Point" begin
        N, dN, w, ξ = Norma.barycentric(Val(2), Val(3), Val(1))
        @test size(N) == (3, 1)
        @test size(dN) == (2, 3, 1)
        @test length(w) == 1
        @test size(ξ) == (2, 1)
    end

    @testset "Tri3 3 Point" begin
        N, dN, w, ξ = Norma.barycentric(Val(2), Val(3), Val(3))
        @test size(N) == (3, 3)
        @test size(dN) == (2, 3, 3)
        @test length(w) == 3
        @test size(ξ) == (2, 3)
    end

    @testset "Tri6 3 Point (degree-2)" begin
        N, dN, w, ξ = Norma.barycentric(Val(2), Val(6), Val(3))
        @test size(N) == (6, 3)
        @test size(dN) == (2, 6, 3)
        @test length(w) == 3
        @test size(ξ) == (2, 3)
        # All weights positive and uniform
        @test all(w .> 0)
        @test all(w .≈ 1 / 6)
        # Weights sum to 1/2 (area of reference right triangle)
        @test sum(w) ≈ 0.5 atol = 1.0e-14
        # Note: with only 3 points for 6 nodes, the element mass matrix has
        # rank ≤ 3 < 6, so this rule is suitable for force integration (no
        # inversion) but NOT for projection matrices (which require H \ I).
        nodes = Float64[0.0 1.0 0.0 0.5 0.5 0.0; 0.0 0.0 1.0 0.0 0.5 0.5; 0.0 0.0 0.0 0.0 0.0 0.0]
        M = zeros(6, 6)
        for p in 1:3
            Np = N[:, p]
            dNp = dN[:, :, p]
            dXdξp = dNp * nodes'
            jp = norm(cross(dXdξp[1, :], dXdξp[2, :]))
            M += Np * Np' * jp * w[p]
        end
        @test rank(M) == 3
    end

    @testset "Tri6 7 Point (Dunavant degree-5)" begin
        N, dN, w, ξ = Norma.barycentric(Val(2), Val(6), Val(7))
        @test size(N) == (6, 7)
        @test size(dN) == (2, 6, 7)
        @test length(w) == 7
        @test size(ξ) == (2, 7)
        # All weights must be positive (no negative weights like the 4-pt rule)
        @test all(w .> 0)
        # Weights must sum to 1/2 (area of reference right triangle)
        @test sum(w) ≈ 0.5 atol = 1.0e-14
        # With 7 > 6 nodes and all-positive weights, the element mass matrix
        # must be positive definite (rank = 6), unlike the old 4-pt rule
        # which gave a rank-4 element mass matrix causing SingularException.
        nodes = Float64[0.0 1.0 0.0 0.5 0.5 0.0; 0.0 0.0 1.0 0.0 0.5 0.5; 0.0 0.0 0.0 0.0 0.0 0.0]
        M = zeros(6, 6)
        for p in 1:7
            Np = N[:, p]
            dNp = dN[:, :, p]
            dXdξp = dNp * nodes'
            jp = norm(cross(dXdξp[1, :], dXdξp[2, :]))
            M += Np * Np' * jp * w[p]
        end
        @test all(eigvals(M) .> 0)
    end

    @testset "Tetra10 5 Point" begin
        N, dN, w, ξ = Norma.barycentric(Val(3), Val(10), Val(5))
        @test size(N) == (10, 5)
        @test size(dN) == (3, 10, 5)
    end
end

@testset "Lagrangian Quadrature And Interpolation" begin
    @testset "Bar2 2 Point" begin
        N, dN, w, ξ = Norma.lagrangian(Val(1), Val(2), Val(2))
        @test size(N) == (2, 2)
        @test size(dN) == (1, 2, 2)
        @test length(w) == 2
    end

    @testset "Quad4 4 Point" begin
        N, dN, w, ξ = Norma.lagrangian(Val(2), Val(4), Val(4))
        @test size(N) == (4, 4)
        @test size(dN) == (2, 4, 4)
        @test length(w) == 4
    end

    @testset "Quad4 9 Point" begin
        N, dN, w, ξ = Norma.lagrangian(Val(2), Val(4), Val(9))
        @test size(N) == (4, 9)
        @test size(dN) == (2, 4, 9)
        @test length(w) == 9
    end

    @testset "Hex8 8 Point" begin
        N, dN, w, ξ = Norma.lagrangian(Val(3), Val(8), Val(8))
        @test size(N) == (8, 8)
        @test size(dN) == (3, 8, 8)
        @test length(w) == 8
    end
end

@testset "Tetrahedron Interpolation" begin
    vertices = [
        0 1 0 0
        0 0 1 0
        0 0 0 1
    ] * 1.0
    element_type = Norma.TETRA4
    x1 = zeros(3)
    ξ1 = Norma.map_to_parametric(element_type, vertices, x1)
    x2 = ones(3) / 3.0
    ξ2 = Norma.map_to_parametric(element_type, vertices, x2)
    x3 = [1.0, 0.0, 0.0]
    ξ3 = Norma.map_to_parametric(element_type, vertices, x3)
    ξ4 = [0.4, 0.3, 0.2]
    ξ5 = [0.0, 0.5, 0.5]
    ξ6 = [1.0, 1.0, 1.0001]
    x4 = [0.5, 0.5, 0.5]
    x5 = [0.0, 0.0, 0.5]
    x6 = x2 * (1.0 + 1.0e-07)
    @test norm(ξ1) ≈ 0.0 atol = 1.0e-08
    @test norm(ξ2) ≈ sqrt(3.0) / 3.0 atol = 1.0e-08
    @test norm(ξ3) ≈ 1.0 atol = 1.0e-08
    @test Norma.is_inside_parametric(element_type, ξ4) == true
    @test Norma.is_inside_parametric(element_type, ξ5) == true
    @test Norma.is_inside_parametric(element_type, ξ6) == false
    @test Norma.is_inside(element_type, vertices, x4)[2] == false
    @test Norma.is_inside(element_type, vertices, x5)[2] == true
    @test Norma.is_inside(element_type, vertices, x6)[2] == true
    # Points outside a face through the first vertex, where one coordinate is negative
    for k in 1:3
        ξ7 = [0.3, 0.3, 0.3]
        ξ7[k] = -0.05
        @test Norma.is_inside_parametric(element_type, ξ7) == false
        @test Norma.is_inside(element_type, vertices, ξ7)[2] == false
        @test Norma.is_inside(element_type, vertices, ξ7, 0.1)[2] == true
    end
end

@testset "Hexahedron Interpolation" begin
    vertices = [
        -1 1 1 -1 -1 1 1 -1
        -1 -1 1 1 -1 -1 1 1
        -1 -1 -1 -1 1 1 1 1
    ] * 0.5
    element_type = Norma.HEX8
    x1 = zeros(3)
    ξ1 = Norma.map_to_parametric(element_type, vertices, x1)
    x2 = 0.5 * ones(3)
    ξ2 = Norma.map_to_parametric(element_type, vertices, x2)
    x3 = -0.5 * ones(3)
    ξ3 = Norma.map_to_parametric(element_type, vertices, x3)
    ξ4 = [0.1, 0.5, 0.9]
    ξ5 = [-1.0, 1.0, 1.0]
    ξ6 = [1.0, 1.0, 1.0001]
    x4 = [0.4, 0.5, 0.6]
    x5 = [-0.5, 0.0, 0.5]
    x6 = [0.5, 0.5, 0.5] * (1.0 + 1.0e-07)
    @test norm(ξ1) ≈ 0.0 atol = 1.0e-08
    @test norm(ξ2 - ones(3)) ≈ 0.0 atol = 1.0e-08
    @test norm(ξ3 + ones(3)) ≈ 0.0 atol = 1.0e-08
    @test Norma.is_inside_parametric(element_type, ξ4) == true
    @test Norma.is_inside_parametric(element_type, ξ5) == true
    @test Norma.is_inside_parametric(element_type, ξ6) == false
    @test Norma.is_inside(element_type, vertices, x4)[2] == false
    @test Norma.is_inside(element_type, vertices, x5)[2] == true
    @test Norma.is_inside(element_type, vertices, x6)[2] == true
end

# Piecewise-linear interpolation of a partner time history, used by the
# Schwarz exchange of subcycled and windowed stops. The query must be
# interpolated on its own segment of the history: an indexing error once
# returned the end-of-history value for every query.
@testset "Time History Interpolation" begin
    th2 = [0.0, 1.0]
    vh2 = [[0.0], [10.0]]
    @test Norma.interpolate(th2, vh2, 0.25) ≈ [2.5]
    th5 = collect(0.0:0.25:1.0)
    kinked = [[abs(t - 0.5)] for t in th5]
    @test Norma.interpolate(th5, kinked, 0.30) ≈ [0.2]
    @test Norma.interpolate(th5, kinked, 0.0) ≈ [0.5]
    @test Norma.interpolate(th5, kinked, 1.0) ≈ [0.5]
end

# Exodus writers differ in the case of element type names: Cubit writes
# "tetra10" and "hex8". An unknown name is reported as the mesh gives it.
@testset "Element Type Names In Any Case" begin
    for (name, element_type) in (("tetra10", Norma.TETRA10), ("Hex8", Norma.HEX8), ("TETRA4", Norma.TETRA4))
        @test Norma.element_type_from_string(name) == element_type
    end
    Norma.NORMA_TEST_MODE[] = true
    message = try
        Norma.element_type_from_string("wedge6")
        ""
    catch error
        error isa Norma.NormaAbortException || rethrow()
        error.msg
    finally
        Norma.NORMA_TEST_MODE[] = false
    end
    @test occursin("wedge6", message)
end
