using LinearAlgebra
@testset "NN OpInf work-conjugate interface transfer" begin
    basis = reshape(sin.(collect(1.0:36.0)), 3, 4, 3)
    nodes = [4, 2]
    B = Norma.opinf_interface_basis(basis, nodes)
    P = [0.75 0.25; 0.0 1.0; 0.3 0.7]
    T = kron(P, Matrix{Float64}(I, 3, 3))
    v = [0.3, -0.4, 0.9]
    reaction = cos.(collect(1.0:9.0))
    @test B * v ≈ vec(reshape(reshape(basis, 12, 3) * v, 3, 4)[:, nodes])
    f = -B' * T' * reaction
    @test dot(T * B * v, reaction) + dot(v, f) ≈ 0.0 atol=1e-13
end
