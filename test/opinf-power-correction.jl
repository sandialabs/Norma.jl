using LinearAlgebra
@testset "Regularized OpInf boundary power correction" begin
    b = [1.0, -2.0, 3.0]
    v = [0.4, 0.2, -0.1]
    target = 0.7
    epsilon = 1e-3
    corrected, jac = Norma.opinf_power_correction(b, v, target, epsilon)
    defect = target - dot(v, b)
    @test target - dot(v, corrected) ≈ epsilon / (dot(v, v) + epsilon) * defect
    @test norm(corrected - b) <= abs(defect) / (2sqrt(epsilon))
    @test first(Norma.opinf_power_correction(b, zeros(3), target, epsilon)) == b
    @test first(Norma.opinf_power_correction(b, v, dot(v, b), epsilon)) ≈ b
    h = 1e-6
    for j in eachindex(v)
        dv = zeros(3)
        dv[j] = h
        plus = first(Norma.opinf_power_correction(b, v + dv, target, epsilon))
        minus = first(Norma.opinf_power_correction(b, v - dv, target, epsilon))
        @test jac[:, j] ≈ (plus - minus) / (2h) rtol=1e-6
    end
end
