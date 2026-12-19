# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Geometrically exact membranes and cables (src/structural_elements.jl):
# the condensed tangents against central differences, invariance under rigid
# motion, zero normal stress, the elastic catenary, uniform biaxial tension,
# and the lowest frequencies of a taut string and a taut square membrane with
# the implicit and the explicit integrator.

using Exodus
using LinearAlgebra
using Random
using StaticArrays
using YAML

function write_structural_mesh(path, type, coords, connectivity, node_sets)
    init = Exodus.Initialization{Int32}(
        Int32(3), Int32(size(coords, 2)), Int32(size(connectivity, 2)), Int32(1), Int32(length(node_sets)), Int32(0)
    )
    rm(path; force=true)
    exo = Exodus.ExodusDatabase{Int32,Int32,Int32,Float64}(path, "w", init)
    Exodus.write_coordinates(exo, coords)
    Exodus.write_block(exo, 1, type, Matrix{Int32}(connectivity))
    Exodus.write_name(exo, Block, 1, "body")
    for (k, (name, nodes)) in enumerate(node_sets)
        node_set = Exodus.NodeSet(Int32(k), Int32.(nodes))
        Exodus.write_set(exo, node_set)
        Exodus.write_name(exo, node_set, name)
    end
    Exodus.close(exo)
    return nothing
end

function write_cable(path, n, L; quadratic=false)
    coords = zeros(3, n + 1)
    coords[1, :] = range(0, L, n + 1)
    connectivity = [e + a - 1 for a in 1:2, e in 1:n]
    quadratic && ((coords, connectivity) = quadratic_mesh(coords, connectivity))
    type = quadratic ? "BAR3" : "BAR2"
    write_structural_mesh(path, type, coords, connectivity, [("all", axes(coords, 2)), ("ends", [1, n + 1])])
    return nothing
end

# A square of n × n quadrilaterals or 2 n² triangles in z = 0; the corner
# nodes inside are moved at random by `distortion` times half the edge.
function write_square(path, n, L; triangles=false, quadratic=false, distortion=0.0)
    node(i, j) = i + (n + 1) * (j - 1)
    rng = MersenneTwister(7)
    coords = zeros(3, (n + 1)^2)
    for j in 1:(n + 1), i in 1:(n + 1)
        interior = 1 < i ≤ n && 1 < j ≤ n
        shift = interior ? distortion * L / n * (rand(rng, 2) .- 0.5) : zeros(2)
        coords[1:2, node(i, j)] = [L * (i - 1) / n, L * (j - 1) / n] + shift
    end
    quads = [[node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)] for j in 1:n for i in 1:n]
    elements = triangles ? reduce(vcat, [[q[[1, 2, 3]], q[[1, 3, 4]]] for q in quads]) : quads
    connectivity = reduce(hcat, elements)
    quadratic && ((coords, connectivity) = quadratic_mesh(coords, connectivity))
    type = quadratic ? (triangles ? "TRI6" : "QUAD9") : (triangles ? "TRI3" : "SHELL4")
    edge = findall(x -> any(v -> min(abs(v), abs(v - L)) < 1.0e-9 * L, x[1:2]), collect(eachcol(coords)))
    write_structural_mesh(path, type, coords, connectivity, [("all", axes(coords, 2)), ("edge", edge)])
    return nothing
end

const STRUCTURAL_E = 1.0e6
const STRUCTURAL_ρ = 1000.0

function structural_input(name, section; model="Saint-Venant Kirchhoff", ν=0.0, dynamic=nothing, Δt=1.0, stop=1.0)
    integrator = Dict{String,Any}(
        "type" => "quasi static", "initial time" => 0.0, "final time" => stop, "time step" => Δt
    )
    solver = Dict{String,Any}(
        "type" => "Hessian minimizer",
        "step" => "full Newton",
        "minimum iterations" => 1,
        "maximum iterations" => 50,
        "relative tolerance" => 1.0e-12,
        "absolute tolerance" => 1.0e-9,
        "linear solver" => "direct",
    )
    if dynamic == :implicit
        merge!(integrator, Dict("type" => "Newmark", "β" => 0.25, "γ" => 0.5))
    elseif dynamic == :explicit
        merge!(integrator, Dict("type" => "central difference", "CFL" => 0.9, "γ" => 0.5))
        solver = Dict{String,Any}("type" => "explicit solver", "step" => "explicit")
    end
    zero_at(set) = [Dict{String,Any}("node set" => set, "component" => c, "function" => "0.0") for c in ("x", "y", "z")]
    return Dict{String,Any}(
        "type" => "single",
        "name" => name,
        "input mesh file" => "$name.g",
        "output mesh file" => "$name.e",
        "Exodus output interval" => 0,
        "CSV output interval" => 0,
        "model" => Dict{String,Any}(
            "type" => "solid mechanics",
            "structural elements" => Dict{String,Any}("body" => section),
            "material" => Dict{String,Any}(
                "blocks" => Dict{String,Any}("body" => "elastic"),
                "elastic" => Dict{String,Any}(
                    "model" => model,
                    "elastic modulus" => STRUCTURAL_E,
                    "Poisson's ratio" => ν,
                    "density" => STRUCTURAL_ρ,
                ),
            ),
        ),
        "time integrator" => integrator,
        "boundary conditions" => Dict{String,Any}("Dirichlet" => zero_at(name == "cable" ? "ends" : "edge")),
        "solver" => solver,
    )
end

function structural_material(model, ν; extra...)
    return Norma.create_material(
        merge(
            Dict{String,Any}(
                "model" => model, "elastic modulus" => STRUCTURAL_E, "Poisson's ratio" => ν, "density" => STRUCTURAL_ρ
            ),
            Dict{String,Any}(replace(string(k), "_" => " ") => v for (k, v) in extra),
        ),
    )
end

# Element force and stiffness at positions x, for unit section.
function structural_element(material, element_type, X, x)
    num_points = Norma.default_num_int_pts(element_type)
    N, dN, w = Norma.isoparametric(element_type, num_points)
    NN = size(N, 1)
    X, x = SMatrix{3,NN,Float64}(X), SMatrix{3,NN,Float64}(x)
    state = Norma.number_states(material) > 0 ? Norma.initial_state(material) : Float64[]
    f, K = zeros(MVector{3NN}), zeros(MMatrix{3NN,3NN})
    energy, σ = 0.0, zero(SVector{6,Float64})
    for p in 1:num_points
        dNdX, measure, G = Norma.tangential_gradients(dN[:, :, p], X)
        W, P, AA, _, σ = Norma.structural_response(material, G, dNdX, x, SMatrix{3,3,Float64,9}(I), state, 0.0, true)
        energy += W * measure * w[p]
        Norma.add_internal_force!(f, dNdX, P, measure * w[p])
        Norma.add_stiffness!(K, dNdX, AA, measure * w[p])
    end
    return energy, Vector(f), Matrix(K), σ
end

@testset "Structural Element Force And Tangent" begin
    rng = MersenneTwister(3)
    rotation = Matrix(qr(randn(rng, 3, 3)).Q)
    det(rotation) < 0 && (rotation[:, 1] .*= -1)
    tilt = Matrix(qr(randn(rng, 3, 3)).Q)
    det(tilt) < 0 && (tilt[:, 1] .*= -1)
    shapes = (
        (Norma.BAR2, [0.0 1.1; 0.0 0.0; 0.0 0.0]),
        (Norma.TRI3, [0.0 1.1 0.2; 0.0 0.1 0.9; 0.0 0.0 0.0]),
        (Norma.QUAD4, [0.0 1.1 1.0 -0.1; 0.0 0.1 1.2 0.9; 0.0 0.0 0.0 0.1]),
    )
    # The quadratic elements with curved edges.
    quadratics = map(zip((Norma.BAR3, Norma.TRI6, Norma.QUAD9), shapes)) do (type, (_, corners))
        curved, _ = quadratic_mesh(corners, reshape(1:size(corners, 2), :, 1); position=x -> x + 0.04 * randn(rng, 3))
        return type, curved
    end
    for model in ("neohookean", "Saint-Venant Kirchhoff", "hencky"), (element_type, shape) in (shapes..., quadratics...)
        material = structural_material(model, 0.3)
        X = tilt * shape
        x = rotation * (1.1 * X + 0.05 * randn(rng, size(X)...)) .+ [1.0, 2.0, 3.0]
        energy, f, K, _ = structural_element(material, element_type, X, x)
        h = 1.0e-6
        f_difference, K_difference = zero(f), zero(K)
        for i in eachindex(x)
            xp, xm = copy(x), copy(x)
            xp[i] += h
            xm[i] -= h
            ep, fp, _, _ = structural_element(material, element_type, X, xp)
            em, fm, _, _ = structural_element(material, element_type, X, xm)
            f_difference[i] = (ep - em) / 2h
            K_difference[:, i] = (fp - fm) / 2h
        end
        @test f ≈ f_difference rtol = 1.0e-7
        @test K ≈ K_difference rtol = 1.0e-7
        @test K ≈ K' rtol = 1.0e-12
        # A rigid motion leaves the energy and rotates the force.
        energy_rotated, f_rotated, _, _ = structural_element(material, element_type, X, rotation * x .+ 5.0)
        @test energy_rotated ≈ energy rtol = 1.0e-12
        @test reshape(f_rotated, 3, :) ≈ rotation * reshape(f, 3, :) rtol = 1.0e-11
        @test norm(structural_element(material, element_type, X, rotation * X)[2]) < 1.0e-9 * STRUCTURAL_E
    end
    # Plastic membrane and cable: the Cauchy stress has no normal component.
    material = structural_material("j2 plasticity", 0.3; yield_stress=1.0e4, hardening_modulus=1.0e5)
    X = shapes[3][2] .* [1.0, 1.0, 0.0]
    σ = structural_element(material, Norma.QUAD4, X, [1.05, 1.02, 1.0] .* X)[4]
    @test maximum(abs, σ[[3, 4, 5]]) < 1.0e-8 * abs(σ[1])
    σ = structural_element(material, Norma.BAR2, shapes[1][2], 1.05 * shapes[1][2])[4]
    @test maximum(abs, σ[2:6]) < 1.0e-8 * σ[1]
end

@testset "Structural Zero Normal Stress" begin
    normal_axis, identity3 = SVector(0.0, 0.0, 1.0), SMatrix{3,3,Float64,9}(I)
    function response(material, a, b)
        Fs = SMatrix{3,3,Float64,9}(a, 0, 0, 0.3, b, 0, 0, 0, 0)
        normal = cross(Fs[:, 1], Fs[:, 2])
        state = Norma.number_states(material) > 0 ? Norma.initial_state(material) : Float64[]
        return Norma.membrane_response(material, Fs, normal_axis, normal, identity3, state, 0.0, true)
    end
    # From the volume-preserving start alone the Hencky material fails at a
    # stretch of 0.3.
    for model in ("neohookean", "hencky"), a in (0.3, 1.0, 5.0), b in (0.3, 1.0, 5.0)
        _, P, AA, _, _ = response(structural_material(model, 0.3), a, b)
        @test norm(P * normal_axis) < 1.0e-9 * STRUCTURAL_E
    end
    for a in (0.7, 1.0, 1.5), b in (0.7, 1.0, 1.5)
        material = structural_material("j2 plasticity", 0.3; yield_stress=1.0e4, hardening_modulus=1.0e5)
        @test norm(response(material, a, b)[2] * normal_axis) < 1.0e-9 * STRUCTURAL_E
    end
    # Saint-Venant Kirchhoff: no solution of positive thickness beyond
    # E₁₁ + E₂₂ = (1 - ν)/(2ν), and for the cable beyond E₁₁ = 1/(2ν).
    material = structural_material("Saint-Venant Kirchhoff", 0.3)
    @test response(material, 1.2, 1.2)[5][3, 3] > 0.0
    @test_throws Norma.NormalStressError response(material, 2.0, 2.0)
    limit = sqrt(1 + 1 / 0.3)
    @test Norma.cable_response(material, 0.98 * limit, Float64[], 0.0)[5] > 0.0
    @test_throws Norma.NormalStressError Norma.cable_response(material, 1.02 * limit, Float64[], 0.0)
end

# Horizontal reaction and sag of an elastic cable of unstressed length L
# between supports at distance L under its weight w per unit of that length,
# for the axial force A E λ(λ² - 1)/2 of the Saint-Venant Kirchhoff material
# at Poisson's ratio zero: with the axial force N(s) = √(H² + w²s²), s from
# midspan, dx/ds = λ H/N and dz/ds = λ w s/N.
function catenary(L, w, EA)
    function stretch(N)
        λ = 1.0 + N / EA
        for _ in 1:50
            λ -= (λ * (λ^2 - 1) / 2 - N / EA) / ((3λ^2 - 1) / 2)
        end
        return λ
    end
    n = 2000
    s = range(0, L / 2, n + 1)
    simpson = [
        if k in (1, n + 1)
            1.0
        elseif iseven(k)
            4.0
        else
            2.0
        end for k in 1:(n + 1)
    ] * step(s) / 3
    integrate(g) = sum(simpson .* g.(s))
    half_span(H) = integrate(s -> (N=hypot(H, w * s); stretch(N) * H / N))
    a, b = 1.0e-8 * w * L, EA
    for _ in 1:200
        H = sqrt(a * b)
        half_span(H) > L / 2 ? (b = H) : (a = H)
    end
    H = sqrt(a * b)
    return H, integrate(s -> (N=hypot(H, w * s); stretch(N) * w * s / N))
end

# Relative errors of the sag and of the horizontal reaction with n elements.
function catenary_errors(n, L, area, g, H, sag; quadratic)
    write_cable("cable.g", n, L; quadratic)
    input = structural_input("cable", Dict{String,Any}("type" => "cable", "area" => area))
    input["model"]["body acceleration"] = [0.0, 0.0, -g]
    # The straight unstressed cable has no transverse stiffness, so the
    # iteration starts from a sagging one.
    input["initial conditions"] = Dict{String,Any}(
        "displacement" => [Dict{String,Any}("node set" => "all", "component" => "z", "function" => "-sin(pi*x/$L)")]
    )
    sim = Norma.run(input)
    @test sim.failed == false
    return abs(-minimum(sim.model.displacement[3, :]) / sag - 1), abs(abs(sim.model.internal_force[1]) / H - 1)
end

@testset "Structural Cable Catenary" begin
    L, area, g = 10.0, 0.01, 9.81
    H, sag = catenary(L, STRUCTURAL_ρ * area * g, STRUCTURAL_E * area)
    # The mean order of convergence of the sag and the reaction: 2 for the
    # linear element and at least 3 for the quadratic one.
    for (quadratic, order, bound) in ((false, 1.8, 2.0e-3), (true, 3.0, 2.0e-5))
        errors = map(n -> catenary_errors(n, L, area, g, H, sag; quadratic), quadratic ? (4, 8, 16) : (8, 16, 32))
        for k in 1:2
            @test errors[3][k] < bound
            @test log2(errors[1][k] / errors[3][k]) / 2 > order
        end
    end
end
@testset "Structural Membrane Biaxial Tension" begin
    L, thickness, λ, ν = 2.0, 0.1, 1.3, 0.3
    for triangles in (false, true), quadratic in (false, true)
        write_square("membrane.g", 4, L; triangles, quadratic, distortion=0.5)
        input = structural_input(
            "membrane", Dict{String,Any}("type" => "membrane", "thickness" => thickness); model="neohookean", ν, Δt=0.5
        )
        input["boundary conditions"]["Dirichlet"] = [
            Dict{String,Any}("node set" => "edge", "component" => "x", "function" => "$(λ - 1) * t * x"),
            Dict{String,Any}("node set" => "edge", "component" => "y", "function" => "$(λ - 1) * t * y"),
            Dict{String,Any}("node set" => "all", "component" => "z", "function" => "0.0"),
        ]
        sim = Norma.run(input)
        model = sim.model
        @test model.displacement[1:2, :] ≈ (λ - 1) * model.reference[1:2, :] rtol = 1.0e-9
        # Plane stress state of the three-dimensional material by bisection on
        # the thickness stretch.
        material = model.materials[1]
        response(μ) = Norma.constitutive(material, SMatrix{3,3,Float64,9}(Diagonal([λ, λ, μ])))
        a, b = 0.3, 1.0
        for _ in 1:60
            c = (a + b) / 2
            response(c)[2][3, 3] > 0 ? (b = c) : (a = c)
        end
        W, P, _ = response(a)
        @test model.strain_energy ≈ W * L^2 * thickness rtol = 1.0e-9
        @test all(σ[1] ≈ P[1, 1] / (λ * a) for element in model.stress[1] for σ in element)
        @test all(abs(σ[3]) < 1.0e-9 * σ[1] for element in model.stress[1] for σ in element)
    end
end

# Release of the lowest mode of a structure stretched by λ, with an amplitude
# of 1e-4 of its length. The frequency is measured over one half period: the
# displacement of the middle node at a quarter of the period changes sign.

function quarter_period(input, name, node)
    crossing = Ref(NaN)
    last_point = Ref((0.0, NaN))
    sim = Norma.create_simulation(merge(input, Dict{String,Any}("name" => name)))
    Norma.initialize(sim)
    while !Norma.stop_evolve(sim)
        Norma.advance_control_time(sim)
        Norma.sync_control_time(sim)
        Norma.advance_control(sim)
        t, w = sim.controller.time, sim.model.displacement[3, node]
        t0, w0 = last_point[]
        isnan(crossing[]) && w0 > 0 && w ≤ 0 && (crossing[] = t0 + (t - t0) * w0 / (w0 - w))
        last_point[] = (t, w)
    end
    Norma.finalize_writing(sim)
    return crossing[], sim
end

@testset "Structural Taut String And Membrane Vibration" begin
    L, λ, amplitude = 2.0, 1.2, 1.0e-4
    stress = STRUCTURAL_E * λ * (λ^2 - 1) / 2
    # String: force P A, mass ρ A per unit reference length, so that the wave
    # speed in reference length is √(P/(ρ λ)) and the period 2L/c. Square
    # membrane at Poisson's ratio zero: the same speed in both directions,
    # period 2L/(c√2).
    speed = sqrt(stress / (STRUCTURAL_ρ * λ))
    # With the quadratic elements, half as many per edge.
    for dynamic in (:implicit, :explicit), kind in ("cable", "membrane"), variant in (:linear, :quadratic, :triangles)
        kind == "cable" && variant == :triangles && continue
        quadratic = variant != :linear
        n = quadratic ? 8 : 16
        period = kind == "cable" ? 2L / speed : sqrt(2) * L / speed
        if kind == "cable"
            write_cable("cable.g", n, L; quadratic)
            section = Dict{String,Any}("type" => "cable", "area" => 0.01)
            node, shape, components = n ÷ 2 + 1, "sin(pi*x/$L)", ("x",)
        else
            write_square("membrane.g", n, L; quadratic, triangles=variant == :triangles)
            section = Dict{String,Any}("type" => "membrane", "thickness" => 0.01)
            node, shape, components = (n + 1) * (n ÷ 2) + n ÷ 2 + 1, "sin(pi*x/$L)*sin(pi*y/$L)", ("x", "y")
        end
        input = structural_input(kind, section; dynamic, Δt=period / 200, stop=0.3 * period)
        edge = kind == "cable" ? "ends" : "edge"
        stretch(set) =
            [Dict{String,Any}("node set" => set, "component" => c, "function" => "$(λ - 1) * $c") for c in components]
        fixed = [
            Dict{String,Any}("node set" => edge, "component" => c, "function" => "0.0") for
            c in ("x", "y", "z") if c ∉ components
        ]
        input["boundary conditions"]["Dirichlet"] = vcat(stretch(edge), fixed)
        input["initial conditions"] = Dict{String,Any}(
            "displacement" => vcat(
                stretch("all"),
                [Dict{String,Any}("node set" => "all", "component" => "z", "function" => "$amplitude*$shape")],
            ),
        )
        quarter, sim = quarter_period(input, kind, node)
        @test sim.failed == false
        @test 4 * quarter ≈ period rtol = 5.0e-3
    end
end

# A free body without stress falls by b t²/2 at every node: the body force and
# the mass are consistent, with both integrators and every element.
@testset "Structural Free Fall" begin
    b, stop = -10.0, 0.02
    for dynamic in (:implicit, :explicit),
        kind in ("cable", "membrane"), triangles in (false, true),
        quadratic in (false, true)

        if kind == "cable"
            triangles && continue
            write_cable("cable.g", 3, 1.0; quadratic)
            section = Dict{String,Any}("type" => "cable", "area" => 0.01)
        else
            write_square("membrane.g", 3, 1.0; triangles, quadratic, distortion=0.5)
            section = Dict{String,Any}("type" => "membrane", "thickness" => 0.01)
        end
        input = structural_input(kind, section; dynamic, ν=0.3, Δt=1.0e-3, stop)
        delete!(input, "boundary conditions")
        input["model"]["body acceleration"] = [0.0, 0.0, b]
        sim = Norma.run(input)
        expected = zero(sim.model.displacement)
        expected[3, :] .= b * stop^2 / 2
        @test sim.model.displacement ≈ expected rtol = 1.0e-8
    end
end

@testset "Structural Stable Time Step And Input Checks" begin
    L, n = 2.0, 4
    write_cable("cable.g", n, L)
    input = structural_input("cable", Dict{String,Any}("type" => "cable", "area" => 0.01); dynamic=:explicit)
    sim = Norma.create_simulation(deepcopy(input))
    # Two-node element with lumped mass: 2/ω = h/√(E/ρ).
    expected = L / n / sqrt(STRUCTURAL_E / STRUCTURAL_ρ)
    for method in (:length, :eigenvalue)
        sim.integrator.stable_method = method
        @test Norma.critical_time_step(sim.integrator, sim.model) ≈ expected rtol = 1.0e-10
    end
    Norma.finalize_writing(sim)
    for triangles in (false, true), quadratic in (false, true)
        write_square("membrane.g", n, L; triangles, quadratic)
        membrane = structural_input(
            "membrane", Dict{String,Any}("type" => "membrane", "thickness" => 0.01); ν=0.3, dynamic=:explicit
        )
        membrane["model"]["body acceleration"] = [0.0, 0.0, -2.0]
        sim = Norma.create_simulation(membrane)
        sim.integrator.stable_method = :length
        length_step = Norma.critical_time_step(sim.integrator, sim.model)
        sim.integrator.stable_method = :eigenvalue
        eigenvalue_step = Norma.critical_time_step(sim.integrator, sim.model)
        triangles || @test length_step ≈ eigenvalue_step rtol = 1.0e-10
        @test 0.2 < eigenvalue_step / expected < 1.1
        # Lumped masses: positive, with the mass of the membrane as their sum.
        Norma.evaluate(sim.model, sim.integrator, sim.solver)
        @test minimum(sim.model.lumped_mass) > 0.0
        @test sum(sim.model.lumped_mass) ≈ 3 * STRUCTURAL_ρ * 0.01 * L^2 rtol = 1.0e-12
        @test sum(sim.model.constant_body_force) ≈ -2.0 * STRUCTURAL_ρ * 0.01 * L^2 rtol = 1.0e-12
        Norma.finalize_writing(sim)
    end
    missing_entry = deepcopy(input)
    delete!(missing_entry["model"], "structural elements")
    wrong_type = deepcopy(input)
    wrong_type["model"]["structural elements"]["body"]["type"] = "membrane"
    no_section = deepcopy(input)
    delete!(no_section["model"]["structural elements"]["body"], "area")
    linear = deepcopy(input)
    linear["model"]["material"]["elastic"]["model"] = "linear elastic"
    for bad in (missing_entry, wrong_type, no_section, linear)
        @test_throws ErrorException Norma.create_simulation(bad)
    end
    # A subdomain with structural elements is rejected.
    Norma.NORMA_TEST_MODE[] = true
    multi = Dict{String,Any}(
        "type" => "multi",
        "name" => "structural-multi",
        "domains" => ["cable.yaml"],
        "initial time" => 0.0,
        "final time" => 1.0,
        "time step" => 1.0,
        "minimum iterations" => 1,
        "maximum iterations" => 2,
        "relative tolerance" => 1.0e-8,
        "absolute tolerance" => 1.0e-8,
    )
    delete!(input, "name")
    YAML.write_file("cable.yaml", input)
    try
        Norma.create_simulation(multi)
        @test false
    catch error
        error isa Norma.NormaAbortException || rethrow()
        @test occursin("coupling of structural elements", error.msg)
    finally
        Norma.NORMA_TEST_MODE[] = false
    end
    rm("cable.yaml"; force=true)
    rm("cable.g"; force=true)
    rm("membrane.g"; force=true)
end
