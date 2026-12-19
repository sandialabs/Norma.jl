# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Geometrically exact beams (src/beam_elements.jl): the rotation maps, the
# element tangent and its invariance under rigid rotation, the deflection of a
# cantilever, the bending of a beam into a circle, the 45-degree bend, the
# lowest bending frequency with the implicit and the explicit integrator, the
# tumbling of a free beam, and the input checks.

using Exodus
using LinearAlgebra
using Random
using StaticArrays

# A beam through the points position(s), s in [0, 1].
function write_beam(path, n; quadratic=false, position=s -> [s, 0.0, 0.0])
    parameters = reshape(collect(range(0.0, 1.0, n + 1)), 1, :)
    connectivity = [e + a - 1 for a in 1:2, e in 1:n]
    quadratic && ((parameters, connectivity) = quadratic_mesh(parameters, connectivity))
    coords = reduce(hcat, [Float64.(position(s)) for s in vec(parameters)])
    sets = [("all", collect(axes(coords, 2))), ("root", [1]), ("tip", [n + 1])]
    write_structural_mesh(path, quadratic ? "BAR3" : "BAR2", coords, connectivity, sets)
    return nothing
end

function beam_input(
    name; E=1.0e6, ν=0.0, ρ=1.0, section, clamped=true, loads=[], velocities=[], dynamic=nothing, Δt=1.0, stop=1.0
)
    input = structural_input(name, merge(Dict{String,Any}("type" => "beam"), section); dynamic, Δt, stop)
    elastic = input["model"]["material"]["elastic"]
    merge!(elastic, Dict("elastic modulus" => E, "Poisson's ratio" => ν, "density" => ρ))
    condition(set, c, f) = Dict{String,Any}("node set" => set, "component" => c, "function" => f)
    components = ("x", "y", "z", "rotation x", "rotation y", "rotation z")
    delete!(input, "boundary conditions")
    conditions = Dict{String,Any}()
    clamped && (conditions["Dirichlet"] = [condition("root", c, "0.0") for c in components])
    isempty(loads) || (conditions["Nodal load"] = [condition(l...) for l in loads])
    isempty(conditions) || (input["boundary conditions"] = conditions)
    isempty(velocities) ||
        (input["initial conditions"] = Dict{String,Any}("velocity" => [condition(v...) for v in velocities]))
    return input
end

function square_section(h; J=h^4 / 6)
    return Dict{String,Any}("area" => h^2, "second moments of area" => h^4 / 12, "torsion constant" => J)
end

random_rotation(rng, angle) = Norma.rotation_exponential(angle * normalize(SVector{3}(randn(rng, 3))))

@testset "Beam Rotation Maps" begin
    rng = MersenneTwister(1)
    for angle in (1.0e-9, 1.0e-3, 9.9e-3, 1.01e-2, 1.0, 3.0)
        v = angle * normalize(SVector{3}(randn(rng, 3)))
        R = Norma.rotation_exponential(v)
        @test R' * R ≈ I atol = 1.0e-14
        @test R ≈ exp(Matrix(Norma.cross_matrix(v))) atol = 1.0e-13
        @test Norma.rotation_logarithm(R) ≈ v rtol = 1.0e-12
        dv = 1.0e-6 * SVector{3}(randn(rng, 3))
        increment = Norma.rotation_logarithm(Norma.rotation_exponential(v - dv)' * Norma.rotation_exponential(v + dv))
        @test increment ≈ 2 * Norma.exponential_derivative(v) * dv rtol = 1.0e-7
    end
end

@testset "Beam Element" begin
    rng = MersenneTwister(2)
    material = structural_material("Saint-Venant Kirchhoff", 0.3)
    entry = Dict{String,Any}(
        "type" => "beam",
        "area" => 0.02,
        "second moments of area" => [2.0e-5, 5.0e-5],
        "torsion constant" => 4.0e-5,
        "orientation" => [0.1, 1.0, 0.3],
    )
    section = Norma.BeamSection(
        Dict{String,Any}("structural elements" => Dict{String,Any}("b" => entry)), "b", material
    )
    for (type, X) in (
        (Norma.BAR2, (SVector(0.0, 0.0, 0.0), SVector(0.9, 0.1, 0.2))),
        (Norma.BAR3, (SVector(0.0, 0.0, 0.0), SVector(0.9, 0.1, 0.2), SVector(0.46, 0.09, 0.07))),
    )
        NN = length(X)
        N, dN, w = Norma.isoparametric(type, NN - 1)
        geometry = Norma.BeamGeometry(X, Norma.nodal_frames(X, section.axis), N, dN, w)
        strains = SVector(ntuple(p -> Norma.beam_strain(X, geometry.frames, geometry.N[p], geometry.dN[p]), NN - 1))
        R = ntuple(_ -> random_rotation(rng, 0.4), NN)
        q = SVector{6 * NN}(0.1 * randn(rng, 6 * NN))
        force(p, R) = Norma.beam_force(section, geometry, strains, R, p)
        f = force(q, R)
        K = Norma.beam_stiffness(section, geometry, strains, R, q)
        # The force is the derivative of the energy with respect to the
        # displacements and to a rotation applied after the present one.
        function energy(δ)
            x = ntuple(a -> X[a] + Norma.triple(q, a) + Norma.triple(δ, a), NN)
            Λ = ntuple(NN) do a
                rotation = Norma.rotation_exponential(Norma.triple(q, NN + a))
                return R[a] * rotation * Norma.rotation_exponential(Norma.triple(δ, NN + a)) * geometry.frames[a]
            end
            return Norma.beam_energy(section, geometry, strains, x, Λ)
        end
        for i in 1:(6 * NN)
            h = 1.0e-5
            e = SVector(ntuple(j -> h * (i == j), 6 * NN))
            @test f[i] ≈ (energy(e) - energy(-e)) / (2 * h) atol = 1.0e-7 * norm(f)
        end
        for _ in 1:3
            d = SVector{6 * NN}(randn(rng, 6 * NN))
            h = 1.0e-6
            @test K * d ≈ (force(q + h * d, R) - force(q - h * d, R)) / (2 * h) rtol = 1.0e-7
        end
        # A rigid rotation Q of the deformed element turns the forces and
        # leaves the moments, which are components in the rotated frames.
        Q = random_rotation(rng, 2.0)
        moved = vcat(
            ntuple(a -> Q * (X[a] + Norma.triple(q, a)) - X[a], NN)..., ntuple(a -> Norma.triple(q, NN + a), NN)...
        )
        rotated = force(moved, ntuple(a -> Q * R[a], NN))
        expected = vcat(ntuple(a -> Q * Norma.triple(f, a), NN)..., ntuple(a -> Norma.triple(f, NN + a), NN)...)
        @test rotated ≈ expected rtol = 1.0e-10
        # No force under a rigid motion of the undeformed element.
        rigid = vcat(ntuple(a -> Q * X[a] - X[a], NN)..., zeros(SVector{3 * NN}))
        @test norm(force(rigid, ntuple(_ -> Q, NN))) < 1.0e-9 * norm(f)
    end
end

tip_position(sim, n) = sim.model.reference[:, n + 1] + sim.model.displacement[:, n + 1]

# P L³ / (3 E I) + P L / (k G A) for small deflections, with the bending and
# the shear stiffness of each axis.
@testset "Beam Cantilever Deflection" begin
    L, P, E, ν = 2.0, 1.0e-4, 1.0e6, 0.25
    section = Dict{String,Any}(
        "area" => 0.02,
        "second moments of area" => [6.0e-5, 2.0e-5],
        "torsion constant" => 5.0e-5,
        "shear correction factors" => [0.8, 0.7],
        "orientation" => [0.0, 1.0, 0.0],
    )
    G = E / (2 * (1 + ν))
    for quadratic in (false, true)
        n = quadratic ? 2 : 32
        write_beam("beam.g", n; quadratic, position=s -> [L * s, 0.0, 0.0])
        # A force along axis 1 (y) bends about axis 2, and the reverse.
        for (component, i, I, k) in (("y", 2, 2.0e-5, 0.8), ("z", 3, 6.0e-5, 0.7))
            sim = Norma.run(beam_input("beam"; E, ν, section, loads=[("tip", component, "$P")]))
            exact = P * L^3 / (3 * E * I) + P * L / (k * G * section["area"])
            @test sim.model.displacement[i, n + 1] ≈ exact rtol = (quadratic ? 1.0e-6 : 3.0e-4)
        end
        sim = Norma.run(beam_input("beam"; E, ν, section, loads=[("tip", "rotation x", "$P")]))
        rotation = Norma.nodal_rotations(sim.model)[1][:, n + 1]
        @test rotation ≈ [P * L / (G * section["torsion constant"]), 0, 0] rtol = 1.0e-8
        resultant = sim.model.blocks[1].beam.resultants[1, 1]
        @test resultant ≈ [0, 0, 0, 0, 0, P] atol = 1.0e-10
    end
end

# The end moment 2 π E I / L bends the beam into a circle. The elements carry
# the constant moment exactly, so the tip returns to the root.
@testset "Beam End Moment" begin
    L, E, h = 1.0, 1.2e7, 0.1
    M = 2π * E * h^4 / 12 / L
    for quadratic in (false, true)
        n = quadratic ? 5 : 10
        write_beam("beam.g", n; quadratic)
        sim = Norma.run(
            beam_input("beam"; E, section=square_section(h), loads=[("tip", "rotation z", "$M * t")], Δt=0.1)
        )
        @test norm(tip_position(sim, n)) < 1.0e-8
        @test sim.model.strain_energy ≈ M^2 * L / (2 * E * h^4 / 12) rtol = 1.0e-8
        angle = sim.model.rotations.accumulated[3, n + 1]
        @test angle ≈ 2π rtol = 1.0e-9
    end
    # The same rotation prescribed at the tip instead of the moment.
    n = 10
    write_beam("beam.g", n)
    input = beam_input("beam"; E, section=square_section(h), Δt=0.1)
    for c in ("x", "y", "z")
        push!(
            input["boundary conditions"]["Dirichlet"],
            Dict{String,Any}(
                "node set" => "tip", "component" => "rotation $c", "function" => c == "z" ? "2*pi*t" : "0.0"
            ),
        )
    end
    sim = Norma.run(input)
    @test norm(tip_position(sim, n)) < 1.0e-8
    @test norm(sim.model.blocks[1].beam.resultants[1, 1][4:6]) ≈ M rtol = 1.0e-8
end

# A circular arc of 45 degrees and radius 100 in the plane z = 0, clamped at
# one end with a force of 600 along z at the other (Bathe and Bolourchi 1979).
@testset "Beam 45-Degree Bend" begin
    arc(s) = 100 * [1 - cos(s * π / 4), sin(s * π / 4), 0.0]
    tips = Dict{Tuple{Int,Bool},Vector{Float64}}()
    for (n, quadratic) in ((8, false), (16, false), (32, false), (4, true), (8, true), (16, true))
        write_beam("beam.g", n; quadratic, position=arc)
        input = beam_input("beam"; E=1.0e7, section=square_section(1.0), loads=[("tip", "z", "600.0 * t")], Δt=0.125)
        # Roundoff in positions of order 100 leaves a residual of about 1e-8.
        input["solver"]["absolute tolerance"] = 1.0e-6
        tips[(n, quadratic)] = tip_position(Norma.run(input), n)
    end
    # The tip of eight straight elements of Simo and Vu-Quoc (1986).
    @test tips[(8, false)] ≈ [15.79, 47.23, 53.37] rtol = 2.0e-3
    # Orders of convergence 2 and at least 3 toward the finest quadratic mesh.
    reference = tips[(16, true)]
    linear = [norm(tips[(n, false)] - reference) for n in (8, 16, 32)]
    quadratic = [norm(tips[(n, true)] - reference) for n in (4, 8)]
    @test all(linear[1:2] ./ linear[2:3] .> 3.6)
    @test quadratic[1] / quadratic[2] > 8
    @test quadratic[2] < 2.0e-3
end

# The lowest bending frequency of a slender cantilever after Euler and
# Bernoulli, (1.8751/L)² sqrt(E I / (ρ A)). The beam starts at rest under a
# force at the tip that is too small to rotate it, and moves with the period of
# the lowest mode.
@testset "Beam Bending Frequency" begin
    L, E, ρ, h = 1.0, 1.0e7, 1000.0, 0.02
    ω = (1.8751040687 / L)^2 * sqrt(E * h^2 / 12 / ρ)
    period = 2π / ω
    for dynamic in (:implicit, :explicit), quadratic in (false, true)
        n = quadratic ? 6 : 12
        write_beam("beam.g", n; quadratic)
        shape = "1.0e-3 * x^2 * (3.0 - x)"
        slope = "-1.0e-3 * (6.0 * x - 3.0 * x^2)"
        input = beam_input(
            "beam";
            E,
            ρ,
            section=square_section(h),
            velocities=[("all", "z", shape), ("all", "rotation y", slope)],
            dynamic,
            Δt=dynamic == :implicit ? period / 200 : 1.0e-4,
            stop=1.1 * period,
        )
        sim = Norma.create_simulation(input)
        Norma.initialize(sim)
        initial_energy = sim.integrator.kinetic_energy
        times, values = Float64[], Float64[]
        Norma.SOLVE_ITERATION_OBSERVER[] = (model, iteration) -> begin
            push!(times, model.time)
            push!(values, model.displacement[3, n + 1])
        end
        try
            Norma.run(sim)
        finally
            Norma.SOLVE_ITERATION_OBSERVER[] = nothing
        end
        last_of_time = [k == length(times) || times[k + 1] > times[k] for k in eachindex(times)]
        τ, w = times[last_of_time], values[last_of_time]
        crossings = [
            τ[k] - w[k] * (τ[k + 1] - τ[k]) / (w[k + 1] - w[k]) for
            k in 1:(length(w) - 1) if w[k] * w[k + 1] < 0 && τ[k] > 0.2 * period
        ]
        @test length(crossings) == 2
        @test crossings[2] / period ≈ 1.0 atol = (quadratic ? 5.0e-4 : 2.0e-3)
        energy = sim.integrator.stored_energy + sim.integrator.kinetic_energy
        @test energy ≈ initial_energy rtol = 1.0e-3
    end
end

# A free beam with different inertias about its three axes tumbles without
# external moments.
@testset "Beam Free Tumbling" begin
    function angular_momentum(sim)
        m, r = sim.model, sim.model.rotations
        k = num = length(r.column)
        v = vec(m.velocity)
        p = reshape(m.mass * v, 3, :)
        x = m.reference + m.displacement
        H = sum(cross(x[:, a], p[:, a]) for a in 1:num)
        return H + sum(r.R[k] * p[:, num + k] for k in eachindex(r.node))
    end
    drift = Float64[]
    for Δt in (4.0e-3, 2.0e-3)
        n = 4
        write_beam("beam.g", n; position=s -> [s - 0.5, 0.0, 0.0])
        section = Dict{String,Any}(
            "area" => 0.06,
            "second moments of area" => [2.0e-3, 5.0e-4],
            "torsion constant" => 2.0e-3,
            "orientation" => [0.0, 1.0, 0.0],
        )
        # The velocity ω × x for ω = (6, 5, 1).
        velocities = [
            ("all", "y", "1.0 * x"),
            ("all", "z", "-5.0 * x"),
            ("all", "rotation x", "6.0"),
            ("all", "rotation y", "5.0"),
            ("all", "rotation z", "1.0"),
        ]
        input = beam_input(
            "beam"; E=1.0e7, ρ=1000.0, section, clamped=false, velocities, dynamic=:implicit, Δt, stop=1.0
        )
        sim = Norma.create_simulation(input)
        Norma.initialize(sim)
        H = angular_momentum(sim)
        E0 = sim.integrator.kinetic_energy + sim.integrator.stored_energy
        Norma.finalize_writing(sim)
        sim = Norma.run(input)
        push!(drift, norm(angular_momentum(sim) - H) / norm(H))
        E1 = sim.integrator.kinetic_energy + sim.integrator.stored_energy
        @test abs(E1 - E0) / E0 < 1.2e-4 * (Δt / 1.0e-3)^2 / 4
    end
    # The spatial angular momentum is conserved to second order in the step.
    @test drift[1] < 4.0e-4
    @test drift[1] / drift[2] > 3.5
end

# A horizontal cantilever released under its weight until its tip has moved by
# 0.9 of its length: the two integrators agree although their rotational
# inertias and time steps differ, and the stored rotations stay orthogonal.
@testset "Beam Large Rotation Dynamics" begin
    n = 8
    write_beam("beam.g", n; quadratic=true)
    tips = map((:implicit, :explicit)) do dynamic
        input = beam_input("beam"; ρ=1000.0, section=square_section(0.05), dynamic, Δt=1.0e-3, stop=0.5)
        input["model"]["body acceleration"] = [0.0, 0.0, -20.0]
        sim = Norma.run(input)
        @test maximum(norm(R' * R - I) for R in sim.model.rotations.R) < 1.0e-14
        return tip_position(sim, n)
    end
    @test norm(tips[1] - [1.0, 0.0, 0.0]) > 0.9
    @test norm(tips[1] - tips[2]) < 4.0e-3
end

@testset "Beam Output And Input Checks" begin
    n = 4
    write_beam("beam.g", n)
    section = square_section(0.1)
    loads = [("tip", "x", "2.0"), ("tip", "rotation z", "1.0 * t")]
    input = beam_input("beam"; section, loads)
    input["Exodus output interval"] = 1.0
    sim = Norma.run(input)
    exo = Exodus.ExodusDatabase("beam.e", "r")
    read_nodal(name) = Exodus.read_values(exo, Exodus.NodalVariable, 2, name)
    @test read_nodal("rotation_z") ≈ Norma.nodal_rotations(sim.model)[1][3, :]
    @test read_nodal("disp_x") ≈ sim.model.displacement[1, 1:(n + 1)]
    force = Exodus.read_values(exo, Exodus.ElementVariable, 2, 1, "section_force_3_1")
    @test all(f -> 1.9 < f < 2.0, force)
    Exodus.close(exo)
    # The weight of the beam is the sum of the body force, and the critical
    # step of central difference is that of the element frequencies.
    explicit = beam_input("beam"; section, dynamic=:explicit)
    explicit["model"]["body acceleration"] = [0.0, 0.0, -2.0]
    sim = Norma.create_simulation(explicit)
    Norma.evaluate(sim.model, sim.integrator, sim.solver)
    @test sum(sim.model.body_force) ≈ -2.0 * 0.1^2 rtol = 1.0e-12
    @test minimum(sim.model.lumped_mass) > 0.0
    element_step = Norma.critical_time_step(sim.integrator, sim.model)
    @test 0.0 < element_step <= 1.0 / n / sqrt(1.0e6)
    Norma.finalize_writing(sim)

    altered(change!) = (bad=deepcopy(input); change!(bad); bad)
    entry(bad) = bad["model"]["structural elements"]["body"]
    rejected = (
        bad -> delete!(entry(bad), "torsion constant"),
        bad -> delete!(entry(bad), "second moments of area"),
        bad -> (entry(bad)["area"] = -1.0),
        bad -> (entry(bad)["second moments of area"] = [1.0e-5, 2.0e-5]),
        bad -> (entry(bad)["orientation"] = [1.0, 0.0, 0.0]),
        bad -> (bad["model"]["material"]["elastic"]["model"] = "neohookean"),
        bad -> (bad["solver"]["linear solver"] = "cg"),
        bad -> push!(
            get!(bad, "initial conditions", Dict{String,Any}("displacement" => [])) |> c -> c["displacement"],
            Dict{String,Any}("node set" => "tip", "component" => "rotation x", "function" => "0.1"),
        ),
    )
    Norma.NORMA_TEST_MODE[] = true
    try
        for change! in rejected
            @test_throws Norma.NormaAbortException Norma.run(altered(change!))
        end
        # A rotation component needs the nodes of a beam.
        write_cable("cable.g", 2, 1.0)
        cable = structural_input("cable", Dict{String,Any}("type" => "cable", "area" => 0.01))
        push!(
            cable["boundary conditions"]["Dirichlet"],
            Dict{String,Any}("node set" => "ends", "component" => "rotation x", "function" => "0.0"),
        )
        @test_throws Norma.NormaAbortException Norma.create_simulation(cable)
    finally
        Norma.NORMA_TEST_MODE[] = false
    end
    rm("cable.g"; force=true)
    rm("beam.g"; force=true)
end
