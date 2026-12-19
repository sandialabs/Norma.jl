# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Follower pressure (src/follower_pressure.jl): the assembled tangent against
# central differences of the residual, its symmetry for a held edge and for a
# free edge, zero resultant on a closed surface, inflation of a sphere by the
# exact relation between pressure and stretch, the energy balance of a
# membrane in free inflation with both dynamic integrators, and the input
# checks.

using Exodus
using LinearAlgebra
using Random
using StaticArrays

function write_pressure_mesh(path, type, coords, connectivity, node_sets, sides)
    num_elements = size(connectivity, 2)
    init = Exodus.Initialization{Int32}(
        Int32(3), Int32(size(coords, 2)), Int32(num_elements), Int32(1), Int32(length(node_sets)), Int32(1)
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
    elements, locals = sides
    side_set = Exodus.SideSet(Int32(1), Int32.(elements), Int32.(locals), Int32[], Int32[])
    Exodus.write_set(exo, side_set)
    Exodus.write_name(exo, side_set, "face")
    Exodus.close(exo)
    return nothing
end

# A square membrane of unit edge with n × n quadrilaterals in z = 0.
function write_pressure_square(path, n; quadratic=false)
    node(i, j) = i + (n + 1) * (j - 1)
    coords = zeros(3, (n + 1)^2)
    for j in 1:(n + 1), i in 1:(n + 1)
        coords[1:2, node(i, j)] = [(i - 1) / n, (j - 1) / n]
    end
    quads = reduce(hcat, [[node(i, j), node(i + 1, j), node(i + 1, j + 1), node(i, j + 1)] for j in 1:n for i in 1:n])
    quadratic && ((coords, quads) = quadratic_mesh(coords, quads))
    edge = findall(x -> any(v -> min(v, 1 - v) < 1.0e-9, x[1:2]), collect(eachcol(coords)))
    sides = (1:(n ^ 2), fill(1, n^2))
    node_sets = [("all", axes(coords, 2)), ("edge", edge)]
    write_pressure_mesh(path, quadratic ? "SHELL9" : "SHELL4", coords, quads, node_sets, sides)
    return nothing
end

# One eighth of a unit sphere: the faces x = 1, y = 1 and z = 1 of a cube
# meshed by 2 n² triangles each and projected onto the sphere, with outward
# normals.
function write_pressure_sphere(path, n; quadratic=false)
    numbers = Dict{NTuple{3,Int},Int}()
    points = Vector{Float64}[]
    function number(key)
        return get!(numbers, key) do
            push!(points, normalize(tan.(collect(key) .* (pi / 4 / n))))
            return length(points)
        end
    end
    triangles = Vector{Int}[]
    for face in 1:3, i in 0:(n - 1), j in 0:(n - 1)
        key(a, b) = ntuple(d -> d == face ? n : (d == mod1(face + 1, 3) ? a : b), 3)
        q = number.([key(i, j), key(i + 1, j), key(i + 1, j + 1), key(i, j + 1)])
        push!(triangles, q[[1, 2, 3]], q[[1, 3, 4]])
    end
    coords, connectivity = reduce(hcat, points), reduce(hcat, triangles)
    quadratic && ((coords, connectivity) = quadratic_mesh(coords, connectivity; position=normalize))
    planes = [("n$c", findall(<(1.0e-12), coords[d, :])) for (d, c) in enumerate("xyz")]
    sides = (1:length(triangles), fill(1, length(triangles)))
    node_sets = [("all", axes(coords, 2)); planes]
    write_pressure_mesh(path, quadratic ? "TRI6" : "TRI3", coords, connectivity, node_sets, sides)
    return nothing
end

function prescribed(set, component, expression)
    return Dict{String,Any}("node set" => set, "component" => component, "function" => expression)
end

function pressure_input(name, pressure; type="membrane", follower=true, linear_solver="direct", model="neohookean")
    model_params = Dict{String,Any}(
        "type" => "solid mechanics",
        "material" => Dict{String,Any}(
            "blocks" => Dict{String,Any}("body" => "elastic"),
            "elastic" => Dict{String,Any}(
                "model" => model, "elastic modulus" => 1.0e6, "Poisson's ratio" => 0.3, "density" => 1000.0
            ),
        ),
    )
    type == "membrane" && (
        model_params["structural elements"] = Dict{String,Any}(
            "body" => Dict{String,Any}("type" => "membrane", "thickness" => 0.01)
        )
    )
    return Dict{String,Any}(
        "type" => "single",
        "name" => name,
        "input mesh file" => "$name.g",
        "output mesh file" => "$name.e",
        "Exodus output interval" => 0,
        "CSV output interval" => 0,
        "model" => model_params,
        "time integrator" =>
            Dict{String,Any}("type" => "quasi static", "initial time" => 0.0, "final time" => 1.0, "time step" => 0.25),
        "boundary conditions" => Dict{String,Any}(
            "Neumann pressure" =>
                [Dict{String,Any}("side set" => "face", "function" => pressure, "follower" => follower)],
        ),
        "solver" => Dict{String,Any}(
            "type" => "Hessian minimizer",
            "step" => "full Newton",
            "minimum iterations" => 1,
            "maximum iterations" => 30,
            "relative tolerance" => 1.0e-11,
            "absolute tolerance" => 1.0e-9,
            "linear solver" => linear_solver,
        ),
    )
end

function pressure_simulation(input)
    sim = Norma.create_simulation(input)
    sim.model.time = 1.0
    Norma.apply_bcs(sim)
    return sim
end

# Residual and tangent of the quasi-static problem at displacement u.
function residual_and_tangent(sim, u)
    sim.model.displacement .= u
    Norma.evaluate(sim.integrator, sim.solver, sim.model)
    return copy(sim.solver.gradient), copy(sim.solver.hessian)
end

function check_pressure_tangent(quadratic)
    write_pressure_square("sheet.g", 3; quadratic)
    rng = MersenneTwister(11)
    input = pressure_input("sheet", "2.0e4*t*(1 + x + 2*y)")
    sim = pressure_simulation(input)
    u = 0.1 * sim.model.reference + 0.05 * randn(rng, size(sim.model.reference))
    _, K = residual_and_tangent(sim, u)
    direction = randn(rng, length(u))
    h = 1.0e-6
    rp, _ = residual_and_tangent(sim, u + h * reshape(direction, 3, :))
    rm_, _ = residual_and_tangent(sim, u - h * reshape(direction, 3, :))
    @test K * direction ≈ (rp - rm_) / 2h rtol = 1.0e-6
    # The evaluation replaces the forces and does not accumulate them: the
    # forces after several evaluations are those of one.
    residual_and_tangent(sim, u)
    repeated = copy(sim.model.boundary_force)
    Norma.apply_bcs(sim)
    @test repeated ≈ sim.model.boundary_force rtol = 1.0e-12
    Norma.finalize_writing(sim)

    # Uniform pressure: symmetric on the nodes inside a held edge, not
    # symmetric with the edge free.
    sim = pressure_simulation(pressure_input("sheet", "2.0e4*t"))
    _, K = residual_and_tangent(sim, u)
    edge = Exodus.read_node_set_nodes(sim.model.mesh, 2)
    inside = [3 * (n - 1) + i for n in axes(u, 2) if n ∉ edge for i in 1:3]
    asymmetry(A) = norm(A - A') / norm(A)
    @test asymmetry(K[inside, inside]) < 1.0e-12
    @test asymmetry(K) > 1.0e-3
    Norma.finalize_writing(sim)
    # The iterative solver receives the symmetric part.
    sim = pressure_simulation(pressure_input("sheet", "2.0e4*t"; linear_solver="cg"))
    _, K_symmetric = residual_and_tangent(sim, u)
    @test K_symmetric ≈ (K + K') / 2 rtol = 1.0e-12
    Norma.finalize_writing(sim)
    return nothing
end

@testset "Follower Pressure Tangent" begin
    for quadratic in (false, true)
        check_pressure_tangent(quadratic)
    end
end

@testset "Follower Pressure On A Closed Solid Surface" begin
    # All faces of one hexahedron in a distorted state: no resultant force and
    # no resultant moment about the origin of the current configuration.
    coords = Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
    write_pressure_mesh("sheet.g", "HEX8", coords, reshape(1:8, 8, 1), [("all", 1:8)], (fill(1, 6), 1:6))
    sim = pressure_simulation(pressure_input("sheet", "-1.0e5*t"; type="solid"))
    u = 0.1 * randn(MersenneTwister(5), 3, 8)
    _, K = residual_and_tangent(sim, u)
    f = reshape(sim.model.boundary_force, 3, :)
    x = coords + u
    @test norm(sum(f; dims=2)) < 1.0e-10 * norm(f)
    @test norm(sum(cross(x[:, a], f[:, a]) for a in 1:8)) < 1.0e-10 * norm(f)
    @test norm(K - K') < 1.0e-12 * norm(K)
    Norma.finalize_writing(sim)
end

# Pressure in equilibrium with a sphere of unit radius and thickness h at the
# stretch λ: p = 2 h P/λ², with P the in-plane first Piola-Kirchhoff stress of
# the plane stress state.
function sphere_pressure(material, h, λ)
    Fs = SMatrix{3,3,Float64,9}(λ, 0, 0, 0, λ, 0, 0, 0, 0)
    normal = SVector(0.0, 0.0, λ^2)
    _, P, _, _, _ = Norma.membrane_response(
        material, Fs, SVector(0.0, 0.0, 1.0), normal, SMatrix{3,3,Float64,9}(I), Float64[], 0.0, false
    )
    return 2 * h * P[1, 1] / λ^2
end

@testset "Follower Pressure Inflates A Sphere" begin
    λ_exact = 1.25
    material = Norma.create_material(pressure_input("sheet", "0.0")["model"]["material"]["elastic"])
    p = sphere_pressure(material, 0.01, λ_exact)
    errors = Float64[]
    cases = ((4, "direct", false), (8, "direct", false), (8, "cg", false), (2, "direct", true), (4, "direct", true))
    for (n, linear_solver, quadratic) in cases
        write_pressure_sphere("sheet.g", n; quadratic)
        input = pressure_input("sheet", "$p*t"; linear_solver)
        input["boundary conditions"]["Dirichlet"] = [prescribed("n$c", c, "0.0") for c in ("x", "y", "z")]
        # A membrane without stress has no stiffness along its normal.
        input["initial conditions"] = Dict{String,Any}(
            "displacement" => [prescribed("all", c, "0.05*$c") for c in ("x", "y", "z")]
        )
        sim = Norma.run(input)
        @test sim.failed == false
        x = sim.model.reference + sim.model.displacement
        radius = sum(norm, eachcol(x)) / size(x, 2)
        push!(errors, abs(radius - λ_exact))
    end
    @test errors[2] < 5.0e-3
    @test log2(errors[1] / errors[2]) > 1.7
    @test errors[3] ≈ errors[2] rtol = 1.0e-4
    @test errors[5] < 1.0e-4
    @test log2(errors[4] / errors[5]) > 3.0
end

@testset "Follower Pressure Energy Balance" begin
    # A pre-stretched square with a held edge under a constant pressure. The
    # work of the pressure is p times the volume swept, so strain energy plus
    # kinetic energy minus p V stays constant.
    p, λ = 400.0, 1.1
    for type in ("Newmark", "central difference")
        write_pressure_square("sheet.g", 8)
        input = pressure_input("sheet", "$p")
        stretch(set) = [prescribed(set, c, "$(λ - 1)*$c") for c in ("x", "y")]
        input["boundary conditions"]["Dirichlet"] = [stretch("edge"); prescribed("edge", "z", "0.0")]
        input["initial conditions"] = Dict{String,Any}("displacement" => stretch("all"))
        input["time integrator"] = Dict{String,Any}(
            "type" => type, "initial time" => 0.0, "final time" => 0.05, "time step" => 2.5e-4, "γ" => 0.5
        )
        type == "Newmark" && (input["time integrator"]["β"] = 0.25)
        if type == "central difference"
            input["time integrator"]["CFL"] = 0.5
            input["solver"] = Dict{String,Any}("type" => "explicit solver", "step" => "explicit")
        end
        sim = Norma.create_simulation(input)
        Norma.initialize(sim)
        model, integrator = sim.model, sim.integrator
        # Volume between the surface and z = 0 and its edge: ∮ x ⋅ n dA / 3 by
        # the same facet rule as the forces, which are homogeneous of degree 2.
        volume() = dot(model.reference + model.displacement, reshape(model.boundary_force, 3, :)) / (3p)
        balance() = integrator.stored_energy + integrator.kinetic_energy - p * volume()
        start = balance()
        drift, work = 0.0, 0.0
        while !Norma.stop_evolve(sim)
            Norma.advance_control_time(sim)
            Norma.sync_control_time(sim)
            Norma.advance_control(sim)
            drift = max(drift, abs(balance() - start))
            work = max(work, p * volume())
        end
        Norma.finalize_writing(sim)
        @test sim.failed == false
        @test work > 1.0
        @test drift < 1.0e-4 * work
    end
end

@testset "Follower Pressure Input Checks" begin
    write_pressure_square("sheet.g", 2)
    Norma.NORMA_TEST_MODE[] = true
    coords = Float64[0 1 1 0 0 1 1 0; 0 0 1 1 0 0 1 1; 0 0 0 0 1 1 1 1]
    try
        @test_throws Norma.NormaAbortException Norma.create_simulation(pressure_input("sheet", "1.0"; follower="yes"))
        write_pressure_mesh("sheet.g", "HEX8", coords, reshape(1:8, 8, 1), [("all", 1:8)], (fill(1, 6), 1:6))
        @test_throws Norma.NormaAbortException Norma.create_simulation(
            pressure_input("sheet", "1.0"; type="solid", model="linear elastic")
        )
    finally
        Norma.NORMA_TEST_MODE[] = false
    end
    rm("sheet.g"; force=true)
end
