# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# The coupling of a beam to a solid by `Schwarz section` (section_coupling.jl):
# the mean motion of a section and the power of its nodal forces, a straight
# bar in tension, bending and torsion, a rigid rotation, two solids joined by a
# beam, and the input checks.

using Exodus
using LinearAlgebra
using Random
using StaticArrays
using YAML

const BAR_E, BAR_ν = 1.0e6, 0.3

# A bar [x0, x0 + L] × [-1/2, 1/2]² of nx × n × n cells, each split into six
# TET10 elements, with a side set on each end and node sets for its supports.
function write_bar(path, x0, L, nx, n)
    cell = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (1, 1, 1), (0, 1, 1)]
    tets = [(1, 2, 3, 7), (1, 3, 4, 7), (1, 4, 8, 7), (1, 8, 5, 7), (1, 5, 6, 7), (1, 6, 2, 7)]
    edges = [(1, 2), (2, 3), (1, 3), (1, 4), (2, 4), (3, 4)]
    faces = [(1, 2, 4), (2, 3, 4), (1, 4, 3), (1, 3, 2)]
    ids = Dict{NTuple{3,Int},Int}()  # nodes by twice their cell coordinates
    id(p) = get!(ids, p, length(ids) + 1)
    elements, sides = Vector{Int}[], Dict("left" => Tuple{Int,Int}[], "right" => Tuple{Int,Int}[])
    for k in 0:(n - 1), j in 0:(n - 1), i in 0:(nx - 1), tet in tets
        corners = [2 .* ((i, j, k) .+ cell[c]) for c in tet]
        push!(elements, id.(vcat(corners, [(corners[a] .+ corners[b]) .÷ 2 for (a, b) in edges])))
        for (s, f) in enumerate(faces), (name, plane) in (("left", 0), ("right", 2 * nx))
            all(a -> corners[a][1] == plane, f) && push!(sides[name], (length(elements), s))
        end
    end
    coords = zeros(3, length(ids))
    for (p, a) in ids
        coords[:, a] = [x0 + L * p[1] / (2 * nx), p[2] / (2 * n) - 0.5, p[3] / (2 * n) - 0.5]
    end
    on(f) = sort([a for (p, a) in ids if f(p)])
    sets = [("all", on(p -> true))]
    for (name, plane) in (("left", 0), ("right", 2 * nx))
        push!(sets, (name, on(p -> p[1] == plane)))
        push!(sets, (name * "_center", on(p -> p == (plane, n, n))))
        push!(sets, (name * "_edge", on(p -> p == (plane, 2 * n, n))))
    end
    init = Exodus.Initialization{Int32}(Int32.((3, length(ids), length(elements), 1, length(sets), 2))...)
    rm(path; force=true)
    exo = Exodus.ExodusDatabase{Int32,Int32,Int32,Float64}(path, "w", init)
    Exodus.write_coordinates(exo, coords)
    Exodus.write_block(exo, 1, "TETRA10", Matrix{Int32}(reduce(hcat, elements)))
    Exodus.write_name(exo, Block, 1, "body")
    for (k, (name, nodes)) in enumerate(sets)
        set = Exodus.NodeSet(Int32(k), Int32.(nodes))
        Exodus.write_set(exo, set)
        Exodus.write_name(exo, set, name)
    end
    for (k, name) in enumerate(("left", "right"))
        set = Exodus.SideSet(Int32(k), Int32.(first.(sides[name])), Int32.(last.(sides[name])), Int32[], Int32[])
        Exodus.write_set(exo, set)
        Exodus.write_name(exo, set, "ss_" * name)
    end
    Exodus.close(exo)
    return nothing
end

bc_entry(set, c, f) = Dict{String,Any}("node set" => set, "component" => c, "function" => f)

# The two kinds of subdomain, as files. `conditions` are their boundary
# conditions by type.
function write_solid_domain(name, conditions)
    input = structural_input(name, Dict{String,Any}(); ν=BAR_ν)
    delete!(input["model"], "structural elements")
    delete!(input, "name")
    input["boundary conditions"] = conditions
    input["solver"]["absolute tolerance"] = 1.0e-7
    return YAML.write_file("$name.yaml", input)
end

# The section of the solid bar: J = 0.1406 is that of a square.
bar_section() = Dict{String,Any}("area" => 1.0, "second moments of area" => 1 / 12, "torsion constant" => 0.1406)

function write_beam_domain(name, conditions; section=bar_section())
    section = merge(Dict{String,Any}("type" => "beam"), section)
    input = structural_input(name, section; ν=BAR_ν)
    delete!(input, "name")
    input["boundary conditions"] = conditions
    input["solver"]["absolute tolerance"] = 1.0e-7
    return YAML.write_file("$name.yaml", input)
end

section_entry(source, own, other) = Dict{String,Any}("source" => source, own..., other...)

function bar_controller(domains; steps=1, options...)
    params = merge(
        Dict{String,Any}(
            "type" => "multi",
            "name" => "bar",
            "domains" => [d * ".yaml" for d in domains],
            "Exodus output interval" => 0,
            "CSV output interval" => 0,
            "initial time" => 0.0,
            "final time" => 1.0,
            "time step" => 1.0 / steps,
            "minimum iterations" => 1,
            "maximum iterations" => 60,
            "relative tolerance" => 1.0e-9,
            "absolute tolerance" => 1.0e-14,
            "relaxation" => "anderson",
        ),
        Dict{String,Any}(replace(string(k), "_" => " ") => v for (k, v) in options),
    )
    return filter(p -> p.second !== nothing, params)
end

function solid_conditions(dirichlet, beam)
    return Dict{String,Any}(
        "Dirichlet" => dirichlet,
        "Schwarz section" => [section_entry(beam, ("side set" => "ss_right",), ("source node set" => "root",))],
    )
end
function beam_conditions(loads, solid)
    return merge(
        Dict{String,Any}(
            "Schwarz section" => [section_entry(solid, ("node set" => "root",), ("source side set" => "ss_right",))]
        ),
        isempty(loads) ? Dict{String,Any}() : Dict{String,Any}("Nodal load" => loads),
    )
end

# The end x = 0 on rollers along x, without rigid motion, which leaves it free
# to contract.
const ROLLERS = [
    bc_entry("left", "x", "0.0"),
    bc_entry("left_center", "y", "0.0"),
    bc_entry("left_center", "z", "0.0"),
    bc_entry("left_edge", "z", "0.0"),
]

function remove_bar_files()
    foreach(
        f -> rm(f; force=true), filter(f -> occursin(r"^(solid|beam|far|bar)[a-z]*\.(yaml|g|e|log)$", f), readdir())
    )
    return nothing
end

@testset "Section Mean Motion" begin
    rng = MersenneTwister(3)
    write_bar("solid.g", 0.0, 2.0, 2, 2)
    write_beam("beam.g", 2; position=s -> [2.1 + 2 * s, 0.05, -0.02])
    write_solid_domain("solid", solid_conditions(ROLLERS, "beam"))
    write_beam_domain("beam", beam_conditions([], "solid"))
    sim = Norma.create_simulation(bar_controller(("solid", "beam")))
    bc = only(
        b for
        b in sim.subsims[1].model.boundary_conditions if b isa Norma.SolidMechanicsSolidSectionSchwarzBoundaryCondition
    )
    reference = sim.subsims[1].model.reference
    X = SVector(2.1, 0.05, -0.02)
    @test bc.center ≈ [2.0, 0.0, 0.0] atol = 1.0e-14
    @test bc.radius ≈ sqrt(1 / 6) rtol = 1.0e-12
    # A rigid motion of the solid is that of the beam node.
    Q = Norma.rotation_exponential(2.5 * normalize(SVector{3}(randn(rng, 3))))
    c = SVector(0.3, -0.2, 0.7)
    displacement, rotation = Norma.beam_node_motion(bc, Q * reference .+ c - reference, X)
    @test rotation ≈ Q atol = 1.0e-13
    @test displacement ≈ Q * X + c - X atol = 1.0e-13
    # The power of the nodal forces for any velocity of the section equals
    # that of the force and the moment for the mean velocities, also on a
    # deformed section.
    u = Q * (reference + 0.1 * randn(rng, size(reference))) .+ c - reference
    v = randn(rng, size(reference))
    force, moment = SVector{3}(randn(rng, 3)), SVector{3}(randn(rng, 3))
    nodal = Norma.section_forces(bc, u, X, force, moment)
    power = sum(dot(nodal[a], v[:, node]) for (a, node) in enumerate(bc.global_from_local_map))
    h = 1.0e-6
    plus, minus = Norma.beam_node_motion(bc, u + h * v, X), Norma.beam_node_motion(bc, u - h * v, X)
    spin = (plus[2] - minus[2]) * Norma.beam_node_motion(bc, u, X)[2]' / (2 * h)
    ω = SVector(spin[3, 2], spin[1, 3], spin[2, 1])
    @test power ≈ dot(force, plus[1] - minus[1]) / (2 * h) + dot(moment, ω) rtol = 1.0e-8
    Norma.finalize_writing(sim)
    remove_bar_files()
end

# A bar of length 4 whose halves are a solid and a beam. Tension and bending
# have linear and quadratic displacements, which the elements contain.
@testset "Beam-Solid Bar" begin
    write_bar("solid.g", 0.0, 2.0, 2, 2)
    write_beam("beam.g", 4; quadratic=true, position=s -> [2 + 2 * s, 0.0, 0.0])
    P = 1.0
    function run_bar(load, support=ROLLERS; domains=("solid", "beam"), options...)
        write_solid_domain("solid", solid_conditions(support, "beam"))
        write_beam_domain("beam", beam_conditions([load], "solid"))
        bar = Norma.run(bar_controller(domains; options...))
        beam = bar.subsims[findfirst(s -> s.name == "beam", bar.subsims)].model
        return bar, beam.displacement[:, 5], Norma.nodal_rotations(beam)[1][:, 5]
    end
    I, J, G = 1 / 12, 0.1406, BAR_E / (2 * (1 + BAR_ν))
    iterations(sim) = maximum(sim.controller.schwarz_iters)
    for domains in (("solid", "beam"), ("beam", "solid"))
        sim, u, _ = run_bar(bc_entry("tip", "x", "$P"); domains)
        @test u[1] ≈ 4 * P / BAR_E rtol = 1.0e-5
        @test iterations(sim) <= 8
        sim, u, θ = run_bar(bc_entry("tip", "rotation y", "$P"); domains)
        @test u[3] ≈ -16 * P / (2 * BAR_E * I) rtol = 1.0e-6
        @test θ[2] ≈ 4 * P / (BAR_E * I) rtol = 1.0e-6
        @test iterations(sim) <= 8
    end
    for options in
        ((relaxation=nothing, relaxation_parameter=0.3), (relaxation="aitken secant", relaxation_parameter=0.3))
        sim, u, _ = run_bar(bc_entry("tip", "rotation y", "$P"); maximum_iterations=200, options...)
        @test u[3] ≈ -16 * P / (2 * BAR_E * I) rtol = 1.0e-6
    end
    # The same bar of solid elements only, with the mean motion of its end.
    function solid_bar(load, support)
        write_bar("far.g", 0.0, 4.0, 4, 2)
        write_solid_domain("far", Dict{String,Any}("Dirichlet" => support, "Neumann" => load))
        solid_sim = Norma.run(
            merge(YAML.load_file("far.yaml"; dicttype=Norma.Parameters), Dict{String,Any}("name" => "far"))
        )
        return solid_sim.model
    end
    clamp = [bc_entry("left", c, "0.0") for c in ("x", "y", "z")]
    traction(c, f) = [Dict{String,Any}("side set" => "ss_right", "component" => c, "function" => f)]
    end_nodes(model) = findall(x -> x ≈ 4.0, model.reference[1, :])
    sim, u, θ = run_bar(bc_entry("tip", "z", "$P"), clamp)
    solid = solid_bar(traction("z", "$P"), clamp)
    nodes = end_nodes(solid)
    @test u[3] ≈ sum(solid.displacement[3, nodes]) / length(nodes) rtol = 0.01
    @test iterations(sim) <= 10
    sim, u, θ = run_bar(bc_entry("tip", "rotation x", "$P"), clamp)
    # The clamped end prevents warping, which stiffens the solid half.
    @test 0.95 < θ[1] * G * J / (4 * P) < 1.0
    # A rotation alone, which the displacements of the beam do not show.
    @test 1 <= iterations(sim) <= 10
    # The clamped end turns by 90 degrees about y: the bar follows rigidly.
    angle = "(pi/2*t)"
    turn = [
        bc_entry("left", "x", "x*(cos$angle-1)+z*sin$angle"),
        bc_entry("left", "y", "0.0"),
        bc_entry("left", "z", "-x*sin$angle+z*(cos$angle-1)"),
    ]
    sim, u, θ = run_bar(bc_entry("tip", "z", "0.0"), turn; steps=6)
    @test u ≈ [-4.0, 0.0, -4.0] atol = 1.0e-9
    @test θ ≈ [0.0, pi / 2, 0.0] atol = 1.0e-9
    remove_bar_files()
end

# A beam between two solids under the pure bending u = (κxz, 0, -κx²/2): each
# of its ends follows a section, and its moment is EIκ.
@testset "Beam Between Solids" begin
    κ, I = 1.0e-5, 1 / 12
    write_bar("solid.g", 0.0, 2.0, 2, 2)
    write_bar("far.g", 4.0, 2.0, 2, 2)
    write_beam("beam.g", 4; quadratic=true, position=s -> [2 + 2 * s, 0.0, 0.0])
    section(source, own, name, other, partner) = section_entry(source, (own => name,), (other => partner,))
    write_solid_domain("solid", solid_conditions(ROLLERS, "beam"))
    far = [
        bc_entry("right", "x", "$(6κ)*z"),
        bc_entry("right_center", "y", "0.0"),
        bc_entry("right_center", "z", "$(-18κ)"),
        bc_entry("right_edge", "z", "$(-18κ)"),
    ]
    far_section = section("beam", "side set", "ss_left", "source node set", "tip")
    write_solid_domain("far", Dict{String,Any}("Dirichlet" => far, "Schwarz section" => [far_section]))
    sections = [
        section("solid", "node set", "root", "source side set", "ss_right"),
        section("far", "node set", "tip", "source side set", "ss_left"),
    ]
    write_beam_domain("beam", Dict{String,Any}("Schwarz section" => sections))
    for domains in (("solid", "beam", "far"), ("beam", "solid", "far"))
        sim = Norma.run(bar_controller(domains))
        beam = sim.subsims[findfirst(s -> s.name == "beam", sim.subsims)].model
        tip = only(
            b for b in beam.boundary_conditions if b isa Norma.SectionSchwarzBoundaryCondition && b.name == "tip"
        )
        @test tip.moment ≈ [0.0, BAR_E * I * κ, 0.0] rtol = 1.0e-4
        @test beam.displacement[3, 5] ≈ -8 * κ rtol = 1.0e-5
        @test maximum(sim.controller.schwarz_iters) <= 20
    end
    remove_bar_files()
end

# The example: a cantilever of length 20, half solid and half beam, whose tip
# rotates by 44 degrees, against a beam of the whole length.
@testset "Beam-Solid Large Rotation" begin
    directory = "../examples/nonoverlap/static-same-step/beam-solid"
    files = ("beam-solid.yaml", "solid.yaml", "beam.yaml", "solid.g", "beam.g")
    foreach(f -> cp(joinpath(directory, f), f; force=true), files)
    beam_input = YAML.load_file("beam.yaml"; dicttype=Norma.Parameters)
    sim = Norma.run("beam-solid.yaml")
    beam = sim.subsims[2].model
    tip = argmax(beam.reference[1, 1:Norma.num_mesh_nodes(beam)])
    write_beam("bar.g", 16; quadratic=true, position=s -> [20 * s, 0.0, 0.0])
    section = beam_input["model"]["structural elements"]["beam"]
    whole = structural_input("bar", section; Δt=0.25)
    whole["model"]["material"]["elastic"] = beam_input["model"]["material"]["elastic"]
    components = ("x", "y", "z", "rotation x", "rotation y", "rotation z")
    whole["boundary conditions"] = Dict{String,Any}(
        "Dirichlet" => [bc_entry("root", c, "0.0") for c in components],
        "Nodal load" => beam_input["boundary conditions"]["Nodal load"],
    )
    whole["solver"] = beam_input["solver"]
    reference = Norma.run(whole).model
    u, u_whole = beam.displacement[:, tip], reference.displacement[:, 17]
    rotation(model, node) = Norma.nodal_rotations(model)[1][:, node]
    @test norm(u - u_whole) < 0.005 * norm(u_whole)
    @test norm(rotation(beam, tip) - rotation(reference, 17)) < 0.005 * norm(rotation(reference, 17))
    foreach(f -> rm(f; force=true), files)
    remove_bar_files()
end

@testset "Section Input Checks" begin
    write_bar("solid.g", 0.0, 2.0, 2, 2)
    write_beam("beam.g", 2; position=s -> [2 + 2 * s, 0.0, 0.0])
    function rejected(message; solid=identity, beam=identity, options...)
        write_solid_domain("solid", solid(solid_conditions(ROLLERS, "beam")))
        write_beam_domain("beam", beam(beam_conditions([], "solid")))
        error = try
            Norma.create_simulation(bar_controller(("solid", "beam"); options...))
            ""
        catch e
            sprint(showerror, e)
        end
        return occursin(message, error)
    end
    change(pairs...) = conditions -> (merge!(conditions["Schwarz section"][1], Dict(pairs...)); conditions)
    @test rejected("no partner condition"; solid=change("source node set" => "tip"))
    @test rejected("is not a subdomain"; beam=change("source" => "other"))
    @test rejected("either `node set`"; beam=change("side set" => "root"))
    @test rejected("must contain one node"; beam=change("node set" => "all"), solid=change("source node set" => "all"))
    @test rejected("aitken scope: global"; relaxation="aitken secant", aitken_scope="global")
    dn = Dict{String,Any}(
        "side set" => "ss_right", "source" => "beam", "source block" => "body", "source side set" => "root"
    )
    @test rejected("is not implemented"; solid=c -> merge(c, Dict{String,Any}("Schwarz overlap" => [dn])))
    remove_bar_files()
end
