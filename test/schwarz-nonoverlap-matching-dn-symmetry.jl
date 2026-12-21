# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Matching DN exchange with symmetry planes that cut the interface
# (held_interface_dofs). Two stacked boxes of
# examples/nonoverlap/dynamic-same-step/symmetry-seam, nonconforming at the
# interface, impacted at -35 m/s in z. The quarter model has symmetry
# conditions on nsx- and nsy- of both boxes; its meshes mirror the full ones,
# whose solution is the reference. Without held_interface_dofs the matching
# jump on the plane rows never falls below Π_D v_N there (594 of 600 stops
# unconverged, final jump 3.8e-3), the symmetry reaction is transferred to the
# Neumann side (11% of the force), and the rate invariant drifts by 2.1e-3.

using LinearAlgebra
using YAML

const SEAM_EXAMPLE = joinpath(@__DIR__, "..", "examples", "nonoverlap", "dynamic-same-step", "symmetry-seam")

# `interface_solve` sets `interface solve` on both sides of the pair;
# `tolerance` overrides `matching relative tolerance`.
function seam_run(kind::String; interface_solve::String="iterative", tolerance=nothing)
    dir = mktempdir()
    result = cd(dir) do
        for file in readdir(joinpath(SEAM_EXAMPLE, kind))
            cp(joinpath(SEAM_EXAMPLE, kind, file), file; force=true)
        end
        if interface_solve != "iterative"
            for name in ("upper", "lower")
                sub = YAML.load_file("$name.yaml"; dicttype=Norma.Parameters)
                for bc in sub["boundary conditions"]["Schwarz DN nonoverlap"]
                    bc["interface solve"] = interface_solve
                end
                YAML.write_file("$name.yaml", sub)
            end
        end
        if tolerance !== nothing
            params = YAML.load_file("seam.yaml"; dicttype=Norma.Parameters)
            params["matching relative tolerance"] = tolerance
            YAML.write_file("seam.yaml", params)
        end
        sim = Norma.run("seam.yaml")
        rows = readlines("seam-energy.csv")
        i = findfirst(==("rate_invariant_total"), split(rows[1], ","))
        invariant = [parse(Float64, split(row, ",")[i]) for row in rows[2:end]]
        return (sim=sim, invariant=invariant)
    end
    rm(dir; recursive=true, force=true)
    return result
end

seam_subsim(run, name) = run.sim.subsims[findfirst(s -> s.name == name, run.sim.subsims)]
function seam_dn_bc(subsim)
    return only(
        bc for bc in subsim.model.boundary_conditions if bc isa Norma.SolidMechanicsNonOverlapSchwarzBoundaryCondition
    )
end

const SEAM_FULL = seam_run("full")
const SEAM_QUARTER = seam_run("quarter")

@testset "Matching DN Symmetry Seam: Quarter Converges" begin
    # Measured: 8.06 iterations on average, 9 at most, final jump 4.8e-11.
    @test SEAM_QUARTER.sim.failed == false
    @test maximum(SEAM_QUARTER.sim.controller.schwarz_iters) ≤ 16
    @test Norma.dn_interface_residuals(SEAM_QUARTER.sim)[1][2].velocity_jump ≤ 1.0e-9
end

@testset "Matching DN Symmetry Seam: Neumann Force Excludes the Symmetry Reaction" begin
    upper = seam_subsim(SEAM_QUARTER, "upper")
    bc_D = seam_dn_bc(upper)
    bc_N = seam_dn_bc(seam_subsim(SEAM_QUARTER, "lower"))
    # Held: the x rows of the interface nodes on x = 0, the y rows on y = 0.
    X = upper.model.reference[:, bc_D.global_from_local_map]
    held = Norma.held_interface_dofs(bc_D)
    @test held == reshape(Norma.prescribed_dofs(upper.model)[Norma.interface_dofs(bc_D)], 3, :)
    @test held == vcat(abs.(X[1:2, :]) .< 1.0e-12, falses(1, size(X, 2)))
    z_axis_nodes = findall((abs.(X[1, :]) .< 1.0e-12) .& (abs.(X[2, :]) .< 1.0e-12))
    @test !isempty(z_axis_nodes)
    @test all(held[1, z_axis_nodes] .& held[2, z_axis_nodes])
    # The force applied on the Neumann side is Π_Dᵀ r_D with the held rows zeroed.
    m = upper.model
    r_D = reshape(
        Norma.extract_local_vector(bc_D, -(m.internal_force + Norma.dalembert_inertia_minus_loads(m)), 3), 3, :,
    )
    r_D[held] .= 0.0
    expected = vec(transpose(transpose(bc_D.dirichlet_projector) * transpose(r_D)))
    @test norm(bc_N.transferred_force - expected) ≤ 1.0e-12 * norm(expected)
end

@testset "Matching DN Symmetry Seam: Anderson Trace Excludes Held Rows" begin
    upper = seam_subsim(SEAM_QUARTER, "upper")
    lower = seam_subsim(SEAM_QUARTER, "lower")
    bc_D = seam_dn_bc(upper)
    field = [sin(0.37 * i) for i in eachindex(vec(lower.model.displacement))]
    q_N = reshape(field, 3, :)[:, Norma.partner_node_map(bc_D)]
    expected = vec(transpose(bc_D.dirichlet_projector * transpose(q_N)))
    held = Norma.held_interface_dofs(bc_D)
    expected[vec(held)] .= 0.0
    trace = Norma.constrained_partner_trace(bc_D, field)
    @test trace ≈ expected
    @test all(trace[vec(held)] .== 0.0)
end

@testset "Matching DN Symmetry Seam: Masked Kinematic and Force Transfers Are Adjoints" begin
    upper = seam_subsim(SEAM_QUARTER, "upper")
    lower = seam_subsim(SEAM_QUARTER, "lower")
    bc_D = seam_dn_bc(upper)
    bc_N = seam_dn_bc(lower)
    P = bc_D.dirichlet_projector
    N = bc_N.neumann_projector
    held = Norma.held_interface_dofs(bc_D)
    v_N = reshape([sin(0.11 * i) for i in 1:(3 * size(P, 2))], 3, :)
    r_D = reshape([cos(0.07 * i) for i in 1:(3 * size(P, 1))], 3, :)
    q_D = Norma.project_components(P, v_N)
    Norma.zero_held!(q_D, held)
    masked_r_D = copy(r_D)
    Norma.zero_held!(masked_r_D, held)
    f_N = Norma.project_components(N, masked_r_D)
    @test dot(vec(q_D), vec(r_D)) ≈ dot(vec(v_N), vec(f_N)) atol = 1.0e-12
end

@testset "Matching DN Symmetry Seam: Quarter Reproduces the Full Solution" begin
    # Lateral displacement of the quarter nodes against their twins in the full
    # model: measured 1.5e-3, the difference between the unconstrained and the
    # plane-constrained projection at the seam (6.2e-3 without the fix).
    key(x) = Tuple(round.(x; digits=10) .+ 0.0)
    lateral_q, lateral_f = Float64[], Float64[]
    for name in ("upper", "lower")
        mq, mf = seam_subsim(SEAM_QUARTER, name).model, seam_subsim(SEAM_FULL, name).model
        twin = Dict(key(mf.reference[:, i]) => i for i in axes(mf.reference, 2))
        idx = [twin[key(mq.reference[:, i])] for i in axes(mq.reference, 2)]
        append!(lateral_q, vec(mq.displacement[1:2, :]))
        append!(lateral_f, vec(mf.displacement[1:2, idx]))
    end
    @test norm(lateral_q - lateral_f) ≤ 5.0e-3 * norm(lateral_f)
    # Rate invariant: measured 1.9e-11 (quarter) and 1.2e-11 (full).
    @test maximum(abs.(SEAM_QUARTER.invariant ./ SEAM_QUARTER.invariant[1] .- 1.0)) ≤ 1.0e-9
end

# Direct interface solve on the quarter model. The normal component of an
# interface node on a symmetry plane is held on both sides, so its row of the
# interface matrix H₀ was zero and the factorization aborted. It now carries
# λ = 0, as the iterative exchange does on the same rows.
const SEAM_QUARTER_DIRECT = seam_run("quarter"; interface_solve="direct")
const SEAM_QUARTER_TIGHT = seam_run("quarter"; tolerance=1.0e-12)

@testset "Matching DN Symmetry Seam: Direct Interface Solve on the Quarter" begin
    @test SEAM_QUARTER_DIRECT.sim.failed == false
    # The rows taken with λ = 0 are the held rows of the iterative exchange.
    bc_D = seam_dn_bc(seam_subsim(SEAM_QUARTER_DIRECT, "upper"))
    held = Norma.held_interface_dofs(bc_D)
    factor = Norma.direct_interface_factor(bc_D)
    @test any(held)
    @test all(factor.d_held[c] == held[c, :] for c in 1:3)
    # Same solution as the iteration converged to 1e-12 (bounds not yet
    # measured: set from the 1e-12 iteration, which leaves a jump of that order).
    for name in ("upper", "lower")
        md, mt = seam_subsim(SEAM_QUARTER_DIRECT, name).model, seam_subsim(SEAM_QUARTER_TIGHT, name).model
        @test norm(md.displacement - mt.displacement) ≤ 1.0e-8 * norm(mt.displacement)
        @test norm(md.velocity - mt.velocity) ≤ 1.0e-8 * norm(mt.velocity)
    end
    # The direct solve has no stopping error: the rate invariant to roundoff.
    @test maximum(abs.(SEAM_QUARTER_DIRECT.invariant ./ SEAM_QUARTER_DIRECT.invariant[1] .- 1.0)) ≤ 1.0e-11
end
