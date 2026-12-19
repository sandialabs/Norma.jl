# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Follower pressure: a pressure p that acts along the normal of the current
# surface, on the current area. With x the current position and ξ¹, ξ² the
# parameters of a facet, the nodal forces are
#
#     f_a = ∫ p N_a (∂x/∂ξ¹ × ∂x/∂ξ²) dξ,
#
# and they change with the displacement during a solve. The boundary force of
# the model holds the contribution of each such condition, and evaluate()
# replaces it by the one at the displacement it evaluates. The derivative
# -∂f_a/∂x_b is added to the stiffness of the model. It couples the nodes of a
# facet only, so it has entries where the stiffness has them.
#
# The derivative is not symmetric facet by facet. Its sum is symmetric for a
# uniform pressure on a surface whose edge is held, or that has no edge. The
# direct solver receives the derivative. The iterative solvers are conjugate
# gradient methods, which require a symmetric matrix, and receive its
# symmetric part.

has_follower_pressure(model::SolidMechanics) = any(is_follower_pressure, model.boundary_conditions)
is_follower_pressure(::BoundaryCondition) = false
is_follower_pressure(bc::SolidMechanicsNeumannPressureBoundaryCondition) = bc.follower

# Call f(nodes, offset, side, N, dN, w) for each facet of the condition, with
# `offset` the position of its first node in the node list of the side set.
# The facet rule is that of get_side_set_nodal_pressure.
function for_each_facet(f::F, bc::SolidMechanicsNeumannPressureBoundaryCondition) where {F}
    offset = 0
    side = 1
    num_sides = length(bc.num_nodes_per_side)
    while side ≤ num_sides
        num_nodes = bc.num_nodes_per_side[side]
        last = side
        while last < num_sides && bc.num_nodes_per_side[last + 1] == num_nodes
            last += 1
        end
        element_type = get_element_type(2, Int64(num_nodes))
        N, dN, w = isoparametric(element_type, default_num_int_pts(element_type))
        # Function barrier on the static shape function tables.
        facet_run(f, bc, side:last, offset, N, dN, w)
        offset += num_nodes * (last - side + 1)
        side = last + 1
    end
    return nothing
end

function facet_run(
    f::F,
    bc::SolidMechanicsNeumannPressureBoundaryCondition,
    sides::UnitRange{Int64},
    offset::Int64,
    N::SMatrix{NN,NP,T},
    dN::SArray,
    w::AbstractVector,
) where {F,NN,NP,T}
    for side in sides
        nodes = SVector{NN,Int64}(ntuple(a -> bc.side_set_node_indices[offset + a], Val(NN)))
        f(nodes, offset, side, N, dN, w)
        offset += NN
    end
    return nothing
end

# The pressure at a point of a facet, a function of the time and of the
# reference position, times the weight of the overlap matching coupling.
@inline function facet_pressure(
    bc::SolidMechanicsNeumannPressureBoundaryCondition,
    time::Float64,
    X::SVector{3,Float64},
    point_weights::Union{Nothing,Vector{Float64}},
    point::Int64,
)
    pressure = Float64(bc.pressure_fun((time, X[1], X[2], X[3])))::Float64
    return point_weights === nothing ? pressure : pressure * point_weights[point]
end

# Replace the contribution of the condition to the boundary force by the one
# at the current displacement.
function update_follower_force!(model::SolidMechanics, bc::SolidMechanicsNeumannPressureBoundaryCondition)
    side_weights = get(TRACTION_WEIGHT_CACHE, bc, nothing)
    boundary_force = model.boundary_force
    applied = bc.applied_force
    for_each_facet(bc) do nodes, offset, side, N, dN, w
        X = gather_nodal(model.reference, nodes, N)
        x = X + gather_nodal(model.displacement, nodes, N)
        force = zero(X)
        point_weights = side_weights === nothing ? nothing : side_weights[side]
        for point in eachindex(w)
            Np = N[:, point]
            g = dN[:, :, point] * x'
            pressure = facet_pressure(bc, model.time, X * Np, point_weights, point)
            force += (pressure * w[point] * cross(g[1, :], g[2, :])) * Np'
        end
        for (a, node) in enumerate(nodes), i in 1:3
            boundary_force[3 * (node - 1) + i] += force[i, a] - applied[i, offset + a]
            applied[i, offset + a] = force[i, a]
        end
    end
    return nothing
end

# The contribution to the stiffness of one facet, -∂f_a/∂x_b.
function follower_facet_stiffness(
    bc::SolidMechanicsNeumannPressureBoundaryCondition,
    time::Float64,
    X::SMatrix{3,NN,Float64},
    x::SMatrix{3,NN,Float64},
    N::SMatrix{NN,NP,Float64},
    dN::SArray,
    w::AbstractVector,
    point_weights::Union{Nothing,Vector{Float64}},
) where {NN,NP}
    K = zeros(MMatrix{3NN,3NN,Float64})
    for point in 1:NP
        dNp = dN[:, :, point]
        g = dNp * x'
        scale = facet_pressure(bc, time, X * N[:, point], point_weights, point) * w[point]
        for b in 1:NN
            # ∂(g₁ × g₂)/∂x_b = [c]ₓ with c = N_b,₂ g₁ - N_b,₁ g₂.
            c = scale * (dNp[2, b] * g[1, :] - dNp[1, b] * g[2, :])
            for a in 1:NN
                row, col = 3 * (a - 1), 3 * (b - 1)
                Na = N[a, point]
                K[row + 1, col + 2] += Na * c[3]
                K[row + 1, col + 3] -= Na * c[2]
                K[row + 2, col + 1] -= Na * c[3]
                K[row + 2, col + 3] += Na * c[1]
                K[row + 3, col + 1] += Na * c[2]
                K[row + 3, col + 2] -= Na * c[1]
            end
        end
    end
    return K
end

# Positions in the value array of the stiffness of the entries of every facet
# matrix, in column-major order, kept while the stiffness has this pattern.
function follower_entries!(bc::SolidMechanicsNeumannPressureBoundaryCondition, A::SparseMatrixCSC{Float64,Int64})
    bc.entry_rowval === A.rowval && return bc.entries
    empty!(bc.entries)
    for_each_facet(bc) do nodes, _, _, _, _, _
        for node_b in nodes, j in 1:3, node_a in nodes, i in 1:3
            range = nzrange(A, 3 * (node_b - 1) + j)
            k = searchsortedfirst(view(A.rowval, range), 3 * (node_a - 1) + i)
            push!(bc.entries, first(range) + k - 1)
        end
    end
    bc.entry_rowval = A.rowval
    return bc.entries
end

function add_follower_stiffness!(
    model::SolidMechanics, bc::SolidMechanicsNeumannPressureBoundaryCondition, symmetrize::Bool
)
    side_weights = get(TRACTION_WEIGHT_CACHE, bc, nothing)
    entries = follower_entries!(bc, model.stiffness)
    values = model.stiffness.nzval
    position = Ref(0)
    for_each_facet(bc) do nodes, _, side, N, dN, w
        X = gather_nodal(model.reference, nodes, N)
        x = X + gather_nodal(model.displacement, nodes, N)
        point_weights = side_weights === nothing ? nothing : side_weights[side]
        K = follower_facet_stiffness(bc, model.time, X, x, N, dN, w, point_weights)
        for j in axes(K, 2), i in axes(K, 1)
            position[] += 1
            values[entries[position[]]] += symmetrize ? 0.5 * (K[i, j] + K[j, i]) : K[i, j]
        end
    end
    return nothing
end

# At the end of the assembly: the follower forces at the displacement of the
# evaluation and, when the stiffness was assembled, their derivative.
function apply_follower_pressure!(model::SolidMechanics, solver::Solver, stiffness_assembled::Bool)
    for bc in model.boundary_conditions
        is_follower_pressure(bc) || continue
        update_follower_force!(model, bc)
        stiffness_assembled && add_follower_stiffness!(model, bc, !uses_direct_solver(solver))
    end
    return nothing
end

uses_direct_solver(::Solver) = false
uses_direct_solver(solver::HessianMinimizer) = solver.linear_solver == "direct"

function check_follower_pressure(model::Model, name::String)
    model isa SolidMechanics && model.kinematics == Finite && return nothing
    return norma_abortf(
        "Neumann pressure on side set %s: `follower: true` requires a full-order model with finite deformation materials.",
        name,
    )
end
