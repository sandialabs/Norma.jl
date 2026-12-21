# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Geometrically exact membranes and cables with displacement unknowns only.
#
# A membrane is a surface (TRI3, TRI6, QUAD4, QUAD9) and a cable a curve
# (BAR2, BAR3) in three dimensions. With G_α = ∂X/∂ξ^α the reference basis vectors and G^α their
# dual, the gradients of the shape functions are ∇N_a = ∂N_a/∂ξ^α G^α, so that
# x ⊗ ∇N is the deformation gradient restricted to the surface or the curve.
# The other columns of the deformation gradient follow from the stress being
# zero in the directions normal to the surface or the curve, which a local
# Newton iteration on the three-dimensional material imposes. The stress P
# and the tangent condensed on the restricted gradient then enter the force,
# stiffness and mass routines of the solid elements, with the volume element
# multiplied by the reference thickness or cross-sectional area.
#
# Neither element has stiffness in bending, and neither has stiffness against
# transverse displacements while it carries no stress: a quasi-static
# analysis needs an initial state in tension.

# Shape function gradients of elements of parametric dimension one or two,
# which the methods of this file dispatch on.
const CableGradients{NN,NP,T} = SArray{Tuple{1,NN,NP},T}
const MembraneGradients{NN,NP,T} = SArray{Tuple{2,NN,NP},T}
const StructuralGradients{NN,NP,T} = Union{CableGradients{NN,NP,T},MembraneGradients{NN,NP,T}}

const STRUCTURAL_ELEMENT_TYPES = Dict(
    "membrane" => (TRI3, TRI6, QUAD4, QUAD9), "cable" => (BAR2, BAR3), "beam" => (BAR2, BAR3)
)
const STRUCTURAL_SECTION_KEYS = Dict("membrane" => "thickness", "cable" => "area", "beam" => "area")
# The cable evaluates the material in a frame attached to its axis with equal
# stretches in the normal directions, which requires an isotropic material.
const CableMaterial = Union{SaintVenant_Kirchhoff,Neohookean,Reciprocal_Neohookean,SethHill,Hencky,J2Plasticity}

is_structural(element_type::ElementType) = element_type in (BAR2, BAR3, TRI3, TRI6, QUAD4, QUAD9)
is_structural(block::ElementBlockData) = is_structural(block.element_type)
has_structural_elements(model::SolidMechanics) = any(is_structural, model.blocks)

# The thickness or the area of a block from its entry in `structural
# elements`, after checking the entry; one for a block of solid elements.
function structural_section(
    model_params::Parameters, block_name::AbstractString, element_type::ElementType, material::Solid
)
    entry = get(get(model_params, "structural elements", Parameters()), block_name, nothing)
    if entry === nothing
        is_structural(element_type) && norma_abortf(
            "Block %s has %s elements: give its type and section under `structural elements`.",
            block_name,
            string(element_type),
        )
        return 1.0
    end
    type = get(entry, "type", "")
    haskey(STRUCTURAL_ELEMENT_TYPES, type) || norma_abortf(
        "Block %s: the structural element type must be `membrane`, `cable` or `beam`, not `%s`.", block_name, type
    )
    element_type in STRUCTURAL_ELEMENT_TYPES[type] ||
        norma_abortf("Block %s: %s elements cannot be used as a %s.", block_name, string(element_type), type)
    key = STRUCTURAL_SECTION_KEYS[type]
    haskey(entry, key) || norma_abortf("Block %s: a %s requires the key `%s`.", block_name, type, key)
    section = Float64(entry[key])
    isfinite(section) && section > 0.0 ||
        norma_abortf("Block %s: the %s of a %s must be positive.", block_name, key, type)
    get_kinematics(material) == Finite ||
        norma_abortf("Block %s: a %s requires a finite deformation material.", block_name, type)
    type == "cable" &&
        !(material isa CableMaterial) &&
        norma_abortf("Block %s: a cable requires an isotropic material.", block_name)
    return section
end

function check_structural_input(model_params::Parameters, block_names::Vector{String})
    structural = get(model_params, "structural elements", Parameters())
    for name in keys(structural)
        name in block_names || norma_abortf("`structural elements` names block %s, which is not in the mesh.", name)
    end
    if !isempty(structural) || haskey(model_params, "body acceleration")
        get(model_params, "type", "") == "solid mechanics" ||
            norma_abort("`structural elements` and `body acceleration` require the model type `solid mechanics`.")
    end
    if !isempty(structural) && haskey(model_params, "nodal recovery")
        norma_abort("`nodal recovery` is not implemented for models with structural elements.")
    end
    return nothing
end

# Gradients of the shape functions with respect to the reference position,
# tangent to the surface or the curve, and its area or length per unit of
# parametric area or length.
@inline function tangential_gradients(dNdξ::SMatrix{D,NN,T}, X::SMatrix{3,NN,T}) where {D,NN,T}
    G = dNdξ * X'
    metric = G * G'
    return G' * (metric \ dNdξ), sqrt(det(metric)), G
end

@inline function contract_tangent(AA::SArray{Tuple{3,3,3,3},Float64,4,81}, N::SVector{3,Float64})
    # A_iJkL N_L and, with the major index pairs exchanged, N_J A_iJkL.
    right = SArray{Tuple{3,3,3},Float64,3,27}(
        AA[i, J, k, 1] * N[1] + AA[i, J, k, 2] * N[2] + AA[i, J, k, 3] * N[3] for i in 1:3, J in 1:3, k in 1:3
    )
    left = SArray{Tuple{3,3,3},Float64,3,27}(
        AA[i, 1, k, L] * N[1] + AA[i, 2, k, L] * N[2] + AA[i, 3, k, L] * N[3] for i in 1:3, k in 1:3, L in 1:3
    )
    return right, left
end

const NORMAL_STRESS_ITERATIONS = 50
# The iteration ends when the stress is below this fraction of the product of
# the stiffness and the unknown, or when the stress no longer decreases and
# the last correction is below the second fraction of the unknown.
const NORMAL_STRESS_TOLERANCE = 1.0e-13
const NORMAL_STRESS_STALL_TOLERANCE = 1.0e-8

struct NormalStressError <: Exception end

# The response by `solve(start)` from the first starting value that
# converges: the one that preserves the volume, and the one of unit stretch in
# the normal directions. From the first, the stress of the Hencky material
# does not converge under in-plane compression, since it decreases with the
# stretch beyond the stretch e.
function from_starting_values(solve::S, first_start, second_start) where {S}
    try
        return solve(first_start)
    catch e
        e isa Union{NormalStressError,_MATH_ERRORS} || rethrow()
    end
    return solve(second_start)
end

@inline function normal_stiffness(right::SArray{Tuple{3,3,3},Float64,3,27}, N::SVector{3,Float64})
    return SMatrix{3,3,Float64,9}(
        right[i, 1, k] * N[1] + right[i, 2, k] * N[2] + right[i, 3, k] * N[3] for i in 1:3, k in 1:3
    )
end

# Membrane: F = F_s + d ⊗ N with N the reference normal and d the unknown of
# P N = 0. `normal` is the current normal with the ratio of the current to the
# reference area as its length. The tangent is condensed on F_s. Returns W, P,
# the tangent, the state, and F.
function membrane_response(
    material::Material,
    Fs::SMatrix{3,3,Float64,9},
    N::SVector{3,Float64},
    normal::SVector{3,Float64},
    Q::SMatrix{3,3,Float64,9},
    state::Vector{Float64},
    Δt::Float64,
    need_tangent::Bool,
)
    return from_starting_values(normal / dot(normal, normal), normal / norm(normal)) do start
        return solve_membrane(material, Fs, N, normal, Q, state, Δt, need_tangent, start)
    end
end

function solve_membrane(
    material::Material,
    Fs::SMatrix{3,3,Float64,9},
    N::SVector{3,Float64},
    normal::SVector{3,Float64},
    Q::SMatrix{3,3,Float64,9},
    state::Vector{Float64},
    Δt::Float64,
    need_tangent::Bool,
    d::SVector{3,Float64},
)
    evaluate_at(d) = constitutive_update(material, Fs + d * N', Q, state, Δt; need_tangent=true)
    W, P, AA, state_new = evaluate_at(d)
    r = P * N
    converged = false
    for _ in 1:NORMAL_STRESS_ITERATIONS
        right, _ = contract_tangent(AA, N)
        K = normal_stiffness(right, N)
        converged = norm(r) ≤ NORMAL_STRESS_TOLERANCE * norm(K) * norm(d)
        converged && break
        Δd = -(K \ r)
        step = 1.0
        accepted = false
        for _ in 1:20
            d_trial = d + step * Δd
            if dot(d_trial, normal) > 0.0
                W_trial, P_trial, AA_trial, state_trial = evaluate_at(d_trial)
                r_trial = P_trial * N
                if norm(r_trial) < norm(r)
                    d, r, W, P, AA, state_new = d_trial, r_trial, W_trial, P_trial, AA_trial, state_trial
                    accepted = true
                    break
                end
            end
            step *= 0.5
        end
        if !accepted
            converged = norm(Δd) ≤ NORMAL_STRESS_STALL_TOLERANCE * norm(d)
            break
        end
    end
    converged || throw(NormalStressError())
    F = Fs + d * N'
    need_tangent || return W, P, ZERO_TANGENT, state_new, F
    right, left = contract_tangent(AA, N)
    # A_iJkL - (A_iJpQ N_Q) K⁻¹_pq (N_R A_qRkL)
    solved = inv(normal_stiffness(right, N)) * reshape(left, Size(3, 9))
    correction = reshape(right, Size(9, 3)) * solved
    condensed = reshape(reshape(AA, Size(9, 9)) - correction, Size(3, 3, 3, 3))
    return W, P, SArray{Tuple{3,3,3,3},Float64,4,81}(condensed), state_new, F
end

# Cable: in the frame of its axis F = diag(λ, μ, μ) with μ the unknown of
# P₂₂ = 0. Returns W, the axial stress, its derivative with respect to the
# stretch λ, the state, and μ.
function cable_response(material::Material, λ::Float64, state::Vector{Float64}, Δt::Float64)
    return from_starting_values(start -> solve_cable(material, λ, state, Δt, start), 1.0 / sqrt(λ), 1.0)
end

function solve_cable(material::Material, λ::Float64, state::Vector{Float64}, Δt::Float64, μ::Float64)
    identity3 = SMatrix{3,3,Float64,9}(I)
    evaluate_at(μ) = constitutive_update(
        material, SMatrix{3,3,Float64,9}(λ, 0, 0, 0, μ, 0, 0, 0, μ), identity3, state, Δt; need_tangent=true
    )
    W, P, AA, state_new = evaluate_at(μ)
    converged = false
    for _ in 1:NORMAL_STRESS_ITERATIONS
        K = AA[2, 2, 2, 2] + AA[2, 2, 3, 3]
        r = P[2, 2]
        converged = abs(r) ≤ NORMAL_STRESS_TOLERANCE * abs(K) * μ
        converged && break
        Δμ = -r / K
        step = 1.0
        accepted = false
        for _ in 1:20
            μ_trial = μ + step * Δμ
            if μ_trial > 0.0
                W_trial, P_trial, AA_trial, state_trial = evaluate_at(μ_trial)
                if abs(P_trial[2, 2]) < abs(r)
                    μ, W, P, AA, state_new = μ_trial, W_trial, P_trial, AA_trial, state_trial
                    accepted = true
                    break
                end
            end
            step *= 0.5
        end
        if !accepted
            converged = abs(Δμ) ≤ NORMAL_STRESS_STALL_TOLERANCE * μ
            break
        end
    end
    converged || throw(NormalStressError())
    K = AA[2, 2, 2, 2] + AA[2, 2, 3, 3]
    modulus = AA[1, 1, 1, 1] - (AA[1, 1, 2, 2] + AA[1, 1, 3, 3]) * AA[2, 2, 1, 1] / K
    return W, P[1, 1], modulus, state_new, μ
end

# Response at an integration point from the gradients of the shape functions:
# the energy density, the first Piola-Kirchhoff stress and the tangent with
# respect to the restricted deformation gradient x ⊗ ∇N, the state, and the
# Cauchy stress. A degenerate element throws a DomainError.
@inline function structural_response(
    material::Material,
    G::SMatrix{2,3,Float64,6},
    dNdX::SMatrix{3,NN,Float64},
    x::SMatrix{3,NN,Float64},
    Q::SMatrix{3,3,Float64,9},
    state::Vector{Float64},
    Δt::Float64,
    need_tangent::Bool,
) where {NN}
    area_vector = cross(G[1, :], G[2, :])
    N = area_vector / norm(area_vector)
    Fs = SMatrix{3,3,Float64,9}(x * dNdX')
    T = G[1, :] / norm(G[1, :])
    normal = cross(Fs * T, Fs * cross(N, T))
    area_ratio = norm(normal)
    isfinite(area_ratio) && area_ratio > 0.0 || throw(DomainError(area_ratio, "degenerate membrane element"))
    W, P, AA, state_new, F = membrane_response(material, Fs, N, normal, Q, state, Δt, need_tangent)
    σ = F * P' / det(F)
    return W, P, AA, state_new, SVector{6,Float64}(σ[1, 1], σ[2, 2], σ[3, 3], σ[2, 3], σ[1, 3], σ[1, 2])
end

@inline function structural_response(
    material::Material,
    G::SMatrix{1,3,Float64,3},
    dNdX::SMatrix{3,NN,Float64},
    x::SMatrix{3,NN,Float64},
    ::SMatrix{3,3,Float64,9},
    state::Vector{Float64},
    Δt::Float64,
    need_tangent::Bool,
) where {NN}
    T = G[1, :] / norm(G[1, :])
    Fs = SMatrix{3,3,Float64,9}(x * dNdX')
    tangent = Fs * T
    λ = norm(tangent)
    isfinite(λ) && λ > 0.0 || throw(DomainError(λ, "degenerate cable element"))
    t = tangent / λ
    W, stress, modulus, state_new, μ = cable_response(material, λ, state, Δt)
    P = stress * t * T'
    AA = if need_tangent
        k = modulus * t * t' + (stress / λ) * (I - t * t')
        SArray{Tuple{3,3,3,3},Float64,4,81}(k[i, m] * T[J] * T[L] for i in 1:3, J in 1:3, m in 1:3, L in 1:3)
    else
        ZERO_TANGENT
    end
    σ = (stress / μ^2) * t * t'
    return W, P, AA, state_new, SVector{6,Float64}(σ[1, 1], σ[2, 2], σ[3, 3], σ[2, 3], σ[1, 3], σ[1, 2])
end

# The response with the state of the model, guarded as guarded_constitutive!
# guards the solid elements. On failure the first entry is false.
function guarded_structural_response!(
    model::SolidMechanics,
    material::Material,
    G::SMatrix,
    dNdX::SMatrix{3,NN,Float64},
    x::SMatrix{3,NN,Float64},
    block_index::Int64,
    element::Int64,
    point::Int64,
    Δt::Float64,
    need_tangent::Bool,
) where {NN}
    try
        Q = element_lattice_orientation(model, material, block_index, element)
        state = model.state_old[block_index][element][point]
        W, P, AA, state_new, σ = structural_response(material, G, dNdX, x, Q, state, Δt, need_tangent)
        number_states(material) > 0 && (model.state[block_index][element][point] = state_new)
        return true, W, P, AA, σ
    catch e
        e isa Union{NormalStressError,_MATH_ERRORS} || rethrow()
        norma_logf(4, :solve, "evaluate: caught %s in structural element", typeof(e))
        return false, 0.0, zero(SMatrix{3,3,Float64,9}), ZERO_TANGENT, zero(SVector{6,Float64})
    end
end

# The lumped mass of a six-node triangle. The row sums of its consistent mass
# are zero at the corners. The masses are instead proportional to the diagonal
# of the consistent mass and have the same sum (Hinton, Rock and Zienkiewicz,
# 1976): 3/57 of the mass at a corner and 16/57 at a midside node of a
# straight-sided triangle. For the other elements the row sums are positive,
# and on an undistorted element they equal the masses of this rule.
lumps_by_diagonal(::SMatrix{NN}) where {NN} = NN == 6

function diagonal_lumped_mass!(
    m::MVector, X::SMatrix{3,NN,T}, N::SMatrix{NN,NP,T}, dN::SArray, density_weights::AbstractVector{T}
) where {NN,NP,T}
    diagonal = zero(SVector{NN,T})
    total = zero(T)
    for point in 1:NP
        _, measure, _ = tangential_gradients(dN[:, :, point], X)
        dm = density_weights[point] * measure
        diagonal += dm * N[:, point] .* N[:, point]
        total += dm
    end
    scale = total / sum(diagonal)
    for a in 1:NN, i in 1:3
        m[3 * (a - 1) + i] = scale * diagonal[a]
    end
    return nothing
end

function evaluate_element!(
    model::SolidMechanics,
    arrays::ElementArrays,
    force_values::Vector{Float64},
    lumped_mass_values::Vector{Float64},
    stiffness_values::Vector{Float64},
    mass_values::Vector{Float64},
    block_index::Int64,
    block_element_index::Int64,
    material::Material,
    density::Float64,
    ::ElementType,
    N::SMatrix,
    dN::StructuralGradients,
    ip_weights::AbstractVector,
    ::SMatrix,
    ::SArray,
    ::AbstractVector,
    element_block_connectivity::Matrix{<:Integer},
    flags::EvaluationFlags,
    num_points::Int64,
    Δt::Float64,
    ::Union{Nothing,Vector{Vector{Float64}}},
)
    node_indices = reset_element_arrays!(arrays, element_block_connectivity, block_element_index, flags)
    X = gather_nodal(model.reference, node_indices, N)
    x = X + gather_nodal(model.displacement, node_indices, N)
    section = model.blocks[block_index].section
    element_energy = 0.0
    for point in 1:num_points
        dNdX, measure, G = tangential_gradients(dN[:, :, point], X)
        ok, W, P, AA, σ = guarded_structural_response!(
            model, material, G, dNdX, x, block_index, block_element_index, point, Δt, flags.compute_stiffness
        )
        if ok == false
            model.failed = true
            model.compute_mass = model.compute_lumped_mass = true
            model.compute_stiffness = true
            return 0.0
        end
        dvol = measure * section * ip_weights[point]
        element_energy += W * dvol
        accumulate_element_arrays!(arrays, N[:, point], dNdX, P, AA, density, dvol, flags, true)
        model.stress[block_index][block_element_index][point] = σ
    end
    if flags.compute_lumped_mass && lumps_by_diagonal(N)
        diagonal_lumped_mass!(arrays.lumped_mass, X, N, dN, density * section * ip_weights)
    end
    model.stored_energy[block_index][block_element_index] = element_energy
    store_element_values!(
        arrays, block_element_index, force_values, lumped_mass_values, stiffness_values, mass_values, flags
    )
    return element_energy
end

# ---------------------------------------------------------------------------
# Stable time step
# ---------------------------------------------------------------------------

# Area or length of an element by the block's quadrature rule.
function element_volume(X::SMatrix{3,NN,T}, dN::StructuralGradients, weights::AbstractVector) where {NN,T}
    return sum(tangential_gradients(dN[:, :, point], X)[2] * weights[point] for point in 1:size(dN, 3))
end

# The elements of two nodes per edge that the nodes of a quadratic element
# form, by node.
const LINEAR_PARTS_BAR3 = ((1, 3), (3, 2))
const LINEAR_PARTS_TRI6 = ((1, 4, 6), (4, 2, 5), (6, 5, 3), (4, 5, 6))
const LINEAR_PARTS_QUAD9 = ((1, 5, 9, 8), (5, 2, 6, 9), (9, 6, 3, 7), (8, 9, 7, 4))

function linear_measure(X::SMatrix{3,NN}) where {NN}
    NN == 2 && return norm(X[:, 2] - X[:, 1])
    NN == 3 && return triangle_area(X[:, 1], X[:, 2], X[:, 3])
    return quadrilateral_area(X[:, 1], X[:, 2], X[:, 3], X[:, 4])
end

function linear_altitude(X::SMatrix{3,NN}, measure) where {NN}
    NN == 2 && return measure
    edges = ntuple(a -> norm(X[:, mod1(a + 1, NN)] - X[:, a]), Val(NN))
    NN == 3 && return 2 * measure / maximum(edges)
    return min(measure / (0.5 * (edges[1] + edges[3])), measure / (0.5 * (edges[2] + edges[4])))
end

function smallest_part_altitude(X::SMatrix{3}, parts::NTuple{M,NTuple{K,Int}}) where {M,K}
    return minimum(
        ntuple(Val(M)) do k
            part = X[:, SVector{K,Int}(parts[k])]
            return linear_altitude(part, linear_measure(part))
        end,
    )
end

# Smallest altitude of a structural element: the length of a cable element;
# twice the area over the longest edge of a triangle; the area of a
# quadrilateral over the mean length of each pair of opposite edges. For a
# quadratic element, twice the smallest altitude of its linear parts, which
# accounts for midside nodes away from the midpoints.
function structural_altitude(element_type::ElementType, X::SMatrix{3,NN,T}, measure::T) where {NN,T}
    element_type == BAR3 && return 2 * smallest_part_altitude(X, LINEAR_PARTS_BAR3)
    element_type == TRI6 && return 2 * smallest_part_altitude(X, LINEAR_PARTS_TRI6)
    element_type == QUAD9 && return 2 * smallest_part_altitude(X, LINEAR_PARTS_QUAD9)
    return linear_altitude(X, measure)
end

# As the method for solid elements. The thickness or area multiplies both the
# stiffness and the mass and is omitted.
function element_omega_squared(
    model::SolidMechanics,
    block_index::Int,
    state_element::Int,
    material::Material,
    density::Float64,
    ::ElementType,
    X::SMatrix{3,NN,T},
    x::SMatrix{3,NN,T},
    N::SMatrix{NN,NP,T},
    dN::StructuralGradients,
    weights::AbstractVector,
    ::SMatrix,
    ::SArray,
    ::AbstractVector,
) where {NN,NP,T}
    K = create_element_matrix(T, Val(NN))
    fill!(K, zero(T))
    m = create_element_vector(T, Val(NN))
    fill!(m, zero(T))
    Q = element_lattice_orientation(model, material, block_index, state_element)
    for point in 1:NP
        dNdX, measure, G = tangential_gradients(dN[:, :, point], X)
        dvol = measure * weights[point]
        state = model.state_old[block_index][state_element][point]
        _, _, AA, _, _ = structural_response(material, G, dNdX, x, Q, state, 0.0, true)
        add_stiffness!(K, dNdX, AA, dvol)
        add_lumped_mass!(m, N[:, point], density, dvol)
    end
    lumps_by_diagonal(N) && diagonal_lumped_mass!(m, X, N, dN, density * weights)
    s = 1 ./ sqrt.(Vector(m))
    return eigmax(Symmetric(s .* Matrix(K) .* s'))
end

# ---------------------------------------------------------------------------
# Body force
# ---------------------------------------------------------------------------

function parse_body_acceleration(model_params::Parameters)
    values = get(model_params, "body acceleration", nothing)
    values === nothing && return zero(SVector{3,Float64})
    values isa AbstractVector && length(values) == 3 && all(v -> v isa Real && isfinite(v), values) ||
        norma_abort("`body acceleration` must be a list of three numbers.")
    return SVector{3,Float64}(values)
end

@inline volume_element(dNdξ::SMatrix{3,NN,T}, X::SMatrix{3,NN,T}) where {NN,T} = det(dNdξ * X')
@inline volume_element(dNdξ::SMatrix{D,NN,T}, X::SMatrix{3,NN,T}) where {D,NN,T} = tangential_gradients(dNdξ, X)[2]

# Nodal forces ∫ ρ N_a b dV of the body acceleration b on the reference
# configuration, by the rule the mass is integrated with. They are constant.
function body_force_vector(
    blocks::Vector{ElementBlockData}, materials::Vector{Solid}, reference::Matrix{Float64}, b::SVector{3,Float64}
)
    force = zeros(length(reference))
    iszero(b) && return force
    for (block, material) in zip(blocks, materials)
        add_body_force!(force, block, material.ρ * block.section * b, reference, block.mass_N, block.mass_dN)
    end
    return force
end

# With a lumped mass the body force is that mass times the body acceleration,
# so that a free body falls without deforming. The nodal forces above equal it
# when the lumped masses are row sums, which those of TRI6 are not.
function lump_body_force!(force::Vector{Float64}, lumped_mass::Vector{Float64}, b::SVector{3,Float64}, num_nodes::Int64)
    iszero(b) && return nothing
    # Without the rotational columns of beams.
    @inbounds for i in 1:(3 * num_nodes)
        force[i] = lumped_mass[i] * b[mod1(i, 3)]
    end
    return nothing
end

function add_body_force!(
    force::Vector{Float64},
    block::ElementBlockData,
    b::SVector{3,Float64},
    reference::Matrix{Float64},
    N::SMatrix{NN,NP,T},
    dN::SArray,
) where {NN,NP,T}
    for element in 1:block.num_elements
        # A beam lists its rotational columns after its nodes.
        nodes = view(block.connectivity, 1:NN, element)
        X = gather_nodal(reference, nodes, N)
        for point in 1:NP
            dvol = volume_element(dN[:, :, point], X) * block.mass_weights[point]
            for (a, node) in enumerate(nodes), i in 1:3
                force[3 * (node - 1) + i] += N[a, point] * b[i] * dvol
            end
        end
    end
    return nothing
end
