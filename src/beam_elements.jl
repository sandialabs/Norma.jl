# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Geometrically exact beams (Simo 1985; Simo and Vu-Quoc 1986): a curve x(s)
# with a section frame Λ(s) at every point, whose third column starts along the
# tangent. The strain measures are Γ = Λᵀ x' and κ, the axial vector of Λᵀ Λ',
# less their reference values. The section forces and moments are linear in
# them.
#
# Interpolation. The frame in an element is Λ(s) = Λ_r exp(Σ_a N_a(s) ψ_a) with
# ψ_a = log(Λ_rᵀ Λ_a) and r the last node of the element (the node at the
# middle of BAR3). Only rotations relative to another node of the element are
# interpolated, so the strain measures are invariant under a rigid rotation and
# do not depend on the path of the solution (Crisfield and Jelenic 1999). One
# integration point fewer than nodes avoids shear locking.
#
# Unknowns. Each node of a beam has a second column in the nodal arrays, after
# those of the nodes of the mesh. It holds the rotation vector θ of the step:
# the rotation of the node is R exp(θ), with R the rotation at the start of the
# step, and commit_rotations! moves θ into R when the step is accepted. The
# forces conjugate to the rotation, the angular velocity and the angular
# acceleration are components in the frame R exp(θ). Since θ starts at zero,
# the Newmark and central difference updates of the displacements, applied to
# this column, are the updates of Simo and Vu-Quoc (1988) in the body frame.

@inline function cross_matrix(v::SVector{3,T}) where {T}
    o = zero(T)
    return SMatrix{3,3,T,9}(o, v[3], -v[2], -v[3], o, v[1], v[2], -v[1], o)
end

# sin φ / φ, (1 - cos φ) / φ², and (φ - sin φ) / φ³ as functions of t = φ², by
# their series near zero, which dual numbers also propagate through.
@inline function rotation_coefficients(t)
    if t < 1.0e-4
        return 1 - t / 6 * (1 - t / 20 * (1 - t / 42)),
        (1 - t / 12 * (1 - t / 30 * (1 - t / 56))) / 2,
        (1 - t / 20 * (1 - t / 42 * (1 - t / 72))) / 6
    end
    φ = sqrt(t)
    s, c = sincos(φ)
    return s / φ, (1 - c) / t, (φ - s) / (t * φ)
end

@inline function rotation_exponential(v::SVector{3,T}) where {T}
    a, b, _ = rotation_coefficients(dot(v, v))
    V = cross_matrix(v)
    return one(SMatrix{3,3,T,9}) + a * V + b * V * V
end

# The derivative of the exponential: exp(v + dv) = exp(v) exp(D dv) to first
# order in dv.
@inline function exponential_derivative(v::SVector{3,T}) where {T}
    _, b, c = rotation_coefficients(dot(v, v))
    V = cross_matrix(v)
    return one(SMatrix{3,3,T,9}) - b * V + c * V * V
end

# The rotation vector of a rotation by less than π.
@inline function rotation_logarithm(R::SMatrix{3,3})
    w = SVector(R[3, 2] - R[2, 3], R[1, 3] - R[3, 1], R[2, 1] - R[1, 2]) / 2
    c = (R[1, 1] + R[2, 2] + R[3, 3] - 1) / 2
    t = dot(w, w)
    if t < 1.0e-4 && c > 0
        return (1 + t * (1 / 6 + t * (3 / 40 + t * 15 / 336))) * w
    end
    s = sqrt(t)
    return (atan(s, c) / s) * w
end

# The six strain measures Γ and κ at a point, from the values and the
# derivatives with respect to the arc length of the shape functions there.
@inline function beam_strain(
    x::NTuple{NN,SVector{3}}, Λ::NTuple{NN,SMatrix{3,3}}, Np::SVector{NN}, dNp::SVector{NN}
) where {NN}
    ψ = ntuple(a -> rotation_logarithm(Λ[NN]' * Λ[a]), Val(NN - 1))
    ψp = sum(ntuple(a -> Np[a] * ψ[a], Val(NN - 1)))
    dψ = sum(ntuple(a -> dNp[a] * ψ[a], Val(NN - 1)))
    dx = sum(ntuple(a -> dNp[a] * x[a], Val(NN)))
    Γ = (Λ[NN] * rotation_exponential(ψp))' * dx
    κ = exponential_derivative(ψp) * dψ
    return vcat(Γ, κ)
end

@inline triple(q::SVector, a::Int) = SVector(q[3 * a - 2], q[3 * a - 1], q[3 * a])

# The geometry of an element: its nodal positions, the section frames of its
# nodes at zero rotation, and the shape functions, their derivatives with
# respect to the reference arc length, and the lengths of the points.
struct BeamGeometry{NN,NP,L}
    X::NTuple{NN,SVector{3,Float64}}
    frames::NTuple{NN,SMatrix{3,3,Float64,9}}
    N::NTuple{NP,SVector{NN,Float64}}
    dN::NTuple{NP,SVector{NN,Float64}}
    lengths::NTuple{NP,Float64}
end

function BeamData(
    section, elements::Vector{G}, mass_elements::Vector{H}, strains, resultants, critical_step
) where {NN,NP,NM,L,G<:BeamGeometry{NN,NP,L},H<:BeamGeometry{NN,NM,L}}
    return BeamData{NN,NP,NM,L,G,H}(section, elements, mass_elements, strains, resultants, critical_step)
end

@inline function beam_energy(
    section::BeamSection,
    geometry::BeamGeometry{NN,NP},
    strains::SVector{NP,SVector{6,Float64}},
    x::NTuple{NN,SVector{3}},
    Λ::NTuple{NN,SMatrix{3,3}},
) where {NN,NP}
    return sum(
        ntuple(Val(NP)) do p
            ε = beam_strain(x, Λ, geometry.N[p], geometry.dN[p]) - strains[p]
            return dot(ε, section.stiffness .* ε) * geometry.lengths[p] / 2
        end,
    )
end

# The derivative of D(ψ) w with respect to ψ, with D the derivative of the
# exponential.
@inline function exponential_second_derivative(ψ::SVector{3,T}, w::SVector{3,T}) where {T}
    t = dot(ψ, ψ)
    a, b, c = rotation_coefficients(t)
    # The derivatives of b and c with respect to t.
    db, dc = if t < 1.0e-4
        (-1 + t / 15 * (1 - t / 37.333333333333336)) / 24, (-1 + t / 21 * (1 - t / 48)) / 120
    else
        (a - 2 * b) / (2 * t), (b - 3 * c) / (2 * t)
    end
    v = cross(ψ, w)
    W = cross_matrix(w)
    return b * W - c * (cross_matrix(v) + cross_matrix(ψ) * W) + 2 * (dc * cross(ψ, v) - db * v) * ψ'
end

# The nodal forces and moments of an element at the unknowns q, the
# displacements followed by the rotation vectors θ: the derivative of the
# energy with respect to the displacements and to a further rotation exp(δ)
# applied after R exp(θ). With η the components of δ in the section frame, the
# variations are
#     δψ_a = D(ψ_a)⁻¹ (η_a - Δ_aᵀ η_r),  Δ_a = Λ_rᵀ Λ_a,
#     δΓ = Λᵀ δx' + Γ × (exp(ψ)ᵀ η_r + D(ψ) δψ),
#     δκ = D(ψ) δψ' + ∂(D(ψ) ψ')/∂ψ δψ.
@inline function beam_force(
    section::BeamSection,
    geometry::BeamGeometry{NN,NP,L},
    strains::SVector{NP,SVector{6,Float64}},
    R::NTuple{NN,SMatrix{3,3,Float64,9}},
    q::SVector{L,T},
) where {NN,NP,L,T}
    x = ntuple(a -> geometry.X[a] + triple(q, a), Val(NN))
    Λ = ntuple(a -> R[a] * rotation_exponential(triple(q, NN + a)) * geometry.frames[a], Val(NN))
    Δ = ntuple(a -> Λ[NN]' * Λ[a], Val(NN - 1))
    ψ = ntuple(a -> rotation_logarithm(Δ[a]), Val(NN - 1))
    Dinv = ntuple(a -> inv(exponential_derivative(ψ[a])), Val(NN - 1))
    nodal = ntuple(Val(NP)) do p
        Np, dNp, length = geometry.N[p], geometry.dN[p], geometry.lengths[p]
        ψp = sum(ntuple(a -> Np[a] * ψ[a], Val(NN - 1)))
        dψ = sum(ntuple(a -> dNp[a] * ψ[a], Val(NN - 1)))
        dx = sum(ntuple(a -> dNp[a] * x[a], Val(NN)))
        Rψ = rotation_exponential(ψp)
        D = exponential_derivative(ψp)
        Λp = Λ[NN] * Rψ
        Γ = Λp' * dx
        s = section.stiffness .* (vcat(Γ, D * dψ) - strains[p])
        n = SVector(s[1], s[2], s[3])
        m = SVector(s[4], s[5], s[6])
        # The moments conjugate to η at the point, to ψ, and to ψ'.
        μ = cross(n, Γ)
        μψ = D' * μ + exponential_second_derivative(ψp, dψ)' * m
        μdψ = D' * m
        force = length * (Λp * n)
        on_ψ = ntuple(a -> length * (Dinv[a]' * (Np[a] * μψ + dNp[a] * μdψ)), Val(NN - 1))
        on_r = length * (Rψ * μ) - sum(ntuple(a -> Δ[a] * on_ψ[a], Val(NN - 1)))
        forces = ntuple(a -> dNp[a] * force, Val(NN))
        moments = ntuple(a -> geometry.frames[a] * (a == NN ? on_r : on_ψ[min(a, NN - 1)]), Val(NN))
        return vcat(forces..., moments...)
    end
    return sum(nodal)
end

@inline function beam_stiffness(
    section::BeamSection,
    geometry::BeamGeometry{NN,NP,L},
    strains::SVector{NP,SVector{6,Float64}},
    R::NTuple{NN,SMatrix{3,3,Float64,9}},
    q::SVector{L,Float64},
) where {NN,NP,L}
    return ForwardDiff.jacobian(p -> beam_force(section, geometry, strains, R, p), q)
end

# --- Setup ---

is_beam(block::ElementBlockData) = block.beam !== nothing
has_rotations(model::SolidMechanics) = !isempty(model.rotations.node)
num_mesh_nodes(model::SolidMechanics) = size(model.reference, 2) - length(model.rotations.node)

function is_beam_block(model_params::Parameters, block_name::AbstractString)
    entry = get(get(model_params, "structural elements", Parameters()), block_name, nothing)
    return entry isa AbstractDict && get(entry, "type", "") == "beam"
end

beam_num_int_pts(element_type::ElementType) = element_type == BAR3 ? 2 : 1

# The nodes of the beam blocks, each of which receives a rotational column.
function create_rotational_nodes(
    model_params::Parameters, input_mesh::ExodusDatabase, block_names::Vector{String}, num_nodes::Integer
)
    has_rotation = falses(num_nodes)
    for (block, name) in zip(Exodus.read_sets(input_mesh, Block), block_names)
        is_beam_block(model_params, name) || continue
        has_rotation[vec(Int64.(get_block_connectivity(input_mesh, block.id)))] .= true
    end
    node = findall(has_rotation)
    column = zeros(Int64, num_nodes)
    column[node] = num_nodes .+ eachindex(node)
    return RotationalNodes(
        node,
        column,
        fill(one(SMatrix{3,3,Float64,9}), length(node)),
        zeros(SMatrix{3,3,Float64,9}, length(node)),
        zeros(3, length(node)),
        zeros(3, length(node)),
        fill(one(SMatrix{3,3,Float64,9}), length(node)),
        zeros(3, length(node)),
    )
end

function positive_entry(entry::AbstractDict, key::String, block_name::AbstractString)
    haskey(entry, key) || norma_abortf("Block %s: a beam requires the key `%s`.", block_name, key)
    value = entry[key]
    value isa Real && isfinite(value) && value > 0 ||
        norma_abortf("Block %s: the %s of a beam must be a positive number.", block_name, key)
    return Float64(value)
end

# One positive number for both axes of the section, or one per axis.
function section_pair(entry::AbstractDict, key::String, default, block_name::AbstractString)
    value = get(entry, key, default)
    value === nothing && norma_abortf("Block %s: a beam requires the key `%s`.", block_name, key)
    pair = value isa Real ? [value, value] : value
    pair isa AbstractVector && length(pair) == 2 && all(v -> v isa Real && isfinite(v) && v > 0, pair) ||
        norma_abortf("Block %s: the %s of a beam must be one or two positive numbers.", block_name, key)
    return SVector{2,Float64}(pair)
end

function BeamSection(model_params::Parameters, block_name::AbstractString, material::Solid)
    entry = model_params["structural elements"][block_name]
    material isa SaintVenant_Kirchhoff ||
        norma_abortf("Block %s: a beam requires the material `Saint-Venant Kirchhoff`.", block_name)
    area = positive_entry(entry, "area", block_name)
    second = section_pair(entry, "second moments of area", nothing, block_name)
    torsion = positive_entry(entry, "torsion constant", block_name)
    correction = section_pair(entry, "shear correction factors", 5 / 6, block_name)
    orientation = get(entry, "orientation", nothing)
    if orientation === nothing
        second[1] == second[2] && correction[1] == correction[2] || norma_abortf(
            "Block %s: a beam whose section differs between its axes requires `orientation`, the direction of axis 1.",
            block_name,
        )
        axis = zero(SVector{3,Float64})
    else
        orientation isa AbstractVector &&
        length(orientation) == 3 &&
        all(v -> v isa Real && isfinite(v), orientation) ||
            norma_abortf("Block %s: the orientation of a beam must be three numbers.", block_name)
        axis = SVector{3,Float64}(orientation)
        norm(axis) > 0 || norma_abortf("Block %s: the orientation of a beam must not be zero.", block_name)
    end
    E, G = material.E, material.μ
    return BeamSection(
        area,
        axis,
        SVector(
            G * area * correction[1], G * area * correction[2], E * area, E * second[1], E * second[2], G * torsion
        ),
        material.ρ * area,
        material.ρ * SVector(second[1], second[2], second[1] + second[2]),
    )
end

# The section frame with its third axis along the tangent and its first in the
# plane of the tangent and `axis`.
function section_frame(tangent::SVector{3,Float64}, axis::SVector{3,Float64})
    e3 = normalize(tangent)
    e1 = axis - dot(axis, e3) * e3
    norm(e1) > 1.0e-6 * norm(axis) || norma_abort("The `orientation` of a beam is parallel to its axis.")
    e1 = normalize(e1)
    return hcat(e1, cross(e3, e1), e3)
end

# The derivatives of the shape functions at the nodes.
nodal_derivatives(::Val{2}) = (SVector(-0.5, 0.5), SVector(-0.5, 0.5))
nodal_derivatives(::Val{3}) = (SVector(-1.5, -0.5, 2.0), SVector(0.5, 1.5, -2.0), SVector(-0.5, 0.5, 0.0))

function nodal_frames(X::NTuple{NN,SVector{3,Float64}}, axis::SVector{3,Float64}) where {NN}
    if iszero(axis)
        # A section equal about both axes: the coordinate axis that is closest
        # to normal to the element.
        k = argmin(abs.(X[2] - X[1]))
        axis = SVector(ntuple(i -> Float64(i == k), Val(3)))
    end
    derivatives = nodal_derivatives(Val(NN))
    return ntuple(a -> section_frame(sum(ntuple(b -> derivatives[a][b] * X[b], Val(NN))), axis), Val(NN))
end

function BeamGeometry(
    X::NTuple{NN,SVector{3,Float64}},
    frames::NTuple{NN,SMatrix{3,3,Float64,9}},
    N::SMatrix{NN,NP,Float64},
    dN::SArray{Tuple{1,NN,NP},Float64},
    weights::SVector{NP,Float64},
) where {NN,NP}
    derivatives = ntuple(p -> SVector{NN}(ntuple(a -> dN[1, a, p], Val(NN))), Val(NP))
    jacobians = ntuple(p -> norm(sum(ntuple(a -> derivatives[p][a] * X[a], Val(NN)))), Val(NP))
    return BeamGeometry{NN,NP,6 * NN}(
        X,
        frames,
        ntuple(p -> N[:, p], Val(NP)),
        ntuple(p -> derivatives[p] / jacobians[p], Val(NP)),
        ntuple(p -> jacobians[p] * weights[p], Val(NP)),
    )
end

# The data of a beam block. The nodal rotational inertia of its elements, with
# components along the coordinate axes at zero rotation, is added to
# `rotations`.
function create_beam_data(
    section::BeamSection,
    connectivity::Matrix{Int64},
    reference::Matrix{Float64},
    N::SMatrix{NN,NP,Float64},
    dN::SArray,
    weights::SVector{NP,Float64},
    mass_N::SMatrix,
    mass_dN::SArray,
    mass_weights::SVector,
    rotations::RotationalNodes,
) where {NN,NP}
    num_elements = size(connectivity, 2)
    elements = map(1:num_elements) do e
        X = ntuple(a -> SVector{3}(view(reference, :, connectivity[a, e])), Val(NN))
        return BeamGeometry(X, nodal_frames(X, section.axis), N, dN, weights)
    end
    strains = map(elements) do g
        return SVector(ntuple(p -> beam_strain(g.X, g.frames, g.N[p], g.dN[p]), Val(NP)))
    end
    mass_elements = map(g -> BeamGeometry(g.X, g.frames, mass_N, mass_dN, mass_weights), elements)
    for (e, g) in enumerate(mass_elements), a in 1:NN
        k = rotations.column[connectivity[a, e]] - length(rotations.column)
        rotations.inertia[k] += nodal_length(g, a) * section_inertia(section, g.frames[a])
    end
    resultants = fill(zero(SVector{6,Float64}), NP, num_elements)
    return BeamData(section, elements, mass_elements, strains, resultants, Ref(NaN))
end

@inline nodal_length(g::BeamGeometry{NN,NP}, a::Int) where {NN,NP} = sum(ntuple(p -> g.N[p][a] * g.lengths[p], Val(NP)))
@inline section_inertia(section::BeamSection, Λ::SMatrix{3,3}) = Λ * (section.line_inertia .* Λ')

# The rotational columns of the nodes of a set.
function rotation_columns(model::Model, nodes::AbstractVector{<:Integer}, name::String)
    model isa SolidMechanics && all(n -> model.rotations.column[n] > 0, nodes) ||
        norma_abortf("Node set %s: a rotation component requires every node to belong to a beam.", name)
    return model.rotations.column[nodes]
end

const ROTATION_PREFIX = "rotation "

# A component `rotation x` as its parameters with the component `x`, and
# whether it is one.
function split_rotation_component(params::Parameters)
    component = get(params, "component", "")
    component isa String && startswith(component, ROTATION_PREFIX) || return params, false
    stripped = copy(params)
    stripped["component"] = component[(length(ROTATION_PREFIX) + 1):end]
    return stripped, true
end

function check_beam_options(sim::SingleDomainSimulation)
    model = sim.model
    model isa SolidMechanics && has_rotations(model) || return nothing
    integrator, solver = sim.integrator, sim.solver
    integrator isa Newmark &&
        integrator.hht_alpha > 0.0 &&
        norma_abort("`HHT alpha` is not implemented for models with beams.")
    integrator isa CentralDifference ||
        uses_direct_solver(solver) ||
        norma_abort("A model with beams requires the `Hessian minimizer` with `linear solver: direct`.")
    return nothing
end

# --- Evaluation ---

@inline function beam_section_stress(section::BeamSection, n::SVector{3}, t::SVector{3})
    # The mean over the section of the stress n ⊗ t / A, its symmetric part.
    s = (n * t' + t * n') / (2 * section.area)
    return SVector(s[1, 1], s[2, 2], s[3, 3], s[2, 3], s[1, 3], s[1, 2])
end

function evaluate_beam_element!(
    model::SolidMechanics,
    arrays::ElementArrays,
    beam::BeamData{NN,NP,NM,L},
    e::Int64,
    block_index::Int64,
    connectivity::Matrix{Int64},
    flags::EvaluationFlags,
) where {NN,NP,NM,L}
    section = beam.section
    geometry = beam.elements[e]
    strains = beam.strains[e]
    offset = length(model.rotations.column)
    q = SVector{L,Float64}(ntuple(i -> @inbounds(model.displacement[arrays.dofs[i]]), Val(L)))
    R = ntuple(a -> model.rotations.R[connectivity[NN + a, e] - offset], Val(NN))
    x = ntuple(a -> geometry.X[a] + triple(q, a), Val(NN))
    Λ = ntuple(a -> R[a] * rotation_exponential(triple(q, NN + a)) * geometry.frames[a], Val(NN))
    energy = beam_energy(section, geometry, strains, x, Λ)
    if !isfinite(energy)
        model.failed = true
        model.compute_mass = model.compute_lumped_mass = model.compute_stiffness = true
        norma_log(0, :error, "The energy of a beam element is not finite.")
        return 0.0
    end
    arrays.internal_force .= beam_force(section, geometry, strains, R, q)
    for p in 1:NP
        ε = beam_strain(x, Λ, geometry.N[p], geometry.dN[p])
        resultant = section.stiffness .* (ε - strains[p])
        beam.resultants[p, e] = resultant
        ψ = sum(ntuple(a -> geometry.N[p][a] * rotation_logarithm(Λ[NN]' * Λ[a]), Val(NN)))
        Λp = Λ[NN] * rotation_exponential(ψ)
        n = Λp * SVector(resultant[1], resultant[2], resultant[3])
        model.stress[block_index][e][p] = beam_section_stress(section, n, Λp[:, 3])
    end
    flags.compute_stiffness && (arrays.stiffness .= beam_stiffness(section, geometry, strains, R, q))
    mass = beam.mass_elements[e]
    if flags.compute_lumped_mass
        # One rotational inertia for the three axes, the polar one, so that
        # the lumped mass is diagonal in every frame. It is exact for torsion
        # and larger than the exact one for bending.
        for a in 1:NN, i in 1:3
            arrays.lumped_mass[3 * (a - 1) + i] = section.line_density * nodal_length(mass, a)
            arrays.lumped_mass[3 * (NN + a - 1) + i] = section.line_inertia[3] * nodal_length(mass, a)
        end
    end
    if flags.compute_mass
        for b in 1:NN, a in 1:NN
            m = section.line_density * sum(ntuple(p -> mass.N[p][a] * mass.N[p][b] * mass.lengths[p], Val(NM)))
            for i in 1:3
                arrays.mass[3 * (a - 1) + i, 3 * (b - 1) + i] = m
            end
        end
        for a in 1:NN
            J = nodal_length(mass, a) * section_inertia(section, mass.frames[a])
            k = 3 * (NN + a - 1)
            for j in 1:3, i in 1:3
                arrays.mass[k + i, k + j] = J[i, j]
            end
        end
    end
    model.stored_energy[block_index][e] = energy
    return energy
end

# As evaluate_block! of the other elements.
function evaluate_beam_block!(
    model::SolidMechanics,
    force_values::Vector{Float64},
    lumped_mass_values::Vector{Float64},
    stiffness_values::Vector{Float64},
    mass_values::Vector{Float64},
    block_index::Int64,
    beam::BeamData{NN},
    connectivity::Matrix{Int64},
    flags::EvaluationFlags,
) where {NN}
    # A static parameter captured by the closures would be a runtime value.
    num_element_nodes = Val(2 * NN)
    init() = create_element_arrays(num_element_nodes, flags)
    energies = chunk_results(Float64, init, size(connectivity, 2)) do elements, arrays
        energy = 0.0
        for e in elements
            model.failed && break
            reset_element_arrays!(arrays, connectivity, e, flags)
            energy += evaluate_beam_element!(model, arrays, beam, e, block_index, connectivity, flags)
            store_element_values!(arrays, e, force_values, lumped_mass_values, stiffness_values, mass_values, flags)
        end
        return energy
    end
    return !model.failed, sum(energies)
end

# The terms of the rotational columns that belong to the nodes: the gyroscopic
# moment W × J W of the consistent mass, with W the angular velocity, and the
# prescribed moments m, whose components in the frame of the node are
# (R exp θ)ᵀ m. The lumped rotational inertia has no gyroscopic moment.
function add_rotational_terms!(model::SolidMechanics, integrator::TimeIntegrator, stiffness_assembled::Bool)
    rotations = model.rotations
    offset = length(rotations.column)
    gyroscopic = integrator isa Newmark
    for k in eachindex(rotations.node)
        c = offset + k
        dofs = SVector(3 * c - 2, 3 * c - 1, 3 * c)
        θ = SVector{3,Float64}(view(model.displacement, :, c))
        m = SVector{3,Float64}(view(rotations.moment, :, k))
        moment = -((rotations.R[k] * rotation_exponential(θ))' * m)
        tangent = cross_matrix(moment) * exponential_derivative(θ)
        if gyroscopic
            J = rotations.inertia[k]
            W = SVector{3,Float64}(view(model.velocity, :, c))
            moment += cross(W, J * W)
            rate = integrator.γ / (integrator.β * integrator.time_step)
            tangent += rate * (cross_matrix(W) * J - cross_matrix(J * W))
        end
        for i in 1:3
            model.internal_force[dofs[i]] += moment[i]
        end
        if stiffness_assembled && !iszero(tangent)
            for j in 1:3, i in 1:3
                model.stiffness[dofs[i], dofs[j]] += tangent[i, j]
            end
        end
    end
    return nothing
end

# The rotation of the accepted step becomes the one the next step starts from.
function commit_rotations!(model::SolidMechanics)
    rotations = model.rotations
    offset = length(rotations.column)
    for k in eachindex(rotations.node)
        θ = SVector{3,Float64}(view(model.displacement, :, offset + k))
        iszero(θ) && continue
        R = rotations.R[k] * rotation_exponential(θ)
        # One step of the iteration for the closest rotation keeps the error of
        # orthogonality from growing over many steps.
        rotations.R[k] = R * (3 * one(R) - R' * R) / 2
        for i in 1:3
            rotations.accumulated[i, k] += θ[i]
            model.displacement[i, offset + k] = 0.0
        end
    end
    return nothing
end

commit_rotations!(::Model) = nothing

# A prescribed rotation component is a function of time whose increment since
# the start of the step is imposed on θ.
function subtract_accumulated_rotation!(model::SolidMechanics, columns::AbstractVector{<:Integer}, component::Int64)
    offset = length(model.rotations.column)
    for c in columns
        c > offset && (model.displacement[component, c] -= model.rotations.accumulated[component, c - offset])
    end
    return nothing
end

# The critical step of central difference from the largest frequency of the
# elements in the reference configuration. The section stiffness does not
# change with the deformation, so it is computed once.
function beam_critical_step(beam::BeamData{NN,NP,NM,L}) where {NN,NP,NM,L}
    isnan(beam.critical_step[]) || return beam.critical_step[]
    section = beam.section
    R = ntuple(_ -> one(SMatrix{3,3,Float64,9}), Val(NN))
    step = Inf
    for (geometry, mass, strains) in zip(beam.elements, beam.mass_elements, beam.strains)
        K = beam_stiffness(section, geometry, strains, R, zero(SVector{L,Float64}))
        m = [
            (n <= NN ? section.line_density : section.line_inertia[3]) * nodal_length(mass, mod1(n, NN)) for
            n in 1:(2 * NN) for _ in 1:3
        ]
        scale = Diagonal(1 ./ sqrt.(m))
        step = min(step, 2 / sqrt(eigmax(Symmetric(scale * Matrix(K) * scale))))
    end
    beam.critical_step[] = step
    return step
end

# --- Output ---

# Rotation vectors of the nodes, and the angular velocities along the
# coordinate axes; zero at the nodes of other elements.
function nodal_rotations(model::SolidMechanics)
    rotations = model.rotations
    offset = length(rotations.column)
    vectors, velocities = zeros(3, offset), zeros(3, offset)
    for (k, node) in enumerate(rotations.node)
        R = rotations.R[k] * rotation_exponential(SVector{3,Float64}(view(model.displacement, :, offset + k)))
        vectors[:, node] = rv_of_rt(R)
        velocities[:, node] = R * SVector{3,Float64}(view(model.velocity, :, offset + k))
    end
    return vectors, velocities
end

const ROTATION_NAMES = ["rotation_x", "rotation_y", "rotation_z"]
const ANGULAR_VELOCITY_NAMES = ["angular_velocity_x", "angular_velocity_y", "angular_velocity_z"]
const SECTION_RESULTANT_NAMES = [
    "section_force_1", "section_force_2", "section_force_3", "section_moment_1", "section_moment_2", "section_moment_3"
]
