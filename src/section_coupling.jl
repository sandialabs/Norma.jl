# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Nonoverlapping Schwarz coupling of a beam to a solid (`Schwarz section`).
#
# The interface is a side set of the solid, the section, and one node of the
# beam. With W the mass matrix of the section, ρ_a the reference positions of
# its nodes relative to their mean X̄, and d_a the current ones relative to
# their mean x̄, all means weighted with W, the mean rotation Q of the section
# minimizes Σ W_ab (d_a - Q ρ_a)·(d_b - Q ρ_b). It is the rotation of the polar
# decomposition of S = Σ W_ab d_a ⊗ ρ_b, so a rigid motion of the section gives
# that motion exactly, and the section remains free to deform otherwise.
#
# The beam is the Dirichlet side: its node at X_b takes the position
# x̄ + Q (X_b - X̄) and the rotation Q. The solid is the Neumann side: it
# receives the opposite n of the force and m of the moment that act on the beam
# there. Its nodal forces are those whose power for any velocity of the
# section equals the power of n and m for the resulting mean motion. The
# variation of Q is δω = A⁻¹ Σ W_ab r_a × δx_b with r_a = Q ρ_a and
# A = tr(G) I - G, G = Σ W_ab r_a ⊗ d_b.
#
# The unknown of the Schwarz iteration is the motion of the beam node: its
# displacement and its rotation vector relative to the rotation at the start
# of the stop.

# The mean position and the mean rotation of a section at the displacements u.
function section_motion(bc::SolidMechanicsSolidSectionSchwarzBoundaryCondition, u::AbstractMatrix{Float64})
    num_nodes = length(bc.global_from_local_map)
    x = [SVector{3}(bc.positions[a] + SVector{3}(view(u, :, bc.global_from_local_map[a]))) for a in 1:num_nodes]
    center = sum(bc.weights[a] * x[a] for a in 1:num_nodes)
    d = x .- Ref(center)
    S = sum(d[a] * bc.weighted_offsets[a]' for a in 1:num_nodes)
    U, _, V = svd(S)
    Q = U * Diagonal(SVector(1.0, 1.0, det(U) * det(V))) * V'
    return center, SMatrix{3,3,Float64,9}(Q), d
end

# The displacement and the rotation of the beam node that the section gives.
function beam_node_motion(bc::SolidMechanicsSolidSectionSchwarzBoundaryCondition, u, X::SVector{3,Float64})
    center, Q, _ = section_motion(bc, u)
    return center + Q * (X - bc.center) - X, Q
end

# The nodal forces on the section, at its displacements u, from the force and
# the moment on the beam node position X.
function section_forces(
    bc::SolidMechanicsSolidSectionSchwarzBoundaryCondition,
    u::AbstractMatrix{Float64},
    X::SVector{3,Float64},
    force::SVector{3,Float64},
    moment::SVector{3,Float64},
)
    _, Q, d = section_motion(bc, u)
    r = [Q * offset for offset in bc.weighted_offsets]  # Σ_a W_ab r_a
    G = sum(r[b] * d[b]' for b in eachindex(d))
    A = tr(G) * one(G) - G
    α = A \ (moment + cross(Q * (X - bc.center), force))
    return [bc.weights[b] * force + cross(α, r[b]) for b in eachindex(d)]
end

# --- Setup ---

function section_partner(subsim::SingleDomainSimulation, bc_params::Parameters)
    sim = subsim.parent
    name = get(bc_params, "source", "")
    sim !== nothing && haskey(sim.handle_by_name, name) ||
        norma_abortf("`Schwarz section` in %s: the `source` `%s` is not a subdomain.", subsim.name, name)
    partner = sim.subsims[sim.handle_by_name[name].id]
    for s in (subsim, partner)
        s.model isa SolidMechanics && s.integrator isa QuasiStatic ||
            norma_abortf("`Schwarz section`: subdomain %s must be a quasi-static full-order model.", s.name)
        integrator, step = s.integrator, sim.controller.time_step
        integrator.minimum_time_step == integrator.maximum_time_step &&
        isapprox(integrator.time_step, step; rtol=1e-9) ||
            norma_abortf("`Schwarz section`: subdomain %s must use the time step of the controller.", s.name)
    end
    isempty(sim.swaps) || norma_abort("`Schwarz section` does not support `swaps`.")
    return partner
end

function required_set(bc_params::Parameters, key::String, name::String)
    haskey(bc_params, key) || norma_abortf("`Schwarz section` in %s requires the key `%s`.", name, key)
    return String(bc_params[key])
end

function create_section_bc(subsim::SingleDomainSimulation, input_mesh::ExodusDatabase, bc_params::Parameters)
    partner = section_partner(subsim, bc_params)
    haskey(bc_params, "node set") == haskey(bc_params, "side set") && norma_abortf(
        "`Schwarz section` in %s requires either `node set`, for the beam, or `side set`, for the solid.",
        subsim.name,
    )
    model = subsim.model
    if haskey(bc_params, "node set")
        name = String(bc_params["node set"])
        source = required_set(bc_params, "source side set", subsim.name)
        set_id = node_set_id_from_name(name, input_mesh)
        nodes = Int64.(Exodus.read_node_set_nodes(input_mesh, set_id))
        length(nodes) == 1 || norma_abortf("`Schwarz section`: node set %s must contain one node.", name)
        column = rotation_columns(model, nodes, name)[1]
        return SolidMechanicsBeamSectionSchwarzBoundaryCondition(
            name,
            set_id,
            nodes,
            column,
            source,
            0,
            Float64[],
            -1,
            zero(SVector{3,Float64}),
            zero(SVector{3,Float64}),
            subsim.parent,
            subsim.handle,
            partner.handle,
        )
    end
    name = String(bc_params["side set"])
    source = required_set(bc_params, "source node set", subsim.name)
    has_structural_elements(model) &&
        norma_abortf("`Schwarz section`: side set %s must belong to a subdomain of solid elements.", name)
    set_id = side_set_id_from_name(name, input_mesh)
    num_nodes_sides, side_nodes = Exodus.read_side_set_node_list(input_mesh, set_id)
    side_nodes = Int64.(side_nodes)
    nodes = unique(side_nodes)
    local_index = Dict(node => a for (a, node) in enumerate(nodes))
    W = zeros(length(nodes), length(nodes))
    first_node = 1
    for n in Int64.(num_nodes_sides)
        facet = side_nodes[first_node:(first_node + n - 1)]
        rows = [local_index[node] for node in facet]
        W[rows, rows] += get_side_set_nodal_stiffness(model.reference[:, facet], 0.0)
        first_node += n
    end
    positions = [SVector{3,Float64}(view(model.reference, :, node)) for node in nodes]
    area = sum(W)
    weights = vec(sum(W; dims=1)) / area
    center = sum(weights .* positions)
    offsets = positions .- Ref(center)
    weighted_offsets = [sum(W[a, b] * offsets[a] for a in eachindex(nodes)) for b in eachindex(nodes)]
    second = sum(weighted_offsets[b] * offsets[b]' for b in eachindex(nodes))
    moments = svdvals(second)
    moments[2] > 1.0e-10 * moments[1] ||
        norma_abortf("`Schwarz section`: side set %s is a line or a point, which has no mean rotation.", name)
    return SolidMechanicsSolidSectionSchwarzBoundaryCondition(
        name,
        set_id,
        nodes,
        positions,
        weights,
        weighted_offsets,
        center,
        sqrt(tr(second) / area),
        zeros(3, size(model.reference, 2)),
        source,
        0,
        subsim.parent,
        subsim.handle,
        partner.handle,
    )
end

const SectionSchwarzBoundaryCondition = Union{
    SolidMechanicsBeamSectionSchwarzBoundaryCondition,SolidMechanicsSolidSectionSchwarzBoundaryCondition
}

function pair_bc(bc::SectionSchwarzBoundaryCondition, ::Int64)
    partners = coupled_subsim_of(bc).model.boundary_conditions
    index = findfirst(partners) do other
        return other isa SectionSchwarzBoundaryCondition &&
               typeof(other) != typeof(bc) &&
               other.name == bc.coupled_bc_name &&
               other.coupled_bc_name == bc.name &&
               other.coupled_handle.id == bc.self_handle.id
    end
    index === nothing && norma_abortf(
        "`Schwarz section` on %s of subdomain %s has no partner condition on %s of subdomain %s.",
        bc.name,
        self_subsim_of(bc).name,
        bc.coupled_bc_name,
        coupled_subsim_of(bc).name,
    )
    bc.coupled_bc_index = index
    return nothing
end

# A subdomain with structural elements must be coupled through sections, which
# only a beam has, and no other Schwarz condition may have it as a partner.
# The mesh swaps, which do not transfer rotations, are rejected with the
# sections (section_partner).
function check_structural_coupling(sim::SingleDomainSimulation)
    sim.parent === nothing && return nothing
    structural(s) = s.model isa SolidMechanics && has_structural_elements(s.model)
    conditions = get(sim.params, "boundary conditions", Parameters())
    structural(sim) &&
        !haskey(conditions, "Schwarz section") &&
        norma_abortf(
            "Subdomain %s: the coupling of structural elements is implemented for `Schwarz section` only.", sim.name
        )
    for (type, entries) in conditions
        occursin("Schwarz", type) && type != "Schwarz section" || continue
        partners = [get(sim.parent.handle_by_name, get(entry, "source", ""), nothing) for entry in entries]
        structural(sim) || any(h -> h !== nothing && structural(sim.parent.subsims[h.id]), partners) || continue
        norma_abortf("Subdomain %s: the coupling of structural elements by `%s` is not implemented.", sim.name, type)
    end
    return nothing
end

# --- Exchange ---

# At the end of the pass of a subdomain: the force and the moment that act on
# the beam node, along the coordinate axes, and the displacements of the
# section, at which the solid takes the directions of its nodal forces in the
# next pass.
function record_section_state!(subsim::SingleDomainSimulation)
    model = subsim.model
    model isa SolidMechanics || return nothing
    for bc in model.boundary_conditions
        if bc isa SolidMechanicsSolidSectionSchwarzBoundaryCondition
            copyto!(bc.displacement, model.displacement)
        elseif bc isa SolidMechanicsBeamSectionSchwarzBoundaryCondition
            reaction(c) = SVector(
                ntuple(Val(3)) do i
                    k = 3 * (c - 1) + i
                    return model.internal_force[k] - model.body_force[k] - model.boundary_force[k]
                end,
            )
            R = model.rotations.R[bc.column - length(model.rotations.column)]
            bc.force = reaction(bc.global_from_local_map[1])
            bc.moment = R * reaction(bc.column)
        end
    end
    return nothing
end

function apply_bc(model::SolidMechanics, bc::SolidMechanicsSolidSectionSchwarzBoundaryCondition)
    beam = coupled_bc_of(bc)
    X = SVector{3,Float64}(view(coupled_subsim_of(bc).model.reference, :, beam.global_from_local_map[1]))
    forces = section_forces(bc, bc.displacement, X, -beam.force, -beam.moment)
    for (node, f) in zip(bc.global_from_local_map, forces), i in 1:3
        model.boundary_force[3 * (node - 1) + i] += f[i]
    end
    return nothing
end

# The motion of the beam node that the present state of the solid gives, as
# the six unknowns of the iteration, with the rotation vector multiplied by the
# radius of gyration of the section so that all six are lengths.
function returned_section_motion(model::SolidMechanics, bc::SolidMechanicsBeamSectionSchwarzBoundaryCondition)
    solid = coupled_bc_of(bc)
    u = reshape(partner_fields(bc, model.time)[1], 3, :)
    X = SVector{3,Float64}(view(model.reference, :, bc.global_from_local_map[1]))
    displacement, Q = beam_node_motion(solid, u, X)
    R = model.rotations.stop_R[bc.column - length(model.rotations.column)]
    return Vector(vcat(displacement, solid.radius * rotation_logarithm(R' * Q)))
end

# The next iterate of every section of the beam subdomain, computed at the
# first application of a Schwarz iteration. Under Anderson acceleration they
# share the coefficients of one least-squares problem, since the motion of one
# section depends on the forces at the others through the beam.
function update_section_iterates!(model::SolidMechanics, controller::MultiDomainTimeController)
    bcs = [bc for bc in model.boundary_conditions if bc isa SolidMechanicsBeamSectionSchwarzBoundaryCondition]
    iteration = controller.iteration_number
    all(bc -> bc.iteration == iteration && iteration > 0, bcs) && return nothing
    returned = [returned_section_motion(model, bc) for bc in bcs]
    if iteration == 0 || any(bc -> isempty(bc.iterate), bcs)
        for (bc, g) in zip(bcs, returned)
            bc.iterate = g
        end
    elseif controller.relaxation_method === :anderson
        state = get!(AndersonState, ANDERSON_STATE, controller)
        entries = [
            (
                history=get!(AndersonHistory, state.histories, relaxation_key(bc)),
                xs=[bc.iterate],
                gs=[g],
                t=g - bc.iterate,
            ) for (bc, g) in zip(bcs, returned)
        ]
        next = anderson_stacked_step!(entries, controller.relaxation_parameter, controller.anderson_depth)
        for (bc, data) in zip(bcs, next)
            bc.iterate = data[1]
        end
        record_anderson_memory!(controller)
    else
        for (bc, g) in zip(bcs, returned)
            key = relaxation_key(bc)
            slot = relaxation_slot!(controller, key, model.time)
            θ = relaxation_theta!(bc, key, slot, iteration, g, bc.iterate)
            record_relaxation_factor!(controller, θ)
            bc.iterate = θ * g + (1 - θ) * bc.iterate
        end
    end
    for bc in bcs
        bc.iteration = iteration
    end
    return nothing
end

function apply_bc(model::SolidMechanics, bc::SolidMechanicsBeamSectionSchwarzBoundaryCondition)
    update_section_iterates!(model, bc.parent.controller)
    k = bc.column - length(model.rotations.column)
    node = bc.global_from_local_map[1]
    radius = coupled_bc_of(bc).radius
    target = model.rotations.stop_R[k] * rotation_exponential(triple(SVector{6}(bc.iterate), 2) / radius)
    θ = rotation_logarithm(model.rotations.R[k]' * target)
    for i in 1:3
        model.displacement[i, node] = bc.iterate[i]
        model.displacement[i, bc.column] = θ[i]
        model.free_dofs[3 * (node - 1) + i] = false
        model.free_dofs[3 * (bc.column - 1) + i] = false
    end
    return nothing
end

# The rotations at the start of the stop, from which every Schwarz iteration
# integrates the stop again.
function save_stop_rotations!(model::SolidMechanics)
    copyto!(model.rotations.stop_R, model.rotations.R)
    copyto!(model.rotations.stop_accumulated, model.rotations.accumulated)
    return nothing
end

function restore_stop_rotations!(model::SolidMechanics)
    copyto!(model.rotations.R, model.rotations.stop_R)
    copyto!(model.rotations.accumulated, model.rotations.stop_accumulated)
    return nothing
end

save_stop_rotations!(::Model) = nothing
restore_stop_rotations!(::Model) = nothing

# The displacements of a subdomain at the end of a pass, for the convergence
# criterion of the Schwarz iteration. The rotational columns of a beam are zero
# after an accepted step, whatever its rotations, so they receive the rotation
# vectors since the start of the stop, multiplied by the largest radius of
# gyration of the coupled sections, which makes them lengths.
function displacement_iterate(subsim::SingleDomainSimulation)
    u = copy(subsim.integrator.displacement)
    model = subsim.model
    model isa SolidMechanics || return u
    radii = [
        coupled_bc_of(bc).radius for
        bc in model.boundary_conditions if bc isa SolidMechanicsBeamSectionSchwarzBoundaryCondition
    ]
    isempty(radii) && return u
    (; R, stop_R, column) = model.rotations
    for k in eachindex(column)
        u[(3 * column[k] - 2):(3 * column[k])] = maximum(radii) * rotation_logarithm(stop_R[k]' * R[k])
    end
    return u
end
