# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

abstract type Model end
using Exodus
using SparseArrays

@enum Kinematics begin
    Undefined
    Infinitesimal
    Finite
end

# One value segment per element for the assembled vectors, per block. The
# threaded element loop writes disjoint segments, so no thread-local copies or
# merges are needed; the reduction into the global vector is one pass in
# element order, which also makes the result independent of the thread count.
struct ElementValueBuffers
    force::Vector{Vector{Float64}}        # per block, num_elements * dofs per element
    lumped_mass::Vector{Vector{Float64}}
    # Per block, the degree of freedom of every value, and the inverse of
    # these maps over all blocks (inverse_map): the block and the position of
    # the values that add into each degree of freedom.
    dof_target::Vector{Vector{Int64}}
    dof_ptr::Vector{Int64}
    dof_block::Vector{Int32}
    dof_source::Vector{Int32}
end

# Fixed sparsity pattern of the global matrices with, per block and element,
# the position in the value array of every entry of the element matrix in the
# column-major order of the element matrix, and the per-element value segments
# of the stiffness and the mass. Built once on first use; the matrices are
# rebuilt each evaluation from the pattern without sorting.
struct MatrixPattern
    colptr::Vector{Int64}
    rowval::Vector{Int64}
    slots::Vector{Vector{Int64}}
    stiffness::Vector{Vector{Float64}}
    mass::Vector{Vector{Float64}}
    # Inverse of the slots over all blocks (inverse_map): the block and the
    # position of the element values that add into each nonzero.
    entry_ptr::Vector{Int64}
    entry_block::Vector{Int32}
    entry::Vector{Int32}
end

struct EvaluationFlags
    is_dynamic::Bool
    is_implicit::Bool
    is_hessian_opt::Bool
    is_matrix_free::Bool
    need_lumped_mass::Bool
    need_stiffness::Bool
    need_mass::Bool
    compute_lumped_mass::Bool
    compute_stiffness::Bool
    compute_mass::Bool
    mesh_smoothing::Bool
end

struct ElementArrays{DOFV,IFV,LMV,SM,MM}
    dofs::DOFV
    internal_force::IFV
    lumped_mass::LMV
    stiffness::SM
    mass::MM
end

# Per-block mesh data read once at construction: the connectivity and the
# shape function tables were read from the Exodus file and rebuilt on every
# evaluation before. The tables are static arrays whose type depends on the
# element type, so they are stored untyped and passed through a function
# barrier once per block.
struct ElementBlockData
    id::Int64
    element_type::ElementType
    num_points::Int64
    num_elements::Int64
    num_nodes_per_element::Int64
    connectivity::Matrix{Int64}
    N::Any
    dN::Any
    weights::Any
    # The rule the mass is integrated with: the integration points above,
    # except for the composite tetrahedron (composite_tetra10_mass_rule).
    mass_N::Any
    mass_dN::Any
    mass_weights::Any
    # The thickness of a membrane or the cross-sectional area of a cable
    # (structural_elements.jl); one for solid elements.
    section::Float64
    # The BeamData of a beam block (beam_elements.jl), otherwise nothing. The
    # rows of its connectivity are the nodes followed by their rotational
    # columns.
    beam::Any
end

# Section of a beam (beam_elements.jl). `axis` is the given direction of the
# first section axis, zero when the section is equal about both axes.
# `stiffness` multiplies the strain measures: shear along axes 1 and 2,
# extension, bending about axes 1 and 2, and torsion. The inertia per length is
# about the same three axes.
struct BeamSection
    area::Float64
    axis::SVector{3,Float64}
    stiffness::SVector{6,Float64}
    line_density::Float64
    line_inertia::SVector{3,Float64}
end

# Data of the NN-node elements of a beam block, with NP integration points for
# the energy and NM for the mass: the geometry G and H of every element for the
# two rules, the reference strains, and the section forces and moments at every
# point.
struct BeamData{NN,NP,NM,L,G,H}
    section::BeamSection
    elements::Vector{G}
    mass_elements::Vector{H}
    strains::Vector{SVector{NP,SVector{6,Float64}}}
    resultants::Matrix{SVector{6,Float64}}
    critical_step::Base.RefValue{Float64}
end

# Nodes with rotations (beam_elements.jl). `node` lists them and `column` gives,
# for every node of the mesh, its rotational column in the nodal arrays, or
# zero. `R` is the rotation at the start of the step, `inertia` the rotational
# inertia, `accumulated` the sum of the rotation vectors of the steps, and
# `moment` the prescribed moment along the coordinate axes.
struct RotationalNodes
    node::Vector{Int64}
    column::Vector{Int64}
    R::Vector{SMatrix{3,3,Float64,9}}
    inertia::Vector{SMatrix{3,3,Float64,9}}
    accumulated::Matrix{Float64}
    moment::Matrix{Float64}
    # `R` and `accumulated` at the start of the stop of a Schwarz iteration.
    stop_R::Vector{SMatrix{3,3,Float64,9}}
    stop_accumulated::Matrix{Float64}
end

# Anisotropic target for energetic mesh smoothing: a metric tensor field
# M = R diag(1/h_i^2) R' with principal sizes h_i and a rotation R whose
# columns are the principal directions (docs/notes/ems-anisotropic).  The
# field comes from one of four sources.
abstract type MetricSource end

# Principal sizes h_i(t, x, y, z) and an optional rotation vector v(t, x, y, z)
# with R = exp(hat(v)), evaluated at the centroid of the element.
struct PrincipalMetricFunctions <: MetricSource
    sizes::NTuple{3,Function}
    rotation::Union{NTuple{3,Function},Nothing}
end

# The six components M_xx, M_yy, M_zz, M_xy, M_yz, M_zx of the tensor as
# functions of t, x, y, z, evaluated at the centroid and factored by
# eigendecomposition.
struct TensorMetricFunctions <: MetricSource
    components::NTuple{6,Function}
end

# Principal sizes and rotation vectors carried by the nodes of the mesh
# (logarithms of the sizes and rotation vectors, 3 × n each), interpolated
# to an element as the mean over its nodes: the sizes geometrically, the
# rotation through its vector, which keeps the sizes exact where the frame
# turns.  The names record the nodal variables the values came from, so an
# adapted mesh can carry them under the same names: either `size_names` and
# `rotation_names` (empty when the rotation was not given and is zero), or
# `tensor_names` when the sizes and rotations were recovered from tensors.
# The matrix type is a parameter so a trial node can be appended without a
# copy (MatrixWithColumn).
mutable struct NodalPrincipalMetric{T<:AbstractMatrix{Float64}} <: MetricSource
    log_sizes::T
    rotation::T
    size_names::Vector{String}
    rotation_names::Vector{String}
    tensor_names::Vector{String}
end

# Logarithms of the tensors carried by the nodes (six components each,
# 6 × n), interpolated to an element as the mean of the logarithms
# (log-Euclidean interpolation) and factored by eigendecomposition; the
# fallback for tensor fields whose principal frame cannot be followed from
# node to node.  `names` are the nodal variables of the six components.
mutable struct NodalTensorMetric{T<:AbstractMatrix{Float64}} <: MetricSource
    log_tensor::T
    names::Vector{String}
end

# `restricted` applies the volume floor of the isotropic `size field` rule
# (see create_metric_reference).
struct MetricField
    source::MetricSource
    restricted::Bool
end

mutable struct SolidMechanics <: Model
    mesh::ExodusDatabase
    materials::Vector{Solid}
    reference::Matrix{Float64}
    displacement::Matrix{Float64}
    velocity::Matrix{Float64}
    acceleration::Matrix{Float64}
    internal_force::Vector{Float64}
    boundary_force::Vector{Float64}
    boundary_conditions::Vector{BoundaryCondition}
    state_old::Vector{Vector{Vector{Vector{Float64}}}}
    state::Vector{Vector{Vector{Vector{Float64}}}}
    prev_state_old::Vector{Vector{Vector{Vector{Float64}}}}  # saved copy for step-failure rollback
    stop_state_old::Vector{Vector{Vector{Vector{Float64}}}}  # saved copy for Schwarz-stop rollback
    stress::Vector{Vector{Vector{SVector{6,Float64}}}}
    stored_energy::Vector{Vector{Float64}}
    strain_energy::Float64
    stiffness::SparseMatrixCSC{Float64,Int64}
    mass::SparseMatrixCSC{Float64,Int64}
    lumped_mass::Vector{Float64}
    body_force::Vector{Float64}
    free_dofs::BitVector
    time::Float64
    compute_stiffness::Bool
    compute_mass::Bool
    compute_lumped_mass::Bool
    failed::Bool
    mesh_smoothing::Bool
    smooth_reference::String
    size_field::Union{Function,Nothing}  # compiled s(t,x,y,z) target edge length, or nothing
    metric_field::Union{MetricField,Nothing}  # compiled anisotropic target, or nothing
    kinematics::Kinematics
    recovery_data::AbstractRecoveryData
    # Single-mode recovery (recovery_data isa LumpedRecovery or ConsistentRecovery).
    # Each is zeros(0, 0) when the quantity is not enabled OR when in BothRecovery mode.
    recovered_stress::Matrix{Float64}                   # 6 × n_nodes
    recovered_von_mises::Matrix{Float64}                # 1 × n_nodes
    recovered_F::Matrix{Float64}                        # 9 × n_nodes
    recovered_internal_variables::Matrix{Float64}       # n_iv × n_nodes
    # BothRecovery variants.  Each is zeros(0, 0) outside both-mode or when
    # the quantity is not enabled.
    lumped_recovered_stress::Matrix{Float64}
    consistent_recovered_stress::Matrix{Float64}
    lumped_recovered_von_mises::Matrix{Float64}
    consistent_recovered_von_mises::Matrix{Float64}
    lumped_recovered_F::Matrix{Float64}
    consistent_recovered_F::Matrix{Float64}
    lumped_recovered_internal_variables::Matrix{Float64}
    consistent_recovered_internal_variables::Matrix{Float64}
    num_int_pts::Vector{Int}
    blocks::Vector{ElementBlockData}
    # Lattice orientation of every element, per block, for blocks whose
    # material has one (anisotropy.jl); empty for the other blocks.
    lattice_orientation::Vector{Vector{SMatrix{3,3,Float64,9}}}
    value_buffers::ElementValueBuffers
    matrix_pattern::Union{Nothing,MatrixPattern}
    # Tracks whether this model was constructed from restart
    # snapshot data 
    restarted::Bool
    # Nodal forces of the body acceleration, constant (structural_elements.jl).
    constant_body_force::Vector{Float64}
    body_acceleration::SVector{3,Float64}
    rotations::RotationalNodes
end

# Whether a Model subtype's restart snapshot (nodal displacement/velocity)
# fully captures the state needed to resume a run. Defaults to false; a
# model type opts in by overriding this trait next to its own struct
# definition, rather than being enumerated in a separately maintained list.
# process_restart!() (simulation.jl) calls
# supports_restart(model_type_for(model_type)) (model.jl) instead of
# checking membership in a hand-kept table, so a new Model subtype can't
# silently fall out of sync with create_model() the way the old
# RESTART_SUPPORTED_MODEL_TYPES string table could.
supports_restart(::Type{<:Model}) = false
supports_restart(::Type{SolidMechanics}) = true

include("opinf/opinf_model_types.jl")
include("kroms/krom_model_types.jl")

# Every ROM type is layered on the FOM restart machinery via its internal
# fom_model::SolidMechanics (see process_restart!() in simulation.jl and
# apply_ics(::Parameters, ::RomModel, ...) in opinf_ics_bcs.jl), so restart
# support is a property of RomModel itself, not of each individual ROM
# subtype. This one method covers LinearOpInfRom, QuadraticOpInfRom,
# CubicOpInfRom, NeuralNetworkOpInfRom, RBFKernelROM, and any future
# RomModel subtype automatically -- no separate entry needed per type.
supports_restart(::Type{<:RomModel}) = true
