# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

using NPZ

function basis_inner_product_from_params(params::Parameters)
    value = get(params["model"], "basis inner product", "euclidean")
    value isa AbstractString || norma_abort("`model: basis inner product` must be `euclidean` or `mass`.")
    mode = Symbol(lowercase(String(value)))
    mode in (:euclidean, :mass) ||
        norma_abort("`model: basis inner product` must be `euclidean` or `mass` (got '$value').")
    return mode
end

function initial_basis_projector(basis::Array{Float64}, mode::Symbol)
    num_modes = size(basis, 3)
    if mode == :euclidean
        return Matrix(reshape(basis, :, num_modes)')
    end
    return zeros(0, 0)
end

function build_mass_basis_projector(
    basis::Array{Float64},
    mass::SparseMatrixCSC{Float64,Int64},
    free_dofs::BitVector;
    validate::Bool=true,
)
    num_modes = size(basis, 3)
    basis_matrix = reshape(basis, :, num_modes)
    num_dofs = size(basis_matrix, 1)
    size(mass) == (num_dofs, num_dofs) ||
        norma_abort("Basis and consistent mass matrix have incompatible dimensions.")
    length(free_dofs) == num_dofs ||
        norma_abort("Basis and free-DOF mask have incompatible dimensions.")
    any(free_dofs) || norma_abort("Cannot project a ROM state because there are no free full-order DOFs.")

    projector = zeros(num_modes, num_dofs)
    free_basis = basis_matrix[free_dofs, :]
    free_mass = mass[free_dofs, free_dofs]
    projector[:, free_dofs] .= free_basis' * free_mass

    if validate
        gram = projector * basis_matrix
        identity_matrix = Matrix{Float64}(I, num_modes, num_modes)
        gram_error = norm(gram - identity_matrix, Inf)
        if !isfinite(gram_error) || gram_error > BASIS_ORTHONORMALITY_TOLERANCE
            norma_abortf(
                "The mass-weighted ROM basis is not M-orthonormal on the free DOFs: " *
                "||Phi_f' * M_ff * Phi_f - I||_Inf = %.6e (tolerance %.1e, %d modes). " *
                "Check the mesh, material densities, integration rules, DOF ordering, " *
                "fixed-DOF mask, and basis construction.",
                gram_error,
                BASIS_ORTHONORMALITY_TOLERANCE,
                num_modes,
            )
        end
    end
    return projector
end

function prepare_basis_projector!(model::OpInfModel; reuse_fom_mass::Bool=false)
    model.basis_inner_product == :euclidean && return nothing
    free_dofs = model.fom_model.free_dofs
    if !isempty(model.basis_projector) && model.projector_free_dofs == free_dofs
        return nothing
    end

    mass = assemble_consistent_mass_matrix(model.fom_model)
    model.basis_projector = build_mass_basis_projector(model.basis, mass, free_dofs)
    model.projector_free_dofs = copy(free_dofs)

    if reuse_fom_mass
        model.fom_model.mass = mass
        model.fom_model.compute_mass = false
    end
    norma_log(1, :setup, "Prepared M-orthonormal ROM basis projector.")
    return nothing
end

function project_fom_field(model::OpInfModel, field::AbstractArray{<:Real}; free_only::Bool=false)
    num_full_dofs = size(model.basis, 1) * size(model.basis, 2)
    num_field_dofs = length(field)
    compatible = num_field_dofs == num_full_dofs ||
        (model.basis_inner_product == :euclidean && num_field_dofs < num_full_dofs)
    compatible || norma_abort("Basis and full-order field have incompatible dimensions.")
    isempty(model.basis_projector) &&
        norma_abort("The mass-weighted ROM basis projector has not been initialized.")
    values = vec(field)
    if free_only && model.basis_inner_product == :euclidean
        values = copy(values)
        values[.!model.fom_model.free_dofs] .= 0.0
    end
    if num_field_dofs == num_full_dofs
        return model.basis_projector * values
    end
    return view(model.basis_projector, :, 1:num_field_dofs) * values
end

# --- Neural-network OpInf ROM: optional PyTorch backend ----------------------
# Loading the torch stiffness/BC models and running their forward passes is the
# only part of Norma that needs Python. That code lives in the NormaPyTorchExt
# package extension, which Julia loads automatically when PyCall is available in
# the active environment. The stub below is reached only when it is not, and
# gives a clear, actionable error instead of a cryptic failure.
const NN_OPINF_PYTORCH_MESSAGE =
    "Neural-network OpInf ROMs require the optional PyCall + PyTorch backend, " *
    "which is not installed. Add it with `import Pkg; Pkg.add(\"PyCall\")` and " *
    "make sure the Python it uses has PyTorch (torch) available."

# Load a torch model from each path and return them as a vector. The real
# implementation lives in ext/NormaPyTorchExt.jl; this broad `::Any` fallback is
# only used when the extension is not loaded.
load_torch_models(_paths) = norma_abort(NN_OPINF_PYTORCH_MESSAGE)

function require_single_threaded_nn_opinf()
    num_threads = Base.Threads.nthreads()
    if num_threads != 1
        norma_abortf(
            "Neural network OpInf ROM uses PyCall/Torch and currently requires exactly one Julia thread; current thread count is %d. Run with `julia --threads 1 ...`.",
            num_threads,
        )
    end
    return nothing
end

function NeuralNetworkOpInfRom(params::Dict{String,Any})
    require_single_threaded_nn_opinf()
    params["mesh smoothing"] = false
    fom_model = SolidMechanics(params)
    reference = fom_model.reference
    opinf_model_directory = params["model"]["model-directory"]
    basis_file = opinf_model_directory * "/nn-opinf-basis.npz"
    basis = NPZ.npzread(basis_file)
    basis = basis["basis"]
    basis_inner_product = basis_inner_product_from_params(params)
    basis_projector = initial_basis_projector(basis, basis_inner_product)
    ensemble_size = params["model"]["ensemble-size"]
    model = load_torch_models([opinf_model_directory * "/stiffness-" * string(i - 1) * ".pt" for i in 1:ensemble_size])
    num_dofs_per_node, num_nodes_basis, reduced_dim = size(basis)
    num_dofs = reduced_dim

    time = 0.0
    failed = false

    reduced_state = zeros(num_dofs)
    reduced_velocity = zeros(num_dofs)
    reduced_boundary_forcing = zeros(num_dofs)
    free_dofs = trues(num_dofs)
    boundary_conditions = Vector{BoundaryCondition}()
    return NeuralNetworkOpInfRom(
        model,
        basis,
        basis_inner_product,
        basis_projector,
        BitVector(),
        reduced_state,
        reduced_velocity,
        reduced_boundary_forcing,
        free_dofs,
        boundary_conditions,
        time,
        failed,
        fom_model,
        reference,
    )
end

function LinearOpInfRom(params::Parameters)
    params["mesh smoothing"] = false
    fom_model = SolidMechanics(params)
    reference = fom_model.reference
    opinf_model_file = params["model"]["model-file"]
    opinf_model = NPZ.npzread(opinf_model_file)
    basis = opinf_model["basis"]
    basis_inner_product = basis_inner_product_from_params(params)
    basis_projector = initial_basis_projector(basis, basis_inner_product)
    _, _, reduced_dim = size(basis)
    num_dofs = reduced_dim
    time = 0.0
    failed = false

    reduced_state = zeros(num_dofs)
    reduced_velocity = zeros(num_dofs)
    reduced_boundary_forcing = zeros(num_dofs)
    free_dofs = trues(num_dofs)
    boundary_conditions = Vector{BoundaryCondition}()
    return LinearOpInfRom(
        opinf_model,
        basis,
        basis_inner_product,
        basis_projector,
        BitVector(),
        reduced_state,
        reduced_velocity,
        reduced_boundary_forcing,
        free_dofs,
        boundary_conditions,
        time,
        failed,
        fom_model,
        reference,
    )
end

function QuadraticOpInfRom(params::Parameters)
    params["mesh smoothing"] = false
    fom_model = SolidMechanics(params)
    reference = fom_model.reference
    opinf_model_file = params["model"]["model-file"]
    opinf_model = NPZ.npzread(opinf_model_file)
    basis = opinf_model["basis"]
    basis_inner_product = basis_inner_product_from_params(params)
    basis_projector = initial_basis_projector(basis, basis_inner_product)
    _, _, reduced_dim = size(basis)
    num_dofs = reduced_dim
    time = 0.0
    failed = false

    reduced_state = zeros(num_dofs)
    reduced_velocity = zeros(num_dofs)
    reduced_boundary_forcing = zeros(num_dofs)
    free_dofs = trues(num_dofs)
    boundary_conditions = Vector{BoundaryCondition}()
    return QuadraticOpInfRom(
        opinf_model,
        basis,
        basis_inner_product,
        basis_projector,
        BitVector(),
        reduced_state,
        reduced_velocity,
        reduced_boundary_forcing,
        free_dofs,
        boundary_conditions,
        time,
        failed,
        fom_model,
        reference,
    )
end

function CubicOpInfRom(params::Parameters)
    params["mesh smoothing"] = false
    fom_model = SolidMechanics(params)
    reference = fom_model.reference
    opinf_model_file = params["model"]["model-file"]
    opinf_model = NPZ.npzread(opinf_model_file)
    basis = opinf_model["basis"]
    basis_inner_product = basis_inner_product_from_params(params)
    basis_projector = initial_basis_projector(basis, basis_inner_product)
    _, _, reduced_dim = size(basis)
    num_dofs = reduced_dim
    time = 0.0
    failed = false

    reduced_state = zeros(num_dofs)
    reduced_velocity = zeros(num_dofs)
    reduced_boundary_forcing = zeros(num_dofs)
    free_dofs = trues(num_dofs)
    boundary_conditions = Vector{BoundaryCondition}()
    return CubicOpInfRom(
        opinf_model,
        basis,
        basis_inner_product,
        basis_projector,
        BitVector(),
        reduced_state,
        reduced_velocity,
        reduced_boundary_forcing,
        free_dofs,
        boundary_conditions,
        time,
        failed,
        fom_model,
        reference,
    )
end

# Implemented by the optional PyTorch extension.
function update_nnopinf_energy! end
