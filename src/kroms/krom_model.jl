# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

using NPZ

function RBFKernelROM(params::Parameters)
    params["mesh smoothing"] = false
    fom_model = SolidMechanics(params)
    reference = fom_model.reference
    rom_model_file = params["model"]["model-file"]
    opinf_rom = NPZ.npzread(rom_model_file)

    interpolant = RBFKernelInterpolant(
        get_rbf_kernel(params["model"]["rbf-type"], opinf_rom["rbf-shape-parameter"]),
        Matrix{Float64}(opinf_rom["rbf-coefficients"]),
        Matrix{Float64}(opinf_rom["input-data"]),
    )

    basis = opinf_rom["basis"]
    basis_inner_product = basis_inner_product_from_params(params)
    basis_projector = initial_basis_projector(basis, basis_inner_product)
    _, _, reduced_dim = size(basis)
    num_dofs = reduced_dim
    time = 0.0
    failed = false
    forcing = zeros(num_dofs)
    null_vec = zeros(num_dofs)

    reduced_state = zeros(num_dofs)
    reduced_velocity = zeros(num_dofs)
    reduced_boundary_forcing = zeros(num_dofs)
    free_dofs = trues(num_dofs)
    boundary_conditions = Vector{BoundaryCondition}()
    return RBFKernelROM(
        interpolant,
        opinf_rom,
        forcing,
        basis,
        basis_inner_product,
        basis_projector,
        BitVector(),
        reduced_state,
        reduced_velocity,
        reduced_boundary_forcing,
        null_vec,
        free_dofs,
        boundary_conditions,
        time,
        failed,
        fom_model,
        reference,
        false,
    )
end

function get_rbf_kernel(rbf_type::String, shape::Float64)
    if rbf_type == "gaussian"
        return GaussianRBFKernel(shape)
    elseif rbf_type == "inverse-quadratic"
        return InverseQuadraticRBFKernel(shape)
    elseif rbf_type == "inverse-multiquadric"
        return InverseMultiquadricRBFKernel(shape)
    elseif rbf_type == "thin-plate-spline"
        return ThinPlateSplineRBFKernel(shape)
    elseif rbf_type == "basic-matern"
        return BasicMaternKernel(shape)
    elseif rbf_type == "linear-matern"
        return LinearMaternKernel(shape)
    elseif rbf_type == "quadratic-matern"
        return QuadraticMaternKernel(shape)
    end
end
