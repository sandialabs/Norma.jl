# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

# Optional PyTorch backend for the neural-network OpInf ROM. Julia loads this
# extension automatically when PyCall is present in the active environment. It
# is the only part of Norma that depends on Python. All pure-Julia OpInf/ROM
# code (linear/quadratic/cubic OpInf and the RBF kROMs) lives in src/ and works
# without this extension.
module NormaPyTorchExt

using PyCall
using LinearAlgebra
# `import Norma` binds the module name itself so qualified references like
# `Norma.coupled_subsim_of` and `Norma.SolidMechanics` below resolve. The
# `import Norma: ...` list only brings the individual names into scope, not the
# `Norma` module, so both forms are needed.
using Norma: Norma
import Norma:
    load_torch_models,
    apply_bc,
    apply_bc_detail,
    evaluate,
    NeuralNetworkOpInfRom,
    SolidMechanicsOpInfDirichletBC,
    SolidMechanicsOpInfOverlapSchwarzBoundaryCondition,
    RomNewmark,
    RomHessianMinimizer

# Convert a torch tensor to a Julia Vector{Float64}.
function torch_tensor_vector(tensor)
    values = tensor.detach().cpu().tolist()
    if ndims(values) == 1
        return Vector{Float64}(values)
    end
    return Vector{Float64}(values[1, :])
end

# Convert a torch tensor to a Julia Matrix{Float64}.
function torch_tensor_matrix(tensor)
    values = tensor.detach().cpu().tolist()
    if ndims(values) == 2
        return Matrix{Float64}(values)
    end
    return Matrix{Float64}(values[1, :, :])
end

# Real implementation of the stub declared in src/opinf/opinf_model.jl: load a
# torch model from each path and return them as a vector.
function load_torch_models(paths::Vector{String})
    py"""
    import torch, os
    def _norma_load_torch_model(model_file):
        assert os.path.isfile(model_file), model_file + " cannot be found"
        return torch.load(model_file, weights_only=False)
    """
    return Any[py"_norma_load_torch_model"(path) for path in paths]
end

function apply_bc(model::NeuralNetworkOpInfRom, bc::SolidMechanicsOpInfDirichletBC)
    model.fom_model.time = model.time
    apply_bc(model.fom_model, bc.fom_bc)
    bc_vector = zeros(0)
    for node_index in bc.fom_bc.node_set_node_indices
        disp_val = model.fom_model.displacement[bc.fom_bc.offset, node_index]
        push!(bc_vector, disp_val)
    end
    py"""
    import numpy as np
    import torch
    def setup_inputs(x):
        xi = np.zeros((1, x.size))
        xi[0] = x
        return torch.tensor(xi)
    """
    if bc.offset == 1
        offset_name = "x"
    end
    if bc.offset == 2
        offset_name = "y"
    end
    if bc.offset == 3
        offset_name = "z"
    end
    reduced_bc_vector = bc.basis[1, :, :]' * bc_vector
    model_inputs = py"setup_inputs"(reduced_bc_vector)
    name = "u-" * bc.name * "-" * offset_name
    jdict = PyDict(Dict(name => model_inputs))
    ensemble_size = size(bc.nn_model)[1]
    local_reduced_forcing = zeros(length(model.reduced_boundary_forcing))
    for i in 1:ensemble_size
        local_reduced_forcing .+= torch_tensor_vector(bc.nn_model[i].forward(jdict))
    end
    model.reduced_boundary_forcing .+= local_reduced_forcing ./ ensemble_size
    return nothing
end

function apply_bc_detail(model::NeuralNetworkOpInfRom, bc::SolidMechanicsOpInfOverlapSchwarzBoundaryCondition)
    if typeof(Norma.coupled_subsim_of(bc).model) == Norma.SolidMechanics
        ## Apply BC to the FOM vector
        apply_bc_detail(model.fom_model, bc.fom_bc)
        # populate our own BC vector
        unique_node_indices = unique(bc.fom_bc.side_set_node_indices)
        bc_vector = zeros(3, length(unique_node_indices))
        for i in 1:length(unique_node_indices)
            node_index = unique_node_indices[i]
            bc_vector[:, i] = model.fom_model.displacement[:, node_index]
        end
        py"""
        import numpy as np
        import torch
        def setup_inputs(x):
            xi = np.zeros((1, x.size))
            xi[0] = x
            inputs = torch.tensor(xi)
            return inputs
        """
        reduced_bc_vector = zeros(size(bc.basis)[3])
        for i in 1:3
            reduced_bc_vector[:] += bc.basis[i, :, :]' * bc_vector[i, :]
        end
        model_inputs = py"setup_inputs"(reduced_bc_vector)
        name = "u-" * bc.name
        jdict = PyDict(Dict(name => model_inputs))
        ensemble_size = size(bc.nn_model)[1]
        local_reduced_forcing = zeros(size(model.reduced_boundary_forcing)[1])
        for i in 1:ensemble_size
            reduced_forcing = bc.nn_model[i].forward(jdict)
            reduced_forcing = torch_tensor_vector(reduced_forcing)
            local_reduced_forcing[:] += reduced_forcing
        end
        local_reduced_forcing[:] = local_reduced_forcing[:] ./ ensemble_size
        model.reduced_boundary_forcing[:] += local_reduced_forcing
    else
        throw("ROM-ROM coupling not supported yet")
    end
end

function neural_force_jacobian(model::NeuralNetworkOpInfRom, q)
    num_dof = length(q)
    py"""
    import numpy as np
    import torch
    def setup_inputs(x):
        xi = np.zeros((1, x.size))
        xi[0] = x
        inputs = {'x': torch.tensor(xi)}
        return inputs
    """
    ensemble_size = size(model.nn_model)[1]
    stiffness = zeros(num_dof, num_dof)
    f = zeros(num_dof)
    model_inputs = py"setup_inputs"(q)
    for i in 1:ensemble_size
        ft, Kt = model.nn_model[i].forward(model_inputs; return_jacobian=true)
        f += torch_tensor_vector(ft)
        stiffness += torch_tensor_matrix(Kt)
    end
    stiffness = stiffness ./ ensemble_size
    f = f ./ ensemble_size
    return f, stiffness
end

# The saved stiffness files contain individual operators, not composite models.
# A physical scalar potential exists for the SPSD operator when input/output
# scale products are constant. Reject other architectures in exact DN mode.
function learned_strain_energy(model::NeuralNetworkOpInfRom, q)
    py"""
    import torch
    from nnopinf.operators import PsdLagrangianOperator
    def _norma_learned_energy(op, q):
        if not isinstance(op, PsdLagrangianOperator):
            return float('nan')
        x = torch.as_tensor(q, dtype=next(op.parameters()).dtype).reshape(1, -1)
        with torch.no_grad():
            products = op.input_scalings_ * op.output_scalings_
            if not torch.isfinite(products).all() or not torch.all(products > 0):
                return float('nan')
            if not torch.allclose(products, products[0].expand_as(products), rtol=1.e-12, atol=0.0):
                return float('nan')
            inputs = {op.acts_on_name_: x}
            return float((-products[0] * op._net(op._scale_inputs(inputs))).item())
    """
    return sum(Float64(py"_norma_learned_energy"(op, q)) for op in model.nn_model) / length(model.nn_model)
end

function Norma.update_nnopinf_energy!(integrator::RomNewmark, model::NeuralNetworkOpInfRom)
    integrator.stored_energy = learned_strain_energy(model, integrator.displacement)
    integrator.kinetic_energy = 0.5 * dot(integrator.velocity, integrator.velocity)
    if Norma.has_exact_nnopinf_neumann(model) && !isfinite(integrator.stored_energy)
        Norma.norma_abort("Exact NN OpInf DN requires SPSD operators with a finite physical scalar potential.")
    end
    return nothing
end

# For the constrained Neumann ROM, initial acceleration must solve the learned
# equations, not project a different full-order restoring force.
function Norma.initialize(integrator::RomNewmark, solver::RomHessianMinimizer,
                          model::NeuralNetworkOpInfRom; include_schwarz_rows::Bool=false)
    if !Norma.has_exact_nnopinf_neumann(model)
        return invoke(Norma.initialize, Tuple{RomNewmark,RomHessianMinimizer,Norma.OpInfModel},
                      integrator, solver, model; include_schwarz_rows=include_schwarz_rows)
    end
    integrator.displacement .= model.reduced_state
    integrator.velocity .= model.reduced_velocity
    solver.solution .= model.reduced_state
    f, _ = neural_force_jacobian(model, integrator.displacement)
    integrator.acceleration .= f + model.reduced_boundary_forcing
    Norma.reconstruct_fom_fields!(integrator, solver, model)
    Norma.update_nnopinf_energy!(integrator, model)
    return nothing
end

function evaluate(integrator::RomNewmark, solver::RomHessianMinimizer, model::NeuralNetworkOpInfRom)
    beta = integrator.β
    dt = integrator.time_step
    num_dof = length(model.free_dofs)
    I = Matrix{Float64}(LinearAlgebra.I, num_dof, num_dof)
    f, stiffness = neural_force_jacobian(model, solver.solution)
    LHS = I / (dt * dt * beta) - stiffness
    residual = model.reduced_boundary_forcing + f - (solver.solution - integrator.disp_pre) / (dt * dt * beta)
    solver.hessian[:, :] = LHS
    solver.gradient[:] = -residual
    if any(!isfinite, solver.gradient)
        model.failed = true
        Norma.norma_log(0, :error, "Non-finite values detected in ROM residual. This may indicate solution divergence.")
        return nothing
    end
    return nothing
end

end # module NormaPyTorchExt
