# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

abstract type RomModel <: Model end
abstract type OpInfModel <: RomModel end

const BASIS_ORTHONORMALITY_TOLERANCE = 1.0e-8

mutable struct NeuralNetworkOpInfRom <: OpInfModel
    nn_model::Any
    basis::Array{Float64}
    basis_inner_product::Symbol
    basis_projector::Matrix{Float64}
    projector_free_dofs::BitVector
    reduced_state::Vector{Float64}
    reduced_velocity::Vector{Float64}
    reduced_boundary_forcing::Vector{Float64}
    free_dofs::BitVector
    boundary_conditions::Vector{BoundaryCondition}
    time::Float64
    failed::Bool
    fom_model::SolidMechanics
    reference::Matrix{Float64}
end

mutable struct CubicOpInfRom <: OpInfModel
    opinf_rom::Dict{Any,Any}
    basis::Array{Float64}
    basis_inner_product::Symbol
    basis_projector::Matrix{Float64}
    projector_free_dofs::BitVector
    reduced_state::Vector{Float64}
    reduced_velocity::Vector{Float64}
    reduced_boundary_forcing::Vector{Float64}
    free_dofs::BitVector
    boundary_conditions::Vector{BoundaryCondition}
    time::Float64
    failed::Bool
    fom_model::SolidMechanics
    reference::Matrix{Float64}
end

mutable struct QuadraticOpInfRom <: OpInfModel
    opinf_rom::Dict{Any,Any}
    basis::Array{Float64}
    basis_inner_product::Symbol
    basis_projector::Matrix{Float64}
    projector_free_dofs::BitVector
    reduced_state::Vector{Float64}
    reduced_velocity::Vector{Float64}
    reduced_boundary_forcing::Vector{Float64}
    free_dofs::BitVector
    boundary_conditions::Vector{BoundaryCondition}
    time::Float64
    failed::Bool
    fom_model::SolidMechanics
    reference::Matrix{Float64}
end

mutable struct LinearOpInfRom <: OpInfModel
    opinf_rom::Dict{Any,Any}
    basis::Array{Float64}
    basis_inner_product::Symbol
    basis_projector::Matrix{Float64}
    projector_free_dofs::BitVector
    reduced_state::Vector{Float64}
    reduced_velocity::Vector{Float64}
    reduced_boundary_forcing::Vector{Float64}
    free_dofs::BitVector
    boundary_conditions::Vector{BoundaryCondition}
    time::Float64
    failed::Bool
    fom_model::SolidMechanics
    reference::Matrix{Float64}
end
