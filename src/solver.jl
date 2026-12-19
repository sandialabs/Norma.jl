# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

include("opinf/opinf_solver.jl")
include("kroms/krom_solver.jl")
using IterativeSolvers
using LinearAlgebra
using Metis
using Printf

# What a solve that exhausts `maximum iterations` without meeting either
# tolerance does: `fail` marks the step failed, so that adaptive time stepping
# retries it with a smaller step or the run aborts, and `warn` reports it and
# carries the unconverged solution forward. Newton defaults to `fail`; the
# matrix-free minimizers default to `warn`, since their iteration count is a
# budget rather than a convergence expectation.
function unconverged_solve_action(solver_params::Parameters, default::String)
    action = String(get(solver_params, "unconverged solve action", default))
    if action != "fail" && action != "warn"
        norma_abortf("Unknown `unconverged solve action: %s`. Valid values are `fail` and `warn`.", action)
    end
    return action
end

function HessianMinimizer(params::Parameters, model::Model)
    solver_params = params["solver"]
    num_dof = length(model.free_dofs)
    minimum_iterations = solver_params["minimum iterations"]
    maximum_iterations = solver_params["maximum iterations"]
    absolute_tolerance = solver_params["absolute tolerance"]
    relative_tolerance = solver_params["relative tolerance"]
    # See documentation for IterativeSolvers.cg and others for this
    default_abs_tol = 0.0
    default_rel_tol = sqrt(eps(Float64))
    linear_solver_absolute_tolerance = get(solver_params, "linear solver absolute tolerance", default_abs_tol)
    linear_solver_relative_tolerance = get(solver_params, "linear solver relative tolerance", default_rel_tol)
    linear_solver = String(get(solver_params, "linear solver", "cg"))
    if linear_solver != "cg" && linear_solver != "direct"
        norma_abortf("Unknown linear solver \"%s\": use \"cg\" or \"direct\".", linear_solver)
    end
    preconditioner_name = String(get(solver_params, "preconditioner", "none"))
    if preconditioner_name ∉ ("none", "jacobi", "cholesky")
        norma_abortf("Unknown preconditioner \"%s\": use \"none\", \"jacobi\", or \"cholesky\".", preconditioner_name)
    end
    preconditioner = Symbol(preconditioner_name)
    preconditioner_refresh = Int64(get(solver_params, "preconditioner refresh iterations", 10))
    preconditioner_refresh > 0 || norma_abort("`preconditioner refresh iterations` must be positive.")
    direct_cache = DirectSolverCache(nothing, Int64[], Int64[])
    unconverged_action = unconverged_solve_action(solver_params, "fail")
    absolute_error = 0.0
    relative_error = 0.0
    value = 0.0
    gradient = zeros(num_dof)
    hessian = spzeros(num_dof, num_dof)
    solution = zeros(num_dof)
    initial_norm = 0.0
    converged = false
    failed = false
    step = create_step(solver_params)
    use_line_search = get(solver_params, "use line search", false)
    ls_backtrack_factor = get(solver_params, "line search backtrack factor", 0.5)
    ls_decrease_factor = get(solver_params, "line search decrease factor", 1.0e-04)
    ls_max_iters = get(solver_params, "line search maximum iterations", 16)
    line_search = BackTrackLineSearch(ls_backtrack_factor, ls_decrease_factor, ls_max_iters)
    return HessianMinimizer(
        minimum_iterations,
        maximum_iterations,
        absolute_tolerance,
        relative_tolerance,
        absolute_error,
        relative_error,
        linear_solver,
        linear_solver_absolute_tolerance,
        linear_solver_relative_tolerance,
        direct_cache,
        nothing,
        preconditioner,
        preconditioner_refresh,
        ConjugateGradientWorkspace(),
        unconverged_action,
        value,
        gradient,
        hessian,
        solution,
        initial_norm,
        converged,
        failed,
        step,
        line_search,
        use_line_search,
    )
end

function ExplicitSolver(params::Parameters, model::Model)
    solver_params = params["solver"]
    num_dof = length(model.free_dofs)
    value = 0.0
    gradient = zeros(num_dof)
    lumped_hessian = zeros(num_dof)
    solution = zeros(num_dof)
    initial_norm = 0.0
    converged = false
    failed = false
    step = create_step(solver_params)
    step_vector = Float64[]
    return ExplicitSolver(value, gradient, lumped_hessian, solution, step_vector, initial_norm, converged, failed, step)
end

function SteepestDescent(params::Parameters, model::Model)
    solver_params = params["solver"]
    num_dof = length(model.free_dofs)
    minimum_iterations = solver_params["minimum iterations"]
    maximum_iterations = solver_params["maximum iterations"]
    absolute_tolerance = solver_params["absolute tolerance"]
    relative_tolerance = solver_params["relative tolerance"]
    absolute_error = 0.0
    relative_error = 0.0
    value = 0.0
    gradient = zeros(num_dof)
    solution = zeros(num_dof)
    initial_norm = 0.0
    converged = false
    failed = false
    step = create_step(solver_params)
    ls_backtrack_factor = 0.5
    ls_decrease_factor = 1.0e-04
    ls_max_iters = 16
    ls_backtrack_factor = get(solver_params, "line search backtrack factor", 0.5)
    ls_decrease_factor = get(solver_params, "line search decrease factor", 1.0e-04)
    ls_max_iters = get(solver_params, "line search maximum iterations", 16)
    line_search = BackTrackLineSearch(ls_backtrack_factor, ls_decrease_factor, ls_max_iters)
    # Energy stagnation exit for mesh smoothing (issue #220): stop when a full
    # window of consecutive iterations has each gained less than the tolerance
    # in energy, relative to the current energy.  Opt-in; a window of 0 (the
    # default when the key is absent) disables it.
    energy_stagnation_window = get(solver_params, "energy stagnation window", 0)
    energy_stagnation_tolerance = get(solver_params, "energy stagnation tolerance", 1.0e-06)
    unconverged_action = unconverged_solve_action(solver_params, "warn")
    if haskey(solver_params, "energy stagnation tolerance") == true &&
        haskey(solver_params, "energy stagnation window") == false
        norma_abort("energy stagnation tolerance is set but has no effect without energy stagnation window.")
    end
    if energy_stagnation_window < 0
        norma_abort("energy stagnation window must be positive, got $energy_stagnation_window.")
    end
    if energy_stagnation_tolerance ≤ 0.0
        norma_abortf("energy stagnation tolerance must be positive, got %.2e.", energy_stagnation_tolerance)
    end
    is_mesh_smoothing = model isa SolidMechanics && model.mesh_smoothing == true
    if energy_stagnation_window > 0 && is_mesh_smoothing == false
        norma_abort(
            "The energy stagnation criterion applies to mesh smoothing solves only. " *
            "Remove energy stagnation window or set the model type to mesh smoothing.",
        )
    end
    return SteepestDescent(
        minimum_iterations,
        maximum_iterations,
        absolute_tolerance,
        relative_tolerance,
        absolute_error,
        relative_error,
        value,
        gradient,
        solution,
        initial_norm,
        converged,
        failed,
        step,
        line_search,
        energy_stagnation_window,
        energy_stagnation_tolerance,
        Float64[],
        0,
        false,
        unconverged_action,
    )
end

function create_solver(params::Parameters, model::SolidMechanics)
    solver_params = params["solver"]
    solver_name = solver_params["type"]
    has_stagnation_keys =
        haskey(solver_params, "energy stagnation window") || haskey(solver_params, "energy stagnation tolerance")
    if has_stagnation_keys == true && solver_name != "steepest descent"
        norma_abort("The energy stagnation criterion requires the steepest descent solver, got $solver_name.")
    end
    if solver_name == "Hessian minimizer"
        return HessianMinimizer(params, model)
    elseif solver_name == "explicit solver"
        return ExplicitSolver(params, model)
    elseif solver_name == "steepest descent"
        return SteepestDescent(params, model)
    else
        norma_abort("Unknown type of solver : $solver_name")
    end
end

function NewtonStep(params::Parameters)
    if haskey(params, "step length") == true
        step_length = params["step length"]
    else
        step_length = 1.0
    end
    return NewtonStep(step_length)
end

function ExplicitStep(params::Parameters)
    if haskey(params, "step length") == true
        step_length = params["step length"]
    else
        step_length = 1.0
    end
    return ExplicitStep(step_length)
end

function SteepestDescentStep(params::Parameters)
    if haskey(params, "step length") == true
        step_length = params["step length"]
    else
        step_length = 1.0
    end
    return SteepestDescentStep(step_length)
end

function LBFGSStep(params::Parameters)
    step_length = get(params, "step length", 1.0)
    memory = get(params, "memory", 10)
    return LBFGSStep(step_length, memory, Vector{Float64}[], Vector{Float64}[], Float64[], Float64[], Float64[], false)
end

function create_step(solver_params::Parameters)
    step_name = solver_params["step"]
    if step_name == "full Newton"
        return NewtonStep(solver_params)
    elseif step_name == "explicit"
        return ExplicitStep(solver_params)
    elseif step_name == "steepest descent"
        return SteepestDescentStep(solver_params)
    elseif step_name == "lbfgs"
        return LBFGSStep(solver_params)
    else
        norma_abort("Unknown type of solver step: $step_name")
    end
end

# Clear any per-solve state held by a step.  Most steps are stateless; L-BFGS
# carries a (s, y) history that must be discarded at the start of each
# nonlinear solve so curvature is not mixed across pseudo-time steps.
reset_step!(::Step) = nothing
function reset_step!(step::LBFGSStep)
    empty!(step.s_history)
    empty!(step.y_history)
    empty!(step.rho_history)
    step.initialized = false
    return nothing
end

function evaluate(integrator::QuasiStatic, solver::HessianMinimizer, model::SolidMechanics)
    assert_no_exact_surface_bcs(model, "Newton (HessianMinimizer)")
    # Periodic cell: the dependent nodes follow the independent ones before the
    # assembly, and the residual and tangent are condensed onto the
    # independent degrees of freedom after it. No-ops without a Periodic BC.
    update_periodic_dependents!(model)
    evaluate(model, integrator, solver)
    if model.failed == true
        return nothing
    end
    apply_robin_bcs_internal_force!(model)
    apply_surface_penalty_internal_force!(model)
    integrator.stored_energy = model.strain_energy
    solver.value = model.strain_energy
    external_force = model.body_force + model.boundary_force
    K_robin = build_robin_stiffness(model)
    K_rs = build_robin_schwarz_stiffness(model)
    K_surface = build_surface_penalty_stiffness(model)
    K_total = model.stiffness
    K_total = nnz(K_robin) > 0 ? K_total + K_robin : K_total
    K_total = nnz(K_rs) > 0 ? K_total + K_rs : K_total
    K_total = nnz(K_surface) > 0 ? K_total + K_surface : K_total
    rs_internal_force = build_robin_schwarz_force(model)
    solver.gradient = model.internal_force + rs_internal_force - external_force
    solver.hessian = K_total
    condense_periodic_bcs!(model, solver)
    return nothing
end

function evaluate(integrator::QuasiStatic, solver::MatrixFree, model::SolidMechanics)
    # Exact roller, step 1: bring every exact-constrained node back onto its
    # surface before assembling, so the physics is evaluated on the manifold.
    # A no-op when no exact-mode surface BCs are present.
    return_to_surface!(model)
    evaluate(model, integrator, solver)
    if model.failed == true
        return nothing
    end
    apply_robin_bcs_internal_force!(model)
    apply_surface_penalty_internal_force!(model)
    integrator.stored_energy = model.strain_energy
    solver.value = model.strain_energy
    external_force = model.body_force + model.boundary_force
    rs_internal_force = build_robin_schwarz_force(model)
    solver.gradient = model.internal_force + rs_internal_force - external_force
    # Exact roller, step 2: project the residual onto the tangent subspace so the
    # descent direction slides along the surface (the normal force is the roller
    # reaction).  A no-op when no exact-mode surface BCs are present.
    project_surface_gradient!(model, solver.gradient)
    return nothing
end

function evaluate(integrator::Newmark, solver::HessianMinimizer, model::SolidMechanics)
    # HHT-α: assemble the internal force and stiffness at the blended state
    # (1-ᾱ) u_{n+1} + ᾱ u_n (for linear kinematics this is the classical HHT
    # blend (1-ᾱ) f_int(u_{n+1}) + ᾱ f_int(u_n)); the inertial term stays at
    # n+1 and external/interface forces are not blended. The displacement
    # vector aliases the model field, so blend in place and restore.
    ᾱ = integrator.hht_alpha
    if ᾱ > 0.0
        u_full = copy(integrator.displacement)
        integrator.displacement .= (1.0 - ᾱ) .* u_full .+ ᾱ .* integrator.hht_disp_prev
        evaluate(model, integrator, solver)
        integrator.displacement .= u_full
    else
        evaluate(model, integrator, solver)
    end
    if model.failed == true
        return nothing
    end
    apply_robin_bcs_internal_force!(model)
    integrator.stored_energy = model.strain_energy
    β = integrator.β
    Δt = integrator.time_step
    # The consistent mass is symmetric, so its products go through the
    # threaded row operator; the column product of the sparse library ran on
    # one thread (1.1 ms each on 47 000 degrees of freedom).
    mass_operator = SymmetricRowOperator(model.mass)
    inertial_force = mass_operator * integrator.acceleration
    kinetic_energy = 0.5 * dot(integrator.velocity, mass_operator * integrator.velocity)
    integrator.kinetic_energy = kinetic_energy
    internal_force = model.internal_force
    external_force = model.body_force + model.boundary_force
    K_robin = build_robin_stiffness(model)
    K_rs = build_robin_schwarz_stiffness(model)
    stiffness = ᾱ > 0.0 ? (1.0 - ᾱ) * model.stiffness : model.stiffness
    stiffness = nnz(K_robin) > 0 ? stiffness + K_robin : stiffness
    stiffness = nnz(K_rs) > 0 ? stiffness + K_rs : stiffness
    rs_internal_force = build_robin_schwarz_force(model)
    solver.hessian = newmark_hessian!(solver.hessian, stiffness, model.mass, β, Δt)
    length(solver.gradient) == length(internal_force) || (solver.gradient = zeros(length(internal_force)))
    @. solver.gradient = (internal_force + rs_internal_force) - external_force + inertial_force
    solver.value = model.strain_energy - external_force ⋅ integrator.displacement + kinetic_energy
    return nothing
end

function evaluate(integrator::CentralDifference, solver::ExplicitSolver, model::SolidMechanics)
    evaluate(model, integrator, solver)
    if model.failed == true
        return nothing
    end
    apply_robin_bcs_internal_force!(model)
    integrator.stored_energy = model.strain_energy
    # The Robin-Robin Schwarz self term is a full vector built per evaluation;
    # without such a condition it is zero and is not built.
    has_robin_schwarz = any(
        bc -> bc isa SolidMechanicsRobinNonOverlapSchwarzBoundaryCondition, model.boundary_conditions
    )
    rs_internal_force = has_robin_schwarz ? build_robin_schwarz_force(model) : Float64[]
    lumped_mass = model.lumped_mass
    internal_force = model.internal_force
    body_force = model.body_force
    boundary_force = model.boundary_force
    a = integrator.acceleration
    length(solver.gradient) == length(internal_force) || (solver.gradient = zeros(length(internal_force)))
    gradient = solver.gradient
    # The gradient f_int - f_ext + M a in one pass, without the vector
    # temporaries of the broadcast form.
    @inbounds for i in eachindex(gradient)
        rs = has_robin_schwarz ? rs_internal_force[i] : 0.0
        gradient[i] = internal_force[i] + rs - (body_force[i] + boundary_force[i]) + lumped_mass[i] * a[i]
    end
    update_explicit_energies!(integrator, solver, model)
    solver.lumped_hessian = lumped_mass
    return nothing
end

# The kinetic energy of the lumped mass and the value of the explicit solver,
# the strain energy minus the work of the external force plus the kinetic
# energy, at the current velocity and displacement.
function update_explicit_energies!(integrator::CentralDifference, solver::ExplicitSolver, model::SolidMechanics)
    lumped_mass = model.lumped_mass
    body_force = model.body_force
    boundary_force = model.boundary_force
    u = integrator.displacement
    v = integrator.velocity
    kinetic_energy = 0.0
    external_work = 0.0
    @inbounds for i in eachindex(v)
        kinetic_energy += 0.5 * lumped_mass[i] * v[i] * v[i]
        external_work += (body_force[i] + boundary_force[i]) * u[i]
    end
    integrator.kinetic_energy = kinetic_energy
    solver.value = model.strain_energy - external_work + kinetic_energy
    return nothing
end

function backtrack_line_search(
    integrator::TimeIntegrator, solver::Solver, model::SolidMechanics, direction::Vector{Float64}
)
    backtrack_factor = solver.line_search.backtrack_factor
    decrease_factor = solver.line_search.decrease_factor
    max_iters = solver.line_search.max_iters
    free = model.free_dofs
    resid = solver.gradient[free]
    merit_init = 0.5 * dot(resid, resid)
    step_length = solver.step.step_length
    step = step_length * direction
    initial_solution = 1.0 * solver.solution
    compute_stiffness = model.compute_stiffness
    compute_mass = model.compute_mass
    compute_lumped_mass = model.compute_lumped_mass
    model.compute_stiffness = false
    model.compute_mass = false
    model.compute_lumped_mass = false
    for iter in 1:max_iters
        norma_logf(8, :linesearch, "Line Search [%d] |ΔX| = %.2e", iter, step_length)
        step = step_length * direction
        solver.solution[free] = initial_solution[free] + step
        evaluate(integrator, solver, model)
        if model.failed == true
            step_length *= backtrack_factor
            continue
        end
        resid = solver.gradient[free]
        merit = 0.5 * dot(resid, resid)
        if merit ≤ merit_init + decrease_factor * step_length * dot(resid, direction)
            break
        end
        step_length *= backtrack_factor
    end
    solver.solution .= initial_solution
    model.compute_stiffness = compute_stiffness
    model.compute_mass = compute_mass
    model.compute_lumped_mass = compute_lumped_mass
    return step
end

# Matrix-vector product through the rows of a symmetric sparse matrix: the
# column structure of the CSC storage is also its row structure, so each row
# is one dot product over contiguous storage, computed by one thread. The
# result is independent of the thread count, and the row product is faster
# than the column scatter of the CSC product even on one thread (0.66 s to
# 0.46 s for a CG solve with 68k unknowns; 0.41 s on four threads).
struct SymmetricRowOperator
    n::Int64
    rowptr::Vector{Int64}
    colval::Vector{Int64}
    nzval::Vector{Float64}
end

function SymmetricRowOperator(A::SparseMatrixCSC{Float64,Int64})
    return SymmetricRowOperator(size(A, 1), A.colptr, A.rowval, A.nzval)
end

Base.size(A::SymmetricRowOperator) = (A.n, A.n)
Base.size(A::SymmetricRowOperator, ::Integer) = A.n
Base.eltype(::SymmetricRowOperator) = Float64

# Starting a threaded loop costs about 1 µs on Linux but over 20 µs on macOS,
# and the small Schwarz cases make hundreds of thousands of products, so the
# threaded loop is used only when there is more than one thread and enough
# rows to amortize it. The threshold was 20 000 rows until October 24, 2026,
# which left the solves of a subdomain of 14 739 unknowns on one thread
# (10.1 ms per solve on 12 threads, 2.2 ms with the rows chunked over the
# threads); a product on 4000 rows of a hexahedral mesh takes about 0.3 ms on
# one thread.
const ROW_PRODUCT_THREAD_THRESHOLD = 4000

@inline function row_product!(
    y::AbstractVector{Float64},
    rowptr::Vector{Int64},
    colval::Vector{Int64},
    nzval::Vector{Float64},
    x::AbstractVector{Float64},
    rows::UnitRange{Int64},
)
    @inbounds for row in rows
        acc = 0.0
        for k in rowptr[row]:(rowptr[row + 1] - 1)
            acc += nzval[k] * x[colval[k]]
        end
        y[row] = acc
    end
    return nothing
end

function LinearAlgebra.mul!(y::AbstractVector{Float64}, A::SymmetricRowOperator, x::AbstractVector{Float64})
    rowptr, colval, nzval = A.rowptr, A.colval, A.nzval
    if Threads.nthreads() == 1 || A.n < ROW_PRODUCT_THREAD_THRESHOLD
        row_product!(y, rowptr, colval, nzval, x, 1:A.n)
        return y
    end
    chunk_results(Nothing, () -> nothing, A.n; chunk=vector_chunk(A.n)) do rows, _
        row_product!(y, rowptr, colval, nzval, x, rows)
        return nothing
    end
    return y
end

Base.:*(A::SymmetricRowOperator, x::AbstractVector{Float64}) = mul!(Vector{Float64}(undef, A.n), A, x)

# The row product is only valid for a symmetric matrix. The assembled
# tangents are symmetric to rounding, but the solve also serves reduced-order
# operators that are not, so symmetry is probed with one fixed vector.
function symmetric_to_tolerance(A::SparseMatrixCSC{Float64,Int64}, tolerance::Float64=1.0e-10)
    n = size(A, 1)
    size(A, 2) == n || return false
    v = [sin(Float64(i)) for i in 1:n]
    Av = A * v
    Atv = A' * v
    return norm(Av - Atv) ≤ tolerance * max(norm(Av), eps())
end

function solve_linear(A::SparseMatrixCSC{Float64}, b::Vector{Float64}, atol::Float64, rtol::Float64)
    symmetric = A isa SparseMatrixCSC{Float64,Int64} && symmetric_to_tolerance(A)
    return solve_linear_cg(A, b, atol, rtol, symmetric)
end

function solve_linear_cg(A::SparseMatrixCSC{Float64}, b::Vector{Float64}, atol::Float64, rtol::Float64, symmetric::Bool)
    if symmetric && A isa SparseMatrixCSC{Float64,Int64}
        return cg(SymmetricRowOperator(A), b; abstol=atol, reltol=rtol)
    end
    return cg(A, b; abstol=atol, reltol=rtol)
end

# Whether the assembled tangent of a material is symmetric: true for the
# elastic models and the associative J2 model, false for the algorithmic
# tangent of crystal plasticity, and unknown (nothing) for the others, whose
# matrices are probed. The tangent of a model is symmetric when every material
# is, not symmetric when any is not, and probed otherwise. The probe cost two
# sparse products per solve (2.5 ms on 45 000 free degrees of freedom).
symmetric_tangent(::Material) = nothing
symmetric_tangent(::Elastic) = true
symmetric_tangent(::J2Plasticity) = true
symmetric_tangent(::CrystalPlasticity) = false

function symmetric_tangent(model::SolidMechanics)
    # The moments of a beam are conjugate to a rotation of the current frame
    # and the unknown is the rotation vector of the step.
    has_rotations(model) && return false
    flags = map(symmetric_tangent, model.materials)
    any(flag -> flag === false, flags) && return false
    # The derivative of a follower pressure is symmetric or not depending on
    # the edge of its surface, so the matrix is probed.
    has_follower_pressure(model) && return nothing
    all(flag -> flag === true, flags) && return true
    return nothing
end

# The reduced matrix A[free, free] through the cached structure (ReducedSystem),
# built anew when the full structure arrays or the mask change. The values are
# gathered into a buffer that the returned matrix shares, consumed by the solve
# that follows before the next call.
function reduced_matrix!(solver::HessianMinimizer, A::SparseMatrixCSC{Float64,Int64}, free::BitVector)
    r = solver.reduced
    if r === nothing || r.full_colptr !== A.colptr || r.full_rowval !== A.rowval || r.free != free
        r = solver.reduced = ReducedSystem(A, free)
    end
    nzval = r.nzval
    source = r.nz_source
    full = A.nzval
    @threads :static for k in eachindex(nzval)
        @inbounds nzval[k] = full[source[k]]
    end
    n = length(r.free_index)
    return SparseMatrixCSC(n, n, r.colptr, r.rowval, nzval)
end

# The entries of v on the free degrees of freedom, in the buffer of the reduced
# system.
function reduced_vector!(r::ReducedSystem, v::AbstractVector{Float64})
    rhs = r.rhs
    @inbounds for (k, i) in enumerate(r.free_index)
        rhs[k] = v[i]
    end
    return rhs
end

function ReducedSystem(A::SparseMatrixCSC{Float64,Int64}, free::BitVector)
    n = size(A, 1)
    length(free) == n || norma_abort("The mask of free degrees of freedom does not match the matrix.")
    free_index = findall(free)
    num_free = length(free_index)
    new_index = zeros(Int64, n)
    new_index[free_index] .= 1:num_free
    full_colptr = A.colptr
    full_rowval = A.rowval
    colptr = Vector{Int64}(undef, num_free + 1)
    colptr[1] = 1
    num_nonzeros = 0
    @inbounds for (jf, j) in enumerate(free_index)
        for p in full_colptr[j]:(full_colptr[j + 1] - 1)
            free[full_rowval[p]] && (num_nonzeros += 1)
        end
        colptr[jf + 1] = num_nonzeros + 1
    end
    rowval = Vector{Int64}(undef, num_nonzeros)
    nz_source = Vector{Int64}(undef, num_nonzeros)
    diagonal = zeros(Int64, num_free)
    k = 0
    @inbounds for (jf, j) in enumerate(free_index), p in full_colptr[j]:(full_colptr[j + 1] - 1)
        i = full_rowval[p]
        free[i] || continue
        k += 1
        rowval[k] = new_index[i]
        nz_source[k] = p
        rowval[k] == jf && (diagonal[jf] = k)
    end
    all(>(0), diagonal) || norma_abort("The reduced matrix has a column without a diagonal entry.")
    return ReducedSystem(
        full_colptr,
        full_rowval,
        copy(free),
        free_index,
        colptr,
        rowval,
        nz_source,
        zeros(num_nonzeros),
        zeros(num_free),
        diagonal,
    )
end

# Solves by an LU factor of UMFPACK and frees the factor at once. The memory
# of the factor is freed by the finalizers of its numeric and symbolic parts,
# which run only after a garbage collection finds the dropped factor; until
# then it stays allocated beside the factors of the solves that follow. On a
# crystal-plasticity polycrystal of 388 661 unknowns, a run of 361 Newton
# iterations peaked at 87 GiB against 31 GiB at its first iteration (issue
# #251). Freeing the factor leaves the solution unchanged to the bit.
function solve_and_free!(factor::SparseArrays.UMFPACK.UmfpackLU, b::Vector{Float64})
    try
        return factor \ b
    finally
        finalize(factor.numeric)
        finalize(factor.symbolic)
    end
end

# Sparse Cholesky of the reduced system, with LU when the matrix is not
# symmetric (the algorithmic tangent of crystal plasticity) or not positive
# definite. Cholesky only reads the upper triangle, so a nonsymmetric matrix
# must not reach it. The factor is kept in the cache, and while the pattern is
# unchanged the next factorization reuses its ordering and symbolic analysis
# and repeats only the numeric phase. A material evaluated at a trial iterate
# can leave Inf or NaN in the system, which LU rejects with an exception that
# would end the run; the step is NaN instead, as Cholesky returns it, and the
# next evaluation fails, so that the time step is cut.
function solve_linear_direct(
    cache::DirectSolverCache,
    A::SparseMatrixCSC{Float64,Int64},
    b::Vector{Float64},
    symmetric::Bool=symmetric_to_tolerance(A),
)
    if all(isfinite, nonzeros(A)) == false || all(isfinite, b) == false
        norma_log(4, :solve, "Direct linear solver: the system is not finite")
        cache.factor = nothing
        return fill(NaN, length(b))
    end
    # The reduced system shares its structure arrays across iterations, so an
    # unchanged pattern is recognized by identity before the comparison.
    same_pattern =
        cache.factor !== nothing &&
        (cache.colptr === A.colptr || cache.colptr == A.colptr) &&
        (cache.rowval === A.rowval || cache.rowval == A.rowval)
    symmetric == false && return solve_linear_lu!(cache, A, b, same_pattern)
    factor = cache.factor
    As = Symmetric(A)
    if same_pattern && factor isa SparseArrays.CHOLMOD.Factor
        factor = cholesky!(factor, As; check=false)
    else
        factor = cholesky(As; perm=fill_reducing_ordering(A), check=false)
    end
    if issuccess(factor) == false
        norma_log(4, :solve, "Direct linear solver: matrix not positive definite, using LU")
        return solve_linear_lu!(cache, A, b, same_pattern)
    end
    cache.factor = factor
    cache.colptr = A.colptr
    cache.rowval = A.rowval
    return factor \ b
end

# Solves by the LU factor of UMFPACK kept in the cache. While the pattern is
# unchanged, `lu!` repeats only the numeric phase on the cached ordering and
# symbolic analysis. On a nonsymmetric 7-point operator of 125 000 unknowns
# the refactorization and solve take 2.05 s against 2.77 s for a new factor,
# and the symbolic part kept takes 6.6 MiB against 13.1 MiB for the matrix
# and 596 MiB for the numeric part. The numeric part, the factor itself, is
# freed right after the solve for the reason given at `solve_and_free!`. The
# solution is that of a new factor to the bit.
function solve_linear_lu!(
    cache::DirectSolverCache, A::SparseMatrixCSC{Float64,Int64}, b::Vector{Float64}, same_pattern::Bool
)
    factor = cache.factor
    if same_pattern && factor isa SparseArrays.UMFPACK.UmfpackLU
        factor = lu!(factor, A)
    else
        factor = umfpack_lu(A)
    end
    cache.factor = factor
    cache.colptr = A.colptr
    cache.rowval = A.rowval
    try
        return factor \ b
    finally
        finalize(factor.numeric)
    end
end

# Ordering of a symmetric sparse matrix for its Cholesky factorization: the
# nested dissection of METIS on the graph of the matrix. The default ordering
# of CHOLMOD gave the factor of the quasi-static 24³ cube (44 375 unknowns)
# 50.1 M nonzeros, 15 times those of the matrix; the nested dissection gives
# 28.9 M, and the factorization takes 0.50 s against 1.47 s on 1 thread and
# 0.28 against 0.53 s on 12 (benchmark/README.md). The ordering of the cube
# takes 0.13 s and is computed once per pattern, as the symbolic analysis is.
# The graph needs the pattern of A only, which is symmetric for the
# finite element matrices; the values are symmetric to roundoff and METIS
# would reject them.
function fill_reducing_ordering(A::SparseMatrixCSC{Float64,Int64})
    n = size(A, 1)
    n <= 1 && return collect(Int64, 1:n)
    perm, _ = Metis.permutation(Metis.graph(A; check_hermitian=false))
    return Vector{Int64}(perm)
end

# The LU factor of UMFPACK under its own nested dissection ordering (METIS)
# instead of its default (AMD), as the Cholesky factor above is ordered by
# METIS. On the algorithmic tangent of a crystal-plasticity polycrystal of
# 388 661 unknowns (64 grains, composite tet 10), the factor has 1.79 billion
# nonzeros against 4.43 billion and takes 148 s against 593–709 s, and the
# first Newton iteration peaks at 31.1 GiB against 92.4 GiB; on a cell of
# 151 658 unknowns the factor has 370 million nonzeros against 720 million,
# and a Newton iteration takes 39 s against 72 s (issue #251). The solutions
# agree with those of the default ordering to 6e-13. A METIS permutation
# passed to UMFPACK instead made the factorization 5 times slower.
function umfpack_lu(A::SparseMatrixCSC{Float64,Int64})
    UMFPACK = SparseArrays.UMFPACK
    control = UMFPACK.get_umfpack_control(Float64, Int64)
    control[UMFPACK.JL_UMFPACK_ORDERING] = SparseArrays.LibSuiteSparse.UMFPACK_ORDERING_METIS
    return lu(A; control=control)
end

# `symmetric` states whether A is symmetric when the caller knows (the material
# models of the tangent); otherwise A is probed.
function solve_linear(
    solver::HessianMinimizer,
    A::SparseMatrixCSC{Float64,Int64},
    b::Vector{Float64},
    symmetric::Union{Nothing,Bool}=nothing,
)
    # Every degree of freedom prescribed (a single element with all its nodes
    # constrained): the empty system has the empty solution, which the sparse
    # LU rejects.
    isempty(b) && return Float64[]
    is_symmetric = symmetric === nothing ? symmetric_to_tolerance(A) : symmetric
    if solver.linear_solver == "direct"
        return solve_linear_direct(solver.direct_cache, A, b, is_symmetric)
    end
    is_symmetric && return conjugate_gradient!(solver, A, b)
    return solve_linear_cg(
        A, b, solver.linear_solver_absolute_tolerance, solver.linear_solver_relative_tolerance, false
    )
end

function compute_step(integrator::TimeIntegrator, model::SolidMechanics, solver::HessianMinimizer, _::NewtonStep)
    free = model.free_dofs
    A = reduced_matrix!(solver, solver.hessian, free)
    b = reduced_vector!(solver.reduced, solver.gradient)
    step = -solve_linear(solver, A, b, symmetric_tangent(model))
    return solver.use_line_search ? backtrack_line_search(integrator, solver, model, step) : step
end

function compute_step(integrator::TimeIntegrator, model::SolidMechanics, solver::MatrixFree, _::SteepestDescentStep)
    free = model.free_dofs
    direction = LinearAlgebra.normalize(-solver.gradient[free])
    return backtrack_line_search(integrator, solver, model, direction)
end

# Two-loop recursion: reconstruct d = -H g, where H approximates the inverse
# Hessian from the stored (s, y) history (Nocedal & Wright, Alg. 7.4).
function lbfgs_direction(step::LBFGSStep, g::Vector{Float64})
    m = length(step.s_history)
    m == 0 && return -g  # no curvature yet: plain steepest descent
    q = copy(g)
    α = Vector{Float64}(undef, m)
    @inbounds for i in m:-1:1
        α[i] = step.rho_history[i] * dot(step.s_history[i], q)
        q .-= α[i] .* step.y_history[i]
    end
    s_last = step.s_history[m]
    y_last = step.y_history[m]
    γ = dot(s_last, y_last) / dot(y_last, y_last)  # initial Hessian scaling
    r = γ .* q
    @inbounds for i in 1:m
        β = step.rho_history[i] * dot(step.y_history[i], r)
        r .+= (α[i] - β) .* step.s_history[i]
    end
    return -r
end

function compute_step(integrator::TimeIntegrator, model::SolidMechanics, solver::MatrixFree, step::LBFGSStep)
    free = model.free_dofs
    g = solver.gradient[free]
    x = solver.solution[free]
    # Fold the step just taken into the curvature history before computing the
    # next direction.  s = Δsolution, y = Δgradient over the previous iteration.
    if step.initialized
        s = x - step.prev_solution
        y = g - step.prev_gradient
        sy = dot(s, y)
        if sy > 1.0e-12 * dot(s, s)  # curvature condition keeps H positive definite
            push!(step.s_history, s)
            push!(step.y_history, y)
            push!(step.rho_history, 1.0 / sy)
            if length(step.s_history) > step.memory
                popfirst!(step.s_history)
                popfirst!(step.y_history)
                popfirst!(step.rho_history)
            end
        end
    end
    if length(step.s_history) == 0
        # No curvature yet: take a unit-normalized steepest-descent step whose
        # length is set by `step length` (small), exactly like the SD solver.
        direction = LinearAlgebra.normalize(-g)
        step_length0 = step.step_length
    else
        # Quasi-Newton direction is already Hessian-scaled, so a unit step is
        # the natural starting point for the line search.
        direction = lbfgs_direction(step, g)
        step_length0 = 1.0
    end
    step.prev_solution = x
    step.prev_gradient = g
    step.initialized = true
    return backtrack_line_search_energy(integrator, solver, model, step_length0, direction)
end

# Armijo backtracking line search on the potential energy (`solver.value`),
# the quantity EMS smoothing actually minimizes.  Unlike `backtrack_line_search`
# (which uses the residual-norm merit and a unit-normalized direction), this
# keeps the quasi-Newton step magnitude and uses the energy directional
# derivative gᵀd, so an accepted L-BFGS step length near 1 is the common case.
function backtrack_line_search_energy(
    integrator::TimeIntegrator, solver::Solver, model::SolidMechanics, step_length0::Float64, direction::Vector{Float64}
)
    backtrack_factor = solver.line_search.backtrack_factor
    decrease_factor = solver.line_search.decrease_factor
    max_iters = solver.line_search.max_iters
    free = model.free_dofs
    g = solver.gradient[free]
    slope = dot(g, direction)
    if slope ≥ 0.0  # not a descent direction (numerical breakdown): fall back
        direction = -g
        slope = dot(g, direction)
    end
    energy_init = solver.value
    step_length = step_length0
    compute_stiffness = model.compute_stiffness
    compute_mass = model.compute_mass
    compute_lumped_mass = model.compute_lumped_mass
    model.compute_stiffness = false
    model.compute_mass = false
    model.compute_lumped_mass = false
    initial_solution = 1.0 * solver.solution
    increment = step_length * direction
    for iter in 1:max_iters
        increment = step_length * direction
        solver.solution[free] = initial_solution[free] + increment
        evaluate(integrator, solver, model)
        if model.failed == true
            model.failed = false  # a non-positive Jacobian only means the trial step is too long
            step_length *= backtrack_factor
            continue
        end
        if solver.value ≤ energy_init + decrease_factor * step_length * slope
            break
        end
        step_length *= backtrack_factor
    end
    solver.solution .= initial_solution
    model.compute_stiffness = compute_stiffness
    model.compute_mass = compute_mass
    model.compute_lumped_mass = compute_lumped_mass
    return increment
end

function compute_step(integrator::CentralDifference, model::SolidMechanics, solver::ExplicitSolver, _::ExplicitStep)
    free = model.free_dofs
    gradient = solver.gradient
    lumped_hessian = solver.lumped_hessian
    step = solver.step_vector
    resize!(step, count(free))
    k = 0
    @inbounds for i in eachindex(free)
        free[i] || continue
        k += 1
        step[k] = -gradient[i] / lumped_hessian[i]
    end
    return step
end

# Norm of a vector over the free degrees of freedom, and the update x[free] +=
# step with step indexed over the free degrees of freedom in order. The masked
# forms norm(v[free]) and x[free] += step copy the vector at every call, 2.8 MB
# each on 117 649 nodes, and the collection of those copies was half of an
# explicit step on 12 threads.
function masked_norm(v::AbstractVector{Float64}, free::BitVector)
    s = 0.0
    @inbounds for i in eachindex(v)
        free[i] && (s += v[i] * v[i])
    end
    return sqrt(s)
end

function add_masked!(x::AbstractVector{Float64}, free::BitVector, step::AbstractVector{Float64})
    k = 0
    @inbounds for i in eachindex(x)
        free[i] || continue
        k += 1
        x[i] += step[k]
    end
    return x
end

function update_solver_convergence_criterion(
    solver::Union{HessianMinimizer,SteepestDescent,RomHessianMinimizer}, absolute_error::Float64
)
    solver.absolute_error = absolute_error
    solver.relative_error = solver.initial_norm > 0.0 ? absolute_error / solver.initial_norm : absolute_error
    converged_absolute = solver.absolute_error ≤ solver.absolute_tolerance
    converged_relative = solver.relative_error ≤ solver.relative_tolerance
    return solver.converged = converged_absolute || converged_relative
end

function update_solver_convergence_criterion(solver::ExplicitSolver, _::Float64)
    return solver.converged = true
end

# Energy stagnation exit for mesh smoothing (issue #220).  The residual
# tolerances measure first-order stationarity, but a mesh at the energy floor
# its topology permits keeps reducing the gradient along the floor without
# reducing the energy, so those tolerances stop the solve far too late or not
# at all.  The energy is the quantity smoothing minimizes and is the signal
# that knows the floor has been reached: near the floor the energy converges
# geometrically, so its windowed relative decrease
#
#     (E[k - W] - E[k]) / E[k]
#
# decays geometrically as well, and crosses any small tolerance exactly when
# per-window progress has collapsed.  The energy still recoverable past the
# crossing is of the order of the tolerance times the energy itself, which
# makes the tolerance directly interpretable.  The decrease is not monotone at
# the floor (L-BFGS occasionally finds a small pocket after a flat stretch),
# so the criterion requires a full window of consecutive quiet iterations
# before it declares stagnation.  On trigger the solve is accepted as done and
# the solver is flagged, since the remedy is topology modification with an
# external tool, not more iterations.
update_energy_stagnation_criterion(::Solver, ::Int64) = nothing

function update_energy_stagnation_criterion(solver::SteepestDescent, iteration_number::Int64)
    window = solver.energy_stagnation_window
    window == 0 && return nothing
    if solver.stagnated == true
        # Keep the exit asserted if minimum iterations forced the loop onward:
        # the residual criterion recomputes converged every iteration.
        solver.converged = true
        return nothing
    end
    push!(solver.energy_history, solver.value)
    number_energies = length(solver.energy_history)
    number_energies > window || return nothing
    decrease = solver.energy_history[number_energies - window] - solver.energy_history[number_energies]
    relative_decrease = decrease / max(abs(solver.value), floatmin(Float64))
    if relative_decrease < solver.energy_stagnation_tolerance
        solver.energy_stagnation_streak += 1
    else
        solver.energy_stagnation_streak = 0
    end
    solver.energy_stagnation_streak < window && return nothing
    solver.stagnated = true
    solver.converged = true
    norma_logf(
        8,
        :solve,
        "Energy stagnated at iteration [%d]: decrease over %d iterations is %.2e relative, below %.2e.",
        iteration_number,
        window,
        relative_decrease,
        solver.energy_stagnation_tolerance,
    )
    norma_log(8, :solve, "Node motion is exhausted; improving the mesh further requires topology modification.")
    return nothing
end

# Clear the per-solve stagnation state and seed the history with the energy of
# the predicted state, so the first window measures real iterations.
reset_energy_stagnation!(::Solver) = nothing

function reset_energy_stagnation!(solver::SteepestDescent)
    empty!(solver.energy_history)
    solver.energy_stagnation_streak = 0
    solver.stagnated = false
    solver.energy_stagnation_window > 0 && push!(solver.energy_history, solver.value)
    return nothing
end

function stop_solve(solver::Union{HessianMinimizer,SteepestDescent,RomHessianMinimizer}, iteration_number::Int64)
    if solver.failed == true
        return true
    end
    zero_residual = solver.absolute_error == 0.0
    if zero_residual == true
        return true
    end
    exceeds_minimum_iterations = iteration_number > solver.minimum_iterations
    if exceeds_minimum_iterations == false
        return false
    end
    exceeds_maximum_iterations = iteration_number > solver.maximum_iterations
    if exceeds_maximum_iterations == true
        return true
    end
    return solver.converged
end

function stop_solve(_::ExplicitSolver, _::Int64)
    return true
end

# A Newton or minimizer solve that left the loop by exhausting its iterations
# used to be carried forward silently: the step was accepted with whatever
# residual remained, and only the iteration log showed it. See
# `unconverged_solve_action` for the two actions.
function report_unconverged_solve(
    solver::Union{HessianMinimizer,SteepestDescent,RomHessianMinimizer}, model::Model, iterations::Int64
)
    if solver.converged == true || solver.failed == true || model.failed == true || solver.absolute_error == 0.0
        return nothing
    end
    UNCONVERGED_SOLVE_COUNT[] += 1
    if solver.unconverged_action == "fail"
        norma_logf(
            0,
            :warning,
            "Solver did not converge in %d iterations: |R| = %.2e > %.2e and |R|/|R0| = %.2e > %.2e; " *
            "treating the step as failed.",
            iterations,
            solver.absolute_error,
            solver.absolute_tolerance,
            solver.relative_error,
            solver.relative_tolerance,
        )
        solver.failed = true
        model.failed = true
    else
        norma_logf(
            0,
            :warning,
            "Solver did not converge in %d iterations: |R| = %.2e > %.2e and |R|/|R0| = %.2e > %.2e; continuing.",
            iterations,
            solver.absolute_error,
            solver.absolute_tolerance,
            solver.relative_error,
            solver.relative_tolerance,
        )
    end
    return nothing
end

report_unconverged_solve(::Explicit, ::Model, ::Int64) = nothing

# Optional observer of the solver iterations, for studies that record the
# state of the model after every accepted step (for example the mesh quality
# during smoothing).  Called as observer(model, iteration_number) after the
# initial evaluation (iteration 0) and after every step; nothing by default.
const SOLVE_ITERATION_OBSERVER = Ref{Any}(nothing)

function notify_solve_observer(model::Model, iteration_number::Int64)
    observer = SOLVE_ITERATION_OBSERVER[]
    observer === nothing || observer(model, iteration_number)
    return nothing
end

# Counters of the Newton work of a run, over all subdomains: the number of
# Newton iterations (one assembly and one linear solve each) of the implicit
# solves, the number of such solves, and the number of solves that ended
# without meeting either tolerance. Reset at the start of a run and reported
# at its end.
const NEWTON_ITERATION_COUNT = Ref(0)
const NEWTON_SOLVE_COUNT = Ref(0)
const UNCONVERGED_SOLVE_COUNT = Ref(0)

function reset_newton_counters!()
    NEWTON_ITERATION_COUNT[] = 0
    NEWTON_SOLVE_COUNT[] = 0
    UNCONVERGED_SOLVE_COUNT[] = 0
    return nothing
end

# The explicit step. One evaluation at the predicted displacement gives the
# acceleration, and the corrector changes the velocity only. The general loop
# below evaluated the model a second time after the corrector, at the same
# displacement, which reproduced the internal force, the stress, and the
# material state, and served only the kinetic energy and a residual the
# explicit solver does not test: 45% of an explicit step. The energies are
# updated directly instead, by the same sums the evaluation uses.
function solve(integrator::CentralDifference, solver::ExplicitSolver, model::SolidMechanics)
    model.state = copy_state(model, model.state_old)
    predict(integrator, solver, model)
    evaluate(integrator, solver, model)
    if model.failed == true
        return nothing
    end
    solver.initial_norm = masked_norm(solver.gradient, model.free_dofs)
    notify_solve_observer(model, 0)
    solver.failed = solver.failed || model.failed
    step = compute_step(integrator, model, solver, solver.step)
    add_masked!(solver.solution, model.free_dofs, step)
    correct(integrator, solver, model)
    update_explicit_energies!(integrator, solver, model)
    update_solver_convergence_criterion(solver, solver.initial_norm)
    notify_solve_observer(model, 1)
    model.state_old = copy_state(model, model.state)
    return nothing
end

function solve(integrator::TimeIntegrator, solver::Solver, model::Model)
    is_rom_model = model isa RomModel
    if is_rom_model == false
        model.state = copy_state(model, model.state_old)
    end
    is_explicit_dynamic = integrator isa ExplicitDynamicTimeIntegrator
    predict(integrator, solver, model)
    evaluate(integrator, solver, model)
    if model.failed == true
        return nothing
    end
    residual = solver.gradient
    norm_residual = masked_norm(residual, model.free_dofs)
    solver.initial_norm = max(norm_residual, unpredicted_residual_norm(integrator, solver, model))
    if is_explicit_dynamic == false
        raw_status = "[WAIT]"
        status = colored_status(raw_status)
        norma_logf(
            8,
            :solve,
            "Iteration [%d] %s = %.2e : %s = %.2e : %s = %.2e : %s",
            0,
            "|R|",
            norm_residual,
            "|r|",
            solver.initial_norm > 0.0 ? norm_residual / solver.initial_norm : 1.0,
            "E",
            solver.value,
            status,
        )
    end
    notify_solve_observer(model, 0)
    iteration_number = 1
    solver.failed = solver.failed || model.failed
    step_type = solver.step
    reset_step!(step_type)  # clear any per-solve state (e.g. L-BFGS curvature history)
    reset_energy_stagnation!(solver)
    is_explicit_dynamic || (NEWTON_SOLVE_COUNT[] += 1)
    while true
        step = compute_step(integrator, model, solver, step_type)
        is_explicit_dynamic || (NEWTON_ITERATION_COUNT[] += 1)
        add_masked!(solver.solution, model.free_dofs, step)
        correct(integrator, solver, model)
        evaluate(integrator, solver, model)
        if model.failed == true
            return nothing
        end
        residual = solver.gradient
        norm_residual = masked_norm(residual, model.free_dofs)
        update_solver_convergence_criterion(solver, norm_residual)
        update_energy_stagnation_criterion(solver, iteration_number)
        if is_explicit_dynamic == false
            raw_status = solver.converged ? "[DONE]" : "[WAIT]"
            status = colored_status(raw_status)
            norma_logf(
                8,
                :solve,
                "Iteration [%d] %s = %.2e : %s = %.2e : %s = %.2e : %s",
                iteration_number,
                "|R|",
                solver.absolute_error,
                "|r|",
                solver.relative_error,
                "E",
                solver.value,
                status,
            )
        end
        notify_solve_observer(model, iteration_number)
        iteration_number += 1
        if stop_solve(solver, iteration_number) == true
            if is_rom_model == false
                model.state_old = copy_state(model, model.state)
            end
            break
        end
    end
    report_unconverged_solve(solver, model, iteration_number - 1)
    # Recompute FOM internal force after ROM converges so it is current for
    # any subsequent BC or history queries (e.g. Schwarz Neumann transfer).
    # Only needed when this subdomain sends Neumann data (i.e., applies Dirichlet).
    if is_rom_model
        needs_force = any(
            bc -> bc isa SolidMechanicsNonOverlapSchwarzBoundaryCondition && bc.is_dirichlet, model.boundary_conditions
        )
        if needs_force
            model.fom_model.time = model.time
            reconstruct_fom_fields!(integrator, solver, model)
            # `evaluate` updates `model.fom_model.internal_force`
            evaluate(integrator.fom_integrator, solver.fom_solver, model.fom_model)
            # Propagate any FOM failure (non-positive Jacobian, NaN) back to the ROM model
            # so that advance_one_step sees the failure and can abort or recover.
            if model.fom_model.failed
                model.failed = true
            end
        end
    end
    return nothing
end
