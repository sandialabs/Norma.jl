# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

module Norma

# --- Core utilities ---
include("utils.jl")
include("minitensor.jl")

# --- Types (order matters due to cross-dependencies) ---
include("base_types.jl")                # Simulation, Parameters
include("interpolation_types.jl")       # @enum ElementType
include("constitutive_types.jl")
include("boundary_conditions_types.jl") # needs Simulation
include("recovery_types.jl")           # needs to precede model_types.jl
include("model_types.jl")              # needs BoundaryCondition, AbstractRecoveryData
include("topology_types.jl")           # in-memory tetrahedral topology for adaptivity
include("adapt_types.jl")              # adaptivity options and cavity proposals
include("time_integrator_types.jl")
include("solver_types.jl")
include("swap_types.jl")                # SwapCriterion, SwapPlan
include("simulation_types.jl")         # needs TimeIntegrator, Solver, Model, SwapPlan

# --- Methods ---
include("input_validation.jl")
include("anisotropy.jl")                # anisotropic elastic constants, lattice orientations
include("constitutive.jl")
include("crystal_plasticity.jl")         # needs anisotropy.jl, constitutive.jl
include("interpolation.jl")
include("spatial_search.jl")          # needs interpolation.jl, model_types.jl
include("three_field.jl")          # needs constitutive.jl, interpolation.jl
include("opinf/opinf_model.jl")
include("kroms/krom_model.jl")
include("metric.jl")                   # metric targets of mesh smoothing; needs model_types.jl
include("model.jl")
include("structural_elements.jl")    # membranes, cables, body force; needs model.jl, constitutive.jl
include("beam_elements.jl")         # beams; needs structural_elements.jl, minitensor.jl
include("stable_time_step.jl")       # critical step of central difference; needs model.jl, constitutive.jl
include("material_point.jl")            # material point driver; needs constitutive.jl, model.jl
include("topology.jl")                 # needs model.jl
include("recovery.jl")
include("boundary_conditions.jl")
include("follower_pressure.jl")       # needs solver_types.jl, boundary_conditions.jl
include("schwarz.jl")
include("section_coupling.jl")       # beam-solid coupling; needs schwarz.jl, beam_elements.jl
include("overlap_energy.jl")
include("field_transfer.jl")
include("opinf/opinf_ics_bcs.jl")
include("time_integrator.jl")
include("solver.jl")
include("conjugate_gradient.jl")       # needs solver.jl (SymmetricRowOperator)
include("io.jl")
include("matrix_output.jl")
include("simulation.jl")
include("swap.jl")
include("adapt.jl")                    # needs topology.jl, simulation.jl
include("restart.jl")

function run(input_file::String)
    open_log_file(input_file)
    try
        norma_log(0, :norma, "BEGIN SIMULATION")
        norma_log(0, :info, "Norma " * version_report_cached())
        params = load_input(input_file)
        if haskey(params, "adaptivity")
            return run_adaptive(params)
        end
        return run(create_simulation(params))
    catch e
        # Catch here, while the log file is still open, so the error lands in
        # {example_name}.log.  The finally block closes the file afterward.
        log_run_error(e, catch_backtrace())
        rethrow()
    finally
        close_log_file()
    end
end

function run(params::Parameters)
    norma_log(0, :norma, "BEGIN SIMULATION")
    norma_log(0, :info, "Norma " * version_report_cached())
    if haskey(params, "adaptivity")
        return run_adaptive(params)
    end
    return run(create_simulation(params))
end

function run(sim::Simulation)
    start_time = time()
    reset_newton_counters!()
    norma_log(0, :info, "Host: " * host_report())
    norma_log(0, :info, "Threads: " * thread_report())
    try
        evolve(sim)
    finally
        # Ensure Exodus handles are closed even if evolve throws, so that a
        # failed simulation does not leak open file descriptors and cause
        # cascading ex_create_int errors in subsequent simulations.
        try
            finalize_writing(sim)
        catch
        end
    end
    elapsed_time = time() - start_time
    norma_log(0, :done, "Simulation Complete")
    norma_logf(
        0,
        :summary,
        "Newton iterations = %d in %d solves, %d unconverged",
        NEWTON_ITERATION_COUNT[],
        NEWTON_SOLVE_COUNT[],
        UNCONVERGED_SOLVE_COUNT[],
    )
    norma_log(0, :time, "Run Time = " * format_time(elapsed_time))
    norma_log(0, :norma, "END SIMULATION")
    return sim
end

configure_logger()
configure_threads()

# The calls above run while the module body is evaluated, which covers the
# script entry point below but is skipped when the module is loaded from a
# precompiled cache.  Repeat the thread setup here, where it runs on every load.
function __init__()
    return configure_threads()
end

if abspath(PROGRAM_FILE) == @__FILE__
    input_file = parse_args()
    run(input_file)
end

end
