# Norma: Copyright 2025 National Technology & Engineering Solutions of
# Sandia, LLC (NTESS). Under the terms of Contract DE-NA0003525 with NTESS,
# the U.S. Government retains certain rights in this software. This software
# is released under the BSD license detailed in the file LICENSE.md in the
# top-level Norma.jl directory.

using DelimitedFiles
using Format

function _is_output_time(time::Float64, initial_time::Float64, interval::Float64; tol::Float64=1e-10)
    interval <= 0.0 && return false
    elapsed = time - initial_time
    n = round(elapsed / interval)
    return abs(elapsed - n * interval) < tol * interval
end

function collect_internal_variable_names(materials::Vector{Solid})
    all_names = String[]
    for material in materials
        for name in internal_variable_names(material)
            if !(name in all_names)
                push!(all_names, name)
            end
        end
    end
    return all_names
end

function initialize_writing(sim::SingleDomainSimulation)
    params = sim.params
    integrator = sim.integrator
    output_mesh = params["output_mesh"]
    # Per-file sequential frame counter.  write_stop_exodus increments this
    # and uses it as time_index, so the file always gets sequential frames
    # regardless of the global controller stop value (which may be offset when
    # a subsim is swapped in mid-run).
    params["exodus_frame"] = 0

    # setup nodal variables
    num_node_vars = 6
    node_var_names = ["refe_x", "refe_y", "refe_z", "disp_x", "disp_y", "disp_z"]
    if is_dynamic(integrator) == true
        num_node_vars += 6
        append!(node_var_names, ["velo_x", "velo_y", "velo_z", "acce_x", "acce_y", "acce_z"])
    end
    # For RomModel, nodal recovery is performed on the underlying fom_model after
    # reconstructing the full displacement field.  Use fom_model as the source of
    # recovery metadata so that the Exodus variable names are registered correctly
    # regardless of whether the top-level model is a ROM or a FOM.
    solid_model = sim.model isa RomModel ? sim.model.fom_model : sim.model
    if !(solid_model.recovery_data isa NoRecovery)
        F_comps = ("F_xx", "F_yx", "F_zx", "F_xy", "F_yy", "F_zy", "F_xz", "F_yz", "F_zz")
        if solid_model.recovery_data isa BothRecovery
            if size(solid_model.lumped_recovered_stress, 1) > 0
                num_node_vars += 12
                append!(
                    node_var_names,
                    [
                        "sigma_xx_cons_n",
                        "sigma_yy_cons_n",
                        "sigma_zz_cons_n",
                        "sigma_yz_cons_n",
                        "sigma_xz_cons_n",
                        "sigma_xy_cons_n",
                    ],
                )
                append!(
                    node_var_names,
                    [
                        "sigma_xx_lump_n",
                        "sigma_yy_lump_n",
                        "sigma_zz_lump_n",
                        "sigma_yz_lump_n",
                        "sigma_xz_lump_n",
                        "sigma_xy_lump_n",
                    ],
                )
            end
            if size(solid_model.lumped_recovered_von_mises, 1) > 0
                num_node_vars += 2
                append!(node_var_names, ["von_mises_stress_cons_n", "von_mises_stress_lump_n"])
            end
            if size(solid_model.lumped_recovered_F, 1) > 0
                num_node_vars += 18
                append!(node_var_names, [c * "_cons_n" for c in F_comps])
                append!(node_var_names, [c * "_lump_n" for c in F_comps])
            end
            if size(solid_model.lumped_recovered_internal_variables, 1) > 0
                iv_names = collect_internal_variable_names(solid_model.materials)
                num_node_vars += 2 * length(iv_names)
                append!(node_var_names, [name * "_cons_n" for name in iv_names])
                append!(node_var_names, [name * "_lump_n" for name in iv_names])
            end
        else
            if size(solid_model.recovered_stress, 1) > 0
                num_node_vars += 6
                append!(
                    node_var_names, ["sigma_xx_n", "sigma_yy_n", "sigma_zz_n", "sigma_yz_n", "sigma_xz_n", "sigma_xy_n"]
                )
            end
            if size(solid_model.recovered_von_mises, 1) > 0
                num_node_vars += 1
                push!(node_var_names, "von_mises_stress_n")
            end
            if size(solid_model.recovered_F, 1) > 0
                num_node_vars += 9
                append!(node_var_names, [c * "_n" for c in F_comps])
            end
            if size(solid_model.recovered_internal_variables, 1) > 0
                iv_names = collect_internal_variable_names(solid_model.materials)
                num_node_vars += length(iv_names)
                append!(node_var_names, [name * "_n" for name in iv_names])
            end
        end
    end
    # Energetic mesh smoothing driven by a size field: expose the target
    # edge-length field, sampled at each node, as a nodal variable so it can be
    # visualized on the (smoothed) mesh.
    if solid_model isa SolidMechanics && solid_model.mesh_smoothing == true && solid_model.size_field !== nothing
        num_node_vars += 1
        push!(node_var_names, "size")
    end
    # Anisotropic smoothing: the principal sizes and the rotation vector of the
    # metric field at each node, and the metric and target tensors built from
    # them (see nodal_metric_output and nodal_metric_tensors).
    if solid_model isa SolidMechanics && solid_model.mesh_smoothing == true && solid_model.metric_field !== nothing
        num_node_vars += 3
        append!(node_var_names, ["size_1", "size_2", "size_3"])
        if metric_output_has_rotation(solid_model.metric_field.source)
            num_node_vars += 3
            append!(node_var_names, ["rotation_1", "rotation_2", "rotation_3"])
        end
        num_node_vars += 12
        append!(node_var_names, METRIC_TENSOR_NAMES)
        append!(node_var_names, TARGET_TENSOR_NAMES)
    end
    Exodus.write_number_of_variables(output_mesh, NodalVariable, num_node_vars)
    Exodus.write_names(output_mesh, NodalVariable, node_var_names)

    # get maximum number of quadrature points (per-block override on the model)
    blocks = Exodus.read_sets(output_mesh, Block)
    block_num_points = zeros(Int, length(blocks))
    for (block_index, block) in enumerate(blocks)
        if sim.model isa RomModel
            block_id = block.id
            element_type_string = Exodus.read_block_parameters(output_mesh, block_id)[1]
            element_type = element_type_from_string(element_type_string)
            num_points = default_num_int_pts(element_type)
        else
            num_points = sim.model.num_int_pts[block_index]
        end
        block_num_points[block_index] = num_points
    end
    max_num_int_points = maximum(block_num_points; init=0)

    all_iv_names = sim.model isa RomModel ? String[] : collect_internal_variable_names(sim.model.materials)
    num_element_vars = (7 + length(all_iv_names)) * max_num_int_points + 1
    # Energetic mesh smoothing: the energy per unit ideal volume, the quantity
    # the adaptivity thresholds are stated on (docs/notes/ems-adaptivity).
    smoothing_density = sim.model isa SolidMechanics && sim.model.mesh_smoothing == true
    if smoothing_density
        num_element_vars += 1
    end
    Exodus.write_number_of_variables(output_mesh, ElementVariable, num_element_vars)

    el_var_names = String[]
    for point in 1:max_num_int_points
        ip_str = "_" * string(point)
        push!(el_var_names, "stress_xx" * ip_str)
        push!(el_var_names, "stress_yy" * ip_str)
        push!(el_var_names, "stress_zz" * ip_str)
        push!(el_var_names, "stress_yz" * ip_str)
        push!(el_var_names, "stress_xz" * ip_str)
        push!(el_var_names, "stress_xy" * ip_str)
        push!(el_var_names, "von_mises_stress" * ip_str)
        for iv_name in all_iv_names
            push!(el_var_names, iv_name * ip_str)
        end
    end
    push!(el_var_names, "stored_energy")
    if smoothing_density
        push!(el_var_names, "energy_density")
    end
    Exodus.write_names(output_mesh, ElementVariable, el_var_names)
    # Declaring the element variables of every block at once spares the
    # Exodus library from defining each one on its first write, which rewrites
    # the header of a classic netCDF file every time: minutes for a mesh with
    # many blocks and a material with many internal variables. A block defines
    # what write_stop_exodus writes for it: every variable of the integration
    # points it has (the internal variables its material lacks are written as
    # zeros), and stored_energy. The variables of points beyond its own stay
    # undefined, as when each was defined on its first write, rather than read
    # as zeros.
    variables_per_point = 7 + length(all_iv_names)
    truth_table = ones(Cint, num_element_vars, length(blocks))
    for (block_index, num_points) in enumerate(block_num_points)
        for point in (num_points + 1):max_num_int_points, k in 1:variables_per_point
            truth_table[(point - 1) * variables_per_point + k, block_index] = 0
        end
    end
    error_code = Exodus.LibExodus.ex_put_truth_table(
        Exodus.get_file_id(output_mesh),
        Exodus.LibExodus.EX_ELEM_BLOCK,
        length(blocks),
        num_element_vars,
        vec(truth_table),
    )
    Exodus.exodus_error_check(output_mesh, error_code, "Norma.initialize_writing -> LibExodus.ex_put_truth_table")
    # A periodic cell writes F̄ and the volume average P̄ of the first
    # Piola-Kirchhoff stress as global variables.
    if periodic_boundary_condition(sim.model) !== nothing
        Exodus.write_number_of_variables(output_mesh, GlobalVariable, length(PERIODIC_GLOBAL_NAMES))
        Exodus.write_names(output_mesh, GlobalVariable, PERIODIC_GLOBAL_NAMES)
    end
    return nothing
end

function finalize_writing(sim::SingleDomainSimulation)
    input_mesh = sim.params["input_mesh"]
    Exodus.close(input_mesh)
    output_mesh = sim.params["output_mesh"]
    Exodus.close(output_mesh)
    return nothing
end

function writedlm_nodal_array(filename::String, nodal_array::Matrix{Float64})
    open(filename, "w") do io
        for col in 1:size(nodal_array, 2)
            # Write each column as a comma-separated line
            println(io, join(nodal_array[:, col], ","))
        end
    end
    return nothing
end

function get_umax(model::SolidMechanics)
    u_max = maximum(abs, model.displacement)
    return u_max
end

function get_umax(model::RomModel)
    u_max = maximum(abs, model.fom_model.displacement)
    return u_max
end

function write_stop(sim::SingleDomainSimulation; wall_time::Float64=0.0)
    params = sim.params
    stop = sim.controller.stop
    num_steps = sim.controller.num_stops - 1
    time = sim.controller.time
    name = sim.name
    model = sim.model
    is_explicit = sim.integrator isa ExplicitDynamicTimeIntegrator
    dt_default = params["time integrator"]["time step"]
    exodus_interval = Float64(get(params, "Exodus output interval", dt_default))
    csv_interval = Float64(get(params, "CSV output interval", 0.0))
    initial_time = sim.controller.initial_time
    is_exodus_step = _is_output_time(time, initial_time, exodus_interval)
    is_csv_step = _is_output_time(time, initial_time, csv_interval)
    is_output_step = is_exodus_step || is_csv_step

    # For explicit dynamics, only print at output steps (suppresses per-step noise).
    # For implicit/quasi-static, print every step (Newton iterations provide context).
    if !is_coupled(sim)
        if !is_explicit || is_output_step
            percent = 100 * stop / num_steps
            digits = max(0, Int64(ceil(log10(num_steps))) - 2)
            u_max = get_umax(model)
            if is_output_step && wall_time > 0.01
                norma_logf(
                    0,
                    :stop,
                    "[%d/%d, %.$(digits)f%%] : Time = %.2e : |U|_max = %.2e : wall = %s",
                    stop,
                    num_steps,
                    percent,
                    time,
                    u_max,
                    format_time(wall_time),
                )
            elseif wall_time > 0.01
                norma_logf(
                    0,
                    :stop,
                    "[%d/%d, %.$(digits)f%%] : Time = %.2e : wall = %s",
                    stop,
                    num_steps,
                    percent,
                    time,
                    format_time(wall_time),
                )
            else
                norma_logf(0, :stop, "[%d/%d, %.$(digits)f%%] : Time = %.2e", stop, num_steps, percent, time)
            end
        end
    end
    if is_exodus_step
        norma_log(0, :output, "Exodus II Database for $name [EXO]")
        write_stop_exodus(sim, sim.model)
    end
    if is_csv_step
        norma_log(0, :output, "Comma Separated Values for $name [CSV]")
        write_stop_csv(sim, sim.model)
        if haskey(params, "CSV write sidesets") == true
            write_sideset_stop_csv(sim, sim.model)
        end
    end
    write_matrix_output(sim)
    return nothing
end

function write_stop(sim::MultiDomainSimulation; wall_time::Float64=0.0)
    stop = sim.controller.stop
    num_steps = sim.controller.num_stops - 1
    time = sim.controller.time
    percent = 100 * stop / num_steps
    digits = max(0, Int64(ceil(log10(num_steps))) - 2)
    if wall_time > 0.01
        norma_logf(
            0,
            :stop,
            "[%d/%d, %.$(digits)f%%] : Time = %.2e : wall = %s",
            stop,
            num_steps,
            percent,
            time,
            format_time(wall_time),
        )
    else
        norma_logf(0, :stop, "[%d/%d, %.$(digits)f%%] : Time = %.2e", stop, num_steps, percent, time)
    end
    for subsim in sim.subsims
        write_stop(subsim)
    end
    if get(sim.params, "energy output", false) == true
        write_energy_csv(sim)
    end
end

function write_stop_csv(sim::SingleDomainSimulation, model::SolidMechanics)
    stop = sim.controller.stop
    integrator = sim.integrator
    index_string = "-" * string(stop; pad=4)
    prefix = sim.name * "-"
    if stop == 0
        refe_filename = prefix * "refe" * ".csv"
        writedlm_nodal_array(refe_filename, model.reference)
    end
    free_dofs_filename = prefix * "free-dofs" * index_string * ".csv"
    writedlm(free_dofs_filename, model.free_dofs)
    curr_filename = prefix * "curr" * index_string * ".csv"
    writedlm_nodal_array(curr_filename, model.reference .+ model.displacement)
    disp_filename = prefix * "disp" * index_string * ".csv"
    writedlm_nodal_array(disp_filename, model.displacement)
    time_filename = prefix * "time" * index_string * ".csv"
    writedlm(time_filename, integrator.time, '\n')
    potential_filename = prefix * "potential" * index_string * ".csv"
    writedlm(potential_filename, integrator.stored_energy, '\n')
    # Applied loads are different from the internal-force sideset output.
    # Export full nodal vectors in the same ordering as disp/velo/acce.
    if any(bc -> bc isa SolidMechanicsNonOverlapSchwarzBoundaryCondition &&
                 bc.constrained && !bc.is_dirichlet, model.boundary_conditions)
        applied = zeros(length(model.displacement))
        for bc in model.boundary_conditions
            bc isa SolidMechanicsNonOverlapSchwarzBoundaryCondition &&
                bc.constrained && !bc.is_dirichlet || continue
            dofs = interface_dofs(bc)
            length(bc.transferred_force) == length(dofs) ||
                norma_abort("Missing applied Neumann force at CSV output")
            applied[dofs] .+= bc.transferred_force
        end
        writedlm_nodal_array(prefix * "applied-neumann-force" * index_string * ".csv",
                             reshape(applied, 3, :))
    end
    if is_dynamic(integrator) == true
        velo_filename = prefix * "velo" * index_string * ".csv"
        writedlm_nodal_array(velo_filename, model.velocity)
        acce_filename = prefix * "acce" * index_string * ".csv"
        writedlm_nodal_array(acce_filename, model.acceleration)
        kinetic_filename = prefix * "kinetic" * index_string * ".csv"
        writedlm(kinetic_filename, integrator.kinetic_energy, '\n')
        total_filename = prefix * "total-energy" * index_string * ".csv"
        writedlm(total_filename, integrator.stored_energy + integrator.kinetic_energy, '\n')
    end
    return nothing
end

function write_sideset_stop_csv(sim::SingleDomainSimulation, model::SolidMechanics)
    stop = sim.controller.stop
    index_string = "-" * string(stop; pad=4)
    prefix = sim.name * "-"
    for bc in model.boundary_conditions
        if bc isa SolidMechanicsDirichletBoundaryCondition
            node_set_name = bc.name
            offset_name = ("x", "y", "z")[bc.offset]
            curr_filename = prefix * node_set_name * "-" * offset_name * "-curr" * index_string * ".csv"
            disp_filename = prefix * node_set_name * "-" * offset_name * "-disp" * index_string * ".csv"
            velo_filename = prefix * node_set_name * "-" * offset_name * "-velo" * index_string * ".csv"
            acce_filename = prefix * node_set_name * "-" * offset_name * "-acce" * index_string * ".csv"
            writedlm(
                curr_filename,
                model.reference[bc.offset, bc.node_set_node_indices] +
                model.displacement[bc.offset, bc.node_set_node_indices],
            )
            writedlm(velo_filename, model.velocity[bc.offset, bc.node_set_node_indices])
            writedlm(acce_filename, model.acceleration[bc.offset, bc.node_set_node_indices])
            writedlm(disp_filename, model.displacement[bc.offset, bc.node_set_node_indices])
        elseif bc isa SolidMechanicsCouplingSchwarzBoundaryCondition
            # Every coupling Schwarz BC (overlap/non-overlap, Dirichlet/Robin)
            # exposes name and side_set_node_indices; the force block below is
            # specific to the non-overlap DN variant.
            side_set_name = bc.name
            curr_filename = prefix * side_set_name * "-curr" * index_string * ".csv"
            disp_filename = prefix * side_set_name * "-disp" * index_string * ".csv"
            velo_filename = prefix * side_set_name * "-velo" * index_string * ".csv"
            acce_filename = prefix * side_set_name * "-acce" * index_string * ".csv"
            unique_indices = unique(bc.side_set_node_indices)
            writedlm_nodal_array(
                curr_filename, model.reference[:, unique_indices] .+ model.displacement[:, unique_indices]
            )
            writedlm_nodal_array(velo_filename, model.velocity[:, unique_indices])
            writedlm_nodal_array(acce_filename, model.acceleration[:, unique_indices])
            writedlm_nodal_array(disp_filename, model.displacement[:, unique_indices])
            if bc isa SolidMechanicsNonOverlapSchwarzBoundaryCondition
                force_filename = prefix * side_set_name * "-force" * index_string * ".csv"
                # See schwarz.get_dst_force() for this
                # Will get projected with Neumann projector onto destination simulation boundary
                force_global = model.internal_force
                force = extract_local_vector(bc, force_global, 3)
                num_nodes = length(bc.global_from_local_map)
                force_out = reshape(force, (3, num_nodes))
                writedlm_nodal_array(force_filename, force_out)
            end
        end
    end
    return nothing
end

function write_stop_exodus(sim::SingleDomainSimulation, model::SolidMechanics)
    params = sim.params
    integrator = sim.integrator
    # A run that continues a sequence of files writes its times after those
    # of the file before it (see run_adaptive).
    time = sim.controller.time + get(params, "exodus_time_offset", 0.0)
    output_mesh = params["output_mesh"]
    # Increment the per-file frame counter and use it as the Exodus time_index.
    # This ensures sequential writes (1, 2, 3, …) even when the global
    # controller stop is offset (e.g. after a mid-run subsim swap).
    params["exodus_frame"] = params["exodus_frame"] + 1
    time_index = params["exodus_frame"]
    Exodus.write_time(output_mesh, time_index, time)

    displacement = model.displacement
    refe_x = model.reference[1, :] + model.displacement[1, :]
    refe_y = model.reference[2, :] + model.displacement[2, :]
    refe_z = model.reference[3, :] + model.displacement[3, :]
    Exodus.write_values(output_mesh, NodalVariable, time_index, "refe_x", refe_x)
    Exodus.write_values(output_mesh, NodalVariable, time_index, "refe_y", refe_y)
    Exodus.write_values(output_mesh, NodalVariable, time_index, "refe_z", refe_z)
    disp_x = displacement[1, :]
    disp_y = displacement[2, :]
    disp_z = displacement[3, :]
    Exodus.write_values(output_mesh, NodalVariable, time_index, "disp_x", disp_x)
    Exodus.write_values(output_mesh, NodalVariable, time_index, "disp_y", disp_y)
    Exodus.write_values(output_mesh, NodalVariable, time_index, "disp_z", disp_z)
    if periodic_boundary_condition(model) !== nothing
        F = periodic_deformation_gradient(model)
        P = periodic_stress(model)
        averages = vcat([F[c] for (_, c) in PERIODIC_COMPONENTS], [P[c] for (_, c) in PERIODIC_COMPONENTS])
        Exodus.write_values(output_mesh, GlobalVariable, time_index, averages)
    end
    # Energetic mesh smoothing size field, sampled at each node's current
    # position X = reference + displacement (see initialize_writing).
    if model isa SolidMechanics && model.mesh_smoothing == true && model.size_field !== nothing
        size_vals = [model.size_field((time, refe_x[n], refe_y[n], refe_z[n])) for n in 1:length(refe_x)]
        Exodus.write_values(output_mesh, NodalVariable, time_index, "size", size_vals)
    end
    if model isa SolidMechanics && model.mesh_smoothing == true && model.metric_field !== nothing
        positions = Matrix{Float64}(vcat(refe_x', refe_y', refe_z'))
        sizes, rotation = nodal_metric_output(model, positions, time)
        for i in 1:3
            Exodus.write_values(output_mesh, NodalVariable, time_index, "size_$i", sizes[i, :])
        end
        if rotation !== nothing
            for i in 1:3
                Exodus.write_values(output_mesh, NodalVariable, time_index, "rotation_$i", rotation[i, :])
            end
        end
        metric, target = nodal_metric_tensors(model, positions, time)
        for (i, name) in enumerate(METRIC_TENSOR_NAMES)
            Exodus.write_values(output_mesh, NodalVariable, time_index, name, metric[i, :])
        end
        for (i, name) in enumerate(TARGET_TENSOR_NAMES)
            Exodus.write_values(output_mesh, NodalVariable, time_index, name, target[i, :])
        end
    end
    if is_dynamic(integrator) == true
        velocity = model.velocity
        velo_x = velocity[1, :]
        velo_y = velocity[2, :]
        velo_z = velocity[3, :]
        Exodus.write_values(output_mesh, NodalVariable, time_index, "velo_x", velo_x)
        Exodus.write_values(output_mesh, NodalVariable, time_index, "velo_y", velo_y)
        Exodus.write_values(output_mesh, NodalVariable, time_index, "velo_z", velo_z)
        acceleration = model.acceleration
        acce_x = acceleration[1, :]
        acce_y = acceleration[2, :]
        acce_z = acceleration[3, :]
        Exodus.write_values(output_mesh, NodalVariable, time_index, "acce_x", acce_x)
        Exodus.write_values(output_mesh, NodalVariable, time_index, "acce_y", acce_y)
        Exodus.write_values(output_mesh, NodalVariable, time_index, "acce_z", acce_z)
    end
    if !(model.recovery_data isa NoRecovery)
        if model.recovery_data isa BothRecovery
            if size(model.lumped_recovered_stress, 1) > 0
                recover_stress!(model)
                nodal_sigma_c = model.consistent_recovered_stress
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xx_cons_n", nodal_sigma_c[1, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_yy_cons_n", nodal_sigma_c[2, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_zz_cons_n", nodal_sigma_c[3, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_yz_cons_n", nodal_sigma_c[4, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xz_cons_n", nodal_sigma_c[5, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xy_cons_n", nodal_sigma_c[6, :])
                nodal_sigma_l = model.lumped_recovered_stress
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xx_lump_n", nodal_sigma_l[1, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_yy_lump_n", nodal_sigma_l[2, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_zz_lump_n", nodal_sigma_l[3, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_yz_lump_n", nodal_sigma_l[4, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xz_lump_n", nodal_sigma_l[5, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xy_lump_n", nodal_sigma_l[6, :])
            end
            if size(model.lumped_recovered_von_mises, 1) > 0
                recover_von_mises_stress!(model)
                Exodus.write_values(
                    output_mesh,
                    NodalVariable,
                    time_index,
                    "von_mises_stress_cons_n",
                    model.consistent_recovered_von_mises[1, :],
                )
                Exodus.write_values(
                    output_mesh,
                    NodalVariable,
                    time_index,
                    "von_mises_stress_lump_n",
                    model.lumped_recovered_von_mises[1, :],
                )
            end
            if size(model.lumped_recovered_F, 1) > 0
                recover_deformation_gradient!(model)
                nodal_F_c = model.consistent_recovered_F
                nodal_F_l = model.lumped_recovered_F
                for (c, comp) in enumerate(("F_xx", "F_yx", "F_zx", "F_xy", "F_yy", "F_zy", "F_xz", "F_yz", "F_zz"))
                    Exodus.write_values(output_mesh, NodalVariable, time_index, comp * "_cons_n", nodal_F_c[c, :])
                    Exodus.write_values(output_mesh, NodalVariable, time_index, comp * "_lump_n", nodal_F_l[c, :])
                end
            end
            if size(model.lumped_recovered_internal_variables, 1) > 0
                iv_names = collect_internal_variable_names(model.materials)
                recover_internal_variables!(model, iv_names)
                nodal_iv_c = model.consistent_recovered_internal_variables
                nodal_iv_l = model.lumped_recovered_internal_variables
                for (k, name) in enumerate(iv_names)
                    Exodus.write_values(output_mesh, NodalVariable, time_index, name * "_cons_n", nodal_iv_c[k, :])
                    Exodus.write_values(output_mesh, NodalVariable, time_index, name * "_lump_n", nodal_iv_l[k, :])
                end
            end
        else
            if size(model.recovered_stress, 1) > 0
                recover_stress!(model)
                nodal_sigma = model.recovered_stress
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xx_n", nodal_sigma[1, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_yy_n", nodal_sigma[2, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_zz_n", nodal_sigma[3, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_yz_n", nodal_sigma[4, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xz_n", nodal_sigma[5, :])
                Exodus.write_values(output_mesh, NodalVariable, time_index, "sigma_xy_n", nodal_sigma[6, :])
            end
            if size(model.recovered_von_mises, 1) > 0
                recover_von_mises_stress!(model)
                Exodus.write_values(
                    output_mesh, NodalVariable, time_index, "von_mises_stress_n", model.recovered_von_mises[1, :]
                )
            end
            if size(model.recovered_F, 1) > 0
                recover_deformation_gradient!(model)
                nodal_F = model.recovered_F
                for (c, name) in enumerate((
                    "F_xx_n", "F_yx_n", "F_zx_n", "F_xy_n", "F_yy_n", "F_zy_n", "F_xz_n", "F_yz_n", "F_zz_n"
                ),)
                    Exodus.write_values(output_mesh, NodalVariable, time_index, name, nodal_F[c, :])
                end
            end
            if size(model.recovered_internal_variables, 1) > 0
                iv_names = collect_internal_variable_names(model.materials)
                recover_internal_variables!(model, iv_names)
                nodal_iv = model.recovered_internal_variables
                for (k, name) in enumerate(iv_names)
                    Exodus.write_values(output_mesh, NodalVariable, time_index, name * "_n", nodal_iv[k, :])
                end
            end
        end
    end
    stress = model.stress
    stored_energy = model.stored_energy
    state = model.state
    all_iv_names = collect_internal_variable_names(model.materials)
    blocks = Exodus.read_sets(output_mesh, Block)
    for (block_index, (block, block_stress, block_stored_energy, block_state)) in
        enumerate(zip(blocks, stress, stored_energy, state))
        block_id = block.id
        element_type_string, num_block_elements, _, _, _, _ = Exodus.read_block_parameters(output_mesh, block_id)
        element_type = element_type_from_string(element_type_string)
        num_points = model.num_int_pts[block_index]
        stress_xx = zeros(num_block_elements, num_points)
        stress_yy = zeros(num_block_elements, num_points)
        stress_zz = zeros(num_block_elements, num_points)
        stress_yz = zeros(num_block_elements, num_points)
        stress_xz = zeros(num_block_elements, num_points)
        stress_xy = zeros(num_block_elements, num_points)
        von_mises = zeros(num_block_elements, num_points)
        for block_element_index in 1:num_block_elements
            element_stress = block_stress[block_element_index]
            for point in 1:num_points
                point_stress = element_stress[point]
                stress_xx[block_element_index, point] = point_stress[1]
                stress_yy[block_element_index, point] = point_stress[2]
                stress_zz[block_element_index, point] = point_stress[3]
                stress_yz[block_element_index, point] = point_stress[4]
                stress_xz[block_element_index, point] = point_stress[5]
                stress_xy[block_element_index, point] = point_stress[6]
                von_mises[block_element_index, point] = von_mises_from_voigt(point_stress)
            end
        end
        mat_iv_names = isempty(all_iv_names) ? String[] : internal_variable_names(model.materials[block_index])
        for point in 1:num_points
            ip_str = "_" * string(point)
            Exodus.write_values(
                output_mesh, ElementVariable, time_index, Int64(block_id), "stress_xx" * ip_str, stress_xx[:, point]
            )
            Exodus.write_values(
                output_mesh, ElementVariable, time_index, Int64(block_id), "stress_yy" * ip_str, stress_yy[:, point]
            )
            Exodus.write_values(
                output_mesh, ElementVariable, time_index, Int64(block_id), "stress_zz" * ip_str, stress_zz[:, point]
            )
            Exodus.write_values(
                output_mesh, ElementVariable, time_index, Int64(block_id), "stress_yz" * ip_str, stress_yz[:, point]
            )
            Exodus.write_values(
                output_mesh, ElementVariable, time_index, Int64(block_id), "stress_xz" * ip_str, stress_xz[:, point]
            )
            Exodus.write_values(
                output_mesh, ElementVariable, time_index, Int64(block_id), "stress_xy" * ip_str, stress_xy[:, point]
            )
            Exodus.write_values(
                output_mesh,
                ElementVariable,
                time_index,
                Int64(block_id),
                "von_mises_stress" * ip_str,
                von_mises[:, point],
            )
            for iv_name in all_iv_names
                iv_idx = findfirst(==(iv_name), mat_iv_names)
                if iv_idx !== nothing
                    values = [block_state[elem][point][iv_idx] for elem in 1:num_block_elements]
                else
                    values = zeros(num_block_elements)
                end
                Exodus.write_values(output_mesh, ElementVariable, time_index, Int64(block_id), iv_name * ip_str, values)
            end
        end
        Exodus.write_values(
            output_mesh, ElementVariable, time_index, Int64(block_id), "stored_energy", block_stored_energy
        )
        if model isa SolidMechanics && model.mesh_smoothing == true
            Exodus.write_values(
                output_mesh,
                ElementVariable,
                time_index,
                Int64(block_id),
                "energy_density",
                block_stored_energy ./ ideal_volumes(model, block_index),
            )
        end
    end
    return nothing
end

include("opinf/opinf_io.jl")

using NPZ
using ZipFile
function _write_npz_array!(archive::ZipFile.Writer, name::String, value)
    file = ZipFile.addfile(archive, name * ".npy"; method=ZipFile.Deflate)
    try
        NPZ.npzwritearray(file, value)
    finally
        close(file)
    end
    return nothing
end

# SciPy's sparse NPZ schema stores `format` as a zero-dimensional NumPy byte
# string (dtype `|S3` for "csc"). NPZ.jl supports numeric and boolean arrays,
# but not fixed-width byte strings, so write this one small NPY member directly.
function _write_npz_ascii_scalar!(archive::ZipFile.Writer, name::String, value::String)
    bytes = Vector{UInt8}(codeunits(value))
    file = ZipFile.addfile(archive, name * ".npy"; method=ZipFile.Deflate)
    try
        write(file, UInt8[0x93, 'N', 'U', 'M', 'P', 'Y'])
        write(file, UInt8[1, 0])
        header = "{'descr': '|S$(length(bytes))', 'fortran_order': False, 'shape': (), }"
        # NPY v1 requires the complete header (magic through newline) to end on
        # a 64-byte boundary. The prefix is 6-byte magic + 2-byte version +
        # 2-byte little-endian header length.
        padding = mod(-(10 + ncodeunits(header) + 1), 64)
        header = header * repeat(" ", padding) * "\n"
        write(file, htol(UInt16(ncodeunits(header))))
        write(file, header)
        write(file, bytes)
    finally
        close(file)
    end
    return nothing
end

function _mass_matrix_filename(value)
    value isa AbstractString || norma_abort("`mass matrix file` must be a file name.")
    filename = String(value)
    lowercase(splitext(filename)[2]) == ".npz" || norma_abort(
        "`mass matrix file` must use the `.npz` extension (got '$filename').",
    )
    return filename
end

"""
Write the initialized mass matrix as a DEFLATE-compressed, SciPy-compatible
sparse CSC `.npz` archive.

Implicit dynamics uses the consistent mass matrix assembled on `model.mass`.
Explicit dynamics uses the lumped mass vector, represented as a diagonal CSC
matrix so both integrator families share one output format.
"""
function write_mass_matrix(sim::SingleDomainSimulation)
    filename_value = get(sim.params, "mass matrix file", nothing)
    filename_value === nothing && return nothing
    filename = _mass_matrix_filename(filename_value)

    model = get_fom_model(sim)
    mass_matrix = if !isempty(model.mass)
        model.mass
    elseif !isempty(model.lumped_mass)
        spdiagm(0 => model.lumped_mass)
    else
        norma_abort(
            "Cannot write `mass matrix file` for a simulation whose time integrator " *
            "does not assemble a mass matrix. Use a dynamic time integrator.",
        )
    end

    archive = ZipFile.Writer(filename)
    try
        _write_npz_array!(archive, "data", mass_matrix.nzval)
        _write_npz_array!(archive, "indices", Int64.(mass_matrix.rowval .- 1))
        _write_npz_array!(archive, "indptr", Int64.(mass_matrix.colptr .- 1))
        _write_npz_array!(archive, "shape", Int64[size(mass_matrix, 1), size(mass_matrix, 2)])
        _write_npz_ascii_scalar!(archive, "format", "csc")
    finally
        close(archive)
    end
    norma_log(0, :output, "Mass matrix: $(filename)")
    return nothing
end

