# Multirate partitioned coupling. The thermal window and the CFD substep
# are physical times. Dualstep's ADR iterations are internal to the solid.
function submit_staggered(job::FSI_job, bcst::Bcstruct, geo::Post2D; output, output_vars, ref)
    options = job.options
    solid = job.s_time_solver
    simulation_duration = @elapsed begin
        logo_init_logs(options)
        flow_log_spatial_setup(options, job.flow_setup)
        Peridynamics.log_spatial_setup(options, job.spatial_setup)
        Peridynamics.log_create_data_handler_start()
        dh = Peridynamics.threads_data_handler(job.spatial_setup, solid, nthreads())
        init_flow_time_solver!(job.f_time_solver)
        if solid isa Dualstep
            t_factors, m_factors = modify_tm(dh)
            if solid.Δt > 0
                solid.Δt = min(solid.Δt, calc_stable_timestep_th(dh, solid.safety_factor, t_factors))
            end
        else
            t_factors, m_factors = modify_t(dh), nothing
        end
        Peridynamics.init_time_solver!(solid, dh, t_factors)
        Peridynamics.initialize!(dh, solid)
        if solid isa Dualstep
            adr = Peridynamics.DynamicRelaxation(steps=solid.ADRn_steps, damping_factor=solid.Λ)
            Peridynamics.init_density_matrix!(dh, adr)
        end
        Peridynamics.log_create_data_handler_end()
        Peridynamics.log_data_handler(options, dh)
        solve_staggered!(dh, job, geo, bcst, t_factors, m_factors; output, output_vars, ref)
    end
    Peridynamics.log_simulation_duration(options, simulation_duration)
    return dh
end

function solve_staggered!(dh, job, geo, bcst, t_factors, m_factors; output, output_vars, ref)
    ks, options = job.flow_setup, job.options
    ps = ks.ps
    solid, flow = job.s_time_solver, job.f_time_solver
    mechanical = solid isa Dualstep
    end_time = min(solid.end_time, flow.end_time)
    for value in (end_time, solid.Δt, flow.Δt)
        isfinite(value) && value > 0 || throw(ArgumentError("staggered coupling requires finite positive times"))
    end
    sys_n = steps_to_reach(end_time, solid.Δt)
    mode = mechanical ? "StaggeredTM" : "StaggeredT"
    msg = "$mode: fluid step = $(flow.Δt), thermal step = $(solid.Δt), end time = $end_time\n"
    Peridynamics.log_it(options, msg)
    ctr, a1face, a2face = init_fvm(ks; structarray=true)
    if isnothing(ref)
        ref = ReferenceVariables(; length=1.0, temperature=1.0, velocity=1.0, density=1.0, pressure=1.0)
    end
    for chunk in dh.chunks
        Peridynamics.apply_boundary_conditions!(chunk, 0.0)
    end
    pd_out = merge_chunk(dh)
    new_pos, new_bc_edge = mechanical ? update_pos(geo.pos, geo.bc_edge, pd_out) : (geo.pos, geo.bc_edge)
    ib = IBM2D(ps, new_pos, new_bc_edge, ref)
    reference_temperature = similar(pd_out, size(pd_out, 2))
    for chunk in dh.chunks, (i, point) in enumerate(chunk.system.chunk_handler.loc_points)
        reference_temperature[point] = Peridynamics.get_params(chunk, i).rft
    end
    temperature = pd_out[7, :] + reference_temperature
    conv, radi = find_sec_bcs_points(dh)
    hsource_bc, pressure = bcst.hsource, bcst.pressure
    instantaneous_heat = similar(hsource_bc)
    pro = Progress(sys_n; dt=1, desc="solve...", enabled=Peridynamics.progress_bars())
    cur_t = 0.0
    fluid_steps = 0
    for n in 1:sys_n
        window_start = cur_t
        cur_t = n == sys_n ? end_time : n * solid.Δt
        Δt = cur_t - window_start
        fill!(hsource_bc, 0.0)
        elapsed = 0.0
        n_substeps = steps_to_reach(Δt, flow.Δt)
        for k in 1:n_substeps
            next_time = k == n_substeps ? Δt : k * flow.Δt
            dtf = next_time - elapsed
            elapsed = next_time
            fluid_steps += 1
            update_ghost!(ctr, ps, ks.gas, ib, temperature)
            ibm_step!(ks, ib, ctr, a1face, a2face, fluid_steps, dtf / ref.time, options; write_output=false)
            update_hsource_on_edge!(ps, ctr, new_pos, geo.area, temperature, instantaneous_heat, ib)
            @. hsource_bc += dtf * instantaneous_heat
        end
        hsource_bc ./= Δt
        if mechanical
            # The equilibrium load is sampled at the end of the thermal window.
            update_pressure_on_edge!(ps, ctr, new_pos, geo.area, pressure, ib)
            adr_converged = thermomech_dualstep_pd!(dh, options, Δt, n, t_factors, m_factors,
                                                    conv, radi, solid; t=cur_t, previous_positions=new_pos)
        else
            thermstep_pd!(dh, options, Δt, n, t_factors, conv, radi; t=cur_t)
        end
        pd_out = merge_chunk(dh)
        temperature = pd_out[7, :] + reference_temperature
        if mechanical
            new_pos, new_bc_edge = update_pos(geo.pos, geo.bc_edge, pd_out)
            ib = IBM2D(ps, new_pos, new_bc_edge, ref)
        end
        export_fluid(ps, ctr, options, n, Δt; time=cur_t)
        output_to_main!(Base.@locals, options, n, output, output_vars)
        next!(pro)
    end
    finish!(pro)
    return nothing
end
