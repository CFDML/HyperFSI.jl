"Smallest number of steps n with n·Δt ≥ end_time (tolerant to round-off in end_time/Δt)."
steps_to_reach(end_time::Real, Δt::Real) = max(1, ceil(Int, end_time / Δt - 1e-9))

"""
    Thermstep(; kwargs...) for thermal_timestep.
"""
mutable struct Thermstep <: Peridynamics.AbstractTimeSolver
    end_time::Float64
    n_steps::Int
    Δt::Float64
    safety_factor::Float64

    function Thermstep(; time::Real=-1, steps::Int=-1, stepsize::Real=-1, safety_factor::Real=0.7)
        if time < 0 && steps < 0
            msg = "specify either time or number of steps!"
            throw(ArgumentError(msg))
        end
        if !(0 < safety_factor < 1)
            msg = "wrong safety factor specified! condition: 0 < safety_factor < 1"
            throw(ArgumentError(msg))
        end
        if stepsize > 0
            @warn "stepsize specified! Please be sure that the CFD-condition holds!"
        end          
        new(time, steps, stepsize, safety_factor)
    end
end

function Base.show(io::IO, @nospecialize(vv::Thermstep))
    print(io, typeof(vv))
    fields = Vector{Symbol}()
    for field in fieldnames(typeof(vv))
        value = Peridynamics.getfield(vv, field)
        if value > 0
            push!(fields, field)
        end
    end
    print(io, Peridynamics.msg_fields_in_brackets(vv, Tuple(fields)))
    return nothing
end

function Base.show(io::IO, ::MIME"text/plain", @nospecialize(vv::Thermstep))
    if get(io, :compact, false)
        show(io, vv)
    else
        println(io, typeof(vv), ":")
        fields = Vector{Symbol}()
        for field in fieldnames(typeof(vv))
            value = Peridynamics.getfield(vv, field)
            if value > 0
                push!(fields, field)
            end
        end
        print(io, Peridynamics.msg_fields(vv, Tuple(fields)))
    end
    return nothing
end

function Peridynamics.init_time_solver!(vv::Thermstep, dh::Peridynamics.AbstractDataHandler)
    return Peridynamics.init_time_solver!(vv, dh, modify_t(dh))
end

function Peridynamics.init_time_solver!(vv::Thermstep, dh::Peridynamics.AbstractDataHandler,
                                        t_factors::Vector{Vector{Float64}})
    Δt_stable = calc_stable_timestep_th(dh, vv.safety_factor, t_factors)
    if vv.Δt < 0
        vv.Δt = Δt_stable
    else
        vv.Δt = min(Δt_stable, vv.Δt)
    end
    if vv.end_time < 0
        vv.end_time = vv.n_steps * vv.Δt
    elseif vv.n_steps < 0
        vv.n_steps = steps_to_reach(vv.end_time, vv.Δt)
    elseif vv.n_steps >= 0
        if vv.Δt > vv.end_time / vv.n_steps
            vv.Δt =  vv.end_time / vv.n_steps
        else
            vv.n_steps = steps_to_reach(vv.end_time, vv.Δt)
        end
    end
    Thermstep_check(vv)
    return nothing
end

function Thermstep_check(vv::Thermstep)
    if vv.end_time < 0
        error("`end_time` of Thermstep smaller than zero!\n")
    end
    if vv.n_steps < 0
        error("`n_steps` of Thermstep smaller than zero!\n")
    end
    if vv.Δt < 0
        error("`Δt` of Thermstep smaller than zero!\n")
    end
    return nothing
end

# stable Δt of the explicit thermal update; the bond-wise surface-correction factors
# (t_factors, one vector per chunk) scale the micro-conductivity of each bond.
# Without factors (t_factors = nothing) the uncorrected bonds are used.
function calc_stable_timestep_th(dh::Peridynamics.AbstractDataHandler, safety_factor::Float64,
                                 t_factors = nothing)
    throw(MethodError(calc_stable_timestep_th, (dh, safety_factor, t_factors)))
end

function calc_stable_timestep_th(dh::Peridynamics.ThreadsBodyDataHandler, safety_factor::Float64,
                                 t_factors = nothing)
    Δt = zeros(length(dh.chunks))
    @threads :static for chunk_id in eachindex(dh.chunks)
        fac = isnothing(t_factors) ? nothing : t_factors[chunk_id]
        Δt[chunk_id] = calc_timestep_th(dh.chunks[chunk_id], fac)
    end
    return minimum(Δt) * safety_factor
end

function calc_stable_timestep_th(dh::Peridynamics.MPIBodyDataHandler, safety_factor::Float64,
                                 t_factors = nothing)
    fac = isnothing(t_factors) ? nothing : only(t_factors)
    _Δt = calc_timestep_th(dh.chunk, fac)
    Δt = MPI.Allreduce(_Δt, MPI.MIN, mpi_comm())
    return Δt * safety_factor
end

function calc_timestep_th(b::Peridynamics.AbstractBodyChunk, fac = nothing)
    isempty(Peridynamics.each_point_idx(b)) && return Inf
    Δt = fill(Inf, length(Peridynamics.each_point_idx(b.system.chunk_handler)))
    for point_id in Peridynamics.each_point_idx(b.system.chunk_handler)
        pp = Peridynamics.get_params(b, point_id)
        Δt[point_id] = calc_timestep_point_th(b.system, pp, point_id, fac)
    end
    return minimum(Δt)
end

# stable time step of thermal calculation (forward Euler: ρ c_v / Σ_j k_p f_ij V_j / ξ)
function calc_timestep_point_th(bd::Peridynamics.BondSystem, params::Peridynamics.AbstractPointParameters,
                                point_id::Int, fac = nothing)
    dtsum = 0.0
    for bond_id in Peridynamics.each_bond_idx(bd, point_id)
        bond = bd.bonds[bond_id]
        f = isnothing(fac) ? 1.0 : fac[bond_id]
        dtsum += bd.volume[bond.neighbor] * params.kp * f / bond.length
    end
    dtsum <= 0.0 && return Inf
    return  params.rho * params.cv / dtsum
end

function solve_therm_struct!(dh::Peridynamics.AbstractDataHandler, job::Job,
                             t_factors::Vector{Vector{Float64}} = modify_t(dh))
    options = job.options
    Δt = job.time_solver.Δt

    conv, radi = find_sec_bcs_points(dh)    
    
    if mpi_isroot()
        pro = Progress(job.time_solver.n_steps; dt=1, desc="solve...", color=:normal, barlen=20,
                 enabled=Peridynamics.progress_bars())    
    end

    for n in 1:job.time_solver.n_steps
        thermstep_pd!(dh, options, Δt, n, t_factors, conv, radi)
        mpi_isroot() && next!(pro)     
    end
    mpi_isroot() && finish!(pro)
    return dh
end

function thermstep_pd!(dh::Peridynamics.AbstractThreadsBodyDataHandler, options::Peridynamics.AbstractJobOptions,
                          Δt::Float64, n::Int, t_factors::Vector{Vector{Float64}},
                          conv::Vector{Vector{Int}}, radi::Vector{Vector{Int}}; t::Float64=n * Δt)
    @threads :static for chunk_id in eachindex(dh.chunks)
        chunk = dh.chunks[chunk_id]
        Peridynamics.apply_boundary_conditions!(chunk, t)
        second_bcs!(chunk, conv[chunk_id], radi[chunk_id])
    end

    @threads :static for chunk_id in eachindex(dh.chunks)
        Peridynamics.exchange_loc_to_halo!(dh, chunk_id)
        calc_pflux!(dh.chunks[chunk_id], t_factors[chunk_id]) 
    end

    @threads :static for chunk_id in eachindex(dh.chunks)
        Peridynamics.exchange_halo_to_loc!(dh, chunk_id)
        chunk = dh.chunks[chunk_id]        
        update_temperature!(chunk, Δt)
        Peridynamics.apply_boundary_conditions!(chunk, t)
        Peridynamics.export_results(dh, options, chunk_id, n, t)
    end
    return nothing
end

function Peridynamics.req_point_data_fields_timesolver(::Type{<:Thermstep})
    fields = (:position, :temperature, :pflux, :hsource)
    return fields
end

function Peridynamics.req_bond_data_fields_timesolver(::Type{<:Thermstep})
    return ()
end

function Peridynamics.req_data_fields_timesolver(::Type{<:Thermstep})
    return ()
end

function Peridynamics.log_timesolver(options::Peridynamics.AbstractJobOptions, vv::Thermstep)
    msg = "VELOCITY VERLET TIME SOLVER\n"
    msg *= Peridynamics.msg_qty("number of time steps", vv.n_steps)
    msg *= Peridynamics.msg_qty("time step size", vv.Δt)
    msg *= Peridynamics.msg_qty("time step safety factor", vv.safety_factor)
    msg *= Peridynamics.msg_qty("simulation time", vv.end_time)
    Peridynamics.log_it(options, msg)
    return nothing
end

