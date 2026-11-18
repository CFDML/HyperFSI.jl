# Surface-effect correction (energy method) for the bond-based thermal / thermomechanical models.
# The bond-wise factors are computed once when a job is submitted (modify_t / modify_tm),
# used by the time solvers to determine the stable time step, and passed to the
# interaction kernels (heat flux and force density) at every step.
#   modify_t(dh)  -> t_factors                 (pure thermal diffusion)
#   modify_m(dh)  -> m_factors                 (pure mechanics)
#   modify_tm(dh) -> (t_factors, m_factors)    (thermomechanics; bonds touching point sets
#                    whose name contains "fix" get t_factor = 0, bonds touching sets whose
#                    name contains "tem" get m_factor = 0)
    const _M_SCALE = 1.001
    const _M_EPS2  = (_M_SCALE - 1.0)^2
    const _T_SCALE = 0.001      
    const _T_EPS2  = _T_SCALE^2    
    const _T_HALF  = 0.5         

    @inline _surf_prefactor(nu::Float64) = abs(nu - 1/3) < 1e-9 ? (9/16) : (3/5)

    @inline get_bc(paramsetup::Peridynamics.AbstractPointParameters, i::Int, j::Int) = paramsetup.bc

    @inline function get_bc(paramsetup::Peridynamics.ParameterHandler, i::Int, j::Int)
        pi = Peridynamics.get_params(paramsetup, i)
        pj = Peridynamics.get_params(paramsetup, j)
        return 0.5 * (pi.bc + pj.bc)
    end

    @inline get_E_nu(paramsetup::Peridynamics.AbstractPointParameters, i::Int) =
        (paramsetup.E, paramsetup.nu)

    @inline function get_E_nu(paramsetup::Peridynamics.ParameterHandler, i::Int)
        p = Peridynamics.get_params(paramsetup, i)
        return p.E, p.nu
    end

    @inline get_kp(paramsetup::Peridynamics.AbstractPointParameters, i::Int, j::Int) =
        paramsetup.kp

    @inline function get_kp(paramsetup::Peridynamics.ParameterHandler, i::Int, j::Int)
        pi = Peridynamics.get_params(paramsetup, i)
        pj = Peridynamics.get_params(paramsetup, j)
        return 2 * pi.kp * pj.kp / (pi.kp + pj.kp) 
    end

    @inline get_kc(paramsetup::Peridynamics.AbstractPointParameters, i::Int) =
        paramsetup.kc

    @inline function get_kc(paramsetup::Peridynamics.ParameterHandler, i::Int)
        p = Peridynamics.get_params(paramsetup, i)
        return p.kc
    end

# mechanical correction factor
    function modify_m(dh::Peridynamics.AbstractDataHandler)
        ch_point_m = cal_all_point_pd_m(dh)
        return cal_factor_m(dh, ch_point_m)
    end

    function cal_all_point_pd_m(dh::Peridynamics.AbstractDataHandler)
        n_global = 0
        for chunk in dh.chunks
            point_ids = chunk.system.chunk_handler.point_ids
            !isempty(point_ids) && (n_global = max(n_global, maximum(point_ids)))
        end
        all_point_m = ones(3, n_global)

        @threads :static for chunk_id in eachindex(dh.chunks)
            chunk = dh.chunks[chunk_id]
            system = chunk.system
            paramsetup = chunk.paramsetup
            pos = system.position
            bonds = system.bonds
            bond_ids = system.bond_ids
            vol = system.volume
            active = chunk.storage.bond_active

            n_loc = chunk.system.chunk_handler.n_loc_points

            @inbounds for dm in 1:3
                for i in 1:n_loc
                    Ei, nui = get_E_nu(paramsetup, i)
                    pref = _surf_prefactor(nui)
                    gid = chunk.system.chunk_handler.loc_points[i]

                    xi = pos[1, i]
                    yi = pos[2, i]
                    zi = pos[3, i]

                    pd_me = 0.0
                    for bond_id in bond_ids[i]
                        bond = bonds[bond_id]
                        j = bond.neighbor
                        L = bond.length

                        active[bond_id] || continue

                        dx = pos[1, j] - xi
                        dy = pos[2, j] - yi
                        dz = pos[3, j] - zi

                        if dm == 1
                            dx *= _M_SCALE
                        elseif dm == 2
                            dy *= _M_SCALE
                        else
                            dz *= _M_SCALE
                        end

                        l = sqrt(dx*dx + dy*dy + dz*dz)
                        bc = get_bc(paramsetup, i, j)

                        pd_me += 0.25 * bc * (l - L)^2 / L * vol[j]
                    end
                    cof = pd_me > 0.0 ? (pref * _M_EPS2 * Ei / pd_me) : 1.0
                    all_point_m[dm, gid] = cof
                end
            end
        end

        ch_point_m = Vector{Matrix{Float64}}(undef, dh.n_chunks)
        @threads :static for chunk_id in eachindex(dh.chunks)
            point_ids = dh.chunks[chunk_id].system.chunk_handler.point_ids
            n_points = length(point_ids)
            pm = ones(3, n_points)

            @inbounds for j in eachindex(point_ids)
                gid = point_ids[j]
                pm[1, j] = all_point_m[1, gid]
                pm[2, j] = all_point_m[2, gid]
                pm[3, j] = all_point_m[3, gid]
            end

            ch_point_m[chunk_id] = pm
        end

        return ch_point_m
    end

    # -----------------------------
    # bond-wise correction factor
    # -----------------------------

    function cal_factor_m(dh::Peridynamics.AbstractDataHandler,
                        ch_point_m::Vector{Matrix{Float64}})
        mbd_m = Vector{Vector{Float64}}(undef, dh.n_chunks)

        @threads :static for chunk_id in eachindex(dh.chunks)
            chunk = dh.chunks[chunk_id]
            system = chunk.system
            point_m = ch_point_m[chunk_id]
            pos = system.position
            bonds = system.bonds
            bond_ids = system.bond_ids

            fac = Vector{Float64}(undef, length(bonds))
            n_loc = chunk.system.chunk_handler.n_loc_points

            @inbounds for i in 1:n_loc
                xi = pos[1, i]
                yi = pos[2, i]
                zi = pos[3, i]

                for bond_id in bond_ids[i]
                    bond = bonds[bond_id]
                    j = bond.neighbor
                    L = bond.length

                    nx = (pos[1, j] - xi) / L
                    ny = (pos[2, j] - yi) / L
                    nz = (pos[3, j] - zi) / L

                    scxm = 0.5 * (point_m[1, i] + point_m[1, j])
                    scym = 0.5 * (point_m[2, i] + point_m[2, j])
                    sczm = 0.5 * (point_m[3, i] + point_m[3, j])

                    denom = (nx / scxm)^2 + (ny / scym)^2 + (nz / sczm)^2
                    fac[bond_id] = 1.0 / sqrt(denom)
                end
            end

            mbd_m[chunk_id] = fac
        end

        return mbd_m
    end

# thermal correction factor
    function modify_t(dh::Peridynamics.AbstractDataHandler)
        ch_point_t = cal_all_point_pd_t(dh)
        return cal_factor_t(dh, ch_point_t)
    end

    function cal_all_point_pd_t(dh::Peridynamics.AbstractDataHandler)
        n_global = 0
        for chunk in dh.chunks
            point_ids = chunk.system.chunk_handler.point_ids
            !isempty(point_ids) && (n_global = max(n_global, maximum(point_ids)))
        end
        all_point_t = ones(3, n_global)

        @threads :static for chunk_id in eachindex(dh.chunks)
            chunk = dh.chunks[chunk_id]
            system = chunk.system
            paramsetup = chunk.paramsetup
            pos = system.position
            bonds = system.bonds
            bond_ids = system.bond_ids
            vol = system.volume
            active = chunk.storage.bond_active

            n_loc = chunk.system.chunk_handler.n_loc_points

            @inbounds for dm in 1:3
                for i in 1:n_loc
                    kci = get_kc(paramsetup, i)
                    gid = chunk.system.chunk_handler.loc_points[i]

                    Ti = _T_SCALE * pos[dm, i]

                    pd_te = 0.0
                    for bond_id in bond_ids[i]
                        bond = bonds[bond_id]
                        j = bond.neighbor
                        L = bond.length

                        active[bond_id] || continue

                        Tj = _T_SCALE * pos[dm, j]
                        kp = get_kp(paramsetup, i, j)

                        pd_te += 0.25 * kp * (Tj - Ti)^2 / L * vol[j]
                    end

                    cof = pd_te > 1e-8 ? (_T_HALF * _T_EPS2 * kci / pd_te) : 1.0
                    all_point_t[dm, gid] = cof
                end
            end
        end

        ch_point_t = Vector{Matrix{Float64}}(undef, dh.n_chunks)
        @threads :static for chunk_id in eachindex(dh.chunks)
            point_ids = dh.chunks[chunk_id].system.chunk_handler.point_ids
            n_points = length(point_ids)
            pt = ones(3, n_points)

            @inbounds for j in eachindex(point_ids)
                gid = point_ids[j]
                pt[1, j] = all_point_t[1, gid]
                pt[2, j] = all_point_t[2, gid]
                pt[3, j] = all_point_t[3, gid]
            end

            ch_point_t[chunk_id] = pt
        end

        return ch_point_t
    end

    function cal_factor_t(dh::Peridynamics.AbstractDataHandler,
                        ch_point_t::Vector{Matrix{Float64}})
        mbd_t = Vector{Vector{Float64}}(undef, dh.n_chunks)

        @threads :static for chunk_id in eachindex(dh.chunks)
            chunk = dh.chunks[chunk_id]
            system = chunk.system
            point_t = ch_point_t[chunk_id]
            pos = system.position
            bonds = system.bonds
            bond_ids = system.bond_ids

            fac = Vector{Float64}(undef, length(bonds))
            n_loc = chunk.system.chunk_handler.n_loc_points

            @inbounds for i in 1:n_loc
                xi = pos[1, i]
                yi = pos[2, i]
                zi = pos[3, i]

                for bond_id in bond_ids[i]
                    bond = bonds[bond_id]
                    j = bond.neighbor
                    L = bond.length

                    nx = (pos[1, j] - xi) / L
                    ny = (pos[2, j] - yi) / L
                    nz = (pos[3, j] - zi) / L

                    scxt = 0.5 * (point_t[1, i] + point_t[1, j])
                    scyt = 0.5 * (point_t[2, i] + point_t[2, j])
                    sczt = 0.5 * (point_t[3, i] + point_t[3, j])

                    denom = (nx / scxt)^2 + (ny / scyt)^2 + (nz / sczt)^2
                    fac[bond_id] = 1.0 / sqrt(denom)
                end
            end

            mbd_t[chunk_id] = fac
        end

        return mbd_t
    end

#thermomechanics correction factor
    function modify_tm(dh::Peridynamics.AbstractDataHandler)
        global_is_tem, global_is_fix = build_global_bc_masks(dh)
        ch_point_t, ch_point_m = cal_all_point_pd_tm(dh, global_is_tem, global_is_fix)
        return cal_factor_tm(dh, ch_point_t, ch_point_m, global_is_tem, global_is_fix)
    end

    function build_global_bc_masks(dh::Peridynamics.AbstractDataHandler)
        n_global = 0
        for chunk in dh.chunks
            point_ids = chunk.system.chunk_handler.point_ids
            !isempty(point_ids) && (n_global = max(n_global, maximum(point_ids)))
        end

        global_is_tem = falses(n_global)
        global_is_fix = falses(n_global)

        for chunk in dh.chunks
            chunk_handler = chunk.system.chunk_handler
            n_points = size(chunk.system.position, 2)

            loc_tem = falses(n_points)
            loc_fix = falses(n_points)
            for (key, pset) in chunk.psets
                key_str = string(key)
                contains(key_str, "tem") && (loc_tem[pset] .= true)
                contains(key_str, "fix") && (loc_fix[pset] .= true)
            end

            n_loc = chunk_handler.n_loc_points
            loc_points = chunk_handler.loc_points
            @inbounds for i in 1:n_loc
                gid = loc_points[i]
                loc_tem[i] && (global_is_tem[gid] = true)
                loc_fix[i] && (global_is_fix[gid] = true)
            end
        end

        return global_is_tem, global_is_fix
    end


    @inline function build_bc_masks_from_global(chunk, global_is_tem, global_is_fix)
        chunk_handler = chunk.system.chunk_handler
        point_ids = chunk_handler.point_ids  
        n_points = length(point_ids)

        is_tem = falses(n_points)
        is_fix = falses(n_points)

        @inbounds for i in 1:n_points
            gid = point_ids[i]
            is_tem[i] = global_is_tem[gid]
            is_fix[i] = global_is_fix[gid]
        end

        return is_tem, is_fix
    end

    function cal_all_point_pd_tm(dh::Peridynamics.AbstractDataHandler,
                                global_is_tem, global_is_fix)

        n_global = length(global_is_tem)

        all_point_t = ones(3, n_global)
        all_point_m = ones(3, n_global)

        @threads :static for chunk_id in eachindex(dh.chunks)
            chunk = dh.chunks[chunk_id]
            system = chunk.system
            paramsetup = chunk.paramsetup

            pos = system.position
            bonds = system.bonds
            bond_ids = system.bond_ids
            vol = system.volume

            n_loc = system.chunk_handler.n_loc_points
            loc_points = system.chunk_handler.loc_points   

            is_tem, is_fix = build_bc_masks_from_global(chunk, global_is_tem, global_is_fix)

            @inbounds for dm in 1:3
                for i in 1:n_loc
                    i_do_t = !is_fix[i]
                    i_do_m = !is_tem[i]
                    (i_do_t || i_do_m) || continue

                    Ei, nui = get_E_nu(paramsetup, i)
                    kci = get_kc(paramsetup, i)
                    pref = _surf_prefactor(nui)
                    gid = loc_points[i]

                    Ti = _T_SCALE * pos[dm, i]

                    xi = pos[1, i]
                    yi = pos[2, i]
                    zi = pos[3, i]

                    pd_te = 0.0
                    pd_me = 0.0

                    for bond_id in bond_ids[i]
                        bond = bonds[bond_id]
                        j = bond.neighbor
                        L = bond.length

                        L <= 0.0 && continue

                        if i_do_t && !is_fix[j]
                            Tj = _T_SCALE * pos[dm, j]
                            kp = get_kp(paramsetup, i, j)
                            pd_te += 0.25 * kp * (Tj - Ti)^2 / L * vol[j]
                        end

                        if i_do_m && !is_tem[j]
                            dx = pos[1, j] - xi
                            dy = pos[2, j] - yi
                            dz = pos[3, j] - zi

                            if dm == 1
                                dx *= _M_SCALE
                            elseif dm == 2
                                dy *= _M_SCALE
                            else
                                dz *= _M_SCALE
                            end

                            l = sqrt(dx * dx + dy * dy + dz * dz)
                            bc = get_bc(paramsetup, i, j)
                            pd_me += 0.25 * bc * (l - L)^2 / L * vol[j]
                        end
                    end

                    if i_do_t && pd_te > 1e-8
                        all_point_t[dm, gid] = _T_HALF * _T_EPS2 * kci / pd_te
                    else
                        all_point_t[dm, gid] = 1.0
                    end

                    if i_do_m && pd_me > 0.0
                        all_point_m[dm, gid] = pref * _M_EPS2 * Ei / pd_me
                    else
                        all_point_m[dm, gid] = 1.0
                    end
                end
            end
        end

        ch_point_t = Vector{Matrix{Float64}}(undef, dh.n_chunks)
        ch_point_m = Vector{Matrix{Float64}}(undef, dh.n_chunks)

        @threads :static for chunk_id in eachindex(dh.chunks)
            point_ids = dh.chunks[chunk_id].system.chunk_handler.point_ids
            n_points = length(point_ids)

            pt = ones(3, n_points)
            pm = ones(3, n_points)

            @inbounds for j in eachindex(point_ids)
                gid = point_ids[j]

                pt[1, j] = all_point_t[1, gid]
                pt[2, j] = all_point_t[2, gid]
                pt[3, j] = all_point_t[3, gid]

                pm[1, j] = all_point_m[1, gid]
                pm[2, j] = all_point_m[2, gid]
                pm[3, j] = all_point_m[3, gid]
            end

            ch_point_t[chunk_id] = pt
            ch_point_m[chunk_id] = pm
        end

        return ch_point_t, ch_point_m
    end

    function cal_factor_tm(dh, ch_point_t, ch_point_m, global_is_tem, global_is_fix)
        mbd_t = Vector{Vector{Float64}}(undef, dh.n_chunks)
        mbd_m = Vector{Vector{Float64}}(undef, dh.n_chunks)

        @threads :static for chunk_id in eachindex(dh.chunks)
            chunk = dh.chunks[chunk_id]
            system = chunk.system

            pos = system.position
            bonds = system.bonds
            bond_ids = system.bond_ids

            point_t = ch_point_t[chunk_id]
            point_m = ch_point_m[chunk_id]

            n_loc = system.chunk_handler.n_loc_points

            is_tem, is_fix = build_bc_masks_from_global(chunk, global_is_tem, global_is_fix)

            fac_t = zeros(Float64, length(bonds))
            fac_m = zeros(Float64, length(bonds))

            @inbounds for i in 1:n_loc
                # ★ 改动：i 是 fix 或 tem 时提前判定，减少分支内计算
                i_do_t = !is_fix[i]
                i_do_m = !is_tem[i]
                (i_do_t || i_do_m) || continue

                xi = pos[1, i]
                yi = pos[2, i]
                zi = pos[3, i]

                for bond_id in bond_ids[i]
                    bond = bonds[bond_id]
                    j = bond.neighbor
                    L = bond.length

                    L <= 0.0 && continue

                    nx = (pos[1, j] - xi) / L
                    ny = (pos[2, j] - yi) / L
                    nz = (pos[3, j] - zi) / L

                    # ★ 改动：用 i_do_t 替代 !is_fix[i]
                    if i_do_t && !is_fix[j]
                        sxt = 0.5 * (point_t[1, i] + point_t[1, j])
                        syt = 0.5 * (point_t[2, i] + point_t[2, j])
                        szt = 0.5 * (point_t[3, i] + point_t[3, j])

                        if sxt > 0.0 && syt > 0.0 && szt > 0.0
                            denom_t = sqrt((nx / sxt)^2 + (ny / syt)^2 + (nz / szt)^2)
                            isfinite(denom_t) && denom_t > 0.0 && (fac_t[bond_id] = 1.0 / denom_t)
                        end
                    end

                    if i_do_m && !is_tem[j]
                        sxm = 0.5 * (point_m[1, i] + point_m[1, j])
                        sym = 0.5 * (point_m[2, i] + point_m[2, j])
                        szm = 0.5 * (point_m[3, i] + point_m[3, j])

                        if sxm > 0.0 && sym > 0.0 && szm > 0.0
                            denom_m = sqrt((nx / sxm)^2 + (ny / sym)^2 + (nz / szm)^2)
                            isfinite(denom_m) && denom_m > 0.0 && (fac_m[bond_id] = 1.0 / denom_m)
                        end
                    end
                end
            end

            mbd_t[chunk_id] = fac_t
            mbd_m[chunk_id] = fac_m
        end

        return mbd_t, mbd_m
    end