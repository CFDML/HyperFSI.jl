# Behavioural tests of the PD interaction kernels and the surface-effect correction.

@testitem "BBTTMaterial: k(T), c_v(T) runs, conserves heat, k(T) speeds diffusion" setup=[PDFixtures] begin
    using HyperFSI: T_submit_threads
    klin(kc, kp, T) = kp * (1 + T / 100)          # conductivity doubles at T = 100
    spread(T) = maximum(T) - minimum(T)
    runs = Dict()
    for (name, kw) in (("const", ()), ("klin", (kp_T=klin,)), ("cv", (cv_T=(cv, T) -> cv * (1 + T / 1000),)))
        body = PDFixtures.square_body(BBTTMaterial(); kw...)
        temperature_ic!(p -> 100.0 * p[1] / 0.08, body, :all_points)
        dh = T_submit_threads(Peridynamics.Job(body, Thermstep(steps=30, stepsize=0.2)), 2)
        runs[name] = PDFixtures.gather(dh)
    end
    X, Tc, _ = runs["const"]
    T0 = 100.0 .* X[1, :] ./ 0.08
    @test sum(Tc) ≈ sum(T0) rtol=1e-10
    @test sum(runs["klin"][2]) ≈ sum(T0) rtol=1e-10        # symmetric bond conductivity
    @test spread(runs["klin"][2]) < spread(Tc)               # larger k -> faster smoothing
    @test spread(runs["cv"][2]) > spread(Tc)                 # larger c_v -> slower smoothing

    # two materials -> ParameterHandler kernel
    body = PDFixtures.square_body(BBTTMaterial(); kp_T=klin)
    point_set!(p -> p[1] > 0.04, body, :right)
    material!(body, :right; horizon=0.03015, thick=0.01, PDFixtures.MATPAR..., kc=5.0)
    temperature_ic!(p -> 100.0 * p[1] / 0.08, body, :all_points)
    dh = T_submit_threads(Peridynamics.Job(body, Thermstep(steps=30)), 2)
    X, T, _ = PDFixtures.gather(dh)
    @test sum(T) ≈ sum(100.0 .* X[1, :] ./ 0.08) rtol=1e-10
end

@testitem "Surface effect: pure mechanics, masks and multi-material" setup=[PDFixtures] begin
    using HyperFSI: modify_m, modify_t, modify_tm
    L = 0.12
    dist_to_edge(c, p) = min(c.system.position[1, p], c.system.position[2, p],
                             L - c.system.position[1, p], L - c.system.position[2, p])

    # pure mechanical factors: interior constant, edge bonds stiffened, consistent with modify_tm
    body = PDFixtures.square_body(BBTMMaterial(); n=12)
    temperature_ic!(body, :all_points, 0.0)
    dh = PDFixtures.make_dh(Peridynamics.Job(body, Thermomechstep(steps=1)))
    mf = modify_m(dh)
    _, mf_tm = modify_tm(dh)
    @test mf[1] ≈ mf_tm[1]
    c = dh.chunks[1]
    edge = [b for i in 1:144 for b in c.system.bond_ids[i] if dist_to_edge(c, i) < 0.01]
    inner = [b for i in 1:144 for b in c.system.bond_ids[i]
             if dist_to_edge(c, i) > 0.035 && dist_to_edge(c, c.system.bonds[b].neighbor) > 0.035]
    @test !isempty(inner) && maximum(mf[1][inner]) - minimum(mf[1][inner]) < 1e-12
    @test minimum(mf[1][edge]) > maximum(mf[1][inner])

    # point sets named *fix* switch off the thermal factor, *tem* the mechanical factor
    body = PDFixtures.square_body(BBTMMaterial())
    point_set!(p -> p[1] < 0.01, body, :fixed_left)
    point_set!(p -> p[1] > 0.07, body, :tem_right)
    temperature_ic!(body, :all_points, 0.0)
    dh = PDFixtures.make_dh(Peridynamics.Job(body, Thermomechstep(steps=1)))
    tf, mf = modify_tm(dh)
    c = dh.chunks[1]
    x = c.system.position[1, :]
    for i in 1:64, b in c.system.bond_ids[i]
        j = c.system.bonds[b].neighbor
        if x[i] < 0.01 || x[j] < 0.01
            @test tf[1][b] == 0.0
        else
            @test tf[1][b] > 0.0
        end
        if x[i] > 0.07 || x[j] > 0.07
            @test mf[1][b] == 0.0
        else
            @test mf[1][b] > 0.0
        end
    end

    # two materials -> ParameterHandler branches give finite positive factors, also in 2 chunks
    body = PDFixtures.square_body(BBTMMaterial())
    point_set!(p -> p[1] > 0.04, body, :right)
    material!(body, :right; horizon=0.03015, thick=0.01, PDFixtures.MATPAR..., E=1.0e11, kc=5.0)
    temperature_ic!(body, :all_points, 0.0)
    dh = PDFixtures.make_dh(Peridynamics.Job(body, Thermomechstep(steps=1)); nchunks=2)
    for f in (modify_t(dh), modify_m(dh), modify_tm(dh)...)
        @test length(f) == 2
        @test all(all(x -> isfinite(x) && x > 0, v) for v in f)
    end
end

@testitem "Thermomechanics kernels: free expansion is force-free, expansion cools" setup=[PDFixtures] begin
    using HyperFSI: modify_tm, new_calc_force_density!, cou_calc_pflux!
    α, ΔT = 1.2e-5, 100.0
    for twomat in (false, true)
        body = PDFixtures.square_body(BBTMMaterial(); rft=300.0)      # coupling term ∝ T_ref
        if twomat
            point_set!(p -> p[1] > 0.04, body, :right)
            material!(body, :right; horizon=0.03015, thick=0.01, PDFixtures.MATPAR..., E=1.0e11, rft=300.0)
        end
        temperature_ic!(body, :all_points, ΔT)
        job = Peridynamics.Job(body, Thermomechstep(steps=1))
        dh = PDFixtures.make_dh(job)
        tf, mf = modify_tm(dh)
        Peridynamics.init_time_solver!(job.time_solver, dh, tf, mf)
        Peridynamics.initialize!(dh, job.time_solver)
        ch = dh.chunks[1]; st = ch.storage
        st.temperature .= ΔT
        # deformed state = uniform thermal expansion
        st.position .= ch.system.position .* (1 + α * ΔT)
        new_calc_force_density!(ch, mf[1], 0.0, 1.0)
        @test maximum(abs, st.b_int) < 1e-6 * maximum(ch.system.position) * 2e11
        @test all(st.bond_active)

        # expanding velocity field + no temperature gradient -> negative heat flux (thermoelastic cooling)
        st.position .= ch.system.position
        st.velocity .= ch.system.position .* 1e-3
        st.temperature .= 0.0
        cou_calc_pflux!(ch, tf[1])
        @test all(st.pflux[1, :] .< 0)
        @test sum(st.pflux) < 0
    end
end
