# Behavioural tests of the structural time solvers (small 2D bodies, a few steps).

@testitem "Thermstep: uniform field, conservation, Dirichlet" setup=[PDFixtures] begin
    using HyperFSI: T_submit_threads
    # uniform temperature stays uniform (zero PD heat flux)
    body = PDFixtures.square_body(BBTMaterial())
    temperature_ic!(body, :all_points, 300.0)
    dh = T_submit_threads(Peridynamics.Job(body, Thermstep(steps=5)), 2)
    _, T, _ = PDFixtures.gather(dh)
    @test all(isapprox.(T, 300.0; rtol=1e-12))

    # insulated body: total heat Σ T V is conserved (symmetric bond factors), field smooths out
    body = PDFixtures.square_body(BBTMaterial())
    temperature_ic!(p -> 100.0 * p[1] / 0.08, body, :all_points)
    vv = Thermstep(steps=50)
    dh = T_submit_threads(Peridynamics.Job(body, vv), 3)
    X, T, _ = PDFixtures.gather(dh)
    T0 = 100.0 .* X[1, :] ./ 0.08
    @test sum(T) ≈ sum(T0) rtol=1e-10
    @test maximum(T) - minimum(T) < maximum(T0) - minimum(T0)
    @test vv.Δt > 0 && vv.end_time ≈ vv.n_steps * vv.Δt

    # prescribed temperature on a point set is kept
    body = PDFixtures.square_body(BBTMaterial())
    point_set!(p -> p[1] < 0.01, body, :left)
    temperature_bc!(t -> 50.0, body, :left)
    dh = T_submit_threads(Peridynamics.Job(body, Thermstep(steps=20)), 1)
    X, T, _ = PDFixtures.gather(dh)
    @test all(T[X[1, :] .< 0.01] .== 50.0)
    @test all(0.0 .<= T[X[1, :] .> 0.01] .< 50.0)
    @test T[argmin(X[1, :] .+ X[2, :])] > T[argmax(X[1, :])]
end

@testitem "Thermstep: time step and end time" setup=[PDFixtures] begin
    using HyperFSI: modify_t, calc_stable_timestep_th
    body = PDFixtures.square_body(BBTMaterial())
    temperature_ic!(body, :all_points, 1.0)
    job = Peridynamics.Job(body, Thermstep(steps=1))
    dh = PDFixtures.make_dh(job)
    tf = modify_t(dh)
    Δt = calc_stable_timestep_th(dh, 0.7, tf)

    v = Thermstep(steps=10)                  # automatic step
    Peridynamics.init_time_solver!(v, dh, tf)
    @test v.Δt ≈ Δt
    @test v.end_time ≈ 10Δt

    v = Thermstep(steps=10, stepsize=1e9)    # user step larger than stable -> clipped
    Peridynamics.init_time_solver!(v, dh, tf)
    @test v.Δt ≈ Δt

    v = Thermstep(steps=10, stepsize=Δt / 4) # user step smaller -> kept
    Peridynamics.init_time_solver!(v, dh, tf)
    @test v.Δt ≈ Δt / 4

    v = Thermstep(time=100Δt)                # time only -> number of steps
    Peridynamics.init_time_solver!(v, dh, tf)
    @test v.n_steps == round(Int, v.end_time / v.Δt)   # exact multiple -> no extra step
    @test v.n_steps * v.Δt ≥ v.end_time * (1 - 1e-12)

    @test HyperFSI.steps_to_reach(10.0, 1.0) == 10
    @test HyperFSI.steps_to_reach(10.5, 1.0) == 11
    @test HyperFSI.steps_to_reach(1e-3, 1.0) == 1
    @test HyperFSI.steps_to_reach(10 * 0.1, 0.1) == 10       # round-off in end_time/Δt

    v = Thermstep(time=2Δt, steps=100)       # both given, Δt reduced to time/steps
    Peridynamics.init_time_solver!(v, dh, tf)
    @test v.Δt ≈ 2Δt / 100

    v = Thermstep(steps=3)                   # 2-argument method computes factors itself
    Peridynamics.init_time_solver!(v, dh)
    @test v.Δt ≈ Δt

    @test_throws ArgumentError Thermstep()
    @test_throws ArgumentError Thermstep(steps=1, safety_factor=1.5)
    @test occursin("Thermstep", sprint(show, Thermstep(steps=2)))
    @test occursin("n_steps", sprint(show, MIME("text/plain"), Thermstep(steps=2)))
    @test occursin("Thermstep", sprint(show, MIME("text/plain"), Thermstep(steps=2); context=:compact => true))
end

@testitem "Thermstep: two materials" setup=[PDFixtures] begin
    using HyperFSI: T_submit_threads
    body = PDFixtures.square_body(BBTMaterial())
    point_set!(p -> p[1] > 0.04, body, :right)
    material!(body, :right; horizon=0.03015, thick=0.01, PDFixtures.MATPAR..., kc=5.0)
    temperature_ic!(p -> p[1] < 0.04 ? 100.0 : 0.0, body, :all_points)
    dh = T_submit_threads(Peridynamics.Job(body, Thermstep(steps=30)), 2)
    X, T, _ = PDFixtures.gather(dh)
    @test sum(T) ≈ 100.0 * count(X[1, :] .< 0.04) rtol=1e-10   # same ρ c_v -> Σ T conserved
    @test all(isfinite, T)
    @test maximum(T) < 100.0 && minimum(T) > 0.0
end

@testitem "Thermomechstep: thermal expansion of a free plate" setup=[PDFixtures] begin
    using HyperFSI: TM_submit_threads
    # no temperature change -> nothing moves
    body = PDFixtures.square_body(BBTMMaterial())
    temperature_ic!(body, :all_points, 0.0)
    vv = Thermomechstep(steps=20)
    dh = TM_submit_threads(Peridynamics.Job(body, vv), 2)
    _, _, U = PDFixtures.gather(dh)
    @test maximum(abs, U) < 1e-14
    @test vv.Δt ≈ min(vv.Δt_therm, vv.Δt_mech)

    # uniform heating -> outward motion, symmetric about the centre
    body = PDFixtures.square_body(BBTMMaterial())
    temperature_ic!(body, :all_points, 100.0)
    dh = TM_submit_threads(Peridynamics.Job(body, Thermomechstep(steps=40)), 2)
    X, T, U = PDFixtures.gather(dh)
    c = 0.04
    @test all(isfinite, U)
    radial = (X[1, :] .- c) .* U[1, :] .+ (X[2, :] .- c) .* U[2, :]
    @test sum(radial) > 0
    @test abs(sum(U[1, :])) < 1e-8 * maximum(abs, U)       # no net translation
    @test abs(sum(U[2, :])) < 1e-8 * maximum(abs, U)
end

@testitem "Thermomechstep: time steps" setup=[PDFixtures] begin
    using HyperFSI: modify_tm, calc_stable_timestep_th, calc_stable_timestep_m
    body = PDFixtures.square_body(BBTMMaterial())
    temperature_ic!(body, :all_points, 1.0)
    dh = PDFixtures.make_dh(Peridynamics.Job(body, Thermomechstep(steps=1)))
    tf, mf = modify_tm(dh)
    v = Thermomechstep(steps=4)
    Peridynamics.init_time_solver!(v, dh, tf, mf)
    @test v.Δt_therm ≈ calc_stable_timestep_th(dh, 0.7, tf)
    @test v.Δt_mech ≈ calc_stable_timestep_m(dh, 0.7, mf)
    @test v.Δt == min(v.Δt_therm, v.Δt_mech)
    @test calc_stable_timestep_m(dh, 0.7, nothing) ≈ Peridynamics.calc_stable_timestep(dh, 0.7)
    v2 = Thermomechstep(steps=4)
    Peridynamics.init_time_solver!(v2, dh)
    @test v2.Δt ≈ v.Δt
    v3 = Thermomechstep(time=10v.Δt)
    Peridynamics.init_time_solver!(v3, dh, tf, mf)
    @test v3.n_steps == round(Int, v3.end_time / v3.Δt)   # exact multiple -> no extra step
    @test v3.n_steps * v3.Δt ≥ v3.end_time * (1 - 1e-12)
    v4 = Thermomechstep(time=v.Δt, steps=10, stepsize=1.0)
    Peridynamics.init_time_solver!(v4, dh, tf, mf)
    @test v4.Δt ≈ v.Δt / 10
    @test_throws ArgumentError Thermomechstep()
    @test_throws ArgumentError Thermomechstep(steps=1, safety_factor=0.0)
    @test occursin("Thermomechstep", sprint(show, v))
    @test occursin("n_steps", sprint(show, MIME("text/plain"), v))
end

@testitem "Dualstep: static free thermal expansion" setup=[PDFixtures] begin
    using HyperFSI: DTM_submit_threads
    # uniform ΔT on a free body: exact static solution u = α ΔT (x - x_c), zero bond force
    ΔT = 100.0
    body = PDFixtures.square_body(BBTMMaterial())
    temperature_bc!(t -> ΔT, body, :all_points)
    point_set!(p -> abs(p[1] - 0.045) < 1e-9 && abs(p[2] - 0.045) < 1e-9, body, :centre)
    vv = Dualstep(steps=1, ADRsteps=20_000, ADRerror=1e-10)
    dh = DTM_submit_threads(Peridynamics.Job(body, vv), 2)
    X, T, U = PDFixtures.gather(dh)
    @test all(T .== ΔT)
    # compare strains (rigid motion removed): fit u = A x + b
    A = hcat(X[1, :], X[2, :], ones(size(X, 2)))
    gx = A \ U[1, :]; gy = A \ U[2, :]
    α = 1.2e-5
    @test gx[1] ≈ α * ΔT rtol=1e-3
    @test gy[2] ≈ α * ΔT rtol=1e-3
    @test abs(gx[2]) < 1e-3 * α * ΔT && abs(gy[1]) < 1e-3 * α * ΔT
    resid = maximum(abs, U[1, :] .- A * gx) + maximum(abs, U[2, :] .- A * gy)
    @test resid < 1e-3 * α * ΔT * 0.08
end

@testitem "Dualstep: time step, show, log" setup=[PDFixtures] begin
    using HyperFSI: modify_tm, calc_stable_timestep_th
    body = PDFixtures.square_body(BBTMMaterial())
    temperature_ic!(body, :all_points, 1.0)
    dh = PDFixtures.make_dh(Peridynamics.Job(body, Dualstep(steps=1, ADRsteps=1)))
    tf, _ = modify_tm(dh)
    v = Dualstep(steps=3, ADRsteps=1)
    Peridynamics.init_time_solver!(v, dh, tf)
    @test v.Δt ≈ calc_stable_timestep_th(dh, 0.7, tf)
    @test v.end_time ≈ 3v.Δt
    v2 = Dualstep(time=10v.Δt, ADRsteps=1)
    Peridynamics.init_time_solver!(v2, dh)
    @test v2.n_steps == round(Int, v2.end_time / v2.Δt)   # exact multiple -> no extra step
    @test v2.n_steps * v2.Δt ≥ v2.end_time * (1 - 1e-12)
    @test_throws ArgumentError Dualstep(steps=1)                       # ADRsteps required
    @test_throws ArgumentError Dualstep(steps=1, ADRsteps=1, d_factor=0)
    @test_throws ArgumentError Dualstep()
    @test occursin("Dualstep", sprint(show, v))
    @test occursin("ADRn_steps", sprint(show, MIME("text/plain"), v))
    # a job with an output path writes the log file through log_timesolver
    mktempdir() do dir
        body = PDFixtures.square_body(BBTMMaterial())
        temperature_bc!(t -> 10.0, body, :all_points)
        job = Peridynamics.Job(body, Dualstep(steps=1, ADRsteps=200); path=dir, freq=1)
        HyperFSI.DTM_submit_threads(job, 1)
        log = read(joinpath(dir, "logfile.log"), String)
        @test occursin("Dualstep TIME SOLVER", log)
        @test occursin("Damping factor of ADR", log)
    end
end

@testitem "Thermomechanics: bond failure under thermal load" setup=[PDFixtures] begin
    using HyperFSI: DTM_submit_threads
    # hot half / cold half with a tiny critical stretch -> bonds across the interface break
    body = PDFixtures.square_body(BBTMMaterial(); epsilon_c=1e-5)
    temperature_bc!((p, t) -> p[1] < 0.04 ? 500.0 : 0.0, body, :all_points)
    dh = DTM_submit_threads(Peridynamics.Job(body, Dualstep(steps=1, ADRsteps=500)), 1)
    st = dh.chunks[1].storage
    @test count(!, st.bond_active) > 0
    @test maximum(st.damage) > 0
end

@testitem "Thermomechanics: two materials (parameter handler)" setup=[PDFixtures] begin
    using HyperFSI: TM_submit_threads, DTM_submit_threads
    body = PDFixtures.square_body(BBTMMaterial())
    point_set!(p -> p[1] > 0.04, body, :right)
    material!(body, :right; horizon=0.03015, thick=0.01, PDFixtures.MATPAR..., E=1.0e11, aph=2.0e-5)
    temperature_ic!(body, :all_points, 50.0)
    dh = TM_submit_threads(Peridynamics.Job(body, Thermomechstep(steps=20)), 2)
    X, T, U = PDFixtures.gather(dh)
    @test all(isfinite, U) && all(isfinite, T)
    @test maximum(abs, U) > 0

    body = PDFixtures.square_body(BBTMMaterial())
    point_set!(p -> p[1] > 0.04, body, :right)
    material!(body, :right; horizon=0.03015, thick=0.01, PDFixtures.MATPAR..., E=1.0e11, aph=2.0e-5)
    temperature_bc!(t -> 50.0, body, :all_points)
    dh = DTM_submit_threads(Peridynamics.Job(body, Dualstep(steps=1, ADRsteps=2000)), 2)
    X, T, U = PDFixtures.gather(dh)
    # the material with the larger α expands more
    ex = [sum(U[1, X[1, :] .> 0.07]) / count(X[1, :] .> 0.07), sum(U[1, X[1, :] .< 0.01]) / count(X[1, :] .< 0.01)]
    @test ex[1] > 0 > ex[2]
    @test ex[1] > -ex[2]
end
