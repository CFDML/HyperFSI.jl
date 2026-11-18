@testitem "surface effect factors 2D" begin
    using HyperFSI: BBTMMaterial, modify_t, modify_tm
    Δx = 0.01
    n = 20
    pos = zeros(3, n * n)
    for i in 1:n, j in 1:n
        pos[1, (i - 1) * n + j] = (i - 0.5) * Δx
        pos[2, (i - 1) * n + j] = (j - 0.5) * Δx
    end
    vol = fill(Δx^3, n * n)
    δ = 3.015Δx
    body = Peridynamics.Body(BBTMMaterial(), pos, vol)
    Peridynamics.material!(body; horizon=δ, E=2.0e11, rho=7800.0, epsilon_c=1.0, kc=50.0, aph=1.2e-5,
                           cv=470.0, rft=0.0, h=25.0, hσ=5.73e-8, hϵ=0.9, tem∞=0.0, thick=Δx)
    HyperFSI.temperature_bc!(t -> 0.0, body, :all_points)
    vv = Thermomechstep(steps=1)
    job = Peridynamics.Job(body, vv)
    dh = Peridynamics.threads_data_handler(job.spatial_setup, vv, 2)

    t_factors = modify_t(dh)
    t2, m2 = modify_tm(dh)
    @test length(t_factors) == 2
    @test all(length(t_factors[c]) == length(dh.chunks[c].system.bonds) for c in 1:2)
    @test all(length(m2[c]) == length(dh.chunks[c].system.bonds) for c in 1:2)
    @test all(all(>(0), f) for f in t_factors)
    @test all(all(>(0), f) for f in m2)

    # interior bonds share one factor, surface bonds are stiffened
    c = dh.chunks[1]
    interior = Float64[]
    surface = Float64[]
    for i in Peridynamics.each_point_idx(c), bid in c.system.bond_ids[i]
        j = c.system.bonds[bid].neighbor
        d(p) = min(c.system.position[1, p], c.system.position[2, p],
                   n * Δx - c.system.position[1, p], n * Δx - c.system.position[2, p])
        if d(i) > 2δ && d(j) > 2δ
            push!(interior, m2[1][bid])
        elseif d(i) < Δx && d(j) < Δx
            push!(surface, m2[1][bid])
        end
    end
    @test maximum(interior) - minimum(interior) < 1e-10
    @test minimum(surface) > maximum(interior)

    # stable step with factors is the explicit forward-Euler bound
    vt = Thermstep(steps=1)
    Peridynamics.init_time_solver!(vt, dh, t_factors)
    @test vt.Δt ≈ HyperFSI.calc_stable_timestep_th(dh, vt.safety_factor, t_factors)
    @test vt.Δt < HyperFSI.calc_stable_timestep_th(dh, vt.safety_factor)
end
