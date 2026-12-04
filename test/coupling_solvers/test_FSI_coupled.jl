# End-to-end runs of the coupled solver (gas-kinetic flow + IBM + PD) on a coarse grid.

@testmodule FSICase begin
    using HyperFSI, KitBase, Peridynamics
    const REF = HyperFSI.ReferenceVariables(; length=1.0, temperature=294.0, velocity=417.2881,
                                           density=0.603, pressure=52500 * 2, k=1.0)

    "Coarse disk in a Mach 0.8 stream on a 36×24 grid; returns (job, bcst, geo) ready for FSI_submit."
    function setup(mat, s_solver; dir, steps=2, nx=36, ny=24)
        set = KitBase.Setup(case="rectangle", space="2d0f0v", boundary=["fix", "extra", "extra", "extra"],
                            limiter="vanleer", cfl=0.2, maxTime=2.0, flux="gks", hasForce=false)
        ps = KitBase.PSpace2D(-3.0, 3.0, nx, -2.0, 2.0, ny, 1, 1)
        U = 0.8 * KitBase.sound_speed(1.0, 1.4)
        gas = KitBase.Gas(Kn=1e-3, Ma=0.8, Pr=0.71, K=3.0, γ=1.4, μᵣ=U / 2000.0, ω=0.74)
        prim0 = [1.0, 0.0, 0.0, 1.0]; prim1 = [1.0, U, 0.0, 1.0]
        bc(x, y, args...) = x < -1.0 ? prim1 : prim0
        fw(x, y, args...) = KitBase.prim_conserve(bc(x, y, args...), gas.γ)
        ks = KitBase.SolverSet(set, ps, nothing, gas, KitBase.IB(fw, bc, NamedTuple()))
        ctr, _, _ = KitBase.init_fvm(ks; structarray=true)
        fv = Flowstep(steps=steps, stepsize=KitBase.timestep(ks, ctr, 0.0) * REF.time)

        geo = cd(() -> Post2D(joinpath(pkgdir(HyperFSI), "test", "test_data", "disk_coarse.inp"), ["Wall"]), dir)  # ~540 points; cd: Post2D writes a VTK file
        h = sqrt(minimum(geo.area))
        body = Body(mat, geo.pos, h * geo.area)
        material!(body; horizon=4h, E=2.0e9, rho=1e3, epsilon_c=1e-2, kc=11400.0, aph=1.0e-6, cv=1.0,
                  rft=294.0, h=25.0, hσ=5.73e-8, hϵ=0.9, tem∞=0.0, thick=h)
        temperature_ic!(body, :all_points, 50.0)              # wall hotter than the gas -> heat flux
        bcst = Bcstruct(geo.pos)
        hsource_databc!(body, bcst.hsource, :all_points)
        mat isa BBTMMaterial && Peridynamics.forcedensity_databc!(body, bcst.pressure, :all_points, [1, 2, 3])
        job = FSI_job(ks, body, fv, s_solver; path=dir, freq=1, fields=(:displacement, :temperature, :damage))
        return job, bcst, geo
    end
end

@testitem "FSI_submit coupled mode T" setup=[FSICase] begin
    mktempdir() do dir
        job, bcst, geo = FSICase.setup(BBTMaterial(), Thermstep(steps=2); dir)
        dh = FSI_submit(job, bcst, geo, "T"; ref=FSICase.REF, quiet=true)
        @test dh isa Peridynamics.AbstractDataHandler
        T = vcat([c.storage.temperature[1, 1:c.system.chunk_handler.n_loc_points] for c in dh.chunks]...)
        @test all(isfinite, T)
        @test all(isfinite, bcst.hsource)
        @test any(!=(0.0), bcst.hsource[1, geo.bc_nodes])        # flow heat flux reached the wall points
        @test all(==(0.0), bcst.hsource[1, setdiff(1:size(geo.pos, 2), geo.bc_nodes)])
        @test isfile(joinpath(dir, "logfile.log"))
        @test !isempty(readdir(joinpath(dir, "flow")))
    end
end

@testitem "FSI_submit coupled modes TM and DTM" setup=[FSICase] begin
    for (mode, solver) in (("TM", Thermomechstep(steps=2)), ("DTM", Dualstep(steps=2, ADRsteps=50)))
        mktempdir() do dir
            job, bcst, geo = FSICase.setup(BBTMMaterial(), solver; dir)
            dh = FSI_submit(job, bcst, geo, mode; ref=FSICase.REF, quiet=true)
            U = hcat([c.storage.displacement[:, 1:c.system.chunk_handler.n_loc_points] for c in dh.chunks]...)
            @test all(isfinite, U)
            @test all(isfinite, bcst.pressure)
            @test any(!=(0.0), bcst.pressure[:, geo.bc_nodes])     # flow pressure reached the wall points
            @test !isempty(readdir(joinpath(dir, "flow")))
        end
    end
end

@testitem "Staggered thermal and quasi-static thermomechanical coupling" setup=[FSICase] begin
    dtf = 1e-8
    thermal_dt = 2.5dtf
    stop = 4.25dtf
    for (mode, mat, solid) in (
        ("StaggeredT", BBTMaterial(), Thermstep(time=stop, stepsize=thermal_dt)),
        ("StaggeredTM", BBTMMaterial(), Dualstep(time=stop, stepsize=thermal_dt, ADRsteps=2000)),
    )
        mktempdir() do dir
            job, bcst, geo = FSICase.setup(mat, solid; dir, steps=5)
            job.f_time_solver.Δt = dtf
            output = []
            fields = [:cur_t, :Δt, :fluid_steps, :temperature, :hsource_bc, :pd_out]
            if mode == "StaggeredTM"
                point_set!(p -> p[1] < -0.2, job.spatial_setup, :support)
                for dim in 1:2
                    velocity_bc!(t -> 0.0, job.spatial_setup, :support, dim)
                end
                push!(fields, :adr_converged)
            end
            dh = FSI_submit(job, bcst, geo, mode; ref=FSICase.REF, quiet=true,
                            output, output_vars=fields)
            @test dh isa Peridynamics.AbstractDataHandler
            @test length(output) == 2
            @test first.(output) ≈ [thermal_dt, stop]
            @test getindex.(output, 2) ≈ [thermal_dt, stop - thermal_dt]
            @test getindex.(output, 3) == [3, 5]
            @test all(isfinite, output[end][4])
            @test any(!iszero, output[1][5])
            # Initially uniform, so conduction contributes zero in the first window.
            @test output[1][4] .- 344 ≈ vec(output[1][5]) .* (thermal_dt / 1000) atol=1e-11
            if mode == "StaggeredT"
                # Replay the frozen-wall window and integrate the three heat samples
                # independently, including the half-length last fluid step.
                ks = job.flow_setup
                ib = IBM2D(ks.ps, geo.pos, geo.bc_edge, FSICase.REF)
                ctr, a1, a2 = KitBase.init_fvm(ks; structarray=true)
                temperature = fill(344.0, size(geo.pos, 2))
                q = similar(bcst.hsource)
                heat = zero(q)
                for (k, dt) in enumerate((dtf, dtf, dtf / 2))
                    HyperFSI.update_ghost!(ctr, ks.ps, ks.gas, ib, temperature)
                    HyperFSI.ibm_step!(ks, ib, ctr, a1, a2, k, dt / FSICase.REF.time,
                                       job.options; write_output=false)
                    HyperFSI.update_hsource_on_edge!(ks.ps, ctr, geo.pos, geo.area, temperature, q, ib)
                    heat .+= dt .* q
                end
                @test output[1][5] ≈ heat / thermal_dt
                @test !isapprox(output[1][5], q; rtol=1e-12)
            else
                @test any(!iszero, bcst.pressure)
                @test all(last, output)
                @test output[end][6][1:3, :] != geo.pos
                @test output[end][6][4:6, :] ≈
                      (output[end][6][1:3, :] - output[1][6][1:3, :]) / (stop - thermal_dt)
            end
            pvd = read(joinpath(dir, "flow", "full_simulation.pvd"), String)
            times = [parse(Float64, m[1]) for m in eachmatch(r"timestep=\"([^\"]+)\"", pvd)]
            @test times ≈ [thermal_dt, stop]
        end
    end
end

@testitem "Staggered coupling stops at the fluid horizon and applies timed solid loads" setup=[FSICase] begin
    mktempdir() do dir
        dtf = 1e-8
        solid = Thermstep(time=8dtf, stepsize=2dtf)
        job, bcst, geo = FSICase.setup(BBTMaterial(), solid; dir, steps=3)
        job.f_time_solver.Δt = dtf
        point_set!(p -> abs(p[1]) < 0.1 && abs(p[2]) < 0.1, job.spatial_setup, :probe)
        temperature_bc!(t -> 50.0 + t / dtf, job.spatial_setup, :probe)
        probe = job.spatial_setup.point_sets[:probe]
        @test !isempty(probe)
        @test_throws ArgumentError FSI_submit(job, bcst, geo, "StaggeredTM"; quiet=true)
        output = []
        FSI_submit(job, bcst, geo, "StaggeredT"; ref=FSICase.REF, quiet=true,
                   output, output_vars=[:cur_t, :fluid_steps, :temperature])
        @test first.(output) ≈ [2dtf, 3dtf]
        @test getindex.(output, 2) == [2, 3]
        for (time, _, temperature) in output
            @test all(x -> isapprox(x, 344.0 + time / dtf), temperature[probe])
        end
    end
end
