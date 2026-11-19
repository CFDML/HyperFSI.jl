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
