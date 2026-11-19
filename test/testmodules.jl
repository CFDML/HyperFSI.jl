# Shared fixtures for the test items (loaded with `setup=[PDFixtures]`).
@testmodule PDFixtures begin
    using HyperFSI, Peridynamics

    "Cell-centred square grid of n×n points, spacing Δx, lower-left corner at the origin."
    function square_grid(n, Δx)
        pos = zeros(3, n * n)
        for i in 1:n, j in 1:n
            k = (i - 1) * n + j
            pos[1, k] = (i - 0.5) * Δx
            pos[2, k] = (j - 0.5) * Δx
        end
        return pos, fill(Δx^3, n * n)
    end

    const MATPAR = (E=2.0e11, rho=7800.0, epsilon_c=1.0, kc=50.0, aph=1.2e-5, cv=470.0,
                    rft=0.0, h=25.0, hσ=5.73e-8, hϵ=0.9, tem∞=0.0)

    "2D square body (n×n points, δ = m Δx) of material `mat` with steel-like parameters."
    function square_body(mat; n=8, Δx=0.01, m=3.015, kw...)
        pos, vol = square_grid(n, Δx)
        body = Body(mat, pos, vol)
        material!(body; horizon=m * Δx, thick=Δx, MATPAR..., kw...)
        return body
    end

    "Gather reference position, temperature and displacement (global point order)."
    function gather(dh)
        n = sum(c.system.chunk_handler.n_loc_points for c in dh.chunks)
        X = zeros(3, n); T = zeros(n); U = zeros(3, n)
        for c in dh.chunks
            ch = c.system.chunk_handler
            for m in 1:ch.n_loc_points
                g = ch.point_ids[m]
                X[:, g] .= c.system.position[:, m]
                T[g] = c.storage.temperature[1, m]
                size(c.storage.displacement, 2) >= m && (U[:, g] .= c.storage.displacement[:, m])
            end
        end
        return X, T, U
    end

    "Data handler with `nchunks` chunks, initialised for the job's time solver (no factors)."
    function make_dh(job; nchunks=1)
        dh = Peridynamics.threads_data_handler(job.spatial_setup, job.time_solver, nchunks)
        return dh
    end
end
