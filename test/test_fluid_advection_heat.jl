using Test
using Random
using Erebus
using Erebus.Numerics:
    assemble_thermal_lse!, compute_fluid_advection_heat!, fluid_advection_inflow_rate

"""Build a P grid temperature field that is linear in x and y."""
function _linear_temperature(coords, T0, gx, gy)
    return [
        T0 + gx * coords.xp[j] + gy * coords.yp[i] for i in 1:coords.Ny1, j in 1:coords.Nx1
    ]
end

"""Max error of the steady advection-conduction profile, march in time to steady state."""
function _steady_profile_error(n, Pe)
    coords = Erebus.GridCoordinates(n, 3; xsize=1.0, ysize=3.0 / n)
    h = coords.dx
    L = coords.xp[n + 1] - coords.xp[2]
    u = 1.0
    kappa = u * L / Pe
    x = (coords.xp .- coords.xp[2]) ./ L
    T = zeros(coords.Ny1, coords.Nx1)
    T[:, (n + 1):end] .= 1.0
    qx = fill(u, coords.Ny1, coords.Nx1)
    qy = zeros(coords.Ny1, coords.Nx1)
    Q = zeros(coords.Ny1, coords.Nx1)
    dt = 0.4 * min(h / u, h^2 / (2.0 * kappa))
    for _ in 1:ceil(Int, 20.0 * L / (u * dt))
        compute_fluid_advection_heat!(Q, T, qx, qy, _ -> 1.0; coords=coords)
        Tnew = copy(T)
        for j in 3:n, i in axes(T, 1)
            i_q = clamp(i, 2, coords.Ny)
            Tnew[i, j] =
                T[i, j] +
                dt * (Q[i_q, j] + kappa * (T[i, j - 1] - 2.0 * T[i, j] + T[i, j + 1]) / h^2)
        end
        T = Tnew
    end
    exact = @. (exp(Pe * x[2:(n + 1)]) - 1.0) / (exp(Pe) - 1.0)
    return maximum(abs, T[2, 2:(n + 1)] .- exact)
end

@testset "Fluid advection heat on the P grid" begin
    coords = Erebus.GridCoordinates(20, 16; xsize=1.0e4, ysize=8.0e3)
    f = 2.5e6
    Q = zeros(coords.Ny1, coords.Nx1)

    @testset "uniform flow and gradient: exact value on all 4 inflow faces" begin
        for (qxv, qyv, gx, gy) in (
            (3.0e-8, 0.0, 0.05, 0.0),
            (-3.0e-8, 0.0, 0.05, 0.0),
            (0.0, 3.0e-8, 0.0, 0.05),
            (0.0, -3.0e-8, 0.0, 0.05),
            (2.0e-8, -1.0e-8, 0.03, 0.07),
        )
            T = _linear_temperature(coords, 500.0, gx, gy)
            qx = fill(qxv, coords.Ny1, coords.Nx1)
            qy = fill(qyv, coords.Ny1, coords.Nx1)
            compute_fluid_advection_heat!(Q, T, qx, qy, _ -> f; coords=coords)
            @test isapprox(Q[8, 10], -f * (qxv * gx + qyv * gy); rtol=1e-10)
            @test isapprox(Q[3, 17], Q[8, 10]; rtol=1e-10)
        end
    end

    @testset "zero flux and uniform temperature give zero heat" begin
        T = _linear_temperature(coords, 500.0, 0.05, 0.02)
        compute_fluid_advection_heat!(
            Q, T, zeros(size(Q)), zeros(size(Q)), _ -> f; coords=coords
        )
        @test all(iszero, Q)
        qx = fill(1.0e-8, size(Q))
        compute_fluid_advection_heat!(
            Q, fill(500.0, size(Q)), qx, qx, _ -> f; coords=coords
        )
        @test all(iszero, Q)
    end

    @testset "a face takes the upstream temperature, ghost nodes stay zero" begin
        T = fill(300.0, size(Q))
        i0, j0 = 8, 10
        T[i0, j0 + 1] = 1300.0
        qx = fill(1.0e-8, size(Q))
        fill!(Q, 99.0)
        # Flow runs from j toward j+1: the hot downstream node changes nothing upstream.
        compute_fluid_advection_heat!(Q, T, qx, zeros(size(Q)), _ -> f; coords=coords)
        @test isapprox(Q[i0, j0], 0.0; atol=1e-20)
        # The hot node itself cools from inflow of 300 K fluid.
        @test isapprox(Q[i0, j0 + 1], f * 1.0e-8 * (300.0 - 1300.0) / coords.dx; rtol=1e-12)
        @test isapprox(Q[i0, j0 + 2], f * 1.0e-8 * (1300.0 - 300.0) / coords.dx; rtol=1e-12)
        @test all(iszero, (Q[1, :], Q[end, :], Q[:, 1], Q[:, end]))
    end

    @testset "heat capacity is read at the upstream temperature on each face" begin
        rhocpf = t -> t * 1.0e4
        T = fill(300.0, size(Q))
        T[8, 9] = 400.0
        q = 1.0e-8
        # (flux x, flux y, node downstream of the hot node, grid spacing)
        for (qx0, qy0, down, h) in (
            (q, 0.0, (8, 10), coords.dx),
            (-q, 0.0, (8, 8), coords.dx),
            (0.0, q, (9, 9), coords.dy),
            (0.0, -q, (7, 9), coords.dy),
        )
            compute_fluid_advection_heat!(
                Q, T, fill(qx0, size(Q)), fill(qy0, size(Q)), rhocpf; coords=coords
            )
            # The downstream node takes 400 K fluid at the capacity of 400 K.
            @test isapprox(Q[down...], 400.0e4 * q * 100.0 / h; rtol=1e-12)
            # The hot node takes 300 K fluid at the capacity of 300 K.
            @test isapprox(Q[8, 9], 300.0e4 * q * (300.0 - 400.0) / h; rtol=1e-12)
        end
    end

    @testset "rough flow with div q: no new extremum over 200 steps" begin
        rng = MersenneTwister(7)
        T = 300.0 .+ 1200.0 .* rand(rng, size(Q)...)
        T0min, T0max = extrema(T[2:(end - 1), 2:(end - 1)])
        qx = 1.0e-8 .* randn(rng, size(Q)...)
        qy = 1.0e-8 .* randn(rng, size(Q)...)
        C = 3.0e6
        # Courant sum over at most 4 inflow faces stays below 1 with this step.
        dt =
            0.2 * C * min(coords.dx, coords.dy) / (f * maximum(abs, vcat(vec(qx), vec(qy))))
        T[1, :] .= 800.0
        T[end, :] .= 800.0
        T[:, 1] .= 800.0
        T[:, end] .= 800.0
        for _ in 1:200
            compute_fluid_advection_heat!(Q, T, qx, qy, _ -> f; coords=coords)
            T .+= dt .* Q ./ C
        end
        Tmin, Tmax = extrema(T[2:(end - 1), 2:(end - 1)])
        @test isapprox(max(Tmax - T0max, 0.0), 0.0; atol=1e-9)
        @test isapprox(max(T0min - Tmin, 0.0), 0.0; atol=1e-9)
        # A rough field with div q must change: guards a term that does nothing.
        @test !isapprox(Tmax - Tmin, T0max - T0min; rtol=1e-3)
    end

    @testset "steady advection-conduction converges to the analytic profile at first order" begin
        errs = [_steady_profile_error(n, 5.0) for n in (25, 50, 100)]
        @test isapprox(log2(errs[1] / errs[2]), 1.0; atol=0.15)
        @test isapprox(log2(errs[2] / errs[3]), 1.0; atol=0.1)
        @test isapprox(errs[3], 0.0; atol=0.012)
    end

    @testset "heat sum: div-free flow gives zero, a source gives T times div q" begin
        Ny1, Nx1 = coords.Ny1, coords.Nx1
        rng = Random.MersenneTwister(4)
        T = 500.0 .+ 300.0 .* rand(rng, Ny1, Nx1)
        # Closed flow from a stream function: zero normal flux at the walls, zero divergence.
        psi = zeros(Ny1, Nx1)
        psi[3:(end - 3), 3:(end - 3)] .= rand(rng, Ny1 - 5, Nx1 - 5)
        qx = zeros(Ny1, Nx1)
        qy = zeros(Ny1, Nx1)
        for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
            qx[i, j] = 1.0e-8 * (psi[i, j] - psi[i - 1, j]) / coords.dy
            qy[i, j] = -1.0e-8 * (psi[i, j] - psi[i, j - 1]) / coords.dx
        end
        compute_fluid_advection_heat!(Q, T, qx, qy, _ -> f; coords=coords)
        @test any(!iszero, Q)
        total = sum(abs, Q)
        @test isapprox(sum(Q) / total, 0.0; atol=1e-12)
        # A flux added on one face is a source at node (8, 9) and a sink at node (8, 10).
        S = 3.0e-9
        qx[8, 9] += S * coords.dx
        compute_fluid_advection_heat!(Q, T, qx, qy, _ -> f; coords=coords)
        @test isapprox(sum(Q), f * S * (T[8, 9] - T[8, 10]); rtol=1e-9)
    end

    @testset "assembled thermal system adds the term once" begin
        T = _linear_temperature(coords, 500.0, 0.05, 0.02)
        compute_fluid_advection_heat!(
            Q, T, fill(2.0e-8, size(Q)), fill(-1.0e-8, size(Q)), _ -> f; coords=coords
        )
        Z = zeros(size(Q))
        K = fill(3.0, size(Q))
        RHOCP = fill(3.3e6, size(Q))
        dt = 1.0e9
        RT = zeros(coords.Ny1 * coords.Nx1)
        LT = assemble_thermal_lse!(
            T, RHOCP, K, K, Z, Z, Z, Z, RT, dt; coords=coords, Q_fluid=Q
        )
        RT0 = zeros(length(RT))
        LT0 = assemble_thermal_lse!(T, RHOCP, K, K, Z, Z, Z, Z, RT0, dt; coords=coords)
        @test LT.cscmatrix.colptr == LT0.cscmatrix.colptr
        @test LT.cscmatrix.rowval == LT0.cscmatrix.rowval
        @test isapprox(LT.cscmatrix.nzval, LT0.cscmatrix.nzval; rtol=1e-14)
        I2 = 2:(coords.Ny1 - 1)
        J2 = 2:(coords.Nx1 - 1)
        Ly = LinearIndices(size(Q))
        @test isapprox(vec(RT[Ly[I2, J2]] .- RT0[Ly[I2, J2]]), vec(Q[I2, J2]); rtol=1e-8)
    end

    @testset "input contracts" begin
        T = fill(300.0, size(Q))
        qx = zeros(size(Q))
        @test_throws ArgumentError compute_fluid_advection_heat!(
            zeros(3, 3), T, qx, qx, _ -> f; coords=coords
        )
        @test_throws ArgumentError compute_fluid_advection_heat!(
            Q, T, zeros(3, 3), qx, _ -> f; coords=coords
        )
        @test_throws ArgumentError compute_fluid_advection_heat!(
            Q, zeros(3, 3), qx, qx, _ -> f; coords=coords
        )
        @test_throws ArgumentError compute_fluid_advection_heat!(
            Q, T, qx, zeros(3, 3), _ -> f; coords=coords
        )
        @test_throws DomainError compute_fluid_advection_heat!(
            Q, T, fill(1.0e-8, size(Q)), qx, _ -> -1.0; coords=coords
        )
        # A fluid without heat capacity carries no heat.
        compute_fluid_advection_heat!(
            Q,
            _linear_temperature(coords, 500.0, 0.05, 0.02),
            fill(1.0e-8, size(Q)),
            qx,
            _ -> 0.0;
            coords=coords,
        )
        @test all(iszero, Q)
    end
end

@testset "Fluid advection inflow rate bounds the explicit step" begin
    coords = Erebus.GridCoordinates(6, 5; xsize=6.0, ysize=2.0)
    dx, dy = coords.dx, coords.dy
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    rhocpf(T) = 2.0e6 + 1.0e3 * T
    RHOCP = fill(3.0e6, Ny1, Nx1)

    @testset "4 inflow faces: dt = 1 / rate reaches the upstream temperature exactly" begin
        i, j = 3, 4
        T = fill(300.0, Ny1, Nx1)
        T[i, j] = 280.0
        qx = zeros(Ny1, Nx1)
        qy = zeros(Ny1, Nx1)
        qx[i, j - 1] = 2.0e-6
        qx[i, j] = -1.0e-6
        qy[i - 1, j] = 3.0e-6
        qy[i, j] = -0.5e-6
        RHOCP[i, j] = 2.5e6
        rate = fluid_advection_inflow_rate(T, qx, qy, RHOCP, rhocpf; coords=coords)
        Q = zeros(Ny1, Nx1)
        compute_fluid_advection_heat!(Q, T, qx, qy, rhocpf; coords=coords)
        explicit(dt) = T[i, j] + dt * Q[i, j] / RHOCP[i, j]
        @test explicit(1.0 / rate) ≈ 300.0 rtol=1e-12
        @test explicit(1.2 / rate) > 300.0 + 1.0
        RHOCP[i, j] = 3.0e6
    end

    @testset "outflow faces add nothing" begin
        T = fill(300.0, Ny1, Nx1)
        qx = zeros(Ny1, Nx1)
        qy = zeros(Ny1, Nx1)
        # Flow from (3, 3) into (3, 4); the upstream cell has the smaller RHOCP
        qx[3, 3] = 4.0e-6
        R = copy(RHOCP)
        R[3, 3] = 1.0e5
        rate = fluid_advection_inflow_rate(T, qx, qy, R, rhocpf; coords=coords)
        @test rate ≈ rhocpf(300.0) * 4.0e-6 / (R[3, 4] * dx) rtol=1e-12
        @test fluid_advection_inflow_rate(
            T, zeros(Ny1, Nx1), zeros(Ny1, Nx1), R, rhocpf; coords=coords
        ) ≈ 0.0 atol=1e-300
    end

    @testset "each face reads its own upstream temperature" begin
        # A distinct temperature in every node, so a swapped neighbour gives another value
        T = [250.0 + 7.0 * i + 13.0 * j for i in 1:Ny1, j in 1:Nx1]
        i, j = 3, 4
        faces = (
            (:x, (i, j - 1), 2.0e-6, (i, j - 1), dx),
            (:x, (i, j), -2.0e-6, (i, j + 1), dx),
            (:y, (i - 1, j), 3.0e-6, (i - 1, j), dy),
            (:y, (i, j), -3.0e-6, (i + 1, j), dy),
        )
        qx_all = zeros(Ny1, Nx1)
        qy_all = zeros(Ny1, Nx1)
        rates = Float64[]
        for (dir, idx, q, up, h) in faces
            qx = zeros(Ny1, Nx1)
            qy = zeros(Ny1, Nx1)
            (dir === :x ? qx : qy)[idx...] = q
            (dir === :x ? qx_all : qy_all)[idx...] = q
            rate = fluid_advection_inflow_rate(T, qx, qy, RHOCP, rhocpf; coords=coords)
            @test rate ≈ rhocpf(T[up...]) * abs(q) / (RHOCP[i, j] * h) rtol=1e-12
            push!(rates, rate)
        end
        # With all 4 faces open, the node sums its face rates
        all_open = fluid_advection_inflow_rate(
            T, qx_all, qy_all, RHOCP, rhocpf; coords=coords
        )
        @test all_open ≈ sum(rates) rtol=1e-12
    end

    @testset "the first and last interior nodes count" begin
        T = fill(300.0, Ny1, Nx1)
        for (i, j) in ((2, 2), (Ny1 - 1, Nx1 - 1), (2, Nx1 - 1), (Ny1 - 1, 2))
            qx = zeros(Ny1, Nx1)
            qx[i, j - 1] = 5.0e-6
            rate = fluid_advection_inflow_rate(
                T, qx, zeros(Ny1, Nx1), RHOCP, rhocpf; coords=coords
            )
            @test rate ≈ rhocpf(300.0) * 5.0e-6 / (RHOCP[i, j] * dx) rtol=1e-12
        end
        qx = zeros(Ny1, Nx1)
        qx[3, 3] = NaN
        @test_throws DomainError fluid_advection_inflow_rate(
            T, qx, zeros(Ny1, Nx1), RHOCP, rhocpf; coords=coords
        )
    end

    @testset "random field: no new extremum at dt = 1 / rate" begin
        rng = MersenneTwister(7)
        T = 250.0 .+ 100.0 .* rand(rng, Ny1, Nx1)
        qx = 1.0e-6 .* (rand(rng, Ny1, Nx1) .- 0.5)
        qy = 1.0e-6 .* (rand(rng, Ny1, Nx1) .- 0.5)
        R = 2.0e6 .+ 2.0e6 .* rand(rng, Ny1, Nx1)
        rate = fluid_advection_inflow_rate(T, qx, qy, R, rhocpf; coords=coords)
        Q = zeros(Ny1, Nx1)
        compute_fluid_advection_heat!(Q, T, qx, qy, rhocpf; coords=coords)
        bounded(dt) = all(
            begin
                nb = (T[i, j - 1], T[i, j + 1], T[i - 1, j], T[i + 1, j], T[i, j])
                Tn = T[i, j] + dt * Q[i, j] / R[i, j]
                minimum(nb) - 1e-9 <= Tn <= maximum(nb) + 1e-9
            end for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
        )
        @test bounded(1.0 / rate)
        # A step well above the limit leaves the bound, so the limit is not loose by far
        @test !bounded(4.0 / rate)
    end

    @testset "input contracts" begin
        T = fill(300.0, Ny1, Nx1)
        qx = zeros(Ny1, Nx1)
        qx[3, 3] = 1.0e-6
        @test_throws ArgumentError fluid_advection_inflow_rate(
            T, qx, zeros(Ny1, Nx1), zeros(Ny1, Nx1 + 1), rhocpf; coords=coords
        )
        R = copy(RHOCP)
        R[3, 4] = 0.0
        @test_throws DomainError fluid_advection_inflow_rate(
            T, qx, zeros(Ny1, Nx1), R, rhocpf; coords=coords
        )
        @test_throws DomainError fluid_advection_inflow_rate(
            T, qx, zeros(Ny1, Nx1), RHOCP, _ -> -1.0; coords=coords
        )
        @test_throws DomainError fluid_advection_inflow_rate(
            T, qx, zeros(Ny1, Nx1), RHOCP, _ -> Inf; coords=coords
        )
        @test_throws DomainError compute_fluid_advection_heat!(
            zeros(Ny1, Nx1), T, qx, zeros(Ny1, Nx1), _ -> NaN; coords=coords
        )
    end
end

@testset "Thermal solve holds the fluid term built from the Darcy fluxes" begin
    path = mktempdir()
    cfg = override_config(
        load_config(joinpath(@__DIR__, "..", "configs", "lunar_growth_tutorial.toml")),
        Dict{String,Any}(
            "time.n_steps" => 3, "materials.rhocpfluidm" => [2.4e6, 1.5e6, 3.0e6]
        ),
    )
    @test cfg.materials.rhocpfluidm[1] ≈ 2.4e6
    st = Erebus.simulation_loop(cfg; output_path=path)
    g = st.grids
    # The domain can telescope to more nodes at the configured spacing.
    base = Erebus.GridCoordinates(cfg.grid)
    Ny, Nx = size(g.tk1) .- 1
    coords = Erebus.GridCoordinates(
        Nx, Ny; xsize=base.dx * (Nx - 1), ysize=base.dy * (Ny - 1)
    )
    Q = zeros(size(g.Q_fluid_grid))
    compute_fluid_advection_heat!(
        Q,
        g.tk1,
        g.qxD,
        g.qyD,
        t -> Erebus.compute_rhocpfluidm(
            t, Erebus.marker_property_mode; rhocpfluidm=cfg.materials.rhocpfluidm
        );
        coords=coords,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=st.accumulators.xcenter,
        ycenter=st.accumulators.ycenter,
    )
    Q_planar = zeros(size(g.Q_fluid_grid))
    compute_fluid_advection_heat!(
        Q_planar,
        g.tk1,
        g.qxD,
        g.qyD,
        t -> Erebus.compute_rhocpfluidm(
            t, Erebus.marker_property_mode; rhocpfluidm=cfg.materials.rhocpfluidm
        );
        coords=coords,
        spherical_flow=false,
    )
    @test !all(iszero, Q)
    @test isapprox(g.Q_fluid_grid, Q; rtol=1e-12)
    @test !isapprox(g.Q_fluid_grid, Q_planar; rtol=1e-4)
end

@testset "Thermal solve right side holds the fluid term once" begin
    cfg = load_config(joinpath(@__DIR__, "..", "configs", "lunar_growth_tutorial.toml"))
    st, coords, ws, _, _ = init_simulation(cfg; output_path=mktempdir())
    Erebus.interpolate_markers_to_grid!(
        st,
        coords,
        cfg;
        p2m_workspace=ws.p2m,
        thread_buffers=ws.thread_buffers,
        interp_arrays=ws.interp_arrays,
    )
    Erebus.recompute_bulk_viscosity!(
        st.grids.ETA, st.grids.ETAP, st.grids.ETAPHI, st.grids.PHI, cfg.solver.etaphikoef
    )
    Erebus.snapshot_step_start_inventories!(ws, st, cfg)
    g = st.grids
    g.tk1 .= [300.0 + 0.002 * coords.xp[j] for i in 1:(coords.Ny1), j in 1:(coords.Nx1)]
    g.qxD .= 1.0e-10
    fill!(g.qyD, 0.0)
    dt_solve = st.dt
    Erebus.solve_thermal_energy!(st, coords, cfg, ws; titer=1, DHP_pyro=nothing)
    @test !all(iszero, g.Q_fluid_grid)
    RT_without = zeros(length(ws.RT))
    assemble_thermal_lse!(
        g.tk1,
        g.RHOCP,
        g.KX,
        g.KY,
        g.HR,
        g.HA,
        g.HS,
        g.DHP,
        RT_without,
        dt_solve;
        coords=coords,
        Q_metric=g.Q_metric,
        Q_lat=g.Q_lat_grid,
        Q_seg=g.Q_seg_grid,
    )
    @test isapprox(ws.RT .- RT_without, vec(g.Q_fluid_grid); rtol=1e-4)
end

@testset "Spherical slice face weights conserve 3-D advective heat" begin
    coords = Erebus.GridCoordinates(25, 25; xsize=2.4e4, ysize=2.4e4)
    xc, yc = 1.2e4, 1.2e4
    Ny1, Nx1 = coords.Ny1, coords.Nx1
    dx, dy = coords.dx, coords.dy
    f = 4.184e6
    Q_sph = zeros(Ny1, Nx1)
    Q_2d = zeros(Ny1, Nx1)

    @testset "streamfunction-derived spherical flow conserves 3-D heat to round-off" begin
        rng = Random.MersenneTwister(19)
        T = [
            700.0 - 350.0 * hypot(coords.xp[j] - xc, coords.yp[i] - yc)^2 / (1.0e4)^2 +
            25.0 * rand(rng) for i in 1:Ny1, j in 1:Nx1
        ]
        psi = [
            begin
                x = (coords.xvx[min(j, Nx1)] - xc) / 1.0e4
                y = (coords.yvy[min(i, Ny1)] - yc) / 1.0e4
                r2 = x^2 + y^2
                r2 < 1.0 ? 2.0e-2 * x * y * sqrt(r2) * (1.0 - r2)^2 : 0.0
            end for i in 1:Ny1, j in 1:Nx1
        ]
        qx = zeros(Ny1, Nx1)
        qy = zeros(Ny1, Nx1)
        for j in 2:(Nx1 - 2), i in 2:(Ny1 - 1)
            w_face = hypot(coords.xvx[j] - xc, coords.yp[i] - yc)
            w_face > 0.0 && (qx[i, j] = (psi[i, j] - psi[i - 1, j]) / (w_face * dy))
        end
        for j in 2:(Nx1 - 1), i in 2:(Ny1 - 2)
            w_face = hypot(coords.xp[j] - xc, coords.yvy[i] - yc)
            w_face > 0.0 && (qy[i, j] = -(psi[i, j] - psi[i, j - 1]) / (w_face * dx))
        end
        compute_fluid_advection_heat!(
            Q_sph,
            T,
            qx,
            qy,
            _ -> f;
            coords=coords,
            spherical_flow=true,
            xcenter=xc,
            ycenter=yc,
        )
        compute_fluid_advection_heat!(
            Q_2d, T, qx, qy, _ -> f; coords=coords, spherical_flow=false
        )
        sum_sph = sum_2d = scale_sph = 0.0
        for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
            _, _, _, _, wP = Erebus.flow_metric_face_weights(
                i, j, coords; xcenter=xc, ycenter=yc
            )
            sum_sph += wP * Q_sph[i, j] * dx * dy
            sum_2d += wP * Q_2d[i, j] * dx * dy
            scale_sph += wP * abs(Q_sph[i, j]) * dx * dy
        end
        @test any(!iszero, Q_sph)
        @test isapprox(sum_sph / scale_sph, 0.0; atol=1.0e-13)
        @test !isapprox(sum_2d / scale_sph, 0.0; atol=0.03)

        # Localized spherical face flux F on East face of (9, 10) gives exact enthalpy jump
        F_vol = 2.5e-2
        w_e = hypot(coords.xvx[10] - xc, coords.yp[9] - yc)
        qx[9, 10] += F_vol / (w_e * dy)
        compute_fluid_advection_heat!(
            Q_sph,
            T,
            qx,
            qy,
            _ -> f;
            coords=coords,
            spherical_flow=true,
            xcenter=xc,
            ycenter=yc,
        )
        sum_src = 0.0
        for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
            _, _, _, _, wP = Erebus.flow_metric_face_weights(
                i, j, coords; xcenter=xc, ycenter=yc
            )
            sum_src += wP * Q_sph[i, j] * dx * dy
        end
        @test isapprox(sum_src, f * F_vol * (T[9, 10] - T[9, 11]); rtol=1.0e-9)
    end

    @testset "manufactured quadrupole flow converges at first order globally with O(1) centre ring factor" begin
        psi_q(x, y) =
            (r2=x^2 + y^2; r2 >= 1.0 ? 0.0 : 2.0 * x * y * sqrt(r2) * (1.0 - r2)^2)
        function q_exact_q(x, y)
            r2 = x^2 + y^2
            (r2 >= 1.0 || r2 == 0.0) && return (0.0, 0.0)
            r = sqrt(r2)
            dpdx =
                2.0 * y * r * (1.0 - r2)^2 + 2.0 * x * y * (x / r) * (1.0 - r2)^2 -
                8.0 * x^2 * y * r * (1.0 - r2)
            dpdy =
                2.0 * x * r * (1.0 - r2)^2 + 2.0 * x * y * (y / r) * (1.0 - r2)^2 -
                8.0 * x * y^2 * r * (1.0 - r2)
            return (dpdy / r, -dpdx / r)
        end
        T_q(x, y) =
            500.0 - 200.0 * (x^2 + y^2) + 40.0 * (x^2 - y^2) * (1.0 - min(x^2 + y^2, 1.0))
        function dT_q(x, y)
            r2 = x^2 + y^2
            r2 >= 1.0 && return (-400.0 * x, -400.0 * y)
            return (
                -400.0 * x + 80.0 * x * (1.0 - r2) - 80.0 * x * (x^2 - y^2),
                -400.0 * y - 80.0 * y * (1.0 - r2) - 80.0 * y * (x^2 - y^2),
            )
        end
        l2_errs = Float64[]
        ring_vol_weights = Float64[]
        ring_m_offsets = Float64[]
        ring_l2_shares = Float64[]
        for n in (33, 65, 129)
            c_n = Erebus.GridCoordinates(n, n; xsize=2.4, ysize=2.4)
            xc_n = yc_n = 1.2
            h = c_n.dx
            qx_n = zeros(c_n.Ny1, c_n.Nx1)
            qy_n = zeros(c_n.Ny1, c_n.Nx1)
            tk_n = [
                T_q(c_n.xp[j] - xc_n, c_n.yp[i] - yc_n) for i in 1:c_n.Ny1, j in 1:c_n.Nx1
            ]
            for j in 1:(c_n.Nx1 - 1), i in 2:(c_n.Ny1 - 1)
                x = c_n.xvx[j] - xc_n
                w = hypot(x, c_n.yp[i] - yc_n)
                w > 0.0 && (
                    qx_n[i, j] =
                        (psi_q(x, c_n.yvy[i] - yc_n) - psi_q(x, c_n.yvy[i - 1] - yc_n)) / (w * h)
                )
            end
            for j in 2:(c_n.Nx1 - 1), i in 1:(c_n.Ny1 - 1)
                y = c_n.yvy[i] - yc_n
                w = hypot(c_n.xp[j] - xc_n, y)
                w > 0.0 && (
                    qy_n[i, j] =
                        -(psi_q(c_n.xvx[j] - xc_n, y) - psi_q(c_n.xvx[j - 1] - xc_n, y)) / (w * h)
                )
            end
            Q_n = zeros(c_n.Ny1, c_n.Nx1)
            compute_fluid_advection_heat!(
                Q_n,
                tk_n,
                qx_n,
                qy_n,
                _ -> 1.0;
                coords=c_n,
                spherical_flow=true,
                xcenter=xc_n,
                ycenter=yc_n,
            )
            l2 = norm_q = net_sph = abs_sph = ring_vol = ring_m_max = ring_l2 = 0.0
            for j in 2:(c_n.Nx1 - 1), i in 2:(c_n.Ny1 - 1)
                x, y = c_n.xp[j] - xc_n, c_n.yp[i] - yc_n
                r = hypot(x, y)
                mW_n, mE_n, mN_n, mS_n, wP = Erebus.flow_metric_face_weights(
                    i, j, c_n; xcenter=xc_n, ycenter=yc_n
                )
                net_sph += wP * Q_n[i, j] * h^2
                abs_sph += wP * abs(Q_n[i, j]) * h^2
                if r < 2.0 * h
                    ring_vol += wP * h^2
                    ring_m_max = max(
                        ring_m_max,
                        abs(mW_n - 1.0),
                        abs(mE_n - 1.0),
                        abs(mN_n - 1.0),
                        abs(mS_n - 1.0),
                    )
                end
                r < 0.95 || continue
                qxe, qye = q_exact_q(x, y)
                dTx, dTy = dT_q(x, y)
                Qex = -(qxe * dTx + qye * dTy)
                err2 = wP * (Q_n[i, j] - Qex)^2 * h^2
                l2 += err2
                r < 2.0 * h && (ring_l2 += err2)
                norm_q += wP * Qex^2 * h^2
            end
            @test isapprox(net_sph / abs_sph, 0.0; atol=1.0e-13)
            push!(l2_errs, sqrt(l2 / norm_q))
            push!(ring_vol_weights, ring_vol)
            push!(ring_m_offsets, ring_m_max)
            push!(ring_l2_shares, sqrt(ring_l2 / norm_q))
        end
        @test isapprox(log2(l2_errs[1] / l2_errs[2]), 1.0; atol=0.15)
        @test isapprox(log2(l2_errs[2] / l2_errs[3]), 1.0; atol=0.12)
        # Innermost ring keeps O(1) face-multiplier offset m_F - 1 (~0.5) while its 3-D volume
        # weight vanishes at O(h^3) and its share of weighted L2 error decays rapidly
        @test all(m_off -> isapprox(m_off, 0.50; atol=0.15), ring_m_offsets)
        @test isapprox(log2(ring_vol_weights[1] / ring_vol_weights[2]), 3.0; atol=0.10)
        @test isapprox(log2(ring_vol_weights[2] / ring_vol_weights[3]), 3.0; atol=0.05)
        @test isapprox(log2(ring_l2_shares[1] / ring_l2_shares[3]), 6.0; atol=1.5)
    end

    @testset "spherical inflow rate bounds explicit step near centre and validates centre" begin
        c_s = Erebus.GridCoordinates(10, 10; xsize=10.0, ysize=10.0)
        xc_s = yc_s = 5.0
        # Cell (6, 7) sits immediately east of the centre where East face weight mE > 1
        ic, jc = 6, 7
        T_s = fill(400.0, c_s.Ny1, c_s.Nx1)
        T_s[ic, jc] = 280.0
        qx_s = zeros(c_s.Ny1, c_s.Nx1)
        qy_s = zeros(c_s.Ny1, c_s.Nx1)
        qx_s[ic, jc] = -2.5e-5
        RHOCP_s = fill(3.0e6, c_s.Ny1, c_s.Nx1)
        rate_sph = fluid_advection_inflow_rate(
            T_s,
            qx_s,
            qy_s,
            RHOCP_s,
            _ -> f;
            coords=c_s,
            spherical_flow=true,
            xcenter=xc_s,
            ycenter=yc_s,
        )
        rate_2d = fluid_advection_inflow_rate(
            T_s, qx_s, qy_s, RHOCP_s, _ -> f; coords=c_s, spherical_flow=false
        )
        Q_s = zeros(c_s.Ny1, c_s.Nx1)
        compute_fluid_advection_heat!(
            Q_s,
            T_s,
            qx_s,
            qy_s,
            _ -> f;
            coords=c_s,
            spherical_flow=true,
            xcenter=xc_s,
            ycenter=yc_s,
        )
        _, mE_ref, _, _, _ = Erebus.flow_metric_face_weights(
            ic, jc, c_s; xcenter=xc_s, ycenter=yc_s
        )
        @test isapprox(rate_sph, mE_ref * rate_2d; rtol=1.0e-12)
        @test isapprox(
            T_s[ic, jc] + (1.0 / rate_sph) * Q_s[ic, jc] / RHOCP_s[ic, jc],
            400.0;
            rtol=1.0e-12,
        )
        @test isapprox(
            T_s[ic, jc] + (1.0 / rate_2d) * Q_s[ic, jc] / RHOCP_s[ic, jc],
            280.0 + 120.0 * mE_ref;
            rtol=1.0e-12,
        )

        @test_throws ArgumentError compute_fluid_advection_heat!(
            Q_s,
            T_s,
            qx_s,
            qy_s,
            _ -> f;
            coords=c_s,
            spherical_flow=true,
            xcenter=NaN,
            ycenter=yc_s,
        )
        @test_throws ArgumentError fluid_advection_inflow_rate(
            T_s,
            qx_s,
            qy_s,
            RHOCP_s,
            _ -> f;
            coords=c_s,
            spherical_flow=true,
            xcenter=xc_s,
            ycenter=Inf,
        )
    end

    @testset "solve_thermal_energy! and solve_stokes_darcy! wire spherical_flow weights" begin
        cfg_sf = SimulationConfig(;
            grid=GridConfig(; Nx=17, Ny=17, xsize=100_000.0, ysize=100_000.0),
            geometry=GeometryConfig(;
                spherical_metric=true,
                spherical_flow=true,
                rplanet=40_000.0,
                rcrust=40_000.0,
                xcenter=50_000.0,
                ycenter=50_000.0,
            ),
            solver=SolverConfig(; hydromech_solver=:direct, dphimax=0.5),
            reaction=ReactionConfig(; active=false),
        )
        st, c_sf, ws, tel, _ = init_simulation(cfg_sf; output_path=mktempdir())
        tel !== nothing && close(tel)
        Erebus.prepare_step_ambient!(st, c_sf, cfg_sf, ws)
        Erebus.radiogenic_heating!(st, c_sf, cfg_sf)
        Erebus.interpolate_markers_to_grid!(
            st,
            c_sf,
            cfg_sf;
            p2m_workspace=ws.p2m,
            thread_buffers=ws.thread_buffers,
            interp_arrays=ws.interp_arrays,
        )
        Erebus.solve_gravity!(st, c_sf, cfg_sf; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
        Erebus.snapshot_step_start_inventories!(ws, st, cfg_sf)
        Erebus.update_step_start_pressures!(st)
        Erebus.solve_stokes_darcy!(st, c_sf, cfg_sf, ws; titer=1, dt_step_initial=st.dt)
        g = st.grids
        g.tk1 .= [
            300.0 + 0.002 * (c_sf.xp[j] - 50_000.0) for i in 1:c_sf.Ny1, j in 1:c_sf.Nx1
        ]
        g.qxD .= -1.0e-7
        fill!(g.qyD, 0.0)
        Erebus.solve_thermal_energy!(st, c_sf, cfg_sf, ws; titer=1, DHP_pyro=nothing)
        Q_expected = zeros(c_sf.Ny1, c_sf.Nx1)
        rhocpf_fn = Erebus.fluid_heat_capacity(cfg_sf)
        compute_fluid_advection_heat!(
            Q_expected,
            g.tk1,
            g.qxD,
            g.qyD,
            rhocpf_fn;
            coords=c_sf,
            spherical_flow=true,
            xcenter=50_000.0,
            ycenter=50_000.0,
        )
        @test isapprox(g.Q_fluid_grid, Q_expected; rtol=1.0e-12)
        Q_unweighted = zeros(c_sf.Ny1, c_sf.Nx1)
        compute_fluid_advection_heat!(
            Q_unweighted, g.tk1, g.qxD, g.qyD, rhocpf_fn; coords=c_sf
        )
        @test !isapprox(g.Q_fluid_grid, Q_unweighted; rtol=1.0e-2)

        # Verify postprocess_hydromechanical_solution! wires spherical_flow into dt bound
        ic_dt, jc_dt = 9, 10
        fill!(ws.S, 0.0)
        ws.S[6 * ((jc_dt - 1) * c_sf.Ny1 + ic_dt - 1) + 4] = -2.5e-4
        # Large pores, so that the heat of the flow limits the time step before the pore loss
        fill!(g.PHI, 0.8)
        fill!(g.PHIX, 1.0)
        fill!(g.PHIY, 1.0)
        fill!(g.RHOCP, 1.0e5)
        fill!(g.tk1, 450.0)
        g.tk1[ic_dt, jc_dt] = 300.0
        fill!(g.DT0, 0.0)
        st.dt = 1.0e12
        Erebus.postprocess_hydromechanical_solution!(
            st,
            c_sf,
            cfg_sf,
            ws;
            titer=1,
            iplast=1,
            dt_step_initial=1.0e12,
            cur_betasolid=cfg_sf.poroelasticity.betasolid,
            cur_betafluid=cfg_sf.poroelasticity.betafluid,
        )
        _, mE_dt, _, _, _ = Erebus.flow_metric_face_weights(
            ic_dt, jc_dt, c_sf; xcenter=50_000.0, ycenter=50_000.0
        )
        rate_dt_2d = rhocpf_fn(450.0) * 2.5e-4 / (g.RHOCP[ic_dt, jc_dt] * c_sf.dx)
        @test isapprox(st.dt, 1.0 / (mE_dt * rate_dt_2d); rtol=1.0e-12)
        @test !isapprox(st.dt, 1.0 / rate_dt_2d; rtol=0.10)
        @test 0.0 < st.dt * maximum(abs, g.APHI) < 0.9 * cfg_sf.solver.dphimax
    end
end
