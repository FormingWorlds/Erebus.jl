using Test
using Erebus
using Erebus.Config
using Erebus.Geometry
using Erebus.Physics
using Erebus.Particles
using Erebus.Numerics
using ExtendableSparse
using SparseArrays
using StaticArrays
include("test_helpers.jl")

@testset "Venting Darcy Sink & Mass Tracking" begin
    @testset "Surface Face Boundary Detection & Leaky Robin Assembly" begin
        Nx, Ny = 9, 9
        Nx1, Ny1 = Nx + 1, Ny + 1
        xsize, ysize = 140_000.0, 140_000.0
        coords = GridCoordinates(Nx, Ny; xsize=xsize, ysize=ysize)
        rplanet = 50_000.0
        xcenter = 70_000.0
        ycenter = 70_000.0

        tk = fill(200.0, Ny1, Nx1)
        pf = fill(2.0e6, Ny1, Nx1)
        P_amb = 10.0
        at_surface(; kwargs...) =
            vent_rows(tk, coords, rplanet, xcenter, ycenter, P_amb; kwargs...)
        (; S, L, R) = at_surface(; pf, k_vent=1.0e-11)

        # Check that surface nodes have positive conductance and S > 0
        surface_nodes_found = 0
        interior_nodes_clean = true
        exterior_nodes_clean = true

        for j in 1:Nx1, i in 1:Ny1
            xj = coords.xp[j] - xcenter
            yi = coords.yp[i] - ycenter
            r = sqrt(xj^2 + yi^2)
            kpf = ((j - 1) * Ny1 + i - 1) * 6 + 6

            if S[i, j] > 0.0
                surface_nodes_found += 1
                # Conductance must be positive in L
                @test L[kpf, kpf] > 0.0
                # RHS must contain P_vent contribution
                @test R[kpf] > 0.0
                # Surface nodes must lie in a shell around rplanet
                r_max_shell = rplanet * 1.2
                @test 0.5 * rplanet <= r <= r_max_shell
            else
                # Deep interior nodes (r < 0.4 * rplanet) must have zero S_vent
                if r < 0.4 * rplanet
                    @test iszero(S[i, j])
                    @test iszero(L[kpf, kpf])
                end
                # Distant air nodes (r > 1.3 * rplanet) must have zero S_vent
                if r > 1.3 * rplanet
                    @test iszero(S[i, j])
                    @test iszero(L[kpf, kpf])
                end
            end
        end

        @test surface_nodes_found >= 4

        # A vent takes no water in, and a cell without free water gives none
        for closed in (at_surface(; pf=zero(pf)), at_surface(; pf, free=0.0))
            @test iszero(SparseArrays.nnz(closed.L.cscmatrix))
            @test all(iszero, closed.R) && all(iszero, closed.S)
        end

        for eta_fluid_surf in (0.0, -1.0)
            @test_throws DomainError at_surface(; pf, eta_fluid_surf)
        end
    end

    @testset "Analytical 1D Steady-State Darcy Flux Benchmark" begin
        # 1D Darcy flux: qD = (k / eta) * (ΔP / L)
        k_val = 1.0e-13       # [m²]
        eta_val = 1.0e-3      # [Pa·s]
        delta_P = 2.0e6       # [Pa] (2 MPa)
        L_col = 10_000.0      # [m] (10 km column)

        qD_analytic = (k_val / eta_val) * (delta_P / L_col) # 2.0e-8 m/s
        @test isapprox(qD_analytic, 2.0e-8; rtol=1e-12)

        # Drainage mass flux: M_dot = rho_f * qD * Area
        Area = 1000.0 * 1000.0 # 1 km² area
        rho_f = 1000.0
        M_dot_analytic = rho_f * qD_analytic * Area # 20 kg/s
        @test isapprox(M_dot_analytic, 20.0; rtol=1e-12)
    end

    @testset "The vent rate is the sink of the solved row" begin
        coords = GridCoordinates(9, 9; xsize=140_000.0, ysize=140_000.0)
        pf = fill(2.0e6, coords.Ny1, coords.Nx1)
        tk = fill(300.0, size(pf))
        surface(; kwargs...) =
            vent_rows(tk, coords, 50_000.0, 70_000.0, 70_000.0, 10.0; pf, kwargs...)
        # With the short step a vent takes all it can, with the long one the free water limits it
        @testset "dt = $dt" for (dt, state) in
                                ((1.0e3, Erebus.VENT_OPEN), (1.0e13, Erebus.VENT_LIMITED))
            (; S, vents, diag, rhs) = surface(; free=0.2, dt)
            open = findall(!isnan, vents.pressure)
            @test length(open) > 10 && all(vents.state[open] .== state)
            sink = diag .* vec(pf) ./ Erebus.Kcont .- rhs
            @test isapprox(vec(S), sink; rtol=1.0e-9)
            @test all(S[open] .> 0.0) && all(iszero, S[setdiff(CartesianIndices(S), open)])
        end
    end

    # A small body with vents, up to the pressure solve
    function vent_body(;
        poroelasticity=PoroelasticConfig(),
        materials=MaterialConfig(),
        venting=VentingConfig(; active=true, ice_sealing=false),
        solver=SolverConfig(),
    )
        cfg = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=2.0e4, ysize=2.0e4),
            geometry=GeometryConfig(;
                rplanet=7.0e3, rcrust=7.0e3, xcenter=1.0e4, ycenter=1.0e4
            ),
            venting=venting,
            solver=solver,
            poroelasticity=poroelasticity,
            materials=materials,
        )
        state, coords, ws, _, _ = mktempdir() do dir
            return Erebus.init_simulation(cfg; output_path=dir)
        end
        # Rock above the melting range, because a vent takes liquid water only
        core = state.markers.core
        core.tkm[core.tm .< 3] .= 300.0
        state.timestep = 1
        Erebus.prepare_step_ambient!(state, coords, cfg, ws)
        Erebus.interpolate_markers_to_grid!(
            state,
            coords,
            cfg;
            p2m_workspace=ws.p2m,
            thread_buffers=ws.thread_buffers,
            interp_arrays=ws.interp_arrays,
        )
        Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
        return (; state, coords, ws, cfg)
    end

    @testset "The state of a vent follows from the solved pressure and flow" begin
        closed, open, limited = Erebus.VENT_CLOSED, Erebus.VENT_OPEN, Erebus.VENT_LIMITED
        cases = (
            # Full pores without inflow give nothing, whatever the pressure is
            (1.0e-18, 1.0e6, 0.0, closed, 0.0),
            # Water flows in, but its pressure is below the one of the vents
            (1.0e-18, -1.0e5, 1.0e-12, closed, 0.0),
            # The flow takes more than the pores hold
            (1.0e-18, 1.0e6, -1.0e-13, closed, 0.0),
            # All pore water is ice
            (0.0, 1.0e6, 1.0e-12, closed, 0.0),
            (1.0e-18, 1.0e5, 1.0e-12, open, 1.0e-13),
            (1.0e-18, 1.0e7, 1.0e-12, limited, 1.0e-12),
            (1.0e-18, 1.0e7, Inf, open, 1.0e-11),
        )
        @testset "C = $C, excess = $excess, most = $most" for (
                C, excess, most, state, rate
            ) in cases

            now, S = Erebus.vent_state(C, excess, most)
            @test now == state
            @test isapprox(S, rate; rtol=1.0e-12, atol=1.0e-30)
        end
    end

    @testset "A vent that jumps between closed and limited ends open" begin
        # One cell with the row p + S = 1 - p, the free water `A` and the conductance `C`
        function settle(A, C)
            vents = Erebus.SurfaceVents(1, 1)
            solves, p, S = 0, 0.0, 0.0
            function solve!()
                solves += 1
                state = vents.state[1]
                state == Erebus.VENT_CLOSED && (p = 0.5)
                state == Erebus.VENT_OPEN && (p = 1.0 / (2.0 + C))
                state == Erebus.VENT_LIMITED && (p = 1.0 - A)
                return nothing
            end
            function update!()
                state, S = Erebus.vent_state(C, p, A - p)
                row = (0.0, C * p, A - p)[vents.state[1] + 1]
                return fill(state, 1, 1), abs(row - S)
            end
            solve!()
            return (; settled=Erebus.settle_vents!(solve!, update!, vents), solves, p, S)
        end
        r = settle(1.2, 2.0)
        @test r.settled && r.solves <= 5
        @test isapprox(r.p, 0.25; rtol=1.0e-12) && isapprox(r.S, 0.5; rtol=1.0e-12)
        # With less free water the limit holds: p = 1 - A, S = 2 A - 1
        r = settle(0.6, 2.0)
        @test r.settled && r.solves == 2
        @test isapprox(r.p, 0.4; rtol=1.0e-12) && isapprox(r.S, 0.2; rtol=1.0e-12)
    end

    @testset "The outflow of a cell may differ from its rule by 1e-9 of the cell" begin
        solves(first) = begin
            n = 0
            update!() = (fill(Erebus.VENT_OPEN, 1, 1), n == 0 ? first : 0.0)
            @test Erebus.settle_vents!(() -> n += 1, update!, Erebus.SurfaceVents(1, 1))
            n
        end
        below, above = solves(0.5e-9), solves(2.0e-9)
        @test below == 0
        @test above == 1
    end

    @testset "A cell with a prescribed pressure has no vents" begin
        coords = GridCoordinates(GridConfig(; Nx=9, Ny=9, xsize=8.0e3, ysize=8.0e3))
        vents = Erebus.SurfaceVents(coords.Ny1, coords.Nx1)
        # Rock up to the edge of the grid, with 1 cell of air inside
        vents.body[2:9, 2:9] .= true
        vents.body[5, 5] = false
        vents.rock .= vents.body
        tk = fill(300.0, coords.Ny1, coords.Nx1)
        Erebus.compute_vent_conductance!(vents, tk, coords, 4.0e3, 4.0e3, 100.0)
        around = [
            CartesianIndex(4, 5),
            CartesianIndex(5, 4),
            CartesianIndex(5, 6),
            CartesianIndex(6, 5),
        ]
        conducting = findall(>(0.0), vents.conductance)
        @test sort(findall(!isnan, vents.pressure)) == sort(around)
        @test sort(conducting) == sort(around)
    end

    @testset "A vent without a valid state stops the pass" begin
        vents, solves = Erebus.SurfaceVents(1, 1), 0
        # The next state is always another one
        update!() = (fill(Int8((vents.state[1] + 1) % 3), 1, 1), 1.0)
        solve!() = (solves += 1; nothing)
        @test !Erebus.settle_vents!(solve!, update!, vents)
        @test 2 <= solves <= 20
    end

    # Volume that the water row of each vent cell leaves over in the step, per cell volume, and the
    # rate and the free water of the vents
    function water_rows(state, coords, cfg, ws)
        g, acc, po = state.grids, state.accumulators, cfg.poroelasticity
        core, dt = state.markers.core, state.dt
        geo = (; cfg.geometry.spherical_flow, acc.xcenter, acc.ycenter)
        free = zero(g.pf)
        Erebus.drainable_pore_fraction!(
            free, core; coords, po.phimin, liquid_m=ws.hydromech.liquid_m, geo...
        )
        rows = map(findall(>(0.0), g.S_vent_grid)) do k
            i, j = Tuple(k)
            beta = compute_drained_compressibility(
                g.BETAPHI[k], g.PHI[k], po.betasolid; po.phimin, po.phimax
            )
            biot = compute_biot_willis_coefficient(beta, po.betasolid)
            skempton = compute_skempton_coefficient(
                beta, g.PHI[k], po.betasolid, po.betafluid; po.phimin, po.phimax
            )
            closing = (g.pf[k] - g.pr[k]) / (g.ETAPHI[k] * (1.0 - g.PHI[k]))
            stored = beta * biot / dt
            stored *= (g.pf[k] - g.pf0[k]) / skempton - (g.pr[k] - g.pr0[k])
            divq = Erebus._darcy_divergence(g.qxD, g.qyD, i, j, coords, values(geo)...)
            S = g.S_vent_grid[k]
            left = (closing + stored + divq + S - g.DQPF[k]) * dt
            most = max(free[k], g.DQPF[k] * dt) - divq * dt
            return (; k, left, vented=S * dt, most)
        end
        return rows
    end

    # Rock at its smallest porosity, whose reaction frees the volume `freed` per volume in the step.
    # The markers hold the part `held` of this water, and a mean over them can give the row more.
    function full_pores!(state, freed; phimin, held=1.0)
        g, core = state.grids, state.markers.core
        rock = g.PHI .> 0.01
        g.PHI[rock] .= phimin
        core.phim .= phimin
        core.phinewm .= phimin .+ held * freed
        g.DQPF .= freed / state.dt .* rock
        fill!(g.pf, 1.0e3)
        fill!(g.pr, 1.0e3)
        return Erebus.update_step_start_pressures!(state)
    end

    @testset "Vents of full pores pass on what the rock frees, $name" for (
        name, hydrofracture, darcy_elimination, held
    ) in (
        ("4 unknowns", false, true, 1.0),
        ("6 unknowns", false, false, 1.0),
        ("fractures", true, true, 1.0),
        ("more water in the row than in the pores", false, true, 0.2),
    )
        phimin, freed, dt = 0.015, 1.0e-3, 1.0e10
        strong = SVector{3,Float64}(1.0e20, 1.0e20, 1.0e20)
        (; state, coords, ws, cfg) = vent_body(;
            poroelasticity=PoroelasticConfig(; phimin, hydrofracture),
            materials=MaterialConfig(; cohessolidm=strong, tenssolidm=strong),
            solver=SolverConfig(; darcy_elimination),
        )
        g, vents = state.grids, ws.hydromech.vents
        state.timestep, state.dt = 2, dt
        full_pores!(state, freed; phimin, held)
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=dt
        )
        @test res.plastic_converged && res.n_plastic_passes == 1
        rows = water_rows(state, coords, cfg, ws)
        limited = filter(r -> vents.state[r.k] == Erebus.VENT_LIMITED, rows)
        @test length(rows) > 10 && length(limited) > 3
        # A vent takes the water of its cell and what flows in, and no more
        @test all(r -> isapprox(r.vented, r.most; rtol=1.0e-9), limited)
        @test all(r -> r.vented <= r.most * (1.0 + 1.0e-9), rows)
        # The rate of the vents closes the water row of its cell
        @test maximum(r -> abs(r.left) / r.vented, rows) < 1.0e-6
        # The rock drains, so the water carries no more than the weight of the rock
        surface = [r.k for r in rows]
        @test maximum(g.pf[surface]) < 2.0 * maximum(abs, g.pr[surface])
    end

    @testset "Yielding rock and its vents settle in the same solve, $name" for (
        name, hydrofracture
    ) in (
        ("without fractures", false), ("with fractures", true)
    )
        phimin, freed = 0.015, 1.0e-3
        weak = SVector{3,Float64}(1.0e5, 1.0e5, 1.0e5)
        (; state, coords, ws, cfg) = vent_body(;
            poroelasticity=PoroelasticConfig(; phimin, hydrofracture),
            materials=MaterialConfig(; cohessolidm=weak, tenssolidm=weak),
        )
        state.timestep, state.dt = 2, 1.0e10
        full_pores!(state, freed; phimin)
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
        )
        @test res.plastic_converged && res.n_plastic_passes > 1
        rows = water_rows(state, coords, cfg, ws)
        @test length(rows) > 3 && all(r -> r.vented <= r.most * (1.0 + 1.0e-9), rows)
        @test maximum(r -> abs(r.left) / r.vented, rows) < 1.0e-6
    end

    @testset "A solve whose vents do not settle starts the step again" begin
        (; state, coords, ws, cfg) = vent_body()
        state.timestep, state.dt = 2, 1.0e11
        g = state.grids
        fill!(g.pf, 1.0e5)
        fill!(g.pr, 1.0e5)
        Erebus.update_step_start_pressures!(state)
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
        )
        @test res.plastic_converged && res.n_plastic_passes == 1
        # The outflow of an open vent is unknown, and the solve gives the same state again
        ws.hydromech.vents.conductance[argmax(g.S_vent_grid)] = NaN
        res = Erebus.postprocess_hydromechanical_solution!(
            state,
            coords,
            cfg,
            ws;
            titer=1,
            iplast=1,
            dt_step_initial=state.dt,
            cur_betasolid=cfg.poroelasticity.betasolid,
            cur_betafluid=cfg.poroelasticity.betafluid,
        )
        @test res.vent_open && !res.adjustment_ok
    end

    @testset "The vent rate of the solved pressure limits the time step, $name" for (
        name, k_vent, guess
    ) in (
        ("an open vent passes the released water on", 1.0e-11, P -> P * (1.0 + 1.0e-6)),
        ("a tight vent in tight rock keeps the released water", 1.0e-20, P -> 1.0e14),
    )
        strong = SVector{3,Float64}(1.0e20, 1.0e20, 1.0e20)
        k_rock = k_vent > 1.0e-15 ? 1.0e-13 : 1.0e-24
        (; state, coords, ws, cfg) = vent_body(;
            materials=MaterialConfig(;
                cohessolidm=strong,
                tenssolidm=strong,
                kphim0=SVector{3,Float64}(k_rock, k_rock, k_rock),
            ),
            venting=VentingConfig(; active=true, k_vent),
        )
        g, core, phi, dt = state.grids, state.markers.core, 0.03, 1.0e11
        g.PHI[g.PHI .> 0.01] .= phi
        core.phim .= core.phinewm .= phi
        fill!(g.pr, 1.0e3)
        fill!(g.pf, 1.0e3)
        Erebus.update_step_start_pressures!(state)
        # Rock at the surface frees 1/6 of its pore volume; a step can change 1/10 of it
        x, y = coords.xp .- 1.0e4, coords.yp .- 1.0e4
        cell = argmin(hypot.(x' .- 6.0e3, y))
        g.DQPF[cell] = phi / 6.0 / dt
        # The solve starts from another pressure than the one that it finds
        P_vent = Erebus.compute_venting_pressure(g.tk1[cell], state.accumulators.P_amb)
        fill!(g.pf, guess(P_vent))
        state.timestep, state.dt = 2, dt
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=dt
        )
        change = Erebus._update_pore_loss_rate!(state, coords, cfg) * state.dt
        @test res.plastic_converged
        if k_vent > 1.0e-15
            @test isapprox(state.dt, dt; rtol=1.0e-12)
            @test change < 1.0e-3
        else
            @test isapprox(state.dt, 0.6 * dt; rtol=0.03)
            @test isapprox(change, cfg.solver.dphimax; rtol=1.0e-3)
        end
    end

    @testset "A vent that would take water in is closed in the same pass" begin
        (; state, coords, ws, cfg) = vent_body()
        g = state.grids
        # Without a reaction the vents stay open; rock that takes up water draws the pressure down
        for (uptake, closed) in ((0.0, false), (1.0e-12, true))
            state.timestep = 2
            state.dt = 1.0e11
            fill!(g.pf, 1.0e5)
            fill!(g.pr, 1.0e5)
            g.DQPF .= -uptake .* (g.PHI .> 0.01)
            Erebus.update_step_start_pressures!(state)
            res = Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
            )
            @test res.plastic_converged && res.n_plastic_passes == 1
            @test xor(count(>(0.0), g.S_vent_grid) > 3, closed)
            @test all(>=(0.0), g.S_vent_grid)
        end
    end

    @testset "Sublimation Latent Cooling Heat Sink Verification" begin
        # Q_lat = -L_sub * rho_f * S_vent [W/m³]
        L_sub = 2.83e6      # [J/kg]
        rho_f = 1000.0      # [kg/m³]
        S_vent = 1.0e-11    # [s⁻¹]

        Q_lat_val = -L_sub * rho_f * S_vent
        @test Q_lat_val < 0.0
        @test isapprox(Q_lat_val, -2.83e-2; rtol=1e-12) # -0.0283 W/m³

        # Energy removed over 1 km³ cell during 1 year
        V_cell = 1.0e9 # 1 km³
        t_year = 365.25 * 86400.0
        E_removed = abs(Q_lat_val) * V_cell * t_year
        mass_vented = rho_f * S_vent * V_cell * t_year
        @test isapprox(E_removed, L_sub * mass_vented; rtol=1e-12)

        # Direct LSE assembly verification: Q_lat enters thermal RHS RT
        Nx_th, Ny_th = 5, 5
        coords_th = GridCoordinates(Nx_th, Ny_th; xsize=50_000.0, ysize=50_000.0)
        Nx1_th, Ny1_th = Nx_th + 1, Ny_th + 1
        tk1_th = fill(200.0, Ny1_th, Nx1_th)
        RHOCP_th = fill(2.0e6, Ny1_th, Nx1_th)
        KX_th = fill(2.0, Ny_th, Nx1_th)
        KY_th = fill(2.0, Ny1_th, Nx_th)
        HR_th = zeros(Float64, Ny1_th, Nx1_th)
        HA_th = zeros(Float64, Ny1_th, Nx1_th)
        HS_th = zeros(Float64, Ny1_th, Nx1_th)
        DHP_th = zeros(Float64, Ny1_th, Nx1_th)
        RT_base = zeros(Float64, Ny1_th * Nx1_th)
        RT_vent = zeros(Float64, Ny1_th * Nx1_th)
        dt_th = 1.0e8

        assemble_thermal_lse!(
            tk1_th,
            RHOCP_th,
            KX_th,
            KY_th,
            HR_th,
            HA_th,
            HS_th,
            DHP_th,
            RT_base,
            dt_th;
            coords=coords_th,
        )

        S_vent_th = zeros(Float64, Ny1_th, Nx1_th)
        S_vent_th[3, 3] = S_vent
        Q_lat_grid = -L_sub * rho_f .* S_vent_th

        assemble_thermal_lse!(
            tk1_th,
            RHOCP_th,
            KX_th,
            KY_th,
            HR_th,
            HA_th,
            HS_th,
            DHP_th,
            RT_vent,
            dt_th;
            coords=coords_th,
            Q_lat=Q_lat_grid,
        )

        # Verify Q_lat strictly reduces thermal RHS at (3, 3) by exactly Q_lat_val
        gk_target = (2 * Ny1_th + 3) # j=3, i=3 -> (3-1)*6 + 3 = 15
        @test RT_vent[gk_target] < RT_base[gk_target]
        @test isapprox(RT_vent[gk_target] - RT_base[gk_target], Q_lat_val; rtol=1e-12)

        # Verify unaffected nodes have identical RHS
        gk_other = (1 * Ny1_th + 2) # j=2, i=2
        @test isapprox(RT_vent[gk_other], RT_base[gk_other]; atol=1e-15)
    end
end
