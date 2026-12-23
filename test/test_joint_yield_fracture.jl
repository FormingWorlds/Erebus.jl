using Test
using Erebus
using LinearAlgebra
using Random
using SparseArrays

@testset "Joint Newton for Flow, Yield Viscosity and Fracture Resistance" begin
    """
        threshold_face_problem(r_drain, p_in, T; kappa) -> NamedTuple

    Column of 2 cells with 1 fracture face. The inlet cell is held at the overpressure
    `p_in`, the second cell drains through the resistance `r_drain` (in units of the intact
    face), and the face follows the resistance law of the code at the mean overpressure.
    No node yields, so the state is the pair of cell overpressures in units of `T`.
    """
    function threshold_face_problem(r_drain, p_in, T; kappa)
        law = (;
            kphim0=1.0e-20,
            kappa_frac=kappa,
            gamma_frac=1.0,
            k_frac_max=1.0e10,
            rx_floor_prefactor=0.0,
        )
        peff(u) = -0.5 * (u[1] + u[2]) * T
        r_face(u) = Erebus.evaluate_hydrofracture_resistance(1.0, peff(u), T, 0.1; law...)
        slope(u) = Erebus._hydrofracture_dlnr_dPeff(1.0, peff(u), T, 0.1; law...)
        function residual(r, u, s)
            r[1] = u[1] - p_in / T
            r[2] = (u[1] - u[2]) / r_face(u) - u[2] / r_drain
            return all(isfinite, r)
        end
        function jacobian(u, s, active)
            rf = r_face(u)
            # d(ln r)/du of either cell: the mean carries 1/2 and Peff falls with u
            dl = -0.5 * T * slope(u)
            q = (u[1] - u[2]) / rf
            return sparse([1.0 0.0; (1 / rf-q * dl) (-1 / rf - 1 / r_drain-q * dl)])
        end
        prob = (;
            residual,
            excess=(c, u, s) -> c,
            jacobian,
            row_scales=(u, s) -> [p_in / T, 1.0 / r_drain],
            solve=(x, J, b) -> copyto!(x, J \ b),
            refresh=(u, s) -> false,
            s_min=Float64[],
            s_max=Float64[],
        )
        # Pressures for a frozen face resistance r, and the plain pass r -> r_face
        flow(r) = [p_in / T, (p_in / T) * r_drain / (r + r_drain)]
        return prob, flow, r_face
    end

    @testset "Threshold face with three flow solutions" begin
        T = 5.0e4
        r_drain = 0.05
        kappa = 1000.0
        prob, flow, r_face = threshold_face_problem(r_drain, 1.6 * T, T; kappa=kappa)

        # 1/r = 1 + kappa ((p1 + p2)/2T - 1) with p2 from the drain gives a quadratic in r
        a, b, c = (1 - 0.2 * kappa),
        ((1 - 0.2 * kappa) * r_drain + 0.8 * kappa * r_drain - 1),
        -r_drain
        @test isapprox(a, -199.0; rtol=1.0e-14)
        @test isapprox(b, 29.05; rtol=1.0e-13)
        q = -0.5 * (b + sign(b) * sqrt(b^2 - 4 * a * c))
        roots = (1.0, q / a, c / q)
        @test isapprox(roots[2], 0.14423794; atol=1.0e-8)
        @test isapprox(roots[3], 0.00174195; atol=1.0e-8)

        # The face opens above u[2] = 0.4, so only a start with r < 0.15 is on its open side
        @test flow(0.148)[2] > 0.4 > flow(0.152)[2]
        for (r_start, r_exact) in zip((0.9, 0.148, 0.002), roots),
            full_steps in (false, true)

            u = flow(r_start)
            res = Erebus._joint_newton!(u, Float64[], prob; full_steps=full_steps)
            @test res.closed
            @test res.iterations <= 12
            @test isapprox(r_face(u), r_exact; rtol=1.0e-8)
            @test isapprox(u[2], 1.6 * r_drain / (r_exact + r_drain); rtol=1.0e-8)
        end

        # A plain pass multiplies a small error in ln r by its slope: 0 at the closed face,
        # above 1 at the middle root, below 1 at the open one.
        gain(r) = kappa * r * 0.8 * r_drain * r / (r + r_drain)^2
        for (r_exact, expected) in zip(roots, (0.0, 22.057, gain(roots[3])))
            err = 1.0e-7
            grown = log(r_face(flow(r_exact * exp(err))) / r_exact) / err
            @test isapprox(grown, expected; rtol=1.0e-3, atol=1.0e-6)
        end
        r = roots[2] * exp(1.0e-4)
        for _ in 1:2
            r = r_face(flow(r))
        end
        @test abs(log(r / roots[2])) > 1.0e-2
        @test isapprox(gain(roots[2]), 22.057; atol=1.0e-3)
    end

    """
        single_node_problem(; gdt, eta0, stress_el, strength, etamin, etamax) -> NamedTuple

    One basic node with a given strain rate. `stress_el` is the stress that the node would
    reach without viscous relaxation, `2 eps G dt + s0` [Pa]; the viscosity relaxes it to
    `stress_el eta / (G dt + eta)`. The flow has 1 unknown with the known value 1.
    """
    function single_node_problem(; gdt, eta0, stress_el, strength, etamin, etamax)
        eta(s) = Erebus._joint_viscosity(s, eta0, etamin, etamax)
        stress(u, s) = u * stress_el * eta(s) / (gdt + eta(s))
        lo, hi = Erebus._joint_viscosity_bounds(eta0, etamin, etamax)
        prob = (;
            residual=(r, u, s) -> (r[1]=u[1] - 1.0; true),
            excess=(c, u, s) -> (c[1]=stress(u[1], s[1]) - strength; c),
            jacobian=function (u, s, active)
                isempty(active) && return sparse([1.0;;])
                t = stress(u[1], s[1])
                return sparse([1.0 0.0; t/u[1] t*gdt/(gdt+eta(s[1]))])
            end,
            row_scales=(u, s) -> [1.0],
            solve=(x, J, b) -> copyto!(x, J \ b),
            refresh=(u, s) -> false,
            s_min=[lo],
            s_max=[hi],
        )
        return prob, eta, stress
    end

    @testset "Viscosity of one node with a given strain rate" begin
        base = (; gdt=1.0e20, eta0=1.0e21, stress_el=3.0e5, etamin=1.0e12, etamax=1.0e23)
        # eta = G dt sy / (stress_el - sy), then the limits of the code
        plastic(p) = p.gdt * p.strength / (p.stress_el - p.strength)
        cases = (
            (; label="elastic", p=(; base..., strength=2.8e5), eta=1.0e21, ok=true),
            (; label="yielding", p=(; base..., strength=1.0e5), eta=5.0e19, ok=true),
            (;
                label="lower limit",
                p=(; base..., gdt=1.0e16, strength=10.0),
                eta=1.0e12,
                ok=true,
            ),
            (;
                label="upper limit",
                p=(; base..., eta0=1.0e24, strength=2.9975e5),
                eta=1.0e23,
                ok=true,
            ),
            (;
                label="no solution",
                p=(; base..., gdt=1.0e10, strength=0.0),
                eta=1.0e12,
                ok=false,
            ),
        )
        for case in cases, s_start in (0.0, -3.0, -12.0), full_steps in (false, true)
            prob, eta, stress = single_node_problem(; case.p...)
            u = [1.0]
            s = [max(s_start, prob.s_min[1])]
            res = Erebus._joint_newton!(u, s, prob; full_steps=full_steps, max_it=60)
            @test res.closed == case.ok
            @test isapprox(eta(s[1]), case.eta; rtol=1.0e-8)
            @test isapprox(
                eta(s[1]),
                clamp(plastic(case.p), 1.0e12, min(case.p.eta0, 1.0e23));
                rtol=1.0e-8,
            )
        end
        # The rejected node still carries nearly the full elastic stress above zero strength
        prob, _, stress = single_node_problem(; cases[end].p...)
        s = [0.0]
        res = Erebus._joint_newton!([1.0], s, prob; max_it=60)
        @test !res.closed
        @test isapprox(res.yield_residual, stress(1.0, s[1]); rtol=1.0e-10)
        @test isapprox(res.yield_residual, 3.0e5 / 1.01; rtol=1.0e-6)
    end

    """
        threshold_column(; darcy_elim, dt, overpressure, source) -> (state, coords, cfg, ws)

    9 x 9 state at time step 2 with uniform rock. Cell (7, 7) starts with an overpressure and
    gets fluid from a constant source; only the 3 basic nodes next to it are weak.
    """
    function threshold_column(;
        darcy_elim::Bool=true,
        dt::Float64=3.0e8,
        overpressure::Float64=2.5e5,
        source::Float64=7.0e-14,
        overrides=Dict{String,Any}(),
    )
        out = mktempdir()
        settings = Dict{String,Any}(
            "grid.Nx" => 9,
            "grid.Ny" => 9,
            "solver.darcy_elimination" => darcy_elim,
            "solver.anderson_depth" => 5,
            "poroelasticity.hydrofracture" => true,
            "poroelasticity.theta_frac" => 1.0,
            "output.output_dir" => out,
            "output.savematstep" => 99999,
        )
        cfg = override_config(
            load_config(joinpath(@__DIR__, "..", "configs", "hydrothermal_benchmark.toml")),
            merge(settings, overrides),
        )
        state, coords, ws, _, _ = init_simulation(cfg; output_path=out)
        Erebus.prepare_step_ambient!(state, coords, cfg, ws)
        core = state.markers.core
        for m in 1:length(state.markers)
            core.tm[m] != 3 && (core.tkm[m] = 350.0)
        end
        Erebus.radiogenic_heating!(state, coords, cfg)
        Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
        Erebus.interpolate_markers_to_grid!(
            state,
            coords,
            cfg;
            p2m_workspace=ws.p2m,
            thread_buffers=ws.thread_buffers,
            interp_arrays=ws.interp_arrays,
        )
        Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
        Erebus.apply_surface_radiation!(state, coords, cfg)
        Erebus.snapshot_step_start_inventories!(ws, state, cfg)
        Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
        )
        Erebus.update_step_start_pressures!(state)

        state.timestep = 2
        state.dt = dt
        g = state.grids
        for (field, value) in (
            (g.TEN, 1.0e9),
            (g.COH, 1.0e9),
            (g.RX, 6.0e11),
            (g.RY, 6.0e11),
            (g.ETA0, 1.0e20),
            (g.ETA, 1.0e20),
            (g.ETA00, 1.0e20),
            (g.GGG, 6.0e9),
            (g.GGGP, 6.0e9),
            (g.PHI, 1.0e-3),
            (g.PHIX, 1.0e-3),
            (g.PHIY, 1.0e-3),
            (g.SXX0, 0.0),
            (g.SXY0, 0.0),
        )
            fill!(field, value)
        end
        g.TEN[7, 8] = 5.0e4
        g.TEN[7, 7] = 4.5e4
        g.TEN[6, 7] = 9.0e4
        g.pf0 .= g.pr0
        g.pf0[7, 7] += overpressure
        g.pf .= g.pf0
        g.pr .= g.pr0
        g.DQPF[7, 7] = source
        return state, coords, cfg, ws
    end

    """
        rough_column(; darcy_elim, spherical) -> (state, coords, cfg, ws, ctx, u, s, free)

    Column state with uneven material fields, a flow vector away from the solution, open
    faces, and yielding nodes `free` next to them, also at the edge of the grid.
    """
    function rough_column(; darcy_elim::Bool, spherical::Bool)
        state, coords, cfg, ws = threshold_column(;
            darcy_elim=darcy_elim,
            overpressure=4.0e5,
            overrides=Dict{String,Any}(
                "geometry.spherical_metric" => spherical,
                "geometry.spherical_flow" => spherical,
            ),
        )
        rng = Random.Xoshiro(7)
        g = state.grids
        for field in (g.GGG, g.GGGP, g.ETA0)
            field .*= exp.(0.4 .* randn(rng, size(field)))
        end
        for field in (g.SXX0, g.SXY0, g.S330)
            field .= 2.0e4 .* randn(rng, size(field))
        end
        g.FRI .= 0.3
        g.COH[5, 5] = 3.0e4
        g.TEN[7, 6] = g.TEN[8, 7] = 5.0e4
        g.PHI .= 2.0e-3
        po = cfg.poroelasticity
        ctx = Erebus._joint_context(
            state,
            coords,
            cfg,
            ws,
            po.rx_floor_prefactor / po.k_frac_max,
            0.05,
            po.betasolid,
            po.betafluid,
        )
        nodes = LinearIndices(g.ETA)
        free = [nodes[c...] for c in ((1, 4), (5, 5), (6, 7), (7, 7), (7, 8), (8, 1))]
        s = zeros(length(g.ETA))
        s[sort!(free)] .= (-0.7, -2.0, -4.0, -6.0, -1.0, -3.0)
        g.ETA .= g.ETA0 .* exp.(reshape(s, size(g.ETA)))
        g.YNY .= g.ETA .< g.ETA0
        Erebus.recompute_bulk_viscosity!(
            g.ETA, g.ETAP, g.ETAPHI, g.PHI, cfg.solver.etaphikoef
        )
        L = Erebus._assemble_hm_for_hf_newton!(
            state, coords, cfg, ws, ctx.cb_s, ctx.cb_f, nothing
        )
        u = L \ ws.R
        nv = ws.hydromech.dof_per_node
        for var in 1:nv
            part = @view u[var:nv:end]
            part .+= 1.0e-4 * maximum(abs, part) .* randn(rng, length(part))
        end
        return state, coords, cfg, ws, ctx, u, s, free
    end

    @testset "Derivatives of the joint problem ($(d) unknowns, $(slice) slice)" for (
            darcy_elim, d
        ) in (
            (true, 4), (false, 6)
        ),
        (spherical, slice) in ((false, "planar"), (true, "spherical"))

        state, coords, cfg, ws, ctx, u, s, free = rough_column(;
            darcy_elim=darcy_elim, spherical=spherical
        )
        prob = Erebus._joint_grid_problem(ctx)
        n = length(u)
        r, c = zeros(n), zeros(length(s))
        function residuals(u, s)
            @assert prob.residual(r, u, s)
            prob.excess(c, u, s)
            return vcat(r, c[free])
        end
        residuals(u, s)
        faces = Erebus._joint_fracture_blocks(ctx, u, d)
        @test faces.n_open >= 2
        J = prob.jacobian(u, s, free)
        @test size(J) == (n + length(free), n + length(free))

        # Rows of 1 kind have 1 scale: momentum, continuity, Darcy and excess stress
        kinds = [collect(v:d:n) for v in 1:d]
        push!(kinds, collect((n + 1):(n + length(free))))
        peak = [maximum(abs, @view u[v:d:n]) for v in 1:d]
        rng = Random.Xoshiro(11)
        function matches(column, step)
            for rows in kinds
                scale = maximum(abs, @view column[rows])
                @test isapprox(
                    step[rows],
                    column[rows];
                    atol=2.0e-5 * scale + 1.0e-300,
                    norm=x -> maximum(abs, x),
                )
            end
        end
        for q in eachindex(free)
            h = 1.0e-4
            up, down = copy(s), copy(s)
            up[free[q]] += h
            down[free[q]] -= h
            matches(J[:, n + q], (residuals(u, up) .- residuals(u, down)) ./ 2h)
        end
        for _ in 1:4
            step = [1.0e-6 * peak[mod1(k, d)] * randn(rng) for k in 1:n]
            slope = J[:, 1:n] * step
            matches(slope, (residuals(u .+ step, s) .- residuals(u .- step, s)) ./ 2)
        end

        # The fracture blocks reproduce the Jacobian of the resistance Newton
        residuals(u, s)
        z() = zeros(size(state.grids.RX))
        J_hf = Erebus._assemble_hf_jacobian_and_rhs!(
            zeros(n), z(), z(), z(), z(), u, r, state, coords, cfg, ws
        )
        @test norm(J_hf) > 0.0
        @test isapprox(faces.flow * faces.law, J_hf; rtol=1.0e-12)
    end

    @testset "Column with yielding nodes and a threshold face closes ($(d) unknowns)" for (
        darcy_elim, d
    ) in (
        (true, 4), (false, 6)
    )
        state, coords, cfg, ws = threshold_column(; darcy_elim=darcy_elim)
        dt = state.dt
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=dt
        )
        g = state.grids
        hm = ws.hydromech
        @test res.plastic_converged
        @test isapprox(state.dt, dt; rtol=1.0e-14)

        # Yielding nodes carry their yield stress, computed here from the solved fields
        yielding = findall(!iszero, g.YNY)
        @test length(yielding) == 2
        for k in yielding
            i, j = Tuple(k)
            cells = ((i, j), (i + 1, j), (i, j + 1), (i + 1, j + 1))
            over = sum(g.pf[c...] - g.pr[c...] for c in cells) / 4
            sxx = sum(g.SXX[c...] for c in cells) / 4
            stress = hypot(g.SXY[k], sxx)
            @test isapprox(stress, max(g.TEN[k] - over, 0.0); atol=1.0)
        end

        # Open faces follow 1 / (1 + kappa x), x the relative overpressure above strength
        kappa = cfg.poroelasticity.kappa_frac
        n_open = 0
        for j in 3:8, i in 3:8
            for (R, R0, over, strength) in (
                (
                    hm.rx_eff,
                    g.RX,
                    (g.pf[i, j] + g.pf[i, j + 1] - g.pr[i, j] - g.pr[i, j + 1]) / 2,
                    (g.TEN[i, j] + g.TEN[i - 1, j]) / 2,
                ),
                (
                    hm.ry_eff,
                    g.RY,
                    (g.pf[i, j] + g.pf[i + 1, j] - g.pr[i, j] - g.pr[i + 1, j]) / 2,
                    (g.TEN[i, j] + g.TEN[i, j - 1]) / 2,
                ),
            )
                x = max(over / strength - 1, 0.0)
                n_open += x > 0
                @test isapprox(R[i, j] / R0[i, j], 1 / (1 + kappa * x); rtol=1.0e-4)
            end
        end
        @test n_open == 2
    end
end
