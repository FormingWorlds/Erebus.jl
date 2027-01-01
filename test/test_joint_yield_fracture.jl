using Test
using Erebus
using LinearAlgebra
using Random

include("test_helpers.jl")
include(joinpath(@__DIR__, "..", "benchmarks", "validation_yield_fracture_solve.jl"))
using .YieldFractureSolveValidation:
    single_node_problem, threshold_column, threshold_face_problem, threshold_face_roots

@testset "Joint Newton for Flow, Yield Viscosity and Fracture Resistance" begin
    @testset "Threshold face with three flow solutions" begin
        T = 5.0e4
        r_drain = 0.05
        kappa = 1000.0
        prob, flow, r_face = threshold_face_problem(r_drain, 1.6 * T, T; kappa=kappa)

        # 1/r = 1 + kappa ((p1 + p2)/2T - 1) with p2 from the drain gives a quadratic in r
        roots = threshold_face_roots(r_drain, 0.8; kappa=kappa)
        @test isapprox(roots[1], 1.0; rtol=1.0e-15)
        @test isapprox(roots[2], 0.1442379426; rtol=1.0e-9)
        @test isapprox(roots[3], 0.001741956914; rtol=1.0e-9)
        for r in roots[2:3]
            @test isapprox(199.0 * r^2 + 0.05, 29.05 * r; rtol=1.0e-12)
        end
        # A wide drain keeps the face closed, a high inlet pressure keeps it open
        @test_throws ArgumentError threshold_face_roots(0.001, 0.8; kappa=kappa)
        @test_throws ArgumentError threshold_face_roots(r_drain, 1.2; kappa=kappa)
        # Here the closed face is above its strength: 0.8 (1 + 0.4 / 1.4) = 1.029
        @test_throws ArgumentError threshold_face_roots(0.4, 0.8; kappa=kappa)
        # A closed face at its strength is the end of the branch of open faces, not a third root
        @test isapprox(0.75 * (1 + 0.5 / 1.5), 1.0; rtol=1.0e-15)
        @test_throws ArgumentError threshold_face_roots(0.5, 0.75; kappa=6.1)
        # Just below the strength the partly open face is a separate solution next to it
        # Rounding does not decide: 3 solutions 2e-16 inside a limit, none 2e-16 outside
        inside = threshold_face_roots(0.4, 0.7777777777777777; kappa=6.300001)
        @test isapprox(inside[2], 0.999999995273537; rtol=1.0e-13)
        @test_throws ArgumentError threshold_face_roots(
            0.209, 0.8526093088857546; kappa=1000.0
        )
        @test_throws ArgumentError threshold_face_roots(
            0.5, 0.749999999999; kappa=6.000019595716367
        )
        # A partly open face that rounds to the closed one is not a third solution
        @test_throws ArgumentError threshold_face_roots(0.3, 0.8125; kappa=1000.0)
        near = threshold_face_roots(0.5, 0.75 - 3.0e-10; kappa=6.1)
        @test isapprox(near[2], 1 - 1.464004e-7; rtol=1.0e-12)
        @test isapprox(near[3], 20 / 21 + 1.36109e-7; rtol=1.0e-11)

        # The face opens above u[2] = 0.4, so only a start with r < 0.15 is on its open side
        @test isapprox(flow(0.15)[2], 0.4; rtol=1.0e-12)
        @test isapprox(flow(0.148)[2], 0.4 + 4.04e-3; atol=1.0e-5)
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
        @test isapprox(abs(log(r / roots[2])), 22.057^2 * 1.0e-4; rtol=0.2)
        @test isapprox(gain(roots[2]), 22.057; atol=1.0e-3)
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
            res = Erebus._joint_newton!(u, s, prob; full_steps=full_steps)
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
        # A strength without a value is no solution
        prob, _, _ = single_node_problem(; base..., strength=NaN)
        res = Erebus._joint_newton!([1.0], [0.0], prob)
        @test !res.closed && isinf(res.yield_residual)
    end

    @testset "Yield limit holds for the root mean square, not for each node" begin
        """
            field(x, m=4) -> Matrix

        `m` by `m` matrix with the value `x` at each node.
        """
        field(x, m=4) = fill(x, m, m)

        """
            adjust(excess; yielded=trues(4), yerrmax=100.0) -> NamedTuple

        One pass over the 4 interior nodes of a 4 x 4 grid at a stress of 1 MPa. The elastic
        stress is 100 Pa higher, so a node stops yielding when its excess is below -100 Pa.

        # Arguments
        - `excess`: stress minus yield stress of the first nodes [Pa]; the others are strong
        - `yielded`: nodes that yielded in the pass before
        - `yerrmax`: limit of the yield residual [Pa]

        # Returns
        - `(; closed, rms, peak, n_now)`: decision, yield residual and largest absolute
          difference [Pa], and number of nodes that yield after the pass
        """
        function adjust(excess; yielded=trues(4), yerrmax=100.0)
            stress = 1.0e6
            nodes = CartesianIndices((2:3, 2:3))[eachindex(excess)]
            COH = field(10 * stress)
            COH[nodes] .= stress .- excess
            YNY, YNY5, YERRNOD, DSY = field(false), field(false), zeros(1), field(0.0)
            YNY[nodes] .= yielded[eachindex(excess)]
            closed = Erebus.compute_nodal_adjustment!(
                field(1.0e19),
                field(1.0e21),
                field(0.0),
                field(1.0e10),
                field(0.0, 5),
                field(stress),
                field(0.0, 5),
                field(0.0, 5),
                COH,
                field(1.0e9),
                field(0.0),
                YNY,
                YNY5,
                YERRNOD,
                DSY,
                1.0e5,
                1;
                yerrmax=yerrmax,
            )
            return (; closed, rms=YERRNOD[1], peak=maximum(abs, DSY), n_now=count(YNY5))
        end

        # Root mean squares by hand; a residual of exactly 100 Pa is refused
        for (excess, rms, closed, n_now) in (
            ([150.0, 0.0, 0.0, 0.0], 75.0, true, 4),
            ([150.0], 150.0, false, 1),
            ([210.0, 0.0, 0.0, 0.0], 105.0, false, 4),
            ([120.0, 60.0, -60.0, -80.0], sqrt(7000.0), true, 4),
            ([110.0, 110.0, 110.0, 110.0], 110.0, false, 4),
            ([150.0, 0.0, 0.0, -150.0], sqrt(11250.0), false, 3),
            ([200.0, 0.0, 0.0, 0.0], 100.0, false, 4),
            ([199.9, 0.0, 0.0, 0.0], 99.95, true, 4),
        )
            pass = adjust(excess)
            @test isapprox(pass.rms, rms; rtol=1.0e-12)
            @test isapprox(pass.peak, maximum(abs, excess); rtol=1.0e-12)
            @test pass.closed == closed && pass.n_now == n_now
        end
        # A node that starts to yield counts like the nodes of the pass before
        starts = adjust([150.0, 0.0, 0.0, 150.0]; yielded=[true, true, true, false])
        @test isapprox(starts.rms, sqrt(11250.0); rtol=1.0e-12) && !starts.closed
        @test !adjust([150.0, 0.0, 0.0, 0.0]; yerrmax=74.0).closed
    end

    @testset "Nodes that can still reduce their excess stress" begin
        # (excess stress [Pa], s, node is free) for a viscosity range -5 <= s <= -1
        cases = (
            (1.0, 0.0, true),
            (-1.0, 0.0, false),
            (1.0, -3.0, true),
            (-1.0, -3.0, true),
            (1.0, -5.0, false),
            (-1.0, -5.0, true),
            (1.0, -1.0, true),
            (-1.0, -1.0, false),
        )
        c, s = [x[1] for x in cases], [x[2] for x in cases]
        s_min, s_max = fill(-5.0, 8), fill(-1.0, 8)
        free = Erebus._joint_free_nodes!([99], c, s, s_min, s_max)
        @test free == findall(x -> x[3], cases)
        size_of(c) = Erebus._joint_merit!(Int[], [3.0], [2.0], c, s, (; s_min, s_max))
        @test isapprox(size_of(2c).excess, sqrt(5 * 2.0^2); rtol=1.0e-14)
        @test isapprox(size_of(2c).excess_max, 2.0; rtol=1.0e-14)
        # A stress without a value counts also at a node that is not free
        c[2] = NaN
        @test isinf(size_of(c).excess) && isinf(size_of(c).excess_max)
        @test isapprox(size_of(c).flow_max, 1.5; rtol=1.0e-14)
    end

    @testset "Step rule of the Newton" begin
        trial(flow, excess) = (; flow, excess)
        front = [(1.0, 1.0), (0.5, 4.0)]
        limits = (1.0e3, 1.0e5)
        rule(t, alpha=1.0, full_steps=false) =
            Erebus._joint_step_accepted(t, front, alpha, full_steps, limits)
        # One residual can grow while the other falls below all earlier values
        @test rule(trial(0.9, 0.5)) && rule(trial(0.4, 50.0)) && rule(trial(900.0, 0.9))
        # No better than the first or the second earlier state in both residuals
        @test !rule(trial(1.0, 1.0)) && !rule(trial(0.6, 4.5)) && !rule(trial(1.1, 1.2))
        @test !rule(trial(0.4999, 5.0)) && rule(trial(0.4999, 5.0), 0.1)
        # No residual grows without limit, and full steps only need finite values
        @test !rule(trial(1.0e100, 0.5)) && !rule(trial(0.4, 1.0e6))
        @test rule(trial(1.0e100, 1.0e100), 1.0, true)
        @test !rule(trial(NaN, 0.5), 1.0, true) && !rule(trial(0.4, Inf), 1.0, true)
    end

    @testset "End of the Newton iteration" begin
        base = (;
            jacobian=(u, s, active) -> [2u[1];;],
            excess=(c, u, s) -> c,
            solve=(x, J, b) -> copyto!(x, J \ b),
            refresh=(u, s) -> false,
            s_min=Float64[],
            s_max=Float64[],
        )
        # Row scales far above those of the solution do not end the iteration early
        square = (;
            base...,
            residual=(r, u, s) -> (r[1]=u[1]^2 - 4.0; true),
            row_scales=(u, s) -> [u[1]^2 + 4.0],
        )
        u = [1.0e9]
        res = Erebus._joint_newton!(u, Float64[], square; max_it=60)
        @test res.closed && res.iterations > 25
        @test isapprox(u[1], 2.0; rtol=1.0e-7)

        # 20000 nodes that miss their strength by 0.009 Pa each are at the solution
        n = 20_000
        nodes = (;
            base...,
            residual=(r, u, s) -> (r[1]=0.0; true),
            excess=(c, u, s) -> fill!(c, 0.009),
            row_scales=(u, s) -> [1.0],
            s_min=fill(-1.0, n),
            s_max=zeros(n),
        )
        res = Erebus._joint_newton!([1.0], zeros(n), nodes; max_it=0)
        @test res.closed && isapprox(res.yield_residual, 0.009; rtol=1.0e-9)

        # A coefficient that is updated at the end of an iteration moves the solution
        level = Ref(4.0)
        frozen = (;
            square...,
            residual=(r, u, s) -> (r[1]=u[1]^2 - level[]; true),
            refresh=(u, s) -> (level[]=5.0 + u[1] / 10; true),
        )
        # The iteration goes on after the update, also with a Euclidean excess above 1 Pa
        many = (;
            frozen...,
            excess=nodes.excess,
            solve=(x, J, b) -> (x[1]=b[1] / J[1]; x),
            s_min=nodes.s_min,
            s_max=nodes.s_max,
        )
        for (prob, n_nodes) in ((frozen, 0), (many, n))
            u = [1.0]
            level[] = 4.0
            res = Erebus._joint_newton!(u, zeros(n_nodes), prob; max_it=60)
            @test res.closed
            @test isapprox(u[1]^2, 5.0 + u[1] / 10; rtol=1.0e-7)
        end

        # A singular matrix ends the iteration at the last state
        singular = (; square..., solve=(x, J, b) -> fill!(x, NaN))
        u = [3.0]
        res = Erebus._joint_newton!(u, Float64[], singular)
        @test !res.closed && res.iterations == 1
        @test isapprox(u[1], 3.0; rtol=1.0e-15) && isfinite(res.flow_residual)
        # That state counts as solved if its Euclidean excess is below 1 Pa
        for (excess, closed) in ((0.5, true), (2.0, false))
            near = (;
                singular...,
                residual=(r, u, s) -> (r[1]=0.0; true),
                excess=(c, u, s) -> fill!(c, excess),
                s_min=[-1.0],
                s_max=[0.0],
            )
            res = Erebus._joint_newton!([1.0], [0.0], near)
            @test res.closed == closed && res.iterations == 1
        end
        # An update that moves a state away from these limits lets the iteration go on, a
        # state that did not meet them ends it
        for (excess, iterations) in ((0.5, 2), (2.0, 1))
            source = Ref(0.0)
            moved = (;
                singular...,
                residual=(r, u, s) -> (r[1]=source[]; true),
                excess=(c, u, s) -> fill!(c, excess),
                refresh=(u, s) -> (source[]=1.0; true),
                s_min=[-1.0],
                s_max=[0.0],
            )
            res = Erebus._joint_newton!([1.0], [-0.5], moved; max_it=5)
            @test !res.closed && res.iterations == iterations
        end

        # Row scales far below those of the solution do not hide it: the residual 1.5e-8 of
        # the only step is above the limit in units of the first row scale 1, not of the last
        a = 1.5e-8
        growing = (;
            base...,
            residual=(r, u, s) -> (r[1]=(1 + a * u[1]) * u[1] - 1; true),
            jacobian=(u, s, active) -> [1 + 2a * u[1];;],
            row_scales=(u, s) -> [1 + abs((1 + a * u[1]) * u[1])],
        )
        res = Erebus._joint_newton!([0.0], Float64[], growing; max_it=1)
        @test res.closed && isapprox(res.flow_residual, a / 2; rtol=1.0e-6)
    end

    @testset "Coefficients are updated at the state that is kept" begin
        # The venting terms are read from the pressures of the last evaluation. Every step
        # away from u = 0 raises the excess, so the last evaluation is a rejected step.
        last_u = Ref(NaN)
        source = Ref(5.0e-9)
        prob = (;
            residual=(r, u, s) -> (last_u[]=u[1]; r[1]=source[]; true),
            excess=(c, u, s) -> fill!(c, 0.5 + abs(u[1])),
            row_scales=(u, s) -> [1.0],
            jacobian=(u, s, active) -> nothing,
            solve=(x, J, b) -> copyto!(x, [1.0, 0.0]),
            refresh=(u, s) -> (source[]=last_u[]; true),
            s_min=[-2.0],
            s_max=[0.0],
        )
        u = [0.0]
        res = Erebus._joint_newton!(u, [-1.0], prob)
        @test res.closed && isapprox(u[1], 0.0; atol=1.0e-15)
        @test isapprox(source[], 0.0; atol=1.0e-15)
        @test isapprox(res.flow_residual, 0.0; atol=1.0e-15)
        # An update that leaves no valid flow gives no solution and no old residual
        valid = Ref(true)
        broken = (;
            prob...,
            residual=(r, u, s) -> (r[1]=0.0; valid[]),
            excess=(c, u, s) -> fill!(c, 0.0),
            refresh=(u, s) -> (valid[]=false; true),
        )
        res = Erebus._joint_newton!([0.0], [-1.0], broken)
        @test !res.closed && isinf(res.flow_residual) && isinf(res.yield_residual)
        # Without coefficients to update, the end state needs 1 evaluation, not 2
        calls = Ref(0)
        fixed = (;
            prob...,
            residual=(r, u, s) -> (calls[]+=1; r[1]=0.0; true),
            excess=(c, u, s) -> fill!(c, 0.0),
            refresh=(u, s) -> false,
        )
        res = Erebus._joint_newton!([0.0], [-1.0], fixed)
        @test res.closed && calls[] == 2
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
        @test faces.n_open in 2:6 && size(faces.law, 1) == faces.n_open
        J = prob.jacobian(u, s, free)
        @test size(J) == (n + length(free), n + length(free))

        # Rows of 1 kind have 1 scale: momentum, continuity, Darcy and excess stress
        kinds = [collect(v:d:n) for v in 1:d]
        push!(kinds, collect((n + 1):(n + length(free))))
        peak = [maximum(abs, @view u[v:d:n]) for v in 1:d]
        rng = Random.Xoshiro(11)
        # Rounding of a residual is about 1e-13 of its row scale, amplified by 1 / 2h
        rounding = [1.0e-12 * maximum(@view prob.row_scales(u, s)[v:d:n]) for v in 1:d]
        push!(rounding, 1.0e-12 * maximum(state.grids.SII))
        function matches(slope, difference, h)
            for (rows, noise) in zip(kinds, rounding)
                atol = 2.0e-5 * maximum(abs, @view slope[rows]) + noise / h
                @test maximum(abs, difference[rows] .- slope[rows]) < atol
            end
        end
        for q in eachindex(free)
            h = 1.0e-4
            up, down = copy(s), copy(s)
            up[free[q]] += h
            down[free[q]] -= h
            matches(J[:, n + q], (residuals(u, up) .- residuals(u, down)) ./ 2h, h)
        end
        # Compaction moves pore fluid at a rate that falls with the viscosity. The term is
        # small, so it needs a larger change and nodes away from the open faces.
        h = 0.02
        up, down = copy(s), copy(s)
        up[free[end]] += h
        down[free[end]] -= h
        slope = J[:, n + lastindex(free)]
        difference = (residuals(u, up) .- residuals(u, down)) ./ 2h
        for v in (3, d)
            rows = v:d:n
            @test isapprox(difference[rows], slope[rows]; rtol=1.0e-3)
            @test count(!iszero, slope[rows]) in 1:4
        end
        @test isapprox(slope[3:d:n], -slope[d:d:n]; rtol=1.0e-12)
        for _ in 1:4
            step = [1.0e-6 * peak[mod1(k, d)] * randn(rng) for k in 1:n]
            if d == 6
                # The fluxes follow the pressures: their rows of J * step must vanish
                fluxes = [k for k in 1:n if mod1(k, 6) in (4, 5)]
                step[fluxes] .= 0.0
                step[fluxes] .= -(J[fluxes, fluxes] \ (J[fluxes, 1:n] * step))
            end
            slope = J[:, 1:n] * step
            matches(slope, (residuals(u .+ step, s) .- residuals(u .- step, s)) ./ 2, 1.0)
        end

        # The fracture blocks reproduce the Jacobian of the resistance Newton
        residuals(u, s)
        z() = zeros(size(state.grids.RX))
        J_hf = Erebus._assemble_hf_jacobian_and_rhs!(
            zeros(n), z(), z(), z(), z(), u, r, state, coords, cfg, ws
        )
        @test isapprox(faces.flow * faces.law, J_hf; rtol=1.0e-12)
        @test !isapprox(faces.flow * faces.law, 0.99 .* J_hf; rtol=1.0e-3)

        # The row of a cell that gives off all its water holds no Darcy flux
        if d == 4
            cfg_vent = override_config(cfg, Dict("venting.active" => true))
            flux_rows = [k for k in d:d:n if any(!iszero, @view J_hf[k, :])]
            ws.hydromech.vents.state[first(flux_rows) ÷ d] = Erebus.VENT_LIMITED
            J_vent = Erebus._assemble_hf_jacobian_and_rhs!(
                zeros(n), z(), z(), z(), z(), u, r, state, coords, cfg_vent, ws
            )
            faces = Erebus._joint_fracture_blocks((; ctx..., cfg=cfg_vent), u, d)
            @test isapprox(faces.flow * faces.law, J_vent; rtol=1.0e-12)
            @test !isapprox(J_vent, J_hf; rtol=1.0e-3)
        end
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
        n_open = n_faces = 0
        # Faces between 2 interior pressure cells: 8 x 7 along x and 7 x 8 along y
        for (R, R0, rows, columns, di, dj) in
            ((hm.rx_eff, g.RX, 2:9, 2:8, 0, 1), (hm.ry_eff, g.RY, 2:8, 2:9, 1, 0)),
            j in columns,
            i in rows

            over =
                (g.pf[i, j] + g.pf[i + di, j + dj] - g.pr[i, j] - g.pr[i + di, j + dj]) / 2
            strength = (g.TEN[i, j] + g.TEN[i - dj, j - di]) / 2
            x = max(over / strength - 1, 0.0)
            n_open += x > 0
            n_faces += 1
            @test isapprox(R[i, j] / R0[i, j], 1 / (1 + kappa * x); rtol=1.0e-4)
        end
        @test n_open == 2 && n_faces == 112
    end

    @testset "Rock and water volumes in the joint solve with steam loss" begin
        for darcy_elim in (true, false)
            state, coords, cfg, ws = threshold_column(; darcy_elim)
            g, hm, po = state.grids, ws.hydromech, cfg.poroelasticity
            k = CartesianIndex(5, 5)
            dof = hm.dof_per_node
            rock = dof * (LinearIndices(g.DMP)[k] - 1) + 3
            water = rock + dof - 3
            fill!(g.gx, 0.0)
            fill!(g.gy, 0.0)
            g.pr0[k] = g.pf0[k] = 0.0
            s = zeros(length(g.ETA))
            r = similar(ws.R)
            for mode in (:constant, :temperature)
                thermal = override_config(
                    cfg, Dict("thermodynamics.pore_properties" => mode)
                )
                ctx = Erebus._joint_context(
                    state,
                    coords,
                    thermal,
                    ws,
                    po.rx_floor_prefactor / po.k_frac_max,
                    0.05,
                    po.betasolid,
                    po.betafluid,
                )
                problem = Erebus._joint_grid_problem(ctx)
                # Volumes per million units of rock over one step. The two sources
                # can cancel in the rock row. Only the reaction supplies liquid.
                hm.steam_loss = zeros(size(g.DMP))
                for (solid, liquid, loss, net) in (
                    (0, 0, 0, 0),
                    (0, 0, 3, -3),
                    (2, -1, 0, 2),
                    (2, -1, 3, -1),
                    (2, -1, 2, 0),
                )
                    g.DMP[k] = solid * 1.0e-6 / state.dt
                    g.DQPF[k] = liquid * 1.0e-6 / state.dt
                    hm.steam_loss[k] = loss * 1.0e-6 / state.dt
                    @test problem.residual(r, copy(ws.S), s)
                    @test isapprox(ws.R[rock] * state.dt, net * 1.0e-6; atol=1.0e-18)
                    @test isapprox(ws.R[water] * state.dt, liquid * 1.0e-6; atol=1.0e-18)
                end
                hm.steam_loss[k] = -1.0e-6 / state.dt
                @test_throws DomainError problem.residual(r, copy(ws.S), s)
            end
        end
    end

    @testset "Both forms of the flow equations reach the same solution" begin
        solutions = map((true, false)) do darcy_elim
            state, coords, cfg, ws = threshold_column(; darcy_elim=darcy_elim)
            res = Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
            )
            @test res.plastic_converged && only(ws.joint.records).status === :accepted
            (;
                ETA=copy(state.grids.ETA),
                rx=copy(ws.hydromech.rx_eff),
                ry=copy(ws.hydromech.ry_eff),
                over=state.grids.pf .- state.grids.pr,
                flow=(state.grids.vx, state.grids.vy, state.grids.pr, state.grids.pf),
                record=only(ws.joint.records),
            )
        end
        four, six = solutions
        for r in (four.record, six.record)
            @test isapprox(r.yield_residual, 0.0; atol=0.01)
            @test isapprox(r.dlnR, 0.0; atol=1.0e-4)
            @test isapprox(r.dlnETA, 0.0; atol=1.0e-4)
        end
        @test isapprox(
            log.(four.ETA), log.(six.ETA); atol=1.0e-5, norm=x -> maximum(abs, x)
        )
        @test isapprox(log.(four.rx), log.(six.rx); atol=1.0e-5, norm=x -> maximum(abs, x))
        @test isapprox(log.(four.ry), log.(six.ry); atol=1.0e-5, norm=x -> maximum(abs, x))
        @test isapprox(four.over, six.over; atol=0.1, norm=x -> maximum(abs, x))
        for (a, b) in zip(four.flow, six.flow)
            @test isapprox(a, b; rtol=1.0e-4)
        end
        @test isapprox(four.record.growth, six.record.growth; rtol=1.0e-4)
    end

    """
        stalled_column(; no_strength=[], kwargs...) -> (state, coords, cfg, ws, options)

    Column state after the ordinary passes have given up, with the stored passes, and the
    options of the call of the joint solve that follows them. The basic nodes `no_strength`
    have neither cohesion nor friction.
    """
    function stalled_column(; no_strength=Tuple{Int,Int}[], kwargs...)
        state, coords, cfg, ws = threshold_column(; kwargs...)
        for (i, j) in no_strength
            state.grids.COH[i, j] = state.grids.FRI[i, j] = 0.0
        end
        dt = state.dt
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=dt, joint_newton=false
        )
        @test !res.plastic_converged && isempty(ws.joint.records)
        po = cfg.poroelasticity
        options = (;
            titer=1,
            iplast=res.n_plastic_passes,
            dt_step_initial=dt,
            cur_betasolid=po.betasolid,
            cur_betafluid=po.betafluid,
            r_floor=po.rx_floor_prefactor / po.k_frac_max,
            hf_tol=0.05,
        )
        return state, coords, cfg, ws, options
    end

    """
        fields(state, ws) -> Dict{String,Any}

    Copies of all arrays that a pass or a joint solve can change, and of the time step.
    """
    function fields(state, ws)
        out = Dict{String,Any}("dt" => state.dt, "YERRNOD" => copy(ws.YERRNOD))
        for (label, owner) in (
                ("grid", state.grids),
                ("work", ws.hydromech),
                ("vents", ws.hydromech.vents),
                ("relax", ws.hf_relax),
            ),
            name in fieldnames(typeof(owner))

            value = getfield(owner, name)
            if value isa Union{Array,BitArray}
                out["$label.$name"] = deepcopy(value)
            elseif value isa Union{Real,Symbol}
                out["$label.$name"] = value
            end
        end
        out["matrix"] = copy(ws.hydromech.L.cscmatrix)
        # Slots of the cycle tracker that no pass has filled hold no defined values
        cycle = ws.plastic_cycle
        filled = 1:min(cycle.npass, length(cycle.Y))
        out["cycle"] = deepcopy((
            cycle.npass, cycle.run, cycle.Y[filled], cycle.dt[filled], cycle.ring[filled]
        ))
        out["solution"] = copy(ws.S)
        out["right side"] = copy(ws.R)
        out["fractured cells"] = (copy(ws.fractured_cells), copy(ws.fractured_cells_prev))
        out["factorization"] = ws.hydromech_cache \ ws.R
        return out
    end

    """
        changed(a, b) -> Vector{String}

    Names of the entries of `fields` that differ in at least 1 bit.
    """
    function changed(a, b)
        return sort!([k for k in keys(a) if !isequal(a[k], b[k])])
    end

    @testset "A failed joint solve leaves the state as it was" begin
        # An unreachable limit rejects every confirming pass, max_it stops the Newton earlier
        cases = (
            (; label="no iteration", max_it=0, hf_tol=1.0e-300, limit=0.15, last=false),
            (; label="2 iterations", max_it=2, hf_tol=1.0e-300, limit=0.15, last=false),
            (; label="rejected", max_it=25, hf_tol=1.0e-300, limit=0.15, last=false),
            (; label="rejected, dt cut", max_it=25, hf_tol=0.05, limit=1.0e-3, last=true),
        )
        for case in cases, darcy_elim in (true, false)
            state, coords, cfg, ws, options = stalled_column(;
                darcy_elim=darcy_elim,
                overrides=Dict{String,Any}("solver.max_plastic_iterations" => 1200),
            )
            cfg = override_config(cfg, Dict("time.dxymax_fluid" => case.limit))
            options = (; options..., hf_tol=case.hf_tol)
            case.last && (options = (; options..., iplast=1200))
            before = fields(state, ws)
            n_tries = length(Erebus._joint_tries(ws.joint, 8))
            cache = ws.hydromech_cache
            out = Erebus._solve_joint_yield_fracture!(
                state, coords, cfg, ws; options..., max_it=case.max_it
            )
            after = fields(state, ws)
            @test out.status === :failed && out.pass === nothing
            @test isempty(changed(before, after)) && ws.hydromech_cache === cache
            record = only(ws.joint.records)
            # At most 3 recent passes and 8 of the whole history, each with 2 forms of the step
            @test record.status === :failed && record.starts == n_tries
            @test 6 < n_tries <= 22
            @test (record.iterations == 0) == (case.max_it == 0)

            # The next ordinary pass gives the same fields as in a run without the call
            other = stalled_column(;
                darcy_elim=darcy_elim,
                overrides=Dict{String,Any}("solver.max_plastic_iterations" => 1200),
            )
            for (s, w) in ((state, ws), (other[1], other[4]))
                Erebus._evaluate_coupled_hf_pass!(s, coords, other[3], w; other[5]...)
            end
            @test isempty(changed(fields(state, ws), fields(other[1], other[4])))
        end
    end

    @testset "An error in the code is not taken for a failed solve" begin
        state, coords, cfg, ws, options = stalled_column()
        ws.joint.best = ws.joint.best[1:10]
        before = fields(state, ws)
        @test_throws Exception Erebus._solve_joint_yield_fracture!(
            state, coords, cfg, ws; options...
        )
        @test isempty(changed(before, fields(state, ws)))
        @test isempty(ws.joint.records)
    end

    @testset "A start without a flow is skipped" begin
        state, coords, cfg, ws, options = stalled_column()
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :accepted
        g, hm = state.grids, ws.hydromech
        solution = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(solution, g, hm.rx_eff, hm.ry_eff, options.r_floor)
        # The matrix of the first start has no factorization, the second start is the solution
        Erebus._reset_joint_passes!(ws.joint, state.dt)
        Erebus._record_joint_pass!(ws.joint, fill(NaN, length(solution)), 1.0, state.dt)
        Erebus._record_joint_pass!(ws.joint, solution, 2.0, state.dt)
        eta = copy(g.ETA)
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        record = last(ws.joint.records)
        @test out.status === :accepted && record.start === :last && record.starts == 2
        @test isapprox(g.ETA, eta; rtol=1.0e-5)
    end

    @testset "A try starts from the state before the solve, not from that of the try before" begin
        state, coords, cfg, ws, options = stalled_column()
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :accepted
        g, hm = state.grids, ws.hydromech
        solution = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(solution, g, hm.rx_eff, hm.ry_eff, options.r_floor)
        # The solution moves the fluid by 0.0136 cells. With 3 times the resistance of the
        # open faces the first try exceeds the limit of 0.02 cells and cuts the time step
        wrong = copy(solution)
        faces = (length(g.ETA) + 1):length(solution)
        open_faces = filter(k -> solution[k] < -1.0e-6, faces)
        @test length(open_faces) == 2
        wrong[open_faces] .+= log(3.0)
        cfg = override_config(cfg, Dict("time.dxymax_fluid" => 0.02))
        dt = state.dt
        snapshot = Erebus._joint_snapshot(state, ws, options.iplast + 1)
        after = map(((solution,), (wrong,), (wrong, solution))) do starts
            Erebus._joint_restore!(state, ws, snapshot)
            Erebus._reset_joint_passes!(ws.joint, dt)
            for (k, x) in enumerate(starts)
                Erebus._record_joint_pass!(ws.joint, x, Float64(k), dt)
            end
            ctx = Erebus._joint_context(
                state,
                coords,
                cfg,
                ws,
                options.r_floor,
                0.05,
                options.cur_betasolid,
                options.cur_betafluid,
            )
            Erebus._joint_solve_from!(ctx, first(starts); full_steps=false, max_it=0)
            Erebus._evaluate_coupled_hf_pass!(
                state, coords, cfg, ws; options..., iplast=options.iplast + 1
            )
            cut = state.dt / dt
            Erebus._joint_restore!(state, ws, snapshot)
            out = Erebus._solve_joint_yield_fracture!(
                state, coords, cfg, ws; options..., max_it=0
            )
            (; out.status, cut, record=last(ws.joint.records), fields=fields(state, ws))
        end
        direct, failed, second = after
        @test direct.status === :accepted && isapprox(direct.cut, 1.0; rtol=1.0e-12)
        @test failed.status === :failed && failed.cut < 0.99
        @test second.status === :accepted && second.record.start === :last
        @test second.record.starts == 2
        # Also the time step is that of the solve that starts from the solution at once
        @test isempty(changed(direct.fields, second.fields))
        @test isapprox(second.fields["dt"], dt; rtol=1.0e-12)
    end

    @testset "A state without a value for a strength or a matrix is no solution" begin
        state, coords, cfg, ws, options = stalled_column()
        state.grids.COH[2, 2] = NaN
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :failed && only(ws.joint.records).status === :failed
        ctx = Erebus._joint_context(state, coords, cfg, ws, options.r_floor, 0.05, 0.0, 0.0)
        start = last(first(Erebus._joint_starts(ws.joint)))
        res = Erebus._joint_solve_from!(ctx, start; full_steps=false, max_it=1)
        @test !res.is_valid && isinf(res.yield_residual) && isfinite(res.flow_residual)
        A = copy(ws.hydromech.L.cscmatrix)
        A.nzval .= 0.0
        x = Erebus._joint_grid_problem(ctx).solve(zeros(size(A, 1)), A, ones(size(A, 1)))
        @test !any(isfinite, x) && length(x) == size(A, 1)
    end

    @testset "A viscosity that is not at rest is rejected (dt cut: $(cut))" for cut in (
        false, true
    )
        # Nothing yields in this state without gravity. 1 node has a strength of 50 Pa, less
        # than the yield limit, so with 1e-4 of its viscosity a pass meets both limits of the
        # loop, and only the new viscosity shows that the start is wrong.
        overpressure = 1.0e3
        state, coords, cfg, ws = threshold_column(; overpressure=overpressure, source=0.0)
        g = state.grids
        for field in (g.gx, g.gy)
            field .= 0.0
        end
        for field in (g.pr0, g.pf0, g.pr, g.pf)
            field .= cfg.geometry.psurface
        end
        g.pf0[7, 7] += overpressure
        g.pf[7, 7] += overpressure
        g.COH[4, 4] = 50.0
        g.FRI[4, 4] = 0.0
        cut && (cfg = override_config(cfg, Dict("time.dxymax_fluid" => 5.0e-7)))
        dt = state.dt
        po = cfg.poroelasticity
        r_floor = po.rx_floor_prefactor / po.k_frac_max
        ws.hydromech.rx_eff .= g.RX
        ws.hydromech.ry_eff .= g.RY
        g.ETA[4, 4] = 1.0e-4 * g.ETA0[4, 4]
        g.YNY[4, 4] = 1
        start = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(start, g, ws.hydromech.rx_eff, ws.hydromech.ry_eff, r_floor)
        Erebus._record_joint_pass!(ws.joint, start, 1.0, dt)
        solve(max_it) = Erebus._solve_joint_yield_fracture!(
            state,
            coords,
            cfg,
            ws;
            titer=1,
            iplast=1,
            dt_step_initial=dt,
            cur_betasolid=po.betasolid,
            cur_betafluid=po.betafluid,
            r_floor=r_floor,
            hf_tol=0.05,
            max_it=max_it,
        )
        @test solve(0).status === :failed
        @test isapprox(state.dt, dt; rtol=1.0e-14)
        # The Newton itself finds that the node does not yield
        @test solve(25).status === :accepted
        @test isapprox(state.dt / dt, cut ? 0.434 : 1.0; atol=0.01)
        record = last(ws.joint.records)
        @test isapprox(record.dlnETA, 0.0; atol=1.0e-6)
        @test isapprox(g.ETA[4, 4], g.ETA0[4, 4]; rtol=1.0e-6)
    end

    @testset "A node that cannot release its stress is rejected" begin
        # The viscosity limit keeps the stress of the weak nodes above their strength
        overrides = Dict{String,Any}("solver.etamin" => 5.0e19)
        runs = map((true, false)) do joint_newton
            state, coords, cfg, ws = threshold_column(; overrides=overrides)
            res = Erebus.solve_stokes_darcy!(
                state,
                coords,
                cfg,
                ws;
                titer=1,
                dt_step_initial=state.dt,
                joint_newton=joint_newton,
            )
            (; res, ws, fields=fields(state, ws))
        end
        @test !runs[1].res.plastic_converged && !runs[2].res.plastic_converged
        @test only(runs[1].ws.joint.records).status === :failed
        @test runs[1].res === runs[2].res
        @test isempty(changed(runs[1].fields, runs[2].fields))
    end

    @testset "A node above the yield limit is accepted with 3 others at the lowest viscosity" begin
        # 4 weak nodes stay at the viscosity limit, so the flow does not depend on their
        # strengths and each strength sets its excess stress
        state, coords, cfg, ws = threshold_column(;
            overrides=Dict{String,Any}("solver.etamin" => 1.0e19)
        )
        g = state.grids
        nodes = CartesianIndices((6:7, 6:7))
        fill!(g.TEN, 1.0e9)
        g.COH[nodes] .= 0.0
        g.FRI[nodes] .= 0.0
        po = cfg.poroelasticity
        options = (;
            titer=1,
            iplast=5,
            dt_step_initial=state.dt,
            cur_betasolid=po.betasolid,
            cur_betafluid=po.betafluid,
            r_floor=po.rx_floor_prefactor / po.k_frac_max,
            hf_tol=0.05,
        )
        start = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(start, g, g.RX, g.RY, options.r_floor)
        start[LinearIndices(g.ETA)[nodes]] .= log(1.0e19 / 1.0e20)
        ctx = Erebus._joint_context(
            state,
            coords,
            cfg,
            ws,
            options.r_floor,
            options.hf_tol,
            options.cur_betasolid,
            options.cur_betafluid,
        )
        snapshot = Erebus._joint_snapshot(state, ws, options.iplast + 1)
        flow = Erebus._joint_solve_from!(ctx, start; full_steps=false, max_it=0)
        stress = [Erebus._basic_node_sii(k[1], k[2], g.SXX, g.SXY, nothing) for k in nodes]
        Erebus._joint_restore!(state, ws, snapshot)
        @test flow.is_valid && all(>(1.0e4), stress)
        for (excess, status) in (
            ([150.0 20.0; 20.0 20.0], :accepted),
            ([90.0 90.0; 90.0 90.0], :accepted),
            ([210.0 20.0; 20.0 20.0], :failed),
        )
            g.COH[nodes] .= stress .- excess
            Erebus._reset_joint_passes!(ws.joint, state.dt)
            Erebus._record_joint_pass!(ws.joint, start, 1.0, state.dt)
            out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
            record = last(ws.joint.records)
            @test out.status === status && record.iterations == 0
            if status === :accepted
                rms = sqrt(sum(abs2, excess) / 4)
                @test isapprox(record.yield_residual, rms; rtol=1.0e-9)
                @test isapprox(maximum(g.DSY), maximum(excess); rtol=1.0e-9)
                @test record.n_yield == 4 && record.dlnR < 0.05 && record.dlnETA < 1.0e-3
            else
                @test isnan(record.yield_residual) && record.n_yield == 0
            end
            Erebus._joint_restore!(state, ws, snapshot)
        end
    end

    @testset "A solve that the passes close does not change ($(label))" for (
        label, overpressure, source, cut
    ) in (
        ("97 passes", 1.2e5, 1.7e-13, false), ("time step cut", 2.0e5, 3.0e-13, true)
    )
        runs = map((true, false)) do joint_newton
            state, coords, cfg, ws = threshold_column(;
                overpressure=overpressure, source=source
            )
            dt = state.dt
            res = Erebus.solve_stokes_darcy!(
                state,
                coords,
                cfg,
                ws;
                titer=1,
                dt_step_initial=dt,
                joint_newton=joint_newton,
            )
            (; res, ws, dt_ratio=state.dt / dt, fields=fields(state, ws))
        end
        @test runs[1].res.plastic_converged && isempty(runs[1].ws.joint.records)
        # Rounding decides how far the step is cut, between 0.79 and 0.82 of its length
        @test cut ? 0.7 < runs[1].dt_ratio < 0.9 : isapprox(runs[1].dt_ratio, 1; atol=1e-9)
        @test runs[1].res === runs[2].res
        @test isempty(changed(runs[1].fields, runs[2].fields))
    end

    @testset "The joint solve closes a state at the pass limit" begin
        passes, joint = map((false, true)) do joint_newton
            state, coords, cfg, ws = threshold_column(;
                overrides=Dict{String,Any}("solver.max_plastic_iterations" => 300)
            )
            res = Erebus.solve_stokes_darcy!(
                state,
                coords,
                cfg,
                ws;
                titer=1,
                dt_step_initial=state.dt,
                joint_newton=joint_newton,
            )
            (; res, records=ws.joint.records, residuals=copy(ws.YERRNOD))
        end
        @test !passes.res.plastic_converged && passes.res.n_plastic_passes == 300
        # The confirming pass is pass 301 and keeps the residuals of the 300 before it
        record = only(joint.records)
        @test joint.res.plastic_converged && joint.res.n_plastic_passes == 301
        @test record.status === :accepted && record.passes == 300
        @test record.n_yield == 2 && record.n_open == 2
        @test isequal(joint.residuals[1:300], passes.residuals[1:300])
        @test isapprox(joint.residuals[301], record.yield_residual; rtol=1.0e-12)
    end

    @testset "A confirming pass can accept an unfinished Newton" begin
        state, coords, cfg, ws, options = stalled_column(;
            overrides=Dict{String,Any}("solver.direct_solver" => :umfpack)
        )
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :accepted
        # With viscosities 2e-7 beside those of the solution, the flow residual is 20 times
        # the limit of the Newton, and all 3 values of the pass are within those of the loop
        g, hm = state.grids, ws.hydromech
        start = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(start, g, hm.rx_eff, hm.ry_eff, options.r_floor)
        start[findall(!iszero, vec(g.YNY5))] .+= 2.0e-7
        ctx = Erebus._joint_context(
            state,
            coords,
            cfg,
            ws,
            options.r_floor,
            0.05,
            options.cur_betasolid,
            options.cur_betafluid,
        )
        snapshot = Erebus._joint_snapshot(state, ws, options.iplast + 1)
        raw = Erebus._joint_solve_from!(ctx, start; full_steps=false, max_it=0)
        Erebus._joint_restore!(state, ws, snapshot)
        @test raw.is_valid && !raw.closed && raw.flow_residual > 1.0e-8
        Erebus._reset_joint_passes!(ws.joint, state.dt)
        Erebus._record_joint_pass!(ws.joint, start, 1.0, state.dt)
        before = ws.umfpack.solves
        out = Erebus._solve_joint_yield_fracture!(
            state, coords, cfg, ws; options..., max_it=0
        )
        residual = Erebus._relative_lse_residual(
            hm.L.cscmatrix, ws.S, ws.R; dof_stride=hm.dof_per_node
        )
        @test ws.umfpack.solves == before + 1
        @test residual <= ws.umfpack.max_after <= 1.0e-8
        record = last(ws.joint.records)
        @test out.status === :accepted && record.iterations == 0
        @test isapprox(record.yield_residual, 0.133; rtol=0.05)
        @test isapprox(record.dlnETA, 5.3e-4; rtol=0.05)
    end

    @testset "A smaller time step from the confirming pass" begin
        state, coords, cfg, ws, options = stalled_column()
        dt = state.dt
        # The flow of the solution moves the fluid by 0.0136 cells, 1.4 times this limit
        cfg = override_config(cfg, Dict("time.dxymax_fluid" => 0.0096))
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        record = only(ws.joint.records)
        @test out.status === :smaller_dt && record.status === :smaller_dt
        @test isapprox(state.dt / dt, 0.0096 / 0.01356; rtol=0.02)
        @test isapprox(record.dt, state.dt; rtol=1.0e-14)
        @test out.pass.merit > 1.0 && out.pass.valid
        # The recorded change of the viscosity is that from the solution to the new values
        other = stalled_column()
        Erebus._solve_joint_yield_fracture!(other[1:4]...; other[5]...)
        change = maximum(abs, log.(state.grids.ETA5 ./ other[1].grids.ETA))
        @test change > 0.1 && isapprox(record.dlnETA, change; rtol=1.0e-3)
    end

    """
        stressed_node(; factor) -> (state, coords, cfg, ws, k, options)

    State without gravity and overpressure in which only the basic node `k` yields: it holds
    an old stress of 150 Pa and has a strength of 75 Pa. The only stored pass has `factor`
    times the viscosity `G dt`, which halves the old stress at zero strain rate.
    """
    function stressed_node(; factor::Float64)
        state, coords, cfg, ws = threshold_column(; overpressure=0.0, source=0.0)
        g = state.grids
        for field in (g.gx, g.gy, g.DMP, g.DQPF, g.DT0)
            fill!(field, 0.0)
        end
        for field in (g.pr, g.pf, g.pr0, g.pf0)
            fill!(field, cfg.geometry.psurface)
        end
        k = CartesianIndex(4, 4)
        g.SXY0[k], g.COH[k], g.FRI[k], g.YNY[k] = 150.0, 75.0, 0.0, 1
        g.ETA[k] = factor * g.GGG[k] * state.dt
        r_floor = Erebus._start_hf_relax!(ws, state, cfg)
        Erebus._record_joint_pass!(ws.joint, ws.hf_relax.x, 1.0, state.dt)
        po = cfg.poroelasticity
        options = (;
            titer=1,
            iplast=2,
            dt_step_initial=state.dt,
            cur_betasolid=po.betasolid,
            cur_betafluid=po.betafluid,
            r_floor=r_floor,
            hf_tol=0.05,
        )
        return state, coords, cfg, ws, k, options
    end

    @testset "A cut time step passes the new viscosity on (weight $(etawt))" for etawt in (
        0.0, 0.99999
    )
        state, coords, cfg, ws, k, options = stressed_node(; factor=1.0)
        cfg = override_config(cfg, Dict("solver.etawt" => etawt))
        g = state.grids
        dt = state.dt
        # Fast metal droplets allow 0.4 of the time step
        subcycles = cfg.coreformation.max_subcycles * cfg.coreformation.cfl_settling
        state.accumulators.max_v_seg_prev = subcycles * coords.dx / (0.4 * dt)
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :smaller_dt && isapprox(state.dt / dt, 0.4; rtol=1.0e-3)
        # The confirming pass meets both limits of the loop with the viscosity of the longer
        # step, although the shorter one needs less than half of it
        record = only(ws.joint.records)
        @test out.pass.adjustment_ok && isapprox(out.pass.dlnR, 0.0; atol=0.05)
        @test isapprox(record.yield_residual, 4.2; atol=0.1)
        @test isapprox(record.dlnETA, 0.78; atol=0.01)
        # The next pass starts with the full new viscosity, not with the rejected one
        sxx = sum(g.SXX[i, j] for i in 4:5, j in 4:5) / 4
        gdt = g.GGG[k] * state.dt
        old = g.ETA[k] * exp(record.dlnETA)
        elastic = hypot(g.SXY[k], sxx) * (gdt + old) / old
        @test isapprox(g.ETA[k], gdt * 75.0 / (elastic - 75.0); rtol=1.0e-6)
        @test isapprox(g.YNY_inv_ETA, g.YNY ./ g.ETA; rtol=1.0e-12)
        @test count(!iszero, g.YNY) == g.YNY[k] == 1
        Erebus._evaluate_coupled_hf_pass!(state, coords, cfg, ws; options...)
        @test isapprox(ws.YERRNOD[2], 0.0; atol=0.5 * record.yield_residual)
    end

    @testset "The weight of the old viscosity does not hide a wrong one" begin
        # Without an iteration of the Newton the node keeps 10 times its viscosity
        for etawt in (0.0, 0.5, prevfloat(1.0))
            state, coords, cfg, ws, _, options = stressed_node(; factor=10.0)
            cfg = override_config(cfg, Dict("solver.etawt" => etawt))
            solve(max_it) = Erebus._solve_joint_yield_fracture!(
                state, coords, cfg, ws; options..., max_it=max_it
            )
            @test solve(0).status === :failed
            @test solve(25).status === :accepted
            @test isapprox(last(ws.joint.records).dlnETA, 0.0; atol=1.0e-4)
        end
    end

    @testset "Ordinary passes go on at the smaller time step" begin
        state, coords, cfg, ws = threshold_column(;
            dt=1.0e8,
            overpressure=1.5e5,
            source=1.5e-13,
            overrides=Dict{String,Any}("solver.plastic_stall_passes" => 10),
        )
        dt = state.dt
        po = cfg.poroelasticity
        # Fast metal droplets allow 0.4 of the time step from the first joint solve on
        subcycles = cfg.coreformation.max_subcycles * cfg.coreformation.cfl_settling
        calls = Int[]
        function hook(iplast)
            push!(calls, iplast)
            state.accumulators.max_v_seg_prev = subcycles * coords.dx / (0.4 * dt)
            return nothing
        end
        res = Erebus._solve_stokes_darcy_hf_loop!(
            state,
            coords,
            cfg,
            ws;
            titer=1,
            dt_step_initial=dt,
            cur_betasolid=po.betasolid,
            cur_betafluid=po.betafluid,
            joint_hook=hook,
        )
        records = ws.joint.records
        @test res.plastic_converged && isapprox(state.dt / dt, 0.4; atol=0.01)
        @test first(records).status === :smaller_dt && first(records).passes == calls[1]
        @test length(calls) == length(records)
        @test res.n_plastic_passes > calls[1] + 1
        # The end state meets both limits of the loop
        g = state.grids
        hm = ws.hydromech
        @test ws.YERRNOD[res.n_plastic_passes] < cfg.solver.yerrmax
        change = Erebus.hydrofracture_resistance_residual(
            hm.rx_raw, hm.ry_raw, hm.rx_eff, hm.ry_eff, g.RX, g.RY
        )
        @test isapprox(change, 0.0; atol=0.05)
    end

    @testset "Later starts close what the first one does not ($(name), full steps: $(full))" for (
        name, full, n_starts, stall, overpressure, limit, dt
    ) in (
        (:last, false, 2, 10, 6.0e5, 0.15, 2.0e8),
        (:oldest, false, 3, 10, 5.0e5, 0.15, 3.0e8),
        (:best, true, 4, 12, 6.0e5, 0.15, 2.0e8),
        (:last, true, 5, 12, 3.0e5, 0.15, 2.0e8),
    )
        # Few passes before the joint solve, so rounding does not decide which start closes
        state, coords, cfg, ws = threshold_column(;
            dt=dt,
            overpressure=overpressure,
            source=0.0,
            overrides=Dict{String,Any}("solver.plastic_stall_passes" => stall),
        )
        cfg = override_config(cfg, Dict("time.dxymax_fluid" => limit))
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=dt
        )
        record = only(ws.joint.records)
        @test res.plastic_converged && record.passes < 40
        @test (record.start, record.full_steps, record.starts) == (name, full, n_starts)
        @test isapprox(record.yield_residual, 0.0; atol=1.0)
        @test isapprox(record.dlnR, 0.0; atol=1.0e-3)
    end

    @testset "Growth of an error from pass to pass ($(label))" for (
        label, darcy_elim, etawt, floor_node
    ) in (
        ("4 unknowns", true, 0.0, false),
        ("6 unknowns", false, 0.0, false),
        ("half of the old viscosity", true, 0.5, false),
        ("node at the lowest viscosity", true, 0.0, true),
    )
        # A node without strength ends at the lowest viscosity, which no small change moves
        stalled = stalled_column(;
            darcy_elim=darcy_elim, no_strength=floor_node ? [(4, 4)] : Tuple{Int,Int}[]
        )
        state, coords, cfg, ws, options = stalled
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :accepted
        cfg = override_config(cfg, Dict("solver.etawt" => etawt))
        ctx = Erebus._joint_context(
            state,
            coords,
            cfg,
            ws,
            options.r_floor,
            options.hf_tol,
            options.cur_betasolid,
            options.cur_betafluid,
        )
        found = Erebus._joint_pass_growth(ctx)
        # The matrix is built from blocks of columns, their number does not matter
        @test isapprox(Erebus._joint_pass_growth(ctx; block=1).growth, found.growth)
        g = state.grids
        if floor_node
            # Rounding above the lowest viscosity does not free the node
            k = argmin(g.ETA5)
            @test isapprox(g.ETA5[k], cfg.solver.etamin; rtol=1.0e-12)
            old = g.ETA5[k]
            g.ETA5[k] = nextfloat(cfg.solver.etamin)
            # As an unknown it would change the growth by more than rounding
            @test isapprox(
                Erebus._joint_pass_growth(ctx).growth, found.growth; rtol=1.0e-12
            )
            g.ETA5[k] = old
        end
        hm = ws.hydromech
        nodes = findall(g.ETA5 .< 0.999 .* g.ETA0 .&& g.ETA5 .> 1.001 * cfg.solver.etamin)
        @test count(!iszero, g.YNY5) == length(nodes) + floor_node == found.n_yield
        faces = [
            (R, raw, k) for
            (R, raw, R0) in ((hm.rx_eff, hm.rx_raw, g.RX), (hm.ry_eff, hm.ry_raw, g.RY)) for
            k in findall(raw .< 0.999 .* R0)
        ]
        m = length(nodes)
        n = m + length(faces)
        @test n == m + 2 && m >= 1
        # 1 pass as a map of the log viscosities and log resistances, by central differences
        x0 = vcat(log.(g.ETA[nodes]), [log(raw[k]) for (_, raw, k) in faces])
        ETA, YNY = copy(g.ETA), copy(g.YNY)
        function pass(x)
            copyto!(g.ETA, ETA)
            copyto!(g.YNY, YNY)
            g.ETA[nodes] .= exp.(x[1:m])
            for (q, (R, _, k)) in enumerate(faces)
                R[k] = exp(x[m + q])
            end
            Erebus._evaluate_coupled_hf_pass!(state, coords, cfg, ws; options...)
            return vcat(log.(g.ETA5[nodes]), [log(raw[k]) for (_, raw, k) in faces])
        end
        h = 1.0e-6
        unit(q) = [k == q ? h : 0.0 for k in 1:n]
        J = hcat(((pass(x0 .+ unit(q)) .- pass(x0 .- unit(q))) ./ 2h for q in 1:n)...)
        @test isapprox(found.growth, maximum(real, eigvals(J)); rtol=1.0e-4)
        @test found.index == sign(det(I - J))
        @test found.n_tipping == count(q -> J[q, q] > 1.0, (m + 1):n)
        # The record belongs to the solve, which ran without a weight of the old viscosity
        record = only(ws.joint.records)
        @test isapprox(record.growth, found.growth; rtol=1.0e-12) === iszero(etawt)
        @test (record.index, record.n_tipping) == (found.index, found.n_tipping)
    end

    @testset "A solution whose growth cannot be computed stays accepted" begin
        state, coords, cfg, ws, options = stalled_column()
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :accepted
        ctx = Erebus._joint_context(state, coords, cfg, ws, options.r_floor, 0.05, 0.0, 0.0)
        ws.hydromech.L.cscmatrix.nzval .= 0.0
        found = Erebus._joint_pass_growth(ctx)
        @test isnan(found.growth) && found.index == 0
        @test (found.n_yield, found.n_open) == (2, 2)
        record(growth) = Erebus.JointSolveRecord(;
            timestep=1,
            titer=1,
            dt=1.0,
            passes=1,
            status=:accepted,
            starts=1,
            iterations=1,
            wall=0.0,
            growth=growth,
        )
        # A row reports the largest growth that is known
        summary = Erebus._joint_solve_summary([record(NaN), record(3.0), record(0.5)])
        @test isapprox(summary.growth, 3.0) && summary.n_unstable == 1
        @test isequal(Erebus._joint_solve_summary([record(NaN)]).growth, NaN)
    end

    @testset "The growth of a large problem is not computed" begin
        # A grid of 49 x 49 nodes that all yield has 2401 unknowns, more than the limit of 2000
        state, coords, cfg, ws = threshold_column(;
            overrides=Dict{String,Any}("grid.Nx" => 49, "grid.Ny" => 49)
        )
        g = state.grids
        g.YNY5 .= 1
        g.ETA5 .= 0.1 .* g.ETA0
        ctx = Erebus._joint_context(state, coords, cfg, ws, 0.0, 0.05, 0.0, 0.0)
        found = Erebus._joint_pass_growth(ctx)
        @test isnan(found.growth) && (found.index, found.n_tipping) == (0, 0)
        @test found.n_yield == 2401
        # The dense matrix alone would take 46 MB
        @test @allocated(Erebus._joint_pass_growth(ctx)) < 5.0e6

        # At the limit the growth is known, 1 unknown above it is not
        state, coords, cfg, ws, options = stalled_column()
        Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        record = only(ws.joint.records)
        ctx = Erebus._joint_context(
            state,
            coords,
            cfg,
            ws,
            options.r_floor,
            0.05,
            options.cur_betasolid,
            options.cur_betafluid,
        )
        n = record.n_yield + record.n_open
        at_limit = Erebus._joint_pass_growth(ctx; max_unknowns=n)
        @test n == 4 && isapprox(at_limit.growth, record.growth; rtol=1.0e-12)
        @test isnan(Erebus._joint_pass_growth(ctx; max_unknowns=n - 1).growth)
    end

    @testset "Faces close to their strength" begin
        state, coords, cfg, ws = threshold_column()
        g = state.grids
        g.TEN .= 1.0e5
        ctx = Erebus._joint_context(state, coords, cfg, ws, 0.0, 0.05, 0.0, 0.0)
        nv = ws.hydromech.dof_per_node
        # Overpressure of the 2 cells of 1 face along x, in units of the strength
        for (over, n_open, n_partly) in
            ((0.999, 0, 0), (1.001, 1, 1), (1.009, 1, 1), (1.011, 1, 0), (1.5, 1, 0))
            u = zeros(length(ws.S))
            for j in 5:6
                u[((j - 1) * coords.Ny1 + 4) * nv + nv] = over * 1.0e5 / Erebus.Kcont
            end
            faces = Erebus._joint_fracture_blocks(ctx, u, nv)
            @test faces.n_open == n_open
            @test faces.n_partly_open == n_partly
        end
    end

    @testset "Largest viscosity of a yielding node" begin
        joint(s; etamax) = Erebus._joint_viscosity(s, 1.0e25, 1.0e12, etamax)
        @test isapprox(joint(-0.1; etamax=1.0e24), 1.0e24; rtol=1.0e-12)
        @test isapprox(joint(-0.1; etamax=1.0e26), 1.0e25 * exp(-0.1); rtol=1.0e-12)
        @test isapprox(joint(0.0; etamax=1.0e24), 1.0e25; rtol=1.0e-12)
    end

    """
        vented_cell(source; conductance_factor=1.0) -> (state, coords, cfg, ws, cell, options)

    Column at rest at 1000 Pa, without gravity and overpressure. The surface cell `cell` has a
    tensile strength of 50 kPa and a fluid source [1/s], and it can vent. An open vent has the
    largest fracture permeability, times `conductance_factor`. The only stored pass is the
    elastic state with closed faces.
    """
    function vented_cell(source::Float64; conductance_factor=1.0)
        state, coords, cfg, ws = threshold_column(; overpressure=0.0, source=0.0)
        cfg = override_config(
            cfg,
            Dict(
                "venting.active" => true,
                "venting.mode" => "hydrofracture_gated",
                "venting.k_vent" => cfg.poroelasticity.k_frac_max,
                "venting.conductance_factor" => conductance_factor,
            ),
        )
        g, hm = state.grids, ws.hydromech
        foreach(f -> fill!(f, 0.0), (g.gx, g.gy, g.DMP, g.DQPF, g.DT0))
        foreach(f -> fill!(f, 1.0e3), (g.pr, g.pf, g.pr0, g.pf0))
        cell = CartesianIndex(5, 8)
        g.TEN[cell] = 5.0e4
        g.DQPF[cell] = source
        foreach(f -> fill!(f, 0.0), (g.qxD, g.qyD))
        set_vent_rates!(state, coords, cfg; hm.vents)
        hm.rx_eff .= g.RX
        hm.ry_eff .= g.RY
        po = cfg.poroelasticity
        options = (;
            titer=1,
            iplast=2,
            dt_step_initial=state.dt,
            cur_betasolid=po.betasolid,
            cur_betafluid=po.betafluid,
            r_floor=po.rx_floor_prefactor / po.k_frac_max,
            hf_tol=0.05,
        )
        start = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(start, g, hm.rx_eff, hm.ry_eff, options.r_floor)
        Erebus._reset_joint_passes!(ws.joint, state.dt)
        Erebus._record_joint_pass!(ws.joint, start, 1.0, state.dt)
        return state, coords, cfg, ws, cell, options
    end

    @testset "The vents of the joint problem follow its solution" begin
        for active in (true, false)
            state, coords, cfg, ws, cell, _ = vented_cell(0.0; conductance_factor=1.0e-5)
            cfg = override_config(cfg, Dict("venting.active" => active))
            g, vents, acc = state.grids, ws.hydromech.vents, state.accumulators
            ctx = Erebus._joint_context(state, coords, cfg, ws, 0.0, 0.05, 0.0, 0.0)
            prob = Erebus._joint_grid_problem(ctx)
            u = zeros(length(ws.S))
            nv = ws.hydromech.dof_per_node
            u[3:nv:end] .= 1.0e3 / Erebus.Kcont
            u[nv:nv:end] .= 1.0e3 / Erebus.Kcont
            # 60 kPa above the total pressure opens the crack of this cell alone
            u[LinearIndices(g.pf)[cell] * nv] = 6.1e4 / Erebus.Kcont
            vents.pores .= Inf
            @test prob.residual(zero(u), u, zeros(length(g.ETA)))
            @test all(iszero, vents.conductance)
            @test prob.refresh(u, zeros(length(g.ETA))) == active
            @test findall(!iszero, vents.conductance) == (active ? [cell] : [])
            @test vents.state[cell] == (active ? Erebus.VENT_OPEN : Erebus.VENT_CLOSED)
            active || continue
            # The cell also loses water through the rock. The vent gets what is left of its pores
            through_vent = g.S_vent_grid[cell]
            through_rock = Erebus._darcy_divergence(
                g.qxD,
                g.qyD,
                Tuple(cell)...,
                coords,
                cfg.geometry.spherical_flow,
                acc.xcenter,
                acc.ycenter,
            )
            @test through_vent > 0.0 && through_rock > 0.0
            for (share, expected) in
                ((0.5, Erebus.VENT_LIMITED), (-0.5, Erebus.VENT_CLOSED))
                vents.pores .= state.dt * (through_rock + share * through_vent)
                prob.refresh(u, zeros(length(g.ETA)))
                @test vents.state[cell] == expected
                @test isapprox(
                    g.S_vent_grid[cell], max(share, 0.0) * through_vent; rtol=1e-6
                )
            end
        end
    end

    @testset "Vents of an accepted solution stay as they are ($(label))" for (
        label, source, factor, status, open
    ) in (
        ("closed", 1.0e-15, 1.0, :accepted, false),
        # The open vent takes the overpressure below the strength, and the vent closes again
        ("no state of rest", 1.0e-14, 1.0, :failed, false),
        # A narrow vent leaves the overpressure above the strength
        ("open", 1.0e-14, 1.0e-5, :accepted, true),
    )
        state, coords, cfg, ws, cell, options = vented_cell(
            source; conductance_factor=factor
        )
        g = state.grids
        before = fields(state, ws)
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === status
        if status === :accepted
            # The source that no vent takes away raises the overpressure by 1.42e19 Pa s
            over = g.pf[cell] - g.pr[cell]
            @test isapprox(over, 1.4218e19 * (source - g.S_vent_grid[cell]); rtol=1.0e-3)
            is_above = over > 5.0e4
            @test is_above == open && !iszero(g.S_vent_grid[cell]) == open
            rate = copy(g.S_vent_grid)
            set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
            @test isapprox(g.S_vent_grid, rate; rtol=1.0e-5)
        else
            @test isempty(changed(before, fields(state, ws)))
            passes = map(1:3) do _
                Erebus._evaluate_coupled_hf_pass!(state, coords, cfg, ws; options...)
                g.pf[cell] - g.pr[cell]
            end
            @test isapprox(passes, [142.2e3, 113.5, 142.2e3]; rtol=0.01)
        end
    end

    @testset "An unfinished Newton counts when the outflow fits its pressures" begin
        # Without an iteration the vent opens after the flow of the try. The confirming pass
        # solves for the outflow of the open vent, so its overpressure is the exact one
        state, coords, cfg, ws, cell, options = vented_cell(
            1.0e-14; conductance_factor=1.0e-5
        )
        g = state.grids
        out = Erebus._solve_joint_yield_fracture!(
            state, coords, cfg, ws; options..., max_it=0
        )
        @test out.status === :accepted && only(ws.joint.records).iterations == 0
        over = g.pf[cell] - g.pr[cell]
        # The strength is 50 kPa, so the vent is open
        @test isapprox(over, 7.0971e4; rtol=1.0e-3)
        @test isapprox(over, 1.4218e19 * (1.0e-14 - g.S_vent_grid[cell]); rtol=1.0e-3)
    end

    @testset "A vent whose fracture closes in the last pass rejects the state" begin
        # The open vent keeps the overpressure at 69 kPa. The confirming pass cuts the step to
        # 1 %, and 2 kPa are left: the fracture closes, but the flow of the pass still had the
        # permeability of the open one, which is 100 times that of the rock
        state, coords, cfg, ws, cell, options = vented_cell(
            1.0e-14; conductance_factor=1.0e-5
        )
        cfg = override_config(
            cfg,
            Dict(
                "venting.mode" => "darcy_sink",
                "venting.k_vent" => 1.0e-11,
                "solver.dphimax" => 1.0e-5,
            ),
        )
        g, dt = state.grids, state.dt
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test state.dt < 0.02 * dt
        @test 100.0 < g.pf[cell] - g.pr[cell] < 5.0e3
        @test out.status === :smaller_dt
        used = g.S_vent_grid[cell]
        set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
        @test isapprox(used, 100.0 * g.S_vent_grid[cell]; rtol=1.0e-6)
        # The next pass takes the permeability of the closed fracture
        Erebus._evaluate_coupled_hf_pass!(state, coords, cfg, ws; options...)
        @test Erebus._vents_at_rest(state, coords, cfg, ws.hydromech)
    end

    @testset "The outflow of each vent is compared with its pressures" begin
        state, coords, cfg, ws, cell, _ = vented_cell(0.0; conductance_factor=1.0e-5)
        g, hm = state.grids, ws.hydromech
        other = CartesianIndex(cell[1], coords.Nx1 + 1 - cell[2])
        g.TEN[other] = 5.0e4
        at_rest() = Erebus._vents_at_rest(state, coords, cfg, hm)
        # Overpressure of the 2 cells in the pass and after it. The strength is 50 kPa
        for (pass, now, rests) in (
            ((0.0, 0.0), (4.9e4, 0.0), true),
            ((0.0, 0.0), (5.1e4, 0.0), false),
            ((5.1e4, 0.0), (4.9e4, 0.0), false),
            # As many vents are open as before, but not the same ones
            ((6.0e4, 0.0), (0.0, 6.0e4), false),
            ((6.0e4, 6.0e4), (6.0e4, 6.0e4), true),
            ((6.0e4, 6.0e4), (6.0e4, 5.5e4), false),
            # A change of 1e-3 is the limit
            ((6.0e4, 6.0e4), (6.0e4, 6.0054e4), true),
            ((6.0e4, 6.0e4), (6.0e4, 6.0066e4), false),
        )
            g.pf[cell], g.pf[other] = 1.0e3 .+ pass
            set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
            rate = copy(g.S_vent_grid)
            vents = map(>(0.0), (rate[cell], rate[other]))
            @test isequal(vents, map(>(5.0e4), pass))
            g.pf[cell], g.pf[other] = 1.0e3 .+ now
            @test at_rest() == rests
            @test isequal(g.S_vent_grid, rate)
        end
        # A change of 1e-6 of the largest outflow is the limit for a small vent
        g.pf[cell] = g.pf[other] = 6.1e4
        set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
        rate = g.S_vent_grid[other]
        g.pf[other] = 1.0e3
        for (share, rests) in ((9.0e-7, true), (1.1e-6, false), (Inf, false), (NaN, false))
            g.S_vent_grid[other] = share * rate
            @test at_rest() == rests
        end
        # The same limit holds for an open vent with 5e-6 of the largest outflow. A strength of
        # 0 would keep it closed
        P_vent = Erebus.compute_venting_pressure(
            g.tk1[other],
            state.accumulators.P_amb;
            species=cfg.venting.species,
            L_sub=cfg.venting.L_sublimation,
        )
        g.TEN[other], g.pr[other], g.pf[other] = 1.0, 0.0, P_vent + 0.3
        set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
        small = g.S_vent_grid[other]
        @test isapprox(small / rate, 0.3 / (6.1e4 - P_vent); rtol=1.0e-6)
        for (change, rests) in ((9.0e-7, true), (1.1e-6, false))
            g.S_vent_grid[other] = small + change * rate
            @test at_rest() == rests
        end
        # The pore water that a cell can give limits both rates
        g.pf[cell] = 6.1e4
        hm.vents.pores .= 1.0e-9
        set_vent_rates!(state, coords, cfg; hm.vents)
        @test isapprox(g.S_vent_grid[cell] * state.dt, 1.0e-9; rtol=1.0e-6)
        @test at_rest()
    end

    @testset "Which confirming passes are accepted" begin
        state, coords, cfg, ws, cell, _ = vented_cell(0.0; conductance_factor=1.0e-5)
        off = override_config(cfg, Dict("venting.active" => false))
        g = state.grids
        good = (; adjustment_ok=true, dlnR=0.01)
        accepted(pass, dlnETA, c) =
            Erebus._joint_pass_accepted(pass, dlnETA, state, coords, c, ws.hydromech, 0.05)
        # The vent of the pass was open, and at the new pressure it stays as it is or closes
        for (over_now, stays) in ((6.0e4, true), (5.5e4, false), (4.9e4, false))
            g.pf[cell] = 1.0e3 + 6.0e4
            set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
            g.pf[cell] = 1.0e3 + over_now
            @test accepted(good, 1.0e-4, cfg) === stays
            @test accepted(good, 1.0e-4, off)
        end
        # The pore water that a cell can give limits the outflow at both pressures
        g.pf[cell] = 1.0e3 + 5.5e4
        ws.hydromech.vents.pores .= 1.0e-9
        set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
        g.pf[cell] = 1.0e3 + 6.0e4
        @test accepted(good, 1.0e-4, cfg)
        fill!(ws.hydromech.vents.pores, Inf)
        @test !accepted(good, 1.0e-4, cfg)
        # Each of the 3 limits rejects on its own
        for (pass, dlnETA) in (
            ((; good..., adjustment_ok=false), 1.0e-4),
            ((; good..., dlnR=0.05), 1.0e-4),
            (good, 1.0e-3),
        )
            @test !accepted(pass, dlnETA, off)
        end
    end

    @testset "Which passes are stored" begin
        # The iterative solver has no joint solve, so its passes are not kept
        for (solver, kept) in (("direct", 3), ("iterative", 0))
            state, coords, cfg, ws = threshold_column(;
                overrides=Dict{String,Any}("solver.max_plastic_iterations" => 3)
            )
            cfg = override_config(
                cfg,
                Dict("solver.hydromech_solver" => solver, "solver.experimental" => true),
            )
            res = Erebus.solve_stokes_darcy!(
                state,
                coords,
                cfg,
                ws;
                titer=1,
                dt_step_initial=state.dt,
                joint_newton=false,
            )
            @test res.n_plastic_passes == 3 && !res.plastic_converged
            @test ws.joint.count == kept && length(ws.joint.passes) == kept
            @test length(ws.joint.spread) == kept
        end
    end

    @testset "Each loop starts with an empty store" begin
        state, coords, cfg, ws = threshold_column(;
            overrides=Dict{String,Any}("solver.max_plastic_iterations" => 3)
        )
        counts = map(1:2) do titer
            dt = state.dt
            res = Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer, dt_step_initial=dt, joint_newton=false
            )
            # A smaller time step would also empty the store
            @test res.n_plastic_passes == 3 && isapprox(state.dt, dt; rtol=1.0e-14)
            (ws.joint.count, first.(ws.joint.spread))
        end
        @test counts[1] == (3, [1, 2, 3])
        @test counts[2] == (3, [1, 2, 3])
    end

    @testset "The configuration sets the size of the store (further starts: $(n))" for n in
                                                                                       (
        0, 2
    )
        state, coords, cfg, ws = threshold_column(;
            overrides=Dict{String,Any}(
                "solver.max_plastic_iterations" => 11, "solver.joint_spread_starts" => n
            ),
        )
        res = Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt, joint_newton=false
        )
        @test res.n_plastic_passes == 11 && ws.joint.count == 11
        @test first.(ws.joint.spread) == (n == 0 ? Int[] : [4, 8])
    end

    @testset "Order of the starts" begin
        store = Erebus.JointSolveWorkspace()
        @test isempty(Erebus._joint_starts(store))
        put!(k, merit; dt=1.0) =
            Erebus._record_joint_pass!(store, [Float64(k)], merit, dt; n_keep=5)
        starts() = [name => only(x) for (name, x) in Erebus._joint_starts(store)]
        put!(1, 9.0)
        @test isequal(starts(), [:best => 1.0])
        put!(2, 8.0)
        put!(3, 8.5)
        @test isequal(starts(), [:best => 2.0, :last => 3.0, :oldest => 1.0])
        # Only the last 5 passes stay, the best one stays for longer
        foreach(k -> put!(k, 10.0 + k), 4:9)
        @test isequal(starts(), [:best => 2.0, :last => 9.0, :oldest => 5.0])
        @test length(store.passes) == 5
        # A change of the time step empties the store
        put!(10, 7.0; dt=0.5)
        put!(11, 7.5; dt=0.5)
        @test isequal(starts(), [:best => 10.0, :last => 11.0])
    end

    @testset "A spread pass closes what the three starts do not" begin
        state, coords, cfg, ws, options = stalled_column()
        out = Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        @test out.status === :accepted
        g, hm = state.grids, ws.hydromech
        solution = zeros(length(g.ETA) + 2length(g.RX))
        Erebus._hf_pack!(solution, g, hm.rx_eff, hm.ry_eff, options.r_floor)
        eta = copy(g.ETA)
        # Only pass 16 leads to a flow, and it is older than the last 80 passes
        Erebus._reset_joint_passes!(ws.joint, state.dt)
        for k in 1:100
            x = k == 16 ? copy(solution) : fill(NaN, length(solution))
            k == 16 || (x[1] = k)
            merit = k == 90 ? 1.0 : 2.0
            Erebus._record_joint_pass!(ws.joint, x, merit, state.dt)
        end
        @test !any(x -> isequal(x, solution), ws.joint.passes)
        before = fields(state, ws)
        off = override_config(cfg, Dict("solver.joint_spread_starts" => 0))
        out = Erebus._solve_joint_yield_fracture!(state, coords, off, ws; options...)
        record = last(ws.joint.records)
        @test out.status === :failed && record.starts == 6 && record.start === :none
        @test isempty(changed(before, fields(state, ws)))
        # Passes 96, 88, 72, 64, 48, 40 and 24 fail first, each in both forms of the step
        logs, out = Test.collect_test_logs() do
            return Erebus._solve_joint_yield_fracture!(state, coords, cfg, ws; options...)
        end
        record = last(ws.joint.records)
        @test out.status === :accepted && record.start === :spread_16
        @test !record.full_steps && record.starts == 21
        line = only(l for l in logs if l.message == "joint yield-fracture solve").kwargs
        @test line[:failed_starts] == 20
        @test line[Symbol("rec.start")] === :spread_16
        @test isapprox(g.ETA, eta; rtol=1.0e-5)
        found = Erebus._joint_solve_summary(ws.joint.records[(end - 1):end])
        @test found.n_failed_starts == 26 && found.starts == "spread_16"
    end

    @testset "A solve that a recent pass closes is the same without spread starts" begin
        runs = map((0, 8)) do n
            state, coords, cfg, ws = threshold_column(;
                dt=2.0e8,
                overpressure=6.0e5,
                source=0.0,
                overrides=Dict{String,Any}(
                    "solver.plastic_stall_passes" => 12, "solver.joint_spread_starts" => n
                ),
            )
            res = Erebus.solve_stokes_darcy!(
                state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
            )
            (; res, record=only(ws.joint.records), data=fields(state, ws))
        end
        a, b = runs
        @test a.record.status === :accepted && a.record.starts > 1
        @test isequal(a.res, b.res) && isempty(changed(a.data, b.data))
        names = filter(!=(:wall), fieldnames(Erebus.JointSolveRecord))
        @test all(f -> isequal(getfield(a.record, f), getfield(b.record, f)), names)
    end

    @testset "Order of the tries" begin
        store = Erebus.JointSolveWorkspace()
        put!(k, x, merit) =
            Erebus._record_joint_pass!(store, [Float64(x)], merit, 1.0; n_spread=2)
        foreach(k -> put!(k, k, k == 3 ? 1.0 : 2.0), 1:8)
        tries = Erebus._joint_tries(store, 2)
        three = [:best, :last, :oldest]
        @test [t.name for t in tries] == [three; three; [:spread_6, :spread_6, :spread_4, :spread_4]]
        @test [t.full_steps for t in tries] == Bool[0, 0, 0, 1, 1, 1, 0, 1, 0, 1]
        # Passes that repeat with period 4: pass 1 is the oldest, 2 the best, 4 the last,
        # so 3 is the only further state, and it is tried once
        store = Erebus.JointSolveWorkspace()
        foreach(k -> put!(k, mod1(k, 4), mod1(k, 4) == 2 ? 1.0 : 2.0), 1:4)
        store.spread = [k => [Float64(mod1(k, 4))] for k in 1:16]
        @test isequal(Erebus._joint_spread_starts(store, 8), [:spread_15 => [3.0]])
        # Equal passes in the old half: the one other old pass stays among the starts
        store = Erebus.JointSolveWorkspace()
        state_of(k) = k <= 128 && k % 16 == 0 && k != 32 ? k + 128 : k
        for k in 1:257
            merit = k == 245 ? 1.0 : 2.0
            Erebus._record_joint_pass!(store, [Float64(state_of(k))], merit, 1.0)
        end
        numbers = [Int(only(x)) for (name, x) in Erebus._joint_spread_starts(store, 8)]
        @test length(numbers) == 8 && issorted(numbers; rev=true) && allunique(numbers)
        @test first(numbers) == 256 && last(numbers) == 32
    end

    @testset "Passes spread over the history" begin
        store = Erebus.JointSolveWorkspace()
        # The loop passes the same array each time, so the store needs copies
        x = [0.0]
        function put!(k; dt=1.0, n=8)
            x[1] = k
            Erebus._record_joint_pass!(store, x, 1.0 + k, dt; n_spread=n)
        end
        unsound = Any[]
        for k in 1:2000
            put!(k)
            held = first.(store.spread)
            picked = [Int(only(x)) for (name, x) in Erebus._joint_spread_starts(store, 8)]
            listed = [Int(only(x)) for (name, x) in Erebus._joint_starts(store)]
            sound =
                min(k, 8) <= length(held) <= 16 &&
                all(isequal(only(x), Float64(n)) for (n, x) in store.spread) &&
                issorted(picked; rev=true) &&
                allunique(picked) &&
                isempty(intersect(picked, listed))
            if k > 200
                # A pass that is among the first 3 starts is not listed again
                gaps = diff(sort!([0; picked; listed; k]))
                sound = sound && 6 <= length(picked) <= 8 && maximum(gaps) <= k / 4
            end
            sound || push!(unsound, (k, held, picked))
        end
        @test isempty(unsound)
        @test length(store.spread) == 15 && first(store.spread[1]) == 128
        @test isempty(Erebus._joint_spread_starts(store, 0))
        @test [k for (k, x) in Erebus._joint_spread_starts(store, 1)] == [:spread_1920]
        @test first(first(Erebus._joint_spread_starts(store, 8))) === :spread_1920
        # A change of the time step empties the store, without spread starts it stays empty
        put!(1; dt=0.5)
        @test isequal(only(store.spread), 1 => [1.0])
        store = Erebus.JointSolveWorkspace()
        foreach(k -> put!(k; n=0), 1:20)
        @test isempty(store.spread) && store.count == 20
    end

    @testset "Data of the validation figures" begin
        host = Module(:YieldFractureFigureData)
        Core.eval(host, :(include(path) = Base.include($host, path)))
        script = joinpath(
            @__DIR__, "..", "scripts", "export_validation_yield_fracture_data.jl"
        )
        Base.include(host, script)
        mktempdir() do dir
            for name in (:export_face, :export_node, :export_column)
                Base.invokelatest(getfield(host, name), dir)
            end
            rows(file) = split.(readlines(joinpath(dir, file))[2:end], ",")
            series(file, name) = [parse(Float64, r[3]) for r in rows(file) if r[1] == name]
            for name in ("newton_closed", "newton_partly", "newton_open")
                @test isapprox(series("face_paths.csv", name)[end], 0.0; atol=1.0e-8)
            end
            for name in ("yielding", "lower", "upper")
                @test isapprox(series("node_paths.csv", name)[end], 0.0; atol=1.0e-8)
            end
            passes = series("face_paths.csv", "passes_partly")
            @test isapprox(passes[3] / passes[2], 22.057; rtol=1.0e-2)
            @test isapprox(
                passes[end],
                -log(threshold_face_roots(0.05, 0.8; kappa=1000.0)[2]);
                rtol=1.0e-12,
            )
            residuals = [parse(Float64, r[3]) for r in rows("column_newton.csv")]
            @test isapprox(residuals[end], 0.0; atol=1.0)
            @test residuals[1] > 100.0 && length(rows("column_passes.csv")) > 1000
        end
    end

    @testset "Joint solves in the telemetry row" begin
        state, coords, cfg, ws = threshold_column()
        Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
        )
        record = only(ws.joint.records)
        io = IOBuffer()
        cfg = override_config(cfg, Dict("output.mode" => "telemetry"))
        for _ in 1:2
            Erebus.advance_step_diagnostics!(
                state, coords, cfg, ws; output_path=mktempdir(), telemetry_io=io
            )
        end
        rows = [split(line, ",") for line in eachline(seekstart(io))]
        names = split(Erebus._telemetry_header(), ",")
        value(row, name) = row[only(findall(==(name), names))]
        counts = ["solves", "failed", "unstable", "partly_open", "tipping"]
        @test all(row -> length(row) == length(names), rows)
        @test isequal(
            [parse(Int, value(rows[1], "n_joint_" * name)) for name in counts],
            [1, 0, record.growth > 1.0, record.n_partly_open, record.n_tipping],
        )
        growth = parse(Float64, value(rows[1], "joint_growth_max"))
        @test isapprox(growth, record.growth; rtol=1.0e-12)
        @test parse(Int, value(rows[1], "n_joint_failed_starts")) == record.starts - 1
        @test value(rows[1], "joint_starts") == string(record.start)
        @test value(rows[2], "joint_starts") == "none"
        # Each solve is counted in 1 row
        @test isempty(ws.joint.records) && parse(Int, value(rows[2], "n_joint_solves")) == 0
        # Without a telemetry file the records are dropped at the end of a step
        push!(ws.joint.records, record)
        Erebus.advance_step_diagnostics!(state, coords, cfg, ws; output_path=mktempdir())
        @test isempty(ws.joint.records)
        # A new grid drops the stored passes and keeps the records for the next row
        push!(ws.joint.records, record)
        @test ws.joint.count == record.passes
        Erebus.reset_workspaces_for_grid!(ws, coords, cfg, length(state.markers))
        @test ws.joint.count == 0 && only(ws.joint.records) === record
    end

    @testset "Summary of several joint solves" begin
        record(status, growth, n_partly_open, n_tipping; start=:none, starts=1) =
            Erebus.JointSolveRecord(;
                timestep=1,
                titer=1,
                dt=1.0,
                passes=1,
                status,
                starts,
                iterations=1,
                wall=0.0,
                growth,
                n_partly_open,
                n_tipping,
                start,
            )
        records = [
            record(:accepted, 22.0, 3, 1; start=:best),
            record(:failed, NaN, 0, 0; starts=22),
            record(:accepted, 0.5, 5, 0; start=:spread_128, starts=9),
            record(:smaller_dt, NaN, 0, 0; start=:oldest, starts=3),
            record(:accepted, 1.5, 0, 4; start=:best, starts=4),
            record(:failed, NaN, 0, 0),
            record(:failed, NaN, 0, 0),
        ]
        found = Erebus._joint_solve_summary(records)
        @test (found.n_solves, found.n_failed, found.n_unstable) == (7, 3, 2)
        @test (found.n_partly_open, found.n_tipping) == (5, 4)
        # A failed solve has no start that won: 0 + 22 + 8 + 2 + 3 + 1 + 1
        @test found.n_failed_starts == 37
        @test found.starts == "best+spread_128+oldest"
        @test Erebus._joint_solve_summary(records[2:2]).starts == "none"
        @test isapprox(found.growth, 22.0; rtol=1.0e-12)
        @test isapprox(Erebus._joint_solve_summary(records[2:2]).growth, 0.0; atol=1.0e-15)
        # Values follow the names of the header, not their order in the summary
        mktempdir() do dir
            io = Erebus.init_telemetry(dir)
            shuffled = (; (k => found[k] for k in reverse(keys(found)))...)
            Erebus.stream_telemetry_row!(io, 1, zeros(14)...; joint=shuffled)
            close(io)
            names, values = split.(readlines(joinpath(dir, "telemetry.csv")), ",")
            @test names[end] == "joint_starts" && values[end] == found.starts
            row = Dict(names[1:(end - 1)] .=> parse.(Float64, values[1:(end - 1)]))
            for (name, value) in (
                "n_joint_solves" => 7.0,
                "n_joint_failed" => 3.0,
                "n_joint_unstable" => 2.0,
                "n_joint_partly_open" => 5.0,
                "n_joint_tipping" => 4.0,
                "joint_growth_max" => 22.0,
                "n_joint_failed_starts" => 37.0,
            )
                @test isapprox(row[name], value; rtol=1.0e-12)
            end
        end
    end
end
