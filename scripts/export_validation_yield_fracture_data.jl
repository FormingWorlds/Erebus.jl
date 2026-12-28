#!/usr/bin/env julia
# Write the data of the yielding and fracture validation figures as CSV files into a folder.
# Usage: julia --project=. scripts/export_validation_yield_fracture_data.jl <output_dir>

using Erebus
using Logging

include(joinpath(@__DIR__, "..", "benchmarks", "validation_yield_fracture_solve.jl"))
using .YieldFractureSolveValidation:
    single_node_problem, threshold_column, threshold_face_problem, threshold_face_roots

"""
    write_rows(path, header, rows)

Write `rows`, a vector of tuples, to the CSV file `path` below the `header` line.
"""
function write_rows(path, header, rows)
    open(path, "w") do io
        println(io, header)
        return foreach(row -> println(io, join(row, ",")), rows)
    end
    return path
end

"""
    newton_states(prob, u, s) -> Vector

States `(u, s)` of a joint Newton solve: 1 per iteration, and the end state.
"""
function newton_states(prob, u, s)
    states = []
    traced = merge(prob, (; jacobian=function (u, s, active)
        push!(states, (copy(u), copy(s)))
        return prob.jacobian(u, s, active)
    end))
    Erebus._joint_newton!(u, s, traced)
    return push!(states, (u, s))
end

"""
    export_face(dir)

Column with 1 fracture face: resistance after a pass against the resistance before it, and
the error `abs(ln(r / r_exact))` of 3 Newton solves and of ordinary passes that start next
to the partly open solution.
"""
function export_face(dir)
    r_drain, kappa, T = 0.05, 1000.0, 5.0e4
    prob, flow, r_face = threshold_face_problem(r_drain, 1.6 * T, T; kappa=kappa)
    roots = threshold_face_roots(r_drain, 0.8; kappa=kappa)
    r = exp10.(range(-3.2, 0.2; length=1201))
    write_rows(joinpath(dir, "face_map.csv"), "r_before,r_after", zip(r, r_face.(flow.(r))))
    rows = Tuple{String,Int,Float64}[]
    names = ("closed", "partly", "open")
    write_rows(joinpath(dir, "face_roots.csv"), "name,r", zip(names, roots))
    for (name, r_start, r_exact) in zip(names, (0.9, 0.148, 0.002), roots)
        for (k, (u, _)) in enumerate(newton_states(prob, flow(r_start), Float64[]))
            push!(rows, ("newton_$name", k - 1, abs(log(r_face(u) / r_exact))))
        end
    end
    r_pass = roots[2] * exp(1.0e-6)
    for k in 0:10
        push!(rows, ("passes_partly", k, abs(log(r_pass / roots[2]))))
        r_pass = r_face(flow(r_pass))
    end
    return write_rows(joinpath(dir, "face_paths.csv"), "path,iteration,error", rows)
end

"""
    export_node(dir)

One node with a given strain rate: relative viscosity error against the Newton iteration.
"""
function export_node(dir)
    base = (; gdt=1.0e20, eta0=1.0e21, stress_el=3.0e5, etamin=1.0e12, etamax=1.0e23)
    cases = (
        ("yielding", (; base..., strength=1.0e5), 5.0e19),
        ("lower", (; base..., gdt=1.0e16, strength=10.0), 1.0e12),
        ("upper", (; base..., eta0=1.0e24, strength=2.9975e5), 1.0e23),
    )
    rows = Tuple{String,Int,Float64}[]
    for (name, p, eta_exact) in cases
        prob, eta, _ = single_node_problem(; p...)
        for (k, (_, s)) in enumerate(newton_states(prob, [1.0], [0.0]))
            push!(rows, (name, k - 1, abs(eta(s[1]) / eta_exact - 1)))
        end
    end
    return write_rows(joinpath(dir, "node_paths.csv"), "case,iteration,error", rows)
end

"""
    export_column(dir)

State that the ordinary passes do not close: yield residual [Pa] of each pass, and of the
joint Newton after each iteration, in the first try of [`Erebus._joint_tries`](@ref) that
converges.
"""
function export_column(dir)
    state, coords, cfg, ws = threshold_column()
    res = Erebus.solve_stokes_darcy!(
        state, coords, cfg, ws; titer=1, dt_step_initial=state.dt, joint_newton=false
    )
    res.plastic_converged && error("the ordinary passes close this state")
    n = res.n_plastic_passes
    write_rows(
        joinpath(dir, "column_passes.csv"), "pass,yield_residual", zip(1:n, ws.YERRNOD[1:n])
    )
    po = cfg.poroelasticity
    r_floor = po.rx_floor_prefactor / po.k_frac_max
    ctx = Erebus._joint_context(
        state, coords, cfg, ws, r_floor, 0.05, po.betasolid, po.betafluid
    )
    snapshot = Erebus._joint_snapshot(state, ws, n)
    # Result of the Newton in try `t`, stopped after `max_it` iterations
    function newton(t, max_it)
        out = Erebus._joint_solve_from!(ctx, t.x0; full_steps=t.full_steps, max_it=max_it)
        Erebus._joint_restore!(state, ws, snapshot)
        return out
    end
    # Rounding decides which passes are stored, and not every one leads to a solution
    tries = Erebus._joint_tries(ws.joint, cfg.solver.joint_spread_starts)
    k = findfirst(t -> newton(t, 25).closed, tries)
    isnothing(k) && error("the joint solve does not close this state")
    rows = map(0:newton(tries[k], 25).iterations) do max_it
        out = newton(tries[k], max_it)
        return (max_it, out.iterations, out.yield_residual, out.flow_residual)
    end
    header = "max_it,iterations,yield_residual,flow_residual"
    return write_rows(joinpath(dir, "column_newton.csv"), header, rows)
end

if abspath(PROGRAM_FILE) == @__FILE__
    length(ARGS) == 1 ||
        error("usage: export_validation_yield_fracture_data.jl <output_dir>")
    mkpath(ARGS[1])
    with_logger(ConsoleLogger(stderr, Logging.Warn)) do
        return foreach(f -> f(ARGS[1]), (export_face, export_node, export_column))
    end
end
