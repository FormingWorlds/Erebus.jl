# Joint Newton solve of the flow, the viscosity of yielding nodes and the resistance of
# fractured faces, for states that the ordinary passes of the coupled loop do not close.

"""
    _joint_viscosity_bounds(eta0, etamin, etamax) -> Tuple{Float64,Float64}

Range of `s = ln(eta / eta0)` of a yielding node. The upper end is 0 unless `etamax` is
below `eta0`. The lower end stays below `-1e-12`, the value that marks a yielding node in
[`_joint_viscosity`](@ref), so a node with `eta0 <= etamin` can still yield.

# Arguments
- `eta0`: viscosity of the node without yielding [Pa s]
- `etamin`, `etamax`: viscosity limits of a yielding node [Pa s]

# Returns
- `(lower, upper)`: limits of `s`
"""
function _joint_viscosity_bounds(
    eta0::Real, etamin::Real, etamax::Real
)::Tuple{Float64,Float64}
    upper = min(0.0, log(etamax / eta0))
    lower = min(log(etamin / eta0), upper, -2.0e-12)
    return (lower, upper)
end

"""
    _joint_free_nodes!(free, c, s, s_min, s_max) -> free

Collect the nodes whose viscosity can still reduce the excess stress `c`: a node without
yielding that is above its strength, a yielding node inside its viscosity range, and a node
at a viscosity limit whose stress pulls it back into the range.

# Arguments
- `free`: node indices, overwritten
- `c`: stress minus strength at the nodes [Pa]
- `s`: `ln(eta / eta0)` at the nodes, 0 without yielding
- `s_min`, `s_max`: limits of `s` of a yielding node

# Returns
- `free`
"""
function _joint_free_nodes!(free::Vector{Int}, c, s, s_min, s_max)
    empty!(free)
    @inbounds for k in eachindex(c, s, s_min, s_max)
        is_free = if s[k] >= 0.0
            c[k] > 0.0
        elseif s[k] <= s_min[k]
            c[k] < 0.0
        else
            s[k] < s_max[k] || c[k] > 0.0
        end
        is_free && push!(free, k)
    end
    return free
end

"""
    _joint_merit!(free, r, scales, c, s, prob) -> NamedTuple

Size of the 2 residuals of the joint problem: the row-scaled flow residual and the excess
stress of the free nodes, which are collected in `free`. The excess is infinite if any node
has a stress or a strength without a finite value.

# Arguments
- `free`: node indices, overwritten by [`_joint_free_nodes!`](@ref)
- `r`, `scales`: flow residual and its row scales
- `c`: stress minus strength at the nodes [Pa]
- `s`: `ln(eta / eta0)` at the nodes
- `prob`: joint problem, supplies `s_min` and `s_max`

# Returns
- `(; flow, flow_max, excess, excess_max)`: Euclidean and largest value of each residual
"""
function _joint_merit!(free::Vector{Int}, r, scales, c, s, prob)
    _joint_free_nodes!(free, c, s, prob.s_min, prob.s_max)
    flow, flow_max = _hf_newton_norms(r, scales)
    all(isfinite, c) || return (; flow, flow_max, excess=Inf, excess_max=Inf)
    excess = sqrt(sum(k -> c[k]^2, free; init=0.0))
    excess_max = maximum(k -> abs(c[k]), free; init=0.0)
    return (; flow, flow_max, excess, excess_max)
end

"""
    _joint_step_accepted(trial, front, alpha, full_steps, limits) -> Bool

Step rule of the joint Newton. With `full_steps` every finite trial passes. Otherwise the
trial must lower the flow residual or the excess stress below each earlier iterate, so a
step can trade one residual for the other but never returns to a state it has left, and
both residuals must stay below `limits`.

# Arguments
- `trial`: residual sizes of the trial from [`_joint_merit!`](@ref)
- `front`: `(flow, excess)` of the earlier iterates
- `alpha`: step length in `(0, 1]`
- `full_steps`: accept without a decrease
- `limits`: largest `(flow, excess)` of a trial

# Returns
- `Bool`
"""
function _joint_step_accepted(
    trial, front, alpha::Float64, full_steps::Bool, limits::Tuple{Float64,Float64}
)::Bool
    isfinite(trial.flow) && isfinite(trial.excess) || return false
    full_steps && return true
    trial.flow <= limits[1] && trial.excess <= limits[2] || return false
    f = 1.0 - 1.0e-3 * alpha
    return all(p -> trial.flow < f * p[1] || trial.excess < f * p[2], front)
end

"""
    _joint_newton!(u, s, prob; full_steps=false, max_it=25, yield_limit=100.0) -> NamedTuple

Semismooth Newton on the flow unknowns `u` and `s = ln(eta / eta0)` of the yielding nodes.
A node either yields with its stress on the strength, does not yield and stays below the
strength, or sits at a viscosity limit. Each iteration solves 1 linear system for `u` and
for `s` of the nodes that can move ([`_joint_free_nodes!`](@ref)).

`prob` supplies `residual(r, u, s) -> Bool` (flow residual, `false` for an invalid state;
it can update unknowns in `u` that follow from the others),
`excess(c, u, s)` (stress minus strength [Pa]), `jacobian(u, s, free)` (flow rows, then the
excess rows of the free nodes), `row_scales(u, s)`, `solve(x, J, b)` (non-finite `x` for a
singular matrix), `refresh(u, s)` (update frozen coefficients at the state of the last call
of `residual`, `true` if there are any), and the limits `s_min` and `s_max`.

The iteration ends when no scaled flow residual is above 1e-8 and no free node misses its
strength by more than 0.01 Pa. If it runs out of iterations or finds no better state, a
Euclidean excess below 1 Pa is enough. The row scales and the frozen coefficients of the end
state decide in both cases. If a state that met the limits misses them after this update, the
iteration goes on; an iteration that finds no better state far from the limits ends.

# Arguments
- `u`, `s`: start values, overwritten with the last iterate
- `prob`: joint problem
- `full_steps`: take every finite step instead of the descent rule of
  [`_joint_step_accepted`](@ref). A step is shortened to a change of `s` of at most 1 with
  full steps and 3 with the descent rule, before the limits of `s` are applied
- `max_it`: largest number of iterations
- `yield_limit`: limit of the yield residual, the root mean square of the excess stress of
  the yielding nodes [Pa]

# Returns
- `(; closed, iterations, yield_residual, flow_residual)`: `closed` needs a converged
  iteration and a root-mean-square excess stress of the yielding nodes [Pa], including the
  nodes at a viscosity limit, below `yield_limit`
"""
function _joint_newton!(
    u::Vector{Float64},
    s::Vector{Float64},
    prob;
    full_steps::Bool=false,
    max_it::Int=25,
    yield_limit::Float64=100.0,
)
    n = length(u)
    r, r_t, u_t = zeros(n), zeros(n), zeros(n)
    c, c_t, s_t = zeros(length(s)), zeros(length(s)), zeros(length(s))
    free = Int[]
    front = Tuple{Float64,Float64}[]
    invalid(it) = (; closed=false, iterations=it, yield_residual=Inf, flow_residual=Inf)
    prob.residual(r, u, s) || return invalid(0)
    scales = prob.row_scales(u, s)
    prob.excess(c, u, s)
    now = _joint_merit!(free, r, scales, c, s, prob)
    # A step can trade one residual for the other, but only up to these values
    limits = (1.0e3 * max(now.flow, 1.0), 1.0e3 * max(now.excess, yield_limit))
    tight(m) = m.flow_max < 1.0e-8 && m.excess_max < 1.0e-2
    loose(m) = m.flow_max < 1.0e-8 && m.excess < 1.0
    it = 0
    stuck = closed = false
    while true
        at_end = stuck || it >= max_it
        if tight(now) || at_end
            may_go_on = tight(now) || loose(now)
            # `refresh` reads the state that the last call of `residual` left
            prob.residual(r, u, s) || return invalid(it)
            has_moved = prob.refresh(u, s)
            has_moved && (prob.residual(r, u, s) || return invalid(it))
            scales = prob.row_scales(u, s)
            prob.excess(c, u, s)
            now = _joint_merit!(free, r, scales, c, s, prob)
            closed = tight(now) || loose(now) && (at_end || !has_moved)
            (closed || !may_go_on) && break
            empty!(front)
        end
        it < max_it || break
        it += 1
        push!(front, (now.flow, now.excess))
        J = prob.jacobian(u, s, free)
        x = zeros(n + length(free))
        prob.solve(x, J, vcat(-r, -c[free]))
        stuck = true
        all(isfinite, x) || continue
        cap = full_steps ? 1.0 : 3.0
        ds_max = maximum(abs, @view(x[(n + 1):end]); init=0.0)
        alpha = ds_max > cap ? cap / ds_max : 1.0
        for _ in 1:15
            @views @. u_t = u + alpha * x[1:n]
            copyto!(s_t, s)
            for (q, k) in enumerate(free)
                sk = s[k] + alpha * x[n + q]
                s_t[k] = if min(sk, prob.s_max[k]) > -1.0e-12
                    0.0
                else
                    clamp(sk, prob.s_min[k], prob.s_max[k])
                end
            end
            if prob.residual(r_t, u_t, s_t)
                prob.excess(c_t, u_t, s_t)
                free_t = Int[]
                trial = _joint_merit!(free_t, r_t, scales, c_t, s_t, prob)
                if _joint_step_accepted(trial, front, alpha, full_steps, limits)
                    copyto!(u, u_t)
                    copyto!(s, s_t)
                    copyto!(r, r_t)
                    copyto!(c, c_t)
                    free, now, stuck = free_t, trial, false
                    break
                end
            end
            alpha /= 2
        end
    end
    yielding = findall(k -> s[k] < 0.0 || c[k] > 0.0, eachindex(s))
    rms = isempty(yielding) ? 0.0 : sqrt(sum(abs2, c[yielding]) / length(yielding))
    all(isfinite, c) || (rms = Inf)
    return (;
        closed=closed && rms < yield_limit,
        iterations=it,
        yield_residual=rms,
        flow_residual=now.flow_max,
    )
end

"""
    _joint_context(state, coords, cfg, ws, r_floor, hf_tol, cur_betasolid, cur_betafluid) -> NamedTuple

Collect what the joint solve reads from the simulation, with the fields that
`_hf_newton_eval_reduced!` expects. The coupled loop runs only with pore water, so no node
is dry.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, workspaces
- `r_floor`: lowest resistance of a fractured face [Pa s / m^2]
- `hf_tol`: limit of the log-resistance change of 1 pass
- `cur_betasolid`, `cur_betafluid`: compressibilities of solid and fluid [1/Pa]

# Returns
- `NamedTuple`: context of the joint solve
"""
function _joint_context(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    r_floor::Float64,
    hf_tol::Float64,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
)
    ix, jx, iy, jy = active_darcy_face_ranges(coords.Ny1, coords.Nx1)
    return (;
        state,
        coords,
        cfg,
        ws,
        cb_s=cur_betasolid,
        cb_f=cur_betafluid,
        dry_nodes=nothing,
        r_floor,
        hf_tol,
        ix,
        jx,
        iy,
        jy,
        temp_caches=nothing,
    )
end

"""
    _joint_yield_stress(g, i, j) -> Tuple{Float64,Float64}

Strength of basic node `(i, j)` from the pressures on the grid, with the rule of
`compute_nodal_adjustment!`, and its slope with the effective pressure `pr - pf`.

# Arguments
- `g`: grid arrays with `pr`, `pf`, `COH`, `TEN`, `FRI`
- `i`, `j`: basic node

# Returns
- `(strength, slope)`: strength [Pa] and `d strength / d(pr - pf)` (dimensionless)
"""
@inline function _joint_yield_stress(g, i::Int, j::Int)::Tuple{Float64,Float64}
    pe = grid_average(i, j, g.pr) - grid_average(i, j, g.pf)
    shear = g.COH[i, j] + g.FRI[i, j] * pe
    tensile = g.TEN[i, j] + pe
    strength = max(min(shear, tensile), 0.0)
    slope = strength > 0.0 ? (shear < tensile ? g.FRI[i, j] : 1.0) : 0.0
    return (strength, slope)
end

"""
    _joint_stress_state!(ctx, u) -> Nothing

Write velocities and pressures of `u` to the grid and compute the stresses as an ordinary
pass does, for the viscosity that is on the grid.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)
- `u`: hydromechanical solution vector

# Returns
- `nothing`
"""
function _joint_stress_state!(ctx, u::Vector{Float64})::Nothing
    (; state, coords, cfg, ws) = ctx
    g = state.grids
    _hf_newton_unpack_u!(u, state, coords, ws)
    compute_stress_strainrate!(
        g.vx,
        g.vy,
        g.ETA,
        g.GGG,
        g.ETAP,
        g.GGGP,
        g.SXX0,
        g.SXY0,
        g.EXX,
        g.EXY,
        g.SXX,
        g.SXY,
        g.DSXX,
        g.DSXY,
        g.EII,
        g.SII,
        state.dt;
        coords=coords,
    )
    acc = state.accumulators
    cfg.geometry.spherical_flow && _spherical_stress_update!(
        g, coords, state.dt; xcenter=acc.xcenter, ycenter=acc.ycenter
    )
    symmetrize_p_node_observables!(g.SXX, g.APHI, g.PHI, g.pr, g.pf, g.ps)
    return nothing
end

"""
    _joint_pnode_stress(ctx, p, q, nv) -> Tuple{NTuple{4,Int},NTuple{4,Float64},NTuple{4,Float64}}

Coefficients of the stresses `SXX` and `S33` at P node `(p, q)` on the 4 velocities around
it, as in `compute_stress_strainrate!` and `_spherical_stress_update!`.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)
- `p`, `q`: interior P node
- `nv`: unknowns per grid node (4 or 6)

# Returns
- `(columns, sxx, s33)`: solution indices of `vx[p, q-1]`, `vx[p, q]`, `vy[p-1, q]`,
  `vy[p, q]`, and the 2 sets of coefficients [Pa s / m] (0 for `s33` in a planar slice)
"""
function _joint_pnode_stress(ctx, p::Int, q::Int, nv::Int)
    g = ctx.state.grids
    (; Ny1, dx, dy) = ctx.coords
    k = ((q - 1) * Ny1 + p - 1) * nv
    cols = (k - Ny1 * nv + 1, k + 1, k - nv + 2, k + 2)
    gdt = g.GGGP[p, q] * ctx.state.dt
    e = g.ETAP[p, q] * gdt / (gdt + g.ETAP[p, q])
    sxx = (-e / dx, e / dx, e / dy, -e / dy)
    ctx.cfg.geometry.spherical_flow || return cols, sxx, (0.0, 0.0, 0.0, 0.0)
    acc = ctx.state.accumulators
    mW, mE, mN, mS, _ = flow_metric_face_weights(
        p, q, ctx.coords; xcenter=acc.xcenter, ycenter=acc.ycenter
    )
    f = 2.0 * e / 3.0
    s33 = (f * (3 - 2mW) / dx, f * (2mE - 3) / dx, f * (3 - 2mN) / dy, f * (2mS - 3) / dy)
    return cols, sxx, s33
end

"""
    _joint_viscosity_columns(ctx, nodes, nv) -> SparseMatrixCSC{Float64,Int}

Derivative of the flow residual with `ln(eta)` of the basic nodes `nodes`. The viscosity of
a node changes its shear stress, the harmonic mean viscosity of the 4 P nodes around it and
their compaction viscosity. Stresses and pressures are read from the grid.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)
- `nodes`: linear indices of basic nodes
- `nv`: unknowns per grid node (4 or 6)

# Returns
- sparse matrix with 1 column per node
"""
function _joint_viscosity_columns(ctx, nodes::Vector{Int}, nv::Int)
    (; coords, state) = ctx
    g = state.grids
    dt = state.dt
    (; Ny1, Nx1, dx, dy) = coords
    Ny, Nx = Ny1 - 1, Nx1 - 1
    acc = state.accumulators
    sph = ctx.cfg.geometry.spherical_flow
    xc, yc = sph ? (acc.xcenter, acc.ycenter) : (0.0, 0.0)
    rows, cols, vals = Int[], Int[], Float64[]
    function add!(i, j, var, col, v)
        push!(rows, ((j - 1) * Ny1 + i - 1) * nv + var)
        push!(cols, col)
        push!(vals, v)
        return nothing
    end
    # Face weights (mW, mE, mN, mS) of the control volume of an interior velocity node
    function weights_x(i, j)
        sph || return (1.0, 1.0, 1.0, 1.0)
        return flow_metric_face_weights(
            coords.xp[j] - xc,
            coords.xp[j + 1] - xc,
            coords.xvx[j] - xc,
            coords.yvy[i - 1] - yc,
            coords.yvy[i] - yc,
            coords.yp[i] - yc,
            dx,
            dy,
        )[1:4]
    end
    function weights_y(i, j)
        sph || return (1.0, 1.0, 1.0, 1.0)
        return flow_metric_face_weights(
            coords.xvx[j - 1] - xc,
            coords.xvx[j] - xc,
            coords.xp[j] - xc,
            coords.yp[i] - yc,
            coords.yp[i + 1] - yc,
            coords.yvy[i] - yc,
            dx,
            dy,
        )[1:4]
    end
    is_vx(i, j) = 2 <= i <= Ny && 2 <= j <= Nx - 1
    is_vy(i, j) = 2 <= i <= Ny - 1 && 2 <= j <= Nx
    nodes_ij = CartesianIndices(g.ETA)
    for (col, k) in enumerate(nodes)
        a, b = Tuple(nodes_ij[k])
        gdt = g.GGG[a, b] * dt
        dsxy = g.SXY[a, b] * gdt / (gdt + g.ETA[a, b])
        is_vx(a, b) && add!(a, b, 1, col, weights_x(a, b)[4] / dy * dsxy)
        is_vx(a + 1, b) && add!(a + 1, b, 1, col, -weights_x(a + 1, b)[3] / dy * dsxy)
        is_vy(a, b) && add!(a, b, 2, col, weights_y(a, b)[2] / dx * dsxy)
        is_vy(a, b + 1) && add!(a, b + 1, 2, col, -weights_y(a, b + 1)[1] / dx * dsxy)
        for q in b:(b + 1), p in a:(a + 1)
            2 <= p <= Ny && 2 <= q <= Nx || continue
            w = g.ETAP[p, q] / (4.0 * g.ETA[k])
            gdt_p = g.GGGP[p, q] * dt
            relax = w * gdt_p / (gdt_p + g.ETAP[p, q])
            dsxx = g.SXX[p, q] * relax
            ds33 = sph ? g.S33[p, q] * relax : 0.0
            if is_vx(p, q - 1)
                mW, mE, _, _ = weights_x(p, q - 1)
                add!(p, q - 1, 1, col, mE / dx * dsxx - (mE - 0.5mW) / dx * ds33)
            end
            if is_vx(p, q)
                mW, mE, _, _ = weights_x(p, q)
                add!(p, q, 1, col, -mW / dx * dsxx - (0.5mE - mW) / dx * ds33)
            end
            if is_vy(p - 1, q)
                _, _, mN, mS = weights_y(p - 1, q)
                add!(p - 1, q, 2, col, -mS / dy * dsxx - (mS - 0.5mN) / dy * ds33)
            end
            if is_vy(p, q)
                _, _, mN, mS = weights_y(p, q)
                add!(p, q, 2, col, mN / dy * dsxx - (0.5mS - mN) / dy * ds33)
            end
            if 2 < p < Ny && 2 < q < Nx
                rate = (g.pr[p, q] - g.pf[p, q]) / (g.ETAPHI[p, q] * (1.0 - g.PHI[p, q]))
                add!(p, q, 3, col, -w * rate)
                add!(p, q, nv, col, w * rate)
            end
        end
    end
    return sparse(rows, cols, vals, Ny1 * Nx1 * nv, length(nodes))
end

"""
    _joint_excess_rows(ctx, nodes, nv) -> Tuple{SparseMatrixCSC,SparseMatrixCSC}

Derivatives of the excess stress (stress invariant minus strength) of the basic nodes
`nodes`. Stresses and pressures are read from the grid.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)
- `nodes`: linear indices of basic nodes
- `nv`: unknowns per grid node (4 or 6)

# Returns
- `(flow, viscosity)`: derivative with the flow unknowns, and with `ln(eta)` of `nodes`
"""
function _joint_excess_rows(ctx, nodes::Vector{Int}, nv::Int)
    g = ctx.state.grids
    dt = ctx.state.dt
    (; Ny1, Nx1, dx, dy) = ctx.coords
    Ny, Nx = Ny1 - 1, Nx1 - 1
    sph = ctx.cfg.geometry.spherical_flow
    S33 = sph ? g.S33 : nothing
    m = length(nodes)
    column = zeros(Int, Ny, Nx)
    column[nodes] .= 1:m
    I_u, J_u, V_u = Int[], Int[], Float64[]
    I_s, J_s, V_s = Int[], Int[], Float64[]
    flow!(row, col, v) = (push!(I_u, row); push!(J_u, col); push!(V_u, v); nothing)
    visc!(row, col, v) = (push!(I_s, row); push!(J_s, col); push!(V_s, v); nothing)
    index(i, j) = ((j - 1) * Ny1 + i - 1) * nv
    nodes_ij = CartesianIndices(g.ETA)
    for (row, k) in enumerate(nodes)
        a, b = Tuple(nodes_ij[k])
        sii = _basic_node_sii(a, b, g.SXX, g.SXY, S33)
        inv_sii = sii > 0.0 ? 1.0 / sii : 0.0
        # Weights of SXY at the node and of SXX, S33 at each of its 4 P nodes
        f_xy = g.SXY[a, b] * inv_sii
        f_xx = grid_average(a, b, g.SXX) * inv_sii / 4.0
        f_33 = sph ? 0.75 * grid_average(a, b, g.S33) * inv_sii / 4.0 : 0.0
        gdt = g.GGG[a, b] * dt
        e = g.ETA[a, b] * gdt / (gdt + g.ETA[a, b])
        flow!(row, index(a + 1, b) + 1, f_xy * e / dy)
        flow!(row, index(a, b) + 1, -f_xy * e / dy)
        flow!(row, index(a, b + 1) + 2, f_xy * e / dx)
        flow!(row, index(a, b) + 2, -f_xy * e / dx)
        visc!(row, row, f_xy * g.SXY[a, b] * gdt / (gdt + g.ETA[a, b]))
        slope = 0.25 * Kcont * _joint_yield_stress(g, a, b)[2]
        for qq in b:(b + 1), pp in a:(a + 1)
            # Boundary P nodes copy the interior node next to them
            p, q = clamp(pp, 2, Ny), clamp(qq, 2, Nx)
            cols, sxx, s33 = _joint_pnode_stress(ctx, p, q, nv)
            for l in 1:4
                flow!(row, cols[l], f_xx * sxx[l] + f_33 * s33[l])
            end
            flow!(row, index(p, q) + 3, -slope)
            flow!(row, index(p, q) + nv, slope)
            gdt_p = g.GGGP[p, q] * dt
            stress = f_xx * g.SXX[p, q] + (sph ? f_33 * g.S33[p, q] : 0.0)
            relax = stress * gdt_p / (gdt_p + g.ETAP[p, q]) * g.ETAP[p, q] / 4.0
            for b2 in (q - 1):q, a2 in (p - 1):p
                col = column[a2, b2]
                col == 0 || visc!(row, col, relax / g.ETA[a2, b2])
            end
        end
    end
    n = Ny1 * Nx1 * nv
    return sparse(I_u, J_u, V_u, m, n), sparse(I_s, J_s, V_s, m, m)
end

"""
    _joint_fracture_blocks(ctx, u, nv) -> NamedTuple

Faces whose resistance `r` changes with the pressures, and the 2 factors of the fracture
part of the flow Jacobian: the change of the flow residual with `ln(r)` of a face, and the
change of `ln(r)` from the resistance law with the pressures.

# Arguments
- `ctx`: context from [`_joint_context`](@ref), with the resistances `rx_eff`, `ry_eff`
- `u`: hydromechanical solution vector
- `nv`: unknowns per grid node (4 or 6)

# Returns
- `(; flow, law, n_open, n_partly_open)`: matrices of size (unknowns, faces) and (faces,
  unknowns), the number of faces above their tensile strength, and the number of those with
  an overpressure at most 1 % above it
"""
function _joint_fracture_blocks(ctx, u::Vector{Float64}, nv::Int)
    (; coords, cfg) = ctx
    g = ctx.state.grids
    hm = ctx.ws.hydromech
    vents = _active_vents(ctx.state, cfg, hm)
    po = cfg.poroelasticity
    acc = ctx.state.accumulators
    (; Ny1, Nx1) = coords
    I_f, J_f, V_f = Int[], Int[], Float64[]
    I_l, J_l, V_l = Int[], Int[], Float64[]
    n_faces = n_open = n_partly_open = 0
    x_faces = (0, 1, ctx.ix, ctx.jx, coords.dx, g.RX, hm.rx_eff, g.PHIX, g.RHOFX, g.gx)
    y_faces = (1, 0, ctx.iy, ctx.jy, coords.dy, g.RY, hm.ry_eff, g.PHIY, g.RHOFY, g.gy)
    for (di, dj, i_rng, j_rng, h, R0, R, PHI, RHOF, grav) in (x_faces, y_faces),
        j in j_rng,
        i in i_rng

        k1 = ((j - 1) * Ny1 + i - 1) * nv
        k2 = ((j + dj - 1) * Ny1 + i + di - 1) * nv
        strength = 0.5 * (g.TEN[i, j] + g.TEN[i - dj, j - di])
        peff = _hf_face_peff_from_u(u, k1, k2, nv)
        strength > 0.0 && -peff > strength || continue
        n_open += 1
        n_partly_open += -peff <= 1.01 * strength
        slope = _hydrofracture_dlnr_dPeff(
            R0[i, j],
            peff,
            strength,
            PHI[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        iszero(slope) && continue
        n_faces += 1
        for (col, sgn) in ((k1 + 3, 1), (k2 + 3, 1), (k1 + nv, -1), (k2 + nv, -1))
            push!(I_l, n_faces)
            push!(J_l, col)
            push!(V_l, sgn * 0.5 * Kcont * slope)
        end
        if nv == 6
            row = k1 + 4 + di
            push!(I_f, row)
            push!(J_f, n_faces)
            push!(V_f, R[i, j] * u[row])
            continue
        end
        flux = (RHOF[i, j] * grav[i, j] - Kcont * (u[k2 + 4] - u[k1 + 4]) / h) / R[i, j]
        for (ci, cj, k, side, sgn) in
            ((i, j, k1, 2 + 2di, -1.0), (i + di, j + dj, k2, 1 + 2di, 1.0))
            2 < ci < Ny1 - 1 && 2 < cj < Nx1 - 1 || continue
            weight = _fluid_row_weights(
                vents, ci, cj, coords, cfg.geometry.spherical_flow, acc.xcenter, acc.ycenter
            )[side]
            push!(I_f, k + 4)
            push!(J_f, n_faces)
            push!(V_f, sgn * weight * flux / h)
        end
    end
    n = Ny1 * Nx1 * nv
    return (;
        flow=sparse(I_f, J_f, V_f, n, n_faces),
        law=sparse(I_l, J_l, V_l, n_faces, n),
        n_open,
        n_partly_open,
    )
end

"""
    _joint_grid_problem(ctx) -> NamedTuple

Problem of [`_joint_newton!`](@ref) on the grid. The face resistances follow from the
pressures in `u`, so only the flow and the viscosity are unknown. With 6 unknowns per node
`residual` also sets the Darcy fluxes in `u` to Darcy's law, so the iterates are the same as
with 4 unknowns. Each function writes its state to the grid, and the last call wins.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)

# Returns
- `NamedTuple`: `residual`, `excess`, `jacobian`, `row_scales`, `solve`, `refresh`,
  `s_min`, `s_max`
"""
function _joint_grid_problem(ctx)
    (; state, cfg, ws) = ctx
    g = state.grids
    hm = ws.hydromech
    nv = hm.dof_per_node
    etamin, etamax = cfg.solver.etamin, cfg.solver.etamax
    S33 = cfg.geometry.spherical_flow ? g.S33 : nothing
    bounds = [_joint_viscosity_bounds(eta0, etamin, etamax) for eta0 in vec(g.ETA0)]
    matrix = Ref{SparseMatrixCSC{Float64,Int64}}()
    scratch = similar(ws.R)
    function viscosity!(s)
        anderson_unpack_viscosity!(g.ETA, g.YNY, g.YNY_inv_ETA, s, g.ETA0, etamin, etamax)
        return recompute_bulk_viscosity!(
            g.ETA, g.ETAP, g.ETAPHI, g.PHI, cfg.solver.etaphikoef
        )
    end
    function residual(r, u, s)
        viscosity!(s)
        L = _hf_newton_eval_reduced!(r, u, ctx)
        L === nothing && return false
        matrix[] = L
        nv == 6 || return true
        x_faces = (ctx.ix, ctx.jx, 4, hm.rx_eff)
        y_faces = (ctx.iy, ctx.jy, 5, hm.ry_eff)
        for (i_rng, j_rng, var, R) in (x_faces, y_faces), j in j_rng, i in i_rng
            row = ((j - 1) * size(R, 1) + i - 1) * nv + var
            u[row] -= r[row] / R[i, j]
        end
        mul!(r, L, u)
        r .-= ws.R
        return all(isfinite, r)
    end
    function excess(c, u, s)
        viscosity!(s)
        _joint_stress_state!(ctx, u)
        for (k, node) in enumerate(CartesianIndices(g.ETA))
            i, j = Tuple(node)
            c[k] =
                _basic_node_sii(i, j, g.SXX, g.SXY, S33) - _joint_yield_stress(g, i, j)[1]
        end
        return c
    end
    function jacobian(u, s, free)
        residual(scratch, u, s)
        faces = _joint_fracture_blocks(ctx, u, nv)
        J_uu = matrix[] + faces.flow * faces.law
        isempty(free) && return J_uu
        _joint_stress_state!(ctx, u)
        J_cu, J_cs = _joint_excess_rows(ctx, free, nv)
        return [J_uu _joint_viscosity_columns(ctx, free, nv); J_cu J_cs]
    end
    row_scales(u, s) = _hf_newton_row_scales(matrix[], u, ws.R; dof_stride=nv)
    function solve(x, J, b)
        factor = lu(J; check=false)
        return issuccess(factor) ? ldiv!(x, factor, b) : fill!(x, NaN)
    end
    # The residual holds the vents fixed. The free water of a cell needs the fluxes of `u`
    function refresh(u, s)
        vents = _active_vents(state, cfg, hm)
        vents === nothing && return false
        copyto!(ws.S, u)
        _unpack_hydromechanical_solution!(state, ctx.coords, cfg, ws; ctx.dry_nodes)
        _update_vent_conductance!(vents, state, ctx.coords, cfg)
        vents.state .= first(_set_solved_vent_rates!(vents, state, ctx.coords, cfg))
        return true
    end
    return (;
        residual,
        excess,
        jacobian,
        row_scales,
        solve,
        refresh,
        s_min=first.(bounds),
        s_max=last.(bounds),
    )
end

"""
    _joint_pass_growth(ctx; block=32, max_unknowns=2000) -> NamedTuple

Stability of a converged pass under ordinary passes. One pass without relaxation maps
`ln(eta)` of the yielding nodes and `ln(r)` of the open faces to new values, with the
derivative `J`. When an eigenvalue of `J` has a real part above 1, passes with any common
relaxation factor leave the solution.

Reads the solution, the stresses and the matrix that the pass left on the grid and in the
workspaces. Values at a limit (viscosity limits, largest fracture permeability) do not
respond to a small change and are left out. The venting coefficients are held fixed. The
derivative is exact at a solution; a confirmed state is one within the limits of the loop.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)
- `block`: number of columns of `J` that are solved together, limits the memory
- `max_unknowns`: largest number of rows of `J`. The time grows with its third power, so
  the eigenvalues of a larger matrix are not computed

# Returns
- `(; growth, index, n_yield, n_open, n_partly_open, n_tipping)`: largest real part of the
  eigenvalues (0 without unknowns), sign of `det(I - J)`, numbers of yielding nodes, of open
  faces and of faces at most 1 % above their strength, and the number of faces that open
  further by themselves (diagonal value of `J` above 1). If the eigenvalues are not
  computed, `growth` is `NaN` and `index` and `n_tipping` are 0
"""
function _joint_pass_growth(ctx; block::Int=32, max_unknowns::Int=2000)
    (; state, cfg, ws) = ctx
    g = state.grids
    hm = ws.hydromech
    nv = hm.dof_per_node
    etamin, etamax = cfg.solver.etamin, cfg.solver.etamax
    n_yield = count(!iszero, g.YNY5)
    # Rounding of exp(log(eta)) must not free a node that sits at a viscosity limit
    margin = 1.0e-9
    nodes = [
        k for k in eachindex(g.ETA5) if !iszero(g.YNY5[k]) &&
            etamin * (1 + margin) < g.ETA5[k] < min(etamax, g.ETA0[k]) * (1 - margin)
    ]
    faces = _joint_fracture_blocks(ctx, ws.S, nv)
    m = length(nodes)
    nq = m + size(faces.law, 1)
    counts = (; n_yield, faces.n_open, faces.n_partly_open)
    nq == 0 && return (; growth=0.0, index=1, counts..., n_tipping=0)
    unknown = (; growth=NaN, index=0, counts..., n_tipping=0)
    nq > max_unknowns && return unknown
    C_u, C_s = _joint_excess_rows(ctx, nodes, nv)
    # A yielding node corrects ln(eta) by its excess stress times `gain`; the part `etawt`
    # of the old value stays
    gain = map(nodes) do k
        i, j = Tuple(CartesianIndices(g.ETA)[k])
        gdt = g.GGG[k] * state.dt
        slope = (gdt + g.ETA[k]) / (gdt * max(_joint_yield_stress(g, i, j)[1], eps()))
        return (1.0 - cfg.solver.etawt) * slope
    end
    forcing = [_joint_viscosity_columns(ctx, nodes, nv) faces.flow]
    response = [Diagonal(-gain) * C_u; faces.law]
    J = zeros(nq, nq)
    try
        factor = lu(hm.L.cscmatrix)
        for cols in Iterators.partition(1:nq, block)
            J[:, cols] = -(response * (factor \ Matrix(forcing[:, cols])))
        end
        J[1:m, 1:m] .+= I(m) .- gain .* Matrix(C_s)
        all(isfinite, J) || return unknown
        growth = maximum(real, eigvals(J))
        index = Int(sign(logabsdet(I - J)[2]))
        n_tipping = count(q -> J[q, q] > 1.0, (m + 1):nq)
        return (; growth, index, counts..., n_tipping)
    catch e
        _is_recoverable_hf_newton_error(e) || rethrow()
        return unknown
    end
end

"""
    _reset_joint_passes!(store, dt) -> Nothing

Forget the stored passes, at the start of a coupled loop or after a change of the time step.

# Arguments
- `store`: `JointSolveWorkspace`
- `dt`: time step of the next passes [s]

# Returns
- `nothing`
"""
function _reset_joint_passes!(store::JointSolveWorkspace, dt::Float64)::Nothing
    store.count = 0
    store.best_merit = Inf
    empty!(store.spread)
    store.spread_stride = 1
    store.dt = dt
    return nothing
end

"""
    _record_joint_pass!(store, x, merit, dt; n_keep=80, n_spread=8) -> Nothing

Store the log state `x` of an ordinary pass as a possible start of the joint solve. Besides
the recent passes the store holds every d-th pass of the whole history. When `2n_spread`
passes are held and a further one comes, every second one is dropped and d doubles. So the
store has a fixed size, and holds at least `n_spread` passes as soon as there are so many.

# Arguments
- `store`: `JointSolveWorkspace`
- `x`: log viscosities and log resistances that the pass used
- `merit`: residual of the pass relative to the convergence limits
- `dt`: time step of the pass [s]; another value than before clears the store
- `n_keep`: number of recent passes to keep
- `n_spread`: smallest number of passes to hold from a long history, 0 to hold none

# Returns
- `nothing`
"""
function _record_joint_pass!(
    store::JointSolveWorkspace,
    x::Vector{Float64},
    merit::Float64,
    dt::Float64;
    n_keep::Int=80,
    n_spread::Int=8,
)::Nothing
    anderson_dt_changed(dt, store.dt) && _reset_joint_passes!(store, dt)
    slot = mod1(store.count + 1, n_keep)
    slot > length(store.passes) && push!(store.passes, Float64[])
    copy!(store.passes[slot], x)
    store.count += 1
    if merit < store.best_merit
        store.best_merit = merit
        copy!(store.best, x)
    end
    if n_spread > 0 && store.count % store.spread_stride == 0
        if length(store.spread) == 2n_spread
            store.spread_stride *= 2
            filter!(p -> first(p) % store.spread_stride == 0, store.spread)
        end
        # The pass that comes after a full store has an odd multiple of the old distance
        if store.count % store.spread_stride == 0
            push!(store.spread, store.count => copy(x))
        end
    end
    return nothing
end

"""
    _joint_starts(store) -> Vector{Pair{Symbol,Vector{Float64}}}

Starts of the joint solve in the order in which they are tried: the pass with the smallest
residual, the last pass and the oldest stored pass. A pass that has 2 of these roles is
listed once.

# Arguments
- `store`: `JointSolveWorkspace`

# Returns
- names and log states of the starts, empty without stored passes
"""
function _joint_starts(store::JointSolveWorkspace)
    starts = Pair{Symbol,Vector{Float64}}[]
    store.count == 0 && return starts
    n_kept = min(store.count, length(store.passes))
    last_slot = mod1(store.count, length(store.passes))
    oldest_slot = store.count > n_kept ? mod1(last_slot + 1, n_kept) : 1
    isfinite(store.best_merit) && push!(starts, :best => store.best)
    for (name, slot) in ((:last, last_slot), (:oldest, oldest_slot))
        x = store.passes[slot]
        any(p -> isequal(last(p), x), starts) || push!(starts, name => x)
    end
    return starts
end

"""
    _joint_spread_starts(store, n) -> Vector{Pair{Symbol,Vector{Float64}}}

Further starts of the joint solve: up to `n` passes spread evenly over all passes since the
last reset, from new to old. A pass with the same state as a newer one or as a start of
[`_joint_starts`](@ref) is left out, and the nearest pass that is still free takes its
place.

# Arguments
- `store`: `JointSolveWorkspace`
- `n`: largest number of starts

# Returns
- names `:spread_k` for pass number `k`, and log states of the starts
"""
function _joint_spread_starts(store::JointSolveWorkspace, n::Int)
    seen = last.(_joint_starts(store))
    free = Int[]
    for i in reverse(eachindex(store.spread))
        x = last(store.spread[i])
        any(y -> isequal(x, y), seen) && continue
        push!(free, i)
        push!(seen, x)
    end
    picked = free
    if length(free) > n
        # Places spread over all held passes, each filled with the nearest free pass
        picked = map(n:-1:1) do i
            place = cld(i * length(store.spread), n)
            return popat!(free, argmin(abs.(free .- place)))
        end
        sort!(picked; rev=true)
    end
    return [Symbol(:spread_, k) => x for (k, x) in store.spread[picked]]
end

"""
    _joint_tries(store, n_spread) -> Vector

Tries of the joint solve in their order: the 3 starts of [`_joint_starts`](@ref) with the
descent rule, the same starts with full steps, and then each start of
[`_joint_spread_starts`](@ref) with the descent rule and with full steps.

# Arguments
- `store`: `JointSolveWorkspace`
- `n_spread`: largest number of starts from the whole history

# Returns
- vector of `(; name, x0, full_steps)`
"""
function _joint_tries(store::JointSolveWorkspace, n_spread::Int)
    starts = _joint_starts(store)
    spread = _joint_spread_starts(store, n_spread)
    return [
        [(; name, x0, full_steps) for full_steps in (false, true) for (name, x0) in starts]
        [(; name, x0, full_steps) for (name, x0) in spread for full_steps in (false, true)]
    ]
end

"""
    _joint_snapshot(state, ws, iplast) -> NamedTuple

Copy everything that a joint solve or its confirming pass can change: all grid arrays, the
hydromechanical workspace with its matrix and its vents, the fractured cells, the residual of
pass `iplast` and the time step.

# Arguments
- `state`: simulation state
- `ws`: simulation workspaces
- `iplast`: index of the confirming pass

# Returns
- `NamedTuple` for [`_joint_restore!`](@ref)
"""
function _joint_snapshot(state::SimulationState, ws::SimulationWorkspaces, iplast::Int)
    arrays = Tuple{AbstractArray,AbstractArray}[]
    owners = (state.grids, ws.hydromech, ws.hydromech.vents)
    for owner in owners, name in fieldnames(typeof(owner))
        field = getfield(owner, name)
        field isa Union{Matrix,BitMatrix} && push!(arrays, (field, copy(field)))
    end
    for field in (ws.fractured_cells, ws.fractured_cells_prev)
        push!(arrays, (field, copy(field)))
    end
    return (;
        system=_snapshot_hf_newton(state, ws),
        arrays,
        iplast,
        yield_residual=ws.YERRNOD[iplast],
        dt=state.dt,
    )
end

"""
    _joint_restore!(state, ws, snapshot) -> Nothing

Undo all changes since [`_joint_snapshot`](@ref).

# Arguments
- `state`: simulation state
- `ws`: simulation workspaces
- `snapshot`: result of `_joint_snapshot`

# Returns
- `nothing`
"""
function _joint_restore!(
    state::SimulationState, ws::SimulationWorkspaces, snapshot
)::Nothing
    _restore_hf_newton!(state, ws, snapshot.system)
    for (field, saved) in snapshot.arrays
        copyto!(field, saved)
    end
    ws.YERRNOD[snapshot.iplast] = snapshot.yield_residual
    state.dt = snapshot.dt
    return nothing
end

"""
    _joint_solve_from!(ctx, x0; full_steps, max_it) -> NamedTuple

Run the joint Newton from the log state `x0` of an ordinary pass. The first flow is the
linear solution for the viscosities and resistances of `x0`. The last iterate is left on the
grid, with its resistances in `rx_eff` and `ry_eff`.

# Arguments
- `ctx`: context from [`_joint_context`](@ref)
- `x0`: log viscosities and log resistances
- `full_steps`, `max_it`: options of [`_joint_newton!`](@ref)

# Returns
- result of `_joint_newton!` and `is_valid`, `false` if the last iterate has non-finite
  fields, stresses or strengths, or a resistance out of bounds
"""
function _joint_solve_from!(ctx, x0::Vector{Float64}; full_steps::Bool, max_it::Int)
    (; state, coords, cfg, ws) = ctx
    g = state.grids
    _hf_unpack!(g, ws.hydromech, x0, cfg, ctx.r_floor)
    recompute_bulk_viscosity!(g.ETA, g.ETAP, g.ETAPHI, g.PHI, cfg.solver.etaphikoef)
    L = _assemble_hm_for_hf_newton!(
        state, coords, cfg, ws, ctx.cb_s, ctx.cb_f, ctx.dry_nodes
    )
    u = lu(L) \ ws.R
    prob = _joint_grid_problem(ctx)
    s = map(eachindex(prob.s_min)) do k
        return x0[k] < -1.0e-12 ? clamp(x0[k], prob.s_min[k], prob.s_max[k]) : 0.0
    end
    res = _joint_newton!(
        u, s, prob; full_steps=full_steps, max_it=max_it, yield_limit=cfg.solver.yerrmax
    )
    is_valid = prob.residual(similar(u), u, s) && isfinite(res.yield_residual)
    is_valid && _joint_stress_state!(ctx, u)
    return (; res..., is_valid)
end

"""
    _vents_at_rest(state, coords, cfg, hm) -> Bool

Check that the outflow of the last pass fits its solved pressures. A pass settles the states
of the vents, but it takes their conductance from the pressures before it. A vent whose crack
opens, closes or changes in the pass would lose another amount at the new pressures.

# Arguments
- `state`, `coords`, `cfg`: simulation state after an ordinary pass, coordinates,
  configuration with active venting
- `hm`: hydromechanical workspace with the vents of the pass

# Returns
- `Bool`: `true` if no vent changes its outflow by more than 1e-3 of it. Differences below
  1e-6 of the largest outflow do not count. The vents and their outflow stay those of the pass
"""
function _vents_at_rest(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    hm::HydromechanicalLSEWorkspace,
)::Bool
    vents, rate = hm.vents, state.grids.S_vent_grid
    used, conductance, pressure = copy(rate), copy(vents.conductance), copy(vents.pressure)
    _update_vent_conductance!(vents, state, coords, cfg)
    _set_solved_vent_rates!(vents, state, coords, cfg)
    least = 1.0e-6 * max(maximum(rate), maximum(used))
    # An infinite outflow would accept any difference
    at_rest =
        isfinite(least) && all(zip(rate, used)) do (now, pass)
            return abs(now - pass) <= max(1.0e-3 * max(now, pass), least)
        end
    copyto!(rate, used)
    copyto!(vents.conductance, conductance)
    copyto!(vents.pressure, pressure)
    return at_rest
end

"""
    _joint_pass_accepted(pass, dlnETA, state, coords, cfg, hm, hf_tol) -> Bool

Rule that accepts the state after the confirming pass of a try.

# Arguments
- `pass`: result of the confirming pass, with `adjustment_ok` (yield residual within
  `solver.yerrmax`, vents settled) and `dlnR` (largest change of a log resistance)
- `dlnETA`: largest change of a log viscosity in the pass
- `state`, `coords`, `cfg`: simulation state after the pass, coordinates, configuration
- `hm`: hydromechanical workspace of the pass
- `hf_tol`: limit of `dlnR`

# Returns
- `Bool`: all changes are within their limits, and with active venting the outflow fits the
  solved pressures ([`_vents_at_rest`](@ref))
"""
function _joint_pass_accepted(
    pass,
    dlnETA::Float64,
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    hm::HydromechanicalLSEWorkspace,
    hf_tol::Float64,
)::Bool
    pass.adjustment_ok && pass.dlnR < hf_tol && dlnETA < 1.0e-3 || return false
    return !cfg.venting.active || _vents_at_rest(state, coords, cfg, hm)
end

"""
    _solve_joint_yield_fracture!(state, coords, cfg, ws; titer, iplast, dt_step_initial, cur_betasolid, cur_betafluid, r_floor, hf_tol, max_it=25) -> NamedTuple

Joint solve for a state that the ordinary passes do not close. The Newton starts from stored
passes: the best, the last and the oldest recent one, and if all fail, from up to
`solver.joint_spread_starts` passes of the whole history ([`_joint_tries`](@ref)). An
ordinary pass judges the end of each try that has a valid flow, also of one that did not
reach the limits of the Newton. This confirming pass has the index `iplast + 1` and its own
entry in `ws.YERRNOD`, and runs without the weight `etawt` of the old viscosity. The first
state that it confirms is accepted: yield residual and resistance change within the limits
of the loop, and no log viscosity changes by 1e-3 or more. With active venting the outflow of
the confirming pass must also fit its solved pressures ([`_vents_at_rest`](@ref)). The
accepted state is that of the confirming pass.

If the confirming pass of a closed solution lowers the time step and misses a limit at the
new one, further ordinary passes start from its state and its new viscosity, provided that
at least 1 pass is left. They continue with the index `iplast + 1`. Without a solution the
state is the same as before the call, with the factorization of the direct solver.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, workspaces
- `titer`: outer thermochemical iteration
- `iplast`: index of the last ordinary pass
- `dt_step_initial`: time step at the start of the step [s]
- `cur_betasolid`, `cur_betafluid`: compressibilities of solid and fluid [1/Pa]
- `r_floor`: lowest resistance of a fractured face [Pa s / m^2]
- `hf_tol`: limit of the log-resistance change of 1 pass
- `max_it`: largest number of Newton iterations per try

# Returns
- `(; status, pass)`: `status` is `:accepted`, `:smaller_dt` or `:failed`; `pass` is the
  result of the confirming pass, `nothing` for `:failed`. A `JointSolveRecord` is added to
  `ws.joint.records`
"""
function _solve_joint_yield_fracture!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    iplast::Int,
    dt_step_initial::Float64,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
    r_floor::Float64,
    hf_tol::Float64,
    max_it::Int=25,
)
    t0 = time()
    g = state.grids
    ctx = _joint_context(
        state, coords, cfg, ws, r_floor, hf_tol, cur_betasolid, cur_betafluid
    )
    iconfirm = iplast + 1
    # A weight of the old viscosity would hide a wrong one from the confirming pass
    cfg_confirm = cfg
    if !iszero(cfg.solver.etawt)
        cfg_confirm = override_config(cfg, Dict("solver.etawt" => 0.0))
    end
    snapshot = _joint_snapshot(state, ws, iconfirm)
    # The confirming passes factorize on their own, a failed solve gets the old factors back
    cache = ws.hydromech_cache
    ws.hydromech_cache = nothing
    eta_used = similar(g.ETA)
    n_starts = n_iterations = 0
    status = :failed
    record = (;)
    pass = nothing
    try
        for (; name, x0, full_steps) in
            _joint_tries(ws.joint, cfg.solver.joint_spread_starts)
            _joint_restore!(state, ws, snapshot)
            n_starts += 1
            closed = false
            try
                res = _joint_solve_from!(ctx, x0; full_steps=full_steps, max_it=max_it)
                n_iterations += res.iterations
                res.is_valid || continue
                closed = res.closed
                copyto!(eta_used, g.ETA)
                pass = _evaluate_coupled_hf_pass!(
                    state,
                    coords,
                    cfg_confirm,
                    ws;
                    titer=titer,
                    iplast=iconfirm,
                    dt_step_initial=dt_step_initial,
                    cur_betasolid=cur_betasolid,
                    cur_betafluid=cur_betafluid,
                    r_floor=r_floor,
                    hf_tol=hf_tol,
                )
            catch e
                _is_recoverable_hf_newton_error(e) || rethrow()
                continue
            end
            pass.valid || continue
            smaller_dt = anderson_dt_changed(state.dt, snapshot.dt)
            dlnETA = maximum(k -> abs(log(g.ETA5[k] / eta_used[k])), eachindex(g.ETA5))
            if _joint_pass_accepted(pass, dlnETA, state, coords, cfg, ws.hydromech, hf_tol)
                status = :accepted
            elseif closed && smaller_dt && iplast < cfg.solver.max_plastic_iterations
                status = :smaller_dt
                # A pass within its yield limit keeps the old viscosity on the grid
                finalize_plastic_iteration_pass!(
                    g.ETA,
                    g.ETA5,
                    g.ETA00,
                    g.YNY,
                    g.YNY5,
                    g.YNY00,
                    g.YNY_inv_ETA,
                    state.dt,
                    iconfirm,
                )
            end
            status === :failed && continue
            record = (;
                start=name,
                full_steps,
                yield_residual=ws.YERRNOD[iconfirm],
                pass.dlnR,
                dlnETA,
            )
            break
        end
        status === :accepted && (record = (; record..., _joint_pass_growth(ctx)...))
    finally
        if status === :failed
            _joint_restore!(state, ws, snapshot)
            _release_direct_solver_cache!(ws.hydromech_cache)
            ws.hydromech_cache = cache
        else
            _release_direct_solver_cache!(cache)
        end
    end
    rec = JointSolveRecord(;
        timestep=state.timestep,
        titer=titer,
        dt=state.dt,
        passes=iplast,
        status=status,
        starts=n_starts,
        iterations=n_iterations,
        wall=time() - t0,
        record...,
    )
    push!(ws.joint.records, rec)
    failed_starts = _joint_failed_starts(rec)
    @info "joint yield-fracture solve" rec.status rec.timestep rec.titer dt_yr =
        rec.dt / cfg.time.yearlength rec.passes rec.start rec.full_steps failed_starts rec.iterations rec.yield_residual rec.dlnR rec.dlnETA rec.growth rec.index rec.n_yield rec.n_open rec.n_partly_open rec.n_tipping wall_s =
        rec.wall
    return (; status, pass=status === :failed ? nothing : pass)
end

"""
    _joint_failed_starts(record) -> Int

Number of tries of a joint solve that led to no result.

# Arguments
- `record`: `JointSolveRecord`

# Returns
- all tries of a failed solve, all but the last one of another solve
"""
function _joint_failed_starts(record::JointSolveRecord)::Int
    return record.starts - (record.status === :failed ? 0 : 1)
end

"""
    _joint_solve_summary(records) -> NamedTuple

Joint solves of 1 telemetry row. The counts of faces and the growth are the largest values
of the accepted solves, 0 without an accepted solve. The growth is `NaN` if no accepted
solve has a known one.

# Arguments
- `records`: vector of `JointSolveRecord`

# Returns
- `(; n_solves, n_failed, n_unstable, n_partly_open, n_tipping, growth, n_failed_starts, starts)`:
  number of joint solves, of those without a solution, of accepted solutions that ordinary
  passes with a common damping factor would leave (growth above 1), of faces at most 1 %
  above their strength, of faces that open further by themselves, the largest growth, the
  number of tries without a result in all solves, and the names of the starts that led to a
  result, also to a shorter time step, each once in the order of the first use and joined
  with `+` (`"none"` without one)
"""
function _joint_solve_summary(records::Vector{JointSolveRecord})
    accepted = filter(r -> r.status === :accepted, records)
    known = filter(!isnan, [r.growth for r in accepted])
    starts = unique(r.start for r in records if r.status !== :failed)
    return (;
        n_solves=length(records),
        n_failed=count(r -> r.status === :failed, records),
        n_unstable=count(r -> r.growth > 1.0, accepted),
        n_partly_open=maximum(r -> r.n_partly_open, accepted; init=0),
        n_tipping=maximum(r -> r.n_tipping, accepted; init=0),
        growth=isempty(known) ? (isempty(accepted) ? 0.0 : NaN) : maximum(known),
        n_failed_starts=sum(_joint_failed_starts, records; init=0),
        starts=isempty(starts) ? "none" : join(starts, "+"),
    )
end
