# Hydromechanical Stokes-Darcy assembly, solve, and plastic iteration step

"""
Assemble and solve the coupled Stokes-Darcy linear system of equations.

$(SIGNATURES)

Without pore water (`has_pore_water` false, `porosity.model = :henke2012`) every P node,
of rock and of sticky air, is flagged in `ws.hydromech.dry_nodes` and holds no water in the
system: its solid continuity row has no compaction term and no fluid pressure, with the
drained compressibility `betasolid`; its fluid row is `pf = pr`; and no Darcy flux
crosses its faces. The water porosity, permeability and compressibility then change no
velocity and no pressure.

# Raises
- `ArgumentError` if `cfg.geometry.spherical_flow = true` with a solver, metric or MPI
  setting that `_validate_spherical_flow` refuses.
"""
function assemble_and_solve_hydromechanical!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    iplast::Int,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
)
    _validate_spherical_flow(cfg)
    dry_nodes = _dry_p_nodes!(ws, state)
    recompute_bulk_viscosity!(
        state.grids.ETA,
        state.grids.ETAP,
        state.grids.ETAPHI,
        state.grids.PHI,
        cfg.solver.etaphikoef,
    )
    fill!(state.grids.S_vent_grid, 0.0)

    ws.hydromech.pr_presolve .= state.grids.pr
    ws.hydromech.pf_presolve .= state.grids.pf

    darcy_elim_val = cfg.solver.darcy_elimination
    if darcy_elim_val
        L = assemble_hydromechanical_4var_lse!(
            state.grids.ETA,
            state.grids.ETAP,
            state.grids.GGG,
            state.grids.GGGP,
            state.grids.SXY0,
            state.grids.SXX0,
            state.grids.RHOX,
            state.grids.RHOY,
            state.grids.RHOFX,
            state.grids.RHOFY,
            state.grids.RX,
            state.grids.RY,
            state.grids.ETAPHI,
            state.grids.BETAPHI,
            state.grids.PHI,
            state.grids.gx,
            state.grids.gy,
            state.grids.pr0,
            state.grids.pf0,
            state.grids.DMP,
            state.dt,
            ws.R;
            coords=coords,
            betasolid=cur_betasolid,
            betafluid=cur_betafluid,
            phimin=cfg.poroelasticity.phimin,
            phimax=cfg.poroelasticity.phimax,
            hydrofracture=cfg.poroelasticity.hydrofracture,
            pr=state.grids.pr,
            pf=state.grids.pf,
            TEN=state.grids.TEN,
            KX=state.grids.KX,
            KY=state.grids.KY,
            PHIX=state.grids.PHIX,
            PHIY=state.grids.PHIY,
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            kappa_frac=cfg.poroelasticity.kappa_frac,
            gamma_frac=cfg.poroelasticity.gamma_frac,
            k_frac_max=cfg.poroelasticity.k_frac_max,
            ramp_width=cfg.poroelasticity.ramp_width,
            theta_frac=cfg.poroelasticity.theta_frac,
            rx_floor_prefactor=cfg.poroelasticity.rx_floor_prefactor,
            rx_eff_prev=ws.hydromech.rx_eff_prev,
            ry_eff_prev=ws.hydromech.ry_eff_prev,
            rx_eff_out=ws.hydromech.rx_eff,
            ry_eff_out=ws.hydromech.ry_eff,
            L=ws.hydromech.L,
            venting=cfg.venting.active,
            venting_mode=cfg.venting.mode,
            k_vent=cfg.venting.k_vent,
            conductance_factor=cfg.venting.conductance_factor,
            ice_sealing=cfg.venting.ice_sealing,
            t_freeze=cfg.venting.t_freeze,
            dt_seal=cfg.venting.dt_seal,
            k_seal_min_ratio=cfg.venting.k_seal_min_ratio,
            rplanet=state.accumulators.rplanet,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            spherical_flow=cfg.geometry.spherical_flow,
            S330=cfg.geometry.spherical_flow ? state.grids.S330 : nothing,
            P_amb=state.accumulators.P_amb,
            venting_species=cfg.venting.species,
            tk=state.grids.tk1,
            eta_fluid_surf=cfg.materials.etafluidmm[2],
            L_sub=cfg.venting.L_sublimation,
            S_vent_out=state.grids.S_vent_grid,
            DQPF=state.grids.DQPF,
            fluid_overpressure_coupling=cfg.reaction.fluid_overpressure_coupling,
            psurface=cfg.geometry.psurface,
            workspace=ws.hydromech,
            dry_nodes=dry_nodes,
        )
    else
        L = assemble_hydromechanical_lse!(
            state.grids.ETA,
            state.grids.ETAP,
            state.grids.GGG,
            state.grids.GGGP,
            state.grids.SXY0,
            state.grids.SXX0,
            state.grids.RHOX,
            state.grids.RHOY,
            state.grids.RHOFX,
            state.grids.RHOFY,
            state.grids.RX,
            state.grids.RY,
            state.grids.ETAPHI,
            state.grids.BETAPHI,
            state.grids.PHI,
            state.grids.gx,
            state.grids.gy,
            state.grids.pr0,
            state.grids.pf0,
            state.grids.DMP,
            state.dt,
            ws.R;
            coords=coords,
            betasolid=cur_betasolid,
            betafluid=cur_betafluid,
            phimin=cfg.poroelasticity.phimin,
            phimax=cfg.poroelasticity.phimax,
            hydrofracture=cfg.poroelasticity.hydrofracture,
            pr=state.grids.pr,
            pf=state.grids.pf,
            TEN=state.grids.TEN,
            KX=state.grids.KX,
            KY=state.grids.KY,
            PHIX=state.grids.PHIX,
            PHIY=state.grids.PHIY,
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            kappa_frac=cfg.poroelasticity.kappa_frac,
            gamma_frac=cfg.poroelasticity.gamma_frac,
            k_frac_max=cfg.poroelasticity.k_frac_max,
            ramp_width=cfg.poroelasticity.ramp_width,
            theta_frac=cfg.poroelasticity.theta_frac,
            rx_floor_prefactor=cfg.poroelasticity.rx_floor_prefactor,
            rx_eff_prev=ws.hydromech.rx_eff_prev,
            ry_eff_prev=ws.hydromech.ry_eff_prev,
            rx_eff_out=ws.hydromech.rx_eff,
            ry_eff_out=ws.hydromech.ry_eff,
            L=ws.hydromech.L,
            venting=cfg.venting.active,
            venting_mode=cfg.venting.mode,
            k_vent=cfg.venting.k_vent,
            conductance_factor=cfg.venting.conductance_factor,
            ice_sealing=cfg.venting.ice_sealing,
            t_freeze=cfg.venting.t_freeze,
            dt_seal=cfg.venting.dt_seal,
            k_seal_min_ratio=cfg.venting.k_seal_min_ratio,
            rplanet=state.accumulators.rplanet,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            spherical_flow=cfg.geometry.spherical_flow,
            S330=cfg.geometry.spherical_flow ? state.grids.S330 : nothing,
            P_amb=state.accumulators.P_amb,
            venting_species=cfg.venting.species,
            tk=state.grids.tk1,
            eta_fluid_surf=cfg.materials.etafluidmm[2],
            L_sub=cfg.venting.L_sublimation,
            S_vent_out=state.grids.S_vent_grid,
            DQPF=state.grids.DQPF,
            fluid_overpressure_coupling=cfg.reaction.fluid_overpressure_coupling,
            psurface=cfg.geometry.psurface,
            workspace=ws.hydromech,
            dry_nodes=dry_nodes,
        )
    end

    if cfg.solver.hydromech_solver == :matrix_free
        rx_mf = if cfg.poroelasticity.hydrofracture && ws.hydromech.rx_eff !== nothing
            ws.hydromech.rx_eff
        else
            state.grids.RX
        end
        ry_mf = if cfg.poroelasticity.hydrofracture && ws.hydromech.ry_eff !== nothing
            ws.hydromech.ry_eff
        else
            state.grids.RY
        end
        op_mf = MatrixFreeStokesDarcyOperator(
            state.grids.ETA,
            state.grids.ETAP,
            state.grids.GGG,
            state.grids.GGGP,
            state.grids.RHOX,
            state.grids.RHOY,
            state.grids.RHOFX,
            state.grids.RHOFY,
            rx_mf,
            ry_mf,
            state.grids.ETAPHI,
            state.grids.BETAPHI,
            state.grids.PHI,
            state.grids.gx,
            state.grids.gy,
            state.dt;
            coords=coords,
            betasolid=cur_betasolid,
            betafluid=cur_betafluid,
            phimin=cfg.poroelasticity.phimin,
            phimax=cfg.poroelasticity.phimax,
        )
        _, stats = solve_hydromechanical_iterative!(
            op_mf,
            ws.R,
            ws.S;
            coords=coords,
            method=cfg.solver.krylov_method,
            rtol=cfg.solver.krylov_rtol,
            atol=cfg.solver.krylov_atol,
            maxiter=cfg.solver.krylov_maxiter,
            restart=cfg.solver.krylov_restart,
            preconditioner=cfg.solver.preconditioner,
            mg_levels=cfg.solver.mg_levels,
            mg_pre_smooth=cfg.solver.mg_pre_smooth,
            mg_post_smooth=cfg.solver.mg_post_smooth,
            mg_smoother=cfg.solver.mg_smoother,
            mg_omega=cfg.solver.mg_omega,
        )
        if !stats.solved
            error("Matrix-free Krylov solver failed: $(stats.status)")
        end
    elseif cfg.solver.hydromech_solver == :iterative
        _, stats = solve_hydromechanical_iterative!(
            L,
            ws.R,
            ws.S;
            coords=coords,
            method=cfg.solver.krylov_method,
            rtol=cfg.solver.krylov_rtol,
            atol=cfg.solver.krylov_atol,
            maxiter=cfg.solver.krylov_maxiter,
            restart=cfg.solver.krylov_restart,
            preconditioner=cfg.solver.preconditioner,
            mg_levels=cfg.solver.mg_levels,
            mg_pre_smooth=cfg.solver.mg_pre_smooth,
            mg_post_smooth=cfg.solver.mg_post_smooth,
            mg_smoother=cfg.solver.mg_smoother,
            mg_omega=cfg.solver.mg_omega,
        )
        if !stats.solved
            error("Iterative Krylov solver failed: $(stats.status)")
        end
    else
        ws.hydromech_cache = _solve_direct_lse!(
            ws.S, L, ws.R, ws.hydromech_cache, cfg.solver, :hydromech
        )
    end

    return nothing
end

"""
    _dry_p_nodes!(ws, state) -> Union{Nothing,Matrix{Bool}}

P-node flags of dry material for the Stokes-Darcy assembly (keyword `dry_nodes`):
`nothing` with pore water; without it (`porosity.model = :henke2012`) no material holds
water, rock and sticky air alike, so `ws.hydromech.dry_nodes` is set to `true` everywhere.

# Arguments
- `ws`: simulation workspaces, hold the flags.
- `state`: simulation state with the markers.

# Returns
- `nothing` or the flags `ws.hydromech.dry_nodes`.
"""
function _dry_p_nodes!(ws::SimulationWorkspaces, state)
    has_pore_water(state.markers) && return nothing
    return fill!(ws.hydromech.dry_nodes, true)
end

"""
Check whether 0-based `UmfpackLU` CSC indices match 1-based `SparseMatrixCSC` indices.

$(SIGNATURES)

# Parameters
- `F`: existing UMFPACK LU factorization
- `L`: sparse coefficient matrix in 1-based CSC format

# Returns
- `Bool`: `true` when dimensions and nonzero sparsity pattern match identically
"""
function _same_csc_pattern(
    F::SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}, L::SparseMatrixCSC{Float64,Int64}
)
    (F.m == size(L, 1) && F.n == size(L, 2)) || return false
    (length(F.colptr) == length(L.colptr) && length(F.rowval) == length(L.rowval)) ||
        return false
    @inbounds for i in eachindex(F.colptr, L.colptr)
        F.colptr[i] + 1 == L.colptr[i] || return false
    end
    @inbounds for i in eachindex(F.rowval, L.rowval)
        F.rowval[i] + 1 == L.rowval[i] || return false
    end
    return true
end

"""
Solve sparse linear system `L * S = R` in-place via UMFPACK, reusing symbolic factorization when `cache` matches the CSC sparsity pattern of `L`.

$(SIGNATURES)

# Parameters
- `S`: preallocated solution vector modified in-place
- `L`: sparse coefficient matrix in CSC format
- `R`: right-hand-side vector
- `cache`: previous `UmfpackLU` factorization or `nothing`

# Returns
- `SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}`: updated LU factorization
"""
function _solve_direct_umfpack!(
    S::Vector{Float64},
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    @nospecialize(cache)
)
    L_umf = if any(iszero, L.nzval)
        dropzeros!(SparseMatrixCSC(L.m, L.n, copy(L.colptr), copy(L.rowval), copy(L.nzval)))
    else
        L
    end
    F =
        if cache isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64} &&
            _same_csc_pattern(cache, L_umf)
            lu!(cache, L_umf; check=false)
            issuccess(cache) ? cache : lu(L_umf)
        else
            lu(L_umf)
        end
    ldiv!(S, F, R)
    if !all(isfinite, S)
        error("Direct UMFPACK solver produced non-finite solution")
    end
    return F
end

"""
Evaluate the row-scaled backward residual `max_i |r_i| / max(sum_j |L_ij| * ||S_dof(j)||_inf + |R_i|, eps(Float64))`.

$(SIGNATURES)

Each row `i` of `r = L * S - R` is normalized by its own row operator magnitude weighted by
the domain-wide peak magnitude of each coupled field component (`dof_stride`), so continuity
and momentum equations of vastly different numerical scales are checked with equal relative
sensitivity while centerline zero-crossings and homogeneous Dirichlet rows remain well-scaled.
Returns `Inf` if `L`, `S`, or `R` contains any non-finite (`NaN` or `Inf`) entry.

# Parameters
- `L`: sparse coefficient matrix in 1-based CSC format
- `S`: candidate solution vector
- `R`: right-hand-side vector
- `work`: optional preallocated residual scratch vector of length `size(L, 1)`
- `scale_work`: optional preallocated row-scale scratch vector of length `size(L, 1)`
- `dof_stride`: interleaved degrees of freedom per grid node (`1`, `4`, or `6`)

# Returns
- `Float64`: maximum row-scaled backward residual (`0.0` when `L * S == R`, `Inf` on non-finite input)

# Throws
- `DimensionMismatch`: if `size(L)` does not match `(length(R), length(S))`
- `ArgumentError`: if `dof_stride < 1`
"""
function _relative_lse_residual(
    L::SparseMatrixCSC{Float64,Int64},
    S::AbstractVector{Float64},
    R::AbstractVector{Float64};
    work::Union{Nothing,Vector{Float64}}=nothing,
    scale_work::Union{Nothing,Vector{Float64}}=nothing,
    dof_stride::Int=1,
)::Float64
    n = length(R)
    (size(L, 1) == n && size(L, 2) == length(S)) || throw(
        DimensionMismatch(
            "L of size $(size(L)) does not match length(R)=$n, length(S)=$(length(S))"
        ),
    )
    dof_stride >= 1 || throw(ArgumentError("dof_stride must be >= 1, got $dof_stride"))
    eff_stride = mod(n, dof_stride) == 0 ? dof_stride : 1
    s_max = zeros(Float64, eff_stride)
    @inbounds for j in 1:length(S)
        sj = S[j]
        isfinite(sj) || return Inf
        aj = abs(sj)
        c = ((j - 1) % eff_stride) + 1
        aj > s_max[c] && (s_max[c] = aj)
    end
    buf = (work !== nothing && length(work) == n) ? work : Vector{Float64}(undef, n)
    d_buf = if scale_work !== nothing && length(scale_work) == n
        scale_work
    else
        Vector{Float64}(undef, n)
    end
    @inbounds for i in 1:n
        ri = R[i]
        isfinite(ri) || return Inf
        buf[i] = ri
        d_buf[i] = abs(ri)
    end
    @inbounds for col in 1:size(L, 2)
        sc = s_max[((col - 1) % eff_stride) + 1]
        s_col = S[col]
        for p in L.colptr[col]:(L.colptr[col + 1] - 1)
            v = L.nzval[p]
            isfinite(v) || return Inf
            row = L.rowval[p]
            buf[row] -= v * s_col
            d_buf[row] += abs(v) * sc
        end
    end
    worst = 0.0
    @inbounds for i in 1:n
        a = abs(buf[i])
        isfinite(a) || return Inf
        a == 0.0 && continue
        ratio = a / max(d_buf[i], eps(Float64))
        ratio > worst && (worst = ratio)
    end
    return worst
end

"""
Dispatch direct sparse linear solve `L * S = R` to UMFPACK or 64-bit Intel oneMKL PARDISO.

$(SIGNATURES)

# Parameters
- `S`: preallocated solution vector modified in-place
- `L`: sparse coefficient matrix in 1-based CSC format
- `R`: right-hand-side vector
- `cache`: reusable direct-solver factorization cache or `nothing`
- `solver_cfg`: solver configuration (`SolverConfig`)
- `system_tag`: `:hydromech` or `:thermal`

# Returns
- Updated direct-solver cache (`UmfpackLU` or `MKLPardiso64Cache`).

# Throws
- `ArgumentError`: if `direct_solver = :mkl_pardiso` when `MKL_jll` is not loaded or unavailable.
"""
function _solve_direct_lse!(
    S::Vector{Float64},
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    @nospecialize(cache),
    solver_cfg::SolverConfig,
    system_tag::Symbol,
)
    resolved = _resolve_direct_solver(solver_cfg)
    if resolved === :umfpack
        if cache !== nothing && !(cache isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64})
            _release_direct_solver_cache!(cache)
        end
        return _solve_direct_umfpack!(S, L, R, cache)
    elseif resolved === :mkl_pardiso
        _mkl_pardiso_available() || throw(
            ArgumentError(
                "solver.direct_solver = :mkl_pardiso requires MKL_jll to be loaded and available on this platform",
            ),
        )
        if cache isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}
            cache = nothing
        end
        nt = if solver_cfg.pardiso_nthreads > 0
            solver_cfg.pardiso_nthreads
        else
            Threads.nthreads()
        end
        two_level = system_tag === :thermal ? 1 : 0
        dof_stride = if system_tag === :thermal
            1
        else
            (solver_cfg.darcy_elimination ? 4 : 6)
        end
        return _mkl_pardiso_solve!(
            Val(:mkl),
            S,
            L,
            R,
            cache,
            nt,
            solver_cfg.pardiso_max_refine,
            two_level;
            dof_stride=dof_stride,
        )
    else
        throw(ArgumentError("Unsupported solver.direct_solver = :$resolved"))
    end
end

"""
Unpack hydromechanical linear system solution vector into staggered grid velocity, pressure, and Darcy flux fields.

$(SIGNATURES)

# Arguments
- `state`: Current simulation state.
- `coords`: Staggered grid coordinates.
- `cfg`: Simulation configuration.
- `ws`: Simulation workspaces.

# Returns
- `nothing`
"""
function _unpack_hydromechanical_solution!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
)
    g = state.grids
    if cfg.solver.darcy_elimination
        process_hydromechanical_4var_solution!(ws.S, g.vx, g.vy, g.pr, g.pf; coords=coords)
        reconstruct_darcy_fluxes!(
            g.qxD,
            g.qyD,
            g.pf,
            g.RHOFX,
            g.RHOFY,
            g.RX,
            g.RY,
            g.gx,
            g.gy,
            coords;
            hydrofracture=cfg.poroelasticity.hydrofracture,
            pr=ws.hydromech.pr_presolve,
            pf_eff=ws.hydromech.pf_presolve,
            TEN=g.TEN,
            KX=g.KX,
            KY=g.KY,
            PHIX=g.PHIX,
            PHIY=g.PHIY,
            PHI=g.PHI,
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            kappa_frac=cfg.poroelasticity.kappa_frac,
            gamma_frac=cfg.poroelasticity.gamma_frac,
            k_frac_max=cfg.poroelasticity.k_frac_max,
            ramp_width=cfg.poroelasticity.ramp_width,
            rx_floor_prefactor=cfg.poroelasticity.rx_floor_prefactor,
            rx_eff=ws.hydromech.rx_eff,
            ry_eff=ws.hydromech.ry_eff,
            dry_nodes=has_pore_water(state.markers) ? nothing : ws.hydromech.dry_nodes,
        )
    else
        process_hydromechanical_solution!(
            ws.S, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=coords
        )
    end
    return nothing
end

"""
    _marker_pressure_grid(state)

Grid pressure that `update_marker_pressures!` reads as the fluid pressure of the markers.
With the dry porosity group (`porosity.model = henke2012`) the pores hold no fluid, so
the markers take the total pressure `grids.pr`; otherwise the fluid pressure `grids.pf`.

# Arguments
- `state`: Simulation state with the marker groups and the pressure grids.

# Returns
- `Matrix{Float64}`: `state.grids.pr` or `state.grids.pf` [Pa].
"""
function _marker_pressure_grid(state::SimulationState)
    return haskey(state.markers.groups, :porosity) ? state.grids.pr : state.grids.pf
end

"""
Interpolate P-node pressure field onto planetesimal markers.

$(SIGNATURES)

# Arguments
- `pfm0`: Marker pressure vector [Pa], updated in-place.
- `xm`: Marker x-coordinates [m].
- `ym`: Marker y-coordinates [m].
- `tm`: Marker phase indices.
- `pf`: Fluid pressure at P nodes [Pa].
- `pr`: Total solid pressure at P nodes [Pa].
- `marknum`: Number of active markers.
- `coords`: Staggered grid coordinates.
- `p_cavitation`: Cavitation lower pressure bound [Pa].
- `pfcoeff`: Under-relaxation blending coefficient in `[0, 1)`.

# Returns
- `nothing`
"""
function update_marker_pressures!(
    pfm0::AbstractVector{Float64},
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    pf::AbstractMatrix{Float64},
    pr::AbstractMatrix{Float64},
    marknum::Int;
    coords::GridCoordinates=default_grid_coordinates(),
    p_cavitation::Float64=1.0e7,
    pfcoeff::Float64=0.0,
)
    p_grid = any(!iszero, pf) ? pf : pr
    any(!iszero, p_grid) || return nothing
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    @inbounds for m in 1:marknum
        if tm[m] < 3
            i, j, weights = fix_weights(
                xm[m],
                ym[m],
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )
            p_interp = max(-p_cavitation, dot4(grid_vector(i, j, p_grid), weights))
            pfm0[m] =
                pfcoeff > 0.0 ? (p_interp * (1.0 - pfcoeff) + pfm0[m] * pfcoeff) : p_interp
        else
            pfm0[m] = 0.0
        end
    end
    return nothing
end

"""
    _cell_fractured(g, i, j, pore_water) -> Bool

Whether the basic cell `(i, j)` is hydrofractured: its effective pressure, the mean of
`pr - pf` over its 4 P nodes, is at or below minus the tensile strength `TEN`
(`is_hydrofracture_breached`). Without pore water (`porosity.model = :henke2012`) no fluid
drives a fracture, so the cell is never fractured.

# Arguments
- `g`: grids with `pr`, `pf` [Pa] at the P nodes and `TEN` [Pa] at the basic nodes.
- `i`, `j`: row and column of the basic cell.
- `pore_water`: `has_pore_water` of the markers.

# Returns
- `Bool`: `true` for a fractured cell.
"""
function _cell_fractured(g, i::Int, j::Int, pore_water::Bool)
    pore_water || return false
    peff_c =
        0.25 * (
            g.pr[i, j] + g.pr[i + 1, j] + g.pr[i, j + 1] + g.pr[i + 1, j + 1] - g.pf[i, j] -
            g.pf[i + 1, j] - g.pf[i, j + 1] - g.pf[i + 1, j + 1]
        )
    return is_hydrofracture_breached(peff_c, g.TEN[i, j])
end

"""
Postprocess hydromechanical solution, adapt timestep, and check plastic convergence.

$(SIGNATURES)

Without pore water (`has_pore_water` false, `porosity.model = :henke2012`) the solve holds
no water (`assemble_and_solve_hydromechanical!`): `pf = pr` and the Darcy fluxes are 0.
The compaction rate `APHI` is still computed on the grid, but it moves no marker. The
time step then has no `aphimax` and no fluid heat limit,
its fluid displacement limit takes the solid velocities `vx`, `vy` instead of `vxf`,
`vyf` and the solid limit `time.dxymax` instead of `time.dxymax_fluid`, and the returned
`aphimax` (telemetry `dt_aphimax_max`) is 0. The plastic yield
check takes the pore pressure `geometry.psurface` instead of `pf`, and no cell is
fractured (`_cell_fractured`).
"""
function postprocess_hydromechanical_solution!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    iplast::Int,
    dt_step_initial::Float64,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
)
    g = state.grids
    _unpack_hydromechanical_solution!(state, coords, cfg, ws)

    aphimax = compute_Aϕ!(
        g.APHI,
        g.ETAPHI,
        g.BETAPHI,
        g.PHI,
        g.pr,
        g.pf,
        g.pr0,
        g.pf0,
        state.dt;
        coords=coords,
        betasolid=cur_betasolid,
        phimin=cfg.poroelasticity.phimin,
        phimax=cfg.poroelasticity.phimax,
        S_vent=cfg.venting.active ? g.S_vent_grid : nothing,
    )

    compute_fluid_velocities!(
        g.PHIX, g.PHIY, g.qxD, g.qyD, g.vx, g.vy, g.vxf, g.vyf; coords=coords
    )
    # The explicit fluid heat term of the thermal step stays bounded for dt <= 1 / rate
    fluid_heat_rate = fluid_advection_inflow_rate(
        g.tk1,
        g.qxD,
        g.qyD,
        g.RHOCP,
        fluid_heat_capacity(cfg);
        coords=coords,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=state.accumulators.xcenter,
        ycenter=state.accumulators.ycenter,
    )
    # Without pore water (henke2012) APHI, the pore-water heat and the Darcy velocity
    # change no marker, so none of them limits the time step
    pore_water = has_pore_water(state.markers)
    pore_water || (aphimax = 0.0)
    pore_water || (fluid_heat_rate = 0.0)

    dt_solve = state.dt
    maxDTcurrent = maximum(abs, g.DT0)
    state.dt = compute_adaptive_timestep(
        g.vx,
        g.vy,
        ifelse(pore_water, g.vxf, g.vx),
        ifelse(pore_water, g.vyf, g.vy),
        state.dt,
        aphimax;
        coords=coords,
        dxymax_val=cfg.time.dxymax,
        dxymax_fluid_val=ifelse(pore_water, cfg.time.dxymax_fluid, cfg.time.dxymax),
        fluid_heat_rate=fluid_heat_rate,
        dphimax_val=cfg.solver.dphimax,
        dt_ref=dt_step_initial,
        maxDTcurrent=maxDTcurrent,
        DTmax_val=cfg.time.DTmax,
        dt_longest_val=cfg.time.dt_longest * cfg.time.yearlength,
        max_v_seg=state.accumulators.max_v_seg_prev,
        max_subcycles=cfg.coreformation.max_subcycles,
        cfl_settling=cfg.coreformation.cfl_settling,
        DQPF=g.DQPF,
        cfl_reaction=cfg.reaction.cfl_reaction,
        dphi_reaction_max=cfg.reaction.dphi_reaction_max,
    )

    # Re-solve viscoelastic-poroelastic system when adaptive timestep shrinks state.dt
    if state.dt < dt_solve * (1.0 - 1.0e-12)
        g.pr .= ws.hydromech.pr_presolve
        g.pf .= ws.hydromech.pf_presolve
        assemble_and_solve_hydromechanical!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
        )
        _unpack_hydromechanical_solution!(state, coords, cfg, ws)
        compute_fluid_velocities!(
            g.PHIX, g.PHIY, g.qxD, g.qyD, g.vx, g.vy, g.vxf, g.vyf; coords=coords
        )
    end

    n_flips_iter = 0
    for j in 1:coords.Nx, i in 1:coords.Ny
        is_breached = _cell_fractured(g, i, j, pore_water)
        if is_breached != ws.fractured_cells_prev[i, j]
            n_flips_iter += 1
        end
        ws.fractured_cells[i, j] = is_breached
    end
    ws.fractured_cells_prev .= ws.fractured_cells
    ws.hydromech.rx_eff_prev .= ws.hydromech.rx_eff
    ws.hydromech.ry_eff_prev .= ws.hydromech.ry_eff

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
    sph = cfg.geometry.spherical_flow
    sph && _spherical_stress_update!(
        g,
        coords,
        state.dt;
        xcenter=state.accumulators.xcenter,
        ycenter=state.accumulators.ycenter,
    )

    aphimax = compute_Aϕ!(
        g.APHI,
        g.ETAPHI,
        g.BETAPHI,
        g.PHI,
        g.pr,
        g.pf,
        g.pr0,
        g.pf0,
        state.dt;
        coords=coords,
        betasolid=cur_betasolid,
        phimin=cfg.poroelasticity.phimin,
        phimax=cfg.poroelasticity.phimax,
        S_vent=cfg.venting.active ? g.S_vent_grid : nothing,
    )
    symmetrize_p_node_observables!(g.SXX, g.APHI, g.PHI, g.pr, g.pf, g.ps)
    pore_water || (aphimax = 0.0)

    adjustment_ok = compute_nodal_adjustment!(
        g.ETA,
        g.ETA0,
        g.ETA5,
        g.GGG,
        g.SXX,
        g.SXY,
        g.pr,
        g.pf,
        g.COH,
        g.TEN,
        g.FRI,
        g.YNY,
        g.YNY5,
        ws.YERRNOD,
        g.DSY,
        state.dt,
        iplast;
        S33=sph ? g.S33 : nothing,
        pore_pressure=ifelse(pore_water, nothing, cfg.geometry.psurface),
        etawt=cfg.solver.etawt,
        etamax=cfg.solver.etamax,
        etamin=cfg.solver.etamin,
        yerrmax=cfg.solver.yerrmax,
        max_plastic_iterations=cfg.solver.max_plastic_iterations,
    )

    if !adjustment_ok
        state.dt = finalize_plastic_iteration_pass!(
            g.ETA,
            g.ETA5,
            g.ETA00,
            g.YNY,
            g.YNY5,
            g.YNY00,
            g.YNY_inv_ETA,
            state.dt,
            iplast;
            dtstep=cfg.time.dtstep,
            dtcoefdn=cfg.time.dtcoefdn,
        )
    end

    return (; adjustment_ok, aphimax, n_flips_iter)
end

"""
    _plastic_cycle_fields(g, cfg, ws; pore_water=true) -> (fields, scaled)

State carried from one plastic pass to the next, for [`plastic_cycle_record!`](@ref).
`fields` holds the arrays tested node by node: viscosity `g.ETA`, the yield flags `g.YNY`
that the next pass reads, and the effective Darcy resistances when hydrofracture is on.
`scaled` holds the solution unpacked on the grid, each array tested against its own
scale: `g.vx`, `g.vy`, `g.pr`, and with pore water `g.pf`, `g.qxD`, `g.qyD`.

# Arguments

    - g: grid fields of the simulation state
    - cfg: simulation configuration
    - ws: simulation workspaces
    - pore_water: keyword, `has_pore_water` of the markers; without pore water the
      fluid pressure and the Darcy fluxes are left out

# Returns

    - the tuples `(fields, scaled)` of tracked arrays
"""
function _plastic_cycle_fields(
    g, cfg::SimulationConfig, ws::SimulationWorkspaces; pore_water::Bool=true
)
    hm = ws.hydromech
    scaled = pore_water ? (g.vx, g.vy, g.pr, g.pf, g.qxD, g.qyD) : (g.vx, g.vy, g.pr)
    if cfg.poroelasticity.hydrofracture && hm.rx_eff !== nothing && hm.ry_eff !== nothing
        return ((g.ETA, g.YNY, hm.rx_eff, hm.ry_eff), scaled)
    end
    return ((g.ETA, g.YNY), scaled)
end

"""
    _start_plastic_cycle!(g, cfg, ws; pore_water=true) -> (fields, scaled)

Reset `ws.plastic_cycle` before the first plastic pass and return the tracked arrays of
[`_plastic_cycle_fields`](@ref); the ring holds no values when the cycle stop is off.

# Arguments

    - g: grid fields of the simulation state
    - cfg: simulation configuration
    - ws: simulation workspaces, holds the tracker
    - pore_water: keyword, `has_pore_water` of the markers

# Returns

    - the tuples `(fields, scaled)` of tracked arrays
"""
function _start_plastic_cycle!(
    g, cfg::SimulationConfig, ws::SimulationWorkspaces; pore_water::Bool=true
)
    tracked = _plastic_cycle_fields(g, cfg, ws; pore_water=pore_water)
    reset_plastic_cycle!(ws.plastic_cycle, tracked..., cfg.solver.plastic_cycle_window)
    return tracked
end

"""
    _plastic_cycle_stop!(ws, tracked, state, cfg, iplast) -> Bool

Record plastic pass `iplast` in `ws.plastic_cycle` and return true when the loop state is
periodic ([`plastic_cycle_record!`](@ref)), so the loop ends as not converged.

# Arguments

    - ws: simulation workspaces, holds the tracker and the residuals `YERRNOD`
    - tracked: the tuples `(fields, scaled)` of [`_start_plastic_cycle!`](@ref)
    - state: simulation state, gives the time step (s)
    - cfg: simulation configuration, gives `solver.plastic_cycle_window`
    - iplast: index of the plastic pass

# Returns

    - true when the loop state is periodic, else false
"""
function _plastic_cycle_stop!(
    ws::SimulationWorkspaces, tracked, state, cfg, iplast::Integer
)
    Y = ws.YERRNOD[iplast]
    return plastic_cycle_record!(
        ws.plastic_cycle, tracked..., Y, state.dt, cfg.solver.plastic_cycle_window
    )
end

"""
    _anderson_depth(cfg) -> Int

Depth of the Anderson acceleration of the plastic loop: `solver.anderson_depth`, or 0 when
`poroelasticity.theta_frac` is below 1.

# Arguments

    - cfg: simulation configuration

# Returns

    - the depth in use
"""
function _anderson_depth(cfg::SimulationConfig)
    return cfg.poroelasticity.theta_frac < 1.0 ? 0 : cfg.solver.anderson_depth
end

"""
    _start_anderson!(ws, state, cfg) -> nothing

Reset `ws.anderson` before the first plastic pass, sized for the packed state
(pressures `pr`, `pf` and the viscosity ratio of [`anderson_pack_viscosity!`](@ref)), and
pack the first iterate.

# Arguments

    - ws: simulation workspaces, holds the history
    - state: simulation state, gives the grids and the time step (s)
    - cfg: simulation configuration

# Returns

    - nothing
"""
function _start_anderson!(ws::SimulationWorkspaces, state, cfg::SimulationConfig)
    d = _anderson_depth(cfg)
    d == 0 && return nothing
    g = state.grids
    n = length(g.pr) + length(g.pf) + length(g.ETA)
    if ws.anderson.depth != d || length(ws.anderson.f) != n
        ws.anderson = AndersonHistory(d, n)
    end
    reset_anderson!(ws.anderson)
    ws.anderson.dt = state.dt
    _anderson_pack!(ws.anderson.x, g)
    return nothing
end

"""
    _anderson_pack!(v, g) -> v

Pack `pr`, `pf` and the viscosity ratio of the grids into `v`.

# Arguments

    - v: packed state, overwritten
    - g: grid fields

# Returns

    - v
"""
function _anderson_pack!(v::Vector{Float64}, g)
    np, nf = length(g.pr), length(g.pf)
    copyto!(v, 1, g.pr, 1, np)
    copyto!(v, np + 1, g.pf, 1, nf)
    anderson_pack_viscosity!(view(v, (np + nf + 1):length(v)), g.ETA, g.ETA0, g.YNY)
    return v
end

"""
    _anderson_unpack!(g, v, cfg) -> g

Write the packed state `v` back to `pr`, `pf`, `ETA`, `YNY` and `YNY_inv_ETA` of the grids
([`anderson_unpack_viscosity!`](@ref)).

# Arguments

    - g: grid fields, overwritten
    - v: packed state
    - cfg: simulation configuration, gives `solver.etamin` and `solver.etamax` (Pa s)

# Returns

    - g
"""
function _anderson_unpack!(g, v::Vector{Float64}, cfg::SimulationConfig)
    np, nf = length(g.pr), length(g.pf)
    copyto!(g.pr, 1, v, 1, np)
    copyto!(g.pf, 1, v, np + 1, nf)
    anderson_unpack_viscosity!(
        g.ETA,
        g.YNY,
        g.YNY_inv_ETA,
        view(v, (np + nf + 1):length(v)),
        g.ETA0,
        cfg.solver.etamin,
        cfg.solver.etamax,
    )
    return g
end

"""
    _anderson_weights!(w, g; pore_water=true) -> w

Least-squares weights of the packed state: `1 / max(RMS, 1)` of `pr` and of `pf` over the
interior P-nodes (Pa), 0 on the ghost P-nodes, 1 on the viscosity ratio; 1 for a pressure
field that is not finite, so the mixing step falls back to the plain pass. Without pore
water `pf` has weight 0: its residual steers no mixing step.

# Arguments

    - w: weights, overwritten
    - g: grid fields
    - pore_water: keyword, `has_pore_water` of the markers

# Returns

    - w
"""
function _anderson_weights!(w::Vector{Float64}, g; pore_water::Bool=true)
    off = 0
    for (P, weighed) in ((g.pr, true), (g.pf, pore_water))
        Ny1, Nx1 = size(P)
        inner = view(P, 2:(Ny1 - 1), 2:(Nx1 - 1))
        rms = norm(inner) / sqrt(max(length(inner), 1))
        wt = if !weighed
            0.0
        elseif isfinite(rms)
            1.0 / max(rms, 1.0)
        else
            1.0
        end
        for j in 1:Nx1, i in 1:Ny1
            w[off + (j - 1) * Ny1 + i] = (1 < i < Ny1 && 1 < j < Nx1) ? wt : 0.0
        end
        off += length(P)
    end
    w[(off + 1):end] .= 1.0
    return w
end

"""
    _plastic_pass_stop!(ws, tracked, state, cfg, iplast) -> Bool

End of a plastic pass that did not converge: the cycle stop
([`_plastic_cycle_stop!`](@ref)) reads the state of the pass; with Anderson acceleration on,
the stagnation stop ([`anderson_stall_record!`](@ref)) follows, then the state of the next
pass is set by [`anderson_mix!`](@ref). A time step change inside the loop restarts the
history and the stall count from the state of the pass.

# Arguments

    - ws: simulation workspaces, holds the trackers and the residuals `YERRNOD`
    - tracked: the tuples `(fields, scaled)` of [`_start_plastic_cycle!`](@ref)
    - state: simulation state, gives the grids and the time step (s)
    - cfg: simulation configuration
    - iplast: index of the plastic pass

# Returns

    - true when the loop must stop as not converged
"""
function _plastic_pass_stop!(ws::SimulationWorkspaces, tracked, state, cfg, iplast::Integer)
    _plastic_cycle_stop!(ws, tracked, state, cfg, iplast) && return true
    _anderson_depth(cfg) == 0 && return false
    h = ws.anderson
    g = state.grids
    _anderson_pack!(h.g, g)
    if anderson_dt_changed(state.dt, h.dt)
        # The pass state starts a new history and stall count, as at the start of the loop.
        reset_anderson!(h)
        h.dt = state.dt
        copyto!(h.x, h.g)
        return false
    end
    Y = ws.YERRNOD[iplast]
    anderson_stall_record!(h, Y, state.dt, cfg.solver.plastic_stall_passes) && return true
    if !h.wset
        _anderson_weights!(h.w, g; pore_water=has_pore_water(state.markers))
        h.wset = true
    end
    anderson_mix!(h.xn, h.x, h.g, h, h.w)
    _anderson_unpack!(g, h.xn, cfg)
    _anderson_pack!(h.x, g)
    return false
end

"""
Solve Stokes-Darcy fluid-solid equations with non-linear plastic iterations.

$(SIGNATURES)
"""
function solve_stokes_darcy!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    dt_step_initial::Float64,
)
    g = state.grids
    g.ETA00 .= g.ETA
    g.YNY00 .= g.YNY
    cur_betasolid = state.timestep == 1 ? 0.0 : cfg.poroelasticity.betasolid
    cur_betafluid = state.timestep == 1 ? 0.0 : cfg.poroelasticity.betafluid
    if state.timestep == 1
        g.BETAPHI .= 0.0
    end

    ws.hydromech.pf_prev_iter .= g.pf
    ws.hydromech.rx_eff .= g.RX
    ws.hydromech.ry_eff .= g.RY
    ws.hydromech.rx_eff_prev .= g.RX
    ws.hydromech.ry_eff_prev .= g.RY

    pore_water = has_pore_water(state.markers)
    for j in 1:coords.Nx, i in 1:coords.Ny
        ws.fractured_cells_prev[i, j] = _cell_fractured(g, i, j, pore_water)
    end

    dt_aphimax_step_max = 0.0
    n_flips_last = 0
    n_flips_step_total = 0
    plastic_converged = false
    max_plastic_iterations_val = cfg.solver.max_plastic_iterations
    n_plastic_passes = 0
    cycle_fields = _start_plastic_cycle!(g, cfg, ws; pore_water=pore_water)
    _start_anderson!(ws, state, cfg)

    for iplast in 1:max_plastic_iterations_val
        assemble_and_solve_hydromechanical!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
        )
        res = postprocess_hydromechanical_solution!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            dt_step_initial=dt_step_initial,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
        )
        dt_aphimax_step_max = max(dt_aphimax_step_max, state.dt * res.aphimax)
        n_flips_last = res.n_flips_iter
        n_flips_step_total += res.n_flips_iter
        n_plastic_passes = iplast

        if res.adjustment_ok
            plastic_converged = true
            break
        end
        _plastic_pass_stop!(ws, cycle_fields, state, cfg, iplast) && break
    end

    if !plastic_converged
        last_plastic_residual = if 1 <= n_plastic_passes <= length(ws.YERRNOD)
            ws.YERRNOD[n_plastic_passes]
        else
            0.0
        end
        return (;
            plastic_converged=false,
            last_plastic_residual=last_plastic_residual,
            n_plastic_passes=n_plastic_passes,
            dt_aphimax_step_max=dt_aphimax_step_max,
            n_flips_last=n_flips_last,
            n_flips_step_total=n_flips_step_total,
        )
    end

    if !cfg.reaction.active || titer == 1
        update_marker_pressures!(
            state.markers.core.pfm0,
            state.markers.core.xm,
            state.markers.core.ym,
            state.markers.core.tm,
            _marker_pressure_grid(state),
            g.pr,
            length(state.markers);
            coords=coords,
            p_cavitation=cfg.reaction.p_cavitation,
            pfcoeff=0.0,
        )
    end

    cfg.venting.active && _refresh_venting_rate!(state, coords, cfg)

    return (;
        plastic_converged=true,
        last_plastic_residual=0.0,
        n_plastic_passes=n_plastic_passes,
        dt_aphimax_step_max=dt_aphimax_step_max,
        n_flips_last=n_flips_last,
        n_flips_step_total=n_flips_step_total,
    )
end

"""
    _refresh_venting_rate!(state, coords, cfg)

Recompute the venting loss rate `state.grids.S_vent_grid` [1/s] from the solved pressures,
with the face multipliers of `geometry.spherical_flow` as in the assembly.

# Returns
- `nothing`
"""
function _refresh_venting_rate!(state, coords, cfg)
    g = state.grids
    apply_venting_surface_boundary!(
        nothing,
        nothing,
        g.tk1,
        coords,
        state.accumulators.rplanet,
        state.accumulators.xcenter,
        state.accumulators.ycenter,
        state.accumulators.P_amb;
        species=cfg.venting.species,
        k_vent=cfg.venting.k_vent,
        conductance_factor=cfg.venting.conductance_factor,
        mode=cfg.venting.mode,
        hydrofracture=cfg.poroelasticity.hydrofracture,
        ice_sealing=cfg.venting.ice_sealing,
        t_freeze=cfg.venting.t_freeze,
        dt_seal=cfg.venting.dt_seal,
        k_seal_min_ratio=cfg.venting.k_seal_min_ratio,
        kappa_frac=cfg.poroelasticity.kappa_frac,
        gamma_frac=cfg.poroelasticity.gamma_frac,
        k_frac_max=cfg.poroelasticity.k_frac_max,
        ramp_width=cfg.poroelasticity.ramp_width,
        pr=g.pr,
        pf=g.pf,
        TEN=g.TEN,
        PHI=g.PHI,
        phimin=cfg.poroelasticity.phimin,
        dt=state.dt,
        eta_fluid_surf=cfg.materials.etafluidmm[2],
        L_sub=cfg.venting.L_sublimation,
        S_vent_out=g.S_vent_grid,
        spherical_flow=cfg.geometry.spherical_flow,
    )
    return nothing
end
