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
    use_precomputed_r_eff::Bool=false,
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
            use_precomputed_r_eff=use_precomputed_r_eff,
            L=ws.hydromech.L,
            venting=cfg.venting.active,
            venting_mode=cfg.venting.mode,
            k_vent=cfg.venting.k_vent,
            conductance_factor=cfg.venting.conductance_factor,
            ice_sealing=cfg.venting.ice_sealing,
            t_freeze=effective_venting_freeze_temperature(cfg),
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
            use_precomputed_r_eff=use_precomputed_r_eff,
            L=ws.hydromech.L,
            venting=cfg.venting.active,
            venting_mode=cfg.venting.mode,
            k_vent=cfg.venting.k_vent,
            conductance_factor=cfg.venting.conductance_factor,
            ice_sealing=cfg.venting.ice_sealing,
            t_freeze=effective_venting_freeze_temperature(cfg),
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
Re-solve the hydromechanical LSE after adaptive timestep shrinkage during a full Stokes-Darcy pass.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `titer`: Outer thermomechanical iteration index (`Int`).
- `iplast`: Plastic iteration index (`Int`).
- `cur_betasolid`: Active solid compressibility [1/Pa].
- `cur_betafluid`: Active pore-fluid compressibility [1/Pa].

# Returns
- `nothing`
"""
function _resolve_shrunk_dt_hydromechanical!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    iplast::Int,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
    use_precomputed_r_eff::Bool=false,
)::Nothing
    g = state.grids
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
        use_precomputed_r_eff=use_precomputed_r_eff,
    )
    _unpack_hydromechanical_solution!(state, coords, cfg, ws)
    compute_fluid_velocities!(
        g.PHIX, g.PHIY, g.qxD, g.qyD, g.vx, g.vy, g.vxf, g.vyf; coords=coords
    )
    return nothing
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
    skip_lse_solve::Bool=false,
    use_precomputed_r_eff::Bool=false,
)
    g = state.grids
    skip_lse_solve || _unpack_hydromechanical_solution!(state, coords, cfg, ws)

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
        dxymax_air_val=_effective_dxymax_air(cfg.time),
        rock_halo_p=ws.rock_halo_p,
    )

    # Re-solve viscoelastic-poroelastic system when adaptive timestep shrinks state.dt
    if state.dt < dt_solve * (1.0 - 1.0e-12)
        skip_lse_solve &&
            return (; adjustment_ok=false, aphimax, n_flips_iter=0, dt_shrunk=true)
        _resolve_shrunk_dt_hydromechanical!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
            use_precomputed_r_eff=use_precomputed_r_eff,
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

    return (; adjustment_ok, aphimax, n_flips_iter, dt_shrunk=false)
end

"""
    _plastic_cycle_fields(g, cfg, ws; pore_water=true, use_hf=false) -> (fields, scaled)

State carried from one plastic pass to the next, for [`plastic_cycle_record!`](@ref).
`fields` holds the arrays tested node by node: viscosity `g.ETA`, the yield flags `g.YNY`
that the next pass reads, the effective Darcy resistances when hydrofracture is on, and
`ws.hf_relax.step_cap` and `ws.hf_relax.beta` when `use_hf = true`.
`scaled` holds the solution unpacked on the grid, each array tested against its own
scale: `g.vx`, `g.vy`, `g.pr`, and with pore water `g.pf`, `g.qxD`, `g.qyD`.

# Arguments

    - g: grid fields of the simulation state
    - cfg: simulation configuration
    - ws: simulation workspaces
    - pore_water: keyword, `has_pore_water` of the markers; without pore water the
      fluid pressure and the Darcy fluxes are left out
    - use_hf: keyword, include adaptive trust radii, damping weights, and rescue generation signal for the coupled HF loop

# Returns

    - the tuples `(fields, scaled)` of tracked arrays

# Throws

    - Nothing
"""
function _plastic_cycle_fields(
    g,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    pore_water::Bool=true,
    use_hf::Bool=false,
)
    hm = ws.hydromech
    scaled = pore_water ? (g.vx, g.vy, g.pr, g.pf, g.qxD, g.qyD) : (g.vx, g.vy, g.pr)
    if use_hf && hm.rx_eff !== nothing && hm.ry_eff !== nothing
        return (
            (
                g.ETA,
                g.YNY,
                hm.rx_eff,
                hm.ry_eff,
                ws.hf_relax.step_cap,
                ws.hf_relax.beta,
                ws.hf_relax.rescue_sig,
            ),
            scaled,
        )
    end
    if cfg.poroelasticity.hydrofracture && hm.rx_eff !== nothing && hm.ry_eff !== nothing
        return ((g.ETA, g.YNY, hm.rx_eff, hm.ry_eff), scaled)
    end
    return ((g.ETA, g.YNY), scaled)
end

"""
    _start_plastic_cycle!(g, cfg, ws; pore_water=true, use_hf=false) -> (fields, scaled)

Reset `ws.plastic_cycle` before the first plastic pass and return the tracked arrays of
[`_plastic_cycle_fields`](@ref); the ring holds no values when the cycle stop is off.

# Arguments

    - g: grid fields of the simulation state
    - cfg: simulation configuration
    - ws: simulation workspaces, holds the tracker
    - pore_water: keyword, `has_pore_water` of the markers
    - use_hf: keyword, include adaptive trust radii, damping weights, and rescue generation signal for the coupled HF loop

# Returns

    - the tuples `(fields, scaled)` of tracked arrays

# Throws

    - `DomainError`: negative `solver.plastic_cycle_window` via [`reset_plastic_cycle!`](@ref)
"""
function _start_plastic_cycle!(
    g,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    pore_water::Bool=true,
    use_hf::Bool=false,
)
    tracked = _plastic_cycle_fields(g, cfg, ws; pore_water=pore_water, use_hf=use_hf)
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
    _use_coupled_hf_solver(cfg, pore_water) -> Bool

Return `true` when the coupled hydrofracture-plasticity adaptive log-relaxation loop
applies (`poroelasticity.hydrofracture`, active pore water, and `_anderson_depth(cfg) > 0`).

# Arguments
- `cfg`: simulation configuration
- `pore_water`: `has_pore_water(state.markers)`

# Returns
- `Bool`
"""
function _use_coupled_hf_solver(cfg::SimulationConfig, pore_water::Bool)::Bool
    return cfg.poroelasticity.hydrofracture && pore_water && _anderson_depth(cfg) > 0
end

"""
    _evaluate_raw_hf_resistances!(ws, g, cfg) -> nothing

Evaluate raw unrelaxed hydrofracture resistances from `(g.pr, g.pf)` into
`(ws.hydromech.rx_raw, ws.hydromech.ry_raw)`.

# Arguments
- `ws`: simulation workspaces
- `g`: grid arrays
- `cfg`: simulation configuration

# Returns
- `nothing`
"""
function _evaluate_raw_hf_resistances!(ws::SimulationWorkspaces, g, cfg::SimulationConfig)
    po = cfg.poroelasticity
    _fill_raw_hydrofracture_resistances!(
        ws.hydromech.rx_raw,
        ws.hydromech.ry_raw,
        g.RX,
        g.RY,
        g.pr,
        g.pf,
        g.TEN,
        g.PHIX,
        g.PHIY;
        kphim0=cfg.materials.kphim0,
        phim0_val=cfg.thermodynamics.phim0,
        phimin_val=po.phimin,
        kappa_frac=po.kappa_frac,
        gamma_frac=po.gamma_frac,
        k_frac_max=po.k_frac_max,
        ramp_width=po.ramp_width,
        rx_floor_prefactor=po.rx_floor_prefactor,
    )
    return nothing
end

"""
    _hf_pack!(v, g, rx_mat, ry_mat, r_floor) -> v

Pack `[log(ETA/ETA0), log(rx_mat/RX), log(ry_mat/RY)]` into `v` over active internal faces.

# Arguments
- `v`: length `length(ETA) + length(RX) + length(RY)` buffer, overwritten
- `g`: grid arrays
- `rx_mat`, `ry_mat`: face resistance matrices to pack [Pa s / m^2]
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]

# Returns
- `v`
"""
function _hf_pack!(
    v::Vector{Float64},
    g,
    rx_mat::AbstractMatrix{Float64},
    ry_mat::AbstractMatrix{Float64},
    r_floor::Float64,
)
    n_eta = length(g.ETA)
    n_rx = length(g.RX)
    Ny1, Nx1 = size(g.RX)
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    anderson_pack_viscosity!(view(v, 1:n_eta), g.ETA, g.ETA0, g.YNY)
    anderson_pack_resistance!(
        view(v, (n_eta + 1):(n_eta + n_rx)), rx_mat, g.RX, r_floor, ix_rng, jx_rng
    )
    anderson_pack_resistance!(
        view(v, (n_eta + n_rx + 1):length(v)), ry_mat, g.RY, r_floor, iy_rng, jy_rng
    )
    return v
end

"""
    _hf_unpack_resistances!(hm, v, g, r_floor) -> nothing

Unpack the log-resistance slices of `v` into `(hm.rx_eff, hm.ry_eff)` over active internal
Darcy faces with exact physical bounds `[r_floor, max(R0, r_floor)]`.

# Arguments
- `hm`: hydromechanical workspace, `rx_eff` and `ry_eff` overwritten
- `v`: packed log-state vector
- `g`: grid arrays supplying `ETA`, `RX`, and `RY`
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]

# Returns
- `nothing`
"""
function _hf_unpack_resistances!(
    hm::HydromechanicalLSEWorkspace, v::Vector{Float64}, g, r_floor::Float64
)
    n_eta = length(g.ETA)
    n_rx = length(g.RX)
    Ny1, Nx1 = size(g.RX)
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    anderson_unpack_resistance!(
        hm.rx_eff, view(v, (n_eta + 1):(n_eta + n_rx)), g.RX, r_floor, ix_rng, jx_rng
    )
    anderson_unpack_resistance!(
        hm.ry_eff, view(v, (n_eta + n_rx + 1):length(v)), g.RY, r_floor, iy_rng, jy_rng
    )
    return nothing
end

"""
    _hf_unpack!(g, hm, v, cfg, r_floor) -> nothing

Unpack coupled log-state `v` back into `(g.ETA, g.YNY, g.YNY_inv_ETA)` and
`(hm.rx_eff, hm.ry_eff)` with exact physical bounds.

# Arguments
- `g`: grid arrays, viscosity and yield flags overwritten
- `hm`: hydromechanical workspace, `rx_eff` and `ry_eff` overwritten
- `v`: packed log-state vector
- `cfg`: simulation configuration
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]

# Returns
- `nothing`
"""
function _hf_unpack!(
    g,
    hm::HydromechanicalLSEWorkspace,
    v::Vector{Float64},
    cfg::SimulationConfig,
    r_floor::Float64,
)
    n_eta = length(g.ETA)
    anderson_unpack_viscosity!(
        g.ETA,
        g.YNY,
        g.YNY_inv_ETA,
        view(v, 1:n_eta),
        g.ETA0,
        cfg.solver.etamin,
        cfg.solver.etamax,
    )
    _hf_unpack_resistances!(hm, v, g, r_floor)
    return nothing
end

"""
    _start_hf_relax!(ws, state, cfg; warm_hf=false, beta_eta_init=0.5, beta_r_init=0.3, beta_min=1e-3, beta_eta_max=1.0, beta_r_max=0.6, cap=1.5, rescue_after=100, lambda_max=1.0e6, flip_decay_r=0.8, decay_floor_r=0.002) -> Float64

Configure `ws.hf_relax` for per-component adaptive sign-flip trust-radius log-relaxation
in `[log(min(1, ETA/ETA0)) (with yield-flag sentinel), log(rx_eff/RX), log(ry_eff/RY)]`,
initialize `(rx_eff, ry_eff)` (either warm-clamped from `titer - 1` or via one damped
pass-0 step from pre-solve `(pr, pf)`), and return `r_floor`.

# Arguments
- `ws`: simulation workspaces
- `state`: simulation state
- `cfg`: simulation configuration
- `warm_hf`: when `true`, preserve and re-clamp carried `(rx_eff, ry_eff)` without a pass-0 jump
- `beta_eta_init`, `beta_r_init`: initial viscosity and resistance relaxation weights
- `beta_min`: lower relaxation weight bound
- `beta_eta_max`, `beta_r_max`: upper viscosity and resistance relaxation weights
- `cap`: maximum single-pass log-state residual magnitude
- `rescue_after`: consecutive stalled passes before rescue mode activates (default `100`)
- `lambda_max`: heuristic moving-target slope limit in rescue mode (default `1.0e6`)
- `flip_decay_r`: per-flip resistance ceiling decay factor in rescue mode (default `0.8`)
- `decay_floor_r`: minimum resistance ceiling in rescue mode (default `0.002`)

# Returns
- `Float64`: hydrofracture resistance floor `rx_floor_prefactor / k_frac_max` [Pa s / m^2]

# Throws
- `DomainError`: invalid damping bounds, caps, or rescue parameters validated by [`reset_adaptive_relax!`](@ref)
"""
function _start_hf_relax!(
    ws::SimulationWorkspaces,
    state::SimulationState,
    cfg::SimulationConfig;
    warm_hf::Bool=false,
    beta_eta_init::Float64=0.5,
    beta_r_init::Float64=0.3,
    beta_min::Float64=1.0e-3,
    beta_eta_max::Float64=1.0,
    beta_r_max::Float64=0.6,
    cap::Float64=1.5,
    rescue_after::Int=100,
    lambda_max::Float64=1.0e6,
    flip_decay_r::Float64=0.8,
    decay_floor_r::Float64=0.002,
)::Float64
    g = state.grids
    hm = ws.hydromech
    n_eta = length(g.ETA)
    n = n_eta + length(g.RX) + length(g.RY)
    if length(ws.hf_relax.x) != n
        ws.hf_relax = AdaptiveRelaxationState(n)
    end
    st = ws.hf_relax
    st.beta_init[1:n_eta] .= beta_eta_init
    st.beta_init[(n_eta + 1):n] .= beta_r_init
    fill!(st.beta_min, beta_min)
    st.beta_max[1:n_eta] .= beta_eta_max
    st.beta_max[(n_eta + 1):n] .= beta_r_max
    fill!(st.cap, cap)
    st.flip_decay[1:n_eta] .= 1.0
    st.flip_decay[(n_eta + 1):n] .= flip_decay_r
    st.decay_floor[1:n_eta] .= beta_min
    st.decay_floor[(n_eta + 1):n] .= decay_floor_r
    st.rescue_after = rescue_after
    st.lambda_max = lambda_max
    reset_adaptive_relax!(st)
    st.dt = state.dt

    r_floor = cfg.poroelasticity.rx_floor_prefactor / cfg.poroelasticity.k_frac_max
    if warm_hf
        _hf_pack!(st.x, g, hm.rx_eff, hm.ry_eff, r_floor)
    else
        _evaluate_raw_hf_resistances!(ws, g, cfg)
        _hf_pack!(st.g, g, hm.rx_raw, hm.ry_raw, r_floor)
        anderson_pack_viscosity!(view(st.x, 1:n_eta), g.ETA, g.ETA0, g.YNY)
        @inbounds for k in (n_eta + 1):n
            st.x[k] = clamp(beta_r_init * st.g[k], -cap, cap)
        end
    end
    _hf_unpack_resistances!(hm, st.x, g, r_floor)
    _hf_pack!(st.x, g, hm.rx_eff, hm.ry_eff, r_floor)
    return r_floor
end

"""
    _hf_fields_finite(g, hm, dlnR) -> Bool

Return `true` when active coupled hydrofracture-plasticity fields and `dlnR` are finite.

# Arguments
- `g`: grid arrays (`ETA`, `ETA5`, `ETA0`, `vx`, `vy`, `pr`, `pf`, `qxD`, `qyD`)
- `hm`: hydromechanical workspace (`rx_eff`, `ry_eff`)
- `dlnR`: log-resistance residual

# Returns
- `Bool`
"""
function _hf_fields_finite(g, hm::HydromechanicalLSEWorkspace, dlnR::Float64)::Bool
    return isfinite(dlnR) &&
           all(isfinite, g.ETA) &&
           all(isfinite, g.ETA5) &&
           all(isfinite, g.ETA0) &&
           all(isfinite, hm.rx_eff) &&
           all(isfinite, hm.ry_eff) &&
           all(isfinite, g.vx) &&
           all(isfinite, g.vy) &&
           all(isfinite, g.pr) &&
           all(isfinite, g.pf) &&
           all(isfinite, g.qxD) &&
           all(isfinite, g.qyD)
end

"""
    _hf_relax_pass_update!(ws, cycle_fields, state, cfg, iplast, adjustment_ok, dlnR, r_floor; hf_tol=0.05, fields_finite=nothing) -> Bool

Advance one non-converged coupled hydrofracture-plasticity pass: finalize viscosity if
`adjustment_ok` held without resistance consistency, check cycle and unified scale-free
stagnation stops, reset relaxation history on mid-pass `dt` cuts, and apply per-component
adaptive sign-flip trust-radius relaxation in coupled log-state.

# Arguments
- `ws`: simulation workspaces
- `cycle_fields`: tracked arrays from `_start_plastic_cycle!`
- `state`: simulation state
- `cfg`: simulation configuration
- `iplast`: current pass index
- `adjustment_ok`: whether yield residual fell below `yerrmax`
- `dlnR`: post-solve maximum `|log(r_raw / r_cur)|` over active internal Darcy faces
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]
- `hf_tol`: log-resistance convergence tolerance (default `0.05`)
- `fields_finite`: optional precomputed result of `_hf_fields_finite` (computed if `nothing`)

# Returns
- `Bool`: `true` when the loop must stop as not converged
"""
function _hf_relax_pass_update!(
    ws::SimulationWorkspaces,
    cycle_fields,
    state::SimulationState,
    cfg::SimulationConfig,
    iplast::Int,
    adjustment_ok::Bool,
    dlnR::Float64,
    r_floor::Float64;
    hf_tol::Float64=0.05,
    fields_finite::Union{Bool,Nothing}=nothing,
)::Bool
    g = state.grids
    hm = ws.hydromech
    st = ws.hf_relax
    !st.pending || throw(
        ArgumentError("_hf_relax_pass_update! called with a pending adaptive_relax_step!"),
    )
    if adjustment_ok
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
    ok_finite = fields_finite === nothing ? _hf_fields_finite(g, hm, dlnR) : fields_finite
    y_cur = ws.YERRNOD[iplast]
    merit = max(y_cur / cfg.solver.yerrmax, dlnR / hf_tol)
    if !(ok_finite && isfinite(y_cur) && isfinite(merit))
        reset_adaptive_relax!(st)
        reset_plastic_cycle!(
            ws.plastic_cycle, cycle_fields..., cfg.solver.plastic_cycle_window
        )
        return true
    end
    if anderson_dt_changed(state.dt, st.dt)
        reset_adaptive_relax!(st)
        st.dt = state.dt
        reset_plastic_cycle!(
            ws.plastic_cycle, cycle_fields..., cfg.solver.plastic_cycle_window
        )
    end
    _plastic_cycle_stop!(ws, cycle_fields, state, cfg, iplast) && return true
    adaptive_relax_stall_record!(st, merit, state.dt, cfg.solver.plastic_stall_passes) &&
        return true
    _hf_pack!(st.g, g, hm.rx_raw, hm.ry_raw, r_floor)
    prev_sig = st.rescue_sig[1]
    if !adaptive_relax_step!(st.xn, st, st.g)
        reset_plastic_cycle!(
            ws.plastic_cycle, cycle_fields..., cfg.solver.plastic_cycle_window
        )
        return true
    end
    if st.rescue_sig[1] != prev_sig
        reset_plastic_cycle!(
            ws.plastic_cycle, cycle_fields..., cfg.solver.plastic_cycle_window
        )
    end
    _hf_unpack!(g, hm, st.xn, cfg, r_floor)
    _hf_pack!(st.x, g, hm.rx_eff, hm.ry_eff, r_floor)
    adaptive_relax_commit!(st)
    return false
end

"""
    _solve_stokes_darcy_plastic_loop!(state, coords, cfg, ws, cycle_fields; titer, dt_step_initial, cur_betasolid, cur_betafluid)

Run the standard plastic iteration loop (plain Picard or pressure-viscosity Anderson).

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `cycle_fields`: tracked field references for periodic limit-cycle detection
- `titer`: outer thermochemical iteration index
- `dt_step_initial`: timestep at step entry [s]
- `cur_betasolid`, `cur_betafluid`: active solid and fluid compressibilities [Pa^-1]

# Returns
- `NamedTuple`: `(; plastic_converged, last_plastic_residual, n_plastic_passes, dt_aphimax_step_max, n_flips_last, n_flips_step_total)`
"""
function _solve_stokes_darcy_plastic_loop!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    cycle_fields;
    titer::Int,
    dt_step_initial::Float64,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
)
    dt_aphimax_step_max = 0.0
    n_flips_last = 0
    n_flips_step_total = 0
    plastic_converged = false
    n_plastic_passes = 0
    _start_anderson!(ws, state, cfg)

    for iplast in 1:cfg.solver.max_plastic_iterations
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

    last_res = if !plastic_converged && 1 <= n_plastic_passes <= length(ws.YERRNOD)
        ws.YERRNOD[n_plastic_passes]
    else
        0.0
    end
    return (;
        plastic_converged,
        last_plastic_residual=last_res,
        n_plastic_passes,
        dt_aphimax_step_max,
        n_flips_last,
        n_flips_step_total,
    )
end

"""
    _solve_stokes_darcy_hf_loop!(state, coords, cfg, ws; titer, dt_step_initial, cur_betasolid, cur_betafluid, hf_tol=0.05, warm_hf=false, rescue_after=100)

Run the coupled hydrofracture-plasticity loop using per-component adaptive sign-flip
trust-radius log-relaxation in `[log(min(1, ETA/ETA0)) (with yield-flag sentinel), log(rx_eff/RX), log(ry_eff/RY)]`
with precomputed face resistances and joint yield (`YERRNOD < yerrmax`) and resistance
(`dlnR < hf_tol`) convergence checks.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `titer`: outer thermochemical iteration index
- `dt_step_initial`: timestep at step entry [s]
- `cur_betasolid`, `cur_betafluid`: active solid and fluid compressibilities [Pa^-1]
- `hf_tol`: log-resistance convergence tolerance (default `0.05`, must be finite and positive)
- `warm_hf`: when `true`, warm-start resistances from `titer - 1` within the same timestep
- `rescue_after`: consecutive stalled passes before rescue mode activates (default `100`, `typemax(Int)` disables rescue)

# Returns
- `NamedTuple`: `(; plastic_converged, last_plastic_residual, n_plastic_passes, dt_aphimax_step_max, n_flips_last, n_flips_step_total)`

# Throws
- `DomainError`: `hf_tol` is not finite and strictly positive, or `rescue_after` is invalid
"""
function _solve_stokes_darcy_hf_loop!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    dt_step_initial::Float64,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
    hf_tol::Float64=0.05,
    warm_hf::Bool=false,
    rescue_after::Int=100,
)
    (isfinite(hf_tol) && hf_tol > 0.0) ||
        throw(DomainError(hf_tol, "hf_tol must be finite and strictly positive"))
    g = state.grids
    hm = ws.hydromech
    dt_aphimax_step_max = 0.0
    n_flips_last = 0
    n_flips_step_total = 0
    plastic_converged = false
    n_plastic_passes = 0
    last_dlnR = 0.0
    r_floor = _start_hf_relax!(ws, state, cfg; warm_hf=warm_hf, rescue_after=rescue_after)
    hf_cycle_fields = _start_plastic_cycle!(g, cfg, ws; pore_water=true, use_hf=true)

    for iplast in 1:cfg.solver.max_plastic_iterations
        assemble_and_solve_hydromechanical!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
            use_precomputed_r_eff=true,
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
            use_precomputed_r_eff=true,
        )
        dt_aphimax_step_max = max(dt_aphimax_step_max, state.dt * res.aphimax)
        n_flips_last = res.n_flips_iter
        n_flips_step_total += res.n_flips_iter
        n_plastic_passes = iplast

        _evaluate_raw_hf_resistances!(ws, g, cfg)
        last_dlnR = hydrofracture_resistance_residual(
            hm.rx_raw, hm.ry_raw, hm.rx_eff, hm.ry_eff, g.RX, g.RY
        )
        state_finite = _hf_fields_finite(g, hm, last_dlnR)
        y_cur = ws.YERRNOD[iplast]
        merit_cur = max(y_cur / cfg.solver.yerrmax, last_dlnR / hf_tol)
        if !(state_finite && isfinite(y_cur) && isfinite(merit_cur))
            reset_adaptive_relax!(ws.hf_relax)
            reset_plastic_cycle!(
                ws.plastic_cycle, hf_cycle_fields..., cfg.solver.plastic_cycle_window
            )
            break
        end
        if res.adjustment_ok && last_dlnR < hf_tol
            if anderson_dt_changed(state.dt, ws.hf_relax.dt)
                reset_adaptive_relax!(ws.hf_relax)
                reset_plastic_cycle!(
                    ws.plastic_cycle, hf_cycle_fields..., cfg.solver.plastic_cycle_window
                )
            end
            plastic_converged = true
            break
        end
        iplast == cfg.solver.max_plastic_iterations && break
        _hf_relax_pass_update!(
            ws,
            hf_cycle_fields,
            state,
            cfg,
            iplast,
            res.adjustment_ok,
            last_dlnR,
            r_floor;
            hf_tol=hf_tol,
            fields_finite=state_finite,
        ) && break
    end

    last_res = if !plastic_converged
        y_last = if 1 <= n_plastic_passes <= length(ws.YERRNOD)
            ws.YERRNOD[n_plastic_passes]
        else
            0.0
        end
        max(y_last, cfg.solver.yerrmax * (last_dlnR / hf_tol))
    else
        0.0
    end
    return (;
        plastic_converged,
        last_plastic_residual=last_res,
        n_plastic_passes,
        dt_aphimax_step_max,
        n_flips_last,
        n_flips_step_total,
    )
end

"""
Refresh marker pressures and surface venting rates after a converged Stokes-Darcy pass.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `titer`: Outer thermomechanical iteration index (`Int`).

# Returns
- `nothing`
"""
function _finalize_converged_stokes_darcy!(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig, titer::Int
)::Nothing
    if !cfg.reaction.active || titer == 1
        update_marker_pressures!(
            state.markers.core.pfm0,
            state.markers.core.xm,
            state.markers.core.ym,
            state.markers.core.tm,
            _marker_pressure_grid(state),
            state.grids.pr,
            length(state.markers);
            coords=coords,
            p_cavitation=cfg.reaction.p_cavitation,
            pfcoeff=0.0,
        )
    end
    cfg.venting.active && _refresh_venting_rate!(state, coords, cfg)
    return nothing
end

"""
Attempt postprocessing, CFL check, and stress/yield verification with frozen velocities and pressures.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `titer`: Outer thermomechanical iteration index (`Int`).
- `dt_step_initial`: Initial trial timestep duration at step entry [s].
- `cur_betasolid`: Active solid compressibility [1/Pa].
- `cur_betafluid`: Active pore-fluid compressibility [1/Pa].

# Returns
- `Tuple{Bool,NamedTuple}`: `(ok, res)` where `ok` is `true` when the skipped solve satisfies all post-checks.
"""
function _attempt_skipped_stokes_postprocess!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    dt_step_initial::Float64,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
)
    g = state.grids
    dt_before = state.dt
    recompute_bulk_viscosity!(g.ETA, g.ETAP, g.ETAPHI, g.PHI, cfg.solver.etaphikoef)
    if cfg.venting.active
        _refresh_venting_rate!(state, coords, cfg)
    else
        fill!(g.S_vent_grid, 0.0)
    end
    ws.fractured_cells_prev .= ws.fractured_cells
    res = postprocess_hydromechanical_solution!(
        state,
        coords,
        cfg,
        ws;
        titer=titer,
        iplast=1,
        dt_step_initial=dt_step_initial,
        cur_betasolid=cur_betasolid,
        cur_betafluid=cur_betafluid,
        skip_lse_solve=true,
    )
    ok =
        !res.dt_shrunk &&
        res.adjustment_ok &&
        res.n_flips_iter == 0 &&
        !any(!iszero, g.YNY) &&
        !any(ws.fractured_cells) &&
        (!cfg.venting.active || _reaction_source_within_skip_tol(state, cfg))
    if !ok
        g.ETA .= g.ETA00
        g.YNY .= g.YNY00
        fill!(g.YNY_inv_ETA, 0.0)
        state.dt = dt_before
        return (false, res)
    end
    _finalize_converged_stokes_darcy!(state, coords, cfg, titer)
    return (true, res)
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
    skip_lse_solve::Bool=false,
    hf_tol::Float64=0.05,
)
    g = state.grids
    hm = ws.hydromech
    if titer == 1
        hm.hf_warm_ready = false
        hm.hf_warm_timestep = -1
    end
    g.ETA00 .= g.ETA
    g.YNY00 .= g.YNY
    cur_betasolid = state.timestep == 1 ? 0.0 : cfg.poroelasticity.betasolid
    cur_betafluid = state.timestep == 1 ? 0.0 : cfg.poroelasticity.betafluid
    if state.timestep == 1
        g.BETAPHI .= 0.0
    end

    hm.pf_prev_iter .= g.pf
    if skip_lse_solve
        ok, skip_res = _attempt_skipped_stokes_postprocess!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            dt_step_initial=dt_step_initial,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
        )
        if ok
            return (;
                plastic_converged=true,
                last_plastic_residual=0.0,
                n_plastic_passes=0,
                dt_aphimax_step_max=state.dt * skip_res.aphimax,
                n_flips_last=0,
                n_flips_step_total=0,
                did_skip_lse=true,
            )
        end
    end

    pore_water = has_pore_water(state.markers)
    use_hf = _use_coupled_hf_solver(cfg, pore_water)
    warm_hf =
        use_hf && titer > 1 && hm.hf_warm_ready && hm.hf_warm_timestep == state.timestep
    hm.hf_warm_ready = false
    hm.hf_warm_timestep = -1
    if warm_hf
        hm.rx_eff_prev .= hm.rx_eff
        hm.ry_eff_prev .= hm.ry_eff
    else
        hm.rx_eff .= g.RX
        hm.ry_eff .= g.RY
        hm.rx_eff_prev .= g.RX
        hm.ry_eff_prev .= g.RY
    end

    for j in 1:coords.Nx, i in 1:coords.Ny
        ws.fractured_cells_prev[i, j] = _cell_fractured(g, i, j, pore_water)
    end

    loop_res = if use_hf
        _solve_stokes_darcy_hf_loop!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            dt_step_initial=dt_step_initial,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
            hf_tol=hf_tol,
            warm_hf=warm_hf,
        )
    else
        cycle_fields = _start_plastic_cycle!(g, cfg, ws; pore_water=pore_water)
        _solve_stokes_darcy_plastic_loop!(
            state,
            coords,
            cfg,
            ws,
            cycle_fields;
            titer=titer,
            dt_step_initial=dt_step_initial,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
        )
    end

    if !loop_res.plastic_converged
        return (;
            plastic_converged=false,
            last_plastic_residual=loop_res.last_plastic_residual,
            n_plastic_passes=loop_res.n_plastic_passes,
            dt_aphimax_step_max=loop_res.dt_aphimax_step_max,
            n_flips_last=loop_res.n_flips_last,
            n_flips_step_total=loop_res.n_flips_step_total,
            did_skip_lse=false,
        )
    end

    _finalize_converged_stokes_darcy!(state, coords, cfg, titer)
    if use_hf
        hm.hf_warm_ready = true
        hm.hf_warm_timestep = state.timestep
    end

    return (;
        plastic_converged=true,
        last_plastic_residual=0.0,
        n_plastic_passes=loop_res.n_plastic_passes,
        dt_aphimax_step_max=loop_res.dt_aphimax_step_max,
        n_flips_last=loop_res.n_flips_last,
        n_flips_step_total=loop_res.n_flips_step_total,
        did_skip_lse=false,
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
        t_freeze=effective_venting_freeze_temperature(cfg),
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

"""
Snapshot current solved state into `StokesSkipWorkspace` as the reference for subsequent skip checks.

$(SIGNATURES)

# Arguments
- `sk`: Stokes-skip workspace (`StokesSkipWorkspace`).
- `state`: Active simulation state (`SimulationState`).

# Returns
- `nothing`

# Throws
- `DimensionMismatch`: If `sk` reference arrays do not match `state.grids` dimensions.
"""
function _snapshot_stokes_skip_reference!(
    sk::StokesSkipWorkspace, state::SimulationState
)::Nothing
    g = state.grids
    (size(sk.tk_ref) == size(g.tk1) && size(sk.eta_ref) == size(g.ETA)) || throw(
        DimensionMismatch(
            "StokesSkipWorkspace sizes $(size(sk.tk_ref)) / $(size(sk.eta_ref)) do not match grids $(size(g.tk1)) / $(size(g.ETA))",
        ),
    )
    copyto!(sk.tk_ref, g.tk1)
    copyto!(sk.phi_ref, g.PHI)
    copyto!(sk.eta_ref, g.ETA)
    copyto!(sk.etaphi_ref, g.ETAPHI)
    copyto!(sk.vx_ref, g.vx)
    copyto!(sk.vy_ref, g.vy)
    sk.has_ref = true
    sk.ref_timestep = state.timestep
    sk.consecutive_skips = 0
    sk.rplanet_ref = state.accumulators.rplanet
    sk.P_amb_ref = state.accumulators.P_amb
    sk.cum_disp_cells = 0.0
    return nothing
end

"""
Check whether step-integrated reaction and surface-venting volume rates fall within the Stokes-skip tolerance.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Bool`: `true` when step-integrated `DQPF`, `DMP`, and active `S_vent_grid` do not exceed `stokes_skip_max_dphi_rxn`.
"""
function _reaction_source_within_skip_tol(
    state::SimulationState, cfg::SimulationConfig
)::Bool
    tol = cfg.solver.stokes_skip_max_dphi_rxn
    g = state.grids
    vent_ok = !cfg.venting.active || state.dt * maximum(abs, g.S_vent_grid) <= tol
    return vent_ok &&
           state.dt * maximum(abs, g.DQPF) <= tol &&
           state.dt * maximum(abs, g.DMP) <= tol
end

"""
Return whether any active rock marker (`tm < 3`) carries positive silicate melt fraction `Fm > 0`.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).

# Returns
- `Bool`: `true` when at least one rock marker has `Fm > 0`.
"""
function _any_active_silicate_melt(state::SimulationState)::Bool
    Fm = state.markers.core.Fm
    tm = state.markers.core.tm
    marknum = length(state.markers)
    @inbounds for m in 1:marknum
        (tm[m] < 3 && Fm[m] > 0.0) && return true
    end
    return false
end

"""
Evaluate rock-halo solid displacement, pore-fluid displacement, and velocity change from `sk.vx_ref` / `sk.vy_ref`.

$(SIGNATURES)

# Arguments
- `g`: Grid arrays (`GridArrays`).
- `sk`: Stokes-skip workspace (`StokesSkipWorkspace`).
- `rock_halo_p`: `Ny1 x Nx1` P-node rock-halo mask (`Matrix{Bool}`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `dt`: Step duration [s].
- `pore_water`: Whether pore water is active (`Bool`).

# Returns
- `NamedTuple`: `(; disp_solid, disp_fluid, vel_err)` in dimensionless grid units [-].
"""
function _rock_halo_velocity_metrics(
    g,
    sk::StokesSkipWorkspace,
    rock_halo_p::Matrix{Bool},
    coords::GridCoordinates,
    dt::Float64,
    pore_water::Bool,
)
    max_vx = 0.0
    max_vxf = 0.0
    max_dvx = 0.0
    @inbounds for j in 1:coords.Nx, i in 1:coords.Ny1
        (rock_halo_p[i, j] || rock_halo_p[i, j + 1]) || continue
        avx = abs(g.vx[i, j])
        avx > max_vx && (max_vx = avx)
        dvx = abs(g.vx[i, j] - sk.vx_ref[i, j])
        dvx > max_dvx && (max_dvx = dvx)
        if pore_water
            avxf = abs(g.vxf[i, j])
            avxf > max_vxf && (max_vxf = avxf)
        end
    end
    max_vy = 0.0
    max_vyf = 0.0
    max_dvy = 0.0
    @inbounds for j in 1:coords.Nx1, i in 1:coords.Ny
        (rock_halo_p[i, j] || rock_halo_p[i + 1, j]) || continue
        avy = abs(g.vy[i, j])
        avy > max_vy && (max_vy = avy)
        dvy = abs(g.vy[i, j] - sk.vy_ref[i, j])
        dvy > max_dvy && (max_dvy = dvy)
        if pore_water
            avyf = abs(g.vyf[i, j])
            avyf > max_vyf && (max_vyf = avyf)
        end
    end
    disp_solid = dt * max(max_vx / coords.dx, max_vy / coords.dy)
    disp_fluid = pore_water ? (dt * max(max_vxf / coords.dx, max_vyf / coords.dy)) : 0.0
    vel_err = dt * max(max_dvx / coords.dx, max_dvy / coords.dy)
    return (; disp_solid, disp_fluid, vel_err)
end

"""
Check rock-halo subsolidus temperature, viscoelastic strain-rate stress increment, and state drift from `sk`.

$(SIGNATURES)

# Arguments
- `g`: Grid arrays (`GridArrays`).
- `sk`: Stokes-skip workspace (`StokesSkipWorkspace`).
- `rock_halo_p`: `Ny1 x Nx1` P-node rock-halo mask (`Matrix{Bool}`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `dt`: Step duration [s].

# Returns
- `Bool`: `true` when all rock-halo P-nodes and enclosed basic nodes satisfy temperature, stress, porosity, and viscosity drift bounds.
"""
function _rock_halo_drift_within_skip_tol(
    g,
    sk::StokesSkipWorkspace,
    rock_halo_p::Matrix{Bool},
    coords::GridCoordinates,
    cfg::SimulationConfig,
    dt::Float64,
)::Bool
    sv = cfg.solver
    T_sol = cfg.thermodynamics.tmsolidphase
    phi_floor = max(cfg.poroelasticity.phimin, 1.0e-6)
    @inbounds for j in 2:coords.Nx, i in 2:coords.Ny
        rock_halo_p[i, j] || continue
        T_cur = g.tk1[i, j]
        T_cur < T_sol || return false
        abs(T_cur - sk.tk_ref[i, j]) <= sv.stokes_skip_max_dT_K || return false
        phi_cur = max(g.PHI[i, j], phi_floor)
        phi_r = max(sk.phi_ref[i, j], phi_floor)
        abs(log(phi_cur / phi_r)) <= sv.stokes_skip_max_dlog_phi || return false
        ep_cur = g.ETAPHI[i, j]
        ep_r = sk.etaphi_ref[i, j]
        if ep_cur > 0.0 && ep_r > 0.0
            abs(log(ep_cur / ep_r)) <= sv.stokes_skip_max_dlog_eta || return false
        end
        eta_p = g.ETAP[i, j]
        G_p = g.GGGP[i, j]
        if eta_p > 0.0 && G_p > 0.0
            eta_ve = (eta_p * G_p * dt) / (G_p * dt + eta_p)
            2.0 * eta_ve * abs(g.EII[i, j]) <= sv.stokes_skip_max_ve_stress_Pa ||
                return false
        end
    end
    @inbounds for j in 1:coords.Nx, i in 1:coords.Ny
        in_h =
            rock_halo_p[i, j] &&
            rock_halo_p[i + 1, j] &&
            rock_halo_p[i, j + 1] &&
            rock_halo_p[i + 1, j + 1]
        in_h || continue
        eta_cur = g.ETA[i, j]
        eta_r = sk.eta_ref[i, j]
        if eta_cur > 0.0 && eta_r > 0.0
            abs(log(eta_cur / eta_r)) <= sv.stokes_skip_max_dlog_eta || return false
        end
    end
    return true
end

"""
Evaluate all 10 physical and numerical preconditions for quiescent Stokes-Darcy solve skipping.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `will_save_snapshot`: Whether a JLD2 snapshot will be written at the end of this step (`Bool`).

# Returns
- `Bool`: `true` when all 10 skip preconditions hold and `ws.rock_halo_p` is populated.
"""
function _can_skip_stokes_darcy(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    will_save_snapshot::Bool=false,
)::Bool
    sv = cfg.solver
    sk = ws.stokes_skip
    g = state.grids
    # Guard 1: Master switch, warm-up steps, snapshot step, cooldown, and max skip interval
    sv.stokes_skip_active || return false
    state.timestep > 2 || return false
    sk.has_ref || return false
    !will_save_snapshot || return false
    sk.cooldown_steps == 0 || return false
    sk.consecutive_skips < sv.stokes_skip_max_interval || return false
    (size(sk.tk_ref) == size(g.tk1) && size(sk.eta_ref) == size(g.ETA)) || return false
    # Guard 2: Monotonic step order and no active rollback on this step
    (state.timestep > sk.ref_timestep && state.timestep != sk.blocked_timestep) ||
        return false
    # Guard 3: Zero plastic yielding and zero hydrofractured cells
    !sk.had_plastic_or_fracture || return false
    !any(!iszero, g.YNY) || return false
    !any(ws.fractured_cells) || return false
    # Guard 4: Fixed planetesimal radius and ambient boundary pressure
    isapprox(state.accumulators.rplanet, sk.rplanet_ref; rtol=0.0, atol=1.0e-9) ||
        return false
    p_scale = max(1.0, abs(sk.P_amb_ref))
    abs(state.accumulators.P_amb - sk.P_amb_ref) <= 1.0e-6 * p_scale || return false
    # Guard 5: Step-integrated reaction and venting volume rates within skip tolerance
    _reaction_source_within_skip_tol(state, cfg) || return false
    # Guard 6: Subsolidus state and negligible segregation velocity
    state.accumulators.max_v_seg_prev <= sv.stokes_skip_max_v_seg || return false
    !_any_active_silicate_melt(state) || return false
    # Guard 10a: Previous step converged smoothly without DTmax reduction
    !sk.thermal_nonlinear_prev || return false

    # Require populated rock_halo_p mask (never skip on vacuous empty mask)
    any(ws.rock_halo_p) || return false
    # Guards 7 and 9: VE strain-rate incremental stress and T/PHI/ETA/ETAPHI drift on rock_halo_p
    _rock_halo_drift_within_skip_tol(g, sk, ws.rock_halo_p, coords, cfg, state.dt) ||
        return false
    # Guard 8: Cumulative rock-halo solid and single-step pore-fluid displacement
    vm = _rock_halo_velocity_metrics(
        g, sk, ws.rock_halo_p, coords, state.dt, has_pore_water(state.markers)
    )
    sk.cum_disp_cells + vm.disp_solid <= sv.stokes_skip_max_disp_cells || return false
    vm.disp_fluid <= sv.stokes_skip_max_disp_cells || return false
    return true
end

"""
Update `StokesSkipWorkspace` and `stokes_skips_total` at the end of a converged thermomechanical step.

$(SIGNATURES)

# Arguments
- `state`: Active simulation state (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `step_did_skip`: Whether the step reused the reference Stokes-Darcy solve (`Bool`).
- `had_pl_or_fr`: Whether plastic yielding, fracture flips, or >1 plastic pass occurred (`Bool`).
- `th_nonlinear`: Whether thermal `DTmax` cut the step (`Bool`).

# Returns
- `nothing`
"""
function _record_stokes_skip_step_end!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    step_did_skip::Bool,
    had_pl_or_fr::Bool,
    th_nonlinear::Bool,
)::Nothing
    sk = ws.stokes_skip
    g = state.grids
    pore_water = has_pore_water(state.markers)
    if step_did_skip
        vm = _rock_halo_velocity_metrics(
            g, sk, ws.rock_halo_p, coords, state.dt, pore_water
        )
        state.accumulators.stokes_skips_total += 1
        sk.consecutive_skips += 1
        sk.cum_disp_cells += vm.disp_solid
        sk.had_plastic_or_fracture = had_pl_or_fr
        sk.thermal_nonlinear_prev = th_nonlinear
        return nothing
    end
    # Guard 10b: Periodic full-solve velocity-error feedback against frozen skip reference
    if cfg.solver.stokes_skip_active && sk.has_ref && sk.consecutive_skips > 0
        vm = _rock_halo_velocity_metrics(
            g, sk, ws.rock_halo_p, coords, state.dt, pore_water
        )
        if vm.vel_err > cfg.solver.stokes_skip_max_vel_err_cells
            sk.cooldown_steps = max(sk.cooldown_steps, 2)
        end
    elseif sk.cooldown_steps > 0 && !had_pl_or_fr && !th_nonlinear
        sk.cooldown_steps -= 1
    end
    _snapshot_stokes_skip_reference!(sk, state)
    sk.had_plastic_or_fracture = had_pl_or_fr
    sk.thermal_nonlinear_prev = th_nonlinear
    return nothing
end
