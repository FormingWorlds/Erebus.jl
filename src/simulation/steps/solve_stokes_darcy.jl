# Hydromechanical Stokes-Darcy assembly, solve, and plastic iteration step

"""
Reject a trial loss at a pressure node without rock markers.

# Arguments
- `ws`: Workspaces with the trial rate [1/s] and rock masks.
- `markers`: Current rock and air markers.
- `coords`: Coordinates of the grid [m].

# Returns
- `nothing`. A nonzero trial refreshes both masks from the current markers.

# Throws
- `DimensionMismatch` if a rate or mask has the wrong grid size.
- `ArgumentError` if a node with no rock receives a source.
"""
function _check_steam_support!(ws, markers, coords)
    rate = ws.hydromech.steam_loss
    rate === nothing && return nothing
    rock, halo = ws.rock_p_raw, ws.rock_halo_p
    size(rate) == size(rock) == size(halo) == (coords.Ny1, coords.Nx1) ||
        throw(DimensionMismatch("Steam loss and rock masks must fit the pressure grid"))
    all(iszero, rate) && return nothing
    update_rock_halo_mask!(rock, halo, markers, coords)
    for k in CartesianIndices(rate)
        if !iszero(rate[k]) && !rock[k]
            throw(ArgumentError("Steam loss requires rock at pressure node $k"))
        end
    end
    return nothing
end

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
- `ArgumentError` for steam loss on a boundary, a dry node or a node without rock.
- `DomainError` for an invalid steam rate or trial duration.
- `DimensionMismatch` if the trial rate or rock masks do not fit the grid.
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
    _check_steam_support!(ws, state.markers, coords)
    dry_nodes = _dry_p_nodes!(ws, state)
    recompute_bulk_viscosity!(
        state.grids.ETA,
        state.grids.ETAP,
        state.grids.ETAPHI,
        state.grids.PHI,
        cfg.solver.etaphikoef,
    )
    ws.hydromech.pr_presolve .= state.grids.pr
    ws.hydromech.pf_presolve .= state.grids.pf
    vents = _active_vents(state, cfg, ws.hydromech)
    vents === nothing || _update_vent_conductance!(vents, state, coords, cfg)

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
            vents=vents,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            spherical_flow=cfg.geometry.spherical_flow,
            S330=cfg.geometry.spherical_flow ? state.grids.S330 : nothing,
            steam_loss=ws.hydromech.steam_loss,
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
            vents=vents,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            spherical_flow=cfg.geometry.spherical_flow,
            S330=cfg.geometry.spherical_flow ? state.grids.S330 : nothing,
            steam_loss=ws.hydromech.steam_loss,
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
            ws.S, L, ws.R, ws.hydromech_cache, cfg.solver, :hydromech, ws.umfpack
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
- `cache`: previous `UmfpackLU` factorization or `nothing`. A failed in-place
  factorization invalidates the factors until the next successful factorization.
- `dof_stride`: fields per node, 1 for heat and 4 or 6 for flow.
- `stats`: scratch vectors and residual statistics for this simulation.

# Returns
- `SparseArrays.UMFPACK.UmfpackLU{Float64,Int64}`: updated LU factorization

# Throws
- `ArgumentError` for a nonpositive field count, an incomplete group of fields
  or a scratch vector that is the same object as the other scratch vector, `S` or `R`.
- `SingularException` if factorization fails on a singular system.
- `ErrorException` for a nonfinite solution or residual, or a residual above
  `1e-8` after two corrections with the same factors.
"""
function _solve_direct_umfpack!(
    S::Vector{Float64},
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    @nospecialize(cache);
    dof_stride::Int=1,
    stats::UmfpackWorkspace=UmfpackWorkspace(),
)
    dof_stride >= 1 || throw(ArgumentError("dof_stride must be >= 1, got $dof_stride"))
    iszero(rem(length(S), dof_stride)) ||
        throw(ArgumentError("Each node must have $dof_stride fields"))
    stats.work !== stats.scale ||
        throw(ArgumentError("The residual and row scales need separate buffers"))
    any(b -> b === S || b === R, (stats.work, stats.scale)) &&
        throw(ArgumentError("UMFPACK scratch vectors must differ from S and R"))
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
    stats.solves += 1
    work = resize!(stats.work, length(R))
    scale_work = resize!(stats.scale, length(R))
    limit = 1.0e-8
    residual = _relative_lse_residual(L, S, R; work, scale_work, dof_stride)
    stats.max_before = max(stats.max_before, residual)
    step = 0
    while step < 2 && isfinite(residual) && residual > limit
        # The residual calculation leaves R - L*S in work. Reuse the row
        # scale vector for the correction in solution units.
        ldiv!(scale_work, F, work)
        S .+= scale_work
        step += 1
        residual = _relative_lse_residual(L, S, R; work, scale_work, dof_stride)
    end
    stats.max_after = max(stats.max_after, residual)
    if residual <= limit
        step > 0 && (stats.corrected += 1)
        return F
    end
    stats.refused += 1
    all(isfinite, S) || error("Direct UMFPACK solver produced non-finite solution")
    return error("Direct UMFPACK solver failed (finite=true, rel_res=$residual)")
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
    eff_stride = mod(length(S), dof_stride) == 0 ? dof_stride : 1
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
        di = d_buf[i]
        (isfinite(a) && isfinite(di)) || return Inf
        a == 0.0 && continue
        ratio = a / max(di, eps(Float64))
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
- `stats`: optional UMFPACK workspace for this simulation.

# Returns
- Updated direct-solver cache (`UmfpackLU` or `MKLPardiso64Cache`).

# Throws
- `ArgumentError` if PARDISO requires an unavailable or unloaded `MKL_jll`.
- `SingularException` if UMFPACK cannot factor a singular matrix.
- `ErrorException` if the direct solver rejects the solution or its residual.
"""
function _solve_direct_lse!(
    S::Vector{Float64},
    L::SparseMatrixCSC{Float64,Int64},
    R::Vector{Float64},
    @nospecialize(cache),
    solver_cfg::SolverConfig,
    system_tag::Symbol,
    stats::Union{Nothing,UmfpackWorkspace}=nothing,
)
    resolved = _resolve_direct_solver(solver_cfg)
    if resolved === :umfpack
        if cache !== nothing && !(cache isa SparseArrays.UMFPACK.UmfpackLU{Float64,Int64})
            _release_direct_solver_cache!(cache)
        end
        stride = system_tag === :thermal ? 1 : (solver_cfg.darcy_elimination ? 4 : 6)
        return _solve_direct_umfpack!(
            S,
            L,
            R,
            cache;
            dof_stride=stride,
            stats=isnothing(stats) ? UmfpackWorkspace() : stats,
        )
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
- `dry_nodes`: Optional P-node dry-material mask (`missing` auto-detects from `has_pore_water`).

# Returns
- `nothing`
"""
function _unpack_hydromechanical_solution!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    dry_nodes=missing,
)
    g = state.grids
    dry_use = if dry_nodes === missing
        has_pore_water(state.markers) ? nothing : ws.hydromech.dry_nodes
    else
        dry_nodes
    end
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
            dry_nodes=dry_use,
        )
    else
        process_hydromechanical_solution!(
            ws.S, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=coords
        )
        if dry_use !== nothing
            ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(
                coords.Ny1, coords.Nx1
            )
            @inbounds for j in jx_rng, i in ix_rng
                _dry_face(dry_use, i, j, i, j + 1) && (g.qxD[i, j] = 0.0)
            end
            @inbounds for j in jy_rng, i in iy_rng
                _dry_face(dry_use, i, j, i + 1, j) && (g.qyD[i, j] = 0.0)
            end
        end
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
Solve the pressures and velocities of a pass again from the pressures before it, with a shorter
time step or with other states of the vents.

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
function _solve_pass_again!(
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
    _update_pore_loss_rate!(state, coords, cfg) -> Float64

Set `state.grids.APHI` [1/s] from the solved fluxes with [`compute_Aϕ!`](@ref).

# Arguments
- `state`: simulation state with the solved Darcy fluxes and the vent rate
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `Float64`: largest absolute value of `APHI` [1/s]
"""
function _update_pore_loss_rate!(state, coords, cfg)::Float64
    g = state.grids
    return compute_Aϕ!(
        g.APHI,
        g.PHI,
        g.qxD,
        g.qyD;
        coords=coords,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=state.accumulators.xcenter,
        ycenter=state.accumulators.ycenter,
        S_vent=g.S_vent_grid,
        DQPF=cfg.reaction.fluid_overpressure_coupling ? g.DQPF : nothing,
    )
end

"""
Postprocess hydromechanical solution, adapt timestep, and check plastic convergence.

$(SIGNATURES)

Without pore water (`has_pore_water` false, `porosity.model = :henke2012`) the solve holds
no water (`assemble_and_solve_hydromechanical!`): `pf = pr` and the Darcy fluxes are 0.
The loss rate `APHI` of the pore water is still computed on the grid, but it moves no marker. The
time step then has no `aphimax` and no fluid heat limit,
its fluid displacement limit takes the solid velocities `vx`, `vy` instead of `vxf`,
`vyf` and the solid limit `time.dxymax` instead of `time.dxymax_fluid`, and the returned
`aphimax` (telemetry `dt_aphimax_max`) is 0. The plastic yield
check takes the pore pressure `geometry.psurface` instead of `pf`, and no cell is
fractured (`_cell_fractured`).

The pass solves the pressures again until each vent has the state that belongs to them
(`_settle_solved_vents!`), and `S_vent_grid` is then the outflow of the solved row. If the rock no
longer yields and the vents do not settle (`vent_open`), the solve has not converged, and the
simulation loop starts the step again with at most half of the time step.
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
    solve_again!() = _solve_pass_again!(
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

    # The limit of the porosity change needs the vent rates of the solved pressures
    vents_settled =
        skip_lse_solve || _settle_solved_vents!(solve_again!, state, coords, cfg, ws)
    aphimax = _update_pore_loss_rate!(state, coords, cfg)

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
        phi=g.PHI,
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
        skip_lse_solve && return (;
            adjustment_ok=false,
            aphimax,
            n_flips_iter=0,
            dt_shrunk=true,
            vent_open=false,
        )
        solve_again!()
        vents_settled = _settle_solved_vents!(solve_again!, state, coords, cfg, ws)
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

    aphimax = _update_pore_loss_rate!(state, coords, cfg)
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
    vent_open = adjustment_ok && !vents_settled
    vent_open && (adjustment_ok = false)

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

    return (; adjustment_ok, aphimax, n_flips_iter, dt_shrunk=false, vent_open)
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
    dry_nodes = has_pore_water(state.markers) ? nothing : hm.dry_nodes
    Ny1, Nx1 = size(g.RX)
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    if warm_hf
        warm_pos = true
        @inbounds for j in jx_rng, i in ix_rng
            _dry_face(dry_nodes, i, j, i, j + 1) && continue
            rv = hm.rx_eff[i, j]
            (isfinite(rv) && rv > 0.0) || (warm_pos=false; break)
        end
        if warm_pos
            @inbounds for j in jy_rng, i in iy_rng
                _dry_face(dry_nodes, i, j, i + 1, j) && continue
                rv = hm.ry_eff[i, j]
                (isfinite(rv) && rv > 0.0) || (warm_pos=false; break)
            end
        end
        warm_pos || return r_floor
        _hf_pack!(st.x, g, hm.rx_eff, hm.ry_eff, r_floor)
    else
        (
            all(isfinite, @view g.PHIX[ix_rng, jx_rng]) &&
            all(isfinite, @view g.PHIY[iy_rng, jy_rng])
        ) || return r_floor
        _evaluate_raw_hf_resistances!(ws, g, cfg)
        _hf_pack!(st.g, g, hm.rx_raw, hm.ry_raw, r_floor)
        anderson_pack_viscosity!(view(st.x, 1:n_eta), g.ETA, g.ETA0, g.YNY)
        @inbounds for k in (n_eta + 1):n
            st.x[k] = clamp(beta_r_init * st.g[k], -cap, cap)
        end
    end
    _hf_unpack_resistances!(hm, st.x, g, r_floor)
    _clamp_hf_resistances_cfg!(hm.rx_eff, hm.ry_eff, g, cfg, r_floor; dry_nodes=dry_nodes)
    _hf_pack!(st.x, g, hm.rx_eff, hm.ry_eff, r_floor)
    return r_floor
end

"""
    _hf_fields_finite(g, hm, dlnR; dry_nodes=nothing) -> Bool

Return `true` when active coupled hydrofracture-plasticity fields, tensile strengths,
surface venting rates, active Darcy face resistances (including masked faces read by
Darcy dissipation), and `dlnR` are finite.

# Arguments
- `g`: grid arrays (`ETA`, `ETA5`, `ETA0`, `TEN`, `vx`, `vy`, `pr`, `pf`, `qxD`, `qyD`, `S_vent_grid`, `RX`, `RY`)
- `hm`: hydromechanical workspace (`rx_eff`, `ry_eff`)
- `dlnR`: log-resistance residual
- `dry_nodes`: optional P-node dry-material mask (kept for interface uniformity; active face finiteness is required on all faces)

# Returns
- `Bool`
"""
function _hf_fields_finite(
    g, hm::HydromechanicalLSEWorkspace, dlnR::Float64; dry_nodes=nothing
)::Bool
    base_ok =
        isfinite(dlnR) &&
        all(isfinite, g.ETA) &&
        all(isfinite, g.ETA5) &&
        all(isfinite, g.ETA0) &&
        all(isfinite, g.TEN) &&
        all(isfinite, g.vx) &&
        all(isfinite, g.vy) &&
        all(isfinite, g.pr) &&
        all(isfinite, g.pf) &&
        all(isfinite, g.qxD) &&
        all(isfinite, g.qyD) &&
        all(isfinite, g.S_vent_grid)
    base_ok || return false
    Ny1, Nx1 = size(g.RX)
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    @inbounds for j in jx_rng, i in ix_rng
        isfinite(hm.rx_eff[i, j]) || return false
    end
    @inbounds for j in jy_rng, i in iy_rng
        isfinite(hm.ry_eff[i, j]) || return false
    end
    return true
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
    dry_nodes = has_pore_water(state.markers) ? nothing : hm.dry_nodes
    _clamp_hf_resistances_cfg!(hm.rx_eff, hm.ry_eff, g, cfg, r_floor; dry_nodes=dry_nodes)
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
- `NamedTuple`: `(; plastic_converged, last_plastic_residual, n_plastic_passes, dt_aphimax_step_max, n_flips_last, n_flips_step_total, did_skip_lse)` where `did_skip_lse` is `true` (with `n_plastic_passes == 0`) when quiescent flow-solve skipping succeeds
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
        res.vent_open && break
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
    _hf_face_min_resistance(r_base, phi_face, r_floor, k0, pm0, phimin_val, k_frac_max) -> Float64

Compute the exact constitutive minimum Darcy resistance [Pa s / m^2] reachable on a face
under both the global resistance floor `r_floor` and the permeability ceiling `k_frac_max`.

# Arguments
- `r_base`: baseline matrix Darcy resistance [Pa s / m^2]
- `phi_face`: face porosity [-]
- `r_floor`: global minimum hydrofractured resistance [Pa s / m^2]
- `k0`: scalar reference matrix permeability [m^2]
- `pm0`: reference porosity for Kozeny-Carman permeability [-]
- `phimin_val`: minimum porosity clamp [-]
- `k_frac_max`: maximum hydrofractured permeability [m^2]

# Returns
- `Float64`: face-specific lower resistance bound [Pa s / m^2]

# Throws
- `DomainError`: if `k0 < 0`, `phimin_val` is outside `[0, 1)`, or `pm0` is outside `(0, 1)`
"""
@inline function _hf_face_min_resistance(
    r_base::Float64,
    phi_face::Float64,
    r_floor::Float64,
    k0::Float64,
    pm0::Float64,
    phimin_val::Float64,
    k_frac_max::Float64,
)::Float64
    kphi_val = _hf_effective_matrix_permeability(phi_face, k0, pm0, phimin_val)
    (isfinite(kphi_val) && isfinite(k_frac_max)) || return Inf
    if kphi_val > 0.0
        k_hi = max(kphi_val, k_frac_max)
        return max(r_base * (kphi_val / k_hi), r_floor)
    end
    return r_floor
end

"""
    _hf_face_peff_from_u(u, k1, k2, pf_off) -> Float64

Compute face Terzaghi effective pressure `0.5 * (pr1 + pr2 - pf1 - pf2)` [Pa] from the
scaled solution vector `u`, converting each pressure component by `Kcont` before subtraction
so branch classification matches `_fill_raw_hydrofracture_resistances!` bit-for-bit.

# Arguments
- `u`: hydromechanical solution vector
- `k1`, `k2`: 0-based node block offsets for the two cells adjoining the face
- `pf_off`: local offset of fluid pressure within each node block (`4` or `6`)

# Returns
- `Float64`: face effective pressure `Peff = Pr - Pf` [Pa]
"""
@inline function _hf_face_peff_from_u(
    u::Vector{Float64}, k1::Int, k2::Int, pf_off::Int
)::Float64
    pr1 = u[k1 + 3] * Kcont
    pr2 = u[k2 + 3] * Kcont
    pf1 = u[k1 + pf_off] * Kcont
    pf2 = u[k2 + pf_off] * Kcont
    return 0.5 * (pr1 + pr2 - pf1 - pf2)
end

"""
    _hydrofracture_dlnr_dPeff(r_base, Peff, sigma_t, phi_face; ...) -> Float64

Exact analytical derivative `d(ln r_raw) / d(Peff)` [1/Pa] of `evaluate_hydrofracture_resistance`
on open unsaturated Darcy faces. Clamps finite `phi_face` to `[phimin_val, 1 - 1e-6]` to match
`evaluate_hydrofracture_resistance`, returns `0.0` on intact (`x <= 0`), saturated (`k_frac_max`
or `r_floor`), non-positive `r_base`/`sigma_t`/`kappa_frac`/`gamma_frac`/`k_frac_max`, or
non-finite inputs, and returns `0.0` if a sublinear exponent yields a non-finite onset value.

# Arguments
- `r_base`: baseline matrix Darcy resistance [Pa s / m^2]
- `Peff`: Terzaghi effective pressure `Pr - Pf` [Pa] (negative in tension)
- `sigma_t`: tensile strength [Pa]
- `phi_face`: face porosity [-]
- `kphim0`: reference matrix permeability (`nothing`, scalar, or vector) [m^2]
- `phim0_val`: reference porosity for Kozeny-Carman permeability (`nothing` defaults to `0.01`) [-]
- `phimin_val`: minimum porosity clamp (default `1.0e-4`) [-]
- `kappa_frac`: hydrofracture permeability enhancement factor (default `1.0e3`) [-]
- `gamma_frac`: hydrofracture power-law exponent (default `1.0`) [-]
- `k_frac_max`: maximum hydrofractured permeability ceiling (default `1.0e-9`) [m^2]
- `ramp_width`: C1 onset ramp half-width in normalized overpressure (default `0.0`) [-]
- `rx_floor_prefactor`: minimum resistance floor prefactor `r_floor * k_frac_max` (default `1.0e-5`) [Pa s]

# Returns
- `Float64`: `d(ln r_raw) / d(Peff) >= 0` [1/Pa]

# Throws
- `DomainError`: if `ramp_width` is negative or non-finite, `kphim0` is empty or `< 0`, `phimin_val` is outside `[0, 1)`, or `phim0_val` is outside `(0, 1)`
"""
@inline function _hydrofracture_dlnr_dPeff(
    r_base::Float64,
    Peff::Float64,
    sigma_t::Float64,
    phi_face::Float64;
    kphim0=nothing,
    phim0_val=nothing,
    phimin_val::Float64=1.0e-4,
    kappa_frac::Float64=1.0e3,
    gamma_frac::Float64=1.0,
    k_frac_max::Float64=1.0e-9,
    ramp_width::Float64=0.0,
    rx_floor_prefactor::Float64=1.0e-5,
)::Float64
    (isfinite(ramp_width) && ramp_width >= 0.0) ||
        throw(DomainError(ramp_width, "ramp_width must be finite and >= 0"))
    k0 = _hf_kphim0_scalar(kphim0)
    pm0 = phim0_val === nothing ? 0.01 : Float64(phim0_val)
    _validate_hf_permeability_params(k0, pm0, phimin_val)
    (
        isfinite(r_base) &&
        r_base > 0.0 &&
        isfinite(Peff) &&
        isfinite(sigma_t) &&
        sigma_t > 0.0 &&
        isfinite(phi_face) &&
        isfinite(k0) &&
        isfinite(kappa_frac) &&
        kappa_frac > 0.0 &&
        isfinite(gamma_frac) &&
        gamma_frac > 0.0 &&
        isfinite(k_frac_max) &&
        k_frac_max > 0.0 &&
        isfinite(rx_floor_prefactor) &&
        rx_floor_prefactor >= 0.0
    ) || return 0.0
    x = (-Peff - sigma_t) / sigma_t
    x > 0.0 || return 0.0
    if iszero(ramp_width) || x >= ramp_width
        s = x - 0.5 * ramp_width
        ds_dx = 1.0
    else
        s = (x * x) / (2.0 * ramp_width)
        ds_dx = x / ramp_width
    end
    (isfinite(s) && s > 0.0) || return 0.0
    sg = if gamma_frac == 1.0
        s
    elseif gamma_frac == 2.0
        s * s
    else
        s^gamma_frac
    end
    ksg = kappa_frac * sg
    (isfinite(ksg) && ksg > 0.0) || return 0.0
    factor = 1.0 + ksg
    isfinite(factor) || return 0.0
    r_floor = rx_floor_prefactor / k_frac_max
    kphi_val = _hf_effective_matrix_permeability(phi_face, k0, pm0, phimin_val)
    isfinite(kphi_val) || return 0.0
    if kphi_val > 0.0
        k_hi = max(kphi_val, k_frac_max)
        k_hi > kphi_val || return 0.0
        k_enh = kphi_val * factor
        k_enh >= k_hi && return 0.0
        (r_base * (kphi_val / k_enh) <= r_floor) && return 0.0
    else
        (r_base / factor <= r_floor) && return 0.0
    end
    dsg_ds = if gamma_frac == 1.0
        1.0
    elseif gamma_frac == 2.0
        2.0 * s
    else
        gamma_frac * s^(gamma_frac - 1.0)
    end
    dl = (kappa_frac * dsg_ds * ds_dx) / (sigma_t * factor)
    return isfinite(dl) ? dl : 0.0
end

"""
    _hf_newton_row_scales(L, u, R; dof_stride=1) -> Vector{Float64}

Compute per-row equilibration scales `max(|R_i| + sum_j |L_ij| * ||u_dof(j)||_inf, eps(Float64))`
using domain-wide peak magnitudes per interleaved DOF component (`dof_stride`), matching
`_relative_lse_residual` so zero-crossings and homogeneous boundary rows stay well-scaled.
Entries whose accumulated scale is non-finite are set to `Inf` so `_hf_newton_norms` rejects
the state.

# Arguments
- `L`: sparse system matrix (`SparseMatrixCSC{Float64,Int64}`)
- `u`: current solution vector (`AbstractVector{Float64}`)
- `R`: right-hand-side vector (`AbstractVector{Float64}`)
- `dof_stride`: interleaved degrees of freedom per grid node (`1`, `4`, or `6`; default `1`)

# Returns
- `Vector{Float64}`: per-row positive scale factors (or `Inf` on non-finite row scales)

# Throws
- `DimensionMismatch`: if `size(L, 1) != length(R)` or `size(L, 2) != length(u)`
"""
function _hf_newton_row_scales(
    L::SparseMatrixCSC{Float64,Int64},
    u::AbstractVector{Float64},
    R::AbstractVector{Float64};
    dof_stride::Int=1,
)::Vector{Float64}
    n = length(R)
    (size(L, 1) == n && size(L, 2) == length(u)) || throw(
        DimensionMismatch(
            "L size $(size(L)) does not match u length $(length(u)) and R length $n"
        ),
    )
    eff_stride = (dof_stride >= 1 && mod(length(u), dof_stride) == 0) ? dof_stride : 1
    u_max = zeros(Float64, eff_stride)
    @inbounds for col in 1:length(u)
        au = abs(u[col])
        c = ((col - 1) % eff_stride) + 1
        (!isfinite(au) || au > u_max[c]) && (u_max[c] = au)
    end
    row_s = Vector{Float64}(undef, n)
    @inbounds for i in 1:n
        row_s[i] = abs(R[i])
    end
    @inbounds for col in 1:size(L, 2)
        sc = u_max[((col - 1) % eff_stride) + 1]
        for p in L.colptr[col]:(L.colptr[col + 1] - 1)
            row_s[L.rowval[p]] += abs(L.nzval[p]) * sc
        end
    end
    @inbounds for i in 1:n
        s = row_s[i]
        row_s[i] = isfinite(s) ? max(s, eps(Float64)) : Inf
    end
    return row_s
end

"""
    _hf_newton_norms(r, row_s) -> Tuple{Float64,Float64}

Compute equilibrated Euclidean and infinity norms `(||r ./ row_s||_2, ||r ./ row_s||_inf)`,
scaled by `rinf` to prevent squaring overflow and underflow for normal-range ratios.

# Arguments
- `r`: residual vector
- `row_s`: per-row strictly positive finite scale vector

# Returns
- `Tuple{Float64,Float64}`: `(rn_l2, rn_inf)`, or `(Inf, Inf)` if any residual entry is non-finite or any scale is non-finite or non-positive

# Throws
- `DimensionMismatch`: if `length(r) != length(row_s)`
"""
function _hf_newton_norms(
    r::AbstractVector{Float64}, row_s::AbstractVector{Float64}
)::Tuple{Float64,Float64}
    length(r) == length(row_s) || throw(
        DimensionMismatch(
            "r length $(length(r)) does not match row_s length $(length(row_s))"
        ),
    )
    rinf = 0.0
    @inbounds for i in eachindex(r, row_s)
        ri = r[i]
        si = row_s[i]
        (isfinite(ri) && isfinite(si) && si > 0.0) || return (Inf, Inf)
        v = abs(ri) / si
        isfinite(v) || return (Inf, Inf)
        v > rinf && (rinf = v)
    end
    iszero(rinf) && return (0.0, 0.0)
    s2 = 0.0
    @inbounds for i in eachindex(r, row_s)
        w = (abs(r[i]) / row_s[i]) / rinf
        s2 += w * w
    end
    return (rinf * sqrt(s2), rinf)
end

"""
    _hf_resistances_valid_cfg(rx_m, ry_m, g, cfg, r_floor; dry_nodes=nothing) -> Bool

Return `true` when every active non-dry internal Darcy face has a finite strictly positive
baseline resistance `RX`/`RY` and a candidate resistance within its inclusive constitutive
bounds `[r_min, max(R0, r_min)]`, where `r_min` enforces both `r_floor` and `k_frac_max`.

# Arguments
- `rx_m`, `ry_m`: candidate resistance matrices to validate [Pa s / m^2]
- `g`: grid arrays supplying `RX`, `RY`, `PHIX`, `PHIY`
- `cfg`: simulation configuration
- `r_floor`: global minimum hydrofractured resistance [Pa s / m^2]
- `dry_nodes`: optional P-node dry-material mask

# Returns
- `Bool`

# Throws
- `DimensionMismatch`: if `rx_m`, `ry_m`, `g.RY`, `g.PHIX`, `g.PHIY`, or `dry_nodes` do not match `size(g.RX)`
"""
function _hf_resistances_valid_cfg(
    rx_m::AbstractMatrix{Float64},
    ry_m::AbstractMatrix{Float64},
    g,
    cfg::SimulationConfig,
    r_floor::Float64;
    dry_nodes=nothing,
)::Bool
    sz = size(g.RX)
    (
        size(rx_m) == sz &&
        size(ry_m) == sz &&
        size(g.RY) == sz &&
        size(g.PHIX) == sz &&
        size(g.PHIY) == sz &&
        (dry_nodes === nothing || size(dry_nodes) == sz)
    ) || throw(
        DimensionMismatch(
            "resistance, porosity, and dry mask matrices must match size $sz"
        ),
    )
    po = cfg.poroelasticity
    k0 = _hf_kphim0_scalar(cfg.materials.kphim0)
    pm0 = Float64(cfg.thermodynamics.phim0)
    phimin_val = Float64(po.phimin)
    k_frac_max = Float64(po.k_frac_max)
    Ny1, Nx1 = sz
    ix, jx, iy, jy = active_darcy_face_ranges(Ny1, Nx1)
    @inbounds for j in jx, i in ix
        if _dry_face(dry_nodes, i, j, i, j + 1)
            isfinite(rx_m[i, j]) || return false
            continue
        end
        r0 = g.RX[i, j]
        (isfinite(r0) && r0 > 0.0) || return false
        rv = rx_m[i, j]
        r_min = _hf_face_min_resistance(
            r0, g.PHIX[i, j], r_floor, k0, pm0, phimin_val, k_frac_max
        )
        hi = max(r0, r_min)
        (isfinite(r_min) && isfinite(rv) && rv > 0.0 && rv >= r_min && rv <= hi) ||
            return false
    end
    @inbounds for j in jy, i in iy
        if _dry_face(dry_nodes, i, j, i + 1, j)
            isfinite(ry_m[i, j]) || return false
            continue
        end
        r0 = g.RY[i, j]
        (isfinite(r0) && r0 > 0.0) || return false
        rv = ry_m[i, j]
        r_min = _hf_face_min_resistance(
            r0, g.PHIY[i, j], r_floor, k0, pm0, phimin_val, k_frac_max
        )
        hi = max(r0, r_min)
        (isfinite(r_min) && isfinite(rv) && rv > 0.0 && rv >= r_min && rv <= hi) ||
            return false
    end
    return true
end

"""
    _hf_resistances_valid(rx_m, ry_m, ctx) -> Bool

Return `true` when every active non-dry internal Darcy face has a finite strictly positive
baseline resistance `RX`/`RY` and a candidate resistance within its inclusive constitutive
bounds `[r_min, max(R0, r_min)]`, where `r_min` enforces both `r_floor` and `k_frac_max`.

# Arguments
- `rx_m`, `ry_m`: candidate resistance matrices to validate [Pa s / m^2]
- `ctx`: monolithic Newton context named tuple

# Returns
- `Bool`
"""
function _hf_resistances_valid(
    rx_m::AbstractMatrix{Float64}, ry_m::AbstractMatrix{Float64}, ctx
)::Bool
    return _hf_resistances_valid_cfg(
        rx_m, ry_m, ctx.state.grids, ctx.cfg, ctx.r_floor; dry_nodes=ctx.dry_nodes
    )
end

"""
    _clamp_hf_resistances_cfg!(rx_m, ry_m, g, cfg, r_floor; dry_nodes=nothing) -> Nothing

Clamp finite positive active non-dry internal Darcy face resistances into their inclusive
constitutive bounds `[r_min, max(R0, r_min)]`, enforcing both `r_floor` and `k_frac_max`.
Non-finite or non-positive entries are left untouched so downstream validation rejects them.

# Arguments
- `rx_m`, `ry_m`: face resistance matrices updated in-place [Pa s / m^2]
- `g`: grid arrays supplying `RX`, `RY`, `PHIX`, `PHIY`
- `cfg`: simulation configuration
- `r_floor`: global minimum hydrofractured resistance [Pa s / m^2]
- `dry_nodes`: optional P-node dry-material mask

# Returns
- `nothing`

# Throws
- `DimensionMismatch`: if `rx_m`, `ry_m`, `g.RY`, `g.PHIX`, `g.PHIY`, or `dry_nodes` do not match `size(g.RX)`
"""
function _clamp_hf_resistances_cfg!(
    rx_m::AbstractMatrix{Float64},
    ry_m::AbstractMatrix{Float64},
    g,
    cfg::SimulationConfig,
    r_floor::Float64;
    dry_nodes=nothing,
)::Nothing
    sz = size(g.RX)
    (
        size(rx_m) == sz &&
        size(ry_m) == sz &&
        size(g.RY) == sz &&
        size(g.PHIX) == sz &&
        size(g.PHIY) == sz &&
        (dry_nodes === nothing || size(dry_nodes) == sz)
    ) || throw(
        DimensionMismatch(
            "resistance, porosity, and dry mask matrices must match size $sz"
        ),
    )
    po = cfg.poroelasticity
    k0 = _hf_kphim0_scalar(cfg.materials.kphim0)
    pm0 = Float64(cfg.thermodynamics.phim0)
    phimin_val = Float64(po.phimin)
    k_frac_max = Float64(po.k_frac_max)
    Ny1, Nx1 = sz
    ix, jx, iy, jy = active_darcy_face_ranges(Ny1, Nx1)
    @inbounds for j in jx, i in ix
        _dry_face(dry_nodes, i, j, i, j + 1) && continue
        r0 = g.RX[i, j]
        (isfinite(r0) && r0 > 0.0) || continue
        rv = rx_m[i, j]
        (isfinite(rv) && rv > 0.0) || continue
        r_min = _hf_face_min_resistance(
            r0, g.PHIX[i, j], r_floor, k0, pm0, phimin_val, k_frac_max
        )
        isfinite(r_min) && (rx_m[i, j] = clamp(rv, r_min, max(r0, r_min)))
    end
    @inbounds for j in jy, i in iy
        _dry_face(dry_nodes, i, j, i + 1, j) && continue
        r0 = g.RY[i, j]
        (isfinite(r0) && r0 > 0.0) || continue
        rv = ry_m[i, j]
        (isfinite(rv) && rv > 0.0) || continue
        r_min = _hf_face_min_resistance(
            r0, g.PHIY[i, j], r_floor, k0, pm0, phimin_val, k_frac_max
        )
        isfinite(r_min) && (ry_m[i, j] = clamp(rv, r_min, max(r0, r_min)))
    end
    return nothing
end

"""
    _clamp_hf_face_resistances!(rx_m, ry_m, ctx) -> Nothing

Clamp finite positive active non-dry internal Darcy face resistances into their inclusive
constitutive bounds `[r_min, max(R0, r_min)]`, enforcing both `r_floor` and `k_frac_max`.

# Arguments
- `rx_m`, `ry_m`: face resistance matrices updated in-place [Pa s / m^2]
- `ctx`: monolithic Newton context named tuple

# Returns
- `nothing`
"""
function _clamp_hf_face_resistances!(
    rx_m::AbstractMatrix{Float64}, ry_m::AbstractMatrix{Float64}, ctx
)::Nothing
    return _clamp_hf_resistances_cfg!(
        rx_m, ry_m, ctx.state.grids, ctx.cfg, ctx.r_floor; dry_nodes=ctx.dry_nodes
    )
end

"""
    _hf_newton_dlnR(rx_raw, ry_raw, rx_cur, ry_cur, ctx) -> Float64

Compute `max |log(r_raw) - log(r_cur)|` over active non-dry internal Darcy faces, returning
`Inf` if any active non-dry face has non-finite or non-positive baseline, candidate, or
raw resistance.

# Arguments
- `rx_raw`, `ry_raw`: raw constitutive face resistances [Pa s / m^2]
- `rx_cur`, `ry_cur`: effective candidate face resistances [Pa s / m^2]
- `ctx`: monolithic Newton context named tuple

# Returns
- `Float64`: maximum active non-dry log-resistance mismatch (or `Inf` on invalid values)

# Throws
- `DimensionMismatch`: if resistance or dry mask matrices do not match `size(ctx.state.grids.RX)`
"""
function _hf_newton_dlnR(
    rx_raw::AbstractMatrix{Float64},
    ry_raw::AbstractMatrix{Float64},
    rx_cur::AbstractMatrix{Float64},
    ry_cur::AbstractMatrix{Float64},
    ctx,
)::Float64
    g = ctx.state.grids
    dry_nodes = ctx.dry_nodes
    sz = size(g.RX)
    (
        size(rx_raw) == sz &&
        size(ry_raw) == sz &&
        size(rx_cur) == sz &&
        size(ry_cur) == sz &&
        size(g.RY) == sz &&
        (dry_nodes === nothing || size(dry_nodes) == sz)
    ) || throw(DimensionMismatch("resistance and dry mask matrices must match size $sz"))
    dmax = 0.0
    @inbounds for j in ctx.jx, i in ctx.ix
        _dry_face(dry_nodes, i, j, i, j + 1) && continue
        r0 = g.RX[i, j]
        rc = rx_cur[i, j]
        rr = rx_raw[i, j]
        (
            isfinite(r0) && r0 > 0.0 && isfinite(rc) && rc > 0.0 && isfinite(rr) && rr > 0.0
        ) || return Inf
        d = abs(_stable_log_ratio(rr, rc))
        d > dmax && (dmax = d)
    end
    @inbounds for j in ctx.jy, i in ctx.iy
        _dry_face(dry_nodes, i, j, i + 1, j) && continue
        r0 = g.RY[i, j]
        rc = ry_cur[i, j]
        rr = ry_raw[i, j]
        (
            isfinite(r0) && r0 > 0.0 && isfinite(rc) && rc > 0.0 && isfinite(rr) && rr > 0.0
        ) || return Inf
        d = abs(_stable_log_ratio(rr, rc))
        d > dmax && (dmax = d)
    end
    return dmax
end

"""
    _assemble_hm_for_hf_newton!(state, coords, cfg, ws, cur_betasolid, cur_betafluid, dry_nodes) -> SparseMatrixCSC{Float64,Int64}

Assemble the hydromechanical linear system using precomputed `(hm.rx_eff, hm.ry_eff)` and the
vents (`hm.vents`) of the last pressure solve.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, config, and workspaces
- `cur_betasolid`, `cur_betafluid`: active solid and fluid compressibilities [1/Pa]
- `dry_nodes`: optional P-node dry-material mask

# Returns
- `SparseMatrixCSC{Float64,Int64}`: assembled system matrix `L`

# Throws
- `ArgumentError` for steam loss on a boundary, a dry node or a node without rock.
- `DomainError` for an invalid steam rate or trial duration.
- `DimensionMismatch` if the trial rate or rock masks do not fit the grid.
"""
function _assemble_hm_for_hf_newton!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    cur_betasolid::Float64,
    cur_betafluid::Float64,
    dry_nodes,
)::SparseMatrixCSC{Float64,Int64}
    g = state.grids
    hm = ws.hydromech
    po = cfg.poroelasticity
    _check_steam_support!(ws, state.markers, coords)
    vents = _active_vents(state, cfg, hm)
    if hm.dof_per_node == 4
        return assemble_hydromechanical_4var_lse!(
            g.ETA,
            g.ETAP,
            g.GGG,
            g.GGGP,
            g.SXY0,
            g.SXX0,
            g.RHOX,
            g.RHOY,
            g.RHOFX,
            g.RHOFY,
            g.RX,
            g.RY,
            g.ETAPHI,
            g.BETAPHI,
            g.PHI,
            g.gx,
            g.gy,
            g.pr0,
            g.pf0,
            g.DMP,
            state.dt,
            ws.R;
            coords=coords,
            betasolid=cur_betasolid,
            betafluid=cur_betafluid,
            phimin=po.phimin,
            phimax=po.phimax,
            hydrofracture=po.hydrofracture,
            pr=hm.pr_presolve,
            pf=hm.pf_presolve,
            TEN=g.TEN,
            KX=g.KX,
            KY=g.KY,
            PHIX=g.PHIX,
            PHIY=g.PHIY,
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            theta_frac=po.theta_frac,
            rx_floor_prefactor=po.rx_floor_prefactor,
            rx_eff_prev=hm.rx_eff_prev,
            ry_eff_prev=hm.ry_eff_prev,
            rx_eff_out=hm.rx_eff,
            ry_eff_out=hm.ry_eff,
            use_precomputed_r_eff=true,
            L=hm.L,
            vents=vents,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            spherical_flow=cfg.geometry.spherical_flow,
            S330=cfg.geometry.spherical_flow ? g.S330 : nothing,
            steam_loss=hm.steam_loss,
            DQPF=g.DQPF,
            fluid_overpressure_coupling=cfg.reaction.fluid_overpressure_coupling,
            psurface=cfg.geometry.psurface,
            workspace=hm,
            dry_nodes=dry_nodes,
        )
    else
        return assemble_hydromechanical_lse!(
            g.ETA,
            g.ETAP,
            g.GGG,
            g.GGGP,
            g.SXY0,
            g.SXX0,
            g.RHOX,
            g.RHOY,
            g.RHOFX,
            g.RHOFY,
            g.RX,
            g.RY,
            g.ETAPHI,
            g.BETAPHI,
            g.PHI,
            g.gx,
            g.gy,
            g.pr0,
            g.pf0,
            g.DMP,
            state.dt,
            ws.R;
            coords=coords,
            betasolid=cur_betasolid,
            betafluid=cur_betafluid,
            phimin=po.phimin,
            phimax=po.phimax,
            hydrofracture=po.hydrofracture,
            pr=hm.pr_presolve,
            pf=hm.pf_presolve,
            TEN=g.TEN,
            KX=g.KX,
            KY=g.KY,
            PHIX=g.PHIX,
            PHIY=g.PHIY,
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            theta_frac=po.theta_frac,
            rx_floor_prefactor=po.rx_floor_prefactor,
            rx_eff_prev=hm.rx_eff_prev,
            ry_eff_prev=hm.ry_eff_prev,
            rx_eff_out=hm.rx_eff,
            ry_eff_out=hm.ry_eff,
            use_precomputed_r_eff=true,
            L=hm.L,
            vents=vents,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            spherical_flow=cfg.geometry.spherical_flow,
            S330=cfg.geometry.spherical_flow ? g.S330 : nothing,
            steam_loss=hm.steam_loss,
            DQPF=g.DQPF,
            fluid_overpressure_coupling=cfg.reaction.fluid_overpressure_coupling,
            psurface=cfg.geometry.psurface,
            workspace=hm,
            dry_nodes=dry_nodes,
        )
    end
end

"""
    _assemble_hf_jacobian_4var!(rhs_out, dz_raw_x, dz_raw_y, dl_x, dl_y, u, state, coords, cfg, ws; dry_nodes=nothing, include_dz_rhs=false) -> SparseMatrixCSC{Float64,Int64}

Assemble the exact sparse hydrofracture Jacobian `J_hf = -F_z * G_u` and optional Schur RHS
correction `-F_z * dz_raw` for the condensed 4-variable formulation (`darcy_elimination=true`).

# Arguments
- `rhs_out`: RHS vector initialized to `-r_F`, incremented in-place when `include_dz_rhs=true`
- `dz_raw_x`, `dz_raw_y`: face log-resistance mismatch buffers `ln(r_raw / r_cur)`, overwritten
- `dl_x`, `dl_y`: face log-resistance derivative buffers `d(ln r_raw)/d(Peff)`, overwritten
- `u`: current 4-variable solution vector
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `dry_nodes`: optional P-node dry-material mask
- `include_dz_rhs`: when `true`, add `-F_z * dz_raw` into `rhs_out` independently of `dl`

# Returns
- `SparseMatrixCSC{Float64,Int64}`: sparse Jacobian contribution `J_hf`
"""
function _assemble_hf_jacobian_4var!(
    rhs_out::Vector{Float64},
    dz_raw_x::Matrix{Float64},
    dz_raw_y::Matrix{Float64},
    dl_x::Matrix{Float64},
    dl_y::Matrix{Float64},
    u::Vector{Float64},
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    dry_nodes=nothing,
    include_dz_rhs::Bool=false,
)::SparseMatrixCSC{Float64,Int64}
    g = state.grids
    hm = ws.hydromech
    po = cfg.poroelasticity
    vents = _active_vents(state, cfg, hm)
    Nx1, Ny1 = coords.Nx1, coords.Ny1
    Nx_val, Ny_val = coords.Nx, coords.Ny
    inv_dx, inv_dy = 1.0 / coords.dx, 1.0 / coords.dy
    spherical_flow = cfg.geometry.spherical_flow
    xc_val = Float64(state.accumulators.xcenter)
    yc_val = Float64(state.accumulators.ycenter)
    n_u = length(u)
    I_idx = Int[]
    J_idx = Int[]
    V_val = Float64[]
    sizehint!(I_idx, 1024)
    sizehint!(J_idx, 1024)
    sizehint!(V_val, 1024)
    @inline is_int_pf(i::Int, j::Int) =
        (2 < i < Ny_val) && (2 < j < Nx_val) && !_dry_node(dry_nodes, i, j)
    @inline function push_face!(row::Int, coeff::Float64, k1::Int, k2::Int)
        c = 0.5 * Kcont * coeff
        push!(I_idx, row)
        push!(J_idx, k1 + 3)
        push!(V_val, c)
        push!(I_idx, row)
        push!(J_idx, k2 + 3)
        push!(V_val, c)
        push!(I_idx, row)
        push!(J_idx, k1 + 4)
        push!(V_val, -c)
        push!(I_idx, row)
        push!(J_idx, k2 + 4)
        push!(V_val, -c)
        return nothing
    end
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    @inbounds for j in jx_rng, i in ix_rng
        _dry_face(dry_nodes, i, j, i, j + 1) && continue
        k_L = ((j - 1) * Ny1 + (i - 1)) * 4
        k_R = (j * Ny1 + (i - 1)) * 4
        Peff = _hf_face_peff_from_u(u, k_L, k_R, 4)
        st = 0.5 * (g.TEN[i, j] + g.TEN[i - 1, j])
        r_raw = evaluate_hydrofracture_resistance(
            g.RX[i, j],
            Peff,
            st,
            g.PHIX[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        dl = _hydrofracture_dlnr_dPeff(
            g.RX[i, j],
            Peff,
            st,
            g.PHIX[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        r_cur = hm.rx_eff[i, j]
        dz = if (isfinite(r_raw) && r_raw > 0.0 && isfinite(r_cur) && r_cur > 0.0)
            _stable_log_ratio(r_raw, r_cur)
        else
            0.0
        end
        dz_raw_x[i, j] = dz
        dl_x[i, j] = dl
        need_rhs = include_dz_rhs && !iszero(dz)
        (iszero(dl) && !need_rhs) && continue
        qx =
            (g.RHOFX[i, j] * g.gx[i, j] - Kcont * inv_dx * (u[k_R + 4] - u[k_L + 4])) /
            r_cur
        if is_int_pf(i, j)
            _, mE, _, _ = _fluid_row_weights(
                vents, i, j, coords, spherical_flow, xc_val, yc_val
            )
            need_rhs && (rhs_out[k_L + 4] += mE * inv_dx * qx * dz)
            !iszero(dl) && push_face!(k_L + 4, -mE * inv_dx * qx * dl, k_L, k_R)
        end
        if is_int_pf(i, j + 1)
            mW, _, _, _ = _fluid_row_weights(
                vents, i, j + 1, coords, spherical_flow, xc_val, yc_val
            )
            need_rhs && (rhs_out[k_R + 4] -= mW * inv_dx * qx * dz)
            !iszero(dl) && push_face!(k_R + 4, +mW * inv_dx * qx * dl, k_L, k_R)
        end
    end
    @inbounds for j in jy_rng, i in iy_rng
        _dry_face(dry_nodes, i, j, i + 1, j) && continue
        k_T = ((j - 1) * Ny1 + (i - 1)) * 4
        k_B = ((j - 1) * Ny1 + i) * 4
        Peff = _hf_face_peff_from_u(u, k_T, k_B, 4)
        st = 0.5 * (g.TEN[i, j] + g.TEN[i, j - 1])
        r_raw = evaluate_hydrofracture_resistance(
            g.RY[i, j],
            Peff,
            st,
            g.PHIY[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        dl = _hydrofracture_dlnr_dPeff(
            g.RY[i, j],
            Peff,
            st,
            g.PHIY[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        r_cur = hm.ry_eff[i, j]
        dz = if (isfinite(r_raw) && r_raw > 0.0 && isfinite(r_cur) && r_cur > 0.0)
            _stable_log_ratio(r_raw, r_cur)
        else
            0.0
        end
        dz_raw_y[i, j] = dz
        dl_y[i, j] = dl
        need_rhs = include_dz_rhs && !iszero(dz)
        (iszero(dl) && !need_rhs) && continue
        qy =
            (g.RHOFY[i, j] * g.gy[i, j] - Kcont * inv_dy * (u[k_B + 4] - u[k_T + 4])) /
            r_cur
        if is_int_pf(i, j)
            _, _, _, mS = _fluid_row_weights(
                vents, i, j, coords, spherical_flow, xc_val, yc_val
            )
            need_rhs && (rhs_out[k_T + 4] += mS * inv_dy * qy * dz)
            !iszero(dl) && push_face!(k_T + 4, -mS * inv_dy * qy * dl, k_T, k_B)
        end
        if is_int_pf(i + 1, j)
            _, _, mN, _ = _fluid_row_weights(
                vents, i + 1, j, coords, spherical_flow, xc_val, yc_val
            )
            need_rhs && (rhs_out[k_B + 4] -= mN * inv_dy * qy * dz)
            !iszero(dl) && push_face!(k_B + 4, +mN * inv_dy * qy * dl, k_T, k_B)
        end
    end
    return sparse(I_idx, J_idx, V_val, n_u, n_u)
end

"""
    _assemble_hf_jacobian_6var!(rhs_out, dz_raw_x, dz_raw_y, dl_x, dl_y, u, state, coords, cfg, ws; dry_nodes=nothing, include_dz_rhs=false) -> SparseMatrixCSC{Float64,Int64}

Assemble the exact sparse hydrofracture Jacobian `J_hf = -F_z * G_u` and optional Schur RHS
correction `-F_z * dz_raw` for the full 6-variable formulation (`darcy_elimination=false`).

# Arguments
- `rhs_out`: RHS vector initialized to `-r_F`, incremented in-place when `include_dz_rhs=true`
- `dz_raw_x`, `dz_raw_y`: face log-resistance mismatch buffers `ln(r_raw / r_cur)`, overwritten
- `dl_x`, `dl_y`: face log-resistance derivative buffers `d(ln r_raw)/d(Peff)`, overwritten
- `u`: current 6-variable solution vector
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `dry_nodes`: optional P-node dry-material mask
- `include_dz_rhs`: when `true`, add `-F_z * dz_raw` into `rhs_out` independently of `dl`

# Returns
- `SparseMatrixCSC{Float64,Int64}`: sparse Jacobian contribution `J_hf`
"""
function _assemble_hf_jacobian_6var!(
    rhs_out::Vector{Float64},
    dz_raw_x::Matrix{Float64},
    dz_raw_y::Matrix{Float64},
    dl_x::Matrix{Float64},
    dl_y::Matrix{Float64},
    u::Vector{Float64},
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    dry_nodes=nothing,
    include_dz_rhs::Bool=false,
)::SparseMatrixCSC{Float64,Int64}
    g = state.grids
    hm = ws.hydromech
    po = cfg.poroelasticity
    Nx1, Ny1 = coords.Nx1, coords.Ny1
    n_u = length(u)
    I_idx = Int[]
    J_idx = Int[]
    V_val = Float64[]
    sizehint!(I_idx, 1024)
    sizehint!(J_idx, 1024)
    sizehint!(V_val, 1024)
    @inline function push_face6!(row::Int, coeff::Float64, k1::Int, k2::Int)
        c = 0.5 * Kcont * coeff
        push!(I_idx, row)
        push!(J_idx, k1 + 3)
        push!(V_val, c)
        push!(I_idx, row)
        push!(J_idx, k2 + 3)
        push!(V_val, c)
        push!(I_idx, row)
        push!(J_idx, k1 + 6)
        push!(V_val, -c)
        push!(I_idx, row)
        push!(J_idx, k2 + 6)
        push!(V_val, -c)
        return nothing
    end
    ix_rng, jx_rng, iy_rng, jy_rng = active_darcy_face_ranges(Ny1, Nx1)
    @inbounds for j in jx_rng, i in ix_rng
        _dry_face(dry_nodes, i, j, i, j + 1) && continue
        k_L = ((j - 1) * Ny1 + (i - 1)) * 6
        k_R = (j * Ny1 + (i - 1)) * 6
        Peff = _hf_face_peff_from_u(u, k_L, k_R, 6)
        st = 0.5 * (g.TEN[i, j] + g.TEN[i - 1, j])
        r_raw = evaluate_hydrofracture_resistance(
            g.RX[i, j],
            Peff,
            st,
            g.PHIX[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        dl = _hydrofracture_dlnr_dPeff(
            g.RX[i, j],
            Peff,
            st,
            g.PHIX[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        r_cur = hm.rx_eff[i, j]
        dz = if (isfinite(r_raw) && r_raw > 0.0 && isfinite(r_cur) && r_cur > 0.0)
            _stable_log_ratio(r_raw, r_cur)
        else
            0.0
        end
        dz_raw_x[i, j] = dz
        dl_x[i, j] = dl
        need_rhs = include_dz_rhs && !iszero(dz)
        (iszero(dl) && !need_rhs) && continue
        kqx = k_L + 4
        rqx = r_cur * u[kqx]
        need_rhs && (rhs_out[kqx] -= rqx * dz)
        !iszero(dl) && push_face6!(kqx, rqx * dl, k_L, k_R)
    end
    @inbounds for j in jy_rng, i in iy_rng
        _dry_face(dry_nodes, i, j, i + 1, j) && continue
        k_T = ((j - 1) * Ny1 + (i - 1)) * 6
        k_B = ((j - 1) * Ny1 + i) * 6
        Peff = _hf_face_peff_from_u(u, k_T, k_B, 6)
        st = 0.5 * (g.TEN[i, j] + g.TEN[i, j - 1])
        r_raw = evaluate_hydrofracture_resistance(
            g.RY[i, j],
            Peff,
            st,
            g.PHIY[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        dl = _hydrofracture_dlnr_dPeff(
            g.RY[i, j],
            Peff,
            st,
            g.PHIY[i, j];
            kphim0=cfg.materials.kphim0,
            phim0_val=cfg.thermodynamics.phim0,
            phimin_val=po.phimin,
            kappa_frac=po.kappa_frac,
            gamma_frac=po.gamma_frac,
            k_frac_max=po.k_frac_max,
            ramp_width=po.ramp_width,
            rx_floor_prefactor=po.rx_floor_prefactor,
        )
        r_cur = hm.ry_eff[i, j]
        dz = if (isfinite(r_raw) && r_raw > 0.0 && isfinite(r_cur) && r_cur > 0.0)
            _stable_log_ratio(r_raw, r_cur)
        else
            0.0
        end
        dz_raw_y[i, j] = dz
        dl_y[i, j] = dl
        need_rhs = include_dz_rhs && !iszero(dz)
        (iszero(dl) && !need_rhs) && continue
        kqy = k_T + 5
        rqy = r_cur * u[kqy]
        need_rhs && (rhs_out[kqy] -= rqy * dz)
        !iszero(dl) && push_face6!(kqy, rqy * dl, k_T, k_B)
    end
    return sparse(I_idx, J_idx, V_val, n_u, n_u)
end

"""
    _assemble_hf_jacobian_and_rhs!(rhs_out, dz_raw_x, dz_raw_y, dl_x, dl_y, u, r_F, state, coords, cfg, ws; dry_nodes=nothing, include_dz_rhs=false) -> SparseMatrixCSC{Float64,Int64}

Initialize `rhs_out .= -r_F`, zero face buffers, and dispatch exact sparse hydrofracture
Jacobian and optional coupled Schur RHS assembly for 4-variable or 6-variable systems.

# Arguments
- `rhs_out`: RHS output vector (length `length(u)`)
- `dz_raw_x`, `dz_raw_y`, `dl_x`, `dl_y`: preallocated face buffers
- `u`: current solution vector
- `r_F`: current PDE residual `L(e^z) * u - R(e^z)`
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `dry_nodes`: optional P-node dry-material mask
- `include_dz_rhs`: when `true`, add `-F_z * dz_raw` to `rhs_out`

# Returns
- `SparseMatrixCSC{Float64,Int64}`: sparse Jacobian contribution `J_hf`
"""
function _assemble_hf_jacobian_and_rhs!(
    rhs_out::Vector{Float64},
    dz_raw_x::Matrix{Float64},
    dz_raw_y::Matrix{Float64},
    dl_x::Matrix{Float64},
    dl_y::Matrix{Float64},
    u::Vector{Float64},
    r_F::Vector{Float64},
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    dry_nodes=nothing,
    include_dz_rhs::Bool=false,
)::SparseMatrixCSC{Float64,Int64}
    @. rhs_out = -r_F
    fill!(dz_raw_x, 0.0)
    fill!(dz_raw_y, 0.0)
    fill!(dl_x, 0.0)
    fill!(dl_y, 0.0)
    if ws.hydromech.dof_per_node == 4
        return _assemble_hf_jacobian_4var!(
            rhs_out,
            dz_raw_x,
            dz_raw_y,
            dl_x,
            dl_y,
            u,
            state,
            coords,
            cfg,
            ws;
            dry_nodes=dry_nodes,
            include_dz_rhs=include_dz_rhs,
        )
    else
        return _assemble_hf_jacobian_6var!(
            rhs_out,
            dz_raw_x,
            dz_raw_y,
            dl_x,
            dl_y,
            u,
            state,
            coords,
            cfg,
            ws;
            dry_nodes=dry_nodes,
            include_dz_rhs=include_dz_rhs,
        )
    end
end

"""
    _hf_newton_unpack_u!(u, state, coords, ws) -> Nothing

Unpack solution vector `u` into grid `(vx, vy, pr, pf)` (and `(qxD, qyD)` in 6-variable mode)
without modifying `hm.pr_presolve` or `hm.pf_presolve`.

# Arguments
- `u`: hydromechanical solution vector
- `state`, `coords`, `ws`: simulation state, coordinates, and workspaces

# Returns
- `nothing`
"""
function _hf_newton_unpack_u!(
    u::Vector{Float64},
    state::SimulationState,
    coords::GridCoordinates,
    ws::SimulationWorkspaces,
)::Nothing
    g = state.grids
    if ws.hydromech.dof_per_node == 4
        process_hydromechanical_4var_solution!(u, g.vx, g.vy, g.pr, g.pf; coords=coords)
    else
        process_hydromechanical_solution!(
            u, g.vx, g.vy, g.pr, g.qxD, g.qyD, g.pf; coords=coords
        )
    end
    return nothing
end

"""
    _hf_newton_eval_reduced!(r_out, u, ctx) -> Union{Nothing,SparseMatrixCSC{Float64,Int64}}

Evaluate reduced residual `H(u) = L(r_raw(u)) * u - R(r_raw(u))`, returning `nothing` if `u`
or the evaluated raw resistances are non-finite or invalid.

# Arguments
- `r_out`: output residual vector
- `u`: trial solution vector
- `ctx`: immutable context named tuple

# Returns
- `SparseMatrixCSC{Float64,Int64}` or `nothing` on invalid trial state
"""
function _hf_newton_eval_reduced!(r_out::Vector{Float64}, u::Vector{Float64}, ctx)
    all(isfinite, u) || return nothing
    g = ctx.state.grids
    hm = ctx.ws.hydromech
    _hf_newton_unpack_u!(u, ctx.state, ctx.coords, ctx.ws)
    _evaluate_raw_hf_resistances!(ctx.ws, g, ctx.cfg)
    _hf_resistances_valid(hm.rx_raw, hm.ry_raw, ctx) || return nothing
    copyto!(hm.rx_eff, hm.rx_raw)
    copyto!(hm.ry_eff, hm.ry_raw)
    L = _assemble_hm_for_hf_newton!(
        ctx.state, ctx.coords, ctx.cfg, ctx.ws, ctx.cb_s, ctx.cb_f, ctx.dry_nodes
    )
    mul!(r_out, L, u)
    r_out .-= ctx.ws.R
    return all(isfinite, r_out) ? L : nothing
end

"""
    _hf_newton_verify_candidate!(ctx, rx_cand, ry_cand, vcache_ref) -> Tuple{Bool,Float64}

Verify candidate `(rx_cand, ry_cand)` against unmodified Erebus assembly: solve `L * S = R`
using the isolated verification cache `vcache_ref`, check finiteness, row-scaled linear
residual `< 1e-8`, valid positive constitutively bounded resistances on all active non-dry
faces, and active non-dry `_hf_newton_dlnR < hf_tol`.

# Arguments
- `ctx`: immutable context named tuple
- `rx_cand`, `ry_cand`: candidate face resistances [Pa s / m^2]
- `vcache_ref`: `Ref{Any}` owning the isolated verification factorization cache

# Returns
- `Tuple{Bool,Float64}`: `(accepted, dlnR)` (with `ws.S` holding the verified solution when accepted)
"""
function _hf_newton_verify_candidate!(
    ctx, rx_cand::Matrix{Float64}, ry_cand::Matrix{Float64}, vcache_ref::Base.RefValue{Any}
)::Tuple{Bool,Float64}
    g = ctx.state.grids
    hm = ctx.ws.hydromech
    _hf_resistances_valid(rx_cand, ry_cand, ctx) || return (false, Inf)
    copyto!(hm.rx_eff, rx_cand)
    copyto!(hm.ry_eff, ry_cand)
    L_chk = _assemble_hm_for_hf_newton!(
        ctx.state, ctx.coords, ctx.cfg, ctx.ws, ctx.cb_s, ctx.cb_f, ctx.dry_nodes
    )
    vcache_ref[] = _solve_direct_lse!(
        ctx.ws.S, L_chk, ctx.ws.R, vcache_ref[], ctx.cfg.solver, :hydromech, ctx.ws.umfpack
    )
    ctx.temp_caches !== nothing && push!(ctx.temp_caches, vcache_ref[])
    all(isfinite, ctx.ws.S) || return (false, Inf)
    lse_res = _relative_lse_residual(L_chk, ctx.ws.S, ctx.ws.R; dof_stride=hm.dof_per_node)
    (isfinite(lse_res) && lse_res < 1.0e-8) || return (false, Inf)
    _unpack_hydromechanical_solution!(
        ctx.state, ctx.coords, ctx.cfg, ctx.ws; dry_nodes=ctx.dry_nodes
    )
    _evaluate_raw_hf_resistances!(ctx.ws, g, ctx.cfg)
    _hf_resistances_valid(hm.rx_raw, hm.ry_raw, ctx) || return (false, Inf)
    dlnR = _hf_newton_dlnR(hm.rx_raw, hm.ry_raw, rx_cand, ry_cand, ctx)
    presolve_ok = all(isfinite, hm.pr_presolve) && all(isfinite, hm.pf_presolve)
    ok =
        isfinite(dlnR) &&
        dlnR < ctx.hf_tol &&
        presolve_ok &&
        _hf_fields_finite(g, hm, dlnR; dry_nodes=ctx.dry_nodes)
    return (ok, isfinite(dlnR) ? dlnR : Inf)
end

"""
    _hf_newton_direct!(u_v, ctx, bufs, ncache_ref; max_it=8, tol_inf=1e-8) -> Bool

Run direct exact monolithic sparse Newton on `H(u) = L(r_raw(u)) * u - R(r_raw(u)) = 0`
with fixed component-peak residual-norm scaling and Armijo backtracking on the row-scaled
Euclidean norm (also accepting a trial whose row-scaled infinity norm drops below `tol_inf`).

# Arguments
- `u_v`: solution vector updated in-place
- `ctx`: immutable context named tuple
- `bufs`: preallocated scratch buffers named tuple
- `ncache_ref`: `Ref{Any}` owning the isolated Jacobian factorization cache
- `max_it`: maximum Newton iterations
- `tol_inf`: row-scaled infinity-norm target

# Returns
- `Bool`: `true` if row-scaled infinity norm dropped below `tol_inf`
"""
function _hf_newton_direct!(
    u_v::Vector{Float64},
    ctx,
    bufs,
    ncache_ref::Base.RefValue{Any};
    max_it::Int=8,
    tol_inf::Float64=1.0e-8,
)::Bool
    max_it <= 0 && return false
    L = _hf_newton_eval_reduced!(bufs.r, u_v, ctx)
    L === nothing && return false
    row_s = _hf_newton_row_scales(
        L, u_v, ctx.ws.R; dof_stride=ctx.ws.hydromech.dof_per_node
    )
    rn, rinf = _hf_newton_norms(bufs.r, row_s)
    isfinite(rn) || return false
    for _ in 1:max_it
        rinf < tol_inf && return true
        J_hf = _assemble_hf_jacobian_and_rhs!(
            bufs.rhs,
            bufs.dz_raw_x,
            bufs.dz_raw_y,
            bufs.dl_x,
            bufs.dl_y,
            u_v,
            bufs.r,
            ctx.state,
            ctx.coords,
            ctx.cfg,
            ctx.ws;
            dry_nodes=ctx.dry_nodes,
            include_dz_rhs=false,
        )
        J = L + J_hf
        all(isfinite, J.nzval) || return false
        ncache_ref[] = _solve_direct_lse!(
            bufs.du, J, bufs.rhs, ncache_ref[], ctx.cfg.solver, :hydromech, ctx.ws.umfpack
        )
        ctx.temp_caches !== nothing && push!(ctx.temp_caches, ncache_ref[])
        all(isfinite, bufs.du) || return false
        acc = false
        alpha = 1.0
        for _ in 1:8
            @. bufs.u_t = u_v + alpha * bufs.du
            Lt = _hf_newton_eval_reduced!(bufs.r_t, bufs.u_t, ctx)
            if Lt !== nothing
                rnt, rinft = _hf_newton_norms(bufs.r_t, row_s)
                if isfinite(rnt) && (rnt < rn * (1.0 - 1.0e-4 * alpha) || rinft < tol_inf)
                    copyto!(u_v, bufs.u_t)
                    copyto!(bufs.r, bufs.r_t)
                    L = Lt
                    rn = rnt
                    rinf = rinft
                    acc = true
                    break
                end
            end
            alpha *= 0.5
        end
        !acc && return rinf < tol_inf
    end
    return rinf < tol_inf
end

"""
    _hf_newton_schur!(u_v, rx_in, ry_in, ctx, bufs, ncache_ref; max_it=14) -> Tuple{Matrix{Float64},Matrix{Float64}}

Run coupled `(u, ln r)` Schur-Newton with trust-capped log-resistance steps, constitutive
permeability-ceiling clamping, and Armijo backtracking on the combined `(F, G)` merit.

# Arguments
- `u_v`: solution vector updated in-place
- `rx_in`, `ry_in`: starting smooth face resistances [Pa s / m^2]
- `ctx`: immutable context named tuple
- `bufs`: preallocated scratch buffers named tuple
- `ncache_ref`: `Ref{Any}` owning the isolated Jacobian factorization cache
- `max_it`: maximum Schur-Newton iterations

# Returns
- `Tuple{Matrix{Float64},Matrix{Float64}}`: final `(rx_eff, ry_eff)` candidate
"""
function _hf_newton_schur!(
    u_v::Vector{Float64},
    rx_in::Matrix{Float64},
    ry_in::Matrix{Float64},
    ctx,
    bufs,
    ncache_ref::Base.RefValue{Any};
    max_it::Int=14,
)::Tuple{Matrix{Float64},Matrix{Float64}}
    g = ctx.state.grids
    hm = ctx.ws.hydromech
    po = ctx.cfg.poroelasticity
    k0 = _hf_kphim0_scalar(ctx.cfg.materials.kphim0)
    pm0 = Float64(ctx.cfg.thermodynamics.phim0)
    phimin_val = Float64(po.phimin)
    k_frac_max = Float64(po.k_frac_max)
    dry_nodes = ctx.dry_nodes
    max_it <= 0 && return (copy(rx_in), copy(ry_in))
    copyto!(hm.rx_eff, rx_in)
    copyto!(hm.ry_eff, ry_in)
    L2 = _assemble_hm_for_hf_newton!(
        ctx.state, ctx.coords, ctx.cfg, ctx.ws, ctx.cb_s, ctx.cb_f, dry_nodes
    )
    mul!(bufs.r, L2, u_v)
    bufs.r .-= ctx.ws.R
    row_s = _hf_newton_row_scales(L2, u_v, ctx.ws.R; dof_stride=hm.dof_per_node)
    dof = hm.dof_per_node
    pf_off = dof == 4 ? 4 : 6
    Ny1 = ctx.coords.Ny1
    w_z = 0.002
    rx_sv = similar(rx_in)
    ry_sv = similar(ry_in)
    for _ in 1:max_it
        J_hf = _assemble_hf_jacobian_and_rhs!(
            bufs.rhs,
            bufs.dz_raw_x,
            bufs.dz_raw_y,
            bufs.dl_x,
            bufs.dl_y,
            u_v,
            bufs.r,
            ctx.state,
            ctx.coords,
            ctx.cfg,
            ctx.ws;
            dry_nodes=dry_nodes,
            include_dz_rhs=true,
        )
        rn_F, rinf_F = _hf_newton_norms(bufs.r, row_s)
        isfinite(rn_F) || break
        dz_l2 = sqrt(sum(abs2, bufs.dz_raw_x) + sum(abs2, bufs.dz_raw_y))
        dz_inf = max(maximum(abs, bufs.dz_raw_x), maximum(abs, bufs.dz_raw_y))
        (rinf_F < 1.0e-8 && dz_inf < min(ctx.hf_tol, 1.0e-3)) && break
        J = L2 + J_hf
        all(isfinite, J.nzval) || break
        ncache_ref[] = _solve_direct_lse!(
            bufs.du, J, bufs.rhs, ncache_ref[], ctx.cfg.solver, :hydromech, ctx.ws.umfpack
        )
        ctx.temp_caches !== nothing && push!(ctx.temp_caches, ncache_ref[])
        all(isfinite, bufs.du) || break
        fill!(bufs.dz_step_x, 0.0)
        fill!(bufs.dz_step_y, 0.0)
        @inbounds for j in ctx.jx, i in ctx.ix
            _dry_face(dry_nodes, i, j, i, j + 1) && continue
            k_L = ((j - 1) * Ny1 + (i - 1)) * dof
            k_R = (j * Ny1 + (i - 1)) * dof
            dPeff = _hf_face_peff_from_u(bufs.du, k_L, k_R, pf_off)
            bufs.dz_step_x[i, j] = bufs.dz_raw_x[i, j] + bufs.dl_x[i, j] * dPeff
        end
        @inbounds for j in ctx.jy, i in ctx.iy
            _dry_face(dry_nodes, i, j, i + 1, j) && continue
            k_T = ((j - 1) * Ny1 + (i - 1)) * dof
            k_B = ((j - 1) * Ny1 + i) * dof
            dPeff = _hf_face_peff_from_u(bufs.du, k_T, k_B, pf_off)
            bufs.dz_step_y[i, j] = bufs.dz_raw_y[i, j] + bufs.dl_y[i, j] * dPeff
        end
        max_dz = max(maximum(abs, bufs.dz_step_x), maximum(abs, bufs.dz_step_y))
        isfinite(max_dz) || break
        alpha = max_dz > 0.75 ? (0.75 / max_dz) : 1.0
        merit = sqrt(rn_F * rn_F + (w_z * dz_l2)^2)
        copyto!(rx_sv, hm.rx_eff)
        copyto!(ry_sv, hm.ry_eff)
        acc = false
        for _ in 1:8
            @. bufs.u_t = u_v + alpha * bufs.du
            if all(isfinite, bufs.u_t)
                copyto!(bufs.rx_t, rx_sv)
                copyto!(bufs.ry_t, ry_sv)
                bounds_ok = true
                @inbounds for j in ctx.jx, i in ctx.ix
                    _dry_face(dry_nodes, i, j, i, j + 1) && continue
                    r0 = g.RX[i, j]
                    if !(isfinite(r0) && r0 > 0.0)
                        bounds_ok = false
                        break
                    end
                    r_min = _hf_face_min_resistance(
                        r0, g.PHIX[i, j], ctx.r_floor, k0, pm0, phimin_val, k_frac_max
                    )
                    bufs.rx_t[i, j] = clamp(
                        rx_sv[i, j] * exp(alpha * bufs.dz_step_x[i, j]),
                        r_min,
                        max(r0, r_min),
                    )
                end
                if bounds_ok
                    @inbounds for j in ctx.jy, i in ctx.iy
                        _dry_face(dry_nodes, i, j, i + 1, j) && continue
                        r0 = g.RY[i, j]
                        if !(isfinite(r0) && r0 > 0.0)
                            bounds_ok = false
                            break
                        end
                        r_min = _hf_face_min_resistance(
                            r0, g.PHIY[i, j], ctx.r_floor, k0, pm0, phimin_val, k_frac_max
                        )
                        bufs.ry_t[i, j] = clamp(
                            ry_sv[i, j] * exp(alpha * bufs.dz_step_y[i, j]),
                            r_min,
                            max(r0, r_min),
                        )
                    end
                end
                if bounds_ok
                    copyto!(hm.rx_eff, bufs.rx_t)
                    copyto!(hm.ry_eff, bufs.ry_t)
                    Lt = _assemble_hm_for_hf_newton!(
                        ctx.state,
                        ctx.coords,
                        ctx.cfg,
                        ctx.ws,
                        ctx.cb_s,
                        ctx.cb_f,
                        dry_nodes,
                    )
                    mul!(bufs.r_t, Lt, bufs.u_t)
                    bufs.r_t .-= ctx.ws.R
                    rn_Ft, _ = _hf_newton_norms(bufs.r_t, row_s)
                    _hf_newton_unpack_u!(bufs.u_t, ctx.state, ctx.coords, ctx.ws)
                    _evaluate_raw_hf_resistances!(ctx.ws, g, ctx.cfg)
                    if isfinite(rn_Ft) && _hf_resistances_valid(hm.rx_raw, hm.ry_raw, ctx)
                        dz_t2 = 0.0
                        @inbounds for j in ctx.jx, i in ctx.ix
                            _dry_face(dry_nodes, i, j, i, j + 1) && continue
                            d = _stable_log_ratio(hm.rx_raw[i, j], bufs.rx_t[i, j])
                            dz_t2 += d * d
                        end
                        @inbounds for j in ctx.jy, i in ctx.iy
                            _dry_face(dry_nodes, i, j, i + 1, j) && continue
                            d = _stable_log_ratio(hm.ry_raw[i, j], bufs.ry_t[i, j])
                            dz_t2 += d * d
                        end
                        mt = sqrt(rn_Ft * rn_Ft + (w_z * sqrt(dz_t2))^2)
                        if isfinite(mt) && mt < merit * (1.0 - 1.0e-4 * alpha)
                            copyto!(u_v, bufs.u_t)
                            copyto!(bufs.r, bufs.r_t)
                            L2 = Lt
                            acc = true
                            break
                        end
                    end
                end
            end
            alpha *= 0.5
        end
        if !acc
            copyto!(hm.rx_eff, rx_sv)
            copyto!(hm.ry_eff, ry_sv)
            break
        end
    end
    return (copy(hm.rx_eff), copy(hm.ry_eff))
end

"""
    _hf_newton_adaptive_r!(rx_start, ry_start, ctx, bufs, ncache_ref, vcache_ref; n_bursts=4, burst_len=40, max_direct_polish=8, max_schur_polish=10) -> Tuple{Bool,Matrix{Float64},Matrix{Float64}}

Run isolated per-component adaptive sign-flip relaxation on `(rx_eff, ry_eff)` only
(with frozen `ETA` and an isolated `AdaptiveRelaxationState` in immediate rescue mode).
Returns immediately whenever an intra-burst or end-of-burst verification succeeds; otherwise
runs direct Newton polish after each burst and adds short Schur-Newton polish from the second
burst onward.

# Arguments
- `rx_start`, `ry_start`: starting resistances [Pa s / m^2]
- `ctx`, `bufs`: context and scratch named tuples
- `ncache_ref`, `vcache_ref`: isolated Jacobian and verification factorization cache refs
- `n_bursts`, `burst_len`: number and length of cached adaptive bursts
- `max_direct_polish`, `max_schur_polish`: iteration budgets for post-burst polish

# Returns
- `Tuple{Bool,Matrix{Float64},Matrix{Float64}}`: `(ok, rx_win, ry_win)` with verified `ws.S` on success
"""
function _hf_newton_adaptive_r!(
    rx_start::Matrix{Float64},
    ry_start::Matrix{Float64},
    ctx,
    bufs,
    ncache_ref::Base.RefValue{Any},
    vcache_ref::Base.RefValue{Any};
    n_bursts::Int=4,
    burst_len::Int=40,
    max_direct_polish::Int=8,
    max_schur_polish::Int=10,
)::Tuple{Bool,Matrix{Float64},Matrix{Float64}}
    g = ctx.state.grids
    hm = ctx.ws.hydromech
    n_rx = length(g.RX)
    n_ry = length(g.RY)
    st_loc = AdaptiveRelaxationState(n_rx + n_ry)
    fill!(st_loc.beta_init, 0.25)
    fill!(st_loc.beta_min, 1.0e-3)
    fill!(st_loc.beta_max, 0.5)
    fill!(st_loc.cap, 1.5)
    fill!(st_loc.flip_decay, 0.8)
    fill!(st_loc.decay_floor, 0.002)
    st_loc.rescue_after = 1
    st_loc.lambda_max = 1.0e6
    reset_adaptive_relax!(st_loc)
    st_loc.rescue = true
    st_loc.dt = ctx.state.dt

    rx_cur = copy(rx_start)
    ry_cur = copy(ry_start)
    _clamp_hf_face_resistances!(rx_cur, ry_cur, ctx)
    anderson_pack_resistance!(
        view(st_loc.x, 1:n_rx), rx_cur, g.RX, ctx.r_floor, ctx.ix, ctx.jx
    )
    anderson_pack_resistance!(
        view(st_loc.x, (n_rx + 1):(n_rx + n_ry)), ry_cur, g.RY, ctx.r_floor, ctx.iy, ctx.jy
    )
    ok_v, d_v = _hf_newton_verify_candidate!(ctx, rx_cur, ry_cur, vcache_ref)
    ok_v && return (true, rx_cur, ry_cur)
    isfinite(d_v) || return (false, rx_cur, ry_cur)
    rx_raw_cur = copy(hm.rx_raw)
    ry_raw_cur = copy(hm.ry_raw)
    S_burst = copy(ctx.ws.S)
    u_pol = similar(ctx.ws.S)
    for burst in 1:n_bursts
        for _ in 1:burst_len
            anderson_pack_resistance!(
                view(st_loc.g, 1:n_rx), rx_raw_cur, g.RX, ctx.r_floor, ctx.ix, ctx.jx
            )
            anderson_pack_resistance!(
                view(st_loc.g, (n_rx + 1):(n_rx + n_ry)),
                ry_raw_cur,
                g.RY,
                ctx.r_floor,
                ctx.iy,
                ctx.jy,
            )
            adaptive_relax_step!(st_loc.xn, st_loc, st_loc.g) ||
                return (false, rx_cur, ry_cur)
            anderson_unpack_resistance!(
                rx_cur, view(st_loc.xn, 1:n_rx), g.RX, ctx.r_floor, ctx.ix, ctx.jx
            )
            anderson_unpack_resistance!(
                ry_cur,
                view(st_loc.xn, (n_rx + 1):(n_rx + n_ry)),
                g.RY,
                ctx.r_floor,
                ctx.iy,
                ctx.jy,
            )
            _clamp_hf_face_resistances!(rx_cur, ry_cur, ctx)
            anderson_pack_resistance!(
                view(st_loc.x, 1:n_rx), rx_cur, g.RX, ctx.r_floor, ctx.ix, ctx.jx
            )
            anderson_pack_resistance!(
                view(st_loc.x, (n_rx + 1):(n_rx + n_ry)),
                ry_cur,
                g.RY,
                ctx.r_floor,
                ctx.iy,
                ctx.jy,
            )
            adaptive_relax_commit!(st_loc)
            ok_v, d_v = _hf_newton_verify_candidate!(ctx, rx_cur, ry_cur, vcache_ref)
            ok_v && return (true, rx_cur, ry_cur)
            isfinite(d_v) || return (false, rx_cur, ry_cur)
            copyto!(rx_raw_cur, hm.rx_raw)
            copyto!(ry_raw_cur, hm.ry_raw)
            copyto!(S_burst, ctx.ws.S)
        end
        # Attempt direct Newton polish from the verified end-of-burst solution.
        copyto!(u_pol, S_burst)
        if max_direct_polish > 0
            try
                _hf_newton_direct!(u_pol, ctx, bufs, ncache_ref; max_it=max_direct_polish)
                if _hf_newton_eval_reduced!(bufs.r, u_pol, ctx) !== nothing
                    rx_p = copy(hm.rx_eff)
                    ry_p = copy(hm.ry_eff)
                    ok_p, _ = _hf_newton_verify_candidate!(ctx, rx_p, ry_p, vcache_ref)
                    ok_p && return (true, rx_p, ry_p)
                end
            catch e
                _is_recoverable_hf_newton_error(e) || rethrow()
                copyto!(hm.rx_eff, rx_cur)
                copyto!(hm.ry_eff, ry_cur)
            end
        end
        # From burst 2 onward, restore S_burst so failed direct polish cannot corrupt Schur.
        if burst >= 2 && max_schur_polish > 0
            copyto!(u_pol, S_burst)
            try
                rx_s, ry_s = _hf_newton_schur!(
                    u_pol, rx_cur, ry_cur, ctx, bufs, ncache_ref; max_it=max_schur_polish
                )
                ok_s, _ = _hf_newton_verify_candidate!(ctx, rx_s, ry_s, vcache_ref)
                ok_s && return (true, rx_s, ry_s)
            catch e
                _is_recoverable_hf_newton_error(e) || rethrow()
                copyto!(hm.rx_eff, rx_cur)
                copyto!(hm.ry_eff, ry_cur)
            end
        end
    end
    return (false, rx_cur, ry_cur)
end

"""
    _snapshot_hf_newton(state, ws) -> NamedTuple

Capture a complete snapshot of hydromechanical solution, grid, resistance, venting,
dry-node mask, and sparse-matrix workspace buffers (including sparsity structure and
initialization metadata) for atomic rollback.

# Arguments
- `state`: simulation state
- `ws`: simulation workspaces

# Returns
- `NamedTuple`: saved buffer copies and matrix initialization metadata
"""
function _snapshot_hf_newton(state::SimulationState, ws::SimulationWorkspaces)
    g = state.grids
    hm = ws.hydromech
    return (;
        S=copy(ws.S),
        R=copy(ws.R),
        L_csc=copy(hm.L.cscmatrix),
        L_x=hm.L.xmatrix === nothing ? nothing : deepcopy(hm.L.xmatrix),
        L_is_init=hm.is_initialized,
        L_sig=hm.pattern_sig,
        dry_nodes=copy(hm.dry_nodes),
        rxe=copy(hm.rx_eff),
        rye=copy(hm.ry_eff),
        rxr=copy(hm.rx_raw),
        ryr=copy(hm.ry_raw),
        vx=copy(g.vx),
        vy=copy(g.vy),
        pr=copy(g.pr),
        pf=copy(g.pf),
        qx=copy(g.qxD),
        qy=copy(g.qyD),
        sv=copy(g.S_vent_grid),
    )
end

"""
    _restore_hf_newton!(state, ws, snap) -> Nothing

Restore all hydromechanical buffers, dry-node mask, and sparse-matrix workspace metadata
(including pending `ExtendableSparseMatrix` extension entries) captured by
`_snapshot_hf_newton`.

# Arguments
- `state`: simulation state
- `ws`: simulation workspaces
- `snap`: snapshot named tuple from `_snapshot_hf_newton`

# Returns
- `nothing`
"""
function _restore_hf_newton!(
    state::SimulationState, ws::SimulationWorkspaces, snap
)::Nothing
    g = state.grids
    hm = ws.hydromech
    copyto!(ws.S, snap.S)
    copyto!(ws.R, snap.R)
    csc_cur = hm.L.cscmatrix
    csc_bak = snap.L_csc
    same_pat =
        snap.L_x === nothing &&
        hm.L.xmatrix === nothing &&
        size(csc_cur) == size(csc_bak) &&
        length(csc_cur.nzval) == length(csc_bak.nzval) &&
        csc_cur.colptr == csc_bak.colptr &&
        csc_cur.rowval == csc_bak.rowval
    if same_pat
        copyto!(csc_cur.nzval, csc_bak.nzval)
    else
        hm.L = ExtendableSparseMatrix(size(csc_bak, 1), size(csc_bak, 2))
        hm.L.cscmatrix = copy(csc_bak)
        if snap.L_x !== nothing
            hm.L.xmatrix = deepcopy(snap.L_x)
        end
    end
    hm.is_initialized = snap.L_is_init
    hm.pattern_sig = snap.L_sig
    copyto!(hm.dry_nodes, snap.dry_nodes)
    copyto!(hm.rx_eff, snap.rxe)
    copyto!(hm.ry_eff, snap.rye)
    copyto!(hm.rx_raw, snap.rxr)
    copyto!(hm.ry_raw, snap.ryr)
    copyto!(g.vx, snap.vx)
    copyto!(g.vy, snap.vy)
    copyto!(g.pr, snap.pr)
    copyto!(g.pf, snap.pf)
    copyto!(g.qxD, snap.qx)
    copyto!(g.qyD, snap.qy)
    copyto!(g.S_vent_grid, snap.sv)
    return nothing
end

"""
    _is_recoverable_hf_newton_error(e) -> Bool

Return `true` only for recognized numerical direct-solver exceptions (linear algebra pivot
errors or exact numerical failure messages from UMFPACK / MKL PARDISO) that allow fallback
to a later monolithic Newton stage or to outer adaptive relaxation, rethrowing interrupts
and unexpected programming errors.

# Arguments
- `e`: caught exception instance

# Returns
- `Bool`
"""
@inline function _is_recoverable_hf_newton_error(e)::Bool
    if (
        e isa SingularException ||
        e isa PosDefException ||
        e isa ZeroPivotException ||
        e isa LAPACKException
    )
        return true
    elseif e isa ErrorException
        msg = e.msg
        return (
            msg == "Direct UMFPACK solver produced non-finite solution" ||
            startswith(msg, "Direct UMFPACK solver failed (") ||
            startswith(msg, "Direct MKL PARDISO solver received non-finite ") ||
            startswith(msg, "Direct MKL PARDISO solver failed (") ||
            startswith(msg, "MKL pardiso_64 symbolic ")
        )
    end
    return false
end

"""
    _hf_newton_try_direct!(snap, ctx, bufs, ncache_ref, vcache_ref, max_direct_iters) -> Tuple{Bool,Matrix{Float64},Matrix{Float64}}

Run the direct exact monolithic sparse Newton stage.
A recoverable exception restores `snap`. An ordinary rejection can leave trial values
in the workspace. The outer Newton solve restores `snap` if all stages fail.

# Arguments
- `snap`, `ctx`, `bufs`: state snapshot, context, and preallocated scratch buffers
- `ncache_ref`, `vcache_ref`: isolated Jacobian and verification direct-solver cache refs
- `max_direct_iters`: maximum direct Newton iterations

# Returns
- `Tuple{Bool,Matrix{Float64},Matrix{Float64}}`: `(accepted, rx_win, ry_win)`
"""
function _hf_newton_try_direct!(
    snap,
    ctx,
    bufs,
    ncache_ref::Base.RefValue{Any},
    vcache_ref::Base.RefValue{Any},
    max_direct_iters::Int,
)::Tuple{Bool,Matrix{Float64},Matrix{Float64}}
    hm = ctx.ws.hydromech
    try
        u1 = copy(snap.S)
        _hf_newton_direct!(u1, ctx, bufs, ncache_ref; max_it=max_direct_iters)
        if _hf_newton_eval_reduced!(bufs.r, u1, ctx) !== nothing
            rx1 = copy(hm.rx_eff)
            ry1 = copy(hm.ry_eff)
            ok1, _ = _hf_newton_verify_candidate!(ctx, rx1, ry1, vcache_ref)
            ok1 && return (true, rx1, ry1)
        end
    catch e
        _is_recoverable_hf_newton_error(e) || rethrow()
        _restore_hf_newton!(ctx.state, ctx.ws, snap)
    end
    return (false, snap.rxe, snap.rye)
end

"""
    _hf_newton_try_schur!(snap, ctx, bufs, ncache_ref, vcache_ref, best_rx, best_ry, best_d, max_schur_iters, max_direct_polish) -> Tuple{Bool,Matrix{Float64},Matrix{Float64}}

Run the coupled `(u, ln r)` Schur-Newton stage with optional direct Newton polish and
recoverable-error rollback, updating `(best_rx, best_ry)` if verification lowers `best_d`.

# Arguments
- `snap`, `ctx`, `bufs`: state snapshot, context, and preallocated scratch buffers
- `ncache_ref`, `vcache_ref`: isolated Jacobian and verification direct-solver cache refs
- `best_rx`, `best_ry`: best-seen resistance buffers updated in-place for adaptive seeding
- `best_d`: best-seen resistance residual
- `max_schur_iters`, `max_direct_polish`: Schur and direct polish iteration caps

# Returns
- `Tuple{Bool,Matrix{Float64},Matrix{Float64}}`: `(accepted, rx_win, ry_win)`
"""
function _hf_newton_try_schur!(
    snap,
    ctx,
    bufs,
    ncache_ref::Base.RefValue{Any},
    vcache_ref::Base.RefValue{Any},
    best_rx::Matrix{Float64},
    best_ry::Matrix{Float64},
    best_d::Float64,
    max_schur_iters::Int,
    max_direct_polish::Int,
)::Tuple{Bool,Matrix{Float64},Matrix{Float64}}
    hm = ctx.ws.hydromech
    try
        u2 = copy(snap.S)
        rx2, ry2 = _hf_newton_schur!(
            u2, snap.rxe, snap.rye, ctx, bufs, ncache_ref; max_it=max_schur_iters
        )
        ok2, d2 = _hf_newton_verify_candidate!(ctx, rx2, ry2, vcache_ref)
        if isfinite(d2) && d2 < best_d
            copyto!(best_rx, rx2)
            copyto!(best_ry, ry2)
        end
        ok2 && return (true, rx2, ry2)
        if isfinite(d2) && max_direct_polish > 0
            u2p = copy(ctx.ws.S)
            _hf_newton_direct!(u2p, ctx, bufs, ncache_ref; max_it=max_direct_polish)
            if _hf_newton_eval_reduced!(bufs.r, u2p, ctx) !== nothing
                rx2p = copy(hm.rx_eff)
                ry2p = copy(hm.ry_eff)
                ok2p, _ = _hf_newton_verify_candidate!(ctx, rx2p, ry2p, vcache_ref)
                ok2p && return (true, rx2p, ry2p)
            end
        end
    catch e
        _is_recoverable_hf_newton_error(e) || rethrow()
        _restore_hf_newton!(ctx.state, ctx.ws, snap)
    end
    return (false, snap.rxe, snap.rye)
end

"""
    _hf_newton_try_adaptive!(snap, ctx, bufs, ncache_ref, vcache_ref, best_rx, best_ry; n_bursts, burst_len, max_direct_polish, max_schur_polish) -> Tuple{Bool,Matrix{Float64},Matrix{Float64}}

Run the isolated adaptive resistance-only stage with recoverable-error rollback.

# Arguments
- `snap`, `ctx`, `bufs`: state snapshot, context, and preallocated scratch buffers
- `ncache_ref`, `vcache_ref`: isolated Jacobian and verification direct-solver cache refs
- `best_rx`, `best_ry`: starting resistances [Pa s / m^2]
- `n_bursts`, `burst_len`, `max_direct_polish`, `max_schur_polish`: adaptive and polish caps

# Returns
- `Tuple{Bool,Matrix{Float64},Matrix{Float64}}`: `(accepted, rx_win, ry_win)`
"""
function _hf_newton_try_adaptive!(
    snap,
    ctx,
    bufs,
    ncache_ref::Base.RefValue{Any},
    vcache_ref::Base.RefValue{Any},
    best_rx::Matrix{Float64},
    best_ry::Matrix{Float64};
    n_bursts::Int,
    burst_len::Int,
    max_direct_polish::Int,
    max_schur_polish::Int,
)::Tuple{Bool,Matrix{Float64},Matrix{Float64}}
    try
        ok3, rx3, ry3 = _hf_newton_adaptive_r!(
            best_rx,
            best_ry,
            ctx,
            bufs,
            ncache_ref,
            vcache_ref;
            n_bursts=n_bursts,
            burst_len=burst_len,
            max_direct_polish=max_direct_polish,
            max_schur_polish=max_schur_polish,
        )
        ok3 && return (true, rx3, ry3)
    catch e
        _is_recoverable_hf_newton_error(e) || rethrow()
        _restore_hf_newton!(ctx.state, ctx.ws, snap)
    end
    return (false, snap.rxe, snap.rye)
end

"""
    _solve_monolithic_hf_newton!(state, coords, cfg, ws, cur_betasolid, cur_betafluid; ...) -> Tuple{Bool,Symbol}

Solve the fixed-viscosity coupled Stokes-Darcy-hydrofracture fixed point via three
exact-physics sub-solvers: direct sparse Newton, coupled `(u, ln r)` Schur-Newton with
optional direct polish, and isolated resistance-only adaptive relaxation with optional
polish. Restores all mutated buffers, dry-node mask, and sparse-matrix initialization
metadata atomically on failure or exception and releases all temporary direct-solver caches
independently in `finally` without masking any primary exception.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `cur_betasolid`, `cur_betafluid`: active solid and fluid compressibilities [1/Pa]
- `hf_tol`: log-resistance convergence tolerance (default `0.05`)
- `allow_heavy`: enable Schur-Newton and adaptive fallback when direct Newton does not converge (default `true`)
- `max_direct_iters`: direct Newton iteration budget (default `8`)
- `max_schur_iters`: coupled Schur-Newton iteration budget (default `14`)
- `adaptive_bursts`: isolated adaptive burst count (default `4`)
- `adaptive_burst_len`: updates per isolated adaptive burst (default `40`)
- `max_direct_polish`: direct Newton polish iteration budget after Schur or adaptive bursts (default `8`)
- `max_schur_polish`: Schur-Newton polish iteration budget from adaptive burst 2 onward (default `10`)
- `temp_caches`: optional vector collecting temporary direct-solver cache handles for diagnostics

# Returns
- `Tuple{Bool,Symbol}`: `(converged, stage)` where `stage in (:s1, :s2, :s3, :fail)`
"""
function _solve_monolithic_hf_newton!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    cur_betasolid::Float64,
    cur_betafluid::Float64;
    hf_tol::Float64=0.05,
    allow_heavy::Bool=true,
    max_direct_iters::Int=8,
    max_schur_iters::Int=14,
    adaptive_bursts::Int=4,
    adaptive_burst_len::Int=40,
    max_direct_polish::Int=8,
    max_schur_polish::Int=10,
    temp_caches::Union{Nothing,Vector{Any}}=nothing,
)::Tuple{Bool,Symbol}
    hm = ws.hydromech
    po = cfg.poroelasticity
    snap = _snapshot_hf_newton(state, ws)
    r_floor = po.rx_floor_prefactor / po.k_frac_max
    ix, jx, iy, jy = active_darcy_face_ranges(coords.Ny1, coords.Nx1)
    ncache_ref = Ref{Any}(nothing)
    vcache_ref = Ref{Any}(nothing)
    stage_won = :fail
    rx_win = snap.rxe
    ry_win = snap.rye
    committed = false
    had_primary_exc = false

    try
        dry_nodes = _dry_p_nodes!(ws, state)
        n_u = length(snap.S)
        ctx = (;
            state,
            coords,
            cfg,
            ws,
            cb_s=cur_betasolid,
            cb_f=cur_betafluid,
            dry_nodes,
            r_floor,
            hf_tol,
            ix,
            jx,
            iy,
            jy,
            temp_caches,
        )
        bufs = (;
            r=zeros(n_u),
            r_t=zeros(n_u),
            u_t=zeros(n_u),
            rhs=zeros(n_u),
            du=zeros(n_u),
            rx_t=copy(snap.rxe),
            ry_t=copy(snap.rye),
            dz_raw_x=zeros(size(snap.rxe)),
            dz_raw_y=zeros(size(snap.rye)),
            dl_x=zeros(size(snap.rxe)),
            dl_y=zeros(size(snap.rye)),
            dz_step_x=zeros(size(snap.rxe)),
            dz_step_y=zeros(size(snap.rye)),
        )
        try
            if max_direct_iters > 0
                ok1, rx1, ry1 = _hf_newton_try_direct!(
                    snap, ctx, bufs, ncache_ref, vcache_ref, max_direct_iters
                )
                if ok1
                    stage_won = :s1
                    rx_win = rx1
                    ry_win = ry1
                end
            end

            if stage_won === :fail && allow_heavy
                best_rx = copy(snap.rxe)
                best_ry = copy(snap.rye)
                best_d = _hf_newton_dlnR(snap.rxr, snap.ryr, snap.rxe, snap.rye, ctx)

                if max_schur_iters > 0
                    ok2, rx2, ry2 = _hf_newton_try_schur!(
                        snap,
                        ctx,
                        bufs,
                        ncache_ref,
                        vcache_ref,
                        best_rx,
                        best_ry,
                        best_d,
                        max_schur_iters,
                        max_direct_polish,
                    )
                    if ok2
                        stage_won = :s2
                        rx_win = rx2
                        ry_win = ry2
                    end
                end

                if stage_won === :fail && adaptive_bursts > 0
                    ok3, rx3, ry3 = _hf_newton_try_adaptive!(
                        snap,
                        ctx,
                        bufs,
                        ncache_ref,
                        vcache_ref,
                        best_rx,
                        best_ry;
                        n_bursts=adaptive_bursts,
                        burst_len=adaptive_burst_len,
                        max_direct_polish=max_direct_polish,
                        max_schur_polish=max_schur_polish,
                    )
                    if ok3
                        stage_won = :s3
                        rx_win = rx3
                        ry_win = ry3
                    end
                end
            end
        catch
            had_primary_exc = true
            rethrow()
        finally
            cleanup_exc = nothing
            try
                ncache_ref[] !== nothing && _release_direct_solver_cache!(ncache_ref[])
            catch e
                (!had_primary_exc && cleanup_exc === nothing) && (cleanup_exc = e)
            end
            try
                vcache_ref[] !== nothing && _release_direct_solver_cache!(vcache_ref[])
            catch e
                (!had_primary_exc && cleanup_exc === nothing) && (cleanup_exc = e)
            end
            !had_primary_exc && cleanup_exc !== nothing && throw(cleanup_exc)
        end

        if stage_won !== :fail
            copyto!(hm.rx_eff, rx_win)
            copyto!(hm.ry_eff, ry_win)
            committed = true
            return (true, stage_won)
        end
    finally
        if !committed
            _restore_hf_newton!(state, ws, snap)
        end
    end
    return (false, :fail)
end

"""
    _safe_newton_next_ip(iplast, delta) -> Int

Compute overflow-safe `iplast + delta`, saturating at `typemax(Int)`.

# Arguments
- `iplast`: current iteration index
- `delta`: positive backoff or threshold interval

# Returns
- `Int`: saturated next eligible pass index
"""
@inline function _safe_newton_next_ip(iplast::Int, delta::Int)::Int
    return iplast > typemax(Int) - delta ? typemax(Int) : iplast + delta
end

"""
    _double_newton_backoff(backoff) -> Int

Double the Newton retry backoff capped at `250` passes without integer overflow.

# Arguments
- `backoff`: current positive backoff interval

# Returns
- `Int`: updated backoff in `[1, 250]`
"""
@inline function _double_newton_backoff(backoff::Int)::Int
    return backoff >= 125 ? 250 : 2 * backoff
end

"""
    _sync_hf_relax_after_newton!(ws, hf_cycle_fields, state, cfg, r_floor) -> Nothing

Synchronize `ws.hf_relax` and reset `ws.plastic_cycle` after a successful frozen-`ETA`
monolithic Newton jump. Updates `x` and `x_prev`, clears residual step history (`dx`,
`f_prev`, `same_count`, `has_prev`), and preserves damping weights, trust radii, flip
counts, rescue latch, and stall tracking (`nstall`, `best`, `merit_finite`) so repeated
non-closing Newton jumps never disarm rescue activation or `plastic_stall_passes`.

# Arguments
- `ws`: simulation workspaces
- `hf_cycle_fields`: tracked cycle-detector field tuple
- `state`, `cfg`: simulation state and configuration
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]

# Returns
- `nothing`

# Throws
- `ArgumentError`: if `ws.hf_relax` has an uncommitted pending `adaptive_relax_step!`
"""
function _sync_hf_relax_after_newton!(
    ws::SimulationWorkspaces,
    hf_cycle_fields,
    state::SimulationState,
    cfg::SimulationConfig,
    r_floor::Float64,
)::Nothing
    st = ws.hf_relax
    !st.pending || throw(
        ArgumentError(
            "_sync_hf_relax_after_newton! called with pending adaptive_relax_step!"
        ),
    )
    _hf_pack!(st.x, state.grids, ws.hydromech.rx_eff, ws.hydromech.ry_eff, r_floor)
    copyto!(st.x_prev, st.x)
    fill!(st.dx, 0.0)
    fill!(st.f_prev, 0.0)
    fill!(st.same_count, 0)
    st.has_prev = false
    reset_plastic_cycle!(
        ws.plastic_cycle, hf_cycle_fields..., cfg.solver.plastic_cycle_window
    )
    return nothing
end

"""
    _evaluate_coupled_hf_pass!(state, coords, cfg, ws; titer, iplast, dt_step_initial, cur_betasolid, cur_betafluid, r_floor, hf_tol) -> NamedTuple

Run 1 pass of the coupled loop for the viscosities and face resistances in the workspace:
linear solve, postprocessing with the time step limits, new viscosities and new raw
resistances.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `titer`, `iplast`: outer thermochemical iteration and pass index
- `dt_step_initial`: timestep at step entry [s]
- `cur_betasolid`, `cur_betafluid`: active solid and fluid compressibilities [Pa^-1]
- `r_floor`: minimum allowed hydrofractured resistance [Pa s / m^2]
- `hf_tol`: log-resistance convergence tolerance

# Returns
- `NamedTuple`: `(; adjustment_ok, aphimax, n_flips_iter, vent_open, dlnR, merit, valid)`
  with `vent_open = true` where only vents that do not settle stop the pass, the largest
  log-resistance change `dlnR`, the larger of the 2 residuals relative to its limit `merit`,
  and `valid = false` for non-finite fields or resistances out of bounds
"""
function _evaluate_coupled_hf_pass!(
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
)
    g = state.grids
    hm = ws.hydromech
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
    _evaluate_raw_hf_resistances!(ws, g, cfg)
    dry_nodes = has_pore_water(state.markers) ? nothing : hm.dry_nodes
    dlnR = hydrofracture_resistance_residual(
        hm.rx_raw, hm.ry_raw, hm.rx_eff, hm.ry_eff, g.RX, g.RY
    )
    merit = max(ws.YERRNOD[iplast] / cfg.solver.yerrmax, dlnR / hf_tol)
    valid =
        _hf_resistances_valid_cfg(
            hm.rx_eff, hm.ry_eff, g, cfg, r_floor; dry_nodes=dry_nodes
        ) &&
        _hf_resistances_valid_cfg(
            hm.rx_raw, hm.ry_raw, g, cfg, r_floor; dry_nodes=dry_nodes
        ) &&
        _hf_fields_finite(g, hm, dlnR; dry_nodes=dry_nodes) &&
        all(isfinite, hm.pr_presolve) &&
        all(isfinite, hm.pf_presolve) &&
        isfinite(ws.YERRNOD[iplast]) &&
        isfinite(merit)
    return (;
        res.adjustment_ok, res.aphimax, res.n_flips_iter, res.vent_open, dlnR, merit, valid
    )
end

"""
    _solve_stokes_darcy_hf_loop!(state, coords, cfg, ws; titer, dt_step_initial, cur_betasolid, cur_betafluid, hf_tol=0.05, warm_hf=false, rescue_after=100, newton_after=20, newton_hook=nothing, joint_newton=true, joint_hook=nothing)

Run the coupled hydrofracture-plasticity loop using per-component adaptive sign-flip
trust-radius log-relaxation in `[log(min(1, ETA/ETA0)) (with yield-flag sentinel), log(rx_eff/RX), log(ry_eff/RY)]`
with precomputed face resistances, joint yield (`YERRNOD < yerrmax`) and resistance
(`dlnR < hf_tol`) convergence checks, and direct-solver monolithic sparse Newton acceleration
starting at pass `newton_after` (default `20`, disabled by `typemax(Int)`) whenever the
current pass satisfies `res.adjustment_ok`, `dlnR >= hf_tol`, and at least one ordinary
confirmation pass remains.

When the passes cycle, stall or reach `solver.max_plastic_iterations`, the direct solver
closes the state with [`_solve_joint_yield_fracture!`](@ref), which solves for the flow, the
yield viscosities and the face resistances at once.

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, coordinates, configuration, and workspaces
- `titer`: outer thermochemical iteration index
- `dt_step_initial`: timestep at step entry [s]
- `cur_betasolid`, `cur_betafluid`: active solid and fluid compressibilities [Pa^-1]
- `hf_tol`: log-resistance convergence tolerance (default `0.05`, must be finite and positive)
- `warm_hf`: when `true`, warm-start resistances from `titer - 1` within the same timestep
- `rescue_after`: consecutive stalled passes before rescue mode activates (default `100`, `typemax(Int)` disables rescue)
- `newton_after`: first pass index eligible for monolithic Newton attempts (default `20`, `typemax(Int)` disables Newton)
- `newton_hook`: optional diagnostic callback `(iplast, ok, stage) -> nothing` invoked after each Newton attempt
- `joint_newton`: solve for viscosities and resistances at once when the passes do not close (default `true`)
- `joint_hook`: optional diagnostic callback `(iplast) -> nothing` invoked before each joint solve

# Returns
- `NamedTuple`: `(; plastic_converged, last_plastic_residual, n_plastic_passes, dt_aphimax_step_max, n_flips_last, n_flips_step_total, did_skip_lse)` where `did_skip_lse` is `true` (with `n_plastic_passes == 0`) when quiescent flow-solve skipping succeeds

# Throws
- `DomainError`: `hf_tol` is not finite and strictly positive, `rescue_after` is invalid, or `newton_after < 1`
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
    newton_after::Int=20,
    newton_hook::Union{Nothing,Function}=nothing,
    joint_newton::Bool=true,
    joint_hook=nothing,
)
    (isfinite(hf_tol) && hf_tol > 0.0) ||
        throw(DomainError(hf_tol, "hf_tol must be finite and strictly positive"))
    newton_after >= 1 || throw(DomainError(newton_after, "newton_after must be >= 1"))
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
    dry_nodes_init = has_pore_water(state.markers) ? nothing : hm.dry_nodes
    ix_init, jx_init, iy_init, jy_init = active_darcy_face_ranges(size(g.RX)...)
    init_ok =
        all(isfinite, g.pr) &&
        all(isfinite, g.pf) &&
        all(isfinite, g.TEN) &&
        all(isfinite, @view g.PHIX[ix_init, jx_init]) &&
        all(isfinite, @view g.PHIY[iy_init, jy_init]) &&
        _hf_resistances_valid_cfg(
            hm.rx_eff, hm.ry_eff, g, cfg, r_floor; dry_nodes=dry_nodes_init
        )
    if !init_ok
        reset_adaptive_relax!(ws.hf_relax)
        reset_plastic_cycle!(
            ws.plastic_cycle, hf_cycle_fields..., cfg.solver.plastic_cycle_window
        )
        return (;
            plastic_converged=false,
            last_plastic_residual=Inf,
            n_plastic_passes=0,
            dt_aphimax_step_max,
            n_flips_last,
            n_flips_step_total,
        )
    end
    invalid_state = false
    newton_enabled = cfg.solver.hydromech_solver == :direct && newton_after != typemax(Int)
    newton_backoff = newton_enabled ? min(newton_after, 250) : 250
    newton_next_ip = newton_enabled ? newton_after : typemax(Int)
    newton_pending_close = false
    newton_eta_bounced = false
    joint_possible = cfg.solver.hydromech_solver == :direct && has_pore_water(state.markers)
    _reset_joint_passes!(ws.joint, state.dt)

    for iplast in 1:cfg.solver.max_plastic_iterations
        res = _evaluate_coupled_hf_pass!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            dt_step_initial=dt_step_initial,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
            r_floor=r_floor,
            hf_tol=hf_tol,
        )
        dt_aphimax_step_max = max(dt_aphimax_step_max, state.dt * res.aphimax)
        n_flips_last = res.n_flips_iter
        n_flips_step_total += res.n_flips_iter
        n_plastic_passes = iplast
        last_dlnR = res.dlnR
        if !res.valid
            invalid_state = true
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
        res.vent_open && last_dlnR < hf_tol && break
        if anderson_dt_changed(state.dt, ws.hf_relax.dt)
            reset_adaptive_relax!(ws.hf_relax)
            ws.hf_relax.dt = state.dt
            reset_plastic_cycle!(
                ws.plastic_cycle, hf_cycle_fields..., cfg.solver.plastic_cycle_window
            )
            newton_pending_close = false
            newton_eta_bounced = false
            if newton_enabled
                newton_backoff = min(newton_after, 250)
                newton_next_ip = _safe_newton_next_ip(iplast, newton_after)
            end
        elseif newton_pending_close
            newton_pending_close = false
            !res.adjustment_ok && (newton_eta_bounced = true)
            if newton_enabled
                newton_backoff = _double_newton_backoff(newton_backoff)
                newton_next_ip = _safe_newton_next_ip(iplast, newton_backoff)
            end
        end
        joint_possible && _record_joint_pass!(
            ws.joint,
            ws.hf_relax.x,
            res.merit,
            state.dt;
            n_spread=cfg.solver.joint_spread_starts,
        )
        passes_left = iplast < cfg.solver.max_plastic_iterations
        if passes_left &&
            newton_enabled &&
            !(ws.hf_relax.rescue && newton_eta_bounced) &&
            res.adjustment_ok &&
            last_dlnR >= hf_tol &&
            iplast >= newton_next_ip
            ok_n, stg_n = _solve_monolithic_hf_newton!(
                state,
                coords,
                cfg,
                ws,
                cur_betasolid,
                cur_betafluid;
                hf_tol=hf_tol,
                allow_heavy=true,
            )
            if ok_n
                _sync_hf_relax_after_newton!(ws, hf_cycle_fields, state, cfg, r_floor)
                newton_pending_close = true
                newton_hook !== nothing && newton_hook(iplast, ok_n, stg_n)
                continue
            else
                newton_backoff = _double_newton_backoff(newton_backoff)
                newton_next_ip = _safe_newton_next_ip(iplast, newton_backoff)
                newton_hook !== nothing && newton_hook(iplast, ok_n, stg_n)
            end
        end
        passes_left &&
            !_hf_relax_pass_update!(
                ws,
                hf_cycle_fields,
                state,
                cfg,
                iplast,
                res.adjustment_ok,
                last_dlnR,
                r_floor;
                hf_tol=hf_tol,
                fields_finite=true,
            ) &&
            continue
        # The passes cycle, stall or are used up: solve for all unknowns at once
        joint_newton && joint_possible || break
        joint_hook !== nothing && joint_hook(iplast)
        joint = _solve_joint_yield_fracture!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            iplast=iplast,
            dt_step_initial=dt_step_initial,
            cur_betasolid=cur_betasolid,
            cur_betafluid=cur_betafluid,
            r_floor=r_floor,
            hf_tol=hf_tol,
        )
        joint.status === :failed && break
        dt_aphimax_step_max = max(dt_aphimax_step_max, state.dt * joint.pass.aphimax)
        n_flips_last = joint.pass.n_flips_iter
        n_flips_step_total += joint.pass.n_flips_iter
        last_dlnR = joint.pass.dlnR
        reset_adaptive_relax!(ws.hf_relax)
        ws.hf_relax.dt = state.dt
        _sync_hf_relax_after_newton!(ws, hf_cycle_fields, state, cfg, r_floor)
        if joint.status === :accepted
            n_plastic_passes = iplast + 1
            plastic_converged = true
            break
        end
        # Ordinary passes go on from the joint solution at the smaller time step
        newton_pending_close = false
        newton_eta_bounced = false
        if newton_enabled
            newton_backoff = min(newton_after, 250)
            newton_next_ip = _safe_newton_next_ip(iplast, newton_after)
        end
    end

    last_res = if invalid_state
        Inf
    elseif !plastic_converged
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
    vents = _active_vents(state, cfg, ws.hydromech)
    dt_before = state.dt
    recompute_bulk_viscosity!(g.ETA, g.ETAP, g.ETAPHI, g.PHI, cfg.solver.etaphikoef)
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
        (vents === nothing || _solved_vent_rate_holds(state, coords, cfg, ws.hydromech))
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

# Arguments
- `state`, `coords`, `cfg`, `ws`: simulation state, staggered grid coordinates, configuration, and workspaces
- `titer`: outer thermochemical iteration index
- `dt_step_initial`: trial timestep duration at step entry [s]
- `skip_lse_solve`: request reuse of the flow solution unless a steam rate is supplied
- `hf_tol`: hydrofracture log-resistance convergence tolerance (default `0.05`)
- `newton_after`: first pass index eligible for direct-solver monolithic hydrofracture Newton attempts (default `20`, `typemax(Int)` disables Newton)
- `joint_newton`: close a coupled solve whose passes cycle, stall or run out with 1 joint solve for flow, yield viscosity and fracture resistance (default `true`, direct solver only)

# Returns
- `NamedTuple`: `(; plastic_converged, last_plastic_residual, n_plastic_passes, dt_aphimax_step_max, n_flips_last, n_flips_step_total, did_skip_lse)` where `did_skip_lse` is `true` (with `n_plastic_passes == 0`) when quiescent flow-solve skipping succeeds

# Throws
- `DomainError`: invalid `hf_tol` or `newton_after` in the coupled hydrofracture loop
- `DomainError`: invalid steam rate or trial duration
- `ArgumentError`: steam loss on a boundary, a dry node or a node without rock
- `DimensionMismatch`: trial rate or rock masks of the wrong size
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
    newton_after::Int=20,
    joint_newton::Bool=true,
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

    vents = _set_vent_water!(hm, state, coords, cfg)
    hm.pf_prev_iter .= g.pf
    hm.steam_loss === nothing || (ws.stokes_skip.has_ref = false)
    if skip_lse_solve && hm.steam_loss === nothing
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
    vents === nothing || titer > 1 || _start_vents!(vents, state, coords, cfg)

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
            newton_after=newton_after,
            joint_newton=joint_newton,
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
Set the cells of the body and the liquid water that the vents of this step can take.

$(SIGNATURES)

The marker temperatures stay the same until the marker update, so all passes of a step and the
marker update use the same melted fraction.

# Arguments
- `hm`: hydromechanical workspace; `liquid_m` and `rock`, `body`, `pores` and `liquid` of the
  vents change
- `state`: simulation state after the reaction; `S_vent_grid` is set to 0 without vents
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `hm.vents`, or `nothing` in a step without vents ([`_active_vents`](@ref))

# Throws
- `DomainError`: if the temperature of a rock marker is not positive and finite
"""
function _set_vent_water!(hm::HydromechanicalLSEWorkspace, state, coords, cfg)
    vents = _active_vents(state, cfg, hm)
    if vents === nothing
        fill!(state.grids.S_vent_grid, 0.0)
        return nothing
    end
    core, acc = state.markers.core, state.accumulators
    pore_liquid_fractions!(hm.liquid_m, state.markers, cfg)
    drainable_pore_fraction!(
        vents.pores,
        core;
        coords=coords,
        phimin=cfg.poroelasticity.phimin,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=acc.xcenter,
        ycenter=acc.ycenter,
        liquid_m=hm.liquid_m,
    )
    pore_water_share!(vents.liquid, core, hm.liquid_m, coords)
    rock, body = rock_cells(core, coords)
    vents.rock .= rock
    vents.body .= body
    return vents
end

"""
    _active_vents(state, cfg, hm) -> Union{Nothing,SurfaceVents}

Vents of the pressure solve, or `nothing` without venting or without pore water.

# Arguments
- `state`: simulation state with the markers
- `cfg`: simulation configuration
- `hm`: hydromechanical workspace

# Returns
- `hm.vents` or `nothing`
"""
function _active_vents(state, cfg, hm)
    return cfg.venting.active && has_pore_water(state.markers) ? hm.vents : nothing
end

"""
Set the conductance and the closing pressure of the vents from the pressures on the grid.

$(SIGNATURES)

# Arguments
- `vents`: vents of the hydromechanical workspace, updated in place
- `state`: simulation state
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `nothing`
"""
function _update_vent_conductance!(vents::SurfaceVents, state, coords, cfg)::Nothing
    g, acc, venting, po = state.grids, state.accumulators, cfg.venting, cfg.poroelasticity
    return compute_vent_conductance!(
        vents,
        g.tk1,
        coords,
        acc.xcenter,
        acc.ycenter,
        acc.P_amb;
        venting.species,
        venting.k_vent,
        venting.conductance_factor,
        venting.mode,
        venting.ice_sealing,
        t_freeze=effective_venting_freeze_temperature(cfg),
        venting.dt_seal,
        venting.k_seal_min_ratio,
        L_sub=venting.L_sublimation,
        po.hydrofracture,
        po.kappa_frac,
        po.gamma_frac,
        po.k_frac_max,
        po.ramp_width,
        g.pr,
        g.pf,
        g.TEN,
        eta_fluid_surf=cfg.materials.etafluidmm[2],
        rho_fluid=cfg.materials.rhofluidm[2],
        g.gx,
        g.gy,
        cfg.geometry.spherical_flow,
    )
end

"""
Set the states with which the vents start in a step.

$(SIGNATURES)

They follow from the pressures and the vent rates of the last step, which a checkpoint holds, so
a run that starts again takes the same path. A rate below the one of the conductance is a limited
vent.

# Arguments
- `vents`: vents of the hydromechanical workspace; all but the liquid water change
- `state`: simulation state with the pressures and vent rates of the last step
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `nothing`
"""
function _start_vents!(vents::SurfaceVents, state, coords, cfg)::Nothing
    _update_vent_conductance!(vents, state, coords, cfg)
    g = state.grids
    @inbounds for k in eachindex(vents.state)
        outflow = vents.conductance[k] * (g.pf[k] - vents.pressure[k])
        vents.state[k] = if !(outflow > 0.0)
            VENT_CLOSED
        elseif 0.0 < g.S_vent_grid[k] < 0.999 * outflow
            VENT_LIMITED
        else
            VENT_OPEN
        end
    end
    return nothing
end

"""
Set the outflow of the vents from the solved pressures and flow.

$(SIGNATURES)

# Arguments
- `vents`: vents of the last pressure solve
- `state`: simulation state with the solved fields; `S_vent_grid` [1/s] changes
- `coords`: grid coordinates
- `cfg`: simulation configuration

# Returns
- `Tuple{Matrix{Int8},Float64}`: the states that belong to the solved fields ([`vent_state`](@ref)),
  and the largest difference between the outflow of a cell in the solved row and the one of this
  state in the step, as a fraction of the cell volume [-]
"""
function _set_solved_vent_rates!(vents::SurfaceVents, state, coords, cfg)
    g, acc, dt = state.grids, state.accumulators, state.dt
    freed = cfg.reaction.fluid_overpressure_coupling ? g.DQPF : nothing
    states, change = fill(VENT_CLOSED, size(vents.state)), 0.0
    fill!(g.S_vent_grid, 0.0)
    @inbounds for j in 2:coords.Nx, i in 2:coords.Ny
        isnan(vents.pressure[i, j]) && continue
        divq = _darcy_divergence(
            g.qxD,
            g.qyD,
            i,
            j,
            coords,
            cfg.geometry.spherical_flow,
            acc.xcenter,
            acc.ycenter,
        )
        C, most = vents.conductance[i, j], _free_water(vents, freed, dt, i, j) - divq
        excess = g.pf[i, j] - vents.pressure[i, j]
        states[i, j], S = vent_state(C, excess, most)
        solved = vents.state[i, j]
        row = if solved == VENT_OPEN
            C * excess
        elseif solved == VENT_LIMITED
            most
        else
            0.0
        end
        g.S_vent_grid[i, j] = S
        change = max(change, abs(row - S) * dt)
    end
    return states, change
end

"Largest error of the outflow of a cell in a settled solve, as a fraction of its volume [-]"
const VENT_ERROR_LIMIT = 1.0e-9

"Pressure solves with other states of the vents, after which a step starts again"
const VENT_SOLVES = 20

"""
    settle_vents!(solve!, update!, vents) -> Bool

Solve the pressures again until each vent has the state that belongs to them.

When a set of states comes back, a vent jumps between 2 states that each lead to the other one.
Such a vent is then opened, because an open vent can hold where neither of them does.

# Arguments
- `solve!`: function that solves the pressures with the states in `vents`
- `update!`: function that gives the states of the solved pressures, and the largest error of the
  outflow of a cell in the solved row, as a fraction of its volume
- `vents`: vents of the last pressure solve; the states change

# Returns
- `Bool`: `false` if no set of states was found that belongs to its own pressures
"""
function settle_vents!(solve!, update!, vents::SurfaceVents)::Bool
    seen = [copy(vents.state)]
    for _ in 1:VENT_SOLVES
        states, change = update!()
        change <= VENT_ERROR_LIMIT && return true
        if states in seen
            states[states .!= vents.state] .= VENT_OPEN
            states in seen && return false
        end
        push!(seen, states)
        vents.state .= states
        solve!()
    end
    return last(update!()) <= VENT_ERROR_LIMIT
end

"""
Settle the vents of a solved pass, if there are any.

$(SIGNATURES)

# Arguments
- `solve_again!`: function that solves the pass again with the states of the vents
- `state`: simulation state with the solved fields; the solution and `S_vent_grid` change
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `ws`: simulation workspaces

# Returns
- `Bool`: whether the vents settled ([`settle_vents!`](@ref)), `true` without vents
"""
function _settle_solved_vents!(solve_again!, state, coords, cfg, ws)::Bool
    vents = _active_vents(state, cfg, ws.hydromech)
    vents === nothing && return true
    update!() = _set_solved_vent_rates!(vents, state, coords, cfg)
    settled = settle_vents!(solve_again!, update!, vents)
    _keep_solved_cells!(vents)
    return settled
end

"Keep the cells and the liquid water of a pressure solve for [`_solved_vent_rate_holds`](@ref)"
function _keep_solved_cells!(vents::SurfaceVents)::Nothing
    vents.liquid_solved .= vents.liquid
    vents.body_solved .= vents.body
    return nothing
end

"""
Whether a step without a new pressure solve can keep the solved vent rate.

$(SIGNATURES)

The vents sit at the surface of the rock, so a cell that joins or leaves the body needs a new solve.
The conductance of a vent follows the melted fraction of the pore water of its cell, so a surface
cell that freezes or thaws needs one too. The logarithm of the fraction has the same limit as
the one of the viscosity, `solver.stokes_skip_max_dlog_eta`. The rate of a limited vent follows its
free water, which is another one in each step.

# Arguments
- `state`: simulation state with the vent rate of the last solve
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `hm`: flow workspace with the steam loss and the surface vents

# Returns
- `Bool`: `true` if the sources are within the skip tolerance, the body has the cells of the last
  solve, no vent is limited or takes more than the free water and the inflow of its cell in the present time step, and the melted fraction
  of each surface cell is close to the one of the last solve
"""
function _solved_vent_rate_holds(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    hm::HydromechanicalLSEWorkspace,
)::Bool
    _reaction_source_within_skip_tol(state, cfg, hm) || return false
    vents = hm.vents
    vents.body == vents.body_solved || return false
    g, acc, dt = state.grids, state.accumulators, state.dt
    tol = cfg.solver.stokes_skip_max_dlog_eta
    return all(CartesianIndices(vents.state)) do k
        isnan(vents.pressure[k]) && return true
        vents.state[k] == VENT_LIMITED && return false
        divq = _darcy_divergence(
            g.qxD,
            g.qyD,
            k[1],
            k[2],
            coords,
            cfg.geometry.spherical_flow,
            acc.xcenter,
            acc.ycenter,
        )
        g.S_vent_grid[k] * dt <= max(vents.pores[k] - divq * dt, 0.0) || return false
        now, solved = vents.liquid[k], vents.liquid_solved[k]
        min(now, solved) > 0.0 || return max(now, solved) <= 0.0
        return abs(log(now / solved)) <= tol
    end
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
- `hm`: Hydromechanical workspace with the trial rate of steam loss.

# Returns
- `Bool`: `true` without a steam trial when the integrated reaction and vent rates
  do not exceed `stokes_skip_max_dphi_rxn`.
"""
function _reaction_source_within_skip_tol(
    state::SimulationState, cfg::SimulationConfig, hm::HydromechanicalLSEWorkspace
)::Bool
    hm.steam_loss === nothing || return false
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
The volume source check rejects any steam trial, including an array of zero rates.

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
    _reaction_source_within_skip_tol(state, cfg, ws.hydromech) || return false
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

An imposed loss of volume prevents reuse and clears the workspace reference to the rate.
The caller retains the array for the water balance and supplies it again for a new trial.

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
    if ws.hydromech.steam_loss !== nothing
        # A solution with imposed contraction cannot serve as a quiescent reference.
        sk.has_ref = false
        sk.consecutive_skips = 0
        sk.cum_disp_cells = 0.0
        ws.hydromech.steam_loss = nothing
        return nothing
    end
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
