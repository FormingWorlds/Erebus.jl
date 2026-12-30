# Thermomechanical iteration driver coordinating Stokes-Darcy and thermal energy solves

"""
Restore marker redox speciation and bulk metal fraction from step-start snapshots on outer iterations.

$(SIGNATURES)

# Parameters
- `state`: Simulation state container.
- `cfg`: Simulation configuration struct.
- `ws`: Preallocated simulation workspaces.

# Returns
- `Nothing`: Restores marker redox vectors and `Xfe_bulk` in place.
"""
function _restore_step_start_redox!(
    state::SimulationState, cfg::SimulationConfig, ws::SimulationWorkspaces
)::Nothing
    if cfg.redox.active && haskey(state.markers.groups, :redox)
        redox = state.markers.groups.redox
        _sync_step_start_vec!(redox.nFe0_m, ws.nFe0_m_step_start)
        _sync_step_start_vec!(redox.nFe2_m, ws.nFe2_m_step_start)
        _sync_step_start_vec!(redox.nFe3_m, ws.nFe3_m_step_start)
        _sync_step_start_vec!(redox.deltaIW_m, ws.deltaIW_m_step_start)
        if haskey(state.markers.groups, :metal)
            _sync_step_start_vec!(
                state.markers.groups.metal.Xfe_bulk, ws.Xfe_bulk_step_start
            )
        end
    end
    return nothing
end

"""
Execute one outer iteration of fluid-silicate thermochemical hydration/dehydration or zero source grids.

$(SIGNATURES)

# Parameters
- `state`: Simulation state container.
- `coords`: Grid coordinates struct.
- `cfg`: Simulation configuration struct.
- `ws`: Preallocated simulation workspaces.
- `titer`: Current outer thermomechanical iteration index.
- `rock_pressure`: pressure at the markers [Pa] for `:mineral_data`.
- `dt_prev`: Time step of the previous reaction call; the previous iterate is scaled to `state.dt`.

# Returns
- `Nothing`: Mutates `state.grids.DMP`, `state.grids.DHP`, and `state.grids.DQPF` in place.
"""
function _step_thermochemical_reaction!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    titer::Int;
    rock_pressure=nothing,
    dt_prev::Real=state.dt,
)::Nothing
    if cfg.reaction.active
        core = state.markers.core
        copyto!(core.phinewm, core.phim)
        DMPSUM = ws.interp_arrays[30]
        DHPSUM = ws.interp_arrays[31]
        WTPSUM = ws.interp_arrays[33]
        perform_thermochemical_reaction!(
            state.grids.DMP,
            state.grids.DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            state.grids.pf,
            state.grids.tk2,
            core.tm,
            core.xm,
            core.ym,
            core.XWsolidm0,
            core.XWsolidm,
            core.phim,
            core.phinewm,
            core.pfm0,
            length(state.markers),
            state.dt,
            state.timestep,
            titer;
            coords=coords,
            DQPF=state.grids.DQPF,
            DQPFSUM=state.grids.DQPFSUM,
            C_rxn=ws.thermal.C_rxn,
            CRXNSUM=ws.thermal.C_rxn_sum,
            cfg=cfg.reaction,
            rock_pressure,
            backload_step1=false,
            dt_prev=dt_prev,
            tmfluidphase=effective_fluid_melting_temperature(cfg.thermodynamics),
            rho_ice=cfg.thermodynamics.rho_ice,
            ice_latent_heat=cfg.thermodynamics.ice_latent_heat,
            dT_ice=cfg.thermodynamics.dT_ice,
            phimin=cfg.poroelasticity.phimin,
            phimax=cfg.poroelasticity.phimax,
            n_rock_m=core.n_rock_m,
            v_metal_m=core.v_metal_m,
            Xfe_bulk=marker_metal_share(state.markers),
            rho_metal=cfg.coreformation.rho_metal_solid,
            w3d_m=cfg.geometry.spherical_flow ? core.w3d_m : nothing,
            p2m_workspace=(cfg.solver.p2m_mode === :tiled ? ws.p2m : nothing),
        )
    else
        fill!(state.grids.DMP, 0.0)
        fill!(state.grids.DHP, 0.0)
        fill!(state.grids.DQPF, 0.0)
        fill!(ws.thermal.C_rxn, 0.0)
    end
    return nothing
end

"""
Swap contents of `vec` and `step_start_vec` in place when both vectors are non-nothing.

$(SIGNATURES)

Parameters
----------
vec : Union{Nothing,AbstractVector}
    Active marker property vector or `nothing`.
step_start_vec : Union{Nothing,AbstractVector}
    Step-start snapshot vector or `nothing`.

Returns
-------
Nothing
    Swaps elements of `vec` and `step_start_vec` in place.

Raises
------
DimensionMismatch
    If `vec` and `step_start_vec` have different lengths.
"""
@inline function _swap_step_start_vec!(vec, step_start_vec)::Nothing
    (vec === nothing || step_start_vec === nothing) && return nothing
    if length(vec) != length(step_start_vec)
        throw(
            DimensionMismatch(
                "Marker vector length $(length(vec)) does not match step-start snapshot length $(length(step_start_vec))",
            ),
        )
    end
    @inbounds for m in eachindex(vec, step_start_vec)
        vec[m], step_start_vec[m] = step_start_vec[m], vec[m]
    end
    return nothing
end

"""
Recompute step-averaged marker radiogenic heating and re-project `HR` onto P-nodes for a new `state.dt`.

$(SIGNATURES)

Parameters
----------
state : SimulationState
    Mutable simulation state container.
coords : GridCoordinates
    Staggered grid coordinate specification.
cfg : SimulationConfig
    Master simulation configuration.
ws : SimulationWorkspaces
    Preallocated solver workspaces and step-start buffers.

Returns
-------
Nothing
    Updates `state.markers.core.hrtotalm` and `state.grids.HR` in place using pre-pyrolysis step-start `phim`, `Xfe_bulk` and `XWsolidm0`.
"""
function _update_radiogenic_heating_for_dt!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
)::Nothing
    marknum = length(state.markers)
    marknum == 0 && return nothing
    (cfg.thermodynamics.hr_al || cfg.thermodynamics.hr_fe) || return nothing
    if ws.hr_step_start_timestep != state.timestep || ws.phim_hr_step_start === nothing
        throw(
            ArgumentError(
                "Radiogenic step-start state was not snapshotted for timestep $(state.timestep) (hr_step_start_timestep=$(ws.hr_step_start_timestep))",
            ),
        )
    end

    core = state.markers.core
    Xfe_bulk = if haskey(state.markers.groups, :metal)
        state.markers.groups.metal.Xfe_bulk
    else
        nothing
    end

    _swap_step_start_vec!(core.phim, ws.phim_hr_step_start)
    try
        _swap_step_start_vec!(Xfe_bulk, ws.Xfe_bulk_hr_step_start)
        try
            # Metal that formed left the bound water to less silicate
            X0 = Xfe_bulk === nothing ? nothing : ws.XWsolidm0_hr_step_start
            _swap_step_start_vec!(core.XWsolidm0, X0)
            try
                radiogenic_heating!(state, coords, cfg)
            finally
                _swap_step_start_vec!(core.XWsolidm0, X0)
            end
        finally
            _swap_step_start_vec!(Xfe_bulk, ws.Xfe_bulk_hr_step_start)
        end
    finally
        _swap_step_start_vec!(core.phim, ws.phim_hr_step_start)
    end

    HRSUM = ws.interp_arrays[25]
    WTPSUM = ws.interp_arrays[33]
    fill!(HRSUM, 0.0)
    fill!(WTPSUM, 0.0)

    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    xm = core.xm
    ym = core.ym
    hrtotalm = core.hrtotalm

    if cfg.solver.p2m_mode == :tiled && ws.p2m !== nothing
        ws_p2m = ws.p2m
        if ws_p2m.Ncx != coords.Nx - 1 ||
            ws_p2m.Ncy != coords.Ny - 1 ||
            length(ws_p2m.tile_markers) < marknum ||
            length(ws_p2m.tile_offsets) != ws_p2m.Ntiles + 1 ||
            ws_p2m.tile_offsets[ws_p2m.Ntiles + 1] - 1 != marknum
            throw(
                DimensionMismatch(
                    "Tiled P2M workspace binning does not match grid ($(coords.Ny)x$(coords.Nx)) or marker count ($marknum)",
                ),
            )
        end
        @inbounds for color in 1:4
            for t in ws_p2m.tiles_by_color[color]
                lo = ws_p2m.tile_offsets[t]
                hi = ws_p2m.tile_offsets[t + 1] - 1
                for idx in lo:hi
                    m = ws_p2m.tile_markers[idx]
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
                    interpolate_add_to_grid!(i, j, weights, hrtotalm[m], HRSUM)
                    interpolate_add_to_grid!(i, j, weights, 1.0, WTPSUM)
                end
            end
        end
    else
        @inbounds for m in 1:marknum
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
            interpolate_add_to_grid!(i, j, weights, hrtotalm[m], HRSUM)
            interpolate_add_to_grid!(i, j, weights, 1.0, WTPSUM)
        end
    end

    HR = state.grids.HR
    Ny1, Nx1 = size(WTPSUM)
    @inbounds for j in 1:Nx1, i in 1:Ny1
        wt = WTPSUM[i, j]
        if wt > 0.0
            HR[i, j] = HRSUM[i, j] * inv(wt)
        end
    end
    fill_zero_weight_nodes!(HR, WTPSUM; background_val=0.0)
    return nothing
end

"""
Reset UMFPACK factorization caches at the start of a time step to preserve bitwise restart parity.

$(SIGNATURES)

# Parameters
- `ws`: Preallocated simulation workspaces.
- `cfg`: Simulation configuration struct.

# Returns
- `Nothing`: Clears `ws.hydromech_cache` and `ws.thermal_cache` under `:umfpack`.
"""
function _reset_step_umfpack_caches!(
    ws::SimulationWorkspaces, cfg::SimulationConfig
)::Nothing
    if cfg.solver.hydromech_solver === :direct &&
        _resolve_direct_solver(cfg.solver) === :umfpack
        _release_direct_solver_cache!(ws.hydromech_cache)
        _release_direct_solver_cache!(ws.thermal_cache)
        ws.hydromech_cache = nothing
        ws.thermal_cache = nothing
    end
    return nothing
end

"""
Prepare reaction and pyrolysis sources and evaluate Stokes-skip eligibility for outer iteration `titer`.

$(SIGNATURES)

# Parameters
- `state`: Simulation state container (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `titer`: Outer thermomechanical iteration index (`Int`).
- `rock_pressure`: pressure at the markers [Pa] for `:mineral_data`.
- `dt_rx`: Previous outer-iteration reaction timestep [s].
- `DHP_pyro`: Optional P-node pyrolysis heating source [W/m^3] or `nothing`.
- `step_did_skip`: Whether the preceding outer pass skipped the Stokes-Darcy solve (`Bool`).
- `will_save_snapshot`: Whether a JLD2 snapshot will be saved this step (`Bool`).

# Returns
- `Tuple{Float64,Bool}`: `(state.dt, want_skip)` with current step duration [s] and Stokes-skip flag.
"""
function _prepare_outer_thermomechanical_pass!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    titer::Int;
    dt_rx::Float64,
    rock_pressure=nothing,
    DHP_pyro=nothing,
    step_did_skip::Bool=false,
    will_save_snapshot::Bool=false,
)
    if titer > 1
        _restore_step_start_redox!(state, cfg, ws)
        _restore_rock_before_exchange!(state, cfg, ws)
    else
        ws.rock_before.taken = false
    end
    _step_thermochemical_reaction!(
        state, coords, cfg, ws, titer; dt_prev=dt_rx, rock_pressure
    )
    if DHP_pyro !== nothing && size(DHP_pyro) == size(state.grids.DHP)
        state.grids.DHP .+= DHP_pyro
    end
    want_skip = if titer == 1
        _can_skip_stokes_darcy(state, coords, cfg, ws; will_save_snapshot=will_save_snapshot)
    else
        step_did_skip && _reaction_source_within_skip_tol(state, cfg)
    end
    return (state.dt, want_skip)
end

"""
Finalize marker pressures and Stokes-skip state after outer thermomechanical iterations complete.

$(SIGNATURES)

# Parameters
- `state`: Simulation state container (`SimulationState`).
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `plastic_converged`: Whether Stokes-Darcy plastic passes converged (`Bool`).
- `thermochemical_converged`: Whether outer thermal-reaction passes converged (`Bool`).
- `step_did_skip`: Whether the converged step reused the reference Stokes-Darcy solve (`Bool`).
- `max_plastic_passes`: Maximum plastic passes taken across outer iterations (`Int`).
- `n_flips_step_total`: Total hydrofracture state flips across the step (`Int`).
- `dt_reduced_by_maxDT`: Whether thermal `DTmax` cut the step (`Bool`).

# Returns
- `Nothing`: Updates marker pressures and `ws.stokes_skip` in place.
"""
function _finalize_thermomechanical_step!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    plastic_converged::Bool,
    thermochemical_converged::Bool,
    step_did_skip::Bool,
    max_plastic_passes::Int,
    n_flips_step_total::Int,
    dt_reduced_by_maxDT::Bool,
)::Nothing
    if plastic_converged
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
    if plastic_converged && thermochemical_converged
        had_pl_or_fr =
            (max_plastic_passes > 1) ||
            (n_flips_step_total > 0) ||
            any(!iszero, state.grids.YNY) ||
            any(ws.fractured_cells)
        _record_stokes_skip_step_end!(
            state,
            coords,
            cfg,
            ws;
            step_did_skip=step_did_skip,
            had_pl_or_fr=had_pl_or_fr,
            th_nonlinear=dt_reduced_by_maxDT,
        )
    else
        ws.stokes_skip.has_ref = false
    end
    return nothing
end

"""
Coordinate thermochemical iterations, Stokes-Darcy iterations, and thermal energy updates.

$(SIGNATURES)

Each iteration passes the time step of its previous reaction call as `dt_prev`, so the
reaction scales its previous iterate to the current time step. Returns a `NamedTuple` with
the convergence flags and `dt_next`.
"""
function solve_thermomechanical_iterations!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    DHP_pyro=nothing,
    dt_step_initial::Float64,
    will_save_snapshot::Bool=false,
)
    dt_aphimax_step_max = 0.0
    plastic_converged = true
    thermochemical_converged = false
    last_plastic_residual = 0.0
    last_tkerr = 0.0
    last_pferr = 0.0
    dt_reduced_by_maxDT = false
    dt_next = state.dt
    dt_hr = dt_step_initial
    n_flips_last = 0
    n_flips_step_total = 0
    max_plastic_passes = 0
    step_did_skip = false

    max_iters = cfg.solver.max_thermochemical_iterations
    dt_rx = state.dt
    _reset_step_umfpack_caches!(ws, cfg)
    copyto!(state.grids.tk2, state.grids.tk1)
    # Hold the overburden fixed across outer iterations of this step attempt.
    rock_pressure =
        if cfg.reaction.active && cfg.reaction.equilibrium_mode === :mineral_data
            marker_rock_pressure(state, coords, cfg)
        end
    for titer in 1:max_iters
        dt_rx, want_skip = _prepare_outer_thermomechanical_pass!(
            state,
            coords,
            cfg,
            ws,
            titer;
            dt_rx=dt_rx,
            rock_pressure,
            DHP_pyro=DHP_pyro,
            step_did_skip=step_did_skip,
            will_save_snapshot=will_save_snapshot,
        )
        sd_res = solve_stokes_darcy!(
            state,
            coords,
            cfg,
            ws;
            titer=titer,
            dt_step_initial=dt_step_initial,
            skip_lse_solve=want_skip,
        )
        step_did_skip = sd_res.did_skip_lse
        max_plastic_passes = max(max_plastic_passes, sd_res.n_plastic_passes)
        dt_aphimax_step_max = max(dt_aphimax_step_max, sd_res.dt_aphimax_step_max)
        n_flips_last = sd_res.n_flips_last
        n_flips_step_total += sd_res.n_flips_step_total

        if !sd_res.plastic_converged
            plastic_converged = false
            last_plastic_residual = sd_res.last_plastic_residual
            break
        end

        if state.dt != dt_hr
            _update_radiogenic_heating_for_dt!(state, coords, cfg, ws)
            dt_hr = state.dt
        end
        th_res = solve_thermal_energy!(
            state, coords, cfg, ws; titer=titer, DHP_pyro=DHP_pyro
        )
        dt_next = th_res.dt_next
        last_tkerr = th_res.tkerr
        last_pferr = th_res.pferr
        dt_reduced_by_maxDT = dt_reduced_by_maxDT || th_res.dt_reduced_by_maxDT

        if th_res.thermochemical_converged
            thermochemical_converged = true
            break
        elseif titer == max_iters
            thermochemical_converged = false
            break
        else
            state.dt = dt_next
        end
    end

    _finalize_thermomechanical_step!(
        state,
        coords,
        cfg,
        ws;
        plastic_converged=plastic_converged,
        thermochemical_converged=thermochemical_converged,
        step_did_skip=step_did_skip,
        max_plastic_passes=max_plastic_passes,
        n_flips_step_total=n_flips_step_total,
        dt_reduced_by_maxDT=dt_reduced_by_maxDT,
    )

    return (;
        plastic_converged,
        last_plastic_residual,
        thermochemical_converged,
        last_tkerr,
        last_pferr,
        dt_next,
        dt_reduced_by_maxDT,
        dt_aphimax_step_max,
        n_flips_last,
        n_flips_step_total,
    )
end
