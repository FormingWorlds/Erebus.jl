
"""
Compute surface-mean oxygen fugacity (ΔIW) from near-surface silicate markers.

$(SIGNATURES)
"""
function compute_surface_mean_delta_iw(
    redox_props,
    tm,
    xm,
    ym,
    marknum::Int,
    xcenter::Float64,
    ycenter::Float64,
    rplanet_val::Float64,
    fallback::Float64,
)
    if redox_props === nothing || redox_props.deltaIW_m === nothing
        return fallback
    end
    surf_count = 0
    surf_diw = 0.0
    r_cut_sq = (0.8 * rplanet_val)^2
    r_max_sq = rplanet_val^2
    for m in 1:marknum
        if tm[m] < 3
            r_sq = (xm[m] - xcenter)^2 + (ym[m] - ycenter)^2
            if r_sq >= r_cut_sq && r_sq <= r_max_sq
                surf_diw += redox_props.deltaIW_m[m]
                surf_count += 1
            end
        end
    end
    if surf_count > 0
        return surf_diw / surf_count
    else
        delta_iw_arr = redox_props.deltaIW_m
        return isempty(delta_iw_arr) ? fallback : sum(delta_iw_arr) / length(delta_iw_arr)
    end
end

"""
Compute surface venting gas rates, precipitated graphite mass, and redox oxygen buffer exchange.

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration.
- `delta_m_vent_3d`: 3D-equivalent pore fluid water mass vented from surface Darcy sink [kg].
- `vented_vols`: Drained mobile mineral volatiles NamedTuple or `nothing`.
- `dt`: Current timestep [s].
- `P_surf`: Surface boundary pressure [Pa].
- `T_surf`: Surface boundary temperature [K].
- `redox_props`: Redox properties struct or `nothing`.
- `marknum`: Number of active markers.
- `tm`: Marker material type array.
- `xm`: Marker x coordinates [m].

# Keyword Arguments
- `ym`: Marker y coordinates [m].
- `rplanet_val`: Planetesimal radius [m].
- `xcenter_val`: Planetesimal center x coordinate [m] (default: `0.0`).
- `ycenter_val`: Planetesimal center y coordinate [m] (default: `0.0`).

# Returns
- `NamedTuple`: `(; rates, m_graphite, dO_buffer)` with gas rates [kg/s], precipitated graphite [kg], and oxygen buffer delta [kg].
"""
function _compute_surface_venting_step(
    cfg::SimulationConfig,
    delta_m_vent_3d::Float64,
    vented_vols,
    dt::Float64,
    P_surf::Float64,
    T_surf::Float64,
    redox_props,
    marknum::Int,
    tm,
    xm;
    ym,
    rplanet_val::Float64,
    xcenter_val::Float64=0.0,
    ycenter_val::Float64=0.0,
)
    vent_rates = Dict{Symbol,Float64}(sp => 0.0 for sp in cfg.escape.species_list)
    empty_step = (; rates=vent_rates, m_graphite=0.0, dO_buffer=0.0)
    (
        dt <= 0.0 || (
            !cfg.venting.active && (
                vented_vols === nothing ||
                !cfg.retention.active ||
                !cfg.retention.venting_drainage_active
            )
        )
    ) && return empty_step

    drain_on = (
        vented_vols !== nothing &&
        cfg.retention.active &&
        cfg.retention.venting_drainage_active
    )
    m_pore_H2O = cfg.venting.active ? delta_m_vent_3d : 0.0
    m_mineral_H2O = if drain_on
        hasproperty(vented_vols, :M_vent_H2O_3d) ||
            throw(ArgumentError("vented_vols must contain :M_vent_H2O_3d"))
        vented_vols.M_vent_H2O_3d
    else
        0.0
    end
    m_H2O_step = m_pore_H2O + m_mineral_H2O

    m_C_step = if drain_on
        hasproperty(vented_vols, :M_vent_C_3d) ||
            throw(ArgumentError("vented_vols must contain :M_vent_C_3d"))
        vented_vols.M_vent_C_3d
    else
        0.0
    end
    m_N_step = if drain_on
        hasproperty(vented_vols, :M_vent_N_3d) ||
            throw(ArgumentError("vented_vols must contain :M_vent_N_3d"))
        vented_vols.M_vent_N_3d
    else
        0.0
    end
    m_S_step = if drain_on
        hasproperty(vented_vols, :M_vent_S_3d) ||
            throw(ArgumentError("vented_vols must contain :M_vent_S_3d"))
        vented_vols.M_vent_S_3d
    else
        0.0
    end

    (m_H2O_step + m_C_step + m_N_step + m_S_step) <= 0.0 && return empty_step

    if cfg.volatiles.speciation_active
        fO2_delta_IW_vent = compute_surface_mean_delta_iw(
            redox_props,
            tm,
            xm,
            ym,
            marknum,
            xcenter_val,
            ycenter_val,
            rplanet_val,
            cfg.volatiles.fO2_delta_IW,
        )
        fO2_delta_IW_vent = clamp(fO2_delta_IW_vent, -50.0, 50.0)
        P_surf_eval = max(P_surf, 1.0)
        T_surf_eval = max(T_surf, 273.15)

        elem_in = ElementInventory(
            m_H2O_step * ((2.0 * M_H) / M_H2O),
            m_C_step,
            m_N_step,
            m_S_step,
            m_H2O_step * (M_O / M_H2O),
        )
        spec_res = speciate_vented_volatiles(
            elem_in,
            P_surf_eval,
            T_surf_eval,
            fO2_delta_IW_vent;
            graphite_saturation=cfg.volatiles.graphite_saturation,
        )
        for sp in SPECIATION_SPECIES
            vent_rates[sp] =
                get(vent_rates, sp, 0.0) + getproperty(spec_res.species, sp) / dt
        end
        return (;
            rates=vent_rates, m_graphite=spec_res.m_graphite, dO_buffer=spec_res.dO_buffer
        )
    else
        vent_sp = cfg.venting.species
        h_frac_h2o = (2.0 * M_H) / M_H2O
        m_H_min = m_mineral_H2O * h_frac_h2o
        m_H_pore = (vent_sp in (:H2O, :H2)) ? (m_pore_H2O * h_frac_h2o) : 0.0
        m_H_req_S = m_S_step * ((2.0 * M_H) / M_S)
        m_H_for_S = min(m_H_min + m_H_pore, m_H_req_S)
        dm_H_min = min(m_H_min, m_H_for_S)
        dm_H_pore = m_H_for_S - dm_H_min

        m_min_H2O_rem = max(0.0, m_mineral_H2O - dm_H_min / h_frac_h2o)
        m_pore_H2O_rem = if (vent_sp in (:H2O, :H2))
            max(0.0, m_pore_H2O - dm_H_pore / h_frac_h2o)
        else
            m_pore_H2O
        end

        if vent_sp === :H2
            vent_rates[:H2] = get(vent_rates, :H2, 0.0) + (m_pore_H2O_rem * h_frac_h2o) / dt
        else
            vent_rates[vent_sp] = get(vent_rates, vent_sp, 0.0) + m_pore_H2O_rem / dt
        end
        vent_rates[:H2O] = get(vent_rates, :H2O, 0.0) + m_min_H2O_rem / dt
        vent_rates[:CO2] = get(vent_rates, :CO2, 0.0) + (m_C_step * (M_CO2 / M_C)) / dt
        vent_rates[:N2] = get(vent_rates, :N2, 0.0) + m_N_step / dt

        m_S_as_H2S = m_H_for_S * (M_S / (2.0 * M_H))
        m_S_as_S2 = max(0.0, m_S_step - m_S_as_H2S)
        vent_rates[:H2S] = get(vent_rates, :H2S, 0.0) + (m_S_as_H2S * (M_H2S / M_S)) / dt
        if m_S_as_S2 > 0.0
            vent_rates[:S2] = get(vent_rates, :S2, 0.0) + m_S_as_S2 / dt
        end
        m_O_water_in =
            ((vent_sp in (:H2O, :H2) ? m_pore_H2O : 0.0) + m_mineral_H2O) * (M_O / M_H2O)
        m_O_gas_out =
            m_min_H2O_rem * (M_O / M_H2O) +
            (vent_sp === :H2O ? m_pore_H2O_rem * (M_O / M_H2O) : 0.0) +
            m_C_step * ((2.0 * M_O) / M_C)
        dO_ns = m_O_gas_out - m_O_water_in
        return (; rates=vent_rates, m_graphite=0.0, dO_buffer=dO_ns)
    end
end

"""
Compute multi-species surface volatile venting rates [kg/s].

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration.
- `delta_m_vent_3d`: 3D-equivalent pore fluid water mass vented from surface Darcy sink [kg].
- `vented_vols`: Drained mobile mineral volatiles NamedTuple or nothing.
- `dt`: Current timestep [s].
- `P_surf`: Surface boundary pressure [Pa].
- `T_surf`: Surface boundary temperature [K].
- `redox_props`: Redox properties struct or nothing.
- `marknum`: Number of active markers.
- `tm`: Marker material type array.
- `xm`: Marker x coordinates [m].
- `ym`: Marker y coordinates [m].
- `rplanet_val`: Planetesimal radius [m].
- `xcenter_val`: Planetesimal center x coordinate [m] (default: 0.0).
- `ycenter_val`: Planetesimal center y coordinate [m] (default: 0.0).

# Returns
- `Dict{Symbol,Float64}` mapping volatile species to surface venting rates [kg/s].
"""
function compute_surface_venting_rates(
    cfg::SimulationConfig,
    delta_m_vent_3d::Float64,
    vented_vols,
    dt::Float64,
    P_surf::Float64,
    T_surf::Float64,
    redox_props,
    marknum::Int,
    tm,
    xm,
    ym,
    rplanet_val::Float64,
    xcenter_val::Float64=0.0,
    ycenter_val::Float64=0.0,
)
    return _compute_surface_venting_step(
        cfg,
        delta_m_vent_3d,
        vented_vols,
        dt,
        P_surf,
        T_surf,
        redox_props,
        marknum,
        tm,
        xm;
        ym=ym,
        rplanet_val=rplanet_val,
        xcenter_val=xcenter_val,
        ycenter_val=ycenter_val,
    ).rates
end

"""
Throw `PlasticConvergenceError` or `ThermochemicalConvergenceError` after exhausting `dt` cuts.

$(SIGNATURES)

# Arguments
- `timestep`: Current simulation step index (`Int`).
- `res`: NamedTuple returned by `solve_thermomechanical_iterations!`.
- `dt`: Failed timestep duration [s].
- `max_reductions`: Maximum allowed `dt` reductions (`Int`).

# Throws
- `PlasticConvergenceError`: When `!res.plastic_converged`.
- `ThermochemicalConvergenceError`: When `res.plastic_converged && !res.thermochemical_converged`.
"""
function _throw_outer_convergence_failure(
    timestep::Int, res, dt::Float64, max_reductions::Int
)
    if !res.plastic_converged
        throw(
            PlasticConvergenceError(
                timestep,
                res.last_plastic_residual,
                dt,
                "Plastic iterations failed to converge after $max_reductions dt reductions",
            ),
        )
    end
    return throw(
        ThermochemicalConvergenceError(
            timestep,
            res.last_tkerr,
            res.last_pferr,
            dt,
            "Thermochemical iterations failed to converge after $max_reductions dt reductions",
        ),
    )
end

"""
Compute trial step duration, pre-expand telescoping domain for projected accretion, and snapshot state.

$(SIGNATURES)

# Arguments
- `snapshot`: Preallocated `StepSnapshot`.
- `state`: Active `SimulationState`.
- `coords_ref`: Mutable `Ref{GridCoordinates}`.
- `cfg`: `SimulationConfig`.
- `ws`: `SimulationWorkspaces`.

# Keyword Arguments
- `dt_reduced_by_maxDT`: Whether the previous step was capped by `DTmax`.
- `dt_longest`: Maximum allowed step duration [s].

# Returns
- `Float64`: Trial step duration `dt_step_target` [s].
"""
function _prepare_trial_step_and_snapshot!(
    snapshot::StepSnapshot,
    state::SimulationState,
    coords_ref::Ref{GridCoordinates},
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    dt_reduced_by_maxDT::Bool=false,
    dt_longest::Float64=0.0,
)::Float64
    dt_step_target = if dt_reduced_by_maxDT
        min(state.dt, dt_longest)
    else
        min(state.dt * cfg.time.dtcoefup, dt_longest)
    end
    if cfg.accretion.active && cfg.telescoping.active
        _, dR_proj = _compute_accretion_step_increments(
            state.timesum,
            dt_step_target,
            state.accumulators.rplanet,
            state.accumulators.M_planet_val,
            cfg.accretion,
            cfg.disk;
            yearlength=cfg.time.yearlength,
        )
        telescope_domain!(
            state, coords_ref, cfg, ws; r_projected=state.accumulators.rplanet + dR_proj
        )
    end
    snapshot_step_state!(snapshot, state, coords_ref[], ws)
    return dt_step_target
end

"""
Replenish markers across all step-start buffers and run post-step domain telescoping.

$(SIGNATURES)

# Arguments
- `state`: Active `SimulationState`.
- `coords_ref`: Mutable `Ref{GridCoordinates}`.
- `cfg`: `SimulationConfig`.
- `ws`: `SimulationWorkspaces`.
- `randomized`: Whether to jitter replenished markers.

# Returns
- `Nothing`
"""
function _replenish_and_telescope_step!(
    state::SimulationState,
    coords_ref::Ref{GridCoordinates},
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    randomized::Bool,
)::Nothing
    replenish!(
        state,
        coords_ref[],
        cfg;
        mdis=ws.mdis,
        mnum=ws.mnum,
        randomized=randomized,
        step_start_buffers=(
            ws.Xfe_bulk_step_start,
            ws.Xfem_step_start,
            ws.F_extract_m_step_start,
            ws.Fm_step_start,
            ws.Xfe_H_m_step_start,
            ws.Xfe_C_m_step_start,
            ws.Xfe_N_m_step_start,
            ws.Xfe_S_m_step_start,
            ws.XH2Om_step_start,
            ws.XCm_step_start,
            ws.XNm_step_start,
            ws.XSm_step_start,
            ws.X_graphite_m_step_start,
            ws.phim_step_start,
            ws.nFe0_m_step_start,
            ws.nFe2_m_step_start,
            ws.nFe3_m_step_start,
            ws.nC_graphite_m_step_start,
            ws.deltaIW_m_step_start,
            ws.phim_hr_step_start,
            ws.Xfe_bulk_hr_step_start,
        ),
    )
    telescope_domain!(state, coords_ref, cfg, ws)
    return nothing
end

"""
Return whether the step requires updating the 1-cell-dilated `rock_halo_p` P-node mask.

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Bool`: `true` when `stokes_skip_active` is enabled or `dxymax_air` exceeds `dxymax`.
"""
@inline function _need_rock_halo_mask(cfg::SimulationConfig)::Bool
    return cfg.solver.stokes_skip_active ||
           _effective_dxymax_air(cfg.time) > cfg.time.dxymax
end

"""
Stop before step 1 when `simulation_loop` cannot run the configuration.

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `nothing`

# Throws
- `ErrorException`: If `mpi.enable` is on.
- `ArgumentError`: From `check_surface_heat_loss`, if the run cannot lose heat.
"""
function _check_run_allowed(cfg::SimulationConfig)::Nothing
    cfg.mpi.enable &&
        error("Distributed execution of simulation_loop is not available in this release.")
    return check_surface_heat_loss(cfg)
end

"""
Warn when a rock marker is above `thermodynamics.tmsolidphase` in a run without melting.

$(SIGNATURES)

Such rock takes up no heat of melting and keeps the viscosity of solid rock, so it gets hotter
and stiffer than rock that melts.

# Arguments
- `state`: State at the start of the run or at the end of a step.
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Bool`: Whether the warning was written. A run writes it once.
"""
function _warn_unmelted_hot_rock(state::SimulationState, cfg::SimulationConfig)::Bool
    core = state.markers.core
    T_solidus = cfg.thermodynamics.tmsolidphase
    hottest = maximum((T for (T, tm) in zip(core.tkm, core.tm) if tm < 3); init=0.0)
    hottest > T_solidus || return false
    @warn "Rock reached $(round(hottest; digits=1)) K in step $(state.timestep), above the solidus \
          of $T_solidus K. With melting.active = false it takes up no heat of melting and stays \
          as stiff as solid rock. Set melting.active = true to let rock melt."
    return true
end

"""
Write the messages about the laws of melt before the first step of a run.

$(SIGNATURES)

# Arguments
- `state`: State at the start of the run.
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Bool`: Whether the check for hot rock without melting is over: melting is on, or the rock is
  above the solidus at the start and `_warn_unmelted_hot_rock` has said so.
"""
function _write_start_messages(state::SimulationState, cfg::SimulationConfig)::Bool
    if cfg.magma_transport.compaction_active
        @warn "Melt flow and eruption use compaction pressure with the wrong sign. \
              Start a new run with magma_transport.compaction_active = false \
              and magma_transport.eruption_active = false."
    end
    cfg.melting.active || return _warn_unmelted_hot_rock(state, cfg)
    if !cfg.melting.soft_turbulence
        @info "melting.soft_turbulence = false: magma does not convect below the grid scale, \
              so molten bodies can get too hot. Set it to true for this heat loss."
    end
    return true
end

"""
Advance the simulation with the configuration `cfg`.

Load a file such as `configs/default.toml` with `load_config` or change the surface settings of
`default_config()`. With no argument the loop stops because all heat sinks are off.

$(SIGNATURES)

# Operator-Splitting Sequence
1. Ambient & Accretion (`prepare_step_ambient!`, `accrete!`)
2. Radiogenic Heating (`radiogenic_heating!`, `update_pyrolysis!`)
3. Marker Mapping & Gravity (`interpolate_markers_to_grid!`, `solve_gravity!`, `apply_surface_radiation!`)
4. Hydration Reactions (`perform_thermochemical_reaction!`, outer iteration)
5. Hydro-Mechanical Stokes-Darcy (`assemble_hydromechanical_lse!`, outer iteration)
6. Thermal & Segregation (`solve_thermal_energy!`, calling `apply_metal_segregation!` and `apply_silicate_melt_segregation!`, outer iteration)
7. Marker Stress & Diffusion (`diffuse_and_update_markers!`)
8. Fluid Venting & Atmosphere (`vent_and_degas!`, `advance_marker_thermo_porosity_venting!`, `evolve_atmosphere!`)
9. Marker Advection & Doubling (`advect_markers!`, `replenish!`, `telescope_domain!`)
10. Diagnostics & Output (`advance_step_diagnostics!`, time advance `timesum += dt`)

# Timestep Retries
- Plastic convergence failure: restores step snapshot, sets `dt = min(dt/2, dt_next)`, and restarts from Stage 1 (aborts after `cfg.solver.max_dt_reductions`).
- Accretion timestep resync: when active accretion converts mass (`dM_trial_step > 0`) and `dt` shrinks during the step, restores the snapshot and re-solves at the reduced `dt` (up to 3 resync passes).

# Details
- `output_path`: Absolute path where to save simulation output files
- `restart_from`: Optional path to checkpoint JLD2 file to resume from
- `force_restart_config`: Allow configuration override on restart (not of `grid.*`,
  `geometry.*` or `porosity.model`)

# Returns
- `SimulationState`: Complete simulation state container

# Throws
- `ArgumentError`: If the run cannot lose heat and is not a closed box on purpose
  (see `check_surface_heat_loss`)
"""
function simulation_loop(
    cfg::SimulationConfig=default_config();
    output_path::String=cfg.output.output_dir,
    restart_from::AbstractString=cfg.output.restart_from,
    force_restart_config::Bool=false,
)
    _check_run_allowed(cfg)

    (state, coords, ws, telemetry_io, start_step_val) = init_simulation(
        cfg;
        output_path=output_path,
        restart_from=restart_from,
        force_restart_config=force_restart_config,
    )
    coords_ref = Ref(coords)
    snapshot = snapshot_step_state(state, coords_ref[], ws)
    (dt_reduced_by_maxDT, state.dt) = _load_restart_dt_state(restart_from, state.dt)
    dt_step_target = state.dt
    dt_next = state.dt
    dt_longest = cfg.time.dt_longest * cfg.time.yearlength

    p = Progress(
        cfg.time.n_steps;
        showspeed=true,
        dt=0.5,
        barglyphs=BarGlyphs('|', '█', ['▁', '▂', '▃', '▄', '▅', '▆', '▇'], ' ', '|'),
        barlen=10,
    )

    try
        hot_check_done = _write_start_messages(state, cfg)
        for timestep in start_step_val:cfg.time.n_steps
            state.timestep = timestep
            @timeit state.timer "step" begin
                timestep_begin = Dates.now()
                num_dt_reductions = 0
                accretion_resync_count = 0
                dt_aphimax_step_max = 0.0
                n_flips_last = 0
                n_flips_step_total = 0

                dt_step_target = _prepare_trial_step_and_snapshot!(
                    snapshot,
                    state,
                    coords_ref,
                    cfg,
                    ws;
                    dt_reduced_by_maxDT=dt_reduced_by_maxDT,
                    dt_longest=dt_longest,
                )
                dt_reduced_by_maxDT = false

                while true
                    state.dt = dt_step_target
                    dt_step_initial = state.dt
                    dM_trial_step = if cfg.accretion.active
                        _compute_accretion_step_increments(
                            state.timesum,
                            dt_step_initial,
                            state.accumulators.rplanet,
                            state.accumulators.M_planet_val,
                            cfg.accretion,
                            cfg.disk;
                            yearlength=cfg.time.yearlength,
                        )[1]
                    else
                        0.0
                    end

                    # Stage 1: Ambient & Accretion
                    prepare_step_ambient!(state, coords_ref[], cfg, ws)
                    accrete!(state, coords_ref[], cfg)

                    # Stage 2: Radiogenic Heating
                    radiogenic_heating!(state, coords_ref[], cfg)
                    snapshot_radiogenic_step_start!(ws, state, cfg)
                    DHP_pyro = update_pyrolysis!(state, coords_ref[], cfg)

                    # Stage 3: Marker Mapping & Gravity
                    interpolate_markers_to_grid!(
                        state,
                        coords_ref[],
                        cfg;
                        p2m_workspace=ws.p2m,
                        thread_buffers=ws.thread_buffers,
                        interp_arrays=ws.interp_arrays,
                        rock_sums=ws.rock_sums,
                        rock_p_raw=_need_rock_halo_mask(cfg) ? ws.rock_p_raw : nothing,
                        rock_halo_p=_need_rock_halo_mask(cfg) ? ws.rock_halo_p : nothing,
                    )
                    solve_gravity!(
                        state, coords_ref[], cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP
                    )
                    apply_surface_radiation!(state, coords_ref[], cfg)

                    # Snapshot inventories and pressures at step start for outer iterations
                    snapshot_step_start_inventories!(ws, state, cfg)
                    update_step_start_pressures!(state)

                    # Stages 4, 5, 6: Outer iteration loop (Hydration, Stokes-Darcy, Thermal)
                    res = solve_thermomechanical_iterations!(
                        state,
                        coords_ref[],
                        cfg,
                        ws;
                        DHP_pyro=DHP_pyro,
                        dt_step_initial=dt_step_initial,
                        will_save_snapshot=_will_save_snapshot_this_step(
                            timestep,
                            cfg;
                            t_start=state.timesum,
                            t_end=state.timesum + dt_step_initial,
                        ),
                    )
                    dt_next = res.dt_next
                    dt_reduced_by_maxDT = dt_reduced_by_maxDT || res.dt_reduced_by_maxDT
                    dt_aphimax_step_max = res.dt_aphimax_step_max
                    n_flips_last = res.n_flips_last
                    n_flips_step_total = res.n_flips_step_total

                    # Check plastic or thermochemical convergence for retry
                    if !res.plastic_converged || !res.thermochemical_converged
                        num_dt_reductions += 1
                        if num_dt_reductions > cfg.solver.max_dt_reductions
                            _throw_outer_convergence_failure(
                                timestep, res, state.dt, cfg.solver.max_dt_reductions
                            )
                        end
                        restore_step_state!(state, coords_ref, ws, snapshot)
                        accretion_resync_count = 0
                        dt_reduced_by_maxDT = false
                        state.dt = dt_step_target = min(dt_step_target / 2.0, dt_next)
                        continue
                    end

                    if dM_trial_step > 0.0 && state.dt < dt_step_initial * (1.0 - 1.0e-6)
                        if accretion_resync_count < 3
                            dt_step_target = state.dt
                            restore_step_state!(state, coords_ref, ws, snapshot)
                            accretion_resync_count += 1
                            continue
                        end
                    end

                    break # Plastic iterations converged
                end

                reconcile_accretion_timestep!(
                    state, snapshot, cfg; phi_before_melt=ws.phim_step_start
                )

                # Stage 7: Marker Stress & Diffusion
                diffuse_and_update_markers!(state, coords_ref[], cfg, ws)

                # Stage 8: Fluid Venting & Atmosphere
                vent_res = vent_and_degas!(
                    state,
                    coords_ref[],
                    cfg;
                    Fm_step_start=ws.Fm_step_start,
                    phi_before_melt=ws.phim_step_start,
                )
                evolve_atmosphere!(state, coords_ref[], cfg; vent_degas_result=vent_res)

                # Stage 9: Marker Advection & Doubling
                advect_markers!(
                    state,
                    coords_ref[],
                    cfg;
                    XWSSUM=ws.interp_arrays[32],
                    WTPSUM=ws.interp_arrays[33],
                )
                _replenish_and_telescope_step!(state, coords_ref, cfg, ws, random_markers)

                hot_check_done = hot_check_done || _warn_unmelted_hot_rock(state, cfg)
                # Time progression
                t_start, state.timesum = state.timesum, state.timesum + state.dt

                # Stage 10: Diagnostics & Output
                advance_step_diagnostics!(
                    state,
                    coords_ref[],
                    cfg,
                    ws;
                    output_path=output_path,
                    telemetry_io=telemetry_io,
                    dt_aphimax_step_max=dt_aphimax_step_max,
                    n_flips_last=n_flips_last,
                    n_flips_step_total=n_flips_step_total,
                    dt_reduced_by_maxDT=dt_reduced_by_maxDT,
                    dt_next=dt_next,
                    timestep_begin=timestep_begin,
                    progress_bar=p,
                    t_start=t_start,
                )

                if dt_reduced_by_maxDT
                    state.dt = dt_next
                end
            end

            _is_last_step(timestep, state.timesum, cfg) && break
        end
    finally
        _finalize_simulation_loop!(ws, telemetry_io)
    end

    return state
end

"""
Release direct-solver caches and close the telemetry stream at the end of `simulation_loop`.
Log the solve counts and residual maxima if UMFPACK checked a solution.

$(SIGNATURES)

# Arguments
- `ws`: Simulation workspaces (`SimulationWorkspaces`).
- `telemetry_io`: Open telemetry IO stream or `nothing`.

# Returns
- `nothing`
"""
function _finalize_simulation_loop!(ws::SimulationWorkspaces, telemetry_io)::Nothing
    _release_direct_solver_cache!(ws.hydromech_cache)
    ws.hydromech_cache = nothing
    _release_direct_solver_cache!(ws.thermal_cache)
    ws.thermal_cache = nothing
    telemetry_io !== nothing && close(telemetry_io)
    stats = ws.umfpack
    if stats.solves > 0
        @info "UMFPACK solves=$(stats.solves) corrected=$(stats.corrected) refused=$(stats.refused) max_before=$(stats.max_before) max_after=$(stats.max_after)"
    end
    return nothing
end

"""
Run the simulation from a TOML file such as `configs/default.toml`.
An output directory alone leaves all heat sinks off and the loop stops.

$(SIGNATURES)

# Arguments
- `path_or_dir`: Path to the TOML configuration file.
- `output_path`: Optional output path override.
"""
function simulation_loop(path_or_dir::String; output_path::String="")
    if endswith(path_or_dir, ".toml")
        cfg = load_config(path_or_dir)
        actual_output = isempty(output_path) ? cfg.output.output_dir : output_path
        return simulation_loop(cfg; output_path=actual_output)
    else
        actual_output = isempty(output_path) ? path_or_dir : output_path
        return simulation_loop(default_config(); output_path=actual_output)
    end
end
