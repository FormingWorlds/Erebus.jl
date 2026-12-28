# Simulation initialization and domain setup step

"""
Unpack core marker array references from CoreGroup.

$(SIGNATURES)
"""
function _unpack_core_arrays(core::CoreGroup)
    return (
        core.xm,
        core.ym,
        core.w3d_m,
        core.tm,
        core.tkm,
        core.phim,
        core.phinewm,
        core.pfm0,
        core.XWsolidm,
        core.XWsolidm0,
        core.Fm,
        core.etavpm,
        core.sxxm,
        core.sxym,
        core.inv_gggtotalm,
        core.fricttotalm,
        core.cohestotalm,
        core.tenstotalm,
        core.rhototalm,
        core.rhocptotalm,
        core.etatotalm,
        core.hrtotalm,
        core.ktotalm,
        core.tkm_rhocptotalm,
        core.etafluidcur_inv_kphim,
        core.rhofluidcur,
        core.alphasolidcur,
        core.alphafluidcur,
    )
end

"""
Extract optional marker group arrays from MarkerArrays container.

$(SIGNATURES)
"""
function _extract_optional_marker_arrays(
    markers::MarkerArrays, cfg::SimulationConfig, marknum::Int, magma_active_val::Bool
)
    metal = haskey(markers.groups, :metal) ? markers.groups.metal : nothing
    volatiles = haskey(markers.groups, :volatiles) ? markers.groups.volatiles : nothing
    phase = haskey(markers.groups, :phase) ? markers.groups.phase : nothing
    accretion = haskey(markers.groups, :accretion) ? markers.groups.accretion : nothing

    Xfem = metal !== nothing ? metal.Xfem : nothing
    Xfem0 = metal !== nothing ? metal.Xfem0 : nothing
    Xfe_bulk = metal !== nothing ? metal.Xfe_bulk : nothing
    Xfe_bulk_step_start = Xfe_bulk !== nothing ? zeros(Float64, marknum) : nothing
    Xfem_step_start = Xfem !== nothing ? zeros(Float64, marknum) : nothing

    F_extract_m = if volatiles !== nothing
        volatiles.F_extract_m
    else
        (magma_active_val ? setup_marker_magma_properties(marknum)[1] : nothing)
    end
    F_extract_m_step_start = F_extract_m !== nothing ? zeros(Float64, marknum) : nothing
    Fm_step_start = magma_active_val ? zeros(Float64, marknum) : nothing

    XH2Om = volatiles !== nothing ? volatiles.XH2Om : nothing
    XCm = volatiles !== nothing ? volatiles.XCm : nothing
    XNm = volatiles !== nothing ? volatiles.XNm : nothing
    XSm = volatiles !== nothing ? volatiles.XSm : nothing
    X_graphite_m = volatiles !== nothing ? volatiles.X_graphite_m : nothing

    has_metal_part = metal !== nothing && tracks_metal_volatiles(cfg)
    Xfe_H_m = has_metal_part ? metal.Xfe_H_m : nothing
    Xfe_C_m = has_metal_part ? metal.Xfe_C_m : nothing
    Xfe_N_m = has_metal_part ? metal.Xfe_N_m : nothing
    Xfe_S_m = has_metal_part ? metal.Xfe_S_m : nothing
    Xfe_H_m_step_start = Xfe_H_m !== nothing ? zeros(Float64, marknum) : nothing
    Xfe_C_m_step_start = Xfe_C_m !== nothing ? zeros(Float64, marknum) : nothing
    Xfe_N_m_step_start = Xfe_N_m !== nothing ? zeros(Float64, marknum) : nothing
    Xfe_S_m_step_start = Xfe_S_m !== nothing ? zeros(Float64, marknum) : nothing

    Xmin_troilite_m = phase !== nothing ? phase.Xmin_troilite_m : nothing
    Xmin_schreibersite_m = phase !== nothing ? phase.Xmin_schreibersite_m : nothing
    Xmin_cohenite_m = phase !== nothing ? phase.Xmin_cohenite_m : nothing
    Xmin_graphite_m = phase !== nothing ? phase.Xmin_graphite_m : nothing
    Xmin_nitride_m = phase !== nothing ? phase.Xmin_nitride_m : nothing
    Xmin_metal_matrix_m = phase !== nothing ? phase.Xmin_metal_matrix_m : nothing

    t_accreted = accretion !== nothing ? accretion.t_accreted : nothing
    hcnspo_props = haskey(markers.groups, :hcnspo) ? markers.groups.hcnspo : nothing
    redox_props = haskey(markers.groups, :redox) ? markers.groups.redox : nothing
    porosity_props = haskey(markers.groups, :porosity) ? markers.groups.porosity : nothing
    hydrothermal_props =
        haskey(markers.groups, :hydrothermal) ? markers.groups.hydrothermal : nothing
    water_rock_props =
        haskey(markers.groups, :water_rock) ? markers.groups.water_rock : nothing
    hydration_props = get(markers.groups, :hydration_history, nothing)

    return (;
        Xfem,
        Xfem0,
        Xfe_bulk,
        Xfe_bulk_step_start,
        Xfem_step_start,
        F_extract_m,
        F_extract_m_step_start,
        Fm_step_start,
        XH2Om,
        XCm,
        XNm,
        XSm,
        X_graphite_m,
        Xfe_H_m,
        Xfe_C_m,
        Xfe_N_m,
        Xfe_S_m,
        Xfe_H_m_step_start,
        Xfe_C_m_step_start,
        Xfe_N_m_step_start,
        Xfe_S_m_step_start,
        Xmin_troilite_m,
        Xmin_schreibersite_m,
        Xmin_cohenite_m,
        Xmin_graphite_m,
        Xmin_nitride_m,
        Xmin_metal_matrix_m,
        t_accreted,
        hcnspo_props,
        redox_props,
        porosity_props,
        hydrothermal_props,
        water_rock_props,
        hydration_props,
    )
end

"""
Set up simulation output path and grid coordinates.

$(SIGNATURES)
"""
function setup_simulation_grid_and_coords(cfg::SimulationConfig; output_path::String)
    formatted_path = endswith(output_path, "/") ? output_path : output_path * "/"
    isdir(formatted_path) || mkpath(formatted_path)
    coords = GridCoordinates(cfg.grid)
    return coords, formatted_path
end

"""
Set up or restore simulation state, markers, and grid arrays.

$(SIGNATURES)
"""
function setup_simulation_markers_and_state(
    cfg::SimulationConfig,
    coords::GridCoordinates;
    output_path::String,
    restart_from::AbstractString,
    force_restart_config::Bool,
)
    timestep, dt, timesum, marknum, hrsolidm, hrfluidm, YERRNOD = setup_dynamic_simulation_parameters(
        cfg; coords=coords
    )

    rplanet_val = cfg.accretion.active ? cfg.accretion.R_initial : cfg.geometry.rplanet
    rcrust_val = if cfg.accretion.active
        min(cfg.geometry.rcrust, cfg.accretion.R_initial)
    else
        cfg.geometry.rcrust
    end
    M_planet_val = if cfg.accretion.active
        cfg.accretion.M_initial
    elseif cfg.escape.active
        cfg.escape.M_planet
    else
        (4.0 / 3.0 * pi * (rplanet_val^3) * cfg.accretion.rho_bulk)
    end
    xcenter_val = cfg.geometry.xcenter
    ycenter_val = cfg.geometry.ycenter

    rng = MersenneTwister(cfg.solver.seed)
    timer = TimerOutput()
    transfer_log = TransferRecord[]

    atm_state = if cfg.atmosphere.active
        AtmosphereState(
            Dict{Symbol,Float64}(sp => 0.0 for sp in cfg.escape.species_list),
            Dict{Symbol,Float64}(sp => 0.0 for sp in cfg.escape.species_list),
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        )
    else
        nothing
    end

    is_restart = !isempty(restart_from)
    start_step_val = cfg.time.start_step
    coords_actual = coords

    if is_restart
        (ckpt_state, ckpt_coords, cfg_saved) = load_simulation_state(
            restart_from; force_restart_config=force_restart_config, current_cfg=cfg
        )
        coords_actual = ckpt_coords
        grids = copy(ckpt_state.grids)
        markers = copy(ckpt_state.markers)
        accumulators = copy(ckpt_state.accumulators)
        transfers = copy(ckpt_state.transfers)
        atm_state = ckpt_state.atm !== nothing ? copy(ckpt_state.atm) : atm_state
        rng = copy(ckpt_state.rng)
        timer = copy(ckpt_state.timer)
        start_step_val = ckpt_state.timestep + 1
        dt = ckpt_state.dt
        timesum = ckpt_state.timesum

        state = SimulationState(
            grids,
            markers,
            accumulators,
            transfers,
            atm_state,
            rng,
            timer,
            ckpt_state.timestep,
            dt,
            timesum,
        )
        @info "Resumed simulation from checkpoint: $restart_from at timestep $(start_step_val - 1)"
    else
        (ETA, ETA0, GGG, EXY, SXY, SXY0, wyx, COH, TEN, FRI, YNY, RHOX, RHOFX, KX, PHIX, vx, vxf, RX, qxD, gx, RHOY, RHOFY, KY, PHIY, vy, vyf, RY, qyD, gy, RHO, RHOCP, ALPHA, ALPHAF, HR, HA, HS, ETAP, GGGP, EXX, SXX, SXX0, tk1, tk2, DT, DT0, vxp, vyp, vxpf, vypf, pr, pf, ps, pr0, pf0, ps0, ETAPHI, BETAPHI, PHI, APHI, FI, DMP, DHP, XWS) = setup_staggered_grid_properties(
            coords; rng=rng
        )

        (ETA5, ETA00, YNY5, YNY00, YNY_inv_ETA, DSXY, DSY, EII, SII, DSXX, tk0) = setup_staggered_grid_properties_helpers(
            coords; rng=rng
        )

        Q_metric =
            cfg.geometry.spherical_metric ? zeros(Float64, coords.Ny1, coords.Nx1) : nothing
        DQPF = zeros(Float64, coords.Ny1, coords.Nx1)
        DQPFSUM = zeros(Float64, coords.Ny1, coords.Nx1)
        S_vent_grid = zeros(Float64, coords.Ny1, coords.Nx1)
        Q_lat_grid = zeros(Float64, coords.Ny1, coords.Nx1)
        Q_seg_grid = zeros(Float64, coords.Ny1, coords.Nx1)
        Q_fluid_grid = zeros(Float64, coords.Ny1, coords.Nx1)
        fixed_tk = if cfg.thermodynamics.surface_temperature === :fixed
            zeros(Bool, coords.Ny1, coords.Nx1)
        else
            nothing
        end

        grids = GridArrays(
            ETA,
            ETA0,
            GGG,
            EXY,
            SXY,
            SXY0,
            wyx,
            COH,
            TEN,
            FRI,
            YNY,
            RHOX,
            RHOFX,
            KX,
            PHIX,
            vx,
            vxf,
            RX,
            qxD,
            gx,
            RHOY,
            RHOFY,
            KY,
            PHIY,
            vy,
            vyf,
            RY,
            qyD,
            gy,
            RHO,
            RHOCP,
            ALPHA,
            ALPHAF,
            HR,
            HA,
            HS,
            ETAP,
            GGGP,
            EXX,
            SXX,
            SXX0,
            tk1,
            tk2,
            DT,
            DT0,
            vxp,
            vyp,
            vxpf,
            vypf,
            pr,
            pf,
            ps,
            pr0,
            pf0,
            ps0,
            ETAPHI,
            BETAPHI,
            PHI,
            APHI,
            FI,
            DMP,
            DHP,
            XWS,
            ETA5,
            ETA00,
            YNY5,
            YNY00,
            YNY_inv_ETA,
            DSXY,
            DSY,
            EII,
            SII,
            DSXX,
            zeros(Float64, coords.Ny1, coords.Nx1),
            zeros(Float64, coords.Ny1, coords.Nx1),
            zeros(Float64, coords.Ny1, coords.Nx1),
            tk0,
            DQPF,
            DQPFSUM,
            S_vent_grid,
            Q_lat_grid,
            Q_seg_grid,
            Q_fluid_grid,
            Q_metric,
            fixed_tk,
        )

        markers = init_marker_arrays(marknum, cfg, coords; rng=rng, initial_time=timesum)
        core = markers.core
        (; Xfem, Xfem0, Xfe_bulk, Xfe_bulk_step_start, Xfem_step_start, F_extract_m, F_extract_m_step_start, Fm_step_start, XH2Om, XCm, XNm, XSm, X_graphite_m, Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m, Xmin_troilite_m, Xmin_schreibersite_m, Xmin_cohenite_m, Xmin_graphite_m, Xmin_nitride_m, Xmin_metal_matrix_m, t_accreted, hcnspo_props, redox_props) = _extract_optional_marker_arrays(
            markers, cfg, marknum, cfg.magma_transport.active
        )

        define_markers!(
            markers;
            coords=coords,
            xcenter_val=xcenter_val,
            ycenter_val=ycenter_val,
            rplanet_val=rplanet_val,
            rcrust_val=rcrust_val,
            XWsolidm_init_val=cfg.materials.XWsolidm_init,
            phim0_val=cfg.thermodynamics.phim0,
            Xfe_bulk_val=start_rock(cfg).share,
            T_eutectic_val=cfg.coreformation.T_eutectic,
            dT_metal_val=cfg.coreformation.dT_metal,
            tkm0_val=cfg.materials.tkm0,
            gggsolidm_val=cfg.materials.gggsolidm,
            frictsolidm_val=cfg.materials.frictsolidm,
            cohessolidm_val=cfg.materials.cohessolidm,
            tenssolidm_val=cfg.materials.tenssolidm,
            rhosolidm_val=cfg.materials.rhosolidm,
            rhofluidm_val=cfg.materials.rhofluidm,
            etasolidm_val=cfg.materials.etasolidm,
            rhocpsolidm_val=cfg.materials.rhocpsolidm,
            alphasolidm_val=cfg.materials.alphasolidm,
            alphafluidm_val=cfg.materials.alphafluidm,
            ksolidm_val=cfg.materials.ksolidm,
            start_hrsolidm_val=hrsolidm,
            phimin_val=cfg.poroelasticity.phimin,
            phimax_val=cfg.poroelasticity.phimax,
            randomize_composition=cfg.solver.randomize_composition,
            rng=rng,
        )

        core.XWsolidm .= core.XWsolidm0
        core.phinewm .= core.phim
        _fill_rock_mix!(markers, cfg)
        _init_fresh_hcnspo_markers!(hcnspo_props, core.tm, marknum, cfg)
        _init_hydrostatic_marker_pressure!(
            core,
            cfg,
            marknum,
            xcenter_val,
            ycenter_val,
            rplanet_val;
            Xfe_bulk=marker_metal_share(markers),
        )
        _init_fresh_redox_markers!(markers, cfg)
        init_dry_porosity_markers!(markers, cfg, xcenter_val, ycenter_val)
        fill_rock_amounts!(
            core,
            coords;
            spherical_flow=cfg.geometry.spherical_flow,
            xcenter=xcenter_val,
            ycenter=ycenter_val,
            Xfe_bulk=marker_metal_share(markers),
        )

        M_atm_species =
            if cfg.escape.multi_species || cfg.atmosphere.active || cfg.escape.active
                Dict{Symbol,Float64}(sp => 0.0 for sp in cfg.escape.species_list)
            else
                nothing
            end
        M_escaped_species =
            if cfg.escape.multi_species || cfg.atmosphere.active || cfg.escape.active
                Dict{Symbol,Float64}(sp => 0.0 for sp in cfg.escape.species_list)
            else
                nothing
            end

        accumulators = SimulationAccumulators(
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            Float64(cfg.disk.p_amb_disk),
            Float64(rplanet_val),
            0.0,
            0,
            0.0,
            Float64(M_planet_val),
            Float64(xcenter_val),
            Float64(ycenter_val),
            0.0,
            M_atm_species,
            M_escaped_species,
            nothing,
            nothing,
            zero_fixed_surface_counts(),
            0,
            zero_water_budget(),
        )

        state = SimulationState(
            grids,
            markers,
            accumulators,
            transfer_log,
            atm_state,
            rng,
            timer,
            0,
            dt,
            timesum,
        )

        if cfg.output.mode != :telemetry && cfg.output.savematstep > 0
            save_state(output_path, state, coords, cfg)
        end
    end

    return state, coords_actual, start_step_val, is_restart
end

"""
Allocate workspace memory containers for simulation solvers.

$(SIGNATURES)
"""
function setup_simulation_workspaces(
    cfg::SimulationConfig, coords::GridCoordinates, marknum::Int
)
    darcy_elim_val = cfg.solver.darcy_elimination
    dof_per_node_val = darcy_elim_val ? 4 : 6
    R, S = setup_hydromechanical_lse(coords; dof_per_node=dof_per_node_val)
    hydromech = HydromechanicalLSEWorkspace(coords; dof_per_node=dof_per_node_val)

    RT, ST = setup_thermal_lse(coords)
    thermal = ThermalLSEWorkspace(coords)

    RP, SP = setup_gravitational_lse(coords)
    F_grav = if cfg.geometry.gravity_mode === :poisson2d
        LP = assemble_gravitational_lse!(zeros(coords.Ny1, coords.Nx1), RP; coords=coords)
        lu(LP.cscmatrix)
    else
        nothing
    end

    coreformation_active_val =
        cfg.coreformation.percolation_active ||
        cfg.coreformation.settling_active ||
        cfg.metal_partition.active
    metal_segregation = if coreformation_active_val
        MetalSegregationWorkspace(
            coords.Ny,
            coords.Nx;
            track_volatiles=tracks_metal_volatiles(cfg) ||
                            _sil_volatiles_tracked(cfg) ||
                            cfg.redox.active,
        )
    else
        nothing
    end

    magma_segregation = if cfg.magma_transport.active
        MagmaSegregationWorkspace(coords.Ny, coords.Nx)
    else
        nothing
    end

    use_tiled_p2m = cfg.solver.p2m_mode == :tiled
    p2m = use_tiled_p2m ? P2MTiledWorkspace(coords, marknum, cfg.solver.tile_size) : nothing

    thread_buffers = if (!use_tiled_p2m && Threads.nthreads() > 1)
        allocate_thread_interpolation_buffers(16, coords)
    else
        nothing
    end

    interp_arrays = setup_interpolated_properties(coords)
    mdis, mnum = setup_marker_geometry_helpers(coords)
    # 1 entry per plastic pass and 1 for the confirming pass of a joint solve
    YERRNOD = zeros(Float64, cfg.solver.max_plastic_iterations + 1)
    fractured_cells = zeros(Bool, coords.Ny, coords.Nx)
    fractured_cells_prev = zeros(Bool, coords.Ny, coords.Nx)

    has_hr = cfg.thermodynamics.hr_al || cfg.thermodynamics.hr_fe
    has_metal = coreformation_active_val || cfg.redox.active
    has_metal_part = tracks_metal_volatiles(cfg)
    magma_on = cfg.magma_transport.active
    vols_step_start_on =
        (coreformation_active_val || magma_on) && _sil_volatiles_tracked(cfg)
    redox_on = cfg.redox.active
    alloc_if(cond::Bool) = cond ? zeros(Float64, marknum) : nothing

    return SimulationWorkspaces(
        hydromech,
        thermal,
        metal_segregation,
        magma_segregation,
        p2m,
        thread_buffers,
        interp_arrays,
        nothing,
        nothing,
        R,
        S,
        RT,
        ST,
        RP,
        SP,
        F_grav,
        mdis,
        mnum,
        YERRNOD,
        fractured_cells,
        fractured_cells_prev,
        alloc_if(has_metal),
        alloc_if(has_metal),
        alloc_if(magma_on),
        alloc_if(magma_on),
        alloc_if(has_metal_part),
        alloc_if(has_metal_part),
        alloc_if(has_metal_part),
        alloc_if(has_metal_part),
        alloc_if(vols_step_start_on),
        alloc_if(vols_step_start_on),
        alloc_if(vols_step_start_on),
        alloc_if(vols_step_start_on),
        alloc_if(vols_step_start_on),
        alloc_if(redox_on),
        alloc_if(magma_on),
        alloc_if(redox_on),
        alloc_if(redox_on),
        alloc_if(redox_on),
        alloc_if(redox_on),
        alloc_if(has_hr),
        alloc_if(has_hr && (has_metal || cfg.thermodynamics.hr_fe)),
        alloc_if(has_hr && (has_metal || cfg.thermodynamics.hr_fe)),
        alloc_if(has_hr && (has_metal || cfg.thermodynamics.hr_fe)),
        alloc_if(redox_on && cfg.thermodynamics.hr_fe && has_rock_mix(cfg)),
        alloc_if(redox_on && cfg.thermodynamics.hr_fe && has_rock_mix(cfg)),
        -1,
        PlasticCycleTracker(),
        AndersonHistory(0, 0),
        AdaptiveRelaxationState(0),
        if cfg.thermodynamics.surface_temperature === :fixed
            allocate_rock_thermal_sums(coords)
        else
            nothing
        end,
        zeros(Bool, coords.Ny1, coords.Nx1),
        zeros(Bool, coords.Ny1, coords.Nx1),
        StokesSkipWorkspace(coords),
        JointSolveWorkspace(),
        RockBeforeExchange(),
    )
end

"""
Validate direct solver availability and emit `:auto` selection log during `init_simulation`.
"""
function _check_init_direct_solver(cfg::SimulationConfig)::Nothing
    _validate_direct_solver_fields(cfg.solver)
    cfg.solver.hydromech_solver === :direct || return nothing
    if cfg.solver.direct_solver === :mkl_pardiso && !_mkl_pardiso_available()
        throw(
            ArgumentError(
                "solver.direct_solver = :mkl_pardiso requires MKL_jll to be loaded and available on this platform (run `using MKL_jll` on 64-bit x86_64 Linux, or set solver.direct_solver = :auto or :umfpack)",
            ),
        )
    elseif cfg.solver.direct_solver === :auto
        resolved_ds = _resolve_direct_solver(cfg.solver)
        nt_ds = if resolved_ds === :mkl_pardiso
            if cfg.solver.pardiso_nthreads > 0
                cfg.solver.pardiso_nthreads
            else
                Threads.nthreads()
            end
        else
            1
        end
        @info "solver.direct_solver = :auto resolved to :$resolved_ds (threads = $nt_ds)"
    end
    return nothing
end

"""
Stop a run that asks for boiling of pore water, which the heat and flow solve does not have.

# Arguments
- `cfg`: simulation configuration.

# Returns
- `nothing`

# Throws
- `ArgumentError`: `boiling.mode` is not `:off`, or `reaction.delta_H_liquid` is given.
"""
function _check_boiling_available(cfg::SimulationConfig)::Nothing
    cfg.boiling.mode === :off && isnan(cfg.reaction.delta_H_liquid) && return nothing
    return throw(
        ArgumentError(
            "the heat and flow solve does not boil pore water: a run needs boiling.mode = \"off\" and no reaction.delta_H_liquid",
        ),
    )
end

"""
Initialize simulation state, coordinates, workspaces, and telemetry stream.

$(SIGNATURES)

This function does not check that the body can lose heat; `simulation_loop` does that with
`check_surface_heat_loss`.
"""
function init_simulation(
    cfg::SimulationConfig=default_config();
    output_path::String=cfg.output.output_dir,
    restart_from::AbstractString=cfg.output.restart_from,
    force_restart_config::Bool=false,
)
    if cfg.mpi.enable
        throw(
            ArgumentError(
                "Distributed MPI execution in init_simulation is not supported; set mpi.enable = false",
            ),
        )
    end
    if cfg.solver.hydromech_solver in (:iterative, :matrix_free) && !cfg.solver.experimental
        throw(
            ArgumentError(
                "solver.hydromech_solver = :$(cfg.solver.hydromech_solver) is experimental; set solver.experimental = true to enable",
            ),
        )
    end
    _validate_spherical_flow(cfg)
    _validate_porosity_config(cfg)
    _check_boiling_available(cfg)
    _validate_surface_temperature(cfg)
    _check_init_direct_solver(cfg)
    coords, formatted_output_path = setup_simulation_grid_and_coords(
        cfg; output_path=output_path
    )
    state, coords_actual, start_step_val, is_restart = setup_simulation_markers_and_state(
        cfg,
        coords;
        output_path=formatted_output_path,
        restart_from=restart_from,
        force_restart_config=force_restart_config,
    )
    ws = setup_simulation_workspaces(cfg, coords_actual, length(state.markers))
    is_restart || _remove_body_diagnostics(formatted_output_path, cfg)
    telemetry_io = if (cfg.output.mode in (:telemetry, :both))
        init_telemetry(formatted_output_path, cfg.output.telemetry_file; append=is_restart)
    else
        nothing
    end
    return state, coords_actual, ws, telemetry_io, start_step_val
end

"""
Reconstruct marker arrays from a checkpoint tuple and core group.

# Parameters
- `core`: Core marker properties group.
- `optional_tuple`: NamedTuple containing optional marker field arrays; optional keys
  `porosity_props`, `hydrothermal_props`, `water_rock_props`, and `hydration_props` hold the
  corresponding marker groups (or a `NamedTuple` with `WR_flux_m` for `water_rock_props`).
- `marknum`: Number of markers.

# Returns
- Reconstructed `MarkerArrays` struct.
"""
function _reconstruct_checkpoint_marker_arrays(
    core::CoreGroup, optional_tuple::NamedTuple, marknum::Int
)
    group_pairs = Pair{Symbol,Any}[]
    o = optional_tuple
    if o.Xfem !== nothing
        push!(
            group_pairs,
            :metal => MetalGroup(
                o.Xfem,
                o.Xfem0,
                o.Xfe_bulk,
                o.Xfe_H_m !== nothing ? o.Xfe_H_m : zeros(Float64, marknum),
                o.Xfe_C_m !== nothing ? o.Xfe_C_m : zeros(Float64, marknum),
                o.Xfe_N_m !== nothing ? o.Xfe_N_m : zeros(Float64, marknum),
                o.Xfe_S_m !== nothing ? o.Xfe_S_m : zeros(Float64, marknum),
                get(o, :w_Fe_silicate0_m, zeros(Float64, marknum)),
            ),
        )
    end
    if o.XH2Om !== nothing || o.F_extract_m !== nothing
        push!(
            group_pairs,
            :volatiles => VolatilesGroup(
                o.XH2Om !== nothing ? o.XH2Om : zeros(Float64, marknum),
                o.XCm !== nothing ? o.XCm : zeros(Float64, marknum),
                o.XNm !== nothing ? o.XNm : zeros(Float64, marknum),
                o.XSm !== nothing ? o.XSm : zeros(Float64, marknum),
                o.X_graphite_m !== nothing ? o.X_graphite_m : zeros(Float64, marknum),
                o.F_extract_m !== nothing ? o.F_extract_m : zeros(Float64, marknum),
            ),
        )
    end
    if o.redox_props !== nothing
        rp = o.redox_props
        push!(
            group_pairs,
            :redox => RedoxGroup(
                rp.nFe0_m,
                rp.nFe2_m,
                rp.nFe3_m,
                rp.deltaIW_m,
                rp.nC_graphite_m,
                rp.nCO_m,
                rp.nCO2_m,
                rp.nCH4_m,
            ),
        )
    end
    if o.hcnspo_props !== nothing
        hp = o.hcnspo_props
        push!(
            group_pairs,
            :hcnspo => HcnspoGroup(
                hp.X_ice_H2O_m,
                hp.X_ice_NH3_m,
                hp.X_ice_CO2_m,
                hp.X_ice_CO_m,
                hp.X_ice_CH4_m,
                hp.X_ice_N2_m,
                hp.X_ice_H2S_m,
                hp.X_ice_PH3_m,
                hp.X_refr_C_m,
                hp.X_refr_S_m,
                hp.X_refr_N_m,
                hp.X_refr_P_m,
                hp.X_refr_H_m,
            ),
        )
    end
    if o.Xmin_troilite_m !== nothing
        push!(
            group_pairs,
            :phase => PhaseGroup(
                o.Xmin_troilite_m,
                o.Xmin_schreibersite_m,
                o.Xmin_cohenite_m,
                o.Xmin_graphite_m,
                o.Xmin_nitride_m,
                o.Xmin_metal_matrix_m,
            ),
        )
    end
    if o.t_accreted !== nothing
        push!(group_pairs, :accretion => AccretionGroup(o.t_accreted))
    end
    porosity_props = get(o, :porosity_props, nothing)
    if porosity_props !== nothing
        push!(group_pairs, :porosity => porosity_props)
    end
    hydrothermal_props = get(o, :hydrothermal_props, nothing)
    if hydrothermal_props !== nothing
        push!(group_pairs, :hydrothermal => hydrothermal_props)
    end
    water_rock_props = get(o, :water_rock_props, nothing)
    if water_rock_props !== nothing
        wr_grp = if water_rock_props isa WaterRockGroup
            water_rock_props
        else
            WaterRockGroup(Float64.(water_rock_props.WR_flux_m))
        end
        push!(group_pairs, :water_rock => wr_grp)
    end
    hydration_props = get(o, :hydration_props, nothing)
    hydration_props === nothing || push!(group_pairs, :hydration_history => hydration_props)
    return MarkerArrays(core, NamedTuple(group_pairs))
end

"""
Initialize 3D out-of-plane shell weights and analytical hydrostatic pressure on fresh planetesimal markers.

$(SIGNATURES)

# Arguments
- `core`: Marker core arrays, updated in-place.
- `cfg`: Simulation configuration.
- `marknum`: Number of active markers.
- `xcenter`: Planetesimal x-center coordinate [m].
- `ycenter`: Planetesimal y-center coordinate [m].
- `rplanet`: Planetesimal outer radius [m].
- `Xfe_bulk`: Metal share of the dry solid of the markers [-], or `nothing` without metal.

# Returns
- `nothing`
"""
function _init_hydrostatic_marker_pressure!(
    core::CoreGroup,
    cfg::SimulationConfig,
    marknum::Int,
    xcenter::Float64,
    ycenter::Float64,
    rplanet::Float64;
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    rho_metal = solid_metal_density(cfg)
    p_amb_init = max(Float64(cfg.geometry.psurface), Float64(cfg.disk.p_amb_disk))
    c_grav = cfg.geometry.gravity_mode === :enclosed_mass ? (2.0 / 3.0) : 1.0
    rplanet_sq = rplanet^2
    resize!(core.w3d_m, marknum)
    @inbounds for m in 1:marknum
        core.w3d_m[m] = marker_out_of_plane_length(core.xm[m], core.ym[m], xcenter, ycenter)
        tm_m = core.tm[m]
        if tm_m < 3
            rho_solid = cfg.materials.rhosolidm[tm_m]
            if Xfe_bulk !== nothing
                rho_solid = metal_blended_density(
                    rho_solid, rho_metal, present_metal_share(Xfe_bulk[m], core.XWsolidm[m])
                )
            end
            rho_s = rho_solid * (1.0 - core.phim[m])
            r_sq = (core.xm[m] - xcenter)^2 + (core.ym[m] - ycenter)^2
            core.pfm0[m] =
                p_amb_init + c_grav * pi * G_GRAV * (rho_s^2) * max(0.0, rplanet_sq - r_sq)
        else
            core.pfm0[m] = 0.0
        end
    end
    return nothing
end

"""
    dry_hydrostatic_profile(cfg; nr=4001) -> (r, P)

Hydrostatic pressure of a dry porous body whose porosity follows the cold pressing law.

# Details

Integrates dP/dr = -ρ(r) g(r) inward from P(R_p) = 0, with ρ = ρ_s (1 - φ_0(P)),
φ_0 = min(φ_init, φ_H(P), φ_cap) and compact grain density ρ_s equal to
`materials.rhosolidm[2]` for rock without metal ([`has_metal`](@ref)), or
`(1 - X_fe) materials.rhosolidm[2] + X_fe rho_metal`, with the metal share ``X_{fe}`` of
[`start_rock`](@ref) and the density of [`solid_metal_density`](@ref).
The gravity is
that of the enclosed mass of a sphere (`gravity_mode = :enclosed_mass`) or that of the
2-D Poisson equation ∇²Φ = (8/3) π G ρ of the Stokes solve (`:poisson2d`), which gives
g = (8/3) π G m(r) / r with m(r) = ∫_0^r ρ r' dr' [kg/m], so 2π m(r) is the mass per
unit length of the cylinder of radius r. The density and the pressure are iterated to a
fixed point. Each cell holds the mean density of its 2 nodes, so a uniform density gives
the analytic profile P = (2/3) π G ρ² (R_p² - r²) in both modes.

# Arguments
- `cfg`: simulation configuration (`geometry`, `materials`, `porosity`, `coreformation`).
- `nr`: number of radial nodes from the centre to the surface.

# Returns
- `(r, P)`: radii [m] and pressures [Pa] at the nodes.

# Throws
- `ArgumentError`: `nr < 2`, or `geometry.gravity_mode` not `:enclosed_mass` or
  `:poisson2d`.
- `DomainError`: if metal blending is active and densities or `Xfe_bulk` are out of bounds.
"""
function dry_hydrostatic_profile(cfg::SimulationConfig; nr::Int=4001)
    nr >= 2 || throw(ArgumentError("nr must be >= 2, got $nr"))
    mode = cfg.geometry.gravity_mode
    mode in (:enclosed_mass, :poisson2d) || throw(
        ArgumentError(
            "geometry.gravity_mode must be :enclosed_mass or :poisson2d, got :$mode"
        ),
    )
    pc = cfg.porosity
    metal_on = has_metal(cfg)
    rho_sil = cfg.materials.rhosolidm[2]
    xfe = start_rock(cfg, 2).share
    if metal_on
        (0.0 <= xfe <= 1.0) ||
            throw(DomainError(xfe, "Xfe_bulk must be finite and in [0, 1], got $xfe"))
    end
    rho_s = if metal_on && xfe > 0.0
        metal_blended_density(rho_sil, solid_metal_density(cfg), xfe)
    else
        rho_sil
    end
    w = mode === :enclosed_mass ? 2 : 1
    # 4 pi G for the sphere; (8/3) pi G, the source of the 2-D Poisson gravity solve
    g_coeff = w == 2 ? 4.0 * pi * G_GRAV : (8.0 / 3.0) * pi * G_GRAV
    r = collect(range(0.0, cfg.geometry.rplanet; length=nr))
    rho_of(P) = rho_s * (1.0 - porosity_phi0(P * 1.0e-5, pc.phi_init; phi_cap=pc.phi_cap))
    P = zeros(nr)
    rho = rho_of.(P)
    g = zeros(nr)
    for _ in 1:200
        enclosed = 0.0
        for i in 2:nr
            rho_cell = 0.5 * (rho[i - 1] + rho[i])
            enclosed += rho_cell * (r[i]^(w + 1) - r[i - 1]^(w + 1)) / (w + 1)
            g[i] = g_coeff * enclosed / r[i]^w
        end
        P_new = zeros(nr)
        for i in (nr - 1):-1:1
            P_new[i] =
                P_new[i + 1] +
                0.5 * (r[i + 1] - r[i]) * (rho[i] * g[i] + rho[i + 1] * g[i + 1])
        end
        change = maximum(abs.(P_new .- P))
        P = P_new
        rho = rho_of.(P)
        change <= 1.0e-12 * max(P[1], 1.0) && break
    end
    return r, P
end

"""
Linear interpolation of a radial profile `(r, P)` at radius `rm` [m]; 0 outside `r`.
"""
function _interp_profile(r::AbstractVector, P::AbstractVector, rm::Real)
    rm >= r[end] && return 0.0
    rm <= r[1] && return P[1]
    i = searchsortedlast(r, rm)
    t = (rm - r[i]) / (r[i + 1] - r[i])
    return (1.0 - t) * P[i] + t * P[i + 1]
end

"""
    init_dry_porosity_markers!(markers, cfg, xcenter, ycenter)

Set the dry porosity group of fresh markers for `porosity.model = :henke2012`; does
nothing when the group is absent.

# Details

Rock markers get the water porosity `phim = phinewm = phimin` and the dry porosity
φ_d = φ_0 = min(φ_init, φ_H(P), φ_cap) at the pressure P of `dry_hydrostatic_profile`
(first cold pressing); `phi0 = φ_0`, `tkm_max = tkm` and `dphi_sinter = 0`. Their initial
pressure `pfm0`, the melting pressure of the first step, is `psurface + P`. Sticky-air
markers get φ_d = φ_0 = 0.

# Arguments
- `markers`: marker arrays, updated in place.
- `cfg`: simulation configuration.
- `xcenter`, `ycenter`: centre of the body [m].

# Returns
- `nothing`
"""
function init_dry_porosity_markers!(
    markers::MarkerArrays, cfg::SimulationConfig, xcenter::Real, ycenter::Real
)
    haskey(markers.groups, :porosity) || return nothing
    pg = markers.groups.porosity
    core = markers.core
    pc = cfg.porosity
    r_prof, P_prof = dry_hydrostatic_profile(cfg)
    phimin = cfg.poroelasticity.phimin
    @inbounds for m in eachindex(core.tm)
        pg.dphi_sinter[m] = 0.0
        pg.tkm_max[m] = core.tkm[m]
        if core.tm[m] < 3
            core.phim[m] = phimin
            core.phinewm[m] = phimin
            rm = hypot(core.xm[m] - xcenter, core.ym[m] - ycenter)
            P_pa = _interp_profile(r_prof, P_prof, rm)
            core.pfm0[m] = cfg.geometry.psurface + P_pa
            pg.phi0[m] = porosity_phi0(P_pa * 1.0e-5, pc.phi_init; phi_cap=pc.phi_cap)
        else
            pg.phi0[m] = 0.0
        end
        pg.phi_d[m] = pg.phi0[m]
    end
    return nothing
end
