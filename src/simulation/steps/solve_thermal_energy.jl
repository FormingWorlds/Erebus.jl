"""
    fluid_heat_capacity(cfg::SimulationConfig)

Return the function of temperature that gives the pore fluid heat capacity [J/(m^3 K)] of the
fluid heat term, for the thermal solve and for its time step limit.
"""
function fluid_heat_capacity(cfg::SimulationConfig)
    return T -> compute_rhocpfluidm(
        T,
        marker_property_mode;
        rhocpfluidm=cfg.materials.rhocpfluidm,
        tmfluidphase=cfg.thermodynamics.tmfluidphase,
        rho_ice=cfg.thermodynamics.rho_ice,
    )
end

# Thermal energy equation assembly, solve, and convergence assessment step

"""
Restore step-start magma segregation and volatile arrays and apply silicate melt segregation.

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
marknum : Int
    Number of active markers.

Returns
-------
Nothing
    Mutates marker melt fractions, porosities, volatile inventories, and grid heat sources in place.
"""
function _run_magma_segregation_step!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    marknum::Int,
)
    g = state.grids
    core = state.markers.core
    _sync_step_start_vec!(core.Fm, ws.Fm_step_start)

    exsolve_vols =
        cfg.magma_transport.exsolution_active &&
        cfg.volatiles.active &&
        !cfg.magma_degassing.active

    (exsolve_vols && !cfg.reaction.active) &&
        _sync_step_start_vec!(core.phim, ws.phim_step_start)

    has_vols = haskey(state.markers.groups, :volatiles)
    F_extract_m = nothing
    if has_vols
        vols = state.markers.groups.volatiles
        _sync_step_start_vec!(vols.F_extract_m, ws.F_extract_m_step_start)
        if exsolve_vols
            _sync_step_start_vec!(vols.XH2Om, ws.XH2Om_step_start)
            _sync_step_start_vec!(vols.XCm, ws.XCm_step_start)
            _sync_step_start_vec!(vols.XNm, ws.XNm_step_start)
            _sync_step_start_vec!(vols.XSm, ws.XSm_step_start)
        end
        F_extract_m = vols.F_extract_m
    end

    XH2Om = has_vols ? state.markers.groups.volatiles.XH2Om : nothing
    Xfe_bulk_seg =
        haskey(state.markers.groups, :metal) ? state.markers.groups.metal.Xfe_bulk : nothing

    apply_silicate_melt_segregation!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.Fm,
        marknum,
        state.dt,
        cfg.magma_transport;
        coords=coords,
        xcenter=state.accumulators.xcenter,
        ycenter=state.accumulators.ycenter,
        rplanet=state.accumulators.rplanet,
        gx=g.gx,
        gy=g.gy,
        Q_seg_grid=if (
            cfg.magma_transport.segregation_heating ||
            cfg.magma_transport.sensible_heat_transport
        )
            g.Q_seg_grid
        else
            nothing
        end,
        Q_lat_grid=cfg.magma_transport.latent_crystallization ? g.Q_lat_grid : nothing,
        rho_silicate=cfg.materials.rhosolidm[1],
        rho_melt=cfg.melting.rho_melt,
        rho_fluid=cfg.materials.rhofluidm[2],
        phimax=cfg.poroelasticity.phimax,
        eta_silicate=cfg.materials.etasolidm[1],
        ETA=g.ETA,
        T_solidus_silicate=cfg.melting.T_solidus[1],
        T_liquidus_silicate=cfg.melting.T_liquidus[1],
        L_melt=cfg.melting.L_melt,
        F_extract_m=F_extract_m,
        vx=g.vx,
        vy=g.vy,
        pr=g.pr,
        XH2Om=exsolve_vols ? XH2Om : nothing,
        XCm=nothing,
        XNm=nothing,
        XSm=nothing,
        phim=exsolve_vols ? (cfg.reaction.active ? core.phinewm : core.phim) : nothing,
        Xfe_bulk=Xfe_bulk_seg,
        cfg_volatiles=cfg.volatiles,
        spherical_metric=cfg.geometry.spherical_metric,
        w3d_m=core.w3d_m,
        workspace=ws.magma_segregation,
        spherical_flow=cfg.geometry.spherical_flow,
    )

    if exsolve_vols && !cfg.reaction.active
        copyto!(core.phinewm, core.phim)
    end
    return nothing
end

"""
Return the face resistances that the Darcy fluxes in `g.qxD`, `g.qyD` were solved with.

$(SIGNATURES)

With hydrofracture these are `ws.hydromech.rx_eff`, `ry_eff` from the last Stokes-Darcy
assembly; before the first assembly, or without hydrofracture, `g.RX`, `g.RY`. The
workspace arrays belong to `g.qxD`, `g.qyD` when `solve_stokes_darcy!` ran last in the
same step, as in `solve_thermomechanical_iterations!`; a restored step, a checkpoint
restart or a regridding keeps the fluxes but not these arrays.

# Arguments

    - `g`: grid arrays of the state
    - `ws`: simulation workspaces
    - `cfg`: simulation configuration

# Returns

    - `(RX, RY)`: face resistances at Vx and Vy nodes [Pa s m⁻²]
"""
function _darcy_heating_resistances(g, ws::SimulationWorkspaces, cfg::SimulationConfig)
    hm = ws.hydromech
    if cfg.poroelasticity.hydrofracture && hm.is_initialized
        return hm.rx_eff, hm.ry_eff
    end
    return g.RX, g.RY
end

"""
Return the face conductivities of the explicit spherical metric term.

$(SIGNATURES)

With `thermodynamics.surface_temperature = :fixed` these are the rock face conductivities
before the cut-cell scaling, `ws.rock_sums.KXu` and `KYu`, which
`apply_fixed_surface_temperature!` sets in each marker-to-grid pass. The term takes the
step-start temperature, so a cut-cell face (up to 1000 times its rock value) would make
it a large explicit sink next to a hot interior, and the solve could take a free node
below the fixed value. Otherwise `g.KX`, `g.KY`.

# Arguments
- `g`: grid arrays of the state
- `ws`: simulation workspaces
- `cfg`: simulation configuration

# Returns
- `(KX, KY)`: conductivities at Vx and Vy nodes [W/(m K)]

# Throws
- `ArgumentError`: with `:fixed` when `ws.rock_sums` is `nothing`
"""
function _metric_face_conductivities(g, ws::SimulationWorkspaces, cfg::SimulationConfig)
    cfg.thermodynamics.surface_temperature === :fixed || return g.KX, g.KY
    sums = ws.rock_sums
    sums === nothing && throw(
        ArgumentError("surface_temperature = :fixed but the workspace has no rock_sums")
    )
    return sums.KXu, sums.KYu
end

"""
Solve the thermal energy conservation equation with segregation sources and convection.

$(SIGNATURES)

Without pore water (`has_pore_water` false, `porosity.model = :henke2012`) the shear
heating has no compaction and Darcy terms, the adiabatic heating has no fluid term and
takes the total pressure `pr` as the solid pressure, and the convergence check of the
outer iteration ignores the fluid pressure `pf`, since none of them moves rock or heat.
"""
function solve_thermal_energy!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces;
    titer::Int,
    DHP_pyro=nothing,
)
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)

    pore_water = has_pore_water(state.markers)
    rx_heat, ry_heat = _darcy_heating_resistances(g, ws, cfg)
    compute_shear_heating!(
        g.HS,
        g.ETA,
        g.SXY,
        g.ETAP,
        g.SXX,
        rx_heat,
        ry_heat,
        g.qxD,
        g.qyD,
        g.PHI,
        g.ETAPHI,
        g.pr,
        g.pf;
        S33=cfg.geometry.spherical_flow ? g.S33 : nothing,
        pore_water=pore_water,
    )

    compute_adiabatic_heating!(
        g.HA,
        g.tk1,
        g.ALPHA,
        g.ALPHAF,
        g.PHI,
        g.vx,
        g.vy,
        g.vxf,
        g.vyf,
        ifelse(pore_water, g.ps, g.pr),
        g.pf;
        coords=coords,
        pore_water=pore_water,
    )

    if cfg.geometry.spherical_metric
        g.Q_metric === nothing && throw(
            ArgumentError(
                "geometry.spherical_metric is true but this state has no Q_metric array. " *
                "A checkpoint made with the option off must set it to false.",
            ),
        )
        KX_metric, KY_metric = _metric_face_conductivities(g, ws, cfg)
        compute_spherical_metric_heat_source!(
            g.Q_metric,
            g.tk1,
            KX_metric,
            KY_metric,
            coords;
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            rplanet=state.accumulators.rplanet,
            reg_cells=cfg.geometry.metric_regularization_cells,
        )
    end

    fill!(g.Q_seg_grid, 0.0)

    coreformation_active_val =
        cfg.coreformation.percolation_active ||
        cfg.coreformation.settling_active ||
        cfg.metal_partition.active

    if coreformation_active_val && haskey(state.markers.groups, :metal)
        metal = state.markers.groups.metal
        if ws.Xfe_bulk_step_start !== nothing
            if length(metal.Xfe_bulk) != length(ws.Xfe_bulk_step_start)
                resize!(metal.Xfe_bulk, length(ws.Xfe_bulk_step_start))
            end
            copyto!(metal.Xfe_bulk, ws.Xfe_bulk_step_start)
        end
        if ws.Xfem_step_start !== nothing
            if length(metal.Xfem) != length(ws.Xfem_step_start)
                resize!(metal.Xfem, length(ws.Xfem_step_start))
            end
            copyto!(metal.Xfem, ws.Xfem_step_start)
        end

        if cfg.metal_partition.active
            for (dst, src) in (
                (metal.Xfe_H_m, ws.Xfe_H_m_step_start),
                (metal.Xfe_C_m, ws.Xfe_C_m_step_start),
                (metal.Xfe_N_m, ws.Xfe_N_m_step_start),
                (metal.Xfe_S_m, ws.Xfe_S_m_step_start),
            )
                if src !== nothing && dst !== nothing
                    if length(dst) != length(src)
                        resize!(dst, length(src))
                    end
                    copyto!(dst, src)
                end
            end
        end

        seg_res = apply_metal_segregation!(
            core.xm,
            core.ym,
            core.tm,
            core.tkm,
            core.phim,
            metal.Xfe_bulk,
            metal.Xfem,
            marknum,
            state.dt,
            cfg.coreformation;
            coords=coords,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
            rplanet=state.accumulators.rplanet,
            gx=g.gx,
            gy=g.gy,
            Q_seg_grid=g.Q_seg_grid,
            dissipation_heating=cfg.coreformation.segregation_heating,
            sensible_heat_exchange=true,
            rho_silicate=cfg.materials.rhosolidm[1],
            rho_silicate_melt=(
                cfg.melting.active ? cfg.melting.rho_melt : cfg.materials.rhosolidm[1]
            ),
            rhocp_silicate=cfg.materials.rhocpsolidm[1],
            eta_silicate=cfg.materials.etasolidm[1],
            eta_silicate_hot=cfg.materials.etasolidmm[1],
            tmsolidphase=cfg.thermodynamics.tmsolidphase,
            alpha_eta=cfg.melting.alpha_eta,
            phi_crit_silicate=cfg.melting.phi_crit,
            eta_melt_silicate=cfg.melting.eta_melt,
            etamax=cfg.solver.etamax,
            ETA=nothing,
            Fm=core.Fm,
            T_solidus_silicate=cfg.melting.T_solidus[1],
            T_liquidus_silicate=cfg.melting.T_liquidus[1],
            cfg_partition=cfg.metal_partition,
            Xfe_H_m=metal.Xfe_H_m,
            Xfe_C_m=metal.Xfe_C_m,
            Xfe_N_m=metal.Xfe_N_m,
            Xfe_S_m=metal.Xfe_S_m,
            spherical_metric=cfg.geometry.spherical_metric,
            w3d_m=core.w3d_m,
            phi_dry=dry_porosity(state.markers),
            workspace=ws.metal_segregation,
        )
        state.accumulators.max_v_seg_prev = seg_res.max_v_char
    end

    if cfg.venting.active && cfg.venting.latent_cooling
        @. g.Q_lat_grid =
            -cfg.venting.L_sublimation * cfg.materials.rhofluidm[2] * g.S_vent_grid
    else
        fill!(g.Q_lat_grid, 0.0)
    end

    magma_active_val = cfg.magma_transport.active
    if magma_active_val
        _run_magma_segregation_step!(state, coords, cfg, ws, marknum)
    end

    Q_seg_val =
        if coreformation_active_val || (
            magma_active_val && (
                cfg.magma_transport.segregation_heating ||
                cfg.magma_transport.sensible_heat_transport
            )
        )
            g.Q_seg_grid
        else
            nothing
        end

    # Pore fluid advection heat, from the Darcy fluxes of this iteration; 0 without
    # pore water (henke2012)
    if has_pore_water(state.markers)
        compute_fluid_advection_heat!(
            g.Q_fluid_grid, g.tk1, g.qxD, g.qyD, fluid_heat_capacity(cfg); coords=coords
        )
    else
        fill!(g.Q_fluid_grid, 0.0)
    end

    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    LT = assemble_thermal_lse!(
        g.tk1,
        g.RHOCP,
        g.KX,
        g.KY,
        g.HR,
        g.HA,
        g.HS,
        g.DHP,
        ws.RT,
        state.dt;
        coords=coords,
        LT=ws.thermal.LT,
        Q_metric=g.Q_metric,
        Q_lat=g.Q_lat_grid,
        Q_seg=Q_seg_val,
        Q_fluid=g.Q_fluid_grid,
        workspace=ws.thermal,
        fixed=fixed,
    )

    if cfg.solver.hydromech_solver == :matrix_free
        op_thermal = MatrixFreeThermalOperator(
            g.RHOCP, g.KX, g.KY, state.dt; coords=coords, fixed=fixed
        )
        _, stats_t = solve_thermal_iterative!(
            op_thermal,
            ws.RT,
            ws.ST;
            method=cfg.solver.krylov_method,
            rtol=cfg.solver.krylov_rtol,
            atol=cfg.solver.krylov_atol,
            maxiter=cfg.solver.krylov_maxiter,
            restart=cfg.solver.krylov_restart,
        )
        if !stats_t.solved || !all(isfinite, ws.ST)
            error("Matrix-free thermal Krylov solver failed: $(stats_t.status)")
        end
    elseif cfg.solver.hydromech_solver == :iterative
        _, stats_t = solve_thermal_iterative!(
            LT.cscmatrix,
            ws.RT,
            ws.ST;
            method=cfg.solver.krylov_method,
            rtol=cfg.solver.krylov_rtol,
            atol=cfg.solver.krylov_atol,
            maxiter=cfg.solver.krylov_maxiter,
            restart=cfg.solver.krylov_restart,
        )
        if !stats_t.solved || !all(isfinite, ws.ST)
            error("Iterative thermal Krylov solver failed: $(stats_t.status)")
        end
    else
        ws.thermal_cache = _solve_direct_umfpack!(
            ws.ST, LT.cscmatrix, ws.RT, ws.thermal_cache
        )
    end
    g.tk2 .= reshape(ws.ST, coords.Ny1, coords.Nx1)
    @. g.DT = g.tk2 - g.tk1
    if fixed !== nothing
        # The fixed nodes hold their value exactly, whatever the solver tolerance.
        @. g.tk2 = ifelse(fixed, g.tk1, g.tk2)
        @. g.DT = ifelse(fixed, 0.0, g.DT)
    end
    maxDTcurrent = maximum(abs, g.DT)

    dt_next = finalize_thermochemical_iteration_pass(
        maxDTcurrent, state.dt, titer, cfg.time.DTmax
    )
    dt_reduced_by_maxDT = (dt_next < state.dt)

    thermochemical_converged = compute_thermochemical_iteration_outcome(
        g.DMP,
        g.pf,
        ifelse(pore_water, ws.hydromech.pf_prev_iter, g.pf),
        titer;
        pferrmax=cfg.reaction.pferrmax,
        maxDTcurrent=maxDTcurrent,
        DTmax=cfg.time.DTmax,
    )

    return (; thermochemical_converged, maxDTcurrent, dt_next, dt_reduced_by_maxDT)
end
