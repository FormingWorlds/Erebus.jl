# Step preparation, ambient conditions, and baseline pressure updates

"""
Return active sticky-air ambient temperature [K] for marker resets and domain expansion.

$(SIGNATURES)

# Arguments
- `state`: Active `SimulationState`.
- `cfg`: `SimulationConfig`.
- `T_amb`: Precomputed disk ambient temperature [K], or `nothing` to evaluate at `state.timesum`.

# Returns
- `Float64`: Sticky-air background temperature [K].

# Throws
- `DomainError`: If disk ambient temperature is non-finite.
"""
function active_sticky_air_temperature(
    state::SimulationState, cfg::SimulationConfig, T_amb::Union{Nothing,Real}=nothing
)::Float64
    if cfg.disk.enabled || cfg.thermodynamics.surface_radiation || cfg.atmosphere.active
        if cfg.atmosphere.active && state.atm !== nothing && state.atm.T_surf_eq > 0.0
            return Float64(state.atm.T_surf_eq)
        end
        t_val = if T_amb === nothing
            compute_ambient_conditions(state.timesum, cfg.disk; yearlength=cfg.time.yearlength)[1]
        else
            Float64(T_amb)
        end
        isfinite(t_val) ||
            throw(DomainError(t_val, "Ambient disk temperature must be finite, got $t_val"))
        return t_val
    end
    return Float64(cfg.materials.tkm0[3])
end

"""
Prepare ambient conditions, update sticky air markers, and reset interpolation buffers.

$(SIGNATURES)
"""
function prepare_step_ambient!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::Union{Nothing,SimulationWorkspaces}=nothing,
)
    if ws !== nothing
        (
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            DMPSUM,
            DHPSUM,
            XWSSUM,
            WTPSUM,
        ) = ws.interp_arrays

        reset_interpolated_properties!(
            ETA0SUM,
            ETASUM,
            GGGSUM,
            SXYSUM,
            COHSUM,
            TENSUM,
            FRISUM,
            WTSUM,
            RHOXSUM,
            RHOFXSUM,
            KXSUM,
            PHIXSUM,
            RXSUM,
            WTXSUM,
            RHOYSUM,
            RHOFYSUM,
            KYSUM,
            PHIYSUM,
            RYSUM,
            WTYSUM,
            RHOSUM,
            RHOCPSUM,
            ALPHASUM,
            ALPHAFSUM,
            HRSUM,
            GGGPSUM,
            SXXSUM,
            TKSUM,
            PHISUM,
            WTPSUM,
        )
        snapshot_radiogenic_step_start!(ws, state, cfg)
    end

    T_amb, P_amb, _ = compute_ambient_conditions(
        state.timesum, cfg.disk; yearlength=cfg.time.yearlength
    )
    isfinite(T_amb) ||
        throw(DomainError(T_amb, "Ambient disk temperature must be finite, got $T_amb"))

    P_atm = if cfg.atmosphere.active && state.atm !== nothing
        state.atm.P_surf
    elseif cfg.escape.active
        compute_surface_atmospheric_pressure(
            state.accumulators.M_atm_total,
            state.accumulators.M_planet_val,
            state.accumulators.rplanet,
        )
    else
        0.0
    end
    P_amb_eff = P_amb + P_atm
    state.accumulators.P_amb = P_amb_eff

    if cfg.disk.enabled || cfg.thermodynamics.surface_radiation || cfg.atmosphere.active
        T_sticky_air = active_sticky_air_temperature(state, cfg, T_amb)
        core = state.markers.core
        marknum = length(state.markers)
        if Threads.nthreads() > 1
            @threads :dynamic for m in 1:marknum
                if core.tm[m] >= 3
                    core.tkm[m] = T_sticky_air
                end
            end
        else
            @inbounds for m in 1:marknum
                if core.tm[m] >= 3
                    core.tkm[m] = T_sticky_air
                end
            end
        end
    end

    return nothing
end

"""
Apply radiative thermal surface boundary condition to grid conductivity and temperature.

$(SIGNATURES)
"""
function apply_surface_radiation!(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)
    if cfg.thermodynamics.surface_radiation
        T_amb, _, _ = compute_ambient_conditions(
            state.timesum, cfg.disk; yearlength=cfg.time.yearlength
        )
        tau_LW_val =
            (cfg.atmosphere.active && state.atm !== nothing) ? state.atm.tau_LW : 0.0
        T_amb_rad =
            if cfg.atmosphere.active && state.atm !== nothing && state.atm.T_surf_eq > 0.0
                state.atm.T_surf_eq
            else
                T_amb
            end
        apply_radiative_surface_boundary!(
            state.grids.KX,
            state.grids.KY,
            state.grids.tk1,
            coords,
            state.accumulators.rplanet,
            state.accumulators.xcenter,
            state.accumulators.ycenter,
            T_amb_rad;
            emissivity=cfg.thermodynamics.emissivity,
            sigma_sb=cfg.thermodynamics.sigma_sb,
            marker_property_mode=marker_property_mode,
            phi=cfg.thermodynamics.phim0,
            kfluid=cfg.materials.kfluidm[2],
            tau_LW=tau_LW_val,
            phi_dry_surface=if cfg.porosity.model === :henke2012
                porosity_phi0(0.0, cfg.porosity.phi_init; phi_cap=cfg.porosity.phi_cap)
            else
                nothing
            end,
            phi_fe=if cfg.porosity.model === :henke2012 && (
                cfg.coreformation.percolation_active || cfg.coreformation.settling_active
            )
                cfg.coreformation.Xfe_bulk
            else
                0.0
            end,
            k_metal=cfg.coreformation.k_metal,
        )
    end
    return nothing
end

"""
Snapshot metal and magma inventories at attempt start for rollback safety.

$(SIGNATURES)
"""
function snapshot_step_start_inventories!(
    ws::SimulationWorkspaces, state::SimulationState, cfg::SimulationConfig
)
    coreformation_active_val =
        cfg.coreformation.percolation_active ||
        cfg.coreformation.settling_active ||
        cfg.metal_partition.active ||
        cfg.redox.active

    if coreformation_active_val && haskey(state.markers.groups, :metal)
        metal = state.markers.groups.metal
        if ws.Xfe_bulk_step_start !== nothing
            if length(ws.Xfe_bulk_step_start) != length(metal.Xfe_bulk)
                resize!(ws.Xfe_bulk_step_start, length(metal.Xfe_bulk))
            end
            copyto!(ws.Xfe_bulk_step_start, metal.Xfe_bulk)
        end
        if ws.Xfem_step_start !== nothing
            if length(ws.Xfem_step_start) != length(metal.Xfem)
                resize!(ws.Xfem_step_start, length(metal.Xfem))
            end
            copyto!(ws.Xfem_step_start, metal.Xfem)
        end
    end

    if cfg.metal_partition.active && haskey(state.markers.groups, :metal)
        metal = state.markers.groups.metal
        for (src, dst) in (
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

    if cfg.magma_transport.active
        core = state.markers.core
        _sync_step_start_vec!(ws.Fm_step_start, core.Fm)
        _sync_step_start_vec!(ws.phim_step_start, core.phim)
        if haskey(state.markers.groups, :volatiles)
            _sync_step_start_vec!(
                ws.F_extract_m_step_start, state.markers.groups.volatiles.F_extract_m
            )
        end
    end

    if (coreformation_active_val || cfg.magma_transport.active) &&
        _sil_volatiles_tracked(cfg) &&
        haskey(state.markers.groups, :volatiles)
        vols = state.markers.groups.volatiles
        _sync_step_start_vec!(ws.XH2Om_step_start, vols.XH2Om)
        _sync_step_start_vec!(ws.XCm_step_start, vols.XCm)
        _sync_step_start_vec!(ws.XNm_step_start, vols.XNm)
        _sync_step_start_vec!(ws.XSm_step_start, vols.XSm)
        _sync_step_start_vec!(ws.X_graphite_m_step_start, vols.X_graphite_m)
    end

    if cfg.redox.active && haskey(state.markers.groups, :redox)
        redox = state.markers.groups.redox
        _sync_step_start_vec!(ws.nFe0_m_step_start, redox.nFe0_m)
        _sync_step_start_vec!(ws.nFe2_m_step_start, redox.nFe2_m)
        _sync_step_start_vec!(ws.nFe3_m_step_start, redox.nFe3_m)
        _sync_step_start_vec!(ws.deltaIW_m_step_start, redox.deltaIW_m)
        _sync_step_start_vec!(ws.nC_graphite_m_step_start, redox.nC_graphite_m)
    end

    return nothing
end

"""
Copy step-start vector `src` into `dst`, resizing `dst` if needed.

$(SIGNATURES)

Parameters
----------
dst : Union{Nothing,AbstractVector}
    Destination vector or `nothing`.
src : Union{Nothing,AbstractVector}
    Source vector or `nothing`.

Returns
-------
Nothing
    Mutates `dst` in place when both vectors are non-nothing.
"""
@inline function _sync_step_start_vec!(dst, src)
    (dst === nothing || src === nothing) && return nothing
    length(dst) != length(src) && resize!(dst, length(src))
    copyto!(dst, src)
    return nothing
end

"""
Update step-start pressures on staggered grid once per timestep attempt.

$(SIGNATURES)
"""
function update_step_start_pressures!(state::SimulationState)
    state.grids.pr0 .= state.grids.pr
    state.grids.pf0 .= state.grids.pf
    state.grids.ps0 .= state.grids.ps
    return nothing
end
