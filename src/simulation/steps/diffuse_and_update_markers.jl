# Marker viscoplastic viscosity updates and subgrid stress/thermal diffusion step

"""
Collect the out-of-plane stress arrays that the subgrid stress routines take as keywords.

$(SIGNATURES)

# Arguments
- `core`: `CoreGroup` holding the marker τ33 vector `s33m` [Pa]
- `g`: `GridArrays` holding `S330` and `DS33` at P nodes [Pa]
- `interp_arrays`: 34-tuple of interpolation accumulators from `setup_interpolated_properties`
- `on`: `cfg.geometry.spherical_flow`; with `false` every entry is `nothing`

# Returns
- `NamedTuple` with `s33m`, `S330`, `DS33` and `S33SUM`

# Throws
- `BoundsError` if `interp_arrays` has fewer than 34 elements
"""
function s33_stress_kwargs(core::CoreGroup, g::GridArrays, interp_arrays::Tuple, on::Bool)
    on || return (; s33m=nothing, S330=nothing, DS33=nothing, S33SUM=nothing)
    return (; s33m=core.s33m, S330=g.S330, DS33=g.DS33, S33SUM=interp_arrays[34])
end

"""
Interpolate viscoplastic viscosity to markers and diffuse subgrid stress and thermal increments.

$(SIGNATURES)
"""
function diffuse_and_update_markers!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ws::Union{Nothing,SimulationWorkspaces}=nothing,
)
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)

    g.DT0 .= g.DT

    if Threads.nthreads() > 1
        @threads :dynamic for m in 1:marknum
            update_marker_viscosity!(
                m,
                core.xm,
                core.ym,
                core.tm,
                core.tkm,
                core.etatotalm,
                core.etavpm,
                g.YNY,
                g.YNY_inv_ETA;
                coords=coords,
                Fm=core.Fm,
                etamin=cfg.solver.etamin,
                etamax=cfg.solver.etamax,
                melting_active=cfg.melting.active,
                alpha_eta_val=cfg.melting.alpha_eta,
                phi_crit_val=cfg.melting.phi_crit,
                eta_melt_val=cfg.melting.eta_melt,
                tmsolidphase=cfg.thermodynamics.tmsolidphase,
                tmfluidphase=effective_fluid_melting_temperature(cfg.thermodynamics),
                etasolidm=cfg.materials.etasolidm,
                etasolidmm=cfg.materials.etasolidmm,
                etafluidm=cfg.materials.etafluidm,
                etafluidmm=cfg.materials.etafluidmm,
            )
        end
    else
        for m in 1:marknum
            update_marker_viscosity!(
                m,
                core.xm,
                core.ym,
                core.tm,
                core.tkm,
                core.etatotalm,
                core.etavpm,
                g.YNY,
                g.YNY_inv_ETA;
                coords=coords,
                Fm=core.Fm,
                etamin=cfg.solver.etamin,
                etamax=cfg.solver.etamax,
                melting_active=cfg.melting.active,
                alpha_eta_val=cfg.melting.alpha_eta,
                phi_crit_val=cfg.melting.phi_crit,
                eta_melt_val=cfg.melting.eta_melt,
                tmsolidphase=cfg.thermodynamics.tmsolidphase,
                tmfluidphase=effective_fluid_melting_temperature(cfg.thermodynamics),
                etasolidm=cfg.materials.etasolidm,
                etasolidmm=cfg.materials.etasolidmm,
                etafluidm=cfg.materials.etafluidm,
                etafluidmm=cfg.materials.etafluidmm,
            )
        end
    end

    interp_arrays =
        ws !== nothing ? ws.interp_arrays : setup_interpolated_properties(coords)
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
    ) = interp_arrays

    s33_kw = s33_stress_kwargs(core, g, interp_arrays, cfg.geometry.spherical_flow)
    apply_subgrid_stress_diffusion!(
        core.xm,
        core.ym,
        core.tm,
        core.inv_gggtotalm,
        core.sxxm,
        core.sxym,
        g.SXX0,
        g.SXY0,
        g.DSXX,
        g.DSXY,
        SXXSUM,
        SXYSUM,
        WTPSUM,
        WTSUM,
        state.dt,
        marknum;
        coords=coords,
        dsubgrids=cfg.solver.dsubgrids,
        etavpm=core.etavpm,
        etasolidm=cfg.materials.etasolidm,
        s33_kw...,
    )

    update_marker_stress!(
        core.xm,
        core.ym,
        core.sxxm,
        core.sxym,
        g.DSXX,
        g.DSXY,
        marknum;
        coords=coords,
        s33m=s33_kw.s33m,
        DS33=s33_kw.DS33,
    )

    _relax_and_limit_marker_temperatures!(state, coords, cfg, TKSUM, RHOCPSUM)

    return nothing
end

"""
Relax rock marker temperatures toward the grid (subgrid diffusion) and limit the cooling of
the grid increment. The cold floor of a marker is the lower of its temperature before the
relaxation and the start temperatures `tk1` of its nodes.

$(SIGNATURES)

# Arguments

    - state: simulation state; marker temperatures and the grid increment `DT` change;
      `state.grids.DT0` must hold the solve increment
    - coords: grid coordinates
    - cfg: configuration (`solver.dsubgridt`, `geometry.spherical_metric`,
      `thermodynamics.surface_temperature`; with `:fixed` the nodes of
      `state.grids.fixed_tk` keep `DT = 0` and give the limit no capacity)
    - TKSUM, RHOCPSUM: scratch arrays at P nodes

# Returns

    - nothing

# Throws

    - the errors of `apply_subgrid_temperature_diffusion!`,
      `limit_marker_temperature_increment!` and `limit_relaxed_marker_temperatures!`

# Notes

The relaxation runs when `solver.dsubgridt > 0` and the time step is positive. From step 2
the limit acts: in two stages with the cold floor when the relaxation runs
(`limit_relaxed_marker_temperatures!`), else in one stage without it. At step 1 the marker
update sets the markers to the grid temperature, which replaces the relaxed marker
temperatures; the relaxation then leaves only its change of `DT`.
"""
function _relax_and_limit_marker_temperatures!(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig, TKSUM, RHOCPSUM
)
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)
    subgrid_on = cfg.solver.dsubgridt > 0.0 && state.dt > 0.0 && state.timestep > 1
    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    tkm_pre = subgrid_on ? core.tkm[1:marknum] : nothing
    apply_subgrid_temperature_diffusion!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.phim,
        g.tk1,
        g.DT,
        TKSUM,
        RHOCPSUM,
        state.dt,
        marknum,
        marker_property_mode;
        coords=coords,
        dsubgridt=cfg.solver.dsubgridt,
        phi_dry=dry_porosity(state.markers),
        rhocptotalm=core.rhocptotalm,
        ktotalm=core.ktotalm,
        fixed=fixed,
        tmfluidphase=effective_fluid_melting_temperature(cfg.thermodynamics),
    )
    # The first step sets markers from the grid, without an increment.
    state.timestep > 1 || return nothing
    w3d = cfg.geometry.spherical_metric ? core.w3d_m : nothing
    if subgrid_on
        limit_relaxed_marker_temperatures!(
            core.xm,
            core.ym,
            core.tm,
            core.tkm,
            core.rhocptotalm,
            g.DT,
            g.DT0,
            g.tk1,
            g.tk2,
            TKSUM,
            RHOCPSUM,
            marknum;
            coords=coords,
            tkm_floor=tkm_pre,
            w3d=w3d,
            fixed=fixed,
        )
    else
        limit_marker_temperature_increment!(
            core.xm,
            core.ym,
            core.tm,
            core.tkm,
            core.rhocptotalm,
            g.DT,
            g.tk2,
            TKSUM,
            RHOCPSUM,
            marknum;
            coords=coords,
            w3d=w3d,
            fixed=fixed,
        )
    end
    return nothing
end
