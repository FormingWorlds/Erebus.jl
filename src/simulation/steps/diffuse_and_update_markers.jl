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

# Returns
- Named tuple of [`_relax_and_limit_marker_temperatures!`](@ref): the heat that the cooling
  limits left in the rock markers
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

    return _relax_and_limit_marker_temperatures!(state, coords, cfg, TKSUM, RHOCPSUM)
end

"""
Relax rock marker temperatures toward the grid (subgrid diffusion) and limit the cooling of
the grid increment. The cold floor of a marker is the lower of its temperature before the
relaxation and the start temperatures `tk1` of its nodes. Rock with pore ice then takes its
share of the heat of fusion of the solve ([`_give_ice_heat_to_markers!`](@ref)).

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

    - named tuple: `heat_lost` and `ice_heat_lost`, the cooling that the limits of the
      increment and of the heat of fusion could not hand on. The rock markers hold this heat
      in addition to the heat of the solve [J/m^3, times `w3d` under the spherical metric]

# Throws

    - the errors of `apply_subgrid_temperature_diffusion!`,
      `limit_marker_temperature_increment!`, `limit_relaxed_marker_temperatures!` and
      `_give_ice_heat_to_markers!`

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
    ice = state.timestep > 1 ? pore_ice_melting(state.markers, cfg) : nothing
    tkm_pre = subgrid_on || ice !== nothing ? core.tkm[1:marknum] : nothing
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
    state.timestep > 1 || return (; heat_lost=0.0, ice_heat_lost=0.0)
    w3d = cfg.geometry.spherical_metric ? core.w3d_m : nothing
    limit = if subgrid_on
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
    ice_heat_lost = if ice === nothing
        0.0
    else
        _give_ice_heat_to_markers!(state, coords, ice, tkm_pre; w3d=w3d, fixed=fixed)
    end
    return (; heat_lost=limit.heat_lost, ice_heat_lost)
end

"""
Give the rock markers the heat of fusion that the thermal solve moved at their nodes.

$(SIGNATURES)

# Arguments

    - state: simulation state after the relaxation and the cooling limit; `tkm` changes, so that
      the grid increment `DT`, which the marker update adds, leads to the final temperature
    - coords: grid coordinates
    - ice: result of `pore_ice_melting`
    - tkm_start: marker temperatures at the start of the step [K]
    - w3d: marker out-of-plane length under the spherical metric [m], or `nothing`
    - fixed: Bool mask of the P nodes with a fixed temperature, or `nothing`

# Returns

    - `Float64`: cooling that the limit could not hand on [J/m^3, times `w3d` when given]

# Throws

    - `DomainError`: if a marker temperature is not positive and finite
    - `ErrorException`: if the heat of the markers changed without a source

# Notes

The solve changes the melted fraction `f` of each node. A marker takes the interpolated change
in the same way as it takes the change of the temperature. Its temperature then follows from its
enthalpy `T + T_latent f` (`compute_ice_enthalpy_temperature`), so its temperature and
its ice always agree. A marker that is already melted keeps its share of the heat of fusion as
sensible heat, and a frozen marker gives its share as sensible heat.

The enthalpy is linear in the heat, so `limit_marker_temperature_increment!` acts on it: a marker
whose ice changed stops at the lower of its start temperature and its coldest node, and the other
rock markers of these nodes give the heat.
"""
function _give_ice_heat_to_markers!(
    state::SimulationState,
    coords::GridCoordinates,
    ice::NamedTuple,
    tkm_start::Vector{Float64};
    w3d=nothing,
    fixed=nothing,
)::Float64
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)
    melted(T) = compute_ice_liquid_fraction(T; ice.range...)
    T_latent(m) = ice.heat * core.phim[m] / core.rhocptotalm[m]
    enthalpy(m, T) = T + T_latent(m) * melted(T)
    capacity(m) = core.rhocptotalm[m] * (w3d === nothing ? 1.0 : w3d[m])
    function increment(A, m)
        i, j, w = p_node_weights(core, m, coords)
        return dot4(grid_vector(i, j, A), w)
    end
    rock = findall(<(3), @view core.tm[1:marknum])
    isempty(rock) && return 0.0

    dmelted = melted.(g.tk2) .- melted.(g.tk1)
    h = zeros(marknum)
    h_floor = zeros(marknum)
    # `sum` adds an array in pairs, so its rounding error does not grow with the marker number
    heat() = sum(m -> capacity(m) * h[m], rock)
    @inbounds for m in rock
        f_start = melted(tkm_start[m])
        f = f_start + increment(dmelted, m)
        h[m] = core.tkm[m] + increment(g.DT, m) + T_latent(m) * f
        i, j, _ = p_node_weights(core, m, coords)
        h_floor[m] = enthalpy(m, min(tkm_start[m], minimum(grid_vector(i, j, g.tk2))))
        # Rock whose ice did not change keeps the cooling limit of its increment
        abs(f - f_start) < 1.0e-12 && (h_floor[m] = min(h_floor[m], h[m]))
    end
    heat_before = heat()
    scratch = ntuple(_ -> zero(g.tk1), 3)
    heat_lost = limit_marker_temperature_increment!(
        core.xm,
        core.ym,
        core.tm,
        h,
        core.rhocptotalm,
        scratch[1],
        g.tk2,
        scratch[2],
        scratch[3],
        marknum;
        coords=coords,
        w3d=w3d,
        tkm_floor=h_floor,
        tk_floor=fill(Inf, size(g.tk1)),
        fixed=fixed,
    ).heat_lost
    @inbounds for m in rock
        dT = increment(g.DT, m)
        T = compute_ice_enthalpy_temperature(h[m], T_latent(m); ice.range...)
        # Rock without a change of its ice keeps its temperature to the last bit
        abs(T - core.tkm[m] - dT) > 1.0e-12 && (core.tkm[m] = T - dT)
        h[m] = enthalpy(m, core.tkm[m] + dT)
    end
    _check_ice_heat_change(heat() - heat_before - heat_lost, heat_before)
    return heat_lost
end

"""
Stop the run if the heat of rock with melting pore ice changed without a source.

$(SIGNATURES)

# Arguments

    - change: heat of the rock markers after a step of the code minus the heat before it and
      the heat that the step brought [J/m^3]
    - total: heat of the rock markers in the same unit

# Returns

    - nothing

# Throws

    - `ErrorException`: if `abs(change)` exceeds 1e-10 of `total`, or is not a number
"""
function _check_ice_heat_change(change::Float64, total::Float64)::Nothing
    abs(change) <= 1.0e-10 * total && return nothing
    return error(
        "ice melting: the heat of the rock markers changed by the fraction " *
        "$(change / total) without a source",
    )
end
