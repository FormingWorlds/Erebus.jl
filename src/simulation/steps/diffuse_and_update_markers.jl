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

# Arguments
- `state`: State after the solve; the step changes its markers.
- `coords`: Grid coordinates.
- `cfg`: Simulation configuration.
- `ws`: Workspaces with buffers, or `nothing` to allocate them. A step in which metal moved needs
  them: they hold the porosity from before, with which the heat of the step counts.

# Returns
- Named tuple of [`_relax_and_limit_marker_temperatures!`](@ref): the heat that the cooling
  limits left in the rock markers

# Raises
- `ErrorException`: If the transfer of the heat of melting ice changes the heat of the markers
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

    phim = porosity_at_step_start(core, ws === nothing ? nothing : ws.rock_before)
    return _relax_and_limit_marker_temperatures!(
        state, coords, cfg, TKSUM, RHOCPSUM; phim=phim
    )
end

"""
Relax rock marker temperatures toward the grid (subgrid diffusion) and limit the cooling of
the grid increment. The cold floor of a marker is the lower of its temperature before the
relaxation and the start temperatures `tk1` of its nodes. Rock with pore ice takes the
increment of the solve with its heat of fusion ([`_give_ice_heat_to_markers!`](@ref)).

$(SIGNATURES)

# Arguments

    - state: simulation state; marker temperatures and the grid increment `DT` change;
      `state.grids.DT0` must hold the solve increment
    - coords: grid coordinates
    - cfg: configuration (`solver.dsubgridt`, `geometry.spherical_metric`,
      `thermodynamics.surface_temperature`; with `:fixed` the nodes of
      `state.grids.fixed_tk` keep `DT = 0` and give the limit no capacity)
    - TKSUM, RHOCPSUM: scratch arrays at P nodes
    - phim: porosity of the markers at the start of the step [-]

# Returns

    - named tuple: `heat_lost`, the cooling that the limits could not hand on. The rock
      markers hold this heat in addition to the heat of the solve [J/m^3, times `w3d` under
      the spherical metric]

# Throws

    - the errors of `apply_subgrid_temperature_diffusion!`,
      `limit_marker_temperature_increment!`, `limit_relaxed_marker_temperatures!` and
      `_give_ice_heat_to_markers!`

# Notes

The relaxation runs when `solver.dsubgridt > 0` and the time step is positive. From step 2
the limit acts: in two stages with the cold floor when the relaxation runs
(`limit_relaxed_marker_temperatures!`), else in one stage without it. At step 1 the marker
update sets the markers to the grid temperature, which replaces the relaxed marker
temperatures; the relaxation then leaves only its change of `DT`. With a heat capacity of the pores
that depends on temperature, `tkm` keeps the temperature of `rhocptotalm`, from which that update
counts the heat.
"""
function _relax_and_limit_marker_temperatures!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    TKSUM,
    RHOCPSUM;
    phim::Vector{Float64}=state.markers.core.phim,
)
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)
    subgrid_on = cfg.solver.dsubgridt > 0.0 && state.dt > 0.0 && state.timestep > 1
    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    ice = state.timestep > 1 ? pore_heat_storage(state.markers, cfg) : nothing
    filling = pore_filling(cfg)
    keeps_tkm = subgrid_on || ice !== nothing || filling !== nothing
    tkm_pre = keeps_tkm ? core.tkm[1:marknum] : nothing
    apply_subgrid_temperature_diffusion!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        phim,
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
        filling=filling,
    )
    # The first step sets markers from the grid, without an increment.
    if state.timestep <= 1
        filling === nothing || copyto!(core.tkm, tkm_pre)
        return (; heat_lost=0.0)
    end
    w3d = cfg.geometry.spherical_metric ? core.w3d_m : nothing
    if ice !== nothing
        heat_lost = 0.0
        tkm_floor, tk_floor = tkm_pre, g.tk1
        if subgrid_on && filling !== nothing
            tkm_floor = _temperatures_to_enthalpies!(
                core, filling, tkm_pre, g.tk1, coords; phim=phim
            )
            tk_floor = fill(Inf, size(g.tk1))
        end
        if subgrid_on
            heat_lost += limit_marker_temperature_increment!(
                core.xm,
                core.ym,
                core.tm,
                core.tkm,
                core.rhocptotalm,
                g.DT .- g.DT0,
                g.tk2,
                TKSUM,
                RHOCPSUM,
                marknum;
                coords=coords,
                tkm_floor=tkm_floor,
                tk_floor=tk_floor,
                w3d=w3d,
                fixed=fixed,
            ).heat_lost
        end
        heat_lost += _give_ice_heat_to_markers!(
            state, coords, ice, tkm_pre; w3d=w3d, fixed=fixed, phim=phim
        )
        return (; heat_lost)
    end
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
    return (; heat_lost=limit.heat_lost)
end

"""
Replace the temperature of each rock marker after the relaxation with its enthalpy without heat of
fusion ([`pore_enthalpy`](@ref)), in which the cooling limit is linear.

$(SIGNATURES)

# Arguments

    - core: core marker arrays; `tkm` changes from a temperature to an enthalpy [K]
    - filling: ice and water of the pores
    - tkm_start: marker temperatures before the relaxation, at which `rhocptotalm` counts [K]
    - tk1: temperatures of the P nodes at the start of the step [K]
    - coords: grid coordinates
    - phim: porosity of the markers at the start of the step [-]

# Returns

    - `Vector{Float64}`: lowest enthalpy that the limit allows each marker [K], from the lower of its
      temperature before the relaxation and the temperatures of its nodes

# Throws

    - `DomainError`: if a temperature is not positive and finite
"""
function _temperatures_to_enthalpies!(
    core::CoreGroup,
    filling::PoreFilling,
    tkm_start::Vector{Float64},
    tk1::Matrix{Float64},
    coords::GridCoordinates;
    phim::Vector{Float64}=core.phim,
)::Vector{Float64}
    floors = copy(tkm_start)
    @inbounds for m in eachindex(tkm_start)
        (core.tm[m] < 3 && phim[m] > 0.0 && core.rhocptotalm[m] > 0.0) || continue
        i, j, _ = p_node_weights(core, m, coords)
        rock = (; a=phim[m] / core.rhocptotalm[m], T0=tkm_start[m])
        core.tkm[m] = pore_enthalpy(filling, core.tkm[m]; rock...)
        T_least = minimum(grid_vector(i, j, tk1))
        T_least < tkm_start[m] && (floors[m] = pore_enthalpy(filling, T_least; rock...))
    end
    return floors
end

"""
Give the rock markers the heat of the thermal solve, with the heat of fusion of their ice.

$(SIGNATURES)

# Arguments

    - state: simulation state after the relaxation, with the solve increment in `DT0`; `tkm`
      changes, so that the grid increment `DT`, which the marker update adds, leads to the final
      temperature
    - coords: grid coordinates
    - ice: result of `pore_heat_storage` or `pore_ice_melting`. With a `PoreFilling` the relaxation
      left the enthalpy of `_temperatures_to_enthalpies!` in `tkm`
    - tkm_start: marker temperatures before the relaxation, which hold the melted fraction [K]
    - w3d: marker out-of-plane length under the spherical metric [m], or `nothing`
    - fixed: Bool mask of the P nodes with a fixed temperature, or `nothing`
    - phim: porosity of the markers at the start of the step [-]

# Returns

    - `Float64`: cooling that the limit could not hand on [J/m^3, times `w3d` when given]

# Throws

    - `DomainError`: if a marker temperature is not positive and finite, or if the ice of a marker
      without heat capacity melts or freezes
    - `ErrorException`: if the cooling limit or the way back to temperatures changed the heat of
      the markers

# Notes

The solve changes the temperature and the melted fraction `f` of each node. A marker takes both
changes with the same weights. Its temperature then follows from its enthalpy `T + T_latent f`
(`compute_ice_enthalpy_temperature`), so its temperature and its ice always agree. A marker that
is already melted keeps its share of the heat of fusion as sensible heat, and a frozen marker
gives its share as sensible heat.

The enthalpy is linear in the heat, so `limit_marker_temperature_increment!` acts on it as on the
temperature of rock without ice. The solve does not cool a marker below the enthalpy of its
coldest node, or below its own enthalpy where that is lower. The other rock markers of these nodes
give the heat.
"""
function _give_ice_heat_to_markers!(
    state::SimulationState,
    coords::GridCoordinates,
    ice::NamedTuple,
    tkm_start::Vector{Float64};
    w3d=nothing,
    fixed=nothing,
    phim::Vector{Float64}=state.markers.core.phim,
)::Float64
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)
    melted(T) = compute_ice_liquid_fraction(T; ice.range...)
    function T_latent(m)
        c = core.rhocptotalm[m]
        return iszero(c) ? 0.0 : ice.heat * phim[m] / c
    end
    filling = get(ice, :filling, nothing)
    function rock_values(m)
        c = core.rhocptotalm[m]
        a = iszero(c) ? 0.0 : phim[m] / c
        return (; a, T0=tkm_start[m], latent=T_latent(m))
    end
    enthalpy(m, T) = stored_enthalpy(ice, T; rock_values(m)...)
    # Heat of the solve that the heat capacity at the start of the step does not hold
    excess = filling === nothing ? nothing : excess_pore_heat.(Ref(filling), g.tk1, g.tk2)
    capacity(m) = core.rhocptotalm[m] * (w3d === nothing ? 1.0 : w3d[m])
    rock = findall(<(3), @view core.tm[1:marknum])
    isempty(rock) && return 0.0

    h = zeros(marknum)
    h_floor = zeros(marknum)
    exchanged = 0.0
    @inbounds for m in rock
        i, j, w = p_node_weights(core, m, coords)
        T1 = grid_vector(i, j, g.tk1)
        T2 = grid_vector(i, j, g.tk2)
        df = dot4(melted.(T2) .- melted.(T1), w)
        dT = dot4(grid_vector(i, j, g.DT), w)
        dT_solve = dot4(grid_vector(i, j, g.DT0), w)
        f = melted(tkm_start[m])
        # The rule needs no heat capacity where no ice changes, as in the first step
        iszero(core.rhocptotalm[m]) &&
            !iszero(phim[m]) &&
            abs(f + df - melted(core.tkm[m] + dT)) >= 1.0e-12 &&
            throw(DomainError(0.0, "rock marker $m needs a heat capacity to melt its ice"))
        h_relaxed = core.tkm[m] + (dT - dT_solve) + T_latent(m) * f
        h[m] = h_relaxed + dT_solve + T_latent(m) * df
        if filling !== nothing
            # Each node counts its heat from its own temperature, the marker from its start
            c1 = map(filling, T1) .- filling(tkm_start[m])
            dh = grid_vector(i, j, excess) .+ c1 .* (T2 .- T1)
            h[m] += rock_values(m).a * dot4(dh, w)
        end
        h_floor[m] = min(h_relaxed, enthalpy(m, minimum(T2)))
        exchanged += capacity(m) * abs(h[m] - enthalpy(m, tkm_start[m]))
    end
    heat_solve = map(m -> capacity(m) * h[m], rock)
    heat_lost = 0.0
    if any(m -> h[m] < h_floor[m], rock)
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
        exchanged += sum(
            k -> abs(capacity(rock[k]) * h[rock[k]] - heat_solve[k]), eachindex(rock)
        )
    end
    # More than the rounding of a marker temperature [K], which can cross a limit of the range
    dT_round = 1.0e-11
    lower = ice.range.tmfluidphase - dT_round
    upper = ice.range.tmfluidphase + ice.range.dT_ice + dT_round
    rounding = 0.0
    @inbounds for m in rock
        i, j, w = p_node_weights(core, m, coords)
        dT = dot4(grid_vector(i, j, g.DT), w)
        # Rock that already has this enthalpy keeps its temperature. Without the
        # cooling limit the step could cool cold rock below 0 K
        T = core.tkm[m] + dT
        if !(T > 0.0 && abs(enthalpy(m, T) - h[m]) <= 1.0e-12)
            T = stored_enthalpy_temperature(ice, h[m]; rock_values(m)...)
            core.tkm[m] = T - dT
        end
        T = core.tkm[m] + dT
        h[m] = enthalpy(m, T)
        slope = lower <= T <= upper ? T_latent(m) / ice.range.dT_ice : 0.0
        filling === nothing || (slope += rock_values(m).a * filling(T))
        rounding += capacity(m) * (1.0 + slope) * dT_round
    end
    change = _ice_heat_change(map(m -> capacity(m) * h[m], rock), heat_solve)
    _check_ice_heat_change(change - heat_lost, exchanged, rounding)
    return heat_lost
end

"""
Sum of the changes of the heat of the rock markers.

$(SIGNATURES)

The changes round less than the difference of 2 sums over all markers. `sum` over the indices of
an array adds in pairs, so the rounding error does not grow in proportion to the number of
markers, as it does in a sum over `zip`.

# Arguments

    - after, before: heat of each rock marker, in the same order [J/m^3, times `w3d` when given]

# Returns

    - `Float64`: sum of `after - before`

# Throws

    - `DimensionMismatch`: if the 2 arrays have different lengths
"""
function _ice_heat_change(after::Vector{Float64}, before::Vector{Float64})::Float64
    return sum(k -> after[k] - before[k], eachindex(after, before))
end

"""
Stop the run if the cooling limit or the way back to temperatures changed the heat of rock with
pore ice.

$(SIGNATURES)

# Arguments

    - change: heat of the rock markers after both minus their heat before and the cooling that
      the limit left in them [J/m^3 in a plane, J/m^2 with the spherical metric]
    - exchanged: sum of the absolute changes of the heat of the rock markers in this step, by the
      grid and by the cooling limit
    - rounding: heat that the rounding of the marker temperatures can move, in the same unit

# Returns

    - nothing

# Throws

    - `ErrorException`: if `abs(change)` exceeds 1e-10 of `exchanged` plus `rounding`, or is not a
      number
"""
function _check_ice_heat_change(
    change::Float64, exchanged::Float64, rounding::Float64
)::Nothing
    abs(change) <= 1.0e-10 * exchanged + rounding && return nothing
    return error(
        "ice melting: the heat of the rock markers changed by $change without a source, " *
        "in a step that exchanged $exchanged",
    )
end
