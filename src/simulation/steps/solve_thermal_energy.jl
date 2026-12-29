"""
    fluid_heat_capacity(cfg::SimulationConfig)

Return the function of temperature that gives the pore fluid heat capacity [J/(m^3 K)] of the
fluid heat term, for the thermal solve and for its time step limit. With
`thermodynamics.pore_properties = :temperature` it is the [`PoreFilling`](@ref) of the run.
"""
function fluid_heat_capacity(cfg::SimulationConfig)
    filling = pore_filling(cfg)
    filling === nothing || return filling
    tm_eff = effective_fluid_melting_temperature(cfg.thermodynamics)
    return T -> compute_rhocpfluidm(
        T,
        marker_property_mode;
        rhocpfluidm=cfg.materials.rhocpfluidm,
        tmfluidphase=tm_eff,
        rho_ice=cfg.thermodynamics.rho_ice,
    )
end

# Thermal energy equation assembly, solve, and convergence assessment step

"""
Restore step-start metal and silicate volatile arrays before each outer thermal iteration's metal segregation pass.

$(SIGNATURES)

Parameters
----------
state : SimulationState
    Mutable simulation state container.
cfg : SimulationConfig
    Simulation configuration.
ws : SimulationWorkspaces
    Pre-allocated solver and step-start snapshot workspaces.

Returns
-------
Nothing
"""
function _restore_segregation_step_start!(
    state::SimulationState, cfg::SimulationConfig, ws::SimulationWorkspaces
)::Nothing
    if haskey(state.markers.groups, :metal)
        metal = state.markers.groups.metal
        _sync_step_start_vec!(metal.Xfe_bulk, ws.Xfe_bulk_step_start)
        _sync_step_start_vec!(metal.Xfem, ws.Xfem_step_start)
        if tracks_metal_volatiles(cfg)
            _sync_step_start_vec!(metal.Xfe_H_m, ws.Xfe_H_m_step_start)
            _sync_step_start_vec!(metal.Xfe_C_m, ws.Xfe_C_m_step_start)
            _sync_step_start_vec!(metal.Xfe_N_m, ws.Xfe_N_m_step_start)
            _sync_step_start_vec!(metal.Xfe_S_m, ws.Xfe_S_m_step_start)
        end
    end
    if _sil_volatiles_tracked(cfg) && haskey(state.markers.groups, :volatiles)
        vols = state.markers.groups.volatiles
        _sync_step_start_vec!(vols.XH2Om, ws.XH2Om_step_start)
        _sync_step_start_vec!(vols.XCm, ws.XCm_step_start)
        _sync_step_start_vec!(vols.XNm, ws.XNm_step_start)
        _sync_step_start_vec!(vols.XSm, ws.XSm_step_start)
        _sync_step_start_vec!(vols.X_graphite_m, ws.X_graphite_m_step_start)
    end
    if cfg.redox.active && haskey(state.markers.groups, :redox)
        _sync_step_start_vec!(
            state.markers.groups.redox.nC_graphite_m, ws.nC_graphite_m_step_start
        )
    end
    return nothing
end

"""
Keep the FeO and the Fe(3+) in the silicate of a rock mix whose metal flowed.

$(SIGNATURES)

The redox state counts iron per kilogram of dry rock. The silicate of a marker keeps its own
composition, so these 2 amounts change with the mass share of the silicate in the rock.

# Arguments
- `state`: simulation state after the metal moved; `nFe2_m` and `nFe3_m` [mol/kg] change
- `cfg`: simulation configuration
- `ws`: simulation workspaces with the metal of the markers before the flow

# Returns
- `nothing`
"""
function _keep_silicate_iron!(
    state::SimulationState, cfg::SimulationConfig, ws::SimulationWorkspaces
)::Nothing
    (has_rock_mix(cfg) && cfg.redox.active) || return nothing
    (; core, groups) = state.markers
    (; metal, redox) = groups
    function silicate_share(share, S_ppm, rho_silicate)
        rho = metal_phase_density(S_ppm * 1.0e-6)
        return 1.0 - metal_volume_to_mass_fraction(share, rho, rho_silicate)
    end
    for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        rho_s = cfg.materials.rhosolidm[core.tm[m]]
        before = silicate_share(ws.Xfe_bulk_step_start[m], ws.Xfe_S_m_step_start[m], rho_s)
        before > 0.0 || continue
        ratio = silicate_share(metal.Xfe_bulk[m], metal.Xfe_S_m[m], rho_s) / before
        redox.nFe2_m[m] *= ratio
        redox.nFe3_m[m] *= ratio
    end
    return nothing
end

"""
Keep the rock of the markers for the next outer iteration, before metal moves in this one.

$(SIGNATURES)

# Arguments
- `state`: simulation state after the reaction of this iteration
- `ws`: simulation workspaces; `rock_before` takes the arrays

# Returns
- `nothing`
"""
function _keep_rock_before_exchange!(
    state::SimulationState, ws::SimulationWorkspaces
)::Nothing
    rock, core = ws.rock_before, state.markers.core
    for name in (:n_rock_m, :v_metal_m, :XWsolidm, :XWsolidm0, :phim)
        _sync_step_start_vec!(getfield(rock, name), getfield(core, name))
    end
    rock.water_budget = state.accumulators.water_budget
    rock.taken = true
    return nothing
end

"""
Give the markers back the rock from before the metal moved in the last outer iteration.

$(SIGNATURES)

Each iteration moves the metal from the start of the step again. `XWsolidm` gets the result of
the last reaction, from which the next one continues.

# Arguments
- `state`: simulation state, changed in place
- `cfg`: simulation configuration
- `ws`: simulation workspaces with `rock_before`

# Returns
- `nothing`
"""
function _restore_rock_before_exchange!(
    state::SimulationState, cfg::SimulationConfig, ws::SimulationWorkspaces
)::Nothing
    rock, core = ws.rock_before, state.markers.core
    rock.taken || return nothing
    for name in (:n_rock_m, :v_metal_m, :XWsolidm, :XWsolidm0, :phim)
        copyto!(getfield(core, name), getfield(rock, name))
    end
    copyto!(core.phinewm, rock.phim)
    metal = state.markers.groups.metal
    _sync_step_start_vec!(metal.Xfe_bulk, ws.Xfe_bulk_step_start)
    has_rock_mix(cfg) && _sync_step_start_vec!(metal.Xfe_S_m, ws.Xfe_S_m_step_start)
    state.accumulators.water_budget = rock.water_budget
    return nothing
end

"""
Carbon in the silicate of each marker [kg/kg]: dissolved, graphite, organic matter and, with
redox chemistry, the carbon of CO, CO2 and CH4.
"""
function _silicate_carbon(markers::MarkerArrays, redox_active::Bool)
    a = silicate_amounts(markers)
    carbon = zeros(length(markers))
    in_redox = redox_active ? M_C : 0.0
    for (amount, unit) in (
        (a.XCm, 1.0e-6),
        (a.X_graphite_m, 1.0),
        (a.X_refr_C_m, 1.0),
        (a.nC_graphite_m, in_redox),
        (a.nCO_m, in_redox),
        (a.nCO2_m, in_redox),
        (a.nCH4_m, in_redox),
    )
        amount === nothing || (carbon .+= unit .* amount)
    end
    return carbon
end

"""
Sum the iron, bound water and carbon of a rock mix with the weights of the metal flow.

$(SIGNATURES)

# Arguments
- `markers`: marker arrays with the amounts of silicate and metal
- `cfg`: simulation configuration

# Returns
- `NamedTuple`: all iron, oxidised iron, bound water and all carbon [kg, or kg/m in a planar
  body]. The carbon is that of the metal, dissolved in the silicate, graphite, organic matter and
  the gases.
"""
function _metal_flow_inventory(markers::MarkerArrays, cfg::SimulationConfig)
    (; core, groups) = markers
    geo = cfg.geometry
    ring = _amounts_without_ring(geo.spherical_metric, geo.spherical_flow)
    phi_d = dry_porosity(markers)
    silicate_carbon = _silicate_carbon(markers, cfg.redox.active)
    metal_iron = oxidised = bound = carbon = 0.0
    for m in eachindex(core.tm)
        core.tm[m] < 3 || continue
        depth = ring ? core.w3d_m[m] : 1.0
        n, v_metal = depth .* _solid_amounts(core, phi_d, m)
        silicate = n * VDˢ * cfg.materials.rhosolidm[core.tm[m]]
        w_S = groups.metal.Xfe_S_m[m] * 1.0e-6
        metal = v_metal * metal_phase_density(w_S)
        metal_iron += metal * (1.0 - w_S)
        oxidised += if cfg.redox.active
            redox = groups.redox
            (silicate + metal) * M_Fe * (redox.nFe2_m[m] + redox.nFe3_m[m])
        else
            silicate * groups.metal.w_Fe_silicate0_m[m]
        end
        bound += n * core.XWsolidm[m] * MH₂O
        carbon += silicate * silicate_carbon[m] + metal * groups.metal.Xfe_C_m[m] * 1.0e-6
    end
    return (; iron=metal_iron + oxidised, oxidised, bound, carbon)
end

"""
Relative changes in iron, bound water and carbon due to metal flow alone.

$(SIGNATURES)

# Arguments
- `before`, `after`: inventories before and after the exchange [kg or kg/m]

# Returns
- `NamedTuple`: signed changes relative to the initial amounts [-]. An empty reservoir
  gives zero if it stays empty and `missing` if it gains mass.
"""
function _metal_flow_change(before, after)
    return map(before, after) do a, b
        return iszero(a) ? (iszero(b) ? 0.0 : missing) : (b - a) / a
    end
end

"""
Give the markers that metal left or reached their new amounts, and count their water.

$(SIGNATURES)

Planar water flow counts the water of a marker per metre of depth, but with a spherical metric
the metal moves between rings of different length. The sum per metre then changes, and the change
counts as new water of the step.

# Arguments
- `state`: simulation state after the metal moved
- `cfg`: simulation configuration
- `ws`: simulation workspaces
- `XWsolidm_new`: hydrated fraction of the silicate after it moved [-]

# Returns
- `nothing`

# Throws
- `ErrorException`: if the reaction of these markers did not keep their water
"""
function _trade_moved_metal!(
    state::SimulationState,
    cfg::SimulationConfig,
    ws::SimulationWorkspaces,
    XWsolidm_new::Vector{Float64},
)::Nothing
    core, acc = state.markers.core, state.accumulators
    Xfe_bulk = state.markers.groups.metal.Xfe_bulk
    traded = filter(
        m -> _trades_rock(core, m, Xfe_bulk[m], XWsolidm_new), eachindex(core.tm)
    )
    _count_reaction_before_trade!(acc, core, cfg, traded)
    water() = rock_water_mass(core, core.XWsolidm, core.phinewm; markers=traded)
    before = water()
    trade_silicate_for_metal!(core, Xfe_bulk, XWsolidm_new)
    if cfg.geometry.spherical_metric && !cfg.geometry.spherical_flow
        wb = acc.water_budget
        acc.water_budget = (; wb..., new=wb.new + water() - before)
    end
    _keep_silicate_iron!(state, cfg, ws)
    return nothing
end

"""
Whether the melt segregation lets the gas that leaves the silicate melt into the pores.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- `Bool`: `true` with magma transport, exsolution and volatiles, and without magma degassing
"""
function _melt_gas_enters_pores(cfg::SimulationConfig)::Bool
    return cfg.magma_transport.active &&
           cfg.magma_transport.exsolution_active &&
           cfg.volatiles.active &&
           !cfg.magma_degassing.active
end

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
    marknum::Int;
    reset_volatiles::Bool=true,
)
    g = state.grids
    core = state.markers.core
    _sync_step_start_vec!(core.Fm, ws.Fm_step_start)

    exsolve_vols = _melt_gas_enters_pores(cfg)
    # The gas goes into `phinewm`, because the heat of this step counts with `phim`
    if exsolve_vols
        cfg.reaction.active || _sync_step_start_vec!(core.phinewm, core.phim)
        _sync_step_start_vec!(ws.phim_step_start, core.phinewm)
    end

    has_vols = haskey(state.markers.groups, :volatiles)
    F_extract_m = nothing
    if has_vols
        vols = state.markers.groups.volatiles
        _sync_step_start_vec!(vols.F_extract_m, ws.F_extract_m_step_start)
        if exsolve_vols && reset_volatiles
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

    gas_m = exsolve_vols ? zeros(length(core.tm)) : nothing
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
        phim=exsolve_vols ? core.phinewm : nothing,
        Xfe_bulk=Xfe_bulk_seg,
        cfg_volatiles=cfg.volatiles,
        spherical_metric=cfg.geometry.spherical_metric,
        w3d_m=core.w3d_m,
        workspace=ws.magma_segregation,
        spherical_flow=cfg.geometry.spherical_flow,
        gas_m=gas_m,
    )
    if exsolve_vols
        acc = state.accumulators
        gas = gas_water_mass(core, core.XWsolidm, gas_m)
        acc.water_budget = (; acc.water_budget..., melt_gas=gas)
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
Populate P-node rock pore-water volume fraction `(sum_{tm < 3} w_m phim[m]) / sum_all w_m`.

$(SIGNATURES)

# Arguments
- `phi_rock_p`: Output P-node rock porosity matrix [-].
- `w_scratch`: Scratch P-node weight accumulator matrix [-].
- `state`: Simulation state container (`SimulationState`).
- `coords`: Grid coordinates (`GridCoordinates`).
- `fixed`: Optional `Bool` mask of fixed P-nodes, or `nothing`.

# Returns
- `nothing`
"""
function _compute_rock_pore_fraction!(
    phi_rock_p::Matrix{Float64},
    w_scratch::Matrix{Float64},
    state::SimulationState,
    coords::GridCoordinates,
    fixed,
)::Nothing
    fill!(phi_rock_p, 0.0)
    marknum = length(state.markers)
    if marknum == 0
        @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
            (fixed !== nothing && fixed[i, j]) && continue
            phi_rock_p[i, j] = state.grids.PHI[i, j]
        end
        return nothing
    end
    fill!(w_scratch, 0.0)
    core = state.markers.core
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p
    @inbounds for m in 1:marknum
        i, j, w = fix_weights(
            core.xm[m],
            core.ym[m],
            xp_val,
            yp_val,
            dx_val,
            dy_val,
            jmin_p_val,
            jmax_p_val,
            imin_p_val,
            imax_p_val,
        )
        interpolate_add_to_grid!(i, j, w, 1.0, w_scratch)
        if core.tm[m] < 3
            interpolate_add_to_grid!(i, j, w, core.phim[m], phi_rock_p)
        end
    end
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        if fixed !== nothing && fixed[i, j]
            phi_rock_p[i, j] = 0.0
        elseif w_scratch[i, j] > 0.0
            phi_rock_p[i, j] *= inv(w_scratch[i, j])
        end
    end
    @views begin
        phi_rock_p[1, :] .= 0.0
        phi_rock_p[coords.Ny1, :] .= 0.0
        phi_rock_p[:, 1] .= 0.0
        phi_rock_p[:, coords.Nx1] .= 0.0
    end
    return nothing
end

"""
Add the change of the heat capacity of the pores to `Q_ice` and `C_ice`.

$(SIGNATURES)

`RHOCP` holds the pores at the temperature `tk1` of the start of the step. The heat from there to the
iterate `tk_iter` differs from this by [`excess_pore_heat`](@ref), which goes into `Q_ice`. Its slope
goes into `C_ice` and is negative where the pores store less heat than at the start.

# Arguments
- `ws_th`: thermal workspace with the porosity `phi_rock_p` of the nodes; `Q_ice` [W/m^3] and `C_ice`
  [J/(m^3 K)] change in place
- `tk1`, `tk_iter`: temperature of the nodes at the start of the step and in this pass [K]
- `coords`: grid coordinates
- `filling`: ice and water of the pores
- `fixed`: Bool mask of the P nodes with a fixed temperature, or `nothing`
- `dt`: time step [s]

# Returns
- `nothing`

# Throws
- `DomainError`: if a node temperature is not positive and finite
"""
function _add_pore_heat_terms!(
    ws_th::ThermalLSEWorkspace,
    tk1::Matrix{Float64},
    tk_iter::Matrix{Float64},
    coords::GridCoordinates,
    filling::PoreFilling,
    fixed,
    dt::Float64,
)::Nothing
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        phi, T1, T = ws_th.phi_rock_p[i, j], tk1[i, j], tk_iter[i, j]
        (phi > 0.0 && T != T1) || continue
        fixed !== nothing && fixed[i, j] && continue
        ws_th.C_ice[i, j] += phi * (filling(T) - filling(T1))
        ws_th.Q_ice[i, j] -= phi * excess_pore_heat(filling, T1, T) / dt
    end
    return nothing
end

"""
Populate conservative pore-ice fusion source `Q_ice` and linearized `C_extra` at pass `titer`.

$(SIGNATURES)

# Arguments
- `ws`: Preallocated simulation workspaces (`SimulationWorkspaces`).
- `state`: Simulation state container (`SimulationState`).
- `coords`: Grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `fixed`: Optional `Bool` mask of fixed P-nodes, or `nothing`.
- `pore_water`: Whether markers hold pore water (`Bool`).
- `titer`: Current outer thermochemical iteration index (`Int`).

# Returns
- `nothing`
"""
function _prepare_thermal_phase_terms!(
    ws::SimulationWorkspaces,
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    fixed,
    pore_water::Bool,
    titer::Int,
)::Nothing
    g = state.grids
    ws_th = ws.thermal
    if titer == 1
        ws_th.dt_prev_cut = NaN
        ws_th.maxDT_prev_cut = NaN
    end
    tk_src = titer == 1 ? g.tk1 : g.tk2
    fill!(ws_th.Q_ice, 0.0)
    fill!(ws_th.C_ice, 0.0)
    fill!(ws_th.C_extra, 0.0)
    if !pore_water
        copyto!(ws_th.tk2_prev_iter, tk_src)
        return nothing
    end

    filling = pore_filling(cfg)
    if titer == 1 && (cfg.thermodynamics.ice_latent_heat || filling !== nothing)
        _compute_rock_pore_fraction!(
            ws_th.phi_rock_p, ws_th.w_rock_sum, state, coords, fixed
        )
    end
    if cfg.thermodynamics.ice_latent_heat
        T_lo = effective_fluid_melting_temperature(cfg.thermodynamics)
        dT_i = cfg.thermodynamics.dT_ice
        T_hi = T_lo + dT_i
        rho_L = cfg.thermodynamics.rho_ice * cfg.thermodynamics.Lᶠ
        inv_dt = inv(state.dt)
        inv_dTi = inv(dT_i)
        @inbounds for j in 1:(coords.Nx1), i in 1:(coords.Ny1)
            T_k = tk_src[i, j]
            ws_th.tk2_prev_iter[i, j] = T_k
            (1 < i < coords.Ny1 && 1 < j < coords.Nx1) || continue
            (fixed !== nothing && fixed[i, j]) && continue
            L_vol = ws_th.phi_rock_p[i, j] * rho_L
            L_vol > 0.0 || continue
            T_n = g.tk1[i, j]
            f_n = compute_ice_liquid_fraction(T_n; tmfluidphase=T_lo, dT_ice=dT_i)
            r_now = T_k <= T_lo ? Int8(-1) : (T_k >= T_hi ? Int8(1) : Int8(0))
            reg = if titer == 1
                r_now
            else
                r_prev = ws_th.ice_regime[i, j]
                if (r_prev == Int8(-1) && r_now == Int8(1)) ||
                    (r_prev == Int8(1) && r_now == Int8(-1))
                    Int8(0)
                else
                    r_now
                end
            end
            ws_th.ice_regime[i, j] = reg
            if reg == Int8(-1)
                ws_th.C_ice[i, j] = 0.0
                ws_th.Q_ice[i, j] = -L_vol * (0.0 - f_n) * inv_dt
            elseif reg == Int8(1)
                ws_th.C_ice[i, j] = 0.0
                ws_th.Q_ice[i, j] = -L_vol * (1.0 - f_n) * inv_dt
            else
                ws_th.C_ice[i, j] = L_vol * inv_dTi
                f_lin = (T_k - T_lo) * inv_dTi
                ws_th.Q_ice[i, j] = -L_vol * (f_lin - f_n) * inv_dt
            end
        end
    else
        copyto!(ws_th.tk2_prev_iter, tk_src)
    end
    filling === nothing ||
        _add_pore_heat_terms!(ws_th, g.tk1, tk_src, coords, filling, fixed, state.dt)

    rxn_on = cfg.reaction.active
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        (fixed !== nothing && fixed[i, j]) && continue
        ws_th.C_extra[i, j] = ws_th.C_ice[i, j] + (rxn_on ? ws_th.C_rxn[i, j] : 0.0)
    end
    return nothing
end

"""
Evaluate interior temperature and phase-enthalpy residuals and nonlinear coupling activity.

$(SIGNATURES)

# Arguments
- `g`: Staggered grid arrays (`GridArrays`).
- `ws_th`: Thermal linear-system workspace (`ThermalLSEWorkspace`).
- `coords`: Grid coordinates (`GridCoordinates`).
- `cfg`: Simulation configuration (`SimulationConfig`).
- `fixed`: Optional `Bool` mask of fixed P-nodes, or `nothing`.
- `pore_water`: Whether markers hold pore water (`Bool`).
- `dt`: Timestep duration used by the thermal linear solve [s].

# Returns
- `(tkerr, phase_err_max, nonlinear_active)`: Combined temperature/enthalpy residual [K], phase-enthalpy residual [K], and activity flag.
"""
function _assess_thermal_nonlinear_state(
    g,
    ws_th::ThermalLSEWorkspace,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    fixed,
    pore_water::Bool,
    dt::Float64,
)
    tkerr = 0.0
    phase_err_max = 0.0
    rxn_dT_max = 0.0
    ice_active = false
    hyd_crossed = false
    T_m = effective_fluid_melting_temperature(cfg.thermodynamics)
    dT_i = cfg.thermodynamics.dT_ice
    rho_L = cfg.thermodynamics.rho_ice * cfg.thermodynamics.Lᶠ
    melting = cfg.thermodynamics.ice_latent_heat
    filling = pore_filling(cfg)
    ice_on = pore_water && (melting || filling !== nothing)
    rxn_on = pore_water && cfg.reaction.active
    hyd_on = rxn_on && cfg.reaction.hydration_active
    T_hyd_min = hydration_temperature_threshold(cfg.thermodynamics)

    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        (fixed !== nothing && fixed[i, j]) && continue
        T_new = g.tk2[i, j]
        (!isfinite(T_new) || T_new <= 0.0) && return Inf, Inf, true
        T_prev = ws_th.tk2_prev_iter[i, j]
        dT_iter = abs(T_new - T_prev)
        inv_rhocp = inv(max(g.RHOCP[i, j], 1.0))
        rxn_err_K = rxn_on ? (ws_th.C_rxn[i, j] * dT_iter * inv_rhocp) : 0.0
        if rxn_on
            rxn_dT_max = max(rxn_dT_max, abs(g.DHP[i, j]) * dt * inv_rhocp)
        end
        ice_err_K = 0.0
        if ice_on && ws_th.phi_rock_p[i, j] > 0.0
            L_vol = melting ? ws_th.phi_rock_p[i, j] * rho_L : 0.0
            f_new = compute_ice_liquid_fraction(T_new; tmfluidphase=T_m, dT_ice=dT_i)
            f_n = compute_ice_liquid_fraction(g.tk1[i, j]; tmfluidphase=T_m, dT_ice=dT_i)
            applied_dH = ws_th.Q_ice[i, j] * dt - ws_th.C_ice[i, j] * (T_new - T_prev)
            exact_dH = -L_vol * (f_new - f_n)
            if filling !== nothing
                exact_dH -=
                    ws_th.phi_rock_p[i, j] * excess_pore_heat(filling, g.tk1[i, j], T_new)
            end
            ice_err_K = abs(applied_dH - exact_dH) * inv_rhocp
            # Where no ice melts, a heat below the tolerance needs no other pass
            if filling !== nothing
                f_prev = compute_ice_liquid_fraction(T_prev; tmfluidphase=T_m, dT_ice=dT_i)
                changes = f_new != f_n || f_prev != f_n || 0.0 < f_prev < 1.0
                ice_active |= (melting && changes) || ice_err_K > cfg.reaction.tkerrmax
            elseif abs(f_new - f_n) > 0.0 ||
                abs(ws_th.Q_ice[i, j]) > 0.0 ||
                ws_th.C_ice[i, j] > 0.0 ||
                ice_err_K > 0.0
                ice_active = true
            end
        end
        phase_err = max(ice_err_K, rxn_err_K)
        phase_err_max = max(phase_err_max, phase_err)
        tkerr = max(tkerr, dT_iter, phase_err)
        if hyd_on && ((T_prev <= T_hyd_min < T_new) || (T_new <= T_hyd_min < T_prev))
            hyd_crossed = true
        end
    end
    rxn_active =
        rxn_on && (rxn_dT_max > 0.01 * cfg.reaction.tkerrmax || maximum(ws_th.C_rxn) > 0.0)
    return tkerr, phase_err_max, (ice_active || hyd_crossed || rxn_active)
end

"""
Set each node to the temperature of the heat that the last pass of the thermal solve gave it.

$(SIGNATURES)

The pass takes the heat of the pores as linear around its iterate, which leaves an error in each step
below `reaction.tkerrmax`. The enthalpy of the rock and its pores turns the given heat into a
temperature without this error, so small errors do not add up over the steps.

# Arguments
- `state`: simulation state; `tk2` and `DT` of its nodes change [K]
- `ws_th`: thermal workspace of the pass, with `Q_ice`, `C_ice`, `tk2_prev_iter` and `phi_rock_p`
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `fixed`: Bool mask of the P nodes with a fixed temperature, or `nothing`

# Returns
- `nothing`

# Throws
- `DomainError`: if no positive temperature has the heat of a node
"""
function _close_pore_heat!(
    state::SimulationState,
    ws_th::ThermalLSEWorkspace,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    fixed,
)::Nothing
    filling = pore_filling(cfg)
    (filling === nothing || !has_pore_water(state.markers)) && return nothing
    g, dt = state.grids, state.dt
    th = cfg.thermodynamics
    fusion = th.ice_latent_heat ? th.rho_ice * th.Lᶠ : 0.0
    @inbounds for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
        phi, T1, T = ws_th.phi_rock_p[i, j], g.tk1[i, j], g.tk2[i, j]
        phi > 0.0 || continue
        fixed !== nothing && fixed[i, j] && continue
        C = g.RHOCP[i, j]
        to_pores =
            ws_th.C_ice[i, j] * (T - ws_th.tk2_prev_iter[i, j]) - ws_th.Q_ice[i, j] * dt
        iszero(T - T1) && iszero(to_pores) && continue
        rock = (; a=phi / C, T0=T1, latent=phi * fusion / C)
        H = pore_enthalpy(filling, T1; rock...) + (T - T1) + to_pores / C
        g.tk2[i, j] = pore_enthalpy_temperature(filling, H; rock...)
    end
    # The nodes outside the edges of the box copy the nodes inside, as in the solve
    apply_insulating_boundary_conditions!(g.tk2)
    @. g.DT = g.tk2 - g.tk1
    return nothing
end

"""
Close the heat of the pores after the last pass, and take the pass back if it breaks a limit.

$(SIGNATURES)

[`_close_pore_heat!`](@ref) can make the largest change of a node larger than `time.DTmax`. The step
then goes on with a smaller length, as after a pass that breaks the limit itself. It can also move a
node to more than `reaction.tkerrmax` from the last iterate. The step then takes another pass.

# Arguments
- `state`, `ws_th`, `coords`, `cfg`, `fixed`: see [`_close_pore_heat!`](@ref)
- `titer`: Number of the pass
- `outcome`: Result of [`solve_thermal_energy!`](@ref) before the correction

# Returns
- `outcome`, with the values of the corrected temperatures if the pass had converged

# Throws
- `DomainError`: if no positive temperature has the heat of a node
"""
function _accept_pore_heat!(
    state::SimulationState,
    ws_th::ThermalLSEWorkspace,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    fixed,
    titer::Int,
    outcome::NamedTuple,
)
    outcome.thermochemical_converged && pore_filling(cfg) !== nothing || return outcome
    _close_pore_heat!(state, ws_th, coords, cfg, fixed)
    maxDTcurrent = maximum(abs, state.grids.DT)
    DTmax = cfg.time.DTmax
    dt_next = finalize_thermochemical_iteration_pass(maxDTcurrent, state.dt, titer, DTmax)
    cut = maxDTcurrent > DTmax
    # A first pass without phase change converges with any distance from its start
    (tkerr, limit) = (outcome.tkerr, cfg.reaction.tkerrmax)
    if tkerr < limit
        T, T_last = state.grids.tk2, ws_th.tk2_prev_iter
        for j in 2:(coords.Nx1 - 1), i in 2:(coords.Ny1 - 1)
            fixed !== nothing && fixed[i, j] && continue
            tkerr = max(tkerr, abs(T[i, j] - T_last[i, j]))
        end
    end
    open_pass = outcome.tkerr < limit <= tkerr
    return (;
        outcome...,
        thermochemical_converged=(!cut && !open_pass),
        maxDTcurrent,
        dt_next,
        dt_reduced_by_maxDT=cut,
        tkerr,
    )
end

"""
Compute metal flow and its heat source for one thermal iteration.

$(SIGNATURES)

# Arguments
- `state`: current grids and markers
- `coords`: grid coordinates in m
- `cfg`: simulation configuration
- `ws`: work arrays with the marker fields at the start of the step

# Returns
- `NamedTuple`: `relative_change` of all iron, oxidised iron, bound water and all carbon [-], and
  `total_carbon` after the flow [kg, or kg/m in a planar body]. `nothing` without a rock mix or
  without exchange.
"""
function _run_metal_segregation_step!(state, coords, cfg, ws)
    g = state.grids
    core = state.markers.core
    marknum = length(state.markers)
    metal_balance = nothing
    metal = state.markers.groups.metal
    _restore_segregation_step_start!(state, cfg, ws)
    has_vols = haskey(state.markers.groups, :volatiles)
    vols = has_vols ? state.markers.groups.volatiles : nothing
    has_redox = cfg.redox.active && haskey(state.markers.groups, :redox)
    nC_gr = has_redox ? state.markers.groups.redox.nC_graphite_m : nothing
    _keep_rock_before_exchange!(state, ws)
    XWsolidm_new = copy(core.XWsolidm)
    before = has_rock_mix(cfg) ? _metal_flow_inventory(state.markers, cfg) : nothing
    geo = cfg.geometry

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
        rock_mix_active=has_rock_mix(cfg),
        Xfe_H_m=metal.Xfe_H_m,
        Xfe_C_m=metal.Xfe_C_m,
        Xfe_N_m=metal.Xfe_N_m,
        Xfe_S_m=metal.Xfe_S_m,
        XH2Om=vols !== nothing ? vols.XH2Om : nothing,
        XCm=vols !== nothing ? vols.XCm : nothing,
        XNm=vols !== nothing ? vols.XNm : nothing,
        XSm=vols !== nothing ? vols.XSm : nothing,
        X_graphite_m=vols !== nothing ? vols.X_graphite_m : nothing,
        nC_graphite_m=nC_gr,
        spherical_metric=cfg.geometry.spherical_metric,
        w3d_m=core.w3d_m,
        phi_dry=dry_porosity(state.markers),
        solid_depth_m=dry_solid_depths(
            core, coords; geo.spherical_metric, geo.spherical_flow
        ),
        rock_depth_m=rock_depths(core, coords; geo.spherical_metric, geo.spherical_flow),
        XWsolidm=XWsolidm_new,
        workspace=ws.metal_segregation,
    )
    if seg_res.n_subcycles > 0
        _trade_moved_metal!(state, cfg, ws, XWsolidm_new)
        if before !== nothing
            after = _metal_flow_inventory(state.markers, cfg)
            relative_change = _metal_flow_change(before, after)
            metal_balance = (; relative_change, total_carbon=after.carbon)
        end
    end
    state.accumulators.max_v_seg_prev = seg_res.max_v_char
    return metal_balance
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

    metal_balance = nothing
    if coreformation_active_val && haskey(state.markers.groups, :metal)
        metal_balance = _run_metal_segregation_step!(state, coords, cfg, ws)
    end

    if cfg.venting.active && cfg.venting.latent_cooling
        # The vents take liquid water, which has its heat of fusion already
        L_evaporation = cfg.venting.L_sublimation - cfg.thermodynamics.Lᶠ
        @. g.Q_lat_grid = -L_evaporation * cfg.materials.rhofluidm[2] * g.S_vent_grid
    else
        fill!(g.Q_lat_grid, 0.0)
    end

    magma_active_val = cfg.magma_transport.active
    if magma_active_val
        metal_seg_ran = coreformation_active_val && haskey(state.markers.groups, :metal)
        _run_magma_segregation_step!(
            state, coords, cfg, ws, marknum; reset_volatiles=(!metal_seg_ran)
        )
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
            g.Q_fluid_grid,
            g.tk1,
            g.qxD,
            g.qyD,
            fluid_heat_capacity(cfg);
            coords=coords,
            spherical_flow=cfg.geometry.spherical_flow,
            xcenter=state.accumulators.xcenter,
            ycenter=state.accumulators.ycenter,
        )
    else
        fill!(g.Q_fluid_grid, 0.0)
    end

    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    _prepare_thermal_phase_terms!(ws, state, coords, cfg, fixed, pore_water, titer)
    c_extra_arg = any(!iszero, ws.thermal.C_extra) ? ws.thermal.C_extra : nothing
    stores_heat = pore_heat_storage(state.markers, cfg) !== nothing
    q_ice_arg = stores_heat ? ws.thermal.Q_ice : nothing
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
        C_extra=c_extra_arg,
        tk_iter=ws.thermal.tk2_prev_iter,
        Q_ice=q_ice_arg,
        workspace=ws.thermal,
        fixed=fixed,
    )

    if cfg.solver.hydromech_solver == :matrix_free
        op_thermal = MatrixFreeThermalOperator(
            g.RHOCP, g.KX, g.KY, state.dt; coords=coords, fixed=fixed, C_extra=c_extra_arg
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
        ws.thermal_cache = _solve_direct_lse!(
            ws.ST, LT.cscmatrix, ws.RT, ws.thermal_cache, cfg.solver, :thermal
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

    tkerr, phase_err_max, nonlinear_active = _assess_thermal_nonlinear_state(
        g, ws.thermal, coords, cfg, fixed, pore_water, state.dt
    )
    use_secant_cut =
        nonlinear_active &&
        phase_err_max <= max(cfg.reaction.tkerrmax, 0.05 * cfg.time.DTmax)
    dt_next = finalize_thermochemical_iteration_pass(
        maxDTcurrent,
        state.dt,
        titer,
        cfg.time.DTmax;
        dt_prev_cut=(use_secant_cut ? ws.thermal.dt_prev_cut : NaN),
        maxDT_prev_cut=(use_secant_cut ? ws.thermal.maxDT_prev_cut : NaN),
    )
    dt_reduced_by_maxDT = (dt_next < state.dt)
    if dt_reduced_by_maxDT && use_secant_cut
        ws.thermal.dt_prev_cut = state.dt
        ws.thermal.maxDT_prev_cut = maxDTcurrent
    end
    pf_prev_ref = pore_water ? ws.hydromech.pf_prev_iter : g.pf
    pferr = 0.0
    @inbounds for k in eachindex(g.pf, pf_prev_ref)
        pferr = max(pferr, abs(g.pf[k] - pf_prev_ref[k]))
    end
    thermochemical_converged = compute_thermochemical_iteration_outcome(
        g.DMP,
        g.pf,
        pf_prev_ref,
        titer;
        pferrmax=cfg.reaction.pferrmax,
        maxDTcurrent=maxDTcurrent,
        DTmax=cfg.time.DTmax,
        tkerr=tkerr,
        tkerrmax=cfg.reaction.tkerrmax,
        thermal_nonlinear_active=nonlinear_active,
        pferr=pferr,
    )
    outcome = (;
        thermochemical_converged,
        maxDTcurrent,
        dt_next,
        dt_reduced_by_maxDT,
        tkerr,
        pferr,
        metal_balance,
    )
    return _accept_pore_heat!(state, ws.thermal, coords, cfg, fixed, titer, outcome)
end
