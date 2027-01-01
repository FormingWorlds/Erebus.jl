# Hydrofracture venting, volatile drainage, and magma ocean degassing step

"""
    vent_and_degas!(state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig; Fm_step_start=nothing, phi_step_start=nothing, phi_before_melt=nothing, liquid_m=nothing)

Advance marker thermal state, pore water flow, hydrofracture venting, and magma ocean volatile degassing.

`Fm_step_start` is the melt fraction of the markers at the start of the step [-],
`phi_step_start` the porosity that the heat of the step counts with
([`porosity_at_step_start`](@ref)) [-], and `phi_before_melt` their porosity before gas from melt
entered the pores [-]. Without `phi_step_start` the heat counts with `phim`. `liquid_m` is the
melted fraction of their pore water that the vent rate of the step belongs to [-]. Without it the
present temperature of the markers gives it, so a caller that has run `diffuse_and_update_markers!`
must pass it.

# Mutates:
- `state.markers.groups.porosity` (if `porosity.model = :henke2012`)
- `state.markers.core.XWsolidm0`
- `state.markers.core.phim`
- `state.markers.core.tkm`
- `state.markers.core.tm`
- `state.markers.core.w3d_m`
- `state.accumulators.water_budget`
- `state.markers.volatiles` (if active)
- `state.markers.metal` (if active)
- `state.accumulators.M_vent_total`
- `state.accumulators.M_vent_H2O_total`
- `state.accumulators.M_vent_C_total`
- `state.accumulators.M_vent_N_total`
- `state.accumulators.M_vent_S_total`
- `state.transfers`
- `state.grids.S_vent_grid`

# Returns:
- `NamedTuple`: `(; delta_m_vent_3d, vented_vols, degas_rates)`
"""
function vent_and_degas!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig;
    Fm_step_start=nothing,
    phi_step_start::Union{Nothing,Vector{Float64}}=nothing,
    phi_before_melt::Union{Nothing,Vector{Float64}}=nothing,
    liquid_m::Union{Nothing,Vector{Float64}}=nothing,
)
    marknum = length(state.markers)
    if marknum == 0
        return (; delta_m_vent_3d=0.0, vented_vols=nothing, degas_rates=nothing)
    end

    markers = state.markers
    grids = state.grids
    acc = state.accumulators
    transfer_log = state.transfers
    atm_state = state.atm

    xm = markers.core.xm
    ym = markers.core.ym
    tm = markers.core.tm
    tkm = markers.core.tkm
    phim = markers.core.phim
    phinewm = markers.core.phinewm
    XWsolidm = markers.core.XWsolidm
    XWsolidm0 = markers.core.XWsolidm0
    w3d_m = markers.core.w3d_m

    has_metal = haskey(markers.groups, :metal)
    Xfem = has_metal ? markers.groups.metal.Xfem : nothing
    Xfem0 = has_metal ? markers.groups.metal.Xfem0 : nothing
    Xfe_bulk = has_metal ? markers.groups.metal.Xfe_bulk : nothing
    Fm = markers.core.Fm
    has_redox = haskey(markers.groups, :redox)
    redox_props = has_redox ? markers.groups.redox : nothing

    has_vols = haskey(markers.groups, :volatiles)
    XH2Om = has_vols ? markers.groups.volatiles.XH2Om : nothing
    XCm = has_vols ? markers.groups.volatiles.XCm : nothing
    XNm = has_vols ? markers.groups.volatiles.XNm : nothing
    XSm = has_vols ? markers.groups.volatiles.XSm : nothing
    X_graphite_m = has_vols ? markers.groups.volatiles.X_graphite_m : nothing

    dt = state.dt
    timestep = state.timestep
    timesum = state.timesum
    rplanet_val = acc.rplanet
    xcenter_val = acc.xcenter
    ycenter_val = acc.ycenter
    P_amb_eff = acc.P_amb

    T_amb, _, _ = compute_ambient_conditions(
        timesum, cfg.disk; yearlength=cfg.time.yearlength
    )

    phimin_val = cfg.poroelasticity.phimin
    phimax_val = cfg.poroelasticity.phimax
    rhofluidm = cfg.materials.rhofluidm

    DT = grids.DT
    tk2 = grids.tk2
    S_vent_grid = grids.S_vent_grid

    # Without venting no rate in the grid array may take water from the markers
    cfg.venting.active || fill!(S_vent_grid, 0.0)
    pore_water = has_pore_water(markers)
    pore_water && _count_reaction_water!(acc, markers.core, cfg, phi_before_melt)

    # The first temperature of rock with pore ice belongs to the porosity at the step start
    T_first = if timestep == 1
        _first_ice_temperatures(state, coords, cfg, phi_step_start)
    else
        nothing
    end

    # Advance thermal state and pore water
    phim .= phinewm
    counts_metal =
        cfg.coreformation.percolation_active ||
        cfg.coreformation.settling_active ||
        cfg.metal_partition.active
    counts_metal && Xfem !== nothing && Xfem0 !== nothing && (Xfem0 .= Xfem)

    if length(w3d_m) != marknum
        resize!(markers.core.w3d_m, marknum)
        for m in 1:marknum
            markers.core.w3d_m[m] = marker_out_of_plane_length(
                xm[m], ym[m], xcenter_val, ycenter_val
            )
        end
        w3d_m = markers.core.w3d_m
    end

    solid_share_m = dry_solid_shares(markers, coords; cfg.geometry.spherical_flow)

    vents_water = pore_water && cfg.venting.active
    if vents_water && liquid_m === nothing
        liquid_m = pore_liquid_fractions!(Float64[], markers, cfg)
    end
    pore_loss = if pore_water
        pore_water_loss(
            markers.core,
            grids.qxD,
            grids.qyD,
            S_vent_grid,
            dt;
            coords=coords,
            phimin=phimin_val,
            spherical_flow=cfg.geometry.spherical_flow,
            xcenter=xcenter_val,
            ycenter=ycenter_val,
            liquid_m=vents_water ? liquid_m : nothing,
        )
    else
        nothing
    end
    marker_results = advance_marker_thermo_porosity_venting!(
        xm,
        ym,
        tm,
        tkm,
        phim,
        DT,
        tk2,
        dt,
        timestep,
        marknum;
        coords=coords,
        phimin=phimin_val,
        phimax=phimax_val,
        venting=cfg.venting.active,
        S_vent_grid=S_vent_grid,
        rhofluidcur=rhofluidm[2],
        ret_cfg=cfg.retention,
        XH2Om=cfg.volatiles.active ? XH2Om : nothing,
        XCm=cfg.volatiles.active ? XCm : nothing,
        XNm=cfg.volatiles.active ? XNm : nothing,
        XSm=cfg.volatiles.active ? XSm : nothing,
        rhosolid=cfg.materials.rhosolidm,
        Fm=Fm,
        redox_props=redox_props,
        w3d_m=w3d_m,
        Xfe_bulk=Xfe_bulk,
        solid_share_m=solid_share_m,
        pore_loss=pore_loss,
        n_rock_m=markers.core.n_rock_m,
        v_metal_m=markers.core.v_metal_m,
        XWsolidm=XWsolidm,
        spherical_flow=cfg.geometry.spherical_flow,
        transfer_log_mode=cfg.output.transfer_log_mode,
        T_first=T_first,
    )
    ice = if vents_water && cfg.thermodynamics.ice_latent_heat
        pore_heat_storage(markers, cfg)
    else
        nothing
    end
    ice === nothing || _melt_vented_ice!(
        state,
        marker_results,
        pore_loss.inflow,
        coords,
        cfg,
        ice;
        T_disk=T_amb,
        Xfe_bulk=Xfe_bulk,
    )
    append!(transfer_log, marker_results.records)
    # The history reads the temperature at the end of the step, as the reaction does
    record_hydration_history!(markers)
    XWsolidm0 .= XWsolidm
    pore_water && _count_moved_water!(acc, markers.core, pore_loss, marker_results.V_cutoff)
    if haskey(markers.groups, :porosity)
        pg = markers.groups.porosity
        ncap = advance_marker_dry_porosity!(
            pg,
            xm,
            ym,
            tm,
            tkm,
            grids.pr,
            dt;
            coords=coords,
            psurface=cfg.geometry.psurface,
            porosity=cfg.porosity,
        )
        ncap > 0 && @warn "Dry porosity: $ncap markers reached the sintering substep cap"
    end

    delta_m_vent_3d = marker_results.delta_m_vent_3d
    vented_vols = marker_results.vented_vols

    if cfg.venting.active
        acc.M_vent_total += delta_m_vent_3d
    end
    if vented_vols !== nothing && (
        cfg.venting.active ||
        (cfg.retention.active && cfg.retention.venting_drainage_active)
    )
        acc.M_vent_H2O_total += vented_vols.M_vent_H2O_3d
        acc.M_vent_C_total += vented_vols.M_vent_C_3d
        acc.M_vent_N_total += vented_vols.M_vent_N_3d
        acc.M_vent_S_total += vented_vols.M_vent_S_3d
    end

    # Surface degassing from magma ocean
    degas_rates = if cfg.magma_degassing.active && XH2Om !== nothing && Fm !== nothing
        p_surf_mo =
            if (cfg.atmosphere.active && atm_state !== nothing && atm_state.P_surf > 0.0)
                atm_state.P_surf
            else
                P_amb_eff
            end
        fO2_diw_mo = compute_surface_mean_delta_iw(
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
        v_m = marker_area(coords)
        Fm_prev = Fm_step_start !== nothing ? Fm_step_start : Fm

        T_melt_ref = _compute_degas_zone_melt_temperature(
            markers,
            cfg,
            xcenter_val,
            ycenter_val,
            rplanet_val,
            v_m,
            marknum;
            solid_share_m=solid_share_m,
        )

        if cfg.magma_degassing.mode === :dynamic_flux
            degas_res = degas_magma_ocean_markers!(
                xm,
                ym,
                tm,
                tkm,
                Fm,
                Fm_prev,
                XH2Om,
                XCm,
                XNm,
                XSm,
                marknum,
                dt,
                p_surf_mo,
                rplanet_val,
                cfg.magma_degassing,
                T_melt_ref;
                xcenter=xcenter_val,
                ycenter=ycenter_val,
                w3d_m=w3d_m,
                rho_solid=cfg.materials.rhosolidm[1],
                marker_volume=v_m,
                delta_IW=fO2_diw_mo,
                volatiles=cfg.volatiles,
                retention_cfg=cfg.retention,
                step=timestep,
                Xfe_bulk=Xfe_bulk,
                solid_share_m=solid_share_m,
                X_graphite_m=cfg.redox.active ? nothing : X_graphite_m,
                redox_props=cfg.redox.active ? redox_props : nothing,
            )
            _append_transfer_records!(
                transfer_log, degas_res.records, cfg.output.transfer_log_mode
            )
            if cfg.atmosphere.active
                if atm_state !== nothing
                    atm_state.dO_buffer -= degas_res.dO_buffer
                    atm_state.m_graphite += degas_res.m_graphite
                end
                to_element_inventory(SpeciesInventory(degas_res.rates))
            else
                degas_res.rates
            end
        elseif cfg.atmosphere.active && atm_state !== nothing
            _degas_magma_ocean_equilibrium!(
                state,
                coords,
                cfg,
                atm_state,
                fO2_diw_mo,
                T_amb,
                v_m,
                marknum;
                solid_share_m=solid_share_m,
            )
        else
            nothing
        end
    else
        nothing
    end

    return (;
        delta_m_vent_3d=delta_m_vent_3d, vented_vols=vented_vols, degas_rates=degas_rates
    )
end

"""
Share of ice in the water that the Darcy flow brings into the cell of each P node.

$(SIGNATURES)

The flow moves the pore water of a cell as it is, liquid and ice. The share is the mean over the
cells upstream, weighted with the fluxes through their faces.

# Arguments
- `state`: simulation state after the marker update; `phinewm` holds the porosity before the flow
- `frozen_m`: share of ice in the pore water of each marker [-]
- `coords`: grid coordinates
- `spherical_flow`: whether the flow is that of a sphere (else planar)

# Returns
- `Matrix{Float64}`: share of ice at the P nodes [-], 0 without inflow
"""
function _inflow_ice_share(
    state::SimulationState,
    frozen_m::Vector{Float64},
    coords::GridCoordinates,
    spherical_flow::Bool,
)::Matrix{Float64}
    acc, qxD, qyD = state.accumulators, state.grids.qxD, state.grids.qyD
    frozen, share = zero(state.grids.tk2), zero(state.grids.tk2)
    pore_water_share!(frozen, state.markers.core, frozen_m, coords)
    @inbounds for j in 2:coords.Nx, i in 2:coords.Ny
        faces = _face_inflows(
            qxD, qyD, i, j, coords, spherical_flow, acc.xcenter, acc.ycenter
        )
        inflow = sum(faces)
        inflow > 0.0 || continue
        upstream = (frozen[i, j - 1], frozen[i, j + 1], frozen[i - 1, j], frozen[i + 1, j])
        share[i, j] = sum(faces .* upstream) / inflow
    end
    return share
end

"""
Take the heat of fusion of the water that the vents took from the rock that still holds ice.

$(SIGNATURES)

The temperature of a marker sets the melted fraction `f` of its pore water. At a constant
temperature the volume `dV` that leaves the pores would take the ice `(1 - f) dV` with it. A
vent takes liquid water only, so this ice stays: the marker gives its heat of fusion, cools, and
its water and ice again agree with its temperature. Where the flow replaces vented water in the
same step, the marker melts the ice that came with the flow, and no ice of its own.

This follows the thermal solve. A marker that froze in the same step gives back the heat of the
water that left as liquid, and the limit of the temperature change per step does not include this.
No marker cools below the temperature of the disk; heat that would cool it further is not taken.

# Arguments
- `state`: simulation state after the vents took their water; `tkm` of the markers changes
- `water`: result of [`advance_marker_thermo_porosity_venting!`](@ref) with the volumes
  `vented_own_m` and `vented_flow_m` of each marker [m^3], or [m^2] with planar flow.
  For liquid nodes the part `vented_node_m` of the flow has its own weights `through` [-].
- `inflow`: inflow per pore volume at nodes with ice or unknown phase [-]
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `ice`: result of [`pore_heat_storage`](@ref) or [`pore_ice_melting`](@ref); the heat capacity of the
  pores comes from `cfg`

# Keywords
- `T_disk`: temperature of the disk around the body [K]
- `Xfe_bulk`: metal share of the dry solid of each marker [-], or `nothing` for rock without metal

# Returns
- `nothing`

# Throws
- `DimensionMismatch`: if `water` or `Xfe_bulk` does not have 1 value per marker, or `inflow` 1
  value per P node
- `DomainError`: if the temperature of a rock marker is not positive and finite, or if a marker
  gives water of the flow without an inflow
"""
function _melt_vented_ice!(
    state::SimulationState,
    water::NamedTuple,
    inflow::Matrix{Float64},
    coords::GridCoordinates,
    cfg::SimulationConfig,
    ice::NamedTuple;
    T_disk::Float64,
    Xfe_bulk::Union{Nothing,Vector{Float64}}=nothing,
)::Nothing
    core, own, replaced = state.markers.core, water.vented_own_m, water.vented_flow_m
    sent = get(water, :vented_node_m, nothing)
    all(
        v -> v === nothing || length(v) == length(core.tm), (own, replaced, sent, Xfe_bulk)
    ) || throw(DimensionMismatch("the vented water and the metal need 1 value per marker"))
    size(inflow) == size(state.grids.tk2) &&
    (sent === nothing || size(water.through) == size(inflow)) ||
        throw(DimensionMismatch("the inflow needs 1 value per P node"))
    fluid_capacity = fluid_heat_capacity(cfg)
    filling = pore_filling(cfg)
    ice = (; ice.range, ice.heat, filling)
    T_least = min(T_disk, ice.range.tmfluidphase)
    frozen_m = 1.0 .- pore_liquid_fractions!(Float64[], state.markers, cfg)
    ice_share = _inflow_ice_share(state, frozen_m, coords, cfg.geometry.spherical_flow)
    inflow_ice = inflow .* ice_share
    sent_ice = sent === nothing ? nothing : water.through .* ice_share
    @inbounds for m in eachindex(own)
        own[m] > 0.0 || replaced[m] > 0.0 || continue
        T, X, phi = core.tkm[m], core.XWsolidm[m], core.phim[m]
        V_ice = frozen_m[m] * own[m]
        if replaced[m] > 0.0
            i, j, weights = p_node_weights(core, m, coords)
            share(nodes) = dot4(grid_vector(i, j, nodes), weights)
            # Only the inflow that reaches a vent at a liquid node contributes there.
            direct = sent === nothing ? 0.0 : sent[m]
            rest = replaced[m] - direct
            rest > 0.0 && (V_ice += rest * share(inflow_ice) / share(inflow))
            if direct > 0.0
                V_ice += direct * share(sent_ice) / share(water.through)
            end
        end
        V_ice <= 0.0 && continue
        volume = solid_rock_volume(core.n_rock_m[m], X, core.v_metal_m[m]) / (1.0 - phi)
        # Heat capacity of the rock and the water that stay
        rhocp_solid = cfg.materials.rhocpsolidm[core.tm[m]]
        if Xfe_bulk !== nothing
            rhocp_solid = metal_blended_heat_capacity(
                rhocp_solid,
                cfg.coreformation.rhocp_metal,
                present_metal_share(Xfe_bulk[m], X),
            )
        end
        capacity = total(rhocp_solid, fluid_capacity(T), phi)
        # Heat of fusion per volume of the marker over its heat capacity [K]
        T_latent = ice.heat * phi / capacity
        T_melt = ice.heat * V_ice / (volume * capacity)
        rock = (; a=phi / capacity, T0=T, latent=T_latent)
        h_least = T_least + rock.a * excess_pore_heat(filling, T, T_least)
        core.tkm[m] = stored_enthalpy_temperature(
            ice, max(T + T_latent * (1.0 - frozen_m[m]) - T_melt, min(T, h_least)); rock...
        )
    end
    return nothing
end

"""
Temperatures of the markers after step 1 of a run with pore ice.

$(SIGNATURES)

Step 1 of a run gives each marker the interpolated temperature of the nodes. Rock with pore ice
also takes their interpolated melted fraction, and its temperature follows from both. With a heat
capacity that depends on temperature the rock takes the interpolated enthalpy of the nodes. The heat of
fusion of a marker counts with its porosity at the start of the step, which the thermal solve and
the heat capacity `rhocptotalm` also use, so this function runs before the porosity changes.

# Arguments
- `state`: simulation state after the thermal solve of step 1
- `coords`: grid coordinates
- `cfg`: simulation configuration
- `phi_step_start`: porosity of the markers at the start of the step [-], or `nothing` for `phim`

# Returns
- `Vector{Float64}`: temperature of each marker [K], or `nothing` in a run whose rock
  has a constant heat capacity and no melting ice

# Throws
- `DomainError`: if a node temperature is not positive and finite, or if the ice of a marker
  without heat capacity melts or freezes
"""
function _first_ice_temperatures(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    phi_step_start::Union{Nothing,Vector{Float64}}=nothing,
)::Union{Nothing,Vector{Float64}}
    ice = pore_heat_storage(state.markers, cfg)
    ice === nothing && return nothing
    phim = phi_step_start === nothing ? state.markers.core.phim : phi_step_start
    return _first_ice_temperatures(state, coords, ice, phim)
end

# The type of `ice` depends on the configuration, so its loop is a function of its own
function _first_ice_temperatures(
    state::SimulationState, coords::GridCoordinates, ice::NamedTuple, phim::Vector{Float64}
)::Vector{Float64}
    core, tk2 = state.markers.core, state.grids.tk2
    T = zeros(length(state.markers))
    melted(T) = compute_ice_liquid_fraction(T; ice.range...)
    for m in eachindex(T)
        i, j, w = p_node_weights(core, m, coords)
        interpolate_to_marker!(m, i, j, w, T, tk2)
        core.tm[m] < 3 || continue
        f = dot4(melted.(grid_vector(i, j, tk2)), w)
        # Rock whose ice agrees with the nodes takes their temperature to the last bit
        ice.filling === nothing && abs(f - melted(T[m])) < 1.0e-12 && continue
        iszero(phim[m]) && continue
        iszero(core.rhocptotalm[m]) &&
            throw(DomainError(0.0, "rock marker $m needs a heat capacity to melt its ice"))
        T_latent = ice.heat * phim[m] / core.rhocptotalm[m]
        if ice.filling === nothing
            T[m] = compute_ice_enthalpy_temperature(
                T[m] + T_latent * f, T_latent; ice.range...
            )
        else
            a = phim[m] / core.rhocptotalm[m]
            rock = (; a, T0=core.tkm[m], latent=T_latent)
            H = map(Tn -> stored_enthalpy(ice, Tn; rock...), grid_vector(i, j, tk2))
            T[m] = stored_enthalpy_temperature(ice, dot4(H, w); rock...)
        end
    end
    return T
end

"""
Stop the run if the water of the rock changed without a source.

$(SIGNATURES)

# Arguments
- `change`: change that no source and no exit explains [kg], or [kg/m] with planar flow
- `total`: water of the rock and water that the step moved, in the same unit
- `place`: part of the step, named in the message

# Throws
- `ErrorException`: if `abs(change)` exceeds 1e-10 of `total`
"""
function _check_water_change(change::Float64, total::Float64, place::String)::Nothing
    abs(change) <= 1.0e-10 * total && return nothing
    return error(
        "water budget: $place changed the water of the rock by the fraction " *
        "$(change / total) without a source or an exit",
    )
end

"""
Add the water that a process brought to the new water of this step.

$(SIGNATURES)

Each process that brings water calls it after it changed the markers. The process states the
water `brought` from its own amounts, and the water of the markers must have changed by it.

# Arguments
- `acc`: simulation accumulators, updated in place
- `core`: core marker arrays with the composition before the reaction
- `before`: water of the rock before the process [kg], or [kg/m] with planar flow
- `brought`: water that the process brought, in the same unit (negative if it took water back)
- `place`: the process, named in the error message

# Returns
- `nothing`

# Throws
- `DomainError`: if a porosity is outside [0, 1)
- `ErrorException`: if the water of the markers changed by another amount
"""
function _count_new_water!(
    acc::SimulationAccumulators,
    core::CoreGroup,
    before::Float64,
    brought::Float64,
    place::String,
)::Nothing
    wb = acc.water_budget
    now = rock_water_mass(core, core.XWsolidm0, core.phim)
    _check_water_change(now - before - brought, max(before, now), place)
    acc.water_budget = (; wb..., new=wb.new + brought)
    return nothing
end

"""
Water of the rock and an empty record of the gas that its markers take up.

$(SIGNATURES)

# Arguments
- `core`: core marker arrays
- `cfg`: simulation configuration

# Returns
- `Tuple`: water mass [kg] and gas volume per volume of the solid of each marker [-], or
  `(0.0, nothing)` without volatiles
"""
function _start_gas_count(core::CoreGroup, cfg::SimulationConfig)
    cfg.volatiles.active || return (0.0, nothing)
    return (rock_water_mass(core, core.XWsolidm0, core.phim), zeros(length(core.tm)))
end

"""
Add the gas that hot rock gave to its pores to the new water of this step.

$(SIGNATURES)

# Arguments
- `acc`: simulation accumulators, updated in place
- `core`: core marker arrays; `phinewm` takes the porosity with the gas
- `cfg`: simulation configuration
- `before`, `gas_m`: result of `_start_gas_count` with the gas that each marker took up

# Returns
- `nothing`
"""
function _count_hot_rock_gas!(
    acc::SimulationAccumulators, core::CoreGroup, cfg::SimulationConfig, before, gas_m
)::Nothing
    (gas_m === nothing || cfg.magma_degassing.active) && return nothing
    copyto!(core.phinewm, core.phim)
    gas = gas_water_mass(core, core.XWsolidm0, gas_m)
    return _count_new_water!(acc, core, before, gas, "gas from hot rock")
end

"""
Mass of the water that the porosity limits add to a reaction step (negative if they take it).

$(SIGNATURES)

The water of a marker before the step and its new composition give the pore volume that the
reaction leaves. Where it lies outside the porosity limits, the difference to the limit counts.
A marker that did not react has no such difference. The reaction can bind more water than the
pores held only by its smallest hydrated fraction of 1e-4.

# Arguments
- `core`: core marker arrays with the composition before and after the reaction
- `phi0`: porosity of the markers before the reaction [-]
- `phi1`: porosity of the markers after the reaction [-]
- `limits`: configuration with the porosity limits `phimin` and `phimax`
- `markers`: indices of the markers of the sum, all markers by default

# Returns
- `Float64`: water mass [kg], or per metre of depth [kg/m] with planar flow

# Throws
- `DomainError`: if a porosity is outside [0, 1)
- `ErrorException`: if the reaction bound water that the pores did not hold
"""
function _reaction_cutoff(
    core::CoreGroup,
    phi0::AbstractVector{Float64},
    phi1::AbstractVector{Float64},
    limits::PoroelasticConfig;
    markers=eachindex(core.tm),
)::Float64
    volume = 0.0
    @inbounds for m in markers
        core.tm[m] < 3 || continue
        n, X0, X1 = core.n_rock_m[m], core.XWsolidm0[m], core.XWsolidm[m]
        v_metal = core.v_metal_m[m]
        X1 == X0 && phi1[m] == phi0[m] && continue
        V_free = marker_pore_volume(n, X0, phi0[m], v_metal) + n * (X0 - X1) * VH₂Oᶠ
        V_free < -1.001e-4 * n * VH₂Oᶠ && error(
            "water budget: the reaction of marker $m bound more water than its pores held",
        )
        V_least = marker_pore_volume(n, X1, limits.phimin, v_metal)
        V_most = marker_pore_volume(n, X1, limits.phimax, v_metal)
        volume += clamp(V_free, V_least, V_most) - V_free
    end
    return volume * MH₂O / VH₂Oᶠ
end

"""
Count the reaction of the rock that then trades silicate for metal, and check its water.

$(SIGNATURES)

The trade gives this rock new amounts, from which the reaction of the step cannot be read any
more. The water sum `now` therefore takes the change of the reaction before the trade.

# Arguments
- `acc`: simulation accumulators, updated in place
- `core`: core marker arrays after the reaction and before the trade
- `cfg`: simulation configuration
- `traded`: indices of the rock markers that trade

# Returns
- `nothing`

# Throws
- `ErrorException`: if the reaction changed the water of the rock
"""
function _count_reaction_before_trade!(
    acc::SimulationAccumulators, core::CoreGroup, cfg::SimulationConfig, traded::Vector{Int}
)::Nothing
    wb = acc.water_budget
    total = rock_water_mass(core, core.XWsolidm0, core.phim)
    if isnan(wb.now)
        wb = (; wb..., start=total - wb.new, now=total - wb.new)
    end
    change =
        rock_water_mass(core, core.XWsolidm, core.phinewm; markers=traded) -
        rock_water_mass(core, core.XWsolidm0, core.phim; markers=traded)
    limits = cfg.poroelasticity
    cutoff = _reaction_cutoff(core, core.phim, core.phinewm, limits; markers=traded)
    _check_water_change(change - cutoff, total, "the reaction")
    acc.water_budget = (; wb..., now=wb.now + change, cutoff=wb.cutoff + cutoff)
    return nothing
end

"""
Count the water that came into the rock since the last step, and check that the reaction kept it.

$(SIGNATURES)

`acc.water_budget` ([`zero_water_budget`](@ref)) counts new water as `supplied`. Only accretion,
gas from melt and pyrolysis bring new water, and each one reports the water that it brought. The
reaction moves water between the solid and the pores of a marker; it changes the sum only where
a porosity limit acts, and this change goes to `cutoff`.

# Arguments
- `acc`: simulation accumulators, updated in place
- `core`: core marker arrays with the porosity and composition before and after the reaction
- `cfg`: simulation configuration
- `phi_before_melt`: porosity of the markers before gas from melt entered the pores [-]; it is
  read where the melt gives off gas, and `nothing` then stands for a step without this gas

# Throws
- `ErrorException`: if water appeared or disappeared in another way
"""
function _count_reaction_water!(
    acc::SimulationAccumulators,
    core::CoreGroup,
    cfg::SimulationConfig,
    phi_before_melt::Union{Nothing,Vector{Float64}}=nothing,
)::Nothing
    melt_gas = _melt_gas_enters_pores(cfg) && phi_before_melt !== nothing
    phi0, phi1 = core.phim, melt_gas ? phi_before_melt : core.phinewm

    before = rock_water_mass(core, core.XWsolidm0, phi0)
    wb = acc.water_budget
    if isnan(wb.now)
        wb = (; wb..., start=before - wb.new, now=before - wb.new)
    end
    _check_water_change(before - wb.now - wb.new, before, "a step without a water source")
    cutoff = _reaction_cutoff(core, phi0, phi1, cfg.poroelasticity)
    reacted = rock_water_mass(core, core.XWsolidm, phi1)
    _check_water_change(reacted - before - cutoff, before, "the reaction")
    now, gas = reacted, 0.0
    if melt_gas
        now, gas = rock_water_mass(core, core.XWsolidm, core.phinewm), wb.melt_gas
        _check_water_change(now - reacted - gas, max(before, now), "gas from melt")
    end
    acc.water_budget = (;
        wb...,
        now=now,
        supplied=wb.supplied + wb.new + gas,
        cutoff=wb.cutoff + cutoff,
        new=0.0,
        melt_gas=0.0,
    )
    return nothing
end

"""
Count the pore water that the vents took, that passed to air and that the porosity limits added.

$(SIGNATURES)

# Arguments
- `acc`: simulation accumulators, updated in place
- `core`: core marker arrays after the pore water moved
- `loss`: result of [`pore_water_loss`](@ref)
- `V_cutoff`: pore volume that the porosity limits added [m^3], or [m^2] with planar flow

# Throws
- `ErrorException`: if the water of the rock changed by another amount
"""
function _count_moved_water!(
    acc::SimulationAccumulators, core::CoreGroup, loss::NamedTuple, V_cutoff::Float64
)::Nothing
    wb = acc.water_budget
    rho = MH₂O / VH₂Oᶠ
    vented, to_air, cutoff = rho * loss.vented, rho * loss.to_air, rho * V_cutoff
    now = rock_water_mass(core, core.XWsolidm, core.phim)
    moved = abs(vented) + abs(to_air) + abs(cutoff)
    change = now - wb.now + vented + to_air - cutoff
    _check_water_change(change, wb.now + moved, "the pore flow")
    acc.water_budget = (;
        wb...,
        now=now,
        vented=wb.vented + vented,
        to_air=wb.to_air + to_air,
        cutoff=wb.cutoff + cutoff,
    )
    return nothing
end

"""
Relative error of the water of a run: water now and vented, less the start and the supply.

$(SIGNATURES)

It holds the water that passed to air and the water that the porosity limits added.

# Arguments
- `wb`: water sums ([`zero_water_budget`](@ref))

# Returns
- `Float64`: error relative to the water at the start and the supply [-], 0 before the first step
"""
function water_budget_error(wb::NamedTuple)::Float64
    given = wb.start + wb.supplied
    given > 0.0 || return 0.0
    return (wb.now + wb.vented - given) / given
end

"""
Tell whether no step has counted water yet, as in [`zero_water_budget`](@ref).

$(SIGNATURES)

# Arguments
- `wb`: water sums of a run

# Returns
- `Bool`: `true` when `start` and `now` are `NaN` and every other sum is 0
"""
function _water_budget_untouched(wb::NamedTuple)::Bool
    sums = (wb.supplied, wb.vented, wb.to_air, wb.cutoff, wb.new, wb.melt_gas)
    return isnan(wb.start) && isnan(wb.now) && all(iszero, sums)
end

"""
The water that a run lost or gained without a count, and the size of the 2 counted changes.

$(SIGNATURES)

Let `given = wb.start + wb.supplied`. For positive `given`, the total `water_budget_error`
equals `remainder + (wb.cutoff - wb.to_air) / given` up to rounding.
The counted fraction uses absolute values and can have a different denominator.
Both counted changes are net sums over the nodes and the steps: opposite signs inside 1 of them
cancel. A source that reports a wrong supply and puts the same amount into the pores stays hidden.

# Arguments
- `wb`: water sums ([`zero_water_budget`](@ref)) [kg], or [kg/m] with planar flow

# Returns
- `NamedTuple`: `remainder`, relative to the water at the start and the supply [-], and
  `counted`, the sizes of the 2 counted changes relative to the vented water [-], or to the start
  and the supply without vented water. Both are 0 before the first step and in a run whose pores
  hold no water: `start` and `now` are then `NaN` and every other sum is 0. A change that is not
  0 is infinite where there is no water to compare it with.
"""
function water_budget_parts(wb::NamedTuple)
    _water_budget_untouched(wb) && return (; remainder=0.0, counted=0.0)
    given = wb.start + wb.supplied
    share(change, water) = iszero(change) ? 0.0 : change / water
    change = wb.now + wb.vented + wb.to_air - wb.cutoff - given
    counted = abs(wb.cutoff) + abs(wb.to_air)
    return (;
        remainder=share(change, given),
        counted=share(counted, wb.vented > 0.0 ? wb.vented : given),
    )
end

"""
Compute melt-mass-weighted mean temperature [K] across degassing-zone silicate markers.

$(SIGNATURES)

# Arguments
- `markers`: Simulation marker arrays.
- `cfg`: Simulation configuration.
- `xcenter_val`: Planetesimal center x coordinate [m].
- `ycenter_val`: Planetesimal center y coordinate [m].
- `rplanet_val`: Planetesimal radius [m].
- `v_m`: 2-D marker cell area [m^2].
- `marknum`: Number of active markers.
- `solid_share_m`: Share of the dry solid in the marker volumes ([`dry_solid_shares`](@ref)), or
  `nothing` for whole marker volumes.

# Returns
- `Float64`: Melt-mass-weighted mean temperature [K], or `1500.0` when no degassing melt is present.
"""
function _compute_degas_zone_melt_temperature(
    markers::MarkerArrays,
    cfg::SimulationConfig,
    xcenter_val::Float64,
    ycenter_val::Float64,
    rplanet_val::Float64,
    v_m::Float64,
    marknum::Int;
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
)::Float64
    xm = markers.core.xm
    ym = markers.core.ym
    tm = markers.core.tm
    tkm = markers.core.tkm
    Fm = markers.core.Fm
    w3d_m = markers.core.w3d_m
    Xfe_bulk = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    r_degas_sq = (cfg.magma_degassing.degas_depth_fraction * rplanet_val)^2
    r_planet_sq = rplanet_val^2
    f_thresh = cfg.magma_degassing.F_melt_threshold
    rho_rock = cfg.materials.rhosolidm[1]
    sum_t_mass = 0.0
    sum_degas_mass = 0.0
    @inbounds for m in 1:marknum
        tm[m] < 3 || continue
        r_sq = (xm[m] - xcenter_val)^2 + (ym[m] - ycenter_val)^2
        (r_degas_sq <= r_sq <= r_planet_sq) || continue
        f_m = Fm[m]
        (f_m >= f_thresh && f_m > 0.0) || continue
        m_wt = f_m * _marker_silicate_fraction(Xfe_bulk, m) * rho_rock * v_m * w3d_m[m]
        m_wt *= _solid_share(solid_share_m, m)
        sum_t_mass += tkm[m] * m_wt
        sum_degas_mass += m_wt
    end
    return if (sum_degas_mass > 0.0 && sum_t_mass > 0.0)
        (sum_t_mass / sum_degas_mass)
    else
        1500.0
    end
end

"""
Sum degassing-zone silicate melt mass, temperature, dissolved volatiles, and precipitated graphite.

$(SIGNATURES)

# Arguments
- `markers`: Simulation marker arrays.
- `cfg`: Simulation configuration.
- `xcenter_val`, `ycenter_val`: Planetesimal center coordinates [m].
- `r_degas_sq`: Squared inner radius of the magma-ocean degassing zone [m^2].
- `r_planet_sq`: Squared planetesimal outer radius [m^2].
- `v_m`: 2-D marker cell area [m^2].
- `marknum`: Number of active markers.
- `solid_share_m`: Share of the dry solid in the marker volumes ([`dry_solid_shares`](@ref)), or
  `nothing` for whole marker volumes.

# Returns
- `NamedTuple`: `(; m_melt_tot, T_melt_mean, m_H_melt, m_C_melt, m_C_gr_markers, m_N_melt, m_S_melt)`.
"""
function _sum_degas_equilibrium_inventories(
    markers::MarkerArrays,
    cfg::SimulationConfig,
    xcenter_val::Float64,
    ycenter_val::Float64,
    r_degas_sq::Float64,
    r_planet_sq::Float64,
    v_m::Float64,
    marknum::Int;
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
)
    xm = markers.core.xm
    ym = markers.core.ym
    tm = markers.core.tm
    w3d_m = markers.core.w3d_m
    Fm = markers.core.Fm
    tkm = markers.core.tkm
    vols = markers.groups.volatiles
    XH2Om = vols.XH2Om
    XCm = vols.XCm
    XNm = vols.XNm
    XSm = vols.XSm
    X_graphite_m = vols.X_graphite_m
    Xfe_bulk = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    redox_props = if (cfg.redox.active && haskey(markers.groups, :redox))
        markers.groups.redox
    else
        nothing
    end

    m_melt_tot = 0.0
    sum_t_melt = 0.0
    m_H_melt = 0.0
    m_C_melt = 0.0
    m_C_gr_markers = 0.0
    m_N_melt = 0.0
    m_S_melt = 0.0
    f_thresh_mo = cfg.magma_degassing.F_melt_threshold
    rho_sil = cfg.materials.rhosolidm[1]

    @inbounds for m in 1:marknum
        tm[m] < 3 || continue
        r_sq = (xm[m] - xcenter_val)^2 + (ym[m] - ycenter_val)^2
        (r_degas_sq <= r_sq <= r_planet_sq) || continue
        f_m = Fm[m]
        (f_m >= f_thresh_mo && f_m > 0.0) || continue

        phi_sil = _marker_silicate_fraction(Xfe_bulk, m)
        m_marker_3d = rho_sil * phi_sil * v_m * w3d_m[m] * _solid_share(solid_share_m, m)
        m_melt_m = f_m * m_marker_3d
        m_melt_tot += m_melt_m
        sum_t_melt += tkm[m] * m_melt_m
        m_H_melt += (XH2Om[m] * 0.01) * ((2.0 * M_H) / M_H2O) * m_marker_3d
        m_C_melt += (XCm[m] * 1.0e-6) * m_marker_3d
        if redox_props !== nothing
            m_C_gr_markers += redox_props.nC_graphite_m[m] * M_C * m_marker_3d
        else
            m_C_gr_markers += X_graphite_m[m] * m_marker_3d
        end
        m_N_melt += (XNm[m] * 1.0e-6) * m_marker_3d
        m_S_melt += (XSm[m] * 1.0e-6) * m_marker_3d
    end
    T_melt_mean =
        (m_melt_tot > 0.0 && sum_t_melt > 0.0) ? (sum_t_melt / m_melt_tot) : 1500.0
    return (;
        m_melt_tot, T_melt_mean, m_H_melt, m_C_melt, m_C_gr_markers, m_N_melt, m_S_melt
    )
end

"""
Write equilibrium dissolved volatile concentrations and precipitated graphite onto degassing-zone markers.

$(SIGNATURES)

# Arguments
- `state`: Mutable simulation state container.
- `cfg`: Simulation configuration.
- `sol_eq`: Converged magma-ocean-atmosphere volatile equilibrium solution.
- `m_melt_tot`: Total 3-D silicate melt mass inside the degassing zone [kg].
- `r_degas_sq`: Squared inner radius of the degassing zone [m^2].
- `r_planet_sq`: Squared planetesimal outer radius [m^2].
- `v_m`: 2-D marker cell area [m^2].
- `marknum`: Number of active markers.
- `solid_share_m`: Share of the dry solid in the marker volumes ([`dry_solid_shares`](@ref)), or
  `nothing` for whole marker volumes.

# Returns
- `Nothing`: Updates marker volatile/graphite arrays, accumulators, and transfer log in place.
"""
function _write_equilibrium_marker_volatiles!(
    state::SimulationState,
    cfg::SimulationConfig,
    sol_eq,
    m_melt_tot::Float64,
    r_degas_sq::Float64,
    r_planet_sq::Float64,
    v_m::Float64,
    marknum::Int;
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
)::Nothing
    markers = state.markers
    transfer_log = state.transfers
    acc = state.accumulators
    xm = markers.core.xm
    ym = markers.core.ym
    tm = markers.core.tm
    w3d_m = markers.core.w3d_m
    Fm = markers.core.Fm
    vols = markers.groups.volatiles
    XH2Om = vols.XH2Om
    XCm = vols.XCm
    XNm = vols.XNm
    XSm = vols.XSm
    X_graphite_m = vols.X_graphite_m
    Xfe_bulk = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk : nothing
    redox_props = if (cfg.redox.active && haskey(markers.groups, :redox))
        markers.groups.redox
    else
        nothing
    end

    new_XH2O_wtpct = (sol_eq.M_melt_H * (M_H2O / (2.0 * M_H)) / m_melt_tot) * 100.0
    new_XC_ppm = (sol_eq.M_melt_C / m_melt_tot) * 1.0e6
    new_Xgr_frac = sol_eq.M_graphite / m_melt_tot
    new_XN_ppm = (sol_eq.M_melt_N / m_melt_tot) * 1.0e6
    new_XS_ppm = (sol_eq.M_melt_S / m_melt_tot) * 1.0e6

    f_thresh_mo = cfg.magma_degassing.F_melt_threshold
    rho_sil = cfg.materials.rhosolidm[1]
    xcenter_val = acc.xcenter
    ycenter_val = acc.ycenter
    timestep = state.timestep
    tmode = cfg.output.transfer_log_mode
    sum_h2 = 0.0
    sum_h3 = 0.0
    sum_c2 = 0.0
    sum_c3 = 0.0
    sum_n2 = 0.0
    sum_n3 = 0.0
    sum_s2 = 0.0
    sum_s3 = 0.0

    @inbounds for m in 1:marknum
        tm[m] < 3 || continue
        r_sq = (xm[m] - xcenter_val)^2 + (ym[m] - ycenter_val)^2
        (r_degas_sq <= r_sq <= r_planet_sq) || continue
        f_melt_m = Fm[m]
        (f_melt_m >= f_thresh_mo && f_melt_m > 0.0) || continue

        old_XH2O = XH2Om[m]
        old_XC = XCm[m]
        old_Xgr =
            redox_props !== nothing ? (redox_props.nC_graphite_m[m] * M_C) : X_graphite_m[m]
        old_XN = XNm[m]
        old_XS = XSm[m]

        new_XH2O_bulk = new_XH2O_wtpct * f_melt_m
        new_XC_bulk = new_XC_ppm * f_melt_m
        new_Xgr_bulk = new_Xgr_frac * f_melt_m
        new_XN_bulk = new_XN_ppm * f_melt_m
        new_XS_bulk = new_XS_ppm * f_melt_m

        XH2Om[m] = new_XH2O_bulk
        XCm[m] = new_XC_bulk
        if redox_props !== nothing
            redox_props.nC_graphite_m[m] = new_Xgr_bulk / M_C
        else
            X_graphite_m[m] = new_Xgr_bulk
        end
        XNm[m] = new_XN_bulk
        XSm[m] = new_XS_bulk

        tmode === :none && continue
        phi_sil = _marker_silicate_fraction(Xfe_bulk, m)
        m_rock_2d = rho_sil * phi_sil * v_m * _solid_share(solid_share_m, m)
        w3d = w3d_m[m]
        if old_XH2O != new_XH2O_bulk
            dm_h_2d = (old_XH2O - new_XH2O_bulk) * 0.01 * m_rock_2d * ((2.0 * M_H) / M_H2O)
            if tmode === :full
                push!(
                    transfer_log,
                    TransferRecord(
                        timestep, :degassing, :H, m, xm[m], ym[m], dm_h_2d, dm_h_2d * w3d
                    ),
                )
            else
                sum_h2 += dm_h_2d
                sum_h3 += dm_h_2d * w3d
            end
        end
        dm_c_frac = (old_XC * 1.0e-6 + old_Xgr) - (new_XC_bulk * 1.0e-6 + new_Xgr_bulk)
        if !iszero(dm_c_frac)
            dm_c_2d = dm_c_frac * m_rock_2d
            if tmode === :full
                push!(
                    transfer_log,
                    TransferRecord(
                        timestep, :degassing, :C, m, xm[m], ym[m], dm_c_2d, dm_c_2d * w3d
                    ),
                )
            else
                sum_c2 += dm_c_2d
                sum_c3 += dm_c_2d * w3d
            end
        end
        if old_XN != new_XN_bulk
            dm_n_2d = (old_XN - new_XN_bulk) * 1.0e-6 * m_rock_2d
            if tmode === :full
                push!(
                    transfer_log,
                    TransferRecord(
                        timestep, :degassing, :N, m, xm[m], ym[m], dm_n_2d, dm_n_2d * w3d
                    ),
                )
            else
                sum_n2 += dm_n_2d
                sum_n3 += dm_n_2d * w3d
            end
        end
        if old_XS != new_XS_bulk
            dm_s_2d = (old_XS - new_XS_bulk) * 1.0e-6 * m_rock_2d
            if tmode === :full
                push!(
                    transfer_log,
                    TransferRecord(
                        timestep, :degassing, :S, m, xm[m], ym[m], dm_s_2d, dm_s_2d * w3d
                    ),
                )
            else
                sum_s2 += dm_s_2d
                sum_s3 += dm_s_2d * w3d
            end
        end
    end
    if tmode === :summary
        _push_nonzero_summary!(transfer_log, timestep, :degassing, :H, sum_h2, sum_h3)
        _push_nonzero_summary!(transfer_log, timestep, :degassing, :C, sum_c2, sum_c3)
        _push_nonzero_summary!(transfer_log, timestep, :degassing, :N, sum_n2, sum_n3)
        _push_nonzero_summary!(transfer_log, timestep, :degassing, :S, sum_s2, sum_s3)
    end
    return nothing
end

"""
    _degas_magma_ocean_equilibrium!(
        state::SimulationState,
        coords::GridCoordinates,
        cfg::SimulationConfig,
        atm_state::AtmosphereState,
        fO2_diw_mo::Float64,
        T_amb::Float64,
        v_m::Float64,
        marknum::Int;
        solid_share_m=nothing,
    )

Calculate equilibrium magma ocean volatile partitioning across the degassing zone and deplete molten markers.
"""
function _degas_magma_ocean_equilibrium!(
    state::SimulationState,
    coords::GridCoordinates,
    cfg::SimulationConfig,
    atm_state::AtmosphereState,
    fO2_diw_mo::Float64,
    T_amb::Float64,
    v_m::Float64,
    marknum::Int;
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
)
    markers = state.markers
    acc = state.accumulators
    (haskey(markers.groups, :volatiles) && markers.core.Fm !== nothing) || return nothing

    rplanet_val = acc.rplanet
    r_degas_sq = (cfg.magma_degassing.degas_depth_fraction * rplanet_val)^2
    r_planet_sq = rplanet_val^2

    inv_mo = _sum_degas_equilibrium_inventories(
        markers,
        cfg,
        acc.xcenter,
        acc.ycenter,
        r_degas_sq,
        r_planet_sq,
        v_m,
        marknum;
        solid_share_m=solid_share_m,
    )

    if total_mass(atm_state.elem) > 0.0 && sum(values(atm_state.M_atm)) == 0.0
        equilibrate_atmospheric_speciation!(
            atm_state, inv_mo.T_melt_mean, max(atm_state.P_surf, 1.0)
        )
    end
    el_atm_cur = to_element_inventory(SpeciesInventory(atm_state.M_atm))

    m_H_tot = inv_mo.m_H_melt + el_atm_cur.H
    m_C_tot = inv_mo.m_C_melt + inv_mo.m_C_gr_markers + el_atm_cur.C + atm_state.m_graphite
    m_N_tot = inv_mo.m_N_melt + el_atm_cur.N
    m_S_tot = inv_mo.m_S_melt + el_atm_cur.S

    if inv_mo.m_melt_tot > 0.0 && (m_H_tot + m_C_tot + m_N_tot + m_S_tot) > 0.0
        vols = cfg.volatiles
        g_surf = GRAVITATIONAL_CONSTANT * acc.M_planet_val / r_planet_sq
        sol_eq = solve_magma_ocean_volatile_partitioning(
            inv_mo.m_melt_tot,
            m_H_tot,
            m_C_tot,
            m_N_tot,
            m_S_tot,
            rplanet_val,
            g_surf,
            inv_mo.T_melt_mean,
            cfg.magma_degassing.redox_coupled ? fO2_diw_mo : 0.0;
            water_As=cfg.magma_degassing.water_As,
            water_law=vols.water_law,
            co_law=vols.co_law,
            ch4_law=vols.ch4_law,
            co2_law=vols.co2_law,
            sulfide_law=vols.sulfide_law,
            nitrogen_law=cfg.magma_degassing.nitrogen_law,
            nitrogen_henry=vols.nitrogen_henry_coeff,
            nitrogen_nitride=vols.nitrogen_nitride_capacity,
            graphite_saturation=vols.graphite_saturation,
        )

        _write_equilibrium_marker_volatiles!(
            state,
            cfg,
            sol_eq,
            inv_mo.m_melt_tot,
            r_degas_sq,
            r_planet_sq,
            v_m,
            marknum;
            solid_share_m=solid_share_m,
        )

        O_old = inv_mo.m_H_melt * (M_O / (2.0 * M_H)) + el_atm_cur.O
        O_new =
            sol_eq.M_melt_H * (M_O / (2.0 * M_H)) +
            to_element_inventory(SpeciesInventory(sol_eq.M_atm_i)).O
        atm_state.dO_buffer -= (O_new - O_old)
        atm_state.m_graphite = 0.0

        dt = state.dt
        rates = Dict{Symbol,Float64}()
        for (sp, m_atm_eq) in sol_eq.M_atm_i
            m_atm_cur = get(atm_state.M_atm, sp, 0.0)
            rates[sp] = (m_atm_eq - m_atm_cur) / dt
        end
        return rates
    end
    return nothing
end
