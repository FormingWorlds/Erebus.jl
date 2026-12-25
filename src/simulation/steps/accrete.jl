# Planetary accretion step: mass addition, impact heating, and boundary advance

"""
    _compute_accretion_step_increments(
        timesum, dt, rplanet_0, M_planet_0, acc_cfg, disk_cfg=DiskConfig();
        yearlength=SEC_PER_YEAR,
    )::Tuple{Float64,Float64}

Compute mutually target-clamped planetesimal mass and radius increments `(dM_acc, dR_acc)`
over the active overlap `[timesum, timesum + dt] ∩ [t_start, t_end]`.

Parameters
----------
timesum : Real
    Step-start simulation time [s].
dt : Real
    Step duration [s].
rplanet_0 : Real
    Step-start planetesimal radius [m].
M_planet_0 : Real
    Step-start planetesimal mass [kg].
acc_cfg : AccretionConfig
    Accretion configuration struct.
disk_cfg : DiskConfig, optional
    Disk configuration struct (default: `DiskConfig()`).
yearlength : Real, optional
    Seconds per model year [s] (default: `SEC_PER_YEAR`).

Returns
-------
Tuple{Float64,Float64}
    `(dM_acc, dR_acc)` in `[kg, m]`.
"""
function _compute_accretion_step_increments(
    timesum::Real,
    dt::Real,
    rplanet_0::Real,
    M_planet_0::Real,
    acc_cfg::AccretionConfig,
    disk_cfg::DiskConfig=DiskConfig();
    yearlength::Real=SEC_PER_YEAR,
)::Tuple{Float64,Float64}
    t0 = Float64(timesum)
    dt_val = Float64(dt)
    R0 = Float64(rplanet_0)
    M0 = Float64(M_planet_0)
    yl = Float64(yearlength)
    (isfinite(t0) && isfinite(dt_val)) ||
        throw(DomainError((t0, dt_val), "timesum and dt must be finite"))
    (isfinite(R0) && R0 > 0.0) ||
        throw(DomainError(R0, "rplanet_0 must be positive and finite"))
    (isfinite(M0) && M0 >= 0.0) ||
        throw(DomainError(M0, "M_planet_0 must be non-negative and finite"))
    (isfinite(yl) && yl > 0.0) ||
        throw(DomainError(yl, "yearlength must be positive and finite"))
    if !acc_cfg.active || dt_val <= 0.0 || M0 >= acc_cfg.M_target || R0 >= acc_cfg.R_target
        return (0.0, 0.0)
    end

    t_start_sec = acc_cfg.t_start_myr * 1.0e6 * yl
    t_end_sec = t_start_sec + acc_cfg.t_duration_myr * 1.0e6 * yl
    t_lo = max(t0, t_start_sec)
    t_hi = min(t0 + dt_val, t_end_sec)
    dt_act = max(0.0, t_hi - t_lo)
    dt_act <= 0.0 && return (0.0, 0.0)

    rho_b = Float64(acc_cfg.rho_bulk)
    shell_mass(dR::Float64) =
        dR <= 0.0 ? 0.0 : (4.0 / 3.0) * pi * rho_b * (R0^3) * expm1(3.0 * log1p(dR / R0))
    dM_raw = if acc_cfg.mode === :constant_rate
        max(0.0, acc_cfg.dM_dt_constant) * dt_act
    elseif acc_cfg.mode === :linear_radius
        shell_mass(max(0.0, acc_cfg.dR_dt_constant) * dt_act)
    elseif acc_cfg.mode === :exponential
        tau_sec = acc_cfg.tau_growth_myr * 1.0e6 * yl
        max(0.0, M0) * expm1(dt_act / tau_sec)
    else
        compute_accretion_rate(t_lo, M0, R0, acc_cfg, disk_cfg; yearlength=yl) * dt_act
    end

    dM_remain = max(0.0, acc_cfg.M_target - M0)
    dR_remain = max(0.0, acc_cfg.R_target - R0)
    dM_max_R = shell_mass(dR_remain)
    dM_acc = min(dM_raw, dM_remain, dM_max_R)
    dR_acc = if dM_acc > 0.0 && dR_remain > 0.0
        min(compute_radius_increment(R0, dM_acc, rho_b), dR_remain)
    else
        0.0
    end
    return (dM_acc, dR_acc)
end

"""
    accrete!(state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig)::Nothing

Advance planetesimal accretion boundary, update marker inventory and mass accumulators.

# Mutates:
- `state.accumulators.rplanet`
- `state.accumulators.M_planet_val`
- `state.accumulators.M_accreted_total`
- `state.markers.core.tm`
- `state.markers.core.tkm`
- `state.markers.core.phim`
- `state.markers.core.XWsolidm`
- `state.markers.core.n_rock_m`, `v_metal_m`
- `state.accumulators.water_budget`
"""
function accrete!(
    state::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)::Nothing
    # Empty marker set contract: return immediately with no mutations
    length(state.markers) == 0 && return nothing

    if !cfg.accretion.active
        return nothing
    end

    acc = state.accumulators
    markers = state.markers
    timesum = state.timesum
    rplanet_val = acc.rplanet
    M_planet_val = acc.M_planet_val

    dM_acc, dR_acc = _compute_accretion_step_increments(
        timesum,
        state.dt,
        rplanet_val,
        M_planet_val,
        cfg.accretion,
        cfg.disk;
        yearlength=cfg.time.yearlength,
    )

    if dM_acc > 0.0 && dR_acc > 0.0
        t_eval = max(timesum, cfg.accretion.t_start_myr * 1.0e6 * cfg.time.yearlength)
        T_amb, P_amb, _ = compute_ambient_conditions(
            t_eval, cfg.disk; yearlength=cfg.time.yearlength
        )
        isfinite(T_amb) ||
            throw(DomainError(T_amb, "Ambient disk temperature must be finite, got $T_amb"))

        T_acc = T_amb
        if cfg.accretion.h_impact > 0.0
            _, delta_T_imp = compute_impact_heating(
                M_planet_val,
                rplanet_val;
                h_impact=cfg.accretion.h_impact,
                c_p=cfg.accretion.cp_rock,
                v_inf=cfg.accretion.v_inf,
            )
            T_acc += delta_T_imp
        end

        XW_acc = cfg.accretion.XWsolid_dry
        H2O_acc = cfg.accretion.XH2O_dry_wtpct
        if cfg.accretion.snowline_coupling
            XW_acc, H2O_acc = evaluate_snowline_water_content(
                T_amb;
                T_snowline_cond=cfg.accretion.T_snowline_cond,
                XW_wet=cfg.accretion.XWsolid_wet,
                XW_dry=cfg.accretion.XWsolid_dry,
                H2O_wet_wtpct=cfg.accretion.XH2O_wet_wtpct,
                H2O_dry_wtpct=cfg.accretion.XH2O_dry_wtpct,
            )
        end

        cond_state_acc = if (cfg.volatile_mixture.active || cfg.refractory.active)
            evaluate_disk_volatile_condensation(
                T_amb,
                P_amb,
                cfg.volatile_mixture,
                cfg.refractory;
                P_ref=cfg.volatile_mixture.P_ref,
                alpha_P=cfg.volatile_mixture.alpha_P,
            )
        else
            nothing
        end

        water = rock_water_mass(markers.core, markers.core.XWsolidm0, markers.core.phim)
        air = findall(>=(3), markers.core.tm)
        advance_accretion_boundary!(
            rplanet_val,
            dR_acc,
            markers;
            xcenter=acc.xcenter,
            ycenter=acc.ycenter,
            T_accreted=T_acc,
            phi_accreted=cfg.accretion.phi_accreted,
            XWsolid_accreted=XW_acc,
            Xfe_accreted=cfg.accretion.Xfe_bulk_accreted,
            current_time=t_eval,
            XH2O_accreted=H2O_acc,
            XC_accreted=cfg.accretion.XC_accreted_ppm,
            XN_accreted=cfg.accretion.XN_accreted_ppm,
            XS_accreted=cfg.accretion.XS_accreted_ppm,
            cfg=cfg,
            disk_state=cond_state_acc,
        )
        fill_rock_amounts!(
            markers.core,
            coords;
            spherical_flow=cfg.geometry.spherical_flow,
            xcenter=acc.xcenter,
            ycenter=acc.ycenter,
            markers=air,
            Xfe_bulk=marker_metal_share(markers),
        )
        brought = marker_water_mass(
            sum(@view markers.core.n_rock_m[air]),
            Float64(XW_acc),
            cfg.accretion.phi_accreted,
            sum(@view markers.core.v_metal_m[air]),
        )
        _count_new_water!(acc, markers.core, water, brought, "accretion")

        acc.rplanet += dR_acc
        acc.M_planet_val += dM_acc
        acc.M_accreted_total += dM_acc
    end

    assert_marker_arrays_invariants(markers, length(markers.core.xm))
    return nothing
end

"""
Restore a single marker at index `m` in `dst` from `src` across core and active groups.

$(SIGNATURES)

Parameters
----------
dst : MarkerArrays
    Destination marker container to restore into.
src : MarkerArrays
    Source snapshot marker container to restore from.
m : Int
    Marker index.

Returns
-------
Nothing
"""
@generated function _restore_single_marker!(
    dst::MarkerArrays{G1}, src::MarkerArrays{G2}, m::Int
)::Nothing where {G1,G2}
    exprs = Expr[]
    for fname in fieldnames(CoreGroup)
        qfn = QuoteNode(fname)
        push!(exprs, :(@inbounds getfield(dst.core, $qfn)[m] = getfield(src.core, $qfn)[m]))
    end
    src_gnames = fieldnames(G2)
    for (gname, TDst) in zip(fieldnames(G1), fieldtypes(G1))
        if gname in src_gnames
            qg = QuoteNode(gname)
            for fname in fieldnames(TDst)
                qfn = QuoteNode(fname)
                push!(
                    exprs,
                    :(@inbounds getfield(getfield(dst.groups, $qg), $qfn)[m] = getfield(
                        getfield(src.groups, $qg), $qfn
                    )[m]),
                )
            end
        end
    end
    return Expr(:block, exprs..., :(return nothing))
end

"""
    reconcile_accretion_timestep!(
        state::SimulationState, snapshot::StepSnapshot, cfg::SimulationConfig;
        phi_before_melt=nothing
    )::Nothing

Synchronize step-end planetesimal mass, radius, and converted shell markers with the
final converged timestep `state.dt` when adaptive timestepping reduces `state.dt`
below the initial trial step duration.

Parameters
----------
state : SimulationState
    Active simulation state at the end of the converged step.
snapshot : StepSnapshot
    Step-start state snapshot recorded prior to accretion.
cfg : SimulationConfig
    Simulation configuration.
phi_before_melt : Union{Nothing,Vector{Float64}}
    Porosity of the markers before gas from melt entered the pores [-]. The water budget takes
    back the rock with this porosity, and the melt gas of this rock apart.
    `nothing` stands for a step without this gas. If it is left out in a step with this gas,
    the water check of `vent_and_degas!` can stop the run.

Returns
-------
Nothing
"""
function reconcile_accretion_timestep!(
    state::SimulationState,
    snapshot::StepSnapshot,
    cfg::SimulationConfig;
    phi_before_melt::Union{Nothing,Vector{Float64}}=nothing,
)::Nothing
    (!cfg.accretion.active || length(state.markers) == 0) && return nothing

    rplanet_0 = Float64(snapshot.scalars.rplanet_val)
    M_planet_0 = Float64(snapshot.scalars.M_planet_val)
    M_accreted_0 = Float64(snapshot.scalars.M_accreted_total)

    dM_acc, dR_acc = _compute_accretion_step_increments(
        state.timesum,
        state.dt,
        rplanet_0,
        M_planet_0,
        cfg.accretion,
        cfg.disk;
        yearlength=cfg.time.yearlength,
    )

    rplanet_new = rplanet_0 + dR_acc
    rplanet_new_sq = rplanet_new^2
    xc = state.accumulators.xcenter
    yc = state.accumulators.ycenter

    n_check = min(length(state.markers), length(snapshot.markers))
    core = state.markers.core
    snap_core = snapshot.markers.core
    # Without a reaction, gas from melt is already in core.phim; it is not a part of this supply
    melt_gas = _melt_gas_enters_pores(cfg) && phi_before_melt !== nothing
    phi = melt_gas && !cfg.reaction.active ? phi_before_melt : core.phim
    water = rock_water_mass(core, core.XWsolidm0, phi)
    returned = returned_gas = 0.0
    for m in 1:n_check
        if @inbounds(snap_core.tm[m]) == 3 && @inbounds(core.tm[m]) == 2
            dx_m = @inbounds(core.xm[m]) - xc
            dy_m = @inbounds(core.ym[m]) - yc
            if dx_m^2 + dy_m^2 > rplanet_new_sq
                n, X = core.n_rock_m[m], core.XWsolidm[m]
                v_metal = core.v_metal_m[m]
                returned += marker_water_mass(n, core.XWsolidm0[m], phi[m], v_metal)
                if melt_gas
                    returned_gas +=
                        marker_water_mass(n, X, core.phinewm[m], v_metal) -
                        marker_water_mass(n, X, phi_before_melt[m], v_metal)
                end
                _restore_single_marker!(state.markers, snapshot.markers, m)
            end
        end
    end
    _count_new_water!(
        state.accumulators, core, water, -returned, "the return of accreted rock", phi
    )
    wb = state.accumulators.water_budget
    state.accumulators.water_budget = (; wb..., melt_gas=wb.melt_gas - returned_gas)

    state.accumulators.rplanet = rplanet_new
    state.accumulators.M_planet_val = M_planet_0 + dM_acc
    state.accumulators.M_accreted_total = M_accreted_0 + dM_acc
    return nothing
end
