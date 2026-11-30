"""
Compute dehydration reaction time Δtreaction based on temperature and porosity 
according to selected method:

$(SIGNATURES)

# Details

    - T: temperature
    - ϕ: porosity
    - mode:
        - 1: Gaussian form reaction rate coefficient, based on (Martin & Fyfe,
             1970; Emmanuel & Berkowitz, 2006; Iyer et al., 2012). 
        - 2: pseudo-Arrhenius form reaction rate coefficient, based on
             (Bland & Travis, 2017).
        - 3: Arrhenius form reaction coefficent, based on (Travis et al., 2018).
        - 9: constant parameter Δtreaction
    
# Returns

    - Δtreaction: dehydration reaction time
"""
function compute_Δtreaction(
    T, ϕ, mode; cfg=nothing, is_hydration::Union{Bool,Nothing}=nothing
)
    if mode in (1, 2, 3)
        if T <= 0.0
            throw(DomainError(T, "Absolute temperature must be positive"))
        end
        if !(0.0 < ϕ <= 1.0)
            throw(DomainError(ϕ, "Porosity must be in (0, 1]"))
        end
    end
    A_I_val = cfg === nothing ? A_I : cfg.A_I
    b_I_val = cfg === nothing ? b_I : cfg.b_I
    c_I_val = cfg === nothing ? c_I : cfg.c_I
    Sxo_B_val = cfg === nothing ? Sxo_B : cfg.Sxo_B
    Tscl_B_val = cfg === nothing ? Tscl_B : cfg.Tscl_B
    To_B_val = cfg === nothing ? To_B : cfg.To_B
    Sxo_T_val = cfg === nothing ? 2.0e-11 : cfg.Sxo_T
    To_T_val = cfg === nothing ? 293.0 : cfg.To_T
    Ea_T_val = cfg === nothing ? 63.8e3 : cfg.Ea_T
    dtreaction_val = if cfg === nothing
        Δtreaction
    else
        hyd = is_hydration !== nothing ? is_hydration : (mode == 1)
        hyd ? cfg.dtreaction_hydration : cfg.dtreaction_dehydration
    end

    if mode == 1
        Δtr = -log_completion_rate / (A_I_val * ϕ) * exp(b_I_val * (T - c_I_val)^2)
    elseif mode == 2
        Δtr = -log_completion_rate / (Sxo_B_val * ϕ) * 2.0^((To_B_val - T) / Tscl_B_val)
    elseif mode == 3
        Δtr =
            -log_completion_rate / (Sxo_T_val * ϕ) *
            exp(Ea_T_val / R_GAS * (1.0 / T - 1.0 / To_T_val))
    elseif mode == 9
        Δtr = dtreaction_val
    else
        throw(ArgumentError("unknown mode $mode"))
    end
    return Δtr
end # function compute_dtreaction

"""
Compute molar Gibbs free energy for single dehydration reaction
Wsilicate = Dsilicate + H₂O (16.144)

$(SIGNATURES)

# Details

    - T: temperature
    - pf: fluid pressure
    - XDˢ: molar fraction of dry solid
    - XWˢ: molar fraction of wet solid
    - Δt: timestep size
    - Δtr: total reaction time Δtreaction

# Returns

    - ΔGWD: molar Gibbs free energy for single dehydration reaction (16.165a/b).
"""
@inline function compute_gibbs_free_energy(T, pf, XDˢ, XWˢ, Δt, Δtr; cfg=nothing)
    if T <= 0.0
        throw(DomainError(T, "Absolute temperature must be positive"))
    end
    p_cav = cfg === nothing ? 0.0 : cfg.p_cavitation
    if pf < -p_cav
        throw(DomainError(pf, "Fluid pressure must be >= -$p_cav"))
    end
    if !(0.0 < XDˢ < 1.0) || !(0.0 < XWˢ < 1.0)
        throw(DomainError((XDˢ, XWˢ), "Molar fractions must be strictly in (0, 1)"))
    end
    if Δt < 0.0 || Δtr <= 0.0
        throw(
            DomainError(
                (Δt, Δtr), "Timestep must be non-negative and reaction time positive"
            ),
        )
    end
    dH = cfg === nothing ? ΔHWD : cfg.delta_H
    dS = cfg === nothing ? ΔSWD : cfg.delta_S
    # compute incomplete reaction for short timestep Δt < Δtreaction
    if Δt < Δtr
        # compute ΔG for dehydration reaction (16.145), (16.165b)
        ΔGWD = (dH - T * dS + pf * ΔVWD + RG * T * log(XDˢ / XWˢ)) * (1.0 - Δt / Δtr)
    else
        # Δt ≥ Δtreaction (16.165a)
        ΔGWD = zero(0.0)
    end
    return ΔGWD
end # function compute_gibbs_free_energy

"""
Compute relative enthalpy of system for single dehydration reaction
Wsilicate = Dsilicate + H₂O (16.144).

$(SIGNATURES)

# Details

    - T: temperature
    - pf: fluid pressure
    - XDsolid: molar fraction of dry solid
    - XWsolid: molar fraction of wet solid
    - Δt: timestep size

# Returns

    - Hᵗ: relative enthalpy of system for single dehydration reaction (16.163)
"""
function compute_relative_enthalpy(Xsolid, XWsolid; cfg=nothing, tol=1e-12)
    if !(-tol <= Xsolid <= 1.0 + tol) || !(-tol <= XWsolid <= 1.0 + tol)
        throw(DomainError((Xsolid, XWsolid), "Solid fractions must be in [0, 1]"))
    end
    Xsolid_cl = clamp(Xsolid, 0.0, 1.0)
    XWsolid_cl = clamp(XWsolid, 0.0, 1.0)
    dH = cfg === nothing ? ΔHWD : cfg.delta_H
    return -Xsolid_cl * XWsolid_cl * dH / (MD + MH₂O)
end # function compute_relative_enthalpy

"""
Compute dehydration reaction constant (16.151).

$(SIGNATURES)

# Details

    - T: temperature
    - pf: fluid pressure
    - ΔGWD: Gibbs free energy for dehydration reaction

# Returns

    - KWD: dehydration reaction constant (16.151)
"""
@inline function compute_reaction_constant(T, pf, ΔGWD; cfg=nothing)
    if T <= 0.0
        throw(DomainError(T, "Absolute temperature must be positive"))
    end
    p_cav = cfg === nothing ? 0.0 : cfg.p_cavitation
    if pf < -p_cav
        throw(DomainError(pf, "Fluid pressure must be >= -$p_cav"))
    end
    dH = cfg === nothing ? ΔHWD : cfg.delta_H
    dS = cfg === nothing ? ΔSWD : cfg.delta_S
    # compute reaction constant (16.151)
    return exp(-(dH - T * dS + ΔVWD * pf - ΔGWD) / (RG * T))
end # function compute_reaction_constant

"""
Compute thermodynamic properties at P nodes based on interpolation arrays.

$(SIGNATURES)

# Details

    - DMPSUM: DMP interpolation array
    - DHPSUM: DHP interpolation array
    - WTPSUM: WTP interpolation array
    - DMP: mass transfer term at P nodes
    - DHP: enthalpy transfer/latent heating term at P nodes

# Returns

    - nothing
"""
function compute_thermodynamic_xfer!(
    DMPSUM, DHPSUM, WTPSUM, DMP, DHP, DQPFSUM=nothing, DQPF=nothing
)
    Ny1, Nx1 = size(DMP)
    @inbounds begin
        for j in 1:1:Nx1, i in 1:1:Ny1
            if WTPSUM[i, j] > 0.0
                inv_wt = inv(WTPSUM[i, j])
                DMP[i, j] = DMPSUM[i, j] * inv_wt
                DHP[i, j] = DHPSUM[i, j] * inv_wt
                if DQPF !== nothing && DQPFSUM !== nothing
                    DQPF[i, j] = DQPFSUM[i, j] * inv_wt
                end
            else
                DMP[i, j] = zero(0.0)
                DHP[i, j] = zero(0.0)
                if DQPF !== nothing
                    DQPF[i, j] = zero(0.0)
                end
            end
        end
    end # @inbounds
    return nothing
end # function compute_thermodynamic_xfer!

"""
Compute the ratio of bound-water-free silicate molar volume `VDˢ` to hydrous solid molar volume.

Because 1 mole of hydrous grain combines `1 - XW` moles of dry silicate (`VDˢ`) and `XW` moles
of serpentine (`VWˢ`), its equivalent anhydrous silicate volume is `VDˢ` (distinct from the
unreacted dry-mineral fraction `(1 - XW) * VDˢ / Vˢ`).

$(SIGNATURES)

# Arguments
- `XW`: Wet solid molar fraction in `[0, 1]` [-].

# Returns
- `f_D`: Bound-water-free silicate volume ratio `VDˢ / ((1 - XW) * VDˢ + XW * VWˢ)` [-].

# Throws
- `DomainError`: If `XW` is non-finite or outside `[0, 1]`.
"""
@inline function anhydrous_silicate_volume_fraction(XW::Real)::Float64
    (isfinite(XW) && 0.0 <= XW <= 1.0) ||
        throw(DomainError(XW, "Wet solid molar fraction XW must be finite and in [0, 1]"))
    xw = Float64(XW)
    return VDˢ / ((1.0 - xw) * VDˢ + xw * VWˢ)
end

"""
Compute the maximum wet solid molar fraction reachable by consuming available pore water.

$(SIGNATURES)

# Arguments
- `XW0_cl`: Clamped initial wet solid molar fraction [-].
- `XH2Ot`: Total system water molar fraction [-].
- `XDt`: Total system dry silicate molar fraction [-].
- `phi_m`: Initial marker porosity [-].
- `VH2O`: Molar volume of pore water or ice [m^3/mol].
- `eps_comp`: Composition boundary buffer [-].

# Returns
- `XW_max`: Maximum wet solid molar fraction leaving residual porosity `phimin` [-].
"""
@inline function _max_hydration_wet_fraction(
    XW0_cl::Float64,
    XH2Ot::Float64,
    XDt::Float64,
    phi_m::Float64,
    VH2O::Float64,
    eps_comp::Float64,
)
    phi_m <= phimin && return XW0_cl
    r0_wd = XH2Ot / XDt
    xi_min = phimin / (1.0 - phimin)
    XW_lim = (r0_wd * VH2O - xi_min * VDˢ) / (VH2O + xi_min * (VWˢ - VDˢ))
    return clamp(XW_lim, XW0_cl, 1.0 - eps_comp)
end

"""
Advance fluid-silicate hydration/dehydration on one rock marker and scatter P-node sources.

$(SIGNATURES)

# Arguments
- `m`: Marker index (`Int`).
- `i`, `j`: Lower-left P-node indices (`Int`).
- `weights`: 4-node bilinear interpolation weights [-].
- `tknm`: Marker temperature interpolated from P-nodes [K].
- `pfnm`: Relaxed marker fluid pressure [Pa].
- `XWˢm₀`: Step-start marker wet silicate molar fraction vector [-].
- `XWˢm`: Current-iterate marker wet silicate molar fraction vector [-].
- `phim`: Step-start marker pore-fluid porosity vector [-].
- `phinewm`: Updated marker pore-fluid porosity vector [-].
- `DMPSUM`: P-node volumetric mass-transfer accumulator [1/s].
- `DHPSUM`: P-node reaction enthalpy-transfer accumulator [W/m^3].
- `DQPFSUM`: Optional P-node Darcy fluid source accumulator [1/s], or `nothing`.
- `react_cfg`: Thermochemical reaction configuration (`ReactionConfig`).
- `Δt`: Current computational timestep [s].
- `dt_prev`: Timestep of the previous outer iteration [s].
- `timestep`: Current simulation step index (`Int`).
- `titer`: Current outer thermochemical iteration index (`Int`).
- `backload_step1`: Whether step 1 overwrites `XWˢm₀` and `phim` in place (`Bool`).
- `T_melt`: Pore water-ice melting threshold temperature [K].
- `rho_ice_f`: Frozen pore-ice density below `T_melt` [kg/m^3].
- `VH2O_ice`: Molar volume of frozen pore ice below `T_melt` [m^3/mol].

# Returns
- `nothing`

# Throws
- `DomainError`: If `XWˢm₀[m]` is non-finite or outside `[0, 1]`, or kinetic inputs violate bounds.
"""
@inline function _react_single_marker!(
    m::Int,
    i::Int,
    j::Int,
    weights,
    tknm::Float64,
    pfnm::Float64;
    XWˢm₀,
    XWˢm,
    phim,
    phinewm,
    DMPSUM,
    DHPSUM,
    DQPFSUM,
    react_cfg::ReactionConfig,
    Δt::Float64,
    dt_prev::Float64,
    timestep::Int,
    titer::Int,
    backload_step1::Bool,
    T_melt::Float64,
    rho_ice_f::Float64,
    VH2O_ice::Float64,
)::Nothing
    if !(0.0 <= XWˢm₀[m] <= 1.0)
        throw(
            DomainError(XWˢm₀[m], "Marker wet solid fraction must be in [0, 1] and non-NaN")
        )
    end
    eps_comp = 1.0e-4
    alpha_rel = react_cfg.alpha_relaxation
    XWˢm₀_cl = clamp(XWˢm₀[m], eps_comp, 1.0 - eps_comp)
    XDˢm₀ = 1.0 - XWˢm₀_cl

    VH₂O = ifelse(tknm > T_melt, VH₂Oᶠ, VH2O_ice)
    ρᶠ₀ = ifelse(tknm > T_melt, ρH₂Oᶠ, rho_ice_f)

    KWD_eq = compute_reaction_constant(tknm, pfnm, 0.0; cfg=react_cfg)
    XW_eq = inv(KWD_eq + 1.0)
    is_hydration = XW_eq > XWˢm₀_cl
    is_dehydration = XW_eq < XWˢm₀_cl

    # Frozen solid pore ice cannot hydrate silicate rock; bypass eps_comp and Picard blend.
    frozen = is_hydration && tknm <= T_melt
    rx_active = is_hydration ? react_cfg.hydration_active : react_cfg.dehydration_active
    skip_rx = !(is_hydration || is_dehydration) || !rx_active
    if frozen ||
        (skip_rx && (titer == 1 || isapprox(XWˢm[m], XWˢm₀[m]; atol=1.0e-15, rtol=0.0)))
        XWˢm[m] = XWˢm₀[m]
        phinewm[m] = phim[m]
        return nothing
    end
    Δtr = if skip_rx
        1.0e30
    else
        mode = is_hydration ? react_cfg.hydration_mode : react_cfg.dehydration_mode
        compute_Δtreaction(tknm, phim[m], mode; cfg=react_cfg, is_hydration=is_hydration)
    end

    Xᶠ₀ =
        phim[m] * (XWˢm₀_cl * VWˢ + XDˢm₀ * VDˢ) /
        ((1.0 - phim[m]) * VH₂O + phim[m] * (XWˢm₀_cl * VWˢ + XDˢm₀ * VDˢ))
    Xˢ₀ = 1.0 - Xᶠ₀
    XH₂Oᵗ = (XWˢm₀_cl * Xˢ₀ + Xᶠ₀) / (1.0 + XWˢm₀_cl * Xˢ₀)
    XDᵗ = 1.0 - XH₂Oᵗ
    ρˢ₀ = (MD + MH₂O * XWˢm₀_cl) / (VDˢ * XDˢm₀ + VWˢ * XWˢm₀_cl)

    XWˢm₁ = if skip_rx
        XWˢm₀_cl
    else
        ΔGWD_star = compute_gibbs_free_energy(
            tknm, pfnm, XDˢm₀, XWˢm₀_cl, Δt, Δtr; cfg=react_cfg
        )
        KWD_star = compute_reaction_constant(tknm, pfnm, ΔGWD_star; cfg=react_cfg)
        inv(KWD_star + 1.0)
    end

    XW_max = _max_hydration_wet_fraction(XWˢm₀_cl, XH₂Oᵗ, XDᵗ, phim[m], VH₂O, eps_comp)
    XWˢm₁ = clamp(XWˢm₁, eps_comp, ifelse(XWˢm₁ > XWˢm₀_cl, XW_max, 1.0 - eps_comp))

    XWˢm₁_rel = if titer > 1
        XW_p = clamp(XWˢm[m], eps_comp, 1.0 - eps_comp)
        XW_c = clamp(XW_eq, eps_comp, ifelse(XW_eq > XWˢm₀_cl, XW_max, 1.0 - eps_comp))
        L0 = log((1.0 - XWˢm₀_cl) / XWˢm₀_cl)
        t_c = Δtr * (log((1.0 - XW_c) / XW_c) - L0) / (log(KWD_eq) - L0)
        scale = min(Δt, t_c) / min(dt_prev, t_c)
        same_xw_p = isapprox(XW_p, XWˢm₀_cl; atol=1.0e-15, rtol=0.0)
        unit_scale = isapprox(scale, 1.0; atol=1.0e-15, rtol=0.0)
        XW_prev_s = if skip_rx || same_xw_p || !(t_c > 0.0) || unit_scale
            XW_p
        else
            L_s = L0 + (log((1.0 - XW_p) / XW_p) - L0) * scale
            inv(exp(L_s) + 1.0)
        end
        XW_prev = clamp(
            XW_prev_s, eps_comp, ifelse(XW_prev_s > XWˢm₀_cl, XW_max, 1.0 - eps_comp)
        )
        alpha_rel * XWˢm₁ + (1.0 - alpha_rel) * XW_prev
    else
        XWˢm₁
    end
    XWˢm₁_star = clamp(
        XWˢm₁_rel, eps_comp, ifelse(XWˢm₁_rel > XWˢm₀_cl, XW_max, 1.0 - eps_comp)
    )
    XDˢm₁_star = 1.0 - XWˢm₁_star

    Xˢ₁ = clamp(XDᵗ / (1.0 - XDᵗ * XWˢm₁_star), 0.0, 1.0)
    Xᶠ₁ = 1.0 - Xˢ₁

    if 0.0 < Xᶠ₁ < 1.0
        unchanged_xw = isapprox(XWˢm₁_star, XWˢm₀_cl; atol=1.0e-15, rtol=0.0)
        if unchanged_xw && (XWˢm₀[m] <= eps_comp || XWˢm₀[m] >= 1.0 - eps_comp)
            XWˢm[m] = XWˢm₀[m]
            phinewm[m] = phim[m]
            return nothing
        end
        ϕ₁ = Xᶠ₁ * VH₂O / (Xᶠ₁ * VH₂O + Xˢ₁ * (XWˢm₁_star * VWˢ + XDˢm₁_star * VDˢ))
        ϕ_new = clamp(ϕ₁, phimin, phimax)
        ρˢ₁ = (MD + MH₂O * XWˢm₁_star) / (VDˢ * XDˢm₁_star + VWˢ * XWˢm₁_star)
        RV = (ρˢ₁ * (1.0 - ϕ_new) + ρᶠ₀ * ϕ_new) / (ρˢ₀ * (1.0 - phim[m]) + ρᶠ₀ * phim[m])
        Γmass = (ρˢ₀ * RV * (1.0 - phim[m]) - ρˢ₁ * (1.0 - ϕ_new)) / Δt
        ΔMm = react_cfg.fluid_overpressure_coupling ? (-Γmass / ρˢ₁) : ((1.0 - RV) / Δt)
        dh_rxn = react_cfg.delta_H / MH₂O
        ΔHm = ifelse(unchanged_xw, zero(0.0), -Γmass * dh_rxn)
        ΔQmᶠ = Γmass / ρᶠ₀

        XWˢm[m] = XWˢm₁_star
        phinewm[m] = ϕ_new

        if backload_step1 && timestep == 1
            XWˢm₀[m] = XWˢm[m]
            phim[m] = phinewm[m]
        end

        interpolate_add_to_grid!(i, j, weights, ΔMm, DMPSUM)
        interpolate_add_to_grid!(i, j, weights, ΔHm, DHPSUM)
        if DQPFSUM !== nothing
            interpolate_add_to_grid!(i, j, weights, ΔQmᶠ, DQPFSUM)
        end
    end
    return nothing
end

"""
Perform hydrothermomechanical iterations to time step thermal field at P nodes.

$(SIGNATURES)

# Details

    - DMP: mass transfer term at P nodes
    - DHP: enthalpy transfer/latent heating term at P nodes
    - DMPSUM: interpolation of DMP (mass transfer term) at P nodes
    - DHPSUM: interpolation of DHP (enthalpy transfer term) at P nodes
    - WTPSUM: interpolation weights at P nodes
    - pf: fluid pressure at P nodes
    - tk2: next temperature at P nodes
    - tm: type of markers
    - xm: x-coordinate of markers
    - ym: y-coordinate of markers
    - XWˢm₀: previous marker wet silicate (solid) fraction
    - XWˢm: current marker wet silicate (solid) fraction
    - phim: current marker porosity
    - phinewm: next generation marker porosity
    - pfm₀: previous marker fluid pressure
    - marknum: current total number of markers
    - Δt: current time step length
    - dt_prev: time step of the previous iterate `XWˢm`; for `titer > 1` its log-odds
      `ln(XD/XW)` relative to the start value are scaled by `min(Δt, t_c) / min(dt_prev, t_c)`
      before the under-relaxation, where `t_c ≤ Δtr` is the time at which the reaction time
      or the pore-water ceiling stops the clamped path (default `Δt`, no scaling)
    - timestep: current time step
    - titer: current thermochemical iteration number
    - tmfluidphase: pore water-ice melting threshold [K]
    - rho_ice: frozen pore-ice density below `tmfluidphase` [kg/m^3]

# Returns

    - nothing
"""
function perform_thermochemical_reaction!(
    DMP,
    DHP,
    DMPSUM,
    DHPSUM,
    WTPSUM,
    pf,
    tk2,
    tm,
    xm,
    ym,
    XWˢm₀,
    XWˢm,
    phim,
    phinewm,
    pfm₀,
    marknum,
    Δt,
    timestep,
    titer;
    coords::GridCoordinates=default_grid_coordinates(),
    DQPF=nothing,
    DQPFSUM=nothing,
    cfg=nothing,
    backload_step1::Bool=true,
    dt_prev::Real=Δt,
    tmfluidphase::Real=Erebus.tmfluidphase,
    rho_ice::Real=ρH₂Oᶠ,
)
    react_cfg = if cfg === nothing
        ReactionConfig()
    elseif cfg isa ReactionConfig
        cfg
    elseif hasproperty(cfg, :reaction)
        cfg.reaction
    else
        ReactionConfig()
    end

    (isfinite(Δt) && Δt > 0.0) || throw(DomainError(Δt, "Δt must be positive and finite"))
    (isfinite(dt_prev) && dt_prev > 0.0) ||
        throw(DomainError(dt_prev, "dt_prev must be positive and finite"))
    (isfinite(tmfluidphase) && tmfluidphase > 0.0) ||
        throw(DomainError(tmfluidphase, "tmfluidphase must be positive and finite"))
    (isfinite(rho_ice) && rho_ice > 0.0) ||
        throw(DomainError(rho_ice, "rho_ice must be positive and finite"))

    if !react_cfg.active
        DMP .= zero(0.0)
        DHP .= zero(0.0)
        if DQPF !== nothing
            DQPF .= zero(0.0)
        end
        return nothing
    end

    reset_thermochemical_properties!(DMPSUM, DHPSUM, WTPSUM, DQPFSUM)
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p

    pfcoeff_val = react_cfg.pfcoeff
    p_cav = react_cfg.p_cavitation
    has_grid_pf = any(!iszero, pf)
    dt_f = Float64(Δt)
    dt_prev_f = Float64(dt_prev)
    T_melt = Float64(tmfluidphase)
    rho_ice_f = Float64(rho_ice)
    VH2O_ice = MH₂O / rho_ice_f

    @inbounds begin
        for m in 1:1:marknum
            i, j, weights = fix_weights(
                xm[m],
                ym[m],
                xp_val,
                yp_val,
                dx_val,
                dy_val,
                jmin_p_val,
                jmax_p_val,
                imin_p_val,
                imax_p_val,
            )
            interpolate_add_to_grid!(i, j, weights, one(1.0), WTPSUM)
            if tm[m] < 3
                tknm = dot4(grid_vector(i, j, tk2), weights)
                pfnm = if has_grid_pf
                    max(-p_cav, dot4(grid_vector(i, j, pf), weights))
                else
                    max(-p_cav, pfm₀[m])
                end
                if titer > 2
                    pfnm = pfnm * (1.0 - pfcoeff_val) + pfm₀[m] * pfcoeff_val
                end
                pfm₀[m] = pfnm

                _react_single_marker!(
                    m,
                    i,
                    j,
                    weights,
                    tknm,
                    pfnm;
                    XWˢm₀=XWˢm₀,
                    XWˢm=XWˢm,
                    phim=phim,
                    phinewm=phinewm,
                    DMPSUM=DMPSUM,
                    DHPSUM=DHPSUM,
                    DQPFSUM=DQPFSUM,
                    react_cfg=react_cfg,
                    Δt=dt_f,
                    dt_prev=dt_prev_f,
                    timestep=Int(timestep),
                    titer=Int(titer),
                    backload_step1=backload_step1,
                    T_melt=T_melt,
                    rho_ice_f=rho_ice_f,
                    VH2O_ice=VH2O_ice,
                )
            end
        end

        compute_thermodynamic_xfer!(DMPSUM, DHPSUM, WTPSUM, DMP, DHP, DQPFSUM, DQPF)
    end
    @info "min/max mass transfer term" extrema(DMP)
    @info "min/max enthalpy transfer term" extrema(DHP)
    if DQPF !== nothing
        @info "min/max fluid source term" extrema(DQPF)
    end
    return nothing
end # function perform_thermochemical_reaction!
