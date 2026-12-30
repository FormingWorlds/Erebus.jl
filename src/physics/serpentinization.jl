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
Return Clausius-Clapeyron serpentine dehydration equilibrium temperature `T_eq(pf)` [K].

$(SIGNATURES)

# Arguments
- `dH`: Molar enthalpy of dehydration [J/mol].
- `dS`: Molar entropy of dehydration [J/(mol K)].
- `pf`: Pore fluid pressure [Pa].

# Returns
- `T_eq`: Equilibrium dehydration temperature `(dH + pf * ΔVWD) / dS` [K].
"""
@inline _dehydration_equilibrium_temperature(dH, dS, pf) = (dH + pf * ΔVWD) / dS

# Gibbs roots [K] for 5 lizardite = 6 forsterite + talc + 9 water (ds62 and IAPWS-95).
const SERPENTINE_TEMPERATURES = (
    406.50796025496334,
    413.0785217649205,
    419.8689868621401,
    426.8908767945096,
    434.1565202430093,
    441.6791138474763,
    449.4727832476399,
    457.55264207418696,
    465.93484484986556,
    474.6366275802021,
    483.67632659513833,
    493.0733614489752,
    502.8481606435445,
    513.0219984514338,
    523.6166953683759,
    534.6541108122374,
    546.1553198241397,
    558.1393075751852,
    570.6209220533777,
    583.6076698152257,
    597.0946703627739,
    611.056594180295,
    625.434457314617,
    640.1131385216279,
    654.8807634044687,
    669.348150435065,
    682.7620723467066,
    686.7598365908053,
    690.3700710086018,
    693.4528053625755,
    695.912716239561,
    697.9253658922754,
    699.7657361882469,
    705.3874754917852,
    711.9587655746765,
)

"""
Interpolate the temperature of lizardite breakdown in log pressure.

# Arguments
- `p`: hydrostatic pressure of the rock [Pa].

# Returns
- Equilibrium temperature [K], held at the end values outside 1 kPa to 100 MPa.

# Throws
- `DomainError` if the pressure is negative or nonfinite.
"""
@inline function serpentine_temperature(p::Real)::Float64
    isfinite(p) && p >= 0 ||
        throw(DomainError(p, "Rock pressure must be finite and nonnegative"))
    temperatures = SERPENTINE_TEMPERATURES
    p <= 1e3 && return first(temperatures)
    p >= 1e8 && return last(temperatures)
    # Six intervals per decade, with thirds of each interval from 21.544 to 46.416 MPa.
    x = 6.0 * log10(Float64(p) / 1e3)
    u = x + 2.0 * clamp(x - 26.0, 0.0, 2.0)
    i = min(floor(Int, u), length(temperatures) - 2)
    return temperatures[i + 1] + (u-i) * (temperatures[i + 2] - temperatures[i + 1])
end

"""
Select the equilibrium curve for the reaction.

# Arguments
- `cfg`: reaction settings.
- `p`: rock pressure for `:mineral_data`, fluid pressure otherwise [Pa].

# Returns
- Equilibrium temperature [K].

# Throws
- `DomainError` for negative or nonfinite rock pressure.
"""
@inline function _dehydration_equilibrium_temperature(cfg, p)
    cfg.equilibrium_mode === :mineral_data && return serpentine_temperature(p)
    return _dehydration_equilibrium_temperature(cfg.delta_H, cfg.delta_S, p)
end

"""
Return the heat of dehydration into liquid water.

# Arguments
- `cfg`: reaction settings.

# Returns
- Heat per mole of water [J/mol]. Without a separate liquid heat the reaction uses `delta_H`.
"""
@inline function _liquid_reaction_heat(cfg)
    if cfg.equilibrium_mode === :mineral_data && !isnan(cfg.delta_H_liquid)
        return cfg.delta_H_liquid
    end
    return cfg.delta_H
end

"""
Evaluate standard-state molar free energy of dehydration `Wsilicate -> Dsilicate + H2O`.

$(SIGNATURES)

# Arguments
- `T`: Temperature [K].
- `pf`: rock pressure for `:mineral_data`, pore fluid pressure otherwise [Pa].
- `cfg`: `ReactionConfig` using `cfg.equilibrium_mode`, or `nothing` for compiled Gerya (2019) `:solid_solution` constants (`ΔHWD`, `ΔSWD`).

# Returns
- `ΔG0`: Standard-state molar Gibbs free energy of dehydration [J/mol].

# Throws
- `ArgumentError`: If the equilibrium mode is unknown.
- `DomainError`: If `cfg.delta_S` or `cfg.dT_dehydration` is non-positive or non-finite.
"""
@inline function _standard_dehydration_free_energy(T, pf, cfg)
    cfg === nothing && return ΔHWD - T * ΔSWD + pf * ΔVWD
    dH = cfg.delta_H
    dS = cfg.delta_S
    (isfinite(dS) && dS > 0.0) ||
        throw(DomainError(dS, "Reaction entropy delta_S must be positive and finite"))
    eq_mode = cfg.equilibrium_mode
    if eq_mode === :solid_solution
        return dH - T * dS + pf * ΔVWD
    elseif eq_mode in (:univariant, :mineral_data)
        eq_mode === :mineral_data &&
            !isfinite(T) &&
            throw(DomainError(T, "Temperature must be finite"))
        dT_deh = cfg.dT_dehydration
        (isfinite(dT_deh) && dT_deh > 0.0) || throw(
            DomainError(
                dT_deh,
                "Dehydration transition width dT_dehydration must be positive and finite",
            ),
        )
        T_eq = _dehydration_equilibrium_temperature(cfg, pf)
        return RG * T * clamp(4.0 * (T_eq - T) / dT_deh, -500.0, 500.0)
    else
        throw(
            ArgumentError(
                "equilibrium_mode must be :univariant, :mineral_data or :solid_solution, got :$eq_mode",
            ),
        )
    end
end

"""
Compute molar Gibbs free energy for single dehydration reaction
Wsilicate = Dsilicate + H₂O (16.144).

$(SIGNATURES)

# Arguments
- `T`: Temperature [K].
- `pf`: rock pressure for `:mineral_data`, pore fluid pressure otherwise [Pa].
- `XDˢ`: Molar fraction of dry solid in `(0, 1)` [-].
- `XWˢ`: Molar fraction of wet solid in `(0, 1)` [-].
- `Δt`: Timestep duration [s].
- `Δtr`: Characteristic reaction time `Δtreaction` [s].

# Keyword Arguments
- `cfg`: `nothing` (default, using low-level `:solid_solution` constants `ΔHWD`, `ΔSWD`, `ΔVWD`) or a `ReactionConfig` (`ReactionConfig()` selects `:univariant`).

# Returns
- `ΔGWD`: Relaxed molar Gibbs free energy of dehydration [J/mol].

# Throws
- `DomainError`: If `T`, `pf`, `XDˢ`, `XWˢ`, `Δt`, `Δtr`, or thermodynamic widths violate bounds.
- `ArgumentError`: If `cfg.equilibrium_mode` is unrecognized.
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
    ΔG0 = _standard_dehydration_free_energy(T, pf, cfg)
    if Δt < Δtr
        return (ΔG0 + RG * T * log(XDˢ / XWˢ)) * (1.0 - Δt / Δtr)
    end
    return zero(0.0)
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
    dH = cfg === nothing ? ΔHWD : _liquid_reaction_heat(cfg)
    return -Xsolid_cl * XWsolid_cl * dH / (MD + MH₂O)
end # function compute_relative_enthalpy

"""
Compute dehydration reaction equilibrium or kinetically relaxed constant `KWD`.

$(SIGNATURES)

# Arguments
- `T`: Temperature [K].
- `pf`: rock pressure for `:mineral_data`, pore fluid pressure otherwise [Pa].
- `ΔGWD`: Relaxed molar Gibbs free energy of dehydration [J/mol].

# Keyword Arguments
- `cfg`: `nothing` (default, using low-level `:solid_solution` constants `ΔHWD`, `ΔSWD`, `ΔVWD`) or a `ReactionConfig` (`ReactionConfig()` selects `:univariant`).

# Returns
- `KWD`: Dimensionless dehydration reaction constant `XDˢ / XWˢ` [-].

# Throws
- `DomainError`: If `T`, `pf`, or thermodynamic widths violate bounds.
- `ArgumentError`: If `cfg.equilibrium_mode` is unrecognized.
"""
@inline function compute_reaction_constant(T, pf, ΔGWD; cfg=nothing)
    if T <= 0.0
        throw(DomainError(T, "Absolute temperature must be positive"))
    end
    p_cav = cfg === nothing ? 0.0 : cfg.p_cavitation
    if pf < -p_cav
        throw(DomainError(pf, "Fluid pressure must be >= -$p_cav"))
    end
    ΔG0 = _standard_dehydration_free_energy(T, pf, cfg)
    return exp(clamp(-(ΔG0 - ΔGWD) / (RG * T), -500.0, 500.0))
end # function compute_reaction_constant

"""
Normalize P-node thermochemical mass, enthalpy, fluid source, and reaction heat-capacity sums.

$(SIGNATURES)

# Arguments
- `DMPSUM`: Weighted P-node mass-transfer sum [1/s].
- `DHPSUM`: Weighted P-node reaction enthalpy-rate sum [W/m^3].
- `WTPSUM`: P-node bilinear interpolation weight sum [-].
- `DMP`: Output P-node mass-transfer rate [1/s].
- `DHP`: Output P-node reaction enthalpy rate [W/m^3].
- `DQPFSUM`: Optional weighted P-node fluid source sum [1/s], or `nothing`.
- `DQPF`: Optional output P-node fluid source rate [1/s], or `nothing`.

# Keyword Arguments
- `CRXNSUM`: Optional weighted P-node reaction heat-capacity sum [J/(m^3 K)], or `nothing`.
- `C_rxn`: Optional output P-node reaction heat capacity [J/(m^3 K)], or `nothing`.

# Returns
- `nothing`
"""
function compute_thermodynamic_xfer!(
    DMPSUM,
    DHPSUM,
    WTPSUM,
    DMP,
    DHP,
    DQPFSUM=nothing,
    DQPF=nothing;
    CRXNSUM=nothing,
    C_rxn=nothing,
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
                if C_rxn !== nothing && CRXNSUM !== nothing
                    C_rxn[i, j] = CRXNSUM[i, j] * inv_wt
                end
            else
                DMP[i, j] = zero(0.0)
                DHP[i, j] = zero(0.0)
                if DQPF !== nothing
                    DQPF[i, j] = zero(0.0)
                end
                if C_rxn !== nothing
                    C_rxn[i, j] = zero(0.0)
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
- `phi_min`: Smallest porosity of the pore flow [-].
- `a_metal`: Volume of the metal that comes with 1 mole of silicate [m^3/mol].

# Returns
- `XW_max`: Maximum wet solid molar fraction leaving residual porosity `phi_min` [-].
"""
@inline function _max_hydration_wet_fraction(
    XW0_cl::Float64,
    XH2Ot::Float64,
    XDt::Float64,
    phi_m::Float64,
    VH2O::Float64,
    eps_comp::Float64;
    phi_min::Float64=phimin,
    a_metal::Float64=0.0,
)
    phi_m <= phi_min && return XW0_cl
    r0_wd = XH2Ot / XDt
    xi_min = phi_min / (1.0 - phi_min)
    XW_lim = (r0_wd * VH2O - xi_min * (VDˢ + a_metal)) / (VH2O + xi_min * (VWˢ - VDˢ))
    return clamp(XW_lim, XW0_cl, 1.0 - eps_comp)
end

"""
Compute non-negative linearized volumetric reaction heat capacity `C_rxn` on one rock marker.

$(SIGNATURES)

# Arguments
- `tknm`: Marker temperature [K].
- `pfnm`: Rock pressure for `:mineral_data`, fluid pressure otherwise [Pa].
- `XW0_cl`: Clamped step-start wet solid molar fraction [-].
- `XW_raw`: Unclamped kinetically relaxed wet solid molar fraction [-].
- `XW_star`: Relaxed and clamped current-iterate wet solid molar fraction [-].
- `XW_max`: Pore-water-limited wet solid ceiling [-].
- `n_D1`: Structural silicate molar density in reacted volume [mol/m^3].
- `Δt`: Current timestep [s].
- `Δtr`: Characteristic reaction time [s].
- `titer`: Outer thermochemical iteration index (`Int`).
- `eps_comp`: Composition boundary buffer [-].
- `react_cfg`: Reaction configuration (`ReactionConfig`).

# Returns
- `C_rxn_m`: Non-negative volumetric reaction heat capacity [J/(m^3 K)].
"""
@inline function _marker_reaction_heat_capacity(
    tknm::Float64,
    pfnm::Float64,
    XW0_cl::Float64,
    XW_raw::Float64,
    XW_star::Float64,
    XW_max::Float64,
    n_D1::Float64,
    Δt::Float64,
    Δtr::Float64,
    titer::Int,
    eps_comp::Float64,
    react_cfg::ReactionConfig,
)::Float64
    s = min(1.0, Δt / Δtr)
    T_eq = _dehydration_equilibrium_temperature(react_cfg, pfnm)
    dlogK_dT = if react_cfg.equilibrium_mode in (:univariant, :mineral_data)
        arg = 4.0 * (T_eq - tknm) / react_cfg.dT_dehydration
        abs(arg) < 500.0 ? (4.0 / react_cfg.dT_dehydration) : 0.0
    else
        (react_cfg.delta_H + pfnm * ΔVWD) / (RG * tknm * tknm)
    end
    alpha_eff = titer > 1 ? react_cfg.alpha_relaxation : 1.0
    xw_hi = XW_raw > XW0_cl ? XW_max : (1.0 - eps_comp)
    dXW_tan = if eps_comp < XW_raw < xw_hi
        alpha_eff * s * XW_raw * (1.0 - XW_raw) * dlogK_dT
    else
        0.0
    end
    dXW_eff = if XW_star < XW0_cl - 1.0e-15
        w_deh = if react_cfg.equilibrium_mode in (:univariant, :mineral_data)
            react_cfg.dT_dehydration
        else
            max(react_cfg.dT_dehydration, 50.0)
        end
        max(dXW_tan, (XW0_cl - XW_star) / (abs(tknm - T_eq) + w_deh))
    else
        dXW_tan
    end
    return max(0.0, n_D1 * _liquid_reaction_heat(react_cfg) * dXW_eff)
end

"""
Advance fluid-silicate hydration/dehydration on one rock marker and scatter P-node sources.

$(SIGNATURES)

# Arguments
- `m`: Marker index (`Int`).
- `i`, `j`: Lower-left P-node indices (`Int`).
- `weights`: 4-node bilinear interpolation weights [-].
- `tknm`: Marker temperature interpolated from P-nodes [K].
- `pfnm`: Rock pressure for `:mineral_data`, relaxed fluid pressure otherwise [Pa].

# Keyword Arguments
- `XWˢm₀`: Step-start marker wet silicate molar fraction vector [-].
- `XWˢm`: Current-iterate marker wet silicate molar fraction vector [-].
- `phim`: Step-start marker pore-fluid porosity vector [-].
- `phinewm`: Updated marker pore-fluid porosity vector [-].
- `DMPSUM`: P-node volumetric mass-transfer accumulator [1/s].
- `DHPSUM`: P-node reaction enthalpy-transfer accumulator [W/m^3].
- `DQPFSUM`: Optional P-node Darcy fluid source accumulator [1/s], or `nothing`.
- `CRXNSUM`: Optional P-node reaction heat-capacity accumulator [J/(m^3 K)], or `nothing`.
- `react_cfg`: Thermochemical reaction configuration (`ReactionConfig`).
- `Δt`: Current computational timestep [s].
- `dt_prev`: Timestep of the previous outer iteration [s].
- `timestep`: Current simulation step index (`Int`).
- `titer`: Current outer thermochemical iteration index (`Int`).
- `backload_step1`: Whether step 1 overwrites `XWˢm₀` and `phim` in place (`Bool`).
- `T_melt`: Pore water-ice melting threshold temperature [K].
- `T_hyd_min`: Minimum liquid-water temperature for forward hydration [K].
- `rho_ice_f`: Frozen pore-ice density below `T_melt` [kg/m^3].
- `VH2O_ice`: Molar volume of frozen pore ice below `T_melt` [m^3/mol].
- `phi_min`, `phi_max`: Porosity limits of the pore flow [-].
- `a_metal`: Volume of the metal that comes with 1 mole of silicate [m^3/mol]; it does not react.
- `rho_metal`: Density of the metal [kg/m^3].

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
    CRXNSUM=nothing,
    react_cfg::ReactionConfig,
    Δt::Float64,
    dt_prev::Float64,
    timestep::Int,
    titer::Int,
    backload_step1::Bool,
    T_melt::Float64,
    T_hyd_min::Float64,
    rho_ice_f::Float64,
    VH2O_ice::Float64,
    phi_min::Float64,
    phi_max::Float64,
    a_metal::Float64=0.0,
    rho_metal::Float64=0.0,
)::Nothing
    # Volumes of dry and hydrated silicate and mass of the solid per mole of silicate, with metal
    V_dry, V_wet, M_metal = VDˢ + a_metal, VWˢ + a_metal, a_metal * rho_metal
    if !(0.0 <= XWˢm₀[m] <= 1.0)
        throw(
            DomainError(XWˢm₀[m], "Marker wet solid fraction must be in [0, 1] and non-NaN")
        )
    end
    eps_comp = 1.0e-4
    alpha_rel = react_cfg.alpha_relaxation
    # The mass balance starts from the true composition, the logarithms from the clamped one
    XW₀ = XWˢm₀[m]
    XWˢm₀_cl = clamp(XW₀, eps_comp, 1.0 - eps_comp)

    VH₂O = ifelse(tknm > T_melt, VH₂Oᶠ, VH2O_ice)
    ρᶠ₀ = ifelse(tknm > T_melt, ρH₂Oᶠ, rho_ice_f)

    KWD_eq = compute_reaction_constant(tknm, pfnm, 0.0; cfg=react_cfg)
    XW_eq = inv(KWD_eq + 1.0)
    is_hydration = XW_eq > XWˢm₀_cl
    is_dehydration = XW_eq < XWˢm₀_cl

    # Frozen or partially melting pore ice cannot hydrate silicate rock.
    frozen = is_hydration && tknm <= T_hyd_min
    rx_active = is_hydration ? react_cfg.hydration_active : react_cfg.dehydration_active
    skip_rx = !(is_hydration || is_dehydration) || !rx_active
    if frozen ||
        (skip_rx && (titer == 1 || isapprox(XWˢm[m], XWˢm₀[m]; atol=1.0e-15, rtol=0.0)))
        if !frozen &&
            !is_hydration &&
            CRXNSUM !== nothing &&
            react_cfg.dehydration_active &&
            (eps_comp < XW_eq < 1.0 - eps_comp) &&
            phim[m] < 1.0
            dtr_eq = compute_Δtreaction(
                tknm, phim[m], react_cfg.dehydration_mode; cfg=react_cfg, is_hydration=false
            )
            n_D0 = (1.0 - phim[m]) / (V_dry * (1.0 - XW₀) + V_wet * XW₀)
            c_eq = _marker_reaction_heat_capacity(
                tknm,
                pfnm,
                XWˢm₀_cl,
                XW_eq,
                XWˢm₀_cl,
                1.0 - eps_comp,
                n_D0,
                Δt,
                dtr_eq,
                titer,
                eps_comp,
                react_cfg,
            )
            c_eq > 0.0 && interpolate_add_to_grid!(i, j, weights, c_eq, CRXNSUM)
        end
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

    Vˢ₀ = XW₀ * V_wet + (1.0 - XW₀) * V_dry
    Xᶠ₀ = phim[m] * Vˢ₀ / ((1.0 - phim[m]) * VH₂O + phim[m] * Vˢ₀)
    # A trace of silicate in metal is lost in the difference from 1
    Xˢ₀ = if a_metal > 0.0
        (1.0 - phim[m]) * VH₂O / ((1.0 - phim[m]) * VH₂O + phim[m] * Vˢ₀)
    else
        1.0 - Xᶠ₀
    end
    XH₂Oᵗ = (XW₀ * Xˢ₀ + Xᶠ₀) / (1.0 + XW₀ * Xˢ₀)
    XDᵗ = a_metal > 0.0 ? Xˢ₀ / (1.0 + XW₀ * Xˢ₀) : 1.0 - XH₂Oᵗ
    ρˢ₀ = (MD + MH₂O * XW₀ + M_metal) / Vˢ₀

    XW_raw = if skip_rx
        XWˢm₀_cl
    else
        ΔGWD_star = compute_gibbs_free_energy(
            tknm, pfnm, 1.0 - XWˢm₀_cl, XWˢm₀_cl, Δt, Δtr; cfg=react_cfg
        )
        KWD_star = compute_reaction_constant(tknm, pfnm, ΔGWD_star; cfg=react_cfg)
        inv(KWD_star + 1.0)
    end

    XW_max = _max_hydration_wet_fraction(
        XWˢm₀_cl, XH₂Oᵗ, XDᵗ, phim[m], VH₂O, eps_comp; phi_min=phi_min, a_metal=a_metal
    )
    XWˢm₁ = clamp(XW_raw, eps_comp, ifelse(XW_raw > XWˢm₀_cl, XW_max, 1.0 - eps_comp))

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
        ϕ₁ = Xᶠ₁ * VH₂O / (Xᶠ₁ * VH₂O + Xˢ₁ * (XWˢm₁_star * V_wet + XDˢm₁_star * V_dry))
        ϕ_new = clamp(ϕ₁, phi_min, phi_max)
        Vˢ₁ = V_dry * XDˢm₁_star + V_wet * XWˢm₁_star
        ρˢ₁ = (MD + MH₂O * XWˢm₁_star + M_metal) / Vˢ₁
        RV = (ρˢ₁ * (1.0 - ϕ_new) + ρᶠ₀ * ϕ_new) / (ρˢ₀ * (1.0 - phim[m]) + ρᶠ₀ * phim[m])
        Γmass = (ρˢ₀ * RV * (1.0 - phim[m]) - ρˢ₁ * (1.0 - ϕ_new)) / Δt
        # The silicate of the marker stays, so its minerals change their volume by Vˢ₁ / Vˢ₀
        ΔMm = if react_cfg.fluid_overpressure_coupling
            (1.0 - ϕ_new) * (1.0 - Vˢ₀ / Vˢ₁) / Δt
        else
            (1.0 - RV) / Δt
        end
        dh_rxn = _liquid_reaction_heat(react_cfg) / MH₂O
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
        if CRXNSUM !== nothing && !skip_rx
            n_D1 = (1.0 - ϕ_new) / Vˢ₁
            c_rxn_m = _marker_reaction_heat_capacity(
                tknm,
                pfnm,
                XWˢm₀_cl,
                XW_raw,
                XWˢm₁_star,
                XW_max,
                n_D1,
                Δt,
                Δtr,
                titer,
                eps_comp,
                react_cfg,
            )
            c_rxn_m > 0.0 && interpolate_add_to_grid!(i, j, weights, c_rxn_m, CRXNSUM)
        end
    end
    return nothing
end

"""
Volume of a rock marker relative to that of a marker at the start of a run.

$(SIGNATURES)

It weights the sources of the marker at the P nodes. A marker that gave half of its rock to a
new marker counts half, so the sum over both stays the same.

# Arguments
- `m`: rock marker index
- `ctx`: NamedTuple with `n_rock_m` (amount of rock [mol], or per metre of depth [mol/m]),
  `v_metal_m` (volume of metal [m^3], or [m^2]; `nothing` without metal), the
  start composition `XW0`, the start porosity `phim`, the marker area `area` [m^2] and the ring
  lengths `w3d_m` [m], or `nothing` for a depth of 1 m

# Returns
- `Float64`: relative volume [-], 1 without `n_rock_m` or for a ring without length
"""
@inline function _marker_volume_share(m::Int, ctx)::Float64
    ctx.n_rock_m === nothing && return 1.0
    depth = ctx.w3d_m === nothing ? 1.0 : ctx.w3d_m[m]
    depth > 0.0 || return 1.0
    v_metal = ctx.v_metal_m === nothing ? 0.0 : ctx.v_metal_m[m]
    solid = solid_rock_volume(ctx.n_rock_m[m], ctx.XW0[m], v_metal)
    return solid / ((1.0 - ctx.phim[m]) * ctx.area * depth)
end

"""
Evaluate and scatter thermochemical hydration/dehydration of a single marker `m` into P-node accumulators.

$(SIGNATURES)

# Arguments
- `m`: Active marker index (`Int`).
- `ctx`: NamedTuple of marker arrays, P-node accumulators, and reaction parameters.

# Returns
- `nothing`
"""
@inline function _scatter_react_marker!(m::Int, ctx)::Nothing
    @inbounds begin
        i, j, weights = fix_weights(
            ctx.xm[m],
            ctx.ym[m],
            ctx.xp_val,
            ctx.yp_val,
            ctx.dx_val,
            ctx.dy_val,
            ctx.jmin_p_val,
            ctx.jmax_p_val,
            ctx.imin_p_val,
            ctx.imax_p_val,
        )
        share = ctx.tm[m] < 3 ? _marker_volume_share(m, ctx) : 1.0
        interpolate_add_to_grid!(i, j, weights, share, ctx.WTPSUM)
        if ctx.tm[m] < 3
            tknm = dot4(grid_vector(i, j, ctx.tk2), weights)
            pfnm = if ctx.has_grid_pf
                max(-ctx.p_cav, dot4(grid_vector(i, j, ctx.pf), weights))
            else
                max(-ctx.p_cav, ctx.pfm0[m])
            end
            if ctx.titer > 2
                pfnm = pfnm * (1.0 - ctx.pfcoeff_val) + ctx.pfm0[m] * ctx.pfcoeff_val
            end
            ctx.pfm0[m] = pfnm
            x_metal = ctx.Xfe_bulk === nothing ? 0.0 : ctx.Xfe_bulk[m]
            if x_metal >= METAL_SHARE_MAX
                # Pure metal has no silicate that reacts
                ctx.XW[m] = ctx.XW0[m]
                ctx.phinewm[m] = ctx.phim[m]
                return nothing
            end
            _react_single_marker!(
                m,
                i,
                j,
                share * weights,
                tknm,
                ctx.rock_pressure === nothing ? pfnm : ctx.rock_pressure[m];
                XWˢm₀=ctx.XW0,
                XWˢm=ctx.XW,
                phim=ctx.phim,
                phinewm=ctx.phinewm,
                DMPSUM=ctx.DMPSUM,
                DHPSUM=ctx.DHPSUM,
                DQPFSUM=ctx.DQPFSUM,
                CRXNSUM=ctx.CRXNSUM,
                react_cfg=ctx.react_cfg,
                Δt=ctx.dt_f,
                dt_prev=ctx.dt_prev_f,
                timestep=ctx.timestep_i,
                titer=ctx.titer_i,
                backload_step1=ctx.backload_step1,
                T_melt=ctx.T_melt,
                T_hyd_min=ctx.T_hyd_min,
                rho_ice_f=ctx.rho_ice_f,
                VH2O_ice=ctx.VH2O_ice,
                phi_min=ctx.phi_min,
                phi_max=ctx.phi_max,
                a_metal=metal_molar_volume(x_metal),
                rho_metal=ctx.rho_metal,
            )
        end
    end
    return nothing
end

"""
Process all binned markers belonging to 4-color tile `t` during thermochemical reaction scatter.

$(SIGNATURES)

# Arguments
- `t`: Tile index (`Int`).
- `ws_p2m`: 4-color tiled P2M workspace (`P2MTiledWorkspace`).
- `ctx`: NamedTuple of marker arrays, P-node accumulators, and reaction parameters.

# Returns
- `nothing`
"""
function _react_tiled_tile!(t::Int, ws_p2m, ctx)::Nothing
    lo = ws_p2m.tile_offsets[t]
    hi = ws_p2m.tile_offsets[t + 1] - 1
    @inbounds for pos in lo:hi
        _scatter_react_marker!(ws_p2m.tile_markers[pos], ctx)
    end
    return nothing
end

"""
Execute 4-color tiled thermochemical reaction scatter and unwrap threaded worker exceptions.

$(SIGNATURES)

# Arguments
- `ws_t`: Compatible 4-color tiled workspace (`P2MTiledWorkspace`).
- `ctx`: NamedTuple of marker arrays, P-node accumulators, and reaction parameters.

# Returns
- `nothing`

# Throws
- `Exception`: Rethrows the underlying worker exception (such as `DomainError`) unwrapped from `CompositeException`.
"""
function _run_tiled_reaction_scatter!(ws_t, ctx)::Nothing
    for color in 1:4
        tiles = ws_t.tiles_by_color[color]
        if Threads.nthreads() > 1
            try
                Threads.@threads for idx in eachindex(tiles)
                    _react_tiled_tile!(tiles[idx], ws_t, ctx)
                end
            catch err
                if err isa CompositeException && !isempty(err.exceptions)
                    ex = err.exceptions[1]
                    ex isa TaskFailedException && throw(ex.task.result)
                end
                rethrow()
            end
        else
            for idx in eachindex(tiles)
                _react_tiled_tile!(tiles[idx], ws_t, ctx)
            end
        end
    end
    return nothing
end

"""
Perform hydrothermomechanical iterations to time step thermal field at P nodes.

$(SIGNATURES)

# Arguments
- `DMP`: Mass-transfer term at P nodes [1/s].
- `DHP`: Enthalpy-transfer / latent-heating term at P nodes [W/m^3].
- `DMPSUM`: Weighted P-node `DMP` interpolation accumulator [1/s].
- `DHPSUM`: Weighted P-node `DHP` interpolation accumulator [W/m^3].
- `WTPSUM`: P-node interpolation weight accumulator [-].
- `pf`: Fluid pressure at P nodes [Pa].
- `tk2`: Current-iterate temperature at P nodes [K].
- `tm`: Marker material type vector (`Int`).
- `xm`: Marker x-coordinates [m].
- `ym`: Marker y-coordinates [m].
- `XWˢm₀`: Step-start marker wet silicate molar fraction vector [-].
- `XWˢm`: Current-iterate marker wet silicate molar fraction vector [-].
- `phim`: Step-start marker porosity vector [-].
- `phinewm`: Updated marker porosity vector [-].
- `pfm₀`: Relaxed marker fluid pressure vector [Pa].
- `marknum`: Number of active markers (`Int`).
- `Δt`: Current computational timestep [s].
- `timestep`: Current simulation step index (`Int`).
- `titer`: Current outer thermochemical iteration index (`Int`).

# Keyword Arguments
- `coords`: Staggered grid coordinates (`GridCoordinates`).
- `DQPF`: Optional P-node fluid source array [1/s], or `nothing`.
- `DQPFSUM`: Optional weighted P-node fluid source accumulator [1/s], or `nothing`.
- `C_rxn`: Optional P-node reaction heat-capacity array [J/(m^3 K)], or `nothing`.
- `CRXNSUM`: Optional weighted P-node reaction heat-capacity accumulator [J/(m^3 K)], or `nothing`.
- `cfg`: Optional `ReactionConfig` or `SimulationConfig` (defaults to `ReactionConfig()` with `:univariant`).
- `rock_pressure`: hydrostatic pressure at each marker [Pa] for `:mineral_data`.
- `backload_step1`: Whether step 1 overwrites `XWˢm₀` and `phim` in place (`Bool`).
- `dt_prev`: Timestep of the previous outer iteration [s] (default: `Δt`).
- `tmfluidphase`: Pore water-ice melting onset temperature [K].
- `rho_ice`: Frozen pore-ice density below `tmfluidphase` [kg/m^3].
- `ice_latent_heat`: Align forward hydration threshold to `tmfluidphase + dT_ice` (`Bool`, standalone default `false`; simulation steps pass `cfg.thermodynamics.ice_latent_heat`).
- `dT_ice`: Pore-ice melting interval width [K].
- `phimin`, `phimax`: Porosity limits of the pore flow [-] (simulation steps pass those of `cfg.poroelasticity`).
- `n_rock_m`: Optional amount of rock of the markers [mol, or mol/m]; the sources of a marker then count with its volume.
- `v_metal_m`: Optional volume of metal of the markers [m^3, or m^2], needed with `n_rock_m` and metal.
- `Xfe_bulk`: Optional metal share of the dry solid of the markers [-]; the metal does not react.
- `rho_metal`: Density of the solid metal [kg/m^3].
- `w3d_m`: Optional ring lengths of the markers [m] with spherical flow, or `nothing` for a depth of 1 m.
- `p2m_workspace`: Optional `P2MTiledWorkspace` for 4-color tiled scatter, or `nothing`.

# Returns
- `nothing`

# Throws
- `ArgumentError` if the mineral law lacks a rock pressure vector.
- `DimensionMismatch` if its length differs from the marker count.
- `DomainError`: If `Δt`, `dt_prev`, `tmfluidphase`, `rho_ice`, `dT_ice`, the porosity limits, or marker state violate bounds.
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
    C_rxn=nothing,
    CRXNSUM=nothing,
    cfg=nothing,
    rock_pressure=nothing,
    backload_step1::Bool=true,
    dt_prev::Real=Δt,
    tmfluidphase::Real=Erebus.tmfluidphase,
    rho_ice::Real=ρH₂Oᶠ,
    ice_latent_heat::Bool=false,
    dT_ice::Real=2.0,
    phimin::Real=Erebus.phimin,
    phimax::Real=Erebus.phimax,
    n_rock_m=nothing,
    v_metal_m=nothing,
    Xfe_bulk=nothing,
    rho_metal::Real=5700.0,
    w3d_m=nothing,
    p2m_workspace=nothing,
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
    (isfinite(dT_ice) && dT_ice > 0.0) ||
        throw(DomainError(dT_ice, "dT_ice must be positive and finite"))
    0.0 <= phimin < phimax < 1.0 || throw(
        DomainError((phimin, phimax), "The porosity limits need 0 <= phimin < phimax < 1"),
    )

    if !react_cfg.active
        DMP .= zero(0.0)
        DHP .= zero(0.0)
        DQPF !== nothing && (DQPF .= zero(0.0))
        C_rxn !== nothing && (C_rxn .= zero(0.0))
        return nothing
    end

    if react_cfg.equilibrium_mode === :mineral_data
        rock_pressure isa AbstractVector ||
            throw(ArgumentError("mineral_data needs rock_pressure at each marker"))
        axes(rock_pressure, 1) == Base.OneTo(marknum) ||
            throw(DimensionMismatch("rock_pressure must have one entry per marker"))
    end

    reset_thermochemical_properties!(DMPSUM, DHPSUM, WTPSUM, DQPFSUM)
    CRXNSUM !== nothing && fill!(CRXNSUM, zero(0.0))
    @unpack_coords coords xp yp dx dy jmin_p jmax_p imin_p imax_p

    T_melt = Float64(tmfluidphase)
    rho_ice_f = Float64(rho_ice)
    ctx = (;
        xm,
        ym,
        tm,
        pf,
        tk2,
        XW0=XWˢm₀,
        XW=XWˢm,
        phim,
        phinewm,
        pfm0=pfm₀,
        rock_pressure=if react_cfg.equilibrium_mode === :mineral_data
            rock_pressure
        else
            nothing
        end,
        WTPSUM,
        DMPSUM,
        DHPSUM,
        DQPFSUM,
        CRXNSUM,
        xp_val,
        yp_val,
        dx_val,
        dy_val,
        jmin_p_val,
        jmax_p_val,
        imin_p_val,
        imax_p_val,
        pfcoeff_val=react_cfg.pfcoeff,
        p_cav=react_cfg.p_cavitation,
        has_grid_pf=any(!iszero, pf),
        dt_f=Float64(Δt),
        dt_prev_f=Float64(dt_prev),
        timestep_i=Int(timestep),
        titer_i=Int(titer),
        titer=Int(titer),
        backload_step1,
        react_cfg,
        T_melt,
        T_hyd_min=hydration_temperature_threshold(T_melt, dT_ice, ice_latent_heat),
        rho_ice_f,
        VH2O_ice=MH₂O / rho_ice_f,
        phi_min=Float64(phimin),
        phi_max=Float64(phimax),
        n_rock_m,
        v_metal_m,
        Xfe_bulk,
        rho_metal=Float64(rho_metal),
        w3d_m,
        area=marker_area(coords),
    )

    if p2m_workspace !== nothing && marknum > 0
        ws_t = ensure_workspace_compatible(
            p2m_workspace, coords, Int(marknum), p2m_workspace.tile_size
        )
        bin_markers_into_tiles!(ws_t, xm, ym, coords, Int(marknum))
        _run_tiled_reaction_scatter!(ws_t, ctx)
    else
        for m in 1:1:marknum
            _scatter_react_marker!(m, ctx)
        end
    end

    compute_thermodynamic_xfer!(
        DMPSUM, DHPSUM, WTPSUM, DMP, DHP, DQPFSUM, DQPF; CRXNSUM=CRXNSUM, C_rxn=C_rxn
    )
    @info "min/max mass transfer term" extrema(DMP)
    @info "min/max enthalpy transfer term" extrema(DHP)
    if DQPF !== nothing
        @info "min/max fluid source term" extrema(DQPF)
    end
    return nothing
end # function perform_thermochemical_reaction!
