"""
    IceHydrationValidation

Standalone 1-D spherical finite-volume solver and 2-D validation harness for
pore-ice fusion at 273 K, liquid-water-dependent exothermic silicate hydration, and
univariant serpentine dehydration near 773 K in porous chondritic planetesimals
(Wakita & Sekiya 2011; Kimura et al. 2026).
"""
module IceHydrationValidation

using Erebus
using StaticArrays
using Logging
using Printf
using SHA
using TOML

"""
    _mean(x) -> Float64

Arithmetic mean of a non-empty real collection without requiring the `Statistics` stdlib.

# Parameters
- `x`: Non-empty iterable of real numbers [arbitrary units].

# Returns
- `Float64`: Arithmetic mean in the same units as `x`.

# Raises
- `DomainError`: If `x` is empty.
"""
function _mean(x)::Float64
    isempty(x) && throw(DomainError(length(x), "Collection x must be non-empty"))
    return Float64(sum(x)) / length(x)
end

"""
    _median(x) -> Float64

Median of a non-empty real collection without requiring the `Statistics` stdlib.

# Parameters
- `x`: Non-empty iterable of real numbers [arbitrary units].

# Returns
- `Float64`: Median value in the same units as `x`.

# Raises
- `DomainError`: If `x` is empty.
"""
function _median(x)::Float64
    isempty(x) && throw(DomainError(length(x), "Collection x must be non-empty"))
    s = sort(collect(Float64, x))
    n = length(s)
    return isodd(n) ? s[(n + 1) ÷ 2] : 0.5 * (s[n ÷ 2] + s[n ÷ 2 + 1])
end

if isdefined(parentmodule(@__MODULE__), :MeltingShellValidation)
    const MSV = getfield(parentmodule(@__MODULE__), :MeltingShellValidation)
else
    include(joinpath(@__DIR__, "validation_melting_shell.jl"))
    const MSV = MeltingShellValidation
end
const PSV = MSV.PSV
const validate_record_dict = PSV.validate_record_dict

const RECORD_ID = "ice_hydration"
const SUITE_RECORD_ID = "ice_hydration_suite"
const CASE_ID = "hydrous_r50_t1.15_phi0.35"
const ARRHENIUS_CASE_ID = "arrhenius_r50_t1.35_phi0.20"

const YEARLENGTH_S = 31_557_600.0
const T_HALF_AL_S = 717_000.0 * 31_540_000.0
const TAU_AL_S = T_HALF_AL_S / log(2.0)
const F_AL_REF = 1.9e23
const E_AL_REF = 5.0470e-13
const RATIO_AL_CASE = 5.0e-5
const X_FE_CI_REF = 0.182
const RHO_METAL_REF = 5450.0

const G_GRAV_REF = 6.67430e-11
const R_GAS_REF = 8.31446261815324
const M_D_REF = 0.120
const M_H2O_REF = 2.0 * 0.001008 + 0.015999
const RHO_D_REF = 3300.0
const RHO_W_REF = 2600.0
const RHO_FLUID_REF = 1000.0
const V_D_REF = M_D_REF / RHO_D_REF
const V_W_REF = (M_D_REF + M_H2O_REF) / RHO_W_REF
const V_H2O_REF = M_H2O_REF / RHO_FLUID_REF
const DV_WD_REF = V_D_REF + V_H2O_REF - V_W_REF
const PHI_MIN_REF = 1.0e-4
const EPS_COMP_REF = 1.0e-4
const LOG_COMP_REF = log(0.01)

const SXO_B_REF = 2.0e-11
const TSCL_B_REF = 10.0
const TO_B_REF = 293.0

const T_MELT_ICE_CASE = 273.0
const DT_ICE_CASE = 6.0
const L_ICE_CASE = 333.55e3
const T_DEHYD_EQ_0 = 773.0
const DELTA_H_CASE = 57_552.0
const DELTA_S_CASE = DELTA_H_CASE / T_DEHYD_EQ_0
const DT_DEHYD_CASE = 10.0
const DTR_HYD_YR_CASE = 200.0
const DTR_DEH_YR_CASE = 200.0
const ALPHA_REL_REF = 0.5
const TKERRMAX_REF = 1.0e-3

const K_ROCK_CASE = 3.0
const K_FLUID_CASE = 2.0
const RHOCP_ROCK_CASE = 3.3e6
const RHOCP_FLUID_CASE = 4.2e6
const RHOCP_AIR_CASE = 3.0e10
const T_SPACE_CASE = 170.0
const P_SURF_REF = 1000.0
const ETA_SOLID_CASE = 1.0e20
const COHES_CASE = 1.0e15
const KPHI_CASE = 1.0e-18

const R_PLANET_CASE = 50_000.0
const L_BOX_CASE = 120_000.0
const PHI_INIT_CASE = 0.35
const T_FORM_YR_CASE = 1.15e6
const PHI_INIT_ARR = 0.20
const T_FORM_YR_ARR = 1.35e6
const DT_YR_CASE = 6_000.0
const N_STEPS_CASE = 210
const NX_REFERENCE = 65
const NX_SUITE = 129
const NR_REFERENCE = 800
const MAX_PICARD_ITERS_1D = 200
const SEED_CASE = 42

const ICE_PLATEAU_PAD_LO = 0.2
const ICE_PLATEAU_PAD_HI = 0.3
const DEHYD_PLATEAU_T_LO = 765.0
const DEHYD_PLATEAU_T_HI = 782.0
const DRY_CORE_T_MIN = 760.0
const HYD_XW_THRESHOLD = 0.25

const RADIUS_ATOL_CELLS = 1.25
const CENTRE_TFINAL_ATOL_NX65 = 6.0
const CENTRE_TFINAL_ATOL_NX129 = 4.0
# A hydration jump that comes 1 step too early gives 0.036 (water-rich) or 0.023 (water-limited)
const TC_REL_L2_LIMIT = 0.01
const TC_REL_L2_LIMIT_NX129 = 0.001
# 1 time step
const ICE_PLATEAU_ATOL_YR = 6_000.0
const DEHYD_PLATEAU_ATOL_YR_NX65 = 60_000.0
const DEHYD_PLATEAU_ATOL_YR_NX129 = 48_000.0
const WATER_DRIFT_LIMIT = 2.5e-4
const ENERGY_RESIDUAL_LIMIT = 1.0e-3
const ENTHALPY_RESIDUAL_LIMIT = 2.0e-3

"""
    _ice_plateau_bounds(T_melt, dT_ice) -> Tuple{Float64,Float64}

Return the shared `[T_lo, T_hi]` temperature window used by 1-D and 2-D runs to count steps on
the pore-ice fusion plateau.

# Parameters
- `T_melt::Real`: Pore-ice melting onset temperature [K].
- `dT_ice::Real`: Melting enthalpy smoothing interval [K].

# Returns
- `Tuple{Float64,Float64}`: Lower and upper plateau bounds `(T_lo, T_hi)` [K].
"""
@inline _ice_plateau_bounds(T_melt::Real, dT_ice::Real) = (
    Float64(T_melt) - ICE_PLATEAU_PAD_LO,
    Float64(T_melt) + Float64(dT_ice) + ICE_PLATEAU_PAD_HI,
)

const REFERENCE_IH_CONSTANTS = (
    :YEARLENGTH_S,
    :T_HALF_AL_S,
    :F_AL_REF,
    :E_AL_REF,
    :RATIO_AL_CASE,
    :X_FE_CI_REF,
    :RHO_METAL_REF,
    :G_GRAV_REF,
    :R_GAS_REF,
    :M_D_REF,
    :M_H2O_REF,
    :RHO_D_REF,
    :RHO_W_REF,
    :RHO_FLUID_REF,
    :PHI_MIN_REF,
    :EPS_COMP_REF,
    :SXO_B_REF,
    :TSCL_B_REF,
    :TO_B_REF,
    :T_MELT_ICE_CASE,
    :DT_ICE_CASE,
    :L_ICE_CASE,
    :DELTA_H_CASE,
    :DELTA_S_CASE,
    :DT_DEHYD_CASE,
    :DTR_HYD_YR_CASE,
    :DTR_DEH_YR_CASE,
    :ALPHA_REL_REF,
    :TKERRMAX_REF,
    :K_ROCK_CASE,
    :K_FLUID_CASE,
    :RHOCP_ROCK_CASE,
    :RHOCP_FLUID_CASE,
    :RHOCP_AIR_CASE,
    :T_SPACE_CASE,
    :P_SURF_REF,
)

# -----------------------------------------------------------------------------
# Standalone 1-D Constitutive Laws (Coded from Raw Constants)
# -----------------------------------------------------------------------------

"""
    ktotal_bruggeman_1d(ks, kf, phi) -> Float64

Symmetric 3-D Bruggeman effective-medium thermal conductivity.

# Parameters
- `ks::Real`: Solid grain thermal conductivity [W/(m K)].
- `kf::Real`: Pore-fluid thermal conductivity [W/(m K)].
- `phi::Real`: Pore volume fraction [-].

# Returns
- `Float64`: Effective bulk thermal conductivity [W/(m K)].

# Raises
- `DomainError`: If `ks <= 0`, `kf <= 0`, or `phi` lies outside `[0, 1]`.
"""
function ktotal_bruggeman_1d(ks::Real, kf::Real, phi::Real)::Float64
    ks_f, kf_f, p_f = Float64(ks), Float64(kf), Float64(phi)
    (isfinite(ks_f) && ks_f > 0.0) ||
        throw(DomainError(ks, "Solid conductivity ks must be positive and finite"))
    (isfinite(kf_f) && kf_f > 0.0) ||
        throw(DomainError(kf, "Fluid conductivity kf must be positive and finite"))
    (isfinite(p_f) && 0.0 <= p_f <= 1.0) ||
        throw(DomainError(phi, "Porosity phi must be finite and in [0, 1]"))
    term = ks_f * (3.0 * p_f - 2.0) + kf_f * (1.0 - 3.0 * p_f)
    return sqrt(0.5 * ks_f * kf_f + 0.0625 * term * term) - 0.25 * term
end

"""
    anhydrous_silicate_vol_fraction_1d(xw) -> Float64

Ratio `V_D / ((1 - xw) * V_D + xw * V_W)` of bound-water-free silicate volume to hydrous grain
volume.

# Parameters
- `xw::Real`: Wet silicate molar fraction [-].

# Returns
- `Float64`: Anhydrous silicate volume fraction [-].

# Raises
- `DomainError`: If `xw` is non-finite or outside `[0, 1]`.
"""
function anhydrous_silicate_vol_fraction_1d(xw::Real)::Float64
    x = Float64(xw)
    (isfinite(x) && 0.0 <= x <= 1.0) ||
        throw(DomainError(xw, "Wet molar fraction xw must be finite and in [0, 1]"))
    return V_D_REF / ((1.0 - x) * V_D_REF + x * V_W_REF)
end

"""
    radiogenic_heating_1d(t_s, dt_s, phi, xw; ratio_al=RATIO_AL_CASE, scale_xw=true) -> Float64

Step-averaged volumetric `26Al` decay heating rate.

# Parameters
- `t_s::Real`: Time since CAI formation at step start [s].
- `dt_s::Real`: Step duration [s].
- `phi::Real`: Pore volume fraction [-].
- `xw::Real`: Wet silicate molar fraction [-].
- `ratio_al::Float64`: Initial `26Al/27Al` isotopic ratio [-].
- `scale_xw::Bool`: Whether to apply `anhydrous_silicate_vol_fraction_1d(xw)`.

# Returns
- `Float64`: Step-averaged volumetric radiogenic power [W/m^3].

# Raises
- `DomainError`: If `t_s < 0`, `dt_s < 0`, `phi` outside `[0, 1]`, or `xw` outside `[0, 1]`.
"""
function radiogenic_heating_1d(
    t_s::Real,
    dt_s::Real,
    phi::Real,
    xw::Real;
    ratio_al::Float64=RATIO_AL_CASE,
    scale_xw::Bool=true,
)::Float64
    ts, dts, p, x = Float64(t_s), Float64(dt_s), Float64(phi), Float64(xw)
    (isfinite(ts) && ts >= 0.0) ||
        throw(DomainError(t_s, "Decay time t_s must be finite and >= 0"))
    (isfinite(dts) && dts >= 0.0) ||
        throw(DomainError(dt_s, "Step duration dt_s must be finite and >= 0"))
    (isfinite(p) && 0.0 <= p <= 1.0) ||
        throw(DomainError(phi, "Porosity phi must be finite and in [0, 1]"))
    f_d = if scale_xw
        anhydrous_silicate_vol_fraction_1d(x)
    else
        (0.0 <= x <= 1.0 ? 1.0 : throw(DomainError(xw, "xw must be in [0, 1]")))
    end
    phi_fe =
        (X_FE_CI_REF / RHO_METAL_REF) /
        (X_FE_CI_REF / RHO_METAL_REF + (1.0 - X_FE_CI_REF) / RHO_D_REF)
    q0 = F_AL_REF * ratio_al * E_AL_REF / TAU_AL_S
    u = dts / TAU_AL_S
    favg = u < 1.0e-8 ? (1.0 - 0.5 * u + u^2 / 6.0 - u^3 / 24.0) : (-expm1(-u) / u)
    q_sil = (q0 * exp(-ts / TAU_AL_S) * favg) / (1.0 - X_FE_CI_REF)
    return (1.0 - p) * f_d * (1.0 - phi_fe) * RHO_D_REF * q_sil
end

"""
    dehydration_equilibrium_T_1d(pf; delta_H=DELTA_H_CASE, delta_S=DELTA_S_CASE) -> Float64

Clausius-Clapeyron serpentine dehydration equilibrium temperature `(delta_H + pf * DV_WD_REF) / delta_S`.

# Parameters
- `pf::Real`: Pore fluid pressure [Pa].
- `delta_H::Float64`: Standard dehydration enthalpy [J/mol].
- `delta_S::Float64`: Standard dehydration entropy [J/(mol K)].

# Returns
- `Float64`: Equilibrium dehydration temperature [K].

# Raises
- `DomainError`: If `pf` is non-finite or `delta_S <= 0`.
"""
function dehydration_equilibrium_T_1d(
    pf::Real; delta_H::Float64=DELTA_H_CASE, delta_S::Float64=DELTA_S_CASE
)::Float64
    p = Float64(pf)
    isfinite(p) || throw(DomainError(pf, "Fluid pressure pf must be finite"))
    (isfinite(delta_S) && delta_S > 0.0) ||
        throw(DomainError(delta_S, "Entropy delta_S must be positive and finite"))
    return (delta_H + p * DV_WD_REF) / delta_S
end

"""
    reaction_timescale_1d(T, phi, mode; is_hydration=true, dtr_hyd_s=DTR_HYD_YR_CASE*YEARLENGTH_S, dtr_deh_s=DTR_DEH_YR_CASE*YEARLENGTH_S) -> Float64

Characteristic hydration or dehydration reaction time for kinetic `mode` (`2` or `9`).

# Parameters
- `T::Real`: Temperature [K].
- `phi::Real`: Pore volume fraction [-].
- `mode::Int`: Reaction kinetic mode (`2` for Bland & Travis 2017, `9` for constant timescale).
- `is_hydration::Bool`: Direction flag (`true` for hydration, `false` for dehydration).
- `dtr_hyd_s::Float64`: Constant hydration timescale for `mode == 9` [s].
- `dtr_deh_s::Float64`: Constant dehydration timescale for `mode == 9` [s].

# Returns
- `Float64`: Characteristic reaction time [s].

# Raises
- `DomainError`: If `T <= 0` or `phi` lies outside `(0, 1]` for `mode == 2`.
- `ArgumentError`: If `mode` is unsupported.
"""
function reaction_timescale_1d(
    T::Real,
    phi::Real,
    mode::Int;
    is_hydration::Bool=true,
    dtr_hyd_s::Float64=DTR_HYD_YR_CASE * YEARLENGTH_S,
    dtr_deh_s::Float64=DTR_DEH_YR_CASE * YEARLENGTH_S,
)::Float64
    t_f, p_f = Float64(T), Float64(phi)
    if mode == 2
        (isfinite(t_f) && t_f > 0.0) ||
            throw(DomainError(T, "Temperature T must be positive and finite"))
        (isfinite(p_f) && 0.0 < p_f <= 1.0) ||
            throw(DomainError(phi, "Porosity phi must be in (0, 1]"))
        return -LOG_COMP_REF / (SXO_B_REF * p_f) * 2.0^((TO_B_REF - t_f) / TSCL_B_REF)
    elseif mode == 9
        return is_hydration ? dtr_hyd_s : dtr_deh_s
    end
    return throw(ArgumentError("Unsupported reaction kinetic mode: $mode"))
end

"""
    max_wet_fraction_1d(xw0_cl, xh2ot, xdt, phi0) -> Float64

Maximum wet silicate molar fraction reachable from available pore water at residual floor `PHI_MIN_REF`.

# Parameters
- `xw0_cl::Float64`: Clamped step-start wet silicate molar fraction [-].
- `xh2ot::Float64`: Total system `H2O` molar fraction [-].
- `xdt::Float64`: Total system dry-silicate molar fraction [-].
- `phi0::Float64`: Step-start pore volume fraction [-].

# Returns
- `Float64`: Upper bound on wet silicate molar fraction [-].
"""
function max_wet_fraction_1d(
    xw0_cl::Float64, xh2ot::Float64, xdt::Float64, phi0::Float64
)::Float64
    phi0 <= PHI_MIN_REF && return xw0_cl
    xi_min = PHI_MIN_REF / (1.0 - PHI_MIN_REF)
    num = (xh2ot / xdt) * V_H2O_REF - xi_min * V_D_REF
    den = V_H2O_REF + xi_min * (V_W_REF - V_D_REF)
    return clamp(num / den, xw0_cl, 1.0 - EPS_COMP_REF)
end

"""
    reaction_step_cell_1d(T, Pf, xw0, xw_prev_iter, phi0, dt_s, titer; kwargs...) -> NamedTuple

Evaluate one Picard iterate `titer` of reversible silicate hydration/dehydration in a 1-D shell.

# Parameters
- `T::Float64`: Shell iterate temperature [K].
- `Pf::Float64`: Shell pore fluid pressure [Pa].
- `xw0::Float64`: Step-start wet silicate molar fraction [-].
- `xw_prev_iter::Float64`: Previous Picard iterate wet silicate molar fraction [-].
- `phi0::Float64`: Step-start pore volume fraction [-].
- `dt_s::Float64`: Step duration [s].
- `titer::Int`: Outer Picard iteration index (1-based).

# Returns
- `NamedTuple`: `(; xw1, phi1, dhp, c_rxn, rv)` with `dhp` in [W/m^3] and `c_rxn` in [J/(m^3 K)].

# Raises
- `ArgumentError`: If `eq_mode` or kinetic `hyd_mode`/`deh_mode` is unsupported.
- `DomainError`: If `T` or `phi0` violates `reaction_timescale_1d` domain bounds.
"""
function reaction_step_cell_1d(
    T::Float64,
    Pf::Float64,
    xw0::Float64,
    xw_prev_iter::Float64,
    phi0::Float64,
    dt_s::Float64,
    titer::Int;
    hyd_mode::Int=9,
    deh_mode::Int=9,
    dtr_hyd_s::Float64=DTR_HYD_YR_CASE * YEARLENGTH_S,
    dtr_deh_s::Float64=DTR_DEH_YR_CASE * YEARLENGTH_S,
    eq_mode::Symbol=:univariant,
    dT_dehyd::Float64=DT_DEHYD_CASE,
    T_hyd_min::Float64=T_MELT_ICE_CASE + DT_ICE_CASE,
    hydration_on::Bool=true,
    dehydration_on::Bool=true,
    delta_H::Float64=DELTA_H_CASE,
    delta_S::Float64=DELTA_S_CASE,
    alpha_rel::Float64=ALPHA_REL_REF,
)
    (eq_mode === :univariant || eq_mode === :solid_solution) ||
        throw(ArgumentError("Unsupported eq_mode: $eq_mode"))
    xwc = clamp(xw0, EPS_COMP_REF, 1.0 - EPS_COMP_REF)
    xdc = 1.0 - xwc
    vs0 = V_D_REF * (1.0 - xw0) + V_W_REF * xw0
    rhos0 = (M_D_REF + M_H2O_REF * xw0) / vs0
    rho0 = rhos0 * (1.0 - phi0) + RHO_FLUID_REF * phi0
    xf0 = phi0 * vs0 / ((1.0 - phi0) * V_H2O_REF + phi0 * vs0)
    xs0 = 1.0 - xf0
    xh2ot = (xw0 * xs0 + xf0) / (1.0 + xw0 * xs0)
    xdt = 1.0 - xh2ot

    Teq = dehydration_equilibrium_T_1d(Pf; delta_H, delta_S)
    dG0 = if eq_mode === :univariant
        R_GAS_REF * T * (4.0 * (Teq - T) / dT_dehyd)
    else
        delta_H - T * delta_S + Pf * DV_WD_REF
    end
    dG_eq = dG0 + R_GAS_REF * T * log(xdc / xwc)
    is_hyd = dG_eq > 0.0
    if (is_hyd && (!hydration_on || T <= T_hyd_min)) || (!is_hyd && !dehydration_on)
        return (; xw1=xw0, phi1=phi0, dhp=0.0, c_rxn=0.0, rv=1.0)
    end

    mode_use = is_hyd ? hyd_mode : deh_mode
    dtr = reaction_timescale_1d(
        T, max(phi0, PHI_MIN_REF), mode_use; is_hydration=is_hyd, dtr_hyd_s, dtr_deh_s
    )
    s_kin = clamp(dt_s / dtr, 0.0, 1.0)
    ln_K_eq = -dG0 / (R_GAS_REF * T)
    ln_K_star = s_kin * ln_K_eq + (1.0 - s_kin) * log(xdc / xwc)
    K_star = exp(clamp(ln_K_star, -500.0, 500.0))
    xw_raw = inv(K_star + 1.0)
    xw_max = max_wet_fraction_1d(xwc, xh2ot, xdt, phi0)
    xw_tgt = if is_hyd
        clamp(xw_raw, EPS_COMP_REF, xw_max)
    else
        clamp(xw_raw, EPS_COMP_REF, 1.0 - EPS_COMP_REF)
    end
    if is_hyd && xw0 >= xw_max && xw_tgt >= xw0
        return (; xw1=xw0, phi1=phi0, dhp=0.0, c_rxn=0.0, rv=1.0)
    end

    xw_p = clamp(xw_prev_iter, EPS_COMP_REF, is_hyd ? xw_max : (1.0 - EPS_COMP_REF))
    xw_star = titer > 1 ? (alpha_rel * xw_tgt + (1.0 - alpha_rel) * xw_p) : xw_tgt
    xw1 = clamp(xw_star, EPS_COMP_REF, is_hyd ? xw_max : (1.0 - EPS_COMP_REF))
    xd1 = 1.0 - xw1
    xs1 = clamp(xdt / (1.0 - xdt * xw1), 0.0, 1.0)
    xf1 = 1.0 - xs1
    (0.0 < xf1 < 1.0) || return (; xw1=xw0, phi1=phi0, dhp=0.0, c_rxn=0.0, rv=1.0)

    unchanged = isapprox(xw1, xwc; atol=1.0e-15, rtol=0.0)
    if unchanged && (xw0 <= EPS_COMP_REF || xw0 >= 1.0 - EPS_COMP_REF)
        return (; xw1=xw0, phi1=phi0, dhp=0.0, c_rxn=0.0, rv=1.0)
    end

    vs1 = V_D_REF * xd1 + V_W_REF * xw1
    phi_raw = xf1 * V_H2O_REF / (xf1 * V_H2O_REF + xs1 * vs1)
    phi1 = clamp(phi_raw, PHI_MIN_REF, 1.0 - PHI_MIN_REF)
    rhos1 = (M_D_REF + M_H2O_REF * xw1) / vs1
    rho1 = rhos1 * (1.0 - phi1) + RHO_FLUID_REF * phi1
    rv = rho1 / rho0
    gamma_m = (rhos0 * (1.0 - phi0) * rv - rhos1 * (1.0 - phi1)) / dt_s
    dhp = unchanged ? 0.0 : (-gamma_m * (delta_H / M_H2O_REF))

    n_D1 = (1.0 - phi1) / vs1
    dlnK_dT = if eq_mode === :univariant
        4.0 / dT_dehyd
    else
        (delta_H + Pf * DV_WD_REF) / (R_GAS_REF * T^2)
    end
    alpha_eff = titer > 1 ? alpha_rel : 1.0
    xw_hi = xw_raw > xwc ? xw_max : (1.0 - EPS_COMP_REF)
    dxw_tan = if (EPS_COMP_REF < xw_raw < xw_hi)
        (alpha_eff * s_kin * xw_raw * (1.0 - xw_raw) * dlnK_dT)
    else
        0.0
    end
    dxw_eff = if xw1 < xwc - 1.0e-15
        w_deh = eq_mode === :univariant ? dT_dehyd : max(dT_dehyd, 50.0)
        max(dxw_tan, (xwc - xw1) / (abs(T - Teq) + w_deh))
    else
        dxw_tan
    end
    c_rxn = max(0.0, n_D1 * abs(delta_H) * dxw_eff)
    return (; xw1, phi1, dhp, c_rxn, rv)
end

# -----------------------------------------------------------------------------
# Standalone 1-D Spherical Finite-Volume Hydrous Planetesimal Solver
# -----------------------------------------------------------------------------

"""
    solve_hydrous_sphere(; kwargs...) -> NamedTuple

Integrate the coupled 1-D spherical finite-volume equations for pore-ice fusion, exothermic
hydration, univariant or ideal-solution serpentine dehydration, Bruggeman conduction, and
Lagrangian shell volume change `V_i -> V_i / RV_i`.

# Parameters
- `R_p::Float64`: Initial planetesimal radius [m].
- `phi_init::Float64`: Initial pore volume fraction [-].
- `t_form_yr::Float64`: Formation time after CAIs [yr].
- `dt_yr::Float64`: Fixed time step [yr].
- `n_steps::Int`: Number of time steps [-].
- `Nr::Int`: Number of concentric spherical shells [-].
- `T_init::Float64`: Initial uniform temperature [K].
- `T_surf::Float64`: Fixed outer boundary temperature [K].
- `T_melt_ice::Float64`: Pore-ice melting onset temperature [K].
- `dT_ice::Float64`: Melting enthalpy smoothing interval [K].
- `L_ice::Float64`: Specific latent heat of pore-ice fusion [J/kg].

# Returns
- `NamedTuple`: Radial profiles (`r`, `rf`, `V`, `T`, `T_max`, `xw`, `phi`, `Pf`), histories,
  front radii (`r_dry`, `r_hyd`), plateau durations, and `enthalpy_residual`.

# Raises
- `DomainError`: If `R_p <= 0`, `Nr < 4`, `dt_yr <= 0`, `n_steps < 1`, `phi_init` outside
  `[0, 1)`, `dT_ice <= 0`, `dT_dehyd <= 0`, `L_ice < 0`, `T_init <= 0`, or `T_surf <= 0`.
- `ArgumentError`: If `eq_mode` or `hyd_mode`/`deh_mode` is unsupported.
- `ErrorException`: If the outer Picard loop does not converge within `MAX_PICARD_ITERS_1D`.
"""
function solve_hydrous_sphere(;
    R_p::Float64=R_PLANET_CASE,
    phi_init::Float64=PHI_INIT_CASE,
    t_form_yr::Float64=T_FORM_YR_CASE,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_CASE,
    Nr::Int=NR_REFERENCE,
    T_init::Float64=T_SPACE_CASE,
    T_surf::Float64=T_SPACE_CASE,
    T_melt_ice::Float64=T_MELT_ICE_CASE,
    dT_ice::Float64=DT_ICE_CASE,
    L_ice::Float64=L_ICE_CASE,
    ice_latent_heat::Bool=true,
    hyd_mode::Int=9,
    deh_mode::Int=9,
    dtr_hyd_yr::Float64=DTR_HYD_YR_CASE,
    dtr_deh_yr::Float64=DTR_DEH_YR_CASE,
    eq_mode::Symbol=:univariant,
    dT_dehyd::Float64=DT_DEHYD_CASE,
    hydration_active::Bool=true,
    dehydration_active::Bool=true,
    delta_H::Float64=DELTA_H_CASE,
    delta_S::Float64=DELTA_S_CASE,
    scale_xw::Bool=true,
    lagrangian_shells::Bool=true,
)
    (isfinite(R_p) && R_p > 0.0) ||
        throw(DomainError(R_p, "Planet radius R_p must be positive and finite"))
    Nr >= 4 || throw(DomainError(Nr, "Shell count Nr must be >= 4"))
    (isfinite(dt_yr) && dt_yr > 0.0) ||
        throw(DomainError(dt_yr, "Step dt_yr must be positive and finite"))
    n_steps >= 1 || throw(DomainError(n_steps, "n_steps must be >= 1"))
    (isfinite(phi_init) && 0.0 <= phi_init < 1.0) ||
        throw(DomainError(phi_init, "Initial porosity phi_init must be in [0, 1)"))
    (isfinite(dT_ice) && dT_ice > 0.0) ||
        throw(DomainError(dT_ice, "Melting interval dT_ice must be positive and finite"))
    (isfinite(dT_dehyd) && dT_dehyd > 0.0) || throw(
        DomainError(dT_dehyd, "Dehydration band dT_dehyd must be positive and finite")
    )
    (isfinite(L_ice) && L_ice >= 0.0) ||
        throw(DomainError(L_ice, "Latent heat L_ice must be non-negative and finite"))
    (isfinite(T_init) && T_init > 0.0 && isfinite(T_surf) && T_surf > 0.0) ||
        throw(DomainError(T_init, "Initial and surface temperatures must be positive"))
    (eq_mode === :univariant || eq_mode === :solid_solution) ||
        throw(ArgumentError("Unsupported equilibrium mode: $eq_mode"))
    (hyd_mode in (2, 9) && deh_mode in (2, 9)) ||
        throw(ArgumentError("Unsupported kinetic mode ($hyd_mode, $deh_mode)"))

    dr0 = R_p / Nr
    rf = [i * dr0 for i in 0:Nr]
    V = [(4.0 / 3.0) * pi * (rf[i + 1]^3 - rf[i]^3) for i in 1:Nr]
    r = [0.5 * (rf[i] + rf[i + 1]) for i in 1:Nr]
    Af = [4.0 * pi * rf[i]^2 for i in 1:(Nr + 1)]

    T = fill(T_init, Nr)
    T_max = copy(T)
    xw = zeros(Float64, Nr)
    phi = fill(phi_init, Nr)
    Pf = fill(P_SURF_REF, Nr)

    t_hist_yr = Vector{Float64}(undef, n_steps)
    T_c_hist = Vector{Float64}(undef, n_steps)
    r_dry_hist = Vector{Float64}(undef, n_steps)
    r_hyd_hist = Vector{Float64}(undef, n_steps)

    dl = zeros(Float64, Nr - 1)
    dd = zeros(Float64, Nr)
    du = zeros(Float64, Nr - 1)
    rhs = zeros(Float64, Nr)
    T_next = zeros(Float64, Nr)
    ice_reg = zeros(Int8, Nr)
    xw_new = zeros(Float64, Nr)
    phi_new = fill(phi_init, Nr)
    rv_v = ones(Float64, Nr)
    dhp_v = zeros(Float64, Nr)
    crxn_v = zeros(Float64, Nr)

    dt_s = dt_yr * YEARLENGTH_S
    t_s = t_form_yr * YEARLENGTH_S
    T_hyd_min = T_melt_ice + (ice_latent_heat ? dT_ice : 0.0)
    dtr_hyd_s = dtr_hyd_yr * YEARLENGTH_S
    dtr_deh_s = dtr_deh_yr * YEARLENGTH_S

    cum_stored = 0.0
    cum_source = 0.0
    cum_scale = 0.0

    for step in 1:n_steps
        rho_bulk = [
            ((M_D_REF + M_H2O_REF * xw[i]) / (V_D_REF * (1.0 - xw[i]) + V_W_REF * xw[i])) *
            (1.0 - phi[i]) + RHO_FLUID_REF * phi[i] for i in 1:Nr
        ]
        M_enc = cumsum(rho_bulk .* V)
        g_f = [i == 1 ? 0.0 : G_GRAV_REF * M_enc[i - 1] / rf[i]^2 for i in 1:Nr]
        Pf[Nr] =
            P_SURF_REF +
            (rf[Nr + 1] - r[Nr]) * RHO_FLUID_REF * (G_GRAV_REF * M_enc[Nr] / rf[Nr + 1]^2)
        for i in (Nr - 1):-1:1
            Pf[i] = Pf[i + 1] + (r[i + 1] - r[i]) * RHO_FLUID_REF * g_f[i + 1]
        end

        k_cell = [ktotal_bruggeman_1d(K_ROCK_CASE, K_FLUID_CASE, phi[i]) for i in 1:Nr]
        rhocp = [(1.0 - phi[i]) * RHOCP_ROCK_CASE + phi[i] * RHOCP_FLUID_CASE for i in 1:Nr]
        q_rad = [radiogenic_heating_1d(t_s, dt_s, phi[i], xw[i]; scale_xw) for i in 1:Nr]

        T_iter = copy(T)
        copyto!(xw_new, xw)
        fill!(ice_reg, Int8(0))
        fill!(crxn_v, 0.0)
        cond_surf = Af[Nr + 1] * k_cell[Nr] / (rf[Nr + 1] - r[Nr])

        converged = false
        for titer in 1:MAX_PICARD_ITERS_1D
            for i in 1:Nr
                rx = reaction_step_cell_1d(
                    T_iter[i],
                    Pf[i],
                    xw[i],
                    xw_new[i],
                    phi[i],
                    dt_s,
                    titer;
                    hyd_mode,
                    deh_mode,
                    dtr_hyd_s,
                    dtr_deh_s,
                    eq_mode,
                    dT_dehyd,
                    T_hyd_min,
                    hydration_on=hydration_active,
                    dehydration_on=dehydration_active,
                    delta_H,
                    delta_S,
                )
                xw_new[i] = rx.xw1
                phi_new[i] = rx.phi1
                dhp_v[i] = rx.dhp
                crxn_v[i] = if (titer >= 6 && T_iter[i] > 700.0)
                    max(rx.c_rxn, 0.85 * crxn_v[i])
                else
                    rx.c_rxn
                end
                rv_v[i] = rx.rv
            end

            fill!(dl, 0.0)
            fill!(du, 0.0)
            for i in 1:Nr
                c_ice = 0.0
                q_ice = 0.0
                if ice_latent_heat && phi[i] > 0.0 && L_ice > 0.0
                    L_vol = phi[i] * RHO_FLUID_REF * L_ice
                    f_n = clamp((T[i] - T_melt_ice) / dT_ice, 0.0, 1.0)
                    f_it = clamp((T_iter[i] - T_melt_ice) / dT_ice, 0.0, 1.0)
                    r_now = if T_iter[i] <= T_melt_ice
                        Int8(-1)
                    elseif T_iter[i] >= T_melt_ice + dT_ice
                        Int8(1)
                    else
                        Int8(0)
                    end
                    reg = if titer < 6
                        r_now
                    else
                        rp = ice_reg[i]
                        (rp == Int8(2) || rp != r_now) ? Int8(2) : r_now
                    end
                    ice_reg[i] = reg
                    c_ice = (reg == Int8(0) || reg == Int8(2)) ? (L_vol / dT_ice) : 0.0
                    q_ice = -L_vol * (f_it - f_n) / dt_s
                end
                c_ext = c_ice + crxn_v[i]
                dd[i] = V[i] * (rhocp[i] + c_ext) / dt_s
                rhs[i] =
                    V[i] * (
                        rhocp[i] * T[i] / dt_s +
                        c_ext * T_iter[i] / dt_s +
                        q_rad[i] +
                        q_ice +
                        dhp_v[i]
                    )
            end

            for i in 1:(Nr - 1)
                d1 = rf[i + 1] - r[i]
                d2 = r[i + 1] - rf[i + 1]
                kf = (d1 + d2) / (d1 / k_cell[i] + d2 / k_cell[i + 1])
                cond = Af[i + 1] * kf / (d1 + d2)
                dd[i] += cond
                dd[i + 1] += cond
                du[i] -= cond
                dl[i] -= cond
            end
            dd[Nr] += cond_surf
            rhs[Nr] += cond_surf * T_surf

            for i in 2:Nr
                w = dl[i - 1] / dd[i - 1]
                dd[i] -= w * du[i - 1]
                rhs[i] -= w * rhs[i - 1]
            end
            T_next[Nr] = rhs[Nr] / dd[Nr]
            for i in (Nr - 1):-1:1
                T_next[i] = (rhs[i] - du[i] * T_next[i + 1]) / dd[i]
            end

            err = 0.0
            for i in 1:Nr
                dTi_it = abs(T_next[i] - T_iter[i])
                rx_e = crxn_v[i] * dTi_it / rhocp[i]
                err = max(err, dTi_it, rx_e)
            end
            copyto!(T_iter, T_next)
            if titer >= 3 && err < TKERRMAX_REF
                converged = true
                break
            end
        end
        converged || error("1-D Picard loop failed to converge at step $step")

        # Accumulate discrete temperature-form + ice-enthalpy conservation budget
        q_surf_loss = cond_surf * (T_iter[Nr] - T_surf) * dt_s
        step_stored = 0.0
        step_src = -q_surf_loss
        for i in 1:Nr
            f_0 = ice_latent_heat ? clamp((T[i] - T_melt_ice) / dT_ice, 0.0, 1.0) : 0.0
            f_1 = ice_latent_heat ? clamp((T_iter[i] - T_melt_ice) / dT_ice, 0.0, 1.0) : 0.0
            dE_i =
                V[i] * (
                    rhocp[i] * (T_iter[i] - T[i]) +
                    phi[i] * RHO_FLUID_REF * L_ice * (f_1 - f_0)
                )
            dS_i = V[i] * (q_rad[i] + dhp_v[i]) * dt_s
            step_stored += dE_i
            step_src += dS_i
            cum_scale += abs(dE_i) + abs(dS_i)
        end
        cum_stored += step_stored
        cum_source += step_src

        copyto!(T, T_iter)
        T_max .= max.(T_max, T)
        copyto!(xw, xw_new)
        copyto!(phi, phi_new)
        if lagrangian_shells
            for i in 1:Nr
                V[i] /= rv_v[i]
                rf[i + 1] = cbrt(rf[i]^3 + (3.0 / (4.0 * pi)) * V[i])
                r[i] = 0.5 * (rf[i] + rf[i + 1])
                Af[i + 1] = 4.0 * pi * rf[i + 1]^2
            end
        end
        t_s += dt_s

        t_hist_yr[step] = step * dt_yr
        T_c_hist[step] = T[1]
        idry = findlast(i -> T[i] > DRY_CORE_T_MIN && xw[i] < HYD_XW_THRESHOLD, 1:Nr)
        ihyd = findlast(>(HYD_XW_THRESHOLD), xw)
        r_dry_hist[step] = idry === nothing ? 0.0 : rf[idry + 1]
        r_hyd_hist[step] = ihyd === nothing ? 0.0 : rf[ihyd + 1]
    end

    ice_lo_1d, ice_hi_1d = _ice_plateau_bounds(T_melt_ice, dT_ice)
    ice_mask = [ice_lo_1d <= x <= ice_hi_1d for x in T_c_hist]
    deh_mask = [DEHYD_PLATEAU_T_LO <= x <= DEHYD_PLATEAU_T_HI for x in T_c_hist]
    ice_plateau_yr = count(ice_mask) * dt_yr
    dehyd_plateau_yr = count(deh_mask) * dt_yr
    dehyd_tmean = any(deh_mask) ? _mean(T_c_hist[deh_mask]) : NaN
    enthalpy_res = cum_scale > 0.0 ? abs(cum_stored - cum_source) / cum_scale : 0.0

    return (;
        r,
        rf,
        V,
        T,
        T_max,
        xw,
        phi,
        Pf,
        t_hist_yr,
        T_c_hist,
        r_dry_hist,
        r_hyd_hist,
        r_dry=r_dry_hist[end],
        r_hyd=r_hyd_hist[end],
        ice_plateau_yr,
        dehyd_plateau_yr,
        dehyd_tmean,
        enthalpy_residual=enthalpy_res,
    )
end

"""
    hydrous_reference_solution(; Nr=NR_REFERENCE, dt_yr=DT_YR_CASE) -> NamedTuple

Return the `Nr = 800` 1-D spherical reference of the nominal CI hydrous planetesimal case.

# Parameters
- `Nr::Int`: Number of 1-D spherical shells [-].
- `dt_yr::Float64`: Time step [yr].

# Returns
- `NamedTuple`: Converged 1-D reference solution from `solve_hydrous_sphere`.
"""
function hydrous_reference_solution(; Nr::Int=NR_REFERENCE, dt_yr::Float64=DT_YR_CASE)
    return solve_hydrous_sphere(;
        R_p=R_PLANET_CASE,
        phi_init=PHI_INIT_CASE,
        t_form_yr=T_FORM_YR_CASE,
        dt_yr=dt_yr,
        n_steps=round(Int, (N_STEPS_CASE * DT_YR_CASE) / dt_yr),
        Nr=Nr,
        hyd_mode=9,
    )
end

"""
    arrhenius_reference_solution(; Nr=NR_REFERENCE, dt_yr=DT_YR_CASE) -> NamedTuple

Return the `Nr = 800` 1-D spherical reference of the water-limited (`phi_init = 0.20`,
`t_form = 1.35 Myr`) Bland & Travis (2017) `hydration_mode = 2` case.

# Parameters
- `Nr::Int`: Number of 1-D spherical shells [-].
- `dt_yr::Float64`: Time step [yr].

# Returns
- `NamedTuple`: Converged 1-D reference solution from `solve_hydrous_sphere`.
"""
function arrhenius_reference_solution(; Nr::Int=NR_REFERENCE, dt_yr::Float64=DT_YR_CASE)
    return solve_hydrous_sphere(;
        R_p=R_PLANET_CASE,
        phi_init=PHI_INIT_ARR,
        t_form_yr=T_FORM_YR_ARR,
        dt_yr=dt_yr,
        n_steps=round(Int, (N_STEPS_CASE * DT_YR_CASE) / dt_yr),
        Nr=Nr,
        hyd_mode=2,
    )
end

# -----------------------------------------------------------------------------
# 0-D Closed-Form Analytical Checks & 4x4 Regime Table
# -----------------------------------------------------------------------------

"""
    zero_d_ice_plateau_check(; phi_init=PHI_INIT_CASE, t_form_yr=T_FORM_YR_CASE, dT_ice=DT_ICE_CASE) -> NamedTuple

Compare closed-form `26Al` decay integral duration across `[273, 273 + dT_ice] K` and absorbed
ice enthalpy against multi-step adiabatic backward-Euler integration.

# Parameters
- `phi_init::Float64`: Initial pore-ice volume fraction [-].
- `t_form_yr::Float64`: Formation time after CAIs [yr].
- `dT_ice::Float64`: Melting enthalpy smoothing interval [K].

# Returns
- `NamedTuple`: `(; absorbed_ice_enthalpy, supplied_rad_enthalpy, duration_exact_yr, duration_num_yr)`.

# Raises
- `ErrorException`: If step count exceeds `20000` or inner Picard iteration fails to converge.
"""
function zero_d_ice_plateau_check(;
    phi_init::Float64=PHI_INIT_CASE,
    t_form_yr::Float64=T_FORM_YR_CASE,
    dT_ice::Float64=DT_ICE_CASE,
)
    rhocp0 = (1.0 - phi_init) * RHOCP_ROCK_CASE + phi_init * RHOCP_FLUID_CASE
    t0_s = t_form_yr * YEARLENGTH_S
    q0_inst = radiogenic_heating_1d(t0_s, 0.0, phi_init, 0.0)
    dE_warm = rhocp0 * (T_MELT_ICE_CASE - T_SPACE_CASE)
    t1_s = t0_s - TAU_AL_S * log(1.0 - dE_warm / (q0_inst * TAU_AL_S))
    q1_inst = radiogenic_heating_1d(t1_s, 0.0, phi_init, 0.0)
    dE_plat = phi_init * RHO_FLUID_REF * L_ICE_CASE + rhocp0 * dT_ice
    dt_exact_s = -TAU_AL_S * log(1.0 - dE_plat / (q1_inst * TAU_AL_S))

    # Adiabatic fine-step backward-Euler integration across the melting band
    dt_step_yr = 200.0
    dt_s = dt_step_yr * YEARLENGTH_S
    T = T_SPACE_CASE
    t_s = t0_s
    absorbed_ice = 0.0
    supplied_rad = 0.0
    plat_steps = 0
    L_vol = phi_init * RHO_FLUID_REF * L_ICE_CASE
    n_iter = 0
    while T < T_MELT_ICE_CASE + dT_ice + 5.0
        n_iter += 1
        n_iter <= 20_000 || error("zero_d_ice_plateau_check exceeded 20000 steps")
        q_r = radiogenic_heating_1d(t_s, dt_s, phi_init, 0.0)
        f_n = clamp((T - T_MELT_ICE_CASE) / dT_ice, 0.0, 1.0)
        T_it = T
        reg = Int8(0)
        conv = false
        for k in 1:30
            r_now = if T_it <= T_MELT_ICE_CASE
                Int8(-1)
            else
                (T_it >= T_MELT_ICE_CASE + dT_ice ? Int8(1) : Int8(0))
            end
            reg = if k == 1
                r_now
            else
                (
                    if ((reg == -1 && r_now == 1) || (reg == 1 && r_now == -1))
                        Int8(0)
                    else
                        r_now
                    end
                )
            end
            c_i = reg == Int8(0) ? (L_vol / dT_ice) : 0.0
            q_i = if reg == Int8(-1)
                -L_vol * (0.0 - f_n) / dt_s
            elseif reg == Int8(1)
                -L_vol * (1.0 - f_n) / dt_s
            else
                -L_vol * ((T_it - T_MELT_ICE_CASE) / dT_ice - f_n) / dt_s
            end
            T_nx =
                (rhocp0 * T / dt_s + c_i * T_it / dt_s + q_r + q_i) /
                ((rhocp0 + c_i) / dt_s)
            if abs(T_nx - T_it) < 1.0e-9
                T_it = T_nx
                conv = true
                break
            end
            T_it = T_nx
        end
        conv || error("zero_d_ice_plateau_check Picard loop failed at step $n_iter")
        f_np1 = clamp((T_it - T_MELT_ICE_CASE) / dT_ice, 0.0, 1.0)
        absorbed_ice += L_vol * (f_np1 - f_n)
        supplied_rad += q_r * dt_s
        (T_MELT_ICE_CASE <= T_it <= T_MELT_ICE_CASE + dT_ice) && (plat_steps += 1)
        T = T_it
        t_s += dt_s
    end
    total_stored = rhocp0 * (T - T_SPACE_CASE) + absorbed_ice
    return (;
        absorbed_ice_enthalpy=absorbed_ice,
        energy_balance_rel_err=abs(total_stored - supplied_rad) / supplied_rad,
        duration_exact_yr=dt_exact_s / YEARLENGTH_S,
        duration_num_yr=plat_steps * dt_step_yr,
    )
end

"""
    zero_d_hydration_jump_check(; phi_init=PHI_INIT_CASE, T_start=279.1) -> NamedTuple

Compare 1-step adiabatic exothermic serpentinization against both the true step-start-volume
stoichiometric jump `dT_stoich_K` and `Erebus.jl`'s post-reaction-volume convention `dT_exact_K = rv * dT_stoich_K`.

# Parameters
- `phi_init::Float64`: Initial liquid-water pore fraction [-].
- `T_start::Float64`: Step-start parcel temperature above `T_melt + dT_ice` [K].

# Returns
- `NamedTuple`: `(; dT_num_K, dT_exact_K, dT_stoich_K, xw_final, xw_exact, phi_final, phi_exact, rv_final, rv_exact)`.

# Raises
- `ErrorException`: If the Picard iteration does not converge within `40` passes.
"""
function zero_d_hydration_jump_check(;
    phi_init::Float64=PHI_INIT_CASE, T_start::Float64=279.1
)
    dt_s = 100.0 * YEARLENGTH_S
    rhocp0 = (1.0 - phi_init) * RHOCP_ROCK_CASE + phi_init * RHOCP_FLUID_CASE
    T_it = T_start
    xw_it = 0.0
    phi_f = phi_init
    rv_f = 1.0
    conv = false
    for k in 1:40
        rx = reaction_step_cell_1d(
            T_it, 1.0e6, 0.0, xw_it, phi_init, dt_s, k; dtr_hyd_s=1.0
        )
        xw_it = rx.xw1
        phi_f = rx.phi1
        rv_f = rx.rv
        T_nx =
            (rhocp0 * T_start / dt_s + rx.c_rxn * T_it / dt_s + rx.dhp) /
            ((rhocp0 + rx.c_rxn) / dt_s)
        if abs(T_nx - T_it) < 1.0e-8
            T_it = T_nx
            conv = true
            break
        end
        T_it = T_nx
    end
    conv || error("zero_d_hydration_jump_check Picard loop failed to converge")

    # Independent closed-form stoichiometric end-state from molar conservation
    r_wd = (phi_init / V_H2O_REF) / ((1.0 - phi_init) / V_D_REF)
    xi_min = PHI_MIN_REF / (1.0 - PHI_MIN_REF)
    xw_ex = clamp(
        (r_wd * V_H2O_REF - xi_min * V_D_REF) / (V_H2O_REF + xi_min * (V_W_REF - V_D_REF)),
        EPS_COMP_REF,
        1.0 - EPS_COMP_REF,
    )
    vs_ex = V_D_REF * (1.0 - xw_ex) + V_W_REF * xw_ex
    rem_w = max(r_wd - xw_ex, 0.0) * V_H2O_REF
    phi_ex = clamp(rem_w / (rem_w + vs_ex), PHI_MIN_REF, 1.0 - PHI_MIN_REF)
    rhos_ex = (M_D_REF + M_H2O_REF * xw_ex) / vs_ex
    rho0_ex = RHO_D_REF * (1.0 - phi_init) + RHO_FLUID_REF * phi_init
    rho1_ex = rhos_ex * (1.0 - phi_ex) + RHO_FLUID_REF * phi_ex
    rv_ex = rho1_ex / rho0_ex
    n_D0_ex = (1.0 - phi_init) / V_D_REF
    dT_stoich = (DELTA_H_CASE * n_D0_ex * xw_ex) / rhocp0
    dT_exact = rv_ex * dT_stoich
    return (;
        dT_num_K=T_it - T_start,
        dT_exact_K=dT_exact,
        dT_stoich_K=dT_stoich,
        xw_final=xw_it,
        xw_exact=xw_ex,
        phi_final=phi_f,
        phi_exact=phi_ex,
        rv_final=rv_f,
        rv_exact=rv_ex,
    )
end

"""
    zero_d_dehydration_plateau_check(; phi_init=PHI_INIT_CASE, t_start_yr=1.55e6) -> NamedTuple

Compare Lagrangian 0-D univariant serpentine dehydration duration across `[766, 780] K` against
the closed-form `26Al` decay integral.

# Parameters
- `phi_init::Float64`: Pre-hydration pore-water fraction [-].
- `t_start_yr::Float64`: Time after CAIs at `[766, 780] K` entry [yr].

# Returns
- `NamedTuple`: `(; duration_exact_yr, duration_num_yr, t_mean_plateau_K)`.

# Raises
- `ErrorException`: If step count exceeds `20000` or inner Picard iteration fails to converge.
"""
function zero_d_dehydration_plateau_check(;
    phi_init::Float64=PHI_INIT_CASE, t_start_yr::Float64=1.55e6
)
    j0 = zero_d_hydration_jump_check(; phi_init)
    xw = j0.xw_exact
    phi = j0.phi_exact
    Pf = 1.5e6
    T_lo, T_hi = 766.0, 780.0

    # Equilibrium wet fractions at T_lo and T_hi (accounting for univariant tails outside [766, 780] K)
    Teq = dehydration_equilibrium_T_1d(Pf)
    xw_lo = min(xw, inv(1.0 + exp(4.0 * (T_lo - Teq) / DT_DEHYD_CASE)))
    xw_hi = max(EPS_COMP_REF, inv(1.0 + exp(4.0 * (T_hi - Teq) / DT_DEHYD_CASE)))
    xw = xw_lo
    r_wd = (phi_init / V_H2O_REF) / ((1.0 - phi_init) / V_D_REF)
    vs_a = V_D_REF * (1.0 - xw_lo) + V_W_REF * xw_lo
    rem_w_a = max(r_wd - xw_lo, 0.0) * V_H2O_REF
    phi = clamp(rem_w_a / (rem_w_a + vs_a), PHI_MIN_REF, 1.0 - PHI_MIN_REF)
    vs_b = V_D_REF * (1.0 - xw_hi) + V_W_REF * xw_hi
    rem_w_b = max(r_wd - xw_hi, 0.0) * V_H2O_REF
    phi_b = clamp(rem_w_b / (rem_w_b + vs_b), PHI_MIN_REF, 1.0 - PHI_MIN_REF)
    rhos_a = (M_D_REF + M_H2O_REF * xw_lo) / vs_a
    rhos_b = (M_D_REF + M_H2O_REF * xw_hi) / vs_b
    rho_a = rhos_a * (1.0 - phi) + RHO_FLUID_REF * phi
    rho_b = rhos_b * (1.0 - phi_b) + RHO_FLUID_REF * phi_b
    rv_deh = rho_b / rho_a
    dH_endo =
        (rhos_a * (1.0 - phi) * rv_deh - rhos_b * (1.0 - phi_b)) *
        (DELTA_H_CASE / M_H2O_REF)
    rhocp_a = (1.0 - phi) * RHOCP_ROCK_CASE + phi * RHOCP_FLUID_CASE
    rhocp_b = (1.0 - phi_b) * RHOCP_ROCK_CASE + phi_b * RHOCP_FLUID_CASE
    dE_tot = dH_endo + 0.5 * (rhocp_a + rhocp_b) * (T_hi - T_lo)
    t0_s = t_start_yr * YEARLENGTH_S
    q_mid =
        0.5 * (
            radiogenic_heating_1d(t0_s, 0.0, phi, xw_lo) +
            radiogenic_heating_1d(t0_s, 0.0, phi_b, xw_hi)
        )
    dt_exact_s = -TAU_AL_S * log(1.0 - dE_tot / (q_mid * TAU_AL_S))

    dt_yr = 2_000.0
    dt_s = dt_yr * YEARLENGTH_S
    T = T_lo
    t_s = t0_s
    v_rel = 1.0
    t_plat = Float64[]
    n_iter = 0
    while T <= T_hi
        n_iter += 1
        n_iter <= 20_000 || error("zero_d_dehydration_plateau_check exceeded 20000 steps")
        rhocp = (1.0 - phi) * RHOCP_ROCK_CASE + phi * RHOCP_FLUID_CASE
        q_r = radiogenic_heating_1d(t_s, dt_s, phi, xw)
        T_it = T
        xw_it = xw
        phi_it = phi
        rv_it = 1.0
        conv = false
        for k in 1:60
            rx = reaction_step_cell_1d(T_it, Pf, xw, xw_it, phi, dt_s, k; dtr_deh_s=1.0)
            xw_it = rx.xw1
            phi_it = rx.phi1
            rv_it = rx.rv
            T_nx =
                (rhocp * T / dt_s + rx.c_rxn * T_it / dt_s + q_r + rx.dhp) /
                ((rhocp + rx.c_rxn) / dt_s)
            if abs(T_nx - T_it) < 1.0e-7
                T_it = T_nx
                conv = true
                break
            end
            T_it = T_nx
        end
        conv || error("zero_d_dehydration_plateau_check Picard loop failed at step $n_iter")
        T = T_it
        xw = xw_it
        phi = phi_it
        v_rel /= rv_it
        t_s += dt_s
        T <= T_hi && push!(t_plat, T)
    end
    return (;
        duration_exact_yr=dt_exact_s / YEARLENGTH_S,
        duration_num_yr=length(t_plat) * dt_yr,
        t_mean_plateau_K=_mean(t_plat),
        v_rel_final=v_rel,
    )
end

"""
    zero_d_cycle_conservation_check(; phi_init=PHI_INIT_CASE) -> NamedTuple

Run a 4-shell 1-D sphere warmed by an `850 K` boundary from `170 K` frozen ice-rock across
melting, hydration, and full dehydration above `1000 K`, checking hydrated-midpoint and
end-of-cycle `H2O`, dry-silicate, `26Al`, and step energy drifts.

# Parameters
- `phi_init::Float64`: Initial pore-ice volume fraction [-].

# Returns
- `NamedTuple`: Drift and state summary across the full hydration-dehydration cycle.
"""
function zero_d_cycle_conservation_check(; phi_init::Float64=PHI_INIT_CASE)
    sol = solve_hydrous_sphere(;
        R_p=10_000.0,
        phi_init=phi_init,
        t_form_yr=0.85e6,
        dt_yr=4_000.0,
        n_steps=200,
        Nr=4,
        T_surf=850.0,
    )
    sol_mid = solve_hydrous_sphere(;
        R_p=10_000.0,
        phi_init=phi_init,
        t_form_yr=0.85e6,
        dt_yr=4_000.0,
        n_steps=35,
        Nr=4,
        T_surf=850.0,
    )
    phi1 = sol.phi[1]
    xw1 = sol.xw[1]
    V0 = (4.0 / 3.0) * pi * (10_000.0 / 4)^3
    V1 = sol.V[1]

    m_sil_0 = V0 * ((1.0 - phi_init) / V_D_REF) * M_D_REF
    m_h2o_0 = V0 * phi_init * RHO_FLUID_REF

    vs1 = V_D_REF * (1.0 - xw1) + V_W_REF * xw1
    ns1 = (1.0 - phi1) / vs1
    m_sil_1 = V1 * ns1 * M_D_REF
    m_h2o_1 = V1 * (phi1 * RHO_FLUID_REF + ns1 * xw1 * M_H2O_REF)

    p0 = V0 * radiogenic_heating_1d(1.0e13, 1.0e9, phi_init, 0.0)
    p_mid =
        sol_mid.V[1] * radiogenic_heating_1d(1.0e13, 1.0e9, sol_mid.phi[1], sol_mid.xw[1])
    p1 = V1 * radiogenic_heating_1d(1.0e13, 1.0e9, phi1, xw1)

    return (;
        h2o_rel_drift=abs(m_h2o_1 - m_h2o_0) / m_h2o_0,
        silicate_rel_drift=abs(m_sil_1 - m_sil_0) / m_sil_0,
        al26_power_mid_rel_drift=abs(p_mid - p0) / p0,
        al26_power_rel_drift=abs(p1 - p0) / p0,
        step_energy_rel_residual=sol.enthalpy_residual,
        xw_mid_hydrated=sol_mid.xw[1],
        xw_final=xw1,
        phi_final=phi1,
        T_final_K=sol.T[1],
    )
end

"""
    hydrous_regime_table() -> Vector{NamedTuple}

Evaluate the 4-by-4 1-D `(R_p, t_form)` hydrous planetesimal regime table over
`R_p in (10, 30, 50, 100) km` and `t_form in (0.85, 1.15, 1.65, 2.30) Myr`.

# Returns
- `Vector{NamedTuple}`: 16 rows with `R_km`, `t_form_myr`, `Tc_max_K`, `Tc_final_K`,
  `ice_plateau_kyr`, `dehyd_plateau_kyr`, `r_dry_km`, `r_hyd_km`, and `enthalpy_residual`.
"""
function hydrous_regime_table()
    rows = NamedTuple[]
    for rp_km in (10.0, 30.0, 50.0, 100.0)
        for tf_myr in (0.85, 1.15, 1.65, 2.30)
            dt_yr = tf_myr >= 1.65 ? 4_000.0 : 6_000.0
            dTi = tf_myr <= 0.90 ? 7.5 : 6.0
            nst = round(Int, 1.26e6 / dt_yr)
            s = solve_hydrous_sphere(;
                R_p=rp_km * 1000.0,
                phi_init=PHI_INIT_CASE,
                t_form_yr=tf_myr * 1.0e6,
                dt_yr=dt_yr,
                n_steps=nst,
                Nr=300,
                dT_ice=dTi,
            )
            push!(
                rows,
                (;
                    R_km=rp_km,
                    t_form_myr=tf_myr,
                    Tc_max_K=maximum(s.T_c_hist),
                    Tc_final_K=s.T[1],
                    ice_plateau_kyr=s.ice_plateau_yr * 1.0e-3,
                    dehyd_plateau_kyr=s.dehyd_plateau_yr * 1.0e-3,
                    r_dry_km=maximum(s.r_dry_hist) * 1.0e-3,
                    r_hyd_km=maximum(s.r_hyd_hist) * 1.0e-3,
                    enthalpy_residual=s.enthalpy_residual,
                ),
            )
        end
    end
    return rows
end

# -----------------------------------------------------------------------------
# 2-D Simulation Config, Literal Guards, Diagnostics & Mutant Controls
# -----------------------------------------------------------------------------

"""
    make_hydrous_case_config(; kwargs...) -> SimulationConfig

Build the `SimulationConfig` for the coupled 2-D hydrous planetesimal validation case.

# Parameters
- `Nx::Int`: Grid nodes per box side [-].
- `R_p::Float64`: Planetesimal radius [m].
- `L_box::Float64`: Computational box width [m].
- `phi_init::Float64`: Initial pore-ice volume fraction [-].
- `t_form_yr::Float64`: Formation time after CAIs [yr].
- `dt_yr::Float64`: Fixed time step [yr].
- `n_steps::Int`: Number of time steps [-].

# Returns
- `SimulationConfig`: Configured 2-D planetesimal simulation object.
"""
function make_hydrous_case_config(;
    Nx::Int=NX_REFERENCE,
    R_p::Float64=R_PLANET_CASE,
    L_box::Float64=L_BOX_CASE,
    phi_init::Float64=PHI_INIT_CASE,
    t_form_yr::Float64=T_FORM_YR_CASE,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_CASE,
    T_melt_ice::Float64=T_MELT_ICE_CASE,
    dT_ice::Float64=DT_ICE_CASE,
    L_ice::Float64=L_ICE_CASE,
    rho_ice::Float64=RHO_FLUID_REF,
    ice_latent_heat::Bool=true,
    hydration_mode::Int=9,
    dehydration_mode::Int=9,
    dtr_hyd_yr::Float64=DTR_HYD_YR_CASE,
    dtr_deh_yr::Float64=DTR_DEH_YR_CASE,
    delta_H::Float64=DELTA_H_CASE,
    delta_S::Float64=DELTA_S_CASE,
    equilibrium_mode::Symbol=:univariant,
    dT_dehydration::Float64=DT_DEHYD_CASE,
    hydration_active::Bool=true,
    dehydration_active::Bool=true,
    spherical_metric::Bool=true,
    spherical_flow::Bool=true,
    ratio_al::Float64=RATIO_AL_CASE,
    hr_al::Bool=true,
    T_init::Float64=T_SPACE_CASE,
    max_tc_iters::Int=50,
    seed::Int=SEED_CASE,
)
    k_air = ktotal_bruggeman_1d(K_ROCK_CASE, K_FLUID_CASE, phi_init)
    return SimulationConfig(;
        grid=GridConfig(; xsize=L_box, ysize=L_box, Nx=Nx, Ny=Nx),
        geometry=GeometryConfig(;
            rplanet=R_p,
            rcrust=R_p,
            xcenter=L_box / 2.0,
            ycenter=L_box / 2.0,
            spherical_metric=spherical_metric,
            spherical_flow=spherical_flow,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=t_form_yr,
            endtime=t_form_yr + 3.0e7,
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            dxymax=0.5,
            dxymax_fluid=0.5,
            DTmax=500.0,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            seed=seed,
            randomize_composition=false,
            dphimax=1.0,
            hydromech_solver=:direct,
            max_thermochemical_iterations=max_tc_iters,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=hr_al,
            hr_fe=false,
            ratio_al=ratio_al,
            phim0=phi_init,
            tmfluidphase=T_melt_ice,
            dT_ice=dT_ice,
            Lᶠ=L_ice,
            rho_ice=rho_ice,
            ice_latent_heat=ice_latent_heat,
            thermal_buoyancy=false,
            surface_radiation=false,
            surface_temperature=:fixed,
        ),
        materials=MaterialConfig(;
            rhosolidm=SVector(RHO_D_REF, RHO_D_REF, 1.0),
            rhofluidm=SVector(RHO_FLUID_REF, RHO_FLUID_REF, 1.0),
            etasolidm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e17),
            etasolidmm=SVector(ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e17),
            cohessolidm=SVector(COHES_CASE, COHES_CASE, COHES_CASE),
            tenssolidm=SVector(COHES_CASE, COHES_CASE, COHES_CASE),
            ksolidm=SVector(K_ROCK_CASE, K_ROCK_CASE, k_air),
            kfluidm=SVector(K_FLUID_CASE, K_FLUID_CASE, k_air),
            rhocpsolidm=SVector(RHOCP_ROCK_CASE, RHOCP_ROCK_CASE, RHOCP_AIR_CASE),
            rhocpfluidm=SVector(RHOCP_FLUID_CASE, RHOCP_FLUID_CASE, RHOCP_AIR_CASE),
            alphasolidm=SVector(0.0, 0.0, 0.0),
            alphafluidm=SVector(0.0, 0.0, 0.0),
            kphim0=SVector(KPHI_CASE, KPHI_CASE, 1.0e-17),
            tkm0=SVector(T_init, T_init, T_init),
            XWsolidm_init=SVector(0.0, 0.0, NaN),
        ),
        poroelasticity=PoroelasticConfig(; phimin=PHI_MIN_REF, hydrofracture=false),
        porosity=PorosityConfig(; model=:none),
        output=OutputConfig(;
            mode=:telemetry,
            telemetrystep=1,
            savematstep=n_steps + 10,
            visstep=n_steps + 10,
            save_final=false,
        ),
        reaction=ReactionConfig(;
            active=true,
            hydration_active=hydration_active,
            dehydration_active=dehydration_active,
            hydration_mode=hydration_mode,
            dehydration_mode=dehydration_mode,
            dtreaction_hydration=dtr_hyd_yr * YEARLENGTH_S,
            dtreaction_dehydration=dtr_deh_yr * YEARLENGTH_S,
            delta_H=delta_H,
            delta_S=delta_S,
            equilibrium_mode=equilibrium_mode,
            dT_dehydration=dT_dehydration,
            cfl_reaction=100.0,
            dphi_reaction_max=1.0,
            fluid_overpressure_coupling=false,
        ),
        melting=MeltingConfig(; active=false),
        coreformation=CoreFormationConfig(;
            percolation_active=false, settling_active=false
        ),
        metal_partition=MetalPartitionConfig(; active=false),
        venting=VentingConfig(; active=false),
        volatiles=VolatilesConfig(; active=false),
        retention=RetentionConfig(; active=false),
        escape=EscapeConfig(; active=false),
        atmosphere=AtmosphereConfig(; active=false),
        hydrothermal=HydrothermalConfig(; active=false),
        accretion=AccretionConfig(; active=false),
        telescoping=TelescopingConfig(; active=false),
        refractory=RefractoryConfig(; active=false),
        volatile_mixture=VolatileMixtureConfig(; active=false),
        magma_transport=MagmaTransportConfig(; active=false),
        redox=RedoxConfig(; active=false),
        magma_degassing=MagmaOceanDegassingConfig(; active=false),
        disk=DiskConfig(;
            enabled=true, model=:fixed, t_ambient=T_init, dispersal_active=false
        ),
    )
end

"""
    make_arrhenius_case_config(; kwargs...) -> SimulationConfig

Build the `SimulationConfig` for the water-limited (`phi_init = 0.20`, `t_form = 1.35 Myr`)
Bland & Travis (2017) `hydration_mode = 2` case.

# Returns
- `SimulationConfig`: Configured water-limited kinetic 2-D simulation object.
"""
function make_arrhenius_case_config(; kwargs...)
    return make_hydrous_case_config(;
        phi_init=PHI_INIT_ARR,
        t_form_yr=T_FORM_YR_ARR,
        hydration_mode=2,
        max_tc_iters=100,
        kwargs...,
    )
end

"""
    check_reference_literals_match_config(cfg=make_hydrous_case_config()) -> Tuple{Bool,Vector{String}}

Verify that all raw constants in `IceHydrationValidation` match `cfg` and `Erebus` constants.

# Parameters
- `cfg::SimulationConfig`: Configuration compared against module literals.

# Returns
- `Tuple{Bool,Vector{String}}`: Pass flag and vector of mismatch descriptions.
"""
function check_reference_literals_match_config(
    cfg::SimulationConfig=make_hydrous_case_config()
)
    th = cfg.thermodynamics
    mat = cfg.materials
    rx = cfg.reaction
    errors = String[]
    checks = (
        ("YEARLENGTH_S", YEARLENGTH_S, cfg.time.yearlength),
        ("T_HALF_AL_S", T_HALF_AL_S, th.t_half_al),
        ("F_AL_REF", F_AL_REF, th.f_al),
        ("E_AL_REF", E_AL_REF, th.E_al),
        ("RATIO_AL_CASE", RATIO_AL_CASE, th.ratio_al),
        ("X_FE_CI_REF", X_FE_CI_REF, Erebus.X_FE_REF_CHONDRITE),
        ("RHO_METAL_REF", RHO_METAL_REF, cfg.coreformation.rho_metal),
        ("G_GRAV_REF", G_GRAV_REF, Erebus.G_GRAV),
        ("R_GAS_REF", R_GAS_REF, Erebus.R_GAS),
        ("M_D_REF", M_D_REF, Erebus.MD),
        ("M_H2O_REF", M_H2O_REF, Erebus.M_H2O),
        ("RHO_D_REF", RHO_D_REF, mat.rhosolidm[1]),
        ("RHO_W_REF", RHO_W_REF, Erebus.ρWˢ),
        ("RHO_FLUID_REF", RHO_FLUID_REF, mat.rhofluidm[1]),
        ("rho_ice", RHO_FLUID_REF, th.rho_ice),
        ("T_MELT_ICE_CASE", T_MELT_ICE_CASE, th.tmfluidphase),
        ("DT_ICE_CASE", DT_ICE_CASE, th.dT_ice),
        ("L_ICE_CASE", L_ICE_CASE, th.Lᶠ),
        ("DELTA_H_CASE", DELTA_H_CASE, rx.delta_H),
        ("DELTA_S_CASE", DELTA_S_CASE, rx.delta_S),
        ("DT_DEHYD_CASE", DT_DEHYD_CASE, rx.dT_dehydration),
        ("DTR_HYD_S", DTR_HYD_YR_CASE * YEARLENGTH_S, rx.dtreaction_hydration),
        ("DTR_DEH_S", DTR_DEH_YR_CASE * YEARLENGTH_S, rx.dtreaction_dehydration),
        ("ALPHA_REL_REF", ALPHA_REL_REF, rx.alpha_relaxation),
        ("TKERRMAX_REF", TKERRMAX_REF, rx.tkerrmax),
        ("SXO_B_REF", SXO_B_REF, rx.Sxo_B),
        ("TSCL_B_REF", TSCL_B_REF, rx.Tscl_B),
        ("TO_B_REF", TO_B_REF, rx.To_B),
        ("K_ROCK_CASE", K_ROCK_CASE, mat.ksolidm[1]),
        ("K_FLUID_CASE", K_FLUID_CASE, mat.kfluidm[1]),
        ("RHOCP_ROCK_CASE", RHOCP_ROCK_CASE, mat.rhocpsolidm[1]),
        ("RHOCP_FLUID_CASE", RHOCP_FLUID_CASE, mat.rhocpfluidm[1]),
        ("T_SPACE_CASE", T_SPACE_CASE, cfg.disk.t_ambient),
        ("PHI_MIN_REF", PHI_MIN_REF, cfg.poroelasticity.phimin),
    )
    for (name, lit, val) in checks
        isapprox(lit, val; rtol=1.0e-14, atol=0.0) || push!(
            errors, "Reference literal $name ($lit) does not match config value ($val)"
        )
    end
    th.ice_latent_heat || push!(errors, "Config ice_latent_heat must be true")
    rx.active || push!(errors, "Config reaction.active must be true")
    return (isempty(errors), errors)
end

"""
    _init_state(cfg) -> Tuple{SimulationState,GridCoordinates,Any}

Initialize `cfg` in a temporary directory, close telemetry, and return `(st, coords, ws)`.

# Parameters
- `cfg::SimulationConfig`: Simulation configuration to initialize.

# Returns
- `Tuple{SimulationState,GridCoordinates,Any}`: Initial state, grid coordinates, and workspace.
"""
function _init_state(cfg::SimulationConfig)
    st, coords, ws, tel, _ = Erebus.init_simulation(cfg; output_path=mktempdir())
    tel !== nothing && close(tel)
    return st, coords, ws
end

"""
    _quiet_run(f) -> Any

Run `f()` with `NullLogger` and redirected standard streams.

# Parameters
- `f`: Zero-argument callable executed silently.

# Returns
- `Any`: Return value of `f()`.
"""
function _quiet_run(f)
    return redirect_stdout(devnull) do
        redirect_stderr(devnull) do
            with_logger(NullLogger()) do
                return f()
            end
        end
    end
end

"""
    _lagrangian_inventories_3d(st0, st1, coords, xc, yc) -> NamedTuple

Evaluate 3-D spherical stoichiometric `H2O` inventory drift across initial rock markers `1:N0`
under constant per-marker total mass (`V1 = V0 / rv`), plus maximum pointwise marker
water-to-silicate ratio drift.

# Parameters
- `st0`: Initial `SimulationState` at `t = t_form`.
- `st1`: Final `SimulationState` at run completion.
- `coords::GridCoordinates`: Staggered grid coordinates.
- `xc::Float64`: Planetesimal x-centre [m].
- `yc::Float64`: Planetesimal y-centre [m].

# Returns
- `NamedTuple`: `(; water_drift, silicate_drift, marker_stoich_max_rel_err)` [-].
"""
function _lagrangian_inventories_3d(
    st0, st1, coords::GridCoordinates, xc::Float64, yc::Float64
)
    mk0 = st0.markers.core
    mk1 = st1.markers.core
    da = Erebus.marker_area(coords)
    n0 = length(st0.markers)

    h2o_0 = 0.0
    sil_0 = 0.0
    h2o_1 = 0.0
    sil_1 = 0.0
    max_stoich_err = 0.0

    for m in 1:n0
        mk0.tm[m] < 3 || continue
        r0 = hypot(mk0.xm[m] - xc, mk0.ym[m] - yc)
        V3d_0 = 2.0 * pi * r0 * da

        phi0 = mk0.phim[m]
        xw0 = clamp(mk0.XWsolidm0[m], 0.0, 1.0)
        vs0 = V_D_REF * (1.0 - xw0) + V_W_REF * xw0
        rhos0 = (M_D_REF + M_H2O_REF * xw0) / vs0
        rho0 = rhos0 * (1.0 - phi0) + RHO_FLUID_REF * phi0
        ns0 = (1.0 - phi0) / vs0
        nh2o_0 = phi0 / V_H2O_REF + ns0 * xw0
        r_wd_0 = nh2o_0 / ns0

        phi1 = mk1.phim[m]
        xw1 = clamp(mk1.XWsolidm0[m], 0.0, 1.0)
        vs1 = V_D_REF * (1.0 - xw1) + V_W_REF * xw1
        rhos1 = (M_D_REF + M_H2O_REF * xw1) / vs1
        rho1 = rhos1 * (1.0 - phi1) + RHO_FLUID_REF * phi1
        rv = rho1 / rho0
        V3d_1 = V3d_0 / rv
        ns1 = (1.0 - phi1) / vs1
        nh2o_1 = phi1 / V_H2O_REF + ns1 * xw1
        r_wd_1 = nh2o_1 / ns1

        max_stoich_err = max(max_stoich_err, abs(r_wd_1 - r_wd_0) / max(r_wd_0, 1.0e-30))
        h2o_0 += V3d_0 * nh2o_0 * M_H2O_REF
        sil_0 += V3d_0 * ns0 * M_D_REF
        h2o_1 += V3d_1 * nh2o_1 * M_H2O_REF
        sil_1 += V3d_1 * ns1 * M_D_REF
    end

    return (;
        water_drift=abs(h2o_1 - h2o_0) / h2o_0,
        silicate_drift=abs(sil_1 - sil_0) / sil_0,
        marker_stoich_max_rel_err=max_stoich_err,
    )
end

"""
    thermal_ice_step_energy_residual(st, coords, cfg) -> Float64

Scaled discrete temperature-form plus pore-ice fusion enthalpy residual across all free
interior P-nodes on the final step of `st`.

# Parameters
- `st::SimulationState`: Completed simulation state.
- `coords::GridCoordinates`: Staggered grid coordinates.
- `cfg::SimulationConfig`: Simulation configuration.

# Returns
- `Float64`: Relative energy residual [-].

# Raises
- `ArgumentError`: If the discrete thermal energy normalization scale is non-positive or non-finite.
"""
function thermal_ice_step_energy_residual(
    st::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)::Float64
    g = st.grids
    fixed = g.fixed_tk
    Ny1, Nx1 = size(g.tk1)
    dx, dy = coords.dx, coords.dy
    dt = st.dt

    phi_p = zeros(Float64, Ny1, Nx1)
    wt_p = zeros(Float64, Ny1, Nx1)
    mk = st.markers.core
    for m in 1:length(st.markers)
        mk.tm[m] < 3 || continue
        j = clamp(floor(Int, (mk.xm[m] + 0.5 * dx) / dx) + 1, 1, Nx1 - 1)
        i = clamp(floor(Int, (mk.ym[m] + 0.5 * dy) / dy) + 1, 1, Ny1 - 1)
        wx = clamp((mk.xm[m] - coords.xp[j]) / dx, 0.0, 1.0)
        wy = clamp((mk.ym[m] - coords.yp[i]) / dy, 0.0, 1.0)
        w11 = (1.0 - wx) * (1.0 - wy)
        w21 = (1.0 - wx) * wy
        w12 = wx * (1.0 - wy)
        w22 = wx * wy
        p = mk.phim[m]
        phi_p[i, j] += w11 * p
        phi_p[i + 1, j] += w21 * p
        phi_p[i, j + 1] += w12 * p
        phi_p[i + 1, j + 1] += w22 * p
        wt_p[i, j] += w11
        wt_p[i + 1, j] += w21
        wt_p[i, j + 1] += w12
        wt_p[i + 1, j + 1] += w22
    end

    th = cfg.thermodynamics
    rho_L = th.ice_latent_heat ? (th.rho_ice * th.Lᶠ) : 0.0
    T_m, dT_i = th.tmfluidphase, th.dT_ice
    stored = source = stored_abs = source_abs = 0.0
    isfixed(ii, jj) = fixed !== nothing && fixed[ii, jj]

    for j in 2:(Nx1 - 1), i in 2:(Ny1 - 1)
        isfixed(i, j) && continue
        phi_ij = wt_p[i, j] > 0.0 ? (phi_p[i, j] / wt_p[i, j]) : 0.0
        f1 = rho_L > 0.0 ? clamp((g.tk1[i, j] - T_m) / dT_i, 0.0, 1.0) : 0.0
        f2 = rho_L > 0.0 ? clamp((g.tk2[i, j] - T_m) / dT_i, 0.0, 1.0) : 0.0
        de = g.RHOCP[i, j] * (g.tk2[i, j] - g.tk1[i, j]) + phi_ij * rho_L * (f2 - f1)
        q =
            g.HR[i, j] +
            g.HA[i, j] +
            g.HS[i, j] +
            g.DHP[i, j] +
            (g.Q_metric === nothing ? 0.0 : g.Q_metric[i, j]) +
            g.Q_lat_grid[i, j] +
            g.Q_seg_grid[i, j] +
            g.Q_fluid_grid[i, j]
        if fixed !== nothing
            T = g.tk2[i, j]
            isfixed(i, j - 1) && (q += g.KX[i, j - 1] * (g.tk2[i, j - 1] - T) / dx^2)
            isfixed(i, j + 1) && (q += g.KX[i, j] * (g.tk2[i, j + 1] - T) / dx^2)
            isfixed(i - 1, j) && (q += g.KY[i - 1, j] * (g.tk2[i - 1, j] - T) / dy^2)
            isfixed(i + 1, j) && (q += g.KY[i, j] * (g.tk2[i + 1, j] - T) / dy^2)
        end
        stored += de
        source += q
        stored_abs += abs(de)
        source_abs += abs(q)
    end
    scale = (stored_abs + dt * source_abs) * dx * dy
    (isfinite(scale) && scale > 0.0) ||
        throw(ArgumentError("Thermal energy scale must be positive and finite"))
    return abs(stored - dt * source) * dx * dy / scale
end

"""
    run_hydrous_2d(cfg; ref=hydrous_reference_solution(), run_loop=simulation_loop) -> NamedTuple

Run `cfg` with `run_loop`, verify the step clock and surface-node counts, extract radial
profiles and plateau durations, and compare against `ref`.

# Parameters
- `cfg::SimulationConfig`: 2-D simulation configuration.
- `ref`: Precomputed 1-D spherical reference `NamedTuple`.
- `run_loop`: Simulation driver function.

# Returns
- `NamedTuple`: Binned profiles, front radii, plateau durations, drifts, and residuals.

# Raises
- `ErrorException`: If telemetry output or `T_peak` header is missing, or clock checks fail.
"""
function run_hydrous_2d(
    cfg::SimulationConfig; ref=hydrous_reference_solution(), run_loop=simulation_loop
)
    st0, coords0, _ = _quiet_run(() -> _init_state(cfg))
    st, tel_lines = mktempdir() do tmpdir
        s = _quiet_run(() -> run_loop(cfg; output_path=tmpdir))
        tpath = joinpath(tmpdir, cfg.output.telemetry_file)
        lines = isfile(tpath) ? readlines(tpath) : String[]
        return s, lines
    end
    PSV.check_run_clock(st, cfg)
    PSV.check_fixed_surface_counts(st, cfg)

    Nx = cfg.grid.Nx
    L_box = cfg.grid.xsize
    R_p = cfg.geometry.rplanet
    dx = L_box / (Nx - 1)
    xc = yc = L_box / 2.0
    dt_yr = cfg.time.dt_initial

    inv_3d = _lagrangian_inventories_3d(st0, st, coords0, xc, yc)
    energy_res = thermal_ice_step_energy_residual(st, coords0, cfg)

    mk = st.markers.core
    rock = findall(t -> t == 1 || t == 2, mk.tm)
    r_m = hypot.(mk.xm[rock] .- xc, mk.ym[rock] .- yc)

    # Evaluate binned medians inside the contracted planetesimal radius
    r_max_bin = minimum((R_p - 0.5 * dx, maximum(r_m)))
    rc, t_bin = PSV.radial_bin_medians(r_m, mk.tkm[rock], r_max_bin, dx / 2)
    _, xw_bin = PSV.radial_bin_medians(r_m, mk.XWsolidm0[rock], r_max_bin, dx / 2)
    _, phi_bin = PSV.radial_bin_medians(r_m, mk.phim[rock], r_max_bin, dx / 2)

    idry = findlast(
        b -> t_bin[b] > DRY_CORE_T_MIN && xw_bin[b] < HYD_XW_THRESHOLD, eachindex(rc)
    )
    ihyd = findlast(>(HYD_XW_THRESHOLD), xw_bin)
    r_dry = idry === nothing ? 0.0 : rc[idry] + 0.25 * dx
    r_hyd = ihyd === nothing ? 0.0 : rc[ihyd] + 0.25 * dx

    nr = length(ref.T)
    cell = [clamp(something(findfirst(>=(x), ref.r), nr), 1, nr) for x in rc]
    t_ref_bins = ref.T[cell]
    xw_ref_bins = ref.xw[cell]
    phi_ref_bins = ref.phi[cell]

    length(tel_lines) >= 2 || error("Telemetry file missing step rows")
    hdr = strip.(split(tel_lines[1], ','))
    ipk = findfirst(==("T_peak"), hdr)
    ipk === nothing && error("Telemetry header missing T_peak")
    tc_hist = [
        parse(Float64, split(l, ',')[ipk]) for l in tel_lines[2:end] if !isempty(strip(l))
    ]

    th = cfg.thermodynamics
    ice_lo, ice_hi = _ice_plateau_bounds(th.tmfluidphase, th.dT_ice)
    ice_mask = [ice_lo <= x <= ice_hi for x in tc_hist]
    deh_mask = [DEHYD_PLATEAU_T_LO <= x <= DEHYD_PLATEAU_T_HI for x in tc_hist]
    ice_plateau_yr = count(ice_mask) * dt_yr
    dehyd_plateau_yr = count(deh_mask) * dt_yr
    dehyd_tmean = any(deh_mask) ? _mean(tc_hist[deh_mask]) : NaN
    i_hyd_on = something(findfirst(>(th.tmfluidphase + th.dT_ice + 5.0), tc_hist), 0)
    t_hyd_onset_yr = i_hyd_on * dt_yr

    tc_rel_l2 = sqrt(
        sum(abs2, tc_hist .- ref.T_c_hist) / sum(abs2, ref.T_c_hist .- T_SPACE_CASE)
    )
    core_idx = findall(<(0.5 * R_p), rc)
    core_mean_xw = isempty(core_idx) ? xw_bin[1] : _mean(xw_bin[core_idx])

    return (;
        dx,
        T_centre=t_bin[1],
        T_centre_ref=ref.T[cell[1]],
        tc_hist,
        tc_rel_l2,
        ice_plateau_yr,
        ice_plateau_yr_ref=ref.ice_plateau_yr,
        dehyd_plateau_yr,
        dehyd_plateau_yr_ref=ref.dehyd_plateau_yr,
        dehyd_tmean,
        dehyd_tmean_ref=ref.dehyd_tmean,
        t_hyd_onset_yr,
        r_dry,
        r_dry_ref=ref.r_dry,
        r_hyd,
        r_hyd_ref=ref.r_hyd,
        core_mean_xw,
        t_mean_planet_K=_mean(mk.tkm[rock]),
        water_inventory_drift=inv_3d.water_drift,
        silicate_inventory_drift=inv_3d.silicate_drift,
        marker_stoich_max_rel_err=inv_3d.marker_stoich_max_rel_err,
        energy_lse_residual=energy_res,
        enthalpy_residual_ref=ref.enthalpy_residual,
        r=rc,
        T_bin=t_bin,
        T_ref_bins=t_ref_bins,
        xw_bin,
        xw_ref_bins,
        phi_bin,
        phi_ref_bins,
        reference=ref,
    )
end

"""
    run_hydrous_case(; Nx=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...) -> NamedTuple

Run the nominal `hydration_mode = 9` 2-D hydrous planetesimal case on an `Nx` x `Nx` grid.

# Parameters
- `Nx::Int`: Grid nodes per box side [-].
- `reference`: Optional precomputed 1-D reference solution.
- `run_loop`: Simulation driver function.

# Returns
- `NamedTuple`: Output of `run_hydrous_2d`.
"""
function run_hydrous_case(;
    Nx::Int=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...
)
    cfg = make_hydrous_case_config(; Nx=Nx, kwargs...)
    ref = reference === nothing ? hydrous_reference_solution() : reference
    return run_hydrous_2d(cfg; ref=ref, run_loop)
end

"""
    run_arrhenius_case(; Nx=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...) -> NamedTuple

Run the Bland & Travis (2017) `hydration_mode = 2` 2-D case on an `Nx` x `Nx` grid.

# Parameters
- `Nx::Int`: Grid nodes per box side [-].
- `reference`: Optional precomputed 1-D reference solution.
- `run_loop`: Simulation driver function.

# Returns
- `NamedTuple`: Output of `run_hydrous_2d`.
"""
function run_arrhenius_case(;
    Nx::Int=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...
)
    cfg = make_arrhenius_case_config(; Nx=Nx, kwargs...)
    ref = reference === nothing ? arrhenius_reference_solution() : reference
    return run_hydrous_2d(cfg; ref=ref, run_loop)
end

"""
    erebus_active_band_checks() -> NamedTuple

Execute `Erebus.simulation_loop` across active 273 K pore-ice fusion (`n_steps = 21`),
1-step adiabatic exothermic serpentinization (`phi_init = 0.35` and `0.20`), and short-step
(`dt_yr = 200.0`) Bland & Travis (2017) `hydration_mode = 2` versus instantaneous `mode = 9`
kinetics at `280.0 K`.

# Returns
- `NamedTuple`: Active-band ice residuals, 2-D exothermic jumps, and kinetic-mode discrimination metrics.
"""
function erebus_active_band_checks()
    cfg_ice = make_hydrous_case_config(; Nx=17, n_steps=21)
    _, coords_ice, _ = _quiet_run(() -> _init_state(cfg_ice))
    st_ice = mktempdir() do d
        return _quiet_run(() -> simulation_loop(cfg_ice; output_path=d))
    end
    res_ice_ok = thermal_ice_step_energy_residual(st_ice, coords_ice, cfg_ice)
    cfg_no_ice = make_hydrous_case_config(; Nx=17, n_steps=21, ice_latent_heat=false)
    res_ice_omitted = thermal_ice_step_energy_residual(st_ice, coords_ice, cfg_no_ice)
    t_ice_peak = maximum(st_ice.grids.tk2)

    function _erebus_jump(
        phi0::Float64;
        T0::Float64=279.5,
        dt_y::Float64=2_000.0,
        hmode::Int=9,
        dtr_h::Float64=1.0,
    )
        cfg_j = make_hydrous_case_config(;
            Nx=13,
            phi_init=phi0,
            hr_al=false,
            T_init=T0,
            dt_yr=dt_y,
            n_steps=1,
            hydration_mode=hmode,
            dtr_hyd_yr=dtr_h,
            max_tc_iters=100,
        )
        st_j = mktempdir() do d
            return _quiet_run(() -> simulation_loop(cfg_j; output_path=d))
        end
        xc = yc = cfg_j.grid.xsize / 2.0
        mk = st_j.markers.core
        core = [
            m for m in 1:length(st_j.markers) if
            mk.tm[m] < 3 && hypot(mk.xm[m] - xc, mk.ym[m] - yc) < 15_000.0
        ]
        return (; dT_K=_median(mk.tkm[core]) - T0, xw=_median(mk.XWsolidm0[core]))
    end

    j_rich_2d = _erebus_jump(0.35)
    j_lim_2d = _erebus_jump(0.20)

    # Kinetic discrimination at dt = 200 yr: mode 2 is suppressed at 280 K, thermally activated at 310 K, while mode 9 saturates at 280 K
    j_kin_m2_280 = _erebus_jump(0.35; T0=280.0, dt_y=200.0, hmode=2)
    j_kin_m2_310 = _erebus_jump(0.35; T0=310.0, dt_y=200.0, hmode=2)
    j_kin_m9_280 = _erebus_jump(0.35; T0=280.0, dt_y=200.0, hmode=9, dtr_h=1.0)
    sol_kin_1d = solve_hydrous_sphere(;
        R_p=R_PLANET_CASE,
        phi_init=0.35,
        t_form_yr=50.0e6,
        dt_yr=200.0,
        n_steps=1,
        Nr=40,
        T_init=280.0,
        T_surf=280.0,
        hyd_mode=2,
    )

    return (;
        t_ice_peak_K=t_ice_peak,
        ice_band_energy_res=res_ice_ok,
        ice_omitted_energy_res=res_ice_omitted,
        dT_rich_2d_K=j_rich_2d.dT_K,
        xw_rich_2d=j_rich_2d.xw,
        dT_lim_2d_K=j_lim_2d.dT_K,
        xw_lim_2d=j_lim_2d.xw,
        dT_kin_mode2_280_K=j_kin_m2_280.dT_K,
        xw_kin_mode2_280=j_kin_m2_280.xw,
        xw_kin_mode2_280_1d=sol_kin_1d.xw[1],
        dT_kin_mode2_310_K=j_kin_m2_310.dT_K,
        xw_kin_mode2_310=j_kin_m2_310.xw,
        dT_kin_mode9_280_K=j_kin_m9_280.dT_K,
    )
end

"""
    evaluate_mutant_controls(; Nx=25) -> NamedTuple

Run nominal and 5 defective-physics controls (`M1` no ice latent heat, `M2` sub-freezing
hydration without the liquid-water threshold, `M3` unscaled `(1 - phi)` `26Al` power, `M4`
no serpentine dehydration, and `M5` ideal `:solid_solution` equilibrium) at resolution `Nx`.

# Parameters
- `Nx::Int`: Grid nodes per box side [-].

# Returns
- `NamedTuple`: Nominal and defective-control summary metrics.
"""
function evaluate_mutant_controls(; Nx::Int=25)
    ref_quick = solve_hydrous_sphere(; Nr=200)
    nom = run_hydrous_case(; Nx=Nx, reference=ref_quick)
    m1 = run_hydrous_case(; Nx=Nx, ice_latent_heat=false, reference=ref_quick)

    # M2: Step-1 check comparing nominal 279 K threshold against sub-freezing threshold (150 K)
    cfg_nom_1 = make_hydrous_case_config(; Nx=Nx, n_steps=1)
    st_nom_1 = mktempdir() do d
        return _quiet_run(() -> simulation_loop(cfg_nom_1; output_path=d))
    end
    cfg_m2_1 = make_hydrous_case_config(;
        Nx=Nx, n_steps=1, T_melt_ice=150.0, ice_latent_heat=false
    )
    st_m2_1 = mktempdir() do d
        return _quiet_run(() -> simulation_loop(cfg_m2_1; output_path=d))
    end
    xc = yc = cfg_nom_1.grid.xsize / 2.0
    crust_nom = [
        st_nom_1.markers.core.XWsolidm0[m] for
        m in 1:length(st_nom_1.markers) if st_nom_1.markers.core.tm[m] < 3 &&
            hypot(st_nom_1.markers.core.xm[m] - xc, st_nom_1.markers.core.ym[m] - yc) >
            46_000.0
    ]
    crust_m2 = [
        st_m2_1.markers.core.XWsolidm0[m] for
        m in 1:length(st_m2_1.markers) if st_m2_1.markers.core.tm[m] < 3 &&
            hypot(st_m2_1.markers.core.xm[m] - xc, st_m2_1.markers.core.ym[m] - yc) >
            46_000.0
    ]

    # M3: Omitting anhydrous silicate volume fraction inflates hydrated 26Al power by VW / VD
    s_m3 = solve_hydrous_sphere(; Nr=200, scale_xw=false)
    m4 = run_hydrous_case(; Nx=Nx, dehydration_active=false, reference=ref_quick)
    m5 = run_hydrous_case(; Nx=Nx, equilibrium_mode=:solid_solution, reference=ref_quick)

    return (;
        nominal=(;
            ice_plateau_yr=nom.ice_plateau_yr,
            dehyd_plateau_yr=nom.dehyd_plateau_yr,
            dehyd_plateau_yr_1d=ref_quick.dehyd_plateau_yr,
            t_hyd_onset_yr=nom.t_hyd_onset_yr,
            T_centre=nom.T_centre,
            T_centre_1d=ref_quick.T[1],
            core_mean_xw=nom.core_mean_xw,
            crust_xw_step1=_mean(crust_nom),
        ),
        m1_no_ice_latent=(;
            ice_plateau_yr=m1.ice_plateau_yr, t_hyd_onset_yr=m1.t_hyd_onset_yr
        ),
        m2_subfreezing_hydration=(;
            crust_xw_step1=_mean(crust_m2), t_step1_max_K=maximum(st_m2_1.grids.tk2)
        ),
        m3_unscaled_al26=(; T_centre=s_m3.T[1], dehyd_plateau_yr=s_m3.dehyd_plateau_yr),
        m4_no_dehydration=(;
            dehyd_plateau_yr=m4.dehyd_plateau_yr, T_centre=m4.T_centre, r_dry=m4.r_dry
        ),
        m5_solid_solution=(;
            core_mean_xw=m5.core_mean_xw, dehyd_plateau_yr=m5.dehyd_plateau_yr
        ),
    )
end

"""
    planar_vs_spherical_hydrous_check(; Nx=25) -> NamedTuple

Compare 3-D spherical geometry (`spherical_metric = true, spherical_flow = true`) against 2-D
cylindrical geometry (`spherical_metric = false, spherical_flow = false`) and the 1-D spherical
reference on a conductive `R_p = 12 km` hydrous planetesimal (`t_form = 0.90 Myr`).

# Parameters
- `Nx::Int`: Grid nodes per box side [-].

# Returns
- `NamedTuple`: `(; T_centre_1d_K, T_centre_spherical_K, T_centre_planar_K, t_mean_spherical_K, t_mean_planar_K)` [K].
"""
function planar_vs_spherical_hydrous_check(; Nx::Int=25)
    rp = 12_000.0
    lbox = 2.4 * rp
    tf = 0.90e6
    ref_q = solve_hydrous_sphere(; R_p=rp, t_form_yr=tf, dT_ice=7.5, Nr=150)
    r_sph = run_hydrous_case(;
        Nx=Nx,
        R_p=rp,
        L_box=lbox,
        t_form_yr=tf,
        dT_ice=7.5,
        spherical_metric=true,
        spherical_flow=true,
        reference=ref_q,
    )
    r_pln = run_hydrous_case(;
        Nx=Nx,
        R_p=rp,
        L_box=lbox,
        t_form_yr=tf,
        dT_ice=7.5,
        spherical_metric=false,
        spherical_flow=false,
        reference=ref_q,
    )
    return (;
        T_centre_1d_K=ref_q.T[1],
        T_centre_spherical_K=r_sph.T_centre,
        T_centre_planar_K=r_pln.T_centre,
        t_mean_spherical_K=r_sph.t_mean_planet_K,
        t_mean_planar_K=r_pln.t_mean_planet_K,
    )
end

# -----------------------------------------------------------------------------
# Metrics, Tolerances, Reproducibility & Static Suite Validation
# -----------------------------------------------------------------------------

"""
    front_radius_atol(nx; L_box=L_BOX_CASE, cells=RADIUS_ATOL_CELLS) -> Float64

Absolute tolerance on radial reaction fronts at grid resolution `nx`.

# Parameters
- `nx::Int`: Grid nodes per box side [-].
- `L_box::Float64`: Computational box width [m].
- `cells::Float64`: Allowed cell-width multiple [-].

# Returns
- `Float64`: Radial front tolerance [m].

# Raises
- `DomainError`: If `nx < 2`.
"""
function front_radius_atol(
    nx::Int; L_box::Float64=L_BOX_CASE, cells::Float64=RADIUS_ATOL_CELLS
)::Float64
    nx >= 2 || throw(DomainError(nx, "nx must be >= 2"))
    return cells * (L_box / (nx - 1))
end

const EXPECTED_METRIC_IDS = (
    "centre_tfinal_nx65",
    "tc_rel_l2_nx65",
    "ice_plateau_yr_nx65",
    "dehyd_plateau_yr_nx65",
    "dry_core_radius_nx65",
    "hydrated_outer_radius_nx65",
    "water_inventory_drift_nx65",
    "energy_lse_residual_nx65",
    "enthalpy_residual_1d",
)

"""
    metric_nx(id) -> Int

Extract trailing grid resolution `Nx` from metric identifier `id` (or `0` for 1-D metrics).

# Parameters
- `id::AbstractString`: Metric identifier string.

# Returns
- `Int`: Grid resolution `Nx` (or `0`).
"""
metric_nx(id::AbstractString)::Int = MSV.metric_nx(id)

"""
    metric_units(id) -> String

Return the record units string of `id`.

# Parameters
- `id::AbstractString`: Metric identifier string.

# Returns
- `String`: Units label (`"m"`, `"yr"`, `"K"`, or `"dimensionless"`).

# Raises
- `ArgumentError`: If `id` is unknown.
"""
function metric_units(id::AbstractString)::String
    any(
        p -> startswith(id, p),
        ("dry_core_radius_", "hydrated_outer_radius_", "arr_dry_core_radius_"),
    ) && return "m"
    (startswith(id, "ice_plateau_yr_") || startswith(id, "dehyd_plateau_yr_")) &&
        return "yr"
    (startswith(id, "centre_tfinal_") || startswith(id, "arr_centre_tfinal_")) && return "K"
    any(
        p -> startswith(id, p),
        (
            "tc_rel_l2_",
            "arr_tc_rel_l2_",
            "water_inventory_drift_",
            "arr_water_inventory_drift_",
            "energy_lse_residual_",
            "enthalpy_residual_",
        ),
    ) && return "dimensionless"
    return throw(ArgumentError("Unknown metric id '$id'"))
end

"""
    metric_limit(id) -> NamedTuple

Return `(; atol, rtol, comparison)` for CI or suite metric `id`.

# Parameters
- `id::AbstractString`: Metric identifier string.

# Returns
- `NamedTuple`: Tolerance specification `(; atol, rtol, comparison)`.

# Raises
- `ArgumentError`: If `id` or its trailing `nx` is unsupported.
"""
function metric_limit(id::AbstractString)
    _lim(a::Real, cmp::String="isapprox") = (; atol=Float64(a), rtol=0.0, comparison=cmp)
    nx = metric_nx(id)
    _pair(a65::Float64, a129::Float64) =
        nx == 65 ? a65 : (nx == 129 ? a129 : throw(ArgumentError("Unsupported nx=$nx")))

    (startswith(id, "centre_tfinal_") || startswith(id, "arr_centre_tfinal_")) &&
        return _lim(_pair(CENTRE_TFINAL_ATOL_NX65, CENTRE_TFINAL_ATOL_NX129))
    (startswith(id, "tc_rel_l2_") || startswith(id, "arr_tc_rel_l2_")) &&
        return _lim(_pair(TC_REL_L2_LIMIT, TC_REL_L2_LIMIT_NX129), "le_atol")
    startswith(id, "ice_plateau_yr_") &&
        return _lim(_pair(ICE_PLATEAU_ATOL_YR, ICE_PLATEAU_ATOL_YR))
    startswith(id, "dehyd_plateau_yr_") &&
        return _lim(_pair(DEHYD_PLATEAU_ATOL_YR_NX65, DEHYD_PLATEAU_ATOL_YR_NX129))
    any(
        p -> startswith(id, p),
        ("dry_core_radius_", "hydrated_outer_radius_", "arr_dry_core_radius_"),
    ) && return _lim(front_radius_atol(nx))
    (
        startswith(id, "water_inventory_drift_") ||
        startswith(id, "arr_water_inventory_drift_")
    ) && return _lim(WATER_DRIFT_LIMIT, "le_atol")
    startswith(id, "energy_lse_residual_") && return _lim(ENERGY_RESIDUAL_LIMIT, "le_atol")
    startswith(id, "enthalpy_residual_") && return _lim(ENTHALPY_RESIDUAL_LIMIT, "le_atol")
    return throw(ArgumentError("Unknown metric id '$id'"))
end

"""
    metric_passes(id, value, reference) -> Bool

Return whether `value` passes the comparison and tolerance of metric `id` against `reference`.

# Parameters
- `id::AbstractString`: Metric identifier string.
- `value::Float64`: Measured metric value.
- `reference::Float64`: Reference metric value.

# Returns
- `Bool`: `true` if `value` satisfies `metric_limit(id)`.
"""
function metric_passes(id::AbstractString, value::Float64, reference::Float64)::Bool
    lim = metric_limit(id)
    lim.comparison == "isapprox" &&
        return isapprox(value, reference; atol=lim.atol, rtol=lim.rtol)
    return iszero(reference) && isfinite(value) && 0.0 <= value <= lim.atol
end

"""
    evaluate_ice_hydration_benchmark(; seed=SEED_CASE, reference=nothing) -> NamedTuple

Run the `Nx = 65` CI hydrous planetesimal benchmark against the `Nr = 800` 1-D reference.

# Parameters
- `seed::Int`: Marker RNG seed [-].
- `reference`: Optional precomputed 1-D reference solution.

# Returns
- `NamedTuple`: `(; runs, metrics, reference)`.
"""
function evaluate_ice_hydration_benchmark(; seed::Int=SEED_CASE, reference=nothing)
    ref = reference === nothing ? hydrous_reference_solution() : reference
    run = run_hydrous_case(; Nx=NX_REFERENCE, seed=seed, reference=ref)
    nx = NX_REFERENCE
    metrics = Dict{String,Float64}(
        "centre_tfinal_nx$nx" => run.T_centre,
        "tc_rel_l2_nx$nx" => run.tc_rel_l2,
        "ice_plateau_yr_nx$nx" => run.ice_plateau_yr,
        "dehyd_plateau_yr_nx$nx" => run.dehyd_plateau_yr,
        "dry_core_radius_nx$nx" => run.r_dry,
        "hydrated_outer_radius_nx$nx" => run.r_hyd,
        "water_inventory_drift_nx$nx" => run.water_inventory_drift,
        "energy_lse_residual_nx$nx" => run.energy_lse_residual,
        "enthalpy_residual_1d" => ref.enthalpy_residual,
    )
    return (; runs=Dict{Int,Any}(nx => run), metrics, reference=ref)
end

"""
    _centre_cell(ref, L_box, nx) -> Int

Return 1-D shell index matching the midpoint of the innermost `dx / 2` radial bin on an `nx` grid.

# Parameters
- `ref`: 1-D reference solution containing `r` [m].
- `L_box::Float64`: Box width [m].
- `nx::Int`: Grid nodes per box side [-].

# Returns
- `Int`: 1-based shell index in `ref.r`.
"""
function _centre_cell(ref, L_box::Float64, nx::Int)::Int
    r_target = 0.25 * L_box / (nx - 1)
    return clamp(something(findfirst(>=(r_target), ref.r), length(ref.r)), 1, length(ref.r))
end

"""
    expected_metric_references(; ref=hydrous_reference_solution()) -> Dict{String,Float64}

Build expected reference values keyed by `EXPECTED_METRIC_IDS` for CI record `ice_hydration`.

# Parameters
- `ref`: Precomputed 1-D reference solution.

# Returns
- `Dict{String,Float64}`: Reference values keyed by metric ID.
"""
function expected_metric_references(;
    ref=hydrous_reference_solution()
)::Dict{String,Float64}
    nx = NX_REFERENCE
    c1 = _centre_cell(ref, L_BOX_CASE, nx)
    refs = Dict{String,Float64}(id => 0.0 for id in EXPECTED_METRIC_IDS)
    refs["centre_tfinal_nx$nx"] = ref.T[c1]
    refs["ice_plateau_yr_nx$nx"] = ref.ice_plateau_yr
    refs["dehyd_plateau_yr_nx$nx"] = ref.dehyd_plateau_yr
    refs["dry_core_radius_nx$nx"] = ref.r_dry
    refs["hydrated_outer_radius_nx$nx"] = ref.r_hyd
    return refs
end

const PHYSICS_REGRESSION_BANDS = (;
    centre_tfinal_nx65=(; atol=2.0, rtol=0.0),
    tc_rel_l2_nx65=(; atol=0.005, rtol=0.0),
    ice_plateau_yr_nx65=(; atol=6_000.0, rtol=0.0),
    dehyd_plateau_yr_nx65=(; atol=12_000.0, rtol=0.0),
    dry_core_radius_nx65=(; atol=937.5, rtol=0.0),
    hydrated_outer_radius_nx65=(; atol=937.5, rtol=0.0),
)

const REPLAY_RTOL = 1.0e-6
const REPLAY_ATOL_BOUNDS = (;
    ice_plateau_yr_nx65=6_000.0,
    dehyd_plateau_yr_nx65=6_000.0,
    dry_core_radius_nx65=937.5,
    hydrated_outer_radius_nx65=937.5,
    water_inventory_drift_nx65=5.0e-6,
    energy_lse_residual_nx65=5.0e-6,
)

const HASHED_CASE_CONSTANTS = (
    :R_PLANET_CASE,
    :L_BOX_CASE,
    :PHI_INIT_CASE,
    :T_FORM_YR_CASE,
    :DT_YR_CASE,
    :N_STEPS_CASE,
    :NX_REFERENCE,
    :NR_REFERENCE,
    :MAX_PICARD_ITERS_1D,
    :SEED_CASE,
    :ICE_PLATEAU_PAD_LO,
    :ICE_PLATEAU_PAD_HI,
    :DEHYD_PLATEAU_T_LO,
    :DEHYD_PLATEAU_T_HI,
    :DRY_CORE_T_MIN,
    :HYD_XW_THRESHOLD,
    :RADIUS_ATOL_CELLS,
    :CENTRE_TFINAL_ATOL_NX65,
    :TC_REL_L2_LIMIT,
    :ICE_PLATEAU_ATOL_YR,
    :DEHYD_PLATEAU_ATOL_YR_NX65,
    :WATER_DRIFT_LIMIT,
    :ENERGY_RESIDUAL_LIMIT,
    :ENTHALPY_RESIDUAL_LIMIT,
    REFERENCE_IH_CONSTANTS...,
)

"""
    _print_all_config_sections(io, cfg, prefix) -> Nothing

Serialize every section and field of `SimulationConfig` `cfg` into `io` under `prefix`.

# Parameters
- `io::IO`: Destination buffer.
- `cfg::SimulationConfig`: Configuration object to serialize.
- `prefix::AbstractString`: Key prefix prepended to each `section.field` line.

# Returns
- `Nothing`.
"""
function _print_all_config_sections(io::IO, cfg::SimulationConfig, prefix::AbstractString)
    for sec in fieldnames(SimulationConfig)
        sub = getfield(cfg, sec)
        for fld in fieldnames(typeof(sub))
            println(
                io,
                prefix,
                sec,
                ".",
                fld,
                "=",
                PSV._canonical_field_repr(getfield(sub, fld)),
            )
        end
    end
    return nothing
end

"""
    canonical_config_text(cfg=make_hydrous_case_config()) -> String

Serialize all fields of `cfg` and `HASHED_CASE_CONSTANTS` into deterministic canonical text.

# Parameters
- `cfg::SimulationConfig`: Configuration object to serialize.

# Returns
- `String`: Canonical configuration text.
"""
function canonical_config_text(cfg::SimulationConfig=make_hydrous_case_config())::String
    io = IOBuffer()
    _print_all_config_sections(io, cfg, "")
    for name in HASHED_CASE_CONSTANTS
        println(
            io, "case.", name, "=", PSV._canonical_field_repr(getfield(@__MODULE__, name))
        )
    end
    return String(take!(io))
end

"""
    canonical_config_sha256(cfg=make_hydrous_case_config()) -> String

Return 64-character lowercase hexadecimal SHA-256 digest of `canonical_config_text(cfg)`.

# Parameters
- `cfg::SimulationConfig`: Configuration object to hash.

# Returns
- `String`: Hexadecimal SHA-256 digest.
"""
canonical_config_sha256(cfg::SimulationConfig=make_hydrous_case_config())::String =
    bytes2hex(sha256(canonical_config_text(cfg)))

"""
    expected_config_summary(cfg=make_hydrous_case_config()) -> Dict{String,Any}

Build `[config]` summary dictionary matching `REQUIRED_CONFIG_KEYS["ice_hydration"]`.

# Parameters
- `cfg::SimulationConfig`: Configuration summarized for the TOML `[config]` section.

# Returns
- `Dict{String,Any}`: Summary dictionary.
"""
function expected_config_summary(
    cfg::SimulationConfig=make_hydrous_case_config()
)::Dict{String,Any}
    th = cfg.thermodynamics
    rx = cfg.reaction
    mat = cfg.materials
    return Dict{String,Any}(
        "Nx" => cfg.grid.Nx,
        "Nr_reference" => NR_REFERENCE,
        "n_steps" => cfg.time.n_steps,
        "dt_yr" => cfg.time.dt_initial,
        "t_form_yr" => cfg.time.start_time,
        "phi_init" => th.phim0,
        "porosity_model" => String(cfg.porosity.model),
        "R_planet_m" => cfg.geometry.rplanet,
        "L_box_m" => cfg.grid.xsize,
        "ratio_al" => th.ratio_al,
        "T_melt_ice_K" => th.tmfluidphase,
        "dT_ice_K" => th.dT_ice,
        "L_ice_J_kg" => th.Lᶠ,
        "rho_ice_kg_m3" => th.rho_ice,
        "ice_latent_heat" => th.ice_latent_heat,
        "equilibrium_mode" => String(rx.equilibrium_mode),
        "dT_dehydration_K" => rx.dT_dehydration,
        "delta_H_J_mol" => rx.delta_H,
        "delta_S_J_molK" => rx.delta_S,
        "hydration_mode" => rx.hydration_mode,
        "dehydration_mode" => rx.dehydration_mode,
        "dtreaction_hydration_yr" => rx.dtreaction_hydration / YEARLENGTH_S,
        "dtreaction_dehydration_yr" => rx.dtreaction_dehydration / YEARLENGTH_S,
        "k_rock_W_mK" => mat.ksolidm[1],
        "k_fluid_W_mK" => mat.kfluidm[1],
        "rhocp_rock_J_m3K" => mat.rhocpsolidm[1],
        "rhocp_fluid_J_m3K" => mat.rhocpfluidm[1],
        "T_space_K" => cfg.disk.t_ambient,
        "surface_temperature" => String(th.surface_temperature),
        "radius_atol_cells" => RADIUS_ATOL_CELLS,
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

"""
    _check_recorded_limit!(errors, mid, m) -> Vector{String}

Append an error to `errors` if recorded `(comparison, atol, rtol)` of `m` differs from `metric_limit(mid)`.

# Parameters
- `errors::Vector{String}`: Mutable error accumulator.
- `mid::String`: Metric identifier.
- `m`: Parsed TOML metric dictionary.

# Returns
- `Vector{String}`: Updated `errors`.
"""
function _check_recorded_limit!(errors::Vector{String}, mid::String, m)
    lim = metric_limit(mid)
    atol, rtol, comp = Float64(m["atol"]), Float64(m["rtol"]), String(m["comparison"])
    same =
        comp == lim.comparison &&
        isapprox(atol, lim.atol; rtol=1.0e-12, atol=0.0) &&
        isapprox(rtol, lim.rtol; rtol=1.0e-12, atol=0.0)
    same || push!(
        errors,
        "Recorded tolerance of '$mid' ($comp, atol=$atol, rtol=$rtol) differs from code limit ($(lim.comparison), atol=$(lim.atol), rtol=$(lim.rtol))",
    )
    return errors
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Compare measured `metrics` against recorded values in `record_path` within `PHYSICS_REGRESSION_BANDS`.

# Parameters
- `metrics::Dict{String,Float64}`: Freshly measured metric dictionary.
- `record_path::String`: Path to recorded `.toml` file.

# Returns
- `Tuple{Bool,Vector{String}}`: Pass flag and vector of regression band violations.

# Raises
- `DomainError`: If `record_path` is empty.
"""
function check_physics_regression_bands(metrics::Dict{String,Float64}, record_path::String)
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    isfile(record_path) || return (false, ["Validation record not found: $record_path"])
    raw = PSV._parse_record(record_path)
    raw isa String && return (false, [raw])
    recorded = Dict{String,Float64}()
    for m in get(raw, "metrics", Any[])
        if m isa AbstractDict &&
            get(m, "id", nothing) isa AbstractString &&
            get(m, "value", nothing) isa Real
            recorded[String(m["id"])] = Float64(m["value"])
        end
    end
    errors = String[]
    for sym in sort!(collect(keys(PHYSICS_REGRESSION_BANDS)); by=String)
        mid = String(sym)
        band = getfield(PHYSICS_REGRESSION_BANDS, sym)
        if !haskey(recorded, mid)
            push!(errors, "Validation record missing metric '$mid' for regression band")
        elseif !haskey(metrics, mid)
            push!(errors, "Measured metrics missing '$mid' for regression band")
        elseif !isapprox(metrics[mid], recorded[mid]; atol=band.atol, rtol=band.rtol)
            push!(
                errors,
                "Metric '$mid' = $(metrics[mid]) outside physics regression band around recorded $(recorded[mid]) (atol=$(band.atol), rtol=$(band.rtol))",
            )
        end
    end
    return (isempty(errors), errors)
end

"""
    check_validation_reproducibility(bench, record_path; check_recorded_values=true) -> Tuple{Bool,Vector{String}}

Compare a fresh `evaluate_ice_hydration_benchmark` result `bench` against `record_path`.

# Parameters
- `bench`: Output `NamedTuple` from `evaluate_ice_hydration_benchmark`.
- `record_path::String`: Path to `ice_hydration.toml`.
- `check_recorded_values::Bool`: Whether to enforce replay bounds on recorded values.

# Returns
- `Tuple{Bool,Vector{String}}`: Pass flag and vector of validation errors.

# Raises
- `DomainError`: If `record_path` is empty.
"""
function check_validation_reproducibility(
    bench, record_path::String; check_recorded_values::Bool=true
)
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    isfile(record_path) || return (false, ["Validation record not found: $record_path"])
    raw = PSV._parse_record(record_path)
    raw isa String && return (false, [raw])
    ok_schema, errs = PSV.validate_record_dict(
        raw; require_doc_pages=false, check_doc_sync=false
    )
    ok_schema || return (false, errs)
    errors = String[]
    cfg = make_hydrous_case_config()
    _, lit_errs = check_reference_literals_match_config(cfg)
    append!(errors, lit_errs)
    meta = raw["metadata"]
    String(meta["id"]) == RECORD_ID ||
        push!(errors, "Record id '$(meta["id"])' is not '$RECORD_ID'")
    sha = canonical_config_sha256(cfg)
    String(meta["config_sha256"]) == sha || push!(
        errors,
        "Recorded config_sha256 ($(meta["config_sha256"])) does not match canonical SHA-256 ($sha)",
    )
    replay =
        check_recorded_values &&
        PSV._same_julia_major_minor(string(get(meta, "julia_version", "")))
    MSV._check_config_summary!(errors, raw["config"], expected_config_summary(cfg))
    ids = [String(m["id"]) for m in raw["metrics"]]
    ids == collect(EXPECTED_METRIC_IDS) || push!(
        errors,
        "Recorded metric IDs $ids do not match expected $(collect(EXPECTED_METRIC_IDS))",
    )
    ref_use =
        hasproperty(bench, :reference) ? bench.reference : hydrous_reference_solution()
    refs = expected_metric_references(; ref=ref_use)
    for m in raw["metrics"]
        mid = String(m["id"])
        mid in EXPECTED_METRIC_IDS || continue
        Int(m["nx"]) == metric_nx(mid) ||
            push!(errors, "Metric '$mid' has nx $(m["nx"]), not $(metric_nx(mid))")
        String(m["case"]) == CASE_ID ||
            push!(errors, "Metric '$mid' has case '$(m["case"])', not '$CASE_ID'")
        String(m["units"]) == metric_units(mid) || push!(
            errors,
            "Metric '$mid' has units '$(m["units"])', not '$(metric_units(mid))'",
        )
        _check_recorded_limit!(errors, mid, m)
        ref_v = Float64(m["reference"])
        isapprox(ref_v, refs[mid]; rtol=1.0e-12, atol=1.0e-12) || push!(
            errors,
            "Recorded reference for '$mid' ($ref_v) differs from recomputed ($(refs[mid]))",
        )
        if !haskey(bench.metrics, mid)
            push!(errors, "Benchmark output missing metric '$mid'")
            continue
        end
        measured = bench.metrics[mid]
        metric_passes(mid, measured, refs[mid]) || push!(
            errors,
            "Measured metric '$mid' = $measured fails its limit around $(refs[mid])",
        )
        if replay
            recorded = Float64(m["value"])
            atol = get(REPLAY_ATOL_BOUNDS, Symbol(mid), 1.0e-12)
            isapprox(measured, recorded; rtol=REPLAY_RTOL, atol) || push!(
                errors,
                "Measured metric '$mid' = $measured differs from recorded $recorded (rtol=$REPLAY_RTOL, atol=$atol)",
            )
        end
    end
    append!(errors, last(check_physics_regression_bands(bench.metrics, record_path)))
    return (isempty(errors), errors)
end

# -----------------------------------------------------------------------------
# Multi-Case Suite Record (Nx = 129 nominal + Nx = 65, 129 Bland & Travis 2017)
# -----------------------------------------------------------------------------

# (tag, case_id, Nx, R_planet_m, L_box_m, t_form_myr, phi_init, n_steps, hydration_mode)
const SUITE_CASES = (
    (
        "hydrous_nx129",
        CASE_ID,
        NX_SUITE,
        R_PLANET_CASE,
        L_BOX_CASE,
        T_FORM_YR_CASE * 1.0e-6,
        PHI_INIT_CASE,
        N_STEPS_CASE,
        9,
    ),
    (
        "arrhenius_nx65",
        ARRHENIUS_CASE_ID,
        NX_REFERENCE,
        R_PLANET_CASE,
        L_BOX_CASE,
        1.35,
        PHI_INIT_ARR,
        N_STEPS_CASE,
        2,
    ),
    (
        "arrhenius_nx129",
        ARRHENIUS_CASE_ID,
        NX_SUITE,
        R_PLANET_CASE,
        L_BOX_CASE,
        1.35,
        PHI_INIT_ARR,
        N_STEPS_CASE,
        2,
    ),
)

const SUITE_RESULT_HEADER = (
    "tag",
    "case_id",
    "Nx",
    "R_planet_m",
    "t_form_myr",
    "phi_init",
    "n_steps",
    "hydration_mode",
    "dx",
    "T_centre",
    "T_centre_ref",
    "tc_rel_l2",
    "ice_plateau_yr",
    "ice_plateau_yr_ref",
    "dehyd_plateau_yr",
    "dehyd_plateau_yr_ref",
    "r_dry",
    "r_dry_ref",
    "r_hyd",
    "r_hyd_ref",
    "water_drift",
    "silicate_drift",
    "energy_res",
    "wall_s",
)

const SUITE_METRIC_SPECS = (
    ("centre_tfinal_nx129", "hydrous_nx129", CASE_ID, 129),
    ("tc_rel_l2_nx129", "hydrous_nx129", CASE_ID, 129),
    ("ice_plateau_yr_nx129", "hydrous_nx129", CASE_ID, 129),
    ("dehyd_plateau_yr_nx129", "hydrous_nx129", CASE_ID, 129),
    ("dry_core_radius_nx129", "hydrous_nx129", CASE_ID, 129),
    ("hydrated_outer_radius_nx129", "hydrous_nx129", CASE_ID, 129),
    ("water_inventory_drift_nx129", "hydrous_nx129", CASE_ID, 129),
    ("arr_centre_tfinal_nx65", "arrhenius_nx65", ARRHENIUS_CASE_ID, 65),
    ("arr_tc_rel_l2_nx65", "arrhenius_nx65", ARRHENIUS_CASE_ID, 65),
    ("arr_dry_core_radius_nx65", "arrhenius_nx65", ARRHENIUS_CASE_ID, 65),
    ("arr_water_inventory_drift_nx65", "arrhenius_nx65", ARRHENIUS_CASE_ID, 65),
    ("arr_centre_tfinal_nx129", "arrhenius_nx129", ARRHENIUS_CASE_ID, 129),
    ("arr_tc_rel_l2_nx129", "arrhenius_nx129", ARRHENIUS_CASE_ID, 129),
    ("arr_dry_core_radius_nx129", "arrhenius_nx129", ARRHENIUS_CASE_ID, 129),
    ("arr_water_inventory_drift_nx129", "arrhenius_nx129", ARRHENIUS_CASE_ID, 129),
)

# Pinned 1-D reference values verified against expected_suite_references()
const SUITE_REFERENCE_VALUES = (
    ("centre_tfinal_nx129", 874.4563390955042),
    ("ice_plateau_yr_nx129", 48000.0),
    ("dehyd_plateau_yr_nx129", 558000.0),
    ("dry_core_radius_nx129", 41811.80649984337),
    ("hydrated_outer_radius_nx129", 49594.38491516406),
    ("arr_centre_tfinal_nx65", 921.5522673459149),
    ("arr_dry_core_radius_nx65", 41749.309398516874),
    ("arr_centre_tfinal_nx129", 921.5522674383737),
    ("arr_dry_core_radius_nx129", 41749.309398516874),
)

const SUITE_HASHED_CONSTANTS = (
    :NX_SUITE,
    :ARRHENIUS_CASE_ID,
    :PHI_INIT_ARR,
    :T_FORM_YR_ARR,
    :CENTRE_TFINAL_ATOL_NX129,
    :TC_REL_L2_LIMIT_NX129,
    :ICE_PLATEAU_ATOL_YR,
    :DEHYD_PLATEAU_ATOL_YR_NX129,
    :SUITE_REFERENCE_VALUES,
    HASHED_CASE_CONSTANTS...,
)

"""
    suite_metric_ids() -> Vector{String}

Return ordered metric identifiers of `SUITE_METRIC_SPECS`.

# Returns
- `Vector{String}`: Ordered suite metric IDs.
"""
suite_metric_ids()::Vector{String} = [s[1] for s in SUITE_METRIC_SPECS]

"""
    suite_reference_value(id) -> Float64

Return pinned 1-D reference value (or `0.0` for `le_atol` metrics) of suite metric `id`.

# Parameters
- `id::AbstractString`: Suite metric identifier.

# Returns
- `Float64`: Pinned reference value.

# Raises
- `ArgumentError`: If `id` is not registered in `SUITE_METRIC_SPECS`.
"""
function suite_reference_value(id::AbstractString)::Float64
    id in suite_metric_ids() || throw(ArgumentError("'$id' is not a suite metric"))
    for (k, v) in SUITE_REFERENCE_VALUES
        k == id && return v
    end
    id in (
        "tc_rel_l2_nx129",
        "arr_tc_rel_l2_nx65",
        "arr_tc_rel_l2_nx129",
        "water_inventory_drift_nx129",
        "arr_water_inventory_drift_nx65",
        "arr_water_inventory_drift_nx129",
    ) && return 0.0
    return throw(ArgumentError("No reference registered for suite metric '$id'"))
end

"""
    expected_suite_references(; ref_nom, ref_arr) -> Dict{String,Float64}

Recompute suite metric reference values from fresh 1-D `ref_nom` and `ref_arr` solutions.

# Parameters
- `ref_nom`: 1-D reference solution for `hydrous_r50_t1.15_phi0.35`.
- `ref_arr`: 1-D reference solution for `arrhenius_r50_t1.35_phi0.20`.

# Returns
- `Dict{String,Float64}`: Recomputed suite reference values keyed by metric ID.
"""
function expected_suite_references(;
    ref_nom=hydrous_reference_solution(), ref_arr=arrhenius_reference_solution()
)::Dict{String,Float64}
    c129_nom = _centre_cell(ref_nom, L_BOX_CASE, NX_SUITE)
    c65_arr = _centre_cell(ref_arr, L_BOX_CASE, NX_REFERENCE)
    c129_arr = _centre_cell(ref_arr, L_BOX_CASE, NX_SUITE)
    refs = Dict{String,Float64}(id => 0.0 for id in suite_metric_ids())
    refs["centre_tfinal_nx129"] = ref_nom.T[c129_nom]
    refs["ice_plateau_yr_nx129"] = ref_nom.ice_plateau_yr
    refs["dehyd_plateau_yr_nx129"] = ref_nom.dehyd_plateau_yr
    refs["dry_core_radius_nx129"] = ref_nom.r_dry
    refs["hydrated_outer_radius_nx129"] = ref_nom.r_hyd
    refs["arr_centre_tfinal_nx65"] = ref_arr.T[c65_arr]
    refs["arr_dry_core_radius_nx65"] = ref_arr.r_dry
    refs["arr_centre_tfinal_nx129"] = ref_arr.T[c129_arr]
    refs["arr_dry_core_radius_nx129"] = ref_arr.r_dry
    return refs
end

"""
    suite_case_config(case) -> SimulationConfig

Build the `SimulationConfig` for an entry of `SUITE_CASES`.

# Parameters
- `case::Tuple`: Suite case specification tuple.

# Returns
- `SimulationConfig`: Configured 2-D simulation object.
"""
function suite_case_config(case::Tuple)::SimulationConfig
    _, _, nx, rp, lbox, tf_myr, phi, nst, hmode = case
    return make_hydrous_case_config(;
        Nx=nx,
        R_p=rp,
        L_box=lbox,
        t_form_yr=tf_myr * 1.0e6,
        phi_init=phi,
        n_steps=nst,
        hydration_mode=hmode,
        max_tc_iters=hmode == 2 ? 100 : 50,
    )
end

# Limit and pinned reference of a metric of the suite record, for `suite_digest_text`
suite_limit(id::AbstractString) = metric_limit(id)
suite_reference(id::AbstractString) = suite_reference_value(id)
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = ()

"""
    suite_config_text(; limit=suite_limit, reference=suite_reference, constants...) -> String

Serialize all suite case configurations, the hashed constants and the rules of the suite into
canonical text.

# Arguments
- `limit`, `reference`: see `suite_digest_text`.
- `constants`: values that replace those of `SUITE_HASHED_CONSTANTS` with the same name.

# Raises
- `ArgumentError`: If a name is not in `SUITE_HASHED_CONSTANTS`.

# Returns
- `String`: Canonical suite configuration text.
"""
function suite_config_text(;
    limit=suite_limit, reference=suite_reference, constants...
)::String
    unknown = setdiff(keys(constants), SUITE_HASHED_CONSTANTS)
    isempty(unknown) || throw(ArgumentError("not in SUITE_HASHED_CONSTANTS: $unknown"))
    io = IOBuffer()
    for case in SUITE_CASES
        tag = case[1]
        cfg = suite_case_config(case)
        println(io, "suite.", tag, "=", PSV._canonical_field_repr(collect(Any, case)))
        _print_all_config_sections(io, cfg, "suite.$(tag).")
    end
    for name in SUITE_HASHED_CONSTANTS
        value = get(constants, name, getfield(@__MODULE__, name))
        println(io, "case.", name, "=", PSV._canonical_field_repr(value))
    end
    print(io, PSV.suite_digest_text(@__MODULE__; limit, reference))
    return String(take!(io))
end

"""
    suite_config_sha256(; rules...) -> String

Return 64-character lowercase hexadecimal SHA-256 digest of `suite_config_text(; rules...)`.

# Returns
- `String`: Hexadecimal SHA-256 digest.
"""
suite_config_sha256(; rules...)::String = bytes2hex(sha256(suite_config_text(; rules...)))

"""
    expected_suite_config_summary() -> Dict{String,Any}

Build `[config]` summary dictionary matching `REQUIRED_CONFIG_KEYS["ice_hydration_suite"]`.

# Returns
- `Dict{String,Any}`: Suite configuration summary dictionary.
"""
function expected_suite_config_summary()::Dict{String,Any}
    return Dict{String,Any}(
        "tags" => [String(c[1]) for c in SUITE_CASES],
        "Nx" => [Int(c[3]) for c in SUITE_CASES],
        "R_planet_m" => [Float64(c[4]) for c in SUITE_CASES],
        "L_box_m" => [Float64(c[5]) for c in SUITE_CASES],
        "t_form_myr" => [Float64(c[6]) for c in SUITE_CASES],
        "phi_init" => [Float64(c[7]) for c in SUITE_CASES],
        "n_steps" => [Int(c[8]) for c in SUITE_CASES],
        "hydration_mode" => [Int(c[9]) for c in SUITE_CASES],
        "dt_yr" => DT_YR_CASE,
        "Nr_reference" => NR_REFERENCE,
        "dT_ice_K" => DT_ICE_CASE,
        "L_ice_J_kg" => L_ICE_CASE,
        "rho_ice_kg_m3" => RHO_FLUID_REF,
        "equilibrium_mode" => "univariant",
        "dT_dehydration_K" => DT_DEHYD_CASE,
        "delta_H_J_mol" => DELTA_H_CASE,
        "delta_S_J_molK" => DELTA_S_CASE,
        "T_space_K" => T_SPACE_CASE,
        "seed" => SEED_CASE,
        "porosity_model" => "none",
        "spherical_metric" => true,
        "spherical_flow" => true,
    )
end

"""
    check_suite_record_static(path; check_doc_sync=true) -> Tuple{Bool,Vector{String}}

Statically verify `ice_hydration_suite.toml` against `SUITE_CASES`, `suite_config_sha256`,
pinned 1-D references, and tolerances without rerunning `Nx = 129` simulations.

# Parameters
- `path::String`: Path to `ice_hydration_suite.toml`.
- `check_doc_sync::Bool`: Whether to check synchronization with `docs/src/validation/ice_hydration.md`.

# Returns
- `Tuple{Bool,Vector{String}}`: Pass flag and vector of validation errors.

# Raises
- `DomainError`: If `path` is empty.
"""
function check_suite_record_static(
    path::String; check_doc_sync::Bool=true
)::Tuple{Bool,Vector{String}}
    isempty(path) && throw(DomainError(path, "Record path must be non-empty"))
    isfile(path) || return (false, ["Suite record not found: $path"])
    raw = PSV._parse_record(path)
    raw isa String && return (false, [raw])
    ok_schema, errs = PSV.validate_record_dict(raw; require_doc_pages=true, check_doc_sync)
    ok_schema || return (false, errs)
    errors = String[]
    meta = raw["metadata"]
    String(meta["id"]) == SUITE_RECORD_ID ||
        push!(errors, "Record id '$(meta["id"])' is not '$SUITE_RECORD_ID'")
    sha = suite_config_sha256()
    String(meta["config_sha256"]) == sha || push!(
        errors,
        "Recorded config_sha256 ($(meta["config_sha256"])) does not match suite SHA-256 ($sha)",
    )
    MSV._check_config_summary!(errors, raw["config"], expected_suite_config_summary())
    ids = [String(m["id"]) for m in raw["metrics"]]
    ids == suite_metric_ids() ||
        push!(errors, "Recorded metric ids $ids do not match $(suite_metric_ids())")
    spec_by_id = Dict(s[1] => s for s in SUITE_METRIC_SPECS)
    for m in raw["metrics"]
        mid = String(m["id"])
        haskey(spec_by_id, mid) || continue
        _, _, exp_case, exp_nx = spec_by_id[mid]
        String(m["case"]) == exp_case ||
            push!(errors, "Metric '$mid' has case '$(m["case"])', not '$exp_case'")
        Int(m["nx"]) == exp_nx ||
            push!(errors, "Metric '$mid' has nx $(m["nx"]), not $exp_nx")
        String(m["units"]) == metric_units(mid) || push!(
            errors,
            "Metric '$mid' has units '$(m["units"])', not '$(metric_units(mid))'",
        )
        _check_recorded_limit!(errors, mid, m)
        value = Float64(m["value"])
        ref_v = Float64(m["reference"])
        pinned = suite_reference_value(mid)
        isapprox(ref_v, pinned; rtol=1.0e-12, atol=0.0) || push!(
            errors,
            "Recorded reference of '$mid' ($ref_v) differs from pinned 1-D value ($pinned)",
        )
        metric_passes(mid, value, pinned) ||
            push!(errors, "Metric '$mid' = $value fails its limit around $pinned")
    end
    return (isempty(errors), errors)
end

end # module IceHydrationValidation
