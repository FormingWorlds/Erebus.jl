"""
Compute alloy graphite-saturation carbon concentration [ppmw] in liquid Fe-Ni-S-Si metal.

$(SIGNATURES)

# Arguments
- `T::Real`: Temperature [K]
- `P::Real`: Pressure [Pa]
- `w_S::Real`: Alloy sulfur mass fraction [0.0, 1.0]

# Keyword Arguments
- `alloy_ni_wt::Real`: Alloy nickel mass fraction [0.0, 0.60] (default: 0.05)
- `w_Si::Real`: Alloy silicon mass fraction [0.0, 0.50] (default: 0.0)

# Returns
- `C_sat_ppmw::Float64`: Graphite-saturation carbon concentration in liquid metal [ppmw].

# Raises
- `DomainError`: If `T <= 0`, `P < 0`, `w_S` outside `[0, 1]`, `alloy_ni_wt` outside `[0, 0.60]`,
  `w_Si` outside `[0, 0.50]`, or any input is non-finite.

# Notes
Follows Tsuno et al. (2018, Geochim. Cosmochim. Acta 238, 477-495, Eq. 3) with optional
reduced silicon suppression from Li et al. (2016, Nat. Geosci. 9, 781-785), bounded to
`[500.0, 1.0e5]` ppmw.
"""
function compute_alloy_carbon_saturation_ppmw(
    T::Real, P::Real, w_S::Real; alloy_ni_wt::Real=0.05, w_Si::Real=0.0
)::Float64
    T_val = Float64(T)
    P_val = Float64(P)
    w_s = Float64(w_S)
    w_ni = Float64(alloy_ni_wt)
    w_si = Float64(w_Si)
    (isfinite(T_val) && T_val > 0.0) ||
        throw(DomainError(T_val, "Temperature must be positive and finite"))
    (isfinite(P_val) && P_val >= 0.0) ||
        throw(DomainError(P_val, "Pressure must be non-negative and finite"))
    (isfinite(w_s) && 0.0 <= w_s <= 1.0) ||
        throw(DomainError(w_s, "Sulfur mass fraction must be in [0, 1] and finite"))
    (isfinite(w_ni) && 0.0 <= w_ni <= 0.60) ||
        throw(DomainError(w_ni, "Alloy Ni mass fraction must be in [0, 0.60] and finite"))
    (isfinite(w_si) && 0.0 <= w_si <= 0.50) ||
        throw(DomainError(w_si, "Alloy Si mass fraction must be in [0, 0.50] and finite"))

    P_GPa = P_val * 1.0e-9
    ln_c_wtpct =
        -33.59 - 2726.0 / T_val - 38.7 * P_GPa / T_val +
        7.51 * log(max(100.0 * (1.0 - w_s), 0.1)) +
        0.48 * log(max(100.0 * (1.0 - w_ni), 0.1)) +
        5.5 * log(max(1.0 - w_si, 0.01))
    return clamp(1.0e4 * exp(ln_c_wtpct), 500.0, 1.0e5)
end

"""
Compute alloy nitrogen solubility ceiling [ppmw] in liquid Fe-S metal.

$(SIGNATURES)

# Arguments
- `T::Real`: Temperature [K]
- `P::Real`: Pressure [Pa]
- `w_S::Real`: Alloy sulfur mass fraction [0.0, 1.0]

# Returns
- `N_sat_ppmw::Float64`: Nitrogen solubility ceiling in liquid metal [ppmw].

# Raises
- `DomainError`: If `T <= 0`, `P < 0`, `w_S` outside `[0, 1]`, or any input is non-finite.

# Notes
Follows Speelmanns et al. (2018, Geophys. Res. Lett. 45, 7434-7443, Eq. 7) coupled with
high-sulfur suppression from Grewal et al. (2019a, Sci. Adv. 5, eaau3669), bounded to
`[500.0, 2.0e5]` ppmw.
"""
function compute_alloy_nitrogen_saturation_ppmw(T::Real, P::Real, w_S::Real)::Float64
    T_val = Float64(T)
    P_val = Float64(P)
    w_s = Float64(w_S)
    (isfinite(T_val) && T_val > 0.0) ||
        throw(DomainError(T_val, "Temperature must be positive and finite"))
    (isfinite(P_val) && P_val >= 0.0) ||
        throw(DomainError(P_val, "Pressure must be non-negative and finite"))
    (isfinite(w_s) && 0.0 <= w_s <= 1.0) ||
        throw(DomainError(w_s, "Sulfur mass fraction must be in [0, 1] and finite"))

    P_GPa = max(P_val * 1.0e-9, 1.0e-3)
    T_celsius = clamp(T_val - 273.15, 600.0, 5000.0)
    c_n_wtpct =
        (1.23 * P_GPa^0.88 + exp(1120.0 / T_celsius - 2.2)) * max(1.0 - w_s, 0.01)^1.5
    return clamp(1.0e4 * c_n_wtpct, 500.0, 2.0e5)
end

"""
Convert silicate melt water mass percentage [wt%] to molar fraction on an oxide basis.

# Arguments
- `w_H2O_wtpct::Float64`: Dissolved water concentration in silicate melt [wt%].

# Returns
- `X_H2O_sil::Float64`: Silicate melt water mole fraction [-].
"""
@inline function _silicate_water_mole_fraction(w_H2O_wtpct::Float64)::Float64
    w_clamped = clamp(w_H2O_wtpct, 0.0, 100.0)
    n_h2o = w_clamped / (M_H2O * 1000.0)
    n_sil = max(100.0 - w_clamped, 1.0e-6) / (M_SILICATE_MEAN * 1000.0)
    return n_h2o / (n_h2o + n_sil)
end

"""
Compute closed multicomponent Fe-Ni-S-C-Si alloy fractions and equilibrium silicate FeO.

The alloy holds no oxygen, so its mole fraction `x_O` is 0.

# Arguments
- `T_val::Float64`: Temperature [K]
- `ΔIW_val::Float64`: Oxygen fugacity relative to Iron-Wustite [log10 units]
- `w_S::Float64`: Alloy sulfur mass fraction [0, 1]
- `w_Ni::Float64`: Alloy nickel mass fraction [0, 0.60]
- `w_C::Float64`: Alloy carbon mass fraction [0, 0.20]

# Returns
- NamedTuple of closed mass fractions, mole fractions, mean alloy molar mass [kg/mol],
  and equilibrium silicate `X_FeO_mol` and `X_FeO_wtpct`.
"""
@inline function _alloy_equilibrium_composition(
    T_val::Float64, ΔIW_val::Float64, w_S::Float64, w_Ni::Float64, w_C::Float64
)
    log10_x_si0 = log10(0.45) + 1.30 - 13500.0 / T_val - ΔIW_val
    x_si0 = log10_x_si0 > -12.0 ? clamp(10.0^log10_x_si0, 0.0, 0.25) : 0.0
    w_si0 = (x_si0 * M_Si) / (x_si0 * M_Si + (1.0 - x_si0) * M_Fe)

    w_s_eff = clamp(w_S, 0.0, 0.99)
    budget_other = max(0.0, 0.99 - w_s_eff)
    sum_other = w_Ni + w_C + w_si0
    scale_other =
        (sum_other > budget_other && sum_other > 0.0) ? budget_other / sum_other : 1.0
    w_ni_eff = w_Ni * scale_other
    w_c_eff = w_C * scale_other
    w_si_eff = w_si0 * scale_other
    w_fe_eff = max(0.01, 1.0 - w_s_eff - w_ni_eff - w_c_eff - w_si_eff)

    n_fe = w_fe_eff / M_Fe
    n_ni = w_ni_eff / M_Ni
    n_s = w_s_eff / M_S
    n_c = w_c_eff / M_C
    n_si = w_si_eff / M_Si
    n_tot = n_fe + n_ni + n_s + n_c + n_si

    x_Fe = n_fe / n_tot
    x_Ni = n_ni / n_tot
    x_S = n_s / n_tot
    x_C = n_c / n_tot
    x_Si = n_si / n_tot
    M_alloy = 1.0 / n_tot

    X_FeO_mol = clamp((x_Fe / 1.5) * 10.0^(0.5 * clamp(ΔIW_val, -20.0, 10.0)), 1.0e-6, 0.45)
    X_FeO_wtpct =
        (100.0 * X_FeO_mol * M_FeO) /
        (X_FeO_mol * M_FeO + (1.0 - X_FeO_mol) * M_SILICATE_MEAN)

    return (;
        w_Fe=w_fe_eff,
        w_Ni=w_ni_eff,
        w_S=w_s_eff,
        w_C=w_c_eff,
        w_Si=w_si_eff,
        x_Fe,
        x_Ni,
        x_S,
        x_C,
        x_Si,
        x_O=0.0,
        M_alloy,
        X_FeO_mol,
        X_FeO_wtpct,
    )
end

"""
Evaluate log10(D_C) for calibrated carbon metal-silicate partition models.

# Arguments
- `mod::Symbol`: Carbon model (`:li2016`, `:chi2014`, `:blanchard2022`)
- `T_val::Float64`: Temperature [K]
- `P_val::Float64`: Pressure [Pa]
- `ΔIW_val::Float64`: Oxygen fugacity relative to Iron-Wustite [log10 units]
- `nbot::Float64`: Silicate melt NBO/T [-]
- `w_H2O::Float64`: Silicate melt water content [wt%]
- `non_henrian::Bool`: Apply Grewal et al. (2021) C-undersaturated activity correction
- `comp`: Closed alloy and silicate composition NamedTuple

# Returns
- `log10_D_C::Float64`: Base-10 logarithm of carbon partition coefficient [-].
"""
function _compute_log10_D_carbon(
    mod::Symbol,
    T_val::Float64,
    P_val::Float64,
    ΔIW_val::Float64,
    nbot::Float64,
    w_H2O::Float64,
    non_henrian::Bool,
    comp,
)::Float64
    P_GPa = P_val * 1.0e-9
    delta_s = -(0.0050 / log(10.0)) * (100.0 * comp.w_S)^2
    log10_d0 = if mod === :li2016
        X_H2O = _silicate_water_mole_fraction(w_H2O)
        log10_ox =
            2920.0 / T_val + 115.0 * P_GPa / T_val - 0.66 * nbot - 0.15 * ΔIW_val -
            0.17 * X_H2O - 2.9 * comp.x_Ni + 2.26
        # C1 mass-action continuation above the X_H2O = 0.050 calibration bound of Eq. 4
        h2o_red =
            X_H2O <= 0.050 ? 26.9 * X_H2O : 26.9 * 0.050 * (1.0 + log(X_H2O / 0.050))
        log10_red = 0.19 * ΔIW_val - h2o_red - 2.6 * comp.x_Si + 4.0
        m = min(log10_ox, log10_red)
        m - 0.25 * log10(10.0^(-4.0 * (log10_ox - m)) + 10.0^(-4.0 * (log10_red - m)))
    elseif mod === :chi2014
        # The fit of Chi et al. (2014) used the buffer of Campbell et al. (2009), so it stays here
        log10_fo2_iw =
            (6.54106 + 0.0012324 * P_GPa) +
            (-28163.6 + 546.32 * P_GPa - 1.13412 * P_GPa^2 + 0.0019274 * P_GPa^3) / T_val
        ln_fo2 = log(10.0) * (log10_fo2_iw + ΔIW_val)
        ln_d =
            -33511.0 / T_val + 1357.0 * P_GPa / T_val - 0.596 * ln_fo2 - 1.182 * nbot +
            4.15 * log(max(1.0 - comp.x_Ni, 1.0e-6)) +
            13.38
        ln_d / log(10.0)
    elseif mod === :blanchard2022
        l2 = 0.30 + 3822.0 / T_val - 0.50 * ΔIW_val
        l4 = -1.00 + 4842.0 / T_val + 31.0 * P_GPa / T_val - 1.00 * ΔIW_val
        m = min(l2, l4)
        log10_mol = m - log10(10.0^(-(l2 - m)) + 10.0^(-(l4 - m)))
        log10_mol + log10(M_SILICATE_MEAN / comp.M_alloy)
    else
        throw(
            ArgumentError(
                "Unknown carbon partition model: $mod. Supported: :constant, :li2016, :chi2014, :blanchard2022",
            ),
        )
    end

    delta_nh = if non_henrian
        w_c_sat =
            1.0e-6 * compute_alloy_carbon_saturation_ppmw(
                T_val, P_val, comp.w_S; alloy_ni_wt=comp.w_Ni, w_Si=comp.w_Si
            )
        0.60 * log10(clamp(max(comp.w_C, 5.0e-4) / max(w_c_sat, 5.0e-4), 0.02, 1.0))
    else
        0.0
    end
    return log10_d0 + delta_s + delta_nh
end

"""
Evaluate log10(D_N) for calibrated nitrogen metal-silicate partition models.

# Arguments
- `mod::Symbol`: Nitrogen model (`:shi2022`, `:grewal2021`, `:grewal2019b`)
- `T_val::Float64`: Temperature [K]
- `P_GPa::Float64`: Pressure [GPa]
- `ΔIW_val::Float64`: Oxygen fugacity relative to Iron-Wustite [log10 units]
- `nbot::Float64`: Silicate melt NBO/T [-]
- `comp`: Closed alloy and silicate composition NamedTuple

# Returns
- `log10_D_N::Float64`: Base-10 logarithm of nitrogen partition coefficient [-].
"""
function _compute_log10_D_nitrogen(
    mod::Symbol, T_val::Float64, P_GPa::Float64, ΔIW_val::Float64, nbot::Float64, comp
)::Float64
    if mod === :shi2022
        return -0.38 +
               3370.0 / T_val +
               75.0 * P_GPa / T_val +
               0.56 * nbot +
               0.47 * ΔIW_val +
               1.97 * log10(max(1.0 - comp.x_S, 1.0e-6)) +
               5.73 * log10(max(1.0 - comp.x_C, 1.0e-6)) +
               3.88 * log10(max(1.0 - comp.x_Ni, 1.0e-6)) +
               5.52 * log10(max(1.0 - comp.x_Si, 1.0e-6))
    elseif mod === :grewal2021
        ln_100_s = log(max(100.0 * (1.0 - comp.w_S), 1.0))
        ln_100_si = log(max(100.0 * (1.0 - comp.w_Si), 1.0))
        x_c_wtpct = min(100.0 * comp.w_C, 6.5)
        ln_100_c = log(100.0 - x_c_wtpct)
        ln_d =
            7775.00 + 9325.77 / T_val + 343.55 * ln_100_s - 37.66 * ln_100_s^2 -
            0.11 * ln_100_si^2 - 3790.92 * ln_100_c +
            419.53 * ln_100_c^2 +
            0.69 * nbot +
            1.43 * log(comp.X_FeO_wtpct)
        return ln_d / log(10.0)
    elseif mod === :grewal2019b
        ln_100_s = log(max(100.0 * (1.0 - comp.w_S), 1.0))
        ln_100_si = log(max(100.0 * (1.0 - comp.w_Si), 1.0))
        ln_d =
            -1415.40 + 5816.24 / T_val + 166.14 * P_GPa / T_val + 343.44 * ln_100_s -
            38.36 * ln_100_s^2 +
            139.52 * ln_100_si +
            0.82 * nbot +
            1.13 * log(comp.X_FeO_wtpct)
        return ln_d / log(10.0)
    else
        throw(
            ArgumentError(
                "Unknown nitrogen partition model: $mod. Supported: :constant, :shi2022, :grewal2021, :grewal2019b",
            ),
        )
    end
end

"""
Evaluate log10(D_H) for calibrated hydrogen metal-silicate partition models.

# Arguments
- `mod::Symbol`: Hydrogen model (`:tagawa2021`, `:malavergne2019`, `:clesi2018`)
- `T_val::Float64`: Temperature [K]
- `P_GPa::Float64`: Pressure [GPa]
- `ΔIW_val::Float64`: Oxygen fugacity relative to Iron-Wustite [log10 units]
- `w_H2O::Float64`: Silicate melt water content [wt%]
- `comp`: Closed alloy and silicate composition NamedTuple

# Returns
- `log10_D_H::Float64`: Base-10 logarithm of hydrogen partition coefficient [-].
"""
function _compute_log10_D_hydrogen(
    mod::Symbol, T_val::Float64, P_GPa::Float64, ΔIW_val::Float64, w_H2O::Float64, comp
)::Float64
    if mod === :tagawa2021
        return 0.692 - 4590.0 / T_val + 141.0 * P_GPa / T_val - 0.25 * ΔIW_val +
               log10(M_SILICATE_MEAN / comp.M_alloy)
    elseif mod === :malavergne2019
        return -4260.0 / T_val + 180.0 * P_GPa / T_val - 0.50 * max(ΔIW_val, -2.5)
    elseif mod === :clesi2018
        log10_K_H = -1815.0 / T_val + 231.0 * P_GPa / T_val + 2.64
        log10_f_H =
            (1865.15 / T_val) * (
                -0.00116 * (100.0 * comp.w_Ni) +
                0.026 * (100.0 * comp.w_Si) +
                0.0174 * (100.0 * comp.w_S) +
                0.065 * (100.0 * comp.w_C)
            )
        w_h2o_eff = max(w_H2O, 0.05)
        X_H2O = _silicate_water_mole_fraction(w_h2o_eff)
        X_H2_molpct = 100.0 * X_H2O / (1.0 + 10.0^(0.5 * clamp(ΔIW_val + 1.5, -20.0, 20.0)))
        h_sil_ppm = w_h2o_eff * (2.0 * M_H / M_H2O) * 1.0e4
        log10_h_met_ppm = log10_K_H - log10_f_H + 0.5 * log10(max(X_H2_molpct, 1.0e-16))
        return log10_h_met_ppm - log10(h_sil_ppm)
    else
        throw(
            ArgumentError(
                "Unknown hydrogen partition model: $mod. Supported: :constant, :tagawa2021, :malavergne2019, :clesi2018",
            ),
        )
    end
end

"""
Evaluate log10(D_S) for calibrated sulfur metal-silicate partition models.

# Arguments
- `mod::Symbol`: Sulfur model (`:boujibar2014`, `:suer2017`)
- `T_val::Float64`: Temperature [K]
- `P_GPa::Float64`: Pressure [GPa]
- `comp`: Closed alloy and silicate composition NamedTuple

# Returns
- `log10_D_S::Float64`: Base-10 logarithm of sulfur partition coefficient [-].
"""
function _compute_log10_D_sulfur(mod::Symbol, T_val::Float64, P_GPa::Float64, comp)::Float64
    # Isothermal peridotite sulfide capacity (Haughton et al. 1974; Boujibar et al. 2014 Eq. 6)
    log10_C_S = -5.498 + 3.15 * comp.X_FeO_mol
    if mod === :boujibar2014
        l_si = log10(max(1.0 - comp.w_Si, 1.0e-4))
        # Boujibar et al. (2014) Eq. 11 & Table 2; 0.03 regularizes 1 - w_Fe in pure trace-solute iron
        return 405.0 / T_val + 136.0 * P_GPa / T_val + log10(comp.X_FeO_wtpct) - log10_C_S +
               32.0 * l_si +
               181.0 * l_si^2 +
               305.0 * l_si^3 +
               30.2 * log10(max(1.0 - comp.w_C, 1.0e-4)) +
               1.13 * log10(max(1.0 - comp.w_Fe, 0.03)) +
               10.7 * log10(max(1.0 - comp.w_Ni, 1.0e-4)) - 3.72
    elseif mod === :suer2017
        # Suer et al. (2017) Eq. 7 & Table 3, a ratio of moles
        return -3.50 + 3000.0 / T_val + 33.0 * P_GPa / T_val + log10(comp.X_FeO_mol) -
               log10_C_S +
               14.0 * log10(max(1.0 - comp.x_O, 1.0e-4)) +
               log10(M_SILICATE_MEAN / comp.M_alloy)
    else
        throw(
            ArgumentError(
                "Unknown sulfur partition model: $mod. Supported: :constant, :boujibar2014, :suer2017",
            ),
        )
    end
end

"""
Compute metal-silicate partition coefficient D_i = C_metal / C_silicate for volatile species i in {:H, :C, :N, :S}.

$(SIGNATURES)

# Arguments
- `species::Symbol`: Volatile element (`:H`, `:C`, `:N`, `:S`)
- `T::Real`: Temperature [K]
- `P::Real`: Pressure [Pa]
- `ΔIW::Real`: Oxygen fugacity relative to Iron-Wustite buffer [log10 units]
- `w_S::Real`: Sulfur mass fraction in metallic alloy [0.0, 1.0]

# Keyword Arguments
- `model::Symbol`: Parameterization model (`:default`, `:constant`, or species-specific law):
  - `:C`: `:li2016` (default), `:chi2014`, `:blanchard2022`
  - `:N`: `:shi2022` (default), `:grewal2021`, `:grewal2019b`
  - `:H`: `:tagawa2021` (default), `:malavergne2019`, `:clesi2018`
  - `:S`: `:boujibar2014` (default), `:suer2017`
- `D_const::Real`: Fixed partition coefficient for `model = :constant` (default: 1.0)
- `D_min::Real`: Numerical lower floor (default: 1.0e-4)
- `D_max::Real`: Numerical upper ceiling (default: 1.0e5)
- `silicate_nbot::Real`: Silicate melt NBO/T polymerization index [0, 4] (default: 2.2)
- `alloy_ni_wt::Real`: Metallic alloy Ni mass fraction [0, 0.60] (default: 0.05)
- `w_C::Real`: Metallic alloy dissolved carbon mass fraction [0, 0.20] (default: 0.005)
- `w_H2O_wtpct::Real`: Silicate melt dissolved water content [0, 100] wt% (default: 0.0)
- `non_henrian_carbon::Bool`: Apply Grewal et al. (2021) C-undersaturated factor (default: false)

# Returns
- `D_val::Float64`: Metal-silicate mass partition coefficient [-].

# Raises
- `DomainError`: If `T <= 0.0`, `P < 0.0`, `w_S` outside `[0, 1]`, `silicate_nbot` outside `[0, 4]`,
  `alloy_ni_wt` outside `[0, 0.60]`, `w_C` outside `[0, 0.20]`, `w_H2O_wtpct` outside `[0, 100]`,
  or any input is non-finite.
- `ArgumentError`: If `species` or `model` is unsupported.
"""
function compute_metal_silicate_partition_coefficient(
    species::Symbol,
    T::Real,
    P::Real,
    ΔIW::Real,
    w_S::Real;
    model::Symbol=:default,
    D_const::Real=1.0,
    D_min::Real=1.0e-4,
    D_max::Real=1.0e5,
    silicate_nbot::Real=2.2,
    alloy_ni_wt::Real=0.05,
    w_C::Real=0.005,
    w_H2O_wtpct::Real=0.0,
    non_henrian_carbon::Bool=false,
)::Float64
    T_val = Float64(T)
    P_val = Float64(P)
    ΔIW_val = Float64(ΔIW)
    w_val = Float64(w_S)
    D_c = Float64(D_const)
    d_min = Float64(D_min)
    d_max = Float64(D_max)
    nbot_val = Float64(silicate_nbot)
    w_ni_val = Float64(alloy_ni_wt)
    w_c_val = Float64(w_C)
    w_h2o_val = Float64(w_H2O_wtpct)

    (isfinite(T_val) && T_val > 0.0) ||
        throw(DomainError(T_val, "Temperature must be positive and finite"))
    (isfinite(P_val) && P_val >= 0.0) ||
        throw(DomainError(P_val, "Pressure must be non-negative and finite"))
    isfinite(ΔIW_val) || throw(DomainError(ΔIW_val, "Oxygen fugacity ΔIW must be finite"))
    (isfinite(w_val) && 0.0 <= w_val <= 1.0) ||
        throw(DomainError(w_val, "Sulfur mass fraction must be in [0, 1] and finite"))
    (isfinite(d_min) && d_min > 0.0) ||
        throw(DomainError(d_min, "D_min must be positive and finite"))
    (isfinite(d_max) && d_max >= d_min) ||
        throw(DomainError(d_max, "D_max must be >= D_min and finite"))
    (isfinite(nbot_val) && 0.0 <= nbot_val <= 4.0) ||
        throw(DomainError(nbot_val, "silicate_nbot must be in [0, 4] and finite"))
    (isfinite(w_ni_val) && 0.0 <= w_ni_val <= 0.60) ||
        throw(DomainError(w_ni_val, "alloy_ni_wt must be in [0, 0.60] and finite"))
    (isfinite(w_c_val) && 0.0 <= w_c_val <= 0.20) ||
        throw(DomainError(w_c_val, "w_C must be in [0, 0.20] and finite"))
    (isfinite(w_h2o_val) && 0.0 <= w_h2o_val <= 100.0) ||
        throw(DomainError(w_h2o_val, "w_H2O_wtpct must be in [0, 100] and finite"))

    if species !== :H && species !== :C && species !== :N && species !== :S
        throw(
            ArgumentError("Unknown volatile species: $species. Supported: :H, :C, :N, :S")
        )
    end

    mod = if model === :default
        if species === :C
            :li2016
        else
            (species === :N ? :shi2022 : (species === :H ? :tagawa2021 : :boujibar2014))
        end
    else
        model
    end

    if mod === :constant
        return clamp(D_c, d_min, d_max)
    end

    comp = _alloy_equilibrium_composition(T_val, ΔIW_val, w_val, w_ni_val, w_c_val)
    P_GPa = P_val * 1.0e-9

    log10_D = if species === :C
        _compute_log10_D_carbon(
            mod, T_val, P_val, ΔIW_val, nbot_val, w_h2o_val, non_henrian_carbon, comp
        )
    elseif species === :N
        _compute_log10_D_nitrogen(mod, T_val, P_GPa, ΔIW_val, nbot_val, comp)
    elseif species === :H
        _compute_log10_D_hydrogen(mod, T_val, P_GPa, ΔIW_val, w_h2o_val, comp)
    else
        _compute_log10_D_sulfur(mod, T_val, P_GPa, comp)
    end

    return clamp(10.0^clamp(log10_D, -30.0, 30.0), d_min, d_max)
end

"""
Evaluate a single-species partition coefficient from `cfg::MetalPartitionConfig`.

# Arguments
- `species::Symbol`: Volatile element (`:H`, `:C`, `:N`, `:S`)
- `T::Real`: Temperature [K]
- `P::Real`: Pressure [Pa]
- `ΔIW::Real`: Oxygen fugacity relative to Iron-Wustite [log10 units]
- `w_S::Real`: Alloy sulfur mass fraction [0, 1]
- `cfg::MetalPartitionConfig`: Metal partition configuration

# Keyword Arguments
- `w_C::Real`: Alloy carbon mass fraction [0, 0.20] (default: 0.005)
- `w_H2O_wtpct::Real`: Silicate melt dissolved water content [0, 100] wt% (default: 0.0)

# Returns
- `D_val::Float64`: Metal-silicate mass partition coefficient [-].
"""
@inline function _species_partition_from_config(
    species::Symbol,
    T::Real,
    P::Real,
    ΔIW::Real,
    w_S::Real,
    cfg::MetalPartitionConfig;
    w_C::Real=0.005,
    w_H2O_wtpct::Real=0.0,
)::Float64
    mod, d_const = if species === :H
        (cfg.model_hydrogen, cfg.D_H_const)
    elseif species === :C
        (cfg.model_carbon, cfg.D_C_const)
    elseif species === :N
        (cfg.model_nitrogen, cfg.D_N_const)
    else
        (cfg.model_sulfur, cfg.D_S_const)
    end
    return compute_metal_silicate_partition_coefficient(
        species,
        T,
        P,
        ΔIW,
        w_S;
        model=mod,
        D_const=d_const,
        D_min=cfg.D_min,
        D_max=cfg.D_max,
        silicate_nbot=cfg.silicate_nbot,
        alloy_ni_wt=cfg.alloy_ni_wt,
        w_C=w_C,
        w_H2O_wtpct=w_H2O_wtpct,
        non_henrian_carbon=(species === :C && cfg.non_henrian_carbon),
    )
end

"""
Compute metal-silicate partition coefficients for H, C, N, and S in a single call.

$(SIGNATURES)

# Arguments
- `T::Real`: Temperature [K]
- `P::Real`: Pressure [Pa]
- `ΔIW::Real`: Oxygen fugacity relative to Iron-Wustite buffer [log10 units]
- `w_S::Real`: Sulfur mass fraction in metallic alloy [0.0, 1.0]
- `cfg::MetalPartitionConfig`: Metal partition configuration

# Keyword Arguments
- `w_C::Real`: Alloy dissolved carbon mass fraction [0, 0.20] (default: 0.005)
- `w_H2O_wtpct::Real`: Silicate melt dissolved water content [0, 100] wt% (default: 0.0)

# Returns
- NamedTuple `(; D_H, D_C, D_N, D_S)`: Partition coefficients [-].
"""
function compute_metal_silicate_partition_coefficients(
    T::Real,
    P::Real,
    ΔIW::Real,
    w_S::Real,
    cfg::MetalPartitionConfig;
    w_C::Real=0.005,
    w_H2O_wtpct::Real=0.0,
)
    D_H = _species_partition_from_config(
        :H, T, P, ΔIW, w_S, cfg; w_C=w_C, w_H2O_wtpct=w_H2O_wtpct
    )
    D_C = _species_partition_from_config(
        :C, T, P, ΔIW, w_S, cfg; w_C=w_C, w_H2O_wtpct=w_H2O_wtpct
    )
    D_N = _species_partition_from_config(
        :N, T, P, ΔIW, w_S, cfg; w_C=w_C, w_H2O_wtpct=w_H2O_wtpct
    )
    D_S = _species_partition_from_config(
        :S, T, P, ΔIW, w_S, cfg; w_C=w_C, w_H2O_wtpct=w_H2O_wtpct
    )
    return (; D_H, D_C, D_N, D_S)
end

const METAL_SILICATE_CAP_WARNING_COUNTER = Threads.Atomic{Int}(0)

"""
    get_metal_silicate_cap_warning_count()

Get cumulative counter of metal-silicate simultaneous ceiling warnings in telemetry.

# Returns
- `Int`: Cumulative warning count.
"""
function get_metal_silicate_cap_warning_count()::Int
    return METAL_SILICATE_CAP_WARNING_COUNTER[]
end

"""
    reset_metal_silicate_cap_warning_count!()

Reset the metal-silicate simultaneous ceiling warning counter to zero.

# Returns
- `Int`: Warning count prior to reset.
"""
function reset_metal_silicate_cap_warning_count!()::Int
    return Threads.atomic_xchg!(METAL_SILICATE_CAP_WARNING_COUNTER, 0)
end

"""
Solve equilibrium silicate-bulk and metal volatile targets under phase saturation ceilings.

# Arguments
- `c_sil_b::Float64`: Initial bulk silicate concentration [ppmw]
- `c_met_0::Float64`: Initial metal concentration [ppmw]
- `d_val::Float64`: Metal-silicate partition coefficient [-]
- `c_sil_max::Float64`: Silicate melt saturation ceiling [ppmw]
- `c_met_max::Float64`: Metal alloy saturation ceiling [ppmw]
- `m_sil::Float64`: Silicate mass per unit marker volume [kg/m^3]
- `m_met::Float64`: Metal mass per unit marker volume [kg/m^3]
- `F_melt_val::Float64`: Silicate melt fraction [0, 1]

# Returns
- `(C_sil_eq, C_met_eq, dual_bind)::Tuple{Float64,Float64,Bool}`: Equilibrium targets and dual-cap flag.
"""
@inline function _solve_single_species_target(
    c_sil_b::Float64,
    c_met_0::Float64,
    d_val::Float64,
    c_sil_max::Float64,
    c_met_max::Float64,
    m_sil::Float64,
    m_met::Float64,
    F_melt_val::Float64,
)::Tuple{Float64,Float64,Bool}
    M_tot = m_sil * c_sil_b + m_met * c_met_0
    F_melt_eff = max(F_melt_val, 1.0e-4)
    denom = m_sil * F_melt_eff + m_met * d_val
    if denom <= 0.0
        return c_sil_b, c_met_0, false
    end

    C_sil_melt_eq = M_tot / denom
    C_met_eq = d_val * C_sil_melt_eq
    M_sil_max = m_sil * (F_melt_val * c_sil_max)
    M_met_max = m_met * c_met_max
    dual_bind = false

    if M_tot > M_sil_max + M_met_max
        C_met_eq = c_met_max
        dual_bind = true
    elseif C_met_eq > c_met_max
        C_met_eq = c_met_max
    elseif C_sil_melt_eq > c_sil_max
        M_met_eq = M_tot - M_sil_max
        C_met_eq = max(0.0, M_met_eq / m_met)
    end
    C_sil_eq = max(0.0, (M_tot - m_met * C_met_eq) / m_sil)
    return C_sil_eq, C_met_eq, dual_bind
end

"""
Apply kinetic equilibration fraction toward target metal concentration with mirrored mass update.

# Arguments
- `c_sil_b::Float64`: Initial bulk silicate concentration [ppmw]
- `c_met_0::Float64`: Initial metal concentration [ppmw]
- `c_met_eq::Float64`: Equilibrium metal concentration target [ppmw]
- `alpha_eq::Float64`: Kinetic equilibration fraction [0, 1]
- `m_sil::Float64`: Silicate mass per unit marker volume [kg/m^3]
- `m_met::Float64`: Metal mass per unit marker volume [kg/m^3]

# Returns
- `(new_sil, new_met)::Tuple{Float64,Float64}`: Updated silicate and metal concentrations [ppmw].
"""
@inline function _apply_partition_step(
    c_sil_b::Float64,
    c_met_0::Float64,
    c_met_eq::Float64,
    alpha_eq::Float64,
    m_sil::Float64,
    m_met::Float64,
)::Tuple{Float64,Float64}
    dC_met = alpha_eq * (c_met_eq - c_met_0)
    dC_sil = -dC_met * (m_met / m_sil)
    if c_met_0 + dC_met < 0.0
        dC_met = -c_met_0
        dC_sil = -dC_met * (m_met / m_sil)
    elseif c_sil_b + dC_sil < 0.0
        dC_sil = -c_sil_b
        dC_met = -dC_sil * (m_sil / m_met)
    end
    return max(0.0, c_sil_b + dC_sil), max(0.0, c_met_0 + dC_met)
end

"""
Advance one coupled volatile iterate with bracketed secant interpolation or monotone extrapolation.

# Arguments
- `prev::Float64`: Current species iterate [ppmw]
- `target::Float64`: Undamped equilibrium target at `prev` [ppmw]
- `old_x::Float64`: Previous species iterate [ppmw]
- `old_r::Float64`: Previous fixed-point residual `target_old - old_x` [ppmw]
- `iter::Int`: Outer coupled iteration index
- `hi::Float64`: Upper saturation bound [ppmw]

# Returns
- `(next_x, res)::Tuple{Float64,Float64}`: Next species iterate and current residual [ppmw].
"""
@inline function _secant_coupled_step(
    prev::Float64, target::Float64, old_x::Float64, old_r::Float64, iter::Int, hi::Float64
)::Tuple{Float64,Float64}
    r = target - prev
    iter == 1 && return clamp(target, 0.0, hi), r
    dr = r - old_r
    dx = prev - old_x
    if iter >= 3 && abs(dr) > 1.0e-15 * max(abs(r), 1.0) && abs(dx) > 0.0
        cand = prev - r * (dx / dr)
        if old_r * r < 0.0
            lo_b, hi_b = min(prev, old_x), max(prev, old_x)
            if lo_b <= cand <= hi_b
                return clamp(cand, 0.0, hi), r
            end
            return clamp(0.5 * (prev + old_x), 0.0, hi), r
        else
            lo_b = r >= 0.0 ? prev : max(0.0, prev + 30.0 * r)
            hi_b = r >= 0.0 ? min(hi, prev + 30.0 * r) : prev
            if lo_b <= cand <= hi_b
                return cand, r
            end
        end
    end
    damp = (old_r * r < 0.0) ? 0.5 : (iter > 12 ? 0.65 : 1.0)
    return clamp(prev + damp * r, 0.0, hi), r
end

"""
Solve coupled S, H, C, and N equilibrium metal targets and dual-ceiling flags.

# Arguments
- `T_m::Float64`: Temperature [K]
- `P_m::Float64`: Pressure [Pa]
- `ΔIW_m::Float64`: Oxygen fugacity relative to Iron-Wustite [log10 units]
- `F_melt_val::Float64`: Silicate melt fraction [0, 1]
- `m_sil::Float64`: Silicate mass per unit marker volume [kg/m^3]
- `m_met::Float64`: Metal mass per unit marker volume [kg/m^3]
- `sil0::NTuple{4,Float64}`: Initial bulk silicate `(S, H, C, N)` [ppmw]
- `met0::NTuple{4,Float64}`: Initial metal `(S, H, C, N)` [ppmw]
- `flags::NTuple{4,Bool}`: Active species flags `(has_S, has_H, has_C, has_N)`
- `cfg::MetalPartitionConfig`: Metal partition configuration

# Keyword Arguments
- `_max_iter::Int`: Maximum coupled iterations for `(S, H, C)` (default: 80)

# Returns
- `(targets, duals, converged)`: Converged `(c_met_S_eq, c_met_H_eq, c_met_C_eq, c_met_N_eq)`,
  dual-cap flags, and convergence indicator `Bool`.
"""
function _solve_coupled_volatile_targets(
    T_m::Float64,
    P_m::Float64,
    ΔIW_m::Float64,
    F_melt_val::Float64,
    m_sil::Float64,
    m_met::Float64,
    sil0::NTuple{4,Float64},
    met0::NTuple{4,Float64},
    flags::NTuple{4,Bool},
    cfg::MetalPartitionConfig;
    _max_iter::Int=80,
)
    c_sil_S0, c_sil_H0, c_sil_C0, c_sil_N0 = sil0
    c_met_S0, c_met_H0, c_met_C0, c_met_N0 = met0
    has_S, has_H, has_C, has_N = flags
    F_melt_eff = max(F_melt_val, 1.0e-4)
    f_H = (2.0 * M_H / M_H2O) * 1.0e4
    P_GPa = P_m * 1.0e-9
    nbot = cfg.silicate_nbot
    w_ni = cfg.alloy_ni_wt
    dmin, dmax = cfg.D_min, cfg.D_max

    w_S_cand = clamp(c_met_S0 * 1.0e-6, 0.0, 0.365)
    w_C_cand = clamp(c_met_C0 * 1.0e-6, 0.0, 0.20)
    w_H2O_cand = clamp((c_sil_H0 / f_H) / F_melt_eff, 0.0, 100.0)

    c_met_S_eq, c_met_H_eq, c_met_C_eq, c_met_N_eq = met0
    dual_S, dual_H, dual_C, dual_N = false, false, false, false

    all_const =
        cfg.model_carbon === :constant &&
        cfg.model_nitrogen === :constant &&
        cfg.model_hydrogen === :constant &&
        cfg.model_sulfur === :constant &&
        !cfg.dynamic_saturation_caps
    max_iter = all_const ? 1 : max(1, _max_iter)
    converged = all_const || !(has_S || has_H || has_C)

    old_S, res_S_old = c_met_S_eq, 0.0
    old_H, res_H_old = c_met_H_eq, 0.0
    old_C, res_C_old = c_met_C_eq, 0.0

    for iter in 1:max_iter
        prev_S, prev_H, prev_C = c_met_S_eq, c_met_H_eq, c_met_C_eq
        res_S, res_H, res_C = 0.0, 0.0, 0.0

        if has_S
            comp_s = _alloy_equilibrium_composition(T_m, ΔIW_m, w_S_cand, w_ni, w_C_cand)
            D_S = if cfg.model_sulfur === :constant
                clamp(cfg.D_S_const, dmin, dmax)
            else
                l_s = _compute_log10_D_sulfur(cfg.model_sulfur, T_m, P_GPa, comp_s)
                clamp(10.0^clamp(l_s, -30.0, 30.0), dmin, dmax)
            end
            _, target_S, dual_S = _solve_single_species_target(
                c_sil_S0, c_met_S0, D_S, 1.0e6, 3.65e5, m_sil, m_met, F_melt_val
            )
            res_S = abs(target_S - prev_S) / max(abs(target_S), 1.0e-6)
            c_met_S_eq, rS = _secant_coupled_step(
                prev_S, target_S, old_S, res_S_old, iter, 3.65e5
            )
            old_S, res_S_old = prev_S, rS
            w_S_cand = clamp(c_met_S_eq * 1.0e-6, 0.0, 0.365)
        end

        comp_hc = _alloy_equilibrium_composition(T_m, ΔIW_m, w_S_cand, w_ni, w_C_cand)

        if has_H
            D_H = if cfg.model_hydrogen === :constant
                clamp(cfg.D_H_const, dmin, dmax)
            else
                l_h = _compute_log10_D_hydrogen(
                    cfg.model_hydrogen, T_m, P_GPa, ΔIW_m, w_H2O_cand, comp_hc
                )
                clamp(10.0^clamp(l_h, -30.0, 30.0), dmin, dmax)
            end
            _, target_H, dual_H = _solve_single_species_target(
                c_sil_H0,
                c_met_H0,
                D_H,
                100.0 * f_H,
                METAL_LIMITS_PPM.H,
                m_sil,
                m_met,
                F_melt_val,
            )
            res_H = abs(target_H - prev_H) / max(abs(target_H), 1.0e-6)
            c_met_H_eq, rH = _secant_coupled_step(
                prev_H, target_H, old_H, res_H_old, iter, METAL_LIMITS_PPM.H
            )
            old_H, res_H_old = prev_H, rH
            sil_H_damped = max(
                0.0, (m_sil * c_sil_H0 + m_met * (c_met_H0 - c_met_H_eq)) / m_sil
            )
            w_H2O_cand = clamp((sil_H_damped / f_H) / F_melt_eff, 0.0, 100.0)
        end

        if has_C
            D_C = if cfg.model_carbon === :constant
                clamp(cfg.D_C_const, dmin, dmax)
            else
                l_c = _compute_log10_D_carbon(
                    cfg.model_carbon,
                    T_m,
                    P_m,
                    ΔIW_m,
                    nbot,
                    w_H2O_cand,
                    cfg.non_henrian_carbon,
                    comp_hc,
                )
                clamp(10.0^clamp(l_c, -30.0, 30.0), dmin, dmax)
            end
            c_cap = if cfg.dynamic_saturation_caps
                compute_alloy_carbon_saturation_ppmw(
                    T_m, P_m, w_S_cand; alloy_ni_wt=w_ni, w_Si=comp_hc.w_Si
                )
            else
                METAL_LIMITS_PPM.C
            end
            _, target_C, dual_C = _solve_single_species_target(
                c_sil_C0, c_met_C0, D_C, 1.0e6, c_cap, m_sil, m_met, F_melt_val
            )
            res_C = abs(target_C - prev_C) / max(abs(target_C), 1.0e-6)
            c_met_C_eq, rC = _secant_coupled_step(
                prev_C, target_C, old_C, res_C_old, iter, 1.0e5
            )
            old_C, res_C_old = prev_C, rC
            w_C_cand = clamp(c_met_C_eq * 1.0e-6, 0.0, 0.20)
        end

        if iter > 1
            err_S = abs(c_met_S_eq - prev_S) / max(abs(c_met_S_eq), 1.0e-6)
            err_H = abs(c_met_H_eq - prev_H) / max(abs(c_met_H_eq), 1.0e-6)
            err_C = abs(c_met_C_eq - prev_C) / max(abs(c_met_C_eq), 1.0e-6)
            if max(err_S, err_H, err_C, res_S, res_H, res_C) < 1.0e-13
                converged = true
                break
            end
        end
    end

    # Evaluate dual-ceiling flags and downstream nitrogen target at final alloy state
    comp_fin = _alloy_equilibrium_composition(T_m, ΔIW_m, w_S_cand, w_ni, w_C_cand)
    if has_S
        D_S_fin = if cfg.model_sulfur === :constant
            clamp(cfg.D_S_const, dmin, dmax)
        else
            clamp(
                10.0^clamp(
                    _compute_log10_D_sulfur(cfg.model_sulfur, T_m, P_GPa, comp_fin),
                    -30.0,
                    30.0,
                ),
                dmin,
                dmax,
            )
        end
        _, _, dual_S = _solve_single_species_target(
            c_sil_S0, c_met_S0, D_S_fin, 1.0e6, 3.65e5, m_sil, m_met, F_melt_val
        )
    end
    if has_H
        D_H_fin = if cfg.model_hydrogen === :constant
            clamp(cfg.D_H_const, dmin, dmax)
        else
            clamp(
                10.0^clamp(
                    _compute_log10_D_hydrogen(
                        cfg.model_hydrogen, T_m, P_GPa, ΔIW_m, w_H2O_cand, comp_fin
                    ),
                    -30.0,
                    30.0,
                ),
                dmin,
                dmax,
            )
        end
        _, _, dual_H = _solve_single_species_target(
            c_sil_H0,
            c_met_H0,
            D_H_fin,
            100.0 * f_H,
            METAL_LIMITS_PPM.H,
            m_sil,
            m_met,
            F_melt_val,
        )
    end
    if has_C
        D_C_fin = if cfg.model_carbon === :constant
            clamp(cfg.D_C_const, dmin, dmax)
        else
            clamp(
                10.0^clamp(
                    _compute_log10_D_carbon(
                        cfg.model_carbon,
                        T_m,
                        P_m,
                        ΔIW_m,
                        nbot,
                        w_H2O_cand,
                        cfg.non_henrian_carbon,
                        comp_fin,
                    ),
                    -30.0,
                    30.0,
                ),
                dmin,
                dmax,
            )
        end
        c_cap_fin = if cfg.dynamic_saturation_caps
            compute_alloy_carbon_saturation_ppmw(
                T_m, P_m, w_S_cand; alloy_ni_wt=w_ni, w_Si=comp_fin.w_Si
            )
        else
            METAL_LIMITS_PPM.C
        end
        _, _, dual_C = _solve_single_species_target(
            c_sil_C0, c_met_C0, D_C_fin, 1.0e6, c_cap_fin, m_sil, m_met, F_melt_val
        )
    end
    if has_N
        D_N_fin = if cfg.model_nitrogen === :constant
            clamp(cfg.D_N_const, dmin, dmax)
        else
            clamp(
                10.0^clamp(
                    _compute_log10_D_nitrogen(
                        cfg.model_nitrogen, T_m, P_GPa, ΔIW_m, nbot, comp_fin
                    ),
                    -30.0,
                    30.0,
                ),
                dmin,
                dmax,
            )
        end
        n_cap = if cfg.dynamic_saturation_caps
            compute_alloy_nitrogen_saturation_ppmw(T_m, P_m, w_S_cand)
        else
            METAL_LIMITS_PPM.N
        end
        _, c_met_N_eq, dual_N = _solve_single_species_target(
            c_sil_N0, c_met_N0, D_N_fin, 1.0e6, n_cap, m_sil, m_met, F_melt_val
        )
    end

    return (c_met_S_eq, c_met_H_eq, c_met_C_eq, c_met_N_eq),
    (dual_S, dual_H, dual_C, dual_N),
    converged
end

"""
Equilibrate volatile concentrations between molten metallic iron and silicate melt on marker m.

Conserves total elemental mass of H, C, N, and S across the two interacting reservoirs:
    M_i = m_sil * C_i_sil + m_met * C_i_met = const

Partitioning operates in the silicate melt frame (`C_sil_melt = C_sil_bulk / F_melt`) and solves
simultaneous coupled equilibrium targets across S, H, C, and N before applying kinetic relaxation.
Applies silicate melt ceilings (`1.0e6` ppmw for C, N, S; `100` wt% for H2O) and dynamic alloy
saturation ceilings (Tsuno et al., 2018 for C; Speelmanns et al., 2018 for N; `3.65e5` ppmw for S;
`1.0e4` ppmw for H) or fixed caps (`7.0e4` ppmw C, `4.0e4` ppmw N) when `cfg.dynamic_saturation_caps = false`.

$(SIGNATURES)

# Arguments
- `m::Integer`: Marker index
- `F_fe::Real`: Metal melt fraction [0, 1]
- `F_melt::Real`: Silicate melt fraction [0, 1]
- `T_val::Real`: Temperature [K]
- `P_val::Real`: Pressure [Pa]
- `ΔIW::Real`: Oxygen fugacity relative to Iron-Wustite buffer [log10 units]
- `Xfe_bulk::AbstractVector{Float64}`: Marker bulk metal volume fraction [0, 1]
- `Xfem::AbstractVector{Float64}`: Marker molten metal volume fraction [0, 1]
- `XH2Om::AbstractVector{Float64}`: Marker silicate water concentration array [wt%]
- `XCm::Union{Nothing,AbstractVector{Float64}}`: Marker silicate carbon concentration array [ppmw]
- `XNm::Union{Nothing,AbstractVector{Float64}}`: Marker silicate nitrogen concentration array [ppmw]
- `XSm::Union{Nothing,AbstractVector{Float64}}`: Marker silicate sulfur concentration array [ppmw]
- `Xfe_H_m::Union{Nothing,AbstractVector{Float64}}`: Marker metal hydrogen concentration array [ppmw]
- `Xfe_C_m::Union{Nothing,AbstractVector{Float64}}`: Marker metal carbon concentration array [ppmw]
- `Xfe_N_m::Union{Nothing,AbstractVector{Float64}}`: Marker metal nitrogen concentration array [ppmw]
- `Xfe_S_m::Union{Nothing,AbstractVector{Float64}}`: Marker metal sulfur concentration array [ppmw]
- `cfg::MetalPartitionConfig`: Partition configuration

# Keyword Arguments
- `rho_silicate::Real`: Silicate reference density [kg/m^3] (default: 3000.0)
- `rho_metal::Real`: Liquid metal reference density [kg/m^3] (default: 7000.0)
- `S_melt_ppm`: Sulfur of the molten metal, which limits its N and C [ppmw], or `nothing` for the
  sulfur of all metal, `Xfe_S_m`
- `equilibration_fraction::Real`: Kinetic equilibration factor in [0, 1] (default: cfg.equilibration_rate)

# Raises
- `DomainError`: If `T_val <= 0`, `P_val < 0`, `F_fe` or `F_melt` outside `[0, 1]`, or inputs are non-finite.
"""
function equilibrate_metal_silicate_volatiles!(
    m::Integer,
    F_fe::Real,
    F_melt::Real,
    T_val::Real,
    P_val::Real,
    ΔIW::Real,
    Xfe_bulk::AbstractVector{Float64},
    Xfem::AbstractVector{Float64},
    XH2Om::AbstractVector{Float64},
    XCm::Union{Nothing,AbstractVector{Float64}},
    XNm::Union{Nothing,AbstractVector{Float64}},
    XSm::Union{Nothing,AbstractVector{Float64}},
    Xfe_H_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_C_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_N_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_S_m::Union{Nothing,AbstractVector{Float64}},
    cfg::MetalPartitionConfig;
    rho_silicate::Real=3000.0,
    rho_metal::Real=7000.0,
    S_melt_ppm::Union{Nothing,Real}=nothing,
    equilibration_fraction::Real=cfg.equilibration_rate,
)
    (isfinite(T_val) && T_val > 0.0) ||
        throw(DomainError(T_val, "Temperature must be positive and finite"))
    (isfinite(P_val) && P_val >= 0.0) ||
        throw(DomainError(P_val, "Pressure must be non-negative and finite"))
    isfinite(ΔIW) || throw(DomainError(ΔIW, "Oxygen fugacity ΔIW must be finite"))
    F_fe_val = Float64(F_fe)
    (isfinite(F_fe_val) && 0.0 <= F_fe_val <= 1.0) ||
        throw(DomainError(F_fe_val, "Metal melt fraction must be in [0, 1] and finite"))
    F_melt_val = Float64(F_melt)
    (isfinite(F_melt_val) && 0.0 <= F_melt_val <= 1.0) || throw(
        DomainError(F_melt_val, "Silicate melt fraction must be in [0, 1] and finite")
    )
    alpha_raw = Float64(equilibration_fraction)
    (isfinite(alpha_raw) && 0.0 <= alpha_raw <= 1.0) ||
        throw(DomainError(alpha_raw, "Equilibration fraction must be in [0, 1] and finite"))
    rho_sil_val = Float64(rho_silicate)
    (isfinite(rho_sil_val) && rho_sil_val > 0.0) || throw(
        DomainError(rho_sil_val, "Silicate reference density must be positive and finite"),
    )
    rho_met_val = Float64(rho_metal)
    (isfinite(rho_met_val) && rho_met_val > 0.0) || throw(
        DomainError(
            rho_met_val, "Liquid metal reference density must be positive and finite"
        ),
    )

    phi_fe = Xfe_bulk[m]
    phi_sil = max(1.0 - phi_fe, 0.0)
    if phi_fe <= 1.0e-7 || phi_sil <= 1.0e-7 || F_fe_val <= 1.0e-7 || F_melt_val <= 1.0e-7
        return nothing
    end

    alpha_eq = clamp(alpha_raw, 0.0, 1.0)
    alpha_eq <= 0.0 && return nothing

    m_met = phi_fe * max(rho_met_val, 100.0)
    m_sil = phi_sil * max(rho_sil_val, 100.0)
    (m_met <= 0.0 || m_sil <= 0.0) && return nothing

    T_m = Float64(T_val)
    P_m = Float64(P_val)
    ΔIW_m = Float64(ΔIW)
    f_H = (2.0 * M_H / M_H2O) * 1.0e4

    has_S = XSm !== nothing && Xfe_S_m !== nothing
    has_H = Xfe_H_m !== nothing
    has_C = XCm !== nothing && Xfe_C_m !== nothing
    has_N = XNm !== nothing && Xfe_N_m !== nothing

    c_sil_S0 = has_S ? Float64(XSm[m]) : 0.0
    c_met_S0 = if S_melt_ppm !== nothing
        Float64(S_melt_ppm)
    else
        Xfe_S_m !== nothing ? Float64(Xfe_S_m[m]) : 0.0
    end
    c_sil_H0 = Float64(XH2Om[m]) * f_H
    c_met_H0 = has_H ? Float64(Xfe_H_m[m]) : 0.0
    c_sil_C0 = has_C ? Float64(XCm[m]) : 0.0
    c_met_C0 = Xfe_C_m !== nothing ? Float64(Xfe_C_m[m]) : 0.0
    c_sil_N0 = has_N ? Float64(XNm[m]) : 0.0
    c_met_N0 = Xfe_N_m !== nothing ? Float64(Xfe_N_m[m]) : 0.0

    (c_met_S_eq, c_met_H_eq, c_met_C_eq, c_met_N_eq), (dual_S, dual_H, dual_C, dual_N), converged = _solve_coupled_volatile_targets(
        T_m,
        P_m,
        ΔIW_m,
        F_melt_val,
        m_sil,
        m_met,
        (c_sil_S0, c_sil_H0, c_sil_C0, c_sil_N0),
        (c_met_S0, c_met_H0, c_met_C0, c_met_N0),
        (has_S, has_H, has_C, has_N),
        cfg,
    )
    if !converged
        @warn "Coupled metal-silicate volatile equilibrium did not reach 1e-13 relative tolerance within max iterations on marker $m" maxlog =
            10
    end

    if has_C
        dual_C && Threads.atomic_add!(METAL_SILICATE_CAP_WARNING_COUNTER, 1)
        XCm[m], Xfe_C_m[m] = _apply_partition_step(
            c_sil_C0, c_met_C0, c_met_C_eq, alpha_eq, m_sil, m_met
        )
    end
    if has_N
        dual_N && Threads.atomic_add!(METAL_SILICATE_CAP_WARNING_COUNTER, 1)
        XNm[m], Xfe_N_m[m] = _apply_partition_step(
            c_sil_N0, c_met_N0, c_met_N_eq, alpha_eq, m_sil, m_met
        )
    end
    if has_S
        dual_S && Threads.atomic_add!(METAL_SILICATE_CAP_WARNING_COUNTER, 1)
        XSm[m], Xfe_S_m[m] = _apply_partition_step(
            c_sil_S0, c_met_S0, c_met_S_eq, alpha_eq, m_sil, m_met
        )
    end
    if has_H
        dual_H && Threads.atomic_add!(METAL_SILICATE_CAP_WARNING_COUNTER, 1)
        new_sil_H, new_met_H = _apply_partition_step(
            c_sil_H0, c_met_H0, c_met_H_eq, alpha_eq, m_sil, m_met
        )
        XH2Om[m] = new_sil_H / f_H
        Xfe_H_m[m] = new_met_H
    end

    return nothing
end

"""
Find the area per marker for the mineral and volatile budgets.

$(SIGNATURES)

# Arguments
- `V_marker`: area [m^2] or `nothing` to use the grid
- `coords`: grid coordinates or `nothing` to divide the disc among the rock markers
- `xm`, `ym`, `tm`: marker positions [m] and types
- `marknum`: number of markers
- `xc`, `yc`, `rplanet`: centre coordinates and radius of the body [m]

# Returns
- Area [m^2], zero for an empty disc without a grid or a specified area.
"""
function _budget_marker_area(V_marker, coords, xm, ym, tm, marknum, xc, yc, rplanet)
    V_marker !== nothing && return Float64(V_marker)
    coords isa GridCoordinates && return marker_area(coords)
    n_rock = 0
    @inbounds for m in 1:marknum
        if tm[m] < 3 && hypot(xm[m] - xc, ym[m] - yc) <= rplanet
            n_rock += 1
        end
    end
    return n_rock > 0 ? pi * Float64(rplanet)^2 / n_rock : 0.0
end

"""
Compute integrated core mass and volatile budgets for comparison with magmatic iron meteorites.

$(SIGNATURES)

# Arguments
- `xm::AbstractVector{Float64}`: Marker x-coordinates [m]
- `ym::AbstractVector{Float64}`: Marker y-coordinates [m]
- `tm::AbstractVector{<:Integer}`: Marker type array
- `Xfe_bulk::AbstractVector{Float64}`: Marker bulk metal volume fraction [0, 1]
- `Xfe_H_m::Union{Nothing,AbstractVector{Float64}}`: Metal hydrogen array [ppmw]
- `Xfe_C_m::Union{Nothing,AbstractVector{Float64}}`: Metal carbon array [ppmw]
- `Xfe_N_m::Union{Nothing,AbstractVector{Float64}}`: Metal nitrogen array [ppmw]
- `Xfe_S_m::Union{Nothing,AbstractVector{Float64}}`: Metal sulfur array [ppmw]
- `marknum::Integer`: Marker count

# Keyword Arguments
- `coords::Union{Nothing,GridCoordinates}`: Grid coordinate geometry struct for marker differential area
- `w3d_m::Union{Nothing,AbstractVector{<:Real}}`: Precomputed out-of-plane spherical weights [m]
- `xcenter::Real`: Planet center x [m] (default: coords.xcenter or 70000.0)
- `ycenter::Real`: Planet center y [m] (default: coords.ycenter or 70000.0)
- `rplanet::Real`: Planet radius [m] (default: 50000.0)
- `rho_metal::Real`: Metal density [kg/m^3] (default: 7000.0)
- `rock_mix_active::Bool`: `true` takes the metal density of each marker from its iron and FeS
  (default: `false`)
- `core_radius_fraction::Real`: Optional radial fraction threshold (default: 0.5)
- `phi_core_threshold::Real`: Metal volume fraction threshold for core membership [0, 1] (default: 0.40)
- `V_marker::Union{Nothing,Real}`: Explicit marker cross-sectional area [m²]
- `solid_share_m`: Share of the dry solid in the marker volumes ([`dry_solid_shares`](@ref)), or
  `nothing` for whole marker volumes.
- `rock_share_m`: Share of the marker volumes that rock fills ([`rock_shares`](@ref)), or `nothing`
  for whole marker volumes.

# Returns
- NamedTuple containing:
  - `M_core_metal`: Total segregated core metal mass [kg]
  - `M_core_H`: Integrated core hydrogen mass [kg]
  - `M_core_C`: Integrated core carbon mass [kg]
  - `M_core_N`: Integrated core nitrogen mass [kg]
  - `M_core_S`: Integrated core sulfur mass [kg]
  - `w_core_H_ppm`: Core hydrogen concentration [ppmw]
  - `w_core_C_ppm`: Core carbon concentration [ppmw]
  - `w_core_N_ppm`: Core nitrogen concentration [ppmw]
  - `w_core_S_wtpct`: Core sulfur concentration [wt%]
  - `w_core_S_ppm`: Core sulfur concentration [ppmw]
  - `M_total_metal`: Total metal mass across entire planet [kg]
  - `M_total_H_met`: Total metal-hosted H mass across planet [kg]
  - `M_total_C_met`: Total metal-hosted C mass across planet [kg]
  - `M_total_N_met`: Total metal-hosted N mass across planet [kg]
  - `M_total_S_met`: Total metal-hosted S mass across planet [kg]
  - `V_core_total`: Total 3D volume of markers satisfying `Xfe_bulk >= phi_core_threshold` [m^3]

# Throws
- `ArgumentError`: if `rock_mix_active` is true and `Xfe_S_m` is absent.
"""
function compute_core_volatile_budgets(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    Xfe_bulk::AbstractVector{Float64},
    Xfe_H_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_C_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_N_m::Union{Nothing,AbstractVector{Float64}},
    Xfe_S_m::Union{Nothing,AbstractVector{Float64}},
    marknum::Integer;
    coords::Union{GridCoordinates,Nothing}=nothing,
    w3d_m::Union{Nothing,AbstractVector{<:Real}}=nothing,
    xcenter::Real=coords isa GridCoordinates ? coords.xcenter : 70000.0,
    ycenter::Real=coords isa GridCoordinates ? coords.ycenter : 70000.0,
    rplanet::Real=50000.0,
    rho_metal::Real=7000.0,
    core_radius_fraction::Real=0.5,
    phi_core_threshold::Real=0.40,
    V_marker::Union{Nothing,Real}=nothing,
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
    rock_share_m::Union{Nothing,Vector{Float64}}=nothing,
    rock_mix_active::Bool=false,
)
    rock_mix_active &&
        Xfe_S_m === nothing &&
        throw(
            ArgumentError("A mix of iron and FeS needs the sulfur of the metal (Xfe_S_m)")
        )
    marknum >= 0 || throw(ArgumentError("marknum must be non-negative, got $marknum"))
    length(xm) >= marknum || throw(DimensionMismatch("length(xm) must be >= marknum"))
    length(ym) >= marknum || throw(DimensionMismatch("length(ym) must be >= marknum"))
    length(tm) >= marknum || throw(DimensionMismatch("length(tm) must be >= marknum"))
    length(Xfe_bulk) >= marknum ||
        throw(DimensionMismatch("length(Xfe_bulk) must be >= marknum"))
    w3d_m !== nothing &&
        length(w3d_m) < marknum &&
        throw(DimensionMismatch("length(w3d_m) must be >= marknum"))
    for (name, share) in (("solid_share_m", solid_share_m), ("rock_share_m", rock_share_m))
        share !== nothing &&
            length(share) < marknum &&
            throw(DimensionMismatch("length($name) must be >= marknum"))
    end
    (rplanet > 0.0 && isfinite(rplanet)) ||
        throw(DomainError(rplanet, "rplanet must be strictly positive and finite"))
    (rho_metal > 0.0 && isfinite(rho_metal)) ||
        throw(DomainError(rho_metal, "rho_metal must be strictly positive and finite"))

    M_core_metal = 0.0
    V_core_total = 0.0
    M_core_H = 0.0
    M_core_C = 0.0
    M_core_N = 0.0
    M_core_S = 0.0

    M_total_metal = 0.0
    M_total_H_met = 0.0
    M_total_C_met = 0.0
    M_total_N_met = 0.0
    M_total_S_met = 0.0

    xc = Float64(xcenter)
    yc = Float64(ycenter)
    _ = core_radius_fraction
    phi_cut = clamp(Float64(phi_core_threshold), 0.0, 1.0)
    mix_S_m = rock_mix_active ? Xfe_S_m : nothing

    v_area = _budget_marker_area(V_marker, coords, xm, ym, tm, marknum, xc, yc, rplanet)

    @inbounds for m in 1:marknum
        if tm[m] < 3
            dx = xm[m] - xc
            dy = ym[m] - yc
            rmark = hypot(dx, dy)
            if rmark <= rplanet
                fe_frac = Xfe_bulk[m]
                if fe_frac > 0.0
                    w3d = if w3d_m !== nothing
                        Float64(w3d_m[m])
                    else
                        marker_out_of_plane_length(xm[m], ym[m], xc, yc)
                    end
                    rho_m, _ = _metal_of_marker(rho_metal, mix_S_m, m)
                    dM_fe =
                        fe_frac * rho_m * (v_area * w3d) * _solid_share(solid_share_m, m)
                    dH = Xfe_H_m !== nothing ? dM_fe * (Xfe_H_m[m] * 1.0e-6) : 0.0
                    dC = Xfe_C_m !== nothing ? dM_fe * (Xfe_C_m[m] * 1.0e-6) : 0.0
                    dN = Xfe_N_m !== nothing ? dM_fe * (Xfe_N_m[m] * 1.0e-6) : 0.0
                    dS = Xfe_S_m !== nothing ? dM_fe * (Xfe_S_m[m] * 1.0e-6) : 0.0

                    M_total_metal += dM_fe
                    M_total_H_met += dH
                    M_total_C_met += dC
                    M_total_N_met += dN
                    M_total_S_met += dS

                    if fe_frac >= phi_cut
                        M_core_metal += dM_fe
                        V_core_total += v_area * w3d * _solid_share(rock_share_m, m)
                        M_core_H += dH
                        M_core_C += dC
                        M_core_N += dN
                        M_core_S += dS
                    end
                end
            end
        end
    end

    w_core_H_ppm = M_core_metal > 0.0 ? (M_core_H / M_core_metal) * 1.0e6 : 0.0
    w_core_C_ppm = M_core_metal > 0.0 ? (M_core_C / M_core_metal) * 1.0e6 : 0.0
    w_core_N_ppm = M_core_metal > 0.0 ? (M_core_N / M_core_metal) * 1.0e6 : 0.0
    w_core_S_ppm = M_core_metal > 0.0 ? (M_core_S / M_core_metal) * 1.0e6 : 0.0
    w_core_S_wtpct = w_core_S_ppm * 1.0e-4

    return (;
        M_core_metal,
        V_core_total,
        M_core_H,
        M_core_C,
        M_core_N,
        M_core_S,
        w_core_H_ppm,
        w_core_C_ppm,
        w_core_N_ppm,
        w_core_S_wtpct,
        w_core_S_ppm,
        M_total_metal,
        M_total_H_met,
        M_total_C_met,
        M_total_N_met,
        M_total_S_met,
    )
end

"""
    compute_troilite_stoichiometry(w_S::Real)

Compute stoichiometric conversion of sulfur into troilite (FeS).

Parameters
----------
- `w_S::Real`: Mass fraction of sulfur in the metallic alloy [-].

Returns
-------
- `(w_troilite, w_fe_consumed)::Tuple{Float64, Float64}`: Mass fraction of troilite
  formed and iron consumed per unit mass of metallic alloy [-].

Raises
------
- `DomainError`: If `w_S` is negative or non-finite.

Notes
-----
Molar masses: S = 32.06 g/mol, Fe = 55.845 g/mol, FeS = 87.905 g/mol.
"""
function compute_troilite_stoichiometry(w_S::Real)
    (0.0 <= w_S <= 1.0 && isfinite(w_S)) ||
        throw(DomainError(w_S, "w_S must be in [0, 1] and finite"))
    w_S_f = Float64(w_S)
    f_fe = M_Fe / M_S
    f_troilite = f_fe + 1.0
    S_fe_limit = (1.0 - w_S_f) / f_fe
    S_troilite = min(w_S_f, S_fe_limit)
    w_troilite = S_troilite * f_troilite
    w_fe_consumed = S_troilite * f_fe
    return (w_troilite, w_fe_consumed)
end

"""
    compute_schreibersite_stoichiometry(w_P::Real; ni_frac::Real=0.25)

Compute stoichiometric conversion of phosphorus into schreibersite ((Fe,Ni)3P).

Parameters
----------
- `w_P::Real`: Mass fraction of phosphorus in the metallic alloy [-].
- `ni_frac::Real`: Molar nickel fraction in the metal matrix Ni/(Fe+Ni) [-] (default: 0.25).

Returns
-------
- `(w_schreibersite, w_metal_consumed)::Tuple{Float64, Float64}`: Mass fraction of schreibersite
  formed and metal (Fe+Ni) consumed per unit mass of metallic alloy [-].

Raises
------
- `DomainError`: If `w_P` is not in [0, 1] or non-finite, or `ni_frac` is not in [0, 1].

Notes
-----
Molar masses: P = 30.97376 g/mol, Fe = 55.845 g/mol, Ni = 58.6934 g/mol.
"""
function compute_schreibersite_stoichiometry(w_P::Real; ni_frac::Real=0.25)
    (0.0 <= w_P <= 1.0 && isfinite(w_P)) ||
        throw(DomainError(w_P, "w_P must be in [0, 1] and finite"))
    (0.0 <= ni_frac <= 1.0 && isfinite(ni_frac)) ||
        throw(DomainError(ni_frac, "ni_frac must be in [0, 1]"))
    w_P_f = Float64(w_P)
    x_ni = Float64(ni_frac)
    M_metal_avg = (1.0 - x_ni) * (M_Fe * 1000.0) + x_ni * 58.6934
    M_P = 30.97376
    M_schreib = 3.0 * M_metal_avg + M_P
    f_schreib = M_schreib / M_P
    f_metal = (3.0 * M_metal_avg) / M_P
    P_metal_limit = (1.0 - w_P_f) / f_metal
    P_schreib = min(w_P_f, P_metal_limit)
    w_schreib = P_schreib * f_schreib
    w_metal_consumed = P_schreib * f_metal
    return (w_schreib, w_metal_consumed)
end

"""
    compute_cohenite_graphite_stoichiometry(w_C::Real; carbide_max::Real=0.0667)

Compute stoichiometric allocation of carbon into cohenite (Fe3C) and crystalline graphite (C).

Parameters
----------
- `w_C::Real`: Mass fraction of carbon in the metallic alloy [-].
- `carbide_max::Real`: Maximum carbon mass fraction accommodated in carbide [-] (default: 0.0667).

Returns
-------
- `(w_cohenite, w_graphite, w_fe_consumed)::Tuple{Float64, Float64, Float64}`: Mass fraction of
  cohenite, graphite, and iron consumed per unit mass of metallic alloy [-].

Raises
------
- `DomainError`: If `w_C` is negative or non-finite, or `carbide_max` is not in (0, 1].

Notes
-----
Molar masses: C = 12.011 g/mol, Fe = 55.845 g/mol. Stoichiometric cohenite factor ~ 14.948.
When carbon exceeds carbide_max, cohenite saturates and excess carbon precipitates as graphite.
"""
function compute_cohenite_graphite_stoichiometry(w_C::Real; carbide_max::Real=0.0667)
    (0.0 <= w_C <= 1.0 && isfinite(w_C)) ||
        throw(DomainError(w_C, "w_C must be in [0, 1] and finite"))
    (0.0 < carbide_max <= 1.0 && isfinite(carbide_max)) ||
        throw(DomainError(carbide_max, "carbide_max must be in (0, 1]"))
    w_C_f = Float64(w_C)
    c_max = Float64(carbide_max)
    f_fe = (3.0 * M_Fe) / M_C
    f_cohenite = f_fe + 1.0
    C_fe_limit = (1.0 - w_C_f) / f_fe
    C_carbide = min(w_C_f, c_max, C_fe_limit)
    w_cohenite = C_carbide * f_cohenite
    w_graphite = w_C_f - C_carbide
    w_fe_consumed = C_carbide * f_fe
    return (w_cohenite, w_graphite, w_fe_consumed)
end

"""
    compute_nitride_stoichiometry(w_N::Real; mode::Symbol=:roaldite)

Compute stoichiometric conversion of nitrogen into nitride minerals.

Parameters
----------
- `w_N::Real`: Mass fraction of nitrogen in the metallic alloy [-].
- `mode::Symbol`: Nitride mineral model (`:roaldite` for Fe4N, `:carlsbergite` for CrN, `:osbornite` for TiN).

Returns
-------
- `(w_nitride, w_metal_consumed)::Tuple{Float64, Float64}`: Mass fraction of nitride
  formed and metal consumed per unit mass of metallic alloy [-].

Raises
------
- `DomainError`: If `w_N` is not in [0, 1] or non-finite.
- `ArgumentError`: If `mode` is not one of `:roaldite`, `:carlsbergite`, or `:osbornite`.

Notes
-----
Molar masses: N = 14.007 g/mol, Fe = 55.845 g/mol, Cr = 51.996 g/mol, Ti = 47.867 g/mol.
"""
function compute_nitride_stoichiometry(w_N::Real; mode::Symbol=:roaldite)
    (0.0 <= w_N <= 1.0 && isfinite(w_N)) ||
        throw(DomainError(w_N, "w_N must be in [0, 1] and finite"))
    w_N_f = Float64(w_N)
    f_nitride, f_metal = if mode === :roaldite
        (4.0 * M_Fe + M_N) / M_N, (4.0 * M_Fe) / M_N
    elseif mode === :carlsbergite
        M_Cr = 0.051996
        (M_Cr + M_N) / M_N, M_Cr / M_N
    elseif mode === :osbornite
        M_Ti = 0.047867
        (M_Ti + M_N) / M_N, M_Ti / M_N
    else
        throw(
            ArgumentError(
                "Unknown nitride_mode: :$mode. Expected :roaldite, :carlsbergite, or :osbornite",
            ),
        )
    end
    N_metal_limit = (1.0 - w_N_f) / f_metal
    N_nitride = min(w_N_f, N_metal_limit)
    w_nitride = N_nitride * f_nitride
    w_metal_consumed = N_nitride * f_metal
    return (w_nitride, w_metal_consumed)
end

"""
    compute_normative_mineral_assemblage(
        T::Real, w_S::Real, w_C::Real, w_N::Real, w_P::Real, cfg::PhaseTrackingConfig
    )

Compute temperature-dependent normative accessory mineral assemblage and eutectic melt fraction.

Parameters
----------
- `T::Real`: Local temperature [K].
- `w_S::Real`: Sulfur mass fraction in metallic alloy [-].
- `w_C::Real`: Carbon mass fraction in metallic alloy [-].
- `w_N::Real`: Nitrogen mass fraction in metallic alloy [-].
- `w_P::Real`: Phosphorus mass fraction in metallic alloy [-].
- `cfg::PhaseTrackingConfig`: Phase tracking configuration struct.

Keyword Arguments
-----------------
- `mix_melt`: Melt of a metal of iron and FeS ([`iron_sulfide_melt`](@ref)), whose share and sulfur
  count in place of the interval of `cfg`, or `nothing`.

Returns
-------
- Named tuple with fields:
  - `F_solid`: Solid metal fraction in [0, 1] [-].
  - `F_liquid`: Liquid metal fraction in [0, 1] [-].
  - `w_troilite`: Troilite mass fraction in metallic system [-].
  - `w_schreibersite`: Schreibersite mass fraction in metallic system [-].
  - `w_cohenite`: Cohenite mass fraction in metallic system [-].
  - `w_graphite`: Graphite mass fraction in metallic system [-].
  - `w_nitride`: Nitride mass fraction in metallic system [-].
  - `w_metal_matrix`: Solid Fe-Ni metal matrix mass fraction in metallic system [-].
  - `w_liquid_alloy`: Molten Fe-FeS liquid alloy mass fraction in metallic system [-].
  - `w_unassigned`: Mass fraction of S, P and N with no mineral host [-].

Raises
------
- `DomainError`: If `T`, `w_S`, `w_C`, `w_N`, or `w_P` are negative or non-finite,
  if `w_S + w_C + w_N + w_P > 1.0`, or if `cfg.dT_transition` is not strictly positive.

Notes
-----
Sub-eutectic mineral phases dissolve continuously across the eutectic transition interval
[T_eutectic, T_eutectic + dT_transition]. The phases and unassigned mass sum to 1.
"""
function compute_normative_mineral_assemblage(
    T::Real,
    w_S::Real,
    w_C::Real,
    w_N::Real,
    w_P::Real,
    cfg::PhaseTrackingConfig;
    mix_melt::Union{Nothing,NamedTuple}=nothing,
)
    (T >= 0.0 && isfinite(T)) ||
        throw(DomainError(T, "Temperature must be non-negative and finite"))
    (0.0 <= w_S <= 1.0 && isfinite(w_S)) ||
        throw(DomainError(w_S, "w_S must be in [0, 1] and finite"))
    (0.0 <= w_C <= 1.0 && isfinite(w_C)) ||
        throw(DomainError(w_C, "w_C must be in [0, 1] and finite"))
    (0.0 <= w_N <= 1.0 && isfinite(w_N)) ||
        throw(DomainError(w_N, "w_N must be in [0, 1] and finite"))
    (0.0 <= w_P <= 1.0 && isfinite(w_P)) ||
        throw(DomainError(w_P, "w_P must be in [0, 1] and finite"))
    w_S_f = Float64(w_S)
    w_C_f = Float64(w_C)
    w_N_f = Float64(w_N)
    w_P_f = Float64(w_P)
    w_volatiles = w_S_f + w_C_f + w_N_f + w_P_f
    (w_volatiles <= 1.0) || throw(
        DomainError(w_volatiles, "Sum of volatile mass fractions must not exceed 1.0")
    )
    (cfg.dT_transition > 0.0 && isfinite(cfg.dT_transition)) || throw(
        DomainError(
            cfg.dT_transition, "dT_transition must be strictly positive and finite"
        ),
    )

    T_f = Float64(T)
    T_eut = cfg.T_eutectic
    dT = cfg.dT_transition

    F_solid = if mix_melt === nothing
        clamp(1.0 - (T_f - T_eut) / dT, 0.0, 1.0)
    else
        1.0 - mix_melt.F
    end
    F_liquid = 1.0 - F_solid
    if mix_melt !== nothing && F_solid > 0.0
        # The solid keeps the sulfur that the melt does not hold, at most that of FeS
        w_S_f = clamp((w_S_f - F_liquid * mix_melt.w_S) / F_solid, 0.0, W_S_FES)
        w_volatiles = w_S_f + w_C_f + w_N_f + w_P_f
        (w_volatiles <= 1.0) || throw(
            DomainError(
                w_volatiles, "Elements in the solid metal must not exceed its mass"
            ),
        )
    end

    # Available metallic iron-nickel pool for mineral formation
    w_metal_avail = 1.0 - w_volatiles

    # 1. Troilite (FeS): sulfide has highest affinity for metallic iron
    f_fe_S = M_Fe / M_S
    f_troilite = f_fe_S + 1.0
    S_troilite = min(w_S_f, w_metal_avail / f_fe_S)
    w_troilite_0 = S_troilite * f_troilite
    w_metal_avail = max(0.0, w_metal_avail - S_troilite * f_fe_S)

    # 2. Schreibersite ((Fe,Ni)3P)
    x_ni = Float64(cfg.schreibersite_ni_frac)
    M_metal_avg = (1.0 - x_ni) * (M_Fe * 1000.0) + x_ni * 58.6934
    M_P = 30.97376
    f_schreib = (3.0 * M_metal_avg + M_P) / M_P
    f_metal_P = (3.0 * M_metal_avg) / M_P
    P_schreib = min(w_P_f, w_metal_avail / f_metal_P)
    w_schreib_0 = P_schreib * f_schreib
    w_metal_avail = max(0.0, w_metal_avail - P_schreib * f_metal_P)

    # 3. Nitride
    f_nitride, f_metal_N = if cfg.nitride_mode === :roaldite
        (4.0 * M_Fe + M_N) / M_N, (4.0 * M_Fe) / M_N
    elseif cfg.nitride_mode === :carlsbergite
        M_Cr = 0.051996
        (M_Cr + M_N) / M_N, M_Cr / M_N
    elseif cfg.nitride_mode === :osbornite
        M_Ti = 0.047867
        (M_Ti + M_N) / M_N, M_Ti / M_N
    else
        throw(
            ArgumentError(
                "Unknown nitride_mode: :$(cfg.nitride_mode). Expected :roaldite, :carlsbergite, or :osbornite",
            ),
        )
    end
    N_nit = min(w_N_f, w_metal_avail / f_metal_N)
    w_nit_0 = N_nit * f_nitride
    w_metal_avail = max(0.0, w_metal_avail - N_nit * f_metal_N)

    # 4. Cohenite (Fe3C) and crystalline Graphite (C):
    # Cohenite forms up to carbide saturation and available iron; excess carbon precipitates as graphite
    f_fe_C = (3.0 * M_Fe) / M_C
    f_cohenite = f_fe_C + 1.0
    c_max = Float64(cfg.cohenite_carbide_max)
    C_fe_limit = w_metal_avail / f_fe_C
    C_carbide = min(w_C_f, c_max, C_fe_limit)
    w_coh_0 = C_carbide * f_cohenite
    w_gra_0 = w_C_f - C_carbide
    w_metal_avail = max(0.0, w_metal_avail - C_carbide * f_fe_C)

    # Residual metallic iron-nickel matrix
    w_metal_matrix_0 = w_metal_avail

    w_troilite = F_solid * w_troilite_0
    w_schreibersite = F_solid * w_schreib_0
    w_cohenite = F_solid * w_coh_0
    w_graphite = F_solid * w_gra_0
    w_nitride = F_solid * w_nit_0
    w_metal_matrix = F_solid * w_metal_matrix_0
    w_liquid_alloy = F_liquid
    w_unassigned = F_solid * ((w_S_f - S_troilite) + (w_P_f - P_schreib) + (w_N_f - N_nit))

    return (;
        F_solid,
        F_liquid,
        w_troilite,
        w_schreibersite,
        w_cohenite,
        w_graphite,
        w_nitride,
        w_metal_matrix,
        w_liquid_alloy,
        w_unassigned,
    )
end

"""
    compute_regional_mineral_modes(
        xm, ym, tm, tkm, Xfe_bulk, Xfe_S_m, Xfe_C_m, Xfe_N_m, marknum;
        coords=default_grid_coordinates(),
        w3d_m=nothing,
        cfg::PhaseTrackingConfig=PhaseTrackingConfig(),
        rplanet::Real=50000.0,
        xcenter::Real=70000.0,
        ycenter::Real=70000.0,
        rho_metal::Real=7800.0,
        V_marker=nothing,
    )

Aggregate modal accessory mineral abundances across planetesimal core, mantle, and crust regions.

Parameters
----------
- `xm, ym`: Marker coordinate arrays [m].
- `tm`: Marker type array (1=silicate/metal, 2=crust/ice, 3=sticky air).
- `tkm`: Marker temperature array [K].
- `Xfe_bulk`: Marker bulk metal volume fraction array [-].
- `Xfe_S_m, Xfe_C_m, Xfe_N_m`: Marker volatile concentration arrays in metal [ppmw].
- `marknum`: Number of markers.

Keyword Arguments
-----------------
- `coords`: Grid coordinate geometry struct for marker differential area.
- `w3d_m`: Precomputed out-of-plane spherical weights [m].
- `cfg`: Phase tracking configuration struct.
- `rplanet`: Planetesimal radius [m].
- `xcenter, ycenter`: Planet center coordinates [m].
- `rho_metal`: Metal density [kg/m³].
- `rock_mix_active`: `true` takes density and melt of the metal from its iron and FeS.
- `dT_metal`: Interval in which 1 melting reaction of iron and FeS takes place [K].
- `V_marker`: Explicit marker cross-sectional area [m²].
- `solid_share_m`: Share of the dry solid in the marker volumes ([`dry_solid_shares`](@ref)), or
  `nothing` for whole marker volumes.

Returns
-------
- Named tuple of regional masses [kg] and the meteorite classification.
  `M_total_unassigned`, `M_core_unassigned`, `M_mantle_unassigned` and `M_crust_unassigned`
  count S, P and N that have no mineral host [kg].

# Throws
- `ArgumentError`: if `rock_mix_active` is true and `Xfe_S_m` is absent.
"""
function compute_regional_mineral_modes(
    xm,
    ym,
    tm,
    tkm,
    Xfe_bulk,
    Xfe_S_m,
    Xfe_C_m,
    Xfe_N_m,
    marknum;
    coords::Union{GridCoordinates,Nothing}=nothing,
    w3d_m::Union{Nothing,AbstractVector{<:Real}}=nothing,
    cfg::PhaseTrackingConfig=PhaseTrackingConfig(),
    rplanet::Real=50000.0,
    xcenter::Real=coords isa GridCoordinates ? coords.xcenter : 70000.0,
    ycenter::Real=coords isa GridCoordinates ? coords.ycenter : 70000.0,
    rho_metal::Real=7800.0,
    V_marker=nothing,
    solid_share_m::Union{Nothing,Vector{Float64}}=nothing,
    rock_mix_active::Bool=false,
    dT_metal::Real=50.0,
)
    rock_mix_active &&
        Xfe_S_m === nothing &&
        throw(
            ArgumentError("A mix of iron and FeS needs the sulfur of the metal (Xfe_S_m)")
        )
    M_total_metal = 0.0
    M_total_troilite = 0.0
    M_total_schreibersite = 0.0
    M_total_cohenite = 0.0
    M_total_graphite = 0.0
    M_total_nitride = 0.0
    M_total_metal_matrix = 0.0
    M_total_liquid_alloy = 0.0
    M_total_unassigned = 0.0

    M_core_metal = 0.0
    M_core_troilite = 0.0
    M_core_schreibersite = 0.0
    M_core_cohenite = 0.0
    M_core_graphite = 0.0
    M_core_nitride = 0.0
    M_core_metal_matrix = 0.0
    M_core_liquid_alloy = 0.0
    M_core_unassigned = 0.0

    M_mantle_metal = 0.0
    M_mantle_troilite = 0.0
    M_mantle_schreibersite = 0.0
    M_mantle_cohenite = 0.0
    M_mantle_graphite = 0.0
    M_mantle_nitride = 0.0
    M_mantle_metal_matrix = 0.0
    M_mantle_liquid_alloy = 0.0
    M_mantle_unassigned = 0.0

    M_crust_metal = 0.0
    M_crust_troilite = 0.0
    M_crust_schreibersite = 0.0
    M_crust_cohenite = 0.0
    M_crust_graphite = 0.0
    M_crust_nitride = 0.0
    M_crust_metal_matrix = 0.0
    M_crust_liquid_alloy = 0.0
    M_crust_unassigned = 0.0

    marknum >= 0 || throw(ArgumentError("marknum must be non-negative, got $marknum"))
    length(xm) >= marknum || throw(DimensionMismatch("length(xm) must be >= marknum"))
    length(ym) >= marknum || throw(DimensionMismatch("length(ym) must be >= marknum"))
    length(tm) >= marknum || throw(DimensionMismatch("length(tm) must be >= marknum"))
    length(tkm) >= marknum || throw(DimensionMismatch("length(tkm) must be >= marknum"))
    w3d_m !== nothing &&
        length(w3d_m) < marknum &&
        throw(DimensionMismatch("length(w3d_m) must be >= marknum"))
    solid_share_m !== nothing &&
        length(solid_share_m) < marknum &&
        throw(DimensionMismatch("length(solid_share_m) must be >= marknum"))
    (cfg.r_core_norm < cfg.r_mantle_norm) ||
        throw(ArgumentError("r_core_norm must be strictly less than r_mantle_norm"))
    (rplanet > 0.0 && isfinite(rplanet)) ||
        throw(DomainError(rplanet, "rplanet must be strictly positive and finite"))
    (rho_metal > 0.0 && isfinite(rho_metal)) ||
        throw(DomainError(rho_metal, "rho_metal must be strictly positive and finite"))

    r_p = Float64(rplanet)
    rc_cut = r_p * clamp(cfg.r_core_norm, 0.0, 1.0)
    rm_cut = r_p * clamp(cfg.r_mantle_norm, 0.0, 1.0)
    mix_S_m = rock_mix_active ? Xfe_S_m : nothing
    xc = Float64(xcenter)
    yc = Float64(ycenter)

    v_area = _budget_marker_area(V_marker, coords, xm, ym, tm, marknum, xc, yc, rplanet)

    w_P = cfg.bulk_P_ppm * 1.0e-6

    @inbounds for m in 1:marknum
        if tm[m] < 3
            dx = xm[m] - xc
            dy = ym[m] - yc
            rmark = hypot(dx, dy)
            if rmark <= rplanet
                fe_frac = Xfe_bulk !== nothing ? Xfe_bulk[m] : 0.0
                if fe_frac > 0.0
                    w3d = if w3d_m !== nothing
                        Float64(w3d_m[m])
                    else
                        marker_out_of_plane_length(xm[m], ym[m], xc, yc)
                    end
                    rho_m, _ = _metal_of_marker(rho_metal, mix_S_m, m)
                    dM_fe =
                        fe_frac * rho_m * (v_area * w3d) * _solid_share(solid_share_m, m)
                    w_S = Xfe_S_m !== nothing ? Xfe_S_m[m] * 1.0e-6 : 0.0
                    w_C = Xfe_C_m !== nothing ? Xfe_C_m[m] * 1.0e-6 : 0.0
                    w_N = Xfe_N_m !== nothing ? Xfe_N_m[m] * 1.0e-6 : 0.0

                    res = compute_normative_mineral_assemblage(
                        tkm[m],
                        w_S,
                        w_C,
                        w_N,
                        w_P,
                        cfg;
                        mix_melt=if rock_mix_active
                            iron_sulfide_melt(tkm[m], w_S; dT_metal)
                        else
                            nothing
                        end,
                    )

                    dM_tro = dM_fe * res.w_troilite
                    dM_sch = dM_fe * res.w_schreibersite
                    dM_coh = dM_fe * res.w_cohenite
                    dM_gra = dM_fe * res.w_graphite
                    dM_nit = dM_fe * res.w_nitride
                    dM_mat = dM_fe * res.w_metal_matrix
                    dM_liq = dM_fe * res.w_liquid_alloy
                    dM_unassigned = dM_fe * res.w_unassigned

                    M_total_metal += dM_fe
                    M_total_troilite += dM_tro
                    M_total_schreibersite += dM_sch
                    M_total_cohenite += dM_coh
                    M_total_graphite += dM_gra
                    M_total_nitride += dM_nit
                    M_total_metal_matrix += dM_mat
                    M_total_liquid_alloy += dM_liq
                    M_total_unassigned += dM_unassigned

                    if rmark <= rc_cut
                        M_core_metal += dM_fe
                        M_core_troilite += dM_tro
                        M_core_schreibersite += dM_sch
                        M_core_cohenite += dM_coh
                        M_core_graphite += dM_gra
                        M_core_nitride += dM_nit
                        M_core_metal_matrix += dM_mat
                        M_core_liquid_alloy += dM_liq
                        M_core_unassigned += dM_unassigned
                    elseif rmark <= rm_cut
                        M_mantle_metal += dM_fe
                        M_mantle_troilite += dM_tro
                        M_mantle_schreibersite += dM_sch
                        M_mantle_cohenite += dM_coh
                        M_mantle_graphite += dM_gra
                        M_mantle_nitride += dM_nit
                        M_mantle_metal_matrix += dM_mat
                        M_mantle_liquid_alloy += dM_liq
                        M_mantle_unassigned += dM_unassigned
                    else
                        M_crust_metal += dM_fe
                        M_crust_troilite += dM_tro
                        M_crust_schreibersite += dM_sch
                        M_crust_cohenite += dM_coh
                        M_crust_graphite += dM_gra
                        M_crust_nitride += dM_nit
                        M_crust_metal_matrix += dM_mat
                        M_crust_liquid_alloy += dM_liq
                        M_crust_unassigned += dM_unassigned
                    end
                end
            end
        end
    end

    f_molten_core = M_core_metal > 0.0 ? M_core_liquid_alloy / M_core_metal : 0.0
    f_crust_solid_acc = if M_crust_metal > 0.0
        (M_crust_troilite + M_crust_schreibersite + M_crust_cohenite) / M_crust_metal
    else
        0.0
    end

    classification =
        if f_molten_core >= 0.8 &&
            (M_core_metal / max(M_total_metal, 1.0e-12)) >= 0.4 &&
            f_crust_solid_acc <= 0.005
            :magmatic_differentiated
        elseif f_crust_solid_acc >= 0.01 && f_molten_core <= 0.6
            :IAB_winonaite_primitive
        else
            :transitional
        end

    return (;
        M_total_metal,
        M_total_troilite,
        M_total_schreibersite,
        M_total_cohenite,
        M_total_graphite,
        M_total_nitride,
        M_total_metal_matrix,
        M_total_liquid_alloy,
        M_total_unassigned,
        M_core_metal,
        M_core_troilite,
        M_core_schreibersite,
        M_core_cohenite,
        M_core_graphite,
        M_core_nitride,
        M_core_metal_matrix,
        M_core_liquid_alloy,
        M_core_unassigned,
        M_mantle_metal,
        M_mantle_troilite,
        M_mantle_schreibersite,
        M_mantle_cohenite,
        M_mantle_graphite,
        M_mantle_nitride,
        M_mantle_metal_matrix,
        M_mantle_liquid_alloy,
        M_mantle_unassigned,
        M_crust_metal,
        M_crust_troilite,
        M_crust_schreibersite,
        M_crust_cohenite,
        M_crust_graphite,
        M_crust_nitride,
        M_crust_metal_matrix,
        M_crust_liquid_alloy,
        M_crust_unassigned,
        classification,
    )
end
