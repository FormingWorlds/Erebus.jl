"""
Exception thrown when numerical speciation fails to converge or when an input elemental inventory is unphysical.

$(FIELDS)
"""
struct ConvergenceError <: Exception
    msg::String
    elem::Union{Nothing,ElementInventory}
    residuals::Any
end

function ConvergenceError(msg::String; elem=nothing, residuals=nothing)
    return ConvergenceError(msg, elem, residuals)
end

function Base.showerror(io::IO, e::ConvergenceError)
    print(io, "ConvergenceError: ", e.msg)
    if e.elem !== nothing
        print(io, " (inventory: ", e.elem, ")")
    end
    if e.residuals !== nothing
        print(io, " (residuals: ", e.residuals, ")")
    end
end

"""
Compute oxygen fugacity of the iron-wüstite (IW) buffer.

$(SIGNATURES)

This is the buffer `sastre27` of CALLIOPE and PROTEUS at 1 bar. At the pressures of
planetesimals it is the law of Hirschmann (2021, Table 1, solid iron):
    log10(fO2) = a + b * T + c * T * ln(T) + d / T + ΔIW
with fO2 in bar, T in K, a = 6.8449, b = 5.7911e-4 1/K, c = -7.9709e-5 1/K and d = -27690 K.

# Arguments
- `T_K`: Temperature [K]

# Keyword Arguments
- `delta_IW`: Oxygen fugacity offset relative to IW buffer in log10 units (default: 0.0)

# Notes
The default `delta_IW = 0.0` represents the neutral iron-wüstite buffer. Planetesimal interiors are typically more reduced, for example `delta_IW = -1.0` in `VolatilesConfig`.
The law is a fit from 1000 to 3000 K. Below 1000 K it is extrapolated and only fixes the zero of
the offset. The pressure term adds 0.054 at 137 MPa and 1500 K, and is left out.

# Returns
- `log10_fO2`: log10 of oxygen fugacity in bar

# References
- Hirschmann, M. M. (2021), Geochimica et Cosmochimica Acta, 313, 74-84. DOI: 10.1016/j.gca.2021.08.039
"""
function compute_iron_wustite_fO2(T_K::Real; delta_IW::Real=0.0)::Float64
    T_val = Float64(T_K)
    if T_val <= 0.0 || !isfinite(T_val)
        throw(DomainError(T_val, "Temperature must be > 0 and finite"))
    end
    d_IW = Float64(delta_IW)
    if !isfinite(d_IW)
        throw(DomainError(d_IW, "delta_IW must be finite"))
    end
    a, b, c, d = (
        6.844875756921439,
        0.0005791074856572628,
        -7.970947753399999e-05,
        -27689.967140259192,
    )
    return a + b * T_val + c * T_val * log(T_val) + d / T_val + d_IW
end

"""
Compute equilibrium dissolved water solubility in silicate melt at low pressure.

$(SIGNATURES)

Follows the low-pressure square-root law (Burnham 1979; Dixon et al. 1995; Sossi et al. 2023)
where water dissolves dominantly as hydroxyl (OH⁻):
- `:burnham_dixon`: Burnham (1979) / Dixon et al. (1995) baseline:
    w_H2O = As * sqrt(max(0, P [MPa]))  [wt%]
- `:sossi_peridotite`: Sossi et al. (2023) peridotitic melt:
    w_H2O = 524.0 * sqrt(max(0, P [bar]))  [ppmw] (converted to wt%)
- `:basalt_dixon`: Dixon et al. (1995) MORB basalt:
    w_H2O = 965.0 * sqrt(max(0, P [bar]))  [ppmw] (converted to wt%)
- `:newcombe_lunar`: Newcombe et al. (2017) lunar glass:
    w_H2O = 683.0 * sqrt(max(0, P [bar]))  [ppmw] (converted to wt%)

# Arguments
- `P_Pa`: Pore fluid pressure [Pa]

# Keyword Arguments
- `As`: Water solubility coefficient [wt% / MPa^0.5] for `:burnham_dixon` (default: 0.40)
- `law`: Solubility formulation (`:burnham_dixon`, `:sossi_peridotite`, `:basalt_dixon`, `:newcombe_lunar`)

# Returns
- `w_H2O`: Equilibrium dissolved water concentration in melt [wt%]
"""
function compute_water_solubility_melt(
    P_Pa::Real; As::Real=0.40, law::Symbol=:burnham_dixon
)::Float64
    P_val = Float64(P_Pa)
    if !isfinite(P_val)
        throw(DomainError(P_val, "Pressure must be finite"))
    end
    if law === :burnham_dixon
        As_val = Float64(As)
        if As_val <= 0.0 || !isfinite(As_val)
            throw(
                DomainError(
                    As_val, "Water solubility coefficient As must be > 0 and finite"
                ),
            )
        end
        if P_val <= 0.0
            return 0.0
        end
        return As_val * sqrt(P_val * 1.0e-6)
    elseif law === :sossi_peridotite
        if P_val <= 0.0
            return 0.0
        end
        p_bar = P_val * 1.0e-5
        return (524.0 * sqrt(p_bar)) * 1.0e-4
    elseif law === :basalt_dixon
        if P_val <= 0.0
            return 0.0
        end
        p_bar = P_val * 1.0e-5
        return (965.0 * sqrt(p_bar)) * 1.0e-4
    elseif law === :newcombe_lunar
        if P_val <= 0.0
            return 0.0
        end
        p_bar = P_val * 1.0e-5
        return (683.0 * sqrt(p_bar)) * 1.0e-4
    else
        throw(ArgumentError("Unknown water solubility law: $law"))
    end
end

"""
Compute equilibrium nitrogen solubility in silicate melt under reducing conditions.

$(SIGNATURES)

Partitions nitrogen into physical molecular dissolution (N2) and chemical nitride dissolution (N³⁻)
following Eq. 23 of Libourel et al. (2003):
    w_phys = Kh * f_N2  [ppm]
    w_chem = (C_nitride * 10^4) * sqrt(f_N2) * 10^(-0.75 * ΔIW)  [ppm]
    w_total = w_phys + w_chem  [ppm]

The coefficients hold for basalt melt at 1673 to 1698 K, the range of the experiments, and
the function has no temperature dependence. Eq. 23 gives 0.0611 ppm / atm and
5.97e-10 fO2^(-3/4) ppm / atm^0.5; log10 fO2 = -9.4 at their IW buffer (1698 K) and
1 atm = 1.01325 bar give the 2 defaults below. The law holds above ΔIW of about -7: TiN
precipitates from a more reduced melt, which then holds less nitrogen than the law gives.

# Arguments
- `P_Pa`: Pore fluid pressure [Pa]
- `delta_IW`: Oxygen fugacity offset relative to IW buffer [log10 units] (default: 0.0)

# Keyword Arguments
- `Kh`: Henry law coefficient for molecular N2 [ppm / bar] (default: 0.0603)
- `C_nitride`: Chemical nitride capacity [wt% / bar^0.5] (default: 6.65e-7)

# Notes
The default `delta_IW = 0.0` corresponds to the neutral iron-wüstite buffer. Planetesimal interiors are typically more reduced, for example `delta_IW = -1.0` in `VolatilesConfig`.

# Returns
- `NamedTuple`: `(; total_ppm, physical_ppm, chemical_ppm)`
"""
function compute_nitrogen_solubility_melt(
    P_Pa::Real, delta_IW::Real; Kh::Real=0.0603, C_nitride::Real=6.65e-7
)::@NamedTuple{total_ppm::Float64, physical_ppm::Float64, chemical_ppm::Float64}
    P_val = Float64(P_Pa)
    if !isfinite(P_val)
        throw(DomainError(P_val, "Pressure must be finite"))
    end
    d_IW = Float64(delta_IW)
    if !isfinite(d_IW) || abs(d_IW) > 50.0
        throw(DomainError(d_IW, "delta_IW must be finite and within [-50, 50]"))
    end
    Kh_val = Float64(Kh)
    if Kh_val <= 0.0 || !isfinite(Kh_val)
        throw(DomainError(Kh_val, "Henry coefficient Kh must be > 0 and finite"))
    end
    Cn_val = Float64(C_nitride)
    if Cn_val <= 0.0 || !isfinite(Cn_val)
        throw(DomainError(Cn_val, "Nitride capacity C_nitride must be > 0 and finite"))
    end

    if P_val <= 0.0
        return (total_ppm=0.0, physical_ppm=0.0, chemical_ppm=0.0)
    end

    # Pore fluid pressure converted to bar for gas fugacity
    f_N2 = P_val * 1.0e-5
    physical_ppm = Kh_val * f_N2

    # Chemical nitride scaling relative to iron-wüstite buffer
    fO2_ratio = 10.0^d_IW
    chemical_ppm = (Cn_val * 1.0e4) * sqrt(f_N2) * (fO2_ratio)^(-0.75)
    total_ppm = physical_ppm + chemical_ppm

    return (total_ppm=total_ppm, physical_ppm=physical_ppm, chemical_ppm=chemical_ppm)
end

function compute_nitrogen_solubility_melt(
    P_Pa::Real; delta_IW::Real=0.0, Kh::Real=0.0603, C_nitride::Real=6.65e-7
)::@NamedTuple{total_ppm::Float64, physical_ppm::Float64, chemical_ppm::Float64}
    return compute_nitrogen_solubility_melt(P_Pa, delta_IW; Kh=Kh, C_nitride=C_nitride)
end

"""
Compute devolatilization yield of primordial organic nitrogen as a function of temperature.

$(SIGNATURES)

Models thermal decomposition of organic nitrogen matter via a logistic sigmoid:
    yield = inv(1 + exp(-(T - T_devol) / ΔT))

# Arguments
- `T_K`: Temperature [K]

# Keyword Arguments
- `T_devol`: Characteristic devolatilization midpoint temperature [K] (default: 550.0)
- `delta_T`: Transition temperature scale [K] (default: 50.0)

# Returns
- `yield`: Devolatilized nitrogen fraction in [0, 1]
"""
function compute_organic_nitrogen_yield(
    T_K::Real; T_devol::Real=550.0, delta_T::Real=50.0
)::Float64
    T_val = Float64(T_K)
    if T_val <= 0.0 || !isfinite(T_val)
        throw(DomainError(T_val, "Temperature must be > 0 and finite"))
    end
    Td = Float64(T_devol)
    if Td <= 0.0 || !isfinite(Td)
        throw(DomainError(Td, "T_devol must be > 0 and finite"))
    end
    dT = Float64(delta_T)
    if dT <= 0.0 || !isfinite(dT)
        throw(DomainError(dT, "delta_T must be > 0 and finite"))
    end

    arg = (T_val - Td) / dT
    # Clamp argument to prevent numerical underflow/overflow in exp
    if arg > 40.0
        return 1.0
    elseif arg < -40.0
        return 0.0
    end
    return inv(1.0 + exp(-arg))
end

"""
Compute equilibrium dissolved molecular hydrogen (H2) solubility in silicate melt.

$(SIGNATURES)

Calculates dissolved H2 concentration under reducing magmatic conditions:
- `:hirschmann2012`: Hirschmann et al. (2012) synthetic basalt fit:
    log10(X_H2 [ppmw]) = 1.1008 + 0.5241 * log10(p_H2 [bar])
- `:gaillard2003`: Gaillard et al. (2003) power law fit:
    X_H2 [ppmw] = 0.163 * (p_H2 [bar])^1.252

# Arguments
- `p_H2_Pa`: Partial pressure of H2 [Pa]

# Keyword Arguments
- `law`: Formulation (`:hirschmann2012` or `:gaillard2003`)

# Returns
- `ppmw`: Dissolved H2 concentration in melt [ppmw]
"""
function compute_h2_solubility_melt(p_H2_Pa::Real; law::Symbol=:hirschmann2012)::Float64
    p_val = Float64(p_H2_Pa)
    if !isfinite(p_val)
        throw(DomainError(p_val, "Partial pressure of H2 must be finite"))
    end
    if p_val <= 0.0
        return 0.0
    end
    p_bar = p_val * 1.0e-5
    if law === :hirschmann2012
        return 10.0^(1.10083602 + 0.52413928 * log10(p_bar))
    elseif law === :gaillard2003
        return 0.163 * (p_bar^1.252)
    else
        throw(ArgumentError("Unknown H2 solubility law: $law"))
    end
end

"""
Compute equilibrium nitrogen solubility in silicate melt using Dasgupta et al. (2022).

$(SIGNATURES)

Partitions nitrogen into physical molecular dissolution (N2) and chemical nitride dissolution (N3-)
incorporating temperature, total pressure, redox state, and melt composition:
    w_chem [ppmw] = sqrt(p_N2 [GPa]) * exp(5908.0 * sqrt(p_tot [GPa]) / T - 1.6 * ΔIW)
    w_phys [ppmw] = p_N2 [GPa] * exp(4.67 + 7.11 * x_SiO2 - 13.06 * x_Al2O3 - 120.67 * x_TiO2)
    w_total = w_chem + w_phys

# Arguments
- `p_N2_Pa`: Partial pressure of N2 [Pa]
- `p_total_Pa`: Total pressure [Pa]
- `T_K`: Melt temperature [K]
- `delta_IW`: Oxygen fugacity offset relative to IW buffer [log10 units]

# Keyword Arguments
- `x_SiO2`: Silicate melt SiO2 mole fraction (default: 0.56, Earth/chondritic mantle)
- `x_Al2O3`: Silicate melt Al2O3 mole fraction (default: 0.11)
- `x_TiO2`: Silicate melt TiO2 mole fraction (default: 0.01)

# Returns
- `NamedTuple`: `(; total_ppm, physical_ppm, chemical_ppm)`
"""
function compute_nitrogen_solubility_dasgupta(
    p_N2_Pa::Real,
    p_total_Pa::Real,
    T_K::Real,
    delta_IW::Real;
    x_SiO2::Real=0.56,
    x_Al2O3::Real=0.11,
    x_TiO2::Real=0.01,
)::@NamedTuple{total_ppm::Float64, physical_ppm::Float64, chemical_ppm::Float64}
    p_val = Float64(p_N2_Pa)
    if !isfinite(p_val)
        throw(DomainError(p_val, "p_N2 must be finite"))
    end
    p_tot = Float64(p_total_Pa)
    if !isfinite(p_tot)
        throw(DomainError(p_tot, "p_total must be finite"))
    end
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    d_IW = Float64(delta_IW)
    if !isfinite(d_IW) || abs(d_IW) > 50.0
        throw(DomainError(d_IW, "delta_IW must be finite and within [-50, 50]"))
    end
    for (nm, v) in (("x_SiO2", x_SiO2), ("x_Al2O3", x_Al2O3), ("x_TiO2", x_TiO2))
        fv = Float64(v)
        if fv < 0.0 || fv > 1.0 || !isfinite(fv)
            throw(DomainError(fv, "$nm must be in [0, 1] and finite"))
        end
    end

    if p_val <= 0.0
        return (total_ppm=0.0, physical_ppm=0.0, chemical_ppm=0.0)
    end

    pN2_GPa = p_val * 1.0e-9
    ptot_GPa = max(p_tot, 0.0) * 1.0e-9

    chem_exp = (5908.0 * sqrt(max(ptot_GPa, 1.0e-15))) / T - 1.6 * d_IW
    chem_exp_clamped = clamp(chem_exp, -100.0, 100.0)
    chemical_ppm = sqrt(pN2_GPa) * exp(chem_exp_clamped)

    phys_prefactor = exp(
        4.67 + 7.11 * Float64(x_SiO2) - 13.06 * Float64(x_Al2O3) - 120.67 * Float64(x_TiO2)
    )
    physical_ppm = pN2_GPa * phys_prefactor

    total_ppm = physical_ppm + chemical_ppm
    return (total_ppm=total_ppm, physical_ppm=physical_ppm, chemical_ppm=chemical_ppm)
end

"""
Check the CO partial pressure before conversion to bar or application of a graphite cap.

# Arguments
- `p_CO_Pa`: Partial pressure of CO [Pa].

# Returns
- `Float64`: Partial pressure of CO [Pa].

# Throws
- `DomainError`: If the pressure is negative or its `Float64` value is not finite.
"""
function _checked_co_pressure(p_CO_Pa::Real)::Float64
    p_CO_Pa < 0 && throw(DomainError(p_CO_Pa, "p_CO must be nonnegative"))
    p_co = Float64(p_CO_Pa)
    isfinite(p_co) || throw(DomainError(p_CO_Pa, "p_CO must be finite"))
    return p_co
end

"""
Compute equilibrium dissolved carbon monoxide (CO) in silicate melt.

$(SIGNATURES)

- `:armstrong2015`: Armstrong et al. (2015, Eq. 10) mafic melt, dissolved carbon without carbonate:
    log10(X_C [ppmw]) = -0.738 + 0.876 * log10(p_CO [bar]) - 5.44e-5 * p_tot [bar] -> X_CO = X_C * (28.010 / 12.011)
- `:yoshioka2019_morb`: Yoshioka et al. (2019) MORB basalt at graphite saturation:
    X_C [wt%] = 10^(-5.20 + 0.80 * log10(p_CO [bar])) -> X_CO [ppmw] = X_C * 1e4 * (28.010 / 12.011)

# Arguments
- `p_CO_Pa`: Partial pressure of CO [Pa]
- `p_total_Pa`: Total pressure [Pa]

# Keyword Arguments
- `law`: Formulation (`:armstrong2015` or `:yoshioka2019_morb`)

# Returns
- `ppmw`: Dissolved CO concentration in melt [ppmw]

# Throws
- `DomainError`: If `p_CO_Pa` is negative or not finite, or `p_total_Pa` is not finite.
- `ArgumentError`: If `law` is unknown.
"""
function compute_co_solubility_melt(
    p_CO_Pa::Real, p_total_Pa::Real; law::Symbol=:armstrong2015
)::Float64
    p_co = _checked_co_pressure(p_CO_Pa)
    p_tot = Float64(p_total_Pa)
    if !isfinite(p_tot)
        throw(DomainError(p_tot, "p_total must be finite"))
    end
    if law !== :armstrong2015 && law !== :yoshioka2019_morb
        throw(ArgumentError("Unknown CO solubility law: $law"))
    end
    if iszero(p_co)
        return 0.0
    end
    p_co_bar = p_co * 1.0e-5
    p_tot_bar = max(p_tot, 0.0) * 1.0e-5

    if law === :armstrong2015
        c_ppm = 10.0^(-0.738 + 0.876 * log10(p_co_bar) - 5.44e-5 * p_tot_bar)
    else
        c_ppm = 10.0^(-5.20 + 0.80 * log10(p_co_bar)) * 1.0e4
    end
    return c_ppm * (M_CO / M_C)
end

"""
Compute equilibrium dissolved methane (CH4) in silicate melt.

$(SIGNATURES)

Ardia et al. (2013) haplobasalt fit under strongly reducing conditions:
    X_CH4 [ppmw] = p_CH4 [GPa] * exp(4.93 - 1.93 * p_tot [GPa])

# Arguments
- `p_CH4_Pa`: Partial pressure of CH4 [Pa]
- `p_total_Pa`: Total pressure [Pa]

# Keyword Arguments
- `law`: Formulation (`:ardia2013`)

# Returns
- `ppmw`: Dissolved CH4 concentration in melt [ppmw]

# Throws
- `DomainError`: If either pressure is not finite.
- `ArgumentError`: If `law` is unknown.
"""
function compute_ch4_solubility_melt(
    p_CH4_Pa::Real, p_total_Pa::Real; law::Symbol=:ardia2013
)::Float64
    p_ch4 = Float64(p_CH4_Pa)
    if !isfinite(p_ch4)
        throw(DomainError(p_ch4, "p_CH4 must be finite"))
    end
    p_tot = Float64(p_total_Pa)
    if !isfinite(p_tot)
        throw(DomainError(p_tot, "p_total must be finite"))
    end
    if law !== :ardia2013
        throw(ArgumentError("Unknown CH4 solubility law: $law"))
    end
    if p_ch4 <= 0.0
        return 0.0
    end
    p_ch4_gpa = p_ch4 * 1.0e-9
    p_tot_gpa = max(p_tot, 0.0) * 1.0e-9

    return p_ch4_gpa * exp(4.93 - 1.93 * p_tot_gpa)
end

"""
Compute equilibrium dissolved carbon dioxide (CO2) in silicate melt as carbonate.

$(SIGNATURES)

Dixon et al. (1995) MORB basalt fit:
    x = 3.8e-7 * p_CO2 [bar] * exp(-23.0 * (p_CO2 [bar] - 1.0) / (83.15 * T [K]))
    X_CO2 [ppmw] = 1e4 * (4400.0 * x) / (36.6 - 44.0 * x)

# Arguments
- `p_CO2_Pa`: Partial pressure of CO2 [Pa]
- `T_K`: Melt temperature [K]

# Keyword Arguments
- `law`: Formulation (`:dixon1995`)

# Returns
- `ppmw`: Dissolved CO2 concentration in melt [ppmw]

# Throws
- `DomainError`: If the pressure is not finite, the temperature is not positive and
  finite, or the carbonate mole fraction reaches or exceeds the pole of the fit.
- `ArgumentError`: If `law` is unknown.
"""
function compute_co2_solubility_melt(
    p_CO2_Pa::Real, T_K::Real; law::Symbol=:dixon1995
)::Float64
    p_co2 = Float64(p_CO2_Pa)
    if !isfinite(p_co2)
        throw(DomainError(p_co2, "p_CO2 must be finite"))
    end
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    if law !== :dixon1995
        throw(ArgumentError("Unknown CO2 solubility law: $law"))
    end
    if p_co2 <= 0.0
        return 0.0
    end
    p_co2_bar = p_co2 * 1.0e-5

    x = 3.8e-7 * p_co2_bar * exp(-23.0 * (p_co2_bar - 1.0) / (83.15 * T))
    denom = 36.6 - 44.0 * x
    if denom <= 0.0
        throw(DomainError(denom, "CO2 mole fraction exceeds Dixon (1995) denominator pole"))
    end
    return 1.0e4 * (4400.0 * x) / denom
end

"""
Compute equilibrium dissolved carbon in silicate melt under reducing conditions.

$(SIGNATURES)

Partitions dissolved carbon into CO (Armstrong et al. 2015), CH4 (Ardia et al. 2013),
and CO2 (Dixon et al. 1995). If `graphite_saturation` is true, caps CO and CO2 partial
pressures at graphite saturation fugacities calculated via `compute_graphite_saturation_fugacity`.

# Arguments
- `p_CO_Pa`: Partial pressure of CO [Pa]
- `p_CH4_Pa`: Partial pressure of CH4 [Pa]
- `p_CO2_Pa`: Partial pressure of CO2 [Pa]
- `p_total_Pa`: Total pressure [Pa]
- `T_K`: Melt temperature [K]

# Keyword Arguments
- `co_law`: Law for CO (default: `:armstrong2015`)
- `ch4_law`: Law for CH4 (default: `:ardia2013`)
- `co2_law`: Law for CO2 (default: `:dixon1995`)
- `graphite_saturation`: Whether to enforce graphite saturation ceiling (default: false)
- `delta_IW`: Oxygen fugacity offset relative to IW buffer [log10 units] (default: 0.0)

# Returns
- `NamedTuple`: `(; total_ppm, co_ppm, ch4_ppm, co2_ppm)`

# Throws
- `DomainError`: If `p_CO_Pa` is negative, a pressure is not finite, the temperature
  is not positive and finite, or the graphite or carbonate calculation is out of range.
- `ArgumentError`: If any solubility law is unknown.
"""
function compute_carbon_solubility_melt(
    p_CO_Pa::Real,
    p_CH4_Pa::Real,
    p_CO2_Pa::Real,
    p_total_Pa::Real,
    T_K::Real;
    co_law::Symbol=:armstrong2015,
    ch4_law::Symbol=:ardia2013,
    co2_law::Symbol=:dixon1995,
    graphite_saturation::Bool=false,
    delta_IW::Real=0.0,
)::@NamedTuple{total_ppm::Float64, co_ppm::Float64, ch4_ppm::Float64, co2_ppm::Float64}
    p_co = _checked_co_pressure(p_CO_Pa)
    p_co2 = Float64(p_CO2_Pa)
    isfinite(p_co2) || throw(DomainError(p_CO2_Pa, "p_CO2 must be finite"))
    if graphite_saturation
        log10_fO2 = compute_iron_wustite_fO2(T_K; delta_IW=delta_IW)
        gr = compute_graphite_saturation_fugacity(T_K, log10_fO2)
        p_co = min(p_co, gr.f_CO_max_bar * 1.0e5)
        p_co2 = min(p_co2, gr.f_CO2_max_bar * 1.0e5)
    end
    co = compute_co_solubility_melt(p_co, p_total_Pa; law=co_law)
    ch4 = compute_ch4_solubility_melt(p_CH4_Pa, p_total_Pa; law=ch4_law)
    co2 = compute_co2_solubility_melt(p_co2, T_K; law=co2_law)
    total_c = co * (M_C / M_CO) + ch4 * (M_C / M_CH4) + co2 * (M_C / M_CO2)
    return (total_ppm=total_c, co_ppm=co, ch4_ppm=ch4, co2_ppm=co2)
end

"""
Compute composite dissolved carbon concentration in silicate melt from total pressure and speciation.

$(SIGNATURES)

# Arguments
- `p_total_Pa`: Total pressure [Pa]
- `T_K`: Temperature [K]
- `delta_IW`: Oxygen fugacity offset relative to IW buffer [log10 units] (default: 0.0)

# Keyword Arguments
- `co_law`: Law for CO solubility (default: `:armstrong2015`)
- `ch4_law`: Law for CH4 solubility (default: `:ardia2013`)
- `co2_law`: Law for CO2 solubility (default: `:dixon1995`)
- `graphite_saturation`: Whether to enforce graphite saturation ceiling (default: false)

# Returns
- `NamedTuple`: `(; total_ppm, co_ppm, ch4_ppm, co2_ppm)`

# Throws
- `DomainError`: If the pressure is not finite, the temperature is not positive and
  finite, or `delta_IW` is not finite or lies outside `[-50, 50]`.
- `ArgumentError`: If any solubility law is unknown.
"""
function compute_carbon_solubility_melt(
    p_total_Pa::Real,
    T_K::Real,
    delta_IW::Real=0.0;
    co_law::Symbol=:armstrong2015,
    ch4_law::Symbol=:ardia2013,
    co2_law::Symbol=:dixon1995,
    graphite_saturation::Bool=false,
)::@NamedTuple{total_ppm::Float64, co_ppm::Float64, ch4_ppm::Float64, co2_ppm::Float64}
    p_tot = Float64(p_total_Pa)
    spec = solve_chnos_speciation(
        p_tot, T_K, delta_IW; graphite_saturation=graphite_saturation
    )
    return compute_carbon_solubility_melt(
        spec.p_CO_Pa,
        spec.p_CH4_Pa,
        spec.p_CO2_Pa,
        p_tot,
        T_K;
        co_law=co_law,
        ch4_law=ch4_law,
        co2_law=co2_law,
        graphite_saturation=graphite_saturation,
        delta_IW=delta_IW,
    )
end

"""
Compute maximum carbon fugacities at graphite saturation (a_C = 1).

$(SIGNATURES)

The formation of CO from graphite and oxygen uses the NIST-JANAF C-093 fit.
Oxidation of this CO gives the saturation pressure of CO2 with the same
equilibrium constant as in the gas (C-095 minus C-093).
Both fits use the nearest endpoint outside 300 to 2400 K.

# Arguments
- `T_K`: Melt temperature [K]
- `log10_fO2`: log10 of oxygen fugacity [bar]

# Returns
- `NamedTuple`: `(; f_CO_max_bar, f_CO2_max_bar)` in bar.

# Throws
- `DomainError`: Nonpositive temperature or nonfinite input.
"""
function compute_graphite_saturation_fugacity(
    T_K::Real, log10_fO2::Real
)::@NamedTuple{f_CO_max_bar::Float64, f_CO2_max_bar::Float64}
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    lfO2 = Float64(log10_fO2)
    if !isfinite(lfO2)
        throw(DomainError(lfO2, "log10_fO2 must be finite"))
    end

    T = clamp(T, 300.0, 2400.0)
    log_co = 5635.6979 / T + 4.8187768 - 0.2373467 * log(T / 1000.0) + 0.5 * lfO2
    log_co2 = log_co + log10_gas_constant(:CO2, T) + 0.5 * lfO2

    return (f_CO_max_bar=10.0^log_co, f_CO2_max_bar=10.0^log_co2)
end

"""
Compute equilibrium dissolved sulfur in silicate melt.

$(SIGNATURES)

Calculates dissolved sulfur concentration under reducing-to-oxidizing conditions:
- `:boulliung2023`: Boulliung & Wood (2022, 2023) sulfide capacity (and optional sulfate capacity):
    log10(C_S2-) = 0.225 - slope_S2- / T
    S_sulfide [wt%] = C_S2- * sqrt(p_S2 [bar] / f_O2 [bar])
    log10(C_S6+) = -12.948 + slope_S6+ / T
    S_sulfate [wt%] = C_S6+ * p_S2^0.5 * f_O2^1.5 (bar), as sulfur and not as SO4
- `:gaillard2022`: Gaillard et al. (2022) basaltic melt sulfide capacity:
    ln(S [ppmw]) = 13.8426 - 26476.0 / T + 0.124 * x_FeO + 0.5 * ln(p_S2 [bar] / f_O2 [bar])

# Arguments
- `p_S2_Pa`: Partial pressure of S2 [Pa]
- `T_K`: Melt temperature [K]
- `delta_IW`: Oxygen fugacity offset relative to IW buffer [log10 units]

# Keyword Arguments
- `law`: Formulation (`:boulliung2023` or `:gaillard2022`)
- `sulfide_melt`: Melt composition for Boulliung (`:basalt`, `:andesite`, `:trachybasalt`)
- `include_sulfate`: Whether to add sulfate capacity (relevant above IW+2)
- `x_FeO`: Melt FeO content [wt%] (default: 10.0)
- `scss_active`: Whether to enforce SCSS saturation limit (default: false)
- `p_total_Pa`: Total pressure for SCSS [Pa] (default: 0.0)
- `scss_law`: SCSS formulation (`:smythe2017` or `:oneill2002`)

# Returns
- `S_ppm`: Dissolved sulfur concentration in melt [ppmw]
"""
function compute_sulfur_solubility_melt(
    p_S2_Pa::Real,
    T_K::Real,
    delta_IW::Real;
    law::Symbol=:boulliung2023,
    sulfide_melt::Symbol=:basalt,
    include_sulfate::Bool=false,
    x_FeO::Real=10.0,
    scss_active::Bool=false,
    p_total_Pa::Real=0.0,
    scss_law::Symbol=:smythe2017,
)::Float64
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    d_IW = Float64(delta_IW)
    if !isfinite(d_IW) || abs(d_IW) > 50.0
        throw(DomainError(d_IW, "delta_IW must be finite and within [-50, 50]"))
    end
    p_s2 = Float64(p_S2_Pa)
    if !isfinite(p_s2)
        throw(DomainError(p_s2, "p_S2 must be finite"))
    end
    p_s2_bar = max(p_s2, 0.0) * 1.0e-5
    if p_s2_bar < 1.0e-20
        return 0.0
    end
    x_fe = Float64(x_FeO)
    if !isfinite(x_fe)
        throw(DomainError(x_fe, "x_FeO must be finite"))
    end

    log10_fO2 = compute_iron_wustite_fO2(T; delta_IW=d_IW)
    fO2_bar = 10.0^log10_fO2

    s_ppm = if law === :boulliung2023
        slope_s2 = if sulfide_melt === :basalt
            8045.7465
        elseif sulfide_melt === :andesite
            8921.0927
        elseif sulfide_melt === :trachybasalt
            7842.5
        else
            throw(ArgumentError("Unknown sulfide_melt: $sulfide_melt"))
        end
        logC_s2 = 0.225 - slope_s2 / T
        s_wtp = 10.0^(logC_s2 - 0.5 * (log10_fO2 - log10(p_s2_bar)))
        s_base = s_wtp * 1.0e4

        if include_sulfate
            slope_s6 = if sulfide_melt === :basalt
                32333.5635
            elseif sulfide_melt === :andesite
                31586.2393
            elseif sulfide_melt === :trachybasalt
                32446.366
            end
            logC_s6 = -12.948 + slope_s6 / T
            s6_wtp = 10.0^(logC_s6 + 0.5 * log10(p_s2_bar) + 1.5 * log10_fO2)
            s_base += s6_wtp * 1.0e4
        end
        s_base
    elseif law === :gaillard2022
        ln_s = 13.8426 - 26476.0 / T + 0.124 * x_fe + 0.5 * log(p_s2_bar / fO2_bar)
        exp(ln_s)
    else
        throw(ArgumentError("Unknown sulfur solubility law: $law"))
    end

    if scss_active
        cap = compute_scss(T, p_total_Pa; x_FeO=x_fe, law=scss_law)
        return min(s_ppm, cap)
    end
    return s_ppm
end

"""
Compute Sulfur Content at Sulfide Saturation (SCSS) in silicate melt.

$(SIGNATURES)

Calculates the maximum dissolved sulfur content before an immiscible Fe-S sulfide liquid
exsolves (O'Neill & Mavrogenes 2002; Fortin et al. 2015; Smythe et al. 2017):
- `:smythe2017`: Smythe et al. (2017) pressure-dependent formulation:
    ln(SCSS [ppmw]) = 7.50 - 4500.0 / T + 0.90 * ln(max(0.1, x_FeO)) - 2.5e-4 * (P_tot [bar] / T)
- `:oneill2002`: O'Neill & Mavrogenes (2002) 1-bar baseline:
    ln(SCSS [ppmw]) = 7.50 - 4500.0 / T + 0.90 * ln(max(0.1, x_FeO))

# Arguments
- `T_K`: Melt temperature [K]
- `p_total_Pa`: Total pressure [Pa]

# Keyword Arguments
- `x_FeO`: Silicate melt FeO content [wt%] (default: 10.0)
- `law`: SCSS formulation (`:smythe2017` or `:oneill2002`)

# Returns
- `scss_ppm`: Maximum dissolved sulfur in melt [ppmw]
"""
function compute_scss(
    T_K::Real, p_total_Pa::Real; x_FeO::Real=10.0, law::Symbol=:smythe2017
)::Float64
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    p_tot = Float64(p_total_Pa)
    if !isfinite(p_tot)
        throw(DomainError(p_tot, "p_total must be finite"))
    end
    x_fe = Float64(x_FeO)
    if x_fe < 0.0 || !isfinite(x_fe)
        throw(DomainError(x_fe, "x_FeO must be >= 0 and finite"))
    end
    p_bar = max(p_tot, 0.0) * 1.0e-5
    fe_term = log(max(x_fe, 0.1))

    if law === :smythe2017
        ln_scss = 7.50 - 4500.0 / T + 0.90 * fe_term - 2.5e-4 * (p_bar / T)
        return exp(ln_scss)
    elseif law === :oneill2002
        ln_scss = 7.50 - 4500.0 / T + 0.90 * fe_term
        return exp(ln_scss)
    else
        throw(ArgumentError("Unknown SCSS law: $law"))
    end
end

"""
Compute the thermodynamic volatile retention floor [ppmw] in nominally anhydrous minerals (NAMs)
and refractory solid phases for species `species` (`:H2O`, `:C`, `:N`, `:S`) at temperature `T_val` [K],
melt fraction `F_melt` [-], and pressure `P_val` [Pa].

$(SIGNATURES)

# Details
- For water (`:H2O`): models hydroxyl defect retention in nominally anhydrous minerals (olivine,
  pyroxene) following Hirschmann et al. (2006) and Peslier et al. (2017).
- For carbon (`:C`): models refractory graphite and interstitial carbon retention in the solid
  silicate lattice following Shcheka et al. (2006) and Hirschmann (2018).
- For nitrogen (`:N`): models lattice-bound nitrogen and refractory nitride retention (Li et al. 2013).
- For sulfur (`:S`): models monosulfide solid solution (MSS) and refractory sulfide retention.

# Retention Laws (`cfg.retention_law`):
- `:constant_floor`: returns constant retention floor `cfg.<species>_retention_ppm`.
- `:nams_exponential`: near/below `T_solidus_ref`, returns baseline floor; for `T > T_solidus_ref`,
  decays exponentially as `C_ret0 * exp(-(T - T_solidus_ref) / dT_retention)`.
- `:linear_melt_blend`: scales as `C_ret0 * max(0.0, 1.0 - F_melt)`.

# Returns
- `C_ret_ppm::Float64`: Retained volatile concentration in solid matrix [ppmw]
"""
function compute_volatile_retention_floor(
    T_val::Real, species::Symbol, cfg::RetentionConfig; F_melt::Real=0.0, P_val::Real=0.0
)::Float64
    if !cfg.active
        return 0.0
    end
    if !isfinite(Float64(T_val)) || Float64(T_val) < 0.0
        throw(
            DomainError(
                T_val, "Temperature T_val must be non-negative and finite, got $T_val K"
            ),
        )
    end
    if !isfinite(Float64(F_melt)) || Float64(F_melt) < 0.0
        throw(
            DomainError(
                F_melt, "Melt fraction F_melt must be non-negative and finite, got $F_melt"
            ),
        )
    end
    if !isfinite(Float64(P_val)) || Float64(P_val) < 0.0
        throw(
            DomainError(
                P_val, "Pressure P_val must be non-negative and finite, got $P_val Pa"
            ),
        )
    end
    T_k = Float64(T_val)
    F_m = min(1.0, Float64(F_melt))

    C_base = if species === :H2O
        cfg.h2o_retention_ppm
    elseif species === :C
        cfg.carbon_retention_ppm
    elseif species === :N
        cfg.nitrogen_retention_ppm
    elseif species === :S
        cfg.sulfur_retention_ppm
    else
        throw(
            ArgumentError(
                "Unknown volatile species for retention floor: $species. Expected :H2O, :C, :N, or :S.",
            ),
        )
    end

    if C_base <= 0.0
        return 0.0
    end

    if cfg.retention_law === :constant_floor
        return C_base
    elseif cfg.retention_law === :linear_melt_blend
        return C_base * max(0.0, 1.0 - F_m)
    elseif cfg.retention_law === :nams_exponential
        T_sol = cfg.T_solidus_ref
        dT = cfg.dT_retention
        if T_k <= T_sol
            return C_base
        else
            arg = -(T_k - T_sol) / dT
            return C_base * exp(clamp(arg, -40.0, 0.0))
        end
    else
        throw(ArgumentError("Unknown retention_law: $(cfg.retention_law)"))
    end
end

"""
Compute water retention floor in nominally anhydrous minerals [ppmw].
"""
compute_h2o_retention_floor(
    T_val::Real, cfg::RetentionConfig; F_melt::Real=0.0, P_val::Real=0.0
)::Float64 = compute_volatile_retention_floor(T_val, :H2O, cfg; F_melt=F_melt, P_val=P_val)

"""
Compute carbon retention floor in refractory solid phases [ppmw].
"""
compute_carbon_retention_floor(
    T_val::Real, cfg::RetentionConfig; F_melt::Real=0.0, P_val::Real=0.0
)::Float64 = compute_volatile_retention_floor(T_val, :C, cfg; F_melt=F_melt, P_val=P_val)

"""
Compute nitrogen retention floor in mineral lattice and nitrides [ppmw].
"""
compute_nitrogen_retention_floor(
    T_val::Real, cfg::RetentionConfig; F_melt::Real=0.0, P_val::Real=0.0
)::Float64 = compute_volatile_retention_floor(T_val, :N, cfg; F_melt=F_melt, P_val=P_val)

"""
Compute sulfur retention floor in solid sulfides and MSS [ppmw].
"""
compute_sulfur_retention_floor(
    T_val::Real, cfg::RetentionConfig; F_melt::Real=0.0, P_val::Real=0.0
)::Float64 = compute_volatile_retention_floor(T_val, :S, cfg; F_melt=F_melt, P_val=P_val)

"""
Apply retention floors to mobile volatile concentrations during exsolution.
"""
function _apply_exsolution_retention_floors(
    T_val::Float64,
    P_val::Float64,
    F_m::Float64,
    w_H2O::Float64,
    C_C::Float64,
    C_N::Float64,
    C_S::Float64,
    ret_cfg::RetentionConfig,
)
    C_ret_H2O_ppm = compute_h2o_retention_floor(T_val, ret_cfg; F_melt=F_m, P_val=P_val)
    w_ret_act_H2O = min(w_H2O, C_ret_H2O_ppm * 1.0e-6)
    w_H2O_mob = max(0.0, w_H2O - w_ret_act_H2O)

    C_ret_N = compute_nitrogen_retention_floor(T_val, ret_cfg; F_melt=F_m, P_val=P_val)
    C_ret_act_N = min(C_N, C_ret_N)
    C_N_mob = max(0.0, C_N - C_ret_act_N)

    C_ret_C = compute_carbon_retention_floor(T_val, ret_cfg; F_melt=F_m, P_val=P_val)
    C_ret_act_C = min(C_C, C_ret_C)
    C_C_mob = max(0.0, C_C - C_ret_act_C)

    C_ret_S = compute_sulfur_retention_floor(T_val, ret_cfg; F_melt=F_m, P_val=P_val)
    C_ret_act_S = min(C_S, C_ret_S)
    C_S_mob = max(0.0, C_S - C_ret_act_S)

    return (
        w_ret_act_H2O=w_ret_act_H2O,
        w_H2O_mob=w_H2O_mob,
        C_ret_act_N=C_ret_act_N,
        C_N_mob=C_N_mob,
        C_ret_act_C=C_ret_act_C,
        C_C_mob=C_C_mob,
        C_ret_act_S=C_ret_act_S,
        C_S_mob=C_S_mob,
    )
end

"""
Estimate speciation S2 partial pressure for sulfur solubility in volatile exsolution.
"""
function _estimate_exsolution_p_S2(
    P_val::Float64,
    T_val::Float64,
    d_IW::Float64,
    w_H2O_mob::Float64,
    C_C_mob::Float64,
    C_N_mob::Float64,
    C_S_mob::Float64;
    carbon_active::Bool=false,
    graphite_saturation::Bool=true,
)::Float64
    if P_val <= 0.0
        return 0.0
    end
    mol_H_est = 2.0 * (w_H2O_mob / M_H2O)
    mol_C_est = (carbon_active ? (C_C_mob * 1.0e-6) : 0.0) / M_C
    mol_N_est = (C_N_mob * 1.0e-6) / M_N
    mol_S_est = (C_S_mob * 1.0e-6) / M_S
    mol_tot_est = mol_H_est + mol_C_est + mol_N_est + mol_S_est
    z_H_est, z_C_est, z_N_est, z_S_est = if mol_tot_est > 0.0
        (
            mol_H_est / mol_tot_est,
            mol_C_est / mol_tot_est,
            mol_N_est / mol_tot_est,
            mol_S_est / mol_tot_est,
        )
    else
        (0.80, 0.15, 0.03, 0.02)
    end
    spec_pre = solve_chnos_speciation(
        P_val,
        T_val,
        d_IW;
        z_H=z_H_est,
        z_C=z_C_est,
        z_N=z_N_est,
        z_S=z_S_est,
        graphite_saturation=graphite_saturation,
    )
    return spec_pre.p_S2_Pa
end

"""
Compute equilibrium volatile exsolution from silicate melt for H-C-N-S volatile species.

$(SIGNATURES)

When silicate melting occurs (`F_melt > 0`), dissolved volatiles partition into the melt phase.
If the volatile concentration in the melt exceeds the saturation solubility at local pore pressure `P_Pa`
and temperature `T_K`, the excess volatile mass exsolves into the pore fluid phase.
When retention floor modeling is active, exsolution is bounded by the mobile excess above the solid
retention floor, preventing unphysical total dehydration or decarbonation.

# Arguments
- `F_melt`: Silicate melt volume/mass fraction in [0, 1]
- `P_Pa`: Local pore fluid / ambient pressure [Pa]
- `T_K`: Local temperature [K]
- `w_H2O_bulk`: Bulk rock water mass fraction [-] (e.g. 0.01 for 1 wt%)
- `C_C_bulk_ppm`: Bulk rock carbon concentration [ppm]
- `C_N_bulk_ppm`: Bulk rock nitrogen concentration [ppm]
- `C_S_bulk_ppm`: Bulk rock sulfur concentration [ppm]
- `delta_IW`: Oxygen fugacity offset relative to IW buffer

# Keyword Arguments
- `water_law`: Water solubility law (default: `:burnham_dixon`)
- `water_As`: Water solubility coefficient (default: 0.40)
- `carbon_active`: Whether carbon solubility is modeled (default: false)
- `co_law`: Carbon monoxide solubility law (default: `:armstrong2015`)
- `ch4_law`: Methane solubility law (default: `:ardia2013`)
- `co2_law`: Carbon dioxide solubility law (default: `:dixon1995`)
- `nitrogen_law`: Nitrogen solubility law (default: `:dasgupta2022`)
- `nitrogen_henry`: Nitrogen Henry coefficient (default: 0.0603)
- `nitrogen_nitride`: Nitrogen nitride capacity (default: 6.65e-7)
- `sulfur_active`: Whether sulfur solubility is modeled (default: false)
- `sulfide_law`: Sulfide solubility law (default: `:boulliung2023`)
- `graphite_saturation`: Whether carbon is capped at graphite saturation (default: true)
- `retention_active`: Whether thermodynamic volatile retention floors are active (default: false)
- `retention_cfg`: RetentionConfig struct (default: nothing)

# Returns
- `NamedTuple`:
  - `w_H2O_ex`: Exsolved water mass fraction [-]
  - `w_C_ex`: Exsolved carbon mass fraction [-]
  - `w_N_ex`: Exsolved nitrogen mass fraction [-]
  - `w_S_ex`: Exsolved sulfur mass fraction [-]
  - `w_total_ex`: Total exsolved volatile mass fraction [-]
  - `w_H2O_diss`: Retained dissolved water mass fraction [-]
  - `C_C_diss_ppm`: Retained dissolved carbon concentration [ppm]
  - `C_N_diss_ppm`: Retained dissolved nitrogen concentration [ppm]
  - `C_S_diss_ppm`: Retained dissolved sulfur concentration [ppm]
  - `z_H`, `z_C`, `z_N`, `z_S`: Elemental atom fractions of the exsolved gas
"""
function compute_volatile_exsolution(
    F_melt::Real,
    P_Pa::Real,
    T_K::Real,
    w_H2O_bulk::Real,
    C_C_bulk_ppm::Real,
    C_N_bulk_ppm::Real,
    C_S_bulk_ppm::Real,
    delta_IW::Real;
    water_law::Symbol=:burnham_dixon,
    water_As::Real=0.40,
    carbon_active::Bool=false,
    co_law::Symbol=:armstrong2015,
    ch4_law::Symbol=:ardia2013,
    co2_law::Symbol=:dixon1995,
    nitrogen_law::Symbol=:dasgupta2022,
    nitrogen_henry::Real=0.0603,
    nitrogen_nitride::Real=6.65e-7,
    sulfur_active::Bool=false,
    sulfide_law::Symbol=:boulliung2023,
    graphite_saturation::Bool=true,
    retention_active::Bool=false,
    retention_cfg::Union{Nothing,RetentionConfig}=nothing,
)::@NamedTuple{
    w_H2O_ex::Float64,
    w_C_ex::Float64,
    w_N_ex::Float64,
    w_S_ex::Float64,
    w_total_ex::Float64,
    w_H2O_diss::Float64,
    C_C_diss_ppm::Float64,
    C_N_diss_ppm::Float64,
    C_S_diss_ppm::Float64,
    z_H::Float64,
    z_C::Float64,
    z_N::Float64,
    z_S::Float64,
}
    F_m = clamp(Float64(F_melt), 0.0, 1.0)
    P_val = max(Float64(P_Pa), 0.0)
    T_val = Float64(T_K)
    d_IW = Float64(delta_IW)
    w_H2O = max(Float64(w_H2O_bulk), 0.0)
    C_C = max(Float64(C_C_bulk_ppm), 0.0)
    C_N = max(Float64(C_N_bulk_ppm), 0.0)
    C_S = max(Float64(C_S_bulk_ppm), 0.0)

    if F_m <= 0.0 || T_val <= 0.0
        return (
            w_H2O_ex=0.0,
            w_C_ex=0.0,
            w_N_ex=0.0,
            w_S_ex=0.0,
            w_total_ex=0.0,
            w_H2O_diss=w_H2O,
            C_C_diss_ppm=C_C,
            C_N_diss_ppm=C_N,
            C_S_diss_ppm=C_S,
            z_H=0.80,
            z_C=0.15,
            z_N=0.03,
            z_S=0.02,
        )
    end

    # Evaluate retention floors if retention active
    w_ret_act_H2O = 0.0
    w_H2O_mob = w_H2O
    C_ret_act_N = 0.0
    C_N_mob = C_N
    C_ret_act_C = 0.0
    C_C_mob = C_C
    C_ret_act_S = 0.0
    C_S_mob = C_S

    if retention_active && retention_cfg !== nothing && retention_cfg.active
        rf = _apply_exsolution_retention_floors(
            T_val, P_val, F_m, w_H2O, C_C, C_N, C_S, retention_cfg
        )
        w_ret_act_H2O = rf.w_ret_act_H2O
        w_H2O_mob = rf.w_H2O_mob
        C_ret_act_N = rf.C_ret_act_N
        C_N_mob = rf.C_N_mob
        C_ret_act_C = rf.C_ret_act_C
        C_C_mob = rf.C_C_mob
        C_ret_act_S = rf.C_ret_act_S
        C_S_mob = rf.C_S_mob
    end

    # 1. Water solubility
    S_H2O_wtpct = compute_water_solubility_melt(P_val; As=water_As, law=water_law)
    S_H2O_frac = S_H2O_wtpct * 0.01
    cap_H2O = F_m * S_H2O_frac
    w_H2O_ex = max(0.0, w_H2O_mob - cap_H2O)
    w_H2O_diss = w_ret_act_H2O + min(w_H2O_mob, cap_H2O)

    # 2. Nitrogen solubility
    S_N_res = if nitrogen_law === :dasgupta2022
        compute_nitrogen_solubility_dasgupta(P_val, P_val, T_val, d_IW)
    elseif nitrogen_law === :libourel2003
        compute_nitrogen_solubility_melt(
            P_val, d_IW; Kh=nitrogen_henry, C_nitride=nitrogen_nitride
        )
    else
        throw(
            ArgumentError(
                "Unknown nitrogen solubility law :$nitrogen_law. Supported laws: :dasgupta2022, :libourel2003",
            ),
        )
    end
    cap_N = F_m * S_N_res.total_ppm
    C_N_ex = max(0.0, C_N_mob - cap_N)
    C_N_diss = C_ret_act_N + min(C_N_mob, cap_N)
    w_N_ex = C_N_ex * 1.0e-6

    # 3. Carbon solubility
    w_C_ex = 0.0
    C_C_diss = C_C
    if carbon_active
        S_C_res = compute_carbon_solubility_melt(
            P_val,
            T_val,
            d_IW;
            co_law=co_law,
            ch4_law=ch4_law,
            co2_law=co2_law,
            graphite_saturation=graphite_saturation,
        )
        cap_C = F_m * S_C_res.total_ppm
        C_C_ex = max(0.0, C_C_mob - cap_C)
        C_C_diss = C_ret_act_C + min(C_C_mob, cap_C)
        w_C_ex = C_C_ex * 1.0e-6
    end

    # 4. Sulfur solubility
    w_S_ex = 0.0
    C_S_diss = C_S
    if sulfur_active
        p_S2 = _estimate_exsolution_p_S2(
            P_val,
            T_val,
            d_IW,
            w_H2O_mob,
            C_C_mob,
            C_N_mob,
            C_S_mob;
            carbon_active=carbon_active,
            graphite_saturation=graphite_saturation,
        )
        S_S_ppm = compute_sulfur_solubility_melt(
            p_S2, T_val, d_IW; law=sulfide_law, scss_active=true, p_total_Pa=P_val
        )
        cap_S = F_m * S_S_ppm
        C_S_ex = max(0.0, C_S_mob - cap_S)
        C_S_diss = C_ret_act_S + min(C_S_mob, cap_S)
        w_S_ex = C_S_ex * 1.0e-6
    end

    w_total_ex = w_H2O_ex + w_C_ex + w_N_ex + w_S_ex

    # Elemental atom counts of exsolved gas
    mol_H = 2.0 * (w_H2O_ex / M_H2O)
    mol_C = w_C_ex / M_C
    mol_N = w_N_ex / M_N
    mol_S = w_S_ex / M_S
    mol_tot = mol_H + mol_C + mol_N + mol_S

    z_H, z_C, z_N, z_S = if mol_tot > 0.0
        (mol_H / mol_tot, mol_C / mol_tot, mol_N / mol_tot, mol_S / mol_tot)
    else
        (0.80, 0.15, 0.03, 0.02)
    end

    return (
        w_H2O_ex=w_H2O_ex,
        w_C_ex=w_C_ex,
        w_N_ex=w_N_ex,
        w_S_ex=w_S_ex,
        w_total_ex=w_total_ex,
        w_H2O_diss=w_H2O_diss,
        C_C_diss_ppm=C_C_diss,
        C_N_diss_ppm=C_N_diss,
        C_S_diss_ppm=C_S_diss,
        z_H=z_H,
        z_C=z_C,
        z_N=z_N,
        z_S=z_S,
    )
end

"""
Evaluate homogeneous C-H-O-N-S partial pressures and log-pH2 derivative `dH/du` at `u = ln(pH2)`.

$(SIGNATURES)

# Arguments
- `u`: Natural logarithm of `H2` partial pressure in bar [-].
- `logK`: Log10 equilibrium constants for CH4, NH3 and H2S [-].
- `r_H`: Equilibrium `p_H2O / p_H2` ratio [-].
- `pC_tot`: Total atomic carbon pressure `n_C * A` when carbon is unbuffered [bar].
- `r_CO2`: Equilibrium `p_CO2 / p_CO` ratio [-].
- `p_CO_fixed`: Graphite-buffered `CO` partial pressure [bar].
- `pN_tot`: Total atomic nitrogen pressure `n_N * A` [bar].
- `pS_tot`: Total atomic sulfur pressure `n_S * A` [bar].
- `r_SO2`: Equilibrium `p_SO2 / sqrt(p_S2)` ratio [bar^0.5].
- `fixed_carbon`: If true, carbon monoxide is fixed at `p_CO_fixed`.

# Returns
- `NTuple{12,Float64}`: `(H_tot, dH_du, pH2, p_H2O, p_CO, p_CO2, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2)` in bar.
"""
@inline function _eval_hns_from_log_pH2(
    u::Float64,
    logK::NTuple{3,Float64},
    r_H::Float64,
    pC_tot::Float64,
    r_CO2::Float64,
    p_CO_fixed::Float64,
    pN_tot::Float64,
    pS_tot::Float64,
    r_SO2::Float64,
    fixed_carbon::Bool,
)
    logK_CH4, logK_NH3, logK_H2S = logK
    pH2 = exp(u)
    p_H2O = r_H * pH2
    log10_pH2 = u / log(10.0)
    log10_rH = log10(max(r_H, 1.0e-300))

    r_CH4 = 10.0^clamp(logK_CH4 + 2.0 * log10_pH2 - log10_rH, -300.0, 300.0)
    if fixed_carbon
        p_CO = p_CO_fixed
        p_CO2 = r_CO2 * p_CO_fixed
        p_CH4 = r_CH4 * p_CO_fixed
        dp_CH4_du = 2.0 * p_CH4
    elseif pC_tot > 0.0
        denom_C = 1.0 + r_CO2 + r_CH4
        p_CO = pC_tot / denom_C
        p_CO2 = r_CO2 * p_CO
        p_CH4 = pC_tot * (r_CH4 / denom_C)
        dp_CH4_du = 2.0 * pC_tot * r_CH4 * (1.0 + r_CO2) / (denom_C * denom_C)
    else
        p_CO = 0.0
        p_CO2 = 0.0
        p_CH4 = 0.0
        dp_CH4_du = 0.0
    end

    if pN_tot > 0.0
        r_NH3 = 10.0^clamp(logK_NH3 + 1.5 * log10_pH2, -150.0, 150.0)
        disc_N = hypot(r_NH3, sqrt(8.0 * pN_tot))
        denom_N = r_NH3 + disc_N
        u_N = denom_N > 0.0 ? (2.0 * pN_tot) / denom_N : 0.0
        p_N2 = u_N * u_N
        p_NH3 = min(pN_tot, r_NH3 * u_N)
        dp_NH3_du = if (disc_N > 0.0 && denom_N > 0.0)
            (1.5 * p_NH3 * (8.0 * pN_tot) / (disc_N * denom_N))
        else
            0.0
        end
    else
        p_N2 = 0.0
        p_NH3 = 0.0
        dp_NH3_du = 0.0
    end

    if pS_tot > 0.0
        r_H2S = 10.0^clamp(logK_H2S + log10_pH2, -150.0, 150.0)
        B_S = r_H2S + r_SO2
        disc_S = hypot(B_S, sqrt(8.0 * pS_tot))
        denom_S = B_S + disc_S
        v_S = denom_S > 0.0 ? (2.0 * pS_tot) / denom_S : 0.0
        p_S2 = v_S * v_S
        p_H2S = min(pS_tot, r_H2S * v_S)
        p_SO2 = r_SO2 * v_S
        ds_du = disc_S > 0.0 ? (-v_S * r_H2S / disc_S) : 0.0
        dp_H2S_du = r_H2S * (v_S + ds_du)
    else
        p_S2 = 0.0
        p_H2S = 0.0
        p_SO2 = 0.0
        dp_H2S_du = 0.0
    end

    H_tot = 2.0 * (1.0 + r_H) * pH2 + 4.0 * p_CH4 + 3.0 * p_NH3 + 2.0 * p_H2S
    dH_du = 2.0 * (1.0 + r_H) * pH2 + 4.0 * dp_CH4_du + 3.0 * dp_NH3_du + 2.0 * dp_H2S_du
    return (H_tot, dH_du, pH2, p_H2O, p_CO, p_CO2, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2)
end

"""
Solve strictly monotone atomic-hydrogen balance `H_calc(exp(u)) = target_H` via safeguarded Newton-bisection.

$(SIGNATURES)

# Arguments
- `target_H`: Target atomic hydrogen pressure `n_H * A` [bar].
- `logK`: Log10 equilibrium constants for CH4, NH3 and H2S [-].
- `r_H`: Equilibrium `p_H2O / p_H2` ratio [-].
- `pC_tot`: Total atomic carbon pressure [bar].
- `r_CO2`: Equilibrium `p_CO2 / p_CO` ratio [-].
- `p_CO_fixed`: Graphite-buffered `CO` partial pressure [bar].
- `pN_tot`: Total atomic nitrogen pressure [bar].
- `pS_tot`: Total atomic sulfur pressure [bar].
- `r_SO2`: Equilibrium `p_SO2 / sqrt(p_S2)` ratio [bar^0.5].

# Keyword Arguments
- `fixed_carbon`: Whether `p_CO` is fixed at `p_CO_fixed` (default: `false`).
- `max_iter`: Maximum safeguarded Newton-bisection iterations (default: `100`).
- `rtol`: Relative hydrogen residual convergence tolerance (default: `1.0e-13`).

# Returns
- `NTuple{10,Float64}`: `(pH2, p_H2O, p_CO, p_CO2, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2)` in bar.
"""
function _solve_monotone_pH2(
    target_H::Float64,
    logK::NTuple{3,Float64},
    r_H::Float64,
    pC_tot::Float64,
    r_CO2::Float64,
    p_CO_fixed::Float64,
    pN_tot::Float64,
    pS_tot::Float64,
    r_SO2::Float64;
    fixed_carbon::Bool=false,
    max_iter::Int=100,
    rtol::Float64=1.0e-13,
)
    if target_H <= 0.0
        p_CO = fixed_carbon ? p_CO_fixed : (pC_tot / (1.0 + r_CO2))
        p_CO2 = r_CO2 * p_CO
        p_N2 = 0.5 * pN_tot
        v_S =
            pS_tot > 0.0 ? (2.0 * pS_tot) / (r_SO2 + hypot(r_SO2, sqrt(8.0 * pS_tot))) : 0.0
        return (0.0, 0.0, p_CO, p_CO2, 0.0, p_N2, 0.0, 0.0, v_S * v_S, r_SO2 * v_S)
    end

    pH2_max = target_H / (2.0 * (1.0 + r_H))
    u_lo = -690.0
    u_hi = log(max(pH2_max, 1.0e-300)) + 1.0e-7

    st_lo = _eval_hns_from_log_pH2(
        u_lo, logK, r_H, pC_tot, r_CO2, p_CO_fixed, pN_tot, pS_tot, r_SO2, fixed_carbon
    )
    if st_lo[1] >= target_H
        return st_lo[3:12]
    end
    st_hi = _eval_hns_from_log_pH2(
        u_hi, logK, r_H, pC_tot, r_CO2, p_CO_fixed, pN_tot, pS_tot, r_SO2, fixed_carbon
    )
    while st_hi[1] < target_H && u_hi < 700.0
        u_hi += 1.0
        st_hi = _eval_hns_from_log_pH2(
            u_hi, logK, r_H, pC_tot, r_CO2, p_CO_fixed, pN_tot, pS_tot, r_SO2, fixed_carbon
        )
    end

    u = 0.5 * (u_lo + u_hi)
    st = st_hi
    for _ in 1:max_iter
        st = _eval_hns_from_log_pH2(
            u, logK, r_H, pC_tot, r_CO2, p_CO_fixed, pN_tot, pS_tot, r_SO2, fixed_carbon
        )
        f_u = st[1] - target_H
        df_u = st[2]
        if abs(f_u) <= rtol * target_H || (u_hi - u_lo) <= 1.0e-14 * max(1.0, abs(u))
            break
        end
        if f_u < 0.0
            u_lo = u
        else
            u_hi = u
        end
        if df_u > 0.0 && isfinite(df_u)
            u_new = u - f_u / df_u
            u = (u_lo < u_new < u_hi) ? u_new : 0.5 * (u_lo + u_hi)
        else
            u = 0.5 * (u_lo + u_hi)
        end
    end
    return st[3:12]
end

"""
Solve gas-phase H-N-S partial pressures when carbon is buffered at graphite saturation.

$(SIGNATURES)

Parameters
----------
p_tot_bar : Float64
    Total gas pressure [bar].
logK : NTuple{3,Float64}
    Log10 equilibrium constants for CH4, NH3 and H2S [-].
p_CO : Float64
    Graphite-buffered carbon monoxide partial pressure [bar].
p_CO2 : Float64
    Graphite-buffered carbon dioxide partial pressure [bar].
r_H : Float64
    Equilibrium H2O/H2 partial pressure ratio.
r_SO2 : Float64
    Equilibrium SO2/sqrt(S2) partial pressure ratio [bar^0.5].
z_H : Real
    Input atomic hydrogen fraction.
z_N : Real
    Input atomic nitrogen fraction.
z_S : Real
    Input atomic sulfur fraction.

Returns
-------
NTuple{8,Float64}
    Partial pressures `(p_H2, p_H2O, p_CH4, p_N2, p_NH3, p_S2, p_H2S, p_SO2)` in bar.
"""
function _solve_graphite_saturated_hns(
    p_tot_bar::Float64,
    logK::NTuple{3,Float64},
    p_CO::Float64,
    p_CO2::Float64,
    r_H::Float64,
    r_SO2::Float64,
    z_H::Real,
    z_N::Real,
    z_S::Real,
)
    dp_rem = p_tot_bar - (p_CO + p_CO2)
    z_HNS = Float64(z_H) + Float64(z_N) + Float64(z_S)
    if z_HNS <= 0.0 || dp_rem <= 0.0
        return (0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
    nH_s = Float64(z_H) / z_HNS
    nN_s = Float64(z_N) / z_HNS
    nS_s = Float64(z_S) / z_HNS
    r_CO2_gr = p_CO > 0.0 ? (p_CO2 / p_CO) : 0.0
    A_lo = 0.0
    A_hi = 6.0 * dp_rem
    pH2, p_H2O, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2 = 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0
    for _ in 1:70
        A_HNS = 0.5 * (A_lo + A_hi)
        pH2, p_H2O, _, _, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2 = _solve_monotone_pH2(
            nH_s * A_HNS,
            logK,
            r_H,
            0.0,
            r_CO2_gr,
            p_CO,
            nN_s * A_HNS,
            nS_s * A_HNS,
            r_SO2;
            fixed_carbon=true,
        )
        p_calc = pH2 + p_H2O + p_CO + p_CO2 + p_CH4 + p_N2 + p_NH3 + p_H2S + p_S2 + p_SO2
        if abs(p_calc - p_tot_bar) <= 1.0e-13 * p_tot_bar ||
            (A_hi - A_lo) <= 1.0e-14 * max(1.0, A_HNS)
            break
        end
        if p_calc > p_tot_bar
            A_hi = A_HNS
        else
            A_lo = A_HNS
        end
    end
    return (pH2, p_H2O, p_CH4, p_N2, p_NH3, p_S2, p_H2S, p_SO2)
end

"""
Solve homogeneous gas-phase chemical equilibrium for the C-H-O-N-S volatile system.

$(SIGNATURES)

Given elemental gas fractions `z_H, z_C, z_N, z_S`, total pressure `p_total_Pa`, melt temperature `T_K`,
and oxygen fugacity offset `delta_IW`, solves for partial pressures of major outgassed species:
`H2, H2O, CO, CO2, CH4, N2, NH3, H2S, S2, SO2` while enforcing Dalton's law of partial
pressures (∑ p_i = p_total) and simultaneous atomic mass conservation for H, C, N, and S.

The reactions use `log10_gas_constant` with a standard pressure of 1 bar.
- H2 + 0.5 O2 <=> H2O
- CO + 0.5 O2 <=> CO2
- 0.5 S2 + O2 <=> SO2
- CO + 3 H2 <=> CH4 + H2O
- 0.5 N2 + 1.5 H2 <=> NH3
- 0.5 S2 + H2 <=> H2S

# Arguments
- `p_total_Pa`: Total gas pressure [Pa]
- `T_K`: Gas temperature [K]
- `delta_IW`: Oxygen fugacity offset relative to IW buffer [log10 units]

# Keyword Arguments
- `z_H`: Elemental hydrogen fraction (default: 0.80)
- `z_C`: Elemental carbon fraction (default: 0.15)
- `z_N`: Elemental nitrogen fraction (default: 0.03)
- `z_S`: Elemental sulfur fraction (default: 0.02)
- `graphite_saturation`: Whether to cap C fugacities at graphite saturation (default: true)

# Returns
- `NamedTuple`: `(; p_H2_Pa, p_H2O_Pa, p_CO_Pa, p_CO2_Pa, p_CH4_Pa, p_N2_Pa, p_NH3_Pa, p_H2S_Pa, p_S2_Pa, p_SO2_Pa)`
"""
function solve_chnos_speciation(
    p_total_Pa::Real,
    T_K::Real,
    delta_IW::Real;
    z_H::Real=0.80,
    z_C::Real=0.15,
    z_N::Real=0.03,
    z_S::Real=0.02,
    graphite_saturation::Bool=true,
)::@NamedTuple{
    p_H2_Pa::Float64,
    p_H2O_Pa::Float64,
    p_CO_Pa::Float64,
    p_CO2_Pa::Float64,
    p_CH4_Pa::Float64,
    p_N2_Pa::Float64,
    p_NH3_Pa::Float64,
    p_H2S_Pa::Float64,
    p_S2_Pa::Float64,
    p_SO2_Pa::Float64,
}
    p_tot = Float64(p_total_Pa)
    if !isfinite(p_tot)
        throw(DomainError(p_tot, "p_total must be finite"))
    end
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    d_IW = Float64(delta_IW)
    if !isfinite(d_IW) || abs(d_IW) > 50.0
        throw(DomainError(d_IW, "delta_IW must be finite and within [-50, 50]"))
    end
    if p_tot <= 0.0
        return (
            p_H2_Pa=0.0,
            p_H2O_Pa=0.0,
            p_CO_Pa=0.0,
            p_CO2_Pa=0.0,
            p_CH4_Pa=0.0,
            p_N2_Pa=0.0,
            p_NH3_Pa=0.0,
            p_H2S_Pa=0.0,
            p_S2_Pa=0.0,
            p_SO2_Pa=0.0,
        )
    end

    sum_z = Float64(z_H) + Float64(z_C) + Float64(z_N) + Float64(z_S)
    if sum_z <= 0.0 || !isfinite(sum_z)
        throw(
            DomainError(
                sum_z, "Sum of volatile elemental abundances must be > 0 and finite"
            ),
        )
    end
    nH = Float64(z_H) / sum_z
    nC = Float64(z_C) / sum_z
    nN = Float64(z_N) / sum_z
    nS = Float64(z_S) / sum_z

    log10_fO2 = compute_iron_wustite_fO2(T; delta_IW=d_IW)
    p_tot_bar = p_tot * 1.0e-5

    logK_H2O = log10_gas_constant(:H2O, T)
    r_H = 10.0^clamp(logK_H2O + 0.5 * log10_fO2, -100.0, 100.0)

    logK_CO2 = log10_gas_constant(:CO2, T)
    r_CO2 = 10.0^clamp(logK_CO2 + 0.5 * log10_fO2, -100.0, 100.0)

    logK = (
        log10_gas_constant(:CH4, T),
        log10_gas_constant(:NH3, T),
        log10_gas_constant(:H2S, T),
    )
    logK_SO2 = log10_gas_constant(:SO2, T)
    r_SO2 = 10.0^clamp(logK_SO2 + log10_fO2, -100.0, 100.0)

    # Initial bracket and safeguarded secant-bisection for total atomic pressure A_atoms
    A_lo = 0.5 * p_tot_bar
    A_hi = 6.0 * p_tot_bar
    A_atoms = 2.0 * p_tot_bar
    pH2, p_H2O, p_CO, p_CO2, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2 = 0.0,
    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0,
    0.0

    for _ in 1:80
        pH2, p_H2O, p_CO, p_CO2, p_CH4, p_N2, p_NH3, p_H2S, p_S2, p_SO2 = _solve_monotone_pH2(
            nH * A_atoms,
            logK,
            r_H,
            nC * A_atoms,
            r_CO2,
            0.0,
            nN * A_atoms,
            nS * A_atoms,
            r_SO2;
            fixed_carbon=false,
        )
        p_calc = pH2 + p_H2O + p_CO + p_CO2 + p_CH4 + p_N2 + p_NH3 + p_H2S + p_S2 + p_SO2
        err = abs(p_calc - p_tot_bar) / p_tot_bar
        if err < 1.0e-13 || (A_hi - A_lo) <= 1.0e-14 * A_atoms
            break
        end
        if p_calc > p_tot_bar
            A_hi = A_atoms
        else
            A_lo = A_atoms
        end
        A_next = p_calc > 0.0 ? A_atoms * (p_tot_bar / p_calc) : 0.5 * (A_lo + A_hi)
        A_atoms = (A_lo < A_next < A_hi) ? A_next : 0.5 * (A_lo + A_hi)
    end

    # When uncapped p_CO exceeds the graphite saturation ceiling and CCO ceiling fits inside p_tot,
    # elemental carbon precipitates as solid graphite while remaining pressure partitions among H, N, S.
    if graphite_saturation && nC > 0.0
        gr = compute_graphite_saturation_fugacity(T, log10_fO2)
        f_co_max_bar = gr.f_CO_max_bar
        f_co2_max_bar = gr.f_CO2_max_bar
        if (p_CO + p_CO2) > (f_co_max_bar + f_co2_max_bar) &&
            (f_co_max_bar + f_co2_max_bar) < p_tot_bar
            p_CO = f_co_max_bar
            p_CO2 = f_co2_max_bar
            pH2, p_H2O, p_CH4, p_N2, p_NH3, p_S2, p_H2S, p_SO2 = _solve_graphite_saturated_hns(
                p_tot_bar, logK, p_CO, p_CO2, r_H, r_SO2, z_H, z_N, z_S
            )
        end
    end

    p_calc = pH2 + p_H2O + p_CO + p_CO2 + p_CH4 + p_N2 + p_NH3 + p_H2S + p_S2 + p_SO2
    if p_calc > 0.0
        norm = p_tot_bar / p_calc
        pH2 *= norm
        p_H2O *= norm
        p_CO *= norm
        p_CO2 *= norm
        p_CH4 *= norm
        p_N2 *= norm
        p_NH3 *= norm
        p_H2S *= norm
        p_S2 *= norm
        p_SO2 *= norm
    end

    return (
        p_H2_Pa=pH2 * 1.0e5,
        p_H2O_Pa=p_H2O * 1.0e5,
        p_CO_Pa=p_CO * 1.0e5,
        p_CO2_Pa=p_CO2 * 1.0e5,
        p_CH4_Pa=p_CH4 * 1.0e5,
        p_N2_Pa=p_N2 * 1.0e5,
        p_NH3_Pa=p_NH3 * 1.0e5,
        p_H2S_Pa=p_H2S * 1.0e5,
        p_S2_Pa=p_S2 * 1.0e5,
        p_SO2_Pa=p_SO2 * 1.0e5,
    )
end

# -----------------------------------------------------------------------------
# Equilibrium Speciation of Vented Volatiles & Closed Atmosphere
# -----------------------------------------------------------------------------

const SPECIES_MOLAR_MASS = Dict{Symbol,Float64}(
    :H2 => 2.0 * M_H,
    :H2O => M_H2O,
    :CO => M_CO,
    :CO2 => M_CO2,
    :CH4 => M_CH4,
    :N2 => M_N2,
    :NH3 => M_NH3,
    :H2S => M_H2S,
    :S2 => M_S2,
    :SO2 => M_SO2,
)

const SPECIES_O_STOICH = Dict{Symbol,Float64}(
    :H2 => 0.0,
    :H2O => 1.0,
    :CO => 1.0,
    :CO2 => 2.0,
    :CH4 => 0.0,
    :N2 => 0.0,
    :NH3 => 0.0,
    :H2S => 0.0,
    :S2 => 0.0,
    :SO2 => 2.0,
)

"""
    speciate_vented_volatiles(
        elem::ElementInventory,
        P_amb_Pa::Real,
        T_surf_K::Real,
        delta_IW::Real=0.0;
        graphite_saturation::Bool=true,
    )::@NamedTuple{species::SpeciesInventory, m_graphite::Float64, dO_buffer::Float64}

Calculate equilibrium molecular speciation of vented volatile parcel with explicit oxygen and redox buffer exchange.
Partitions elemental H, C, N, S, O mass releases into gaseous species (H2, H2O, CO,
CO2, CH4, N2, NH3, H2S, S2, SO2) at source temperature, pressure, and oxygen fugacity.
When graphite saturation precipitates solid carbon under reducing conditions, gas-phase carbon
is governed by graphite equilibrium, and excess carbon appears as graphite mass.
Oxygen incorporated from or released to the solid redox buffer is tracked in `dO_buffer`.
"""
function speciate_vented_volatiles(
    elem::ElementInventory,
    P_amb_Pa::Real,
    T_surf_K::Real,
    delta_IW::Real=0.0;
    graphite_saturation::Bool=true,
)::@NamedTuple{species::SpeciesInventory, m_graphite::Float64, dO_buffer::Float64}
    p_amb = Float64(P_amb_Pa)
    t_surf = Float64(T_surf_K)
    d_iw = Float64(delta_IW)

    if p_amb <= 0.0 || !isfinite(p_amb)
        throw(DomainError(p_amb, "Ambient pressure must be strictly positive and finite"))
    end
    if t_surf <= 0.0 || !isfinite(t_surf)
        throw(
            DomainError(t_surf, "Surface temperature must be strictly positive and finite")
        )
    end
    if !isfinite(d_iw) || abs(d_iw) > 300.0
        throw(DomainError(d_iw, "delta_IW must be finite and within [-300, 300]"))
    end

    if total_mass(elem) <= 0.0
        return (species=SpeciesInventory(), m_graphite=0.0, dO_buffer=0.0)
    end

    mu_H = M_H
    mu_C = M_C
    mu_N = M_N
    mu_S = M_S
    mu_O = M_O

    nH = elem.H / mu_H
    nC = elem.C / mu_C
    nN = elem.N / mu_N
    nS = elem.S / mu_S
    n_non_O = nH + nC + nN + nS

    if n_non_O <= 0.0
        return (species=SpeciesInventory(), m_graphite=0.0, dO_buffer=(-elem.O))
    end

    z_H = nH / n_non_O
    z_C = nC / n_non_O
    z_N = nN / n_non_O
    z_S = nS / n_non_O

    p_amb_eval = max(p_amb, 1.0)
    t_surf_eval = max(t_surf, 273.15)

    spec = solve_chnos_speciation(
        p_amb_eval,
        t_surf_eval,
        d_iw;
        z_H=z_H,
        z_C=z_C,
        z_N=z_N,
        z_S=z_S,
        graphite_saturation=graphite_saturation,
    )

    p_sum = (
        spec.p_H2_Pa +
        spec.p_H2O_Pa +
        spec.p_CO_Pa +
        spec.p_CO2_Pa +
        spec.p_CH4_Pa +
        spec.p_N2_Pa +
        spec.p_NH3_Pa +
        spec.p_H2S_Pa +
        spec.p_S2_Pa +
        spec.p_SO2_Pa
    )

    if p_sum <= 0.0
        sp_deg = SpeciesInventory(; H2=elem.H, N2=elem.N, S2=elem.S)
        return (species=sp_deg, m_graphite=elem.C, dO_buffer=(-elem.O))
    end

    y_H2 = spec.p_H2_Pa / p_sum
    y_H2O = spec.p_H2O_Pa / p_sum
    y_CO = spec.p_CO_Pa / p_sum
    y_CO2 = spec.p_CO2_Pa / p_sum
    y_CH4 = spec.p_CH4_Pa / p_sum
    y_N2 = spec.p_N2_Pa / p_sum
    y_NH3 = spec.p_NH3_Pa / p_sum
    y_H2S = spec.p_H2S_Pa / p_sum
    y_S2 = spec.p_S2_Pa / p_sum
    y_SO2 = spec.p_SO2_Pa / p_sum

    c_H = 2.0 * y_H2 + 2.0 * y_H2O + 4.0 * y_CH4 + 3.0 * y_NH3 + 2.0 * y_H2S
    c_C = y_CO + y_CO2 + y_CH4
    c_N = 2.0 * y_N2 + y_NH3
    c_S = y_H2S + 2.0 * y_S2 + y_SO2

    N_gas = if graphite_saturation
        if nH > 0.0 && c_H > 0.0
            nH / c_H
        elseif nN > 0.0 && c_N > 0.0
            nN / c_N
        elseif nS > 0.0 && c_S > 0.0
            nS / c_S
        elseif nC > 0.0 && c_C > 0.0
            nC / c_C
        else
            0.0
        end
    else
        c_elem = c_H + c_C + c_N + c_S
        c_elem > 0.0 ? n_non_O / c_elem : 0.0
    end

    n_C_gas = N_gas * c_C
    m_graphite = max(0.0, (nC - n_C_gas) * mu_C)

    sp_ret = SpeciesInventory(
        N_gas * y_H2 * SPECIES_MOLAR_MASS[:H2],
        N_gas * y_H2O * SPECIES_MOLAR_MASS[:H2O],
        N_gas * y_CO * SPECIES_MOLAR_MASS[:CO],
        N_gas * y_CO2 * SPECIES_MOLAR_MASS[:CO2],
        N_gas * y_CH4 * SPECIES_MOLAR_MASS[:CH4],
        N_gas * y_N2 * SPECIES_MOLAR_MASS[:N2],
        N_gas * y_NH3 * SPECIES_MOLAR_MASS[:NH3],
        N_gas * y_H2S * SPECIES_MOLAR_MASS[:H2S],
        N_gas * y_S2 * SPECIES_MOLAR_MASS[:S2],
        N_gas * y_SO2 * SPECIES_MOLAR_MASS[:SO2],
    )

    m_O_gas = sum(
        (getproperty(sp_ret, sp) / SPECIES_MOLAR_MASS[sp]) * SPECIES_O_STOICH[sp] * mu_O for
        sp in SPECIATION_SPECIES
    )
    dO_buf = m_O_gas - elem.O

    return (species=sp_ret, m_graphite=m_graphite, dO_buffer=dO_buf)
end

"""
    speciate_vented_volatiles(
        m_H2O::Real,
        m_C::Real,
        m_N::Real,
        m_S::Real,
        P_amb_Pa::Real,
        T_surf_K::Real,
        delta_IW::Real=0.0;
        graphite_saturation::Bool=true,
    )::Dict{Symbol,Float64}

Calculate equilibrium molecular speciation of vented volatile mass fluxes.
Thin conversion wrapper returning a Dict for backwards compatibility.
"""
function speciate_vented_volatiles(
    m_H2O::Real,
    m_C::Real,
    m_N::Real,
    m_S::Real,
    P_amb_Pa::Real,
    T_surf_K::Real,
    delta_IW::Real=0.0;
    graphite_saturation::Bool=true,
)::Dict{Symbol,Float64}
    m_h2o = Float64(m_H2O)
    m_c = Float64(m_C)
    m_n = Float64(m_N)
    m_s = Float64(m_S)
    p_amb = Float64(P_amb_Pa)
    t_surf = Float64(T_surf_K)
    d_iw = Float64(delta_IW)

    if m_h2o < 0.0 || !isfinite(m_h2o)
        throw(DomainError(m_H2O, "Vented H2O mass must be non-negative and finite"))
    end
    if m_c < 0.0 || !isfinite(m_c)
        throw(DomainError(m_C, "Vented C mass must be non-negative and finite"))
    end
    if m_n < 0.0 || !isfinite(m_n)
        throw(DomainError(m_N, "Vented N mass must be non-negative and finite"))
    end
    if m_s < 0.0 || !isfinite(m_s)
        throw(DomainError(m_S, "Vented S mass must be non-negative and finite"))
    end

    species_dict = Dict{Symbol,Float64}(sp => 0.0 for sp in SPECIATION_SPECIES)
    if (m_h2o + m_c + m_n + m_s) <= 0.0
        return species_dict
    end

    if p_amb <= 0.0 || !isfinite(p_amb)
        throw(
            DomainError(P_amb_Pa, "Ambient pressure must be strictly positive and finite")
        )
    end
    if t_surf <= 0.0 || !isfinite(t_surf)
        throw(
            DomainError(
                T_surf_K, "Surface temperature must be strictly positive and finite"
            ),
        )
    end
    if !isfinite(d_iw) || abs(d_iw) > 50.0
        throw(DomainError(delta_IW, "delta_IW must be finite and within [-50, 50]"))
    end

    nH = (2.0 * m_h2o) / M_H2O
    nC = m_c / M_C
    nN = m_n / M_N
    nS = m_s / M_S
    n_tot = nH + nC + nN + nS

    if n_tot <= 0.0
        return species_dict
    end

    z_H = nH / n_tot
    z_C = nC / n_tot
    z_N = nN / n_tot
    z_S = nS / n_tot

    p_amb_eval = max(p_amb, 1.0)
    t_surf_eval = max(t_surf, 273.15)

    spec = solve_chnos_speciation(
        p_amb_eval,
        t_surf_eval,
        d_iw;
        z_H=z_H,
        z_C=z_C,
        z_N=z_N,
        z_S=z_S,
        graphite_saturation=graphite_saturation,
    )

    p_sum = (
        spec.p_H2_Pa +
        spec.p_H2O_Pa +
        spec.p_CO_Pa +
        spec.p_CO2_Pa +
        spec.p_CH4_Pa +
        spec.p_N2_Pa +
        spec.p_NH3_Pa +
        spec.p_H2S_Pa +
        spec.p_S2_Pa +
        spec.p_SO2_Pa
    )

    if p_sum <= 0.0
        species_dict[:H2O] = m_h2o
        species_dict[:CO2] = m_c * (M_CO2 / M_C)
        species_dict[:N2] = m_n
        species_dict[:H2S] = m_s * (M_H2S / M_S)
        return species_dict
    end

    y_H2 = spec.p_H2_Pa / p_sum
    y_H2O = spec.p_H2O_Pa / p_sum
    y_CO = spec.p_CO_Pa / p_sum
    y_CO2 = spec.p_CO2_Pa / p_sum
    y_CH4 = spec.p_CH4_Pa / p_sum
    y_N2 = spec.p_N2_Pa / p_sum
    y_NH3 = spec.p_NH3_Pa / p_sum
    y_H2S = spec.p_H2S_Pa / p_sum
    y_S2 = spec.p_S2_Pa / p_sum
    y_SO2 = spec.p_SO2_Pa / p_sum

    c_H = 2.0 * y_H2 + 2.0 * y_H2O + 4.0 * y_CH4 + 3.0 * y_NH3 + 2.0 * y_H2S
    c_C = y_CO + y_CO2 + y_CH4
    c_N = 2.0 * y_N2 + y_NH3
    c_S = y_H2S + 2.0 * y_S2 + y_SO2
    c_elem = c_H + c_C + c_N + c_S

    N_gas = if graphite_saturation
        if nH > 0.0 && c_H > 0.0
            nH / c_H
        elseif nN > 0.0 && c_N > 0.0
            nN / c_N
        elseif nS > 0.0 && c_S > 0.0
            nS / c_S
        elseif nC > 0.0 && c_C > 0.0
            nC / c_C
        else
            0.0
        end
    else
        c_elem > 0.0 ? n_tot / c_elem : 0.0
    end

    species_dict[:H2] = N_gas * y_H2 * (2.0 * M_H)
    species_dict[:H2O] = N_gas * y_H2O * M_H2O
    species_dict[:CO] = N_gas * y_CO * M_CO
    species_dict[:CO2] = N_gas * y_CO2 * M_CO2
    species_dict[:CH4] = N_gas * y_CH4 * M_CH4
    species_dict[:N2] = N_gas * y_N2 * M_N2
    species_dict[:NH3] = N_gas * y_NH3 * M_NH3
    species_dict[:H2S] = N_gas * y_H2S * M_H2S
    species_dict[:S2] = N_gas * y_S2 * M_S2
    species_dict[:SO2] = N_gas * y_SO2 * M_SO2

    return species_dict
end

"""
Speciate an oxygen-free (`elem.O <= 0`) closed-system inventory with graphite precipitation for excess carbon.

$(SIGNATURES)

# Arguments
- `elem`: Input elemental inventory [kg].
- `P`: Total gas pressure [Pa].
- `T`: Gas temperature [K].

# Returns
- `NamedTuple`: `(; species, log10_fO2, excess_O, m_graphite)`.
"""
function _speciate_zero_oxygen_inventory(
    elem::ElementInventory, P::Float64, T::Float64
)::@NamedTuple{
    species::SpeciesInventory, log10_fO2::Float64, excess_O::Float64, m_graphite::Float64
}
    nH_tot = elem.H / M_H
    nC_tot = elem.C / M_C
    nN_tot = elem.N / M_N
    nS_tot = elem.S / M_S
    mu_sp = SPECIES_MOLAR_MASS

    if nC_tot == 0.0 && nN_tot == 0.0 && nS_tot == 0.0
        return (
            species=SpeciesInventory(; H2=elem.H),
            log10_fO2=-40.0,
            excess_O=0.0,
            m_graphite=0.0,
        )
    end
    spec = solve_chnos_speciation(
        P,
        T,
        -50.0;
        z_H=max(1.0e-12, nH_tot),
        z_C=max(1.0e-12, nC_tot),
        z_N=max(1.0e-12, nN_tot),
        z_S=max(1.0e-12, nS_tot),
        graphite_saturation=false,
    )
    denom_N = 2.0 * spec.p_N2_Pa + spec.p_NH3_Pa
    f_N2 = denom_N > 0.0 ? 2.0 * spec.p_N2_Pa / denom_N : 1.0
    f_NH3 = denom_N > 0.0 ? spec.p_NH3_Pa / denom_N : 0.0

    denom_S = spec.p_H2S_Pa + 2.0 * spec.p_S2_Pa
    f_H2S = denom_S > 0.0 ? spec.p_H2S_Pa / denom_S : 0.0
    f_S2 = denom_S > 0.0 ? 2.0 * spec.p_S2_Pa / denom_S : 1.0

    nH_req = 4.0 * nC_tot + 3.0 * (nN_tot * f_NH3) + 2.0 * (nS_tot * f_H2S)
    m_gr = 0.0
    if nH_tot >= nH_req
        n_CH4 = nC_tot
        n_NH3 = nN_tot * f_NH3
        n_N2 = 0.5 * (nN_tot * f_N2)
        n_H2S = nS_tot * f_H2S
        n_S2 = 0.5 * (nS_tot * f_S2)
        n_H2 = 0.5 * (nH_tot - nH_req)
    else
        n_N2 = 0.5 * nN_tot
        n_NH3 = 0.0
        n_S2 = 0.5 * nS_tot
        n_H2S = 0.0
        n_CH4 = min(nC_tot, 0.25 * nH_tot)
        m_gr = max(0.0, (nC_tot - n_CH4) * M_C)
        n_H2 = 0.5 * max(0.0, nH_tot - 4.0 * n_CH4)
    end
    sp_zero_O = SpeciesInventory(
        n_H2 * mu_sp[:H2],
        0.0,
        0.0,
        0.0,
        n_CH4 * mu_sp[:CH4],
        n_N2 * mu_sp[:N2],
        n_NH3 * mu_sp[:NH3],
        n_H2S * mu_sp[:H2S],
        n_S2 * mu_sp[:S2],
        0.0,
    )
    return (species=sp_zero_O, log10_fO2=-40.0, excess_O=0.0, m_graphite=m_gr)
end

"""
Compute exact CCO graphite-buffer `log10(fO2)` and CO/CO2 mole fractions at `(P_bar, T)`.

$(SIGNATURES)

# Arguments
- `P_bar`: Total gas pressure [bar].
- `T`: Gas temperature [K].

# Returns
- `NamedTuple`: `(; log10_fO2, y_co, y_co2, c_O)` at unit carbon activity.
"""
@inline function _cco_buffer_equilibrium(P_bar::Float64, T::Float64)
    cap = compute_graphite_saturation_fugacity(T, 0.0)
    c_co = clamp(cap.f_CO_max_bar, 1.0e-100, 1.0e100)
    c_co2 = clamp(cap.f_CO2_max_bar, 1.0e-150, 1.0e150)
    disc = sqrt(max(0.0, c_co^2 + 4.0 * c_co2 * P_bar))
    x_cco = (2.0 * P_bar) / max(1.0e-300, c_co + disc)
    log10_fo2_cco = 2.0 * log10(max(1.0e-300, x_cco))
    f_co = min(P_bar, c_co * x_cco)
    y_co = clamp(f_co / P_bar, 0.0, 1.0)
    y_co2 = 1.0 - y_co
    return (log10_fO2=log10_fo2_cco, y_co=y_co, y_co2=y_co2, c_O=y_co + 2.0 * y_co2)
end

"""
Speciate an H/N/S-free pure C-O inventory analytically with CCO graphite precipitation.

$(SIGNATURES)

# Arguments
- `elem`: Input elemental inventory [kg] with zero H, N, and S.
- `P`: Total gas pressure [Pa].
- `T`: Gas temperature [K].

# Returns
- `NamedTuple`: `(; species, log10_fO2, excess_O, m_graphite)`.
"""
function _speciate_pure_co_inventory(elem::ElementInventory, P::Float64, T::Float64)
    nC_tot = elem.C / M_C
    nO_tot = elem.O / M_O
    p_bar = max(P * 1.0e-5, 1.0e-12)
    cco = _cco_buffer_equilibrium(p_bar, T)
    if nO_tot <= nC_tot * cco.c_O
        N_gas = cco.c_O > 0.0 ? (nO_tot / cco.c_O) : 0.0
        n_co = N_gas * cco.y_co
        n_co2 = N_gas * cco.y_co2
        m_gr = max(0.0, (nC_tot - N_gas) * M_C)
        sp = SpeciesInventory(; CO=n_co * M_CO, CO2=n_co2 * M_CO2)
        return (species=sp, log10_fO2=cco.log10_fO2, excess_O=0.0, m_graphite=m_gr)
    end
    n_co2 = clamp(nO_tot - nC_tot, 0.0, nC_tot)
    n_co = max(0.0, nC_tot - n_co2)
    log10_fo2 = if n_co > 0.0 && n_co2 > 0.0
        2.0 * (log10(n_co2 / n_co) - log10_gas_constant(:CO2, T))
    else
        max(20.0, compute_iron_wustite_fO2(T; delta_IW=50.0))
    end
    sp = SpeciesInventory(; CO=n_co * M_CO, CO2=n_co2 * M_CO2)
    return (
        species=sp,
        log10_fO2=log10_fo2,
        excess_O=max(0.0, (nO_tot - 2.0 * nC_tot) * M_O),
        m_graphite=0.0,
    )
end

"""
Pin trace-(H,N,S) carbon-oxygen speciation at the CCO graphite buffer when Float64 `log10_fO2` saturates.

$(SIGNATURES)

# Arguments
- `elem`: Input elemental inventory [kg].
- `P`: Total gas pressure [Pa].
- `T`: Gas temperature [K].
- `sp_hns`: Diluted `(H, N, S)` species inventory evaluated at the converged lower CCO bracket.

# Returns
- `Tuple{SpeciesInventory,Float64,Float64}`: `(species, m_graphite, log10_fO2)`.
"""
function _pin_cco_trace_speciation(
    elem::ElementInventory, P::Float64, T::Float64, sp_hns::SpeciesInventory
)
    cco = _cco_buffer_equilibrium(max(P * 1.0e-5, 1.0e-12), T)
    nC_tot = elem.C / M_C
    nO_tot = elem.O / M_O
    nC_ch4 = sp_hns.CH4 / M_CH4
    nO_hns = (sp_hns.H2O / M_H2O) + 2.0 * (sp_hns.SO2 / M_SO2)
    nC_rem = max(0.0, nC_tot - nC_ch4)
    nO_rem = max(0.0, nO_tot - nO_hns)
    N_co_gas = cco.c_O > 0.0 ? min(nC_rem, nO_rem / cco.c_O) : 0.0
    n_co = N_co_gas * cco.y_co
    n_co2 = N_co_gas * cco.y_co2
    m_gr = max(0.0, (nC_rem - N_co_gas) * M_C)
    sp_out = SpeciesInventory(
        sp_hns.H2,
        sp_hns.H2O,
        n_co * M_CO,
        n_co2 * M_CO2,
        sp_hns.CH4,
        sp_hns.N2,
        sp_hns.NH3,
        sp_hns.H2S,
        sp_hns.S2,
        sp_hns.SO2,
    )
    return sp_out, m_gr, cco.log10_fO2
end

"""
Verify elemental H, C, N, S, and O conservation on a closed-system speciation solution.

$(SIGNATURES)

# Arguments
- `elem`: Target elemental inventory [kg].
- `sp`: Speciated gas inventory [kg].
- `m_graphite`: Precipitated graphite carbon mass [kg].
- `excess_O`: Unbound oxygen mass above stoichiometric capacity [kg].
- `tol`: Relative tolerance parameter.

# Returns
- `Nothing`: Throws `ConvergenceError` if any element violates conservation.
"""
function _verify_closed_system_conservation(
    elem::ElementInventory,
    sp::SpeciesInventory,
    m_graphite::Float64,
    excess_O::Float64,
    tol::Float64,
)::Nothing
    el_out = to_element_inventory(sp)
    rtol_chk = max(1.0e-6, 10.0 * tol)
    for (sym, v_in, v_out) in (
        (:H, elem.H, el_out.H),
        (:C, elem.C, el_out.C + m_graphite),
        (:N, elem.N, el_out.N),
        (:S, elem.S, el_out.S),
        (:O, elem.O, el_out.O + excess_O),
    )
        if abs(v_out - v_in) > rtol_chk * max(1.0e-18, v_in)
            throw(
                ConvergenceError(
                    "speciate_closed_system failed $(sym) conservation check",
                    elem,
                    (element=sym, m_in=v_in, m_out=v_out),
                ),
            )
        end
    end
    return nothing
end

"""
    speciate_closed_system(
        elem::ElementInventory,
        T_K::Real,
        P_Pa::Real;
        tol::Real=1e-12,
        max_iter::Int=120,
        handle_excess_O::Bool=false,
    )::@NamedTuple{species::SpeciesInventory, log10_fO2::Float64, excess_O::Float64, m_graphite::Float64}

Equilibrium speciation of a closed-system atmospheric elemental inventory.
Solves for oxygen fugacity `log10_fO2` such that the 10-species gas equilibrium (plus solid
precipitated `m_graphite` when carbon exceeds oxygen/hydrogen gas capacity) conserves all
five elements (`H, C, N, S, O`). Throws `ConvergenceError` if `elem.O` exceeds maximum
stoichiometric oxidation capacity when `handle_excess_O = false`.
"""
function speciate_closed_system(
    elem::ElementInventory,
    T_K::Real,
    P_Pa::Real;
    tol::Real=1e-12,
    max_iter::Int=120,
    handle_excess_O::Bool=false,
)::@NamedTuple{
    species::SpeciesInventory, log10_fO2::Float64, excess_O::Float64, m_graphite::Float64
}
    T = Float64(T_K)
    (T <= 0.0 || !isfinite(T)) &&
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    P = Float64(P_Pa)
    (P <= 0.0 || !isfinite(P)) && throw(DomainError(P, "Pressure must be > 0 and finite"))
    tol_val = Float64(tol)

    if total_mass(elem) <= 0.0
        return (species=SpeciesInventory(), log10_fO2=-40.0, excess_O=0.0, m_graphite=0.0)
    end
    elem.O <= 0.0 && return _speciate_zero_oxygen_inventory(elem, P, T)

    nH_tot = elem.H / M_H
    nC_tot = elem.C / M_C
    nN_tot = elem.N / M_N
    nS_tot = elem.S / M_S
    mu_sp = SPECIES_MOLAR_MASS

    nO_max = 0.5 * nH_tot + 2.0 * nC_tot + 2.0 * nS_tot
    mO_max = nO_max * M_O
    if elem.O > mO_max * (1.0 + 1.0e-4)
        if handle_excess_O
            excess_O = max(0.0, elem.O - mO_max)
            sp_max_ox = SpeciesInventory(
                0.0,
                0.5 * nH_tot * mu_sp[:H2O],
                0.0,
                nC_tot * mu_sp[:CO2],
                0.0,
                0.5 * nN_tot * mu_sp[:N2],
                0.0,
                0.0,
                0.0,
                nS_tot * mu_sp[:SO2],
            )
            b_high = max(20.0, compute_iron_wustite_fO2(T; delta_IW=50.0))
            return (species=sp_max_ox, log10_fO2=b_high, excess_O=excess_O, m_graphite=0.0)
        else
            throw(
                ConvergenceError(
                    "Elemental oxygen mass $(elem.O) exceeds maximum stoichiometric capacity ($mO_max kg)",
                    elem,
                    (elem_O=elem.O, mO_max=mO_max),
                ),
            )
        end
    end

    if (nH_tot + nN_tot + nS_tot) <= 0.0 && nC_tot > 0.0
        res_co = _speciate_pure_co_inventory(elem, P, T)
        _verify_closed_system_conservation(
            elem, res_co.species, res_co.m_graphite, res_co.excess_O, tol_val
        )
        return res_co
    end

    iw_base = compute_iron_wustite_fO2(T; delta_IW=0.0)
    function eval_O(log10_fo2::Float64; allow_gr::Bool=false)
        d_iw = clamp(log10_fo2 - iw_base, -50.0, 50.0)
        res = speciate_vented_volatiles(elem, P, T, d_iw; graphite_saturation=allow_gr)
        return res.dO_buffer, res.species, res.m_graphite
    end

    tol_O = max(tol_val, 1.0e-12) * max(1.0, elem.O)
    a = iw_base - 48.0
    b = max(20.0, iw_base + 50.0)
    use_gr = nC_tot > 0.0

    R_low, sp_low, gr_low = eval_O(a; allow_gr=use_gr)
    if R_low > tol_O
        res_z = _speciate_zero_oxygen_inventory(
            ElementInventory(elem.H, elem.C, elem.N, elem.S, 0.0), P, T
        )
        throw(
            ConvergenceError(
                "speciate_closed_system: target oxygen $(elem.O) is below minimum bracket capacity",
                elem,
                (R_low=R_low, m_graphite=res_z.m_graphite),
            ),
        )
    end
    if abs(R_low) <= tol_O
        _verify_closed_system_conservation(elem, sp_low, gr_low, 0.0, tol_val)
        return (species=sp_low, log10_fO2=a, excess_O=0.0, m_graphite=gr_low)
    end

    R_high, sp_high, gr_high = eval_O(b; allow_gr=use_gr)
    if abs(R_high) <= tol_O || elem.O >= mO_max * (1.0 - 1.0e-5)
        sp_saturated = SpeciesInventory(
            0.0,
            0.5 * nH_tot * mu_sp[:H2O],
            0.0,
            nC_tot * mu_sp[:CO2],
            0.0,
            0.5 * nN_tot * mu_sp[:N2],
            0.0,
            0.0,
            0.0,
            nS_tot * mu_sp[:SO2],
        )
        return (
            species=sp_saturated,
            log10_fO2=b,
            excess_O=max(0.0, elem.O - mO_max),
            m_graphite=0.0,
        )
    elseif R_high < -tol_O
        throw(
            ConvergenceError(
                "speciate_closed_system: target oxygen $(elem.O) exceeds maximum bracket capacity at log10_fO2=$b",
                elem,
                (R_high=R_high, b=b, m_graphite=gr_high),
            ),
        )
    end

    best_sp = sp_low
    best_gr = gr_low
    best_fo2 = a
    best_R = R_low
    for _ in 1:max_iter
        mid = 0.5 * (a + b)
        R_mid, sp_mid, gr_mid = eval_O(mid; allow_gr=use_gr)
        best_sp = sp_mid
        best_gr = gr_mid
        best_fo2 = mid
        best_R = R_mid
        if abs(R_mid) <= tol_O || (b - a) <= 4.0 * eps(Float64) * max(1.0, abs(mid))
            break
        end
        if R_mid < 0.0
            a = mid
        else
            b = mid
        end
    end

    if use_gr && abs(best_R) > tol_O
        _, sp_lo_b, gr_lo_b = eval_O(a; allow_gr=true)
        if gr_lo_b > 0.0
            best_sp, best_gr, best_fo2 = _pin_cco_trace_speciation(elem, P, T, sp_lo_b)
        end
    end

    _verify_closed_system_conservation(elem, best_sp, best_gr, 0.0, tol_val)
    return (species=best_sp, log10_fO2=best_fo2, excess_O=0.0, m_graphite=best_gr)
end
