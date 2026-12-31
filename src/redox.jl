# Erebus redox equilibrium buffers and electron budget accounting (Evans 2012)

"""
Retrieve thermodynamic coefficients for standard solid-oxide redox buffers.

$(SIGNATURES)

Calculates coefficients (A, B, C) for the linear oxygen fugacity buffer equation:
`log10(fO2) = A/T + B + C * (P_bar - 1) / T`
with temperature T in Kelvin and pressure P_bar in bar.

# Arguments
- `buffer`: Buffer symbol (`:IW`, `:IW_Frost`, `:QFM`, `:NNO`, `:MH`, `:WM`, `:QIF`)

# Returns
- `Tuple{Float64, Float64, Float64}`: Coefficients `(A, B, C)`

# Notes
`:IW` uses the O'Neill (1988) / Campbell et al. (2009) calibration (-28164/T + 6.541)
to maintain exact identity with legacy `compute_iron_wustite_fO2`.
`:IW_Frost` uses the Frost (1991) Table 1 calibration (-27489/T + 6.702 + 0.055*(P-1)/T).

# References
- Frost, B. R. (1991), "Introduction to oxygen fugacity and its petrologic importance",
  Reviews in Mineralogy, 25, 1-9. DOI: 10.1515/9781501508684-004
- Campbell, A. J. et al. (2009), EPSL, 286, 556-564. DOI: 10.1016/j.epsl.2009.07.022
"""
@inline function _buffer_coeffs(buffer::Symbol)::Tuple{Float64,Float64,Float64}
    if buffer === :IW
        return (-28164.0, 6.541, 0.0)
    elseif buffer === :IW_Frost
        return (-27489.0, 6.702, 0.055)
    elseif buffer === :QFM
        return (-25096.3, 8.735, 0.110)
    elseif buffer === :NNO
        return (-24930.0, 9.360, 0.046)
    elseif buffer === :MH
        return (-25497.5, 14.330, 0.019)
    elseif buffer === :WM
        return (-32807.0, 13.012, 0.083)
    elseif buffer === :QIF
        return (-29435.7, 7.391, 0.044)
    else
        throw(ArgumentError("Unknown redox buffer: $buffer"))
    end
end

"""
Compute absolute log10(fO2 [bar]) of a named redox buffer at specified (T, P).

$(SIGNATURES)

Supports solid-oxide buffers (:IW, :IW_Frost, :QFM, :NNO, :MH, :WM, :QIF) and the
graphite-CO-CO2 (:CCO) buffer via exact fugacity inversion.

# Arguments
- `buffer`: Redox buffer symbol (:IW, :IW_Frost, :QFM, :NNO, :MH, :WM, :QIF, :CCO)
- `T_K`: Temperature [K]
- `P_Pa`: Total pressure [Pa] (or total C-O gas pressure for :CCO)

# Returns
- `Float64`: log10 of oxygen fugacity [bar]

# Raises
- `DomainError`: If T_K <= 0, non-finite, or P_Pa < 0
- `ArgumentError`: If buffer symbol is not recognized

# References
- French, B. M. (1966), Science, 153, 733-740. DOI: 10.1126/science.153.3737.733
- Frost, B. R. (1991), Rev. Mineral., 25, 1-9. DOI: 10.1515/9781501508684-004
"""
function log10_fo2_of_buffer(buffer::Symbol, T_K::Real, P_Pa::Real)::Float64
    T = Float64(T_K)
    if T <= 0.0 || !isfinite(T)
        throw(DomainError(T, "Temperature must be > 0 and finite"))
    end
    P = Float64(P_Pa)
    if P < 0.0 || !isfinite(P)
        throw(DomainError(P, "Pressure must be >= 0 and finite"))
    end

    if buffer === :CCO
        if T < 100.0
            throw(
                DomainError(T, "Temperature must be >= 100 K for CCO graphite equilibrium")
            )
        end
        P_bar = P * 1.0e-5
        if P_bar <= 0.0
            throw(DomainError(P, "Pressure must be > 0 for CCO graphite equilibrium"))
        end
        # Invert C + 0.5 O2 <=> CO and C + O2 <=> CO2 equilibrium where P_bar = f_CO + f_CO2
        log_k_co = 5785.0 / T + 4.545
        log_k_co2 = 20590.0 / T - 0.043
        K_co = 10.0^log_k_co
        K_co2 = 10.0^log_k_co2

        # Numerically stable quadratic root avoiding cancellation when 4*K_co2*P_bar << K_co^2
        # x = 2*P_bar / (K_co + sqrt(K_co^2 + 4*K_co2*P_bar))
        discriminant = K_co^2 + 4.0 * K_co2 * P_bar
        x = 2.0 * P_bar / (K_co + sqrt(discriminant))
        return 2.0 * log10(x)
    else
        A, B, C = _buffer_coeffs(buffer)
        P_bar = P * 1.0e-5
        return A / T + B + C * (P_bar - 1.0) / T
    end
end

"""
Convert a relative buffer offset to absolute log10(fO2 [bar]).

$(SIGNATURES)

# Arguments
- `delta_val`: Offset relative to the specified buffer in log10 units
- `buffer`: Buffer symbol
- `T_K`: Temperature [K]
- `P_Pa`: Total pressure [Pa]

# Returns
- `Float64`: Absolute log10(fO2 [bar])
"""
@inline function delta_buffer_to_log10_fo2(
    delta_val::Real, buffer::Symbol, T_K::Real, P_Pa::Real
)::Float64
    d = Float64(delta_val)
    if !isfinite(d)
        throw(DomainError(d, "delta_val must be finite"))
    end
    return log10_fo2_of_buffer(buffer, T_K, P_Pa) + d
end

"""
Convert absolute log10(fO2 [bar]) to a relative buffer offset.

$(SIGNATURES)

# Arguments
- `log10_fo2`: Absolute log10(fO2 [bar])
- `buffer`: Reference buffer symbol
- `T_K`: Temperature [K]
- `P_Pa`: Total pressure [Pa]

# Returns
- `Float64`: Offset relative to buffer in log10 units
"""
@inline function log10_fo2_to_delta_buffer(
    log10_fo2::Real, buffer::Symbol, T_K::Real, P_Pa::Real
)::Float64
    lfo2 = Float64(log10_fo2)
    if !isfinite(lfo2)
        throw(DomainError(lfo2, "log10_fo2 must be finite"))
    end
    return lfo2 - log10_fo2_of_buffer(buffer, T_K, P_Pa)
end

"""
Convert a relative redox offset from one buffer frame to another.

$(SIGNATURES)

Preserves exact round-trip identity to floating-point precision.

# Arguments
- `val`: Offset in log10 units relative to `from_buf`
- `from_buf`: Source buffer symbol
- `to_buf`: Destination buffer symbol
- `T_K`: Temperature [K]
- `P_Pa`: Total pressure [Pa]

# Returns
- `Float64`: Offset in log10 units relative to `to_buf`
"""
@inline function convert_redox_buffer(
    val::Real, from_buf::Symbol, to_buf::Symbol, T_K::Real, P_Pa::Real
)::Float64
    lfo2 = delta_buffer_to_log10_fo2(val, from_buf, T_K, P_Pa)
    return log10_fo2_to_delta_buffer(lfo2, to_buf, T_K, P_Pa)
end

"""
Identify the local controlling redox buffer and regime for a simulation cell.

$(SIGNATURES)

# Arguments
- `w_metal_fe`: Mass fraction of metallic iron (Fe0) in [0, 1]
- `w_graphite`: Mass fraction of elemental carbon (graphite/carbide) in [0, 1]
- `x_ferric`: Molar fraction of ferric iron (Fe3+ / Sigma Fe) in [0, 1]

# Keyword Arguments
- `tol`: Detection threshold for phase presence (default: 1.0e-6)

# Returns
- `Tuple{Symbol, Symbol}`: (controlling_buffer, regime_description)

# Raises
- `DomainError`: If any fraction is outside [0, 1] or non-finite
"""
function local_controlling_buffer(
    w_metal_fe::Real, w_graphite::Real, x_ferric::Real; tol::Real=1.0e-6
)::Tuple{Symbol,Symbol}
    w_fe = Float64(w_metal_fe)
    (isfinite(w_fe) && 0.0 <= w_fe <= 1.0) ||
        throw(DomainError(w_fe, "w_metal_fe must be in [0, 1] and finite"))
    w_gr = Float64(w_graphite)
    (isfinite(w_gr) && 0.0 <= w_gr <= 1.0) ||
        throw(DomainError(w_gr, "w_graphite must be in [0, 1] and finite"))
    x_fe3 = Float64(x_ferric)
    (isfinite(x_fe3) && 0.0 <= x_fe3 <= 1.0) ||
        throw(DomainError(x_fe3, "x_ferric must be in [0, 1] and finite"))
    t = Float64(tol)
    (isfinite(t) && t >= 0.0) || throw(DomainError(t, "tol must be >= 0 and finite"))

    if w_fe > t
        return (:IW, :metal_saturated)
    elseif w_gr > t
        return (:CCO, :graphite_saturated)
    elseif x_fe3 > t
        return (:QFM, :silicate_melt)
    else
        return (:QFM, :gas_ratio_fallback)
    end
end

"""
Redox active component inventory in moles for Evans (2012) electron accounting.

$(SIGNATURES)

# Fields
- `n_Fe0`: Moles of metallic iron (Fe0)
- `n_Fe2`: Moles of ferrous iron (Fe2+)
- `n_Fe3`: Moles of ferric iron (Fe3+)
- `n_H2`: Moles of molecular hydrogen (H2)
- `n_H2O`: Moles of water (H2O)
- `n_C_graphite`: Moles of elemental carbon (C0)
- `n_CO`: Moles of carbon monoxide (CO)
- `n_CO2`: Moles of carbon dioxide (CO2)
- `n_CH4`: Moles of methane (CH4)
- `n_Fe3C`: Moles of cohenite (Fe3C)
- `n_S_sulfide`: Moles of sulfide (S2-)
- `n_S2`: Moles of diatomic sulfur gas (S2)
- `n_SO2`: Moles of sulfur dioxide (SO2)
- `n_SO4`: Moles of sulfate (SO4 2-)
- `n_P_phosphide`: Moles of phosphide (P3-)
- `n_P_phosphate`: Moles of phosphate (P5+)
"""
struct RedoxComponents
    n_Fe0::Float64
    n_Fe2::Float64
    n_Fe3::Float64
    n_H2::Float64
    n_H2O::Float64
    n_C_graphite::Float64
    n_CO::Float64
    n_CO2::Float64
    n_CH4::Float64
    n_Fe3C::Float64
    n_S_sulfide::Float64
    n_S2::Float64
    n_SO2::Float64
    n_SO4::Float64
    n_P_phosphide::Float64
    n_P_phosphate::Float64

    function RedoxComponents(;
        n_Fe0::Real=0.0,
        n_Fe2::Real=0.0,
        n_Fe3::Real=0.0,
        n_H2::Real=0.0,
        n_H2O::Real=0.0,
        n_C_graphite::Real=0.0,
        n_CO::Real=0.0,
        n_CO2::Real=0.0,
        n_CH4::Real=0.0,
        n_Fe3C::Real=0.0,
        n_S_sulfide::Real=0.0,
        n_S2::Real=0.0,
        n_SO2::Real=0.0,
        n_SO4::Real=0.0,
        n_P_phosphide::Real=0.0,
        n_P_phosphate::Real=0.0,
    )
        fields = (
            n_Fe0,
            n_Fe2,
            n_Fe3,
            n_H2,
            n_H2O,
            n_C_graphite,
            n_CO,
            n_CO2,
            n_CH4,
            n_Fe3C,
            n_S_sulfide,
            n_S2,
            n_SO2,
            n_SO4,
            n_P_phosphide,
            n_P_phosphate,
        )
        for v in fields
            vf = Float64(v)
            if !isfinite(vf) || vf < 0.0
                throw(
                    DomainError(
                        vf, "Redox component molar inventory must be >= 0 and finite"
                    ),
                )
            end
        end
        return new(
            Float64(n_Fe0),
            Float64(n_Fe2),
            Float64(n_Fe3),
            Float64(n_H2),
            Float64(n_H2O),
            Float64(n_C_graphite),
            Float64(n_CO),
            Float64(n_CO2),
            Float64(n_CH4),
            Float64(n_Fe3C),
            Float64(n_S_sulfide),
            Float64(n_S2),
            Float64(n_SO2),
            Float64(n_SO4),
            Float64(n_P_phosphide),
            Float64(n_P_phosphate),
        )
    end
end

"""
Compute extensive redox budget RB [mol e-] following Evans (2012).

$(SIGNATURES)

Calculates total moles of electrons required to bring the assemblage to a
specified reference state:
`RB = sum_i n_i * nu_i`

# Arguments
- `c`: `RedoxComponents` inventory

# Keyword Arguments
- `reference`: Reference state (`:mantle` for Fe2+, C0, S2-, H+, O2-, P5+;
  `:crust` for Fe3+, C4+, S6+, H+, O2-, P5+)

# Returns
- `Float64`: Extensive redox budget [mol e-]

# References
- Evans, K. A. (2012), "The redox budget of subduction zones",
  Earth-Science Reviews, 113, 11-32. DOI: 10.1016/j.earscirev.2012.03.003
"""
function compute_redox_budget(c::RedoxComponents; reference::Symbol=:mantle)::Float64
    if reference === :mantle
        # Mantle reference: Fe2+ (+2), C0 (0), S2- (-2), H+ (+1), O2- (-2), P5+ (+5)
        # nu_i = z_i - z_ref,i is the electrons added to reach reference state
        return (
            -2.0 * c.n_Fe0 +
            0.0 * c.n_Fe2 +
            1.0 * c.n_Fe3 +
            -2.0 * c.n_H2 +
            0.0 * c.n_H2O +
            0.0 * c.n_C_graphite +
            2.0 * c.n_CO +
            4.0 * c.n_CO2 +
            -4.0 * c.n_CH4 +
            -6.0 * c.n_Fe3C +
            0.0 * c.n_S_sulfide +
            4.0 * c.n_S2 +
            6.0 * c.n_SO2 +
            8.0 * c.n_SO4 +
            -8.0 * c.n_P_phosphide +
            0.0 * c.n_P_phosphate
        )
    elseif reference === :crust
        # Crust reference: Fe3+ (+3), C4+ (+4), S6+ (+6), H+ (+1), O2- (-2), P5+ (+5)
        return (
            -3.0 * c.n_Fe0 +
            -1.0 * c.n_Fe2 +
            0.0 * c.n_Fe3 +
            -2.0 * c.n_H2 +
            0.0 * c.n_H2O +
            -4.0 * c.n_C_graphite +
            -2.0 * c.n_CO +
            0.0 * c.n_CO2 +
            -8.0 * c.n_CH4 +
            -13.0 * c.n_Fe3C +
            -8.0 * c.n_S_sulfide +
            -12.0 * c.n_S2 +
            -2.0 * c.n_SO2 +
            0.0 * c.n_SO4 +
            -8.0 * c.n_P_phosphide +
            0.0 * c.n_P_phosphate
        )
    else
        throw(
            ArgumentError("Unknown reference state: $reference. Must be :mantle or :crust")
        )
    end
end

"""
Compute specific redox budget RB_M [mol e- / kg] following Evans (2012).

$(SIGNATURES)

# Arguments
- `c`: `RedoxComponents` inventory
- `mass_kg`: Total mass of the system [kg]

# Keyword Arguments
- `reference`: Reference state (`:mantle` or `:crust`)

# Returns
- `Float64`: Specific redox budget [mol e- / kg]
"""
function compute_specific_redox_budget(
    c::RedoxComponents, mass_kg::Real; reference::Symbol=:mantle
)::Float64
    m = Float64(mass_kg)
    if m <= 0.0 || !isfinite(m)
        throw(DomainError(m, "Mass must be > 0 and finite"))
    end
    return compute_redox_budget(c; reference=reference) / m
end

"""
Update redox component inventory during serpentinization reaction.

$(SIGNATURES)

Models the reaction: `3 FeO (Fe2+) + H2O -> Fe3O4 (1 Fe2+ + 2 Fe3+) + H2`.
This reaction exactly conserves the extensive redox budget RB.

# Arguments
- `c`: Initial `RedoxComponents`
- `delta_n_h2o`: Moles of H2O reacted

# Returns
- `RedoxComponents`: Updated inventory

# Raises
- `DomainError`: If delta_n_h2o < 0, non-finite, or exceeds available reactants
"""
function serpentinize_redox_budget(c::RedoxComponents, delta_n_h2o::Real)::RedoxComponents
    dn = Float64(delta_n_h2o)
    if !isfinite(dn) || dn < 0.0
        throw(DomainError(dn, "delta_n_h2o must be >= 0 and finite"))
    end
    if 2.0 * dn > c.n_Fe2 || dn > c.n_H2O
        throw(
            DomainError(
                dn, "Serpentinization requires more FeO or H2O than present in inventory"
            ),
        )
    end
    return RedoxComponents(;
        n_Fe0=c.n_Fe0,
        n_Fe2=c.n_Fe2 - 2.0 * dn,
        n_Fe3=c.n_Fe3 + 2.0 * dn,
        n_H2=c.n_H2 + dn,
        n_H2O=c.n_H2O - dn,
        n_C_graphite=c.n_C_graphite,
        n_CO=c.n_CO,
        n_CO2=c.n_CO2,
        n_CH4=c.n_CH4,
        n_Fe3C=c.n_Fe3C,
        n_S_sulfide=c.n_S_sulfide,
        n_S2=c.n_S2,
        n_SO2=c.n_SO2,
        n_SO4=c.n_SO4,
        n_P_phosphide=c.n_P_phosphide,
        n_P_phosphate=c.n_P_phosphate,
    )
end

"""
Partition redox components during core segregation.

$(SIGNATURES)

Transfers metallic Fe0, cohenite, and schreibersite into the core reservoir.
Conserves total whole-body electrons: `RB_bulk = RB_mantle + RB_core`.

# Arguments
- `c`: Bulk planetesimal `RedoxComponents`
- `fraction_to_core`: Fraction of metallic phases segregated into the core in [0, 1]

# Returns
- `Tuple{RedoxComponents, RedoxComponents}`: `(c_mantle, c_core)`

# Raises
- `DomainError`: If fraction_to_core is outside [0, 1] or non-finite
"""
function segregate_core_redox_budget(
    c::RedoxComponents, fraction_to_core::Real
)::Tuple{RedoxComponents,RedoxComponents}
    f = Float64(fraction_to_core)
    if !isfinite(f) || f < 0.0 || f > 1.0
        throw(DomainError(f, "fraction_to_core must be in [0, 1] and finite"))
    end

    c_core = RedoxComponents(;
        n_Fe0=c.n_Fe0 * f, n_Fe3C=c.n_Fe3C * f, n_P_phosphide=c.n_P_phosphide * f
    )

    c_mantle = RedoxComponents(;
        n_Fe0=c.n_Fe0 * (1.0 - f),
        n_Fe2=c.n_Fe2,
        n_Fe3=c.n_Fe3,
        n_H2=c.n_H2,
        n_H2O=c.n_H2O,
        n_C_graphite=c.n_C_graphite,
        n_CO=c.n_CO,
        n_CO2=c.n_CO2,
        n_CH4=c.n_CH4,
        n_Fe3C=c.n_Fe3C * (1.0 - f),
        n_S_sulfide=c.n_S_sulfide,
        n_S2=c.n_S2,
        n_SO2=c.n_SO2,
        n_SO4=c.n_SO4,
        n_P_phosphide=c.n_P_phosphide * (1.0 - f),
        n_P_phosphate=c.n_P_phosphate,
    )

    return (c_mantle, c_core)
end

"""
Subtract vented gas volatiles from residual rock redox inventory.

$(SIGNATURES)

Conserves total electrons across rock and gas reservoirs:
`RB_rock_initial = RB_rock_final + RB_gas_vented`.

# Arguments
- `c_rock`: Initial rock `RedoxComponents`
- `c_vent`: Vented gas `RedoxComponents`

# Returns
- `RedoxComponents`: Updated rock inventory

# Raises
- `DomainError`: If any vented gas quantity exceeds the available rock inventory
"""
function vent_gas_redox_budget(
    c_rock::RedoxComponents, c_vent::RedoxComponents
)::RedoxComponents
    if c_vent.n_Fe0 > 0.0 ||
        c_vent.n_Fe2 > 0.0 ||
        c_vent.n_Fe3 > 0.0 ||
        c_vent.n_C_graphite > 0.0 ||
        c_vent.n_Fe3C > 0.0 ||
        c_vent.n_S_sulfide > 0.0 ||
        c_vent.n_SO4 > 0.0 ||
        c_vent.n_P_phosphide > 0.0 ||
        c_vent.n_P_phosphate > 0.0
        throw(
            DomainError(
                c_vent, "Vented gas inventory cannot contain non-volatile condensed species"
            ),
        )
    end
    if c_vent.n_H2 > c_rock.n_H2 ||
        c_vent.n_H2O > c_rock.n_H2O ||
        c_vent.n_CO > c_rock.n_CO ||
        c_vent.n_CO2 > c_rock.n_CO2 ||
        c_vent.n_CH4 > c_rock.n_CH4 ||
        c_vent.n_S2 > c_rock.n_S2 ||
        c_vent.n_SO2 > c_rock.n_SO2
        throw(
            DomainError(
                c_vent, "Vented gas quantity exceeds available rock reservoir inventory"
            ),
        )
    end

    return RedoxComponents(;
        n_Fe0=c_rock.n_Fe0,
        n_Fe2=c_rock.n_Fe2,
        n_Fe3=c_rock.n_Fe3,
        n_H2=c_rock.n_H2 - c_vent.n_H2,
        n_H2O=c_rock.n_H2O - c_vent.n_H2O,
        n_C_graphite=c_rock.n_C_graphite,
        n_CO=c_rock.n_CO - c_vent.n_CO,
        n_CO2=c_rock.n_CO2 - c_vent.n_CO2,
        n_CH4=c_rock.n_CH4 - c_vent.n_CH4,
        n_Fe3C=c_rock.n_Fe3C,
        n_S_sulfide=c_rock.n_S_sulfide,
        n_S2=c_rock.n_S2 - c_vent.n_S2,
        n_SO2=c_rock.n_SO2 - c_vent.n_SO2,
        n_SO4=c_rock.n_SO4,
        n_P_phosphide=c_rock.n_P_phosphide,
        n_P_phosphate=c_rock.n_P_phosphate,
    )
end

"""
Update redox component inventory during organic matter pyrolysis (Evans 2012).

$(SIGNATURES)

Models breakdown of refractory organic carbon into graphite residue and carbon
volatile gases (CO, CO2, CH4), conserving carbon atoms and extensive electron budget RB.

# Arguments
- `c`: Initial `RedoxComponents` inventory
- `delta_n_c_iom`: Moles of organic carbon pyrolyzed
- `delta_n_gr`: Moles of solid graphite residue formed
- `delta_n_co`: Moles of CO gas produced
- `delta_n_co2`: Moles of CO2 gas produced
- `delta_n_ch4`: Moles of CH4 gas produced

# Keyword Arguments
- `delta_n_h2`: Explicit change in H2 moles (default: 0.0)
- `delta_n_h2o`: Explicit change in H2O moles (default: 0.0)
- `delta_n_fe0`: Explicit change in Fe0 moles (default: 0.0)
- `delta_n_fe2`: Explicit change in Fe2+ moles (default: 0.0)
- `delta_n_fe3`: Explicit change in Fe3+ moles (default: 0.0)
- `delta_n_h_organic`: Moles of neutral hydrogen atoms that the organic matter gives to CH4,
  with 1 electron each (default: 0.0). RB of the inventory falls by this amount, because the
  inventory does not count organic hydrogen.
- `auto_balance`: Balance electron deficit by reducing or oxidizing iron/water (default: true)
- `reference`: Reference state for electron accounting (default: `:mantle`)

# Returns
- `RedoxComponents`: Updated redox component inventory

# Raises
- `DomainError` if the organic hydrogen exceeds 4 atoms per methane molecule, amounts
  are negative or nonfinite, carbon is not conserved or oxidants are exhausted.
"""
function pyrolyze_redox_budget(
    c::RedoxComponents,
    delta_n_c_iom::Real,
    delta_n_gr::Real,
    delta_n_co::Real,
    delta_n_co2::Real,
    delta_n_ch4::Real;
    delta_n_h2::Real=0.0,
    delta_n_h2o::Real=0.0,
    delta_n_fe0::Real=0.0,
    delta_n_fe2::Real=0.0,
    delta_n_fe3::Real=0.0,
    delta_n_h_organic::Real=0.0,
    auto_balance::Bool=true,
    reference::Symbol=:mantle,
)::RedoxComponents
    (reference === :mantle || reference === :crust) ||
        throw(ArgumentError("reference must be :mantle or :crust, got '$reference'"))

    d_c = Float64(delta_n_c_iom)
    d_gr = Float64(delta_n_gr)
    d_co = Float64(delta_n_co)
    d_co2 = Float64(delta_n_co2)
    d_ch4 = Float64(delta_n_ch4)

    (isfinite(d_c) && d_c >= 0.0) ||
        throw(DomainError(d_c, "delta_n_c_iom must be >= 0 and finite"))
    (isfinite(d_gr) && d_gr >= 0.0) ||
        throw(DomainError(d_gr, "delta_n_gr must be >= 0 and finite"))
    (isfinite(d_co) && d_co >= 0.0) ||
        throw(DomainError(d_co, "delta_n_co must be >= 0 and finite"))
    (isfinite(d_co2) && d_co2 >= 0.0) ||
        throw(DomainError(d_co2, "delta_n_co2 must be >= 0 and finite"))
    (isfinite(d_ch4) && d_ch4 >= 0.0) ||
        throw(DomainError(d_ch4, "delta_n_ch4 must be >= 0 and finite"))

    d_c_sum = d_gr + d_co + d_co2 + d_ch4
    if abs(d_c - d_c_sum) > 1.0e-9 * max(1.0, d_c)
        throw(
            DomainError(
                d_c,
                "Pyrolysis carbon products (sum = $d_c_sum) must equal delta_n_c_iom ($d_c)",
            ),
        )
    end

    d_fe0 = Float64(delta_n_fe0)
    d_fe2 = Float64(delta_n_fe2)
    d_fe3 = Float64(delta_n_fe3)
    d_h2 = Float64(delta_n_h2)
    d_h2o = Float64(delta_n_h2o)

    # Net electron transfer from carbon oxidation/reduction
    # nu(CO)=+2, nu(CO2)=+4, nu(CH4)=-4 relative to C0; organic hydrogen pays 1 e- per atom
    d_h = Float64(delta_n_h_organic)
    0.0 <= d_h <= 4.0 * d_ch4 ||
        throw(DomainError(d_h, "delta_n_h_organic must be in [0, 4 delta_n_ch4], got $d_h"))
    delta_rb_c = 2.0 * d_co + 4.0 * d_co2 - (4.0 * d_ch4 - d_h)

    if auto_balance &&
        d_fe0 == 0.0 &&
        d_fe2 == 0.0 &&
        d_fe3 == 0.0 &&
        d_h2 == 0.0 &&
        d_h2o == 0.0
        if delta_rb_c > 1.0e-14
            rem_rb = delta_rb_c

            red_fe3 = min(c.n_Fe3, rem_rb)
            d_fe3 -= red_fe3
            d_fe2 += red_fe3
            rem_rb -= red_fe3

            if rem_rb > 1.0e-14
                avail_fe2 = c.n_Fe2 + d_fe2
                red_fe2 = min(avail_fe2, rem_rb / 2.0)
                d_fe2 -= red_fe2
                d_fe0 += red_fe2
                rem_rb -= 2.0 * red_fe2
            end

            if rem_rb > 1.0e-14
                red_h2o = min(c.n_H2O, rem_rb / 2.0)
                d_h2o -= red_h2o
                d_h2 += red_h2o
                rem_rb -= 2.0 * red_h2o
            end

            if rem_rb > 1.0e-10 * max(1.0, delta_rb_c)
                throw(
                    DomainError(
                        rem_rb, "Insufficient rock oxidants to balance carbon oxidation"
                    ),
                )
            end
        elseif delta_rb_c < -1.0e-14
            rem_rb = -delta_rb_c

            ox_fe0 = min(c.n_Fe0, rem_rb / 2.0)
            d_fe0 -= ox_fe0
            d_fe2 += ox_fe0
            rem_rb -= 2.0 * ox_fe0

            if rem_rb > 1.0e-14
                avail_fe2 = c.n_Fe2 + d_fe2
                ox_fe2 = min(avail_fe2, rem_rb)
                d_fe2 -= ox_fe2
                d_fe3 += ox_fe2
                rem_rb -= ox_fe2
            end

            if rem_rb > 1.0e-14
                ox_h2 = min(c.n_H2, rem_rb / 2.0)
                d_h2 -= ox_h2
                d_h2o += ox_h2
                rem_rb -= 2.0 * ox_h2
            end

            if rem_rb > 1.0e-10 * max(1.0, -delta_rb_c)
                throw(
                    DomainError(
                        rem_rb, "Insufficient rock reductants to balance carbon reduction"
                    ),
                )
            end
        end
    end

    return RedoxComponents(;
        n_Fe0=max(0.0, c.n_Fe0 + d_fe0),
        n_Fe2=max(0.0, c.n_Fe2 + d_fe2),
        n_Fe3=max(0.0, c.n_Fe3 + d_fe3),
        n_H2=max(0.0, c.n_H2 + d_h2),
        n_H2O=max(0.0, c.n_H2O + d_h2o),
        n_C_graphite=c.n_C_graphite + d_gr,
        n_CO=c.n_CO + d_co,
        n_CO2=c.n_CO2 + d_co2,
        n_CH4=c.n_CH4 + d_ch4,
        n_Fe3C=c.n_Fe3C,
        n_S_sulfide=c.n_S_sulfide,
        n_S2=c.n_S2,
        n_SO2=c.n_SO2,
        n_SO4=c.n_SO4,
        n_P_phosphide=c.n_P_phosphide,
        n_P_phosphate=c.n_P_phosphate,
    )
end

"""
Assemble a `RedoxComponents` inventory for a single marker or parcel from state.

$(SIGNATURES)

# Arguments
- `n_Fe0`: Moles of metallic iron
- `n_Fe2`: Moles of ferrous iron
- `n_Fe3`: Moles of ferric iron

# Keyword Arguments
- `n_H2`: Moles of H2 (default: 0.0)
- `n_H2O`: Moles of H2O (default: 0.0)
- `n_C_graphite`: Moles of C graphite (default: 0.0)
- `n_CO`: Moles of CO (default: 0.0)
- `n_CO2`: Moles of CO2 (default: 0.0)
- `n_CH4`: Moles of CH4 (default: 0.0)
- `n_Fe3C`: Moles of Fe3C (default: 0.0)
- `n_S_sulfide`: Moles of sulfide (default: 0.0)
- `n_S2`: Moles of S2 (default: 0.0)
- `n_SO2`: Moles of SO2 (default: 0.0)
- `n_SO4`: Moles of SO4 (default: 0.0)
- `n_P_phosphide`: Moles of phosphide (default: 0.0)
- `n_P_phosphate`: Moles of phosphate (default: 0.0)

# Returns
- `RedoxComponents`
"""
function marker_redox_components(
    n_Fe0::Real,
    n_Fe2::Real,
    n_Fe3::Real;
    n_H2::Real=0.0,
    n_H2O::Real=0.0,
    n_C_graphite::Real=0.0,
    n_CO::Real=0.0,
    n_CO2::Real=0.0,
    n_CH4::Real=0.0,
    n_Fe3C::Real=0.0,
    n_S_sulfide::Real=0.0,
    n_S2::Real=0.0,
    n_SO2::Real=0.0,
    n_SO4::Real=0.0,
    n_P_phosphide::Real=0.0,
    n_P_phosphate::Real=0.0,
)::RedoxComponents
    return RedoxComponents(;
        n_Fe0=max(0.0, Float64(n_Fe0)),
        n_Fe2=max(0.0, Float64(n_Fe2)),
        n_Fe3=max(0.0, Float64(n_Fe3)),
        n_H2=max(0.0, Float64(n_H2)),
        n_H2O=max(0.0, Float64(n_H2O)),
        n_C_graphite=max(0.0, Float64(n_C_graphite)),
        n_CO=max(0.0, Float64(n_CO)),
        n_CO2=max(0.0, Float64(n_CO2)),
        n_CH4=max(0.0, Float64(n_CH4)),
        n_Fe3C=max(0.0, Float64(n_Fe3C)),
        n_S_sulfide=max(0.0, Float64(n_S_sulfide)),
        n_S2=max(0.0, Float64(n_S2)),
        n_SO2=max(0.0, Float64(n_SO2)),
        n_SO4=max(0.0, Float64(n_SO4)),
        n_P_phosphide=max(0.0, Float64(n_P_phosphide)),
        n_P_phosphate=max(0.0, Float64(n_P_phosphate)),
    )
end

"""
Compute local oxygen fugacity offset relative to Iron-Wüstite buffer (ΔIW) from redox inventory.

$(SIGNATURES)

# Arguments
- `c`: `RedoxComponents` inventory
- `T_K`: Temperature [K]
- `P_Pa`: Pressure [Pa]

# Keyword Arguments
- `deltaIW_min`: Minimum clamp limit (default: -6.0)
- `deltaIW_max`: Maximum clamp limit (default: 6.0)
- `initial_x_ferric`: Reference ferric iron molar fraction in silicate (default: 0.05)
- `graphite_buffer_active`: Enable graphite-CO-CO2 (CCO) buffer when metal exhausts (default: true)
- `w_graphite_threshold`: Threshold for active graphite buffering in mass fraction (default: 1.0e-6)

# Returns
- `Float64`: ΔIW [log10 units]
"""
function local_delta_iw(
    c::RedoxComponents,
    T_K::Real,
    P_Pa::Real;
    deltaIW_min::Real=-6.0,
    deltaIW_max::Real=6.0,
    initial_x_ferric::Real=0.05,
    graphite_buffer_active::Bool=true,
    w_graphite_threshold::Real=1.0e-6,
)::Float64
    T = Float64(T_K)
    T > 0.0 || throw(DomainError(T, "T_K must be positive"))
    P = Float64(P_Pa)
    P >= 0.0 || throw(DomainError(P, "P_Pa must be non-negative"))
    d_min = Float64(deltaIW_min)
    d_max = Float64(deltaIW_max)
    d_min <= d_max || throw(ArgumentError("deltaIW_min must be <= deltaIW_max"))

    tot_fe = c.n_Fe0 + c.n_Fe2 + c.n_Fe3
    x_fe_ref = clamp(Float64(initial_x_ferric), 1.0e-6, 1.0 - 1.0e-6)
    ratio_ref = x_fe_ref / (1.0 - x_fe_ref)

    # Compute silicate buffer value if iron oxides are present
    delta_sil = if c.n_Fe2 > 1.0e-12
        if c.n_Fe3 > 1.0e-12
            ratio = c.n_Fe3 / c.n_Fe2
            clamp(4.0 * log10(ratio / ratio_ref), d_min, d_max)
        else
            d_min
        end
    elseif c.n_Fe3 > 1.0e-12
        d_max
    else
        nothing
    end

    # Graphite CCO buffer offset relative to IW
    delta_cco = if graphite_buffer_active && c.n_C_graphite > 1.0e-12
        P_eff = P > 0.0 ? P : 1.0e5
        T_eff = max(T, 100.0)
        clamp(
            log10_fo2_of_buffer(:CCO, T_eff, P_eff) -
            log10_fo2_of_buffer(:IW, T_eff, P_eff),
            d_min,
            d_max,
        )
    else
        nothing
    end

    # Target non-metal buffer: graphite (CCO) or silicate ferric/ferrous
    delta_target = if delta_cco !== nothing && delta_sil !== nothing
        w_gr_thresh = max(1.0e-12, Float64(w_graphite_threshold))
        w_graphite = c.n_C_graphite * M_C
        w_gr = clamp(w_graphite / w_gr_thresh, 0.0, 1.0)
        w_gr * delta_cco + (1.0 - w_gr) * delta_sil
    elseif delta_cco !== nothing
        delta_cco
    else
        delta_sil
    end

    # Metal-saturated buffer branch
    if tot_fe > 0.0 && c.n_Fe0 > 0.0
        x_feo = (c.n_Fe2 + c.n_Fe3) / tot_fe
        delta_metal = if x_feo > 1.0e-6
            clamp(2.0 * log10(x_feo), d_min, min(0.0, d_max))
        else
            d_min
        end

        if delta_target !== nothing
            # Smoothly transition from metal-buffered to target buffer as metal exhausts
            w_metal = clamp((c.n_Fe0 / tot_fe) / 1.0e-3, 0.0, 1.0)
            return w_metal * delta_metal + (1.0 - w_metal) * delta_target
        else
            return delta_metal
        end
    end

    if delta_target !== nothing
        return delta_target
    end

    if c.n_H2 > 1.0e-12 && c.n_H2O > 1.0e-12
        lfo2_iw = log10_fo2_of_buffer(:IW, T, P)
        log_k = LOGK_H2O[1] / T + LOGK_H2O[2]
        lfo2_gas = 2.0 * (log10(c.n_H2O / c.n_H2) - log_k)
        return clamp(lfo2_gas - lfo2_iw, d_min, d_max)
    end

    return clamp(0.0, d_min, d_max)
end

"""
Compute equilibrium molar ferric-to-ferrous ratio in silicate melt at a given ΔIW offset.

$(SIGNATURES)

# Arguments
- `T_K`: Temperature [K]
- `P_Pa`: Pressure [Pa]
- `delta_IW`: Oxygen fugacity offset relative to Iron-Wüstite buffer [log10 units]

# Keyword Arguments
- `initial_x_ferric`: Reference ferric iron molar fraction at ΔIW = 0 (default: 0.05)

# Returns
- `Float64`: Equilibrium molar ratio `n_Fe3 / n_Fe2`

# Raises
- `DomainError`: If `T_K <= 0`, `P_Pa < 0`, or inputs are non-finite
"""
function compute_melt_ferric_ferrous_ratio(
    T_K::Real, P_Pa::Real, delta_IW::Real; initial_x_ferric::Real=0.05
)::Float64
    T = Float64(T_K)
    (isfinite(T) && T > 0.0) || throw(DomainError(T, "T_K must be positive and finite"))
    P = Float64(P_Pa)
    (isfinite(P) && P >= 0.0) ||
        throw(DomainError(P, "P_Pa must be non-negative and finite"))
    d_iw = Float64(delta_IW)
    isfinite(d_iw) || throw(DomainError(d_iw, "delta_IW must be finite"))

    x_fe_ref = Float64(initial_x_ferric)
    (isfinite(x_fe_ref) && 0.0 < x_fe_ref < 1.0) ||
        throw(DomainError(x_fe_ref, "initial_x_ferric must be in (0, 1) and finite"))
    ratio_ref = x_fe_ref / (1.0 - x_fe_ref)
    return ratio_ref * 10.0^(0.25 * clamp(d_iw, -50.0, 50.0))
end

"""
Equilibrate molten silicate iron species with metallic iron via comproportionation.

$(SIGNATURES)

Models the reaction `2 Fe3+ + Fe0 <=> 3 Fe2+` across melt fraction `F_melt`,
conserving total iron atoms, oxygen atoms, and Evans (2012) electron budget `RB`.

# Arguments
- `c`: Initial `RedoxComponents` inventory
- `T_K`: Temperature [K]
- `P_Pa`: Pressure [Pa]
- `F_melt`: Silicate melt fraction in [0, 1]

# Keyword Arguments
- `delta_IW`: Optional target ΔIW offset (default: `0.0` at Iron-Wüstite equilibrium)
- `initial_x_ferric`: Reference ferric iron molar fraction at ΔIW = 0 (default: 0.05)

# Returns
- `RedoxComponents`: Updated redox component inventory
"""
function equilibrate_melt_redox_fe(
    c::RedoxComponents,
    T_K::Real,
    P_Pa::Real,
    F_melt::Real;
    delta_IW::Union{Nothing,Real}=nothing,
    initial_x_ferric::Real=0.05,
)::RedoxComponents
    F_m = Float64(F_melt)
    (isfinite(F_m) && 0.0 <= F_m <= 1.0) ||
        throw(DomainError(F_m, "F_melt must be in [0, 1] and finite"))

    tot_sil_fe = c.n_Fe2 + c.n_Fe3
    if F_m <= 0.0 || tot_sil_fe <= 1.0e-12 || (c.n_Fe0 <= 1.0e-12 && delta_IW === nothing)
        return c
    end

    target_diw = delta_IW !== nothing ? Float64(delta_IW) : 0.0
    r_eq = compute_melt_ferric_ferrous_ratio(
        T_K, P_Pa, target_diw; initial_x_ferric=initial_x_ferric
    )
    x_eq = r_eq / (1.0 + r_eq)

    # Reaction extent xi for 2 Fe3+ + Fe0 -> 3 Fe2+
    xi_star = (F_m * (c.n_Fe3 - x_eq * tot_sil_fe)) / (2.0 + F_m * x_eq)
    xi = if xi_star >= 0.0
        min(xi_star, c.n_Fe0, 0.5 * c.n_Fe3)
    else
        max(xi_star, -c.n_Fe2 / 3.0)
    end

    return RedoxComponents(;
        n_Fe0=max(0.0, c.n_Fe0 - xi),
        n_Fe2=max(0.0, c.n_Fe2 + 3.0 * xi),
        n_Fe3=max(0.0, c.n_Fe3 - 2.0 * xi),
        n_H2=c.n_H2,
        n_H2O=c.n_H2O,
        n_C_graphite=c.n_C_graphite,
        n_CO=c.n_CO,
        n_CO2=c.n_CO2,
        n_CH4=c.n_CH4,
        n_Fe3C=c.n_Fe3C,
        n_S_sulfide=c.n_S_sulfide,
        n_S2=c.n_S2,
        n_SO2=c.n_SO2,
        n_SO4=c.n_SO4,
        n_P_phosphide=c.n_P_phosphide,
        n_P_phosphate=c.n_P_phosphate,
    )
end

"""
Equilibrate marker iron redox species in place for a partially molten silicate marker.

$(SIGNATURES)

# Arguments
- `redox_props`: NamedTuple or `RedoxGroup` holding marker redox arrays
- `m`: Marker index
- `T_K`: Marker temperature [K]
- `P_Pa`: Marker pressure [Pa]
- `F_melt`: Silicate melt fraction in [0, 1]

# Keyword Arguments
- `delta_IW`: Optional target ΔIW offset (default: `nothing`)
- `initial_x_ferric`: Reference ferric iron molar fraction at ΔIW = 0 (default: 0.05)

# Returns
- `Float64`: Change in metallic iron moles `dn_Fe0` [mol/kg]
"""
function equilibrate_melt_redox_fe!(
    redox_props,
    m::Integer,
    T_K::Real,
    P_Pa::Real,
    F_melt::Real;
    delta_IW::Union{Nothing,Real}=nothing,
    initial_x_ferric::Real=0.05,
)::Float64
    nFe0_m = hasproperty(redox_props, :nFe0_m) ? redox_props.nFe0_m : nothing
    nFe2_m = hasproperty(redox_props, :nFe2_m) ? redox_props.nFe2_m : nothing
    nFe3_m = hasproperty(redox_props, :nFe3_m) ? redox_props.nFe3_m : nothing
    (nFe0_m === nothing || nFe2_m === nothing || nFe3_m === nothing) && return 0.0

    n_fe0_old = nFe0_m[m]
    c_in = marker_redox_components(n_fe0_old, nFe2_m[m], nFe3_m[m])
    c_out = equilibrate_melt_redox_fe(
        c_in, T_K, P_Pa, F_melt; delta_IW=delta_IW, initial_x_ferric=initial_x_ferric
    )
    nFe0_m[m] = c_out.n_Fe0
    nFe2_m[m] = c_out.n_Fe2
    nFe3_m[m] = c_out.n_Fe3
    return c_out.n_Fe0 - n_fe0_old
end

function _validate_buffer_oxygen_reactants(
    nFe2_m,
    nFe3_m,
    marker_indices::AbstractVector{<:Integer},
    weights::AbstractVector{<:Real},
    sum_w::Float64,
    dn_O_total::Float64,
    dO_val::Float64,
    marker_masses::Union{Nothing,AbstractVector{<:Real}},
)
    for (k, m) in enumerate(marker_indices)
        w_norm = Float64(weights[k]) / sum_w
        m_mass = if marker_masses !== nothing
            m_val = Float64(marker_masses[k])
            if !isfinite(m_val) || m_val <= 0.0
                throw(DomainError(m_val, "Marker mass must be positive and finite"))
            end
            m_val
        else
            1.0
        end
        dn_O_spec = (dn_O_total * w_norm) / m_mass
        if dn_O_spec > 0.0 && nFe3_m[m] < 2.0 * dn_O_spec - 1e-14
            throw(
                DomainError(
                    dO_val,
                    "Insufficient Fe3O4 in marker $m ($(nFe3_m[m])) to supply oxygen demand $(2.0 * dn_O_spec)",
                ),
            )
        elseif dn_O_spec < 0.0 && nFe2_m[m] < 2.0 * abs(dn_O_spec) - 1e-14
            throw(
                DomainError(
                    dO_val,
                    "Insufficient FeO in marker $m ($(nFe2_m[m])) to absorb oxygen $(2.0 * abs(dn_O_spec))",
                ),
            )
        end
    end
    return nothing
end

"""
    apply_buffer_oxygen!(
        redox_props,
        marker_indices::AbstractVector{<:Integer},
        weights::AbstractVector{<:Real},
        dO::Real;
        marker_masses::Union{Nothing,AbstractVector{<:Real}}=nothing,
    )

Transfer oxygen mass `dO` [kg] between solid redox buffer reservoirs (FeO and Fe3O4)
across specified markers in proportion to `weights`.
Follows the stoichiometry: `3 FeO + 1/2 O2 <=> Fe3O4`.
Moving `dO > 0` out of markers reduces Fe3O4 to FeO (`n_Fe3 -= 2 dn_O, n_Fe2 += 2 dn_O`).
Throws `DomainError` if Fe3O4 or FeO would become negative.
"""
function apply_buffer_oxygen!(
    redox_props,
    marker_indices::AbstractVector{<:Integer},
    weights::AbstractVector{<:Real},
    dO::Real;
    marker_masses::Union{Nothing,AbstractVector{<:Real}}=nothing,
)
    dO_val = Float64(dO)
    if !isfinite(dO_val)
        throw(DomainError(dO_val, "dO must be finite"))
    end
    if isempty(marker_indices) || dO_val == 0.0
        return nothing
    end
    if length(marker_indices) != length(weights)
        throw(ArgumentError("marker_indices and weights must have the same length"))
    end
    if !allunique(marker_indices)
        throw(ArgumentError("marker_indices must contain unique marker indices"))
    end
    if marker_masses !== nothing && length(marker_masses) != length(marker_indices)
        throw(ArgumentError("marker_indices and marker_masses must have the same length"))
    end

    sum_w = sum(weights)
    if sum_w <= 0.0 || !isfinite(sum_w)
        throw(DomainError(sum_w, "Sum of weights must be strictly positive and finite"))
    end

    nFe2_m = hasproperty(redox_props, :nFe2_m) ? redox_props.nFe2_m : nothing
    nFe3_m = hasproperty(redox_props, :nFe3_m) ? redox_props.nFe3_m : nothing
    if nFe2_m === nothing || nFe3_m === nothing
        return nothing
    end

    dn_O_total = dO_val / M_O

    # Validation pass: verify all markers have sufficient reactant
    _validate_buffer_oxygen_reactants(
        nFe2_m, nFe3_m, marker_indices, weights, sum_w, dn_O_total, dO_val, marker_masses
    )

    # Application pass
    for (k, m) in enumerate(marker_indices)
        w_norm = Float64(weights[k]) / sum_w
        m_mass = marker_masses !== nothing ? Float64(marker_masses[k]) : 1.0
        dn_O_spec = (dn_O_total * w_norm) / m_mass
        nFe3_m[m] = max(0.0, nFe3_m[m] - 2.0 * dn_O_spec)
        nFe2_m[m] = max(0.0, nFe2_m[m] + 2.0 * dn_O_spec)
    end

    return nothing
end
