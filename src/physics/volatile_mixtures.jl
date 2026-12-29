"""
Compute the equilibrium pore fluid mixture freezing point under ammonia and solute depression.

Follows Croft et al. (1988) and Hogenboom et al. (1997) for continuous liquidus depression
from pure water freezing to the ammonia-water eutectic point at 176.0 K.

$(SIGNATURES)

# Parameters
- `X_nh3`: Ammonia mass or mole fraction in pore fluid [0, 1].
- `X_solute`: Dissolved salts or secondary solutes fraction [0, 1] (default: 0.0).

# Keywords
- `cfg`: Optional VolatileMixtureConfig struct supplying default eutectic and depression parameters.
- `T_freeze_pure`: Freezing temperature of pure water [K] (default: 273.15).
- `T_eutectic`: Eutectic temperature of ammonia-water system [K] (default: 176.0).
- `T_freeze_floor`: Absolute floor for liquid stability [K] (default: 176.0).
- `X_eutectic`: Eutectic ammonia composition fraction (default: 0.33).
- `lambda_nh3`: Liquidus depression slope for ammonia [K] (default: derived from eutectic depression (T_freeze_pure - T_eutectic) / X_eutectic ≈ 294.39 K).
- `lambda_solute`: Solute depression slope [K] (default: 50.0).
- `T_eutectic_solute`: Optional salt-eutectic temperature floor [K] capping the solute depression term `lambda_solute * X_solute` at `T_freeze_pure - T_eutectic_solute` before applying ammonia depression (default: `nothing`).

# Returns
- `Float64`: Equilibrium freezing point temperature [K].

# Raises
- `DomainError`: If volatile fractions or salt-eutectic floor violate physical bounds or are NaN.
"""
function compute_mixture_freezing_point(
    X_nh3::Real,
    X_solute::Real=0.0;
    cfg::Union{Nothing,VolatileMixtureConfig}=nothing,
    T_freeze_pure::Real=273.15,
    T_eutectic::Real=isnothing(cfg) ? 176.0 : cfg.T_eutectic_ammonia,
    T_freeze_floor::Real=isnothing(cfg) ? 176.0 : cfg.T_freeze_floor,
    X_eutectic::Real=0.33,
    lambda_nh3::Real=if isnothing(cfg)
        ((Float64(T_freeze_pure) - Float64(T_eutectic)) / Float64(X_eutectic))
    else
        cfg.lambda_nh3_depression
    end,
    lambda_solute::Real=isnothing(cfg) ? 50.0 : cfg.lambda_solute_depression,
    T_eutectic_solute::Union{Nothing,Real}=nothing,
)::Float64
    (isnan(X_nh3) || !(0.0 <= X_nh3 <= 1.0)) &&
        throw(DomainError(X_nh3, "X_nh3 must be in [0, 1]"))
    (isnan(X_solute) || !(0.0 <= X_solute <= 1.0)) &&
        throw(DomainError(X_solute, "X_solute must be in [0, 1]"))

    T_pure = Float64(T_freeze_pure)
    dT_solute = Float64(lambda_solute) * Float64(X_solute)
    if T_eutectic_solute !== nothing
        T_eut_s = Float64(T_eutectic_solute)
        (isfinite(T_eut_s) && 0.0 < T_eut_s <= T_pure) || throw(
            DomainError(
                T_eut_s, "T_eutectic_solute must be finite and in (0, T_freeze_pure]"
            ),
        )
        dT_solute = min(dT_solute, T_pure - T_eut_s)
    end

    floor_limit = max(Float64(T_eutectic), Float64(T_freeze_floor))
    T_depressed = T_pure - Float64(lambda_nh3) * Float64(X_nh3) - dT_solute
    return max(T_depressed, floor_limit)
end

"""
Compute the saline-brine liquidus temperature [K] from dissolved salt mass fraction.

Calibrated to the nahcolite-hydrohalite-ice (`NaHCO3-NaCl-H2O`) eutectic at `251.55 K`
(`-21.6 C`) and total dissolved salt mass fraction `w_eutectic_brine = 0.2369`
(`0.127 mol/kg NaHCO3 + 5.13 mol/kg NaCl`; Marion, 2001, Table 7; Matsumoto et al., 2024).
Below `w_eutectic_brine`, freezing-point depression follows a concave curve
`T_pure - (T_pure - T_eutectic_brine) * (0.78 * u + 0.22 * u^2)` in the normalized
salt-to-water mass ratio `u = [w / (1 - w)] / [w_eut / (1 - w_eut)]` (matching measured
binary `NaCl-H2O` freezing points of Hall, Sterner, and Bodnar, 1988 within `0.2 K` for
`w <= 0.20`). At and above `w_eutectic_brine`, salt saturation buffers the liquidus at
`T_eutectic_brine`.

$(SIGNATURES)

# Parameters
- `w_salt`: Dissolved salt mass fraction in the aqueous `H2O + salt` pore fluid `[0, 1]`.

# Keywords
- `T_pure`: Pure-water ice melting temperature [K] (default: `273.15`).
- `T_eutectic_brine`: Salt-brine eutectic temperature [K] (default: `251.55`).
- `w_eutectic_brine`: Eutectic dissolved salt mass fraction `(0, 1)` (default: `0.2369`).

# Returns
- `Float64`: Brine liquidus temperature [K].

# Raises
- `DomainError`: If `w_salt` is outside `[0, 1]`, `w_eutectic_brine` is outside `(0, 1)`,
  `T_pure <= 0`, `T_eutectic_brine` is outside `(0, T_pure]`, or any input is non-finite.
"""
function compute_brine_liquidus_temperature(
    w_salt::Real;
    T_pure::Real=273.15,
    T_eutectic_brine::Real=251.55,
    w_eutectic_brine::Real=0.2369,
)::Float64
    w = Float64(w_salt)
    (isfinite(w) && 0.0 <= w <= 1.0) ||
        throw(DomainError(w, "w_salt must be finite and in [0, 1]"))
    Tp = Float64(T_pure)
    (isfinite(Tp) && Tp > 0.0) ||
        throw(DomainError(Tp, "T_pure must be positive and finite"))
    Te = Float64(T_eutectic_brine)
    (isfinite(Te) && 0.0 < Te <= Tp) ||
        throw(DomainError(Te, "T_eutectic_brine must be finite and in (0, T_pure]"))
    we = Float64(w_eutectic_brine)
    (isfinite(we) && 0.0 < we < 1.0) ||
        throw(DomainError(we, "w_eutectic_brine must be finite and in (0, 1)"))

    w == 0.0 && return Tp
    w >= we && return Te
    u = (w / (1.0 - w)) / (we / (1.0 - we))
    dep_frac = 0.78 * u + 0.22 * u * u
    return Tp - dep_frac * (Tp - Te)
end

"""
Evaluate closed-system CI chondrite pore-fluid pH as a function of temperature at the `W/R = 1` buffer reference.

Standalone geochemical helper implementing the phyllosilicate-buffered alkaline
`Na-Cl-HCO3-CO3-OH` fluid trajectory of Zolotov (2012, Figs. 3-4) equilibrated with
CI-type serpentine-saponite-magnetite assemblages (`pH = 10.5` at `298.15 K` declining
linearly to `8.7` at `423.15 K` at `W/R = 1.0`; insensitive to `W/R` while excess liquid
persists). The `WR` keyword acts strictly as a hydration dry-out check: when
`WR <= WR_min` (`0.13` by mass, where free pore liquid is exhausted by complete silicate
hydration), the function returns `NaN`.

$(SIGNATURES)

# Parameters
- `T`: Temperature [K].

# Keywords
- `WR`: Water-to-rock mass ratio used for the hydration dry-out check (default: `1.0`).
- `WR_min`: Hydration dry-out threshold at or below which free pore liquid vanishes (default: `0.13`).
- `allow_extrapolation`: Allow linear continuation outside `[298.15, 423.15] K` over `[240.0, 523.15] K` (default: `false`).

# Returns
- `Float64`: Equilibrium pore-fluid pH along the `W/R = 1` mineral-buffered trajectory, or `NaN` when `WR <= WR_min`.

# Raises
- `DomainError`: If `T` violates temperature bounds, `WR < 0`, `WR_min < 0`, or any input is non-finite.
"""
function evaluate_ci_fluid_ph(
    T::Real; WR::Real=1.0, WR_min::Real=0.13, allow_extrapolation::Bool=false
)::Float64
    Tk = Float64(T)
    wr = Float64(WR)
    wr_floor = Float64(WR_min)
    isfinite(Tk) || throw(DomainError(Tk, "Temperature T must be finite"))
    (isfinite(wr) && wr >= 0.0) ||
        throw(DomainError(wr, "Water-rock mass ratio WR must be finite and >= 0"))
    (isfinite(wr_floor) && wr_floor >= 0.0) ||
        throw(DomainError(wr_floor, "WR_min must be finite and >= 0"))

    T_lo = allow_extrapolation ? 240.0 : 298.15
    T_hi = allow_extrapolation ? 523.15 : 423.15
    (T_lo <= Tk <= T_hi) || throw(
        DomainError(
            Tk,
            "Temperature T=$Tk K outside CI pH range [$T_lo, $T_hi] K (allow_extrapolation=$allow_extrapolation)",
        ),
    )

    wr <= wr_floor && return NaN
    slope = (8.70 - 10.50) / (423.15 - 298.15)
    return 10.50 + slope * (Tk - 298.15)
end

"""
Compute the fluid mixture density as a function of temperature, pressure, and ammonia content.

$(SIGNATURES)

# Parameters
- `T`: Temperature [K].
- `P`: Pore fluid pressure [Pa].
- `X_nh3`: Ammonia fraction in fluid [0, 1].

# Keywords
- `rho_pure_ref`: Reference density of pure water [kg/m^3] (default: 1000.0).
- `T_ref`: Reference temperature [K] (default: 293.15).
- `P_ref`: Reference pressure [Pa] (default: 1.0e5).
- `alpha_th`: Volumetric thermal expansion coefficient [1/K] (default: 2.0e-4).
- `beta_comp`: Isothermal compressibility [1/Pa] (default: 4.0e-10).
- `coeff_nh3`: Density reduction coefficient for dissolved ammonia (default: 0.25).

# Returns
- `Float64`: Fluid mixture density [kg/m^3].

# Raises
- `DomainError`: If temperature or pressure is negative or NaN, or if X_nh3 is outside [0, 1].
"""
function compute_mixture_fluid_density(
    T::Real,
    P::Real,
    X_nh3::Real;
    rho_pure_ref::Real=1000.0,
    T_ref::Real=293.15,
    P_ref::Real=1.0e5,
    alpha_th::Real=2.0e-4,
    beta_comp::Real=4.0e-10,
    coeff_nh3::Real=0.25,
)::Float64
    (isnan(T) || T < 0.0) && throw(DomainError(T, "Temperature must be non-negative"))
    (isnan(P) || P < 0.0) && throw(DomainError(P, "Pressure must be non-negative"))
    (isnan(X_nh3) || !(0.0 <= X_nh3 <= 1.0)) &&
        throw(DomainError(X_nh3, "X_nh3 must be in [0, 1]"))

    rho_pure =
        Float64(rho_pure_ref) * (
            1.0 - Float64(alpha_th) * (Float64(T) - Float64(T_ref)) +
            Float64(beta_comp) * (Float64(P) - Float64(P_ref))
        )
    return rho_pure * (1.0 - Float64(coeff_nh3) * Float64(X_nh3))
end

"""
Compute pore fluid or ice viscosity across subfreezing and hydrothermal temperature regimes.

$(SIGNATURES)

# Parameters
- `T`: Temperature [K].
- `X_nh3`: Ammonia fraction in fluid [0, 1] (default: 0.0).

# Keywords
- `T_melt`: Optional melting point [K]. Computed via mixture depression if omitted.
- `eta_liquid_ref`: Reference liquid viscosity at reference temperature [Pa s] (default: 1.0e-3).
- `eta_ice`: Solid ice effective viscosity [Pa s] (default: 1.0e12).
- `E_act`: Activation energy for liquid viscous flow [J/mol] (default: 1.5e4).
- `R_gas`: Universal gas constant [J/mol/K] (default: R_GAS).
- `T_ref`: Reference temperature [K] (default: 293.15).

# Returns
- `Float64`: Dynamic viscosity of fluid or solid ice phase [Pa s].

# Raises
- `DomainError`: If temperature is negative or NaN, or if X_nh3 is outside [0, 1].
"""
function compute_mixture_fluid_viscosity(
    T::Real,
    X_nh3::Real=0.0;
    T_melt::Union{Nothing,Real}=nothing,
    eta_liquid_ref::Real=1.0e-3,
    eta_ice::Real=1.0e12,
    E_act::Real=1.5e4,
    R_gas::Real=R_GAS,
    T_ref::Real=293.15,
)::Float64
    (isnan(T) || T < 0.0) && throw(DomainError(T, "Temperature must be non-negative"))
    (isnan(X_nh3) || !(0.0 <= X_nh3 <= 1.0)) &&
        throw(DomainError(X_nh3, "X_nh3 must be in [0, 1]"))

    Tm = T_melt !== nothing ? Float64(T_melt) : compute_mixture_freezing_point(X_nh3)
    if Float64(T) < Tm
        return Float64(eta_ice)
    end
    # Arrhenius temperature dependence for liquid mobile phase
    return Float64(eta_liquid_ref) *
           exp((Float64(E_act) / Float64(R_gas)) * (inv(Float64(T)) - inv(Float64(T_ref))))
end

"""
Evaluate thermal pyrolysis and devolatilization of refractory organic matter and structural hydrogen.

Simulates thermal breakdown of insoluble organic matter (IOM) and structural OH in
phyllosilicates / nominally anhydrous minerals across planetesimal thermal evolution.

$(SIGNATURES)

# Parameters
- `T`: Temperature [K].
- `C_refr`: Initial refractory carbon concentration [ppmw or mass fraction].
- `N_refr`: Initial refractory nitrogen concentration [ppmw or mass fraction].
- `H_refr`: Optional initial refractory/structural hydrogen concentration (default: 0.0).
- `cfg`: Refractory configuration struct.

# Keywords
- `f_graphite`: Fraction of pyrolyzed carbon retained as solid graphite residue (default: 0.60).
- `DeltaT_pyro`: Temperature interval for pyrolysis progression [K] (default: 250.0).
- `DeltaT_dehydrate`: Temperature interval for structural dehydration [K] (default: 100.0).

# Returns
- Named tuple with fields:
  - `C_refr_remaining`: Remaining unreacted refractory carbon.
  - `C_graphite_residue`: Solid graphite residue formed by pyrolysis.
  - `C_devolatilized_gas`: Carbon converted to volatile gas phase.
  - `N_refr_remaining`: Remaining refractory nitrogen.
  - `N_devolatilized_gas`: Nitrogen devolatilized to volatile gas phase.
  - `H_refr_remaining`: Remaining structural refractory hydrogen.
  - `H_dehydrated_gas`: Structural hydrogen released as volatile water/gas.

# Raises
- `DomainError`: If temperature, initial concentrations, or parameters are negative, NaN, or out of bounds.
"""
function evaluate_refractory_pyrolysis(
    T::Real,
    C_refr::Real,
    N_refr::Real,
    H_refr::Real=0.0,
    cfg::RefractoryConfig=RefractoryConfig();
    f_graphite::Real=0.60,
    DeltaT_pyro::Real=250.0,
    DeltaT_dehydrate::Real=100.0,
)
    (isnan(T) || T < 0.0) && throw(DomainError(T, "Temperature must be non-negative"))
    (isnan(C_refr) || C_refr < 0.0) &&
        throw(DomainError(C_refr, "C_refr must be non-negative"))
    (isnan(N_refr) || N_refr < 0.0) &&
        throw(DomainError(N_refr, "N_refr must be non-negative"))
    (isnan(H_refr) || H_refr < 0.0) &&
        throw(DomainError(H_refr, "H_refr must be non-negative"))
    (isnan(f_graphite) || !(0.0 <= f_graphite <= 1.0)) &&
        throw(DomainError(f_graphite, "f_graphite must be in [0, 1]"))
    (isnan(DeltaT_pyro) || DeltaT_pyro <= 0.0) &&
        throw(DomainError(DeltaT_pyro, "DeltaT_pyro must be positive"))
    (isnan(DeltaT_dehydrate) || DeltaT_dehydrate <= 0.0) &&
        throw(DomainError(DeltaT_dehydrate, "DeltaT_dehydrate must be positive"))

    if Float64(T) <= cfg.T_pyrolysis_C
        C_refr_remaining = Float64(C_refr)
        C_graphite_residue = 0.0
        C_devolatilized_gas = 0.0
        N_refr_remaining = Float64(N_refr)
        N_devolatilized_gas = 0.0
    else
        xi_pyro = min(0.80, (Float64(T) - cfg.T_pyrolysis_C) / Float64(DeltaT_pyro))
        Delta_C = xi_pyro * Float64(C_refr)
        C_graphite_residue = Float64(f_graphite) * Delta_C
        C_devolatilized_gas = (1.0 - Float64(f_graphite)) * Delta_C
        C_refr_remaining = Float64(C_refr) - Delta_C

        Delta_N = xi_pyro * Float64(N_refr)
        N_devolatilized_gas = Delta_N
        N_refr_remaining = Float64(N_refr) - Delta_N
    end

    if Float64(T) <= cfg.T_dehydrate_H || Float64(H_refr) == 0.0
        H_refr_remaining = Float64(H_refr)
        H_dehydrated_gas = 0.0
    else
        xi_deh = min(1.0, (Float64(T) - cfg.T_dehydrate_H) / Float64(DeltaT_dehydrate))
        H_dehydrated_gas = xi_deh * Float64(H_refr)
        H_refr_remaining = Float64(H_refr) - H_dehydrated_gas
    end

    return (;
        C_refr_remaining,
        C_graphite_residue,
        C_devolatilized_gas,
        N_refr_remaining,
        N_devolatilized_gas,
        H_refr_remaining,
        H_dehydrated_gas,
    )
end

function evaluate_refractory_pyrolysis(
    T::Real,
    C_refr::Real,
    N_refr::Real,
    cfg::RefractoryConfig;
    f_graphite::Real=0.60,
    DeltaT_pyro::Real=250.0,
    DeltaT_dehydrate::Real=100.0,
)
    return evaluate_refractory_pyrolysis(
        T,
        C_refr,
        N_refr,
        0.0,
        cfg;
        f_graphite=f_graphite,
        DeltaT_pyro=DeltaT_pyro,
        DeltaT_dehydrate=DeltaT_dehydrate,
    )
end

"""
Evaluate kinetic Arrhenius thermal pyrolysis and devolatilization of refractory C, N, and H.

Integrates first-order Arrhenius decomposition kinetics:
`dX_k/dt = -A_k * exp(-E_{a,k} / (R * T)) * X_k`
over timestep `dt` [s] at temperature `T` [K].

$(SIGNATURES)

# Arguments
- `T`: Temperature [K].
- `dt`: Timestep duration [s].
- `C_refr`: Current refractory carbon concentration [ppmw or mass fraction].
- `N_refr`: Current refractory nitrogen concentration [ppmw or mass fraction].
- `H_refr`: Current refractory/structural hydrogen concentration [ppmw or mass fraction].
- `cfg`: Refractory configuration struct containing Arrhenius rate parameters.

# Keyword Arguments
- `f_graphite`: Fraction of pyrolyzed carbon retained as solid graphite residue (default: `cfg.f_refr_C`).
- `R_gas`: Universal gas constant [J/(mol K)] (default: R_GAS).

# Returns
- Named tuple with fields:
  - `C_refr_remaining`: Remaining unreacted refractory carbon.
  - `C_graphite_residue`: Solid graphite residue formed by pyrolysis.
  - `C_devolatilized_gas`: Carbon converted to volatile gas phase.
  - `N_refr_remaining`: Remaining refractory nitrogen.
  - `N_devolatilized_gas`: Nitrogen devolatilized to volatile gas phase.
  - `H_refr_remaining`: Remaining structural refractory hydrogen.
  - `H_dehydrated_gas`: Structural hydrogen released as volatile gas.
  - `dH_pyro_J_per_kg`: Specific enthalpy sink from endothermic pyrolysis [J/kg] (<= 0).

# Raises
- `DomainError`: If temperature, timestep, initial concentrations, or parameters are negative, NaN, or non-finite.
"""
function step_refractory_pyrolysis_kinetic(
    T::Real,
    dt::Real,
    C_refr::Real,
    N_refr::Real,
    H_refr::Real,
    cfg::RefractoryConfig=RefractoryConfig();
    f_graphite::Real=cfg.f_refr_C,
    R_gas::Real=R_GAS,
)
    (isnan(T) || T <= 0.0) &&
        throw(DomainError(T, "Temperature must be positive and finite"))
    (isnan(dt) || dt < 0.0) && throw(DomainError(dt, "dt must be non-negative and finite"))
    (isnan(C_refr) || C_refr < 0.0) &&
        throw(DomainError(C_refr, "C_refr must be non-negative"))
    (isnan(N_refr) || N_refr < 0.0) &&
        throw(DomainError(N_refr, "N_refr must be non-negative"))
    (isnan(H_refr) || H_refr < 0.0) &&
        throw(DomainError(H_refr, "H_refr must be non-negative"))
    (isnan(f_graphite) || !(0.0 <= f_graphite <= 1.0)) &&
        throw(DomainError(f_graphite, "f_graphite must be in [0, 1]"))

    T_val = Float64(T)
    dt_val = Float64(dt)
    fg = Float64(f_graphite)
    Rg = Float64(R_gas)

    # Carbon decomposition
    arg_C = cfg.Ea_C / (Rg * T_val)
    k_C = arg_C > 700.0 ? 0.0 : cfg.A_C * exp(-arg_C)
    factor_C = exp(-k_C * dt_val)
    C_refr_remaining = Float64(C_refr) * factor_C
    Delta_C = Float64(C_refr) - C_refr_remaining
    C_graphite_residue = fg * Delta_C
    C_devolatilized_gas = (1.0 - fg) * Delta_C

    # Nitrogen decomposition
    arg_N = cfg.Ea_N / (Rg * T_val)
    k_N = arg_N > 700.0 ? 0.0 : cfg.A_N * exp(-arg_N)
    factor_N = exp(-k_N * dt_val)
    N_refr_remaining = Float64(N_refr) * factor_N
    Delta_N = Float64(N_refr) - N_refr_remaining
    N_devolatilized_gas = Delta_N

    # Hydrogen decomposition
    arg_H = cfg.Ea_H / (Rg * T_val)
    k_H = arg_H > 700.0 ? 0.0 : cfg.A_H * exp(-arg_H)
    factor_H = exp(-k_H * dt_val)
    H_refr_remaining = Float64(H_refr) * factor_H
    Delta_H = Float64(H_refr) - H_refr_remaining
    H_dehydrated_gas = Delta_H

    # Endothermic latent heat sink (dH <= 0)
    dH_pyro_J_per_kg = -(
        Delta_C * cfg.dh_pyro_C + Delta_N * cfg.dh_pyro_N + Delta_H * cfg.dh_pyro_H
    )

    return (;
        C_refr_remaining,
        C_graphite_residue,
        C_devolatilized_gas,
        N_refr_remaining,
        N_devolatilized_gas,
        H_refr_remaining,
        H_dehydrated_gas,
        dH_pyro_J_per_kg,
    )
end

"""
    speciate_pyrolysis_carbon_redox!(
        redox_props, redox_cfg, m::Int, T::Float64, scale::Float64,
        d_c_gas::Float64, d_c_gr::Float64, d_h_gas::Float64, d_n_gas::Float64, Xfem; al26_ratio_m, kwargs...
    )

Speciate devolatilized carbon into CO, CO2, and CH4 based on local redox conditions and rock buffer capacity.

# Throws
- `ArgumentError` or `DimensionMismatch` for missing or inconsistent metal and 26Al arrays.
- `DomainError` for invalid abundances or dry volumes during exchange.
"""
function speciate_pyrolysis_carbon_redox!(
    redox_props,
    redox_cfg,
    m::Int,
    T::Float64,
    scale::Float64,
    d_c_gas::Float64,
    d_c_gr::Float64,
    d_h_gas::Float64,
    d_n_gas::Float64,
    Xfem;
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    al26_ratio_m::Union{Nothing,AbstractVector{Float64}},
    rho_s::Real=3000.0,
    rho_metal_val::Real=7000.0,
    phi_pack::Real=0.65,
    metal_melt::NamedTuple=(;),
)
    nFe0_m = hasproperty(redox_props, :nFe0_m) ? redox_props.nFe0_m : nothing
    _check_al26_arrays(Xfe_bulk, al26_ratio_m, nFe0_m === nothing ? Xfe_bulk : nFe0_m)
    nC_gr_m = hasproperty(redox_props, :nC_graphite_m) ? redox_props.nC_graphite_m : nothing
    nCO_m = hasproperty(redox_props, :nCO_m) ? redox_props.nCO_m : nothing
    nCO2_m = hasproperty(redox_props, :nCO2_m) ? redox_props.nCO2_m : nothing
    nCH4_m = hasproperty(redox_props, :nCH4_m) ? redox_props.nCH4_m : nothing

    dn_c_gr = (d_c_gr * scale) / M_C
    dn_c_gas = (d_c_gas * scale) / M_C
    dn_c_iom = dn_c_gr + dn_c_gas

    def_co2 = d_c_gas * (M_CO2 / M_C)
    def_h2 = d_h_gas
    if nC_gr_m === nothing || dn_c_iom <= 0.0
        return (
            d_c_gas=d_c_gas,
            d_c_gr=d_c_gr,
            m_co=0.0,
            m_co2=def_co2,
            m_ch4=0.0,
            m_h2=def_h2,
            m_h2o=0.0,
            m_n2=d_n_gas,
        )
    end

    nFe2_m = hasproperty(redox_props, :nFe2_m) ? redox_props.nFe2_m : nothing
    nFe3_m = hasproperty(redox_props, :nFe3_m) ? redox_props.nFe3_m : nothing

    if nFe0_m === nothing || nFe2_m === nothing || nFe3_m === nothing
        nC_gr_m[m] += dn_c_gr
        if nCO2_m !== nothing
            nCO2_m[m] += dn_c_gas
        end
        return (
            d_c_gas=d_c_gas,
            d_c_gr=d_c_gr,
            m_co=0.0,
            m_co2=def_co2,
            m_ch4=0.0,
            m_h2=def_h2,
            m_h2o=0.0,
            m_n2=d_n_gas,
        )
    end

    c_cur = marker_redox_components(
        nFe0_m[m],
        nFe2_m[m],
        nFe3_m[m];
        n_C_graphite=nC_gr_m[m],
        n_CO=nCO_m !== nothing ? nCO_m[m] : 0.0,
        n_CO2=nCO2_m !== nothing ? nCO2_m[m] : 0.0,
        n_CH4=nCH4_m !== nothing ? nCH4_m[m] : 0.0,
    )

    d_IW = if (hasproperty(redox_props, :deltaIW_m) && redox_props.deltaIW_m !== nothing)
        redox_props.deltaIW_m[m]
    else
        0.0
    end
    T_safe = max(100.0, T)
    log10_fo2 = compute_iron_wustite_fO2(T_safe; delta_IW=d_IW)

    logK_CO2 = 14800.0 / T_safe - 4.58
    r_CO2 = 10.0^clamp(logK_CO2 + 0.5 * log10_fo2, -50.0, 50.0)
    r_CH4 = if (T_safe < 900.0 && d_IW < 0.0)
        10.0^clamp((900.0 - T_safe) / 200.0 - 0.5 * (d_IW + 1.0), -50.0, 50.0)
    else
        0.0
    end

    denom = 1.0 + r_CO2 + r_CH4
    f_CO = 1.0 / denom
    f_CO2 = r_CO2 / denom
    f_CH4 = r_CH4 / denom

    dn_co = dn_c_gas * f_CO
    dn_co2 = dn_c_gas * f_CO2
    dn_ch4 = dn_c_gas * f_CH4

    dn_h_avail = (d_h_gas * scale) / M_H + 2.0 * c_cur.n_H2
    max_ch4_from_h = dn_h_avail / 4.0
    if dn_ch4 > max_ch4_from_h
        dn_ch4 = max(0.0, max_ch4_from_h)
        dn_rem = dn_c_gas - dn_ch4
        denom_co = 1.0 + r_CO2
        dn_co = dn_rem / denom_co
        dn_co2 = dn_rem * r_CO2 / denom_co
    end

    delta_rb_req = 2.0 * dn_co + 4.0 * dn_co2 - 4.0 * dn_ch4
    if delta_rb_req > 0.0
        avail_ox = 3.0 * c_cur.n_Fe3 + 2.0 * c_cur.n_Fe2 + 2.0 * c_cur.n_H2O
        if delta_rb_req > avail_ox
            scale_ox = max(0.0, avail_ox / delta_rb_req)
            unoxidized_gas = dn_c_gas * (1.0 - scale_ox)
            dn_c_gr += unoxidized_gas
            dn_co *= scale_ox
            dn_co2 *= scale_ox
            dn_ch4 *= scale_ox

            unox_mass = (unoxidized_gas * M_C) / scale
            d_c_gas = max(0.0, d_c_gas - unox_mass)
            d_c_gr += unox_mass
        end
    elseif delta_rb_req < 0.0
        avail_red = 3.0 * c_cur.n_Fe0 + 1.0 * c_cur.n_Fe2 + 2.0 * c_cur.n_H2
        req_red = -delta_rb_req
        if req_red > avail_red
            scale_red = max(0.0, avail_red / req_red)
            unreduced_gas = dn_c_gas * (1.0 - scale_red)
            dn_c_gr += unreduced_gas
            dn_co *= scale_red
            dn_co2 *= scale_red
            dn_ch4 *= scale_red

            unred_mass = (unreduced_gas * M_C) / scale
            d_c_gas = max(0.0, d_c_gas - unred_mass)
            d_c_gr += unred_mass
        end
    end

    m_co = (dn_co * M_CO) / scale
    m_co2 = (dn_co2 * M_CO2) / scale
    m_ch4 = (dn_ch4 * M_CH4) / scale
    h_in_ch4 = 4.0 * (dn_ch4 * M_H) / scale
    m_h2 = max(0.0, d_h_gas - h_in_ch4)
    m_h2o = 0.0
    m_n2 = d_n_gas

    ref_sym = redox_cfg !== nothing ? redox_cfg.reference : :mantle
    c_up = pyrolyze_redox_budget(
        c_cur,
        dn_c_iom,
        dn_c_gr,
        dn_co,
        dn_co2,
        dn_ch4;
        auto_balance=true,
        reference=ref_sym,
    )

    dn_fe0_smelted = max(0.0, c_up.n_Fe0 - c_cur.n_Fe0)
    if dn_fe0_smelted > 0.0
        dw_fe0 = dn_fe0_smelted * M_Fe
        phi_pack_val = Float64(phi_pack)
        if Xfe_bulk !== nothing
            w_cur = metal_volume_to_mass_fraction(Xfe_bulk[m], rho_metal_val, rho_s)
            w_new = min(1.0, w_cur + dw_fe0)
            phi_new = metal_mass_to_volume_fraction(w_new, rho_metal_val, rho_s)
            phi_target = max(Xfe_bulk[m], min(phi_pack_val, phi_new))
            dphi_fe0 = max(0.0, phi_target - Xfe_bulk[m])
            if dphi_fe0 > 0
                _rescale_al26!(al26_ratio_m, m, 1 - Xfe_bulk[m], 1 - phi_target)
            end
            Xfe_bulk[m] = phi_target
            F_fe_local = compute_metal_melt_fraction(T; metal_melt...)
            if F_fe_local > 0.0 && Xfem !== nothing
                Xfem[m] = max(Xfem[m], min(phi_pack_val, Xfem[m] + dphi_fe0 * F_fe_local))
            end
        elseif Xfem !== nothing
            w_cur = metal_volume_to_mass_fraction(Xfem[m], rho_metal_val, rho_s)
            w_new = min(1.0, w_cur + dw_fe0)
            phi_new = metal_mass_to_volume_fraction(w_new, rho_metal_val, rho_s)
            Xfem[m] = max(Xfem[m], min(phi_pack_val, phi_new))
        end
    end

    nFe0_m[m] = c_up.n_Fe0
    nFe2_m[m] = c_up.n_Fe2
    nFe3_m[m] = c_up.n_Fe3
    nC_gr_m[m] = c_up.n_C_graphite
    if nCO_m !== nothing
        nCO_m[m] = c_up.n_CO
    end
    if nCO2_m !== nothing
        nCO2_m[m] = c_up.n_CO2
    end
    if nCH4_m !== nothing
        nCH4_m[m] = c_up.n_CH4
    end

    return (
        d_c_gas=d_c_gas,
        d_c_gr=d_c_gr,
        m_co=m_co,
        m_co2=m_co2,
        m_ch4=m_ch4,
        m_h2=m_h2,
        m_h2o=m_h2o,
        m_n2=m_n2,
    )
end

"""
Deposit devolatilized pyrolysis products into marker volatile arrays and rescale for silicate mass fraction changes.

$(SIGNATURES)

# Parameters
- `m`: Marker index.
- `scale`: Unit conversion factor (`1.0e-6` for ppmw input, `1.0` for mass fraction).
- `has_redox_pyro`: Whether redox-coupled carbon speciation is active.
- `d_c_gas`: Devolatilized carbon gas increment in input units.
- `d_c_gr`: Precipitated graphite residue increment in input units.
- `d_n_gas`: Devolatilized nitrogen gas increment in input units.
- `m_h2`: Unreacted molecular hydrogen increment in input units.
- `phi_fe_old`: Marker metallic volume fraction prior to carbothermal smelting.

# Returns
- `Nothing`: Mutates marker volatile and refractory arrays in place.
"""
@inline function _deposit_pyrolysis_volatiles_on_marker!(
    m::Int,
    scale::Float64,
    has_redox_pyro::Bool,
    d_c_gas::Float64,
    d_c_gr::Float64,
    d_n_gas::Float64,
    m_h2::Float64,
    phi_fe_old::Float64;
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    X_refr_C_m::AbstractVector{Float64},
    X_refr_N_m::AbstractVector{Float64},
    X_refr_H_m::AbstractVector{Float64},
    XH2Om::Union{Nothing,AbstractVector{Float64}}=nothing,
    XCm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XNm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XSm::Union{Nothing,AbstractVector{Float64}}=nothing,
    X_graphite_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    redox_props=nothing,
)
    if !has_redox_pyro
        if XCm !== nothing && d_c_gas > 0.0
            XCm[m] += (d_c_gas * scale) * 1.0e6
        end
        if X_graphite_m !== nothing && d_c_gr > 0.0
            X_graphite_m[m] += d_c_gr * scale
        end
    end
    if XNm !== nothing && d_n_gas > 0.0
        XNm[m] += (d_n_gas * scale) * 1.0e6
    end
    if XH2Om !== nothing && m_h2 > 0.0
        XH2Om[m] += (m_h2 * scale) * (M_H2O / (2.0 * M_H)) * 100.0
    end

    has_vols =
        XH2Om !== nothing ||
        XCm !== nothing ||
        XNm !== nothing ||
        XSm !== nothing ||
        X_graphite_m !== nothing
    if has_vols && Xfe_bulk !== nothing
        phi_fe_new = clamp(Float64(Xfe_bulk[m]), 0.0, 1.0)
        if phi_fe_new > phi_fe_old && (1.0 - phi_fe_new) > 1.0e-12
            scale_sil = (1.0 - phi_fe_old) / (1.0 - phi_fe_new)
            X_refr_C_m[m] *= scale_sil
            X_refr_N_m[m] *= scale_sil
            X_refr_H_m[m] *= scale_sil
            XH2Om !== nothing && (XH2Om[m] *= scale_sil)
            XCm !== nothing && (XCm[m] *= scale_sil)
            XNm !== nothing && (XNm[m] *= scale_sil)
            XSm !== nothing && (XSm[m] *= scale_sil)
            X_graphite_m !== nothing && (X_graphite_m[m] *= scale_sil)
            if redox_props !== nothing
                hasproperty(redox_props, :nC_graphite_m) &&
                    redox_props.nC_graphite_m !== nothing &&
                    (redox_props.nC_graphite_m[m] *= scale_sil)
                hasproperty(redox_props, :nCO_m) &&
                    redox_props.nCO_m !== nothing &&
                    (redox_props.nCO_m[m] *= scale_sil)
                hasproperty(redox_props, :nCO2_m) &&
                    redox_props.nCO2_m !== nothing &&
                    (redox_props.nCO2_m[m] *= scale_sil)
                hasproperty(redox_props, :nCH4_m) &&
                    redox_props.nCH4_m !== nothing &&
                    (redox_props.nCH4_m[m] *= scale_sil)
            end
        end
    end
    return nothing
end

"""
Update refractory concentrations, porosity, and gas release from IOM pyrolysis across rock markers.

$(SIGNATURES)

# Arguments
- `tkm`: Marker temperature array [K].
- `dt`: Timestep duration [s].
- `phim`: Marker porosity array [-].
- `X_refr_C_m`: Marker refractory carbon array.
- `X_refr_N_m`: Marker refractory nitrogen array.
- `X_refr_H_m`: Marker refractory hydrogen array.
- `cfg`: RefractoryConfig.

# Keyword Arguments
- `xm`: Optional marker x-coordinates [m].
- `ym`: Optional marker y-coordinates [m].
- `coords`: Optional staggered grid coordinates.
- `DHP`: Optional P-node latent heating array [W/m^3] to apply localized endothermic heat sink.
- `rhosolid`: Solid density [kg/m^3] (default: 3000.0).
- `rhofluid`: Pore fluid density [kg/m^3] (default: 1000.0).
- `phimax`: Maximum porosity cap (default: 0.9999).
- `ppm_scale`: True if concentrations are in ppmw, false if mass fraction (default: false).
- `redox_props`: Optional NamedTuple with marker redox arrays to deposit graphite and gas products.
- `redox_cfg`: Optional RedoxConfig to govern pyrolysis redox coupling.
- `Xfem`: Optional marker molten metallic iron volume fraction array.
- `Xfe_bulk`: Optional marker bulk metallic iron volume fraction array.
- `al26_ratio_m`: Relative 26Al abundance per dry silicate volume [-], or `nothing` without `Xfe_bulk`.
- `rho_metal`: Metallic iron density [kg/m^3] (default: 7000.0).
- `phi_pack`: Maximum metal volume fraction packing limit (default: 0.65).
- `XH2Om`: Optional marker silicate water concentration array [wt%].
- `XCm`: Optional marker silicate carbon concentration array [ppmw].
- `XNm`: Optional marker silicate nitrogen concentration array [ppmw].
- `XSm`: Optional marker silicate sulfur concentration array [ppmw].
- `X_graphite_m`: Optional marker solid graphite mass fraction array.

# Returns
- Named tuple `(; total_dC_gas, total_dN_gas, total_dH_gas, total_dC_graphite, total_dH_pyro)`

# Notes
- Local heat sink `DHP` captures macromolecular organic decomposition endothermicity;
  secondary high-temperature gas-phase redox recombination enthalpies are neglected.

# Throws
- `ArgumentError` or `DimensionMismatch` for missing or inconsistent metal and 26Al arrays.
- `DomainError` for invalid abundances or dry volumes during exchange.
"""
function update_marker_pyrolysis!(
    tkm::AbstractVector{Float64},
    dt::Real,
    phim::AbstractVector{Float64},
    X_refr_C_m::AbstractVector{Float64},
    X_refr_N_m::AbstractVector{Float64},
    X_refr_H_m::AbstractVector{Float64},
    cfg::RefractoryConfig;
    tm::Union{Nothing,AbstractVector{<:Integer}}=nothing,
    rhosolidm::Union{Nothing,AbstractVector{<:Real}}=nothing,
    xm::Union{Nothing,AbstractVector{Float64}}=nothing,
    ym::Union{Nothing,AbstractVector{Float64}}=nothing,
    coords::GridCoordinates=default_grid_coordinates(),
    DHP::Union{Nothing,AbstractMatrix{Float64}}=nothing,
    rhosolid::Real=3000.0,
    rhofluid::Real=1000.0,
    phimax::Real=0.9999,
    ppm_scale::Bool=false,
    redox_props=nothing,
    redox_cfg=nothing,
    Xfem::Union{Nothing,AbstractVector{Float64}}=nothing,
    Xfe_bulk::Union{Nothing,AbstractVector{Float64}}=nothing,
    rho_metal::Real=7000.0,
    al26_ratio_m::Union{Nothing,AbstractVector{Float64}},
    phi_pack::Real=0.65,
    metal_melt::NamedTuple=(;),
    XH2Om::Union{Nothing,AbstractVector{Float64}}=nothing,
    XCm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XNm::Union{Nothing,AbstractVector{Float64}}=nothing,
    XSm::Union{Nothing,AbstractVector{Float64}}=nothing,
    X_graphite_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    gas_m::Union{Nothing,AbstractVector{Float64}}=nothing,
)
    marknum = length(tkm)
    _check_al26_arrays(Xfe_bulk, al26_ratio_m)
    Xfe_bulk !== nothing &&
        length(Xfe_bulk) < marknum &&
        throw(DimensionMismatch("length(Xfe_bulk) must be >= marknum"))
    Xfem !== nothing &&
        length(Xfem) < marknum &&
        throw(DimensionMismatch("length(Xfem) must be >= marknum"))

    rho_f = max(Float64(rhofluid), 100.0)
    phi_max_val = Float64(phimax)
    dt_val = Float64(dt)
    scale = ppm_scale ? 1.0e-6 : 1.0

    tot_dC_gas = 0.0
    tot_dN_gas = 0.0
    tot_dH_gas = 0.0
    tot_dCO_gas = 0.0
    tot_dCO2_gas = 0.0
    tot_dCH4_gas = 0.0
    tot_dH2_gas = 0.0
    tot_dH2O_gas = 0.0
    tot_dN2_gas = 0.0
    tot_dC_graphite = 0.0
    tot_dH_pyro = 0.0

    apply_dhp = DHP !== nothing && xm !== nothing && ym !== nothing && dt_val > 0.0
    if apply_dhp && size(DHP) != (coords.Ny1, coords.Nx1)
        throw(
            DimensionMismatch(
                "DHP size $(size(DHP)) must match grid dimensions ($(coords.Ny1), $(coords.Nx1))",
            ),
        )
    end
    DHP_pyro_sum = apply_dhp ? zeros(Float64, coords.Ny1, coords.Nx1) : nothing
    WT_pyro_sum = apply_dhp ? zeros(Float64, coords.Ny1, coords.Nx1) : nothing

    for m in 1:marknum
        T = tkm[m]
        T <= cfg.T_pyro_min && continue # Skip cold markers

        c_c = X_refr_C_m[m]
        c_n = X_refr_N_m[m]
        c_h = X_refr_H_m[m]
        (c_c == 0.0 && c_n == 0.0 && c_h == 0.0) && continue

        phi_fe_old = Xfe_bulk !== nothing ? clamp(Float64(Xfe_bulk[m]), 0.0, 1.0) : 0.0
        res = step_refractory_pyrolysis_kinetic(T, dt_val, c_c, c_n, c_h, cfg)

        d_c_gas = res.C_devolatilized_gas
        d_n_gas = res.N_devolatilized_gas
        d_h_gas = res.H_dehydrated_gas
        d_c_gr = res.C_graphite_residue

        rho_s = if tm !== nothing && rhosolidm !== nothing && m <= length(tm)
            m_tm = tm[m]
            if (m_tm >= 1 && m_tm <= length(rhosolidm))
                Float64(rhosolidm[m_tm])
            else
                (length(rhosolidm) >= 1 ? Float64(rhosolidm[1]) : Float64(rhosolid))
            end
        elseif rhosolidm !== nothing && length(rhosolidm) >= 1
            Float64(rhosolidm[1])
        else
            Float64(rhosolid)
        end

        has_redox_pyro =
            redox_props !== nothing &&
            (redox_cfg === nothing || (redox_cfg.active && redox_cfg.pyrolysis_redox))

        if has_redox_pyro
            spec = speciate_pyrolysis_carbon_redox!(
                redox_props,
                redox_cfg,
                m,
                T,
                scale,
                d_c_gas,
                d_c_gr,
                d_h_gas,
                d_n_gas,
                Xfem;
                Xfe_bulk=Xfe_bulk,
                al26_ratio_m=al26_ratio_m,
                rho_s=rho_s,
                rho_metal_val=rho_metal,
                phi_pack=phi_pack,
                metal_melt=metal_melt,
            )
            d_c_gas = spec.d_c_gas
            d_c_gr = spec.d_c_gr
            m_co = spec.m_co
            m_co2 = spec.m_co2
            m_ch4 = spec.m_ch4
            m_h2 = spec.m_h2
            m_h2o = spec.m_h2o
            m_n2 = spec.m_n2
        else
            m_co = 0.0
            m_co2 = d_c_gas * (M_CO2 / M_C)
            m_ch4 = 0.0
            m_h2 = d_h_gas
            m_h2o = 0.0
            m_n2 = d_n_gas
        end

        X_refr_C_m[m] = res.C_refr_remaining
        X_refr_N_m[m] = res.N_refr_remaining
        X_refr_H_m[m] = res.H_refr_remaining

        _deposit_pyrolysis_volatiles_on_marker!(
            m,
            scale,
            has_redox_pyro,
            d_c_gas,
            d_c_gr,
            d_n_gas,
            m_h2,
            phi_fe_old;
            Xfe_bulk=Xfe_bulk,
            X_refr_C_m=X_refr_C_m,
            X_refr_N_m=X_refr_N_m,
            X_refr_H_m=X_refr_H_m,
            XH2Om=XH2Om,
            XCm=XCm,
            XNm=XNm,
            XSm=XSm,
            X_graphite_m=X_graphite_m,
            redox_props=redox_props,
        )

        tot_dC_gas += d_c_gas
        tot_dN_gas += d_n_gas
        tot_dH_gas += d_h_gas
        tot_dCO_gas += m_co
        tot_dCO2_gas += m_co2
        tot_dCH4_gas += m_ch4
        tot_dH2_gas += m_h2
        tot_dH2O_gas += m_h2o
        tot_dN2_gas += m_n2
        tot_dC_graphite += d_c_gr
        tot_dH_pyro += res.dH_pyro_J_per_kg

        if XH2Om === nothing
            dw_gas = (d_c_gas + d_n_gas + d_h_gas) * scale
            if dw_gas > 0.0
                gas = min(dw_gas * (rho_s / rho_f), gas_capacity(phim[m], phi_max_val))
                # Pores above the limit take no gas and keep their water
                gas > 0.0 && (phim[m] = min(phi_max_val, porosity_with_gas(phim[m], gas)))
                gas_m === nothing || (gas_m[m] = gas)
            end
        end

        if apply_dhp && res.dH_pyro_J_per_kg < 0.0
            q_pyro = rho_s * (res.dH_pyro_J_per_kg / dt_val)
            i, j, weights = fix_weights(
                xm[m],
                ym[m],
                coords.xp,
                coords.yp,
                coords.dx,
                coords.dy,
                coords.jmin_p,
                coords.jmax_p,
                coords.imin_p,
                coords.imax_p,
            )
            interpolate_add_to_grid!(i, j, weights, q_pyro, DHP_pyro_sum)
            interpolate_add_to_grid!(i, j, weights, one(1.0), WT_pyro_sum)
        end
    end

    if apply_dhp
        for j in 1:(coords.Nx1), i in 1:(coords.Ny1)
            if WT_pyro_sum[i, j] > 0.0
                DHP[i, j] += DHP_pyro_sum[i, j] / WT_pyro_sum[i, j]
            end
        end
    end

    return (;
        total_dC_gas=tot_dC_gas,
        total_dN_gas=tot_dN_gas,
        total_dH_gas=tot_dH_gas,
        total_dCO_gas=tot_dCO_gas,
        total_dCO2_gas=tot_dCO2_gas,
        total_dCH4_gas=tot_dCH4_gas,
        total_dH2_gas=tot_dH2_gas,
        total_dH2O_gas=tot_dH2O_gas,
        total_dN2_gas=tot_dN2_gas,
        total_dC_graphite=tot_dC_graphite,
        total_dH_pyro=tot_dH_pyro,
    )
end
