"""
Planetesimal accretion engine: orbital mechanics, pebble accretion, gravitational focusing,
impact heating thermodynamics, and marker boundary expansion.
"""

using DocStringExtensions
using LinearAlgebra

# Constants K_BOLTZMANN, M_PROTON, AU_METERS, M_SUN_KG are defined in src/constants.jl.

# Dispersal weight threshold at which disk pebble flux is truncated to zero
const DISPERSAL_TERMINATION_WEIGHT_THRESHOLD = 1.0 - 1.0e-4

"""
Compute Keplerian orbital angular frequency at semi-major axis `a` around star of mass `M_star`.

$(SIGNATURES)

# Arguments
- `a_m`: Semi-major axis [m]
- `M_star_kg`: Stellar mass [kg] (default: 1 Solar mass)

# Returns
- `Omega_K`: Keplerian angular frequency [rad/s]
"""
function compute_keplerian_frequency(a_m::Real, M_star_kg::Real=M_SUN_KG)::Float64
    a_val = Float64(a_m)
    M_val = Float64(M_star_kg)
    if !isfinite(a_val) || a_val <= 0.0
        throw(DomainError(a_val, "Semi-major axis must be positive and finite"))
    end
    if !isfinite(M_val) || M_val <= 0.0
        throw(DomainError(M_val, "Stellar mass must be positive and finite"))
    end
    return sqrt(G_GRAV * M_val / (a_val^3))
end

"""
Compute Keplerian orbital velocity at semi-major axis `a` around star of mass `M_star`.

$(SIGNATURES)

# Arguments
- `a_m`: Semi-major axis [m]
- `M_star_kg`: Stellar mass [kg] (default: 1 Solar mass)

# Returns
- `v_K`: Keplerian orbital velocity [m/s]
"""
function compute_keplerian_velocity(a_m::Real, M_star_kg::Real=M_SUN_KG)::Float64
    a_val = Float64(a_m)
    M_val = Float64(M_star_kg)
    if !isfinite(a_val) || a_val <= 0.0
        throw(DomainError(a_val, "Semi-major axis must be positive and finite"))
    end
    if !isfinite(M_val) || M_val <= 0.0
        throw(DomainError(M_val, "Stellar mass must be positive and finite"))
    end
    return sqrt(G_GRAV * M_val / a_val)
end

"""
Compute sound speed of protoplanetary disk gas.

$(SIGNATURES)

# Arguments
- `T_gas`: Gas temperature [K]

# Keyword Arguments
- `gamma`: Adiabatic index (default: 1.0 for isothermal disk gas)
- `mu_gas`: Mean molecular weight in proton masses (default: 2.34 for H2/He mixture)

# Returns
- `c_s`: Gas sound speed [m/s]
"""
function compute_sound_speed(T_gas::Real; gamma::Real=1.0, mu_gas::Real=2.34)::Float64
    T_val = Float64(T_gas)
    gam_val = Float64(gamma)
    mu_val = Float64(mu_gas)
    if !isfinite(T_val) || T_val <= 0.0
        throw(DomainError(T_val, "Gas temperature must be positive and finite"))
    end
    if !isfinite(gam_val) || gam_val <= 0.0
        throw(DomainError(gam_val, "Adiabatic index must be positive and finite"))
    end
    if !isfinite(mu_val) || mu_val <= 0.0
        throw(DomainError(mu_val, "Mean molecular weight must be positive and finite"))
    end
    return sqrt(gam_val * K_BOLTZMANN * T_val / (mu_val * M_PROTON))
end

"""
Compute disk gas vertical scale height.

$(SIGNATURES)

# Arguments
- `c_s`: Gas sound speed [m/s]
- `Omega_K`: Keplerian frequency [rad/s]

# Returns
- `H_gas`: Gas scale height [m]
"""
function compute_gas_scale_height(c_s::Real, Omega_K::Real)::Float64
    cs_val = Float64(c_s)
    om_val = Float64(Omega_K)
    if !isfinite(cs_val) || cs_val <= 0.0
        throw(DomainError(cs_val, "Sound speed must be positive and finite"))
    end
    if !isfinite(om_val) || om_val <= 0.0
        throw(DomainError(om_val, "Keplerian frequency must be positive and finite"))
    end
    return cs_val / om_val
end

"""
Compute settled pebble midplane layer vertical scale height.

$(SIGNATURES)

# Arguments
- `H_gas`: Gas scale height [m]
- `St`: Aerodynamic Stokes number [-]
- `alpha_turb`: Dimensionless Shakura-Sunyaev turbulence parameter [-]

# Returns
- `H_peb`: Pebble layer scale height [m]
"""
function compute_pebble_scale_height(H_gas::Real, St::Real, alpha_turb::Real)::Float64
    H_val = Float64(H_gas)
    St_val = Float64(St)
    al_val = Float64(alpha_turb)
    if !isfinite(H_val) || H_val <= 0.0
        throw(DomainError(H_val, "Gas scale height must be positive and finite"))
    end
    if !isfinite(St_val) || St_val <= 0.0
        throw(DomainError(St_val, "Stokes number must be positive and finite"))
    end
    if !isfinite(al_val) || al_val <= 0.0
        throw(DomainError(al_val, "Turbulent alpha must be positive and finite"))
    end
    return H_val * sqrt(al_val / (al_val + St_val))
end

"""
Compute gravitational Bondi radius for gas or pebble capture.

$(SIGNATURES)

# Arguments
- `M`: Planetesimal mass [kg]
- `c_s`: Gas sound speed [m/s]

# Returns
- `R_B`: Bondi radius [m]
"""
function compute_bondi_radius(M::Real, c_s::Real)::Float64
    M_val = Float64(M)
    cs_val = Float64(c_s)
    if !isfinite(M_val) || M_val < 0.0
        throw(DomainError(M_val, "Mass must be non-negative and finite"))
    end
    if !isfinite(cs_val) || cs_val <= 0.0
        throw(DomainError(cs_val, "Sound speed must be positive and finite"))
    end
    return G_GRAV * M_val / (cs_val^2)
end

"""
Compute gravitational Hill radius of planetesimal at semi-major axis `a`.

$(SIGNATURES)

# Arguments
- `M`: Planetesimal mass [kg]
- `a`: Semi-major axis [m]
- `M_star`: Stellar mass [kg] (default: M_SUN_KG)

# Returns
- `R_H`: Hill radius [m]
"""
function compute_hill_radius(M::Real, a::Real, M_star::Real=M_SUN_KG)::Float64
    M_val = Float64(M)
    a_val = Float64(a)
    Ms_val = Float64(M_star)

    if !isfinite(M_val) || M_val < 0.0
        throw(DomainError(M_val, "Mass must be non-negative and finite"))
    end
    if !isfinite(a_val) || a_val <= 0.0
        throw(DomainError(a_val, "Semi-major axis must be positive and finite"))
    end
    if !isfinite(Ms_val) || Ms_val <= 0.0
        throw(DomainError(Ms_val, "Stellar mass must be positive and finite"))
    end
    return a_val * cbrt(M_val / (3.0 * Ms_val))
end

"""
Compute radial power-law pebble surface density across the protoplanetary disk.

$(SIGNATURES)

# Arguments
- `a_au`: Orbital semi-major axis in Astronomical Units [AU]

# Keyword Arguments
- `Sigma_peb_0`: Reference pebble surface density at 1 AU [kg/m^2] (default: 50.0)
- `p_peb`: Radial power-law index (default: 1.0)
- `w_disp`: Protoplanetary disk gas dispersal weight (default: 0.0); values in [0, 1] scale density continuously, values >= 1 clamp to zero flux

# Returns
- `Sigma_peb`: Local pebble surface density [kg/m^2]
"""
function compute_pebble_surface_density(
    a_au::Real; Sigma_peb_0::Real=50.0, p_peb::Real=1.0, w_disp::Real=0.0
)::Float64
    a_val = Float64(a_au)
    sig0_val = Float64(Sigma_peb_0)
    p_val = Float64(p_peb)
    w_val = Float64(w_disp)
    if !isfinite(a_val) || a_val <= 0.0
        throw(DomainError(a_val, "Orbital distance must be positive and finite"))
    end
    if !isfinite(sig0_val) || sig0_val < 0.0
        throw(
            DomainError(
                sig0_val, "Pebble reference density must be non-negative and finite"
            ),
        )
    end
    if !isfinite(p_val)
        throw(DomainError(p_val, "Power-law index must be finite"))
    end
    if !isfinite(w_val) || w_val < 0.0
        throw(DomainError(w_val, "Dispersal weight must be non-negative and finite"))
    end
    f_disk = w_val >= DISPERSAL_TERMINATION_WEIGHT_THRESHOLD ? 0.0 : max(0.0, 1.0 - w_val)
    return f_disk * sig0_val * (a_val^(-p_val))
end

"""
Compute sub-Keplerian gas headwind velocity in protoplanetary disk.

The radial pressure gradient of disk gas drives sub-Keplerian rotation with
fractional deviation parameter \$\\eta \\approx 1.5 (c_s / v_K)^2\$, producing a headwind
velocity \$v_{\\mathrm{hw}} = \\eta v_K = 1.5 c_s^2 / v_K\$.

$(SIGNATURES)

# Arguments
- `c_s`: Gas sound speed [m/s]
- `v_K`: Keplerian orbital velocity [m/s]

# Returns
- `v_hw`: Sub-Keplerian headwind velocity [m/s]

# Raises
- `DomainError`: If `c_s` or `v_K` is non-positive or non-finite.
"""
function compute_headwind_velocity(c_s::Real, v_K::Real)::Float64
    cs_val = Float64(c_s)
    vk_val = Float64(v_K)
    if !isfinite(cs_val) || cs_val <= 0.0
        throw(DomainError(cs_val, "Sound speed must be positive and finite"))
    end
    if !isfinite(vk_val) || vk_val <= 0.0
        throw(DomainError(vk_val, "Keplerian velocity must be positive and finite"))
    end
    eta_disk = 1.5 * (cs_val / vk_val)^2
    return eta_disk * vk_val
end

"""
Compute the onset mass for efficient pebble accretion in the settling regime.

Below this mass, gas drag deflects pebbles around the planetesimal and the
pebble accretion efficiency is near zero (Visser & Ormel 2016; Liu et al. 2019).
The criterion balances the headwind Bondi radius against the pebble drift
distance per stopping time: \$R_B = G M / v_{\\mathrm{hw}}^2 \\ge v_{\\mathrm{hw}} t_s\$, with
\$t_s = \\mathrm{St} / \\Omega_K\$, yielding:
\$\$M_{\\mathrm{onset}} = f_{\\mathrm{onset}} \\frac{v_{\\mathrm{hw}}^3 \\mathrm{St}}{G \\Omega_K}\$\$

$(SIGNATURES)

# Arguments
- `M_star`: Stellar mass [kg]
- `a`: Semi-major axis [m]
- `St`: Aerodynamic Stokes number [-]
- `c_s`: Gas sound speed [m/s]

# Keyword Arguments
- `f_onset`: Calibration prefactor against trajectory integrations (default: 1.0)

# Returns
- `M_onset`: Onset mass for settling pebble accretion [kg]

# Raises
- `DomainError`: If any input is non-positive or non-finite.
"""
function compute_pebble_onset_mass(
    M_star::Real, a::Real, St::Real, c_s::Real; f_onset::Real=1.0
)::Float64
    Ms_val = Float64(M_star)
    a_val = Float64(a)
    St_val = Float64(St)
    cs_val = Float64(c_s)
    fo_val = Float64(f_onset)

    if !isfinite(Ms_val) || Ms_val <= 0.0
        throw(DomainError(Ms_val, "Stellar mass must be positive and finite"))
    end
    if !isfinite(a_val) || a_val <= 0.0
        throw(DomainError(a_val, "Semi-major axis must be positive and finite"))
    end
    if !isfinite(St_val) || St_val < 0.0
        throw(DomainError(St_val, "Stokes number must be non-negative and finite"))
    end
    if !isfinite(cs_val) || cs_val <= 0.0
        throw(DomainError(cs_val, "Sound speed must be positive and finite"))
    end
    if !isfinite(fo_val) || fo_val <= 0.0
        throw(DomainError(fo_val, "f_onset must be positive and finite"))
    end

    Omega_K = compute_keplerian_frequency(a_val, Ms_val)
    v_K = compute_keplerian_velocity(a_val, Ms_val)
    v_hw = compute_headwind_velocity(cs_val, v_K)

    return fo_val * (v_hw^3) * St_val / (G_GRAV * Omega_K)
end

"""
Compute the pebble isolation mass where disk gas pressure bumps halt pebble drift.

When a planetary core reaches the pebble isolation mass (Lambrechts et al. 2014;
Bitsch et al. 2018), its gravitational perturbation creates an exterior pressure
maximum in the gas disk that traps inward-drifting pebbles:
\$\$M_{\\mathrm{iso}} = f_{\\mathrm{iso}} M_{\\star} \\left(\\frac{H_g}{a}\\right)^3 = f_{\\mathrm{iso}} M_{\\star} \\left(\\frac{c_s}{v_K}\\right)^3\$\$

$(SIGNATURES)

# Arguments
- `M_star`: Stellar mass [kg]
- `a`: Semi-major axis [m]
- `c_s`: Gas sound speed [m/s]

# Keyword Arguments
- `f_iso`: Calibration prefactor (default: 0.5, corresponding to \$\\approx 20 M_\\oplus (h/0.05)^3\$)

# Returns
- `M_iso`: Pebble isolation mass [kg]

# Raises
- `DomainError`: If any input is non-positive or non-finite.
"""
function compute_pebble_isolation_mass(
    M_star::Real, a::Real, c_s::Real; f_iso::Real=0.5
)::Float64
    Ms_val = Float64(M_star)
    a_val = Float64(a)
    cs_val = Float64(c_s)
    f_iso_val = Float64(f_iso)

    if !isfinite(Ms_val) || Ms_val <= 0.0
        throw(DomainError(Ms_val, "Stellar mass must be positive and finite"))
    end
    if !isfinite(a_val) || a_val <= 0.0
        throw(DomainError(a_val, "Semi-major axis must be positive and finite"))
    end
    if !isfinite(cs_val) || cs_val <= 0.0
        throw(DomainError(cs_val, "Sound speed must be positive and finite"))
    end
    if !isfinite(f_iso_val) || f_iso_val <= 0.0
        throw(DomainError(f_iso_val, "f_iso must be positive and finite"))
    end

    v_K = compute_keplerian_velocity(a_val, Ms_val)
    h_aspect = cs_val / v_K
    return f_iso_val * Ms_val * (h_aspect^3)
end

"""
Compute pebble accretion rate [kg/s] onto planetesimal in Bondi, Hill, or automated transition regime.

$(SIGNATURES)

# Arguments
- `M`: Planetesimal mass [kg]
- `M_star`: Stellar mass [kg]
- `a`: Semi-major axis [m]
- `Sigma_peb`: Local pebble surface density [kg/m^2]
- `St`: Stokes number [-]
- `c_s`: Gas sound speed [m/s]
- `alpha_turb`: Turbulent viscosity parameter [-]

# Keyword Arguments
- `c_bondi`: Calibration prefactor for Bondi regime (default: 1.0)
- `c_hill`: Calibration prefactor for Hill regime (default: 1.0)
- `regime`: Accretion mode (`:auto`, `:pebble_bondi`, or `:pebble_hill`)

# Returns
- `dM_dt`: Pebble accretion mass rate [kg/s]
"""
function compute_pebble_accretion_rate(
    M::Real,
    M_star::Real,
    a::Real,
    Sigma_peb::Real,
    St::Real,
    c_s::Real,
    alpha_turb::Real;
    c_bondi::Real=1.0,
    c_hill::Real=1.0,
    regime::Symbol=:auto,
)::Float64
    M_val = Float64(M)
    if M_val <= 0.0 || Sigma_peb <= 0.0
        return 0.0
    end

    Omega_K = compute_keplerian_frequency(a, M_star)
    v_K = compute_keplerian_velocity(a, M_star)
    H_gas = compute_gas_scale_height(c_s, Omega_K)
    H_peb = compute_pebble_scale_height(H_gas, St, alpha_turb)
    rho_peb = Float64(Sigma_peb) / (sqrt(2.0 * pi) * H_peb)

    # Sub-Keplerian gas headwind velocity: eta * v_K with eta ~ (c_s / v_K)^2
    v_rel = compute_headwind_velocity(c_s, v_K)

    # Hill radius and orbital shearing velocity
    R_H = compute_hill_radius(M_val, a, M_star)
    v_H = Omega_K * R_H

    # Bondi regime: capture radius bounded by Hill radius (Lambrechts & Johansen 2012 eq. 6)
    R_acc_B = min(
        R_H, 2.0 * sqrt((Float64(St) / Omega_K) * G_GRAV * M_val / max(v_rel, 1.0e-6))
    )
    dM_B_2D = 2.0 * Float64(c_bondi) * R_acc_B * Float64(Sigma_peb) * v_rel
    dM_B_3D = pi * Float64(c_bondi) * (R_acc_B^2) * rho_peb * v_rel
    dM_Bondi = min(dM_B_2D, dM_B_3D)

    # Hill regime: R_acc,H = R_H * St^(1/3)
    R_acc_H = R_H * cbrt(Float64(St))
    dM_H_2D = 2.0 * Float64(c_hill) * R_acc_H * Float64(Sigma_peb) * v_H
    dM_H_3D = pi * Float64(c_hill) * (R_acc_H^2) * rho_peb * v_H
    dM_Hill = min(dM_H_2D, dM_H_3D)

    if regime === :pebble_bondi
        return max(0.0, dM_Bondi)
    elseif regime === :pebble_hill
        return max(0.0, dM_Hill)
    elseif regime === :auto || regime === :pebble_auto
        # Bondi regime for M < M_trans, Hill regime for M >= M_trans (Lambrechts & Johansen 2012)
        M_trans = sqrt(1.0 / 3.0) * (v_rel^3) / (G_GRAV * Omega_K)
        return M_val < M_trans ? max(0.0, dM_Bondi) : max(0.0, dM_Hill)
    else
        throw(
            ArgumentError(
                "Unrecognized pebble accretion regime: :$regime. Must be :auto, :pebble_auto, :pebble_bondi, or :pebble_hill",
            ),
        )
    end
end

"""
Compute Safronov planetesimal collision accretion rate with gravitational focusing.

$(SIGNATURES)

# Arguments
- `M`: Planetesimal mass [kg]
- `R`: Planetesimal radius [m]
- `Sigma_pl`: Planetesimal swarm surface density [kg/m^2]
- `sigma_v`: Planetesimal velocity dispersion [m/s]
- `Omega_K`: Keplerian orbital frequency [rad/s]

# Returns
- `dM_dt`: Accretion mass rate [kg/s]
"""
function compute_safronov_accretion_rate(
    M::Real, R::Real, Sigma_pl::Real, sigma_v::Real, Omega_K::Real
)::Float64
    M_val = Float64(M)
    R_val = Float64(R)
    sig_val = Float64(Sigma_pl)
    sv_val = Float64(sigma_v)
    om_val = Float64(Omega_K)

    if M_val <= 0.0 || R_val <= 0.0 || sig_val <= 0.0 || om_val <= 0.0
        return 0.0
    end
    if !isfinite(sv_val) || sv_val <= 0.0
        throw(DomainError(sv_val, "Velocity dispersion must be positive and finite"))
    end

    # Gravitational focusing factor: F_g = 1 + 2 * Theta with Theta = G M / (R sigma_v^2)
    v_esc_sq = 2.0 * G_GRAV * M_val / R_val
    Theta = v_esc_sq / (2.0 * (sv_val^2))
    F_g = 1.0 + 2.0 * Theta

    # Geometric cross-section enhancement
    return pi * (R_val^2) * sig_val * om_val * F_g
end

"""
Compute specific impact energy and resulting temperature rise in newly accreted shell.

$(SIGNATURES)

# Arguments
- `M`: Planetesimal mass [kg]
- `R`: Planetesimal radius [m]

# Keyword Arguments
- `h_impact`: Retention fraction of impact kinetic energy as heat (default: 0.5)
- `c_p`: Rock specific heat capacity [J/(kg K)] (default: 1000.0)
- `v_inf`: Impactor approach velocity at infinity [m/s] (default: 0.0)

# Returns
- `(u_acc, Delta_T)`: Specific kinetic energy [J/kg] and temperature rise [K]
"""
function compute_impact_heating(
    M::Real, R::Real; h_impact::Real=0.5, c_p::Real=1000.0, v_inf::Real=0.0
)::Tuple{Float64,Float64}
    M_val = Float64(M)
    R_val = Float64(R)
    cp_val = Float64(c_p)
    h_val = Float64(h_impact)
    v_val = Float64(v_inf)

    if !isfinite(M_val) || M_val < 0.0
        throw(DomainError(M_val, "Mass must be non-negative and finite"))
    end
    if !isfinite(R_val) || R_val <= 0.0
        throw(DomainError(R_val, "Radius must be positive and finite"))
    end
    if !isfinite(cp_val) || cp_val <= 0.0
        throw(DomainError(cp_val, "Heat capacity must be positive and finite"))
    end
    if !isfinite(h_val) || !(0.0 <= h_val <= 1.0)
        throw(DomainError(h_val, "Impact retention fraction must be in [0, 1]"))
    end
    if !isfinite(v_val) || v_val < 0.0
        throw(DomainError(v_val, "Velocity at infinity must be non-negative and finite"))
    end

    # Specific kinetic energy of accretion: u_acc = G M / R + 0.5 v_inf^2 [J/kg]
    u_acc = (G_GRAV * M_val / R_val) + 0.5 * (v_val^2)
    delta_T = Float64(h_val * u_acc / cp_val)
    return (u_acc, delta_T)
end

"""
Compute exact 3D spherical radius increment ΔR from accreted mass ΔM and bulk density ρ.

$(SIGNATURES)

# Arguments
- `R`: Current planetary radius [m]
- `dM`: Accreted mass increment [kg]
- `rho_bulk`: Bulk density of accreted shell [kg/m^3]

# Returns
- `Delta_R`: Radius increment [m]
"""
function compute_radius_increment(R::Real, dM::Real, rho_bulk::Real)::Float64
    R_val = Float64(R)
    dM_val = Float64(dM)
    rho_val = Float64(rho_bulk)

    if !isfinite(R_val) || R_val <= 0.0
        throw(DomainError(R_val, "Radius must be positive and finite"))
    end
    if !isfinite(dM_val) || dM_val < 0.0
        throw(DomainError(dM_val, "Mass increment must be non-negative and finite"))
    end
    if !isfinite(rho_val) || rho_val <= 0.0
        throw(DomainError(rho_val, "Bulk density must be positive and finite"))
    end

    if dM_val == 0.0
        return 0.0
    end

    # Numerically stable spherical shell mapping without catastrophic cancellation:
    # R_new = R * (1 + x)^(1/3), where x = 3 dM / (4 pi rho R^3)
    x = (3.0 * dM_val) / (4.0 * pi * rho_val * (R_val^3))
    return R_val * expm1(log1p(x) / 3.0)
end

"""
Evaluate volatile water fraction from protoplanetary disk water snowline.

$(SIGNATURES)

# Arguments
- `T_disk`: Local disk temperature [K]

# Keyword Arguments
- `T_snowline_cond`: Water condensation temperature threshold [K] (default: 160.0)
- `XW_wet`: Hydrated silicate fraction outside snowline (default: 0.40)
- `XW_dry`: Anhydrous silicate fraction inside snowline (default: 0.0)
- `H2O_wet_wtpct`: Bulk water wt% outside snowline (default: 10.0)
- `H2O_dry_wtpct`: Bulk water wt% inside snowline (default: 0.1)

# Returns
- `(XWsolid, XH2O_wtpct)`: Hydrated rock fraction and bulk water content wt%
"""
function evaluate_snowline_water_content(
    T_disk::Real;
    T_snowline_cond::Real=160.0,
    XW_wet::Real=0.40,
    XW_dry::Real=0.0,
    H2O_wet_wtpct::Real=10.0,
    H2O_dry_wtpct::Real=0.1,
)::Tuple{Float64,Float64}
    T_val = Float64(T_disk)
    T_snow = Float64(T_snowline_cond)
    if T_val <= T_snow
        # Cold region outside snowline: volatile-rich ice/silicate mixture
        return (Float64(XW_wet), Float64(H2O_wet_wtpct))
    else
        # Warm region inside snowline: devolatilized anhydrous silicate rock
        return (Float64(XW_dry), Float64(H2O_dry_wtpct))
    end
end

"""
Calculate the relative 26Al concentration in fresh crust.

# Arguments
- `x`: Metal volume fraction in the new crust [-].
- `cfg`: Simulation configuration, or `nothing` for standard material properties.

# Returns
- Ratio of the new concentration to that of the initial body [-].

# Throws
- `DomainError` if the metal fraction is outside [0, 1] or the concentration is invalid.
"""
function _accreted_al26_ratio(x, cfg)
    cf = cfg === nothing ? CoreFormationConfig() : cfg.coreformation
    rho = cfg === nothing ? rhosolidm : cfg.materials.rhosolidm
    w_start = metal_volume_to_mass_fraction(cf.Xfe_bulk, cf.rho_metal, rho[1])
    0 <= x <= 1 || throw(DomainError(x, "Accreted metal fraction must be in [0, 1]"))
    w_added = metal_volume_to_mass_fraction(x, cf.rho_metal, rho[2])
    # Each kg of CI rock supplies the same 26Al. Its concentration varies inversely
    # with the mass of silicate left after up to the CI iron content forms metal.
    ratio = (1 - min(w_start, X_FE_REF_CHONDRITE)) / (1 - min(w_added, X_FE_REF_CHONDRITE))
    return _check_al26_ratio(ratio)
end

"""
Advance planetesimal accretion boundary and convert sticky-air markers inside the new radius.

$(SIGNATURES)

# Arguments
- `R_current`: Current planetary radius [m]
- `delta_R`: Radius expansion increment [m]
- `xm`: Marker x-coordinates [m]
- `ym`: Marker y-coordinates [m]
- `tm`: Marker material type indices (1: core, 2: crust/rock, 3: sticky air)
- `tkm`: Marker temperature array [K]
- `phim`: Marker porosity array [-]
- `XWsolidm0`: Marker hydrated solid fraction array [-]
- `Xfe_bulk`: Marker bulk metal fraction array [-] (or nothing)
- `Xfem`: Marker molten metal fraction array [-] (or nothing)

# Keyword Arguments
- `al26_ratio_m`: Relative 26Al abundance [-]. Required with `Xfe_bulk`.
- `cfg`: Initial metal fraction and phase densities, or `nothing` for standard values.
- `xcenter`: Horizontal center coordinate of planetesimal [m]
- `ycenter`: Vertical center coordinate of planetesimal [m]
- `T_accreted`: Initial temperature of accreted shell [K]
- `phi_accreted`: Initial porosity of accreted shell [-]
- `XWsolid_accreted`: Hydrated solid fraction of accreted shell [-]
- `Xfe_accreted`: Bulk metal fraction of accreted shell [-]
- `t_accreted`: Optional array to record accretion epoch timestamps [s]
- `current_time`: Current simulation time [s]
- `XH2Om`: Optional water tracer array
- `XCm`: Optional carbon tracer array
- `XNm`: Optional nitrogen tracer array
- `XSm`: Optional sulfur tracer array
- `XH2O_accreted`: Water wt% for accreted shell
- `XC_accreted`: Carbon ppm for accreted shell
- `XN_accreted`: Nitrogen ppm for accreted shell
- `XS_accreted`: Sulfur ppm for accreted shell

# Returns
- `n_converted`: Number of sticky-air markers converted to rock

# Throws
- `ArgumentError` or `DimensionMismatch` for missing or inconsistent metal and 26Al arrays.
- `DomainError` if the metal fraction of added rock is outside [0, 1].
"""
function advance_accretion_boundary!(
    R_current::Real,
    delta_R::Real,
    xm::AbstractVector{<:Real},
    ym::AbstractVector{<:Real},
    tm::AbstractVector{<:Integer},
    tkm::AbstractVector{<:Real},
    phim::AbstractVector{<:Real},
    XWsolidm0::AbstractVector{<:Real},
    Xfe_bulk::Union{Nothing,AbstractVector{<:Real}}=nothing,
    Xfem::Union{Nothing,AbstractVector{<:Real}}=nothing;
    al26_ratio_m::Union{Nothing,AbstractVector{Float64}}=nothing,
    cfg::Union{Nothing,SimulationConfig}=nothing,
    xcenter::Real=70000.0,
    ycenter::Real=70000.0,
    T_accreted::Real=200.0,
    phi_accreted::Real=0.35,
    XWsolid_accreted::Real=0.40,
    Xfe_accreted::Real=0.10,
    t_accreted::Union{Nothing,AbstractVector{<:Real}}=nothing,
    current_time::Real=0.0,
    XWsolidm::Union{Nothing,AbstractVector{<:Real}}=nothing,
    phinewm::Union{Nothing,AbstractVector{<:Real}}=nothing,
    XH2Om::Union{Nothing,AbstractVector{<:Real}}=nothing,
    XCm::Union{Nothing,AbstractVector{<:Real}}=nothing,
    XNm::Union{Nothing,AbstractVector{<:Real}}=nothing,
    XSm::Union{Nothing,AbstractVector{<:Real}}=nothing,
    XH2O_accreted::Real=10.0,
    XC_accreted::Real=1000.0,
    XN_accreted::Real=100.0,
    XS_accreted::Real=10000.0,
    hcnspo_props=nothing,
    disk_state=nothing,
)::Int
    R_new = Float64(R_current) + Float64(delta_R)
    R_new_sq = R_new^2
    xc = Float64(xcenter)
    yc = Float64(ycenter)
    _check_al26_arrays(Xfe_bulk, al26_ratio_m, tm)
    ratio = Xfe_bulk === nothing ? nothing : _accreted_al26_ratio(Xfe_accreted, cfg)
    cf = cfg === nothing ? CoreFormationConfig() : cfg.coreformation

    n_converted = Threads.Atomic{Int}(0)
    marknum = length(tm)

    Threads.@threads :dynamic for m in 1:marknum
        # Only convert sticky air / space markers (tm == 3)
        if @inbounds tm[m] == 3
            dx_m = Float64(@inbounds(xm[m])) - xc
            dy_m = Float64(@inbounds(ym[m])) - yc
            r_sq = dx_m^2 + dy_m^2
            if r_sq <= R_new_sq
                @inbounds tm[m] = 2  # Convert to solid crust/rock phase
                @inbounds tkm[m] = Float64(T_accreted)
                @inbounds phim[m] = Float64(phi_accreted)
                @inbounds XWsolidm0[m] = Float64(XWsolid_accreted)
                if phinewm !== nothing
                    @inbounds phinewm[m] = Float64(phi_accreted)
                end
                if XWsolidm !== nothing
                    @inbounds XWsolidm[m] = Float64(XWsolid_accreted)
                end

                if Xfe_bulk !== nothing
                    @inbounds Xfe_bulk[m] = Float64(Xfe_accreted)
                    @inbounds al26_ratio_m[m] = ratio
                end
                if Xfem !== nothing
                    F_fe = compute_metal_melt_fraction(
                        Float64(T_accreted); cf.T_eutectic, cf.dT_metal
                    )
                    @inbounds Xfem[m] = Float64(Xfe_accreted) * F_fe
                end

                if XH2Om !== nothing
                    @inbounds XH2Om[m] = Float64(XH2O_accreted)
                end
                if XCm !== nothing
                    @inbounds XCm[m] = Float64(XC_accreted)
                end
                if XNm !== nothing
                    @inbounds XNm[m] = Float64(XN_accreted)
                end
                if XSm !== nothing
                    @inbounds XSm[m] = Float64(XS_accreted)
                end

                if hcnspo_props !== nothing && disk_state !== nothing
                    @inbounds hcnspo_props.X_ice_H2O_m[m] = Float64(disk_state.X_ice_H2O)
                    @inbounds hcnspo_props.X_ice_NH3_m[m] = Float64(disk_state.X_ice_NH3)
                    @inbounds hcnspo_props.X_ice_CO2_m[m] = Float64(disk_state.X_ice_CO2)
                    @inbounds hcnspo_props.X_ice_CO_m[m] = Float64(disk_state.X_ice_CO)
                    @inbounds hcnspo_props.X_ice_CH4_m[m] = Float64(disk_state.X_ice_CH4)
                    @inbounds hcnspo_props.X_ice_N2_m[m] = Float64(disk_state.X_ice_N2)
                    @inbounds hcnspo_props.X_ice_H2S_m[m] = Float64(disk_state.X_ice_H2S)
                    @inbounds hcnspo_props.X_ice_PH3_m[m] = Float64(disk_state.X_ice_PH3)

                    @inbounds hcnspo_props.X_refr_C_m[m] = Float64(disk_state.f_refr_C)
                    @inbounds hcnspo_props.X_refr_S_m[m] = Float64(disk_state.f_refr_S)
                    @inbounds hcnspo_props.X_refr_N_m[m] = Float64(disk_state.f_refr_N)
                    @inbounds hcnspo_props.X_refr_P_m[m] = Float64(disk_state.f_refr_P)
                    @inbounds hcnspo_props.X_refr_H_m[m] = Float64(disk_state.f_refr_H)
                end

                if t_accreted !== nothing
                    @inbounds t_accreted[m] = Float64(current_time)
                end

                Threads.atomic_add!(n_converted, 1)
            end
        end
    end

    return n_converted[]
end

"""
Initialize core constitutive, thermal, and mechanical properties on a newly accreted rock marker.

$(SIGNATURES)

Parameters
----------
core : CoreGroup
    Core marker property arrays.
m : Int
    Marker index.
params : NamedTuple
    Accreted shell state parameters (`phi_accreted`, `T_accreted`, `XW_acc`).
cfg : Union{Nothing, SimulationConfig}
    Simulation configuration, or `nothing` to use module material defaults.

Returns
-------
Nothing
"""
function _init_accreted_marker_core!(
    core, m::Int, params::NamedTuple, cfg::Union{Nothing,SimulationConfig}
)
    mat_eta = cfg !== nothing ? cfg.materials.etasolidm[2] : etasolidm[2]
    mat_etaf = cfg !== nothing ? cfg.materials.etafluidm[2] : etafluidm[2]
    mat_kphi0 = cfg !== nothing ? cfg.materials.kphim0[2] : kphim0[2]
    phim0_val = cfg !== nothing ? cfg.thermodynamics.phim0 : phim0
    mat_ggg = cfg !== nothing ? cfg.materials.gggsolidm[2] : gggsolidm[2]
    mat_frict = cfg !== nothing ? cfg.materials.frictsolidm[2] : frictsolidm[2]
    mat_cohes = cfg !== nothing ? cfg.materials.cohessolidm[2] : cohessolidm[2]
    mat_tens = cfg !== nothing ? cfg.materials.tenssolidm[2] : tenssolidm[2]
    mat_rhos = cfg !== nothing ? cfg.materials.rhosolidm[2] : rhosolidm[2]
    mat_rhof = cfg !== nothing ? cfg.materials.rhofluidm[2] : rhofluidm[2]
    mat_rhocps = cfg !== nothing ? cfg.materials.rhocpsolidm[2] : rhocpsolidm[2]
    mat_rhocpf = cfg !== nothing ? cfg.materials.rhocpfluidm[2] : rhocpfluidm[2]
    mat_ks = cfg !== nothing ? cfg.materials.ksolidm[2] : ksolidm[2]
    mat_kf = cfg !== nothing ? cfg.materials.kfluidm[2] : kfluidm[2]
    mat_alphas = cfg !== nothing ? cfg.materials.alphasolidm[2] : alphasolidm[2]
    mat_alphaf = cfg !== nothing ? cfg.materials.alphafluidm[2] : alphafluidm[2]
    p_surf = if cfg !== nothing
        max(Float64(cfg.geometry.psurface), Float64(cfg.disk.p_amb_disk))
    else
        0.0
    end

    phi_val = params.phi_accreted
    T_acc_val = params.T_accreted
    rhocp_val = mat_rhocps * (1.0 - phi_val) + mat_rhocpf * phi_val

    @inbounds core.tm[m] = 2
    @inbounds core.tkm[m] = T_acc_val
    @inbounds core.phim[m] = phi_val
    @inbounds core.phinewm[m] = phi_val
    @inbounds core.pfm0[m] = p_surf
    @inbounds core.XWsolidm0[m] = params.XW_acc
    @inbounds core.XWsolidm[m] = params.XW_acc
    @inbounds core.Fm[m] = 0.0
    @inbounds core.etavpm[m] = mat_eta
    @inbounds core.sxxm[m] = 0.0
    @inbounds core.sxym[m] = 0.0
    @inbounds core.s33m[m] = 0.0
    @inbounds core.inv_gggtotalm[m] = inv(mat_ggg)
    @inbounds core.fricttotalm[m] = mat_frict
    @inbounds core.cohestotalm[m] = mat_cohes
    @inbounds core.tenstotalm[m] = mat_tens
    @inbounds core.rhototalm[m] = mat_rhos * (1.0 - phi_val) + mat_rhof * phi_val
    @inbounds core.rhocptotalm[m] = rhocp_val
    @inbounds core.etatotalm[m] = mat_eta * exp(-28.0 * phi_val)
    @inbounds core.ktotalm[m] = mat_ks * (1.0 - phi_val) + mat_kf * phi_val
    @inbounds core.hrtotalm[m] = 0.0
    @inbounds core.tkm_rhocptotalm[m] = T_acc_val * rhocp_val
    @inbounds core.etafluidcur_inv_kphim[m] = ηᶠcur_inv_kᵠ(
        mat_kphi0, phi_val, mat_etaf; phim0=phim0_val
    )
    @inbounds core.rhofluidcur[m] = mat_rhof
    @inbounds core.alphasolidcur[m] = mat_alphas
    @inbounds core.alphafluidcur[m] = mat_alphaf
    return nothing
end

"""
Initialize core and active optional group properties on a newly accreted rock marker.

$(SIGNATURES)

Parameters
----------
markers : MarkerArrays
    Marker container holding `core` and optional `groups`.
m : Int
    Marker index.
params : NamedTuple
    Accreted shell state parameters.
cfg : Union{Nothing, SimulationConfig}, optional
    Simulation configuration (default: `nothing`).
disk_state : Any, optional
    Local protoplanetary disk state for ice and refractory volatile condensation.

Returns
-------
Nothing
"""
function _init_accreted_marker!(
    markers::MarkerArrays,
    m::Int,
    params::NamedTuple;
    cfg::Union{Nothing,SimulationConfig}=nothing,
    disk_state=nothing,
)
    _init_accreted_marker_core!(markers.core, m, params, cfg)

    if haskey(markers.groups, :metal)
        metal = markers.groups.metal
        cf = cfg === nothing ? CoreFormationConfig() : cfg.coreformation
        F_fe = compute_metal_melt_fraction(params.T_accreted; cf.T_eutectic, cf.dT_metal)
        xfem_val = params.Xfe_accreted * F_fe
        @inbounds metal.Xfe_bulk[m] = params.Xfe_accreted
        metal.al26_ratio_m[m] = params.al26_ratio
        @inbounds metal.Xfem[m] = xfem_val
        @inbounds metal.Xfem0[m] = xfem_val
        @inbounds metal.Xfe_H_m[m] = 0.0
        @inbounds metal.Xfe_C_m[m] = 0.0
        @inbounds metal.Xfe_N_m[m] = 0.0
        @inbounds metal.Xfe_S_m[m] = 0.0
    end

    if haskey(markers.groups, :volatiles)
        vol = markers.groups.volatiles
        @inbounds vol.XH2Om[m] = params.H2O_acc
        @inbounds vol.XCm[m] = params.XC_accreted
        @inbounds vol.XNm[m] = params.XN_accreted
        @inbounds vol.XSm[m] = params.XS_accreted
        @inbounds vol.X_graphite_m[m] = 0.0
        @inbounds vol.F_extract_m[m] = 0.0
    end

    if haskey(markers.groups, :redox)
        rdx = markers.groups.redox
        w_FeO_silicate = 0.15
        M_FeO = 0.071844
        xfe = haskey(markers.groups, :metal) ? markers.groups.metal.Xfe_bulk[m] : 0.0
        rho_s = if cfg !== nothing && markers.tm[m] in 1:length(cfg.materials.rhosolidm)
            cfg.materials.rhosolidm[markers.tm[m]]
        elseif cfg !== nothing && !isempty(cfg.materials.rhosolidm)
            cfg.materials.rhosolidm[1]
        else
            3000.0
        end
        rho_m = cfg !== nothing ? cfg.coreformation.rho_metal : 7000.0
        w_fe = metal_volume_to_mass_fraction(xfe, rho_m, rho_s)
        n_fe0 = w_fe / M_Fe
        w_sil = max(0.0, 1.0 - w_fe)
        n_fe_sil = (w_sil * w_FeO_silicate) / M_FeO
        x_ferric = cfg !== nothing ? clamp(cfg.redox.initial_x_ferric, 0.0, 1.0) : 0.05
        n_fe3 = n_fe_sil * x_ferric
        n_fe2 = n_fe_sil * (1.0 - x_ferric)

        @inbounds rdx.nFe0_m[m] = n_fe0
        @inbounds rdx.nFe2_m[m] = n_fe2
        @inbounds rdx.nFe3_m[m] = n_fe3
        @inbounds rdx.nC_graphite_m[m] = 0.0
        @inbounds rdx.nCO_m[m] = 0.0
        @inbounds rdx.nCO2_m[m] = 0.0
        @inbounds rdx.nCH4_m[m] = 0.0

        T_val = max(100.0, markers.core.tkm[m])
        P_val = max(0.0, markers.core.pfm0[m])
        c = marker_redox_components(
            n_fe0, n_fe2, n_fe3; n_C_graphite=0.0, n_CO=0.0, n_CO2=0.0, n_CH4=0.0
        )
        @inbounds rdx.deltaIW_m[m] = if cfg !== nothing
            local_delta_iw(
                c,
                T_val,
                P_val;
                deltaIW_min=cfg.redox.deltaIW_min,
                deltaIW_max=cfg.redox.deltaIW_max,
                initial_x_ferric=cfg.redox.initial_x_ferric,
                graphite_buffer_active=cfg.redox.graphite_buffer_active,
                w_graphite_threshold=cfg.redox.w_graphite_threshold,
            )
        else
            -2.0
        end
    end

    if haskey(markers.groups, :hcnspo) && disk_state !== nothing
        hcn = markers.groups.hcnspo
        @inbounds hcn.X_ice_H2O_m[m] = Float64(disk_state.X_ice_H2O)
        @inbounds hcn.X_ice_NH3_m[m] = Float64(disk_state.X_ice_NH3)
        @inbounds hcn.X_ice_CO2_m[m] = Float64(disk_state.X_ice_CO2)
        @inbounds hcn.X_ice_CO_m[m] = Float64(disk_state.X_ice_CO)
        @inbounds hcn.X_ice_CH4_m[m] = Float64(disk_state.X_ice_CH4)
        @inbounds hcn.X_ice_N2_m[m] = Float64(disk_state.X_ice_N2)
        @inbounds hcn.X_ice_H2S_m[m] = Float64(disk_state.X_ice_H2S)
        @inbounds hcn.X_ice_PH3_m[m] = Float64(disk_state.X_ice_PH3)
        @inbounds hcn.X_refr_C_m[m] = Float64(disk_state.f_refr_C)
        @inbounds hcn.X_refr_S_m[m] = Float64(disk_state.f_refr_S)
        @inbounds hcn.X_refr_N_m[m] = Float64(disk_state.f_refr_N)
        @inbounds hcn.X_refr_P_m[m] = Float64(disk_state.f_refr_P)
        @inbounds hcn.X_refr_H_m[m] = Float64(disk_state.f_refr_H)
    end

    if haskey(markers.groups, :phase)
        ph = markers.groups.phase
        @inbounds ph.Xmin_troilite_m[m] = 0.0
        @inbounds ph.Xmin_schreibersite_m[m] = 0.0
        @inbounds ph.Xmin_cohenite_m[m] = 0.0
        @inbounds ph.Xmin_graphite_m[m] = 0.0
        @inbounds ph.Xmin_nitride_m[m] = 0.0
        @inbounds ph.Xmin_metal_matrix_m[m] = 0.0
    end

    if haskey(markers.groups, :accretion)
        @inbounds markers.groups.accretion.t_accreted[m] = params.current_time
    end
    _reset_accreted_transport_history!(markers, m)
    return nothing
end

"""
    _reset_accreted_transport_history!(markers::MarkerArrays, m::Int)

Zero optional hydrothermal relaxation memory and cumulative water-rock flux length on
newly accreted marker `m`. Start the temperature history at the accretion temperature.

# Arguments
- `markers`: Marker container (`MarkerArrays`), mutated in place.
- `m`: Index of the marker converted from sticky air to crust (`Int`).

# Returns
- `nothing`
"""
function _reset_accreted_transport_history!(markers::MarkerArrays, m::Int)
    if haskey(markers.groups, :hydrothermal)
        @inbounds markers.groups.hydrothermal.k_hydro_m[m] = 0.0
    end
    if haskey(markers.groups, :water_rock)
        @inbounds markers.groups.water_rock.WR_flux_m[m] = 0.0
    end
    if haskey(markers.groups, :hydration_history)
        _start_hydration_history!(markers.groups.hydration_history, markers.core, m)
    end
    return nothing
end

"""
    advance_accretion_boundary!(R_current, delta_R, markers::MarkerArrays; kwargs...)

Convert sticky-air markers to crust and initialize properties across core and all active groups in `markers.groups`.
"""
function advance_accretion_boundary!(
    R_current::Real,
    delta_R::Real,
    markers::MarkerArrays;
    cfg::Union{Nothing,SimulationConfig}=nothing,
    coords::GridCoordinates=default_grid_coordinates(),
    xcenter::Real=coords.xcenter,
    ycenter::Real=coords.ycenter,
    disk_state=nothing,
    current_time::Real=0.0,
    T_accreted::Real=200.0,
    phi_accreted::Real=cfg !== nothing ? cfg.accretion.phi_accreted : 0.35,
    XWsolid_accreted::Real=if cfg !== nothing
        (
            if (
                disk_state !== nothing &&
                hasproperty(disk_state, :condensed_H2O) &&
                disk_state.condensed_H2O
            )
                cfg.accretion.XWsolid_wet
            else
                cfg.accretion.XWsolid_dry
            end
        )
    else
        0.40
    end,
    Xfe_accreted::Real=cfg !== nothing ? cfg.accretion.Xfe_bulk_accreted : 0.10,
    XH2O_accreted::Real=if cfg !== nothing
        (
            if (
                disk_state !== nothing &&
                hasproperty(disk_state, :condensed_H2O) &&
                disk_state.condensed_H2O
            )
                cfg.accretion.XH2O_wet_wtpct
            else
                cfg.accretion.XH2O_dry_wtpct
            end
        )
    else
        10.0
    end,
    XC_accreted::Real=cfg !== nothing ? cfg.accretion.XC_accreted_ppm : 1000.0,
    XN_accreted::Real=cfg !== nothing ? cfg.accretion.XN_accreted_ppm : 100.0,
    XS_accreted::Real=cfg !== nothing ? cfg.accretion.XS_accreted_ppm : 10000.0,
)::Int
    R_new = Float64(R_current) + Float64(delta_R)
    R_new_sq = R_new^2
    xc = Float64(xcenter)
    yc = Float64(ycenter)

    XW_acc = XWsolid_accreted
    H2O_acc = XH2O_accreted

    params = (;
        T_accreted=Float64(T_accreted),
        phi_accreted=Float64(phi_accreted),
        XW_acc=Float64(XW_acc),
        Xfe_accreted=Float64(Xfe_accreted),
        al26_ratio=if haskey(markers.groups, :metal)
            _accreted_al26_ratio(Xfe_accreted, cfg)
        else
            nothing
        end,
        H2O_acc=Float64(H2O_acc),
        XC_accreted=Float64(XC_accreted),
        XN_accreted=Float64(XN_accreted),
        XS_accreted=Float64(XS_accreted),
        current_time=Float64(current_time),
    )

    n_converted = Threads.Atomic{Int}(0)
    marknum = length(markers)

    Threads.@threads :dynamic for m in 1:marknum
        if @inbounds markers.tm[m] == 3
            dx_m = Float64(@inbounds(markers.xm[m])) - xc
            dy_m = Float64(@inbounds(markers.ym[m])) - yc
            if dx_m^2 + dy_m^2 <= R_new_sq
                _init_accreted_marker!(markers, m, params; cfg=cfg, disk_state=disk_state)
                Threads.atomic_add!(n_converted, 1)
            end
        end
    end

    return n_converted[]
end

"""
Compute multi-stage accretion rate across planetesimal collision, pebble accretion, and late impact regimes.

Dispatches growth across three chronological stages governed by aerodynamic onset, pebble isolation, and disk dispersal:
- **Stage 1 (Sub-onset)**: Mutual planetesimal collisions (`acc_cfg.stage1_mode`, default `:safronov`) when \$M < M_{\\mathrm{onset}}\$.
- **Stage 2 (Pebble accretion)**: Settling pebble capture (`acc_cfg.stage2_mode`, default `:pebble_auto`) when \$M_{\\mathrm{onset}} \\le M < M_{\\mathrm{iso}}\$ and disk gas is present.
- **Stage 3 (Post-isolation / Post-dispersal)**: Late embryo and giant collisions (`acc_cfg.stage3_mode`, default `:safronov`) when \$M \\ge M_{\\mathrm{iso}}\$ or after disk gas disperses (\$w_{\\mathrm{disp}} \\to 1\$).

If `acc_cfg.transition_smoothing` is `true`, smoothstep blending \$S(x) = 3x^2 - 2x^3\$ is applied
across transition windows of fractional half-width `acc_cfg.transition_width` to ensure \$\\dot{M}(t)\$ continuity.
When the disk disperses, pebble flux halts and Stage 2 transitions smoothly to Stage 3.

$(SIGNATURES)

# Arguments
- `time_seconds`: Current simulation time [s]
- `M`: Current planetesimal mass [kg]
- `R`: Current planetesimal radius [m]
- `acc_cfg`: Accretion configuration struct
- `disk_cfg`: Disk configuration struct
- `yearlength`: Seconds per model year [s] (default: `SEC_PER_YEAR`)

# Returns
- `dM_dt`: Accretion mass rate [kg/s]
"""
function compute_multistage_accretion_rate(
    time_seconds::Real,
    M::Real,
    R::Real,
    acc_cfg::AccretionConfig,
    disk_cfg::DiskConfig=DiskConfig();
    yearlength::Real=SEC_PER_YEAR,
)::Float64
    M_val = Float64(M)
    R_val = Float64(R)
    t_sec = Float64(time_seconds)
    yl = Float64(yearlength)

    if !isfinite(M_val) || M_val < 0.0
        throw(DomainError(M_val, "Planetesimal mass M must be non-negative and finite"))
    end
    if !isfinite(R_val) || R_val <= 0.0
        throw(DomainError(R_val, "Planetesimal radius R must be positive and finite"))
    end
    if !isfinite(t_sec) || t_sec < 0.0
        throw(DomainError(t_sec, "Elapsed time must be non-negative and finite"))
    end
    if !isfinite(yl) || yl <= 0.0
        throw(DomainError(yl, "yearlength must be positive and finite"))
    end

    a_m = disk_cfg.orbital_distance_au * AU_METERS
    M_star = disk_cfg.stellar_mass_msun * M_SUN_KG
    T_disk = if disk_cfg.enabled
        compute_disk_temperature(t_sec, disk_cfg; yearlength=yl)
    else
        disk_cfg.t_ambient
    end
    c_s = compute_sound_speed(T_disk)

    w_disp = if disk_cfg.dispersal_active
        compute_disk_dispersal_weight(
            t_sec;
            t_dispersal_myr=disk_cfg.t_dispersal_myr,
            dt_dispersal_myr=disk_cfg.dt_dispersal_myr,
            yearlength=yl,
        )
    else
        0.0
    end

    # 1. Determine M_onset
    M_onset = if !isnan(acc_cfg.M_onset) && acc_cfg.M_onset > 0.0
        acc_cfg.M_onset
    else
        compute_pebble_onset_mass(
            M_star, a_m, acc_cfg.stokes_number, c_s; f_onset=acc_cfg.f_onset
        )
    end

    # 2. Determine M_iso
    M_iso = if !isnan(acc_cfg.M_iso)
        acc_cfg.M_iso
    else
        compute_pebble_isolation_mass(M_star, a_m, c_s; f_iso=acc_cfg.f_iso)
    end

    # Helper function to evaluate base rate for any mode
    function _eval_stage_rate(mode::Symbol)::Float64
        if mode === :constant_rate
            return max(0.0, acc_cfg.dM_dt_constant)
        elseif mode === :linear_radius
            return max(
                0.0, 4.0 * pi * (R_val^2) * acc_cfg.rho_bulk * acc_cfg.dR_dt_constant
            )
        elseif mode === :exponential
            tau_sec = acc_cfg.tau_growth_myr * 1.0e6 * yl
            return max(0.0, M_val / tau_sec)
        elseif mode === :safronov
            Omega_K = compute_keplerian_frequency(a_m, M_star)
            sigma_v = acc_cfg.v_disp_kms * 1000.0
            return compute_safronov_accretion_rate(
                M_val, R_val, acc_cfg.Sigma_pl_0, sigma_v, Omega_K
            )
        elseif mode in Set([:pebble_bondi, :pebble_hill, :pebble_auto])
            Sigma_peb = compute_pebble_surface_density(
                disk_cfg.orbital_distance_au;
                Sigma_peb_0=acc_cfg.Sigma_peb_0,
                p_peb=acc_cfg.p_peb,
                w_disp=w_disp,
            )
            return compute_pebble_accretion_rate(
                M_val,
                M_star,
                a_m,
                Sigma_peb,
                acc_cfg.stokes_number,
                c_s,
                acc_cfg.alpha_turbulence;
                c_bondi=acc_cfg.c_bondi,
                c_hill=acc_cfg.c_hill,
                regime=mode,
            )
        else
            throw(ArgumentError("Unrecognized stage mode: :$mode"))
        end
    end

    rate1 = _eval_stage_rate(acc_cfg.stage1_mode)
    rate3 = _eval_stage_rate(acc_cfg.stage3_mode)
    rate2_raw = _eval_stage_rate(acc_cfg.stage2_mode)

    use_smoothing = acc_cfg.transition_smoothing && acc_cfg.transition_width > 0.0

    # Pebble accretion scales linearly with Sigma_peb(w_disp) = (1 - w_disp) * Sigma_peb_0.
    # Therefore rate2_raw + w_disp * rate3 forms an exact convex blend between Stage 2 and Stage 3.
    rate2 = if acc_cfg.stage2_mode in Set([:pebble_bondi, :pebble_hill, :pebble_auto])
        if w_disp == 0.0
            rate2_raw
        elseif w_disp >= DISPERSAL_TERMINATION_WEIGHT_THRESHOLD
            rate3
        elseif use_smoothing
            rate2_raw + w_disp * rate3
        else
            w_disp >= 0.5 ? rate3 : rate2_raw
        end
    else
        rate2_raw
    end

    # If smoothing is disabled or transition width is 0, sharp step transition
    if !use_smoothing
        if isfinite(M_iso) && M_iso > 0.0
            if M_iso <= M_onset
                return if M_val < M_iso
                    rate1
                else
                    rate3
                end
            else
                if M_val < M_onset
                    return rate1
                elseif M_val >= M_iso
                    return rate3
                else
                    return rate2
                end
            end
        else
            return if M_val < M_onset
                rate1
            else
                rate2
            end
        end
    end

    # If M_iso is not active (NaN or <= 0), smooth between stage 1 and stage 2
    if !isfinite(M_iso) || M_iso <= 0.0
        w = acc_cfg.transition_width
        M_onset_low = M_onset * (1.0 - w)
        M_onset_high = M_onset * (1.0 + w)
        if M_val <= M_onset_low
            return max(0.0, rate1)
        elseif M_val >= M_onset_high
            return max(0.0, rate2)
        else
            s1 = smoothstep(M_onset_low, M_onset_high, M_val)
            return max(0.0, lerp(rate1, rate2, s1))
        end
    end

    # If M_iso <= M_onset, Stage 2 has zero width: smooth directly from Stage 1 to Stage 3 around M_iso
    if M_iso <= M_onset
        w = acc_cfg.transition_width
        M_trans_low = M_iso * (1.0 - w)
        M_trans_high = M_iso * (1.0 + w)
        if M_val <= M_trans_low
            return max(0.0, rate1)
        elseif M_val >= M_trans_high
            return max(0.0, rate3)
        else
            s = smoothstep(M_trans_low, M_trans_high, M_val)
            return max(0.0, lerp(rate1, rate3, s))
        end
    end

    # When M_onset < M_iso, adjust effective half-width to prevent overlapping transition windows
    w_nom = acc_cfg.transition_width
    w_max = (M_iso - M_onset) / (2.0 * (M_iso + M_onset))
    w_eff = min(w_nom, w_max)

    M_onset_low = M_onset * (1.0 - w_eff)
    M_onset_high = M_onset * (1.0 + w_eff)
    M_iso_low = M_iso * (1.0 - w_eff)
    M_iso_high = M_iso * (1.0 + w_eff)

    if M_val <= M_onset_low
        return max(0.0, rate1)
    elseif M_val < M_onset_high
        s1 = smoothstep(M_onset_low, M_onset_high, M_val)
        return max(0.0, lerp(rate1, rate2, s1))
    elseif M_val <= M_iso_low
        return max(0.0, rate2)
    elseif M_val < M_iso_high
        s2 = smoothstep(M_iso_low, M_iso_high, M_val)
        return max(0.0, lerp(rate2, rate3, s2))
    else
        return max(0.0, rate3)
    end
end

"""
Compute net planetesimal accretion rate [kg/s] for current simulation step.

$(SIGNATURES)

# Arguments
- `time_seconds`: Current simulation elapsed time [s]
- `M`: Current planetesimal mass [kg]
- `R`: Current planetesimal radius [m]
- `acc_cfg`: AccretionConfig struct
- `disk_cfg`: DiskConfig struct
- `yearlength`: Seconds per model year [s] (default: `SEC_PER_YEAR`)

# Returns
- `dM_dt`: Accretion mass rate [kg/s]
"""
function compute_accretion_rate(
    time_seconds::Real,
    M::Real,
    R::Real,
    acc_cfg::AccretionConfig,
    disk_cfg::DiskConfig=DiskConfig();
    yearlength::Real=SEC_PER_YEAR,
)::Float64
    if !acc_cfg.active
        return 0.0
    end

    t_sec = Float64(time_seconds)
    yl = Float64(yearlength)
    (isfinite(yl) && yl > 0.0) ||
        throw(DomainError(yl, "yearlength must be positive and finite"))
    t_start_sec = acc_cfg.t_start_myr * 1.0e6 * yl
    t_end_sec = t_start_sec + acc_cfg.t_duration_myr * 1.0e6 * yl

    if t_sec < t_start_sec || t_sec >= t_end_sec
        return 0.0
    end

    M_val = Float64(M)
    R_val = Float64(R)

    if M_val >= acc_cfg.M_target || R_val >= acc_cfg.R_target
        return 0.0
    end

    if acc_cfg.mode === :multistage
        return compute_multistage_accretion_rate(
            time_seconds, M_val, R_val, acc_cfg, disk_cfg; yearlength=yl
        )
    elseif acc_cfg.mode === :constant_rate
        return max(0.0, acc_cfg.dM_dt_constant)
    elseif acc_cfg.mode === :linear_radius
        # dM/dt = 4 pi R^2 rho_bulk dR/dt
        return max(0.0, 4.0 * pi * (R_val^2) * acc_cfg.rho_bulk * acc_cfg.dR_dt_constant)
    elseif acc_cfg.mode === :exponential
        tau_sec = acc_cfg.tau_growth_myr * 1.0e6 * yl
        return max(0.0, M_val / tau_sec)
    elseif acc_cfg.mode === :safronov
        a_m = disk_cfg.orbital_distance_au * AU_METERS
        M_star = disk_cfg.stellar_mass_msun * M_SUN_KG
        Omega_K = compute_keplerian_frequency(a_m, M_star)
        sigma_v = acc_cfg.v_disp_kms * 1000.0
        return compute_safronov_accretion_rate(
            M_val, R_val, acc_cfg.Sigma_pl_0, sigma_v, Omega_K
        )
    elseif acc_cfg.mode in Set([:pebble_bondi, :pebble_hill, :pebble_auto])
        w_disp = if disk_cfg.dispersal_active
            compute_disk_dispersal_weight(
                t_sec;
                t_dispersal_myr=disk_cfg.t_dispersal_myr,
                dt_dispersal_myr=disk_cfg.dt_dispersal_myr,
                yearlength=yl,
            )
        else
            0.0
        end
        a_m = disk_cfg.orbital_distance_au * AU_METERS
        M_star = disk_cfg.stellar_mass_msun * M_SUN_KG
        Sigma_peb = compute_pebble_surface_density(
            disk_cfg.orbital_distance_au;
            Sigma_peb_0=acc_cfg.Sigma_peb_0,
            p_peb=acc_cfg.p_peb,
            w_disp=w_disp,
        )
        T_disk = if disk_cfg.enabled
            compute_disk_temperature(t_sec, disk_cfg; yearlength=yl)
        else
            disk_cfg.t_ambient
        end
        c_s = compute_sound_speed(T_disk)
        return compute_pebble_accretion_rate(
            M_val,
            M_star,
            a_m,
            Sigma_peb,
            acc_cfg.stokes_number,
            c_s,
            acc_cfg.alpha_turbulence;
            c_bondi=acc_cfg.c_bondi,
            c_hill=acc_cfg.c_hill,
            regime=acc_cfg.mode,
        )
    else
        return 0.0
    end
end

"""
Evaluate multi-snowline volatile condensation and refractory delivery state in the protoplanetary disk.

$(SIGNATURES)

# Parameters
- `T_disk`: Midplane disk temperature [K].
- `P_disk`: Midplane gas pressure [Pa].
- `mix_cfg`: Volatile mixture configuration struct.
- `refr_cfg`: Refractory phase configuration struct.

# Keywords
- `P_ref`: Reference midplane pressure for snowline condensation [Pa] (default: 1.0).
- `alpha_P`: Pressure sensitivity coefficient for Clausius-Clapeyron snowline shifting (default: 0.0).

# Returns
- Named tuple with condensation boolean flags, volatile ice mass fractions, and refractory delivery fractions.

# Raises
- `DomainError`: If disk temperature, pressure, P_ref, or alpha_P is negative or NaN.
"""
function evaluate_disk_volatile_condensation(
    T_disk::Real,
    P_disk::Real=1.0,
    mix_cfg::VolatileMixtureConfig=VolatileMixtureConfig(),
    refr_cfg::RefractoryConfig=RefractoryConfig();
    P_ref::Real=mix_cfg.P_ref,
    alpha_P::Real=mix_cfg.alpha_P,
)
    (isnan(T_disk) || T_disk < 0.0) &&
        throw(DomainError(T_disk, "Disk temperature must be non-negative"))
    (isnan(P_disk) || P_disk < 0.0) &&
        throw(DomainError(P_disk, "Disk pressure must be non-negative"))
    (isnan(P_ref) || P_ref <= 0.0) && throw(DomainError(P_ref, "P_ref must be positive"))
    (isnan(alpha_P) || alpha_P < 0.0) &&
        throw(DomainError(alpha_P, "alpha_P must be non-negative"))

    T = Float64(T_disk)
    p_factor = max(
        0.01, 1.0 + Float64(alpha_P) * log(max(Float64(P_disk), 1.0e-8) / Float64(P_ref))
    )

    condensed_H2O = mix_cfg.active && (T <= mix_cfg.T_cond_H2O * p_factor)
    condensed_NH3 = mix_cfg.active && (T <= mix_cfg.T_cond_NH3 * p_factor)
    condensed_CO2 = mix_cfg.active && (T <= mix_cfg.T_cond_CO2 * p_factor)
    condensed_H2S = mix_cfg.active && (T <= mix_cfg.T_cond_H2S * p_factor)
    condensed_CH4 = mix_cfg.active && (T <= mix_cfg.T_cond_CH4 * p_factor)
    condensed_CO = mix_cfg.active && (T <= mix_cfg.T_cond_CO * p_factor)
    condensed_N2 = mix_cfg.active && (T <= mix_cfg.T_cond_N2 * p_factor)
    condensed_PH3 = mix_cfg.active && (T <= mix_cfg.T_cond_PH3 * p_factor)

    X_ice_H2O = condensed_H2O ? Float64(mix_cfg.X_ice_H2O) : 0.0
    X_ice_NH3 = condensed_NH3 ? Float64(mix_cfg.X_ice_NH3) : 0.0
    X_ice_CO2 = condensed_CO2 ? Float64(mix_cfg.X_ice_CO2) : 0.0
    X_ice_H2S = condensed_H2S ? Float64(mix_cfg.X_ice_H2S) : 0.0
    X_ice_CH4 = condensed_CH4 ? Float64(mix_cfg.X_ice_CH4) : 0.0
    X_ice_CO = condensed_CO ? Float64(mix_cfg.X_ice_CO) : 0.0
    X_ice_N2 = condensed_N2 ? Float64(mix_cfg.X_ice_N2) : 0.0
    X_ice_PH3 = condensed_PH3 ? Float64(mix_cfg.X_ice_PH3) : 0.0

    f_refr_C = refr_cfg.active ? Float64(refr_cfg.f_refr_C) : 0.0
    f_refr_S = refr_cfg.active ? Float64(refr_cfg.f_refr_S) : 0.0
    f_refr_N = refr_cfg.active ? Float64(refr_cfg.f_refr_N) : 0.0
    f_refr_P = refr_cfg.active ? Float64(refr_cfg.f_refr_P) : 0.0
    f_refr_H = refr_cfg.active ? Float64(refr_cfg.f_refr_H) : 0.0

    return (;
        condensed_H2O,
        condensed_NH3,
        condensed_CO2,
        condensed_H2S,
        condensed_CH4,
        condensed_CO,
        condensed_N2,
        condensed_PH3,
        X_ice_H2O,
        X_ice_NH3,
        X_ice_CO2,
        X_ice_H2S,
        X_ice_CH4,
        X_ice_CO,
        X_ice_N2,
        X_ice_PH3,
        f_refr_C,
        f_refr_S,
        f_refr_N,
        f_refr_P,
        f_refr_H,
    )
end

"""
Advance planetesimal accretion boundary with multi-component volatile ices and refractory phases.

$(SIGNATURES)

# Parameters
- `R_current`: Current planetesimal radius [m].
- `delta_R`: Incremental radial growth [m].
- `xm`: Marker x-coordinates [m].
- `ym`: Marker y-coordinates [m].
- `tm`: Marker material type array.
- `tkm`: Marker temperature array [K].
- `phim`: Marker porosity array.
- `XWsolidm0`: Reference solid water content array.
- `hcnspo_props`: Marker HCNSPO properties struct or named tuple.
- `disk_state`: Disk condensation state from `evaluate_disk_volatile_condensation`.

# Keywords
- `xcenter`: Domain x-center coordinate [m] (default: 70000.0).
- `ycenter`: Domain y-center coordinate [m] (default: 70000.0).
- `T_accreted`: Default accreted temperature [K] (default: 150.0).
- `phi_accreted`: Default accreted porosity (default: 0.35).
- `current_time`: Current simulation time [s] (default: 0.0).
- `t_accreted`: Optional marker accretion epoch array.

# Returns
- `Int`: Count of converted markers from sticky air (tm == 3) to rock (tm == 2).
"""
function advance_accretion_boundary_hcnspo!(
    R_current::Real,
    delta_R::Real,
    xm::AbstractVector{<:Real},
    ym::AbstractVector{<:Real},
    tm::AbstractVector{<:Integer},
    tkm::AbstractVector{<:Real},
    phim::AbstractVector{<:Real},
    XWsolidm0::AbstractVector{<:Real},
    hcnspo_props,
    disk_state;
    xcenter::Real=70000.0,
    ycenter::Real=70000.0,
    T_accreted::Real=150.0,
    phi_accreted::Real=0.35,
    XWsolid_accreted::Real=0.40,
    XH2O_accreted::Real=10.0,
    current_time::Real=0.0,
    t_accreted::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::Int
    return advance_accretion_boundary!(
        R_current,
        delta_R,
        xm,
        ym,
        tm,
        tkm,
        phim,
        XWsolidm0,
        nothing,
        nothing;
        xcenter=xcenter,
        ycenter=ycenter,
        T_accreted=T_accreted,
        phi_accreted=phi_accreted,
        XWsolid_accreted=XWsolid_accreted,
        XH2O_accreted=XH2O_accreted,
        current_time=current_time,
        t_accreted=t_accreted,
        hcnspo_props=hcnspo_props,
        disk_state=disk_state,
    )
end
