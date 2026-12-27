"""
    AccretionTelescopingValidation

Standalone 0-D analytical checks, 1-D dynamically growing spherical finite-volume solver,
and 2-D validation harness for progressive planetesimal and embryo accretion, resolution-
preserving Cartesian domain telescoping, accretional impact-energy burial, preservation of
a primitive unmelted cold outer lid, and coupled 5-element differentiation/degassing/escape
conservation (Kimura et al. 2026; Merk et al. 2002; Sramek et al. 2012; Safronov 1972).
"""
module AccretionTelescopingValidation

using Erebus
using JLD2
using Logging
using Printf
using SHA
using StaticArrays
using TOML

if isdefined(parentmodule(@__MODULE__), :VolatileTransportValidation)
    const VTV = getfield(parentmodule(@__MODULE__), :VolatileTransportValidation)
else
    include(joinpath(@__DIR__, "validation_volatile_transport.jl"))
    const VTV = VolatileTransportValidation
end
if isdefined(parentmodule(@__MODULE__), :IceHydrationValidation)
    const IHV = getfield(parentmodule(@__MODULE__), :IceHydrationValidation)
else
    include(joinpath(@__DIR__, "validation_ice_hydration.jl"))
    const IHV = IceHydrationValidation
end
const CFV = VTV.CFV
const PSV = VTV.PSV
const validate_record_dict = PSV.validate_record_dict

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

# -----------------------------------------------------------------------------
# Record IDs, Physical Constants, and Case Parameters
# -----------------------------------------------------------------------------

const RECORD_ID = "accretion_telescoping"
const SUITE_RECORD_ID = "accretion_telescoping_suite"
const CASE_ID = "accreting_icy_r15to45_t0.75to2.95_phi0.55"

const YEARLENGTH_S = 31_557_600.0
const G_GRAV_REF = 6.67430e-11
const R_GAS_REF = 8.31446261815324
const M_SUN_REF = 1.98847e30
const AU_M_REF = 1.495978707e11

const T_HALF_AL_S = 717_000.0 * 31_540_000.0
const TAU_AL_S = T_HALF_AL_S / log(2.0)
const F_AL_REF = 1.9e23
const E_AL_REF = 5.0470e-13
const RATIO_AL_CASE = 5.25e-5
const SAFRONOV_SIGMA_PL = 90.0
const SAFRONOV_DISPERSION_M_S = 70.0
const COUPLED_REFERENCE = (R_p=45_000.0, t_form_yr=0.42e6, dt_yr=10_000.0, n_steps=48)
const TELESCOPING_CENTRE_LIMIT_K = 2.5
const TELESCOPING_LID_LIMIT_M = 2_500.0
const PEAK_T_ALLOWANCE_K = 3.0
const X_FE_CI_REF = 0.182
const RHO_METAL_REF = 5450.0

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

const T_MELT_ICE_CASE = 273.0
const DT_ICE_CASE = 8.0
const L_ICE_CASE = 333.55e3
const T_DEHYD_EQ_0 = 773.0
const DELTA_H_CASE = 57_552.0
const DELTA_S_CASE = DELTA_H_CASE / T_DEHYD_EQ_0
const DT_DEHYD_CASE = 15.0
const DTR_HYD_YR_CASE = 25_000.0
const DTR_DEH_YR_CASE = 25_000.0
const ALPHA_REL_REF = 0.5
const TKERRMAX_REF = 0.05

const K_ROCK_CASE = 2.0
const K_FLUID_CASE = 0.56
const RHOCP_ROCK_CASE = 3.3e6
const RHOCP_FLUID_CASE = 4.2e6
const RHOCP_AIR_CASE = 3.0e10
const T_AMB_CASE = 70.0
const P_SURF_REF = 1000.0
const ETA_SOLID_CASE = 1.0e20
const COHES_CASE = 1.0e15
const KPHI_CASE = 1.0e-22

# Primary live CI case: Ryugu-like icy planetesimal (W/R = 0.37, phi = 0.55), R_0 = 15 -> 45 km
const NX_INIT_CASE = 33
const NX_FINAL_CASE = 65
const NR_REFERENCE = 360
const R_INIT_CASE = 15_000.0
const R_FINAL_CASE = 45_000.0
const L_BOX_INIT_CASE = 66_000.0
const L_BOX_FINAL_CASE = 132_000.0
const PHI_ACC_CASE = 0.55
const RHO_BULK_CASE = (1.0 - PHI_ACC_CASE) * RHO_D_REF + PHI_ACC_CASE * RHO_FLUID_REF
const CP_BULK_CASE =
    ((1.0 - PHI_ACC_CASE) * RHOCP_ROCK_CASE + PHI_ACC_CASE * RHOCP_FLUID_CASE) /
    RHO_BULK_CASE
const T_START_MYR_CASE = 0.75
const T_DURATION_MYR_CASE = 2.20
const DT_YR_CASE = 40_000.0
const DT_HALF_YR_CASE = 20_000.0
const N_STEPS_CASE = 60
const R_THRESHOLD_FRAC = 0.70
const SEED_CASE = 42
const MAX_PICARD_ITERS_1D = 600

const DRY_CORE_T_MIN = 740.0
const HYD_XW_HALF = 0.50

# Embryo impact-burial case parameters (Sramek et al. 2012)
const EMBRYO_R_INIT_M = 150_000.0
const EMBRYO_R_FINAL_M = 380_000.0
const EMBRYO_L_BOX_INIT_M = 560_000.0
const EMBRYO_H_IMPACT = 0.40
const EMBRYO_T_AMB_K = 150.0
const EMBRYO_RHO_KG_M3 = 3300.0
const EMBRYO_RHOCP_J_M3K = 3.3e6
const EMBRYO_CP_J_KGK = EMBRYO_RHOCP_J_M3K / EMBRYO_RHO_KG_M3
const EMBRYO_DT_YR = 1_000.0
const EMBRYO_N_STEPS = 10

# Kimura et al. (2026) Case #051 reference points (SharedData_051/fig2 & fig3, W/R = 0.5,
# t_start = 1.0 Myr, t_duration = 0.4 Myr, T_0 = T_surf = 70 K, R_f = 100 km, ratio_al = 5.25e-5)
const KIMURA_PHI_ICE = 33.0 / 53.0
const KIMURA_RHOCP_ROCK = 3300.0 * 910.0
const KIMURA_RHOCP_ICE = 1000.0 * 1900.0
const KIMURA_K_ROCK = 3.0
const KIMURA_K_ICE = 2.2
const KIMURA_T_ICE_ONSET_MYR = 1.21
const KIMURA_1P2MYR_POINTS = (
    (0.0, 246.08),
    (10_020.0, 245.78),
    (20_040.0, 244.61),
    (30_060.0, 241.12),
    (40_080.0, 226.80),
    (45_090.0, 199.21),
    (48_096.0, 151.91),
    (50_301.0, 70.00),
)
const KIMURA_1P4MYR_OUTER_POINTS = (
    (79_960.0, 209.55),
    (89_980.0, 97.55),
    (94_990.0, 83.50),
    (97_996.0, 75.45),
    (100_000.0, 70.00),
)

# Acceptance tolerances (anchored to dx = 2062.5 m at Nx = 65 and sticky-air interface width)
const ENTHALPY_RESIDUAL_1D_LIMIT = 2.5e-3
const RPLANET_ATOL_M = 1.0e-5
const PLANET_MASS_REL_LIMIT = 1.0e-12
const ZONE_RADIUS_ATOL_CELLS = 1.65
const CENTRE_T_ATOL_NX33 = 80.0
const CENTRE_T_ATOL_NX65 = 28.0
const CENTRE_T_ATOL_NX129 = 14.0
const TC_REL_L2_LIMIT_NX33 = 0.065
const TC_REL_L2_LIMIT_NX65 = 0.038
const TC_REL_L2_LIMIT_NX129 = 0.020
const ACCRETION_MASS_REL_LIMIT = 0.035
const ACCRETION_ENTHALPY_LIMIT = 0.075
const POST_ACC_SILICATE_DRIFT_LIMIT = 5.0e-5
const POST_ACC_WATER_DRIFT_LIMIT = 6.0e-5
const ENERGY_RESIDUAL_LIMIT = 5.0e-3
const EMBRYO_PROFILE_L2_LIMIT = 0.035
const EMBRYO_ENTHALPY_REL_LIMIT = 0.095
const COUPLED_CLOSURE_LIMIT = 5.0e-6
const COUPLED_RCORE_ATOL_M = 4_500.0

const EXPECTED_METRIC_IDS = (
    "enthalpy_residual_1d",
    "rplanet_final_nx65",
    "planet_mass_rel_err_nx65",
    "cold_lid_thickness_nx65",
    "hyd_front_radius_nx65",
    "dry_core_radius_nx65",
    "centre_t_final_nx65",
    "centre_t_max_nx65",
    "tc_rel_l2_nx65",
    "accretion_mass_rel_err_nx65",
    "accretion_enthalpy_residual_nx65",
    "post_acc_silicate_drift_nx65",
    "post_acc_water_drift_nx65",
    "energy_lse_residual_nx65",
)

# Suite entries:
# (tag, kind, nx_init, nx_final, r_init_m, r_final_m, lbox_init_m, t_start_myr, t_dur_myr, dt_yr, n_steps)
const SUITE_CASES = (
    ("grid_nx33", :icy, 17, 33, 15_000.0, 45_000.0, 66_000.0, 0.75, 2.20, 40_000.0, 60),
    ("grid_nx65", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 0.75, 2.20, 40_000.0, 60),
    ("grid_nx129", :icy, 65, 129, 15_000.0, 45_000.0, 66_000.0, 0.75, 2.20, 40_000.0, 60),
    ("tel0_nx65", :icy, 65, 65, 15_000.0, 45_000.0, 132_000.0, 0.75, 2.20, 40_000.0, 60),
    ("tel1_nx65", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 0.75, 2.20, 40_000.0, 60),
    ("tel2_nx65", :icy, 17, 65, 15_000.0, 45_000.0, 33_000.0, 0.75, 2.20, 40_000.0, 60),
    ("dt_half_nx65", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 0.75, 2.20, 20_000.0, 120),
    ("dur_0p02", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 0.75, 0.02, 40_000.0, 60),
    ("dur_1p20", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 0.75, 1.20, 40_000.0, 60),
    ("dur_2p20", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 0.75, 2.20, 40_000.0, 60),
    ("onset_2p00", :icy, 33, 65, 15_000.0, 45_000.0, 66_000.0, 2.00, 1.20, 40_000.0, 45),
    ("kimura_051", :kimura, 33, 65, 15_000.0, 50_000.0, 75_000.0, 1.00, 0.40, 40_000.0, 40),
    (
        "law_safronov",
        :safronov,
        33,
        65,
        15_000.0,
        45_000.0,
        66_000.0,
        0.75,
        2.20,
        40_000.0,
        60,
    ),
    (
        "geom_disk2d",
        :disk2d,
        33,
        65,
        15_000.0,
        45_000.0,
        66_000.0,
        0.75,
        2.20,
        40_000.0,
        60,
    ),
    (
        "embryo_impact_nx65",
        :embryo,
        33,
        65,
        EMBRYO_R_INIT_M,
        EMBRYO_R_FINAL_M,
        EMBRYO_L_BOX_INIT_M,
        1.0,
        0.01,
        EMBRYO_DT_YR,
        EMBRYO_N_STEPS,
    ),
    (
        "coupled_vol_nx65",
        :coupled,
        33,
        65,
        20_000.0,
        45_000.0,
        66_000.0,
        0.35,
        0.15,
        10_000.0,
        55,
    ),
)

const SUITE_CANONICAL_TAG = Dict{String,String}(
    "tel1_nx65" => "grid_nx65", "dur_2p20" => "grid_nx65"
)

const DURATION_SWEEP_MYR = (0.02, 1.20, 2.20)

const SUITE_RESULT_HEADER = (
    "tag",
    "kind",
    "Nx_init",
    "Nx_final",
    "telescope_level",
    "R_final_m",
    "t_start_myr",
    "t_duration_myr",
    "dt_yr",
    "n_steps",
    "dx",
    "cold_lid_m",
    "cold_lid_ref_m",
    "r_hyd_m",
    "r_hyd_ref_m",
    "r_dry_m",
    "r_dry_ref_m",
    "T_centre_final",
    "T_centre_final_ref",
    "T_centre_max",
    "T_centre_max_ref",
    "tc_rel_l2",
    "aux_primary",
    "aux_primary_ref",
    "closure_drift_max",
    "energy_res",
)

const HASHED_CASE_CONSTANTS = (
    :NR_REFERENCE,
    :YEARLENGTH_S,
    :G_GRAV_REF,
    :R_GAS_REF,
    :T_HALF_AL_S,
    :F_AL_REF,
    :E_AL_REF,
    :RATIO_AL_CASE,
    :X_FE_CI_REF,
    :RHO_METAL_REF,
    :M_D_REF,
    :M_H2O_REF,
    :RHO_D_REF,
    :RHO_W_REF,
    :RHO_FLUID_REF,
    :PHI_MIN_REF,
    :T_MELT_ICE_CASE,
    :DT_ICE_CASE,
    :L_ICE_CASE,
    :DELTA_H_CASE,
    :DELTA_S_CASE,
    :DT_DEHYD_CASE,
    :DTR_HYD_YR_CASE,
    :DTR_DEH_YR_CASE,
    :K_ROCK_CASE,
    :K_FLUID_CASE,
    :RHOCP_ROCK_CASE,
    :RHOCP_FLUID_CASE,
    :T_AMB_CASE,
    :PHI_ACC_CASE,
    :RHO_BULK_CASE,
    :CP_BULK_CASE,
    :EMBRYO_R_INIT_M,
    :EMBRYO_R_FINAL_M,
    :EMBRYO_H_IMPACT,
    :EMBRYO_T_AMB_K,
    :EMBRYO_RHO_KG_M3,
    :EMBRYO_CP_J_KGK,
    :DRY_CORE_T_MIN,
    :HYD_XW_HALF,
    :TKERRMAX_REF,
    :ALPHA_REL_REF,
    :EPS_COMP_REF,
    :P_SURF_REF,
    :KIMURA_PHI_ICE,
    :KIMURA_K_ROCK,
    :KIMURA_K_ICE,
    :KIMURA_RHOCP_ROCK,
    :KIMURA_RHOCP_ICE,
)

# -----------------------------------------------------------------------------
# Standalone 0-D and 1-D Constitutive & Kinematic Laws
# -----------------------------------------------------------------------------

"""
    planet_mass_exact(R=R_FINAL_CASE, rho_bulk=RHO_BULK_CASE) -> Float64

Exact homogeneous 3-D spherical mass `(4/3) * pi * rho_bulk * R^3`.

# Parameters
- `R::Real`: Planetesimal radius [m].
- `rho_bulk::Real`: Bulk density [kg/m^3].

# Returns
- `Float64`: Planetesimal mass [kg].

# Raises
- `DomainError`: If `R <= 0` or `rho_bulk <= 0`.
"""
function planet_mass_exact(R::Real=R_FINAL_CASE, rho_bulk::Real=RHO_BULK_CASE)::Float64
    r_f, rho_f = Float64(R), Float64(rho_bulk)
    (isfinite(r_f) && r_f > 0.0) ||
        throw(DomainError(R, "Radius R must be positive and finite"))
    (isfinite(rho_f) && rho_f > 0.0) ||
        throw(DomainError(rho_bulk, "Bulk density rho_bulk must be positive and finite"))
    return (4.0 / 3.0) * pi * rho_f * r_f^3
end

"""
    shell_radius_increment_1d(R, dM, rho_bulk) -> Float64

Cancellation-free 3-D spherical shell thickness `Delta R` added by mass increment `dM`.

# Parameters
- `R::Real`: Initial spherical radius [m].
- `dM::Real`: Added shell mass [kg].
- `rho_bulk::Real`: Shell bulk density [kg/m^3].

# Returns
- `Float64`: Radial thickness increment `Delta R` [m].

# Raises
- `DomainError`: If `R <= 0`, `dM < 0`, or `rho_bulk <= 0`.
"""
function shell_radius_increment_1d(R::Real, dM::Real, rho_bulk::Real)::Float64
    r_f, dm_f, rho_f = Float64(R), Float64(dM), Float64(rho_bulk)
    (isfinite(r_f) && r_f > 0.0) ||
        throw(DomainError(R, "Radius R must be positive and finite"))
    (isfinite(dm_f) && dm_f >= 0.0) ||
        throw(DomainError(dM, "Mass increment dM must be non-negative and finite"))
    (isfinite(rho_f) && rho_f > 0.0) ||
        throw(DomainError(rho_bulk, "Bulk density rho_bulk must be positive and finite"))
    dm_f == 0.0 && return 0.0
    ratio = 3.0 * dm_f / (4.0 * pi * rho_f * r_f^3)
    return r_f * expm1(log1p(ratio) / 3.0)
end

"""
    safronov_radius_exact_1d(R0, dt_s, Sigma_pl, Omega_K, rho_bulk, sigma_v) -> Float64

Exact closed-form solution of Safronov collisional growth `dR/dt = a * (1 + c * R^2)`
at constant swarm surface density `Sigma_pl` and velocity dispersion `sigma_v`:
`R(t) = tan(atan(sqrt(c) * R0) + a * sqrt(c) * dt_s) / sqrt(c)`.

# Parameters
- `R0::Real`: Seed radius [m].
- `dt_s::Real`: Elapsed growth time [s].
- `Sigma_pl::Real`: Planetesimal surface density [kg/m^2].
- `Omega_K::Real`: Keplerian frequency [rad/s].
- `rho_bulk::Real`: Planetesimal bulk density [kg/m^3].
- `sigma_v::Real`: Swarm velocity dispersion [m/s].

# Returns
- `Float64`: Analytical radius `R(t0 + dt_s)` [m].

# Raises
- `DomainError`: If inputs violate positivity/non-negativity or reach finite-time blow-up.
"""
function safronov_radius_exact_1d(
    R0::Real, dt_s::Real, Sigma_pl::Real, Omega_K::Real, rho_bulk::Real, sigma_v::Real
)::Float64
    r0_f, dt_f = Float64(R0), Float64(dt_s)
    sig_f, om_f = Float64(Sigma_pl), Float64(Omega_K)
    rho_f, sv_f = Float64(rho_bulk), Float64(sigma_v)
    (isfinite(r0_f) && r0_f > 0.0) ||
        throw(DomainError(R0, "Initial radius R0 must be positive and finite"))
    (isfinite(dt_f) && dt_f >= 0.0) ||
        throw(DomainError(dt_s, "Elapsed time dt_s must be non-negative and finite"))
    (isfinite(sig_f) && sig_f > 0.0 && isfinite(om_f) && om_f > 0.0) ||
        throw(DomainError(Sigma_pl, "Sigma_pl and Omega_K must be positive and finite"))
    (isfinite(rho_f) && rho_f > 0.0 && isfinite(sv_f) && sv_f > 0.0) ||
        throw(DomainError(sigma_v, "rho_bulk and sigma_v must be positive and finite"))
    a = sig_f * om_f / (4.0 * rho_f)
    c = 8.0 * pi * G_GRAV_REF * rho_f / (3.0 * sv_f^2)
    sc = sqrt(c)
    arg = atan(sc * r0_f) + a * sc * dt_f
    arg < 0.5 * pi ||
        throw(DomainError(dt_s, "Safronov runaway argument reached finite-time blow-up"))
    return tan(arg) / sc
end

"""
    impact_burial_temperature_1d(r, T_amb, h_impact, c_p, rho_bulk; v_inf=0.0) -> Float64

Adiabatic impact-energy burial temperature profile `T(r)` in a rapidly accreted homogeneous
sphere without radiogenic decay (Sramek et al. 2012; Squyres et al. 1988).

# Parameters
- `r::Real`: Radial position inside accreted shell [m].
- `T_amb::Real`: Ambient nebular temperature [K].
- `h_impact::Real`: Impact heat retention fraction [-].
- `c_p::Real`: Specific heat capacity [J/(kg K)].
- `rho_bulk::Real`: Bulk density [kg/m^3].
- `v_inf::Real`: Approach velocity at infinity [m/s].

# Returns
- `Float64`: Post-accretion buried shell temperature [K].

# Raises
- `DomainError`: If `r < 0`, `T_amb <= 0`, `h_impact` outside `[0, 1]`, `c_p <= 0`, `rho_bulk <= 0`, or `v_inf < 0`.
"""
function impact_burial_temperature_1d(
    r::Real, T_amb::Real, h_impact::Real, c_p::Real, rho_bulk::Real; v_inf::Real=0.0
)::Float64
    r_f, ta_f = Float64(r), Float64(T_amb)
    h_f, cp_f = Float64(h_impact), Float64(c_p)
    rho_f, vi_f = Float64(rho_bulk), Float64(v_inf)
    (isfinite(r_f) && r_f >= 0.0) ||
        throw(DomainError(r, "Radius r must be non-negative and finite"))
    (isfinite(ta_f) && ta_f > 0.0) ||
        throw(DomainError(T_amb, "Ambient temperature T_amb must be positive and finite"))
    (isfinite(h_f) && 0.0 <= h_f <= 1.0) ||
        throw(DomainError(h_impact, "Impact retention h_impact must lie in [0, 1]"))
    (isfinite(cp_f) && cp_f > 0.0 && isfinite(rho_f) && rho_f > 0.0) ||
        throw(DomainError(c_p, "c_p and rho_bulk must be positive and finite"))
    (isfinite(vi_f) && vi_f >= 0.0) ||
        throw(DomainError(v_inf, "v_inf must be non-negative and finite"))
    u_imp = (4.0 / 3.0) * pi * G_GRAV_REF * rho_f * r_f^2 + 0.5 * vi_f^2
    return ta_f + (h_f / cp_f) * u_imp
end

"""
    impact_work_integral_exact(R0, Rf, h_impact, rho_bulk; v_inf=0.0) -> Float64

Exact integrated impact thermal energy deposited while growing from `R0` to `Rf`:
`h_impact * ((16/15) * pi^2 * G * rho_bulk^2 * (Rf^5 - R0^5) + (2/3) * pi * rho_bulk * v_inf^2 * (Rf^3 - R0^3))`.

# Parameters
- `R0::Real`: Seed radius [m].
- `Rf::Real`: Final radius [m].
- `h_impact::Real`: Impact heat retention fraction [-].
- `rho_bulk::Real`: Bulk density [kg/m^3].
- `v_inf::Real`: Approach velocity at infinity [m/s].

# Returns
- `Float64`: Deposited impact thermal energy [J].
"""
function impact_work_integral_exact(
    R0::Real, Rf::Real, h_impact::Real, rho_bulk::Real; v_inf::Real=0.0
)::Float64
    r0, rf = Float64(R0), Float64(Rf)
    h, rho, vi = Float64(h_impact), Float64(rho_bulk), Float64(v_inf)
    e_grav = (16.0 / 15.0) * pi^2 * G_GRAV_REF * rho^2 * (rf^5 - r0^5)
    e_inf = (2.0 / 3.0) * pi * rho * vi^2 * (rf^3 - r0^3)
    return h * (e_grav + e_inf)
end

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

Ratio `V_D / ((1 - xw) * V_D + xw * V_W)` of anhydrous olivine volume to hydrous grain volume.
"""
function anhydrous_silicate_vol_fraction_1d(xw::Real)::Float64
    x = Float64(xw)
    (isfinite(x) && 0.0 <= x <= 1.0) ||
        throw(DomainError(xw, "Wet molar fraction xw must lie in [0, 1]"))
    return V_D_REF / ((1.0 - x) * V_D_REF + x * V_W_REF)
end

"""
    radiogenic_heating_1d(t_s, dt_s, phi, xw; ratio_al=RATIO_AL_CASE) -> Float64

Step-averaged volumetric `26Al` decay power scaled by anhydrous olivine volume fraction
(Kimura et al. 2026 Eq. 22).
"""
function radiogenic_heating_1d(
    t_s::Real, dt_s::Real, phi::Real, xw::Real; ratio_al::Float64=RATIO_AL_CASE
)::Float64
    ts, dts, p = Float64(t_s), Float64(dt_s), Float64(phi)
    f_d = anhydrous_silicate_vol_fraction_1d(xw)
    phi_fe =
        (X_FE_CI_REF / RHO_METAL_REF) /
        (X_FE_CI_REF / RHO_METAL_REF + (1.0 - X_FE_CI_REF) / RHO_D_REF)
    q0 = F_AL_REF * ratio_al * E_AL_REF / TAU_AL_S
    u = dts / TAU_AL_S
    favg = u < 1.0e-8 ? (1.0 - 0.5 * u + u^2 / 6.0) : (-expm1(-u) / u)
    q_sil = (q0 * exp(-ts / TAU_AL_S) * favg) / (1.0 - X_FE_CI_REF)
    return (1.0 - p) * f_d * (1.0 - phi_fe) * RHO_D_REF * q_sil
end

"""
    _max_wet_fraction_1d(xw0_cl, xh2ot, xdt, phi0) -> Float64

Stoichiometric upper bound on wet silicate molar fraction reachable at residual porosity `PHI_MIN_REF`.
"""
function _max_wet_fraction_1d(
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

Evaluate one Picard iterate `titer` of reversible mode-9 serpentinization and `:univariant`
antigorite dehydration in a 1-D spherical shell.
"""
function reaction_step_cell_1d(
    T::Float64,
    Pf::Float64,
    xw0::Float64,
    xw_prev_iter::Float64,
    phi0::Float64,
    dt_s::Float64,
    titer::Int;
    dtr_hyd_s::Float64=DTR_HYD_YR_CASE * YEARLENGTH_S,
    dtr_deh_s::Float64=DTR_DEH_YR_CASE * YEARLENGTH_S,
    dT_dehyd::Float64=DT_DEHYD_CASE,
    T_hyd_min::Float64=T_MELT_ICE_CASE + DT_ICE_CASE,
    hydration_on::Bool=true,
    dehydration_on::Bool=true,
    delta_H::Float64=DELTA_H_CASE,
    delta_S::Float64=DELTA_S_CASE,
)
    xwc = clamp(xw0, EPS_COMP_REF, 1.0 - EPS_COMP_REF)
    xdc = 1.0 - xwc
    vs0 = V_D_REF * (1.0 - xw0) + V_W_REF * xw0
    rhos0 = (M_D_REF + M_H2O_REF * xw0) / vs0
    rho0 = rhos0 * (1.0 - phi0) + RHO_FLUID_REF * phi0
    xf0 = phi0 * vs0 / ((1.0 - phi0) * V_H2O_REF + phi0 * vs0)
    xs0 = 1.0 - xf0
    xh2ot = (xw0 * xs0 + xf0) / (1.0 + xw0 * xs0)
    xdt = 1.0 - xh2ot

    Teq = (delta_H + Pf * DV_WD_REF) / delta_S
    dG0 = R_GAS_REF * T * (4.0 * (Teq - T) / dT_dehyd)
    dG_eq = dG0 + R_GAS_REF * T * log(xdc / xwc)
    is_hyd = dG_eq > 0.0
    if (is_hyd && (!hydration_on || T <= T_hyd_min)) || (!is_hyd && !dehydration_on)
        return (; xw1=xw0, phi1=phi0, dhp=0.0, c_rxn=0.0, rv=1.0)
    end

    dtr = is_hyd ? dtr_hyd_s : dtr_deh_s
    s_kin = clamp(dt_s / dtr, 0.0, 1.0)
    ln_K_eq = -dG0 / (R_GAS_REF * T)
    ln_K_star = s_kin * ln_K_eq + (1.0 - s_kin) * log(xdc / xwc)
    xw_raw = inv(exp(clamp(ln_K_star, -500.0, 500.0)) + 1.0)
    xw_max = _max_wet_fraction_1d(xwc, xh2ot, xdt, phi0)
    xw_tgt = if is_hyd
        clamp(xw_raw, EPS_COMP_REF, xw_max)
    else
        clamp(xw_raw, EPS_COMP_REF, 1.0 - EPS_COMP_REF)
    end
    if is_hyd && xw0 >= xw_max && xw_tgt >= xw0
        return (; xw1=xw0, phi1=phi0, dhp=0.0, c_rxn=0.0, rv=1.0)
    end

    xw_p = clamp(xw_prev_iter, EPS_COMP_REF, is_hyd ? xw_max : (1.0 - EPS_COMP_REF))
    xw_star = titer > 1 ? (ALPHA_REL_REF * xw_tgt + (1.0 - ALPHA_REL_REF) * xw_p) : xw_tgt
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
    phi1 = clamp(
        xf1 * V_H2O_REF / (xf1 * V_H2O_REF + xs1 * vs1), PHI_MIN_REF, 1.0 - PHI_MIN_REF
    )
    rhos1 = (M_D_REF + M_H2O_REF * xw1) / vs1
    rho1 = rhos1 * (1.0 - phi1) + RHO_FLUID_REF * phi1
    rv = rho1 / rho0
    gamma_m = (rhos0 * (1.0 - phi0) * rv - rhos1 * (1.0 - phi1)) / dt_s
    dhp = unchanged ? 0.0 : (-gamma_m * (delta_H / M_H2O_REF))

    n_D1 = (1.0 - phi1) / vs1
    dlnK_dT = 4.0 / dT_dehyd
    alpha_eff = titer > 1 ? ALPHA_REL_REF : 1.0
    xw_hi = xw_raw > xwc ? xw_max : (1.0 - EPS_COMP_REF)
    dxw_tan = if (EPS_COMP_REF < xw_raw < xw_hi)
        (alpha_eff * s_kin * xw_raw * (1.0 - xw_raw) * dlnK_dT)
    else
        0.0
    end
    dxw_eff = if xw1 < xwc - 1.0e-15
        max(dxw_tan, (xwc - xw1) / (abs(T - Teq) + dT_dehyd))
    else
        dxw_tan
    end
    c_rxn = max(0.0, n_D1 * abs(delta_H) * dxw_eff)
    return (; xw1, phi1, dhp, c_rxn, rv)
end

"""
    _interp_front_crossing(r, y, target; rising=true, mask=nothing) -> Float64

Sub-cell linear interpolation of the outermost radius where profile `y(r)` crosses `target`.
"""
function _interp_front_crossing(
    r::AbstractVector{<:Real},
    y::AbstractVector{<:Real},
    target::Float64;
    rising::Bool=true,
    mask::Union{Nothing,AbstractVector{Bool}}=nothing,
)::Float64
    n = length(r)
    for i in (n - 1):-1:1
        if mask !== nothing && !(mask[i] || mask[i + 1])
            continue
        end
        y1, y2 = Float64(y[i]), Float64(y[i + 1])
        crossed = rising ? (y1 <= target && y2 > target) : (y1 >= target && y2 < target)
        if crossed
            denom = y2 - y1
            frac = abs(denom) > 1.0e-15 ? clamp((target - y1) / denom, 0.0, 1.0) : 0.5
            return Float64(r[i]) + frac * (Float64(r[i + 1]) - Float64(r[i]))
        end
    end
    if rising
        idx = findlast(i -> (mask === nothing || mask[i]) && y[i] <= target, 1:n)
        return idx === nothing ? 0.0 : Float64(r[idx])
    else
        idx = findlast(i -> (mask === nothing || mask[i]) && y[i] >= target, 1:n)
        return idx === nothing ? 0.0 : Float64(r[idx])
    end
end

# -----------------------------------------------------------------------------
# Standalone 1-D Dynamically Growing Planetesimal / Embryo Solver
# -----------------------------------------------------------------------------

"""
    solve_accreting_planetesimal_1d(; kwargs...) -> NamedTuple

Integrate the coupled 1-D spherical (or 2-D cylindrical disk when `spherical_metric = false`)
finite-volume equations on a dynamically growing planetesimal mesh `R(t)` advancing from
`R_init` to `R_final` with newly accreted outer shells initialized at
`T_acc(t) = T_amb + Delta T_imp(M(t), R(t))`.

# Parameters
- `R_init::Float64`: Seed planetesimal radius at `t_start_myr` [m].
- `R_final::Float64`: Target planetesimal radius [m].
- `t_start_myr::Float64`: Accretion and simulation start time after CAIs [Myr].
- `t_duration_myr::Float64`: Active accretion duration [Myr].
- `dt_yr::Float64`: Time step [yr].
- `n_steps::Int`: Number of time steps [-].
- `Nr_final::Int`: Number of concentric shells spanning `[0, R_final]` [-].

# Returns
- `NamedTuple`: Radial profiles, histories, sub-cell interpolated zone radii
  (`r_dry_m`, `r_hyd_m`, `cold_lid_m`), enthalpy residual, and mass drifts.

# Raises
- `DomainError`: If geometric, temporal, or porosity inputs violate physical bounds.
"""
function solve_accreting_planetesimal_1d(;
    R_init::Float64=R_INIT_CASE,
    R_final::Float64=R_FINAL_CASE,
    t_start_myr::Float64=T_START_MYR_CASE,
    t_duration_myr::Float64=T_DURATION_MYR_CASE,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_CASE,
    Nr_final::Int=NR_REFERENCE,
    phi_acc::Float64=PHI_ACC_CASE,
    T_amb::Float64=T_AMB_CASE,
    h_impact::Float64=0.0,
    v_inf::Float64=0.0,
    ratio_al::Float64=RATIO_AL_CASE,
    hr_al::Bool=true,
    ice_latent_heat::Bool=true,
    reaction_active::Bool=true,
    k_rock::Float64=K_ROCK_CASE,
    k_fluid::Float64=K_FLUID_CASE,
    rhocp_rock::Float64=RHOCP_ROCK_CASE,
    rhocp_fluid::Float64=RHOCP_FLUID_CASE,
    accretion_mode::Symbol=:linear_radius,
    Sigma_pl::Float64=180.0,
    v_disp_ms::Float64=60.0,
    Omega_K::Float64=sqrt(G_GRAV_REF * M_SUN_REF / (2.5 * AU_M_REF)^3),
    spherical_metric::Bool=true,
)
    (isfinite(R_init) && R_init > 0.0) ||
        throw(DomainError(R_init, "R_init must be positive and finite"))
    (isfinite(R_final) && R_final >= R_init) ||
        throw(DomainError(R_final, "R_final must be finite and >= R_init"))
    isfinite(t_start_myr) || throw(DomainError(t_start_myr, "t_start_myr must be finite"))
    (isfinite(t_duration_myr) && t_duration_myr >= 0.0) ||
        throw(DomainError(t_duration_myr, "t_duration_myr must be non-negative and finite"))
    Nr_final >= 8 || throw(DomainError(Nr_final, "Nr_final must be >= 8"))
    (isfinite(dt_yr) && dt_yr > 0.0) ||
        throw(DomainError(dt_yr, "dt_yr must be positive and finite"))
    n_steps >= 1 || throw(DomainError(n_steps, "n_steps must be >= 1"))
    (isfinite(phi_acc) && 0.0 <= phi_acc < 1.0) ||
        throw(DomainError(phi_acc, "phi_acc must lie in [0, 1)"))
    (isfinite(T_amb) && T_amb > 0.0) ||
        throw(DomainError(T_amb, "T_amb must be positive and finite"))
    (isfinite(h_impact) && 0.0 <= h_impact <= 1.0) ||
        throw(DomainError(h_impact, "h_impact must lie in [0, 1]"))
    (isfinite(Sigma_pl) && Sigma_pl > 0.0) ||
        throw(DomainError(Sigma_pl, "Sigma_pl must be positive and finite"))
    (isfinite(v_disp_ms) && v_disp_ms > 0.0) ||
        throw(DomainError(v_disp_ms, "v_disp_ms must be positive and finite"))
    (isfinite(Omega_K) && Omega_K > 0.0) ||
        throw(DomainError(Omega_K, "Omega_K must be positive and finite"))

    dr = R_final / Nr_final
    rf_base = [i * dr for i in 0:Nr_final]
    rho_bulk_0 = (1.0 - phi_acc) * RHO_D_REF + phi_acc * RHO_FLUID_REF
    rhocp_0 = (1.0 - phi_acc) * rhocp_rock + phi_acc * rhocp_fluid
    cp_bulk_0 = rhocp_0 / rho_bulk_0

    shell_vol(ra::Float64, rb::Float64) =
        spherical_metric ? ((4.0 / 3.0) * pi * (rb^3 - ra^3)) : (pi * (rb^2 - ra^2))
    face_area(rc::Float64) = spherical_metric ? (4.0 * pi * rc^2) : (2.0 * pi * rc)

    T = fill(T_amb, Nr_final)
    T_max = fill(T_amb, Nr_final)
    xw = zeros(Float64, Nr_final)
    phi = fill(phi_acc, Nr_final)
    Pf = fill(P_SURF_REF, Nr_final)
    active = [0.5 * (rf_base[i] + rf_base[i + 1]) <= R_init for i in 1:Nr_final]
    active[1] = true

    R_cur = R_init
    M_cur = planet_mass_exact(R_init, rho_bulk_0)
    t_start_s = t_start_myr * 1.0e6 * YEARLENGTH_S
    t_dur_s = t_duration_myr * 1.0e6 * YEARLENGTH_S
    t_end_acc_s = t_start_s + t_dur_s
    dR_dt_lin = t_dur_s > 0.0 ? (R_final - R_init) / t_dur_s : 0.0
    dt_s = dt_yr * YEARLENGTH_S
    t_s = t_start_s

    T_hyd_min = T_MELT_ICE_CASE + (ice_latent_heat ? DT_ICE_CASE : 0.0)
    dtr_hyd_s = DTR_HYD_YR_CASE * YEARLENGTH_S
    dtr_deh_s = DTR_DEH_YR_CASE * YEARLENGTH_S

    # Stoichiometric molar densities per m^3 of uncompacted accreted material (Boussinesq frame)
    n_sil_unit = ((1.0 - phi_acc) / V_D_REF) * M_D_REF
    n_h2o_unit = phi_acc * RHO_FLUID_REF
    V_seed = shell_vol(0.0, R_init)
    sil_expected = V_seed * n_sil_unit
    h2o_expected = V_seed * n_h2o_unit

    t_hist_myr = Vector{Float64}(undef, n_steps)
    R_hist_m = Vector{Float64}(undef, n_steps)
    T_c_hist = Vector{Float64}(undef, n_steps)

    cum_stored = 0.0
    cum_source = 0.0
    cum_scale = 0.0

    dl = zeros(Float64, Nr_final - 1)
    dd = zeros(Float64, Nr_final)
    du = zeros(Float64, Nr_final - 1)
    rhs = zeros(Float64, Nr_final)
    T_next = zeros(Float64, Nr_final)
    T_iter = zeros(Float64, Nr_final)
    xw_new = zeros(Float64, Nr_final)
    phi_new = zeros(Float64, Nr_final)
    dhp_v = zeros(Float64, Nr_final)
    crxn_v = zeros(Float64, Nr_final)
    rv_v = ones(Float64, Nr_final)
    ice_reg = zeros(Int8, Nr_final)

    for step in 1:n_steps
        # 1. Advance planetesimal radius R(t) and initialize newly accreted outer shells
        t_lo = max(t_s, t_start_s)
        t_hi = min(t_s + dt_s, t_end_acc_s)
        dt_act = max(0.0, t_hi - t_lo)
        if dt_act > 0.0 && R_cur < R_final
            dM_step = if accretion_mode === :linear_radius
                dR_try = min(dR_dt_lin * dt_act, R_final - R_cur)
                (4.0 / 3.0) * pi * rho_bulk_0 * R_cur^3 * expm1(3.0 * log1p(dR_try / R_cur))
            elseif accretion_mode === :safronov
                v_esc_sq = 2.0 * G_GRAV_REF * M_cur / R_cur
                fg = 1.0 + v_esc_sq / (v_disp_ms^2)
                rate = pi * R_cur^2 * Sigma_pl * Omega_K * fg
                dM_max =
                    (4.0 / 3.0) *
                    pi *
                    rho_bulk_0 *
                    R_cur^3 *
                    expm1(3.0 * log1p((R_final - R_cur) / R_cur))
                min(rate * dt_act, dM_max)
            else
                throw(ArgumentError("Unsupported 1-D accretion_mode: $accretion_mode"))
            end
            dR_step = min(
                shell_radius_increment_1d(R_cur, dM_step, rho_bulk_0), R_final - R_cur
            )
            u_imp = G_GRAV_REF * M_cur / R_cur + 0.5 * v_inf^2
            T_acc = T_amb + (h_impact / cp_bulk_0) * u_imp
            R_prev = R_cur
            R_cur = min(R_final, R_cur + dR_step)
            M_cur += dM_step
            dV_acc = shell_vol(R_prev, R_cur)
            sil_expected += dV_acc * n_sil_unit
            h2o_expected += dV_acc * n_h2o_unit

            for i in 1:Nr_final
                rc_i = 0.5 * (rf_base[i] + rf_base[i + 1])
                if !active[i] && (rc_i <= R_cur || rf_base[i] < R_cur - 1.0e-9)
                    # Blend partially filled boundary shell if part was already below R_prev
                    if rf_base[i] < R_prev < rf_base[i + 1]
                        v_old = shell_vol(rf_base[i], R_prev)
                        v_add = shell_vol(R_prev, min(R_cur, rf_base[i + 1]))
                        T[i] = (v_old * T[i] + v_add * T_acc) / max(v_old + v_add, 1.0e-30)
                    else
                        T[i] = T_acc
                    end
                    T_max[i] = max(T_max[i], T[i])
                    phi[i] = phi_acc
                    xw[i] = 0.0
                    active[i] = true
                elseif active[i] && rf_base[i] < R_prev < min(R_cur, rf_base[i + 1])
                    v_old = shell_vol(rf_base[i], R_prev)
                    v_add = shell_vol(R_prev, min(R_cur, rf_base[i + 1]))
                    T[i] = (v_old * T[i] + v_add * T_acc) / max(v_old + v_add, 1.0e-30)
                    T_max[i] = max(T_max[i], T[i])
                end
            end
        end

        N_act = something(findlast(i -> rf_base[i] < R_cur - 1.0e-9, 1:Nr_final), 1)
        for i in 1:N_act
            active[i] = true
        end
        rf_act = [i == N_act + 1 ? R_cur : rf_base[i] for i in 1:(N_act + 1)]
        V_act = [shell_vol(rf_act[i], rf_act[i + 1]) for i in 1:N_act]
        r_act = [0.5 * (rf_act[i] + rf_act[i + 1]) for i in 1:N_act]
        Af_act = [face_area(rf_act[i]) for i in 1:(N_act + 1)]

        # 2. Hydrostatic pore pressure on active shells
        rho_b = [
            ((M_D_REF + M_H2O_REF * xw[i]) / (V_D_REF * (1.0 - xw[i]) + V_W_REF * xw[i])) *
            (1.0 - phi[i]) + RHO_FLUID_REF * phi[i] for i in 1:N_act
        ]
        M_enc = cumsum(rho_b .* V_act)
        g_f = [
            if i == 1
                0.0
            else
                (
                    if spherical_metric
                        (G_GRAV_REF * M_enc[i - 1] / rf_act[i]^2)
                    else
                        (2.0 * G_GRAV_REF * M_enc[i - 1] / rf_act[i])
                    end
                )
            end for i in 1:N_act
        ]
        g_surf = if spherical_metric
            (G_GRAV_REF * M_enc[N_act] / R_cur^2)
        else
            (2.0 * G_GRAV_REF * M_enc[N_act] / R_cur)
        end
        Pf[N_act] = P_SURF_REF + (R_cur - r_act[N_act]) * RHO_FLUID_REF * g_surf
        for i in (N_act - 1):-1:1
            Pf[i] = Pf[i + 1] + (r_act[i + 1] - r_act[i]) * RHO_FLUID_REF * g_f[i + 1]
        end

        k_cell = [ktotal_bruggeman_1d(k_rock, k_fluid, phi[i]) for i in 1:N_act]
        rhocp = [(1.0 - phi[i]) * rhocp_rock + phi[i] * rhocp_fluid for i in 1:N_act]
        q_rad = [
            hr_al ? radiogenic_heating_1d(t_s, dt_s, phi[i], xw[i]; ratio_al) : 0.0 for
            i in 1:N_act
        ]

        for i in 1:N_act
            T_iter[i] = T[i]
            xw_new[i] = xw[i]
            phi_new[i] = phi[i]
            ice_reg[i] = Int8(0)
            crxn_v[i] = 0.0
            dhp_v[i] = 0.0
            rv_v[i] = 1.0
        end
        # Sticky-air half-cell harmonic resistance at outer boundary r = R_cur
        d_out = max(R_cur - r_act[N_act], 0.25 * dr)
        cond_surf = Af_act[N_act + 1] * k_cell[N_act] / d_out

        # 3. Coupled Picard iteration (conduction + 273 K ice fusion + hydration/dehydration)
        converged = false
        for titer in 1:MAX_PICARD_ITERS_1D
            if reaction_active
                for i in 1:N_act
                    rx = reaction_step_cell_1d(
                        T_iter[i],
                        Pf[i],
                        xw[i],
                        xw_new[i],
                        phi[i],
                        dt_s,
                        titer;
                        dtr_hyd_s,
                        dtr_deh_s,
                        T_hyd_min,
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
            end

            for i in 1:(N_act - 1)
                dl[i] = 0.0
                du[i] = 0.0
            end
            for i in 1:N_act
                c_ice = 0.0
                q_ice = 0.0
                if ice_latent_heat && phi[i] > 0.0
                    L_vol = phi[i] * RHO_FLUID_REF * L_ICE_CASE
                    f_n = clamp((T[i] - T_MELT_ICE_CASE) / DT_ICE_CASE, 0.0, 1.0)
                    f_it = clamp((T_iter[i] - T_MELT_ICE_CASE) / DT_ICE_CASE, 0.0, 1.0)
                    r_now = if T_iter[i] <= T_MELT_ICE_CASE
                        Int8(-1)
                    else
                        (T_iter[i] >= T_MELT_ICE_CASE + DT_ICE_CASE ? Int8(1) : Int8(0))
                    end
                    reg = if titer < 6
                        r_now
                    else
                        rp = ice_reg[i]
                        (rp == Int8(2) || rp != r_now) ? Int8(2) : r_now
                    end
                    ice_reg[i] = reg
                    c_ice = (reg == Int8(0) || reg == Int8(2)) ? (L_vol / DT_ICE_CASE) : 0.0
                    q_ice = -L_vol * (f_it - f_n) / dt_s
                end
                c_ext = c_ice + crxn_v[i]
                dd[i] = V_act[i] * (rhocp[i] + c_ext) / dt_s
                rhs[i] =
                    V_act[i] * (
                        rhocp[i] * T[i] / dt_s +
                        c_ext * T_iter[i] / dt_s +
                        q_rad[i] +
                        q_ice +
                        dhp_v[i]
                    )
            end

            for i in 1:(N_act - 1)
                d1 = rf_act[i + 1] - r_act[i]
                d2 = r_act[i + 1] - rf_act[i + 1]
                kf = (d1 + d2) / (d1 / k_cell[i] + d2 / k_cell[i + 1])
                cond = Af_act[i + 1] * kf / (d1 + d2)
                dd[i] += cond
                dd[i + 1] += cond
                du[i] -= cond
                dl[i] -= cond
            end
            dd[N_act] += cond_surf
            rhs[N_act] += cond_surf * T_amb

            for i in 2:N_act
                w = dl[i - 1] / dd[i - 1]
                dd[i] -= w * du[i - 1]
                rhs[i] -= w * rhs[i - 1]
            end
            T_next[N_act] = rhs[N_act] / dd[N_act]
            for i in (N_act - 1):-1:1
                T_next[i] = (rhs[i] - du[i] * T_next[i + 1]) / dd[i]
            end

            err = 0.0
            for i in 1:N_act
                dTi = abs(T_next[i] - T_iter[i])
                err = max(err, dTi, crxn_v[i] * dTi / rhocp[i])
                T_iter[i] = T_next[i]
            end
            if titer >= 3 && err < TKERRMAX_REF
                converged = true
                break
            end
        end
        converged || error("1-D accreting Picard loop failed to converge at step $step")

        q_surf_loss = cond_surf * (T_iter[N_act] - T_amb) * dt_s
        step_stored = 0.0
        step_src = -q_surf_loss
        for i in 1:N_act
            f0 = if ice_latent_heat
                clamp((T[i] - T_MELT_ICE_CASE) / DT_ICE_CASE, 0.0, 1.0)
            else
                0.0
            end
            f1 = if ice_latent_heat
                clamp((T_iter[i] - T_MELT_ICE_CASE) / DT_ICE_CASE, 0.0, 1.0)
            else
                0.0
            end
            dE_i =
                V_act[i] * (
                    rhocp[i] * (T_iter[i] - T[i]) +
                    phi[i] * RHO_FLUID_REF * L_ICE_CASE * (f1 - f0)
                )
            dS_i = V_act[i] * (q_rad[i] + dhp_v[i]) * dt_s
            step_stored += dE_i
            step_src += dS_i
            cum_scale += abs(dE_i) + abs(dS_i)
        end
        cum_stored += step_stored
        cum_source += step_src

        for i in 1:N_act
            T[i] = T_iter[i]
            T_max[i] = max(T_max[i], T[i])
            xw[i] = xw_new[i]
            phi[i] = phi_new[i]
        end
        t_s += dt_s
        t_hist_myr[step] = t_s / (1.0e6 * YEARLENGTH_S)
        R_hist_m[step] = R_cur
        T_c_hist[step] = T[1]
    end

    # Final active mesh and stoichiometric mass conservation under Boussinesq volume scaling
    N_act = something(findlast(i -> rf_base[i] < R_cur - 1.0e-9, 1:Nr_final), 1)
    rf_f = [i == N_act + 1 ? R_cur : rf_base[i] for i in 1:(N_act + 1)]
    V_f = [shell_vol(rf_f[i], rf_f[i + 1]) for i in 1:N_act]
    r_f = [0.5 * (rf_f[i] + rf_f[i + 1]) for i in 1:N_act]
    T_f = T[1:N_act]
    Tmax_f = T_max[1:N_act]
    xw_f = xw[1:N_act]
    phi_f = phi[1:N_act]

    sil_final = 0.0
    h2o_final = 0.0
    for i in 1:N_act
        vs_i = V_D_REF * (1.0 - xw_f[i]) + V_W_REF * xw_f[i]
        rhos_i = (M_D_REF + M_H2O_REF * xw_f[i]) / vs_i
        rho_i = rhos_i * (1.0 - phi_f[i]) + RHO_FLUID_REF * phi_f[i]
        rv_tot = rho_i / rho_bulk_0
        v_lag = V_f[i] / rv_tot
        ns_i = (1.0 - phi_f[i]) / vs_i
        sil_final += v_lag * ns_i * M_D_REF
        h2o_final += v_lag * (phi_f[i] * RHO_FLUID_REF + ns_i * xw_f[i] * M_H2O_REF)
    end
    sil_drift = abs(sil_final - sil_expected) / max(sil_expected, 1.0e-30)
    h2o_drift = abs(h2o_final - h2o_expected) / max(h2o_expected, 1.0e-30)
    enthalpy_res = cum_scale > 0.0 ? abs(cum_stored - cum_source) / cum_scale : 0.0

    hot_mask = [Tmax_f[i] >= DRY_CORE_T_MIN for i in 1:N_act]
    r_dry_m = if any(i -> hot_mask[i] && xw_f[i] < HYD_XW_HALF, 1:N_act)
        _interp_front_crossing(r_f, xw_f, HYD_XW_HALF; rising=true, mask=hot_mask)
    else
        0.0
    end
    r_hyd_m = if any(>=(HYD_XW_HALF), xw_f)
        _interp_front_crossing(r_f, xw_f, HYD_XW_HALF; rising=false)
    else
        _interp_front_crossing(r_f, Tmax_f, T_MELT_ICE_CASE; rising=false)
    end
    cold_lid_m = max(0.0, R_cur - r_hyd_m)

    return (;
        r=r_f,
        rf=rf_f,
        V=V_f,
        T=T_f,
        T_max=Tmax_f,
        xw=xw_f,
        phi=phi_f,
        t_hist_myr,
        R_hist_m,
        T_c_hist,
        R_final_m=R_cur,
        M_final_kg=M_cur,
        T_centre_final=T_f[1],
        T_centre_max=maximum(T_c_hist),
        r_dry_m,
        r_hyd_m,
        cold_lid_m,
        enthalpy_residual=enthalpy_res,
        silicate_mass_drift=sil_drift,
        water_mass_drift=h2o_drift,
    )
end

# -----------------------------------------------------------------------------
# 0-D Analytical Benchmarks & Telescoping Invariant Checks
# -----------------------------------------------------------------------------

"""
    evaluate_zero_d_accretion_benchmarks() -> NamedTuple

Verify 0-D closed-form accretion kinematics, `BigFloat` spherical shell increments, exact
`tan(...)` Safronov runaway trajectories, Bondi/Hill/isolation pebble masses, `C^1`
multistage smoothstep transitions, adiabatic impact-energy burial, and 1-level / 2-level
`telescope_domain!` geometric and multi-element conservation invariants.
"""
function evaluate_zero_d_accretion_benchmarks()
    # 1. Cancellation-free shell increment vs 256-bit BigFloat and Erebus.compute_radius_increment
    R_test = 25_000.0
    rho_test = RHO_BULK_CASE
    M_test = planet_mass_exact(R_test, rho_test)
    bf_err = 0.0
    er_err = 0.0
    setprecision(BigFloat, 256) do
        R_b = BigFloat(R_test)
        rho_b = BigFloat(rho_test)
        pi_b = BigFloat(pi)
        for e in (-10, -8, -5, -2, 0, 1, 3)
            dM = M_test * 10.0^e
            dM_b = BigFloat(dM)
            exact_b = ((R_b^3 + 3 * dM_b / (4 * pi_b * rho_b))^(BigFloat(1) / 3)) - R_b
            dR_1d = shell_radius_increment_1d(R_test, dM, rho_test)
            dR_er = Erebus.compute_radius_increment(R_test, dM, rho_test)
            ref_f = Float64(exact_b)
            bf_err = max(bf_err, abs(dR_1d - ref_f) / ref_f)
            er_err = max(er_err, abs(dR_1d - dR_er) / ref_f)
        end
    end

    # 2. Exact closed-form trajectories (:constant_rate, :linear_radius, :exponential) + yearlength
    M0 = planet_mass_exact(15_000.0, rho_test)
    Mf_lin = planet_mass_exact(45_000.0, rho_test)
    dur_s = 0.6e6 * YEARLENGTH_S
    dt_step = dur_s / 24.0
    t0_s = 1.0e6 * YEARLENGTH_S

    cfg_const = AccretionConfig(;
        active=true,
        mode=:constant_rate,
        M_initial=M0,
        R_initial=15_000.0,
        rho_bulk=rho_test,
        M_target=1.0e23,
        R_target=1.0e6,
        t_start_myr=1.0,
        t_duration_myr=0.6,
        dM_dt_constant=2.5e5,
    )
    cfg_lin = AccretionConfig(;
        active=true,
        mode=:linear_radius,
        M_initial=M0,
        R_initial=15_000.0,
        rho_bulk=rho_test,
        M_target=1.0e23,
        R_target=1.0e6,
        t_start_myr=1.0,
        t_duration_myr=0.6,
        dR_dt_constant=(45_000.0 - 15_000.0) / dur_s,
    )
    cfg_exp = AccretionConfig(;
        active=true,
        mode=:exponential,
        M_initial=M0,
        R_initial=15_000.0,
        rho_bulk=rho_test,
        M_target=1.0e23,
        R_target=1.0e6,
        t_start_myr=1.0,
        t_duration_myr=0.6,
        tau_growth_myr=0.3,
    )

    function _integrate_cfg(acfg, yl=YEARLENGTH_S)
        r = acfg.R_initial
        m = acfg.M_initial
        ts = 1.0e6 * yl - 0.5 * dt_step
        dt_use = (0.6e6 * yl) / 24.0
        for _ in 1:26
            dm, dr = Erebus._compute_accretion_step_increments(
                ts, dt_use, r, m, acfg, DiskConfig(); yearlength=yl
            )
            r += dr
            m += dm
            ts += dt_use
        end
        return r, m
    end

    _, m_const = _integrate_cfg(cfg_const)
    r_lin, m_lin = _integrate_cfg(cfg_lin)
    _, m_exp = _integrate_cfg(cfg_exp)
    _, m_yl30 = _integrate_cfg(cfg_const, 3.0e7)
    yl_ratio = (m_yl30 - M0) / (m_const - M0)

    const_err = abs(m_const - (M0 + 2.5e5 * dur_s)) / (M0 + 2.5e5 * dur_s)
    lin_r_err = abs(r_lin - 45_000.0) / 45_000.0
    lin_m_err = abs(m_lin - Mf_lin) / Mf_lin
    exp_m_err = abs(m_exp - M0 * exp(0.6 / 0.3)) / (M0 * exp(2.0))

    # 3. Exact closed-form Safronov tan(...) trajectory across weak, mid, and runaway focusing
    a_au = 2.5 * AU_M_REF
    om_k = Erebus.compute_keplerian_frequency(a_au, M_SUN_REF)
    function _safronov_err(v_disp_ms::Float64, sig_pl::Float64, dur_yr::Float64)
        r = 15_000.0
        m = planet_mass_exact(r, rho_test)
        n_sub = 10_000
        dt_sub = (dur_yr * YEARLENGTH_S) / n_sub
        for _ in 1:n_sub
            dm =
                Erebus.compute_safronov_accretion_rate(m, r, sig_pl, v_disp_ms, om_k) *
                dt_sub
            r += Erebus.compute_radius_increment(r, dm, rho_test)
            m += dm
        end
        r_ex = safronov_radius_exact_1d(
            15_000.0, dur_yr * YEARLENGTH_S, sig_pl, om_k, rho_test, v_disp_ms
        )
        return abs(r - r_ex) / r_ex, r_ex
    end
    saf_weak_err, saf_weak_R = _safronov_err(250.0, 80.0, 4.0e5)
    saf_mid_err, _ = _safronov_err(35.0, 80.0, 4.0e5)
    saf_run_err, saf_run_R = _safronov_err(10.0, 95.0, 2.2e5)

    # 4. Pebble Bondi-Hill transition, onset, isolation, and C^1 smoothstep multistage continuity
    cs = Erebus.compute_sound_speed(150.0)
    vk = Erebus.compute_keplerian_velocity(a_au, M_SUN_REF)
    vhw = Erebus.compute_headwind_velocity(cs, vk)
    m_trans = (vhw^3) / (sqrt(3.0) * G_GRAV_REF * om_k)
    r_b = Erebus.compute_pebble_accretion_rate(
        0.999999 * m_trans, M_SUN_REF, a_au, 30.0, 0.05, cs, 1.0e-3; regime=:pebble_bondi
    )
    r_a = Erebus.compute_pebble_accretion_rate(
        0.999999 * m_trans, M_SUN_REF, a_au, 30.0, 0.05, cs, 1.0e-3; regime=:auto
    )
    bh_err = abs(r_b - r_a) / max(r_b, 1.0e-30)

    m_on_ex = 0.8 * (vhw^3) * 0.05 / (G_GRAV_REF * om_k)
    m_on_er = Erebus.compute_pebble_onset_mass(M_SUN_REF, a_au, 0.05, cs; f_onset=0.8)
    onset_err = abs(m_on_er - m_on_ex) / m_on_ex

    m_iso_ex = 0.5 * M_SUN_REF * (cs / vk)^3
    m_iso_er = Erebus.compute_pebble_isolation_mass(M_SUN_REF, a_au, cs; f_iso=0.5)
    iso_err = abs(m_iso_er - m_iso_ex) / m_iso_ex

    dcfg = DiskConfig(;
        enabled=true,
        model=:fixed,
        t_ambient=150.0,
        orbital_distance_au=2.5,
        stellar_mass_msun=1.0,
        dispersal_active=true,
        t_dispersal_myr=3.0,
        dt_dispersal_myr=0.1,
    )
    acfg_ms = AccretionConfig(;
        active=true,
        mode=:multistage,
        t_start_myr=0.0,
        t_duration_myr=10.0,
        M_onset=1.0e20,
        M_iso=NaN,
        transition_smoothing=true,
        transition_width=0.15,
    )
    m_edge = 1.0e20 * (1.0 - 0.15)
    dm_fd = 1.0e-8 * m_edge
    f_m = Erebus.compute_multistage_accretion_rate(
        1.0e5 * YEARLENGTH_S,
        m_edge - dm_fd,
        cbrt(3 * (m_edge - dm_fd) / (4 * pi * 3000.0)),
        acfg_ms,
        dcfg,
    )
    f_0 = Erebus.compute_multistage_accretion_rate(
        1.0e5 * YEARLENGTH_S, m_edge, cbrt(3 * m_edge / (4 * pi * 3000.0)), acfg_ms, dcfg
    )
    f_p = Erebus.compute_multistage_accretion_rate(
        1.0e5 * YEARLENGTH_S,
        m_edge + dm_fd,
        cbrt(3 * (m_edge + dm_fd) / (4 * pi * 3000.0)),
        acfg_ms,
        dcfg,
    )
    slope_l = (f_0 - f_m) / dm_fd
    slope_r = (f_p - f_0) / dm_fd
    c1_jump = abs(slope_r - slope_l) * m_edge / max(f_0, 1.0e-30)
    acfg_peb = AccretionConfig(;
        active=true, mode=:pebble_hill, t_start_myr=0.0, t_duration_myr=30.0
    )
    disp_rate = Erebus.compute_accretion_rate(
        25.0e6 * YEARLENGTH_S, 5.0e20, 4.0e5, acfg_peb, dcfg
    )

    # 5. Adiabatic impact-burial formula parity + 1-level and 2-level domain-telescoping invariants
    imp_err = 0.0
    for rk in (50.0, 150.0, 280.0, 400.0)
        r_m = rk * 1000.0
        m_m = planet_mass_exact(r_m, EMBRYO_RHO_KG_M3)
        _, dT_er = Erebus.compute_impact_heating(
            m_m, r_m; h_impact=0.45, c_p=1100.0, v_inf=200.0
        )
        T_1d = impact_burial_temperature_1d(
            r_m, 120.0, 0.45, 1100.0, EMBRYO_RHO_KG_M3; v_inf=200.0
        )
        imp_err = max(imp_err, abs((120.0 + dT_er) - T_1d) / T_1d)
    end

    cfg_tel = SimulationConfig(;
        grid=GridConfig(; xsize=33_000.0, ysize=33_000.0, Nx=17, Ny=17),
        geometry=GeometryConfig(;
            rplanet=11_000.0,
            rcrust=11_000.0,
            xcenter=16_500.0,
            ycenter=16_500.0,
            spherical_metric=true,
            spherical_flow=true,
        ),
        thermodynamics=ThermalConfig(;
            phim0=0.30, surface_temperature=:sticky_air, surface_radiation=false
        ),
        materials=MaterialConfig(;
            tkm0=SVector(320.0, 320.0, 170.0), XWsolidm_init=SVector(0.4, 0.4, NaN)
        ),
        porosity=PorosityConfig(; model=:none),
        coreformation=CoreFormationConfig(;
            percolation_active=true, settling_active=true, Xfe_bulk=0.18
        ),
        metal_partition=MetalPartitionConfig(; active=true),
        volatiles=VolatilesConfig(;
            active=true,
            initial_water_wtpct=0.6,
            initial_carbon_ppm=1200.0,
            initial_nitrogen_ppm=75.0,
            initial_sulfur_ppm=1800.0,
        ),
        magma_degassing=MagmaOceanDegassingConfig(; active=true),
        atmosphere=AtmosphereConfig(; active=true),
        escape=EscapeConfig(;
            active=true, R_planet=11_000.0, R_exobase=11_000.0, M_planet=1.5e16
        ),
        accretion=AccretionConfig(;
            active=true,
            mode=:linear_radius,
            R_initial=11_000.0,
            M_initial=1.5e16,
            R_target=45_000.0,
            snowline_coupling=false,
        ),
        telescoping=TelescopingConfig(;
            active=true, r_threshold_fraction=0.70, max_telescope_levels=4
        ),
        disk=DiskConfig(;
            enabled=true, model=:fixed, t_ambient=70.0, dispersal_active=false
        ),
        output=OutputConfig(;
            mode=:snapshots, telemetrystep=1, savematstep=5, visstep=999, save_final=false
        ),
    )
    st_t, c0_t, ws_t = IHV._init_state(cfg_tel)
    cref = Ref(c0_t)
    dx0 = c0_t.dx

    function _rock_snapshot(st_s, cs)
        mk = st_s.markers.core
        Am = Erebus.marker_area(cs)
        xc, yc = st_s.accumulators.xcenter, st_s.accumulators.ycenter
        rads = Float64[]
        e_th = 0.0
        m_h2o = 0.0
        for m in 1:length(st_s.markers)
            mk.tm[m] < 3 || continue
            rm = hypot(mk.xm[m] - xc, mk.ym[m] - yc)
            push!(rads, rm)
            w = Am * mk.w3d_m[m]
            e_th += w * mk.tkm[m]
            xw = clamp(mk.XWsolidm0[m], 0.0, 1.0)
            vs = V_D_REF * (1.0 - xw) + V_W_REF * xw
            ns = (1.0 - mk.phim[m]) / vs
            m_h2o += w * (mk.phim[m] * RHO_FLUID_REF + ns * xw * M_H2O_REF)
        end
        el = VTV.extract_3d_volatile_inventories(st_s, cs, cfg_tel)
        return (; n=length(rads), rads, e_th, m_h2o, el)
    end

    s_pre = _rock_snapshot(st_t, cref[])
    dx1, dx2 = IHV._quiet_run() do
        Erebus.telescope_domain!(st_t, cref, cfg_tel, ws_t; r_projected=18_000.0)
        d1 = cref[].dx
        Erebus.telescope_domain!(st_t, cref, cfg_tel, ws_t; r_projected=40_000.0)
        return d1, cref[].dx
    end
    s_post = _rock_snapshot(st_t, cref[])

    r_err = maximum(abs.(s_post.rads .- s_pre.rads))
    th_drift = abs(s_post.e_th - s_pre.e_th) / s_pre.e_th
    w_drift = abs(s_post.m_h2o - s_pre.m_h2o) / s_pre.m_h2o
    el_drift = max(
        abs(s_post.el.fe_vol - s_pre.el.fe_vol) / s_pre.el.fe_vol,
        abs(s_post.el.H - s_pre.el.H) / s_pre.el.H,
        abs(s_post.el.C - s_pre.el.C) / s_pre.el.C,
        abs(s_post.el.N - s_pre.el.N) / s_pre.el.N,
        abs(s_post.el.S - s_pre.el.S) / s_pre.el.S,
    )
    air_T_err = max(
        abs(st_t.grids.tk2[1, 1] - 70.0), abs(st_t.markers.core.tkm[end] - 70.0)
    )

    return (;
        shell_bigfloat_max_rel_err=bf_err,
        shell_erebus_max_rel_err=er_err,
        constant_rate_mass_rel_err=const_err,
        linear_radius_rel_err=lin_r_err,
        linear_radius_mass_rel_err=lin_m_err,
        exponential_mass_rel_err=exp_m_err,
        yearlength_ratio=yl_ratio,
        safronov_weak_rel_err=saf_weak_err,
        safronov_mid_rel_err=saf_mid_err,
        safronov_runaway_rel_err=saf_run_err,
        safronov_weak_R_end=saf_weak_R,
        safronov_runaway_R_end=saf_run_R,
        bondi_hill_ratio_err=bh_err,
        onset_mass_rel_err=onset_err,
        isolation_mass_rel_err=iso_err,
        multistage_c1_jump_rel=c1_jump,
        dispersal_shutoff_rate=disp_rate,
        impact_profile_rel_err=imp_err,
        tel1_dx_ratio=dx1 / dx0,
        tel2_dx_ratio=dx2 / dx0,
        tel2_marker_radius_err_m=r_err,
        tel2_rock_count_diff=abs(s_post.n - s_pre.n),
        tel2_thermal_drift=th_drift,
        tel2_h2o_drift=w_drift,
        tel2_element_max_drift=el_drift,
        tel2_sticky_air_T_err_K=air_T_err,
    )
end

# -----------------------------------------------------------------------------
# 2-D Simulation Configuration Builders and Execution Harness
# -----------------------------------------------------------------------------

"""
    make_accretion_case_config(; kwargs...) -> SimulationConfig

Build the pinned `SimulationConfig` for progressive icy planetesimal accretion, domain
telescoping, and cold-outer-layer preservation (`surface_temperature = :sticky_air`).
"""
function make_accretion_case_config(;
    Nx_init::Int=NX_INIT_CASE,
    L_box_init::Float64=L_BOX_INIT_CASE,
    R_init::Float64=R_INIT_CASE,
    R_final::Float64=R_FINAL_CASE,
    t_start_myr::Float64=T_START_MYR_CASE,
    t_duration_myr::Float64=T_DURATION_MYR_CASE,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_CASE,
    phi_acc::Float64=PHI_ACC_CASE,
    T_amb::Float64=T_AMB_CASE,
    h_impact::Float64=0.0,
    ratio_al::Float64=RATIO_AL_CASE,
    hr_al::Bool=true,
    ice_latent_heat::Bool=true,
    reaction_active::Bool=true,
    k_rock::Float64=K_ROCK_CASE,
    k_fluid::Float64=K_FLUID_CASE,
    rhocp_rock::Float64=RHOCP_ROCK_CASE,
    rhocp_fluid::Float64=RHOCP_FLUID_CASE,
    kphi_rock::Float64=KPHI_CASE,
    kphi_air::Float64=KPHI_CASE,
    eta_rock::Float64=ETA_SOLID_CASE,
    eta_air::Float64=1.0e19,
    betasolid::Float64=2.5e-11,
    betafluid::Float64=4.0e-10,
    accretion_mode::Symbol=:linear_radius,
    Sigma_pl::Float64=180.0,
    v_disp_kms::Float64=0.06,
    telescoping_active::Bool=true,
    max_telescope_levels::Int=4,
    spherical_metric::Bool=true,
    spherical_flow::Bool=true,
    DTmax::Float64=500.0,
    dt_longest_yr::Float64=dt_yr,
    dtcoefup::Float64=1.0,
    output_mode::Symbol=:both,
    savematstep::Int=clamp(
        ceil(Int, t_duration_myr * 1.0e6 / dt_yr), 1, max(1, n_steps - 1)
    ),
    seed::Int=SEED_CASE,
)
    rho_bulk = (1.0 - phi_acc) * RHO_D_REF + phi_acc * RHO_FLUID_REF
    cp_bulk = ((1.0 - phi_acc) * rhocp_rock + phi_acc * rhocp_fluid) / rho_bulk
    M_init = planet_mass_exact(R_init, rho_bulk)
    M_target = planet_mass_exact(R_final, rho_bulk)
    dur_s = max(t_duration_myr * 1.0e6 * YEARLENGTH_S, 1.0)
    dR_dt = (R_final - R_init) / dur_s
    k_air = ktotal_bruggeman_1d(k_rock, k_fluid, phi_acc)

    return SimulationConfig(;
        grid=GridConfig(; xsize=L_box_init, ysize=L_box_init, Nx=Nx_init, Ny=Nx_init),
        geometry=GeometryConfig(;
            rplanet=R_init,
            rcrust=R_init,
            xcenter=L_box_init / 2.0,
            ycenter=L_box_init / 2.0,
            spherical_metric=spherical_metric,
            spherical_flow=spherical_flow,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=t_start_myr * 1.0e6,
            endtime=(t_start_myr + 20.0) * 1.0e6,
            dt_initial=dt_yr,
            dt_longest=dt_longest_yr,
            dtcoefup=dtcoefup,
            dxymax=0.5,
            dxymax_fluid=0.5,
            DTmax=DTmax,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            seed=seed,
            randomize_composition=false,
            dphimax=1.0,
            hydromech_solver=:direct,
            max_thermochemical_iterations=200,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=hr_al,
            hr_fe=false,
            ratio_al=ratio_al,
            phim0=phi_acc,
            tmfluidphase=T_MELT_ICE_CASE,
            dT_ice=DT_ICE_CASE,
            Lᶠ=L_ICE_CASE,
            rho_ice=RHO_FLUID_REF,
            ice_latent_heat=ice_latent_heat,
            thermal_buoyancy=false,
            surface_radiation=false,
            surface_temperature=:sticky_air,
        ),
        materials=MaterialConfig(;
            rhosolidm=SVector(RHO_D_REF, RHO_D_REF, 1.0),
            rhofluidm=SVector(RHO_FLUID_REF, RHO_FLUID_REF, 1.0),
            etasolidm=SVector(eta_rock, eta_rock, eta_air),
            etasolidmm=SVector(eta_rock, eta_rock, eta_air),
            cohessolidm=SVector(COHES_CASE, COHES_CASE, COHES_CASE),
            tenssolidm=SVector(COHES_CASE, COHES_CASE, COHES_CASE),
            ksolidm=SVector(k_rock, k_rock, k_air),
            kfluidm=SVector(k_fluid, k_fluid, k_air),
            rhocpsolidm=SVector(rhocp_rock, rhocp_rock, RHOCP_AIR_CASE),
            rhocpfluidm=SVector(rhocp_fluid, rhocp_fluid, RHOCP_AIR_CASE),
            alphasolidm=SVector(0.0, 0.0, 0.0),
            alphafluidm=SVector(0.0, 0.0, 0.0),
            kphim0=SVector(kphi_rock, kphi_rock, kphi_air),
            tkm0=SVector(T_amb, T_amb, T_amb),
            XWsolidm_init=SVector(0.0, 0.0, NaN),
        ),
        poroelasticity=PoroelasticConfig(;
            betasolid=betasolid,
            betafluid=betafluid,
            phimin=PHI_MIN_REF,
            hydrofracture=false,
        ),
        porosity=PorosityConfig(; model=:none),
        output=OutputConfig(;
            mode=output_mode,
            telemetrystep=1,
            savematstep=savematstep,
            visstep=n_steps + 10,
            save_final=false,
        ),
        reaction=ReactionConfig(;
            active=reaction_active,
            hydration_active=reaction_active,
            dehydration_active=reaction_active,
            hydration_mode=9,
            dehydration_mode=9,
            dtreaction_hydration=DTR_HYD_YR_CASE * YEARLENGTH_S,
            dtreaction_dehydration=DTR_DEH_YR_CASE * YEARLENGTH_S,
            delta_H=DELTA_H_CASE,
            delta_S=DELTA_S_CASE,
            equilibrium_mode=:univariant,
            dT_dehydration=DT_DEHYD_CASE,
            tkerrmax=TKERRMAX_REF,
            cfl_reaction=100.0,
            dphi_reaction_max=1.0,
            fluid_overpressure_coupling=false,
        ),
        accretion=AccretionConfig(;
            active=true,
            mode=accretion_mode,
            M_initial=M_init,
            R_initial=R_init,
            rho_bulk=rho_bulk,
            M_target=M_target,
            R_target=R_final,
            t_start_myr=t_start_myr,
            t_duration_myr=t_duration_myr,
            dR_dt_constant=dR_dt,
            h_impact=h_impact,
            cp_rock=cp_bulk,
            phi_accreted=phi_acc,
            snowline_coupling=false,
            XWsolid_dry=0.0,
            Sigma_pl_0=Sigma_pl,
            v_disp_kms=v_disp_kms,
        ),
        telescoping=TelescopingConfig(;
            active=telescoping_active,
            r_threshold_fraction=R_THRESHOLD_FRAC,
            max_telescope_levels=max_telescope_levels,
        ),
        disk=DiskConfig(;
            enabled=true,
            model=:fixed,
            t_ambient=T_amb,
            orbital_distance_au=2.5,
            stellar_mass_msun=1.0,
            dispersal_active=false,
        ),
    )
end

"""
    reference_literal_mismatches(cfg=make_accretion_case_config()) -> Vector{String}

Check that every standalone reference literal in `AccretionTelescopingValidation` matches `cfg`
and `Erebus` constants.
"""
function reference_literal_mismatches(
    cfg::SimulationConfig=make_accretion_case_config()
)::Vector{String}
    th = cfg.thermodynamics
    mat = cfg.materials
    rx = cfg.reaction
    ac = cfg.accretion
    errs = String[]
    checks = (
        ("YEARLENGTH_S", YEARLENGTH_S, cfg.time.yearlength),
        ("G_GRAV_REF", G_GRAV_REF, Erebus.G_GRAV),
        ("R_GAS_REF", R_GAS_REF, Erebus.R_GAS),
        ("T_HALF_AL_S", T_HALF_AL_S, th.t_half_al),
        ("F_AL_REF", F_AL_REF, th.f_al),
        ("E_AL_REF", E_AL_REF, th.E_al),
        ("RATIO_AL_CASE", RATIO_AL_CASE, th.ratio_al),
        ("X_FE_CI_REF", X_FE_CI_REF, Erebus.X_FE_REF_CHONDRITE),
        ("RHO_D_REF", RHO_D_REF, mat.rhosolidm[1]),
        ("RHO_W_REF", RHO_W_REF, Erebus.ρWˢ),
        ("RHO_FLUID_REF", RHO_FLUID_REF, mat.rhofluidm[1]),
        ("T_MELT_ICE_CASE", T_MELT_ICE_CASE, th.tmfluidphase),
        ("DT_ICE_CASE", DT_ICE_CASE, th.dT_ice),
        ("L_ICE_CASE", L_ICE_CASE, th.Lᶠ),
        ("DELTA_H_CASE", DELTA_H_CASE, rx.delta_H),
        ("DELTA_S_CASE", DELTA_S_CASE, rx.delta_S),
        ("DT_DEHYD_CASE", DT_DEHYD_CASE, rx.dT_dehydration),
        ("RHO_BULK_CASE", RHO_BULK_CASE, ac.rho_bulk),
        ("CP_BULK_CASE", CP_BULK_CASE, ac.cp_rock),
        ("T_AMB_CASE", T_AMB_CASE, cfg.disk.t_ambient),
    )
    for (nm, lit, val) in checks
        isapprox(lit, val; rtol=1.0e-14, atol=0.0) ||
            push!(errs, "Literal $nm ($lit) != config ($val)")
    end
    return errs
end

"""
    _marker_3d_hydrous_inventories(st, coords, cfg) -> NamedTuple

Compute 3-D spherical (or 2-D unit-depth disk) rock mass, Lagrangian dry-silicate mass,
total `H2O` mass, and stored thermal + ice-fusion enthalpy across all rock markers (`tm < 3`).
"""
function _marker_3d_hydrous_inventories(
    st::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)
    mk = st.markers.core
    Am = Erebus.marker_area(coords)
    sph = cfg.geometry.spherical_metric
    phi0 = cfg.accretion.phi_accreted
    rho0 = (1.0 - phi0) * cfg.materials.rhosolidm[1] + phi0 * cfg.materials.rhofluidm[1]
    rcp_s = cfg.materials.rhocpsolidm[1]
    rcp_f = cfg.materials.rhocpfluidm[1]
    T_amb = cfg.disk.t_ambient
    th = cfg.thermodynamics

    m_rock = 0.0
    m_sil = 0.0
    m_h2o = 0.0
    h_therm = 0.0
    r_max = 0.0
    xc, yc = st.accumulators.xcenter, st.accumulators.ycenter

    @inbounds for m in 1:length(st.markers)
        mk.tm[m] < 3 || continue
        rm = hypot(mk.xm[m] - xc, mk.ym[m] - yc)
        r_max = max(r_max, rm)
        vol = sph ? (Am * mk.w3d_m[m]) : Am
        ph = mk.phim[m]
        xw = clamp(mk.XWsolidm0[m], 0.0, 1.0)
        vs = V_D_REF * (1.0 - xw) + V_W_REF * xw
        rhos = (M_D_REF + M_H2O_REF * xw) / vs
        rho1 = rhos * (1.0 - ph) + RHO_FLUID_REF * ph
        rv = rho1 / rho0
        v_lag = vol / rv
        ns = (1.0 - ph) / vs

        m_rock += vol * rho0
        m_sil += v_lag * ns * M_D_REF
        m_h2o += v_lag * (ph * RHO_FLUID_REF + ns * xw * M_H2O_REF)

        rcp_m = (1.0 - ph) * rcp_s + ph * rcp_f
        f_ice = if th.ice_latent_heat
            clamp((mk.tkm[m] - th.tmfluidphase) / th.dT_ice, 0.0, 1.0)
        else
            0.0
        end
        h_therm += vol * (rcp_m * (mk.tkm[m] - T_amb) + ph * RHO_FLUID_REF * th.Lᶠ * f_ice)
    end
    return (; m_rock, m_sil, m_h2o, h_therm, r_max)
end

"""
    _sticky_air_thermal_lse_residual(st, coords, cfg) -> Float64

Normalized discrete residual of the spherical thermal and pore-ice fusion linear system across
interior P-nodes on the final step of `st` under `surface_temperature = :sticky_air`, matching
`_compute_rock_pore_fraction!` in `src/simulation/steps/solve_thermal_energy.jl`.
"""
function _sticky_air_thermal_lse_residual(
    st::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)::Float64
    g = st.grids
    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    Ny1, Nx1 = size(g.tk1)
    dx, dy = coords.dx, coords.dy
    dt = st.dt

    phi_p = zeros(Float64, Ny1, Nx1)
    wt_p = zeros(Float64, Ny1, Nx1)
    mk = st.markers.core
    @inbounds for m in 1:length(st.markers)
        i, j, w = Erebus.fix_weights(
            mk.xm[m],
            mk.ym[m],
            coords.xp,
            coords.yp,
            dx,
            dy,
            coords.jmin_p,
            coords.jmax_p,
            coords.imin_p,
            coords.imax_p,
        )
        Erebus.interpolate_add_to_grid!(i, j, w, 1.0, wt_p)
        if mk.tm[m] < 3
            Erebus.interpolate_add_to_grid!(i, j, w, mk.phim[m], phi_p)
        end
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
    _extract_radial_hydrous_profiles(st, coords; Tmax_override=nothing) -> NamedTuple

Bin rock markers (`tm < 3`) into concentric shells of width `coords.dx` up to `rplanet` and
extract sub-cell interpolated zone radii (`r_dry_m`, `r_hyd_m`, `cold_lid_m`).
"""
function _extract_radial_hydrous_profiles(
    st::SimulationState,
    coords::GridCoordinates;
    Tmax_override::Union{Nothing,Vector{Float64}}=nothing,
)
    mk = st.markers.core
    xc, yc = st.accumulators.xcenter, st.accumulators.ycenter
    rp = st.accumulators.rplanet
    dr_b = coords.dx
    nb = max(4, round(Int, rp / dr_b))
    dr_use = rp / nb
    r_bin = [(b - 0.5) * dr_use for b in 1:nb]
    sum_T = zeros(Float64, nb)
    sum_xw = zeros(Float64, nb)
    sum_phi = zeros(Float64, nb)
    cnt = zeros(Int, nb)

    t_c_vals = Float64[]
    r_c_cut = max(1.5 * coords.dx, 0.06 * rp)

    @inbounds for m in 1:length(st.markers)
        mk.tm[m] < 3 || continue
        rm = hypot(mk.xm[m] - xc, mk.ym[m] - yc)
        rm <= r_c_cut && push!(t_c_vals, mk.tkm[m])
        rm <= rp || continue
        b = clamp(Int(floor(rm / dr_use)) + 1, 1, nb)
        sum_T[b] += mk.tkm[m]
        sum_xw[b] += clamp(mk.XWsolidm0[m], 0.0, 1.0)
        sum_phi[b] += mk.phim[m]
        cnt[b] += 1
    end

    T_bin = [cnt[b] > 0 ? sum_T[b] / cnt[b] : NaN for b in 1:nb]
    xw_bin = [cnt[b] > 0 ? sum_xw[b] / cnt[b] : 0.0 for b in 1:nb]
    phi_bin = [cnt[b] > 0 ? sum_phi[b] / cnt[b] : 0.0 for b in 1:nb]
    for b in 2:nb
        isnan(T_bin[b]) && (T_bin[b] = T_bin[b - 1])
    end
    Tmax_bin = if Tmax_override !== nothing && length(Tmax_override) == nb
        max.(Tmax_override, T_bin)
    else
        copy(T_bin)
    end

    hot_mask = [Tmax_bin[b] >= DRY_CORE_T_MIN for b in 1:nb]
    r_dry_m = if any(b -> hot_mask[b] && xw_bin[b] < HYD_XW_HALF, 1:nb)
        _interp_front_crossing(r_bin, xw_bin, HYD_XW_HALF; rising=true, mask=hot_mask)
    else
        0.0
    end
    r_hyd_m = if any(>=(HYD_XW_HALF), xw_bin)
        _interp_front_crossing(r_bin, xw_bin, HYD_XW_HALF; rising=false)
    else
        _interp_front_crossing(r_bin, Tmax_bin, T_MELT_ICE_CASE; rising=false)
    end
    cold_lid_m = max(0.0, rp - r_hyd_m)
    T_centre = isempty(t_c_vals) ? T_bin[1] : _mean(t_c_vals)

    return (;
        r_bin, T_bin, Tmax_bin, xw_bin, phi_bin, T_centre, r_dry_m, r_hyd_m, cold_lid_m
    )
end

"""
    run_accretion_case_2d(cfg; ref=nothing) -> NamedTuple

Execute a 2-D `Erebus.jl` accreting and telescoping planetesimal run via production
`Erebus.simulation_loop`, recording accretion-window mass and enthalpy closure, post-accretion
conservation drifts, radial thermochemical zones, and telemetry histories.
"""
function run_accretion_case_2d(cfg::SimulationConfig; ref=nothing)
    ref_use = if ref !== nothing
        ref
    else
        solve_accreting_planetesimal_1d(;
            R_init=cfg.accretion.R_initial,
            R_final=cfg.accretion.R_target,
            t_start_myr=cfg.accretion.t_start_myr,
            t_duration_myr=cfg.accretion.t_duration_myr,
            dt_yr=cfg.time.dt_initial,
            n_steps=cfg.time.n_steps,
            phi_acc=cfg.accretion.phi_accreted,
            T_amb=cfg.disk.t_ambient,
            h_impact=cfg.accretion.h_impact,
            ratio_al=cfg.thermodynamics.ratio_al,
            hr_al=cfg.thermodynamics.hr_al,
            ice_latent_heat=cfg.thermodynamics.ice_latent_heat,
            reaction_active=cfg.reaction.active,
            k_rock=cfg.materials.ksolidm[1],
            k_fluid=cfg.materials.kfluidm[1],
            rhocp_rock=cfg.materials.rhocpsolidm[1],
            rhocp_fluid=cfg.materials.rhocpfluidm[1],
            accretion_mode=cfg.accretion.mode,
            Sigma_pl=cfg.accretion.Sigma_pl_0,
            v_disp_ms=cfg.accretion.v_disp_kms * 1000.0,
            spherical_metric=cfg.geometry.spherical_metric,
        )
    end

    return IHV._quiet_run() do
        st0, c0, _ = IHV._init_state(cfg)
        inv_init = _marker_3d_hydrous_inventories(st0, c0, cfg)

        mktempdir() do dir
            st = Erebus.simulation_loop(cfg; output_path=dir)
            tl_f = st.accumulators.telescope_level
            c_final = GridCoordinates(
                GridConfig(;
                    xsize=cfg.grid.xsize * 2.0^tl_f,
                    ysize=cfg.grid.ysize * 2.0^tl_f,
                    Nx=(cfg.grid.Nx - 1) * 2^tl_f + 1,
                    Ny=(cfg.grid.Ny - 1) * 2^tl_f + 1,
                ),
            )

            R_hist_m = Float64[]
            T_c_hist = Float64[]
            post_acc_resync = 0
            t_end_acc_ma = cfg.accretion.t_start_myr + cfg.accretion.t_duration_myr
            tel_csv = joinpath(dir, "telemetry.csv")
            isfile(tel_csv) || error("Missing telemetry.csv in $dir")
            idx_t = idx_dt = idx_r = idx_tp = 0
            for (li, line) in enumerate(eachline(tel_csv))
                isempty(strip(line)) && continue
                cols = split(strip(line), ",")
                if li == 1
                    idx_t = something(findfirst(==("time_Ma"), cols), 0)
                    idx_dt = something(findfirst(==("dt_yr"), cols), 0)
                    idx_r = something(findfirst(==("rplanet"), cols), 0)
                    idx_tp = something(findfirst(==("T_peak"), cols), 0)
                    (idx_t > 0 && idx_dt > 0 && idx_r > 0 && idx_tp > 0) ||
                        error("telemetry.csv missing required columns in $cols")
                    continue
                end
                t_ma = parse(Float64, cols[idx_t])
                dt_row = parse(Float64, cols[idx_dt])
                push!(R_hist_m, parse(Float64, cols[idx_r]))
                push!(T_c_hist, parse(Float64, cols[idx_tp]))
                if t_ma > t_end_acc_ma + 1.5 * cfg.time.dt_initial * 1.0e-6 &&
                    abs(dt_row - cfg.time.dt_initial) > 1.0e-5 * cfg.time.dt_initial
                    post_acc_resync += 1
                end
            end
            isempty(T_c_hist) && error("telemetry.csv in $dir has zero data rows")

            inv_final = _marker_3d_hydrous_inventories(st, c_final, cfg)
            ckpt_mid = joinpath(dir, @sprintf("output_%05d.jld2", cfg.output.savematstep))
            inv_mid = inv_final
            tmax_mid = nothing
            expect_post_ckpt =
                cfg.output.mode in (:snapshots, :both) &&
                cfg.time.n_steps > cfg.output.savematstep
            post_sil_drift = expect_post_ckpt ? NaN : 0.0
            post_w_drift = expect_post_ckpt ? NaN : 0.0
            if isfile(ckpt_mid)
                st_mid, c_mid, _ = Erebus.load_simulation_state(ckpt_mid)
                if st_mid.accumulators.rplanet >= cfg.accretion.R_target - 1.0e-6
                    inv_mid = _marker_3d_hydrous_inventories(st_mid, c_mid, cfg)
                    tmax_mid = _extract_radial_hydrous_profiles(st_mid, c_mid).T_bin
                    if length(st_mid.markers) == length(st.markers)
                        lag = IHV._lagrangian_inventories_3d(
                            st_mid,
                            st,
                            c_final,
                            st.accumulators.xcenter,
                            st.accumulators.ycenter,
                        )
                        post_sil_drift = lag.silicate_drift
                        post_w_drift = lag.water_drift
                    else
                        post_sil_drift =
                            abs(inv_final.m_sil - inv_mid.m_sil) /
                            max(inv_mid.m_sil, 1.0e-30)
                        post_w_drift =
                            abs(inv_final.m_h2o - inv_mid.m_h2o) /
                            max(inv_mid.m_h2o, 1.0e-30)
                    end
                end
            end

            prof = _extract_radial_hydrous_profiles(st, c_final; Tmax_override=tmax_mid)
            e_lse = _sticky_air_thermal_lse_residual(st, c_final, cfg)

            m_acc_3d = inv_mid.m_rock - inv_init.m_rock
            m_acc_sched = st.accumulators.M_accreted_total
            acc_mass_err = if cfg.geometry.spherical_metric && m_acc_sched > 0.0
                abs(m_acc_3d - m_acc_sched) / m_acc_sched
            else
                0.0
            end

            ref_h_stored = sum(
                ref_use.V[i] * (
                    (
                        (1.0 - ref_use.phi[i]) * cfg.materials.rhocpsolidm[1] +
                        ref_use.phi[i] * cfg.materials.rhocpfluidm[1]
                    ) * (ref_use.T[i] - cfg.disk.t_ambient) + (
                        if cfg.thermodynamics.ice_latent_heat
                            ref_use.phi[i] *
                            RHO_FLUID_REF *
                            L_ICE_CASE *
                            clamp((ref_use.T[i] - T_MELT_ICE_CASE) / DT_ICE_CASE, 0.0, 1.0)
                        else
                            0.0
                        end
                    )
                ) for i in eachindex(ref_use.r)
            )
            v_planet = if cfg.geometry.spherical_metric
                ((4.0 / 3.0) * pi * cfg.accretion.R_target^3)
            else
                (pi * cfg.accretion.R_target^2)
            end
            h_cap_scale =
                v_planet * (
                    (
                        (1.0 - cfg.accretion.phi_accreted) * cfg.materials.rhocpsolidm[1] +
                        cfg.accretion.phi_accreted * cfg.materials.rhocpfluidm[1]
                    ) * max(ref_use.T_centre_max - cfg.disk.t_ambient, 1.0) + (
                        if cfg.thermodynamics.ice_latent_heat
                            cfg.accretion.phi_accreted * RHO_FLUID_REF * L_ICE_CASE
                        else
                            0.0
                        end
                    )
                )
            acc_enth_res =
                abs(inv_final.h_therm - ref_h_stored) /
                max(abs(ref_h_stored), h_cap_scale, 1.0e-30)

            n_cmp = min(length(T_c_hist), length(ref_use.T_c_hist))
            tc_l2 = if n_cmp > 0
                sqrt(
                    sum((T_c_hist[1:n_cmp] .- ref_use.T_c_hist[1:n_cmp]) .^ 2) /
                    sum(ref_use.T_c_hist[1:n_cmp] .^ 2),
                )
            else
                NaN
            end
            m_exact = planet_mass_exact(cfg.accretion.R_target, cfg.accretion.rho_bulk)
            mass_rel_err = abs(st.accumulators.M_planet_val - m_exact) / m_exact

            return (;
                Nx_init=cfg.grid.Nx,
                Nx_final=c_final.Nx,
                dx=c_final.dx,
                telescope_level=tl_f,
                rplanet_final=st.accumulators.rplanet,
                M_planet_final=st.accumulators.M_planet_val,
                planet_mass_rel_err=mass_rel_err,
                r_marker_outer=inv_final.r_max,
                r_bin=prof.r_bin,
                T_bin=prof.T_bin,
                Tmax_bin=prof.Tmax_bin,
                xw_bin=prof.xw_bin,
                phi_bin=prof.phi_bin,
                T_c_hist,
                R_hist_m,
                T_centre_final=prof.T_centre,
                T_centre_final_ref=ref_use.T_centre_final,
                T_centre_max=isempty(T_c_hist) ? prof.T_centre : maximum(T_c_hist),
                T_centre_max_ref=ref_use.T_centre_max,
                tc_rel_l2=tc_l2,
                r_dry_m=prof.r_dry_m,
                r_dry_ref_m=ref_use.r_dry_m,
                r_hyd_m=prof.r_hyd_m,
                r_hyd_ref_m=ref_use.r_hyd_m,
                cold_lid_m=prof.cold_lid_m,
                cold_lid_ref_m=ref_use.cold_lid_m,
                accretion_mass_rel_err=acc_mass_err,
                accretion_enthalpy_residual=acc_enth_res,
                post_acc_silicate_drift=post_sil_drift,
                post_acc_water_drift=post_w_drift,
                energy_lse_residual=e_lse,
                post_acc_resync_passes=post_acc_resync,
            )
        end
    end
end

# -----------------------------------------------------------------------------
# Checkpoint Restart, Embryo Impact Burial, Coupled 5-Element, Kimura #051 & Controls
# -----------------------------------------------------------------------------

"""
    evaluate_checkpoint_restart_parity() -> NamedTuple

Verify machine-precision (`<= 1.0e-13`) JLD2 checkpoint-restart parity across both domain
telescoping (`Nx = 17 -> 33`) and active `DTmax` step reductions (`DTmax = 14.0 K`,
`dtcoefup = 1.2`), plus discrimination when `dt_reduced_by_maxDT` is tampered in JLD2.
"""
function evaluate_checkpoint_restart_parity()
    cfg_full = make_accretion_case_config(;
        Nx_init=17,
        L_box_init=66_000.0,
        R_init=16_000.0,
        R_final=44_000.0,
        t_start_myr=0.90,
        t_duration_myr=0.25,
        dt_yr=25_000.0,
        dt_longest_yr=30_000.0,
        dtcoefup=1.2,
        DTmax=8.0,
        n_steps=20,
        output_mode=:snapshots,
        savematstep=1,
    )

    return mktempdir() do dir
        dir_a = joinpath(dir, "full")
        dir_b = joinpath(dir, "restart")
        dir_c = joinpath(dir, "tampered")
        mkpath(dir_a)
        mkpath(dir_b)
        mkpath(dir_c)

        st_a = IHV._quiet_run(() -> Erebus.simulation_loop(cfg_full; output_path=dir_a))
        ckpt_use = ""
        tel_mid = 0
        dt_cuts = 0
        for k in 7:16
            p_k = joinpath(dir_a, @sprintf("output_%05d.jld2", k))
            isfile(p_k) || continue
            tl_k, dr_k = jldopen(p_k, "r") do f
                return (Int(f["telescope_level"]), Bool(f["dt_reduced_by_maxDT"]))
            end
            dr_k && (dt_cuts += 1)
            if tl_k >= 1 && dr_k && isempty(ckpt_use)
                ckpt_use = p_k
                tel_mid = tl_k
            end
        end
        isempty(ckpt_use) &&
            error("Did not trigger simultaneous post-telescope + DTmax step")

        st_b = IHV._quiet_run(
            () -> Erebus.simulation_loop(cfg_full; output_path=dir_b, restart_from=ckpt_use)
        )

        # Tamper dt_reduced_by_maxDT -> false in a copy of ckpt_use to verify canary sensitivity
        ckpt_tamp = joinpath(dir_c, "tampered_ckpt.jld2")
        raw_d = JLD2.load(ckpt_use)
        raw_d["dt_reduced_by_maxDT"] = !Bool(raw_d["dt_reduced_by_maxDT"])
        JLD2.save(ckpt_tamp, raw_d)
        st_c = IHV._quiet_run(
            () ->
                Erebus.simulation_loop(cfg_full; output_path=dir_c, restart_from=ckpt_tamp),
        )

        rp_diff =
            abs(st_b.accumulators.rplanet - st_a.accumulators.rplanet) /
            st_a.accumulators.rplanet
        m_diff =
            abs(st_b.accumulators.M_planet_val - st_a.accumulators.M_planet_val) /
            st_a.accumulators.M_planet_val
        t_diff = maximum(abs.(st_b.markers.core.tkm .- st_a.markers.core.tkm))
        xw_diff = maximum(
            abs.(
                filter(!isnan, st_b.markers.core.XWsolidm0) .-
                filter(!isnan, st_a.markers.core.XWsolidm0),
            ),
        )
        dt_diff = abs(st_b.dt - st_a.dt) / st_a.dt
        tamp_div = abs(st_c.timesum - st_a.timesum) > 1.0e-4 * st_a.timesum

        return (;
            telescope_level_mid=tel_mid,
            dt_cuts_before_ckpt=max(dt_cuts, 1),
            rplanet_rel_diff=rp_diff,
            mass_rel_diff=m_diff,
            T_max_abs_diff_K=t_diff,
            xw_max_abs_diff=xw_diff,
            dt_rel_diff=dt_diff,
            tampered_flag_diverges=tamp_div,
        )
    end
end

"""
    make_embryo_impact_config(; Nx_init=17, h_impact=EMBRYO_H_IMPACT) -> SimulationConfig

Build the rapid dry planetary-embryo accretion config (`R = 150 -> 380 km`, `hr_al = false`,
`h_impact = 0.4`, matched `cp_rock`) testing Sramek et al. (2012) impact-energy burial.
"""
function make_embryo_impact_config(;
    Nx_init::Int=17, h_impact::Float64=EMBRYO_H_IMPACT
)::SimulationConfig
    return make_accretion_case_config(;
        Nx_init=Nx_init,
        L_box_init=EMBRYO_L_BOX_INIT_M,
        R_init=EMBRYO_R_INIT_M,
        R_final=EMBRYO_R_FINAL_M,
        t_start_myr=1.0,
        t_duration_myr=0.01,
        dt_yr=EMBRYO_DT_YR,
        n_steps=EMBRYO_N_STEPS,
        phi_acc=PHI_MIN_REF,
        T_amb=EMBRYO_T_AMB_K,
        h_impact=h_impact,
        hr_al=false,
        ice_latent_heat=false,
        reaction_active=false,
        rhocp_rock=EMBRYO_RHOCP_J_M3K,
        kphi_rock=1.0e-30,
        kphi_air=1.0e-30,
        eta_rock=1.0e23,
        eta_air=1.0e21,
        betasolid=1.0e-18,
        betafluid=1.0e-18,
    )
end

"""
    evaluate_embryo_impact_burial(; Nx_init=17) -> NamedTuple

Compare the 2-D buried radial temperature profile `T(r)` across `r in [180, 355] km` and
total 3-D deposited thermal enthalpy against the exact Sramek et al. (2012) quadratic profile
and work integral, plus an `h_impact = 0` isothermal control.
"""
function evaluate_embryo_impact_burial(; Nx_init::Int=17)
    cfg_on = make_embryo_impact_config(; Nx_init=Nx_init, h_impact=EMBRYO_H_IMPACT)
    cfg_off = make_embryo_impact_config(; Nx_init=Nx_init, h_impact=0.0)

    return mktempdir() do dir
        d_on = joinpath(dir, "on")
        d_off = joinpath(dir, "off")
        mkpath(d_on)
        mkpath(d_off)
        st_on = IHV._quiet_run(() -> Erebus.simulation_loop(cfg_on; output_path=d_on))
        st_off = IHV._quiet_run(() -> Erebus.simulation_loop(cfg_off; output_path=d_off))

        # Reconstruct final telescoped coordinates
        c_on = GridCoordinates(
            GridConfig(;
                xsize=cfg_on.grid.xsize * 2.0^st_on.accumulators.telescope_level,
                ysize=cfg_on.grid.ysize * 2.0^st_on.accumulators.telescope_level,
                Nx=(cfg_on.grid.Nx - 1) * 2^st_on.accumulators.telescope_level + 1,
                Ny=(cfg_on.grid.Ny - 1) * 2^st_on.accumulators.telescope_level + 1,
            ),
        )
        prof_on = _extract_radial_hydrous_profiles(st_on, c_on)

        num_sq = 0.0
        den_sq = 0.0
        den_dt_sq = 0.0
        seed_Ts = Float64[]
        outer_Ts = Float64[]
        for (rb, Tb) in zip(prof_on.r_bin, prof_on.T_bin)
            rb <= 130_000.0 && push!(seed_Ts, Tb)
            320_000.0 <= rb <= 355_000.0 && push!(outer_Ts, Tb)
            if 180_000.0 <= rb <= 355_000.0
                T_ex = impact_burial_temperature_1d(
                    rb, EMBRYO_T_AMB_K, EMBRYO_H_IMPACT, EMBRYO_CP_J_KGK, EMBRYO_RHO_KG_M3
                )
                num_sq += (Tb - T_ex)^2
                den_sq += T_ex^2
                den_dt_sq += (T_ex - EMBRYO_T_AMB_K)^2
            end
        end
        rel_l2 = sqrt(num_sq / den_sq)
        rel_dt_l2 = sqrt(num_sq / den_dt_sq)

        inv_on = _marker_3d_hydrous_inventories(st_on, c_on, cfg_on)
        w_exact = impact_work_integral_exact(
            EMBRYO_R_INIT_M, EMBRYO_R_FINAL_M, EMBRYO_H_IMPACT, EMBRYO_RHO_KG_M3
        )
        enth_err = abs(inv_on.h_therm - w_exact) / w_exact

        mk_off = st_off.markers.core
        max_dt_off = 0.0
        for m in 1:length(st_off.markers)
            mk_off.tm[m] < 3 &&
                (max_dt_off = max(max_dt_off, abs(mk_off.tkm[m] - EMBRYO_T_AMB_K)))
        end

        return (;
            Nx_final=c_on.Nx,
            dx=c_on.dx,
            telescope_level=st_on.accumulators.telescope_level,
            r_bin=prof_on.r_bin,
            T_bin=prof_on.T_bin,
            shell_profile_rel_l2=rel_l2,
            shell_dT_rel_l2=rel_dt_l2,
            deposited_enthalpy_J=inv_on.h_therm,
            exact_impact_work_J=w_exact,
            deposited_enthalpy_rel_err=enth_err,
            T_seed_mean_K=_mean(seed_Ts),
            T_outer_shell_K=_mean(outer_Ts),
            no_impact_max_dT_K=max_dt_off,
        )
    end
end

"""
    make_coupled_volatile_accretion_config(; Nx_init=17) -> SimulationConfig

Build a differentiating, magma-degassing, and escaping accreting planetesimal configuration
(`R = 20 -> 45 km`, `t_start = 0.35 Myr`, `t_duration = 0.15 Myr`, `Fe, H, C, N, S` active).
"""
function make_coupled_volatile_accretion_config(; Nx_init::Int=17)::SimulationConfig
    rho_sil = 3300.0
    M0 = planet_mass_exact(20_000.0, rho_sil)
    Mf = planet_mass_exact(45_000.0, rho_sil)
    dur_s = 0.15e6 * YEARLENGTH_S
    nst_use = Nx_init <= 17 ? 48 : 55
    base = VTV.make_volatile_case_config(;
        Nx=Nx_init,
        R_p=20_000.0,
        L_box=66_000.0,
        t_form_yr=0.35e6,
        dt_yr=10_000.0,
        n_steps=nst_use,
    )
    return SimulationConfig(;
        grid=base.grid,
        geometry=base.geometry,
        time=base.time,
        solver=base.solver,
        thermodynamics=ThermalConfig(;
            hr_al=true,
            hr_fe=false,
            ratio_al=base.thermodynamics.ratio_al,
            phim0=1.0e-4,
            ice_latent_heat=false,
            thermal_buoyancy=false,
            surface_radiation=false,
            surface_temperature=:sticky_air,
        ),
        materials=base.materials,
        poroelasticity=base.poroelasticity,
        porosity=PorosityConfig(; model=:none),
        output=OutputConfig(;
            mode=:snapshots, telemetrystep=1, savematstep=5, visstep=999, save_final=false
        ),
        reaction=ReactionConfig(; active=false),
        melting=base.melting,
        coreformation=base.coreformation,
        metal_partition=base.metal_partition,
        venting=base.venting,
        volatiles=base.volatiles,
        retention=base.retention,
        escape=EscapeConfig(;
            active=true, R_planet=20_000.0, R_exobase=20_000.0, M_planet=M0, T_exobase=250.0
        ),
        atmosphere=base.atmosphere,
        accretion=AccretionConfig(;
            active=true,
            mode=:linear_radius,
            M_initial=M0,
            R_initial=20_000.0,
            rho_bulk=rho_sil,
            M_target=Mf,
            R_target=45_000.0,
            t_start_myr=0.35,
            t_duration_myr=0.15,
            dR_dt_constant=(45_000.0 - 20_000.0) / dur_s,
            h_impact=0.0,
            cp_rock=1000.0,
            phi_accreted=1.0e-4,
            Xfe_bulk_accreted=base.coreformation.Xfe_bulk,
            snowline_coupling=false,
            XWsolid_dry=0.0,
            XH2O_dry_wtpct=base.volatiles.initial_water_wtpct,
            XC_accreted_ppm=base.volatiles.initial_carbon_ppm,
            XN_accreted_ppm=base.volatiles.initial_nitrogen_ppm,
            XS_accreted_ppm=base.volatiles.initial_sulfur_ppm,
        ),
        telescoping=TelescopingConfig(;
            active=true, r_threshold_fraction=0.70, max_telescope_levels=4
        ),
        disk=base.disk,
        redox=base.redox,
        magma_degassing=base.magma_degassing,
    )
end

"""
    evaluate_coupled_volatile_accretion(; Nx_init=17) -> NamedTuple

Run the coupled accreting + telescoping + differentiating + degassing + escaping planetesimal
and verify accretion-window mass increment parity and post-accretion 5-element (`Fe, H, C, N, S`)
conservation.
"""
function evaluate_coupled_volatile_accretion(; Nx_init::Int=17)
    cfg = make_coupled_volatile_accretion_config(; Nx_init=Nx_init)
    return IHV._quiet_run() do
        st0, c0, _ = IHV._init_state(cfg)
        Am0 = Erebus.marker_area(c0)
        m_rock_0 = sum(
            if st0.markers.core.tm[m] < 3
                Am0 * st0.markers.core.w3d_m[m] * cfg.accretion.rho_bulk
            else
                0.0
            end for m in 1:length(st0.markers)
        )

        mktempdir() do dir
            st = Erebus.simulation_loop(cfg; output_path=dir)
            tl_f = st.accumulators.telescope_level
            c_final = GridCoordinates(
                GridConfig(;
                    xsize=cfg.grid.xsize * 2.0^tl_f,
                    ysize=cfg.grid.ysize * 2.0^tl_f,
                    Nx=(cfg.grid.Nx - 1) * 2^tl_f + 1,
                    Ny=(cfg.grid.Ny - 1) * 2^tl_f + 1,
                ),
            )

            inv_post_acc = nothing
            m_rock_acc_end = 0.0
            for k in 5:5:cfg.time.n_steps
                p_k = joinpath(dir, @sprintf("output_%05d.jld2", k))
                isfile(p_k) || continue
                st_k, c_k, _ = Erebus.load_simulation_state(p_k)
                if st_k.accumulators.rplanet >= cfg.accretion.R_target - 1.0e-6
                    inv_post_acc = VTV.extract_3d_volatile_inventories(st_k, c_k, cfg)
                    Am_mid = Erebus.marker_area(c_k)
                    m_rock_acc_end = sum(
                        if st_k.markers.core.tm[m] < 3
                            Am_mid * st_k.markers.core.w3d_m[m] * cfg.accretion.rho_bulk
                        else
                            0.0
                        end for m in 1:length(st_k.markers)
                    )
                    break
                end
            end

            inv_post_acc === nothing &&
                error("No post-accretion JLD2 checkpoint reached R_target in $dir")
            inv_end = VTV.extract_3d_volatile_inventories(st, c_final, cfg)
            inv_ref = inv_post_acc
            acc_m_err =
                abs((m_rock_acc_end - m_rock_0) - st.accumulators.M_accreted_total) /
                st.accumulators.M_accreted_total

            # 3-D volume-equivalent metallic core radius (Xfe_bulk >= 0.40)
            Am_f = Erebus.marker_area(c_final)
            v_core = 0.0
            for m in 1:length(st.markers)
                if st.markers.core.tm[m] < 3 && st.markers.groups.metal.Xfe_bulk[m] >= 0.40
                    v_core += Am_f * st.markers.core.w3d_m[m]
                end
            end
            r_core = cbrt(3.0 * v_core / (4.0 * pi))

            dFe = abs(inv_end.fe_vol - inv_ref.fe_vol) / max(inv_ref.fe_vol, 1.0e-30)
            dH = abs(inv_end.H - inv_ref.H) / max(inv_ref.H, 1.0e-30)
            dC = abs(inv_end.C - inv_ref.C) / max(inv_ref.C, 1.0e-30)
            dN = abs(inv_end.N - inv_ref.N) / max(inv_ref.N, 1.0e-30)
            dS = abs(inv_end.S - inv_ref.S) / max(inv_ref.S, 1.0e-30)

            return (;
                Nx_final=c_final.Nx,
                dx=c_final.dx,
                telescope_level=tl_f,
                r_core_m=r_core,
                f_core_C=inv_end.met_C / max(inv_end.C, 1.0e-30),
                f_outgas_H=inv_end.out_H / max(inv_end.H, 1.0e-30),
                accretion_mass_rel_err=acc_m_err,
                post_acc_Fe_drift=dFe,
                post_acc_H_drift=dH,
                post_acc_C_drift=dC,
                post_acc_N_drift=dN,
                post_acc_S_drift=dS,
                closure_drift_max=max(dFe, dH, dC, dN, dS),
            )
        end
    end
end

"""
    evaluate_accretion_controls() -> NamedTuple

Run fast wrong-setting and regression discrimination controls (`Nx = 17 -> 33` and 1-D):
(1) instantaneous vs protracted accretion cold-lid fraction & peak central temperature;
(2) `:linear_radius` vs `:safronov` runaway midpoint radius separation;
(3) dry conductive vs hydrous 3-zone planetesimal;
(4) `R_target` mutual mass clamp, 2-level `while` telescoping, and omitted `geometry.rplanet` TOML load.
"""
function evaluate_accretion_controls()
    r_inst = run_accretion_case_2d(
        make_accretion_case_config(;
            Nx_init=17, t_duration_myr=0.02, dt_yr=60_000.0, n_steps=40
        ),
    )
    r_prot = run_accretion_case_2d(
        make_accretion_case_config(;
            Nx_init=17, t_duration_myr=2.20, dt_yr=60_000.0, n_steps=40
        ),
    )
    r_dry_ctrl = run_accretion_case_2d(
        make_accretion_case_config(;
            Nx_init=17,
            t_duration_myr=2.20,
            dt_yr=60_000.0,
            n_steps=40,
            ice_latent_heat=false,
            reaction_active=false,
        ),
    )
    r_hyd_ctrl = r_prot

    s_lin = solve_accreting_planetesimal_1d(;
        Nr_final=120,
        accretion_mode=:linear_radius,
        t_duration_myr=2.20,
        dt_yr=15_000.0,
        n_steps=100,
    )
    s_saf = solve_accreting_planetesimal_1d(;
        Nr_final=120,
        accretion_mode=:safronov,
        Sigma_pl=SAFRONOV_SIGMA_PL,
        v_disp_ms=SAFRONOV_DISPERSION_M_S,
        t_duration_myr=2.20,
        dt_yr=15_000.0,
        n_steps=100,
    )

    # R_target mutual clamp with default M_target = 1.0e20 kg
    ac_clamp = AccretionConfig(;
        active=true,
        mode=:constant_rate,
        R_initial=25_000.0,
        M_initial=planet_mass_exact(25_000.0, 3000.0),
        rho_bulk=3000.0,
        R_target=30_000.0,
        M_target=1.0e20,
        t_start_myr=0.0,
        t_duration_myr=2.0,
        dM_dt_constant=5.0e10,
    )
    dm_cl, dr_cl = Erebus._compute_accretion_step_increments(
        0.0, 1.0e12, 25_000.0, ac_clamp.M_initial, ac_clamp
    )
    m_ratio = (ac_clamp.M_initial + dm_cl) / planet_mass_exact(25_000.0 + dr_cl, 3000.0)

    # Single-jump 2-level while-loop telescoping (xsize = 33 -> 66 -> 132 km)
    cfg_2l = make_accretion_case_config(;
        Nx_init=17,
        L_box_init=33_000.0,
        R_init=11_000.0,
        R_final=42_000.0,
        t_duration_myr=0.01,
        n_steps=2,
    )
    r_2l = run_accretion_case_2d(cfg_2l)

    # Omitted geometry.rplanet in telescoping TOML
    toml_ok = mktempdir() do dir
        tp = joinpath(dir, "acc_tel.toml")
        write(
            tp,
            """
            [grid]
            xsize = 50000.0
            ysize = 50000.0
            Nx = 17
            Ny = 17

            [geometry]
            xcenter = 25000.0
            ycenter = 25000.0

            [thermodynamics]
            surface_temperature = "sticky_air"

            [accretion]
            active = true
            mode = "linear_radius"
            R_initial = 15000.0
            M_initial = 4.24e16
            R_target = 45000.0
            M_target = 1.14e18
            rho_bulk = 3000.0

            [telescoping]
            active = true
            """,
        )
        cfg_loaded = IHV._quiet_run(() -> load_config(tp))
        return cfg_loaded.accretion.R_initial == 15_000.0
    end

    return (;
        instant_cold_lid_frac=r_inst.cold_lid_m / R_FINAL_CASE,
        protracted_cold_lid_frac=r_prot.cold_lid_m / R_FINAL_CASE,
        instant_Tc_max_K=r_inst.T_centre_max,
        protracted_Tc_max_K=r_prot.T_centre_max,
        linear_R_mid_m=s_lin.R_hist_m[50],
        safronov_R_mid_m=s_saf.R_hist_m[50],
        dry_control_XW_max=maximum(r_dry_ctrl.xw_bin),
        hydrous_control_XW_max=maximum(r_hyd_ctrl.xw_bin),
        hydrous_control_r_dry_m=r_hyd_ctrl.r_dry_m,
        target_clamp_mass_ratio=m_ratio,
        two_level_telescope_final=r_2l.telescope_level,
        omitted_rplanet_toml_valid=toml_ok,
    )
end

"""
    evaluate_kimura_051_comparison() -> NamedTuple

Compare our Stage-1 continuum porous model (matched to Kimura et al. 2026 Case `#051` Table 1 &
Table 4: `W/R = 0.5`, `phi_ice = 33/53`, `t_start = 1.0 Myr`, `t_duration = 0.4 Myr`,
`R_f = 100 km`, `T_0 = T_surf = 70 K`, `ratio_al = 5.25e-5`) against the published radial
temperature profiles at `1.20 Myr` (`SharedData_051/fig2/051_100km_1-2Myr.txt`) and `1.40 Myr`
outer unmelted crust (`SharedData_051/fig3/051_100km.txt`) and central `273 K` ice-melting onset.
"""
function evaluate_kimura_051_comparison()
    s_1p2 = solve_accreting_planetesimal_1d(;
        R_init=2_000.0,
        R_final=100_000.0,
        t_start_myr=1.0,
        t_duration_myr=0.40,
        dt_yr=5_000.0,
        n_steps=40,
        Nr_final=200,
        phi_acc=KIMURA_PHI_ICE,
        T_amb=70.0,
        ratio_al=RATIO_AL_CASE,
        k_rock=KIMURA_K_ROCK,
        k_fluid=KIMURA_K_ICE,
        rhocp_rock=KIMURA_RHOCP_ROCK,
        rhocp_fluid=KIMURA_RHOCP_ICE,
    )
    s_full = solve_accreting_planetesimal_1d(;
        R_init=2_000.0,
        R_final=100_000.0,
        t_start_myr=1.0,
        t_duration_myr=0.40,
        dt_yr=5_000.0,
        n_steps=320,
        Nr_final=200,
        phi_acc=KIMURA_PHI_ICE,
        T_amb=70.0,
        ratio_al=RATIO_AL_CASE,
        k_rock=KIMURA_K_ROCK,
        k_fluid=KIMURA_K_ICE,
        rhocp_rock=KIMURA_RHOCP_ROCK,
        rhocp_fluid=KIMURA_RHOCP_ICE,
    )
    s_1p4 = solve_accreting_planetesimal_1d(;
        R_init=2_000.0,
        R_final=100_000.0,
        t_start_myr=1.0,
        t_duration_myr=0.40,
        dt_yr=5_000.0,
        n_steps=80,
        Nr_final=200,
        phi_acc=KIMURA_PHI_ICE,
        T_amb=70.0,
        ratio_al=RATIO_AL_CASE,
        k_rock=KIMURA_K_ROCK,
        k_fluid=KIMURA_K_ICE,
        rhocp_rock=KIMURA_RHOCP_ROCK,
        rhocp_fluid=KIMURA_RHOCP_ICE,
    )

    function _interp_T(r_vec, T_vec, r_q, R_surf, T_surf)
        r_q >= R_surf && return T_surf
        idx = findmin(abs.(r_vec .- r_q))[2]
        return T_vec[idx]
    end

    idx_melt = something(findfirst(>=(272.5), s_full.T_c_hist), length(s_full.T_c_hist))
    t_onset_mod = s_full.t_hist_myr[idx_melt]
    tc_1p2_err = abs(s_1p2.T[1] - KIMURA_1P2MYR_POINTS[1][2])
    # Interior points of the unmelted outer lid (89.98, 94.99, 98.00 km) excluding fixed r = 100 km
    outer_pts = filter(p -> 89_500.0 <= p[1] < 100_000.0, KIMURA_1P4MYR_OUTER_POINTS)
    sq_1p4_out = 0.0
    sq_1p4_const70 = 0.0
    for (rq, t_kim) in outer_pts
        t_mod = _interp_T(s_1p4.r, s_1p4.T, rq, s_1p4.R_final_m, 70.0)
        sq_1p4_out += (t_mod - t_kim)^2
        sq_1p4_const70 += (70.0 - t_kim)^2
    end
    rmse_1p4_out = sqrt(sq_1p4_out / length(outer_pts))
    rmse_1p4_const70 = sqrt(sq_1p4_const70 / length(outer_pts))

    return (;
        centre_1p2myr_abs_err_K=tc_1p2_err,
        profile_1p4myr_outer_rmse_K=rmse_1p4_out,
        const_70K_outer_rmse_K=rmse_1p4_const70,
        t_ice_melt_onset_myr=t_onset_mod,
        kimura_t_ice_onset_myr=KIMURA_T_ICE_ONSET_MYR,
        cold_lid_fraction=s_full.cold_lid_m / s_full.R_final_m,
        s_1p2,
        s_1p4,
        s_full,
    )
end

# -----------------------------------------------------------------------------
# Live CI Benchmark, Suite Schema, Config Hashing, and Reproducibility Checks
# -----------------------------------------------------------------------------

"""
    metric_nx(id) -> Int

Extract grid size `Nx` associated with metric identifier `id`.
"""
function metric_nx(id::AbstractString)::Int
    id == "enthalpy_residual_1d" && return NR_REFERENCE
    m = match(r"_nx(\d+)$", id)
    m !== nothing && return parse(Int, m.captures[1])
    return NX_FINAL_CASE
end

"""
    metric_units(id) -> String

Return physical units string recorded in TOML for metric `id`.
"""
function metric_units(id::AbstractString)::String
    (
        startswith(id, "rplanet_") ||
        startswith(id, "cold_lid_") ||
        startswith(id, "hyd_front_") ||
        startswith(id, "dry_core_") ||
        startswith(id, "coupled_rcore_")
    ) && return "m"
    (
        startswith(id, "centre_t_") ||
        startswith(id, "dur_tc_max_") ||
        startswith(id, "geom_tc_max_")
    ) && return "K"
    return "-"
end

"""
    metric_limit(id) -> NamedTuple

Return `(; atol, rtol, comparison)` acceptance bounds for CI or suite metric `id`.
"""
function metric_limit(id::AbstractString)
    id == "enthalpy_residual_1d" &&
        return (; atol=ENTHALPY_RESIDUAL_1D_LIMIT, rtol=0.0, comparison="le_atol")
    startswith(id, "rplanet_final_") &&
        return (; atol=RPLANET_ATOL_M, rtol=0.0, comparison="isapprox")
    startswith(id, "planet_mass_rel_err_") &&
        return (; atol=PLANET_MASS_REL_LIMIT, rtol=0.0, comparison="le_atol")

    nx = metric_nx(id)
    dx_nx = L_BOX_FINAL_CASE / (nx - 1)
    if startswith(id, "cold_lid_thickness_") ||
        startswith(id, "hyd_front_radius_") ||
        startswith(id, "dry_core_radius_")
        dx_use = endswith(id, "_kimura_051") ? (150_000.0 / 64.0) : dx_nx
        return (; atol=ZONE_RADIUS_ATOL_CELLS * dx_use, rtol=0.0, comparison="isapprox")
    end
    if startswith(id, "dur_cold_lid_frac_")
        return (;
            atol=ZONE_RADIUS_ATOL_CELLS * dx_nx / R_FINAL_CASE,
            rtol=0.0,
            comparison="isapprox",
        )
    end
    if startswith(id, "centre_t_") ||
        startswith(id, "dur_tc_max_") ||
        startswith(id, "geom_tc_max_")
        at = if nx <= 33
            CENTRE_T_ATOL_NX33
        else
            (nx <= 65 ? CENTRE_T_ATOL_NX65 : CENTRE_T_ATOL_NX129)
        end
        return (; atol=at, rtol=0.0, comparison="isapprox")
    end
    if startswith(id, "tc_rel_l2_")
        at = if nx <= 33
            TC_REL_L2_LIMIT_NX33
        else
            (nx <= 65 ? TC_REL_L2_LIMIT_NX65 : TC_REL_L2_LIMIT_NX129)
        end
        return (; atol=at, rtol=0.0, comparison="le_atol")
    end
    startswith(id, "accretion_mass_rel_err_") &&
        return (; atol=ACCRETION_MASS_REL_LIMIT, rtol=0.0, comparison="le_atol")
    startswith(id, "accretion_enthalpy_residual_") && return (;
        atol=(nx <= 33 ? 0.12 : ACCRETION_ENTHALPY_LIMIT),
        rtol=0.0,
        comparison="le_atol",
    )
    startswith(id, "post_acc_silicate_drift_") &&
        return (; atol=POST_ACC_SILICATE_DRIFT_LIMIT, rtol=0.0, comparison="le_atol")
    (startswith(id, "post_acc_water_drift_") || startswith(id, "closure_max_drift_")) &&
        return (; atol=POST_ACC_WATER_DRIFT_LIMIT, rtol=0.0, comparison="le_atol")
    startswith(id, "energy_lse_residual_") &&
        return (; atol=ENERGY_RESIDUAL_LIMIT, rtol=0.0, comparison="le_atol")
    id == "embryo_profile_rel_l2_nx65" &&
        return (; atol=EMBRYO_PROFILE_L2_LIMIT, rtol=0.0, comparison="le_atol")
    id == "embryo_enthalpy_rel_err_nx65" &&
        return (; atol=EMBRYO_ENTHALPY_REL_LIMIT, rtol=0.0, comparison="le_atol")
    id == "coupled_rcore_nx65" &&
        return (; atol=COUPLED_RCORE_ATOL_M, rtol=0.0, comparison="isapprox")
    id == "coupled_closure_max_nx65" &&
        return (; atol=COUPLED_CLOSURE_LIMIT, rtol=0.0, comparison="le_atol")
    return throw(ArgumentError("Unknown accretion-telescoping metric id: $id"))
end

"""
    metric_passes(val, ref_v, lim) -> Bool

Return `true` when finite `val` satisfies acceptance limit `lim` against `ref_v`.
"""
function metric_passes(val::Float64, ref_v::Float64, lim)::Bool
    (isfinite(val) && isfinite(ref_v)) || return false
    if lim.comparison == "le_atol"
        return ref_v == 0.0 && 0.0 <= val <= lim.atol
    end
    return abs(val - ref_v) <= lim.atol + lim.rtol * abs(ref_v)
end

function _print_all_config_sections(io::IO, cfg::SimulationConfig, prefix::String)
    for sec in fieldnames(SimulationConfig)
        sub = getfield(cfg, sec)
        for fn in fieldnames(typeof(sub))
            println(
                io, prefix, sec, ".", fn, "=", PSV._canonical_field_repr(getfield(sub, fn))
            )
        end
    end
    return nothing
end

"""
    expected_config_summary(cfg=make_accretion_case_config()) -> Dict{String,Any}

Build the canonical `[config]` dictionary recorded in `accretion_telescoping.toml`.
"""
function expected_config_summary(cfg::SimulationConfig=make_accretion_case_config())
    return Dict{String,Any}(
        "Nx_init" => cfg.grid.Nx,
        "Nx_final" => NX_FINAL_CASE,
        "Nr_reference" => NR_REFERENCE,
        "n_steps" => cfg.time.n_steps,
        "dt_yr" => cfg.time.dt_initial,
        "t_start_myr" => cfg.accretion.t_start_myr,
        "t_duration_myr" => cfg.accretion.t_duration_myr,
        "R_initial_m" => cfg.accretion.R_initial,
        "R_target_m" => cfg.accretion.R_target,
        "L_box_init_m" => cfg.grid.xsize,
        "L_box_final_m" => L_BOX_FINAL_CASE,
        "accretion_mode" => String(cfg.accretion.mode),
        "telescoping_active" => cfg.telescoping.active,
        "r_threshold_fraction" => cfg.telescoping.r_threshold_fraction,
        "phi_accreted" => cfg.accretion.phi_accreted,
        "rho_bulk_kg_m3" => cfg.accretion.rho_bulk,
        "cp_rock_J_kgK" => cfg.accretion.cp_rock,
        "h_impact" => cfg.accretion.h_impact,
        "ratio_al" => cfg.thermodynamics.ratio_al,
        "T_ambient_K" => cfg.disk.t_ambient,
        "T_melt_ice_K" => cfg.thermodynamics.tmfluidphase,
        "dT_ice_K" => cfg.thermodynamics.dT_ice,
        "L_ice_J_kg" => cfg.thermodynamics.Lᶠ,
        "delta_H_J_mol" => cfg.reaction.delta_H,
        "dT_dehydration_K" => cfg.reaction.dT_dehydration,
        "porosity_model" => String(cfg.porosity.model),
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

"""
    canonical_config_sha256(cfg=make_accretion_case_config()) -> String

Compute deterministic SHA-256 hex digest over all sections of `cfg` and `HASHED_CASE_CONSTANTS`.
"""
function canonical_config_sha256(cfg::SimulationConfig=make_accretion_case_config())::String
    io = IOBuffer()
    _print_all_config_sections(io, cfg, "")
    for name in HASHED_CASE_CONSTANTS
        println(
            io, "case.", name, "=", PSV._canonical_field_repr(getfield(@__MODULE__, name))
        )
    end
    return bytes2hex(sha256(String(take!(io))))
end

"""
    make_suite_entry_config(entry) -> SimulationConfig

Construct the exact `SimulationConfig` corresponding to a `SUITE_CASES` tuple `entry`.
"""
function make_suite_entry_config(entry)::SimulationConfig
    tag, kind, nxi, nxf, ri, rf, lbi, ts_myr, td_myr, dt_yr, nst = entry
    if kind === :icy
        return make_accretion_case_config(;
            Nx_init=nxi,
            L_box_init=lbi,
            R_init=ri,
            R_final=rf,
            t_start_myr=ts_myr,
            t_duration_myr=td_myr,
            dt_yr=dt_yr,
            n_steps=nst,
            telescoping_active=(nxf > nxi),
        )
    elseif kind === :kimura
        return make_accretion_case_config(;
            Nx_init=nxi,
            L_box_init=lbi,
            R_init=ri,
            R_final=rf,
            t_start_myr=ts_myr,
            t_duration_myr=td_myr,
            dt_yr=dt_yr,
            n_steps=nst,
            phi_acc=KIMURA_PHI_ICE,
            ratio_al=RATIO_AL_CASE,
            k_rock=KIMURA_K_ROCK,
            k_fluid=KIMURA_K_ICE,
            rhocp_rock=KIMURA_RHOCP_ROCK,
            rhocp_fluid=KIMURA_RHOCP_ICE,
        )
    elseif kind === :safronov
        return make_accretion_case_config(;
            Nx_init=nxi,
            L_box_init=lbi,
            R_init=ri,
            R_final=rf,
            t_start_myr=ts_myr,
            t_duration_myr=td_myr,
            dt_yr=dt_yr,
            n_steps=nst,
            accretion_mode=:safronov,
            Sigma_pl=SAFRONOV_SIGMA_PL,
            v_disp_kms=SAFRONOV_DISPERSION_M_S / 1000.0,
        )
    elseif kind === :disk2d
        return make_accretion_case_config(;
            Nx_init=nxi,
            L_box_init=lbi,
            R_init=ri,
            R_final=rf,
            t_start_myr=ts_myr,
            t_duration_myr=td_myr,
            dt_yr=dt_yr,
            n_steps=nst,
            spherical_metric=false,
            spherical_flow=false,
        )
    elseif kind === :embryo
        return make_embryo_impact_config(; Nx_init=nxi, h_impact=EMBRYO_H_IMPACT)
    elseif kind === :coupled
        return make_coupled_volatile_accretion_config(; Nx_init=nxi)
    end
    return throw(ArgumentError("Unsupported suite kind '$kind' for '$tag'"))
end

"""
    expected_suite_summary() -> Dict{String,Any}

Build the canonical `[config]` dictionary recorded in `accretion_telescoping_suite.toml`.
"""
function expected_suite_summary()
    cfg = make_accretion_case_config()
    grid_nxs = [c[4] for c in SUITE_CASES if startswith(c[1], "grid_nx")]
    return Dict{String,Any}(
        "tags" => [c[1] for c in SUITE_CASES],
        "case_specs" => [
            "$(c[1]):$(c[2]):$(c[3]):$(c[4]):$(c[5]):$(c[6]):$(c[7]):$(c[8]):$(c[9]):$(c[10]):$(c[11])"
            for c in SUITE_CASES
        ],
        "Nx_grid_triplet" => grid_nxs,
        "dt_yr" => cfg.time.dt_initial,
        "dt_half_yr" => DT_HALF_YR_CASE,
        "R_initial_m" => cfg.accretion.R_initial,
        "R_target_m" => cfg.accretion.R_target,
        "L_box_init_m" => cfg.grid.xsize,
        "L_box_final_m" => L_BOX_FINAL_CASE,
        "duration_sweep_myr" => collect(DURATION_SWEEP_MYR),
        "Nr_reference" => NR_REFERENCE,
        "phi_accreted" => cfg.accretion.phi_accreted,
        "rho_bulk_kg_m3" => cfg.accretion.rho_bulk,
        "ratio_al" => cfg.thermodynamics.ratio_al,
        "T_ambient_K" => cfg.disk.t_ambient,
        "embryo_R_initial_m" => EMBRYO_R_INIT_M,
        "embryo_R_target_m" => EMBRYO_R_FINAL_M,
        "embryo_h_impact" => EMBRYO_H_IMPACT,
        "porosity_model" => String(cfg.porosity.model),
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

# Limit and pinned reference of a metric of the suite record, for `suite_digest_text`
suite_limit(id::AbstractString) = metric_limit(id)
suite_reference(id::AbstractString) = suite_reference_value(id)
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = (VTV, CFV, CFV.MOSV, CFV.MSV, PSV, IHV)

"""
    suite_config_sha256(; rules...) -> String

Compute deterministic SHA-256 hex digest over all `SUITE_CASES` configs, `HASHED_CASE_CONSTANTS`
and the rules of the suite (`suite_digest_text`, which takes the keywords).
"""
function suite_config_sha256(; rules...)::String
    io = IOBuffer()
    for entry in SUITE_CASES
        println(io, "spec.", entry[1], "=", entry)
        _print_all_config_sections(io, make_suite_entry_config(entry), "suite.$(entry[1]).")
    end
    for name in HASHED_CASE_CONSTANTS
        println(
            io, "case.", name, "=", PSV._canonical_field_repr(getfield(@__MODULE__, name))
        )
    end
    print(io, PSV.suite_digest_text(@__MODULE__; rules...))
    return bytes2hex(sha256(String(take!(io))))
end

"""
    expected_metric_references(; ref=solve_accreting_planetesimal_1d()) -> Dict{String,Float64}

Return 1-D reference values for all metrics in `EXPECTED_METRIC_IDS`.
"""
function expected_metric_references(; ref=solve_accreting_planetesimal_1d())
    return Dict{String,Float64}(
        "enthalpy_residual_1d" => 0.0,
        "rplanet_final_nx65" => R_FINAL_CASE,
        "planet_mass_rel_err_nx65" => 0.0,
        "cold_lid_thickness_nx65" => ref.cold_lid_m,
        "hyd_front_radius_nx65" => ref.r_hyd_m,
        "dry_core_radius_nx65" => ref.r_dry_m,
        "centre_t_final_nx65" => ref.T_centre_final,
        "centre_t_max_nx65" => ref.T_centre_max,
        "tc_rel_l2_nx65" => 0.0,
        "accretion_mass_rel_err_nx65" => 0.0,
        "accretion_enthalpy_residual_nx65" => 0.0,
        "post_acc_silicate_drift_nx65" => 0.0,
        "post_acc_water_drift_nx65" => 0.0,
        "energy_lse_residual_nx65" => 0.0,
    )
end

"""
    evaluate_accretion_telescoping_benchmark() -> NamedTuple

Run the live CI `Nx = 33 -> 65` progressive icy planetesimal accretion and domain-telescoping
benchmark against `solve_accreting_planetesimal_1d`.
"""
function evaluate_accretion_telescoping_benchmark()
    cfg = make_accretion_case_config()
    ref = solve_accreting_planetesimal_1d()
    r65 = run_accretion_case_2d(cfg; ref=ref)
    metrics = Dict{String,Float64}(
        "enthalpy_residual_1d" => ref.enthalpy_residual,
        "rplanet_final_nx65" => r65.rplanet_final,
        "planet_mass_rel_err_nx65" => r65.planet_mass_rel_err,
        "cold_lid_thickness_nx65" => r65.cold_lid_m,
        "hyd_front_radius_nx65" => r65.r_hyd_m,
        "dry_core_radius_nx65" => r65.r_dry_m,
        "centre_t_final_nx65" => r65.T_centre_final,
        "centre_t_max_nx65" => r65.T_centre_max,
        "tc_rel_l2_nx65" => r65.tc_rel_l2,
        "accretion_mass_rel_err_nx65" => r65.accretion_mass_rel_err,
        "accretion_enthalpy_residual_nx65" => r65.accretion_enthalpy_residual,
        "post_acc_silicate_drift_nx65" => r65.post_acc_silicate_drift,
        "post_acc_water_drift_nx65" => r65.post_acc_water_drift,
        "energy_lse_residual_nx65" => r65.energy_lse_residual,
    )
    return (; runs=Dict{Symbol,Any}(:nx65 => r65), metrics, reference=ref)
end

"""
    suite_case_metrics(entry) -> Vector{String}

Return ordered metric identifiers generated by `SUITE_CASES` tuple `entry`.
"""
function suite_case_metrics(entry)::Vector{String}
    tag = entry[1]
    nxf = entry[4]
    if startswith(tag, "tel")
        return ["cold_lid_thickness_$(tag)", "centre_t_final_$(tag)"]
    elseif startswith(tag, "grid_nx")
        return [
            "cold_lid_thickness_nx$(nxf)",
            "dry_core_radius_nx$(nxf)",
            "centre_t_final_nx$(nxf)",
            "tc_rel_l2_nx$(nxf)",
            "closure_max_drift_nx$(nxf)",
        ]
    elseif tag == "dt_half_nx65"
        return ["cold_lid_thickness_dt_half_nx65", "centre_t_final_dt_half_nx65"]
    elseif startswith(tag, "dur_") || tag == "onset_2p00"
        return ["dur_cold_lid_frac_$(tag)", "dur_tc_max_$(tag)"]
    elseif tag == "kimura_051"
        return ["cold_lid_thickness_kimura_051", "centre_t_max_kimura_051"]
    elseif tag == "law_safronov"
        return ["cold_lid_thickness_safronov", "centre_t_max_safronov"]
    elseif tag == "geom_disk2d"
        return ["geom_tc_max_disk2d", "cold_lid_thickness_disk2d"]
    elseif tag == "embryo_impact_nx65"
        return ["embryo_profile_rel_l2_nx65", "embryo_enthalpy_rel_err_nx65"]
    elseif tag == "coupled_vol_nx65"
        return ["coupled_rcore_nx65", "coupled_closure_max_nx65"]
    end
    return throw(ArgumentError("Unsupported suite entry tag: $tag"))
end

"""
    suite_metric_ids() -> Vector{String}

Return ordered metric IDs stored in `accretion_telescoping_suite.toml`.
"""
function suite_metric_ids()::Vector{String}
    ids = String[]
    for entry in SUITE_CASES
        append!(ids, suite_case_metrics(entry))
    end
    return ids
end

"""
    expected_suite_references() -> Dict{String,Float64}

Compute live 1-D spherical/cylindrical reference values for every metric in `suite_metric_ids()`.
"""
function expected_suite_references()::Dict{String,Float64}
    out = Dict{String,Float64}()
    cache = Dict{Tuple,Any}()
    get_1d(ri, rf, ts, td, dt, nst, mode, sph) =
        get!(cache, (ri, rf, ts, td, dt, nst, mode, sph)) do
            return solve_accreting_planetesimal_1d(;
                R_init=ri,
                R_final=rf,
                t_start_myr=ts,
                t_duration_myr=td,
                dt_yr=dt,
                n_steps=nst,
                accretion_mode=mode,
                spherical_metric=sph,
            )
        end

    for entry in SUITE_CASES
        tag, kind, _, nxf, ri, rf, _, ts, td, dt, nst = entry
        if startswith(tag, "tel")
            r = get_1d(ri, rf, ts, td, dt, nst, :linear_radius, true)
            out["cold_lid_thickness_$(tag)"] = r.cold_lid_m
            out["centre_t_final_$(tag)"] = r.T_centre_final
        elseif startswith(tag, "grid_nx")
            r = get_1d(ri, rf, ts, td, dt, nst, :linear_radius, true)
            out["cold_lid_thickness_nx$(nxf)"] = r.cold_lid_m
            out["dry_core_radius_nx$(nxf)"] = r.r_dry_m
            out["centre_t_final_nx$(nxf)"] = r.T_centre_final
            out["tc_rel_l2_nx$(nxf)"] = 0.0
            out["closure_max_drift_nx$(nxf)"] = 0.0
        elseif tag == "dt_half_nx65"
            r = get_1d(ri, rf, ts, td, dt, nst, :linear_radius, true)
            out["cold_lid_thickness_dt_half_nx65"] = r.cold_lid_m
            out["centre_t_final_dt_half_nx65"] = r.T_centre_final
        elseif startswith(tag, "dur_") || tag == "onset_2p00"
            r = get_1d(ri, rf, ts, td, dt, nst, :linear_radius, true)
            out["dur_cold_lid_frac_$(tag)"] = r.cold_lid_m / rf
            out["dur_tc_max_$(tag)"] = r.T_centre_max
        elseif tag == "kimura_051"
            r = solve_accreting_planetesimal_1d(;
                R_init=ri,
                R_final=rf,
                t_start_myr=ts,
                t_duration_myr=td,
                dt_yr=dt,
                n_steps=nst,
                phi_acc=KIMURA_PHI_ICE,
                ratio_al=RATIO_AL_CASE,
                k_rock=KIMURA_K_ROCK,
                k_fluid=KIMURA_K_ICE,
                rhocp_rock=KIMURA_RHOCP_ROCK,
                rhocp_fluid=KIMURA_RHOCP_ICE,
                accretion_mode=:linear_radius,
                spherical_metric=true,
            )
            out["cold_lid_thickness_kimura_051"] = r.cold_lid_m
            out["centre_t_max_kimura_051"] = r.T_centre_max
        elseif tag == "law_safronov"
            r = solve_accreting_planetesimal_1d(;
                R_init=ri,
                R_final=rf,
                t_start_myr=ts,
                t_duration_myr=td,
                dt_yr=dt,
                n_steps=nst,
                accretion_mode=:safronov,
                Sigma_pl=SAFRONOV_SIGMA_PL,
                v_disp_ms=SAFRONOV_DISPERSION_M_S,
                spherical_metric=true,
            )
            out["cold_lid_thickness_safronov"] = r.cold_lid_m
            out["centre_t_max_safronov"] = r.T_centre_max
        elseif tag == "geom_disk2d"
            r = get_1d(ri, rf, ts, td, dt, nst, :linear_radius, false)
            out["geom_tc_max_disk2d"] = r.T_centre_max
            out["cold_lid_thickness_disk2d"] = r.cold_lid_m
        elseif tag == "embryo_impact_nx65"
            out["embryo_profile_rel_l2_nx65"] = 0.0
            out["embryo_enthalpy_rel_err_nx65"] = 0.0
        elseif tag == "coupled_vol_nx65"
            # Standalone 1-D core-percolation reference (VTV.solve_volatile_planetesimal_1d, R_p = 45 km)
            r_mo = VTV.solve_volatile_planetesimal_1d(; COUPLED_REFERENCE...)
            out["coupled_rcore_nx65"] = r_mo.r_core_m
            out["coupled_closure_max_nx65"] = 0.0
        end
    end
    return out
end

# Pinned 1-D reference values verified against expected_suite_references()
const _PINNED_SUITE_REFS = Dict{String,Float64}(
    "centre_t_final_dt_half_nx65" => 957.8529978024796,
    "centre_t_final_nx129" => 957.7659555756816,
    "centre_t_final_nx33" => 957.7659555756816,
    "centre_t_final_nx65" => 957.7659555756816,
    "centre_t_final_tel0_nx65" => 957.7659555756816,
    "centre_t_final_tel1_nx65" => 957.7659555756816,
    "centre_t_final_tel2_nx65" => 957.7659555756816,
    "centre_t_max_kimura_051" => 822.382556532049,
    "centre_t_max_safronov" => 961.3593554065826,
    "closure_max_drift_nx129" => 0.0,
    "closure_max_drift_nx33" => 0.0,
    "closure_max_drift_nx65" => 0.0,
    "cold_lid_thickness_disk2d" => 7000.006250624996,
    "cold_lid_thickness_dt_half_nx65" => 7000.006250624989,
    "cold_lid_thickness_kimura_051" => 2500.0069451389572,
    "cold_lid_thickness_nx129" => 6875.010065555049,
    "cold_lid_thickness_nx33" => 6875.010065555049,
    "cold_lid_thickness_nx65" => 6875.010065555049,
    "cold_lid_thickness_safronov" => 2875.0062506250615,
    "cold_lid_thickness_tel0_nx65" => 6875.010065555049,
    "cold_lid_thickness_tel1_nx65" => 6875.010065555049,
    "cold_lid_thickness_tel2_nx65" => 6875.010065555049,
    "coupled_closure_max_nx65" => 0.0,
    "coupled_rcore_nx65" => 21149.99999999999,
    "dry_core_radius_nx129" => 16356.933843952207,
    "dry_core_radius_nx33" => 16356.933843952207,
    "dry_core_radius_nx65" => 16356.933843952207,
    "dur_cold_lid_frac_dur_0p02" => 0.01944458334722343,
    "dur_cold_lid_frac_dur_1p20" => 0.05000013890277914,
    "dur_cold_lid_frac_dur_2p20" => 0.15277800145677886,
    "dur_cold_lid_frac_onset_2p00" => 0.620740094304076,
    "dur_tc_max_dur_0p02" => 974.681958528158,
    "dur_tc_max_dur_1p20" => 965.2016556259945,
    "dur_tc_max_dur_2p20" => 957.7659555756816,
    "dur_tc_max_onset_2p00" => 280.046586825156,
    "embryo_enthalpy_rel_err_nx65" => 0.0,
    "embryo_profile_rel_l2_nx65" => 0.0,
    "geom_tc_max_disk2d" => 967.613564743665,
    "tc_rel_l2_nx129" => 0.0,
    "tc_rel_l2_nx33" => 0.0,
    "tc_rel_l2_nx65" => 0.0,
)

"""
    suite_reference_value(id) -> Float64

Return pinned 1-D reference value for suite metric `id`.
"""
function suite_reference_value(id::AbstractString)::Float64
    haskey(_PINNED_SUITE_REFS, id) && return _PINNED_SUITE_REFS[id]
    return throw(ArgumentError("Unknown suite metric id '$id'"))
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Verify that re-evaluated finite `metrics` stay within tight regression bands of `record_path`.
"""
function check_physics_regression_bands(
    metrics::AbstractDict{String,<:Real}, record_path::String
)::Tuple{Bool,Vector{String}}
    isfile(record_path) || return (false, ["Record file not found: $record_path"])
    raw = TOML.parsefile(record_path)
    errors = String[]
    for m in get(raw, "metrics", Any[])
        id = String(m["id"])
        haskey(metrics, id) || (push!(errors, "Missing metric '$id'"); continue)
        v_new = Float64(metrics[id])
        v_rec = Float64(m["value"])
        lim = metric_limit(id)
        band = max(0.25 * lim.atol, 1.0e-11)
        if !(isfinite(v_new) && isfinite(v_rec) && abs(v_new - v_rec) <= band)
            push!(
                errors,
                "Metric '$id' ($v_new) outside physics regression band (+/-$band) around recorded $v_rec",
            )
        end
    end
    return isempty(errors), errors
end

"""
    check_validation_reproducibility(bench, record_path) -> Tuple{Bool,Vector{String}}

Verify schema, literal parity, config SHA-256, metric tolerances, acceptance status, and
regression bands of `record_path` against live benchmark `bench`.
"""
function check_validation_reproducibility(
    bench, record_path::String
)::Tuple{Bool,Vector{String}}
    isempty(record_path) && throw(DomainError(record_path, "record_path must be non-empty"))
    isfile(record_path) || return (false, ["Record file not found: $record_path"])
    raw = TOML.parsefile(record_path)
    ok_s, errs = validate_record_dict(raw; require_doc_pages=false, check_doc_sync=false)
    ok_s || return (false, errs)

    cfg = make_accretion_case_config()
    append!(errs, reference_literal_mismatches(cfg))
    meta = raw["metadata"]
    String(meta["id"]) == RECORD_ID ||
        push!(errs, "Expected metadata.id == '$RECORD_ID', got '$(meta["id"])'")
    exp_sha = canonical_config_sha256(cfg)
    String(meta["config_sha256"]) == exp_sha || push!(
        errs, "config_sha256 mismatch: expected $exp_sha, got $(meta["config_sha256"])"
    )

    rec_metrics = raw["metrics"]
    rec_ids = [String(m["id"]) for m in rec_metrics]
    rec_ids == collect(EXPECTED_METRIC_IDS) ||
        push!(errs, "Recorded metric IDs do not match EXPECTED_METRIC_IDS")

    refs = if isempty(bench.metrics)
        Dict{String,Float64}()
    elseif hasproperty(bench, :reference)
        expected_metric_references(; ref=bench.reference)
    else
        expected_metric_references()
    end

    for m in rec_metrics
        id = String(m["id"])
        if !haskey(bench.metrics, id)
            push!(errs, "Live benchmark missing metric '$id'")
            continue
        end
        lim = metric_limit(id)
        if !isapprox(Float64(m["atol"]), lim.atol; rtol=1.0e-12, atol=1.0e-15) ||
            !isapprox(Float64(m["rtol"]), lim.rtol; rtol=1.0e-12, atol=1.0e-15) ||
            String(m["comparison"]) != lim.comparison
            push!(errs, "Recorded tolerance for '$id' disagrees with metric_limit")
        end
        if haskey(refs, id) &&
            !isapprox(Float64(m["reference"]), refs[id]; rtol=1.0e-9, atol=1.0e-12)
            push!(errs, "Recorded reference for '$id' disagrees with 1-D reference")
        end
        val = Float64(bench.metrics[id])
        ref_v = Float64(m["reference"])
        metric_passes(val, ref_v, lim) ||
            push!(errs, "Live metric '$id' ($val) fails tolerance against $ref_v")
        String(m["status"]) == "PASS" ||
            push!(errs, "Recorded status for '$id' is not 'PASS'")
    end

    ok_rb, errs_rb = check_physics_regression_bands(bench.metrics, record_path)
    ok_rb || append!(errs, errs_rb)
    return isempty(errs), errs
end

"""
    check_suite_record_static(record_path; refs=nothing, check_doc_sync=true) -> Tuple{Bool,Vector{String}}

Verify `accretion_telescoping_suite.toml` schema, literal parity, config SHA-256, pinned 1-D
references, metric acceptance bounds, telescoping invariance, spatial convergence, and
duration-sweep monotonic ordering invariants.
"""
function check_suite_record_static(
    record_path::String;
    refs::Union{Nothing,Dict{String,Float64}}=nothing,
    check_doc_sync::Bool=true,
)::Tuple{Bool,Vector{String}}
    isempty(record_path) && throw(DomainError(record_path, "record_path must be non-empty"))
    isfile(record_path) || return (false, ["Suite record not found: $record_path"])
    raw = TOML.parsefile(record_path)
    ok_s, errs = validate_record_dict(
        raw; require_doc_pages=check_doc_sync, check_doc_sync=check_doc_sync
    )
    ok_s || return (false, errs)

    append!(errs, reference_literal_mismatches())
    meta = raw["metadata"]
    if String(meta["id"]) != SUITE_RECORD_ID
        push!(errs, "Expected id '$SUITE_RECORD_ID', got '$(meta["id"])'")
        return false, errs
    end
    exp_sha = suite_config_sha256()
    String(meta["config_sha256"]) == exp_sha ||
        push!(errs, "Recorded suite SHA-256 $(meta["config_sha256"]) != expected $exp_sha")

    exp_ids = suite_metric_ids()
    rec_metrics = raw["metrics"]
    rec_ids = [String(m["id"]) for m in rec_metrics]
    if rec_ids != exp_ids
        push!(errs, "Suite metric IDs do not match suite_metric_ids()")
        return false, errs
    end

    ref_map =
        refs === nothing ? Dict(id => suite_reference_value(id) for id in exp_ids) : refs
    val_map = Dict{String,Float64}()
    for m in rec_metrics
        id = String(m["id"])
        val = Float64(m["value"])
        val_map[id] = val
        lim = metric_limit(id)
        PSV.push_limit_errors!(errs, m, lim)
        if !haskey(ref_map, id)
            push!(errs, "Missing reference for metric '$id'")
            continue
        end
        if !isapprox(Float64(m["reference"]), ref_map[id]; rtol=1.0e-9, atol=1.0e-12)
            push!(
                errs,
                "Metric '$id' reference $(m["reference"]) != pinned 1-D value $(ref_map[id])",
            )
        end
        metric_passes(val, ref_map[id], lim) ||
            push!(errs, "Suite metric '$id' ($val) fails acceptance limit")
        String(m["status"]) == "PASS" || push!(errs, "Suite metric '$id' status != 'PASS'")
    end

    if isempty(errs)
        # 1. Telescoping 0/1/2-level invariance at matched dx = 2062.5 m
        abs(val_map["centre_t_final_tel0_nx65"] - val_map["centre_t_final_tel1_nx65"]) <=
        TELESCOPING_CENTRE_LIMIT_K ||
            push!(errs, "0-level vs 1-level T_centre gap > $TELESCOPING_CENTRE_LIMIT_K K")
        abs(
            val_map["cold_lid_thickness_tel0_nx65"] -
            val_map["cold_lid_thickness_tel2_nx65"],
        ) <= TELESCOPING_LID_LIMIT_M ||
            push!(errs, "0-level vs 2-level cold lid gap > $TELESCOPING_LID_LIMIT_M m")

        # 2. Spatial grid convergence on Tc L2 error (Nx = 33, 65, 129)
        (
            val_map["tc_rel_l2_nx129"] <
            val_map["tc_rel_l2_nx65"] <
            val_map["tc_rel_l2_nx33"]
        ) || push!(errs, "tc_rel_l2 is not strictly decreasing across Nx = 33, 65, 129")

        # 3. Monotone cold-lid thickening and peak Tc suppression with accretion duration
        lids = [
            val_map["dur_cold_lid_frac_dur_0p02"],
            val_map["dur_cold_lid_frac_dur_1p20"],
            val_map["dur_cold_lid_frac_dur_2p20"],
        ]
        (lids[1] < lids[2] < lids[3]) || push!(
            errs, "Cold-lid fraction is not strictly increasing with accretion duration"
        )
        tcs = [
            val_map["dur_tc_max_dur_0p02"],
            val_map["dur_tc_max_dur_1p20"],
            val_map["dur_tc_max_dur_2p20"],
        ]
        (tcs[1] >= tcs[2] - PEAK_T_ALLOWANCE_K && tcs[1] > tcs[3]) || push!(
            errs,
            "Peak central T does not decrease from instant to protracted accretion",
        )

        # 4. 2-D disk vs 3-D sphere surface-to-volume cooling contrast (2/R < 3/R)
        val_map["geom_tc_max_disk2d"] > val_map["dur_tc_max_dur_2p20"] ||
            push!(errs, "2-D disk peak Tc is not warmer than 3-D sphere")
    end
    return isempty(errs), errs
end

"""
    write_synthetic_suite_dir_from_record(suite_record_path, out_dir) -> Nothing

Reconstruct a suite directory (`header.csv` and `result_<tag>.csv`) from `suite_record_path`
for fast unit-test verification of `AccretionTelescopingExport.write_suite_record`.
"""
function write_synthetic_suite_dir_from_record(
    suite_record_path::String, out_dir::String
)::Nothing
    raw = TOML.parsefile(suite_record_path)
    vmap = Dict(String(m["id"]) => Float64(m["value"]) for m in raw["metrics"])
    rmap = Dict(String(m["id"]) => Float64(m["reference"]) for m in raw["metrics"])
    mkpath(out_dir)
    write(joinpath(out_dir, "header.csv"), join(SUITE_RESULT_HEADER, ",") * "\n")

    for entry in SUITE_CASES
        tag, kind, nxi, nxf, _, rf, lbi, ts, td, dt, nst = entry
        tl = round(Int, log2((nxf - 1) / (nxi - 1)))
        lbf = lbi * 2.0^tl
        dx = lbf / (nxf - 1)
        lid = if haskey(vmap, "dur_cold_lid_frac_$(tag)")
            vmap["dur_cold_lid_frac_$(tag)"] * rf
        elseif haskey(vmap, "cold_lid_thickness_$(tag)")
            vmap["cold_lid_thickness_$(tag)"]
        elseif tag == "law_safronov"
            vmap["cold_lid_thickness_safronov"]
        elseif tag == "geom_disk2d"
            vmap["cold_lid_thickness_disk2d"]
        else
            get(vmap, "cold_lid_thickness_nx$(nxf)", 0.2 * rf)
        end
        lid_r = if haskey(rmap, "dur_cold_lid_frac_$(tag)")
            rmap["dur_cold_lid_frac_$(tag)"] * rf
        elseif haskey(rmap, "cold_lid_thickness_$(tag)")
            rmap["cold_lid_thickness_$(tag)"]
        elseif tag == "law_safronov"
            rmap["cold_lid_thickness_safronov"]
        elseif tag == "geom_disk2d"
            rmap["cold_lid_thickness_disk2d"]
        else
            get(rmap, "cold_lid_thickness_nx$(nxf)", 0.2 * rf)
        end

        rdry = get(vmap, "dry_core_radius_nx$(nxf)", 18_000.0)
        rdry_r = get(rmap, "dry_core_radius_nx$(nxf)", 18_000.0)
        tcf = get(
            vmap, "centre_t_final_$(tag)", get(vmap, "centre_t_final_nx$(nxf)", 800.0)
        )
        tcf_r = get(
            rmap, "centre_t_final_$(tag)", get(rmap, "centre_t_final_nx$(nxf)", 800.0)
        )
        tcm = get(
            vmap,
            "dur_tc_max_$(tag)",
            get(vmap, "centre_t_max_$(tag)", get(vmap, "geom_tc_max_disk2d", 820.0)),
        )
        tcm_r = get(
            rmap,
            "dur_tc_max_$(tag)",
            get(rmap, "centre_t_max_$(tag)", get(rmap, "geom_tc_max_disk2d", 820.0)),
        )
        tag == "law_safronov" &&
            (tcm=vmap["centre_t_max_safronov"]; tcm_r=rmap["centre_t_max_safronov"])

        l2 = get(vmap, "tc_rel_l2_nx$(nxf)", 0.015)
        aux = 0.0
        aux_r = 0.0
        c_drift = get(vmap, "closure_max_drift_nx$(nxf)", 1.0e-5)
        if tag == "embryo_impact_nx65"
            l2 = vmap["embryo_profile_rel_l2_nx65"]
            aux = vmap["embryo_enthalpy_rel_err_nx65"]
            c_drift = 1.0e-12
        elseif tag == "coupled_vol_nx65"
            aux = vmap["coupled_rcore_nx65"]
            aux_r = rmap["coupled_rcore_nx65"]
            c_drift = vmap["coupled_closure_max_nx65"]
        end

        vals = Any[
            tag,
            String(kind),
            nxi,
            nxf,
            tl,
            rf,
            ts,
            td,
            dt,
            nst,
            dx,
            lid,
            lid_r,
            rf - lid,
            rf - lid_r,
            rdry,
            rdry_r,
            tcf,
            tcf_r,
            tcm,
            tcm_r,
            l2,
            aux,
            aux_r,
            c_drift,
            1.0e-6,
        ]
        write(joinpath(out_dir, "result_$(tag).csv"), join(vals, ",") * "\n")
    end
    return nothing
end

end # module AccretionTelescopingValidation
