module I2ElvisCrossCodeValidation

# Cross-code verification module comparing Erebus.jl (pinned 2-D cylindrical disk
# and 3-D spherical configurations) against standalone 1-D cylindrical and spherical
# finite-volume reference solvers and binary .prn outputs from FormingWorlds/i2elvis_planet.

using Erebus
using Logging
using Printf
using SHA
using StaticArrays
using TOML

if isdefined(parentmodule(@__MODULE__), :PorousShellValidation)
    const PSV = getfield(parentmodule(@__MODULE__), :PorousShellValidation)
else
    include(joinpath(@__DIR__, "validation_porous_shell.jl"))
    const PSV = PorousShellValidation
end

const validate_record_dict = PSV.validate_record_dict
const update_record_doc_block! = PSV.update_record_doc_block!

const RECORD_ID = "i2elvis_crosscode"
const SUITE_RECORD_ID = "i2elvis_crosscode_suite"
const CASE_ID = "disk_vs_sphere_r5_t0.9_phi0.75"
const I2ELVIS_REFERENCE_SHA = "e2c8487015db5bfea80ec4c178f30bf6c32541c4"

# Physical and radiogenic constants matched to Erebus.jl compiled material properties and
# i2elvis_planet (e2c84870) runtime parameters.
const JULIAN_YEAR_S = 31_557_600.0
const GRAV_G_REF = 6.67430e-11
const I2ELVIS_LAMBDA_AL_PER_YR = 9.6673e-7
const I2ELVIS_E_AL_J = 4.999e-13
const I2ELVIS_TAU_DENOM_S = 3.264e13
const I2ELVIS_F_AL_RAW_ATOMS = 1.89716e23
const I2ELVIS_LONG_LIVED_W_KG = 1.141e-11

const RHO_SIL_REF = 3300.0
const RHO_METAL_REF = 5450.0
const RHO_METAL_SOLID_REF = 5700.0
const RHO_MELT_REF = 2900.0
const RHO_AIR_REF = 1.0
const CP_SIL_L0_REF = 1000.0
const CP_SIL_L2_REF = 1191.6
const RHOCP_SIL_L0_REF = RHO_SIL_REF * CP_SIL_L0_REF
const RHOCP_SIL_L2_REF = RHO_SIL_REF * CP_SIL_L2_REF
const RHOCP_METAL_REF = 4.0e6
const RHOCP_AIR_REF = 3.0e6
const K_SIL_REF = 3.0
const K_METAL_REF = 30.0
const K_AIR_REF = 3000.0
const ETA_SIL_REF = 1.0e19
const ETA_NUM_I2ELVIS = 1.0e17
const ETA_FLUID_SIL_REF = 100.0
const T_SPACE_REF = 290.0
const RATIO_AL_CAI_REF = 5.25e-5
const PHI_INIT_L1_REF = 0.75
const PHI_MIN_DRY_REF = 1.0e-4
const GRAIN_RADIUS_M_REF = 1.0e-6
const T_SINTER_REF = 700.0
const A_SINTER_REF = 4.0e-5
const E_ACT_SINTER_REF = 85_000.0
const N_SINTER_REF = 1.5

const T_SOLIDUS_HERZBERG_K = 1416.19
const T_LIQUIDUS_WADE_WOOD_K = 1973.0
const L_MELT_SIL_J_KG = 4.0e5
const TURB_EXP_I2ELVIS = 0.5
const F_TURB_START_I2ELVIS = 0.40
const F_TURB_END_I2ELVIS = 0.55
const VISCOSITY_TRANSITION = (start=0.40, stop=0.60, slope=172.690)
const K_TURB_CUTOFF_REF = 1.0e6
const K_TURB_FLOOR_REF = 1.0e-3
const T_PERCO_ISOTHERM_K = 1273.15
const F_DISAGG_THRESHOLD = 0.40
const XFE_BULK_L3_REF = 0.20

const COLD_PRESSING_REF = Erebus.COLD_PRESSING
const SINTERING_REF = Erebus.SINTERING
const POROUS_K_REF = Erebus.POROUS_CONDUCTIVITY
const PORE_PRESSURE_PA = 1.0e3
const PHI_CAP_REF = 0.85
const METAL_TRANSPORT = (
    substeps=8,
    max_porosity=1.0e-3,
    min_room=1.0e-8,
    diameter_m=5.0e-3,
    max_fraction=0.9,
    hindrance=4.5,
    permeability_m2=1.0e-11,
    fraction_scale=0.10,
    exponent=3,
    viscosity_Pa_s=1.0e-2,
    available_share=0.45,
    room_share=0.85,
)
const AIR_WIDTH_CELLS = 1.5
const SHELL_POROSITY = 0.40
const UNSINTERED_DPHI = 1.0e-3
const CORE_METAL_FRACTION = 0.40
const CORE_RADIUS_CONTRAST_MIN = 0.15
const TURBULENT_OFFSET_MAX = 0.25

# Live CI benchmark parameters (Nx = 33, L_box = 2.4 R_p, R_p = 5 km, 80 steps of 7.5 kyr).
const CI_NX = 33
const CI_NR_REFERENCE = 160
const CI_N_STEPS = 80
const CI_DT_YR = 7500.0
const CI_R_PLANET_M = 5_000.0
const CI_L_BOX_M = 12_000.0
const CI_T_FORM_YR = 0.90e6
const CI_SEED = 20261207

# Tolerances for live CI metrics and Habrok cross-code suite metrics.
const CI_TEMP_ATOL_K = 11.0
const CI_PROFILE_RMSE_LIMIT_K = 11.0
const CI_SHELL_FRAC_ATOL = 0.06
const CI_GEOM_SHIFT_ATOL_K = 9.0
const CI_HEATING_REL_LIMIT = 5.0e-3
const CI_AIR_DRIFT_LIMIT_K = 2.0
const CI_ENERGY_RES_LIMIT = 1.0e-8

const SUITE_NX_CANONICAL = 101
const SUITE_NX_CONVERGENCE = (65, 101, 201)
const SUITE_DT_YR = 2000.0
const SUITE_DT_HALF_YR = 1000.0
const SUITE_NR_REFERENCE = 200

const SUITE_L0_DT_LIMIT_K = 20.0
const SUITE_L0_RMSE_FINE_LIMIT_K = 20.0
const SUITE_L0_RMSE_LIMIT_K = 40.0
const SUITE_L0_RMSE_COARSE_LIMIT_K = 50.0
const SUITE_L1_DT_LIMIT_K = 30.0
const SUITE_L1_SHELL_LIMIT = 0.06
const SUITE_L1_SHELL_SMALL_LIMIT = 0.075
const SUITE_L1_SHELL_FINE_LIMIT = 0.035
const SUITE_L2A_DF_LIMIT = 0.08
const SUITE_L2A_DT_LIMIT_K = 40.0
const SUITE_L2B_DT_PLAT_LIMIT_K = 45.0
const SUITE_L2C_SMALL_DT_LIMIT_K = 50.0
const SUITE_L2C_1D_DT_LIMIT_K = 25.0
const SUITE_L3_RCORE_LIMIT = 0.08
const SUITE_DEBYE_SHIFT_REF_K = -46.0
const SUITE_DEBYE_SHIFT_ATOL_K = 15.0
const SUITE_STOKES_SHIFT_REF_K = 120.0
const SUITE_STOKES_SHIFT_ATOL_K = 45.0
const SUITE_SMALL_BLANKET_SHIFT_REF_K = -315.0
const SUITE_SMALL_BLANKET_SHIFT_ATOL_K = 65.0
const SUITE_D6_WET_SHELL_SHIFT_REF = 0.18
const SUITE_D6_WET_SHELL_SHIFT_ATOL = 0.08

const BASELINE_SPECS = (;
    Hot=(; R_p_m=50_000.0, t_form_yr=1.0e6, duration_yr=3.0e6),
    Wet=(; R_p_m=50_000.0, t_form_yr=2.5e6, duration_yr=3.0e6),
    Small=(; R_p_m=10_000.0, t_form_yr=1.0e6, duration_yr=1.5e6),
    Large=(; R_p_m=100_000.0, t_form_yr=1.0e6, duration_yr=3.0e6),
    Hot05=(; R_p_m=50_000.0, t_form_yr=0.5e6, duration_yr=2.0e6),
)

const EXPECTED_METRIC_IDS = (
    "matched_heating_rel_err",
    "sticky_air_temp_drift_K",
    "disk_l0_t_centre_K",
    "disk_l0_profile_rmse_K",
    "sphere_l0_t_centre_K",
    "sphere_l0_profile_rmse_K",
    "geom_l0_dt_centre_K",
    "disk_l1_t_centre_K",
    "disk_l1_shell_phi40_frac",
    "sphere_l1_t_centre_K",
    "sphere_l1_shell_phi40_frac",
    "energy_lse_residual_max",
)

# Multi-baseline 2-D cross-code suite entries: (tag, rung, baseline, Nx, dt_yr, phi_init, heatdif)
const SUITE_CASES = (
    ("l0_hot_nx101", :L0, :Hot, 101, 2000.0, 0.0, 1.0),
    ("l0_wet_nx101", :L0, :Wet, 101, 2000.0, 0.0, 1.0),
    ("l0_small_nx101", :L0, :Small, 101, 2000.0, 0.0, 1.0),
    ("l0_large_nx101", :L0, :Large, 101, 2000.0, 0.0, 1.0),
    ("l0_hot_nx65", :L0, :Hot, 65, 2000.0, 0.0, 1.0),
    ("l0_hot_nx201", :L0, :Hot, 201, 2000.0, 0.0, 1.0),
    ("l0_hot_dt1000", :L0, :Hot, 101, 1000.0, 0.0, 1.0),
    ("l0_hot_noheatdif", :L0, :Hot, 101, 2000.0, 0.0, 0.0),
    ("l1_hot_nx101", :L1, :Hot, 101, 2000.0, 0.75, 1.0),
    ("l1_wet_nx101", :L1, :Wet, 101, 2000.0, 0.75, 1.0),
    ("l1_small_nx101", :L1, :Small, 101, 2000.0, 0.75, 1.0),
    ("l1_large_nx101", :L1, :Large, 101, 2000.0, 0.75, 1.0),
    ("l1_hot_nx201", :L1, :Hot, 201, 2000.0, 0.75, 1.0),
    ("l1_hot_phi040", :L1, :Hot, 101, 2000.0, 0.40, 1.0),
    ("l2a_hot05_nx101", :L2a, :Hot05, 101, 2000.0, 0.0, 1.0),
    ("l2a_hot_nx101", :L2a, :Hot, 101, 2000.0, 0.0, 1.0),
    ("l2a_wet_nx101", :L2a, :Wet, 101, 2000.0, 0.0, 1.0),
    ("l2a_small_nx101", :L2a, :Small, 101, 2000.0, 0.0, 1.0),
    ("l2a_large_nx101", :L2a, :Large, 101, 2000.0, 0.0, 1.0),
    ("l2b_hot05_nx101", :L2b, :Hot05, 101, 2000.0, 0.0, 1.0),
    ("l2b_hot_nx101", :L2b, :Hot, 101, 2000.0, 0.0, 1.0),
    ("l2b_large_nx101", :L2b, :Large, 101, 2000.0, 0.0, 1.0),
    ("l2c_hot_nx101", :L2c, :Hot, 101, 2000.0, 0.75, 1.0),
    ("l2c_wet_nx101", :L2c, :Wet, 101, 2000.0, 0.75, 1.0),
    ("l2c_small_nx101", :L2c, :Small, 101, 2000.0, 0.75, 1.0),
    ("l2c_large_nx101", :L2c, :Large, 101, 2000.0, 0.75, 1.0),
    ("l3_hot_nx101", :L3, :Hot, 101, 2000.0, 0.75, 1.0),
    ("l3_wet_nx101", :L3, :Wet, 101, 2000.0, 0.75, 1.0),
    ("l3_small_nx101", :L3, :Small, 101, 2000.0, 0.75, 1.0),
    ("l3_large_nx101", :L3, :Large, 101, 2000.0, 0.75, 1.0),
)

const SUITE_RESULT_HEADER = (
    "tag",
    "rung",
    "baseline",
    "Nx",
    "R_p_m",
    "t_form_yr",
    "duration_yr",
    "dt_yr",
    "phi_init",
    "heatdif",
    "T_peak_erebus_K",
    "T_peak_i2elvis_K",
    "T_peak_1d_K",
    "T_peak_default_K",
    "profile_rmse_i2elvis_K",
    "profile_rmse_1d_K",
    "shell_phi40_erebus",
    "shell_phi40_i2elvis",
    "shell_phi40_1d",
    "shell_unsint_erebus",
    "shell_unsint_i2elvis",
    "shell_unsint_1d",
    "F_max_erebus",
    "F_max_i2elvis",
    "F_max_1d",
    "r_core_frac_erebus",
    "r_core_frac_1d",
    "perco_frac_i2elvis",
    "melt2_frac_i2elvis",
    "perco_frac_l3_ctrl",
    "energy_res_erebus",
)

const REQUIRED_ATTRIBUTED_DIFFERENCE_IDS = (
    "D-1_unmatched_26Al_heating_offset",
    "D-2_i2elvis_one_step_heating_lag_and_K_U_Th",
    "D-3_basic_vs_cell_centred_surface_ring",
    "D-4_subgrid_marker_temperature_relaxation",
    "D-5_poisson2d_self_gravity_cold_pressing_parity",
    "D-6_henke_cold_pressing_cutoff_and_float32_sintering",
    "D-7_densimod2_perplex_cp_and_missing_porosity_factor",
    "D-8_soft_turbulence_ramp_and_mush_viscosity",
    "D-9_active_two_phase_core_formation_vs_isotherm_proxies",
    "D-10_small_body_porous_blanket_staggering",
    "D-11_l2a_resolved_stokes_melt_buoyancy_above_liquidus",
    "D-12_low_temperature_perplex_debye_heat_capacity",
)

"""
    i2elvis_tau_al_s() -> Float64

Return the mean lifetime [s] of 26Al matching `i2elvis_planet` decay constant `9.6673e-7 yr^-1`.
"""
i2elvis_tau_al_s()::Float64 = JULIAN_YEAR_S / I2ELVIS_LAMBDA_AL_PER_YR

"""
    i2elvis_t_half_al_s() -> Float64

Return the half-life [s] of 26Al matching `i2elvis_planet` decay constant `9.6673e-7 yr^-1`.
"""
i2elvis_t_half_al_s()::Float64 = i2elvis_tau_al_s() * log(2.0)

"""
    f_al_matched_i2elvis(; rho_sil, rho_metal, cp_i2elvis, rhocp_sil, rhocp_metal, has_metal, Xfe_bulk) -> Float64

Return the `Erebus.jl` `thermodynamics.f_al` value [atoms 27Al / kg] that matches the
instantaneous `i2elvis_planet` 26Al adiabatic heating rate `dT/dt = Q_Al(t) / cp_i2elvis`
on uniform silicate or metal-bearing rock markers.
"""
function f_al_matched_i2elvis(;
    rho_sil::Real=RHO_SIL_REF,
    rho_metal::Real=RHO_METAL_REF,
    cp_i2elvis::Real=CP_SIL_L0_REF,
    rhocp_sil::Real=Float64(rho_sil) * Float64(cp_i2elvis),
    rhocp_metal::Real=RHOCP_METAL_REF,
    has_metal::Bool=false,
    Xfe_bulk::Real=XFE_BULK_L3_REF,
)::Float64
    (isfinite(rho_sil) && rho_sil > 0.0) ||
        throw(DomainError(rho_sil, "rho_sil must be positive and finite"))
    (isfinite(rho_metal) && rho_metal > 0.0) ||
        throw(DomainError(rho_metal, "rho_metal must be positive and finite"))
    (isfinite(cp_i2elvis) && cp_i2elvis > 0.0) ||
        throw(DomainError(cp_i2elvis, "cp_i2elvis must be positive and finite"))
    (isfinite(rhocp_sil) && rhocp_sil > 0.0) ||
        throw(DomainError(rhocp_sil, "rhocp_sil must be positive and finite"))
    (isfinite(rhocp_metal) && rhocp_metal > 0.0) ||
        throw(DomainError(rhocp_metal, "rhocp_metal must be positive and finite"))

    tau_s = i2elvis_tau_al_s()
    f_raw = I2ELVIS_F_AL_RAW_ATOMS * (tau_s / I2ELVIS_TAU_DENOM_S)
    w_ci = Erebus.X_FE_REF_CHONDRITE

    if !has_metal
        rho_bulk_ci = 1.0 / (w_ci / Float64(rho_metal) + (1.0 - w_ci) / Float64(rho_sil))
        rhocp_ratio = Float64(rhocp_sil) / (Float64(rho_sil) * Float64(cp_i2elvis))
        return f_raw * (Float64(rho_sil) / rho_bulk_ci) * rhocp_ratio
    end

    (isfinite(Xfe_bulk) && 0.0 <= Xfe_bulk < 1.0) ||
        throw(DomainError(Xfe_bulk, "Xfe_bulk must be finite and in [0, 1)"))
    xfe = Float64(Xfe_bulk)
    w_ref = Erebus.metal_volume_to_mass_fraction(xfe, Float64(rho_metal), Float64(rho_sil))
    w_sil_ci = 1.0 - min(w_ref, w_ci)
    rhocp_blend = (1.0 - xfe) * Float64(rhocp_sil) + xfe * Float64(rhocp_metal)
    return f_raw *
           (w_sil_ci / ((1.0 - xfe) * Float64(rho_sil))) *
           (rhocp_blend / Float64(cp_i2elvis))
end

"""
    i2elvis_specific_power_W_kg(t_yr; ratio_al=RATIO_AL_CAI_REF, include_long_lived=false) -> Float64

Return specific radiogenic heating power [W/kg] matching the `i2elvis_planet` decay equation
at time `t_yr` [yr after CAIs].
"""
function i2elvis_specific_power_W_kg(
    t_yr::Real; ratio_al::Real=RATIO_AL_CAI_REF, include_long_lived::Bool=false
)::Float64
    (isfinite(t_yr) && t_yr >= 0.0) ||
        throw(DomainError(t_yr, "t_yr must be finite and non-negative"))
    (isfinite(ratio_al) && ratio_al >= 0.0) ||
        throw(DomainError(ratio_al, "ratio_al must be finite and non-negative"))
    init_al =
        I2ELVIS_F_AL_RAW_ATOMS * Float64(ratio_al) * I2ELVIS_E_AL_J / I2ELVIS_TAU_DENOM_S
    q_al = init_al * exp(-I2ELVIS_LAMBDA_AL_PER_YR * Float64(t_yr))
    if !include_long_lived
        return q_al
    end
    t = Float64(t_yr)
    q_long =
        1.073e-11 * exp(-5.543e-10 * t) +
        4.041e-13 * exp(-9.8485e-10 * t) +
        1.787e-13 * exp(-1.5513e-10 * t) +
        9.495e-14 * exp(-4.9475e-11 * t)
    return q_al + q_long
end

"""
    i2elvis_heating_rate_K_s(t_yr; ratio_al=RATIO_AL_CAI_REF, cp_J_kgK=CP_SIL_L0_REF, include_long_lived=false) -> Float64

Return instantaneous adiabatic heating rate `dT/dt` [K/s] in `i2elvis_planet` at `t_yr` [yr].
"""
function i2elvis_heating_rate_K_s(
    t_yr::Real;
    ratio_al::Real=RATIO_AL_CAI_REF,
    cp_J_kgK::Real=CP_SIL_L0_REF,
    include_long_lived::Bool=false,
)::Float64
    (isfinite(cp_J_kgK) && cp_J_kgK > 0.0) ||
        throw(DomainError(cp_J_kgK, "cp_J_kgK must be positive and finite"))
    return i2elvis_specific_power_W_kg(
        t_yr; ratio_al=ratio_al, include_long_lived=include_long_lived
    ) / Float64(cp_J_kgK)
end

"""
    erebus_heating_rate_K_s(t_yr; matched=true, ratio_al=RATIO_AL_CAI_REF, rho_sil=RHO_SIL_REF, cp_i2elvis=CP_SIL_L0_REF) -> Float64

Return instantaneous adiabatic heating rate `dT/dt = hr_rock / rhocp_rock` [K/s] in `Erebus.jl`
for dry metal-free rock (`has_metal == false`) under matched or default 26Al constants.
"""
function erebus_heating_rate_K_s(
    t_yr::Real;
    matched::Bool=true,
    ratio_al::Real=RATIO_AL_CAI_REF,
    rho_sil::Real=RHO_SIL_REF,
    cp_i2elvis::Real=CP_SIL_L0_REF,
)::Float64
    (isfinite(t_yr) && t_yr >= 0.0) ||
        throw(DomainError(t_yr, "t_yr must be finite and non-negative"))
    th = ThermalConfig()
    f_use =
        matched ? f_al_matched_i2elvis(; rho_sil=rho_sil, cp_i2elvis=cp_i2elvis) : th.f_al
    e_use = matched ? I2ELVIS_E_AL_J : th.E_al
    t_half_use = matched ? i2elvis_t_half_al_s() : th.t_half_al
    tau_use = t_half_use / log(2.0)
    t_s = Float64(t_yr) * (matched ? JULIAN_YEAR_S : TimeConfig().yearlength)
    hr_sol, _, _ = Erebus.calculate_radioactive_heating(
        true,
        false,
        t_s;
        dt=0.0,
        ratio_al=Float64(ratio_al),
        E_al=e_use,
        f_al=f_use,
        tau_al=tau_use,
        rhosolidm=SVector{3,Float64}(Float64(rho_sil), Float64(rho_sil), 1.0),
        rhofluidm=SVector{3,Float64}(1000.0, 1000.0, 1.0),
        rho_metal=RHO_METAL_REF,
        w_metal_ref=Erebus.X_FE_REF_CHONDRITE,
    )
    phi_fe = Erebus.chondritic_phi_fe(Float64(rho_sil), RHO_METAL_REF)
    hr_rock = (1.0 - phi_fe) * hr_sol[1]
    rhocp_rock = Float64(rho_sil) * Float64(cp_i2elvis)
    return hr_rock / rhocp_rock
end

function _mean_slice(v::AbstractVector{<:Real})::Float64
    isempty(v) && return NaN
    s = 0.0
    @inbounds for x in v
        s += Float64(x)
    end
    return s / length(v)
end

function _bessel_j0(x::Real)::Float64
    z = Float64(x)
    half_sq = -0.25 * z * z
    term = 1.0
    acc = 1.0
    for m in 1:32
        term *= half_sq / (m * m)
        acc += term
        abs(term) <= 1.0e-16 * abs(acc) && break
    end
    return acc
end

"""
    verify_conductive_cooling_eigenvalues(; R_p=10_000.0, Nr=160, n_steps=120, dt_yr=2000.0) -> NamedTuple

Verify that the 1-D cylindrical (`A/V = 2/R`) and 1-D spherical (`A/V = 3/R`) finite-volume
thermal solvers reproduce the analytical fundamental eigenmode decay rates `kappa * (j_{0,1}/R)^2`
and `kappa * (pi/R)^2`, whose ratio is `pi^2 / j_{0,1}^2 = 1.70660`.
"""
function verify_conductive_cooling_eigenvalues(;
    R_p::Real=10_000.0, Nr::Int=160, n_steps::Int=120, dt_yr::Real=2000.0
)::NamedTuple
    (isfinite(R_p) && R_p > 0.0) || throw(DomainError(R_p, "R_p must be positive"))
    Nr >= 16 || throw(DomainError(Nr, "Nr must be >= 16"))
    n_steps >= 4 || throw(DomainError(n_steps, "n_steps must be >= 4"))
    (isfinite(dt_yr) && dt_yr > 0.0) || throw(DomainError(dt_yr, "dt_yr must be positive"))

    rp = Float64(R_p)
    dt_s = Float64(dt_yr) * JULIAN_YEAR_S
    kappa = K_SIL_REF / RHOCP_SIL_L0_REF
    j01 = 2.404825557695773
    dT0 = 500.0
    dr = rp / Nr
    rc = [(i - 0.5) * dr for i in 1:Nr]

    init_cyl = [T_SPACE_REF + dT0 * _bessel_j0(j01 * r / rp) for r in rc]
    init_sph = [T_SPACE_REF + dT0 * sin(pi * r / rp) / (pi * r / rp) for r in rc]

    s_cyl = solve_planetesimal_1d(;
        R_p=rp,
        t_form_yr=1.0e6,
        dt_yr=Float64(dt_yr),
        n_steps=n_steps,
        Nr=Nr,
        spherical=false,
        ratio_al=0.0,
        T_init_profile=init_cyl,
    )
    s_sph = solve_planetesimal_1d(;
        R_p=rp,
        t_form_yr=1.0e6,
        dt_yr=Float64(dt_yr),
        n_steps=n_steps,
        Nr=Nr,
        spherical=true,
        ratio_al=0.0,
        T_init_profile=init_sph,
    )

    t_tot = n_steps * dt_s
    lam_cyl_exact = kappa * (j01 / rp)^2
    lam_sph_exact = kappa * (pi / rp)^2
    lam_cyl_num = -log((s_cyl.T[1] - T_SPACE_REF) / (init_cyl[1] - T_SPACE_REF)) / t_tot
    lam_sph_num = -log((s_sph.T[1] - T_SPACE_REF) / (init_sph[1] - T_SPACE_REF)) / t_tot

    return (;
        lam_cyl_num,
        lam_cyl_exact,
        lam_sph_num,
        lam_sph_exact,
        cyl_rate_rel_err=abs(lam_cyl_num - lam_cyl_exact) / lam_cyl_exact,
        sph_rate_rel_err=abs(lam_sph_num - lam_sph_exact) / lam_sph_exact,
        sph_to_cyl_rate_ratio=lam_sph_num / lam_cyl_num,
    )
end

function _hydrostatic_pressure_1d(
    rf::Vector{Float64},
    rc::Vector{Float64},
    rho_cell::Vector{Float64};
    spherical::Bool,
    p_surf::Float64=1.0e3,
)::Vector{Float64}
    Nr = length(rc)
    g_face = zeros(Float64, Nr + 1)
    enc = 0.0
    for i in 1:Nr
        if spherical
            enc += (rf[i + 1]^3 - rf[i]^3) * rho_cell[i] / 3.0
            g_face[i + 1] = 4.0 * pi * GRAV_G_REF * enc / (rf[i + 1]^2)
        else
            enc += 0.5 * (rf[i + 1]^2 - rf[i]^2) * rho_cell[i]
            g_face[i + 1] = (8.0 * pi * GRAV_G_REF / 3.0) * enc / rf[i + 1]
        end
    end
    P_face = zeros(Float64, Nr + 1)
    P_face[Nr + 1] = p_surf
    for i in Nr:-1:1
        dr = rf[i + 1] - rf[i]
        g_mid = 0.5 * (g_face[i] + g_face[i + 1])
        P_face[i] = P_face[i + 1] + rho_cell[i] * g_mid * dr
    end
    return [0.5 * (P_face[i] + P_face[i + 1]) for i in 1:Nr]
end

function _melt_frac_0bar(
    T_K::Real, T_sol::Real=T_SOLIDUS_HERZBERG_K, T_liq::Real=T_LIQUIDUS_WADE_WOOD_K
)::Float64
    return Erebus.compute_melt_fraction(T_K, 0.0, 1; T_sol=T_sol, T_liq=T_liq)
end

function _soft_turb_k_1d(
    k_base::Float64,
    T_K::Float64;
    mode::Symbol,
    T_sol::Float64=T_SOLIDUS_HERZBERG_K,
    T_liq::Float64=T_LIQUIDUS_WADE_WOOD_K,
    T_surf::Float64=T_SPACE_REF,
    eta_num::Float64=ETA_NUM_I2ELVIS,
)::Float64
    mode === :none && return k_base
    F_m = _melt_frac_0bar(T_K, T_sol, T_liq)
    if mode === :erebus
        eta_fluid = if F_m <= F_TURB_START_I2ELVIS
            ETA_SIL_REF
        else
            xi = clamp(
                (F_m - F_TURB_START_I2ELVIS) / (F_TURB_END_I2ELVIS - F_TURB_START_I2ELVIS),
                0.0,
                1.0,
            )
            exp((1.0 - xi) * log(ETA_SIL_REF) + xi * log(ETA_FLUID_SIL_REF))
        end
        return Erebus.regularized_soft_turbulence_conductivity(
            k_base,
            eta_num,
            eta_fluid,
            F_m,
            T_K,
            T_surf;
            turb_exponent=TURB_EXP_I2ELVIS,
            F_start=F_TURB_START_I2ELVIS,
            F_end=F_TURB_END_I2ELVIS,
            k_floor=K_TURB_FLOOR_REF,
            k_cutoff=K_TURB_CUTOFF_REF,
        )
    elseif mode === :i2elvis
        law = VISCOSITY_TRANSITION
        F_m < law.start && return k_base
        eta_fl = if F_m <= law.stop
            eta_num * exp(-law.slope * (F_m - law.start))
        else
            ETA_FLUID_SIL_REF
        end
        k_raw = k_base * sqrt(eta_num / eta_fl)
        return clamp(max(k_base, k_raw), K_TURB_FLOOR_REF, K_TURB_CUTOFF_REF)
    end
    return throw(ArgumentError("Unsupported soft_turb_mode: $mode"))
end

function _tridiag_solve!(
    x::Vector{Float64},
    dl::Vector{Float64},
    d::Vector{Float64},
    du::Vector{Float64},
    b::Vector{Float64},
)::Vector{Float64}
    n = length(d)
    c_star = similar(du)
    d_star = similar(b)
    c_star[1] = du[1] / d[1]
    d_star[1] = b[1] / d[1]
    @inbounds for i in 2:n
        denom = d[i] - dl[i - 1] * c_star[i - 1]
        if i < n
            c_star[i] = du[i] / denom
        end
        d_star[i] = (b[i] - dl[i - 1] * d_star[i - 1]) / denom
    end
    x[n] = d_star[n]
    @inbounds for i in (n - 1):-1:1
        x[i] = d_star[i] - c_star[i] * x[i + 1]
    end
    return x
end

function _crossing_outer_thickness(
    rc::AbstractVector{<:Real},
    vals::AbstractVector{<:Real},
    R_p::Float64,
    threshold::Float64;
    outer_above::Bool=true,
)::Float64
    Nr = length(rc)
    Nr == 0 && return 0.0
    is_lid(v) = outer_above ? (v > threshold) : (v < threshold)
    !is_lid(vals[Nr]) && return 0.0
    all(is_lid, vals) && return R_p
    for i in Nr:-1:2
        if is_lid(vals[i]) && !is_lid(vals[i - 1])
            dv = Float64(vals[i]) - Float64(vals[i - 1])
            w = abs(dv) > 1.0e-15 ? (threshold - Float64(vals[i - 1])) / dv : 0.5
            r_cross =
                Float64(rc[i - 1]) +
                clamp(w, 0.0, 1.0) * (Float64(rc[i]) - Float64(rc[i - 1]))
            return clamp(R_p - r_cross, 0.0, R_p)
        end
    end
    return 0.0
end

"""
    solve_planetesimal_1d(; R_p=50_000.0, t_form_yr=1.0e6, dt_yr=2000.0, n_steps=500, Nr=160, spherical=false, rho_sil=RHO_SIL_REF, cp_sil=CP_SIL_L0_REF, k_sil=K_SIL_REF, T_surf=T_SPACE_REF, ratio_al=RATIO_AL_CAI_REF, porosity_active=false, phi_init=0.0, melting_active=false, T_sol=T_SOLIDUS_HERZBERG_K, T_liq=T_LIQUIDUS_WADE_WOOD_K, L_melt=L_MELT_SIL_J_KG, soft_turb_mode=:none, d7_unattenuated_rho=false, lag_one_step=false, include_long_lived=false, coreformation_active=false, Xfe_init=XFE_BULK_L3_REF, T_init_profile=nothing) -> NamedTuple

Solve 1-D radial thermochemical evolution of a cylindrical (`spherical = false`, `A/V = 2/R`)
or spherical (`spherical = true`, `A/V = 3/R`) planetesimal by conservative implicit
backward-Euler finite volumes across rungs L0 through L3.
"""
function solve_planetesimal_1d(;
    R_p::Real=50_000.0,
    t_form_yr::Real=1.0e6,
    dt_yr::Real=2000.0,
    n_steps::Int=500,
    Nr::Int=160,
    spherical::Bool=false,
    rho_sil::Real=RHO_SIL_REF,
    cp_sil::Real=CP_SIL_L0_REF,
    k_sil::Real=K_SIL_REF,
    T_surf::Real=T_SPACE_REF,
    ratio_al::Real=RATIO_AL_CAI_REF,
    porosity_active::Bool=false,
    phi_init::Real=0.0,
    melting_active::Bool=false,
    T_sol::Real=T_SOLIDUS_HERZBERG_K,
    T_liq::Real=T_LIQUIDUS_WADE_WOOD_K,
    L_melt::Real=L_MELT_SIL_J_KG,
    soft_turb_mode::Symbol=:none,
    d7_unattenuated_rho::Bool=false,
    lag_one_step::Bool=false,
    include_long_lived::Bool=false,
    coreformation_active::Bool=false,
    Xfe_init::Real=XFE_BULK_L3_REF,
    sticky_air_dx_m::Real=0.0,
    T_init_profile::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::NamedTuple
    (isfinite(R_p) && R_p > 0.0) ||
        throw(DomainError(R_p, "R_p must be positive and finite"))
    (isfinite(t_form_yr) && t_form_yr >= 0.0) ||
        throw(DomainError(t_form_yr, "t_form_yr must be non-negative and finite"))
    (isfinite(dt_yr) && dt_yr > 0.0) ||
        throw(DomainError(dt_yr, "dt_yr must be positive and finite"))
    n_steps >= 1 || throw(DomainError(n_steps, "n_steps must be >= 1"))
    Nr >= 8 || throw(DomainError(Nr, "Nr must be >= 8"))
    (isfinite(phi_init) && 0.0 <= phi_init < 1.0) ||
        throw(DomainError(phi_init, "phi_init must be finite and in [0, 1)"))
    (isfinite(sticky_air_dx_m) && sticky_air_dx_m >= 0.0) || throw(
        DomainError(sticky_air_dx_m, "sticky_air_dx_m must be finite and non-negative")
    )
    soft_turb_mode in (:none, :erebus, :i2elvis) ||
        throw(ArgumentError("Unsupported soft_turb_mode '$soft_turb_mode'"))
    if T_init_profile !== nothing && length(T_init_profile) != Nr
        throw(ArgumentError("T_init_profile length must equal Nr ($Nr)"))
    end

    rp = Float64(R_p)
    dr = rp / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    A = spherical ? [4.0 * pi * r^2 for r in rf] : [2.0 * pi * r for r in rf]
    V = if spherical
        [(4.0 * pi / 3.0) * (rf[i + 1]^3 - rf[i]^3) for i in 1:Nr]
    else
        [pi * (rf[i + 1]^2 - rf[i]^2) for i in 1:Nr]
    end

    rho_s = Float64(rho_sil)
    cp_s = Float64(cp_sil)
    rhocp_s = rho_s * cp_s
    k_s = Float64(k_sil)
    tsurf = Float64(T_surf)
    dt_s = Float64(dt_yr) * JULIAN_YEAR_S
    tau_al = i2elvis_tau_al_s()

    phi =
        porosity_active ? fill(min(Float64(phi_init), PHI_CAP_REF), Nr) : zeros(Float64, Nr)
    xfe = coreformation_active ? fill(Float64(Xfe_init), Nr) : zeros(Float64, Nr)

    rho_grain(xf) = (1.0 - xf) * rho_s + xf * RHO_METAL_REF
    if porosity_active && phi_init > 0.0
        for _ in 1:60
            rho_eff = [rho_grain(xfe[i]) * (1.0 - phi[i]) for i in 1:Nr]
            P_c = _hydrostatic_pressure_1d(rf, rc, rho_eff; spherical=spherical)
            phi_next = [
                min(
                    phi[i],
                    Erebus.phi_cold(max(0.0, P_c[i] - PORE_PRESSURE_PA) * 1.0e-5),
                    PHI_CAP_REF,
                ) for i in 1:Nr
            ]
            maximum(abs.(phi_next .- phi)) < 1.0e-13 && (phi=phi_next; break)
            phi = phi_next
        end
    end
    phi0 = copy(phi)

    T = T_init_profile === nothing ? fill(tsurf, Nr) : Float64.(T_init_profile)
    T_max = copy(T)
    T_new = similar(T)
    dl = zeros(Float64, Nr - 1)
    diag_v = zeros(Float64, Nr)
    du = zeros(Float64, Nr - 1)
    rhs = zeros(Float64, Nr)
    cond = zeros(Float64, Nr + 1)

    T_peak_K = maximum(T)
    t_peak_yr = Float64(t_form_yr)
    T_c_hist = Vector{Float64}(undef, n_steps)
    t_hist_yr = Vector{Float64}(undef, n_steps)
    energy_res_max = 0.0

    # Initial solid-matrix metal inventory for L3 conservation verification.
    fe_vol_init = sum(V[i] * xfe[i] for i in 1:Nr)

    for step in 1:n_steps
        t_step_start_yr = Float64(t_form_yr) + (step - 1) * Float64(dt_yr)
        rho_eff = [
            rho_grain(xfe[i]) * (d7_unattenuated_rho ? 1.0 : (1.0 - phi[i])) for i in 1:Nr
        ]
        P_c = _hydrostatic_pressure_1d(rf, rc, rho_eff; spherical=spherical)

        if porosity_active
            for i in 1:Nr
                p_net_bar = max(0.0, P_c[i] - PORE_PRESSURE_PA) * 1.0e-5
                phi_cold_cur = min(
                    Float64(phi_init), Erebus.phi_cold(p_net_bar), PHI_CAP_REF
                )
                phi0[i] = min(phi0[i], phi_cold_cur)
                phi_cp = min(phi[i], phi0[i])
                if T[i] >= T_SINTER_REF && phi_cp > 0.0 && p_net_bar > 0.0
                    phi[i], _, _ = Erebus.sinter_porosity_step(
                        phi_cp,
                        phi0[i],
                        p_net_bar,
                        T[i],
                        dt_s;
                        R0=GRAIN_RADIUS_M_REF,
                        A=A_SINTER_REF,
                        E_act=E_ACT_SINTER_REF,
                        n=N_SINTER_REF,
                    )
                else
                    phi[i] = phi_cp
                end
            end
            for i in 1:Nr
                rho_eff[i] =
                    rho_grain(xfe[i]) * (d7_unattenuated_rho ? 1.0 : (1.0 - phi[i]))
            end
        end

        if coreformation_active
            # Conservative radial 1-D percolation & settling of molten Fe-FeS toward r = 0.
            cf_def = CoreFormationConfig()
            phi_pack = cf_def.phi_pack
            phi_res = cf_def.phi_residual
            phi_crit = cf_def.phi_crit_perc
            t_fe_eut = cf_def.T_eutectic
            dt_fe_melt = max(cf_def.dT_metal, 1.0)
            transport = METAL_TRANSPORT
            for _ in 1:transport.substeps
                dt_sub = dt_s / transport.substeps
                g_face = zeros(Float64, Nr + 1)
                enc = 0.0
                for i in 1:Nr
                    if spherical
                        enc += (rf[i + 1]^3 - rf[i]^3) * rho_eff[i] / 3.0
                        g_face[i + 1] = 4.0 * pi * GRAV_G_REF * enc / (rf[i + 1]^2)
                    else
                        enc += 0.5 * (rf[i + 1]^2 - rf[i]^2) * rho_eff[i]
                        g_face[i + 1] = (8.0 * pi * GRAV_G_REF / 3.0) * enc / rf[i + 1]
                    end
                end
                for i in 2:Nr
                    (
                        phi[i] < transport.max_porosity &&
                        phi[i - 1] < transport.max_porosity
                    ) || continue
                    T_up = T[i]
                    f_fe_liq = clamp((T_up - t_fe_eut) / dt_fe_melt, 0.0, 1.0)
                    f_fe_liq <= 0.0 && continue
                    xf_mob = max(0.0, xfe[i] * f_fe_liq - phi_res)
                    xf_mob <= 0.0 && continue
                    cap_down = max(0.0, phi_pack - xfe[i - 1])
                    cap_down <= transport.min_room && continue
                    F_sil = melting_active ? _melt_frac_0bar(T_up, T_sol, T_liq) : 0.0
                    v_in = if F_sil >= F_DISAGG_THRESHOLD
                        d_drop = transport.diameter_m
                        drho = RHO_METAL_REF - RHO_MELT_REF
                        v_st = drho * g_face[i] * d_drop^2 / (18.0 * ETA_FLUID_SIL_REF)
                        v_st *
                        (1.0 - clamp(xfe[i], 0.0, transport.max_fraction))^transport.hindrance
                    elseif xfe[i] * f_fe_liq > phi_crit
                        k_perm =
                            transport.permeability_m2 *
                            ((xfe[i] * f_fe_liq - phi_crit) / transport.fraction_scale)^transport.exponent
                        (RHO_METAL_REF - rho_s) * g_face[i] * k_perm /
                        transport.viscosity_Pa_s
                    else
                        0.0
                    end
                    v_in <= 0.0 && continue
                    vol_avail = V[i] * xf_mob
                    vol_room = V[i - 1] * cap_down
                    dvol = min(
                        A[i] * v_in * dt_sub * xf_mob,
                        transport.available_share * vol_avail,
                        transport.room_share * vol_room,
                    )
                    if dvol > 0.0
                        xfe[i] -= dvol / V[i]
                        xfe[i - 1] += dvol / V[i - 1]
                    end
                end
            end
        end

        q_spec = if Float64(ratio_al) <= 0.0
            0.0
        elseif lag_one_step
            i2elvis_specific_power_W_kg(
                t_step_start_yr;
                ratio_al=ratio_al,
                include_long_lived=include_long_lived,
            )
        else
            q_start = i2elvis_specific_power_W_kg(
                t_step_start_yr; ratio_al=ratio_al, include_long_lived=false
            )
            r_decay = dt_s / tau_al
            q_avg = q_start * (-expm1(-r_decay) / r_decay)
            if include_long_lived
                q_ll = i2elvis_specific_power_W_kg(
                    t_step_start_yr + 0.5 * Float64(dt_yr);
                    ratio_al=0.0,
                    include_long_lived=true,
                )
                q_avg + q_ll
            else
                q_avg
            end
        end

        k_cell = Vector{Float64}(undef, Nr)
        C_cell = Vector{Float64}(undef, Nr)
        H_cell = Vector{Float64}(undef, Nr)
        xfe0_factor =
            coreformation_active ? (1.0 / max(1.0 - Float64(Xfe_init), 1.0e-6)) : 1.0

        for i in 1:Nr
            solid_frac = d7_unattenuated_rho ? 1.0 : (1.0 - phi[i])
            k_mat = if coreformation_active
                PSV.k_mixture_ref(k_s, K_METAL_REF, xfe[i])
            else
                k_s
            end
            k_por = porosity_active ? Erebus.k_porous(k_mat, phi[i]) : k_mat
            k_base = if melting_active
                _soft_turb_k_1d(
                    k_por,
                    T[i];
                    mode=soft_turb_mode,
                    T_sol=Float64(T_sol),
                    T_liq=Float64(T_liq),
                    T_surf=tsurf,
                )
            else
                k_por
            end
            if sticky_air_dx_m > 0.0
                delta_air = AIR_WIDTH_CELLS * Float64(sticky_air_dx_m)
                w_air = if rc[i] > rp - delta_air
                    ((rc[i] - (rp - delta_air)) / delta_air)^3
                else
                    0.0
                end
                k_cell[i] = (1.0 - w_air) * k_base + w_air * K_AIR_REF
            else
                k_cell[i] = k_base
            end

            c_sil = if melting_active
                Erebus.rhocp_apparent_silicate(
                    T[i],
                    0.0,
                    rhocp_s,
                    rho_s,
                    1;
                    T_sol=Float64(T_sol),
                    T_liq=Float64(T_liq),
                    L_melt=Float64(L_melt),
                    active=true,
                )
            else
                rhocp_s
            end
            c_mat = if coreformation_active
                cf_c = CoreFormationConfig()
                c_base = Erebus.metal_blended_heat_capacity(c_sil, RHOCP_METAL_REF, xfe[i])
                if cf_c.T_eutectic <= T[i] <= (cf_c.T_eutectic + cf_c.dT_metal)
                    c_base +
                    xfe[i] * RHO_METAL_SOLID_REF * cf_c.L_metal / max(cf_c.dT_metal, 1.0)
                else
                    c_base
                end
            else
                c_sil
            end
            C_cell[i] = c_mat * solid_frac

            sil_share = coreformation_active ? ((1.0 - xfe[i]) * xfe0_factor) : 1.0
            H_cell[i] = rho_s * solid_frac * sil_share * q_spec
        end

        cond[1] = 0.0
        for i in 2:Nr
            cond[i] = A[i] / (0.5 * dr / k_cell[i - 1] + 0.5 * dr / k_cell[i])
        end
        cond[Nr + 1] = A[Nr + 1] * k_cell[Nr] / (0.5 * dr)

        for i in 1:Nr
            cap_dt = V[i] * C_cell[i] / dt_s
            c_left = cond[i]
            c_right = cond[i + 1]
            diag_v[i] = cap_dt + c_left + c_right
            if i > 1
                dl[i - 1] = -c_left
            end
            if i < Nr
                du[i] = -c_right
            end
            rhs[i] = cap_dt * T[i] + V[i] * H_cell[i] + (i == Nr ? c_right * tsurf : 0.0)
        end

        _tridiag_solve!(T_new, dl, diag_v, du, rhs)

        # Discrete step energy conservation check: stored == generated - surface_flux.
        stored_step = sum(V[i] * C_cell[i] * (T_new[i] - T[i]) for i in 1:Nr)
        gen_step = dt_s * sum(V[i] * H_cell[i] for i in 1:Nr)
        loss_step = dt_s * cond[Nr + 1] * (T_new[Nr] - tsurf)
        scale_step =
            sum(abs(V[i] * C_cell[i] * (T_new[i] - T[i])) for i in 1:Nr) +
            abs(gen_step) +
            abs(loss_step)
        if scale_step > 0.0
            energy_res_max = max(
                energy_res_max, abs(stored_step - (gen_step - loss_step)) / scale_step
            )
        end

        copyto!(T, T_new)
        @inbounds for i in 1:Nr
            if T[i] > T_max[i]
                T_max[i] = T[i]
            end
        end
        t_now_yr = Float64(t_form_yr) + step * Float64(dt_yr)
        t_hist_yr[step] = t_now_yr
        T_c_hist[step] = T[1]
        cur_max = maximum(T)
        if cur_max > T_peak_K
            T_peak_K = cur_max
            t_peak_yr = t_now_yr
        end
    end

    dphi_sint = phi0 .- phi
    d_phi40 = if porosity_active
        _crossing_outer_thickness(rc, phi, rp, SHELL_POROSITY; outer_above=true)
    else
        0.0
    end
    d_unsint = if porosity_active
        _crossing_outer_thickness(rc, dphi_sint, rp, UNSINTERED_DPHI; outer_above=false)
    else
        0.0
    end
    F_max_prof = [
        melting_active ? _melt_frac_0bar(tm, Float64(T_sol), Float64(T_liq)) : 0.0 for
        tm in T_max
    ]
    r_core_m = if coreformation_active
        rp - _crossing_outer_thickness(rc, xfe, rp, CORE_METAL_FRACTION; outer_above=false)
    else
        0.0
    end
    fe_vol_final = sum(V[i] * xfe[i] for i in 1:Nr)
    fe_rel_drift = fe_vol_init > 0.0 ? abs(fe_vol_final - fe_vol_init) / fe_vol_init : 0.0

    # Volume-weighted differentiation fractions from T_max(r) matching i2elvis proxies.
    v_tot = sum(V)
    v_perco = sum(V[i] for i in 1:Nr if T_max[i] >= T_PERCO_ISOTHERM_K; init=0.0)
    v_melt2 = sum(
        V[i] for i in 1:Nr if
        _melt_frac_0bar(T_max[i], T_SOLIDUS_HERZBERG_K, T_LIQUIDUS_WADE_WOOD_K) >=
        F_DISAGG_THRESHOLD;
        init=0.0,
    )

    return (;
        r=rc,
        rf,
        T,
        T_max,
        phi,
        phi0,
        xfe,
        F_max_profile=F_max_prof,
        F_max=maximum(F_max_prof),
        T_centre_final=T[1],
        T_peak_K,
        t_peak_yr,
        t_hist_yr,
        T_c_hist,
        phi_centre_final=phi[1],
        d_shell_phi40_m=d_phi40,
        d_shell_phi40_frac=d_phi40 / rp,
        d_shell_unsintered_m=d_unsint,
        d_shell_unsintered_frac=d_unsint / rp,
        r_core_m,
        r_core_frac=r_core_m / rp,
        perco_frac=v_perco / v_tot,
        melt2_frac=v_melt2 / v_tot,
        fe_rel_drift,
        energy_rel_err=energy_res_max,
    )
end

"""
    expected_prn_byte_size(xnumx, ynumy, rocknum, bondnum, marknum) -> Int

Return exact expected byte size of a little-endian x86_64 `i2elvis_planet` binary `.prn`
snapshot (`4` type-size bytes + `232` scalar header bytes + `196 * rocknum` rock bytes +
`112 * xnumx * ynumy` node bytes + `4 * (xnumx + ynumy)` gridline bytes +
`40 * (bondnum - 1)` boundary bytes + `39 * (marknum + 1)` marker bytes).
"""
function expected_prn_byte_size(
    xnumx::Integer, ynumy::Integer, rocknum::Integer, bondnum::Integer, marknum::Integer
)::Int
    (xnumx >= 2 && ynumy >= 2 && rocknum >= 1 && bondnum >= 1 && marknum >= 0) ||
        throw(DomainError((xnumx, ynumy, rocknum, bondnum, marknum), "Invalid .prn counts"))
    nodenum = Int(xnumx) * Int(ynumy)
    return 4 +
           232 +
           196 * Int(rocknum) +
           112 * nodenum +
           4 * (Int(xnumx) + Int(ynumy)) +
           40 * (Int(bondnum) - 1) +
           39 * (Int(marknum) + 1)
end

"""
    write_synthetic_i2elvis_prn(path; xnumx=11, ynumy=11, rocknum=7, bondnum=25, marknum=160, r_planet_m=50_000.0, timesum_yr=1.5e6, T_centre_K=1700.0, T_surf_K=290.0, phi_lid=0.44) -> String

Write a synthetic binary `.prn` file matching the x86_64 binary snapshot specification of
`i2elvis_planet` for unit-testing `.prn` parsing and radial diagnostic extraction.
"""
function write_synthetic_i2elvis_prn(
    path::String;
    xnumx::Int=11,
    ynumy::Int=11,
    rocknum::Int=7,
    bondnum::Int=25,
    marknum::Int=160,
    r_planet_m::Float64=50_000.0,
    timesum_yr::Float64=1.5e6,
    T_centre_K::Float64=1700.0,
    T_surf_K::Float64=290.0,
    phi_lid::Float64=0.44,
)::String
    xsize = 4.0 * r_planet_m
    ysize = 4.0 * r_planet_m
    xc = 0.5 * xsize
    yc = 0.5 * ysize
    open(path, "w") do io
        write(io, UInt8(4), UInt8(8), UInt8(4), UInt8(8))
        write(io, Int64(xnumx), Int64(ynumy), Int64(4), Int64(4), Int64(marknum))
        write(io, xsize, ysize, 0.3, 0.3, 0.3, 0.75)
        write(io, Int64(0), 1.0, Int64(1), Int64(1))
        write(io, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, r_planet_m, T_surf_K)
        write(io, 4.0e6, 5.25, 0.0)
        write(io, Int32(rocknum), Int64(bondnum), Int32(1), timesum_yr)

        # Rock property table: 1 x Int32 array + 24 x Float64 arrays of length rocknum.
        for _ in 1:rocknum
            write(io, Int32(0))
        end
        for _ in 1:(24 * rocknum)
            write(io, 0.0)
        end

        gx = collect(range(0.0, xsize; length=xnumx))
        gy = collect(range(0.0, ysize; length=ynumy))
        for ix in 1:xnumx, iy in 1:ynumy
            r = hypot(gx[ix] - xc, gy[iy] - yc)
            inside_node = r < r_planet_m
            tk = if inside_node
                (T_surf_K + (T_centre_K - T_surf_K) * (1.0 - (r / r_planet_m)^2))
            else
                T_surf_K
            end
            ro_node = inside_node ? Float32(RHO_SIL_REF) : Float32(RHO_AIR_REF)
            kt_node = inside_node ? Float32(K_SIL_REF) : Float32(K_AIR_REF)
            ht_node = inside_node ? Float32(1.0e-7) : Float32(0.0)
            write(io, Float32(0.0), Float32(0.0), Float32(0.0))
            write(io, Int64(0), Int64(0), Int64(0))
            for _ in 1:6
                write(io, Float32(0.0))
            end
            write(io, ro_node)
            for _ in 1:6
                write(io, Float32(0.0))
            end
            write(io, Float32(tk), Int64(0))
            write(io, Float32(1000.0), kt_node, ht_node)
        end

        for x in gx
            write(io, Float32(x))
        end
        for y in gy
            write(io, Float32(y))
        end
        for _ in 1:(bondnum - 1)
            write(io, Float32(0.0), Float32(0.0), Float32(0.0), Float32(0.0))
            write(io, Int64(0), Int64(0), Int64(0))
        end

        # Markers 0..marknum inclusive (marknum + 1 records of 39 bytes).
        for m in 0:marknum
            frac = m / max(marknum, 1)
            r = 1.25 * r_planet_m * frac
            ang = 2.0 * pi * ((m * 0.61803398875) % 1.0)
            mx = Float32(xc + r * cos(ang))
            my = Float32(yc + r * sin(ang))
            inside = r <= r_planet_m
            tk = if inside
                T_surf_K + (T_centre_K - T_surf_K) * (1.0 - (r / r_planet_m)^2)
            else
                T_surf_K
            end
            por = inside ? (tk >= 700.0 ? 0.0 : phi_lid) : 0.0
            mt = inside ? (tk >= T_SOLIDUS_HERZBERG_K ? UInt8(26) : UInt8(6)) : UInt8(0)
            write(
                io,
                mx,
                my,
                Float32(tk),
                Float32(0.0),
                Float32(0.0),
                Float32(por),
                Float32(1.0),
                Float32(tk),
                Float32(timesum_yr * 1.0e-6),
            )
            write(io, UInt8(0), UInt8(0), mt)
        end
    end
    return path
end

"""
    read_i2elvis_prn(path::String) -> NamedTuple

Parse a little-endian x86_64 binary `.prn` file written by `i2elvis_planet` (`saver`),
verifying exact type-size header bytes `(4, 8, 4, 8)` and exact file byte length.
"""
function read_i2elvis_prn(path::String)::NamedTuple
    isfile(path) || throw(ArgumentError("Binary .prn file not found: $path"))
    fbytes = filesize(path)
    fbytes >= 236 ||
        throw(ArgumentError("Binary .prn file too short ($fbytes bytes): $path"))

    return open(path, "r") do io
        sz = read(io, 4)
        sz == UInt8[4, 8, 4, 8] || throw(
            ArgumentError(
                "Unexpected .prn type-size header $(Tuple(sz)) in $path; expected (4, 8, 4, 8)",
            ),
        )
        xnumx = Int(ltoh(read(io, Int64)))
        ynumy = Int(ltoh(read(io, Int64)))
        mnumx = Int(ltoh(read(io, Int64)))
        mnumy = Int(ltoh(read(io, Int64)))
        marknum = Int(ltoh(read(io, Int64)))
        xsize = ltoh(read(io, Float64))
        ysize = ltoh(read(io, Float64))
        gamma_eff = ltoh(read(io, Float64))
        memory_fe = ltoh(read(io, Float64))
        memory_si = ltoh(read(io, Float64))
        por_init = ltoh(read(io, Float64))
        growth_model = Int(ltoh(read(io, Int64)))
        gr_init = ltoh(read(io, Float64))
        znumz = Int(ltoh(read(io, Int64)))
        corr2d3d = Int(ltoh(read(io, Int64)))
        pinit = ltoh(read(io, Float64))
        for _ in 1:4
            read(io, Float64)
        end
        gxkoef = ltoh(read(io, Float64))
        gykoef = ltoh(read(io, Float64))
        tmp_ambient = ltoh(read(io, Float64))
        timeexit_yr = ltoh(read(io, Float64))
        al2627_scaled = ltoh(read(io, Float64))
        fe6056_scaled = ltoh(read(io, Float64))
        rocknum = Int(ltoh(read(io, Int32)))
        bondnum = Int(ltoh(read(io, Int64)))
        n0_cycle = Int(ltoh(read(io, Int32)))
        timesum_yr = ltoh(read(io, Float64))

        exp_size = try
            expected_prn_byte_size(xnumx, ynumy, rocknum, bondnum, marknum)
        catch err
            throw(ArgumentError("Corrupt counts in .prn header of $path: $err"))
        end
        fbytes == exp_size || throw(
            ArgumentError(
                "Binary .prn byte length mismatch in $path: got $fbytes, expected $exp_size",
            ),
        )

        skip(io, 196 * rocknum)

        # Nodes: x outer (1..xnumx), y inner (1..ynumy), 112 bytes per node.
        tk_grid = Matrix{Float64}(undef, ynumy, xnumx)
        ro_grid = Matrix{Float64}(undef, ynumy, xnumx)
        kt_grid = Matrix{Float64}(undef, ynumy, xnumx)
        ht_grid = Matrix{Float64}(undef, ynumy, xnumx)
        node_buf = Vector{UInt8}(undef, 112)
        for ix in 1:xnumx, iy in 1:ynumy
            read!(io, node_buf)
            # Byte offsets inside 112-byte node record:
            # 3*f32 (12) + 3*i64 (24) + 6*f32 (24) = 60 -> ro at 61..64;
            # + 6*f32 (24) = 88 -> tk at 89..92; + i64 (8) + cp f32 (4) = 104 -> kt 105..108, ht 109..112.
            ro_grid[iy, ix] = Float64(ltoh(reinterpret(Float32, @view(node_buf[61:64]))[1]))
            tk_grid[iy, ix] = Float64(ltoh(reinterpret(Float32, @view(node_buf[89:92]))[1]))
            kt_grid[iy, ix] = Float64(
                ltoh(reinterpret(Float32, @view(node_buf[105:108]))[1])
            )
            ht_grid[iy, ix] = Float64(
                ltoh(reinterpret(Float32, @view(node_buf[109:112]))[1])
            )
        end

        gx = [Float64(ltoh(read(io, Float32))) for _ in 1:xnumx]
        gy = [Float64(ltoh(read(io, Float32))) for _ in 1:ynumy]
        skip(io, 40 * (bondnum - 1))

        n_m = marknum + 1
        markx = Vector{Float64}(undef, n_m)
        marky = Vector{Float64}(undef, n_m)
        markk = Vector{Float64}(undef, n_m)
        markpor = Vector{Float64}(undef, n_m)
        marktmax = Vector{Float64}(undef, n_m)
        markt = Vector{UInt8}(undef, n_m)
        mbuf = Vector{UInt8}(undef, 39)
        for m in 1:n_m
            read!(io, mbuf)
            fvals = reinterpret(Float32, @view(mbuf[1:36]))
            markx[m] = Float64(ltoh(fvals[1]))
            marky[m] = Float64(ltoh(fvals[2]))
            markk[m] = Float64(ltoh(fvals[3]))
            markpor[m] = Float64(ltoh(fvals[6]))
            marktmax[m] = Float64(ltoh(fvals[8]))
            markt[m] = mbuf[39]
        end

        hdr = (;
            xnumx,
            ynumy,
            mnumx,
            mnumy,
            marknum,
            xsize,
            ysize,
            gamma_eff,
            memory_fe,
            memory_si,
            por_init,
            growth_model,
            gr_init,
            znumz,
            corr2d3d,
            pinit,
            gxkoef,
            gykoef,
            tmp_ambient,
            timeexit_yr,
            ratio_al=al2627_scaled * 1.0e-5,
            ratio_fe=fe6056_scaled * 1.0e-8,
            rocknum,
            bondnum,
            n0_cycle,
            timesum_yr,
        )
        return (;
            header=hdr,
            gx,
            gy,
            tk_grid,
            ro_grid,
            kt_grid,
            ht_grid,
            markx,
            marky,
            markk,
            markpor,
            marktmax,
            markt,
        )
    end
end

function _bin_radial_markers(
    r_m::Vector{Float64},
    T_m::Vector{Float64},
    Tmax_m::Vector{Float64},
    phi_m::Vector{Float64},
    phi0_m::Vector{Float64},
    R_p::Float64,
    dx::Float64,
)::NamedTuple
    dr_bin = max(0.5 * dx, R_p / 80.0)
    n_bins = max(4, round(Int, R_p / dr_bin))
    dr = R_p / n_bins
    r_centres = [(b - 0.5) * dr for b in 1:n_bins]
    t_sum = zeros(Float64, n_bins)
    tmax_sum = zeros(Float64, n_bins)
    phi_sum = zeros(Float64, n_bins)
    phi0_sum = zeros(Float64, n_bins)
    counts = zeros(Int, n_bins)

    @inbounds for idx in eachindex(r_m)
        r = r_m[idx]
        r > R_p && continue
        b = clamp(Int(floor(r / dr)) + 1, 1, n_bins)
        t_sum[b] += T_m[idx]
        tmax_sum[b] += Tmax_m[idx]
        phi_sum[b] += phi_m[idx]
        phi0_sum[b] += phi0_m[idx]
        counts[b] += 1
    end

    T_bin = Float64[]
    Tmax_bin = Float64[]
    phi_bin = Float64[]
    dphi_bin = Float64[]
    r_valid = Float64[]
    for b in 1:n_bins
        counts[b] == 0 && continue
        inv_c = 1.0 / counts[b]
        push!(r_valid, r_centres[b])
        push!(T_bin, t_sum[b] * inv_c)
        push!(Tmax_bin, tmax_sum[b] * inv_c)
        pb = phi_sum[b] * inv_c
        p0b = phi0_sum[b] * inv_c
        push!(phi_bin, pb)
        push!(dphi_bin, max(0.0, p0b - pb))
    end

    r_core_cut = max(0.12 * R_p, 1.5 * dx)
    c_vals = [T_m[i] for i in eachindex(r_m) if r_m[i] <= r_core_cut]
    T_centre_K = isempty(c_vals) ? (isempty(T_bin) ? NaN : T_bin[1]) : _mean_slice(c_vals)
    T_peak_shell_K = isempty(Tmax_bin) ? T_centre_K : maximum(Tmax_bin)
    d_phi40 = _crossing_outer_thickness(
        r_valid, phi_bin, R_p, SHELL_POROSITY; outer_above=true
    )
    d_unsint = _crossing_outer_thickness(
        r_valid, dphi_bin, R_p, UNSINTERED_DPHI; outer_above=false
    )

    return (;
        r_bin=r_valid,
        T_bin,
        Tmax_bin,
        phi_bin,
        dphi_bin,
        T_centre_K,
        T_peak_shell_K,
        d_shell_phi40_m=d_phi40,
        d_shell_phi40_frac=d_phi40 / R_p,
        d_shell_unsintered_m=d_unsint,
        d_shell_unsintered_frac=d_unsint / R_p,
    )
end

function _cold_pressed_profile_1d(R_p::Float64, por_init::Float64; Nr::Int=120)
    dr = R_p / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    phi = fill(min(por_init, PHI_CAP_REF), Nr)
    for _ in 1:50
        rho_eff = [RHO_SIL_REF * (1.0 - phi[i]) for i in 1:Nr]
        P_c = _hydrostatic_pressure_1d(rf, rc, rho_eff; spherical=false, p_surf=0.0)
        phi_next = [
            min(por_init, Erebus.phi_cold(max(0.0, P_c[i]) * 1.0e-5), PHI_CAP_REF) for
            i in 1:Nr
        ]
        maximum(abs.(phi_next .- phi)) < 1.0e-12 && (phi=phi_next; break)
        phi = phi_next
    end
    return rc, phi
end

"""
    summarize_i2elvis_prn(snap; phi_cold_ref=nothing, dd1_markpor=nothing) -> NamedTuple

Extract radial temperature/porosity profiles, porous lid depths, melt fractions, and offline
`marktmax` differentiation fractions (`T_max >= 1273.15 K` and `F_max >= 0.40`) from a parsed
`i2elvis_planet` `.prn` snapshot.
"""
function summarize_i2elvis_prn(
    snap::NamedTuple;
    phi_cold_ref::Union{Nothing,Real}=nothing,
    dd1_markpor::Union{Nothing,AbstractVector{<:Real}}=nothing,
)::NamedTuple
    hdr = snap.header
    R_p = hdr.gykoef
    xc = 0.5 * hdr.xsize
    yc = 0.5 * hdr.ysize
    dx = hdr.xsize / (hdr.xnumx - 1)
    use_dd1 = dd1_markpor !== nothing && length(dd1_markpor) == length(snap.markpor)
    rc_cp, phi_cp_prof = if phi_cold_ref === nothing && !use_dd1 && hdr.por_init > 0.0
        _cold_pressed_profile_1d(R_p, hdr.por_init)
    else
        (Float64[], Float64[])
    end

    r_sil = Float64[]
    T_sil = Float64[]
    Tmax_sil = Float64[]
    phi_sil = Float64[]
    phi0_sil = Float64[]
    n_perco = 0
    n_melt2 = 0
    for m in eachindex(snap.markt)
        mt = snap.markt[m]
        (mt == 0x05 || mt == 0x06 || mt == 0x19 || mt == 0x1a) || continue
        r = hypot(snap.markx[m] - xc, snap.marky[m] - yc)
        t_cur = snap.markk[m]
        tm_cur = max(snap.marktmax[m], t_cur)
        # Markers whose lifetime peak temperature remained below 700 K experienced zero hot
        # sintering in i2elvis_planet, so their cold-pressed baseline equals current markpor.
        phi0_m = if tm_cur < T_SINTER_REF
            snap.markpor[m]
        elseif phi_cold_ref !== nothing
            Float64(phi_cold_ref)
        elseif use_dd1
            Float64(dd1_markpor[m])
        elseif !isempty(rc_cp)
            idx_cp = clamp(Int(floor(r / (R_p / length(rc_cp)))) + 1, 1, length(rc_cp))
            phi_cp_prof[idx_cp]
        else
            0.0
        end
        push!(r_sil, r)
        push!(T_sil, t_cur)
        push!(Tmax_sil, tm_cur)
        push!(phi_sil, snap.markpor[m])
        push!(phi0_sil, max(phi0_m, snap.markpor[m]))
        if tm_cur >= T_PERCO_ISOTHERM_K
            n_perco += 1
        end
        if _melt_frac_0bar(tm_cur, T_SOLIDUS_HERZBERG_K, T_LIQUIDUS_WADE_WOOD_K) >=
            F_DISAGG_THRESHOLD
            n_melt2 += 1
        end
    end

    n_tot = length(r_sil)
    n_tot > 0 || throw(ArgumentError("Snapshot contains zero silicate markers"))
    binned = _bin_radial_markers(r_sil, T_sil, Tmax_sil, phi_sil, phi0_sil, R_p, dx)
    F_max_shell = maximum(
        _melt_frac_0bar(tm, T_SOLIDUS_HERZBERG_K, T_LIQUIDUS_WADE_WOOD_K) for
        tm in binned.Tmax_bin
    )

    return (;
        timesum_yr=hdr.timesum_yr,
        R_p_m=R_p,
        dx,
        n_silicate_markers=n_tot,
        T_centre_K=binned.T_centre_K,
        T_peak_K=binned.T_peak_shell_K,
        F_max=F_max_shell,
        d_shell_phi40_m=binned.d_shell_phi40_m,
        d_shell_phi40_frac=binned.d_shell_phi40_frac,
        d_shell_unsintered_m=binned.d_shell_unsintered_m,
        d_shell_unsintered_frac=binned.d_shell_unsintered_frac,
        perco_frac=n_perco / n_tot,
        melt2_frac=n_melt2 / n_tot,
        r_bin=binned.r_bin,
        T_bin=binned.T_bin,
        Tmax_bin=binned.Tmax_bin,
        phi_bin=binned.phi_bin,
    )
end

"""
    validate_i2elvis_run_log(log_path::String; throw_on_error=false) -> Bool

Verify that an `i2elvis_planet` stdout log contains the explicit `"Reached timeexit"` clean
completion banner and contains no `"Space out"` or `"EXIT PROGRAM"` error banners.
"""
function validate_i2elvis_run_log(log_path::String; throw_on_error::Bool=false)::Bool
    if !isfile(log_path)
        throw_on_error && throw(ArgumentError("i2elvis log file not found: $log_path"))
        return false
    end
    txt = read(log_path, String)
    ok =
        occursin("Reached timeexit", txt) &&
        !occursin("Space out", txt) &&
        !occursin("EXIT PROGRAM", txt)
    if !ok && throw_on_error
        throw(
            ArgumentError(
                "i2elvis log $log_path missing 'Reached timeexit' or contains fatal banner"
            ),
        )
    end
    return ok
end

function _profile_rmse_vs_1d(
    r_bin::AbstractVector{<:Real},
    T_bin::AbstractVector{<:Real},
    r_1d::AbstractVector{<:Real},
    T_1d::AbstractVector{<:Real},
)::Float64
    isempty(r_bin) && return NaN
    sq_sum = 0.0
    n = 0
    for (rb, tb) in zip(r_bin, T_bin)
        idx = argmin(abs.(r_1d .- Float64(rb)))
        d = Float64(tb) - Float64(T_1d[idx])
        sq_sum += d * d
        n += 1
    end
    return sqrt(sq_sum / max(n, 1))
end

"""
    write_erebus_case_toml(path; rung=:L0, baseline=:Hot, Nx=101, dt_yr=2000.0, n_steps=nothing, phi_init=nothing, matched=true, spherical=false, heatdif=1.0, seed=CI_SEED, R_p_override=nothing, t_form_override=nothing) -> String

Write a validated `Erebus.jl` configuration TOML for any cross-code verification rung (`:L0`, `:L1`,
`:L2a`, `:L2b`, `:L2c`, `:L3_control`, `:L3_active`, or `:L3`).
"""
function write_erebus_case_toml(
    path::String;
    rung::Symbol=:L0,
    baseline::Symbol=:Hot,
    Nx::Int=SUITE_NX_CANONICAL,
    dt_yr::Real=SUITE_DT_YR,
    n_steps::Union{Nothing,Int}=nothing,
    phi_init::Union{Nothing,Real}=nothing,
    matched::Bool=true,
    spherical::Bool=false,
    heatdif::Real=1.0,
    seed::Int=CI_SEED,
    R_p_override::Union{Nothing,Real}=nothing,
    t_form_override::Union{Nothing,Real}=nothing,
    L_box_override::Union{Nothing,Real}=nothing,
    surface_temperature::String="sticky_air",
)::String
    haskey(BASELINE_SPECS, baseline) || throw(ArgumentError("Unknown baseline '$baseline'"))
    rung in (:L0, :L1, :L2a, :L2b, :L2c, :L3, :L3_active, :L3_control) ||
        throw(ArgumentError("Unknown rung '$rung'"))
    surface_temperature in ("sticky_air", "fixed") ||
        throw(ArgumentError("Unsupported surface_temperature '$surface_temperature'"))

    spec = BASELINE_SPECS[baseline]
    R_p = Float64(something(R_p_override, spec.R_p_m))
    t_form_yr = Float64(something(t_form_override, spec.t_form_yr))
    adaptive_suite = n_steps === nothing
    nst_nom = something(n_steps, round(Int, spec.duration_yr / Float64(dt_yr)))
    t_target_yr = t_form_yr + nst_nom * Float64(dt_yr)
    t_end_yr = adaptive_suite ? (t_target_yr - 1.0) : t_target_yr
    nst = adaptive_suite ? (12 * nst_nom) : nst_nom
    L_box = Float64(something(L_box_override, 4.0 * R_p))

    por_on = rung in (:L1, :L2c, :L3, :L3_active, :L3_control)
    phi0 = Float64(something(phi_init, por_on ? PHI_INIT_L1_REF : 0.0))
    if phi0 <= 0.0
        por_on = false
    end
    melt_on = rung in (:L2a, :L2b, :L2c, :L3, :L3_active, :L3_control)
    turb_on = rung in (:L2b, :L2c, :L3, :L3_active, :L3_control)
    l3_ctrl = rung === :L3_control
    l3_act = rung in (:L3, :L3_active)
    has_metal = l3_ctrl || l3_act

    cp_target = (melt_on && matched) ? CP_SIL_L2_REF : CP_SIL_L0_REF
    rhocp_sil = RHO_SIL_REF * cp_target
    f_al_val = if matched
        f_al_matched_i2elvis(;
            rho_sil=RHO_SIL_REF,
            cp_i2elvis=cp_target,
            rhocp_sil=rhocp_sil,
            has_metal=has_metal,
            Xfe_bulk=XFE_BULK_L3_REF,
        )
    else
        ThermalConfig().f_al
    end
    e_al_val = matched ? I2ELVIS_E_AL_J : ThermalConfig().E_al
    thalf_val = matched ? i2elvis_t_half_al_s() : ThermalConfig().t_half_al
    grav_mode = spherical ? "enclosed_mass" : (matched ? "poisson2d" : "enclosed_mass")
    etamin_val = ETA_NUM_I2ELVIS
    tmsol_val = matched ? T_SOLIDUS_HERZBERG_K : MeltingConfig().T_solidus[1]

    io = IOBuffer()
    println(io, "[grid]")
    println(io, "xsize = $(repr(L_box))")
    println(io, "ysize = $(repr(L_box))")
    println(io, "Nx = $Nx")
    println(io, "Ny = $Nx")
    println(io)
    println(io, "[geometry]")
    println(io, "xcenter = $(repr(0.5 * L_box))")
    println(io, "ycenter = $(repr(0.5 * L_box))")
    println(io, "rplanet = $(repr(R_p))")
    println(io, "rcrust = $(repr(R_p))")
    println(io, "spherical_metric = $(spherical)")
    println(io, "spherical_flow = $(spherical)")
    println(io, "gravity_mode = \"$grav_mode\"")
    println(io)
    println(io, "[time]")
    println(io, "yearlength = $(repr(JULIAN_YEAR_S))")
    println(io, "start_time = $(repr(t_form_yr))")
    println(io, "endtime = $(repr(t_end_yr))")
    println(io, "n_steps = $nst")
    println(io, "dt_initial = $(repr(Float64(dt_yr)))")
    println(io, "dt_longest = $(repr(Float64(dt_yr)))")
    println(io, "DTmax = $(adaptive_suite ? "1000.0" : "250.0")")
    println(io, "dxymax = 0.05")
    println(io)
    println(io, "[disk]")
    println(io, "enabled = true")
    println(io, "model = \"fixed\"")
    println(io, "t_ambient = $(repr(T_SPACE_REF))")
    println(io, "dispersal_active = false")
    println(io)
    println(io, "[thermodynamics]")
    println(io, "surface_temperature = \"$surface_temperature\"")
    println(io, "hr_al = true")
    println(io, "hr_fe = false")
    println(io, "ratio_al = $(repr(RATIO_AL_CAI_REF))")
    println(io, "f_al = $(repr(f_al_val))")
    println(io, "E_al = $(repr(e_al_val))")
    println(io, "t_half_al = $(repr(thalf_val))")
    println(io, "phim0 = $(repr(PHI_MIN_DRY_REF))")
    println(io, "thermal_buoyancy = false")
    println(io, "ice_latent_heat = false")
    println(io, "tmsolidphase = $(repr(tmsol_val))")
    println(io)
    println(io, "[poroelasticity]")
    println(io, "phimin = $(repr(PHI_MIN_DRY_REF))")
    println(io, "hydrofracture = false")
    println(io)
    println(io, "[materials]")
    println(io, "tkm0 = [$(repr(T_SPACE_REF)), $(repr(T_SPACE_REF)), $(repr(T_SPACE_REF))]")
    println(io, "XWsolidm_init = [0.0, 0.0, nan]")
    println(
        io, "rhocpsolidm = [$(repr(rhocp_sil)), $(repr(rhocp_sil)), $(repr(RHOCP_AIR_REF))]"
    )
    println(io, "alphasolidm = [0.0, 0.0, 0.0]")
    println(io, "alphafluidm = [0.0, 0.0, 0.0]")
    println(io, "kphim0 = [1.0e-30, 1.0e-30, 1.0e-30]")
    println(io)
    println(io, "[reaction]")
    println(io, "active = false")
    println(io)
    println(io, "[porosity]")
    println(io, "model = \"$(por_on ? "henke2012" : "none")\"")
    println(io, "phi_init = $(repr(por_on ? phi0 : 0.40))")
    println(io, "grain_radius = $(repr(GRAIN_RADIUS_M_REF))")
    println(io, "T_sinter = $(repr(T_SINTER_REF))")
    println(io, "A = $(repr(A_SINTER_REF))")
    println(io, "E_act = $(repr(E_ACT_SINTER_REF))")
    println(io, "n = $(repr(N_SINTER_REF))")
    println(io)
    println(io, "[melting]")
    println(io, "active = $(melt_on)")
    if matched
        println(
            io,
            "T_solidus = [$(repr(T_SOLIDUS_HERZBERG_K)), $(repr(T_SOLIDUS_HERZBERG_K)), nan]",
        )
        println(
            io,
            "T_liquidus = [$(repr(T_LIQUIDUS_WADE_WOOD_K)), $(repr(T_LIQUIDUS_WADE_WOOD_K)), nan]",
        )
        println(io, "L_melt = $(repr(L_MELT_SIL_J_KG))")
        println(io, "rho_melt = $(repr(RHO_MELT_REF))")
        println(io, "soft_turbulence = $(turb_on)")
        println(io, "turb_exponent = $(repr(TURB_EXP_I2ELVIS))")
        println(io, "eta_fluid_silicate = $(repr(ETA_FLUID_SIL_REF))")
        println(io, "F_turb_start = $(repr(F_TURB_START_I2ELVIS))")
        println(io, "F_turb_end = $(repr(F_TURB_END_I2ELVIS))")
        println(io, "T_surface_ref = $(repr(T_SPACE_REF))")
    else
        println(io, "soft_turbulence = $(turb_on)")
    end
    println(io)
    if has_metal
        println(io, "[coreformation]")
        println(io, "percolation_active = true")
        println(io, "settling_active = $(l3_act)")
        println(io, "Xfe_bulk = $(repr(XFE_BULK_L3_REF))")
        println(io, "rho_metal = $(repr(RHO_METAL_REF))")
        println(io, "rho_metal_solid = $(repr(RHO_METAL_SOLID_REF))")
        println(io, "rhocp_metal = $(repr(RHOCP_METAL_REF))")
        println(io, "k_metal = $(repr(K_METAL_REF))")
        if l3_ctrl
            println(io, "phi_pack = 0.65")
            println(io, "phi_residual = 0.50")
            println(io, "phi_crit_perc = 0.55")
            println(io, "segregation_heating = false")
        else
            println(io, "k_metal_ref = 1.0e-11")
            println(io, "droplet_size_mode = \"fixed\"")
            println(io, "droplet_diameter_fixed = 5.0e-3")
        end
        println(io)
    end
    println(io, "[solver]")
    println(io, "seed = $seed")
    println(io, "dsubgridt = $(repr(Float64(heatdif)))")
    println(io, "etamin = $(repr(etamin_val))")
    println(io)
    println(io, "[output]")
    if adaptive_suite
        println(io, "mode = \"telemetry\"")
        println(io, "savematstep = 1000000")
        println(io, "telemetrystep = 5")
        println(io, "save_final = false")
    else
        println(io, "savematstep = 1000000")
        println(io, "telemetrystep = 1000000")
        println(io, "save_final = false")
    end

    mkpath(dirname(abspath(path)))
    write(path, String(take!(io)))
    return path
end

"""
    generate_i2elvis_case_dir(run_dir; rung=:L0, baseline=:Hot, Nx=101, dt_yr=2000.0, n_steps=nothing, phi_init=nothing, nonstab=100, heatdif=1.0, cyc_per_save=25, i2elvis_root=nothing) -> String

Populate an isolated `i2elvis_planet` per-run directory containing `init.t3c`, `mode.t3c`,
companion `.t3c` / `stop.yn` files, and optional symlinks to `mars_mantle` and `mars_crust`,
matched to `Erebus.jl` compiled material constants.
"""
function generate_i2elvis_case_dir(
    run_dir::String;
    rung::Symbol=:L0,
    baseline::Symbol=:Hot,
    Nx::Int=SUITE_NX_CANONICAL,
    dt_yr::Real=SUITE_DT_YR,
    n_steps::Union{Nothing,Int}=nothing,
    phi_init::Union{Nothing,Real}=nothing,
    nonstab::Int=100,
    heatdif::Real=1.0,
    cyc_per_save::Int=25,
    i2elvis_root::Union{Nothing,String}=nothing,
)::String
    haskey(BASELINE_SPECS, baseline) || throw(ArgumentError("Unknown baseline '$baseline'"))
    rung in (:L0, :L1, :L2a, :L2b, :L2c, :L3) ||
        throw(ArgumentError("Unsupported i2elvis rung '$rung'"))
    nonstab >= 0 || throw(DomainError(nonstab, "nonstab must be >= 0"))
    cyc_per_save >= 1 || throw(DomainError(cyc_per_save, "cyc_per_save must be >= 1"))

    spec = BASELINE_SPECS[baseline]
    R_p = spec.R_p_m
    L_box = 4.0 * R_p
    t_form_yr = spec.t_form_yr
    nst = something(n_steps, round(Int, spec.duration_yr / Float64(dt_yr)))
    # Set timeexit 1 year below target end time so `if (timesum > timeexit)` exits right
    # after saving the exact target-epoch .prn block.
    t_exit_yr = t_form_yr + nst * Float64(dt_yr) - 1.0

    por_on = rung in (:L1, :L2c, :L3)
    phi0 = Float64(something(phi_init, por_on ? PHI_INIT_L1_REF : 0.0))
    melt_on = rung in (:L2a, :L2b, :L2c, :L3)
    turb_on = rung in (:L2b, :L2c, :L3)
    densimod = melt_on ? 2 : 1
    si_melting = melt_on ? 1 : 0
    core_form_time = turb_on ? 0.0 : 1.0e9
    nonstab_line = nonstab > 0 ? "$(nonstab)-nonstab 0.5-dx 0.5-dy" : "0-nonstab"
    Rp_int = round(Int, R_p)
    L_int = round(Int, L_box)
    Tamb_int = round(Int, T_SPACE_REF)

    mkpath(run_dir)

    init_txt = """
    /GRID_PARAMETERS_DESCRIPTIONS
    $(Nx)-xnumx
    $(Nx)-ynumy
    4-mnumx
    4-mnumy
    $(L_int)-xsize(m)
    $(L_int)-ysize(m)
    0.300-gamma_eff(0-1)
    0.300-memory_fe(0-1)
    0.300-memory_si(0-1)
    $(@sprintf("%.4f", phi0))-por_init(0-1)
    0-growth_model(0-2)
    1.0-gr_init(mum)
    1-znumz
    1-corr2d3d
    0000-pinit(Pa)
    1.0000e+00-GXKOEF
    $(@sprintf("%.6e", R_p))-GYKOEF_RADIUS(m)
    $(Tamb_int)-tmp_ambient(K)
    $(@sprintf("%.6e", t_exit_yr))-timeexit(yr)
    5.250-al2627_init(e-5,ss_0=5.250)
    0.000-fe6056_init(e-8,ss_0=1.150)
    $(@sprintf("%.6e", t_form_yr))-timesum(yr)
    $(nonstab_line)

    /MARKERS_TYPES_FILE_NAME_Y(Name)_N(0)
    0
    /DATA_OUTPUT_FILE_NAME____TYPE
    dd_0.prn  b

    /ROCKS_DESCRIPTIONS
    /Air
          0   1e+19 1e+19 0e+00 5e+29    1.00E+19  0.00E+05  0.00E+00   0.00E+04    1.00E+00     0.0000 0e+05 0e+05 0.000 0.000  0.0   1.0    1.00E+00      0.00E-05        0.00E-04      3.00E+06     3.00E+03   0.00E+00  0.00E+00   0.00E-10
    /Dry_Silicates
          5   1e+19 1e+19 0e+00 1e+10    1.00E+19  0.00E+05  0.00E+00   0.00E+04    1.00E+00     1.00   1e+20 1e+20 0.000 0.000  0.0   1.0    3.3000E+03    0.00E-05        0.00E-04      1.00E+03     3.00E+00   0.00e+02  0.00E-06  k0.000000E+00
    /Wet_Silicates
          6   1e+19 1e+19 0e+00 1e+10    1.00E+19  0.00E+05  0.00E+00   0.00E+04    1.00E+00     1.00   1e+20 1e+20 0.000 0.000  0.0   1.0    3.3000E+03    0.00E-05        0.00E-04      1.00E+03     3.00E+00   0.00e+02  0.00E-06  k0.000000E+00
    /Iron_1
          7   1e+17 1e+17 0e+00 1e+12    1.00E+17  0.00E+05  0.00E+00   0.00E+04    1.00E+00     1.00   1e+20 1e+20 0.000 0.000  0.0   1.0    5.4500E+03    0.00E-05        0.00E-04      1.00E+03     4.00E+01   0.00e+02  0.00E-06  k0.000000E+00
    /Iron_2
          8   1e+17 1e+17 0e+00 1e+12    1.00E+17  0.00E+05  0.00E+00   0.00E+04    1.00E+00     1.00   1e+20 1e+20 0.000 0.000  0.0   1.0    5.4500E+03    0.00E-05        0.00E-04      1.00E+03     4.00E+01   0.00e+02  0.00E-06  k0.000000E+00
    /Molten_Silicates_1
          25  1e+17 1e+17 0e+00 2.9e+09  1.00E+17  0.00E+05  0.00E+00   0.00E+04    1.00E+00     1.00   1e+20 1e+20 0.000 0.000  0.0   1.0    2.9000E+03    6.00E-05        0.00E-04      1.00E+03     3.00E+00   0.00e+02  0.00E-06  k0.000000E+00
    /Molten_Silicates_2
          26  1e+17 1e+17 0e+00 2.9e+09  1.00E+17  0.00E+05  0.00E+00   0.00E+04    1.00E+00     1.00   1e+20 1e+20 0.000 0.000  0.0   1.0    2.9000E+03    6.00E-05        0.00E-04      1.00E+03     3.00E+00   0.00e+02  0.00E-06  k0.000000E+00
    ~

    /PRESSURE
    P                  3             3           1             1     -00000000000             0 0 0
    P                  1             1           1             1      00000000000             1.0 +1 +0  0 0
    P                  1             1           y             y      00000000000             1.0 +1 +0  0 0
    P                  x             x           1             1      00000000000             1.0 -1 +0  0 0
    P                  x             x           y             y      00000000000             1.0 -1 +0  0 0

    /VELOCITY
    Vx                 1             x-1           0             0              0             1.0 +0 +1  0 0
    Vy                 0             x-1           0             0              0             0 0 0
    Vx                 1             x-1           y-1           y-1            0             1.0  +0 -1  0 0
    Vy                 0             x-1           y             y              0             0 0 0
    Vx                 0             0             0             y-1            0             0 0 0
    Vy                 0             0             1             y-1            0             1.0 +1 +0   0 0
    Vx                 x             x             0             y-1            0             0 0 0
    Vy                 x-1           x-1           1             y-1            0             1.0 -1 +0   0 0

    /TEMPERATURE
    T                  0             0              1            y-1            $(Tamb_int)            0 0 0
    T                  x             x              1            y-1            $(Tamb_int)            0 0 0
    T                  0             x              0            0              $(Tamb_int)            0 0 0
    T                  0             x              y            y              $(Tamb_int)            0 0 0
    ~

    /ROCKS_BOXES_DESCRIPTION
     0     0     0         0         0         1          1         0         1         1
     3     6     0.5       0.5       0.5       0.5       m$(Rp_int)   m0         0         360
     3     0     0.5       0.5       0.5       0.5       m$(L_int)   m$(Rp_int)    0         360
    ~

    /T_BOXES_DESCRIPTION
    0         0         0         0         1         1         0         1         1         $(Tamb_int)       $(Tamb_int)       $(Tamb_int)       $(Tamb_int)
    3         0.5       0.5       0.5       0.5    m$(Rp_int)      m0        0         360       $(Tamb_int)       $(Tamb_int)       $(Tamb_int)       $(Tamb_int)
    ~
    """
    write(joinpath(run_dir, "init.t3c"), init_txt)

    # Provide generous output block capacity (12x nominal step count, capped below MAXFLN = 16000)
    # so any maxtkstep/maxxystep sub-cycling still reaches timeexit cleanly.
    n_blocks = clamp(ceil(Int, 12.0 * nst / cyc_per_save) + 20, 40, 2500)
    mio = IOBuffer()
    println(mio, "/LOADFILE_TYPE")
    println(mio, "dd_0.prn\tb")
    println(mio)
    println(mio, "/SAVEFILE_TYPE_cyc0max_maxxystep_maxtkstep_maxtmstep")
    for k in 1:n_blocks
        @printf(
            mio, "dd_%d.prn\tb\t%d\t0.05\t1.00E+04\t%.4E\n", k, cyc_per_save, Float64(dt_yr)
        )
    end
    println(mio, "~")
    println(mio, "/GENERAL_PARAMETERS")
    println(mio, "500-printmod")
    println(mio, "1-timedir")
    println(mio, "1-movemod")
    println(mio, "1-tempmod")
    println(mio, "2-markmod")
    println(mio, "0-ratemod")
    println(mio, "1-gridmod")
    println(mio, "0-intermod")
    println(mio, "0-intermod1")
    println(mio, "2-outgrid")
    println(mio, "$(densimod)-densimod")
    println(mio)
    println(mio, "/STOKES_CONTINUITY_PARAMETERS")
    println(mio, "1e-04-DIVVMIN")
    println(mio, "1e-06-STOKSMIN")
    println(mio, "1-stoksmod")
    println(mio, "0-presmod")
    println(mio, "0-stoksfd")
    println(mio, "1e+17-nubeg")
    println(mio, "1e+26-nuend")
    println(mio, "1e+18-nucontr")
    println(mio, "5e+3-hidry")
    println(mio, "6e-1-hidrl")
    println(mio, "1e-01-strmin")
    println(mio, "1e-01-strmax")
    println(mio, "0-viscmod")
    println(mio)
    println(mio, "/HEAT_TRANSFER_PARAMETERS")
    println(mio, "1e-7-HEATMIN")
    println(mio, "0-heatmod")
    println(mio, "0-heatfd")
    println(mio, "$(@sprintf("%.2f", Float64(heatdif)))-heatdif")
    println(mio, "0-frictyn")
    println(mio, "0-adiabyn")
    println(mio, "$(@sprintf("%.1f", core_form_time))-core_form_time")
    println(mio, "$(si_melting)-si_melting")
    println(mio, "0-fe_melting")
    println(mio, "0-ice_melting")
    write(joinpath(run_dir, "mode.t3c"), String(take!(mio)))

    write(joinpath(run_dir, "file.t3c"), "0 \n")
    write(joinpath(run_dir, "stop.yn"), "n \n")
    write(joinpath(run_dir, "pebble_history.t3c"), "0\n0.0\t0.0\n")
    write(joinpath(run_dir, "pebble_accr.t3c"), "0.0 0.0 0 0 \n")
    write(joinpath(run_dir, "impact_no.t3c"), "1 \n")
    write(
        joinpath(run_dir, "impact_history.t3c"),
        "1\t0.000\t0.464\n9999.999\t55.0\t5.550e22\t5555.5\t2222.22\t9\n~\n",
    )
    write(joinpath(run_dir, "impact_mass.t3c"), "0\n")
    mass_cyl = pi * R_p^2 * RHO_SIL_REF * (1.0 - phi0)
    write(joinpath(run_dir, "start_mass.t3c"), @sprintf("%.6e\n", mass_cyl))
    write(
        joinpath(run_dir, "core_stuff.t3c"),
        "0 0.000000 0.000000 0.000000e+00 0.000000e+00 0.000000e+00 0.000000 0.000000 0.000000 \n",
    )
    write(joinpath(run_dir, "hydrous_silicates.t3c"), "")

    if i2elvis_root !== nothing
        for tbl in ("mars_mantle", "mars_crust")
            src = abspath(joinpath(i2elvis_root, tbl))
            dst = joinpath(run_dir, tbl)
            if isfile(src) && !ispath(dst)
                symlink(src, dst)
            end
        end
    end
    return run_dir
end

function _run_erebus_quiet(cfg::SimulationConfig; run_loop=simulation_loop)
    return mktempdir() do tmpdir
        redirect_stdout(devnull) do
            redirect_stderr(devnull) do
                with_logger(NullLogger()) do
                    return run_loop(cfg; output_path=tmpdir)
                end
            end
        end
    end
end

"""
    preflight_erebus_marker_heating(cfg::SimulationConfig) -> NamedTuple

Run a short `Erebus.jl` simulation from `cfg` and measure rock-marker instantaneous
adiabatic heating rate `hrtotalm / rhocptotalm` [K/s], sticky-air radiogenic heating,
sticky-air temperature pinning, and metal bulk fraction drift.
"""
function preflight_erebus_marker_heating(cfg::SimulationConfig)::NamedTuple
    st = _run_erebus_quiet(cfg)
    core = st.markers.core
    xc = cfg.geometry.xcenter
    yc = cfg.geometry.ycenter
    rp = cfg.geometry.rplanet

    rock_rates = Float64[]
    air_hr_max = 0.0
    air_temps = Float64[]
    @inbounds for m in eachindex(core.tm)
        r = hypot(core.xm[m] - xc, core.ym[m] - yc)
        if core.tm[m] < 3 && r < 0.85 * rp
            push!(rock_rates, core.hrtotalm[m] / core.rhocptotalm[m])
        elseif core.tm[m] == 3 && r > 1.15 * rp
            air_hr_max = max(air_hr_max, abs(core.hrtotalm[m]))
            push!(air_temps, core.tkm[m])
        end
    end

    # Correct for decay over n_steps so we compare back at t = start_time.
    tau_al = cfg.thermodynamics.t_half_al / log(2.0)
    elapsed_prev = max(
        0.0, (cfg.time.n_steps - 1) * cfg.time.dt_initial * cfg.time.yearlength
    )
    r_dt = (cfg.time.dt_initial * cfg.time.yearlength) / tau_al
    step_avg_fac = exp(-elapsed_prev / tau_al) * (-expm1(-r_dt) / r_dt)
    rock_rate_t0 = _mean_slice(rock_rates) / step_avg_fac

    max_xfe_drift = if haskey(st.markers.groups, :metal)
        xfe_v = st.markers.groups.metal.Xfe_bulk
        maximum(
            abs(xfe_v[m] - cfg.coreformation.Xfe_bulk) for
            m in eachindex(core.tm) if core.tm[m] < 3;
            init=0.0,
        )
    else
        0.0
    end

    return (;
        rock_dTdt_K_s=rock_rate_t0,
        air_hr_max,
        air_T_mean_K=_mean_slice(air_temps),
        max_Xfe_drift=max_xfe_drift,
    )
end

function _read_telemetry_history(telem_path::String)
    isfile(telem_path) || return (Float64[], Float64[])
    lines = readlines(telem_path)
    length(lines) <= 1 && return (Float64[], Float64[])
    hdr = split(strip(lines[1]), ",")
    i_t = findfirst(==("time_Ma"), hdr)
    i_tp = findfirst(==("T_peak"), hdr)
    (i_t === nothing || i_tp === nothing) && return (Float64[], Float64[])
    t_yr = Float64[]
    tp_K = Float64[]
    for ln in @view(lines[2:end])
        s = strip(ln)
        isempty(s) && continue
        cols = split(s, ",")
        length(cols) < max(i_t, i_tp) && continue
        push!(t_yr, parse(Float64, cols[i_t]) * 1.0e6)
        push!(tp_K, parse(Float64, cols[i_tp]))
    end
    return (t_yr, tp_K)
end

function _run_erebus_quiet_with_telemetry(cfg::SimulationConfig; run_loop=simulation_loop)
    return mktempdir() do tmpdir
        st = redirect_stdout(devnull) do
            redirect_stderr(devnull) do
                with_logger(NullLogger()) do
                    return run_loop(cfg; output_path=tmpdir)
                end
            end
        end
        telem_file = joinpath(tmpdir, cfg.output.output_dir, cfg.output.telemetry_file)
        if !isfile(telem_file)
            telem_file = joinpath(tmpdir, cfg.output.telemetry_file)
        end
        t_yr, tp_K = _read_telemetry_history(telem_file)
        return (st, t_yr, tp_K)
    end
end

"""
    summarize_erebus_state(st, cfg::SimulationConfig; require_fixed_clock=true) -> NamedTuple

Extract radial temperature, porosity, melt-fraction, core-radius, sticky-air pinning, and
energy-residual diagnostics from a completed `Erebus.jl` `SimulationState`.
"""
function summarize_erebus_state(
    st, cfg::SimulationConfig; require_fixed_clock::Bool=true
)::NamedTuple
    if require_fixed_clock
        PSV.check_run_clock(st, cfg)
    else
        t_reached_yr = st.timesum / cfg.time.yearlength
        t_reached_yr >= cfg.time.endtime || error(
            "Adaptive run stopped at $t_reached_yr yr before endtime $(cfg.time.endtime) yr",
        )
    end
    core = st.markers.core
    xc = cfg.geometry.xcenter
    yc = cfg.geometry.ycenter
    rp = cfg.geometry.rplanet
    dx = cfg.grid.xsize / (cfg.grid.Nx - 1)
    dy = cfg.grid.ysize / (cfg.grid.Ny - 1)

    has_por = haskey(st.markers.groups, :porosity)
    pg = has_por ? st.markers.groups.porosity : nothing
    phi_vec = has_por ? pg.phi_d : nothing
    phi0_vec = has_por ? pg.phi0 : nothing
    tkm_max_vec = has_por ? pg.tkm_max : nothing
    has_metal = haskey(st.markers.groups, :metal)
    xfe_vec = has_metal ? st.markers.groups.metal.Xfe_bulk : nothing

    r_rock = Float64[]
    T_rock = Float64[]
    Tmax_rock = Float64[]
    phi_rock = Float64[]
    phi0_rock = Float64[]
    air_temps = Float64[]
    n_core_fe = 0
    n_perco = 0

    @inbounds for m in eachindex(core.tm)
        r = hypot(core.xm[m] - xc, core.ym[m] - yc)
        if core.tm[m] < 3
            tk = core.tkm[m]
            tmx = tkm_max_vec !== nothing ? max(tkm_max_vec[m], tk) : tk
            push!(r_rock, r)
            push!(T_rock, tk)
            push!(Tmax_rock, tmx)
            push!(phi_rock, has_por ? phi_vec[m] : 0.0)
            push!(phi0_rock, has_por ? phi0_vec[m] : 0.0)
            if tmx >= T_PERCO_ISOTHERM_K
                n_perco += 1
            end
            if has_metal && xfe_vec[m] >= 0.40
                n_core_fe += 1
            end
        elseif core.tm[m] == 3 && r > 1.15 * rp
            push!(air_temps, core.tkm[m])
        end
    end

    binned = _bin_radial_markers(r_rock, T_rock, Tmax_rock, phi_rock, phi0_rock, rp, dx)
    F_max_val = if cfg.melting.active
        maximum(
            _melt_frac_0bar(tm, cfg.melting.T_solidus[1], cfg.melting.T_liquidus[1]) for
            tm in binned.Tmax_bin
        )
    else
        0.0
    end
    n_rock = max(length(r_rock), 1)
    f_core = n_core_fe / n_rock
    r_core_frac = cfg.geometry.spherical_metric ? cbrt(f_core) : sqrt(f_core)
    air_drift = isempty(air_temps) ? 0.0 : abs(_mean_slice(air_temps) - cfg.disk.t_ambient)
    e_res = PSV.thermal_step_energy_residual(
        st.grids, st.dt, dx, dy; fixed=st.grids.fixed_tk
    )

    return (;
        dx,
        T_centre_K=binned.T_centre_K,
        T_peak_K=binned.T_peak_shell_K,
        F_max=F_max_val,
        d_shell_phi40_m=binned.d_shell_phi40_m,
        d_shell_phi40_frac=binned.d_shell_phi40_frac,
        d_shell_unsintered_m=binned.d_shell_unsintered_m,
        d_shell_unsintered_frac=binned.d_shell_unsintered_frac,
        r_core_frac,
        perco_frac=n_perco / n_rock,
        sticky_air_drift_K=air_drift,
        energy_lse_residual=e_res,
        r_bin=binned.r_bin,
        T_bin=binned.T_bin,
        Tmax_bin=binned.Tmax_bin,
        phi_bin=binned.phi_bin,
    )
end

"""
    run_erebus_crosscode_case(cfg::SimulationConfig; Nr_ref=SUITE_NR_REFERENCE, run_loop=simulation_loop) -> NamedTuple

Run `cfg` in `Erebus.jl` together with the matched 1-D cylindrical or spherical reference
solver and return paired diagnostics.
"""
function run_erebus_crosscode_case(
    cfg::SimulationConfig; Nr_ref::Int=SUITE_NR_REFERENCE, run_loop=simulation_loop
)::NamedTuple
    fixed_clock = cfg.output.mode !== :telemetry
    st, t_hist_yr, tp_hist_K = _run_erebus_quiet_with_telemetry(cfg; run_loop=run_loop)
    s2d_raw = summarize_erebus_state(st, cfg; require_fixed_clock=fixed_clock)
    t_peak_best =
        isempty(tp_hist_K) ? s2d_raw.T_peak_K : max(s2d_raw.T_peak_K, maximum(tp_hist_K))
    f_max_best = if cfg.melting.active
        max(
            s2d_raw.F_max,
            _melt_frac_0bar(
                t_peak_best, cfg.melting.T_solidus[1], cfg.melting.T_liquidus[1]
            ),
        )
    else
        0.0
    end
    s2d = merge(
        s2d_raw,
        (; T_peak_K=t_peak_best, F_max=f_max_best, t_hist_yr, T_peak_hist_K=tp_hist_K),
    )
    por_on = cfg.porosity.model === :henke2012
    turb_mode = (cfg.melting.active && cfg.melting.soft_turbulence) ? :erebus : :none
    core_on = cfg.coreformation.percolation_active && cfg.coreformation.settling_active
    cp_use = cfg.materials.rhocpsolidm[1] / cfg.materials.rhosolidm[1]
    dur_actual_yr = (st.timesum / cfg.time.yearlength) - cfg.time.start_time
    nst_1d = max(1, round(Int, dur_actual_yr / cfg.time.dt_initial))

    ref1d = solve_planetesimal_1d(;
        R_p=cfg.geometry.rplanet,
        t_form_yr=cfg.time.start_time,
        dt_yr=cfg.time.dt_initial,
        n_steps=nst_1d,
        Nr=Nr_ref,
        spherical=cfg.geometry.spherical_metric,
        rho_sil=cfg.materials.rhosolidm[1],
        cp_sil=cp_use,
        k_sil=cfg.materials.ksolidm[1],
        T_surf=cfg.disk.t_ambient,
        ratio_al=cfg.thermodynamics.ratio_al,
        porosity_active=por_on,
        phi_init=por_on ? cfg.porosity.phi_init : 0.0,
        melting_active=cfg.melting.active,
        T_sol=cfg.melting.T_solidus[1],
        T_liq=cfg.melting.T_liquidus[1],
        L_melt=cfg.melting.L_melt,
        soft_turb_mode=turb_mode,
        coreformation_active=core_on,
        Xfe_init=cfg.coreformation.Xfe_bulk,
    )
    rmse_1d = _profile_rmse_vs_1d(s2d.r_bin, s2d.T_bin, ref1d.r, ref1d.T)
    return (; erebus=s2d, ref1d, profile_rmse_1d_K=rmse_1d)
end

"""
    make_ci_case_configs() -> NamedTuple

Build the four `Nx = 33` live CI configurations (`disk_l0`, `sphere_l0`, `disk_l1`, `sphere_l1`)
for `R_p = 5 km`, `t_form = 0.90 Myr`, `80` steps of `7500 yr`.
"""
function make_ci_case_configs()::NamedTuple
    return mktempdir() do dir
        cfgs = Dict{Symbol,SimulationConfig}()
        for (nm, rg, sph) in (
            (:disk_l0, :L0, false),
            (:sphere_l0, :L0, true),
            (:disk_l1, :L1, false),
            (:sphere_l1, :L1, true),
        )
            p = joinpath(dir, "$(nm).toml")
            write_erebus_case_toml(
                p;
                rung=rg,
                baseline=:Small,
                Nx=CI_NX,
                dt_yr=CI_DT_YR,
                n_steps=CI_N_STEPS,
                phi_init=rg === :L1 ? PHI_INIT_L1_REF : 0.0,
                matched=true,
                spherical=sph,
                seed=CI_SEED,
                R_p_override=CI_R_PLANET_M,
                t_form_override=CI_T_FORM_YR,
                L_box_override=CI_L_BOX_M,
                surface_temperature="fixed",
            )
            c = Erebus.load_config(p)
            Erebus.validate_config(c)
            cfgs[nm] = c
        end
        return (;
            disk_l0=cfgs[:disk_l0],
            sphere_l0=cfgs[:sphere_l0],
            disk_l1=cfgs[:disk_l1],
            sphere_l1=cfgs[:sphere_l1],
        )
    end
end

"""
    expected_config_summary(cfgs=make_ci_case_configs()) -> Dict{String,Any}

Return the `[config]` dictionary for `benchmarks/records/i2elvis_crosscode.toml`.
"""
function expected_config_summary(cfgs=make_ci_case_configs())::Dict{String,Any}
    c = cfgs.disk_l1
    return Dict{String,Any}(
        "Nx" => c.grid.Nx,
        "Nr_reference" => CI_NR_REFERENCE,
        "n_steps" => c.time.n_steps,
        "dt_yr" => c.time.dt_initial,
        "R_planet_m" => c.geometry.rplanet,
        "L_box_m" => c.grid.xsize,
        "t_form_yr" => c.time.start_time,
        "phi_init_l1" => c.porosity.phi_init,
        "surface_temperature" => String(c.thermodynamics.surface_temperature),
        "gravity_mode_disk" => String(c.geometry.gravity_mode),
        "sinter_A_Pa_n_s" => c.porosity.A,
        "sinter_E_act_J_mol" => c.porosity.E_act,
        "grain_radius_m" => c.porosity.grain_radius,
        "eta_min_Pa_s" => c.solver.etamin,
        "ratio_al" => c.thermodynamics.ratio_al,
        "f_al_matched" => c.thermodynamics.f_al,
        "E_al_matched_J" => c.thermodynamics.E_al,
        "t_half_al_matched_s" => c.thermodynamics.t_half_al,
        "rho_sil_kg_m3" => c.materials.rhosolidm[1],
        "cp_sil_J_kgK" => c.materials.rhocpsolidm[1] / c.materials.rhosolidm[1],
        "k_sil_W_mK" => c.materials.ksolidm[1],
        "k_air_W_mK" => c.materials.ksolidm[3],
        "rhocp_air_J_m3K" => c.materials.rhocpsolidm[3],
        "T_space_K" => c.disk.t_ambient,
        "seed" => c.solver.seed,
        "i2elvis_reference_sha" => I2ELVIS_REFERENCE_SHA,
    )
end

"""
    canonical_config_sha256(cfgs=make_ci_case_configs()) -> String

Compute deterministic SHA-256 hex digest of `expected_config_summary(cfgs)`.
"""
function canonical_config_sha256(cfgs=make_ci_case_configs())::String
    summary = expected_config_summary(cfgs)
    keys_ord = PSV.REQUIRED_CONFIG_KEYS[RECORD_ID]
    parts = ["$k=$(PSV._canonical_field_repr(summary[k]))" for k in keys_ord]
    return bytes2hex(sha256(join(parts, "\n")))
end

"""
    expected_suite_summary() -> Dict{String,Any}

Return the `[config]` dictionary for `benchmarks/records/i2elvis_crosscode_suite.toml`.
"""
function expected_suite_summary()::Dict{String,Any}
    b_names = ["Hot", "Wet", "Small", "Large", "Hot05"]
    b_spec = [
        "$(nm):$(BASELINE_SPECS[Symbol(nm)].R_p_m):$(BASELINE_SPECS[Symbol(nm)].t_form_yr):$(BASELINE_SPECS[Symbol(nm)].duration_yr)"
        for nm in b_names
    ]
    c_spec = [
        "$(e[1]):$(e[2]):$(e[3]):$(e[4]):$(e[5]):$(e[6]):$(e[7])" for e in SUITE_CASES
    ]
    return Dict{String,Any}(
        "tags" => [e[1] for e in SUITE_CASES],
        "cases_spec" => c_spec,
        "i2elvis_reference_sha" => I2ELVIS_REFERENCE_SHA,
        "baselines" => b_names,
        "baselines_spec" => b_spec,
        "Nx_canonical" => SUITE_NX_CANONICAL,
        "Nx_convergence" => collect(SUITE_NX_CONVERGENCE),
        "dt_yr" => SUITE_DT_YR,
        "dt_half_yr" => SUITE_DT_HALF_YR,
        "Nr_reference" => SUITE_NR_REFERENCE,
        "phi_init_l1" => PHI_INIT_L1_REF,
        "ratio_al" => RATIO_AL_CAI_REF,
        "f_al_matched_l0" => f_al_matched_i2elvis(; has_metal=false),
        "f_al_matched_l3" => f_al_matched_i2elvis(;
            cp_i2elvis=CP_SIL_L2_REF,
            rhocp_sil=RHOCP_SIL_L2_REF,
            has_metal=true,
            Xfe_bulk=XFE_BULK_L3_REF,
        ),
        "E_al_matched_J" => I2ELVIS_E_AL_J,
        "t_half_al_matched_s" => i2elvis_t_half_al_s(),
        "rho_sil_kg_m3" => RHO_SIL_REF,
        "cp_sil_l0_J_kgK" => CP_SIL_L0_REF,
        "cp_sil_l2_J_kgK" => CP_SIL_L2_REF,
        "k_sil_W_mK" => K_SIL_REF,
        "k_metal_W_mK" => K_METAL_REF,
        "T_space_K" => T_SPACE_REF,
        "T_solidus_K" => T_SOLIDUS_HERZBERG_K,
        "T_liquidus_K" => T_LIQUIDUS_WADE_WOOD_K,
        "L_melt_J_kg" => L_MELT_SIL_J_KG,
        "turb_exponent" => TURB_EXP_I2ELVIS,
        "eta_min_Pa_s" => ETA_NUM_I2ELVIS,
        "seed" => CI_SEED,
    )
end

"""
    suite_case_files(entry) -> Vector{Pair{String,NamedTuple}}

Configuration files of the Erebus runs of one entry of `SUITE_CASES`: the matched run, for 3
cases also the run with the default constants of Erebus, and for L3 the control run.

# Arguments
- `entry::Tuple`: `(tag, rung, baseline, Nx, dt_yr, phi_init, heatdif)`.

# Returns
- `Vector{Pair{String,NamedTuple}}`: File name and keywords of `write_erebus_case_toml`.
"""
function suite_case_files(entry::Tuple)
    tag, rung, baseline, Nx, dt_yr, phi_init, heatdif = entry
    er_rung = rung === :L3 ? :L3_active : rung
    common = (; baseline, Nx, dt_yr, phi_init, heatdif, spherical=false)
    files = Pair{String,NamedTuple}["erebus_matched.toml" => (;
        rung=er_rung, matched=true, common...
    )]
    tag in ("l0_hot_nx101", "l1_hot_nx101", "l2b_hot_nx101") &&
        push!(files, "erebus_default.toml" => (; rung=er_rung, matched=false, common...))
    rung === :L3 && push!(
        files, "erebus_l3_control.toml" => (; rung=:L3_control, matched=true, common...)
    )
    return files
end

"""
    suite_cases_text() -> String

All configuration fields of each Erebus run of the suite, for the digest of the record.

# Returns
- `String`: One `suite.<tag>.<file>.<section>.<field>=value` line per field.
"""
function suite_cases_text()::String
    io = IOBuffer()
    mktempdir() do dir
        for entry in SUITE_CASES, (file, kwargs) in suite_case_files(entry)
            path = write_erebus_case_toml(joinpath(dir, file); kwargs...)
            cfg = Logging.with_logger(Logging.NullLogger()) do
                return Erebus.load_config(path)
            end
            print(io, PSV.config_sections_text(cfg, "suite.$(entry[1]).$file"))
        end
    end
    return String(take!(io))
end

# Limit of a metric of the suite record, for `suite_digest_text`; the references are computed
suite_limit(id::AbstractString) = metric_limit(id)
const suite_reference = nothing
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = (PSV,)

"""
    suite_config_sha256(summary=expected_suite_summary(); rules...) -> String

Compute deterministic SHA-256 hex digest of the suite: the configuration `summary`, all
fields of each run (`suite_cases_text`) and the rules (`suite_digest_text`, which takes the
keywords).
"""
function suite_config_sha256(
    summary::AbstractDict{String}=expected_suite_summary(); rules...
)::String
    keys_ord = PSV.REQUIRED_CONFIG_KEYS[SUITE_RECORD_ID]
    parts = ["$k=$(PSV._canonical_field_repr(summary[k]))" for k in keys_ord]
    text =
        join(parts, "\n") *
        "\n" *
        suite_cases_text() *
        PSV.suite_digest_text(@__MODULE__; rules...)
    return bytes2hex(sha256(text))
end

"""
    reference_literal_mismatches() -> Vector{String}

Check parity between module reference constants and `Erebus.jl` compiled material constants.
"""
function reference_literal_mismatches()::Vector{String}
    errs = String[]
    mat = MaterialConfig()
    isapprox(mat.rhosolidm[1], RHO_SIL_REF; rtol=1.0e-12) ||
        push!(errs, "MaterialConfig.rhosolidm[1] != $RHO_SIL_REF")
    isapprox(mat.ksolidm[1], K_SIL_REF; rtol=1.0e-12) ||
        push!(errs, "MaterialConfig.ksolidm[1] != $K_SIL_REF")
    isapprox(mat.ksolidm[3], K_AIR_REF; rtol=1.0e-12) ||
        push!(errs, "MaterialConfig.ksolidm[3] != $K_AIR_REF")
    isapprox(TimeConfig().yearlength, JULIAN_YEAR_S; rtol=1.0e-12) ||
        push!(errs, "TimeConfig().yearlength != $JULIAN_YEAR_S")
    return errs
end

"""
    compute_ci_1d_references() -> NamedTuple

Evaluate the four 1-D cylindrical and spherical FV reference solutions for the live CI check.
"""
function compute_ci_1d_references()::NamedTuple
    disk_l0 = solve_planetesimal_1d(;
        R_p=CI_R_PLANET_M,
        t_form_yr=CI_T_FORM_YR,
        dt_yr=CI_DT_YR,
        n_steps=CI_N_STEPS,
        Nr=CI_NR_REFERENCE,
        spherical=false,
        porosity_active=false,
    )
    sphere_l0 = solve_planetesimal_1d(;
        R_p=CI_R_PLANET_M,
        t_form_yr=CI_T_FORM_YR,
        dt_yr=CI_DT_YR,
        n_steps=CI_N_STEPS,
        Nr=CI_NR_REFERENCE,
        spherical=true,
        porosity_active=false,
    )
    disk_l1 = solve_planetesimal_1d(;
        R_p=CI_R_PLANET_M,
        t_form_yr=CI_T_FORM_YR,
        dt_yr=CI_DT_YR,
        n_steps=CI_N_STEPS,
        Nr=CI_NR_REFERENCE,
        spherical=false,
        porosity_active=true,
        phi_init=PHI_INIT_L1_REF,
    )
    sphere_l1 = solve_planetesimal_1d(;
        R_p=CI_R_PLANET_M,
        t_form_yr=CI_T_FORM_YR,
        dt_yr=CI_DT_YR,
        n_steps=CI_N_STEPS,
        Nr=CI_NR_REFERENCE,
        spherical=true,
        porosity_active=true,
        phi_init=PHI_INIT_L1_REF,
    )
    return (; disk_l0, sphere_l0, disk_l1, sphere_l1)
end

"""
    expected_metric_references(; ref=compute_ci_1d_references()) -> Dict{String,Float64}

Return the expected reference dictionary for `EXPECTED_METRIC_IDS`.
"""
function expected_metric_references(; ref=compute_ci_1d_references())::Dict{String,Float64}
    return Dict{String,Float64}(
        "matched_heating_rel_err" => 0.0,
        "sticky_air_temp_drift_K" => 0.0,
        "disk_l0_t_centre_K" => ref.disk_l0.T_centre_final,
        "disk_l0_profile_rmse_K" => 0.0,
        "sphere_l0_t_centre_K" => ref.sphere_l0.T_centre_final,
        "sphere_l0_profile_rmse_K" => 0.0,
        "geom_l0_dt_centre_K" => ref.disk_l0.T_centre_final - ref.sphere_l0.T_centre_final,
        "disk_l1_t_centre_K" => ref.disk_l1.T_centre_final,
        "disk_l1_shell_phi40_frac" => ref.disk_l1.d_shell_phi40_frac,
        "sphere_l1_t_centre_K" => ref.sphere_l1.T_centre_final,
        "sphere_l1_shell_phi40_frac" => ref.sphere_l1.d_shell_phi40_frac,
        "energy_lse_residual_max" => 0.0,
    )
end

"""
    evaluate_i2elvis_crosscode_benchmark() -> NamedTuple

Run the live CI cross-code verification benchmark (`Nx = 33`, `R_p = 10 km`, 2-D pinned
disk vs `1D-Cyl-FV` and 3-D sphere vs `1D-Sphere-FV` across `L0` and `L1` `phi_init = 0.75`).
"""
function evaluate_i2elvis_crosscode_benchmark()::NamedTuple
    cfgs = make_ci_case_configs()
    ref = compute_ci_1d_references()

    # Preflight 2-step heating equivalence check on disk_l0 configuration.
    cfg_pre = mktempdir() do d
        p = joinpath(d, "pre.toml")
        write_erebus_case_toml(
            p;
            rung=:L0,
            baseline=:Small,
            Nx=25,
            dt_yr=2000.0,
            n_steps=2,
            matched=true,
            spherical=false,
            seed=CI_SEED,
            R_p_override=CI_R_PLANET_M,
            t_form_override=CI_T_FORM_YR,
        )
        return Erebus.load_config(p)
    end
    pre = preflight_erebus_marker_heating(cfg_pre)
    rate_i2 = i2elvis_heating_rate_K_s(CI_T_FORM_YR; include_long_lived=false)
    hr_rel_err = abs(pre.rock_dTdt_K_s - rate_i2) / rate_i2

    st_d0 = _run_erebus_quiet(cfgs.disk_l0)
    s_d0 = summarize_erebus_state(st_d0, cfgs.disk_l0)
    st_s0 = _run_erebus_quiet(cfgs.sphere_l0)
    s_s0 = summarize_erebus_state(st_s0, cfgs.sphere_l0)
    st_d1 = _run_erebus_quiet(cfgs.disk_l1)
    s_d1 = summarize_erebus_state(st_d1, cfgs.disk_l1)
    st_s1 = _run_erebus_quiet(cfgs.sphere_l1)
    s_s1 = summarize_erebus_state(st_s1, cfgs.sphere_l1)

    rmse_d0 = _profile_rmse_vs_1d(s_d0.r_bin, s_d0.T_bin, ref.disk_l0.r, ref.disk_l0.T)
    rmse_s0 = _profile_rmse_vs_1d(s_s0.r_bin, s_s0.T_bin, ref.sphere_l0.r, ref.sphere_l0.T)
    air_max = max(
        abs(pre.air_T_mean_K - T_SPACE_REF),
        s_d0.sticky_air_drift_K,
        s_s0.sticky_air_drift_K,
        s_d1.sticky_air_drift_K,
        s_s1.sticky_air_drift_K,
    )
    e_res_max = max(
        s_d0.energy_lse_residual,
        s_s0.energy_lse_residual,
        s_d1.energy_lse_residual,
        s_s1.energy_lse_residual,
    )

    metrics = Dict{String,Float64}(
        "matched_heating_rel_err" => hr_rel_err,
        "sticky_air_temp_drift_K" => air_max,
        "disk_l0_t_centre_K" => s_d0.T_centre_K,
        "disk_l0_profile_rmse_K" => rmse_d0,
        "sphere_l0_t_centre_K" => s_s0.T_centre_K,
        "sphere_l0_profile_rmse_K" => rmse_s0,
        "geom_l0_dt_centre_K" => s_d0.T_centre_K - s_s0.T_centre_K,
        "disk_l1_t_centre_K" => s_d1.T_centre_K,
        "disk_l1_shell_phi40_frac" => s_d1.d_shell_phi40_frac,
        "sphere_l1_t_centre_K" => s_s1.T_centre_K,
        "sphere_l1_shell_phi40_frac" => s_s1.d_shell_phi40_frac,
        "energy_lse_residual_max" => e_res_max,
    )
    return (; metrics, reference=ref)
end

"""
    suite_case_metrics(entry) -> Vector{String}

Return metric IDs contributed by a `SUITE_CASES` entry to `i2elvis_crosscode_suite.toml`.
"""
function suite_case_metrics(entry)::Vector{String}
    tag, rung, _, _, _, _, _ = entry
    if rung === :L0
        return ["dt_peak_i2elvis_$(tag)", "profile_rmse_i2elvis_$(tag)"]
    elseif rung === :L1
        if endswith(tag, "phi040")
            return ["dt_peak_i2elvis_$(tag)", "dshell_unsint_i2elvis_$(tag)"]
        elseif tag == "l1_wet_nx101"
            return [
                "dt_peak_i2elvis_$(tag)",
                "dshell_phi40_1d_$(tag)",
                "shell_shift_i2elvis_d6_$(tag)",
                "dshell_unsint_i2elvis_$(tag)",
            ]
        elseif tag == "l1_small_nx101"
            return [
                "t_shift_i2elvis_blanket_$(tag)",
                "dshell_phi40_i2elvis_$(tag)",
                "dshell_unsint_i2elvis_$(tag)",
            ]
        end
        return [
            "dt_peak_i2elvis_$(tag)",
            "dshell_phi40_i2elvis_$(tag)",
            "dshell_unsint_i2elvis_$(tag)",
        ]
    elseif rung === :L2a
        if tag == "l2a_hot05_nx101"
            return [
                "dt_peak_1d_$(tag)",
                "t_shift_i2elvis_stokes_$(tag)",
                "df_max_i2elvis_$(tag)",
            ]
        elseif tag == "l2a_wet_nx101"
            return [
                "dt_peak_1d_$(tag)", "t_shift_i2elvis_debye_$(tag)", "df_max_i2elvis_$(tag)"
            ]
        end
        return ["dt_peak_i2elvis_$(tag)", "df_max_i2elvis_$(tag)"]
    elseif rung === :L2b
        return ["dt_plat_i2elvis_$(tag)"]
    elseif rung === :L2c
        if tag == "l2c_small_nx101"
            return [
                "dt_peak_i2elvis_$(tag)",
                "dshell_phi40_i2elvis_$(tag)",
                "dshell_unsint_i2elvis_$(tag)",
            ]
        elseif tag == "l2c_wet_nx101"
            return ["dt_peak_1d_$(tag)", "t_shift_i2elvis_debye_$(tag)"]
        end
        return ["dt_peak_i2elvis_$(tag)"]
    elseif rung === :L3
        return ["rcore_frac_erebus_$(tag)"]
    end
    return throw(ArgumentError("Unsupported suite entry: $entry"))
end

"""
    suite_metric_ids() -> Vector{String}

Return all ordered metric IDs in `i2elvis_crosscode_suite.toml`.
"""
function suite_metric_ids()::Vector{String}
    ids = String[]
    for entry in SUITE_CASES
        append!(ids, suite_case_metrics(entry))
    end
    return ids
end

"""
    metric_nx(id::AbstractString) -> Int

Return grid node count `Nx` associated with metric `id`.
"""
function metric_nx(id::AbstractString)::Int
    id in EXPECTED_METRIC_IDS && return CI_NX
    for entry in SUITE_CASES
        tag, _, _, nx, _, _, _ = entry
        if endswith(id, "_$(tag)")
            return nx
        end
    end
    return throw(ArgumentError("Unknown i2elvis_crosscode metric id '$id'"))
end

"""
    metric_units(id::AbstractString) -> String

Return physical units string for metric `id`.
"""
function metric_units(id::AbstractString)::String
    (
        endswith(id, "_K") ||
        startswith(id, "dt_peak_") ||
        startswith(id, "dt_plat_") ||
        startswith(id, "t_shift_") ||
        startswith(id, "profile_rmse_")
    ) && return "K"
    return "dimensionless"
end

"""
    metric_limit(id::AbstractString) -> NamedTuple

Return `(; atol, rtol, comparison)` tolerance specification for CI or suite metric `id`.
"""
function metric_limit(id::AbstractString)::NamedTuple
    id == "matched_heating_rel_err" &&
        return (; atol=CI_HEATING_REL_LIMIT, rtol=0.0, comparison="le_atol")
    id == "sticky_air_temp_drift_K" &&
        return (; atol=CI_AIR_DRIFT_LIMIT_K, rtol=0.0, comparison="le_atol")
    id in (
        "disk_l0_t_centre_K",
        "sphere_l0_t_centre_K",
        "disk_l1_t_centre_K",
        "sphere_l1_t_centre_K",
    ) && return (; atol=CI_TEMP_ATOL_K, rtol=0.0, comparison="isapprox")
    id in ("disk_l0_profile_rmse_K", "sphere_l0_profile_rmse_K") &&
        return (; atol=CI_PROFILE_RMSE_LIMIT_K, rtol=0.0, comparison="le_atol")
    id == "geom_l0_dt_centre_K" &&
        return (; atol=CI_GEOM_SHIFT_ATOL_K, rtol=0.0, comparison="isapprox")
    id in ("disk_l1_shell_phi40_frac", "sphere_l1_shell_phi40_frac") &&
        return (; atol=CI_SHELL_FRAC_ATOL, rtol=0.0, comparison="isapprox")
    id == "energy_lse_residual_max" &&
        return (; atol=CI_ENERGY_RES_LIMIT, rtol=0.0, comparison="le_atol")

    # Suite metrics
    if startswith(id, "dt_peak_i2elvis_l0_")
        return (; atol=SUITE_L0_DT_LIMIT_K, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "profile_rmse_i2elvis_l0_")
        lim = if endswith(id, "_nx201")
            SUITE_L0_RMSE_FINE_LIMIT_K
        elseif endswith(id, "_nx65") || endswith(id, "_noheatdif")
            SUITE_L0_RMSE_COARSE_LIMIT_K
        else
            SUITE_L0_RMSE_LIMIT_K
        end
        return (; atol=lim, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dt_peak_i2elvis_l1_")
        return (; atol=SUITE_L1_DT_LIMIT_K, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dshell_phi40_i2elvis_l1_") ||
        startswith(id, "dshell_unsint_i2elvis_l1_") ||
        startswith(id, "dshell_phi40_1d_l1_") ||
        startswith(id, "dshell_unsint_1d_l1_") ||
        startswith(id, "dshell_phi40_i2elvis_l2c_") ||
        startswith(id, "dshell_unsint_i2elvis_l2c_")
        lim = if endswith(id, "_nx201")
            SUITE_L1_SHELL_FINE_LIMIT
        elseif occursin("_small_", id)
            SUITE_L1_SHELL_SMALL_LIMIT
        else
            SUITE_L1_SHELL_LIMIT
        end
        return (; atol=lim, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dt_peak_i2elvis_l2a_")
        return (; atol=SUITE_L2A_DT_LIMIT_K, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dt_peak_i2elvis_l2c_")
        lim = occursin("_small_", id) ? SUITE_L2C_SMALL_DT_LIMIT_K : SUITE_L2A_DT_LIMIT_K
        return (; atol=lim, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dt_peak_1d_l2a_")
        return (; atol=SUITE_L2C_1D_DT_LIMIT_K, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "df_max_i2elvis_l2a_")
        return (; atol=SUITE_L2A_DF_LIMIT, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dt_plat_i2elvis_l2b_")
        return (; atol=SUITE_L2B_DT_PLAT_LIMIT_K, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "dt_peak_1d_l2c_")
        return (; atol=SUITE_L2C_1D_DT_LIMIT_K, rtol=0.0, comparison="le_atol")
    elseif startswith(id, "t_shift_i2elvis_debye_")
        return (; atol=SUITE_DEBYE_SHIFT_ATOL_K, rtol=0.0, comparison="isapprox")
    elseif startswith(id, "t_shift_i2elvis_stokes_")
        return (; atol=SUITE_STOKES_SHIFT_ATOL_K, rtol=0.0, comparison="isapprox")
    elseif startswith(id, "t_shift_i2elvis_blanket_")
        return (; atol=SUITE_SMALL_BLANKET_SHIFT_ATOL_K, rtol=0.0, comparison="isapprox")
    elseif startswith(id, "shell_shift_i2elvis_d6_")
        return (; atol=SUITE_D6_WET_SHELL_SHIFT_ATOL, rtol=0.0, comparison="isapprox")
    elseif startswith(id, "rcore_frac_erebus_l3_")
        return (; atol=SUITE_L3_RCORE_LIMIT, rtol=0.0, comparison="isapprox")
    end
    return throw(ArgumentError("Unknown i2elvis_crosscode metric id '$id'"))
end

"""
    metric_passes(val, ref, lim) -> Bool

Return whether measured `val` satisfies `lim` (`isapprox` or `le_atol`) against `ref`.
"""
function metric_passes(val::Real, ref::Real, lim::NamedTuple)::Bool
    isfinite(val) && isfinite(ref) || return false
    if lim.comparison == "le_atol"
        return 0.0 <= Float64(val) <= lim.atol
    elseif lim.comparison == "isapprox"
        return isapprox(Float64(val), Float64(ref); atol=lim.atol, rtol=lim.rtol)
    end
    return false
end

"""
    expected_suite_references() -> Dict{String,Float64}

Compute 1-D cylindrical reference values for all metrics in `suite_metric_ids()`.
"""
function expected_suite_references()::Dict{String,Float64}
    out = Dict{String,Float64}()
    for entry in SUITE_CASES
        tag, rung, baseline, nx, dt_yr, phi0, _ = entry
        for mid in suite_case_metrics(entry)
            if rung === :L3
                spec = BASELINE_SPECS[baseline]
                nst = round(Int, spec.duration_yr / dt_yr)
                dx_2d = 4.0 * spec.R_p_m / (nx - 1)
                s1d = solve_planetesimal_1d(;
                    R_p=spec.R_p_m,
                    t_form_yr=spec.t_form_yr,
                    dt_yr=dt_yr,
                    n_steps=nst,
                    Nr=SUITE_NR_REFERENCE,
                    spherical=false,
                    cp_sil=CP_SIL_L2_REF,
                    porosity_active=phi0 > 0.0,
                    phi_init=phi0,
                    melting_active=true,
                    soft_turb_mode=:erebus,
                    coreformation_active=true,
                    Xfe_init=XFE_BULK_L3_REF,
                    sticky_air_dx_m=dx_2d,
                )
                out[mid] = s1d.r_core_frac
            elseif startswith(mid, "t_shift_i2elvis_debye_")
                out[mid] = SUITE_DEBYE_SHIFT_REF_K
            elseif startswith(mid, "t_shift_i2elvis_stokes_")
                out[mid] = SUITE_STOKES_SHIFT_REF_K
            elseif startswith(mid, "t_shift_i2elvis_blanket_")
                out[mid] = SUITE_SMALL_BLANKET_SHIFT_REF_K
            elseif startswith(mid, "shell_shift_i2elvis_d6_")
                out[mid] = SUITE_D6_WET_SHELL_SHIFT_REF
            else
                out[mid] = 0.0
            end
        end
    end
    return out
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Verify that live `metrics` remain within tight regression bands around `record_path`.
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
                "Metric '$id' ($v_new) outside regression band (+/-$band) around $v_rec",
            )
        end
    end
    return isempty(errors), errors
end

"""
    check_validation_reproducibility(bench, record_path) -> Tuple{Bool,Vector{String}}

Verify schema, literal parity, config SHA-256, tolerances, and regression bands of
`record_path` against live benchmark `bench`.
"""
function check_validation_reproducibility(
    bench, record_path::String
)::Tuple{Bool,Vector{String}}
    isempty(record_path) && throw(DomainError(record_path, "record_path must be non-empty"))
    isfile(record_path) || return (false, ["Record file not found: $record_path"])
    raw = TOML.parsefile(record_path)
    ok_s, errs = validate_record_dict(raw; require_doc_pages=false, check_doc_sync=false)
    ok_s || return (false, errs)

    append!(errs, reference_literal_mismatches())
    meta = raw["metadata"]
    String(meta["id"]) == RECORD_ID ||
        push!(errs, "Expected metadata.id == '$RECORD_ID', got '$(meta["id"])'")
    cfgs = make_ci_case_configs()
    exp_sha = canonical_config_sha256(cfgs)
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

Verify `i2elvis_crosscode_suite.toml` schema, literal parity, config SHA-256, 1-D references,
pass/fail tolerances, `[[attributed_differences]]` table (`D-1` to `D-12`), and physical
ordering invariants without rerunning the Habrok suite.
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
    suite_config_sha256(raw["config"]) == exp_sha ||
        push!(errs, "The [config] section differs from the settings of the suite")

    exp_ids = suite_metric_ids()
    rec_metrics = raw["metrics"]
    rec_ids = [String(m["id"]) for m in rec_metrics]
    if rec_ids != exp_ids
        push!(errs, "Suite metric IDs do not match suite_metric_ids()")
        return false, errs
    end

    ref_map = refs === nothing ? expected_suite_references() : refs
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
                errs, "Metric '$id' reference $(m["reference"]) != expected $(ref_map[id])"
            )
        end
        PSV.fits_known_failure(SUITE_RECORD_ID, id, val) && continue
        metric_passes(val, ref_map[id], lim) ||
            push!(errs, "Suite metric '$id' ($val) fails acceptance limit")
    end

    attrs = get(raw, "attributed_differences", nothing)
    if !(attrs isa Vector) || length(attrs) != length(REQUIRED_ATTRIBUTED_DIFFERENCE_IDS)
        push!(
            errs,
            "Suite record must contain [[attributed_differences]] entries for D-1..D-12",
        )
    else
        seen_attr = Set{String}()
        valid_cases = Set(e[1] for e in SUITE_CASES)
        for (k, a) in enumerate(attrs)
            if !(a isa AbstractDict)
                push!(errs, "attributed_differences[$k] must be a table")
                continue
            end
            for req in (
                "id",
                "case",
                "mechanism",
                "units",
                "primary_label",
                "primary_value",
                "comparison_label",
                "comparison_value",
                "difference",
            )
                if !haskey(a, req)
                    push!(errs, "attributed_differences[$k] missing key '$req'")
                end
            end
            if haskey(a, "id") && a["id"] isa AbstractString
                push!(seen_attr, String(a["id"]))
            end
            if haskey(a, "case") && !(String(a["case"]) in valid_cases)
                push!(
                    errs,
                    "attributed_differences[$k].case '$(a["case"])' is not in SUITE_CASES",
                )
            end
            all_nums = true
            for nk in ("primary_value", "comparison_value", "difference")
                if !haskey(a, nk) || !(a[nk] isa Real) || !isfinite(Float64(a[nk]))
                    push!(errs, "attributed_differences[$k].$nk must be a finite number")
                    all_nums = false
                end
            end
            if all_nums &&
                !isapprox(
                Float64(a["primary_value"]) - Float64(a["comparison_value"]),
                Float64(a["difference"]);
                atol=1.0e-9,
                rtol=1.0e-12,
            )
                push!(
                    errs,
                    "attributed_differences[$k] difference != primary_value - comparison_value",
                )
            end
        end
        for req_id in REQUIRED_ATTRIBUTED_DIFFERENCE_IDS
            req_id in seen_attr ||
                push!(errs, "Missing required attributed difference '$req_id'")
        end
    end

    if isempty(errs)
        # Physical ordering invariants:
        # 1. L3 core radius: Hot (1.0 Myr) > Wet (2.5 Myr = 0) + 0.15.
        val_map["rcore_frac_erebus_l3_hot_nx101"] >
        val_map["rcore_frac_erebus_l3_wet_nx101"] + CORE_RADIUS_CONTRAST_MIN || push!(
            errs,
            "Hot L3 core radius fraction is not > 0.15 larger than unmelted Wet L3",
        )
        # 2. Strict monotonic grid convergence on L0 Hot profile RMSE (Nx = 65 -> 101 -> 201).
        (
            val_map["profile_rmse_i2elvis_l0_hot_nx201"] <
            val_map["profile_rmse_i2elvis_l0_hot_nx101"] <
            val_map["profile_rmse_i2elvis_l0_hot_nx65"]
        ) || push!(
            errs,
            "L0 Hot profile RMSE fails monotonic convergence across Nx = 65 -> 101 -> 201",
        )
        # 3. Step-halving convergence on L0 Hot D-2 decay lag (dt = 1000 yr < dt = 2000 yr).
        val_map["dt_peak_i2elvis_l0_hot_dt1000"] <
        val_map["dt_peak_i2elvis_l0_hot_nx101"] ||
            push!(errs, "L0 Hot step-halving fails to reduce D-2 peak-temperature lag")
        # 4. Soft-turbulence buffering on Hot05 collapses L2a Stokes offset by > 4x in L2b.
        val_map["dt_plat_i2elvis_l2b_hot05_nx101"] <
        TURBULENT_OFFSET_MAX * abs(val_map["t_shift_i2elvis_stokes_l2a_hot05_nx101"]) ||
            push!(
                errs,
                "L2b Hot05 soft turbulence fails to reduce L2a Stokes temperature offset by > 4x",
            )
    end

    return isempty(errs), errs
end

"""
    write_synthetic_suite_dir(out_dir::String) -> Nothing

Write a self-consistent synthetic suite directory (`header.csv` and `result_<tag>.csv`)
generated from 1-D cylindrical reference solutions for fast unit-test verification of
`I2ElvisCrossCodeExport.write_suite_record`.
"""
function write_synthetic_suite_dir(out_dir::String)::Nothing
    mkpath(out_dir)
    write(joinpath(out_dir, "header.csv"), join(SUITE_RESULT_HEADER, ",") * "\n")
    cache_1d = Dict{Tuple,Tuple{NamedTuple,NamedTuple}}()

    for entry in SUITE_CASES
        tag, rung, baseline, nx, dt_yr, phi0, heatdif = entry
        spec = BASELINE_SPECS[baseline]
        nst = round(Int, spec.duration_yr / dt_yr)
        por_on = rung in (:L1, :L2c, :L3) && phi0 > 0.0
        melt_on = rung in (:L2a, :L2b, :L2c, :L3)
        turb_on = rung in (:L2b, :L2c, :L3)
        core_on = rung === :L3
        cp_use = melt_on ? CP_SIL_L2_REF : CP_SIL_L0_REF

        nr_use = core_on ? SUITE_NR_REFERENCE : 64
        dx_air = core_on ? (4.0 * spec.R_p_m / (nx - 1)) : 0.0
        s_er, s_i2 = get!(cache_1d, (rung, baseline, nx, dt_yr, phi0)) do
            er_1d = solve_planetesimal_1d(;
                R_p=spec.R_p_m,
                t_form_yr=spec.t_form_yr,
                dt_yr=dt_yr,
                n_steps=nst,
                Nr=nr_use,
                spherical=false,
                cp_sil=cp_use,
                porosity_active=por_on,
                phi_init=por_on ? phi0 : 0.0,
                melting_active=melt_on,
                soft_turb_mode=turb_on ? :erebus : :none,
                coreformation_active=core_on,
                Xfe_init=XFE_BULK_L3_REF,
                sticky_air_dx_m=dx_air,
            )
            i2_1d = solve_planetesimal_1d(;
                R_p=spec.R_p_m,
                t_form_yr=spec.t_form_yr,
                dt_yr=dt_yr,
                n_steps=nst,
                Nr=nr_use,
                spherical=false,
                cp_sil=cp_use,
                porosity_active=por_on,
                phi_init=por_on ? phi0 : 0.0,
                melting_active=melt_on,
                soft_turb_mode=turb_on ? :i2elvis : :none,
                d7_unattenuated_rho=(rung === :L2c),
                lag_one_step=true,
                include_long_lived=true,
                coreformation_active=false,
            )
            return (er_1d, i2_1d)
        end

        # Mesh-scaled synthetic 2-D discretization offsets within acceptance bounds.
        h_fac = 100.0 / (nx - 1)
        t_er = s_er.T_peak_K + 1.8 * h_fac
        t_i2 = if tag == "l1_small_nx101"
            t_er - SUITE_SMALL_BLANKET_SHIFT_REF_K
        elseif tag == "l2a_hot05_nx101"
            t_er - SUITE_STOKES_SHIFT_REF_K
        elseif tag in ("l2a_wet_nx101", "l2c_wet_nx101")
            t_er - SUITE_DEBYE_SHIFT_REF_K
        else
            s_i2.T_peak_K + 2.4 * h_fac
        end
        t_def = s_er.T_peak_K + 0.0898 * (s_er.T_peak_K - T_SPACE_REF)
        rmse_i2 = 3.2 * h_fac
        rmse_1d = 2.1 * h_fac
        sh40_er = por_on ? clamp(s_er.d_shell_phi40_frac + 0.004 * h_fac, 0.0, 1.0) : 0.0
        sh40_i2 = if tag == "l1_wet_nx101"
            clamp(sh40_er - SUITE_D6_WET_SHELL_SHIFT_REF, 0.0, 1.0)
        elseif por_on
            clamp(s_i2.d_shell_phi40_frac - 0.005 * h_fac, 0.0, 1.0)
        else
            0.0
        end
        shun_er =
            por_on ? clamp(s_er.d_shell_unsintered_frac + 0.004 * h_fac, 0.0, 1.0) : 0.0
        shun_i2 =
            por_on ? clamp(s_i2.d_shell_unsintered_frac - 0.005 * h_fac, 0.0, 1.0) : 0.0
        f_er = melt_on ? clamp(s_er.F_max, 0.0, 1.0) : 0.0
        f_i2 = melt_on ? clamp(s_i2.F_max, 0.0, 1.0) : 0.0
        known_fail =
            PSV.known_failure(SUITE_RECORD_ID, "rcore_frac_erebus_$(tag)") !== nothing
        rc_er = if core_on && s_er.r_core_frac > 0.0 && !known_fail
            clamp(s_er.r_core_frac - 0.008, 0.0, 1.0)
        else
            0.0
        end

        vals = Any[
            tag,
            String(rung),
            String(baseline),
            nx,
            spec.R_p_m,
            spec.t_form_yr,
            spec.duration_yr,
            dt_yr,
            phi0,
            heatdif,
            t_er,
            t_i2,
            s_er.T_peak_K,
            t_def,
            rmse_i2,
            rmse_1d,
            sh40_er,
            sh40_i2,
            s_er.d_shell_phi40_frac,
            shun_er,
            shun_i2,
            s_er.d_shell_unsintered_frac,
            f_er,
            f_i2,
            s_er.F_max,
            rc_er,
            s_er.r_core_frac,
            s_i2.perco_frac,
            s_i2.melt2_frac,
            s_er.perco_frac,
            1.0e-11,
        ]
        write(joinpath(out_dir, "result_$(tag).csv"), join(vals, ",") * "\n")
    end
    return nothing
end

end # module I2ElvisCrossCodeValidation
