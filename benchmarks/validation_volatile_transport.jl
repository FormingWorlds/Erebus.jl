"""
    VolatileTransportValidation

Standalone 0-D algebraic checks, 1-D spherical finite-volume structural reference solvers,
and 2-D validation harness for multi-element (H, C, N, S, O) volatile partitioning during
core formation, C-H-O-N-S magma-ocean equilibrium degassing with NIST-JANAF graphite
saturation, sub-solidus serpentine dehydration and Darcy surface venting, and multispecies
hydrodynamic/Jeans atmospheric escape (Lichtenberg et al. 2019; Grewal et al. 2019a;
Norris & Wood 2017; Young et al. 2019; Zahnle & Kasting 1986).
"""
module VolatileTransportValidation

using Erebus
using JLD2
using Printf
using SHA
using StaticArrays
using TOML

if isdefined(parentmodule(@__MODULE__), :CoreFormationValidation)
    const CFV = getfield(parentmodule(@__MODULE__), :CoreFormationValidation)
else
    include(joinpath(@__DIR__, "validation_core_formation.jl"))
    const CFV = CoreFormationValidation
end
const MOSV = CFV.MOSV
const MSV = CFV.MSV
const PSV = CFV.PSV
const validate_record_dict = PSV.validate_record_dict

# -----------------------------------------------------------------------------
# Record IDs, Physical Constants, and Case Parameters
# -----------------------------------------------------------------------------

const RECORD_ID = "volatile_transport"
const SUITE_RECORD_ID = "volatile_transport_suite"
const CASE_ID = "volatile_mo_r50_t0.35_iwm2"

const YEARLENGTH_S = 31_557_600.0
const G_GRAV_REF = 6.67430e-11
const K_BOLTZ_REF = 1.380649e-23
const N_AVOGADRO_REF = 6.02214076e23
const R_GAS_REF = 8.31446261815324
const SIGMA_SB_REF = 5.670374419e-8
const SIGMA_COLL_REF = 3.0e-19

const M_H_REF = 0.001008
const M_C_REF = 0.012011
const M_N_REF = 0.014007
const M_O_REF = 0.015999
const M_SI_REF = 0.028085
const M_S_REF = 0.03206
const M_FE_REF = 0.055845
const M_NI_REF = 0.0586934
const M_FEO_REF = M_FE_REF + M_O_REF
const M_SIL_MEAN_REF = 0.060
const SILICATE_NBOT_REF = 2.2
const ALLOY_NI_WT_REF = 0.05
const M_H2_REF = 2.0 * M_H_REF
const M_H2O_REF = 2.0 * M_H_REF + M_O_REF
const M_CO_REF = M_C_REF + M_O_REF
const M_CO2_REF = M_C_REF + 2.0 * M_O_REF
const M_CH4_REF = M_C_REF + 4.0 * M_H_REF
const M_N2_REF = 2.0 * M_N_REF
const M_NH3_REF = M_N_REF + 3.0 * M_H_REF
const M_H2S_REF = 2.0 * M_H_REF + M_S_REF
const M_S2_REF = 2.0 * M_S_REF
const M_SO2_REF = M_S_REF + 2.0 * M_O_REF

const SPECIES_ORDER = (:H2, :H2O, :CO, :CO2, :CH4, :N2, :NH3, :H2S, :S2, :SO2)
const SPECIES_MOLAR_KG = Dict{Symbol,Float64}(
    :H2 => M_H2_REF,
    :H2O => M_H2O_REF,
    :CO => M_CO_REF,
    :CO2 => M_CO2_REF,
    :CH4 => M_CH4_REF,
    :N2 => M_N2_REF,
    :NH3 => M_NH3_REF,
    :H2S => M_H2S_REF,
    :S2 => M_S2_REF,
    :SO2 => M_SO2_REF,
)
const SPECIES_AMU_REF = Dict{Symbol,Float64}(k => v * 1000.0 for (k, v) in SPECIES_MOLAR_KG)
const SPECIES_DIAM_PM_REF = Dict{Symbol,Float64}(
    :H2 => 289.0,
    :H2O => 265.0,
    :CO2 => 330.0,
    :CH4 => 380.0,
    :N2 => 364.0,
    :CO => 376.0,
    :NH3 => 260.0,
    :H2S => 360.0,
    :SO2 => 360.0,
    :S2 => 400.0,
)
const MOL_B1000_REF = Dict{Tuple{Symbol,Symbol},Float64}(
    (:H2O, :CO2) => 1.56e21,
    (:CO2, :N2) => 1.04e21,
    (:H2, :CO2) => 4.09e21,
    (:H2, :H2O) => 4.80e21,
    (:H2, :N2) => 4.71e21,
)

# Primary volatile planetesimal parameters
const NX_REFERENCE = 65
const NR_REFERENCE = 200
const NR_HYDROUS_REFERENCE = 160
const R_PLANET_CASE = 50_000.0
const L_BOX_CASE = 120_000.0
const T_FORM_YR_CASE = 0.35e6
const DT_YR_CASE = 10_000.0
const DT_HALF_YR_CASE = 5_000.0
# Length of the magma-ocean cases in steps of `DT_YR_CASE`; the temperature limit cuts most of them
const N_STEPS_CASE = 55
const N_STEPS_CAP_CASE = 5000
# Accepted steps [yr] of the 2-D run of each magma-ocean case, which its 1-D reference takes too
const STEPS_2D_PATH = joinpath(@__DIR__, "volatile_transport_steps.toml")
# Largest temperature change per step [K]: the default of the code, and one that no fixed step reaches
const DT_MAX_K_CASE = 20.0
const DT_MAX_K_FIXED = 2000.0
const SEED_CASE = 42

const RHO_SIL_REF = 3300.0
const RHO_METAL_LIQ = 5450.0
const RHO_METAL_SOL = 5700.0
const XFE_INIT_REF = 0.20
const PHI_PORE_MIN = 1.0e-4
const T_AMB_CASE = 250.0
const T_EXO_CASE = 250.0
const T_EUTECTIC_REF = 1213.0
const DT_METAL_REF = 50.0
const L_METAL_REF = 2.7e5
const T_SOL_SIL = 1400.0
const T_LIQ_SIL = 1800.0
const L_MELT_SIL = 4.0e5
const K_ROCK_REF = 3.0
const K_METAL_COND = 30.0
const RHOCP_SIL_REF = 3.3e6
const RHOCP_METAL_REF = 4.0e6

const ETA_SOLID_CASE = 1.0e21
const ETA_MIN_CASE = 1.0e22
const ETA_MAX_CASE = 1.0e24
const ETA_FLUID_SIL_CASE = 1.0e11
const K_METAL_PERM_CASE = 1.0e-13
const D_DROP_FIXED_REF = 5.0e-3
const MAX_SUBCYCLES_CASE = 150_000
const PHI_PACK_REF = 0.65
const PHI_CRIT_PERC_REF = 0.05
const PHI_RESIDUAL_REF = 0.02
const PHI0_PERM_REF = 0.10
const PERM_EXP_REF = 3.0
const HINDERED_EXP_REF = 4.5
const F_SETTLE_START_REF = 0.40
const F_PERC_END_REF = 0.50
const CFL_SETTLING_REF = 0.5
const PHI_CORE_THRESHOLD_REF = 0.40

const DELTA_IW_CASE = -2.0
const INIT_WATER_WTPCT = 0.50
const INIT_CARBON_PPM = 1500.0
const INIT_NITROGEN_PPM = 80.0
const INIT_SULFUR_PPM = 2000.0
const WATER_AS_REF = 0.40
const KH_N2_REF = 0.0603
const C_NITRIDE_REF = 6.65e-7
const F_MELT_THRESH_CASE = 0.20
const DEGAS_DEPTH_FRAC_CASE = 0.50

# Hydrous serpentine dehydration + Darcy venting sweep parameters
const HYD_XW_INIT = 0.85
const HYD_PHI_INIT = 0.03
const HYD_PHIMIN = 0.015
const HYD_T_INIT_K = 300.0
# At this permeability water leaves on all sides alike, as in the 1-D sphere; at a value
# 100 times higher it leaves through half as many vents, which a 1-D model cannot show
const HYD_K_ROCK_M2 = 2.0e-14
const HYD_K_VENT_M2 = 2.0e-11
const HYD_ETA_SOLID = 1.0e22
const HYD_ETAMIN = 1.0e20
const HYD_N_STEPS = 70
const HYD_N_STEPS_2D_CAP = 600
const HYD_DT_YR = 15_000.0
const HYD_DURATION_YR = HYD_N_STEPS * HYD_DT_YR
const M_D_HYD = 0.120
const RHO_W_HYD = 2600.0
const RHO_FLUID_HYD = 1000.0
const MU_FLUID_HYD = 1.0e-3
const K_FLUID_HYD = 2.0
const RHOCP_FLUID_HYD = 4.2e6
const BETA_SOLID_HYD = 2.5e-9
const BETA_FLUID_HYD = 5.0e-7
const DELTA_H_HYD = 57_552.0
const DELTA_S_HYD = 57_552.0 / 773.0
const DT_DEHYD_HYD = 40.0
const DTR_DEHYD_YR = 150_000.0
const TKERRMAX_HYD = 0.05
const P_TRIPLE_H2O_PA = 611.66
const T_TRIPLE_H2O_K = 273.16
const L_SUB_H2O_REF = 2.83e6
const RV_H2O_REF = 461.5

# Acceptance tolerances: scaled to Cartesian sphere-boundary step 1.5 dx and Nx={33,65,129} Richardson error
const ENTHALPY_RESIDUAL_LIMIT = 1.5e-2
const CLOSURE_DRIFT_LIMIT = 5.0e-6
const IRON_DRIFT_LIMIT = 5.0e-4
const HYDROUS_WATER_DRIFT_LIMIT = 1.0e-12
const ENERGY_RESIDUAL_LIMIT = 1.0e-5
const HYDROUS_ENERGY_RESIDUAL_LIMIT = 1.0e-4
const CORE_RADIUS_ATOL_CELLS = 1.5
const CENTRE_TFINAL_ATOL_NX33 = 40.0
const CENTRE_TFINAL_ATOL_NX65 = 25.0
const CENTRE_TFINAL_ATOL_NX129 = 15.0
const HYD_CENTRE_TFINAL_ATOL = 15.0
const FCORE_ATOL_NX33 = 0.10
const FCORE_ATOL_NX65 = 0.055
const FCORE_ATOL_NX129 = 0.04
const FCORE_H_ATOL_NX65 = 0.005
const FOUTGAS_ATOL_NX33 = 0.12
const FOUTGAS_ATOL_NX65 = 0.065
const FOUTGAS_ATOL_NX129 = 0.045
# One-cell solidus-front shell volume step 3*(r_melt/R_p)^2*(dx/R_p) ≈ 0.080 at Nx=65 (0.014 at Nx=129)
const MO_RETAINED_H_ATOL = 0.070
const FOUTGAS_C_ATOL_NX33 = 7.5e-3
const FOUTGAS_C_ATOL_NX65 = 5.5e-3
# Limit over the 1-D value, which depends on the steps of the run
const FOUTGAS_C_SHARE_NX129 = 0.0964
const FOUTGAS_N_ATOL_NX65 = 8.0e-3
const HYD_FBOUND_ATOL = 0.055
# Added water stays below a tenth of the tolerance of the bound water, so that it cannot decide it
const HYDROUS_WATER_ADDED_LIMIT = HYD_FBOUND_ATOL / 10.0
# Bound water and pore water of a hydrous body at the start [kg]
const HYD_WATER_START_KG =
    (4.0 * pi / 3.0) *
    R_PLANET_CASE^3 *
    (
        (1.0 - HYD_PHI_INIT) * HYD_XW_INIT * M_H2O_REF / (
            (1.0 - HYD_XW_INIT) * M_D_HYD / RHO_SIL_REF +
            HYD_XW_INIT * (M_D_HYD + M_H2O_REF) / RHO_W_HYD
        ) + HYD_PHI_INIT * RHO_FLUID_HYD
    )
const SUBTHRESHOLD_ATOL = 1.0e-3
# Limits of the escaped share over its 1-D value, see `escaped_share_limit`
const ESC_FRAC_SHARE_NX33 = 0.50
const ESC_FRAC_SHARE_NX65 = 0.25
const ESC_FRAC_SHARE_NX129 = 0.15

const EXPECTED_METRIC_IDS = (
    "enthalpy_residual_1d",
    "core_radius_nx65",
    "centre_t_final_nx65",
    "f_core_C_nx65",
    "f_core_S_nx65",
    "f_core_N_nx65",
    "f_core_H_nx65",
    "f_outgas_H_nx65",
    "f_outgas_C_nx65",
    "f_outgas_N_nx65",
    "esc_frac_total_nx65",
    "closure_H_drift_nx65",
    "closure_C_drift_nx65",
    "closure_N_drift_nx65",
    "closure_S_drift_nx65",
    "closure_O_drift_nx65",
    "iron_inventory_drift_nx65",
    "energy_lse_residual_nx65",
)

# Suite cases: (tag, kind, Nx, R_p_m, L_box_m, t_form_myr, dt_yr, n_steps)
const SUITE_CASES = (
    ("grid_nx33", :mo, 33, 50_000.0, 120_000.0, 0.35, 10_000.0, 55),
    ("grid_nx65", :mo, 65, 50_000.0, 120_000.0, 0.35, 10_000.0, 55),
    ("grid_nx129", :mo, 129, 50_000.0, 120_000.0, 0.35, 2_750.0, 200),
    ("dt_half_nx65", :mo, 65, 50_000.0, 120_000.0, 0.35, 5_000.0, 110),
    ("mo_tf0p20", :mo, 65, 50_000.0, 120_000.0, 0.20, 10_000.0, 55),
    ("mo_tf0p27", :mo, 65, 50_000.0, 120_000.0, 0.27, 10_000.0, 55),
    ("mo_tf0p35", :mo, 65, 50_000.0, 120_000.0, 0.35, 10_000.0, 55),
    ("mo_tf0p42", :mo, 65, 50_000.0, 120_000.0, 0.42, 10_000.0, 55),
    ("mo_tf2p50", :mo, 65, 50_000.0, 120_000.0, 2.50, 10_000.0, 55),
    ("hyd_tf1p10", :hyd, 129, 50_000.0, 120_000.0, 1.10, 15_000.0, 70),
    ("hyd_tf1p35", :hyd, 65, 50_000.0, 120_000.0, 1.35, 15_000.0, 70),
    ("hyd_tf1p65", :hyd, 65, 50_000.0, 120_000.0, 1.65, 15_000.0, 70),
    ("hyd_tf2p10", :hyd, 65, 50_000.0, 120_000.0, 2.10, 15_000.0, 70),
    ("hyd_tf3p00", :hyd, 65, 50_000.0, 120_000.0, 3.00, 15_000.0, 70),
    ("esc_r35", :mo, 65, 35_000.0, 84_000.0, 0.35, 10_000.0, 55),
    ("esc_r50", :mo, 65, 50_000.0, 120_000.0, 0.35, 10_000.0, 55),
    ("esc_r150", :mo, 65, 150_000.0, 360_000.0, 0.35, 10_000.0, 55),
    ("esc_r300", :mo, 65, 300_000.0, 720_000.0, 0.35, 10_000.0, 55),
)

const MO_SWEEP_TFORM_MYR = Tuple(c[6] for c in SUITE_CASES if startswith(c[1], "mo_"))
const HYD_SWEEP_TFORM_MYR = Tuple(c[6] for c in SUITE_CASES if startswith(c[1], "hyd_"))
const ESC_SWEEP_RP_KM = Tuple(
    c[4] * 1.0e-3 for c in SUITE_CASES if startswith(c[1], "esc_")
)

# Deduplicated canonical source tags for identical 2-D parameter points in SUITE_CASES
const SUITE_CANONICAL_TAG = Dict{String,String}(
    "mo_tf0p35" => "grid_nx65", "esc_r50" => "grid_nx65"
)

# Cases with equal steps. In the others the limit of the temperature change cuts the step, and a cut by
# 20 times multiplies the rounding difference of 2 computers
const SUITE_EQUAL_STEP_TAGS = ("grid_nx129",)

"""
    read_steps_2d(path=STEPS_2D_PATH) -> Dict{String,Vector{Float64}}

Read the accepted steps [yr] of the 2-D runs, one array for each magma-ocean case.
"""
function read_steps_2d(path::String=STEPS_2D_PATH)::Dict{String,Vector{Float64}}
    return Dict(tag => Float64.(s) for (tag, s) in TOML.parsefile(path))
end

const STEPS_2D = NamedTuple(
    Symbol(t) => Tuple(s) for (t, s) in sort!(collect(read_steps_2d()); by=first)
)

"""
    steps_2d(tag) -> Vector{Float64}

Accepted steps [yr] of the 2-D run of the magma-ocean case `tag`.

# Raises
- `KeyError`: If `tag` is no magma-ocean case with stored steps.
"""
function steps_2d(tag::AbstractString)::Vector{Float64}
    key = Symbol(get(SUITE_CANONICAL_TAG, String(tag), String(tag)))
    haskey(STEPS_2D, key) || throw(KeyError(String(tag)))
    return collect(STEPS_2D[key])
end

const HASHED_CASE_CONSTANTS = (
    :NR_REFERENCE,
    :NR_HYDROUS_REFERENCE,
    :RHO_SIL_REF,
    :RHO_METAL_LIQ,
    :RHO_METAL_SOL,
    :XFE_INIT_REF,
    :PHI_PORE_MIN,
    :T_AMB_CASE,
    :T_EXO_CASE,
    :T_EUTECTIC_REF,
    :DT_METAL_REF,
    :L_METAL_REF,
    :T_SOL_SIL,
    :T_LIQ_SIL,
    :L_MELT_SIL,
    :K_ROCK_REF,
    :K_METAL_COND,
    :RHOCP_SIL_REF,
    :RHOCP_METAL_REF,
    :ETA_SOLID_CASE,
    :ETA_MIN_CASE,
    :ETA_MAX_CASE,
    :ETA_FLUID_SIL_CASE,
    :K_METAL_PERM_CASE,
    :D_DROP_FIXED_REF,
    :MAX_SUBCYCLES_CASE,
    :PHI_PACK_REF,
    :PHI_CRIT_PERC_REF,
    :PHI_RESIDUAL_REF,
    :PHI0_PERM_REF,
    :PERM_EXP_REF,
    :HINDERED_EXP_REF,
    :F_SETTLE_START_REF,
    :F_PERC_END_REF,
    :CFL_SETTLING_REF,
    :PHI_CORE_THRESHOLD_REF,
    :SILICATE_NBOT_REF,
    :ALLOY_NI_WT_REF,
    :DELTA_IW_CASE,
    :INIT_WATER_WTPCT,
    :INIT_CARBON_PPM,
    :INIT_NITROGEN_PPM,
    :INIT_SULFUR_PPM,
    :WATER_AS_REF,
    :KH_N2_REF,
    :C_NITRIDE_REF,
    :F_MELT_THRESH_CASE,
    :DEGAS_DEPTH_FRAC_CASE,
    :HYD_XW_INIT,
    :HYD_PHI_INIT,
    :HYD_PHIMIN,
    :HYD_T_INIT_K,
    :HYD_K_ROCK_M2,
    :HYD_K_VENT_M2,
    :HYD_ETA_SOLID,
    :HYD_ETAMIN,
    :HYD_N_STEPS,
    :HYD_N_STEPS_2D_CAP,
    :HYD_DT_YR,
    :HYD_DURATION_YR,
    :M_D_HYD,
    :RHO_W_HYD,
    :RHO_FLUID_HYD,
    :MU_FLUID_HYD,
    :K_FLUID_HYD,
    :RHOCP_FLUID_HYD,
    :BETA_SOLID_HYD,
    :BETA_FLUID_HYD,
    :DELTA_H_HYD,
    :DELTA_S_HYD,
    :DT_DEHYD_HYD,
    :DTR_DEHYD_YR,
    :TKERRMAX_HYD,
    :P_TRIPLE_H2O_PA,
    :T_TRIPLE_H2O_K,
    :L_SUB_H2O_REF,
    :RV_H2O_REF,
)

const SUITE_RESULT_HEADER = (
    "tag",
    "kind",
    "Nx",
    "R_planet_m",
    "t_form_myr",
    "dt_yr",
    "n_steps",
    "dx",
    "rcore",
    "rcore_ref",
    "T_centre",
    "T_centre_ref",
    "f_core_C",
    "f_core_C_ref",
    "f_core_S",
    "f_core_S_ref",
    "f_outgas_H",
    "f_outgas_H_ref",
    "f_outgas_C",
    "f_outgas_C_ref",
    "f_graphite_C",
    "f_graphite_C_ref",
    "f_retained_primary",
    "f_retained_primary_ref",
    "esc_frac_total",
    "esc_frac_total_ref",
    "closure_drift_max",
    "energy_res",
    "water_added_share",
    "water_added_kg",
)

# -----------------------------------------------------------------------------
# Configuration Builders and Literal Parity Checks
# -----------------------------------------------------------------------------

"""
    planet_mass_exact(R_p=R_PLANET_CASE; Xfe=XFE_INIT_REF, phi=PHI_PORE_MIN) -> Float64

Compute exact 3-D spherical planetesimal mass [kg] for radius `R_p` [m], bulk metal
volume fraction `Xfe` [-], and initial pore fraction `phi` [-].

# Arguments
- `R_p`: Planetesimal radius [m].
- `Xfe`: Initial bulk metal volume fraction [-].
- `phi`: Initial pore volume fraction [-].

# Returns
- `Float64`: Total planetesimal mass [kg].
"""
function planet_mass_exact(
    R_p::Real=R_PLANET_CASE; Xfe::Real=XFE_INIT_REF, phi::Real=PHI_PORE_MIN
)::Float64
    rp = Float64(R_p)
    xf = Float64(Xfe)
    ph = Float64(phi)
    (isfinite(rp) && rp > 0.0) || throw(DomainError(rp, "R_p must be positive and finite"))
    (isfinite(xf) && 0.0 <= xf <= 1.0) ||
        throw(DomainError(xf, "Xfe must be finite and in [0, 1]"))
    (isfinite(ph) && 0.0 <= ph < 1.0) ||
        throw(DomainError(ph, "phi must be finite and in [0, 1)"))
    rho_rock = (1.0 - ph) * RHO_SIL_REF + ph * RHO_FLUID_HYD
    rho_bulk = (1.0 - xf) * rho_rock + xf * RHO_METAL_SOL
    return (4.0 * pi / 3.0) * rp^3 * rho_bulk
end

"""
    make_volatile_case_config(; Nx=NX_REFERENCE, R_p=R_PLANET_CASE, ...) -> SimulationConfig

Construct a coupled `SimulationConfig` for planetesimal core formation, metal-silicate
volatile partitioning, equilibrium magma-ocean degassing, and multispecies escape.

# Arguments
- `Nx`: Basic grid nodes per axis (`>= 5`).
- `R_p`: Planetesimal radius [m].
- `L_box`: Square computational domain width [m] (`> 2 * R_p`).
- `t_form_yr`: Accretion time after CAI condensation [yr] (`>= 0`).
- `dt_yr`: Longest step, and the first one [yr] (`> 0`).
- `n_steps`: Length of the run in steps of `dt_yr` (`>= 1`).
- `fixed_steps`: Whether the run has `n_steps` steps, within 30 Myr. Else it ends after the time of
  `n_steps * dt_yr`.
- `DTmax_K`: Largest temperature change of a step [K] (`> 0`). A larger one cuts the step. The default
  is 20 K, or less in proportion for `dt_yr` below 10 kyr, and 2000 K with `fixed_steps`.

# Returns
- `SimulationConfig`: Validated simulation configuration.

# Raises
- `DomainError`: If grid size, geometry, time step, or physical bounds are invalid.
"""
function make_volatile_case_config(;
    Nx::Int=NX_REFERENCE,
    R_p::Float64=R_PLANET_CASE,
    L_box::Float64=L_BOX_CASE,
    t_form_yr::Float64=T_FORM_YR_CASE,
    dt_yr::Float64=DT_YR_CASE,
    n_steps::Int=N_STEPS_CASE,
    Xfe_bulk::Float64=XFE_INIT_REF,
    delta_IW::Float64=DELTA_IW_CASE,
    initial_water_wtpct::Float64=INIT_WATER_WTPCT,
    initial_carbon_ppm::Float64=INIT_CARBON_PPM,
    initial_nitrogen_ppm::Float64=INIT_NITROGEN_PPM,
    initial_sulfur_ppm::Float64=INIT_SULFUR_PPM,
    metal_partition_active::Bool=true,
    magma_degassing_active::Bool=true,
    graphite_saturation::Bool=true,
    atmosphere_active::Bool=true,
    atmosphere_mode::Symbol=:isothermal,
    escape_active::Bool=true,
    crossover_active::Bool=true,
    percolation_active::Bool=true,
    settling_active::Bool=true,
    k_metal_ref::Float64=K_METAL_PERM_CASE,
    max_subcycles::Int=MAX_SUBCYCLES_CASE,
    fixed_steps::Bool=false,
    DTmax_K::Float64=if fixed_steps
        DT_MAX_K_FIXED
    else
        DT_MAX_K_CASE * min(1.0, dt_yr / DT_YR_CASE)
    end,
    savematstep::Int=(fixed_steps ? n_steps : N_STEPS_CAP_CASE) + 10,
    output_mode::Symbol=:telemetry,
    seed::Int=SEED_CASE,
)::SimulationConfig
    Nx >= 5 || throw(DomainError(Nx, "Nx must be >= 5"))
    n_steps >= 1 || throw(DomainError(n_steps, "n_steps must be >= 1"))
    (isfinite(R_p) && R_p > 0.0 && isfinite(L_box) && L_box > 2.0 * R_p) ||
        throw(DomainError((R_p, L_box), "Require R_p > 0 and L_box > 2 * R_p"))
    (isfinite(dt_yr) && dt_yr > 0.0) ||
        throw(DomainError(dt_yr, "dt_yr must be positive and finite"))
    (isfinite(DTmax_K) && DTmax_K > 0.0) ||
        throw(DomainError(DTmax_K, "DTmax_K must be positive and finite"))
    (isfinite(t_form_yr) && t_form_yr >= 0.0) ||
        throw(DomainError(t_form_yr, "t_form_yr must be non-negative and finite"))
    M_p = planet_mass_exact(R_p; Xfe=Xfe_bulk, phi=PHI_PORE_MIN)

    return SimulationConfig(;
        grid=GridConfig(; xsize=L_box, ysize=L_box, Nx=Nx, Ny=Nx),
        geometry=GeometryConfig(;
            rplanet=R_p,
            rcrust=R_p,
            xcenter=L_box / 2.0,
            ycenter=L_box / 2.0,
            spherical_metric=true,
            spherical_flow=true,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=t_form_yr,
            endtime=t_form_yr + (fixed_steps ? 3.0e7 : n_steps * dt_yr),
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            dxymax=0.5,
            dxymax_fluid=1.0,
            DTmax=DTmax_K,
            n_steps=fixed_steps ? n_steps : N_STEPS_CAP_CASE,
        ),
        solver=SolverConfig(;
            seed=seed,
            hydromech_solver=:direct,
            etamin=ETA_MIN_CASE,
            etamax=ETA_MAX_CASE,
            dphimax=1.0,
            randomize_composition=false,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=true,
            hr_fe=false,
            ratio_al=PSV.RATIO_AL_L16,
            phim0=PHI_PORE_MIN,
            thermal_buoyancy=false,
            surface_radiation=false,
            surface_temperature=atmosphere_active ? :sticky_air : :insulated,
            tmsolidphase=T_SOL_SIL,
        ),
        materials=MaterialConfig(;
            rhosolidm=SVector{3,Float64}([RHO_SIL_REF, RHO_SIL_REF, 1.0]),
            rhofluidm=SVector{3,Float64}([RHO_FLUID_HYD, RHO_FLUID_HYD, 1.0]),
            etasolidm=SVector{3,Float64}([ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e16]),
            etasolidmm=SVector{3,Float64}([ETA_SOLID_CASE, ETA_SOLID_CASE, 1.0e16]),
            ksolidm=SVector{3,Float64}([K_ROCK_REF, K_ROCK_REF, 300.0]),
            kfluidm=SVector{3,Float64}([K_ROCK_REF, K_ROCK_REF, 300.0]),
            rhocpsolidm=SVector{3,Float64}([RHOCP_SIL_REF, RHOCP_SIL_REF, 3.0e6]),
            rhocpfluidm=SVector{3,Float64}([RHOCP_SIL_REF, RHOCP_SIL_REF, 3.0e6]),
            kphim0=SVector{3,Float64}([1.0e-24, 1.0e-24, 1.0e-24]),
            alphasolidm=SVector{3,Float64}([0.0, 0.0, 0.0]),
            alphafluidm=SVector{3,Float64}([0.0, 0.0, 0.0]),
            tkm0=SVector{3,Float64}([T_AMB_CASE, T_AMB_CASE, T_AMB_CASE]),
            XWsolidm_init=SVector{3,Float64}([0.0, 0.0, NaN]),
        ),
        poroelasticity=PoroelasticConfig(;
            betasolid=1.0e-16, betafluid=1.0e-16, phimin=PHI_PORE_MIN, hydrofracture=false
        ),
        porosity=PorosityConfig(; model=:none),
        output=OutputConfig(;
            mode=output_mode,
            telemetrystep=1,
            savematstep=savematstep,
            visstep=(fixed_steps ? n_steps : N_STEPS_CAP_CASE) + 10,
            save_final=false,
        ),
        reaction=ReactionConfig(; active=false),
        melting=MeltingConfig(;
            active=true,
            soft_turbulence=true,
            turb_exponent=CFV.TURB_EXP_REF,
            eta_fluid_silicate=ETA_FLUID_SIL_CASE,
            L_melt=L_MELT_SIL,
            T_solidus=SVector{3,Float64}([T_SOL_SIL, T_SOL_SIL, NaN]),
            T_liquidus=SVector{3,Float64}([T_LIQ_SIL, T_LIQ_SIL, NaN]),
            rho_melt=RHO_SIL_REF,
        ),
        coreformation=CoreFormationConfig(;
            percolation_active=percolation_active,
            settling_active=settling_active,
            metal_density_mode=:constant,
            rho_metal=RHO_METAL_LIQ,
            rho_metal_solid=RHO_METAL_SOL,
            L_metal=L_METAL_REF,
            eta_metal=CFV.ETA_METAL_LIQ,
            k_metal=K_METAL_COND,
            rhocp_metal=RHOCP_METAL_REF,
            Xfe_bulk=Xfe_bulk,
            phi_pack=PHI_PACK_REF,
            T_eutectic=T_EUTECTIC_REF,
            dT_metal=DT_METAL_REF,
            k_metal_ref=k_metal_ref,
            perm_exponent=PERM_EXP_REF,
            phi_crit_perc=PHI_CRIT_PERC_REF,
            phi_residual=PHI_RESIDUAL_REF,
            phi0=PHI0_PERM_REF,
            droplet_size_mode=:fixed,
            droplet_diameter_fixed=D_DROP_FIXED_REF,
            hindered_exponent=HINDERED_EXP_REF,
            F_settle_start=F_SETTLE_START_REF,
            F_perc_end=F_PERC_END_REF,
            segregation_heating=true,
            cfl_settling=CFL_SETTLING_REF,
            max_subcycles=max_subcycles,
        ),
        metal_partition=MetalPartitionConfig(;
            active=metal_partition_active,
            model_carbon=:li2016,
            model_nitrogen=:shi2022,
            model_hydrogen=:tagawa2021,
            model_sulfur=:boujibar2014,
            silicate_nbot=SILICATE_NBOT_REF,
            alloy_ni_wt=ALLOY_NI_WT_REF,
            non_henrian_carbon=false,
            dynamic_saturation_caps=true,
            equilibration_rate=1.0,
            dynamic_sulfur_density=false,
            phi_core_threshold=PHI_CORE_THRESHOLD_REF,
        ),
        volatiles=VolatilesConfig(;
            active=true,
            speciation_active=true,
            fO2_delta_IW=delta_IW,
            water_solubility_coeff=WATER_AS_REF,
            water_law=:burnham_dixon,
            nitrogen_law=:libourel2003,
            nitrogen_henry_coeff=KH_N2_REF,
            nitrogen_nitride_capacity=C_NITRIDE_REF,
            initial_water_wtpct=initial_water_wtpct,
            initial_carbon_ppm=initial_carbon_ppm,
            initial_nitrogen_ppm=initial_nitrogen_ppm,
            initial_sulfur_ppm=initial_sulfur_ppm,
            carbon_active=true,
            graphite_saturation=graphite_saturation,
            sulfur_active=true,
            sulfide_law=:boulliung2023,
        ),
        magma_degassing=MagmaOceanDegassingConfig(;
            active=magma_degassing_active,
            mode=:equilibrium,
            F_melt_threshold=F_MELT_THRESH_CASE,
            degas_depth_fraction=DEGAS_DEPTH_FRAC_CASE,
            redox_coupled=true,
            efficiency=1.0,
            water_As=WATER_AS_REF,
            nitrogen_law=:libourel2003,
        ),
        atmosphere=AtmosphereConfig(;
            active=atmosphere_active,
            mode=atmosphere_mode,
            crossover_active=crossover_active,
        ),
        escape=EscapeConfig(;
            active=escape_active,
            M_planet=M_p,
            R_planet=R_p,
            R_exobase=R_p,
            T_exobase=T_EXO_CASE,
            multi_species=true,
            hydrodynamic=true,
            xuv_driven=false,
        ),
        venting=VentingConfig(; active=false),
        retention=RetentionConfig(; active=false),
        hydrothermal=HydrothermalConfig(; active=false),
        accretion=AccretionConfig(; active=false),
        telescoping=TelescopingConfig(; active=false),
        refractory=RefractoryConfig(; active=false),
        volatile_mixture=VolatileMixtureConfig(; active=false),
        magma_transport=MagmaTransportConfig(; active=false),
        redox=RedoxConfig(; active=false),
        disk=DiskConfig(;
            enabled=false, model=:fixed, t_ambient=T_AMB_CASE, dispersal_active=false
        ),
    )
end

"""
    make_hydrous_venting_config(; Nx=NX_REFERENCE, R_p=R_PLANET_CASE, t_form_yr=1.20e6, ...) -> SimulationConfig

Construct a sub-solidus hydrous chondritic `SimulationConfig` for serpentine dehydration,
radial Darcy pore-pressure diffusion, continuous triple-point Robin venting, and escape.

# Arguments
- `Nx`: Basic grid nodes per axis (`>= 5`).
- `R_p`: Planetesimal radius [m] (`> 0`).
- `L_box`: Square domain width [m] (`> 2 * R_p`).
- `t_form_yr`: Formation time after CAI condensation [yr] (`>= 0`).
- `dt_yr`: Initial and maximum step duration [yr] (`> 0`).
- `n_steps`: Maximum step count (`>= 1`).
- `duration_yr`: Target physical integration duration [yr] (`> 0`).
- `XW_init`: Initial phyllosilicate hydration fraction in `[0, 1]` [-].
- `phi_init`: Initial pore volume fraction in `(0, 1)` [-].
- `k_rock`: Reference rock permeability [m^2] (`> 0`).
- `k_vent`: Outer-boundary venting permeability [m^2] (`> 0`).
- `seed`: Random seed [-].

# Returns
- `SimulationConfig`: Validated hydrous venting configuration.

# Raises
- `DomainError`: If any grid, time, composition, porosity, or permeability input is out of bounds.
"""
function make_hydrous_venting_config(;
    Nx::Int=NX_REFERENCE,
    R_p::Float64=R_PLANET_CASE,
    L_box::Float64=L_BOX_CASE,
    t_form_yr::Float64=1.20e6,
    dt_yr::Float64=HYD_DT_YR,
    n_steps::Int=HYD_N_STEPS_2D_CAP,
    duration_yr::Float64=HYD_DURATION_YR,
    XW_init::Float64=HYD_XW_INIT,
    phi_init::Float64=HYD_PHI_INIT,
    k_rock::Float64=HYD_K_ROCK_M2,
    k_vent::Float64=HYD_K_VENT_M2,
    seed::Int=SEED_CASE,
)::SimulationConfig
    Nx >= 5 || throw(DomainError(Nx, "Nx must be >= 5"))
    n_steps >= 1 || throw(DomainError(n_steps, "n_steps must be >= 1"))
    (isfinite(R_p) && R_p > 0.0 && isfinite(L_box) && L_box > 2.0 * R_p) ||
        throw(DomainError((R_p, L_box), "Require R_p > 0 and L_box > 2 * R_p"))
    (isfinite(t_form_yr) && t_form_yr >= 0.0) ||
        throw(DomainError(t_form_yr, "t_form_yr must be >= 0 and finite"))
    (isfinite(dt_yr) && dt_yr > 0.0 && isfinite(duration_yr) && duration_yr > 0.0) ||
        throw(DomainError((dt_yr, duration_yr), "Require dt_yr > 0 and duration_yr > 0"))
    (isfinite(XW_init) && 0.0 <= XW_init <= 1.0) ||
        throw(DomainError(XW_init, "XW_init must be finite and in [0, 1]"))
    (isfinite(phi_init) && HYD_PHIMIN <= phi_init < 1.0) ||
        throw(DomainError(phi_init, "phi_init must be finite and in [HYD_PHIMIN, 1)"))
    (isfinite(k_rock) && k_rock > 0.0 && isfinite(k_vent) && k_vent > 0.0) ||
        throw(DomainError((k_rock, k_vent), "Require k_rock > 0 and k_vent > 0"))
    M_p =
        (4.0 * pi / 3.0) * R_p^3 * ((1.0 - phi_init) * RHO_W_HYD + phi_init * RHO_FLUID_HYD)

    return SimulationConfig(;
        grid=GridConfig(; xsize=L_box, ysize=L_box, Nx=Nx, Ny=Nx),
        geometry=GeometryConfig(;
            rplanet=R_p,
            rcrust=R_p,
            xcenter=L_box / 2.0,
            ycenter=L_box / 2.0,
            spherical_metric=true,
            spherical_flow=true,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=t_form_yr,
            endtime=t_form_yr + duration_yr - 1.0,
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            dxymax=0.5,
            dxymax_fluid=1.0,
            DTmax=1000.0,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            seed=seed,
            hydromech_solver=:direct,
            etamin=HYD_ETAMIN,
            etamax=ETA_MAX_CASE,
            dphimax=1.0,
            max_thermochemical_iterations=15,
            randomize_composition=false,
        ),
        thermodynamics=ThermalConfig(;
            hr_al=true,
            hr_fe=false,
            ratio_al=PSV.RATIO_AL_L16,
            phim0=phi_init,
            thermal_buoyancy=false,
            surface_radiation=false,
            surface_temperature=:insulated,
            tmfluidphase=273.0,
            ice_latent_heat=false,
        ),
        materials=MaterialConfig(;
            rhosolidm=SVector{3,Float64}([RHO_SIL_REF, RHO_SIL_REF, 1.0]),
            rhofluidm=SVector{3,Float64}([RHO_FLUID_HYD, RHO_FLUID_HYD, 1.0]),
            etasolidm=SVector{3,Float64}([HYD_ETA_SOLID, HYD_ETA_SOLID, 1.0e16]),
            etasolidmm=SVector{3,Float64}([HYD_ETA_SOLID, HYD_ETA_SOLID, 1.0e16]),
            etafluidm=SVector{3,Float64}([MU_FLUID_HYD, MU_FLUID_HYD, MU_FLUID_HYD]),
            etafluidmm=SVector{3,Float64}([MU_FLUID_HYD, MU_FLUID_HYD, MU_FLUID_HYD]),
            ksolidm=SVector{3,Float64}([K_ROCK_REF, K_ROCK_REF, 300.0]),
            kfluidm=SVector{3,Float64}([K_FLUID_HYD, K_FLUID_HYD, 300.0]),
            rhocpsolidm=SVector{3,Float64}([RHOCP_SIL_REF, RHOCP_SIL_REF, 3.0e6]),
            rhocpfluidm=SVector{3,Float64}([RHOCP_FLUID_HYD, RHOCP_FLUID_HYD, 3.0e6]),
            kphim0=SVector{3,Float64}([k_rock, k_rock, 1.0e-28]),
            cohessolidm=SVector{3,Float64}([1.0e15, 1.0e15, 1.0e15]),
            tenssolidm=SVector{3,Float64}([1.0e15, 1.0e15, 1.0e15]),
            alphasolidm=SVector{3,Float64}([0.0, 0.0, 0.0]),
            alphafluidm=SVector{3,Float64}([0.0, 0.0, 0.0]),
            tkm0=SVector{3,Float64}([HYD_T_INIT_K, HYD_T_INIT_K, T_AMB_CASE]),
            XWsolidm_init=SVector{3,Float64}([XW_init, XW_init, NaN]),
        ),
        poroelasticity=PoroelasticConfig(;
            betasolid=BETA_SOLID_HYD,
            betafluid=BETA_FLUID_HYD,
            phimin=HYD_PHIMIN,
            hydrofracture=false,
        ),
        porosity=PorosityConfig(; model=:none),
        reaction=ReactionConfig(;
            active=true,
            hydration_active=false,
            dehydration_active=true,
            hydration_mode=9,
            dehydration_mode=9,
            dtreaction_hydration=1.0e12 * YEARLENGTH_S,
            dtreaction_dehydration=DTR_DEHYD_YR * YEARLENGTH_S,
            equilibrium_mode=:univariant,
            dT_dehydration=DT_DEHYD_HYD,
            delta_H=DELTA_H_HYD,
            delta_S=DELTA_S_HYD,
            tkerrmax=TKERRMAX_HYD,
            pferrmax=1.0e5,
            cfl_reaction=100.0,
            dphi_reaction_max=1.0,
        ),
        venting=VentingConfig(;
            active=true,
            mode=:darcy_sink,
            species=:H2O,
            k_vent=k_vent,
            latent_cooling=false,
            ice_sealing=false,
        ),
        escape=EscapeConfig(;
            active=true,
            M_planet=M_p,
            R_planet=R_p,
            R_exobase=R_p,
            T_exobase=T_EXO_CASE,
            species=:H2O,
            multi_species=false,
            hydrodynamic=true,
        ),
        output=OutputConfig(;
            mode=:telemetry,
            telemetrystep=1,
            savematstep=n_steps + 10,
            visstep=n_steps + 10,
            save_final=false,
        ),
        melting=MeltingConfig(; active=false),
        coreformation=CoreFormationConfig(;
            percolation_active=false, settling_active=false
        ),
        metal_partition=MetalPartitionConfig(; active=false),
        volatiles=VolatilesConfig(; active=false),
        magma_degassing=MagmaOceanDegassingConfig(; active=false),
        atmosphere=AtmosphereConfig(; active=false),
        retention=RetentionConfig(; active=false),
        disk=DiskConfig(;
            enabled=false,
            model=:fixed,
            t_ambient=T_AMB_CASE,
            p_amb_disk=10.0,
            dispersal_active=false,
        ),
    )
end

"""
    reference_literal_mismatches(cfg=make_volatile_case_config()) -> Vector{String}

Return mismatch messages for any 1-D volatile reference literal that differs from `cfg`.
"""
function reference_literal_mismatches(
    cfg::SimulationConfig=make_volatile_case_config()
)::Vector{String}
    errors = String[]
    checks = (
        ("RHO_SIL_REF", RHO_SIL_REF, cfg.materials.rhosolidm[1]),
        ("RHOCP_SIL_REF", RHOCP_SIL_REF, cfg.materials.rhocpsolidm[1]),
        ("K_ROCK_REF", K_ROCK_REF, cfg.materials.ksolidm[1]),
        ("RHO_METAL_LIQ", RHO_METAL_LIQ, cfg.coreformation.rho_metal),
        ("RHO_METAL_SOL", RHO_METAL_SOL, cfg.coreformation.rho_metal_solid),
        ("RHOCP_METAL_REF", RHOCP_METAL_REF, cfg.coreformation.rhocp_metal),
        ("K_METAL_COND", K_METAL_COND, cfg.coreformation.k_metal),
        ("XFE_INIT_REF", XFE_INIT_REF, cfg.coreformation.Xfe_bulk),
        ("L_METAL_REF", L_METAL_REF, cfg.coreformation.L_metal),
        ("L_MELT_SIL", L_MELT_SIL, cfg.melting.L_melt),
        ("T_EUTECTIC_REF", T_EUTECTIC_REF, cfg.coreformation.T_eutectic),
        ("DT_METAL_REF", DT_METAL_REF, cfg.coreformation.dT_metal),
        ("T_SOL_SIL", T_SOL_SIL, cfg.melting.T_solidus[1]),
        ("T_LIQ_SIL", T_LIQ_SIL, cfg.melting.T_liquidus[1]),
        ("K_METAL_PERM_CASE", K_METAL_PERM_CASE, cfg.coreformation.k_metal_ref),
        ("PHI_PACK_REF", PHI_PACK_REF, cfg.coreformation.phi_pack),
        ("PERM_EXP_REF", PERM_EXP_REF, cfg.coreformation.perm_exponent),
        ("PHI_CRIT_PERC_REF", PHI_CRIT_PERC_REF, cfg.coreformation.phi_crit_perc),
        ("PHI_RESIDUAL_REF", PHI_RESIDUAL_REF, cfg.coreformation.phi_residual),
        ("PHI0_PERM_REF", PHI0_PERM_REF, cfg.coreformation.phi0),
        ("D_DROP_FIXED_REF", D_DROP_FIXED_REF, cfg.coreformation.droplet_diameter_fixed),
        ("HINDERED_EXP_REF", HINDERED_EXP_REF, cfg.coreformation.hindered_exponent),
        ("F_SETTLE_START_REF", F_SETTLE_START_REF, cfg.coreformation.F_settle_start),
        ("F_PERC_END_REF", F_PERC_END_REF, cfg.coreformation.F_perc_end),
        ("CFL_SETTLING_REF", CFL_SETTLING_REF, cfg.coreformation.cfl_settling),
        (
            "MAX_SUBCYCLES_CASE",
            Float64(MAX_SUBCYCLES_CASE),
            Float64(cfg.coreformation.max_subcycles),
        ),
        (
            "PHI_CORE_THRESHOLD_REF",
            PHI_CORE_THRESHOLD_REF,
            cfg.metal_partition.phi_core_threshold,
        ),
        ("SILICATE_NBOT_REF", SILICATE_NBOT_REF, cfg.metal_partition.silicate_nbot),
        ("ALLOY_NI_WT_REF", ALLOY_NI_WT_REF, cfg.metal_partition.alloy_ni_wt),
        ("DELTA_IW_CASE", DELTA_IW_CASE, cfg.volatiles.fO2_delta_IW),
        ("INIT_WATER_WTPCT", INIT_WATER_WTPCT, cfg.volatiles.initial_water_wtpct),
        ("INIT_CARBON_PPM", INIT_CARBON_PPM, cfg.volatiles.initial_carbon_ppm),
        ("INIT_NITROGEN_PPM", INIT_NITROGEN_PPM, cfg.volatiles.initial_nitrogen_ppm),
        ("INIT_SULFUR_PPM", INIT_SULFUR_PPM, cfg.volatiles.initial_sulfur_ppm),
        ("WATER_AS_REF", WATER_AS_REF, cfg.magma_degassing.water_As),
        ("KH_N2_REF", KH_N2_REF, cfg.volatiles.nitrogen_henry_coeff),
        ("C_NITRIDE_REF", C_NITRIDE_REF, cfg.volatiles.nitrogen_nitride_capacity),
        ("F_MELT_THRESH_CASE", F_MELT_THRESH_CASE, cfg.magma_degassing.F_melt_threshold),
        (
            "DEGAS_DEPTH_FRAC_CASE",
            DEGAS_DEPTH_FRAC_CASE,
            cfg.magma_degassing.degas_depth_fraction,
        ),
        ("T_AMB_CASE", T_AMB_CASE, cfg.disk.t_ambient),
        ("T_EXO_CASE", T_EXO_CASE, cfg.escape.T_exobase),
        ("PHI_PORE_MIN", PHI_PORE_MIN, cfg.poroelasticity.phimin),
        ("ETA_SOLID_CASE", ETA_SOLID_CASE, cfg.materials.etasolidm[1]),
        ("ETA_MIN_CASE", ETA_MIN_CASE, cfg.solver.etamin),
        ("ETA_MAX_CASE", ETA_MAX_CASE, cfg.solver.etamax),
        ("ETA_FLUID_SIL_CASE", ETA_FLUID_SIL_CASE, cfg.melting.eta_fluid_silicate),
    )
    for (name, lit, val) in checks
        isapprox(lit, val; rtol=1.0e-14, atol=0.0) ||
            push!(errors, "Literal $name ($lit) != config value ($val)")
    end
    return errors
end

"""
    check_reference_literals_match_config(cfg=make_volatile_case_config()) -> Bool

Return `true` when all 1-D volatile reference literals match `cfg`.

# Arguments
- `cfg`: `SimulationConfig` compared against 1-D reference constants.

# Returns
- `Bool`: `true` if no literal differs from `cfg`.
"""
function check_reference_literals_match_config(
    cfg::SimulationConfig=make_volatile_case_config()
)::Bool
    return isempty(reference_literal_mismatches(cfg))
end

"""
    hydrous_literal_mismatches(cfg=make_hydrous_venting_config()) -> Vector{String}

Return mismatch messages for any 1-D hydrous venting literal that differs from `cfg` or `Erebus`.

# Arguments
- `cfg`: Hydrous `SimulationConfig` compared against 1-D hydrous constants.

# Returns
- `Vector{String}`: Empty vector on full parity, or human-readable mismatch strings.
"""
function hydrous_literal_mismatches(
    cfg::SimulationConfig=make_hydrous_venting_config()
)::Vector{String}
    errors = String[]
    checks = (
        ("HYD_XW_INIT", HYD_XW_INIT, cfg.materials.XWsolidm_init[1]),
        ("HYD_PHI_INIT", HYD_PHI_INIT, cfg.thermodynamics.phim0),
        ("HYD_PHIMIN", HYD_PHIMIN, cfg.poroelasticity.phimin),
        ("HYD_T_INIT_K", HYD_T_INIT_K, cfg.materials.tkm0[1]),
        ("HYD_ETA_SOLID", HYD_ETA_SOLID, cfg.materials.etasolidm[1]),
        ("HYD_ETAMIN", HYD_ETAMIN, cfg.solver.etamin),
        ("RHO_FLUID_HYD", RHO_FLUID_HYD, cfg.materials.rhofluidm[1]),
        ("MU_FLUID_HYD", MU_FLUID_HYD, cfg.materials.etafluidm[1]),
        ("K_FLUID_HYD", K_FLUID_HYD, cfg.materials.kfluidm[1]),
        ("RHOCP_FLUID_HYD", RHOCP_FLUID_HYD, cfg.materials.rhocpfluidm[1]),
        ("BETA_SOLID_HYD", BETA_SOLID_HYD, cfg.poroelasticity.betasolid),
        ("BETA_FLUID_HYD", BETA_FLUID_HYD, cfg.poroelasticity.betafluid),
        ("HYD_K_ROCK_M2", HYD_K_ROCK_M2, cfg.materials.kphim0[1]),
        ("HYD_K_VENT_M2", HYD_K_VENT_M2, cfg.venting.k_vent),
        ("DELTA_H_HYD", DELTA_H_HYD, cfg.reaction.delta_H),
        ("DELTA_S_HYD", DELTA_S_HYD, cfg.reaction.delta_S),
        ("DT_DEHYD_HYD", DT_DEHYD_HYD, cfg.reaction.dT_dehydration),
        ("DTR_DEHYD_YR", DTR_DEHYD_YR * YEARLENGTH_S, cfg.reaction.dtreaction_dehydration),
        ("TKERRMAX_HYD", TKERRMAX_HYD, cfg.reaction.tkerrmax),
        ("M_D_HYD", M_D_HYD, Erebus.MD),
        ("RHO_W_HYD", RHO_W_HYD, Erebus.ρWˢ),
    )
    for (name, lit, val) in checks
        isapprox(lit, val; rtol=1.0e-14, atol=0.0) ||
            push!(errors, "Hydrous literal $name ($lit) != config value ($val)")
    end
    return errors
end

# -----------------------------------------------------------------------------
# Standalone 0-D / 1-D Constitutive, Partitioning, Degassing, and Escape Solvers
# -----------------------------------------------------------------------------

"""
    nernst_partition_1d(species, T, P, delta_IW, w_S; D_min=1.0e-4, D_max=1.0e5, silicate_nbot=SILICATE_NBOT_REF, alloy_ni_wt=ALLOY_NI_WT_REF, w_C=0.005, w_H2O_wtpct=0.0) -> Float64

Standalone evaluation of the calibrated primary-literature metal-silicate Nernst partition laws
`D_i = C_metal / C_sil_melt` [-] (`:li2016`, `:shi2022`, `:tagawa2021`, `:boujibar2014`) across
temperature, pressure, oxygen fugacity, alloy composition, and silicate melt water content.

# Arguments
- `species`: Volatile element (`:H`, `:C`, `:N`, `:S`).
- `T`: Temperature [K].
- `P`: Pressure [Pa].
- `delta_IW`: Oxygen fugacity offset relative to iron-wustite [log10 units].
- `w_S`: Alloy sulfur mass fraction in `[0, 1]` [-].

# Keyword Arguments
- `D_min`, `D_max`: Numerical partition bounds [-].
- `silicate_nbot`: Silicate melt polymerization index NBO/T `[0, 4]` [-].
- `alloy_ni_wt`: Alloy nickel mass fraction `[0, 0.60]` [-].
- `w_C`: Alloy carbon mass fraction `[0, 0.20]` [-].
- `w_H2O_wtpct`: Silicate melt dissolved water content `[0, 100]` [wt%].

# Returns
- `Float64`: Partition coefficient clamped to `[D_min, D_max]` [-].

# Raises
- `DomainError`: If `T <= 0`, `P < 0`, `w_S` outside `[0, 1]`, or non-finite inputs.
- `ArgumentError`: If `species` is unsupported.
"""
function nernst_partition_1d(
    species::Symbol,
    T::Real,
    P::Real,
    delta_IW::Real,
    w_S::Real;
    D_min::Real=1.0e-4,
    D_max::Real=1.0e5,
    silicate_nbot::Real=SILICATE_NBOT_REF,
    alloy_ni_wt::Real=ALLOY_NI_WT_REF,
    w_C::Real=0.005,
    w_H2O_wtpct::Real=0.0,
)::Float64
    Tv, Pv, dIW, ws = Float64(T), Float64(P), Float64(delta_IW), Float64(w_S)
    dmin, dmax = Float64(D_min), Float64(D_max)
    nbot, wni, wc, wh2o = Float64(silicate_nbot),
    Float64(alloy_ni_wt), Float64(w_C),
    Float64(w_H2O_wtpct)
    (isfinite(Tv) && Tv > 0.0) || throw(DomainError(Tv, "T must be positive and finite"))
    (isfinite(Pv) && Pv >= 0.0) ||
        throw(DomainError(Pv, "P must be non-negative and finite"))
    isfinite(dIW) || throw(DomainError(dIW, "delta_IW must be finite"))
    (isfinite(ws) && 0.0 <= ws <= 1.0) ||
        throw(DomainError(ws, "w_S must be finite and in [0, 1]"))
    (isfinite(dmin) && dmin > 0.0 && isfinite(dmax) && dmax >= dmin) ||
        throw(DomainError((dmin, dmax), "Require 0 < D_min <= D_max"))
    (isfinite(nbot) && 0.0 <= nbot <= 4.0) ||
        throw(DomainError(nbot, "silicate_nbot must be in [0, 4]"))
    (isfinite(wni) && 0.0 <= wni <= 0.60) ||
        throw(DomainError(wni, "alloy_ni_wt must be in [0, 0.60]"))
    (isfinite(wc) && 0.0 <= wc <= 0.20) ||
        throw(DomainError(wc, "w_C must be in [0, 0.20]"))
    (isfinite(wh2o) && 0.0 <= wh2o <= 100.0) ||
        throw(DomainError(wh2o, "w_H2O_wtpct must be in [0, 100]"))

    species in (:H, :C, :N, :S) ||
        throw(ArgumentError("Unsupported species $species; expected :H, :C, :N, or :S"))

    log10_xsi0 = log10(0.45) + 1.30 - 13500.0 / Tv - dIW
    x_si0 = log10_xsi0 > -12.0 ? clamp(10.0^log10_xsi0, 0.0, 0.25) : 0.0
    w_si0 = (x_si0 * M_SI_REF) / (x_si0 * M_SI_REF + (1.0 - x_si0) * M_FE_REF)
    w_s_eff = clamp(ws, 0.0, 0.99)
    budget = max(0.0, 0.99 - w_s_eff)
    sum_oth = wni + wc + w_si0
    sc = (sum_oth > budget && sum_oth > 0.0) ? budget / sum_oth : 1.0
    w_ni_e, w_c_e, w_si_e = wni * sc, wc * sc, w_si0 * sc
    w_fe_e = max(0.01, 1.0 - w_s_eff - w_ni_e - w_c_e - w_si_e)

    n_fe = w_fe_e / M_FE_REF
    n_ni = w_ni_e / M_NI_REF
    n_s = w_s_eff / M_S_REF
    n_c = w_c_e / M_C_REF
    n_si = w_si_e / M_SI_REF
    n_tot = n_fe + n_ni + n_s + n_c + n_si
    x_Fe = n_fe / n_tot
    x_Ni = n_ni / n_tot
    x_S = n_s / n_tot
    x_C = n_c / n_tot
    x_Si = n_si / n_tot
    M_alloy = 1.0 / n_tot
    P_GPa = Pv * 1.0e-9

    X_FeO_mol = clamp((x_Fe / 1.5) * 10.0^(0.5 * clamp(dIW, -20.0, 10.0)), 1.0e-6, 0.45)
    X_FeO_wtpct =
        (100.0 * X_FeO_mol * M_FEO_REF) /
        (X_FeO_mol * M_FEO_REF + (1.0 - X_FeO_mol) * M_SIL_MEAN_REF)

    log10_D = if species === :C
        w_h2o_c = clamp(wh2o, 0.0, 100.0)
        n_h2o = w_h2o_c / (M_H2O_REF * 1000.0)
        n_sil = max(100.0 - w_h2o_c, 1.0e-6) / (M_SIL_MEAN_REF * 1000.0)
        X_H2O = n_h2o / (n_h2o + n_sil)
        log10_ox =
            2920.0 / Tv + 115.0 * P_GPa / Tv - 0.66 * nbot - 0.15 * dIW - 0.17 * X_H2O -
            2.9 * x_Ni + 2.26
        h2o_red =
            X_H2O <= 0.050 ? 26.9 * X_H2O : 26.9 * 0.050 * (1.0 + log(X_H2O / 0.050))
        log10_red = 0.19 * dIW - h2o_red - 2.6 * x_Si + 4.0
        m = min(log10_ox, log10_red)
        log10_d0 =
            m - 0.25 * log10(10.0^(-4.0 * (log10_ox - m)) + 10.0^(-4.0 * (log10_red - m)))
        log10_d0 - (0.0050 / log(10.0)) * (100.0 * w_s_eff)^2
    elseif species === :N
        -0.38 +
        3370.0 / Tv +
        75.0 * P_GPa / Tv +
        0.56 * nbot +
        0.47 * dIW +
        1.97 * log10(max(1.0 - x_S, 1.0e-6)) +
        5.73 * log10(max(1.0 - x_C, 1.0e-6)) +
        3.88 * log10(max(1.0 - x_Ni, 1.0e-6)) +
        5.52 * log10(max(1.0 - x_Si, 1.0e-6))
    elseif species === :H
        0.692 - 4590.0 / Tv + 141.0 * P_GPa / Tv - 0.25 * dIW + log10(M_SIL_MEAN_REF / M_alloy)
    else
        log10_cs = -5.498 + 3.15 * X_FeO_mol
        l_si = log10(max(1.0 - w_si_e, 1.0e-4))
        405.0 / Tv + 136.0 * P_GPa / Tv + log10(X_FeO_wtpct) - log10_cs +
        32.0 * l_si +
        181.0 * l_si^2 +
        305.0 * l_si^3 +
        30.2 * log10(max(1.0 - w_c_e, 1.0e-4)) +
        1.13 * log10(max(1.0 - w_fe_e, 0.03)) +
        10.7 * log10(max(1.0 - w_ni_e, 1.0e-4)) - 3.72
    end
    return clamp(10.0^clamp(log10_D, -30.0, 30.0), dmin, dmax)
end

"""
    equilibrate_nernst_cell_1d(F_fe, F_melt, T, P, delta_IW, phi_fe, sil, met; rho_sil=RHO_SIL_REF, rho_met=RHO_METAL_LIQ) -> NamedTuple

Standalone coupled melt-frame Nernst equilibration of H, C, N, and S on one shell,
taking `sil = (w_H2O_wtpct, C_C, C_N, C_S)` and `met = (C_fe_H, C_fe_C, C_fe_N, C_fe_S)`.

# Arguments
- `F_fe`: Molten metal fraction in `[0, 1]` [-].
- `F_melt`: Molten silicate fraction in `[0, 1]` [-].
- `T`: Shell temperature [K] (`> 0`).
- `P`: Hydrostatic pressure [Pa] (`>= 0`).
- `delta_IW`: Oxygen fugacity offset relative to iron-wustite [log10 units].
- `phi_fe`: Metal volume fraction in `[0, 1]` [-].
- `sil`: Silicate volatile concentrations `(w_H2O_wtpct, C_C_ppm, C_N_ppm, C_S_ppm)`.
- `met`: Metal volatile concentrations `(C_fe_H_ppm, C_fe_C_ppm, C_fe_N_ppm, C_fe_S_ppm)`.
- `rho_sil`: Silicate density [kg/m^3] (`> 0`).
- `rho_met`: Liquid metal density [kg/m^3] (`> 0`).

# Returns
- `NamedTuple`: Equilibrated `(; w_H2O, C_C, C_N, C_S, C_fe_H, C_fe_C, C_fe_N, C_fe_S)`.

# Raises
- `DomainError`: If phase fractions, densities, temperature, pressure, or concentrations violate physical bounds.
"""
function equilibrate_nernst_cell_1d(
    F_fe::Float64,
    F_melt::Float64,
    T::Float64,
    P::Float64,
    delta_IW::Float64,
    phi_fe::Float64,
    sil::NTuple{4,Float64},
    met::NTuple{4,Float64};
    rho_sil::Float64=RHO_SIL_REF,
    rho_met::Float64=RHO_METAL_LIQ,
)
    (isfinite(F_fe) && 0.0 <= F_fe <= 1.0 && isfinite(F_melt) && 0.0 <= F_melt <= 1.0) ||
        throw(DomainError((F_fe, F_melt), "Require F_fe and F_melt in [0, 1]"))
    (isfinite(T) && T > 0.0 && isfinite(P) && P >= 0.0 && isfinite(delta_IW)) ||
        throw(DomainError((T, P, delta_IW), "Require T > 0, P >= 0, and finite delta_IW"))
    (isfinite(phi_fe) && 0.0 <= phi_fe <= 1.0 && rho_sil > 0.0 && rho_met > 0.0) || throw(
        DomainError(
            (phi_fe, rho_sil, rho_met),
            "Require phi_fe in [0, 1] and positive densities",
        ),
    )
    all(x -> isfinite(x) && x >= 0.0, sil) && all(x -> isfinite(x) && x >= 0.0, met) ||
        throw(
            DomainError(
                (sil, met), "Volatile concentrations must be finite and non-negative"
            ),
        )
    w_H2O_wtpct, C_C, C_N, C_S = sil
    C_fe_H, C_fe_C, C_fe_N, C_fe_S = met
    phi_sil = max(1.0 - phi_fe, 0.0)
    if phi_fe <= 1.0e-7 || phi_sil <= 1.0e-7 || F_fe <= 1.0e-7 || F_melt <= 1.0e-7
        return (; w_H2O=w_H2O_wtpct, C_C, C_N, C_S, C_fe_H, C_fe_C, C_fe_N, C_fe_S)
    end
    m_met = phi_fe * rho_met
    m_sil = phi_sil * rho_sil
    F_eff = max(F_melt, 1.0e-4)
    f_H = (2.0 * M_H_REF / M_H2O_REF) * 1.0e4
    c_sil_H0 = w_H2O_wtpct * f_H
    P_GPa = P * 1.0e-9

    function _target_one(
        c_sil::Float64, c_met::Float64, D::Float64, c_sil_max::Float64, c_met_max::Float64
    )
        M_tot = m_sil * c_sil + m_met * c_met
        denom = m_sil * F_eff + m_met * D
        c_sil_melt_eq = M_tot / denom
        c_met_eq = D * c_sil_melt_eq
        M_sil_max = m_sil * F_melt * c_sil_max
        M_met_max = m_met * c_met_max
        if M_tot > M_sil_max + M_met_max || c_met_eq > c_met_max
            c_met_eq = c_met_max
        elseif c_sil_melt_eq > c_sil_max
            c_met_eq = max(0.0, (M_tot - M_sil_max) / m_met)
        end
        return c_met_eq
    end

    w_S_cand = clamp(C_fe_S * 1.0e-6, 0.0, 0.365)
    w_C_cand = clamp(C_fe_C * 1.0e-6, 0.0, 0.20)
    w_H2O_cand = clamp(w_H2O_wtpct / F_eff, 0.0, 100.0)
    met_S_eq, met_H_eq, met_C_eq, met_N_eq = C_fe_S, C_fe_H, C_fe_C, C_fe_N

    for iter in 1:64
        pS, pH, pC, pN = met_S_eq, met_H_eq, met_C_eq, met_N_eq
        damp = iter > 6 ? 0.65 : 1.0

        D_S = nernst_partition_1d(
            :S, T, P, delta_IW, w_S_cand; w_C=w_C_cand, w_H2O_wtpct=w_H2O_cand
        )
        tS = _target_one(C_S, C_fe_S, D_S, 1.0e6, 3.65e5)
        met_S_eq = iter == 1 ? tS : (damp * tS + (1.0 - damp) * pS)
        w_S_cand = clamp(met_S_eq * 1.0e-6, 0.0, 0.365)

        D_H = nernst_partition_1d(
            :H, T, P, delta_IW, w_S_cand; w_C=w_C_cand, w_H2O_wtpct=w_H2O_cand
        )
        tH = _target_one(c_sil_H0, C_fe_H, D_H, 100.0 * f_H, 1.0e4)
        met_H_eq = iter == 1 ? tH : (damp * tH + (1.0 - damp) * pH)
        sil_H_d = max(0.0, (m_sil * c_sil_H0 + m_met * (C_fe_H - met_H_eq)) / m_sil)
        w_H2O_cand = clamp((sil_H_d / f_H) / F_eff, 0.0, 100.0)

        D_C = nernst_partition_1d(
            :C, T, P, delta_IW, w_S_cand; w_C=w_C_cand, w_H2O_wtpct=w_H2O_cand
        )
        log10_xsi0_c = log10(0.45) + 1.30 - 13500.0 / T - delta_IW
        x_si0_c = log10_xsi0_c > -12.0 ? clamp(10.0^log10_xsi0_c, 0.0, 0.25) : 0.0
        w_si0_c = (x_si0_c * M_SI_REF) / (x_si0_c * M_SI_REF + (1.0 - x_si0_c) * M_FE_REF)
        budget_c = max(0.0, 0.99 - clamp(w_S_cand, 0.0, 0.99))
        sum_oth_c = ALLOY_NI_WT_REF + w_C_cand + w_si0_c
        sc_c = (sum_oth_c > budget_c && sum_oth_c > 0.0) ? budget_c / sum_oth_c : 1.0
        w_si_c = w_si0_c * sc_c
        ln_c_cap =
            -33.59 - 2726.0 / T - 38.7 * P_GPa / T +
            7.51 * log(max(100.0 * (1.0 - w_S_cand), 0.1)) +
            0.48 * log(max(100.0 * (1.0 - ALLOY_NI_WT_REF), 0.1)) +
            5.5 * log(max(1.0 - w_si_c, 0.01))
        c_cap = clamp(1.0e4 * exp(ln_c_cap), 500.0, 1.0e5)
        tC = _target_one(C_C, C_fe_C, D_C, 1.0e6, c_cap)
        met_C_eq = iter == 1 ? tC : (damp * tC + (1.0 - damp) * pC)
        w_C_cand = clamp(met_C_eq * 1.0e-6, 0.0, 0.20)

        D_N = nernst_partition_1d(
            :N, T, P, delta_IW, w_S_cand; w_C=w_C_cand, w_H2O_wtpct=w_H2O_cand
        )
        p_n_gpa = max(P_GPa, 1.0e-3)
        t_cel = clamp(T - 273.15, 600.0, 5000.0)
        n_cap_wt =
            (1.23 * p_n_gpa^0.88 + exp(1120.0 / t_cel - 2.2)) *
            max(1.0 - w_S_cand, 0.01)^1.5
        n_cap = clamp(1.0e4 * n_cap_wt, 500.0, 2.0e5)
        tN = _target_one(C_N, C_fe_N, D_N, 1.0e6, n_cap)
        met_N_eq = iter == 1 ? tN : (damp * tN + (1.0 - damp) * pN)

        if iter > 1
            eS = abs(met_S_eq - pS) / max(abs(met_S_eq), 1.0e-6)
            eH = abs(met_H_eq - pH) / max(abs(met_H_eq), 1.0e-6)
            eC = abs(met_C_eq - pC) / max(abs(met_C_eq), 1.0e-6)
            eN = abs(met_N_eq - pN) / max(abs(met_N_eq), 1.0e-6)
            max(eS, eH, eC, eN) < 1.0e-14 && break
        end
    end

    _step_mirrored(cs0, cm0, cmeq) =
        (max(0.0, cs0 - (cmeq - cm0) * (m_met / m_sil)), max(0.0, cmeq))
    n_sil_C, n_met_C = _step_mirrored(C_C, C_fe_C, met_C_eq)
    n_sil_N, n_met_N = _step_mirrored(C_N, C_fe_N, met_N_eq)
    n_sil_S, n_met_S = _step_mirrored(C_S, C_fe_S, met_S_eq)
    n_sil_H, n_met_H = _step_mirrored(c_sil_H0, C_fe_H, met_H_eq)
    return (;
        w_H2O=n_sil_H / f_H,
        C_C=n_sil_C,
        C_N=n_sil_N,
        C_S=n_sil_S,
        C_fe_H=n_met_H,
        C_fe_C=n_met_C,
        C_fe_N=n_met_N,
        C_fe_S=n_met_S,
    )
end

"""
    iw_buffer_1d(T) -> Float64

Iron-wustite buffer at 1 bar, from the coefficients of Hirschmann (2021, Table 1, fcc and
bcc iron) with their terms in pressure.

# Parameters
- `T::Real`: Temperature [K].

# Returns
- `Float64`: log10 of the oxygen fugacity [bar].

# Raises
- `DomainError`: If `T` is not positive and finite.
"""
function iw_buffer_1d(T::Real)::Float64
    (isfinite(T) && T > 0.0) || throw(DomainError(T, "T must be positive and finite"))
    P = 1.0e-4  # 1 bar in GPa
    a = 6.844864 + 1.175691e-1 * P + 1.143873e-3 * P^2
    b = 5.791364e-4 - 2.891434e-4 * P - 2.737171e-7 * P^2
    c = -7.971469e-5 + 3.198005e-5 * P + 1.059554e-10 * P^3 + 2.014461e-7 * sqrt(P)
    d = -2.769002e4 + 5.285977e2 * P - 2.919275 * P^2
    return a + b * T + c * T * log(T) + d / T
end

"""
    solve_mo_degassing_1d(M_melt, mH, mC, mN, mS, R_p, g, T_mo, delta_IW; graphite_saturation=true, water_As=WATER_AS_REF, M_tot_O=0.0) -> NamedTuple

Standalone damped Newton-Raphson solver for C-H-O-N-S magma-ocean volatile solubility,
gas-phase chemical equilibrium across 10 species, and NIST-JANAF graphite saturation.

# Arguments
- `M_melt`: Molten silicate mass in the degassing zone [kg] (`>= 0`).
- `mH`, `mC`, `mN`, `mS`: Total elemental inventories in melt + atmosphere [kg] (`>= 0`).
- `R_p`: Planetesimal radius [m] (`> 0`).
- `g`: Surface gravitational acceleration [m/s^2] (`> 0`).
- `T_mo`: Magma-ocean temperature [K] (`> 0`).
- `delta_IW`: Oxygen fugacity offset relative to iron-wustite [log10 units].
- `graphite_saturation`: Whether to cap `P_CO2` at NIST-JANAF CCO saturation (`Bool`).
- `water_As`: Burnham-Dixon water solubility prefactor [-].
- `M_tot_O`: Reference initial oxygen inventory [kg] (`>= 0`) for `dO_buffer` accounting.

# Returns
- `NamedTuple`: Converged surface pressures, dissolved melt masses, atmospheric species,
  precipitated graphite mass `M_graphite`, and rock oxygen exchange `dO_buffer`.

# Raises
- `DomainError`: If any mass is negative or `R_p`, `g`, or `T_mo` is non-positive.
"""
function solve_mo_degassing_1d(
    M_melt::Real,
    mH::Real,
    mC::Real,
    mN::Real,
    mS::Real,
    R_p::Real,
    g::Real,
    T_mo::Real,
    delta_IW::Real;
    graphite_saturation::Bool=true,
    water_As::Real=WATER_AS_REF,
    M_tot_O::Real=0.0,
)
    Mm = Float64(M_melt)
    mh, mc, mn, ms, mo = Float64(mH),
    Float64(mC), Float64(mN), Float64(mS),
    Float64(M_tot_O)
    Rp, grav, T, dIW = Float64(R_p), Float64(g), Float64(T_mo), Float64(delta_IW)
    for v in (Mm, mh, mc, mn, ms, mo)
        (isfinite(v) && v >= 0.0) ||
            throw(DomainError(v, "Mass inventories must be finite and non-negative"))
    end
    (isfinite(Rp) && Rp > 0.0 && isfinite(grav) && grav > 0.0 && isfinite(T) && T > 0.0) ||
        throw(DomainError((Rp, grav, T), "Require positive finite R_p, g, and T_mo"))
    (isfinite(dIW) && abs(dIW) <= 50.0) ||
        throw(DomainError(dIW, "delta_IW must be finite and in [-50, 50]"))

    zero_d = Dict{Symbol,Float64}(sp => 0.0 for sp in SPECIES_ORDER)
    tot_vol = mh + mc + mn + ms
    if tot_vol == 0.0
        return (;
            P_surf=0.0,
            p_i=zero_d,
            M_atm_i=copy(zero_d),
            M_atm_tot=0.0,
            M_atm_H=0.0,
            M_atm_C=0.0,
            M_atm_N=0.0,
            M_atm_S=0.0,
            M_atm_O=0.0,
            M_melt_H=0.0,
            M_melt_C=0.0,
            M_melt_N=0.0,
            M_melt_S=0.0,
            M_melt_O=0.0,
            M_graphite=0.0,
            dO_buffer=(-mo),
        )
    end

    col_coeff = (4.0 * pi * Rp^2) / grav
    log10_fO2 = iw_buffer_1d(T) + dIW
    # Evaluate the NIST-JANAF fits independently of the gas solver.
    T_fit = clamp(T, 300.0, 2400.0)
    x = T_fit / 1000.0
    lnx = log(x)
    logK_H2O = 12563.6175 / T_fit - 2.5000042 - 0.3504190 * lnx
    logK_CO2 = 14879.3828 / T_fit - 4.6558772 + 0.1376443 * lnx
    logK_SO2 = 18900.4354 / T_fit - 3.8150712 + 0.0040938 * lnx
    logK_CH4 = 10127.6265 / T_fit - 12.4391601 - 2.5803310 * lnx + 0.9044351 * x
    logK_NH3 = 2411.1774 / T_fit - 5.6311912 - 0.3820360 * lnx
    logK_H2S = 4424.0347 / T_fit - 2.2753772 - 0.2339011 * lnx
    r_H = 10.0^clamp(logK_H2O + 0.5 * log10_fO2, -100.0, 100.0)
    r_CO2 = 10.0^clamp(logK_CO2 + 0.5 * log10_fO2, -100.0, 100.0)
    r_SO2 = 10.0^clamp(logK_SO2 + log10_fO2, -100.0, 100.0)
    f_CO2_max_Pa =
        Erebus.compute_graphite_saturation_fugacity(T, log10_fO2).f_CO2_max_bar * 1.0e5

    function _eval_state(u::Vector{Float64})
        p_H2O = mh > 0.0 ? exp(clamp(u[1], -80.0, 60.0)) : 0.0
        p_CO2_raw = mc > 0.0 ? exp(clamp(u[2], -80.0, 60.0)) : 0.0
        p_N2 = mn > 0.0 ? exp(clamp(u[3], -80.0, 60.0)) : 0.0
        p_SO2 = ms > 0.0 ? exp(clamp(u[4], -80.0, 60.0)) : 0.0

        p_H2 = p_H2O / r_H
        p_CO2 = graphite_saturation && mc > 0.0 ? min(p_CO2_raw, f_CO2_max_Pa) : p_CO2_raw
        p_CO = p_CO2 / r_CO2

        p_H2_bar = p_H2 * 1.0e-5
        p_CH4 = 0.0
        if p_H2 > 0.0 && p_CO > 0.0
            l_pH2 = log10(max(p_H2_bar, 1.0e-30))
            r_CH4 =
                10.0^clamp(logK_CH4 + 2.0 * l_pH2 - log10(max(r_H, 1.0e-30)), -100.0, 100.0)
            p_CH4 = r_CH4 * p_CO
        end

        p_N2_bar = p_N2 * 1.0e-5
        p_NH3 = 0.0
        if p_H2 > 0.0 && p_N2 > 0.0
            l_pH2 = log10(max(p_H2_bar, 1.0e-30))
            r_NH3 = 10.0^clamp(logK_NH3 + 1.5 * l_pH2, -100.0, 100.0)
            p_NH3 = r_NH3 * sqrt(max(p_N2_bar, 0.0)) * 1.0e5
        end

        p_SO2_bar = p_SO2 * 1.0e-5
        p_S2 = 0.0
        p_H2S = 0.0
        if p_SO2 > 0.0
            sqrt_pS2_bar = p_SO2_bar / max(r_SO2, 1.0e-30)
            p_S2 = (sqrt_pS2_bar^2) * 1.0e5
            if p_H2 > 0.0
                l_pH2 = log10(max(p_H2_bar, 1.0e-30))
                r_H2S = 10.0^clamp(logK_H2S + l_pH2, -100.0, 100.0)
                p_H2S = r_H2S * sqrt_pS2_bar * 1.0e5
            end
        end

        p_i = Dict{Symbol,Float64}(
            :H2 => p_H2,
            :H2O => p_H2O,
            :CO => p_CO,
            :CO2 => p_CO2,
            :CH4 => p_CH4,
            :N2 => p_N2,
            :NH3 => p_NH3,
            :H2S => p_H2S,
            :S2 => p_S2,
            :SO2 => p_SO2,
        )
        P_surf = sum(values(p_i))
        mu_bar = if P_surf > 0.0
            sum(p_i[k] * SPECIES_AMU_REF[k] for k in SPECIES_ORDER) / P_surf
        else
            1.0
        end
        M_atm_i = Dict{Symbol,Float64}(
            k => (P_surf > 0.0 ? col_coeff * p_i[k] * (SPECIES_AMU_REF[k] / mu_bar) : 0.0)
            for k in SPECIES_ORDER
        )
        M_atm_H = (
            M_atm_i[:H2] +
            M_atm_i[:H2O] * (2.0 * M_H_REF / M_H2O_REF) +
            M_atm_i[:CH4] * (4.0 * M_H_REF / M_CH4_REF) +
            M_atm_i[:NH3] * (3.0 * M_H_REF / M_NH3_REF) +
            M_atm_i[:H2S] * (2.0 * M_H_REF / M_H2S_REF)
        )
        M_atm_C = (
            M_atm_i[:CO] * (M_C_REF / M_CO_REF) +
            M_atm_i[:CO2] * (M_C_REF / M_CO2_REF) +
            M_atm_i[:CH4] * (M_C_REF / M_CH4_REF)
        )
        M_atm_N = M_atm_i[:N2] + M_atm_i[:NH3] * (M_N_REF / M_NH3_REF)
        M_atm_S = (
            M_atm_i[:S2] +
            M_atm_i[:SO2] * (M_S_REF / M_SO2_REF) +
            M_atm_i[:H2S] * (M_S_REF / M_H2S_REF)
        )
        M_atm_O = (
            M_atm_i[:H2O] * (M_O_REF / M_H2O_REF) +
            M_atm_i[:CO] * (M_O_REF / M_CO_REF) +
            M_atm_i[:CO2] * (2.0 * M_O_REF / M_CO2_REF) +
            M_atm_i[:SO2] * (2.0 * M_O_REF / M_SO2_REF)
        )

        w_H2O = p_H2O > 0.0 ? (Float64(water_As) * sqrt(p_H2O * 1.0e-6)) * 0.01 : 0.0
        w_H2 = if p_H2 > 0.0
            10.0^(1.10083602 + 0.52413928 * log10(p_H2 * 1.0e-5)) * 1.0e-6
        else
            0.0
        end
        M_melt_H = Mm * (w_H2O * (2.0 * M_H_REF / M_H2O_REF) + w_H2)

        # Carbon dissolved as CO, in ppm of carbon
        c_ppm = if p_CO > 0.0
            10.0^(-0.738 + 0.876 * log10(p_CO * 1.0e-5) - 5.44e-5 * (P_surf * 1.0e-5))
        else
            0.0
        end
        ch4_ppm =
            p_CH4 > 0.0 ? (p_CH4 * 1.0e-9) * exp(4.93 - 1.93 * (P_surf * 1.0e-9)) : 0.0
        co2_ppm = if p_CO2 > 0.0
            p_b = p_CO2 * 1.0e-5
            x_d = 3.8e-7 * p_b * exp(-23.0 * (p_b - 1.0) / (83.15 * T))
            1.0e4 * (4400.0 * x_d) / max(36.6 - 44.0 * x_d, 1.0e-12)
        else
            0.0
        end
        w_C =
            (c_ppm + ch4_ppm * (M_C_REF / M_CH4_REF) + co2_ppm * (M_C_REF / M_CO2_REF)) *
            1.0e-6
        M_melt_C = Mm * w_C
        M_melt_O =
            Mm * (
                w_H2O * (M_O_REF / M_H2O_REF) +
                (c_ppm * 1.0e-6) * (M_O_REF / M_C_REF) +
                (co2_ppm * 1.0e-6) * (2.0 * M_O_REF / M_CO2_REF)
            )

        f_N2_b = p_N2 * 1.0e-5
        w_N = if p_N2 > 0.0
            (
                KH_N2_REF * f_N2_b +
                (C_NITRIDE_REF * 1.0e4) * sqrt(f_N2_b) * (10.0^(-0.75 * dIW))
            ) * 1.0e-6
        else
            0.0
        end
        M_melt_N = Mm * w_N

        p_S2_b = p_S2 * 1.0e-5
        w_S_melt = if p_S2_b >= 1.0e-20
            10.0^((0.225 - 8045.7465 / T) - 0.5 * (log10_fO2 - log10(p_S2_b))) * 0.01
        else
            0.0
        end
        M_melt_S = Mm * w_S_melt

        is_gr = false
        M_gr = 0.0
        if graphite_saturation &&
            mc > 0.0 &&
            (p_CO2_raw >= f_CO2_max_Pa * 0.999999) &&
            ((M_melt_C + M_atm_C) < mc)
            is_gr = true
            M_gr = max(0.0, mc - (M_melt_C + M_atm_C))
        end

        R_H = mh > 0.0 ? (M_melt_H + M_atm_H) - mh : 0.0
        R_C = if is_gr
            mc * (u[2] - log(max(f_CO2_max_Pa, 1.0e-30)))
        else
            mc > 0.0 ? (M_melt_C + M_atm_C + M_gr) - mc : 0.0
        end
        R_N = mn > 0.0 ? (M_melt_N + M_atm_N) - mn : 0.0
        R_S = ms > 0.0 ? (M_melt_S + M_atm_S) - ms : 0.0
        return (;
            P_surf,
            p_i,
            M_atm_i,
            M_atm_tot=col_coeff * P_surf,
            M_atm_H,
            M_atm_C,
            M_atm_N,
            M_atm_S,
            M_atm_O,
            M_melt_H,
            M_melt_C,
            M_melt_N,
            M_melt_S,
            M_melt_O,
            M_graphite=M_gr,
            R=SVector{4,Float64}(R_H, R_C, R_N, R_S),
        )
    end

    p_max = tot_vol / col_coeff
    p_h2o_0 = mh > 0.0 ? max(1.0e-5, (mh / tot_vol) * p_max * (r_H / (1.0 + r_H))) : 1.0e-20
    p_co2_0 =
        mc > 0.0 ? max(1.0e-5, (mc / tot_vol) * p_max * (r_CO2 / (1.0 + r_CO2))) : 1.0e-20
    if graphite_saturation && p_co2_0 > f_CO2_max_Pa
        p_co2_0 = f_CO2_max_Pa
    end
    p_n2_0 = mn > 0.0 ? max(1.0e-5, (mn / tot_vol) * p_max) : 1.0e-20
    p_so2_0 =
        ms > 0.0 ? max(1.0e-5, (ms / tot_vol) * p_max * (r_SO2 / (1.0 + r_SO2))) : 1.0e-20
    u = [log(p_h2o_0), log(p_co2_0), log(p_n2_0), log(p_so2_0)]
    act = [mh > 0.0, mc > 0.0, mn > 0.0, ms > 0.0]
    tols = [
        1.0e-10 * mh + 1.0e-12 * tot_vol,
        1.0e-10 * mc + 1.0e-12 * tot_vol,
        1.0e-10 * mn + 1.0e-12 * tot_vol,
        1.0e-10 * ms + 1.0e-12 * tot_vol,
    ]

    st = _eval_state(u)
    for _ in 1:120
        all(abs(st.R[k]) <= tols[k] || !act[k] for k in 1:4) && break
        idx = findall(act)
        na = length(idx)
        J = zeros(na, na)
        r0 = [st.R[i] for i in idx]
        eps_fd = 1.0e-6
        for (c, j) in enumerate(idx)
            up = copy(u)
            up[j] += eps_fd
            sp = _eval_state(up)
            for (r, i) in enumerate(idx)
                J[r, c] = (sp.R[i] - r0[r]) / eps_fd
            end
            if abs(J[c, c]) < 1.0e-30
                J[c, c] = 1.0e-12
            end
        end
        du_sub = -(J \ r0)
        du_max = maximum(abs, du_sub)
        if du_max > 3.0
            du_sub .*= (3.0 / du_max)
        end
        nrm0 = sum((r0[k] / tols[idx[k]])^2 for k in 1:na)
        alpha = 1.0
        accepted = false
        while alpha >= 1.0e-4
            ut = copy(u)
            for (c, j) in enumerate(idx)
                ut[j] = clamp(u[j] + alpha * du_sub[c], -80.0, 60.0)
            end
            st_try = _eval_state(ut)
            nrm_t = sum((st_try.R[idx[k]] / tols[idx[k]])^2 for k in 1:na)
            if nrm_t < nrm0
                u = ut
                st = st_try
                accepted = true
                break
            end
            alpha *= 0.5
        end
        if !accepted
            for (c, j) in enumerate(idx)
                u[j] = clamp(u[j] + 0.05 * du_sub[c], -80.0, 60.0)
            end
            st = _eval_state(u)
        end
    end
    dO_buf = (st.M_atm_O + st.M_melt_O) - mo
    return (;
        P_surf=st.P_surf,
        p_i=st.p_i,
        M_atm_i=st.M_atm_i,
        M_atm_tot=st.M_atm_tot,
        M_atm_H=st.M_atm_H,
        M_atm_C=st.M_atm_C,
        M_atm_N=st.M_atm_N,
        M_atm_S=st.M_atm_S,
        M_atm_O=st.M_atm_O,
        M_melt_H=st.M_melt_H,
        M_melt_C=st.M_melt_C,
        M_melt_N=st.M_melt_N,
        M_melt_S=st.M_melt_S,
        M_melt_O=st.M_melt_O,
        M_graphite=st.M_graphite,
        dO_buffer=dO_buf,
    )
end

"""
    binary_diffusion_1d(s1, s2, T_K) -> Float64

Standalone binary diffusion parameter `b_ij(T)` [m^-1 s^-1] from Marrero & Mason (1972)
and Zahnle & Kasting (1986, 2023).

# Arguments
- `s1`: First gas species symbol in `SPECIES_ORDER`.
- `s2`: Second gas species symbol in `SPECIES_ORDER`.
- `T_K`: Gas temperature [K] (`> 0`).

# Returns
- `Float64`: Binary collision diffusion parameter [m^-1 s^-1] (`Inf` when `s1 === s2`).

# Raises
- `DomainError`: If `T_K <= 0` or non-finite.
- `ArgumentError`: If `s1` or `s2` is unknown.
"""
function binary_diffusion_1d(s1::Symbol, s2::Symbol, T_K::Float64)::Float64
    (isfinite(T_K) && T_K > 0.0) ||
        throw(DomainError(T_K, "T_K must be positive and finite"))
    (haskey(SPECIES_AMU_REF, s1) && haskey(SPECIES_AMU_REF, s2)) ||
        throw(ArgumentError("Unsupported species pair ($s1, $s2)"))
    s1 === s2 && return Inf
    b1000 = if haskey(MOL_B1000_REF, (s1, s2))
        MOL_B1000_REF[(s1, s2)]
    elseif haskey(MOL_B1000_REF, (s2, s1))
        MOL_B1000_REF[(s2, s1)]
    else
        m1, m2 = SPECIES_AMU_REF[s1], SPECIES_AMU_REF[s2]
        d1, d2 = SPECIES_DIAM_PM_REF[s1], SPECIES_DIAM_PM_REF[s2]
        rm_t = 1.0 / m1 + 1.0 / m2
        rm_a = 1.0 / SPECIES_AMU_REF[:H2] + 1.0 / SPECIES_AMU_REF[:CO2]
        ds_t = d1 + d2
        ds_a = SPECIES_DIAM_PM_REF[:H2] + SPECIES_DIAM_PM_REF[:CO2]
        4.09e21 * sqrt(rm_t / rm_a) * (ds_a / ds_t)^2
    end
    return b1000 * (T_K / 1000.0)^0.75
end

"""
    exobase_step_1d(M_prev, M_dot_vent, dt_s, M_p, R_p, T_exo, m_sp; gamma=1.4) -> Tuple{Float64,Float64}

Standalone analytical integration of `dM/dt = M_dot_vent - k_esc * min(M, M_exo_col)` over `dt_s`.

# Arguments
- `M_prev`: Initial atmospheric mass [kg] (`>= 0`).
- `M_dot_vent`: Constant venting mass source rate [kg/s] (`>= 0`).
- `dt_s`: Step duration [s] (`> 0`).
- `M_p`: Planetary mass [kg] (`> 0`).
- `R_p`: Exobase radius [m] (`> 0`).
- `T_exo`: Exobase temperature [K] (`> 0`).
- `m_sp`: Particle molecular mass [kg] (`> 0`).
- `gamma`: Adiabatic index (`> 1`).

# Returns
- `Tuple{Float64,Float64}`: `(M_atm_next, dM_escaped)` in [kg].

# Raises
- `DomainError`: If any mass, rate, duration, radius, or temperature input violates physical bounds.
"""
function exobase_step_1d(
    M_prev::Float64,
    M_dot_vent::Float64,
    dt_s::Float64,
    M_p::Float64,
    R_p::Float64,
    T_exo::Float64,
    m_sp::Float64;
    gamma::Float64=1.4,
)::Tuple{Float64,Float64}
    (isfinite(M_prev) && M_prev >= 0.0 && isfinite(M_dot_vent) && M_dot_vent >= 0.0) ||
        throw(
            DomainError((M_prev, M_dot_vent), "Require non-negative M_prev and M_dot_vent")
        )
    (
        isfinite(dt_s) &&
        dt_s > 0.0 &&
        isfinite(M_p) &&
        M_p > 0.0 &&
        isfinite(R_p) &&
        R_p > 0.0
    ) || throw(DomainError((dt_s, M_p, R_p), "Require positive dt_s, M_p, and R_p"))
    (
        isfinite(T_exo) &&
        T_exo > 0.0 &&
        isfinite(m_sp) &&
        m_sp > 0.0 &&
        isfinite(gamma) &&
        gamma > 1.0
    ) || throw(
        DomainError((T_exo, m_sp, gamma), "Require positive T_exo, m_sp, and gamma > 1")
    )
    lam = (G_GRAV_REF * M_p * m_sp) / (K_BOLTZ_REF * T_exo * R_p)
    v_th = sqrt(2.0 * K_BOLTZ_REF * T_exo / m_sp)
    g = G_GRAV_REF * M_p / R_p^2
    H = (K_BOLTZ_REF * T_exo) / (m_sp * g)
    k_esc = if lam > 100.0
        0.0
    elseif lam < 2.0
        c_s = sqrt(gamma * K_BOLTZ_REF * T_exo / m_sp)
        k_h = c_s / R_p
        k_j = (v_th / (2.0 * sqrt(pi) * H)) * (1.0 + lam) * exp(-lam)
        w = CFV._hermite01(lam, 1.0, 2.0)
        (1.0 - w) * k_h + w * k_j
    else
        (v_th / (2.0 * sqrt(pi) * H)) * (1.0 + lam) * exp(-lam)
    end
    M_exo = (4.0 * pi * R_p^2 * m_sp) / SIGMA_COLL_REF
    tot = M_prev + M_dot_vent * dt_s
    k_esc <= 0.0 && return (tot, 0.0)

    thin_step(m0::Float64, h::Float64) = begin
        x = k_esc * h
        x < 1.0e-6 && return m0 * exp(-x) + M_dot_vent * h * (1.0 - 0.5 * x + x^2 / 6.0)
        x > 40.0 && return M_dot_vent / k_esc
        return m0 * exp(-x) + (M_dot_vent / k_esc) * (1.0 - exp(-x))
    end

    if M_prev <= M_exo
        m_th = thin_step(M_prev, dt_s)
        if m_th <= M_exo
            mn = max(0.0, m_th)
            return (mn, max(0.0, tot - mn))
        end
        m_eq = M_dot_vent / k_esc
        t_c = clamp(log((m_eq - M_prev) / max(1.0e-300, m_eq - M_exo)) / k_esc, 0.0, dt_s)
        mn = max(0.0, M_exo + (M_dot_vent - k_esc * M_exo) * (dt_s - t_c))
        return (mn, max(0.0, tot - mn))
    end
    loss_thk = k_esc * M_exo
    net = M_dot_vent - loss_thk
    if net >= 0.0
        esc = min(tot, loss_thk * dt_s)
        return (max(0.0, tot - esc), esc)
    end
    t_c = (M_prev - M_exo) / (-net)
    if t_c >= dt_s
        esc = min(tot, loss_thk * dt_s)
        return (max(0.0, tot - esc), esc)
    end
    mn = max(0.0, thin_step(M_exo, dt_s - t_c))
    return (mn, max(0.0, tot - mn))
end

"""
    multispecies_crossover_1d(phi, X, m, T, g0, b) -> Vector{Float64}

Standalone convex active-set multispecies hydrodynamic escape solver (Attia & Lichtenberg 2026).

# Arguments
- `phi`: Total escaping mass flux [kg m^-2 s^-1] (`>= 0`).
- `X`: Species mole fractions (`length >= 1`, non-negative, positive sum) [-].
- `m`: Particle molecular masses [kg] (`> 0`).
- `T`: Exobase temperature [K] (`> 0`).
- `g0`: Exobase gravitational acceleration [m/s^2] (`> 0`).
- `b`: Symmetric `N x N` binary diffusion matrix [m^-1 s^-1].

# Returns
- `Vector{Float64}`: Escaping particle number fluxes `Phi_i` [m^-2 s^-1].

# Raises
- `DomainError`: If `phi < 0`, `T <= 0`, `g0 <= 0`, or vector dimensions/positivity fail.
"""
function multispecies_crossover_1d(
    phi::Float64,
    X::Vector{Float64},
    m::Vector{Float64},
    T::Float64,
    g0::Float64,
    b::Matrix{Float64},
)::Vector{Float64}
    N = length(X)
    (N >= 1 && length(m) == N && size(b) == (N, N)) ||
        throw(DomainError((N, length(m), size(b)), "Inconsistent crossover array sizes"))
    (isfinite(phi) && phi >= 0.0 && isfinite(T) && T > 0.0 && isfinite(g0) && g0 > 0.0) ||
        throw(DomainError((phi, T, g0), "Require phi >= 0, T > 0, and g0 > 0"))
    (
        all(x -> isfinite(x) && x >= 0.0, X) &&
        sum(X) > 0.0 &&
        all(x -> isfinite(x) && x > 0.0, m)
    ) || throw(DomainError((X, m), "Require non-negative X with positive sum and m > 0"))
    phi <= 0.0 && return zeros(Float64, N)
    kT = K_BOLTZ_REF * T
    active = Set(1:N)
    wscale = phi / minimum(m)

    function _solve_set(act_set::Set{Int})
        A = sort(collect(act_set))
        R = [k for k in 1:N if k ∉ act_set]
        nA = length(A)
        if nA == 1
            j = A[1]
            w = zeros(Float64, N)
            w[j] = phi / (m[j] * X[j])
            r_sum = isempty(R) ? 0.0 : sum(X[k] / b[j, k] for k in R)
            return w, m[j] * g0 / kT + w[j] * r_sum
        end
        M = zeros(Float64, nA + 1, nA + 1)
        rhs = zeros(Float64, nA + 1)
        for (row, j) in enumerate(A)
            diag = 0.0
            for (col, i) in enumerate(A)
                if i != j
                    term = X[i] / b[i, j]
                    M[row, col] += term
                    diag += term
                end
            end
            for k in R
                diag += X[k] / b[j, k]
            end
            M[row, row] -= diag
            M[row, nA + 1] = 1.0
            rhs[row] = m[j] * g0 / kT
        end
        for (col, j) in enumerate(A)
            M[nA + 1, col] = m[j] * X[j]
        end
        rhs[nA + 1] = phi
        sol = M \ rhs
        w = zeros(Float64, N)
        for (col, j) in enumerate(A)
            w[j] = sol[col]
        end
        return w, sol[nA + 1]
    end

    for _ in 1:(4 * N + 8)
        w, C = _solve_set(active)
        neg = Set(j for j in active if w[j] < -1.0e-12 * wscale)
        if !isempty(neg)
            setdiff!(active, neg)
            continue
        end
        viol = 0
        worst = 0.0
        for k in 1:N
            k in active && continue
            rk = sum(X[i] * w[i] / b[i, k] for i in active) - (m[k] * g0 / kT - C)
            if rk > 1.0e-12 * abs(m[k] * g0 / kT) && rk > worst
                viol = k
                worst = rk
            end
        end
        if viol == 0
            return [k in active ? X[k] * max(w[k], 0.0) : 0.0 for k in 1:N]
        end
        push!(active, viol)
    end
    w_f, _ = _solve_set(active)
    return [k in active ? X[k] * max(w_f[k], 0.0) : 0.0 for k in 1:N]
end

"""
    step_atmosphere_escape_1d!(M_atm, M_escaped, dt_s, M_p, R_p, T_exo; crossover_active=true) -> Nothing

Advance 10-species atmospheric and escaped masses [kg] over `dt_s` [s] in 1-D.

# Arguments
- `M_atm`: Mutable atmospheric species mass dictionary [kg].
- `M_escaped`: Mutable cumulative escaped species mass dictionary [kg].
- `dt_s`: Timestep duration [s] (`> 0`).
- `M_p`: Planetary mass [kg] (`> 0`).
- `R_p`: Planetary and exobase radius [m] (`> 0`).
- `T_exo`: Exobase temperature [K] (`> 0`).
- `crossover_active`: Enable multispecies hydrodynamic drag when `true`.

# Returns
- `Nothing`: Updates `M_atm` and `M_escaped` in place.

# Raises
- `DomainError`: If `dt_s <= 0`, `M_p <= 0`, `R_p <= 0`, or `T_exo <= 0`.
"""
function step_atmosphere_escape_1d!(
    M_atm::Dict{Symbol,Float64},
    M_escaped::Dict{Symbol,Float64},
    dt_s::Float64,
    M_p::Float64,
    R_p::Float64,
    T_exo::Float64;
    crossover_active::Bool=true,
)::Nothing
    (
        isfinite(dt_s) &&
        dt_s > 0.0 &&
        isfinite(M_p) &&
        M_p > 0.0 &&
        isfinite(R_p) &&
        R_p > 0.0 &&
        isfinite(T_exo) &&
        T_exo > 0.0
    ) || throw(
        DomainError((dt_s, M_p, R_p, T_exo), "Require positive dt_s, M_p, R_p, and T_exo"),
    )
    present = Symbol[sp for sp in SPECIES_ORDER if get(M_atm, sp, 0.0) > 0.0]
    isempty(present) && return nothing
    m_vec = [SPECIES_MOLAR_KG[sp] / N_AVOGADRO_REF for sp in present]
    min_i = argmin(m_vec)
    car_sp = present[min_i]
    m_car = m_vec[min_i]
    M_car = M_atm[car_sp]
    _, dM_car = exobase_step_1d(M_car, 0.0, dt_s, M_p, R_p, T_exo, m_car)
    area = 4.0 * pi * R_p^2
    phi_base = (dM_car / dt_s) / area
    phi_base <= 0.0 && return nothing

    if !crossover_active || length(present) == 1
        dm = min(M_car, phi_base * area * dt_s)
        M_atm[car_sp] = max(0.0, M_car - dm)
        M_escaped[car_sp] = get(M_escaped, car_sp, 0.0) + dm
        return nothing
    end

    tot_mol = sum(M_atm[sp] / m_vec[idx] for (idx, sp) in enumerate(present))
    X_vec = [(M_atm[sp] / m_vec[idx]) / tot_mol for (idx, sp) in enumerate(present)]
    np = length(present)
    b_mat = fill(Inf, np, np)
    for j in 1:np, i in (j + 1):np
        bij = binary_diffusion_1d(present[i], present[j], T_exo)
        b_mat[i, j] = bij
        b_mat[j, i] = bij
    end
    g_exo = G_GRAV_REF * M_p / R_p^2
    Phi_vec = multispecies_crossover_1d(phi_base, X_vec, m_vec, T_exo, g_exo, b_mat)
    for (idx, sp) in enumerate(present)
        dm = min(M_atm[sp], Phi_vec[idx] * m_vec[idx] * area * dt_s)
        M_atm[sp] = max(0.0, M_atm[sp] - dm)
        M_escaped[sp] = get(M_escaped, sp, 0.0) + dm
    end
    return nothing
end

"""
    evaluate_zero_d_benchmarks() -> NamedTuple

Verify 0-D Nernst batch equilibrium, C-H-O-N-S magma-ocean equilibrium with NIST-JANAF
graphite saturation, analytical Jeans exponential decay, and crossover threshold parity
directly on `Erebus` routines.

# Returns
- `NamedTuple`: Relative errors, analytical reference values, and `Erebus` outputs across all 0-D checks.
"""
function evaluate_zero_d_benchmarks()
    # 1. Nernst batch equilibrium parity and direct Erebus partition-law checks across H, C, N, S
    cfg_mp = MetalPartitionConfig(;
        active=true, equilibration_rate=1.0, dynamic_sulfur_density=false
    )
    xfe_b = [0.20]
    xfem = [0.20]
    xh2o = [0.80]
    xc = [1800.0]
    xn = [90.0]
    xs = [3000.0]
    xfeh = [10.0]
    xfec = [50.0]
    xfen = [5.0]
    xfes = [400.0]
    eq1d = equilibrate_nernst_cell_1d(
        1.0,
        0.75,
        1750.0,
        2.0e7,
        -2.0,
        0.20,
        (0.80, 1800.0, 90.0, 3000.0),
        (10.0, 50.0, 5.0, 400.0),
    )
    Erebus.equilibrate_metal_silicate_volatiles!(
        1,
        1.0,
        0.75,
        1750.0,
        2.0e7,
        -2.0,
        xfe_b,
        xfem,
        xh2o,
        xc,
        xn,
        xs,
        xfeh,
        xfec,
        xfen,
        xfes,
        cfg_mp;
        rho_silicate=RHO_SIL_REF,
        rho_metal=RHO_METAL_LIQ,
        equilibration_fraction=1.0,
    )
    nernst_errs = (
        abs(eq1d.w_H2O - xh2o[1]) / xh2o[1],
        abs(eq1d.C_C - xc[1]) / xc[1],
        abs(eq1d.C_N - xn[1]) / xn[1],
        abs(eq1d.C_S - xs[1]) / xs[1],
        abs(eq1d.C_fe_H - xfeh[1]) / xfeh[1],
        abs(eq1d.C_fe_C - xfec[1]) / xfec[1],
        abs(eq1d.C_fe_N - xfen[1]) / xfen[1],
        abs(eq1d.C_fe_S - xfes[1]) / xfes[1],
    )
    m_sil_0 = 0.80 * RHO_SIL_REF
    m_met_0 = 0.20 * RHO_METAL_LIQ
    c_before = m_sil_0 * 1800.0 + m_met_0 * 50.0
    nernst_mass_rel_err = abs((m_sil_0 * xc[1] + m_met_0 * xfec[1]) - c_before) / c_before

    D_C_iwm4 = Erebus.compute_metal_silicate_partition_coefficient(
        :C, 1873.0, 3.0e9, -4.0, 0.02; silicate_nbot=1.0, w_H2O_wtpct=0.3
    )
    D_C_iwm4_wet = Erebus.compute_metal_silicate_partition_coefficient(
        :C, 1873.0, 3.0e9, -4.0, 0.02; silicate_nbot=1.0, w_H2O_wtpct=1.2
    )
    D_C_iwm15 = Erebus.compute_metal_silicate_partition_coefficient(
        :C, 1873.0, 3.0e9, -1.5, 0.02; silicate_nbot=1.0, w_H2O_wtpct=0.3
    )
    D_C_iw0 = Erebus.compute_metal_silicate_partition_coefficient(
        :C, 1873.0, 3.0e9, 0.0, 0.02; silicate_nbot=1.0, w_H2O_wtpct=0.3
    )
    D_S_iwm4 = Erebus.compute_metal_silicate_partition_coefficient(
        :S, 1750.0, 2.0e7, -4.0, 0.02
    )
    D_S_iw0 = Erebus.compute_metal_silicate_partition_coefficient(
        :S, 1750.0, 2.0e7, 0.0, 0.02
    )
    D_C_lowS = Erebus.compute_metal_silicate_partition_coefficient(
        :C, 1750.0, 2.0e7, -2.0, 0.01
    )
    D_C_highS = Erebus.compute_metal_silicate_partition_coefficient(
        :C, 1750.0, 2.0e7, -2.0, 0.20
    )
    D_N_lowS = Erebus.compute_metal_silicate_partition_coefficient(
        :N, 1750.0, 2.0e7, -2.0, 0.01
    )
    D_N_highS = Erebus.compute_metal_silicate_partition_coefficient(
        :N, 1750.0, 2.0e7, -2.0, 0.20
    )
    # Anchored numerical point check at T = 2000 K, P = 5 GPa, IW0, pure Fe alloy, NBO/T = 2.0
    D_C_pt_er = Erebus.compute_metal_silicate_partition_coefficient(
        :C,
        2000.0,
        5.0e9,
        0.0,
        0.0;
        silicate_nbot=2.0,
        alloy_ni_wt=0.0,
        w_C=0.0,
        w_H2O_wtpct=0.0,
    )
    x_si_pt = 0.45 * 10.0^(1.30 - 13500.0 / 2000.0)
    l_ox_pt = 2920.0 / 2000.0 + 115.0 * 5.0 / 2000.0 - 0.66 * 2.0 + 2.26
    l_red_pt = 4.0 - 2.6 * x_si_pt
    D_C_pt_exact = 10.0^(l_ox_pt - 0.25 * log10(1.0 + 10.0^(-4.0 * (l_red_pt - l_ox_pt))))
    D_C_point_rel_err = abs(D_C_pt_er - D_C_pt_exact) / D_C_pt_exact

    # 2. C-H-O-N-S magma-ocean equilibrium + NIST-JANAF graphite saturation (lunar-embryo gravity)
    M_melt_z = 2.0e22
    mH_z = 1.0e19
    mC_z = 8.0e19
    mN_z = 1.5e18
    mS_z = 3.0e19
    R_emb = 1.5e6
    g_z = 1.62
    mo_1d = solve_mo_degassing_1d(
        M_melt_z, mH_z, mC_z, mN_z, mS_z, R_emb, g_z, 1650.0, -3.5; M_tot_O=5.0e19
    )
    mo_erebus = Erebus.solve_magma_ocean_volatile_partitioning(
        M_melt_z,
        mH_z,
        mC_z,
        mN_z,
        mS_z,
        R_emb,
        g_z,
        1650.0,
        -3.5;
        nitrogen_law=:libourel2003,
        M_tot_O=5.0e19,
    )
    mo_elem_closure_rel_err = max(
        abs((mo_erebus.M_melt_H + mo_erebus.M_atm_H) - mH_z) / mH_z,
        abs((mo_erebus.M_melt_C + mo_erebus.M_atm_C + mo_erebus.M_graphite) - mC_z) / mC_z,
        abs((mo_erebus.M_melt_N + mo_erebus.M_atm_N) - mN_z) / mN_z,
        abs((mo_erebus.M_melt_S + mo_erebus.M_atm_S) - mS_z) / mS_z,
        abs((mo_erebus.M_melt_O + mo_erebus.M_atm_O - mo_erebus.dO_buffer) - 5.0e19) /
        5.0e19,
    )
    # Sum of the CO formation and oxidation fits at 1650 K, with unit graphite activity.
    log10_fO2_z = iw_buffer_1d(1650.0) - 3.5
    p_co2_cco_analytic = (10.0^(12.546353344359 + log10_fO2_z)) * 1.0e5
    mo_w1 = Erebus.solve_magma_ocean_volatile_partitioning(
        1.0e20, 1.0e19, 0.0, 0.0, 0.0, R_emb, g_z, 1650.0, 4.0
    )
    mo_w4 = Erebus.solve_magma_ocean_volatile_partitioning(
        1.0e20, 4.0e19, 0.0, 0.0, 0.0, R_emb, g_z, 1650.0, 4.0
    )
    sieverts_sqrt_err =
        abs((mo_w4.M_melt_O / mo_w1.M_melt_O) - sqrt(mo_w4.p_i[:H2O] / mo_w1.p_i[:H2O])) /
        sqrt(mo_w4.p_i[:H2O] / mo_w1.p_i[:H2O])

    # 3. Closed-form analytical Jeans exponential decay + exobase ODE + Erebus crossover closure
    M_p_e = planet_mass_exact(50_000.0)
    m_h2o_kg = M_H2O_REF / N_AVOGADRO_REF
    m_thin_1d, _ = exobase_step_1d(1.0e8, 200.0, 1.0e8, M_p_e, 50_000.0, 250.0, m_h2o_kg)
    er_thin = Erebus.evolve_atmospheric_species_inventory(
        1.0e8, 200.0, 1.0e8, M_p_e, 50_000.0, 250.0, m_h2o_kg
    )
    m_thk_1d, _ = exobase_step_1d(1.0e15, 500.0, 1.0e9, M_p_e, 50_000.0, 250.0, m_h2o_kg)
    er_thk = Erebus.evolve_atmospheric_species_inventory(
        1.0e15, 500.0, 1.0e9, M_p_e, 50_000.0, 250.0, m_h2o_kg
    )
    # Closed-form Chamberlain & Hunten (1987) pure Jeans decay (Rp = 650 km -> lambda = 3.87 > 2, q_vent = 0, M0 << M_exo)
    R_j = 650_000.0
    dt_j = 500.0
    M_p_j = planet_mass_exact(R_j)
    lam_j = (G_GRAV_REF * M_p_j * m_h2o_kg) / (K_BOLTZ_REF * 250.0 * R_j)
    vth_j = sqrt(2.0 * K_BOLTZ_REF * 250.0 / m_h2o_kg)
    H_j = (K_BOLTZ_REF * 250.0 * R_j^2) / (G_GRAV_REF * M_p_j * m_h2o_kg)
    k_jeans_exact = (vth_j / (2.0 * sqrt(pi) * H_j)) * (1.0 + lam_j) * exp(-lam_j)
    M_jeans_exact = 1.0e4 * exp(-k_jeans_exact * dt_j)
    er_jeans_pure = Erebus.evolve_atmospheric_species_inventory(
        1.0e4, 0.0, dt_j, M_p_j, R_j, 250.0, m_h2o_kg
    )
    jeans_analytic_decay_rel_err = abs(er_jeans_pure.M_atm - M_jeans_exact) / M_jeans_exact

    sp_pair = [:H2, :CO2]
    X_pair = [0.80, 0.20]
    m_pair = [SPECIES_MOLAR_KG[s] / N_AVOGADRO_REF for s in sp_pair]
    b_pair = [
        Inf binary_diffusion_1d(:H2, :CO2, 300.0);
        binary_diffusion_1d(:CO2, :H2, 300.0) Inf
    ]
    g_pair = 0.50
    phi_star_erebus = Erebus.compute_escape_activation_threshold(
        X_pair, m_pair, 300.0, g_pair, b_pair
    )
    denom_1d = X_pair[1] / b_pair[1, 2] + X_pair[2] / b_pair[1, 2]
    phi_star_1d =
        m_pair[1] * X_pair[1] * ((m_pair[2] - m_pair[1]) * g_pair / (K_BOLTZ_REF * 300.0)) /
        denom_1d
    Phi_er_sub = Erebus.solve_multispecies_escape_closure(
        0.5 * phi_star_erebus, X_pair, m_pair, 300.0, g_pair, b_pair
    )
    Phi_er_sup = Erebus.solve_multispecies_escape_closure(
        2.0 * phi_star_erebus, X_pair, m_pair, 300.0, g_pair, b_pair
    )
    Phi_1d_sup = multispecies_crossover_1d(
        2.0 * phi_star_1d, X_pair, m_pair, 300.0, g_pair, b_pair
    )
    crossover_parity_rel_err =
        abs(Phi_er_sup[2] - Phi_1d_sup[2]) / max(Phi_er_sup[2], 1.0e-30)

    return (;
        nernst_max_rel_err=maximum(nernst_errs),
        nernst_mass_rel_err,
        D_C_point_rel_err,
        D_C_iwm4,
        D_C_iwm4_wet,
        D_C_iwm15,
        D_C_iw0,
        D_S_iwm4,
        D_S_iw0,
        D_C_lowS,
        D_C_highS,
        D_N_lowS,
        D_N_highS,
        mo_1d,
        mo_erebus,
        mo_tot_C=mC_z,
        mo_elem_closure_rel_err,
        p_co2_cco_analytic,
        sieverts_sqrt_err,
        jeans_analytic_decay_rel_err,
        jeans_thin_rel_err=abs(m_thin_1d - er_thin.M_atm) / max(er_thin.M_atm, 1.0e-30),
        jeans_thick_rel_err=abs(m_thk_1d - er_thk.M_atm) / max(er_thk.M_atm, 1.0e-30),
        phi_star_1d,
        phi_star_erebus,
        sub_threshold_heavy_flux=Phi_er_sub[2] * m_pair[2],
        super_threshold_heavy_flux=Phi_er_sup[2] * m_pair[2],
        crossover_parity_rel_err,
    )
end

# -----------------------------------------------------------------------------
# Standalone 1-D Spherical Coupled Volatile Planetesimal Solver
# -----------------------------------------------------------------------------

"""
    _elem_from_species_dict(d) -> NamedTuple

Convert a 10-species mass dictionary [kg] to elemental masses `(; H, C, N, S, O)` [kg].
"""
function _elem_from_species_dict(d::AbstractDict{Symbol,<:Real})
    g(k) = Float64(get(d, k, 0.0))
    H = (
        g(:H2) +
        g(:H2O) * (2.0 * M_H_REF / M_H2O_REF) +
        g(:CH4) * (4.0 * M_H_REF / M_CH4_REF) +
        g(:NH3) * (3.0 * M_H_REF / M_NH3_REF) +
        g(:H2S) * (2.0 * M_H_REF / M_H2S_REF)
    )
    C = (
        g(:CO) * (M_C_REF / M_CO_REF) +
        g(:CO2) * (M_C_REF / M_CO2_REF) +
        g(:CH4) * (M_C_REF / M_CH4_REF)
    )
    N = g(:N2) + g(:NH3) * (M_N_REF / M_NH3_REF)
    S = g(:S2) + g(:SO2) * (M_S_REF / M_SO2_REF) + g(:H2S) * (M_S_REF / M_H2S_REF)
    O = (
        g(:H2O) * (M_O_REF / M_H2O_REF) +
        g(:CO) * (M_O_REF / M_CO_REF) +
        g(:CO2) * (2.0 * M_O_REF / M_CO2_REF) +
        g(:SO2) * (2.0 * M_O_REF / M_SO2_REF)
    )
    return (; H, C, N, S, O)
end

"""
    _equal_steps(dt_yr, n_steps) -> Vector{Float64}

`n_steps` steps of `dt_yr` [yr], or the steps of the 2-D run at 65 nodes if both are `nothing`.

# Raises
- `ArgumentError`: If only one of them is given.
- `DomainError`: If `n_steps < 1`.
"""
function _equal_steps(
    dt_yr::Union{Nothing,Float64}, n_steps::Union{Nothing,Int}
)::Vector{Float64}
    dt_yr === nothing && n_steps === nothing && return steps_2d("grid_nx65")
    (dt_yr === nothing || n_steps === nothing) &&
        throw(ArgumentError("equal steps need both dt_yr and n_steps"))
    n_steps >= 1 || throw(DomainError(n_steps, "n_steps must be >= 1"))
    return fill(dt_yr, n_steps)
end

"""
    solve_volatile_planetesimal_1d(; R_p=R_PLANET_CASE, t_form_yr=T_FORM_YR_CASE, ...) -> NamedTuple

Solve the coupled 1-D spherical planetesimal differentiation, Nernst metal-silicate
partitioning, equal-volume silicate counterflow, C-H-O-N-S magma-ocean degassing, and
multispecies atmospheric escape problem from raw constants.

# Arguments
- `R_p`: Planetesimal radius [m] (`> 0`).
- `t_form_yr`: Formation time after CAI condensation [yr] (`>= 0`).
- `dt_yr`, `n_steps`: Step [yr] and number of steps, for equal steps; give both or none.
- `steps_yr`: Steps [yr] of the solver (each `> 0`), by default those of the 2-D run at 65 nodes.
- `Nr`: Number of radial spherical shells (`>= 8`).

# Returns
- `NamedTuple`: Profiles, final reservoir fractions, core radius, peak temperature, and
  elemental conservation drifts.

# Raises
- `ArgumentError`: If only one of `dt_yr` and `n_steps` is given.
- `DomainError`: If geometry, grid count, or timestep parameters violate physical bounds.
"""
function solve_volatile_planetesimal_1d(;
    R_p::Float64=R_PLANET_CASE,
    t_form_yr::Float64=T_FORM_YR_CASE,
    dt_yr::Union{Nothing,Float64}=nothing,
    n_steps::Union{Nothing,Int}=nothing,
    steps_yr::Vector{Float64}=_equal_steps(dt_yr, n_steps),
    Nr::Int=NR_REFERENCE,
    Xfe_init::Float64=XFE_INIT_REF,
    delta_IW::Float64=DELTA_IW_CASE,
    initial_water_wtpct::Float64=INIT_WATER_WTPCT,
    initial_carbon_ppm::Float64=INIT_CARBON_PPM,
    initial_nitrogen_ppm::Float64=INIT_NITROGEN_PPM,
    initial_sulfur_ppm::Float64=INIT_SULFUR_PPM,
    metal_partition_active::Bool=true,
    magma_degassing_active::Bool=true,
    graphite_saturation::Bool=true,
    crossover_active::Bool=true,
    escape_active::Bool=true,
    percolation_active::Bool=true,
    settling_active::Bool=true,
    k_metal_ref::Float64=K_METAL_PERM_CASE,
    max_subcycles::Int=MAX_SUBCYCLES_CASE,
)
    (isfinite(R_p) && R_p > 0.0) || throw(DomainError(R_p, "R_p must be > 0 and finite"))
    (!isempty(steps_yr) && all(dt -> isfinite(dt) && dt > 0.0, steps_yr)) ||
        throw(DomainError(steps_yr, "steps_yr must hold finite steps > 0"))
    (isfinite(t_form_yr) && t_form_yr >= 0.0) ||
        throw(DomainError(t_form_yr, "t_form_yr must be >= 0 and finite"))
    Nr >= 8 || throw(DomainError(Nr, "Nr must be >= 8"))

    t0_s = t_form_yr * YEARLENGTH_S
    t_done_s = 0.0
    dr = R_p / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    V = [(4.0 * pi / 3.0) * (rf[i + 1]^3 - rf[i]^3) for i in 1:Nr]
    A_in = [4.0 * pi * rf[i]^2 for i in 2:Nr]
    M_p = planet_mass_exact(R_p; Xfe=Xfe_init, phi=PHI_PORE_MIN)
    g_surf = G_GRAV_REF * M_p / R_p^2

    T = fill(T_AMB_CASE, Nr)
    T_max = copy(T)
    Xfe = fill(Xfe_init, Nr)
    w_H2O = fill(initial_water_wtpct, Nr)
    C_C = fill(initial_carbon_ppm, Nr)
    C_N = fill(initial_nitrogen_ppm, Nr)
    C_S = fill(initial_sulfur_ppm, Nr)
    X_gr = zeros(Float64, Nr)
    C_fe_H = zeros(Float64, Nr)
    C_fe_C = zeros(Float64, Nr)
    C_fe_N = zeros(Float64, Nr)
    C_fe_S = zeros(Float64, Nr)

    M_atm = Dict{Symbol,Float64}(sp => 0.0 for sp in SPECIES_ORDER)
    M_escaped = Dict{Symbol,Float64}(sp => 0.0 for sp in SPECIES_ORDER)
    dO_buffer = 0.0

    function _totals_1d()
        sil_H = 0.0
        sil_C = 0.0
        gr_C = 0.0
        sil_N = 0.0
        sil_S = 0.0
        sil_O = 0.0
        met_H = 0.0
        met_C = 0.0
        met_N = 0.0
        met_S = 0.0
        fe_vol = 0.0
        for i in 1:Nr
            ms = RHO_SIL_REF * (1.0 - Xfe[i]) * V[i]
            mm = RHO_METAL_LIQ * Xfe[i] * V[i]
            fe_vol += Xfe[i] * V[i]
            sil_H += (w_H2O[i] * 0.01) * (2.0 * M_H_REF / M_H2O_REF) * ms
            sil_O += (w_H2O[i] * 0.01) * (M_O_REF / M_H2O_REF) * ms
            sil_C += (C_C[i] * 1.0e-6) * ms
            gr_C += X_gr[i] * ms
            sil_N += (C_N[i] * 1.0e-6) * ms
            sil_S += (C_S[i] * 1.0e-6) * ms
            met_H += (C_fe_H[i] * 1.0e-6) * mm
            met_C += (C_fe_C[i] * 1.0e-6) * mm
            met_N += (C_fe_N[i] * 1.0e-6) * mm
            met_S += (C_fe_S[i] * 1.0e-6) * mm
        end
        el_a = _elem_from_species_dict(M_atm)
        el_e = _elem_from_species_dict(M_escaped)
        return (;
            H=sil_H + met_H + el_a.H + el_e.H,
            C=sil_C + gr_C + met_C + el_a.C + el_e.C,
            N=sil_N + met_N + el_a.N + el_e.N,
            S=sil_S + met_S + el_a.S + el_e.S,
            O=sil_O + met_H * (M_O_REF / (2.0 * M_H_REF)) + el_a.O + el_e.O + dO_buffer,
            fe_vol,
            sil_H,
            sil_C,
            gr_C,
            sil_N,
            sil_S,
            met_H,
            met_C,
            met_N,
            met_S,
            out_H=el_a.H + el_e.H,
            out_C=el_a.C + el_e.C,
            out_N=el_a.N + el_e.N,
            out_S=el_a.S + el_e.S,
            atm_tot=sum(values(M_atm)),
            esc_tot=sum(values(M_escaped)),
        )
    end

    init_tot = _totals_1d()
    st_cfg = MOSV.reference_soft_turb(;
        enabled=true,
        T_sol=T_SOL_SIL,
        T_liq=T_LIQ_SIL,
        eta_solid=ETA_SOLID_CASE,
        alpha_eta=CFV.ALPHA_ETA_REF,
        phi_crit=CFV.PHI_CRIT_SIL_REF,
        eta_melt=CFV.ETA_MELT_SIL_REF,
        eta_min=ETA_MIN_CASE,
        eta_max=ETA_MAX_CASE,
        eta_fluid_sil=ETA_FLUID_SIL_CASE,
        F_start=CFV.F_TURB_START_REF,
        F_end=CFV.F_TURB_END_REF,
        turb_exponent=CFV.TURB_EXP_REF,
        dT_min=CFV.DT_TURB_MIN_REF,
        T_surf=CFV.T_SURF_TURB_REF,
        k_floor=CFV.K_TURB_FLOOR_REF,
        k_cutoff=CFV.K_TURB_CUTOFF_REF,
        face_mode=:harmonic,
    )
    H_src = zeros(Nr)
    k_eff = zeros(Nr)
    C_eff = zeros(Nr)
    Q_seg = zeros(Nr)
    cond = zeros(Nr + 1)
    dl_th = zeros(Nr - 1)
    dd_th = zeros(Nr)
    rhs_th = zeros(Nr)
    m_fe = zeros(Nr)
    m_sol = zeros(Nr)
    F_sil = zeros(Nr)
    phi_trap = zeros(Nr)
    drho_c = zeros(Nr)
    v0_c = zeros(Nr)
    req_in = zeros(Nr - 1)
    flx_in = zeros(Nr - 1)
    m_fe_H = zeros(Nr)
    m_fe_C = zeros(Nr)
    m_fe_N = zeros(Nr)
    m_fe_S = zeros(Nr)
    m_sil_H2O = zeros(Nr)
    m_sil_C = zeros(Nr)
    m_sil_N = zeros(Nr)
    m_sil_S = zeros(Nr)
    m_sil_gr = zeros(Nr)

    h_vol(Tk::Float64, xf_v::Float64) = begin
        fs = CFV._ramp(Tk, T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
        fm = CFV._ramp(Tk, T_EUTECTIC_REF, DT_METAL_REF)
        hs = RHOCP_SIL_REF * (Tk - T_AMB_CASE) + RHO_SIL_REF * L_MELT_SIL * fs
        hm = RHOCP_METAL_REF * (Tk - T_AMB_CASE) + RHO_METAL_SOL * L_METAL_REF * fm
        (1.0 - PHI_PORE_MIN) * ((1.0 - xf_v) * hs + xf_v * hm)
    end

    dH_cum = 0.0
    Q_cum = 0.0
    n_subcycle_caps = 0
    last_P_CO = 0.0
    last_P_CO2 = 0.0
    last_P_H2 = 0.0
    last_P_H2O = 0.0

    for step_yr in steps_yr
        dt_s = step_yr * YEARLENGTH_S
        t_s = t0_s + t_done_s
        t_done_s += dt_s

        # 1. Hydrostatic pressure, enclosed-mass gravity, and Nernst equilibration
        F_fe_prev = [CFV._ramp(T[i], T_EUTECTIC_REF, DT_METAL_REF) for i in 1:Nr]
        rho_tot = [
            (1.0 - Xfe[i]) * RHO_SIL_REF +
            Xfe[i] * ((1.0 - F_fe_prev[i]) * RHO_METAL_SOL + F_fe_prev[i] * RHO_METAL_LIQ)
            for i in 1:Nr
        ]
        P_hyd, g_c = CFV._hydrostatic_pressure_and_gravity(rho_tot, R_p)
        Xfe_pre = copy(Xfe)

        if metal_partition_active
            for i in 1:Nr
                F_m_i = CFV._ramp(T[i], T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
                eq = equilibrate_nernst_cell_1d(
                    F_fe_prev[i],
                    F_m_i,
                    T[i],
                    P_hyd[i],
                    delta_IW,
                    Xfe_pre[i],
                    (w_H2O[i], C_C[i], C_N[i], C_S[i]),
                    (C_fe_H[i], C_fe_C[i], C_fe_N[i], C_fe_S[i]),
                )
                w_H2O[i] = eq.w_H2O
                C_C[i] = eq.C_C
                C_N[i] = eq.C_N
                C_S[i] = eq.C_S
                C_fe_H[i] = eq.C_fe_H
                C_fe_C[i] = eq.C_fe_C
                C_fe_N[i] = eq.C_fe_N
                C_fe_S[i] = eq.C_fe_S
            end
        end

        for i in 1:Nr
            H_src[i] = CFV.radiogenic_heating_1d(
                t_s,
                dt_s,
                PHI_PORE_MIN,
                Xfe_pre[i];
                hr_al=true,
                hr_fe=false,
                Xfe_ref=Xfe_init,
            )
            k_grain = PSV.k_mixture_ref(K_ROCK_REF, K_METAL_COND, Xfe_pre[i])
            k_eff[i] = PSV.k_soft_turb_ref(k_grain, T[i]; soft_turb=st_cfg)
            C_eff[i] = CFV.rhocp_eff_1d(
                T[i],
                PHI_PORE_MIN,
                Xfe_pre[i];
                L_metal=L_METAL_REF,
                T_eutectic=T_EUTECTIC_REF,
                dT_metal=DT_METAL_REF,
                melting_active=true,
                L_melt=L_MELT_SIL,
                T_sol=T_SOL_SIL,
                T_liq=T_LIQ_SIL,
            )
        end

        # 2. Subcycled 1-D metal segregation + metal/silicate volatile counterflow
        fill!(Q_seg, 0.0)
        if percolation_active || settling_active
            T_star = copy(T)
            for i in 1:Nr
                ff = F_fe_prev[i]
                F_sil[i] = CFV._ramp(T[i], T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
                m_fe[i] = Xfe[i] * V[i]
                m_sol[i] = Xfe[i] * (1.0 - ff) * V[i]
                phi_trap[i] = CFV.trap_fraction_1d(
                    F_sil[i],
                    PHI_RESIDUAL_REF;
                    percolation_active=percolation_active,
                    settling_active=settling_active,
                )
                drho_c[i] = max(RHO_METAL_LIQ - RHO_SIL_REF, 0.0)
                eta_s = CFV.roscoe_viscosity_1d(F_sil[i]; eta_solid=ETA_SOLID_CASE)
                v0_c[i] =
                    if (
                        settling_active && F_sil[i] >= F_SETTLE_START_REF && g_c[i] > 1.0e-5
                    )
                        (2.0 / 9.0) * drho_c[i] * g_c[i] * (0.5 * D_DROP_FIXED_REF)^2 /
                        eta_s
                    else
                        0.0
                    end
                m_fe_H[i] = C_fe_H[i] * m_fe[i]
                m_fe_C[i] = C_fe_C[i] * m_fe[i]
                m_fe_N[i] = C_fe_N[i] * m_fe[i]
                m_fe_S[i] = C_fe_S[i] * m_fe[i]
                v_sil = V[i] - m_fe[i]
                m_sil_H2O[i] = w_H2O[i] * v_sil
                m_sil_C[i] = C_C[i] * v_sil
                m_sil_N[i] = C_N[i] * v_sil
                m_sil_S[i] = C_S[i] * v_sil
                m_sil_gr[i] = X_gr[i] * v_sil
            end

            t_rem = dt_s
            nsub = 0
            while t_rem > 1.0e-12 * dt_s && nsub < max_subcycles
                c_max = 0.0
                for i in 2:Nr
                    pm_D = clamp((m_fe[i] - m_sol[i]) / V[i], 0.0, 1.0)
                    pt_R = m_fe[i - 1] / V[i - 1]
                    q_t, c_f = CFV._face_rate_1d(
                        pm_D,
                        pt_R,
                        phi_trap[i],
                        F_sil[i],
                        drho_c[i],
                        g_c[i],
                        v0_c[i];
                        percolation_active=percolation_active,
                        settling_active=settling_active,
                        k_metal_ref=k_metal_ref,
                    )
                    req_in[i - 1] = q_t * A_in[i - 1]
                    c_max = max(c_max, c_f)
                end
                c_max <= 0.0 && break
                dt_sub = min(t_rem, CFL_SETTLING_REF * dr / c_max)
                CFV._limit_inward_flux_1d!(flx_in, req_in, m_fe, m_sol, V, phi_trap, dt_sub)

                for (arr_fe, arr_sil) in (
                    (m_fe_H, m_sil_H2O),
                    (m_fe_C, m_sil_C),
                    (m_fe_N, m_sil_N),
                    (m_fe_S, m_sil_S),
                )
                    for i in 2:Nr
                        dv = flx_in[i - 1]
                        dv <= 0.0 && continue
                        f_fe = m_fe[i] > 1.0e-30 ? dv * (arr_fe[i] / m_fe[i]) : 0.0
                        arr_fe[i] = max(0.0, arr_fe[i] - f_fe)
                        arr_fe[i - 1] += f_fe
                        vs_d = V[i - 1] - m_fe[i - 1]
                        f_sil = vs_d > 1.0e-30 ? dv * (arr_sil[i - 1] / vs_d) : 0.0
                        arr_sil[i - 1] = max(0.0, arr_sil[i - 1] - f_sil)
                        arr_sil[i] += f_sil
                    end
                end
                for i in 2:Nr
                    dv = flx_in[i - 1]
                    dv <= 0.0 && continue
                    vs_d = V[i - 1] - m_fe[i - 1]
                    f_gr = vs_d > 1.0e-30 ? dv * (m_sil_gr[i - 1] / vs_d) : 0.0
                    m_sil_gr[i - 1] = max(0.0, m_sil_gr[i - 1] - f_gr)
                    m_sil_gr[i] += f_gr
                end

                dE_sens = zeros(Nr)
                for i in 2:Nr
                    dv = flx_in[i - 1]
                    dv <= 0.0 && continue
                    de = (RHOCP_METAL_REF * T_star[i] - RHOCP_SIL_REF * T_star[i - 1]) * dv
                    dE_sens[i] -= de
                    dE_sens[i - 1] += de
                end
                for i in 1:Nr
                    f_out = i > 1 ? flx_in[i - 1] : 0.0
                    f_in = i < Nr ? flx_in[i] : 0.0
                    phi_o = clamp(m_fe[i] / V[i], 0.0, 1.0)
                    c_o = (1.0 - phi_o) * RHOCP_SIL_REF + phi_o * RHOCP_METAL_REF
                    m_new = clamp(m_fe[i] + f_in - f_out, 0.0, V[i])
                    phi_n = clamp(m_new / V[i], 0.0, 1.0)
                    c_n = (1.0 - phi_n) * RHOCP_SIL_REF + phi_n * RHOCP_METAL_REF
                    T_star[i] = (c_o * T_star[i] + dE_sens[i] / V[i]) / c_n
                    m_fe[i] = m_new
                    if f_in > 0.0 || f_out > 0.0
                        j_r = 0.5 * (f_in + f_out) * dr / (V[i] * dt_sub)
                        Q_seg[i] += (drho_c[i] * g_c[i] * j_r) * (dt_sub / dt_s)
                    end
                end

                t_rem -= dt_sub
                nsub += 1
            end
            if t_rem > 1.0e-9 * dt_s && nsub >= max_subcycles
                n_subcycle_caps += 1
            end
            if nsub > 0
                for i in 1:Nr
                    c_init =
                        (1.0 - Xfe_pre[i]) * RHOCP_SIL_REF + Xfe_pre[i] * RHOCP_METAL_REF
                    Q_seg[i] += (1.0 - PHI_PORE_MIN) * c_init * (T_star[i] - T[i]) / dt_s
                end
            end

            for i in 1:Nr
                Xfe[i] = clamp(m_fe[i] / V[i], 0.0, 1.0)
                vs = max(V[i] - m_fe[i], 1.0e-30)
                C_fe_H[i] = m_fe[i] > 1.0e-30 ? m_fe_H[i] / m_fe[i] : 0.0
                C_fe_C[i] = m_fe[i] > 1.0e-30 ? m_fe_C[i] / m_fe[i] : 0.0
                C_fe_N[i] = m_fe[i] > 1.0e-30 ? m_fe_N[i] / m_fe[i] : 0.0
                C_fe_S[i] = m_fe[i] > 1.0e-30 ? m_fe_S[i] / m_fe[i] : 0.0
                w_H2O[i] = m_sil_H2O[i] / vs
                C_C[i] = m_sil_C[i] / vs
                C_N[i] = m_sil_N[i] / vs
                C_S[i] = m_sil_S[i] / vs
                X_gr[i] = m_sil_gr[i] / vs
            end
        end

        # 3. Implicit harmonic-face spherical thermal solve
        fill!(cond, 0.0)
        for i in 2:Nr
            cond[i] = A_in[i - 1] / (0.5 * dr / k_eff[i - 1] + 0.5 * dr / k_eff[i])
            dl_th[i - 1] = -cond[i]
        end
        cond[Nr + 1] = (4.0 * pi * R_p^2) * k_eff[Nr] / (0.5 * dr)
        for i in 1:Nr
            dd_th[i] = C_eff[i] * V[i] / dt_s + cond[i] + cond[i + 1]
            rhs_th[i] = C_eff[i] * V[i] * T[i] / dt_s + (H_src[i] + Q_seg[i]) * V[i]
        end
        rhs_th[Nr] += cond[Nr + 1] * T_AMB_CASE
        Tn = PSV._thomas(dl_th, dd_th, dl_th, rhs_th)

        src_J =
            dt_s * (
                sum((H_src[i] + Q_seg[i]) * V[i] for i in 1:Nr) -
                cond[Nr + 1] * (Tn[Nr] - T_AMB_CASE)
            )
        Q_cum += src_J
        dH_cum += sum(
            V[i] * (h_vol(Tn[i], Xfe_pre[i]) - h_vol(T[i], Xfe_pre[i])) for i in 1:Nr
        )
        T = Tn
        for i in 1:Nr
            T_max[i] = max(T_max[i], T[i])
        end

        # 4. Equilibrium magma-ocean degassing in r >= DEGAS_DEPTH_FRAC_CASE * R_p
        if magma_degassing_active
            r_deg = DEGAS_DEPTH_FRAC_CASE * R_p
            m_melt_tot = 0.0
            sum_t_m = 0.0
            mH_mo = 0.0
            mC_mo = 0.0
            mN_mo = 0.0
            mS_mo = 0.0
            deg_idx = Int[]
            for i in 1:Nr
                rc[i] >= r_deg || continue
                fm = CFV._ramp(T[i], T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
                fm >= F_MELT_THRESH_CASE || continue
                push!(deg_idx, i)
                ms = RHO_SIL_REF * (1.0 - Xfe[i]) * V[i]
                mm_i = fm * ms
                m_melt_tot += mm_i
                sum_t_m += T[i] * mm_i
                mH_mo += (w_H2O[i] * 0.01) * (2.0 * M_H_REF / M_H2O_REF) * ms
                mC_mo += (C_C[i] * 1.0e-6 + X_gr[i]) * ms
                mN_mo += (C_N[i] * 1.0e-6) * ms
                mS_mo += (C_S[i] * 1.0e-6) * ms
            end
            el_atm_cur = _elem_from_species_dict(M_atm)
            tot_H = mH_mo + el_atm_cur.H
            tot_C = mC_mo + el_atm_cur.C
            tot_N = mN_mo + el_atm_cur.N
            tot_S = mS_mo + el_atm_cur.S
            if m_melt_tot > 0.0 && (tot_H + tot_C + tot_N + tot_S) > 0.0
                T_mo = sum_t_m / m_melt_tot
                sol_eq = solve_mo_degassing_1d(
                    m_melt_tot,
                    tot_H,
                    tot_C,
                    tot_N,
                    tot_S,
                    R_p,
                    g_surf,
                    T_mo,
                    delta_IW;
                    graphite_saturation=graphite_saturation,
                )
                O_old = mH_mo * (M_O_REF / (2.0 * M_H_REF)) + el_atm_cur.O
                O_new =
                    sol_eq.M_melt_H * (M_O_REF / (2.0 * M_H_REF)) +
                    _elem_from_species_dict(sol_eq.M_atm_i).O
                dO_buffer -= (O_new - O_old)

                w_h2o_melt =
                    (sol_eq.M_melt_H * (M_H2O_REF / (2.0 * M_H_REF)) / m_melt_tot) * 100.0
                c_c_melt = (sol_eq.M_melt_C / m_melt_tot) * 1.0e6
                x_gr_melt = sol_eq.M_graphite / m_melt_tot
                c_n_melt = (sol_eq.M_melt_N / m_melt_tot) * 1.0e6
                c_s_melt = (sol_eq.M_melt_S / m_melt_tot) * 1.0e6
                for i in deg_idx
                    fm = CFV._ramp(T[i], T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
                    w_H2O[i] = w_h2o_melt * fm
                    C_C[i] = c_c_melt * fm
                    X_gr[i] = x_gr_melt * fm
                    C_N[i] = c_n_melt * fm
                    C_S[i] = c_s_melt * fm
                end
                for sp in SPECIES_ORDER
                    M_atm[sp] = sol_eq.M_atm_i[sp]
                end
                last_P_CO = sol_eq.p_i[:CO]
                last_P_CO2 = sol_eq.p_i[:CO2]
                last_P_H2 = sol_eq.p_i[:H2]
                last_P_H2O = sol_eq.p_i[:H2O]
            end
        end

        # 5. Multispecies atmospheric escape
        if escape_active
            step_atmosphere_escape_1d!(
                M_atm,
                M_escaped,
                dt_s,
                M_p,
                R_p,
                T_EXO_CASE;
                crossover_active=crossover_active,
            )
        end
    end

    fin = _totals_1d()
    max_h_res = abs(dH_cum - Q_cum) / max(abs(dH_cum), abs(Q_cum), 1.0)
    v_core = sum(V[i] for i in 1:Nr if Xfe[i] >= PHI_CORE_THRESHOLD_REF; init=0.0)
    r_core_m = (3.0 * v_core / (4.0 * pi))^(1.0 / 3.0)

    elem_rel_drift = (;
        H=init_tot.H > 0.0 ? abs(fin.H - init_tot.H) / init_tot.H : 0.0,
        C=init_tot.C > 0.0 ? abs(fin.C - init_tot.C) / init_tot.C : 0.0,
        N=init_tot.N > 0.0 ? abs(fin.N - init_tot.N) / init_tot.N : 0.0,
        S=init_tot.S > 0.0 ? abs(fin.S - init_tot.S) / init_tot.S : 0.0,
        O=init_tot.O > 0.0 ? abs(fin.O - init_tot.O) / init_tot.O : 0.0,
    )
    fe_rel_drift = abs(fin.fe_vol - init_tot.fe_vol) / init_tot.fe_vol

    f_core_H = init_tot.H > 0.0 ? fin.met_H / init_tot.H : 0.0
    f_core_C = init_tot.C > 0.0 ? fin.met_C / init_tot.C : 0.0
    f_core_N = init_tot.N > 0.0 ? fin.met_N / init_tot.N : 0.0
    f_core_S = init_tot.S > 0.0 ? fin.met_S / init_tot.S : 0.0
    f_outgas_H = init_tot.H > 0.0 ? fin.out_H / init_tot.H : 0.0
    f_outgas_C = init_tot.C > 0.0 ? fin.out_C / init_tot.C : 0.0
    f_outgas_N = init_tot.N > 0.0 ? fin.out_N / init_tot.N : 0.0
    f_outgas_S = init_tot.S > 0.0 ? fin.out_S / init_tot.S : 0.0
    f_graphite_C = init_tot.C > 0.0 ? fin.gr_C / init_tot.C : 0.0
    outgas_tot = fin.atm_tot + fin.esc_tot
    esc_frac_total = outgas_tot > 0.0 ? fin.esc_tot / outgas_tot : 0.0

    return (;
        r=rc,
        T,
        T_max,
        Xfe,
        w_H2O,
        C_C,
        C_N,
        C_S,
        X_gr,
        C_fe_H,
        C_fe_C,
        C_fe_N,
        C_fe_S,
        M_atm,
        M_escaped,
        r_core_m,
        T_centre_max=T_max[1],
        f_core_H,
        f_core_C,
        f_core_N,
        f_core_S,
        f_outgas_H,
        f_outgas_C,
        f_outgas_N,
        f_outgas_S,
        f_retained_H=1.0 - f_outgas_H,
        f_graphite_C,
        esc_frac_total,
        n_steps=length(steps_yr),
        enthalpy_residual=max_h_res,
        n_subcycle_caps,
        elem_rel_drift,
        fe_rel_drift,
        last_P_CO,
        last_P_CO2,
        last_P_H2,
        last_P_H2O,
    )
end

# -----------------------------------------------------------------------------
# Standalone 1-D Spherical Hydrous Serpentine Dehydration + Darcy Venting Solver
# -----------------------------------------------------------------------------

"""
    _venting_pressure_h2o_1d(T_surf, P_amb) -> Float64

Standalone continuous triple-point cold-trap boundary venting pressure [Pa] for water.
"""
function _venting_pressure_h2o_1d(T_surf::Float64, P_amb::Float64)::Float64
    p_sat = if T_surf <= T_TRIPLE_H2O_K
        P_TRIPLE_H2O_PA *
        exp(-(L_SUB_H2O_REF / RV_H2O_REF) * (1.0 / T_surf - 1.0 / T_TRIPLE_H2O_K))
    else
        P_TRIPLE_H2O_PA
    end
    return max(P_amb, min(p_sat, P_TRIPLE_H2O_PA))
end

"""
    _bruggeman_k_1d(k_s, k_f, phi) -> Float64

Two-phase isotropic Bruggeman thermal conductivity [W/(m K)] for porosity `phi` [-].
"""
function _bruggeman_k_1d(k_s::Float64, k_f::Float64, phi::Float64)::Float64
    b = 3.0 * (1.0 - phi) * k_s + 3.0 * phi * k_f - k_s - k_f
    return 0.25 * (b + sqrt(max(b * b + 8.0 * k_s * k_f, 0.0)))
end

"""
    HydrousShells

Shells of a sphere of rock with bound water and pore water. A shell keeps its silicate.
"""
struct HydrousShells
    "Silicate of each shell [mol]"
    n::Vector{Float64}
    "Molar fraction of hydrated silicate [-]"
    XW::Vector{Float64}
    "Volume of the pore water [m^3]"
    pores::Vector{Float64}
    "Temperature [K]"
    T::Vector{Float64}
    "Pressure of the pore water [Pa]"
    pf::Vector{Float64}
end

const V_DRY_HYD = M_D_HYD / RHO_SIL_REF                 # m^3/mol, dry silicate
const V_WET_HYD = (M_D_HYD + M_H2O_REF) / RHO_W_HYD     # m^3/mol, hydrated silicate
const V_H2O_HYD = M_H2O_REF / RHO_FLUID_HYD             # m^3/mol, water in the pores
const T_FREEZE_HYD = 273.0                              # K, all ice melts here

"""
    _shell_geometry(s) -> NamedTuple

Volumes, radii, gravity and weight of the shells `s`.

# Returns
- `NamedTuple`: `solid`, `volume` [m^3] and porosity `phi` [-] of each shell; radii `rf` of the
  faces and `rc` of the centres [m]; area `A` [m^2] and gravity `g` [m/s^2] of the outer face of
  each shell; pressure `P` of the rock and its water above the centre of each shell [Pa]
"""
function _shell_geometry(s::HydrousShells)
    Nr = length(s.n)
    solid = s.n .* ((1.0 .- s.XW) .* V_DRY_HYD .+ s.XW .* V_WET_HYD)
    volume = solid .+ s.pores
    rf = vcat(0.0, cbrt.(cumsum(volume) .* 3.0 ./ (4.0 * pi)))
    rc = 0.5 .* (rf[1:Nr] .+ rf[2:end])
    mass = s.n .* (M_D_HYD .+ M_H2O_REF .* s.XW) .+ RHO_FLUID_HYD .* s.pores
    g = G_GRAV_REF .* cumsum(mass) ./ rf[2:end] .^ 2
    P = zeros(Nr)
    rho = mass ./ volume
    P[Nr] = rho[Nr] * g[Nr] * (rf[Nr + 1] - rc[Nr])
    for i in (Nr - 1):-1:1
        P[i] =
            P[i + 1] +
            g[i] * (rho[i] * (rf[i + 1] - rc[i]) + rho[i + 1] * (rc[i + 1] - rf[i + 1]))
    end
    A = 4.0 .* pi .* rf[2:end] .^ 2
    return (; solid, volume, phi=s.pores ./ volume, rf, rc, A, g, P)
end

"""
    _hydrated_share_1d(T, Pf, X0, X_last, dt_s, first_pass) -> NTuple{2,Float64}

Share of hydrated silicate at the end of a step at the temperature `T`, and its slope.

Serpentine breaks down where `4 (T_eq - T) / dT + log((1 - X) / X) < 0`, with
`T_eq = (dH + Pf dV) / dS`. The share relaxes to the equilibrium of `T` with the rate
`1 / DTR_DEHYD_YR`.

# Arguments
- `T`: temperature [K]
- `Pf`: pressure of the pore water [Pa]
- `X0`: share at the start of the step [-]
- `X_last`: share of the last iteration [-]
- `dt_s`: time step [s]
- `first_pass`: whether this is the first iteration; each later one goes half of the way

# Returns
- `Tuple`: share [-], and `-dX/dT` [1/K] for the heat balance, at least the secant to `T_eq`
"""
function _hydrated_share_1d(
    T::Float64, Pf::Float64, X0::Float64, X_last::Float64, dt_s::Float64, first_pass::Bool
)::NTuple{2,Float64}
    eps_x = 1.0e-8
    # Rock with less water than the logarithm resolves keeps it
    X0 > eps_x || return X0, 0.0
    x0 = min(X0, 1.0 - eps_x)
    T_eq = (DELTA_H_HYD + Pf * (V_DRY_HYD + V_H2O_HYD - V_WET_HYD)) / DELTA_S_HYD
    start = log((1.0 - x0) / x0)
    drive = 4.0 * (T - T_eq) / DT_DEHYD_HYD
    drive > start || return X0, 0.0
    rate = clamp(dt_s / (DTR_DEHYD_YR * YEARLENGTH_S), 0.0, 1.0)
    target = inv(1.0 + exp(rate * drive + (1.0 - rate) * start))
    step = first_pass ? 1.0 : 0.5
    X = clamp(X_last + step * (target - X_last), eps_x, x0)
    slope = step * rate * target * (1.0 - target) * 4.0 / DT_DEHYD_HYD
    return X, max(slope, (x0 - X) / (abs(T - T_eq) + DT_DEHYD_HYD))
end

"""
    _heat_shells!(s, geo, heat, dt_s) -> NamedTuple

Conduct heat and break down serpentine in the shells `s` for 1 step, implicit in time.

# Arguments
- `s`: shells; `T` and `XW` change
- `geo`: result of [`_shell_geometry`](@ref)
- `heat`: heat of the radioactive decay in each shell [W]
- `dt_s`: time step [s]

# Returns
- `NamedTuple`: `freed`, the volume of water that each shell frees [m^3]; `gain`, the heat of the
  decay in the step [J]; `error`, the heat that the balance of the step leaves over [J]

# Raises
- `ErrorException`: If the temperature still changes by more than 1e-9 K after 200 iterations.
"""
function _heat_shells!(s::HydrousShells, geo, heat::Vector{Float64}, dt_s::Float64)
    Nr = length(s.n)
    (; phi, volume, rf, rc, A) = geo
    k = [_bruggeman_k_1d(K_ROCK_REF, K_FLUID_HYD, p) for p in phi]
    C = volume .* ((1.0 .- phi) .* RHOCP_SIL_REF .+ phi .* RHOCP_FLUID_HYD) ./ dt_s
    # Conductance of the outer face of each shell, to the surface for the last one
    G = [
        A[i] /
        ((rf[i + 1] - rc[i]) / k[i] + (i < Nr ? (rc[i + 1] - rf[i + 1]) / k[i + 1] : 0.0))
        for i in 1:Nr
    ]
    T, X = copy(s.T), copy(s.XW)
    slope, latent, change = zeros(Nr), zeros(Nr), Inf
    for pass in 1:200
        for i in 1:Nr
            X[i], slope[i] = _hydrated_share_1d(
                T[i], s.pf[i], s.XW[i], X[i], dt_s, pass == 1
            )
        end
        latent .= s.n .* DELTA_H_HYD ./ dt_s
        damped = C .+ latent .* slope
        diagonal = damped .+ G .+ vcat(0.0, G[1:(Nr - 1)])
        rhs = C .* s.T .+ latent .* slope .* T .+ heat .- latent .* (s.XW .- X)
        rhs[Nr] += G[Nr] * T_AMB_CASE
        T_new = PSV._thomas(-G[1:(Nr - 1)], diagonal, -G[1:(Nr - 1)], rhs)
        change = maximum(abs, T_new .- T)
        T .= T_new
        pass >= 3 && change < 1.0e-9 && break
    end
    change < 1.0e-9 || error("The heat balance of the 1-D model did not converge")
    stored = sum(C .* (T .- s.T)) + sum(latent .* (s.XW .- X))
    left_over = (stored - sum(heat) + G[Nr] * (T[Nr] - T_AMB_CASE)) * dt_s
    freed = s.n .* (s.XW .- X) .* V_H2O_HYD
    s.T .= T
    s.XW .= X
    return (; freed, gain=sum(heat) * dt_s, error=left_over)
end

"""
    _rest_pressure_1d(geo, P_vent) -> Vector{Float64}

Pressure of pore water at rest [Pa] at the centres of the shells `geo` below the surface pressure
`P_vent` [Pa].
"""
function _rest_pressure_1d(geo, P_vent::Float64)::Vector{Float64}
    (; rf, rc, g) = geo
    p = fill(P_vent, length(rc))
    p[end] += RHO_FLUID_HYD * g[end] * (rf[end] - rc[end])
    for i in (length(rc) - 1):-1:1
        p[i] = p[i + 1] + RHO_FLUID_HYD * g[i] * (rc[i + 1] - rc[i])
    end
    return p
end

"""
    _drain_shells!(s, geo, freed, dt_s; k_rock, phi_init, k_vent, eta, vent_depth, P_vent)
        -> NamedTuple

Pressure of the pore water after 1 step, implicit in time, and the water that flows.

The flow `k A / mu (dp + rho g dr)` through each face follows the pressure above the one of water
at rest. The weight of the rock closes the pores with the viscosity `eta`. The vents of the outer
shell follow the same law with `k_vent`, up to the pressure `P_vent` at the surface.

The vents have the rule of the 2-D code. They reach down to `vent_depth`, and their conductance goes
with the melted share of the pore water up to this depth. They take nothing back in, and at most
the liquid water of the outer shell above the smallest porosity and the water that flows in.

# Arguments
- `s`: shells; `pf` changes
- `geo`: result of [`_shell_geometry`](@ref) before the reaction of the step
- `freed`: water that the reaction frees in each shell [m^3]
- `dt_s`: time step [s]

# Returns
- `NamedTuple`: `moved`, the volume that leaves each shell outwards [m^3], negative for a flow to
  the centre; `vented`, the volume that leaves through the vents [m^3]

# Raises
- `ErrorException`: If the flow leaves a shell with less water than the smallest porosity holds.
"""
function _drain_shells!(
    s::HydrousShells,
    geo,
    freed::Vector{Float64},
    dt_s::Float64;
    k_rock::Float64,
    phi_init::Float64,
    k_vent::Float64,
    eta::Float64,
    vent_depth::Float64,
    P_vent::Float64,
)
    Nr = length(s.n)
    (; phi, volume, rf, rc, A, g, P) = geo
    mobility(p) = begin
        ph = max(p, HYD_PHIMIN)
        k_rock * (ph / phi_init)^3 * ((1.0 - phi_init) / (1.0 - ph))^2 / MU_FLUID_HYD
    end
    m = mobility.(phi)
    G = [
        A[i] / ((rf[i + 1] - rc[i]) / m[i] + (rc[i + 1] - rf[i + 1]) / m[i + 1]) for
        i in 1:(Nr - 1)
    ]
    depth = rf[Nr + 1] - rc[Nr]
    # Unknown is the pressure above the one of water at rest, so water at rest does not flow
    rest = _rest_pressure_1d(geo, P_vent)
    liquid = s.T .> T_FREEZE_HYD
    # Share of each shell that the vents reach
    reach = clamp.((rf[2:end] .- (rf[end] - vent_depth)) ./ diff(rf), 0.0, 1.0)
    melted = sum(reach .* s.pores .* liquid) / sum(reach .* s.pores)
    C_vent = melted * k_vent * A[Nr] / (MU_FLUID_HYD * depth)

    solid = s.n .* ((1.0 .- s.XW) .* V_DRY_HYD .+ s.XW .* V_WET_HYD)
    least = solid .* (HYD_PHIMIN / (1.0 - HYD_PHIMIN))
    free = s.pores .+ freed .- least
    ventable = liquid[Nr] ? max(free[Nr], 0.0) : 0.0
    storage = max.(phi, HYD_PHIMIN) .* (BETA_SOLID_HYD + BETA_FLUID_HYD) .* volume ./ dt_s
    closing = [
        phi[i] > 1.01 * HYD_PHIMIN ? phi[i] * volume[i] / (eta * (1.0 - phi[i])) : 0.0 for
        i in 1:Nr
    ]
    diagonal = storage .+ closing
    rhs = storage .* (s.pf .- rest) .+ closing .* (P .- rest) .+ freed ./ dt_s
    for i in 1:(Nr - 1)
        diagonal[i] += G[i]
        diagonal[i + 1] += G[i]
    end
    solve(C) = PSV._thomas(-G, vcat(diagonal[1:(Nr - 1)], diagonal[Nr] + C), -G, rhs)
    flow(p) = G .* (p[1:(Nr - 1)] .- p[2:Nr]) .* dt_s
    p = solve(C_vent)
    moved, vented = flow(p), C_vent * p[Nr] * dt_s
    if C_vent > 0.0 && vented > ventable + moved[end]
        # The vents pass on all water: the outer shell keeps no flow in its balance
        low = -copy(G)
        low[Nr - 1] = 0.0
        diag, right = copy(diagonal), copy(rhs)
        diag[Nr] -= G[Nr - 1]
        right[Nr] -= ventable / dt_s
        p = PSV._thomas(low, diag, -G, right)
        moved = flow(p)
        vented = ventable + moved[end]
    end
    if vented < 0.0
        p = solve(0.0)
        moved, vented = flow(p), 0.0
    end
    left = free .+ vcat(0.0, moved) .- vcat(moved, vented)
    all(left .> -1.0e-9 .* volume) ||
        error("A shell of the 1-D model gives off more water than it holds")
    s.pf .= p .+ rest
    return (; moved, vented)
end

"""
    _move_shell_water!(s, freed, moved, vented) -> NamedTuple

Move the pore water of the shells `s` with its heat, implicit and upwind.

# Arguments
- `s`: shells after the reaction; `pores` and `T` change
- `freed`: water that the reaction frees in each shell [m^3]
- `moved`, `vented`: result of [`_drain_shells!`](@ref)

# Returns
- `NamedTuple`: `lost`, the heat above 0 K that the vented water carries away [J], and `error`, the
  heat that the balance leaves over [J]
"""
function _move_shell_water!(
    s::HydrousShells, freed::Vector{Float64}, moved::Vector{Float64}, vented::Float64
)
    Nr = length(s.n)
    solid = s.n .* ((1.0 .- s.XW) .* V_DRY_HYD .+ s.XW .* V_WET_HYD)
    s.pores .+= freed
    C = solid .* RHOCP_SIL_REF .+ s.pores .* RHOCP_FLUID_HYD
    before = sum(C .* s.T)
    out = RHOCP_FLUID_HYD .* max.(moved, 0.0)
    back = RHOCP_FLUID_HYD .* max.(-moved, 0.0)
    T = PSV._thomas(-out, C .+ vcat(0.0, out) .+ vcat(back, 0.0), -back, C .* s.T)
    s.T .= T
    s.pores .+= vcat(0.0, moved) .- vcat(moved, vented)
    lost = RHOCP_FLUID_HYD * vented * T[Nr]
    after = sum((solid .* RHOCP_SIL_REF .+ s.pores .* RHOCP_FLUID_HYD) .* T)
    return (; lost, error=after + lost - before)
end

"""
    solve_hydrous_venting_sphere_1d(; R_p=R_PLANET_CASE, t_form_yr=1.20e6, ...) -> NamedTuple

Sphere of hydrated rock that 26Al heats, frees its bound water and loses it through vents.

Each step conducts heat and breaks down serpentine ([`_heat_shells!`](@ref)), solves the pressure
of the pore water ([`_drain_shells!`](@ref)) and moves the water with its heat
([`_move_shell_water!`](@ref)). The pore water starts at rest under its own weight.

# Arguments
- `R_p`: Planetesimal radius [m] (`> 0`).
- `t_form_yr`: Formation time after CAI condensation [yr] (`>= 0`).
- `dt_yr`: Step duration [yr] (`> 0`).
- `n_steps`: Number of steps (`>= 1`).
- `Nr`: Number of radial shells (`>= 8`).
- `XW_init`: Initial hydration fraction in `[0, 1]` [-].
- `phi_init`: Initial pore fraction in `[HYD_PHIMIN, 1)` [-].
- `k_rock`: Reference rock permeability [m^2] (`> 0`).
- `k_vent`: Permeability of the vents [m^2] (`> 0`).
- `eta`: Viscosity of the rock [Pa s] (`> 0`), `Inf` for pores that do not close.
- `vent_depth`: Depth of the rock whose liquid water the vents reach [m] (`> 0`).

# Returns
- `NamedTuple`: Profiles, peak central temperature, bound-water fractions, vented water, relative
  error of the water, and `energy_rel_error`, the heat that the balances of all steps leave over
  as a fraction of the heat of the body at the start and of the decay [-].

# Raises
- `DomainError`: If any input violates physical domain bounds.
- `ErrorException`: If the heat balance of a step does not converge, or a shell gives off more
  water than it holds above the smallest porosity.
"""
function solve_hydrous_venting_sphere_1d(;
    R_p::Float64=R_PLANET_CASE,
    t_form_yr::Float64=1.20e6,
    dt_yr::Float64=HYD_DT_YR,
    n_steps::Int=HYD_N_STEPS,
    Nr::Int=NR_HYDROUS_REFERENCE,
    XW_init::Float64=HYD_XW_INIT,
    phi_init::Float64=HYD_PHI_INIT,
    k_rock::Float64=HYD_K_ROCK_M2,
    k_vent::Float64=HYD_K_VENT_M2,
    eta::Float64=HYD_ETA_SOLID,
    vent_depth::Float64=1.5 * L_BOX_CASE / (NX_REFERENCE - 1),
)
    (isfinite(R_p) && R_p > 0.0) || throw(DomainError(R_p, "R_p must be > 0 and finite"))
    Nr >= 8 || throw(DomainError(Nr, "Nr must be >= 8"))
    (
        isfinite(dt_yr) &&
        dt_yr > 0.0 &&
        n_steps >= 1 &&
        isfinite(t_form_yr) &&
        t_form_yr >= 0.0
    ) || throw(
        DomainError(
            (dt_yr, n_steps, t_form_yr),
            "Require dt_yr > 0, n_steps >= 1, and t_form_yr >= 0",
        ),
    )
    (
        isfinite(XW_init) &&
        0.0 <= XW_init <= 1.0 &&
        isfinite(phi_init) &&
        HYD_PHIMIN <= phi_init < 1.0
    ) || throw(
        DomainError(
            (XW_init, phi_init),
            "Require XW_init in [0, 1] and phi_init in [HYD_PHIMIN, 1)",
        ),
    )
    (isfinite(k_rock) && k_rock > 0.0 && isfinite(k_vent) && k_vent > 0.0) ||
        throw(DomainError((k_rock, k_vent), "Require k_rock > 0 and k_vent > 0"))
    eta > 0.0 && vent_depth > 0.0 ||
        throw(DomainError((eta, vent_depth), "Require eta > 0 and vent_depth > 0"))

    dt_s = dt_yr * YEARLENGTH_S
    t0_s = t_form_yr * YEARLENGTH_S
    faces = range(0.0, R_p; length=Nr + 1)
    volume = (4.0 * pi / 3.0) .* diff(collect(faces) .^ 3)
    n = (1.0 - phi_init) .* volume ./ ((1.0 - XW_init) * V_DRY_HYD + XW_init * V_WET_HYD)
    s = HydrousShells(
        n, fill(XW_init, Nr), phi_init .* volume, fill(HYD_T_INIT_K, Nr), zeros(Nr)
    )
    P_vent = _venting_pressure_h2o_1d(T_AMB_CASE, 10.0)
    s.pf .= _rest_pressure_1d(_shell_geometry(s), P_vent)

    phi_fe =
        (PSV.X_FE / RHO_METAL_LIQ) /
        (PSV.X_FE / RHO_METAL_LIQ + (1.0 - PSV.X_FE) / RHO_SIL_REF)
    # Heat of the decay per mole of silicate at CAI condensation [W/mol]
    q_al_0 =
        (1.0 - phi_fe) * RHO_SIL_REF * V_DRY_HYD / (1.0 - PSV.X_FE) *
        (PSV.F_AL * PSV.RATIO_AL_L16 * PSV.E_AL / PSV.TAU_AL_S)
    M_p =
        (4.0 * pi / 3.0) * R_p^3 * ((1.0 - phi_init) * RHO_W_HYD + phi_init * RHO_FLUID_HYD)
    m_h2o_kg = M_H2O_REF / N_AVOGADRO_REF
    bound() = M_H2O_REF * sum(s.n .* s.XW)
    pore_water() = RHO_FLUID_HYD * sum(s.pores)
    M_bnd0 = bound()
    M_w0 = M_bnd0 + pore_water()
    T_max = copy(s.T)
    M_atm = M_esc = M_vented = 0.0
    supplied = energy_error = 0.0

    for step in 1:n_steps
        t_s = t0_s + (step - 1) * dt_s
        q_al = q_al_0 * exp(-t_s / PSV.TAU_AL_S) * CFV._step_decay_avg(dt_s, PSV.TAU_AL_S)
        geo = _shell_geometry(s)
        hot = _heat_shells!(s, geo, q_al .* s.n, dt_s)
        T_max .= max.(T_max, s.T)
        (; moved, vented) = _drain_shells!(
            s, geo, hot.freed, dt_s; k_rock, phi_init, k_vent, eta, vent_depth, P_vent
        )
        carried = _move_shell_water!(s, hot.freed, moved, vented)
        supplied += hot.gain
        energy_error += abs(hot.error) + abs(carried.error)
        dm = RHO_FLUID_HYD * vented
        M_vented += dm
        M_atm, dm_esc = exobase_step_1d(
            M_atm, dm / dt_s, dt_s, M_p, R_p, T_EXO_CASE, m_h2o_kg
        )
        M_esc += dm_esc
    end

    geo = _shell_geometry(s)
    M_bnd = bound()
    M_ret = M_bnd + pore_water()
    M_out = M_atm + M_esc
    kept = M_bnd0 > 0.0 ? clamp(M_bnd / M_bnd0, 0.0, 1.0) : 1.0
    scale = supplied + RHOCP_SIL_REF * sum(volume) * HYD_T_INIT_K
    return (;
        r=geo.rc,
        T=s.T,
        T_max,
        XW=s.XW,
        phi=geo.phi,
        pf=s.pf,
        T_centre_max=T_max[1],
        M_water_init=M_w0,
        M_water_retained=M_ret,
        M_vent=M_vented,
        M_vent_esc=M_out,
        M_atm_h2o=M_atm,
        M_esc_h2o=M_esc,
        f_bound_released=1.0 - kept,
        f_water_lost=1.0 - kept,
        f_water_retained=kept,
        water_rel_drift=abs(M_ret + M_out - M_w0) / M_w0,
        energy_rel_error=energy_error / scale,
    )
end

# -----------------------------------------------------------------------------
# 2-D Erebus Reservoir Accounting, Checkpoint Restart, and Controls
# -----------------------------------------------------------------------------

"""
    _spherical_thermal_lse_residual(st, coords, cfg; dt_s=st.dt) -> Float64

Compute the normalized discrete residual `||LT * T - RT||_2 / ||RT||_2` of the spherical
thermal linear system on the final step of `st`, which had the length `dt_s` [s].
"""
function _spherical_thermal_lse_residual(
    st::SimulationState, coords::GridCoordinates, cfg::SimulationConfig; dt_s::Float64=st.dt
)::Float64
    g = st.grids
    fixed = cfg.thermodynamics.surface_temperature === :fixed ? g.fixed_tk : nothing
    Ny1, Nx1 = size(g.tk1)
    RT = zeros(Float64, Ny1 * Nx1)
    LT = Erebus.assemble_thermal_lse!(
        g.tk1,
        g.RHOCP,
        g.KX,
        g.KY,
        g.HR,
        g.HA,
        g.HS,
        g.DHP,
        RT,
        dt_s;
        coords=coords,
        Q_metric=g.Q_metric,
        Q_lat=g.Q_lat_grid,
        Q_seg=g.Q_seg_grid,
        Q_fluid=g.Q_fluid_grid,
        fixed=fixed,
    )
    res = LT * vec(g.tk2) .- RT
    return sqrt(sum(abs2, res)) / max(sqrt(sum(abs2, RT)), 1.0e-60)
end

"""
    _stoichiometric_redox_oxygen_buffer(atm_d, esc_d) -> Float64

Compute net rock-buffer oxygen exchange [kg] directly from molecular stoichiometry of
outgassed and escaped gas species (`H2, CH4, NH3, H2S` donate O; `CO, CO2, SO2` withdraw O).
"""
function _stoichiometric_redox_oxygen_buffer(atm_d, esc_d)::Float64
    tot(k::Symbol) =
        (atm_d !== nothing ? Float64(get(atm_d, k, 0.0)) : 0.0) +
        (esc_d !== nothing ? Float64(get(esc_d, k, 0.0)) : 0.0)
    return M_O_REF * (
        tot(:H2) / M_H2_REF +
        2.0 * tot(:CH4) / M_CH4_REF +
        1.5 * tot(:NH3) / M_NH3_REF +
        tot(:H2S) / M_H2S_REF - tot(:CO) / M_CO_REF - 2.0 * tot(:CO2) / M_CO2_REF -
        2.0 * tot(:SO2) / M_SO2_REF
    )
end

"""
    extract_3d_volatile_inventories(st, coords, cfg) -> NamedTuple

Sum exact 3-D spherical elemental inventories (H, C, N, S, O) and iron volume across
silicate markers, pore fluid, metal alloy, graphite, atmosphere, escaped gas, and rock buffer.
"""
function extract_3d_volatile_inventories(
    st::SimulationState, coords::GridCoordinates, cfg::SimulationConfig
)
    mk = st.markers
    core = mk.core
    vg = mk.groups.volatiles
    mg = mk.groups.metal
    Am = Erebus.marker_area(coords)
    rho_sil = cfg.materials.rhosolidm[1]
    rho_met = cfg.coreformation.rho_metal
    rho_fl = cfg.materials.rhofluidm[2]

    sil_H = 0.0
    pore_H = 0.0
    sil_C = 0.0
    gr_C = 0.0
    sil_N = 0.0
    sil_S = 0.0
    sil_O = 0.0
    pore_O = 0.0
    met_H = 0.0
    met_C = 0.0
    met_N = 0.0
    met_S = 0.0
    fe_vol = 0.0

    @inbounds for m in 1:length(mk)
        core.tm[m] < 3 || continue
        w_pores = Am * core.w3d_m[m]
        # Volume of silicate and metal; the pores hold neither
        w = core.n_rock_m[m] * Erebus.VDˢ + core.v_metal_m[m]
        cfg.geometry.spherical_flow || (w *= core.w3d_m[m])
        xf = mg.Xfe_bulk[m]
        fe_vol += xf * w
        ms = rho_sil * (1.0 - xf) * w
        mm = rho_met * xf * w
        mpore = rho_fl * core.phim[m] * w_pores
        m_h2o_sil = (vg.XH2Om[m] * 0.01) * ms
        sil_H += m_h2o_sil * (2.0 * M_H_REF / M_H2O_REF)
        sil_O += m_h2o_sil * (M_O_REF / M_H2O_REF)
        pore_H += mpore * (2.0 * M_H_REF / M_H2O_REF)
        pore_O += mpore * (M_O_REF / M_H2O_REF)
        sil_C += (vg.XCm[m] * 1.0e-6) * ms
        gr_C += vg.X_graphite_m[m] * ms
        sil_N += (vg.XNm[m] * 1.0e-6) * ms
        sil_S += (vg.XSm[m] * 1.0e-6) * ms
        met_H += (mg.Xfe_H_m[m] * 1.0e-6) * mm
        met_C += (mg.Xfe_C_m[m] * 1.0e-6) * mm
        met_N += (mg.Xfe_N_m[m] * 1.0e-6) * mm
        met_S += (mg.Xfe_S_m[m] * 1.0e-6) * mm
    end

    atm_d = st.atm !== nothing ? st.atm.M_atm : st.accumulators.M_atm_species
    esc_d = st.atm !== nothing ? st.atm.M_escaped : st.accumulators.M_escaped_species
    el_a = if atm_d !== nothing
        _elem_from_species_dict(atm_d)
    else
        (; H=0.0, C=0.0, N=0.0, S=0.0, O=0.0)
    end
    el_e = if esc_d !== nothing
        _elem_from_species_dict(esc_d)
    else
        (; H=0.0, C=0.0, N=0.0, S=0.0, O=0.0)
    end
    m_gr_atm = st.atm !== nothing ? st.atm.m_graphite : 0.0
    dO_buf = st.atm !== nothing ? st.atm.dO_buffer : 0.0
    dO_stoich = _stoichiometric_redox_oxygen_buffer(atm_d, esc_d)
    atm_tot = atm_d !== nothing ? sum(values(atm_d)) : 0.0
    esc_tot = esc_d !== nothing ? sum(values(esc_d)) : 0.0

    return (;
        H=sil_H + pore_H + met_H + el_a.H + el_e.H,
        C=sil_C + gr_C + m_gr_atm + met_C + el_a.C + el_e.C,
        N=sil_N + met_N + el_a.N + el_e.N,
        S=sil_S + met_S + el_a.S + el_e.S,
        O=sil_O + pore_O + met_H * (M_O_REF / (2.0 * M_H_REF)) + el_a.O + el_e.O + dO_buf,
        dO_buf,
        dO_stoich,
        fe_vol,
        sil_H,
        pore_H,
        met_H,
        met_C,
        met_N,
        met_S,
        gr_C=gr_C + m_gr_atm,
        out_H=el_a.H + el_e.H,
        out_C=el_a.C + el_e.C,
        out_N=el_a.N + el_e.N,
        out_S=el_a.S + el_e.S,
        atm_tot,
        esc_tot,
    )
end

"""
    run_volatile_case_2d(cfg; ref=nothing) -> NamedTuple

Run coupled 2-D `Erebus.simulation_loop(cfg)` and extract 3-D volatile closure drifts,
core radius, radial shell profiles, and reservoir fractions against 1-D `ref` (or `ref=:none`).

The default reference takes the accepted steps of the run. Metal takes carbon from the melt, and
the melt loses it to the gas, one after the other in each step, so the carbon that reaches the
gas depends on the steps in both models.

# Arguments
- `cfg`: Coupled `SimulationConfig`.
- `ref`: Precomputed 1-D reference NamedTuple, `nothing` to compute from `cfg`, or `:none` for control runs.

# Returns
- `NamedTuple`: 2-D inventories, conservation drifts, binned profiles, and optional 1-D reference fields.

# Raises
- `ArgumentError`: If `ref === nothing` and `cfg` disables `atmosphere.active` or `volatiles.graphite_saturation`.
"""
function run_volatile_case_2d(cfg::SimulationConfig; ref=nothing)
    if ref === nothing
        cfg.atmosphere.active || throw(
            ArgumentError("Default 1-D reference requires cfg.atmosphere.active == true"),
        )
        cfg.volatiles.graphite_saturation || throw(
            ArgumentError(
                "2-D vent_and_degas uses default graphite_saturation=true; pass ref=:none or test 0-D routine",
            ),
        )
    end

    inv0, coords = mktempdir() do d0
        st0, c0, _, tel0, _ = Erebus.init_simulation(cfg; output_path=d0)
        tel0 !== nothing && close(tel0)
        return extract_3d_volatile_inventories(st0, c0, cfg), c0
    end

    st, warn_log, dt_last_yr, steps_yr = mktempdir() do d
        s, w = CFV._quiet(() -> simulation_loop(cfg; output_path=d))
        head, rows... = readlines(joinpath(d, cfg.output.telemetry_file))
        col = findfirst(==("dt_yr"), split(head, ','))
        dts = [parse(Float64, split(row, ',')[col]) for row in rows]
        length(dts) == s.timestep ||
            error("the telemetry holds $(length(dts)) of $(s.timestep) steps")
        return s, w, last(dts), round.(dts; sigdigits=8)
    end
    n_sub_caps = occursin("CFL subcycling reached max_subcycles", warn_log) ? 1 : 0
    PSV.check_run_clock(st, cfg)

    ref_1d = if ref === nothing
        solve_volatile_planetesimal_1d(;
            R_p=cfg.geometry.rplanet,
            t_form_yr=cfg.time.start_time,
            steps_yr,
            Xfe_init=cfg.coreformation.Xfe_bulk,
            delta_IW=cfg.volatiles.fO2_delta_IW,
            initial_water_wtpct=cfg.volatiles.initial_water_wtpct,
            initial_carbon_ppm=cfg.volatiles.initial_carbon_ppm,
            initial_nitrogen_ppm=cfg.volatiles.initial_nitrogen_ppm,
            initial_sulfur_ppm=cfg.volatiles.initial_sulfur_ppm,
            metal_partition_active=cfg.metal_partition.active,
            magma_degassing_active=cfg.magma_degassing.active,
            graphite_saturation=cfg.volatiles.graphite_saturation,
            crossover_active=cfg.atmosphere.crossover_active,
            escape_active=cfg.escape.active,
            percolation_active=cfg.coreformation.percolation_active,
            settling_active=cfg.coreformation.settling_active,
            k_metal_ref=cfg.coreformation.k_metal_ref,
            max_subcycles=cfg.coreformation.max_subcycles,
        )
    elseif ref === :none
        nothing
    else
        ref
    end

    inv1 = extract_3d_volatile_inventories(st, coords, cfg)
    # Total H conservation includes all 5 reservoirs (silicate + pore + metal + atmosphere + escaped);
    # O stoichiometric drift checks accumulated dO_buffer directly against gas species stoichiometry.
    closure_H_drift = inv0.H > 0.0 ? abs(inv1.H - inv0.H) / inv0.H : 0.0
    closure_C_drift = inv0.C > 0.0 ? abs(inv1.C - inv0.C) / inv0.C : 0.0
    closure_N_drift = inv0.N > 0.0 ? abs(inv1.N - inv0.N) / inv0.N : 0.0
    closure_S_drift = inv0.S > 0.0 ? abs(inv1.S - inv0.S) / inv0.S : 0.0
    closure_O_drift = inv0.O > 0.0 ? abs(inv1.dO_buf - inv1.dO_stoich) / inv0.O : 0.0
    iron_drift = inv0.fe_vol > 0.0 ? abs(inv1.fe_vol - inv0.fe_vol) / inv0.fe_vol : 0.0

    Nx = cfg.grid.Nx
    dx = cfg.grid.xsize / (Nx - 1)
    xc = yc = cfg.grid.xsize / 2.0
    R_p = cfg.geometry.rplanet
    mk = st.markers
    rock = findall(<(3), mk.core.tm)
    r_m = hypot.(mk.core.xm[rock] .- xc, mk.core.ym[rock] .- yc)
    rc_b, t_bin = PSV.radial_bin_medians(r_m, mk.core.tkm[rock], R_p, dx / 2)
    _, xfe_bin = PSV.radial_bin_medians(r_m, mk.groups.metal.Xfe_bulk[rock], R_p, dx / 2)
    _, xh2o_bin = PSV.radial_bin_medians(r_m, mk.groups.volatiles.XH2Om[rock], R_p, dx / 2)
    _, xc_bin = PSV.radial_bin_medians(r_m, mk.groups.volatiles.XCm[rock], R_p, dx / 2)

    # The state already holds the next time step where the temperature limit cut the last one
    dt_s = dt_last_yr * cfg.time.yearlength
    energy_res = _spherical_thermal_lse_residual(st, coords, cfg; dt_s)

    f_core_H = inv0.sil_H > 0.0 ? inv1.met_H / inv0.sil_H : 0.0
    f_core_C = inv0.C > 0.0 ? inv1.met_C / inv0.C : 0.0
    f_core_N = inv0.N > 0.0 ? inv1.met_N / inv0.N : 0.0
    f_core_S = inv0.S > 0.0 ? inv1.met_S / inv0.S : 0.0
    f_outgas_H = inv0.sil_H > 0.0 ? inv1.out_H / inv0.sil_H : 0.0
    f_outgas_C = inv0.C > 0.0 ? inv1.out_C / inv0.C : 0.0
    f_outgas_N = inv0.N > 0.0 ? inv1.out_N / inv0.N : 0.0
    f_outgas_S = inv0.S > 0.0 ? inv1.out_S / inv0.S : 0.0
    f_graphite_C = inv0.C > 0.0 ? inv1.gr_C / inv0.C : 0.0
    outgas_tot = inv1.atm_tot + inv1.esc_tot
    esc_frac_total = outgas_tot > 0.0 ? inv1.esc_tot / outgas_tot : 0.0

    p_part = Dict{Symbol,Float64}()
    if st.atm !== nothing && st.atm.P_surf > 0.0
        n_tot = sum(get(st.atm.M_atm, s, 0.0) / SPECIES_MOLAR_KG[s] for s in SPECIES_ORDER)
        if n_tot > 0.0
            for s in SPECIES_ORDER
                p_part[s] =
                    (get(st.atm.M_atm, s, 0.0) / SPECIES_MOLAR_KG[s]) / n_tot *
                    st.atm.P_surf
            end
        end
    end

    nan_or(fn) = ref_1d === nothing ? NaN : fn(ref_1d)
    return (;
        dx,
        n_steps=length(steps_yr),
        steps_yr,
        rcore=st.accumulators.rcore,
        rcore_ref=nan_or(r -> r.r_core_m),
        T_centre=t_bin[1],
        T_centre_ref=nan_or(r -> r.T[1]),
        f_core_H,
        f_core_H_ref=nan_or(r -> r.f_core_H),
        f_core_C,
        f_core_C_ref=nan_or(r -> r.f_core_C),
        f_core_N,
        f_core_N_ref=nan_or(r -> r.f_core_N),
        f_core_S,
        f_core_S_ref=nan_or(r -> r.f_core_S),
        f_outgas_H,
        f_outgas_H_ref=nan_or(r -> r.f_outgas_H),
        f_outgas_C,
        f_outgas_C_ref=nan_or(r -> r.f_outgas_C),
        f_outgas_N,
        f_outgas_N_ref=nan_or(r -> r.f_outgas_N),
        f_outgas_S,
        f_outgas_S_ref=nan_or(r -> r.f_outgas_S),
        f_retained_H=1.0 - f_outgas_H,
        f_retained_H_ref=nan_or(r -> r.f_retained_H),
        f_graphite_C,
        f_graphite_C_ref=nan_or(r -> r.f_graphite_C),
        esc_frac_total,
        esc_frac_total_ref=nan_or(r -> r.esc_frac_total),
        closure_H_drift,
        closure_C_drift,
        closure_N_drift,
        closure_S_drift,
        closure_O_drift,
        iron_inventory_drift=iron_drift,
        energy_lse_residual=energy_res,
        enthalpy_residual_ref=nan_or(r -> r.enthalpy_residual),
        n_subcycle_caps=n_sub_caps,
        r_bin=rc_b,
        T_bin=t_bin,
        Xfe_bin=xfe_bin,
        XH2O_bin=xh2o_bin,
        XC_bin=xc_bin,
        M_atm_species=st.atm !== nothing ? copy(st.atm.M_atm) : Dict{Symbol,Float64}(),
        M_esc_species=st.atm !== nothing ? copy(st.atm.M_escaped) : Dict{Symbol,Float64}(),
        P_partial=p_part,
        ref_1d,
    )
end

"""
    bound_water_share(m_start, m_end) -> Float64

Share of the bound water `m_start` [kg] that is left as `m_end` [kg]; 1 for rock that has none at
both times, and `Inf` for rock that starts without bound water and gets some. A negative or
non-finite mass is a `DomainError`.
"""
function bound_water_share(m_start::Real, m_end::Real)::Float64
    for m in (m_start, m_end)
        isfinite(m) && m >= 0.0 ||
            throw(DomainError(m, "a mass of water must be finite and >= 0"))
    end
    iszero(m_start) && return iszero(m_end) ? 1.0 : Inf
    return m_end / m_start
end

"""
    hydrous_water_budget(st) -> NamedTuple

Water of the 3-D body of a hydrous run [kg], from its rock markers and its gas.

# Arguments
- `st`: `SimulationState` of a run of `make_hydrous_venting_config`.

# Returns
- `NamedTuple`: `bnd` (bound in the minerals), `por` (in the pores), `retained` (both), `out`
  (atmosphere and space), `total` (all of them) and `added`, the part of `total` that the limits of
  the porosity have added since the start [kg].
"""
function hydrous_water_budget(st::SimulationState)
    V_D = M_D_HYD / RHO_SIL_REF
    V_W = (M_D_HYD + M_H2O_REF) / RHO_W_HYD
    core = st.markers.core
    bnd = 0.0
    por = 0.0
    # A marker keeps its amount of rock, so its water follows from the composition and porosity
    @inbounds for m in 1:length(st.markers)
        core.tm[m] < 3 || continue
        ph = core.phim[m]
        xw = clamp(core.XWsolidm[m], 0.0, 1.0)
        v_mol = (1.0 - xw) * V_D + xw * V_W
        bnd += core.n_rock_m[m] * xw * M_H2O_REF
        por += RHO_FLUID_HYD * core.n_rock_m[m] * v_mol * ph / (1.0 - ph)
    end
    acc = st.accumulators
    out = acc.M_atm_total + acc.M_escaped_total
    added = acc.water_budget.cutoff
    return (; bnd, por, retained=bnd + por, out, total=bnd + por + out, added)
end

"""
    hydrous_water_drift(start, now) -> Float64

Relative change of the water sum between 2 budgets of `hydrous_water_budget` that the porosity
limits do not explain. It tests the transport of the water.

# Arguments
- `start`, `now`: Budgets at the start and at the end of a run [kg].

# Returns
- `Float64`: `|(now.total - now.added) - (start.total - start.added)| / start.total` [-].

# Throws
- `DomainError`: If the water at the start is not positive and finite.
"""
function hydrous_water_drift(start, now)::Float64
    given = _start_water(start)
    return abs((now.total - start.total) - (now.added - start.added)) / given
end

"""
    hydrous_water_added(start, now) -> Float64

Water that the limits of the porosity added between 2 budgets of `hydrous_water_budget`, as a share
of all water at the start. This water comes from the code and not from the rock.

# Arguments
- `start`, `now`: Budgets at the start and at the end of a run [kg].

# Returns
- `Float64`: `(now.added - start.added) / start.total` [-], negative if the limits removed water.

# Throws
- `DomainError`: If the water at the start is not positive and finite.
"""
function hydrous_water_added(start, now)::Float64
    return (now.added - start.added) / _start_water(start)
end

"Water at the start of a budget [kg]; a `DomainError` if it is not positive and finite."
function _start_water(start)::Float64
    isfinite(start.total) && start.total > 0.0 ||
        throw(DomainError(start.total, "The water at the start must be > 0 and finite"))
    return start.total
end

"""
    run_hydrous_venting_case_2d(cfg) -> NamedTuple

Run 2-D sub-solidus hydrous serpentine dehydration + Darcy venting `cfg` and check 3-D
water mass drift (bound + pore + atmospheric + escaped H2O, less the water that the porosity limits
add) against the 1-D sphere.

The run stops after the first step that reaches the duration of `cfg`, up to 1 step late. The central
temperature and the bound water are the 2-D values at the last step less the change that the 1-D
sphere has between the duration and this step. Their difference to the 1-D values at the duration is
then the difference of the 2 models at the time of the last step.

# Arguments
- `cfg`: Hydrous `SimulationConfig` of `make_hydrous_venting_config`, whose end time lies 1 yr before
  the full duration.

# Returns
- `NamedTuple`: Central temperature, bound-water fractions, vented mass, and 3-D water drift;
  `M_water_added` [kg] and `water_added_share` [-], the water that the porosity limits added;
  `T_centre_last`, `f_water_retained_last` and `t_last_yr`, the temperature, bound-water fraction
  and time after formation at the last step; `M_vent_ref`, the vented mass of the 1-D sphere [kg] at
  the last step. The fractions are not cut to 0 to 1, so no error of the budget is hidden.
"""
function run_hydrous_venting_case_2d(cfg::SimulationConfig)
    duration_yr = round(cfg.time.endtime + 1.0 - cfg.time.start_time; digits=3)
    n_ref_steps = max(1, round(Int, duration_yr / cfg.time.dt_initial))
    sphere(t_yr) = solve_hydrous_venting_sphere_1d(;
        R_p=cfg.geometry.rplanet,
        t_form_yr=cfg.time.start_time,
        dt_yr=t_yr / n_ref_steps,
        n_steps=n_ref_steps,
        XW_init=cfg.materials.XWsolidm_init[1],
        phi_init=cfg.thermodynamics.phim0,
        k_rock=cfg.materials.kphim0[1],
        k_vent=cfg.venting.k_vent,
        vent_depth=1.5 * cfg.grid.xsize / (cfg.grid.Nx - 1),
    )
    ref_1d = sphere(duration_yr)

    w0, coords = mktempdir() do d0
        st0, c0, _, tel0, _ = Erebus.init_simulation(cfg; output_path=d0)
        tel0 !== nothing && close(tel0)
        return hydrous_water_budget(st0), c0
    end

    st, _ = mktempdir() do d
        return CFV._quiet(() -> simulation_loop(cfg; output_path=d))
    end
    t_fin_yr = st.timesum / YEARLENGTH_S
    if t_fin_yr < cfg.time.endtime * (1.0 - 1.0e-5) ||
        t_fin_yr > cfg.time.endtime + cfg.time.dt_longest * 1.01
        error(
            "Hydrous 2-D run finished at $(t_fin_yr) yr outside [$(cfg.time.endtime), $(cfg.time.endtime + cfg.time.dt_longest)] yr (step $(st.timestep)/$(cfg.time.n_steps))",
        )
    end
    w1 = hydrous_water_budget(st)

    Nx = cfg.grid.Nx
    dx = cfg.grid.xsize / (Nx - 1)
    xc = yc = cfg.grid.xsize / 2.0
    R_p = cfg.geometry.rplanet
    rock = findall(<(3), st.markers.core.tm)
    r_m = hypot.(st.markers.core.xm[rock] .- xc, st.markers.core.ym[rock] .- yc)
    _, t_bin = PSV.radial_bin_medians(r_m, st.markers.core.tkm[rock], R_p, dx / 2)
    energy_res = _spherical_thermal_lse_residual(st, coords, cfg)

    t_last_yr = t_fin_yr - cfg.time.start_time
    late = sphere(t_last_yr)
    f_last = bound_water_share(w0.bnd, w1.bnd)
    f_ret = f_last - (late.f_water_retained - ref_1d.f_water_retained)
    f_rel = 1.0 - f_ret
    return (;
        dx,
        T_centre=t_bin[1] - (late.T[1] - ref_1d.T[1]),
        T_centre_last=t_bin[1],
        f_water_retained_last=f_last,
        t_last_yr,
        T_centre_ref=ref_1d.T[1],
        f_bound_released=f_rel,
        f_bound_released_ref=ref_1d.f_bound_released,
        f_water_lost=f_rel,
        f_water_lost_ref=ref_1d.f_bound_released,
        f_water_retained=f_ret,
        f_water_retained_ref=ref_1d.f_water_retained,
        M_vent_esc=w1.out,
        M_vent_ref=late.M_vent,
        M_rock_loss=w0.retained - w1.retained,
        water_drift=hydrous_water_drift(w0, w1),
        water_added_share=hydrous_water_added(w0, w1),
        M_water_added=w1.added - w0.added,
        energy_lse_residual=energy_res,
        ref_1d,
    )
end

"""
    evaluate_checkpoint_restart_parity(; Nx=21, n_steps=38, split_step=30, early_step=20) -> NamedTuple

Verify that an uninterrupted 2-D volatile + core-partitioning + degassing + graphite + escape
run matches a run restarted from `output_00030.jld2` to `<= 1.0e-13` across all elemental,
iron, graphite, atmospheric, and escaped reservoirs, executes only the remaining `n_steps - split_step`
steps, and detects a tampered step-30 checkpoint holding the step-20 state.
"""
function evaluate_checkpoint_restart_parity(;
    Nx::Int=21, n_steps::Int=38, split_step::Int=30, early_step::Int=20
)
    kw = (;
        fixed_steps=true,
        dt_yr=15_000.0,
        delta_IW=-6.5,
        initial_carbon_ppm=80_000.0,
        Xfe_bulk=0.04,
        escape_active=true,
        output_mode=:both,
        savematstep=10,
    )
    cfg_full = make_volatile_case_config(; Nx=Nx, n_steps=n_steps, kw...)
    cfg_half = make_volatile_case_config(; Nx=Nx, n_steps=split_step, kw...)

    inv0, inv_mid, inv_full, inv_rst, inv_tampered, step_mid, step_end, step_wrg, resumed_steps = mktempdir() do dir
        d_full = mkpath(joinpath(dir, "full"))
        d_half = mkpath(joinpath(dir, "half"))
        d_rst = mkpath(joinpath(dir, "rst_run"))
        d_wrg = mkpath(joinpath(dir, "wrg_run"))
        st0, c0, _, tel0, _ = Erebus.init_simulation(
            cfg_full; output_path=joinpath(dir, "init")
        )
        tel0 !== nothing && close(tel0)
        i0 = extract_3d_volatile_inventories(st0, c0, cfg_full)

        st_f, _ = CFV._quiet(() -> simulation_loop(cfg_full; output_path=d_full))
        st_m, _ = CFV._quiet(() -> simulation_loop(cfg_half; output_path=d_half))
        ckpt_path = joinpath(d_half, @sprintf("output_%05d.jld2", split_step))
        isfile(ckpt_path) || error("Expected midpoint checkpoint file $ckpt_path")
        early_path = joinpath(d_half, @sprintf("output_%05d.jld2", early_step))
        isfile(early_path) || error("Expected early checkpoint file $early_path")

        # Tampered negative control: early-step physical state stamped as split_step, run to step n_steps
        tampered_path = joinpath(dir, @sprintf("tampered_%05d.jld2", split_step))
        raw_early = JLD2.load(early_path)
        raw_early["timestep"] = split_step
        JLD2.save(tampered_path, raw_early)

        st_r, _ = CFV._quiet(
            () -> simulation_loop(cfg_full; output_path=d_rst, restart_from=ckpt_path)
        )
        tel_lines = count(!isempty, eachline(joinpath(d_rst, "telemetry.csv"))) - 1
        st_w, _ = CFV._quiet(
            () -> simulation_loop(cfg_full; output_path=d_wrg, restart_from=tampered_path)
        )
        coords = GridCoordinates(cfg_full.grid)
        return (
            i0,
            extract_3d_volatile_inventories(st_m, coords, cfg_full),
            extract_3d_volatile_inventories(st_f, coords, cfg_full),
            extract_3d_volatile_inventories(st_r, coords, cfg_full),
            extract_3d_volatile_inventories(st_w, coords, cfg_full),
            st_m.timestep,
            st_r.timestep,
            st_w.timestep,
            tel_lines,
        )
    end

    drifts = (
        abs(inv_rst.H - inv_full.H) / max(inv_full.H, 1.0),
        abs(inv_rst.C - inv_full.C) / max(inv_full.C, 1.0),
        abs(inv_rst.N - inv_full.N) / max(inv_full.N, 1.0),
        abs(inv_rst.S - inv_full.S) / max(inv_full.S, 1.0),
        abs(inv_rst.O - inv_full.O) / max(inv_full.O, 1.0),
        abs(inv_rst.fe_vol - inv_full.fe_vol) / max(inv_full.fe_vol, 1.0),
        abs(inv_rst.met_C - inv_full.met_C) / max(inv_full.met_C, 1.0),
        abs(inv_rst.out_H - inv_full.out_H) / max(inv_full.out_H, 1.0),
        abs(inv_rst.gr_C - inv_full.gr_C) / max(inv_full.gr_C, 1.0),
        abs(inv_rst.atm_tot - inv_full.atm_tot) / max(inv_full.atm_tot, 1.0),
        abs(inv_rst.esc_tot - inv_full.esc_tot) / max(inv_full.esc_tot, 1.0),
    )
    tampered_diff = max(
        abs(inv_tampered.out_H - inv_full.out_H) / max(inv_full.out_H, 1.0),
        abs(inv_tampered.met_C - inv_full.met_C) / max(inv_full.met_C, 1.0),
        abs(inv_tampered.gr_C - inv_full.gr_C) / max(inv_full.gr_C, 1.0),
    )

    return (;
        max_rel_drift=maximum(drifts),
        wrong_ckpt_rel_diff=tampered_diff,
        step_mid,
        step_end,
        step_wrg,
        resumed_steps,
        init_C=inv0.C,
        init_H=inv0.sil_H,
        met_C_mid=inv_mid.met_C,
        out_H_mid=inv_mid.out_H,
        gr_C_mid=inv_mid.gr_C,
        esc_mid=inv_mid.esc_tot,
        met_C_final=inv_rst.met_C,
        out_H_final=inv_rst.out_H,
        gr_C_final=inv_rst.gr_C,
        esc_final=inv_rst.esc_tot,
        elem_closure_rel_drift=(;
            H=abs(inv_rst.H - inv0.H) / inv0.H,
            C=abs(inv_rst.C - inv0.C) / inv0.C,
            N=abs(inv_rst.N - inv0.N) / inv0.N,
            S=abs(inv_rst.S - inv0.S) / inv0.S,
            O=abs(inv_rst.dO_buf - inv_rst.dO_stoich) / inv0.O,
        ),
    )
end

"""
    evaluate_discrimination_controls(; Nx=29, Nx_graphite=41) -> NamedTuple

Evaluate the 5 one-switch-off controls across 2-D `Erebus.jl` runs and 0-D magma-ocean
equilibrium (`graphite_saturation = false`, since 2-D `vent_and_degas` applies `true`).

# Arguments
- `Nx`: Nodes per side of the controls.
- `Nx_graphite`: Nodes per side of the run with graphite, whose share needs finer cells.

# Returns
- `NamedTuple`: Reservoirs of the baseline (with its 1-D reference) and of each control.
"""
function evaluate_discrimination_controls(; Nx::Int=29, Nx_graphite::Int=41)
    tf_ctrl = 0.20e6
    cfg_base = make_volatile_case_config(; Nx=Nx, t_form_yr=tf_ctrl)
    base = run_volatile_case_2d(cfg_base; ref=:none)
    ref_base = solve_volatile_planetesimal_1d(;
        Nr=120, t_form_yr=tf_ctrl, steps_yr=base.steps_yr
    )
    no_mp = run_volatile_case_2d(
        make_volatile_case_config(; Nx=Nx, t_form_yr=tf_ctrl, metal_partition_active=false);
        ref=:none,
    )
    no_dg = run_volatile_case_2d(
        make_volatile_case_config(; Nx=Nx, t_form_yr=tf_ctrl, magma_degassing_active=false);
        ref=:none,
    )
    # Ultra-reduced closed atmosphere (IW-6.5, high C) triggers NIST-JANAF graphite saturation in 2-D and 1-D
    graphite_kw = (;
        t_form_yr=tf_ctrl,
        delta_IW=-6.5,
        initial_carbon_ppm=25_000.0,
        metal_partition_active=false,
        escape_active=false,
        graphite_saturation=true,
    )
    cfg_gr = make_volatile_case_config(; Nx=Nx_graphite, graphite_kw...)
    gr_sat = run_volatile_case_2d(cfg_gr; ref=:none)
    ref_gr = solve_volatile_planetesimal_1d(;
        Nr=120, graphite_kw..., steps_yr=gr_sat.steps_yr
    )
    # Direct 0-D Erebus magma-ocean equilibrium control comparing graphite_saturation=false vs true
    R_emb = 1.5e6
    g_emb = 1.62
    M_melt_emb = 3.5e22
    M_C_emb = 1.2e20
    mo_gr_on = Erebus.solve_magma_ocean_volatile_partitioning(
        M_melt_emb,
        1.2e19,
        M_C_emb,
        1.5e18,
        2.5e19,
        R_emb,
        g_emb,
        1650.0,
        -3.5;
        graphite_saturation=true,
    )
    mo_gr_off = Erebus.solve_magma_ocean_volatile_partitioning(
        M_melt_emb,
        1.2e19,
        M_C_emb,
        1.5e18,
        2.5e19,
        R_emb,
        g_emb,
        1650.0,
        -3.5;
        graphite_saturation=false,
    )
    no_cr = run_volatile_case_2d(
        make_volatile_case_config(; Nx=Nx, t_form_yr=tf_ctrl, crossover_active=false);
        ref=:none,
    )
    red_m3 = run_volatile_case_2d(
        make_volatile_case_config(;
            Nx=Nx, t_form_yr=tf_ctrl, delta_IW=-3.0, escape_active=false
        );
        ref=:none,
    )
    ox_p3p5 = run_volatile_case_2d(
        make_volatile_case_config(;
            Nx=Nx, t_form_yr=tf_ctrl, delta_IW=3.5, escape_active=false
        );
        ref=:none,
    )

    heavy_sp = (:H2O, :CO, :CO2, :CH4, :N2, :NH3, :H2S, :S2, :SO2)
    m_esc_heavy_base = sum(get(base.M_esc_species, s, 0.0) for s in heavy_sp)
    m_out_heavy_base = sum(
        get(base.M_atm_species, s, 0.0) + get(base.M_esc_species, s, 0.0) for s in heavy_sp
    )
    m_esc_heavy_nocr = sum(get(no_cr.M_esc_species, s, 0.0) for s in heavy_sp)
    M_esc_heavy_ref = sum(get(ref_base.M_escaped, s, 0.0) for s in heavy_sp)
    M_outgas_heavy_ref =
        M_esc_heavy_ref + sum(get(ref_base.M_atm, s, 0.0) for s in heavy_sp)

    return (;
        baseline=(;
            f_core_C=base.f_core_C,
            f_outgas_H=base.f_outgas_H,
            f_graphite_C=gr_sat.f_graphite_C,
            f_graphite_C_ref=ref_gr.f_graphite_C,
            mo_f_graphite_C=mo_gr_on.M_graphite / M_C_emb,
            P_CO_Pa=mo_gr_on.p_i[:CO],
            M_esc_heavy=m_esc_heavy_base,
            M_outgas_heavy=m_out_heavy_base,
            M_esc_heavy_ref,
            M_outgas_heavy_ref,
        ),
        no_metal_part=(; f_core_C=no_mp.f_core_C, f_core_S=no_mp.f_core_S),
        no_degas=(; f_outgas_H=no_dg.f_outgas_H),
        no_graphite=(;
            f_graphite_C=mo_gr_off.M_graphite / M_C_emb, P_CO_Pa=mo_gr_off.p_i[:CO]
        ),
        no_crossover=(;
            M_esc_heavy=m_esc_heavy_nocr, M_esc_H2=get(no_cr.M_esc_species, :H2, 0.0)
        ),
        reduced_iwm3=(;
            co_to_co2=get(red_m3.P_partial, :CO, 0.0) /
                      max(get(red_m3.P_partial, :CO2, 0.0), 1.0e-30),
            h2_to_h2o=get(red_m3.P_partial, :H2, 0.0) /
                      max(get(red_m3.P_partial, :H2O, 0.0), 1.0e-30),
        ),
        oxidized_iwp3p5=(;
            co2_to_co=get(ox_p3p5.P_partial, :CO2, 0.0) /
                      max(get(ox_p3p5.P_partial, :CO, 0.0), 1.0e-30),
            h2_to_h2o=get(ox_p3p5.P_partial, :H2, 0.0) /
                      max(get(ox_p3p5.P_partial, :H2O, 0.0), 1.0e-30),
        ),
    )
end

# -----------------------------------------------------------------------------
# Live CI Benchmark, Metric Tolerances, and Suite Record Reproducibility
# -----------------------------------------------------------------------------

"""
    _suite_entry_for_metric(id) -> Union{Nothing,Tuple}

Return the `SUITE_CASES` tuple that defines metric `id`, or `nothing` for live-only CI metrics.
"""
function _suite_entry_for_metric(id::AbstractString)
    for entry in SUITE_CASES
        id in suite_case_metrics(entry) && return entry
    end
    return nothing
end

"""
    metric_nx(id) -> Int

Extract grid resolution `Nx` for metric identifier `id`, returning `0` for `*_1d` metrics
and looking up the defining `SUITE_CASES` entry when present.
"""
function metric_nx(id::AbstractString)::Int
    endswith(id, "_1d") && return 0
    m = match(r"_nx(\d+)$", id)
    m !== nothing && return parse(Int, m.captures[1])
    entry = _suite_entry_for_metric(id)
    entry !== nothing && return entry[3]
    return NX_REFERENCE
end

"""
    metric_units(id) -> String

Return physical units string for validation metric `id`.
"""
function metric_units(id::AbstractString)::String
    startswith(id, "core_radius_") && return "m"
    (startswith(id, "centre_t_final_") || startswith(id, "hyd_centre_t_final_")) &&
        return "K"
    startswith(id, "hyd_water_added_kg_") && return "kg"
    return "dimensionless"
end

"""
    escaped_share_limit(id) -> Float64

Limit [-] of the escaped share `id`: 50, 25 and 15 percent of its pinned 1-D value for 33, 65 and 129
nodes. The bodies of the radius sweep have 65 nodes.

A limit in proportion to the 1-D value never exceeds half of it, so a run without escape fails on
every grid. The limits grow with the cell size, as the error of the grid does.

# Arguments
- `id`: Metric identifier that starts with `esc_frac_total_`.

# Returns
- `Float64`: Absolute limit [-].

# Raises
- `ArgumentError`: If `id` is unknown or belongs to another quantity.
"""
function escaped_share_limit(id::AbstractString)::Float64
    startswith(id, "esc_frac_total_") ||
        throw(ArgumentError("'$id' is no metric of the escaped share"))
    nx = metric_nx(id)
    share = if nx <= 33
        ESC_FRAC_SHARE_NX33
    else
        (nx <= 65 ? ESC_FRAC_SHARE_NX65 : ESC_FRAC_SHARE_NX129)
    end
    return share * suite_reference_value(id)
end

"""
    cold_shell_thickness(share, radius) -> Float64

Thickness [m] of the outer shell that holds `share` of the volume of a sphere.

In a hydrous body that gets warm, only this cold shell keeps its bound water, so `share` is the bound
fraction of the initial mineral water.

# Arguments
- `share`: Fraction of the volume [-], from 0 to 1.
- `radius`: Radius of the sphere [m] (`> 0`).

# Returns
- `Float64`: Thickness of the shell [m], from 0 to `radius`.

# Raises
- `DomainError`: If `share` is not in [0, 1] or `radius` is not positive and finite.
"""
function cold_shell_thickness(share::Real, radius::Real)::Float64
    0.0 <= share <= 1.0 || throw(DomainError(share, "Require a share from 0 to 1"))
    0.0 < radius < Inf || throw(DomainError(radius, "Require a finite radius > 0"))
    return radius * (1.0 - cbrt(1.0 - share))
end

"""
    metric_limit(id) -> NamedTuple

Return `(; atol, rtol, comparison)` acceptance specification for metric `id`.

# Arguments
- `id`: Registered CI or suite metric identifier.

# Returns
- `NamedTuple`: `(; atol, rtol, comparison)` specification.

# Raises
- `ArgumentError`: If `id` is unknown.
"""
function metric_limit(id::AbstractString)
    nx = metric_nx(id)
    id == "enthalpy_residual_1d" &&
        return (; atol=ENTHALPY_RESIDUAL_LIMIT, rtol=0.0, comparison="le_atol")
    if startswith(id, "core_radius_")
        entry = _suite_entry_for_metric(id)
        lbox = entry !== nothing ? entry[5] : L_BOX_CASE
        dx = lbox / (nx - 1)
        return (; atol=CORE_RADIUS_ATOL_CELLS * dx, rtol=0.0, comparison="isapprox")
    end
    if startswith(id, "centre_t_final_")
        at = if nx <= 33
            CENTRE_TFINAL_ATOL_NX33
        else
            (nx <= 65 ? CENTRE_TFINAL_ATOL_NX65 : CENTRE_TFINAL_ATOL_NX129)
        end
        return (; atol=at, rtol=0.0, comparison="isapprox")
    end
    startswith(id, "hyd_centre_t_final_") &&
        return (; atol=HYD_CENTRE_TFINAL_ATOL, rtol=0.0, comparison="isapprox")
    if id in ("mo_f_core_C_tf2p50", "mo_f_retained_H_tf2p50") ||
        id in ("hyd_f_bound_H2O_tf2p10", "hyd_f_bound_H2O_tf3p00")
        return (; atol=SUBTHRESHOLD_ATOL, rtol=0.0, comparison="isapprox")
    end
    id == "f_core_H_nx65" &&
        return (; atol=FCORE_H_ATOL_NX65, rtol=0.0, comparison="isapprox")
    if startswith(id, "f_core_") || startswith(id, "mo_f_core_")
        at = nx <= 33 ? FCORE_ATOL_NX33 : (nx <= 65 ? FCORE_ATOL_NX65 : FCORE_ATOL_NX129)
        return (; atol=at, rtol=0.0, comparison="isapprox")
    end
    if startswith(id, "f_outgas_C_")
        at = if nx <= 33
            FOUTGAS_C_ATOL_NX33
        elseif nx <= 65
            FOUTGAS_C_ATOL_NX65
        else
            FOUTGAS_C_SHARE_NX129 * suite_reference_value(id)
        end
        return (; atol=at, rtol=0.0, comparison="isapprox")
    end
    startswith(id, "f_outgas_N_") &&
        return (; atol=FOUTGAS_N_ATOL_NX65, rtol=0.0, comparison="isapprox")
    startswith(id, "mo_f_retained_H_") &&
        return (; atol=MO_RETAINED_H_ATOL, rtol=0.0, comparison="isapprox")
    if startswith(id, "f_outgas_H_")
        at = if nx <= 33
            FOUTGAS_ATOL_NX33
        else
            (nx <= 65 ? FOUTGAS_ATOL_NX65 : FOUTGAS_ATOL_NX129)
        end
        return (; atol=at, rtol=0.0, comparison="isapprox")
    end
    startswith(id, "hyd_f_bound_H2O_") &&
        return (; atol=HYD_FBOUND_ATOL, rtol=0.0, comparison="isapprox")
    startswith(id, "esc_frac_total_") &&
        return (; atol=escaped_share_limit(id), rtol=0.0, comparison="isapprox")
    startswith(id, "closure_") &&
        return (; atol=CLOSURE_DRIFT_LIMIT, rtol=0.0, comparison="le_atol")
    if startswith(id, "hyd_water_added_")
        at = HYDROUS_WATER_ADDED_LIMIT
        startswith(id, "hyd_water_added_kg_") && (at *= HYD_WATER_START_KG)
        return (; atol=at, rtol=0.0, comparison="le_atol")
    end
    startswith(id, "hyd_water_drift_") &&
        return (; atol=HYDROUS_WATER_DRIFT_LIMIT, rtol=0.0, comparison="le_atol")
    startswith(id, "iron_inventory_drift_") &&
        return (; atol=IRON_DRIFT_LIMIT, rtol=0.0, comparison="le_atol")
    startswith(id, "energy_lse_residual_") &&
        return (; atol=ENERGY_RESIDUAL_LIMIT, rtol=0.0, comparison="le_atol")
    return throw(ArgumentError("Unknown volatile-transport metric id: $id"))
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
    expected_config_summary(cfg=make_volatile_case_config()) -> Dict{String,Any}

Build the canonical `[config]` dictionary recorded in `volatile_transport.toml`.
"""
function expected_config_summary(cfg::SimulationConfig=make_volatile_case_config())
    return Dict{String,Any}(
        "Nx" => cfg.grid.Nx,
        "Nr_reference" => NR_REFERENCE,
        "n_steps" => cfg.time.n_steps,
        "dt_yr" => cfg.time.dt_initial,
        "t_form_yr" => cfg.time.start_time,
        "R_planet_m" => cfg.geometry.rplanet,
        "L_box_m" => cfg.grid.xsize,
        "ratio_al" => cfg.thermodynamics.ratio_al,
        "Xfe_bulk" => cfg.coreformation.Xfe_bulk,
        "rho_silicate_kg_m3" => cfg.materials.rhosolidm[1],
        "rho_metal_kg_m3" => cfg.coreformation.rho_metal,
        "rho_metal_solid_kg_m3" => cfg.coreformation.rho_metal_solid,
        "L_metal_J_kg" => cfg.coreformation.L_metal,
        "L_melt_J_kg" => cfg.melting.L_melt,
        "T_eutectic_K" => cfg.coreformation.T_eutectic,
        "T_solidus_K" => cfg.melting.T_solidus[1],
        "T_liquidus_K" => cfg.melting.T_liquidus[1],
        "k_metal_ref_m2" => cfg.coreformation.k_metal_ref,
        "droplet_diameter_m" => cfg.coreformation.droplet_diameter_fixed,
        "max_subcycles" => cfg.coreformation.max_subcycles,
        "fO2_delta_IW" => cfg.volatiles.fO2_delta_IW,
        "initial_water_wtpct" => cfg.volatiles.initial_water_wtpct,
        "initial_carbon_ppm" => cfg.volatiles.initial_carbon_ppm,
        "initial_nitrogen_ppm" => cfg.volatiles.initial_nitrogen_ppm,
        "initial_sulfur_ppm" => cfg.volatiles.initial_sulfur_ppm,
        "F_melt_threshold" => cfg.magma_degassing.F_melt_threshold,
        "degas_depth_fraction" => cfg.magma_degassing.degas_depth_fraction,
        "graphite_saturation" => cfg.volatiles.graphite_saturation,
        "atmosphere_mode" => String(cfg.atmosphere.mode),
        "crossover_active" => cfg.atmosphere.crossover_active,
        "T_ambient_K" => cfg.disk.t_ambient,
        "T_exobase_K" => cfg.escape.T_exobase,
        "etasolid_Pa_s" => cfg.materials.etasolidm[1],
        "etamin_Pa_s" => cfg.solver.etamin,
        "eta_fluid_silicate_Pa_s" => cfg.melting.eta_fluid_silicate,
        "porosity_model" => String(cfg.porosity.model),
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

"""
    canonical_config_sha256(cfg=make_volatile_case_config()) -> String

Compute deterministic SHA-256 hex digest over all sections of `cfg` and `HASHED_CASE_CONSTANTS`.
"""
function canonical_config_sha256(cfg::SimulationConfig=make_volatile_case_config())::String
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
    expected_suite_summary() -> Dict{String,Any}

Build the canonical `[config]` dictionary recorded in `volatile_transport_suite.toml`
from `SUITE_CASES`, `make_volatile_case_config()`, and `make_hydrous_venting_config()`.
"""
function expected_suite_summary()
    cfg_mo = make_volatile_case_config()
    cfg_hy = make_hydrous_venting_config()
    grid_nxs = [c[3] for c in SUITE_CASES if startswith(c[1], "grid_nx")]
    return Dict{String,Any}(
        "tags" => [c[1] for c in SUITE_CASES],
        "case_specs" => [
            "$(c[1]):$(c[2]):$(c[3]):$(c[4]):$(c[5]):$(c[6]):$(c[7]):$(c[8])" for
            c in SUITE_CASES
        ],
        "Nx_grid_triplet" => grid_nxs,
        "dt_yr" => cfg_mo.time.dt_initial,
        "dt_half_yr" => DT_HALF_YR_CASE,
        "R_planet_m" => cfg_mo.geometry.rplanet,
        "L_box_m" => cfg_mo.grid.xsize,
        "mo_sweep_t_form_myr" => collect(MO_SWEEP_TFORM_MYR),
        "hyd_sweep_t_form_myr" => collect(HYD_SWEEP_TFORM_MYR),
        "escape_sweep_R_planet_km" => collect(ESC_SWEEP_RP_KM),
        "Nr_reference" => NR_REFERENCE,
        "Nr_hydrous_reference" => NR_HYDROUS_REFERENCE,
        "hyd_n_steps_2d_cap" => HYD_N_STEPS_2D_CAP,
        "Xfe_bulk" => cfg_mo.coreformation.Xfe_bulk,
        "fO2_delta_IW" => cfg_mo.volatiles.fO2_delta_IW,
        "initial_water_wtpct" => cfg_mo.volatiles.initial_water_wtpct,
        "initial_carbon_ppm" => cfg_mo.volatiles.initial_carbon_ppm,
        "initial_nitrogen_ppm" => cfg_mo.volatiles.initial_nitrogen_ppm,
        "initial_sulfur_ppm" => cfg_mo.volatiles.initial_sulfur_ppm,
        "F_melt_threshold" => cfg_mo.magma_degassing.F_melt_threshold,
        "degas_depth_fraction" => cfg_mo.magma_degassing.degas_depth_fraction,
        "hyd_XW_init" => cfg_hy.materials.XWsolidm_init[1],
        "hyd_phi_init" => cfg_hy.thermodynamics.phim0,
        "hyd_phimin" => cfg_hy.poroelasticity.phimin,
        "hyd_k_rock_m2" => cfg_hy.materials.kphim0[1],
        "hyd_k_vent_m2" => cfg_hy.venting.k_vent,
        "T_ambient_K" => cfg_mo.disk.t_ambient,
        "T_exobase_K" => cfg_mo.escape.T_exobase,
        "porosity_model" => String(cfg_mo.porosity.model),
        "seed" => cfg_mo.solver.seed,
        "spherical_metric" => cfg_mo.geometry.spherical_metric,
        "spherical_flow" => cfg_mo.geometry.spherical_flow,
    )
end

"""
    suite_mo_config(entry) -> SimulationConfig

Configuration of a magma-ocean case of `SUITE_CASES`.

A case of `SUITE_EQUAL_STEP_TAGS` takes its number of steps, each of the same length. The limit of
20 K stays on: a jump of the temperature cuts the step, and `run_volatile_case_2d` then stops with
an error.

# Arguments
- `entry`: Tuple of `SUITE_CASES` with the kind `:mo`.

# Returns
- `SimulationConfig`: Validated simulation configuration.

# Raises
- `ArgumentError`: If `entry` is no magma-ocean case.
"""
function suite_mo_config(entry)::SimulationConfig
    tag, kind, Nx, R_p, L_box, t_form_myr, dt_yr, n_steps = entry
    kind === :mo || throw(ArgumentError("'$tag' is no magma-ocean case"))
    steps = if tag in SUITE_EQUAL_STEP_TAGS
        (; fixed_steps=true, DTmax_K=DT_MAX_K_CASE)
    else
        (;)
    end
    return make_volatile_case_config(;
        Nx, R_p, L_box, t_form_yr=t_form_myr * 1.0e6, dt_yr, n_steps, steps...
    )
end

# Limit and pinned reference of a metric of the suite record, for `suite_digest_text`
suite_limit(id::AbstractString) = metric_limit(id)
suite_reference(id::AbstractString) = suite_reference_value(id)
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = (CFV, MOSV, MSV, PSV)

"""
    suite_config_sha256(; rules...) -> String

Compute deterministic SHA-256 hex digest over every `SUITE_CASES` `SimulationConfig`,
`HASHED_CASE_CONSTANTS` and the rules of the suite (`suite_digest_text`, which takes the keywords).
"""
function suite_config_sha256(; rules...)::String
    io = IOBuffer()
    for entry in SUITE_CASES
        tag, kind, nx, rp, lbox, tf_myr, dt_yr, nst = entry
        n_2d = kind === :mo ? steps_2d(tag) : nst
        println(io, "spec.", tag, "=", (kind, nx, rp, lbox, tf_myr, dt_yr, nst, n_2d))
        cfg_i = if kind === :mo
            suite_mo_config(entry)
        else
            make_hydrous_venting_config(;
                Nx=nx,
                R_p=rp,
                L_box=lbox,
                t_form_yr=tf_myr * 1.0e6,
                dt_yr=dt_yr,
                duration_yr=nst * dt_yr,
            )
        end
        _print_all_config_sections(io, cfg_i, "suite.$(tag).")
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
    expected_metric_references(; ref=solve_volatile_planetesimal_1d()) -> Dict{String,Float64}

Return 1-D reference values for all metrics in `EXPECTED_METRIC_IDS`.
"""
function expected_metric_references(; ref=solve_volatile_planetesimal_1d())
    return Dict{String,Float64}(
        "enthalpy_residual_1d" => 0.0,
        "core_radius_nx65" => ref.r_core_m,
        "centre_t_final_nx65" => ref.T[1],
        "f_core_C_nx65" => ref.f_core_C,
        "f_core_S_nx65" => ref.f_core_S,
        "f_core_N_nx65" => ref.f_core_N,
        "f_core_H_nx65" => ref.f_core_H,
        "f_outgas_H_nx65" => ref.f_outgas_H,
        "f_outgas_C_nx65" => ref.f_outgas_C,
        "f_outgas_N_nx65" => ref.f_outgas_N,
        "esc_frac_total_nx65" => ref.esc_frac_total,
        "closure_H_drift_nx65" => 0.0,
        "closure_C_drift_nx65" => 0.0,
        "closure_N_drift_nx65" => 0.0,
        "closure_S_drift_nx65" => 0.0,
        "closure_O_drift_nx65" => 0.0,
        "iron_inventory_drift_nx65" => 0.0,
        "energy_lse_residual_nx65" => 0.0,
    )
end

"""
    evaluate_volatile_transport_benchmark() -> NamedTuple

Run the live CI `Nx = 65` coupled volatile-transport benchmark against `solve_volatile_planetesimal_1d`.
"""
function evaluate_volatile_transport_benchmark()
    cfg = make_volatile_case_config(; Nx=NX_REFERENCE)
    ref = solve_volatile_planetesimal_1d()
    r65 = run_volatile_case_2d(cfg; ref=ref)
    metrics = Dict{String,Float64}(
        "enthalpy_residual_1d" => ref.enthalpy_residual,
        "core_radius_nx65" => r65.rcore,
        "centre_t_final_nx65" => r65.T_centre,
        "f_core_C_nx65" => r65.f_core_C,
        "f_core_S_nx65" => r65.f_core_S,
        "f_core_N_nx65" => r65.f_core_N,
        "f_core_H_nx65" => r65.f_core_H,
        "f_outgas_H_nx65" => r65.f_outgas_H,
        "f_outgas_C_nx65" => r65.f_outgas_C,
        "f_outgas_N_nx65" => r65.f_outgas_N,
        "esc_frac_total_nx65" => r65.esc_frac_total,
        "closure_H_drift_nx65" => r65.closure_H_drift,
        "closure_C_drift_nx65" => r65.closure_C_drift,
        "closure_N_drift_nx65" => r65.closure_N_drift,
        "closure_S_drift_nx65" => r65.closure_S_drift,
        "closure_O_drift_nx65" => r65.closure_O_drift,
        "iron_inventory_drift_nx65" => r65.iron_inventory_drift,
        "energy_lse_residual_nx65" => r65.energy_lse_residual,
    )
    return (; runs=Dict{Symbol,Any}(:nx65 => r65), metrics, reference=ref)
end

"""
    suite_case_metrics(entry) -> Vector{String}

Return the ordered metric identifiers generated by `SUITE_CASES` tuple `entry`.
"""
function suite_case_metrics(entry)::Vector{String}
    tag, _, nx, _, _, _, _, _ = entry
    if startswith(tag, "grid_nx")
        return [
            "core_radius_nx$(nx)",
            "centre_t_final_nx$(nx)",
            "f_core_C_nx$(nx)",
            "f_core_S_nx$(nx)",
            "f_outgas_H_nx$(nx)",
            "f_outgas_C_nx$(nx)",
            "esc_frac_total_nx$(nx)",
            "closure_max_drift_nx$(nx)",
        ]
    elseif tag == "dt_half_nx65"
        return ["f_outgas_H_dt_half_nx65", "f_core_C_dt_half_nx65"]
    elseif startswith(tag, "mo_")
        sfx = tag[4:end]
        return ["mo_f_retained_H_$(sfx)", "mo_f_core_C_$(sfx)"]
    elseif startswith(tag, "hyd_")
        sfx = tag[5:end]
        return [
            "hyd_f_bound_H2O_$(sfx)",
            "hyd_centre_t_final_$(sfx)",
            "hyd_water_drift_$(sfx)",
            "hyd_water_added_$(sfx)",
            "hyd_water_added_kg_$(sfx)",
        ]
    elseif startswith(tag, "esc_")
        sfx = tag[5:end]
        return ["esc_frac_total_$(sfx)"]
    end
    return throw(ArgumentError("Unsupported suite entry tag: $tag"))
end

"""
    suite_metric_ids() -> Vector{String}

Return ordered metric IDs stored in `volatile_transport_suite.toml`, derived from `SUITE_CASES`.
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

Compute live 1-D spherical reference values for every metric in `suite_metric_ids()`.
"""
function expected_suite_references()::Dict{String,Float64}
    out = Dict{String,Float64}()
    mo_cache = Dict{String,Any}()
    get_mo(rp, tf_myr, tag) = get!(mo_cache, get(SUITE_CANONICAL_TAG, tag, tag)) do
        return solve_volatile_planetesimal_1d(;
            R_p=rp, t_form_yr=tf_myr * 1.0e6, steps_yr=steps_2d(tag)
        )
    end

    for entry in SUITE_CASES
        tag, _, nx, rp, lbox, tf_myr, dt_yr, nst = entry
        if startswith(tag, "grid_nx")
            r = get_mo(rp, tf_myr, tag)
            out["core_radius_nx$(nx)"] = r.r_core_m
            out["centre_t_final_nx$(nx)"] = r.T[1]
            out["f_core_C_nx$(nx)"] = r.f_core_C
            out["f_core_S_nx$(nx)"] = r.f_core_S
            out["f_outgas_H_nx$(nx)"] = r.f_outgas_H
            out["f_outgas_C_nx$(nx)"] = r.f_outgas_C
            out["esc_frac_total_nx$(nx)"] = r.esc_frac_total
            out["closure_max_drift_nx$(nx)"] = 0.0
        elseif tag == "dt_half_nx65"
            r = get_mo(rp, tf_myr, tag)
            out["f_outgas_H_dt_half_nx65"] = r.f_outgas_H
            out["f_core_C_dt_half_nx65"] = r.f_core_C
        elseif startswith(tag, "mo_")
            sfx = tag[4:end]
            r = get_mo(rp, tf_myr, tag)
            out["mo_f_retained_H_$(sfx)"] = r.f_retained_H
            out["mo_f_core_C_$(sfx)"] = r.f_core_C
        elseif startswith(tag, "hyd_")
            sfx = tag[5:end]
            r_hy = solve_hydrous_venting_sphere_1d(;
                R_p=rp,
                t_form_yr=tf_myr * 1.0e6,
                dt_yr=dt_yr,
                n_steps=nst,
                vent_depth=1.5 * lbox / (nx - 1),
            )
            out["hyd_f_bound_H2O_$(sfx)"] = r_hy.f_water_retained
            out["hyd_centre_t_final_$(sfx)"] = r_hy.T[1]
            out["hyd_water_drift_$(sfx)"] = 0.0
            out["hyd_water_added_$(sfx)"] = 0.0
            out["hyd_water_added_kg_$(sfx)"] = 0.0
        elseif startswith(tag, "esc_")
            sfx = tag[5:end]
            r = get_mo(rp, tf_myr, tag)
            out["esc_frac_total_$(sfx)"] = r.esc_frac_total
        end
    end
    return out
end

const _PINNED_SUITE_REFS = (
    "core_radius_nx33" => 25749.999999999985,
    "centre_t_final_nx33" => 1432.269886738302,
    "f_core_C_nx33" => 0.6083111897023088,
    "f_core_S_nx33" => 0.5556196432524684,
    "f_outgas_H_nx33" => 0.5188581590434442,
    "f_outgas_C_nx33" => 0.023458412501978262,
    "esc_frac_total_nx33" => 0.03525082488053885,
    "closure_max_drift_nx33" => 0.0,
    "core_radius_nx65" => 25749.999999999985,
    "centre_t_final_nx65" => 1438.8612475124085,
    "f_core_C_nx65" => 0.6066209797590807,
    "f_core_S_nx65" => 0.5525475801997412,
    "f_outgas_H_nx65" => 0.5165044247986915,
    "f_outgas_C_nx65" => 0.026684218884017664,
    "esc_frac_total_nx65" => 0.03798314627420465,
    "closure_max_drift_nx65" => 0.0,
    "core_radius_nx129" => 25749.999999999985,
    "centre_t_final_nx129" => 1424.9500209431562,
    "f_core_C_nx129" => 0.5977352986423056,
    "f_core_S_nx129" => 0.5506972932674041,
    "f_outgas_H_nx129" => 0.5150051032851618,
    "f_outgas_C_nx129" => 0.035405523034799394,
    "esc_frac_total_nx129" => 0.02738652583784295,
    "closure_max_drift_nx129" => 0.0,
    "f_outgas_H_dt_half_nx65" => 0.5261655201936771,
    "f_core_C_dt_half_nx65" => 0.5772189889279906,
    "mo_f_retained_H_tf0p20" => 0.2735348114958237,
    "mo_f_core_C_tf0p20" => 0.6307036409694026,
    "mo_f_retained_H_tf0p27" => 0.349900168905509,
    "mo_f_core_C_tf0p27" => 0.5676171392747046,
    "mo_f_retained_H_tf0p35" => 0.4834955752013085,
    "mo_f_core_C_tf0p35" => 0.6066209797590807,
    "mo_f_retained_H_tf0p42" => 0.5474635670023981,
    "mo_f_core_C_tf0p42" => 0.5721378156037065,
    "mo_f_retained_H_tf2p50" => 1.0,
    "mo_f_core_C_tf2p50" => 0.0,
    "hyd_f_bound_H2O_tf1p10" => 0.23251018982971616,
    "hyd_centre_t_final_tf1p10" => 990.6312319679349,
    "hyd_water_drift_tf1p10" => 0.0,
    "hyd_water_added_tf1p10" => 0.0,
    "hyd_water_added_kg_tf1p10" => 0.0,
    "hyd_f_bound_H2O_tf1p35" => 0.491905967189659,
    "hyd_centre_t_final_tf1p35" => 798.6255552548357,
    "hyd_water_drift_tf1p35" => 0.0,
    "hyd_water_added_tf1p35" => 0.0,
    "hyd_water_added_kg_tf1p35" => 0.0,
    "hyd_f_bound_H2O_tf1p65" => 0.8952718613200614,
    "hyd_centre_t_final_tf1p65" => 772.0531110816008,
    "hyd_water_drift_tf1p65" => 0.0,
    "hyd_water_added_tf1p65" => 0.0,
    "hyd_water_added_kg_tf1p65" => 0.0,
    "hyd_f_bound_H2O_tf2p10" => 1.0,
    "hyd_centre_t_final_tf2p10" => 649.8099992260861,
    "hyd_water_drift_tf2p10" => 0.0,
    "hyd_water_added_tf2p10" => 0.0,
    "hyd_water_added_kg_tf2p10" => 0.0,
    "hyd_f_bound_H2O_tf3p00" => 1.0,
    "hyd_centre_t_final_tf3p00" => 446.47362856847474,
    "hyd_water_drift_tf3p00" => 0.0,
    "hyd_water_added_tf3p00" => 0.0,
    "hyd_water_added_kg_tf3p00" => 0.0,
    "esc_frac_total_r35" => 0.10703116878224485,
    "esc_frac_total_r50" => 0.03798314627420465,
    "esc_frac_total_r150" => 0.002474218094101704,
    "esc_frac_total_r300" => 0.0006260859387807598,
)

"""
    suite_reference_value(id) -> Float64

Return pinned 1-D reference value for suite metric `id` without running a live 1-D solve.

# Arguments
- `id`: Suite metric identifier.

# Returns
- `Float64`: Pinned 1-D reference value.

# Raises
- `ArgumentError`: If `id` is unknown.
"""
function suite_reference_value(id::AbstractString)::Float64
    for (k, v) in _PINNED_SUITE_REFS
        k == id && return v
    end
    return throw(ArgumentError("Unknown suite metric id '$id'"))
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Verify that re-evaluated finite `metrics` stay within regression bands of `record_path`.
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

    cfg = make_volatile_case_config()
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
        PSV.fits_known_failure(RECORD_ID, id, val) ||
            metric_passes(val, ref_v, lim) ||
            push!(errs, "Live metric '$id' ($val) fails tolerance against $ref_v")
    end

    ok_rb, errs_rb = check_physics_regression_bands(bench.metrics, record_path)
    ok_rb || append!(errs, errs_rb)
    return isempty(errs), errs
end

"""
    check_suite_record_static(record_path; refs=nothing, check_doc_sync=true) -> Tuple{Bool,Vector{String}}

Verify `volatile_transport_suite.toml` schema, literal parity, config SHA-256, pinned 1-D
references, metric acceptance bounds, and monotonic sweep ordering invariants.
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
    append!(errs, hydrous_literal_mismatches())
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
        ref_v = ref_map[id]
        PSV.fits_known_failure(SUITE_RECORD_ID, id, val) ||
            metric_passes(val, ref_v, lim) ||
            push!(errs, "Suite metric '$id' ($val) fails acceptance limit")
    end

    if isempty(errs)
        mo_h = [
            val_map["mo_f_retained_H_tf$(s)"] for
            s in ("0p20", "0p27", "0p35", "0p42", "2p50")
        ]
        issorted(mo_h; lt=(<=)) && all(mo_h[i] < mo_h[i + 1] for i in 1:4) ||
            push!(errs, "Magma-ocean retained H is not strictly increasing with t_form")
        # The steps of each body also move carbon, so the order is that of the 1-D model
        mo_c = ["mo_f_core_C_tf$(s)" for s in ("0p20", "0p27", "0p35", "0p42", "2p50")]
        sign.(diff([val_map[id] for id in mo_c])) == sign.(diff([ref_map[id] for id in mo_c])) ||
            push!(
                errs,
                "Magma-ocean core C does not follow the order of the 1-D model in t_form",
            )
        hy_w = [
            val_map["hyd_f_bound_H2O_tf$(s)"] for
            s in ("1p10", "1p35", "1p65", "2p10", "3p00")
        ]
        (hy_w[1] < hy_w[2] < hy_w[3] < hy_w[4] <= hy_w[5]) ||
            push!(errs, "Hydrous bound H2O is not monotonically increasing with t_form")
        hy_t = [
            val_map["hyd_centre_t_final_tf$(s)"] for
            s in ("1p10", "1p35", "1p65", "2p10", "3p00")
        ]
        all(hy_t[i] > hy_t[i + 1] for i in 1:4) ||
            push!(errs, "Hydrous central T is not strictly decreasing with t_form")
        es_v = [val_map["esc_frac_total_r$(r)"] for r in ("35", "50", "150", "300")]
        all(es_v[i] > es_v[i + 1] for i in 1:3) ||
            push!(errs, "Escaped fraction is not strictly decreasing with R_p")
    end
    return isempty(errs), errs
end

end
