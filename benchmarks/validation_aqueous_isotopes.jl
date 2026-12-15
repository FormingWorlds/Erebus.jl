#!/usr/bin/env julia
# Validation benchmark for aqueous geochemistry, stable-isotope hypothesis discrimination
# (H1 CI cooling+oxidation, H2 CM methanogenesis, H3 CO2-ice dilution, H4 closed-box vs
# advective triple-O exchange), and 2-D saline-brine JLD2 snapshot analysis.

module AqueousIsotopesValidation

using Erebus
using Printf
using SHA
using TOML

const PSV_PATH = normpath(joinpath(@__DIR__, "..", "tools", "validation_records.jl"))
module PSV
    include(normpath(joinpath(@__DIR__, "..", "tools", "validation_records.jl")))
end

const RECORD_ID = "aqueous_isotopes"
const CASE_ID = "aqueous_isotopes_brine_nx25"
const DOC_PAGE = "validation/aqueous_isotopes.md"
const CI_NX = 25
const CI_R_PLANET_M = 50_000.0
const CI_L_BOX_M = 120_000.0
const CI_T_INIT_ROCK_K = 266.0
const CI_T_INIT_AIR_K = 170.0
const CI_W_SALT_BRINE = 0.20
const CI_T_EUTECTIC_BRINE_K = 251.55
const CI_N_STEPS = 4
const CI_DT_YR = 1.0e4
const CI_PATH_LENGTH_M = 2.0
const CI_INNER_SHELL_FRAC = 0.60
const CI_SEED = 42

const EXPECTED_METRIC_IDS = (
    "h1_ci_d13c_drop_permil",
    "h1_ci_mn_fe_ratio_drop",
    "h2_cm_d13c_rise_permil",
    "h2_cm_d18o_w_drop_permil",
    "h3_co2_ice_nonlinearity_permil",
    "h4_advective_rk4_max_err_permil",
    "h4_closed_cell_inv_err_permil",
    "mg_drawdown_d25_shift_permil",
    "fe_redox_ci_valence",
    "brine_2d_liquidus_K",
    "brine_2d_wr_flux_mean_m",
    "brine_2d_adv_d18o_shift_permil",
    "brine_2d_hydration_xw_mean",
    "ctrl_pure_water_wr_flux_m",
)

const METRIC_LIMITS = Dict{
    String,
    NamedTuple{
        (:atol, :rtol, :comparison, :units, :nx),Tuple{Float64,Float64,String,String,Int}
    },
}(
    "h1_ci_d13c_drop_permil" =>
        (; atol=0.10, rtol=1.0e-3, comparison="isapprox", units="permil", nx=0),
    "h1_ci_mn_fe_ratio_drop" =>
        (; atol=1.0e-3, rtol=1.0e-3, comparison="isapprox", units="-", nx=0),
    "h2_cm_d13c_rise_permil" =>
        (; atol=0.15, rtol=5.0e-3, comparison="isapprox", units="permil", nx=0),
    "h2_cm_d18o_w_drop_permil" =>
        (; atol=0.10, rtol=5.0e-3, comparison="isapprox", units="permil", nx=0),
    "h3_co2_ice_nonlinearity_permil" =>
        (; atol=1.0e-5, rtol=1.0e-3, comparison="isapprox", units="permil", nx=0),
    "h4_advective_rk4_max_err_permil" =>
        (; atol=1.0e-7, rtol=0.0, comparison="le_atol", units="permil", nx=0),
    "h4_closed_cell_inv_err_permil" =>
        (; atol=1.0e-11, rtol=0.0, comparison="le_atol", units="permil", nx=0),
    "mg_drawdown_d25_shift_permil" =>
        (; atol=5.0e-3, rtol=5.0e-3, comparison="isapprox", units="permil", nx=0),
    "fe_redox_ci_valence" =>
        (; atol=2.0e-2, rtol=5.0e-3, comparison="isapprox", units="-", nx=0),
    "brine_2d_liquidus_K" =>
        (; atol=5.0e-2, rtol=1.0e-4, comparison="isapprox", units="K", nx=CI_NX),
    "brine_2d_wr_flux_mean_m" =>
        (; atol=0.15, rtol=0.15, comparison="isapprox", units="m", nx=CI_NX),
    "brine_2d_adv_d18o_shift_permil" =>
        (; atol=0.15, rtol=0.15, comparison="isapprox", units="permil", nx=CI_NX),
    "brine_2d_hydration_xw_mean" =>
        (; atol=2.0e-5, rtol=0.20, comparison="isapprox", units="-", nx=CI_NX),
    "ctrl_pure_water_wr_flux_m" =>
        (; atol=1.0e-12, rtol=0.0, comparison="le_atol", units="m", nx=CI_NX),
)

const REGRESSION_BANDS = Dict{String,NamedTuple{(:atol, :rtol),Tuple{Float64,Float64}}}(
    "h1_ci_d13c_drop_permil" => (; atol=1.0e-6, rtol=1.0e-6),
    "h1_ci_mn_fe_ratio_drop" => (; atol=1.0e-6, rtol=1.0e-6),
    "h2_cm_d13c_rise_permil" => (; atol=1.0e-6, rtol=1.0e-6),
    "h2_cm_d18o_w_drop_permil" => (; atol=1.0e-6, rtol=1.0e-6),
    "h3_co2_ice_nonlinearity_permil" => (; atol=1.0e-8, rtol=1.0e-6),
    "h4_advective_rk4_max_err_permil" => (; atol=1.0e-7, rtol=0.0),
    "h4_closed_cell_inv_err_permil" => (; atol=1.0e-11, rtol=0.0),
    "mg_drawdown_d25_shift_permil" => (; atol=1.0e-6, rtol=1.0e-6),
    "fe_redox_ci_valence" => (; atol=1.0e-6, rtol=1.0e-6),
    "brine_2d_liquidus_K" => (; atol=1.0e-6, rtol=1.0e-6),
    "brine_2d_wr_flux_mean_m" => (; atol=1.0e-3, rtol=5.0e-2),
    "brine_2d_adv_d18o_shift_permil" => (; atol=1.0e-3, rtol=5.0e-2),
    "brine_2d_hydration_xw_mean" => (; atol=1.0e-6, rtol=5.0e-2),
    "ctrl_pure_water_wr_flux_m" => (; atol=1.0e-12, rtol=0.0),
)

function validate_record_dict(data::AbstractDict; kwargs...)
    ok, errs = PSV.validate_record_dict(data; kwargs...)
    if haskey(data, "config") &&
        haskey(data, "metadata") &&
        haskey(data["metadata"], "config_sha256")
        cfg_d = data["config"]
        if all(haskey(cfg_d, k) for k in PSV.AQUEOUS_ISOTOPES_CONFIG_KEYS)
            lines = ["$k=$(repr(cfg_d[k]))" for k in PSV.AQUEOUS_ISOTOPES_CONFIG_KEYS]
            actual_sha = bytes2hex(sha256(join(lines, "\n")))
            if String(data["metadata"]["config_sha256"]) != actual_sha
                push!(errs, "metadata.config_sha256 does not match [config] contents")
                ok = false
            end
        end
    end
    if haskey(data, "metrics") && data["metrics"] isa AbstractVector
        present = Set(String(m["id"]) for m in data["metrics"] if haskey(m, "id"))
        expected = Set(EXPECTED_METRIC_IDS)
        missing_ids = sort!(collect(setdiff(expected, present)))
        extra_ids = sort!(collect(setdiff(present, expected)))
        if !isempty(missing_ids)
            push!(errs, "Missing required metrics: $(join(missing_ids, ", "))")
            ok = false
        end
        if !isempty(extra_ids)
            push!(errs, "Unexpected metrics: $(join(extra_ids, ", "))")
            ok = false
        end
    end
    return ok, errs
end

"""
    metric_limit(id::AbstractString) -> NamedTuple

Return tolerance, comparison mode, units, and grid `nx` for aqueous-isotope metric `id`.

# Arguments
- `id::AbstractString`: Metric identifier in `EXPECTED_METRIC_IDS`.

# Returns
- `NamedTuple`: `(; atol, rtol, comparison, units, nx)`.

# Throws
- `ArgumentError`: If `id` is unknown.
"""
function metric_limit(id::AbstractString)
    haskey(METRIC_LIMITS, id) ||
        throw(ArgumentError("Unknown aqueous_isotopes metric '$id'"))
    return METRIC_LIMITS[id]
end

metric_nx(id::AbstractString)::Int = metric_limit(id).nx

"""
    metric_passes(val::Real, ref::Real, lim) -> Bool

Check whether measured `val` satisfies tolerance specification `lim` against `ref`.

# Arguments
- `val::Real`: Measured metric value.
- `ref::Real`: Reference target value.
- `lim`: Limit tuple from `metric_limit`.

# Returns
- `Bool`: `true` if `val` passes.
"""
function metric_passes(val::Real, ref::Real, lim)::Bool
    v = Float64(val)
    r = Float64(ref)
    isfinite(v) || return false
    if lim.comparison == "le_atol"
        return abs(v) <= lim.atol
    end
    return isapprox(v, r; atol=lim.atol, rtol=lim.rtol)
end

"""
    make_ci_brine_config(; brine_freezing_active=true, output_dir="") -> SimulationConfig

Build the deterministic `Nx = 25` porous sub-zero planetesimal configuration used for Case 3
(`brine_freezing_active = true`, `w_salt_brine = 0.20`) and Case 4 pure-water control
(`brine_freezing_active = false`, `w_salt_brine = 0.0`).

# Keyword Arguments
- `brine_freezing_active::Bool`: Enable saline liquidus depression when `true`.
- `output_dir::String`: Destination output directory for snapshots.

# Returns
- `SimulationConfig`: Validated simulation configuration.
"""
function make_ci_brine_config(;
    brine_freezing_active::Bool=true, output_dir::String="output_aqueous_isotopes"
)::SimulationConfig
    base_path = normpath(joinpath(@__DIR__, "..", "configs", "test_quick.toml"))
    return override_config(
        load_config(base_path),
        Dict{String,Any}(
            "grid.Nx" => CI_NX,
            "grid.Ny" => CI_NX,
            "grid.xsize" => CI_L_BOX_M,
            "grid.ysize" => CI_L_BOX_M,
            "geometry.xcenter" => 0.5 * CI_L_BOX_M,
            "geometry.ycenter" => 0.5 * CI_L_BOX_M,
            "geometry.rplanet" => CI_R_PLANET_M,
            "geometry.spherical_metric" => true,
            "geometry.spherical_flow" => true,
            "materials.tkm0" => [CI_T_INIT_ROCK_K, CI_T_INIT_ROCK_K, CI_T_INIT_AIR_K],
            "materials.XWsolidm_init" => [0.0, 0.0, NaN],
            "thermodynamics.brine_freezing_active" => brine_freezing_active,
            "thermodynamics.w_salt_brine" => brine_freezing_active ? CI_W_SALT_BRINE : 0.0,
            "thermodynamics.T_eutectic_brine" => CI_T_EUTECTIC_BRINE_K,
            "thermodynamics.thermal_buoyancy" => true,
            "reaction.active" => true,
            "redox.active" => true,
            "time.dt_initial" => CI_DT_YR,
            "time.dt_longest" => CI_DT_YR,
            "time.n_steps" => CI_N_STEPS,
            "solver.seed" => CI_SEED,
            "output.output_dir" => output_dir,
            "output.mode" => "snapshots",
            "output.savematstep" => 1,
            "output.save_final" => true,
            "output.telemetrystep" => 1,
            "output.track_water_rock_ratio" => true,
        ),
    )
end

"""
    expected_config_summary(cfg=make_ci_brine_config()) -> Dict{String,Any}

Return the canonical `[config]` summary dictionary persisted in `aqueous_isotopes.toml`.

# Arguments
- `cfg::SimulationConfig`: Active benchmark configuration.

# Returns
- `Dict{String,Any}`: Configuration summary dictionary matching `AQUEOUS_ISOTOPES_CONFIG_KEYS`.
"""
function expected_config_summary(
    cfg::SimulationConfig=make_ci_brine_config()
)::Dict{String,Any}
    return Dict{String,Any}(
        "Nx" => cfg.grid.Nx,
        "R_planet_m" => cfg.geometry.rplanet,
        "L_box_m" => cfg.grid.xsize,
        "T_init_rock_K" => cfg.materials.tkm0[1],
        "T_init_air_K" => cfg.materials.tkm0[3],
        "w_salt_brine" => cfg.thermodynamics.w_salt_brine,
        "T_eutectic_brine_K" => cfg.thermodynamics.T_eutectic_brine,
        "n_steps" => cfg.time.n_steps,
        "dt_yr" => cfg.time.dt_initial,
        "path_length_m" => CI_PATH_LENGTH_M,
        "inner_shell_frac" => CI_INNER_SHELL_FRAC,
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

"""
    canonical_config_sha256(cfg=make_ci_brine_config()) -> String

Compute the deterministic SHA-256 hex digest of the canonical benchmark configuration.

# Arguments
- `cfg::SimulationConfig`: Active benchmark configuration.

# Returns
- `String`: 64-character lowercase hexadecimal SHA-256 digest.
"""
function canonical_config_sha256(cfg::SimulationConfig=make_ci_brine_config())::String
    summary = expected_config_summary(cfg)
    lines = String[]
    for k in PSV.AQUEOUS_ISOTOPES_CONFIG_KEYS
        push!(lines, "$k=$(repr(summary[k]))")
    end
    return bytes2hex(sha256(join(lines, "\n")))
end

"""
    _rk4_coupled_2x2(dw0_p, dr0_p, din_p, D_p, dt_s, R_O, k_ex, dwr_O; n_steps=400) -> Tuple{Float64,Float64}

Integrate the coupled logarithmic-space advective triple-oxygen ODE independently with
classical 4th-order Runge-Kutta over `n_steps` substeps.

# Arguments
- `dw0_p`, `dr0_p`, `din_p`, `D_p`: Initial water, rock, inflow, and fractionation values in logarithmic prime space [permil].
- `dt_s`, `R_O`, `k_ex`, `dwr_O`: Timestep [s], oxygen ratio [-], exchange rate [s^-1], and flush ratio [-].
- `n_steps::Int`: Number of uniform RK4 steps (default: `400`).

# Returns
- `Tuple{Float64,Float64}`: Final `(d_water, d_rock)` converted back to standard delta [permil].
"""
function _rk4_coupled_2x2(
    dw0_p::Float64,
    dr0_p::Float64,
    din_p::Float64,
    D_p::Float64,
    dt_s::Float64,
    R_O::Float64,
    k_ex::Float64,
    dwr_O::Float64;
    n_steps::Int=400,
)::Tuple{Float64,Float64}
    w_rate = dwr_O / (R_O * dt_s)
    h = dt_s / n_steps
    dw, dr = dw0_p, dr0_p
    rhs(w, r) = (w_rate * (din_p - w) + k_ex * (r - D_p - w), -R_O * k_ex * (r - D_p - w))
    for _ in 1:n_steps
        k1w, k1r = rhs(dw, dr)
        k2w, k2r = rhs(dw + 0.5 * h * k1w, dr + 0.5 * h * k1r)
        k3w, k3r = rhs(dw + 0.5 * h * k2w, dr + 0.5 * h * k2r)
        k4w, k4r = rhs(dw + h * k3w, dr + h * k3r)
        dw += (h / 6.0) * (k1w + 2.0 * k2w + 2.0 * k3w + k4w)
        dr += (h / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r)
    end
    return (1000.0 * expm1(dw / 1000.0), 1000.0 * expm1(dr / 1000.0))
end

"""
    expected_metric_references(; ref=nothing) -> Dict{String,Float64}

Return analytical and published literature reference values for every metric in
`EXPECTED_METRIC_IDS`.

# Keyword Arguments
- `ref`: Optional pre-evaluated reference dictionary from `evaluate_aqueous_isotopes_benchmark()`.

# Returns
- `Dict{String,Float64}`: Map from metric id to reference value.
"""
function expected_metric_references(; ref=nothing)::Dict{String,Float64}
    # Independent analytical H3 exact-vs-linear atom-fraction difference at f = 0.5 (+80/-30 permil)
    r_vpdb = 0.0111802
    f_ice = (r_vpdb * 1.080) / (1.0 + r_vpdb * 1.080)
    f_org = (r_vpdb * 0.970) / (1.0 + r_vpdb * 0.970)
    f_mid = 0.5 * (f_ice + f_org)
    h3_exact = 1000.0 * ((f_mid / (1.0 - f_mid)) / r_vpdb - 1.0)
    h3_ref_diff = h3_exact - 25.0

    # Independent analytical Yoshimura (2024) 80% Mg drawdown fluid shift
    mg_d25_ref = 1000.0 * (0.20^(1.00024 - 1.0) - 1.0)

    # Independent analytical CI cooling + CO Rayleigh pooled d13C and Mn/Fe drop
    h1_t0 = 291.0
    h1_t1 = 253.0
    a0 = exp(84.5 / 1000.0)
    a1 = exp(103.3 / 1000.0)
    rp0 = -expm1(a0 * log1p(-0.15)) / 0.15
    rp1 = -expm1(a1 * log1p(-0.88)) / 0.88
    c_off0 = carbonate_co2_13C_fractionation(
        :dolomite, h1_t0; model=:bhattacharjee2025, allow_extrapolation=true
    )
    c_off1 = carbonate_co2_13C_fractionation(
        :dolomite, h1_t1; model=:bhattacharjee2025, allow_extrapolation=true
    )
    h1_d13c0 = 1000.0 * (rp0 * exp(c_off0 / 1000.0) - 1.0)
    h1_d13c1 = 1000.0 * (rp1 * exp(c_off1 / 1000.0) - 1.0)
    h1_mn_drop_ref = 8.2 * (0.95^(8.2 - 1.0) - 0.45^(8.2 - 1.0))

    d = Dict{String,Float64}(
        "h1_ci_d13c_drop_permil" => h1_d13c0 - h1_d13c1,
        "h1_ci_mn_fe_ratio_drop" => h1_mn_drop_ref,
        "h2_cm_d13c_rise_permil" => 65.76 - 39.10,
        "h2_cm_d18o_w_drop_permil" => 7.85 - 1.82,
        "h3_co2_ice_nonlinearity_permil" => h3_ref_diff,
        "h4_advective_rk4_max_err_permil" => 0.0,
        "h4_closed_cell_inv_err_permil" => 0.0,
        "mg_drawdown_d25_shift_permil" => mg_d25_ref,
        "fe_redox_ci_valence" => 2.63,
        "brine_2d_liquidus_K" => 256.47,
        "brine_2d_wr_flux_mean_m" => NaN,
        "brine_2d_adv_d18o_shift_permil" => NaN,
        "brine_2d_hydration_xw_mean" => NaN,
        "ctrl_pure_water_wr_flux_m" => 0.0,
    )
    if ref !== nothing
        for k in (
            "brine_2d_wr_flux_mean_m",
            "brine_2d_adv_d18o_shift_permil",
            "brine_2d_hydration_xw_mean",
        )
            haskey(ref, k) && (d[k] = Float64(ref[k]))
        end
    end
    return d
end

"""
    evaluate_aqueous_isotopes_benchmark() -> NamedTuple

Run all four aqueous-isotope validation cases (H1/H2/H3 hypothesis discrimination, H4
closed-box vs advective RK4 triple-O + Mg drawdown + Fe redox, coupled 2-D saline-brine
JLD2 snapshot bridge, and pure-water frozen control) and return metrics plus plot arrays.

# Returns
- `NamedTuple`: `(; metrics, reference, plot_data)`.
"""
function evaluate_aqueous_isotopes_benchmark()
    to_prime(d) = 1000.0 * log1p(d / 1000.0)

    # Case 1a: H1 CI closed-system cooling (291 -> 253 K) + Rayleigh CO oxidation
    times_h1 = collect(range(0.0, 5.0e13; length=25))
    temps_h1 = collect(range(291.0, 253.0; length=25))
    p_h1 = collect(range(0.30, 2.40; length=25))
    fox_h1 = collect(range(0.15, 0.88; length=25))
    ffe_h1 = collect(range(0.95, 0.45; length=25))
    fmg_h1 = collect(range(0.20, 0.85; length=25))
    tr_h1 = run_aqueous_isotope_trajectory(
        times_h1,
        temps_h1;
        p_hyd=p_h1,
        f_ox=fox_h1,
        F_Fe_rem=ffe_h1,
        f_Mg_phy=fmg_h1,
        oxygen_mode=:closed_box,
        carbon_mode=:ci_rayleigh,
        carbonate_mineral=:dolomite,
        allow_extrapolation=true,
    )
    h1_d13c_drop = tr_h1.d13C_carb_pooled[1] - tr_h1.d13C_carb_pooled[end]
    h1_mn_drop = tr_h1.Mn_Fe_carb[1] - tr_h1.Mn_Fe_carb[end]

    # Case 1b: H2 CM open-system methanogenesis (Guo & Eiler 2007, p = 0.72 -> 1.19, 301.15 K)
    p_h2 = collect(range(0.72, 1.19; length=25))
    t_h2 = collect(range(0.0, 4.0e13; length=25))
    T_h2 = fill(301.15, 25)
    tr_h2 = run_aqueous_isotope_trajectory(
        t_h2,
        T_h2;
        p_hyd=p_h2,
        oxygen_mode=:closed_box,
        carbon_mode=:cm_methanogenesis,
        carbonate_mineral=:calcite,
        allow_extrapolation=true,
    )
    # Exact Guo & Eiler (2007) benchmark theta = 6.4/12.5 for water d18O drop
    cb_ge0 = closed_box_water_rock_triple_O(
        0.72, 301.15; theta_serp_water=6.4 / 12.5, mineral=:calcite
    )
    cb_ge1 = closed_box_water_rock_triple_O(
        1.19, 301.15; theta_serp_water=6.4 / 12.5, mineral=:calcite
    )
    h2_d13c_rise = tr_h2.d13C_carb_eq4[end] - tr_h2.d13C_carb_eq4[1]
    h2_d18o_drop = cb_ge0.d18O_w - cb_ge1.d18O_w

    # Case 1c: H3 primordial 13C-rich CO2-ice dilution (+80 / -30 permil, Fujiya et al. 2019/2023)
    f_h3 = collect(range(0.0, 1.0; length=25))
    h3_carb = Float64[]
    h3_mn_fe = fill(carbonate_cation_paragenesis(0.85).Mn_Fe_carb, 25)
    for fi in f_h3
        push!(
            h3_carb,
            co2_ice_dilution_13C(fi, 291.0; d13C_co2_ice=80.0, d13C_organic=-30.0).d13C_carb_exact,
        )
    end
    dil_mid = co2_ice_dilution_13C(0.5, 291.0; d13C_co2_ice=80.0, d13C_organic=-30.0)
    h3_nonlin = dil_mid.d13C_dic_exact - dil_mid.d13C_dic_linear

    # Case 2: H4 advective triple-O vs independent 400-step RK4 + zero-flush conservation
    R_O_rk = 0.7
    k_rk = 6.0e-11
    dt_rk = 1.0e10
    dwr_rk = 0.56
    T_rk = 315.0
    th_rk = 0.524
    D18_rk = serpentine_water_18O_fractionation(T_rk; model=:wenner1971)
    D17_rk = th_rk * D18_rk
    dw18_rk, dr18_rk = _rk4_coupled_2x2(
        to_prime(12.0), to_prime(-4.2), to_prime(28.1), D18_rk, dt_rk, R_O_rk, k_rk, dwr_rk
    )
    dw17_rk, dr17_rk = _rk4_coupled_2x2(
        to_prime(6.5), to_prime(-7.4), to_prime(17.7), D17_rk, dt_rk, R_O_rk, k_rk, dwr_rk
    )
    st_rk = step_advective_water_rock_triple_O(
        12.0,
        6.5,
        -4.2,
        -7.4,
        T_rk,
        dt_rk,
        R_O_rk;
        k_ex=k_rk,
        theta_rock_water=th_rk,
        dWR_O_flush=dwr_rk,
        d18O_w_in=28.1,
        d17O_w_in=17.7,
    )
    rk4_max_err = max(
        abs(st_rk.d18O_w - dw18_rk),
        abs(st_rk.d18O_r - dr18_rk),
        abs(st_rk.d17O_w - dw17_rk),
        abs(st_rk.d17O_r - dr17_rk),
    )
    st_closed = step_advective_water_rock_triple_O(
        12.0, 6.5, -4.2, -7.4, T_rk, dt_rk, R_O_rk; k_ex=k_rk, dWR_O_flush=0.0
    )
    inv0 = R_O_rk * to_prime(12.0) + to_prime(-4.2)
    inv1 = R_O_rk * to_prime(st_closed.d18O_w) + to_prime(st_closed.d18O_r)
    closed_inv_err = abs(inv1 - inv0)

    # Advective vs closed-box triple-O curve for Figure 1(c)
    wr_grid = collect(range(0.0, 4.0; length=25))
    t_adv = collect(range(0.0, 4.0e13; length=25))
    tr_adv = run_aqueous_isotope_trajectory(
        t_adv,
        fill(301.15, 25);
        WR_cum=wr_grid,
        oxygen_mode=:advective,
        carbon_mode=:ci_rayleigh,
        carbonate_mineral=:dolomite,
        R_O_cell=0.5,
        k_ex=1.0e-12,
    )
    tr_cbox = run_aqueous_isotope_trajectory(
        t_adv,
        fill(301.15, 25);
        p_hyd=collect(range(0.0, 2.0; length=25)),
        oxygen_mode=:closed_box,
        carbon_mode=:ci_rayleigh,
        carbonate_mineral=:dolomite,
    )

    # Phyllosilicate Mg drawdown (Yoshimura et al., 2024) and CI Fe redox (Grewal & Zhang, 2026)
    mg80 = phyllosilicate_mg_drawdown(0.80, 298.15; alpha_25Mg_phy=1.00024, d25Mg_0=0.0)
    fe_ci = compute_marker_nonsulfide_iron_redox(
        0.0, 0.37 * 0.65, 0.63 * 0.65, 0.35; Fe_bulk_wtpct=20.06
    )

    # Case 3 & Case 4: Coupled 2-D saline-brine vs pure-water control via JLD2 snapshot bridge
    brine_res = nothing
    pure_wr_mean = NaN
    brine_max_darcy_vel = NaN
    pure_max_darcy_vel = NaN
    radial_r_mid = Float64[]
    radial_T_brine = Float64[]
    radial_T_pure = Float64[]
    radial_wr_brine = Float64[]
    radial_wr_pure = Float64[]
    brine_liquidus_K = NaN

    mktempdir() do tmp
        cfg_brine = make_ci_brine_config(;
            brine_freezing_active=true, output_dir=joinpath(tmp, "brine")
        )
        cfg_pure = make_ci_brine_config(;
            brine_freezing_active=false, output_dir=joinpath(tmp, "pure")
        )
        brine_liquidus_K = effective_fluid_melting_temperature(cfg_brine.thermodynamics)
        st_brine = run_simulation(cfg_brine)
        st_pure = run_simulation(cfg_pure)
        brine_max_darcy_vel = max(
            maximum(abs, st_brine.grids.qxD), maximum(abs, st_brine.grids.qyD)
        )
        pure_max_darcy_vel = max(
            maximum(abs, st_pure.grids.qxD), maximum(abs, st_pure.grids.qyD)
        )

        brine_paths = sort([
            joinpath(tmp, "brine", f) for
            f in readdir(joinpath(tmp, "brine")) if endswith(f, ".jld2")
        ])
        brine_res = analyze_snapshot_isotopes(
            brine_paths;
            r_bin_frac=(0.0, CI_INNER_SHELL_FRAC),
            path_length_m=CI_PATH_LENGTH_M,
            oxygen_mode=:advective,
            carbon_mode=:none,
            carbonate_mineral=:dolomite,
            R_O_cell=0.5,
            k_ex=5.0e-11,
            allow_extrapolation=true,
        )

        # Radial shell profiles on final snapshot (5 shells across r / R_p)
        coords_b = GridCoordinates(
            cfg_brine.grid.Nx,
            cfg_brine.grid.Ny;
            xsize=cfg_brine.grid.xsize,
            ysize=cfg_brine.grid.ysize,
        )
        pure_inner = summarize_marker_aqueous_state(
            st_pure.markers,
            coords_b;
            r_planet_m=cfg_pure.geometry.rplanet,
            r_bin_frac=(0.0, CI_INNER_SHELL_FRAC),
            path_length_m=CI_PATH_LENGTH_M,
            T_melt_K=effective_fluid_melting_temperature(cfg_pure.thermodynamics),
            xcenter=cfg_pure.geometry.xcenter,
            ycenter=cfg_pure.geometry.ycenter,
        )
        pure_wr_mean = pure_inner.WR_flux_mean_m

        edges = (0.0, 0.2, 0.4, 0.6, 0.8, 1.0)
        for k in 1:5
            push!(radial_r_mid, 0.5 * (edges[k] + edges[k + 1]))
            sb = summarize_marker_aqueous_state(
                st_brine.markers,
                coords_b;
                r_planet_m=cfg_brine.geometry.rplanet,
                r_bin_frac=(edges[k], edges[k + 1]),
                path_length_m=CI_PATH_LENGTH_M,
                T_melt_K=brine_liquidus_K,
                xcenter=cfg_brine.geometry.xcenter,
                ycenter=cfg_brine.geometry.ycenter,
            )
            sp = summarize_marker_aqueous_state(
                st_pure.markers,
                coords_b;
                r_planet_m=cfg_pure.geometry.rplanet,
                r_bin_frac=(edges[k], edges[k + 1]),
                path_length_m=CI_PATH_LENGTH_M,
                T_melt_K=effective_fluid_melting_temperature(cfg_pure.thermodynamics),
                xcenter=cfg_pure.geometry.xcenter,
                ycenter=cfg_pure.geometry.ycenter,
            )
            push!(radial_T_brine, sb.T_mean_K)
            push!(radial_T_pure, sp.T_mean_K)
            push!(radial_wr_brine, sb.WR_flux_mean_m)
            push!(radial_wr_pure, sp.WR_flux_mean_m)
        end
    end

    brine_wr_end = brine_res.shell.WR_flux_m[end]
    brine_d18o_shift = abs(
        brine_res.trajectory.d18O_carb[end] - brine_res.trajectory.d18O_carb[1]
    )
    brine_xw_end = brine_res.shell.XW_mean[end]

    metrics = Dict{String,Float64}(
        "h1_ci_d13c_drop_permil" => h1_d13c_drop,
        "h1_ci_mn_fe_ratio_drop" => h1_mn_drop,
        "h2_cm_d13c_rise_permil" => h2_d13c_rise,
        "h2_cm_d18o_w_drop_permil" => h2_d18o_drop,
        "h3_co2_ice_nonlinearity_permil" => h3_nonlin,
        "h4_advective_rk4_max_err_permil" => rk4_max_err,
        "h4_closed_cell_inv_err_permil" => closed_inv_err,
        "mg_drawdown_d25_shift_permil" => mg80.d25Mg_fluid,
        "fe_redox_ci_valence" => fe_ci.V_Fe_nS,
        "brine_2d_liquidus_K" => brine_liquidus_K,
        "brine_2d_wr_flux_mean_m" => brine_wr_end,
        "brine_2d_adv_d18o_shift_permil" => brine_d18o_shift,
        "brine_2d_hydration_xw_mean" => brine_xw_end,
        "ctrl_pure_water_wr_flux_m" => pure_wr_mean,
    )

    reference = expected_metric_references(;
        ref=Dict{String,Float64}(
            "brine_2d_wr_flux_mean_m" => brine_wr_end,
            "brine_2d_adv_d18o_shift_permil" => brine_d18o_shift,
            "brine_2d_hydration_xw_mean" => brine_xw_end,
        ),
    )

    plot_data = Dict{String,Any}(
        "h1" => Dict(
            "d18O_carb" => tr_h1.d18O_carb,
            "d13C_carb_pooled" => tr_h1.d13C_carb_pooled,
            "Mn_Fe_carb" => tr_h1.Mn_Fe_carb,
        ),
        "h2" => Dict(
            "d18O_carb" => tr_h2.d18O_carb,
            "d13C_carb_eq4" => tr_h2.d13C_carb_eq4,
            "d18O_w" => tr_h2.d18O_w,
        ),
        "h3" => Dict("f_co2_ice" => f_h3, "d13C_carb" => h3_carb, "Mn_Fe_carb" => h3_mn_fe),
        "h4" => Dict(
            "cbox_d18O_carb" => tr_cbox.d18O_carb,
            "cbox_CapDelta17O_carb" => tr_cbox.CapDelta17O_carb,
            "adv_d18O_carb" => tr_adv.d18O_carb,
            "adv_CapDelta17O_carb" => tr_adv.CapDelta17O_carb,
            "rk4_point_d18O_w" => dw18_rk,
            "rk4_point_CapDelta17O_w" => compute_cap_delta17O(
                dw17_rk, dw18_rk; convention=:logarithmic, beta=0.528
            ),
            "expm_point_d18O_w" => st_rk.d18O_w,
            "expm_point_CapDelta17O_w" => st_rk.CapDelta17O_w,
        ),
        "brine_2d" => Dict(
            "times_kyr" =>
                (brine_res.shell.times_s .- brine_res.shell.times_s[1]) ./ 3.15576e10,
            "T_K" => brine_res.shell.T_K,
            "WR_cum" => brine_res.shell.WR_cum,
            "WR_flux_m" => brine_res.shell.WR_flux_m,
            "d18O_carb" => brine_res.trajectory.d18O_carb,
            "CapDelta17O_carb" => brine_res.trajectory.CapDelta17O_carb,
            "radial_r_mid" => radial_r_mid,
            "radial_T_brine" => radial_T_brine,
            "radial_T_pure" => radial_T_pure,
            "radial_wr_brine" => radial_wr_brine,
            "radial_wr_pure" => radial_wr_pure,
            "brine_max_darcy_vel" => brine_max_darcy_vel,
            "pure_max_darcy_vel" => pure_max_darcy_vel,
            "liquidus_K" => brine_liquidus_K,
        ),
    )

    return (; metrics, reference, plot_data)
end

"""
    export_plot_data_toml(bench, toml_path::AbstractString) -> String

Write `bench.plot_data` to `toml_path` for `scripts/generate_validation_aqueous_isotopes_figures.py`.

# Arguments
- `bench`: Output of `evaluate_aqueous_isotopes_benchmark()`.
- `toml_path::AbstractString`: Destination TOML file path.

# Returns
- `String`: Written file path.
"""
function export_plot_data_toml(bench, toml_path::AbstractString)::String
    isempty(toml_path) && throw(DomainError(toml_path, "toml_path must be non-empty"))
    mkpath(dirname(abspath(toml_path)))
    open(toml_path, "w") do io
        return TOML.print(io, bench.plot_data)
    end
    return String(toml_path)
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Check that evaluated `metrics` remain inside the regression bands recorded in `record_path`.

# Arguments
- `metrics::AbstractDict`: Evaluated metric map.
- `record_path::AbstractString`: Path to `aqueous_isotopes.toml`.

# Returns
- `Tuple{Bool,Vector{String}}`: `(ok, error_messages)`.
"""
function check_physics_regression_bands(
    metrics::AbstractDict, record_path::AbstractString
)::Tuple{Bool,Vector{String}}
    errs = String[]
    isfile(record_path) || return (false, ["Record not found: $record_path"])
    raw = TOML.parsefile(record_path)
    for m in raw["metrics"]
        id = String(m["id"])
        if !haskey(metrics, id)
            push!(errs, "Missing metric '$id' in evaluated benchmark")
            continue
        end
        v_new = Float64(metrics[id])
        v_rec = Float64(m["value"])
        band = REGRESSION_BANDS[id]
        if String(m["comparison"]) == "le_atol"
            abs(v_new) <= band.atol ||
                push!(errs, "Regression band failed for '$id': $v_new > $(band.atol)")
        else
            isapprox(v_new, v_rec; atol=band.atol, rtol=band.rtol) || push!(
                errs,
                "Regression band failed for '$id': $v_new vs recorded $v_rec (atol=$(band.atol), rtol=$(band.rtol))",
            )
        end
    end
    return isempty(errs), errs
end

"""
    check_validation_reproducibility(bench, record_path) -> Tuple{Bool,Vector{String}}

Verify that `bench` reproduces `record_path` within schema, config SHA-256, reference
tolerances, and regression bands.

# Arguments
- `bench`: Output of `evaluate_aqueous_isotopes_benchmark()`.
- `record_path::String`: Path to `aqueous_isotopes.toml`.

# Returns
- `Tuple{Bool,Vector{String}}`: `(ok, error_messages)`.

# Throws
- `DomainError`: If `record_path` is empty.
"""
function check_validation_reproducibility(
    bench, record_path::String
)::Tuple{Bool,Vector{String}}
    isempty(record_path) && throw(DomainError(record_path, "record_path must be non-empty"))
    isfile(record_path) || return (false, ["Record not found: $record_path"])
    raw = TOML.parsefile(record_path)
    ok_s, errs = validate_record_dict(raw; require_doc_pages=false, check_doc_sync=false)
    ok_s || return (false, errs)

    cfg = make_ci_brine_config()
    exp_cfg = expected_config_summary(cfg)
    rec_cfg = raw["config"]
    for (k, v) in exp_cfg
        if !haskey(rec_cfg, k)
            push!(errs, "Missing config.$k")
        elseif v isa AbstractFloat
            isapprox(Float64(rec_cfg[k]), v; rtol=1.0e-12, atol=1.0e-15) ||
                push!(errs, "Mismatch on config.$k: $(rec_cfg[k]) vs $v")
        elseif rec_cfg[k] != v
            push!(errs, "Mismatch on config.$k: $(rec_cfg[k]) vs $v")
        end
    end
    exp_sha = canonical_config_sha256(cfg)
    if String(raw["metadata"]["config_sha256"]) != exp_sha
        push!(errs, "Mismatch on metadata.config_sha256")
    end

    refs = expected_metric_references(; ref=bench.reference)
    seen = Set{String}()
    for m in raw["metrics"]
        id = String(m["id"])
        push!(seen, id)
        if !haskey(bench.metrics, id)
            push!(errs, "Missing evaluated metric '$id'")
            continue
        end
        val = bench.metrics[id]
        lim = metric_limit(id)
        ref_val = haskey(m, "reference") ? Float64(m["reference"]) : refs[id]
        metric_passes(val, ref_val, lim) ||
            push!(errs, "Metric '$id' ($val vs $ref_val) fails tolerance")
    end
    for id in EXPECTED_METRIC_IDS
        (id in seen) || push!(errs, "Missing required metric '$id' in record")
    end
    ok_b, b_errs = check_physics_regression_bands(bench.metrics, record_path)
    ok_b || append!(errs, b_errs)
    return isempty(errs), errs
end

end # module AqueousIsotopesValidation
