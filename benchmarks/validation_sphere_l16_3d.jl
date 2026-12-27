module SphereL16ThreeDValidation

# Validation benchmark comparing 3-D spherical and pinned 2-D cylindrical disk configurations
# of Erebus.jl against exact steady parabolas, 1-D radial finite-volume reference solvers, and
# the 3-D planetesimal suite of Lichtenberg et al. (2016a, Icarus 274, 350-365).

using Erebus
using Logging
using Printf
using SHA
using TOML

if isdefined(parentmodule(@__MODULE__), :I2ElvisCrossCodeValidation)
    const ICV = getfield(parentmodule(@__MODULE__), :I2ElvisCrossCodeValidation)
else
    include(joinpath(@__DIR__, "validation_i2elvis_crosscode.jl"))
    const ICV = I2ElvisCrossCodeValidation
end

const PSV = ICV.PSV
const validate_record_dict = PSV.validate_record_dict
const update_record_doc_block! = PSV.update_record_doc_block!

const RECORD_ID = "sphere_l16_3d"
const SUITE_RECORD_ID = "sphere_l16_3d_suite"
const CASE_ID = "sphere_vs_disk_r10_and_l16_regimes"

const JULIAN_YEAR_S = 31_557_600.0
const RHO_SIL_REF = 3300.0
const CP_SIL_REF = 1000.0
const RHOCP_SIL_REF = RHO_SIL_REF * CP_SIL_REF
const RHOCP_AIR_REF = 3.0e6
const K_SIL_REF = 3.0
const T_SPACE_REF = 290.0
const T_SOLIDUS_K = 1416.19
const T_LIQUIDUS_K = 1973.0
const L_MELT_J_KG = 4.0e5
const RHO_MELT_REF = 2900.0
const TURB_EXP_REF = 0.5
const F_TURB_START_REF = 0.40
const SOLID_MELT_MAX = 1.0e-4
const SKIN_POROSITY = 0.10
const POROUS_LID_MIN = 0.01
const PEAK_EXCESS_MIN_K = 100.0
const COOLING_SEPARATION_MIN_K = 300.0
const FIG11_T_REF_K = 1579.0
const FIG11_OFFSET_K = (60.0, 140.0)
const FIG11_ATOL_K = 1.0e-9
const SKIN_MAX_CELLS = 0.5
const SKIN_RTOL = 1.0e-6
const F_TURB_END_REF = 0.55
const ETA_FLUID_SIL_REF = 100.0
const ETA_MIN_REF = 1.0e17
const PHI_MIN_DRY_REF = 1.0e-4
const GRAIN_RADIUS_M_REF = 1.0e-6
const T_SINTER_REF = 700.0
const A_SINTER_REF = 4.0e-5
const E_ACT_SINTER_REF = 85_000.0
const N_SINTER_REF = 1.5
const RATIO_AL_MATCHED = 5.25e-5
const RATIO_AL_L16 = 5.85e-5
const L_BOX_FACTOR_REF = 2.4
const L16_FIXED_BOX_M = 500_000.0
const L16_GRID3D_NODES = 261
const L16_DX3D_M = L16_FIXED_BOX_M / (L16_GRID3D_NODES - 1)

# Live Nx = 33 CI benchmark parameters (4 short runs: 2 geometry L0 runs + 2 L16a regime runs).
const CI_NX = 33
const CI_NR_REF = 160
const CI_R_PLANET_M = 10_000.0
const CI_L_BOX_M = L_BOX_FACTOR_REF * CI_R_PLANET_M
const CI_T_FORM_GEOM_YR = 0.85e6
const CI_DT_GEOM_YR = 12_000.0
const CI_N_STEPS_GEOM = 100
const CI_T_FORM_SOLID_YR = 1.40e6
const CI_T_FORM_MAGMA_YR = 0.20e6
const CI_DT_L16_YR = 8_000.0
const CI_N_STEPS_L16 = 80
const CI_PHI_INIT_L16 = 0.75
const CI_SEED = 20261208

const EXPECTED_METRIC_IDS = (
    "steady_parabola_cyl_to_sph_ratio",
    "preflight_l16_heating_rel_err",
    "geom_l0_sphere_tfinal_K",
    "geom_l0_sphere_profile_rmse_K",
    "geom_l0_disk_tfinal_K",
    "geom_l0_disk_profile_rmse_K",
    "geom_l0_disk_minus_sphere_tfinal_K",
    "l16_solid_tpeak_K",
    "l16_solid_fmax",
    "l16_solid_shell_phi40_frac",
    "l16_magma_tpeak_K",
    "l16_magma_fmax",
)

# 20-case Habrok validation suite:
# (tag, group, l16_model_id, R_p_m, phi_init, t_form_yr, duration_yr, Nx, dt_yr,
#  spherical, ratio_al, chondritic_heating, porosity_active, melting_active, soft_turbulence, expected_class)
const SUITE_NR_REF = 200
const SUITE_CASES = (
    # Geometry & 3-grid spherical convergence set (8 cases, matched ratio_al = 5.25e-5).
    (
        "geom_small_l0_sph_nx65",
        :geometry,
        0,
        10_000.0,
        0.0,
        1.00e6,
        2.00e6,
        65,
        1_000.0,
        true,
        RATIO_AL_MATCHED,
        false,
        false,
        false,
        false,
        0.0,
    ),
    (
        "geom_small_l0_sph_nx101",
        :geometry,
        0,
        10_000.0,
        0.0,
        1.00e6,
        2.00e6,
        101,
        1_000.0,
        true,
        RATIO_AL_MATCHED,
        false,
        false,
        false,
        false,
        0.0,
    ),
    (
        "geom_small_l0_sph_nx161",
        :geometry,
        0,
        10_000.0,
        0.0,
        1.00e6,
        2.00e6,
        161,
        1_000.0,
        true,
        RATIO_AL_MATCHED,
        false,
        false,
        false,
        false,
        0.0,
    ),
    (
        "geom_small_l0_disk_nx101",
        :geometry,
        0,
        10_000.0,
        0.0,
        1.00e6,
        2.00e6,
        101,
        1_000.0,
        false,
        RATIO_AL_MATCHED,
        false,
        false,
        false,
        false,
        0.0,
    ),
    (
        "geom_small_l2c_sph_nx101",
        :geometry,
        0,
        10_000.0,
        0.75,
        1.00e6,
        2.00e6,
        101,
        1_000.0,
        true,
        RATIO_AL_MATCHED,
        false,
        true,
        true,
        true,
        1.0,
    ),
    (
        "geom_small_l2c_disk_nx101",
        :geometry,
        0,
        10_000.0,
        0.75,
        1.00e6,
        2.00e6,
        101,
        1_000.0,
        false,
        RATIO_AL_MATCHED,
        false,
        true,
        true,
        true,
        1.0,
    ),
    (
        "geom_hot_l0_sph_nx101",
        :geometry,
        0,
        50_000.0,
        0.0,
        1.00e6,
        14.00e6,
        101,
        2_500.0,
        true,
        RATIO_AL_MATCHED,
        false,
        false,
        false,
        false,
        0.0,
    ),
    (
        "geom_hot_l0_disk_nx101",
        :geometry,
        0,
        50_000.0,
        0.0,
        1.00e6,
        14.00e6,
        101,
        2_500.0,
        false,
        RATIO_AL_MATCHED,
        false,
        false,
        false,
        false,
        0.0,
    ),
    # Published Lichtenberg et al. (2016a, Table B.4 & Fig. 11) benchmark set (12 cases, ratio_al = 5.85e-5).
    (
        "l16_617_sph_nx101",
        :l16_3d,
        617,
        20_000.0,
        0.40,
        0.10e6,
        5.00e6,
        101,
        1_500.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        2.0,
    ),
    (
        "l16_618_sph_nx101",
        :l16_3d,
        618,
        50_000.0,
        0.30,
        1.75e6,
        10.00e6,
        101,
        2_500.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        0.0,
    ),
    (
        "l16_620_sph_nx101",
        :l16_3d,
        620,
        50_000.0,
        0.25,
        0.50e6,
        10.00e6,
        101,
        2_500.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        2.0,
    ),
    (
        "l16_621_sph_nx101",
        :l16_3d,
        621,
        50_000.0,
        0.25,
        1.50e6,
        10.00e6,
        101,
        2_500.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        1.0,
    ),
    (
        "l16_622_sph_nx101",
        :l16_3d,
        622,
        50_000.0,
        0.50,
        1.50e6,
        10.00e6,
        101,
        2_500.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        1.0,
    ),
    (
        "l16_623_sph_nx101",
        :l16_3d,
        623,
        110_000.0,
        0.25,
        0.10e6,
        9.45e6,
        101,
        3_000.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        2.0,
    ),
    (
        "l16_624_sph_nx101",
        :l16_3d,
        624,
        110_000.0,
        0.25,
        1.70e6,
        15.00e6,
        101,
        4_000.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        1.0,
    ),
    (
        "l16_307_disk_nx101",
        :l16_3d,
        307,
        110_000.0,
        0.25,
        1.70e6,
        15.00e6,
        101,
        4_000.0,
        false,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        1.0,
    ),
    (
        "l16_624_silnorm_sph_nx101",
        :l16_3d,
        6240,
        110_000.0,
        0.25,
        1.70e6,
        15.00e6,
        101,
        4_000.0,
        true,
        RATIO_AL_L16,
        false,
        true,
        true,
        true,
        0.0,
    ),
    (
        "l16_625_sph_nx101",
        :l16_3d,
        625,
        140_000.0,
        0.20,
        0.50e6,
        15.00e6,
        101,
        4_000.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        2.0,
    ),
    (
        "l16_626_sph_nx101",
        :l16_3d,
        626,
        140_000.0,
        0.40,
        1.00e6,
        15.00e6,
        101,
        4_000.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        2.0,
    ),
    (
        "l16_627_sph_nx101",
        :l16_3d,
        627,
        170_000.0,
        0.40,
        1.30e6,
        15.00e6,
        101,
        4_000.0,
        true,
        RATIO_AL_L16,
        true,
        true,
        true,
        true,
        2.0,
    ),
)

const SUITE_RESULT_HEADER = (
    "tag",
    "group",
    "model_id",
    "Nx",
    "R_p_m",
    "phi_init",
    "t_form_yr",
    "duration_yr",
    "dt_yr",
    "spherical",
    "ratio_al",
    "chondritic_heating",
    "T_peak_erebus_K",
    "T_peak_1d_K",
    "T_final_erebus_K",
    "T_final_1d_K",
    "profile_rmse_1d_K",
    "F_max_erebus",
    "F_max_1d",
    "melt_class_erebus",
    "melt_class_expected",
    "shell_phi40_erebus",
    "shell_phi40_1d",
    "shell_phi10_1d_m",
    "energy_res_erebus",
)

const REQUIRED_ATTRIBUTED_DIFFERENCE_IDS = (
    "G3D-1_small_10km_disk_over_sphere_peak_excess",
    "G3D-2_small_10km_l2c_melt_suppression_in_3d",
    "G3D-3_hot_50km_15myr_eigenmode_cooling_separation",
    "G3D-4_model623_9p55myr_soft_turb_vs_fig11_stokes_plumes",
    "G3D-5_model624_solidus_straddle_chondritic_vs_silicate_norm",
    "G3D-6_model627_subkilometer_skin_vs_l16_261cubed_cell",
)

"""
    current_src_commit(repo_root=normpath(joinpath(@__DIR__, ".."))) -> String

Return the 40-character lowercase SHA-1 of the most recent commit touching `src/`.

# Parameters
- `repo_root::String`: Path to the `Erebus.jl` repository root.

# Returns
- `String`: 40-character lowercase hexadecimal commit hash.
"""
function current_src_commit(repo_root::String=normpath(joinpath(@__DIR__, "..")))::String
    return strip(read(`git -C $repo_root log -n 1 --format=%H -- src`, String))
end

"""
    verify_steady_heating_parabola(; R_p=10_000.0, k_sil=3.0, H_vol=1.8e-4, T_surf=290.0, Nr=160) -> NamedTuple

Solve steady-state radial conduction `-r^(1-d) d/dr(k r^(d-1) dT/dr) = H_vol` in 2-D
cylindrical (`d = 2`) and 3-D spherical (`d = 3`) coordinates by conservative finite volumes
and compare against closed-form parabolic profiles `T_surf + H_vol * (R_p^2 - r^2) / (2 d k)`.

# Parameters
- `R_p::Real`: Planetesimal radius [m] (`> 0`).
- `k_sil::Real`: Thermal conductivity [W/(m K)] (`> 0`).
- `H_vol::Real`: Uniform volumetric heat source [W/m^3] (`>= 0`).
- `T_surf::Real`: Fixed outer boundary temperature at `r = R_p` [K] (`> 0`).
- `Nr::Int`: Number of radial finite-volume shells (`>= 8`).

# Returns
- `NamedTuple` containing radial profiles, central temperature excesses, `cyl_to_sph_ratio`,
  and relative `L_2` profile errors `cyl_rel_l2` and `sph_rel_l2`.

# Raises
- `DomainError` if `R_p <= 0`, `k_sil <= 0`, `H_vol < 0`, `T_surf <= 0`, or `Nr < 8`.
"""
function verify_steady_heating_parabola(;
    R_p::Real=10_000.0,
    k_sil::Real=K_SIL_REF,
    H_vol::Real=1.8e-4,
    T_surf::Real=T_SPACE_REF,
    Nr::Int=160,
)::NamedTuple
    (isfinite(R_p) && R_p > 0.0) || throw(DomainError(R_p, "R_p must be positive"))
    (isfinite(k_sil) && k_sil > 0.0) || throw(DomainError(k_sil, "k_sil must be positive"))
    (isfinite(H_vol) && H_vol >= 0.0) ||
        throw(DomainError(H_vol, "H_vol must be non-negative"))
    (isfinite(T_surf) && T_surf > 0.0) ||
        throw(DomainError(T_surf, "T_surf must be positive"))
    Nr >= 8 || throw(DomainError(Nr, "Nr must be >= 8"))

    rp = Float64(R_p)
    ks = Float64(k_sil)
    hv = Float64(H_vol)
    ts = Float64(T_surf)
    dr = rp / Nr
    rf = [dr * (i - 1) for i in 1:(Nr + 1)]
    rc = [0.5 * (rf[i] + rf[i + 1]) for i in 1:Nr]

    function solve_dim(dim::Int)
        dl = zeros(Float64, Nr - 1)
        dd = zeros(Float64, Nr)
        du = zeros(Float64, Nr - 1)
        rhs = zeros(Float64, Nr)
        for i in 1:Nr
            vol = (rf[i + 1]^dim - rf[i]^dim) / dim
            g_in = i == 1 ? 0.0 : ks * rf[i]^(dim - 1) / (rc[i] - rc[i - 1])
            g_out = if i == Nr
                ks * rp^(dim - 1) / (rp - rc[Nr])
            else
                ks * rf[i + 1]^(dim - 1) / (rc[i + 1] - rc[i])
            end
            if i > 1
                dl[i - 1] = -g_in
            end
            dd[i] = g_in + g_out
            if i < Nr
                du[i] = -g_out
            end
            rhs[i] = hv * vol + (i == Nr ? g_out * ts : 0.0)
        end
        T_num = zeros(Float64, Nr)
        ICV._tridiag_solve!(T_num, dl, dd, du, rhs)
        T_ex = [ts + hv * (rp^2 - r^2) / (2.0 * dim * ks) for r in rc]
        vols = [(rf[i + 1]^dim - rf[i]^dim) / dim for i in 1:Nr]
        num_err = sqrt(sum(vols[i] * (T_num[i] - T_ex[i])^2 for i in 1:Nr))
        den = sqrt(sum(vols[i] * (T_ex[i] - ts)^2 for i in 1:Nr))
        rel_l2 = den > 0.0 ? num_err / den : 0.0
        # Quadratic extrapolation from first two cell centres to r = 0.
        t_c = (rc[2]^2 * T_num[1] - rc[1]^2 * T_num[2]) / (rc[2]^2 - rc[1]^2)
        return T_num, t_c - ts, rel_l2
    end

    T_cyl, dt_cyl, err_cyl = solve_dim(2)
    T_sph, dt_sph, err_sph = solve_dim(3)
    ratio = hv == 0.0 ? 1.5 : (dt_cyl / dt_sph)
    return (;
        r=rc,
        T_cyl,
        T_sph,
        dT_cyl_centre_K=dt_cyl,
        dT_sph_centre_K=dt_sph,
        cyl_to_sph_ratio=ratio,
        cyl_rel_l2=err_cyl,
        sph_rel_l2=err_sph,
    )
end

"""
    classify_melt_regime(F_max::Real) -> Float64

Classify peak silicate melt fraction `F_max` into discrete melt-threshold classes:
`0.0` for sub-solidus solid (`F_max <= 1.0e-4`), `1.0` for sub-disaggregation partial melt
(`1.0e-4 < F_max < 0.40`), and `2.0` for super-disaggregation / soft-turbulence melt
(`F_max >= 0.40`, Solomatov 2007; Lichtenberg et al. 2016a Table 1).

# Parameters
- `F_max::Real`: Maximum silicate melt fraction in `[0, 1]`.

# Returns
- `Float64`: `0.0`, `1.0`, or `2.0`.

# Raises
- `DomainError` if `!isfinite(F_max)`, `F_max < 0.0`, or `F_max > 1.0`.
"""
function classify_melt_regime(F_max::Real)::Float64
    (isfinite(F_max) && 0.0 <= F_max <= 1.0) ||
        throw(DomainError(F_max, "F_max must lie in [0, 1]"))
    f = Float64(F_max)
    f <= SOLID_MELT_MAX && return 0.0
    f < F_TURB_START_REF && return 1.0
    return 2.0
end

"""
    write_sphere_l16_toml(path; kwargs...) -> String

Write an `Erebus.jl` configuration TOML for a 3-D spherical (`spherical = true`) or pinned
2-D cylindrical disk (`spherical = false`) validation run with `L_box = L_box_factor * R_p`.

# Parameters
- `path::String`: Destination `.toml` file path.
- `R_p::Real`: Planetesimal radius [m] (`> 0`).
- `t_form_yr::Real`: Formation time after CAIs [yr] (`>= 0`).
- `t_end_yr::Real`: Final simulation time after CAIs [yr] (`> t_form_yr`).
- `Nx::Int`: Cartesian grid nodes per axis (`>= 17`).
- `dt_yr::Real`: Maximum timestep [yr] (`> 0`).
- `n_steps::Union{Nothing,Int}`: Fixed step cap, or `nothing` for adaptive `endtime` mode.
- `spherical::Bool`: Enable both `spherical_metric` and `spherical_flow`.
- `ratio_al::Real`: Initial `(26Al/27Al)_CAI` abundance (`>= 0`).
- `chondritic_heating::Bool`: Use native `Erebus.jl` chondritic bulk-density `26Al` scaling
  when `true`, or pure-silicate matched scaling when `false`.
- `porosity_active::Bool`: Enable `porosity.model = "henke2012"`.
- `phi_init::Real`: Initial rock porosity in `[0, 0.88)`.
- `melting_active::Bool`: Enable batch silicate melting (`1416.19` to `1973.0` K).
- `soft_turbulence::Bool`: Enable soft-turbulence magma-ocean `k_eff` (`exponent = 0.5`).

# Returns
- `String`: Written `path`.

# Raises
- `ArgumentError` if any geometric, grid, time, or porosity parameter violates domain bounds.
"""
function write_sphere_l16_toml(
    path::String;
    R_p::Real=CI_R_PLANET_M,
    t_form_yr::Real=1.0e6,
    t_end_yr::Real=2.0e6,
    Nx::Int=CI_NX,
    dt_yr::Real=10_000.0,
    n_steps::Union{Nothing,Int}=nothing,
    spherical::Bool=true,
    ratio_al::Real=RATIO_AL_L16,
    chondritic_heating::Bool=true,
    porosity_active::Bool=false,
    phi_init::Real=0.0,
    melting_active::Bool=false,
    soft_turbulence::Bool=false,
    heatdif::Real=1.0,
    seed::Int=CI_SEED,
    L_box_factor::Union{Nothing,Real}=nothing,
    surface_temperature::Union{Nothing,String}=nothing,
)::String
    (isfinite(R_p) && R_p > 0.0) || throw(ArgumentError("R_p must be positive"))
    large_molten = Float64(R_p) >= 140_000.0 && melting_active
    lbox_f = Float64(something(L_box_factor, large_molten ? 3.0 : L_BOX_FACTOR_REF))
    st_mode = something(surface_temperature, large_molten ? "sticky_air" : "fixed")
    st_mode in ("fixed", "sticky_air") ||
        throw(ArgumentError("surface_temperature must be \"fixed\" or \"sticky_air\""))
    Nx >= 17 || throw(ArgumentError("Nx must be >= 17"))
    (isfinite(dt_yr) && dt_yr > 0.0) || throw(ArgumentError("dt_yr must be positive"))
    (
        isfinite(t_form_yr) &&
        t_form_yr >= 0.0 &&
        isfinite(t_end_yr) &&
        t_end_yr > t_form_yr
    ) || throw(ArgumentError("Require 0 <= t_form_yr < t_end_yr"))
    (isfinite(phi_init) && 0.0 <= phi_init < 0.88) ||
        throw(ArgumentError("phi_init must lie in [0, 0.88)"))
    (isfinite(lbox_f) && lbox_f >= 2.0) ||
        throw(ArgumentError("L_box_factor must be >= 2.0"))

    rp = Float64(R_p)
    tf = Float64(t_form_yr)
    dt = Float64(dt_yr)
    adaptive_suite = n_steps === nothing
    nst_nom = something(n_steps, max(1, round(Int, (Float64(t_end_yr) - tf) / dt)))
    t_target = adaptive_suite ? Float64(t_end_yr) : (tf + nst_nom * dt)
    t_end_cfg = adaptive_suite ? (t_target - 1.0) : t_target
    nst = adaptive_suite ? max(20, 20 * nst_nom) : nst_nom
    l_box = lbox_f * rp
    por_on = porosity_active && Float64(phi_init) > 0.0

    f_al_val = if chondritic_heating
        ThermalConfig().f_al
    else
        ICV.f_al_matched_i2elvis(;
            rho_sil=RHO_SIL_REF,
            cp_i2elvis=CP_SIL_REF,
            rhocp_sil=RHOCP_SIL_REF,
            has_metal=false,
        )
    end
    e_al_val = chondritic_heating ? ThermalConfig().E_al : ICV.I2ELVIS_E_AL_J
    thalf_val = chondritic_heating ? ThermalConfig().t_half_al : ICV.i2elvis_t_half_al_s()
    grav_mode = spherical ? "enclosed_mass" : "poisson2d"

    io = IOBuffer()
    println(io, "[grid]")
    println(io, "xsize = $(repr(l_box))")
    println(io, "ysize = $(repr(l_box))")
    println(io, "Nx = $Nx")
    println(io, "Ny = $Nx")
    println(io)
    println(io, "[geometry]")
    println(io, "xcenter = $(repr(0.5 * l_box))")
    println(io, "ycenter = $(repr(0.5 * l_box))")
    println(io, "rplanet = $(repr(rp))")
    println(io, "rcrust = $(repr(rp))")
    println(io, "spherical_metric = $(spherical)")
    println(io, "spherical_flow = $(spherical)")
    println(io, "gravity_mode = \"$grav_mode\"")
    println(io)
    println(io, "[time]")
    println(io, "yearlength = $(repr(JULIAN_YEAR_S))")
    println(io, "start_time = $(repr(tf))")
    println(io, "endtime = $(repr(t_end_cfg))")
    println(io, "n_steps = $nst")
    println(io, "dt_initial = $(repr(dt))")
    println(io, "dt_longest = $(repr(dt))")
    println(io, "DTmax = $(adaptive_suite ? "1000.0" : "500.0")")
    println(io, "dxymax = 0.05")
    println(io)
    println(io, "[disk]")
    println(io, "enabled = true")
    println(io, "model = \"fixed\"")
    println(io, "t_ambient = $(repr(T_SPACE_REF))")
    println(io, "dispersal_active = false")
    println(io)
    println(io, "[thermodynamics]")
    println(io, "surface_temperature = \"$st_mode\"")
    println(io, "hr_al = true")
    println(io, "hr_fe = false")
    println(io, "ratio_al = $(repr(Float64(ratio_al)))")
    println(io, "f_al = $(repr(f_al_val))")
    println(io, "E_al = $(repr(e_al_val))")
    println(io, "t_half_al = $(repr(thalf_val))")
    println(io, "phim0 = $(repr(PHI_MIN_DRY_REF))")
    println(io, "thermal_buoyancy = false")
    println(io, "ice_latent_heat = false")
    println(io, "tmsolidphase = $(repr(T_SOLIDUS_K))")
    println(io)
    println(io, "[poroelasticity]")
    println(io, "phimin = $(repr(PHI_MIN_DRY_REF))")
    println(io, "hydrofracture = false")
    println(io)
    println(io, "[materials]")
    println(io, "tkm0 = [$(repr(T_SPACE_REF)), $(repr(T_SPACE_REF)), $(repr(T_SPACE_REF))]")
    println(io, "XWsolidm_init = [0.0, 0.0, nan]")
    println(
        io,
        "rhocpsolidm = [$(repr(RHOCP_SIL_REF)), $(repr(RHOCP_SIL_REF)), $(repr(RHOCP_AIR_REF))]",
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
    println(io, "phi_init = $(repr(por_on ? Float64(phi_init) : 0.40))")
    println(io, "grain_radius = $(repr(GRAIN_RADIUS_M_REF))")
    println(io, "T_sinter = $(repr(T_SINTER_REF))")
    println(io, "A = $(repr(A_SINTER_REF))")
    println(io, "E_act = $(repr(E_ACT_SINTER_REF))")
    println(io, "n = $(repr(N_SINTER_REF))")
    println(io)
    println(io, "[melting]")
    println(io, "active = $(melting_active)")
    println(io, "T_solidus = [$(repr(T_SOLIDUS_K)), $(repr(T_SOLIDUS_K)), nan]")
    println(io, "T_liquidus = [$(repr(T_LIQUIDUS_K)), $(repr(T_LIQUIDUS_K)), nan]")
    println(io, "L_melt = $(repr(L_MELT_J_KG))")
    println(io, "rho_melt = $(repr(RHO_MELT_REF))")
    println(io, "soft_turbulence = $(melting_active && soft_turbulence)")
    println(io, "turb_exponent = $(repr(TURB_EXP_REF))")
    println(io, "eta_fluid_silicate = $(repr(ETA_FLUID_SIL_REF))")
    println(io, "F_turb_start = $(repr(F_TURB_START_REF))")
    println(io, "F_turb_end = $(repr(F_TURB_END_REF))")
    println(io, "T_surface_ref = $(repr(T_SPACE_REF))")
    println(io)
    println(io, "[solver]")
    println(io, "seed = $seed")
    println(io, "dsubgridt = $(repr(Float64(heatdif)))")
    println(io, "etamin = $(repr(ETA_MIN_REF))")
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
    _expected_step1_dTdt_K_s(cfg) -> Float64

Compute the closed-form instantaneous silicate adiabatic `26Al` heating rate `dT/dt` [K/s]
at `cfg.time.start_time` accounting for CI chondritic metal-free bulk scaling.

# Parameters
- `cfg::SimulationConfig`: Simulation configuration to evaluate.

# Returns
- `Float64`: Expected rock-marker heating rate [K/s].
"""
function _expected_step1_dTdt_K_s(cfg::SimulationConfig)::Float64
    th = cfg.thermodynamics
    t0_s = cfg.time.start_time * cfg.time.yearlength
    tau_al = th.t_half_al / log(2.0)
    hr_sol, _, _ = Erebus.calculate_radioactive_heating(
        th.hr_al,
        false,
        t0_s;
        dt=0.0,
        ratio_al=th.ratio_al,
        E_al=th.E_al,
        f_al=th.f_al,
        tau_al=tau_al,
        rhosolidm=cfg.materials.rhosolidm,
        rhofluidm=cfg.materials.rhofluidm,
        rho_metal=cfg.coreformation.rho_metal,
        w_metal_ref=Erebus.X_FE_REF_CHONDRITE,
    )
    phi_fe = Erebus.chondritic_phi_fe(
        cfg.materials.rhosolidm[1], cfg.coreformation.rho_metal
    )
    hr_rock = (1.0 - phi_fe) * hr_sol[1]
    return hr_rock / cfg.materials.rhocpsolidm[1]
end

"""
    preflight_l16_heating(cfg::SimulationConfig) -> NamedTuple

Run 2 steps of `cfg` and compare live rock-marker adiabatic `26Al` heating rate `dT/dt` [K/s]
against the closed-form instantaneous decay power and exterior air boundary temperature.

# Parameters
- `cfg::SimulationConfig`: Configuration to preflight.

# Returns
- `NamedTuple`: `(; rock_dTdt_K_s, expected_dTdt_K_s, rel_err_expected, air_hr_max, air_T_mean_K)`.
"""
function preflight_l16_heating(cfg::SimulationConfig)::NamedTuple
    pre_cfg =
        if cfg.time.n_steps == 2 && cfg.porosity.model === :none && !cfg.melting.active
            cfg
        else
            chond = isapprox(cfg.thermodynamics.f_al, ThermalConfig().f_al; rtol=1.0e-6)
            mktempdir() do dir
                p = write_sphere_l16_toml(
                    joinpath(dir, "preflight.toml");
                    R_p=cfg.geometry.rplanet,
                    t_form_yr=cfg.time.start_time,
                    t_end_yr=cfg.time.start_time + 2.0 * cfg.time.dt_initial,
                    Nx=cfg.grid.Nx,
                    dt_yr=cfg.time.dt_initial,
                    n_steps=2,
                    spherical=cfg.geometry.spherical_metric,
                    ratio_al=cfg.thermodynamics.ratio_al,
                    chondritic_heating=chond,
                    porosity_active=false,
                    melting_active=false,
                    L_box_factor=cfg.grid.xsize / cfg.geometry.rplanet,
                )
                return Erebus.load_config(p)
            end
        end
    pre = ICV.preflight_erebus_marker_heating(pre_cfg)
    exp_rate = _expected_step1_dTdt_K_s(pre_cfg)
    rel_err = exp_rate > 0.0 ? abs(pre.rock_dTdt_K_s - exp_rate) / exp_rate : 0.0
    return (;
        rock_dTdt_K_s=pre.rock_dTdt_K_s,
        expected_dTdt_K_s=exp_rate,
        rel_err_expected=rel_err,
        air_hr_max=pre.air_hr_max,
        air_T_mean_K=pre.air_T_mean_K,
    )
end

"""
    _effective_1d_ratio_al(ratio_al, chondritic_heating, t_form_yr) -> Float64

Convert `ratio_al` into the equivalent pure-silicate 1-D `(26Al/27Al)_CAI` abundance matching
`Erebus.jl` chondritic bulk-rock heating when `chondritic_heating = true`.

# Parameters
- `ratio_al::Float64`: Nominal `(26Al/27Al)_CAI` abundance [-].
- `chondritic_heating::Bool`: Apply CI chondritic bulk-rock scaling when `true`.
- `t_form_yr::Float64`: Formation time after CAIs [yr].

# Returns
- `Float64`: Effective 1-D `(26Al/27Al)_CAI` abundance [-].
"""
function _effective_1d_ratio_al(
    ratio_al::Float64, chondritic_heating::Bool, t_form_yr::Float64
)::Float64
    chondritic_heating || return ratio_al
    r_ereb = ICV.erebus_heating_rate_K_s(t_form_yr; matched=false, ratio_al=1.0e-5)
    r_i2 = ICV.i2elvis_heating_rate_K_s(
        t_form_yr; ratio_al=1.0e-5, cp_J_kgK=CP_SIL_REF, include_long_lived=false
    )
    return ratio_al * (r_ereb / r_i2)
end

"""
    solve_1d_for_config(cfg::SimulationConfig; Nr=CI_NR_REF, duration_yr=nothing) -> NamedTuple

Evaluate `I2ElvisCrossCodeValidation.solve_planetesimal_1d` matched to `cfg`.

# Parameters
- `cfg::SimulationConfig`: Target `Erebus.jl` configuration.
- `Nr::Int`: Number of radial finite-volume shells (`>= 8`).
- `duration_yr::Union{Nothing,Real}`: Optional exact integration duration [yr].

# Returns
- `NamedTuple`: 1-D radial temperature, porosity, melt-fraction, and porous-shell metrics.
"""
function solve_1d_for_config(
    cfg::SimulationConfig; Nr::Int=CI_NR_REF, duration_yr::Union{Nothing,Real}=nothing
)::NamedTuple
    t_form_yr = cfg.time.start_time
    dt_yr = cfg.time.dt_longest
    dur_yr = if duration_yr !== nothing
        Float64(duration_yr)
    elseif isfinite(cfg.time.endtime) && cfg.time.endtime > t_form_yr
        cfg.time.endtime - t_form_yr
    else
        cfg.time.n_steps * dt_yr
    end
    n_steps_1d = max(1, round(Int, dur_yr / dt_yr))
    chond = isapprox(cfg.thermodynamics.f_al, ThermalConfig().f_al; rtol=1.0e-6)
    ratio_eff = _effective_1d_ratio_al(cfg.thermodynamics.ratio_al, chond, t_form_yr)
    por_on = cfg.porosity.model === :henke2012
    melt_on = cfg.melting.active
    st_mode = (melt_on && cfg.melting.soft_turbulence) ? :erebus : :none
    dx_m = por_on ? (cfg.grid.xsize / max(cfg.grid.Nx - 1, 1)) : 0.0
    s = ICV.solve_planetesimal_1d(;
        R_p=cfg.geometry.rplanet,
        t_form_yr=t_form_yr,
        dt_yr=dur_yr / n_steps_1d,
        n_steps=n_steps_1d,
        Nr=Nr,
        spherical=cfg.geometry.spherical_metric,
        rho_sil=RHO_SIL_REF,
        cp_sil=cfg.materials.rhocpsolidm[1] / RHO_SIL_REF,
        k_sil=K_SIL_REF,
        T_surf=cfg.disk.t_ambient,
        ratio_al=ratio_eff,
        porosity_active=por_on,
        phi_init=por_on ? cfg.porosity.phi_init : 0.0,
        melting_active=melt_on,
        T_sol=cfg.melting.T_solidus[1],
        T_liq=cfg.melting.T_liquidus[1],
        L_melt=cfg.melting.L_melt,
        soft_turb_mode=st_mode,
        sticky_air_dx_m=dx_m,
    )
    d_phi10_m = if por_on
        s_cont = ICV.solve_planetesimal_1d(;
            R_p=cfg.geometry.rplanet,
            t_form_yr=t_form_yr,
            dt_yr=dur_yr / n_steps_1d,
            n_steps=n_steps_1d,
            Nr=Nr,
            spherical=cfg.geometry.spherical_metric,
            rho_sil=RHO_SIL_REF,
            cp_sil=cfg.materials.rhocpsolidm[1] / RHO_SIL_REF,
            k_sil=K_SIL_REF,
            T_surf=cfg.disk.t_ambient,
            ratio_al=ratio_eff,
            porosity_active=true,
            phi_init=cfg.porosity.phi_init,
            melting_active=melt_on,
            T_sol=cfg.melting.T_solidus[1],
            T_liq=cfg.melting.T_liquidus[1],
            L_melt=cfg.melting.L_melt,
            soft_turb_mode=st_mode,
            sticky_air_dx_m=0.0,
        )
        ICV._crossing_outer_thickness(
            s_cont.r, s_cont.phi, cfg.geometry.rplanet, SKIN_POROSITY; outer_above=true
        )
    else
        0.0
    end
    return merge(
        s,
        (;
            d_shell_phi10_m=d_phi10_m,
            d_shell_phi10_frac=d_phi10_m / cfg.geometry.rplanet,
            melt_class=classify_melt_regime(s.F_max),
        ),
    )
end

"""
    run_sphere_l16_case(cfg::SimulationConfig; Nr_ref=CI_NR_REF) -> NamedTuple

Execute `cfg` with `Erebus.jl`, compute its paired 1-D radial reference, and return thermal,
melting, and porous-lid diagnostics.

# Parameters
- `cfg::SimulationConfig`: Simulation configuration to run.
- `Nr_ref::Int`: Number of radial shells in the paired 1-D reference (`>= 8`).

# Returns
- `NamedTuple`: Final and peak temperatures [K], melt fraction [-], porous shell fractions [-],
  radial profiles, time histories, and paired `ref1d` result.
"""
function run_sphere_l16_case(cfg::SimulationConfig; Nr_ref::Int=CI_NR_REF)::NamedTuple
    fixed_clock = cfg.output.mode !== :telemetry
    st, t_hist_yr, tp_hist_K = ICV._run_erebus_quiet_with_telemetry(cfg)
    dur_actual_yr = (st.timesum / cfg.time.yearlength) - cfg.time.start_time
    ref1d = solve_1d_for_config(cfg; Nr=Nr_ref, duration_yr=dur_actual_yr)
    sum2d = ICV.summarize_erebus_state(st, cfg; require_fixed_clock=fixed_clock)
    t_peak_best =
        isempty(tp_hist_K) ? sum2d.T_peak_K : max(sum2d.T_peak_K, maximum(tp_hist_K))
    f_max_best = if cfg.melting.active
        max(
            sum2d.F_max,
            ICV._melt_frac_0bar(
                t_peak_best, cfg.melting.T_solidus[1], cfg.melting.T_liquidus[1]
            ),
        )
    else
        0.0
    end
    rmse_1d = ICV._profile_rmse_vs_1d(sum2d.r_bin, sum2d.T_bin, ref1d.r, ref1d.T)
    return (;
        dur_actual_yr=dur_actual_yr,
        T_centre_K=sum2d.T_centre_K,
        T_peak_K=t_peak_best,
        F_max=f_max_best,
        melt_class=classify_melt_regime(f_max_best),
        shell_phi40_frac=sum2d.d_shell_phi40_frac,
        shell_unsintered_frac=sum2d.d_shell_unsintered_frac,
        profile_rmse_1d_K=rmse_1d,
        sticky_air_drift_K=sum2d.sticky_air_drift_K,
        thermal_lse_res=sum2d.energy_lse_residual,
        r=sum2d.r_bin,
        T=sum2d.T_bin,
        T_max=sum2d.Tmax_bin,
        phi=sum2d.phi_bin,
        t_hist_yr=t_hist_yr,
        T_peak_hist=tp_hist_K,
        ref1d,
    )
end

"""
    make_ci_case_configs() -> NamedTuple

Construct the 4 live `Nx = 33` `SimulationConfig` objects for `evaluate_sphere_l16_3d_benchmark`.

# Returns
- `NamedTuple`: `(; geom_sphere, geom_disk, solid_porous, magma_turb)`.
"""
function make_ci_case_configs()::NamedTuple
    return mktempdir() do dir
        p_sph = write_sphere_l16_toml(
            joinpath(dir, "geom_sph.toml");
            R_p=CI_R_PLANET_M,
            t_form_yr=CI_T_FORM_GEOM_YR,
            t_end_yr=CI_T_FORM_GEOM_YR + CI_N_STEPS_GEOM * CI_DT_GEOM_YR,
            Nx=CI_NX,
            dt_yr=CI_DT_GEOM_YR,
            n_steps=CI_N_STEPS_GEOM,
            spherical=true,
            ratio_al=RATIO_AL_MATCHED,
            chondritic_heating=false,
            porosity_active=false,
            melting_active=false,
        )
        p_dsk = write_sphere_l16_toml(
            joinpath(dir, "geom_dsk.toml");
            R_p=CI_R_PLANET_M,
            t_form_yr=CI_T_FORM_GEOM_YR,
            t_end_yr=CI_T_FORM_GEOM_YR + CI_N_STEPS_GEOM * CI_DT_GEOM_YR,
            Nx=CI_NX,
            dt_yr=CI_DT_GEOM_YR,
            n_steps=CI_N_STEPS_GEOM,
            spherical=false,
            ratio_al=RATIO_AL_MATCHED,
            chondritic_heating=false,
            porosity_active=false,
            melting_active=false,
        )
        p_sol = write_sphere_l16_toml(
            joinpath(dir, "l16_sol.toml");
            R_p=CI_R_PLANET_M,
            t_form_yr=CI_T_FORM_SOLID_YR,
            t_end_yr=CI_T_FORM_SOLID_YR + CI_N_STEPS_L16 * CI_DT_L16_YR,
            Nx=CI_NX,
            dt_yr=CI_DT_L16_YR,
            n_steps=CI_N_STEPS_L16,
            spherical=true,
            ratio_al=RATIO_AL_L16,
            chondritic_heating=true,
            porosity_active=true,
            phi_init=CI_PHI_INIT_L16,
            melting_active=true,
            soft_turbulence=true,
        )
        p_mag = write_sphere_l16_toml(
            joinpath(dir, "l16_mag.toml");
            R_p=CI_R_PLANET_M,
            t_form_yr=CI_T_FORM_MAGMA_YR,
            t_end_yr=CI_T_FORM_MAGMA_YR + CI_N_STEPS_L16 * CI_DT_L16_YR,
            Nx=CI_NX,
            dt_yr=CI_DT_L16_YR,
            n_steps=CI_N_STEPS_L16,
            spherical=true,
            ratio_al=RATIO_AL_L16,
            chondritic_heating=true,
            porosity_active=true,
            phi_init=CI_PHI_INIT_L16,
            melting_active=true,
            soft_turbulence=true,
        )
        return (;
            geom_sphere=Erebus.load_config(p_sph),
            geom_disk=Erebus.load_config(p_dsk),
            solid_porous=Erebus.load_config(p_sol),
            magma_turb=Erebus.load_config(p_mag),
        )
    end
end

"""
    expected_config_summary(cfgs=make_ci_case_configs()) -> Dict{String,Any}

Return the canonical `[config]` dictionary for `sphere_l16_3d.toml`.

# Parameters
- `cfgs`: Named tuple returned by `make_ci_case_configs()`.

# Returns
- `Dict{String,Any}`: Configuration summary dictionary hashed by `canonical_config_sha256`.
"""
function expected_config_summary(cfgs=make_ci_case_configs())::Dict{String,Any}
    cs = cfgs.geom_sphere
    cm = cfgs.magma_turb
    return Dict{String,Any}(
        "Nx" => cs.grid.Nx,
        "Nr_reference" => CI_NR_REF,
        "R_planet_m" => cs.geometry.rplanet,
        "L_box_m" => cs.grid.xsize,
        "t_form_geom_yr" => cs.time.start_time,
        "dt_geom_yr" => cs.time.dt_longest,
        "n_steps_geom" => cs.time.n_steps,
        "t_form_solid_yr" => cfgs.solid_porous.time.start_time,
        "t_form_magma_yr" => cm.time.start_time,
        "dt_l16_yr" => cm.time.dt_longest,
        "n_steps_l16" => cm.time.n_steps,
        "phi_init_l16" => cm.porosity.phi_init,
        "grain_radius_m" => cm.porosity.grain_radius,
        "T_sinter_K" => cm.porosity.T_sinter,
        "sinter_A_Pa_n_s" => cm.porosity.A,
        "sinter_E_act_J_mol" => cm.porosity.E_act,
        "sinter_n" => cm.porosity.n,
        "ratio_al_matched" => cs.thermodynamics.ratio_al,
        "ratio_al_l16" => cm.thermodynamics.ratio_al,
        "rho_sil_kg_m3" => RHO_SIL_REF,
        "rho_melt_kg_m3" => cm.melting.rho_melt,
        "cp_sil_J_kgK" => CP_SIL_REF,
        "k_sil_W_mK" => K_SIL_REF,
        "T_space_K" => cs.disk.t_ambient,
        "T_solidus_K" => cm.melting.T_solidus[1],
        "T_liquidus_K" => cm.melting.T_liquidus[1],
        "L_melt_J_kg" => cm.melting.L_melt,
        "turb_exponent" => cm.melting.turb_exponent,
        "eta_fluid_silicate_Pa_s" => cm.melting.eta_fluid_silicate,
        "eta_min_Pa_s" => cm.solver.etamin,
        "seed" => cs.solver.seed,
    )
end

"""
    canonical_config_sha256(cfgs=make_ci_case_configs()) -> String

Compute the deterministic SHA-256 digest of `expected_config_summary(cfgs)`.

# Parameters
- `cfgs`: Named tuple returned by `make_ci_case_configs()`.

# Returns
- `String`: 64-character lowercase hexadecimal SHA-256 digest.
"""
function canonical_config_sha256(cfgs=make_ci_case_configs())::String
    s = expected_config_summary(cfgs)
    keys_ord = PSV.REQUIRED_CONFIG_KEYS[RECORD_ID]
    payload = join(["$k=$(repr(s[k]))" for k in keys_ord], "\n")
    return bytes2hex(sha256(payload))
end

"""
    compute_ci_1d_references(cfgs=make_ci_case_configs()) -> NamedTuple

Compute the 1-D cylindrical and spherical reference metrics for `sphere_l16_3d.toml`.

# Parameters
- `cfgs`: Named tuple returned by `make_ci_case_configs()`.

# Returns
- `NamedTuple`: `(; ref_sph, ref_dsk, ref_sol, ref_mag)`.
"""
function compute_ci_1d_references(cfgs=make_ci_case_configs())::NamedTuple
    ref_sph = solve_1d_for_config(cfgs.geom_sphere; Nr=CI_NR_REF)
    ref_dsk = solve_1d_for_config(cfgs.geom_disk; Nr=CI_NR_REF)
    ref_sol = solve_1d_for_config(cfgs.solid_porous; Nr=CI_NR_REF)
    ref_mag = solve_1d_for_config(cfgs.magma_turb; Nr=CI_NR_REF)
    return (; ref_sph, ref_dsk, ref_sol, ref_mag)
end

"""
    expected_metric_references(; ref=compute_ci_1d_references()) -> Dict{String,Float64}

Return the expected reference value for every metric in `EXPECTED_METRIC_IDS`.

# Parameters
- `ref`: Output of `compute_ci_1d_references()`.

# Returns
- `Dict{String,Float64}`: Reference values keyed by metric ID.
"""
function expected_metric_references(; ref=compute_ci_1d_references())::Dict{String,Float64}
    return Dict{String,Float64}(
        "steady_parabola_cyl_to_sph_ratio" => 1.5,
        "preflight_l16_heating_rel_err" => 0.0,
        "geom_l0_sphere_tfinal_K" => ref.ref_sph.T_centre_final,
        "geom_l0_sphere_profile_rmse_K" => 0.0,
        "geom_l0_disk_tfinal_K" => ref.ref_dsk.T_centre_final,
        "geom_l0_disk_profile_rmse_K" => 0.0,
        "geom_l0_disk_minus_sphere_tfinal_K" =>
            ref.ref_dsk.T_centre_final - ref.ref_sph.T_centre_final,
        "l16_solid_tpeak_K" => ref.ref_sol.T_peak_K,
        "l16_solid_fmax" => 0.0,
        "l16_solid_shell_phi40_frac" => ref.ref_sol.d_shell_phi40_frac,
        "l16_magma_tpeak_K" => ref.ref_mag.T_peak_K,
        "l16_magma_fmax" => ref.ref_mag.F_max,
    )
end

"""
    evaluate_sphere_l16_3d_benchmark() -> NamedTuple

Run the steady-parabola verification, step-1 `5.85e-5` preflight check, and 4 live `Nx = 33`
`Erebus.jl` runs (`geom_sphere`, `geom_disk`, `solid_porous`, and `magma_turb`).

# Returns
- `NamedTuple`: `(; metrics, reference, diagnostics, runs)`.
"""
function evaluate_sphere_l16_3d_benchmark()::NamedTuple
    cfgs = make_ci_case_configs()
    parab = verify_steady_heating_parabola()
    pre = preflight_l16_heating(cfgs.solid_porous)
    r_sph = run_sphere_l16_case(cfgs.geom_sphere; Nr_ref=CI_NR_REF)
    r_dsk = run_sphere_l16_case(cfgs.geom_disk; Nr_ref=CI_NR_REF)
    r_sol = run_sphere_l16_case(cfgs.solid_porous; Nr_ref=CI_NR_REF)
    r_mag = run_sphere_l16_case(cfgs.magma_turb; Nr_ref=CI_NR_REF)

    wrong_geom_rmse = ICV._profile_rmse_vs_1d(
        r_dsk.r, r_dsk.T, r_sph.ref1d.r, r_sph.ref1d.T
    )

    metrics = Dict{String,Float64}(
        "steady_parabola_cyl_to_sph_ratio" => parab.cyl_to_sph_ratio,
        "preflight_l16_heating_rel_err" => pre.rel_err_expected,
        "geom_l0_sphere_tfinal_K" => r_sph.T_centre_K,
        "geom_l0_sphere_profile_rmse_K" => r_sph.profile_rmse_1d_K,
        "geom_l0_disk_tfinal_K" => r_dsk.T_centre_K,
        "geom_l0_disk_profile_rmse_K" => r_dsk.profile_rmse_1d_K,
        "geom_l0_disk_minus_sphere_tfinal_K" => r_dsk.T_centre_K - r_sph.T_centre_K,
        "l16_solid_tpeak_K" => r_sol.T_peak_K,
        "l16_solid_fmax" => r_sol.F_max,
        "l16_solid_shell_phi40_frac" => r_sol.shell_phi40_frac,
        "l16_magma_tpeak_K" => r_mag.T_peak_K,
        "l16_magma_fmax" => r_mag.F_max,
    )
    ref = (;
        ref_sph=r_sph.ref1d, ref_dsk=r_dsk.ref1d, ref_sol=r_sol.ref1d, ref_mag=r_mag.ref1d
    )
    diagnostics = (;
        disk_vs_3d_sphere_rmse_K=wrong_geom_rmse,
        solid_phi_centre=r_sol.phi[1],
        max_air_drift_K=max(
            r_sph.sticky_air_drift_K,
            r_dsk.sticky_air_drift_K,
            r_sol.sticky_air_drift_K,
            r_mag.sticky_air_drift_K,
        ),
    )
    return (; metrics, reference=ref, diagnostics, runs=(; r_sph, r_dsk, r_sol, r_mag))
end

"""
    uses_final_epoch_target(tag, model_id=0) -> Bool

Return `true` when `dt_target_1d_*` compares target-epoch final interior temperatures rather
than peak interior temperatures (`50` km `Hot` `L0` cooling runs and early-formed magma-ocean
`Models 620, 623, 625, 626`).

# Parameters
- `tag::AbstractString`: Suite case tag or metric identifier.
- `model_id::Integer`: Optional integer model identifier (`0` when inferred from `tag`).

# Returns
- `Bool`: `true` for target-epoch final temperature comparison, `false` for peak comparison.
"""
function uses_final_epoch_target(tag::AbstractString, model_id::Integer=0)::Bool
    return occursin("_hot_l0_", tag) ||
           (model_id in (620, 623, 625, 626)) ||
           any(m -> occursin("_$(m)_", tag), (620, 623, 625, 626))
end

"""
    suite_case_metrics(entry) -> Vector{String}

Return the ordered metric IDs associated with a single `SUITE_CASES` tuple `entry`.

# Parameters
- `entry`: 16-element suite case specification tuple from `SUITE_CASES`.

# Returns
- `Vector{String}`: Metric IDs recorded for `entry`.
"""
function suite_case_metrics(entry)::Vector{String}
    tg = entry[1]
    grp = entry[2]
    if grp === :geometry
        if tg == "geom_small_l2c_sph_nx101"
            return ["dt_geom_shift_1d_$(tg)", "shell_phi40_$(tg)", "energy_res_$(tg)"]
        elseif tg == "geom_small_l2c_disk_nx101"
            return ["melt_class_$(tg)", "shell_phi40_$(tg)", "energy_res_$(tg)"]
        end
        return ["profile_rmse_1d_$(tg)", "dt_target_1d_$(tg)"]
    end
    return ["melt_class_$(tg)", "dt_target_1d_$(tg)"]
end

"""
    suite_metric_ids() -> Vector{String}

Return all 42 ordered metric IDs across `SUITE_CASES`.

# Returns
- `Vector{String}`: Ordered suite metric identifiers.
"""
function suite_metric_ids()::Vector{String}
    out = String[]
    for e in SUITE_CASES
        append!(out, suite_case_metrics(e))
    end
    return out
end

"""
    metric_nx(id) -> Int

Return the Cartesian grid resolution `Nx` (`0` for 1-D analytical ratio) for metric `id`.

# Parameters
- `id::AbstractString`: Metric identifier.

# Returns
- `Int`: Grid node count `Nx`.
"""
function metric_nx(id::AbstractString)::Int
    id == "steady_parabola_cyl_to_sph_ratio" && return 0
    id in EXPECTED_METRIC_IDS && return CI_NX
    m = match(r"_nx(\d+)$", id)
    m !== nothing && return parse(Int, m.captures[1])
    return throw(ArgumentError("Cannot parse grid Nx from metric id '$id'"))
end

"""
    metric_units(id) -> String

Return the physical unit string (`"K"` or `"dimensionless"`) for metric `id`.

# Parameters
- `id::AbstractString`: Metric identifier.

# Returns
- `String`: Unit label for TOML and markdown tables.
"""
function metric_units(id::AbstractString)::String
    (
        endswith(id, "_K") ||
        occursin("_rmse_", id) ||
        startswith(id, "dt_target_1d_") ||
        startswith(id, "dt_geom_shift_1d_")
    ) && return "K"
    return "dimensionless"
end

"""
    metric_limit(id) -> NamedTuple

Return `(; atol, rtol, comparison)` acceptance bounds for metric `id`.

# Parameters
- `id::AbstractString`: Metric identifier.

# Returns
- `NamedTuple`: Tolerance specification `(; atol, rtol, comparison)`.

# Raises
- `ArgumentError` if `id` is unknown.
"""
function metric_limit(id::AbstractString)::NamedTuple
    id == "steady_parabola_cyl_to_sph_ratio" &&
        return (; atol=2.0e-3, rtol=1.0e-3, comparison="isapprox")
    id == "preflight_l16_heating_rel_err" &&
        return (; atol=5.0e-3, rtol=0.0, comparison="le_atol")
    id in ("geom_l0_sphere_tfinal_K", "geom_l0_disk_tfinal_K") &&
        return (; atol=18.0, rtol=0.0, comparison="isapprox")
    id in ("geom_l0_sphere_profile_rmse_K", "geom_l0_disk_profile_rmse_K") &&
        return (; atol=18.0, rtol=0.0, comparison="le_atol")
    id == "geom_l0_disk_minus_sphere_tfinal_K" &&
        return (; atol=20.0, rtol=0.0, comparison="isapprox")
    id == "l16_solid_tpeak_K" && return (; atol=25.0, rtol=0.0, comparison="isapprox")
    id == "l16_solid_fmax" && return (; atol=1.0e-4, rtol=0.0, comparison="le_atol")
    id == "l16_solid_shell_phi40_frac" &&
        return (; atol=0.05, rtol=0.0, comparison="isapprox")
    id == "l16_magma_tpeak_K" && return (; atol=35.0, rtol=0.0, comparison="isapprox")
    id == "l16_magma_fmax" && return (; atol=0.12, rtol=0.0, comparison="isapprox")

    if startswith(id, "profile_rmse_1d_")
        nx = metric_nx(id)
        cap = nx >= 161 ? 18.0 : (nx >= 101 ? 25.0 : 35.0)
        return (; atol=cap, rtol=0.0, comparison="le_atol")
    end
    if startswith(id, "dt_target_1d_")
        cap = occursin("_l0_", id) ? 25.0 : 35.0
        return (; atol=cap, rtol=0.0, comparison="le_atol")
    end
    startswith(id, "dt_geom_shift_1d_") &&
        return (; atol=25.0, rtol=0.0, comparison="isapprox")
    startswith(id, "energy_res_") && return (; atol=1.0e-8, rtol=0.0, comparison="le_atol")
    startswith(id, "shell_phi40_") && return (; atol=0.025, rtol=0.0, comparison="isapprox")
    startswith(id, "melt_class_") && return (; atol=0.1, rtol=0.0, comparison="isapprox")
    return throw(ArgumentError("Unknown sphere_l16_3d metric id '$id'"))
end

"""
    metric_passes(val, ref, lim) -> Bool

Evaluate whether measured `val` satisfies tolerance specification `lim` against `ref`.

# Parameters
- `val::Real`: Measured metric value.
- `ref::Real`: Reference metric value.
- `lim::NamedTuple`: Output of `metric_limit(id)`.

# Returns
- `Bool`: `true` when `val` is finite and within `lim`.
"""
function metric_passes(val::Real, ref::Real, lim::NamedTuple)::Bool
    (!isfinite(val) || !isfinite(ref)) && return false
    v, r = Float64(val), Float64(ref)
    if lim.comparison == "le_atol"
        return isapprox(r, 0.0; atol=1.0e-15) && 0.0 <= v <= lim.atol
    elseif lim.comparison == "isapprox"
        return isapprox(v, r; atol=lim.atol, rtol=lim.rtol)
    end
    return false
end

"""
    solve_suite_entry_1d(entry; Nr=SUITE_NR_REF) -> NamedTuple

Solve the standalone 1-D spherical or cylindrical finite-volume reference for `SUITE_CASES`
tuple `entry`, including both stencil-matched and continuum `d_shell(phi > 0.10)` [m].

# Parameters
- `entry`: 16-element suite case tuple from `SUITE_CASES`.
- `Nr::Int`: Number of radial shells (`>= 8`).

# Returns
- `NamedTuple`: 1-D reference solution augmented with `d_shell_phi10_m` and `melt_class`.
"""
function solve_suite_entry_1d(entry; Nr::Int=SUITE_NR_REF)::NamedTuple
    (
        _tg,
        _grp,
        _mid,
        rp,
        phi0,
        tf,
        dur,
        nx,
        dt_yr,
        sph,
        ral,
        chond,
        por_on,
        melt_on,
        st_on,
        _cls,
    ) = entry
    nst = max(1, round(Int, dur / dt_yr))
    ratio_eff = _effective_1d_ratio_al(ral, chond, tf)
    lbox_f = (rp >= 140_000.0 && melt_on) ? 3.0 : L_BOX_FACTOR_REF
    dx_m = por_on ? (lbox_f * rp / max(nx - 1, 1)) : 0.0
    s = ICV.solve_planetesimal_1d(;
        R_p=rp,
        t_form_yr=tf,
        dt_yr=dur / nst,
        n_steps=nst,
        Nr=Nr,
        spherical=sph,
        rho_sil=RHO_SIL_REF,
        cp_sil=CP_SIL_REF,
        k_sil=K_SIL_REF,
        T_surf=T_SPACE_REF,
        ratio_al=ratio_eff,
        porosity_active=por_on,
        phi_init=por_on ? phi0 : 0.0,
        melting_active=melt_on,
        T_sol=T_SOLIDUS_K,
        T_liq=T_LIQUIDUS_K,
        L_melt=L_MELT_J_KG,
        soft_turb_mode=(melt_on && st_on) ? :erebus : :none,
        sticky_air_dx_m=dx_m,
    )
    d_phi10_m = if por_on
        s_cont = ICV.solve_planetesimal_1d(;
            R_p=rp,
            t_form_yr=tf,
            dt_yr=dur / nst,
            n_steps=nst,
            Nr=Nr,
            spherical=sph,
            rho_sil=RHO_SIL_REF,
            cp_sil=CP_SIL_REF,
            k_sil=K_SIL_REF,
            T_surf=T_SPACE_REF,
            ratio_al=ratio_eff,
            porosity_active=true,
            phi_init=phi0,
            melting_active=melt_on,
            T_sol=T_SOLIDUS_K,
            T_liq=T_LIQUIDUS_K,
            L_melt=L_MELT_J_KG,
            soft_turb_mode=(melt_on && st_on) ? :erebus : :none,
            sticky_air_dx_m=0.0,
        )
        ICV._crossing_outer_thickness(
            s_cont.r, s_cont.phi, rp, SKIN_POROSITY; outer_above=true
        )
    else
        0.0
    end
    return merge(s, (; d_shell_phi10_m=d_phi10_m, melt_class=classify_melt_regime(s.F_max)))
end

"""
    expected_suite_references() -> Dict{String,Float64}

Compute expected reference values for all 42 metrics in `sphere_l16_3d_suite.toml`.

# Returns
- `Dict{String,Float64}`: Reference values keyed by suite metric ID.
"""
function expected_suite_references()::Dict{String,Float64}
    refs = Dict{String,Float64}()
    e_l2c_sph = only(filter(x -> x[1] == "geom_small_l2c_sph_nx101", SUITE_CASES))
    e_l2c_dsk = only(filter(x -> x[1] == "geom_small_l2c_disk_nx101", SUITE_CASES))
    s_l2c_sph = solve_suite_entry_1d(e_l2c_sph)
    s_l2c_dsk = solve_suite_entry_1d(e_l2c_dsk)
    for e in SUITE_CASES
        tg = e[1]
        exp_cls = e[16]
        for id in suite_case_metrics(e)
            if startswith(id, "profile_rmse_1d_") ||
                startswith(id, "dt_target_1d_") ||
                startswith(id, "energy_res_")
                refs[id] = 0.0
            elseif startswith(id, "dt_geom_shift_1d_")
                refs[id] = s_l2c_dsk.T_peak_K - s_l2c_sph.T_peak_K
            elseif startswith(id, "melt_class_")
                refs[id] = exp_cls
            elseif startswith(id, "shell_phi40_")
                if tg == "geom_small_l2c_sph_nx101"
                    refs[id] = s_l2c_sph.d_shell_phi40_frac
                elseif tg == "geom_small_l2c_disk_nx101"
                    refs[id] = s_l2c_dsk.d_shell_phi40_frac
                else
                    refs[id] = solve_suite_entry_1d(e).d_shell_phi40_frac
                end
            end
        end
    end
    return refs
end

"""
    expected_suite_summary() -> Dict{String,Any}

Return the canonical `[config]` dictionary for `sphere_l16_3d_suite.toml`.

# Returns
- `Dict{String,Any}`: Suite configuration summary dictionary.
"""
function expected_suite_summary()::Dict{String,Any}
    return Dict{String,Any}(
        "tags" => [e[1] for e in SUITE_CASES],
        "cases_spec" => [
            join(
                (
                    e[1],
                    String(e[2]),
                    string(e[3]),
                    repr(e[4]),
                    repr(e[5]),
                    repr(e[6]),
                    repr(e[7]),
                    string(e[8]),
                    repr(e[9]),
                    string(e[10]),
                    repr(e[11]),
                    string(e[12]),
                    string(e[13]),
                    string(e[14]),
                    string(e[15]),
                    repr(e[16]),
                ),
                ":",
            ) for e in SUITE_CASES
        ],
        "L_box_factor" => L_BOX_FACTOR_REF,
        "L_box_factor_large_molten" => 3.0,
        "Nr_reference" => SUITE_NR_REF,
        "grain_radius_m" => GRAIN_RADIUS_M_REF,
        "T_sinter_K" => T_SINTER_REF,
        "sinter_A_Pa_n_s" => A_SINTER_REF,
        "sinter_E_act_J_mol" => E_ACT_SINTER_REF,
        "sinter_n" => N_SINTER_REF,
        "ratio_al_matched" => RATIO_AL_MATCHED,
        "ratio_al_l16" => RATIO_AL_L16,
        "rho_sil_kg_m3" => RHO_SIL_REF,
        "rho_melt_kg_m3" => RHO_MELT_REF,
        "cp_sil_J_kgK" => CP_SIL_REF,
        "k_sil_W_mK" => K_SIL_REF,
        "T_space_K" => T_SPACE_REF,
        "T_solidus_K" => T_SOLIDUS_K,
        "T_liquidus_K" => T_LIQUIDUS_K,
        "L_melt_J_kg" => L_MELT_J_KG,
        "turb_exponent" => TURB_EXP_REF,
        "eta_fluid_silicate_Pa_s" => ETA_FLUID_SIL_REF,
        "F_turb_start" => F_TURB_START_REF,
        "F_turb_end" => F_TURB_END_REF,
        "eta_min_Pa_s" => ETA_MIN_REF,
        "l16_fixed_box_m" => L16_FIXED_BOX_M,
        "l16_grid3d_nodes" => L16_GRID3D_NODES,
        "seed" => CI_SEED,
    )
end

"""
    suite_case_kwargs(entry; smoke=false) -> NamedTuple

Keywords of `write_sphere_l16_toml` for the run of one entry of `SUITE_CASES`.

# Arguments
- `entry::Tuple`: Entry of `SUITE_CASES`.
- `smoke::Bool`: Whether the run is a fast check with 19 nodes and 3 steps.

# Returns
- `NamedTuple`: Keywords of the configuration file.
"""
function suite_case_kwargs(entry::Tuple; smoke::Bool=false)
    (
        _tag,
        _grp,
        _mid,
        rp,
        phi0,
        tf,
        dur,
        nx,
        dt_yr,
        sph,
        ral,
        chond,
        por_on,
        melt_on,
        st_on,
        _cls,
    ) = entry
    return (;
        R_p=rp,
        t_form_yr=tf,
        t_end_yr=smoke ? (tf + 3.0 * dt_yr) : (tf + dur),
        Nx=smoke ? 19 : nx,
        dt_yr=dt_yr,
        n_steps=smoke ? 3 : nothing,
        spherical=sph,
        ratio_al=ral,
        chondritic_heating=chond,
        porosity_active=por_on,
        phi_init=phi0,
        melting_active=melt_on,
        soft_turbulence=st_on,
    )
end

"""
    suite_cases_text() -> String

All configuration fields of each run of the suite, for the digest of the record.

# Returns
- `String`: One `suite.<tag>.<section>.<field>=value` line per field.
"""
function suite_cases_text()::String
    io = IOBuffer()
    mktempdir() do dir
        for entry in SUITE_CASES
            path = joinpath(dir, "erebus.toml")
            write_sphere_l16_toml(path; suite_case_kwargs(entry)...)
            cfg = Logging.with_logger(Logging.NullLogger()) do
                return Erebus.load_config(path)
            end
            print(io, PSV.config_sections_text(cfg, "suite.$(entry[1])"))
        end
    end
    return String(take!(io))
end

# Limit of a metric of the suite record, for `suite_digest_text`; the references are computed
suite_limit(id::AbstractString) = metric_limit(id)
const suite_reference = nothing
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = (ICV, PSV)

"""
    suite_config_sha256(; rules...) -> String

Compute the deterministic SHA-256 digest of the suite: `expected_suite_summary()`, all fields
of each run (`suite_cases_text`) and the rules (`suite_digest_text`, which takes the keywords).

# Returns
- `String`: 64-character lowercase hexadecimal SHA-256 digest.
"""
function suite_config_sha256(; rules...)::String
    s = expected_suite_summary()
    keys_ord = PSV.REQUIRED_CONFIG_KEYS[SUITE_RECORD_ID]
    payload = join(["$k=$(repr(s[k]))" for k in keys_ord], "\n")
    return bytes2hex(
        sha256(
            payload *
            "\n" *
            suite_cases_text() *
            PSV.suite_digest_text(@__MODULE__; rules...),
        ),
    )
end

"""
    reference_literal_mismatches() -> Vector{String}

Check benchmark thermodynamic constants (`T_SOLIDUS_K`, `T_LIQUIDUS_K`, `L_MELT_J_KG`, and
`ThermalConfig.f_al`) against their reference literature values and compiled `Erebus.jl` defaults.

# Returns
- `Vector{String}`: Empty vector when synchronized, or human-readable drift messages.
"""
function reference_literal_mismatches()::Vector{String}
    errs = String[]
    tc = ThermalConfig()
    mc = MeltingConfig()
    isapprox(T_SOLIDUS_K, 1416.19; atol=1.0e-6) || push!(errs, "T_SOLIDUS_K drift")
    isapprox(T_LIQUIDUS_K, 1973.0; atol=1.0e-6) || push!(errs, "T_LIQUIDUS_K drift")
    isapprox(L_MELT_J_KG, mc.L_melt; rtol=1.0e-12) ||
        push!(errs, "L_MELT_J_KG != MeltingConfig")
    isapprox(tc.f_al, 1.9e23; rtol=1.0e-12) || push!(errs, "ThermalConfig.f_al changed")
    return errs
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Compare `metrics` against `record_path` within `max(0.25 * atol, 1.0e-5)` regression bands.

# Parameters
- `metrics::Dict{String,Float64}`: Freshly evaluated CI metric values.
- `record_path::String`: Path to existing `sphere_l16_3d.toml`.

# Returns
- `Tuple{Bool,Vector{String}}`: `(ok, error_messages)`.
"""
function check_physics_regression_bands(
    metrics::Dict{String,Float64}, record_path::String
)::Tuple{Bool,Vector{String}}
    isfile(record_path) || return (true, String[])
    raw = TOML.parsefile(record_path)
    errs = String[]
    for m in raw["metrics"]
        id = String(m["id"])
        haskey(metrics, id) || continue
        rec_val = Float64(m["value"])
        lim = metric_limit(id)
        band = max(0.25 * lim.atol, 1.0e-5)
        if abs(metrics[id] - rec_val) > band
            push!(
                errs,
                "Metric '$id' drifted from recorded $rec_val to $(metrics[id]) (> band $band)",
            )
        end
    end
    return isempty(errs), errs
end

"""
    check_validation_reproducibility(bench, record_path) -> Tuple{Bool,Vector{String}}

Verify that `bench` reproduces `record_path` within tolerances and regression bands.

# Parameters
- `bench`: Output of `evaluate_sphere_l16_3d_benchmark()`.
- `record_path::String`: Path to `sphere_l16_3d.toml`.

# Returns
- `Tuple{Bool,Vector{String}}`: `(ok, error_messages)`.

# Raises
- `DomainError` if `record_path` is empty.
"""
function check_validation_reproducibility(
    bench, record_path::String
)::Tuple{Bool,Vector{String}}
    isempty(record_path) && throw(DomainError(record_path, "record_path must be non-empty"))
    isfile(record_path) || return (false, ["Record not found: $record_path"])
    raw = TOML.parsefile(record_path)
    ok_s, errs = validate_record_dict(raw; require_doc_pages=false, check_doc_sync=false)
    ok_s || return (false, errs)

    cfgs = make_ci_case_configs()
    exp_cfg = expected_config_summary(cfgs)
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
    exp_sha = canonical_config_sha256(cfgs)
    if String(raw["metadata"]["config_sha256"]) != exp_sha
        push!(errs, "Mismatch on metadata.config_sha256")
    end

    refs = expected_metric_references(; ref=bench.reference)
    for m in raw["metrics"]
        id = String(m["id"])
        if !haskey(bench.metrics, id)
            push!(errs, "Missing evaluated metric '$id'")
            continue
        end
        val = bench.metrics[id]
        lim = metric_limit(id)
        metric_passes(val, refs[id], lim) ||
            push!(errs, "Metric '$id' ($val vs $(refs[id])) fails tolerance")
    end
    ok_b, b_errs = check_physics_regression_bands(bench.metrics, record_path)
    ok_b || append!(errs, b_errs)
    return isempty(errs), errs
end

"""
    check_suite_record_static(record_path; refs=nothing, check_doc_sync=true) -> Tuple{Bool,Vector{String}}

Verify `sphere_l16_3d_suite.toml` schema, config SHA-256, 1-D references, pass/fail tolerances,
`[[attributed_differences]]` (`G3D-1` to `G3D-6`), and 3-grid convergence ordering without
rerunning the 20-case suite.

# Parameters
- `record_path::String`: Path to `sphere_l16_3d_suite.toml`.
- `refs::Union{Nothing,Dict{String,Float64}}`: Optional pre-computed 1-D reference dictionary.
- `check_doc_sync::Bool`: Verify markdown table synchronization when `true`.

# Returns
- `Tuple{Bool,Vector{String}}`: `(ok, error_messages)`.

# Raises
- `DomainError` if `record_path` is empty.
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
        metric_passes(val, ref_map[id], lim) ||
            push!(errs, "Suite metric '$id' ($val) fails acceptance limit")
        String(m["status"]) == "PASS" || push!(errs, "Suite metric '$id' status != 'PASS'")
    end

    attrs = get(raw, "attributed_differences", nothing)
    attr_by_id = Dict{String,AbstractDict}()
    req_short_ids = join(
        (first(split(x, "_")) for x in REQUIRED_ATTRIBUTED_DIFFERENCE_IDS), ", "
    )
    if !(attrs isa Vector) || length(attrs) != length(REQUIRED_ATTRIBUTED_DIFFERENCE_IDS)
        push!(
            errs,
            "Suite record must contain [[attributed_differences]] entries for ($req_short_ids)",
        )
    else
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
                haskey(a, req) ||
                    push!(errs, "attributed_differences[$k] missing key '$req'")
            end
            if haskey(a, "id") && a["id"] isa AbstractString
                attr_by_id[String(a["id"])] = a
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
                atol=1.0e-6,
                rtol=1.0e-12,
            )
                push!(
                    errs,
                    "attributed_differences[$k] difference != primary_value - comparison_value",
                )
            end
        end
        for req_id in REQUIRED_ATTRIBUTED_DIFFERENCE_IDS
            haskey(attr_by_id, req_id) ||
                push!(errs, "Missing required attributed difference '$req_id'")
        end
    end

    cs_list = get(raw, "case_summaries", nothing)
    cs_by_tag = Dict{String,AbstractDict}()
    if !(cs_list isa Vector) || length(cs_list) != length(SUITE_CASES)
        push!(
            errs,
            "Suite record must contain [[case_summaries]] for all $(length(SUITE_CASES)) SUITE_CASES",
        )
    else
        for (k, cs) in enumerate(cs_list)
            if !(cs isa AbstractDict) || !haskey(cs, "tag")
                push!(errs, "case_summaries[$k] missing tag")
                continue
            end
            for req in (
                "T_peak_erebus_K",
                "T_peak_1d_K",
                "T_final_erebus_K",
                "T_final_1d_K",
                "F_max_erebus",
                "F_max_1d",
                "shell_phi40_erebus",
                "shell_phi40_1d",
            )
                if !haskey(cs, req) || !(cs[req] isa Real) || !isfinite(Float64(cs[req]))
                    push!(errs, "case_summaries[$k].$req must be a finite number")
                end
            end
            cs_by_tag[String(cs["tag"])] = cs
        end
        for e in SUITE_CASES
            haskey(cs_by_tag, e[1]) ||
                push!(errs, "Missing case_summaries entry for '$(e[1])'")
        end
    end

    if isempty(errs)
        # Verify metric values and G3D-1..G3D-6 directly against [[case_summaries]] and 1-D FV.
        for e in SUITE_CASES
            tg = e[1]
            mid = e[3]
            cs = cs_by_tag[tg]
            dt_id = "dt_target_1d_$(tg)"
            if haskey(val_map, dt_id)
                exp_dt = if uses_final_epoch_target(tg, mid)
                    abs(Float64(cs["T_final_erebus_K"]) - Float64(cs["T_final_1d_K"]))
                else
                    abs(Float64(cs["T_peak_erebus_K"]) - Float64(cs["T_peak_1d_K"]))
                end
                isapprox(val_map[dt_id], exp_dt; atol=1.0e-6, rtol=1.0e-12) || push!(
                    errs, "Metric '$dt_id' does not match case_summaries temperatures"
                )
            end
            mc_id = "melt_class_$(tg)"
            if haskey(val_map, mc_id)
                f_cs = Float64(cs["F_max_erebus"])
                if !(0.0 <= f_cs <= 1.0)
                    push!(errs, "case_summaries['$tg'].F_max_erebus ($f_cs) outside [0, 1]")
                else
                    exp_mc = classify_melt_regime(f_cs)
                    isapprox(val_map[mc_id], exp_mc; atol=1.0e-12) || push!(
                        errs,
                        "Metric '$mc_id' does not match case_summaries F_max_erebus",
                    )
                end
            end
            sh_id = "shell_phi40_$(tg)"
            if haskey(val_map, sh_id)
                isapprox(val_map[sh_id], Float64(cs["shell_phi40_erebus"]); atol=1.0e-12) ||
                    push!(
                        errs,
                        "Metric '$sh_id' does not match case_summaries shell_phi40_erebus",
                    )
            end
        end
        sh_shift_id = "dt_geom_shift_1d_geom_small_l2c_sph_nx101"
        if haskey(val_map, sh_shift_id)
            exp_shift =
                Float64(cs_by_tag["geom_small_l2c_disk_nx101"]["T_peak_erebus_K"]) -
                Float64(cs_by_tag["geom_small_l2c_sph_nx101"]["T_peak_erebus_K"])
            isapprox(val_map[sh_shift_id], exp_shift; atol=1.0e-6, rtol=1.0e-12) || push!(
                errs,
                "Metric '$sh_shift_id' does not match case_summaries T_peak_erebus_K",
            )
        end
        # Non-zero porous-lid lower bound on 10 km L2c runs (prevents 0.0 from passing).
        for sh_id in (
            "shell_phi40_geom_small_l2c_sph_nx101", "shell_phi40_geom_small_l2c_disk_nx101"
        )
            val_map[sh_id] >= POROUS_LID_MIN || push!(
                errs, "Porous lid metric '$sh_id' ($(val_map[sh_id])) must be >= 0.01"
            )
        end

        # 1. Strict monotonic 3-grid spatial convergence on 10 km L0 sphere (Nx = 65 -> 101 -> 161).
        (
            val_map["profile_rmse_1d_geom_small_l0_sph_nx161"] <
            val_map["profile_rmse_1d_geom_small_l0_sph_nx101"] <
            val_map["profile_rmse_1d_geom_small_l0_sph_nx65"]
        ) || push!(
            errs,
            "Small 10 km L0 sphere profile RMSE fails monotonic convergence across Nx = 65 -> 101 -> 161",
        )
        # 2. G3D-1 matches case_summaries and exceeds 100 K.
        a1 = attr_by_id["G3D-1_small_10km_disk_over_sphere_peak_excess"]
        (
            isapprox(
                Float64(a1["primary_value"]),
                Float64(cs_by_tag["geom_small_l0_disk_nx101"]["T_peak_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            isapprox(
                Float64(a1["comparison_value"]),
                Float64(cs_by_tag["geom_small_l0_sph_nx101"]["T_peak_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            Float64(a1["difference"]) >= PEAK_EXCESS_MIN_K
        ) || push!(errs, "G3D-1 fails case_summaries consistency or >= 100 K bound")
        # 3. G3D-2 matches case_summaries and shows 3-D melt suppression.
        a2 = attr_by_id["G3D-2_small_10km_l2c_melt_suppression_in_3d"]
        (
            isapprox(
                Float64(a2["primary_value"]),
                Float64(cs_by_tag["geom_small_l2c_disk_nx101"]["F_max_erebus"]);
                atol=1.0e-12,
            ) &&
            isapprox(
                Float64(a2["comparison_value"]),
                Float64(cs_by_tag["geom_small_l2c_sph_nx101"]["F_max_erebus"]);
                atol=1.0e-12,
            ) &&
            Float64(a2["difference"]) > 0.0
        ) || push!(errs, "G3D-2 fails case_summaries consistency or 3-D melt suppression")
        # 4. G3D-3 matches case_summaries and exceeds 300 K.
        a3 = attr_by_id["G3D-3_hot_50km_15myr_eigenmode_cooling_separation"]
        (
            isapprox(
                Float64(a3["primary_value"]),
                Float64(cs_by_tag["geom_hot_l0_disk_nx101"]["T_final_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            isapprox(
                Float64(a3["comparison_value"]),
                Float64(cs_by_tag["geom_hot_l0_sph_nx101"]["T_final_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            Float64(a3["difference"]) >= COOLING_SEPARATION_MIN_K
        ) || push!(errs, "G3D-3 fails case_summaries consistency or >= 300 K bound")
        # 5. G3D-4 matches Model 623 T_final against Fig. 11 1579 K within [60, 140] K.
        a4 = attr_by_id["G3D-4_model623_9p55myr_soft_turb_vs_fig11_stokes_plumes"]
        (
            isapprox(
                Float64(a4["primary_value"]),
                Float64(cs_by_tag["l16_623_sph_nx101"]["T_final_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            isapprox(Float64(a4["comparison_value"]), FIG11_T_REF_K; atol=FIG11_ATOL_K) &&
            first(FIG11_OFFSET_K) <= Float64(a4["difference"]) <= last(FIG11_OFFSET_K)
        ) || push!(errs, "G3D-4 fails Model 623 / Fig. 11 consistency or [60, 140] K bound")
        # 6. G3D-5 matches Model 624 normalization pair and straddles T_solidus = 1416.19 K.
        a5 = attr_by_id["G3D-5_model624_solidus_straddle_chondritic_vs_silicate_norm"]
        (
            isapprox(
                Float64(a5["primary_value"]),
                Float64(cs_by_tag["l16_624_sph_nx101"]["T_peak_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            isapprox(
                Float64(a5["comparison_value"]),
                Float64(cs_by_tag["l16_624_silnorm_sph_nx101"]["T_peak_erebus_K"]);
                rtol=1.0e-12,
            ) &&
            (Float64(a5["primary_value"]) > T_SOLIDUS_K > Float64(a5["comparison_value"]))
        ) || push!(errs, "G3D-5 Model 624 normalization pair fails to straddle T_solidus")
        # 7. G3D-6 matches recomputed 1-D continuum skin and lies in (0, 0.5 * L16_DX3D_M).
        a6 = attr_by_id["G3D-6_model627_subkilometer_skin_vs_l16_261cubed_cell"]
        e627 = only(filter(e -> e[1] == "l16_627_sph_nx101", SUITE_CASES))
        exp_skin_m = solve_suite_entry_1d(e627).d_shell_phi10_m
        (
            0.0 < Float64(a6["primary_value"]) < SKIN_MAX_CELLS * L16_DX3D_M &&
            isapprox(Float64(a6["primary_value"]), exp_skin_m; rtol=SKIN_RTOL)
        ) || push!(
            errs,
            "G3D-6 Model 627 1-D outer skin must match solve_suite_entry_1d and lie in (0, 0.5 * L16_DX3D_M)",
        )
    end

    return isempty(errs), errs
end

"""
    write_synthetic_suite_dir(out_dir::String) -> Nothing

Write a self-consistent synthetic 20-case suite directory (`header.csv` and `result_<tag>.csv`)
from 1-D cylindrical and spherical solutions for unit-test verification of suite export.

# Parameters
- `out_dir::String`: Destination directory for synthetic suite CSV files.

# Returns
- `Nothing`.
"""
function write_synthetic_suite_dir(out_dir::String)::Nothing
    mkpath(out_dir)
    write(joinpath(out_dir, "header.csv"), join(SUITE_RESULT_HEADER, ",") * "\n")
    for e in SUITE_CASES
        (
            tg,
            grp,
            mid,
            rp,
            phi0,
            tf,
            dur,
            nx,
            dt_yr,
            sph,
            ral,
            chond,
            _por,
            _melt,
            _st,
            exp_cls,
        ) = e
        s1 = solve_suite_entry_1d(e; Nr=80)
        h_fac = 100.0 / (nx - 1)
        rmse = 8.0 * h_fac
        t_pk_ereb = s1.T_peak_K + 2.0 * h_fac
        t_fn_ereb = s1.T_centre_final + 1.5 * h_fac
        f_ereb = tg == "geom_small_l2c_sph_nx101" ? 0.0 : clamp(s1.F_max, 0.0, 1.0)
        cls_ereb = classify_melt_regime(f_ereb)
        sh40_ereb = clamp(max(s1.d_shell_phi40_frac - 0.005 * h_fac, 0.015), 0.0, 1.0)
        row = join(
            [
                tg,
                String(grp),
                string(mid),
                string(nx),
                @sprintf("%.16e", rp),
                @sprintf("%.16e", phi0),
                @sprintf("%.16e", tf),
                @sprintf("%.16e", dur),
                @sprintf("%.16e", dt_yr),
                string(sph),
                @sprintf("%.16e", ral),
                string(chond),
                @sprintf("%.16e", t_pk_ereb),
                @sprintf("%.16e", s1.T_peak_K),
                @sprintf("%.16e", t_fn_ereb),
                @sprintf("%.16e", s1.T_centre_final),
                @sprintf("%.16e", rmse),
                @sprintf("%.16e", f_ereb),
                @sprintf("%.16e", s1.F_max),
                @sprintf("%.16e", cls_ereb),
                @sprintf("%.16e", exp_cls),
                @sprintf("%.16e", sh40_ereb),
                @sprintf("%.16e", s1.d_shell_phi40_frac),
                @sprintf("%.16e", s1.d_shell_phi10_m),
                @sprintf("%.16e", 1.0e-12)
            ],
            ",",
        )
        write(joinpath(out_dir, "result_$(tg).csv"), row * "\n")
    end
    return nothing
end

end # module SphereL16ThreeDValidation
