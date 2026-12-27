module CoreFormationValidation

# One-dimensional spherical reference and coupled validation checks for iron-alloy core
# formation in a porous planetesimal: dry porosity sintering, 26Al heating, metal
# eutectic melting, Kozeny-Carman percolation, and hindered Stokes magma-ocean rain-out.

using Erebus
using StaticArrays
using Logging
using SHA
using TOML

if isdefined(parentmodule(@__MODULE__), :MagmaOceanConductivityValidation)
    const MOSV = getfield(parentmodule(@__MODULE__), :MagmaOceanConductivityValidation)
else
    include(joinpath(@__DIR__, "validation_magma_ocean_conductivity.jl"))
    const MOSV = MagmaOceanConductivityValidation
end
const MSV = MOSV.MSV
const PSV = MOSV.PSV
const validate_record_dict = PSV.validate_record_dict
const update_record_doc_block! = PSV.update_record_doc_block!

# Silicate rheology, melting and soft-turbulence constants.
const L_MELT_SIL = MSV.L_MELT
const T_SOL_SIL = MSV.T_SOL
const T_LIQ_SIL = MSV.T_LIQ
const ETA_SOLID_REF = 1.0e19
const ALPHA_ETA_REF = 28.0
const PHI_CRIT_SIL_REF = 0.40
const ETA_MELT_SIL_REF = 10.0
const ETA_MIN_CASE = 1.0e21
const ETA_MAX_CASE = 1.0e23
const ETA_FLUID_SIL_CASE = 1.0e11
const F_TURB_START_REF = 0.30
const F_TURB_END_REF = 0.50
const TURB_EXP_REF = 1.0 / 3.0
const DT_TURB_MIN_REF = 10.0
const T_SURF_TURB_REF = 300.0
const K_TURB_FLOOR_REF = 1.0e-3
const K_TURB_CUTOFF_REF = 1.0e6

# 60Fe decay constants matching ThermalConfig defaults.
const T_HALF_FE_S = 2_620_000.0 * 31_540_000.0
const F_FE_REF = 1.957e24
const E_FE_REF = 4.34e-13
const RATIO_FE_REF = 1.15e-8

# Metallic iron-sulfide thermophysical and segregation constants.
const RHO_METAL_LIQ = 5450.0
const RHO_METAL_SOL = 5700.0
const L_METAL_REF = 2.7e5
const T_EUTECTIC_REF = 1213.0
const DT_METAL_REF = 50.0
const K_METAL_COND = 30.0
const RHOCP_METAL_REF = 4.0e6
const XFE_INIT_REF = 0.20
const PHI_PACK_REF = 0.65
const K_METAL_PERM_CASE = 1.0e-13
const ETA_METAL_LIQ = 1.0e-2
const PERM_EXP_REF = 3.0
const PHI_CRIT_PERC_REF = 0.05
const PHI_RESIDUAL_REF = 0.02
const PHI0_PERM_REF = 0.10
const D_DROP_FIXED_REF = 5.0e-3
const HINDERED_EXP_REF = 4.5
const F_SETTLE_START_REF = 0.40
const F_PERC_END_REF = 0.50
const CFL_SETTLING_REF = 0.5
const MAX_SUBCYCLES_CASE = 20_000
const PHI_CORE_THRESHOLD_REF = 0.40
const PHI_DRY_METAL_MOBILE_REF = 1.0e-3

# Recorded percolation case (CI) and magma-ocean rain-out case (suite).
const CASE_ID = "percolation_r20_t0.85_phi0.25"
const RAINOUT_CASE_ID = "rainout_r50_t0.35_phi0.25"
const RECORD_ID = "core_formation"
const SUITE_RECORD_ID = "core_formation_suite"

const R_PLANET_PERC = 20_000.0
const L_BOX_PERC = 48_000.0
const T_FORM_YR_PERC = 0.85e6
const N_STEPS_PERC = 120
const DEPLETED_BAND_PERC_M = (10_500.0, 12_500.0)

const R_PLANET_RAINOUT = 50_000.0
const L_BOX_RAINOUT = 120_000.0
const T_FORM_YR_RAINOUT = 0.35e6
# Length of the rain-out case in steps of `DT_YR_CASE`; the temperature limit cuts most of them
const N_STEPS_RAINOUT = 80
const N_STEPS_CAP_RAINOUT = 5000
# Largest temperature change per step [K]: the default of the code, and one that no fixed step reaches
const DT_MAX_K_RAINOUT = 20.0
const DT_MAX_K_FIXED = 500.0
# Step of the 1-D rain-out reference [yr]
const DT_YR_REF_RAINOUT = 1.0e3
const DEPLETED_BAND_RAINOUT_M = (34_000.0, 40_000.0)

const PHI_INIT_CASE = 0.25
const DT_YR_CASE = 1.0e4
const NX_REFERENCE = 65
const NX_SUITE = 129
const NR_REFERENCE = 500
const TMAX_L2_T_MIN = 1100.0

# Validation tolerances fixed from discretization and resolution scalings.
const CORE_RADIUS_ATOL_CELLS = 1.25
const RAINOUT_RADIUS_ATOL_CELLS = 2.00
const CORE_T50_ATOL_YR_NX65 = 4.0e4
const CORE_T50_ATOL_YR_NX129 = 3.0e4
const DEPLETED_XFE_ATOL_NX65 = 0.025
const DEPLETED_XFE_ATOL_NX129 = 0.018
const CENTRE_TMAX_ATOL_NX65 = 32.0
const CENTRE_TMAX_ATOL_NX129 = 18.0
const TMAX_REL_L2_LIMIT_NX65 = 0.04
const TMAX_REL_L2_LIMIT_NX129 = 0.022
const RAINOUT_DEPLETED_XFE_LIMIT_NX65 = 0.010
# Limits of the peak (65 nodes) and of the end temperature (65 and 129 nodes) at the centre [K]
const RAINOUT_CENTRE_T_ATOL_NX65 = 10.0
const RAINOUT_CENTRE_T_ATOL_NX129 = 6.0
const IRON_DRIFT_LIMIT = 1.5e-5
const RAINOUT_IRON_DRIFT_LIMIT = 5.0e-5
const ENERGY_RESIDUAL_LIMIT = 1.0e-9
const ENTHALPY_RESIDUAL_LIMIT = 0.01

const REFERENCE_CF_CONSTANTS = (
    :L_MELT_SIL,
    :T_SOL_SIL,
    :T_LIQ_SIL,
    :ETA_SOLID_REF,
    :ALPHA_ETA_REF,
    :PHI_CRIT_SIL_REF,
    :ETA_MELT_SIL_REF,
    :ETA_MIN_CASE,
    :ETA_MAX_CASE,
    :ETA_FLUID_SIL_CASE,
    :F_TURB_START_REF,
    :F_TURB_END_REF,
    :TURB_EXP_REF,
    :DT_TURB_MIN_REF,
    :T_SURF_TURB_REF,
    :K_TURB_FLOOR_REF,
    :K_TURB_CUTOFF_REF,
    :T_HALF_FE_S,
    :F_FE_REF,
    :E_FE_REF,
    :RATIO_FE_REF,
    :RHO_METAL_LIQ,
    :RHO_METAL_SOL,
    :L_METAL_REF,
    :T_EUTECTIC_REF,
    :DT_METAL_REF,
    :K_METAL_COND,
    :RHOCP_METAL_REF,
    :XFE_INIT_REF,
    :PHI_PACK_REF,
    :K_METAL_PERM_CASE,
    :ETA_METAL_LIQ,
    :PERM_EXP_REF,
    :PHI_CRIT_PERC_REF,
    :PHI_RESIDUAL_REF,
    :PHI0_PERM_REF,
    :D_DROP_FIXED_REF,
    :HINDERED_EXP_REF,
    :F_SETTLE_START_REF,
    :F_PERC_END_REF,
    :CFL_SETTLING_REF,
    :MAX_SUBCYCLES_CASE,
    :PHI_CORE_THRESHOLD_REF,
    :PHI_DRY_METAL_MOBILE_REF,
)

"""
    reference_soft_turb_cf(; enabled=true, face_mode=:harmonic) -> NamedTuple

Return the 1-D soft-turbulence parameter tuple matching the core-formation validation
rheology (`eta_solid = 1.0e19`, `eta_min = 1.0e21`, `eta_fluid_sil = 1.0e11`).
"""
function reference_soft_turb_cf(; enabled::Bool=true, face_mode::Symbol=:harmonic)
    return MOSV.reference_soft_turb(;
        enabled,
        T_sol=T_SOL_SIL,
        T_liq=T_LIQ_SIL,
        eta_solid=ETA_SOLID_REF,
        alpha_eta=ALPHA_ETA_REF,
        phi_crit=PHI_CRIT_SIL_REF,
        eta_melt=ETA_MELT_SIL_REF,
        eta_min=ETA_MIN_CASE,
        eta_max=ETA_MAX_CASE,
        eta_fluid_sil=ETA_FLUID_SIL_CASE,
        F_start=F_TURB_START_REF,
        F_end=F_TURB_END_REF,
        turb_exponent=TURB_EXP_REF,
        dT_min=DT_TURB_MIN_REF,
        T_surf=T_SURF_TURB_REF,
        k_floor=K_TURB_FLOOR_REF,
        k_cutoff=K_TURB_CUTOFF_REF,
        face_mode,
    )
end

"""
    make_core_formation_config(; Nx, R_p, L_box, t_form_yr, n_steps, ...) -> SimulationConfig

Build a dry-porosity core-formation `SimulationConfig` with enclosed-mass gravity,
unmodified `1.0e19 Pa s` solid silicate viscosity, `solver.etamin = 1.0e21 Pa s`, and
`eta_fluid_silicate = 1.0e11 Pa s`.

Parameters
----------
Nx : Int
    Basic grid nodes per axis (`>= 5`).
R_p : Float64
    Planetesimal radius [m].
L_box : Float64
    Square domain side length [m].
t_form_yr : Float64
    Formation time after CAI condensation [yr].
n_steps : Int
    Number of time steps (`>= 1`).

Returns
-------
SimulationConfig
    Configured simulation struct.

Raises
------
DomainError
    If grid resolution, step count, radii, porosity, metal parameters, or viscosities are out of bounds.
"""
function make_core_formation_config(;
    Nx::Int=NX_REFERENCE,
    R_p::Float64=R_PLANET_PERC,
    L_box::Float64=L_BOX_PERC,
    t_form_yr::Float64=T_FORM_YR_PERC,
    n_steps::Int=N_STEPS_PERC,
    dt_yr::Float64=DT_YR_CASE,
    phi_init::Float64=PHI_INIT_CASE,
    Xfe_bulk::Float64=XFE_INIT_REF,
    percolation_active::Bool=true,
    settling_active::Bool=true,
    k_metal_ref::Float64=K_METAL_PERM_CASE,
    droplet_diameter_fixed::Float64=D_DROP_FIXED_REF,
    L_metal::Float64=L_METAL_REF,
    etamin::Float64=ETA_MIN_CASE,
    eta_fluid_silicate::Float64=ETA_FLUID_SIL_CASE,
    hr_al::Bool=true,
    hr_fe::Bool=false,
    spherical_metric::Bool=true,
    segregation_heating::Bool=true,
    max_subcycles::Int=MAX_SUBCYCLES_CASE,
    seed::Int=PSV.SEED_DEFAULT,
    dT_max_K::Float64=DT_MAX_K_FIXED,
    t_run_yr::Float64=3.0e7,
)::SimulationConfig
    Nx >= 5 || throw(DomainError(Nx, "Grid resolution Nx must be >= 5"))
    n_steps >= 1 || throw(DomainError(n_steps, "Number of steps n_steps must be >= 1"))
    (isfinite(R_p) && R_p > 0.0 && isfinite(L_box) && L_box > 2.0 * R_p) ||
        throw(DomainError((R_p, L_box), "Require positive finite R_p and L_box > 2 * R_p"))
    (isfinite(dt_yr) && dt_yr > 0.0) ||
        throw(DomainError(dt_yr, "Timestep dt_yr must be positive and finite"))
    (isfinite(t_form_yr) && t_form_yr >= 0.0) ||
        throw(DomainError(t_form_yr, "Formation time t_form_yr must be >= 0 and finite"))
    (isfinite(phi_init) && 0.0 <= phi_init <= 1.0) ||
        throw(DomainError(phi_init, "Initial porosity phi_init must be in [0, 1]"))
    (isfinite(Xfe_bulk) && 0.0 <= Xfe_bulk <= PHI_PACK_REF) ||
        throw(DomainError(Xfe_bulk, "Xfe_bulk must be in [0, $PHI_PACK_REF]"))
    (isfinite(k_metal_ref) && k_metal_ref >= 0.0) ||
        throw(DomainError(k_metal_ref, "k_metal_ref must be finite and >= 0"))
    (isfinite(droplet_diameter_fixed) && droplet_diameter_fixed > 0.0) ||
        throw(DomainError(droplet_diameter_fixed, "droplet_diameter_fixed must be > 0"))
    (isfinite(L_metal) && L_metal >= 0.0) ||
        throw(DomainError(L_metal, "L_metal must be finite and >= 0"))
    (
        isfinite(etamin) &&
        etamin > 0.0 &&
        isfinite(eta_fluid_silicate) &&
        eta_fluid_silicate > 0.0
    ) || throw(
        DomainError(
            (etamin, eta_fluid_silicate), "etamin and eta_fluid_silicate must be > 0"
        ),
    )
    max_subcycles >= 1 || throw(DomainError(max_subcycles, "max_subcycles must be >= 1"))
    k_a = PSV.k_porous_ref(PSV.K_SOL, min(phi_init, PSV.phi_cold(0.0), PSV.PHI_CAP))

    return SimulationConfig(;
        grid=GridConfig(; xsize=L_box, ysize=L_box, Nx=Nx, Ny=Nx),
        geometry=GeometryConfig(;
            rplanet=R_p,
            rcrust=R_p,
            xcenter=L_box / 2.0,
            ycenter=L_box / 2.0,
            spherical_metric=spherical_metric,
            metric_regularization_cells=0.5,
            gravity_mode=:enclosed_mass,
        ),
        time=TimeConfig(;
            start_time=t_form_yr,
            endtime=t_form_yr + t_run_yr,
            dt_initial=dt_yr,
            dt_longest=dt_yr,
            DTmax=dT_max_K,
            n_steps=n_steps,
        ),
        solver=SolverConfig(;
            seed=seed, hydromech_solver=:direct, etamin=etamin, etamax=ETA_MAX_CASE
        ),
        thermodynamics=ThermalConfig(;
            hr_al=hr_al,
            hr_fe=hr_fe,
            ratio_al=PSV.RATIO_AL_L16,
            phim0=PSV.PHIM0,
            thermal_buoyancy=false,
            surface_radiation=false,
            surface_temperature=:fixed,
            tmsolidphase=T_SOL_SIL,
        ),
        materials=MaterialConfig(;
            etasolidm=SVector{3,Float64}([ETA_SOLID_REF, ETA_SOLID_REF, 1.0e16]),
            etasolidmm=SVector{3,Float64}([ETA_SOLID_REF, ETA_SOLID_REF, 1.0e16]),
            ksolidm=SVector{3,Float64}([PSV.K_SOL, PSV.K_SOL, k_a]),
            rhocpsolidm=SVector{3,Float64}([PSV.RHOCP_SOL, PSV.RHOCP_SOL, PSV.RHOCP_AIR]),
            rhocpfluidm=SVector{3,Float64}([1.0e6, 1.0e6, PSV.RHOCP_AIR]),
            alphasolidm=SVector{3,Float64}([0.0, 0.0, 0.0]),
            alphafluidm=SVector{3,Float64}([0.0, 0.0, 0.0]),
            tkm0=SVector{3,Float64}([PSV.T_SPACE, PSV.T_SPACE, PSV.T_SPACE]),
            XWsolidm_init=SVector{3,Float64}([0.0, 0.0, NaN]),
        ),
        poroelasticity=PoroelasticConfig(; phimin=PSV.PHIM0, hydrofracture=false),
        porosity=PorosityConfig(; model=:henke2012, phi_init=phi_init),
        output=OutputConfig(;
            mode=:telemetry,
            telemetrystep=1,
            savematstep=n_steps + 10,
            visstep=n_steps + 10,
            save_final=false,
        ),
        reaction=ReactionConfig(; active=false),
        melting=MeltingConfig(;
            active=true,
            soft_turbulence=true,
            turb_exponent=TURB_EXP_REF,
            eta_fluid_silicate=eta_fluid_silicate,
            L_melt=L_MELT_SIL,
            T_solidus=SVector{3,Float64}([T_SOL_SIL, T_SOL_SIL, NaN]),
            T_liquidus=SVector{3,Float64}([T_LIQ_SIL, T_LIQ_SIL, NaN]),
            rho_melt=PSV.RHO_SOL,
        ),
        coreformation=CoreFormationConfig(;
            percolation_active=percolation_active,
            settling_active=settling_active,
            metal_density_mode=:constant,
            rho_metal=RHO_METAL_LIQ,
            rho_metal_solid=RHO_METAL_SOL,
            L_metal=L_metal,
            eta_metal=ETA_METAL_LIQ,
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
            droplet_diameter_fixed=droplet_diameter_fixed,
            hindered_exponent=HINDERED_EXP_REF,
            F_settle_start=F_SETTLE_START_REF,
            F_perc_end=F_PERC_END_REF,
            segregation_heating=segregation_heating,
            cfl_settling=CFL_SETTLING_REF,
            max_subcycles=max_subcycles,
        ),
        metal_partition=MetalPartitionConfig(;
            active=false, phi_core_threshold=PHI_CORE_THRESHOLD_REF
        ),
        venting=VentingConfig(; active=false),
        volatiles=VolatilesConfig(; active=false),
        retention=RetentionConfig(; active=false),
        escape=EscapeConfig(; active=false),
        atmosphere=AtmosphereConfig(; active=false),
        hydrothermal=HydrothermalConfig(; active=false),
        accretion=AccretionConfig(; active=false),
        telescoping=TelescopingConfig(; active=false),
        refractory=RefractoryConfig(; active=false),
        volatile_mixture=VolatileMixtureConfig(; active=false),
        magma_transport=MagmaTransportConfig(; active=false),
        redox=RedoxConfig(; active=false),
        magma_degassing=MagmaOceanDegassingConfig(; active=false),
        disk=DiskConfig(;
            enabled=true, model=:fixed, t_ambient=PSV.T_SPACE, dispersal_active=false
        ),
    )
end

"""
    make_percolation_case_config(; kwargs...) -> SimulationConfig

Return the `SimulationConfig` of the recorded percolation case (`R_p = 20 km`,
`t_form = 0.85 Myr`, `120` steps of `10 kyr`).
"""
function make_percolation_case_config(; kwargs...)
    return make_core_formation_config(;
        R_p=R_PLANET_PERC,
        L_box=L_BOX_PERC,
        t_form_yr=T_FORM_YR_PERC,
        n_steps=N_STEPS_PERC,
        kwargs...,
    )
end

"""
    make_rainout_case_config(; kwargs...) -> SimulationConfig

Return the `SimulationConfig` of the magma-ocean rain-out case (`R_p = 50 km`,
`t_form = 0.35 Myr`, `0.8 Myr` in steps of at most `10 kyr` and `20 K`).
"""
function make_rainout_case_config(; kwargs...)
    return make_core_formation_config(;
        R_p=R_PLANET_RAINOUT,
        L_box=L_BOX_RAINOUT,
        t_form_yr=T_FORM_YR_RAINOUT,
        n_steps=N_STEPS_CAP_RAINOUT,
        dT_max_K=DT_MAX_K_RAINOUT,
        t_run_yr=N_STEPS_RAINOUT * DT_YR_CASE,
        kwargs...,
    )
end

"""
    reference_literal_mismatches(cfg=make_percolation_case_config()) -> Vector{String}

Return diagnostic strings for any 1-D reference literal that disagrees with `cfg` or with
`Erebus.PHI_DRY_METAL_MOBILE`.
"""
function reference_literal_mismatches(
    cfg::SimulationConfig=make_percolation_case_config()
)::Vector{String}
    _, errors = MSV.check_reference_literals_match_config(cfg)
    m = cfg.melting
    mat = cfg.materials
    sol = cfg.solver
    th = cfg.thermodynamics
    cf = cfg.coreformation
    mp = cfg.metal_partition
    checks = (
        ("ETA_SOLID_REF (etasolidm[1])", ETA_SOLID_REF, mat.etasolidm[1]),
        ("ETA_SOLID_REF (etasolidm[2])", ETA_SOLID_REF, mat.etasolidm[2]),
        ("ETA_SOLID_REF (etasolidmm[1])", ETA_SOLID_REF, mat.etasolidmm[1]),
        ("ETA_SOLID_REF (etasolidmm[2])", ETA_SOLID_REF, mat.etasolidmm[2]),
        ("T_SOL_SIL (tmsolidphase)", T_SOL_SIL, th.tmsolidphase),
        ("T_HALF_FE_S", T_HALF_FE_S, th.t_half_fe),
        ("F_FE_REF", F_FE_REF, th.f_fe),
        ("E_FE_REF", E_FE_REF, th.E_fe),
        ("RATIO_FE_REF", RATIO_FE_REF, th.ratio_fe),
        ("ETA_MIN_CASE", ETA_MIN_CASE, sol.etamin),
        ("ETA_MAX_CASE", ETA_MAX_CASE, sol.etamax),
        ("ALPHA_ETA_REF", ALPHA_ETA_REF, m.alpha_eta),
        ("PHI_CRIT_SIL_REF", PHI_CRIT_SIL_REF, m.phi_crit),
        ("ETA_MELT_SIL_REF", ETA_MELT_SIL_REF, m.eta_melt),
        ("ETA_FLUID_SIL_CASE", ETA_FLUID_SIL_CASE, m.eta_fluid_silicate),
        ("F_TURB_START_REF", F_TURB_START_REF, m.F_turb_start),
        ("F_TURB_END_REF", F_TURB_END_REF, m.F_turb_end),
        ("TURB_EXP_REF", TURB_EXP_REF, m.turb_exponent),
        ("DT_TURB_MIN_REF", DT_TURB_MIN_REF, m.dT_turb_min),
        ("T_SURF_TURB_REF", T_SURF_TURB_REF, m.T_surface_ref),
        ("K_TURB_FLOOR_REF", K_TURB_FLOOR_REF, m.k_turb_floor),
        ("K_TURB_CUTOFF_REF", K_TURB_CUTOFF_REF, m.k_turb_cutoff),
        ("RHO_METAL_LIQ", RHO_METAL_LIQ, cf.rho_metal),
        ("RHO_METAL_SOL", RHO_METAL_SOL, cf.rho_metal_solid),
        ("L_METAL_REF", L_METAL_REF, cf.L_metal),
        ("T_EUTECTIC_REF", T_EUTECTIC_REF, cf.T_eutectic),
        ("DT_METAL_REF", DT_METAL_REF, cf.dT_metal),
        ("K_METAL_COND", K_METAL_COND, cf.k_metal),
        ("RHOCP_METAL_REF", RHOCP_METAL_REF, cf.rhocp_metal),
        ("XFE_INIT_REF", XFE_INIT_REF, cf.Xfe_bulk),
        ("PHI_PACK_REF", PHI_PACK_REF, cf.phi_pack),
        ("K_METAL_PERM_CASE", K_METAL_PERM_CASE, cf.k_metal_ref),
        ("ETA_METAL_LIQ", ETA_METAL_LIQ, cf.eta_metal),
        ("PERM_EXP_REF", PERM_EXP_REF, cf.perm_exponent),
        ("PHI_CRIT_PERC_REF", PHI_CRIT_PERC_REF, cf.phi_crit_perc),
        ("PHI_RESIDUAL_REF", PHI_RESIDUAL_REF, cf.phi_residual),
        ("PHI0_PERM_REF", PHI0_PERM_REF, cf.phi0),
        ("D_DROP_FIXED_REF", D_DROP_FIXED_REF, cf.droplet_diameter_fixed),
        ("HINDERED_EXP_REF", HINDERED_EXP_REF, cf.hindered_exponent),
        ("F_SETTLE_START_REF", F_SETTLE_START_REF, cf.F_settle_start),
        ("F_PERC_END_REF", F_PERC_END_REF, cf.F_perc_end),
        ("CFL_SETTLING_REF", CFL_SETTLING_REF, cf.cfl_settling),
        ("MAX_SUBCYCLES_CASE", Float64(MAX_SUBCYCLES_CASE), Float64(cf.max_subcycles)),
        ("PHI_CORE_THRESHOLD_REF", PHI_CORE_THRESHOLD_REF, mp.phi_core_threshold),
        ("PHI_DRY_METAL_MOBILE_REF", PHI_DRY_METAL_MOBILE_REF, Erebus.PHI_DRY_METAL_MOBILE),
    )
    for (name, lit, val) in checks
        isapprox(lit, val; rtol=1.0e-14, atol=0.0) || push!(
            errors, "Reference literal $name ($lit) does not match config value ($val)"
        )
    end
    return errors
end

"""
    check_reference_literals_match_config(cfg=make_percolation_case_config()) -> Bool

Return `true` when every constant of the 1-D core-formation reference matches `cfg` and
`Erebus.PHI_DRY_METAL_MOBILE`.
"""
function check_reference_literals_match_config(
    cfg::SimulationConfig=make_percolation_case_config()
)::Bool
    return isempty(reference_literal_mismatches(cfg))
end

# -----------------------------------------------------------------------------
# Standalone 1-D Constitutive Laws (no Erebus physics calls)
# -----------------------------------------------------------------------------

"""
    _ramp(x, x0, w) -> Float64

Clamp linear ramp `(x - x0) / w` onto `[0, 1]`.

Parameters
----------
x : Real
    Input scalar (for example temperature [K]).
x0 : Float64
    Lower window threshold.
w : Float64
    Positive window width.

Returns
-------
Float64
    Dimensionless ramp value in `[0, 1]`.
"""
@inline _ramp(x::Real, x0::Float64, w::Float64)::Float64 =
    clamp((Float64(x) - x0) / w, 0.0, 1.0)

"""
    _hermite01(x, x0, x1) -> Float64

Evaluate smooth cubic Hermite transition `3 u^2 - 2 u^3` across `[x0, x1]`.

Parameters
----------
x, x0, x1 : Float64
    Coordinate and lower/upper transition endpoints (`x1 > x0`).

Returns
-------
Float64
    Smooth weight in `[0, 1]`.
"""
@inline function _hermite01(x::Float64, x0::Float64, x1::Float64)::Float64
    x <= x0 && return 0.0
    x >= x1 && return 1.0
    u = (x - x0) / (x1 - x0)
    return u * u * (3.0 - 2.0 * u)
end

"""
    metal_permeability_1d(phi_m; k_metal_ref, phi_crit_perc, perm_exponent, phi0) -> Float64

Modified Kozeny-Carman liquid-metal permeability [m^2] coded from raw constants.

Raises
------
DomainError
    If `phi_m` lies outside `[0, 1)` or parameters are unphysical.
"""
function metal_permeability_1d(
    phi_m::Real;
    k_metal_ref::Float64=K_METAL_PERM_CASE,
    phi_crit_perc::Float64=PHI_CRIT_PERC_REF,
    perm_exponent::Float64=PERM_EXP_REF,
    phi0::Float64=PHI0_PERM_REF,
)::Float64
    pm = Float64(phi_m)
    (isfinite(pm) && 0.0 <= pm < 1.0) ||
        throw(DomainError(pm, "phi_m must be finite and in [0, 1)"))
    (isfinite(k_metal_ref) && k_metal_ref >= 0.0) ||
        throw(DomainError(k_metal_ref, "k_metal_ref must be finite and >= 0"))
    (isfinite(phi_crit_perc) && 0.0 <= phi_crit_perc < 1.0) ||
        throw(DomainError(phi_crit_perc, "phi_crit_perc must be in [0, 1)"))
    (isfinite(perm_exponent) && perm_exponent >= 0.0) ||
        throw(DomainError(perm_exponent, "perm_exponent must be >= 0"))
    (isfinite(phi0) && 0.0 < phi0 < 1.0) ||
        throw(DomainError(phi0, "phi0 must be in (0, 1)"))
    pm <= phi_crit_perc && return 0.0
    phi_mob = pm - phi_crit_perc
    return k_metal_ref *
           (phi_mob / phi0)^perm_exponent *
           ((1.0 - phi_mob) / (1.0 - phi0))^(-2.0)
end

"""
    roscoe_viscosity_1d(F; eta_solid, alpha_eta, phi_crit, eta_melt, etamin, etamax, F_blend_width) -> Float64

Silicate suspension viscosity [Pa s] across solid creep, mush transition, and Roscoe
suspension regimes, coded from raw constants.

Raises
------
DomainError
    If `F` lies outside `[0, 1]` or viscosity parameters are invalid.
"""
function roscoe_viscosity_1d(
    F::Real;
    eta_solid::Float64=ETA_SOLID_REF,
    alpha_eta::Float64=ALPHA_ETA_REF,
    phi_crit::Float64=PHI_CRIT_SIL_REF,
    eta_melt::Float64=ETA_MELT_SIL_REF,
    etamin::Float64=0.01,
    etamax::Float64=ETA_MAX_CASE,
    F_blend_width::Float64=0.10,
)::Float64
    Fm = Float64(F)
    (isfinite(Fm) && 0.0 <= Fm <= 1.0) ||
        throw(DomainError(Fm, "Silicate melt fraction F must be finite and in [0, 1]"))
    (isfinite(eta_solid) && eta_solid > 0.0) ||
        throw(DomainError(eta_solid, "eta_solid must be positive and finite"))
    eta_raw = if Fm <= phi_crit
        exp(log(eta_solid) - alpha_eta * Fm)
    else
        pack_denom = max(1.0 - (1.0 - Fm) / (1.0 - phi_crit), 1.0e-12)
        log_roscoe = log(eta_melt) - 2.5 * log(pack_denom)
        log_crit = log(eta_solid) - alpha_eta * phi_crit
        log_target = min(log_roscoe, log_crit)
        F_end = min(phi_crit + F_blend_width, max(0.95, 0.5 * (phi_crit + 1.0)))
        if Fm < F_end && F_end > phi_crit
            w = _hermite01(Fm, phi_crit, F_end)
            exp((1.0 - w) * log_crit + w * log_target)
        else
            exp(log_target)
        end
    end
    return clamp(eta_raw, etamin, etamax)
end

"""
    trap_fraction_1d(F, phi_residual=PHI_RESIDUAL_REF; percolation_active=true, settling_active=true, F_settle_start=F_SETTLE_START_REF, F_perc_end=F_PERC_END_REF) -> Float64

Capillary-trapped residual metal fraction [-] across the disaggregation ramp `[F_settle_start, F_perc_end]`.

Raises
------
DomainError
    If `F` or `phi_residual` is outside `[0, 1]` or non-finite.
"""
function trap_fraction_1d(
    F::Real,
    phi_residual::Real=PHI_RESIDUAL_REF;
    percolation_active::Bool=true,
    settling_active::Bool=true,
    F_settle_start::Float64=F_SETTLE_START_REF,
    F_perc_end::Float64=F_PERC_END_REF,
)::Float64
    Fm = Float64(F)
    pr = Float64(phi_residual)
    (isfinite(Fm) && 0.0 <= Fm <= 1.0) ||
        throw(DomainError(Fm, "F must be finite and in [0, 1]"))
    (isfinite(pr) && 0.0 <= pr <= 1.0) ||
        throw(DomainError(pr, "phi_residual must be finite and in [0, 1]"))
    !percolation_active && return 0.0
    !settling_active && return pr
    return (1.0 - _hermite01(Fm, F_settle_start, F_perc_end)) * pr
end

"""
    godunov_settling_flux_1d(phi_D, phi_R, v0; hindered_exponent=HINDERED_EXP_REF, phi_pack=PHI_PACK_REF) -> Float64

Exact 1-D Godunov Riemann flux [m/s] for Richardson-Zaki hindered Stokes settling
`q(phi) = v0 * phi * (1 - phi / phi_pack)^m`.

Raises
------
DomainError
    If concentrations, `v0`, `hindered_exponent`, or `phi_pack` are non-finite or out of bounds.
"""
function godunov_settling_flux_1d(
    phi_D::Real,
    phi_R::Real,
    v0::Real;
    hindered_exponent::Float64=HINDERED_EXP_REF,
    phi_pack::Float64=PHI_PACK_REF,
)::Float64
    pd_raw, pr_raw, v0f = Float64(phi_D), Float64(phi_R), Float64(v0)
    (isfinite(pd_raw) && -1.0e-12 <= pd_raw <= 1.0 + 1.0e-12) ||
        throw(DomainError(pd_raw, "phi_D must be finite and in [0, 1]"))
    (isfinite(pr_raw) && -1.0e-12 <= pr_raw <= 1.0 + 1.0e-12) ||
        throw(DomainError(pr_raw, "phi_R must be finite and in [0, 1]"))
    (isfinite(v0f) && v0f >= 0.0) || throw(DomainError(v0f, "v0 must be finite and >= 0"))
    (isfinite(hindered_exponent) && hindered_exponent >= 0.0) ||
        throw(DomainError(hindered_exponent, "hindered_exponent must be finite and >= 0"))
    (isfinite(phi_pack) && 0.0 < phi_pack <= 1.0) ||
        throw(DomainError(phi_pack, "phi_pack must be in (0, 1]"))
    iszero(v0f) && return 0.0
    q(p::Float64) =
        (p <= 0.0 || p >= phi_pack) ? 0.0 : v0f * p * (1.0 - p / phi_pack)^hindered_exponent
    pd = clamp(pd_raw, 0.0, phi_pack)
    pr = clamp(pr_raw, 0.0, phi_pack)
    q_d, q_r = q(pd), q(pr)
    pd <= pr && return min(q_d, q_r)
    q_max = max(q_d, q_r)
    phi_star = phi_pack / (hindered_exponent + 1.0)
    if pr < phi_star < pd && 0.0 < phi_star < phi_pack
        q_max = max(q_max, q(phi_star))
    end
    return q_max
end

"""
    rhocp_eff_1d(T, phi_d, Xfe; L_metal=L_METAL_REF, T_eutectic=T_EUTECTIC_REF, dT_metal=DT_METAL_REF, melting_active=true, L_melt=L_MELT_SIL, T_sol=T_SOL_SIL, T_liq=T_LIQ_SIL) -> Float64

Apparent volumetric heat capacity [J/(m^3 K)] with closed metal eutectic window
`[T_eutectic, T_eutectic + dT_metal]` and open silicate melting window `(T_sol, T_liq)`.

Raises
------
DomainError
    If `T`, `phi_d`, `Xfe`, `L_metal`, or window widths are non-finite or out of bounds.
"""
function rhocp_eff_1d(
    T::Real,
    phi_d::Real,
    Xfe::Real;
    L_metal::Float64=L_METAL_REF,
    T_eutectic::Float64=T_EUTECTIC_REF,
    dT_metal::Float64=DT_METAL_REF,
    melting_active::Bool=true,
    L_melt::Float64=L_MELT_SIL,
    T_sol::Float64=T_SOL_SIL,
    T_liq::Float64=T_LIQ_SIL,
)::Float64
    Tf, pf, xf = Float64(T), Float64(phi_d), Float64(Xfe)
    (isfinite(Tf) && Tf > 0.0) || throw(DomainError(Tf, "T must be positive and finite"))
    (isfinite(pf) && 0.0 <= pf <= 1.0) ||
        throw(DomainError(pf, "phi_d must be finite and in [0, 1]"))
    (isfinite(xf) && 0.0 <= xf <= 1.0) ||
        throw(DomainError(xf, "Xfe must be finite and in [0, 1]"))
    (isfinite(L_metal) && L_metal >= 0.0 && isfinite(dT_metal) && dT_metal > 0.0) ||
        throw(DomainError((L_metal, dT_metal), "Require L_metal >= 0 and dT_metal > 0"))
    (isfinite(T_sol) && isfinite(T_liq) && T_liq > T_sol) ||
        throw(DomainError((T_sol, T_liq), "Require finite T_liq > T_sol"))
    c_sil = PSV.RHOCP_SOL
    if melting_active && T_sol < Tf < T_liq
        c_sil += PSV.RHO_SOL * L_melt / (T_liq - T_sol)
    end
    c_met = RHOCP_METAL_REF
    if L_metal > 0.0 && T_eutectic <= Tf <= T_eutectic + dT_metal
        c_met += RHO_METAL_SOL * L_metal / dT_metal
    end
    return (1.0 - pf) * ((1.0 - xf) * c_sil + xf * c_met)
end

"""
    _step_decay_avg(dt_s, tau_s) -> Float64

Return step-averaged exponential decay factor `(1 - exp(-dt_s / tau_s)) / (dt_s / tau_s)`.

Parameters
----------
dt_s : Float64
    Step duration [s].
tau_s : Float64
    Mean decay lifetime [s].

Returns
-------
Float64
    Dimensionless step-average factor in `(0, 1]`.
"""
@inline function _step_decay_avg(dt_s::Float64, tau_s::Float64)::Float64
    iszero(dt_s) && return 1.0
    x = dt_s / tau_s
    x < 1.0e-8 && return evalpoly(x, (1.0, -0.5, 1.0 / 6.0, -1.0 / 24.0))
    return -expm1(-x) / x
end

"""
    radiogenic_heating_1d(t_s, dt_s, phi_d, Xfe; hr_al=true, hr_fe=false, Xfe_ref=XFE_INIT_REF) -> Float64

Volumetric radiogenic heating rate [W/m^3] of porous silicate-metal rock over `[t_s, t_s + dt_s]`
with lithophile `26Al` in silicate and siderophile `60Fe` following iron atoms.

Raises
------
DomainError
    If times, porosity, or metal fractions are non-finite or out of bounds.
"""
function radiogenic_heating_1d(
    t_s::Real,
    dt_s::Real,
    phi_d::Real,
    Xfe::Real;
    hr_al::Bool=true,
    hr_fe::Bool=false,
    Xfe_ref::Float64=XFE_INIT_REF,
)::Float64
    ts, dts, pf, xf = Float64(t_s), Float64(dt_s), Float64(phi_d), Float64(Xfe)
    (isfinite(ts) && ts >= 0.0 && isfinite(dts) && dts >= 0.0) ||
        throw(DomainError((ts, dts), "t_s and dt_s must be finite and >= 0"))
    (isfinite(pf) && 0.0 <= pf <= 1.0) ||
        throw(DomainError(pf, "phi_d must be finite and in [0, 1]"))
    (isfinite(xf) && 0.0 <= xf <= 1.0) ||
        throw(DomainError(xf, "Xfe must be finite and in [0, 1]"))
    (isfinite(Xfe_ref) && 0.0 <= Xfe_ref < 1.0) ||
        throw(DomainError(Xfe_ref, "Xfe_ref must be finite and in [0, 1)"))
    w_metal_ref =
        (Xfe_ref * RHO_METAL_LIQ) /
        (Xfe_ref * RHO_METAL_LIQ + (1.0 - Xfe_ref) * PSV.RHO_SOL)
    w_ci = PSV.X_FE
    w_metal_ci = min(w_metal_ref, w_ci)
    w_sil_ci = 1.0 - w_metal_ci
    q_sil = 0.0
    if hr_al
        q_al =
            (PSV.F_AL * PSV.RATIO_AL_L16 * PSV.E_AL / PSV.TAU_AL_S) *
            exp(-ts / PSV.TAU_AL_S) *
            _step_decay_avg(dts, PSV.TAU_AL_S)
        q_sil += q_al / w_sil_ci
    end
    hr_met = 0.0
    if hr_fe
        tau_fe = T_HALF_FE_S / log(2.0)
        q_fe =
            (F_FE_REF * RATIO_FE_REF * E_FE_REF / tau_fe) *
            exp(-ts / tau_fe) *
            _step_decay_avg(dts, tau_fe)
        q_fe_met = q_fe / w_ci
        q_sil += q_fe_met * (w_ci - w_metal_ci) / w_sil_ci
        hr_met = q_fe_met * RHO_METAL_LIQ
    end
    hr_sil = q_sil * PSV.RHO_SOL
    return (1.0 - pf) * ((1.0 - xf) * hr_sil + xf * hr_met)
end

# -----------------------------------------------------------------------------
# Standalone 1-D Spherical Coupled Core-Formation Solver
# -----------------------------------------------------------------------------

"""
    _hydrostatic_pressure_and_gravity(rho_tot, R) -> Tuple{Vector{Float64},Vector{Float64}}

Compute 1-D spherical hydrostatic pressure `P` [Pa] and enclosed-mass gravity `g_c` [m/s^2]
at shell centres for radial density profile `rho_tot` [kg/m^3] on `[0, R]` [m].
"""
function _hydrostatic_pressure_and_gravity(rho_tot::Vector{Float64}, R::Float64)
    Nr = length(rho_tot)
    dr = R / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    m_face = zeros(Nr + 1)
    for i in 1:Nr
        m_face[i + 1] = m_face[i] + rho_tot[i] * (4.0 * pi / 3.0) * (rf[i + 1]^3 - rf[i]^3)
    end
    g_c = [
        PSV.G_GRAV * (m_face[i] + rho_tot[i] * (4.0 * pi / 3.0) * (rc[i]^3 - rf[i]^3)) /
        rc[i]^2 for i in 1:Nr
    ]
    P = zeros(Nr)
    P[Nr] = rho_tot[Nr] * g_c[Nr] * 0.5 * dr
    for i in (Nr - 1):-1:1
        P[i] = P[i + 1] + 0.5 * (rho_tot[i] * g_c[i] + rho_tot[i + 1] * g_c[i + 1]) * dr
    end
    return P, g_c
end

"""
    _self_gravitational_energy(rho, R) -> Float64

Return total self-gravitational potential energy `U_grav` [J] (`<= 0`) of a spherical density
profile `rho` [kg/m^3] on `[0, R]` [m].
"""
function _self_gravitational_energy(rho::Vector{Float64}, R::Float64)::Float64
    Nr = length(rho)
    dr = R / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    m_enc = 0.0
    u_tot = 0.0
    for i in 1:Nr
        dV = (4.0 * pi / 3.0) * (rf[i + 1]^3 - rf[i]^3)
        dm = rho[i] * dV
        m_mid = m_enc + rho[i] * (4.0 * pi / 3.0) * (rc[i]^3 - rf[i]^3)
        u_tot -= PSV.G_GRAV * m_mid * dm / rc[i]
        m_enc += dm
    end
    return u_tot
end

"""
    _settling_deriv_abs_1d(phi, v0, m, phi_pack) -> Float64

Return `|dq / dphi|` [m/s] of hindered Stokes flux `q(phi) = v0 * phi * (1 - phi / phi_pack)^m`.
"""
@inline function _settling_deriv_abs_1d(
    phi::Float64, v0::Float64, m::Float64, phi_pack::Float64
)::Float64
    (v0 <= 0.0 || phi_pack <= 0.0 || phi < 0.0 || phi >= phi_pack) && return 0.0
    u = phi / phi_pack
    return v0 * (1.0 - u)^(m - 1.0) * abs(1.0 - (m + 1.0) * u)
end

"""
    _limit_inward_flux_1d!(flux_inward, req_inward, m_fe, m_solid, V, phi_trap, dt_sub) -> Nothing

Scale requested inward face volume transfers [m^3] over `dt_sub` [s] to satisfy donor capillary
trapping `phi_trap` and receiver packing `PHI_PACK_REF`.
"""
function _limit_inward_flux_1d!(
    flux_inward::Vector{Float64},
    req_inward::Vector{Float64},
    m_fe::Vector{Float64},
    m_solid::Vector{Float64},
    V::Vector{Float64},
    phi_trap::AbstractVector{Float64},
    dt_sub::Float64,
)
    Nr = length(V)
    @inbounds for i in 2:Nr
        r_req = req_inward[i - 1] * dt_sub
        if r_req <= 0.0
            flux_inward[i - 1] = 0.0
        else
            phi_m_D = clamp((m_fe[i] - m_solid[i]) / V[i], 0.0, 1.0)
            m_avail = max(phi_m_D - phi_trap[i], 0.0) * V[i]
            m_cap = max(PHI_PACK_REF - m_fe[i - 1] / V[i - 1], 0.0) * V[i - 1]
            a_out = r_req > m_avail ? (m_avail > 0.0 ? m_avail / r_req : 0.0) : 1.0
            a_in = r_req > m_cap ? (m_cap > 0.0 ? m_cap / r_req : 0.0) : 1.0
            flux_inward[i - 1] = r_req * min(a_out, a_in)
        end
    end
    return nothing
end

"""
    _godunov_wave_speed_1d(phi_D, phi_R, v0, m, phi_pack) -> Float64

Return maximum characteristic wave speed `max |dq / dphi|` [m/s] across `[min(phi_D, phi_R), max(phi_D, phi_R)]`.
"""
@inline function _godunov_wave_speed_1d(
    phi_D::Float64, phi_R::Float64, v0::Float64, m::Float64, phi_pack::Float64
)::Float64
    (v0 <= 0.0 || phi_pack <= 0.0) && return 0.0
    pa = clamp(min(phi_D, phi_R), 0.0, phi_pack)
    pb = clamp(max(phi_D, phi_R), 0.0, phi_pack)
    wmax = max(
        _settling_deriv_abs_1d(pa, v0, m, phi_pack),
        _settling_deriv_abs_1d(pb, v0, m, phi_pack),
    )
    if m > 1.0
        phi_inf = 2.0 * phi_pack / (m + 1.0)
        if pa < phi_inf < pb
            wmax = max(wmax, _settling_deriv_abs_1d(phi_inf, v0, m, phi_pack))
        end
    end
    return wmax
end

"""
    _face_rate_1d(phi_m_D, phi_tot_R, phi_trap_D, F_sil_D, drho_D, g_D, v0_D; percolation_active, settling_active, k_metal_ref) -> Tuple{Float64,Float64}

Return `(q_tot, c_max)` [m/s] combining donor Darcy percolation and Godunov hindered Stokes
settling across an active spherical shell face.
"""
@inline function _face_rate_1d(
    phi_m_D::Float64,
    phi_tot_R::Float64,
    phi_trap_D::Float64,
    F_sil_D::Float64,
    drho_D::Float64,
    g_D::Float64,
    v0_D::Float64;
    percolation_active::Bool,
    settling_active::Bool,
    k_metal_ref::Float64,
)::Tuple{Float64,Float64}
    phi_mob_D = max(phi_m_D - phi_trap_D, 0.0)
    (phi_mob_D <= 1.0e-15 || (PHI_PACK_REF - phi_tot_R) <= 1.0e-12) && return (0.0, 0.0)

    v_perc = 0.0
    c_perc = 0.0
    if percolation_active &&
        F_sil_D < F_PERC_END_REF &&
        phi_m_D > PHI_CRIT_PERC_REF &&
        phi_m_D > phi_trap_D &&
        drho_D > 0.0 &&
        g_D > 0.0
        phi_perm = min(phi_m_D, 1.0 - 1.0e-7)
        km = metal_permeability_1d(phi_perm; k_metal_ref=k_metal_ref)
        v_perc = (km / (phi_perm * ETA_METAL_LIQ)) * drho_D * g_D
        pmob = phi_perm - PHI_CRIT_PERC_REF
        c_perc = v_perc * phi_perm * (PERM_EXP_REF / pmob + 2.0 / (1.0 - pmob))
    end

    v_settle = 0.0
    c_settle_cell = 0.0
    if settling_active && F_sil_D >= F_SETTLE_START_REF && phi_m_D > 0.0 && v0_D > 0.0
        h = phi_m_D >= PHI_PACK_REF ? 0.0 : (1.0 - phi_m_D / PHI_PACK_REF)^HINDERED_EXP_REF
        v_settle = v0_D * h
        c_settle_cell = _settling_deriv_abs_1d(
            phi_m_D, v0_D, HINDERED_EXP_REF, PHI_PACK_REF
        )
    end

    w_s = if percolation_active && !settling_active
        0.0
    elseif !percolation_active && settling_active
        1.0
    else
        _hermite01(F_sil_D, F_SETTLE_START_REF, F_PERC_END_REF)
    end

    q_perc = (1.0 - w_s) * v_perc * phi_m_D
    q_settle = w_s * godunov_settling_flux_1d(phi_m_D, phi_tot_R, v0_D)
    q_tot = q_perc + q_settle
    q_tot <= 0.0 && return (0.0, 0.0)

    v_seg_D = (1.0 - w_s) * v_perc + w_s * v_settle
    v_char_D = max(v_seg_D, (1.0 - w_s) * c_perc + w_s * c_settle_cell)
    c_face =
        (1.0 - w_s) * c_perc +
        w_s *
        _godunov_wave_speed_1d(phi_m_D, phi_tot_R, v0_D, HINDERED_EXP_REF, PHI_PACK_REF)
    return (q_tot, max(v_seg_D, v_char_D, c_face))
end

"""
    solve_core_formation_sphere(; R_p, phi_init, t_form_yr, t_end_yr, dt_yr, Nr=NR_REFERENCE, ...) -> NamedTuple

Solve the 1-D spherical coupled thermal, dry-porosity sintering, and two-regime iron
segregation problem from raw constants without calling `Erebus` routines.

Raises
------
DomainError
    If `R_p`, `dt_yr`, `t_end_yr`, `Nr`, `phi_init`, `Xfe_init`, or `L_metal` is out of bounds.
ArgumentError
    If `face_mode` is neither `:harmonic` nor `:arithmetic`.
"""
function solve_core_formation_sphere(;
    R_p::Float64=R_PLANET_PERC,
    phi_init::Float64=PHI_INIT_CASE,
    t_form_yr::Float64=T_FORM_YR_PERC,
    t_end_yr::Float64=N_STEPS_PERC * DT_YR_CASE,
    dt_yr::Float64=DT_YR_CASE,
    Nr::Int=NR_REFERENCE,
    Xfe_init::Float64=XFE_INIT_REF,
    percolation_active::Bool=true,
    settling_active::Bool=true,
    k_metal_ref::Float64=K_METAL_PERM_CASE,
    droplet_diameter_fixed::Float64=D_DROP_FIXED_REF,
    L_metal::Float64=L_METAL_REF,
    face_mode::Symbol=:harmonic,
    soft_turb::Union{Nothing,NamedTuple}=nothing,
    segregation_heating::Bool=true,
    sensible_heat_exchange::Bool=true,
    max_subcycles::Int=100_000,
)
    (isfinite(R_p) && R_p > 0.0) ||
        throw(DomainError(R_p, "Planetesimal radius R_p must be positive and finite"))
    (isfinite(phi_init) && 0.0 <= phi_init <= 1.0) ||
        throw(DomainError(phi_init, "Initial porosity phi_init must be in [0, 1]"))
    (isfinite(t_form_yr) && t_form_yr >= 0.0) ||
        throw(DomainError(t_form_yr, "Formation time t_form_yr must be >= 0"))
    (isfinite(t_end_yr) && t_end_yr > 0.0 && isfinite(dt_yr) && dt_yr > 0.0) ||
        throw(DomainError((t_end_yr, dt_yr), "t_end_yr and dt_yr must be positive"))
    n_steps = round(Int, t_end_yr / dt_yr)
    (n_steps >= 1 && isapprox(t_end_yr / dt_yr, Float64(n_steps); rtol=1.0e-9)) || throw(
        DomainError(
            (t_end_yr, dt_yr), "t_end_yr must be a positive integer multiple of dt_yr"
        ),
    )
    Nr >= 4 || throw(DomainError(Nr, "Radial cell count Nr must be >= 4"))
    max_subcycles >= 1 || throw(DomainError(max_subcycles, "max_subcycles must be >= 1"))
    (isfinite(Xfe_init) && 0.0 <= Xfe_init <= PHI_PACK_REF) ||
        throw(DomainError(Xfe_init, "Xfe_init must be in [0, $PHI_PACK_REF]"))
    (isfinite(L_metal) && L_metal >= 0.0) ||
        throw(DomainError(L_metal, "L_metal must be finite and >= 0"))
    (
        isfinite(k_metal_ref) &&
        k_metal_ref >= 0.0 &&
        isfinite(droplet_diameter_fixed) &&
        droplet_diameter_fixed > 0.0
    ) || throw(
        DomainError(
            (k_metal_ref, droplet_diameter_fixed),
            "Require k_metal_ref >= 0 and droplet_diameter_fixed > 0",
        ),
    )
    face_mode in (:harmonic, :arithmetic) ||
        throw(ArgumentError("face_mode must be :harmonic or :arithmetic, got :$face_mode"))

    st_nt =
        soft_turb === nothing ? reference_soft_turb_cf(; face_mode=face_mode) : soft_turb
    dr = R_p / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    A_f = 4.0 .* pi .* rf .^ 2
    V = [(4.0 * pi / 3.0) .* (rf[i + 1]^3 - rf[i]^3) for i in 1:Nr]
    dt = dt_yr * PSV.YEARLENGTH_S

    core_on = percolation_active || settling_active
    has_xfe = core_on || Xfe_init > 0.0
    rho_grain0 = if (core_on && Xfe_init > 0.0)
        ((1.0 - Xfe_init) * PSV.RHO_SOL + Xfe_init * RHO_METAL_SOL)
    else
        PSV.RHO_SOL
    end

    phi_d = fill(min(phi_init, PSV.PHI_CAP), Nr)
    for _ in 1:100
        P_init, _ = _hydrostatic_pressure_and_gravity(rho_grain0 .* (1.0 .- phi_d), R_p)
        new_phi = [min(phi_init, PSV.phi_cold(p * 1.0e-5), PSV.PHI_CAP) for p in P_init]
        maximum(abs.(new_phi .- phi_d)) < 1.0e-14 && (phi_d=new_phi; break)
        phi_d = new_phi
    end
    phi0_cold = copy(phi_d)
    dphi_sinter = zeros(Nr)

    T = fill(PSV.T_SPACE, Nr)
    T_max = copy(T)
    Xfe = fill(has_xfe ? Xfe_init : 0.0, Nr)
    fe_vol_init = sum(Xfe[i] * V[i] for i in 1:Nr)

    rcore_hist = zeros(n_steps)
    tc_hist = zeros(n_steps)
    total_diss_J = 0.0
    dH_cum = 0.0
    Q_cum = 0.0
    eres = 0.0

    h_vol(temp::Float64, xfe_val::Float64) = begin
        fs = _ramp(temp, T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
        fm = _ramp(temp, T_EUTECTIC_REF, DT_METAL_REF)
        h_s = PSV.RHOCP_SOL * (temp - PSV.T_SPACE) + PSV.RHO_SOL * L_MELT_SIL * fs
        h_m = RHOCP_METAL_REF * (temp - PSV.T_SPACE) + RHO_METAL_SOL * L_metal * fm
        has_xfe ? ((1.0 - xfe_val) * h_s + xfe_val * h_m) : h_s
    end

    t_abs = t_form_yr * PSV.YEARLENGTH_S
    req_inward = zeros(Nr - 1)
    flux_inward = zeros(Nr - 1)
    dE_sens = zeros(Nr)
    cond = zeros(Nr + 1)
    max_sub_used = 0
    sub_truncated = false

    for step in 1:n_steps
        F_sil = [_ramp(T[i], T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL) for i in 1:Nr]
        F_fe = [_ramp(T[i], T_EUTECTIC_REF, DT_METAL_REF) for i in 1:Nr]
        rho_met_loc = [
            (1.0 - F_fe[i]) * RHO_METAL_SOL + F_fe[i] * RHO_METAL_LIQ for i in 1:Nr
        ]
        rho_tot = [
            if has_xfe
                (1.0 - phi_d[i]) * ((1.0 - Xfe[i]) * PSV.RHO_SOL + Xfe[i] * rho_met_loc[i])
            else
                (1.0 - phi_d[i]) * PSV.RHO_SOL
            end for i in 1:Nr
        ]
        P_c, g_c = _hydrostatic_pressure_and_gravity(rho_tot, R_p)

        Xfe_pre = copy(Xfe)
        C_eff = [
            if has_xfe
                rhocp_eff_1d(T[i], phi_d[i], Xfe_pre[i]; L_metal=L_metal)
            else
                PSV.rhocp_app_ref(
                    T[i], phi_d[i]; L_melt=L_MELT_SIL, T_sol=T_SOL_SIL, T_liq=T_LIQ_SIL
                )
            end for i in 1:Nr
        ]
        k_eff = zeros(Nr)
        hr_tot = zeros(Nr)
        q_al_bulk = PSV.q_al_step(t_abs, dt, PSV.RATIO_AL_L16)
        for i in 1:Nr
            k_grain = if core_on
                PSV.k_mixture_ref(PSV.K_SOL, K_METAL_COND, Xfe_pre[i])
            else
                PSV.K_SOL
            end
            k_lat = PSV.k_porous_ref(k_grain, phi_d[i])
            k_eff[i] = PSV.k_soft_turb_ref(k_lat, T[i]; soft_turb=st_nt)
            hr_tot[i] = if has_xfe
                radiogenic_heating_1d(t_abs, dt, phi_d[i], Xfe_pre[i]; Xfe_ref=Xfe_init)
            else
                PSV.RHO_BULK * (1.0 - phi_d[i]) * q_al_bulk
            end
        end

        Q_seg = zeros(Nr)
        if core_on
            mobile = [phi_d[i] < PHI_DRY_METAL_MOBILE_REF for i in 1:Nr]
            m_fe = [Xfe[i] * V[i] for i in 1:Nr]
            m_solid = [mobile[i] ? Xfe[i] * (1.0 - F_fe[i]) * V[i] : m_fe[i] for i in 1:Nr]
            T_star = copy(T)
            phi_trap = [
                trap_fraction_1d(
                    F_sil[i];
                    percolation_active=percolation_active,
                    settling_active=settling_active,
                ) for i in 1:Nr
            ]
            drho = RHO_METAL_LIQ - PSV.RHO_SOL
            r_drop = 0.5 * droplet_diameter_fixed
            v0 = [
                if (settling_active && F_sil[i] >= F_SETTLE_START_REF && g_c[i] > 0.0)
                    (2.0 / 9.0) * drho * g_c[i] * r_drop^2 / roscoe_viscosity_1d(F_sil[i])
                else
                    0.0
                end for i in 1:Nr
            ]

            t_rem = dt
            n_sub = 0
            while t_rem > 1.0e-12 * dt && n_sub < max_subcycles
                fill!(req_inward, 0.0)
                max_char = 0.0
                @inbounds for i in 2:Nr
                    (mobile[i] && mobile[i - 1]) || continue
                    phi_m_D = clamp((m_fe[i] - m_solid[i]) / V[i], 0.0, 1.0)
                    phi_tot_R = m_fe[i - 1] / V[i - 1]
                    q_f, c_f = _face_rate_1d(
                        phi_m_D,
                        phi_tot_R,
                        phi_trap[i],
                        F_sil[i],
                        drho,
                        g_c[i],
                        v0[i];
                        percolation_active,
                        settling_active,
                        k_metal_ref,
                    )
                    if q_f > 0.0
                        max_char = max(max_char, c_f)
                        req_inward[i - 1] = A_f[i] * q_f
                    end
                end
                max_char <= 0.0 && break
                dt_sub = min(t_rem, CFL_SETTLING_REF * dr / max_char)
                _limit_inward_flux_1d!(
                    flux_inward, req_inward, m_fe, m_solid, V, phi_trap, dt_sub
                )
                if sensible_heat_exchange
                    fill!(dE_sens, 0.0)
                    @inbounds for i in 2:Nr
                        dV = flux_inward[i - 1]
                        if dV > 0.0
                            dE =
                                (
                                    RHOCP_METAL_REF * T_star[i] -
                                    PSV.RHOCP_SOL * T_star[i - 1]
                                ) * dV
                            dE_sens[i] -= dE
                            dE_sens[i - 1] += dE
                        end
                    end
                end
                @inbounds for i in 1:Nr
                    f_in = i < Nr ? flux_inward[i] : 0.0
                    f_out = i > 1 ? flux_inward[i - 1] : 0.0
                    m_old = m_fe[i]
                    m_new = m_old + f_in - f_out
                    if sensible_heat_exchange
                        p_old = clamp(m_old / V[i], 0.0, 1.0)
                        p_new = clamp(m_new / V[i], 0.0, 1.0)
                        C_old = (1.0 - p_old) * PSV.RHOCP_SOL + p_old * RHOCP_METAL_REF
                        C_new = (1.0 - p_new) * PSV.RHOCP_SOL + p_new * RHOCP_METAL_REF
                        T_star[i] = (C_old * T_star[i] + dE_sens[i] / V[i]) / C_new
                    end
                    m_fe[i] = m_new
                    if segregation_heating && (f_in > 0.0 || f_out > 0.0)
                        J_r = 0.5 * (f_in + f_out) * dr / (V[i] * dt_sub)
                        q_d = drho * g_c[i] * J_r
                        Q_seg[i] += q_d * (dt_sub / dt)
                        total_diss_J += q_d * V[i] * dt_sub
                    end
                end
                t_rem -= dt_sub
                n_sub += 1
            end
            max_sub_used = max(max_sub_used, n_sub)
            if t_rem > 1.0e-12 * dt && n_sub >= max_subcycles
                sub_truncated = true
            end
            if sensible_heat_exchange && n_sub > 0
                for i in 1:Nr
                    if mobile[i]
                        C_init =
                            (1.0 - Xfe_pre[i]) * PSV.RHOCP_SOL +
                            Xfe_pre[i] * RHOCP_METAL_REF
                        Q_seg[i] += (1.0 - phi_d[i]) * C_init * (T_star[i] - T[i]) / dt
                    end
                end
            end
            for i in 1:Nr
                Xfe[i] = m_fe[i] / V[i]
            end
        end

        fill!(cond, 0.0)
        for i in 2:Nr
            cond[i] = if face_mode === :harmonic
                A_f[i] / (0.5 * dr / k_eff[i - 1] + 0.5 * dr / k_eff[i])
            else
                A_f[i] * 0.5 * (k_eff[i - 1] + k_eff[i]) / dr
            end
        end
        cond[Nr + 1] = A_f[Nr + 1] * k_eff[Nr] / (0.5 * dr)

        diag = [C_eff[i] * V[i] / dt + cond[i] + cond[i + 1] for i in 1:Nr]
        lower = [-cond[i] for i in 2:Nr]
        rhs = [C_eff[i] * V[i] / dt * T[i] + (hr_tot[i] + Q_seg[i]) * V[i] for i in 1:Nr]
        rhs[Nr] += cond[Nr + 1] * PSV.T_SPACE
        Tn = PSV._thomas(lower, diag, lower, rhs)

        stored = sum(C_eff[i] * V[i] * (Tn[i] - T[i]) for i in 1:Nr)
        source =
            dt * (
                sum((hr_tot[i] + Q_seg[i]) * V[i] for i in 1:Nr) -
                cond[Nr + 1] * (Tn[Nr] - PSV.T_SPACE)
            )
        eres = max(eres, abs(stored - source) / max(abs(source), abs(stored), eps()))
        Q_cum += source
        dH_cum += sum(
            V[i] * (1.0 - phi_d[i]) * (h_vol(Tn[i], Xfe_pre[i]) - h_vol(T[i], Xfe_pre[i]))
            for i in 1:Nr
        )

        for i in 1:Nr
            Pb = P_c[i] * 1.0e-5
            if dphi_sinter[i] <= PSV.DPHI_SINTERED
                phi0_cold[i] = min(phi0_cold[i], PSV.phi_cold(Pb), PSV.PHI_CAP)
                phi_d[i] = min(phi_d[i], phi0_cold[i])
            end
            pnew = PSV.sinter_step_ref(phi_d[i], phi0_cold[i], Pb, Tn[i], dt)
            dphi_sinter[i] += phi_d[i] - pnew
            phi_d[i] = pnew
        end

        T = Tn
        T_max .= max.(T_max, T)
        t_abs += dt

        V_core = sum(Xfe[i] >= PHI_CORE_THRESHOLD_REF ? V[i] : 0.0 for i in 1:Nr)
        rcore_hist[step] = V_core > 0.0 ? cbrt(3.0 * V_core / (4.0 * pi)) : 0.0
        tc_hist[step] = T[1]
    end

    fe_vol_end = sum(Xfe[i] * V[i] for i in 1:Nr)
    fe_rel_error =
        fe_vol_init > 0.0 ? abs(fe_vol_end - fe_vol_init) / fe_vol_init : abs(fe_vol_end)
    shell_depth = PSV._shell_depth_1d(dphi_sinter .>= PSV.DPHI_SHELL, R_p, dr)

    xfe_mean = fe_vol_end / ((4.0 * pi / 3.0) * R_p^3)
    rho_unif = fill((1.0 - xfe_mean) * PSV.RHO_SOL + xfe_mean * RHO_METAL_LIQ, Nr)
    rho_diff = [(1.0 - Xfe[i]) * PSV.RHO_SOL + Xfe[i] * RHO_METAL_LIQ for i in 1:Nr]
    delta_E_grav_J = max(
        _self_gravitational_energy(rho_unif, R_p) -
        _self_gravitational_energy(rho_diff, R_p),
        0.0,
    )

    return (;
        r=rc,
        T,
        T_max,
        Xfe,
        phi_d,
        dphi_sinter,
        rcore=rcore_hist[end],
        rcore_hist,
        tc_hist,
        d_shell=shell_depth,
        fe_rel_error,
        energy_residual=eres,
        enthalpy_residual=abs(dH_cum - Q_cum) / max(abs(Q_cum), eps()),
        total_dissipation_J=total_diss_J,
        delta_E_grav_J,
        n_steps,
        dt_yr,
        max_subcycles_used=max_sub_used,
        subcycle_truncated=sub_truncated,
    )
end

"""
    solve_isothermal_segregation_1d(; R_p=20_000.0, T_iso=1300.0, Nr=250, k_metal_ref=1.0e-8, t_yr=5.0e4, Xfe_init=XFE_INIT_REF) -> NamedTuple

Advance 1-D spherical self-gravitating segregation on an isothermal sintered body (`phi_d = 0`)
at temperature `T_iso` [K] for duration `t_yr` [yr].

Raises
------
DomainError
    If `R_p`, `T_iso`, `Nr`, `k_metal_ref`, `t_yr`, or `Xfe_init` is out of bounds.
"""
function solve_isothermal_segregation_1d(;
    R_p::Float64=R_PLANET_PERC,
    T_iso::Float64=1300.0,
    Nr::Int=250,
    k_metal_ref::Float64=1.0e-8,
    droplet_diameter_fixed::Float64=0.04,
    t_yr::Float64=5.0e4,
    Xfe_init::Float64=XFE_INIT_REF,
)
    (isfinite(R_p) && R_p > 0.0) ||
        throw(DomainError(R_p, "R_p must be positive and finite"))
    (isfinite(T_iso) && T_iso > 0.0) ||
        throw(DomainError(T_iso, "T_iso must be positive and finite"))
    Nr >= 4 || throw(DomainError(Nr, "Nr must be >= 4"))
    (isfinite(k_metal_ref) && k_metal_ref > 0.0) ||
        throw(DomainError(k_metal_ref, "k_metal_ref must be positive and finite"))
    (isfinite(t_yr) && t_yr > 0.0) ||
        throw(DomainError(t_yr, "t_yr must be positive and finite"))
    (isfinite(Xfe_init) && 0.0 <= Xfe_init <= PHI_PACK_REF) ||
        throw(DomainError(Xfe_init, "Xfe_init must be in [0, $PHI_PACK_REF]"))
    dr = R_p / Nr
    rf = [(i - 1) * dr for i in 1:(Nr + 1)]
    rc = [(i - 0.5) * dr for i in 1:Nr]
    A_f = 4.0 .* pi .* rf .^ 2
    V = [(4.0 * pi / 3.0) .* (rf[i + 1]^3 - rf[i]^3) for i in 1:Nr]

    F_sil = _ramp(T_iso, T_SOL_SIL, T_LIQ_SIL - T_SOL_SIL)
    F_fe = _ramp(T_iso, T_EUTECTIC_REF, DT_METAL_REF)
    phi_trap = trap_fraction_1d(F_sil; percolation_active=true, settling_active=true)
    phi_trap_vec = fill(phi_trap, Nr)
    drho = RHO_METAL_LIQ - PSV.RHO_SOL
    r_drop = 0.5 * droplet_diameter_fixed
    eta_susp = F_sil >= F_SETTLE_START_REF ? roscoe_viscosity_1d(F_sil) : ETA_SOLID_REF

    Xfe = fill(Xfe_init, Nr)
    fe_vol_init = sum(Xfe[i] * V[i] for i in 1:Nr)
    n_outer = 40
    dt_outer = (t_yr * PSV.YEARLENGTH_S) / n_outer
    req_inward = zeros(Nr - 1)
    flux_inward = zeros(Nr - 1)

    for _ in 1:n_outer
        rho_met_loc = (1.0 - F_fe) * RHO_METAL_SOL + F_fe * RHO_METAL_LIQ
        rho_tot = [(1.0 - Xfe[i]) * PSV.RHO_SOL + Xfe[i] * rho_met_loc for i in 1:Nr]
        _, g_c = _hydrostatic_pressure_and_gravity(rho_tot, R_p)
        v0 = [
            if F_sil >= F_SETTLE_START_REF
                (2.0 / 9.0) * drho * g_c[i] * r_drop^2 / eta_susp
            else
                0.0
            end for i in 1:Nr
        ]
        m_fe = [Xfe[i] * V[i] for i in 1:Nr]
        m_solid = [Xfe[i] * (1.0 - F_fe) * V[i] for i in 1:Nr]
        t_rem = dt_outer
        n_sub = 0
        while t_rem > 1.0e-12 * dt_outer && n_sub < 100_000
            fill!(req_inward, 0.0)
            max_char = 0.0
            for i in 2:Nr
                phi_m_D = clamp((m_fe[i] - m_solid[i]) / V[i], 0.0, 1.0)
                phi_tot_R = m_fe[i - 1] / V[i - 1]
                q_f, c_f = _face_rate_1d(
                    phi_m_D,
                    phi_tot_R,
                    phi_trap,
                    F_sil,
                    drho,
                    g_c[i],
                    v0[i];
                    percolation_active=true,
                    settling_active=true,
                    k_metal_ref,
                )
                if q_f > 0.0
                    max_char = max(max_char, c_f)
                    req_inward[i - 1] = A_f[i] * q_f
                end
            end
            max_char <= 0.0 && break
            dt_sub = min(t_rem, CFL_SETTLING_REF * dr / max_char)
            _limit_inward_flux_1d!(
                flux_inward, req_inward, m_fe, m_solid, V, phi_trap_vec, dt_sub
            )
            for i in 1:Nr
                f_in = i < Nr ? flux_inward[i] : 0.0
                f_out = i > 1 ? flux_inward[i - 1] : 0.0
                m_fe[i] += f_in - f_out
            end
            t_rem -= dt_sub
            n_sub += 1
        end
        for i in 1:Nr
            Xfe[i] = m_fe[i] / V[i]
        end
    end

    V_core = sum(Xfe[i] >= PHI_CORE_THRESHOLD_REF ? V[i] : 0.0 for i in 1:Nr)
    V_core_fe = sum(Xfe[i] >= PHI_CORE_THRESHOLD_REF ? Xfe[i] * V[i] : 0.0 for i in 1:Nr)
    rcore = V_core > 0.0 ? cbrt(3.0 * V_core / (4.0 * pi)) : 0.0
    rcore_packed = V_core_fe > 0.0 ? cbrt(3.0 * V_core_fe / (4.0 * pi * PHI_PACK_REF)) : 0.0
    fe_vol_end = sum(Xfe[i] * V[i] for i in 1:Nr)
    fe_err =
        fe_vol_init > 0.0 ? abs(fe_vol_end - fe_vol_init) / fe_vol_init : abs(fe_vol_end)
    return (; r=rc, Xfe, rcore, rcore_packed, fe_rel_error=fe_err)
end

# -----------------------------------------------------------------------------
# 4x4 Planetesimal Differentiation Regime Table
# -----------------------------------------------------------------------------

const REGIME_RADII_M = (10_000.0, 20_000.0, 50_000.0, 100_000.0)
const REGIME_TFORM_YR = (0.35e6, 0.85e6, 1.15e6, 2.00e6)

const REGIME_TABLE_RC_FRAC = @SMatrix [
    0.410 0.0 0.0 0.0;
    0.560 0.460 0.340 0.0;
    0.670 0.560 0.520 0.0;
    0.675 0.675 0.570 0.0
]

const REGIME_TABLE_TC_MAX = @SMatrix [
    1465.14 1234.65 1090.14 829.26;
    1591.56 1547.81 1363.42 869.58;
    1666.67 1589.16 1340.94 872.24;
    1780.50 1489.16 1302.19 872.24
]

"""
    regime_table_1d(; Nr=200, dt_yr=1.0e4, t_end_yr=1.5e6) -> NamedTuple

Evaluate normalized core radius `R_c / R_p` and peak centre temperature `T_c,max` [K]
across `REGIME_RADII_M` (`10, 20, 50, 100 km`) and `REGIME_TFORM_YR` (`0.35, 0.85, 1.15, 2.00 Myr`).
"""
function regime_table_1d(; Nr::Int=200, dt_yr::Float64=1.0e4, t_end_yr::Float64=1.5e6)
    nr_rad = length(REGIME_RADII_M)
    nt_form = length(REGIME_TFORM_YR)
    rc_over_rp = zeros(nr_rad, nt_form)
    tc_max = zeros(nr_rad, nt_form)
    for (i, rp) in enumerate(REGIME_RADII_M), (j, tf) in enumerate(REGIME_TFORM_YR)
        sol = solve_core_formation_sphere(;
            R_p=rp,
            phi_init=PHI_INIT_CASE,
            t_form_yr=tf,
            t_end_yr=t_end_yr,
            dt_yr=dt_yr,
            Nr=Nr,
        )
        rc_over_rp[i, j] = sol.rcore / rp
        tc_max[i, j] = sol.T_max[1]
    end
    return (; radii_m=REGIME_RADII_M, t_form_yr=REGIME_TFORM_YR, rc_over_rp, tc_max)
end

# -----------------------------------------------------------------------------
# 2-D Sub-Step Analytical Anchors, Energetics, Geometry & Coupled Runs
# -----------------------------------------------------------------------------

"""
    _init_state(cfg) -> Tuple{SimulationState,GridCoordinates,Any}

Initialize `cfg` in a temporary directory, close its telemetry stream, and return `(st, coords, ws)`.
"""
function _init_state(cfg::SimulationConfig)
    st, coords, ws, tel, _ = Erebus.init_simulation(cfg; output_path=mktempdir())
    tel !== nothing && close(tel)
    return st, coords, ws
end

"""
    _quiet(f) -> Tuple{Any,String}

Execute `f()` with `stdout` and `stderr` redirected to `devnull`, returning `(result, warn_log)`.
"""
function _quiet(f)
    log_io = IOBuffer()
    val = redirect_stdout(devnull) do
        redirect_stderr(devnull) do
            with_logger(SimpleLogger(log_io, Logging.Warn)) do
                return f()
            end
        end
    end
    return val, String(take!(log_io))
end

"""
    _iron_volume_within(mk, xc, yc, r_lim, scale=1.0) -> Float64

Sum `Xfe_bulk * scale * w3d_m` over rock markers inside radius `r_lim` [m] around `(xc, yc)` [m].
"""
function _iron_volume_within(
    mk, xc::Float64, yc::Float64, r_lim::Float64, scale::Float64=1.0
)::Float64
    haskey(mk.groups, :metal) || return 0.0
    return sum(
        if (mk.core.tm[m] < 3 && hypot(mk.core.xm[m] - xc, mk.core.ym[m] - yc) <= r_lim)
            mk.groups.metal.Xfe_bulk[m] * scale * mk.core.w3d_m[m]
        else
            0.0
        end for m in 1:length(mk)
    )
end

"""
    _homogeneous_sphere_gravity_grids(coords, xc, yc, R_p, rho0) -> Tuple{Matrix{Float64},Matrix{Float64},Float64}

Build analytical staggered-grid gravity components `(gx, gy, g_surf)` [m/s^2] for a uniform
sphere of radius `R_p` [m] and density `rho0` [kg/m^3].
"""
function _homogeneous_sphere_gravity_grids(
    coords::GridCoordinates, xc::Float64, yc::Float64, R_p::Float64, rho0::Float64
)
    g_surf = (4.0 * pi / 3.0) * PSV.G_GRAV * rho0 * R_p
    gx = zeros(coords.Ny1, coords.Nx1)
    gy = zeros(coords.Ny1, coords.Nx1)
    for j in 1:coords.Nx1, i in 1:coords.Ny1
        dx_x = coords.xvx[j] - xc
        dy_x = coords.yvx[i] - yc
        r_x = hypot(dx_x, dy_x)
        if r_x > 1.0e-12
            g_mag = r_x <= R_p ? g_surf * (r_x / R_p) : g_surf * (R_p / r_x)^2
            gx[i, j] = -g_mag * (dx_x / r_x)
        end
        dx_y = coords.xvy[j] - xc
        dy_y = coords.yvy[i] - yc
        r_y = hypot(dx_y, dy_y)
        if r_y > 1.0e-12
            g_mag = r_y <= R_p ? g_surf * (r_y / R_p) : g_surf * (R_p / r_y)^2
            gy[i, j] = -g_mag * (dy_y / r_y)
        end
    end
    return gx, gy, g_surf
end

"""
    _seeded_state(cfg, T_of_r, xfe0=XFE_INIT_REF) -> NamedTuple

Initialize sintered rock markers with temperature `T_of_r(r / R_p)` [K], bulk metal fraction
`xfe0`, and homogeneous-sphere gravity grids.
"""
function _seeded_state(cfg::SimulationConfig, T_of_r, xfe0::Float64=XFE_INIT_REF)
    st, coords, _ = _init_state(cfg)
    xc = yc = cfg.grid.xsize / 2.0
    R_p = cfg.geometry.rplanet
    mk = st.markers
    for m in 1:length(mk)
        if mk.core.tm[m] < 3
            rm = hypot(mk.core.xm[m] - xc, mk.core.ym[m] - yc)
            tm_val = Float64(T_of_r(rm / R_p))
            mk.core.tkm[m] = tm_val
            mk.groups.porosity.phi_d[m] = 0.0
            xf = rm <= R_p ? xfe0 : 0.0
            mk.groups.metal.Xfe_bulk[m] = xf
            mk.groups.metal.Xfem[m] = xf * _ramp(tm_val, T_EUTECTIC_REF, DT_METAL_REF)
        end
    end
    rho0 = (1.0 - xfe0) * PSV.RHO_SOL + xfe0 * RHO_METAL_LIQ
    gx, gy, g_surf = _homogeneous_sphere_gravity_grids(coords, xc, yc, R_p, rho0)
    return (; st, coords, xc, yc, R_p, gx, gy, g_surf)
end

"""
    _segregate!(s, cfg, dt_s; kw...) -> Any

Advance `Erebus.apply_metal_segregation!` by `dt_s` [s] on seeded state `s`, forwarding `kw...`.
"""
function _segregate!(s, cfg::SimulationConfig, dt_s::Float64; kw...)
    mk = s.st.markers
    return Erebus.apply_metal_segregation!(
        mk.core.xm,
        mk.core.ym,
        mk.core.tm,
        mk.core.tkm,
        mk.core.phim,
        mk.groups.metal.Xfe_bulk,
        mk.groups.metal.Xfem,
        length(mk),
        dt_s,
        cfg.coreformation;
        coords=s.coords,
        xcenter=s.xc,
        ycenter=s.yc,
        rplanet=s.R_p,
        g_surf=s.g_surf,
        gx=s.gx,
        gy=s.gy,
        rho_silicate=PSV.RHO_SOL,
        rho_silicate_melt=PSV.RHO_SOL,
        eta_silicate=ETA_SOLID_REF,
        eta_silicate_hot=ETA_SOLID_REF,
        tmsolidphase=T_SOL_SIL,
        T_solidus_silicate=T_SOL_SIL,
        T_liquidus_silicate=T_LIQ_SIL,
        phi_dry=mk.groups.porosity.phi_d,
        w3d_m=mk.core.w3d_m,
        kw...,
    )
end

"""
    substep_darcy_flux_check(; Nx=33, phi_m_init=0.08, dt_s=200.0) -> NamedTuple

Compare the 3-D liquid-metal volume crossing spherical surface `r_0 = 0.55 R_p` over a
single sub-crossing step `dt_s` [s] in `apply_metal_segregation!` against the closed-form
Darcy percolation flux `4 * pi * r_0^2 * (k_m / eta_m) * drho * g(r_0) * dt_s`.
"""
function substep_darcy_flux_check(;
    Nx::Int=33, phi_m_init::Float64=0.08, dt_s::Float64=200.0
)
    k_test = 1.0e-9
    cfg = make_percolation_case_config(;
        Nx=Nx,
        n_steps=1,
        Xfe_bulk=phi_m_init,
        k_metal_ref=k_test,
        percolation_active=true,
        settling_active=false,
    )
    s = _seeded_state(cfg, _ -> 1300.0, phi_m_init)
    r0 = 0.55 * s.R_p
    v_area = Erebus.marker_area(s.coords)
    Q_seg = zeros(s.coords.Ny1, s.coords.Nx1)

    vol_inner_before = _iron_volume_within(s.st.markers, s.xc, s.yc, r0, v_area)
    seg = _segregate!(s, cfg, dt_s; Q_seg_grid=Q_seg, dissipation_heating=true)
    vol_inner_after = _iron_volume_within(s.st.markers, s.xc, s.yc, r0, v_area)

    k_m = metal_permeability_1d(phi_m_init; k_metal_ref=k_test)
    drho = RHO_METAL_LIQ - PSV.RHO_SOL
    g_r0 = s.g_surf * (r0 / s.R_p)
    q_exact = (k_m / ETA_METAL_LIQ) * drho * g_r0
    dV_exact = 4.0 * pi * r0^2 * q_exact * dt_s
    diss_2d_exact =
        (pi / 2.0) * s.R_p^2 * (k_m / ETA_METAL_LIQ) * (drho * s.g_surf)^2 * dt_s
    return (;
        dV_2d=vol_inner_after - vol_inner_before,
        dV_exact,
        diss_2d=seg.total_dissipation_energy,
        diss_2d_exact,
        raw_conservation_rel_error=seg.raw_conservation_rel_error,
    )
end

"""
    substep_stokes_flux_check(; Nx=33, phi_m_init=0.20, T_iso=1650.0, dt_s=5.0) -> NamedTuple

Compare the 3-D liquid-metal volume crossing spherical surface `r_0 = 0.55 R_p` over `dt_s`
[s] in magma-ocean hindered Stokes settling against the closed-form Richardson-Zaki flux.
"""
function substep_stokes_flux_check(;
    Nx::Int=33, phi_m_init::Float64=0.20, T_iso::Float64=1650.0, dt_s::Float64=5.0
)
    cfg = make_percolation_case_config(;
        Nx=Nx,
        n_steps=1,
        Xfe_bulk=phi_m_init,
        percolation_active=false,
        settling_active=true,
    )
    s = _seeded_state(cfg, _ -> T_iso, phi_m_init)
    r0 = 0.55 * s.R_p
    v_area = Erebus.marker_area(s.coords)

    vol_inner_before = _iron_volume_within(s.st.markers, s.xc, s.yc, r0, v_area)
    seg = _segregate!(s, cfg, dt_s)
    vol_inner_after = _iron_volume_within(s.st.markers, s.xc, s.yc, r0, v_area)

    F_sil = clamp((T_iso - T_SOL_SIL) / (T_LIQ_SIL - T_SOL_SIL), 0.0, 1.0)
    eta_susp = roscoe_viscosity_1d(F_sil; eta_solid=ETA_SOLID_REF)
    g_r0 = s.g_surf * (r0 / s.R_p)
    v0_r0 =
        (2.0 / 9.0) * (RHO_METAL_LIQ - PSV.RHO_SOL) * g_r0 * (0.5 * D_DROP_FIXED_REF)^2 /
        eta_susp
    q_exact = v0_r0 * phi_m_init * (1.0 - phi_m_init / PHI_PACK_REF)^HINDERED_EXP_REF
    dV_exact = 4.0 * pi * r0^2 * q_exact * dt_s
    return (;
        dV_2d=vol_inner_after - vol_inner_before,
        dV_exact,
        raw_conservation_rel_error=seg.raw_conservation_rel_error,
    )
end

"""
    _sensible_grid_diagnostics(s, Q_seg, dt_s) -> NamedTuple

Compute 3-D spherical sensible-enthalpy relative imbalance and inner/rim mean heating rates
[W/m^3] on `Q_seg` over step `dt_s` [s].
"""
function _sensible_grid_diagnostics(s, Q_seg::Matrix{Float64}, dt_s::Float64)
    coords = s.coords
    dx = (coords.x[end] - coords.x[1]) / (coords.Nx - 1)
    mk = s.st.markers
    w_cell = zeros(coords.Ny - 1, coords.Nx - 1)
    m_cnt = zeros(Int, coords.Ny - 1, coords.Nx - 1)
    for m in 1:length(mk)
        if mk.core.tm[m] < 3 && hypot(mk.core.xm[m] - s.xc, mk.core.ym[m] - s.yc) <= s.R_p
            jc = clamp(Int(floor(mk.core.xm[m] / dx)) + 1, 1, coords.Nx - 1)
            ic = clamp(Int(floor(mk.core.ym[m] / dx)) + 1, 1, coords.Ny - 1)
            w_cell[ic, jc] += mk.core.w3d_m[m]
            m_cnt[ic, jc] += 1
        end
    end
    m_full = Float64(maximum(m_cnt))
    num_w, den_w = 0.0, 0.0
    q_in, q_rim = Float64[], Float64[]
    for jc in 1:(coords.Nx - 1), ic in 1:(coords.Ny - 1)
        w_cell[ic, jc] > 0.0 || continue
        q = Q_seg[ic + 1, jc + 1]
        wf = w_cell[ic, jc] * max(1.0, m_full / max(m_cnt[ic, jc], 1))
        num_w += q * wf * dt_s
        den_w += abs(q) * wf * dt_s
        rc = hypot(coords.xp[jc + 1] - s.xc, coords.yp[ic + 1] - s.yc)
        rc < 0.28 * s.R_p && push!(q_in, q)
        0.86 * s.R_p < rc < 0.96 * s.R_p && push!(q_rim, q)
    end
    rel_w = den_w > 0.0 ? abs(num_w) / den_w : 0.0
    return (;
        rel_3d_imbalance=rel_w,
        mean_q_inner=sum(q_in) / length(q_in),
        mean_q_rim=sum(q_rim) / length(q_rim),
    )
end

"""
    substep_segregation_energetics_check(; Nx=33, dissipation_heating=true) -> NamedTuple

Verify gravitational dissipation heating, isothermal unequal-capacity zero sensible source,
equal-capacity 3-D spherical sensible-enthalpy conservation, and opposite inner/rim radial
heating signs on `T(r) = 1380 - 100 (r / R_p)^2` [K].
"""
function substep_segregation_energetics_check(; Nx::Int=33, dissipation_heating::Bool=true)
    dt_s = 5.0e6
    cfg = make_core_formation_config(;
        Nx=Nx,
        n_steps=1,
        k_metal_ref=1.0e-10,
        percolation_active=true,
        settling_active=false,
        segregation_heating=dissipation_heating,
    )
    prof(u) = 1380.0 - 100.0 * min(u, 1.0)^2

    s_nom = _seeded_state(cfg, prof)
    Q_nom = zeros(s_nom.coords.Ny1, s_nom.coords.Nx1)
    seg_nom = _segregate!(
        s_nom,
        cfg,
        dt_s;
        Q_seg_grid=Q_nom,
        rhocp_silicate=PSV.RHOCP_SOL,
        dissipation_heating=dissipation_heating,
        sensible_heat_exchange=true,
    )
    diag_nom = _sensible_grid_diagnostics(s_nom, Q_nom, dt_s)

    s_iso = _seeded_state(cfg, _ -> 1350.0)
    Q_iso = zeros(s_iso.coords.Ny1, s_iso.coords.Nx1)
    _segregate!(
        s_iso,
        cfg,
        dt_s;
        Q_seg_grid=Q_iso,
        rhocp_silicate=PSV.RHOCP_SOL,
        dissipation_heating=false,
        sensible_heat_exchange=true,
    )

    s_eq = _seeded_state(cfg, prof)
    Q_eq = zeros(s_eq.coords.Ny1, s_eq.coords.Nx1)
    _segregate!(
        s_eq,
        cfg,
        dt_s;
        Q_seg_grid=Q_eq,
        rhocp_silicate=RHOCP_METAL_REF,
        dissipation_heating=false,
        sensible_heat_exchange=true,
    )
    diag_eq = _sensible_grid_diagnostics(s_eq, Q_eq, dt_s)

    k_m = metal_permeability_1d(XFE_INIT_REF; k_metal_ref=1.0e-10)
    drho = RHO_METAL_LIQ - PSV.RHO_SOL
    diss_2d_exact =
        (pi / 2.0) * s_nom.R_p^2 * (k_m / ETA_METAL_LIQ) * (drho * s_nom.g_surf)^2 * dt_s

    return (;
        total_dissipation_energy=seg_nom.total_dissipation_energy,
        diss_2d_exact,
        max_abs_q_isothermal=maximum(abs, Q_iso),
        rel_3d_sensible_imbalance=diag_eq.rel_3d_imbalance,
        mean_q_inner=diag_nom.mean_q_inner,
        mean_q_rim=diag_nom.mean_q_rim,
    )
end

"""
    _jump_radius_from_markers(xm, ym, tm, xfe; xc, yc, R_p, dr) -> Float64

Return outermost radial bin edge [m] whose median rock-marker `Xfe_bulk` is at least `PHI_CORE_THRESHOLD_REF`.
"""
function _jump_radius_from_markers(
    xm::AbstractVector{Float64},
    ym::AbstractVector{Float64},
    tm::AbstractVector{<:Integer},
    xfe::AbstractVector{Float64};
    xc::Float64,
    yc::Float64,
    R_p::Float64,
    dr::Float64,
)::Float64
    rock = findall(<(3), tm)
    r_m = hypot.(xm[rock] .- xc, ym[rock] .- yc)
    rc, xfe_med = PSV.radial_bin_medians(r_m, xfe[rock], R_p, dr)
    idx = findlast(>=(PHI_CORE_THRESHOLD_REF), xfe_med)
    return idx === nothing ? 0.0 : rc[idx] + 0.5 * dr
end

"""
    planar_vs_spherical_core_check(; Nx=33) -> NamedTuple

Compare isothermal magma-ocean core radius fraction `R_c / R_p` under 3-D spherical
weighting (`(0.20 / 0.65)^(1/3) = 0.675`) against 2-D planar weighting (`(0.20 / 0.65)^(1/2) = 0.555`).
"""
function planar_vs_spherical_core_check(; Nx::Int=33)
    function _run_geom(sph::Bool)
        cfg = make_core_formation_config(;
            Nx=Nx,
            n_steps=1,
            percolation_active=false,
            settling_active=true,
            droplet_diameter_fixed=0.04,
            spherical_metric=sph,
            max_subcycles=50_000,
        )
        s = _seeded_state(cfg, _ -> 1650.0)
        dx = cfg.grid.xsize / (Nx - 1)
        mk = s.st.markers
        _segregate!(
            s, cfg, 2.0e11; spherical_metric=sph, w3d_m=sph ? mk.core.w3d_m : nothing
        )
        r_jump = _jump_radius_from_markers(
            mk.core.xm,
            mk.core.ym,
            mk.core.tm,
            mk.groups.metal.Xfe_bulk;
            xc=s.xc,
            yc=s.yc,
            R_p=s.R_p,
            dr=dx / 2,
        )
        return r_jump / s.R_p
    end
    return (; rc_frac_spherical=_run_geom(true), rc_frac_planar=_run_geom(false))
end

"""
    frozen_metal_latent_control(; Nx=25, n_steps=60) -> NamedTuple

Verify that `percolation_active = false, settling_active = true` below the silicate solidus
allocates `:metal`, suppresses core growth (`rcore == 0`), boosts marker `rhocptotalm` in
`[1213, 1263] K`, and buffers centre heating by `L_metal`.
"""
function frozen_metal_latent_control(; Nx::Int=25, n_steps::Int=60)
    cfg_lat = make_percolation_case_config(;
        Nx=Nx,
        n_steps=n_steps,
        percolation_active=false,
        settling_active=true,
        L_metal=L_METAL_REF,
    )
    cfg_nolat = make_percolation_case_config(;
        Nx=Nx, n_steps=n_steps, percolation_active=false, settling_active=true, L_metal=0.0
    )

    st_chk, c_chk, ws_chk = _init_state(cfg_lat)
    has_metal_group = haskey(st_chk.markers.groups, :metal)
    rock0 = findall(<(3), st_chk.markers.core.tm)
    st_chk.markers.core.tkm[rock0] .= 1238.0
    st_chk.markers.groups.porosity.phi_d[rock0] .= 0.0
    Erebus.interpolate_markers_to_grid!(
        st_chk,
        c_chk,
        cfg_lat;
        thread_buffers=ws_chk.thread_buffers,
        interp_arrays=ws_chk.interp_arrays,
        rock_sums=ws_chk.rock_sums,
    )
    c_sens = (1.0 - XFE_INIT_REF) * PSV.RHOCP_SOL + XFE_INIT_REF * RHOCP_METAL_REF
    rhocp_boost_1238K = st_chk.markers.core.rhocptotalm[rock0[1]] - c_sens

    function _run_ctrl(cfg_c::SimulationConfig)
        st_c = mktempdir() do d
            return first(_quiet(() -> simulation_loop(cfg_c; output_path=d)))
        end
        dx = cfg_c.grid.xsize / (Nx - 1)
        xc = yc = cfg_c.grid.xsize / 2.0
        rk = findall(<(3), st_c.markers.core.tm)
        rm = hypot.(st_c.markers.core.xm[rk] .- xc, st_c.markers.core.ym[rk] .- yc)
        _, tm_b = PSV.radial_bin_medians(
            rm, st_c.markers.groups.porosity.tkm_max[rk], cfg_c.geometry.rplanet, dx / 2
        )
        return st_c.accumulators.rcore, tm_b[1]
    end

    rc_nom, tc_lat = _run_ctrl(cfg_lat)
    _, tc_nolat = _run_ctrl(cfg_nolat)
    return (;
        has_metal_group,
        rhocp_boost_1238K,
        rcore_nom=rc_nom,
        T_centre_with_latent=tc_lat,
        T_centre_no_latent=tc_nolat,
    )
end

# -----------------------------------------------------------------------------
# Coupled 2-D Percolation & Rain-Out Runs and Metric Extraction
# -----------------------------------------------------------------------------

"""
    _initial_iron_inventory_3d(cfg) -> Float64

Return initial 3-D `w3d_m`-weighted planetesimal iron inventory [m^2] of `cfg`.
"""
function _initial_iron_inventory_3d(cfg::SimulationConfig)::Float64
    return mktempdir() do d
        st0, _, _, tel0, _ = Erebus.init_simulation(cfg; output_path=d)
        tel0 !== nothing && close(tel0)
        xc = yc = cfg.grid.xsize / 2.0
        return _iron_volume_within(st0.markers, xc, yc, cfg.geometry.rplanet)
    end
end

"""
    run_core_formation_2d(cfg; ref, depleted_band_m, run_loop=simulation_loop) -> NamedTuple

Run `cfg` in 2-D, verify run clock, fixed-surface counts, and absence of subcycle truncation,
and compare against 1-D `ref`.
"""
function run_core_formation_2d(
    cfg::SimulationConfig;
    ref,
    depleted_band_m::Tuple{Float64,Float64},
    run_loop=simulation_loop,
)
    fe_init_3d = _initial_iron_inventory_3d(cfg)
    st, tel_lines, warn_log = mktempdir() do tmpdir
        s, wlog = _quiet(() -> run_loop(cfg; output_path=tmpdir))
        tpath = joinpath(tmpdir, cfg.output.telemetry_file)
        lines = isfile(tpath) ? readlines(tpath) : String[]
        return s, lines, wlog
    end
    occursin("CFL subcycling reached max_subcycles", warn_log) &&
        error("2-D segregation reached max_subcycles: $warn_log")
    PSV.check_run_clock(st, cfg)
    PSV.check_fixed_surface_counts(st, cfg)

    Nx = cfg.grid.Nx
    L_box = cfg.grid.xsize
    R_p = cfg.geometry.rplanet
    dx = L_box / (Nx - 1)
    xc = yc = L_box / 2.0
    mk = st.markers
    pg = mk.groups.porosity
    mg = mk.groups.metal
    xm, ym, tm = mk.core.xm, mk.core.ym, mk.core.tm
    rock = findall(t -> t == 1 || t == 2, tm)
    r_m = hypot.(xm[rock] .- xc, ym[rock] .- yc)

    rc, tmax = PSV.radial_bin_medians(r_m, pg.tkm_max[rock], R_p, dx / 2)
    _, xfe_bin = PSV.radial_bin_medians(r_m, mg.Xfe_bulk[rock], R_p, dx / 2)
    _, phi_bin = PSV.radial_bin_medians(r_m, pg.phi_d[rock], R_p, dx / 2)
    isapprox(rc[1], dx / 4; rtol=1.0e-12) || error("Centre radial bin holds no rock marker")

    sh = Erebus.porous_shell_depth(
        xm, ym, tm, pg; xcenter=xc, ycenter=yc, rplanet=R_p, dr=dx / 2
    )

    nr = length(ref.T_max)
    cell = [clamp(floor(Int, x / (R_p / nr)) + 1, 1, nr) for x in rc]
    tmax_ref_bins = ref.T_max[cell]
    xfe_ref_bins = ref.Xfe[cell]
    hot = tmax_ref_bins .>= TMAX_L2_T_MIN
    tmax_rel_l2 = sqrt(
        sum(abs2, tmax[hot] .- tmax_ref_bins[hot]) /
        sum(abs2, tmax_ref_bins[hot] .- PSV.T_SPACE),
    )

    T_centre_ref = ref.T_max[cell[1]]

    r_lo, r_hi = depleted_band_m
    dep_2d = [r_lo <= x <= r_hi for x in rc]
    dep_1d = [r_lo <= x <= r_hi for x in ref.r]
    any(dep_2d) || error("Depleted mantle band [$r_lo, $r_hi] holds no 2-D radial bins")
    any(dep_1d) || error("Depleted mantle band [$r_lo, $r_hi] holds no 1-D cells")
    depleted_xfe = sum(xfe_bin[dep_2d]) / count(dep_2d)
    depleted_xfe_ref = sum(ref.Xfe[dep_1d]) / count(dep_1d)

    length(tel_lines) >= 2 || error(
        "Telemetry file holds $(length(tel_lines)) lines; expected header and step rows"
    )
    tel_hdr = strip.(split(tel_lines[1], ','))
    rc_col = findfirst(==("rcore"), tel_hdr)
    rc_col === nothing && error("Telemetry header $tel_hdr holds no 'rcore' column")
    dt_col = findfirst(==("dt_yr"), tel_hdr)
    dt_col === nothing && error("Telemetry header $tel_hdr holds no 'dt_yr' column")
    rows = [split(l, ',') for l in tel_lines[2:end] if !isempty(strip(l))]
    rc_hist_2d = [parse(Float64, row[rc_col]) for row in rows]
    t_hist_yr = cumsum([parse(Float64, row[dt_col]) for row in rows])
    half_target = 0.5 * ref.rcore
    i50_2d = something(findfirst(>=(half_target), rc_hist_2d), 0)
    i50_1d = something(findfirst(>=(half_target), ref.rcore_hist), 0)
    core_t50_yr = i50_2d > 0 ? t_hist_yr[i50_2d] : NaN
    core_t50_yr_ref = i50_1d > 0 ? i50_1d * ref.dt_yr : NaN

    fe_end_3d = _iron_volume_within(mk, xc, yc, R_p)
    iron_drift = fe_init_3d > 0.0 ? abs(fe_end_3d - fe_init_3d) / fe_init_3d : 0.0

    # The state already holds the next time step where the temperature limit cut the last one
    dt_last = parse(Float64, rows[end][dt_col]) * cfg.time.yearlength
    energy_res = PSV.thermal_step_energy_residual(
        st.grids, dt_last, dx, dx; fixed=st.grids.fixed_tk
    )

    ref_arith_c = solve_core_formation_sphere(;
        R_p=R_p,
        phi_init=cfg.porosity.phi_init,
        t_form_yr=cfg.time.start_time,
        t_end_yr=ref.n_steps * ref.dt_yr,
        dt_yr=ref.dt_yr,
        Nr=max(round(Int, R_p / dx), 8),
        face_mode=:arithmetic,
    )

    return (;
        dx,
        rcore=st.accumulators.rcore,
        rcore_ref=ref.rcore,
        rcore_hist=rc_hist_2d,
        t_hist_yr,
        core_t50_yr,
        core_t50_yr_ref,
        depleted_mantle_xfe=depleted_xfe,
        depleted_xfe_ref,
        T_centre=tmax[1],
        T_centre_ref,
        T_centre_end=st.grids.tk2[(Nx + 1) ÷ 2, (Nx + 1) ÷ 2],
        T_centre_end_ref=ref.T[cell[1]],
        T_centre_arith_coarse_1d=ref_arith_c.T_max[1],
        rcore_arith_coarse_1d=ref_arith_c.rcore,
        tmax_rel_l2,
        shell_depth=sh.median,
        shell_depth_ref=ref.d_shell,
        iron_inventory_drift=iron_drift,
        energy_lse_residual=energy_res,
        enthalpy_residual_ref=ref.enthalpy_residual,
        r=rc,
        tmax,
        tmax_ref=tmax_ref_bins,
        xfe=xfe_bin,
        xfe_ref=xfe_ref_bins,
        phi=phi_bin,
        reference=ref,
    )
end

"""
    percolation_reference_solution(; Nr=NR_REFERENCE, dt_yr=DT_YR_CASE, face_mode=:harmonic) -> NamedTuple

Return the 1-D spherical reference of the recorded percolation case (`R_p = 20 km`,
`t_form = 0.85 Myr`, `120` steps of `10 kyr`).
"""
function percolation_reference_solution(;
    Nr::Int=NR_REFERENCE, dt_yr::Float64=DT_YR_CASE, face_mode::Symbol=:harmonic
)
    sol = solve_core_formation_sphere(;
        R_p=R_PLANET_PERC,
        phi_init=PHI_INIT_CASE,
        t_form_yr=T_FORM_YR_PERC,
        t_end_yr=N_STEPS_PERC * DT_YR_CASE,
        dt_yr=dt_yr,
        Nr=Nr,
        face_mode=face_mode,
        max_subcycles=MAX_SUBCYCLES_CASE,
    )
    !sol.subcycle_truncated || error("Percolation 1-D reference hit max_subcycles")
    return sol
end

"""
    rainout_reference_solution(; Nr=NR_REFERENCE, dt_yr=DT_YR_REF_RAINOUT, t_form_yr=T_FORM_YR_RAINOUT) -> NamedTuple

Return the 1-D spherical reference of the magma-ocean rain-out case (`R_p = 50 km`,
`t_form = 0.35 Myr`, `0.8 Myr` in steps of `1 kyr`).
"""
function rainout_reference_solution(;
    Nr::Int=NR_REFERENCE,
    dt_yr::Float64=DT_YR_REF_RAINOUT,
    t_form_yr::Float64=T_FORM_YR_RAINOUT,
)
    sol = solve_core_formation_sphere(;
        R_p=R_PLANET_RAINOUT,
        phi_init=PHI_INIT_CASE,
        t_form_yr=t_form_yr,
        t_end_yr=N_STEPS_RAINOUT * DT_YR_CASE,
        dt_yr=dt_yr,
        Nr=Nr,
        max_subcycles=MAX_SUBCYCLES_CASE,
    )
    !sol.subcycle_truncated || error("Rain-out 1-D reference hit max_subcycles")
    return sol
end

"""
    run_percolation_case(; Nx=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...) -> NamedTuple

Run the coupled 2-D percolation case on an `Nx` x `Nx` grid against the nominal 1-D reference.
"""
function run_percolation_case(;
    Nx::Int=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...
)
    cfg = make_percolation_case_config(; Nx=Nx, kwargs...)
    ref = reference === nothing ? percolation_reference_solution() : reference
    return run_core_formation_2d(
        cfg; ref=ref, depleted_band_m=DEPLETED_BAND_PERC_M, run_loop
    )
end

"""
    run_rainout_case(; Nx=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...) -> NamedTuple

Run the coupled 2-D magma-ocean rain-out case on an `Nx` x `Nx` grid against the nominal 1-D reference.
"""
function run_rainout_case(;
    Nx::Int=NX_REFERENCE, reference=nothing, run_loop=simulation_loop, kwargs...
)
    cfg = make_rainout_case_config(; Nx=Nx, kwargs...)
    ref = reference === nothing ? rainout_reference_solution() : reference
    return run_core_formation_2d(
        cfg; ref=ref, depleted_band_m=DEPLETED_BAND_RAINOUT_M, run_loop
    )
end

# -----------------------------------------------------------------------------
# Tolerances, Metrics, Reproducibility & Static Suite Validation
# -----------------------------------------------------------------------------

"""
    core_radius_atol(nx; L_box=L_BOX_PERC, cells=CORE_RADIUS_ATOL_CELLS) -> Float64

Absolute tolerance [m] on core radius for grid resolution `nx`.
"""
function core_radius_atol(
    nx::Int; L_box::Float64=L_BOX_PERC, cells::Float64=CORE_RADIUS_ATOL_CELLS
)::Float64
    nx >= 2 || throw(DomainError(nx, "nx must be >= 2"))
    return cells * (L_box / (nx - 1))
end

"""
    porous_shell_atol(nx, d_shell_ref; L_box=L_BOX_PERC) -> Float64

Absolute tolerance [m] on the unsintered porous shell depth (`max(dx, 0.15 * d_shell_ref)`).
"""
function porous_shell_atol(
    nx::Int, d_shell_ref::Float64; L_box::Float64=L_BOX_PERC
)::Float64
    nx >= 2 || throw(DomainError(nx, "nx must be >= 2"))
    (isfinite(d_shell_ref) && d_shell_ref >= 0.0) ||
        throw(DomainError(d_shell_ref, "d_shell_ref must be finite and >= 0"))
    return max(L_box / (nx - 1), PSV.SHELL_DEPTH_REL_BOUND * d_shell_ref)
end

const EXPECTED_METRIC_IDS = (
    "core_radius_nx65",
    "core_t50_yr_nx65",
    "depleted_mantle_xfe_nx65",
    "centre_tmax_nx65",
    "tmax_rel_l2_hot_nx65",
    "porous_shell_depth_nx65",
    "iron_inventory_drift_nx65",
    "energy_lse_residual_nx65",
    "enthalpy_residual_1d",
)

"""
    metric_nx(id) -> Int

Extract trailing grid resolution `Nx` from metric identifier `id` (or `0` for 1-D metrics).
"""
metric_nx(id::AbstractString)::Int = MSV.metric_nx(id)

"""
    metric_units(id) -> String

Return the record units string of `id`.
"""
function metric_units(id::AbstractString)::String
    (
        startswith(id, "core_radius_") ||
        startswith(id, "rainout_core_radius_") ||
        startswith(id, "porous_shell_depth_")
    ) && return "m"
    startswith(id, "core_t50_yr_") && return "yr"
    any(
        p -> startswith(id, p),
        ("centre_tmax_", "rainout_centre_tmax_", "rainout_centre_tend_"),
    ) && return "K"
    any(
        p -> startswith(id, p),
        (
            "depleted_mantle_xfe_",
            "rainout_depleted_xfe_",
            "tmax_rel_l2_hot_",
            "iron_inventory_drift_",
            "rainout_iron_inventory_drift_",
            "energy_lse_residual_",
            "enthalpy_residual_",
        ),
    ) && return "dimensionless"
    return throw(ArgumentError("unknown metric id '$id'"))
end

"""
    metric_limit(id; d_shell_ref=400.0) -> NamedTuple

Return `(; atol, rtol, comparison)` for CI or suite metric `id`.
"""
function metric_limit(id::AbstractString; d_shell_ref::Float64=400.0)
    _lim(a::Real, cmp::String="isapprox") = (; atol=Float64(a), rtol=0.0, comparison=cmp)
    nx = metric_nx(id)
    _nx_pair(a65::Float64, a129::Float64) =
        if nx == 65
            a65
        else
            (nx == 129 ? a129 : throw(ArgumentError("unsupported nx=$nx for '$id'")))
        end
    startswith(id, "core_radius_") &&
        return _lim(core_radius_atol(nx; L_box=L_BOX_PERC, cells=CORE_RADIUS_ATOL_CELLS))
    startswith(id, "core_t50_yr_") &&
        return _lim(_nx_pair(CORE_T50_ATOL_YR_NX65, CORE_T50_ATOL_YR_NX129))
    startswith(id, "depleted_mantle_xfe_") &&
        return _lim(_nx_pair(DEPLETED_XFE_ATOL_NX65, DEPLETED_XFE_ATOL_NX129))
    startswith(id, "centre_tmax_") &&
        return _lim(_nx_pair(CENTRE_TMAX_ATOL_NX65, CENTRE_TMAX_ATOL_NX129))
    startswith(id, "tmax_rel_l2_hot_") &&
        return _lim(_nx_pair(TMAX_REL_L2_LIMIT_NX65, TMAX_REL_L2_LIMIT_NX129), "le_atol")
    startswith(id, "porous_shell_depth_") &&
        return _lim(porous_shell_atol(nx, d_shell_ref; L_box=L_BOX_PERC))
    startswith(id, "iron_inventory_drift_") && return _lim(IRON_DRIFT_LIMIT, "le_atol")
    startswith(id, "rainout_iron_inventory_drift_") &&
        return _lim(RAINOUT_IRON_DRIFT_LIMIT, "le_atol")
    startswith(id, "energy_lse_residual_") && return _lim(ENERGY_RESIDUAL_LIMIT, "le_atol")
    startswith(id, "enthalpy_residual_") && return _lim(ENTHALPY_RESIDUAL_LIMIT, "le_atol")
    startswith(id, "rainout_core_radius_") && return _lim(
        core_radius_atol(nx; L_box=L_BOX_RAINOUT, cells=RAINOUT_RADIUS_ATOL_CELLS)
    )
    startswith(id, "rainout_depleted_xfe_") &&
        return _lim(RAINOUT_DEPLETED_XFE_LIMIT_NX65, "le_atol")
    any(p -> startswith(id, p), ("rainout_centre_tmax_", "rainout_centre_tend_")) &&
        return _lim(_nx_pair(RAINOUT_CENTRE_T_ATOL_NX65, RAINOUT_CENTRE_T_ATOL_NX129))
    return throw(ArgumentError("unknown metric id '$id'"))
end

"""
    metric_passes(id, value, reference; d_shell_ref=400.0) -> Bool

Return whether `value` passes the comparison and tolerance of metric `id` against `reference`.
"""
function metric_passes(
    id::AbstractString, value::Float64, reference::Float64; d_shell_ref::Float64=400.0
)::Bool
    lim = metric_limit(id; d_shell_ref)
    lim.comparison == "isapprox" &&
        return isapprox(value, reference; atol=lim.atol, rtol=lim.rtol)
    return iszero(reference) && isfinite(value) && 0.0 <= value <= lim.atol
end

"""
    evaluate_core_formation_benchmark(; seed=PSV.SEED_DEFAULT, reference=nothing) -> NamedTuple

Run the `Nx = 65` CI percolation benchmark against the `Nr = 500` 1-D spherical reference.
"""
function evaluate_core_formation_benchmark(; seed::Int=PSV.SEED_DEFAULT, reference=nothing)
    ref = reference === nothing ? percolation_reference_solution() : reference
    run = run_percolation_case(; Nx=NX_REFERENCE, seed=seed, reference=ref)
    nx = NX_REFERENCE
    metrics = Dict{String,Float64}(
        "core_radius_nx$nx" => run.rcore,
        "core_t50_yr_nx$nx" => run.core_t50_yr,
        "depleted_mantle_xfe_nx$nx" => run.depleted_mantle_xfe,
        "centre_tmax_nx$nx" => run.T_centre,
        "tmax_rel_l2_hot_nx$nx" => run.tmax_rel_l2,
        "porous_shell_depth_nx$nx" => run.shell_depth,
        "iron_inventory_drift_nx$nx" => run.iron_inventory_drift,
        "energy_lse_residual_nx$nx" => run.energy_lse_residual,
        "enthalpy_residual_1d" => ref.enthalpy_residual,
    )
    return (; runs=Dict{Int,Any}(nx => run), metrics, reference=ref)
end

"""
    _centre_cell(ref, L_box, nx, R_p) -> Int

Return 1-D shell index matching the midpoint of the innermost `dx / 2` radial bin on an `nx` grid.
"""
function _centre_cell(ref, L_box::Float64, nx::Int, R_p::Float64)::Int
    nr = length(ref.T_max)
    return clamp(floor(Int, (0.25 * L_box / (nx - 1)) / (R_p / nr)) + 1, 1, nr)
end

"""
    _percolation_ref_scalars(ref) -> Tuple{Float64,Float64}

Return `(depleted_xfe_ref, core_t50_yr_ref)` from 1-D percolation reference `ref`.
"""
function _percolation_ref_scalars(ref)
    r_lo, r_hi = DEPLETED_BAND_PERC_M
    dep = [r_lo <= x <= r_hi for x in ref.r]
    i50 = something(findfirst(>=(0.5 * ref.rcore), ref.rcore_hist), 0)
    return sum(ref.Xfe[dep]) / count(dep), i50 * DT_YR_CASE
end

"""
    expected_metric_references(; ref=percolation_reference_solution()) -> Dict{String,Float64}

Build expected reference values keyed by `EXPECTED_METRIC_IDS` for CI percolation record `core_formation`.
"""
function expected_metric_references(;
    ref=percolation_reference_solution()
)::Dict{String,Float64}
    nx = NX_REFERENCE
    c1 = _centre_cell(ref, L_BOX_PERC, nx, R_PLANET_PERC)
    xfe_dep_ref, t50_ref = _percolation_ref_scalars(ref)

    refs = Dict{String,Float64}(id => 0.0 for id in EXPECTED_METRIC_IDS)
    refs["core_radius_nx$nx"] = ref.rcore
    refs["core_t50_yr_nx$nx"] = t50_ref
    refs["depleted_mantle_xfe_nx$nx"] = xfe_dep_ref
    refs["centre_tmax_nx$nx"] = ref.T_max[c1]
    refs["porous_shell_depth_nx$nx"] = ref.d_shell
    return refs
end

# Regression bands: 3x 3-seed spread (seeds 42, 1, 2) at Nx = 65, with 1-step/1-bin floors on quantized metrics.
const PHYSICS_REGRESSION_BANDS = (;
    core_radius_nx65=(; atol=205.0, rtol=0.0),
    core_t50_yr_nx65=(; atol=1.0e4, rtol=0.0),
    depleted_mantle_xfe_nx65=(; atol=0.003, rtol=0.0),
    centre_tmax_nx65=(; atol=1.5, rtol=0.0),
    tmax_rel_l2_hot_nx65=(; atol=0.002, rtol=0.0),
    porous_shell_depth_nx65=(; atol=375.0, rtol=0.0),
)

const REPLAY_RTOL = 1.0e-6
const REPLAY_ATOL_BOUNDS = (;
    core_radius_nx65=50.0,
    core_t50_yr_nx65=1.0e4,
    porous_shell_depth_nx65=375.0,
    iron_inventory_drift_nx65=1.0e-6,
    energy_lse_residual_nx65=1.0e-9,
)

const HASHED_CASE_CONSTANTS = (
    :R_PLANET_PERC,
    :L_BOX_PERC,
    :T_FORM_YR_PERC,
    :N_STEPS_PERC,
    :DEPLETED_BAND_PERC_M,
    :PHI_INIT_CASE,
    :DT_YR_CASE,
    :NX_REFERENCE,
    :NR_REFERENCE,
    :TMAX_L2_T_MIN,
    :CORE_RADIUS_ATOL_CELLS,
    :CORE_T50_ATOL_YR_NX65,
    :DEPLETED_XFE_ATOL_NX65,
    :CENTRE_TMAX_ATOL_NX65,
    :TMAX_REL_L2_LIMIT_NX65,
    :IRON_DRIFT_LIMIT,
    :ENERGY_RESIDUAL_LIMIT,
    :ENTHALPY_RESIDUAL_LIMIT,
    REFERENCE_CF_CONSTANTS...,
)

"""
    _constant(name) -> Any

Resolve hashed constant `name` from `CoreFormationValidation` or `PorousShellValidation`.
"""
function _constant(name::Symbol)
    return isdefined(@__MODULE__, name) ? getfield(@__MODULE__, name) : getfield(PSV, name)
end

"""
    canonical_config_text(cfg=make_percolation_case_config()) -> String

Serialize `cfg` and all `HASHED_CASE_CONSTANTS` into deterministic canonical text.
"""
function canonical_config_text(cfg::SimulationConfig=make_percolation_case_config())::String
    io = IOBuffer()
    MSV._print_config_sections(io, cfg, "")
    for name in (HASHED_CASE_CONSTANTS..., PSV.REFERENCE_LAW_CONSTANTS...)
        println(io, "case.", name, "=", PSV._canonical_field_repr(_constant(name)))
    end
    return String(take!(io))
end

"""
    canonical_config_sha256(cfg=make_percolation_case_config()) -> String

Return 64-character lowercase hexadecimal SHA-256 digest of `canonical_config_text(cfg)`.
"""
canonical_config_sha256(cfg::SimulationConfig=make_percolation_case_config())::String =
    bytes2hex(sha256(canonical_config_text(cfg)))

"""
    expected_config_summary(cfg=make_percolation_case_config()) -> Dict{String,Any}

Build `[config]` summary dictionary matching `REQUIRED_CONFIG_KEYS["core_formation"]`.
"""
function expected_config_summary(
    cfg::SimulationConfig=make_percolation_case_config()
)::Dict{String,Any}
    cf = cfg.coreformation
    return Dict{String,Any}(
        "Nx" => cfg.grid.Nx,
        "Nr_reference" => NR_REFERENCE,
        "n_steps" => cfg.time.n_steps,
        "dt_yr" => cfg.time.dt_initial,
        "t_form_yr" => cfg.time.start_time,
        "phi_init" => cfg.porosity.phi_init,
        "porosity_model" => String(cfg.porosity.model),
        "R_planet_m" => cfg.geometry.rplanet,
        "L_box_m" => cfg.grid.xsize,
        "ratio_al" => cfg.thermodynamics.ratio_al,
        "Xfe_bulk" => cf.Xfe_bulk,
        "rho_metal_kg_m3" => cf.rho_metal,
        "rho_metal_solid_kg_m3" => cf.rho_metal_solid,
        "L_metal_J_kg" => cf.L_metal,
        "T_eutectic_K" => cf.T_eutectic,
        "dT_metal_K" => cf.dT_metal,
        "k_metal_W_mK" => cf.k_metal,
        "rhocp_metal_J_m3K" => cf.rhocp_metal,
        "k_metal_ref_m2" => cf.k_metal_ref,
        "phi_crit_perc" => cf.phi_crit_perc,
        "phi_residual" => cf.phi_residual,
        "phi_pack" => cf.phi_pack,
        "droplet_diameter_m" => cf.droplet_diameter_fixed,
        "hindered_exponent" => cf.hindered_exponent,
        "F_settle_start" => cf.F_settle_start,
        "F_perc_end" => cf.F_perc_end,
        "max_subcycles" => cf.max_subcycles,
        "L_melt_J_kg" => cfg.melting.L_melt,
        "T_solidus_K" => cfg.melting.T_solidus[1],
        "T_liquidus_K" => cfg.melting.T_liquidus[1],
        "etasolid_Pa_s" => cfg.materials.etasolidm[1],
        "etamin_Pa_s" => cfg.solver.etamin,
        "eta_fluid_silicate_Pa_s" => cfg.melting.eta_fluid_silicate,
        "T_space_K" => cfg.disk.t_ambient,
        "seed" => cfg.solver.seed,
        "spherical_metric" => cfg.geometry.spherical_metric,
        "spherical_flow" => cfg.geometry.spherical_flow,
    )
end

"""
    _check_recorded_limit!(errors, mid, m; d_shell_ref=400.0) -> Vector{String}

Append an error to `errors` if recorded `(comparison, atol, rtol)` of `m` differs from `metric_limit(mid)`.
"""
function _check_recorded_limit!(
    errors::Vector{String}, mid::String, m; d_shell_ref::Float64=400.0
)
    lim = metric_limit(mid; d_shell_ref)
    atol, rtol, comp = Float64(m["atol"]), Float64(m["rtol"]), String(m["comparison"])
    same =
        comp == lim.comparison &&
        isapprox(atol, lim.atol; rtol=1.0e-12, atol=0.0) &&
        isapprox(rtol, lim.rtol; rtol=1.0e-12, atol=0.0)
    same || push!(
        errors,
        "Recorded tolerance of '$mid' ($comp, atol=$atol, rtol=$rtol) differs from the limit of the code ($(lim.comparison), atol=$(lim.atol), rtol=$(lim.rtol))",
    )
    return errors
end

"""
    check_physics_regression_bands(metrics, record_path) -> Tuple{Bool,Vector{String}}

Compare measured `metrics` against recorded values in `record_path` within `PHYSICS_REGRESSION_BANDS`.

Raises
------
DomainError
    If `isempty(record_path)`.
"""
function check_physics_regression_bands(metrics::Dict{String,Float64}, record_path::String)
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    isfile(record_path) || return (false, ["Validation record not found: $record_path"])
    raw = PSV._parse_record(record_path)
    raw isa String && return (false, [raw])
    recorded = Dict{String,Float64}()
    for m in get(raw, "metrics", Any[])
        if m isa AbstractDict &&
            get(m, "id", nothing) isa AbstractString &&
            get(m, "value", nothing) isa Real
            recorded[String(m["id"])] = Float64(m["value"])
        end
    end
    errors = String[]
    for sym in sort!(collect(keys(PHYSICS_REGRESSION_BANDS)); by=String)
        mid = String(sym)
        band = getfield(PHYSICS_REGRESSION_BANDS, sym)
        if !haskey(recorded, mid)
            push!(
                errors,
                "Validation record missing metric '$mid' for physics regression band",
            )
        elseif !haskey(metrics, mid)
            push!(errors, "Measured metrics missing '$mid' for physics regression band")
        elseif !isapprox(metrics[mid], recorded[mid]; atol=band.atol, rtol=band.rtol)
            push!(
                errors,
                "Metric '$mid' = $(metrics[mid]) outside physics regression band around recorded $(recorded[mid]) (atol=$(band.atol), rtol=$(band.rtol))",
            )
        end
    end
    return (isempty(errors), errors)
end

"""
    check_validation_reproducibility(bench, record_path; check_recorded_values=true) -> Tuple{Bool,Vector{String}}

Compare a fresh `evaluate_core_formation_benchmark` result `bench` against `record_path`.
"""
function check_validation_reproducibility(
    bench, record_path::String; check_recorded_values::Bool=true
)
    isempty(record_path) && throw(DomainError(record_path, "Record path must be non-empty"))
    isfile(record_path) || return (false, ["Validation record not found: $record_path"])
    raw = PSV._parse_record(record_path)
    raw isa String && return (false, [raw])
    ok_schema, errs = PSV.validate_record_dict(
        raw; require_doc_pages=false, check_doc_sync=false
    )
    ok_schema || return (false, errs)
    errors = String[]
    cfg = make_percolation_case_config()
    append!(errors, reference_literal_mismatches(cfg))
    meta = raw["metadata"]
    String(meta["id"]) == RECORD_ID ||
        push!(errors, "Record id '$(meta["id"])' is not '$RECORD_ID'")
    sha = canonical_config_sha256(cfg)
    String(meta["config_sha256"]) == sha || push!(
        errors,
        "Recorded config_sha256 ($(meta["config_sha256"])) does not match canonical config SHA-256 ($sha)",
    )
    replay =
        check_recorded_values &&
        PSV._same_julia_major_minor(string(get(meta, "julia_version", "")))
    MSV._check_config_summary!(errors, raw["config"], expected_config_summary(cfg))
    ids = [String(m["id"]) for m in raw["metrics"]]
    ids == collect(EXPECTED_METRIC_IDS) || push!(
        errors,
        "Recorded metric IDs $ids do not match expected metric IDs $(collect(EXPECTED_METRIC_IDS))",
    )
    refs = expected_metric_references(; ref=bench.reference)
    d_sh_ref = refs["porous_shell_depth_nx65"]
    for m in raw["metrics"]
        mid = String(m["id"])
        mid in EXPECTED_METRIC_IDS || continue
        Int(m["nx"]) == metric_nx(mid) ||
            push!(errors, "Metric '$mid' has nx $(m["nx"]), not $(metric_nx(mid))")
        String(m["case"]) == CASE_ID ||
            push!(errors, "Metric '$mid' has case '$(m["case"])', not '$CASE_ID'")
        String(m["units"]) == metric_units(mid) || push!(
            errors,
            "Metric '$mid' has units '$(m["units"])', not '$(metric_units(mid))'",
        )
        _check_recorded_limit!(errors, mid, m; d_shell_ref=d_sh_ref)
        ref = Float64(m["reference"])
        isapprox(ref, refs[mid]; rtol=1.0e-12, atol=1.0e-12) || push!(
            errors,
            "Recorded reference for '$mid' ($ref) does not match recomputed reference ($(refs[mid]))",
        )
        if !haskey(bench.metrics, mid)
            push!(errors, "Benchmark output missing metric '$mid'")
            continue
        end
        measured = bench.metrics[mid]
        PSV.fits_known_failure(RECORD_ID, mid, measured) ||
            metric_passes(mid, measured, refs[mid]; d_shell_ref=d_sh_ref) ||
            push!(
                errors,
                "Measured metric '$mid' = $measured fails its limit around $(refs[mid])",
            )
        if replay
            recorded = Float64(m["value"])
            atol = get(REPLAY_ATOL_BOUNDS, Symbol(mid), 1.0e-12)
            isapprox(measured, recorded; rtol=REPLAY_RTOL, atol) || push!(
                errors,
                "Measured metric '$mid' = $measured differs from recorded value $recorded (rtol=$REPLAY_RTOL, atol=$atol)",
            )
        end
    end
    append!(errors, last(check_physics_regression_bands(bench.metrics, record_path)))
    return (isempty(errors), errors)
end

# -----------------------------------------------------------------------------
# Multi-Case Suite Record (percolation at Nx = 129, rain-out at Nx = 65 and 129)
# -----------------------------------------------------------------------------

# (tag, case_id, Nx, R_planet_m, L_box_m, t_form_myr, phi_init, n_steps)
const SUITE_CASES = (
    (
        "perc_nx129",
        CASE_ID,
        NX_SUITE,
        R_PLANET_PERC,
        L_BOX_PERC,
        T_FORM_YR_PERC * 1.0e-6,
        PHI_INIT_CASE,
        N_STEPS_PERC,
    ),
    (
        "rainout_nx65",
        RAINOUT_CASE_ID,
        NX_REFERENCE,
        R_PLANET_RAINOUT,
        L_BOX_RAINOUT,
        T_FORM_YR_RAINOUT * 1.0e-6,
        PHI_INIT_CASE,
        N_STEPS_RAINOUT,
    ),
    (
        "rainout_nx129",
        RAINOUT_CASE_ID,
        NX_SUITE,
        R_PLANET_RAINOUT,
        L_BOX_RAINOUT,
        T_FORM_YR_RAINOUT * 1.0e-6,
        PHI_INIT_CASE,
        N_STEPS_RAINOUT,
    ),
)

const SUITE_RESULT_HEADER = (
    "tag",
    "case_id",
    "Nx",
    "R_planet_m",
    "t_form_myr",
    "n_steps",
    "dx",
    "rcore",
    "rcore_ref",
    "core_t50_yr",
    "core_t50_yr_ref",
    "depleted_xfe",
    "depleted_xfe_ref",
    "T_centre",
    "T_centre_ref",
    "T_centre_end",
    "T_centre_end_ref",
    "tmax_rel_l2",
    "shell_depth",
    "shell_depth_ref",
    "iron_drift",
    "energy_res",
    "wall_s",
)

const SUITE_METRIC_SPECS = (
    ("core_radius_nx129", "perc_nx129", CASE_ID, 129),
    ("core_t50_yr_nx129", "perc_nx129", CASE_ID, 129),
    ("depleted_mantle_xfe_nx129", "perc_nx129", CASE_ID, 129),
    ("centre_tmax_nx129", "perc_nx129", CASE_ID, 129),
    ("tmax_rel_l2_hot_nx129", "perc_nx129", CASE_ID, 129),
    ("iron_inventory_drift_nx129", "perc_nx129", CASE_ID, 129),
    ("rainout_core_radius_nx65", "rainout_nx65", RAINOUT_CASE_ID, 65),
    ("rainout_depleted_xfe_nx65", "rainout_nx65", RAINOUT_CASE_ID, 65),
    ("rainout_centre_tmax_nx65", "rainout_nx65", RAINOUT_CASE_ID, 65),
    ("rainout_centre_tend_nx65", "rainout_nx65", RAINOUT_CASE_ID, 65),
    ("rainout_iron_inventory_drift_nx65", "rainout_nx65", RAINOUT_CASE_ID, 65),
    ("rainout_core_radius_nx129", "rainout_nx129", RAINOUT_CASE_ID, 129),
    ("rainout_centre_tend_nx129", "rainout_nx129", RAINOUT_CASE_ID, 129),
)

const SUITE_REFERENCE_VALUES = (
    ("core_radius_nx129", 9039.999999999998),
    ("core_t50_yr_nx129", 640000.0),
    ("depleted_mantle_xfe_nx129", 0.07762270560024698),
    ("centre_tmax_nx129", 1513.4794538274527),
    ("rainout_core_radius_nx65", 32399.999999999993),
    ("rainout_centre_tmax_nx65", 1598.6770440114549),
    ("rainout_centre_tend_nx65", 1597.4755552809604),
    ("rainout_core_radius_nx129", 32399.999999999993),
    ("rainout_centre_tend_nx129", 1597.4756226144489),
)

const SUITE_HASHED_CONSTANTS = (
    :NX_SUITE,
    :R_PLANET_RAINOUT,
    :L_BOX_RAINOUT,
    :T_FORM_YR_RAINOUT,
    :N_STEPS_RAINOUT,
    :N_STEPS_CAP_RAINOUT,
    :DT_MAX_K_RAINOUT,
    :DT_YR_REF_RAINOUT,
    :DEPLETED_BAND_RAINOUT_M,
    :RAINOUT_RADIUS_ATOL_CELLS,
    :CORE_T50_ATOL_YR_NX129,
    :DEPLETED_XFE_ATOL_NX129,
    :CENTRE_TMAX_ATOL_NX129,
    :TMAX_REL_L2_LIMIT_NX129,
    :RAINOUT_DEPLETED_XFE_LIMIT_NX65,
    :RAINOUT_CENTRE_T_ATOL_NX65,
    :RAINOUT_CENTRE_T_ATOL_NX129,
    :RAINOUT_IRON_DRIFT_LIMIT,
    :SUITE_REFERENCE_VALUES,
    HASHED_CASE_CONSTANTS...,
)

"""
    suite_metric_ids() -> Vector{String}

Return ordered metric identifiers of `SUITE_METRIC_SPECS`.
"""
suite_metric_ids()::Vector{String} = [s[1] for s in SUITE_METRIC_SPECS]

"""
    suite_reference_value(id) -> Float64

Return pinned 1-D reference value (or `0.0` for `le_atol` metrics) of suite metric `id`.

Raises
------
ArgumentError
    If `id` is not in `suite_metric_ids()`.
"""
function suite_reference_value(id::AbstractString)::Float64
    id in suite_metric_ids() || throw(ArgumentError("'$id' is not a suite metric"))
    for (k, v) in SUITE_REFERENCE_VALUES
        k == id && return v
    end
    id in (
        "tmax_rel_l2_hot_nx129",
        "iron_inventory_drift_nx129",
        "rainout_depleted_xfe_nx65",
        "rainout_iron_inventory_drift_nx65",
    ) && return 0.0
    return throw(ArgumentError("no reference registered for suite metric '$id'"))
end

"""
    expected_suite_references(; ref_perc, ref_rain) -> Dict{String,Float64}

Recompute suite metric reference values from fresh 1-D `ref_perc` and `ref_rain` solutions.
"""
function expected_suite_references(;
    ref_perc=percolation_reference_solution(), ref_rain=rainout_reference_solution()
)::Dict{String,Float64}
    c1_p129 = _centre_cell(ref_perc, L_BOX_PERC, NX_SUITE, R_PLANET_PERC)
    xfe_dep_p, t50_p = _percolation_ref_scalars(ref_perc)
    c1_r65 = _centre_cell(ref_rain, L_BOX_RAINOUT, NX_REFERENCE, R_PLANET_RAINOUT)
    c1_r129 = _centre_cell(ref_rain, L_BOX_RAINOUT, NX_SUITE, R_PLANET_RAINOUT)

    refs = Dict{String,Float64}(id => 0.0 for id in suite_metric_ids())
    refs["core_radius_nx129"] = ref_perc.rcore
    refs["core_t50_yr_nx129"] = t50_p
    refs["depleted_mantle_xfe_nx129"] = xfe_dep_p
    refs["centre_tmax_nx129"] = ref_perc.T_max[c1_p129]
    refs["rainout_core_radius_nx65"] = ref_rain.rcore
    refs["rainout_centre_tmax_nx65"] = ref_rain.T_max[c1_r65]
    refs["rainout_core_radius_nx129"] = ref_rain.rcore
    refs["rainout_centre_tend_nx65"] = ref_rain.T[c1_r65]
    refs["rainout_centre_tend_nx129"] = ref_rain.T[c1_r129]
    return refs
end

"""
    suite_case_config(case; rainout_t_form_myr=nothing) -> SimulationConfig

Build the `SimulationConfig` for an entry of `SUITE_CASES`.
"""
function suite_case_config(case::Tuple; rainout_t_form_myr::Union{Nothing,Float64}=nothing)
    tag, _, nx, rp, lbox, tf_myr, phi, nst = case
    tf_eff = startswith(tag, "rainout_") ? something(rainout_t_form_myr, tf_myr) : tf_myr
    startswith(tag, "rainout_") &&
        return make_rainout_case_config(; Nx=nx, t_form_yr=tf_eff * 1.0e6)
    return make_core_formation_config(;
        Nx=nx, R_p=rp, L_box=lbox, t_form_yr=tf_eff * 1.0e6, phi_init=phi, n_steps=nst
    )
end

# Limit and pinned reference of a metric of the suite record, for `suite_digest_text`
suite_limit(id::AbstractString) = metric_limit(id)
suite_reference(id::AbstractString) = suite_reference_value(id)
# Modules whose physical constants the 1-D reference uses
const DIGEST_SOURCES = (MOSV, MSV, PSV)

"""
    suite_config_text(; rainout_t_form_myr=nothing, rules...) -> String

Serialize all three suite case configurations (`perc_nx129`, `rainout_nx65`, `rainout_nx129`)
and all hashed constants under distinct prefixes, then the rules of the suite
(`suite_digest_text`, which takes the keywords `rules`).
"""
function suite_config_text(;
    rainout_t_form_myr::Union{Nothing,Float64}=nothing, rules...
)::String
    io = IOBuffer()
    for case in SUITE_CASES
        tag = case[1]
        cfg = suite_case_config(case; rainout_t_form_myr)
        println(io, "suite.", tag, "=", PSV._canonical_field_repr(collect(Any, case)))
        MSV._print_config_sections(io, cfg, "suite.$(tag).")
    end
    for name in (SUITE_HASHED_CONSTANTS..., PSV.REFERENCE_LAW_CONSTANTS...)
        println(io, "case.", name, "=", PSV._canonical_field_repr(_constant(name)))
    end
    print(io, PSV.suite_digest_text(@__MODULE__; rules...))
    return String(take!(io))
end

"""
    suite_config_sha256(; kwargs...) -> String

SHA-256 digest of `suite_config_text(; kwargs...)`.
"""
suite_config_sha256(; kwargs...)::String = bytes2hex(sha256(suite_config_text(; kwargs...)))

"""
    expected_suite_config_summary() -> Dict{String,Any}

Build `[config]` summary dictionary matching `REQUIRED_CONFIG_KEYS["core_formation_suite"]`.
"""
function expected_suite_config_summary()::Dict{String,Any}
    return Dict{String,Any}(
        "tags" => [String(c[1]) for c in SUITE_CASES],
        "Nx" => [Int(c[3]) for c in SUITE_CASES],
        "R_planet_m" => [Float64(c[4]) for c in SUITE_CASES],
        "L_box_m" => [Float64(c[5]) for c in SUITE_CASES],
        "t_form_myr" => [Float64(c[6]) for c in SUITE_CASES],
        "phi_init" => [Float64(c[7]) for c in SUITE_CASES],
        "n_steps" => [Int(c[8]) for c in SUITE_CASES],
        "dt_yr" => DT_YR_CASE,
        "dT_max_K" => [
            c[2] == RAINOUT_CASE_ID ? DT_MAX_K_RAINOUT : DT_MAX_K_FIXED for c in SUITE_CASES
        ],
        "dt_yr_reference_rainout" => DT_YR_REF_RAINOUT,
        "Nr_reference" => NR_REFERENCE,
        "Xfe_bulk" => XFE_INIT_REF,
        "k_metal_ref_m2" => K_METAL_PERM_CASE,
        "droplet_diameter_m" => D_DROP_FIXED_REF,
        "etasolid_Pa_s" => ETA_SOLID_REF,
        "etamin_Pa_s" => ETA_MIN_CASE,
        "eta_fluid_silicate_Pa_s" => ETA_FLUID_SIL_CASE,
        "seed" => PSV.SEED_DEFAULT,
        "porosity_model" => "henke2012",
        "spherical_metric" => true,
        "spherical_flow" => true,
    )
end

"""
    check_suite_record_static(path; check_doc_sync=true) -> Tuple{Bool,Vector{String}}

Statically verify `core_formation_suite.toml` against `SUITE_CASES`, `suite_config_sha256`,
pinned 1-D references, and tolerances without rerunning `Nx = 129` simulations.
"""
function check_suite_record_static(
    path::String; check_doc_sync::Bool=true
)::Tuple{Bool,Vector{String}}
    isempty(path) && throw(DomainError(path, "Record path must be non-empty"))
    isfile(path) || return (false, ["Suite record not found: $path"])
    raw = PSV._parse_record(path)
    raw isa String && return (false, [raw])
    ok_schema, errs = PSV.validate_record_dict(raw; require_doc_pages=true, check_doc_sync)
    ok_schema || return (false, errs)
    errors = String[]
    meta = raw["metadata"]
    String(meta["id"]) == SUITE_RECORD_ID ||
        push!(errors, "Record id '$(meta["id"])' is not '$SUITE_RECORD_ID'")
    sha = suite_config_sha256()
    String(meta["config_sha256"]) == sha || push!(
        errors,
        "Recorded config_sha256 ($(meta["config_sha256"])) does not match suite SHA-256 ($sha)",
    )
    MSV._check_config_summary!(errors, raw["config"], expected_suite_config_summary())
    ids = [String(m["id"]) for m in raw["metrics"]]
    ids == suite_metric_ids() ||
        push!(errors, "Recorded metric ids $ids do not match $(suite_metric_ids())")
    spec_by_id = Dict(s[1] => s for s in SUITE_METRIC_SPECS)
    for m in raw["metrics"]
        mid = String(m["id"])
        haskey(spec_by_id, mid) || continue
        _, _, exp_case, exp_nx = spec_by_id[mid]
        String(m["case"]) == exp_case ||
            push!(errors, "Metric '$mid' has case '$(m["case"])', not '$exp_case'")
        Int(m["nx"]) == exp_nx ||
            push!(errors, "Metric '$mid' has nx $(m["nx"]), not $exp_nx")
        String(m["units"]) == metric_units(mid) || push!(
            errors,
            "Metric '$mid' has units '$(m["units"])', not '$(metric_units(mid))'",
        )
        _check_recorded_limit!(errors, mid, m)
        value = Float64(m["value"])
        ref = Float64(m["reference"])
        pinned = suite_reference_value(mid)
        isapprox(ref, pinned; rtol=1.0e-12, atol=0.0) || push!(
            errors,
            "Recorded reference of '$mid' ($ref) differs from pinned 1-D value ($pinned)",
        )
        PSV.fits_known_failure(SUITE_RECORD_ID, mid, value) ||
            metric_passes(mid, value, pinned) ||
            push!(errors, "Metric '$mid' = $value fails its limit around $pinned")
    end
    return (isempty(errors), errors)
end

end # module CoreFormationValidation
