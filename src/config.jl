"""
Configuration module for Erebus.jl simulation parameters.

Provides structured types, TOML parsing, physical bounds validation,
and serialization for parameter space exploration.
"""

using DocStringExtensions
using StaticArrays
using TOML

"""
Grid discretization and spatial domain parameters.

$(FIELDS)
"""
Base.@kwdef struct GridConfig
    xsize::Float64 = 140_000.0
    ysize::Float64 = 140_000.0
    Nx::Int = 33
    Ny::Int = 33
    markers_per_cell_x::Int = 4
    markers_per_cell_y::Int = 4
end

"""
Planetary body geometry parameters.

$(FIELDS)
"""
Base.@kwdef struct GeometryConfig
    rplanet::Float64 = 50_000.0
    rcrust::Float64 = 50_000.0
    xcenter::Float64 = 70_000.0
    ycenter::Float64 = 70_000.0
    psurface::Float64 = 1.0e+3
    spherical_metric::Bool = true
    spherical_flow::Bool = spherical_metric
    metric_regularization_cells::Float64 = 0.5
    gravity_mode::Symbol = :enclosed_mass
    gravity_nr_factor::Int = 4
end

"""
Timestepping and temporal integration parameters.

Time parameters (`dt_initial`, `dt_longest`, `start_time`, `endtime`) are defined in years [yr].
Simulation routines convert them to seconds using `yearlength`.

$(FIELDS)
"""
struct TimeConfig
    dt_initial::Float64
    dt_longest::Float64
    dtcoefdn::Float64
    dtcoefup::Float64
    dtstep::Int
    dxymax::Float64
    dxymax_fluid::Float64
    dxymax_air::Float64
    vpratio::Float64
    DTmax::Float64
    yearlength::Float64
    start_time::Float64
    endtime::Float64
    start_step::Int
    n_steps::Int
end

function TimeConfig(;
    dt_initial::Real=1.0e11 / SECONDS_PER_YEAR,
    dt_longest::Real=1.0e11 / SECONDS_PER_YEAR,
    dtcoefdn::Real=0.5,
    dtcoefup::Real=1.2,
    dtstep::Integer=200,
    dxymax::Real=0.05,
    dxymax_fluid::Real=0.15,
    dxymax_air::Real=0.0,
    vpratio::Real=1.0 / 3.0,
    DTmax::Real=20.0,
    yearlength::Real=SECONDS_PER_YEAR,
    start_time::Real=2.25e6,
    endtime::Real=15.0e6,
    start_step::Integer=1,
    n_steps::Integer=10,
)
    return TimeConfig(
        Float64(dt_initial),
        Float64(dt_longest),
        Float64(dtcoefdn),
        Float64(dtcoefup),
        Int(dtstep),
        Float64(dxymax),
        Float64(dxymax_fluid),
        Float64(dxymax_air),
        Float64(vpratio),
        Float64(DTmax),
        Float64(yearlength),
        Float64(start_time),
        Float64(endtime),
        Int(start_step),
        Int(n_steps),
    )
end

"""
Return effective sticky-air displacement CFL cap (`dxymax` when `dxymax_air == 0.0` sentinel).

$(SIGNATURES)

# Arguments
- `t`: Time configuration (`TimeConfig`).

# Returns
- `Float64`: Effective sticky-air displacement cap in grid cell units.
"""
_effective_dxymax_air(t::TimeConfig)::Float64 =
    iszero(t.dxymax_air) ? t.dxymax : t.dxymax_air

"""
Nonlinear iterations and solver control parameters.

$(FIELDS)
"""
Base.@kwdef struct SolverConfig
    max_plastic_iterations::Int = 10_000
    max_thermochemical_iterations::Int = 50
    max_dt_reductions::Int = 5
    yerrmax::Float64 = 1.0e+2
    plastic_cycle_window::Int = 10
    anderson_depth::Int = 5
    plastic_stall_passes::Int = 1000
    joint_spread_starts::Int = 8
    etawt::Float64 = 0.0
    dphimax::Float64 = 0.1
    seed::Int = 42
    use_pardiso::Bool = false
    direct_solver::Symbol = :umfpack
    pardiso_nthreads::Int = 0
    pardiso_max_refine::Int = 20
    etaphikoef::Float64 = 1.0
    etamin::Float64 = 1.0e+12
    etamax::Float64 = 1.0e+23
    dsubgridt::Float64 = 1.0
    dsubgrids::Float64 = 0.0
    randomize_composition::Bool = true
    p2m_mode::Symbol = :tiled
    tile_size::Int = 4
    hydromech_solver::Symbol = :direct
    krylov_method::Symbol = :fgmres
    krylov_rtol::Float64 = 1.0e-6
    krylov_atol::Float64 = 1.0e-10
    krylov_maxiter::Int = 200
    krylov_restart::Int = 50
    darcy_elimination::Bool = false
    preconditioner::Symbol = :block_schur
    mg_levels::Int = 4
    mg_pre_smooth::Int = 2
    mg_post_smooth::Int = 2
    mg_smoother::Symbol = :damped_jacobi
    mg_omega::Float64 = 0.67
    experimental::Bool = false
    stokes_skip_active::Bool = false
    stokes_skip_max_interval::Int = 10
    stokes_skip_max_disp_cells::Float64 = 5.0e-2
    stokes_skip_max_vel_err_cells::Float64 = 2.0e-3
    stokes_skip_max_ve_stress_Pa::Float64 = 2.5e4
    stokes_skip_max_dT_K::Float64 = 5.0
    stokes_skip_max_dlog_phi::Float64 = 0.05
    stokes_skip_max_dlog_eta::Float64 = 0.10
    stokes_skip_max_dphi_rxn::Float64 = 1.0e-4
    stokes_skip_max_v_seg::Float64 = 1.0e-12
end

"""
MPI distributed execution configuration.

$(FIELDS)
"""
Base.@kwdef struct MPIConfig
    enable::Bool = false
    px::Int = 0
    py::Int = 0
    halo_width::Int = 1
end

"""
Poroelastic constitutive parameters and porosity limits.

Compressibilities default to production values: `betasolid = 2.5e-11` and `betafluid = 4.0e-10`.

$(FIELDS)
"""
Base.@kwdef struct PoroelasticConfig
    betasolid::Float64 = 2.5e-11
    betafluid::Float64 = 4.0e-10
    phimin::Float64 = 1.0e-4
    phimax::Float64 = 0.9999
    hydrofracture::Bool = false
    kappa_frac::Float64 = 1.0e3
    gamma_frac::Float64 = 1.0
    k_frac_max::Float64 = 1.0e-9
    theta_frac::Float64 = 1.0
    ramp_width::Float64 = 0.0
    rx_floor_prefactor::Float64 = 1.0e-5

    function PoroelasticConfig(
        betasolid::Real,
        betafluid::Real,
        phimin::Real,
        phimax::Real,
        hydrofracture::Bool,
        kappa_frac::Real,
        gamma_frac::Real,
        k_frac_max::Real,
        theta_frac::Real,
        ramp_width::Real,
        rx_floor_prefactor::Real,
    )
        (0.0 < theta_frac <= 1.0) ||
            throw(DomainError(theta_frac, "theta_frac must be in (0, 1]"))
        (0.0 <= ramp_width <= 1.0) ||
            throw(DomainError(ramp_width, "ramp_width must be in [0, 1]"))
        (rx_floor_prefactor > 0.0) ||
            throw(DomainError(rx_floor_prefactor, "rx_floor_prefactor must be > 0"))
        new(
            Float64(betasolid),
            Float64(betafluid),
            Float64(phimin),
            Float64(phimax),
            hydrofracture,
            Float64(kappa_frac),
            Float64(gamma_frac),
            Float64(k_frac_max),
            Float64(theta_frac),
            Float64(ramp_width),
            Float64(rx_floor_prefactor),
        )
    end
end

"""
Thermodynamic, radioactive heating, and phase change parameters.

$(FIELDS)
"""
Base.@kwdef struct ThermalConfig
    hr_al::Bool = true
    hr_fe::Bool = false
    ratio_al::Float64 = 5.0e-5
    E_al::Float64 = 5.0470e-13
    f_al::Float64 = 1.9e23
    t_half_al::Float64 = 717_000.0 * 31_540_000.0
    ratio_fe::Float64 = 1.15e-8
    E_fe::Float64 = 4.34e-13
    f_fe::Float64 = 1.957e24
    t_half_fe::Float64 = 2_620_000.0 * 31_540_000.0
    tmsolidphase::Float64 = 1400.0
    tmfluidphase::Float64 = 273.0
    brine_freezing_active::Bool = false
    w_salt_brine::Float64 = 0.0
    T_eutectic_brine::Float64 = 251.55
    w_eutectic_brine::Float64 = 0.2369
    Lᶠ::Float64 = 333.55e3
    rho_ice::Float64 = 1000.0
    ice_latent_heat::Bool = true
    dT_ice::Float64 = 2.0
    pore_properties::Symbol = :constant
    phim0::Float64 = 0.2
    thermal_buoyancy::Bool = true
    fluid_viscosity_mode::Symbol = :arrhenius
    fluid_viscosity_Ea::Float64 = 15.0e3
    fluid_viscosity_T0::Float64 = 293.15
    fluid_viscosity_eta0::Float64 = 1.0e-3
    surface_radiation::Bool = false
    emissivity::Float64 = 0.9
    sigma_sb::Float64 = 5.670374419e-8
    surface_temperature::Symbol = :sticky_air
end

"""
Return minimum liquid-water temperature [K] required for forward silicate hydration.

$(SIGNATURES)

# Arguments
- `tmfluidphase`: Pore-ice melting onset temperature [K].
- `dT_ice`: Pore-ice melting interval width [K].
- `ice_latent_heat`: Whether pore-ice fusion enthalpy over `[tmfluidphase, tmfluidphase + dT_ice]` is active (`Bool`).

# Returns
- `T_hyd_min`: `tmfluidphase + dT_ice` when `ice_latent_heat` is `true`, else `tmfluidphase` [K].
"""
@inline function hydration_temperature_threshold(
    tmfluidphase::Real, dT_ice::Real, ice_latent_heat::Bool
)::Float64
    return Float64(tmfluidphase) + (ice_latent_heat ? Float64(dT_ice) : 0.0)
end

"""
Return effective pore-fluid liquidus (melting threshold) temperature [K] from `ThermalConfig`.

Returns `th.tmfluidphase` when `th.brine_freezing_active` is `false`, or the saline-brine
liquidus temperature `compute_brine_liquidus_temperature` when `true`.

$(SIGNATURES)

# Arguments
- `th`: Thermal configuration (`ThermalConfig`).

# Returns
- `T_melt_eff`: Effective pore-fluid liquidus temperature [K].
"""
@inline function effective_fluid_melting_temperature(th::ThermalConfig)::Float64
    th.brine_freezing_active || return Float64(th.tmfluidphase)
    return compute_brine_liquidus_temperature(
        th.w_salt_brine;
        T_pure=th.tmfluidphase,
        T_eutectic_brine=th.T_eutectic_brine,
        w_eutectic_brine=th.w_eutectic_brine,
    )
end

"""
Return minimum liquid-water temperature [K] for forward hydration from `ThermalConfig`.

$(SIGNATURES)

# Arguments
- `th`: Thermal configuration (`ThermalConfig`).

# Returns
- `T_hyd_min`: Minimum temperature for forward silicate hydration [K].
"""
@inline function hydration_temperature_threshold(th::ThermalConfig)::Float64
    return hydration_temperature_threshold(
        effective_fluid_melting_temperature(th), th.dT_ice, th.ice_latent_heat
    )
end

"""
Material phase properties for 3-phase staggered grid.

Index 1: Planetesimal core / mantle
Index 2: Porous silicate crust / rock
Index 3: Sticky air / space

$(FIELDS)
"""
Base.@kwdef struct MaterialConfig
    rhosolidm::SVector{3,Float64} = SVector{3,Float64}([3300.0, 3300.0, 1.0])
    rhofluidm::SVector{3,Float64} = SVector{3,Float64}([1000.0, 1000.0, 1.0])
    etasolidm::SVector{3,Float64} = SVector{3,Float64}([1.0e+19, 1.0e+19, 1.0e+16])
    etasolidmm::SVector{3,Float64} = SVector{3,Float64}([1.0e+19, 1.0e+19, 1.0e+16])
    etafluidm::SVector{3,Float64} = SVector{3,Float64}([1.0e+12, 1.0e+12, 1.0e-03])
    etafluidmm::SVector{3,Float64} = SVector{3,Float64}([1.0e-03, 1.0e-03, 1.0e-03])
    rhocpsolidm::SVector{3,Float64} = SVector{3,Float64}([3.3e+06, 3.3e+06, 3.0e+06])
    rhocpfluidm::SVector{3,Float64} = SVector{3,Float64}([1.0e+06, 1.0e+06, 3.0e+06])
    alphasolidm::SVector{3,Float64} = SVector{3,Float64}([3.0e-05, 3.0e-05, 0.0])
    alphafluidm::SVector{3,Float64} = SVector{3,Float64}([5.0e-05, 5.0e-05, 0.0])
    ksolidm::SVector{3,Float64} = SVector{3,Float64}([3.0, 3.0, 3000.0])
    kfluidm::SVector{3,Float64} = SVector{3,Float64}([50.0, 50.0, 3000.0])
    gggsolidm::SVector{3,Float64} = SVector{3,Float64}([1.0e+10, 1.0e+10, 1.0e+10])
    frictsolidm::SVector{3,Float64} = SVector{3,Float64}([0.6, 0.6, 0.0])
    cohessolidm::SVector{3,Float64} = SVector{3,Float64}([1.0e+08, 1.0e+08, 1.0e+08])
    tenssolidm::SVector{3,Float64} = SVector{3,Float64}([6.0e+07, 6.0e+07, 6.0e+07])
    kphim0::SVector{3,Float64} = SVector{3,Float64}([1.0e-13, 1.0e-13, 1.0e-17])
    tkm0::SVector{3,Float64} = SVector{3,Float64}([170.0, 170.0, 170.0])
    XWsolidm_init::SVector{3,Float64} = SVector{3,Float64}([0.5, 0.5, NaN])
end

"""
Output and storage parameters.

$(FIELDS)
"""
Base.@kwdef struct OutputConfig
    output_dir::String = "output"
    savematstep::Int = 10
    visstep::Int = 1
    restart_from::String = ""
    mode::Symbol = :snapshots
    telemetrystep::Int = 1
    telemetry_file::String = "telemetry.csv"
    save_final::Bool = true
    track_water_rock_ratio::Bool = false
    transfer_log_mode::Symbol = :summary
    body_diagnostics::Bool = false
    profile_shells::Int = 20
    track_hydration_temperature::Bool = false
    snapshot_times::Vector{Float64} = Float64[]
end

"""
Protoplanetary disk ambient temperature evolution parameters.

Scaling exponents calibrate semi-analytical disk temperature profiles across
orbital radius and host star mass against multi-zone disk simulation models
(Drążkowska & Dullemond 2018; Lichtenberg et al. 2021; Williams et al. 2026).

$(FIELDS)
"""
Base.@kwdef struct DiskConfig
    enabled::Bool = false
    model::Symbol = :fixed
    t_ambient::Float64 = 170.0
    orbital_distance_au::Float64 = 2.5
    stellar_mass_msun::Float64 = 1.0
    t_cloud::Float64 = 30.0
    t_irr_1au::Float64 = 150.0
    t_peak_1au::Float64 = 520.0
    t_peak_time_1au_myr::Float64 = 0.12
    t_visc_0_myr::Float64 = 0.25
    gamma::Float64 = 1.4
    alpha::Float64 = 2.0
    q_irr::Float64 = 3.0 / 7.0
    q_visc::Float64 = 0.75
    p_r_t::Float64 = 0.25
    p_m_irr::Float64 = 0.25
    p_m_visc::Float64 = 0.30
    p_m_t::Float64 = 0.40
    p_m_visc_decay::Float64 = 0.30
    t_dispersal_myr::Float64 = 3.0
    dt_dispersal_myr::Float64 = 0.1
    p_amb_disk::Float64 = 10.0
    p_amb_space::Float64 = 1.0e-4
    albedo::Float64 = 0.06
    t_eq_custom::Float64 = NaN
    dispersal_active::Bool = false
end

"""
Silicate hydration and dehydration thermochemical reaction parameters.

`delta_H_liquid` is the heat of the reaction per mol of water when the water is liquid
[J/mol]; `NaN` means that the file does not give it. `[boiling]` needs it.

$(FIELDS)
"""
Base.@kwdef struct ReactionConfig
    active::Bool = true
    hydration_active::Bool = true
    dehydration_active::Bool = true
    hydration_mode::Int = 1
    dehydration_mode::Int = 2
    dtreaction_hydration::Float64 = 1.0e10
    dtreaction_dehydration::Float64 = 1.0e8
    delta_H::Float64 = 40_000.0
    delta_H_liquid::Float64 = NaN
    delta_S::Float64 = 60.0
    equilibrium_mode::Symbol = :univariant
    dT_dehydration::Float64 = 10.0
    A_I::Float64 = 1.0e-11
    b_I::Float64 = 2.5e-4
    c_I::Float64 = 543.0
    Sxo_B::Float64 = 2.0e-11
    Tscl_B::Float64 = 10.0
    To_B::Float64 = 293.0
    Sxo_T::Float64 = 2.0e-11
    To_T::Float64 = 293.0
    Ea_T::Float64 = 63.8e3
    alpha_relaxation::Float64 = 0.5
    pfcoeff::Float64 = 0.5
    pferrmax::Float64 = 1.0e5
    tkerrmax::Float64 = 1.0e-3
    p_cavitation::Float64 = 1.0e7
    cfl_reaction::Float64 = 0.5
    dphi_reaction_max::Float64 = 0.01
    fluid_overpressure_coupling::Bool = true
end

"""
Silicate rock melting, latent heat buffering, and melt-weakened rheology parameters.

$(FIELDS)
"""
Base.@kwdef struct MeltingConfig
    active::Bool = false
    T_solidus::SVector{3,Float64} = SVector{3,Float64}([1400.0, 1400.0, NaN])
    T_liquidus::SVector{3,Float64} = SVector{3,Float64}([1800.0, 1800.0, NaN])
    L_melt::Float64 = 4.0e5
    rho_melt::Float64 = 2800.0
    alpha_eta::Float64 = 28.0
    phi_crit::Float64 = 0.4
    eta_melt::Float64 = 10.0
    dpdt_clapeyron::Float64 = 0.0
    soft_turbulence::Bool = false
    turb_exponent::Float64 = 1.0 / 3.0
    eta_fluid_silicate::Float64 = 100.0
    F_turb_start::Float64 = 0.30
    F_turb_end::Float64 = 0.50
    dT_turb_min::Float64 = 10.0
    T_surface_ref::Float64 = 300.0
    k_turb_cutoff::Float64 = 1.0e6
    k_turb_floor::Float64 = 1.0e-3
end

"""
Magma ocean multi-component volatile partitioning and degassing configuration.

Configures equilibrium and dynamic degassing of H, C, N, S volatiles between silicate melt
and overlying atmosphere across magma ocean differentiation and melt crystallization.

$(FIELDS)
"""
struct MagmaOceanDegassingConfig
    active::Bool
    mode::Symbol
    F_melt_threshold::Float64
    degas_depth_fraction::Float64
    redox_coupled::Bool
    efficiency::Float64
    water_As::Float64
    nitrogen_law::Symbol

    function MagmaOceanDegassingConfig(
        active::Bool,
        mode::Symbol,
        F_melt_threshold::Real,
        degas_depth_fraction::Real,
        redox_coupled::Bool,
        efficiency::Real,
        water_As::Real=0.40;
        nitrogen_law::Symbol=:dasgupta2022,
    )
        (mode === :equilibrium || mode === :dynamic_flux) ||
            throw(ArgumentError("mode must be :equilibrium or :dynamic_flux, got '$mode'"))
        (nitrogen_law === :dasgupta2022 || nitrogen_law === :libourel2003) || throw(
            ArgumentError(
                "nitrogen_law must be :dasgupta2022 or :libourel2003, got '$nitrogen_law'",
            ),
        )
        (0.0 <= F_melt_threshold <= 1.0) ||
            throw(DomainError(F_melt_threshold, "F_melt_threshold must be in [0, 1]"))
        (0.0 <= degas_depth_fraction <= 1.0) || throw(
            DomainError(degas_depth_fraction, "degas_depth_fraction must be in [0, 1]")
        )
        (0.0 < efficiency <= 1.0) ||
            throw(DomainError(efficiency, "efficiency must be in (0, 1]"))
        (water_As > 0.0 && isfinite(water_As)) ||
            throw(DomainError(water_As, "water_As must be > 0 and finite"))
        return new(
            active,
            mode,
            Float64(F_melt_threshold),
            Float64(degas_depth_fraction),
            redox_coupled,
            Float64(efficiency),
            Float64(water_As),
            nitrogen_law,
        )
    end
end

function MagmaOceanDegassingConfig(;
    active::Bool=false,
    mode::Symbol=:dynamic_flux,
    F_melt_threshold::Real=0.40,
    degas_depth_fraction::Real=0.90,
    redox_coupled::Bool=true,
    efficiency::Real=1.0,
    water_As::Real=0.40,
    nitrogen_law::Symbol=:dasgupta2022,
    kwargs...,
)
    if haskey(kwargs, :crystallization_degassing)
        throw(
            ArgumentError(
                "crystallization_degassing has been removed; saturation is evaluated in the melt frame",
            ),
        )
    elseif !isempty(kwargs)
        throw(ArgumentError("Unknown keyword arguments: $(keys(kwargs))"))
    end
    return MagmaOceanDegassingConfig(
        active,
        mode,
        Float64(F_melt_threshold),
        Float64(degas_depth_fraction),
        redox_coupled,
        Float64(efficiency),
        Float64(water_As);
        nitrogen_law=nitrogen_law,
    )
end

"""
Two-phase buoyant silicate melt segregation and magma migration parameters.

Configures Darcy percolation of buoyant silicate melt through a compacting solid
matrix and Stokes crystal settling through magma mush/ocean regimes, including
CFL-limited subcycling, potential energy dissipation, and subsolidus freezing.

$(FIELDS)
"""
Base.@kwdef struct MagmaTransportConfig
    active::Bool = false
    k_melt_ref::Float64 = 1.0e-11
    perm_exponent::Float64 = 3.0
    phi0::Float64 = 0.10
    phi_residual::Float64 = 0.01
    phi_crit::Float64 = 0.40
    phi_pack::Float64 = 1.0
    eta_melt::Float64 = 10.0
    r_grain::Float64 = 1.0e-3
    hindered_exponent::Float64 = 2.0
    F_perc_end::Float64 = 0.35
    F_settle_start::Float64 = 0.45
    cfl_melt::Float64 = 0.5
    max_subcycles::Int = 2000
    segregation_heating::Bool = true
    latent_crystallization::Bool = true
    exsolution_active::Bool = true
    track_depletion::Bool = true
    compaction_active::Bool = false
    bulk_viscosity_ratio::Float64 = 1.0
    min_bulk_porosity::Float64 = 0.005
    compaction_length_min::Float64 = 100.0
    compaction_length_max::Float64 = 50000.0
    ponding_active::Bool = false
    eruption_active::Bool = false
    tensile_strength::Float64 = 1.0e7
    sensible_heat_transport::Bool = false
    cp_melt::Float64 = 1200.0
    sill_cooling_active::Bool = false
    crystallization_timescale::Float64 = 1.0e6
    eta_solid_floor::Float64 = 1.0e-3

    function MagmaTransportConfig(
        active::Bool,
        k_melt_ref::Real,
        perm_exponent::Real,
        phi0::Real,
        phi_residual::Real,
        phi_crit::Real,
        phi_pack::Real,
        eta_melt::Real,
        r_grain::Real,
        hindered_exponent::Real,
        F_perc_end::Real,
        F_settle_start::Real,
        cfl_melt::Real,
        max_subcycles::Integer,
        segregation_heating::Bool,
        latent_crystallization::Bool,
        exsolution_active::Bool,
        track_depletion::Bool,
        compaction_active::Bool,
        bulk_viscosity_ratio::Real,
        min_bulk_porosity::Real,
        compaction_length_min::Real,
        compaction_length_max::Real,
        ponding_active::Bool,
        eruption_active::Bool,
        tensile_strength::Real,
        sensible_heat_transport::Bool,
        cp_melt::Real,
        sill_cooling_active::Bool,
        crystallization_timescale::Real,
        eta_solid_floor::Real,
    )
        (eta_solid_floor > 0.0) ||
            throw(DomainError(eta_solid_floor, "eta_solid_floor must be > 0"))
        new(
            active,
            Float64(k_melt_ref),
            Float64(perm_exponent),
            Float64(phi0),
            Float64(phi_residual),
            Float64(phi_crit),
            Float64(phi_pack),
            Float64(eta_melt),
            Float64(r_grain),
            Float64(hindered_exponent),
            Float64(F_perc_end),
            Float64(F_settle_start),
            Float64(cfl_melt),
            Int(max_subcycles),
            segregation_heating,
            latent_crystallization,
            exsolution_active,
            track_depletion,
            compaction_active,
            Float64(bulk_viscosity_ratio),
            Float64(min_bulk_porosity),
            Float64(compaction_length_min),
            Float64(compaction_length_max),
            ponding_active,
            eruption_active,
            Float64(tensile_strength),
            sensible_heat_transport,
            Float64(cp_melt),
            sill_cooling_active,
            Float64(crystallization_timescale),
            Float64(eta_solid_floor),
        )
    end
end

"""
Planetesimal surface volatile degassing and venting parameters.

$(FIELDS)
"""
Base.@kwdef struct VentingConfig
    active::Bool = false
    mode::Symbol = :darcy_sink
    species::Symbol = :H2O
    k_vent::Float64 = 1.0e-11
    conductance_factor::Float64 = 1.0
    L_sublimation::Float64 = 2.83e6
    latent_cooling::Bool = true
    ice_sealing::Bool = false
    t_freeze::Float64 = 273.15
    dt_seal::Float64 = 10.0
    k_seal_min_ratio::Float64 = 1.0e-6
end

"""
Multi-species volatile solubility and organic devolatilization parameters.

Configures thermodynamic speciation and multi-species volatile solubility routines
in `Erebus.Physics`. Couples marker volatile exsolution to 10-species atmospheric accumulation and kinetic escape.

$(FIELDS)
"""
Base.@kwdef struct VolatilesConfig
    active::Bool = false
    speciation_active::Bool = false
    fO2_delta_IW::Float64 = -1.0
    water_solubility_coeff::Float64 = 0.40
    water_law::Symbol = :burnham_dixon
    nitrogen_law::Symbol = :dasgupta2022
    nitrogen_henry_coeff::Float64 = 0.0603
    nitrogen_nitride_capacity::Float64 = 6.65e-7
    initial_water_wtpct::Float64 = 1.0
    initial_carbon_ppm::Float64 = 500.0
    initial_nitrogen_ppm::Float64 = 50.0
    initial_sulfur_ppm::Float64 = 1000.0

    # Carbon solubility parameters
    carbon_active::Bool = false
    co_law::Symbol = :armstrong2015
    ch4_law::Symbol = :ardia2013
    co2_law::Symbol = :dixon1995
    graphite_saturation::Bool = true

    # Sulfur solubility parameters
    sulfur_active::Bool = false
    sulfide_law::Symbol = :boulliung2023
    sulfide_melt::Symbol = :basalt
    include_sulfate::Bool = false
    scss_active::Bool = true
    scss_law::Symbol = :smythe2017
end

"""
Thermodynamic volatile retention floor in nominally anhydrous minerals (NAMs) and refractory phases,
and coupling of hydrothermal surface venting to dissolved volatile depletion.

$(FIELDS)
"""
Base.@kwdef struct RetentionConfig
    active::Bool = false
    h2o_retention_ppm::Float64 = 50.0
    carbon_retention_ppm::Float64 = 50.0
    nitrogen_retention_ppm::Float64 = 5.0
    sulfur_retention_ppm::Float64 = 100.0
    T_solidus_ref::Float64 = 1400.0
    dT_retention::Float64 = 200.0
    retention_law::Symbol = :nams_exponential
    venting_drainage_active::Bool = true
    chi_vent::Float64 = 1.0
end

"""
Planetesimal redox state and electron budget configuration (Evans 2012).

Tracks extensive redox budget RB [mol e-] and dynamically buffers oxygen
fugacity relative to iron-wustite (IW) across planetary differentiation and venting.

$(FIELDS)
"""
Base.@kwdef struct RedoxConfig
    active::Bool = false
    reference::Symbol = :mantle
    serpentinization_redox::Bool = true
    segregation_redox::Bool = true
    deltaIW_min::Float64 = -6.0
    deltaIW_max::Float64 = 6.0
    initial_x_ferric::Float64 = 0.05
    pyrolysis_redox::Bool = true
    graphite_buffer_active::Bool = true
    w_graphite_threshold::Float64 = 1.0e-6

    function RedoxConfig(
        active::Bool,
        reference::Symbol,
        serpentinization_redox::Bool,
        segregation_redox::Bool,
        deltaIW_min::Real,
        deltaIW_max::Real,
        initial_x_ferric::Real,
        pyrolysis_redox::Bool=true,
        graphite_buffer_active::Bool=true,
        w_graphite_threshold::Real=1.0e-6,
    )
        (reference === :mantle || reference === :crust) ||
            throw(ArgumentError("reference must be :mantle or :crust, got '$reference'"))
        deltaIW_min <= deltaIW_max || throw(
            ArgumentError(
                "deltaIW_min ($deltaIW_min) must be <= deltaIW_max ($deltaIW_max)"
            ),
        )
        (0.0 <= initial_x_ferric <= 1.0) ||
            throw(DomainError(initial_x_ferric, "initial_x_ferric must be in [0, 1]"))
        (0.0 <= w_graphite_threshold <= 1.0) || throw(
            DomainError(w_graphite_threshold, "w_graphite_threshold must be in [0, 1]")
        )
        return new(
            active,
            reference,
            serpentinization_redox,
            segregation_redox,
            Float64(deltaIW_min),
            Float64(deltaIW_max),
            Float64(initial_x_ferric),
            pyrolysis_redox,
            graphite_buffer_active,
            Float64(w_graphite_threshold),
        )
    end
end

"""
Refractory carbon, nitrogen, sulfur, and phosphorus component configuration.

Grounds refractory element fractions and thermal breakdown thresholds across planetesimal
differentiation and accretion following:
- Carbon (f_refr_C): Bergin et al. (2026)
- Nitrogen (f_refr_N): Alexander et al. (2012)
- Sulfur (f_refr_S): Kama et al. (2019)
- Phosphorus (f_refr_P): Pasek (2008)
- Hydrogen (f_refr_H): Alexander et al. (2012), Hirschmann et al. (2006)

$(FIELDS)
"""
Base.@kwdef struct RefractoryConfig
    active::Bool = false
    f_refr_C::Float64 = 0.60
    f_refr_N::Float64 = 0.10
    f_refr_S::Float64 = 0.89
    f_refr_P::Float64 = 0.98
    f_refr_H::Float64 = 0.05
    T_pyrolysis_C::Float64 = 600.0
    T_dehydrate_H::Float64 = 750.0
    kinetics_active::Bool = false
    A_C::Float64 = 1.0e14
    Ea_C::Float64 = 2.0e5
    A_N::Float64 = 1.0e14
    Ea_N::Float64 = 2.0e5
    A_H::Float64 = 1.0e14
    Ea_H::Float64 = 1.8e5
    dh_pyro_C::Float64 = 5.0e5
    dh_pyro_N::Float64 = 5.0e5
    dh_pyro_H::Float64 = 5.0e5
    T_pyro_min::Float64 = 300.0

    function RefractoryConfig(
        active::Bool,
        f_refr_C::Real,
        f_refr_N::Real,
        f_refr_S::Real,
        f_refr_P::Real,
        f_refr_H::Real,
        T_pyrolysis_C::Real,
        T_dehydrate_H::Real,
        kinetics_active::Bool,
        A_C::Real,
        Ea_C::Real,
        A_N::Real,
        Ea_N::Real,
        A_H::Real,
        Ea_H::Real,
        dh_pyro_C::Real,
        dh_pyro_N::Real,
        dh_pyro_H::Real,
        T_pyro_min::Real,
    )
        (0.0 <= f_refr_C <= 1.0) ||
            throw(DomainError(f_refr_C, "f_refr_C must be in [0, 1]"))
        (0.0 <= f_refr_N <= 1.0) ||
            throw(DomainError(f_refr_N, "f_refr_N must be in [0, 1]"))
        (0.0 <= f_refr_S <= 1.0) ||
            throw(DomainError(f_refr_S, "f_refr_S must be in [0, 1]"))
        (0.0 <= f_refr_P <= 1.0) ||
            throw(DomainError(f_refr_P, "f_refr_P must be in [0, 1]"))
        (0.0 <= f_refr_H <= 1.0) ||
            throw(DomainError(f_refr_H, "f_refr_H must be in [0, 1]"))
        T_pyrolysis_C >= 0.0 ||
            throw(DomainError(T_pyrolysis_C, "T_pyrolysis_C must be >= 0"))
        T_dehydrate_H >= 0.0 ||
            throw(DomainError(T_dehydrate_H, "T_dehydrate_H must be >= 0"))
        T_pyro_min >= 0.0 || throw(DomainError(T_pyro_min, "T_pyro_min must be >= 0"))
        if kinetics_active
            A_C > 0.0 || throw(DomainError(A_C, "A_C must be positive"))
            Ea_C > 0.0 || throw(DomainError(Ea_C, "Ea_C must be positive"))
            A_N > 0.0 || throw(DomainError(A_N, "A_N must be positive"))
            Ea_N > 0.0 || throw(DomainError(Ea_N, "Ea_N must be positive"))
            A_H > 0.0 || throw(DomainError(A_H, "A_H must be positive"))
            Ea_H > 0.0 || throw(DomainError(Ea_H, "Ea_H must be positive"))
            dh_pyro_C >= 0.0 ||
                throw(DomainError(dh_pyro_C, "dh_pyro_C must be non-negative"))
            dh_pyro_N >= 0.0 ||
                throw(DomainError(dh_pyro_N, "dh_pyro_N must be non-negative"))
            dh_pyro_H >= 0.0 ||
                throw(DomainError(dh_pyro_H, "dh_pyro_H must be non-negative"))
        end
        return new(
            active,
            Float64(f_refr_C),
            Float64(f_refr_N),
            Float64(f_refr_S),
            Float64(f_refr_P),
            Float64(f_refr_H),
            Float64(T_pyrolysis_C),
            Float64(T_dehydrate_H),
            kinetics_active,
            Float64(A_C),
            Float64(Ea_C),
            Float64(A_N),
            Float64(Ea_N),
            Float64(A_H),
            Float64(Ea_H),
            Float64(dh_pyro_C),
            Float64(dh_pyro_N),
            Float64(dh_pyro_H),
            Float64(T_pyro_min),
        )
    end
end

"""
Multi-species volatile ice and pore fluid mixture configuration.

Parameterizes multi-snowline disk condensation and composition-dependent
freezing point depression in the H-C-N-S-P-O volatile system.

$(FIELDS)
"""
Base.@kwdef struct VolatileMixtureConfig
    active::Bool = false
    X_ice_H2O::Float64 = 0.85
    X_ice_CO2::Float64 = 0.08
    X_ice_CO::Float64 = 0.02
    X_ice_CH4::Float64 = 0.01
    X_ice_NH3::Float64 = 0.03
    X_ice_N2::Float64 = 0.005
    X_ice_H2S::Float64 = 0.005
    X_ice_PH3::Float64 = 0.0
    T_eutectic_ammonia::Float64 = 176.0
    lambda_nh3_depression::Float64 = (273.15 - 176.0) / 0.33
    lambda_solute_depression::Float64 = 50.0
    T_freeze_floor::Float64 = 176.0
    T_cond_H2O::Float64 = 160.0
    T_cond_NH3::Float64 = 135.0
    T_cond_CO2::Float64 = 75.0
    T_cond_H2S::Float64 = 75.0
    T_cond_CH4::Float64 = 45.0
    T_cond_CO::Float64 = 25.0
    T_cond_N2::Float64 = 18.0
    T_cond_PH3::Float64 = 40.0
    alpha_P::Float64 = 0.0
    P_ref::Float64 = 1.0

    function VolatileMixtureConfig(
        active::Bool,
        X_ice_H2O::Real,
        X_ice_CO2::Real,
        X_ice_CO::Real,
        X_ice_CH4::Real,
        X_ice_NH3::Real,
        X_ice_N2::Real,
        X_ice_H2S::Real,
        X_ice_PH3::Real,
        T_eutectic_ammonia::Real,
        lambda_nh3_depression::Real,
        lambda_solute_depression::Real,
        T_freeze_floor::Real,
        T_cond_H2O::Real,
        T_cond_NH3::Real,
        T_cond_CO2::Real,
        T_cond_H2S::Real,
        T_cond_CH4::Real,
        T_cond_CO::Real,
        T_cond_N2::Real,
        T_cond_PH3::Real,
        alpha_P::Real,
        P_ref::Real,
    )
        for (name, val) in [
            ("X_ice_H2O", X_ice_H2O),
            ("X_ice_CO2", X_ice_CO2),
            ("X_ice_CO", X_ice_CO),
            ("X_ice_CH4", X_ice_CH4),
            ("X_ice_NH3", X_ice_NH3),
            ("X_ice_N2", X_ice_N2),
            ("X_ice_H2S", X_ice_H2S),
            ("X_ice_PH3", X_ice_PH3),
        ]
            (0.0 <= val <= 1.0) || throw(DomainError(val, "$name must be in [0, 1]"))
        end
        T_eutectic_ammonia >= 0.0 ||
            throw(DomainError(T_eutectic_ammonia, "T_eutectic_ammonia must be >= 0"))
        T_freeze_floor >= 0.0 ||
            throw(DomainError(T_freeze_floor, "T_freeze_floor must be >= 0"))
        alpha_P >= 0.0 || throw(DomainError(alpha_P, "alpha_P must be >= 0"))
        P_ref > 0.0 || throw(DomainError(P_ref, "P_ref must be > 0"))
        for (name, val) in [
            ("T_cond_H2O", T_cond_H2O),
            ("T_cond_NH3", T_cond_NH3),
            ("T_cond_CO2", T_cond_CO2),
            ("T_cond_H2S", T_cond_H2S),
            ("T_cond_CH4", T_cond_CH4),
            ("T_cond_CO", T_cond_CO),
            ("T_cond_N2", T_cond_N2),
            ("T_cond_PH3", T_cond_PH3),
        ]
            val >= 0.0 || throw(DomainError(val, "$name must be >= 0"))
        end
        if !(
            T_cond_H2O >= T_cond_NH3 &&
            T_cond_NH3 >= T_cond_CO2 &&
            T_cond_NH3 >= T_cond_H2S &&
            T_cond_CO2 >= T_cond_CH4 &&
            T_cond_H2S >= T_cond_CH4 &&
            T_cond_CH4 >= T_cond_PH3 &&
            T_cond_PH3 >= T_cond_CO &&
            T_cond_CO >= T_cond_N2
        )
            throw(
                ArgumentError(
                    "Unphysical snowline ordering: condensation temperatures must satisfy T_cond_H2O >= T_cond_NH3 >= max(T_cond_CO2, T_cond_H2S) >= min(T_cond_CO2, T_cond_H2S) >= T_cond_CH4 >= T_cond_PH3 >= T_cond_CO >= T_cond_N2",
                ),
            )
        end
        return new(
            active,
            Float64(X_ice_H2O),
            Float64(X_ice_CO2),
            Float64(X_ice_CO),
            Float64(X_ice_CH4),
            Float64(X_ice_NH3),
            Float64(X_ice_N2),
            Float64(X_ice_H2S),
            Float64(X_ice_PH3),
            Float64(T_eutectic_ammonia),
            Float64(lambda_nh3_depression),
            Float64(lambda_solute_depression),
            Float64(T_freeze_floor),
            Float64(T_cond_H2O),
            Float64(T_cond_NH3),
            Float64(T_cond_CO2),
            Float64(T_cond_H2S),
            Float64(T_cond_CH4),
            Float64(T_cond_CO),
            Float64(T_cond_N2),
            Float64(T_cond_PH3),
            Float64(alpha_P),
            Float64(P_ref),
        )
    end
end

"""
Coupled 1D atmosphere, Guillot semi-grey radiation, disk envelope capture, and hydrodynamic escape parameters.

$(FIELDS)
"""
Base.@kwdef struct AtmosphereConfig
    active::Bool = false
    mode::Symbol = :guillot
    kappa_ir_default::Float64 = 1.0e-2
    opacities::Dict{Symbol,Float64} = Dict(
        :H2O => 1.0e-2,
        :CO2 => 1.0e-3,
        :CH4 => 2.0e-3,
        :CO => 1.0e-4,
        :N2 => 1.0e-5,
        :H2 => 1.0e-5,
        :NH3 => 5.0e-3,
        :H2S => 1.0e-3,
        :SO2 => 2.0e-3,
    )
    albedo::Float64 = 0.20
    gamma_guillot::Float64 = 0.10
    T_skin_floor::Float64 = 50.0
    f_rec::Float64 = 0.10
    tau_boil::Float64 = 1.0e4 * SECONDS_PER_YEAR
    crossover_active::Bool = true
end

"""
Atmospheric Jeans kinetic escape, XUV photoevaporation, and volatile mass loss parameters.

$(FIELDS)
"""
Base.@kwdef struct EscapeConfig
    active::Bool = false
    M_planet::Float64 = 1.309e18
    R_planet::Float64 = 50_000.0
    T_exobase::Float64 = 200.0
    R_exobase::Float64 = 50_000.0
    species::Symbol = :H2O
    multi_species::Bool = false
    species_list::Vector{Symbol} = [:H2O, :H2, :CO, :CO2, :CH4, :N2, :NH3, :H2S, :S2, :SO2]
    gamma::Float64 = 1.4
    hydrodynamic::Bool = true
    xuv_driven::Bool = false
    epsilon_xuv::Float64 = 0.15
    F_xuv_1au_sat::Float64 = 1.361
    t_sat_yr::Float64 = 1.0e8
    beta_xuv::Float64 = 1.23
    r_xuv_ratio::Float64 = 1.0
    tidal_correction::Bool = true

    function EscapeConfig(
        active,
        M_planet,
        R_planet,
        T_exobase,
        R_exobase,
        species,
        multi_species,
        species_list,
        gamma,
        hydrodynamic,
        xuv_driven,
        epsilon_xuv,
        F_xuv_1au_sat,
        t_sat_yr,
        beta_xuv,
        r_xuv_ratio,
        tidal_correction,
    )
        if epsilon_xuv <= 0.0 || !isfinite(epsilon_xuv)
            throw(DomainError(epsilon_xuv, "epsilon_xuv must be > 0 and finite"))
        end
        if F_xuv_1au_sat < 0.0 || !isfinite(F_xuv_1au_sat)
            throw(DomainError(F_xuv_1au_sat, "F_xuv_1au_sat must be >= 0 and finite"))
        end
        if t_sat_yr <= 0.0 || !isfinite(t_sat_yr)
            throw(DomainError(t_sat_yr, "t_sat_yr must be > 0 and finite"))
        end
        if beta_xuv < 0.0 || !isfinite(beta_xuv)
            throw(DomainError(beta_xuv, "beta_xuv must be >= 0 and finite"))
        end
        if r_xuv_ratio < 1.0 || !isfinite(r_xuv_ratio)
            throw(DomainError(r_xuv_ratio, "r_xuv_ratio must be >= 1.0 and finite"))
        end
        return new(
            active,
            Float64(M_planet),
            Float64(R_planet),
            Float64(T_exobase),
            Float64(R_exobase),
            Symbol(species),
            multi_species,
            Vector{Symbol}(species_list),
            Float64(gamma),
            hydrodynamic,
            xuv_driven,
            Float64(epsilon_xuv),
            Float64(F_xuv_1au_sat),
            Float64(t_sat_yr),
            Float64(beta_xuv),
            Float64(r_xuv_ratio),
            tidal_correction,
        )
    end
end

"""
Iron core formation by metal percolation and gravitational settling parameters.

$(FIELDS)
"""
Base.@kwdef struct CoreFormationConfig
    percolation_active::Bool = false
    settling_active::Bool = false
    sulfur_fraction::Float64 = 0.31
    metal_density_mode::Symbol = :sanloup2000
    rho_metal::Float64 = 5450.0
    rho_metal_solid::Float64 = 5700.0
    L_metal::Float64 = 2.7e5
    eta_metal::Float64 = 1.0e-2
    k_metal::Float64 = 30.0
    rhocp_metal::Float64 = 4.0e6
    Xfe_bulk::Float64 = NaN
    phi_pack::Float64 = 0.65
    T_eutectic::Float64 = 1213.0
    dT_metal::Float64 = 50.0
    k_metal_ref::Float64 = 1.0e-9
    perm_exponent::Float64 = 3.0
    phi_crit_perc::Float64 = 0.05
    phi_residual::Float64 = 0.02
    phi0::Float64 = 0.1
    droplet_size_mode::Symbol = :capillary_mean
    droplet_diameter_fixed::Float64 = 5.0e-3
    droplet_radius_min::Float64 = 1.0e-4
    droplet_radius_max::Float64 = 5.0e-2
    settling_drhog_floor::Float64 = 1.0e-8
    g_acc_floor_settling::Float64 = 1.0e-5
    v_rel_floor::Float64 = 1.0e-6
    sigma_metal_silicate::Float64 = 1.0
    We_crit::Float64 = 10.0
    hindered_exponent::Float64 = 4.5
    hadamard_rybczynski::Bool = false
    F_settle_start::Float64 = 0.40
    F_perc_end::Float64 = 0.50
    segregation_heating::Bool = true
    cfl_settling::Float64 = 0.5
    max_subcycles::Int = 2000

    function CoreFormationConfig(
        percolation_active::Bool,
        settling_active::Bool,
        sulfur_fraction::Real,
        metal_density_mode::Symbol,
        rho_metal::Real,
        rho_metal_solid::Real,
        L_metal::Real,
        eta_metal::Real,
        k_metal::Real,
        rhocp_metal::Real,
        Xfe_bulk::Real,
        phi_pack::Real,
        T_eutectic::Real,
        dT_metal::Real,
        k_metal_ref::Real,
        perm_exponent::Real,
        phi_crit_perc::Real,
        phi_residual::Real,
        phi0::Real,
        droplet_size_mode::Symbol,
        droplet_diameter_fixed::Real,
        droplet_radius_min::Real,
        droplet_radius_max::Real,
        settling_drhog_floor::Real,
        g_acc_floor_settling::Real,
        v_rel_floor::Real,
        sigma_metal_silicate::Real,
        We_crit::Real,
        hindered_exponent::Real,
        hadamard_rybczynski::Bool,
        F_settle_start::Real,
        F_perc_end::Real,
        segregation_heating::Bool,
        cfl_settling::Real,
        max_subcycles::Integer,
    )
        (droplet_radius_min > 0.0) ||
            throw(DomainError(droplet_radius_min, "droplet_radius_min must be > 0"))
        (droplet_radius_max > droplet_radius_min) || throw(
            DomainError(
                droplet_radius_max, "droplet_radius_max must be > droplet_radius_min"
            ),
        )
        (settling_drhog_floor > 0.0) ||
            throw(DomainError(settling_drhog_floor, "settling_drhog_floor must be > 0"))
        (g_acc_floor_settling > 0.0) ||
            throw(DomainError(g_acc_floor_settling, "g_acc_floor_settling must be > 0"))
        (v_rel_floor > 0.0) || throw(DomainError(v_rel_floor, "v_rel_floor must be > 0"))
        new(
            percolation_active,
            settling_active,
            Float64(sulfur_fraction),
            metal_density_mode,
            Float64(rho_metal),
            Float64(rho_metal_solid),
            Float64(L_metal),
            Float64(eta_metal),
            Float64(k_metal),
            Float64(rhocp_metal),
            Float64(Xfe_bulk),
            Float64(phi_pack),
            Float64(T_eutectic),
            Float64(dT_metal),
            Float64(k_metal_ref),
            Float64(perm_exponent),
            Float64(phi_crit_perc),
            Float64(phi_residual),
            Float64(phi0),
            droplet_size_mode,
            Float64(droplet_diameter_fixed),
            Float64(droplet_radius_min),
            Float64(droplet_radius_max),
            Float64(settling_drhog_floor),
            Float64(g_acc_floor_settling),
            Float64(v_rel_floor),
            Float64(sigma_metal_silicate),
            Float64(We_crit),
            Float64(hindered_exponent),
            hadamard_rybczynski,
            Float64(F_settle_start),
            Float64(F_perc_end),
            segregation_heating,
            Float64(cfl_settling),
            Int(max_subcycles),
        )
    end
end

"""
Iron, FeS and FeO of the start rock in wt% of its dry mass, without water and pores.

`NaN` stands for a value that is not given. A rock with metal takes this mix when
`coreformation.Xfe_bulk` is not given ([`has_rock_mix`](@ref)), and without any value it holds
12 wt% iron, 8 wt% FeS and 7 wt% FeO.

$(FIELDS)
"""
Base.@kwdef struct RockMixConfig
    "free iron [wt% of the dry rock]"
    w_metal_iron::Float64 = NaN
    "FeS [wt% of the dry rock]"
    w_metal_sulfide::Float64 = NaN
    "FeO in the silicate [wt% of the dry rock]; not given: 13 wt% less half the free iron, 0 above 26 wt% iron"
    w_silicate_FeO::Float64 = NaN
end

"""
Metal-silicate volatile partitioning and core segregation transport parameters.

Configures thermodynamic exchange of H, C, N, and S between molten metallic iron
and silicate melt during core formation, including donor-cell advective transport
of metal-hosted volatiles and dynamic liquid metal density coupling.

$(FIELDS)
"""
Base.@kwdef struct MetalPartitionConfig
    active::Bool = false
    model_carbon::Symbol = :li2016
    model_nitrogen::Symbol = :shi2022
    model_hydrogen::Symbol = :tagawa2021
    model_sulfur::Symbol = :boujibar2014
    D_H_const::Float64 = 0.5
    D_C_const::Float64 = 500.0
    D_N_const::Float64 = 20.0
    D_S_const::Float64 = 200.0
    silicate_nbot::Float64 = 2.2
    alloy_ni_wt::Float64 = 0.05
    non_henrian_carbon::Bool = false
    dynamic_saturation_caps::Bool = true
    equilibration_rate::Float64 = 1.0
    dynamic_sulfur_density::Bool = true
    D_min::Float64 = 1.0e-4
    D_max::Float64 = 1.0e5
    initial_metal_h_ppm::Float64 = 0.0
    initial_metal_c_ppm::Float64 = 0.0
    initial_metal_n_ppm::Float64 = 0.0
    initial_metal_s_ppm::Float64 = 0.0
    core_radius_fraction::Float64 = 0.5
    phi_core_threshold::Float64 = 0.40
end

"""
Normative accessory mineral tracking and meteorite diagnostic parameters.

Configures sub-eutectic stoichiometric allocation of S, P, C, and N into solid
accessory phases (troilite FeS, schreibersite (Fe,Ni)3P, cohenite (Fe,Ni)3C,
graphite C, nitrides Fe4N/CrN/TiN) and residual metallic matrix, as well as
thermal dissolution across the eutectic transition (T_eutectic ≈ 1213 K).

$(FIELDS)
"""
Base.@kwdef struct PhaseTrackingConfig
    active::Bool = false
    T_eutectic::Float64 = 1213.0
    dT_transition::Float64 = 50.0
    bulk_P_ppm::Float64 = 1000.0
    schreibersite_ni_frac::Float64 = 0.25
    cohenite_carbide_max::Float64 = 0.0667
    nitride_mode::Symbol = :roaldite
    track_regional_modes::Bool = true
    r_core_norm::Float64 = 0.5
    r_mantle_norm::Float64 = 0.85
end

"""
Hydrothermal subgrid convection parameterization configuration.

Configures porous Rayleigh-Darcy convection, free-fluid Rayleigh convection,
cubic smoothstep porosity transition blending, cell-Péclet resolution weighting,
and Picard relaxation damping.

$(FIELDS)
"""
Base.@kwdef struct HydrothermalConfig
    active::Bool = false
    phi_start::Float64 = 0.30
    phi_end::Float64 = 0.70
    Ra_m_crit::Float64 = 4.0 * pi^2
    Ra_crit::Float64 = 1100.0
    c_porous::Float64 = 1.0
    c_free::Float64 = 0.088
    H_layer::Float64 = 10000.0
    dT_min::Float64 = 5.0
    k_floor::Float64 = 1.0e-3
    k_cutoff::Float64 = 1.0e6
    picard_damping::Float64 = 0.5
    resolution_weighting::Bool = true
    Pe_crit::Float64 = 2.0
    T_surface_ref::Float64 = 273.15
    gravity::Float64 = 0.5
    cp_fluid::Float64 = 4184.0
    alpha_fluid::Float64 = 2.0e-4
    k_fluid_ref::Float64 = 0.6
    rho_fluid_ref::Float64 = 1000.0
    mu_fluid_ref::Float64 = 1.0e-3
    kphi_ref::Float64 = 1.0e-13
    dynamic_gravity::Bool = true
    dynamic_layer_depth::Bool = true
    dynamic_peclet::Bool = true
    H_layer_min::Float64 = 100.0
end

"""
Planetesimal accretion engine configuration.

Configures Bondi and Hill pebble accretion rates, Safronov gravitational focusing,
runaway and oligarchic growth regimes, 3D-to-2D spherical geometric mapping,
impact heating, dynamic sticky-air to rock marker conversion, volatile inheritance
from protoplanetary disk snowline evolution, and 26Al radiogenic clock inheritance.

$(FIELDS)
"""
Base.@kwdef struct AccretionConfig
    active::Bool = false
    mode::Symbol = :pebble_hill
    M_initial::Float64 = 1.0e17
    R_initial::Float64 = 20000.0
    rho_bulk::Float64 = 3000.0
    M_target::Float64 = 1.0e20
    R_target::Float64 = 50000.0
    t_start_myr::Float64 = 0.0
    t_duration_myr::Float64 = 2.0
    dM_dt_constant::Float64 = 1.5e6
    dR_dt_constant::Float64 = 5.0e-10
    tau_growth_myr::Float64 = 0.5
    h_impact::Float64 = 0.5
    v_inf::Float64 = 0.0
    cp_rock::Float64 = 1000.0
    phi_accreted::Float64 = 0.35
    Xfe_bulk_accreted::Float64 = NaN
    w_metal_iron_accreted::Float64 = NaN
    w_metal_sulfide_accreted::Float64 = NaN
    w_silicate_FeO_accreted::Float64 = NaN
    snowline_coupling::Bool = true
    T_snowline_cond::Float64 = 160.0
    XWsolid_wet::Float64 = 0.40
    XWsolid_dry::Float64 = 0.0
    XH2O_wet_wtpct::Float64 = 10.0
    XH2O_dry_wtpct::Float64 = 0.1
    XC_accreted_ppm::Float64 = 1000.0
    XN_accreted_ppm::Float64 = 100.0
    XS_accreted_ppm::Float64 = 10000.0
    Sigma_peb_0::Float64 = 50.0
    p_peb::Float64 = 1.0
    stokes_number::Float64 = 0.05
    alpha_turbulence::Float64 = 1.0e-3
    c_hill::Float64 = 1.0
    c_bondi::Float64 = 1.0
    Sigma_pl_0::Float64 = 100.0
    v_disp_kms::Float64 = 0.1
    track_accretion_time::Bool = true
    stage1_mode::Symbol = :safronov
    stage2_mode::Symbol = :pebble_auto
    stage3_mode::Symbol = :safronov
    M_onset::Float64 = NaN
    f_onset::Float64 = 1.0
    M_iso::Float64 = NaN
    f_iso::Float64 = 0.5
    transition_smoothing::Bool = true
    transition_width::Float64 = 0.10
end

"""
Telescoping domain configuration for growth from small planetesimals to lunar mass.

$(FIELDS)
"""
Base.@kwdef struct TelescopingConfig
    active::Bool = false
    r_threshold_fraction::Float64 = 0.70
    max_telescope_levels::Int = 10
    buffer_markers_per_cell::Int = 16
end

"""
Dry rock porosity by cold pressing and hot sintering (Henke et al. 2012).

`model = :none` leaves the porosity to the poroelastic compaction and allocates nothing.
With `model = :henke2012` each rock marker carries a dry porosity that decreases by cold
pressing at every temperature and by hot sintering at `T >= T_sinter`; the rock is then
dry (`materials.XWsolidm_init = [0, 0, NaN]`). Units: `grain_radius`
in m, `T_sinter` in K, `A` in cm^3 bar^-n s^-1, `E_act` in cal/mol.

$(FIELDS)
"""
Base.@kwdef struct PorosityConfig
    model::Symbol = :none
    phi_init::Float64 = 0.75
    grain_radius::Float64 = 1.0e-6
    phi_cap::Float64 = 0.85
    T_sinter::Float64 = 700.0
    A::Float64 = 4.0e-5
    E_act::Float64 = 85000.0
    n::Float64 = 1.5
end

"""
Boiling of pore water: the pressure that sets the boiling point.

- `:off`: pore water stays liquid at every temperature.
- `:rock_pressure`: water boils at the surface pressure plus the hydrostatic pressure of the
  body with its rock, metal, ice and water.
- `:fixed_pressure`: water boils at `pressure` [Pa] in the whole body, as in rock with open
  pores.

$(FIELDS)
"""
Base.@kwdef struct BoilingConfig
    mode::Symbol = :off
    pressure::Float64 = 1.0e3
end

"""
Top-level simulation configuration struct containing all parameter groups.

$(FIELDS)
"""
Base.@kwdef struct SimulationConfig
    grid::GridConfig = GridConfig()
    geometry::GeometryConfig = GeometryConfig()
    time::TimeConfig = TimeConfig()
    solver::SolverConfig = SolverConfig()
    poroelasticity::PoroelasticConfig = PoroelasticConfig()
    thermodynamics::ThermalConfig = ThermalConfig()
    reaction::ReactionConfig = ReactionConfig()
    boiling::BoilingConfig = BoilingConfig()
    materials::MaterialConfig = MaterialConfig()
    output::OutputConfig = OutputConfig()
    disk::DiskConfig = DiskConfig()
    melting::MeltingConfig = MeltingConfig()
    venting::VentingConfig = VentingConfig()
    volatiles::VolatilesConfig = VolatilesConfig()
    retention::RetentionConfig = RetentionConfig()
    escape::EscapeConfig = EscapeConfig()
    coreformation::CoreFormationConfig = CoreFormationConfig()
    rock_mix::RockMixConfig = RockMixConfig()
    metal_partition::MetalPartitionConfig = MetalPartitionConfig()
    phase_tracking::PhaseTrackingConfig = PhaseTrackingConfig()
    hydrothermal::HydrothermalConfig = HydrothermalConfig()
    accretion::AccretionConfig = AccretionConfig()
    telescoping::TelescopingConfig = TelescopingConfig()
    porosity::PorosityConfig = PorosityConfig()
    refractory::RefractoryConfig = RefractoryConfig()
    volatile_mixture::VolatileMixtureConfig = VolatileMixtureConfig()
    atmosphere::AtmosphereConfig = AtmosphereConfig()
    magma_transport::MagmaTransportConfig = MagmaTransportConfig()
    redox::RedoxConfig = RedoxConfig()
    magma_degassing::MagmaOceanDegassingConfig = MagmaOceanDegassingConfig()
    mpi::MPIConfig = MPIConfig()
end

"""
Returns the default simulation configuration matching baseline constants.

$(SIGNATURES)
"""
function default_config(; kwargs...)::SimulationConfig
    return SimulationConfig(; kwargs...)
end

function _config_field_name(ex)
    if ex isa Symbol
        return string(ex)
    elseif Meta.isexpr(ex, :.)
        parts = Symbol[]
        curr = ex
        while Meta.isexpr(curr, :.)
            push!(
                parts, curr.args[end] isa QuoteNode ? curr.args[end].value : curr.args[end]
            )
            curr = curr.args[1]
        end
        if curr isa Symbol && curr !== :cfg
            push!(parts, curr)
        end
        return join(reverse(string.(parts)), ".")
    else
        return string(ex)
    end
end

macro check_positive(expr, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    quote
        $v = $(esc(expr))
        $v > 0.0 || throw(ArgumentError(string($lbl, " must be > 0, got ", $v)))
    end
end

macro check_nonneg(expr, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    quote
        $v = $(esc(expr))
        $v >= 0.0 || throw(ArgumentError(string($lbl, " must be >= 0, got ", $v)))
    end
end

macro check_ge(expr, bound, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    b = gensym("b")
    quote
        $v = $(esc(expr))
        $b = $(esc(bound))
        $v >= $b || throw(ArgumentError(string($lbl, " must be >= ", $b, ", got ", $v)))
    end
end

macro check_positive_finite(expr, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    quote
        $v = $(esc(expr))
        ($v > 0.0 && isfinite($v)) ||
            throw(ArgumentError(string($lbl, " must be > 0 and finite, got ", $v)))
    end
end

macro check_nonneg_finite(expr, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    quote
        $v = $(esc(expr))
        ($v >= 0.0 && isfinite($v)) ||
            throw(ArgumentError(string($lbl, " must be >= 0 and finite, got ", $v)))
    end
end

macro check_finite(expr, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    quote
        $v = $(esc(expr))
        isfinite($v) || throw(ArgumentError(string($lbl, " must be finite")))
    end
end

macro check_unit_interval(expr, label=nothing)
    lbl = label === nothing ? _config_field_name(expr) : label
    v = gensym("v")
    quote
        $v = $(esc(expr))
        (0.0 <= $v <= 1.0 && isfinite($v)) ||
            throw(ArgumentError(string($lbl, " must be in [0, 1] and finite, got ", $v)))
    end
end

"""
Validates time configuration parameters against physical bounds and constraints.
"""
function _validate_time_config(cfg::TimeConfig)
    @check_positive cfg.dt_initial "Initial dt"
    cfg.dt_longest >= cfg.dt_initial ||
        throw(ArgumentError("dt_longest must be >= dt_initial"))
    @check_ge cfg.n_steps 1
    @check_nonneg cfg.start_time
    cfg.endtime > cfg.start_time || throw(ArgumentError("endtime must be > start_time"))
    @check_ge cfg.start_step 1
    @check_finite cfg.dt_initial
    @check_finite cfg.dt_longest
    (0.0 < cfg.dtcoefdn < 1.0 && isfinite(cfg.dtcoefdn)) || throw(
        ArgumentError("time.dtcoefdn must be in (0, 1) and finite, got $(cfg.dtcoefdn)")
    )
    (1.0 <= cfg.dtcoefup <= 10.0 && isfinite(cfg.dtcoefup)) || throw(
        ArgumentError("time.dtcoefup must be in [1, 10] and finite, got $(cfg.dtcoefup)"),
    )
    @check_ge cfg.dtstep 1
    (0.0 < cfg.dxymax <= 1.0 && isfinite(cfg.dxymax)) ||
        throw(ArgumentError("time.dxymax must be in (0, 1] and finite, got $(cfg.dxymax)"))
    (0.0 < cfg.dxymax_fluid <= 1.0 && isfinite(cfg.dxymax_fluid)) || throw(
        ArgumentError(
            "time.dxymax_fluid must be in (0, 1] and finite, got $(cfg.dxymax_fluid)"
        ),
    )
    (
        isfinite(cfg.dxymax_air) &&
        (iszero(cfg.dxymax_air) || (cfg.dxymax <= cfg.dxymax_air <= 0.5))
    ) || throw(
        DomainError(
            cfg.dxymax_air,
            "time.dxymax_air must be 0.0 (matching time.dxymax) or in [time.dxymax, 0.5], got $(cfg.dxymax_air)",
        ),
    )
    @check_positive_finite cfg.DTmax
    return nothing
end

"""
Validate direct sparse solver configuration options.

# Arguments
- `cfg`: Solver configuration (`SolverConfig`).

# Returns
- `nothing`

# Throws
- `ArgumentError`: If `use_pardiso` is `true` or `direct_solver` is not an accepted symbol.
- `DomainError`: If `pardiso_nthreads < 0` or `pardiso_max_refine` lies outside `[0, 30]`.
"""
function _validate_direct_solver_fields(cfg::SolverConfig)
    cfg.use_pardiso && throw(
        ArgumentError(
            "solver.use_pardiso is unsupported; keep use_pardiso = false and set solver.direct_solver = :mkl_pardiso",
        ),
    )
    cfg.direct_solver in (:umfpack, :mkl_pardiso, :auto) || throw(
        ArgumentError(
            "solver.direct_solver must be :umfpack, :mkl_pardiso, or :auto, got :$(cfg.direct_solver)",
        ),
    )
    cfg.pardiso_nthreads >= 0 || throw(
        DomainError(
            cfg.pardiso_nthreads,
            "solver.pardiso_nthreads must be >= 0, got $(cfg.pardiso_nthreads)",
        ),
    )
    0 <= cfg.pardiso_max_refine <= 30 || throw(
        DomainError(
            cfg.pardiso_max_refine,
            "solver.pardiso_max_refine must be in 0 to 30, got $(cfg.pardiso_max_refine)",
        ),
    )
    return nothing
end

"""
Validate quiescent Stokes-Darcy skip parameters on `SolverConfig`.

$(SIGNATURES)

# Arguments
- `cfg`: Solver configuration (`SolverConfig`).

# Returns
- `nothing`

# Throws
- `DomainError`: If any `stokes_skip_*` numeric bound is violated.
"""
function _validate_stokes_skip_fields(cfg::SolverConfig)
    cfg.stokes_skip_max_interval >= 1 || throw(
        DomainError(
            cfg.stokes_skip_max_interval,
            "solver.stokes_skip_max_interval must be >= 1, got $(cfg.stokes_skip_max_interval)",
        ),
    )
    (
        0.0 < cfg.stokes_skip_max_disp_cells <= 0.5 &&
        isfinite(cfg.stokes_skip_max_disp_cells)
    ) || throw(
        DomainError(
            cfg.stokes_skip_max_disp_cells,
            "solver.stokes_skip_max_disp_cells must be in (0, 0.5] and finite, got $(cfg.stokes_skip_max_disp_cells)",
        ),
    )
    for (val, nm) in (
        (cfg.stokes_skip_max_vel_err_cells, "solver.stokes_skip_max_vel_err_cells"),
        (cfg.stokes_skip_max_ve_stress_Pa, "solver.stokes_skip_max_ve_stress_Pa"),
        (cfg.stokes_skip_max_dT_K, "solver.stokes_skip_max_dT_K"),
        (cfg.stokes_skip_max_dlog_phi, "solver.stokes_skip_max_dlog_phi"),
        (cfg.stokes_skip_max_dlog_eta, "solver.stokes_skip_max_dlog_eta"),
    )
        (isfinite(val) && val > 0.0) ||
            throw(DomainError(val, "$nm must be > 0 and finite, got $val"))
    end
    for (val, nm) in (
        (cfg.stokes_skip_max_dphi_rxn, "solver.stokes_skip_max_dphi_rxn"),
        (cfg.stokes_skip_max_v_seg, "solver.stokes_skip_max_v_seg"),
    )
        (isfinite(val) && val >= 0.0) ||
            throw(DomainError(val, "$nm must be >= 0 and finite, got $val"))
    end
    return nothing
end

"""
Validate uniform marker-per-cell initialization counts on `GridConfig`.

$(SIGNATURES)

# Arguments
- `g`: Grid configuration (`GridConfig`).

# Returns
- `nothing`

# Throws
- `DomainError`: If `markers_per_cell_x < 2` or `markers_per_cell_y < 2`.
"""
function _validate_grid_marker_lattice(g::GridConfig)
    g.markers_per_cell_x >= 2 || throw(
        DomainError(
            g.markers_per_cell_x,
            "grid.markers_per_cell_x must be >= 2, got $(g.markers_per_cell_x)",
        ),
    )
    g.markers_per_cell_y >= 2 || throw(
        DomainError(
            g.markers_per_cell_y,
            "grid.markers_per_cell_y must be >= 2, got $(g.markers_per_cell_y)",
        ),
    )
    return nothing
end

"""
Validates solver configuration parameters against convergence and stability constraints.
"""
function _validate_solver_config(
    cfg::SolverConfig, grid_Nx::Int, grid_Ny::Int, hydrofracture::Bool, venting_active::Bool
)
    cfg.seed >= 0 || throw(ArgumentError("solver.seed must be >= 0, got $(cfg.seed)"))
    @check_nonneg_finite cfg.dsubgridt
    @check_nonneg_finite cfg.dsubgrids
    @check_ge cfg.max_plastic_iterations 1
    @check_ge cfg.max_thermochemical_iterations 1
    @check_ge cfg.max_dt_reductions 1
    (cfg.plastic_cycle_window == 0 || 4 <= cfg.plastic_cycle_window <= 100) || throw(
        ArgumentError(
            "solver.plastic_cycle_window must be 0 (off) or 4 to 100, got $(cfg.plastic_cycle_window)",
        ),
    )
    0 <= cfg.anderson_depth <= 20 || throw(
        ArgumentError("solver.anderson_depth must be 0 to 20, got $(cfg.anderson_depth)"),
    )
    @check_ge cfg.plastic_stall_passes 10
    0 <= cfg.joint_spread_starts <= 50 || throw(
        ArgumentError(
            "solver.joint_spread_starts must be 0 (off) to 50, got $(cfg.joint_spread_starts)",
        ),
    )
    @check_positive cfg.etamin
    cfg.etamax >= cfg.etamin || throw(ArgumentError("etamax must be >= etamin"))
    @check_positive cfg.etaphikoef
    (0.0 < cfg.dphimax <= 1.0 && isfinite(cfg.dphimax)) || throw(
        ArgumentError("solver.dphimax must be in (0, 1] and finite, got $(cfg.dphimax)")
    )
    (0.0 < cfg.yerrmax <= 1.0e6 && isfinite(cfg.yerrmax)) || throw(
        ArgumentError("solver.yerrmax must be in (0, 1e6] and finite, got $(cfg.yerrmax)"),
    )
    (0.0 <= cfg.etawt < 1.0 && isfinite(cfg.etawt)) ||
        throw(ArgumentError("solver.etawt must be in [0, 1) and finite, got $(cfg.etawt)"))
    cfg.p2m_mode in (:tiled, :buffered) || throw(
        ArgumentError("solver.p2m_mode must be :tiled or :buffered, got :$(cfg.p2m_mode)"),
    )
    @check_ge cfg.tile_size 2
    _validate_direct_solver_fields(cfg)
    _validate_stokes_skip_fields(cfg)
    cfg.hydromech_solver in (:direct, :iterative, :matrix_free) || throw(
        ArgumentError(
            "solver.hydromech_solver must be :direct, :iterative, or :matrix_free, got :$(cfg.hydromech_solver)",
        ),
    )
    if cfg.hydromech_solver in (:iterative, :matrix_free) && !cfg.experimental
        throw(
            ArgumentError(
                "solver.hydromech_solver = :$(cfg.hydromech_solver) is experimental and not yet production-ready; set solver.experimental = true to enable",
            ),
        )
    end
    cfg.krylov_method in (:fgmres, :gmres, :bicgstab) || throw(
        ArgumentError(
            "solver.krylov_method must be :fgmres, :gmres, or :bicgstab, got :$(cfg.krylov_method)",
        ),
    )
    @check_positive_finite cfg.krylov_rtol
    @check_nonneg_finite cfg.krylov_atol
    @check_ge cfg.krylov_maxiter 1
    @check_ge cfg.krylov_restart 1
    cfg.preconditioner in (:none, :diagonal, :block_schur, :multigrid) || throw(
        ArgumentError(
            "solver.preconditioner must be :none, :diagonal, :block_schur, or :multigrid, got :$(cfg.preconditioner)",
        ),
    )
    @check_ge cfg.mg_levels 1
    @check_ge cfg.mg_pre_smooth 1
    @check_ge cfg.mg_post_smooth 1
    cfg.mg_smoother in (:damped_jacobi, :redblack_gauss_seidel) || throw(
        ArgumentError(
            "solver.mg_smoother must be :damped_jacobi or :redblack_gauss_seidel, got :$(cfg.mg_smoother)",
        ),
    )
    @check_positive_finite cfg.mg_omega
    cfg.mg_omega <= 1.0 ||
        throw(ArgumentError("solver.mg_omega must be <= 1.0, got $(cfg.mg_omega)"))
    if cfg.preconditioner == :multigrid &&
        cfg.mg_levels > 1 &&
        (isodd(grid_Nx) || isodd(grid_Ny))
        @warn "solver.preconditioner is :multigrid with mg_levels=$(cfg.mg_levels), but grid.Nx=$grid_Nx or grid.Ny=$grid_Ny is odd; geometric multigrid coarsening requires even dimensions"
    end
    if cfg.hydromech_solver == :matrix_free
        cfg.darcy_elimination || throw(
            ArgumentError(
                "solver.hydromech_solver = :matrix_free requires solver.darcy_elimination = true",
            ),
        )
        !hydrofracture || throw(
            ArgumentError(
                "solver.hydromech_solver = :matrix_free does not currently support poroelasticity.hydrofracture = true; use :direct or :iterative instead",
            ),
        )
        !venting_active || throw(
            ArgumentError(
                "solver.hydromech_solver = :matrix_free does not currently support venting.active = true; use :direct or :iterative instead",
            ),
        )
    end
    return nothing
end

"""
Check that `geometry.spherical_flow` runs only with the parts that use its face weights.

$(SIGNATURES)

# Arguments
- `cfg`: the simulation configuration

# Returns
- `nothing`

The weights enter the continuity and momentum rows, the venting surface flux and the compaction
divergence of the direct solver only.

# Raises
- `ArgumentError` if `geometry.spherical_flow = true` with `geometry.spherical_metric = false`,
  `solver.hydromech_solver != :direct` or `mpi.enable = true`.
"""
function _validate_spherical_flow(cfg::SimulationConfig)
    cfg.geometry.spherical_flow || return nothing
    cfg.geometry.spherical_metric || throw(
        ArgumentError(
            "geometry.spherical_flow = true requires geometry.spherical_metric = true"
        ),
    )
    cfg.solver.hydromech_solver == :direct || throw(
        ArgumentError(
            "geometry.spherical_flow = true requires solver.hydromech_solver = :direct, " *
            "got :$(cfg.solver.hydromech_solver) " *
            "(set geometry.spherical_flow = false for unweighted 2-D flow)",
        ),
    )
    !cfg.mpi.enable || throw(
        ArgumentError(
            "geometry.spherical_flow = true requires mpi.enable = false " *
            "(set geometry.spherical_flow = false for unweighted 2-D flow)",
        ),
    )
    return nothing
end

"""
    spherical_term_step_bound(cfg::SimulationConfig) -> Float64

Estimate of the longest step [yr] for which a swing of the surface temperature by the explicit
spherical heat term does not grow from step to step.

The term (`compute_spherical_metric_heat_source!`) takes its fluxes from the start of the
step. With the conductivity `k` of the air at the surface faces and a difference `D` between
rock and air, it moves about `pi k D dt` [J/m] from the air next to the body into the body or
back. The estimate takes the air as a disc of radius `R_b` and heat capacity `C` per volume,
without a flux through its edge. After the step the air at the body radius `R` has changed by
`D (k dt / (C R_b^2) + log(R_b / R) / 2 - 3 / 8)`. A change above `D` turns the difference
around and lets it grow. `R_b` is that of a disc with the area of a square on the short side of
the box, and at most `10 R`: one step does not spread the heat further.

# Arguments
- `cfg`: simulation configuration.

# Returns
- The step [yr] with a change of `D`, or `Inf` without `geometry.spherical_metric` or with
  `thermodynamics.surface_temperature = :fixed`, where the term uses the conductivity of
  the rock.
"""
function spherical_term_step_bound(cfg::SimulationConfig)::Float64
    cfg.geometry.spherical_metric || return Inf
    cfg.thermodynamics.surface_temperature === :fixed && return Inf
    k_air = cfg.materials.ksolidm[3]
    k_air > 0.0 || return Inf
    R = cfg.accretion.active ? cfg.accretion.R_initial : cfg.geometry.rplanet
    R_box = min(min(cfg.grid.xsize, cfg.grid.ysize) / sqrt(pi), 10.0 * R)
    near_body = max(0.0, 0.5 * log(R_box / R) - 0.375)
    capacity = minimum(cfg.materials.rhocpsolidm) * R_box^2
    return (1.0 - near_body) * capacity / (k_air * cfg.time.yearlength)
end

"""
Smallest `geometry.metric_regularization_cells` without a warning. At this value one long step can
turn a warm spot of 1 square cell next to the centre into a cold spot of about the same size.
"""
const MIN_METRIC_REGULARIZATION_CELLS = 0.25

"""
Highest `time.DTmax` [K] without a warning for a run in which the explicit spherical heat term
acts at a jump of the conductivity; the rain-out benchmark uses this value.
"""
const DTMAX_SPHERICAL_TERM_K = 20.0

"""
Warn where the explicit spherical heat term can overshoot (see `spherical_term_step_bound`).

$(SIGNATURES)

Above the step bound a swing at the surface can grow. The size of an overshoot in one step is
limited by `time.DTmax` alone, at a surface with sticky air and where a closure for soft
turbulence or hydrothermal convection raises the conductivity in a part of the body.

# Arguments
- `cfg`: simulation configuration.

# Returns
- `nothing`
"""
function _warn_spherical_term_overshoot(cfg::SimulationConfig)::Nothing
    cfg.geometry.spherical_metric || return nothing
    bound = spherical_term_step_bound(cfg)
    cells = cfg.geometry.metric_regularization_cells
    if cells < MIN_METRIC_REGULARIZATION_CELLS
        @warn "geometry.metric_regularization_cells = $(cells) is below $(MIN_METRIC_REGULARIZATION_CELLS): the explicit spherical heat term can overshoot next to the centre of the body in long steps"
    end
    if cfg.time.dt_longest > bound
        @warn "time.dt_longest = $(cfg.time.dt_longest) yr is above $(round(bound; sigdigits=3)) yr: the explicit spherical heat term can make the surface temperature swing, by up to time.DTmax = $(cfg.time.DTmax) K per step"
    end
    jump = isfinite(bound) || cfg.melting.soft_turbulence || cfg.hydrothermal.active
    if jump && cfg.time.DTmax > DTMAX_SPHERICAL_TERM_K
        @warn "time.DTmax = $(cfg.time.DTmax) K is above $(DTMAX_SPHERICAL_TERM_K) K: the explicit spherical heat term can overshoot by up to this value in one step where the conductivity jumps (sticky air, melting.soft_turbulence, hydrothermal.active)"
    end
    return nothing
end

"""
Check that `output.telemetry_file` is a file name that no other table uses.

$(SIGNATURES)

# Arguments
- `name`: value of `output.telemetry_file`

# Returns
- `nothing`

# Throws
- `ArgumentError`: if the name is empty, or `body.csv` or `profile.csv` in any folder and with
  letters of any case; `output.body_diagnostics` writes these 2 files
"""
function _validate_telemetry_file(name::AbstractString)::Nothing
    isempty(name) && throw(ArgumentError("output.telemetry_file cannot be empty"))
    lowercase(basename(name)) in ("body.csv", "profile.csv") && throw(
        ArgumentError(
            "output.telemetry_file = \"$name\" is the name of a table of " *
            "output.body_diagnostics; use another name, for example \"telemetry.csv\"",
        ),
    )
    return nothing
end

"""
Refuse snapshot times that no run can reach or that the output mode does not write.

$(SIGNATURES)

# Arguments
- `out`: output configuration

# Returns
- `nothing`

# Throws
- `DomainError`: if a time is not finite and positive
- `ArgumentError`: if times are set with `output.mode = :telemetry`, which writes no
  snapshots at given times
"""
function _validate_snapshot_times(out)
    for t in out.snapshot_times
        (isfinite(t) && t > 0.0) || throw(
            DomainError(t, "output.snapshot_times must be finite and positive times [yr]"),
        )
    end
    isempty(out.snapshot_times) ||
        out.mode in (:snapshots, :both) ||
        throw(ArgumentError("output.snapshot_times needs output.mode :snapshots or :both"))
    return nothing
end

"""
Check `thermodynamics.surface_temperature` and the options that it excludes.

$(SIGNATURES)

`:fixed` holds the P nodes outside `geometry.rplanet` at the disk temperature, so it needs
the disk on and a planet radius and centre that do not change; options that set their own
surface temperature are refused. `:insulated` is a closed box, so every option that removes
heat at the surface is refused.

# Arguments
- `cfg`: simulation configuration

# Returns
- `nothing`

# Throws
- `ArgumentError`: if the value is not `:sticky_air`, `:fixed` or `:insulated`; if `:fixed`
  is set without `disk.enabled` or together with `accretion`, `telescoping`, `venting`,
  `atmosphere` or `thermodynamics.surface_radiation`; if `:insulated` is set together with
  `disk.enabled`, `atmosphere.active` or `thermodynamics.surface_radiation`
"""
function _validate_surface_temperature(cfg)
    mode = cfg.thermodynamics.surface_temperature
    mode in (:sticky_air, :fixed, :insulated) || throw(
        ArgumentError(
            "thermodynamics.surface_temperature must be :sticky_air, :fixed or " *
            ":insulated, got :$mode",
        ),
    )
    mode === :sticky_air && return nothing
    if mode === :fixed && !cfg.disk.enabled
        throw(
            ArgumentError("thermodynamics.surface_temperature = :fixed needs disk.enabled")
        )
    end
    refused = if mode === :fixed
        (
            ("accretion.active", cfg.accretion.active),
            ("telescoping.active", cfg.telescoping.active),
            ("venting.active", cfg.venting.active),
            ("atmosphere.active", cfg.atmosphere.active),
            ("thermodynamics.surface_radiation", cfg.thermodynamics.surface_radiation),
        )
    else
        _surface_heat_loss_switches(cfg)
    end
    for (name, on) in refused
        on && throw(
            ArgumentError(
                "thermodynamics.surface_temperature = :$mode cannot be used with $name"
            ),
        )
    end
    return nothing
end

"""
Check `thermodynamics.pore_properties` and the settings that it excludes.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- `nothing`

# Throws
- `ArgumentError`: if the value is not `:constant` or `:temperature`, or if `:temperature` is set
  with `porosity.model = :henke2012`, whose pores hold no water, or with a changed
  `materials.rhocpfluidm` of the rock, which would have no effect
"""
function _validate_pore_properties(cfg)
    mode = cfg.thermodynamics.pore_properties
    mode in (:constant, :temperature) || throw(
        ArgumentError(
            "thermodynamics.pore_properties must be :constant or :temperature, got :$mode",
        ),
    )
    mode === :constant && return nothing
    cfg.porosity.model === :henke2012 && throw(
        ArgumentError(
            "thermodynamics.pore_properties = :temperature needs pore water, and " *
            "porosity.model = :henke2012 has none",
        ),
    )
    rock = SVector(1, 2)
    isapprox(cfg.materials.rhocpfluidm[rock], rhocpfluidm[rock]; rtol=1.0e-12) || throw(
        ArgumentError(
            "materials.rhocpfluidm has no effect on rock with " *
            "thermodynamics.pore_properties = :temperature; leave it at its default",
        ),
    )
    same_density(rho) = isapprox(rho, cfg.thermodynamics.rho_ice; rtol=1.0e-12)
    all(same_density, cfg.materials.rhofluidm[rock]) || throw(
        ArgumentError(
            "thermodynamics.rho_ice must equal materials.rhofluidm of the rock with " *
            "thermodynamics.pore_properties = :temperature; a pore keeps its mass of water",
        ),
    )
    return nothing
end

"""
Return the names and values of the 3 switches that let the planetesimal lose heat.

$(SIGNATURES)

# Arguments
- `cfg`: simulation configuration

# Returns
- tuple of `(name, on)` pairs for `disk.enabled`, `atmosphere.active` and
  `thermodynamics.surface_radiation`
"""
function _surface_heat_loss_switches(cfg)
    return (
        ("disk.enabled", cfg.disk.enabled),
        ("atmosphere.active", cfg.atmosphere.active),
        ("thermodynamics.surface_radiation", cfg.thermodynamics.surface_radiation),
    )
end

"""
Refuse a run that has no way to lose heat, unless its configuration asks for a closed box.

$(SIGNATURES)

The walls of the box are insulated, and the air markers keep their temperature only when the
disk, the atmosphere or the surface radiation sets it. With all 3 switches off the decay heat
stays in the box, apart from the latent heat of vented fluid. A surface that radiates with
emissivity 0 lets no heat through, also when another switch is on. `run_simulation` and
`simulation_loop` call this check before a new run and before a restart; `validate_config`
does not, so that such a file can still be read.

# Arguments
- `cfg`: simulation configuration

# Returns
- `nothing`

# Throws
- `ArgumentError`: if the 3 switches are off and `thermodynamics.surface_temperature` is not
  `:insulated`, if `:insulated` is set together with a switch, or if
  `thermodynamics.surface_radiation` is on with `thermodynamics.emissivity = 0`
"""
function check_surface_heat_loss(cfg)
    _validate_surface_temperature(cfg)
    cfg.thermodynamics.surface_temperature === :insulated && return nothing
    th = cfg.thermodynamics
    th.surface_radiation &&
        th.emissivity <= 0.0 &&
        throw(
            ArgumentError(
                "This run cannot lose heat: thermodynamics.surface_radiation needs " *
                "thermodynamics.emissivity > 0, got $(th.emissivity).",
            ),
        )
    switches = _surface_heat_loss_switches(cfg)
    any(last, switches) && return nothing
    return throw(
        ArgumentError(
            "This run cannot lose heat: " *
            join(first.(switches), ", ", " and ") *
            " are all off. Switch one of them on, or set " *
            "thermodynamics.surface_temperature = \"insulated\" for a closed box.",
        ),
    )
end

"""
Validate that rock entries of `materials.XWsolidm_init` lie in `[0, 1]` and air entry is `NaN` or `>= 0`.

$(SIGNATURES)

# Arguments
- `xw`: 3-element initial solid water molar fraction vector [-].

# Returns
- `nothing`

# Throws
- `ArgumentError`: If rock entries `1:2` are outside `[0, 1]` or non-finite, or air entry `3` is negative.
"""
function _validate_xwsolid_init(xw::SVector{3,Float64})::Nothing
    for idx in (1, 2)
        (isfinite(xw[idx]) && 0.0 <= xw[idx] <= 1.0) || throw(
            ArgumentError(
                "materials.XWsolidm_init[$idx] must be finite and in [0, 1], got $(xw[idx])",
            ),
        )
    end
    (isnan(xw[3]) || (isfinite(xw[3]) && xw[3] >= 0.0)) || throw(
        ArgumentError(
            "materials.XWsolidm_init[3] must be NaN or finite >= 0, got $(xw[3])"
        ),
    )
    return nothing
end

"""
Validates physical bounds and numerical consistency of a `SimulationConfig`.

$(SIGNATURES)

# Raises
- `ArgumentError` if any configuration parameter violates physical bounds or compiled grid constraints.
"""
function validate_config(cfg::SimulationConfig)
    # Grid checks: must be valid dimensions and domain bounds
    @check_ge cfg.grid.Nx 3
    @check_ge cfg.grid.Ny 3
    @check_positive cfg.grid.xsize "Domain xsize"
    @check_positive cfg.grid.ysize "Domain ysize"
    _validate_grid_marker_lattice(cfg.grid)

    # Geometry checks
    @check_positive cfg.geometry.rplanet "Planet radius"
    @check_positive cfg.geometry.rcrust "Crust radius"
    (cfg.geometry.rcrust <= cfg.geometry.rplanet || cfg.accretion.active) ||
        throw(ArgumentError("Crust radius must be <= planet radius"))
    cfg.geometry.gravity_mode in (:poisson2d, :enclosed_mass) || throw(
        ArgumentError(
            "geometry.gravity_mode must be :poisson2d or :enclosed_mass, got $(cfg.geometry.gravity_mode)",
        ),
    )
    @check_ge cfg.geometry.gravity_nr_factor 1
    @check_positive_finite cfg.geometry.metric_regularization_cells
    @check_nonneg_finite cfg.geometry.psurface
    min_dist_to_boundary = min(
        cfg.geometry.xcenter,
        cfg.grid.xsize - cfg.geometry.xcenter,
        cfg.geometry.ycenter,
        cfg.grid.ysize - cfg.geometry.ycenter,
    )
    r_planet_init = cfg.accretion.active ? cfg.accretion.R_initial : cfg.geometry.rplanet
    (
        cfg.geometry.xcenter > 0.0 &&
        cfg.geometry.xcenter < cfg.grid.xsize &&
        cfg.geometry.ycenter > 0.0 &&
        cfg.geometry.ycenter < cfg.grid.ysize &&
        r_planet_init <= min_dist_to_boundary
    ) || throw(
        ArgumentError(
            "Planet of radius $(r_planet_init) at ($(cfg.geometry.xcenter), $(cfg.geometry.ycenter)) must fit entirely within domain [0, $(cfg.grid.xsize)] x [0, $(cfg.grid.ysize)]",
        ),
    )

    # Time checks
    _validate_time_config(cfg.time)

    # Poroelasticity checks
    @check_nonneg_finite cfg.poroelasticity.betasolid
    @check_nonneg_finite cfg.poroelasticity.betafluid
    if cfg.poroelasticity.betasolid == 0.0 && cfg.poroelasticity.betafluid == 0.0
        @warn "Both poroelasticity.betasolid and betafluid are 0.0; production runs should set positive compressibilities (e.g. 2.5e-11 and 4.0e-10)"
    end
    0.0 < cfg.poroelasticity.phimin < cfg.poroelasticity.phimax < 1.0 || throw(
        ArgumentError(
            "Porosity bounds must satisfy 0 < phimin < phimax < 1, got phimin=$(cfg.poroelasticity.phimin), phimax=$(cfg.poroelasticity.phimax)",
        ),
    )
    @check_nonneg_finite cfg.poroelasticity.kappa_frac
    @check_positive_finite cfg.poroelasticity.gamma_frac
    @check_positive_finite cfg.poroelasticity.k_frac_max
    (0.0 < cfg.poroelasticity.theta_frac <= 1.0) || throw(
        ArgumentError(
            "poroelasticity.theta_frac must be in (0, 1], got $(cfg.poroelasticity.theta_frac)",
        ),
    )
    (0.0 <= cfg.poroelasticity.ramp_width <= 1.0) || throw(
        ArgumentError(
            "poroelasticity.ramp_width must be in [0, 1], got $(cfg.poroelasticity.ramp_width)",
        ),
    )
    @check_positive_finite cfg.poroelasticity.rx_floor_prefactor

    # Solver checks
    _validate_solver_config(
        cfg.solver,
        cfg.grid.Nx,
        cfg.grid.Ny,
        cfg.poroelasticity.hydrofracture,
        cfg.venting.active,
    )

    # MPI checks
    if cfg.mpi.enable
        cfg.mpi.px >= 0 || throw(ArgumentError("mpi.px must be >= 0, got $(cfg.mpi.px)"))
        cfg.mpi.py >= 0 || throw(ArgumentError("mpi.py must be >= 0, got $(cfg.mpi.py)"))
        cfg.mpi.halo_width >= 1 ||
            throw(ArgumentError("mpi.halo_width must be >= 1, got $(cfg.mpi.halo_width)"))
    end

    # Output checks
    @check_ge cfg.output.savematstep 1
    @check_ge cfg.output.visstep 1
    @check_ge cfg.output.telemetrystep 1
    cfg.output.mode in (:snapshots, :telemetry, :both) || throw(
        ArgumentError(
            "output.mode must be one of :snapshots, :telemetry, :both, got :$(cfg.output.mode)",
        ),
    )
    _validate_transfer_log_mode(cfg.output.transfer_log_mode)
    @check_ge cfg.output.profile_shells 1
    _validate_snapshot_times(cfg.output)
    _validate_telemetry_file(cfg.output.telemetry_file)
    if !isempty(cfg.output.restart_from)
        isfile(cfg.output.restart_from) || throw(
            ArgumentError(
                "Specified restart_from checkpoint file does not exist: '$(cfg.output.restart_from)'",
            ),
        )
        endswith(cfg.output.restart_from, ".jld2") || throw(
            ArgumentError(
                "restart_from checkpoint file must have .jld2 extension, got '$(cfg.output.restart_from)'",
            ),
        )
    end

    # Thermodynamics checks
    (0.0 < cfg.thermodynamics.phim0 < 1.0 && isfinite(cfg.thermodynamics.phim0)) || throw(
        ArgumentError(
            "thermodynamics.phim0 must be in (0, 1) and finite, got $(cfg.thermodynamics.phim0)",
        ),
    )
    @check_unit_interval cfg.thermodynamics.ratio_al
    @check_unit_interval cfg.thermodynamics.ratio_fe
    cfg.thermodynamics.tmfluidphase < cfg.thermodynamics.tmsolidphase || throw(
        ArgumentError(
            "tmfluidphase ($(cfg.thermodynamics.tmfluidphase)) must be < tmsolidphase ($(cfg.thermodynamics.tmsolidphase))",
        ),
    )
    @check_positive cfg.thermodynamics.Lᶠ
    @check_positive_finite cfg.thermodynamics.rho_ice
    @check_positive_finite cfg.thermodynamics.dT_ice
    if cfg.thermodynamics.ice_latent_heat
        # In a smaller range the rounding of a temperature moves too much heat of fusion
        cfg.thermodynamics.dT_ice >= 1.0e-2 || throw(
            ArgumentError(
                "dT_ice ($(cfg.thermodynamics.dT_ice)) must be at least 1e-2 K with ice_latent_heat = true",
            ),
        )
        t_ice_end = cfg.thermodynamics.tmfluidphase + cfg.thermodynamics.dT_ice
        t_ice_end < cfg.thermodynamics.tmsolidphase || throw(
            ArgumentError(
                "tmfluidphase + dT_ice ($t_ice_end) must be < tmsolidphase ($(cfg.thermodynamics.tmsolidphase))",
            ),
        )
    end
    _validate_brine_config(cfg)
    _validate_pore_properties(cfg)
    @check_positive_finite cfg.thermodynamics.E_al
    @check_positive_finite cfg.thermodynamics.f_al
    @check_positive_finite cfg.thermodynamics.t_half_al
    @check_positive_finite cfg.thermodynamics.E_fe
    @check_positive_finite cfg.thermodynamics.f_fe
    @check_positive_finite cfg.thermodynamics.t_half_fe
    cfg.thermodynamics.fluid_viscosity_mode in Set([:arrhenius, :constant]) || throw(
        ArgumentError(
            "fluid_viscosity_mode must be :arrhenius or :constant, got $(cfg.thermodynamics.fluid_viscosity_mode)",
        ),
    )
    @check_nonneg_finite cfg.thermodynamics.fluid_viscosity_Ea
    @check_positive_finite cfg.thermodynamics.fluid_viscosity_T0
    @check_positive_finite cfg.thermodynamics.fluid_viscosity_eta0
    @check_unit_interval cfg.thermodynamics.emissivity
    @check_positive_finite cfg.thermodynamics.sigma_sb
    _validate_surface_temperature(cfg)

    # Disk checks
    cfg.disk.model in Set([:fixed, :monotonic, :class1_to_class2, :class0_to_class2]) ||
        throw(
            ArgumentError(
                "disk model must be :fixed, :monotonic, :class1_to_class2, or :class0_to_class2, got $(cfg.disk.model)",
            ),
        )
    @check_positive_finite cfg.disk.t_ambient
    @check_positive_finite cfg.disk.orbital_distance_au
    @check_positive_finite cfg.disk.stellar_mass_msun
    @check_positive_finite cfg.disk.t_cloud
    @check_positive_finite cfg.disk.t_irr_1au
    @check_positive_finite cfg.disk.t_peak_1au
    @check_positive_finite cfg.disk.t_peak_time_1au_myr
    @check_positive_finite cfg.disk.t_visc_0_myr
    @check_positive_finite cfg.disk.gamma
    @check_positive_finite cfg.disk.alpha
    @check_positive_finite cfg.disk.q_irr
    @check_positive_finite cfg.disk.q_visc
    @check_nonneg_finite cfg.disk.p_r_t
    @check_nonneg_finite cfg.disk.p_m_irr
    @check_nonneg_finite cfg.disk.p_m_visc
    @check_nonneg_finite cfg.disk.p_m_t
    @check_nonneg_finite cfg.disk.p_m_visc_decay
    @check_positive_finite cfg.disk.t_dispersal_myr
    @check_positive_finite cfg.disk.dt_dispersal_myr
    @check_positive_finite cfg.disk.p_amb_disk
    @check_nonneg_finite cfg.disk.p_amb_space
    (0.0 <= cfg.disk.albedo < 1.0) && isfinite(cfg.disk.albedo) ||
        throw(ArgumentError("albedo must be in [0.0, 1.0), got $(cfg.disk.albedo)"))
    isnan(cfg.disk.t_eq_custom) ||
        (cfg.disk.t_eq_custom > 0.0 && isfinite(cfg.disk.t_eq_custom)) ||
        throw(
            ArgumentError(
                "t_eq_custom must be > 0 and finite when specified, got $(cfg.disk.t_eq_custom)",
            ),
        )

    # Reaction checks
    cfg.reaction.hydration_mode in Set([1, 2, 3, 9]) || throw(
        ArgumentError(
            "hydration_mode must be 1, 2, 3, or 9, got $(cfg.reaction.hydration_mode)"
        ),
    )
    cfg.reaction.dehydration_mode in Set([1, 2, 3, 9]) || throw(
        ArgumentError(
            "dehydration_mode must be 1, 2, 3, or 9, got $(cfg.reaction.dehydration_mode)",
        ),
    )
    @check_positive_finite cfg.reaction.dtreaction_hydration
    @check_positive_finite cfg.reaction.dtreaction_dehydration
    @check_positive_finite cfg.reaction.delta_H
    @check_positive_finite cfg.reaction.delta_S
    cfg.reaction.equilibrium_mode in (:univariant, :solid_solution) || throw(
        ArgumentError(
            "reaction.equilibrium_mode must be :univariant or :solid_solution, got :$(cfg.reaction.equilibrium_mode)",
        ),
    )
    @check_positive_finite cfg.reaction.dT_dehydration
    @check_positive_finite cfg.reaction.tkerrmax
    if cfg.porosity.model !== :henke2012
        if cfg.reaction.active && cfg.solver.max_thermochemical_iterations < 3
            @warn "solver.max_thermochemical_iterations ($(cfg.solver.max_thermochemical_iterations)) is < 3 while reaction.active=true: nonzero reaction rates require at least 3 outer passes to converge."
        elseif cfg.thermodynamics.ice_latent_heat &&
            cfg.solver.max_thermochemical_iterations < 2
            @warn "solver.max_thermochemical_iterations ($(cfg.solver.max_thermochemical_iterations)) is < 2 while thermodynamics.ice_latent_heat=true: pore-ice phase changes require at least 2 outer passes to converge."
        end
    end
    @check_positive_finite cfg.reaction.A_I
    @check_positive_finite cfg.reaction.b_I
    @check_positive_finite cfg.reaction.c_I
    @check_positive_finite cfg.reaction.Sxo_B
    @check_positive_finite cfg.reaction.Tscl_B
    @check_positive_finite cfg.reaction.To_B
    @check_positive_finite cfg.reaction.Sxo_T
    @check_positive_finite cfg.reaction.To_T
    @check_nonneg_finite cfg.reaction.Ea_T
    0.0 < cfg.reaction.alpha_relaxation <= 1.0 || throw(
        ArgumentError(
            "alpha_relaxation must be in (0, 1], got $(cfg.reaction.alpha_relaxation)"
        ),
    )
    @check_unit_interval cfg.reaction.pfcoeff
    @check_positive_finite cfg.reaction.pferrmax
    @check_nonneg_finite cfg.reaction.p_cavitation
    @check_positive_finite cfg.reaction.cfl_reaction
    0.0 < cfg.reaction.dphi_reaction_max <= 1.0 &&
    isfinite(cfg.reaction.dphi_reaction_max) ||
        throw(ArgumentError("dphi_reaction_max must be in (0, 1] and finite"))

    # Materials checks: all 18 property arrays must be positive/non-negative and finite
    for (arr, name, strictly_pos) in [
        (cfg.materials.rhosolidm, "rhosolidm", true),
        (cfg.materials.rhofluidm, "rhofluidm", true),
        (cfg.materials.etasolidm, "etasolidm", true),
        (cfg.materials.etasolidmm, "etasolidmm", true),
        (cfg.materials.etafluidm, "etafluidm", true),
        (cfg.materials.etafluidmm, "etafluidmm", true),
        (cfg.materials.rhocpsolidm, "rhocpsolidm", true),
        (cfg.materials.rhocpfluidm, "rhocpfluidm", true),
        (cfg.materials.alphasolidm, "alphasolidm", false),
        (cfg.materials.alphafluidm, "alphafluidm", false),
        (cfg.materials.ksolidm, "ksolidm", true),
        (cfg.materials.kfluidm, "kfluidm", true),
        (cfg.materials.gggsolidm, "gggsolidm", true),
        (cfg.materials.frictsolidm, "frictsolidm", false),
        (cfg.materials.cohessolidm, "cohessolidm", true),
        (cfg.materials.tenssolidm, "tenssolidm", true),
        (cfg.materials.kphim0, "kphim0", true),
        (cfg.materials.tkm0, "tkm0", true),
    ]
        all(isfinite, arr) || throw(ArgumentError("$name elements must be finite"))
        if strictly_pos
            all(x -> x > 0.0, arr) || throw(ArgumentError("$name elements must be > 0"))
        else
            all(x -> x >= 0.0, arr) || throw(ArgumentError("$name elements must be >= 0"))
        end
    end
    _validate_xwsolid_init(cfg.materials.XWsolidm_init)

    if cfg.materials.rhosolidm != rhosolidm ||
        cfg.materials.rhofluidm != rhofluidm ||
        cfg.materials.etasolidm != etasolidm ||
        cfg.materials.etasolidmm != etasolidmm ||
        cfg.materials.etafluidm != etafluidm ||
        cfg.materials.etafluidmm != etafluidmm ||
        cfg.materials.ksolidm != ksolidm ||
        cfg.materials.kfluidm != kfluidm
        throw(
            ArgumentError(
                "Overriding [materials] arrays at runtime is not supported because marker property assignment uses compiled constants. Recompilation is required to modify material properties.",
            ),
        )
    end

    # Melting checks
    if cfg.melting.soft_turbulence && !cfg.melting.active
        throw(
            ArgumentError(
                "Melting soft_turbulence cannot be enabled when melting active is false"
            ),
        )
    end

    if cfg.melting.active
        for idx in 1:2
            T_s = cfg.melting.T_solidus[idx]
            T_l = cfg.melting.T_liquidus[idx]
            (T_s > 0.0 && isfinite(T_s)) || throw(
                ArgumentError("Melting T_solidus[$idx] must be > 0 and finite, got $T_s"),
            )
            (T_l > 0.0 && isfinite(T_l)) || throw(
                ArgumentError("Melting T_liquidus[$idx] must be > 0 and finite, got $T_l"),
            )
            T_s < T_l || throw(
                ArgumentError(
                    "Melting T_solidus[$idx] ($T_s) must be < T_liquidus[$idx] ($T_l)"
                ),
            )
        end
        @check_positive_finite cfg.melting.L_melt
        @check_positive_finite cfg.melting.rho_melt
        @check_nonneg_finite cfg.melting.alpha_eta
        (0.0 < cfg.melting.phi_crit < 1.0 && isfinite(cfg.melting.phi_crit)) || throw(
            ArgumentError(
                "Melting phi_crit must be in (0, 1), got $(cfg.melting.phi_crit)"
            ),
        )
        @check_positive_finite cfg.melting.eta_melt
        @check_nonneg_finite cfg.melting.dpdt_clapeyron

        if cfg.melting.soft_turbulence
            @check_positive_finite cfg.melting.turb_exponent
            @check_positive_finite cfg.melting.eta_fluid_silicate
            (0.0 <= cfg.melting.F_turb_start < cfg.melting.F_turb_end <= 1.0) || throw(
                ArgumentError(
                    "Melting F_turb bounds must satisfy 0 <= F_turb_start < F_turb_end <= 1, got [$(cfg.melting.F_turb_start), $(cfg.melting.F_turb_end)]",
                ),
            )
            @check_positive_finite cfg.melting.dT_turb_min
            @check_positive_finite cfg.melting.T_surface_ref
            (
                0.0 < cfg.melting.k_turb_floor < cfg.melting.k_turb_cutoff &&
                isfinite(cfg.melting.k_turb_cutoff)
            ) || throw(
                ArgumentError(
                    "Melting k_turb bounds must satisfy 0 < k_turb_floor < k_turb_cutoff, got floor=$(cfg.melting.k_turb_floor), cutoff=$(cfg.melting.k_turb_cutoff)",
                ),
            )
        end
    end

    # Cross-module consistency: thermodynamics solidus must align with melting solidus
    if isfinite(cfg.melting.T_solidus[1])
        abs(cfg.thermodynamics.tmsolidphase - cfg.melting.T_solidus[1]) <= 1.0 || throw(
            ArgumentError(
                "tmsolidphase ($(cfg.thermodynamics.tmsolidphase)) must match melting.T_solidus[1] ($(cfg.melting.T_solidus[1])) within 1 K",
            ),
        )
    end

    # Magma transport checks
    if cfg.magma_transport.active
        cfg.melting.active || throw(
            ArgumentError("magma_transport cannot be active when melting is inactive")
        )
        mt = cfg.magma_transport
        @check_positive_finite mt.k_melt_ref
        @check_positive_finite mt.perm_exponent
        (0.0 < mt.phi0 <= 1.0 && isfinite(mt.phi0)) ||
            throw(ArgumentError("magma_transport phi0 must be in (0, 1], got $(mt.phi0)"))
        (0.0 <= mt.phi_residual < mt.phi_crit && isfinite(mt.phi_residual)) || throw(
            ArgumentError(
                "magma_transport phi_residual must satisfy 0 <= phi_residual < phi_crit, got $(mt.phi_residual)",
            ),
        )
        (0.0 < mt.phi_crit < 1.0 && isfinite(mt.phi_crit)) || throw(
            ArgumentError("magma_transport phi_crit must be in (0, 1), got $(mt.phi_crit)"),
        )
        (mt.phi_crit <= mt.phi_pack <= 1.0 && isfinite(mt.phi_pack)) || throw(
            ArgumentError(
                "magma_transport phi_pack must satisfy phi_crit <= phi_pack <= 1, got $(mt.phi_pack)",
            ),
        )
        @check_positive_finite mt.eta_melt
        @check_positive_finite mt.r_grain
        @check_nonneg_finite mt.hindered_exponent
        (
            0.0 <=
            mt.phi_residual <
            mt.F_perc_end <=
            mt.phi_crit <=
            mt.F_settle_start <=
            mt.phi_pack <=
            1.0
        ) || throw(
            ArgumentError(
                "magma_transport regime ordering must satisfy 0 <= phi_residual < F_perc_end <= phi_crit <= F_settle_start <= phi_pack <= 1, got [$(mt.phi_residual), $(mt.F_perc_end), $(mt.phi_crit), $(mt.F_settle_start), $(mt.phi_pack)]",
            ),
        )
        (0.0 < mt.cfl_melt <= 1.0 && isfinite(mt.cfl_melt)) || throw(
            ArgumentError("magma_transport cfl_melt must be in (0, 1], got $(mt.cfl_melt)"),
        )
        mt.max_subcycles >= 1 || throw(
            ArgumentError(
                "magma_transport max_subcycles must be >= 1, got $(mt.max_subcycles)"
            ),
        )
        @check_positive_finite mt.bulk_viscosity_ratio
        (0.0 < mt.min_bulk_porosity < mt.phi_crit && isfinite(mt.min_bulk_porosity)) ||
            throw(
                ArgumentError(
                    "magma_transport min_bulk_porosity must satisfy 0 < min_bulk_porosity < phi_crit, got $(mt.min_bulk_porosity)",
                ),
            )
        (
            0.0 < mt.compaction_length_min <= mt.compaction_length_max &&
            isfinite(mt.compaction_length_min) &&
            isfinite(mt.compaction_length_max)
        ) || throw(
            ArgumentError(
                "magma_transport compaction length bounds must satisfy 0 < compaction_length_min <= compaction_length_max, got min=$(mt.compaction_length_min), max=$(mt.compaction_length_max)",
            ),
        )
        @check_positive_finite mt.tensile_strength
        @check_positive_finite mt.cp_melt
        @check_nonneg_finite mt.crystallization_timescale
        @check_positive_finite mt.eta_solid_floor
        if mt.eruption_active && !mt.compaction_active
            throw(
                ArgumentError(
                    "magma_transport eruption_active=true requires compaction_active=true"
                ),
            )
        end
    end

    # Venting checks
    cfg.venting.mode in Set([:darcy_sink, :hydrofracture_gated]) || throw(
        ArgumentError(
            "venting mode must be :darcy_sink or :hydrofracture_gated, got $(cfg.venting.mode)",
        ),
    )
    @check_positive_finite cfg.venting.k_vent
    @check_positive_finite cfg.venting.conductance_factor
    @check_positive_finite cfg.venting.L_sublimation
    cfg.venting.L_sublimation > cfg.thermodynamics.Lᶠ || throw(
        ArgumentError(
            "venting.L_sublimation ($(cfg.venting.L_sublimation)) must exceed thermodynamics.Lᶠ ($(cfg.thermodynamics.Lᶠ))",
        ),
    )
    @check_positive_finite cfg.venting.t_freeze
    @check_positive_finite cfg.venting.dt_seal
    (0.0 < cfg.venting.k_seal_min_ratio <= 1.0 && isfinite(cfg.venting.k_seal_min_ratio)) ||
        throw(
            ArgumentError(
                "k_seal_min_ratio must be in (0, 1], got $(cfg.venting.k_seal_min_ratio)"
            ),
        )
    cfg.venting.species in Set([:H2O, :H2, :N2, :NH3, :CO, :CO2, :CH4, :H2S, :S2, :SO2]) ||
        throw(
            ArgumentError(
                "venting species must be one of standard volatile species, got $(cfg.venting.species)",
            ),
        )

    # Volatiles checks
    (isfinite(cfg.volatiles.fO2_delta_IW) && abs(cfg.volatiles.fO2_delta_IW) <= 50.0) ||
        throw(
            ArgumentError(
                "fO2_delta_IW must be finite and within [-50, 50], got $(cfg.volatiles.fO2_delta_IW)",
            ),
        )
    @check_positive_finite cfg.volatiles.water_solubility_coeff
    @check_positive_finite cfg.volatiles.nitrogen_henry_coeff
    @check_positive_finite cfg.volatiles.nitrogen_nitride_capacity
    @check_nonneg_finite cfg.volatiles.initial_water_wtpct
    @check_nonneg_finite cfg.volatiles.initial_carbon_ppm
    @check_nonneg_finite cfg.volatiles.initial_nitrogen_ppm
    @check_nonneg_finite cfg.volatiles.initial_sulfur_ppm
    cfg.volatiles.water_law in
    Set([:burnham_dixon, :sossi_peridotite, :basalt_dixon, :newcombe_lunar]) || throw(
        ArgumentError(
            "water_law must be :burnham_dixon, :sossi_peridotite, :basalt_dixon, or :newcombe_lunar, got $(cfg.volatiles.water_law)",
        ),
    )
    cfg.volatiles.nitrogen_law in Set([:dasgupta2022, :libourel2003]) || throw(
        ArgumentError(
            "nitrogen_law must be :dasgupta2022 or :libourel2003, got $(cfg.volatiles.nitrogen_law)",
        ),
    )
    cfg.volatiles.co_law in Set([:armstrong2015, :yoshioka2019_morb]) || throw(
        ArgumentError(
            "co_law must be :armstrong2015 or :yoshioka2019_morb, got $(cfg.volatiles.co_law)",
        ),
    )
    cfg.volatiles.ch4_law in Set([:ardia2013]) ||
        throw(ArgumentError("ch4_law must be :ardia2013, got $(cfg.volatiles.ch4_law)"))
    cfg.volatiles.co2_law in Set([:dixon1995]) ||
        throw(ArgumentError("co2_law must be :dixon1995, got $(cfg.volatiles.co2_law)"))
    cfg.volatiles.sulfide_law in Set([:boulliung2023, :gaillard2022]) || throw(
        ArgumentError(
            "sulfide_law must be :boulliung2023 or :gaillard2022, got $(cfg.volatiles.sulfide_law)",
        ),
    )
    cfg.volatiles.sulfide_melt in Set([:basalt, :andesite, :trachybasalt]) || throw(
        ArgumentError(
            "sulfide_melt must be :basalt, :andesite, or :trachybasalt, got $(cfg.volatiles.sulfide_melt)",
        ),
    )
    cfg.volatiles.scss_law in Set([:smythe2017, :oneill2002]) || throw(
        ArgumentError(
            "scss_law must be :smythe2017 or :oneill2002, got $(cfg.volatiles.scss_law)"
        ),
    )

    # Escape checks
    @check_positive_finite cfg.escape.M_planet
    @check_positive_finite cfg.escape.R_planet
    if cfg.escape.active
        isapprox(cfg.escape.R_planet, r_planet_init; rtol=0.01) || throw(
            ArgumentError(
                "escape.R_planet ($(cfg.escape.R_planet)) must match simulated planet radius $(r_planet_init) when escape.active=true",
            ),
        )
    end
    @check_positive_finite cfg.escape.T_exobase
    (cfg.escape.R_exobase >= cfg.escape.R_planet && isfinite(cfg.escape.R_exobase)) ||
        throw(
            ArgumentError(
                "R_exobase must be >= R_planet ($(cfg.escape.R_planet)) and finite, got $(cfg.escape.R_exobase)",
            ),
        )
    @check_positive_finite cfg.escape.gamma
    cfg.escape.species in Set([:H2O, :H2, :N2, :NH3, :CO, :CO2, :CH4, :H2S, :S2, :SO2]) ||
        throw(
            ArgumentError(
                "escape species must be one of :H2O, :H2, :N2, :NH3, :CO, :CO2, :CH4, :H2S, :S2, :SO2, got $(cfg.escape.species)",
            ),
        )
    for sp in cfg.escape.species_list
        sp in Set([:H2O, :H2, :N2, :NH3, :CO, :CO2, :CH4, :H2S, :S2, :SO2]) || throw(
            ArgumentError(
                "escape species_list elements must be one of standard volatile species, got $sp",
            ),
        )
    end
    if cfg.venting.active && cfg.escape.active
        if !cfg.escape.multi_species
            cfg.venting.species == cfg.escape.species || throw(
                ArgumentError(
                    "venting species $(cfg.venting.species) must match escape species $(cfg.escape.species) when escape.multi_species=false",
                ),
            )
        else
            cfg.venting.species in cfg.escape.species_list || throw(
                ArgumentError(
                    "venting species $(cfg.venting.species) must be in escape species_list ($(cfg.escape.species_list)) when both venting and escape are active",
                ),
            )
        end
    end
    if cfg.venting.active && cfg.volatiles.speciation_active
        cfg.venting.species == :H2O || throw(
            ArgumentError(
                "venting.species must be :H2O when volatiles.speciation_active=true (received :$(cfg.venting.species))",
            ),
        )
    end
    if cfg.escape.active && cfg.volatiles.speciation_active
        cfg.escape.multi_species || throw(
            ArgumentError(
                "escape.multi_species must be true when volatiles.speciation_active=true",
            ),
        )
        issubset(SPECIATION_SPECIES, Set(cfg.escape.species_list)) || throw(
            ArgumentError(
                "escape.species_list must contain all thermodynamic speciation species when volatiles.speciation_active=true",
            ),
        )
    end
    if cfg.escape.active &&
        cfg.escape.multi_species &&
        cfg.retention.active &&
        cfg.retention.venting_drainage_active &&
        !cfg.volatiles.speciation_active
        required_drain_species = Set([:H2O, :CO2, :N2, :H2S, cfg.venting.species])
        issubset(required_drain_species, Set(cfg.escape.species_list)) || throw(
            ArgumentError(
                "escape.species_list must contain :H2O, :CO2, :N2, :H2S, and $(cfg.venting.species) when retention.venting_drainage_active=true",
            ),
        )
    end

    # Retention checks
    if cfg.retention.active && !cfg.volatiles.active
        throw(
            ArgumentError(
                "RetentionConfig active=true requires VolatilesConfig active=true (enable [volatiles] active = true).",
            ),
        )
    end
    @check_nonneg_finite cfg.retention.h2o_retention_ppm
    @check_nonneg_finite cfg.retention.carbon_retention_ppm
    @check_nonneg_finite cfg.retention.nitrogen_retention_ppm
    @check_nonneg_finite cfg.retention.sulfur_retention_ppm
    @check_positive_finite cfg.retention.T_solidus_ref
    @check_positive_finite cfg.retention.dT_retention
    cfg.retention.retention_law in
    Set([:nams_exponential, :constant_floor, :linear_melt_blend]) || throw(
        ArgumentError(
            "retention_law must be :nams_exponential, :constant_floor, or :linear_melt_blend, got $(cfg.retention.retention_law)",
        ),
    )
    @check_unit_interval cfg.retention.chi_vent

    # Core formation validation
    _validate_coreformation_config(cfg)

    if cfg.volatiles.active && !cfg.melting.active
        @warn "VolatilesConfig active=true without melting.active=true: silicate melt volatile exsolution occurs only when melting.active=true."
    end

    # Metal partition validation
    _validate_metal_partition_config(cfg)

    # Phase tracking validation
    if cfg.phase_tracking.active
        (
            cfg.coreformation.percolation_active ||
            cfg.coreformation.settling_active ||
            cfg.metal_partition.active
        ) || throw(
            ArgumentError(
                "phase_tracking requires core formation (percolation_active or settling_active) or metal_partition to be active",
            ),
        )
        has_rock_mix(cfg) ||
            isapprox(
                cfg.phase_tracking.T_eutectic, cfg.coreformation.T_eutectic; atol=1e-3
            ) ||
            throw(
                ArgumentError(
                    "phase_tracking.T_eutectic ($(cfg.phase_tracking.T_eutectic)) must match coreformation.T_eutectic ($(cfg.coreformation.T_eutectic))",
                ),
            )
        @check_positive_finite cfg.phase_tracking.T_eutectic
        @check_positive_finite cfg.phase_tracking.dT_transition
        @check_nonneg_finite cfg.phase_tracking.bulk_P_ppm
        @check_unit_interval cfg.phase_tracking.schreibersite_ni_frac
        (
            0.0 < cfg.phase_tracking.cohenite_carbide_max <= 1.0 &&
            isfinite(cfg.phase_tracking.cohenite_carbide_max)
        ) || throw(
            ArgumentError(
                "cohenite_carbide_max must be in (0, 1] and finite, got $(cfg.phase_tracking.cohenite_carbide_max)",
            ),
        )
        cfg.phase_tracking.nitride_mode in Set([:roaldite, :carlsbergite, :osbornite]) ||
            throw(
                ArgumentError(
                    "nitride_mode must be :roaldite, :carlsbergite, or :osbornite, got :$(cfg.phase_tracking.nitride_mode)",
                ),
            )
        (
            0.0 < cfg.phase_tracking.r_core_norm < 1.0 &&
            isfinite(cfg.phase_tracking.r_core_norm)
        ) || throw(
            ArgumentError(
                "r_core_norm must be in (0, 1) and finite, got $(cfg.phase_tracking.r_core_norm)",
            ),
        )
        (
            cfg.phase_tracking.r_core_norm < cfg.phase_tracking.r_mantle_norm <= 1.0 &&
            isfinite(cfg.phase_tracking.r_mantle_norm)
        ) || throw(
            ArgumentError(
                "r_mantle_norm must be in (r_core_norm, 1] and finite, got $(cfg.phase_tracking.r_mantle_norm)",
            ),
        )
    end

    if cfg.hydrothermal.active
        (
            0.0 <= cfg.hydrothermal.phi_start < cfg.hydrothermal.phi_end <= 1.0 &&
            isfinite(cfg.hydrothermal.phi_start) &&
            isfinite(cfg.hydrothermal.phi_end)
        ) || throw(
            ArgumentError(
                "phi_start and phi_end must satisfy 0.0 <= phi_start < phi_end <= 1.0 and be finite, got ($(cfg.hydrothermal.phi_start), $(cfg.hydrothermal.phi_end))",
            ),
        )
        @check_positive_finite cfg.hydrothermal.Ra_m_crit
        @check_positive_finite cfg.hydrothermal.Ra_crit
        @check_positive_finite cfg.hydrothermal.c_porous
        @check_positive_finite cfg.hydrothermal.c_free
        @check_positive_finite cfg.hydrothermal.H_layer
        @check_positive_finite cfg.hydrothermal.dT_min
        (
            0.0 < cfg.hydrothermal.k_floor < cfg.hydrothermal.k_cutoff &&
            isfinite(cfg.hydrothermal.k_floor) &&
            isfinite(cfg.hydrothermal.k_cutoff)
        ) || throw(
            ArgumentError(
                "k_floor and k_cutoff must satisfy 0.0 < k_floor < k_cutoff and be finite, got ($(cfg.hydrothermal.k_floor), $(cfg.hydrothermal.k_cutoff))",
            ),
        )
        (
            0.0 < cfg.hydrothermal.picard_damping <= 1.0 &&
            isfinite(cfg.hydrothermal.picard_damping)
        ) || throw(
            ArgumentError(
                "picard_damping must be in (0, 1] and finite, got $(cfg.hydrothermal.picard_damping)",
            ),
        )
        @check_positive_finite cfg.hydrothermal.Pe_crit
        @check_positive_finite cfg.hydrothermal.T_surface_ref
        @check_positive_finite cfg.hydrothermal.gravity
        @check_positive_finite cfg.hydrothermal.cp_fluid
        @check_positive_finite cfg.hydrothermal.alpha_fluid
        @check_positive_finite cfg.hydrothermal.k_fluid_ref
        @check_positive_finite cfg.hydrothermal.rho_fluid_ref
        @check_positive_finite cfg.hydrothermal.mu_fluid_ref
        @check_positive_finite cfg.hydrothermal.kphi_ref
        @check_positive_finite cfg.hydrothermal.H_layer_min
        (
            cfg.hydrothermal.H_layer_min <= cfg.hydrothermal.H_layer &&
            isfinite(cfg.hydrothermal.H_layer_min)
        ) || throw(
            ArgumentError(
                "H_layer_min must be <= H_layer, got H_layer_min=$(cfg.hydrothermal.H_layer_min), H_layer=$(cfg.hydrothermal.H_layer)",
            ),
        )
    end

    if cfg.accretion.active
        @check_positive_finite cfg.accretion.M_initial
        @check_positive_finite cfg.accretion.R_initial
        @check_positive_finite cfg.accretion.rho_bulk
        (
            cfg.accretion.M_target >= cfg.accretion.M_initial &&
            isfinite(cfg.accretion.M_target)
        ) || throw(
            ArgumentError(
                "M_target must be >= M_initial and finite, got $(cfg.accretion.M_target)",
            ),
        )
        (
            cfg.accretion.R_target >= cfg.accretion.R_initial &&
            isfinite(cfg.accretion.R_target)
        ) || throw(
            ArgumentError(
                "R_target must be >= R_initial and finite, got $(cfg.accretion.R_target)",
            ),
        )
        @check_nonneg_finite cfg.accretion.t_start_myr
        @check_positive_finite cfg.accretion.t_duration_myr
        @check_positive_finite cfg.accretion.dM_dt_constant
        @check_positive_finite cfg.accretion.dR_dt_constant
        @check_positive_finite cfg.accretion.tau_growth_myr
        r_max_domain = min(
            cfg.geometry.xcenter,
            cfg.geometry.ycenter,
            cfg.grid.xsize - cfg.geometry.xcenter,
            cfg.grid.ysize - cfg.geometry.ycenter,
        )
        r_max_allowed = if cfg.telescoping.active
            (
                isapprox(cfg.geometry.xcenter, cfg.grid.xsize / 2.0; rtol=1e-3) &&
                isapprox(cfg.geometry.ycenter, cfg.grid.ysize / 2.0; rtol=1e-3)
            ) || throw(
                ArgumentError(
                    "Telescoping domain requires planet center (xcenter, ycenter) at domain center (xsize/2, ysize/2)",
                ),
            )
            r_max_domain * (2.0^min(cfg.telescoping.max_telescope_levels, 30))
        else
            r_max_domain
        end
        (cfg.accretion.R_target <= r_max_allowed) || throw(
            ArgumentError(
                "R_target ($(cfg.accretion.R_target)) exceeds distance to domain boundary ($r_max_allowed)",
            ),
        )
        cfg.accretion.mode in Set([
            :constant_rate,
            :linear_radius,
            :exponential,
            :safronov,
            :pebble_bondi,
            :pebble_hill,
            :pebble_auto,
            :multistage,
        ]) || throw(
            ArgumentError(
                "mode must be :constant_rate, :linear_radius, :exponential, :safronov, :pebble_bondi, :pebble_hill, :pebble_auto, or :multistage, got :$(cfg.accretion.mode)",
            ),
        )
        @check_unit_interval cfg.accretion.h_impact
        @check_nonneg_finite cfg.accretion.v_inf
        @check_positive_finite cfg.accretion.cp_rock
        @check_unit_interval cfg.accretion.phi_accreted
        isnan(cfg.accretion.Xfe_bulk_accreted) ||
            @check_unit_interval cfg.accretion.Xfe_bulk_accreted
        @check_positive_finite cfg.accretion.T_snowline_cond
        @check_unit_interval cfg.accretion.XWsolid_wet
        @check_unit_interval cfg.accretion.XWsolid_dry
        @check_nonneg_finite cfg.accretion.XH2O_wet_wtpct
        @check_nonneg_finite cfg.accretion.XH2O_dry_wtpct
        @check_nonneg_finite cfg.accretion.XC_accreted_ppm
        @check_nonneg_finite cfg.accretion.XN_accreted_ppm
        @check_nonneg_finite cfg.accretion.XS_accreted_ppm
        @check_positive_finite cfg.accretion.stokes_number
        @check_positive_finite cfg.accretion.alpha_turbulence
        @check_nonneg_finite cfg.accretion.Sigma_peb_0
        @check_nonneg_finite cfg.accretion.Sigma_pl_0
        @check_positive_finite cfg.accretion.v_disp_kms
        valid_stage = Set([
            :constant_rate,
            :linear_radius,
            :exponential,
            :safronov,
            :pebble_bondi,
            :pebble_hill,
            :pebble_auto,
        ])
        cfg.accretion.stage1_mode in valid_stage || throw(
            ArgumentError(
                "stage1_mode must be one of $valid_stage, got :$(cfg.accretion.stage1_mode)",
            ),
        )
        cfg.accretion.stage2_mode in valid_stage || throw(
            ArgumentError(
                "stage2_mode must be one of $valid_stage, got :$(cfg.accretion.stage2_mode)",
            ),
        )
        cfg.accretion.stage3_mode in valid_stage || throw(
            ArgumentError(
                "stage3_mode must be one of $valid_stage, got :$(cfg.accretion.stage3_mode)",
            ),
        )
        @check_positive_finite cfg.accretion.f_onset
        @check_positive_finite cfg.accretion.f_iso
        (
            isnan(cfg.accretion.M_onset) ||
            (cfg.accretion.M_onset > 0.0 && isfinite(cfg.accretion.M_onset))
        ) || throw(
            ArgumentError(
                "M_onset must be NaN or > 0 and finite, got $(cfg.accretion.M_onset)"
            ),
        )
        (isnan(cfg.accretion.M_iso) || isfinite(cfg.accretion.M_iso)) ||
            throw(ArgumentError("M_iso must be NaN or finite, got $(cfg.accretion.M_iso)"))
        if !isnan(cfg.accretion.M_onset) &&
            !isnan(cfg.accretion.M_iso) &&
            cfg.accretion.M_iso > 0.0
            cfg.accretion.M_onset < cfg.accretion.M_iso || throw(
                ArgumentError(
                    "M_onset ($(cfg.accretion.M_onset)) must be < M_iso ($(cfg.accretion.M_iso))",
                ),
            )
        end
        (
            0.0 <= cfg.accretion.transition_width <= 0.5 &&
            isfinite(cfg.accretion.transition_width)
        ) || throw(
            ArgumentError(
                "transition_width must be in [0, 0.5] and finite, got $(cfg.accretion.transition_width)",
            ),
        )
    end

    if cfg.telescoping.active
        (
            0.0 < cfg.telescoping.r_threshold_fraction < 1.0 &&
            isfinite(cfg.telescoping.r_threshold_fraction)
        ) || throw(
            ArgumentError(
                "r_threshold_fraction must be in (0, 1) and finite, got $(cfg.telescoping.r_threshold_fraction)",
            ),
        )
        isodd(cfg.grid.Nx) || throw(
            ArgumentError(
                "Telescoping domain requires odd grid.Nx for symmetric centering, got $(cfg.grid.Nx)",
            ),
        )
        isodd(cfg.grid.Ny) || throw(
            ArgumentError(
                "Telescoping domain requires odd grid.Ny for symmetric centering, got $(cfg.grid.Ny)",
            ),
        )
        (
            cfg.telescoping.max_telescope_levels >= 1 &&
            cfg.telescoping.max_telescope_levels <= 30
        ) || throw(
            ArgumentError(
                "max_telescope_levels must be between 1 and 30, got $(cfg.telescoping.max_telescope_levels)",
            ),
        )
        (cfg.telescoping.buffer_markers_per_cell >= 1) || throw(
            ArgumentError(
                "buffer_markers_per_cell must be >= 1, got $(cfg.telescoping.buffer_markers_per_cell)",
            ),
        )
    end

    # Refractory checks
    @check_unit_interval cfg.refractory.f_refr_C
    @check_unit_interval cfg.refractory.f_refr_N
    @check_unit_interval cfg.refractory.f_refr_S
    @check_unit_interval cfg.refractory.f_refr_P
    @check_unit_interval cfg.refractory.f_refr_H
    @check_nonneg_finite cfg.refractory.T_pyrolysis_C
    @check_nonneg_finite cfg.refractory.T_dehydrate_H
    @check_nonneg_finite cfg.refractory.T_pyro_min
    if cfg.refractory.kinetics_active
        @check_positive_finite cfg.refractory.A_C
        @check_positive_finite cfg.refractory.Ea_C
        @check_positive_finite cfg.refractory.A_N
        @check_positive_finite cfg.refractory.Ea_N
        @check_positive_finite cfg.refractory.A_H
        @check_positive_finite cfg.refractory.Ea_H
        @check_nonneg_finite cfg.refractory.dh_pyro_C
        @check_nonneg_finite cfg.refractory.dh_pyro_N
        @check_nonneg_finite cfg.refractory.dh_pyro_H
    end

    # Redox checks
    if cfg.redox.active
        cfg.redox.reference in Set([:mantle, :crust]) || throw(
            ArgumentError(
                "redox.reference must be :mantle or :crust, got $(cfg.redox.reference)"
            ),
        )
        @check_finite cfg.redox.deltaIW_min
        @check_finite cfg.redox.deltaIW_max
        cfg.redox.deltaIW_min <= cfg.redox.deltaIW_max || throw(
            ArgumentError(
                "redox deltaIW_min ($(cfg.redox.deltaIW_min)) must be <= deltaIW_max ($(cfg.redox.deltaIW_max))",
            ),
        )
        @check_unit_interval cfg.redox.initial_x_ferric
        @check_unit_interval cfg.redox.w_graphite_threshold
    end

    # Volatile mixture checks
    @check_nonneg_finite cfg.volatile_mixture.T_eutectic_ammonia
    @check_nonneg_finite cfg.volatile_mixture.T_freeze_floor
    @check_nonneg_finite cfg.volatile_mixture.alpha_P
    @check_positive_finite cfg.volatile_mixture.P_ref
    @check_unit_interval cfg.volatile_mixture.X_ice_H2O
    @check_unit_interval cfg.volatile_mixture.X_ice_CO2
    @check_unit_interval cfg.volatile_mixture.X_ice_CO
    @check_unit_interval cfg.volatile_mixture.X_ice_CH4
    @check_unit_interval cfg.volatile_mixture.X_ice_NH3
    @check_unit_interval cfg.volatile_mixture.X_ice_N2
    @check_unit_interval cfg.volatile_mixture.X_ice_H2S
    @check_unit_interval cfg.volatile_mixture.X_ice_PH3
    if !(
        cfg.volatile_mixture.T_cond_H2O >= cfg.volatile_mixture.T_cond_NH3 &&
        cfg.volatile_mixture.T_cond_NH3 >= cfg.volatile_mixture.T_cond_CO2 &&
        cfg.volatile_mixture.T_cond_NH3 >= cfg.volatile_mixture.T_cond_H2S &&
        cfg.volatile_mixture.T_cond_CO2 >= cfg.volatile_mixture.T_cond_CH4 &&
        cfg.volatile_mixture.T_cond_H2S >= cfg.volatile_mixture.T_cond_CH4 &&
        cfg.volatile_mixture.T_cond_CH4 >= cfg.volatile_mixture.T_cond_PH3 &&
        cfg.volatile_mixture.T_cond_PH3 >= cfg.volatile_mixture.T_cond_CO &&
        cfg.volatile_mixture.T_cond_CO >= cfg.volatile_mixture.T_cond_N2
    )
        throw(
            ArgumentError(
                "Unphysical snowline ordering: condensation temperatures must satisfy T_cond_H2O >= T_cond_NH3 >= max(T_cond_CO2, T_cond_H2S) >= min(T_cond_CO2, T_cond_H2S) >= T_cond_CH4 >= T_cond_PH3 >= T_cond_CO >= T_cond_N2",
            ),
        )
    end

    # AtmosphereConfig validation
    if cfg.atmosphere.active
        @check_positive_finite cfg.atmosphere.kappa_ir_default
        cfg.atmosphere.mode in Set([:guillot, :grey, :isothermal]) || throw(
            ArgumentError(
                "atmosphere.mode must be one of :guillot, :grey, :isothermal, got $(cfg.atmosphere.mode)",
            ),
        )
        (0.0 <= cfg.atmosphere.albedo < 1.0 && isfinite(cfg.atmosphere.albedo)) || throw(
            ArgumentError(
                "atmosphere.albedo must be in [0, 1) and finite, got $(cfg.atmosphere.albedo)",
            ),
        )
        @check_positive_finite cfg.atmosphere.gamma_guillot
        @check_positive_finite cfg.atmosphere.T_skin_floor
        (0.0 < cfg.atmosphere.f_rec <= 1.0 && isfinite(cfg.atmosphere.f_rec)) || throw(
            ArgumentError(
                "atmosphere.f_rec must be in (0, 1] and finite, got $(cfg.atmosphere.f_rec)",
            ),
        )
        @check_positive_finite cfg.atmosphere.tau_boil
        for (sp, kap) in cfg.atmosphere.opacities
            (kap >= 0.0 && isfinite(kap)) ||
                throw(ArgumentError("opacity for $sp must be >= 0 and finite, got $kap"))
        end
    end

    # Magma ocean degassing validation
    if cfg.magma_degassing.active
        cfg.magma_degassing.mode in Set([:equilibrium, :dynamic_flux]) || throw(
            ArgumentError(
                "magma_degassing.mode must be :equilibrium or :dynamic_flux, got $(cfg.magma_degassing.mode)",
            ),
        )
        cfg.magma_degassing.nitrogen_law in Set([:dasgupta2022, :libourel2003]) || throw(
            ArgumentError(
                "magma_degassing.nitrogen_law must be :dasgupta2022 or :libourel2003, got $(cfg.magma_degassing.nitrogen_law)",
            ),
        )
        @check_unit_interval cfg.magma_degassing.F_melt_threshold
        @check_unit_interval cfg.magma_degassing.degas_depth_fraction
        (
            0.0 < cfg.magma_degassing.efficiency <= 1.0 &&
            isfinite(cfg.magma_degassing.efficiency)
        ) || throw(
            ArgumentError(
                "magma_degassing.efficiency must be in (0, 1], got $(cfg.magma_degassing.efficiency)",
            ),
        )
        @check_positive_finite cfg.magma_degassing.water_As
    end

    # EscapeConfig validation
    @check_positive_finite cfg.escape.epsilon_xuv
    @check_nonneg_finite cfg.escape.F_xuv_1au_sat
    @check_positive_finite cfg.escape.t_sat_yr
    @check_nonneg_finite cfg.escape.beta_xuv
    (cfg.escape.r_xuv_ratio >= 1.0 && isfinite(cfg.escape.r_xuv_ratio)) || throw(
        ArgumentError(
            "escape.r_xuv_ratio must be >= 1.0 and finite, got $(cfg.escape.r_xuv_ratio)",
        ),
    )
    _validate_spherical_flow(cfg)
    _warn_spherical_term_overshoot(cfg)
    _validate_porosity_config(cfg; validate_cf=false)
    _validate_boiling_config(cfg)

    return nothing
end

"""
Validate the `[boiling]` section and the heat of the reaction with liquid water.

# Arguments
- `cfg`: simulation configuration.

# Returns
- `nothing`

# Throws
- `ArgumentError`: unknown `boiling.mode`; `reaction.delta_H_liquid` given but not positive
  and finite. With boiling on also: `porosity.model = :henke2012` (dry pores);
  `reaction.delta_H_liquid` left out or not below `reaction.delta_H`; the lowest pressure of
  the mode (`boiling.pressure` or `geometry.psurface`) at or above the critical pressure, or
  so low that water boils before its ice is gone.
"""
function _validate_boiling_config(cfg::SimulationConfig)
    b = cfg.boiling
    b.mode in (:off, :rock_pressure, :fixed_pressure) || throw(
        ArgumentError(
            "boiling.mode must be :off, :rock_pressure or :fixed_pressure, got :$(b.mode)",
        ),
    )
    dH_liquid = cfg.reaction.delta_H_liquid
    isnan(dH_liquid) || @check_positive_finite dH_liquid "reaction.delta_H_liquid"
    b.mode === :off && return nothing

    cfg.porosity.model === :henke2012 && throw(
        ArgumentError(
            "porosity.model = henke2012 requires boiling.mode = \"off\"; its pores hold no water",
        ),
    )
    # A key that the file leaves out is NaN and fails here too
    dH_liquid < cfg.reaction.delta_H || throw(
        ArgumentError(
            "boiling.mode = :$(b.mode) needs reaction.delta_H_liquid (heat of the reaction with liquid water, J/mol; no default) below reaction.delta_H (heat with steam), got $dH_liquid and $(cfg.reaction.delta_H)",
        ),
    )
    name, p = if b.mode === :fixed_pressure
        "boiling.pressure", b.pressure
    else
        "geometry.psurface", cfg.geometry.psurface
    end
    T_ice_gone = hydration_temperature_threshold(cfg.thermodynamics)
    p_min = if T_ice_gone <= T_TRIPLE_WATER
        P_TRIPLE_WATER
    else
        water_vapour_pressure(min(T_ice_gone, T_CRITICAL_WATER))
    end
    p_min <= p < P_CRITICAL_WATER || throw(
        ArgumentError(
            "$name = $p Pa does not fit boiling water: it must be below the critical pressure ($P_CRITICAL_WATER Pa) and at least $p_min Pa, because liquid water needs the triple point pressure and its ice is gone at $T_ice_gone K",
        ),
    )
    return nothing
end

"""
Validate the fields of a `PorosityConfig` on their own, without the rest of the
configuration. `_validate_porosity_config`, `dry_porosity_update` and
`advance_marker_dry_porosity!` call it.

# Arguments
- `p`: porosity configuration.

# Returns
- `nothing`

# Throws
- `ArgumentError`: unknown model, `phi_init` outside [0, 1], `phi_cap` outside (0, 1),
  `grain_radius`, `T_sinter` or `n` not positive and finite, `A` or `E_act` negative or
  not finite.
"""
function _validate_porosity_fields(p::PorosityConfig)
    p.model in (:none, :henke2012) ||
        throw(ArgumentError("porosity.model must be :none or :henke2012, got $(p.model)"))
    @check_unit_interval p.phi_init "porosity.phi_init"
    (0.0 < p.phi_cap < 1.0) ||
        throw(ArgumentError("porosity.phi_cap must be in (0, 1), got $(p.phi_cap)"))
    @check_positive_finite p.grain_radius "porosity.grain_radius"
    @check_positive_finite p.T_sinter "porosity.T_sinter"
    @check_nonneg_finite p.A "porosity.A"
    @check_nonneg_finite p.E_act "porosity.E_act"
    @check_positive_finite p.n "porosity.n"
    return nothing
end

"""
Validate the metal properties that every rock with metal needs, whether the metal moves or not.

# Arguments
- `cfg`: simulation configuration.

# Returns
- `nothing`

# Throws
- `ArgumentError`: if `Xfe_bulk` is not in [0, 1], if a density, the conductivity, the heat
  capacity or the melting range of the metal is not positive and finite, or if its heat of fusion,
  its share of sulfur or the law of its liquid density is not valid.
"""
function _validate_metal_of_rock(cfg::SimulationConfig)
    cf = cfg.coreformation
    has_rock_mix(cfg) || @check_unit_interval cf.Xfe_bulk "coreformation.Xfe_bulk"
    @check_positive_finite cf.rho_metal "coreformation.rho_metal"
    @check_positive_finite cf.rho_metal_solid "coreformation.rho_metal_solid"
    @check_positive_finite cf.k_metal "coreformation.k_metal"
    @check_positive_finite cf.rhocp_metal "coreformation.rhocp_metal"
    @check_positive_finite cf.T_eutectic "coreformation.T_eutectic"
    @check_positive_finite cf.dT_metal "coreformation.dT_metal"
    @check_nonneg_finite cf.L_metal "coreformation.L_metal"
    (0.0 <= cf.sulfur_fraction <= 0.40) || throw(
        ArgumentError("sulfur_fraction must be in [0, 0.40], got $(cf.sulfur_fraction)")
    )
    cf.metal_density_mode in (:sanloup2000, :morard2014, :constant) || throw(
        ArgumentError(
            "metal_density_mode must be :sanloup2000, :morard2014, or :constant, " *
            "got $(cf.metal_density_mode)",
        ),
    )
    return nothing
end

"""
Validate the `[coreformation]` section and its cross-section preconditions.

# Arguments
- `cfg`: simulation configuration.

# Returns
- `nothing`

# Throws
- `ArgumentError`: if a metal property of rock with metal ([`has_metal`](@ref)) or an active
  `[coreformation]` field is outside its physical domain,
  `T_eutectic >= melting.T_solidus[1]` with percolation active, or `melting.active = false`
  with settling active.
"""
function _validate_coreformation_config(cfg::SimulationConfig)
    cf = cfg.coreformation
    has_metal(cfg) && _validate_metal_of_rock(cfg)
    _validate_rock_mix(cfg)
    if cf.percolation_active || cf.settling_active
        (isfinite(cf.rho_metal) && cf.rho_metal > cfg.materials.rhosolidm[1]) || throw(
            ArgumentError(
                "rho_metal ($(cf.rho_metal)) must be finite and exceed silicate rock density ($(cfg.materials.rhosolidm[1]))",
            ),
        )
        (isfinite(cf.rho_metal_solid) && cf.rho_metal_solid > cf.rho_metal) || throw(
            ArgumentError(
                "rho_metal_solid ($(cf.rho_metal_solid)) must be finite and > rho_metal ($(cf.rho_metal))",
            ),
        )
        @check_positive_finite cf.eta_metal
        (has_rock_mix(cfg) || 0.0 <= cf.Xfe_bulk <= cf.phi_pack) || throw(
            ArgumentError(
                "Xfe_bulk must be in [0, phi_pack] ($([0, cf.phi_pack])), got $(cf.Xfe_bulk)",
            ),
        )
        (0.0 < cf.phi_pack <= 1.0) ||
            throw(ArgumentError("phi_pack must be in (0, 1], got $(cf.phi_pack)"))
        (0.0 <= cf.phi_residual <= cf.phi_crit_perc < cf.phi_pack) || throw(
            ArgumentError(
                "phi_residual ($(cf.phi_residual)) must be <= phi_crit_perc ($(cf.phi_crit_perc)) < phi_pack ($(cf.phi_pack))",
            ),
        )
        (0.0 < cf.phi0 < 1.0) ||
            throw(ArgumentError("phi0 must be in (0, 1), got $(cf.phi0)"))
        (0.0 <= cf.F_settle_start <= cf.F_perc_end <= 1.0) || throw(
            ArgumentError(
                "F_settle_start ($(cf.F_settle_start)) must be <= F_perc_end ($(cf.F_perc_end)) in [0, 1]",
            ),
        )
        (0.0 < cf.cfl_settling <= 1.0) ||
            throw(ArgumentError("cfl_settling must be in (0, 1], got $(cf.cfl_settling)"))
        cf.max_subcycles > 0 ||
            throw(ArgumentError("max_subcycles must be > 0, got $(cf.max_subcycles)"))
        cf.droplet_size_mode in
        Set([:fixed, :capillary_mean, :bond_mean, :weber_mean, :weber_turbulent]) || throw(
            ArgumentError(
                "droplet_size_mode must be one of :fixed, :capillary_mean, :bond_mean, :weber_mean, :weber_turbulent, got $(cf.droplet_size_mode)",
            ),
        )
        @check_positive_finite cf.droplet_diameter_fixed
        @check_positive_finite cf.sigma_metal_silicate
        @check_positive_finite cf.We_crit
        @check_nonneg_finite cf.hindered_exponent
        @check_positive_finite cf.droplet_radius_min
        cf.droplet_radius_max > cf.droplet_radius_min || throw(
            ArgumentError(
                "droplet_radius_max ($(cf.droplet_radius_max)) must exceed droplet_radius_min ($(cf.droplet_radius_min))",
            ),
        )
        @check_positive_finite cf.settling_drhog_floor
        @check_positive_finite cf.g_acc_floor_settling
        @check_positive_finite cf.v_rel_floor
    end

    if cf.percolation_active
        metal_melting_onset(cfg) < cfg.melting.T_solidus[1] || throw(
            ArgumentError(
                "T_eutectic ($(metal_melting_onset(cfg))) must be below silicate solidus ($(cfg.melting.T_solidus[1])) for percolation",
            ),
        )
        @check_positive_finite cf.k_metal_ref
        @check_nonneg_finite cf.perm_exponent
    end

    (!cf.settling_active || cfg.melting.active) || throw(
        ArgumentError(
            "settling_active requires melting.active = true for silicate melt fraction"
        ),
    )
    return nothing
end

"""
Validate `[metal_partition]` configuration parameters and model choices.

# Arguments
- `cfg::SimulationConfig`: Simulation configuration.

# Returns
- `nothing`

# Throws
- `ArgumentError`: If any `[metal_partition]` parameter or model name is out of range.
"""
function _validate_metal_partition_config(cfg::SimulationConfig)
    mp = cfg.metal_partition
    if mp.active
        if !cfg.volatiles.active
            throw(
                ArgumentError(
                    "MetalPartitionConfig active=true requires VolatilesConfig active=true (enable [volatiles] active = true).",
                ),
            )
        end
        if !cfg.coreformation.percolation_active && !cfg.coreformation.settling_active
            @warn "MetalPartitionConfig active=true without coreformation percolation_active or settling_active: metal volatile segregation transport will remain inactive."
        end
    end
    @check_positive_finite mp.D_min
    (mp.D_max >= mp.D_min && isfinite(mp.D_max)) ||
        throw(ArgumentError("D_max must be >= D_min and finite, got $(mp.D_max)"))
    @check_unit_interval mp.equilibration_rate
    @check_unit_interval mp.core_radius_fraction
    @check_unit_interval mp.phi_core_threshold
    @check_nonneg_finite mp.D_H_const
    @check_nonneg_finite mp.D_C_const
    @check_nonneg_finite mp.D_N_const
    @check_nonneg_finite mp.D_S_const
    @check_nonneg_finite mp.initial_metal_h_ppm
    @check_nonneg_finite mp.initial_metal_c_ppm
    @check_nonneg_finite mp.initial_metal_n_ppm
    @check_nonneg_finite mp.initial_metal_s_ppm
    (isfinite(mp.silicate_nbot) && 0.0 <= mp.silicate_nbot <= 4.0) || throw(
        ArgumentError(
            "silicate_nbot must be finite and in [0, 4], got $(mp.silicate_nbot)"
        ),
    )
    (isfinite(mp.alloy_ni_wt) && 0.0 <= mp.alloy_ni_wt <= 0.60) || throw(
        ArgumentError("alloy_ni_wt must be finite and in [0, 0.60], got $(mp.alloy_ni_wt)"),
    )
    mp.model_carbon in (:constant, :li2016, :chi2014, :blanchard2022) || throw(
        ArgumentError(
            "model_carbon must be :constant, :li2016, :chi2014, or :blanchard2022, got :$(mp.model_carbon)",
        ),
    )
    mp.model_nitrogen in (:constant, :shi2022, :grewal2021, :grewal2019b) || throw(
        ArgumentError(
            "model_nitrogen must be :constant, :shi2022, :grewal2021, or :grewal2019b, got :$(mp.model_nitrogen)",
        ),
    )
    mp.model_hydrogen in (:constant, :tagawa2021, :malavergne2019, :clesi2018) || throw(
        ArgumentError(
            "model_hydrogen must be :constant, :tagawa2021, :malavergne2019, or :clesi2018, got :$(mp.model_hydrogen)",
        ),
    )
    mp.model_sulfur in (:constant, :boujibar2014, :suer2017) || throw(
        ArgumentError(
            "model_sulfur must be :constant, :boujibar2014, or :suer2017, got :$(mp.model_sulfur)",
        ),
    )
    return nothing
end

"""
Validate the `[porosity]` section and the processes that `model = :henke2012` excludes.

# Arguments
- `cfg`: simulation configuration.

# Keyword Arguments
- `validate_cf::Bool=true`: Whether to call `_validate_coreformation_config(cfg)` when core
  formation is active.

# Returns
- `nothing`

# Throws
- `ArgumentError`: unknown model, a field outside its domain
  (`_validate_porosity_fields`), or henke2012 together with
  reaction, venting, hydrothermal convection, accretion, telescoping, volatiles, pyrolysis
  kinetics, magma transport, magma degassing, metal partitioning, redox, accessory phase
  tracking, a volatile ice mixture, hydrofracture (`poroelasticity.hydrofracture`), an
  invalid `[coreformation]` configuration, `porosity.T_sinter >= coreformation.T_eutectic` or
  initial rock temperature `>= coreformation.T_eutectic` when core formation is active, an
  out-of-range `Xfe_bulk` or `rho_metal` when `thermodynamics.hr_fe` is active, a hydrous rock
  (`materials.XWsolidm_init[1:2]` not 0), `poroelasticity.phimin` outside (0, 1e-3],
  a Stokes-Darcy solver other than the direct one (`solver.hydromech_solver = :direct`), or a
  `materials.kphim0` entry that is not positive and finite, or a water porosity whose
  Darcy resistance η_f / k(φ_min) is not finite (`_dry_water_resistances`).
"""
function _validate_porosity_config(cfg::SimulationConfig; validate_cf::Bool=true)
    p = cfg.porosity
    _validate_porosity_fields(p)
    p.model === :henke2012 || return nothing
    for (name, on) in (
        ("reaction.active", cfg.reaction.active),
        ("venting.active", cfg.venting.active),
        ("hydrothermal.active", cfg.hydrothermal.active),
        ("accretion.active", cfg.accretion.active),
        ("telescoping.active", cfg.telescoping.active),
        ("volatiles.active", cfg.volatiles.active),
        (
            "refractory.kinetics_active",
            cfg.refractory.active && cfg.refractory.kinetics_active,
        ),
        ("magma_transport.active", cfg.magma_transport.active),
        ("magma_degassing.active", cfg.magma_degassing.active),
        ("metal_partition.active", cfg.metal_partition.active),
        ("phase_tracking.active", cfg.phase_tracking.active),
        ("volatile_mixture.active", cfg.volatile_mixture.active),
        ("redox.active", cfg.redox.active),
        ("poroelasticity.hydrofracture", cfg.poroelasticity.hydrofracture),
    )
        on && throw(
            ArgumentError(
                "porosity.model = henke2012 requires $name = false; the dry porosity is not coupled to it",
            ),
        )
    end
    if cfg.output.track_water_rock_ratio
        @warn "output.track_water_rock_ratio = true has no pore-water flux under porosity.model = :henke2012; WR_flux_m remains 0.0"
    end
    if cfg.coreformation.percolation_active || cfg.coreformation.settling_active
        validate_cf && _validate_coreformation_config(cfg)
        t_eut = metal_melting_onset(cfg)
        p.T_sinter < t_eut || throw(
            ArgumentError(
                "porosity.model = henke2012 with core formation requires porosity.T_sinter < $t_eut K (coreformation.T_eutectic, or the eutectic of iron and FeS with rock_mix) so sintering starts before metal melting; got $(p.T_sinter)",
            ),
        )
        tkm0 = cfg.materials.tkm0
        all(t -> isfinite(t) && t < t_eut, tkm0[1:2]) || throw(
            ArgumentError(
                "porosity.model = henke2012 with core formation requires initial rock temperatures materials.tkm0[1:2] < $t_eut K (coreformation.T_eutectic, or the eutectic of iron and FeS with rock_mix) so sintering starts before metal melting; got $(tkm0[1]), $(tkm0[2])",
            ),
        )
    end
    if cfg.thermodynamics.hr_fe
        cf = cfg.coreformation
        (has_rock_mix(cfg) || 0.0 <= cf.Xfe_bulk <= 1.0) || throw(
            ArgumentError(
                "porosity.model = henke2012 with thermodynamics.hr_fe requires coreformation.Xfe_bulk in [0, 1]; got $(cf.Xfe_bulk)",
            ),
        )
        (isfinite(cf.rho_metal) && cf.rho_metal > 0.0) || throw(
            ArgumentError(
                "porosity.model = henke2012 with thermodynamics.hr_fe requires positive finite coreformation.rho_metal; got $(cf.rho_metal)",
            ),
        )
    end
    # The matrix-free operator has no rows for dry material (keyword dry_nodes); the
    # Krylov solver has no tested convergence with them
    cfg.solver.hydromech_solver === :direct || throw(
        ArgumentError(
            "porosity.model = henke2012 requires solver.hydromech_solver = :direct; got :$(cfg.solver.hydromech_solver)",
        ),
    )
    xw = cfg.materials.XWsolidm_init
    (iszero(xw[1]) && iszero(xw[2])) || throw(
        ArgumentError(
            "porosity.model = henke2012 requires dry rock, materials.XWsolidm_init = [0, 0, NaN]; got $(xw[1]), $(xw[2])",
        ),
    )
    # Rock keeps the water porosity phimin, which the adiabatic heating still uses; at
    # most 1e-3 keeps rock dense there
    phimin = cfg.poroelasticity.phimin
    0.0 < phimin <= 1.0e-3 || throw(
        ArgumentError(
            "porosity.model = henke2012 requires 0 < poroelasticity.phimin <= 1e-3; got $phimin",
        ),
    )
    # The solve holds no water, but the marker properties still divide by k(phimin)
    for (t, k) in enumerate(cfg.materials.kphim0)
        (isfinite(k) && k > 0.0) || throw(
            ArgumentError(
                "porosity.model = henke2012 requires materials.kphim0[$t] > 0 and finite; got $k",
            ),
        )
    end
    for (t, r) in enumerate(_dry_water_resistances(cfg))
        isfinite(r) || throw(
            ArgumentError(
                "porosity.model = henke2012 requires a finite Darcy resistance eta_f / k(phimin) of material $t; got $r (raise materials.kphim0[$t] or poroelasticity.phimin)",
            ),
        )
    end
    return nothing
end

"""
Return effective pore-fluid liquidus (melting threshold) temperature [K] from `SimulationConfig`.

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `T_melt_eff`: Effective pore-fluid liquidus temperature [K].
"""
@inline function effective_fluid_melting_temperature(cfg::SimulationConfig)::Float64
    return effective_fluid_melting_temperature(cfg.thermodynamics)
end

"""
Return effective surface cryogenic ice-sealing temperature [K] for venting boundaries.

When `cfg.thermodynamics.brine_freezing_active` is `true`, returns
`min(cfg.venting.t_freeze, effective_fluid_melting_temperature(cfg.thermodynamics))` so
liquid sub-zero pore brines are not sealed as frozen ice above the brine liquidus while any
lower user-specified `venting.t_freeze` remains preserved (at `w_salt_brine = 0.0`, this
aligns the surface seal with `tmfluidphase`, `273.0 K` by default, and stays continuous for
`w_salt_brine >= 0`).

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `t_freeze_eff`: Effective surface venting ice-sealing temperature [K].
"""
@inline function effective_venting_freeze_temperature(cfg::SimulationConfig)::Float64
    th = cfg.thermodynamics
    tf = Float64(cfg.venting.t_freeze)
    th.brine_freezing_active || return tf
    return min(tf, effective_fluid_melting_temperature(th))
end

"""
Validate saline-brine freezing-point depression parameters on `ThermalConfig`.

$(SIGNATURES)

# Arguments
- `cfg`: Simulation configuration (`SimulationConfig`).

# Returns
- `Nothing`.

# Throws
- `ArgumentError`: If `w_salt_brine` is outside `[0, 1]`, `w_eutectic_brine` is outside `(0, 1)`,
  `T_eutectic_brine <= 0`, or `T_eutectic_brine > tmfluidphase` when `brine_freezing_active` is `true`.
"""
function _validate_brine_config(cfg::SimulationConfig)::Nothing
    th = cfg.thermodynamics
    @check_unit_interval th.w_salt_brine
    @check_positive_finite th.T_eutectic_brine
    (isfinite(th.w_eutectic_brine) && 0.0 < th.w_eutectic_brine < 1.0) || throw(
        ArgumentError(
            "thermodynamics.w_eutectic_brine must be finite and in (0, 1), got $(th.w_eutectic_brine)",
        ),
    )
    if th.brine_freezing_active
        th.T_eutectic_brine <= th.tmfluidphase || throw(
            ArgumentError(
                "thermodynamics.T_eutectic_brine ($(th.T_eutectic_brine)) must be <= tmfluidphase ($(th.tmfluidphase)) when brine_freezing_active is true",
            ),
        )
        if cfg.volatile_mixture.active && cfg.volatile_mixture.X_ice_NH3 > 0.0
            @warn "thermodynamics.brine_freezing_active and volatile_mixture.active (X_ice_NH3 > 0) are both enabled; 2-D pore-ice melting uses the ThermalConfig saline-brine liquidus while volatile_mixture.X_ice_NH3 stays decoupled"
        end
        if cfg.hydrothermal.active &&
            effective_fluid_melting_temperature(th) < cfg.hydrothermal.T_surface_ref
            @warn "thermodynamics.brine_freezing_active lowers the pore-fluid liquidus below hydrothermal.T_surface_ref ($(cfg.hydrothermal.T_surface_ref) K); subgrid Nusselt enhancement remains referenced to hydrothermal.T_surface_ref unless lowered explicitly"
        end
    elseif th.w_salt_brine > 0.0
        @warn "thermodynamics.w_salt_brine = $(th.w_salt_brine) > 0 has no effect while thermodynamics.brine_freezing_active is false"
    end
    return nothing
end

"""
Largest Darcy resistance η_f / k(φ_min) [Pa s m⁻²] that the markers of mantle, crust and
sticky air (`tm` = 1, 2, 3) can take at the water porosity φ_min
(`poroelasticity.phimin`): `ηᶠcur_inv_kᵠ` of `materials.kphim0[t]` with the largest water
viscosity of the material, `materials.etafluidm[t]` (ice, air) or the liquid value just
above `effective_fluid_melting_temperature(cfg)` (`compute_fluid_viscosity` falls with T). An
underflowing k or an overflowing geometric factor gives `Inf`.

# Arguments
- `cfg`: simulation configuration.

# Returns
- `NTuple{3,Float64}`: the resistances [Pa s m⁻²].

# Throws
- `DomainError`: from `ηᶠcur_inv_kᵠ` for `phimin` outside (0, 1), `phim0` outside
  (0, 1), a `kphim0` that is not positive or a negative viscosity.
"""
function _dry_water_resistances(cfg::SimulationConfig)
    th = cfg.thermodynamics
    tm_eff = effective_fluid_melting_temperature(th)
    phimin = cfg.poroelasticity.phimin
    return ntuple(3) do t
        eta_f = cfg.materials.etafluidm[t]
        eta_liquid = compute_fluid_viscosity(
            nextfloat(tm_eff),
            t;
            mode=th.fluid_viscosity_mode,
            eta0=th.fluid_viscosity_eta0,
            eta_ice=eta_f,
            eta_air=eta_f,
            Ea=th.fluid_viscosity_Ea,
            T0=th.fluid_viscosity_T0,
            tmfluidphase=tm_eff,
        )
        return ηᶠcur_inv_kᵠ(
            cfg.materials.kphim0[t], phimin, max(eta_f, eta_liquid); phim0=th.phim0
        )
    end
end

@inline function _is_removed_config_field(::Type{MeltingConfig}, k::AbstractString)::Bool
    return k == "latent_heat_mode"
end
@inline function _is_removed_config_field(::Type{VolatilesConfig}, k::AbstractString)::Bool
    return k in (
        "h2_active",
        "h2_law",
        "t_organic_devol",
        "dt_organic_devol",
        "organic_n_initial_ppm",
        "melt_feo_wtpct",
        "x_sio2",
        "x_al2o3",
        "x_tio2",
    )
end
@inline function _is_removed_config_field(::Type{RedoxConfig}, k::AbstractString)::Bool
    return k == "venting_redox"
end
@inline function _is_removed_config_field(::Type{AtmosphereConfig}, k::AbstractString)::Bool
    return k in ("kappa_vis_default", "b_diff_ref")
end
@inline function _is_removed_config_field(
    ::Type{TelescopingConfig}, k::AbstractString
)::Bool
    return k == "target_radius"
end
@inline function _is_removed_config_field(
    ::Type{MagmaOceanDegassingConfig}, k::AbstractString
)::Bool
    return k == "crystallization_degassing"
end
@inline function _is_removed_config_field(::Type, ::AbstractString)::Bool
    return false
end

"""
What a TOML value lacks to fill a field: a list or a table for a field of that kind, a number for
a number (a single `Float64` also takes the text of one, as "1.0e3"), a text for a `Symbol`. In a
list or a table each entry counts.

# Arguments
- `val`: value from the file.
- `ftype`: type of the field.

# Returns
- `"a list"`, `"a table"`, `"a number"` or `"a text"` when `val` or one of its entries is something
  else, else `nothing`.
"""
function _missing_toml_type(val, ftype::Type)::Union{Nothing,String}
    ftype <: AbstractArray && !(val isa AbstractArray) && return "a list"
    ftype <: AbstractDict && !(val isa AbstractDict) && return "a table"
    ftype <: AbstractFloat && val isa AbstractString && return nothing
    in_container = ftype <: Union{AbstractArray,AbstractDict}
    wanted, entries = in_container ? (valtype(ftype), values(val)) : (ftype, (val,))
    if wanted === Symbol
        return all(x -> x isa Union{AbstractString,Symbol}, entries) ? nothing : "a text"
    elseif wanted <: Real && wanted !== Bool
        return all(x -> x isa Real && !(x isa Bool), entries) ? nothing : "a number"
    end
    return nothing
end

"""
Helper function to convert TOML-parsed dictionary into a typed struct with defaults.
"""
function _dict_to_struct(::Type{T}, d::Dict{String,Any}, defaults::T) where {T}
    # Check for removed, unknown, or misspelled keys
    for k in keys(d)
        if _is_removed_config_field(T, k)
            if T === MagmaOceanDegassingConfig && k == "crystallization_degassing"
                throw(
                    ArgumentError(
                        "crystallization_degassing has been removed; saturation is evaluated in the melt frame",
                    ),
                )
            end
            throw(
                ArgumentError(
                    "Configuration key '$k' in [$(nameof(T))] is a removed key and is not supported.",
                ),
            )
        end
        if !hasfield(T, Symbol(k))
            throw(
                ArgumentError("Unknown configuration key '$k' in [$(nameof(T))] section.")
            )
        end
    end

    kwargs = Dict{Symbol,Any}()
    for fname in fieldnames(T)
        sname = String(fname)
        ftype = fieldtype(T, fname)
        if haskey(d, sname)
            val = d[sname]
            need = _missing_toml_type(val, ftype)
            need === nothing || throw(
                ArgumentError("Field '$sname' in [$(nameof(T))] needs $need, got $val")
            )
            if ftype <: SVector
                expected_len = length(ftype)
                if length(val) != expected_len
                    throw(
                        ArgumentError(
                            "Field '$sname' in [$(nameof(T))] must have exactly $expected_len elements, got $(val)",
                        ),
                    )
                end
                kwargs[fname] = SVector{expected_len,eltype(ftype)}(val)
            elseif ftype <: Real && !(val isa ftype)
                if val isa AbstractString && ftype <: AbstractFloat
                    parsed = tryparse(ftype, val)
                    if parsed !== nothing
                        kwargs[fname] = parsed
                    else
                        throw(
                            ArgumentError(
                                "Cannot parse string '$val' as $ftype for field '$sname'"
                            ),
                        )
                    end
                else
                    kwargs[fname] = convert(ftype, val)
                end
            elseif ftype === Symbol && val isa AbstractString
                kwargs[fname] = Symbol(val)
            elseif ftype === Vector{Symbol} && val isa AbstractVector
                kwargs[fname] = [Symbol(x) for x in val]
            elseif ftype === Vector{Float64} && val isa AbstractVector
                kwargs[fname] = Float64[x for x in val]
            elseif ftype <: AbstractDict && val isa AbstractDict
                K = keytype(ftype)
                V = valtype(ftype)
                kwargs[fname] = Dict{K,V}(
                    (K === Symbol ? Symbol(k) : convert(K, k)) => convert(V, v) for
                    (k, v) in val
                )
            else
                kwargs[fname] = val
            end
        else
            kwargs[fname] = getfield(defaults, fname)
        end
    end
    return T(; kwargs...)
end

const VALID_SECTIONS = (
    "grid",
    "geometry",
    "time",
    "solver",
    "poroelasticity",
    "thermodynamics",
    "reaction",
    "boiling",
    "materials",
    "output",
    "disk",
    "melting",
    "venting",
    "volatiles",
    "retention",
    "escape",
    "coreformation",
    "rock_mix",
    "metal_partition",
    "phase_tracking",
    "hydrothermal",
    "accretion",
    "telescoping",
    "porosity",
    "refractory",
    "volatile_mixture",
    "atmosphere",
    "magma_transport",
    "redox",
    "magma_degassing",
    "mpi",
)

"""
Couple `EscapeConfig` radius, exobase radius, and bulk planet mass cubically to `r_new` when unoverridden.

$(SIGNATURES)

# Arguments
- `base_esc`: Existing `EscapeConfig` struct before geometry propagation.
- `r_new`: Updated planet radius `geometry.rplanet` [m].
- `r_old`: Previous planet radius `geometry.rplanet` [m].

# Keyword Arguments
- `has_R`: Whether `escape.R_planet` was explicitly specified.
- `has_R_exo`: Whether `escape.R_exobase` was explicitly specified.
- `has_M`: Whether `escape.M_planet` was explicitly specified.
- `r_esc_explicit`: Explicit `escape.R_planet` value [m] when `has_R == true`.

# Returns
- `EscapeConfig`: Coupled escape configuration with self-consistent radius, exobase, and mass.
"""
function _couple_escape_planet_geometry(
    base_esc::EscapeConfig,
    r_new::Real,
    r_old::Real;
    has_R::Bool=false,
    has_R_exo::Bool=false,
    has_M::Bool=false,
    r_esc_explicit::Union{Nothing,Real}=nothing,
    m_override::Union{Nothing,Real}=nothing,
)::EscapeConfig
    r_new_f = Float64(r_new)
    r_old_f = Float64(r_old)
    if (
            isapprox(r_new_f, r_old_f; rtol=1.0e-12, atol=0.0) &&
            r_esc_explicit === nothing &&
            (has_M || m_override === nothing)
        ) ||
        r_new_f <= 0.0 ||
        r_old_f <= 0.0
        return base_esc
    end
    R_p = if has_R && r_esc_explicit !== nothing
        Float64(r_esc_explicit)
    elseif !has_R && isapprox(base_esc.R_planet, r_old_f; rtol=1.0e-12, atol=0.0)
        r_new_f
    else
        base_esc.R_planet
    end
    R_exo = if !has_R_exo
        if isapprox(base_esc.R_exobase, base_esc.R_planet; rtol=1.0e-12, atol=0.0)
            R_p
        else
            max(R_p, base_esc.R_exobase)
        end
    else
        base_esc.R_exobase
    end
    def_esc = EscapeConfig()
    def_M_scaled = if base_esc.R_planet > 0.0
        def_esc.M_planet * (base_esc.R_planet / def_esc.R_planet)^3
    else
        def_esc.M_planet
    end
    M_p = if !has_M && m_override !== nothing
        Float64(m_override)
    elseif !has_M &&
        base_esc.R_planet > 0.0 &&
        isapprox(base_esc.M_planet, def_M_scaled; rtol=1.0e-12)
        base_esc.M_planet * (R_p / base_esc.R_planet)^3
    else
        base_esc.M_planet
    end
    return EscapeConfig(;
        active=base_esc.active,
        M_planet=M_p,
        R_planet=R_p,
        T_exobase=base_esc.T_exobase,
        R_exobase=R_exo,
        species=base_esc.species,
        multi_species=base_esc.multi_species,
        species_list=base_esc.species_list,
        gamma=base_esc.gamma,
        hydrodynamic=base_esc.hydrodynamic,
        xuv_driven=base_esc.xuv_driven,
        epsilon_xuv=base_esc.epsilon_xuv,
        F_xuv_1au_sat=base_esc.F_xuv_1au_sat,
        t_sat_yr=base_esc.t_sat_yr,
        beta_xuv=base_esc.beta_xuv,
        r_xuv_ratio=base_esc.r_xuv_ratio,
        tidal_correction=base_esc.tidal_correction,
    )
end

"""
Parse `[accretion]` and `[escape]` configuration sections with seed-planet geometry coupling.

$(SIGNATURES)

# Arguments
- `parsed`: Parsed TOML dictionary.
- `def`: Default `SimulationConfig`.
- `geom`: Parsed `GeometryConfig`.

# Returns
- `Tuple{AccretionConfig,EscapeConfig}`: `(acc, esc)`.
"""
function _parse_accretion_and_escape_configs(
    parsed::AbstractDict, def::SimulationConfig, geom::GeometryConfig
)::Tuple{AccretionConfig,EscapeConfig}
    acc = if haskey(parsed, "accretion")
        _dict_to_struct(AccretionConfig, parsed["accretion"], def.accretion)
    else
        def.accretion
    end
    r_eff = acc.active ? acc.R_initial : geom.rplanet
    m_acc_ovr = (acc.active && acc.M_initial > 0.0) ? acc.M_initial : nothing
    esc = if haskey(parsed, "escape")
        parsed_esc = parsed["escape"]
        r_esc_raw = get(parsed_esc, "R_planet", nothing)
        def_esc = _couple_escape_planet_geometry(
            def.escape,
            r_eff,
            def.geometry.rplanet;
            has_R=haskey(parsed_esc, "R_planet"),
            has_R_exo=haskey(parsed_esc, "R_exobase"),
            has_M=haskey(parsed_esc, "M_planet"),
            r_esc_explicit=(r_esc_raw isa Real ? r_esc_raw : nothing),
            m_override=m_acc_ovr,
        )
        _dict_to_struct(EscapeConfig, parsed_esc, def_esc)
    else
        _couple_escape_planet_geometry(
            def.escape, r_eff, def.geometry.rplanet; m_override=m_acc_ovr
        )
    end
    return (acc, esc)
end

"""
Loads, merges, and validates a `SimulationConfig` from a TOML file or string.

$(SIGNATURES)

# Arguments
- `source`: File path to `.toml` file, or raw TOML string.

# Returns
- `cfg::SimulationConfig`: Validated configuration struct.
"""
function load_config(source::AbstractString)::SimulationConfig
    has_newlines = occursin('\n', source)
    # Resolve file path: direct path or relative to Erebus package root
    resolved_path = if !has_newlines && isfile(source)
        source
    elseif !has_newlines && isfile(joinpath(@__DIR__, "..", source))
        normpath(joinpath(@__DIR__, "..", source))
    else
        nothing
    end

    parsed = if resolved_path !== nothing
        TOML.parsefile(resolved_path)
    elseif endswith(source, ".toml")
        throw(SystemError("opening configuration file: '$source'", 2))
    else
        TOML.parse(source)
    end

    if haskey(parsed, "base") || haskey(parsed, "ensemble")
        throw(
            ArgumentError(
                "Found ensemble section in configuration; use 'load_ensemble_config' to load ensemble sweep specifications.",
            ),
        )
    end

    for sec in keys(parsed)
        if sec ∉ VALID_SECTIONS
            throw(ArgumentError("Unknown section '[$sec]' in configuration."))
        end
    end

    def = default_config()

    grid = if haskey(parsed, "grid")
        _dict_to_struct(GridConfig, parsed["grid"], def.grid)
    else
        def.grid
    end
    geom = if haskey(parsed, "geometry")
        parsed_geom = parsed["geometry"]
        sm_raw = get(parsed_geom, "spherical_metric", nothing)
        def_geom =
            if !haskey(parsed_geom, "spherical_flow") &&
                (sm_raw isa Bool || (sm_raw isa Integer && sm_raw in (0, 1)))
                sm_bool = Bool(sm_raw)
                g0 = def.geometry
                GeometryConfig(;
                    rplanet=g0.rplanet,
                    rcrust=g0.rcrust,
                    xcenter=g0.xcenter,
                    ycenter=g0.ycenter,
                    psurface=g0.psurface,
                    spherical_metric=sm_bool,
                    spherical_flow=sm_bool,
                    metric_regularization_cells=g0.metric_regularization_cells,
                    gravity_mode=g0.gravity_mode,
                    gravity_nr_factor=g0.gravity_nr_factor,
                )
            else
                def.geometry
            end
        _dict_to_struct(GeometryConfig, parsed_geom, def_geom)
    else
        def.geometry
    end
    time = if haskey(parsed, "time")
        _dict_to_struct(TimeConfig, parsed["time"], def.time)
    else
        def.time
    end
    solv = if haskey(parsed, "solver")
        _dict_to_struct(SolverConfig, parsed["solver"], def.solver)
    else
        def.solver
    end
    poro = if haskey(parsed, "poroelasticity")
        _dict_to_struct(PoroelasticConfig, parsed["poroelasticity"], def.poroelasticity)
    else
        def.poroelasticity
    end
    therm = if haskey(parsed, "thermodynamics")
        _dict_to_struct(ThermalConfig, parsed["thermodynamics"], def.thermodynamics)
    else
        def.thermodynamics
    end
    react = if haskey(parsed, "reaction")
        _dict_to_struct(ReactionConfig, parsed["reaction"], def.reaction)
    else
        def.reaction
    end
    boil = if haskey(parsed, "boiling")
        _dict_to_struct(BoilingConfig, parsed["boiling"], def.boiling)
    else
        def.boiling
    end
    mat = if haskey(parsed, "materials")
        _dict_to_struct(MaterialConfig, parsed["materials"], def.materials)
    else
        def.materials
    end
    out = if haskey(parsed, "output")
        _dict_to_struct(OutputConfig, parsed["output"], def.output)
    else
        def.output
    end
    dsk = if haskey(parsed, "disk")
        _dict_to_struct(DiskConfig, parsed["disk"], def.disk)
    else
        def.disk
    end
    melt = if haskey(parsed, "melting")
        _dict_to_struct(MeltingConfig, parsed["melting"], def.melting)
    else
        def.melting
    end
    vent = if haskey(parsed, "venting")
        _dict_to_struct(VentingConfig, parsed["venting"], def.venting)
    else
        def.venting
    end
    vol = if haskey(parsed, "volatiles")
        _dict_to_struct(VolatilesConfig, parsed["volatiles"], def.volatiles)
    else
        def.volatiles
    end
    ret = if haskey(parsed, "retention")
        _dict_to_struct(RetentionConfig, parsed["retention"], def.retention)
    else
        def.retention
    end
    acc, esc = _parse_accretion_and_escape_configs(parsed, def, geom)
    coreform = if haskey(parsed, "coreformation")
        _dict_to_struct(CoreFormationConfig, parsed["coreformation"], def.coreformation)
    else
        def.coreformation
    end
    rock_mix = if haskey(parsed, "rock_mix")
        _dict_to_struct(RockMixConfig, parsed["rock_mix"], def.rock_mix)
    else
        def.rock_mix
    end
    metal_part = if haskey(parsed, "metal_partition")
        _dict_to_struct(MetalPartitionConfig, parsed["metal_partition"], def.metal_partition)
    else
        def.metal_partition
    end
    phase_track = if haskey(parsed, "phase_tracking")
        _dict_to_struct(PhaseTrackingConfig, parsed["phase_tracking"], def.phase_tracking)
    else
        def.phase_tracking
    end
    hydrotherm = if haskey(parsed, "hydrothermal")
        _dict_to_struct(HydrothermalConfig, parsed["hydrothermal"], def.hydrothermal)
    else
        def.hydrothermal
    end
    tele = if haskey(parsed, "telescoping")
        _dict_to_struct(TelescopingConfig, parsed["telescoping"], def.telescoping)
    else
        def.telescoping
    end
    poros = if haskey(parsed, "porosity")
        _dict_to_struct(PorosityConfig, parsed["porosity"], def.porosity)
    else
        def.porosity
    end
    refr = if haskey(parsed, "refractory")
        _dict_to_struct(RefractoryConfig, parsed["refractory"], def.refractory)
    else
        def.refractory
    end
    volmix = if haskey(parsed, "volatile_mixture")
        _dict_to_struct(VolatileMixtureConfig, parsed["volatile_mixture"], def.volatile_mixture)
    else
        def.volatile_mixture
    end
    atm = if haskey(parsed, "atmosphere")
        _dict_to_struct(AtmosphereConfig, parsed["atmosphere"], def.atmosphere)
    else
        def.atmosphere
    end
    magma = if haskey(parsed, "magma_transport")
        _dict_to_struct(MagmaTransportConfig, parsed["magma_transport"], def.magma_transport)
    else
        def.magma_transport
    end
    rdx = if haskey(parsed, "redox")
        _dict_to_struct(RedoxConfig, parsed["redox"], def.redox)
    else
        def.redox
    end
    magma_degas = if haskey(parsed, "magma_degassing")
        _dict_to_struct(
            MagmaOceanDegassingConfig, parsed["magma_degassing"], def.magma_degassing
        )
    else
        def.magma_degassing
    end
    mpi = if haskey(parsed, "mpi")
        _dict_to_struct(MPIConfig, parsed["mpi"], def.mpi)
    else
        def.mpi
    end

    cfg = SimulationConfig(;
        grid=grid,
        geometry=geom,
        time=time,
        solver=solv,
        poroelasticity=poro,
        thermodynamics=therm,
        reaction=react,
        boiling=boil,
        materials=mat,
        output=out,
        disk=dsk,
        melting=melt,
        venting=vent,
        volatiles=vol,
        retention=ret,
        escape=esc,
        coreformation=coreform,
        rock_mix=rock_mix,
        metal_partition=metal_part,
        phase_tracking=phase_track,
        hydrothermal=hydrotherm,
        accretion=acc,
        telescoping=tele,
        porosity=poros,
        refractory=refr,
        volatile_mixture=volmix,
        atmosphere=atm,
        magma_transport=magma,
        redox=rdx,
        magma_degassing=magma_degas,
        mpi=mpi,
    )

    validate_config(cfg)
    return cfg
end

"""
Converts a struct into a Dict suitable for TOML serialization.
"""
function _struct_to_dict(s)
    d = Dict{String,Any}()
    for fname in fieldnames(typeof(s))
        val = getfield(s, fname)
        if val isa SVector
            d[String(fname)] = collect(val)
        elseif val isa Symbol
            d[String(fname)] = String(val)
        elseif val isa AbstractVector{Symbol}
            d[String(fname)] = [String(x) for x in val]
        elseif val isa AbstractDict{Symbol,<:Any}
            d[String(fname)] = Dict{String,Any}(String(k) => v for (k, v) in val)
        else
            d[String(fname)] = val
        end
    end
    return d
end

"""
Converts a `SimulationConfig` to a nested dictionary representation.

$(SIGNATURES)
"""
function config_to_dict(cfg::SimulationConfig)::Dict{String,Any}
    return Dict{String,Any}(
        "grid" => _struct_to_dict(cfg.grid),
        "geometry" => _struct_to_dict(cfg.geometry),
        "time" => _struct_to_dict(cfg.time),
        "solver" => _struct_to_dict(cfg.solver),
        "poroelasticity" => _struct_to_dict(cfg.poroelasticity),
        "thermodynamics" => _struct_to_dict(cfg.thermodynamics),
        "reaction" => _struct_to_dict(cfg.reaction),
        "boiling" => _struct_to_dict(cfg.boiling),
        "materials" => _struct_to_dict(cfg.materials),
        "output" => _struct_to_dict(cfg.output),
        "disk" => _struct_to_dict(cfg.disk),
        "melting" => _struct_to_dict(cfg.melting),
        "venting" => _struct_to_dict(cfg.venting),
        "volatiles" => _struct_to_dict(cfg.volatiles),
        "retention" => _struct_to_dict(cfg.retention),
        "escape" => _struct_to_dict(cfg.escape),
        "coreformation" => _struct_to_dict(cfg.coreformation),
        "rock_mix" => _struct_to_dict(cfg.rock_mix),
        "metal_partition" => _struct_to_dict(cfg.metal_partition),
        "phase_tracking" => _struct_to_dict(cfg.phase_tracking),
        "hydrothermal" => _struct_to_dict(cfg.hydrothermal),
        "accretion" => _struct_to_dict(cfg.accretion),
        "telescoping" => _struct_to_dict(cfg.telescoping),
        "porosity" => _struct_to_dict(cfg.porosity),
        "refractory" => _struct_to_dict(cfg.refractory),
        "volatile_mixture" => _struct_to_dict(cfg.volatile_mixture),
        "atmosphere" => _struct_to_dict(cfg.atmosphere),
        "magma_transport" => _struct_to_dict(cfg.magma_transport),
        "redox" => _struct_to_dict(cfg.redox),
        "magma_degassing" => _struct_to_dict(cfg.magma_degassing),
        "mpi" => _struct_to_dict(cfg.mpi),
    )
end

"""
Saves a `SimulationConfig` to an IO stream or a `.toml` file.

$(SIGNATURES)

# Arguments
- `io_or_path`: Output IO stream or file path.
- `cfg`: Configuration to serialize.
"""
function save_config(io::IO, cfg::SimulationConfig)
    d = config_to_dict(cfg)
    TOML.print(io, d; sorted=true)
    return io
end

function save_config(path::AbstractString, cfg::SimulationConfig)
    open(path, "w") do io
        return save_config(io, cfg)
    end
    return path
end

function save_config(cfg::SimulationConfig)::String
    io = IOBuffer()
    save_config(io, cfg)
    return String(take!(io))
end

"""
Serializes a `SimulationConfig` to a TOML-formatted string.

$(SIGNATURES)
"""
function serialize_config(cfg::SimulationConfig)::String
    return save_config(cfg)
end

"""
Parses a `SimulationConfig` from a TOML-formatted string.

$(SIGNATURES)
"""
function parse_config_string(str::AbstractString)::SimulationConfig
    return load_config(str)
end
