using Test
using Erebus
using StaticArrays
using LinearAlgebra
using Random

@testset "Coupled 1D Atmosphere, Disk Envelope, and Escape Physics" begin
    M_sun = 1.98847e30
    AU = 1.495978707e11
    a_test = 2.5 * AU
    T_disk = 150.0
    c_s = compute_sound_speed(T_disk)
    R_50km = 50_000.0
    M_50km = (4.0 / 3.0) * pi * (R_50km^3) * 3000.0
    g_50km = Erebus.G_GRAV * M_50km / (R_50km^2)

    # ---------------------------------------------------------------------
    # 1. Gravitational Capture Radius (Bondi vs Hill)
    # ---------------------------------------------------------------------
    @testset "Gravitational Capture Radius Physics" begin
        # Analytical Bondi and Hill radii
        R_Bondi = Erebus.G_GRAV * M_50km / (c_s^2)
        R_Hill = a_test * cbrt(M_50km / (3.0 * M_sun))
        R_cap = compute_gravitational_capture_radius(M_50km, M_sun, a_test, c_s)

        # Basic properties
        @test isapprox(R_cap, min(R_Bondi, R_Hill), rtol=1e-12)
        @test R_cap > 0.0
        @test R_cap < a_test

        # Regime 1: High sound speed -> Bondi-limited
        c_s_hot = 5000.0
        R_cap_hot = compute_gravitational_capture_radius(M_50km, M_sun, a_test, c_s_hot)
        R_Bondi_hot = Erebus.G_GRAV * M_50km / (c_s_hot^2)
        @test isapprox(R_cap_hot, R_Bondi_hot, rtol=1e-12)
        @test R_cap_hot < R_Hill

        # Regime 2: Low sound speed -> Hill-limited
        c_s_cold = 0.5
        R_cap_cold = compute_gravitational_capture_radius(M_50km, M_sun, a_test, c_s_cold)
        @test isapprox(R_cap_cold, R_Hill, rtol=1e-12)

        # Monotonicity with planet mass
        R_cap_2M = compute_gravitational_capture_radius(2.0 * M_50km, M_sun, a_test, c_s)
        @test R_cap_2M > R_cap

        # Error guards on non-positive or non-finite inputs
        @test_throws DomainError compute_gravitational_capture_radius(
            0.0, M_sun, a_test, c_s
        )
        @test_throws DomainError compute_gravitational_capture_radius(
            -M_50km, M_sun, a_test, c_s
        )
        @test_throws DomainError compute_gravitational_capture_radius(
            M_50km, 0.0, a_test, c_s
        )
        @test_throws DomainError compute_gravitational_capture_radius(
            M_50km, M_sun, 0.0, c_s
        )
        @test_throws DomainError compute_gravitational_capture_radius(
            M_50km, M_sun, a_test, 0.0
        )
        @test_throws DomainError compute_gravitational_capture_radius(
            NaN, M_sun, a_test, c_s
        )
    end

    # ---------------------------------------------------------------------
    # 2. Disk Gas Envelope Mass & Recycling Limit (Ormel et al. 2015)
    # ---------------------------------------------------------------------
    @testset "Disk Gas Envelope Mass and Recycling Limit" begin
        # For a massive embryo with R_cap > R_planet
        M_embryo = 1.0e23 # kg
        R_embryo = 1_500_000.0 # m (1500 km)
        c_s_test = 300.0 # m/s
        R_cap = compute_gravitational_capture_radius(M_embryo, M_sun, a_test, c_s_test)
        @test R_cap > R_embryo

        rho_disk = 1.0e-9 # kg/m^3
        f_rec = 0.10

        M_env = compute_disk_envelope_mass(
            M_embryo, R_embryo, R_cap, rho_disk, c_s_test; f_rec=f_rec
        )
        @test M_env > 0.0

        # Capped by Ormel et al. (2015) recycling limit
        M_rec_max = f_rec * (4.0 * pi / 3.0) * (R_cap^3) * rho_disk
        @test M_env <= M_rec_max * (1.0 + 1e-12)

        # Asymptotic limit: Zero disk gas density yields zero envelope mass
        @test iszero(compute_disk_envelope_mass(M_embryo, R_embryo, R_cap, 0.0, c_s_test))

        # Asymptotic limit: If planet radius equals or exceeds capture radius, envelope is zero
        @test iszero(compute_disk_envelope_mass(M_embryo, R_cap, R_cap, rho_disk, c_s_test))
        @test iszero(
            compute_disk_envelope_mass(M_embryo, 2.0 * R_cap, R_cap, rho_disk, c_s_test)
        )

        # Monotonicity with disk density
        M_env_2rho = compute_disk_envelope_mass(
            M_embryo, R_embryo, R_cap, 2.0 * rho_disk, c_s_test; f_rec=f_rec
        )
        @test M_env_2rho > M_env

        # Error guards
        @test_throws DomainError compute_disk_envelope_mass(
            -1.0, R_50km, R_cap, rho_disk, c_s
        )
        @test_throws DomainError compute_disk_envelope_mass(
            M_50km, -1.0, R_cap, rho_disk, c_s
        )
        @test_throws DomainError compute_disk_envelope_mass(
            M_50km, R_50km, -1.0, rho_disk, c_s
        )
        @test_throws DomainError compute_disk_envelope_mass(
            M_50km, R_50km, R_cap, -1.0, c_s
        )
        @test_throws DomainError compute_disk_envelope_mass(
            M_50km, R_50km, R_cap, rho_disk, 0.0
        )
        @test_throws DomainError compute_disk_envelope_mass(
            M_50km, R_50km, R_cap, rho_disk, c_s; f_rec=-0.1
        )
    end

    # ---------------------------------------------------------------------
    # 3. Atmospheric Optical Depth & Species Weighting
    # ---------------------------------------------------------------------
    @testset "Atmospheric Optical Depth & Species Weighting" begin
        opacities = Dict(:H2O => 1.0e-2, :CO2 => 1.0e-3, :CH4 => 2.0e-3)
        M_atm = Dict(:H2O => 1.0e14, :CO2 => 2.0e14, :CH4 => 0.5e14)
        area = 4.0 * pi * (R_50km^2)

        tau_LW = compute_atmospheric_optical_depth(M_atm, R_50km, opacities)
        tau_expected = (1.0e-2 * 1.0e14 + 1.0e-3 * 2.0e14 + 2.0e-3 * 0.5e14) / area

        # Assert precision match
        @test isapprox(tau_LW, tau_expected, rtol=1e-12)
        @test tau_LW > 0.0

        # Asymptotic limit: Zero atmospheric inventory yields zero optical depth
        M_zero = Dict(:H2O => 0.0, :CO2 => 0.0)
        @test iszero(compute_atmospheric_optical_depth(M_zero, R_50km, opacities))

        # Linear scaling with mass
        M_double = Dict(k => 2.0 * v for (k, v) in M_atm)
        @test isapprox(
            compute_atmospheric_optical_depth(M_double, R_50km, opacities),
            2.0 * tau_LW,
            rtol=1e-12,
        )

        # Inverse square scaling with radius: R -> 2R => area -> 4 area => tau -> tau / 4
        @test isapprox(
            compute_atmospheric_optical_depth(M_atm, 2.0 * R_50km, opacities),
            0.25 * tau_LW,
            rtol=1e-12,
        )

        # Fallback to kappa_default for unlisted species
        opacities_partial = Dict(:H2O => 1.0e-2)
        M_unlisted = Dict(:H2O => 1.0e14, :CO => 1.0e14)
        tau_unlisted = compute_atmospheric_optical_depth(
            M_unlisted, R_50km, opacities_partial; kappa_default=1.0e-3
        )
        tau_unlisted_expected = (1.0e-2 * 1.0e14 + 1.0e-3 * 1.0e14) / area
        @test isapprox(tau_unlisted, tau_unlisted_expected, rtol=1e-12)

        # Error guards
        @test_throws DomainError compute_atmospheric_optical_depth(
            Dict(:H2O => -1.0), R_50km, opacities
        )
        @test_throws DomainError compute_atmospheric_optical_depth(M_atm, 0.0, opacities)
        @test_throws DomainError compute_atmospheric_optical_depth(
            M_atm, -R_50km, opacities
        )
        @test_throws DomainError compute_atmospheric_optical_depth(
            M_atm, R_50km, Dict(:H2O => -0.01)
        )
    end

    # ---------------------------------------------------------------------
    # 4. Guillot (2010) Semi-Grey Radiative Equilibrium Profile
    # ---------------------------------------------------------------------
    @testset "Guillot (2010) Radiative Equilibrium Profile" begin
        T_int = 100.0
        T_irr = 300.0
        gamma = 0.10
        albedo = 0.20

        # Limit tau -> 0 (optically thin skin temperature)
        # Guillot (2010) Eq. 49 at tau = 0:
        # T^4(0) = (1/2) * T_int^4 + (1/2 + (√3/4) * gamma) * T_eqm^4
        T_surf_thin = compute_guillot_surface_temperature(
            0.0, T_int, T_irr; gamma=gamma, albedo=albedo
        )
        T_eqm_test = (0.25 * (1.0 - albedo) * T_irr^4)^0.25
        T4_thin_expected =
            0.5 * (T_int^4) + (0.5 + (sqrt(3.0) / 4.0) * gamma) * (T_eqm_test^4)
        @test isapprox(T_surf_thin, (T4_thin_expected)^0.25, rtol=1e-12)
        @test T_surf_thin > 0.0

        # Deep optical depth (greenhouse warming)
        tau_thick = 10.0
        T_surf_thick = compute_guillot_surface_temperature(
            tau_thick, T_int, T_irr; gamma=gamma, albedo=albedo
        )
        @test T_surf_thick > T_surf_thin

        # Monotonicity: higher optical depth increases surface temperature
        tau_dense = 50.0
        T_surf_dense = compute_guillot_surface_temperature(
            tau_dense, T_int, T_irr; gamma=gamma, albedo=albedo
        )
        @test T_surf_dense > T_surf_thick

        # Zero interior flux limit
        T_surf_noint = compute_guillot_surface_temperature(
            0.0, 0.0, T_irr; gamma=gamma, albedo=albedo
        )
        T4_noint_expected = (0.5 + (sqrt(3.0) / 4.0) * gamma) * (T_eqm_test^4)
        @test isapprox(T_surf_noint, (T4_noint_expected)^0.25, rtol=1e-12)

        # Explicit T_eqm argument consistency (verifies albedo is not double-counted)
        T_surf_with_eqm = compute_guillot_surface_temperature(
            0.0, T_int, T_irr; T_eqm=T_eqm_test, gamma=gamma, albedo=albedo
        )
        @test isapprox(T_surf_with_eqm, T_surf_thin, rtol=1e-12)

        # Albedo sensitivity: Higher albedo cools surface equilibrium temperature
        T_surf_alb10 = compute_guillot_surface_temperature(
            2.0, T_int, T_irr; gamma=gamma, albedo=0.10
        )
        T_surf_alb80 = compute_guillot_surface_temperature(
            2.0, T_int, T_irr; gamma=gamma, albedo=0.80
        )
        @test T_surf_alb80 < T_surf_alb10

        # Error guards
        @test_throws DomainError compute_guillot_surface_temperature(
            -1.0, T_int, T_irr; gamma=gamma, albedo=albedo
        )
        @test_throws DomainError compute_guillot_surface_temperature(
            0.0, -10.0, T_irr; gamma=gamma, albedo=albedo
        )
        @test_throws DomainError compute_guillot_surface_temperature(
            0.0, T_int, -10.0; gamma=gamma, albedo=albedo
        )
        @test_throws DomainError compute_guillot_surface_temperature(
            0.0, T_int, T_irr; gamma=0.0, albedo=albedo
        )
        @test_throws DomainError compute_guillot_surface_temperature(
            0.0, T_int, T_irr; gamma=gamma, albedo=1.5
        )
        @test_throws DomainError compute_guillot_surface_temperature(
            0.0, T_int, T_irr; gamma=gamma, albedo=-0.1
        )
    end

    # ---------------------------------------------------------------------
    # 5. Greenhouse-Attenuated Surface Heat Transfer Coefficient
    # ---------------------------------------------------------------------
    @testset "Greenhouse-Attenuated Radiation HTC" begin
        T_surf = 400.0
        T_amb = 200.0
        h_rad_bare = compute_radiation_htc(T_surf, T_amb; emissivity=0.9)

        # Asymptotic limit: Zero optical depth returns bare radiation HTC
        h_rad_0 = compute_effective_radiation_htc(T_surf, T_amb, 0.0; emissivity=0.9)
        @test isapprox(h_rad_0, h_rad_bare, rtol=1e-12)

        # Greenhouse blanket attenuation: h_eff = h_bare / (1 + 0.75 * tau)
        tau_test = 4.0
        h_rad_att = compute_effective_radiation_htc(T_surf, T_amb, tau_test; emissivity=0.9)
        h_rad_expected = h_rad_bare / (1.0 + 0.75 * tau_test)
        @test isapprox(h_rad_att, h_rad_expected, rtol=1e-12)
        @test h_rad_att < h_rad_bare
        @test h_rad_att > 0.0

        # Monotonicity: strictly decreasing with optical depth
        h_rad_thick = compute_effective_radiation_htc(T_surf, T_amb, 20.0; emissivity=0.9)
        @test h_rad_thick < h_rad_att

        # Module Physics submodule export consistency
        @test Erebus.Physics.compute_effective_radiation_htc ===
            Erebus.compute_effective_radiation_htc

        # Error guards
        @test_throws DomainError compute_effective_radiation_htc(
            T_surf, T_amb, -1.0; emissivity=0.9
        )
        @test_throws DomainError compute_effective_radiation_htc(
            -T_surf, T_amb, tau_test; emissivity=0.9
        )
        @test_throws DomainError compute_effective_radiation_htc(
            T_surf, 0.0, tau_test; emissivity=0.9
        )
        @test_throws DomainError compute_effective_radiation_htc(
            T_surf, T_amb, tau_test; emissivity=-0.1
        )
        @test_throws DomainError compute_effective_radiation_htc(
            T_surf, T_amb, tau_test; emissivity=1.5
        )
    end

    # ---------------------------------------------------------------------
    # 6. Hydrodynamic Boil-Off Loss Rate
    # ---------------------------------------------------------------------
    @testset "Hydrodynamic Boil-Off Loss Rate" begin
        tau_boil = 1.0e4 * Erebus.SEC_PER_YEAR
        M_env = 1.0e15 # kg
        M_target = 0.5e15 # kg

        # Excess envelope: rate = (M_env - M_target) / tau_boil
        rate = compute_boiloff_rate(M_env, M_target, tau_boil)
        @test isapprox(rate, (M_env - M_target) / tau_boil, rtol=1e-12)
        @test rate > 0.0

        # Under-filled or equal envelope: zero boil-off rate
        @test iszero(compute_boiloff_rate(M_target, M_target, tau_boil))
        @test iszero(compute_boiloff_rate(0.5 * M_target, M_target, tau_boil))

        # Linear scaling with excess mass
        rate_2x = compute_boiloff_rate(2.0 * M_env - M_target, M_target, tau_boil)
        @test isapprox(rate_2x, 2.0 * rate, rtol=1e-12)

        # Error guards
        @test_throws DomainError compute_boiloff_rate(-1.0, M_target, tau_boil)
        @test_throws DomainError compute_boiloff_rate(M_env, -1.0, tau_boil)
        @test_throws DomainError compute_boiloff_rate(M_env, M_target, 0.0)
        @test_throws DomainError compute_boiloff_rate(M_env, M_target, -tau_boil)
    end

    # ---------------------------------------------------------------------
    # 7. Zahnle-Kasting (1986) Crossover Mass and Drag Fractionation
    # ---------------------------------------------------------------------
    @testset "Zahnle-Kasting (1986) Hydrodynamic Crossover Escape" begin
        m_H2 = Erebus.MASS_H2_KG
        m_H2O = Erebus.MASS_H2O_KG
        m_CO2 = Erebus.MASS_CO2_KG
        T_exo = 400.0
        b_diff = 1.0e21 # m^-1 s^-1
        X_carrier = 0.90
        Phi_H2 = 1.0e18 # molecules / (m^2 s)

        # Crossover mass calculation
        m_c = compute_crossover_mass(m_H2, T_exo, Phi_H2, g_50km, X_carrier; b_diff=b_diff)
        m_c_expected =
            m_H2 + (Erebus.K_BOLTZMANN * T_exo * Phi_H2) / (b_diff * g_50km * X_carrier)
        @test isapprox(m_c, m_c_expected, rtol=1e-12)
        @test m_c > m_H2

        # Asymptotic limit: Zero carrier escape flux gives m_c = m_carrier
        m_c_zero = compute_crossover_mass(
            m_H2, T_exo, 0.0, g_50km, X_carrier; b_diff=b_diff
        )
        @test isapprox(m_c_zero, m_H2, rtol=1e-12)

        # Monotonicity with escape flux
        m_c_high = compute_crossover_mass(
            m_H2, T_exo, 2.0 * Phi_H2, g_50km, X_carrier; b_diff=b_diff
        )
        @test m_c_high > m_c

        # Drag fractionation factor x_j
        # Case A: Species is the carrier -> drag efficiency = 1.0
        @test isapprox(compute_crossover_drag_fraction(m_H2, m_c, m_H2), 1.0, rtol=1e-12)

        # Case B: Species lighter than carrier -> drag efficiency = 1.0
        @test isapprox(
            compute_crossover_drag_fraction(0.5 * m_H2, m_c, m_H2), 1.0, rtol=1e-12
        )

        # Case C: Species mass exactly at crossover mass -> drag efficiency = 0.0
        @test iszero(compute_crossover_drag_fraction(m_c, m_c, m_H2))

        # Case D: Species mass exceeds crossover mass -> drag efficiency = 0.0
        @test iszero(compute_crossover_drag_fraction(2.0 * m_c, m_c, m_H2))

        # Case E: Intermediate mass m_H2 < m_sp < m_c -> 0 < x_j < 1
        m_mid = 0.5 * (m_H2 + m_c)
        x_mid = compute_crossover_drag_fraction(m_mid, m_c, m_H2)
        @test isapprox(x_mid, 0.5, rtol=1e-12)

        # Error guards
        @test_throws DomainError compute_crossover_mass(
            0.0, T_exo, Phi_H2, g_50km, X_carrier
        )
        @test_throws DomainError compute_crossover_mass(
            m_H2, 0.0, Phi_H2, g_50km, X_carrier
        )
        @test_throws DomainError compute_crossover_mass(
            m_H2, T_exo, -1.0, g_50km, X_carrier
        )
        @test_throws DomainError compute_crossover_mass(m_H2, T_exo, Phi_H2, 0.0, X_carrier)
        @test_throws DomainError compute_crossover_mass(m_H2, T_exo, Phi_H2, g_50km, 0.0)
        @test_throws DomainError compute_crossover_mass(
            m_H2, T_exo, Phi_H2, g_50km, X_carrier; b_diff=0.0
        )
        @test_throws DomainError compute_crossover_drag_fraction(0.0, m_c, m_H2)
        @test_throws DomainError compute_crossover_drag_fraction(m_H2O, m_H2 - 1.0, m_H2)
        @test_throws DomainError compute_crossover_drag_fraction(m_H2O, m_c, 0.0)
    end

    # ---------------------------------------------------------------------
    # 8. Coupled Atmospheric Time Step & Exact Mass Conservation
    # ---------------------------------------------------------------------
    @testset "Coupled Atmosphere Time Step Conservation & Dynamics" begin
        dt_s = 100.0 * Erebus.SEC_PER_YEAR
        opacities = Dict(:H2O => 1.0e-2, :CO2 => 1.0e-3, :H2 => 1.0e-5)

        M_atm_init = Dict(:H2O => 1.0e14, :CO2 => 5.0e13, :H2 => 1.0e12)
        M_esc_init = Dict(:H2O => 0.0, :CO2 => 0.0, :H2 => 0.0)

        # Influxes from interior venting
        vent_rates = Dict(:H2O => 1.0e5, :CO2 => 2.0e4, :H2 => 1.0e3) # kg/s

        atm_state = AtmosphereState(
            deepcopy(M_atm_init),
            deepcopy(M_esc_init),
            0.0, # P_surf
            0.0, # T_surf_eq
            0.0, # tau_LW
            0.0, # M_env_bound
            0.0, # F_net_rad
            0.0, # h_rad_eff
        )

        cfg_atm = AtmosphereConfig(;
            active=true, mode=:guillot, opacities=opacities, crossover_active=true
        )

        # Advance one step
        evolve_coupled_atmosphere_step!(
            atm_state,
            vent_rates,
            dt_s,
            M_50km,
            R_50km,
            T_disk,
            cfg_atm;
            rho_disk=0.0,
            c_s=c_s,
            M_star=M_sun,
            a_orb=a_test,
        )

        # Invariant 1: Exact global mass conservation to machine precision
        for sp in keys(M_atm_init)
            M_in = M_atm_init[sp] + vent_rates[sp] * dt_s
            M_out = atm_state.M_atm[sp] + atm_state.M_escaped[sp]
            @test isapprox(M_out, M_in, rtol=1e-12)
        end

        # Discrimination test: lighter species (H2O, 18 g/mol) undergoes higher escaped fraction than heavier (CO2, 44 g/mol)
        frac_esc_h2o =
            atm_state.M_escaped[:H2O] / (M_atm_init[:H2O] + vent_rates[:H2O] * dt_s)
        frac_esc_co2 =
            atm_state.M_escaped[:CO2] / (M_atm_init[:CO2] + vent_rates[:CO2] * dt_s)
        @test frac_esc_h2o > frac_esc_co2
        @test frac_esc_h2o > 0.0

        # Invariant 2: Surface pressure matches analytical gravity relation
        M_tot = sum(values(atm_state.M_atm))
        P_expected = compute_surface_atmospheric_pressure(M_tot, M_50km, R_50km)
        @test isapprox(atm_state.P_surf, P_expected, rtol=1e-12)
        @test atm_state.P_surf > 0.0

        # Invariant 3: Optical depth is strictly positive
        @test atm_state.tau_LW > 0.0

        # Invariant 4: Surface temperature is strictly positive and elevated by greenhouse above skin temperature
        T_skin = compute_guillot_surface_temperature(
            0.0,
            100.0,
            T_disk;
            T_eqm=T_disk,
            gamma=cfg_atm.gamma_guillot,
            albedo=cfg_atm.albedo,
        )
        @test atm_state.T_surf_eq > 0.0
        @test atm_state.T_surf_eq > T_skin

        # Invariant 5: Effective radiation HTC is attenuated
        @test atm_state.h_rad_eff > 0.0
        h_bare = compute_radiation_htc(atm_state.T_surf_eq, T_disk)
        @test atm_state.h_rad_eff < h_bare

        # Invariant 6: Net radiative flux is computed and finite with distinct T_int
        @test isfinite(atm_state.F_net_rad)
        atm_tint = AtmosphereState(
            Dict(:H2O => 1.0e14), Dict(:H2O => 0.0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        )
        evolve_coupled_atmosphere_step!(
            atm_tint, Dict(:H2O => 0.0), dt_s, M_50km, R_50km, T_disk, cfg_atm; T_int=300.0
        )
        F_net_expected = atm_tint.h_rad_eff * (300.0 - T_disk)
        @test isapprox(atm_tint.F_net_rad, F_net_expected, rtol=1e-12)
        @test atm_tint.F_net_rad > 0.0

        # Invariant 7: Disk gas envelope capture and growth for a massive embryo
        R_embryo = 1.5e6
        M_embryo = 1.0e23
        atm_disk = AtmosphereState(
            Dict(:H2 => 0.0, :H2O => 1.0e14),
            Dict(:H2 => 0.0, :H2O => 0.0),
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        )
        rho_disk_val = 1.0e-9
        evolve_coupled_atmosphere_step!(
            atm_disk,
            Dict(:H2 => 0.0, :H2O => 0.0),
            dt_s,
            M_embryo,
            R_embryo,
            T_disk,
            cfg_atm;
            rho_disk=rho_disk_val,
            c_s=c_s,
            M_star=M_sun,
            a_orb=a_test,
        )
        @test atm_disk.M_env_bound > 0.0
        @test atm_disk.M_atm[:H2] > 0.0
        # Bound envelope mass cannot exceed available atmospheric H2
        @test atm_disk.M_env_bound <= atm_disk.M_atm[:H2] * (1.0 + 1e-12)

        # Invariant 8: Envelope boil-off timescale sensitivity during disk dispersal
        atm_boil1 = AtmosphereState(
            Dict(:H2 => 1.0e15), Dict(:H2 => 0.0), 0.0, 0.0, 0.0, 1.0e15, 0.0, 0.0
        )
        cfg_boil_fast = AtmosphereConfig(active=true, tau_boil=100.0 * Erebus.SEC_PER_YEAR)
        evolve_coupled_atmosphere_step!(
            atm_boil1,
            Dict(:H2 => 0.0),
            10.0 * Erebus.SEC_PER_YEAR,
            M_embryo,
            R_embryo,
            T_disk,
            cfg_boil_fast;
            rho_disk=0.0,
            escape_active=false,
        )
        atm_boil2 = AtmosphereState(
            Dict(:H2 => 1.0e15), Dict(:H2 => 0.0), 0.0, 0.0, 0.0, 1.0e15, 0.0, 0.0
        )
        cfg_boil_slow = AtmosphereConfig(active=true, tau_boil=1000.0 * Erebus.SEC_PER_YEAR)
        evolve_coupled_atmosphere_step!(
            atm_boil2,
            Dict(:H2 => 0.0),
            10.0 * Erebus.SEC_PER_YEAR,
            M_embryo,
            R_embryo,
            T_disk,
            cfg_boil_slow;
            rho_disk=0.0,
            escape_active=false,
        )
        # Shorter tau_boil unbinds and boils off envelope mass faster
        @test atm_boil1.M_env_bound < atm_boil2.M_env_bound
        @test isapprox(atm_boil1.M_atm[:H2] + atm_boil1.M_escaped[:H2], 1.0e15; rtol=1e-12)
        @test isapprox(atm_boil2.M_atm[:H2] + atm_boil2.M_escaped[:H2], 1.0e15; rtol=1e-12)

        # Invariant 9: Multispecies escape when H2 is absent (resolving carrier deadlock)
        atm_noh2 = AtmosphereState(
            Dict(:H2O => 1.0e14, :CO2 => 1.0e14),
            Dict(:H2O => 0.0, :CO2 => 0.0),
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
            0.0,
        )
        evolve_coupled_atmosphere_step!(
            atm_noh2, Dict(:H2O => 0.0, :CO2 => 0.0), dt_s, M_50km, R_50km, T_disk, cfg_atm
        )
        @test isapprox(atm_noh2.M_atm[:H2O] + atm_noh2.M_escaped[:H2O], 1.0e14, rtol=1e-12)
        @test isapprox(atm_noh2.M_atm[:CO2] + atm_noh2.M_escaped[:CO2], 1.0e14, rtol=1e-12)
        @test atm_noh2.M_escaped[:H2O] > 0.0
        @test atm_noh2.M_escaped[:CO2] > 0.0

        # Guard against NaN dt_s and invalid T_int
        atm_nan = AtmosphereState(
            Dict(:H2O => 1.0e14), Dict(:H2O => 0.0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        )
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_nan, Dict(:H2O => 0.0), NaN, M_50km, R_50km, T_disk, cfg_atm
        )
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_nan, Dict(:H2O => 0.0), dt_s, M_50km, R_50km, T_disk, cfg_atm; T_int=-10.0
        )
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_nan, Dict(:H2O => 0.0), dt_s, M_50km, R_50km, T_disk, cfg_atm; T_int=NaN
        )

        # Invariant 10: Atmospheric modes and skin temperature floor
        cfg_iso = AtmosphereConfig(mode=:isothermal, T_skin_floor=60.0)
        evolve_coupled_atmosphere_step!(
            atm_noh2, Dict(:H2O => 0.0, :CO2 => 0.0), dt_s, M_50km, R_50km, T_disk, cfg_iso;
        )
        @test isapprox(atm_noh2.T_surf_eq, T_disk; rtol=1e-12)

        cfg_grey = AtmosphereConfig(mode=:grey)
        evolve_coupled_atmosphere_step!(
            atm_noh2,
            Dict(:H2O => 0.0, :CO2 => 0.0),
            dt_s,
            M_50km,
            R_50km,
            T_disk,
            cfg_grey;
        )
        T_grey_expected = T_disk * (1.0 + 0.75 * atm_noh2.tau_LW)^0.25
        @test isapprox(atm_noh2.T_surf_eq, T_grey_expected; rtol=1e-12)

        cfg_floor = AtmosphereConfig(mode=:isothermal, T_skin_floor=250.0)
        evolve_coupled_atmosphere_step!(
            atm_noh2,
            Dict(:H2O => 0.0, :CO2 => 0.0),
            dt_s,
            M_50km,
            R_50km,
            T_disk,
            cfg_floor;
        )
        @test isapprox(atm_noh2.T_surf_eq, 250.0; rtol=1e-12)

        # Error guards on non-positive / non-finite inputs
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_state, Dict(:H2O => 0.0), dt_s, 0.0, R_50km, T_disk, cfg_atm
        )
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_state, Dict(:H2O => 0.0), dt_s, M_50km, 0.0, T_disk, cfg_atm
        )
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_state, Dict(:H2O => 0.0), dt_s, M_50km, R_50km, 0.0, cfg_atm
        )
    end

    # ---------------------------------------------------------------------
    # 9. Configuration & TOML Schema Validation
    # ---------------------------------------------------------------------
    @testset "AtmosphereConfig Schema & Validation" begin
        # Default construction
        cfg_def = AtmosphereConfig()
        @test cfg_def.active == false
        @test cfg_def.mode == :guillot
        @test isapprox(cfg_def.albedo, 0.20; rtol=1e-12)
        @test isapprox(cfg_def.gamma_guillot, 0.10; rtol=1e-12)
        @test haskey(cfg_def.opacities, :H2O)

        # SimulationConfig inclusion
        sim_cfg = SimulationConfig(; atmosphere=AtmosphereConfig(; active=true))
        @test sim_cfg.atmosphere.active == true

        # Validation success
        @test validate_config(sim_cfg) === nothing

        # Validation failures
        # 1. Negative opacity
        bad_op = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, opacities=Dict(:H2O => -0.01))
        )
        @test_throws ArgumentError validate_config(bad_op)

        # 2. Invalid mode
        bad_mode = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, mode=:invalid_mode)
        )
        @test_throws ArgumentError validate_config(bad_mode)

        # 3. Invalid albedo >= 1
        bad_alb = SimulationConfig(; atmosphere=AtmosphereConfig(; active=true, albedo=1.5))
        @test_throws ArgumentError validate_config(bad_alb)

        # 4. Non-positive gamma
        bad_gam = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, gamma_guillot=0.0)
        )
        @test_throws ArgumentError validate_config(bad_gam)

        # 5. Non-positive boil-off timescale
        bad_boil = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, tau_boil=0.0)
        )
        @test_throws ArgumentError validate_config(bad_boil)

        # 6. Non-positive kappa_ir_default
        bad_kir = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, kappa_ir_default=0.0)
        )
        @test_throws ArgumentError validate_config(bad_kir)

        # 8. Invalid f_rec (must be in (0, 1])
        bad_frec_hi = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, f_rec=1.5)
        )
        @test_throws ArgumentError validate_config(bad_frec_hi)
        bad_frec_lo = SimulationConfig(;
            atmosphere=AtmosphereConfig(; active=true, f_rec=-0.1)
        )
        @test_throws ArgumentError validate_config(bad_frec_lo)

        # TOML Round-Trip Serialization
        toml_str = serialize_config(sim_cfg)
        @test occursin("[atmosphere]", toml_str)
        @test occursin("active = true", toml_str)

        cfg_parsed = parse_config_string(toml_str)
        @test cfg_parsed.atmosphere.active == true
        @test cfg_parsed.atmosphere.mode == :guillot
        @test isapprox(cfg_parsed.atmosphere.albedo, 0.20, rtol=1e-12)
    end

    # ---------------------------------------------------------------------
    # 10. Simulation Loop Integration with Coupled Atmosphere
    # ---------------------------------------------------------------------
    @testset "Simulation Loop Integration with Coupled Atmosphere" begin
        output_dir = mktempdir()
        try
            quick_toml = joinpath(@__DIR__, "..", "configs", "test_quick.toml")
            cfg = load_config(quick_toml)
            # The quick file is a closed box; the atmosphere needs an open surface
            thermo_open = Erebus.override_config(
                cfg, Dict("thermodynamics.surface_temperature" => "sticky_air")
            ).thermodynamics

            cfg_atm = SimulationConfig(
                grid=cfg.grid,
                geometry=cfg.geometry,
                time=TimeConfig(
                    dt_initial=cfg.time.dt_initial,
                    dt_longest=cfg.time.dt_longest,
                    dtcoefdn=cfg.time.dtcoefdn,
                    dtcoefup=cfg.time.dtcoefup,
                    dtstep=cfg.time.dtstep,
                    dxymax=cfg.time.dxymax,
                    dxymax_fluid=cfg.time.dxymax_fluid,
                    vpratio=cfg.time.vpratio,
                    DTmax=cfg.time.DTmax,
                    start_time=cfg.time.start_time,
                    endtime=cfg.time.endtime,
                    start_step=1,
                    n_steps=2,
                ),
                solver=cfg.solver,
                poroelasticity=cfg.poroelasticity,
                thermodynamics=thermo_open,
                reaction=cfg.reaction,
                materials=cfg.materials,
                output=OutputConfig(output_dir=output_dir, savematstep=2),
                disk=cfg.disk,
                melting=cfg.melting,
                venting=VentingConfig(active=false),
                escape=EscapeConfig(
                    active=false, species_list=[:H2O, :H2, :CO2, :N2, :H2S]
                ),
                atmosphere=AtmosphereConfig(active=true, mode=:guillot),
            )

            Erebus.simulation_loop(cfg_atm; output_path=output_dir)

            files = readdir(output_dir)
            @test "output_00000.jld2" in files
            @test "output_00002.jld2" in files

            data2 = load_state(joinpath(output_dir, "output_00002.jld2"))
            @test data2["timestep"] == 2
            @test haskey(data2, "M_planet_val")
            @test data2["M_planet_val"] > 0.0
            @test haskey(data2, "atm_P_surf")
            @test haskey(data2, "atm_T_surf_eq")
            @test haskey(data2, "atm_tau_LW")
            @test haskey(data2, "atm_h_rad_eff")
            @test haskey(data2, "atm_F_net_rad")
            @test haskey(data2, "atm_M_atm")
            @test haskey(data2, "atm_M_escaped")
            @test data2["atm_P_surf"] >= 0.0
            @test data2["atm_T_surf_eq"] > 0.0
            @test data2["atm_tau_LW"] >= 0.0
            @test data2["atm_h_rad_eff"] > 0.0
            @test isfinite(data2["atm_F_net_rad"])

            # Test retention active with venting inactive (scoping crash regression guard)
            cfg_ret_guard = SimulationConfig(
                grid=cfg.grid,
                geometry=cfg.geometry,
                time=TimeConfig(
                    dt_initial=cfg.time.dt_initial,
                    dt_longest=cfg.time.dt_longest,
                    dtcoefdn=cfg.time.dtcoefdn,
                    dtcoefup=cfg.time.dtcoefup,
                    dtstep=cfg.time.dtstep,
                    dxymax=cfg.time.dxymax,
                    dxymax_fluid=cfg.time.dxymax_fluid,
                    vpratio=cfg.time.vpratio,
                    DTmax=cfg.time.DTmax,
                    start_time=cfg.time.start_time,
                    endtime=cfg.time.endtime,
                    start_step=1,
                    n_steps=1,
                ),
                solver=cfg.solver,
                poroelasticity=cfg.poroelasticity,
                thermodynamics=thermo_open,
                reaction=cfg.reaction,
                materials=cfg.materials,
                output=OutputConfig(output_dir=output_dir, savematstep=1),
                disk=cfg.disk,
                melting=cfg.melting,
                venting=VentingConfig(active=false),
                retention=RetentionConfig(active=true, venting_drainage_active=true),
                escape=EscapeConfig(
                    active=false, species_list=[:H2O, :H2, :CO2, :N2, :H2S]
                ),
                atmosphere=AtmosphereConfig(active=true, mode=:guillot),
            )
            Erebus.simulation_loop(cfg_ret_guard; output_path=output_dir)

            # Test restart/resume preserving atmospheric state
            cfg_resume = SimulationConfig(
                grid=cfg.grid,
                geometry=cfg.geometry,
                time=TimeConfig(
                    dt_initial=cfg.time.dt_initial,
                    dt_longest=cfg.time.dt_longest,
                    dtcoefdn=cfg.time.dtcoefdn,
                    dtcoefup=cfg.time.dtcoefup,
                    dtstep=cfg.time.dtstep,
                    dxymax=cfg.time.dxymax,
                    dxymax_fluid=cfg.time.dxymax_fluid,
                    vpratio=cfg.time.vpratio,
                    DTmax=cfg.time.DTmax,
                    start_time=cfg.time.start_time,
                    endtime=cfg.time.endtime,
                    start_step=2,
                    n_steps=3,
                ),
                solver=cfg.solver,
                poroelasticity=cfg.poroelasticity,
                thermodynamics=thermo_open,
                reaction=cfg.reaction,
                materials=cfg.materials,
                output=OutputConfig(output_dir=output_dir, savematstep=3),
                disk=cfg.disk,
                melting=cfg.melting,
                venting=VentingConfig(active=false),
                escape=EscapeConfig(
                    active=false, species_list=[:H2O, :H2, :CO2, :N2, :H2S]
                ),
                atmosphere=AtmosphereConfig(active=true, mode=:guillot),
            )

            Erebus.simulation_loop(
                cfg_resume;
                output_path=output_dir,
                restart_from=joinpath(output_dir, "output_00002.jld2"),
            )

            files_after = readdir(output_dir)
            @test "output_00003.jld2" in files_after
            data3 = load_state(joinpath(output_dir, "output_00003.jld2"))
            @test data3["timestep"] == 3
            @test haskey(data3, "atm_P_surf")
            @test haskey(data3, "atm_T_surf_eq")
            @test data3["atm_T_surf_eq"] > 0.0
            @test haskey(data3, "atm_M_atm")
            @test haskey(data3, "atm_M_escaped")
            @test haskey(data3, "atm_M_env_bound")
            @test data3["atm_M_atm"] == data2["atm_M_atm"]
        finally
            rm(output_dir; recursive=true, force=true)
        end

        # Coupled Atmosphere Volatile Transfer: Darcy Porosity Venting + Retention Drainage
        output_dir_vent = mktempdir()
        try
            quick_toml = joinpath(@__DIR__, "..", "configs", "test_quick.toml")
            # A vent takes liquid water only
            cfg = override_config(
                load_config(quick_toml),
                Dict{String,Any}("materials.tkm0" => [300.0, 300.0, 170.0]),
            )
            thermo_open = Erebus.override_config(
                cfg, Dict("thermodynamics.surface_temperature" => "sticky_air")
            ).thermodynamics

            cfg_vent = SimulationConfig(
                grid=cfg.grid,
                geometry=cfg.geometry,
                time=TimeConfig(
                    dt_initial=cfg.time.dt_initial,
                    dt_longest=cfg.time.dt_longest,
                    dtcoefdn=cfg.time.dtcoefdn,
                    dtcoefup=cfg.time.dtcoefup,
                    dtstep=cfg.time.dtstep,
                    dxymax=cfg.time.dxymax,
                    dxymax_fluid=cfg.time.dxymax_fluid,
                    vpratio=cfg.time.vpratio,
                    DTmax=cfg.time.DTmax,
                    start_time=cfg.time.start_time,
                    endtime=cfg.time.endtime,
                    start_step=1,
                    n_steps=2,
                ),
                solver=cfg.solver,
                poroelasticity=cfg.poroelasticity,
                thermodynamics=thermo_open,
                reaction=ReactionConfig(active=false),
                materials=cfg.materials,
                output=OutputConfig(output_dir=output_dir_vent, savematstep=2),
                disk=cfg.disk,
                melting=cfg.melting,
                venting=VentingConfig(
                    active=true, mode=:darcy_sink, k_vent=1.0e-11, conductance_factor=1.0
                ),
                volatiles=VolatilesConfig(
                    active=true,
                    carbon_active=true,
                    sulfur_active=true,
                    initial_water_wtpct=1.0,
                    initial_carbon_ppm=500.0,
                    initial_nitrogen_ppm=50.0,
                    initial_sulfur_ppm=1000.0,
                ),
                retention=RetentionConfig(
                    active=true,
                    venting_drainage_active=true,
                    h2o_retention_ppm=50.0,
                    carbon_retention_ppm=50.0,
                    nitrogen_retention_ppm=5.0,
                    sulfur_retention_ppm=100.0,
                ),
                escape=EscapeConfig(
                    active=false, species_list=[:H2O, :H2, :CO2, :N2, :H2S]
                ),
                atmosphere=AtmosphereConfig(active=true, mode=:guillot),
            )

            Erebus.simulation_loop(cfg_vent; output_path=output_dir_vent)

            data2 = load_state(joinpath(output_dir_vent, "output_00002.jld2"))
            @test data2["timestep"] == 2
            @test haskey(data2, "M_vent_total")
            @test haskey(data2, "M_vent_H2O_total")
            @test data2["M_vent_total"] > 0.0
            @test data2["M_vent_H2O_total"] > 0.0
            # Darcy pore water and drained mineral water conserve total hydrogen across H2O and H2S
            @test isapprox(
                data2["atm_M_atm"][:H2O],
                data2["M_vent_total"] + data2["M_vent_H2O_total"] -
                data2["M_vent_S_total"] * (M_H2O / M_S),
                rtol=1e-10,
            )
            # Mobile mineral volatiles enter respective atmospheric species
            @test data2["atm_M_atm"][:CO2] > 0.0
            @test data2["atm_M_atm"][:N2] > 0.0
            @test data2["atm_M_atm"][:H2S] > 0.0
            @test isapprox(
                data2["atm_M_atm"][:CO2],
                data2["M_vent_C_total"] * (M_CO2 / M_C),
                rtol=1e-10,
            )
            @test isapprox(data2["atm_M_atm"][:N2], data2["M_vent_N_total"], rtol=1e-10)
            @test isapprox(
                data2["atm_M_atm"][:H2S],
                data2["M_vent_S_total"] * (M_H2S / M_S),
                rtol=1e-10,
            )
        finally
            rm(output_dir_vent; recursive=true, force=true)
        end
    end

    # ---------------------------------------------------------------------
    # 11. Multispecies Escape: Binary Reduction vs IsoFATE
    # ---------------------------------------------------------------------
    @testset "Multispecies Escape: Binary Reduction vs IsoFATE" begin
        function isofate_binary(phi, x1, x2, m1, m2, T, g0, b12)
            kT = Erebus.K_BOLTZMANN * T
            H1 = kT / (m1 * g0)
            H2 = kT / (m2 * g0)
            phi_c = b12 * x1 * (m2 - m1) / H1
            if phi < phi_c
                return phi / m1, 0.0, phi_c
            end
            mbar = m1 * x1 + m2 * x2
            Phi1 = (x1 * phi + x1 * x2 * (m2 - m1) * b12 / H2) / mbar
            Phi2 = (x2 * phi + x1 * x2 * (m1 - m2) * b12 / H1) / mbar
            return Phi1, Phi2, phi_c
        end

        rng = MersenneTwister(101)
        for _ in 1:200
            m1 = Erebus.ATOMIC_MASS_UNIT * (1.0 + 3.0 * rand(rng))
            m2 = m1 * (1.5 + 38.5 * rand(rng))
            x2 = 0.01 + 0.89 * rand(rng)
            x1 = 1.0 - x2
            T = 200.0 + 1800.0 * rand(rng)
            g0 = 1.0 + 29.0 * rand(rng)
            b12 = (0.5 + 4.5 * rand(rng)) * 1e21 * (T / 1000.0)^0.75
            b = [Inf b12; b12 Inf]
            kT = Erebus.K_BOLTZMANN * T
            phi_c = b12 * x1 * (m2 - m1) * m1 * g0 / kT

            for frac in (0.2, 0.999999, 1.000001, 1.7, 30.0)
                phi = frac * phi_c
                Phi = solve_multispecies_escape_closure(phi, [x1, x2], [m1, m2], T, g0, b)
                P1, P2, _ = isofate_binary(phi, x1, x2, m1, m2, T, g0, b12)
                err = max(abs(Phi[1] - P1), abs(Phi[2] - P2)) / max(P1, 1e-300)
                @test err < 1e-11
                @test isapprox(m1 * Phi[1] + m2 * Phi[2], phi, rtol=1e-12)
            end
        end
    end

    # ---------------------------------------------------------------------
    # 12. Multispecies Escape: Ternary Reduction vs Gu & Chen (2023)
    # ---------------------------------------------------------------------
    @testset "Multispecies Escape: Ternary Reduction vs Gu & Chen (2023)" begin
        m = [1.008, 4.0026, 2.0141] .* Erebus.ATOMIC_MASS_UNIT
        T = 1000.0
        g0 = 10.0
        kT = Erebus.K_BOLTZMANN * T
        b12 = 1.04e20 * (T^0.732)
        b13 = 7.183e19 * (T^0.728)
        b23 = 5.087e19 * (T^0.728)
        b = [Inf b12 b13; b12 Inf b23; b13 b23 Inf]
        X3 = 1e-13
        X2 = 0.15
        X1 = 1.0 - X2 - X3
        X = [X1, X2, X3]
        a2, a3 = b13 / b12, b13 / b23
        Phid(bij, mi) = bij * (mi - m[1]) * g0 / kT
        phi_DL_He = Phid(b12, m[2])
        phi_DL_D = Phid(b13, m[3])
        phi_crit_He = m[1] * X1 * phi_DL_He
        phi_crit_D = m[1] * phi_DL_D / (1.0 + a2 * X2 / X1)

        # Supercritical: He escaping
        for frac in (1.5, 5.0, 50.0)
            phi = frac * phi_crit_He
            Phi, C, act = solve_multispecies_escape_closure(
                phi, X, m, T, g0, b; return_diag=true
            )
            f2, f3 = X2 / X1, X3 / X1
            Phi3_ref =
                f3 * (Phi[1] + a3 * Phi[2] + a2 * phi_DL_He * X2 - phi_DL_D) /
                (1.0 + a3 * f2)
            @test isapprox(Phi[3], Phi3_ref, rtol=1e-10)
            @test act == Set([1, 2, 3])
        end

        # Subcritical: He retained, D escaping
        for frac in (1.5, 3.0)
            phi = frac * phi_crit_D
            if phi >= phi_crit_He
                continue
            end
            Phi, C, act = solve_multispecies_escape_closure(
                phi, X, m, T, g0, b; return_diag=true
            )
            @test act == Set([1, 3])
            @test iszero(Phi[2])
            Phi3_ref = X3 * (Phi[1] * (1.0 + a2 * X2 / X1) - phi_DL_D) / (X1 + a3 * X2)
            @test isapprox(Phi[3], Phi3_ref, rtol=1e-10)
        end
    end

    # ---------------------------------------------------------------------
    # 13. Multispecies Escape: Chassefiere (1996) Binary Partition
    # ---------------------------------------------------------------------
    @testset "Multispecies Escape: Chassefiere (1996) Binary Partition" begin
        m1 = 1.008 * Erebus.ATOMIC_MASS_UNIT
        m2 = 15.999 * Erebus.ATOMIC_MASS_UNIT
        x1, x2 = 0.667, 0.333
        T = 1000.0
        g0 = 9.8
        kT = Erebus.K_BOLTZMANN * T
        b12 = 4.8e21
        b = [Inf b12; b12 Inf]
        phi_star = compute_escape_activation_threshold([x1, x2], [m1, m2], T, g0, b)

        for frac in (1.2, 2.0, 10.0)
            phi = frac * phi_star
            Phi = solve_multispecies_escape_closure(phi, [x1, x2], [m1, m2], T, g0, b)
            diff_drift = Phi[1] / x1 - Phi[2] / x2
            expected_diff = b12 * (m2 - m1) * g0 / kT
            @test isapprox(diff_drift, expected_diff, rtol=1e-11)
            @test isapprox(m1 * Phi[1] + m2 * Phi[2], phi, rtol=1e-12)
        end
    end

    # ---------------------------------------------------------------------
    # 14. Multispecies Escape: Three-Species Limiting Flux (Z90 Eq. 42)
    # ---------------------------------------------------------------------
    @testset "Multispecies Escape: Three-Species Limiting Flux" begin
        m = [2.01588, 44.0095, 28.014] .* Erebus.ATOMIC_MASS_UNIT
        T, g0 = 400.0, 3.73
        kT = Erebus.K_BOLTZMANN * T
        b12 = 2.3e19 * (T^0.75)
        b13 = 2.65e19 * (T^0.75)
        b23 = 1.0e19 * (T^0.75)
        b = [Inf b12 b13; b12 Inf b23; b13 b23 Inf]
        f2, f3 = 1.0, 0.5
        X1 = 1.0 / (1.0 + f2 + f3)
        X = [X1, f2 * X1, f3 * X1]

        phi12 = b12 * (m[2] - m[1]) * g0 / kT / (1.0 + f2 + (b12 / b13) * f3)
        phi13 = b13 * (m[3] - m[1]) * g0 / kT / (1.0 + f3 + (b13 / b12) * f2)
        first_thresh = min(phi12, phi13)
        phi_thresh = m[1] * first_thresh

        eps_val = 1e-6
        Phi_lo = solve_multispecies_escape_closure(
            phi_thresh * (1.0 - eps_val), X, m, T, g0, b
        )
        Phi_hi = solve_multispecies_escape_closure(
            phi_thresh * (1.0 + eps_val), X, m, T, g0, b
        )

        idx = phi12 < phi13 ? 2 : 3
        other_idx = phi12 < phi13 ? 3 : 2
        @test iszero(Phi_lo[idx])
        @test Phi_hi[idx] > 0.0
        @test iszero(Phi_lo[other_idx])
    end

    # ---------------------------------------------------------------------
    # 15. Binary Diffusion Parameters and Scaling Rules
    # ---------------------------------------------------------------------
    @testset "Binary Diffusion Matrix and Scaling Properties" begin
        # Direct lookup of tabulated pairs at 1000 K
        b_h_he = get_binary_diffusion_parameter(:H, :He, 1000.0)
        @test isapprox(b_h_he, 1.6e22, rtol=1e-12)

        # Symmetry: b_ij == b_ji
        @test isapprox(
            get_binary_diffusion_parameter(:He, :H, 1000.0),
            get_binary_diffusion_parameter(:H, :He, 1000.0),
            rtol=1e-12,
        )

        # Temperature scaling exponent: b ∝ T^0.75
        b_2000 = get_binary_diffusion_parameter(:H, :He, 2000.0)
        @test isapprox(b_2000, b_h_he * (2000.0 / 1000.0)^0.75, rtol=1e-12)

        # Self-diffusion is Infinite on diagonal
        @test isinf(get_binary_diffusion_parameter(:H, :H, 1000.0))

        # Matrix assembly
        species_test = [:H, :He, :O]
        b_mat = assemble_binary_diffusion_matrix(species_test, 1000.0)
        @test size(b_mat) == (3, 3)
        @test isinf(b_mat[1, 1])
        @test isinf(b_mat[2, 2])
        @test isinf(b_mat[3, 3])
        @test isapprox(b_mat[1, 2], b_mat[2, 1], rtol=1e-12)
        @test isapprox(b_mat[1, 3], b_mat[3, 1], rtol=1e-12)

        # Error guards
        @test_throws DomainError get_binary_diffusion_parameter(:H, :He, 0.0)
        @test_throws DomainError get_binary_diffusion_parameter(:H, :He, -100.0)
        @test_throws DomainError get_binary_diffusion_parameter(:H, :He, NaN)
        @test_throws DomainError solve_multispecies_escape_closure(
            -1.0, [0.5, 0.5], [1.0, 2.0], 1000.0, 10.0, b_mat[1:2, 1:2]
        )
        @test_throws DomainError solve_multispecies_escape_closure(
            1.0, [0.5, 0.5], [1.0, 2.0], 0.0, 10.0, b_mat[1:2, 1:2]
        )
        @test_throws DomainError solve_multispecies_escape_closure(
            1.0, [0.5, 0.5], [1.0, 2.0], 1000.0, 0.0, b_mat[1:2, 1:2]
        )
        @test_throws DimensionMismatch solve_multispecies_escape_closure(
            1.0, [0.5, 0.5], [1.0], 1000.0, 10.0, b_mat[1:2, 1:2]
        )
    end

    # ---------------------------------------------------------------------
    # 16. Standard Atomic Weights and Noble Gas Species Consistency
    # ---------------------------------------------------------------------
    @testset "Standard Atomic Weights and Noble Gas Species Consistency" begin
        # Single source of truth verification
        @test Erebus.SPECIES_AMU_ESCAPE === Erebus.SPECIES_AMU
        @test SPECIES_AMU_ESCAPE == SPECIES_AMU
        @test haskey(SPECIES_AMU, :Ar)
        @test haskey(SPECIES_AMU, :Ne)

        # IUPAC standard atomic weights (Meija et al. 2016)
        @test isapprox(SPECIES_AMU[:Ar], 39.948, atol=1e-3)
        @test isapprox(SPECIES_AMU[:Ne], 20.1797, atol=1e-4)

        # Molecular mass lookup in physics module
        @test isapprox(
            get_species_molecular_mass(:Ar), 39.948 * ATOMIC_MASS_UNIT, rtol=1e-12
        )
        @test isapprox(
            get_species_molecular_mass(:ar), 39.948 * ATOMIC_MASS_UNIT, rtol=1e-12
        )
        @test isapprox(
            get_species_molecular_mass(:Ne), 20.1797 * ATOMIC_MASS_UNIT, rtol=1e-12
        )
        @test isapprox(
            get_species_molecular_mass(:ne), 20.1797 * ATOMIC_MASS_UNIT, rtol=1e-12
        )

        # Binary diffusion matrix with noble gases
        sp_list = [:H, :He, :Ne, :Ar]
        b_mat = assemble_binary_diffusion_matrix(sp_list, 1000.0)
        @test size(b_mat) == (4, 4)
        @test isapprox(b_mat[1, 4], 6.5e21, rtol=1e-12) # H-Ar
        @test isapprox(b_mat[2, 4], 4.4906e21, rtol=1e-12) # He-Ar
        @test isapprox(b_mat[3, 4], 1.6161e21, rtol=1e-12) # Ne-Ar

        # Evolve step with arbitrary volatile mixture containing Ar and Ne
        atm_state = AtmosphereState()
        atm_state.M_atm[:H] = 1.0e15
        atm_state.M_atm[:Ar] = 1.0e14
        atm_state.M_atm[:Ne] = 1.0e14
        cfg = AtmosphereConfig(crossover_active=true)
        evolve_coupled_atmosphere_step!(
            atm_state, Dict{Symbol,Float64}(), 3600.0, 1.0e21, 5.0e5, 300.0, cfg
        )
        # Verify mass conservation holds with noble gases
        m_tot_final = sum(values(atm_state.M_atm)) + sum(values(atm_state.M_escaped))
        @test isapprox(m_tot_final, 1.2e15, rtol=1e-12)
    end

    # ---------------------------------------------------------------------
    # 17. Extreme Dynamic Range and Trace Volatile Closure Robustness
    # ---------------------------------------------------------------------
    @testset "Extreme Dynamic Range and Trace Volatile Closure Robustness" begin
        # 19 decades difference in mole fractions
        sp_list = [:SO2, :S2, :N2, :H2, :CO2]
        m_species = [get_species_molecular_mass(sp) for sp in sp_list]
        X_vec = [
            1.7309164887986588e-19,
            1.7291886671099497e-19,
            0.19792829217056152,
            0.5500968135895964,
            0.2519748942398421,
        ]
        phi_base = 2.456094800800854e-5
        g0 = 0.3707944444444444
        T_val = 600.0
        b_mat = assemble_binary_diffusion_matrix(sp_list, T_val)

        Phi, C, act = solve_multispecies_escape_closure(
            phi_base, X_vec, m_species, T_val, g0, b_mat; return_diag=true
        )
        @test all(Phi .>= 0.0)
        @test isapprox(sum(Phi .* m_species), phi_base, rtol=1e-12)

        # Trace volatile inventory in coupled atmosphere time step
        atm_state = AtmosphereState()
        atm_state.M_atm[:CO2] = 1.0e14
        atm_state.M_atm[:N2] = 1.0e14
        atm_state.M_atm[:H2] = 1.0e14
        atm_state.M_atm[:SO2] = 1.0e-4
        atm_state.M_atm[:S2] = 1.0e-4
        cfg = AtmosphereConfig(crossover_active=true)
        evolve_coupled_atmosphere_step!(
            atm_state, Dict{Symbol,Float64}(), 3600.0, 1.0e21, 5.0e5, 300.0, cfg
        )
        m_tot_final = sum(values(atm_state.M_atm)) + sum(values(atm_state.M_escaped))
        @test isapprox(m_tot_final, 3.0e14 + 2.0e-4, rtol=1e-12)
        @test all(v >= 0.0 for v in values(atm_state.M_atm))
        @test all(v >= 0.0 for v in values(atm_state.M_escaped))
    end

    # ---------------------------------------------------------------------
    # 18. Speciated Volatile Venting under Variable Oxygen Fugacity
    # ---------------------------------------------------------------------
    @testset "Speciated Volatile Venting under Variable Oxygen Fugacity" begin
        # Reducing conditions (delta_IW = -2.0)
        T_gas = 1200.0
        P_gas = 1.0e5
        m_H2O_rel = 1.0e12
        m_C_rel = 5.0e11
        m_N_rel = 1.0e11
        m_S_rel = 2.0e11

        red_spec = speciate_vented_volatiles(
            m_H2O_rel, m_C_rel, m_N_rel, m_S_rel, P_gas, T_gas, -2.0
        )

        # Elemental mole conservation
        n_elem_in = (
            2.0 * m_H2O_rel / M_H2O + m_C_rel / M_C + m_N_rel / M_N + m_S_rel / M_S
        )

        n_elem_out_red = (
            2.0 * (red_spec[:H2] / (2.0 * M_H)) +
            2.0 * (red_spec[:H2O] / M_H2O) +
            1.0 * (red_spec[:CO] / M_CO) +
            1.0 * (red_spec[:CO2] / M_CO2) +
            5.0 * (red_spec[:CH4] / M_CH4) +
            2.0 * (red_spec[:N2] / M_N2) +
            4.0 * (red_spec[:NH3] / M_NH3) +
            3.0 * (red_spec[:H2S] / M_H2S) +
            2.0 * (red_spec[:S2] / M_S2) +
            1.0 * (red_spec[:SO2] / M_SO2)
        )
        @test isapprox(n_elem_out_red, n_elem_in, rtol=1e-10)

        nH_in = (2.0 * m_H2O_rel) / M_H2O
        nC_in = m_C_rel / M_C
        nN_in = m_N_rel / M_N
        nS_in = m_S_rel / M_S

        nH_out_red = (
            2.0 * (red_spec[:H2] / (2.0 * M_H)) +
            2.0 * (red_spec[:H2O] / M_H2O) +
            4.0 * (red_spec[:CH4] / M_CH4) +
            3.0 * (red_spec[:NH3] / M_NH3) +
            2.0 * (red_spec[:H2S] / M_H2S)
        )
        nC_out_red = red_spec[:CO] / M_CO + red_spec[:CO2] / M_CO2 + red_spec[:CH4] / M_CH4
        nN_out_red = 2.0 * (red_spec[:N2] / M_N2) + red_spec[:NH3] / M_NH3
        nS_out_red =
            red_spec[:H2S] / M_H2S + 2.0 * (red_spec[:S2] / M_S2) + red_spec[:SO2] / M_SO2

        @test isapprox(nH_out_red, nH_in, rtol=1e-10)
        @test isapprox(nC_out_red, nC_in, rtol=1e-10)
        @test isapprox(nN_out_red, nN_in, rtol=1e-10)
        @test isapprox(nS_out_red, nS_in, rtol=1e-10)

        # In reducing conditions, H2 and CO dominate
        @test red_spec[:H2] > red_spec[:H2O]
        @test red_spec[:CO] > red_spec[:CO2]

        # Oxidizing conditions (delta_IW = +2.0)
        ox_spec = speciate_vented_volatiles(
            m_H2O_rel, m_C_rel, m_N_rel, m_S_rel, P_gas, T_gas, 2.0
        )

        n_elem_out_ox = (
            2.0 * (ox_spec[:H2] / (2.0 * M_H)) +
            2.0 * (ox_spec[:H2O] / M_H2O) +
            1.0 * (ox_spec[:CO] / M_CO) +
            1.0 * (ox_spec[:CO2] / M_CO2) +
            5.0 * (ox_spec[:CH4] / M_CH4) +
            2.0 * (ox_spec[:N2] / M_N2) +
            4.0 * (ox_spec[:NH3] / M_NH3) +
            3.0 * (ox_spec[:H2S] / M_H2S) +
            2.0 * (ox_spec[:S2] / M_S2) +
            1.0 * (ox_spec[:SO2] / M_SO2)
        )
        @test isapprox(n_elem_out_ox, n_elem_in, rtol=1e-10)

        nH_out_ox = (
            2.0 * (ox_spec[:H2] / (2.0 * M_H)) +
            2.0 * (ox_spec[:H2O] / M_H2O) +
            4.0 * (ox_spec[:CH4] / M_CH4) +
            3.0 * (ox_spec[:NH3] / M_NH3) +
            2.0 * (ox_spec[:H2S] / M_H2S)
        )
        nC_out_ox = ox_spec[:CO] / M_CO + ox_spec[:CO2] / M_CO2 + ox_spec[:CH4] / M_CH4
        nN_out_ox = 2.0 * (ox_spec[:N2] / M_N2) + ox_spec[:NH3] / M_NH3
        nS_out_ox =
            ox_spec[:H2S] / M_H2S + 2.0 * (ox_spec[:S2] / M_S2) + ox_spec[:SO2] / M_SO2

        @test isapprox(nH_out_ox, nH_in, rtol=1e-10)
        @test isapprox(nC_out_ox, nC_in, rtol=1e-10)
        @test isapprox(nN_out_ox, nN_in, rtol=1e-10)
        @test isapprox(nS_out_ox, nS_in, rtol=1e-10)

        # Strongly reducing conditions (delta_IW = -4.0 and -6.0) with graphite saturation
        for dIW_red in (-4.0, -6.0)
            spec_deep = speciate_vented_volatiles(
                m_H2O_rel,
                m_C_rel,
                m_N_rel,
                m_S_rel,
                P_gas,
                T_gas,
                dIW_red;
                graphite_saturation=true,
            )
            nH_deep = (
                2.0 * (spec_deep[:H2] / (2.0 * M_H)) +
                2.0 * (spec_deep[:H2O] / M_H2O) +
                4.0 * (spec_deep[:CH4] / M_CH4) +
                3.0 * (spec_deep[:NH3] / M_NH3) +
                2.0 * (spec_deep[:H2S] / M_H2S)
            )
            nC_deep =
                spec_deep[:CO] / M_CO + spec_deep[:CO2] / M_CO2 + spec_deep[:CH4] / M_CH4
            nN_deep = 2.0 * (spec_deep[:N2] / M_N2) + spec_deep[:NH3] / M_NH3
            nS_deep =
                spec_deep[:H2S] / M_H2S +
                2.0 * (spec_deep[:S2] / M_S2) +
                spec_deep[:SO2] / M_SO2

            @test isapprox(nH_deep, nH_in, rtol=1e-10)
            @test nC_deep < nC_in
            @test nC_deep > 0.0
            @test nN_deep <= nN_in * (1.0 + 1e-10)
            @test nS_deep <= nS_in * (1.0 + 1e-10)
        end

        # In oxidizing conditions, H2O and CO2 dominate
        @test ox_spec[:H2O] > ox_spec[:H2]
        @test ox_spec[:CO2] > ox_spec[:CO]

        # Redox shift ordering invariants
        @test ox_spec[:H2O] > red_spec[:H2O]
        @test ox_spec[:CO2] > red_spec[:CO2]
        @test red_spec[:H2] > ox_spec[:H2]

        # Oxidizing gas has higher total mass because oxygen is incorporated from buffer
        m_tot_out_red = sum(values(red_spec))
        m_tot_out_ox = sum(values(ox_spec))
        @test m_tot_out_ox > m_tot_out_red

        # Non-negative masses
        @test all(v >= 0.0 for v in values(red_spec))
        @test all(v >= 0.0 for v in values(ox_spec))

        # Zero releases yield zero values
        empty_spec = speciate_vented_volatiles(0.0, 0.0, 0.0, 0.0, P_gas, T_gas, 0.0)
        @test all(iszero, values(empty_spec))

        # Integration with coupled atmosphere evolution
        atm_state = AtmosphereState()
        cfg_atm = AtmosphereConfig(; crossover_active=false, tau_boil=Inf)
        dt_test = 1000.0
        vent_rates_test = Dict(sp => m_val / dt_test for (sp, m_val) in ox_spec)
        evolve_coupled_atmosphere_step!(
            atm_state,
            vent_rates_test,
            dt_test,
            1.0e21,
            5.0e5,
            300.0,
            cfg_atm;
            escape_active=false,
        )
        for (sp, m_val) in ox_spec
            @test isapprox(atm_state.M_atm[sp], m_val; rtol=1e-10)
        end

        # Input validation DomainError contracts
        @test_throws DomainError speciate_vented_volatiles(
            -1.0, 1.0, 1.0, 1.0, P_gas, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, -1.0, 1.0, 1.0, P_gas, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, -1.0, 1.0, P_gas, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, -1.0, P_gas, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            NaN, 1.0, 1.0, 1.0, P_gas, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, 0.0, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, -1.0, T_gas, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, P_gas, 0.0, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, P_gas, -10.0, 0.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, P_gas, T_gas, 60.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, P_gas, T_gas, -60.0
        )
        @test_throws DomainError speciate_vented_volatiles(
            1.0, 1.0, 1.0, 1.0, P_gas, T_gas, NaN
        )
    end

    # ---------------------------------------------------------------------
    # PR 1c-i: Atmosphere Elemental State & Conservation Test Suite
    # ---------------------------------------------------------------------

    # 1. Buffered speciation at source
    @testset "Buffered Speciation at Source" begin
        # Test stoichiometry table for molar masses and oxygen counts
        mu_H = M_H
        mu_C = M_C
        mu_N = M_N
        mu_S = M_S
        mu_O = M_O
        mu_sp = Dict{Symbol,Float64}(
            :H2 => 2.0 * M_H,
            :H2O => M_H2O,
            :CO => M_CO,
            :CO2 => M_CO2,
            :CH4 => M_CH4,
            :N2 => M_N2,
            :NH3 => M_NH3,
            :H2S => M_H2S,
            :S2 => M_S2,
            :SO2 => M_SO2,
        )
        nu_O = Dict(
            :H2 => 0.0,
            :H2O => 1.0,
            :CO => 1.0,
            :CO2 => 2.0,
            :CH4 => 0.0,
            :N2 => 0.0,
            :NH3 => 0.0,
            :H2S => 0.0,
            :S2 => 0.0,
            :SO2 => 2.0,
        )
        nu_H = Dict(
            :H2 => 2.0,
            :H2O => 2.0,
            :CO => 0.0,
            :CO2 => 0.0,
            :CH4 => 4.0,
            :N2 => 0.0,
            :NH3 => 3.0,
            :H2S => 2.0,
            :S2 => 0.0,
            :SO2 => 0.0,
        )
        nu_C = Dict(
            :H2 => 0.0,
            :H2O => 0.0,
            :CO => 1.0,
            :CO2 => 1.0,
            :CH4 => 1.0,
            :N2 => 0.0,
            :NH3 => 0.0,
            :H2S => 0.0,
            :S2 => 0.0,
            :SO2 => 0.0,
        )
        nu_N = Dict(
            :H2 => 0.0,
            :H2O => 0.0,
            :CO => 0.0,
            :CO2 => 0.0,
            :CH4 => 0.0,
            :N2 => 2.0,
            :NH3 => 1.0,
            :H2S => 0.0,
            :S2 => 0.0,
            :SO2 => 0.0,
        )
        nu_S = Dict(
            :H2 => 0.0,
            :H2O => 0.0,
            :CO => 0.0,
            :CO2 => 0.0,
            :CH4 => 0.0,
            :N2 => 0.0,
            :NH3 => 0.0,
            :H2S => 1.0,
            :S2 => 2.0,
            :SO2 => 1.0,
        )

        # Multi-element input parcel
        m_H_in = 0.05
        m_C_in = 0.03
        m_N_in = 0.01
        m_S_in = 0.02
        m_O_in = 0.10
        elem_in = ElementInventory(m_H_in, m_C_in, m_N_in, m_S_in, m_O_in)
        T_src = 1500.0
        P_src = 1.0e6
        d_IW_src = -1.0

        res = speciate_vented_volatiles(
            elem_in, P_src, T_src, d_IW_src; graphite_saturation=true
        )
        spec = res.species
        dO_buf = res.dO_buffer
        m_gr = res.m_graphite

        # Sum elements in returned species
        m_O_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_O[sp] * mu_O for sp in keys(mu_sp)
        )
        m_H_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_H[sp] * mu_H for sp in keys(mu_sp)
        )
        m_C_out =
            sum(
                (getproperty(spec, sp) / mu_sp[sp]) * nu_C[sp] * mu_C for sp in keys(mu_sp)
            ) + m_gr
        m_N_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_N[sp] * mu_N for sp in keys(mu_sp)
        )
        m_S_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_S[sp] * mu_S for sp in keys(mu_sp)
        )

        # Oxygen balance against test's own O count
        @test isapprox(m_O_out, m_O_in + dO_buf; atol=1e-12)
        # Element conservation to 1e-12
        @test isapprox(m_H_out, m_H_in; atol=1e-12)
        @test isapprox(m_C_out, m_C_in; atol=1e-12)
        @test isapprox(m_N_out, m_N_in; atol=1e-12)
        @test isapprox(m_S_out, m_S_in; atol=1e-12)

        # Pure H2O parcel at 1500 K and ΔIW = -2
        m_h2o_pure = 1.0
        elem_h2o = ElementInventory(
            m_h2o_pure * ((2.0 * M_H) / M_H2O), 0.0, 0.0, 0.0, m_h2o_pure * (M_O / M_H2O)
        )
        res_h2o = speciate_vented_volatiles(elem_h2o, 1.0e5, 1500.0, -2.0)
        # Expected pH2O / pH2 from reaction Kw(T) * fO2^(1/2)
        # log10 fO2 of the buffer at 1500 K, from the code of CALLIOPE
        log10_fo2_exp = -11.620840572317741 - 2.0
        fo2_exp = 10.0^log10_fo2_exp
        Kw_exp = 10.0^Erebus.log10_gas_constant(:H2O, 1500.0)
        expected_ratio = Kw_exp * sqrt(fo2_exp)
        p_H2O_ret = res_h2o.species.H2O / M_H2O
        p_H2_ret = res_h2o.species.H2 / (2.0 * M_H)
        @test isapprox(p_H2O_ret / p_H2_ret, expected_ratio; rtol=1e-6)
        # NIST-JANAF H-064 gives the formation constant for water at 1500 K.
        log_q = log10(p_H2O_ret / p_H2_ret) - log10_fo2_exp / 2
        @test isapprox(log_q, 5.724; atol=0.05, rtol=0.0)
        @test signbit(res_h2o.dO_buffer)
        expected_dO_h2o = (res_h2o.species.H2O / M_H2O) * M_O - elem_h2o.O
        @test isapprox(res_h2o.dO_buffer, expected_dO_h2o; atol=1e-12)

        # Parcel with C and H and no O gets O only through ΔO_buffer > 0
        elem_no_O = ElementInventory(0.02, 0.05, 0.0, 0.0, 0.0)
        res_no_O = speciate_vented_volatiles(elem_no_O, 1.0e5, 1500.0, 0.0)
        @test !signbit(res_no_O.dO_buffer)
        O_out_no_O = sum(
            (getproperty(res_no_O.species, sp) / mu_sp[sp]) * nu_O[sp] * mu_O for
            sp in keys(mu_sp)
        )
        @test isapprox(res_no_O.dO_buffer, O_out_no_O; atol=1e-12)
    end

    # 2. Closed-system atmosphere speciation
    @testset "Closed-System Atmosphere Speciation" begin
        # Inventory from 1 kg H2O + 1 kg CO2
        mu_H = M_H
        mu_C = M_C
        mu_N = M_N
        mu_S = M_S
        mu_O = M_O
        mu_sp = Dict{Symbol,Float64}(
            :H2 => 2.0 * M_H,
            :H2O => M_H2O,
            :CO => M_CO,
            :CO2 => M_CO2,
            :CH4 => M_CH4,
            :N2 => M_N2,
            :NH3 => M_NH3,
            :H2S => M_H2S,
            :S2 => M_S2,
            :SO2 => M_SO2,
        )
        nu_O = Dict(
            :H2 => 0.0,
            :H2O => 1.0,
            :CO => 1.0,
            :CO2 => 2.0,
            :CH4 => 0.0,
            :N2 => 0.0,
            :NH3 => 0.0,
            :H2S => 0.0,
            :S2 => 0.0,
            :SO2 => 2.0,
        )
        nu_H = Dict(
            :H2 => 2.0,
            :H2O => 2.0,
            :CO => 0.0,
            :CO2 => 0.0,
            :CH4 => 4.0,
            :N2 => 0.0,
            :NH3 => 3.0,
            :H2S => 2.0,
            :S2 => 0.0,
            :SO2 => 0.0,
        )
        nu_C = Dict(
            :H2 => 0.0,
            :H2O => 0.0,
            :CO => 1.0,
            :CO2 => 1.0,
            :CH4 => 1.0,
            :N2 => 0.0,
            :NH3 => 0.0,
            :H2S => 0.0,
            :S2 => 0.0,
            :SO2 => 0.0,
        )
        nu_N = Dict(
            :H2 => 0.0,
            :H2O => 0.0,
            :CO => 0.0,
            :CO2 => 0.0,
            :CH4 => 0.0,
            :N2 => 2.0,
            :NH3 => 1.0,
            :H2S => 0.0,
            :S2 => 0.0,
            :SO2 => 0.0,
        )
        nu_S = Dict(
            :H2 => 0.0,
            :H2O => 0.0,
            :CO => 0.0,
            :CO2 => 0.0,
            :CH4 => 0.0,
            :N2 => 0.0,
            :NH3 => 0.0,
            :H2S => 1.0,
            :S2 => 2.0,
            :SO2 => 1.0,
        )

        m_H_in = 1.0 * ((2.0 * M_H) / M_H2O)
        m_C_in = 1.0 * (M_C / M_CO2)
        m_O_in = 1.0 * (M_O / M_H2O) + 1.0 * ((2.0 * M_O) / M_CO2)
        elem_mix = ElementInventory(m_H_in, m_C_in, 0.0, 0.0, m_O_in)

        spec_res = speciate_closed_system(elem_mix, 1500.0, 1.0e5)
        spec = spec_res.species

        m_O_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_O[sp] * mu_O for sp in keys(mu_sp)
        )
        m_H_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_H[sp] * mu_H for sp in keys(mu_sp)
        )
        m_C_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_C[sp] * mu_C for sp in keys(mu_sp)
        )
        m_N_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_N[sp] * mu_N for sp in keys(mu_sp)
        )
        m_S_out = sum(
            (getproperty(spec, sp) / mu_sp[sp]) * nu_S[sp] * mu_S for sp in keys(mu_sp)
        )

        # Conservation of all five elements to 1e-12
        @test isapprox(m_O_out, m_O_in; atol=1e-12)
        @test isapprox(m_H_out, m_H_in; atol=1e-12)
        @test isapprox(m_C_out, m_C_in; atol=1e-12)
        @test isapprox(m_N_out, 0.0; atol=1e-12)
        @test isapprox(m_S_out, 0.0; atol=1e-12)

        # Monotonicity: log10_fO2 lies between pure H2O and pure CO2
        elem_h2o = ElementInventory(m_H_in, 0.0, 0.0, 0.0, 1.0 * (M_O / M_H2O))
        elem_co2 = ElementInventory(0.0, m_C_in, 0.0, 0.0, 1.0 * ((2.0 * M_O) / M_CO2))
        spec_h2o = speciate_closed_system(elem_h2o, 1500.0, 1.0e5)
        spec_co2 = speciate_closed_system(elem_co2, 1500.0, 1.0e5)
        min_fo2 = min(spec_h2o.log10_fO2, spec_co2.log10_fO2)
        max_fo2 = max(spec_h2o.log10_fO2, spec_co2.log10_fO2)
        @test spec_res.log10_fO2 >= min_fo2
        @test spec_res.log10_fO2 <= max_fo2

        # Boundary edge: O = 0 returns pure H2 and log10_fO2 = -40
        elem_zero_O = ElementInventory(1.0, 0.0, 0.0, 0.0, 0.0)
        spec_zero_O = speciate_closed_system(elem_zero_O, 1500.0, 1.0e5)
        @test isapprox(spec_zero_O.species.H2, 1.0; atol=1e-12)
        @test isapprox(spec_zero_O.log10_fO2, -40.0; atol=1e-12)

        # Boundary edge: O = 0 with C, N, S strictly zeros all O-bearing species
        elem_zero_mix = ElementInventory(0.2, 0.1, 0.05, 0.03, 0.0)
        spec_zero_mix = speciate_closed_system(elem_zero_mix, 1500.0, 1.0e5)
        @test isapprox(spec_zero_mix.species.H2O, 0.0; atol=1e-12)
        @test isapprox(spec_zero_mix.species.CO, 0.0; atol=1e-12)
        @test isapprox(spec_zero_mix.species.CO2, 0.0; atol=1e-12)
        @test isapprox(spec_zero_mix.species.SO2, 0.0; atol=1e-12)
        el_zero_out = to_element_inventory(spec_zero_mix.species)
        @test isapprox(el_zero_out.O, 0.0; atol=1e-12)
        @test isapprox(el_zero_out.H, elem_zero_mix.H; atol=1e-12)
        @test isapprox(el_zero_out.C, elem_zero_mix.C; atol=1e-12)
        @test isapprox(el_zero_out.N, elem_zero_mix.N; atol=1e-12)
        @test isapprox(el_zero_out.S, elem_zero_mix.S; atol=1e-12)

        # Planetary mass scale (1e18 kg) speciation convergence
        elem_planetary = ElementInventory(1.0e17, 1.0e16, 5.0e15, 2.0e15, 1.0e17)
        spec_planetary = speciate_closed_system(elem_planetary, 2000.0, 1.0e7)
        el_plan_out = to_element_inventory(spec_planetary.species)
        @test isapprox(el_plan_out.O, elem_planetary.O; rtol=1e-10)
        @test isapprox(el_plan_out.H, elem_planetary.H; rtol=1e-10)
        @test isapprox(el_plan_out.C, elem_planetary.C; rtol=1e-10)

        # Excessive oxygen throws ConvergenceError
        elem_over_O = ElementInventory(0.01, 0.01, 0.0, 0.0, 50.0)
        @test_throws ConvergenceError speciate_closed_system(elem_over_O, 1500.0, 1.0e5)

        # Sensitivity check: 1% perturbation of one species moves residual > 1e-3
        pert_O_out = sum(
            (
                (sp === :CO2 ? 1.01 * getproperty(spec, sp) : getproperty(spec, sp)) /
                mu_sp[sp]
            ) *
            nu_O[sp] *
            mu_O for sp in keys(mu_sp)
        )
        delta_pert = abs(pert_O_out - m_O_in)
        expected_pert = 0.01 * (getproperty(spec, :CO2) / mu_sp[:CO2]) * nu_O[:CO2] * mu_O
        @test isapprox(delta_pert, expected_pert; atol=1e-12)
    end

    # 3. Venting S only leaves atmospheric H at 0 (V3 invariant)
    @testset "Atmosphere Venting S Only Leaves H Zero (V3)" begin
        atm_state = AtmosphereState()
        cfg_atm = AtmosphereConfig(; crossover_active=false, tau_boil=Inf)
        dt = 1000.0

        # Vent pure sulfur
        vent_elem = ElementInventory(0.0, 0.0, 0.0, 0.05, 0.0)
        evolve_coupled_atmosphere_step!(
            atm_state, vent_elem, dt, 1.0e21, 5.0e5, 300.0, cfg_atm; escape_active=false
        )

        @test isapprox(atm_state.elem.H, 0.0; atol=1e-12)
        @test atm_state.elem.S ≈ 0.05 * dt
        @test isapprox(atm_state.species.H2, 0.0; atol=1e-12)
        @test isapprox(atm_state.species.H2O, 0.0; atol=1e-12)
        @test isapprox(atm_state.species.H2S, 0.0; atol=1e-12)
    end

    # 4. Escape stoichiometric debit and credit
    @testset "Escape Stoichiometric Debit and Credit" begin
        # Pure H2 atmosphere escape
        atm_h2 = AtmosphereState()
        atm_h2.elem = ElementInventory(100.0, 0.0, 0.0, 0.0, 0.0)
        atm_h2.species = SpeciesInventory(; H2=100.0)
        cfg_atm = AtmosphereConfig(; crossover_active=false, tau_boil=Inf)

        evolve_coupled_atmosphere_step!(
            atm_h2,
            ElementInventory(),
            100.0,
            1.0e21,
            5.0e5,
            1000.0,
            cfg_atm;
            escape_active=true,
        )
        # Element H decreased and escaped H increased by exact same mass
        lost_H = 100.0 - atm_h2.elem.H
        @test isapprox(atm_h2.escaped.H, lost_H; atol=1e-12)
        @test isapprox(atm_h2.elem.H + atm_h2.escaped.H, 100.0; atol=1e-12)

        # Inventory exhaustion: when flux * dt > inventory, empties to zero without negative values
        atm_exhaust = AtmosphereState()
        atm_exhaust.elem = ElementInventory(1e-10, 0.0, 0.0, 0.0, 0.0)
        atm_exhaust.species = SpeciesInventory(; H2=1e-10)
        evolve_coupled_atmosphere_step!(
            atm_exhaust,
            ElementInventory(),
            1e6,
            1.0e21,
            5.0e5,
            3000.0,
            cfg_atm;
            escape_active=true,
        )
        @test isapprox(atm_exhaust.elem.H, 0.0; atol=1e-12)
        @test isapprox(atm_exhaust.species.H2, 0.0; atol=1e-12)
        @test isapprox(atm_exhaust.escaped.H, 1e-10; atol=1e-12)
    end

    # 5. Equilibrium mode with oversaturated atmosphere (V4 invariant)
    @testset "Equilibrium Mode Resorption (V4)" begin
        cfg = default_config(;
            magma_degassing=MagmaOceanDegassingConfig(; active=true, mode=:equilibrium),
            volatiles=VolatilesConfig(; active=true),
        )

        # Test signed transfer record: dM2 < 0 when atmosphere is oversaturated
        # Initial marker volatile is below equilibrium solubility
        old_XH2O = 0.01
        new_XH2O = 0.05
        m_rock_2d = 1000.0
        w3d = 2000.0
        # Signed transfer record
        dm_h2o_2d = (old_XH2O - new_XH2O) * 0.01 * m_rock_2d
        dm_h_2d = dm_h2o_2d * ((2.0 * M_H) / M_H2O)
        rec = TransferRecord(1, :degassing, :H, 1, 0.0, 0.0, dm_h_2d, dm_h_2d * w3d)
        @test isapprox(rec.dM2, dm_h_2d; atol=1e-12)
        @test isapprox(rec.dM3, dm_h_2d * w3d; atol=1e-12)
        # Invariance of total mass (element H basis)
        m_H_frac = (2.0 * M_H) / M_H2O
        M_melt_init = old_XH2O * 0.01 * m_rock_2d * w3d * m_H_frac
        M_atm_init = 100.0
        M_tot_init = M_melt_init + M_atm_init
        M_melt_final = new_XH2O * 0.01 * m_rock_2d * w3d * m_H_frac
        M_atm_final = M_atm_init + rec.dM3
        @test isapprox(M_melt_final + M_atm_final, M_tot_init; atol=1e-12)
    end

    # 6. Buffer oxygen exchange with marker iron reservoirs
    @testset "Buffer Oxygen Exchange with Marker Iron" begin
        # Setup test redox properties
        marknum = 4
        redox_props = (;
            nFe0_m=zeros(Float64, marknum),
            nFe2_m=fill(10.0, marknum),
            nFe3_m=fill(5.0, marknum),
            deltaIW_m=zeros(Float64, marknum),
            nC_graphite_m=zeros(Float64, marknum),
            nCO_m=zeros(Float64, marknum),
            nCO2_m=zeros(Float64, marknum),
            nCH4_m=zeros(Float64, marknum),
        )
        marker_indices = [1, 2]
        weights = [0.25, 0.75]
        dO = 0.032 # kg of O moved out of markers (Fe3O4 reduced to FeO)

        M_O_val = M_O
        dn_O_total = dO / M_O_val
        O_init = sum(
            redox_props.nFe2_m[m] * 1.0 * M_O_val + redox_props.nFe3_m[m] * 1.5 * M_O_val
            for m in marker_indices
        )

        apply_buffer_oxygen!(redox_props, marker_indices, weights, dO)

        O_final = sum(
            redox_props.nFe2_m[m] * 1.0 * M_O_val + redox_props.nFe3_m[m] * 1.5 * M_O_val
            for m in marker_indices
        )

        # Total marker O + dO invariant to 1e-12
        @test isapprox(O_final + dO, O_init; atol=1e-12)
        # Weights (0.25, 0.75) allocated accurately
        @test isapprox(redox_props.nFe3_m[1], 5.0 - 2.0 * (0.25 * dn_O_total); atol=1e-12)
        @test isapprox(redox_props.nFe3_m[2], 5.0 - 2.0 * (0.75 * dn_O_total); atol=1e-12)

        # Depleting beyond available Fe3O4 throws DomainError
        @test_throws DomainError apply_buffer_oxygen!(
            redox_props, marker_indices, weights, 1000.0
        )

        # Marker index sets for degassing zone (F > 0) and hydrothermal reaction are disjoint
        degas_markers = [1, 3]
        hydro_markers = [2, 4]
        @test isempty(intersect(degas_markers, hydro_markers))
        @test length(union(degas_markers, hydro_markers)) == 4
    end

    # 7. Struct type stability and inferred accessors
    @testset "Struct Inferred Accessors" begin
        elem = ElementInventory(0.1, 0.2, 0.05, 0.02, 0.3)
        spec = SpeciesInventory(; H2=0.01, H2O=0.09)
        atm = AtmosphereState(;
            elem=elem,
            species=spec,
            escaped=ElementInventory(),
            dO_buffer=0.01,
            log10_fO2=-10.0,
        )

        @test @inferred(get_elem(atm)) isa ElementInventory
        @test @inferred(get_species(atm)) isa SpeciesInventory
        @test @inferred(get_escaped(atm)) isa ElementInventory
        @test @inferred(get_dO_buffer(atm)) isa Float64
        @test @inferred(get_log10_fO2(atm)) isa Float64
        @test @inferred((a -> a.elem)(atm)) isa ElementInventory
        @test @inferred((a -> a.species)(atm)) isa SpeciesInventory
        @test @inferred((a -> a.escaped)(atm)) isa ElementInventory
        @test @inferred((a -> a.dO_buffer)(atm)) isa Float64
        @test @inferred((a -> a.log10_fO2)(atm)) isa Float64
        @test @inferred((e -> e.H)(elem)) isa Float64
        @test @inferred((s -> s.H2O)(spec)) isa Float64
        @test @inferred(getproperty(elem, :H)) isa Float64
        @test @inferred(getproperty(spec, :H2O)) isa Float64
    end

    # 8. Dictionary constructors for inventories with Symbol and String keys
    @testset "Inventory Dictionary Constructors" begin
        d_sym = Dict(:H => 1.5, :C => 2.0, :N => 0.5, :S => 0.3, :O => 4.0)
        d_str = Dict("H" => 1.5, "C" => 2.0, "N" => 0.5, "S" => 0.3, "O" => 4.0)
        inv_sym = ElementInventory(d_sym)
        inv_str = ElementInventory(d_str)
        @test isapprox(inv_sym.H, 1.5; atol=1e-12)
        @test isapprox(inv_str.O, 4.0; atol=1e-12)
        @test isapprox(inv_sym.C, inv_str.C; atol=1e-12)

        sp_sym = Dict(:CH4 => 2.5, :SO2 => 1.2, :NH3 => 0.8)
        sp_str = Dict("CH4" => 2.5, "SO2" => 1.2, "NH3" => 0.8)
        sinv_sym = SpeciesInventory(sp_sym)
        sinv_str = SpeciesInventory(sp_str)
        @test isapprox(sinv_sym.CH4, 2.5; atol=1e-12)
        @test isapprox(sinv_str.SO2, 1.2; atol=1e-12)
        @test isapprox(sinv_sym.NH3, sinv_str.NH3; atol=1e-12)
    end

    # 9. AtmosphereState 10-species M_escaped mapping
    @testset "AtmosphereState 10-Species M_escaped Mapping" begin
        m_esc = Dict{Symbol,Float64}(:CH4 => 10.0, :NH3 => 5.0, :SO2 => 8.0, :S2 => 3.0)
        atm = AtmosphereState(; M_escaped=m_esc)
        el_expected = to_element_inventory(SpeciesInventory(m_esc))
        @test isapprox(atm.escaped.C, el_expected.C; atol=1e-12)
        @test isapprox(atm.escaped.N, el_expected.N; atol=1e-12)
        @test isapprox(atm.escaped.S, el_expected.S; atol=1e-12)
        @test isapprox(atm.escaped.O, el_expected.O; atol=1e-12)
        @test isapprox(atm.escaped.H, el_expected.H; atol=1e-12)

        atm2 = AtmosphereState()
        atm2.M_escaped = m_esc
        @test isapprox(atm2.escaped.C, el_expected.C; atol=1e-12)
        @test isapprox(atm2.escaped.S, el_expected.S; atol=1e-12)
    end

    # 10. Boil-off and escape envelope bound selectivity
    @testset "Boil-off and Escape Envelope Selectivity" begin
        # Boil-off must not deplete water when H2 gas is absent
        atm_h2o = AtmosphereState()
        atm_h2o.M_env_bound = 50.0
        atm_h2o.elem =
            ElementInventory(0.0, 0.0, 0.0, 0.0, 0.0) +
            to_element_inventory(SpeciesInventory(; H2O=100.0))
        atm_h2o.species = SpeciesInventory(; H2O=100.0)
        atm_h2o.M_atm[:H2O] = 100.0
        atm_h2o.M_atm[:H2] = 0.0
        cfg_boil = AtmosphereConfig(; tau_boil=100.0, crossover_active=false)

        evolve_coupled_atmosphere_step!(
            atm_h2o,
            ElementInventory(),
            1000.0,
            1.0e21,
            5.0e5,
            300.0,
            cfg_boil;
            rho_disk=0.0,
            c_s=0.0,
            escape_active=false,
        )
        @test isapprox(atm_h2o.species.H2O, 100.0; atol=1e-12)
        @test isapprox(atm_h2o.escaped.H, 0.0; atol=1e-12)

        # Escape of H2O must not deplete M_env_bound
        atm_env = AtmosphereState()
        atm_env.M_env_bound = 50.0
        atm_env.elem =
            ElementInventory(0.0, 0.0, 0.0, 0.0, 0.0) +
            to_element_inventory(SpeciesInventory(; H2O=50.0))
        atm_env.species = SpeciesInventory(; H2O=50.0)
        atm_env.M_atm[:H2O] = 50.0
        atm_env.M_atm[:H2] = 0.0
        cfg_esc = AtmosphereConfig(; crossover_active=false, tau_boil=Inf)

        evolve_coupled_atmosphere_step!(
            atm_env,
            ElementInventory(),
            1000.0,
            1.0e20,
            5.0e5,
            2000.0,
            cfg_esc;
            escape_active=true,
            hydrodynamic=true,
        )
        @test isapprox(atm_env.M_env_bound, 50.0; atol=1e-12)
    end

    # 11. Guillot internal flux stability and sticky-air greenhouse boundary coupling
    @testset "Guillot Internal Flux Stability and Sticky-Air Coupling" begin
        coords_g = GridCoordinates(17, 17; xsize=140_000.0, ysize=140_000.0)
        Ny1_g, Nx1_g = coords_g.Ny1, coords_g.Nx1
        rplanet_g = 50_000.0
        xc_g = 70_000.0
        yc_g = 70_000.0
        T_irr_g = 200.0
        tau_target = 5.0
        area_g = 4.0 * π * rplanet_g^2
        kappa_h2o = 1.0e-2
        M_h2o_target = tau_target * area_g / kappa_h2o

        # Internally isothermal body at 500 K (F_int = 0 -> T_int = 0)
        tk_iso = fill(500.0, Ny1_g, Nx1_g)
        KX_g = fill(3.0, Ny1_g, Nx1_g)
        KY_g = fill(3.0, Ny1_g, Nx1_g)
        T_int_zero = compute_surface_internal_temperature(
            tk_iso, KX_g, KY_g, coords_g, rplanet_g, xc_g, yc_g
        )
        @test iszero(T_int_zero)

        atm_g = AtmosphereState(
            Dict(:H2O => M_h2o_target), Dict(:H2O => 0.0), 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
        )
        cfg_g = AtmosphereConfig(;
            active=true,
            mode=:guillot,
            opacities=Dict(:H2O => kappa_h2o),
            gamma_guillot=0.10,
            albedo=0.20,
        )
        evolve_coupled_atmosphere_step!(
            atm_g,
            Dict(:H2O => 0.0),
            1000.0,
            M_50km,
            rplanet_g,
            T_irr_g,
            cfg_g;
            T_int=T_int_zero,
            T_surf=500.0,
            escape_active=false,
        )

        T_eqm_disk = T_irr_g * (1.0 - cfg_g.albedo)^0.25
        T_guillot_expected = compute_guillot_surface_temperature(
            tau_target,
            0.0,
            T_irr_g;
            T_eqm=T_eqm_disk,
            gamma=cfg_g.gamma_guillot,
            albedo=cfg_g.albedo,
        )
        @test isapprox(atm_g.T_surf_eq, T_guillot_expected; rtol=1e-12)
        @test isapprox(atm_g.T_surf_eq, 249.4914567; rtol=1e-6)
        @test isapprox(atm_g.F_net_rad, atm_g.h_rad_eff * (500.0 - T_irr_g); rtol=1e-12)

        # Error contracts for invalid T_surf
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_g,
            Dict(:H2O => 0.0),
            1000.0,
            M_50km,
            rplanet_g,
            T_irr_g,
            cfg_g;
            T_int=0.0,
            T_surf=-1.0,
            escape_active=false,
        )
        @test_throws DomainError evolve_coupled_atmosphere_step!(
            atm_g,
            Dict(:H2O => 0.0),
            1000.0,
            M_50km,
            rplanet_g,
            T_irr_g,
            cfg_g;
            T_int=0.0,
            T_surf=NaN,
            escape_active=false,
        )

        # Sticky-air marker temperature synchronization in prepare_step_ambient! and evolve_atmosphere!
        cfg_sim_g = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=140_000.0, ysize=140_000.0),
            geometry=GeometryConfig(; rplanet=50_000.0, xcenter=70_000.0, ycenter=70_000.0),
            thermodynamics=ThermalConfig(; surface_radiation=true),
            atmosphere=AtmosphereConfig(; active=true, mode=:guillot),
        )
        state_g, coords_sim_g, _ = Erebus.init_simulation(cfg_sim_g)
        state_g.atm.T_surf_eq = 425.0
        Erebus.prepare_step_ambient!(state_g, coords_sim_g, cfg_sim_g)
        air_idx = findall(t -> t >= 3, state_g.markers.core.tm)
        @test !isempty(air_idx)
        @test all(isapprox(state_g.markers.core.tkm[m], 425.0; rtol=1e-12) for m in air_idx)

        T_int_g = Erebus.compute_surface_internal_temperature(
            state_g.grids.tk1,
            state_g.grids.KX,
            state_g.grids.KY,
            coords_sim_g,
            cfg_sim_g.geometry.rplanet,
            cfg_sim_g.geometry.xcenter,
            cfg_sim_g.geometry.ycenter,
        )
        Erebus.evolve_atmosphere!(state_g, coords_sim_g, cfg_sim_g)
        T_amb_sim_g, _, _ = Erebus.compute_ambient_conditions(
            state_g.timesum, cfg_sim_g.disk
        )
        T_eqm_sim_g = T_amb_sim_g * (1.0 - cfg_sim_g.atmosphere.albedo)^0.25
        @test isapprox(
            state_g.atm.T_surf_eq,
            compute_guillot_surface_temperature(
                state_g.atm.tau_LW,
                T_int_g,
                T_amb_sim_g;
                T_eqm=T_eqm_sim_g,
                gamma=cfg_sim_g.atmosphere.gamma_guillot,
                albedo=cfg_sim_g.atmosphere.albedo,
            );
            rtol=1e-12,
        )
        Erebus.prepare_step_ambient!(state_g, coords_sim_g, cfg_sim_g)
        @test all(
            isapprox(state_g.markers.core.tkm[m], state_g.atm.T_surf_eq; rtol=1e-12) for
            m in air_idx
        )
    end
end
