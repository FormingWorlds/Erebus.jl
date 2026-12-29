using Test
using JLD2
using LinearAlgebra
using Erebus
using Erebus.Particles
using Erebus.Config

@testset "Accretion Engine Physics & Scaling Laws" begin
    # ---------------------------------------------------------------------
    # 1. Keplerian orbital kinematics
    # ---------------------------------------------------------------------
    @testset "Keplerian Kinematics" begin
        # Earth at 1 AU around 1 M_sun: Period ~ 1 year (3.15576e7 s)
        a_1au = 1.495978707e11
        M_sun = 1.98847e30
        omega_k = compute_keplerian_frequency(a_1au, M_sun)
        v_k = compute_keplerian_velocity(a_1au, M_sun)

        # Expected angular frequency ~ 2 pi / (1 yr in seconds)
        expected_omega = 2.0 * pi / 3.15576e7
        @test isapprox(omega_k, expected_omega, rtol=0.01)

        # Expected orbital velocity ~ 29.8 km/s
        @test isapprox(v_k, 29785.0, rtol=0.01)

        # Invariant: v_K == Omega_K * a
        @test isapprox(v_k, omega_k * a_1au, rtol=1e-12)

        # Domain error checks
        @test_throws DomainError compute_keplerian_frequency(-1.0, M_sun)
        @test_throws DomainError compute_keplerian_frequency(a_1au, -1.0)
        @test_throws DomainError compute_keplerian_velocity(0.0, M_sun)
        @test_throws DomainError compute_keplerian_velocity(a_1au, 0.0)
    end

    # ---------------------------------------------------------------------
    # 2. Sound speed and scale heights
    # ---------------------------------------------------------------------
    @testset "Sound Speed & Scale Heights" begin
        T_gas = 280.0
        c_s = compute_sound_speed(T_gas)
        # Expected sound speed for H2/He at 280 K ~ 1180 m/s
        @test c_s > 900.0
        @test c_s < 1400.0

        a_m = 1.495978707e11
        omega_k = compute_keplerian_frequency(a_m)
        H_gas = compute_gas_scale_height(c_s, omega_k)
        @test H_gas > 0.0
        # Aspect ratio H/r is typically ~ 0.03 - 0.07 in protoplanetary disks
        aspect_ratio = H_gas / a_m
        @test 0.02 < aspect_ratio < 0.10

        # Pebble scale height with settling
        St_large = 1.0
        alpha_turb = 1.0e-3
        H_peb_settled = compute_pebble_scale_height(H_gas, St_large, alpha_turb)
        @test H_peb_settled < H_gas
        @test isapprox(
            H_peb_settled / H_gas, sqrt(alpha_turb / (alpha_turb + St_large)), rtol=1e-10
        )

        # Limiting behavior: very small Stokes number => dust well-mixed with gas
        St_tiny = 1.0e-8
        H_peb_mixed = compute_pebble_scale_height(H_gas, St_tiny, alpha_turb)
        @test isapprox(H_peb_mixed, H_gas, rtol=1e-4)

        # Domain errors
        @test_throws DomainError compute_sound_speed(-10.0)
        @test_throws DomainError compute_gas_scale_height(-1.0, omega_k)
        @test_throws DomainError compute_pebble_scale_height(H_gas, -0.1, alpha_turb)
        @test_throws DomainError compute_pebble_scale_height(H_gas, 0.1, -1e-4)
    end

    # ---------------------------------------------------------------------
    # 3. Bondi, Hill, and Pebble Accretion Regimes
    # ---------------------------------------------------------------------
    @testset "Pebble Accretion Regimes" begin
        M_p = 1.0e21
        M_star = 1.98847e30
        a_m = 2.0 * 1.495978707e11
        T_gas = 150.0
        c_s = compute_sound_speed(T_gas)
        omega_k = compute_keplerian_frequency(a_m, M_star)
        Sigma_peb = compute_pebble_surface_density(2.0; Sigma_peb_0=50.0, p_peb=1.0)
        @test isapprox(Sigma_peb, 25.0, rtol=1e-10)

        R_B = compute_bondi_radius(M_p, c_s)
        R_H = compute_hill_radius(M_p, a_m, M_star)
        @test R_B > 0.0
        @test isapprox(R_H, 1.649714e8, rtol=1e-5)
        # Verify default stellar mass (M_SUN_KG)
        @test isapprox(compute_hill_radius(M_p, a_m), R_H, rtol=1e-12)
        @test_throws DomainError compute_hill_radius(-1.0, a_m, M_star)
        @test_throws DomainError compute_hill_radius(M_p, 0.0, M_star)
        @test_throws DomainError compute_hill_radius(M_p, a_m, 0.0)

        # Hill radius must scale as M^(1/3)
        R_H_8x = compute_hill_radius(8.0 * M_p, a_m, M_star)
        @test isapprox(R_H_8x, 2.0 * R_H, rtol=1e-10)

        # Accretion rate evaluations
        M_dot_bondi = compute_pebble_accretion_rate(
            M_p, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:pebble_bondi
        )
        M_dot_hill = compute_pebble_accretion_rate(
            M_p, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:pebble_hill
        )
        M_dot_auto = compute_pebble_accretion_rate(
            M_p, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:pebble_auto
        )

        @test M_dot_bondi > 0.0
        @test M_dot_hill > 0.0
        @test M_dot_auto > 0.0
        # For M_p = 1e21 kg < M_trans, :pebble_auto selects Bondi regime
        @test isapprox(M_dot_auto, M_dot_bondi, rtol=1e-10)

        # For giant embryo mass M_p = 1e25 kg > M_trans, :pebble_auto selects Hill regime
        M_dot_auto_large = compute_pebble_accretion_rate(
            1.0e25, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:pebble_auto
        )
        M_dot_hill_large = compute_pebble_accretion_rate(
            1.0e25, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:pebble_hill
        )
        @test isapprox(M_dot_auto_large, M_dot_hill_large, rtol=1e-10)

        # Invalid regime throws ArgumentError
        @test_throws ArgumentError compute_pebble_accretion_rate(
            M_p, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:invalid_mode
        )

        # Scaling: accretion rate strictly increases with target mass
        M_dot_larger = compute_pebble_accretion_rate(
            10.0 * M_p, M_star, a_m, Sigma_peb, 0.05, c_s, 1.0e-3; regime=:pebble_hill
        )
        @test M_dot_larger > M_dot_hill
    end

    # ---------------------------------------------------------------------
    # 4. Safronov Gravitational Focusing
    # ---------------------------------------------------------------------
    @testset "Safronov Gravitational Focusing" begin
        M = 5.0e19
        R = 35000.0
        Sigma_pl = 100.0
        v_disp = 100.0
        omega_k = 1.0e-7

        M_dot_saf = compute_safronov_accretion_rate(M, R, Sigma_pl, v_disp, omega_k)
        @test M_dot_saf > 0.0

        # Geometric cross-section limit: as v_disp -> very large, Theta -> 0, F_g -> 1
        v_disp_huge = 1.0e7
        M_dot_geom = compute_safronov_accretion_rate(M, R, Sigma_pl, v_disp_huge, omega_k)
        expected_geom = pi * (R^2) * Sigma_pl * omega_k
        @test isapprox(M_dot_geom, expected_geom, rtol=1e-4)

        # Gravitational focusing always increases collision cross-section
        @test M_dot_saf > M_dot_geom
    end

    # ---------------------------------------------------------------------
    # 5. Analytical Growth Modes & Timing Activation
    # ---------------------------------------------------------------------
    @testset "Growth Modes & Saturation" begin
        acc_cfg = AccretionConfig(
            active=true,
            mode=:constant_rate,
            dM_dt_constant=5.0e11,
            M_initial=1.0e17,
            M_target=1.0e18,
            R_initial=20000.0,
            R_target=40000.0,
            t_start_myr=0.1,
            t_duration_myr=1.0,
        )
        sec_yr = 3.15576e7
        t_before = 0.05 * 1.0e6 * sec_yr
        t_active = 0.5 * 1.0e6 * sec_yr
        t_after = 2.0 * 1.0e6 * sec_yr

        # Gated outside time window
        @test isapprox(
            compute_accretion_rate(t_before, 1.0e17, 20000.0, acc_cfg), 0.0, atol=1e-12
        )
        @test isapprox(
            compute_accretion_rate(t_after, 1.0e17, 20000.0, acc_cfg), 0.0, atol=1e-12
        )

        # Active within window
        rate_active = compute_accretion_rate(t_active, 1.0e17, 20000.0, acc_cfg)
        @test isapprox(rate_active, 5.0e11, rtol=1e-10)

        # Target saturation cutoff
        rate_saturated_m = compute_accretion_rate(t_active, 1.0e19, 20000.0, acc_cfg)
        rate_saturated_r = compute_accretion_rate(t_active, 1.0e17, 45000.0, acc_cfg)
        @test isapprox(rate_saturated_m, 0.0, atol=1e-12)
        @test isapprox(rate_saturated_r, 0.0, atol=1e-12)

        # Inactive config returns 0
        cfg_off = AccretionConfig(active=false)
        @test isapprox(
            compute_accretion_rate(t_active, 1.0e17, 20000.0, cfg_off), 0.0, atol=1e-12
        )

        # Linear radius growth mode
        acc_cfg_lin = AccretionConfig(
            active=true,
            mode=:linear_radius,
            dR_dt_constant=1.0e-3,
            rho_bulk=3000.0,
            t_start_myr=0.0,
            t_duration_myr=2.0,
        )
        R_curr = 25000.0
        rate_lin = compute_accretion_rate(t_active, 1.0e17, R_curr, acc_cfg_lin)
        expected_rate_lin = 4.0 * pi * (R_curr^2) * 3000.0 * 1.0e-3
        @test isapprox(rate_lin, expected_rate_lin, rtol=1e-10)
    end

    # ---------------------------------------------------------------------
    # 6. Exact 3D-to-2D Spherical Geometric Mapping
    # ---------------------------------------------------------------------
    @testset "Exact Spherical Shell Mapping" begin
        R0 = 20000.0
        rho = 3200.0
        delta_M = 5.0e17

        delta_R = compute_radius_increment(R0, delta_M, rho)
        @test delta_R > 0.0

        # Exact spherical volume conservation check:
        # V_new - V_old = 4/3 pi ( (R0 + dR)^3 - R0^3 ) == delta_M / rho
        V_old = (4.0 / 3.0) * pi * (R0^3)
        V_new = (4.0 / 3.0) * pi * ((R0 + delta_R)^3)
        delta_V = V_new - V_old
        expected_delta_V = delta_M / rho
        @test isapprox(delta_V, expected_delta_V, rtol=1e-11)

        # Zero mass increment produces zero radius increment
        @test isapprox(compute_radius_increment(R0, 0.0, rho), 0.0, atol=1e-14)

        # Numerical stability against catastrophic cancellation for small dM down to 1e-2 kg
        for dM_small in [1.0e6, 1.0e3, 1.0, 1.0e-2]
            dR_small = compute_radius_increment(R0, dM_small, rho)
            @test dR_small > 0.0
            dR_taylor = dM_small / (4.0 * pi * rho * (R0^2))
            @test isapprox(dR_small, dR_taylor, rtol=1e-4)
        end

        # Domain error on unphysical input
        @test_throws DomainError compute_radius_increment(-100.0, delta_M, rho)
        @test_throws DomainError compute_radius_increment(R0, -1.0, rho)
        @test_throws DomainError compute_radius_increment(R0, delta_M, 0.0)
    end

    # ---------------------------------------------------------------------
    # 7. Impact Heating Thermodynamics
    # ---------------------------------------------------------------------
    @testset "Impact Heating Thermodynamics" begin
        M = 2.0e19
        R = 30000.0
        cp = 1000.0
        h_imp = 0.6
        v_inf = 500.0

        u_acc, delta_T = compute_impact_heating(M, R; h_impact=h_imp, c_p=cp, v_inf=v_inf)
        @test u_acc > 0.0
        @test delta_T > 0.0

        # Invariant: u_acc = G M / R + 0.5 v_inf^2
        expected_u = (6.67430e-11 * M / R) + 0.5 * (v_inf^2)
        @test isapprox(u_acc, expected_u, rtol=1e-12)

        # Temperature rise is proportional to retention efficiency h_imp
        @test isapprox(delta_T, h_imp * expected_u / cp, rtol=1e-12)

        # Zero retention produces zero temperature rise
        _, delta_T_zero = compute_impact_heating(M, R; h_impact=0.0, c_p=cp, v_inf=v_inf)
        @test isapprox(delta_T_zero, 0.0, atol=1e-14)

        # Domain errors
        @test_throws DomainError compute_impact_heating(-1.0, R)
        @test_throws DomainError compute_impact_heating(M, 0.0)
        @test_throws DomainError compute_impact_heating(M, R; h_impact=-0.1)
        @test_throws DomainError compute_impact_heating(M, R; h_impact=1.2)
        @test_throws DomainError compute_impact_heating(M, R; c_p=0.0)
    end

    # ---------------------------------------------------------------------
    # 8. Snowline Volatile Coupling
    # ---------------------------------------------------------------------
    @testset "Snowline Volatile Coupling" begin
        # Outside water snowline (cold)
        T_cold = 120.0
        XW_cold, H2O_cold = evaluate_snowline_water_content(
            T_cold;
            T_snowline_cond=160.0,
            XW_wet=0.45,
            XW_dry=0.02,
            H2O_wet_wtpct=12.0,
            H2O_dry_wtpct=0.05,
        )
        @test isapprox(XW_cold, 0.45, rtol=1e-10)
        @test isapprox(H2O_cold, 12.0, rtol=1e-10)

        # Inside water snowline (warm)
        T_warm = 220.0
        XW_warm, H2O_warm = evaluate_snowline_water_content(
            T_warm;
            T_snowline_cond=160.0,
            XW_wet=0.45,
            XW_dry=0.02,
            H2O_wet_wtpct=12.0,
            H2O_dry_wtpct=0.05,
        )
        @test isapprox(XW_warm, 0.02, rtol=1e-10)
        @test isapprox(H2O_warm, 0.05, rtol=1e-10)
    end

    # ---------------------------------------------------------------------
    # 9. Dynamic Marker Boundary Expansion
    # ---------------------------------------------------------------------
    @testset "Dynamic Boundary Expansion" begin
        # Create small test grid of markers around center (50000, 50000)
        xc = 50000.0
        yc = 50000.0
        R_init = 10000.0
        delta_R = 5000.0
        R_new = R_init + delta_R

        radii = [5000.0, 8000.0, 12000.0, 14000.0, 18000.0, 22000.0]
        n_m = length(radii)
        xm = [xc + r for r in radii]
        ym = fill(yc, n_m)

        # Markers 1, 2 inside R_init (crust/core)
        # Markers 3, 4, 5, 6 outside R_init (sticky air, tm = 3)
        tm = [2, 2, 3, 3, 3, 3]
        tkm = fill(150.0, n_m)
        phim = fill(0.10, n_m)
        XWsolidm0 = fill(0.0, n_m)
        Xfe_bulk = fill(0.0, n_m)
        Xfem = fill(0.0, n_m)
        t_acc = fill(0.0, n_m)

        ratio = fill(1.05, n_m)
        # Advance boundary by delta_R
        n_conv = advance_accretion_boundary!(
            R_init,
            delta_R,
            xm,
            ym,
            tm,
            tkm,
            phim,
            XWsolidm0,
            Xfe_bulk,
            Xfem;
            xcenter=xc,
            ycenter=yc,
            T_accreted=250.0,
            phi_accreted=0.30,
            XWsolid_accreted=0.40,
            Xfe_accreted=0.15,
            al26_ratio_m=ratio,
            t_accreted=t_acc,
            current_time=1.0e12,
        )

        # Markers 3 and 4 (radii 12000 and 14000) are inside R_new (15000)
        # Markers 5 and 6 (radii 18000 and 22000) are outside R_new
        @test n_conv == 2

        # Converted markers must have updated properties
        @test tm[3] == 2
        @test tm[4] == 2
        @test isapprox(tkm[3], 250.0, rtol=1e-10)
        @test isapprox(phim[3], 0.30, rtol=1e-10)
        @test isapprox(XWsolidm0[3], 0.40, rtol=1e-10)
        @test isapprox(Xfe_bulk[3], 0.15, rtol=1e-10)
        @test isequal(ratio, [1.05, 1.05, 1.0, 1.0, 1.05, 1.05])
        @test isapprox(t_acc[3], 1.0e12, rtol=1e-10)

        # Unconverted air markers outside R_new remain tm = 3
        @test tm[5] == 3
        @test tm[6] == 3

        # Primordial markers inside R_init must not be overwritten
        @test tm[1] == 2
        @test isapprox(tkm[1], 150.0, rtol=1e-10)
        @test isapprox(phim[1], 0.10, rtol=1e-10)
        @test isapprox(t_acc[1], 0.0, atol=1e-14)
    end

    # ---------------------------------------------------------------------
    # 10. Radiogenic Onion-Shell Clock Inheritance
    # ---------------------------------------------------------------------
    @testset "Radiogenic Onion-Shell Inheritance" begin
        # Markers accreted at early epoch (0.5 Myr) vs late epoch (2.5 Myr)
        t1 = 0.5 * 1.0e6 * SEC_PER_YEAR
        t2 = 2.5 * 1.0e6 * SEC_PER_YEAR

        hr_early, _, _ = Erebus.calculate_radioactive_heating(true, false, t1)
        hr_late, _, _ = Erebus.calculate_radioactive_heating(true, false, t2)

        # Early interior experiences much higher radiogenic heating rate than late accreted shell
        @test hr_early[2] > hr_late[2]
        tau_al = Erebus.t_half_al / log(2.0)
        decay_factor = exp(-(t2 - t1) / tau_al)
        @test isapprox(hr_late[2] / hr_early[2], decay_factor, rtol=1e-5)
        @test decay_factor < 0.16
    end

    # ---------------------------------------------------------------------
    # 11. Marker Replenishment Accretion Array Synchronization
    # ---------------------------------------------------------------------
    @testset "Marker Replenishment Synchronization" begin
        # Setup population tracking with 25 markers in a small grid
        coords = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=10000.0, ysize=10000.0))
        mdis, mnum = setup_marker_geometry_helpers(coords)
        marknum = 25
        (xm, ym, tm, tkm, sxxm, sxym, etavpm, phim, phinewm, pfm0, XWsolidm, XWsolidm0, Fm) = setup_marker_properties(
            marknum, coords
        )
        (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = setup_marker_properties_helpers(
            marknum
        )

        for i in 1:marknum
            xm[i] = 1000.0 + (i - 1) * 300.0
            ym[i] = 1000.0 + (i - 1) * 300.0
            tm[i] = 1
            tkm[i] = 300.0
        end

        t_acc = fill(5.0e12, marknum)

        new_marknum = replenish_markers!(
            xm,
            ym,
            tm,
            tkm,
            phim,
            sxxm,
            sxym,
            etavpm,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            inv_gggtotalm,
            fricttotalm,
            cohestotalm,
            tenstotalm,
            rhofluidcur,
            alphasolidcur,
            alphafluidcur,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            mdis,
            mnum;
            Fm=Fm,
            randomized=false,
            coords=coords,
            t_accreted=t_acc,
        )

        @test new_marknum > marknum
        @test length(t_acc) == new_marknum
        @test length(t_acc) == length(xm)
    end

    @testset "Accreted Marker Constitutive Properties and Metal Melt Initialization" begin
        cfg = SimulationConfig(;
            grid=GridConfig(Nx=5, Ny=5, xsize=40_000.0, ysize=40_000.0),
            geometry=GeometryConfig(
                rplanet=8_000.0, rcrust=8_000.0, xcenter=20_000.0, ycenter=20_000.0
            ),
            accretion=AccretionConfig(
                active=true,
                mode=:constant_rate,
                R_initial=8_000.0,
                R_target=18_000.0,
                M_initial=1.0e18,
                M_target=1.0e20,
                dM_dt_constant=1.0e14,
                phi_accreted=0.25,
                Xfe_bulk_accreted=0.12,
            ),
            coreformation=CoreFormationConfig(
                percolation_active=true, Xfe_bulk=0.12, T_eutectic=1213.0, dT_metal=50.0
            ),
            redox=RedoxConfig(active=true),
        )
        coords = GridCoordinates(cfg.grid)
        markers = init_marker_arrays(2, cfg, coords)
        markers.core.xm[1] = 20_000.0 + 10_000.0
        markers.core.ym[1] = 20_000.0
        markers.core.tm[1] = 3
        markers.core.etavpm[1] = cfg.materials.etasolidm[3]
        markers.core.fricttotalm[1] = 0.0
        markers.core.alphasolidcur[1] = 0.0
        markers.core.alphafluidcur[1] = 0.0
        markers.core.sxxm[1] = 5.0e5
        markers.core.sxym[1] = -2.0e5
        markers.core.Fm[1] = 0.4

        markers.core.xm[2] = 20_000.0 + 16_000.0
        markers.core.ym[2] = 20_000.0
        markers.core.tm[2] = 3

        T_hot = 1238.0
        n_conv = advance_accretion_boundary!(
            8_000.0,
            4_000.0,
            markers;
            cfg=cfg,
            coords=coords,
            xcenter=20_000.0,
            ycenter=20_000.0,
            T_accreted=T_hot,
            phi_accreted=0.25,
            Xfe_accreted=0.12,
        )
        @test n_conv == 1
        @test markers.core.tm[1] == 2
        @test markers.core.tm[2] == 3
        @test isapprox(markers.core.etavpm[1], cfg.materials.etasolidm[2]; rtol=1e-12)
        @test isapprox(
            markers.core.inv_gggtotalm[1], inv(cfg.materials.gggsolidm[2]); rtol=1e-12
        )
        @test isapprox(
            markers.core.fricttotalm[1], cfg.materials.frictsolidm[2]; rtol=1e-12
        )
        @test isapprox(
            markers.core.cohestotalm[1], cfg.materials.cohessolidm[2]; rtol=1e-12
        )
        @test isapprox(markers.core.tenstotalm[1], cfg.materials.tenssolidm[2]; rtol=1e-12)
        @test isapprox(
            markers.core.alphasolidcur[1], cfg.materials.alphasolidm[2]; rtol=1e-12
        )
        @test isapprox(
            markers.core.alphafluidcur[1], cfg.materials.alphafluidm[2]; rtol=1e-12
        )
        @test isapprox(markers.core.rhofluidcur[1], cfg.materials.rhofluidm[2]; rtol=1e-12)
        expected_rho = cfg.materials.rhosolidm[2] * 0.75 + cfg.materials.rhofluidm[2] * 0.25
        expected_rhocp =
            cfg.materials.rhocpsolidm[2] * 0.75 + cfg.materials.rhocpfluidm[2] * 0.25
        expected_k = cfg.materials.ksolidm[2] * 0.75 + cfg.materials.kfluidm[2] * 0.25
        @test isapprox(markers.core.rhototalm[1], expected_rho; rtol=1e-12)
        @test isapprox(markers.core.rhocptotalm[1], expected_rhocp; rtol=1e-12)
        @test isapprox(markers.core.ktotalm[1], expected_k; rtol=1e-12)
        @test isapprox(
            markers.core.etatotalm[1],
            cfg.materials.etasolidm[2] * exp(-28.0 * 0.25);
            rtol=1e-12,
        )
        @test isapprox(markers.core.tkm_rhocptotalm[1], T_hot * expected_rhocp; rtol=1e-12)
        @test isapprox(
            markers.core.pfm0[1],
            max(cfg.geometry.psurface, cfg.disk.p_amb_disk);
            rtol=1e-12,
        )
        @test isapprox(markers.core.Fm[1], 0.0; atol=1e-15)
        @test isapprox(markers.core.sxxm[1], 0.0; atol=1e-15)
        @test isapprox(markers.core.sxym[1], 0.0; atol=1e-15)
        @test isapprox(markers.core.hrtotalm[1], 0.0; atol=1e-15)
        @test isapprox(
            markers.core.etafluidcur_inv_kphim[1],
            Erebus.ηᶠcur_inv_kᵠ(
                cfg.materials.kphim0[2],
                0.25,
                cfg.materials.etafluidm[2];
                phim0=cfg.thermodynamics.phim0,
            );
            rtol=1e-12,
        )

        expected_F_fe = compute_metal_melt_fraction(T_hot; T_eutectic=1213.0, dT_metal=50.0)
        @test isapprox(expected_F_fe, 0.5; rtol=1e-12)
        @test isapprox(markers.groups.metal.Xfem[1], 0.12 * expected_F_fe; rtol=1e-12)
        @test isapprox(markers.groups.metal.Xfem0[1], 0.12 * expected_F_fe; rtol=1e-12)

        # Fallback path when cfg === nothing
        n_conv_nocfg = advance_accretion_boundary!(
            12_000.0,
            6_000.0,
            markers;
            cfg=nothing,
            coords=coords,
            xcenter=20_000.0,
            ycenter=20_000.0,
            T_accreted=300.0,
            phi_accreted=0.20,
            Xfe_accreted=0.10,
        )
        @test n_conv_nocfg == 1
        @test markers.core.tm[2] == 2
        @test isapprox(markers.core.fricttotalm[2], Erebus.frictsolidm[2]; rtol=1e-12)
        @test isapprox(markers.core.alphasolidcur[2], Erebus.alphasolidm[2]; rtol=1e-12)
        @test isapprox(markers.groups.metal.Xfem[2], 0.0; atol=1e-15)
    end

    @testset "Chondritic Metal Mass-to-Volume Fraction Conversion" begin
        phi_2arg = chondritic_phi_fe(3500.0, 5450.0)
        phi_kw = chondritic_phi_fe(3500.0, 5450.0; w_fe=X_FE_REF_CHONDRITE)
        @test isapprox(phi_2arg, phi_kw; rtol=1e-15)
        @test isapprox(
            metal_volume_to_mass_fraction(phi_kw, 5450.0, 3500.0),
            X_FE_REF_CHONDRITE;
            rtol=1e-14,
        )
        @test isapprox(chondritic_phi_fe(3500.0, 5450.0; w_fe=0.0), 0.0; atol=1e-15)
        @test isapprox(chondritic_phi_fe(3500.0, 5450.0; w_fe=1.0), 1.0; rtol=1e-15)
        @test isapprox(chondritic_phi_fe(0.0, 5450.0; w_fe=0.2), 0.0; atol=1e-15)
        @test isapprox(
            chondritic_phi_fe(3500.0, 0.0; w_fe=0.2),
            chondritic_phi_fe(3500.0, 5450.0; w_fe=0.2);
            rtol=1e-15,
        )
    end

    @testset "Accretion Timestep Synchronization and Reconciliation" begin
        cfg = SimulationConfig(;
            grid=GridConfig(Nx=7, Ny=7, xsize=40_000.0, ysize=40_000.0),
            geometry=GeometryConfig(
                rplanet=8_000.0, rcrust=8_000.0, xcenter=20_000.0, ycenter=20_000.0
            ),
            time=TimeConfig(start_time=0.0),
            accretion=AccretionConfig(
                active=true,
                mode=:constant_rate,
                t_start_myr=0.0,
                R_initial=8_000.0,
                R_target=18_000.0,
                M_initial=1.0e18,
                M_target=1.0e20,
                dM_dt_constant=1.0e12,
                rho_bulk=3000.0,
            ),
            coreformation=CoreFormationConfig(percolation_active=true, Xfe_bulk=0.10),
        )
        mktempdir() do tmp_dir
            state, coords, ws, telemetry_io, _ = init_simulation(cfg; output_path=tmp_dir)
            telemetry_io !== nothing && close(telemetry_io)

            state.dt = 1000.0
            snapshot = snapshot_step_state(state, coords, ws)
            accrete!(state, coords, cfg)
            dM_trial = 1.0e12 * 1000.0
            dR_trial = compute_radius_increment(8_000.0, dM_trial, 3000.0)
            @test isapprox(state.accumulators.M_planet_val, 1.0e18 + dM_trial; rtol=1e-12)
            @test isapprox(state.accumulators.rplanet, 8_000.0 + dR_trial; rtol=1e-12)

            # Place a test marker between r(dt=250) and r(dt=1000) that was converted on trial
            dM_final = 1.0e12 * 250.0
            dR_final = compute_radius_increment(8_000.0, dM_final, 3000.0)
            r_mid = 8_000.0 + 0.5 * (dR_final + dR_trial)
            state.markers.core.xm[1] = 20_000.0 + r_mid
            state.markers.core.ym[1] = 20_000.0
            snapshot.markers.core.xm[1] = 20_000.0 + r_mid
            snapshot.markers.core.ym[1] = 20_000.0
            snapshot.markers.core.tm[1] = 3
            state.markers.core.tm[1] = 2

            # Shrink state.dt to 250.0 s and reconcile
            state.dt = 250.0
            reconcile_accretion_timestep!(state, snapshot, cfg)
            @test isapprox(state.accumulators.M_planet_val, 1.0e18 + dM_final; rtol=1e-12)
            @test isapprox(state.accumulators.M_accreted_total, dM_final; rtol=1e-12)
            @test isapprox(state.accumulators.rplanet, 8_000.0 + dR_final; rtol=1e-12)
            @test state.markers.core.tm[1] == 3

            # Verify zero-growth branch when dM_acc == 0
            state.dt = 0.0
            reconcile_accretion_timestep!(state, snapshot, cfg)
            @test isapprox(state.accumulators.M_planet_val, 1.0e18; rtol=1e-12)
            @test isapprox(state.accumulators.M_accreted_total, 0.0; atol=1e-15)
            @test isapprox(state.accumulators.rplanet, 8_000.0; rtol=1e-12)

            # Verify no-op early return when accretion is inactive
            state.accumulators.rplanet = 9_500.0
            reconcile_accretion_timestep!(state, snapshot, SimulationConfig())
            @test isapprox(state.accumulators.rplanet, 9_500.0; rtol=1e-12)
        end

        # Full simulation_loop integration where adaptive timestep shrinks state.dt
        mktempdir() do tmp_dir2
            cfg_loop = SimulationConfig(;
                grid=GridConfig(Nx=9, Ny=9, xsize=40_000.0, ysize=40_000.0),
                geometry=GeometryConfig(
                    rplanet=10_000.0, rcrust=10_000.0, xcenter=20_000.0, ycenter=20_000.0
                ),
                time=TimeConfig(
                    dt_initial=1.0e4,
                    dt_longest=1.0e4,
                    dxymax=1.0e-6,
                    start_time=0.0,
                    endtime=1.0e7,
                    start_step=1,
                    n_steps=1,
                ),
                thermodynamics=ThermalConfig(; surface_temperature=:insulated),
                solver=SolverConfig(max_plastic_iterations=2),
                output=OutputConfig(output_dir=tmp_dir2, savematstep=0, visstep=0),
                accretion=AccretionConfig(
                    active=true,
                    mode=:constant_rate,
                    t_start_myr=0.0,
                    R_initial=10_000.0,
                    R_target=18_000.0,
                    M_initial=1.0e18,
                    M_target=1.0e22,
                    dM_dt_constant=1.0e7,
                    rho_bulk=3000.0,
                ),
            )
            state_loop = simulation_loop(cfg_loop; output_path=tmp_dir2)
            dt_trial_sec = cfg_loop.time.dt_initial * cfg_loop.time.yearlength
            @test state_loop.timesum < dt_trial_sec
            expected_dM = cfg_loop.accretion.dM_dt_constant * state_loop.timesum
            expected_dR = compute_radius_increment(10_000.0, expected_dM, 3000.0)
            @test isapprox(
                state_loop.accumulators.M_accreted_total, expected_dM; rtol=1e-12
            )
            @test isapprox(
                state_loop.accumulators.M_planet_val, 1.0e18 + expected_dM; rtol=1e-12
            )
            @test isapprox(
                state_loop.accumulators.rplanet, 10_000.0 + expected_dR; rtol=1e-12
            )
        end
    end

    # ---------------------------------------------------------------------
    # 13. Target Clamping, Exact Kinematic Integration, Multi-Cut Resync, and Config Coupling
    # ---------------------------------------------------------------------
    @testset "R_target Mass Clamp and Exact Kinematic Window Integration" begin
        # Final-step R_target clamp bounds dM_acc by the geometric shell mass
        R0 = 20_000.0
        Rf = 30_000.0
        rho_b = 3000.0
        M0 = (4.0 / 3.0) * pi * (R0^3) * rho_b
        Mf_geom = (4.0 / 3.0) * pi * (Rf^3) * rho_b
        cfg_clamp = SimulationConfig(;
            grid=GridConfig(Nx=17, Ny=17, xsize=100_000.0, ysize=100_000.0),
            geometry=GeometryConfig(
                rplanet=R0, rcrust=R0, xcenter=50_000.0, ycenter=50_000.0
            ),
            time=TimeConfig(
                dt_initial=1.0e5,
                dt_longest=1.0e5,
                dtcoefup=1.0,
                start_time=0.0,
                endtime=1.0e6,
                n_steps=2,
            ),
            solver=SolverConfig(randomize_composition=false),
            thermodynamics=ThermalConfig(hr_al=false, hr_fe=false, phim0=1.0e-4),
            materials=MaterialConfig(
                tkm0=[200.0, 200.0, 200.0],
                XWsolidm_init=[0.0, 0.0, NaN],
                kphim0=[1.0e-18, 1.0e-18, 1.0e-18],
            ),
            poroelasticity=PoroelasticConfig(phimin=1.0e-4),
            accretion=AccretionConfig(
                active=true,
                mode=:constant_rate,
                R_initial=R0,
                R_target=Rf,
                M_initial=M0,
                M_target=1.0e20,
                rho_bulk=rho_b,
                dM_dt_constant=5.0e17 / (1.0e5 * SEC_PER_YEAR),
                t_start_myr=0.0,
                t_duration_myr=2.0,
                h_impact=0.0,
                phi_accreted=1.0e-4,
                snowline_coupling=false,
            ),
            disk=DiskConfig(enabled=true, t_ambient=200.0),
            output=OutputConfig(mode=:telemetry),
        )
        mktempdir() do tmp_c
            st_c = simulation_loop(cfg_clamp; output_path=tmp_c)
            @test isapprox(st_c.accumulators.rplanet, Rf; rtol=1e-12)
            @test isapprox(st_c.accumulators.M_planet_val, Mf_geom; rtol=1e-12)
            @test isapprox(st_c.accumulators.M_accreted_total, Mf_geom - M0; rtol=1e-12)
            # 3-class discrimination against unclamped dM = dM_dt * dt overshoot (5e17 kg)
            @test st_c.accumulators.M_accreted_total < 0.70 * 5.0e17
        end

        # Exact :linear_radius and :exponential integration across straddled windows and custom yearlength
        R_seed = 15_000.0
        R_end = 50_000.0
        yl_custom = 3.0e7
        M_seed = (4.0 / 3.0) * pi * (R_seed^3) * rho_b
        M_end = (4.0 / 3.0) * pi * (R_end^3) * rho_b
        dR_rate = (R_end - R_seed) / (0.40e6 * yl_custom)
        cfg_lin = SimulationConfig(;
            grid=GridConfig(Nx=9, Ny=9, xsize=140_000.0, ysize=140_000.0),
            geometry=GeometryConfig(
                rplanet=R_seed, rcrust=R_seed, xcenter=70_000.0, ycenter=70_000.0
            ),
            time=TimeConfig(
                dt_initial=30_000.0,
                dt_longest=30_000.0,
                dtcoefup=1.0,
                yearlength=yl_custom,
                start_time=0.985e6,
                endtime=1.45e6,
                n_steps=16,
            ),
            solver=SolverConfig(randomize_composition=false),
            thermodynamics=ThermalConfig(hr_al=false, hr_fe=false, phim0=1.0e-4),
            materials=MaterialConfig(
                tkm0=[200.0, 200.0, 200.0],
                XWsolidm_init=[0.0, 0.0, NaN],
                etasolidm=[1.0e25, 1.0e25, 1.0e21],
                etasolidmm=[1.0e25, 1.0e25, 1.0e21],
                cohessolidm=[1.0e15, 1.0e15, 1.0e15],
                tenssolidm=[1.0e15, 1.0e15, 1.0e15],
                rhosolidm=[3000.0, 3000.0, 1.0],
                rhofluidm=[1000.0, 1000.0, 1.0],
                kphim0=[1.0e-20, 1.0e-20, 1.0e-20],
            ),
            poroelasticity=PoroelasticConfig(phimin=1.0e-4),
            accretion=AccretionConfig(
                active=true,
                mode=:linear_radius,
                R_initial=R_seed,
                R_target=R_end,
                M_initial=M_seed,
                M_target=M_end,
                rho_bulk=rho_b,
                dR_dt_constant=dR_rate,
                t_start_myr=1.0,
                t_duration_myr=0.40,
                h_impact=0.0,
                phi_accreted=1.0e-4,
                snowline_coupling=false,
            ),
            disk=DiskConfig(enabled=true, t_ambient=200.0),
            output=OutputConfig(mode=:telemetry),
        )
        mktempdir() do tmp_l
            st_l = simulation_loop(cfg_lin; output_path=tmp_l)
            @test isapprox(st_l.accumulators.rplanet, R_end; rtol=1e-12)
            @test isapprox(st_l.accumulators.M_planet_val, M_end; rtol=1e-12)
        end

        # Exact :exponential step integration over straddled start/end window
        cfg_exp = AccretionConfig(
            active=true,
            mode=:exponential,
            R_initial=15_000.0,
            R_target=100_000.0,
            M_initial=M_seed,
            M_target=1.0e22,
            rho_bulk=rho_b,
            tau_growth_myr=0.20,
            t_start_myr=1.0,
            t_duration_myr=0.20,
        )
        dM_exp, dR_exp = Erebus._compute_accretion_step_increments(
            0.95e6 * yl_custom,
            0.30e6 * yl_custom,
            15_000.0,
            M_seed,
            cfg_exp,
            DiskConfig();
            yearlength=yl_custom,
        )
        @test isapprox(dM_exp, M_seed * expm1(1.0); rtol=1e-13)
        @test isapprox(15_000.0 + dR_exp, 15_000.0 * cbrt(exp(1.0)); rtol=1e-13)

        # Mutual M_target clamp bounds dR_acc to match clamped final mass
        M_cap = (4.0 / 3.0) * pi * (25_000.0^3) * rho_b
        cfg_mcap = AccretionConfig(
            active=true,
            mode=:linear_radius,
            R_initial=20_000.0,
            R_target=40_000.0,
            M_initial=M0,
            M_target=M_cap,
            rho_bulk=rho_b,
            dR_dt_constant=15_000.0 / (1.0e5 * SEC_PER_YEAR),
            t_start_myr=0.0,
            t_duration_myr=2.0,
        )
        dM_mc, dR_mc = Erebus._compute_accretion_step_increments(
            0.0, 1.0e5 * SEC_PER_YEAR, 20_000.0, M0, cfg_mcap, DiskConfig()
        )
        @test isapprox(M0 + dM_mc, M_cap; rtol=1e-13)
        @test isapprox(20_000.0 + dR_mc, 25_000.0; rtol=1e-13)

        # Zero remaining radius guard and custom-yearlength exponential rates
        dM_zr, dR_zr = Erebus._compute_accretion_step_increments(
            0.0, 1.0e5 * SEC_PER_YEAR, 40_000.0, M0, cfg_mcap, DiskConfig()
        )
        @test iszero(dM_zr)
        @test iszero(dR_zr)
        rate_exp_yl = compute_accretion_rate(
            1.05e6 * yl_custom,
            M_seed,
            15_000.0,
            cfg_exp,
            DiskConfig();
            yearlength=yl_custom,
        )
        @test isapprox(rate_exp_yl, M_seed / (0.20e6 * yl_custom); rtol=1e-13)
        cfg_ms_exp = AccretionConfig(
            active=true,
            mode=:multistage,
            stage1_mode=:exponential,
            stage2_mode=:exponential,
            stage3_mode=:exponential,
            R_initial=15_000.0,
            R_target=100_000.0,
            M_initial=M_seed,
            M_target=1.0e22,
            tau_growth_myr=0.20,
            t_start_myr=1.0,
            t_duration_myr=0.50,
            M_onset=1.0e20,
            M_iso=1.0e21,
        )
        rate_ms_yl = compute_multistage_accretion_rate(
            1.05e6 * yl_custom,
            M_seed,
            15_000.0,
            cfg_ms_exp,
            DiskConfig(enabled=true, model=:monotonic, dispersal_active=true);
            yearlength=yl_custom,
        )
        @test isapprox(rate_ms_yl, rate_exp_yl; rtol=1e-13)

        # Custom yearlength propagates to disk dispersal, disk T, snowline, and pebble accretion
        w_d1 = compute_disk_dispersal_weight(
            3.0e6 * yl_custom; t_dispersal_myr=3.0, yearlength=yl_custom
        )
        @test isapprox(w_d1, 0.5; rtol=1e-13)
        d_evo = DiskConfig(enabled=true, model=:monotonic, dispersal_active=true)
        T_d_yl = compute_disk_temperature(1.0e6 * yl_custom, d_evo; yearlength=yl_custom)
        T_d_std = compute_disk_temperature(1.0e6 * SEC_PER_YEAR, d_evo)
        @test isapprox(T_d_yl, T_d_std; rtol=1e-13)
        r_sn_yl = compute_snowline_radius(1.0e6 * yl_custom, d_evo; yearlength=yl_custom)
        r_sn_std = compute_snowline_radius(1.0e6 * SEC_PER_YEAR, d_evo)
        @test isapprox(r_sn_yl, r_sn_std; rtol=1e-12)
        cfg_peb = AccretionConfig(
            active=true,
            mode=:pebble_hill,
            R_initial=15_000.0,
            R_target=100_000.0,
            M_initial=M_seed,
            M_target=1.0e22,
            t_start_myr=0.0,
            t_duration_myr=5.0,
        )
        r_peb_yl = compute_accretion_rate(
            1.5e6 * yl_custom, M_seed, 15_000.0, cfg_peb, d_evo; yearlength=yl_custom
        )
        r_peb_std = compute_accretion_rate(
            1.5e6 * SEC_PER_YEAR, M_seed, 15_000.0, cfg_peb, d_evo
        )
        @test isapprox(r_peb_yl, r_peb_std; rtol=1e-13)

        # DomainError guards on _compute_accretion_step_increments and yearlength
        @test_throws DomainError Erebus._compute_accretion_step_increments(
            NaN, 100.0, 15_000.0, M_seed, cfg_exp, DiskConfig()
        )
        @test_throws DomainError Erebus._compute_accretion_step_increments(
            0.0, 100.0, 0.0, M_seed, cfg_exp, DiskConfig()
        )
        @test_throws DomainError Erebus._compute_accretion_step_increments(
            0.0, 100.0, 15_000.0, -1.0, cfg_exp, DiskConfig()
        )
        @test_throws DomainError Erebus._compute_accretion_step_increments(
            0.0, 100.0, 15_000.0, M_seed, cfg_exp, DiskConfig(); yearlength=0.0
        )
        @test_throws DomainError compute_accretion_rate(
            0.0, M_seed, 15_000.0, cfg_exp, DiskConfig(); yearlength=-1.0
        )
        @test_throws DomainError compute_multistage_accretion_rate(
            0.0, M_seed, 15_000.0, cfg_ms_exp, DiskConfig(); yearlength=NaN
        )
        @test_throws DomainError compute_disk_temperature(0.0, d_evo; yearlength=0.0)
        @test_throws DomainError compute_disk_dispersal_weight(0.0; yearlength=0.0)
    end

    @testset "Multi-Cut DTmax Accretion Resync and Config Coupling" begin
        # Multi-cut DTmax active accretion matches single-pass solve at converged dt
        make_2cut_cfg(dt_init_yr::Float64) = SimulationConfig(;
            grid=GridConfig(Nx=17, Ny=17, xsize=100_000.0, ysize=100_000.0),
            geometry=GeometryConfig(
                rplanet=20_000.0, rcrust=20_000.0, xcenter=50_000.0, ycenter=50_000.0
            ),
            time=TimeConfig(
                dt_initial=dt_init_yr,
                dt_longest=2.0e5,
                dtcoefup=1.0,
                dxymax=1.0e-3,
                DTmax=1.5,
                start_time=0.0,
                endtime=1.0e6,
                n_steps=1,
            ),
            solver=SolverConfig(randomize_composition=false),
            thermodynamics=ThermalConfig(
                hr_al=true,
                hr_fe=false,
                ratio_al=5.0e-5,
                phim0=0.40,
                ice_latent_heat=false,
            ),
            materials=MaterialConfig(
                tkm0=[150.0, 150.0, 150.0],
                XWsolidm_init=[0.0, 0.0, NaN],
                kphim0=[1.0e-18, 1.0e-18, 1.0e-18],
            ),
            poroelasticity=PoroelasticConfig(phimin=1.0e-4),
            accretion=AccretionConfig(
                active=true,
                mode=:linear_radius,
                R_initial=20_000.0,
                R_target=40_000.0,
                M_initial=(4.0 / 3.0) * pi * (20_000.0^3) * 2300.0,
                M_target=(4.0 / 3.0) * pi * (40_000.0^3) * 2300.0,
                rho_bulk=2300.0,
                dR_dt_constant=15_000.0 / (2.0e5 * SEC_PER_YEAR),
                t_start_myr=0.0,
                t_duration_myr=1.0,
                h_impact=0.8,
                cp_rock=1000.0,
                phi_accreted=0.40,
                snowline_coupling=false,
            ),
            disk=DiskConfig(enabled=true, t_ambient=150.0),
            output=OutputConfig(mode=:telemetry),
        )
        mktempdir() do tmp_2c
            st_2c = simulation_loop(make_2cut_cfg(433.0); output_path=joinpath(tmp_2c, "a"))
            dt_conv_yr = st_2c.timesum / SEC_PER_YEAR
            @test dt_conv_yr < 400.0
            st_ref = simulation_loop(
                make_2cut_cfg(dt_conv_yr); output_path=joinpath(tmp_2c, "b")
            )
            @test isapprox(
                st_2c.accumulators.rplanet, st_ref.accumulators.rplanet; rtol=1e-12
            )
            @test isapprox(
                st_2c.accumulators.M_planet_val,
                st_ref.accumulators.M_planet_val;
                rtol=1e-12,
            )
            @test maximum(abs.(st_2c.grids.tk2 .- st_ref.grids.tk2)) <= 1.0e-10
        end

        # Post-accretion DTmax-cut steps skip redundant resync and match accretion.active=false
        make_post_acc(acc_on::Bool) = SimulationConfig(;
            grid=GridConfig(Nx=17, Ny=17, xsize=60_000.0, ysize=60_000.0),
            geometry=GeometryConfig(
                rplanet=20_000.0, rcrust=20_000.0, xcenter=30_000.0, ycenter=30_000.0
            ),
            time=TimeConfig(
                dt_initial=5.0e4,
                dt_longest=1.0e5,
                dtcoefup=1.5,
                DTmax=2.0,
                start_time=0.50e6,
                endtime=2.0e6,
                n_steps=2,
            ),
            solver=SolverConfig(randomize_composition=false),
            thermodynamics=ThermalConfig(
                hr_al=true,
                hr_fe=false,
                ratio_al=5.0e-5,
                phim0=1.0e-4,
                ice_latent_heat=false,
            ),
            materials=MaterialConfig(
                tkm0=[150.0, 150.0, 150.0],
                XWsolidm_init=[0.0, 0.0, NaN],
                etasolidm=[1.0e24, 1.0e24, 1.0e20],
                etasolidmm=[1.0e24, 1.0e24, 1.0e20],
                cohessolidm=[1.0e15, 1.0e15, 1.0e15],
                tenssolidm=[1.0e15, 1.0e15, 1.0e15],
                rhosolidm=[3000.0, 3000.0, 1.0],
                rhofluidm=[1000.0, 1000.0, 1.0],
                kphim0=[1.0e-18, 1.0e-18, 1.0e-18],
            ),
            poroelasticity=PoroelasticConfig(phimin=1.0e-4),
            accretion=AccretionConfig(
                active=acc_on,
                mode=:linear_radius,
                R_initial=20_000.0,
                R_target=25_000.0,
                M_initial=(4.0 / 3.0) * pi * (20_000.0^3) * 3000.0,
                M_target=(4.0 / 3.0) * pi * (25_000.0^3) * 3000.0,
                rho_bulk=3000.0,
                t_start_myr=0.0,
                t_duration_myr=0.10,
                snowline_coupling=false,
            ),
            disk=DiskConfig(enabled=true, t_ambient=150.0),
            output=OutputConfig(mode=:telemetry),
        )
        mktempdir() do tmp_pa
            st_on = simulation_loop(make_post_acc(true); output_path=joinpath(tmp_pa, "on"))
            st_off = simulation_loop(
                make_post_acc(false); output_path=joinpath(tmp_pa, "off")
            )
            @test isapprox(st_on.timesum, st_off.timesum; rtol=1e-14)
            @test maximum(abs.(st_on.grids.tk2 .- st_off.grids.tk2)) <= 1.0e-13
        end

        # Graphite step-start buffers resize on replenishment and sticky-air T branches hold
        mktempdir() do tmp_g
            cfg_gr = SimulationConfig(;
                grid=GridConfig(Nx=9, Ny=9, xsize=40_000.0, ysize=40_000.0),
                geometry=GeometryConfig(
                    rplanet=12_000.0, rcrust=12_000.0, xcenter=20_000.0, ycenter=20_000.0
                ),
                coreformation=CoreFormationConfig(percolation_active=true, Xfe_bulk=0.10),
                volatiles=VolatilesConfig(active=true),
                redox=RedoxConfig(active=true),
                atmosphere=AtmosphereConfig(active=true),
                disk=DiskConfig(enabled=false, t_ambient=190.0),
                materials=MaterialConfig(tkm0=[300.0, 300.0, 222.0]),
            )
            st_g, coords_g, ws_g, tel_g, _ = init_simulation(cfg_gr; output_path=tmp_g)
            tel_g !== nothing && close(tel_g)
            # Force replenishment by piling cell-(1,1) markers into center
            for m in 1:16
                st_g.markers.core.xm[m] = 20_000.0
                st_g.markers.core.ym[m] = 20_000.0
            end
            cref_g = Ref(coords_g)
            Erebus._replenish_and_telescope_step!(st_g, cref_g, cfg_gr, ws_g, false)
            @test length(ws_g.X_graphite_m_step_start) == length(st_g.markers)
            @test length(ws_g.nC_graphite_m_step_start) == length(st_g.markers)

            st_g.atm.T_surf_eq = 345.0
            @test isapprox(
                Erebus.active_sticky_air_temperature(st_g, cfg_gr), 345.0; rtol=1e-12
            )
            @test_throws DomainError Erebus.active_sticky_air_temperature(
                st_g, SimulationConfig(disk=DiskConfig(enabled=true)), NaN
            )
            cfg_nodisk = SimulationConfig(
                disk=DiskConfig(enabled=false),
                materials=MaterialConfig(tkm0=[300.0, 300.0, 222.0]),
            )
            @test isapprox(
                Erebus.active_sticky_air_temperature(st_g, cfg_nodisk), 222.0; rtol=1e-12
            )
            red_empty, dt_empty = Erebus._load_restart_dt_state("", 123.0)
            @test !red_empty
            @test isapprox(dt_empty, 123.0; rtol=1e-12)
            legacy_ckpt = joinpath(tmp_g, "legacy.jld2")
            JLD2.jldsave(legacy_ckpt; timestep=1)
            red_leg, dt_leg = Erebus._load_restart_dt_state(legacy_ckpt, 456.0)
            @test !red_leg
            @test isapprox(dt_leg, 456.0; rtol=1e-12)
        end

        # TOML load_config and override_config couple escape to R_initial when geometry.rplanet is omitted
        mktempdir() do tmp_cfg
            toml_path = joinpath(tmp_cfg, "acc_tele.toml")
            write(
                toml_path,
                """
                [grid]
                Nx = 17
                Ny = 17
                xsize = 50000.0
                ysize = 50000.0

                [geometry]
                xcenter = 25000.0
                ycenter = 25000.0

                [accretion]
                active = true
                mode = "linear_radius"
                R_initial = 15000.0
                R_target = 60000.0
                M_initial = 4.241150082346221e16
                M_target = 2.714336052701581e18
                rho_bulk = 3000.0

                [telescoping]
                active = true
                max_telescope_levels = 3

                [escape]
                active = true
                """,
            )
            cfg_loaded = load_config(toml_path)
            @test isapprox(cfg_loaded.accretion.R_initial, 15_000.0; rtol=1e-12)
            @test isapprox(cfg_loaded.escape.R_planet, 15_000.0; rtol=1e-12)
            @test isapprox(
                cfg_loaded.escape.M_planet, cfg_loaded.accretion.M_initial; rtol=1e-12
            )

            cfg_ovr = override_config(
                cfg_loaded,
                Dict(
                    "accretion.R_initial" => 18_000.0,
                    "accretion.M_initial" => 7.328707342294269e16,
                ),
            )
            @test isapprox(cfg_ovr.escape.R_planet, 18_000.0; rtol=1e-12)
            @test isapprox(cfg_ovr.escape.M_planet, 7.328707342294269e16; rtol=1e-12)

            # Deactivating accretion via override_config recouples escape to geometry.rplanet
            cfg_with_geom = override_config(
                cfg_loaded,
                Dict("geometry.rplanet" => 20_000.0, "geometry.rcrust" => 20_000.0),
            )
            cfg_deact = override_config(cfg_with_geom, Dict("accretion.active" => false))
            @test isapprox(cfg_deact.escape.R_planet, 20_000.0; rtol=1e-12)
            @test isapprox(
                cfg_deact.escape.M_planet,
                EscapeConfig().M_planet * (20_000.0 / EscapeConfig().R_planet)^3;
                rtol=1e-12,
            )

            # Explicit escape.M_planet in TOML is preserved across accretion.R_initial overrides
            cfg_exp_m = load_config("""
                                    [grid]
                                    Nx = 17
                                    Ny = 17
                                    xsize = 50000.0
                                    ysize = 50000.0

                                    [geometry]
                                    xcenter = 25000.0
                                    ycenter = 25000.0

                                    [accretion]
                                    active = true
                                    mode = "linear_radius"
                                    R_initial = 15000.0
                                    R_target = 22000.0
                                    M_initial = 4.241150082346221e16
                                    M_target = 1.3380673977890566e17
                                    rho_bulk = 3000.0

                                    [escape]
                                    active = true
                                    M_planet = 1.0e17
                                    """)
            @test isapprox(cfg_exp_m.escape.M_planet, 1.0e17; rtol=1e-12)
            cfg_exp_m_ovr = override_config(
                cfg_exp_m, Dict("accretion.R_initial" => 16_000.0)
            )
            @test isapprox(cfg_exp_m_ovr.escape.R_planet, 16_000.0; rtol=1e-12)
            @test isapprox(cfg_exp_m_ovr.escape.M_planet, 1.0e17; rtol=1e-12)

            # Validation error contracts for R_initial domain bounds, escape.R_planet mismatch, and rcrust > rplanet
            @test_throws ArgumentError validate_config(
                SimulationConfig(
                    grid=GridConfig(Nx=17, Ny=17, xsize=30_000.0, ysize=30_000.0),
                    geometry=GeometryConfig(xcenter=15_000.0, ycenter=15_000.0),
                    accretion=AccretionConfig(
                        active=true, R_initial=20_000.0, R_target=25_000.0
                    ),
                ),
            )
            @test_throws ArgumentError validate_config(
                SimulationConfig(
                    grid=GridConfig(Nx=17, Ny=17, xsize=60_000.0, ysize=60_000.0),
                    geometry=GeometryConfig(xcenter=30_000.0, ycenter=30_000.0),
                    accretion=AccretionConfig(
                        active=true, R_initial=15_000.0, R_target=25_000.0
                    ),
                    escape=EscapeConfig(active=true, R_planet=20_000.0, R_exobase=25_000.0),
                ),
            )
            @test_throws ArgumentError validate_config(
                SimulationConfig(
                    geometry=GeometryConfig(rplanet=20_000.0, rcrust=25_000.0),
                    accretion=AccretionConfig(active=false),
                ),
            )

            cfg_noesc = load_config("""
                                    [grid]
                                    Nx = 17
                                    Ny = 17
                                    xsize = 50000.0
                                    ysize = 50000.0

                                    [geometry]
                                    xcenter = 25000.0
                                    ycenter = 25000.0

                                    [accretion]
                                    active = true
                                    mode = "linear_radius"
                                    R_initial = 15000.0
                                    R_target = 20000.0
                                    M_initial = 4.241150082346221e16
                                    M_target = 1.0053096491487338e17
                                    rho_bulk = 3000.0
                                    """)
            @test isapprox(cfg_noesc.escape.R_planet, 15_000.0; rtol=1e-12)
            @test isapprox(
                cfg_noesc.escape.M_planet, cfg_noesc.accretion.M_initial; rtol=1e-12
            )
        end
    end
end
