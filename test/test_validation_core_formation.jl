using Test
using TOML
using StaticArrays
using Logging
using Erebus

isdefined(@__MODULE__, :CoreFormationValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_core_formation.jl"))
isdefined(@__MODULE__, :run_validation_cli) ||
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
isdefined(@__MODULE__, :CoreFormationExport) ||
    include(joinpath(@__DIR__, "..", "tools", "export_validation_core_formation.jl"))

const CFV = CoreFormationValidation
const CF_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "core_formation.toml")
)
const CF_SUITE_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "core_formation_suite.toml")
)

"""
Write dictionary `dict` as TOML to `path` and return `path`.
"""
function _cf_write_toml(path::String, dict::AbstractDict)
    open(io -> TOML.print(io, dict), path, "w")
    return path
end

@testset "Core Formation Validation" begin
    ref_perc_1d = CFV.percolation_reference_solution()
    ref_rain_1d = CFV.rainout_reference_solution()

    @testset "1-D reference constitutive laws, window closures and literal guards" begin
        cfg_p = CFV.make_percolation_case_config()
        cfg_r = CFV.make_rainout_case_config()
        @test CFV.check_reference_literals_match_config(cfg_p)
        @test CFV.check_reference_literals_match_config(cfg_r)
        @test isapprox(
            CFV.PHI_DRY_METAL_MOBILE_REF, Erebus.PHI_DRY_METAL_MOBILE; rtol=1e-15
        )

        # Documented conductivity and enthalpy-scaling constants on validation/core_formation.md
        @test isapprox(CFV.PSV.k_mixture_ref(3.0, 40.0, 0.65), 21.82; atol=5.0e-3)
        @test isapprox(CFV.PSV.k_mixture_ref(3.0, 40.0, 0.07), 3.59; atol=5.0e-3)
        @test isapprox(CFV.PSV.k_mixture_ref(3.0, 40.0, 0.20), 5.34; atol=5.0e-3)
        @test isapprox(CFV.PSV.k_mixture_ref(3.0, 40.0, 0.0), 3.0; rtol=1e-14)
        @test isapprox(CFV.PSV.k_mixture_ref(3.0, 40.0, 1.0), 40.0; rtol=1e-14)
        @test isapprox(
            0.20 * 5700.0 * 2.7e5 / (0.80 * 3.3e6 + 0.20 * 4.0e6), 89.5; atol=0.1
        )
        @test isapprox(
            CFV.PSV.k_soft_turb_ref(3.0, 1750.0; soft_turb=CFV.reference_soft_turb_cf()),
            6463.30;
            atol=0.01,
        )

        # Perturbing guarded parameters must fail check_reference_literals_match_config
        cfg_bad_k = CFV.make_percolation_case_config(; k_metal_ref=2.0e-13)
        cfg_bad_l = CFV.make_percolation_case_config(; L_metal=1.0e5)
        cfg_bad_etamin = CFV.make_percolation_case_config(; etamin=1.0e15)
        cfg_bad_efl = CFV.make_percolation_case_config(; eta_fluid_silicate=1.0e5)
        @test !CFV.check_reference_literals_match_config(cfg_bad_k)
        @test !CFV.check_reference_literals_match_config(cfg_bad_l)
        @test !CFV.check_reference_literals_match_config(cfg_bad_etamin)
        @test !CFV.check_reference_literals_match_config(cfg_bad_efl)

        # Pointwise Kozeny-Carman metal permeability against Erebus.metal_permeability
        for phi_m in (0.0, 0.03, 0.05, 0.08, 0.20, 0.64)
            k_1d = CFV.metal_permeability_1d(phi_m; k_metal_ref=1.0e-13)
            k_er = Erebus.metal_permeability(
                phi_m; k_metal_ref=1.0e-13, phi_crit_perc=0.05, perm_exponent=3.0, phi0=0.10
            )
            @test isapprox(k_1d, k_er; rtol=1e-13, atol=0.0)
        end
        k_20 = CFV.metal_permeability_1d(0.20; k_metal_ref=1.0e-13)
        k_wrong_quad = 1.0e-13 * (0.15 / 0.10)^2 * (0.85 / 0.90)^(-2.0)
        @test 3.0e-13 < k_20 < 4.5e-13
        @test 1.0e-13 < k_20 - k_wrong_quad < 2.0e-13
        @test_throws DomainError CFV.metal_permeability_1d(-0.01)
        @test_throws DomainError CFV.metal_permeability_1d(1.0)

        # Pointwise Roscoe suspension viscosity against Erebus.compute_silicate_suspension_viscosity
        for F in (0.0, 0.25, 0.40, 0.45, 0.50, 0.60, 0.85, 1.0)
            eta_1d = CFV.roscoe_viscosity_1d(F; eta_solid=1.0e19)
            eta_er = Erebus.compute_silicate_suspension_viscosity(
                1.0e19,
                F;
                alpha_eta=28.0,
                phi_crit=0.40,
                eta_melt=10.0,
                etamin=0.01,
                etamax=1.0e23,
            )
            @test isapprox(eta_1d, eta_er; rtol=1e-13)
        end
        # F = 0.45 discriminates eta_solid = 1e19 against 1e21 (factor 10x at midpoint)
        eta_45_19 = CFV.roscoe_viscosity_1d(0.45; eta_solid=1.0e19)
        eta_45_21 = CFV.roscoe_viscosity_1d(0.45; eta_solid=1.0e21)
        @test isapprox(eta_45_21 / eta_45_19, 10.0; rtol=1e-12)
        @test 140.0 < CFV.roscoe_viscosity_1d(0.60; eta_solid=1.0e19) < 170.0
        @test_throws DomainError CFV.roscoe_viscosity_1d(-0.1)
        @test_throws DomainError CFV.roscoe_viscosity_1d(1.1)

        # Capillary trap disaggregation across [0.40, 0.50]
        for F in (0.0, 0.40, 0.45, 0.50, 0.75)
            tr_1d = CFV.trap_fraction_1d(
                F, 0.02; percolation_active=true, settling_active=true
            )
            tr_er = Erebus.effective_metal_trap_fraction(
                F, 0.02; percolation_active=true, settling_active=true
            )
            @test isapprox(tr_1d, tr_er; rtol=1e-14, atol=0.0)
        end
        @test isapprox(CFV.trap_fraction_1d(0.45, 0.02), 0.01; rtol=1e-14)
        @test isapprox(
            CFV.trap_fraction_1d(0.60, 0.02; settling_active=false), 0.02; rtol=1e-14
        )
        @test_throws DomainError CFV.trap_fraction_1d(NaN, 0.02)

        # Godunov settling flux across flux maximum phi* = phi_pack / (m + 1) = 0.65 / 5.5
        v0_test = 1.0e-5
        for (pd, pr) in
            ((0.20, 0.05), (0.05, 0.20), (0.20, 0.60), (0.0, 0.30), (0.20, 0.65))
            q_1d = CFV.godunov_settling_flux_1d(pd, pr, v0_test)
            q_er = Erebus._godunov_settling_flux(pd, pr, v0_test, 4.5, 0.65)
            @test isapprox(q_1d, q_er; rtol=1e-13, atol=0.0)
        end
        phi_star = 0.65 / 5.5
        q_star_exact = v0_test * phi_star * (1.0 - phi_star / 0.65)^4.5
        @test isapprox(
            CFV.godunov_settling_flux_1d(0.25, 0.02, v0_test), q_star_exact; rtol=1e-13
        )
        @test_throws DomainError CFV.godunov_settling_flux_1d(-0.1, 0.1, v0_test)
        @test_throws DomainError CFV.godunov_settling_flux_1d(0.1, 0.1, NaN)

        # Window closures: metal [1213, 1263] closed, silicate (1400, 1800) open
        c_sub = CFV.rhocp_eff_1d(1212.9, 0.0, 0.20)
        c_eut_lo = CFV.rhocp_eff_1d(1213.0, 0.0, 0.20)
        c_eut_hi = CFV.rhocp_eff_1d(1263.0, 0.0, 0.20)
        c_sol_exact = CFV.rhocp_eff_1d(1400.0, 0.0, 0.20)
        c_sol_in = CFV.rhocp_eff_1d(1400.1, 0.0, 0.20)
        @test isapprox(c_sub, 0.80 * 3.3e6 + 0.20 * 4.0e6; rtol=1e-14)
        @test isapprox(c_eut_lo - c_sub, 0.20 * 5700.0 * 2.7e5 / 50.0; rtol=1e-13)
        @test isapprox(c_eut_hi, c_eut_lo; rtol=1e-14)
        @test isapprox(c_sol_exact, c_sub; rtol=1e-14)
        @test isapprox(c_sol_in - c_sol_exact, 0.80 * 3300.0 * 4.0e5 / 400.0; rtol=1e-13)
        @test_throws DomainError CFV.rhocp_eff_1d(-10.0, 0.0, 0.20)
        @test_throws DomainError CFV.rhocp_eff_1d(1300.0, 1.2, 0.20)
        @test_throws DomainError CFV.rhocp_eff_1d(1300.0, 0.0, 0.20; L_metal=-1.0)

        # Radiogenic heating parity across Xfe in (0.0, 0.20, 0.60) with 26Al and 60Fe
        for hr_fe_flag in (false, true), xfe_val in (0.0, 0.20, 0.60)
            cfg_hr = CFV.make_percolation_case_config(; Nx=17, n_steps=1, hr_fe=hr_fe_flag)
            st_hr, c_hr, _ = CFV._init_state(cfg_hr)
            rock = findall(<(3), st_hr.markers.core.tm)
            st_hr.markers.groups.porosity.phi_d[rock] .= 0.25
            st_hr.markers.groups.metal.Xfe_bulk[rock] .= xfe_val
            Erebus.radiogenic_heating!(st_hr, c_hr, cfg_hr)
            hr_1d = CFV.radiogenic_heating_1d(
                st_hr.timesum, st_hr.dt, 0.25, xfe_val; hr_fe=hr_fe_flag
            )
            @test isapprox(st_hr.markers.core.hrtotalm[rock[1]], hr_1d; rtol=1e-12)
            @test 5.0e-6 < hr_1d < 2.0e-3
        end
        hr_pure_sil = CFV.radiogenic_heating_1d(2.6e13, 3.0e11, 0.0, 0.0; hr_fe=false)
        hr_rich_met = CFV.radiogenic_heating_1d(2.6e13, 3.0e11, 0.0, 0.60; hr_fe=false)
        @test isapprox(hr_rich_met / hr_pure_sil, 0.40; rtol=1e-14)
        @test_throws DomainError CFV.radiogenic_heating_1d(-1.0, 1.0, 0.0, 0.20)
        @test_throws DomainError CFV.radiogenic_heating_1d(0.0, 1.0, 0.0, 1.2)
    end

    @testset "1-D zero-segregation fallback, analytical core radii and step-size lag" begin
        # Zero-segregation fallback reproduces solve_porous_sphere (MagmaOceanSoftTurbValidation)
        st_phys = CFV.MOSV.reference_soft_turb()
        ref_ps = CFV.PSV.solve_porous_sphere(;
            R=20_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.4e6,
            dt_yr=1.0e4,
            Nr=200,
            stop_cold=false,
            melt=CFV.MOSV.MSV.reference_melt(),
            soft_turb=st_phys,
        )
        ref_cf0 = CFV.solve_core_formation_sphere(;
            R_p=20_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.4e6,
            dt_yr=1.0e4,
            Nr=200,
            Xfe_init=0.0,
            percolation_active=false,
            settling_active=false,
            soft_turb=st_phys,
        )
        @test maximum(abs.(ref_cf0.T_max .- ref_ps.T_max)) <= 1.0e-7
        @test ref_cf0.fe_rel_error <= 1.0e-13

        # Isothermal 1-D core-radius limits: percolation (0.62996) vs magma rain-out (0.67511)
        iso_perc = CFV.solve_isothermal_segregation_1d(;
            R_p=20_000.0, T_iso=1300.0, Nr=250, k_metal_ref=1.0e-8, t_yr=5.0e4
        )
        iso_rain = CFV.solve_isothermal_segregation_1d(;
            R_p=20_000.0, T_iso=1650.0, Nr=250, k_metal_ref=1.0e-8, t_yr=5.0e4
        )
        rc_perc_exact = cbrt((0.20 - 0.05) / (0.65 - 0.05))
        rc_rain_exact = cbrt(0.20 / 0.65)
        @test isapprox(rc_perc_exact, 0.62996; atol=1.0e-5)
        @test isapprox(rc_perc_exact, 0.630; atol=1.0e-4)
        @test isapprox(rc_rain_exact, 0.67511; atol=1.0e-5)
        @test isapprox(rc_rain_exact, 0.675; atol=2.0e-4)
        @test isapprox(iso_perc.rcore_packed / 20_000.0, rc_perc_exact; atol=0.006)
        @test isapprox(iso_rain.rcore_packed / 20_000.0, rc_rain_exact; atol=0.006)
        @test 0.038 < (iso_rain.rcore_packed - iso_perc.rcore_packed) / 20_000.0 < 0.052
        @test 0.005 < (iso_rain.rcore - iso_rain.rcore_packed) / 20_000.0 < 0.030
        @test iso_perc.fe_rel_error <= 1.0e-13
        @test iso_rain.fe_rel_error <= 1.0e-13

        # Percolation and rain-out 1-D step-size lag (10 kyr against 1 kyr) and binding energy ratios
        ref_1k = CFV.percolation_reference_solution(; Nr=400, dt_yr=1.0e3)
        ref_nolat_1d = CFV.solve_core_formation_sphere(;
            R_p=20_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.2e6,
            dt_yr=1.0e4,
            Nr=200,
            L_metal=0.0,
        )
        ref_arith_c = CFV.solve_core_formation_sphere(;
            R_p=20_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.2e6,
            dt_yr=1.0e4,
            Nr=27,
            face_mode=:arithmetic,
        )
        rain_10k = CFV.rainout_reference_solution(; dt_yr=1.0e4)
        @test !ref_perc_1d.subcycle_truncated
        @test !ref_rain_1d.subcycle_truncated
        @test !rain_10k.subcycle_truncated
        @test abs(ref_perc_1d.T_max[1] - ref_1k.T_max[1]) <= 2.5
        @test -12.0 < ref_arith_c.T_max[1] - ref_perc_1d.T_max[1] < -2.0
        @test 0.0 <= ref_perc_1d.enthalpy_residual <= CFV.ENTHALPY_RESIDUAL_LIMIT
        @test 0.0 <= ref_nolat_1d.enthalpy_residual <= CFV.ENTHALPY_RESIDUAL_LIMIT
        @test isapprox(
            ref_perc_1d.total_dissipation_J / ref_perc_1d.delta_E_grav_J, 0.9961; atol=2e-4
        )
        @test isapprox(
            ref_rain_1d.total_dissipation_J / ref_rain_1d.delta_E_grav_J, 0.9994; atol=2e-4
        )
        @test isapprox(
            rain_10k.total_dissipation_J / rain_10k.delta_E_grav_J, 0.9910; atol=2e-3
        )
        @test 0.98 < ref_perc_1d.total_dissipation_J / ref_perc_1d.delta_E_grav_J < 1.02
        @test 0.98 < ref_rain_1d.total_dissipation_J / ref_rain_1d.delta_E_grav_J < 1.02
        @test 0.98 < rain_10k.total_dissipation_J / rain_10k.delta_E_grav_J < 1.02
        # The latent heat window is resolved with 1 kyr steps and skipped in part with 10 kyr
        @test 0.0 <= ref_rain_1d.enthalpy_residual <= 0.005
        @test isapprox(ref_rain_1d.enthalpy_residual, 0.0011; atol=2e-4)
        @test isapprox(rain_10k.enthalpy_residual, 0.0219; atol=5e-4)
        @test isapprox(ref_rain_1d.T_max[1], 1598.5; atol=1.0)
        @test isapprox(ref_rain_1d.rcore, 32200.0; atol=150.0)
        @test 60.0 < rain_10k.T_max[1] - ref_rain_1d.T_max[1] < 75.0

        # Domain/argument contracts on 1-D solvers and tolerance helpers
        @test_throws DomainError CFV.solve_core_formation_sphere(;
            R_p=-1.0, phi_init=0.25, t_form_yr=0.85e6, t_end_yr=1.0e5, dt_yr=1.0e4
        )
        @test_throws DomainError CFV.solve_core_formation_sphere(;
            R_p=20_000.0, phi_init=0.25, t_form_yr=0.85e6, t_end_yr=1.0e3, dt_yr=1.0e4
        )
        @test_throws DomainError CFV.solve_core_formation_sphere(;
            R_p=20_000.0, phi_init=0.25, t_form_yr=0.85e6, t_end_yr=2.5e4, dt_yr=1.0e4
        )
        @test_throws DomainError CFV.solve_core_formation_sphere(;
            R_p=20_000.0, phi_init=0.25, t_form_yr=0.85e6, t_end_yr=1.0e5, dt_yr=1.0e4, Nr=3
        )
        @test_throws DomainError CFV.solve_core_formation_sphere(;
            R_p=20_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.0e5,
            dt_yr=1.0e4,
            L_metal=-1.0,
        )
        @test_throws ArgumentError CFV.solve_core_formation_sphere(;
            R_p=20_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.0e5,
            dt_yr=1.0e4,
            face_mode=:geometric,
        )
        @test_throws DomainError CFV.solve_isothermal_segregation_1d(; R_p=-1.0)
        @test_throws DomainError CFV.solve_isothermal_segregation_1d(; Xfe_init=0.90)
        @test isapprox(
            CFV.solve_isothermal_segregation_1d(; Xfe_init=0.0, t_yr=1.0e3).fe_rel_error,
            0.0;
            atol=1.0e-15,
        )
        @test_throws DomainError CFV.make_core_formation_config(; Nx=3)
        @test_throws DomainError CFV.make_core_formation_config(; n_steps=0)
        @test_throws DomainError CFV.make_core_formation_config(;
            R_p=30_000.0, L_box=50_000.0
        )
        @test_throws DomainError CFV.make_core_formation_config(; Xfe_bulk=0.90)
        @test_throws DomainError CFV.make_core_formation_config(; L_metal=-1.0)
        @test_throws DomainError CFV.core_radius_atol(1)
        @test_throws DomainError CFV.porous_shell_atol(1, 400.0)
        @test_throws ArgumentError CFV.metric_units("unknown_metric")
        @test_throws ArgumentError CFV.metric_limit("unknown_metric")
        @test_throws ArgumentError CFV.metric_limit("centre_tmax_nx33")
    end

    @testset "2-D sub-step analytical flux anchors, energetics, dry-porosity guard and planar mutant" begin
        # 1. Sub-step Darcy flux rate at phi_m = 0.08 rejects k_ref*0.5 and 0.75 double-factor defect
        darcy_33 = CFV.substep_darcy_flux_check(; Nx=33, phi_m_init=0.08, dt_s=200.0)
        darcy_chk = CFV.substep_darcy_flux_check(; Nx=65, phi_m_init=0.08, dt_s=200.0)
        @test isapprox(darcy_chk.dV_2d, darcy_chk.dV_exact; rtol=0.08)
        @test isapprox(darcy_chk.diss_2d, darcy_chk.diss_2d_exact; rtol=0.12)
        @test abs(darcy_chk.dV_2d - darcy_chk.dV_exact) <
            0.65 * abs(darcy_33.dV_2d - darcy_33.dV_exact)
        @test 0.17 * darcy_chk.dV_exact <
            darcy_chk.dV_2d - 0.75 * darcy_chk.dV_exact <
            0.35 * darcy_chk.dV_exact
        @test darcy_chk.raw_conservation_rel_error <= 1.0e-12

        # 2. Sub-step Stokes hindered-settling flux rate at F_sil = 0.625, phi_m = 0.20
        stokes_33 = CFV.substep_stokes_flux_check(;
            Nx=33, phi_m_init=0.20, T_iso=1650.0, dt_s=5.0
        )
        stokes_chk = CFV.substep_stokes_flux_check(;
            Nx=65, phi_m_init=0.20, T_iso=1650.0, dt_s=5.0
        )
        @test isapprox(stokes_chk.dV_2d, stokes_chk.dV_exact; rtol=0.08)
        @test abs(stokes_chk.dV_2d - stokes_chk.dV_exact) <
            0.65 * abs(stokes_33.dV_2d - stokes_33.dV_exact)
        @test stokes_chk.raw_conservation_rel_error <= 1.0e-12
        dV_unhindered = stokes_chk.dV_exact / (1.0 - 0.20 / 0.65)^4.5
        @test 0.12 * dV_unhindered < stokes_chk.dV_2d < 0.30 * dV_unhindered

        # 3. Gravitational dissipation and 3-D counterflow sensible-heat closure & radial signs
        en_on = CFV.substep_segregation_energetics_check(; Nx=33, dissipation_heating=true)
        en_off = CFV.substep_segregation_energetics_check(;
            Nx=33, dissipation_heating=false
        )
        @test isapprox(en_on.total_dissipation_energy, en_on.diss_2d_exact; rtol=0.15)
        @test isapprox(en_off.total_dissipation_energy, 0.0; atol=1.0e-20)
        @test 0.0 <= en_on.max_abs_q_isothermal <= 1.0e-10
        @test 0.0 <= en_on.rel_3d_sensible_imbalance <= 1.0e-10
        @test -0.010 < en_on.mean_q_inner < -0.002
        @test 0.0012 < en_on.mean_q_rim < 0.006

        # 4. Dry-porosity immobility guard in both interpolation and apply_metal_segregation!
        cfg_dry = CFV.make_percolation_case_config(; Nx=25, n_steps=1, k_metal_ref=1.0e-9)
        st_dry, c_dry, ws_dry = CFV._init_state(cfg_dry)
        rock_d = findall(<(3), st_dry.markers.core.tm)
        st_dry.markers.core.tkm[rock_d] .= 1350.0
        st_dry.markers.groups.porosity.phi_d[rock_d] .= 0.05
        xfe_orig = copy(st_dry.markers.groups.metal.Xfe_bulk)
        Erebus.interpolate_markers_to_grid!(
            st_dry,
            c_dry,
            cfg_dry;
            thread_buffers=ws_dry.thread_buffers,
            interp_arrays=ws_dry.interp_arrays,
            rock_sums=ws_dry.rock_sums,
        )
        @test all(iszero, st_dry.markers.groups.metal.Xfem[rock_d])
        rho_exp = 0.95 * (0.80 * 3300.0 + 0.20 * 5450.0)
        @test isapprox(st_dry.markers.core.rhototalm[rock_d[1]], rho_exp; rtol=1e-13)
        gx_d, gy_d, gs_d = CFV._homogeneous_sphere_gravity_grids(
            c_dry,
            cfg_dry.geometry.xcenter,
            cfg_dry.geometry.ycenter,
            cfg_dry.geometry.rplanet,
            rho_exp,
        )
        seg_dry_run() = Erebus.apply_metal_segregation!(
            st_dry.markers.core.xm,
            st_dry.markers.core.ym,
            st_dry.markers.core.tm,
            st_dry.markers.core.tkm,
            st_dry.markers.core.phim,
            st_dry.markers.groups.metal.Xfe_bulk,
            st_dry.markers.groups.metal.Xfem,
            length(st_dry.markers),
            200.0,
            cfg_dry.coreformation;
            coords=c_dry,
            xcenter=cfg_dry.geometry.xcenter,
            ycenter=cfg_dry.geometry.ycenter,
            rplanet=cfg_dry.geometry.rplanet,
            g_surf=gs_d,
            gx=gx_d,
            gy=gy_d,
            phi_dry=st_dry.markers.groups.porosity.phi_d,
            w3d_m=st_dry.markers.core.w3d_m,
        )
        st_dry.markers.groups.metal.Xfem[rock_d] .= 0.20
        seg_dry = seg_dry_run()
        @test seg_dry.n_subcycles == 0
        @test isapprox(st_dry.markers.groups.metal.Xfe_bulk, xfe_orig; rtol=1e-15)
        st_dry.markers.groups.porosity.phi_d[rock_d] .= 0.0
        st_dry.markers.groups.metal.Xfem[rock_d] .= 0.20
        seg_sintered = seg_dry_run()
        @test 1 <= seg_sintered.n_subcycles <= 100

        # 5. 3-D spherical (Rc/Rp -> 0.675) vs 2-D planar (Rc/Rp -> 0.555) core jump radius
        geom_chk = CFV.planar_vs_spherical_core_check(; Nx=33)
        @test 0.63 < geom_chk.rc_frac_spherical < 0.71
        @test 0.51 < geom_chk.rc_frac_planar < 0.59
        @test 0.07 < geom_chk.rc_frac_spherical - geom_chk.rc_frac_planar < 0.17
    end

    @testset "Frozen-metal L_metal control and coupled 2-D percolation & rain-out mutants" begin
        # 1. Frozen-metal L_metal control (settling_active=true, percolation_active=false below solidus)
        froz_chk = CFV.frozen_metal_latent_control(; Nx=25, n_steps=60)
        @test froz_chk.has_metal_group
        @test isapprox(froz_chk.rhocp_boost_1238K, 0.20 * 5700.0 * 2.7e5 / 50.0; rtol=1e-12)
        @test isapprox(froz_chk.rcore_nom, 0.0; atol=1e-9)
        @test 40.0 < froz_chk.T_centre_no_latent - froz_chk.T_centre_with_latent < 70.0

        # 2. Coupled 2-D percolation at Nx = 41: nominal vs k_ref*0.1 mutant vs frozen control
        perc_nom = CFV.run_percolation_case(; Nx=41, reference=ref_perc_1d)
        perc_slow = CFV.run_percolation_case(;
            Nx=41, k_metal_ref=1.0e-14, reference=ref_perc_1d
        )
        perc_froz = CFV.run_percolation_case(;
            Nx=41, percolation_active=false, settling_active=true, reference=ref_perc_1d
        )
        @test abs(perc_nom.core_t50_yr - perc_nom.core_t50_yr_ref) <= 4.0e4
        @test 8.0e4 <= perc_slow.core_t50_yr - perc_nom.core_t50_yr_ref <= 2.5e5
        @test 400.0 < perc_nom.rcore - perc_slow.rcore < 1800.0
        @test isapprox(perc_froz.rcore, 0.0; atol=1e-9)
        @test 45.0 < perc_froz.T_centre - perc_nom.T_centre < 85.0

        # 3. Coupled 2-D magma-ocean rain-out at Nx = 41: nominal vs settling_active=false mutant
        rain_nom = CFV.run_rainout_case(;
            Nx=41, settling_active=true, reference=ref_rain_1d
        )
        rain_noset = CFV.run_rainout_case(;
            Nx=41, settling_active=false, reference=ref_rain_1d
        )
        # The limit of 20 K per step cuts the steps and keeps the centre near the 1-D value
        @test isapprox(rain_nom.T_centre_end, rain_nom.T_centre_end_ref; atol=20.0)
        @test isapprox(rain_nom.rcore, ref_rain_1d.rcore; atol=2 * rain_nom.dx)
        @test length(rain_nom.t_hist_yr) > 3 * CFV.N_STEPS_RAINOUT
        @test isapprox(rain_nom.t_hist_yr[end], 0.8e6; atol=1.0e4)
        # Cells of 3 km cool the mantle 3 K below the 1-D model, so its metal stays trapped.
        # The 1-D model with the cells and the face mean of the 2-D grid ends in the same way.
        left = rain_nom.depleted_mantle_xfe
        less = rain_noset.depleted_mantle_xfe - left
        @test isapprox(left, 0.073; atol=0.015)
        @test 0.004 < less < 0.16
        @test_broken 0.0 <= left <= 0.030
        @test_broken 0.025 < less < 0.16
        @test isapprox(
            rain_nom.rcore, rain_nom.rcore_arith_coarse_1d; atol=0.5 * rain_nom.dx
        )
        @test 1500.0 < rain_nom.rcore_ref - rain_nom.rcore_arith_coarse_1d < 4500.0
        @test 600.0 < rain_nom.rcore - rain_noset.rcore < 5000.0
    end

    @testset "1-D differentiation regime table across planetesimal radius and formation time" begin
        tbl = CFV.regime_table_1d()
        @test size(tbl.rc_over_rp) == (4, 4)
        @test size(tbl.tc_max) == (4, 4)
        for i in 1:4, j in 1:4
            @test isapprox(tbl.rc_over_rp[i, j], CFV.REGIME_TABLE_RC_FRAC[i, j]; atol=0.003)
            @test isapprox(tbl.tc_max[i, j], CFV.REGIME_TABLE_TC_MAX[i, j]; atol=0.3)
        end
        @test all(iszero, tbl.rc_over_rp[:, 4])
        @test 0.635 < tbl.rc_over_rp[3, 1] < 0.675
        @test 0.640 < tbl.rc_over_rp[4, 1] < 0.676
        @test isapprox(tbl.tc_max[4, 1], 1780.8; atol=0.1)
        @test isapprox(tbl.tc_max[4, 2], 1503.6; atol=0.1)

        # Documented mantle inversion on 100 km at 0.85 Myr (1632.0 K) and Nr = 400 shift on 100 km at 0.35 Myr (1732.8 K)
        sol_100_085 = CFV.solve_core_formation_sphere(;
            R_p=100_000.0,
            phi_init=0.25,
            t_form_yr=0.85e6,
            t_end_yr=1.5e6,
            dt_yr=1.0e4,
            Nr=200,
        )
        sol_100_035_nr400 = CFV.solve_core_formation_sphere(;
            R_p=100_000.0,
            phi_init=0.25,
            t_form_yr=0.35e6,
            t_end_yr=1.5e6,
            dt_yr=1.0e4,
            Nr=400,
        )
        @test isapprox(maximum(sol_100_085.T_max), 1632.0; atol=0.1)
        @test isapprox(sol_100_035_nr400.T_max[1], 1732.8; atol=0.1)
    end

    bench = CFV.evaluate_core_formation_benchmark(; reference=ref_perc_1d)

    @testset "CI run at Nx = 65 against 1-D reference and static suite checks" begin
        r65 = bench.runs[65]
        m = bench.metrics
        @test isapprox(m["core_radius_nx65"], r65.rcore_ref; atol=CFV.core_radius_atol(65))
        @test isapprox(
            m["core_t50_yr_nx65"], r65.core_t50_yr_ref; atol=CFV.CORE_T50_ATOL_YR_NX65
        )
        @test isapprox(
            m["depleted_mantle_xfe_nx65"],
            r65.depleted_xfe_ref;
            atol=CFV.DEPLETED_XFE_ATOL_NX65,
        )
        @test isapprox(
            m["centre_tmax_nx65"], r65.T_centre_ref; atol=CFV.CENTRE_TMAX_ATOL_NX65
        )
        @test 0.0 <= m["tmax_rel_l2_hot_nx65"] <= CFV.TMAX_REL_L2_LIMIT_NX65
        @test isapprox(
            m["porous_shell_depth_nx65"],
            r65.shell_depth_ref;
            atol=CFV.porous_shell_atol(65, r65.shell_depth_ref),
        )
        @test 375.0 <= m["porous_shell_depth_nx65"] <= 1500.0
        @test 0.0 <= m["iron_inventory_drift_nx65"] <= CFV.IRON_DRIFT_LIMIT
        @test 0.0 <= m["energy_lse_residual_nx65"] <= CFV.ENERGY_RESIDUAL_LIMIT
        @test 0.0 <= m["enthalpy_residual_1d"] <= CFV.ENTHALPY_RESIDUAL_LIMIT

        # Coarse-arithmetic 1-D comparison and documented CI numbers
        @test abs(m["centre_tmax_nx65"] - r65.T_centre_arith_coarse_1d) <= 12.0
        @test isapprox(m["centre_tmax_nx65"], 1500.76; atol=1.5)
        @test isapprox(r65.T_centre_ref - m["centre_tmax_nx65"], 9.0; atol=1.5)
        @test isapprox(r65.depleted_xfe_ref, 0.0767; atol=1.0e-4)

        # Static suite record verification and spatial convergence from Nx = 65 to Nx = 129
        @test static_validation_case("core_formation_suite").record == CF_SUITE_RECORD
        ok_s, errs_s = CFV.check_suite_record_static(CF_SUITE_RECORD)
        @test ok_s
        @test isempty(errs_s)
        @test run_validation_cli(["--check", CF_SUITE_RECORD]) == 0

        # Pinned suite references must match fresh 1-D solves at rtol = 1e-12
        live_srefs = CFV.expected_suite_references(;
            ref_perc=bench.reference, ref_rain=ref_rain_1d
        )
        @test isapprox(bench.reference.rcore, 8920.0; atol=1.0)
        @test isapprox(bench.reference.T_max[1], 1509.73; atol=0.02)
        @test isapprox(ref_rain_1d.rcore, 32200.0; atol=1.0)
        @test isapprox(ref_rain_1d.T[1], 1597.25; atol=0.02)
        for (sid, pinned) in CFV.SUITE_REFERENCE_VALUES
            @test isapprox(live_srefs[sid], pinned; rtol=1.0e-12, atol=0.0)
        end

        suite_raw = TOML.parsefile(CF_SUITE_RECORD)
        suite_vals = Dict(
            String(x["id"]) => Float64(x["value"]) for x in suite_raw["metrics"]
        )
        suite_refs = Dict(
            String(x["id"]) => Float64(x["reference"]) for x in suite_raw["metrics"]
        )
        serr(id) = abs(suite_vals[id] - suite_refs[id])
        @test serr("core_radius_nx129") < 0.75 * abs(m["core_radius_nx65"] - r65.rcore_ref)
        @test serr("centre_tmax_nx129") <
            0.75 * abs(m["centre_tmax_nx65"] - r65.T_centre_ref)
        @test serr("rainout_core_radius_nx129") < 0.75 * serr("rainout_core_radius_nx65")
        @test serr("rainout_centre_tend_nx129") < 0.75 * serr("rainout_centre_tend_nx65")
        @test isapprox(suite_vals["rainout_centre_tend_nx65"], 1595.3; atol=0.1)
        @test isapprox(suite_vals["rainout_centre_tend_nx129"], 1596.2; atol=0.1)
        @test isapprox(suite_vals["rainout_core_radius_nx65"], 30_400.0; atol=60.0)
        @test isapprox(suite_vals["rainout_core_radius_nx129"], 31_178.0; atol=1.0)
        @test isapprox(suite_vals["rainout_depleted_xfe_nx65"], 0.0192; atol=5.0e-4)
        @test_broken suite_vals["rainout_depleted_xfe_nx65"] <= 0.010
        @test 0.0 <= suite_vals["rainout_iron_inventory_drift_nx65"] <= 5.0e-5

        # Suite static checker tamper guards reaching each specific check in check_suite_record_static
        @test_throws DomainError CFV.check_suite_record_static("")
        @test !first(CFV.check_suite_record_static(CF_SUITE_RECORD * ".missing"))
        mktempdir() do sdir_t
            for (tag_t, mutate!, needle) in (
                ("atol", d -> (d["metrics"][1]["atol"] = 9999.0), "differs from the limit"),
                (
                    "ref",
                    d -> (d["metrics"][1]["reference"] += 1.0),
                    "differs from pinned 1-D value",
                ),
                ("val", d -> (d["metrics"][1]["value"] += 2000.0), "fails comparison"),
                ("units", d -> (d["metrics"][1]["units"] = "km"), "has units"),
                ("case", d -> (d["metrics"][1]["case"] = "wrong_case"), "has case"),
                (
                    "sha",
                    d -> (d["metadata"]["config_sha256"] = repeat("0", 64)),
                    "not match suite SHA-256",
                ),
            )
                bad_s = deepcopy(suite_raw)
                mutate!(bad_s)
                p_bad = _cf_write_toml(joinpath(sdir_t, "bad_$(tag_t).toml"), bad_s)
                ok_bs, errs_bs = CFV.check_suite_record_static(p_bad; check_doc_sync=false)
                @test !ok_bs
                @test any(occursin(needle, e) for e in errs_bs)
            end
        end

        # Dual-case suite_config_sha256 must change if only the rain-out formation time changes
        h_nom = CFV.suite_config_sha256()
        h_mod = CFV.suite_config_sha256(; rainout_t_form_myr=0.40)
        @test h_nom != h_mod
        @test length(h_nom) == 64
    end

    @testset "CI record reproducibility, tampering, CLI round trip and doc asset catalog" begin
        ok, errs = CFV.check_validation_reproducibility(bench, CF_RECORD)
        @test ok
        @test isempty(errs)
        @test run_core_formation_validation_check(CF_RECORD; bench=bench)
        @test run_validation_cli(["--check", CF_RECORD]; core_formation_bench=bench) == 0
        @test validation_case("core_formation").id == "core_formation"
        @test [c.id for c in VALIDATION_CASES] == [
            "spherical_conduction",
            "spherical_darcy_flow",
            "spherical_compaction",
            "spherical_pressure_diffusion",
            "spherical_momentum",
            "porous_shell",
            "melting_shell",
            "magma_ocean_conductivity",
            "core_formation",
            "ice_hydration",
            "hydrothermal_flow",
            "volatile_transport",
            "accretion_telescoping",
            "i2elvis_crosscode",
            "sphere_l16_3d",
            "aqueous_isotopes",
        ]
        @test_throws DomainError CFV.check_validation_reproducibility(bench, "")
        @test !first(CFV.check_validation_reproducibility(bench, CF_RECORD * ".missing"))

        raw = TOML.parsefile(CF_RECORD)
        @test [String(x["id"]) for x in raw["metrics"]] == collect(CFV.EXPECTED_METRIC_IDS)

        mktempdir() do dir
            # Tampered tolerance rejected
            i_tc = findfirst(x -> x["id"] == "centre_tmax_nx65", raw["metrics"])
            wide = deepcopy(raw)
            wide["metrics"][i_tc]["atol"] = 99.0
            ok_w, errs_w = CFV.check_validation_reproducibility(
                bench, _cf_write_toml(joinpath(dir, "wide.toml"), wide)
            )
            @test !ok_w
            @test any(occursin("differs from the limit of the code", e) for e in errs_w)

            # Tampered recorded value rejected
            moved = deepcopy(raw)
            moved["metrics"][i_tc]["value"] += 8.0
            moved["metadata"]["julia_version"] = string(VERSION)
            ok_m, errs_m = CFV.check_validation_reproducibility(
                bench, _cf_write_toml(joinpath(dir, "moved.toml"), moved)
            )
            @test !ok_m
            @test any(occursin("differs from recorded value", e) for e in errs_m)

            # Export CLI round trip, physics regression band check, and error paths
            exported = joinpath(dir, "exported.toml")
            commit = String(raw["metadata"]["src_commit"])
            @test CoreFormationExport.run_export_cli(
                [exported]; src_commit=commit, bench=bench, check_clean_tree=false
            ) == 0
            @test run_core_formation_validation_check(exported; bench=bench)

            shifted_m = copy(bench.metrics)
            shifted_m["centre_tmax_nx65"] += 5.0
            shifted_bench = (;
                reference=bench.reference, runs=bench.runs, metrics=shifted_m
            )
            @test CoreFormationExport.run_export_cli(
                [exported]; src_commit=commit, bench=shifted_bench, check_clean_tree=false
            ) == 1
            @test CoreFormationExport.run_export_cli(
                ["--accept-physics-change", exported];
                src_commit=commit,
                bench=shifted_bench,
                check_clean_tree=false,
            ) == 0

            # Out-of-tolerance metric refused even with --accept-physics-change
            broken_m = copy(bench.metrics)
            broken_m["centre_tmax_nx65"] -= 80.0
            broken_bench = (; reference=bench.reference, runs=bench.runs, metrics=broken_m)
            @test CoreFormationExport.run_export_cli(
                ["--accept-physics-change", exported];
                src_commit=commit,
                bench=broken_bench,
                check_clean_tree=false,
            ) == 1

            @test CoreFormationExport.run_export_cli(
                ["--unknown-flag"]; src_commit=commit, bench=bench, check_clean_tree=false
            ) == 2
            @test CoreFormationExport.run_export_cli(
                ["--accept-physics-change", "--suite", dir];
                src_commit=commit,
                check_clean_tree=false,
            ) == 2
            @test CoreFormationExport.run_export_cli(
                [exported];
                src_commit=commit,
                bench=bench,
                check_clean_tree=true,
                dirty_status=" M src/config.jl",
            ) == 1
            @test_throws DomainError CoreFormationExport.run_export_cli(
                [exported]; src_commit="bad", bench=bench, check_clean_tree=false
            )
            @test_throws ArgumentError CoreFormationExport.metric_description("unknown_id")

            # Suite export CLI round trip and malformed suite directory rejection
            sdir = joinpath(dir, "suite_runs")
            mkpath(sdir)
            write(joinpath(sdir, "header.csv"), join(CFV.SUITE_RESULT_HEADER, ",") * "\n")
            sraw = TOML.parsefile(CF_SUITE_RECORD)
            smap = Dict(String(x["id"]) => Float64(x["value"]) for x in sraw["metrics"])
            sref = Dict(String(x["id"]) => Float64(x["reference"]) for x in sraw["metrics"])
            write(
                joinpath(sdir, "result_perc_nx129.csv"),
                join(
                    Any[
                        "perc_nx129",
                        CFV.CASE_ID,
                        129,
                        CFV.R_PLANET_PERC,
                        0.85,
                        CFV.N_STEPS_PERC,
                        CFV.L_BOX_PERC / 128,
                        smap["core_radius_nx129"],
                        sref["core_radius_nx129"],
                        smap["core_t50_yr_nx129"],
                        sref["core_t50_yr_nx129"],
                        smap["depleted_mantle_xfe_nx129"],
                        sref["depleted_mantle_xfe_nx129"],
                        smap["centre_tmax_nx129"],
                        sref["centre_tmax_nx129"],
                        1300.0,
                        1300.0,
                        smap["tmax_rel_l2_hot_nx129"],
                        375.0,
                        400.0,
                        smap["iron_inventory_drift_nx129"],
                        1.0e-13,
                        300.0,
                    ],
                    ",",
                ) * "\n",
            )
            for (tag, nx) in (("rainout_nx65", 65), ("rainout_nx129", 129))
                sfx = nx == 65 ? "nx65" : "nx129"
                write(
                    joinpath(sdir, "result_$(tag).csv"),
                    join(
                        Any[
                            tag,
                            CFV.RAINOUT_CASE_ID,
                            nx,
                            CFV.R_PLANET_RAINOUT,
                            0.35,
                            CFV.N_STEPS_RAINOUT,
                            CFV.L_BOX_RAINOUT / (nx - 1),
                            smap["rainout_core_radius_$(sfx)"],
                            sref["rainout_core_radius_$(sfx)"],
                            3.4e5,
                            3.4e5,
                            get(smap, "rainout_depleted_xfe_$(sfx)", NaN),
                            0.0,
                            get(smap, "rainout_centre_tmax_$(sfx)", NaN),
                            get(sref, "rainout_centre_tmax_$(sfx)", NaN),
                            smap["rainout_centre_tend_$(sfx)"],
                            sref["rainout_centre_tend_$(sfx)"],
                            0.02,
                            5000.0,
                            5000.0,
                            get(smap, "rainout_iron_inventory_drift_$(sfx)", NaN),
                            1.0e-13,
                            200.0,
                        ],
                        ",",
                    ) * "\n",
                )
            end
            exported_suite = joinpath(dir, "exported_suite.toml")
            @test CoreFormationExport.run_export_cli(
                ["--suite", sdir, exported_suite]; src_commit=commit, check_clean_tree=false
            ) == 0
            ok_es, errs_es = CFV.check_suite_record_static(exported_suite)
            @test ok_es
            @test isempty(errs_es)
            @test CoreFormationExport.run_export_cli(
                ["--suite", joinpath(dir, "missing_dir"), exported_suite];
                src_commit=commit,
                check_clean_tree=false,
            ) == 1

            # Reject bad suite header and excess iron_drift
            sdir_bad = joinpath(dir, "suite_bad")
            cp(sdir, sdir_bad)
            write(joinpath(sdir_bad, "header.csv"), "bad,header\n")
            @test_throws ArgumentError CoreFormationExport.read_suite_results(sdir_bad)
            write(
                joinpath(sdir_bad, "header.csv"), join(CFV.SUITE_RESULT_HEADER, ",") * "\n"
            )
            bad_row = replace(
                read(joinpath(sdir_bad, "result_rainout_nx65.csv"), String),
                string(smap["rainout_iron_inventory_drift_nx65"]) => "1.0e-3",
            )
            write(joinpath(sdir_bad, "result_rainout_nx65.csv"), bad_row)
            @test_throws ArgumentError CoreFormationExport.read_suite_results(sdir_bad)
            # The drift can be absent only where the suite holds no metric of it
            missing_drift = replace(bad_row, "1.0e-3" => "NaN")
            write(joinpath(sdir_bad, "result_rainout_nx65.csv"), missing_drift)
            @test_throws ArgumentError CoreFormationExport.read_suite_results(sdir_bad)
            # A drift that the row holds must meet its limit also without a metric
            cp(sdir, sdir_bad; force=true)
            row129 = joinpath(sdir_bad, "result_rainout_nx129.csv")
            cols = split(strip(read(row129, String)), ",")
            cols[findfirst(==("iron_drift"), CFV.SUITE_RESULT_HEADER)] = "0.2"
            write(row129, join(cols, ",") * "\n")
            @test_throws ArgumentError CoreFormationExport.read_suite_results(sdir_bad)
        end

        # Every figure/media asset in docs/src/assets/ must be documented in scripts/README.md or benchmarks/README.md
        assets_dir = joinpath(@__DIR__, "..", "docs", "src", "assets")
        readme_text =
            read(joinpath(@__DIR__, "..", "scripts", "README.md"), String) *
            "\n" *
            read(joinpath(@__DIR__, "..", "benchmarks", "README.md"), String)
        media_exts = (".svg", ".png", ".pdf", ".gif", ".mp4")
        asset_files = filter(
            f -> any(endswith(f, ext) for ext in media_exts), readdir(assets_dir)
        )
        undocumented = [
            f for f in asset_files if !occursin(
                Regex(
                    "(?<![A-Za-z0-9_.-])" * replace(f, "." => "\\.") * "(?![A-Za-z0-9_.-])"
                ),
                readme_text,
            ) &&
                !occursin(
                    Regex(
                        "`" *
                        replace(splitext(f)[1], "." => "\\.") *
                        "\\.[A-Za-z0-9]+`\\s*/\\s*`\\" *
                        splitext(f)[2] *
                        "`",
                    ),
                    readme_text,
                )
        ]
        @test length(asset_files) >= 40
        @test isempty(undocumented)
    end
end
