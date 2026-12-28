using Test
using TOML
using StaticArrays
using Logging
using Erebus

isdefined(@__MODULE__, :HydrothermalFlowValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_hydrothermal_flow.jl"))
isdefined(@__MODULE__, :run_validation_cli) ||
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
isdefined(@__MODULE__, :HydrothermalFlowExport) ||
    include(joinpath(@__DIR__, "..", "tools", "export_validation_hydrothermal_flow.jl"))

const HFV = HydrothermalFlowValidation
const HF_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "hydrothermal_flow.toml")
)
const HF_SUITE_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "hydrothermal_flow_suite.toml")
)

@testset "Hydrothermal Convection and Spherical Cell-Flow Validation" begin
    @testset "4-arm linear stability Bessel closed forms and Sturm-Liouville eigenvalues" begin
        # Exact Bessel closed forms vs Richardson-extrapolated Sturm-Liouville across modes m = 1..4
        expected_bessel = (
            (:sphere_3d, 1, 101.91638),
            (:sphere_3d, 2, 91.94998),
            (:sphere_3d, 3, 99.35356),
            (:sphere_3d, 4, 112.07200),
            (:spherical_slice, 1, 126.73137),
            (:spherical_slice, 2, 92.35579),
            (:spherical_slice, 3, 95.01260),
            (:spherical_slice, 4, 105.66351),
            (:disk_2d, 1, 71.85342),
            (:disk_2d, 2, 57.96837),
            (:disk_2d, 3, 61.37098),
            (:disk_2d, 4, 69.07906),
        )
        for (arm, m, ra_exp) in expected_bessel
            ra_ex = HFV.bessel_rayleigh_darcy_exact(arm; mode=m)
            ra_sl = HFV.critical_rayleigh_darcy_eigenvalue(arm; mode=m)
            @test isapprox(ra_ex, ra_exp; atol=5.0e-4)
            @test isapprox(ra_sl, ra_ex; atol=5.0e-4)
        end

        # Thermal-metric-only Sturm-Liouville eigenvalues across m = 1..4
        expected_therm = ((1, 115.04107), (2, 88.91525), (3, 93.09040), (4, 104.31453))
        for (m, ra_exp) in expected_therm
            ra_sl = HFV.critical_rayleigh_darcy_eigenvalue(:thermal_only; mode=m)
            @test isapprox(ra_sl, ra_exp; atol=2.0e-3)
        end

        # Quadrupole m = 2 is the global minimum onset mode across all 4 geometry arms
        for arm in (:sphere_3d, :spherical_slice, :thermal_only, :disk_2d)
            vals = [HFV.critical_rayleigh_darcy_eigenvalue(arm; mode=m) for m in 1:4]
            @test vals[2] < vals[1] - 9.0
            @test vals[2] < vals[3] - 1.5
            @test vals[3] < vals[4] - 6.0
        end

        # 3-class discrimination guards on spherical-slice vs 3-D sphere and 2-D disk onset
        rac_3d = HFV.bessel_rayleigh_darcy_exact(:sphere_3d; mode=2)
        rac_sl = HFV.bessel_rayleigh_darcy_exact(:spherical_slice; mode=2)
        rac_dk = HFV.bessel_rayleigh_darcy_exact(:disk_2d; mode=2)
        @test isapprox(2.0 * rac_3d, 183.90; atol=1.0e-3)
        @test isapprox((rac_sl - rac_3d) / rac_3d, 0.00441; atol=2.0e-5)
        @test isapprox((rac_dk - rac_3d) / rac_3d, -0.36957; atol=2.0e-5)
        @test isapprox(1.5 * rac_dk, 86.95255; atol=1.0e-3)

        # Constitutive and Rayleigh-permeability setup constants documented on validation page
        @test isapprox(HFV.K_BULK_CASE, 2.2077; atol=1.0e-4)
        @test isapprox(
            HFV.ktotal_bruggeman(3.0, 0.6, 0.25),
            Erebus.ktotal(3.0, 0.6, 0.25);
            rtol=1.0e-14,
        )
        @test isapprox(HFV.G_SURF_CASE, 0.03047; atol=1.0e-5)
        @test isapprox(HFV.H_VOL_CASE, 1.8213e-6; rtol=1.0e-4)
        @test isapprox(HFV.permeability_for_rayleigh(45.0), 4.43e-13; rtol=1.0e-2)
        @test isapprox(HFV.permeability_for_rayleigh(72.0), 7.08e-13; rtol=1.0e-2)
        @test isapprox(HFV.permeability_for_rayleigh(250.0), 2.46e-12; rtol=1.0e-2)
        @test isapprox(HFV.permeability_for_rayleigh(300.0), 2.95e-12; rtol=1.0e-2)
        @test HFV.seed_phases(42) == HFV.DEFAULT_PHASES
        ph43 = HFV.seed_phases(43)
        @test ph43 != HFV.DEFAULT_PHASES
        @test all(x -> 0.0 <= x < 2.0 * pi, ph43)

        # Domain and argument error contracts
        @test_throws DomainError HFV.ktotal_bruggeman(0.0, 0.6, 0.25)
        @test_throws DomainError HFV.ktotal_bruggeman(3.0, 0.6, 1.2)
        @test_throws DomainError HFV.permeability_for_rayleigh(0.0)
        @test_throws DomainError HFV.ratio_al_for_heating(-1.0)
        @test_throws DomainError HFV.ratio_al_for_heating(1.0e-6; phi=1.0)
        @test_throws DomainError HFV.ratio_al_for_heating(1.0e-6; t_half_s=0.0)
        @test_throws DomainError HFV.bessel_rayleigh_darcy_exact(:sphere_3d; mode=0)
        @test_throws ArgumentError HFV.bessel_rayleigh_darcy_exact(:thermal_only; mode=2)
        @test_throws DomainError HFV.critical_rayleigh_darcy_eigenvalue(:sphere_3d; mode=-1)
        @test_throws DomainError HFV.critical_rayleigh_darcy_eigenvalue(
            :sphere_3d; Nr_pair=(20, 20)
        )
        @test_throws ArgumentError HFV.critical_rayleigh_darcy_eigenvalue(:bad_arm; mode=2)
    end

    @testset "Standalone 2-D polar Rayleigh-Darcy solver conservation, convergence and contracts" begin
        # Grid convergence between (36, 72) and (72, 144) on subcritical and supercritical cases
        p_sub_c = HFV.solve_polar_rayleigh_darcy(; Ra_sph=45.0, Nr=36, Ntheta=72)
        p_sub_f = HFV.solve_polar_rayleigh_darcy(; Ra_sph=45.0, Nr=72, Ntheta=144)
        @test isapprox(p_sub_c.T_core, p_sub_f.T_core; atol=0.6)
        @test isapprox(p_sub_f.Nu_core, 1.0; atol=5.0e-3)
        @test 0.0 <= p_sub_f.adv_power_residual <= 1.0e-13
        @test 0.0 <= p_sub_f.div_residual <= 1.0e-13

        p_sup_c = HFV.solve_polar_rayleigh_darcy(; Ra_sph=250.0, Nr=36, Ntheta=72)
        p_sup_f = HFV.solve_polar_rayleigh_darcy(; Ra_sph=250.0, Nr=72, Ntheta=144)
        @test isapprox(p_sup_c.T_core, p_sup_f.T_core; atol=4.8)
        @test isapprox(p_sup_c.T_mean_3d, p_sup_f.T_mean_3d; atol=1.8)
        @test 1.60 <= p_sup_f.Nu_core <= 2.20
        @test p_sup_f.q_rms > 100.0 * p_sub_f.q_rms
        @test 0.0 <= p_sup_f.adv_power_residual <= 1.0e-13
        @test 0.0 <= p_sup_f.div_residual <= 1.0e-13

        # Onset window Ra_sph = 72 in (57.97, 92.36) and quadrupole threshold bracketing around 92.36
        p_win_sl = HFV.solve_polar_rayleigh_darcy(;
            Ra_sph=72.0, arm=:spherical_slice, Nr=48, Ntheta=96
        )
        p_win_dk = HFV.solve_polar_rayleigh_darcy(;
            Ra_sph=72.0, arm=:disk_2d, Nr=48, Ntheta=96
        )
        p_below_sl = HFV.solve_polar_rayleigh_darcy(;
            Ra_sph=82.0, arm=:spherical_slice, Nr=48, Ntheta=96
        )
        p_above_sl = HFV.solve_polar_rayleigh_darcy(;
            Ra_sph=115.0, arm=:spherical_slice, Nr=48, Ntheta=96
        )
        @test p_win_sl.mode_amp[2] < p_win_sl.init_mode_amp
        @test p_below_sl.mode_amp[2] < p_below_sl.init_mode_amp
        @test p_above_sl.mode_amp[2] > p_above_sl.init_mode_amp
        @test p_win_dk.mode_amp[2] > 1.25 * p_win_dk.init_mode_amp
        @test p_win_dk.q_rms > 2.8 * p_win_sl.q_rms

        # Chondritic polar solver convergence and monotonicity across 1e-13 m^2 with intact frozen lid
        ch_lo = HFV.solve_polar_chondritic_planetesimal(; k0=1.0e-15, Nr=40, Ntheta=80)
        ch_on = HFV.solve_polar_chondritic_planetesimal(; k0=1.0e-13, Nr=40, Ntheta=80)
        ch_hi_c = HFV.solve_polar_chondritic_planetesimal(; k0=1.0e-12, Nr=32, Ntheta=64)
        ch_hi = HFV.solve_polar_chondritic_planetesimal(; k0=1.0e-12, Nr=48, Ntheta=96)
        @test ch_on.q_rms > 15.0 * ch_lo.q_rms
        @test ch_hi.q_rms > 20.0 * ch_on.q_rms
        @test isapprox(ch_hi_c.T_core, ch_hi.T_core; atol=12.0)
        @test 50.0 <= ch_lo.T_core - ch_hi.T_core <= 250.0
        @test 800.0 <= ch_hi.lid_thickness_m <= 5000.0

        # Domain and argument error contracts
        @test_throws DomainError HFV.solve_polar_rayleigh_darcy(; Ra_sph=-5.0)
        @test_throws DomainError HFV.solve_polar_rayleigh_darcy(; Ra_sph=45.0, Nr=4)
        @test_throws DomainError HFV.solve_polar_rayleigh_darcy(; Ra_sph=45.0, Ntheta=5)
        @test_throws ArgumentError HFV.solve_polar_rayleigh_darcy(;
            Ra_sph=45.0, arm=:unknown
        )
        @test_throws DomainError HFV.solve_polar_chondritic_planetesimal(; k0=0.0)
    end

    @testset "1-D spherical parameterized-Nusselt parity, Picard damping and cell-Peclet damping" begin
        # Constitutive literal guards, validate_config compliance, and runtime material propagation
        cfg_nom = HFV.make_boussinesq_case_config()
        cfg_chond = HFV.make_chondritic_sweep_config()
        @test_throws ArgumentError Erebus.validate_config(cfg_nom)
        @test_throws ArgumentError Erebus.validate_config(cfg_chond)
        for c in (cfg_nom, cfg_chond)
            kw = NamedTuple{fieldnames(SimulationConfig)}(
                ntuple(
                    i -> if fieldnames(SimulationConfig)[i] === :materials
                        MaterialConfig()
                    else
                        getfield(c, i)
                    end,
                    fieldcount(SimulationConfig),
                ),
            )
            @test (Erebus.validate_config(SimulationConfig(; kw...)); true)
        end
        mktempdir() do out_mat
            cfg_m = HFV.make_boussinesq_case_config(; Nx=17)
            st_m, c_m, ws_m, tel_m, _ = init_simulation(cfg_m; output_path=out_mat)
            tel_m !== nothing && close(tel_m)
            Erebus.interpolate_markers_to_grid!(
                st_m,
                c_m,
                cfg_m;
                p2m_workspace=ws_m.p2m,
                thread_buffers=ws_m.thread_buffers,
                interp_arrays=ws_m.interp_arrays,
            )
            idx_rock = something(findfirst(<(3), st_m.markers.core.tm), 0)
            @test 1 <= idx_rock <= length(st_m.markers)
            @test isapprox(
                st_m.markers.core.ktotalm[idx_rock], HFV.K_BULK_CASE; rtol=1.0e-12
            )
        end
        @test first(HFV.check_reference_literals_match_config(cfg_nom))
        @test isapprox(HFV._mean((2.0, 4.0, 9.0)), 5.0; rtol=1.0e-14)
        @test_throws DomainError HFV._mean(Float64[])
        @test_throws DomainError HFV.solve_hydrothermal_sphere_1d(; R_p=-1.0)
        @test_throws DomainError HFV.solve_hydrothermal_sphere_1d(; Nr=2)
        @test_throws DomainError HFV.solve_hydrothermal_sphere_1d(; picard_damping=0.0)
        @test_throws ArgumentError HFV.metric_nx("unknown_metric")
        @test_throws ArgumentError HFV.metric_limit("unknown_metric_nx65")
        @test_throws ArgumentError HFV.suite_reference_value("unknown_metric_nx65")
        @test_throws ArgumentError HydrothermalFlowExport.metric_description(
            "unknown_metric_nx65"
        )
        @test_throws DomainError HydrothermalFlowExport._checked_commit("not_a_sha")

        for bad_kw in (
            (; phi_init=0.35),
            (; T_surf=300.0),
            (; alpha_f=5.0e-4),
            (; thermal_buoyancy=false),
        )
            @test !first(
                HFV.check_reference_literals_match_config(
                    HFV.make_boussinesq_case_config(; bad_kw...)
                ),
            )
        end

        # Live 2-D Erebus HydrothermalConfig(active=true) vs 1-D spherical reference at damp = 1.0 and 0.5
        sub_check = HFV.evaluate_subgrid_parity_and_peclet_check(; Nx=37)
        @test isapprox(sub_check.T_core_1d_damp05, sub_check.T_core_1d_damp1; atol=1.0)
        @test isapprox(sub_check.T_core_2d_damp1, sub_check.T_core_1d_damp1; atol=8.0)
        @test isapprox(sub_check.T_core_2d_damp05, sub_check.T_core_1d_damp05; atol=8.0)
        @test isapprox(sub_check.T_core_2d_damp05, sub_check.T_core_2d_damp1; atol=5.0)
        @test 80.0 <= sub_check.T_core_cond_1d - sub_check.T_core_1d_damp05 <= 350.0
        # Clobbered k_prev memory reset under-predicts k_eff and overheats T_core
        @test sub_check.k_eff_clobbered < 0.80 * sub_check.k_eff_converged
        @test 12.0 <= sub_check.T_core_1d_clobbered - sub_check.T_core_1d_damp05 <= 120.0
        # Cell-Peclet damping reduces subgrid conductivity across Pe ~ 1 and Pe >> 1
        @test HFV.K_BULK_CASE + 0.5 <
            sub_check.k_mean_peclet_mid <
            0.85 * sub_check.k_mean_peclet_undamped
        @test sub_check.k_mean_peclet_damped < 0.55 * sub_check.k_mean_peclet_undamped

        # 2-step chondritic sweep runner smoke check (frozen outer lid and pore-water conservation)
        ch_smoke = HFV.run_chondritic_sweep_case(; Nx=25, k0=1.0e-13, n_steps=2)
        @test 160.0 <= ch_smoke.T_core <= 220.0
        @test 0.0 <= ch_smoke.water_mass_drift <= 1.0e-5
    end

    @testset "The flow through the surface of the body" begin
        # A body of 3 x 3 cells; water flows out through its right side and along its top row
        rock = zeros(7, 7)
        rock[3:5, 3:5] .= 1.0
        qx, qy = zeros(7, 7), zeros(7, 7)
        qx[3:5, 5] .= [1.0, -2.0, 3.0] .* 1.0e-9
        qx[3, 3:4] .= 1.0e-6
        @test isapprox(HFV.surface_leak(rock, qx, qy), 6.0e-9 / 12.0; rtol=1.0e-12)
        qy[2, 4] = -6.0e-9
        @test isapprox(HFV.surface_leak(rock, qx, qy), 12.0e-9 / 12.0; rtol=1.0e-12)
        # 1 marker of 16 that crosses a face after the solve does not change the result: the cell
        # at half of its markers counts neither as rock nor as air
        rock[4, 5] = 8 / 16
        at_half = HFV.surface_leak(rock, qx, qy)
        rock[4, 5] = 7 / 16
        @test isapprox(HFV.surface_leak(rock, qx, qy), at_half; rtol=1.0e-12)
        @test isapprox(at_half, 10.0e-9 / 11.0; rtol=1.0e-12)
        # Without a surface there is no measurement, and also when most of it lies in unclear cells
        @test isnan(HFV.surface_leak(ones(7, 7), qx, qy))
        rock[3:5, 5] .= 9 / 16
        @test isfinite(HFV.surface_leak(rock, qx, qy))
        rock[5, 3:4] .= 9 / 16
        rock[3, 4] = 9 / 16
        @test isnan(HFV.surface_leak(rock, qx, qy))
    end

    @testset "5 defective-operator and configuration discrimination controls" begin
        ctrls = HFV.evaluate_operator_controls(; Nx=33)

        # Disabled thermal_buoyancy collapses Darcy circulation by > 1e4x and restores conductive core
        @test ctrls.nominal.q_rms > 1.0e4 * max(ctrls.ctrl_no_buoyancy.q_rms, 1.0e-30)
        @test 35.0 <= ctrls.ctrl_no_buoyancy.T_core - ctrls.nominal.T_core <= 140.0

        # Unweighted compute_fluid_advection_heat! (spherical_flow = false) breaks 3-D advective balance
        @test 0.0 <= ctrls.nominal.adv_power_residual <= 2.0e-3
        @test 3.0e-2 <= ctrls.ctrl_unweighted_adv_power_residual <= 0.50
        @test ctrls.ctrl_unweighted_adv_power_residual >
            20.0 * ctrls.nominal.adv_power_residual

        # Unsealed sticky-air effective permeability (k_air(phimin) = k0) leaks Darcy flux across r = R_p by > 1e4x
        @test ctrls.ctrl_unsealed_surface_q_leak >
            1.0e4 * max(ctrls.nominal_surface_q_leak, 1.0e-30)

        # Single-pass Picard k_prev = k_lattice suppresses convective gain by 50% at gamma = 0.5
        @test isapprox(
            (ctrls.ctrl_clobbered_keff - ctrls.k_lattice) /
            (ctrls.ctrl_converged_keff - ctrls.k_lattice),
            0.5;
            rtol=1.0e-10,
        )

        # 2-D disk (spherical_metric = false, spherical_flow = false) at Ra_sph = 72 overheats and convects early
        @test 80.0 <= ctrls.ctrl_disk_ra72.T_core - ctrls.slice_ra72.T_core <= 160.0
        @test ctrls.ctrl_disk_ra72.q_rms > 1.8 * ctrls.slice_ra72.q_rms
    end

    @testset "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" begin
        bench = HFV.evaluate_hydrothermal_flow_benchmark()
        ok_rep, errs_rep = HFV.check_validation_reproducibility(bench, HF_RECORD)
        @test ok_rep
        @test isempty(errs_rep)
        @test run_hydrothermal_flow_validation_check(HF_RECORD; bench=bench)
        @test run_validation_cli(["--check", HF_RECORD]; hydrothermal_flow_bench=bench) == 0
        @test any(c -> c.id == "hydrothermal_flow", VALIDATION_CASES)
        empty_bench = (; runs=Dict{Symbol,Any}(), metrics=Dict{String,Float64}())
        @test !first(HFV.check_validation_reproducibility(empty_bench, HF_RECORD))

        # Verify physical onset separation inside live Nx = 65 CI benchmark
        @test 60.0 <=
            bench.metrics["sub_core_tfinal_nx65"] - bench.metrics["sup_core_tfinal_nx65"] <=
            115.0
        @test 1.45 <= bench.metrics["sup_nusselt_core_nx65"] <= 2.10
        @test bench.metrics["sup_qrms_3d_nx65"] > 100.0 * bench.metrics["sub_qrms_3d_nx65"]
        @test 0.0 <= bench.metrics["sup_adv_power_residual_nx65"] <= 1.0e-5
        @test 0.0 <= bench.metrics["sup_surface_q_leak_nx65"] <= 1.0e-14
        @test 0.0 <= bench.metrics["sup_water_mass_drift_nx65"] <= 1.0e-5
        @test 0.0 <= bench.metrics["sup_thermal_lse_residual_nx65"] <= 1.0e-9

        # Static suite record (pinned fast check + live verification against expected_suite_references)
        ok_fast, errs_fast = HFV.check_suite_record_static(HF_SUITE_RECORD)
        @test ok_fast
        @test isempty(errs_fast)
        sref = HFV.expected_suite_references()
        ok_suite, errs_suite = HFV.check_suite_record_static(HF_SUITE_RECORD; refs=sref)
        @test ok_suite
        @test isempty(errs_suite)
        @test run_validation_cli(["--check", HF_SUITE_RECORD]) == 0

        suite_raw = TOML.parsefile(HF_SUITE_RECORD)
        smap = Dict(String(m["id"]) => Float64(m["value"]) for m in suite_raw["metrics"])
        for id in HFV.suite_metric_ids()
            @test isapprox(
                HFV.suite_reference_value(id), sref[id]; rtol=1.0e-10, atol=1.0e-12
            )
        end

        # The core temperature at Ra = 250 converges with the square of the cell size. The order
        # comes from 3 grids alone, without the polar solver: for order p, an error of (32 / n)^p
        # at n cells gives the ratio of the 2 changes (2.86 for order 2)
        ratio(p) = (1.0 - (2 / 3)^p) / ((2 / 3)^p - 0.5^p)
        t33, t49 = map((33, 49)) do n
            HFV.run_boussinesq_case(; Nx=n, Ra_sph=HFV.RA_SUP_CASE).T_core
        end
        t65 = bench.metrics["sup_core_tfinal_nx65"]
        @test t33 > t49 > t65
        @test isapprox(ratio(2.0), 20 / 7; rtol=1.0e-12)
        @test ratio(1.5) <= (t33 - t49) / (t49 - t65) <= ratio(2.5)

        # The polar solver is of first order in its shell width, so its own grid error at 72
        # shells is twice its change from 72 to 144 shells. The slice at 129 nodes is as close
        # to it as that error, and it stays conductive at Ra = 45
        ref_sup = sref["sup_core_tfinal_nx129"]
        fine = HFV.solve_polar_rayleigh_darcy(; Ra_sph=250.0, Nr=144, Ntheta=288)
        ref_error = 2.0 * (ref_sup - fine.T_core)
        @test 3.0 <= ref_error <= 5.0
        @test abs(smap["sup_core_tfinal_nx129"] - ref_sup) <= ref_error
        @test abs(smap["sub_core_tfinal_nx129"] - sref["sub_core_tfinal_nx129"]) <= 0.5

        # Chondritic 26Al permeability sweep across 1e-13 m^2 at Nx = 65 and Nx = 129
        @test smap["sweep_qrms_k1e13_nx65"] > 12.0 * smap["sweep_qrms_k1e14_nx65"]
        @test smap["sweep_qrms_k3e13_nx65"] > 8.0 * smap["sweep_qrms_k1e13_nx65"]
        # Unsteady plumes: 5 seeds give ratios from 1.42 to 1.76
        @test smap["sweep_qrms_k1e12_nx65"] > 1.2 * smap["sweep_qrms_k3e13_nx65"]
        @test isapprox(
            smap["sweep_tcore_k1e15_nx65"], sref["sweep_tcore_k1e15_nx65"]; atol=2.0
        )
        @test smap["sweep_tcore_k1e13_nx65"] > smap["sweep_tcore_k1e12_nx65"] + 75.0
        @test smap["sweep_tcore_k1e14_nx129"] > smap["sweep_tcore_k1e12_nx129"] + 75.0
        @test 800.0 <= smap["sweep_lid_m_k1e12_nx65"] <= 5000.0
        @test 800.0 <= smap["sweep_lid_m_k1e12_nx129"] <= 5000.0

        # 3-arm x 3-seed {42, 43, 44} spherical cell-flow benchmark at Nx = 65 and Nx = 129
        @test smap["geom_disk_tcore_mean_nx65"] >
            smap["geom_thermal_tcore_mean_nx65"] + 15.0
        @test smap["geom_thermal_tcore_mean_nx65"] >
            smap["geom_slice_tcore_mean_nx65"] + 4.0
        @test smap["geom_disk_tcore_mean_nx129"] >
            smap["geom_thermal_tcore_mean_nx129"] + 15.0
        @test smap["geom_thermal_tcore_mean_nx129"] >
            smap["geom_slice_tcore_mean_nx129"] + 4.0
        @test 0.0 <= smap["geom_slice_seed_spread_tcore_nx65"] <= 6.0
        @test 0.0 <= smap["geom_slice_seed_spread_tcore_nx129"] <= 6.0
        @test 0.0 <= smap["geom_slice_adv_res_mean_nx129"] <= 1.0e-5
        @test 1.0e-2 <= smap["geom_thermal_adv_res_mean_nx129"] <= 0.50

        # Negative / tampered-record rejection tests and exporter CLI refusal paths
        mktempdir() do dir
            commit = repeat("b", 40)
            out_rec = joinpath(dir, "hydrothermal_flow_out.toml")
            @test HydrothermalFlowExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bench, check_clean_tree=false
            ) == 0
            ok_rt, errs_rt = HFV.check_validation_reproducibility(bench, out_rec)
            @test ok_rt
            @test isempty(errs_rt)

            rec_txt = read(out_rec, String)
            bad_sha = joinpath(dir, "bad_sha.toml")
            write(
                bad_sha, replace(rec_txt, HFV.canonical_config_sha256() => repeat("0", 64))
            )
            ok_bs, errs_bs = HFV.check_validation_reproducibility(bench, bad_sha)
            @test !ok_bs
            @test any(e -> occursin("config_sha256", e), errs_bs)

            bad_tol = joinpath(dir, "bad_tol.toml")
            write(
                bad_tol,
                replace(
                    rec_txt,
                    "atol = 2.0000000000000000e+01" => "atol = 9.9000000000000000e+01",
                ),
            )
            ok_bt, errs_bt = HFV.check_validation_reproducibility(bench, bad_tol)
            @test !ok_bt
            @test any(e -> occursin("Recorded tolerance", e), errs_bt)

            bad_metrics = copy(bench.metrics)
            bad_metrics["sup_core_tfinal_nx65"] += 35.0
            ok_rb, errs_rb = HFV.check_physics_regression_bands(bad_metrics, out_rec)
            @test !ok_rb
            @test any(e -> occursin("outside physics regression band", e), errs_rb)
            bad_bench = (;
                runs=bench.runs, metrics=bad_metrics, references=bench.references
            )
            @test !first(HFV.check_validation_reproducibility(bad_bench, out_rec))
            @test HydrothermalFlowExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bad_bench, check_clean_tree=false
            ) == 1

            @test HydrothermalFlowExport.run_export_cli(
                [out_rec];
                src_commit=commit,
                bench=bench,
                check_clean_tree=true,
                dirty_status=" M src/numerics/thermal.jl",
            ) == 1
            @test HydrothermalFlowExport.run_export_cli(["--bad-flag"]) == 2
            @test HydrothermalFlowExport.run_export_cli([
                "--accept-physics-change", "--suite", dir, out_rec
            ]) == 2

            # Suite export round-trip and tampered suite rejection
            sdir = joinpath(dir, "suite_in")
            mkpath(sdir)
            HFV.write_synthetic_suite_dir_from_record!(sdir, HF_SUITE_RECORD)
            out_suite = joinpath(dir, "suite_out.toml")
            @test HydrothermalFlowExport.run_export_cli(
                ["--suite", sdir, out_suite]; src_commit=commit, check_clean_tree=false
            ) == 0
            ok_sout, errs_sout = HFV.check_suite_record_static(
                out_suite; check_doc_sync=false, refs=sref
            )
            @test ok_sout
            @test isempty(errs_sout)

            s_txt = read(out_suite, String)
            bad_s_sha = joinpath(dir, "bad_s_sha.toml")
            write(bad_s_sha, replace(s_txt, HFV.suite_config_sha256() => repeat("f", 64)))
            ok_bss, errs_bss = HFV.check_suite_record_static(
                bad_s_sha; check_doc_sync=false, refs=sref
            )
            @test !ok_bss
            @test any(e -> occursin("suite SHA-256", e), errs_bss)

            sdir_bad = joinpath(dir, "suite_bad")
            cp(sdir, sdir_bad)
            write(joinpath(sdir_bad, "header.csv"), "wrong,cols\n")
            @test_throws ArgumentError HydrothermalFlowExport.read_suite_results(sdir_bad)
            rm(joinpath(sdir_bad, "header.csv"))
            @test_throws ArgumentError HydrothermalFlowExport.read_suite_results(sdir_bad)
            sdir_row = joinpath(dir, "suite_row")
            cp(sdir, sdir_row)
            write(joinpath(sdir_row, "result_sub_nx129.csv"), "only,three,cols\n")
            @test_throws ArgumentError HydrothermalFlowExport.read_suite_results(sdir_row)
        end

        # Every media asset in docs/src/assets/ must be cataloged in scripts/README.md or benchmarks/README.md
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
        for svg in (
            "validation_hydrothermal_flow_light.svg",
            "validation_hydrothermal_flow_dark.svg",
            "validation_hydrothermal_geometry_light.svg",
            "validation_hydrothermal_geometry_dark.svg",
            "validation_hydrothermal_controls_light.svg",
            "validation_hydrothermal_controls_dark.svg",
        )
            @test svg in asset_files
        end
        @test isempty(undocumented)
    end
end
