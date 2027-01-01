using Erebus
using Test
using TOML

if !isdefined(@__MODULE__, :I2ElvisCrossCodeValidation)
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_i2elvis_crosscode.jl"))
end
const ICV = I2ElvisCrossCodeValidation

if !isdefined(@__MODULE__, :I2ElvisCrossCodeExport)
    include(joinpath(@__DIR__, "..", "tools", "export_validation_i2elvis_crosscode.jl"))
end
const ICE = I2ElvisCrossCodeExport

if !isdefined(@__MODULE__, :run_i2elvis_crosscode_validation_check)
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
end

const IC_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "i2elvis_crosscode.toml")
)
const IC_SUITE_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "i2elvis_crosscode_suite.toml")
)

@testset "i2elvis Cross-Code Validation" begin
    @testset "26Al input matching and preflight marker equivalence" begin
        @test_throws DomainError ICV.f_al_matched_i2elvis(; rho_sil=0.0)
        @test_throws DomainError ICV.f_al_matched_i2elvis(; cp_i2elvis=-10.0)
        @test_throws DomainError ICV.f_al_matched_i2elvis(; has_metal=true, Xfe_bulk=-0.01)
        @test_throws DomainError ICV.f_al_matched_i2elvis(; has_metal=true, Xfe_bulk=1.0)

        t_form_yr = 1.0e6
        rate_i2_pure = ICV.i2elvis_heating_rate_K_s(
            t_form_yr; ratio_al=5.25e-5, cp_J_kgK=1000.0, include_long_lived=false
        )
        rate_i2_full = ICV.i2elvis_heating_rate_K_s(
            t_form_yr; ratio_al=5.25e-5, cp_J_kgK=1000.0, include_long_lived=true
        )
        @test isapprox(rate_i2_pure, 5.80164e-11; rtol=5.0e-4)
        @test isapprox(rate_i2_full - rate_i2_pure, 1.141e-14; rtol=2.0e-2)

        # Unmatched Erebus default constants at ratio_al = 5.25e-5 heat +8.98% faster at rho_s = 3300.
        ratio_default_vs_i2 =
            ICV.erebus_heating_rate_K_s(t_form_yr; matched=false, ratio_al=5.25e-5) /
            rate_i2_pure
        @test isapprox(ratio_default_vs_i2, 1.0898; atol=1.5e-3)

        ratio_matched_vs_i2 =
            ICV.erebus_heating_rate_K_s(t_form_yr; matched=true, ratio_al=5.25e-5) /
            rate_i2_pure
        @test isapprox(ratio_matched_vs_i2, 1.0; atol=1.0e-12)

        # Preflight marker verification on live SimulationState (L0 dry rock and L3-Control with metal).
        mktempdir() do dir
            l0_toml = joinpath(dir, "erebus_l0.toml")
            ICV.write_erebus_case_toml(
                l0_toml;
                rung=:L0,
                baseline=:Hot,
                Nx=25,
                n_steps=2,
                dt_yr=2000.0,
                matched=true,
            )
            cfg_l0 = Erebus.load_config(l0_toml)
            Erebus.validate_config(cfg_l0)
            res_l0 = ICV.preflight_erebus_marker_heating(cfg_l0)
            @test isapprox(res_l0.rock_dTdt_K_s, rate_i2_pure; rtol=2.0e-3)
            @test isapprox(res_l0.air_hr_max, 0.0; atol=1.0e-20)
            @test isapprox(res_l0.air_T_mean_K, 290.0; atol=0.5)
            paired_l0 = ICV.run_erebus_crosscode_case(cfg_l0; Nr_ref=32)
            @test isapprox(paired_l0.profile_rmse_1d_K, 0.0; atol=5.0)

            l3_toml = joinpath(dir, "erebus_l3_ctrl.toml")
            ICV.write_erebus_case_toml(
                l3_toml;
                rung=:L3_control,
                baseline=:Hot,
                Nx=25,
                n_steps=2,
                dt_yr=2000.0,
                matched=true,
            )
            cfg_l3 = Erebus.load_config(l3_toml)
            Erebus.validate_config(cfg_l3)
            res_l3 = ICV.preflight_erebus_marker_heating(cfg_l3)
            rate_i2_l2 = ICV.i2elvis_heating_rate_K_s(
                t_form_yr;
                ratio_al=5.25e-5,
                cp_J_kgK=ICV.CP_SIL_L2_REF,
                include_long_lived=false,
            )
            @test isapprox(res_l3.rock_dTdt_K_s, rate_i2_l2; rtol=2.0e-3)
            @test isapprox(res_l3.max_Xfe_drift, 0.0; atol=1.0e-14)

            # Unmatched default TOML and adaptive suite TOML must validate cleanly.
            def_toml = joinpath(dir, "erebus_l1_def.toml")
            ICV.write_erebus_case_toml(def_toml; rung=:L1, baseline=:Hot, matched=false)
            cfg_def = Erebus.load_config(def_toml)
            Erebus.validate_config(cfg_def)
            @test isapprox(cfg_def.thermodynamics.tmsolidphase, 1400.0; atol=1.0e-9)

            def_l2b_toml = joinpath(dir, "erebus_l2b_def.toml")
            ICV.write_erebus_case_toml(
                def_l2b_toml; rung=:L2b, baseline=:Hot, matched=false
            )
            cfg_def_l2b = Erebus.load_config(def_l2b_toml)
            Erebus.validate_config(cfg_def_l2b)
            @test isapprox(cfg_def_l2b.solver.etamin, ICV.ETA_NUM_I2ELVIS; rtol=1.0e-12)

            suite_l0_toml = joinpath(dir, "erebus_suite_l0.toml")
            ICV.write_erebus_case_toml(suite_l0_toml; rung=:L0, baseline=:Hot, matched=true)
            cfg_s0 = Erebus.load_config(suite_l0_toml)
            @test isapprox(cfg_s0.solver.etamin, ICV.ETA_NUM_I2ELVIS; rtol=1.0e-12)
            @test isapprox(cfg_s0.time.DTmax, 1000.0; rtol=1.0e-12)
            @test isapprox(cfg_s0.materials.kphim0[1], 1.0e-30; rtol=1.0e-12)
        end
    end

    @testset "1-D cylindrical vs spherical FV solver and cooling eigenvalue" begin
        @test_throws DomainError ICV.solve_planetesimal_1d(; R_p=0.0)
        @test_throws DomainError ICV.solve_planetesimal_1d(; Nr=4)
        @test_throws DomainError ICV.solve_planetesimal_1d(; dt_yr=-100.0)
        @test_throws DomainError ICV.solve_planetesimal_1d(; phi_init=1.0)
        @test_throws DomainError ICV.solve_planetesimal_1d(; sticky_air_dx_m=-10.0)
        @test_throws ArgumentError ICV.solve_planetesimal_1d(; soft_turb_mode=:invalid)

        # Fundamental conductive cooling eigenvalue ratio: pi^2 / j_{0,1}^2 = 1.70660.
        eig = ICV.verify_conductive_cooling_eigenvalues(; Nr=160, n_steps=120)
        j01 = 2.404825557695773
        expected_ratio = (pi^2) / (j01^2)
        @test isapprox(eig.cyl_rate_rel_err, 0.0; atol=6.0e-3)
        @test isapprox(eig.sph_rate_rel_err, 0.0; atol=6.0e-3)
        @test isapprox(eig.sph_to_cyl_rate_ratio, expected_ratio; rtol=1.0e-2)

        # Small (10 km, 1.0 Myr) L0: 2-D disk vs 3-D sphere peak-T separation (~144 K) & convergence.
        s_cyl_50 = ICV.solve_planetesimal_1d(;
            R_p=10_000.0, t_form_yr=1.0e6, dt_yr=2000.0, n_steps=400, Nr=50, spherical=false
        )
        s_cyl_100 = ICV.solve_planetesimal_1d(;
            R_p=10_000.0,
            t_form_yr=1.0e6,
            dt_yr=2000.0,
            n_steps=400,
            Nr=100,
            spherical=false,
        )
        s_cyl_200 = ICV.solve_planetesimal_1d(;
            R_p=10_000.0,
            t_form_yr=1.0e6,
            dt_yr=2000.0,
            n_steps=400,
            Nr=200,
            spherical=false,
        )
        s_sph_200 = ICV.solve_planetesimal_1d(;
            R_p=10_000.0, t_form_yr=1.0e6, dt_yr=2000.0, n_steps=400, Nr=200, spherical=true
        )
        err_50 = abs(s_cyl_50.T_peak_K - s_cyl_200.T_peak_K)
        err_100 = abs(s_cyl_100.T_peak_K - s_cyl_200.T_peak_K)
        @test err_100 < err_50
        @test err_100 <= 1.5
        @test 120.0 <= (s_cyl_200.T_peak_K - s_sph_200.T_peak_K) <= 175.0
        @test isapprox(s_cyl_200.energy_rel_err, 0.0; atol=1.0e-11)
        @test isapprox(s_sph_200.energy_rel_err, 0.0; atol=1.0e-11)

        # L1 (phi_init = 0.75) cold pressing + sintering and L2a/L2b/L2c melting regimes.
        s_l1 = ICV.solve_planetesimal_1d(;
            R_p=10_000.0,
            t_form_yr=1.5e6,
            dt_yr=2000.0,
            n_steps=600,
            Nr=160,
            spherical=false,
            porosity_active=true,
            phi_init=0.75,
        )
        @test 0.02 <= s_l1.d_shell_unsintered_frac < s_l1.d_shell_phi40_frac <= 0.25
        @test isapprox(s_l1.phi_centre_final, 0.0; atol=1.0e-6)

        s_l2a = ICV.solve_planetesimal_1d(;
            R_p=50_000.0,
            t_form_yr=0.5e6,
            dt_yr=2000.0,
            n_steps=900,
            Nr=100,
            spherical=false,
            cp_sil=ICV.CP_SIL_L2_REF,
            melting_active=true,
            soft_turb_mode=:none,
        )
        s_l2b_er = ICV.solve_planetesimal_1d(;
            R_p=50_000.0,
            t_form_yr=0.5e6,
            dt_yr=2000.0,
            n_steps=900,
            Nr=100,
            spherical=false,
            cp_sil=ICV.CP_SIL_L2_REF,
            melting_active=true,
            soft_turb_mode=:erebus,
        )
        s_l2b_i2 = ICV.solve_planetesimal_1d(;
            R_p=50_000.0,
            t_form_yr=0.5e6,
            dt_yr=2000.0,
            n_steps=900,
            Nr=100,
            spherical=false,
            cp_sil=ICV.CP_SIL_L2_REF,
            melting_active=true,
            soft_turb_mode=:i2elvis,
        )
        @test s_l2b_er.T_peak_K < s_l2a.T_peak_K - 80.0
        @test isapprox(s_l2b_er.T_peak_K, s_l2b_i2.T_peak_K; atol=25.0)

        # Sticky-air boundary stencil overlap cools outer porous rim in L3 core formation.
        s_l3_dir = ICV.solve_planetesimal_1d(;
            R_p=50_000.0,
            t_form_yr=1.0e6,
            dt_yr=5000.0,
            n_steps=600,
            Nr=120,
            spherical=false,
            cp_sil=ICV.CP_SIL_L2_REF,
            porosity_active=true,
            phi_init=0.75,
            melting_active=true,
            soft_turb_mode=:erebus,
            coreformation_active=true,
            Xfe_init=0.20,
            sticky_air_dx_m=0.0,
        )
        s_l3_air = ICV.solve_planetesimal_1d(;
            R_p=50_000.0,
            t_form_yr=1.0e6,
            dt_yr=5000.0,
            n_steps=600,
            Nr=120,
            spherical=false,
            cp_sil=ICV.CP_SIL_L2_REF,
            porosity_active=true,
            phi_init=0.75,
            melting_active=true,
            soft_turb_mode=:erebus,
            coreformation_active=true,
            Xfe_init=0.20,
            sticky_air_dx_m=2000.0,
        )
        # 1-D cylinder, 120 shells, random mixture of rock and metal (metal at 30 W/(m K)).
        @test isapprox(s_l3_air.r_core_frac, 0.4334; atol=0.010)
        @test s_l3_air.r_core_frac < s_l3_dir.r_core_frac - 0.05
        @test isapprox(s_l3_air.fe_rel_drift, 0.0; atol=1.0e-12)
    end

    @testset "Binary .prn parser, node offsets, and i2elvis run-directory generator" begin
        mktempdir() do dir
            prn_path = joinpath(dir, "dd_5.prn")
            xnumx, ynumy, rocknum, bondnum, marknum = 41, 41, 7, 25, 240
            ICV.write_synthetic_i2elvis_prn(
                prn_path;
                xnumx=xnumx,
                ynumy=ynumy,
                rocknum=rocknum,
                bondnum=bondnum,
                marknum=marknum,
                r_planet_m=50_000.0,
                timesum_yr=1.5e6,
                T_centre_K=1700.0,
                T_surf_K=290.0,
                phi_lid=0.44,
            )
            exp_bytes = ICV.expected_prn_byte_size(xnumx, ynumy, rocknum, bondnum, marknum)
            @test filesize(prn_path) == exp_bytes

            snap = ICV.read_i2elvis_prn(prn_path)
            @test snap.header.xnumx == xnumx
            @test snap.header.ynumy == ynumy
            @test isapprox(snap.header.timesum_yr, 1.5e6; rtol=1.0e-12)
            @test length(snap.markx) == marknum + 1

            # Verify node-record byte offsets (ro 61..64, tk 89..92, kt 105..108, ht 109..112).
            ic = div(xnumx + 1, 2)
            @test isapprox(snap.ro_grid[ic, ic], 3300.0; rtol=1.0e-6)
            @test isapprox(snap.ro_grid[1, 1], 1.0; rtol=1.0e-6)
            @test isapprox(snap.tk_grid[ic, ic], 1700.0; rtol=1.0e-5)
            @test isapprox(snap.tk_grid[1, 1], 290.0; rtol=1.0e-5)
            @test isapprox(snap.kt_grid[ic, ic], 3.0; rtol=1.0e-6)
            @test isapprox(snap.kt_grid[1, 1], 3000.0; rtol=1.0e-6)
            @test isapprox(snap.ht_grid[ic, ic], 1.0e-7; rtol=1.0e-5)
            @test isapprox(snap.ht_grid[1, 1], 0.0; atol=1.0e-12)

            diag = ICV.summarize_i2elvis_prn(snap; phi_cold_ref=0.44)
            @test isapprox(diag.T_centre_K, 1700.0; atol=40.0)
            @test 0.05 <= diag.perco_frac <= 0.95
            @test 0.02 <= diag.melt2_frac <= diag.perco_frac

            # Without phi_cold_ref, cold-pressed outer lid (< 700 K, phi_lid = 0.44 < por_init = 0.75)
            # must still report positive unsintered shell thickness (zero hot sintering below 700 K).
            diag_auto = ICV.summarize_i2elvis_prn(snap)
            d_unsint_exact = 1.0 - sqrt(1.0 - (700.0 - 290.0) / (1700.0 - 290.0))
            @test isapprox(diag_auto.d_shell_unsintered_frac, d_unsint_exact; atol=0.06)

            # Truncated (including 233-byte short header) and malformed .prn files throw ArgumentError.
            short_hdr_path = joinpath(dir, "short233.prn")
            write(short_hdr_path, read(prn_path)[1:233])
            @test_throws ArgumentError ICV.read_i2elvis_prn(short_hdr_path)

            trunc_path = joinpath(dir, "trunc.prn")
            write(trunc_path, read(prn_path)[1:(exp_bytes - 17)])
            @test_throws ArgumentError ICV.read_i2elvis_prn(trunc_path)

            bad_hdr = collect(read(prn_path))
            bad_hdr[2] = UInt8(4)
            bad_path = joinpath(dir, "bad_hdr.prn")
            write(bad_path, bad_hdr)
            @test_throws ArgumentError ICV.read_i2elvis_prn(bad_path)

            # Log validator checks explicit "Reached timeexit" termination marker.
            good_log = joinpath(dir, "run_ok.log")
            write(
                good_log,
                "KRUG 1\nReached timeexit (timesum 4.000000e+06 yr > timeexit 3.999999e+06 yr) >>> QUIT\n",
            )
            @test ICV.validate_i2elvis_run_log(good_log)
            bad_log = joinpath(dir, "run_fail.log")
            write(bad_log, "Space out in fl0out[]\n")
            @test_throws ArgumentError ICV.validate_i2elvis_run_log(
                bad_log; throw_on_error=true
            )

            # Run-directory generator checks nonstab token rule, type 5/6 parity, and type 25/26 aRo.
            run_rand = joinpath(dir, "i2_rand")
            ICV.generate_i2elvis_case_dir(
                run_rand; rung=:L2b, baseline=:Hot, Nx=101, nonstab=100
            )
            init_rand = read(joinpath(run_rand, "init.t3c"), String)
            mode_rand = read(joinpath(run_rand, "mode.t3c"), String)
            @test occursin("100-nonstab 0.5-dx 0.5-dy", init_rand)
            @test occursin("3.3000E+03", init_rand)
            @test occursin("6.00E-05", init_rand)
            @test occursin("2-densimod", mode_rand)
            @test occursin("0-ice_melting", mode_rand)

            run_det = joinpath(dir, "i2_det")
            ICV.generate_i2elvis_case_dir(
                run_det; rung=:L0, baseline=:Hot, Nx=101, nonstab=0
            )
            init_det = read(joinpath(run_det, "init.t3c"), String)
            mode_det = read(joinpath(run_det, "mode.t3c"), String)
            @test occursin("0-nonstab\n", init_det)
            @test !occursin("0.5-dx", init_det)
            @test occursin("0   1e+19 1e+19", init_det)
            @test occursin("1.00E+04", mode_det)
            @test occursin("dd_700.prn", mode_det)
        end
    end

    @testset "Live CI benchmark, 3-class discrimination guards, and CLI wiring" begin
        bench = ICV.evaluate_i2elvis_crosscode_benchmark()
        @test length(bench.metrics) == length(ICV.EXPECTED_METRIC_IDS)

        refs = ICV.expected_metric_references(; ref=bench.reference)
        for id in ICV.EXPECTED_METRIC_IDS
            lim = ICV.metric_limit(id)
            @test ICV.metric_passes(bench.metrics[id], refs[id], lim)
        end

        # Non-saturated L1 porous lid thickness (strictly inside (0.04, 0.30) on both geometries).
        @test 0.04 <= bench.metrics["disk_l1_shell_phi40_frac"] <= 0.30
        @test 0.04 <= bench.metrics["sphere_l1_shell_phi40_frac"] <= 0.30

        # Class 1 guard: swapping 3-D sphere result against 2-D cylindrical disk reference fails.
        lim_disk = ICV.metric_limit("disk_l0_t_centre_K")
        @test !ICV.metric_passes(
            bench.metrics["sphere_l0_t_centre_K"], refs["disk_l0_t_centre_K"], lim_disk
        )

        # Class 2 & Class 3 guards: execute real unmatched-heating and unpinned-air Erebus runs.
        lim_hr = ICV.metric_limit("matched_heating_rel_err")
        lim_air = ICV.metric_limit("sticky_air_temp_drift_K")
        mktempdir() do cdir
            p_unmatched = joinpath(cdir, "unmatched_ctrl.toml")
            ICV.write_erebus_case_toml(
                p_unmatched;
                rung=:L0,
                baseline=:Small,
                Nx=25,
                dt_yr=2000.0,
                n_steps=2,
                matched=false,
                spherical=false,
                R_p_override=ICV.CI_R_PLANET_M,
                t_form_override=ICV.CI_T_FORM_YR,
            )
            cfg_unmatched = Erebus.load_config(p_unmatched)
            pre_unmatched = ICV.preflight_erebus_marker_heating(cfg_unmatched)
            rate_ci = ICV.i2elvis_heating_rate_K_s(
                ICV.CI_T_FORM_YR; include_long_lived=false
            )
            err_unmatched = abs(pre_unmatched.rock_dTdt_K_s - rate_ci) / rate_ci
            @test isapprox(err_unmatched, 0.0892; atol=0.015)
            @test !ICV.metric_passes(err_unmatched, 0.0, lim_hr)

            p_unpinned = joinpath(cdir, "unpinned_ctrl.toml")
            ICV.write_erebus_case_toml(
                p_unpinned;
                rung=:L0,
                baseline=:Small,
                Nx=25,
                dt_yr=10_000.0,
                n_steps=15,
                matched=true,
                spherical=false,
                R_p_override=ICV.CI_R_PLANET_M,
                t_form_override=ICV.CI_T_FORM_YR,
                L_box_override=ICV.CI_L_BOX_M,
                surface_temperature="sticky_air",
            )
            txt_unpinned = replace(
                read(p_unpinned, String),
                "enabled = true" => "enabled = false",
                "surface_temperature = \"sticky_air\"" => "surface_temperature = \"insulated\"",
                "rhocpsolidm = [3.3e6, 3.3e6, 3.0e6]" => "rhocpsolidm = [3.3e6, 3.3e6, 1.0e3]",
            )
            write(p_unpinned, txt_unpinned)
            cfg_unpinned = Erebus.load_config(p_unpinned)
            st_unpinned = ICV._run_erebus_quiet(cfg_unpinned)
            s_unpinned = ICV.summarize_erebus_state(st_unpinned, cfg_unpinned)
            @test 20.0 <= s_unpinned.sticky_air_drift_K <= 800.0
            @test !ICV.metric_passes(s_unpinned.sticky_air_drift_K, 0.0, lim_air)
        end

        @test isfile(IC_RECORD)
        ok_repro, errs_repro = ICV.check_validation_reproducibility(bench, IC_RECORD)
        @test ok_repro
        @test isempty(errs_repro)
        @test run_i2elvis_crosscode_validation_check(IC_RECORD; bench=bench)
        @test run_validation_cli(["--check", IC_RECORD]; i2elvis_crosscode_bench=bench) == 0
        @test any(c -> c.id == "i2elvis_crosscode", VALIDATION_CASES)

        mktempdir() do dir
            tmp_ci = joinpath(dir, "ci_export.toml")
            commit_hex = "6f21449aa217c50758c3d8dc22e34126df875685"
            @test ICE.run_export_cli(
                [tmp_ci]; src_commit=commit_hex, bench=bench, check_clean_tree=false
            ) == 0
            @test ICE.run_export_cli(
                ["--bad-flag"]; src_commit=commit_hex, bench=bench, check_clean_tree=false
            ) == 2
            @test ICE.run_export_cli(
                [tmp_ci];
                src_commit=commit_hex,
                bench=bench,
                check_clean_tree=true,
                dirty_status=" M src/config.jl",
            ) == 1
        end
    end

    @testset "Static Habrok suite record validator and synthetic round-trip export" begin
        @test_throws ArgumentError ICV.metric_nx("unknown_metric_id")
        @test length(ICV.REQUIRED_ATTRIBUTED_DIFFERENCE_IDS) == 12
        @test "dshell_phi40_1d_l1_wet_nx101" in ICV.suite_metric_ids()
        @test "shell_shift_i2elvis_d6_l1_wet_nx101" in ICV.suite_metric_ids()
        @test "dshell_unsint_i2elvis_l1_wet_nx101" in ICV.suite_metric_ids()
        @test "t_shift_i2elvis_blanket_l1_small_nx101" in ICV.suite_metric_ids()
        @test "dt_peak_1d_l2a_hot05_nx101" in ICV.suite_metric_ids()
        @test "t_shift_i2elvis_stokes_l2a_hot05_nx101" in ICV.suite_metric_ids()
        @test "dt_peak_1d_l2a_wet_nx101" in ICV.suite_metric_ids()
        @test "t_shift_i2elvis_debye_l2a_wet_nx101" in ICV.suite_metric_ids()
        @test "dt_peak_i2elvis_l2c_hot_nx101" in ICV.suite_metric_ids()
        @test "t_shift_i2elvis_debye_l2c_wet_nx101" in ICV.suite_metric_ids()
        @test "dt_peak_i2elvis_l2c_small_nx101" in ICV.suite_metric_ids()
        @test "dshell_phi40_i2elvis_l2c_small_nx101" in ICV.suite_metric_ids()
        @test "dshell_unsint_i2elvis_l2c_small_nx101" in ICV.suite_metric_ids()
        @test isapprox(
            ICV.metric_limit("profile_rmse_i2elvis_l0_hot_nx201").atol, 20.0; atol=1.0e-12
        )
        @test isapprox(
            ICV.metric_limit("profile_rmse_i2elvis_l0_large_nx101").atol, 40.0; atol=1.0e-12
        )
        @test isapprox(
            ICV.metric_limit("profile_rmse_i2elvis_l0_hot_noheatdif").atol,
            50.0;
            atol=1.0e-12,
        )
        @test isapprox(
            ICV.metric_limit("dt_peak_i2elvis_l1_hot_nx101").atol, 30.0; atol=1.0e-12
        )
        @test isapprox(
            ICV.metric_limit("dshell_phi40_i2elvis_l1_hot_nx201").atol, 0.035; atol=1.0e-12
        )
        @test isapprox(
            ICV.metric_limit("dshell_phi40_i2elvis_l1_small_nx101").atol,
            0.075;
            atol=1.0e-12,
        )
        @test isapprox(
            ICV.metric_limit("df_max_i2elvis_l2a_hot_nx101").atol, 0.08; atol=1.0e-12
        )
        @test isapprox(
            ICV.metric_limit("dt_plat_i2elvis_l2b_hot05_nx101").atol, 45.0; atol=1.0e-12
        )
        mktempdir() do dir
            synth_dir = joinpath(dir, "suite_runs")
            ICV.write_synthetic_suite_dir(synth_dir)
            suite_rec = joinpath(dir, "i2elvis_crosscode_suite.toml")
            data = ICE.write_suite_record(
                synth_dir;
                record_path=suite_rec,
                src_commit="6f21449aa217c50758c3d8dc22e34126df875685",
            )
            @test isfile(suite_rec)
            @test length(get(data, "attributed_differences", Any[])) >= 12
            @test ICE.run_export_cli(
                ["--accept-physics-change", "--suite", synth_dir, suite_rec];
                check_clean_tree=false,
            ) == 2
            @test ICE.run_export_cli(
                ["--suite", synth_dir, suite_rec];
                src_commit="6f21449aa217c50758c3d8dc22e34126df875685",
                check_clean_tree=false,
            ) == 0

            ok_st, errs_st = ICV.check_suite_record_static(suite_rec; check_doc_sync=false)
            @test ok_st
            @test isempty(errs_st)

            # The metal conductivity of the written run configuration is part of the digest
            suite_cfg = ICV.expected_suite_summary()
            l3_toml = joinpath(dir, "l3_hot.toml")
            ICV.write_erebus_case_toml(l3_toml; rung=:L3, baseline=:Hot)
            @test isapprox(
                suite_cfg["k_metal_W_mK"],
                Erebus.load_config(l3_toml).coreformation.k_metal;
                rtol=1.0e-14,
            )
            @test isapprox(data["config"]["k_metal_W_mK"], 30.0; rtol=1.0e-14)
            other_metal = merge(suite_cfg, Dict{String,Any}("k_metal_W_mK" => 70.0))
            @test ICV.suite_config_sha256(suite_cfg) == data["metadata"]["config_sha256"]
            @test ICV.suite_config_sha256(other_metal) != ICV.suite_config_sha256()

            # The core of the 10 km body misses its limit: named with a reason, and only there
            small = "rcore_frac_erebus_l3_small_nx101"
            known = filter(m -> m["status"] == "KNOWN FAIL", data["metrics"])
            @test [m["id"] for m in known] == [small]
            @test occursin("percolat", only(known)["known_failure"])
            altered(id, changes) = begin
                raw = TOML.parsefile(suite_rec)
                m = only(filter(x -> x["id"] == id, raw["metrics"]))
                foreach(((k, v),) -> v === nothing ? delete!(m, k) : (m[k] = v), changes)
                path = joinpath(dir, "altered.toml")
                open(io -> TOML.print(io, raw), path, "w")
                ICV.check_suite_record_static(path; check_doc_sync=false)
            end
            ref_small = Float64(only(known)["reference"])
            for (id, changes, needle) in (
                (small, ["status" => "PASS"], "expected 'KNOWN FAIL'"),
                (small, ["value" => ref_small], "meets its limit again"),
                (small, ["known_failure" => nothing], "without its reason"),
                (small, ["known_failure" => "Another reason."], "without its reason"),
                (small, ["value" => NaN], "not the value that the reason"),
                (small, ["value" => -1.0], "not the value that the reason"),
                (small, ["value" => 0.99], "not the value that the reason"),
                (small, ["value" => -0.02], "not the value that the reason"),
                (small, ["value" => 0.02], "not the value that the reason"),
                (
                    "rcore_frac_erebus_l3_hot_nx101",
                    ["status" => "KNOWN FAIL", "value" => 0.0],
                    "expected 'PASS'",
                ),
            )
                ok_k, errs_k = altered(id, changes)
                @test !ok_k
                @test any(e -> occursin(needle, e), errs_k)
            end

            # A changed setting in the record no longer belongs to its digest
            raw_k = TOML.parsefile(suite_rec)
            raw_k["config"]["k_metal_W_mK"] = 70.0
            k_path = joinpath(dir, "other_metal.toml")
            open(io -> TOML.print(io, raw_k), k_path, "w")
            ok_m, errs_m = ICV.check_suite_record_static(k_path; check_doc_sync=false)
            @test !ok_m
            @test any(e -> occursin("[config]", e), errs_m)

            # Mutating config_sha256, deleting attributed_differences, or breaking ordering must fail.
            bad_sha_path = joinpath(dir, "bad_sha.toml")
            write(
                bad_sha_path,
                replace(
                    read(suite_rec, String), data["metadata"]["config_sha256"] => "0"^64
                ),
            )
            ok_sha, errs_sha = ICV.check_suite_record_static(
                bad_sha_path; check_doc_sync=false
            )
            @test !ok_sha
            @test !isempty(errs_sha)

            raw_no_attr = TOML.parsefile(suite_rec)
            pop!(raw_no_attr["attributed_differences"])
            no_d12_path = joinpath(dir, "no_d12.toml")
            open(no_d12_path, "w") do io
                TOML.print(io, raw_no_attr)
            end
            ok_attr, errs_attr = ICV.check_suite_record_static(
                no_d12_path; check_doc_sync=false
            )
            @test !ok_attr
            @test any(e -> occursin("D-1..D-12", e), errs_attr)

            raw_bad_diff = TOML.parsefile(suite_rec)
            raw_bad_diff["attributed_differences"][1]["difference"] += 5.0
            bad_diff_path = joinpath(dir, "bad_diff.toml")
            open(bad_diff_path, "w") do io
                TOML.print(io, raw_bad_diff)
            end
            ok_diff, errs_diff = ICV.check_suite_record_static(
                bad_diff_path; check_doc_sync=false
            )
            @test !ok_diff
            @test any(e -> occursin("difference", e), errs_diff)

            raw_bad_ord = TOML.parsefile(suite_rec)
            for m in raw_bad_ord["metrics"]
                if m["id"] == "profile_rmse_i2elvis_l0_hot_nx101"
                    m["value"] =
                        0.5 * Float64(
                            only(
                                x["value"] for x in raw_bad_ord["metrics"] if
                                x["id"] == "profile_rmse_i2elvis_l0_hot_nx201"
                            ),
                        )
                end
            end
            bad_ord_path = joinpath(dir, "bad_ord.toml")
            open(bad_ord_path, "w") do io
                TOML.print(io, raw_bad_ord)
            end
            ok_ord, errs_ord = ICV.check_suite_record_static(
                bad_ord_path; check_doc_sync=false
            )
            @test !ok_ord
            @test any(e -> occursin("monotonic convergence", e), errs_ord)
        end

        # Verify committed Habrok cross-code suite record, static CLI wiring, and SVG figure pairs.
        @test any(c -> c.id == "i2elvis_crosscode_suite", STATIC_VALIDATION_CASES)
        @test isfile(IC_SUITE_RECORD)
        ok_comm, errs_comm = ICV.check_suite_record_static(IC_SUITE_RECORD)
        @test ok_comm
        @test isempty(errs_comm)
        @test run_validation_cli(["--check", IC_SUITE_RECORD]) == 0

        comm_raw = TOML.parsefile(IC_SUITE_RECORD)
        comm_vals = Dict(
            String(m["id"]) => Float64(m["value"]) for m in comm_raw["metrics"]
        )
        @test length(comm_vals) == 60
        @test isapprox(comm_vals["profile_rmse_i2elvis_l0_hot_nx65"], 41.25; atol=0.05)
        @test isapprox(comm_vals["profile_rmse_i2elvis_l0_hot_nx101"], 29.33; atol=0.05)
        @test isapprox(comm_vals["profile_rmse_i2elvis_l0_hot_nx201"], 16.37; atol=0.05)
        @test isapprox(comm_vals["dshell_phi40_i2elvis_l1_hot_nx201"], 0.00024; atol=2.0e-5)
        @test isapprox(comm_vals["dt_plat_i2elvis_l2b_hot05_nx101"], 6.11; atol=0.05)
        d9_attr = only(
            a for
            a in comm_raw["attributed_differences"] if startswith(String(a["id"]), "D-9_")
        )
        @test isapprox(Float64(d9_attr["comparison_value"]), 0.6548; atol=5.0e-4)
        @test isapprox(Float64(d9_attr["difference"]), -0.5035; atol=5.0e-4)

        assets_dir = normpath(joinpath(@__DIR__, "..", "docs", "src", "assets"))
        for svg_name in (
            "validation_i2elvis_crosscode_profiles_light.svg",
            "validation_i2elvis_crosscode_profiles_dark.svg",
            "validation_i2elvis_crosscode_regimes_light.svg",
            "validation_i2elvis_crosscode_regimes_dark.svg",
        )
            svg_path = joinpath(assets_dir, svg_name)
            @test isfile(svg_path)
            @test occursin("<svg", read(svg_path, String))
        end
    end

    @testset "Suite runner workspace, history pruning, and figure script" begin
        runner_mod = Module(:CrossCodeRunnerTest)
        Core.eval(runner_mod, :(include(p) = Base.include($runner_mod, p)))
        Base.include(
            runner_mod,
            normpath(
                joinpath(@__DIR__, "..", "scripts", "run_validation_i2elvis_crosscode.jl")
            ),
        )
        @test Base.invokelatest(runner_mod.main, String[]) == 2
        @test Base.invokelatest(runner_mod.main, ["--unknown"]) == 2
        @test Base.invokelatest(runner_mod.main, ["--prepare", mktempdir(), "--bad"]) == 2
        @test Base.invokelatest(
            runner_mod.main, ["--run-case", mktempdir(), "l0_hot_nx101", "--bad"]
        ) == 2
        @test_throws ArgumentError Base.invokelatest(runner_mod.find_entry, "no_such_tag")

        r_test = [0.0, 1.0, 2.0]
        rmse_val = Base.invokelatest(
            runner_mod.profile_rmse_pair,
            r_test,
            [300.0, 400.0, 500.0],
            r_test,
            [300.0, 403.0, 504.0],
        )
        @test isapprox(rmse_val, sqrt(25.0 / 3.0); rtol=1.0e-12)

        mktempdir() do dir
            wdir = joinpath(dir, "work")
            @test Base.invokelatest(runner_mod.main, ["--prepare", wdir]) == 0
            info = Base.invokelatest(runner_mod.prepare_suite_workspace, wdir)
            @test info.cases_count == length(ICV.SUITE_CASES)
            @test isfile(info.slurm_path)
            @test occursin("erebus-i2elvis-crosscode", read(info.slurm_path, String))

            curves_dir = joinpath(dir, "curves1d")
            @test Base.invokelatest(runner_mod.main, ["--write-1d", curves_dir]) == 0
            @test isfile(joinpath(curves_dir, "eigenvalue_cooling_summary.csv"))
            @test isfile(joinpath(curves_dir, "curve_1d_geom_small.csv"))

            i2_sub = joinpath(dir, "i2_hist")
            mkpath(i2_sub)
            for (k, t_yr, tc) in
                ((0, 1.0e6, 290.0), (1, 1.1e6, 520.0), (2, 1.2e6, 740.0), (3, 1.3e6, 910.0))
                ICV.write_synthetic_i2elvis_prn(
                    joinpath(i2_sub, "dd_$(k).prn");
                    xnumx=11,
                    ynumy=11,
                    marknum=80,
                    timesum_yr=t_yr,
                    T_centre_K=tc,
                )
            end
            hist = Base.invokelatest(
                runner_mod.collect_i2elvis_history, i2_sub; prune_intermediate=true
            )
            @test length(hist.t_hist) == 3
            @test !isfile(joinpath(i2_sub, "dd_2.prn"))
            @test isfile(joinpath(i2_sub, "dd_1.prn"))
            @test isfile(joinpath(i2_sub, "dd_3.prn"))

            mini_case_dir = joinpath(wdir, "cases", "l0_small_nx101")
            mini_i2_dir = joinpath(mini_case_dir, "i2elvis")
            for (k, t_yr, tc) in
                ((0, 1.0e6, 290.0), (1, 1.002e6, 293.5), (2, 1.004e6, 297.0))
                ICV.write_synthetic_i2elvis_prn(
                    joinpath(mini_i2_dir, "dd_$(k).prn");
                    xnumx=17,
                    ynumy=17,
                    marknum=96,
                    r_planet_m=10_000.0,
                    timesum_yr=t_yr,
                    T_centre_K=tc,
                )
            end
            ICV.write_erebus_case_toml(
                joinpath(mini_case_dir, "erebus_matched.toml");
                rung=:L0,
                baseline=:Small,
                Nx=17,
                dt_yr=2000.0,
                n_steps=2,
                matched=true,
            )
            @test Base.invokelatest(
                runner_mod.main, ["--run-case", wdir, "l0_small_nx101"]
            ) == 0
            @test isfile(joinpath(wdir, "results", "result_l0_small_nx101.csv"))
            @test isfile(joinpath(wdir, "results", "profile_l0_small_nx101.csv"))
        end
    end
end
