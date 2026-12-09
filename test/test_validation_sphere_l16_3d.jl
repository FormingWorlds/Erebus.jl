using Erebus
using Test
using TOML

if !isdefined(@__MODULE__, :SphereL16ThreeDValidation)
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_sphere_l16_3d.jl"))
end
const S3V = SphereL16ThreeDValidation

if !isdefined(@__MODULE__, :SphereL16ThreeDExport)
    include(joinpath(@__DIR__, "..", "tools", "export_validation_sphere_l16_3d.jl"))
end
const S3E = SphereL16ThreeDExport

if !isdefined(@__MODULE__, :run_sphere_l16_3d_validation_check)
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
end

const S3_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "sphere_l16_3d.toml")
)
const S3_SUITE_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "sphere_l16_3d_suite.toml")
)

@testset "3-D Spherical Geometry and Lichtenberg et al. (2016a) Validation" begin
    @testset "Steady uniform-heating 2-D cylinder vs 3-D sphere parabola ratio" begin
        @test_throws DomainError S3V.verify_steady_heating_parabola(; R_p=0.0)
        @test_throws DomainError S3V.verify_steady_heating_parabola(; k_sil=-1.0)
        @test_throws DomainError S3V.verify_steady_heating_parabola(; H_vol=-1.0e-7)
        @test_throws DomainError S3V.verify_steady_heating_parabola(; Nr=4)

        # Degenerate zero-heating limit gives exact isothermal ambient profile.
        z_res = S3V.verify_steady_heating_parabola(;
            R_p=10_000.0, k_sil=3.0, H_vol=0.0, T_surf=290.0, Nr=64
        )
        @test isapprox(z_res.dT_cyl_centre_K, 0.0; atol=1.0e-12)
        @test isapprox(z_res.dT_sph_centre_K, 0.0; atol=1.0e-12)

        # Closed-form steady parabolic profiles: dT_2D(0) = H R^2 / (4 k), dT_3D(0) = H R^2 / (6 k).
        R_p = 10_000.0
        k_sil = 3.0
        H_vol = 1.8e-4
        res80 = S3V.verify_steady_heating_parabola(;
            R_p=R_p, k_sil=k_sil, H_vol=H_vol, T_surf=290.0, Nr=80
        )
        res = S3V.verify_steady_heating_parabola(;
            R_p=R_p, k_sil=k_sil, H_vol=H_vol, T_surf=290.0, Nr=160
        )
        dt_cyl_exact = H_vol * R_p^2 / (4.0 * k_sil)
        dt_sph_exact = H_vol * R_p^2 / (6.0 * k_sil)
        @test isapprox(res.dT_cyl_centre_K, dt_cyl_exact; rtol=1.0e-4)
        @test isapprox(res.dT_sph_centre_K, dt_sph_exact; rtol=1.0e-4)
        @test isapprox(
            (res.dT_cyl_centre_K - dt_cyl_exact) / dt_cyl_exact, 9.77e-6; atol=5.0e-8
        )
        @test isapprox(res.dT_cyl_centre_K - dt_cyl_exact, 0.0146; atol=1.0e-4)
        @test isapprox(res.dT_sph_centre_K - dt_sph_exact, 0.0098; atol=1.0e-4)
        @test isapprox(res.cyl_to_sph_ratio, 1.5; atol=1.0e-12)
        @test isapprox(res.cyl_rel_l2, 1.69e-5; atol=2.0e-7)
        @test isapprox(res.sph_rel_l2, 2.04e-5; atol=2.0e-7)
        @test isapprox(res80.cyl_rel_l2 / res.cyl_rel_l2, 4.0; atol=0.05)
        @test isapprox(res80.sph_rel_l2 / res.sph_rel_l2, 4.0; atol=0.05)
        @test res.cyl_rel_l2 <= 1.0e-4
        @test res.sph_rel_l2 <= 1.0e-4

        # 3-class discrimination guards: prefactor (1.0 or 2.0), sign/ordering, and scale.
        @test 0.45 <= abs(res.cyl_to_sph_ratio - 1.0) <= 0.55
        @test 0.45 <= abs(res.cyl_to_sph_ratio - 2.0) <= 0.55
        @test 900.0 <= res.dT_sph_centre_K < res.dT_cyl_centre_K <= 1600.0

        # Fundamental cylindrical Bessel vs spherical conductive decay eigenvalue ratio on 1-D PDE solver.
        j01 = 2.404825557695773
        eig = S3V.ICV.verify_conductive_cooling_eigenvalues()
        @test isapprox(pi^2 / j01^2, 1.7066; atol=1.0e-4)
        @test isapprox(eig.sph_to_cyl_rate_ratio, 1.7066; atol=5.0e-3)
        tau_diff_100km_myr =
            (100_000.0^2 / (pi^2 * (S3V.K_SIL_REF / S3V.RHOCP_SIL_REF))) /
            (1.0e6 * S3V.JULIAN_YEAR_S)
        @test 35.0 <= tau_diff_100km_myr <= 36.0
    end

    @testset "Melt-fraction class thresholds, TOML writer contracts, and 5.85e-5 preflight" begin
        @test_throws DomainError S3V.classify_melt_regime(-0.01)
        @test_throws DomainError S3V.classify_melt_regime(1.01)
        @test_throws DomainError S3V.classify_melt_regime(NaN)

        @test isapprox(S3V.classify_melt_regime(0.0), 0.0; atol=1.0e-12)
        @test isapprox(S3V.classify_melt_regime(1.0e-4), 0.0; atol=1.0e-12)
        @test isapprox(S3V.classify_melt_regime(0.18), 1.0; atol=1.0e-12)
        @test isapprox(S3V.classify_melt_regime(0.3999), 1.0; atol=1.0e-12)
        @test isapprox(S3V.classify_melt_regime(0.40), 2.0; atol=1.0e-12)
        @test isapprox(S3V.classify_melt_regime(1.0), 2.0; atol=1.0e-12)

        mktempdir() do dir
            bad_p = joinpath(dir, "bad.toml")
            @test_throws ArgumentError S3V.write_sphere_l16_toml(bad_p; R_p=0.0)
            @test_throws ArgumentError S3V.write_sphere_l16_toml(bad_p; Nx=11)
            @test_throws ArgumentError S3V.write_sphere_l16_toml(bad_p; dt_yr=-5.0)
            @test_throws ArgumentError S3V.write_sphere_l16_toml(
                bad_p; t_form_yr=2.0e6, t_end_yr=1.0e6
            )
            @test_throws ArgumentError S3V.write_sphere_l16_toml(bad_p; phi_init=-0.1)
            @test_throws ArgumentError S3V.write_sphere_l16_toml(bad_p; phi_init=0.90)
            @test_throws ArgumentError S3V.write_sphere_l16_toml(
                bad_p; surface_temperature="invalid"
            )
            @test_throws ArgumentError S3V.write_sphere_l16_toml(bad_p; L_box_factor=1.5)
            @test_throws ArgumentError S3V.metric_limit("unknown_metric")
            @test_throws ArgumentError S3V.metric_nx("unknown_metric")
            @test_throws ArgumentError S3E.metric_description("unknown_metric")
            @test !S3V.metric_passes(
                NaN, 0.0, S3V.metric_limit("preflight_l16_heating_rel_err")
            )
            # Zero porous shell fraction must FAIL the 0.025 tolerance against ~0.0398 reference.
            @test isapprox(
                S3V.metric_limit("shell_phi40_geom_small_l2c_sph_nx101").atol,
                0.025;
                atol=1.0e-12,
            )
            @test !S3V.metric_passes(
                0.0, 0.03983, S3V.metric_limit("shell_phi40_geom_small_l2c_sph_nx101")
            )

            # Large molten spheres (R_p >= 140 km) automatically widen L = 3.0 R_p with sticky_air.
            p140 = joinpath(dir, "l16_140.toml")
            S3V.write_sphere_l16_toml(
                p140; R_p=140_000.0, t_form_yr=0.5e6, t_end_yr=15.5e6, melting_active=true
            )
            cfg_140 = Erebus.load_config(p140)
            @test isapprox(cfg_140.grid.xsize, 3.0 * 140_000.0; rtol=1.0e-12)
            @test cfg_140.thermodynamics.surface_temperature === :sticky_air

            p585 = joinpath(dir, "l16_585.toml")
            S3V.write_sphere_l16_toml(
                p585;
                R_p=50_000.0,
                t_form_yr=1.0e6,
                t_end_yr=1.01e6,
                Nx=25,
                dt_yr=5_000.0,
                n_steps=2,
                spherical=true,
                ratio_al=5.85e-5,
                chondritic_heating=true,
                porosity_active=true,
                phi_init=0.30,
                melting_active=true,
                soft_turbulence=true,
            )
            cfg_585 = Erebus.load_config(p585)
            Erebus.validate_config(cfg_585)
            @test isapprox(cfg_585.thermodynamics.tmsolidphase, 1416.19; atol=1.0e-6)
            @test isapprox(cfg_585.melting.T_solidus[1], 1416.19; atol=1.0e-6)
            @test isapprox(cfg_585.materials.rhocpsolidm[1], 3.3e6; rtol=1.0e-12)
            @test isapprox(cfg_585.grid.xsize, 2.4 * 50_000.0; rtol=1.0e-12)

            # Config guard: spherical_flow = true with spherical_metric = false throws ArgumentError.
            bad_sf_txt = replace(
                read(p585, String), "spherical_metric = true" => "spherical_metric = false"
            )
            p_bad_sf = joinpath(dir, "bad_sf.toml")
            write(p_bad_sf, bad_sf_txt)
            @test_throws ArgumentError Erebus.load_config(p_bad_sf)

            # Class 2 discrimination guard: ratio_al = 5.25e-5 vs L16a 5.85e-5 shifts marker dT/dt by -10.26%.
            pre_585 = S3V.preflight_l16_heating(cfg_585)
            p525 = joinpath(dir, "l16_525.toml")
            S3V.write_sphere_l16_toml(
                p525;
                R_p=50_000.0,
                t_form_yr=1.0e6,
                t_end_yr=1.01e6,
                Nx=25,
                dt_yr=5_000.0,
                n_steps=2,
                spherical=true,
                ratio_al=5.25e-5,
                chondritic_heating=true,
                porosity_active=false,
                phi_init=0.0,
                melting_active=false,
                soft_turbulence=false,
            )
            pre_525 = S3V.preflight_l16_heating(Erebus.load_config(p525))
            rel_shift =
                (pre_525.rock_dTdt_K_s - pre_585.rock_dTdt_K_s) / pre_585.rock_dTdt_K_s
            @test isapprox(pre_585.rel_err_expected, 0.0; atol=2.0e-3)
            @test pre_585.air_hr_max <= 1.0e-20
            @test isapprox(rel_shift, -0.102564; atol=2.0e-3)
            @test !S3V.metric_passes(
                abs(rel_shift), 0.0, S3V.metric_limit("preflight_l16_heating_rel_err")
            )
            @test S3V.uses_final_epoch_target("geom_hot_l0_sph_nx101", 0)
            @test S3V.uses_final_epoch_target("l16_623_sph_nx101", 623)
            @test !S3V.uses_final_epoch_target("l16_624_sph_nx101", 624)
            ratio_cai = S3V._effective_1d_ratio_al(1.0, true, 0.0)
            @test isapprox(ratio_cai, 1.0898; atol=5.0e-4)
            @test isapprox((ratio_cai - 1.0) * 100.0, 8.98; atol=0.05)
        end
    end

    @testset "Live Nx = 33 3-D geometry & L16a benchmark, negative controls, and CLI check" begin
        bench = S3V.evaluate_sphere_l16_3d_benchmark()
        refs = S3V.expected_metric_references()
        @test Set(keys(bench.metrics)) == Set(S3V.EXPECTED_METRIC_IDS)
        for id in S3V.EXPECTED_METRIC_IDS
            @test S3V.metric_passes(bench.metrics[id], refs[id], S3V.metric_limit(id))
        end

        # Physical separation, central sintering, air stability, and non-saturation checks.
        @test 200.0 <= bench.metrics["geom_l0_disk_minus_sphere_tfinal_K"] <= 300.0
        @test isapprox(bench.metrics["l16_solid_fmax"], 0.0; atol=1.0e-6)
        @test 0.08 <= bench.metrics["l16_solid_shell_phi40_frac"] <= 0.28
        @test isapprox(bench.metrics["l16_solid_shell_phi40_frac"], 0.2122; atol=5.0e-4)
        @test isapprox(refs["l16_solid_shell_phi40_frac"], 0.2234; atol=5.0e-4)
        @test isapprox(
            refs["l16_solid_shell_phi40_frac"] -
            bench.metrics["l16_solid_shell_phi40_frac"],
            0.011;
            atol=1.0e-3,
        )
        @test bench.diagnostics.solid_phi_centre <= 0.05
        @test bench.diagnostics.max_air_drift_K <= 1.0
        @test 0.45 <= bench.metrics["l16_magma_fmax"] <= 0.90
        @test 1650.0 <= bench.metrics["l16_magma_tpeak_K"] <= 1850.0

        # Class 1 wrong-geometry control: 2-D pinned disk evaluated against 3-D spherical 1-D profile fails.
        @test 120.0 <= bench.diagnostics.disk_vs_3d_sphere_rmse_K <= 320.0
        @test !S3V.metric_passes(
            bench.diagnostics.disk_vs_3d_sphere_rmse_K,
            0.0,
            S3V.metric_limit("geom_l0_sphere_profile_rmse_K"),
        )

        # Class 3 executed negative control: disabling soft_turbulence overshoots T_peak by > 250 K.
        cfgs = S3V.make_ci_case_configs()
        cfg_no_st = Erebus.override_config(
            cfgs.magma_turb, Dict{String,Any}("melting.soft_turbulence" => false)
        )
        run_no_st = S3V.run_sphere_l16_case(cfg_no_st; Nr_ref=64)
        dt_overshoot = run_no_st.T_peak_K - bench.metrics["l16_magma_tpeak_K"]
        @test 250.0 <= dt_overshoot <= 450.0
        @test !S3V.metric_passes(
            run_no_st.T_peak_K,
            refs["l16_magma_tpeak_K"],
            S3V.metric_limit("l16_magma_tpeak_K"),
        )

        # Reproducibility check against committed record and check_validation CLI wiring.
        @test isfile(S3_RECORD)
        @test run_sphere_l16_3d_validation_check(S3_RECORD; bench=bench)
        @test run_validation_cli(["--check", S3_RECORD]; sphere_l16_3d_bench=bench) == 0
        @test any(c -> c.id == "sphere_l16_3d", VALIDATION_CASES)
        @test any(c -> c.id == "sphere_l16_3d_suite", STATIC_VALIDATION_CASES)

        # Live exporter round-trip and dirty-tree / regression-band / invalid-CLI guards.
        mktempdir() do dir
            out_rec = joinpath(dir, "ci_export.toml")
            rc = S3E.run_export_cli(
                [out_rec];
                bench=bench,
                src_commit=S3V.current_src_commit(),
                check_clean_tree=false,
                update_docs=false,
            )
            @test rc == 0
            ok_rep, errs_rep = S3V.check_validation_reproducibility(bench, out_rec)
            @test ok_rep
            @test isempty(errs_rep)
            @test_throws DomainError S3V.check_validation_reproducibility(bench, "")
            ok_miss, _ = S3V.check_validation_reproducibility(
                bench, joinpath(dir, "missing.toml")
            )
            @test !ok_miss

            # Regression-band refusal without --accept-physics-change, then acceptance with flag.
            drifted_metrics = copy(bench.metrics)
            drifted_metrics["geom_l0_sphere_tfinal_K"] += 10.0
            drifted_bench = merge(bench, (; metrics=drifted_metrics))
            @test S3E.run_export_cli(
                [out_rec];
                bench=drifted_bench,
                src_commit=S3V.current_src_commit(),
                check_clean_tree=false,
                update_docs=false,
            ) == 1
            @test S3E.run_export_cli(
                ["--accept-physics-change", out_rec];
                bench=drifted_bench,
                src_commit=S3V.current_src_commit(),
                check_clean_tree=false,
                update_docs=false,
            ) == 0
            @test S3E.run_export_cli(
                [out_rec];
                bench=bench,
                src_commit=S3V.current_src_commit(),
                check_clean_tree=true,
                dirty_status="M src/config.jl",
                update_docs=false,
            ) == 1
            @test_throws DomainError S3E.run_export_cli(
                [out_rec]; bench=bench, src_commit="bad_sha", check_clean_tree=false
            )
            @test S3E.run_export_cli(["--unknown-flag"]) == 2
        end
    end

    @testset "20-case suite exporter, static validator negative controls, and runner CLI" begin
        mktempdir() do dir
            syn_dir = joinpath(dir, "syn_results")
            S3V.write_synthetic_suite_dir(syn_dir)
            suite_rec = joinpath(dir, "sphere_l16_3d_suite.toml")
            rc = S3E.run_export_cli(
                ["--suite", syn_dir, suite_rec];
                src_commit=S3V.current_src_commit(),
                check_clean_tree=false,
                update_docs=false,
            )
            @test rc == 0
            ok_st, errs_st = S3V.check_suite_record_static(suite_rec; check_doc_sync=false)
            @test ok_st
            @test isempty(errs_st)

            # Negative control 1: break monotone 3-grid convergence on Small 10 km L0 sphere.
            raw_ord = TOML.parsefile(suite_rec)
            for m in raw_ord["metrics"]
                if m["id"] == "profile_rmse_1d_geom_small_l0_sph_nx101"
                    m["value"] =
                        0.5 * Float64(
                            only(
                                x["value"] for x in raw_ord["metrics"] if
                                x["id"] == "profile_rmse_1d_geom_small_l0_sph_nx161"
                            ),
                        )
                end
            end
            p_ord = joinpath(dir, "bad_ord.toml")
            open(p_ord, "w") do io
                TOML.print(io, raw_ord)
            end
            ok_ord, errs_ord = S3V.check_suite_record_static(p_ord; check_doc_sync=false)
            @test !ok_ord
            @test any(e -> occursin("monotonic convergence", e), errs_ord)

            # Negative control 2: break G3D-1..G3D-6 attributed-difference count and arithmetic.
            raw_no_ad = TOML.parsefile(suite_rec)
            pop!(raw_no_ad["attributed_differences"])
            p_no_ad = joinpath(dir, "no_ad.toml")
            open(p_no_ad, "w") do io
                TOML.print(io, raw_no_ad)
            end
            ok_ad, errs_ad = S3V.check_suite_record_static(p_no_ad; check_doc_sync=false)
            @test !ok_ad
            @test any(e -> occursin("G3D-1", e) && occursin("G3D-6", e), errs_ad)

            # Negative control 2b: tamper case_summaries F_max_erebus without updating melt_class metric.
            raw_bad_cs = TOML.parsefile(suite_rec)
            for cs in raw_bad_cs["case_summaries"]
                if cs["tag"] == "l16_618_sph_nx101"
                    cs["F_max_erebus"] = 0.65
                end
            end
            p_bad_cs = joinpath(dir, "bad_cs.toml")
            open(p_bad_cs, "w") do io
                TOML.print(io, raw_bad_cs)
            end
            ok_bcs, errs_bcs = S3V.check_suite_record_static(p_bad_cs; check_doc_sync=false)
            @test !ok_bcs
            @test any(e -> occursin("melt_class_l16_618_sph_nx101", e), errs_bcs)

            raw_bad_diff = TOML.parsefile(suite_rec)
            raw_bad_diff["attributed_differences"][1]["difference"] += 10.0
            p_bad_diff = joinpath(dir, "bad_diff.toml")
            open(p_bad_diff, "w") do io
                TOML.print(io, raw_bad_diff)
            end
            ok_bd, errs_bd = S3V.check_suite_record_static(p_bad_diff; check_doc_sync=false)
            @test !ok_bd
            @test any(e -> occursin("difference", e), errs_bd)

            # Negative control 3: break G3D-6 sub-kilometer skin bound (>= 0.5 * L16_DX3D_M).
            raw_bad_g6 = TOML.parsefile(suite_rec)
            for a in raw_bad_g6["attributed_differences"]
                if startswith(String(a["id"]), "G3D-6")
                    a["primary_value"] = 1500.0
                    a["difference"] = 1500.0 - Float64(a["comparison_value"])
                end
            end
            p_bad_g6 = joinpath(dir, "bad_g6.toml")
            open(p_bad_g6, "w") do io
                TOML.print(io, raw_bad_g6)
            end
            ok_g6, errs_g6 = S3V.check_suite_record_static(p_bad_g6; check_doc_sync=false)
            @test !ok_g6
            @test any(e -> occursin("G3D-6", e), errs_g6)

            # Negative control 4: zero porous shell fraction on 10 km L2c fails static check.
            raw_zero_sh = TOML.parsefile(suite_rec)
            for m in raw_zero_sh["metrics"]
                if m["id"] == "shell_phi40_geom_small_l2c_sph_nx101"
                    m["value"] = 0.0
                end
            end
            p_zero_sh = joinpath(dir, "zero_sh.toml")
            open(p_zero_sh, "w") do io
                TOML.print(io, raw_zero_sh)
            end
            ok_zsh, _ = S3V.check_suite_record_static(p_zero_sh; check_doc_sync=false)
            @test !ok_zsh

            @test S3E.run_export_cli(
                ["--accept-physics-change", "--suite", syn_dir, suite_rec];
                check_clean_tree=false,
            ) == 2
            @test_throws ArgumentError S3E.read_suite_results(joinpath(dir, "no_such_dir"))
            @test_throws DomainError S3V.check_suite_record_static("")

            # Runner CLI unit tests (--smoke mode across --prepare, --run-case, --write-1d).
            runner_mod = Module(:SphereL16RunnerTest)
            Core.eval(runner_mod, :(include(x) = Base.include($runner_mod, x)))
            Base.include(
                runner_mod,
                joinpath(@__DIR__, "..", "scripts", "run_validation_sphere_l16_3d.jl"),
            )
            run_fn = Base.invokelatest(getfield, runner_mod, :run_cli)
            @test Base.invokelatest(run_fn, String[]) == 2
            @test Base.invokelatest(run_fn, ["--smoke"]) == 2
            @test Base.invokelatest(run_fn, ["--bad-flag"]) == 2
            work_dir = joinpath(dir, "runner_work")
            repo_root = normpath(joinpath(@__DIR__, ".."))
            @test Base.invokelatest(
                run_fn, ["--prepare", work_dir, "--erebus-root", repo_root, "--smoke"]
            ) == 0
            @test isfile(joinpath(work_dir, "submit_habrok_sphere_l16_3d.slurm"))
            @test Base.invokelatest(
                run_fn, ["--run-case", work_dir, "bad_tag", "--smoke"]
            ) == 1
            @test Base.invokelatest(
                run_fn, ["--run-case", work_dir, "geom_small_l0_sph_nx65", "--smoke"]
            ) == 0
            smoke_csv = joinpath(work_dir, "results", "result_geom_small_l0_sph_nx65.csv")
            @test isfile(smoke_csv)
            # Smoke CSV records Nx = 19 and 3 steps, so copying it into syn_dir is rejected by read_suite_results.
            cp(
                smoke_csv,
                joinpath(syn_dir, "result_geom_small_l0_sph_nx65.csv");
                force=true,
            )
            @test_throws ArgumentError S3E.read_suite_results(syn_dir)
            @test Base.invokelatest(
                run_fn, ["--write-1d", joinpath(work_dir, "results"), "--smoke"]
            ) == 0
            @test isfile(joinpath(work_dir, "results", "ref1d_summary.csv"))
        end

        # Verify committed Habrok 20-case suite record, pinned numbers, CLI check, and 4 SVGs.
        @test isfile(S3_SUITE_RECORD)
        ok_comm, errs_comm = S3V.check_suite_record_static(S3_SUITE_RECORD)
        @test ok_comm
        @test isempty(errs_comm)
        @test run_validation_cli(["--check", S3_SUITE_RECORD]) == 0

        suite_raw = TOML.parsefile(S3_SUITE_RECORD)
        m_by_id = Dict(String(m["id"]) => Float64(m["value"]) for m in suite_raw["metrics"])
        @test isapprox(m_by_id["profile_rmse_1d_geom_small_l0_sph_nx65"], 1.98; atol=0.02)
        @test isapprox(m_by_id["profile_rmse_1d_geom_small_l0_sph_nx101"], 0.77; atol=0.02)
        @test isapprox(m_by_id["profile_rmse_1d_geom_small_l0_sph_nx161"], 0.46; atol=0.02)
        @test isapprox(m_by_id["profile_rmse_1d_geom_small_l0_disk_nx101"], 1.50; atol=0.02)
        @test isapprox(
            m_by_id["dt_geom_shift_1d_geom_small_l2c_sph_nx101"], 70.32; atol=0.05
        )
        @test isapprox(m_by_id["dt_target_1d_l16_623_sph_nx101"], 2.32; atol=0.05)

        cs_by_tag = Dict(String(c["tag"]) => c for c in suite_raw["case_summaries"])
        ad_by_id = Dict(String(a["id"]) => a for a in suite_raw["attributed_differences"])
        g1 = ad_by_id["G3D-1_small_10km_disk_over_sphere_peak_excess"]
        @test isapprox(Float64(g1["primary_value"]), 1029.90; atol=0.05)
        @test isapprox(Float64(g1["comparison_value"]), 888.69; atol=0.05)
        @test isapprox(Float64(g1["difference"]), 141.20; atol=0.05)

        g2 = ad_by_id["G3D-2_small_10km_l2c_melt_suppression_in_3d"]
        @test isapprox(Float64(g2["primary_value"]), 0.0573; atol=2.0e-4)
        @test isapprox(Float64(g2["comparison_value"]), 0.0000; atol=1.0e-6)
        @test isapprox(Float64(g2["difference"]), 0.0573; atol=2.0e-4)
        @test isapprox(
            Float64(cs_by_tag["geom_small_l2c_disk_nx101"]["F_max_1d"]), 0.2248; atol=5.0e-4
        )
        @test isapprox(
            Float64(cs_by_tag["geom_small_l2c_sph_nx101"]["F_max_1d"]), 0.0796; atol=5.0e-4
        )
        @test isapprox(
            Float64(cs_by_tag["geom_small_l2c_disk_nx101"]["T_peak_1d_K"]) -
            Float64(cs_by_tag["geom_small_l2c_sph_nx101"]["T_peak_1d_K"]),
            80.85;
            atol=0.05,
        )

        g3 = ad_by_id["G3D-3_hot_50km_15myr_eigenmode_cooling_separation"]
        @test isapprox(Float64(g3["primary_value"]), 1533.26; atol=0.05)
        @test isapprox(Float64(g3["comparison_value"]), 1139.30; atol=0.05)
        @test isapprox(Float64(g3["difference"]), 393.96; atol=0.05)
        @test 100.0 <= Float64(g1["difference"]) <= 200.0
        @test 300.0 <= Float64(g3["difference"]) <= 500.0

        g4 = ad_by_id["G3D-4_model623_9p55myr_soft_turb_vs_fig11_stokes_plumes"]
        @test isapprox(Float64(g4["primary_value"]), 1676.91; atol=0.05)
        @test isapprox(Float64(g4["comparison_value"]), 1579.0; atol=0.05)
        @test isapprox(Float64(g4["difference"]), 97.91; atol=0.05)
        @test 60.0 <= Float64(g4["difference"]) <= 140.0
        @test isapprox(
            Float64(cs_by_tag["l16_623_sph_nx101"]["T_final_1d_K"]), 1679.23; atol=0.05
        )
        @test isapprox(
            Float64(cs_by_tag["l16_626_sph_nx101"]["T_peak_1d_K"]), 1780.0; atol=0.5
        )
        @test isapprox(
            Float64(cs_by_tag["l16_623_sph_nx101"]["T_peak_1d_K"]), 2159.0; atol=0.5
        )

        g5 = ad_by_id["G3D-5_model624_solidus_straddle_chondritic_vs_silicate_norm"]
        @test isapprox(Float64(g5["primary_value"]), 1440.12; atol=0.05)
        @test isapprox(Float64(g5["comparison_value"]), 1362.52; atol=0.05)
        @test isapprox(Float64(g5["difference"]), 77.60; atol=0.05)
        @test isapprox(
            Float64(cs_by_tag["l16_307_disk_nx101"]["T_peak_erebus_K"]), 1440.13; atol=0.05
        )

        g6 = ad_by_id["G3D-6_model627_subkilometer_skin_vs_l16_261cubed_cell"]
        @test isapprox(Float64(g6["primary_value"]), 894.15; atol=0.05)
        @test isapprox(Float64(g6["comparison_value"]), 1923.08; atol=0.05)
        @test isapprox(Float64(g6["difference"]), -1028.92; atol=0.05)

        # Direct recorded Erebus 3-D Model 617 melt fraction and Model 627 1-D radial skin refinement.
        @test isapprox(
            Float64(cs_by_tag["l16_617_sph_nx101"]["F_max_erebus"]), 0.4954; atol=5.0e-4
        )
        e627 = only(filter(e -> e[1] == "l16_627_sph_nx101", S3V.SUITE_CASES))
        @test isapprox(
            S3V.solve_suite_entry_1d(e627; Nr=400).d_shell_phi10_m, 513.23; atol=0.1
        )
        @test isapprox(
            S3V.solve_suite_entry_1d(e627; Nr=800).d_shell_phi10_m, 265.62; atol=0.1
        )

        assets_dir = normpath(joinpath(@__DIR__, "..", "docs", "src", "assets"))
        for svg_name in (
            "validation_sphere_l16_3d_geometry_light.svg",
            "validation_sphere_l16_3d_geometry_dark.svg",
            "validation_sphere_l16_3d_regimes_light.svg",
            "validation_sphere_l16_3d_regimes_dark.svg",
        )
            p_svg = joinpath(assets_dir, svg_name)
            @test isfile(p_svg)
            @test 4_000 <= filesize(p_svg) <= 20_000_000
        end
    end
end
