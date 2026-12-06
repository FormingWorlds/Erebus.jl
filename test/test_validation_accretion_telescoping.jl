using Erebus
using Test
using TOML

if !isdefined(@__MODULE__, :AccretionTelescopingValidation)
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_accretion_telescoping.jl"))
end
const ATV = AccretionTelescopingValidation

if !isdefined(@__MODULE__, :AccretionTelescopingExport)
    include(joinpath(@__DIR__, "..", "tools", "export_validation_accretion_telescoping.jl"))
end
if !isdefined(@__MODULE__, :run_accretion_telescoping_validation_check)
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
end

const AT_RECORD = joinpath(
    @__DIR__, "..", "benchmarks", "records", "accretion_telescoping.toml"
)
const AT_SUITE_RECORD = joinpath(
    @__DIR__, "..", "benchmarks", "records", "accretion_telescoping_suite.toml"
)

@testset "Accretion, Telescoping, Impact Burial, and Cold Lid Validation" begin
    bench_cache = Ref{Any}(nothing)

    @testset "Case 1: 0-D closed-form accretion laws, impact burial, and telescoping invariants" begin
        # Strict input domain contracts on standalone 0-D and 1-D reference routines
        @test_throws DomainError ATV.shell_radius_increment_1d(0.0, 1.0e15, 2500.0)
        @test_throws DomainError ATV.shell_radius_increment_1d(1.0e4, -1.0, 2500.0)
        @test_throws DomainError ATV.shell_radius_increment_1d(1.0e4, 1.0e15, 0.0)
        @test_throws DomainError ATV.safronov_radius_exact_1d(
            0.0, 1.0e12, 100.0, 1.0e-7, 2500.0, 100.0
        )
        @test_throws DomainError ATV.safronov_radius_exact_1d(
            1.0e4, -1.0, 100.0, 1.0e-7, 2500.0, 100.0
        )
        @test_throws DomainError ATV.impact_burial_temperature_1d(
            -1.0, 70.0, 0.4, 1200.0, 2500.0
        )
        @test_throws DomainError ATV.impact_burial_temperature_1d(
            1.0e4, 70.0, -0.1, 1200.0, 2500.0
        )
        @test_throws DomainError ATV.ktotal_bruggeman_1d(0.0, 2.0, 0.35)
        @test_throws DomainError ATV.ktotal_bruggeman_1d(3.0, 2.0, 1.2)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; R_init=0.0)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(;
            R_init=20_000.0, R_final=15_000.0
        )
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; Nr_final=3)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; dt_yr=0.0)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; phi_acc=1.0)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; t_duration_myr=-0.1)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; t_start_myr=NaN)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; Sigma_pl=0.0)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; v_disp_ms=0.0)
        @test_throws DomainError ATV.solve_accreting_planetesimal_1d(; Omega_K=0.0)

        zd = ATV.evaluate_zero_d_accretion_benchmarks()

        # Cancellation-free spherical shell mapping against 256-bit BigFloat across 10^-10 <= dM/M <= 10^3
        @test 0.0 <= zd.shell_bigfloat_max_rel_err <= 1.0e-13
        @test 0.0 <= zd.shell_erebus_max_rel_err <= 1.0e-13

        # Exact closed-form kinematic trajectories (:constant_rate, :linear_radius, :exponential)
        @test 0.0 <= zd.constant_rate_mass_rel_err <= 1.0e-13
        @test 0.0 <= zd.linear_radius_rel_err <= 1.0e-13
        @test 0.0 <= zd.linear_radius_mass_rel_err <= 1.0e-13
        @test 0.0 <= zd.exponential_mass_rel_err <= 1.0e-13
        @test isapprox(zd.yearlength_ratio, 3.0e7 / 31_557_600.0; rtol=1.0e-12)

        # Exact closed-form Safronov tan(...) trajectory across weak, intermediate, and runaway focusing
        @test 0.0 <= zd.safronov_weak_rel_err <= 2.5e-4
        @test 0.0 <= zd.safronov_mid_rel_err <= 5.0e-4
        @test 0.0 <= zd.safronov_runaway_rel_err <= 1.5e-3
        @test zd.safronov_runaway_R_end > 2.5 * zd.safronov_weak_R_end

        # Bondi-Hill transition, Visser-Ormel onset, Lambrechts isolation, and C^1 smoothstep multistage
        @test 0.0 <= zd.bondi_hill_ratio_err <= 1.0e-12
        @test 0.0 <= zd.onset_mass_rel_err <= 1.0e-12
        @test 0.0 <= zd.isolation_mass_rel_err <= 1.0e-12
        @test 0.0 <= zd.multistage_c1_jump_rel <= 2.5e-5
        @test 0.0 <= zd.dispersal_shutoff_rate <= 1.0e-30

        # Adiabatic impact-burial profile and 1-level / 2-level domain-telescoping invariants
        @test 0.0 <= zd.impact_profile_rel_err <= 1.0e-13
        @test isapprox(zd.tel1_dx_ratio, 1.0; rtol=1.0e-14)
        @test isapprox(zd.tel2_dx_ratio, 1.0; rtol=1.0e-14)
        @test 0.0 <= zd.tel2_marker_radius_err_m <= 1.0e-9
        @test zd.tel2_rock_count_diff == 0
        @test 0.0 <= zd.tel2_thermal_drift <= 1.0e-13
        @test 0.0 <= zd.tel2_h2o_drift <= 1.0e-13
        @test 0.0 <= zd.tel2_element_max_drift <= 1.0e-13
        @test 0.0 <= zd.tel2_sticky_air_T_err_K <= 1.0e-12
    end

    @testset "Case 2: 1-D growing-sphere solver and live Nx = 33 -> 65 cold-lid benchmark" begin
        @test isempty(ATV.reference_literal_mismatches())

        # Standalone 1-D growing-sphere spatial and temporal convergence + exact mass/energy closure
        r90 = ATV.solve_accreting_planetesimal_1d(; Nr_final=90)
        r180 = ATV.solve_accreting_planetesimal_1d(; Nr_final=180)
        r360 = ATV.solve_accreting_planetesimal_1d(; Nr_final=360)
        r_dt_half = ATV.solve_accreting_planetesimal_1d(;
            Nr_final=180, dt_yr=ATV.DT_HALF_YR_CASE, n_steps=2 * ATV.N_STEPS_CASE
        )

        @test abs(r180.T_centre_final - r360.T_centre_final) <
            abs(r90.T_centre_final - r360.T_centre_final)
        @test abs(r180.cold_lid_m - r360.cold_lid_m) <=
            abs(r90.cold_lid_m - r360.cold_lid_m) + 25.0
        @test isapprox(r_dt_half.T_centre_final, r180.T_centre_final; atol=4.5)
        @test isapprox(r_dt_half.cold_lid_m, r180.cold_lid_m; atol=600.0)
        @test 0.0 <= r360.enthalpy_residual <= ATV.ENTHALPY_RESIDUAL_1D_LIMIT
        @test 0.0 <= r360.silicate_mass_drift <= 1.0e-12
        @test 0.0 <= r360.water_mass_drift <= 1.0e-12
        @test 5_500.0 <= r360.cold_lid_m <= 14_000.0
        @test 12_000.0 <= r360.r_dry_m < r360.r_hyd_m < ATV.R_FINAL_CASE

        # Live Nx = 33 -> 65 telescoped 2-D CI benchmark and record check
        bench = ATV.evaluate_accretion_telescoping_benchmark()
        bench_cache[] = bench
        ok_rep, errs_rep = ATV.check_validation_reproducibility(bench, AT_RECORD)
        @test ok_rep
        @test isempty(errs_rep)
        @test run_accretion_telescoping_validation_check(AT_RECORD; bench=bench)
        @test run_validation_cli(
            ["--check", AT_RECORD]; accretion_telescoping_bench=bench
        ) == 0
        @test any(c -> c.id == "accretion_telescoping", VALIDATION_CASES)
        @test any(c -> c.id == "accretion_telescoping_suite", STATIC_VALIDATION_CASES)

        r65 = bench.runs[:nx65]
        @test r65.telescope_level == 1
        @test r65.Nx_final == 65
        @test isapprox(r65.rplanet_final, ATV.R_FINAL_CASE; rtol=1.0e-12)
        @test isapprox(
            r65.M_planet_final, ATV.planet_mass_exact(ATV.R_FINAL_CASE); rtol=1.0e-12
        )
        @test abs(r65.r_marker_outer - ATV.R_FINAL_CASE) <= 0.75 * r65.dx
        @test r65.cold_lid_m > 4.0 * r65.dx
        @test 10_000.0 <= r65.r_dry_m < r65.r_hyd_m < ATV.R_FINAL_CASE
        @test 0.0 <= r65.accretion_mass_rel_err <= ATV.ACCRETION_MASS_REL_LIMIT
        @test 0.0 <= r65.accretion_enthalpy_residual <= ATV.ACCRETION_ENTHALPY_LIMIT
        @test 0.0 <= r65.post_acc_silicate_drift <= ATV.POST_ACC_SILICATE_DRIFT_LIMIT
        @test 0.0 <= r65.post_acc_water_drift <= ATV.POST_ACC_WATER_DRIFT_LIMIT
        @test 0.0 <= r65.energy_lse_residual <= ATV.ENERGY_RESIDUAL_LIMIT
        @test r65.post_acc_resync_passes == 0

        empty_bench = (; runs=Dict{Symbol,Any}(), metrics=Dict{String,Float64}())
        @test !first(ATV.check_validation_reproducibility(empty_bench, AT_RECORD))
    end

    @testset "Case 3: Midpoint DTmax JLD2 restart, impact burial, coupled 5-element closure, and controls" begin
        # 1. Midpoint post-telescope + DTmax-active JLD2 checkpoint-restart parity
        rst = ATV.evaluate_checkpoint_restart_parity()
        @test 1 <= rst.telescope_level_mid <= 4
        @test 1 <= rst.dt_cuts_before_ckpt <= 500
        @test 0.0 <= rst.rplanet_rel_diff <= 1.0e-13
        @test 0.0 <= rst.mass_rel_diff <= 1.0e-13
        @test 0.0 <= rst.T_max_abs_diff_K <= 1.0e-11
        @test 0.0 <= rst.xw_max_abs_diff <= 1.0e-13
        @test 0.0 <= rst.dt_rel_diff <= 1.0e-13
        @test rst.tampered_flag_diverges

        # 2. Rapid dry embryo impact-heating burial profile (Sramek et al. 2012)
        imp = ATV.evaluate_embryo_impact_burial()
        @test imp.telescope_level == 1
        @test 0.0 <= imp.shell_profile_rel_l2 <= 0.035
        @test 0.0 <= imp.shell_dT_rel_l2 <= 0.10
        @test 0.0 <= imp.deposited_enthalpy_rel_err <= 0.10
        @test imp.T_outer_shell_K > imp.T_seed_mean_K + 20.0
        @test isapprox(imp.no_impact_max_dT_K, 0.0; atol=1.0e-6)

        # 3. Coupled differentiating + degassing + escaping accreting planetesimal (Fe, H, C, N, S)
        cpl = ATV.evaluate_coupled_volatile_accretion()
        @test cpl.telescope_level == 1
        @test 8_000.0 <= cpl.r_core_m <= 28_000.0
        @test 0.0 <= cpl.accretion_mass_rel_err <= 0.035
        @test 0.0 <= cpl.post_acc_Fe_drift <= 5.0e-6
        @test 0.0 <= cpl.post_acc_H_drift <= 5.0e-6
        @test 0.0 <= cpl.post_acc_C_drift <= 5.0e-6
        @test 0.0 <= cpl.post_acc_N_drift <= 5.0e-6
        @test 0.0 <= cpl.post_acc_S_drift <= 5.0e-6

        # 4. Wrong-setting and regression discrimination controls
        ctrls = ATV.evaluate_accretion_controls()
        @test ctrls.protracted_cold_lid_frac > ctrls.instant_cold_lid_frac + 0.12
        @test ctrls.protracted_Tc_max_K < ctrls.instant_Tc_max_K - 25.0
        @test 2_000.0 <=
            abs(ctrls.safronov_R_mid_m - ctrls.linear_R_mid_m) <=
            ATV.R_FINAL_CASE
        @test isapprox(ctrls.dry_control_XW_max, 0.0; atol=1.0e-14)
        @test 0.90 <= ctrls.hydrous_control_XW_max <= 1.0
        @test 8_000.0 <= ctrls.hydrous_control_r_dry_m <= ATV.R_FINAL_CASE
        @test isapprox(ctrls.target_clamp_mass_ratio, 1.0; rtol=1.0e-12)
        @test ctrls.two_level_telescope_final == 2
        @test ctrls.omitted_rplanet_toml_valid
    end

    @testset "Case 4: Static suite record, Kimura 2026 #051 comparison, exporter CLI, and asset catalog" begin
        # Static multi-case suite record (pinned fast check + live 1-D reference check)
        ok_fast, errs_fast = ATV.check_suite_record_static(AT_SUITE_RECORD)
        @test ok_fast
        @test isempty(errs_fast)
        sref = ATV.expected_suite_references()
        ok_suite, errs_suite = ATV.check_suite_record_static(AT_SUITE_RECORD; refs=sref)
        @test ok_suite
        @test isempty(errs_suite)
        @test run_validation_cli(["--check", AT_SUITE_RECORD]) == 0

        for id in ATV.suite_metric_ids()
            @test isapprox(
                ATV.suite_reference_value(id), sref[id]; rtol=1.0e-10, atol=1.0e-12
            )
        end

        # Kimura et al. (2026) Case #051 Stage-1 central onset and outer frozen shell comparison
        kim = ATV.evaluate_kimura_051_comparison()
        @test 0.0 <= kim.centre_1p2myr_abs_err_K <= 15.0
        @test 0.0 <= kim.profile_1p4myr_outer_rmse_K <= 8.0
        @test 15.0 <= kim.const_70K_outer_rmse_K <= 30.0
        @test kim.profile_1p4myr_outer_rmse_K < 0.5 * kim.const_70K_outer_rmse_K
        @test isapprox(kim.t_ice_melt_onset_myr, kim.kimura_t_ice_onset_myr; atol=0.05)
        @test 0.01 <= kim.cold_lid_fraction <= 0.12

        # Exporter CLI round-trip, regression-band guard, suite export, and error contracts
        raw_rec = TOML.parsefile(AT_RECORD)
        commit = String(raw_rec["metadata"]["src_commit"])
        bench_c4 = if bench_cache[] === nothing
            ATV.evaluate_accretion_telescoping_benchmark()
        else
            bench_cache[]
        end
        mktempdir() do dir
            out_rec = joinpath(dir, "exported_at.toml")
            @test AccretionTelescopingExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bench_c4, check_clean_tree=false
            ) == 0
            @test first(ATV.check_validation_reproducibility(bench_c4, out_rec))

            moved = copy(bench_c4.metrics)
            moved["centre_t_max_nx65"] += 25.0
            moved_bench = (;
                runs=bench_c4.runs, metrics=moved, reference=bench_c4.reference
            )
            @test AccretionTelescopingExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=moved_bench, check_clean_tree=false
            ) == 1
            @test AccretionTelescopingExport.run_export_cli(
                ["--accept-physics-change", out_rec];
                src_commit=commit,
                bench=moved_bench,
                check_clean_tree=false,
            ) == 0

            # Failing tolerance refused even with --accept-physics-change
            bad_m = copy(bench_c4.metrics)
            bad_m["post_acc_water_drift_nx65"] = 0.5
            @test AccretionTelescopingExport.run_export_cli(
                ["--accept-physics-change", out_rec];
                src_commit=commit,
                bench=(; runs=bench_c4.runs, metrics=bad_m, reference=bench_c4.reference),
                check_clean_tree=false,
            ) == 1

            # Synthetic suite directory export round-trip + error paths
            sdir = joinpath(dir, "suite_in")
            ATV.write_synthetic_suite_dir_from_record(AT_SUITE_RECORD, sdir)
            out_suite = joinpath(dir, "exported_suite.toml")
            @test AccretionTelescopingExport.run_export_cli(
                ["--suite", sdir, out_suite]; src_commit=commit, check_clean_tree=false
            ) == 0
            @test first(ATV.check_suite_record_static(out_suite; check_doc_sync=false))

            sdir_drift = joinpath(dir, "suite_drift")
            cp(sdir, sdir_drift)
            cols_g = split(
                strip(read(joinpath(sdir_drift, "result_grid_nx65.csv"), String)), ","
            )
            cols_g[end - 1] = "0.5"
            write(joinpath(sdir_drift, "result_grid_nx65.csv"), join(cols_g, ",") * "\n")
            @test_throws ArgumentError AccretionTelescopingExport.read_suite_results(
                sdir_drift
            )

            sdir_bad = joinpath(dir, "suite_bad")
            cp(sdir, sdir_bad)
            write(joinpath(sdir_bad, "header.csv"), "wrong,header\n")
            @test_throws ArgumentError AccretionTelescopingExport.read_suite_results(
                sdir_bad
            )
            rm(joinpath(sdir_bad, "header.csv"))
            @test_throws ArgumentError AccretionTelescopingExport.read_suite_results(
                sdir_bad
            )

            @test AccretionTelescopingExport.run_export_cli(
                [out_rec];
                src_commit=commit,
                bench=bench_c4,
                check_clean_tree=true,
                dirty_status=" M src/accretion.jl",
            ) == 1
            @test AccretionTelescopingExport.run_export_cli(["--bad-flag"]) == 2
            @test AccretionTelescopingExport.run_export_cli([
                "--accept-physics-change", "--suite", dir, out_rec
            ]) == 2
            @test_throws DomainError AccretionTelescopingExport.write_accretion_telescoping_record(
                ""; src_commit=commit, bench=bench_c4
            )
            @test_throws DomainError AccretionTelescopingExport.write_accretion_telescoping_record(
                out_rec; src_commit="not_a_sha", bench=bench_c4
            )
        end

        # Every media asset in docs/src/assets/ must be cataloged in scripts/README.md or benchmarks/README.md
        assets_dir = joinpath(@__DIR__, "..", "docs", "src", "assets")
        scripts_readme = read(joinpath(@__DIR__, "..", "scripts", "README.md"), String)
        readme_text =
            scripts_readme *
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
        @test isempty(undocumented)
        for stem in (
            "validation_accretion_cold_lid_light.svg",
            "validation_accretion_cold_lid_dark.svg",
            "validation_accretion_regimes_light.svg",
            "validation_accretion_regimes_dark.svg",
        )
            p = joinpath(assets_dir, stem)
            @test isfile(p)
            @test 2_000 <= filesize(p) <= 10_000_000
            @test occursin(stem, scripts_readme)
        end
    end
end
