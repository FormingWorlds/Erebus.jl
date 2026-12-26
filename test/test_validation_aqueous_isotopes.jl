using Test
using TOML
using Erebus

isdefined(@__MODULE__, :AqueousIsotopesValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_aqueous_isotopes.jl"))
isdefined(@__MODULE__, :AqueousIsotopesExport) ||
    include(joinpath(@__DIR__, "..", "tools", "export_validation_aqueous_isotopes.jl"))
isdefined(@__MODULE__, :run_validation_cli) ||
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))

const AIV = AqueousIsotopesValidation
const AIE = AqueousIsotopesExport
const AI_RECORD = joinpath(@__DIR__, "..", "benchmarks", "records", "aqueous_isotopes.toml")

@testset "Aqueous Geochemistry and Stable-Isotope Validation" begin
    bench = AIV.evaluate_aqueous_isotopes_benchmark()

    @testset "Hypothesis discrimination metrics (H1, H2, H3, H4, Mg, Fe)" begin
        m = bench.metrics
        r = bench.reference

        # H1 CI cooling + Rayleigh CO oxidation positive C-O and C-Mn/Fe coupling
        @test isapprox(m["h1_ci_d13c_drop_permil"], 47.92; atol=0.1)
        @test isapprox(m["h1_ci_mn_fe_ratio_drop"], 5.642; atol=1.0e-3)
        @test all(diff(bench.plot_data["h1"]["d18O_carb"]) .< 0.0)
        @test all(diff(bench.plot_data["h1"]["d13C_carb_pooled"]) .< 0.0)

        # H2 CM methanogenesis (Guo & Eiler 2007): negative C-O slope
        @test isapprox(m["h2_cm_d13c_rise_permil"], 26.66; atol=0.15)
        @test isapprox(m["h2_cm_d18o_w_drop_permil"], 6.03; atol=0.1)
        @test all(diff(bench.plot_data["h2"]["d18O_carb"]) .< 0.0)
        @test all(diff(bench.plot_data["h2"]["d13C_carb_eq4"]) .> 0.0)

        # H3 primordial CO2-ice exact 13C atom-fraction nonlinearity (Fujiya et al. 2019)
        @test isapprox(m["h3_co2_ice_nonlinearity_permil"], -0.03344; atol=1.0e-5)
        @test isapprox(
            bench.plot_data["h3"]["Mn_Fe_carb"][1],
            bench.plot_data["h3"]["Mn_Fe_carb"][end];
            atol=1.0e-12,
        )

        # H4 advective matrix-exponential vs 400-step RK4 + zero-flush conservation
        @test abs(m["h4_advective_rk4_max_err_permil"]) <= 1.0e-7
        @test abs(m["h4_closed_cell_inv_err_permil"]) <= 1.0e-11
        @test -3.5 < bench.plot_data["h4"]["cbox_CapDelta17O_carb"][end] < -2.0
        @test 2.0 < bench.plot_data["h4"]["adv_CapDelta17O_carb"][end] < 3.5

        # Phyllosilicate Mg drawdown (Yoshimura et al. 2024) and CI Fe redox (Grewal & Zhang 2026)
        @test isapprox(m["mg_drawdown_d25_shift_permil"], -0.3862; atol=5.0e-3)
        @test isapprox(m["fe_redox_ci_valence"], 2.63; atol=0.02)

        for id in AIV.EXPECTED_METRIC_IDS
            @test haskey(m, id)
            @test haskey(r, id)
        end
    end

    @testset "Live 2-D brine vs frozen pure-water control and JLD2 bridge" begin
        m = bench.metrics
        b2 = bench.plot_data["brine_2d"]

        @test isapprox(m["brine_2d_liquidus_K"], 256.47; atol=0.05)
        @test 0.5 < m["brine_2d_wr_flux_mean_m"] < 5.0
        @test 1.0 < m["brine_2d_adv_d18o_shift_permil"] < 30.0
        @test 5.0e-5 < m["brine_2d_hydration_xw_mean"] < 1.0e-2
        @test abs(m["ctrl_pure_water_wr_flux_m"]) <= 1.0e-12
        @test all(x -> abs(x) <= 1.0e-12, b2["radial_wr_pure"])
        @test isapprox(b2["times_kyr"][end], 1.51; atol=0.1)
        @test 1.0e-12 < b2["brine_max_darcy_vel"] < 1.0e-7
        @test abs(b2["pure_max_darcy_vel"]) <= 1.0e-20
        # Physical upper bound: cumulative WR_flux_m cannot exceed max(|q_D|) * dt * (rho_f / ((1 - phi_max) * rho_s))
        t_span_s = b2["times_kyr"][end] * 3.15576e10
        @test b2["WR_flux_m"][end] < b2["brine_max_darcy_vel"] * t_span_s * 1.0
        @test all(diff(b2["WR_cum"]) .> 0.0)
        @test b2["radial_T_brine"][1] > m["brine_2d_liquidus_K"]
        @test b2["radial_T_brine"][end] < m["brine_2d_liquidus_K"]
        @test all(t -> t < 273.0, b2["radial_T_brine"])
        @test all(t -> t < 273.0, b2["radial_T_pure"])
        for k in eachindex(b2["radial_T_brine"])
            if b2["radial_T_brine"][k] > m["brine_2d_liquidus_K"]
                @test 0.1 < b2["radial_wr_brine"][k] < 5.0
            end
        end
    end

    @testset "Validation record, CLI runner, exporter round-trip, and SVG assets" begin
        @test isfile(AI_RECORD)
        @test any(c -> c.id == "aqueous_isotopes", VALIDATION_CASES)
        @test validation_case("aqueous_isotopes").bench_keyword == :aqueous_isotopes_bench
        @test run_aqueous_isotopes_validation_check(AI_RECORD; bench=bench)
        @test run_validation_cli(["--check", AI_RECORD]; aqueous_isotopes_bench=bench) == 0
        @test !run_aqueous_isotopes_validation_check(AI_RECORD * ".missing"; bench=bench)
        @test_throws DomainError run_aqueous_isotopes_validation_check(""; bench=bench)

        raw = TOML.parsefile(AI_RECORD)
        ok, errs = AIV.validate_record_dict(
            raw; require_doc_pages=true, check_doc_sync=true
        )
        @test ok
        @test isempty(errs)

        # Tampered record catches config hash mismatch and missing required metrics
        tampered = deepcopy(raw)
        tampered["config"]["w_salt_brine"] = 0.05
        ok_bad, errs_bad = AIV.validate_record_dict(
            tampered; require_doc_pages=false, check_doc_sync=false
        )
        @test !ok_bad
        @test any(e -> occursin("config_sha256", e), errs_bad)

        dropped = deepcopy(raw)
        dropped["metrics"] = filter(
            x -> x["id"] != "ctrl_pure_water_wr_flux_m", dropped["metrics"]
        )
        ok_drop, errs_drop = AIV.validate_record_dict(
            dropped; require_doc_pages=false, check_doc_sync=false
        )
        @test !ok_drop
        @test any(e -> occursin("ctrl_pure_water_wr_flux_m", e), errs_drop)

        # Direct helper error contracts
        @test_throws ArgumentError AIV.metric_limit("unknown_metric")
        @test_throws ArgumentError AIE.metric_description("unknown_metric")
        @test !AIV.metric_passes(
            NaN, 0.0, AIV.metric_limit("h4_advective_rk4_max_err_permil")
        )
        @test AIV.metric_passes(1.0e-13, 0.0, AIV.metric_limit("ctrl_pure_water_wr_flux_m"))
        @test_throws DomainError AIV.check_validation_reproducibility(bench, "")
        @test !first(AIV.check_validation_reproducibility(bench, AI_RECORD * ".missing"))
        @test !first(
            AIV.check_physics_regression_bands(bench.metrics, AI_RECORD * ".missing")
        )
        @test_throws DomainError AIV.export_plot_data_toml(bench, "")
        @test AIE.main(["--unknown-flag"]) == 2
        @test AIE.main(["--export-plot-data"]) == 2

        # Exporter round-trip and TOML plot-data dump in a temporary directory
        mktempdir() do tmpdir
            out_rec = joinpath(tmpdir, "aqueous_isotopes.toml")
            out_plot = joinpath(tmpdir, "plot_data.toml")
            commit = String(raw["metadata"]["src_commit"])
            AIE.write_aqueous_isotopes_record(
                out_rec;
                src_commit=commit,
                bench=bench,
                update_docs=false,
                plot_data_path=out_plot,
            )
            @test isfile(out_rec)
            @test isfile(out_plot)
            ok_rep, errs_rep = AIV.check_validation_reproducibility(bench, out_rec)
            @test ok_rep
            @test isempty(errs_rep)
            parsed_plot = TOML.parsefile(out_plot)
            @test haskey(parsed_plot, "h1")
            @test haskey(parsed_plot, "brine_2d")

            # Regression band guard rejects large silent shift without --accept-physics-change
            shifted_metrics = copy(bench.metrics)
            shifted_metrics["brine_2d_wr_flux_mean_m"] =
                bench.metrics["brine_2d_wr_flux_mean_m"] + 5.0
            shifted_bench = (;
                metrics=shifted_metrics,
                reference=bench.reference,
                plot_data=bench.plot_data,
            )
            @test_throws ErrorException AIE.write_aqueous_isotopes_record(
                out_rec;
                src_commit=commit,
                bench=shifted_bench,
                accept_physics_change=false,
                update_docs=false,
            )
            # Explicit --accept-physics-change allows overwriting an intentional shift
            AIE.write_aqueous_isotopes_record(
                out_rec;
                src_commit=commit,
                bench=bench,
                accept_physics_change=true,
                update_docs=false,
            )
            @test isfile(out_rec)
        end

        # Verify all 4 light/dark SVG figures exist and are non-empty
        assets_dir = joinpath(@__DIR__, "..", "docs", "src", "assets")
        for fname in (
            "validation_aqueous_isotopes_hypotheses_light.svg",
            "validation_aqueous_isotopes_hypotheses_dark.svg",
            "validation_aqueous_isotopes_2d_light.svg",
            "validation_aqueous_isotopes_2d_dark.svg",
        )
            fpath = joinpath(assets_dir, fname)
            @test isfile(fpath)
            @test 1000 < filesize(fpath) < 5_000_000
        end
    end
end
