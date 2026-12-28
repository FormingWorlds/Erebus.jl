using Test
using Erebus
using Logging
using TOML

const VT_BENCHMARK_PATH = joinpath(
    @__DIR__, "..", "benchmarks", "validation_volatile_transport.jl"
)
const VT_EXPORT_PATH = joinpath(
    @__DIR__, "..", "tools", "export_validation_volatile_transport.jl"
)

isdefined(@__MODULE__, :run_validation_cli) ||
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
isdefined(@__MODULE__, :VolatileTransportValidation) || include(VT_BENCHMARK_PATH)
isdefined(@__MODULE__, :VolatileTransportExport) || include(VT_EXPORT_PATH)

const VTV = VolatileTransportValidation
const VT_RECORD = DEFAULT_VOLATILE_TRANSPORT_RECORD
const VT_SUITE_RECORD = DEFAULT_VOLATILE_TRANSPORT_SUITE_RECORD

@testset "Volatile transport, partitioning, degassing, and escape validation" begin
    @testset "Reference literal parity, standalone independence, and domain contracts" begin
        bench_src = read(VT_BENCHMARK_PATH, String)
        @test !occursin(r"\busing\s+Statistics\b", bench_src)
        @test !occursin(r"\bimport\s+Statistics\b", bench_src)

        cfg = VTV.make_volatile_case_config()
        @test isempty(VTV.reference_literal_mismatches(cfg))
        @test VTV.check_reference_literals_match_config(cfg)

        cfg_hyd = VTV.make_hydrous_venting_config()
        @test isempty(VTV.hydrous_literal_mismatches(cfg_hyd))

        # validate_config rejects TOML overrides of [materials]; check all other sections and materials
        for c in (cfg, cfg_hyd)
            @test all(x -> isfinite(x) && x > 0.0, c.materials.rhosolidm)
            @test all(x -> isfinite(x) && x > 0.0, c.materials.ksolidm)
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
            @test Erebus.validate_config(SimulationConfig(; kw...)) === nothing
        end

        @test_throws DomainError VTV.make_volatile_case_config(; Nx=4)
        @test_throws DomainError VTV.make_volatile_case_config(; R_p=-10.0)
        @test_throws DomainError VTV.make_volatile_case_config(;
            L_box=80_000.0, R_p=50_000.0
        )
        @test_throws DomainError VTV.make_volatile_case_config(; dt_yr=0.0)
        @test_throws DomainError VTV.make_volatile_case_config(; n_steps=0)
        @test_throws DomainError VTV.make_volatile_case_config(; t_form_yr=-1.0)

        @test_throws DomainError VTV.nernst_partition_1d(:C, -100.0, 1.0e7, -2.0, 0.05)
        @test_throws DomainError VTV.nernst_partition_1d(:C, 1800.0, -1.0, -2.0, 0.05)
        @test_throws DomainError VTV.nernst_partition_1d(:C, 1800.0, 1.0e7, -2.0, 1.5)
        @test_throws ArgumentError VTV.nernst_partition_1d(:Xe, 1800.0, 1.0e7, -2.0, 0.05)

        @test_throws DomainError VTV.solve_mo_degassing_1d(
            -1.0, 1.0e12, 1.0e12, 1.0e10, 1.0e12, 50_000.0, 0.05, 1650.0, -2.0
        )
        @test_throws DomainError VTV.solve_volatile_planetesimal_1d(; R_p=0.0)
        @test_throws DomainError VTV.solve_volatile_planetesimal_1d(; Nr=3)
        # Equal steps need both their length and their number
        @test_throws ArgumentError VTV.solve_volatile_planetesimal_1d(; n_steps=20)
        @test_throws ArgumentError VTV.solve_volatile_planetesimal_1d(; dt_yr=1.0e4)
        @test_throws DomainError VTV.solve_volatile_planetesimal_1d(;
            dt_yr=1.0e4, n_steps=-1
        )
        @test_throws DomainError VTV.solve_hydrous_venting_sphere_1d(; R_p=-1.0)
        @test_throws DomainError VTV.solve_hydrous_venting_sphere_1d(; Nr=3)
        @test_throws DomainError VTV.make_hydrous_venting_config(; dt_yr=-5.0)
        @test_throws DomainError VTV.make_hydrous_venting_config(; phi_init=0.001)
        @test_throws DomainError VTV.planet_mass_exact(-1.0)
        @test_throws DomainError VTV.equilibrate_nernst_cell_1d(
            1.2,
            0.5,
            1750.0,
            1.0e7,
            -2.0,
            0.2,
            (0.5, 100.0, 10.0, 100.0),
            (0.0, 0.0, 0.0, 0.0),
        )
        @test_throws DomainError VTV.binary_diffusion_1d(:H2, :CO2, -10.0)
        @test_throws ArgumentError VTV.binary_diffusion_1d(:H2, :Ar, 300.0)
        @test_throws DomainError VTV.exobase_step_1d(
            1.0e8, 0.0, -1.0, 1.0e18, 50_000.0, 250.0, 3.0e-26
        )
        @test_throws DomainError VTV.multispecies_crossover_1d(
            -1.0, [1.0], [3.0e-26], 250.0, 0.5, fill(Inf, 1, 1)
        )
        @test_throws ArgumentError VTV.metric_limit("unknown_metric")
        @test_throws ArgumentError VTV.suite_reference_value("unknown_metric")
        @test_throws ArgumentError VolatileTransportExport.metric_description(
            "unknown_metric"
        )

        # canonical_config_sha256 reacts to switching off any coupled physics module
        sha_base = VTV.canonical_config_sha256(cfg)
        for mod_cfg in (
            VTV.make_volatile_case_config(; metal_partition_active=false),
            VTV.make_volatile_case_config(; magma_degassing_active=false),
            VTV.make_volatile_case_config(; escape_active=false),
            VTV.make_volatile_case_config(; percolation_active=false),
            VTV.make_volatile_case_config(; settling_active=false),
            VTV.make_volatile_case_config(; atmosphere_active=false),
        )
            @test VTV.canonical_config_sha256(mod_cfg) != sha_base
        end
    end

    @testset "The limits of the escaped share reject no escape and twice the escape" begin
        ids = filter(startswith("esc_frac_total_"), VTV.suite_metric_ids())
        @test length(ids) == 7
        for id in ids
            ref, lim = VTV.suite_reference_value(id), VTV.metric_limit(id)
            @test 0.0 < lim.atol <= 0.5 * ref
            @test VTV.metric_passes(ref, ref, lim)
            @test !VTV.metric_passes(0.0, ref, lim) &&
                !VTV.metric_passes(2.0 * ref, ref, lim)
        end
        # Finer cells have a smaller error, and the bodies of the radius sweep have 65 nodes
        share(id) = VTV.metric_limit(id).atol / VTV.suite_reference_value(id)
        @test share("esc_frac_total_nx33") >
            share("esc_frac_total_nx65") >
            share("esc_frac_total_nx129")
        for id in ("r35", "r50", "r150", "r300")
            @test isapprox(
                share("esc_frac_total_$id"), share("esc_frac_total_nx65"); rtol=0.02
            )
        end
        @test_throws ArgumentError VTV.escaped_share_limit("core_radius_nx65")

        # The exporter writes no 1-D value that differs from the one behind the limit
        id = "esc_frac_total_nx65"
        ref = VTV.suite_reference_value(id)
        record(reference) = VolatileTransportExport.record_text(;
            id=VTV.SUITE_RECORD_ID,
            title="",
            citation="",
            comment="",
            src_commit="",
            config_sha256="",
            summary=Dict{String,Any}(),
            keys=String[],
            metrics=[(; id, case="grid_nx65", nx=65, value=ref, reference)],
        )
        @test only(TOML.parse(record(ref))["metrics"])["status"] == "PASS"
        @test_throws ArgumentError record(0.9 * ref)
    end

    @testset "Case 1: 0-D Nernst partitioning, C-H-O-N-S graphite equilibrium, and escape" begin
        zd = VTV.evaluate_zero_d_benchmarks()

        # Closed-form Nernst batch equilibrium parity and anchored point evaluation against Erebus
        @test zd.nernst_max_rel_err <= 1.0e-12
        @test zd.nernst_mass_rel_err <= 1.0e-14
        @test 0.0 <= zd.D_C_point_rel_err <= 1.0e-12
        # Configured partition-law slopes across IW-4..IW0 (equal water), water suppression, and alloy S suppression
        @test zd.D_C_iwm15 > 1.15 * zd.D_C_iw0
        @test zd.D_C_iwm15 > 2.0 * zd.D_C_iwm4
        @test zd.D_C_iwm4 > 2.5 * zd.D_C_iwm4_wet
        @test zd.D_S_iw0 > 2.5 * zd.D_S_iwm4
        @test (zd.D_C_lowS / zd.D_C_highS) > 3.0 * (zd.D_N_lowS / zd.D_N_highS)

        # Standalone 1-D C-H-O-N-S magma-ocean equilibrium + NIST-JANAF CCO graphite vs Erebus
        @test isapprox(zd.mo_1d.P_surf, zd.mo_erebus.P_surf; rtol=1.0e-6)
        @test isapprox(zd.mo_1d.M_graphite, zd.mo_erebus.M_graphite; rtol=1.0e-6)
        @test isapprox(zd.mo_1d.M_graphite, 0.550 * zd.mo_tot_C; rtol=1.0e-3)
        for T_bad in (0.0, NaN, Inf)
            @test_throws DomainError VTV.iw_buffer_1d(T_bad)
        end
        @test isapprox(zd.mo_1d.M_atm_H, zd.mo_erebus.M_atm_H; rtol=1.0e-6)
        @test isapprox(zd.mo_1d.M_atm_C, zd.mo_erebus.M_atm_C; rtol=1.0e-6)
        @test isapprox(zd.mo_1d.M_atm_N, zd.mo_erebus.M_atm_N; rtol=1.0e-6)
        @test isapprox(zd.mo_1d.M_atm_S, zd.mo_erebus.M_atm_S; rtol=1.0e-6)
        @test isapprox(zd.mo_1d.dO_buffer, zd.mo_erebus.dO_buffer; rtol=1.0e-6)
        @test zd.mo_elem_closure_rel_err <= 1.0e-11
        # Analytical NIST-JANAF CCO saturation cap and Sieverts sqrt(P_H2O) water law
        @test isapprox(zd.mo_erebus.p_i[:CO2], zd.p_co2_cco_analytic; rtol=1.0e-6)
        @test 0.0 <= zd.sieverts_sqrt_err <= 1.0e-5

        # Closed-form Jeans exponential decay, exobase ODE, and multispecies crossover threshold
        @test 0.0 <= zd.jeans_analytic_decay_rel_err <= 1.0e-12
        @test 0.0 <= zd.jeans_thin_rel_err <= 1.0e-12
        @test 0.0 <= zd.jeans_thick_rel_err <= 1.0e-12
        @test isapprox(zd.phi_star_1d, zd.phi_star_erebus; rtol=1.0e-12)
        @test 0.0 <= zd.sub_threshold_heavy_flux <= 1.0e-30
        @test 1.0e-5 * zd.phi_star_1d <= zd.super_threshold_heavy_flux <= zd.phi_star_1d
        @test 0.0 <= zd.crossover_parity_rel_err <= 1.0e-12
    end

    @testset "Case 2: Standalone 1-D spherical reference conservation and grid convergence" begin
        ref_coarse = VTV.solve_volatile_planetesimal_1d(; Nr=100)
        ref_fine = VTV.solve_volatile_planetesimal_1d(; Nr=200)

        @test 0.0 <= ref_fine.enthalpy_residual <= VTV.ENTHALPY_RESIDUAL_LIMIT
        @test ref_fine.n_subcycle_caps == 0
        # The carbon that leaves the metal depends on the steps taken while the rock is molten, so
        # the 1-D model takes the steps of the 2-D run and not only their number
        with_steps(s) = VTV.solve_volatile_planetesimal_1d(; Nr=100, steps_yr=s)
        long, short = fill(1.0e4, 29), fill(4.0e3, 65)
        short_last, short_first = with_steps([long; short]), with_steps([short; long])
        @test short_last.n_steps == short_first.n_steps == 94
        @test short_last.f_outgas_C > 1.3 * short_first.f_outgas_C
        @test isapprox(short_last.f_outgas_H, short_first.f_outgas_H; atol=0.02)
        @test ref_coarse.n_steps == length(VTV.steps_2d("grid_nx65"))
        even = VTV.solve_volatile_planetesimal_1d(; Nr=100, dt_yr=1.0e4, n_steps=55)
        @test isapprox(with_steps(fill(1.0e4, 55)).f_core_C, even.f_core_C; rtol=1.0e-14)
        # With the same steps, a body that forms later puts less carbon into its core
        core_c(t) = VTV.solve_volatile_planetesimal_1d(;
            Nr=100, t_form_yr=t, dt_yr=1.0e4, n_steps=55
        ).f_core_C
        later = [core_c(0.20e6), core_c(0.27e6), even.f_core_C, core_c(0.42e6)]
        @test all(-0.06 .< diff(later) .< -0.02)
        for bad in (Float64[], [1.0e4, 0.0], [1.0e4, NaN])
            @test_throws DomainError with_steps(bad)
        end
        # The steps of each case cover its length and end inside the last step
        for (tag, kind, _, _, _, _, dt_yr, nst) in VTV.SUITE_CASES
            kind === :mo || continue
            s = VTV.steps_2d(tag)
            @test sum(s) - s[end] <= nst * dt_yr <= sum(s) + 1.0
            @test maximum(s) <= dt_yr * (1.0 + 1.0e-6)
        end
        @test 0.0 <= ref_fine.fe_rel_drift <= 1.0e-12
        # Each degassing solve keeps an element to 1e-10, so the sum over the steps holds no closer
        @test 0.0 <= ref_fine.elem_rel_drift.H <= 1.0e-10
        @test 0.0 <= ref_fine.elem_rel_drift.C <= 1.0e-10
        @test 0.0 <= ref_fine.elem_rel_drift.N <= 1.0e-10
        @test 0.0 <= ref_fine.elem_rel_drift.S <= 1.0e-10
        @test 0.0 <= ref_fine.elem_rel_drift.O <= 1.0e-12

        @test isapprox(ref_coarse.r_core_m, ref_fine.r_core_m; rtol=0.025)
        @test isapprox(ref_coarse.T_centre_max, ref_fine.T_centre_max; atol=8.0)
        @test isapprox(ref_coarse.f_core_C, ref_fine.f_core_C; atol=0.02)
        @test isapprox(ref_coarse.f_outgas_H, ref_fine.f_outgas_H; atol=0.025)

        # Siderophile / lithophile ordering in core (at t_form=0.35 Myr, 51.2% shell melts × 85.8% Boujibar S extraction ≈ 0.439)
        @test 0.45 <= ref_fine.f_core_C <= 0.98
        @test 0.40 <= ref_fine.f_core_S <= 0.99
        @test ref_fine.f_core_C > 3.0 * ref_fine.f_core_H
        @test ref_fine.f_core_S > 3.0 * ref_fine.f_core_H

        # Hydrous serpentine dehydration + Darcy venting 1-D reference across formation time
        hyd_early = VTV.solve_hydrous_venting_sphere_1d(; t_form_yr=1.10e6, Nr=160)
        hyd_mid = VTV.solve_hydrous_venting_sphere_1d(; t_form_yr=1.35e6, Nr=160)
        hyd_late = VTV.solve_hydrous_venting_sphere_1d(; t_form_yr=2.50e6, Nr=160)
        @test 0.0 <= hyd_early.water_rel_drift <= 1.0e-12
        @test 0.0 <= hyd_mid.water_rel_drift <= 1.0e-12
        @test 0.0 <= hyd_late.water_rel_drift <= 1.0e-12
        @test hyd_early.f_water_lost > hyd_mid.f_water_lost > hyd_late.f_water_lost
        @test 0.15 <= hyd_early.f_water_lost <= 1.0
        @test 0.0 <= hyd_late.f_water_lost <= 0.02

        # The vented mass changes with the grid (see the known limit on the page), its budget not
        for Nx in (17, 25)
            hyd_2d = VTV.run_hydrous_venting_case_2d(
                VTV.make_hydrous_venting_config(; Nx, duration_yr=60_000.0, n_steps=40);
                duration_yr=60_000.0,
            )
            @test 0.0 <= hyd_2d.water_drift <= VTV.HYDROUS_WATER_DRIFT_LIMIT
            @test isapprox(
                hyd_2d.T_centre, hyd_2d.T_centre_ref; atol=VTV.HYD_CENTRE_TFINAL_ATOL
            )
            @test 0.90 <= hyd_2d.f_water_retained <= 1.0001
            # The atmosphere holds the water that left the markers
            @test hyd_2d.M_vent_esc > 1.0e-6 * hyd_2d.ref_1d.M_water_init
            @test isapprox(hyd_2d.M_vent_esc, hyd_2d.M_rock_loss; rtol=1.0e-3)
        end
    end

    @testset "Case 3: Midpoint JLD2 restart continuity and 5 one-switch-off controls" begin
        rst = VTV.evaluate_checkpoint_restart_parity()
        @test rst.step_mid == 30
        @test rst.step_end == 38
        @test rst.step_wrg == 38
        @test rst.resumed_steps == 8
        @test 0.0 <= rst.max_rel_drift <= 1.0e-13
        @test 0.05 <= rst.wrong_ckpt_rel_diff <= 1.0
        @test 1.0e-3 * rst.init_C <= rst.met_C_mid < rst.met_C_final <= rst.init_C
        @test 1.0e-3 * rst.init_H <= rst.out_H_mid < rst.out_H_final <= rst.init_H
        @test 0.0 < rst.gr_C_mid < rst.gr_C_final <= rst.init_C
        @test 0.0 < rst.esc_mid < rst.esc_final <= rst.init_C + rst.init_H
        @test 0.0 <= rst.elem_closure_rel_drift.H <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= rst.elem_closure_rel_drift.C <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= rst.elem_closure_rel_drift.N <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= rst.elem_closure_rel_drift.S <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= rst.elem_closure_rel_drift.O <= VTV.CLOSURE_DRIFT_LIMIT

        ctrls = VTV.evaluate_discrimination_controls()
        # 1. metal_partition.active = false zeroes core volatile sequestration (> 5x outside band)
        @test 0.0 <= ctrls.no_metal_part.f_core_C <= 1.0e-30
        @test 0.0 <= ctrls.no_metal_part.f_core_S <= 1.0e-30
        @test ctrls.baseline.f_core_C - ctrls.no_metal_part.f_core_C >
            5.0 * VTV.FCORE_ATOL_NX65

        # 2. magma_degassing.active = false zeroes surface outgassing and escape (> 5x outside band)
        @test 0.0 <= ctrls.no_degas.f_outgas_H <= 1.0e-30
        @test ctrls.baseline.f_outgas_H - ctrls.no_degas.f_outgas_H >
            5.0 * VTV.FOUTGAS_ATOL_NX65

        # 3. graphite_saturation = false eliminates solid graphite and inflates gas CO
        @test 0.0 <= ctrls.no_graphite.f_graphite_C <= 1.0e-30
        @test 0.05 <= ctrls.baseline.f_graphite_C <= 1.0
        @test 0.10 <= ctrls.baseline.mo_f_graphite_C <= 1.0
        @test isapprox(
            ctrls.baseline.f_graphite_C, ctrls.baseline.f_graphite_C_ref; atol=0.10
        )
        @test ctrls.no_graphite.P_CO_Pa > 1.5 * ctrls.baseline.P_CO_Pa

        # 4. crossover_active = false prevents hydrodynamic drag loss of heavy species while H2 escapes
        @test 0.0 <= ctrls.no_crossover.M_esc_heavy <= 1.0e-30
        @test 1.0e8 <= ctrls.no_crossover.M_esc_H2 <= 0.01 * VTV.planet_mass_exact()
        @test isapprox(
            ctrls.baseline.M_esc_heavy, ctrls.baseline.M_esc_heavy_ref; rtol=0.10
        )
        @test 0.01 <
            ctrls.baseline.M_esc_heavy_ref / ctrls.baseline.M_outgas_heavy_ref <
            0.05

        # 5. Oxidized (IW+3.5) vs reduced (IW-3) shifts C/H speciation by analytic factor 10^3.25
        @test 100.0 <= ctrls.reduced_iwm3.co_to_co2 <= 500.0
        @test 4.0 <= ctrls.oxidized_iwp3p5.co2_to_co <= 20.0
        @test isapprox(
            ctrls.reduced_iwm3.h2_to_h2o / ctrls.oxidized_iwp3p5.h2_to_h2o,
            10.0^3.25;
            rtol=1.0e-5,
        )
        @test isapprox(
            ctrls.reduced_iwm3.co_to_co2 * ctrls.oxidized_iwp3p5.co2_to_co,
            10.0^3.25;
            rtol=1.0e-5,
        )
    end

    @testset "The carbon order and the suite digest are independent checks" begin
        mktempdir() do dir
            raw = TOML.parsefile(VT_SUITE_RECORD)
            raw["metadata"]["config_sha256"] = repeat("0", 64)
            id = "mo_f_core_C_tf0p27"
            carbon = only(filter(m -> m["id"] == id, raw["metrics"]))
            path = joinpath(dir, "carbon.toml")
            for changed in (false, true)
                changed && (carbon["value"] = 0.56)
                open(io -> TOML.print(io, raw), path, "w")
                ok, errs = VTV.check_suite_record_static(path; check_doc_sync=false)
                @test !ok
                @test any(contains("Recorded suite SHA-256"), errs)
                @test !any(contains("fails acceptance limit"), errs)
                @test any(contains("the order of the 1-D model"), errs) == changed
            end
        end
    end

    @testset "Each step of the carbon order is compared with the 1-D model" begin
        # Each pair of value and reference reverses 1 step and keeps the state of all limits
        mktempdir() do dir
            path = joinpath(dir, "step.toml")
            for (tf, value, reference) in (
                ("0p20", 0.54, 0.58),
                ("0p27", 0.56, 0.5676171392747046),
                ("0p42", 0.5095598934357316, 0.61),
                ("2p50", 0.51, 0.5095),
            )
                raw = TOML.parsefile(VT_SUITE_RECORD)
                id = "mo_f_core_C_tf$tf"
                metric = only(filter(m -> m["id"] == id, raw["metrics"]))
                metric["value"], metric["reference"] = value, reference
                open(io -> TOML.print(io, raw), path, "w")
                refs = Dict(
                    m["id"] => VTV.suite_reference_value(m["id"]) for m in raw["metrics"]
                )
                refs[id] = reference
                ok, errs = VTV.check_suite_record_static(path; refs, check_doc_sync=false)
                @test !ok
                @test !any(contains("fails acceptance limit"), errs)
                @test count(contains("the order of the 1-D model"), errs) == 1
            end
        end
    end

    @testset "A missing reference affects only the order that needs it" begin
        carbon = ["mo_f_core_C_tf$s" for s in ("0p20", "0p27", "0p35", "0p42", "2p50")]
        # These values break all 5 orders, each within the tolerance of its metric
        changes = Dict(
            "mo_f_core_C_tf0p27" => 0.56,
            "mo_f_retained_H_tf0p35" => 0.415,
            "hyd_f_bound_H2O_tf3p00" => 0.9995,
            "hyd_centre_t_final_tf1p35" => 784.0,
            "hyd_centre_t_final_tf1p65" => 784.0,
            "esc_frac_total_r150" => 0.00066,
        )
        others = (
            "retained H is not strictly increasing",
            "bound H2O is not monotonically increasing",
            "central T is not strictly decreasing",
            "Escaped fraction is not strictly decreasing",
        )
        mktempdir() do dir
            raw = TOML.parsefile(VT_SUITE_RECORD)
            metrics = Dict(m["id"] => m for m in raw["metrics"])
            foreach(((id, value),) -> metrics[id]["value"] = value, changes)
            # The limits of the escaped share keep the radii in order for fixed references
            moved = "esc_frac_total_r150"
            metrics[moved]["reference"] = changes[moved]
            path = joinpath(dir, "orders.toml")
            open(io -> TOML.print(io, raw), path, "w")
            for id in (carbon..., setdiff(keys(changes), carbon)..., "centre_t_final_nx33")
                refs = Dict(k => VTV.suite_reference_value(k) for k in keys(metrics))
                refs[moved] = changes[moved]
                delete!(refs, id)
                ok, errs = VTV.check_suite_record_static(path; refs, check_doc_sync=false)
                @test !ok
                @test any(contains("Missing 1-D reference for '$id'"), errs)
                @test !any(contains("fails acceptance limit"), errs)
                @test all(text -> count(contains(text), errs) == 1, others)
                @test any(contains("the order of the 1-D model"), errs) == !(id in carbon)
            end
        end
    end

    @testset "An incomplete carbon series reports a missing metric" begin
        mktempdir() do dir
            raw = TOML.parsefile(VT_SUITE_RECORD)
            filter!(m -> m["id"] != "mo_f_core_C_tf0p27", raw["metrics"])
            path = joinpath(dir, "incomplete.toml")
            open(io -> TOML.print(io, raw), path, "w")
            ok, errs = VTV.check_suite_record_static(path; check_doc_sync=false)
            @test !ok
            @test any(contains("Suite metric IDs do not match"), errs)
        end
    end

    @testset "Case 4: Live Nx = 65 CI record, static suite record, exporter CLI, and asset catalog" begin
        bench = VTV.evaluate_volatile_transport_benchmark()
        ok_rep, errs_rep = VTV.check_validation_reproducibility(bench, VT_RECORD)
        @test ok_rep
        @test isempty(errs_rep)
        @test run_volatile_transport_validation_check(VT_RECORD; bench=bench)
        @test run_validation_cli(["--check", VT_RECORD]; volatile_transport_bench=bench) ==
            0
        @test any(c -> c.id == "volatile_transport", VALIDATION_CASES)
        @test any(c -> c.id == "volatile_transport_suite", STATIC_VALIDATION_CASES)

        empty_bench = (; runs=Dict{Symbol,Any}(), metrics=Dict{String,Float64}())
        @test !first(VTV.check_validation_reproducibility(empty_bench, VT_RECORD))

        # Every positive small-fraction metric rejects zero under metric_limit
        for pos_id in
            ("f_core_H_nx65", "f_outgas_C_nx65", "f_outgas_N_nx65", "esc_frac_total_nx65")
            lim_p = VTV.metric_limit(pos_id)
            ref_p = VTV.expected_metric_references(; ref=bench.reference)[pos_id]
            @test 0.0 < lim_p.atol < 0.60 * ref_p
        end

        # A run without escape fails the check, and only by its escaped share
        no_escape = merge(bench.metrics, Dict("esc_frac_total_nx65" => 0.0))
        failed(m) =
            VTV.check_validation_reproducibility((; bench..., metrics=m), VT_RECORD)[2]
        new_errs = setdiff(failed(no_escape), errs_rep)
        @test any(contains("fails tolerance"), new_errs) &&
            all(contains("esc_frac_total_nx65"), new_errs)

        # Closed 3-D elemental H, C, N, S, O, and Fe conservation in live Nx = 65 run
        @test 0.0 <= bench.metrics["closure_H_drift_nx65"] <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= bench.metrics["closure_C_drift_nx65"] <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= bench.metrics["closure_N_drift_nx65"] <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= bench.metrics["closure_S_drift_nx65"] <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= bench.metrics["closure_O_drift_nx65"] <= VTV.CLOSURE_DRIFT_LIMIT
        @test 0.0 <= bench.metrics["iron_inventory_drift_nx65"] <= VTV.IRON_DRIFT_LIMIT
        @test bench.runs[:nx65].n_subcycle_caps == 0
        @test isapprox(
            bench.runs[:nx65].n_steps, length(VTV.steps_2d("grid_nx65")); rtol=0.05
        )

        # Static multi-case suite record (pinned fast check + live reference check)
        ok_fast, errs_fast = VTV.check_suite_record_static(VT_SUITE_RECORD)
        @test ok_fast
        @test isempty(errs_fast)
        sref = VTV.expected_suite_references()
        ok_suite, errs_suite = VTV.check_suite_record_static(VT_SUITE_RECORD; refs=sref)
        @test ok_suite
        @test isempty(errs_suite)
        @test run_validation_cli(["--check", VT_SUITE_RECORD]) == 0

        suite_raw = TOML.parsefile(VT_SUITE_RECORD)
        smap = Dict(String(m["id"]) => Float64(m["value"]) for m in suite_raw["metrics"])
        for id in VTV.suite_metric_ids()
            @test isapprox(
                VTV.suite_reference_value(id), sref[id]; rtol=1.0e-10, atol=1.0e-12
            )
        end
        for pos_sid in (
            "f_outgas_C_nx33",
            "f_outgas_C_nx129",
            "esc_frac_total_nx33",
            "esc_frac_total_nx129",
            "esc_frac_total_r35",
            "esc_frac_total_r50",
            "esc_frac_total_r150",
            "esc_frac_total_r300",
        )
            @test sref[pos_sid] > VTV.metric_limit(pos_sid).atol
        end

        # Grid refinement Nx = 33 -> 65 -> 129 tightens core radius and volatile budget errors
        @test abs(smap["core_radius_nx129"] - sref["core_radius_nx129"]) <
            abs(smap["core_radius_nx65"] - sref["core_radius_nx65"])
        @test abs(smap["f_outgas_H_nx129"] - sref["f_outgas_H_nx129"]) <=
            abs(smap["f_outgas_H_nx33"] - sref["f_outgas_H_nx33"])

        # A smaller degassed zone on the grid explains each missed limit, and it grows with finer cells
        off(id) = smap[id] / sref[id] - 1.0
        for id in ("f_outgas_H", "f_outgas_C", "f_core_C")
            @test off("$(id)_nx33") < off("$(id)_nx65") < off("$(id)_nx129") < 0.0
        end
        known = filter(m -> m["status"] == "KNOWN FAIL", suite_raw["metrics"])
        missed = filter(m -> !startswith(m["id"], "hyd_"), known)
        @test !isempty(missed)
        @test all(m -> occursin("cold lid", m["known_failure"]), missed)
        for m in missed
            excess = (smap[m["id"]] - sref[m["id"]]) / Float64(m["atol"])
            occursin("retained_H", m["id"]) && (excess = -excess)
            @test -1.6 < excess < -1.0
        end

        # Halving dt at Nx = 65 keeps outgassed H within 2.5%. Core C misses this limit, because
        # more steps carry more carbon to the gas; the 1-D model changes by the same amount.
        halved(d, id) = d["$(id)_dt_half_nx65"] - d["$(id)_nx65"]
        @test abs(halved(smap, "f_outgas_H")) <= 0.025
        @test_broken abs(halved(smap, "f_core_C")) <= 0.025
        @test isapprox(halved(sref, "f_core_C"), -0.0294; atol=1.0e-3)
        @test isapprox(halved(smap, "f_core_C"), halved(sref, "f_core_C"); atol=0.006)

        # Dual formation-time sweeps across all 5 t_form points for magma-ocean and serpentine runs
        @test smap["mo_f_retained_H_tf0p20"] <
            smap["mo_f_retained_H_tf0p27"] <
            smap["mo_f_retained_H_tf0p35"] <
            smap["mo_f_retained_H_tf0p42"] <
            smap["mo_f_retained_H_tf2p50"]
        # Core carbon also depends on the steps of each body, so its order is that of the 1-D model
        core_c(d) =
            [d["mo_f_core_C_tf$(t)"] for t in ("0p20", "0p27", "0p35", "0p42", "2p50")]
        @test sign.(diff(core_c(smap))) == sign.(diff(core_c(sref))) == [-1, 1, -1, -1]
        @test 0.999 <= smap["mo_f_retained_H_tf2p50"] <= 1.0001
        @test smap["hyd_f_bound_H2O_tf1p10"] <
            smap["hyd_f_bound_H2O_tf1p35"] <
            smap["hyd_f_bound_H2O_tf1p65"] <
            smap["hyd_f_bound_H2O_tf2p10"] <=
            smap["hyd_f_bound_H2O_tf3p00"]
        @test 0.999 <= smap["hyd_f_bound_H2O_tf3p00"] <= 1.0001
        for tf_lbl in ("1p35", "1p65", "2p10", "3p00")
            @test isapprox(
                smap["hyd_centre_t_final_tf$(tf_lbl)"],
                sref["hyd_centre_t_final_tf$(tf_lbl)"];
                atol=15.0,
            )
        end

        # The centre of the body of 1.10 Myr loses its water and misses its limit: named with a
        # reason, and the only hydrous case that does
        hot = "hyd_centre_t_final_tf1p10"
        dried = filter(m -> startswith(m["id"], "hyd_"), known)
        @test [m["id"] for m in dried] == [hot]
        @test all(m -> occursin("water", m["known_failure"]), dried)
        @test isapprox(smap[hot] - sref[hot], 16.0; atol=6.0)
        mktempdir() do dir
            for (id, changes, needle) in (
                (hot, ["status" => "PASS"], "expected 'KNOWN FAIL'"),
                (hot, ["value" => sref[hot]], "meets its limit again"),
                (hot, ["known_failure" => "Another reason."], "without its reason"),
                (hot, ["value" => NaN], "not the value that the reason"),
                (hot, ["value" => 935.0], "not the value that the reason"),
                (hot, ["value" => 948.0], "not the value that the reason"),
                (
                    "hyd_centre_t_final_tf1p35",
                    ["status" => "KNOWN FAIL", "value" => 900.0],
                    "expected 'PASS'",
                ),
                ("mo_f_core_C_tf0p27", ["value" => 0.56], "the order of the 1-D model"),
            )
                raw = TOML.parsefile(VT_SUITE_RECORD)
                m = only(filter(x -> x["id"] == id, raw["metrics"]))
                foreach(((k, v),) -> m[k] = v, changes)
                path = joinpath(dir, "altered.toml")
                open(io -> TOML.print(io, raw), path, "w")
                ok_k, errs_k = VTV.check_suite_record_static(path; check_doc_sync=false)
                @test !ok_k
                @test any(e -> occursin(needle, e), errs_k)
            end
        end

        # Escape body-radius sweep Rp in {35, 50, 150, 300} km: larger bodies retain heavier atmosphere
        @test smap["esc_frac_total_r35"] >
            smap["esc_frac_total_r50"] >
            smap["esc_frac_total_r150"] >
            smap["esc_frac_total_r300"]

        # Exporter CLI tamper/dirty-tree/NaN/bad-flag guards
        mktempdir() do dir
            commit = repeat("b", 40)
            out_rec = joinpath(dir, "volatile_transport_out.toml")
            # A given commit needs no Git repository: `dir` is none
            @test VolatileTransportExport.run_export_cli(
                [out_rec];
                src_commit=commit,
                bench=bench,
                check_clean_tree=false,
                repo_root=dir,
            ) == 0
            ok_rt, errs_rt = VTV.check_validation_reproducibility(bench, out_rec)
            @test ok_rt
            @test isempty(errs_rt)

            rec_txt = read(out_rec, String)
            bad_sha = joinpath(dir, "bad_sha.toml")
            write(
                bad_sha, replace(rec_txt, VTV.canonical_config_sha256() => repeat("0", 64))
            )
            ok_bs, errs_bs = VTV.check_validation_reproducibility(bench, bad_sha)
            @test !ok_bs
            @test any(e -> occursin("config_sha256", e), errs_bs)

            bad_metrics = copy(bench.metrics)
            bad_metrics["f_core_C_nx65"] += 0.25
            ok_rb, errs_rb = VTV.check_physics_regression_bands(bad_metrics, out_rec)
            @test !ok_rb
            @test any(e -> occursin("outside physics regression band", e), errs_rb)
            nan_metrics = copy(bench.metrics)
            nan_metrics["f_core_C_nx65"] = NaN
            @test !first(VTV.check_physics_regression_bands(nan_metrics, out_rec))
            bad_bench = (; runs=bench.runs, metrics=bad_metrics, reference=bench.reference)
            @test VolatileTransportExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bad_bench, check_clean_tree=false
            ) == 1
            @test VolatileTransportExport.run_export_cli(
                ["--accept-physics-change", out_rec];
                src_commit=commit,
                bench=bench,
                check_clean_tree=false,
            ) == 0

            # Suite export round-trip and CSV schema / conservation guards
            sdir = mkpath(joinpath(dir, "suite_ok"))
            write(joinpath(sdir, "header.csv"), join(VTV.SUITE_RESULT_HEADER, ",") * "\n")
            for (tag, kind, nx, rp, lbox, tf_myr, dt_yr, nst) in VTV.SUITE_CASES
                dx = lbox / (nx - 1)
                rc = if kind === :mo
                    get(smap, "core_radius_nx$(nx)", sref["core_radius_nx65"])
                else
                    NaN
                end
                tc = if startswith(tag, "hyd_")
                    smap["hyd_centre_t_final_$(tag[5:end])"]
                elseif kind === :mo
                    get(smap, "centre_t_final_nx$(nx)", sref["centre_t_final_nx65"])
                else
                    750.0
                end
                fcc = if startswith(tag, "mo_")
                    smap["mo_f_core_C_$(replace(tag, "mo_" => ""))"]
                elseif tag == "dt_half_nx65"
                    smap["f_core_C_dt_half_nx65"]
                elseif kind === :mo
                    get(smap, "f_core_C_nx$(nx)", smap["f_core_C_nx65"])
                else
                    NaN
                end
                fcs = if kind === :mo
                    get(smap, "f_core_S_nx$(nx)", smap["f_core_S_nx65"])
                else
                    NaN
                end
                foh = if tag == "dt_half_nx65"
                    smap["f_outgas_H_dt_half_nx65"]
                elseif kind === :mo
                    get(smap, "f_outgas_H_nx$(nx)", smap["f_outgas_H_nx65"])
                else
                    NaN
                end
                foc = if kind === :mo
                    get(smap, "f_outgas_C_nx$(nx)", smap["f_outgas_C_nx65"])
                else
                    NaN
                end
                fret = if startswith(tag, "mo_")
                    smap["mo_f_retained_H_$(tag[4:end])"]
                elseif startswith(tag, "hyd_")
                    smap["hyd_f_bound_H2O_$(tag[5:end])"]
                else
                    1.0 - foh
                end
                efrac = if startswith(tag, "esc_")
                    smap["esc_frac_total_$(replace(tag, "esc_" => ""))"]
                elseif kind === :mo
                    get(smap, "esc_frac_total_nx$(nx)", smap["esc_frac_total_nx65"])
                else
                    NaN
                end
                drift = if startswith(tag, "hyd_")
                    smap["hyd_water_drift_$(replace(tag, "hyd_" => ""))"]
                else
                    1.0e-9
                end
                row = join(
                    (
                        tag,
                        String(kind),
                        nx,
                        rp,
                        tf_myr,
                        dt_yr,
                        kind === :mo ? length(VTV.steps_2d(tag)) : nst,
                        dx,
                        rc,
                        rc,
                        tc,
                        tc,
                        fcc,
                        fcc,
                        fcs,
                        fcs,
                        foh,
                        foh,
                        foc,
                        foc,
                        0.0,
                        0.0,
                        fret,
                        fret,
                        efrac,
                        efrac,
                        drift,
                        1.0e-18,
                    ),
                    ",",
                )
                write(joinpath(sdir, "result_$(tag).csv"), row * "\n")
            end
            out_suite = joinpath(dir, "suite_out.toml")
            @test VolatileTransportExport.run_export_cli(
                ["--suite", sdir, out_suite]; src_commit=commit, check_clean_tree=false
            ) == 0
            ok_so, errs_so = VTV.check_suite_record_static(
                out_suite; refs=sref, check_doc_sync=false
            )
            @test ok_so
            @test isempty(errs_so)

            sdir_bad = joinpath(dir, "suite_bad")
            cp(sdir, sdir_bad)
            write(joinpath(sdir_bad, "header.csv"), "bad,header\n")
            @test_throws ArgumentError VolatileTransportExport.read_suite_results(sdir_bad)
            rm(joinpath(sdir_bad, "header.csv"))
            @test_throws ArgumentError VolatileTransportExport.read_suite_results(sdir_bad)
            sdir_row = joinpath(dir, "suite_row")
            cp(sdir, sdir_row)
            row33 = read(joinpath(sdir, "result_grid_nx33.csv"), String)
            n33 = length(VTV.steps_2d("grid_nx33"))
            for bad in ("a,b,c\n", replace(row33, ",$(n33)," => ",$(n33 + 1),"))
                write(joinpath(sdir_row, "result_grid_nx33.csv"), bad)
                @test_throws ArgumentError VolatileTransportExport.read_suite_results(
                    sdir_row
                )
            end

            # The step files of a run folder become the stored steps of the reference
            for tag in keys(VTV.STEPS_2D)
                write(joinpath(sdir, "steps_$(tag).csv"), "dt_yr\n9000.5\n1.25e4\n")
            end
            steps_out = joinpath(dir, "steps.toml")
            @test VolatileTransportExport.run_export_cli(["--steps", sdir, steps_out]) == 0
            stored = VTV.read_steps_2d(steps_out)
            @test Set(keys(stored)) == Set(String.(keys(VTV.STEPS_2D)))
            @test all(s -> isapprox(s, [9000.5, 1.25e4]; rtol=1.0e-12), values(stored))
            for bad in ("dt_yr\n", "dt_yr\n9000.5\nNaN\n", "dt_yr\n0.0\n")
                write(joinpath(sdir, "steps_grid_nx65.csv"), bad)
                @test_throws ArgumentError VolatileTransportExport.write_steps_file(
                    sdir, steps_out
                )
            end
            rm(joinpath(sdir, "steps_grid_nx65.csv"))
            @test_throws ArgumentError VolatileTransportExport.write_steps_file(
                sdir, steps_out
            )

            @test VolatileTransportExport.run_export_cli(
                [out_rec];
                src_commit=commit,
                bench=bench,
                check_clean_tree=true,
                dirty_status=" M src/atmosphere.jl",
            ) == 1
            @test VolatileTransportExport.run_export_cli(["--bad-flag"]) == 2
            @test VolatileTransportExport.run_export_cli([
                "--accept-physics-change", "--suite", dir, out_rec
            ]) == 2
            @test_throws DomainError VolatileTransportExport.write_volatile_transport_record(
                ""; src_commit=commit, bench=bench
            )
            @test_throws DomainError VolatileTransportExport.write_volatile_transport_record(
                out_rec; src_commit="not_a_sha", bench=bench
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
            "validation_volatile_transport_light.svg",
            "validation_volatile_transport_dark.svg",
            "validation_volatile_dichotomy_light.svg",
            "validation_volatile_dichotomy_dark.svg",
        )
            p = joinpath(assets_dir, stem)
            @test isfile(p)
            @test 2_000 <= filesize(p) <= 10_000_000
            @test occursin(stem, scripts_readme)
        end
    end
end
