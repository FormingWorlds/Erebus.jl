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
        for bad in (0.0, -20.0, NaN, Inf)
            @test_throws DomainError VTV.make_volatile_case_config(; DTmax_K=bad)
        end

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
        shares = (
            "nx33" => 0.50,
            "nx65" => 0.25,
            "nx129" => 0.15,
            "r35" => 0.25,
            "r50" => 0.25,
            "r150" => 0.25,
            "r300" => 0.25,
        )
        ids = filter(startswith("esc_frac_total_"), VTV.suite_metric_ids())
        @test Set(ids) == Set("esc_frac_total_" * first(s) for s in shares)
        for (tag, share) in shares
            id = "esc_frac_total_$tag"
            ref, lim = VTV.suite_reference_value(id), VTV.metric_limit(id)
            @test isapprox(lim.atol, share * ref; rtol=1.0e-12)
            @test VTV.metric_passes(ref, ref, lim)
            @test !VTV.metric_passes(0.0, ref, lim) &&
                !VTV.metric_passes(2.0 * ref, ref, lim)
        end
        @test_throws ArgumentError VTV.escaped_share_limit("core_radius_nx65")
        @test_throws ArgumentError VTV.escaped_share_limit("esc_frac_total_r999")

        # The exporter writes no 1-D value that differs from the one behind the limit
        record(id, value, reference) = VolatileTransportExport.record_text(;
            id=VTV.SUITE_RECORD_ID,
            title="",
            citation="",
            comment="",
            src_commit="",
            config_sha256="",
            summary=Dict{String,Any}(),
            keys=String[],
            metrics=[(; id, case="grid_nx65", nx=65, value, reference)],
        )
        for id in ("esc_frac_total_nx65", "f_outgas_C_nx129")
            ref = VTV.suite_reference_value(id)
            @test only(TOML.parse(record(id, ref, ref))["metrics"])["status"] == "PASS"
            @test_throws ArgumentError record(id, ref, 0.9 * ref)
        end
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
        # The finest grid takes 200 equal steps. Its temperature limit stays on, and it cut none of them
        suite_case(tag) = only(filter(c -> c[1] == tag, VTV.SUITE_CASES))
        equal = VTV.suite_mo_config(suite_case("grid_nx129")).time
        @test equal.n_steps == 200
        @test isapprox([equal.dt_initial, equal.dt_longest], [2750.0, 2750.0]; rtol=1.0e-12)
        @test isapprox(equal.DTmax, 20.0; rtol=1.0e-12)
        run_yr = min(equal.endtime - equal.start_time, equal.n_steps * equal.dt_longest)
        @test isapprox(run_yr, 0.55e6; rtol=1.0e-12)
        @test length(VTV.steps_2d("grid_nx129")) == 200
        @test all(isapprox.(VTV.steps_2d("grid_nx129"), 2750.0; rtol=1.0e-6))
        # The other cases end by time. Half the longest step halves the temperature limit too
        whole, half = (
            VTV.suite_mo_config(suite_case(t)).time for t in ("grid_nx65", "dt_half_nx65")
        )
        @test isapprox([whole.dt_longest, whole.DTmax], [1.0e4, 20.0]; rtol=1.0e-12)
        @test isapprox([half.dt_longest, half.DTmax], [5.0e3, 10.0]; rtol=1.0e-12)
        @test whole.n_steps == half.n_steps == VTV.N_STEPS_CAP_CASE
        @test_throws ArgumentError VTV.suite_mo_config(suite_case("hyd_tf1p10"))
        # Equal steps without a limit of their own take the wide one, which cuts no step
        limit_K(; kw...) = VTV.make_volatile_case_config(; kw...).time.DTmax
        @test isapprox(limit_K(; fixed_steps=true), 2000.0; rtol=1.0e-12)
        @test isapprox(limit_K(; dt_yr=2.0e4), 20.0; rtol=1.0e-12)
        # A cut step of a run with equal steps is an error. 10,000 yr heat this body by 36 K
        cut = VTV.make_volatile_case_config(;
            Nx=17, fixed_steps=true, DTmax_K=20.0, n_steps=2
        )
        @test_throws ErrorException VTV.run_volatile_case_2d(cut; ref=:none)
        # Carbon in the gas grows with the number of steps, so its limit is a share of the 1-D value
        share(nx) =
            VTV.metric_limit("f_outgas_C_nx$nx").atol /
            VTV.suite_reference_value("f_outgas_C_nx$nx")
        @test isapprox(share(129), 0.0964; rtol=1.0e-12)
        @test share(129) < share(65) < share(33)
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
        # The water that the vents take is the water that the rock and the pores lose
        for r in (hyd_early, hyd_mid, hyd_late)
            @test isapprox(
                r.M_vent, r.M_water_init - r.M_water_retained; atol=1.0e-10 * r.M_water_init
            )
            @test r.energy_rel_error < 1.0e-9
        end
        # The freed water leaves the hot centre; if it stayed, it would fill 0.3 of the volume
        @test 0.0 < hyd_early.phi[1] < 0.1

        # Without a source the water starts at rest and stays: 26Al has decayed after 40 Myr
        still = VTV.solve_hydrous_venting_sphere_1d(; t_form_yr=4.0e7, Nr=160, eta=Inf)
        @test still.M_vent < 1.0e-9 * still.M_water_init
        # Its pressure is its weight under the gravity of the sphere, G M(r) / r^2
        X, phi = VTV.HYD_XW_INIT, VTV.HYD_PHI_INIT
        dry, wet = VTV.M_D_HYD, VTV.M_D_HYD + VTV.M_H2O_REF
        solid = (1.0 - X) * dry / VTV.RHO_SIL_REF + X * wet / VTV.RHO_W_HYD
        rock = ((1.0 - X) * dry + X * wet) / solid
        rho = (1.0 - phi) * rock + phi * VTV.RHO_FLUID_HYD
        slope = 4.0 * pi / 3.0 * VTV.G_GRAV_REF * rho * VTV.RHO_FLUID_HYD
        rest = 0.5 * slope .* (VTV.R_PLANET_CASE^2 .- still.r .^ 2)
        @test all(isapprox.(still.pf[1:100], rest[1:100]; rtol=2.0e-2))

        # Parts of the solver against exact solutions, for dry rock with open pores
        Nr, R = 160, 5.0e4
        volume = 4.0 * pi / 3.0 .* diff(range(0.0, R; length=Nr + 1) .^ 3)
        shells(phi, T) = VTV.HydrousShells(
            volume ./ VTV.V_DRY_HYD,
            zeros(Nr),
            volume .* phi ./ (1.0 - phi),
            fill(T, Nr),
            zeros(Nr),
        )
        k_rock, release, dt = 1.0e-14, 2.0e-14, 1.0e13
        function drain(phi, T, freed; extra=zeros(Nr), steps=30)
            s = shells(phi, T)
            geo = VTV._shell_geometry(s)
            s.pf .= VTV._rest_pressure_1d(geo, 10.0) .+ extra
            settings = (; k_rock, phi_init=phi, k_vent=1.0e-8, eta=Inf, vent_depth=1.0e3)
            local flow
            for _ in 1:steps
                flow = VTV._drain_shells!(
                    s, geo, freed * dt .* geo.volume, dt; settings..., P_vent=10.0
                )
            end
            return (; s.pf, flow.moved, flow.vented, geo)
        end
        for phi in (VTV.HYD_PHI_INIT, VTV.HYD_PHIMIN)
            fed, rest = drain(phi, 300.0, release), drain(phi, 300.0, 0.0)
            (; geo) = fed
            @test isapprox(fed.vented, release * dt * sum(geo.volume); rtol=1.0e-6)
            # A steady source drives the pressure eta s (r_out^2 - r^2) / (6 k) above that at r_out
            excess = fed.pf .- rest.pf
            exact =
                VTV.MU_FLUID_HYD * release / (6.0 * k_rock) .*
                (geo.rc[end]^2 .- geo.rc .^ 2)
            @test all(isapprox.((excess .- excess[end])[1:100], exact[1:100]; rtol=1.0e-2))
            @test abs(rest.vented) < 1.0e-6 * fed.vented
        end
        # No water leaves through a frozen shell, and at 273 K all pore water is still ice
        for T in (250.0, VTV.T_FREEZE_HYD)
            @test iszero(drain(VTV.HYD_PHI_INIT, T, release).vented)
        end
        thawed = drain(VTV.HYD_PHI_INIT, VTV.T_FREEZE_HYD + 0.01, release)
        @test isapprox(thawed.vented, release * dt * sum(thawed.geo.volume); rtol=1.0e-6)
        # Vents take no water in: rock that takes up water lowers the pressure of the outer shell
        dry = drain(VTV.HYD_PHI_INIT, 300.0, -0.01 * release)
        @test iszero(dry.vented) && dry.pf[end] < 0.0
        # The model has no rule for a shell that gives off more water than it holds, so it stops:
        # outwards and inwards, and below a frozen surface
        push_out, push_in = zeros(Nr), zeros(Nr)
        push_out[1:80] .= 1.0e7
        push_in[end] = 1.0e7
        for (T, extra) in ((300.0, push_out), (300.0, push_in), (250.0, push_in))
            @test_throws "more water than it holds" drain(
                VTV.HYD_PHIMIN, T, 0.0; extra, steps=1
            )
        end
        # A step that the heat balance cannot settle stops the model too
        @test_throws "did not converge" VTV.solve_hydrous_venting_sphere_1d(;
            Nr=8, t_form_yr=1.0e5, dt_yr=1.5e5, n_steps=1
        )
        # Dry rock has no bound water to lose
        bare = VTV.solve_hydrous_venting_sphere_1d(; t_form_yr=1.10e6, Nr=16, XW_init=0.0)
        @test all(iszero, bare.XW)
        @test isapprox(bare.f_water_retained, 1.0; atol=1.0e-12) &&
            bare.f_water_lost <= 1.0e-12
        # A share below the floor of the logarithm stays as it is, and no shell takes up water
        trace = VTV.solve_hydrous_venting_sphere_1d(;
            t_form_yr=1.10e6, Nr=16, XW_init=1.0e-12
        )
        @test all(<=(1.0e-12), trace.XW) &&
            isapprox(trace.f_water_retained, 1.0; rtol=1.0e-9)
        # The water that flows in stores in the pores of a frozen shell
        pulse = zeros(Nr)
        pulse[end] = 100.0
        frozen = drain(VTV.HYD_PHI_INIT, 250.0, 0.0; extra=pulse, steps=1)
        rest = VTV._rest_pressure_1d(frozen.geo, 10.0)
        stored =
            VTV.HYD_PHI_INIT *
            (VTV.BETA_SOLID_HYD + VTV.BETA_FLUID_HYD) *
            frozen.geo.volume[end] *
            (frozen.pf[end] - rest[end] - pulse[end])
        @test frozen.moved[end] < 0.0 && isapprox(stored, frozen.moved[end]; rtol=1.0e-6)
        # Water at rest stays at rest, however well the rock conducts
        calm = VTV.solve_hydrous_venting_sphere_1d(;
            t_form_yr=1.10e6,
            XW_init=0.0,
            phi_init=VTV.HYD_PHIMIN,
            k_rock=1.0e-9,
            eta=Inf,
            n_steps=1,
        )
        @test calm.M_vent < 1.0e-12 * calm.M_water_init
        # In 1 long step a steady source of heat gives T - T_surface = q (R^2 - r^2) / (6 k)
        s = shells(VTV.HYD_PHI_INIT, 250.0)
        geo, q = VTV._shell_geometry(s), 1.0e-7
        k = VTV._bruggeman_k_1d(VTV.K_ROCK_REF, VTV.K_FLUID_HYD, VTV.HYD_PHI_INIT)
        VTV._heat_shells!(s, geo, q .* geo.volume, 1.0e22)
        warm = VTV.T_AMB_CASE .+ q / (6.0 * k) .* (geo.rf[end]^2 .- geo.rc .^ 2)
        @test all(isapprox.(s.T, warm; atol=0.01))

        # The vented mass changes with the grid (see the known limit on the page), its budget not
        for Nx in (17, 25)
            hyd_2d = VTV.run_hydrous_venting_case_2d(
                VTV.make_hydrous_venting_config(; Nx, duration_yr=60_000.0, n_steps=40)
            )
            @test 0.0 <= hyd_2d.water_drift <= VTV.HYDROUS_WATER_DRIFT_LIMIT
            @test isapprox(
                hyd_2d.T_centre, hyd_2d.T_centre_ref; atol=VTV.HYD_CENTRE_TFINAL_ATOL
            )
            @test 0.90 <= hyd_2d.f_water_retained <= 1.0001
            # No pore reaches the smallest porosity in this time
            @test iszero(hyd_2d.M_water_added)
            # The atmosphere holds the water that left the markers
            @test hyd_2d.M_vent_esc > 1.0e-6 * hyd_2d.ref_1d.M_water_init
            @test isapprox(hyd_2d.M_vent_esc, hyd_2d.M_rock_loss; rtol=1.0e-3)
        end

        # A run that ends late, while the rock loses water: the differences to the 1-D sphere are
        # the ones at the time of the last step
        due = 4.42e5
        late = VTV.run_hydrous_venting_case_2d(
            VTV.make_hydrous_venting_config(; Nx=17, t_form_yr=1.10e6, duration_yr=due)
        )
        n = round(Int, due / VTV.HYD_DT_YR)
        at_last = VTV.solve_hydrous_venting_sphere_1d(;
            t_form_yr=1.10e6, dt_yr=late.t_last_yr / n, n_steps=n, vent_depth=1.5 * late.dx
        )
        @test due + 1.0e3 < late.t_last_yr < due + VTV.HYD_DT_YR
        @test 2.0e-3 < late.f_water_retained - late.f_water_retained_last < 0.05
        # The rock has lost water by then, in the 2-D body as in the 1-D sphere
        @test late.f_water_retained_last < 0.99
        @test abs(late.f_water_retained_last - at_last.f_water_retained) < 0.1
        @test isapprox(
            late.f_water_retained - late.f_water_retained_ref,
            late.f_water_retained_last - at_last.f_water_retained;
            atol=1.0e-12,
        )
        @test isapprox(
            late.T_centre - late.T_centre_ref,
            late.T_centre_last - at_last.T[1];
            atol=1.0e-9,
        )
        @test isapprox(late.M_vent_ref, at_last.M_vent; rtol=1.0e-12)
        # Rock without bound water has none to lose
        bare_2d = VTV.run_hydrous_venting_case_2d(
            VTV.make_hydrous_venting_config(;
                Nx=17, XW_init=0.0, duration_yr=15_000.0, n_steps=5
            ),
        )
        @test isapprox(bare_2d.f_water_retained, 1.0; atol=1.0e-12) &&
            abs(bare_2d.f_water_lost) < 1.0e-12
        # Bound water that appears in dry rock is no share of the start
        @test isapprox(VTV.bound_water_share(0.0, 0.0), 1.0; atol=1.0e-15)
        @test isapprox(VTV.bound_water_share(4.0, 3.0), 0.75; atol=1.0e-15)
        for none in (0.0, -0.0)
            share = VTV.bound_water_share(none, 1.8e6)
            @test isinf(share) && !signbit(share)
        end
        for (m_start, m_end) in ((-1.0, -0.8), (4.0, -1.0), (Inf, 5.0), (4.0, NaN))
            @test_throws DomainError VTV.bound_water_share(m_start, m_end)
        end
    end

    @testset "The cold shell of each warm hydrous body has at least 4 cells" begin
        # The shell keeps its bound water. A shell of 2 cells gives the body of 1.10 Myr too much
        cells = Dict(
            tag =>
                VTV.cold_shell_thickness(
                    VTV.suite_reference_value("hyd_f_bound_H2O_$(tag[5:end])"), rp
                ) * (nx - 1) / lbox for
            (tag, kind, nx, rp, lbox) in VTV.SUITE_CASES if kind === :hyd
        )
        @test length(cells) == 5 && all(>=(4.0), values(cells))
        @test isapprox(cells["hyd_tf1p10"], 4.5; atol=0.1)
        @test isapprox(cells["hyd_tf1p35"], 5.4; atol=0.1)
        # With all its bound water left the shell reaches the centre, with none left it has no thickness
        @test isapprox(VTV.cold_shell_thickness(1.0, 5.0e4), 5.0e4; rtol=1.0e-12)
        @test isapprox(VTV.cold_shell_thickness(0.0, 5.0e4), 0.0; atol=1.0e-9)
        # A shell from 0.6 to 1 of the radius holds 1 - 0.6^3 of a sphere, and 1 - 0.6^2 of a disk
        @test isapprox(VTV.cold_shell_thickness(0.784, 5.0e4), 2.0e4; rtol=1.0e-12)
        bad_share = ((-0.1, 5.0e4), (1.1, 5.0e4), (NaN, 5.0e4))
        bad_radius = ((0.5, 0.0), (0.5, -5.0e4), (0.5, NaN), (0.5, Inf))
        for (share, radius) in (bad_share..., bad_radius...)
            @test_throws DomainError VTV.cold_shell_thickness(share, radius)
        end
    end

    @testset "The 33-node body can supply its water loss above the porosity limit" begin
        r = VTV.run_hydrous_venting_case_2d(
            VTV.make_hydrous_venting_config(; Nx=33, t_form_yr=1.10e6, duration_yr=1.05e6)
        )
        # The hot interior releases water, but the outer shell retains some in minerals.
        @test 0.1 < r.f_water_retained < 0.9
        @test r.M_vent_esc > 0.1 * r.ref_1d.M_water_init
        @test 0.0 <= r.water_drift <= 1.0e-12
        @test abs(r.water_added_share) <= 1.0e-12
    end

    @testset "Hydrous sweep: water that the smallest porosity adds is no drift" begin
        # Rock that starts at the smallest porosity has no water to give, so its vents take water
        # that the porosity limit adds
        r = VTV.run_hydrous_venting_case_2d(
            VTV.make_hydrous_venting_config(;
                Nx=17, t_form_yr=1.10e6, phi_init=VTV.HYD_PHIMIN, duration_yr=60_000.0
            ),
        )
        drift, added = VTV.metric_limit.((
            "hyd_water_drift_tf1p10", "hyd_water_added_tf1p10"
        ))
        @test 1.0e-6 < r.water_added_share < 1.0e-4
        @test isapprox(r.M_water_added, r.M_vent_esc; rtol=1.0e-6)
        @test VTV.metric_passes(r.water_drift, 0.0, drift)
        @test VTV.metric_passes(r.water_added_share, 0.0, added)

        cfg = VTV.make_hydrous_venting_config(; Nx=17)
        st = mktempdir() do dir
            st0, _, _, tel, _ = Erebus.init_simulation(cfg; output_path=dir)
            tel !== nothing && close(tel)
            return st0
        end
        core, acc = st.markers.core, st.accumulators
        budget() = VTV.hydrous_water_budget(st)
        start = budget()
        @test iszero(start.added)
        @test start.total > start.bnd > start.por > 0.0
        @test isapprox(start.total, VTV.HYD_WATER_START_KG; rtol=0.02)
        # Add water to the atmosphere alone and check that the total rises by the same mass.
        gas = 1.0e-3 * start.por
        acc.M_atm_total += gas
        @test isapprox(budget().total - start.total, gas; rtol=1.0e-9)
        acc.M_atm_total -= gas
        # All rock markers lose 1e-10 of their rock and water: a leak
        rock = copy(core.n_rock_m)
        core.n_rock_m .= rock .* (1.0 - 1.0e-10)
        leak = VTV.hydrous_water_drift(start, budget())
        @test isapprox(leak, 1.0e-10; rtol=1.0e-3)
        @test !VTV.metric_passes(leak, 0.0, drift)
        # They gain 1e-3: a drift, until the porosity limits report this water
        core.n_rock_m .= rock .* (1.0 + 1.0e-3)
        @test isapprox(VTV.hydrous_water_drift(start, budget()), 1.0e-3; rtol=1.0e-9)
        grown(x) = (; acc.water_budget..., cutoff=x * start.total)
        acc.water_budget = grown(1.0e-3)
        @test VTV.hydrous_water_drift(start, budget()) < 1.0e-12
        @test isapprox(VTV.hydrous_water_added(start, budget()), 1.0e-3; rtol=1.0e-12)
        # More than a tenth of the limit of the bound water is too much
        bound = VTV.metric_limit("hyd_f_bound_H2O_tf1p35").atol
        @test isapprox(bound, 0.055; rtol=1.0e-12)
        @test isapprox(added.atol, bound / 10.0; rtol=1.0e-12)
        @test isapprox(added.atol, 5.5e-3; rtol=1.0e-12)
        @test isapprox(drift.atol, 1.0e-12; rtol=1.0e-12)
        @test isapprox(cfg.poroelasticity.phimin, 0.015; rtol=1.0e-12)
        kg = VTV.metric_limit("hyd_water_added_kg_tf1p10")
        @test VTV.metric_passes(5.4e-3 * VTV.HYD_WATER_START_KG, 0.0, kg)
        @test !VTV.metric_passes(5.6e-3 * VTV.HYD_WATER_START_KG, 0.0, kg)
        acc.water_budget = grown(0.11 * bound)
        @test !VTV.metric_passes(VTV.hydrous_water_added(start, budget()), 0.0, added)
        for bad in (0.0, NaN, Inf)
            empty = (; start..., total=bad)
            @test_throws DomainError VTV.hydrous_water_drift(empty, start)
            @test_throws DomainError VTV.hydrous_water_added(empty, start)
        end
    end

    @testset "Hydrous sweep: a leak of 1e-10 of the water breaks the limit of its drift" begin
        cfg = VTV.make_hydrous_venting_config(; Nx=17)
        st = mktempdir() do dir
            st0, _, _, tel, _ = Erebus.init_simulation(cfg; output_path=dir)
            tel !== nothing && close(tel)
            return st0
        end
        start = VTV.hydrous_water_budget(st)
        lim = VTV.metric_limit("hyd_water_drift_tf1p10")
        @test VTV.metric_passes(
            VTV.hydrous_water_drift(start, VTV.hydrous_water_budget(st)), 0.0, lim
        )
        @test VTV.metric_passes(1.0e-12, 0.0, lim)
        @test !VTV.metric_passes(nextfloat(1.0e-12), 0.0, lim)
        # The gas adds to the total until we subtract the same mass
        core = st.markers.core
        moved = 1.0e-3 * start.por
        st.accumulators.M_atm_total += moved
        with_gas = VTV.hydrous_water_budget(st)
        @test isapprox(with_gas.out, moved; rtol=1.0e-12)
        @test isapprox(with_gas.total - start.total, moved; rtol=1.0e-9)
        st.accumulators.M_atm_total -= moved
        # All rock markers lose 1e-10 of their rock and water
        core.n_rock_m .*= 1.0 - 1.0e-10
        leak = VTV.hydrous_water_drift(start, VTV.hydrous_water_budget(st))
        @test isapprox(leak, 1.0e-10; rtol=1.0e-3)
        @test !VTV.metric_passes(leak, 0.0, lim)
        @test_throws DomainError VTV.hydrous_water_drift((; total=0.0), start)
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
        for tf_lbl in ("1p10", "1p35", "1p65", "2p10", "3p00")
            @test isapprox(
                smap["hyd_centre_t_final_tf$(tf_lbl)"],
                sref["hyd_centre_t_final_tf$(tf_lbl)"];
                atol=15.0,
            )
        end

        # The centre of each hydrous body meets its limit, as the 1-D model moves the freed water too.
        # Only the bound water of the earliest body misses, by the thickness of its cold outer shell
        shell = filter(m -> startswith(m["id"], "hyd_"), known)
        @test [m["id"] for m in shell] == ["hyd_f_bound_H2O_tf1p10"]
        @test all(m -> occursin("outer shell", m["known_failure"]), shell)
        cold = "mo_f_core_C_tf0p42"
        @test cold in [m["id"] for m in missed]
        mktempdir() do dir
            for (id, changes, needle) in (
                (cold, ["status" => "PASS"], "expected 'KNOWN FAIL'"),
                (cold, ["value" => sref[cold]], "meets its limit again"),
                (cold, ["known_failure" => "Another reason."], "without its reason"),
                (cold, ["value" => NaN], "not the value that the reason"),
                (cold, ["value" => 0.494], "not the value that the reason"),
                (
                    "hyd_water_drift_tf1p35",
                    ["value" => 1.0e-10],
                    "fails comparison 'le_atol'",
                ),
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

        # A known failure is expected to miss its limit, so broken numbers must not count as a miss
        check_raw(raw) = VTV.PSV.validate_record_dict(raw; check_doc_sync=false)
        metric_of(raw, id) = only(filter(x -> x["id"] == id, raw["metrics"]))
        @test check_raw(TOML.parsefile(VT_SUITE_RECORD)) == (true, String[])
        cool = "hyd_centre_t_final_tf1p35"
        for (id, changes, needle) in (
            (cold, ["reference" => NaN], "non-finite reference"),
            (cold, ["atol" => NaN], "invalid tolerance"),
            (cold, ["atol" => -15.0], "invalid tolerance"),
            (cold, ["atol" => 0.0], "without a tolerance"),
            (cold, ["rtol" => NaN], "invalid tolerance"),
            (cold, ["rtol" => -0.1], "invalid tolerance"),
            (cold, ["comparison" => "le_atol", "reference" => 0.0], "expected 'isapprox'"),
            (cool, ["rtol" => Inf], "invalid tolerance"),
            (cool, ["value" => Inf, "reference" => Inf], "non-finite reference"),
            (cool, ["known_failure" => "A reason."], "not in KNOWN_FAILURES"),
        )
            raw = TOML.parsefile(VT_SUITE_RECORD)
            merge!(metric_of(raw, id), Dict{String,Any}(changes))
            ok_d, errs_d = check_raw(raw)
            @test !ok_d
            @test any(e -> occursin(id, e) && occursin(needle, e), errs_d)
        end
        raw_cut = TOML.parsefile(VT_SUITE_RECORD)
        filter!(m -> m["id"] != cold, raw_cut["metrics"])
        ok_cut, errs_cut = check_raw(raw_cut)
        @test !ok_cut
        @test any(e -> occursin("Known failure '$cold' is missing", e), errs_cut)

        # The live run of the earliest hydrous body has 65 nodes, the suite case 129. On 65 nodes its
        # cold shell is almost 1 cell too thick, and the bound water misses the limit
        _, _, _, rp, lbox, tf_myr, dt_yr, nst = only(
            filter(c -> c[1] == "hyd_tf1p10", VTV.SUITE_CASES)
        )
        nx = VTV.NX_REFERENCE
        duration_yr = nst * dt_yr
        live = VTV.run_hydrous_venting_case_2d(
            VTV.make_hydrous_venting_config(;
                Nx=nx, R_p=rp, L_box=lbox, t_form_yr=tf_myr * 1.0e6, dt_yr, duration_yr
            ),
        )
        bound_id = "hyd_f_bound_H2O_tf1p10"
        retained = live.f_water_retained
        shell_cells(share) = VTV.cold_shell_thickness(share, rp) * (nx - 1) / lbox
        @test 0.8 < shell_cells(retained) - shell_cells(sref[bound_id]) < 1.0
        @test !VTV.metric_passes(retained, sref[bound_id], VTV.metric_limit(bound_id))
        for (id, value) in (
            ("hyd_centre_t_final_tf1p10", live.T_centre),
            ("hyd_water_added_tf1p10", live.water_added_share),
            ("hyd_water_added_kg_tf1p10", live.M_water_added),
            ("hyd_water_drift_tf1p10", live.water_drift),
        )
            @test VTV.metric_passes(value, sref[id], VTV.metric_limit(id))
        end

        # Escape body-radius sweep Rp in {35, 50, 150, 300} km: larger bodies retain heavier atmosphere
        @test smap["esc_frac_total_r35"] >
            smap["esc_frac_total_r50"] >
            smap["esc_frac_total_r150"] >
            smap["esc_frac_total_r300"]

        # The exporter writes any reason as valid TOML
        for reason in ("The \"hot\" centre", raw"a path\to\nowhere", "2 lines\nof text")
            line = VolatileTransportExport.known_failure_line(reason)
            @test TOML.parse(line) == Dict("known_failure" => reason)
            @test count(==('\n'), line) == 1
        end

        # Exporter CLI tamper/dirty-tree/NaN/bad-flag guards
        mktempdir() do dir
            commit = repeat("b", 40)
            out_rec = joinpath(dir, "volatile_transport_out.toml")
            @test VolatileTransportExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bench, check_clean_tree=false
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
                added = if startswith(tag, "hyd_")
                    smap["hyd_water_added_$(replace(tag, "hyd_" => ""))"]
                else
                    NaN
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
                        added,
                        added * VTV.HYD_WATER_START_KG,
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
