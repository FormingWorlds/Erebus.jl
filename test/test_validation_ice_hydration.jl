using Test
using TOML
using StaticArrays
using Logging
using Erebus

isdefined(@__MODULE__, :IceHydrationValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_hydration.jl"))
isdefined(@__MODULE__, :run_validation_cli) ||
    include(joinpath(@__DIR__, "..", "tools", "check_validation.jl"))
isdefined(@__MODULE__, :IceHydrationExport) ||
    include(joinpath(@__DIR__, "..", "tools", "export_validation_ice_hydration.jl"))

const IHV = IceHydrationValidation
const IH_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "ice_hydration.toml")
)
const IH_SUITE_RECORD = normpath(
    joinpath(@__DIR__, "..", "benchmarks", "records", "ice_hydration_suite.toml")
)

@testset "Ice, Hydration, and Dehydration Validation" begin
    ref_nom_1d = IHV.hydrous_reference_solution()
    ref_arr_1d = IHV.arrhenius_reference_solution()

    @testset "0-D analytical plateaus, exothermic jump and parcel conservation" begin
        # Active 273 K ice-melting band, 1-step jumps, and short-step kinetic activation in 2-D Erebus
        ab = IHV.erebus_active_band_checks()
        @test 274.0 <= ab.t_ice_peak_K <= 278.5
        @test 0.0 <= ab.ice_band_energy_res <= 2.0e-4
        @test 0.30 <= ab.ice_omitted_energy_res <= 1.0
        @test 0.0 <= ab.dT_kin_mode2_280_K <= 1.0
        @test isapprox(ab.xw_kin_mode2_280, ab.xw_kin_mode2_280_1d; rtol=5.0e-2)
        @test 250.0 <= ab.dT_kin_mode2_310_K <= 300.0
        @test 250.0 <= ab.dT_kin_mode9_280_K <= 300.0

        # 273 K pore-ice fusion enthalpy balance against supplied 26Al heat and exact duration
        p_ice_2 = IHV.zero_d_ice_plateau_check(;
            phi_init=0.35, t_form_yr=1.15e6, dT_ice=2.0
        )
        p_ice_6 = IHV.zero_d_ice_plateau_check(;
            phi_init=0.35, t_form_yr=1.15e6, dT_ice=6.0
        )
        @test isapprox(p_ice_2.duration_exact_yr, 39950.0; atol=15.0)
        @test isapprox(p_ice_6.duration_exact_yr, 44712.0; atol=15.0)
        for p_ice in (p_ice_2, p_ice_6)
            @test isapprox(p_ice.absorbed_ice_enthalpy, 1.167425e8; rtol=1.0e-13)
            @test 0.0 <= p_ice.energy_balance_rel_err <= 1.0e-12
            @test isapprox(p_ice.duration_num_yr, p_ice.duration_exact_yr; rtol=2.5e-2)
        end

        # Exothermic serpentinization jump on both step-start-volume and RV-scaled conventions
        j_rich = IHV.zero_d_hydration_jump_check(; phi_init=0.35, T_start=279.5)
        j_lim = IHV.zero_d_hydration_jump_check(; phi_init=0.20, T_start=279.5)
        @test isapprox(j_rich.dT_stoich_K, 284.55; atol=0.02)
        @test isapprox(j_lim.dT_stoich_K, 183.51; atol=0.02)
        @test isapprox(j_rich.dT_exact_K, 291.29; atol=0.02)
        @test isapprox(j_lim.dT_exact_K, 186.19; atol=0.02)
        @test isapprox(j_rich.dT_num_K, j_rich.dT_exact_K; atol=1.5)
        @test isapprox(j_lim.dT_num_K, j_lim.dT_exact_K; atol=1.5)
        @test j_rich.dT_stoich_K - 2.0 <= ab.dT_rich_2d_K <= j_rich.dT_exact_K + 2.5
        @test j_lim.dT_stoich_K - 2.0 <= ab.dT_lim_2d_K <= j_lim.dT_exact_K + 2.5
        @test isapprox(ab.dT_rich_2d_K, j_rich.dT_num_K; atol=2.5)
        @test isapprox(ab.dT_lim_2d_K, j_lim.dT_num_K; atol=2.5)
        @test isapprox(j_rich.xw_final, j_rich.xw_exact; rtol=1.0e-12)
        @test isapprox(j_rich.phi_final, 0.02868; atol=2.0e-5)
        @test isapprox(j_lim.xw_final, 0.50438; atol=2.0e-5)
        @test isapprox(j_lim.phi_final, 1.0e-4; atol=1.0e-7)
        @test isapprox(j_rich.rv_final, 1.02371; atol=2.0e-5)

        # 773 K univariant serpentine dehydration equilibrium temperature and plateau duration
        Teq_0 = IHV.dehydration_equilibrium_T_1d(0.0)
        Teq_2MPa = IHV.dehydration_equilibrium_T_1d(2.2e6)
        @test isapprox(Teq_0, 773.0; rtol=1.0e-14)
        @test isapprox(Teq_2MPa - Teq_0, 0.038; atol=0.002)

        p_deh = IHV.zero_d_dehydration_plateau_check(; phi_init=0.35, t_start_yr=1.55e6)
        @test isapprox(p_deh.duration_exact_yr, 500434.0; atol=20.0)
        @test isapprox(p_deh.duration_num_yr, p_deh.duration_exact_yr; rtol=1.5e-2)
        @test 771.0 <= p_deh.t_mean_plateau_K <= 776.0

        # 4-shell 850 K boundary cycle: H2O, silicate, hydrated-midpoint and final 26Al conservation
        cons = IHV.zero_d_cycle_conservation_check(; phi_init=0.35)
        @test cons.h2o_rel_drift <= 1.0e-13
        @test cons.silicate_rel_drift <= 1.0e-13
        @test cons.al26_power_mid_rel_drift <= 1.0e-13
        @test cons.al26_power_rel_drift <= 1.0e-13
        @test cons.step_energy_rel_residual <= 1.0e-5
        @test 0.999 <= cons.xw_mid_hydrated <= 1.0
        @test 0.0 <= cons.xw_final <= 2.0e-4
        @test isapprox(cons.phi_final, 0.35; atol=1.0e-4)
        @test isapprox(cons.T_final_K, 1028.8; atol=2.0)
    end

    @testset "1-D reference constitutive laws, literal guards and domain contracts" begin
        cfg_nom = IHV.make_hydrous_case_config()
        cfg_arr = IHV.make_arrhenius_case_config()
        @test first(IHV.check_reference_literals_match_config(cfg_nom))
        @test first(IHV.check_reference_literals_match_config(cfg_arr))
        @test IHV.MAX_PICARD_ITERS_1D == 200
        @test isapprox(IHV._mean((2.0, 4.0, 6.0)), 4.0; rtol=1.0e-14)
        @test isapprox(IHV._median((9.0, 1.0, 5.0)), 5.0; rtol=1.0e-14)
        @test isapprox(IHV._median((9.0, 1.0, 5.0, 3.0)), 4.0; rtol=1.0e-14)
        @test_throws DomainError IHV._mean(Float64[])
        @test_throws DomainError IHV._median(Float64[])

        # Documented stoichiometric threshold, Bruggeman conductivity, tolerances, and 1-D pins
        phi_stoich = IHV.V_H2O_REF / (IHV.V_D_REF + IHV.V_H2O_REF)
        @test isapprox(phi_stoich, 0.331288; atol=1.0e-6)
        @test isapprox(IHV.ktotal_bruggeman_1d(3.0, 2.0, 0.35), 2.6200; atol=1.0e-4)
        @test isapprox(IHV.anhydrous_silicate_vol_fraction_1d(1.0), 0.68504; atol=1.0e-5)
        @test isapprox(ref_nom_1d.T[1], 874.46; atol=0.02)
        @test isapprox(ref_nom_1d.r_dry * 1.0e-3, 41.81; atol=0.01)
        @test isapprox(ref_nom_1d.r_hyd * 1.0e-3, 49.59; atol=0.01)
        @test isapprox(ref_nom_1d.rf[end] * 1.0e-3, 49.85; atol=0.01)
        @test isapprox((ref_nom_1d.rf[end] - ref_nom_1d.r_hyd) * 1.0e-3, 0.25; atol=0.01)
        @test isapprox(ref_nom_1d.ice_plateau_yr, 48000.0; atol=1.0e-9)
        @test isapprox(ref_nom_1d.dehyd_plateau_yr, 558000.0; atol=1.0e-9)
        @test isapprox(ref_arr_1d.T[1], 921.55; atol=0.02)
        @test isapprox(ref_arr_1d.ice_plateau_yr, 30000.0; atol=1.0e-9)
        @test isapprox(ref_arr_1d.dehyd_plateau_yr, 354000.0; atol=1.0e-9)
        @test isapprox(maximum(ref_arr_1d.xw), 0.5044; atol=1.0e-4)
        @test isapprox(IHV.WATER_DRIFT_LIMIT, 2.5e-4; rtol=1.0e-14)
        @test isapprox(IHV.TC_REL_L2_LIMIT, 0.01; rtol=1.0e-14)
        @test isapprox(IHV.TC_REL_L2_LIMIT_NX129, 0.001; rtol=1.0e-14)
        for prefix in ("tc_rel_l2_", "arr_tc_rel_l2_")
            @test IHV.metric_passes(prefix * "nx65", 0.009, 0.0)
            @test IHV.metric_passes(prefix * "nx129", 0.001, 0.0)
            @test !IHV.metric_passes(prefix * "nx129", nextfloat(0.001), 0.0)
        end
        @test isapprox(IHV.ICE_PLATEAU_ATOL_YR, 6000.0; rtol=1.0e-14)
        # A reaction jump that comes 1 step too early fails the limit of the trajectory
        for (ref, early_error) in ((ref_nom_1d, 0.0363), (ref_arr_1d, 0.0234))
            T = ref.T_c_hist
            jump = argmax(diff(T))
            early = copy(T)
            early[jump] = T[jump + 1]
            l2 = sqrt(sum(abs2, early .- T) / sum(abs2, T .- IHV.T_SPACE_CASE))
            @test isapprox(l2, early_error; atol=1.0e-4)
            @test l2 > 2.0 * IHV.TC_REL_L2_LIMIT
        end
        @test isapprox(IHV.DEHYD_PLATEAU_ATOL_YR_NX65, 60000.0; rtol=1.0e-14)
        @test isapprox(IHV.DEHYD_PLATEAU_ATOL_YR_NX129, 48000.0; rtol=1.0e-14)

        # A change of any limit of the suite metrics changes the digest of the suite record
        limits = filter(
            n -> occursin(r"_(LIMIT|ATOL)(_|$)", String(n)), names(IHV; all=true)
        )
        @test issubset(
            (:TC_REL_L2_LIMIT, :TC_REL_L2_LIMIT_NX129, :CENTRE_TFINAL_ATOL_NX129), limits
        )
        # The replay bounds belong to the rerun of the 65-node record, not to a suite metric
        @test isempty(setdiff(limits, IHV.SUITE_HASHED_CONSTANTS, (:REPLAY_ATOL_BOUNDS,)))
        wider = 2.0 * IHV.TC_REL_L2_LIMIT_NX129
        @test IHV.suite_config_text(; TC_REL_L2_LIMIT_NX129=IHV.TC_REL_L2_LIMIT_NX129) ==
            IHV.suite_config_text()
        @test IHV.suite_config_text(; TC_REL_L2_LIMIT_NX129=wider) !=
            IHV.suite_config_text()
        @test_throws ArgumentError IHV.suite_config_text(; NO_SUCH_LIMIT=wider)

        # Canonical SHA-256 covers all SimulationConfig sections (including hydrothermal, accretion, output)
        _replace_sec(c, s::Symbol, v) = Erebus.SimulationConfig(;
            (
                k => (k === s ? v : getfield(c, k)) for
                k in fieldnames(Erebus.SimulationConfig)
            )...,
        )
        sha_nom = IHV.canonical_config_sha256(cfg_nom)
        cfg_hyd = _replace_sec(
            cfg_nom, :hydrothermal, Erebus.HydrothermalConfig(; active=true)
        )
        cfg_acc = _replace_sec(cfg_nom, :accretion, Erebus.AccretionConfig(; active=true))
        cfg_out = _replace_sec(cfg_nom, :output, Erebus.OutputConfig(; telemetrystep=5))
        @test IHV.canonical_config_sha256(cfg_hyd) != sha_nom
        @test IHV.canonical_config_sha256(cfg_acc) != sha_nom
        @test IHV.canonical_config_sha256(cfg_out) != sha_nom

        # Suite case configs match canonical constructors
        @test IHV.canonical_config_sha256(IHV.suite_case_config(IHV.SUITE_CASES[1])) ==
            IHV.canonical_config_sha256(IHV.make_hydrous_case_config(; Nx=129))
        @test IHV.canonical_config_sha256(IHV.suite_case_config(IHV.SUITE_CASES[2])) ==
            IHV.canonical_config_sha256(IHV.make_arrhenius_case_config(; Nx=65))
        @test IHV.canonical_config_sha256(IHV.suite_case_config(IHV.SUITE_CASES[3])) ==
            IHV.canonical_config_sha256(IHV.make_arrhenius_case_config(; Nx=129))

        # Perturbing guarded parameters must fail check_reference_literals_match_config
        for kw in (
            (; L_ice=2.0e5),
            (; rho_ice=917.0),
            (; delta_H=40000.0),
            (; dT_ice=2.0),
            (; dT_dehydration=25.0),
            (; dtr_hyd_yr=500.0),
        )
            @test !first(
                IHV.check_reference_literals_match_config(
                    IHV.make_hydrous_case_config(; kw...)
                ),
            )
        end

        # Pointwise Bruggeman conductivity parity against Erebus.ktotal and model discrimination
        for phi in (0.0, 0.03, 0.20, 0.35, 0.60, 1.0)
            k_1d = IHV.ktotal_bruggeman_1d(3.0, 2.0, phi)
            k_er = Erebus.ktotal(3.0, 2.0, phi)
            @test isapprox(k_1d, k_er; rtol=1.0e-14, atol=0.0)
        end
        k_35 = IHV.ktotal_bruggeman_1d(3.0, 2.0, 0.35)
        k_lin = 0.65 * 3.0 + 0.35 * 2.0
        k_harm = inv(0.65 / 3.0 + 0.35 / 2.0)
        @test isapprox(k_harm, 2.5532; atol=1.0e-4)
        @test k_harm + 0.04 < k_35 < k_lin - 0.02
        @test_throws DomainError IHV.ktotal_bruggeman_1d(-1.0, 2.0, 0.35)
        @test_throws DomainError IHV.ktotal_bruggeman_1d(3.0, 2.0, 1.1)

        # Pointwise radiogenic heating parity across dry porous rock and hydrated serpentine
        for (phi_v, xw_v) in ((0.35, 0.0), (0.0289, 0.9999), (0.20, 0.50))
            cfg_hr = IHV.make_hydrous_case_config(; Nx=17, n_steps=1)
            st_hr, c_hr, _ = IHV._init_state(cfg_hr)
            rock = findall(<(3), st_hr.markers.core.tm)
            st_hr.markers.core.phim[rock] .= phi_v
            st_hr.markers.core.XWsolidm0[rock] .= xw_v
            Erebus.radiogenic_heating!(st_hr, c_hr, cfg_hr)
            hr_1d = IHV.radiogenic_heating_1d(st_hr.timesum, st_hr.dt, phi_v, xw_v)
            @test isapprox(st_hr.markers.core.hrtotalm[rock[1]], hr_1d; rtol=1.0e-12)
            @test 1.0e-5 <= hr_1d <= 5.0e-4
        end
        hr_scaled = IHV.radiogenic_heating_1d(4.0e13, 1.5e11, 0.0289, 1.0; scale_xw=true)
        hr_unscaled = IHV.radiogenic_heating_1d(4.0e13, 1.5e11, 0.0289, 1.0; scale_xw=false)
        @test isapprox(hr_unscaled / hr_scaled, 1.45977; atol=1.0e-4)
        @test_throws DomainError IHV.radiogenic_heating_1d(-1.0, 1.0, 0.35, 0.0)
        @test_throws DomainError IHV.radiogenic_heating_1d(0.0, 1.0, 0.35, 1.5)

        # Pointwise Gibbs free energy, water-supply cap, equilibrium T, and kinetic timescale parity
        rcfg_nom = cfg_nom.reaction
        rcfg_arr = cfg_arr.reaction
        rcfg_ss = IHV.make_hydrous_case_config(; equilibrium_mode=:solid_solution).reaction
        for pf_v in (0.0, 1.0e6, 5.0e6)
            @test isapprox(
                IHV.dehydration_equilibrium_T_1d(pf_v),
                Erebus._dehydration_equilibrium_temperature(
                    rcfg_nom.delta_H, rcfg_nom.delta_S, pf_v
                );
                rtol=1.0e-14,
            )
        end
        for (T_g, xw_g) in ((320.0, 0.25), (775.0, 0.80))
            dG_uni = Erebus.compute_gibbs_free_energy(
                T_g, 1.5e6, 1.0 - xw_g, xw_g, 0.0, 1.0; cfg=rcfg_nom
            )
            Teq_g = IHV.dehydration_equilibrium_T_1d(1.5e6)
            dG0_1d = IHV.R_GAS_REF * T_g * (4.0 * (Teq_g - T_g) / IHV.DT_DEHYD_CASE)
            @test isapprox(
                dG_uni,
                dG0_1d + IHV.R_GAS_REF * T_g * log((1.0 - xw_g) / xw_g);
                rtol=1.0e-13,
            )
            dG_ss = Erebus.compute_gibbs_free_energy(
                T_g, 1.5e6, 1.0 - xw_g, xw_g, 0.0, 1.0; cfg=rcfg_ss
            )
            dG0_ss_1d = IHV.DELTA_H_CASE - T_g * IHV.DELTA_S_CASE + 1.5e6 * IHV.DV_WD_REF
            @test isapprox(
                dG_ss,
                dG0_ss_1d + IHV.R_GAS_REF * T_g * log((1.0 - xw_g) / xw_g);
                rtol=1.0e-13,
            )
        end
        xf_20 = 0.20 * IHV.V_D_REF / (0.80 * IHV.V_H2O_REF + 0.20 * IHV.V_D_REF)
        @test isapprox(
            IHV.max_wet_fraction_1d(1.0e-4, xf_20, 1.0 - xf_20, 0.20), 0.50438; atol=2.0e-5
        )
        time_yr(T) =
            Erebus.compute_Δtreaction(T, 0.20, 2; cfg=rcfg_arr, is_hydration=true) /
            IHV.YEARLENGTH_S
        @test isapprox(time_yr(279.0) / 1000.0, 96.0; atol=0.5)
        @test time_yr(320.0) < 6000.0 < time_yr(319.0)
        # At 280 K a step of 6000 yr uses all pore water, a step of 600 yr almost none
        wet_fraction(dt_yr) = IHV.reaction_step_cell_1d(
            280.0, 1.0e5, 0.0, 0.0, 0.20, dt_yr * IHV.YEARLENGTH_S, 1; hyd_mode=2
        ).xw1
        @test isapprox(wet_fraction(6000.0), 0.50438; atol=2.0e-5)
        @test isapprox(wet_fraction(600.0), 4.0e-4; atol=1.0e-4)
        # 10 steps of 600 yr use almost all of it
        cell = (; xw1=0.0, phi1=0.20)
        for _ in 1:10
            cell = IHV.reaction_step_cell_1d(
                280.0,
                1.0e5,
                cell.xw1,
                cell.xw1,
                cell.phi1,
                600.0 * IHV.YEARLENGTH_S,
                1;
                hyd_mode=2,
            )
        end
        @test 0.49 < cell.xw1 < 0.505
        for (T_v, phi_v) in ((280.0, 0.35), (320.0, 0.20), (370.0, 0.05))
            dtr_1d = IHV.reaction_timescale_1d(T_v, phi_v, 2; is_hydration=true)
            dtr_er = Erebus.compute_Δtreaction(
                T_v, phi_v, 2; cfg=rcfg_arr, is_hydration=true
            )
            @test isapprox(dtr_1d, dtr_er; rtol=1.0e-13)
        end

        # Direct 1-marker parity of reaction_step_cell_1d against Erebus.perform_thermochemical_reaction!
        coords_1m = Erebus.GridCoordinates(4, 4; xsize=3000.0, ysize=3000.0)
        ny1, nx1 = 5, 5
        function _run_1marker(T_m, pf_m, xw0_m, phi0_m, eq_m; dt_yr=6000.0, mode=9)
            cfg_m = IHV.make_hydrous_case_config(;
                Nx=4, equilibrium_mode=eq_m, hydration_mode=mode
            )
            dt_m = dt_yr * IHV.YEARLENGTH_S
            DMP, DHP = zeros(ny1, nx1), zeros(ny1, nx1)
            DMPS, DHPS, WTPS = zeros(ny1, nx1), zeros(ny1, nx1), zeros(ny1, nx1)
            CRXN, CRXNS = zeros(ny1, nx1), zeros(ny1, nx1)
            xw_v = [xw0_m]
            phin_v = [phi0_m]
            Erebus.perform_thermochemical_reaction!(
                DMP,
                DHP,
                DMPS,
                DHPS,
                WTPS,
                fill(pf_m, ny1, nx1),
                fill(T_m, ny1, nx1),
                [1],
                [coords_1m.xp[3]],
                [coords_1m.yp[3]],
                [xw0_m],
                xw_v,
                [phi0_m],
                phin_v,
                [pf_m],
                1,
                dt_m,
                2,
                1;
                coords=coords_1m,
                C_rxn=CRXN,
                CRXNSUM=CRXNS,
                cfg=cfg_m,
                backload_step1=false,
                tmfluidphase=273.0,
                rho_ice=1000.0,
                ice_latent_heat=true,
                dT_ice=6.0,
            )
            rx_1d = IHV.reaction_step_cell_1d(
                T_m, pf_m, xw0_m, xw0_m, phi0_m, dt_m, 1; eq_mode=eq_m, hyd_mode=mode
            )
            return (;
                xw_er=xw_v[1], phi_er=phin_v[1], dhp_er=DHP[3, 3], c_er=CRXN[3, 3], rx_1d
            )
        end

        for (T_m, pf_m, xw0_m, phi0_m, eq_m) in (
            (260.0, 1.0e6, 0.05, 0.35, :univariant),
            (310.0, 1.0e6, 1.0e-4, 0.35, :univariant),
            (310.0, 1.0e6, 1.0e-4, 0.20, :univariant),
            (310.0, 1.0e6, 0.0, 0.20, :univariant),
            (775.0, 1.5e6, 0.95, 0.05, :univariant),
            (775.0, 1.5e6, 0.95, 0.05, :solid_solution),
        )
            r1m = _run_1marker(T_m, pf_m, xw0_m, phi0_m, eq_m)
            @test isapprox(r1m.xw_er, r1m.rx_1d.xw1; rtol=1.0e-12, atol=1.0e-15)
            @test isapprox(r1m.phi_er, r1m.rx_1d.phi1; rtol=1.0e-12, atol=1.0e-15)
            @test isapprox(r1m.dhp_er, r1m.rx_1d.dhp; rtol=1.0e-12, atol=1.0e-15)
            @test isapprox(r1m.c_er, r1m.rx_1d.c_rxn; rtol=1.0e-12, atol=1.0e-15)
        end
        # The 2-D code also uses all pore water in 1 step of 6000 yr and almost none in 600 yr
        for (dt_yr, xw) in ((6000.0, 0.50438), (600.0, 4.0e-4))
            r1m = _run_1marker(280.0, 1.0e5, 0.0, 0.20, :univariant; dt_yr, mode=2)
            @test isapprox(r1m.xw_er, xw; atol=1.0e-4)
            @test isapprox(r1m.xw_er, r1m.rx_1d.xw1; rtol=1.0e-12, atol=1.0e-15)
        end
        @test_throws DomainError IHV.reaction_timescale_1d(-5.0, 0.35, 2; is_hydration=true)
        @test_throws ArgumentError IHV.reaction_timescale_1d(
            300.0, 0.35, 99; is_hydration=true
        )
        @test_throws DomainError IHV.solve_hydrous_sphere(; R_p=-1.0)
        @test_throws DomainError IHV.solve_hydrous_sphere(; Nr=2)
        @test_throws DomainError IHV.solve_hydrous_sphere(; dT_ice=0.0)
        @test_throws DomainError IHV.solve_hydrous_sphere(; dT_dehyd=-1.0)
        @test_throws DomainError IHV.solve_hydrous_sphere(; L_ice=-1.0)
        @test_throws DomainError IHV.solve_hydrous_sphere(; T_init=0.0)
        @test_throws ArgumentError IHV.solve_hydrous_sphere(; eq_mode=:invalid_mode)
    end

    @testset "1-D regime sweep across planetesimal radius and formation time" begin
        tbl = IHV.hydrous_regime_table()
        @test length(tbl) == 16
        by_key = Dict((row.R_km, row.t_form_myr) => row for row in tbl)

        # Pin all 16 tabulated (r_dry_km, Tc_max_K) pairs in docs/src/validation/ice_hydration.md
        expected_grid = (
            (10.0, 0.85, 0.33, 776.3),
            (10.0, 1.15, 0.00, 704.5),
            (10.0, 1.65, 0.00, 617.2),
            (10.0, 2.30, 0.00, 569.3),
            (30.0, 0.85, 23.80, 1113.3),
            (30.0, 1.15, 21.40, 874.5),
            (30.0, 1.65, 0.00, 772.0),
            (30.0, 2.30, 0.00, 672.5),
            (50.0, 0.85, 44.17, 1113.3),
            (50.0, 1.15, 41.83, 874.5),
            (50.0, 1.65, 0.00, 772.0),
            (50.0, 2.30, 0.00, 672.7),
            (100.0, 0.85, 94.33, 1113.3),
            (100.0, 1.15, 92.00, 874.5),
            (100.0, 1.65, 0.00, 772.1),
            (100.0, 2.30, 0.00, 672.7),
        )
        for (rp, tf, rdry_exp, tc_exp) in expected_grid
            row = by_key[(rp, tf)]
            @test isapprox(row.r_dry_km, rdry_exp; atol=0.05)
            @test isapprox(row.Tc_max_K, tc_exp; atol=0.2)
            @test 0.0 <= row.enthalpy_residual <= 2.0e-3
        end
        @test isapprox(by_key[(10.0, 2.30)].r_hyd_km, 9.66; atol=0.05)
        @test isapprox(by_key[(100.0, 2.30)].r_hyd_km, 98.56; atol=0.05)

        for rp in (10.0, 30.0, 50.0, 100.0)
            tcs = [by_key[(rp, tf)].Tc_max_K for tf in (0.85, 1.15, 1.65, 2.30)]
            @test tcs[1] > tcs[2] > tcs[3] > tcs[4]
        end
    end

    @testset "5 mutant discrimination guards and 3-D vs 2-D geometry" begin
        muts = IHV.evaluate_mutant_controls(; Nx=25)
        # The same controls in 1-D give the expected values; a duration may differ by 1 time step
        one_d(; kw...) = IHV.solve_hydrous_sphere(; Nr=200, kw...)
        onset(run) = findfirst(>(284.0), run.T_c_hist) * IHV.DT_YR_CASE
        ref_melt, ref_no_ice = one_d(), one_d(; ice_latent_heat=false)
        ref_no_deh = one_d(; dehydration_active=false)
        ref_cold = one_d(; n_steps=1, T_melt_ice=150.0, ice_latent_heat=false)
        ref_solution = one_d(; eq_mode=:solid_solution)
        @test isapprox(muts.nominal.T_centre, ref_nom_1d.T[1]; atol=2.0)

        # M1: Disabling pore-ice fusion latent heat eliminates the 273 K thermal arrest
        @test isapprox(muts.nominal.ice_plateau_yr, 48000.0; atol=6000.0)
        @test isapprox(muts.m1_no_ice_latent.ice_plateau_yr, 0.0; atol=1.0e-9)
        @test isapprox(onset(ref_melt) - onset(ref_no_ice), 48000.0; atol=1.0e-9)
        @test isapprox(muts.nominal.t_hyd_onset_yr, onset(ref_melt); atol=6000.0)
        @test isapprox(muts.m1_no_ice_latent.t_hyd_onset_yr, onset(ref_no_ice); atol=6000.0)

        # M2: Removing the liquid-water hydration threshold hydrates the frozen 170 K crust on step 1
        @test 0.0 <= muts.nominal.crust_xw_step1 <= 1.0e-3
        @test 0.95 <= muts.m2_subfreezing_hydration.crust_xw_step1 <= 1.0
        @test isapprox(maximum(ref_cold.T), 467.1; atol=0.05)
        @test isapprox(
            muts.m2_subfreezing_hydration.t_step1_max_K, maximum(ref_cold.T); atol=2.0
        )

        # M3: Omitting anhydrous silicate volume scaling inflates hydrated 26Al power by +46%
        @test isapprox(muts.m3_unscaled_al26.T_centre, 981.95; atol=0.5)
        @test isapprox(muts.m3_unscaled_al26.dehyd_plateau_yr, 390000.0; atol=6000.0)
        @test 95.0 <= muts.m3_unscaled_al26.T_centre - muts.nominal.T_centre_1d <= 120.0
        @test isapprox(
            muts.m3_unscaled_al26.T_centre - muts.nominal.T_centre_1d, 107.5; atol=0.5
        )
        @test 120000.0 <=
            muts.nominal.dehyd_plateau_yr_1d - muts.m3_unscaled_al26.dehyd_plateau_yr <=
            200000.0
        @test isapprox(
            muts.nominal.dehyd_plateau_yr_1d - muts.m3_unscaled_al26.dehyd_plateau_yr,
            168000.0;
            atol=6000.0,
        )

        # M4: Disabling serpentine dehydration eliminates the 773 K plateau and dry core
        # The plateau of 5 km cells is shorter than in 1-D; finer grids reach the 1-D value
        @test isapprox(ref_no_deh.dehyd_plateau_yr, 18000.0; atol=1.0e-9)
        @test isapprox(ref_no_deh.T[1], 1202.4; atol=0.05)
        @test 200000.0 <=
            muts.nominal.dehyd_plateau_yr - muts.m4_no_dehydration.dehyd_plateau_yr <=
            ref_melt.dehyd_plateau_yr - ref_no_deh.dehyd_plateau_yr
        # Value of this grid, to 1 time step
        @test isapprox(muts.nominal.dehyd_plateau_yr, 270000.0; atol=6000.0)
        @test isapprox(muts.m4_no_dehydration.dehyd_plateau_yr, 18000.0; atol=6000.0)
        @test isapprox(muts.m4_no_dehydration.T_centre, 1202.4; atol=2.0)
        @test 200.0 <= muts.m4_no_dehydration.T_centre - muts.nominal.T_centre <= 550.0
        @test isapprox(muts.m4_no_dehydration.r_dry, 0.0; atol=1.0e-9)

        # M5: Kernel-evaluated 10%-90% equilibrium width widens from 11.0 K (:univariant) to 404 K (:solid_solution)
        function _eq_width_10_90(eq_m::Symbol)
            ts = range(550.0, 1100.0; length=55001)
            xws = [
                IHV.reaction_step_cell_1d(
                    T_v, 0.0, 0.999, 0.999, 0.35, 1.0e12, 1; dtr_deh_s=1.0, eq_mode=eq_m
                ).xw1 for T_v in ts
            ]
            t90 = ts[something(findfirst(<=(0.90), xws), 1)]
            t10 = ts[something(findfirst(<=(0.10), xws), length(ts))]
            return (; t90, t10, width=t10 - t90)
        end
        w_u = _eq_width_10_90(:univariant)
        w_s = _eq_width_10_90(:solid_solution)
        @test isapprox(w_u.width, 11.0; atol=0.05)
        @test isapprox(w_s.t90, 621.0; atol=1.0)
        @test isapprox(w_s.t10, 1024.0; atol=1.0)
        @test isapprox(w_s.width, 404.0; atol=1.0)
        @test 0.0 <= muts.nominal.core_mean_xw <= 5.0e-3
        @test 0.15 <= muts.m5_solid_solution.core_mean_xw <= 0.65
        # Mean of the 1-D profile at the radial bins of the 2-D run inside half the radius
        bins = 1250.0:2500.0:23750.0
        core_xw = sum(ref_solution.xw[findfirst(>=(x), ref_solution.r)] for x in bins) / 10
        @test isapprox(core_xw, 0.184; atol=0.001)
        @test isapprox(muts.m5_solid_solution.core_mean_xw, core_xw; atol=0.005)
        @test isapprox(ref_solution.dehyd_plateau_yr, 60000.0; atol=1.0e-9)
        @test isapprox(
            muts.m5_solid_solution.dehyd_plateau_yr,
            ref_solution.dehyd_plateau_yr;
            atol=6000.0,
        )

        # The sphere (3/R_p) follows the 1-D reference, and the cylinder (2/R_p) stays hotter
        geom = IHV.planar_vs_spherical_hydrous_check(; Nx=25)
        @test isapprox(geom.T_centre_1d_K, 794.0; atol=0.5)
        @test isapprox(geom.T_centre_spherical_K, geom.T_centre_1d_K; atol=12.0)
        @test 40.0 <= geom.T_centre_planar_K - geom.T_centre_spherical_K <= 120.0
        # Values of this grid, which show a change of the 2-D code that the 1-D limits let pass
        @test isapprox(geom.T_centre_spherical_K, 802.3; atol=1.0)
        @test isapprox(geom.T_centre_planar_K, 877.5; atol=1.0)
        @test isapprox(geom.T_centre_planar_K - geom.T_centre_spherical_K, 75.2; atol=1.0)
    end

    @testset "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" begin
        bench = IHV.evaluate_ice_hydration_benchmark(; reference=ref_nom_1d)
        ok_rep, errs_rep = IHV.check_validation_reproducibility(bench, IH_RECORD)
        @test ok_rep
        @test isempty(errs_rep)
        @test run_ice_hydration_validation_check(IH_RECORD; bench=bench)
        @test run_validation_cli(["--check", IH_RECORD]; ice_hydration_bench=bench) == 0
        @test any(c -> c.id == "ice_hydration", VALIDATION_CASES)
        empty_bench = (; runs=Dict{Int,Any}(), metrics=Dict{String,Float64}())
        @test !first(IHV.check_validation_reproducibility(empty_bench, IH_RECORD))

        # Live coarse water-limited (phi_init = 0.20, hydration_mode = 2) execution check
        arr25 = IHV.run_arrhenius_case(; Nx=25, reference=ref_arr_1d)
        @test isapprox(arr25.T_centre, ref_arr_1d.T[1]; atol=10.0)
        @test 0.48 <= maximum(arr25.xw_bin) <= 0.52

        # Marker-level H2O/silicate stoichiometry stays bounded under local Darcy porosity updates
        run65 = bench.runs[65]
        @test 0.0 <= run65.marker_stoich_max_rel_err <= 2.5e-2
        @test 3.5 <= (run65.r_hyd - run65.r_dry) / run65.dx <= 6.0

        # Static suite record (Nx = 129 convergence + water-limited Nx = 65, 129)
        ok_suite, errs_suite = IHV.check_suite_record_static(IH_SUITE_RECORD)
        @test ok_suite
        @test isempty(errs_suite)
        @test run_validation_cli(["--check", IH_SUITE_RECORD]) == 0

        suite_raw = TOML.parsefile(IH_SUITE_RECORD)
        smap = Dict(String(m["id"]) => Float64(m["value"]) for m in suite_raw["metrics"])
        sref = IHV.expected_suite_references(; ref_nom=ref_nom_1d, ref_arr=ref_arr_1d)
        for id in IHV.suite_metric_ids()
            @test isapprox(IHV.suite_reference_value(id), sref[id]; rtol=1.0e-12, atol=0.0)
        end
        # All runs jump at the time step of the 1-D reaction, and the centre stays within 0.5 K
        for id in ("tc_rel_l2_nx129", "arr_tc_rel_l2_nx65", "arr_tc_rel_l2_nx129")
            @test 0.0 <= smap[id] < 1.0e-3
        end
        for id in
            ("centre_tfinal_nx129", "arr_centre_tfinal_nx65", "arr_centre_tfinal_nx129")
            @test isapprox(smap[id], sref[id]; atol=0.5)
        end
        # The finer grid gives the 1-D plateaus to the time step and moves the fronts closer to 1-D
        @test isapprox(smap["ice_plateau_yr_nx129"], 48000.0; atol=1.0e-9)
        @test isapprox(smap["dehyd_plateau_yr_nx129"], 558000.0; atol=1.0e-9)
        distance(id, values, reference) = abs(values[id] - reference)
        coarse = bench.metrics
        @test smap["tc_rel_l2_nx129"] < coarse["tc_rel_l2_nx65"]
        @test distance("dehyd_plateau_yr_nx129", smap, sref["dehyd_plateau_yr_nx129"]) <=
            distance("dehyd_plateau_yr_nx65", coarse, bench.reference.dehyd_plateau_yr)
        @test distance("dry_core_radius_nx129", smap, sref["dry_core_radius_nx129"]) <=
            0.5 * distance("dry_core_radius_nx65", coarse, bench.reference.r_dry)
        @test distance(
            "arr_dry_core_radius_nx129", smap, sref["arr_dry_core_radius_nx129"]
        ) <=
            0.5 *
              distance("arr_dry_core_radius_nx65", smap, sref["arr_dry_core_radius_nx65"])

        # Negative / tampered-record rejection tests and exporter CLI refusal paths
        mktempdir() do dir
            commit = repeat("a", 40)
            out_rec = joinpath(dir, "ice_hydration_out.toml")
            @test IceHydrationExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bench, check_clean_tree=false
            ) == 0
            ok_rt, errs_rt = IHV.check_validation_reproducibility(bench, out_rec)
            @test ok_rt
            @test isempty(errs_rt)

            # Tampered SHA, tolerance, out-of-band value, and reordered IDs in CI record must fail
            rec_txt = read(out_rec, String)
            bad_sha = joinpath(dir, "bad_sha.toml")
            write(
                bad_sha, replace(rec_txt, IHV.canonical_config_sha256() => repeat("0", 64))
            )
            ok_bs, errs_bs = IHV.check_validation_reproducibility(bench, bad_sha)
            @test !ok_bs
            @test any(e -> occursin("config_sha256", e), errs_bs)

            bad_tol = joinpath(dir, "bad_tol.toml")
            write(
                bad_tol,
                replace(
                    rec_txt,
                    "atol = 6.0000000000000000e+00" => "atol = 9.9000000000000000e+01",
                ),
            )
            ok_bt, errs_bt = IHV.check_validation_reproducibility(bench, bad_tol)
            @test !ok_bt
            @test any(e -> occursin("Recorded tolerance", e), errs_bt)

            # Perturbed physics metric must fail regression band and CLI without --accept-physics-change
            bad_metrics = copy(bench.metrics)
            bad_metrics["centre_tfinal_nx65"] += 25.0
            ok_rb, errs_rb = IHV.check_physics_regression_bands(bad_metrics, out_rec)
            @test !ok_rb
            @test any(e -> occursin("outside physics regression band", e), errs_rb)
            bad_bench = (; runs=bench.runs, metrics=bad_metrics, reference=bench.reference)
            @test !first(IHV.check_validation_reproducibility(bad_bench, out_rec))
            @test IceHydrationExport.run_export_cli(
                [out_rec]; src_commit=commit, bench=bad_bench, check_clean_tree=false
            ) == 1

            # Dirty source tree and invalid flags must be rejected
            @test IceHydrationExport.run_export_cli(
                [out_rec];
                src_commit=commit,
                bench=bench,
                check_clean_tree=true,
                dirty_status=" M src/physics/serpentinization.jl",
            ) == 1
            @test IceHydrationExport.run_export_cli(["--bad-flag"]) == 2
            @test IceHydrationExport.run_export_cli([
                "--accept-physics-change", "--suite", dir, out_rec
            ]) == 2

            # Suite export round-trip, tampered suite rejection, and malformed CSV rejection
            sdir = joinpath(dir, "suite_in")
            mkpath(sdir)
            write(joinpath(sdir, "header.csv"), join(IHV.SUITE_RESULT_HEADER, ",") * "\n")
            for (tag, case_id, nx, rp, lbox, tf_myr, phi, nst, hmode) in IHV.SUITE_CASES
                pfx = hmode == 2 ? "arr_" : ""
                sfx = "nx$(nx)"
                write(
                    joinpath(sdir, "result_$(tag).csv"),
                    join(
                        [
                            tag,
                            case_id,
                            nx,
                            rp,
                            tf_myr,
                            phi,
                            nst,
                            hmode,
                            lbox / (nx - 1),
                            smap["$(pfx)centre_tfinal_$(sfx)"],
                            sref["$(pfx)centre_tfinal_$(sfx)"],
                            smap["$(pfx)tc_rel_l2_$(sfx)"],
                            hmode == 2 ? 30000.0 : smap["ice_plateau_yr_nx129"],
                            hmode == 2 ? 30000.0 : 48000.0,
                            hmode == 2 ? 354000.0 : smap["dehyd_plateau_yr_nx129"],
                            hmode == 2 ? 354000.0 : 558000.0,
                            smap["$(pfx)dry_core_radius_$(sfx)"],
                            sref["$(pfx)dry_core_radius_$(sfx)"],
                            hmode == 2 ? 49375.0 : smap["hydrated_outer_radius_nx129"],
                            hmode == 2 ? 49342.73 : 49594.38,
                            smap["$(pfx)water_inventory_drift_$(sfx)"],
                            1.0e-5,
                            1.0e-6,
                            180.0,
                        ],
                        ",",
                    ) * "\n",
                )
            end
            out_suite = joinpath(dir, "suite_out.toml")
            @test IceHydrationExport.run_export_cli(
                ["--suite", sdir, out_suite]; src_commit=commit, check_clean_tree=false
            ) == 0
            ok_sout, errs_sout = IHV.check_suite_record_static(
                out_suite; check_doc_sync=false
            )
            @test ok_sout
            @test isempty(errs_sout)

            s_txt = read(out_suite, String)
            bad_s_sha = joinpath(dir, "bad_s_sha.toml")
            write(bad_s_sha, replace(s_txt, IHV.suite_config_sha256() => repeat("f", 64)))
            ok_bss, errs_bss = IHV.check_suite_record_static(
                bad_s_sha; check_doc_sync=false
            )
            @test !ok_bss
            @test any(e -> occursin("suite SHA-256", e), errs_bss)

            bad_s_ref = joinpath(dir, "bad_s_ref.toml")
            write(
                bad_s_ref,
                replace(
                    s_txt,
                    "reference = 4.8000000000000000e+04" => "reference = 4.5000000000000000e+04",
                ),
            )
            ok_bsr, errs_bsr = IHV.check_suite_record_static(
                bad_s_ref; check_doc_sync=false
            )
            @test !ok_bsr
            @test any(e -> occursin("pinned 1-D value", e), errs_bsr)

            sdir_bad = joinpath(dir, "suite_bad")
            cp(sdir, sdir_bad)
            write(joinpath(sdir_bad, "header.csv"), "wrong,cols\n")
            @test_throws ArgumentError IceHydrationExport.read_suite_results(sdir_bad)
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
        @test length(asset_files) >= 62
        @test isempty(undocumented)
    end
end
