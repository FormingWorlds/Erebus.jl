using Erebus
using Test

@testset "Saline Brine Liquidus and 2-D Phase-Boundary Hook (Marion 2001; Zolotov 2012)" begin
    # Pure water limit (w_salt = 0) equals T_pure
    t_pure = compute_brine_liquidus_temperature(0.0)
    @test isapprox(t_pure, 273.15; atol=1.0e-12)

    # Marion (2001, Table 7) nahcolite-hydrohalite-ice eutectic: 0.127 m NaHCO3 + 5.13 m NaCl
    # (w_salt = 0.2369) freezes at -21.6 C = 251.55 K
    t_eut = compute_brine_liquidus_temperature(0.2369)
    @test isapprox(t_eut, 251.55; atol=1.0e-6)
    @test 250.0 < t_eut < 253.0

    # Discrimination against legacy uncalibrated lambda_solute = 50 K (273.15 - 50*0.2369 = 261.305 K)
    t_legacy_wrong = 273.15 - 50.0 * 0.2369
    @test 9.5 < abs(t_eut - t_legacy_wrong) < 10.0

    # Hypersaline saturation plateau: above w_eutectic_brine without ammonia, brine cannot depress below 251.55 K
    t_hyper = compute_brine_liquidus_temperature(0.45)
    @test isapprox(t_hyper, 251.55; atol=1.0e-12)
    @test 75.0 < (t_hyper - 176.0) < 76.0

    # Concave solvent-molality + osmotic liquidus vs experimental NaCl-H2O (Hall, Sterner & Bodnar 1988):
    # 5 wt% (-3.05 K), 10 wt% (-6.56 K), 15 wt% (-10.92 K), 20 wt% (-16.46 K); discriminates against linear-in-w
    t_05 = compute_brine_liquidus_temperature(0.05)
    t_10 = compute_brine_liquidus_temperature(0.10)
    t_15 = compute_brine_liquidus_temperature(0.15)
    t_20 = compute_brine_liquidus_temperature(0.20)
    @test isapprox(t_pure - t_05, 3.05; atol=0.20)
    @test isapprox(t_pure - t_10, 6.56; atol=0.20)
    @test isapprox(t_pure - t_15, 10.92; atol=0.20)
    @test isapprox(t_pure - t_20, 16.46; atol=0.20)
    # Linear-in-w liquidus (21.6 * 0.10 / 0.2369 = 9.118 K depression) overstates 10 wt% depression by > 2.4 K
    @test 2.4 < abs((t_pure - t_10) - 9.11777) < 2.7

    # Worked doc example: w_salt = 0.10 with tmfluidphase = 273.0 K -> T_liq = 266.41 K, hydration onset = 268.41 K,
    # and effective_venting_freeze_temperature = min(t_freeze, T_liq) (266.41 K for default 273.15 K, 260.0 K for custom 260.0 K)
    cfg_w10 = override_config(
        SimulationConfig(),
        Dict(
            "thermodynamics.brine_freezing_active" => true,
            "thermodynamics.w_salt_brine" => 0.10,
        ),
    )
    @test isapprox(effective_fluid_melting_temperature(cfg_w10), 266.41; atol=0.01)
    @test isapprox(effective_venting_freeze_temperature(cfg_w10), 266.41; atol=0.01)
    @test isapprox(
        Erebus.hydration_temperature_threshold(cfg_w10.thermodynamics), 268.41; atol=0.01
    )
    cfg_w10_v260 = override_config(cfg_w10, Dict("venting.t_freeze" => 260.0))
    @test isapprox(effective_venting_freeze_temperature(cfg_w10_v260), 260.0; atol=1.0e-12)
    cfg_w10_v300 = override_config(cfg_w10, Dict("venting.t_freeze" => 300.0))
    @test isapprox(
        effective_venting_freeze_temperature(cfg_w10_v300),
        effective_fluid_melting_temperature(cfg_w10);
        atol=1.0e-12,
    )

    # Optional salt-eutectic cap on compute_mixture_freezing_point preserves (X_nh3, X_solute) order
    @test isapprox(compute_mixture_freezing_point(0.0, 0.50), 248.15; atol=1.0e-10)
    @test isapprox(
        compute_mixture_freezing_point(
            0.0, 0.50; lambda_solute=91.1777, T_eutectic_solute=251.55
        ),
        251.55;
        atol=1.0e-10,
    )
    # Adding ammonia depresses below the salt eutectic toward 176 K
    t_mixed = compute_mixture_freezing_point(
        0.10, 0.30; lambda_solute=91.1777, T_eutectic_solute=251.55
    )
    @test 220.0 < t_mixed < 225.0

    # ThermalConfig effective melting temperature & hydration threshold consistency (zero NH3 coupling)
    cfg_off = SimulationConfig()
    @test isapprox(effective_fluid_melting_temperature(cfg_off), 273.0; atol=1.0e-12)
    @test isapprox(
        Erebus.hydration_temperature_threshold(cfg_off.thermodynamics), 275.0; atol=1.0e-12
    )
    @test isapprox(effective_venting_freeze_temperature(cfg_off), 273.15; atol=1.0e-12)

    cfg_on = @test_logs (:warn, r"stays decoupled") override_config(
        cfg_off,
        Dict(
            "thermodynamics.brine_freezing_active" => 1,
            "thermodynamics.w_salt_brine" => 0.2369,
            "volatile_mixture.active" => true,
            "volatile_mixture.X_ice_NH3" => 0.05,
        ),
    )
    @test cfg_on.thermodynamics.brine_freezing_active
    @test isapprox(effective_fluid_melting_temperature(cfg_on), 251.55; atol=1.0e-10)
    @test isapprox(
        effective_fluid_melting_temperature(cfg_on.thermodynamics),
        effective_fluid_melting_temperature(cfg_on);
        atol=1.0e-12,
    )
    @test isapprox(
        Erebus.hydration_temperature_threshold(cfg_on.thermodynamics), 253.55; atol=1.0e-10
    )
    @test isapprox(effective_venting_freeze_temperature(cfg_on), 251.55; atol=1.0e-10)

    # Switch-off guard with non-zero w_salt_brine = 0.2369: warns and keeps pure-water thresholds untouched
    cfg_inactive_salt = @test_logs (:warn, r"has no effect") override_config(
        cfg_off,
        Dict(
            "thermodynamics.brine_freezing_active" => false,
            "thermodynamics.w_salt_brine" => 0.2369,
        ),
    )
    @test isapprox(
        effective_fluid_melting_temperature(cfg_inactive_salt), 273.0; atol=1.0e-12
    )
    @test isapprox(
        Erebus.hydration_temperature_threshold(cfg_inactive_salt.thermodynamics),
        275.0;
        atol=1.0e-12,
    )
    @test isapprox(
        effective_venting_freeze_temperature(cfg_inactive_salt), 273.15; atol=1.0e-12
    )

    # Subgrid hydrothermal warning when brine liquidus lies below hydrothermal.T_surface_ref
    cfg_hydro_warn = @test_logs (:warn, r"subgrid Nusselt") override_config(
        cfg_off,
        Dict(
            "thermodynamics.brine_freezing_active" => true,
            "thermodynamics.w_salt_brine" => 0.10,
            "hydrothermal.active" => true,
        ),
    )
    @test cfg_hydro_warn.hydrothermal.active

    # Zero-salt active switch aligns both thresholds smoothly at tmfluidphase (273.0 K) with zero discontinuity as w -> 0+
    cfg_zero_salt = override_config(
        cfg_off,
        Dict(
            "thermodynamics.brine_freezing_active" => true,
            "thermodynamics.w_salt_brine" => 0.0,
        ),
    )
    @test isapprox(effective_fluid_melting_temperature(cfg_zero_salt), 273.0; atol=1.0e-15)
    @test isapprox(effective_venting_freeze_temperature(cfg_zero_salt), 273.0; atol=1.0e-15)
    # Explicit lower venting.t_freeze (e.g. 200.0 K ammonia lid) is never raised by brine_freezing_active
    cfg_low_vent = override_config(
        cfg_off,
        Dict(
            "thermodynamics.brine_freezing_active" => true,
            "thermodynamics.w_salt_brine" => 0.2369,
            "venting.t_freeze" => 200.0,
        ),
    )
    @test isapprox(effective_venting_freeze_temperature(cfg_low_vent), 200.0; atol=1.0e-15)

    # Legacy JLD2 checkpoint reconstruction without the 4 new ThermalConfig fields defaults cleanly
    legacy_th_pairs = [
        fn => getfield(cfg_off.thermodynamics, fn) for fn in fieldnames(ThermalConfig) if !(
            fn in
            (:brine_freezing_active, :w_salt_brine, :T_eutectic_brine, :w_eutectic_brine)
        )
    ]
    legacy_th_nt = NamedTuple(legacy_th_pairs)
    legacy_cfg_nt = NamedTuple([
        sec => (sec === :thermodynamics ? legacy_th_nt : getfield(cfg_off, sec)) for
        sec in fieldnames(SimulationConfig)
    ])
    upgraded_cfg = Erebus._upgrade_reconstructed_config(legacy_cfg_nt)
    @test upgraded_cfg isa SimulationConfig
    @test !upgraded_cfg.thermodynamics.brine_freezing_active
    @test isapprox(upgraded_cfg.thermodynamics.T_eutectic_brine, 251.55; atol=1.0e-12)

    # Zolotov (2012) CI equilibrium pH(T) at W/R = 1 and W/R <= 0.13 dry-out NaN behavior
    ph_298 = evaluate_ci_fluid_ph(298.15; WR=1.0)
    ph_423 = evaluate_ci_fluid_ph(423.15; WR=1.0)
    ph_253 = evaluate_ci_fluid_ph(253.15; WR=1.0, allow_extrapolation=true)
    @test isapprox(ph_298, 10.50; atol=1.0e-10)
    @test isapprox(ph_423, 8.70; atol=1.0e-10)
    @test isapprox(evaluate_ci_fluid_ph(298.15; WR=5.0), ph_298; atol=1.0e-14)
    @test isnan(evaluate_ci_fluid_ph(298.15; WR=0.13))
    @test isnan(evaluate_ci_fluid_ph(298.15; WR=0.05))
    @test 0.5 < (ph_253 - ph_298) < 1.0

    # DomainError and ArgumentError contracts
    @test_throws DomainError compute_brine_liquidus_temperature(-0.01)
    @test_throws DomainError compute_brine_liquidus_temperature(1.01)
    @test_throws DomainError compute_brine_liquidus_temperature(NaN)
    @test_throws DomainError compute_brine_liquidus_temperature(0.1; T_eutectic_brine=280.0)
    @test_throws DomainError compute_brine_liquidus_temperature(0.1; w_eutectic_brine=0.0)
    @test_throws DomainError compute_brine_liquidus_temperature(0.1; w_eutectic_brine=1.0)
    @test_throws DomainError evaluate_ci_fluid_ph(260.0)
    @test_throws DomainError evaluate_ci_fluid_ph(230.0; allow_extrapolation=true)
    @test_throws DomainError evaluate_ci_fluid_ph(298.15; WR=-0.1)
    @test_throws ArgumentError validate_config(
        SimulationConfig(;
            thermodynamics=ThermalConfig(;
                brine_freezing_active=true, tmfluidphase=270.0, T_eutectic_brine=275.0
            ),
        ),
    )
    @test_throws ArgumentError validate_config(
        SimulationConfig(; thermodynamics=ThermalConfig(; w_eutectic_brine=1.0))
    )
    @test_throws ArgumentError validate_config(
        SimulationConfig(; thermodynamics=ThermalConfig(; w_salt_brine=-0.05))
    )
    @test_throws ArgumentError validate_config(
        SimulationConfig(; thermodynamics=ThermalConfig(; w_salt_brine=1.05))
    )
    @test_throws ArgumentError validate_config(
        SimulationConfig(; thermodynamics=ThermalConfig(; w_salt_brine=NaN))
    )
    @test_throws ArgumentError validate_config(
        SimulationConfig(; thermodynamics=ThermalConfig(; T_eutectic_brine=-5.0))
    )
    @test_throws ArgumentError validate_config(
        SimulationConfig(; thermodynamics=ThermalConfig(; T_eutectic_brine=NaN))
    )
end

@testset "Sub-Zero 2-D Brine Hydration and Subgrid Step Coupling" begin
    # Verify that a 260 K rock parcel hydrates and uses liquid pore Darcy resistance when
    # brine_freezing_active = true (T_melt = 251.55 K), whereas it remains frozen at 273 K default
    mktempdir() do tmpdir
        base_dict = Dict{String,Any}(
            "grid.Nx" => 9,
            "grid.Ny" => 9,
            "grid.xsize" => 20_000.0,
            "grid.ysize" => 20_000.0,
            "geometry.rplanet" => 6_000.0,
            "geometry.rcrust" => 6_000.0,
            "geometry.xcenter" => 10_000.0,
            "geometry.ycenter" => 10_000.0,
            "time.dt_initial" => 100.0,
            "time.dt_longest" => 100.0,
            "time.n_steps" => 1,
            "reaction.active" => true,
            "reaction.hydration_mode" => 9,
            "thermodynamics.hr_al" => false,
            "output.mode" => :snapshots,
        )
        cfg_frozen = override_config(SimulationConfig(), base_dict)
        st_frozen, coords_f, ws_f, _, _ = init_simulation(
            cfg_frozen; output_path=joinpath(tmpdir, "frozen")
        )
        rock_mask_f = st_frozen.markers.core.tm .< 3
        st_frozen.markers.core.tkm[rock_mask_f] .= 260.0
        st_frozen.markers.core.XWsolidm[rock_mask_f] .= 0.0
        st_frozen.markers.core.XWsolidm0[rock_mask_f] .= 0.0
        st_frozen.grids.tk1 .= 260.0
        interpolate_markers_to_grid!(
            st_frozen,
            coords_f,
            cfg_frozen;
            p2m_workspace=ws_f.p2m,
            thread_buffers=ws_f.thread_buffers,
            interp_arrays=ws_f.interp_arrays,
            rock_sums=ws_f.rock_sums,
            rock_p_raw=ws_f.rock_p_raw,
            rock_halo_p=ws_f.rock_halo_p,
        )
        solve_gravity!(st_frozen, coords_f, cfg_frozen)
        solve_thermomechanical_iterations!(
            st_frozen, coords_f, cfg_frozen, ws_f; dt_step_initial=st_frozen.dt
        )
        xw_max_frozen = maximum(st_frozen.markers.core.XWsolidm[rock_mask_f])
        res_frozen = maximum(st_frozen.markers.core.etafluidcur_inv_kphim[rock_mask_f])
        @test isapprox(xw_max_frozen, 0.0; atol=1.0e-14)

        brine_dict = merge(
            base_dict,
            Dict{String,Any}(
                "thermodynamics.brine_freezing_active" => true,
                "thermodynamics.w_salt_brine" => 0.2369,
            ),
        )
        cfg_brine = override_config(SimulationConfig(), brine_dict)
        st_brine, coords_b, ws_b, _, _ = init_simulation(
            cfg_brine; output_path=joinpath(tmpdir, "brine")
        )
        rock_mask_b = st_brine.markers.core.tm .< 3
        st_brine.markers.core.tkm[rock_mask_b] .= 260.0
        st_brine.markers.core.XWsolidm[rock_mask_b] .= 0.0
        st_brine.markers.core.XWsolidm0[rock_mask_b] .= 0.0
        st_brine.grids.tk1 .= 260.0
        interpolate_markers_to_grid!(
            st_brine,
            coords_b,
            cfg_brine;
            p2m_workspace=ws_b.p2m,
            thread_buffers=ws_b.thread_buffers,
            interp_arrays=ws_b.interp_arrays,
            rock_sums=ws_b.rock_sums,
            rock_p_raw=ws_b.rock_p_raw,
            rock_halo_p=ws_b.rock_halo_p,
        )
        solve_gravity!(st_brine, coords_b, cfg_brine)
        solve_thermomechanical_iterations!(
            st_brine, coords_b, cfg_brine, ws_b; dt_step_initial=st_brine.dt
        )
        xw_max_brine = maximum(st_brine.markers.core.XWsolidm[rock_mask_b])
        res_brine = maximum(st_brine.markers.core.etafluidcur_inv_kphim[rock_mask_b])
        @test 1.0e-8 < xw_max_brine < 1.0
        # Liquid brine viscosity (~2e-3 Pa s) vs solid ice (1e12 Pa s) drops Darcy resistance > 10^13x
        @test 1.0e13 < (res_frozen / res_brine) < 1.0e17

        # Direct mutation guards on every remaining 2-D step consumer of effective_fluid_melting_temperature
        # and effective_venting_freeze_temperature:
        # (a) temperature-dependent fluid heat capacity (mode 1) and fluid_heat_capacity closure at 260 K
        cp_frozen_260 = Erebus.compute_rhocpfluidm(
            260.0, 1; tmfluidphase=effective_fluid_melting_temperature(cfg_frozen)
        )
        cp_brine_260 = Erebus.compute_rhocpfluidm(
            260.0, 1; tmfluidphase=effective_fluid_melting_temperature(cfg_brine)
        )
        @test 1.5e6 < (cp_brine_260 - cp_frozen_260) < 3.0e6
        @test isapprox(
            Erebus.fluid_heat_capacity(cfg_brine)(260.0),
            cfg_brine.materials.rhocpfluidm[1];
            atol=1.0e-6,
        )

        # (b) _assess_thermal_nonlinear_state ice-window detection inside [251.55, 253.55] K
        st_frozen.grids.tk1 .= 251.0
        st_frozen.grids.tk2 .= 252.5
        copyto!(ws_f.thermal.tk2_prev_iter, st_frozen.grids.tk1)
        Erebus._compute_rock_pore_fraction!(
            ws_f.thermal.phi_rock_p, ws_f.thermal.w_rock_sum, st_frozen, coords_f, nothing
        )
        nl_frozen = Erebus._assess_thermal_nonlinear_state(
            st_frozen.grids, ws_f.thermal, coords_f, cfg_frozen, nothing, true, st_frozen.dt
        )
        st_brine.grids.tk1 .= 251.0
        st_brine.grids.tk2 .= 252.5
        copyto!(ws_b.thermal.tk2_prev_iter, st_brine.grids.tk1)
        Erebus._compute_rock_pore_fraction!(
            ws_b.thermal.phi_rock_p, ws_b.thermal.w_rock_sum, st_brine, coords_b, nothing
        )
        nl_brine = Erebus._assess_thermal_nonlinear_state(
            st_brine.grids, ws_b.thermal, coords_b, cfg_brine, nothing, true, st_brine.dt
        )
        @test !nl_frozen[3]
        @test nl_brine[3]
        @test isapprox(nl_frozen[2], 0.0; atol=1.0e-12)
        @test 1.0 < nl_brine[2] < 50.0

        # (c) solve_thermal_energy! latent-heat buffering across [251.55, 253.55] K
        st_frozen.grids.tk1 .= 251.8
        st_frozen.grids.tk2 .= 251.8
        st_frozen.grids.HR .= 20.0
        st_frozen.dt = 1.0e5
        Erebus.solve_thermal_energy!(st_frozen, coords_f, cfg_frozen, ws_f; titer=1)
        st_brine.grids.tk1 .= 251.8
        st_brine.grids.tk2 .= 251.8
        st_brine.grids.HR .= 20.0
        st_brine.dt = 1.0e5
        Erebus.solve_thermal_energy!(st_brine, coords_b, cfg_brine, ws_b; titer=1)
        dT_center_f = st_frozen.grids.tk2[5, 5] - 251.8
        dT_center_b = st_brine.grids.tk2[5, 5] - 251.8
        # Latent heat absorption inside [251.55, 253.55] K holds warming well below pure sensible heating
        @test 2.0 < (dT_center_f / dT_center_b) < 50.0

        # (d) apply_subgrid_temperature_diffusion! tmfluidphase keyword (mode 1 fallback heat capacity)
        #     plus custom tmfluidphase = 250 K with brine_freezing_active = false in interpolate_markers_to_grid!
        tkm_sub_f = fill(260.0, length(st_frozen.markers))
        tkm_sub_b = fill(260.0, length(st_brine.markers))
        st_frozen.grids.tk1 .= 265.0
        st_frozen.grids.DT .= 0.0
        tksum_tmp = zeros(Float64, size(st_frozen.grids.tk1))
        rhocpsum_tmp = zeros(Float64, size(st_frozen.grids.tk1))
        Erebus.apply_subgrid_temperature_diffusion!(
            st_frozen.markers.core.xm,
            st_frozen.markers.core.ym,
            st_frozen.markers.core.tm,
            tkm_sub_f,
            st_frozen.markers.core.phim,
            st_frozen.grids.tk1,
            st_frozen.grids.DT,
            tksum_tmp,
            rhocpsum_tmp,
            1.0e8,
            length(st_frozen.markers),
            1;
            coords=coords_f,
            dsubgridt=1.0,
            tmfluidphase=effective_fluid_melting_temperature(cfg_frozen.thermodynamics),
        )
        fill!(tksum_tmp, 0.0)
        fill!(rhocpsum_tmp, 0.0)
        Erebus.apply_subgrid_temperature_diffusion!(
            st_brine.markers.core.xm,
            st_brine.markers.core.ym,
            st_brine.markers.core.tm,
            tkm_sub_b,
            st_brine.markers.core.phim,
            st_frozen.grids.tk1,
            st_frozen.grids.DT,
            tksum_tmp,
            rhocpsum_tmp,
            1.0e8,
            length(st_brine.markers),
            1;
            coords=coords_b,
            dsubgridt=1.0,
            tmfluidphase=effective_fluid_melting_temperature(cfg_brine.thermodynamics),
        )
        # Liquid brine has higher volumetric heat capacity than solid ice at 260 K, slowing subgrid relaxation
        @test 1.0e-4 <
            (mean_f = sum(tkm_sub_f[rock_mask_f]) / count(rock_mask_f)) -
            (sum(tkm_sub_b[rock_mask_b]) / count(rock_mask_b)) <
            2.0

        cfg_custom_tm = override_config(
            cfg_frozen, Dict("thermodynamics.tmfluidphase" => 250.0)
        )
        st_ctm = deepcopy(st_frozen)
        st_ctm.markers.core.tkm[rock_mask_f] .= 252.0
        st_frozen.markers.core.tkm[rock_mask_f] .= 252.0
        interpolate_markers_to_grid!(
            st_frozen,
            coords_f,
            cfg_frozen;
            p2m_workspace=ws_f.p2m,
            thread_buffers=ws_f.thread_buffers,
            interp_arrays=ws_f.interp_arrays,
            rock_sums=ws_f.rock_sums,
            rock_p_raw=ws_f.rock_p_raw,
            rock_halo_p=ws_f.rock_halo_p,
        )
        interpolate_markers_to_grid!(
            st_ctm,
            coords_f,
            cfg_custom_tm;
            p2m_workspace=ws_f.p2m,
            thread_buffers=ws_f.thread_buffers,
            interp_arrays=ws_f.interp_arrays,
            rock_sums=ws_f.rock_sums,
            rock_p_raw=ws_f.rock_p_raw,
            rock_halo_p=ws_f.rock_halo_p,
        )
        @test 1.0e13 <
            (
                maximum(st_frozen.markers.core.etafluidcur_inv_kphim[rock_mask_f]) /
                maximum(st_ctm.markers.core.etafluidcur_inv_kphim[rock_mask_f])
            ) <
            1.0e17

        # (e) Surface cryogenic venting seal (_refresh_venting_rate! / effective_venting_freeze_temperature)
        #     at 260 K with dt_seal = 2.0 K: fully sealed below 271.15 K when brine is off, unsealed above 251.55 K when brine is on
        cfg_v_off = override_config(
            cfg_frozen,
            Dict(
                "venting.active" => true,
                "venting.ice_sealing" => true,
                "venting.dt_seal" => 2.0,
                "venting.k_seal_min_ratio" => 1.0e-8,
            ),
        )
        cfg_v_on = override_config(
            cfg_brine,
            Dict(
                "venting.active" => true,
                "venting.ice_sealing" => true,
                "venting.dt_seal" => 2.0,
                "venting.k_seal_min_ratio" => 1.0e-8,
            ),
        )
        st_frozen.grids.tk1 .= 260.0
        st_frozen.grids.pf .= 5.0e7
        st_frozen.grids.pr .= 1.0e7
        st_frozen.grids.PHI .= 0.25
        st_frozen.dt = 1.0
        fill!(st_frozen.grids.S_vent_grid, 0.0)
        Erebus._refresh_venting_rate!(st_frozen, coords_f, cfg_v_off)
        st_brine.grids.tk1 .= 260.0
        st_brine.grids.pf .= 5.0e7
        st_brine.grids.pr .= 1.0e7
        st_brine.grids.PHI .= 0.25
        st_brine.dt = 1.0
        fill!(st_brine.grids.S_vent_grid, 0.0)
        Erebus._refresh_venting_rate!(st_brine, coords_b, cfg_v_on)
        vent_sum_off = sum(abs, st_frozen.grids.S_vent_grid)
        vent_sum_on = sum(abs, st_brine.grids.S_vent_grid)
        @test 500.0 < (vent_sum_on / max(vent_sum_off, 1.0e-30)) < 1.0e12

        # (f) Buffered P2M path (solver.p2m_mode = :buffered), assemble_and_solve_hydromechanical! venting,
        #     and step-level diffuse_and_update_markers! execution at 260 K
        cfg_buf_f = override_config(cfg_v_off, Dict("solver.p2m_mode" => :buffered))
        cfg_buf_b = override_config(cfg_v_on, Dict("solver.p2m_mode" => :buffered))
        st_frozen.markers.core.tkm[rock_mask_f] .= 260.0
        st_brine.markers.core.tkm[rock_mask_b] .= 260.0
        interpolate_markers_to_grid!(
            st_frozen,
            coords_f,
            cfg_buf_f;
            p2m_workspace=ws_f.p2m,
            thread_buffers=ws_f.thread_buffers,
            interp_arrays=ws_f.interp_arrays,
            rock_sums=ws_f.rock_sums,
            rock_p_raw=ws_f.rock_p_raw,
            rock_halo_p=ws_f.rock_halo_p,
        )
        interpolate_markers_to_grid!(
            st_brine,
            coords_b,
            cfg_buf_b;
            p2m_workspace=ws_b.p2m,
            thread_buffers=ws_b.thread_buffers,
            interp_arrays=ws_b.interp_arrays,
            rock_sums=ws_b.rock_sums,
            rock_p_raw=ws_b.rock_p_raw,
            rock_halo_p=ws_b.rock_halo_p,
        )
        @test 1.0e13 <
            (
                maximum(st_frozen.markers.core.etafluidcur_inv_kphim[rock_mask_f]) /
                maximum(st_brine.markers.core.etafluidcur_inv_kphim[rock_mask_b])
            ) <
            1.0e17
        Erebus.assemble_and_solve_hydromechanical!(
            st_brine,
            coords_b,
            cfg_v_on,
            ws_b;
            titer=1,
            iplast=1,
            cur_betasolid=cfg_v_on.poroelasticity.betasolid,
            cur_betafluid=cfg_v_on.poroelasticity.betafluid,
        )
        @test all(isfinite, st_brine.grids.pf)
        Erebus.diffuse_and_update_markers!(st_brine, coords_b, cfg_brine, ws_b)
        @test maximum(st_brine.markers.core.etafluidcur_inv_kphim[rock_mask_b]) < 1.0e14
    end
end

@testset "Triple-Oxygen Anomaly Conventions (Kita 2024; Guo & Eiler 2007)" begin
    # Ryugu C0002 major breunnerite benchmark (Kita et al. 2024 Table 2: d18O = +21.3, d17O = +11.4)
    cap_lin = compute_cap_delta17O(11.4, 21.3; convention=:linear, slope=0.52)
    @test isapprox(cap_lin, 11.4 - 0.52 * 21.3; atol=1.0e-12)
    @test 0.30 < cap_lin < 0.35

    cap_log = compute_cap_delta17O(11.4, 21.3; convention=:logarithmic, beta=0.528)
    @test 0.20 < cap_log < 0.30
    @test 0.04 < abs(cap_lin - cap_log) < 0.20

    # Guo & Eiler (2007 Eq. 3) power-law check on initial water (d18O = 28.1, d17O = 17.7, lambda = 0.5164)
    cap_pow = compute_cap_delta17O(17.7, 28.1; convention=:power, lambda=0.5164)
    @test 3.10 < cap_pow < 3.25

    @test_throws DomainError compute_cap_delta17O(-1000.0, 10.0; convention=:logarithmic)
    @test_throws DomainError compute_cap_delta17O(10.0, -1005.0; convention=:power)
    @test_throws DomainError compute_cap_delta17O(10.0, 20.0; slope=0.10)
    @test_throws ArgumentError compute_cap_delta17O(10.0, 20.0; convention=:unknown)
end

@testset "Carbonate-Water and Inter-Carbonate 18O Fractionation (Zheng 1999; Horita 2014; Chacko 2008)" begin
    # Zheng (1999, Table 3 & text p. 114): dolomite-water = 39.10 (0 C) and 31.79 (25 C)
    @test isapprox(
        carbonate_water_18O_fractionation(:dolomite, 273.15; model=:zheng1999),
        39.10;
        atol=0.015,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:dolomite, 298.15; model=:zheng1999),
        31.79;
        atol=0.015,
    )

    # Zheng (1999) enrichment hierarchy at 298.15 K: siderite > ankerite > magnesite > dolomite > calcite > aragonite
    a_sid = carbonate_water_18O_fractionation(:siderite, 298.15; model=:zheng1999)
    a_ank = carbonate_water_18O_fractionation(:ankerite, 298.15; model=:zheng1999)
    a_mag = carbonate_water_18O_fractionation(:magnesite, 298.15; model=:zheng1999)
    a_dol = carbonate_water_18O_fractionation(:dolomite, 298.15; model=:zheng1999)
    a_cal = carbonate_water_18O_fractionation(:calcite, 298.15; model=:zheng1999)
    a_ara = carbonate_water_18O_fractionation(:aragonite, 298.15; model=:zheng1999)
    @test 1.0 < (a_sid - a_ank) < 2.0
    @test 0.4 < (a_ank - a_mag) < 1.0
    @test 0.1 < (a_mag - a_dol) < 0.3
    @test 0.5 < (a_dol - a_cal) < 0.7
    @test 4.5 < (a_cal - a_ara) < 4.9

    # Remaining Zheng (1999, Table 3) mineral-water and quartz-referenced carbonate rows at 298.15 K
    @test isapprox(
        carbonate_water_18O_fractionation(:smithsonite, 298.15; model=:zheng1999),
        34.47;
        atol=0.02,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:rhodochrosite, 298.15; model=:zheng1999),
        33.46;
        atol=0.02,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:otavite, 298.15; model=:zheng1999),
        31.93;
        atol=0.02,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:strontianite, 298.15; model=:zheng1999),
        25.93;
        atol=0.02,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:cerussite, 298.15; model=:zheng1999),
        25.17;
        atol=0.02,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:witherite, 298.15; model=:zheng1999),
        24.90;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(
            :smithsonite, :witherite, 298.15; model=:zheng1999_qtz
        ),
        9.13;
        atol=0.02,
    )

    # Triangle closure on :zheng1999 vs quartz-referenced :zheng1999_qtz (Zheng 1999 p. 114: +4.44 vs +4.70)
    d_cal_ara_w = carbonate_mineral_18O_fractionation(
        :calcite, :aragonite, 298.15; model=:zheng1999
    )
    d_cal_ara_qtz = carbonate_mineral_18O_fractionation(
        :calcite, :aragonite, 298.15; model=:zheng1999_qtz
    )
    @test isapprox(d_cal_ara_w, a_cal - a_ara; atol=1.0e-12)
    @test isapprox(d_cal_ara_qtz, 4.44; atol=0.02)
    @test 0.20 < abs(d_cal_ara_w - d_cal_ara_qtz) < 0.30

    # Horita (2014) experimental calibrations and high-T decay
    @test isapprox(
        carbonate_water_18O_fractionation(:dolomite, 353.15; model=:horita2014),
        22.037;
        atol=0.01,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:calcite, 298.15; model=:horita2014),
        28.485;
        atol=0.01,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(:dolomite, :calcite, 353.15; model=:horita2014),
        2.564;
        atol=0.01,
    )

    # Chacko & Deines (2008, Table 2 & Fig. 1 canaries at 25 C = 298.15 K across mineral-water and mineral-calcite)
    @test isapprox(
        carbonate_water_18O_fractionation(:calcite, 298.15; model=:chacko2008),
        27.61;
        atol=0.02,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:dolomite, 298.15; model=:chacko2008),
        32.69;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(
            :magnesite, :calcite, 298.15; model=:chacko2008
        ),
        12.17;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(
            :rhodochrosite, :calcite, 298.15; model=:chacko2008
        ),
        2.46;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(:siderite, :calcite, 298.15; model=:chacko2008),
        2.41;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(:ankerite, :calcite, 298.15; model=:chacko2008),
        0.91;
        atol=0.02,
    )
    @test isapprox(co2_water_18O_fractionation(298.15; model=:chacko2008), 40.25; atol=0.02)

    # Strict domain guards: Chacko & Deines 6th-order polynomial MUST NEVER extrapolate below 273.15 K
    @test_throws DomainError carbonate_water_18O_fractionation(
        :calcite, 273.0; model=:chacko2008
    )
    @test_throws DomainError carbonate_water_18O_fractionation(
        :calcite, 253.0; model=:chacko2008, allow_extrapolation=true
    )
    @test_throws DomainError co2_water_18O_fractionation(
        253.0; model=:chacko2008, allow_extrapolation=true
    )
    @test_throws DomainError carbonate_water_18O_fractionation(
        :dolomite, 253.0; model=:zheng1999
    )
    @test 46.0 <
        carbonate_water_18O_fractionation(
            :dolomite, 253.15; model=:zheng1999, allow_extrapolation=true
        ) <
        47.5
    @test_throws ArgumentError carbonate_water_18O_fractionation(:olivine, 298.15)
    @test_throws ArgumentError carbonate_water_18O_fractionation(
        :calcite, 298.15; model=:invalid
    )
end

@testset "Bhattacharjee et al. (2025) DFT Tables: 18O, Triple-O Theta, 13C, and 26Mg" begin
    # Cross-check against experimental CO2-water (Brenninkmeijer et al. 1983: 40.29 at 298.15 K; DFT within 1 permil)
    co2_w_298 = co2_water_18O_fractionation(298.0; model=:bhattacharjee2025)
    @test 39.8 < co2_w_298 < 40.1
    @test isapprox(co2_water_triple_O_theta(273.0), 0.52285979; atol=1.0e-6)

    # Upper table boundary (T = 643.0 K and T = 1073.0 K) and off-grid midpoint (295.5 K) continuity
    m_293 = carbonate_water_18O_fractionation(:magnesite, 293.0; model=:bhattacharjee2025)
    m_2955 = carbonate_water_18O_fractionation(:magnesite, 295.5; model=:bhattacharjee2025)
    m_298 = carbonate_water_18O_fractionation(:magnesite, 298.0; model=:bhattacharjee2025)
    @test 0.5 < (m_293 - m_2955) < 0.8
    @test 0.5 < (m_2955 - m_298) < 0.8
    @test isapprox(
        carbonate_water_18O_fractionation(:magnesite, 473.0; model=:bhattacharjee2025),
        11.47605192;
        atol=1.0e-6,
    )
    @test isapprox(
        carbonate_water_18O_fractionation(:magnesite, 643.0; model=:bhattacharjee2025),
        4.41236901;
        atol=1.0e-6,
    )
    # Hydrous and amorphous Mg-carbonate phases across 18O, triple-O theta, 13C, and 26Mg
    for phase in (:hydromagnesite, :nesquehonite, :amc, :lansfordite)
        @test 35.0 <
            carbonate_water_18O_fractionation(phase, 273.0; model=:bhattacharjee2025) <
            41.0
        @test 0.522 < carbonate_water_triple_O_theta(phase, 273.0) < 0.526
        @test 11.0 <
            carbonate_co2_13C_fractionation(phase, 273.0; model=:bhattacharjee2025) <
            17.0
        @test -2.0 < carbonate_mg_26Mg_fractionation(phase, 273.0) < 2.0
    end
    @test isapprox(
        carbonate_mineral_18O_fractionation(
            :magnesite, :dolomite, 298.0; model=:bhattacharjee2025
        ),
        carbonate_water_18O_fractionation(:magnesite, 298.0; model=:bhattacharjee2025) -
        carbonate_water_18O_fractionation(:dolomite, 298.0; model=:bhattacharjee2025);
        atol=1.0e-12,
    )
    @test 0.5280 < carbonate_water_triple_O_theta(:magnesite, 643.0) < 0.5283
    @test 0.5234 < carbonate_water_triple_O_theta(:lansfordite, 273.0) < 0.5236

    # C^1 continuity across 273.0 K into sub-zero brine domain
    eps_t = 1.0e-4
    f_hi = carbonate_water_18O_fractionation(
        :dolomite, 273.0 + eps_t; model=:bhattacharjee2025, allow_extrapolation=true
    )
    f_0 = carbonate_water_18O_fractionation(
        :dolomite, 273.0; model=:bhattacharjee2025, allow_extrapolation=true
    )
    f_lo = carbonate_water_18O_fractionation(
        :dolomite, 273.0 - eps_t; model=:bhattacharjee2025, allow_extrapolation=true
    )
    slope_hi = (f_hi - f_0) / eps_t
    slope_lo = (f_0 - f_lo) / eps_t
    @test isapprox(slope_hi, slope_lo; rtol=1.0e-5)

    # Critical sign guard on Dolomite-CO2 13C (spreadsheet header says dolomite-CO2 = -9.48, paper Fig. 5b proves CO2-dolomite)
    dol_co2_273 = carbonate_co2_13C_fractionation(
        :dolomite, 273.0; model=:bhattacharjee2025
    )
    dol_co2_473 = carbonate_co2_13C_fractionation(
        :dolomite, 473.0; model=:bhattacharjee2025
    )
    @test 9.40 < dol_co2_273 < 9.55
    @test -3.50 < dol_co2_473 < -3.30
    @test 18.5 < abs(dol_co2_273 - (-9.47642)) < 19.5
    @test -6.5 <
        carbonate_co2_13C_fractionation(:magnesite, 1073.0; model=:bhattacharjee2025) <
        0.5

    # Magnesium 26Mg/24Mg: anhydrous magnesite (<0), AMC (-0.0065 at 273 K), hydrous hydromagnesite (>0),
    # and Yoshimura et al. (2024) dolomite (-1.593 permil at 298.15 K, intensifying at colder T)
    mg_mag = carbonate_mg_26Mg_fractionation(:magnesite, 273.0)
    mg_amc = carbonate_mg_26Mg_fractionation(:amc, 273.0)
    mg_hmag = carbonate_mg_26Mg_fractionation(:hydromagnesite, 273.0)
    mg_dol_298 = carbonate_mg_26Mg_fractionation(:dolomite, 298.15; model=:yoshimura2024)
    mg_dol_273 = carbonate_mg_26Mg_fractionation(:dolomite, 273.15; model=:yoshimura2024)
    @test -2.65 < mg_mag < -2.58
    @test isapprox(mg_amc, -0.00652; atol=1.0e-4)
    @test 1.25 < mg_hmag < 1.32
    @test isapprox(mg_dol_298, -1.5931; atol=1.0e-3)
    @test isapprox(mg_dol_273, -1.8981; atol=1.0e-3)
    @test mg_dol_273 < mg_dol_298

    # Structural integrity across all 24 Bhattacharjee et al. (2025) lookup tables (7 18O, 6 theta, 6 13C, 5 26Mg):
    # exact tuple lengths, strict monotonicity of 18O with T, tight per-family leave-one-out 1/T^2 smoothness,
    # and third-difference outlier guards catching single-entry transcription errors down to ~1e-3 permil / 1e-5 theta
    tables_75_18o = (
        Erebus.BHATT25_18O_DOL_W,
        Erebus.BHATT25_18O_MAG_W,
        Erebus.BHATT25_18O_HYDROMAG_W,
        Erebus.BHATT25_18O_NESQUE_W,
        Erebus.BHATT25_18O_AMC_W,
        Erebus.BHATT25_18O_LANSFORD_W,
        Erebus.BHATT25_18O_CO2_W,
    )
    for tbl in tables_75_18o
        @test length(tbl) == 75
        @test all(tbl[i] > tbl[i + 1] for i in 1:74)
        max_d3 = maximum(
            abs(tbl[i] - 3.0 * tbl[i + 1] + 3.0 * tbl[i + 2] - tbl[i + 3]) for i in 1:72
        )
        @test max_d3 < 0.003
    end
    for tbl in (
        Erebus.BHATT25_THETA_MAG_W,
        Erebus.BHATT25_THETA_HYDROMAG_W,
        Erebus.BHATT25_THETA_NESQUE_W,
        Erebus.BHATT25_THETA_AMC_W,
        Erebus.BHATT25_THETA_LANSFORD_W,
        Erebus.BHATT25_THETA_CO2_W,
    )
        @test length(tbl) == 75
        max_loo_th = maximum(
            begin
                x_m = 1.0e6 / (273.0 + 5.0 * (i - 2))^2
                x_0 = 1.0e6 / (273.0 + 5.0 * (i - 1))^2
                x_p = 1.0e6 / (273.0 + 5.0 * i)^2
                y_hat =
                    tbl[i - 1] + ((x_0 - x_m) / (x_p - x_m)) * (tbl[i + 1] - tbl[i - 1])
                abs(tbl[i] - y_hat)
            end for i in 2:74
        )
        @test max_loo_th < 3.0e-6
    end
    for tbl in (
        Erebus.BHATT25_13C_DOL_CO2,
        Erebus.BHATT25_13C_MAG_CO2,
        Erebus.BHATT25_13C_HYDROMAG_CO2,
        Erebus.BHATT25_13C_NESQUE_CO2,
        Erebus.BHATT25_13C_AMC_CO2,
        Erebus.BHATT25_13C_LANSFORD_CO2,
    )
        @test length(tbl) == 161
        max_d3 = maximum(
            abs(tbl[i] - 3.0 * tbl[i + 1] + 3.0 * tbl[i + 2] - tbl[i + 3]) for i in 1:158
        )
        @test max_d3 < 0.0015
    end
    for tbl in (
        Erebus.BHATT25_26MG_MAG_AQ,
        Erebus.BHATT25_26MG_HYDROMAG_AQ,
        Erebus.BHATT25_26MG_NESQUE_AQ,
        Erebus.BHATT25_26MG_LANSFORD_AQ,
        Erebus.BHATT25_26MG_AMC_AQ,
    )
        @test length(tbl) == 161
        max_d3 = maximum(
            abs(tbl[i] - 3.0 * tbl[i + 1] + 3.0 * tbl[i + 2] - tbl[i + 3]) for i in 1:158
        )
        @test max_d3 < 2.0e-4
    end

    # Boundary and argument error contracts
    @test_throws DomainError carbonate_water_18O_fractionation(
        :magnesite, 272.999; model=:bhattacharjee2025
    )
    @test_throws DomainError carbonate_water_18O_fractionation(
        :magnesite, 239.999; model=:bhattacharjee2025, allow_extrapolation=true
    )
    @test_throws DomainError carbonate_water_18O_fractionation(
        :magnesite, 643.001; model=:bhattacharjee2025
    )
    @test_throws DomainError carbonate_co2_13C_fractionation(
        :magnesite, 1073.001; model=:bhattacharjee2025
    )
    @test_throws ArgumentError carbonate_water_18O_fractionation(
        :unknown_mineral, 298.0; model=:bhattacharjee2025
    )
    @test_throws ArgumentError carbonate_water_triple_O_theta(:calcite, 298.0)
    @test_throws ArgumentError carbonate_co2_13C_fractionation(
        :calcite, 298.0; model=:bhattacharjee2025
    )
    @test_throws ArgumentError carbonate_mg_26Mg_fractionation(
        :calcite, 298.0; model=:bhattacharjee2025
    )
    @test_throws ArgumentError carbonate_mg_26Mg_fractionation(
        :magnesite, 298.0; model=:yoshimura2024
    )
end

@testset "Serpentine-Water 18O, Deines (2004/2005) Siderite Erratum, DIC, and Gas 13C" begin
    # Wenner & Taylor (1971) vs Saccocia et al. (2009) domain guard
    @test isapprox(
        serpentine_water_18O_fractionation(301.15; model=:wenner1971), 12.50; atol=0.01
    )
    @test isapprox(
        serpentine_water_18O_fractionation(344.15; model=:wenner1971), 8.47; atol=0.01
    )
    @test isapprox(
        serpentine_water_18O_fractionation(623.15; model=:saccocia2009), -0.492; atol=0.01
    )
    @test_throws DomainError serpentine_water_18O_fractionation(
        298.15; model=:saccocia2009, allow_extrapolation=true
    )

    # Deines (2004) + 2005 Erratum tested directly against shipped DEINES04_13BETA table
    # (siderite C1 = -2.82764 vs 2004 misprinted C1 = +0.45599; plus aragonite-calcite 4.12 permil at 25 C)
    sid_cal_300 = carbonate_mineral_13C_fractionation(
        :siderite, :calcite, 300.0; model=:deines2004
    )
    sid_coeffs = Erebus.DEINES04_13BETA.siderite
    sid_misprint_coeffs = (
        sid_coeffs[1], 0.45599, sid_coeffs[3], sid_coeffs[4], sid_coeffs[5]
    )
    sid_cal_300_misprint =
        Erebus._eval_deines04_13beta(sid_misprint_coeffs, 300.0) -
        Erebus._eval_deines04_13beta(Erebus.DEINES04_13BETA.calcite, 300.0)
    @test 0.65 < sid_cal_300 < 0.75
    @test 10.5 < abs(sid_cal_300_misprint - sid_cal_300) < 11.5
    # Deines (2004, p. 2664 & Fig. 2): aragonite (+4.12 permil at 25 C; fit within <0.1 permil),
    # magnesite (+6.32), dolomite (+2.29), and rhodochrosite (-1.55) relative to calcite at 300 K
    arag_cal_298 = carbonate_mineral_13C_fractionation(
        :aragonite, :calcite, 298.15; model=:deines2004
    )
    @test isapprox(arag_cal_298, 4.12; atol=0.06)
    @test isapprox(
        carbonate_mineral_13C_fractionation(:magnesite, :calcite, 300.0; model=:deines2004),
        6.32;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_13C_fractionation(:dolomite, :calcite, 300.0; model=:deines2004),
        2.29;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_13C_fractionation(
            :rhodochrosite, :calcite, 300.0; model=:deines2004
        ),
        -1.55;
        atol=0.02,
    )
    @test isapprox(
        carbonate_mineral_13C_fractionation(
            :magnesite, :dolomite, 300.0; model=:bhattacharjee2025
        ),
        carbonate_co2_13C_fractionation(:magnesite, 300.0; model=:bhattacharjee2025) -
        carbonate_co2_13C_fractionation(:dolomite, 300.0; model=:bhattacharjee2025);
        atol=1.0e-12,
    )
    # Horita (2014) dolomite-CO2 13C crossover near 200 C (473.15 K: +0.022 permil) and dolomite-calcite 18O (+1.318 permil)
    @test isapprox(
        carbonate_co2_13C_fractionation(:dolomite, 473.15; model=:horita2014),
        0.0218;
        atol=1.0e-3,
    )
    @test isapprox(co2_water_18O_fractionation(298.15; model=:chacko2008), 40.25; atol=0.02)
    @test isapprox(
        carbonate_mineral_18O_fractionation(:dolomite, :calcite, 473.15; model=:horita2014),
        1.3179;
        atol=1.0e-3,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(:calcite, :dolomite, 473.15; model=:horita2014),
        -1.3179;
        atol=1.0e-3,
    )
    @test isapprox(
        carbonate_mineral_18O_fractionation(
            :dolomite, :dolomite, 473.15; model=:horita2014
        ),
        0.0;
        atol=1.0e-14,
    )
    @test 4.8 <
        carbonate_mineral_18O_fractionation(
            :dolomite, :calcite, 298.15; model=:chacko2008
        ) <
        5.3
    @test_throws DomainError carbonate_mineral_13C_fractionation(
        :siderite, :calcite, 270.0; model=:deines2004
    )
    @test_throws ArgumentError carbonate_mineral_13C_fractionation(
        :amc, :calcite, 300.0; model=:deines2004
    )

    # Zhang, Quay & Wilbur (1995, Table 3 seawater benchmark at 23.2 C = 296.35 K)
    T_z = 273.15 + 23.2
    eps_sum = dic_co2_13C_fractionation(
        T_z, 0.0050, 0.8715, 0.1235; mode=:species_sum, output=:epsilon
    )
    eps_sw = dic_co2_13C_fractionation(
        T_z, 0.0050, 0.8715, 0.1235; mode=:seawater_fit, output=:epsilon
    )
    lna_sum = dic_co2_13C_fractionation(
        T_z, 0.0050, 0.8715, 0.1235; mode=:species_sum, output=:ln_alpha
    )
    @test isapprox(eps_sum, 7.82; atol=0.02)
    @test isapprox(eps_sw, 8.09; atol=0.02)
    @test isapprox(lna_sum, 7.794; atol=0.01)
    # Sum-tolerance consistency when one fraction carries +5e-7 rounding overshoot
    @test isapprox(
        dic_co2_13C_fractionation(298.15, 0.0, 1.0 + 5.0e-7, 0.0; output=:epsilon),
        7.9275;
        atol=1.0e-4,
    )

    # Explicit discrimination against the two published Zhang et al. (1995) Abstract typos
    eps_co2aq_25 = dic_co2_13C_fractionation(
        298.15, 1.0, 0.0, 0.0; mode=:species_sum, output=:epsilon
    )
    eps_hco3_25 = dic_co2_13C_fractionation(
        298.15, 0.0, 1.0, 0.0; mode=:species_sum, output=:epsilon
    )
    @test isapprox(eps_co2aq_25, -1.1875; atol=0.01)
    @test 0.22 < abs(eps_co2aq_25 - (-0.0049 * 25.0 - 1.31)) < 0.27
    @test isapprox(eps_hco3_25, 7.9275; atol=0.01)
    @test 0.65 < abs(eps_hco3_25 - (-0.141 * 25.0 + 10.78)) < 0.70
    @test_throws DomainError dic_co2_13C_fractionation(298.15, 0.5, 0.5, 0.2)

    # Gas-phase CO2-CO and CO2-CH4: independent cross-check of Bhattacharjee (2026) vs Richet (1977) at 273.15 K
    b_co2_co_253 = gas_carbon_13C_fractionation(
        :co2_co, 253.0; model=:bhattacharjee2026, allow_extrapolation=true
    )
    b_co2_co_291 = gas_carbon_13C_fractionation(:co2_co, 291.0; model=:bhattacharjee2026)
    b_co2_co_273 = gas_carbon_13C_fractionation(:co2_co, 273.15; model=:bhattacharjee2026)
    r_co2_co_273 = gas_carbon_13C_fractionation(:co2_co, 273.15; model=:richet1977)
    @test isapprox(b_co2_co_253, 103.3; atol=1.0e-12)
    @test isapprox(b_co2_co_291, 84.5; atol=1.0e-12)
    @test isapprox(b_co2_co_273, r_co2_co_273; atol=0.15)
    @test isapprox(
        gas_carbon_13C_fractionation(
            :co2_ch4, 253.0; model=:bhattacharjee2026, allow_extrapolation=true
        ),
        82.7;
        atol=1.0e-12,
    )
    @test isapprox(
        gas_carbon_13C_fractionation(:co2_ch4, 291.0; model=:bhattacharjee2026),
        67.3;
        atol=1.0e-12,
    )
    # Cross-check CO2-CH4 at 273.15 K (DFT vs Richet 1977 anharmonic zero-point offset ~3.8 permil) and 350 K bound
    b_co2_ch4_273 = gas_carbon_13C_fractionation(:co2_ch4, 273.15; model=:bhattacharjee2026)
    r_co2_ch4_273 = gas_carbon_13C_fractionation(:co2_ch4, 273.15; model=:richet1977)
    @test isapprox(b_co2_ch4_273, r_co2_ch4_273; atol=4.0)
    @test 50.0 <
        gas_carbon_13C_fractionation(:co2_ch4, 350.0; model=:bhattacharjee2026) <
        53.5
    @test isapprox(
        gas_carbon_13C_fractionation(:co2_ch4, 873.15; model=:richet1977), 11.47; atol=0.02
    )
    # Richet (1977) off-grid midpoint (310.0 K), strict decreasing monotonicity across all 18 knots, and sub-zero continuation (253.0 K)
    r_co2_co_310 = gas_carbon_13C_fractionation(:co2_co, 310.0; model=:richet1977)
    r_co2_co_253 = gas_carbon_13C_fractionation(
        :co2_co, 253.0; model=:richet1977, allow_extrapolation=true
    )
    @test 75.0 < r_co2_co_310 < 82.0
    @test 102.0 < r_co2_co_253 < 105.5
    for pair in (:co2_co, :co2_ch4)
        vals_richet = [
            gas_carbon_13C_fractionation(pair, tk; model=:richet1977) for
            tk in Erebus.RICHET77_T_K
        ]
        @test all(vals_richet[i] > vals_richet[i + 1] for i in 1:17)
    end
    @test_throws DomainError gas_carbon_13C_fractionation(
        :co2_co, 400.0; model=:bhattacharjee2026, allow_extrapolation=true
    )
    @test_throws DomainError dic_co2_13C_fractionation(
        290.0, 0.01, 0.98, 0.01; mode=:seawater_fit
    )
end

@testset "Ternary Fe0-FeS-Fe_ox Non-Sulfide Iron Redox Diagnostic (Grewal & Zhang 2026)" begin
    # CI / Ryugu benchmark (Grewal & Zhang 2026, pp. 128-130, Fig. 2 & Table 1):
    # zero Fe0, ~65% non-sulfide Fe (f_Fe_sulfide = 0.35 accounting for (Fe,Ni)0.835S pyrrhotite),
    # sulfate-corrected Fe_bulk = 18.57 * 1.08 = 20.06 wt%, input V_Fe_ox = 2.63 -> V_Fe^nS = 2.63, O_Fe,nS = 4.91 wt% (Table 1: 4.9 +/- 0.1 wt%)
    res_ci = compute_nonsulfide_iron_redox(0.0, 0.35, 0.65, 2.63; Fe_bulk_wtpct=20.06)
    @test isapprox(res_ci.V_Fe_nS, 2.63; atol=1.0e-12)
    @test isapprox(res_ci.O_Fe_nS_wtpct, 4.91; atol=0.02)
    @test 2.38 < res_ci.V_Fe_bulk < 2.45

    # V_Fe^nS invariance to pyrrhotite cation-deficiency V_sulfide (2.0 vs 16/7)
    res_pyr = compute_nonsulfide_iron_redox(
        0.0, 0.35, 0.65, 2.63; V_sulfide=16.0 / 7.0, Fe_bulk_wtpct=20.06
    )
    @test isapprox(res_pyr.V_Fe_nS, res_ci.V_Fe_nS; atol=1.0e-14)
    @test 0.08 < (res_pyr.V_Fe_bulk - res_ci.V_Fe_bulk) < 0.12

    # Near-pure-sulfide renormalization guard and 1 + 5e-7 single-component rounding tolerance
    res_near_s = compute_nonsulfide_iron_redox(0.0, 1.0 - 1.0e-6, 1.0e-6, 3.0)
    @test isapprox(res_near_s.V_Fe_nS, 3.0; atol=1.0e-10)
    @test 1.4 < abs(res_near_s.V_Fe_nS - 1.5) < 1.6
    res_tol_ox = compute_nonsulfide_iron_redox(0.0, 0.0, 1.0 + 5.0e-7, 2.5)
    @test isapprox(res_tol_ox.V_Fe_nS, 2.5; atol=1.0e-12)

    # Direct marker mole-pool diagnostic: Ryugu/CI mixed Fe2+ (37% of Fe_ox) + Fe3+ (63% of Fe_ox) + FeS (35% of Fe_tot),
    # metal-bearing CR/CM mixed Fe0 + Fe2+ + Fe3+ + FeS, ultra-trace non-sulfide (1e-12 mol alongside 1.0 mol FeS), and reduced E-chondrite
    res_ryugu_m = compute_marker_nonsulfide_iron_redox(
        0.0, 0.37 * 0.65, 0.63 * 0.65, 0.35; Fe_bulk_wtpct=20.06
    )
    @test isapprox(res_ryugu_m.V_Fe_nS, 2.63; atol=1.0e-12)
    @test isapprox(res_ryugu_m.O_Fe_nS_wtpct, 4.91; atol=0.02)
    res_m = compute_marker_nonsulfide_iron_redox(0.25, 0.25, 0.25, 0.25; Fe_bulk_wtpct=20.0)
    @test isapprox(res_m.V_Fe_ox, 2.50; atol=1.0e-12)
    @test isapprox(res_m.V_Fe_nS, (0.50 / 0.75) * 2.50; atol=1.0e-12)
    @test isapprox(res_m.Fe_nS_wtpct, 15.0; atol=1.0e-12)
    res_trace = compute_marker_nonsulfide_iron_redox(1.0e-12, 0.0, 1.0e-12, 1.0)
    @test isapprox(res_trace.V_Fe_nS, 1.50; atol=1.0e-12)
    res_eh = compute_marker_nonsulfide_iron_redox(0.60, 0.0, 0.0, 0.40)
    @test isapprox(res_eh.V_Fe_nS, 0.0; atol=1.0e-14)
    @test isnan(res_eh.O_Fe_nS_wtpct)

    # Error contracts (including verifying DomainError reports failing f_nS rather than f_S)
    err_ns = try
        compute_nonsulfide_iron_redox(0.0, 1.0, 0.0, 2.5)
        nothing
    catch e
        e
    end
    @test err_ns isa DomainError
    @test isapprox(err_ns.val, 0.0; atol=1.0e-15)
    @test_throws DomainError compute_nonsulfide_iron_redox(0.2, 0.2, 0.2, 2.5)
    @test_throws DomainError compute_nonsulfide_iron_redox(0.0, 0.5, 0.5, 3.2)
    @test_throws DomainError compute_marker_nonsulfide_iron_redox(0.0, 0.0, 0.0, 1.0)
end
