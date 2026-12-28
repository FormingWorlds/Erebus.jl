using Erebus
using Erebus.Config
using Erebus.Physics
using Erebus.Numerics
using Erebus.Geometry
using Erebus.Particles
using Test
using TOML

_mean(x) = sum(x) / length(x)

@testset "Reaction Pathways & Thermodynamic Coupling" begin
    @testset "ReactionConfig Schema & Bounds Validation" begin
        cfg_def = ReactionConfig()
        @test cfg_def.active == true
        @test cfg_def.hydration_active == true
        @test cfg_def.dehydration_active == true
        @test cfg_def.hydration_mode == 1
        @test cfg_def.dehydration_mode == 2
        @test isapprox(cfg_def.delta_H, 40_000.0; rtol=1e-12)
        @test isapprox(cfg_def.delta_S, 60.0; rtol=1e-12)
        @test isapprox(cfg_def.c_I, 543.0; rtol=1e-12)
        @test isapprox(cfg_def.alpha_relaxation, 0.5; rtol=1e-12)
        @test isapprox(cfg_def.p_cavitation, 1.0e7; rtol=1e-12)
        @test cfg_def.equilibrium_mode === :univariant
        @test isapprox(cfg_def.dT_dehydration, 10.0; rtol=1e-12)
        @test isapprox(cfg_def.tkerrmax, 1.0e-3; rtol=1e-12)

        # SimulationConfig inclusion
        sim_cfg = default_config()
        @test sim_cfg.reaction isa ReactionConfig
        @test validate_config(sim_cfg) === nothing

        # Validation error cases
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; hydration_mode=5))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; dehydration_mode=0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; delta_H=-1000.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; delta_S=0.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; alpha_relaxation=0.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; alpha_relaxation=1.5))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; pfcoeff=-0.1))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; p_cavitation=-1.0e6))
        )
    end

    @testset "Travis et al. (2018) Mode 3 Reaction Parameters" begin
        # Literature calibration: Travis et al. (2018) [DOI: 10.1111/maps.13138]
        # Kinetic parameters: Sxo_T = 2.0e-11 s^-1, To_T = 293.0 K, Ea_T = 63.8 kJ/mol
        cfg_t4 = ReactionConfig()
        @test hasproperty(cfg_t4, :Sxo_T)
        @test hasproperty(cfg_t4, :To_T)
        @test hasproperty(cfg_t4, :Ea_T)
        @test isapprox(cfg_t4.Sxo_T, 2.0e-11; rtol=1e-12)
        @test isapprox(cfg_t4.To_T, 293.0; rtol=1e-12)
        @test isapprox(cfg_t4.Ea_T, 63.8e3; rtol=1e-12)

        # Validation rejects unphysical parameters (Ea_T < 0, Sxo_T <= 0, To_T <= 0)
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; Ea_T=-1.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; Sxo_T=0.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; reaction=ReactionConfig(; To_T=-10.0))
        )

        # Mode 3 reaction rate scaling with Sxo_T
        # Reaction characteristic timescale Delta_tr scales inversely with Sxo_T
        dt_base = Erebus.compute_Δtreaction(400.0, 0.1, 3; cfg=cfg_t4)
        cfg_double_sxo = ReactionConfig(; Sxo_T=4.0e-11)
        dt_double = Erebus.compute_Δtreaction(400.0, 0.1, 3; cfg=cfg_double_sxo)
        @test isapprox(dt_base / dt_double, 2.0; rtol=1e-10)
    end

    @testset "ReactionConfig TOML Serialization Round-Trip" begin
        sim_cfg = default_config()
        custom_react = ReactionConfig(;
            hydration_active=false,
            dtreaction_hydration=2.0e10,
            dtreaction_dehydration=5.0e7,
            delta_H=42_000.0,
            delta_S=62.0,
            alpha_relaxation=0.75,
            p_cavitation=2.0e7,
        )
        sim_cfg_custom = SimulationConfig(; reaction=custom_react)
        toml_str = sprint(save_config, sim_cfg_custom)
        @test occursin("[reaction]", toml_str)
        @test occursin("hydration_active = false", toml_str)

        loaded_cfg = load_config(toml_str)
        @test loaded_cfg.reaction.hydration_active == false
        @test isapprox(loaded_cfg.reaction.dtreaction_hydration, 2.0e10; rtol=1e-12)
        @test isapprox(loaded_cfg.reaction.dtreaction_dehydration, 5.0e7; rtol=1e-12)
        @test isapprox(loaded_cfg.reaction.delta_H, 42_000.0; rtol=1e-12)
        @test isapprox(loaded_cfg.reaction.delta_S, 62.0; rtol=1e-12)
        @test isapprox(loaded_cfg.reaction.alpha_relaxation, 0.75; rtol=1e-12)
        @test isapprox(loaded_cfg.reaction.p_cavitation, 2.0e7; rtol=1e-12)
    end

    @testset "Equilibrium Direction and Continuous Phase Boundary" begin
        # Clausius-Clapeyron equilibrium temperature: Teq = (ΔH + Pf*ΔV) / ΔS
        # At Pf = 0: Teq = 40000 / 60 = 666.67 K
        # At Pf = 30 MPa (3.0e7 Pa): Teq = (40000 + 3e7 * 1.2867e-6) / 60 ≈ 670.64 K
        Pf = 3.0e7
        T_cold = 500.0
        T_hot = 750.0
        XW_init = 0.5

        # Cold regime: Gibbs free energy favors hydrated serpentine (forward reaction)
        dG_cold_eq = compute_gibbs_free_energy(
            T_cold, Pf, 1.0 - XW_init, XW_init, 1.0e11, 1.0e10
        )
        K_cold = compute_reaction_constant(T_cold, Pf, dG_cold_eq)
        XW_eq_cold = inv(K_cold + 1.0)
        @test XW_eq_cold > XW_init
        @test XW_eq_cold > 0.90

        # Hot regime: Gibbs free energy favors dry silicate + steam (reverse reaction)
        dG_hot_eq = compute_gibbs_free_energy(
            T_hot, Pf, 1.0 - XW_init, XW_init, 1.0e11, 1.0e10
        )
        K_hot = compute_reaction_constant(T_hot, Pf, dG_hot_eq)
        XW_eq_hot = inv(K_hot + 1.0)
        @test XW_eq_hot < XW_init
        @test XW_eq_hot < 0.35

        # Finite-rate relaxation at Δt < Δtr
        dG_cold_half = compute_gibbs_free_energy(
            T_cold, Pf, 1.0 - XW_init, XW_init, 5.0e9, 1.0e10
        )
        K_half = compute_reaction_constant(T_cold, Pf, dG_cold_half)
        XW_half = inv(K_half + 1.0)
        @test XW_init < XW_half < XW_eq_cold
    end

    @testset "Two-Way Kinetics Timescales with ReactionConfig" begin
        cfg = ReactionConfig(;
            c_I=543.0, b_I=2.5e-4, A_I=1.0e-11, To_B=293.0, Tscl_B=10.0, Sxo_B=2.0e-11
        )
        phi = 0.2

        # Mode 1 Gaussian (hydration) has minimum timescale (fastest rate) at T = c_I
        tr_opt = compute_Δtreaction(543.0, phi, 1; cfg=cfg)
        tr_sub = compute_Δtreaction(443.0, phi, 1; cfg=cfg)
        tr_sup = compute_Δtreaction(643.0, phi, 1; cfg=cfg)
        @test tr_opt < tr_sub
        @test tr_opt < tr_sup
        @test isapprox(tr_sub, tr_sup; rtol=1e-8)

        # Mode 2 Pseudo-Arrhenius (dehydration) decreases monotonically with temperature
        tr_dehyd_cool = compute_Δtreaction(650.0, phi, 2; cfg=cfg)
        tr_dehyd_hot = compute_Δtreaction(750.0, phi, 2; cfg=cfg)
        @test tr_dehyd_hot < tr_dehyd_cool
        @test tr_dehyd_hot > 0.0

        # Mode 9 Constant Timescale with explicit direction selection
        tr_const_hyd = compute_Δtreaction(500.0, phi, 9; cfg=cfg, is_hydration=true)
        tr_const_deh = compute_Δtreaction(700.0, phi, 9; cfg=cfg, is_hydration=false)
        @test isapprox(tr_const_hyd, cfg.dtreaction_hydration; rtol=1e-12)
        @test isapprox(tr_const_deh, cfg.dtreaction_dehydration; rtol=1e-12)
    end

    @testset "Exothermic Hydration: Physical Invariants & Fluid Suction" begin
        c17 = GridCoordinates(GridConfig(; Nx=17, Ny=17, xsize=10_000.0, ysize=10_000.0))
        marknum = 100
        props = setup_marker_properties(marknum, c17)
        (
            xm,
            ym,
            tm,
            tkm,
            sxxm,
            sxym,
            etavpm,
            phim,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            Fm,
        ) = props

        tm .= 1
        xm .= 5000.0
        ym .= 5000.0
        phim .= 0.20
        phinewm .= 0.20
        pfm0 .= 1.0e7

        # Initially anhydrous silicate
        XWsolidm0 .= 0.05
        XWsolidm .= 0.05

        tk2 = fill(500.0, c17.Ny1, c17.Nx1)
        pf = fill(1.0e7, c17.Ny1, c17.Nx1)

        DMP = zeros(Float64, c17.Ny1, c17.Nx1)
        DHP = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPF = zeros(Float64, c17.Ny1, c17.Nx1)
        DMPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DHPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPFSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        WTPSUM = zeros(Float64, c17.Ny1, c17.Nx1)

        dt = 1.0e8

        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            dt,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=ReactionConfig(; equilibrium_mode=:solid_solution),
        )

        # 1. Hydration progression: wet silicate fraction increases
        @test _mean(XWsolidm) > 0.05

        # 2. Porosity decreases
        @test _mean(phinewm) < 0.20

        # 3. Latent heat release: DHP > 0 (exothermic heating)
        max_dhp = maximum(DHP)
        @test max_dhp > 0.0
        @test minimum(DHP) >= -1e-15

        # 4. Fluid suction: DQPF < 0 (water consumed from pore space)
        min_dqpf = minimum(DQPF)
        @test min_dqpf < 0.0
        @test maximum(DQPF) <= 1e-15

        # 5. Closed-box exact water mass conservation and decoupled phase volume rates
        MH2O_mol = M_H2O
        MD_mol = 0.120
        rho_s0_ref =
            (MD_mol + MH2O_mol * XWsolidm0[1]) /
            (Erebus.VDˢ * (1.0 - XWsolidm0[1]) + Erebus.VWˢ * XWsolidm0[1])
        rho_s1_ref =
            (MD_mol + MH2O_mol * XWsolidm[1]) /
            (Erebus.VDˢ * (1.0 - XWsolidm[1]) + Erebus.VWˢ * XWsolidm[1])
        rho0_ref = rho_s0_ref * (1.0 - phim[1]) + 1000.0 * phim[1]
        rho1_ref = rho_s1_ref * (1.0 - phinewm[1]) + 1000.0 * phinewm[1]
        RV_ref = rho1_ref / rho0_ref
        gamma_mass_ref =
            (rho_s0_ref * (1.0 - phim[1]) * RV_ref - rho_s1_ref * (1.0 - phinewm[1])) / dt
        # Volumes per mole of silicate: the solid, and the rock with its pores
        V_solid(X) = Erebus.VDˢ * (1.0 - X) + Erebus.VWˢ * X
        V_rock0 = V_solid(XWsolidm0[1]) / (1.0 - phim[1])
        V_rock1 = V_solid(XWsolidm[1]) / (1.0 - phinewm[1])
        dV_solid = V_solid(XWsolidm[1]) - V_solid(XWsolidm0[1])
        # The volumes are exact to a few rounding errors of 1 rock volume
        @test isapprox(maximum(DMP), dV_solid / V_rock1 / dt; atol=8.0 * eps() / dt)
        @test isapprox(min_dqpf, gamma_mass_ref / 1000.0; rtol=1e-12)
        @test isapprox(
            maximum(DMP) + min_dqpf,
            (V_rock1 - V_rock0) / V_rock1 / dt;
            atol=8.0 * eps() / dt,
        )

        delta_m_mineral_water = sum(
            begin
                rho_s0 =
                    (MD_mol + MH2O_mol * XWsolidm0[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm0[m]) + Erebus.VWˢ * XWsolidm0[m])
                rho_f0 = 1000.0
                rho0 = rho_s0 * (1.0 - phim[m]) + rho_f0 * phim[m]

                rho_s1 =
                    (MD_mol + MH2O_mol * XWsolidm[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm[m]) + Erebus.VWˢ * XWsolidm[m])
                rho_f1 = 1000.0
                rho1 = rho_s1 * (1.0 - phinewm[m]) + rho_f1 * phinewm[m]
                RV = rho1 / rho0

                mw1 =
                    (1.0 - phinewm[m]) * (1.0 / RV) * (XWsolidm[m] * MH2O_mol) /
                    (Erebus.VDˢ * (1.0 - XWsolidm[m]) + Erebus.VWˢ * XWsolidm[m])
                mw0 =
                    (1.0 - phim[m]) * (XWsolidm0[m] * MH2O_mol) /
                    (Erebus.VDˢ * (1.0 - XWsolidm0[m]) + Erebus.VWˢ * XWsolidm0[m])
                mw1 - mw0
            end for m in 1:marknum
        )
        delta_m_pore_water = sum(
            begin
                rho_s0 =
                    (MD_mol + MH2O_mol * XWsolidm0[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm0[m]) + Erebus.VWˢ * XWsolidm0[m])
                rho_f0 = 1000.0
                rho0 = rho_s0 * (1.0 - phim[m]) + rho_f0 * phim[m]

                rho_s1 =
                    (MD_mol + MH2O_mol * XWsolidm[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm[m]) + Erebus.VWˢ * XWsolidm[m])
                rho_f1 = 1000.0
                rho1 = rho_s1 * (1.0 - phinewm[m]) + rho_f1 * phinewm[m]
                RV = rho1 / rho0

                1000.0 * (phinewm[m] * (1.0 / RV) - phim[m])
            end for m in 1:marknum
        )
        @test isapprox(delta_m_mineral_water + delta_m_pore_water, 0.0; atol=1e-10)
    end

    @testset "Endothermic Dehydration: Physical Invariants & Pore Overpressure" begin
        c17 = GridCoordinates(GridConfig(; Nx=17, Ny=17, xsize=10_000.0, ysize=10_000.0))
        marknum = 100
        props = setup_marker_properties(marknum, c17)
        (
            xm,
            ym,
            tm,
            tkm,
            sxxm,
            sxym,
            etavpm,
            phim,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            Fm,
        ) = props

        tm .= 1
        xm .= 5000.0
        ym .= 5000.0
        phim .= 0.10
        phinewm .= 0.10
        pfm0 .= 3.0e7

        # Initially hydrous serpentine
        XWsolidm0 .= 0.95
        XWsolidm .= 0.95

        tk2 = fill(750.0, c17.Ny1, c17.Nx1)
        pf = fill(3.0e7, c17.Ny1, c17.Nx1)

        DMP = zeros(Float64, c17.Ny1, c17.Nx1)
        DHP = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPF = zeros(Float64, c17.Ny1, c17.Nx1)
        DMPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DHPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPFSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        WTPSUM = zeros(Float64, c17.Ny1, c17.Nx1)

        dt = 1.0e6

        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            dt,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=ReactionConfig(; equilibrium_mode=:solid_solution),
        )

        # 1. Dehydration progression: wet silicate fraction decreases
        @test _mean(XWsolidm) < 0.95

        # 2. Porosity increases
        @test _mean(phinewm) > 0.10

        # 3. Latent heat sink: DHP < 0 (endothermic cooling)
        min_dhp = minimum(DHP)
        @test min_dhp < 0.0
        @test maximum(DHP) <= 1e-15

        # 4. Fluid overpressure: DQPF > 0
        max_dqpf = maximum(DQPF)
        @test max_dqpf > 0.0
        @test minimum(DQPF) >= -1e-15

        # 5. Closed-box exact water mass conservation and decoupled phase volume rates
        MH2O_mol = M_H2O
        MD_mol = 0.120
        rho_s0_deh =
            (MD_mol + MH2O_mol * XWsolidm0[1]) /
            (Erebus.VDˢ * (1.0 - XWsolidm0[1]) + Erebus.VWˢ * XWsolidm0[1])
        rho_s1_deh =
            (MD_mol + MH2O_mol * XWsolidm[1]) /
            (Erebus.VDˢ * (1.0 - XWsolidm[1]) + Erebus.VWˢ * XWsolidm[1])
        rho0_deh = rho_s0_deh * (1.0 - phim[1]) + 1000.0 * phim[1]
        rho1_deh = rho_s1_deh * (1.0 - phinewm[1]) + 1000.0 * phinewm[1]
        RV_deh = rho1_deh / rho0_deh
        gamma_mass_deh =
            (rho_s0_deh * (1.0 - phim[1]) * RV_deh - rho_s1_deh * (1.0 - phinewm[1])) / dt
        # Volumes per mole of silicate: the solid, and the rock with its pores
        V_solid(X) = Erebus.VDˢ * (1.0 - X) + Erebus.VWˢ * X
        V_rock0 = V_solid(XWsolidm0[1]) / (1.0 - phim[1])
        V_rock1 = V_solid(XWsolidm[1]) / (1.0 - phinewm[1])
        dV_solid = V_solid(XWsolidm[1]) - V_solid(XWsolidm0[1])
        # The volumes are exact to a few rounding errors of 1 rock volume
        @test isapprox(minimum(DMP), dV_solid / V_rock1 / dt; atol=8.0 * eps() / dt)
        @test isapprox(max_dqpf, gamma_mass_deh / 1000.0; rtol=1e-12)
        @test isapprox(
            minimum(DMP) + max_dqpf,
            (V_rock1 - V_rock0) / V_rock1 / dt;
            atol=8.0 * eps() / dt,
        )
        delta_m_mineral_water = sum(
            begin
                rho_s0 =
                    (MD_mol + MH2O_mol * XWsolidm0[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm0[m]) + Erebus.VWˢ * XWsolidm0[m])
                rho_f0 = 1000.0
                rho0 = rho_s0 * (1.0 - phim[m]) + rho_f0 * phim[m]

                rho_s1 =
                    (MD_mol + MH2O_mol * XWsolidm[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm[m]) + Erebus.VWˢ * XWsolidm[m])
                rho_f1 = 1000.0
                rho1 = rho_s1 * (1.0 - phinewm[m]) + rho_f1 * phinewm[m]
                RV = rho1 / rho0

                mw1 =
                    (1.0 - phinewm[m]) * (1.0 / RV) * (XWsolidm[m] * MH2O_mol) /
                    (Erebus.VDˢ * (1.0 - XWsolidm[m]) + Erebus.VWˢ * XWsolidm[m])
                mw0 =
                    (1.0 - phim[m]) * (XWsolidm0[m] * MH2O_mol) /
                    (Erebus.VDˢ * (1.0 - XWsolidm0[m]) + Erebus.VWˢ * XWsolidm0[m])
                mw1 - mw0
            end for m in 1:marknum
        )
        delta_m_pore_water = sum(
            begin
                rho_s0 =
                    (MD_mol + MH2O_mol * XWsolidm0[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm0[m]) + Erebus.VWˢ * XWsolidm0[m])
                rho_f0 = 1000.0
                rho0 = rho_s0 * (1.0 - phim[m]) + rho_f0 * phim[m]

                rho_s1 =
                    (MD_mol + MH2O_mol * XWsolidm[m]) /
                    (Erebus.VDˢ * (1.0 - XWsolidm[m]) + Erebus.VWˢ * XWsolidm[m])
                rho_f1 = 1000.0
                rho1 = rho_s1 * (1.0 - phinewm[m]) + rho_f1 * phinewm[m]
                RV = rho1 / rho0

                1000.0 * (phinewm[m] * (1.0 / RV) - phim[m])
            end for m in 1:marknum
        )
        @test isapprox(delta_m_mineral_water + delta_m_pore_water, 0.0; atol=1e-10)
    end

    @testset "Dynamic Hydrofracture Coupling to Fluid Overpressure" begin
        kphi = 1.0e-15
        sigma_t = 1.0e7

        # Sub-critical effective pressure: Pt - Pf = 2.0e7 > -sigma_t -> no fracture
        keff_sub = compute_hydrofracture_permeability(
            kphi, 2.0e7, sigma_t; active=true, kappa_frac=1.0e3, gamma=1.0, kmax=1.0e-9
        )
        @test isapprox(keff_sub, kphi; rtol=1e-10)

        # Super-critical overpressure: Pt - Pf = -2.0e7 <= -sigma_t -> fracture active
        keff_frac = compute_hydrofracture_permeability(
            kphi, -2.0e7, sigma_t; active=true, kappa_frac=1.0e3, gamma=1.0, kmax=1.0e-9
        )
        @test keff_frac > kphi
        @test keff_frac <= 1.0e-9
    end

    @testset "Reaction Activation Switches and Picard Under-Relaxation" begin
        c17 = GridCoordinates(GridConfig(; Nx=17, Ny=17, xsize=10_000.0, ysize=10_000.0))
        marknum = 10
        props = setup_marker_properties(marknum, c17)
        (
            xm,
            ym,
            tm,
            tkm,
            sxxm,
            sxym,
            etavpm,
            phim,
            phinewm,
            pfm0,
            XWsolidm,
            XWsolidm0,
            Fm,
        ) = props

        tm .= 1
        xm .= 5000.0
        ym .= 5000.0
        phim .= 0.20
        phinewm .= 0.20
        pfm0 .= 1.0e7
        XWsolidm0 .= 0.05
        XWsolidm .= 0.05

        tk2 = fill(500.0, c17.Ny1, c17.Nx1)
        pf = fill(1.0e7, c17.Ny1, c17.Nx1)

        DMP = zeros(Float64, c17.Ny1, c17.Nx1)
        DHP = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPF = zeros(Float64, c17.Ny1, c17.Nx1)
        DMPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DHPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPFSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        WTPSUM = zeros(Float64, c17.Ny1, c17.Nx1)

        # 1. Total deactivation switch
        cfg_inactive = ReactionConfig(; active=false)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_inactive,
        )
        @test all(iszero, DMP)
        @test all(iszero, DHP)
        @test all(iszero, DQPF)

        # 2. Hydration deactivation switch
        cfg_no_hyd = ReactionConfig(; hydration_active=false)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_no_hyd,
        )
        @test isapprox(_mean(XWsolidm), 0.05; atol=1e-12)

        # 3. Picard relaxation midpoint check
        XW_prev = 0.10
        XWsolidm .= XW_prev
        XWsolidm0 .= 0.05
        cfg_unrelaxed = ReactionConfig(; alpha_relaxation=1.0)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            2;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_unrelaxed,
        )
        XW_unrelaxed = _mean(XWsolidm)

        # Run relaxed with alpha = 0.5 from same initial state
        XWsolidm .= XW_prev
        XWsolidm0 .= 0.05
        cfg_relax = ReactionConfig(; alpha_relaxation=0.5)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            2;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_relax,
        )
        XW_relaxed = _mean(XWsolidm)
        @test isapprox(XW_relaxed, 0.5 * XW_unrelaxed + 0.5 * XW_prev; rtol=1e-10)

        # 4. Dehydration deactivation switch
        tk_hot = fill(750.0, c17.Ny1, c17.Nx1)
        XWsolidm0 .= 0.95
        XWsolidm .= 0.95
        cfg_no_deh = ReactionConfig(; dehydration_active=false)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk_hot,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_no_deh,
        )
        @test isapprox(_mean(XWsolidm), 0.95; atol=1e-12)

        # 5. Timestep 1 backload branch (mutates XWsolidm0 and phim to match markers)
        XWsolidm .= 0.50
        XWsolidm0 .= 0.10
        phinewm .= 0.25
        phim .= 0.10
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            1,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=ReactionConfig(; equilibrium_mode=:solid_solution),
        )
        @test isapprox(_mean(XWsolidm0), _mean(XWsolidm); rtol=1e-10)
        @test isapprox(_mean(phim), _mean(phinewm); rtol=1e-10)

        # 6. Cavitation floor clamping
        pf_neg = fill(-5.0e7, c17.Ny1, c17.Nx1)
        cfg_cav = ReactionConfig(; p_cavitation=1.0e7)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf_neg,
            tk2,
            tm,
            xm,
            ym,
            XWsolidm0,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_cav,
        )
        @test all(pfm0 .>= -1.0e7)

        # 7. compute_thermochemical_iteration_outcome with non-default pferrmax
        dmp_dummy = zeros(5, 5)
        pf_a = fill(1.0e6, 5, 5)
        pf_b = fill(1.0e6 + 50.0, 5, 5)
        @test compute_thermochemical_iteration_outcome(
            dmp_dummy, pf_a, pf_b, 3; pferrmax=100.0
        )
        @test !compute_thermochemical_iteration_outcome(
            dmp_dummy, pf_a, pf_b, 3; pferrmax=10.0
        )

        # 8. DomainError guard on NaN and out-of-bounds marker wet fraction
        XW_nan = copy(XWsolidm0)
        XW_nan[1] = NaN
        @test_throws DomainError perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XW_nan,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
        )
        XW_neg = copy(XWsolidm0)
        XW_neg[1] = -0.1
        @test_throws DomainError perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XW_neg,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
        )
        XW_excess = copy(XWsolidm0)
        XW_excess[1] = 1.2
        @test_throws DomainError perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XW_excess,
            XWsolidm,
            phim,
            phinewm,
            pfm0,
            marknum,
            1.0e8,
            2,
            1;
            coords=c17,
        )

        # 9. Large-extent hydration step with fast kinetics
        cfg_fast_hyd = ReactionConfig(; dtreaction_hydration=1.0e5, hydration_mode=9)
        XW_init_hyd = fill(0.05, marknum)
        XW_out_hyd = fill(0.05, marknum)
        phi_init_hyd = fill(0.50, marknum)
        phi_out_hyd = fill(0.50, marknum)
        pfm0_hyd = fill(3.0e7, marknum)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            tk2,
            tm,
            xm,
            ym,
            XW_init_hyd,
            XW_out_hyd,
            phi_init_hyd,
            phi_out_hyd,
            pfm0_hyd,
            marknum,
            1.0e7,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_fast_hyd,
        )
        @test _mean(XW_out_hyd) > 0.85
        @test _mean(phi_out_hyd) < 0.35
        @test any(DHP .> 0.0)
        @test any(DQPF .< 0.0)
    end

    @testset "Hydrothermal Reaction Thermodynamic Anchors (Gerya 2019)" begin
        # Verify reaction enthalpy and entropy match Gerya (2019, Chapter 16) schematic demonstration values
        @test isapprox(Erebus.ΔHWD, 40000.0; atol=1e-12)
        @test isapprox(Erebus.ΔSWD, 60.0; atol=1e-12)

        # Equilibrium Clapeyron phase boundary: Teq(P) = (ΔH + P*ΔV) / ΔS
        # At P = 0: Teq = ΔH / ΔS = 40000 / 60 = 666.666... K
        T_eq_zero_p = Erebus.ΔHWD / Erebus.ΔSWD
        @test isapprox(T_eq_zero_p, 40000.0 / 60.0; atol=1e-12)
        @test isapprox(
            Erebus.compute_gibbs_free_energy(T_eq_zero_p, 0.0, 0.5, 0.5, 0.0, 1.0),
            0.0;
            atol=1e-10,
        )

        # At nonzero pore pressure P = 30 MPa (3.0e7 Pa):
        P_test = 3.0e7
        T_eq_p = (Erebus.ΔHWD + P_test * Erebus.ΔVWD) / Erebus.ΔSWD
        @test isapprox(T_eq_p, (40000.0 + 3.0e7 * Erebus.ΔVWD) / 60.0; atol=1e-12)
        @test isapprox(
            Erebus.compute_gibbs_free_energy(T_eq_p, P_test, 0.5, 0.5, 0.0, 1.0),
            0.0;
            atol=1e-10,
        )
    end

    @testset "Pore-Water-Limited Hydration Ceiling and Legacy Volume Mode" begin
        c17 = GridCoordinates(GridConfig(; Nx=17, Ny=17, xsize=10_000.0, ysize=10_000.0))
        marknum = 16
        tk_cold = fill(450.0, c17.Ny1, c17.Nx1)
        pf_high = fill(1.0e8, c17.Ny1, c17.Nx1)
        dt = 1.0e6
        cfg_fast = ReactionConfig(;
            hydration_mode=9,
            dtreaction_hydration=100.0,
            alpha_relaxation=1.0,
            fluid_overpressure_coupling=true,
        )

        xm = fill(5000.0, marknum)
        ym = fill(5000.0, marknum)
        tm = fill(Int32(1), marknum)
        DMP = zeros(Float64, c17.Ny1, c17.Nx1)
        DHP = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPF = zeros(Float64, c17.Ny1, c17.Nx1)
        DMPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DHPSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        DQPFSUM = zeros(Float64, c17.Ny1, c17.Nx1)
        WTPSUM = zeros(Float64, c17.Ny1, c17.Nx1)

        VH2O_val = M_H2O / 1000.0
        xw0_base = 1.0e-4
        prev_xw = xw0_base
        for phi0 in (1.0e-4, 0.01, 0.02, 0.05)
            XW0 = fill(xw0_base, marknum)
            XW1 = fill(xw0_base, marknum)
            phim = fill(phi0, marknum)
            phinewm = fill(phi0, marknum)
            pfm0 = fill(1.0e8, marknum)

            perform_thermochemical_reaction!(
                DMP,
                DHP,
                DMPSUM,
                DHPSUM,
                WTPSUM,
                pf_high,
                tk_cold,
                tm,
                xm,
                ym,
                XW0,
                XW1,
                phim,
                phinewm,
                pfm0,
                marknum,
                dt,
                2,
                1;
                coords=c17,
                DQPF=DQPF,
                DQPFSUM=DQPFSUM,
                cfg=cfg_fast,
            )

            xw_mean = _mean(XW1)
            phi_mean = _mean(phinewm)
            @test isapprox(phi_mean, Erebus.phimin; atol=1e-12)

            if phi0 <= Erebus.phimin
                @test isapprox(xw_mean, xw0_base; rtol=1e-12)
                @test all(iszero, DMP)
                @test all(iszero, DHP)
                @test all(iszero, DQPF)
            else
                vs0 = Erebus.VDˢ * (1.0 - xw0_base) + Erebus.VWˢ * xw0_base
                xf0 = phi0 * vs0 / ((1.0 - phi0) * Erebus.VH₂Oᶠ + phi0 * vs0)
                xs0 = 1.0 - xf0
                xh2ot = (xw0_base * xs0 + xf0) / (1.0 + xw0_base * xs0)
                xdt = 1.0 - xh2ot
                xw_ceil = Erebus._max_hydration_wet_fraction(
                    xw0_base, xh2ot, xdt, phi0, Erebus.VH₂Oᶠ, xw0_base
                )
                @test isapprox(xw_mean, xw_ceil; rtol=1e-12)
                @test xw_mean > prev_xw

                rho_s0 = (Erebus.MD + M_H2O * xw0_base) / vs0
                rho_f0 = 1000.0
                rho0 = rho_s0 * (1.0 - phi0) + rho_f0 * phi0
                vs1 = Erebus.VDˢ * (1.0 - xw_mean) + Erebus.VWˢ * xw_mean
                rho_s1 = (Erebus.MD + M_H2O * xw_mean) / vs1
                rho1 = rho_s1 * (1.0 - phi_mean) + rho_f0 * phi_mean
                RV = rho1 / rho0
                gamma_mass = (rho_s0 * (1.0 - phi0) * RV - rho_s1 * (1.0 - phi_mean)) / dt
                # The silicate stays in the solid, so only its volume per mole changes
                @test isapprox(
                    maximum(DMP), (1.0 - phi_mean) * (1.0 - vs0 / vs1) / dt; rtol=1e-11
                )
                @test isapprox(minimum(DQPF), gamma_mass / rho_f0; rtol=1e-12)
                @test isapprox(
                    maximum(DHP), -gamma_mass * (cfg_fast.delta_H / M_H2O); rtol=1e-12
                )
                @test isapprox(
                    maximum(DMP) + minimum(DQPF),
                    (1.0 - RV) / dt;  # change of the bulk volume at constant mass
                    rtol=1e-10,
                )
                dm_solid_h2o =
                    (1.0 - phi_mean) * (1.0 / RV) * (xw_mean * M_H2O) / vs1 -
                    (1.0 - phi0) * (xw0_base * M_H2O) / vs0
                dm_pore_h2o = rho_f0 * (phi_mean / RV - phi0)
                @test isapprox(dm_solid_h2o + dm_pore_h2o, 0.0; atol=1e-11)
            end
            prev_xw = xw_mean
        end

        # Uncoupled legacy volume mode (fluid_overpressure_coupling = false)
        cfg_uncoupled = ReactionConfig(;
            hydration_mode=9,
            dtreaction_hydration=100.0,
            alpha_relaxation=1.0,
            fluid_overpressure_coupling=false,
        )
        XW0_unc = fill(xw0_base, marknum)
        XW1_unc = fill(xw0_base, marknum)
        phim_unc = fill(0.05, marknum)
        phinewm_unc = fill(0.05, marknum)
        pfm0_unc = fill(1.0e8, marknum)
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf_high,
            tk_cold,
            tm,
            xm,
            ym,
            XW0_unc,
            XW1_unc,
            phim_unc,
            phinewm_unc,
            pfm0_unc,
            marknum,
            dt,
            2,
            1;
            coords=c17,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=cfg_uncoupled,
        )
        xw_unc = _mean(XW1_unc)
        phi_unc = _mean(phinewm_unc)
        vs0_u = Erebus.VDˢ * (1.0 - xw0_base) + Erebus.VWˢ * xw0_base
        rho_s0_u = (Erebus.MD + M_H2O * xw0_base) / vs0_u
        rho_s1_u =
            (Erebus.MD + M_H2O * xw_unc) /
            (Erebus.VDˢ * (1.0 - xw_unc) + Erebus.VWˢ * xw_unc)
        RV_unc =
            (rho_s1_u * (1.0 - phi_unc) + 1000.0 * phi_unc) /
            (rho_s0_u * 0.95 + 1000.0 * 0.05)
        @test isapprox(minimum(DMP), (1.0 - RV_unc) / dt; rtol=1e-12)
    end

    @testset "Under-relaxation scales the previous iterate to a new dt" begin
        c17 = GridCoordinates(GridConfig(; Nx=17, Ny=17, xsize=10_000.0, ysize=10_000.0))
        marknum = 100
        tk2 = fill(500.0, c17.Ny1, c17.Nx1)
        pf = fill(1.0e7, c17.Ny1, c17.Nx1)
        grid() = zeros(Float64, c17.Ny1, c17.Nx1)
        function fresh_markers()
            props = setup_marker_properties(marknum, c17)
            xm, ym, tm, _, _, _, _, phim, phinewm, pfm0, XW, XW0, _ = props
            tm .= 1
            xm .= 5000.0
            ym .= 5000.0
            phim .= 0.20
            phinewm .= 0.20
            pfm0 .= 1.0e7
            XW0 .= 0.05
            XW .= 0.05
            return (; xm, ym, tm, phim, phinewm, pfm0, XW, XW0)
        end
        function react!(mk, dt, titer; kw...)
            DMP = grid()
            perform_thermochemical_reaction!(
                DMP,
                grid(),
                grid(),
                grid(),
                grid(),
                pf,
                tk2,
                mk.tm,
                mk.xm,
                mk.ym,
                mk.XW0,
                mk.XW,
                mk.phim,
                mk.phinewm,
                mk.pfm0,
                marknum,
                dt,
                2,
                titer;
                coords=c17,
                DQPF=grid(),
                DQPFSUM=grid(),
                kw...,
            )
            return DMP
        end
        progress(mk) = maximum(abs, mk.XW .- mk.XW0)
        dt1 = 1.0e8
        dt2 = dt1 / 1.0e4

        # Fresh titer-1 reaction at the small step
        mk_fresh = fresh_markers()
        react!(mk_fresh, dt2, 1)
        p_fresh = progress(mk_fresh)

        # Titer 1 at dt1, then a cut: titer 2 at dt2 with the previous iterate from dt1
        mk = fresh_markers()
        react!(mk, dt1, 1)
        @test progress(mk) > 100.0 * p_fresh
        react!(mk, dt2, 2; dt_prev=dt1)
        @test 0.9 * p_fresh <= progress(mk) <= 1.1 * p_fresh

        # Without dt_prev the old blend with the dt1 iterate stays (default for direct callers)
        mk_old = fresh_markers()
        react!(mk_old, dt1, 1)
        react!(mk_old, dt2, 2)
        @test progress(mk_old) > 50.0 * p_fresh

        # A dt_prev 1 ULP away leaves the rates unchanged
        mk_a = fresh_markers()
        react!(mk_a, dt2, 1)
        DMP_a = react!(mk_a, dt2, 2)
        mk_b = fresh_markers()
        react!(mk_b, dt2, 1)
        DMP_b = react!(mk_b, dt2, 2; dt_prev=dt2 * (1.0 + 1.0e-15))
        @test isapprox(DMP_b, DMP_a; rtol=1e-10)
        @test_throws DomainError react!(fresh_markers(), dt2, 2; dt_prev=0.0)
        @test_throws DomainError react!(fresh_markers(), dt2, 2; dt_prev=NaN)
        @test_throws DomainError react!(fresh_markers(), 0.0, 2; dt_prev=dt2)

        # Both steps longer than the reaction time: both reach equilibrium, so the scale is 1
        rcfg = ReactionConfig()
        dtr = compute_Δtreaction(
            500.0, 0.20, rcfg.hydration_mode; cfg=rcfg, is_hydration=true
        )
        mk_eq = fresh_markers()
        react!(mk_eq, 2.0 * dtr, 1)
        p_eq = progress(mk_eq)
        mk_long = fresh_markers()
        react!(mk_long, 100.0 * dtr, 1)
        react!(mk_long, 2.0 * dtr, 2; dt_prev=100.0 * dtr)
        @test 0.9 * p_eq <= progress(mk_long) <= 1.1 * p_eq
    end

    @testset "Scaled iterate follows the log-odds kinetics" begin
        c17 = GridCoordinates(GridConfig(; Nx=17, Ny=17, xsize=10_000.0, ysize=10_000.0))
        marknum = 100
        tk2 = fill(500.0, c17.Ny1, c17.Nx1)
        pf = fill(1.0e7, c17.Ny1, c17.Nx1)
        grid() = zeros(Float64, c17.Ny1, c17.Nx1)
        function markers(XWstart, phi)
            props = setup_marker_properties(marknum, c17)
            xm, ym, tm, _, _, _, _, phim, phinewm, pfm0, XW, XW0, _ = props
            tm .= 1
            xm .= 5000.0
            ym .= 5000.0
            phim .= phi
            phinewm .= phi
            pfm0 .= 1.0e7
            XW0 .= XWstart
            XW .= XWstart
            return (; xm, ym, tm, phim, phinewm, pfm0, XW, XW0)
        end
        function react!(mk, dt, titer; rcfg=ReactionConfig(), T=500.0, dhp=grid(), kw...)
            perform_thermochemical_reaction!(
                grid(),
                dhp,
                grid(),
                grid(),
                grid(),
                pf,
                fill(T, c17.Ny1, c17.Nx1),
                mk.tm,
                mk.xm,
                mk.ym,
                mk.XW0,
                mk.XW,
                mk.phim,
                mk.phinewm,
                mk.pfm0,
                marknum,
                dt,
                2,
                titer;
                coords=c17,
                DQPF=grid(),
                DQPFSUM=grid(),
                cfg=rcfg,
                kw...,
            )
            return mk
        end
        rcfg = ReactionConfig()
        dtr = compute_Δtreaction(
            500.0, 0.45, rcfg.hydration_mode; cfg=rcfg, is_hydration=true
        )

        # Below the pore-water ceiling the scaled iterate equals a fresh call: the blend is exact
        # Step pairs (long, short) below, across and above the reaction time
        for XWstart in (0.05, 1.0e-3),
            (dt_long, dt_short) in ((0.5, 0.01), (2.0, 0.5), (100.0, 2.0))

            fresh = react!(markers(XWstart, 0.45), dt_short * dtr, 1)
            cut = react!(markers(XWstart, 0.45), dt_long * dtr, 1)
            react!(cut, dt_short * dtr, 2; dt_prev=dt_long * dtr)
            @test isapprox(cut.XW, fresh.XW; rtol=1e-8)
        end

        # At and below the pore-water ceiling the scale uses the time at which the clamped path stops
        for T in (300.0, 500.0),
            phi in (0.20, 0.05),
            (dt_long, dt_short) in ((0.5, 0.01), (1.0, 0.1), (1.0, 0.5), (2.0, 0.5))

            dtr_T = compute_Δtreaction(
                T, phi, rcfg.hydration_mode; cfg=rcfg, is_hydration=true
            )
            fresh = react!(markers(0.05, phi), dt_short * dtr_T, 1; T)
            cut = react!(markers(0.05, phi), dt_long * dtr_T, 1; T)
            react!(cut, dt_short * dtr_T, 2; T, dt_prev=dt_long * dtr_T)
            @test isapprox(cut.XW, fresh.XW; rtol=1e-8)
        end

        # Dehydration: the scaled iterate also equals a fresh call
        dtr_d = compute_Δtreaction(
            800.0, 0.45, rcfg.dehydration_mode; cfg=rcfg, is_hydration=false
        )
        for (dt_long, dt_short) in ((0.5, 0.01), (2.0, 0.5))
            fresh = react!(markers(0.9, 0.45), dt_short * dtr_d, 1; T=800.0)
            @test fresh.XW[1] < 0.9
            cut = react!(markers(0.9, 0.45), dt_long * dtr_d, 1; T=800.0)
            react!(cut, dt_short * dtr_d, 2; T=800.0, dt_prev=dt_long * dtr_d)
            @test isapprox(cut.XW, fresh.XW; rtol=1e-8)
        end

        # Without a reaction, a later iteration keeps the start fraction exactly and no latent heat
        for XWstart in (0.32, 0.05, 1.0e-3, 0.9)
            dhp = grid()
            mk0 = react!(
                markers(XWstart, 0.05),
                1.0,
                1;
                rcfg=ReactionConfig(; hydration_active=false),
            )
            react!(
                mk0, 1.0, 2; rcfg=ReactionConfig(; hydration_active=false), dt_prev=1.0, dhp
            )
            @test mk0.XW == mk0.XW0
            @test all(iszero, dhp)
        end

        # Each guard of the scale has a case only it covers
        # A pathway that is off blends with the unscaled previous iterate
        mk = markers(0.05, 0.45)
        mk.XW .= 0.3
        react!(mk, 0.5, 2; rcfg=ReactionConfig(; hydration_active=false), dt_prev=1.0)
        @test all(x -> isapprox(x, 0.175; rtol=1e-12), mk.XW)
        # No pore water: the clamped path does not move and the iterate stays at the ceiling
        mk = markers(0.05, 0.5e-4)
        mk.XW .= 0.3
        react!(mk, 0.5 * dtr, 2; dt_prev=dtr)
        @test mk.XW == mk.XW0
        # A previous iterate at the start value enters the blend exactly
        x1 = react!(markers(0.32, 0.45), 0.3 * dtr, 1).XW[1]
        mk = react!(markers(0.32, 0.45), 0.3 * dtr, 2; dt_prev=0.6 * dtr)
        @test all(==(0.5 * x1 + 0.5 * 0.32), mk.XW)
        # Without a cut the previous iterate enters the blend exactly
        for f in 0.05:0.05:0.95
            mk = react!(markers(0.05, 0.45), f * dtr, 1)
            x1 = mk.XW[1]
            react!(mk, f * dtr, 2; dt_prev=f * dtr)
            @test all(==(x1), mk.XW)
        end

        # A pathway that is off leaves the composition at its start value at every iteration
        off = ReactionConfig(; hydration_active=false)
        mk_off = react!(markers(0.05, 0.45), 0.5 * dtr, 1; rcfg=off)
        react!(mk_off, 0.01 * dtr, 2; rcfg=off, dt_prev=0.5 * dtr)
        @test isapprox(mk_off.XW, mk_off.XW0; rtol=1e-12)
        @test all(isfinite, mk_off.phinewm)
    end

    @testset "Sub-Freezing Liquid-Water Threshold and Skip-Reaction Invariance" begin
        c9 = GridCoordinates(GridConfig(; Nx=9, Ny=9, xsize=8_000.0, ysize=8_000.0))
        marknum = 16
        pf = fill(1.0e5, c9.Ny1, c9.Nx1)
        DMP = zeros(Float64, c9.Ny1, c9.Nx1)
        DHP = zeros(Float64, c9.Ny1, c9.Nx1)
        DQPF = zeros(Float64, c9.Ny1, c9.Nx1)
        DMPSUM = zeros(Float64, c9.Ny1, c9.Nx1)
        DHPSUM = zeros(Float64, c9.Ny1, c9.Nx1)
        DQPFSUM = zeros(Float64, c9.Ny1, c9.Nx1)
        WTPSUM = zeros(Float64, c9.Ny1, c9.Nx1)

        # 1. Sub-freezing solid ice (T <= tmfluidphase) never hydrates rock in any mode,
        #    and XW0 = 0.0 remains 0.0 without eps_comp = 1e-4 bound-water creation
        for hmode in (1, 2, 3, 9), T_ice in (200.0, 250.0, 273.0)
            props = setup_marker_properties(marknum, c9)
            xm, ym, tm, _, _, _, _, phim, phinewm, pfm0, XW, XW0, _ = props
            tm .= 1
            xm .= 4_000.0
            ym .= 4_000.0
            phim .= 0.35
            phinewm .= 0.35
            pfm0 .= 1.0e5
            XW0 .= 0.0
            XW .= 0.0
            tk_ice = fill(T_ice, c9.Ny1, c9.Nx1)
            rcfg = ReactionConfig(;
                active=true, hydration_mode=hmode, dtreaction_hydration=1.0e8
            )
            perform_thermochemical_reaction!(
                DMP,
                DHP,
                DMPSUM,
                DHPSUM,
                WTPSUM,
                pf,
                tk_ice,
                tm,
                xm,
                ym,
                XW0,
                XW,
                phim,
                phinewm,
                pfm0,
                marknum,
                3.15576e11,
                2,
                1;
                coords=c9,
                DQPF=DQPF,
                DQPFSUM=DQPFSUM,
                cfg=rcfg,
                tmfluidphase=273.0,
            )
            @test isapprox(maximum(abs, XW), 0.0; atol=1e-15)
            @test isapprox(phinewm, phim; rtol=1e-14)
            @test isapprox(maximum(abs, DHP), 0.0; atol=1e-15)
            @test isapprox(maximum(abs, DQPF), 0.0; atol=1e-15)
        end

        # 2. Picard under-relaxation bleed guard on titer > 1 when marker cools <= tmfluidphase
        props_p = setup_marker_properties(marknum, c9)
        xm_p, ym_p, tm_p, _, _, _, _, phim_p, phinewm_p, pfm0_p, XW_p, XW0_p, _ = props_p
        tm_p .= 1
        xm_p .= 4_000.0
        ym_p .= 4_000.0
        phim_p .= 0.35
        phinewm_p .= 0.05
        pfm0_p .= 1.0e5
        XW0_p .= 0.0
        XW_p .= 0.90
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            fill(260.0, c9.Ny1, c9.Nx1),
            tm_p,
            xm_p,
            ym_p,
            XW0_p,
            XW_p,
            phim_p,
            phinewm_p,
            pfm0_p,
            marknum,
            1.0e10,
            2,
            2;
            coords=c9,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=ReactionConfig(; hydration_mode=9, dtreaction_hydration=1.0e8),
            tmfluidphase=273.0,
        )
        @test isapprox(maximum(abs, XW_p), 0.0; atol=1e-15)
        @test isapprox(phinewm_p, phim_p; rtol=1e-14)
        @test isapprox(maximum(abs, DHP), 0.0; atol=1e-15)

        # 3. Custom tmfluidphase threshold discrimination: blocked at 264 K, active at 266 K
        for (T_try, should_react) in ((264.0, false), (266.0, true))
            props_c = setup_marker_properties(marknum, c9)
            xm_c, ym_c, tm_c, _, _, _, _, phim_c, phinewm_c, pfm0_c, XW_c, XW0_c, _ =
                props_c
            tm_c .= 1
            xm_c .= 4_000.0
            ym_c .= 4_000.0
            phim_c .= 0.35
            phinewm_c .= 0.35
            pfm0_c .= 1.0e5
            XW0_c .= 0.0
            XW_c .= 0.0
            perform_thermochemical_reaction!(
                DMP,
                DHP,
                DMPSUM,
                DHPSUM,
                WTPSUM,
                pf,
                fill(T_try, c9.Ny1, c9.Nx1),
                tm_c,
                xm_c,
                ym_c,
                XW0_c,
                XW_c,
                phim_c,
                phinewm_c,
                pfm0_c,
                marknum,
                1.0e10,
                2,
                1;
                coords=c9,
                DQPF=DQPF,
                DQPFSUM=DQPFSUM,
                cfg=ReactionConfig(; hydration_mode=9, dtreaction_hydration=1.0e8),
                tmfluidphase=265.0,
            )
            if should_react
                @test 0.95 < _mean(XW_c) <= 1.0
                @test 1.0e-3 < maximum(DHP) < 1.0e2
            else
                @test isapprox(_mean(XW_c), 0.0; atol=1e-15)
                @test isapprox(maximum(abs, DHP), 0.0; atol=1e-15)
            end
        end

        # 5. Wet-end boundary preservation: XW0 = 1.0 at hydration conditions stays 1.0 with zero source
        props_w = setup_marker_properties(marknum, c9)
        xm_w, ym_w, tm_w, _, _, _, _, phim_w, phinewm_w, pfm0_w, XW_w, XW0_w, _ = props_w
        tm_w .= 1
        xm_w .= 4_000.0
        ym_w .= 4_000.0
        phim_w .= 0.25
        phinewm_w .= 0.25
        pfm0_w .= 1.0e5
        XW0_w .= 1.0
        XW_w .= 1.0
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            fill(290.0, c9.Ny1, c9.Nx1),
            tm_w,
            xm_w,
            ym_w,
            XW0_w,
            XW_w,
            phim_w,
            phinewm_w,
            pfm0_w,
            marknum,
            1.0e10,
            2,
            1;
            coords=c9,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=ReactionConfig(; hydration_mode=9, dtreaction_hydration=1.0e8),
            tmfluidphase=273.0,
        )
        @test isapprox(_mean(XW_w), 1.0; atol=1e-15)
        @test isapprox(maximum(abs, DHP), 0.0; atol=1e-15)
        @test isapprox(maximum(abs, DQPF), 0.0; atol=1e-15)

        # 6. Equilibrium equality (XW_eq == XW0_cl) takes skip_rx without altering state
        T_eq_mid = 40_000.0 / 60.0
        props_eq = setup_marker_properties(marknum, c9)
        xm_e, ym_e, tm_e, _, _, _, _, phim_e, phinewm_e, pfm0_e, XW_e, XW0_e, _ = props_eq
        tm_e .= 1
        xm_e .= 4_000.0
        ym_e .= 4_000.0
        phim_e .= 0.25
        phinewm_e .= 0.25
        pfm0_e .= 0.0
        XW0_e .= 0.5
        XW_e .= 0.5
        perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            zeros(Float64, c9.Ny1, c9.Nx1),
            fill(T_eq_mid, c9.Ny1, c9.Nx1),
            tm_e,
            xm_e,
            ym_e,
            XW0_e,
            XW_e,
            phim_e,
            phinewm_e,
            pfm0_e,
            marknum,
            1.0e8,
            2,
            1;
            coords=c9,
            DQPF=DQPF,
            DQPFSUM=DQPFSUM,
            cfg=ReactionConfig(; hydration_mode=9, dtreaction_hydration=1.0e8),
            tmfluidphase=273.0,
        )
        @test isapprox(_mean(XW_e), 0.5; atol=1e-15)
        @test isapprox(maximum(abs, DHP), 0.0; atol=1e-15)

        # 7. DomainError contracts on invalid tmfluidphase and rho_ice
        @test_throws DomainError perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            fill(300.0, c9.Ny1, c9.Nx1),
            tm_p,
            xm_p,
            ym_p,
            XW0_p,
            XW_p,
            phim_p,
            phinewm_p,
            pfm0_p,
            marknum,
            1.0e8,
            2,
            1;
            coords=c9,
            tmfluidphase=0.0,
        )
        @test_throws DomainError perform_thermochemical_reaction!(
            DMP,
            DHP,
            DMPSUM,
            DHPSUM,
            WTPSUM,
            pf,
            fill(300.0, c9.Ny1, c9.Nx1),
            tm_p,
            xm_p,
            ym_p,
            XW0_p,
            XW_p,
            phim_p,
            phinewm_p,
            pfm0_p,
            marknum,
            1.0e8,
            2,
            1;
            coords=c9,
            rho_ice=-100.0,
        )
    end

    @testset "Stoichiometric 26Al and 60Fe Conservation Across Hydration" begin
        # 1. Exact formula, monotonicity, and error contracts of anhydrous_silicate_volume_fraction
        f0 = Erebus.anhydrous_silicate_volume_fraction(0.0)
        f05 = Erebus.anhydrous_silicate_volume_fraction(0.5)
        f1 = Erebus.anhydrous_silicate_volume_fraction(1.0)
        @test isapprox(f0, 1.0; atol=1e-16)
        @test isapprox(f05, Erebus.VDˢ / (0.5 * Erebus.VDˢ + 0.5 * Erebus.VWˢ); rtol=1e-14)
        @test isapprox(f1, Erebus.VDˢ / Erebus.VWˢ; rtol=1e-14)
        @test 0.65 < f1 < f05 < f0
        @test_throws DomainError Erebus.anhydrous_silicate_volume_fraction(-0.01)
        @test_throws DomainError Erebus.anhydrous_silicate_volume_fraction(1.01)
        @test_throws DomainError Erebus.anhydrous_silicate_volume_fraction(NaN)

        # 2. Lagrangian parcel 26Al and 60Fe conservation across hydration (XW: 1e-4 -> ~1)
        cfg_hyd = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=16_000.0, ysize=16_000.0),
            geometry=GeometryConfig(;
                spherical_metric=false,
                spherical_flow=false,
                gravity_mode=:enclosed_mass,
                rplanet=6_000.0,
                rcrust=6_000.0,
                xcenter=8_000.0,
                ycenter=8_000.0,
            ),
            solver=SolverConfig(; randomize_composition=false, seed=42),
            thermodynamics=ThermalConfig(;
                hr_al=true, hr_fe=true, phim0=0.35, rho_ice=1000.0, thermal_buoyancy=false
            ),
            materials=MaterialConfig(;
                tkm0=Erebus.SVector(350.0, 350.0, 170.0),
                XWsolidm_init=Erebus.SVector(1.0e-4, 1.0e-4, NaN),
            ),
            reaction=ReactionConfig(;
                active=true, hydration_mode=9, dtreaction_hydration=1.0e3
            ),
            coreformation=CoreFormationConfig(; Xfe_bulk=0.20),
            output=OutputConfig(; savematstep=0, save_final=false),
        )
        # Mass of the rock with its water over its volume, for the porosity phi: the solid has
        # 1 mol of silicate and its metal, which takes no water
        function parcel_density(cfg, X, phi)
            x = cfg.coreformation.Xfe_bulk
            metal = Erebus.VDˢ * x / (1.0 - x)
            mass = Erebus.MD + M_H2O * X + cfg.coreformation.rho_metal_solid * metal
            solid = mass / (Erebus.VDˢ * (1.0 - X) + Erebus.VWˢ * X + metal)
            return solid * (1.0 - phi) + 1000.0 * phi
        end
        mktempdir() do outdir
            st, crd, ws, tio, _ = Erebus.init_simulation(cfg_hyd; output_path=outdir)
            tio !== nothing && close(tio)
            st.dt = 1.0e6
            Erebus.radiogenic_heating!(st, crd, cfg_hyd)
            core = st.markers.core
            m_rock = findfirst(m -> core.tm[m] == 1, 1:length(st.markers))
            phi0 = core.phim[m_rock]
            xw0 = core.XWsolidm0[m_rock]
            hr0 = core.hrtotalm[m_rock]
            @test 1.0e-5 < hr0 < 1.0e-1

            st.grids.tk2 .= 350.0
            st.grids.pf .= 1.0e5
            Erebus._step_thermochemical_reaction!(st, crd, cfg_hyd, ws, 1)
            core.XWsolidm0 .= core.XWsolidm
            core.phim .= core.phinewm
            phi1 = core.phim[m_rock]
            xw1 = core.XWsolidm0[m_rock]
            @test 0.99 < xw1 <= 1.0
            @test 1.0e-4 <= phi1 < 0.3 * phi0

            Erebus.radiogenic_heating!(st, crd, cfg_hyd)
            hr1 = core.hrtotalm[m_rock]
            RV = parcel_density(cfg_hyd, xw1, phi1) / parcel_density(cfg_hyd, xw0, phi0)
            # Parcel power per initial reference volume V0 = V1 * RV must be conserved
            @test isapprox(hr1 / RV, hr0; rtol=1e-13)
            # Rock with metal holds its hydrated silicate also when no reaction runs
            cfg_still = SimulationConfig(;
                grid=cfg_hyd.grid,
                geometry=cfg_hyd.geometry,
                solver=cfg_hyd.solver,
                thermodynamics=cfg_hyd.thermodynamics,
                materials=cfg_hyd.materials,
                reaction=ReactionConfig(; active=false),
                coreformation=cfg_hyd.coreformation,
                output=cfg_hyd.output,
            )
            Erebus.radiogenic_heating!(st, crd, cfg_still)
            hr1_still = core.hrtotalm[m_rock]
            @test isapprox(hr1_still, hr1; rtol=1e-13)
            # Heat of dry silicate in the same volume: the solid grows by this factor when it hydrates
            core.XWsolidm0 .= 0.0
            Erebus.radiogenic_heating!(st, crd, cfg_hyd)
            x = cfg_hyd.coreformation.Xfe_bulk
            growth = x + (1.0 - x) * (1.0 + xw1 * (Erebus.VWˢ / Erebus.VDˢ - 1.0))
            @test isapprox(core.hrtotalm[m_rock] / hr1, growth; rtol=1e-12)
            @test 1.36 < growth < 1.38
            core.XWsolidm0 .= core.XWsolidm

            # Pre-eutectic hydration with coreformation active also conserves 60Fe parcel power
            cfg_met = SimulationConfig(;
                grid=cfg_hyd.grid,
                geometry=cfg_hyd.geometry,
                solver=cfg_hyd.solver,
                thermodynamics=ThermalConfig(;
                    hr_al=false,
                    hr_fe=true,
                    phim0=0.35,
                    rho_ice=1000.0,
                    thermal_buoyancy=false,
                ),
                materials=MaterialConfig(;
                    tkm0=Erebus.SVector(350.0, 350.0, 170.0),
                    XWsolidm_init=Erebus.SVector(1.0e-4, 1.0e-4, NaN),
                ),
                coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=0.20),
                reaction=ReactionConfig(;
                    active=true, hydration_mode=9, dtreaction_hydration=1.0e3
                ),
                output=cfg_hyd.output,
            )
            st_m, crd_m, ws_m, tio_m, _ = Erebus.init_simulation(
                cfg_met; output_path=outdir
            )
            tio_m !== nothing && close(tio_m)
            st_m.dt = 1.0e6
            m_fe = findfirst(m -> st_m.markers.core.tm[m] == 1, 1:length(st_m.markers))
            phi0_fe = st_m.markers.core.phim[m_fe]
            xw0_fe = st_m.markers.core.XWsolidm0[m_fe]
            Erebus.radiogenic_heating!(st_m, crd_m, cfg_met)
            hr0_fe = st_m.markers.core.hrtotalm[m_fe]
            st_m.grids.tk2 .= 350.0
            st_m.grids.pf .= 1.0e5
            Erebus._step_thermochemical_reaction!(st_m, crd_m, cfg_met, ws_m, 1)
            st_m.markers.core.XWsolidm0 .= st_m.markers.core.XWsolidm
            st_m.markers.core.phim .= st_m.markers.core.phinewm
            phi1_fe = st_m.markers.core.phim[m_fe]
            xw1_fe = st_m.markers.core.XWsolidm0[m_fe]
            Erebus.radiogenic_heating!(st_m, crd_m, cfg_met)
            hr1_fe = st_m.markers.core.hrtotalm[m_fe]
            RV_fe =
                parcel_density(cfg_met, xw1_fe, phi1_fe) /
                parcel_density(cfg_met, xw0_fe, phi0_fe)
            @test isapprox(hr1_fe / RV_fe, hr0_fe; rtol=1e-13)
            @test 1.0e-9 < hr0_fe < 1.0e-5

            # When reaction.active == false, XWsolidm_init does not alter the heat of 26Al
            hr_off = map((1.0e-4, 0.5)) do X
                cfg_off = SimulationConfig(;
                    grid=cfg_hyd.grid,
                    geometry=cfg_hyd.geometry,
                    solver=cfg_hyd.solver,
                    thermodynamics=ThermalConfig(;
                        hr_al=true,
                        hr_fe=false,
                        phim0=0.35,
                        rho_ice=1000.0,
                        thermal_buoyancy=false,
                    ),
                    materials=MaterialConfig(;
                        tkm0=Erebus.SVector(350.0, 350.0, 170.0),
                        XWsolidm_init=Erebus.SVector(X, X, NaN),
                    ),
                    reaction=ReactionConfig(; active=false),
                    output=cfg_hyd.output,
                )
                st_off, crd_off, _, tio_off, _ = Erebus.init_simulation(
                    cfg_off; output_path=outdir
                )
                tio_off !== nothing && close(tio_off)
                st_off.dt = 1.0e6
                Erebus.radiogenic_heating!(st_off, crd_off, cfg_off)
                core_off = st_off.markers.core
                return core_off.hrtotalm[findfirst(==(1), core_off.tm)]
            end
            @test 1.0e-5 < hr_off[1] < 1.0e-1
            @test isapprox(hr_off[2], hr_off[1]; rtol=1e-13)
        end
    end

    @testset "Step-1 Outer-Iteration Reaction Enthalpy Preservation & Pore-Ice Mass Continuity" begin
        cfg_s1 = SimulationConfig(;
            grid=GridConfig(; Nx=9, Ny=9, xsize=16_000.0, ysize=16_000.0),
            geometry=GeometryConfig(;
                spherical_metric=false,
                spherical_flow=false,
                gravity_mode=:enclosed_mass,
                rplanet=6_000.0,
                rcrust=6_000.0,
                xcenter=8_000.0,
                ycenter=8_000.0,
            ),
            solver=SolverConfig(; randomize_composition=false, seed=42),
            thermodynamics=ThermalConfig(;
                hr_al=false, phim0=0.35, rho_ice=1000.0, thermal_buoyancy=false
            ),
            materials=MaterialConfig(;
                tkm0=Erebus.SVector(350.0, 350.0, 170.0),
                XWsolidm_init=Erebus.SVector(0.0, 0.0, NaN),
            ),
            reaction=ReactionConfig(;
                active=true,
                hydration_mode=9,
                dtreaction_hydration=1.0e3,
                alpha_relaxation=1.0,
            ),
            output=OutputConfig(; savematstep=0, save_final=false),
        )
        @test isapprox(ThermalConfig().rho_ice, 1000.0; rtol=1e-12)
        @test_throws ArgumentError validate_config(
            SimulationConfig(; thermodynamics=ThermalConfig(; rho_ice=0.0))
        )
        @test_throws ArgumentError validate_config(
            SimulationConfig(; thermodynamics=ThermalConfig(; rho_ice=NaN))
        )

        mktempdir() do outdir
            st, crd, ws, tio, _ = Erebus.init_simulation(cfg_s1; output_path=outdir)
            tio !== nothing && close(tio)
            st.timestep = 1
            st.dt = 1.0e6
            st.grids.tk2 .= 350.0
            st.grids.pf .= 1.0e5
            core = st.markers.core
            m_rock = findfirst(m -> core.tm[m] == 1, 1:length(st.markers))

            Erebus._step_thermochemical_reaction!(st, crd, cfg_s1, ws, 1)
            dhp_iter1 = maximum(st.grids.DHP)
            @test 100.0 < dhp_iter1 < 1.0e5
            @test isapprox(core.XWsolidm0[m_rock], 0.0; atol=1e-15)
            @test isapprox(core.phim[m_rock], 0.35; rtol=1e-14)

            Erebus._step_thermochemical_reaction!(st, crd, cfg_s1, ws, 2)
            Erebus._step_thermochemical_reaction!(st, crd, cfg_s1, ws, 3)
            dhp_iter3 = maximum(st.grids.DHP)
            @test isapprox(dhp_iter3, dhp_iter1; rtol=1e-12)
            @test isapprox(core.XWsolidm0[m_rock], 0.0; atol=1e-15)
        end
    end

    @testset "Univariant Dehydration Equilibrium, Aligned Ice-Melt Gate, and C_rxn Damping" begin
        # Kimura et al. (2026, Eq. 28) / Wakita & Sekiya (2011): Teq(0) = 773 K, L_dehyd = 417 kJ/kg
        dH_k = 57_552.0
        dS_k = dH_k / 773.0
        cfg_univ = ReactionConfig(;
            equilibrium_mode=:univariant, dT_dehydration=10.0, delta_H=dH_k, delta_S=dS_k
        )
        cfg_ss = ReactionConfig(;
            equilibrium_mode=:solid_solution,
            dT_dehydration=10.0,
            delta_H=dH_k,
            delta_S=dS_k,
        )

        # 1. Exact phase-boundary midpoint and +/- dT_dehydration logistic sharpness
        K_mid = compute_reaction_constant(773.0, 0.0, 0.0; cfg=cfg_univ)
        @test isapprox(K_mid, 1.0; rtol=1e-13)
        @test isapprox(inv(K_mid + 1.0), 0.5; rtol=1e-13)

        XW_sub = inv(compute_reaction_constant(763.0, 0.0, 0.0; cfg=cfg_univ) + 1.0)
        XW_sup = inv(compute_reaction_constant(783.0, 0.0, 0.0; cfg=cfg_univ) + 1.0)
        XW_sup_ss = inv(compute_reaction_constant(783.0, 0.0, 0.0; cfg=cfg_ss) + 1.0)
        @test isapprox(XW_sub, inv(1.0 + exp(-4.0)); rtol=1e-12)
        @test isapprox(XW_sup, inv(1.0 + exp(4.0)); rtol=1e-12)
        @test 0.98 < XW_sub < 1.0
        @test 0.0 < XW_sup < 0.02
        # 3-class discrimination against ideal solid-solution smearing (~0.47 at 783 K)
        @test 0.45 < XW_sup_ss < 0.50
        @test 20.0 < (XW_sup_ss / XW_sup) < 40.0

        # 2. Clausius-Clapeyron pressure dependence dTeq/dPf = ΔVWD / ΔS
        Pf_hi = 5.0e7
        Teq_hi = (dH_k + Pf_hi * Erebus.ΔVWD) / dS_k
        @test 773.1 < Teq_hi < 775.0
        @test isapprox(
            compute_reaction_constant(Teq_hi, Pf_hi, 0.0; cfg=cfg_univ), 1.0; rtol=1e-12
        )

        # 3. Exact finite-rate log-odds self-consistency between dG_star and K_star
        T_kin = 780.0
        xw0 = 0.80
        xd0 = 0.20
        dt_k = 35.0
        dtr_k = 100.0
        dG_star = compute_gibbs_free_energy(
            T_kin, Pf_hi, xd0, xw0, dt_k, dtr_k; cfg=cfg_univ
        )
        K_star = compute_reaction_constant(T_kin, Pf_hi, dG_star; cfg=cfg_univ)
        K_eq_kin = compute_reaction_constant(T_kin, Pf_hi, 0.0; cfg=cfg_univ)
        expected_logK =
            (dt_k / dtr_k) * log(K_eq_kin) + (1.0 - dt_k / dtr_k) * log(xd0 / xw0)
        @test isapprox(log(K_star), expected_logK; rtol=1e-13)

        # Error contracts on unphysical equilibrium_mode, dT_dehydration, delta_S, and dT_ice
        cfg_bad_mode = ReactionConfig(; equilibrium_mode=:unknown_eq)
        cfg_bad_dT = ReactionConfig(; dT_dehydration=-2.0)
        cfg_bad_dS = ReactionConfig(; delta_S=0.0)
        @test_throws ArgumentError compute_gibbs_free_energy(
            773.0, 0.0, 0.5, 0.5, 1.0, 10.0; cfg=cfg_bad_mode
        )
        @test_throws DomainError compute_reaction_constant(773.0, 0.0, 0.0; cfg=cfg_bad_dT)
        @test_throws DomainError compute_reaction_constant(773.0, 0.0, 0.0; cfg=cfg_bad_dS)
        # Default ReactionConfig() uses :univariant around Teq(0) = 40000 / 60 = 666.6667 K
        cfg_def = ReactionConfig()
        @test cfg_def.equilibrium_mode === :univariant
        @test isapprox(
            compute_reaction_constant(40_000.0 / 60.0, 0.0, 0.0; cfg=cfg_def),
            1.0;
            rtol=1e-13,
        )

        # 4. Aligned hydration gate: T > tmfluidphase + dT_ice when ice_latent_heat = true
        c9 = GridCoordinates(GridConfig(; Nx=9, Ny=9, xsize=8_000.0, ysize=8_000.0))
        m_cnt = 16
        pf9 = fill(1.0e5, c9.Ny1, c9.Nx1)
        DMP9 = zeros(Float64, c9.Ny1, c9.Nx1)
        DHP9 = zeros(Float64, c9.Ny1, c9.Nx1)
        DQPF9 = zeros(Float64, c9.Ny1, c9.Nx1)
        DMPSUM9 = zeros(Float64, c9.Ny1, c9.Nx1)
        DHPSUM9 = zeros(Float64, c9.Ny1, c9.Nx1)
        DQPFSUM9 = zeros(Float64, c9.Ny1, c9.Nx1)
        WTPSUM9 = zeros(Float64, c9.Ny1, c9.Nx1)
        CRXN9 = zeros(Float64, c9.Ny1, c9.Nx1)
        CRXNSUM9 = zeros(Float64, c9.Ny1, c9.Nx1)
        rcfg_fast = ReactionConfig(;
            active=true,
            hydration_mode=9,
            dtreaction_hydration=1.0e5,
            equilibrium_mode=:univariant,
        )
        for (ice_on, T_test, expect_hyd) in (
            (true, 274.0, false),
            (true, 275.0, false),
            (true, 275.5, true),
            (false, 274.0, true),
        )
            props = setup_marker_properties(m_cnt, c9)
            xm, ym, tm, _, _, _, _, phim, phinewm, pfm0, XW, XW0, _ = props
            tm .= 1
            xm .= 4_000.0
            ym .= 4_000.0
            phim .= 0.35
            phinewm .= 0.35
            pfm0 .= 1.0e5
            XW0 .= 0.0
            XW .= 0.0
            perform_thermochemical_reaction!(
                DMP9,
                DHP9,
                DMPSUM9,
                DHPSUM9,
                WTPSUM9,
                pf9,
                fill(T_test, c9.Ny1, c9.Nx1),
                tm,
                xm,
                ym,
                XW0,
                XW,
                phim,
                phinewm,
                pfm0,
                m_cnt,
                1.0e8,
                2,
                1;
                coords=c9,
                DQPF=DQPF9,
                DQPFSUM=DQPFSUM9,
                C_rxn=CRXN9,
                CRXNSUM=CRXNSUM9,
                cfg=rcfg_fast,
                tmfluidphase=273.0,
                ice_latent_heat=ice_on,
                dT_ice=2.0,
            )
            if expect_hyd
                @test 0.95 < _mean(XW) <= 1.0
                @test 1.0e-3 < maximum(DHP9) < 1.0e5
            else
                @test isapprox(_mean(XW), 0.0; atol=1e-15)
                @test isapprox(maximum(abs, DHP9), 0.0; atol=1e-15)
                @test isapprox(maximum(CRXN9), 0.0; atol=1e-15)
            end
        end

        # 5. Non-negative C_rxn damping and stiff 773 K univariant dehydration plateau buffering
        function _run_dehydration_plateau_box(; dehyd_on::Bool)
            yr_s = Erebus.SECONDS_PER_YEAR
            cfg_p = SimulationConfig(;
                grid=GridConfig(; Nx=9, Ny=9, xsize=16_000.0, ysize=16_000.0),
                geometry=GeometryConfig(;
                    spherical_metric=false,
                    spherical_flow=false,
                    rplanet=7_000.0,
                    rcrust=7_000.0,
                    xcenter=8_000.0,
                    ycenter=8_000.0,
                ),
                solver=SolverConfig(;
                    randomize_composition=false, max_thermochemical_iterations=50, seed=42
                ),
                thermodynamics=ThermalConfig(;
                    hr_al=true,
                    ratio_al=5.0e-5,
                    phim0=0.05,
                    rho_ice=1000.0,
                    ice_latent_heat=true,
                    dT_ice=2.0,
                    thermal_buoyancy=false,
                ),
                materials=MaterialConfig(;
                    tkm0=Erebus.SVector(765.0, 765.0, 765.0),
                    XWsolidm_init=Erebus.SVector(0.998, 0.998, NaN),
                    kphim0=Erebus.SVector(1.0e-30, 1.0e-30, 1.0e-30),
                    alphasolidm=Erebus.SVector(0.0, 0.0, 0.0),
                    alphafluidm=Erebus.SVector(0.0, 0.0, 0.0),
                ),
                reaction=ReactionConfig(;
                    active=true,
                    hydration_active=true,
                    dehydration_active=dehyd_on,
                    equilibrium_mode=:univariant,
                    dT_dehydration=5.0,
                    delta_H=dH_k,
                    delta_S=dS_k,
                    dehydration_mode=9,
                    dtreaction_dehydration=1.0e6,
                    fluid_overpressure_coupling=false,
                    cfl_reaction=1.0,
                    dphi_reaction_max=1.0,
                    tkerrmax=1.0e-3,
                ),
                time=TimeConfig(;
                    start_time=0.5e6, dt_initial=40_000.0, dt_longest=40_000.0, DTmax=120.0
                ),
                output=OutputConfig(; savematstep=100, save_final=false),
            )
            return mktempdir() do outdir
                st_p, crd_p, ws_p, tio_p, _ = Erebus.init_simulation(
                    cfg_p; output_path=outdir
                )
                tio_p !== nothing && close(tio_p)
                fill!(st_p.markers.core.tm, Int8(1))
                fill!(st_p.markers.core.phim, 0.05)
                fill!(st_p.markers.core.phinewm, 0.05)
                fill!(st_p.markers.core.tkm, 765.0)
                fill!(st_p.markers.core.XWsolidm0, 0.998)
                fill!(st_p.markers.core.XWsolidm, 0.998)
                Erebus.fill_rock_amounts!(
                    st_p.markers.core,
                    crd_p;
                    spherical_flow=false,
                    xcenter=8.0e3,
                    ycenter=8.0e3,
                )
                st_p.timesum = 0.5e6 * yr_s
                st_p.dt = 40_000.0 * yr_s
                Erebus.prepare_step_ambient!(st_p, crd_p, cfg_p, ws_p)
                Erebus.radiogenic_heating!(st_p, crd_p, cfg_p)
                Erebus.snapshot_radiogenic_step_start!(ws_p, st_p, cfg_p)
                Erebus.interpolate_markers_to_grid!(
                    st_p,
                    crd_p,
                    cfg_p;
                    p2m_workspace=ws_p.p2m,
                    thread_buffers=ws_p.thread_buffers,
                    interp_arrays=ws_p.interp_arrays,
                )
                st_p.grids.gx .= 0.0
                st_p.grids.gy .= 0.0
                Erebus.snapshot_step_start_inventories!(ws_p, st_p, cfg_p)
                Erebus.update_step_start_pressures!(st_p)
                res_p = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                    Erebus.solve_thermomechanical_iterations!(
                        st_p, crd_p, cfg_p, ws_p; DHP_pyro=nothing, dt_step_initial=st_p.dt
                    )
                end
                (;
                    res_p,
                    T_mid=st_p.grids.tk2[5, 5],
                    XW_mean=_mean(st_p.markers.core.XWsolidm),
                    C_rxn_min=minimum(ws_p.thermal.C_rxn),
                    C_rxn_max=maximum(ws_p.thermal.C_rxn),
                    DHP_mid=st_p.grids.DHP[5, 5],
                )
            end
        end
        r_plat = _run_dehydration_plateau_box(; dehyd_on=true)
        r_unbuf = _run_dehydration_plateau_box(; dehyd_on=false)
        @test r_plat.res_p.plastic_converged == true
        @test r_plat.res_p.thermochemical_converged == true
        @test 0.0 <= r_plat.res_p.last_tkerr < 1.0e-3
        @test 1.0e6 < r_plat.C_rxn_min <= r_plat.C_rxn_max < 1.0e10
        @test -1.0e-2 < r_plat.DHP_mid < -1.0e-5
        @test 0.55 < r_plat.XW_mean < 0.88
        # Endothermic plateau holds T inside the 773 K band while unbuffered rock heats > 810 K
        @test 770.5 < r_plat.T_mid < 775.5
        @test 810.0 < r_unbuf.T_mid < 870.0
        @test 35.0 < (r_unbuf.T_mid - r_plat.T_mid) < 100.0

        # 6. Closed-system water mass & enthalpy scaling in :univariant dehydration + dT_ice contract
        props_u = setup_marker_properties(m_cnt, c9)
        xm_u, ym_u, tm_u, _, _, _, _, phim_u, phinewm_u, pfm0_u, XW_u, XW0_u, _ = props_u
        tm_u .= 1
        xm_u .= 4_000.0
        ym_u .= 4_000.0
        phim_u .= 0.10
        phinewm_u .= 0.10
        pfm0_u .= 1.0e5
        XW0_u .= 0.90
        XW_u .= 0.90
        @test_throws DomainError perform_thermochemical_reaction!(
            DMP9,
            DHP9,
            DMPSUM9,
            DHPSUM9,
            WTPSUM9,
            pf9,
            fill(790.0, c9.Ny1, c9.Nx1),
            tm_u,
            xm_u,
            ym_u,
            XW0_u,
            XW_u,
            phim_u,
            phinewm_u,
            pfm0_u,
            m_cnt,
            1.0e8,
            2,
            1;
            coords=c9,
            ice_latent_heat=true,
            dT_ice=0.0,
        )
        perform_thermochemical_reaction!(
            DMP9,
            DHP9,
            DMPSUM9,
            DHPSUM9,
            WTPSUM9,
            pf9,
            fill(790.0, c9.Ny1, c9.Nx1),
            tm_u,
            xm_u,
            ym_u,
            XW0_u,
            XW_u,
            phim_u,
            phinewm_u,
            pfm0_u,
            m_cnt,
            1.0e8,
            2,
            1;
            coords=c9,
            DQPF=DQPF9,
            DQPFSUM=DQPFSUM9,
            C_rxn=CRXN9,
            CRXNSUM=CRXNSUM9,
            cfg=ReactionConfig(;
                equilibrium_mode=:univariant,
                dT_dehydration=10.0,
                delta_H=dH_k,
                delta_S=dS_k,
                dehydration_mode=9,
                dtreaction_dehydration=1.0e5,
                alpha_relaxation=1.0,
            ),
        )
        xw_deh = _mean(XW_u)
        phi_deh = _mean(phinewm_u)
        @test 0.0 < xw_deh < 0.05
        @test 0.10 < phi_deh < 0.50
        vs0_d = Erebus.VDˢ * 0.10 + Erebus.VWˢ * 0.90
        vs1_d = Erebus.VDˢ * (1.0 - xw_deh) + Erebus.VWˢ * xw_deh
        rho_s0_d = (Erebus.MD + M_H2O * 0.90) / vs0_d
        rho_s1_d = (Erebus.MD + M_H2O * xw_deh) / vs1_d
        RV_d =
            (rho_s1_d * (1.0 - phi_deh) + 1000.0 * phi_deh) /
            (rho_s0_d * 0.90 + 1000.0 * 0.10)
        dm_sol_d =
            (1.0 - phi_deh) * (xw_deh * M_H2O) / (RV_d * vs1_d) -
            0.90 * (0.90 * M_H2O) / vs0_d
        dm_por_d = 1000.0 * (phi_deh / RV_d - 0.10)
        @test isapprox(dm_sol_d + dm_por_d, 0.0; atol=1e-11)
        gamma_d = (rho_s0_d * 0.90 * RV_d - rho_s1_d * (1.0 - phi_deh)) / 1.0e8
        @test isapprox(minimum(DHP9), -gamma_d * (dH_k / M_H2O); rtol=1e-12)

        # 7. Multi-step 2-D planetesimal that melts its ice and then forms serpentine (dsubgridt = 1.0).
        # The ice takes 2.28 kyr to melt from 274.5 to 275 K, and the 30 steps cover 2.5 kyr.
        cfg_2d_rxn = SimulationConfig(;
            grid=GridConfig(; Nx=11, Ny=11, xsize=140_000.0, ysize=140_000.0),
            geometry=GeometryConfig(;
                rplanet=50_000.0, rcrust=50_000.0, xcenter=70_000.0, ycenter=70_000.0
            ),
            time=TimeConfig(;
                n_steps=30,
                start_time=0.0,
                dt_initial=15_000.0,
                dt_longest=30_000.0,
                DTmax=15.0,
            ),
            materials=MaterialConfig(;
                tkm0=Erebus.SVector(274.5, 274.5, 170.0),
                XWsolidm_init=Erebus.SVector(0.0, 0.0, NaN),
            ),
            thermodynamics=ThermalConfig(;
                hr_al=true,
                phim0=0.30,
                ice_latent_heat=true,
                dT_ice=2.0,
                surface_temperature=:insulated,
            ),
            reaction=ReactionConfig(;
                active=true,
                equilibrium_mode=:univariant,
                dT_dehydration=10.0,
                hydration_mode=9,
                dtreaction_hydration=1.0e11,
            ),
            solver=SolverConfig(; dsubgridt=1.0, randomize_composition=false, seed=42),
            output=OutputConfig(; mode=:both, savematstep=100, save_final=false),
        )
        st_2d, history = mktempdir() do d2
            state = Base.CoreLogging.with_logger(Base.CoreLogging.NullLogger()) do
                Erebus.simulation_loop(cfg_2d_rxn; output_path=d2)
            end
            lines = split.(readlines(joinpath(d2, "telemetry.csv")), ",")
            column(name) =
                parse.(Float64, getindex.(lines[2:end], findfirst(==(name), lines[1])))
            return state, (; time_yr=1.0e6 .* column("time_Ma"), T=column("T_peak"))
        end
        @test st_2d.timestep == 30
        # Heat from 274.5 to 275 K: 0.5 K of the rock and 0.25 of the heat of fusion of its ice
        heat = 0.5 * (0.7 * 3.3e6 + 0.3 * 1.0e6) + 0.25 * 0.3 * 1000.0 * 333.55e3
        # 26Al heat of chondritic rock with a mass fraction of 0.182 of metal, 30 % of it pores
        decay_rate = log(2.0) / (717_000.0 * 31_540_000.0)
        rock_density = 1.0 / (0.182 / 5450.0 + 0.818 / 3300.0)
        decay_heat = 0.7 * rock_density * 1.9e23 * 5.0e-5 * 5.047e-13
        melted_yr = -log(1.0 - heat / decay_heat) / decay_rate / 3.15576e7
        @test isapprox(melted_yr, 2283.0; atol=1.0)
        # The hottest node passes 275 K in the step that contains this time
        warm = findfirst(>(275.0), history.T)
        @test history.time_yr[warm - 1] < melted_yr < history.time_yr[warm]
        @test history.time_yr[warm] - history.time_yr[warm - 1] < 50.0
        @test 275.5 < maximum(st_2d.grids.tk2) < 420.0
        rock_hot = [
            m for m in 1:length(st_2d.markers) if
            st_2d.markers.core.tm[m] < 3 && st_2d.markers.core.tkm[m] > 275.5
        ]
        rock_cold = [
            m for m in 1:length(st_2d.markers) if
            st_2d.markers.core.tm[m] < 3 && st_2d.markers.core.tkm[m] < 270.0
        ]
        @test !isempty(rock_hot) && !isempty(rock_cold)
        @test 1.0e-4 < maximum(st_2d.markers.core.XWsolidm[m] for m in rock_hot) <= 1.0
        @test isapprox(
            maximum(st_2d.markers.core.XWsolidm[m] for m in rock_cold), 0.0; atol=1e-15
        )
    end
end
