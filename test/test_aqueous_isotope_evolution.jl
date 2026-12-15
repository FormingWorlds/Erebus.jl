using Test
using Erebus
using Random
using LinearAlgebra
using JLD2

@testset "Closed-System Carbon Oxidation & Cation Paragenesis (Bhattacharjee 2026; Sengupta 2020)" begin
    @testset "Closed-system reversible and Rayleigh C-oxidation mass balance and limits" begin
        # Reversible equilibrium at 291 K (dolomite) and 253 K (breunnerite), CO -> CO2
        rev_dol = closed_system_carbon_oxidation(
            0.25, 291.0; pair=:co2_co, d13C_bulk=0.0, delta13C_carb_co2=9.0
        )
        @test isapprox(rev_dol.eps_co2_red, 84.5; atol=1.0e-9)
        @test isapprox(rev_dol.d13C_co2_rev, 0.75 * 84.5; atol=1.0e-9)
        @test isapprox(rev_dol.d13C_red_rev, -0.25 * 84.5; atol=1.0e-9)
        @test isapprox(
            0.25 * rev_dol.d13C_co2_rev + 0.75 * rev_dol.d13C_red_rev, 0.0; atol=1.0e-12
        )
        @test isapprox(rev_dol.d13C_carb_rev, rev_dol.d13C_co2_rev + 9.0; atol=1.0e-9)
        @test isapprox(rev_dol.fe3_reduced_per_mol_c, 2.0; atol=1.0e-12)

        rev_brn = closed_system_carbon_oxidation(
            0.85, 253.0; pair=:co2_co, d13C_bulk=0.0, delta13C_carb_co2=17.0
        )
        @test isapprox(rev_brn.eps_co2_red, 103.3; atol=1.0e-9)
        @test isapprox(rev_brn.d13C_co2_rev, 0.15 * 103.3; atol=1.0e-9)
        @test isapprox(
            0.85 * rev_brn.d13C_co2_rev + 0.15 * rev_brn.d13C_red_rev, 0.0; atol=1.0e-12
        )
        # Progressive cooling + oxidation lowers carbonate d13C from dolomite to breunnerite
        @test rev_dol.d13C_carb_rev > rev_brn.d13C_carb_rev
        @test 48.0 < rev_dol.d13C_carb_rev < 75.0
        @test 20.0 < rev_brn.d13C_carb_rev < 56.0

        # CH4 stoichiometry reduces 8 mol Fe3+ per mol CH4 oxidized
        rev_ch4 = closed_system_carbon_oxidation(
            0.50, 291.0; pair=:co2_ch4, d13C_bulk=-15.0, delta13C_carb_co2=9.0
        )
        @test isapprox(rev_ch4.eps_co2_red, 67.3; atol=1.0e-9)
        @test isapprox(rev_ch4.fe3_reduced_per_mol_c, 8.0; atol=1.0e-12)
        @test isapprox(
            0.50 * rev_ch4.d13C_co2_rev + 0.50 * rev_ch4.d13C_red_rev, -15.0; atol=1.0e-12
        )

        # Exact ratio-form Rayleigh mass conservation across interior and endpoints
        for f_ox in (0.0, 1.0e-10, 0.1, 0.5, 0.9, 1.0 - 1.0e-10, 1.0)
            res = closed_system_carbon_oxidation(f_ox, 291.0; pair=:co2_co, d13C_bulk=-10.0)
            R_bulk = 1.0 + (-10.0) / 1000.0
            R_red = 1.0 + res.d13C_red_rayleigh / 1000.0
            R_pool = 1.0 + res.d13C_co2_pooled / 1000.0
            if 0.0 < f_ox < 1.0
                @test isapprox(
                    (1.0 - f_ox) * R_red + f_ox * R_pool, R_bulk; rtol=1.0e-12, atol=1.0e-13
                )
            elseif iszero(f_ox)
                alpha = exp(84.5 / 1000.0)
                @test isapprox(res.d13C_red_rayleigh, -10.0; atol=1.0e-12)
                @test isapprox(
                    res.d13C_co2_pooled, 1000.0 * (R_bulk * alpha - 1.0); atol=1.0e-9
                )
                @test isapprox(res.d13C_co2_pooled_eq10, -10.0 + 84.5; atol=1.0e-9)
            else
                @test isapprox(res.d13C_co2_pooled, -10.0; atol=1.0e-12)
                @test isapprox(res.d13C_co2_pooled_eq10, -10.0; atol=1.0e-12)
            end
        end

        # Sub-eps f_ox = 1e-17 uses log1p(-X) without catastrophic cancellation to -1000 permil
        r_zero = closed_system_carbon_oxidation(0.0, 291.0; pair=:co2_co, d13C_bulk=0.0)
        r_tiny = closed_system_carbon_oxidation(1.0e-17, 291.0; pair=:co2_co, d13C_bulk=0.0)
        @test isapprox(r_tiny.d13C_co2_pooled, r_zero.d13C_co2_inst; atol=1.0e-9)
        @test isapprox(r_tiny.d13C_co2_pooled_eq10, 84.5; atol=1.0e-9)
        @test isapprox(r_tiny.d13C_red_rayleigh, 0.0; atol=1.0e-12)

        # Monotonic decrease of instantaneous and pooled Rayleigh CO2 d13C with f_ox
        r_lo = closed_system_carbon_oxidation(0.10, 291.0; pair=:co2_co, d13C_bulk=0.0)
        r_hi = closed_system_carbon_oxidation(0.80, 291.0; pair=:co2_co, d13C_bulk=0.0)
        @test r_lo.d13C_co2_inst > r_hi.d13C_co2_inst
        @test r_lo.d13C_co2_pooled > r_hi.d13C_co2_pooled

        # Ratio-space carbonate mapping keeps f_ox = 1.0 >= -1000 even when carb_offset < 0
        ray_hiT = closed_system_carbon_oxidation(1.0, 600.0; gas_model=:richet1977)
        @test isapprox(ray_hiT.d13C_carb_inst, -1000.0; atol=1.0e-12)
        @test ray_hiT.d13C_carb_pooled > ray_hiT.d13C_carb_inst

        # Interior Eq. 10 pooled approximation stays close to exact ratio pooled CO2
        ray_mid = closed_system_carbon_oxidation(
            0.5, 291.0; pair=:co2_co, d13C_bulk=0.0, delta13C_carb_co2=9.0
        )
        @test isapprox(ray_mid.d13C_co2_pooled_eq10, 84.5 * log(2.0); atol=1.0e-9)
        @test abs(ray_mid.d13C_co2_pooled_eq10 - ray_mid.d13C_co2_pooled) < 5.0

        # Domain and argument contracts
        @test_throws DomainError closed_system_carbon_oxidation(-0.01, 291.0)
        @test_throws DomainError closed_system_carbon_oxidation(1.01, 291.0)
        @test_throws DomainError closed_system_carbon_oxidation(NaN, 291.0)
        @test_throws ArgumentError closed_system_carbon_oxidation(0.5, 291.0; pair=:bad)
    end

    @testset "Carbonate Mn/Fe and Fe/Mg Rayleigh paragenesis and siderite kinetics" begin
        # Bhattacharjee et al. (2026) Eqs. 1-2 with D_Mn_Fe = 8.2, D_Mg_Fe = 0.0025
        c_init = carbonate_cation_paragenesis(1.0)
        c_mid = carbonate_cation_paragenesis(0.5)
        c_late = carbonate_cation_paragenesis(0.2)
        @test isapprox(c_init.Mn_Fe_carb, 8.2; rtol=1.0e-12)
        @test isapprox(c_init.Mg_Fe_carb, 0.0025; rtol=1.0e-12)
        @test isapprox(c_init.Fe_Mg_carb, 1.0 / 0.0025; rtol=1.0e-12)
        @test isapprox(c_mid.Mn_Fe_carb, 8.2 * 0.5^7.2; rtol=1.0e-12)
        @test isapprox(c_mid.Fe_Mg_carb, 1.0 / (0.0025 * 0.5^(-0.9975)); rtol=1.0e-12)
        # Positive co-decline of Mn/Fe and Fe/Mg as F_Fe_rem falls (Fig. 1G inset)
        @test c_init.Mn_Fe_carb > c_mid.Mn_Fe_carb > c_late.Mn_Fe_carb > 0.0
        @test c_init.Fe_Mg_carb > c_mid.Fe_Mg_carb > c_late.Fe_Mg_carb > 0.0

        @test_throws DomainError carbonate_cation_paragenesis(0.0)
        @test_throws DomainError carbonate_cation_paragenesis(-0.2)
        @test_throws DomainError carbonate_cation_paragenesis(1.1)
        @test_throws DomainError carbonate_cation_paragenesis(0.5; D_Mn_Fe=0.0)
        @test_throws DomainError carbonate_cation_paragenesis(0.5; D_Mg_Fe=-0.1)

        # Sengupta et al. (2020) siderite nucleation and growth kinetics
        k_sub = siderite_precipitation_kinetics(0.5; T_K=293.15)
        @test isapprox(k_sub.log10_Ksp, -10.24; atol=1.0e-12)
        @test isapprox(k_sub.K_sp, 10.0^(-10.24); rtol=1.0e-12)
        @test isapprox(k_sub.SI, -0.3010299956639812; atol=1.0e-12)
        @test !k_sub.homogeneous_nucleation
        @test isapprox(k_sub.R_mol_m2_hr, 0.0; atol=1.0e-15)
        @test k_sub.mg_excluded

        k_eq = siderite_precipitation_kinetics(1.0; T_K=298.15)
        @test isapprox(k_eq.SI, 0.0; atol=1.0e-15)
        @test isapprox(k_eq.R_mol_m2_hr, 0.0; atol=1.0e-15)

        k_grow = siderite_precipitation_kinetics(10.0; T_K=293.15)
        @test isapprox(k_grow.SI, 1.0; atol=1.0e-12)
        @test !k_grow.homogeneous_nucleation
        @test isapprox(k_grow.R_mol_m2_hr, 6.539600798377723e-7; rtol=1.0e-10)
        @test isapprox(k_grow.R_mol_m2_s, 1.8165557773271451e-10; rtol=1.0e-10)
        @test k_grow.mg_excluded

        # Exact SI = 2.6 nucleation boundary and 328.15 K Mg-exclusion boundary
        k_at_nuc = siderite_precipitation_kinetics(10.0^2.6; T_K=328.14)
        k_above_nuc = siderite_precipitation_kinetics(10.0^(2.6 + 1.0e-6); T_K=328.15)
        @test !k_at_nuc.homogeneous_nucleation
        @test k_above_nuc.homogeneous_nucleation
        @test k_at_nuc.mg_excluded
        @test !k_above_nuc.mg_excluded

        @test_throws DomainError siderite_precipitation_kinetics(0.0)
        @test_throws DomainError siderite_precipitation_kinetics(-5.0)
        @test_throws DomainError siderite_precipitation_kinetics(2.0; T_K=0.0)
        @test_throws DomainError siderite_precipitation_kinetics(2.0; k_rate_mol_m2_hr=-1.0)
        @test_throws DomainError siderite_precipitation_kinetics(2.0; reaction_order=0.0)
    end
end

@testset "CM Open-System Methanogenesis Rayleigh (Guo & Eiler 2007)" begin
    # Benchmark p = 0.72 to 1.19 using default K = 0.66, alpha_ch4_hco3 = 0.910, d13C_dic_0 = 22.8
    m_lo = methanogenesis_rayleigh_13C(0.72)
    m_hi = methanogenesis_rayleigh_13C(1.19)
    @test isapprox(m_lo.F_dic, 0.84276; atol=1.0e-4)
    @test isapprox(m_hi.F_dic, 0.62668; atol=1.0e-4)
    @test isapprox(m_lo.d13C_carb_eq4, 39.10; atol=0.15)
    @test isapprox(m_hi.d13C_carb_eq4, 65.76; atol=0.15)
    @test m_hi.d13C_dic_exact > m_lo.d13C_dic_exact > 22.8

    # p = 0 recovers initial DIC and zero CH4 loss
    m0 = methanogenesis_rayleigh_13C(0.0; K=0.66)
    @test isapprox(m0.F_dic, 1.0; atol=1.0e-12)
    @test isapprox(m0.d13C_dic_exact, 22.8; atol=1.0e-12)
    @test isapprox(m0.d13C_carb_eq4, 23.7; atol=1.0e-12)

    # Equilibrium mode combines gas CO2-CH4 and aqueous DIC-CO2 fractionations with matching sign
    m_eq = methanogenesis_rayleigh_13C(
        0.90; mode=:equilibrium, T_K=301.15, f_co2_aq=0.005, f_hco3=0.8715, f_co3=0.1235
    )
    eps_gas_ref = gas_carbon_13C_fractionation(:co2_ch4, 301.15; model=:bhattacharjee2026)
    eps_dic_ref = dic_co2_13C_fractionation(
        301.15, 0.005, 0.8715, 0.1235; mode=:species_sum, output=:ln_alpha
    )
    @test isapprox(
        m_eq.alpha_ch4_dic, exp((-eps_gas_ref - eps_dic_ref) / 1000.0); rtol=1.0e-12
    )
    @test m_eq.alpha_ch4_dic < exp(-eps_gas_ref / 1000.0)
    @test m_eq.d13C_dic_exact > m0.d13C_dic_exact

    # Explicit F_dic_remaining and underflow rejection
    m_ov = methanogenesis_rayleigh_13C(0.0; F_dic_remaining=0.5)
    @test isapprox(m_ov.F_dic, 0.5; atol=1.0e-12)
    @test isapprox(m_ov.d13C_dic_exact, 88.6378226132963; atol=1.0e-8)

    @test_throws DomainError methanogenesis_rayleigh_13C(-0.1)
    @test_throws DomainError methanogenesis_rayleigh_13C(60.0)
    @test_throws DomainError methanogenesis_rayleigh_13C(0.5; K=-0.1)
    @test_throws DomainError methanogenesis_rayleigh_13C(0.5; F_dic_remaining=0.0)
    @test_throws DomainError methanogenesis_rayleigh_13C(0.5; F_dic_remaining=1.2)
    @test_throws DomainError methanogenesis_rayleigh_13C(
        0.5; f_co2_aq=0.5, f_hco3=0.5, f_co3=0.5
    )
    @test_throws ArgumentError methanogenesis_rayleigh_13C(0.5; mode=:unknown)
end

@testset "Phyllosilicate Mg Drawdown & Carbonate 26Mg/25Mg (Yoshimura 2024)" begin
    # Ryugu benchmark: 76-87% Mg removed into phyllosilicates (alpha_25 = 1.00024)
    # depletes residual fluid d25Mg by -0.34 to -0.49 permil (-0.386 permil at 80%)
    mg_76 = phyllosilicate_mg_drawdown(
        0.76, 310.15; mineral=:dolomite, model=:yoshimura2024
    )
    mg_80 = phyllosilicate_mg_drawdown(
        0.80, 310.15; alpha_25Mg_phy=1.00024, mineral=:dolomite, model=:yoshimura2024
    )
    mg_87 = phyllosilicate_mg_drawdown(
        0.87, 310.15; mineral=:dolomite, model=:yoshimura2024
    )
    @test isapprox(mg_76.d25Mg_fluid, -0.342507925353635; atol=1.0e-9)
    @test isapprox(mg_80.d25Mg_fluid, -0.386; atol=0.01)
    @test isapprox(mg_87.d25Mg_fluid, -0.4896529988463731; atol=1.0e-9)
    @test mg_87.d25Mg_fluid < mg_80.d25Mg_fluid < mg_76.d25Mg_fluid
    @test isapprox(mg_80.d26Mg_fluid, mg_80.d25Mg_fluid / 0.521; rtol=1.0e-3)
    @test mg_80.d26Mg_carb < mg_80.d26Mg_fluid
    @test mg_80.d25Mg_carb < mg_80.d25Mg_fluid
    @test isapprox(
        mg_80.d25Mg_carb - mg_80.d25Mg_fluid,
        0.521 * (mg_80.d26Mg_carb - mg_80.d26Mg_fluid);
        atol=1.0e-12,
    )

    # Exact linear mass conservation, smooth f_rem -> 0 Taylor branch, and continuity across 1e-8
    res0 = phyllosilicate_mg_drawdown(0.0, 298.15; d25Mg_0=-0.10, d26Mg_0=-0.20)
    @test isapprox(res0.d25Mg_phy_cum, -0.10 + 0.24; atol=1.0e-12)
    res_lo = phyllosilicate_mg_drawdown(9.9e-9, 298.15; d25Mg_0=-0.10, d26Mg_0=-0.20)
    res_hi = phyllosilicate_mg_drawdown(1.01e-8, 298.15; d25Mg_0=-0.10, d26Mg_0=-0.20)
    @test isapprox(res_lo.d25Mg_phy_cum, res_hi.d25Mg_phy_cum; atol=1.0e-6)
    @test isapprox(res_lo.d26Mg_phy_cum, res_hi.d26Mg_phy_cum; atol=1.0e-6)
    for f_rem in (0.0, 1.0e-12, 0.25, 0.80)
        res = phyllosilicate_mg_drawdown(f_rem, 298.15; d25Mg_0=-0.10, d26Mg_0=-0.20)
        @test isfinite(res.d25Mg_phy_cum) && isfinite(res.d26Mg_phy_cum)
        @test isapprox(
            (1.0 - f_rem) * res.d25Mg_fluid + f_rem * res.d25Mg_phy_cum, -0.10; atol=1.0e-10
        )
        @test isapprox(
            (1.0 - f_rem) * res.d26Mg_fluid + f_rem * res.d26Mg_phy_cum, -0.20; atol=1.0e-10
        )
    end

    # Magnesite with Bhattacharjee et al. (2025) DFT model
    mg_mag = phyllosilicate_mg_drawdown(
        0.80, 273.0; mineral=:magnesite, model=:bhattacharjee2025
    )
    @test isapprox(mg_mag.d26Mg_carb - mg_mag.d26Mg_fluid, -2.62; atol=0.05)

    @test_throws DomainError phyllosilicate_mg_drawdown(-0.01, 298.15)
    @test_throws DomainError phyllosilicate_mg_drawdown(1.0, 298.15)
    @test_throws DomainError phyllosilicate_mg_drawdown(0.5, 298.15; alpha_25Mg_phy=0.0)
    @test_throws DomainError phyllosilicate_mg_drawdown(0.5, 298.15; d25Mg_0=-1000.0)
end

@testset "Triple-Oxygen Water-Rock Exchange: Closed-Box & Advective (Guo & Eiler 2007; Young 2001; Palguta 2010)" begin
    @testset "Closed-box hydration mass balance reproduces Guo & Eiler (2007) Eqs. 1-3" begin
        # Exact Guo & Eiler (2007) parameters at 28 C (301.15 K), theta = 6.4/12.5
        cb_lo = closed_box_water_rock_triple_O(
            0.72, 301.15; theta_serp_water=6.4 / 12.5, mineral=:calcite
        )
        cb_hi = closed_box_water_rock_triple_O(
            1.19, 301.15; theta_serp_water=6.4 / 12.5, mineral=:calcite
        )
        @test isapprox(cb_lo.d18O_w, 7.85; atol=0.05)
        @test isapprox(cb_hi.d18O_w, 1.82; atol=0.05)
        @test isapprox(cb_lo.CapDelta17O_w_ge07, -0.30; atol=0.05)
        @test isapprox(cb_hi.CapDelta17O_w_ge07, -1.35; atol=0.05)
        @test cb_lo.d18O_w > cb_hi.d18O_w
        @test cb_lo.CapDelta17O_w > cb_hi.CapDelta17O_w
        @test !cb_lo.extrapolated_T

        # p = 0 exact initial water limit; p -> 3.5 water-exhaustion bound enforced
        cb0 = closed_box_water_rock_triple_O(0.0, 301.15)
        @test isapprox(cb0.d18O_w, 28.1; atol=1.0e-12)
        @test isapprox(cb0.d17O_w, 17.7; atol=1.0e-12)
        @test isapprox(
            cb0.CapDelta17O_carb - cb0.CapDelta17O_w,
            (cb0.theta_carb_w - 0.528) * cb0.D18O_carb_w;
            atol=1.0e-11,
        )
        cb_inv = closed_box_water_rock_triple_O(0.5, 298.15; theta_carb_water=0.528)
        @test isapprox(cb_inv.CapDelta17O_carb, cb_inv.CapDelta17O_w; atol=1.0e-12)

        cb_near = closed_box_water_rock_triple_O(3.49, 301.15)
        D18_sw = serpentine_water_18O_fractionation(301.15)
        @test isapprox(
            cb_near.d18O_w,
            (28.1 + (-4.2 - (9.0 / 7.0) * D18_sw) * 3.49) / 4.49;
            atol=1.0e-11,
        )
        @test_throws DomainError closed_box_water_rock_triple_O(3.5, 301.15)

        # Sub-zero brine carbonate flags extrapolated_T, uses equilibrium theta_eq(T), and auto-selects :bhattacharjee2025
        cb_sub = closed_box_water_rock_triple_O(
            1.0, 253.0; mineral=:magnesite, allow_extrapolation=true
        )
        @test cb_sub.extrapolated_T
        @test !isapprox(cb_sub.theta_carb_w, 0.5255; atol=1.0e-4)
        @test cb_sub.CapDelta17O_carb < cb_sub.CapDelta17O_w
        @test isapprox(
            cb_sub.CapDelta17O_carb - cb_sub.CapDelta17O_w,
            (cb_sub.theta_carb_w - 0.528) * cb_sub.D18O_carb_w;
            atol=1.0e-11,
        )
        @test_throws DomainError closed_box_water_rock_triple_O(
            1.0, 253.0; mineral=:magnesite, allow_extrapolation=false
        )
        cb_hm = closed_box_water_rock_triple_O(0.5, 298.15; mineral=:hydromagnesite)
        @test !cb_hm.extrapolated_T
        cb_hor = closed_box_water_rock_triple_O(
            0.5,
            300.0;
            mineral=:dolomite,
            carbonate_model=:horita2014,
            allow_extrapolation=true,
        )
        @test cb_hor.extrapolated_T

        @test_throws DomainError closed_box_water_rock_triple_O(-0.1, 301.15)
        @test_throws DomainError closed_box_water_rock_triple_O(
            0.5, 301.15; theta_serp_water=0.0
        )
        @test_throws DomainError closed_box_water_rock_triple_O(
            0.5, 301.15; theta_carb_water=0.0
        )
    end

    @testset "Advective triple-O exchange integrator conservation, stiffness, and ODE parity" begin
        # Conversion helper between mass W/R and oxygen-atom W/R
        r_o = water_rock_mass_to_oxygen_ratio(1.0)
        @test isapprox(r_o, 2.018412854380988; rtol=1.0e-10)
        @test isapprox(water_rock_mass_to_oxygen_ratio(0.0), 0.0; atol=1.0e-15)
        @test_throws DomainError water_rock_mass_to_oxygen_ratio(-0.5)
        @test_throws DomainError water_rock_mass_to_oxygen_ratio(1.0; eta_O_w=1.5)
        @test_throws DomainError water_rock_mass_to_oxygen_ratio(1.0; eta_O_r=0.0)

        # Closed-cell (dWR_O_flush = 0): exact prime-space conservation and RK4 ODE parity
        d18w0, d17w0 = 28.1, 17.7
        d18r0, d17r0 = -4.2, -7.4
        R_O = 1.5
        k_ex = 1.0e-11
        dt = 1.0e10

        st = step_advective_water_rock_triple_O(
            d18w0, d17w0, d18r0, d17r0, 301.15, dt, R_O; k_ex=k_ex, dWR_O_flush=0.0
        )
        to_prime(d) = 1000.0 * log1p(d / 1000.0)
        @test isapprox(
            R_O * to_prime(st.d18O_w) + to_prime(st.d18O_r),
            R_O * to_prime(d18w0) + to_prime(d18r0);
            atol=1.0e-11,
        )
        @test isapprox(
            R_O * to_prime(st.d17O_w) + to_prime(st.d17O_r),
            R_O * to_prime(d17w0) + to_prime(d17r0);
            atol=1.0e-11,
        )

        # Independent fine-step RK4 ODE verification in prime space (N = 2000 substeps)
        D18 = serpentine_water_18O_fractionation(301.15)
        dw, dr = to_prime(d18w0), to_prime(d18r0)
        h = dt / 2000
        for _ in 1:2000
            f1w = k_ex * (dr - D18 - dw)
            f1r = -R_O * f1w
            f2w = k_ex * ((dr + 0.5 * h * f1r) - D18 - (dw + 0.5 * h * f1w))
            f2r = -R_O * f2w
            f3w = k_ex * ((dr + 0.5 * h * f2r) - D18 - (dw + 0.5 * h * f2w))
            f3r = -R_O * f3w
            f4w = k_ex * ((dr + h * f3r) - D18 - (dw + h * f3w))
            f4r = -R_O * f4w
            dw += (h / 6.0) * (f1w + 2.0 * f2w + 2.0 * f3w + f4w)
            dr += (h / 6.0) * (f1r + 2.0 * f2r + 2.0 * f3r + f4r)
        end
        @test isapprox(st.d18O_w, 1000.0 * expm1(dw / 1000.0); atol=1.0e-10)
        @test isapprox(st.d18O_r, 1000.0 * expm1(dr / 1000.0); atol=1.0e-10)

        # Zero-rate identity, stiff equilibrium, and exact CapDelta17O invariance at theta = 0.528
        st0 = step_advective_water_rock_triple_O(
            d18w0, d17w0, d18r0, d17r0, 301.15, 0.0, R_O; k_ex=k_ex
        )
        @test isapprox(st0.d18O_w, d18w0; atol=1.0e-12)
        @test isapprox(st0.d18O_r, d18r0; atol=1.0e-12)

        st_eq = step_advective_water_rock_triple_O(
            d18w0,
            d17w0,
            d18r0,
            d17r0,
            301.15,
            1.0e16,
            R_O;
            k_ex=1.0e-10,
            theta_rock_water=0.528,
        )
        @test isapprox(to_prime(st_eq.d18O_r) - to_prime(st_eq.d18O_w), D18; atol=1.0e-11)
        @test isapprox(st_eq.CapDelta17O_r, st_eq.CapDelta17O_w; atol=1.0e-12)

        # Intermediate pure flushing (k_ex = 0, dWR_O_flush = R_O) tests exact 1 - exp(-1) weight
        st_mid_fl = step_advective_water_rock_triple_O(
            0.0, 0.0, d18r0, d17r0, 301.15, 1.0e8, 2.0; k_ex=0.0, dWR_O_flush=2.0
        )
        @test isapprox(
            to_prime(st_mid_fl.d18O_w), (1.0 - exp(-1.0)) * to_prime(28.1); atol=1.0e-11
        )

        # Stiff coupled advection + exchange: 1 coarse step matches 500 substeps to machine precision
        st_coarse = step_advective_water_rock_triple_O(
            28.1, 17.7, -4.2, -7.4, 301.15, 1.0e13, 0.2; k_ex=1.0e-10, dWR_O_flush=20.0
        )
        dw18_s, dw17_s, dr18_s, dr17_s = 28.1, 17.7, -4.2, -7.4
        for _ in 1:500
            sub = step_advective_water_rock_triple_O(
                dw18_s,
                dw17_s,
                dr18_s,
                dr17_s,
                301.15,
                2.0e10,
                0.2;
                k_ex=1.0e-10,
                dWR_O_flush=0.04,
            )
            dw18_s, dw17_s, dr18_s, dr17_s = sub.d18O_w, sub.d17O_w, sub.d18O_r, sub.d17O_r
        end
        @test isapprox(st_coarse.d18O_w, dw18_s; atol=1.0e-9)
        @test isapprox(st_coarse.d18O_r, dr18_s; atol=1.0e-9)
        @test isapprox(st_coarse.d18O_w, 28.1; atol=1.0e-3)
        @test isapprox(to_prime(st_coarse.d18O_r), to_prime(28.1) + D18; atol=1.0e-2)

        # Independent classical RK4 ODE verification of the coupled 2x2 advective-exchange matrix
        # (non-stiff moderate wdt and kdt with asymmetric R_O = 0.7 discriminates every matrix entry)
        R_O_rk = 0.7
        k_rk = 6.0e-11
        dt_rk = 1.0e10
        dwr_rk = 0.56
        w_rate_rk = dwr_rk / (R_O_rk * dt_rk)
        D18_rk = serpentine_water_18O_fractionation(315.0; model=:wenner1971)
        th_rk = 0.524
        D17_rk = th_rk * D18_rk
        rk4_adv = function (dw0_p, dr0_p, din_p, D_p)
            dw, dr = dw0_p, dr0_p
            n_rk = 400
            h = dt_rk / n_rk
            f_rhs(w, r) = (
                w_rate_rk * (din_p - w) + k_rk * (r - D_p - w),
                -R_O_rk * k_rk * (r - D_p - w),
            )
            for _ in 1:n_rk
                k1w, k1r = f_rhs(dw, dr)
                k2w, k2r = f_rhs(dw + 0.5 * h * k1w, dr + 0.5 * h * k1r)
                k3w, k3r = f_rhs(dw + 0.5 * h * k2w, dr + 0.5 * h * k2r)
                k4w, k4r = f_rhs(dw + h * k3w, dr + h * k3r)
                dw += (h / 6.0) * (k1w + 2.0 * k2w + 2.0 * k3w + k4w)
                dr += (h / 6.0) * (k1r + 2.0 * k2r + 2.0 * k3r + k4r)
            end
            return (1000.0 * expm1(dw / 1000.0), 1000.0 * expm1(dr / 1000.0))
        end
        dw18_rk, dr18_rk = rk4_adv(to_prime(12.0), to_prime(-4.2), to_prime(28.1), D18_rk)
        dw17_rk, dr17_rk = rk4_adv(to_prime(6.5), to_prime(-7.4), to_prime(17.7), D17_rk)
        st_rk = step_advective_water_rock_triple_O(
            12.0,
            6.5,
            -4.2,
            -7.4,
            315.0,
            dt_rk,
            R_O_rk;
            k_ex=k_rk,
            theta_rock_water=th_rk,
            dWR_O_flush=dwr_rk,
            d18O_w_in=28.1,
            d17O_w_in=17.7,
        )
        @test isapprox(st_rk.d18O_w, dw18_rk; atol=1.0e-9)
        @test isapprox(st_rk.d18O_r, dr18_rk; atol=1.0e-9)
        @test isapprox(st_rk.d17O_w, dw17_rk; atol=1.0e-9)
        @test isapprox(st_rk.d17O_r, dr17_rk; atol=1.0e-9)

        @test_throws DomainError step_advective_water_rock_triple_O(
            d18w0, d17w0, d18r0, d17r0, 301.15, -1.0, R_O
        )
        @test_throws DomainError step_advective_water_rock_triple_O(
            d18w0, d17w0, d18r0, d17r0, 301.15, dt, 0.0
        )
        @test_throws DomainError step_advective_water_rock_triple_O(
            d18w0, d17w0, d18r0, d17r0, 301.15, dt, R_O; k_ex=-1.0
        )
        @test_throws DomainError step_advective_water_rock_triple_O(
            d18w0, d17w0, d18r0, d17r0, 301.15, dt, R_O; dWR_O_flush=-0.1
        )

        # Calcite :horita2014 at 700 K with :saccocia2009 stays strictly within calibrated bounds
        cb_cal700 = closed_box_water_rock_triple_O(
            0.5,
            700.0;
            serp_model=:saccocia2009,
            mineral=:calcite,
            carbonate_model=:horita2014,
            allow_extrapolation=false,
        )
        @test !cb_cal700.extrapolated_T
        @test isfinite(cb_cal700.d18O_carb)

        # Public docstrings stay bound to public triple-O functions rather than private helpers
        doc_cb = string(@doc closed_box_water_rock_triple_O)
        doc_adv = string(@doc step_advective_water_rock_triple_O)
        @test occursin("closed_box_water_rock_triple_O", doc_cb)
        @test !occursin("_is_temp_outside_triple_O_calibration", doc_cb)
        @test occursin("step_advective_water_rock_triple_O", doc_adv)
        @test !occursin("_step_2x2_advective_exchange", doc_adv)
    end
end

@testset "Unified Decoupled Trajectory Forward Driver" begin
    times = collect(range(0.0, 5.0e13; length=6))
    temps_ci = [291.0, 284.0, 276.0, 268.0, 260.0, 253.0]
    p_hyd = [0.60, 0.72, 0.85, 0.98, 1.08, 1.19]
    f_ox = [0.15, 0.30, 0.45, 0.60, 0.75, 0.88]
    F_Fe = [0.95, 0.85, 0.75, 0.65, 0.55, 0.45]
    f_Mg = [0.20, 0.40, 0.60, 0.76, 0.82, 0.87]

    # CI closed-system cooling + Rayleigh C oxidation reproduces positive correlations
    tr_ci = run_aqueous_isotope_trajectory(
        times,
        temps_ci;
        p_hyd=p_hyd,
        f_ox=f_ox,
        F_Fe_rem=F_Fe,
        f_Mg_phy=f_Mg,
        oxygen_mode=:closed_box,
        carbon_mode=:ci_rayleigh,
        carbonate_mineral=:dolomite,
        allow_extrapolation=true,
    )
    @test length(tr_ci.d18O_carb) == 6
    @test tr_ci.d13C_carb_inst[1] > tr_ci.d13C_carb_inst[end]
    @test tr_ci.d13C_carb_pooled[1] > tr_ci.d13C_carb_pooled[end]
    @test tr_ci.Mn_Fe_carb[1] > tr_ci.Mn_Fe_carb[end]
    @test tr_ci.d26Mg_fluid[1] > tr_ci.d26Mg_fluid[end]
    @test !tr_ci.extrapolated_T[1] && tr_ci.extrapolated_T[end]

    # CM open-system methanogenesis honors d13C_bulk and separates Eq. 4 from pooled mean
    temps_cm = fill(301.15, 6)
    tr_cm = run_aqueous_isotope_trajectory(
        times,
        temps_cm;
        p_hyd=p_hyd,
        oxygen_mode=:closed_box,
        carbon_mode=:cm_methanogenesis,
        carbonate_mineral=:calcite,
    )
    tr_cm_shift = run_aqueous_isotope_trajectory(
        times,
        temps_cm;
        p_hyd=p_hyd,
        oxygen_mode=:closed_box,
        carbon_mode=:cm_methanogenesis,
        carbonate_mineral=:calcite,
        d13C_bulk=10.0,
    )
    @test tr_cm.d13C_carb_inst[end] > tr_cm.d13C_carb_inst[1] + 20.0
    @test tr_cm.d13C_carb_pooled[end] < tr_cm.d13C_carb_inst[end]
    @test isapprox(tr_cm.d13C_carb_eq4[end], 65.76; atol=0.15)
    @test tr_cm_shift.d13C_dic[1] < tr_cm.d13C_dic[1] - 10.0
    @test tr_cm.d18O_w[1] > tr_cm.d18O_w[end]

    # Advective mode with :ci_reversible and :magnesite verifies reversible carbon and theta_eq
    wr_cum = [0.0, 0.2, 0.5, 1.0, 2.0, 4.0]
    tr_adv = run_aqueous_isotope_trajectory(
        times,
        temps_cm;
        WR_cum=wr_cum,
        oxygen_mode=:advective,
        carbon_mode=:ci_reversible,
        carbonate_mineral=:magnesite,
        mg_model=:bhattacharjee2025,
        f_ox=f_ox,
    )
    ci_ref_end = closed_system_carbon_oxidation(
        f_ox[end], temps_cm[end]; mineral=:magnesite
    )
    @test isapprox(tr_adv.d13C_carb_inst[end], ci_ref_end.d13C_carb_rev; atol=1.0e-12)
    @test isapprox(tr_adv.d13C_carb_pooled[end], ci_ref_end.d13C_carb_rev; atol=1.0e-12)
    @test tr_adv.CapDelta17O_carb[end] < tr_adv.CapDelta17O_w[end]

    # Explicit Mn_Fe_fluid0 and Mg_Fe_fluid0 forward directly to carbonate_cation_paragenesis
    tr_cat = run_aqueous_isotope_trajectory(
        times,
        temps_ci;
        F_Fe_rem=F_Fe,
        f_Mg_phy=f_Mg,
        Mn_Fe_fluid0=0.4,
        Mg_Fe_fluid0=2.5,
        allow_extrapolation=true,
    )
    cat_ref = carbonate_cation_paragenesis(F_Fe[end]; Mn_Fe_fluid0=0.4, Mg_Fe_fluid0=2.5)
    @test isapprox(tr_cat.Mn_Fe_carb[end], cat_ref.Mn_Fe_carb; rtol=1.0e-12)
    @test isapprox(tr_cat.Fe_Mg_carb[end], cat_ref.Fe_Mg_carb; rtol=1.0e-12)

    # High-temperature (>350 K) CI trajectory succeeds with explicit gas_model = :richet1977
    tr_hiT = run_aqueous_isotope_trajectory(
        [0.0, 1.0e12],
        [360.0, 420.0];
        f_ox=[0.2, 0.6],
        gas_model=:richet1977,
        allow_extrapolation=false,
    )
    ci_hiT = closed_system_carbon_oxidation(
        0.6, 420.0; gas_model=:richet1977, allow_extrapolation=false
    )
    @test isapprox(tr_hiT.d13C_carb_pooled[2], ci_hiT.d13C_carb_pooled; rtol=1.0e-12)
    @test !any(tr_hiT.extrapolated_T)

    # Validation contracts: NaN, negative WR_cum, non-monotonic, mismatched lengths, invalid modes
    @test_throws DomainError run_aqueous_isotope_trajectory([NaN], [300.0])
    @test_throws DomainError run_aqueous_isotope_trajectory(
        [0.0, 10.0], [300.0, 300.0]; WR_cum=[-5.0, -2.0], oxygen_mode=:advective
    )
    @test_throws DomainError run_aqueous_isotope_trajectory(
        times, temps_cm; WR_cum=[0.0, 1.0, 0.5, 1.0, 2.0, 3.0], oxygen_mode=:advective
    )
    @test_throws DomainError run_aqueous_isotope_trajectory(
        times,
        temps_cm;
        p_hyd=[0.6, 0.8, 0.7, 0.9, 1.0, 1.1],
        carbon_mode=:cm_methanogenesis,
    )
    @test_throws DomainError run_aqueous_isotope_trajectory(
        times, temps_ci; Mn_Fe_fluid0=0.0
    )
    @test_throws DomainError run_aqueous_isotope_trajectory(
        times, temps_ci; Mg_Fe_fluid0=-1.0
    )
    @test_throws DomainError run_aqueous_isotope_trajectory(
        [0.0, 10.0, 5.0], [300.0, 300.0, 300.0]
    )
    @test_throws ArgumentError run_aqueous_isotope_trajectory(Float64[], Float64[])
    @test_throws DimensionMismatch run_aqueous_isotope_trajectory(times, [300.0, 300.0])
    @test_throws ArgumentError run_aqueous_isotope_trajectory(
        times, temps_cm; oxygen_mode=:invalid
    )
    @test_throws ArgumentError run_aqueous_isotope_trajectory(
        times, temps_cm; carbon_mode=:invalid
    )
    @test_throws ArgumentError run_aqueous_isotope_trajectory(
        times, temps_cm; carbonate_mineral=:magnesite, mg_model=:yoshimura2024
    )
end

@testset "Opt-In Marker Cumulative Water-Rock Flux Hook (output.track_water_rock_ratio)" begin
    # 1. Default config has track_water_rock_ratio == false and does not allocate :water_rock
    cfg_def = default_config()
    @test !cfg_def.output.track_water_rock_ratio
    m_def = init_marker_arrays(4, cfg_def, default_grid_coordinates())
    @test water_rock_flux_length(m_def, false) === nothing
    @test_throws ArgumentError water_rock_flux_length(m_def, true)

    # 2. Bitwise invariance: default run with track_water_rock_ratio=false vs explicit false
    cfg_base = override_config(
        load_config(joinpath(@__DIR__, "..", "configs", "test_quick.toml")),
        Dict{String,Any}(
            "grid.Nx" => 11,
            "grid.Ny" => 11,
            "materials.tkm0" => [310.0, 310.0, 170.0],
            "reaction.active" => false,
            "time.dt_initial" => 100.0,
            "time.dt_longest" => 100.0,
            "time.n_steps" => 2,
            "output.savematstep" => 10,
            "output.save_final" => false,
            "output.telemetrystep" => 10,
            "output.track_water_rock_ratio" => false,
        ),
    )
    cfg_on = override_config(
        cfg_base, Dict{String,Any}("output.track_water_rock_ratio" => true)
    )
    @test !cfg_base.output.track_water_rock_ratio
    @test cfg_on.output.track_water_rock_ratio
    @test "output.track_water_rock_ratio" in compare_restart_configs(cfg_on, cfg_base)

    # CLI restart config preserves track_water_rock_ratio = true
    cfg_cli = rebuild_cli_restart_config(cfg_on, "/tmp/fake_restart.jld2")
    @test cfg_cli.output.track_water_rock_ratio
    @test cfg_cli.output.restart_from == "/tmp/fake_restart.jld2"

    # Enabling track_water_rock_ratio under porosity.model = :henke2012 emits a warning
    cfg_dry = override_config(
        default_config(),
        Dict{String,Any}(
            "porosity.model" => "henke2012",
            "reaction.active" => false,
            "venting.active" => false,
            "materials.XWsolidm_init" => [0.0, 0.0, NaN],
            "poroelasticity.phimin" => 1.0e-4,
            "output.track_water_rock_ratio" => true,
        ),
    )
    @test_logs (:warn, r"WR_flux_m") validate_config(cfg_dry)

    # 3. Exact analytical & grid-independent accumulation on a uniform Darcy field
    coords_c = GridCoordinates(11, 11; xsize=1.0e5, ysize=1.0e5)
    coords_f = GridCoordinates(21, 21; xsize=1.0e5, ysize=1.0e5)
    for (coords_g, res_tag) in ((coords_c, :coarse), (coords_f, :fine))
        m_arr = init_marker_arrays(3, cfg_on, coords_g)
        @test haskey(m_arr.groups, :water_rock)
        wr = water_rock_flux_length(m_arr, true)
        @test all(v -> isapprox(v, 0.0; atol=0.0), wr)
        # Marker 1: warm porous rock (liquid water); Marker 2: frozen rock; Marker 3: sticky air
        m_arr.core.xm .= [5.0e4, 5.0e4, 5.0e4]
        m_arr.core.ym .= [5.0e4, 5.0e4, 5.0e4]
        m_arr.core.tm .= [1, 1, 3]
        m_arr.core.tkm .= [300.0, 200.0, 300.0]
        m_arr.core.phim .= [0.25, 0.25, 0.25]
        # Stale solid-ice density on rhofluidcur must NOT contaminate newly thawed liquid marker
        m_arr.core.rhofluidcur .= [917.0, 917.0, 917.0]

        qxD = fill(3.0e-9, coords_g.Ny1, coords_g.Nx)
        qyD = fill(4.0e-9, coords_g.Ny, coords_g.Nx1)
        dt_val = 1.0e10
        accumulate_marker_water_rock_flux!(m_arr, qxD, qyD, coords_g, cfg_on, dt_val)

        # Expected grid-independent mass-flux length: rho_f(T) * hypot(3e-9, 4e-9) * dt / ((1 - phi) * rho_s)
        rho_s = cfg_on.materials.rhosolidm[1]
        T_melt = effective_fluid_melting_temperature(cfg_on.thermodynamics)
        rho_f = Erebus.compute_rhofluid(
            300.0,
            cfg_on.materials.rhofluidm[1],
            cfg_on.materials.alphafluidm[1],
            T_melt;
            thermal_buoyancy=cfg_on.thermodynamics.thermal_buoyancy,
        )
        expected_len = (rho_f * 5.0e-9 * dt_val) / ((1.0 - 0.25) * rho_s)
        @test isapprox(wr[1], expected_len; rtol=1.0e-12)
        @test isapprox(wr[2], 0.0; atol=1.0e-15)
        @test isapprox(wr[3], 0.0; atol=1.0e-15)
    end

    # 3b. Spatially varying non-uniform Darcy field on asymmetric cells (4, 7) and swapped (7, 4)
    #     Tests production code directly for index orientation, face averaging, and analytical rho_f
    m_nonunif = init_marker_arrays(2, cfg_on, coords_c)
    i_c, j_c = 4, 7
    m_nonunif.core.xm .= [(j_c - 0.5) * coords_c.dx, (i_c - 0.5) * coords_c.dx]
    m_nonunif.core.ym .= [(i_c - 0.5) * coords_c.dy, (j_c - 0.5) * coords_c.dy]
    m_nonunif.core.tm .= [1, 1]
    m_nonunif.core.tkm .= [320.0, 320.0]
    m_nonunif.core.phim .= [0.2, 0.2]
    qx_var = [(1.0e-9 * i + 3.0e-9 * j) for i in 1:(coords_c.Ny1), j in 1:(coords_c.Nx)]
    qy_var = [(2.0e-9 * i - 5.0e-10 * j) for i in 1:(coords_c.Ny), j in 1:(coords_c.Nx1)]
    dt_var = 2.0e9
    accumulate_marker_water_rock_flux!(m_nonunif, qx_var, qy_var, coords_c, cfg_on, dt_var)
    # Cell (i_c=4, j_c=7) surrounds P-node (5, 8): average Vx at (5, 7)/(5, 8) and Vy at (4, 8)/(5, 8)
    qx_expected = 0.5 * ((1.0e-9 * 5 + 3.0e-9 * 7) + (1.0e-9 * 5 + 3.0e-9 * 8))
    qy_expected = 0.5 * ((2.0e-9 * 4 - 5.0e-10 * 8) + (2.0e-9 * 5 - 5.0e-10 * 8))
    # Swapped cell (i_c=7, j_c=4) surrounds P-node (8, 5): average Vx at (8, 4)/(8, 5) and Vy at (7, 5)/(8, 5)
    qx_swapped = 0.5 * ((1.0e-9 * 8 + 3.0e-9 * 4) + (1.0e-9 * 8 + 3.0e-9 * 5))
    qy_swapped = 0.5 * ((2.0e-9 * 7 - 5.0e-10 * 5) + (2.0e-9 * 8 - 5.0e-10 * 5))
    T_melt_ref = cfg_on.thermodynamics.tmfluidphase
    rho_f_analytical = if cfg_on.thermodynamics.thermal_buoyancy
        cfg_on.materials.rhofluidm[1] *
        (1.0 - cfg_on.materials.alphafluidm[1] * (320.0 - T_melt_ref))
    else
        cfg_on.materials.rhofluidm[1]
    end
    expected_nonunif =
        (rho_f_analytical * hypot(qx_expected, qy_expected) * dt_var) /
        ((1.0 - 0.2) * cfg_on.materials.rhosolidm[1])
    expected_swapped =
        (rho_f_analytical * hypot(qx_swapped, qy_swapped) * dt_var) /
        ((1.0 - 0.2) * cfg_on.materials.rhosolidm[1])
    @test isapprox(m_nonunif.groups.water_rock.WR_flux_m[1], expected_nonunif; rtol=1.0e-12)
    @test isapprox(m_nonunif.groups.water_rock.WR_flux_m[2], expected_swapped; rtol=1.0e-12)
    @test !isapprox(
        m_nonunif.groups.water_rock.WR_flux_m[1],
        m_nonunif.groups.water_rock.WR_flux_m[2];
        rtol=1.0e-2,
    )

    # Safety guards: tm == 0, NaN coords, Inf dt, undersized qxD/qyD
    m_guard = init_marker_arrays(1, cfg_on, coords_c)
    resize!(m_guard, 2)
    m_guard.core.xm .= [5.0e4, NaN]
    m_guard.core.ym .= [5.0e4, 5.0e4]
    m_guard.core.tkm .= [300.0, 300.0]
    m_guard.core.phim .= [0.25, 0.25]
    qx_ok = fill(3.0e-9, coords_c.Ny1, coords_c.Nx)
    qy_ok = fill(4.0e-9, coords_c.Ny, coords_c.Nx1)
    accumulate_marker_water_rock_flux!(m_guard, qx_ok, qy_ok, coords_c, cfg_on, 1.0e10)
    @test isapprox(m_guard.groups.water_rock.WR_flux_m[2], 0.0; atol=0.0)
    prev_wr1 = m_guard.groups.water_rock.WR_flux_m[1]
    accumulate_marker_water_rock_flux!(m_guard, qx_ok, qy_ok, coords_c, cfg_on, Inf)
    @test isapprox(m_guard.groups.water_rock.WR_flux_m[1], prev_wr1; atol=0.0)
    @test_throws DimensionMismatch accumulate_marker_water_rock_flux!(
        m_guard, zeros(2, 2), zeros(2, 2), coords_c, cfg_on, 1.0e10
    )

    # 4. Full 2-D run with track_water_rock_ratio=true matches default state bitwise on core fields,
    #    accumulates non-negative finite WR_flux_m, and survives checkpoint save/load bitwise
    mktempdir() do tmpdir
        cfg_run_off = override_config(
            cfg_base, Dict{String,Any}("output.output_dir" => joinpath(tmpdir, "off"))
        )
        cfg_run_on = override_config(
            cfg_on,
            Dict{String,Any}(
                "output.output_dir" => joinpath(tmpdir, "on"),
                "output.savematstep" => 2,
                "output.save_final" => true,
            ),
        )
        st_off = run_simulation(cfg_run_off)
        st_on = run_simulation(cfg_run_on)
        @test !haskey(st_off.markers.groups, :water_rock)
        @test haskey(st_on.markers.groups, :water_rock)
        @test isequal(st_off.markers.core.tkm, st_on.markers.core.tkm)
        @test isequal(st_off.markers.core.phim, st_on.markers.core.phim)

        wr_on = water_rock_flux_length(st_on.markers, true)
        @test all(v -> isfinite(v) && v >= 0.0, wr_on)
        rock_idx = findall(<(3), st_on.markers.core.tm)
        air_idx = findall(==(3), st_on.markers.core.tm)
        @test any(i -> wr_on[i] > 0.0, rock_idx)
        @test all(i -> isapprox(wr_on[i], 0.0; atol=0.0), air_idx)

        # Checkpoint round-trip preserves WR_flux_m bitwise
        ckpt = joinpath(tmpdir, "on", "output_00002.jld2")
        @test isfile(ckpt)
        restored_st, _, _ = load_simulation_state(ckpt; cfg=cfg_run_on)
        @test haskey(restored_st.markers.groups, :water_rock)
        @test isequal(restored_st.markers.groups.water_rock.WR_flux_m, wr_on)

        # Flipping track_water_rock_ratio without force_restart_config throws CheckpointError
        @test_throws CheckpointError load_simulation_state(ckpt; cfg=cfg_run_off)

        # Restoring same checkpoint with track_water_rock_ratio=false and force_restart_config=true ignores WR_flux_m cleanly
        restored_off, _, _ = load_simulation_state(
            ckpt; cfg=cfg_run_off, force_restart_config=true
        )
        @test !haskey(restored_off.markers.groups, :water_rock)

        # Restoring a checkpoint lacking WR_flux_m with track_water_rock_ratio=true warns & zeros
        ckpt_no_wr = joinpath(tmpdir, "no_wr.jld2")
        raw_d = JLD2.load(ckpt)
        delete!(raw_d, "WR_flux_m")
        JLD2.save(ckpt_no_wr, raw_d)
        restored_zero, _, _ = @test_logs (:warn, r"WR_flux_m") load_simulation_state(
            ckpt_no_wr; cfg=cfg_run_on, force_restart_config=true
        )
        @test all(
            v -> isapprox(v, 0.0; atol=0.0),
            restored_zero.markers.groups.water_rock.WR_flux_m,
        )

        # Wrong-length or negative/NaN WR_flux_m throws CheckpointError
        ckpt_bad = joinpath(tmpdir, "bad_wr.jld2")
        raw_bad = JLD2.load(ckpt)
        raw_bad["WR_flux_m"] = [0.0, 1.0]
        JLD2.save(ckpt_bad, raw_bad)
        @test_throws CheckpointError load_simulation_state(ckpt_bad; cfg=cfg_run_on)

        ckpt_neg = joinpath(tmpdir, "neg_wr.jld2")
        raw_neg = JLD2.load(ckpt)
        raw_neg["WR_flux_m"] = fill(-1.0, length(wr_on))
        JLD2.save(ckpt_neg, raw_neg)
        @test_throws CheckpointError load_simulation_state(ckpt_neg; cfg=cfg_run_on)
    end

    # 5. Marker container & lifecycle invariants: WaterRockGroup ops, replenish, telescoping, accretion
    coords_lc = GridCoordinates(11, 11; xsize=1.0e5, ysize=1.0e5)
    n_init = 20
    m_lc = init_marker_arrays(n_init, cfg_on, coords_lc)
    wr_init = collect(range(1.0, 20.0; length=n_init))
    m_lc.groups.water_rock.WR_flux_m .= wr_init
    @test length(m_lc.groups.water_rock) == 1
    @test length(collect(m_lc.groups.water_rock)) == 1
    @test keys(m_lc.groups.water_rock) == (:WR_flux_m,)
    @test haskey(merge((; a=1), m_lc.groups.water_rock), :WR_flux_m)
    m_copy = copy(m_lc)
    push_marker!(m_copy; xm=5.0e4, ym=5.0e4, tm=1, WR_flux_m=7.5)
    @test length(m_copy.groups.water_rock.WR_flux_m) == n_init + 1
    @test isapprox(m_copy.groups.water_rock.WR_flux_m[end], 7.5; atol=0.0)
    # restore_marker_arrays! resizes and zeros target-only :water_rock group cleanly
    m_src_off = init_marker_arrays(6, cfg_base, coords_lc)
    restore_marker_arrays!(m_copy, m_src_off)
    @test length(m_copy.groups.water_rock.WR_flux_m) == 6
    @test all(v -> isapprox(v, 0.0; atol=0.0), m_copy.groups.water_rock.WR_flux_m)
    # Checkpoint helper & reconstruction accept NamedTuple or WaterRockGroup
    d_legacy = Erebus._collect_checkpoint_marker_dict(
        nothing; xm=m_lc.core.xm, water_rock_props=m_lc.groups.water_rock
    )
    @test haskey(d_legacy, :WR_flux_m)
    m_rec = Erebus._reconstruct_checkpoint_marker_arrays(
        m_lc.core,
        (;
            Xfem=nothing,
            Xfem0=nothing,
            Xfe_bulk=nothing,
            XH2Om=nothing,
            XCm=nothing,
            XNm=nothing,
            XSm=nothing,
            X_graphite_m=nothing,
            F_extract_m=nothing,
            Xfe_H_m=nothing,
            Xfe_C_m=nothing,
            Xfe_N_m=nothing,
            Xfe_S_m=nothing,
            Xmin_troilite_m=nothing,
            Xmin_schreibersite_m=nothing,
            Xmin_cohenite_m=nothing,
            Xmin_graphite_m=nothing,
            Xmin_nitride_m=nothing,
            Xmin_metal_matrix_m=nothing,
            t_accreted=nothing,
            hcnspo_props=nothing,
            redox_props=nothing,
            porosity_props=nothing,
            hydrothermal_props=nothing,
            water_rock_props=(; WR_flux_m=wr_init),
        ),
        n_init,
    )
    @test m_rec.groups.water_rock isa WaterRockGroup
    @test isequal(copy(m_rec).groups.water_rock.WR_flux_m, wr_init)
    m_lc.core.xm .= range(1.0e4, 9.0e4; length=n_init)
    m_lc.core.ym .= range(1.0e4, 9.0e4; length=n_init)
    m_lc.core.tm .= 1
    mdis, mnum = Erebus.setup_marker_geometry_helpers(coords_lc)
    n_after = replenish_markers!(
        m_lc, mdis, mnum; coords=coords_lc, cfg=cfg_on, rng=MersenneTwister(1)
    )
    @test n_after > n_init
    @test length(m_lc.groups.water_rock.WR_flux_m) == n_after
    @test minimum(m_lc.groups.water_rock.WR_flux_m) >= first(wr_init)
    @test maximum(m_lc.groups.water_rock.WR_flux_m) <= last(wr_init)

    # Telescoping appends 0.0 for outer sticky-air markers and preserves existing rock WR_flux_m
    wr_before_tel = copy(m_lc.groups.water_rock.WR_flux_m)
    coords_tel = GridCoordinates(15, 15; xsize=1.4e5, ysize=1.4e5)
    n_tel = telescope_marker_arrays!(
        m_lc; old_coords=coords_lc, new_coords=coords_tel, cfg=cfg_on
    )
    @test n_tel > n_after
    @test length(m_lc.groups.water_rock.WR_flux_m) == n_tel
    @test isequal(view(m_lc.groups.water_rock.WR_flux_m, 1:n_after), wr_before_tel)
    @test all(
        v -> isapprox(v, 0.0; atol=0.0),
        view(m_lc.groups.water_rock.WR_flux_m, (n_after + 1):n_tel),
    )

    # Accretion zeros WR_flux_m when sticky-air markers convert to newly accreted crust
    m_acc = init_marker_arrays(2, cfg_on, coords_lc)
    m_acc.core.xm .= [coords_lc.xcenter + 1.5e4, coords_lc.xcenter + 4.0e4]
    m_acc.core.ym .= [coords_lc.ycenter, coords_lc.ycenter]
    m_acc.core.tm .= [3, 3]
    m_acc.groups.water_rock.WR_flux_m .= [42.0, 99.0]
    advance_accretion_boundary!(1.0e4, 1.0e4, m_acc; cfg=cfg_on, coords=coords_lc)
    @test m_acc.core.tm[1] == 2
    @test isapprox(m_acc.groups.water_rock.WR_flux_m[1], 0.0; atol=0.0)
    @test isapprox(m_acc.groups.water_rock.WR_flux_m[2], 99.0; atol=0.0)
end

@testset "H3 Primordial CO2-Ice Dilution & 2-D Snapshot Isotope Analysis Bridge" begin
    # 1. Exact 13C atom-fraction mixing (Fujiya et al., 2019, 2023) vs linear delta mixing
    dil_org = co2_ice_dilution_13C(0.0, 291.0; d13C_co2_ice=80.0, d13C_organic=-30.0)
    dil_ice = co2_ice_dilution_13C(1.0, 291.0; d13C_co2_ice=80.0, d13C_organic=-30.0)
    dil_mid = co2_ice_dilution_13C(
        0.5, 291.0; d13C_co2_ice=80.0, d13C_organic=-30.0, delta13C_carb_co2=10.0
    )
    @test isapprox(dil_org.d13C_dic_exact, -30.0; atol=1.0e-12)
    @test isapprox(dil_ice.d13C_dic_exact, 80.0; atol=1.0e-12)
    @test isapprox(dil_mid.d13C_dic_linear, 25.0; atol=1.0e-12)
    # Independent analytical 13C atom-fraction check (R_VPDB = 0.0111802)
    R_vpdb = 0.0111802
    F_ice = (R_vpdb * 1.080) / (1.0 + R_vpdb * 1.080)
    F_org = (R_vpdb * 0.970) / (1.0 + R_vpdb * 0.970)
    F_mid = 0.5 * (F_ice + F_org)
    d_mid_expected = 1000.0 * ((F_mid / (1.0 - F_mid)) / R_vpdb - 1.0)
    @test isapprox(dil_mid.d13C_dic_exact, d_mid_expected; atol=1.0e-12)
    @test isapprox(
        dil_mid.d13C_dic_exact - dil_mid.d13C_dic_linear, -0.0334369; atol=1.0e-5
    )
    # Carbonate exact ratio-space mapping vs fully linearized delta + offset approximation
    expected_carb_exact =
        1000.0 * ((1.0 + d_mid_expected / 1000.0) * exp(10.0 / 1000.0) - 1.0)
    @test isapprox(dil_mid.d13C_carb_exact, expected_carb_exact; atol=1.0e-12)
    @test isapprox(dil_mid.d13C_carb_linear, 35.0; atol=1.0e-12)
    @test isapprox(dil_mid.carb_co2_offset, 10.0; atol=1.0e-12)
    # Non-dolomite mineral (:magnesite) and default offset path
    dil_mag = co2_ice_dilution_13C(0.5, 298.15; mineral=:magnesite)
    @test isfinite(dil_mag.d13C_carb_exact)
    @test dil_mag.d13C_carb_exact > dil_mag.d13C_dic_exact
    @test_throws DomainError co2_ice_dilution_13C(-0.01, 291.0)
    @test_throws DomainError co2_ice_dilution_13C(1.01, 291.0)
    @test_throws DomainError co2_ice_dilution_13C(NaN, 291.0)
    @test_throws DomainError co2_ice_dilution_13C(0.5, -5.0; delta13C_carb_co2=10.0)
    @test_throws DomainError co2_ice_dilution_13C(0.5, NaN; delta13C_carb_co2=10.0)
    @test_throws DomainError co2_ice_dilution_13C(0.5, 250.0; allow_extrapolation=false)
    @test_throws DomainError co2_ice_dilution_13C(0.5, 291.0; d13C_co2_ice=-1000.0)
    @test_throws DomainError co2_ice_dilution_13C(0.5, 291.0; d13C_organic=-1000.0)
    @test_throws DomainError co2_ice_dilution_13C(0.5, 291.0; delta13C_carb_co2=NaN)

    # 2. summarize_marker_aqueous_state: disjoint shell partition & pool-weighted redox
    coords_s = GridCoordinates(11, 11; xsize=1.0e5, ysize=1.0e5)
    cfg_s = override_config(
        default_config(),
        Dict{String,Any}("output.track_water_rock_ratio" => true, "redox.active" => true),
    )
    m_s = init_marker_arrays(5, cfg_s, coords_s)
    # Place 2 markers in [0, 0.5 R), 1 at exact r = 0.5 R, 1 at r = 1.0 R, 1 sticky air
    R_p = 4.0e4
    m_s.core.xm .= [
        coords_s.xcenter + 0.1 * R_p,
        coords_s.xcenter + 0.3 * R_p,
        coords_s.xcenter + 0.5 * R_p,
        coords_s.xcenter + 1.0 * R_p,
        coords_s.xcenter + 0.2 * R_p,
    ]
    m_s.core.ym .= fill(coords_s.ycenter, 5)
    m_s.core.tm .= [1, 2, 1, 2, 3]
    m_s.core.w3d_m .= [1.0, 3.0, 2.0, 2.0, 1.0]
    m_s.core.tkm .= [260.0, 280.0, 270.0, 250.0, 300.0]
    m_s.core.phim .= [0.20, 0.30, 0.25, 0.0, 0.50]
    m_s.core.XWsolidm .= [0.10, 0.30, 0.20, 0.05, 0.0]
    m_s.groups.water_rock.WR_flux_m .= [2.0, 6.0, 4.0, 0.0, 99.0]
    # Asymmetric Fe and C pools test pool-weighted (not unweighted-ratio) aggregation
    m_s.groups.redox.nFe0_m .= [0.0, 0.0, 0.0, 0.0, 0.0]
    m_s.groups.redox.nFe2_m .= [1.0, 1.0, 1.0, 1.0, 1.0]
    m_s.groups.redox.nFe3_m .= [0.0, 3.0, 1.0, 0.0, 0.0]
    m_s.groups.redox.nCO2_m .= [1.0, 9.0, 2.0, 0.0, 0.0]
    m_s.groups.redox.nCO_m .= [3.0, 1.0, 2.0, 0.0, 0.0]
    m_s.groups.redox.nCH4_m .= zeros(5)

    inner = summarize_marker_aqueous_state(
        m_s,
        coords_s;
        r_planet_m=R_p,
        r_bin_frac=(0.0, 0.5),
        path_length_m=2.0,
        T_melt_K=256.5,
    )
    outer = summarize_marker_aqueous_state(
        m_s,
        coords_s;
        r_planet_m=R_p,
        r_bin_frac=(0.5, 1.0),
        path_length_m=2.0,
        T_melt_K=256.5,
    )
    empty_sh = summarize_marker_aqueous_state(
        m_s, coords_s; r_planet_m=R_p, r_bin_frac=(0.6, 0.9)
    )
    @test inner.n_rock_markers == 2
    @test outer.n_rock_markers == 2
    @test empty_sh.n_rock_markers == 0
    @test isnan(empty_sh.T_mean_K)
    # Volume-weighted T, phi, XW distinguish w3d=[1,3] from unweighted means
    @test isapprox(inner.T_mean_K, 275.0; atol=1.0e-12)
    @test isapprox(inner.phi_mean, 0.275; atol=1.0e-12)
    @test isapprox(inner.XW_mean, 0.25; atol=1.0e-12)
    # Pool-weighted inner f_ox = (1*1 + 3*9) / (1*4 + 3*10) = 28/34 (unweighted mean would be 0.575)
    @test isapprox(inner.f_ox, 28.0 / 34.0; atol=1.0e-12)
    # Pool-weighted inner V_Fe_nS = (2*(1*1 + 3*1) + 3*(1*0 + 3*3)) / (1*1 + 3*4) = 35/13
    @test isapprox(inner.V_Fe_nS, 35.0 / 13.0; atol=1.0e-12)
    # Weighted WR_flux_mean_m = (1*2 + 3*6) / 4 = 5.0 m => WR_mass = 2.5
    @test isapprox(inner.WR_flux_mean_m, 5.0; atol=1.0e-12)
    @test isapprox(inner.WR_mass_mean, 2.5; atol=1.0e-12)
    @test isapprox(inner.liquid_fraction, 1.0; atol=1.0e-12)
    @test isapprox(outer.liquid_fraction, 0.5; atol=1.0e-12)
    # Exact boundary T == T_melt is frozen (not liquid); w3d-weighted liquid_fraction = 3/(1+3) = 0.75
    at_melt = summarize_marker_aqueous_state(
        m_s, coords_s; r_planet_m=R_p, r_bin_frac=(0.0, 0.5), T_melt_K=260.0
    )
    @test isapprox(at_melt.liquid_fraction, 0.75; atol=1.0e-12)
    # NaN exclusion in numerator and weight denominator plus missing optional groups
    m_nan = init_marker_arrays(3, default_config(), coords_s)
    m_nan.core.xm .= fill(coords_s.xcenter + 0.1 * R_p, 3)
    m_nan.core.ym .= fill(coords_s.ycenter, 3)
    m_nan.core.tm .= [1, 1, 1]
    m_nan.core.w3d_m .= [0.0, 2.0, 2.0]
    m_nan.core.tkm .= [260.0, 280.0, NaN]
    m_nan.core.phim .= [0.2, 0.4, 0.3]
    m_nan.core.XWsolidm .= [0.1, 0.4, NaN]
    s_nan = summarize_marker_aqueous_state(m_nan, coords_s; r_planet_m=R_p)
    # Marker 1 w3d=0 falls back to 1.0; marker 3 NaN is excluded from weights
    @test isapprox(s_nan.T_mean_K, (1.0 * 260.0 + 2.0 * 280.0) / 3.0; atol=1.0e-12)
    @test isapprox(s_nan.XW_mean, (1.0 * 0.1 + 2.0 * 0.4) / 3.0; atol=1.0e-12)
    @test isnan(s_nan.WR_flux_mean_m)
    @test isnan(s_nan.f_ox)
    @test isnan(s_nan.V_Fe_nS)
    @test_throws DomainError summarize_marker_aqueous_state(m_s, coords_s; r_planet_m=0.0)
    @test_throws DomainError summarize_marker_aqueous_state(
        m_s, coords_s; r_planet_m=R_p, r_bin_frac=(0.6, 0.5)
    )
    @test_throws DomainError summarize_marker_aqueous_state(
        m_s, coords_s; r_planet_m=R_p, path_length_m=0.0
    )
    @test_throws DomainError summarize_marker_aqueous_state(
        m_s, coords_s; r_planet_m=R_p, T_melt_K=0.0
    )
    @test_throws DomainError summarize_marker_aqueous_state(
        m_s, coords_s; r_planet_m=R_p, xcenter=NaN
    )

    # 3. analyze_snapshot_isotopes: JLD2 checkpoint sequence round-trip & Lagrangian tracking
    mktempdir() do tmpdir
        cfg_snap = override_config(
            load_config(joinpath(@__DIR__, "..", "configs", "test_quick.toml")),
            Dict{String,Any}(
                "grid.Nx" => 15,
                "grid.Ny" => 15,
                "grid.xsize" => 120_000.0,
                "grid.ysize" => 120_000.0,
                "geometry.xcenter" => 60_000.0,
                "geometry.ycenter" => 60_000.0,
                "geometry.rplanet" => 50_000.0,
                "geometry.spherical_metric" => true,
                "geometry.spherical_flow" => true,
                "materials.tkm0" => [266.0, 266.0, 170.0],
                "materials.XWsolidm_init" => [0.0, 0.0, NaN],
                "thermodynamics.brine_freezing_active" => true,
                "thermodynamics.w_salt_brine" => 0.20,
                "thermodynamics.thermal_buoyancy" => true,
                "reaction.active" => true,
                "redox.active" => true,
                "time.dt_initial" => 1.0e4,
                "time.dt_longest" => 1.0e4,
                "time.n_steps" => 2,
                "solver.seed" => 42,
                "output.output_dir" => tmpdir,
                "output.mode" => "snapshots",
                "output.savematstep" => 1,
                "output.save_final" => true,
                "output.telemetrystep" => 1,
                "output.track_water_rock_ratio" => true,
            ),
        )
        run_simulation(cfg_snap)
        paths = sort([joinpath(tmpdir, f) for f in readdir(tmpdir) if endswith(f, ".jld2")])
        @test length(paths) >= 3
        # Unsorted input paths must be sorted by timestep and match the ordered in-memory call
        res_jld = analyze_snapshot_isotopes(
            reverse(paths);
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            oxygen_mode=:advective,
            carbon_mode=:none,
            allow_extrapolation=true,
        )
        loaded = [load_simulation_state(p) for p in paths]
        states = [x[1] for x in loaded]
        res_mem = analyze_snapshot_isotopes(
            states,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            oxygen_mode=:advective,
            carbon_mode=:none,
            allow_extrapolation=true,
        )
        @test length(res_jld.shell.times_s) == length(paths)
        @test issorted(res_jld.shell.times_s)
        @test isapprox(res_jld.shell.WR_cum[1], 0.0; atol=0.0)
        @test res_jld.shell.WR_cum[end] > res_jld.shell.WR_cum[1]
        @test res_jld.shell.XW_mean[end] > res_jld.shell.XW_mean[1]
        @test isapprox(
            res_jld.trajectory.d18O_carb[end],
            res_mem.trajectory.d18O_carb[end];
            rtol=1.0e-12,
        )
        @test isapprox(
            res_jld.trajectory.CapDelta17O_carb[end],
            res_mem.trajectory.CapDelta17O_carb[end];
            rtol=1.0e-12,
        )
        res_shell = analyze_snapshot_isotopes(
            states,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            tracking_mode=:shell,
            oxygen_mode=:advective,
            allow_extrapolation=true,
        )
        @test res_shell.shell.WR_cum[end] > res_shell.shell.WR_cum[1]
        @test isfinite(res_shell.trajectory.d18O_carb[end])

        # Discriminate :lagrangian vs :shell when markers cross shell boundary and test wr_drop_tol clamp
        st_drop = deepcopy(states)
        st_drop[end].markers.groups.water_rock.WR_flux_m .= 0.0
        @test_throws DomainError analyze_snapshot_isotopes(
            st_drop,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            tracking_mode=:shell,
            oxygen_mode=:advective,
            allow_extrapolation=true,
        )
        # Small drop within wr_drop_tol is clamped cleanly in both WR_cum and WR_flux_m
        st_tiny = deepcopy(states[1:2])
        st_tiny[2].markers.groups.water_rock.WR_flux_m .= max.(
            0.0, st_tiny[1].markers.groups.water_rock.WR_flux_m .- 1.0e-14
        )
        res_clamp = analyze_snapshot_isotopes(
            st_tiny,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            wr_drop_tol=1.0e-6,
            oxygen_mode=:advective,
            allow_extrapolation=true,
        )
        @test isapprox(res_clamp.shell.WR_cum[2], res_clamp.shell.WR_cum[1]; atol=1.0e-15)
        @test isapprox(
            res_clamp.shell.WR_flux_m[2], res_clamp.shell.WR_flux_m[1]; atol=1.0e-15
        )
        # XW_ref override and p_hyd_per_XW scaling
        res_phyd = analyze_snapshot_isotopes(
            states,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            p_hyd_per_XW=2.0,
            XW_ref=0.0,
            oxygen_mode=:closed_box,
            allow_extrapolation=true,
        )
        @test isapprox(
            res_phyd.shell.p_hyd[end], 2.0 * res_phyd.shell.XW_mean[end]; atol=1.0e-12
        )
        # Requesting CI carbon oxidation without gas carbon fails loudly; populated pools succeed
        @test_throws ArgumentError analyze_snapshot_isotopes(
            states,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            oxygen_mode=:advective,
            carbon_mode=:ci_rayleigh,
            allow_extrapolation=true,
        )
        st_gas = deepcopy(states)
        for (idx_s, st_i) in enumerate(st_gas)
            f_val = 0.2 * idx_s
            st_i.markers.groups.redox.nCO2_m .= f_val
            st_i.markers.groups.redox.nCO_m .= 1.0 - f_val
        end
        res_ci_gas = analyze_snapshot_isotopes(
            st_gas,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            path_length_m=10.0,
            oxygen_mode=:advective,
            carbon_mode=:ci_rayleigh,
            allow_extrapolation=true,
        )
        @test isapprox(res_ci_gas.shell.f_ox[1], 0.2; atol=1.0e-12)
        @test res_ci_gas.trajectory.d13C_carb_pooled[end] <
            res_ci_gas.trajectory.d13C_carb_pooled[1]

        # Missing :water_rock group throws ArgumentError in :advective mode
        cfg_nowr = override_config(
            cfg_snap,
            Dict{String,Any}(
                "output.track_water_rock_ratio" => false,
                "time.n_steps" => 1,
                "output.output_dir" => joinpath(tmpdir, "nowr"),
            ),
        )
        st_nowr = run_simulation(cfg_nowr)
        @test_throws ArgumentError analyze_snapshot_isotopes(
            [st_nowr],
            loaded[1][2],
            cfg_nowr;
            r_bin_frac=(0.0, 0.6),
            oxygen_mode=:advective,
            allow_extrapolation=true,
        )
        @test_throws DomainError analyze_snapshot_isotopes(
            reverse(states), loaded[1][2], loaded[1][3]; r_bin_frac=(0.0, 0.6)
        )
        @test_throws ArgumentError analyze_snapshot_isotopes(
            states, loaded[1][2], loaded[1][3]; tracking_mode=:invalid
        )
        @test_throws ArgumentError analyze_snapshot_isotopes(
            SimulationState[], loaded[1][2], loaded[1][3]
        )
        @test_throws ArgumentError analyze_snapshot_isotopes(String[])
        @test_throws DomainError analyze_snapshot_isotopes(
            states, loaded[1][2], loaded[1][3]; r_bin_frac=(0.9999, 1.0)
        )
        @test_throws DomainError analyze_snapshot_isotopes(
            states, loaded[1][2], loaded[1][3]; p_hyd_per_XW=-1.0
        )
        @test_throws DomainError analyze_snapshot_isotopes(
            states, loaded[1][2], loaded[1][3]; wr_drop_tol=-1.0
        )
        # Non-finite shell-mean XWsolidm on a later snapshot throws a clear DomainError in :closed_box
        st_nanxw = deepcopy(states[1:2])
        st_nanxw[2].markers.core.XWsolidm .= NaN
        @test_throws DomainError analyze_snapshot_isotopes(
            st_nanxw,
            loaded[1][2],
            loaded[1][3];
            r_bin_frac=(0.0, 0.6),
            oxygen_mode=:closed_box,
            allow_extrapolation=true,
        )
        @test_throws DomainError analyze_snapshot_isotopes(
            states, loaded[1][2], loaded[1][3]; XW_ref=NaN
        )
    end
end
