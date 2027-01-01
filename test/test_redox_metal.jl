using Test
using Erebus

@testset "Redox and Metal Segregation Tests" begin
    @testset "Solid Metal Fe(0) Invariant During Thermal Cycling" begin
        # Setup markers with solid metallic iron at sub-eutectic temperature
        tkm = [800.0]
        pfm = [1.0e7]
        Xfe_bulk = [0.20]
        Xfem = [0.0] # Sub-eutectic: molten metal volume fraction is zero
        rho_s = 3000.0
        rho_metal = 7000.0
        redox_cfg = RedoxConfig(; active=true, segregation_redox=true)
        redox_props = setup_marker_redox_properties(
            1, redox_cfg; initial_xfe_bulk=Xfe_bulk, rhosolid=rho_s, rho_metal=rho_metal
        )

        # Baseline: initialize marker redox state at 800 K
        update_marker_redox!(
            redox_props,
            tkm,
            pfm,
            redox_cfg;
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            rhosolid=rho_s,
            rho_metal=rho_metal,
        )

        w_fe_expected = metal_volume_to_mass_fraction(0.20, rho_metal, rho_s)
        n_fe0_expected = w_fe_expected / Erebus.M_Fe
        @test isapprox(redox_props.nFe0_m[1], n_fe0_expected; atol=1e-12)

        # Thermal cycling: heat above Fe-FeS eutectic (1300 K)
        tkm[1] = 1300.0
        Xfem[1] = 0.20 # Fully molten metal
        update_marker_redox!(
            redox_props,
            tkm,
            pfm,
            redox_cfg;
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            rhosolid=rho_s,
            rho_metal=rho_metal,
        )
        @test isapprox(redox_props.nFe0_m[1], n_fe0_expected; atol=1e-12)

        # Cool back below eutectic to 800 K: solid metal inventory must be preserved
        tkm[1] = 800.0
        Xfem[1] = 0.0 # Re-solidified metal
        update_marker_redox!(
            redox_props,
            tkm,
            pfm,
            redox_cfg;
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            rhosolid=rho_s,
            rho_metal=rho_metal,
        )
        @test isapprox(redox_props.nFe0_m[1], n_fe0_expected; atol=1e-12)

        # Metal segregation: bulk metal fraction drains from 0.20 to 0.05
        Xfe_bulk[1] = 0.05
        update_marker_redox!(
            redox_props,
            tkm,
            pfm,
            redox_cfg;
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            rhosolid=rho_s,
            rho_metal=rho_metal,
        )
        w_fe_drained = metal_volume_to_mass_fraction(0.05, rho_metal, rho_s)
        n_fe0_drained = w_fe_drained / Erebus.M_Fe
        @test isapprox(redox_props.nFe0_m[1], n_fe0_drained; atol=1e-12)
        @test redox_props.nFe0_m[1] < n_fe0_expected

        # Two-phase parcel conversion preserves silicate FeO at phi = 0.50
        w_fe_50 = metal_volume_to_mass_fraction(0.50, rho_metal, rho_s)
        @test isapprox(w_fe_50, 0.70; atol=1e-12)
        @test isapprox(1.0 - w_fe_50, 0.30; atol=1e-12)
    end

    @testset "IOM Smelted Iron Preservation and Density Scaling" begin
        # Setup marker at 1000 K where organic pyrolysis actively smelts iron oxide
        # 1000 K is above the 900 K methanation window, so CO/CO2 oxidize carbon
        # and reduce FeO to solid Fe(0) below eutectic (1213 K)
        tkm = [1000.0]
        dt = 1.0e6 * 365.25 * 86400.0
        phim = [0.10]
        X_refr_C = [0.03]
        X_refr_N = [0.001]
        X_refr_H = [0.002]
        refractory_cfg = RefractoryConfig(; active=true, kinetics_active=true)

        redox_cfg = RedoxConfig(; active=true, pyrolysis_redox=true, segregation_redox=true)
        Xfe_bulk = [0.05]
        Xfem = [0.0]
        rho_s = 3000.0
        rho_metal = 7000.0
        redox_props = setup_marker_redox_properties(
            1, redox_cfg; initial_xfe_bulk=Xfe_bulk, rhosolid=rho_s, rho_metal=rho_metal
        )

        # Initialise iron inventories before smelting
        # Fe3 = 0 so electrons reduce Fe2 to Fe0
        redox_props.nFe3_m[1] = 0.0
        redox_props.nFe2_m[1] = 2.0
        w_fe_init = metal_volume_to_mass_fraction(0.05, rho_metal, rho_s)
        redox_props.nFe0_m[1] = w_fe_init / Erebus.M_Fe

        Xfe_bulk_initial = Xfe_bulk[1]
        update_marker_pyrolysis!(
            tkm,
            dt,
            phim,
            X_refr_C,
            X_refr_N,
            X_refr_H,
            refractory_cfg;
            redox_props=redox_props,
            redox_cfg=redox_cfg,
            Xfem=Xfem,
            Xfe_bulk=Xfe_bulk,
            rhosolid=rho_s,
            rho_metal=rho_metal,
        )

        # Pyrolysis must produce smelted metallic iron and increase Xfe_bulk
        @test Xfe_bulk[1] > Xfe_bulk_initial
        @test isapprox(Xfem[1], 0.0; atol=1e-15)

        # Verify exact two-phase conversion
        dphi_fe = Xfe_bulk[1] - Xfe_bulk_initial
        smelted_fe0 = redox_props.nFe0_m[1]
        w_fe_initial = metal_volume_to_mass_fraction(Xfe_bulk_initial, rho_metal, rho_s)
        dw_fe = (smelted_fe0 - w_fe_initial / Erebus.M_Fe) * Erebus.M_Fe
        expected_phi_fe = metal_mass_to_volume_fraction(
            w_fe_initial + dw_fe, rho_metal, rho_s
        )
        expected_dphi_fe = expected_phi_fe - Xfe_bulk_initial
        @test isapprox(dphi_fe, expected_dphi_fe; rtol=1e-12)
        @test isapprox(Xfe_bulk[1], expected_phi_fe; rtol=1e-12)

        # Verify preservation across follow-up update_marker_redox! call
        update_marker_redox!(
            redox_props,
            tkm,
            [1.0e7],
            redox_cfg;
            Xfe_bulk=Xfe_bulk,
            Xfem=Xfem,
            rhosolid=rho_s,
            rho_metal=rho_metal,
        )
        @test isapprox(redox_props.nFe0_m[1], smelted_fe0; atol=1e-12)
    end

    @testset "Metal-Silicate Volatile Partitioning Mass Conservation" begin
        # Setup marker with coexisting metal and silicate melt
        m = 1
        T_val = 1600.0 # Above silicate solidus and metal liquidus
        P_val = 1.0e8  # 100 MPa
        ΔIW = -2.0
        F_fe = 0.50
        F_melt = 0.20
        rho_sil = 3000.0
        rho_met = 7000.0

        Xfe_bulk = [0.15]
        Xfem = [0.15 * F_fe]
        XH2Om = [1.5] # wt%
        XC = [500.0] # ppmw
        XN = [50.0]  # ppmw
        XS = [1000.0] # ppmw

        init_fe_C = 50.0
        init_fe_S = 200.0
        Xfe_H = [10.0]
        Xfe_C = [init_fe_C]
        Xfe_N = [5.0]
        Xfe_S = [init_fe_S]

        cfg = MetalPartitionConfig(; active=true, equilibration_rate=0.80)

        # Total initial volatile masses per unit volume
        phi_fe = Xfe_bulk[1]
        phi_sil = 1.0 - phi_fe
        m_sil = phi_sil * rho_sil
        m_met = phi_fe * rho_met

        M_tot_C_init = m_sil * XC[1] + m_met * Xfe_C[1]
        M_tot_N_init = m_sil * XN[1] + m_met * Xfe_N[1]
        M_tot_S_init = m_sil * XS[1] + m_met * Xfe_S[1]

        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            ΔIW,
            Xfe_bulk,
            Xfem,
            XH2Om,
            XC,
            XN,
            XS,
            Xfe_H,
            Xfe_C,
            Xfe_N,
            Xfe_S,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
        )

        # Strict mass conservation checks across phase exchange
        M_tot_C_final = m_sil * XC[1] + m_met * Xfe_C[1]
        M_tot_N_final = m_sil * XN[1] + m_met * Xfe_N[1]
        M_tot_S_final = m_sil * XS[1] + m_met * Xfe_S[1]

        @test isapprox(M_tot_C_final, M_tot_C_init; rtol=1e-12)
        @test isapprox(M_tot_N_final, M_tot_N_init; rtol=1e-12)
        @test isapprox(M_tot_S_final, M_tot_S_init; rtol=1e-12)

        # Siderophile volatile uptake in metal phase
        @test Xfe_C[1] > init_fe_C
        @test Xfe_S[1] > init_fe_S
    end

    @testset "Partial Melt Denominator Stability at Incipient Melting" begin
        # Incipient melting: F_melt = 1.0e-5 (near zero)
        m = 1
        T_val = 1450.0
        P_val = 2.0e8
        ΔIW = -1.5
        F_fe = 0.80
        F_melt = 1.0e-5
        rho_sil = 3000.0
        rho_met = 7000.0

        Xfe_bulk = [0.10]
        Xfem = [0.08]
        XH2O = [0.5]
        XC = [200.0]
        XN = [30.0]
        XS = [500.0]

        Xfe_H = [5.0]
        Xfe_C = [20.0]
        Xfe_N = [2.0]
        Xfe_S = [100.0]

        cfg = MetalPartitionConfig(; active=true, equilibration_rate=1.0)

        phi_fe = Xfe_bulk[1]
        phi_sil = 1.0 - phi_fe
        m_sil = phi_sil * rho_sil
        m_met = phi_fe * rho_met
        M_tot_C_init = m_sil * XC[1] + m_met * Xfe_C[1]

        # Verify no singularity or NaN occurs at incipient melt
        equilibrate_metal_silicate_volatiles!(
            m,
            F_fe,
            F_melt,
            T_val,
            P_val,
            ΔIW,
            Xfe_bulk,
            Xfem,
            XH2O,
            XC,
            XN,
            XS,
            Xfe_H,
            Xfe_C,
            Xfe_N,
            Xfe_S,
            cfg;
            rho_silicate=rho_sil,
            rho_metal=rho_met,
        )

        @test isfinite(XC[1])
        @test isfinite(Xfe_C[1])
        @test XC[1] <= M_tot_C_init / m_sil
        @test Xfe_C[1] <= M_tot_C_init / m_met
        M_tot_C_final = m_sil * XC[1] + m_met * Xfe_C[1]
        @test isapprox(M_tot_C_final, M_tot_C_init; rtol=1e-12)
    end

    @testset "Core Membership on Undifferentiated vs Differentiated Bodies" begin
        # 1. Undifferentiated cold body with uniform chondritic metal (Xfe_bulk = 0.05)
        # All markers are within rplanet, but none exceed phi_core_threshold (0.40)
        marknum = 100
        R_planet = 50000.0
        xc = 70000.0
        yc = 70000.0
        rho_metal = 7000.0

        xm = fill(xc, marknum)
        ym = range(yc - 0.8 * R_planet, yc + 0.8 * R_planet; length=marknum)
        tm = fill(1, marknum)
        Xfe_bulk_undiff = fill(0.05, marknum)
        Xfe_H_m = fill(10.0, marknum)
        Xfe_C_m = fill(100.0, marknum)
        Xfe_N_m = fill(20.0, marknum)
        Xfe_S_m = fill(5000.0, marknum)
        w3d_m = fill(2.0 * R_planet, marknum)

        budgets_undiff = compute_core_volatile_budgets(
            xm,
            collect(ym),
            tm,
            Xfe_bulk_undiff,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
            rho_metal=rho_metal,
            core_radius_fraction=0.50,
            phi_core_threshold=0.40,
            w3d_m=w3d_m,
            V_marker=1.0e6,
        )

        # Core metal mass must be identically 0.0 on undifferentiated body
        @test isapprox(budgets_undiff.M_core_metal, 0.0; atol=1e-12)
        @test isapprox(budgets_undiff.M_core_C, 0.0; atol=1e-12)
        expected_undiff_metal = marknum * 0.05 * rho_metal * (1.0e6 * 2.0 * R_planet)
        @test isapprox(budgets_undiff.M_total_metal, expected_undiff_metal; rtol=1e-12)

        # 2. Differentiated body with segregated core in central 20 markers
        Xfe_bulk_diff = copy(Xfe_bulk_undiff)
        core_indices = 41:60
        Xfe_bulk_diff[core_indices] .= 0.80

        budgets_diff = compute_core_volatile_budgets(
            xm,
            collect(ym),
            tm,
            Xfe_bulk_diff,
            Xfe_H_m,
            Xfe_C_m,
            Xfe_N_m,
            Xfe_S_m,
            marknum;
            xcenter=xc,
            ycenter=yc,
            rplanet=R_planet,
            rho_metal=rho_metal,
            core_radius_fraction=0.50,
            phi_core_threshold=0.40,
            w3d_m=w3d_m,
            V_marker=1.0e6,
        )

        # Segregated central markers must be included in core budgets
        expected_diff_core_metal =
            length(core_indices) * 0.80 * rho_metal * (1.0e6 * 2.0 * R_planet)
        @test isapprox(budgets_diff.M_core_metal, expected_diff_core_metal; rtol=1e-12)
        expected_diff_core_C = expected_diff_core_metal * (100.0 * 1.0e-6)
        @test isapprox(budgets_diff.M_core_C, expected_diff_core_C; rtol=1e-12)
        @test isapprox(budgets_diff.w_core_C_ppm, 100.0; atol=1e-10)
    end

    @testset "Buffer Oxygen Scaling with Specific Marker Masses" begin
        redox_cfg = RedoxConfig(; active=true)
        redox_props = setup_marker_redox_properties(2, redox_cfg)
        redox_props.nFe3_m[1] = 0.50 # mol/kg
        redox_props.nFe3_m[2] = 0.50 # mol/kg
        redox_props.nFe2_m[1] = 1.00 # mol/kg
        redox_props.nFe2_m[2] = 1.00 # mol/kg

        marker_indices = [1, 2]
        weights = [0.5, 0.5]
        marker_masses = [1.0e6, 2.0e6]
        dO = 100.0 # kg of oxygen to be extracted (reducing Fe3O4 to FeO)

        dn_O_total = dO / Erebus.M_O

        apply_buffer_oxygen!(
            redox_props, marker_indices, weights, dO; marker_masses=marker_masses
        )

        # Verify specific moles update matches (dn_O_total * w_k) / m_k
        dn_O_spec_1 = (dn_O_total * 0.5) / 1.0e6
        dn_O_spec_2 = (dn_O_total * 0.5) / 2.0e6

        @test isapprox(redox_props.nFe3_m[1], 0.50 - 2.0 * dn_O_spec_1; atol=1e-12)
        @test isapprox(redox_props.nFe3_m[2], 0.50 - 2.0 * dn_O_spec_2; atol=1e-12)
        @test isapprox(redox_props.nFe2_m[1], 1.00 + 2.0 * dn_O_spec_1; atol=1e-12)
        @test isapprox(redox_props.nFe2_m[2], 1.00 + 2.0 * dn_O_spec_2; atol=1e-12)

        # Default marker_masses === nothing fallback (m_mass = 1.0 kg)
        fe3_before = redox_props.nFe3_m[1]
        fe2_before = redox_props.nFe2_m[1]
        dn_O_fallback = (1.0e-4 / Erebus.M_O) * 0.5 / 1.0
        apply_buffer_oxygen!(
            redox_props, marker_indices, weights, 1.0e-4; marker_masses=nothing
        )
        @test isapprox(redox_props.nFe3_m[1], fe3_before - 2.0 * dn_O_fallback; atol=1e-12)
        @test isapprox(redox_props.nFe2_m[1], fe2_before + 2.0 * dn_O_fallback; atol=1e-12)

        # Insufficient Fe3O4 to supply oxygen demand (dO > 0)
        @test_throws DomainError apply_buffer_oxygen!(
            redox_props, marker_indices, weights, 1.0e10; marker_masses=marker_masses
        )

        # Insufficient FeO to absorb oxygen (dO < 0)
        @test_throws DomainError apply_buffer_oxygen!(
            redox_props, marker_indices, weights, -1.0e10; marker_masses=marker_masses
        )

        # Marker mass dimension validation
        @test_throws ArgumentError apply_buffer_oxygen!(
            redox_props, marker_indices, weights, dO; marker_masses=[1.0e6]
        )
        @test_throws DomainError apply_buffer_oxygen!(
            redox_props, marker_indices, weights, dO; marker_masses=[-1.0, 1.0e6]
        )
        @test_throws ArgumentError apply_buffer_oxygen!(
            redox_props, [1, 1], [0.5, 0.5], dO; marker_masses=[1.0e6, 1.0e6]
        )
    end

    @testset "High-Temperature Smelting and Molten Metal Allocation" begin
        # Smelting above Fe-FeS eutectic (1213 K) increments both Xfe_bulk and Xfem
        tkm = [1300.0]
        dt = 1.0e6 * 365.25 * 86400.0
        phim = [0.10]
        X_refr_C = [0.03]
        X_refr_N = [0.001]
        X_refr_H = [0.002]
        refractory_cfg = RefractoryConfig(; active=true, kinetics_active=true)
        redox_cfg = RedoxConfig(; active=true, pyrolysis_redox=true, segregation_redox=true)

        Xfe_bulk = [0.05]
        Xfem = [0.02]
        rho_s = 3000.0
        rho_metal = 7000.0
        redox_props = setup_marker_redox_properties(
            1, redox_cfg; initial_xfe_bulk=Xfe_bulk, rhosolid=rho_s, rho_metal=rho_metal
        )
        redox_props.nFe3_m[1] = 0.0
        redox_props.nFe2_m[1] = 2.0
        w_fe_init_ht = metal_volume_to_mass_fraction(0.05, rho_metal, rho_s)
        redox_props.nFe0_m[1] = w_fe_init_ht / Erebus.M_Fe

        Xfe_bulk_init = Xfe_bulk[1]
        Xfem_init = Xfem[1]

        # Case 1: tm and rhosolidm with valid phase index
        tm = [1]
        rhosolidm = [3000.0, 3200.0]
        update_marker_pyrolysis!(
            tkm,
            dt,
            phim,
            X_refr_C,
            X_refr_N,
            X_refr_H,
            refractory_cfg;
            redox_props=redox_props,
            redox_cfg=redox_cfg,
            Xfem=Xfem,
            Xfe_bulk=Xfe_bulk,
            rhosolid=rho_s,
            rho_metal=rho_metal,
            tm=tm,
            rhosolidm=rhosolidm,
        )

        F_fe = Erebus.compute_metal_melt_fraction(1300.0)
        dphi_fe = Xfe_bulk[1] - Xfe_bulk_init
        w_cur_1 = metal_volume_to_mass_fraction(Xfe_bulk_init, rho_metal, rhosolidm[1])
        dw_fe_1 = (redox_props.nFe0_m[1] - w_fe_init_ht / Erebus.M_Fe) * Erebus.M_Fe
        expected_phi_1 = metal_mass_to_volume_fraction(
            w_cur_1 + dw_fe_1, rho_metal, rhosolidm[1]
        )
        expected_dphi_1 = expected_phi_1 - Xfe_bulk_init
        @test isapprox(dphi_fe, expected_dphi_1; rtol=1e-12)
        @test isapprox(Xfem[1], Xfem_init + dphi_fe * F_fe; rtol=1e-12)

        # Case 2: tm with out-of-bounds phase index fallback to rhosolidm[1]
        X_refr_C[1] = 0.03
        redox_props.nFe2_m[1] = 2.0
        Xfe_bulk_c1 = Xfe_bulk[1]
        Xfem_c1 = Xfem[1]
        n_fe0_c1 = redox_props.nFe0_m[1]
        tm_oob = [99]
        update_marker_pyrolysis!(
            tkm,
            dt,
            phim,
            X_refr_C,
            X_refr_N,
            X_refr_H,
            refractory_cfg;
            redox_props=redox_props,
            redox_cfg=redox_cfg,
            Xfem=Xfem,
            Xfe_bulk=Xfe_bulk,
            rhosolid=rho_s,
            rho_metal=rho_metal,
            tm=tm_oob,
            rhosolidm=rhosolidm,
        )
        w_cur_2 = metal_volume_to_mass_fraction(Xfe_bulk_c1, rho_metal, rhosolidm[1])
        dw_fe_2 = (redox_props.nFe0_m[1] - n_fe0_c1) * Erebus.M_Fe
        expected_phi_2 = metal_mass_to_volume_fraction(
            w_cur_2 + dw_fe_2, rho_metal, rhosolidm[1]
        )
        dphi_fe_c2 = expected_phi_2 - Xfe_bulk_c1
        @test isapprox(Xfe_bulk[1], Xfe_bulk_c1 + dphi_fe_c2; rtol=1e-12)
        @test isapprox(Xfem[1], Xfem_c1 + dphi_fe_c2 * F_fe; rtol=1e-12)

        # Case 3: tm === nothing and rhosolidm !== nothing fallback
        X_refr_C[1] = 0.03
        redox_props.nFe2_m[1] = 2.0
        Xfe_bulk_c2 = Xfe_bulk[1]
        Xfem_c2 = Xfem[1]
        n_fe0_c2 = redox_props.nFe0_m[1]
        update_marker_pyrolysis!(
            tkm,
            dt,
            phim,
            X_refr_C,
            X_refr_N,
            X_refr_H,
            refractory_cfg;
            redox_props=redox_props,
            redox_cfg=redox_cfg,
            Xfem=Xfem,
            Xfe_bulk=Xfe_bulk,
            rhosolid=rho_s,
            rho_metal=rho_metal,
            tm=nothing,
            rhosolidm=rhosolidm,
        )
        w_cur_3 = metal_volume_to_mass_fraction(Xfe_bulk_c2, rho_metal, rhosolidm[1])
        dw_fe_3 = (redox_props.nFe0_m[1] - n_fe0_c2) * Erebus.M_Fe
        expected_phi_3 = metal_mass_to_volume_fraction(
            w_cur_3 + dw_fe_3, rho_metal, rhosolidm[1]
        )
        dphi_fe_c3 = expected_phi_3 - Xfe_bulk_c2
        @test isapprox(Xfe_bulk[1], Xfe_bulk_c2 + dphi_fe_c3; rtol=1e-12)
        @test isapprox(Xfem[1], Xfem_c2 + dphi_fe_c3 * F_fe; rtol=1e-12)

        # Case 4: Xfe_bulk === nothing and Xfem !== nothing
        X_refr_C[1] = 0.03
        redox_props.nFe2_m[1] = 2.0
        Xfem_c3 = [0.04]
        n_fe0_c3 = redox_props.nFe0_m[1]
        update_marker_pyrolysis!(
            tkm,
            dt,
            phim,
            X_refr_C,
            X_refr_N,
            X_refr_H,
            refractory_cfg;
            redox_props=redox_props,
            redox_cfg=redox_cfg,
            Xfem=Xfem_c3,
            Xfe_bulk=nothing,
            rhosolid=rho_s,
            rho_metal=rho_metal,
            tm=nothing,
            rhosolidm=rhosolidm,
        )
        w_cur_4 = metal_volume_to_mass_fraction(0.04, rho_metal, rhosolidm[1])
        dw_fe_4 = (redox_props.nFe0_m[1] - n_fe0_c3) * Erebus.M_Fe
        expected_phi_4 = metal_mass_to_volume_fraction(
            w_cur_4 + dw_fe_4, rho_metal, rhosolidm[1]
        )
        @test isapprox(Xfem_c3[1], expected_phi_4; rtol=1e-12)
        w_conv = metal_volume_to_mass_fraction(Xfem_c3[1], rho_metal, rhosolidm[1])
        @test isapprox(w_conv, w_cur_4 + dw_fe_4; rtol=1e-12)
    end
end

@testset "Metal formed above the packing limit" begin
    @testset "Exchange from $donor to ($p, $other)" for (donor, p, other) in (
        (0.67, 0.60, 0.60),
        (0.67, 0.60, 0.66),
        (0.67, 0.65, 0.65),
        (0.67, 0.68, 0.68),
        (0.80, 0.60, 0.60),
        (0.67, 0.80, 0.80),
    )
        co = GridCoordinates(GridConfig(; Nx=5, Ny=9, xsize=25000.0, ysize=45000.0))
        cfg = CoreFormationConfig(;
            percolation_active=true, settling_active=false, k_metal_ref=1.0e-9
        )
        # A third cell above the limit must retain its metal during exchange above it.
        bulk = [donor, p, other, 0.80]
        saturate = isapprox(donor, 0.80; atol=eps())
        initial = copy(bulk)
        result = apply_metal_segregation!(
            fill(2.5 * co.dx, 4),
            [3.5, 4.5, 4.5, 5.5] .* co.dy,
            ones(Int, 4),
            fill(1350.0, 4),
            fill(0.05, 4),
            bulk,
            copy(bulk),
            4,
            saturate ? 1.0e4 : 1.0e3,
            cfg;
            coords=co,
            xcenter=co.xsize / 2,
            ycenter=co.ysize,
            rplanet=1.0e6,
            gx=zeros(co.Ny1, co.Nx1),
            gy=fill(0.1, co.Ny1, co.Nx1),
            Fm=zeros(4),
            spherical_metric=false,
            sensible_heat_exchange=false,
            dissipation_heating=false,
        )
        @test result.raw_conservation_rel_error < 1.0e-10
        @test sum(bulk) ≈ sum(initial) rtol=1.0e-10
        @test bulk[4] ≈ initial[4] atol=1.0e-14
        if other > cfg.phi_pack
            @test bulk[3] ≈ initial[3] atol=1.0e-14
        else
            @test bulk[3] ≈ bulk[2] atol=1.0e-14
        end
        if p < cfg.phi_pack
            @test 0 < result.n_subcycles <= cfg.max_subcycles
            @test cfg.phi_pack < bulk[1] < initial[1]
            @test p < bulk[2] <= cfg.phi_pack
            if saturate
                @test bulk[2] ≈ cfg.phi_pack atol=1.0e-14
            end
            @test initial[1] - bulk[1] ≈ (bulk[2] - p) + (bulk[3] - other) atol=1.0e-14
        else
            @test iszero(result.n_subcycles)
            @test bulk ≈ initial atol=1.0e-14
        end
    end

    @testset "Isolated rock with volume fraction $p and limit $limit" for limit in
                                                                          (0.65, 1.0),
        p in (0.65, 0.80, prevfloat(1.0), 1.0, 1.01, -eps(), Inf, -Inf, NaN)

        cfg = CoreFormationConfig(; percolation_active=true, phi_pack=limit)
        co = GridCoordinates(GridConfig(; Nx=5, Ny=5))
        bulk = [p]
        args = (
            [co.xcenter],
            [co.ycenter],
            [1],
            [1350.0],
            [0.05],
            bulk,
            copy(bulk),
            1,
            1.0e5,
            cfg,
        )
        if 0 <= p < 1 || (isone(p) && isone(limit))
            r = apply_metal_segregation!(args...; coords=co)
            @test iszero(r.raw_conservation_rel_error)
        else
            @test_throws DomainError apply_metal_segregation!(args...; coords=co)
        end
        @test isequal(only(bulk), p)
    end

    @testset "Transport on both sides of melt exchange, carbon $carbon" for carbon in
                                                                            (0.0, 0.01)
        cfg = SimulationConfig(;
            grid=GridConfig(; Nx=11, Ny=11, xsize=20000.0, ysize=20000.0),
            geometry=GeometryConfig(;
                spherical_metric=true,
                spherical_flow=true,
                rplanet=7000.0,
                rcrust=7000.0,
                xcenter=10000.0,
                ycenter=10000.0,
            ),
            solver=SolverConfig(; randomize_composition=false, seed=42),
            reaction=ReactionConfig(; active=false),
            materials=MaterialConfig(; tkm0=fill(1000.0, 3), XWsolidm_init=zeros(3)),
            thermodynamics=ThermalConfig(; hr_al=true, hr_fe=false, phim0=0.05),
            coreformation=CoreFormationConfig(;
                percolation_active=true, settling_active=true, Xfe_bulk=0.20
            ),
            redox=RedoxConfig(; active=true, serpentinization_redox=false),
            refractory=RefractoryConfig(;
                active=true, kinetics_active=true, f_refr_C=carbon
            ),
            melting=MeltingConfig(; active=true),
        )
        mktempdir() do dir
            st, co, _, io, _ = Erebus.init_simulation(cfg; output_path=dir)
            io === nothing || close(io)
            st.dt = 1000.0 * 31557600.0
            a = st.markers
            g = a.groups.redox
            rock = findall(<(3), a.tm)
            cf = cfg.coreformation
            r = hypot.(a.xm[rock] .- co.xcenter, a.ym[rock] .- co.ycenter)
            weights = 2 .* max.(r, 0.5e-12 * min(co.dx, co.dy))
            @test !isempty(rock) && maximum(r) <= cfg.geometry.rplanet
            rho = cfg.materials.rhosolidm[a.tm[rock]]
            oxide() = g.nFe2_m[rock] .+ g.nFe3_m[rock]
            # Iron in metal and oxide [mol/kg of dry rock] on each marker
            function iron()
                metal = cf.rho_metal .* a.Xfe_bulk[rock]
                mass = metal .+ rho .* (1 .- a.Xfe_bulk[rock])
                return oxide() .+ metal ./ mass ./ 0.055845
            end
            Erebus.interpolate_markers_to_grid!(st, co, cfg)
            before, reduced = iron(), oxide()
            Erebus.update_pyrolysis!(st, co, cfg)
            @test all(isapprox.(iron(), before; rtol=1.0e-12))
            reduced .-= oxide()
            if iszero(carbon)
                @test all(isapprox.(reduced, 0.0; atol=1.0e-14))
            else
                # 0.82 mol of carbon as CO uses all Fe3+ (0.07 mol) and frees 0.78 mol of metal
                @test all(0.78 .< reduced .< 1.48)
            end
            a.tkm[rock] .= 1350.0
            a.Xfem[rock] .= a.Xfe_bulk[rock]
            for pass in 1:2
                if pass == 2
                    a.tkm[rock] .= 1800.0
                    before = iron()
                    Erebus.interpolate_markers_to_grid!(st, co, cfg)
                    @test all(isapprox.(iron(), before; rtol=1.0e-10))
                    if iszero(carbon)
                        @test maximum(a.Xfe_bulk[rock]) ≈ cf.phi_pack atol=1.0e-12
                    else
                        @test maximum(a.Xfe_bulk[rock]) ≈ 0.65108 atol=1.0e-5
                    end
                end
                initial_p = copy(a.Xfe_bulk[rock])
                metal = sum(weights .* initial_p)
                fe2, fe3 = copy(g.nFe2_m[rock]), copy(g.nFe3_m[rock])
                result = apply_metal_segregation!(
                    a.xm,
                    a.ym,
                    a.tm,
                    a.tkm,
                    a.phim,
                    a.Xfe_bulk,
                    a.Xfem,
                    length(a.tm),
                    5.0e9,
                    cf;
                    coords=co,
                    xcenter=co.xcenter,
                    ycenter=co.ycenter,
                    rplanet=cfg.geometry.rplanet,
                    Fm=a.Fm,
                )
                @test result.raw_conservation_rel_error < 1.0e-10
                @test sum(weights .* a.Xfe_bulk[rock]) ≈ metal rtol=1.0e-10
                @test isequal(g.nFe2_m[rock], fe2) && isequal(g.nFe3_m[rock], fe3)
                # The flow conserves total iron for uniform oxidised iron per kg of rock.
                oxidised = fe2 .+ fe3
                @test all(isapprox.(oxidised, first(oxidised); atol=1e-12))
                amounts = map((initial_p, a.Xfe_bulk[rock])) do p
                    metal_mass = cf.rho_metal .* p
                    mass = metal_mass .+ cfg.materials.rhosolidm[a.tm[rock]] .* (1 .- p)
                    sum(weights .* (metal_mass ./ 0.055845 .+ mass .* oxidised))
                end
                @test amounts[2] ≈ amounts[1] rtol=1e-10
                @test 0 < result.n_subcycles <= cf.max_subcycles
                @test count(.!isequal.(a.Xfe_bulk[rock], initial_p)) > 100
                if pass == 1 || iszero(carbon)
                    @test maximum(a.Xfe_bulk[rock]) ≈ cf.phi_pack atol=1e-12
                else
                    @test maximum(a.Xfe_bulk[rock]) ≈ 0.65108 atol=1.0e-5
                end
            end
        end
    end
end

@testset "Drops sink from rock at $donor into the cell below" for donor in (0.67, 0.80)
    co = GridCoordinates(GridConfig(; Nx=5, Ny=9, xsize=25000.0, ysize=45000.0))
    cfg = CoreFormationConfig(; percolation_active=true, settling_active=true)
    melt = 0.6
    @test melt > cfg.F_perc_end > cfg.F_settle_start
    receivers = (0.0, 0.60, 0.65, 0.68, 0.80)
    gains = map(receivers) do p
        bulk = [donor, p]
        result = apply_metal_segregation!(
            fill(2.5 * co.dx, 2),
            [3.5, 4.5] .* co.dy,
            ones(Int, 2),
            fill(1650.0, 2),
            fill(0.05, 2),
            bulk,
            copy(bulk),
            2,
            1.0e5,
            cfg;
            coords=co,
            xcenter=co.xsize / 2,
            ycenter=co.ysize,
            rplanet=1.0e6,
            gx=zeros(co.Ny1, co.Nx1),
            gy=fill(0.1, co.Ny1, co.Nx1),
            Fm=fill(melt, 2),
            spherical_metric=false,
            sensible_heat_exchange=false,
            dissipation_heating=false,
        )
        @test result.raw_conservation_rel_error < 1.0e-10
        @test donor - bulk[1] ≈ bulk[2] - p atol = 1.0e-14
        return bulk[2] - p
    end
    # A full or overfull cell takes nothing
    @test all(isapprox.(gains[3:end], 0.0; atol=1.0e-14))
    # Richardson-Zaki: an empty cell takes the largest flux, a crowded one its own flux
    flux(p) = p * (1 - p / 0.65)^4.5
    @test 1.0e-5 < gains[1] < 1.0e-1
    @test gains[1] / gains[2] ≈ flux(0.65 / 5.5) / flux(0.60) rtol = 1.0e-3
end

@testset "Weighted correction with an overfull marker, residual $residual" for residual in (
    -0.003, 0.003, -0.02
)
    # An imposed deficit after drainage must bypass the donor while it remains packed.
    cfg = CoreFormationConfig(; percolation_active=true)
    weights = [2.0, 1.0]
    bulk = [0.68, 0.30]
    initial = sum(weights .* bulk)
    cells = [1.36 0.30]
    raw = Erebus._redistribute_metal_markers!(
        bulk,
        copy(bulk),
        [0.5, 1.5],
        [0.5, 0.5],
        [1, 1],
        2,
        cells .+ (residual < -0.01 ? [residual 0.0] : [0.0 residual]),
        cells,
        zeros(1, 2),
        [0.0 0.35],
        [2.0 1.0],
        cfg;
        Xfe_H_m=nothing,
        Xfe_C_m=nothing,
        Xfe_N_m=nothing,
        Xfe_S_m=nothing,
        m_fe_H=zeros(0, 0),
        m_fe_C=zeros(0, 0),
        m_fe_N=zeros(0, 0),
        m_fe_S=zeros(0, 0),
        track_volatiles=false,
        xcenter=1.0,
        ycenter=0.5,
        rplanet=2.0,
        dx_val=1.0,
        dy_val=1.0,
        Nx_val=2,
        Ny_val=1,
        dr_min=1.0,
        spherical_metric=true,
        w3d_m=weights,
    )
    @test raw ≈ abs(residual) / initial rtol=1.0e-12
    @test sum(weights .* bulk) ≈ initial rtol=1.0e-12
    # A small excess can draw from both markers. Only the second has space for a gain.
    @test 0.68 - abs(residual) / 2 - 1e-14 <= bulk[1] <= 0.68
    if residual < -0.01
        @test bulk[1] ≈ 0.67 atol=1e-14
        @test bulk[2] ≈ 0.32 atol=1e-14
    elseif residual < 0
        @test bulk[1] ≈ 0.68 atol=1.0e-14
    end
end

@testset "Iron per unit dry mass at initial metal fraction $p" for p in (0.0, 0.10, 0.20)
    cfg = SimulationConfig(;
        output=OutputConfig(; savematstep=1, mode=:both),
        grid=GridConfig(; Nx=17, Ny=17),
        geometry=GeometryConfig(; rplanet=50000.0, rcrust=35000.0),
        materials=MaterialConfig(; rhosolidm=[3300.0, 2900.0, 2.0]),
        coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=p),
        redox=RedoxConfig(;
            active=true, serpentinization_redox=false, initial_x_ferric=0.08
        ),
    )
    mktempdir() do dir
        st, co, _, io, _ = Erebus.init_simulation(cfg; output_path=dir)
        io === nothing || close(io)
        a = st.markers
        g = a.groups.redox
        rock = findall(<(3), a.tm)
        saved, _, _ = Erebus.load_simulation_state(joinpath(dir, "output_00000.jld2"))
        recovered = saved.markers.groups.redox
        @test isequal(recovered.nFe0_m[rock], g.nFe0_m[rock])
        @test isequal(recovered.nFe2_m[rock], g.nFe2_m[rock])
        @test isequal(recovered.nFe3_m[rock], g.nFe3_m[rock])
        @test isequal(recovered.deltaIW_m[rock], g.deltaIW_m[rock])
        @test sort(unique(a.tm[rock])) == [1, 2]
        @test all(isapprox.(a.Xfe_bulk[rock], p; atol=1.0e-15))
        # Count iron in one cubic metre of dry rock.
        metal = p * cfg.coreformation.rho_metal
        silicate = (1 - p) .* cfg.materials.rhosolidm[a.tm[rock]]
        mass = silicate .+ metal
        if p > 0
            silicate_fe = 0.15 .* silicate ./ 0.071844
            buffer = 2 .* log10.(silicate_fe ./ (metal / 0.055845 .+ silicate_fe))
            @test all(isapprox.(g.deltaIW_m[rock], buffer; atol=1e-12))
        end
        oxidised = g.nFe2_m[rock] .+ g.nFe3_m[rock]
        @test all(isapprox.(mass .* g.nFe0_m[rock] .* 0.055845, metal; rtol=1.0e-12))
        @test all(isapprox.(mass .* oxidised .* 0.071844, 0.15 .* silicate; rtol=1.0e-12))
        @test all(isapprox.(g.nFe3_m[rock] ./ oxidised, 0.08; rtol=1.0e-12))
        # Markers that are defined without a simulation start with the same iron
        for options in (
            (;), (; rhosolidm_val=[4000.0, 3500.0, 3.0]), (; rhosolidm_val=(4100, 3600, 4))
        )
            fill!(a.tm, 0)
            fill!(a.Xfe_bulk, 0.50)
            foreach(n -> fill!(n, NaN), (a.rhototalm, g.nFe0_m, g.nFe2_m, g.nFe3_m))
            densities = collect(get(options, :rhosolidm_val, cfg.materials.rhosolidm))
            Erebus.define_markers!(
                a;
                options...,
                cfg=cfg,
                coords=co,
                rplanet_val=cfg.geometry.rplanet,
                rcrust_val=cfg.geometry.rcrust,
                Xfe_bulk_val=p,
            )
            air = findall(==(3), a.tm)
            @test !isempty(air)
            @test all(isapprox.(a.rhototalm[air], densities[3]; rtol=1.0e-14))
            rock = findall(<(3), a.tm)
            silicate = (1 - p) .* densities[a.tm[rock]]
            mass = silicate .+ metal
            oxidised = g.nFe2_m[rock] .+ g.nFe3_m[rock]
            @test !isempty(rock)
            iron = oxidised .* mass
            @test all(isapprox.(mass .* g.nFe0_m[rock] .* 0.055845, metal; rtol=1.0e-12))
            @test all(isapprox.(g.nFe3_m[rock] ./ oxidised, 0.08; rtol=1.0e-12))
            @test all(isapprox.(a.Xfe_bulk[rock], p; atol=1.0e-15))
            @test all(isapprox.(iron .* 0.071844, 0.15 .* silicate; rtol=1.0e-12))
        end
    end
end

@testset "Carbon reduction conserves iron above the packing limit" begin
    rm, rs = 5450.0, 3300.0
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    refractory = RefractoryConfig(; active=true, kinetics_active=true)
    @testset "Initial metal $p at $T K, bulk array $with_bulk" for (
        p, T, with_bulk, molten
    ) in (
        (0.20, 1000.0, true, 0.0),
        (0.64, 1000.0, true, 0.0),
        (0.65, 1000.0, true, 0.0),
        (0.65, 1238.0, true, 0.5),
        (0.64, 1800.0, true, 1.0),
        (0.64, 1800.0, false, 1.0),
        (0.65, 1800.0, true, 1.0),
        (0.65, 1800.0, false, 1.0),
    )
        g = setup_marker_redox_properties(
            1, redox; initial_xfe_bulk=[p], rhosolid=rs, rho_metal=rm
        )
        bulk = with_bulk ? [p] : nothing
        # At 1238 K the metal is halfway through the 1213 to 1263 K melt interval.
        liquid = [molten * p]
        carbon = [0.01]
        initial_silicate = g.nFe2_m[1] + g.nFe3_m[1]
        total = g.nFe0_m[1] + initial_silicate
        update_marker_pyrolysis!(
            [T],
            1000.0 * 31557600.0,
            [0.05],
            carbon,
            [0.0],
            [0.0],
            refractory;
            redox_props=g,
            redox_cfg=redox,
            Xfe_bulk=bulk,
            Xfem=liquid,
            rhosolid=rs,
            rho_metal=rm,
        )
        @test only(carbon) < 0.01
        @test g.nFe2_m[1] + g.nFe3_m[1] < initial_silicate
        q = only(with_bulk ? bulk : liquid)
        @test p < q < 1
        if p > 0.60
            @test 0.65 < q < 1.0
        end
        @test only(liquid) ≈ molten * q atol=1.0e-14
        for pass in 1:2
            if pass == 2
                update_marker_redox!(
                    g,
                    [T],
                    [1.0e7],
                    redox;
                    Xfe_bulk=bulk,
                    Xfem=liquid,
                    rhosolid=rs,
                    rho_metal=rm,
                    Fm=[0.0],
                )
            end
            current = only(with_bulk ? bulk : liquid)
            @test current ≈ q atol=1e-14
            metal = rm * current / (rm * current + rs * (1 - current)) / 0.055845
            @test only(g.nFe0_m) ≈ metal rtol=1.0e-12
            @test metal + only(g.nFe2_m) + only(g.nFe3_m) ≈ total rtol=1.0e-12
        end
    end
end

@testset "Oxygen over the breakdown of organic matter at $T K, $hydrogen hydrogen" for T in
                                                                                       (
        700.0, 850.0, 1000.0
    ),
    hydrogen in (0.0, 0.0007, 0.05)

    rm, rs = 5450.0, 3300.0
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    refractory = RefractoryConfig(; active=true, kinetics_active=true)
    bulk = [0.20]
    g = setup_marker_redox_properties(
        1, redox; initial_xfe_bulk=bulk, rhosolid=rs, rho_metal=rm
    )
    # Neutral carbon and hydrogen carry no oxygen, so the rock and the gas share all of it.
    oxygen() = g.nFe2_m[1] + 1.5 * g.nFe3_m[1] + g.nCO_m[1] + 2 * g.nCO2_m[1]
    iron() = g.nFe0_m[1] + g.nFe2_m[1] + g.nFe3_m[1]
    o, fe, fe0 = oxygen(), iron(), g.nFe0_m[1]
    gas = update_marker_pyrolysis!(
        [T],
        1000.0 * 31557600.0,
        [0.05],
        [0.01],
        [0.0],
        [hydrogen],
        refractory;
        redox_props=g,
        redox_cfg=redox,
        Xfe_bulk=bulk,
        Xfem=[0.0],
        rhosolid=rs,
        rho_metal=rm,
    )
    @test oxygen() ≈ o rtol = 1.0e-12
    @test iron() ≈ fe rtol = 1.0e-12
    @test g.nFe0_m[1] >= fe0
    @test bulk[1] >= 0.20 - 1.0e-14
    w = metal_volume_to_mass_fraction(bulk[1], rm, rs)
    @test g.nFe0_m[1] * Erebus.M_Fe ≈ w rtol = 1.0e-12
    # Methane needs hydrogen and T < 900 K. Its hydrogen leaves the H2 of the gas.
    if T < 900 && hydrogen > 0
        @test 1.0e-6 < g.nCH4_m[1] < 0.01 / Erebus.M_C
    else
        @test g.nCH4_m[1] ≈ 0.0 atol = 1.0e-15
    end
    @test gas.total_dH2_gas + 4 * g.nCH4_m[1] * Erebus.M_H ≈ gas.total_dH_gas atol = 1.0e-14
end

@testset "Methane forms from organic hydrogen in rock without oxidised iron" begin
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=[0.20])
    g.nFe2_m[1] = g.nFe3_m[1] = 0.0
    bulk = [0.20]
    iron = g.nFe0_m[1]
    update_marker_pyrolysis!(
        [700.0],
        1000.0 * 31557600.0,
        [0.05],
        [0.01],
        [0.0],
        [0.05],
        RefractoryConfig(; active=true, kinetics_active=true);
        redox_props=g,
        redox_cfg=redox,
        Xfe_bulk=bulk,
    )
    @test 1.0e-3 < g.nCH4_m[1] < 0.01 / Erebus.M_C
    @test g.nCO_m[1] + g.nCO2_m[1] ≈ 0.0 atol = 1.0e-14
    @test g.nFe0_m[1] ≈ iron rtol = 1.0e-14
    @test bulk[1] ≈ 0.20 atol = 1.0e-14
    # The carbon that finds no oxygen stays as graphite.
    carbon = g.nC_graphite_m[1] + g.nCH4_m[1]
    @test carbon * Erebus.M_C ≈ 0.01 rtol = 1.0e-12
    @test g.nC_graphite_m[1] > 0.6 * carbon
end

@testset "Carbon takes only the oxygen that the iron holds, $T K" for (T, organic_c, h) in (
    (1000.0, 0.01, 0.0), (850.0, 0.02, 0.0005)
)
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=[0.20])
    g.nFe2_m[1], g.nFe3_m[1] = 0.10, 0.02
    iron = g.nFe0_m[1]
    rest = [organic_c]
    update_marker_pyrolysis!(
        [T],
        1000.0 * 31557600.0,
        [0.05],
        rest,
        [0.0],
        [h],
        RefractoryConfig(; active=true, kinetics_active=true);
        redox_props=g,
        redox_cfg=redox,
        Xfe_bulk=[0.20],
    )
    # FeO holds 1 oxygen per iron and FeO1.5 holds 1.5
    @test g.nCO_m[1] + 2 * g.nCO2_m[1] ≈ 0.10 + 1.5 * 0.02 rtol = 1.0e-10
    @test g.nFe2_m[1] + g.nFe3_m[1] ≈ 0.0 atol = 1.0e-12
    @test g.nFe0_m[1] ≈ iron + 0.12 rtol = 1.0e-12
    # At 850 K methane takes all organic hydrogen, also when the oxygen is used up
    @test g.nCH4_m[1] ≈ h / Erebus.M_H / 4 atol = 1.0e-4
    carbon = g.nC_graphite_m[1] + g.nCO_m[1] + g.nCO2_m[1] + g.nCH4_m[1]
    @test carbon * Erebus.M_C + rest[1] ≈ organic_c rtol = 1.0e-12
end

@testset "Metal volume fraction after a change of the metallic iron" begin
    after(p, dn) = Erebus.metal_fraction_after_reaction(p, dn, 5450.0, 3300.0)
    # 1 m^3 of rock with 1090 kg of metal and 2640 kg of silicate, 5 % of the mass reacts
    metal, silicate = 1090.0 + 186.5, 2640.0 - 186.5
    volumes = (metal / 5450.0, silicate / 3300.0)
    @test after(0.20, 0.05 / 0.055845) ≈ volumes[1] / sum(volumes) rtol = 1.0e-12
    @test after(after(0.20, 0.3), -0.3) ≈ 0.20 rtol = 1.0e-12
    @test after(1.0, 0.0) ≈ 1.0 rtol = 1.0e-15
    # A metal mass fraction of 1 leaves no silicate
    @test_throws DomainError after(0.0, 1 / Erebus.M_Fe)
    @test_throws DomainError after(0.20, -Inf)
    @test_throws DomainError after(0.05, -2.0)
    @test_throws DomainError after(0.0, -1.0)
    @test after(prevfloat(1.0), -1.0e-18) ≈ prevfloat(1.0) atol = eps()
    available = (1090.0 / 3730.0) / Erebus.M_Fe
    @test iszero(after(0.20, -available))
    # At 15% metal, conversion from moles back to mass leaves a positive rounding error.
    inventory = (817.5 / (817.5 + 2805.0)) / Erebus.M_Fe
    @test iszero(after(0.15, -inventory))
    @test 0.0 < after(0.15, -0.99 * inventory) < 0.15
    @test_throws DomainError after(-0.1, 0.1)
    @test_throws DomainError after(1.1, -0.1)
    # Each phase occupies 1 m^3. At the density floor the masses are 100 and 200 kg.
    # A transfer of 30 kg changes the volumes by 0.30 and 0.15 m^3.
    dn = 0.10 / 0.055845
    for rho in (50.0, 100.0)
        @test Erebus.metal_fraction_after_reaction(0.5, dn, rho, 200.0) ≈ 1.30 / 2.15 rtol =
            1.0e-12
        @test Erebus.metal_fraction_after_reaction(0.5, -dn, rho, 200.0) ≈ 0.70 / 1.85 rtol =
            1.0e-12
        @test Erebus.metal_fraction_after_reaction(0.5, dn, 200.0, rho) ≈ 1.15 / 1.85 rtol =
            1.0e-12
        @test Erebus.metal_fraction_after_reaction(0.5, -dn, 200.0, rho) ≈ 0.85 / 2.15 rtol =
            1.0e-12
    end
    invalid = (0.0, -0.0, -5450.0, NaN, Inf, -Inf, big"1e400", big"1e-400")
    for rho in invalid, dn in (-0.1, 0.0, 0.1)
        metal_error = DomainError(rho, "Metal density must be finite and positive")
        rock_error = DomainError(rho, "Silicate density must be finite and positive")
        @test_throws metal_error Erebus.metal_fraction_after_reaction(0.20, dn, rho, 3300.0)
        @test_throws rock_error Erebus.metal_fraction_after_reaction(0.20, dn, 5450.0, rho)
    end
end

@testset "A complete metal loss tolerates rounding only" begin
    rm, rs = 5450.0, 3300.0
    after(p, dn) = Erebus.metal_fraction_after_reaction(p, dn, rm, rs)
    moles(p) = metal_volume_to_mass_fraction(p, rm, rs) / Erebus.M_Fe
    stops(f) =
        try
            f()
            false
        catch e
            e isa DomainError || rethrow()
            true
        end
    # Metal forms and is then used up. The moles kept on the marker carry their own rounding.
    cycles = [(p, dn) for p in (0.0, 0.01, 0.20, 0.65), dn in 0.001:0.001:1.0]
    left(p, dn) = after(after(p, dn), -(moles(p) + dn))
    lost = filter(c -> !stops(() -> left(c...)), cycles)
    @test length(lost) == length(cycles)
    # Moles that were rounded down leave at most a trace of metal
    @test maximum(c -> left(c...), lost) < 8 * eps()
    # 16 rounded operations on a mass fraction of at most 1 allow 8 eps of excess mass
    for p in (0.0, 0.01, 0.20, 0.65)
        limit = moles(p) + 8 * eps() / 0.055845
        @test iszero(after(p, -prevfloat(limit)))
        @test_throws DomainError after(p, -nextfloat(limit))
    end
end

@testset "Metal never falls when it forms and never grows when it is lost" begin
    after(p, dn) = Erebus.metal_fraction_after_reaction(p, dn, 7000.0, 3000.0)
    shares, amounts = range(0.001, 0.999; length=999), (1.0e-18, 1.0e-16, 1.0e-14, 1.0e-3)
    @test count(after(p, dn) < p for p in shares, dn in amounts) == 0
    @test count(after(p, -dn) > p for p in shares, dn in amounts) == 0
    # A change that the fraction can resolve still counts
    @test after(0.20, 1.0e-3) > 0.20 > after(0.20, -1.0e-3)
end

@testset "A loss too small to resolve leaves pure metal unchanged" begin
    after(p, dn) = Erebus.metal_fraction_after_reaction(p, dn, 5450.0, 3300.0)
    @test after(1.0, -1.0e-18) ≈ 1.0 atol = 0.0
    @test after(1.0, -1.0e-3) < 1.0
    # Metal that forms where no silicate is left still stops the run
    @test_throws DomainError after(1.0, 1.0e-18)
    @test_throws DomainError after(1.0, 1.0e-3)
end

@testset "Melt uses up a metal fraction of $p within $k steps, coupling $sync" for (
        p, x, k
    ) in (
        (0.002, 0.2, 10), (0.01, 0.1, 100), (0.02, 0.5, 100)
    ),
    sync in (true, false)
    # Without coupling the marker keeps its moles and its metal volume apart
    redox = RedoxConfig(; active=true, segregation_redox=sync)
    metal = [p]
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=metal)
    iron = g.nFe0_m[1] + g.nFe2_m[1] + g.nFe3_m[1]
    stopped = false
    for i in 1:k
        try
            update_marker_redox!(
                g,
                [1500.0 + 300.0 * i / k],
                [1.0e7],
                redox;
                Xfe_bulk=metal,
                Fm=[i / k],
                XWsolidm=[x],
            )
        catch e
            e isa DomainError || rethrow()
            stopped = true
            break
        end
    end
    @test !stopped
    @test metal[1] ≈ 0.0 atol = 1.0e-15
    @test g.nFe0_m[1] + g.nFe2_m[1] + g.nFe3_m[1] ≈ iron rtol = 1.0e-12
end

@testset "Metallic iron follows the metal volume after inflow, CO $co" for co in (0.0, 0.01)
    rm, rs = 5450.0, 3300.0
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    g = setup_marker_redox_properties(
        1, redox; initial_xfe_bulk=[0.20], rhosolid=rs, rho_metal=rm
    )
    g.nCO_m[1] = co
    oxidised = g.nFe2_m[1] + g.nFe3_m[1]
    for p in (0.65, 0.05)
        update_marker_redox!(
            g, [1350.0], [1.0e7], redox; Xfe_bulk=[p], rhosolid=rs, rho_metal=rm
        )
        metal = rm * p / (rm * p + rs * (1 - p)) / 0.055845
        @test g.nFe0_m[1] ≈ metal rtol = 1.0e-12
        @test g.nFe2_m[1] + g.nFe3_m[1] ≈ oxidised rtol = 1.0e-14
        @test g.deltaIW_m[1] ≈ 2 * log10(oxidised / (metal + oxidised)) atol = 1.0e-12
    end
end

@testset "Melt exchange with only the $name array conserves iron" for name in
                                                                      (:Xfe_bulk, :Xfem)
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    metal = [0.20]
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=metal)
    g.nFe2_m[1] += g.nFe3_m[1]
    g.nFe3_m[1] = 0.0
    iron() = g.nFe0_m[1] + g.nFe2_m[1] + g.nFe3_m[1]
    total = iron()
    for melt in (1.0, 0.0)
        update_marker_redox!(g, [1800.0], [1.0e7], redox; name => metal, Fm=[melt])
        w = metal_volume_to_mass_fraction(metal[1], 7000.0, 3000.0)
        @test g.nFe0_m[1] * Erebus.M_Fe ≈ w rtol = 1.0e-12
        @test iron() ≈ total rtol = 1.0e-12
    end
    @test 0.20 < metal[1] < 0.21
end

@testset "A reaction stops before it uses up the silicate, $reaction" for reaction in
                                                                          (:carbon, :melt)
    # The oxidised iron of 0.03 kg/kg exceeds the mass of the silicate that holds it.
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    start = 0.99999
    bulk, carbon = [start], [0.01]
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=bulk)
    g.nFe2_m[1], g.nFe3_m[1] = 0.6, 0.0
    react!() =
        if reaction === :carbon
            update_marker_pyrolysis!(
                [1000.0],
                1000.0 * 31557600.0,
                [0.05],
                carbon,
                [0.0],
                [0.0],
                RefractoryConfig(; active=true, kinetics_active=true);
                redox_props=g,
                redox_cfg=redox,
                Xfe_bulk=bulk,
            )
        else
            update_marker_redox!(g, [1800.0], [1.0e7], redox; Xfe_bulk=bulk, Fm=[1.0])
        end
    before = map(copy, (g.nFe0_m, g.nFe2_m, g.nFe3_m))
    @test_throws DomainError react!()
    @test all(isequal.((g.nFe0_m, g.nFe2_m, g.nFe3_m), before))
    @test bulk[1] ≈ start atol = 1.0e-15
    @test carbon[1] ≈ 0.01 atol = 1.0e-15
    # Pure metal without oxidised iron has nothing to react and stays legal.
    bulk[1] = 1.0
    g.nFe0_m[1], g.nFe2_m[1], g.nFe3_m[1] = 1 / 0.055845, 0.0, 0.0
    react!()
    @test bulk[1] ≈ 1.0 atol = 1.0e-15
    @test g.nFe0_m[1] * 0.055845 ≈ 1.0 rtol = 1.0e-12
end

@testset "New markers without metal contain iron in the silicate" begin
    redox = RedoxConfig(; active=true, initial_x_ferric=0.08)
    cfg = SimulationConfig(; redox=redox, grid=GridConfig(; Nx=5, Ny=5))
    co = GridCoordinates(cfg.grid)
    a = init_marker_arrays(co.Nxm * co.Nym, cfg, co)
    g = a.groups.redox
    oxidised = g.nFe2_m .+ g.nFe3_m
    @test all(isapprox.(oxidised .* 0.071844, 0.15; rtol=1e-12))
    @test all(isapprox.(g.nFe3_m ./ oxidised, 0.08; rtol=1e-12))
end

@testset "Molten metal cannot exceed the metal left after oxidation" begin
    redox = RedoxConfig(; active=true, serpentinization_redox=false)
    bulk = [0.20]
    liquid = copy(bulk)
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=bulk)
    g.nFe3_m[1] = 1.0
    total = g.nFe0_m[1] + g.nFe2_m[1] + g.nFe3_m[1]
    update_marker_redox!(g, [1800.0], [1.0e7], redox; Xfe_bulk=bulk, Xfem=liquid, Fm=[1.0])
    @test 0 < bulk[1] < 0.20
    @test liquid[1] ≈ bulk[1] rtol = 1e-12
    @test g.nFe0_m[1] + g.nFe2_m[1] + g.nFe3_m[1] ≈ total rtol = 1e-12
end

@testset "Drained rock keeps a buffer of absent metal without coupling" begin
    # 20 % metal by volume in rock with 15 % FeO by mass, before all metal drains away
    w = 0.20 * 7000.0 / (0.20 * 7000.0 + 0.80 * 3000.0)
    metal, oxidised = w / 0.055845, (1 - w) * 0.15 / 0.071844
    offset(sync) = begin
        redox = RedoxConfig(; active=true, segregation_redox=sync)
        g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=[0.20])
        update_marker_redox!(g, [1000.0], [1.0e7], redox; Xfe_bulk=[0.0])
        (only(g.nFe0_m), only(g.deltaIW_m))
    end
    @test offset(false)[1] ≈ metal rtol = 1.0e-12
    @test offset(false)[2] ≈ 2 * log10(oxidised / (metal + oxidised)) atol = 1.0e-12
    @test -1.6 < offset(false)[2] < -1.5
    @test iszero(offset(true)[1])
    @test offset(true)[2] ≈ 0.0 atol = 1.0e-12
end

@testset "Iron after drainage without redox coupling" begin
    redox = RedoxConfig(;
        active=true, segregation_redox=false, serpentinization_redox=false
    )
    g = setup_marker_redox_properties(1, redox; initial_xfe_bulk=[0.20])
    g.nFe3_m[1] = 1.0
    before = (only(g.nFe0_m), only(g.nFe2_m), only(g.nFe3_m))
    bulk = [0.0]
    update_marker_redox!(g, [1000.0], [1.0e7], redox; Xfe_bulk=bulk)
    @test only(g.nFe0_m) ≈ before[1] rtol = 1.0e-12
    @test_throws DomainError update_marker_redox!(
        g, [1800.0], [1.0e7], redox; Xfe_bulk=bulk, Fm=[1.0]
    )
    @test iszero(only(bulk))
    @test isequal((only(g.nFe0_m), only(g.nFe2_m), only(g.nFe3_m)), before)
end
