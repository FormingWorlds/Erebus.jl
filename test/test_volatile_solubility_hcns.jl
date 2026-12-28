using Test
using Erebus
using Erebus.Config
using Erebus.Physics
using Erebus.Particles
using JLD2

"""
    sulfate(melt, T, dIW, p_S2)

# Arguments
- `melt`: silicate melt composition
- `T`: temperature [K]
- `dIW`: oxygen fugacity relative to the iron-wüstite buffer [log10 units]
- `p_S2`: partial pressure of sulfur vapour [Pa]

# Returns
Sulfur dissolved as sulfate [ppm of S by weight].

# Throws
The solubility law rejects an unknown melt with `ArgumentError`.
"""
function sulfate(melt, T, dIW, p_S2)
    with, without = map((true, false)) do include_sulfate
        return compute_sulfur_solubility_melt(
            p_S2, T, dIW; sulfide_melt=melt, include_sulfate
        )
    end
    return with - without
end

@testset "HCNS Volatile Solubility, Speciation, and Saturation Ceilings" begin
    @testset "Extended Water Solubility Laws" begin
        p_100bar = 1.0e7 # 100 bar = 10 MPa

        # Burnham & Dixon standard basalt law
        w_bd = compute_water_solubility_melt(p_100bar; law=:burnham_dixon, As=0.40)
        # As * sqrt(10 MPa) = 0.40 * sqrt(10) ≈ 1.2649 wt%
        @test isapprox(w_bd, 0.40 * sqrt(10.0); rtol=1e-5)

        # Sossi et al. (2023) peridotite melt law
        w_sossi = compute_water_solubility_melt(p_100bar; law=:sossi_peridotite)
        @test w_sossi > 0.0
        # Expected: (524.0 * sqrt(100 bar)) * 1e-4 = 5240 * 1e-4 = 0.524 wt%
        @test isapprox(w_sossi, 0.524; rtol=1e-5)

        # Dixon et al. (1995) basalt law
        w_dixon = compute_water_solubility_melt(p_100bar; law=:basalt_dixon)
        @test w_dixon > 0.0
        # Expected: (965.0 * sqrt(100 bar)) * 1e-4 = 0.965 wt%
        @test isapprox(w_dixon, 0.965; rtol=1e-5)

        # Newcombe et al. (2017) lunar basalt law
        w_newcombe = compute_water_solubility_melt(p_100bar; law=:newcombe_lunar)
        @test w_newcombe > 0.0
        # Expected: (683.0 * sqrt(100 bar)) * 1e-4 = 0.683 wt%
        @test isapprox(w_newcombe, 0.683; rtol=1e-5)

        # Zero and negative pressure limit
        @test iszero(compute_water_solubility_melt(0.0; law=:sossi_peridotite))
        @test iszero(compute_water_solubility_melt(-1.0e5; law=:basalt_dixon))

        # DomainError guards
        @test_throws DomainError compute_water_solubility_melt(NaN; law=:sossi_peridotite)
        @test_throws DomainError compute_water_solubility_melt(Inf; law=:basalt_dixon)
        @test_throws DomainError compute_water_solubility_melt(
            -1.0; As=-5.0, law=:burnham_dixon
        )
        @test_throws ArgumentError compute_water_solubility_melt(p_100bar; law=:nonexistent)
    end

    @testset "Molecular H2 Solubility Laws" begin
        p_10bar = 1.0e6 # 10 bar = 1 MPa = 1.0e6 Pa

        # Hirschmann et al. (2012)
        h2_hirsch = compute_h2_solubility_melt(p_10bar; law=:hirschmann2012)
        # 10^(1.10083602 + 0.52413928 * log10(10)) = 10^1.6249753 ≈ 42.167 ppmw
        expected_hirsch = 10.0^(1.10083602 + 0.52413928)
        @test isapprox(h2_hirsch, expected_hirsch; rtol=1e-5)

        # Gaillard et al. (2003)
        h2_gaillard = compute_h2_solubility_melt(p_10bar; law=:gaillard2003)
        # 0.163 * (10.0^1.252) ≈ 2.91197 ppmw
        expected_gaillard = 0.163 * (10.0^1.252)
        @test isapprox(h2_gaillard, expected_gaillard; rtol=1e-5)

        # Both positive and finite
        @test h2_hirsch > 0.0
        @test h2_gaillard > 0.0

        # Zero and negative pressure
        @test iszero(compute_h2_solubility_melt(0.0; law=:hirschmann2012))
        @test iszero(compute_h2_solubility_melt(-1.0e5; law=:gaillard2003))

        # Guards
        @test_throws DomainError compute_h2_solubility_melt(NaN; law=:hirschmann2012)
        @test_throws DomainError compute_h2_solubility_melt(Inf; law=:hirschmann2012)
        @test_throws ArgumentError compute_h2_solubility_melt(p_10bar; law=:invalid)
    end

    @testset "Dasgupta et al. (2022) Compositional Nitrogen Solubility" begin
        p_100bar = 1.0e7
        p_tot_100bar = 1.0e7
        T_1600K = 1600.0
        d_IW = -2.0

        n_dasgupta = compute_nitrogen_solubility_dasgupta(
            p_100bar, p_tot_100bar, T_1600K, d_IW; x_SiO2=0.50, x_Al2O3=0.15, x_TiO2=0.02
        )
        @test n_dasgupta.total_ppm > 0.0
        @test n_dasgupta.physical_ppm > 0.0
        @test n_dasgupta.chemical_ppm > 0.0
        @test isapprox(
            n_dasgupta.total_ppm,
            n_dasgupta.physical_ppm + n_dasgupta.chemical_ppm;
            rtol=1e-10,
        )

        # Reducing conditions increase nitride solubility
        n_more_reduced = compute_nitrogen_solubility_dasgupta(
            p_100bar, p_tot_100bar, T_1600K, -4.0; x_SiO2=0.50, x_Al2O3=0.15, x_TiO2=0.02
        )
        @test n_more_reduced.chemical_ppm > n_dasgupta.chemical_ppm
        @test isapprox(n_more_reduced.physical_ppm, n_dasgupta.physical_ppm; rtol=1e-10)

        # Zero pressure
        n_zero = compute_nitrogen_solubility_dasgupta(0.0, p_tot_100bar, T_1600K, d_IW)
        @test iszero(n_zero.total_ppm)
        @test iszero(n_zero.physical_ppm)
        @test iszero(n_zero.chemical_ppm)

        # DomainError guards
        @test_throws DomainError compute_nitrogen_solubility_dasgupta(
            p_100bar, p_tot_100bar, 0.0, d_IW
        )
        @test_throws DomainError compute_nitrogen_solubility_dasgupta(
            p_100bar, p_tot_100bar, -100.0, d_IW
        )
        @test_throws DomainError compute_nitrogen_solubility_dasgupta(
            NaN, p_tot_100bar, T_1600K, d_IW
        )
        @test_throws DomainError compute_nitrogen_solubility_dasgupta(
            p_100bar, p_tot_100bar, T_1600K, NaN
        )
        @test_throws DomainError compute_nitrogen_solubility_dasgupta(
            p_100bar, p_tot_100bar, T_1600K, d_IW; x_SiO2=-0.1
        )
    end

    @testset "Nitrogen Solubility Law Branching and Temperature Dependence" begin
        # Literature calibration: Dasgupta et al. (2022) [DOI: 10.1016/j.gca.2022.09.009]
        # Chemical nitride term scales with exp(5908 * sqrt(P_tot)/T); physical term is isothermal
        T1 = 1400.0
        T2 = 1800.0
        p_N2_val = 1.0e7
        p_tot_val = 1.0e8
        d_IW_val = -2.0
        ptot_GPa = p_tot_val * 1e-9

        res_T1 = compute_nitrogen_solubility_dasgupta(p_N2_val, p_tot_val, T1, d_IW_val)
        res_T2 = compute_nitrogen_solubility_dasgupta(p_N2_val, p_tot_val, T2, d_IW_val)

        expected_chem_ratio = exp(5908.0 * sqrt(ptot_GPa) * (1.0 / T1 - 1.0 / T2))
        actual_chem_ratio = res_T1.chemical_ppm / res_T2.chemical_ppm
        @test isapprox(actual_chem_ratio, expected_chem_ratio; rtol=1e-6)
        @test isapprox(res_T1.physical_ppm, res_T2.physical_ppm; atol=1e-12)

        # Branching in compute_volatile_exsolution
        # When nitrogen_law == :dasgupta2022, dissolved N depends on temperature
        ex_dasg_1400 = compute_volatile_exsolution(
            1.0, 1.0e7, 1400.0, 0.0, 0.0, 50.0, 0.0, -2.0; nitrogen_law=:dasgupta2022
        )
        ex_dasg_1800 = compute_volatile_exsolution(
            1.0, 1.0e7, 1800.0, 0.0, 0.0, 50.0, 0.0, -2.0; nitrogen_law=:dasgupta2022
        )
        @test ex_dasg_1400.C_N_diss_ppm != ex_dasg_1800.C_N_diss_ppm

        # When nitrogen_law == :libourel2003, dissolved N is isothermal
        ex_lib_1400 = compute_volatile_exsolution(
            1.0, 1.0e7, 1400.0, 0.0, 0.0, 50.0, 0.0, -2.0; nitrogen_law=:libourel2003
        )
        ex_lib_1800 = compute_volatile_exsolution(
            1.0, 1.0e7, 1800.0, 0.0, 0.0, 50.0, 0.0, -2.0; nitrogen_law=:libourel2003
        )
        @test isapprox(ex_lib_1400.C_N_diss_ppm, ex_lib_1800.C_N_diss_ppm; atol=1e-12)

        # Unknown nitrogen law throws ArgumentError
        @test_throws ArgumentError compute_volatile_exsolution(
            1.0, 1.0e7, 1400.0, -2.0, 0.0, 0.0, 50.0, 0.0; nitrogen_law=:unknown
        )
    end

    @testset "Carbon Species Solubility Laws (CO, CH4, CO2)" begin
        p_co_Pa = 1.0e6   # 10 bar
        p_ch4_Pa = 1.0e6  # 10 bar
        p_co2_Pa = 1.0e6  # 10 bar
        p_tot_Pa = 5.0e6  # 50 bar
        T_1500K = 1500.0

        # CO: Armstrong et al. (2015) vs Yoshioka et al. (2019)
        co_arm = compute_co_solubility_melt(p_co_Pa, p_tot_Pa; law=:armstrong2015)
        co_yosh = compute_co_solubility_melt(p_co_Pa, p_tot_Pa; law=:yoshioka2019_morb)
        @test co_arm > 0.0
        @test co_yosh > 0.0
        # Eq. 10 of Armstrong et al. (2015) gives ppm of carbon at 10 bar CO and 50 bar total.
        expected_co = 10.0^(-0.738 + 0.876 * 1.0 - 5.44e-5 * 50.0) * (28.010 / 12.011)
        @test isapprox(co_arm, expected_co; rtol=1e-5)

        # CH4: Ardia et al. (2013)
        ch4_ard = compute_ch4_solubility_melt(p_ch4_Pa, p_tot_Pa; law=:ardia2013)
        @test ch4_ard > 0.0
        # Expected Ardia: p_ch4_gpa * exp(4.93 - 1.93 * p_tot_gpa)
        expected_ch4 = (1.0e6 * 1.0e-9) * exp(4.93 - 1.93 * (5.0e6 * 1.0e-9))
        @test isapprox(ch4_ard, expected_ch4; rtol=1e-5)

        # CO2: Dixon et al. (1995)
        co2_dix = compute_co2_solubility_melt(p_co2_Pa, T_1500K; law=:dixon1995)
        @test co2_dix > 0.0
        # Expected Dixon: x = 3.8e-7 * 10 * exp(-23 * 9 / (83.15 * 1500))
        x_co2 = 3.8e-7 * 10.0 * exp(-23.0 * 9.0 / (83.15 * 1500.0))
        expected_co2 = 1.0e4 * (4400.0 * x_co2) / (36.6 - 44.0 * x_co2)
        @test isapprox(co2_dix, expected_co2; rtol=1e-5)

        # Composite carbon solubility
        c_comp = compute_carbon_solubility_melt(
            p_co_Pa, p_ch4_Pa, p_co2_Pa, p_tot_Pa, T_1500K
        )
        expected_c_ppm =
            c_comp.co_ppm * (Erebus.M_C / Erebus.M_CO) +
            c_comp.ch4_ppm * (Erebus.M_C / Erebus.M_CH4) +
            c_comp.co2_ppm * (Erebus.M_C / Erebus.M_CO2)
        @test isapprox(c_comp.total_ppm, expected_c_ppm; rtol=1e-10)
        @test isapprox(c_comp.co_ppm, co_arm; rtol=1e-10)
        @test isapprox(c_comp.ch4_ppm, ch4_ard; rtol=1e-10)
        @test isapprox(c_comp.co2_ppm, co2_dix; rtol=1e-10)

        # Graphite saturation capping in composite carbon solubility
        c_uncapped = compute_carbon_solubility_melt(
            1.0e9, 1.0e5, 1.0e9, p_tot_Pa, T_1500K; graphite_saturation=false
        )
        c_capped = compute_carbon_solubility_melt(
            1.0e9, 1.0e5, 1.0e9, p_tot_Pa, T_1500K; graphite_saturation=true, delta_IW=-1.0
        )
        @test c_capped.total_ppm < c_uncapped.total_ppm
        @test c_capped.co_ppm < c_uncapped.co_ppm
        @test c_capped.co2_ppm < c_uncapped.co2_ppm

        # Zero pressure limits
        @test iszero(compute_co_solubility_melt(0.0, p_tot_Pa))
        @test iszero(compute_ch4_solubility_melt(0.0, p_tot_Pa))
        @test iszero(compute_co2_solubility_melt(0.0, T_1500K))

        # DomainError guards
        @test_throws DomainError compute_co_solubility_melt(NaN, p_tot_Pa)
        for law in (:armstrong2015, :yoshioka2019_morb)
            @test_throws DomainError compute_co_solubility_melt(-1.0, p_tot_Pa; law)
        end
        @test_throws DomainError compute_carbon_solubility_melt(
            -1.0, 0.0, 0.0, p_tot_Pa, T_1500K
        )
        @test_throws ArgumentError compute_co_solubility_melt(0.0, p_tot_Pa; law=:unknown)
        # A negative pressure can round to zero when converted to Float64.
        tiny = big"-1e-500"
        @test_throws DomainError compute_co_solubility_melt(tiny, p_tot_Pa)
        for (co, co2) in ((tiny, 0.0), (Inf, 0.0), (0.0, Inf))
            @test_throws DomainError compute_carbon_solubility_melt(
                co, 0.0, co2, p_tot_Pa, T_1500K; graphite_saturation=true
            )
        end
        @test_throws DomainError compute_ch4_solubility_melt(NaN, p_tot_Pa)
        @test_throws DomainError compute_co2_solubility_melt(p_co2_Pa, 0.0)
        @test_throws DomainError compute_co2_solubility_melt(p_co2_Pa, -100.0)
        @test_throws ArgumentError compute_co_solubility_melt(
            p_co_Pa, p_tot_Pa; law=:unknown
        )
    end

    @testset "Carbon solubility at zero pressure" begin
        @test iszero(compute_co_solubility_melt(-0.0, 1.0e5))
        for p in (0.0, -0.0, -1.0)
            for co_law in (:armstrong2015, :yoshioka2019_morb)
                dissolved = compute_carbon_solubility_melt(p, 1500.0; co_law)
                @test all(iszero, dissolved)
            end
            for opts in ((; co_law=:unknown), (; ch4_law=:unknown), (; co2_law=:unknown))
                @test_throws ArgumentError compute_carbon_solubility_melt(
                    p, 1500.0; opts...
                )
            end
            for T in (0.0, -1.0, NaN, Inf)
                @test_throws DomainError compute_carbon_solubility_melt(p, T)
            end
            for offset in (NaN, Inf, 51.0, -51.0)
                @test_throws DomainError compute_carbon_solubility_melt(p, 1500.0, offset)
            end
            @test_throws ArgumentError compute_ch4_solubility_melt(p, 1.0e5; law=:unknown)
            @test_throws ArgumentError compute_co2_solubility_melt(p, 1500.0; law=:unknown)
        end
        for p in (-Inf, Inf, NaN)
            @test_throws DomainError compute_carbon_solubility_melt(p, 1500.0)
        end
        for opts in ((; co_law=:unknown), (; ch4_law=:unknown), (; co2_law=:unknown))
            @test_throws ArgumentError compute_carbon_solubility_melt(
                0.0, 0.0, 0.0, 1.0e5, 1500.0; opts...
            )
        end
    end

    @testset "Dissolved CO against measured glasses (Armstrong et al. 2015)" begin
        # Armstrong et al. (2015), 1.2 GPa and 1400 C: (log10 fCO [bar], Table 2; total C and
        # C in CO2 [ppm C], Table 6). Without B547, B548, A1229 (not analyzed) and A1100 (footnote b).
        glasses = [
            (4.15, 299.0, 80.0),
            (4.14, 317.0, 152.0),
            (4.12, 221.0, 103.0),
            (4.11, 241.0, 82.0),
            (4.08, 286.0, 120.0),
            (4.06, 286.0, 135.0),
            (4.01, 357.0, 188.0),
            (4.01, 194.0, 40.0),
            (3.99, 171.0, 97.0),
            (3.54, 92.0, 11.0),
            (3.35, 57.0, 9.0),
            (3.31, 83.0, 7.0),
            (3.29, 26.0, 3.0),
            (3.27, 60.0, 13.0),
            (3.27, 26.0, 3.0),
            (3.25, 8.0, 0.0),
            (3.24, 34.0, 1.0),
            (3.12, 69.0, 7.0),
            (2.97, 21.0, 0.0),
            (2.80, 16.0, 0.0),
            (2.30, 3.0, 0.0),
            (2.16, 1.0, 0.0),
            (1.80, 2.0, 0.0),
        ]
        # Dissolved carbon without carbonate, measured / calculated from CO alone.
        ratio = map(glasses) do (log_fCO, C_total, C_carbonate)
            C_calc = compute_carbon_solubility_melt(
                1.0e5 * 10.0^log_fCO, 0.0, 0.0, 1.2e9, 1673.15
            )
            return (C_total - C_carbonate) / C_calc.total_ppm
        end
        gmean(v) = exp(sum(log, v) / length(v))
        # A number read as ppm of CO gives a mean of 2.4.
        @test 0.8 < gmean(ratio) < 1.25
        # The slope holds: the glasses above and below 5000 bar of CO agree with the law alone.
        @test 0.7 < gmean(ratio[1:9]) < 1.4
        @test 0.7 < gmean(ratio[10:end]) < 1.4

        # Yoshioka et al. (2019), p. 140: 100 MPa of pure CO dissolves 78 ppm of carbon with the
        # law of Armstrong et al. (without its pressure term) and 16 ppm with their own law.
        co(p_CO, p; law=:armstrong2015) = compute_co_solubility_melt(p_CO, p; law=law)
        morb(p_CO, p) = co(p_CO, p; law=:yoshioka2019_morb)
        @test isapprox(co(1.0e8, 0.0) * (12.011 / 28.010), 78.0; atol=1.0)
        @test isapprox(morb(1.0e8, 0.0) * (12.011 / 28.010), 16.0; atol=0.5)

        # Eq. 10 and Fig. 7 of Armstrong et al.: at the same CO the dissolved carbon falls with
        # the total pressure, by 10^(5.44e-5 P [bar]), and grows with the CO to the power 0.876
        for (p, factor) in ((1.0e8, 1.1335), (5.0e8, 1.8707), (3.0e9, 42.855))
            @test isapprox(co(1.0e8, 0.0) / co(1.0e8, p), factor; rtol=1.0e-3)
        end
        @test isapprox(co(1.0e9, 1.0e9) / co(1.0e7, 1.0e9), 56.494; rtol=1.0e-3)
        # The law of Yoshioka et al. (their Eq. 6) has the power 0.80 and no pressure term
        @test isapprox(morb(1.0e9, 0.0) / morb(1.0e7, 0.0), 39.811; rtol=1.0e-3)
        @test isapprox(morb(1.0e8, 3.0e9), morb(1.0e8, 0.0); rtol=1.0e-12)
        @test_throws DomainError co(-1.0e8, 1.0e8)

        # In pure CO the 2 laws differ by a factor of 4.4 at 500 bar and 3.0 at 5000 bar
        for (bar, factor) in ((500.0, 4.4), (5000.0, 3.0))
            p = bar * 1.0e5
            @test isapprox(co(p, p) / morb(p, p), factor; atol=0.05)
        end
        # Basaltic glasses of Yoshioka et al. (2019), Table 2: pressure [bar], log10 fCO [bar],
        # reduced carbon [wt%], and the carbon of the default law over it
        for (bar, log_fCO, C_wt, factor) in (
            (2080.0, 3.66, 0.0097, 2.3),      # M02
            (3060.0, 3.90, 0.0120, 2.7),      # M12
            (3080.0, 3.72, 0.0059, 3.8),      # M13
            (20000.0, 5.13, 0.0577, 1 / 1.2), # A897
            (20000.0, 5.20, 0.1339, 1 / 2.5), # A951
        )
            law_ppm = co(1.0e5 * 10.0^log_fCO, 1.0e5 * bar) * (12.011 / 28.010)
            @test isapprox(law_ppm / (1.0e4 * C_wt), factor; rtol=0.04)
        end
        # Yoshioka et al. (2019), Table 2, C398. Subtract oxidized carbon from total
        # carbon in wt% and convert the difference and its reported uncertainty to ppm.
        reduced_ppm = (0.1672 - 0.1679) * 1.0e4
        sigma_ppm = 0.0060 * 1.0e4
        @test isapprox(reduced_ppm, −7.0; atol=1.0e-9) &&
            isapprox(sigma_ppm, 60.0; atol=1.0e-9)
        f_CO = 1.0e5 * 10.0^4.50
        p_total = 10000.0 * 1.0e5
        @test isapprox(co(f_CO, p_total) * (12.011 / 28.010), 457.0; atol=0.5)
        @test isapprox(morb(f_CO, p_total) * (12.011 / 28.010), 251.0; atol=0.5)
    end

    @testset "Graphite saturation pressures" begin
        # NIST-JANAF C-093 and C-095 give log10 formation constants at 1 bar.
        rows = (
            (700.0, 12.948, 29.505),
            (1000.0, 10.461, 20.679),
            (1200.0, 9.481, 17.242),
            (1400.0, 8.774, 14.784),
            (1500.0, 8.488, 13.800),
            (1600.0, 8.236, 12.939),
            (1800.0, 7.813, 11.502),
            (2000.0, 7.470, 10.351),
        )
        @testset "Formation at $T K" for (T, co, co2) in rows
            low = compute_graphite_saturation_fugacity(T, -15.0)
            high = compute_graphite_saturation_fugacity(T, -5.0)
            @test isapprox(log10(low.f_CO_max_bar), co - 7.5; atol=0.05, rtol=0.0)
            @test isapprox(log10(low.f_CO2_max_bar), co2 - 15.0; atol=0.05, rtol=0.0)
            @test isapprox(high.f_CO_max_bar / low.f_CO_max_bar, 1.0e5; rtol=1.0e-12)
            @test isapprox(high.f_CO2_max_bar / low.f_CO2_max_bar, 1.0e10; rtol=1.0e-12)
        end
        for bad in (0.0, -300.0, NaN, Inf)
            @test_throws DomainError compute_graphite_saturation_fugacity(bad, -10.0)
        end
        @test_throws DomainError compute_graphite_saturation_fugacity(1500.0, NaN)
        @test_throws DomainError compute_graphite_saturation_fugacity(1500.0, Inf)
    end

    @testset "Graphite pressures outside the fit range" begin
        for (T, edge) in ((200.0, 300.0), (2500.0, 2400.0))
            cap = compute_graphite_saturation_fugacity(T, -10.0)
            ref = compute_graphite_saturation_fugacity(edge, -10.0)
            @test isapprox(cap.f_CO_max_bar, ref.f_CO_max_bar; rtol=1.0e-12)
            @test isapprox(cap.f_CO2_max_bar, ref.f_CO2_max_bar; rtol=1.0e-12)
        end
    end

    @testset "Carbon cycle at $T K" for T in (700.0, 1000.0, 1400.0, 2000.0)
        gas = solve_chnos_speciation(1.0e5, T, -2.0; graphite_saturation=false)
        oxygen = compute_iron_wustite_fO2(T; delta_IW=-2.0)
        cap = compute_graphite_saturation_fugacity(T, oxygen)
        cycle = log10(cap.f_CO2_max_bar / cap.f_CO_max_bar)
        quotient = log10(gas.p_CO2_Pa / gas.p_CO_Pa)
        @test isapprox(cycle, quotient; atol=1.0e-10, rtol=0.0)

        # At 10 bar the O/C ratios on either side of the boundary are distinct
        # even at 2000 K, where the gas contains little CO2.
        p = 1.0e6
        seed = ElementInventory(0.0, Erebus.M_C, 0.0, 0.0, 0.5 * Erebus.M_O)
        solid = speciate_closed_system(seed, T, p)
        @test solid.m_graphite >= 0.49 * Erebus.M_C
        buffer = log10_fo2_of_buffer(:CCO, T, p)
        @test isapprox(solid.log10_fO2, buffer; atol=1.0e-10, rtol=0.0)
        a = solid.species.CO / Erebus.M_CO
        b = solid.species.CO2 / Erebus.M_CO2
        @test isapprox(a + 2b, 0.5; atol=1.0e-12)
        @test isapprox(a + b + solid.m_graphite / Erebus.M_C, 1.0; atol=1.0e-12)

        # With one mole of carbon the gas needs 1 + y moles of oxygen.
        # Scale the increment by y(1-y) to bound the change in log(CO2/CO).
        y = b / (a + b)
        step = 2.0e-11 * y * (1.0 - y)
        for side in (-1, 1)
            ratio = 1.0 + y + side * step
            elem = ElementInventory(0.0, Erebus.M_C, 0.0, 0.0, ratio * Erebus.M_O)
            state = speciate_closed_system(elem, T, p)
            if side < 0
                expected = step / (1.0 + y)
                @test expected > 4eps(1.0)
                @test isapprox(state.m_graphite / Erebus.M_C, expected; atol=4eps(1.0))
            else
                @test iszero(state.m_graphite)
            end
            @test isapprox(state.log10_fO2, buffer; atol=1.0e-10, rtol=0.0)
        end
    end

    @testset "Gas in equilibrium with graphite at 2000 K" begin
        T = 2000.0
        offset = -8.0
        p = 1.0e7
        o = compute_iron_wustite_fO2(T; delta_IW=offset)
        cap = compute_graphite_saturation_fugacity(T, o)
        free = solve_chnos_speciation(p, T, offset; graphite_saturation=false)
        sat = solve_chnos_speciation(p, T, offset)
        @test free.p_CO_Pa > sat.p_CO_Pa
        @test isapprox(sat.p_CO_Pa, 1.0e5 * cap.f_CO_max_bar; rtol=1.0e-9)
        @test isapprox(sat.p_CO2_Pa, 1.0e5 * cap.f_CO2_max_bar; rtol=1.0e-9)
        @test isapprox(sum(values(sat)), p; rtol=1.0e-12)
        log_q = log10(sat.p_CO2_Pa / sat.p_CO_Pa) - o / 2
        @test isapprox(log_q, 2.881; atol=0.05, rtol=0.0)
        @test isapprox(
            log_q, log10(free.p_CO2_Pa / free.p_CO_Pa) - o / 2; atol=1.0e-10, rtol=0.0
        )
    end

    @testset "Sulfur Solubility Laws (Boulliung & Wood 2023, Gaillard 2022)" begin
        T_1500K = 1500.0
        p_S2_Pa = 1.0e5 # 1 bar
        d_IW = -1.0

        # Boulliung 2023 basalt
        s_boul = compute_sulfur_solubility_melt(
            p_S2_Pa, T_1500K, d_IW; law=:boulliung2023, sulfide_melt=:basalt
        )
        @test s_boul > 0.0

        # Different compositions have different capacities
        s_and = compute_sulfur_solubility_melt(
            p_S2_Pa, T_1500K, d_IW; law=:boulliung2023, sulfide_melt=:andesite
        )
        @test s_and > 0.0
        @test s_boul > s_and

        # Adding sulfate capacity
        s_with_sulfate = compute_sulfur_solubility_melt(
            p_S2_Pa,
            T_1500K,
            2.0;
            law=:boulliung2023,
            sulfide_melt=:basalt,
            include_sulfate=true,
        )
        s_no_sulfate = compute_sulfur_solubility_melt(
            p_S2_Pa,
            T_1500K,
            2.0;
            law=:boulliung2023,
            sulfide_melt=:basalt,
            include_sulfate=false,
        )
        @test s_with_sulfate > s_no_sulfate

        # Sulfur of the basalt glass NIB in air and SO2 at log fO2 = -1.10, as (T [K], log fS2,
        # S [ppm]): Tables 2 and 3 of Boulliung & Wood (2022)
        glasses = (
            (1473.0, -16.22, 1810.0),
            (1523.0, -15.38, 820.0),
            (1573.0, -14.60, 450.0),
            (1623.0, -13.86, 210.0),
            (1673.0, -13.16, 120.0),
            (1723.0, -12.51, 100.0),
            (1773.0, -11.89, 39.0),
        )
        misfit = map(glasses) do (T, log_fS2, S)
            law = compute_sulfur_solubility_melt(
                10.0^(log_fS2 + 5.0),
                T,
                -1.10 - compute_iron_wustite_fO2(T);
                include_sulfate=true,
            )
            if isapprox(T, 1573.0; atol=1.0e-9)
                @test isapprox(law, 454.0; atol=0.5)
            end
            return log10(law / S)
        end
        # 0.14 is the standard error of the fit in log units
        @test all(d -> abs(d) <= 0.14, misfit)
        @test abs(sum(misfit) / length(misfit)) <= 0.05

        # Sulfate follows C sqrt(fS2) fO2^1.5, with C = -12.948 + slope / T in log units
        for (melt, slope) in
            ((:basalt, 32333.5635), (:andesite, 31586.2393), (:trachybasalt, 32446.366))
            ref = sulfate(melt, 1573.0, 9.0, 1.0e-9)
            fO2 = 10.0^compute_iron_wustite_fO2(1573.0; delta_IW=9.0)
            capacity = ref * 1.0e-4 / (sqrt(1.0e-14) * fO2^1.5)
            @test isapprox(log10(capacity), slope / 1573.0 - 12.948; atol=1.0e-9)
            @test isapprox(sulfate(melt, 1573.0, 8.0, 1.0e-9) / ref, 10.0^-1.5; rtol=1.0e-9)
            @test isapprox(sulfate(melt, 1573.0, 9.0, 1.0e-7) / ref, 10.0; rtol=1.0e-9)
        end

        # Gaillard 2022 law
        s_gail = compute_sulfur_solubility_melt(
            p_S2_Pa, T_1500K, d_IW; law=:gaillard2022, x_FeO=10.0
        )
        @test s_gail > 0.0

        # SCSS capping in sulfur solubility
        s_uncapped = compute_sulfur_solubility_melt(
            1.0e7, T_1500K, -1.0; law=:boulliung2023, scss_active=false
        )
        s_capped = compute_sulfur_solubility_melt(
            1.0e7,
            T_1500K,
            -1.0;
            law=:boulliung2023,
            scss_active=true,
            p_total_Pa=1.0e7,
            x_FeO=10.0,
        )
        scss_cap = compute_scss(T_1500K, 1.0e7; x_FeO=10.0, law=:smythe2017)
        @test s_capped <= scss_cap
        @test isapprox(s_capped, min(s_uncapped, scss_cap); rtol=1e-10)

        # Zero pressure limit
        @test iszero(compute_sulfur_solubility_melt(0.0, T_1500K, d_IW))

        # Guards
        @test_throws DomainError compute_sulfur_solubility_melt(p_S2_Pa, 0.0, d_IW)
        @test_throws DomainError compute_sulfur_solubility_melt(p_S2_Pa, T_1500K, 100.0)
        @test_throws DomainError compute_sulfur_solubility_melt(p_S2_Pa, T_1500K, NaN)
        @test_throws DomainError compute_sulfur_solubility_melt(NaN, T_1500K, d_IW)
        @test_throws ArgumentError compute_sulfur_solubility_melt(
            p_S2_Pa, T_1500K, d_IW; law=:invalid
        )
    end

    @testset "SCSS Ceilings (Smythe et al. 2017 / O'Neill & Mavrogenes 2002)" begin
        T_1500K = 1500.0
        p_100bar = 1.0e7

        scss_val = compute_scss(T_1500K, p_100bar; x_FeO=10.0, law=:smythe2017)
        @test scss_val > 500.0
        @test scss_val < 3000.0
        # Expected: exp(7.50 - 4500 / 1500 + 0.90 * log(10) - 2.5e-4 * 100 / 1500)
        # = exp(7.50 - 3.0 + 2.07233 - 1.6667e-5) ≈ exp(6.5723) ≈ 715 ppmw
        expected_scss = exp(
            7.50 - 4500.0 / 1500.0 + 0.90 * log(10.0) - 2.5e-4 * (100.0 / 1500.0)
        )
        @test isapprox(scss_val, expected_scss; rtol=1e-5)

        # Higher FeO increases SCSS
        scss_high_fe = compute_scss(T_1500K, p_100bar; x_FeO=20.0, law=:smythe2017)
        @test scss_high_fe > scss_val

        # Higher temperature increases SCSS
        scss_hot = compute_scss(1700.0, p_100bar; x_FeO=10.0, law=:smythe2017)
        @test scss_hot > scss_val

        # Differentiation between Smythe et al. (2017) and O'Neill & Mavrogenes (2002)
        p_high = 1.0e8 # 1000 bar
        scss_smythe = compute_scss(T_1500K, p_high; x_FeO=10.0, law=:smythe2017)
        scss_oneill = compute_scss(T_1500K, p_high; x_FeO=10.0, law=:oneill2002)
        @test scss_oneill > scss_smythe
        @test isapprox(
            scss_oneill, exp(7.50 - 4500.0 / 1500.0 + 0.90 * log(10.0)); rtol=1e-5
        )

        # Guards
        @test_throws DomainError compute_scss(0.0, p_100bar)
        @test_throws DomainError compute_scss(-100.0, p_100bar)
        @test_throws DomainError compute_scss(T_1500K, NaN)
        @test_throws DomainError compute_scss(T_1500K, p_100bar; x_FeO=-5.0)
        @test_throws ArgumentError compute_scss(T_1500K, p_100bar; law=:unknown)
    end

    @testset "Gas Speciation Solver (solve_chnos_speciation)" begin
        p_tot = 1.0e7 # 100 bar = 10 MPa
        T_1500K = 1500.0

        # At IW minus 1, check the fitted water share and the H-064 value at 1200 K.
        spec_h = solve_chnos_speciation(
            1.0e5, 1200.0, -1.0; z_H=1.0, z_C=0.0, z_N=0.0, z_S=0.0
        )
        water_share = spec_h.p_H2O_Pa / (spec_h.p_H2O_Pa + spec_h.p_H2_Pa)
        @test isapprox(water_share, 0.166; atol=0.001)
        oxygen = compute_iron_wustite_fO2(1200.0; delta_IW=-1.0)
        log_q = log10(spec_h.p_H2O_Pa / spec_h.p_H2_Pa) - oxygen / 2
        @test isapprox(log_q, 7.897; atol=0.05, rtol=0.0)

        # Reducing case: IW - 2
        spec_red = solve_chnos_speciation(
            p_tot, T_1500K, -2.0; z_H=0.80, z_C=0.15, z_N=0.03, z_S=0.02
        )
        @test spec_red.p_H2_Pa > 0.0
        @test spec_red.p_H2O_Pa > 0.0
        @test spec_red.p_CO_Pa > 0.0
        @test spec_red.p_CO2_Pa > 0.0
        @test spec_red.p_N2_Pa > 0.0
        @test spec_red.p_H2S_Pa > 0.0

        # Under reducing conditions: H2 > H2O, CO > CO2
        @test spec_red.p_H2_Pa > spec_red.p_H2O_Pa
        @test spec_red.p_CO_Pa > spec_red.p_CO2_Pa

        # Oxidizing case: IW + 2
        spec_ox = solve_chnos_speciation(
            p_tot, T_1500K, 2.0; z_H=0.80, z_C=0.15, z_N=0.03, z_S=0.02
        )
        @test spec_ox.p_H2O_Pa > spec_ox.p_H2_Pa
        @test spec_ox.p_CO2_Pa > spec_ox.p_CO_Pa
        @test spec_ox.p_SO2_Pa > spec_red.p_SO2_Pa

        # Dalton's law of partial pressures: sum(p_i) == p_tot
        sum_p_red =
            spec_red.p_H2_Pa +
            spec_red.p_H2O_Pa +
            spec_red.p_CO_Pa +
            spec_red.p_CO2_Pa +
            spec_red.p_CH4_Pa +
            spec_red.p_N2_Pa +
            spec_red.p_NH3_Pa +
            spec_red.p_H2S_Pa +
            spec_red.p_S2_Pa +
            spec_red.p_SO2_Pa
        @test isapprox(sum_p_red, p_tot; rtol=1e-10)

        sum_p_ox =
            spec_ox.p_H2_Pa +
            spec_ox.p_H2O_Pa +
            spec_ox.p_CO_Pa +
            spec_ox.p_CO2_Pa +
            spec_ox.p_CH4_Pa +
            spec_ox.p_N2_Pa +
            spec_ox.p_NH3_Pa +
            spec_ox.p_H2S_Pa +
            spec_ox.p_S2_Pa +
            spec_ox.p_SO2_Pa
        @test isapprox(sum_p_ox, p_tot; rtol=1e-10)

        # Simultaneous atomic mass conservation checks (z_H=0.80, z_C=0.15, z_N=0.03, z_S=0.02)
        for sp in (spec_red, spec_ox)
            A_H =
                2.0 * (sp.p_H2_Pa + sp.p_H2O_Pa) +
                4.0 * sp.p_CH4_Pa +
                3.0 * sp.p_NH3_Pa +
                2.0 * sp.p_H2S_Pa
            A_C = sp.p_CO_Pa + sp.p_CO2_Pa + sp.p_CH4_Pa
            A_N = 2.0 * sp.p_N2_Pa + sp.p_NH3_Pa
            A_S = 2.0 * sp.p_S2_Pa + sp.p_H2S_Pa + sp.p_SO2_Pa
            A_tot = A_H + A_C + A_N + A_S
            @test isapprox(A_H / A_tot, 0.80; rtol=1e-10)
            @test isapprox(A_C / A_tot, 0.15; rtol=1e-10)
            @test isapprox(A_N / A_tot, 0.03; rtol=1e-10)
            @test isapprox(A_S / A_tot, 0.02; rtol=1e-10)
        end

        # Graphite-saturated speciation: Dalton's law and H:N:S atomic ratio conservation
        p_sat_test = 1.0e8
        spec_gsat = solve_chnos_speciation(
            p_sat_test,
            1200.0,
            -2.0;
            z_H=0.50,
            z_C=0.40,
            z_N=0.05,
            z_S=0.05,
            graphite_saturation=true,
        )
        sum_p_gsat =
            spec_gsat.p_H2_Pa +
            spec_gsat.p_H2O_Pa +
            spec_gsat.p_CO_Pa +
            spec_gsat.p_CO2_Pa +
            spec_gsat.p_CH4_Pa +
            spec_gsat.p_N2_Pa +
            spec_gsat.p_NH3_Pa +
            spec_gsat.p_H2S_Pa +
            spec_gsat.p_S2_Pa +
            spec_gsat.p_SO2_Pa
        @test isapprox(sum_p_gsat, p_sat_test; rtol=1e-10)
        A_H_gsat =
            2.0 * (spec_gsat.p_H2_Pa + spec_gsat.p_H2O_Pa) +
            4.0 * spec_gsat.p_CH4_Pa +
            3.0 * spec_gsat.p_NH3_Pa +
            2.0 * spec_gsat.p_H2S_Pa
        A_N_gsat = 2.0 * spec_gsat.p_N2_Pa + spec_gsat.p_NH3_Pa
        A_S_gsat = 2.0 * spec_gsat.p_S2_Pa + spec_gsat.p_H2S_Pa + spec_gsat.p_SO2_Pa
        A_HNS_gsat = A_H_gsat + A_N_gsat + A_S_gsat
        @test isapprox(A_H_gsat / A_HNS_gsat, 0.50 / 0.60; rtol=1e-10)
        @test isapprox(A_N_gsat / A_HNS_gsat, 0.05 / 0.60; rtol=1e-10)
        @test isapprox(A_S_gsat / A_HNS_gsat, 0.05 / 0.60; rtol=1e-10)

        # Graphite-saturated edge case: hydrogen-free (z_H = 0, z_N > 0, z_S > 0)
        spec_gsat_noH = solve_chnos_speciation(
            p_sat_test,
            1200.0,
            -2.0;
            z_H=0.0,
            z_C=0.80,
            z_N=0.10,
            z_S=0.10,
            graphite_saturation=true,
        )
        @test iszero(spec_gsat_noH.p_H2_Pa)
        @test iszero(spec_gsat_noH.p_H2O_Pa)
        @test iszero(spec_gsat_noH.p_CH4_Pa)
        @test isapprox(
            spec_gsat_noH.p_CO_Pa +
            spec_gsat_noH.p_CO2_Pa +
            spec_gsat_noH.p_N2_Pa +
            spec_gsat_noH.p_S2_Pa +
            spec_gsat_noH.p_SO2_Pa,
            p_sat_test;
            rtol=1e-10,
        )
        @test isapprox(
            (2.0 * spec_gsat_noH.p_N2_Pa) /
            (2.0 * spec_gsat_noH.p_S2_Pa + spec_gsat_noH.p_SO2_Pa),
            1.0;
            rtol=1e-10,
        )

        # Graphite-saturated edge case: C-H-O only (z_H > 0, z_N = 0, z_S = 0)
        spec_gsat_HC = solve_chnos_speciation(
            p_sat_test,
            1200.0,
            -2.0;
            z_H=0.50,
            z_C=0.50,
            z_N=0.0,
            z_S=0.0,
            graphite_saturation=true,
        )
        @test iszero(spec_gsat_HC.p_N2_Pa)
        @test iszero(spec_gsat_HC.p_NH3_Pa)
        @test iszero(spec_gsat_HC.p_H2S_Pa)
        @test iszero(spec_gsat_HC.p_S2_Pa)
        @test iszero(spec_gsat_HC.p_SO2_Pa)
        @test isapprox(
            spec_gsat_HC.p_CO_Pa +
            spec_gsat_HC.p_CO2_Pa +
            spec_gsat_HC.p_H2_Pa +
            spec_gsat_HC.p_H2O_Pa +
            spec_gsat_HC.p_CH4_Pa,
            p_sat_test;
            rtol=1e-10,
        )

        # Graphite-saturated edge case: pure carbon (z_HNS = 0) and dp_rem <= 0
        spec_gsat_pureC = solve_chnos_speciation(
            p_sat_test,
            1200.0,
            -2.0;
            z_H=0.0,
            z_C=1.0,
            z_N=0.0,
            z_S=0.0,
            graphite_saturation=true,
        )
        @test iszero(spec_gsat_pureC.p_N2_Pa)
        @test iszero(spec_gsat_pureC.p_S2_Pa)
        res_dp_zero = Erebus._solve_graphite_saturated_hns(
            10.0, (0.0, 0.0, 0.0), 6.0, 5.0, 1.0, 1.0, 0.5, 0.25, 0.25
        )
        @test all(iszero, res_dp_zero)

        # Low temperature stability (no NaN, all non-negative and finite)
        spec_cold5 = solve_chnos_speciation(1.0e7, 5.0, 0.0)
        spec_cold50 = solve_chnos_speciation(1.0e7, 50.0, 0.0)
        for sp in (spec_cold5, spec_cold50)
            @test isfinite(sp.p_H2_Pa) && sp.p_H2_Pa >= 0.0
            @test isfinite(sp.p_H2O_Pa) && sp.p_H2O_Pa >= 0.0
            @test isfinite(sp.p_CO_Pa) && sp.p_CO_Pa >= 0.0
            @test isfinite(sp.p_CO2_Pa) && sp.p_CO2_Pa >= 0.0
            @test isfinite(sp.p_CH4_Pa) && sp.p_CH4_Pa >= 0.0
            @test isfinite(sp.p_N2_Pa) && sp.p_N2_Pa >= 0.0
            @test isfinite(sp.p_NH3_Pa) && sp.p_NH3_Pa >= 0.0
            @test isfinite(sp.p_H2S_Pa) && sp.p_H2S_Pa >= 0.0
            @test isfinite(sp.p_S2_Pa) && sp.p_S2_Pa >= 0.0
            @test isfinite(sp.p_SO2_Pa) && sp.p_SO2_Pa >= 0.0
        end

        # Zero pressure limit
        spec_zero = solve_chnos_speciation(0.0, T_1500K, 0.0)
        @test iszero(spec_zero.p_H2_Pa)
        @test iszero(spec_zero.p_H2O_Pa)
        @test iszero(spec_zero.p_CO_Pa)

        # DomainError guards
        @test_throws DomainError solve_chnos_speciation(NaN, T_1500K, 0.0)
        @test_throws DomainError solve_chnos_speciation(p_tot, 0.0, 0.0)
        @test_throws DomainError solve_chnos_speciation(p_tot, T_1500K, 100.0)
        @test_throws DomainError solve_chnos_speciation(
            p_tot, T_1500K, 0.0; z_H=0.0, z_C=0.0, z_N=0.0, z_S=0.0
        )
    end

    @testset "Species Molecular Masses and Constants" begin
        @test isapprox(MASS_H2_KG, (2.0 * M_H) / 6.02214076e23; rtol=1e-4)
        @test isapprox(MASS_CH4_KG, M_CH4 / 6.02214076e23; rtol=1e-4)
        @test isapprox(MASS_H2S_KG, M_H2S / 6.02214076e23; rtol=1e-4)
        @test isapprox(MASS_S2_KG, M_S2 / 6.02214076e23; rtol=1e-4)
        @test isapprox(MASS_SO2_KG, M_SO2 / 6.02214076e23; rtol=1e-4)

        # get_species_molecular_mass lookups
        @test isapprox(get_species_molecular_mass(:H2), MASS_H2_KG; rtol=1e-12)
        @test isapprox(get_species_molecular_mass(:CH4), MASS_CH4_KG; rtol=1e-12)
        @test isapprox(get_species_molecular_mass(:H2S), MASS_H2S_KG; rtol=1e-12)
        @test isapprox(get_species_molecular_mass(:S2), MASS_S2_KG; rtol=1e-12)
        @test isapprox(get_species_molecular_mass(:SO2), MASS_SO2_KG; rtol=1e-12)
        @test isapprox(get_species_molecular_mass(:h2), MASS_H2_KG; rtol=1e-12)

        # Unknown species guard
        @test_throws ArgumentError get_species_molecular_mass(:X_UNKNOWN)
        @test_throws ArgumentError get_species_molecular_mass(:Argon)
    end

    @testset "VolatilesConfig Extended Parameters & Validation" begin
        # Default config
        cfg_def = VolatilesConfig()
        @test cfg_def.water_law === :burnham_dixon
        @test cfg_def.carbon_active == false
        @test cfg_def.co_law === :armstrong2015
        @test cfg_def.ch4_law === :ardia2013
        @test cfg_def.co2_law === :dixon1995
        @test cfg_def.graphite_saturation == true
        @test cfg_def.sulfur_active == false
        @test cfg_def.sulfide_law === :boulliung2023
        @test cfg_def.sulfide_melt === :basalt
        @test cfg_def.include_sulfate == false
        @test cfg_def.scss_active == true
        @test cfg_def.scss_law === :smythe2017

        # Round-trip serialization
        sim_cfg = SimulationConfig(
            volatiles=VolatilesConfig(
                water_law=:sossi_peridotite,
                carbon_active=true,
                co_law=:yoshioka2019_morb,
                sulfur_active=true,
                sulfide_law=:gaillard2022,
                include_sulfate=true,
            ),
        )
        toml_str = save_config(sim_cfg)
        loaded = load_config(toml_str)
        @test loaded.volatiles.water_law === :sossi_peridotite
        @test loaded.volatiles.carbon_active == true
        @test loaded.volatiles.co_law === :yoshioka2019_morb
        @test loaded.volatiles.sulfur_active == true
        @test loaded.volatiles.sulfide_law === :gaillard2022
        @test loaded.volatiles.include_sulfate == true

        # Validation errors
        cfg_base = default_config()
        @test_throws ArgumentError validate_config(
            SimulationConfig(
                grid=cfg_base.grid,
                geometry=cfg_base.geometry,
                time=cfg_base.time,
                solver=cfg_base.solver,
                poroelasticity=cfg_base.poroelasticity,
                thermodynamics=cfg_base.thermodynamics,
                reaction=cfg_base.reaction,
                materials=cfg_base.materials,
                output=cfg_base.output,
                disk=cfg_base.disk,
                melting=cfg_base.melting,
                venting=cfg_base.venting,
                volatiles=VolatilesConfig(water_law=:bad_law),
            ),
        )
    end

    @testset "Volatiles Marker & Simulation Integration" begin
        # 1. Marker volatile properties initialization
        marknum = 100
        (XH2Om, XCm, XNm, XSm) = setup_marker_volatile_properties(
            marknum;
            initial_water_wtpct=2.0,
            initial_carbon_ppm=750.0,
            initial_nitrogen_ppm=80.0,
            initial_sulfur_ppm=1200.0,
        )
        @test length(XH2Om) == marknum
        @test all(isapprox.(XH2Om, 2.0; rtol=1e-12))
        @test all(isapprox.(XCm, 750.0; rtol=1e-12))
        @test all(isapprox.(XNm, 80.0; rtol=1e-12))
        @test all(isapprox.(XSm, 1200.0; rtol=1e-12))

        # 2. update_marker_volatile_exsolution!
        Fm = fill(0.5, marknum)
        pfm0 = fill(1.0e7, marknum)
        tkm = fill(1600.0, marknum)
        phim = fill(0.05, marknum)
        cfg_vol = VolatilesConfig(
            active=true,
            initial_water_wtpct=2.0,
            initial_carbon_ppm=750.0,
            initial_sulfur_ppm=1200.0,
            carbon_active=true,
            sulfur_active=true,
        )
        dw = update_marker_volatile_exsolution!(
            Fm, pfm0, tkm, phim, XH2Om, XCm, XNm, XSm; cfg=cfg_vol
        )
        @test dw > 0.0
        # Dissolved water retains melt capacity: 0.5 * 0.40 * sqrt(10) ≈ 0.6325 wt%
        @test all(isapprox.(XH2Om, 0.6324555; rtol=1e-4))
        # Total exsolved fraction per marker with elemental C and SCSS-capped S exsolution: dw ~ 1.527
        @test isapprox(dw, 1.52711; rtol=1e-3)
        # The void ratio grows by dw_step * (3000/1000), and the solid stays the same
        void = 0.05 / 0.95 + dw / marknum * 3.0
        @test all(isapprox.(phim, void / (1.0 + void); rtol=1e-12))

        # Idempotency test: subsequent call under same conditions yields zero additional exsolution
        dw_repeat = update_marker_volatile_exsolution!(
            Fm, pfm0, tkm, phim, XH2Om, XCm, XNm, XSm; cfg=cfg_vol
        )
        @test iszero(dw_repeat)
        @test all(isapprox.(XH2Om, 0.6324555; rtol=1e-4))

        # Decompression test: pressure drop to 1 MPa induces further degassing
        pfm0_decomp = fill(1.0e6, marknum)
        dw_decomp = update_marker_volatile_exsolution!(
            Fm, pfm0_decomp, tkm, phim, XH2Om, XCm, XNm, XSm; cfg=cfg_vol
        )
        @test dw_decomp > 0.0
        # At 1 MPa, solubility is 0.40 * sqrt(1) = 0.40 wt%, with F=0.5 cap is 0.20 wt%
        @test all(isapprox.(XH2Om, 0.20; rtol=1e-4))

        # Non-melting marker (Fm = 0) does not exsolve
        XH2O_zero = [2.0]
        XC_zero = [750.0]
        XN_zero = [80.0]
        XS_zero = [1200.0]
        phi_zero = [0.05]
        dw_zero = update_marker_volatile_exsolution!(
            [0.0],
            [1.0e7],
            [1600.0],
            phi_zero,
            XH2O_zero,
            XC_zero,
            XN_zero,
            XS_zero;
            cfg=cfg_vol,
        )
        @test iszero(dw_zero)
        @test XH2O_zero[1] ≈ 2.0 rtol=1e-12
        @test phi_zero[1] ≈ 0.05 rtol=1e-12

        # 3. compute_marker_properties! with volatile exsolution
        coords = GridCoordinates(15, 15; xsize=100_000.0, ysize=100_000.0)
        (xm, ym, tm, tkm_m, sxxm, sxym, etavpm, phim_m, phinewm, pfm0_m, XWsolidm, XWsolidm0, Fm_m) = setup_marker_properties(
            10, coords
        )
        (rhototalm, rhocptotalm, etatotalm, hrtotalm, ktotalm, tkm_rhocptotalm, etafluidcur_inv_kphim, inv_gggtotalm, fricttotalm, cohestotalm, tenstotalm, rhofluidcur, alphasolidcur, alphafluidcur) = setup_marker_properties_helpers(
            10
        )
        (XH2O_m, XC_m, XN_m, XS_m) = setup_marker_volatile_properties(
            10; initial_water_wtpct=3.0
        )
        hrsolidm_dummy = fill(1.0e-8, 3)
        hrfluidm_dummy = fill(1.0e-8, 3)

        # Set marker 1 as hot mantle (tm=1, melting)
        tm[1] = 1
        tkm_m[1] = 1800.0
        pfm0_m[1] = 5.0e7
        phim_m[1] = 0.01

        compute_marker_properties!(
            1,
            tm,
            tkm_m,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolidm_dummy,
            hrfluidm_dummy,
            phim_m,
            XWsolidm0,
            9,
            rhofluidcur;
            pm=pfm0_m,
            Fm=Fm_m,
            melting_active=true,
            T_solidus_val=1400.0,
            T_liquidus_val=2000.0,
            volatiles_active=true,
            volatiles_cfg=cfg_vol,
            XH2Om=XH2O_m,
            XCm=XC_m,
            XNm=XN_m,
            XSm=XS_m,
        )
        @test Fm_m[1] > 0.0
        @test XH2O_m[1] < 3.0
        @test phim_m[1] > 0.01

        # Set marker 2 as sticky air (tm=3)
        tm[2] = 3
        tkm_m[2] = 200.0
        phim_m[2] = 1.0e-3
        compute_marker_properties!(
            2,
            tm,
            tkm_m,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolidm_dummy,
            hrfluidm_dummy,
            phim_m,
            XWsolidm0,
            9,
            rhofluidcur;
            pm=pfm0_m,
            Fm=Fm_m,
            melting_active=true,
            volatiles_active=true,
            volatiles_cfg=cfg_vol,
            XH2Om=XH2O_m,
            XCm=XC_m,
            XNm=XN_m,
            XSm=XS_m,
        )
        @test iszero(Fm_m[2])
        @test XH2O_m[2] ≈ 3.0 rtol=1e-12

        # 3b. Pore-fluid capacity limiting (phimax clamping conservation) and Xfe_bulk weighting
        XH2O_cap = [5.0]
        XC_cap = [1000.0]
        XN_cap = [100.0]
        XS_cap = [1500.0]
        phi_cap = [0.10]
        phimax_test = 0.15
        dw_cap = update_single_marker_volatile_exsolution!(
            1,
            0.8,
            1.0e6,
            1600.0,
            XH2O_cap,
            XC_cap,
            XN_cap,
            XS_cap,
            phi_cap,
            cfg_vol;
            rhosolid=3000.0,
            rhofluid=1000.0,
            phimax=phimax_test,
        )
        room = 0.15 / 0.85 - 0.10 / 0.90
        @test isapprox(dw_cap, room * (1000.0 / 3000.0); rtol=1e-12)
        @test isapprox(phi_cap[1], phimax_test; rtol=1e-12)
        # When already at phimax, dphi_avail == 0 and zero additional mass exsolves
        XH2O_before_at_max = XH2O_cap[1]
        dw_at_max = update_single_marker_volatile_exsolution!(
            1,
            0.8,
            1.0e6,
            1600.0,
            XH2O_cap,
            XC_cap,
            XN_cap,
            XS_cap,
            phi_cap,
            cfg_vol;
            rhosolid=3000.0,
            rhofluid=1000.0,
            phimax=phimax_test,
        )
        @test iszero(dw_at_max)
        @test isapprox(XH2O_cap[1], XH2O_before_at_max; rtol=1e-12)

        # Water-only exsolution at phimax limit conserves exact water mass
        XH2O_w = [5.0]
        phi_w = [0.10]
        dw_w = update_single_marker_volatile_exsolution!(
            1,
            0.8,
            1.0e6,
            1600.0,
            XH2O_w,
            nothing,
            nothing,
            nothing,
            phi_w,
            VolatilesConfig(active=true, carbon_active=false, sulfur_active=false);
            rhosolid=3000.0,
            rhofluid=1000.0,
            phimax=phimax_test,
        )
        @test isapprox(phi_w[1], phimax_test; rtol=1e-12)
        @test isapprox((5.0 - XH2O_w[1]) * 0.01 * 3000.0, room * 1000.0; rtol=1e-12)
        @test isapprox(dw_w * 3000.0, room * 1000.0; rtol=1e-12)

        # compute_marker_properties! with Xfe_bulk weights silicate density and leaves C, N, S intact
        tm[3] = 1
        tkm_m[3] = 1800.0
        pfm0_m[3] = 1.0e7
        phim_m[3] = 0.01
        XH2O_m[3] = 3.0
        XC_m[3] = 750.0
        XN_m[3] = 80.0
        XS_m[3] = 1200.0
        Xfe_bulk_m = fill(0.25, 10)
        compute_marker_properties!(
            3,
            tm,
            tkm_m,
            rhototalm,
            rhocptotalm,
            etatotalm,
            hrtotalm,
            ktotalm,
            tkm_rhocptotalm,
            etafluidcur_inv_kphim,
            hrsolidm_dummy,
            hrfluidm_dummy,
            phim_m,
            XWsolidm0,
            9,
            rhofluidcur;
            pm=pfm0_m,
            Fm=Fm_m,
            melting_active=true,
            T_solidus_val=1400.0,
            T_liquidus_val=2000.0,
            volatiles_active=true,
            volatiles_cfg=cfg_vol,
            XH2Om=XH2O_m,
            XCm=XC_m,
            XNm=XN_m,
            XSm=XS_m,
            Xfe_bulk=Xfe_bulk_m,
        )
        @test isapprox(
            (3.0 - XH2O_m[3]) * 0.01 * (3300.0 * 0.75),
            (phim_m[3] / (1.0 - phim_m[3]) - 0.01 / 0.99) * 1000.0;
            rtol=1e-12,
        )
        @test isapprox(XC_m[3], 750.0; rtol=1e-12)
        @test isapprox(XN_m[3], 80.0; rtol=1e-12)
        @test isapprox(XS_m[3], 1200.0; rtol=1e-12)

        # exsolve_magma_volatiles! with Xfe_bulk and phimax
        XH2O_seg = [3.0]
        phi_seg = [0.02]
        Erebus.exsolve_magma_volatiles!(
            [0.0],
            [0.0],
            [1],
            [1700.0],
            [0.5],
            1,
            XH2O_seg,
            nothing,
            nothing,
            nothing,
            phi_seg,
            cfg_vol;
            rho_silicate=3000.0,
            rho_fluid=1000.0,
            phimax=0.9999,
            Xfe_bulk=[0.20],
        )
        @test isapprox(
            (3.0 - XH2O_seg[1]) * 0.01 * (3000.0 * 0.80),
            (phi_seg[1] / (1.0 - phi_seg[1]) - 0.02 / 0.98) * 1000.0;
            rtol=1e-12,
        )

        # 4. Multi-species atmospheric evolution & differential loss
        M_atm_species = Dict{Symbol,Float64}(:H2 => 1.0e12, :CO2 => 1.0e12)
        M_escaped_species = Dict{Symbol,Float64}(:H2 => 0.0, :CO2 => 0.0)
        species_list = [:H2, :CO2]
        dt = 3.15576e7
        M_p = 1.0e23
        R_p = 2.0e6
        T_exo = 250.0

        for sp in species_list
            m_sp = get_species_molecular_mass(sp)
            esc_sp = evolve_atmospheric_species_inventory(
                M_atm_species[sp], 0.0, dt, M_p, R_p, T_exo, m_sp; hydrodynamic=true
            )
            M_atm_species[sp] = esc_sp.M_atm
            M_escaped_species[sp] += esc_sp.M_escaped_step
        end
        @test M_atm_species[:H2] < M_atm_species[:CO2]
        @test M_escaped_species[:H2] > M_escaped_species[:CO2]
        @test M_atm_species[:H2] + M_escaped_species[:H2] ≈ 1.0e12 rtol=1e-12
        @test M_atm_species[:CO2] + M_escaped_species[:CO2] ≈ 1.0e12 rtol=1e-12

        # 5. Checkpoint serialization round-trip
        mktempdir() do tmp_dir
            ckpt_path = joinpath(tmp_dir, "test_ckpt.jld2")
            test_atm = Dict{Symbol,Float64}(:H2O => 5.0e10, :CO => 2.0e10)
            test_esc = Dict{Symbol,Float64}(:H2O => 1.0e9, :CO => 4.0e9)
            test_XH2O = [1.5, 1.8]
            test_XC = [400.0, 500.0]
            test_XN = [40.0, 50.0]
            test_XS = [900.0, 1100.0]

            JLD2.jldsave(
                ckpt_path;
                M_atm_species=test_atm,
                M_escaped_species=test_esc,
                XH2Om=test_XH2O,
                XCm=test_XC,
                XNm=test_XN,
                XSm=test_XS,
            )

            loaded = load_state(ckpt_path)
            @test loaded["M_atm_species"][:H2O] ≈ 5.0e10 rtol=1e-12
            @test loaded["M_atm_species"][:CO] ≈ 2.0e10 rtol=1e-12
            @test loaded["M_escaped_species"][:H2O] ≈ 1.0e9 rtol=1e-12
            @test loaded["M_escaped_species"][:CO] ≈ 4.0e9 rtol=1e-12
            @test loaded["XH2Om"] ≈ test_XH2O rtol=1e-12
            @test loaded["XCm"] ≈ test_XC rtol=1e-12
            @test loaded["XNm"] ≈ test_XN rtol=1e-12
            @test loaded["XSm"] ≈ test_XS rtol=1e-12
        end
    end
end
