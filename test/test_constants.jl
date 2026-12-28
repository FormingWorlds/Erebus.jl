# Pinning tests for canonical physical constants in Erebus.jl.
# Pinned to CODATA 2018 exact definitions and IUPAC 2013 standard atomic weights.

using Test
using Erebus

@testset "Canonical Constants Pinning (CODATA 2018 / IUPAC 2013)" begin
    @testset "Universal Gas Constant R_GAS" begin
        # CODATA 2018 exact definition: N_A * k_B = 8.31446261815324 J/(mol*K)
        codata_r_gas = 8.31446261815324
        @test isapprox(Erebus.R_GAS, codata_r_gas; atol=0.0, rtol=1e-15)
        @test isapprox(
            Erebus.R_GAS,
            Erebus.AVOGADRO_CONSTANT * Erebus.BOLTZMANN_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test Erebus.RG === Erebus.R_GAS
        @test Erebus.K_BOLTZMANN === Erebus.BOLTZMANN_CONSTANT
    end

    @testset "Julian Year Length SECONDS_PER_YEAR" begin
        # Standard Julian year: 365.25 days * 86,400 s/day = 31,557,600.0 s
        iau_seconds_per_year = 31_557_600.0
        @test isapprox(Erebus.SECONDS_PER_YEAR, iau_seconds_per_year; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.SECONDS_PER_YEAR, 365.25 * 86_400.0; atol=0.0, rtol=1e-15)
        @test Erebus.SEC_PER_YEAR === Erebus.SECONDS_PER_YEAR
    end

    @testset "Astronomical and Particle Constants" begin
        @test isapprox(Erebus.AU_METERS, 1.495978707e11; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_SUN_KG, 1.98847e30; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.BOLTZMANN_CONSTANT, 1.380649e-23; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.AVOGADRO_CONSTANT, 6.02214076e23; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.ATOMIC_MASS_UNIT, 1.66053906660e-27; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_PROTON, 1.67262192e-27; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.GRAVITATIONAL_CONSTANT, 6.67430e-11; atol=0.0, rtol=1e-15)
        @test Erebus.G_GRAV === Erebus.GRAVITATIONAL_CONSTANT
    end

    @testset "Elemental Atomic Weights [kg/mol] (IUPAC 2013)" begin
        @test isapprox(Erebus.M_H, 0.001008; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_C, 0.012011; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_N, 0.014007; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_O, 0.015999; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_S, 0.03206; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_Fe, 0.055845; atol=0.0, rtol=1e-15)
    end

    @testset "Compound Species Stoichiometric Invariants" begin
        # Invariant relations: M_compound == sum(nu_i * M_i)
        @test isapprox(Erebus.M_H2O, 2.0 * Erebus.M_H + Erebus.M_O; atol=0.0, rtol=1e-15)
        @test Erebus.MH₂O === Erebus.M_H2O
        @test Erebus.MH2O === Erebus.M_H2O

        @test isapprox(Erebus.M_CO, Erebus.M_C + Erebus.M_O; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_CO2, Erebus.M_C + 2.0 * Erebus.M_O; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_CH4, Erebus.M_C + 4.0 * Erebus.M_H; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_N2, 2.0 * Erebus.M_N; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_NH3, Erebus.M_N + 3.0 * Erebus.M_H; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_H2S, 2.0 * Erebus.M_H + Erebus.M_S; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_S2, 2.0 * Erebus.M_S; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_SO2, Erebus.M_S + 2.0 * Erebus.M_O; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.M_FeS, Erebus.M_Fe + Erebus.M_S; atol=0.0, rtol=1e-15)
    end

    @testset "Species AMU Dictionary Consistency" begin
        # Derived from M_* * 1000.0 to prevent dual tables
        @test isapprox(Erebus.SPECIES_AMU[:H], Erebus.M_H * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.SPECIES_AMU[:C], Erebus.M_C * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.SPECIES_AMU[:N], Erebus.M_N * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.SPECIES_AMU[:O], Erebus.M_O * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.SPECIES_AMU[:S], Erebus.M_S * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(Erebus.SPECIES_AMU[:Fe], Erebus.M_Fe * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(
            Erebus.SPECIES_AMU[:H2O], Erebus.M_H2O * 1000.0; atol=0.0, rtol=1e-15
        )
        @test isapprox(Erebus.SPECIES_AMU[:CO], Erebus.M_CO * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(
            Erebus.SPECIES_AMU[:CO2], Erebus.M_CO2 * 1000.0; atol=0.0, rtol=1e-15
        )
        @test isapprox(
            Erebus.SPECIES_AMU[:CH4], Erebus.M_CH4 * 1000.0; atol=0.0, rtol=1e-15
        )
        @test isapprox(Erebus.SPECIES_AMU[:N2], Erebus.M_N2 * 1000.0; atol=0.0, rtol=1e-15)
        @test isapprox(
            Erebus.SPECIES_AMU[:NH3], Erebus.M_NH3 * 1000.0; atol=0.0, rtol=1e-15
        )
        @test isapprox(
            Erebus.SPECIES_AMU[:H2S], Erebus.M_H2S * 1000.0; atol=0.0, rtol=1e-15
        )
        @test isapprox(
            Erebus.SPECIES_AMU[:SO2], Erebus.M_SO2 * 1000.0; atol=0.0, rtol=1e-15
        )
        @test isapprox(Erebus.SPECIES_AMU[:S2], Erebus.M_S2 * 1000.0; atol=0.0, rtol=1e-15)
    end

    @testset "Atmospheric Escape Species Masses" begin
        @test isapprox(
            Erebus.MASS_H2O_KG,
            Erebus.M_H2O / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test isapprox(
            Erebus.MASS_H2_KG,
            (2.0 * Erebus.M_H) / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test isapprox(
            Erebus.MASS_N2_KG, Erebus.M_N2 / Erebus.AVOGADRO_CONSTANT; atol=0.0, rtol=1e-15
        )
        @test isapprox(
            Erebus.MASS_NH3_KG,
            Erebus.M_NH3 / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test isapprox(
            Erebus.MASS_CO_KG, Erebus.M_CO / Erebus.AVOGADRO_CONSTANT; atol=0.0, rtol=1e-15
        )
        @test isapprox(
            Erebus.MASS_CO2_KG,
            Erebus.M_CO2 / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test isapprox(
            Erebus.MASS_CH4_KG,
            Erebus.M_CH4 / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test isapprox(
            Erebus.MASS_H2S_KG,
            Erebus.M_H2S / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
        @test isapprox(
            Erebus.MASS_S2_KG, Erebus.M_S2 / Erebus.AVOGADRO_CONSTANT; atol=0.0, rtol=1e-15
        )
        @test isapprox(
            Erebus.MASS_SO2_KG,
            Erebus.M_SO2 / Erebus.AVOGADRO_CONSTANT;
            atol=0.0,
            rtol=1e-15,
        )
    end

    @testset "Radionuclide 60Fe Constants and Literature Anchors" begin
        # Literature constants from Tang & Dauphas (2012) [DOI: 10.1016/j.epsl.2012.10.011]
        # 60Fe half life: 2.62 Myr; decay energy: 4.34e-13 J (2.71 MeV)
        # Reference CI chondrite Fe mass fraction: 18.2 wt% (0.182 kg Fe / kg bulk rock)
        # 56Fe atoms per kg bulk rock: f_fe = 0.182 * N_A / M_Fe ≈ 1.957e24 atoms/kg
        # Canonical initial 60Fe/56Fe ratio: 1.15e-8
        t_half_fe_lit = 2.62e6 * 31_540_000.0
        tau_fe_lit = t_half_fe_lit / log(2.0)
        E_fe_lit = 4.34e-13
        f_fe_lit = 1.957e24
        ratio_fe_lit = 1.15e-8

        Q0_expected = (f_fe_lit * ratio_fe_lit * E_fe_lit) / tau_fe_lit
        Q0_actual = Erebus.Q_radiogenic(
            Erebus.f_fe, Erebus.ratio_fe, Erebus.E_fe, Erebus.tau_fe, 0.0
        )
        @test isapprox(Erebus.ratio_fe, ratio_fe_lit; rtol=1e-12)
        @test isapprox(Erebus.X_FE_REF_CHONDRITE, 0.182; rtol=1e-12)
        @test isapprox(Q0_actual, Q0_expected; rtol=1e-3)
    end

    @testset "Dead Switch and Mutable Global Removal" begin
        # tmsolidphase is removed from constants.jl in favor of cfg.thermodynamics.tmsolidphase
        @test !isdefined(Erebus, :tmsolidphase)
        # Sxo_T, To_T, Ea_T are removed from constants.jl in favor of ReactionConfig
        @test !isdefined(Erebus, :Sxo_T)
        @test !isdefined(Erebus, :To_T)
        @test !isdefined(Erebus, :Ea_T)
    end
end

@testset "Gas reaction quotients at one bar against NIST-JANAF" begin
    # log10 Kf from H-064, C-067, C-093, C-095, O-034, H-080, H-083 and S-012.
    # T [K] and reaction log10 K in product order. Both sulfur reactions use half an S2.
    rows = (
        (700.0, 15.582, 16.557, 23.187, 3.577, -2.029, 4.140),
        (1000.0, 10.060, 10.218, 15.081, -1.419, -3.234, 2.141),
        (1400.0, 6.346, 6.010, 9.683, -4.807, -4.064, 0.792),
        (2000.0, 3.540, 2.881, 5.639, -7.346, -4.687, -0.223),
    )
    species = (:H2O, :CO2, :SO2, :CH4, :NH3, :H2S)
    for row in rows
        T = first(row)
        gas = solve_chnos_speciation(1.0e5, T, -2.0; graphite_saturation=false)
        @test all(p -> isfinite(p) && p > 0.0, gas)
        @test isapprox(sum(values(gas)), 1.0e5; rtol=1.0e-10)
        h, w, co, co2, ch4, n, nh3, h2s, s, so2 = log10.(values(gas) ./ 1.0e5)
        o = compute_iron_wustite_fO2(T; delta_IW=-2.0)
        quotients = (
            w - h - o / 2,
            co2 - co - o / 2,
            so2 - s / 2 - o,
            ch4 + w - co - 3h,
            nh3 - n / 2 - 1.5h,
            h2s - s / 2 - h,
        )
        checks = zip(species, quotients, Base.tail(row))
        @testset "$product at $T K" for (product, actual, target) in checks
            @test isfinite(actual)
            @test isapprox(actual, target; atol=0.05, rtol=0.0)
        end
    end
    for bad in (0.0, -1.0, Inf, NaN)
        @test_throws DomainError solve_chnos_speciation(1.0e5, bad, -2.0)
    end
end

@testset "Gas reactions require a known product and a physical temperature" begin
    @test_throws ArgumentError Erebus.log10_gas_constant(:unknown, 1000.0)
    for T in (0.0, -1.0, NaN, Inf)
        @test_throws DomainError Erebus.log10_gas_constant(:CO2, T)
    end
end

@testset "Gas reaction constants at the limits of the temperature range" begin
    for species in (:H2O, :CO2, :SO2, :CH4, :NH3, :H2S)
        low = log10_gas_constant(species, 300.0)
        high = log10_gas_constant(species, 2400.0)
        @test isapprox(log10_gas_constant(species, 200.0), low; atol=1e-12, rtol=0.0)
        @test isapprox(log10_gas_constant(species, 2500.0), high; atol=1e-12, rtol=0.0)
    end
end
