using Test
using Erebus

isdefined(@__MODULE__, :RockWithMetalValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_with_metal.jl"))

isdefined(@__MODULE__, :RMV) || const RMV = RockWithMetalValidation

# Molar masses [g/mol], and densities of iron, troilite and dry silicate [kg/m^3]
const MIX_FE, MIX_S, MIX_FEO = 55.845, 32.06, 71.844
const MIX_RHO_FE, MIX_RHO_FES, MIX_RHO_SIL = 7874.0, 4830.0, 3300.0

"""
4 start rocks: free iron, FeS and FeO in wt% of the dry rock.

`all_iron` [wt%] and `free_iron` [mol/kg] are the sums over iron, FeS and FeO by hand, `melt` the
molten metal at 1313, 1400 and 1600 K [wt%] from Buono & Walker (2011), Eq. 1 and the lever rule.
"""
const ROCK_MIXES = (
    (; iron=0.0, sulfide=16.0, FeO=13.0, all_iron=20.27, free_iron=0.0, melt=nothing),
    (;
        iron=6.0,
        sulfide=12.0,
        FeO=10.0,
        all_iron=21.397,
        free_iron=1.0744,
        melt=(13.60, 14.38, 18.0),
    ),
    (;
        iron=12.0,
        sulfide=8.0,
        FeO=7.0,
        all_iron=22.523,
        free_iron=2.1488,
        melt=(9.07, 9.59, 12.61),
    ),
    (;
        iron=18.0,
        sulfide=3.0,
        FeO=4.0,
        all_iron=23.015,
        free_iron=3.2232,
        melt=(3.40, 3.59, 4.73),
    ),
)

"""
Body at rest whose rock holds the mix `mix`, with metal, redox state and decay heat of 60Fe.
"""
function mix_body_config(mix; X0=0.0, phi0=0.2, T0=300.0, flow=false, kwargs...)
    cfg = RMV.small_body_config(; X0, phi0, T0, reaction=false)
    return RMV.with_fields(
        cfg;
        thermodynamics=RMV.with_fields(cfg.thermodynamics; hr_fe=true),
        coreformation=CoreFormationConfig(; percolation_active=flow),
        rock_mix=RockMixConfig(;
            w_metal_iron=mix.iron, w_metal_sulfide=mix.sulfide, w_silicate_FeO=mix.FeO
        ),
        redox=RedoxConfig(; active=true),
        kwargs...,
    )
end

"""
Mass of the parts of the marker `m` per kg of its dry rock, from its metal share and sulfur.
"""
function mix_of_marker(markers, m)
    metal = markers.groups.metal
    w_S = metal.Xfe_S_m[m] * 1.0e-6
    sulfide = w_S * (MIX_FE + MIX_S) / MIX_S
    v = metal.Xfe_bulk[m]
    rho = 1.0 / ((1.0 - sulfide) / MIX_RHO_FE + sulfide / MIX_RHO_FES)
    metal_mass, silicate_mass = v * rho, (1.0 - v) * MIX_RHO_SIL
    w = metal_mass / (metal_mass + silicate_mass)
    redox = markers.groups.redox
    oxide = (redox.nFe2_m[m] + redox.nFe3_m[m]) * MIX_FEO * 1.0e-3
    iron_atoms =
        w * (1.0 - w_S) + (redox.nFe2_m[m] + redox.nFe3_m[m]) * MIX_FE * 1.0e-3
    return (;
        iron=100.0 * w * (1.0 - sulfide),
        sulfide=100.0 * w * sulfide,
        FeO=100.0 * oxide,
        all_iron=100.0 * iron_atoms,
        free_iron=redox.nFe0_m[m],
    )
end

"""
Properties of the marker `m` with porosity `phi` at `T` [K]; the metal keeps its share and sulfur.
"""
function mix_marker_properties(markers, m, phi, T; kwargs...)
    metal = markers.groups.metal
    return RMV.marker_properties(
        metal.Xfe_bulk[m],
        0.0,
        phi,
        T;
        rock_mix_active=true,
        Xfe_S_m=[metal.Xfe_S_m[m]],
        metal_density_mode_val=:sanloup2000,
        kwargs...,
    )
end

@testset "F1: the rock holds its iron, FeS and FeO, $(mix.iron) + $(mix.sulfide) wt%" for mix in
                                                                                         ROCK_MIXES
    s = RMV.body_state(mix_body_config(mix))
    rock = findall(<(3), s.state.markers.core.tm)
    @test length(rock) > 100
    for m in (first(rock), rock[end ÷ 2], last(rock))
        held = mix_of_marker(s.state.markers, m)
        @test isapprox(held.iron, mix.iron; atol=1.0e-9)
        @test isapprox(held.sulfide, mix.sulfide; rtol=1.0e-10)
        @test isapprox(held.FeO, mix.FeO; rtol=1.0e-10)
        @test isapprox(held.all_iron, mix.all_iron; atol=6.0e-4)
        # The iron of FeS is no metal: with it the default rock would hold 3.6 mol/kg
        @test isapprox(held.free_iron, mix.free_iron; atol=6.0e-5)
        @test isapprox(held.free_iron, mix.iron * 10.0 / MIX_FE; atol=1.0e-9)
    end
end

"""
Share of the metal in the dry solid by volume, and density of the solid [kg/m^3], by hand.
"""
function mix_solid_by_hand(mix)
    v = (mix.iron / MIX_RHO_FE, mix.sulfide / MIX_RHO_FES)
    v_all = sum(v) + (100.0 - mix.iron - mix.sulfide) / MIX_RHO_SIL
    return (; share=sum(v) / v_all, rho=100.0 / v_all)
end

@testset "F2: density and heat capacity of the rock, $(mix.iron) + $(mix.sulfide) wt%" for (
    mix, rho_rock
) in zip(
    ROCK_MIXES, (3476.18, 3559.36, 3646.61, 3724.88)
)
    s = RMV.body_state(mix_body_config(mix; phi0=0.2))
    markers, cfg = s.state.markers, s.cfg
    m = findfirst(<(3), markers.core.tm)
    hand = mix_solid_by_hand(mix)
    @test isapprox(hand.rho, rho_rock; atol=6.0e-3)
    @test isapprox(markers.groups.metal.Xfe_bulk[m], hand.share; rtol=1.0e-10)
    phi = 1.0e-6
    # The numbers of the rock with an empty share of pores, from 2 porosities
    solid(name) =
        let at(p) = getfield(mix_marker_properties(markers, m, p, 300.0), name)
            (at(phi) - phi * (at(2.0 * phi) - at(phi)) / phi)
        end
    @test isapprox(solid(:rho), hand.rho; rtol=1.0e-9)
    rhocp = (1.0 - hand.share) * RMV.CP_SILICATE + hand.share * RMV.CP_METAL
    @test isapprox(solid(:rhocp), rhocp; rtol=1.0e-9)
    # FeS with the density of iron makes the rock 1 to 5 % heavier
    wrong = 100.0 / (
        (mix.iron + mix.sulfide) / MIX_RHO_FE +
        (100.0 - mix.iron - mix.sulfide) / MIX_RHO_SIL
    )
    @test wrong > 1.01 * solid(:rho)
    # The start pressure in the middle weighs this rock with its pores
    core, geometry = markers.core, cfg.geometry
    r2 = (core.xm[m] - geometry.xcenter)^2 + (core.ym[m] - geometry.ycenter)^2
    c = geometry.gravity_mode === :enclosed_mass ? 2.0 / 3.0 : 1.0
    p_rock =
        c * pi * Erebus.G_GRAV * (hand.rho * (1.0 - core.phim[m]))^2 *
        (geometry.rplanet^2 - r2)
    p_out = max(geometry.psurface, cfg.disk.p_amb_disk)
    @test isapprox(core.pfm0[m] - p_out, p_rock; rtol=1.0e-9)
end

@testset "F3: molten metal of the rock, $(mix.iron) + $(mix.sulfide) wt%" for mix in
                                                                                ROCK_MIXES[2:4]
    w_metal = mix.iron + mix.sulfide
    w_S = mix.sulfide * MIX_S / (MIX_FE + MIX_S) / w_metal
    melt(T) = w_metal * iron_sulfide_melt(T, w_S).F
    # No melt below the eutectic temperature
    @test iszero(melt(1200.0)) && iszero(melt(1262.9))
    # The heat of the eutectic part spreads over 50 K, and from 1313 K on the diagram holds
    for (T, expected) in zip((1313.0, 1400.0, 1600.0), mix.melt)
        @test isapprox(melt(T), expected; atol=6.0e-3)
    end
    # The interval of 50 K for all metal would melt the whole metal at 1313 K
    @test melt(1313.0) < 0.8 * w_metal
    # A eutectic with 31 wt% S melts 0.6 % more of the metal phase per % of sulfur
    @test abs(100.0 * mix.sulfide * MIX_S / (MIX_FE + MIX_S) / 31.0 - melt(1263.0 + 50.0)) >
        0.1
    # All metal is molten where Eq. 1 of Buono & Walker (2011) gives the liquidus
    T_all = iron_sulfide_liquidus(w_S)
    @test isapprox(melt(T_all + 1.0e-6), w_metal; rtol=1.0e-9)
    @test melt(T_all - 5.0) < w_metal * (1.0 - 1.0e-3)
end

@testset "Melting of iron with sulfide, in the whole range of sulfur" begin
    w_FeS = MIX_S / (MIX_FE + MIX_S)
    T = 1200.0:0.5:1900.0
    for w_S in (0.0, 1.0e-6, 0.004, 0.0204, 0.0521, 0.1459, 0.243, 0.33, 0.331, 0.35, 0.36, w_FeS)
        melts = [iron_sulfide_melt(t, w_S) for t in T]
        F = [melt.F for melt in melts]
        @test iszero(first(F)) && isapprox(last(F), 1.0; rtol=1.0e-12)
        @test all(>=(-1.0e-14), diff(F))
        # A step of 1 K melts at most 3 % of the metal, so no heat of fusion is missed
        @test maximum(diff(F)) / step(T) < 0.03
        # Melt and solid share the sulfur: neither holds less than none nor more than FeS
        @test all(melt -> melt.F * melt.w_S <= w_S + 1.0e-14, melts)
        @test all(melt -> melt.F * (w_FeS - melt.w_S) <= w_FeS - w_S + 1.0e-14, melts)
        # The slope is the derivative of the melt share
        slope = [melt.dF_dT for melt in melts]
        @test isapprox(sum(slope) * step(T), 1.0; atol=0.02)
    end
    @test_throws DomainError iron_sulfide_melt(-1.0, 0.1)
    @test_throws DomainError iron_sulfide_melt(NaN, 0.1)
    @test_throws DomainError iron_sulfide_melt(1300.0, -0.01)
    @test_throws DomainError iron_sulfide_melt(1300.0, 0.37)
    @test_throws DomainError iron_sulfide_melt(1300.0, NaN)
    @test_throws DomainError iron_sulfide_melt(1300.0, 0.1; dT_metal=0.0)
end

@testset "The heat of fusion of the metal is taken once, $(mix.iron) + $(mix.sulfide) wt%" for mix in
                                                                                               ROCK_MIXES
    s = RMV.body_state(mix_body_config(mix))
    m = findfirst(<(3), s.state.markers.core.tm)
    hand = mix_solid_by_hand(mix)
    at(T; latent) =
        mix_marker_properties(s.state.markers, m, 1.0e-6, T; L_metal_val=latent)
    dT = 0.5
    heat = sum(
        at(T; latent=2.7e5).rhocp - at(T; latent=0.0).rhocp for T in 1250.0:dT:1880.0
    )
    metal_mass = hand.rho * (mix.iron + mix.sulfide) / 100.0
    @test isapprox(heat * dT, metal_mass * 2.7e5; rtol=0.01)
    # The molten part of the metal holds the mass of melt of the diagram
    metal = s.state.markers.groups.metal
    w_S = metal.Xfe_S_m[m] * 1.0e-6
    for T in (1300.0, 1400.0, 1600.0)
        melt = iron_sulfide_melt(T, w_S)
        molten = mix_marker_properties(
            s.state.markers, m, 1.0e-6, T; coreformation_active=true
        ).Xfem
        @test isapprox(
            molten * metal_phase_density(melt.w_S), metal_mass * melt.F; rtol=1.0e-9, atol=1.0e-9
        )
        @test molten <= hand.share * (1.0 + 1.0e-12)
    end
end

@testset "F3b: pure FeS melts at its own melting point" begin
    w_FeS = MIX_S / (MIX_FE + MIX_S)
    # 1463 K: melting point of FeS (NIST-JANAF table Fe-025)
    @test iszero(iron_sulfide_melt(1455.0, w_FeS).F)
    @test iszero(iron_sulfide_melt(1463.0, w_FeS).F)
    @test isapprox(iron_sulfide_melt(1488.0, w_FeS).F, 0.5; rtol=1.0e-9)
    @test isapprox(iron_sulfide_melt(1513.0, w_FeS).F, 1.0; rtol=1.0e-12)
    # The eutectic temperature holds only when iron is there too
    @test iron_sulfide_melt(1455.0, w_FeS - 0.01).F > 0.9
    # Pure iron melts at 1808.9 K, the liquidus without sulfur
    @test iszero(iron_sulfide_melt(1808.0, 0.0).F)
    @test isapprox(iron_sulfide_melt(1859.0, 0.0).F, 1.0; rtol=1.0e-12)
    @test isapprox(iron_sulfide_liquidus(0.0), 1808.9; rtol=1.0e-12)
    @test isapprox(iron_sulfide_liquidus(w_FeS), 1463.0; rtol=1.0e-12)
end

@testset "F5: a metal share by volume gives the rock with a eutectic metal" begin
    cfg = RMV.metal_body_config(;
        x=0.2, flow=true, X0=0.0, phi0=0.05, T0=1235.0, heating=true
    )
    cfg = RMV.with_fields(
        cfg;
        redox=RedoxConfig(; active=true),
        coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=0.2),
    )
    @test !Erebus.has_rock_mix(cfg)
    s = RMV.body_state(cfg)
    foreach(_ -> RMV.body_step!(s, 3.15e10), 1:3)
    markers = s.state.markers
    rock = findall(<(3), markers.core.tm)
    metal, redox, core = markers.groups.metal, markers.groups.redox, markers.core
    # Values of 3 steps with the metal of 31 wt% S, 5450 kg/m^3 and an interval of 50 K
    expected = (
        (metal.Xfe_bulk, 158.7122009212555),
        (metal.Xfem, 72.90434056179177),
        (core.rhototalm, 2.322390746342427e6),
        (core.rhocptotalm, 6.586102605323956e9),
        (core.hrtotalm, 0.1621822952674261),
        (core.tkm, 767859.1328208512),
        (redox.nFe0_m, 3746.3292854755246),
        (redox.nFe2_m, 871.7883385404742),
    )
    for (values, total) in expected
        @test isapprox(sum(values[rock]), total; rtol=1.0e-9)
    end
    @test isapprox(extrema(metal.Xfe_bulk[rock])[1], 0.13671607329151642; rtol=1.0e-9)
    @test all(iszero, metal.Xfe_S_m)
end

@testset "Inputs of the metal mix" begin
    percolating(; kwargs...) = CoreFormationConfig(; percolation_active=true, kwargs...)
    valid(; coreformation=percolating(), kwargs...) = validate_config(
        SimulationConfig(; coreformation, rock_mix=RockMixConfig(; kwargs...))
    )
    @testset "accepted" begin
        # Without an input the rock holds 12 wt% iron, 8 wt% FeS and 7 wt% FeO
        cfg = SimulationConfig(; coreformation=percolating())
        @test Erebus.has_rock_mix(cfg)
        given = SimulationConfig(;
            coreformation=percolating(),
            rock_mix=RockMixConfig(;
                w_metal_iron=12.0, w_metal_sulfide=8.0, w_silicate_FeO=7.0
            ),
        )
        for name in fieldnames(typeof(Erebus.start_rock(cfg)))
            @test isapprox(
                getfield(Erebus.start_rock(cfg), name),
                getfield(Erebus.start_rock(given), name);
                rtol=1.0e-14,
            )
        end
        # The FeO of the silicate follows the iron when it is not given
        for mix in ROCK_MIXES
            cfg = SimulationConfig(;
                coreformation=percolating(),
                rock_mix=RockMixConfig(;
                    w_metal_iron=mix.iron, w_metal_sulfide=mix.sulfide
                ),
            )
            silicate = 1.0 - (mix.iron + mix.sulfide) / 100.0
            held = Erebus.start_rock(cfg).w_FeO_silicate
            @test isapprox(held * silicate * 100.0, mix.FeO; rtol=1.0e-12)
        end
        @test valid(; w_metal_iron=0.0, w_metal_sulfide=0.0) === nothing
        @test valid(; w_metal_iron=0.0, w_metal_sulfide=16.0) === nothing
        @test valid(; w_metal_iron=18.0, w_metal_sulfide=0.0) === nothing
    end
    @testset "refused: $(NamedTuple(bad))" for bad in (
        (; w_metal_iron=-1.0, w_metal_sulfide=8.0),
        (; w_metal_iron=12.0, w_metal_sulfide=-1.0e-9),
        (; w_metal_iron=Inf, w_metal_sulfide=8.0),
        (; w_metal_iron=101.0, w_metal_sulfide=0.0),
        (; w_metal_iron=60.0, w_metal_sulfide=50.0),
        # 1 of the 2 inputs of the metal without the other
        (; w_metal_iron=12.0),
        (; w_metal_sulfide=8.0),
        # More FeO than silicate
        (; w_metal_iron=12.0, w_metal_sulfide=8.0, w_silicate_FeO=81.0),
        (; w_metal_iron=12.0, w_metal_sulfide=8.0, w_silicate_FeO=-0.1),
        # More metal than the packing of the metal flow allows
        (; w_metal_iron=85.0, w_metal_sulfide=0.0),
    )
        @test_throws ArgumentError valid(; bad...)
        @test_throws "rock_mix" valid(; bad...)
    end
    @testset "refused: the metal share by volume together with the mix, $(key)" for (
        key, value
    ) in (
        (:Xfe_bulk, 0.2),
        (:sulfur_fraction, 0.25),
        (:T_eutectic, 1200.0),
        (:rho_metal, 5500.0),
        (:rho_metal_solid, 5800.0),
    )
        both = percolating(; key => value)
        @test_throws ArgumentError valid(;
            coreformation=both, w_metal_iron=12.0, w_metal_sulfide=8.0
        )
        @test_throws string(key) valid(;
            coreformation=both, w_metal_iron=12.0, w_metal_sulfide=8.0
        )
    end
    @testset "a file with a wrong type or both inputs" begin
        load(text) = mktempdir() do dir
            path = joinpath(dir, "mix.toml")
            write(path, text)
            return load_config(path)
        end
        flow = "[coreformation]\npercolation_active = true\n"
        mix = "[rock_mix]\nw_metal_iron = 6.0\nw_metal_sulfide = 12.0\n"
        rock = Erebus.start_rock(load(flow * mix))
        @test isapprox(rock.w_metal, 0.18; rtol=1.0e-12)
        @test isapprox(rock.w_S, 0.12 * MIX_S / (MIX_FE + MIX_S) / 0.18; rtol=1.0e-6)
        @test_throws ArgumentError load(flow * "Xfe_bulk = 0.2\n" * mix)
        @test_throws Exception load(flow * "[rock_mix]\nw_metal_iron = true\nw_metal_sulfide = 8.0\n")
        @test_throws Exception load(flow * "[rock_mix]\nw_metal_iron = \"12\"\nw_metal_sulfide = 8.0\n")
        @test_throws Exception load(flow * "[rock_mix]\nw_iron = 12.0\n")
        # A configuration written to a file and read again gives the same rock
        cfg = load(flow * mix)
        again = Erebus.start_rock(
            mktempdir() do dir
                path = joinpath(dir, "copy.toml")
                save_config(path, cfg)
                return load_config(path)
            end,
        )
        @test isapprox(again.share, rock.share; rtol=1.0e-14)
        @test isapprox(again.w_S, rock.w_S; rtol=1.0e-14)
    end
end
