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
