using Test
using Random
using Erebus

isdefined(@__MODULE__, :RockMixValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_mix.jl"))
using .RockMixValidation:
    MIX_FE,
    MIX_FEO,
    MIX_RHO_FE,
    MIX_RHO_FES,
    MIX_RHO_SIL,
    MIX_S,
    ROCK_MIXES,
    mix_body_config,
    mix_flow!,
    mix_marker_properties,
    mix_metal_parts,
    mix_of_marker,
    mix_solid_by_hand

isdefined(@__MODULE__, :RMV) || const RMV = RockMixValidation.RMV

# Rock whose markers have an array for each form of carbon, without any reaction of carbon
const CARBON_ROCK = (;
    refractory=RefractoryConfig(; active=true, kinetics_active=false),
    volatiles=VolatilesConfig(; active=true),
    melting=MeltingConfig(; active=true),
)

"""Give the markers of `mask` the same amount of each form of carbon, and the others none."""
function fill_carbon!(groups, mask)
    (; metal, hcnspo, volatiles, redox) = groups
    metal.Xfe_C_m .= 250.0 .* mask
    volatiles.XCm .= 125.0 .* mask
    volatiles.X_graphite_m .= 0.003 .* mask
    hcnspo.X_refr_C_m .= 0.002 .* mask
    redox.nC_graphite_m .= 0.04 .* mask
    redox.nCO_m .= 0.01 .* mask
    redox.nCO2_m .= 0.03 .* mask
    redox.nCH4_m .= 0.02 .* mask
    return nothing
end

@testset "The rock holds its iron, FeS and FeO, $(mix.iron) + $(mix.sulfide) wt%" for mix in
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
        # The iron of FeS is no metal: with it the default rock would hold 3.1 mol/kg
        @test isapprox(held.free_iron, mix.free_iron; atol=6.0e-5)
        @test isapprox(held.free_iron, mix.iron * 10.0 / MIX_FE; atol=1.0e-9)
    end
end

@testset "Density and heat capacity of the rock, $(mix.iron) + $(mix.sulfide) wt%" for (
    mix, rho_rock
) in zip(
    ROCK_MIXES, (3476.18, 3559.36, 3646.61, 3724.88)
)
    s = RMV.body_state(mix_body_config(mix; phi0=0.2))
    markers, cfg = s.state.markers, s.cfg
    m = findfirst(<(3), markers.core.tm)
    hand = mix_solid_by_hand(mix)
    @test isapprox(hand.rho, rho_rock; atol=6.0e-3)
    (; metal) = markers.groups
    @test isapprox(metal.Xfe_bulk[m], hand.share; rtol=1.0e-10)
    parts = mix_metal_parts((; Xfe_S_m=[metal.Xfe_S_m[m]]), [1.0])
    @test isapprox(
        Erebus.sulfide_volume_share(metal.Xfe_S_m[m] * 1.0e-6),
        only(parts.sulfide);
        rtol=1.0e-12,
    )
    sulfur = Erebus._sulfur_ppm(only(parts.sulfide), true)
    @test isapprox(sulfur, metal.Xfe_S_m[m]; rtol=1.0e-12)
    rho_metal, free_iron = Erebus._metal_of_marker(NaN, metal.Xfe_S_m, m)
    @test isapprox(rho_metal, only(parts.mass); rtol=1.0e-12)
    @test isapprox(free_iron, mix.iron / (mix.iron + mix.sulfide); atol=1.0e-12)
    phi = 1.0e-6
    # The numbers of the rock with an empty share of pores, from 2 porosities
    solid(name) =
        let at(p) = getfield(mix_marker_properties(markers, m, p, 300.0), name)
            (at(phi) - phi * (at(2.0 * phi) - at(phi)) / phi)
        end
    @test isapprox(solid(:rho), hand.rho; rtol=1.0e-9)
    rhocp = (1.0 - hand.share) * RMV.CP_SILICATE + hand.share * RMV.CP_METAL
    @test isapprox(solid(:rhocp), rhocp; rtol=1.0e-9)
    # FeS with the density of iron makes the rock 0.9 to 5 % heavier
    wrong =
        100.0 / (
            (mix.iron + mix.sulfide) / MIX_RHO_FE +
            (100.0 - mix.iron - mix.sulfide) / MIX_RHO_SIL
        )
    @test wrong > 1.008 * solid(:rho)
    # The start pressure in the middle weighs this rock with its pores
    core, geometry = markers.core, cfg.geometry
    r2 = (core.xm[m] - geometry.xcenter)^2 + (core.ym[m] - geometry.ycenter)^2
    c = geometry.gravity_mode === :enclosed_mass ? 2.0 / 3.0 : 1.0
    p_rock =
        c *
        pi *
        Erebus.G_GRAV *
        (hand.rho * (1.0 - core.phim[m]))^2 *
        (geometry.rplanet^2 - r2)
    p_out = max(geometry.psurface, cfg.disk.p_amb_disk)
    @test isapprox(core.pfm0[m] - p_out, p_rock; rtol=1.0e-9)
end

@testset "Solid FeS in the tiled and buffered density grids" begin
    base = mix_body_config(ROCK_MIXES[1]; T0=1400.0, phi0=0.05, flow=true)
    grids = map((:tiled, :buffered, :serial)) do mode
        solver = RMV.with_fields(base.solver; p2m_mode=mode === :tiled ? :tiled : :buffered)
        (; state, coords, cfg, ws) = RMV.body_state(RMV.with_fields(base; solver))
        metal = state.markers.groups.metal
        rock = state.markers.core.tm .< 3
        @test count(rock) > 100 && minimum(metal.Xfe_bulk[rock]) > 0.1
        metal.Xfem[rock] .= 0.5
        Erebus.interpolate_markers_to_grid!(
            state,
            coords,
            cfg;
            p2m_workspace=ws.p2m,
            thread_buffers=if mode === :buffered
                Erebus.allocate_thread_interpolation_buffers(2, coords)
            else
                nothing
            end,
            interp_arrays=ws.interp_arrays,
            rock_sums=ws.rock_sums,
        )
        # At 1400 K pure FeS is solid, while an alloy given by volume is molten.
        @test all(iszero, metal.Xfem[rock])
        # A cell in the rock has the density of its markers, with FeS at 4830 kg/m3.
        m = findfirst(rock)
        rho =
            mix_marker_properties(state.markers, m, state.markers.core.phim[m], 1400.0).rho
        @test isapprox(maximum(state.grids.RHO), rho; rtol=1.0e-9)
        state.grids.RHO
    end
    @test isapprox(grids[1], grids[2]; rtol=1.0e-12)
    @test isapprox(grids[1], grids[3]; rtol=1.0e-12)
end

@testset "Water exchange in rock with FeS at $T K" for (T, X0, phi0, limit) in (
    (400.0, 0.3, 0.4, 0.9), (800.0, 1.0, 0.1, 0.2)
)
    mix = ROCK_MIXES[1]
    base = mix_body_config(mix; X0, phi0, T0=T)
    cfg = RMV.with_fields(
        base;
        reaction=RMV.with_fields(base.reaction; active=true),
        poroelasticity=RMV.with_fields(base.poroelasticity; phimax=limit),
    )
    (; state, coords, ws) = RMV.body_state(cfg)
    core = state.markers.core
    state.grids.tk2 .= T
    state.grids.pf .= 1.0e5
    state.timestep = 2
    state.dt = 1.0e13
    Erebus._step_thermochemical_reaction!(state, coords, cfg, ws, 1)
    rock = core.tm .< 3
    X, phi = first(core.XWsolidm[rock]), first(core.phinewm[rock])
    @test all(isapprox.(core.XWsolidm[rock], X; atol=1.0e-10))
    @test all(isapprox.(core.phinewm[rock], phi; atol=1.0e-10))
    share = mix_solid_by_hand(mix).share
    a, b = RMV.parts(share, X0, phi0), RMV.parts(share, X, phi)
    water = state.grids.DQPF[argmax(abs.(state.grids.DQPF))] * state.dt
    if T < 500.0
        @test X > X0 + 0.1
        absorbed = a.n * (X - X0) * RMV.V_WATER
        @test isapprox(a.pores - b.pores, absorbed; rtol=1.0e-9)
        @test isapprox(-water * b.total, absorbed; rtol=1.0e-9)
    else
        # The porosity limit prevents the pores from holding all the released water.
        @test X < 0.5
        @test isapprox(phi, limit; rtol=1.0e-12)
        function released(rho)
            mass(p) = p.mass + p.metal * (rho - RMV.RHO_METAL)
            total(p) = mass(p) + p.pores * RMV.M_WATER / RMV.V_WATER
            return (mass(a) * total(b) / total(a) - mass(b)) / b.total
        end
        @test isapprox(
            water * RMV.M_WATER / RMV.V_WATER, released(MIX_RHO_FES); rtol=1.0e-9
        )
        @test !isapprox(released(RMV.RHO_METAL), released(MIX_RHO_FES); rtol=1.0e-5)
    end
end

@testset "Molten metal of the rock, $(mix.iron) + $(mix.sulfide) wt%" for mix in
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
    # A melt with the 31 wt% S of the metal share by volume would be 4 % more
    sulfur = 100.0 * mix.sulfide * MIX_S / (MIX_FE + MIX_S)
    @test !isapprox(melt(1313.0), sulfur / 31.0; rtol=0.03)
    # All metal is molten where Eq. 1 of Buono & Walker (2011) gives the liquidus
    T_all = iron_sulfide_liquidus(w_S)
    @test isapprox(melt(T_all + 1.0e-6), w_metal; rtol=1.0e-9)
    @test melt(T_all - 5.0) < w_metal * (1.0 - 1.0e-3)
end

@testset "Melting of iron with sulfide, in the whole range of sulfur" begin
    w_FeS = MIX_S / (MIX_FE + MIX_S)
    T = 1200.0:0.5:1900.0
    for w_S in
        (0.0, 1.0e-6, 0.004, 0.0204, 0.0521, 0.1459, 0.243, 0.33, 0.331, 0.35, 0.36, w_FeS)
        melts = [iron_sulfide_melt(t, w_S) for t in T]
        F = [melt.F for melt in melts]
        @test iszero(first(F)) && isapprox(last(F), 1.0; rtol=1.0e-12)
        @test all(>=(-1.0e-14), diff(F))
        # A step of 1 K melts at most 3 % of the metal, so no heat of fusion is missed
        @test maximum(diff(F)) / step(T) < 0.03
        # Melt and solid share the sulfur: neither holds less than none nor more than FeS
        @test all(melt -> melt.F * melt.w_S <= w_S + 1.0e-14, melts)
        @test all(melt -> melt.F * (w_FeS - melt.w_S) <= w_FeS - w_S + 1.0e-14, melts)
        # The slope is the derivative of the melt share, away from the kinks of the share
        slope = [melt.dF_dT for melt in melts]
        @test isapprox(sum(slope) * step(T), 1.0; atol=0.02)
        share(t) = iron_sulfide_melt(t, w_S).F
        inside = filter(1264.3:7.3:1870.0) do t
            left, right = (share(t) - share(t - 0.01), share(t + 0.01) - share(t))
            return isapprox(left, right; atol=1.0e-7)
        end
        @test length(inside) > 80
        found = [iron_sulfide_melt(t, w_S).dF_dT for t in inside]
        expected = [(share(t + 0.01) - share(t - 0.01)) / 0.02 for t in inside]
        @test all(isapprox.(found, expected; rtol=1.0e-4, atol=1.0e-9))
    end
    @test_throws DomainError iron_sulfide_melt(-1.0, 0.1)
    @test_throws DomainError iron_sulfide_melt(NaN, 0.1)
    @test_throws DomainError iron_sulfide_melt(1300.0, -0.01)
    @test_throws DomainError iron_sulfide_melt(1300.0, 0.37)
    @test_throws DomainError iron_sulfide_melt(1300.0, NaN)
    @test_throws DomainError iron_sulfide_melt(1300.0, 0.1; dT_metal=0.0)
    @test_throws DomainError iron_sulfide_melt(1300.0, 0.1; dT_metal=200.1)
end

@testset "Metal with more sulfur than the eutectic melts out of its FeS" begin
    # Lever rule between FeS and a straight liquidus from 33.0524 wt% sulfur at 1263 K to 1463 K
    @test isapprox(iron_sulfide_liquidus(0.35), 1376.934; atol=1.0e-3)
    for (T, F, w_S) in (
        (1320.0, 0.601859, 0.340268),
        (1350.0, 0.761645, 0.345396),
        (1370.0, 0.925440, 0.348815),
    )
        melt = iron_sulfide_melt(T, 0.35)
        @test isapprox(melt.F, F; atol=2.0e-6)
        @test isapprox(melt.w_S, w_S; atol=1.0e-6)
    end
    @test isapprox(iron_sulfide_melt(1377.0, 0.35).F, 1.0; rtol=1.0e-12)
end

@testset "1 melting reaction takes the interval $dT K" for dT in (20.0, 50.0, 100.0)
    # The default rock, 14.588 wt% sulfur in the metal: melt share of the diagram at 1288 K
    w_S = 0.40 * MIX_S / (MIX_FE + MIX_S)
    for part in (0.25, 0.5, 0.75, 1.0)
        T = 1263.0 + part * dT
        diagram = iron_sulfide_melt(T, w_S; dT_metal=1.0e-3).F
        @test isapprox(
            iron_sulfide_melt(T, w_S; dT_metal=dT).F, part * diagram; rtol=1.0e-9
        )
    end
    @test isapprox(iron_sulfide_melt(1288.0, w_S; dT_metal=20.0).F, 0.447147; atol=2.0e-6)
    for (T_m, w_pure) in ((1808.9, 0.0), (1463.0, MIX_S / (MIX_FE + MIX_S))),
        part in (0.25, 0.5, 0.75)

        melt = iron_sulfide_melt(T_m + part * dT, w_pure; dT_metal=dT)
        @test isapprox(melt.F, part; rtol=1.0e-9)
        @test isapprox(melt.dF_dT, 1.0 / dT; rtol=1.0e-9)
    end
end

@testset "The heat of fusion of the metal is taken once, $(mix.iron) + $(mix.sulfide) wt%" for mix in
                                                                                               ROCK_MIXES

    s = RMV.body_state(mix_body_config(mix))
    m = findfirst(<(3), s.state.markers.core.tm)
    hand = mix_solid_by_hand(mix)
    at(T; latent) = mix_marker_properties(s.state.markers, m, 1.0e-6, T; L_metal_val=latent)
    dT = 0.5
    heat = sum(
        at(T; latent=2.7e5).rhocp - at(T; latent=0.0).rhocp for T in 1250.0:dT:1880.0
    )
    metal_mass = hand.rho * (mix.iron + mix.sulfide) / 100.0
    @test isapprox(heat * dT, metal_mass * 2.7e5; rtol=0.01)
    # The molten part of the metal holds the mass of melt of the diagram
    metal = s.state.markers.groups.metal
    w_S = metal.Xfe_S_m[m] * 1.0e-6
    for (T, dT_metal) in ((1300.0, 50.0), (1300.0, 80.0), (1400.0, 50.0), (1600.0, 50.0))
        melt = iron_sulfide_melt(T, w_S; dT_metal)
        molten = mix_marker_properties(
            s.state.markers,
            m,
            1.0e-6,
            T;
            coreformation_active=true,
            dT_metal_val=dT_metal,
        ).Xfem
        @test isapprox(
            molten * metal_phase_density(melt.w_S),
            metal_mass * melt.F;
            rtol=1.0e-9,
            atol=1.0e-9,
        )
        @test molten <= hand.share * (1.0 + 1.0e-12)
    end
end

@testset "Rock with molten metal weighs the mass over the volume of its phases, $T K" for T in
                                                                                          (
    1288.0, 1400.0, 1700.0
)
    markers = RMV.body_state(mix_body_config(ROCK_MIXES[3]; phi0=0.0)).state.markers
    m = findfirst(<(3), markers.core.tm)
    w_S = 0.08 * MIX_S / (MIX_FE + MIX_S) / 0.20
    melt = iron_sulfide_melt(T, w_S)
    # 1 kg of dry rock: 0.8 kg silicate, melt, and what is left of the 0.12 kg iron and 0.08 kg FeS
    liquid = 0.20 * melt.F
    sulfide = 0.08 - liquid * melt.w_S * (MIX_FE + MIX_S) / MIX_S
    iron = 0.20 - liquid - sulfide
    @test min(sulfide, iron) > -1.0e-12
    rho_liquid = compute_liquid_metal_density(melt.w_S; T, law=:sanloup2000)
    volume =
        0.80 / MIX_RHO_SIL + liquid / rho_liquid + iron / MIX_RHO_FE + sulfide / MIX_RHO_FES
    # Extrapolated to rock without pores
    at(phi, T_K) = mix_marker_properties(markers, m, phi, T_K).rho
    solid(T_K) = 2.0 * at(1.0e-6, T_K) - at(2.0e-6, T_K)
    @test isapprox(solid(T), 1.0 / volume; rtol=1.0e-9)
    @test !isapprox(solid(T), solid(300.0); rtol=1.0e-3)
end

@testset "The melt share has no jump in the sulfur, interval $dT K" for dT in
                                                                        (50.0, 100.0, 200.0)
    w_FeS = MIX_S / (MIX_FE + MIX_S)
    # Away from iron and FeS the share changes by less than 100 per unit of sulfur
    for (T, sulfur) in
        ((1600.0:25.0:1900.0, 0.01:1.0e-5:0.10), (1320.0:25.0:1520.0, 0.25:1.0e-5:0.355))
        share = [iron_sulfide_melt(T_K, w; dT_metal=dT).F for T_K in T, w in sulfur]
        @test maximum(abs, diff(share; dims=2)) < 100.0 * 1.0e-5
    end
    # Close to them it grows with the square root of the distance: 1/10 for 1/100 of the sulfur
    for (T_m, sign, w_pure) in ((1808.9, 1.0, 0.0), (1463.0, -1.0, w_FeS)), T in (0.0, 9.0)
        F(d) = iron_sulfide_melt(T_m + T, w_pure + sign * d; dT_metal=dT).F
        @test isapprox(F(0.0), T / dT; atol=1.0e-9)
        steps = [F(d) - F(0.0) for d in (1.0e-6, 1.0e-8, 1.0e-10)]
        @test all(ratio -> 0.09 < ratio < 0.11, steps[2:3] ./ steps[1:2])
    end
end

@testset "Pure FeS melts at its own melting point" begin
    w_FeS = MIX_S / (MIX_FE + MIX_S)
    # 1463 K: melting point of FeS (NIST-JANAF table Fe-025)
    @test all(T -> iszero(iron_sulfide_melt(T, w_FeS).F), (1455.0, 1462.9999, 1463.0))
    @test isapprox(iron_sulfide_melt(1488.0, w_FeS).F, 0.5; rtol=1.0e-9)
    @test isapprox(iron_sulfide_melt(1513.0, w_FeS).F, 1.0; rtol=1.0e-12)
    # The eutectic temperature holds only when iron is there too
    @test isapprox(iron_sulfide_melt(1455.0, w_FeS - 0.01).F, 1.0; atol=0.1)
    # Pure iron melts at 1808.9 K, the liquidus without sulfur
    @test iszero(iron_sulfide_melt(1808.0, 0.0).F)
    @test isapprox(iron_sulfide_melt(1859.0, 0.0).F, 1.0; rtol=1.0e-12)
    @test isapprox(iron_sulfide_liquidus(0.0), 1808.9; rtol=1.0e-12)
    @test isapprox(iron_sulfide_liquidus(w_FeS), 1463.0; rtol=1.0e-12)
end

@testset "The last melt of nearly pure $phase, interval $dT K" for (phase, dT) in (
    ("iron", 50.0), ("FeS", 50.0), ("iron", 100.0)
)
    w_FeS = MIX_S / (MIX_FE + MIX_S)
    composition(d) = phase == "iron" ? d : w_FeS - d
    T_member = iron_sulfide_liquidus(composition(0.0))
    # At the distance c the tangent of the liquidus lies dT below the melting point
    c = dT * 1.0e-7 / (T_member - iron_sulfide_liquidus(composition(1.0e-7)))
    # At c / 4 the last part melts on a line, up to dT / 4 above the liquidus
    w = composition(c / 4.0)
    T_start = T_member - (T_member - iron_sulfide_liquidus(composition(c))) / 2.0
    T_end = iron_sulfide_liquidus(w) + dT / 4.0
    F(T) = iron_sulfide_melt(T, w; dT_metal=dT).F
    @test isapprox(F(T_end), 1.0; rtol=1.0e-6)
    @test isapprox(F((T_start + T_end) / 2.0), (F(T_start) + 1.0) / 2.0; rtol=1.0e-6)
end

@testset "The melt takes the sulfur of the melt along, $(mix.iron) + $(mix.sulfide) wt%" for (
    mix, ratio
) in (
    (ROCK_MIXES[2], 0.833),
    (ROCK_MIXES[3], 0.567),
    ((; iron=1.0, sulfide=16.0, FeO=13.0), 1.002),
)
    T = 1330.0
    s = RMV.body_state(mix_body_config(mix; flow=true, phi0=0.05, T0=T))
    metal = s.state.markers.groups.metal
    rock_S = metal.Xfe_S_m[findfirst(<(3), s.state.markers.core.tm)] * 1.0e-6
    ws = Erebus.MetalSegregationWorkspace(s.coords.Ny, s.coords.Nx)
    flow = mix_flow!(s, 3.0e10; workspace=ws)
    moved = flow.after.metal .- flow.before.metal
    # A fair test needs metal that moves
    @test !iszero(flow.result.n_subcycles)
    @test sum(abs, moved) > 0.02 * sum(flow.before.metal)
    # At 1 temperature all melt has 1 composition, that of the liquidus
    melt_S = iron_sulfide_melt(T, rock_S).w_S
    sulfide_in_metal(w_S) = mix_metal_parts((; Xfe_S_m=[w_S * 1.0e6]), [1.0]).sulfide[1]
    gained = flow.after.sulfide .- flow.before.sulfide
    @test isapprox(gained, sulfide_in_metal(melt_S) .* moved; rtol=1.0e-9)
    # The sulfur of the whole metal would bring another volume of FeS: less from rock with iron
    # beside its melt, more from rock with solid FeS
    @test isapprox(sulfide_in_metal(rock_S) / sulfide_in_metal(melt_S), ratio; atol=1.0e-3)
    # The weight of the melt drives the flow, so its density holds the sulfur of the melt
    centre = CartesianIndex((s.coords.Ny + 1) ÷ 2, (s.coords.Nx + 1) ÷ 2)
    rho_melt = compute_liquid_metal_density(melt_S; T, law=:sanloup2000)
    @test isapprox(ws.drho_cell[centre], rho_melt - MIX_RHO_SIL; rtol=1.0e-9)
end

@testset "Metal of iron and FeS cannot flow without its trace elements" begin
    s = RMV.body_state(mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1350.0))
    core, metal, geo = s.state.markers.core, s.state.markers.groups.metal, s.cfg.geometry
    share = copy(metal.Xfe_bulk)
    flow(; kwargs...) = Erebus.apply_metal_segregation!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.phim,
        metal.Xfe_bulk,
        metal.Xfem,
        length(core.tm),
        1.0e10,
        s.cfg.coreformation;
        coords=s.coords,
        geo.xcenter,
        geo.ycenter,
        geo.rplanet,
        rho_silicate=MIX_RHO_SIL,
        rock_mix_active=true,
        kwargs...,
    )
    (; Xfe_H_m, Xfe_C_m, Xfe_N_m, Xfe_S_m) = metal
    @test_throws "needs H, C, N and S" flow(; Xfe_H_m, Xfe_C_m, Xfe_N_m)
    @test_throws "needs H, C, N and S" flow(; Xfe_C_m, Xfe_N_m, Xfe_S_m)
    @test isequal(metal.Xfe_bulk, share)
end

@testset "Shorter time steps give the same temperature and sulfur" begin
    # Decay heat of 26Al warms the rock by about 90 K while the metal flows
    base = mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1305.0)
    years = 4.0e4
    function run_with(steps)
        cfg = RMV.with_fields(
            base;
            thermodynamics=RMV.with_fields(base.thermodynamics; hr_al=true),
            time=RMV.with_fields(
                base.time; dt_initial=years / steps, dt_longest=years / steps
            ),
        )
        s = RMV.body_state(cfg)
        rock = findall(<(3), s.state.markers.core.tm)
        values() = (;
            T=s.state.markers.core.tkm[rock],
            S=s.state.markers.groups.metal.Xfe_S_m[rock] .* 1.0e-4,
        )
        start = values()
        foreach(_ -> RMV.body_step!(s, years / steps * RMV.YEAR_S), 1:steps)
        return (; start, last=values())
    end
    long, middle, short = run_with.((10, 20, 40))
    difference(name, a, b) = maximum(abs, getfield(a, name) .- getfield(b, name))
    # The heat [K] and the flow [% of sulfur in the metal] of the run, and the error of its step
    for (name, change, error) in ((:T, 60.0, 0.03), (:S, 8.0, 0.005))
        whole = difference(name, short.last, short.start)
        halved = difference(name, long.last, middle.last)
        @test change < whole < 2.0 * change
        @test 0.0 < halved < error * whole
        @test difference(name, middle.last, short.last) < 0.85 * halved
    end
end

@testset "The surface radiates through rock with the metal of the mix" begin
    # Rock with the same volume of metal conducts the same heat to the surface
    share = mix_solid_by_hand(ROCK_MIXES[3]).share
    function surface(; kwargs...)
        base = mix_body_config(ROCK_MIXES[3]; kwargs...)
        thermo = RMV.with_fields(
            base.thermodynamics; surface_radiation=true, surface_temperature=:sticky_air
        )
        cfg = RMV.with_fields(base; thermodynamics=thermo)
        s = RMV.body_state(cfg)
        grids = s.state.grids
        fill!(grids.KX, 1.0)
        fill!(grids.KY, 1.0)
        fill!(grids.tk1, 300.0)
        Erebus.apply_surface_radiation!(s.state, s.coords, cfg)
        return vcat(vec(grids.KX), vec(grids.KY))
    end
    by_volume(x) = surface(;
        rock_mix=RockMixConfig(),
        coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=x),
    )
    mixed = surface()
    @test count(!isapprox(1.0), mixed) > 10
    @test isapprox(mixed, by_volume(share); rtol=1.0e-12)
    @test !isapprox(mixed, by_volume(0.20); rtol=1.0e-4)
end

@testset "The body keeps its iron, FeS, H, C and N while the metal flows" begin
    mixes = (ROCK_MIXES..., (; iron=20.0, sulfide=0.0))
    s = RMV.body_state(mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1300.0))
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    # Rock with another mix, temperature and trace elements in each marker
    for m in findall(<(3), core.tm)
        mix = mixes[mod(m ÷ 5, 5) + 1]
        w_metal = mix.iron + mix.sulfide
        metal.Xfe_bulk[m] = mix_solid_by_hand(mix).share
        metal.Xfe_S_m[m] = 1.0e6 * mix.sulfide * MIX_S / (MIX_FE + MIX_S) / w_metal
        core.tkm[m] = 1240.0 + 40.0 * mod(3m, 13)
        metal.Xfe_H_m[m], metal.Xfe_C_m[m], metal.Xfe_N_m[m] = mod(m, 7),
        10.0 * mod(m, 11),
        1.0
    end
    flow = mix_flow!(s, 1.0e11)
    @test sum(abs, flow.after.metal .- flow.before.metal) > 0.02 * sum(flow.before.metal)
    for name in keys(flow.before)
        @test isapprox(sum(flow.after[name]), sum(flow.before[name]); rtol=1.0e-12)
    end
    rock = metal.Xfe_bulk .> 0.0
    @test all(
        0.0 .<= metal.Xfe_S_m[rock] .<= 1.0e6 * MIX_S / (MIX_FE + MIX_S) * (1.0 + 1.0e-12)
    )
    # The molten part belongs to the metal that each marker holds after the flow
    for m in findall(rock)[1:97:end]
        w_S = metal.Xfe_S_m[m] * 1.0e-6
        melt = iron_sulfide_melt(core.tkm[m], w_S)
        molten =
            metal.Xfe_bulk[m] * melt.F * metal_phase_density(w_S) /
            metal_phase_density(melt.w_S)
        @test isapprox(metal.Xfem[m], molten; rtol=1.0e-9, atol=1.0e-12)
    end
end

@testset "Metal above the packing limit stays where it is while melt flows, $T0 K" for T0 in
                                                                                       (
    1850.0, 1330.0
)
    # Drops of pure iron sink in molten silicate, or melt with FeS seeps through solid rock
    hot = T0 > 1800.0
    mix = hot ? (; iron=20.0, sulfide=0.0, FeO=5.0) : ROCK_MIXES[2]
    coreformation = CoreFormationConfig(; percolation_active=(!hot), settling_active=hot)
    s = RMV.body_state(mix_body_config(mix; phi0=0.05, T0, coreformation))
    core, metal, geo = s.state.markers.core, s.state.markers.groups.metal, s.cfg.geometry
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    # Iron that formed in the core lifts its metal above 65 vol%
    packed = findall((core.tm .< 3) .& (r .< 0.3 * geo.rplanet))
    metal.Xfe_bulk[packed] .= 0.66
    flow = mix_flow!(s, 3.0e10)
    @test !iszero(flow.result.n_subcycles)
    @test sum(abs, flow.after.metal .- flow.before.metal) > 1.0e-3 * sum(flow.before.metal)
    # Packed rock takes no metal, and none of its metal is cut at the limit of 0.65
    @test all(share -> isapprox(share, 0.66; atol=1.0e-4), metal.Xfe_bulk[packed])
    for part in (:metal, :iron, :sulfide)
        @test isapprox(sum(flow.after[part]), sum(flow.before[part]); rtol=1.0e-11)
    end
end

@testset "Round-off of the flow is taken out of the FeS, a loss is an error" begin
    share, ppm = [0.1, 0.2, 0.3, 0.1], [0.0, 1.0e5, 3.0e5, 2.0e5]
    x, y, tm = [100.0, 200.0, 300.0, 400.0], zeros(4), [1, 2, 1, 3]
    parts(S) = mix_metal_parts((; Xfe_S_m=S), share).sulfide
    function conserve(sulfide)
        S = copy(ppm)
        Erebus._conserve_sulfide!(
            S,
            share,
            x,
            y,
            tm,
            4,
            sulfide;
            xcenter=0.0,
            ycenter=0.0,
            rplanet=1000.0,
            dr_min=1.0,
            spherical_metric=false,
            w3d_m=nothing,
            phi_dry=nothing,
        )
        return S
    end
    # The 3 markers of rock count, and the marker of air keeps its number
    total = sum(parts(ppm)[1:3])
    S = conserve(total * (1.0 + 5.0e-11))
    @test isapprox(sum(parts(S)[1:3]) / total - 1.0, 5.0e-11; atol=1.0e-15)
    @test iszero(S[1]) && isequal(S[4], ppm[4])
    @test_throws "metal flow changed the FeS" conserve(total * (1.0 + 1.0e-9))
    @test_throws "metal flow changed the FeS" conserve(0.0)
end

@testset "Rounding lifts no rock of iron and FeS above 1" begin
    rock_mix = RockMixConfig(;
        w_metal_iron=33.33333333333334,
        w_metal_sulfide=66.66666666666667,
        w_silicate_FeO=0.0,
    )
    rock = Erebus.start_rock(
        SimulationConfig(; thermodynamics=ThermalConfig(; hr_fe=true), rock_mix)
    )
    @test isequal(rock.w_metal, 1.0)
    @test isapprox(rock.w_S, 2.0 / 3.0 * MIX_S / (MIX_FE + MIX_S); rtol=1.0e-6)
end

@testset "Markers beyond the number in use keep their melt" begin
    # The third marker is not in use and holds no valid temperature
    molten = [0.0, 0.0, 0.5]
    Erebus._melt_metal_mix!(
        molten,
        fill(0.116, 3),
        fill(1.46e5, 3),
        [1200.0, 1700.0, NaN],
        [1, 1, 1],
        nothing,
        50.0,
        2,
    )
    @test isequal(molten[1], 0.0)
    @test isapprox(molten[2], 0.116; rtol=1.0e-12)
    @test isequal(molten[3], 0.5)
end

@testset "The flow refuses metal above the volume of the rock" begin
    s = RMV.body_state(mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1350.0))
    m = findfirst(>(0.0), s.state.markers.groups.metal.Xfe_bulk)
    s.state.markers.groups.metal.Xfe_bulk[m] = 1.0 + 1.0e-9
    @test_throws DomainError mix_flow!(s, 1.0e11)
    # A marker that is all metal is no error
    s.state.markers.groups.metal.Xfe_bulk[m] = 1.0
    @test !iszero(mix_flow!(s, 1.0e11).result.n_subcycles)
end

@testset "The balance of the flow keeps metal of iron and FeS above the packing limit" begin
    # The flow left 1 % too much metal in 3 markers with the packing limit 0.65
    function balanced(; keywords...)
        share = [0.80, 0.30, 0.65]
        Erebus._conserve_weighted_marker_fraction!(
            share,
            nothing,
            [100.0, 200.0, 300.0],
            zeros(3),
            [1, 1, 1],
            3,
            1.75 * 0.99,
            1.75,
            0.65;
            xcenter=0.0,
            ycenter=0.0,
            rplanet=1000.0,
            dr_min=1.0,
            spherical_metric=false,
            w3d_m=nothing,
            keywords...,
        )
        return share
    end
    # Silicate melt and an alloy go down to the limit, and the next marker takes the rest
    @test isapprox(balanced(), [0.65, 0.30 + (0.15 - 0.0175) / 2, 0.65]; rtol=1.0e-12)
    # Iron that formed in the rock stays: each marker gives the same volume back
    share = balanced(; above_packing=true)
    @test isapprox(share, [0.80, 0.30, 0.65] .- 0.0175 / 3.0; rtol=1.0e-12)
    @test isapprox(sum(share), 1.75 * 0.99; rtol=1.0e-12)
end

@testset "Metal without melt stays as it is" begin
    # Iron without sulfur is solid at 1600 K, where the default metal holds 63 % melt
    iron = (; iron=20.0, sulfide=0.0, FeO=5.0)
    s = RMV.body_state(mix_body_config(iron; flow=true, phi0=0.05, T0=1600.0))
    flow = mix_flow!(s, 1.0e11)
    @test iszero(flow.result.n_subcycles)
    @test isequal(flow.after, flow.before)
    # A warm half of the body leaves the metal of the cold half untouched
    s = RMV.body_state(mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1200.0))
    core, metal, geo = s.state.markers.core, s.state.markers.groups.metal, s.cfg.geometry
    core.tkm[core.xm .> geo.xcenter .+ 3.0 * s.coords.dx] .= 1400.0
    metal.Xfe_S_m .*= 1.0 .+ 0.01 .* mod.(eachindex(core.tm), 5)
    cold = findall(
        m -> core.tm[m] < 3 && core.xm[m] < geo.xcenter - 3.0 * s.coords.dx,
        eachindex(core.tm),
    )
    share, sulfur = metal.Xfe_bulk[cold], metal.Xfe_S_m[cold]
    flow = mix_flow!(s, 1.0e11)
    @test !iszero(flow.result.n_subcycles)
    @test isapprox(metal.Xfe_bulk[cold], share; rtol=1.0e-12)
    @test isapprox(metal.Xfe_S_m[cold], sulfur; rtol=1.0e-12)
end

"""
FeO and Fe(3+) of the markers `rock`, in mol per kg of their silicate.
"""
function oxide_of_silicate((; core, groups), rock)
    (; metal, redox) = groups
    held = mix_metal_parts(metal, core.v_metal_m).mass
    silicate = core.n_rock_m .* Erebus.VDˢ .* MIX_RHO_SIL
    oxide = (redox.nFe2_m .+ redox.nFe3_m) .* (held .+ silicate) ./ silicate
    return oxide[rock]
end

@testset "A run keeps its iron and FeS, and the core takes the sulfur, sphere $sphere" for sphere in
                                                                                           (
    true, false
)
    # At 1350 K the melt fills 6.6 % of the rock, more than the 5 % at which it starts to flow
    cfg = mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1350.0)
    cfg = RMV.with_fields(
        cfg;
        geometry=RMV.with_fields(
            cfg.geometry; spherical_metric=sphere, spherical_flow=sphere
        ),
    )
    s = RMV.body_state(cfg)
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    before = map(sum, mix_metal_parts(metal, core.v_metal_m))
    v0 = copy(core.v_metal_m)
    rock_S = maximum(metal.Xfe_S_m)
    rock = findall((core.tm .< 3) .& (core.n_rock_m .> 0.0))
    FeO = oxide_of_silicate(s.state.markers, rock)
    foreach(_ -> RMV.body_step!(s, 1000.0 * RMV.YEAR_S), 1:3)
    after = map(sum, mix_metal_parts(metal, core.v_metal_m))
    @test sum(abs, core.v_metal_m .- v0) > 0.02 * sum(v0)
    @test isapprox(after.sulfide, before.sulfide; rtol=1.0e-10)
    @test isapprox(after.iron, before.iron; rtol=1.0e-10)
    # FeO is a part of the silicate, and stays with it where metal takes the place of silicate
    @test isapprox(oxide_of_silicate(s.state.markers, rock), FeO; rtol=1.0e-9)
    r = hypot.(core.xm .- cfg.geometry.xcenter, core.ym .- cfg.geometry.ycenter)
    inner = findall((core.tm .< 3) .& (r .< 0.3 * cfg.geometry.rplanet))
    outer = findall((core.tm .< 3) .& (r .> 0.7 * cfg.geometry.rplanet))
    mean_S(set) = sum(metal.Xfe_S_m[set]) / length(set)
    @test mean_S(inner) > 1.001 * rock_S
    @test mean_S(outer) < 0.999 * rock_S
end

@testset "The metal flow balance measures a loss of 0.3 percent of all iron" begin
    cfg = mix_body_config(ROCK_MIXES[3]; X0=0.5, flow=true, CARBON_ROCK...)
    markers = RMV.body_state(cfg).state.markers
    (; core, groups) = markers
    fill_carbon!(groups, trues(length(core.tm)))
    before = Erebus._metal_flow_inventory(markers, cfg)
    # Of 1 kg of dry rock, 0.12 kg is free iron and 0.07 kg is FeO.
    oxidised = 0.07 * MIX_FE / MIX_FEO
    total = 0.12 + 0.08 * MIX_FE / (MIX_FE + MIX_S) + oxidised
    mass = sum(core.n_rock_m) * Erebus.VDˢ * MIX_RHO_SIL / 0.80
    @test isapprox(before.iron, mass * total; rtol=1.0e-12)
    @test isapprox(before.oxidised, mass * oxidised; rtol=1.0e-12)
    @test isapprox(before.bound, 0.5 * sum(core.n_rock_m) * Erebus.MH₂O; rtol=1.0e-12)
    # Per kg of silicate: 125 ppm dissolved, 0.3 % graphite, 0.2 % organic, and 0.1 mol of C
    # as graphite, CO, CO2 and CH4. The metal, 0.20 of the rock, holds 250 ppm.
    in_silicate = 125.0e-6 + 0.003 + 0.002 + 0.1 * Erebus.M_C
    carbon = 0.80 * in_silicate + 0.20 * 250.0e-6
    @test isapprox(before.carbon, mass * carbon; rtol=1.0e-12)
    plain = RMV.with_fields(cfg; redox=RedoxConfig(; active=false))
    dry = Erebus._metal_flow_inventory(RMV.body_state(plain).state.markers, plain)
    @test isapprox(dry.iron, before.iron; rtol=1.0e-12)
    @test isapprox(dry.oxidised, before.oxidised; rtol=1.0e-12)
    # The amounts of a marker hold the length of its ring with the flow of a sphere only
    for (metric, flow) in ((true, false), (false, false))
        geometry = RMV.with_fields(
            plain.geometry; spherical_metric=metric, spherical_flow=flow
        )
        ring = RMV.with_fields(plain; geometry)
        rock = RMV.body_state(ring).state.markers
        depth = metric ? rock.core.w3d_m : ones(length(core.tm))
        silicate = sum(rock.core.n_rock_m .* depth) * Erebus.VDˢ * MIX_RHO_SIL
        amounts = Erebus._metal_flow_inventory(rock, ring)
        @test isapprox(amounts.iron, silicate / 0.80 * total; rtol=1.0e-12)
        metric && @test isapprox(amounts.iron, before.iron; rtol=1.0e-12)
    end
    loss = 0.003 * total / oxidised
    groups.redox.nFe2_m .*= 1.0 - loss
    groups.redox.nFe3_m .*= 1.0 - loss
    core.XWsolidm .*= 0.97
    groups.hcnspo.X_refr_C_m .*= 0.9
    after = Erebus._metal_flow_inventory(markers, cfg)
    change = Erebus._metal_flow_change(before, after)
    @test isapprox(change.iron, -0.003; atol=1.0e-12)
    @test isapprox(change.oxidised, -loss; atol=1.0e-12)
    @test isapprox(change.bound, -0.03; atol=1.0e-12)
    @test isapprox(change.carbon, -0.80 * 0.1 * 0.002 / carbon; atol=1.0e-12)
    empty = map(zero, before)
    @test all(iszero, Erebus._metal_flow_change(empty, empty))
    @test all(ismissing, Erebus._metal_flow_change(empty, after))
end

@testset "The metal flow balance counts loose rock without its dry pores" begin
    mix = ROCK_MIXES[3]
    cfg = mix_body_config(
        mix;
        flow=true,
        porosity=PorosityConfig(; model=:henke2012, phi_init=0.4),
        redox=RedoxConfig(; active=false),
        CARBON_ROCK.refractory,
    )
    markers = RMV.body_state(cfg).state.markers
    (; core, groups) = markers
    groups.metal.Xfe_C_m .= 250.0
    groups.hcnspo.X_refr_C_m .= 0.002
    r = hypot.(core.xm .- cfg.geometry.xcenter, core.ym .- cfg.geometry.ycenter)
    (; phi_d) = groups.porosity
    phi_d .= 0.4 .* (r .> 0.5 * cfg.geometry.rplanet)
    # A marker keeps its volume, and grains fill the share 1 - phi_d of it
    volume = (core.n_rock_m .* Erebus.VDˢ .+ core.v_metal_m) ./ (1.0 .- core.phim)
    mass = mix_solid_by_hand(mix).rho * sum((volume .* (1.0 .- phi_d))[core.tm .< 3])
    oxidised = 0.07 * MIX_FE / MIX_FEO
    iron = 0.12 + 0.08 * MIX_FE / (MIX_FE + MIX_S) + oxidised
    carbon = 0.80 * 0.002 + 0.20 * 250.0e-6
    inventory = Erebus._metal_flow_inventory(markers, cfg)
    @test isapprox(inventory.iron, mass * iron; rtol=1.0e-12)
    @test isapprox(inventory.oxidised, mass * oxidised; rtol=1.0e-12)
    @test isapprox(inventory.carbon, mass * carbon; rtol=1.0e-12)
end

@testset "Metal flow changes the carbon that stays per kg of silicate, $profile" for (
    profile, lost
) in (
    (:uniform, 0.0), (:inner, 9.685), (:outer, -1.314)
)
    cfg = mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1350.0, CARBON_ROCK...)
    (; state, coords, ws) = RMV.body_state(cfg)
    (; core, groups) = state.markers
    state.timestep += 1
    state.dt = 1000.0 * RMV.YEAR_S
    Erebus.prepare_step_ambient!(state, coords, cfg, ws)
    Erebus.interpolate_markers_to_grid!(
        state,
        coords,
        cfg;
        p2m_workspace=ws.p2m,
        thread_buffers=ws.thread_buffers,
        interp_arrays=ws.interp_arrays,
        rock_sums=ws.rock_sums,
    )
    Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
    r = hypot.(core.xm .- cfg.geometry.xcenter, core.ym .- cfg.geometry.ycenter)
    inner = r .<= 0.5 * cfg.geometry.rplanet
    fill_carbon!(
        groups, profile === :uniform ? trues(length(r)) : inner .== (profile === :inner)
    )
    # Organic matter, CO, CO2 and CH4 stay per kg of silicate, the rest moves with the flow
    function per_silicate()
        (; nCO_m, nCO2_m, nCH4_m) = groups.redox
        share = groups.hcnspo.X_refr_C_m .+ Erebus.M_C .* (nCO_m .+ nCO2_m .+ nCH4_m)
        return Erebus.VDˢ * MIX_RHO_SIL * sum((core.n_rock_m .* share)[core.tm .< 3])
    end
    function all_carbon()
        (; XCm, X_graphite_m) = groups.volatiles
        share = 1.0e-6 .* XCm .+ X_graphite_m .+ Erebus.M_C .* groups.redox.nC_graphite_m
        silicate = Erebus.VDˢ * MIX_RHO_SIL * sum((core.n_rock_m .* share)[core.tm .< 3])
        metal = mix_metal_parts(groups.metal, core.v_metal_m).mass
        return per_silicate() + silicate + 1.0e-6 * sum(metal .* groups.metal.Xfe_C_m)
    end
    first_held = per_silicate()
    for _ in 1:3
        held, total = per_silicate(), all_carbon()
        Erebus.snapshot_step_start_inventories!(ws, state, cfg)
        balance = Erebus._run_metal_segregation_step!(state, coords, cfg, ws)
        change = per_silicate() - held
        @test isapprox(balance.relative_change.carbon, change / total; atol=1.0e-12)
        @test isapprox(balance.total_carbon, all_carbon(); rtol=1.0e-12)
    end
    lost_percent = 100.0 * (1.0 - per_silicate() / first_held)
    @test isapprox(lost_percent, lost; atol=profile === :uniform ? 1.0e-10 : 5.0e-4)
end

@testset "New markers hold the iron of the silicate that they come from" begin
    # Each marker has its own value, so a copy from any other marker changes the sum
    s = RMV.body_state(mix_body_config(ROCK_MIXES[3]))
    (; state, coords, cfg, ws) = s
    (; core, groups) = state.markers
    (; w_Fe_silicate0_m) = groups.metal
    count0 = length(core.tm)
    w_Fe_silicate0_m .= 0.05 .+ 1.0e-6 .* (1:count0)
    iron = sum(core.n_rock_m .* w_Fe_silicate0_m)
    groups.redox.nFe2_m .= 1.0 .+ 1.0e-6 .* (1:count0)
    groups.redox.nFe3_m .= 0.1 .+ 1.0e-6 .* (1:count0)
    Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
    # Empty the middle of the body: its rock lies on the markers of the next cells
    for m in eachindex(core.tm)
        x, y = core.xm[m] - cfg.geometry.xcenter, core.ym[m] - cfg.geometry.ycenter
        max(abs(x), abs(y)) < coords.dx &&
            (core.xm[m] += x < 0.0 ? -2.0 * coords.dx : 2.0 * coords.dx)
    end
    Erebus._replenish_and_telescope_step!(state, Ref(coords), cfg, ws, false)
    new_rock = filter(m -> core.n_rock_m[m] > 0.0, (count0 + 1):length(core.tm))
    @test !isempty(new_rock)
    @test issubset(w_Fe_silicate0_m[new_rock], 0.05 .+ 1.0e-6 .* (1:count0))
    # The buffers of the decay heat grow with the markers, and the next step fills them
    for (name, first_value) in ((:nFe2, 1.0), (:nFe3, 0.1))
        start = getfield(ws, Symbol(name, :_hr_step_start))
        values = first_value .+ 1.0e-6 .* (1:count0)
        @test length(start) == length(core.tm)
        @test start[1:count0] == values
    end
    @test isapprox(sum(core.n_rock_m .* w_Fe_silicate0_m), iron; rtol=1.0e-12)
end

@testset "A larger domain keeps the iron of the silicate" begin
    cfg = RMV.with_fields(
        mix_body_config(ROCK_MIXES[3]);
        telescoping=TelescopingConfig(; active=true, r_threshold_fraction=0.7),
    )
    (; state, coords, ws) = RMV.body_state(cfg)
    (; w_Fe_silicate0_m) = state.markers.groups.metal
    w_Fe_silicate0_m .= 0.05 .+ 1.0e-6 .* eachindex(w_Fe_silicate0_m)
    start = copy(w_Fe_silicate0_m)
    Erebus.telescope_domain!(state, Ref(coords), cfg, ws; r_projected=9.0e3)
    count0 = length(start)
    @test length(state.markers.core.tm) > count0
    @test isequal(w_Fe_silicate0_m[1:count0], start)
    @test all(iszero, w_Fe_silicate0_m[(count0 + 1):end])
end

@testset "The table of the body counts the sulfur of the metal" begin
    mktempdir() do dir
        # Metal that stays in place has its sulfur too
        base = mix_body_config(ROCK_MIXES[3]; phi0=0.05)
        cfg = RMV.with_fields(
            base;
            time=RMV.with_fields(base.time; n_steps=1, dt_initial=1000.0),
            output=OutputConfig(; output_dir=dir, savematstep=1, body_diagnostics=true),
            # Rock with more than 10 vol% metal counts as core, so all the metal does
            metal_partition=MetalPartitionConfig(; phi_core_threshold=0.10),
        )
        Erebus.simulation_loop(cfg; output_path=dir)
        names, values = split.(readlines(joinpath(dir, "body.csv"))[[1, end]], ",")
        row = Dict(zip(names, parse.(Float64, values)))
        # 80 wt% of the dry rock is silicate and 8 wt% is FeS
        dry_rock = row["M_rock_kg"] / 0.80
        sulfur = 0.08 * MIX_S / (MIX_FE + MIX_S) * dry_rock
        @test isapprox(row["S_metal_kg"], sulfur; rtol=1.0e-9)
        @test isapprox(row["S_core_kg"], sulfur; rtol=1.0e-9)
        @test all(
            e -> isnan(row["$(e)_metal_kg"]) && isnan(row["$(e)_core_kg"]), ("H", "C", "N")
        )
    end
end

@testset "A run writes the sulfur, the melt and the minerals of metal that flowed" begin
    mktempdir() do dir
        base = mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1350.0)
        cfg = RMV.with_fields(
            base;
            time=RMV.with_fields(
                base.time; n_steps=3, dt_initial=1000.0, dt_longest=1000.0
            ),
            output=OutputConfig(; output_dir=dir, savematstep=3, body_diagnostics=true),
            # Rock that gained metal counts as core: the rock of the start has 11.6 vol%
            metal_partition=MetalPartitionConfig(; phi_core_threshold=0.12),
            phase_tracking=PhaseTrackingConfig(; active=true, bulk_P_ppm=0.0),
        )
        logs, _ = Test.collect_test_logs() do
            return Erebus.simulation_loop(cfg; output_path=dir)
        end
        balances = [l.kwargs for l in logs if l.message == "Metal flow balance"]
        @test [b[:timestep] for b in balances] == [1, 2, 3]
        for b in balances
            @test all(x -> abs(x) < 1.0e-10, b[:relative_change])
        end
        data = load_state(joinpath(dir, "output_00003.jld2"))
        names, values = split.(readlines(joinpath(dir, "body.csv"))[[1, end]], ",")
        row = Dict(zip(names, parse.(Float64, values)))
        r = hypot.(data["xm"] .- cfg.geometry.xcenter, data["ym"] .- cfg.geometry.ycenter)
        rock = findall((data["tm"] .< 3) .& (r .<= data["rplanet"]))
        w_S = data["Xfe_S_m"][rock] .* 1.0e-6
        mass = data["v_metal_m"][rock] .* metal_phase_density.(w_S)
        core = data["Xfe_bulk"][rock] .>= 0.12
        # The core has the sulfur of its own metal, more than the metal of the start had
        @test isapprox(row["S_core_kg"], sum((mass .* w_S)[core]); rtol=1.0e-9)
        rock_S = 0.40 * MIX_S / (MIX_FE + MIX_S)
        @test row["S_core_kg"] > 1.02 * rock_S * sum(mass[core])
        # Melt and solid iron follow the diagram; a eutectic metal would be all molten at 1350 K
        F = [iron_sulfide_melt(T, w).F for (T, w) in zip(data["tkm"][rock], w_S)]
        # The minerals of a marker are those before the last flow, which moves 3 % at most
        @test maximum(abs, data["Xmin_metal_matrix_m"][rock] .- (1.0 .- F)) < 0.03
        modes = data["regional_mineral_modes"]
        @test isapprox(modes.M_total_metal, sum(mass); rtol=1.0e-9)
        @test isapprox(modes.M_total_liquid_alloy, sum(mass .* F); rtol=1.0e-9)
        @test modes.M_total_liquid_alloy < 0.7 * modes.M_total_metal
    end
end

@testset "The log has 1 metal balance per step, and none without melt" begin
    # A growing body repeats a step that the limit on the change of temperature made shorter
    accretion = AccretionConfig(;
        active=true, mode=:constant_rate, M_target=1.0e25, R_target=1.0e7
    )
    for (T0, grows, steps) in
        ((1350.0, false, [1]), (1350.0, true, [1]), (1200.0, false, []))
        base = mix_body_config(
            ROCK_MIXES[3]; flow=true, phi0=0.05, T0, (grows ? (; accretion) : (;))...
        )
        cfg = RMV.with_fields(
            base;
            time=RMV.with_fields(
                base.time;
                n_steps=1,
                dt_initial=1000.0,
                dt_longest=1000.0,
                DTmax=grows ? 0.01 : 20.0,
            ),
        )
        logs, _ = mktempdir() do dir
            return Test.collect_test_logs() do
                return Erebus.simulation_loop(cfg; output_path=dir)
            end
        end
        tries = count(l -> startswith(l.message, "dt before velocity"), logs)
        @test (tries > 1) == grows
        balances = [l.kwargs[:timestep] for l in logs if l.message == "Metal flow balance"]
        @test balances == steps
    end
end

@testset "A run that stops and starts again gives the same markers" begin
    mktempdir() do dir
        base = mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=1350.0)
        function run_to(name, n_steps; restart_from="")
            path = mkpath(joinpath(dir, name))
            cfg = RMV.with_fields(
                base;
                time=RMV.with_fields(
                    base.time; n_steps, dt_initial=1000.0, dt_longest=1000.0
                ),
                output=OutputConfig(; output_dir=path, savematstep=1, restart_from),
            )
            Erebus.simulation_loop(cfg; output_path=path, restart_from)
            return load_state(joinpath(path, "output_0000$n_steps.jld2"))
        end
        whole = run_to("whole", 4)
        first_half = run_to("half", 2)
        again = run_to("again", 4; restart_from=joinpath(dir, "half", "output_00002.jld2"))
        rock = whole["tm"] .< 3
        # A fair test needs metal that moves after the stop
        moved = sum(abs, whole["Xfe_bulk"][rock] .- first_half["Xfe_bulk"][rock])
        @test moved > 1.0e-3 * sum(whole["Xfe_bulk"][rock])
        for name in ("Xfe_bulk", "Xfe_S_m", "Xfem", "v_metal_m", "tkm", "nFe0_m", "nFe2_m")
            @test isequal(again[name], whole[name])
        end
    end
end

@testset "A restart keeps the kind of metal" begin
    mktempdir() do dir
        s = RMV.body_state(mix_body_config(ROCK_MIXES[3]; flow=true))
        path = Erebus.save_state(joinpath(dir, "mix.jld2"), s.state, s.coords, s.cfg)
        state, _, _ = Erebus.load_simulation_state(path; current_cfg=s.cfg)
        metal = s.state.markers.groups.metal
        @test isequal(state.markers.groups.metal.Xfe_S_m, metal.Xfe_S_m)
        # Metal of iron with FeS and a metal share by volume cannot take over from each other
        alloy = RMV.with_fields(
            s.cfg;
            rock_mix=RockMixConfig(),
            coreformation=RMV.with_fields(s.cfg.coreformation; Xfe_bulk=0.2),
        )
        a = RMV.body_state(alloy)
        old = Erebus.save_state(joinpath(dir, "alloy.jld2"), a.state, a.coords, alloy)
        # Nor can a run that does not know the iron and the FeS of its rock
        none = RMV.with_fields(
            s.cfg;
            rock_mix=RockMixConfig(),
            coreformation=CoreFormationConfig(),
            thermodynamics=RMV.with_fields(s.cfg.thermodynamics; hr_fe=false),
        )
        for (file, current_cfg) in ((path, alloy), (path, none), (old, s.cfg)),
            force in (false, true)

            @test_throws Erebus.CheckpointError Erebus.load_simulation_state(
                file; current_cfg, force_restart_config=force
            )
        end
        # A run that dropped a metal share by volume still holds that metal
        state, coords, _ = Erebus.load_simulation_state(
            old; current_cfg=none, force_restart_config=true
        )
        dropped = Erebus.save_state(joinpath(dir, "dropped.jld2"), state, coords, none)
        @test_throws "a share by volume" Erebus.load_simulation_state(
            dropped; current_cfg=s.cfg, force_restart_config=true
        )
        # Rock that never had metal takes the metal of the mix
        n = RMV.body_state(none)
        plain = Erebus.save_state(joinpath(dir, "plain.jld2"), n.state, n.coords, none)
        taken = Erebus.load_simulation_state(
            plain; current_cfg=s.cfg, force_restart_config=true
        )[1].markers
        @test isapprox(taken.groups.metal.Xfe_S_m, metal.Xfe_S_m; rtol=1.0e-14)
        # The iron oxides belong to the same rock as the metal.
        without = RMV.with_fields(s.cfg; redox=RedoxConfig(; active=false))
        fresh = RMV.body_state(without)
        no_redox = Erebus.save_state(
            joinpath(dir, "no_redox.jld2"), fresh.state, fresh.coords, without
        )
        enabled = Erebus.load_simulation_state(
            no_redox; current_cfg=s.cfg, force_restart_config=true
        )[1].markers
        for restored in (taken, enabled)
            m = findfirst(<(3), restored.core.tm)
            iron = mix_of_marker(restored, m)
            @test isapprox(iron.FeO, 7.0; rtol=1.0e-12)
            @test isapprox(
                iron.all_iron, mix_of_marker(s.state.markers, m).all_iron; rtol=1.0e-12
            )
            @test isapprox(
                restored.groups.redox.nFe0_m[m] * Erebus.M_Fe, 0.12; rtol=1.0e-12
            )
        end
        # The saved iron can differ from the input after the rock reacts.
        for key in ("nFe0_m", "nFe2_m", "nFe3_m", "Xfe_S_m")
            partial = Erebus.JLD2.load(path)
            delete!(partial, key)
            @test_throws Erebus.CheckpointError Erebus.restore_checkpoint_markers(
                partial, s.state.markers.core, s.cfg
            )
        end
        # A file of rock without metal takes the metal of the mix
        data = Erebus.JLD2.load(path)
        foreach(k -> delete!(data, k), ("Xfe_bulk", "Xfe_S_m", "Xfem", "Xfem0"))
        data["v_metal_m"] = zero(data["v_metal_m"])
        bare = joinpath(dir, "bare.jld2")
        Erebus.JLD2.jldopen(f -> foreach(k -> f[k] = data[k], keys(data)), bare, "w")
        given =
            Erebus.load_simulation_state(bare; current_cfg=s.cfg)[1].markers.groups.metal
        @test isapprox(given.Xfe_bulk, metal.Xfe_bulk; rtol=1.0e-14)
        @test isapprox(given.Xfe_S_m, metal.Xfe_S_m; rtol=1.0e-14)
    end
end

@testset "A restart without redox chemistry does not use the saved redox state" begin
    cfg = mix_body_config(ROCK_MIXES[3]; flow=true, CARBON_ROCK...)
    plain = RMV.with_fields(cfg; redox=RedoxConfig(; active=false))
    s = RMV.body_state(cfg)
    fill_carbon!(s.state.markers.groups, trues(length(s.state.markers.core.tm)))
    state, coords, _ = mktempdir() do dir
        path = Erebus.save_state(joinpath(dir, "redox.jld2"), s.state, s.coords, cfg)
        return Erebus.load_simulation_state(
            path; current_cfg=plain, force_restart_config=true
        )
    end
    (; core, groups) = state.markers
    state.dt = 0.0
    function heat_and_amounts()
        Erebus.radiogenic_heating!(state, coords, plain)
        return copy(core.hrtotalm), Erebus._metal_flow_inventory(state.markers, plain)
    end
    heat, amounts = heat_and_amounts()
    @test maximum(heat) > 0.0 && amounts.carbon > 0.0
    @test maximum(groups.redox.nFe2_m) > 0.0 && maximum(groups.redox.nCO_m) > 0.0
    for name in fieldnames(typeof(groups.redox))
        fill!(getfield(groups.redox, name), 0.0)
    end
    heat_without, amounts_without = heat_and_amounts()
    @test isequal(heat_without, heat)
    @test isequal(amounts_without, amounts)
end

@testset "A restart refuses to guess the rock that accretion brought" begin
    function growing(iron, sulfide, FeO; redox=true, hr_fe=true)
        accretion = AccretionConfig(;
            active=true,
            track_accretion_time=false,
            w_metal_iron_accreted=iron,
            w_metal_sulfide_accreted=sulfide,
            w_silicate_FeO_accreted=FeO,
        )
        cfg = mix_body_config(
            ROCK_MIXES[3]; flow=true, accretion, redox=RedoxConfig(; active=redox)
        )
        thermodynamics = RMV.with_fields(cfg.thermodynamics; hr_fe)
        return RMV.with_fields(cfg; thermodynamics)
    end
    load(file, cfg) =
        Erebus.load_simulation_state(file; current_cfg=cfg, force_restart_config=true)[1]
    function save_without(dir, cfg, keys)
        s = RMV.body_state(cfg)
        data = Erebus.JLD2.load(
            Erebus.save_state(joinpath(dir, "full"), s.state, s.coords, cfg)
        )
        foreach(k -> delete!(data, k), keys)
        "Xfe_bulk" in keys && (data["v_metal_m"] = zero(data["v_metal_m"]))
        file = joinpath(dir, "part.jld2")
        Erebus.JLD2.jldopen(f -> foreach(k -> f[k] = data[k], Base.keys(data)), file, "w")
        return file
    end
    same, other_oxide = (12.0, 8.0, 7.0), (12.0, 8.0, 6.0)
    # 20 wt% of iron and 7 wt% of FeO: the silicate has the same FeO, the metal no sulfur
    other_metal = (20.0, 0.0, 7.0)
    metal_fields = ("Xfe_bulk", "Xfe_S_m", "Xfem", "Xfem0", "w_Fe_silicate0_m")
    for redox in (true, false), hr_fe in (true, false)
        mktempdir() do dir
            options = (; redox, hr_fe)
            # A file without the iron of the silicate, and one of a run without metal
            no_oxide = save_without(
                dir, growing(same...; options...), metal_fields[end:end]
            )
            @test load(no_oxide, growing(same...; options...)).markers isa
                Erebus.MarkerArrays
            @test_throws Erebus.CheckpointError load(
                no_oxide, growing(other_oxide...; options...)
            )
            no_metal = save_without(dir, growing(same...; options...), metal_fields)
            @test load(no_metal, growing(same...; options...)).markers isa
                Erebus.MarkerArrays
            for rock in (other_oxide, other_metal)
                @test_throws Erebus.CheckpointError load(
                    no_metal, growing(rock...; options...)
                )
            end
        end
    end
end

@testset "A restart compares the amounts of iron, FeS and FeO" begin
    start = mix_body_config(ROCK_MIXES[3]; flow=true)
    implicit = RMV.with_fields(start; rock_mix=RockMixConfig())
    function added(iron, sulfide, FeO)
        return RMV.with_fields(
            start;
            accretion=RMV.with_fields(
                start.accretion;
                w_metal_iron_accreted=iron,
                w_metal_sulfide_accreted=sulfide,
                w_silicate_FeO_accreted=FeO,
            ),
        )
    end
    for same in (start, added(12.0, 8.0, NaN), added(12.0, 8.0, 7.0))
        @test isempty(Erebus.compare_restart_configs(implicit, same))
        @test isempty(Erebus.compare_restart_configs(same, implicit))
    end
    # 18 wt% iron stands for 4 wt% FeO, not for the 7 wt% of the rock at the start
    @test isempty(
        Erebus.compare_restart_configs(added(18.0, 3.0, NaN), added(18.0, 3.0, 4.0))
    )
    @test !isempty(
        Erebus.compare_restart_configs(added(18.0, 3.0, NaN), added(18.0, 3.0, 7.0))
    )
    oxide = added(12.0, 8.0, 6.0)
    @test Erebus.compare_restart_configs(start, oxide) ==
        ["accretion.w_silicate_FeO_accreted"]
    for other in (added(11.0, 9.0, 7.0), mix_body_config(ROCK_MIXES[2]; flow=true))
        @test !isempty(Erebus.compare_restart_configs(start, other))
        @test !isempty(Erebus.compare_restart_configs(other, start))
    end
end

@testset "A file with the metal share 0.20 written out continues" begin
    # Files of runs that did not name their metal hold these 2 numbers
    written(cfg) = RMV.with_fields(
        cfg;
        coreformation=RMV.with_fields(cfg.coreformation; Xfe_bulk=0.20),
        accretion=RMV.with_fields(cfg.accretion; Xfe_bulk_accreted=0.10),
    )
    no_metal = SimulationConfig()
    @test isempty(Erebus.compare_restart_configs(written(no_metal), no_metal))
    metal = SimulationConfig(; coreformation=CoreFormationConfig(; percolation_active=true))
    @test Erebus.compare_restart_configs(written(metal), metal) ==
        ["accretion.Xfe_bulk_accreted", "coreformation.Xfe_bulk"]
    named = SimulationConfig(;
        coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=0.20)
    )
    @test isempty(Erebus.compare_restart_configs(written(metal), named))
end

"""Decay heat of 60Fe per kg of iron [W/kg] at the time `t` [s], for a CI chondrite with 18.2 wt% iron."""
function decay_heat_per_iron(thermo, t)
    lifetime = thermo.t_half_fe / log(2.0)
    return Erebus.Q_radiogenic(
        thermo.f_fe, thermo.ratio_fe, thermo.E_fe, lifetime, t; dt=0.0
    ) / 0.182
end

@testset "Decay heat of 60Fe follows all iron atoms, $(mix.iron) + $(mix.sulfide) wt%" for mix in
                                                                                           ROCK_MIXES

    cfg = mix_body_config(mix; phi0=0.0)
    cfg = RMV.with_fields(
        cfg; thermodynamics=RMV.with_fields(cfg.thermodynamics; hr_al=false, hr_fe=true)
    )
    s = RMV.body_state(cfg)
    s.state.dt = 0.0
    Erebus.radiogenic_heating!(s.state, s.coords, cfg)
    core = s.state.markers.core
    m = findfirst(<(3), core.tm)
    per_iron = decay_heat_per_iron(cfg.thermodynamics, s.state.timesum)
    rho = mix_solid_by_hand(mix).rho * (1.0 - core.phim[m])
    @test core.phim[m] <= 1.0e-3
    @test isapprox(core.hrtotalm[m], rho * per_iron * mix.all_iron / 100.0; rtol=1.0e-4)
end

@testset "Bound water does not change the decay heat of 60Fe, redox $active" for active in (
    true, false
)
    mix = ROCK_MIXES[3]
    for X0 in (0.0, 0.8)
        cfg = mix_body_config(mix; X0, redox=RedoxConfig(; active))
        thermodynamics = RMV.with_fields(cfg.thermodynamics; hr_al=false, hr_fe=true)
        cfg = RMV.with_fields(cfg; thermodynamics)
        (; state, coords) = RMV.body_state(cfg)
        core = state.markers.core
        state.dt = 0.0
        Erebus.radiogenic_heating!(state, coords, cfg)
        solid = Erebus.solid_rock_volume.(core.n_rock_m, core.XWsolidm, core.v_metal_m)
        power = sum(core.hrtotalm .* solid ./ (1.0 .- core.phim))
        silicate = sum(core.n_rock_m) * Erebus.VDˢ * MIX_RHO_SIL
        iron = silicate / 0.80 * mix.all_iron / 100.0
        per_iron = decay_heat_per_iron(cfg.thermodynamics, state.timesum)
        @test isapprox(power, iron * per_iron; rtol=1.0e-4)
        @test all(core.XWsolidm[core.tm .< 3] .== X0)
    end
end

@testset "Decay heat of 60Fe follows the iron of each rock" for active in (true, false)
    accretion = AccretionConfig(;
        active=true,
        track_accretion_time=false,
        w_metal_iron_accreted=0.0,
        w_metal_sulfide_accreted=16.0,
        w_silicate_FeO_accreted=13.0,
    )
    base = mix_body_config(ROCK_MIXES[4]; accretion)
    th = RMV.with_fields(base.thermodynamics; hr_al=false, hr_fe=true)
    cfg = RMV.with_fields(base; thermodynamics=th, redox=RedoxConfig(; active))
    (; state, coords) = RMV.body_state(cfg)
    markers, geo = state.markers, cfg.geometry
    core = markers.core
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    core.tm[r .> 0.7 * geo.rplanet] .= 3
    old = findfirst(<(3), core.tm)
    air = core.tm .> 2
    Erebus.advance_accretion_boundary!(
        0.7 * geo.rplanet,
        0.2 * geo.rplanet,
        markers;
        cfg,
        coords,
        geo.xcenter,
        geo.ycenter,
        XWsolid_accreted=0.0,
    )
    new = findfirst(air .& (core.tm .< 3))
    state.dt = 0.0
    Erebus.radiogenic_heating!(state, coords, cfg)
    tau = th.t_half_fe / log(2.0)
    power = th.f_fe * th.ratio_fe * th.E_fe * exp(-state.timesum / tau) / (tau * 0.182)
    for (m, mix) in ((old, ROCK_MIXES[4]), (new, ROCK_MIXES[1]))
        iron =
            mix.iron + mix.sulfide * MIX_FE / (MIX_FE + MIX_S) + mix.FeO * MIX_FE / MIX_FEO
        rho = mix_solid_by_hand(mix).rho * (1.0 - core.phim[m])
        @test isapprox(core.hrtotalm[m], power * rho * iron / 100.0; rtol=1.0e-10)
    end
    if active
        # Transfer all the iron of the initial FeO to metal at constant dry volume.
        redox = markers.groups.redox
        n = redox.nFe2_m[old] + redox.nFe3_m[old]
        redox.nFe2_m[old] = redox.nFe3_m[old] = 0.0
        redox.nFe0_m[old] += n
        before = core.hrtotalm[old]
        Erebus._move_melt_iron!(redox, markers.groups.metal, nothing, old, n, MIX_RHO_SIL)
        Erebus.radiogenic_heating!(state, coords, cfg)
        @test isapprox(core.hrtotalm[old], before; rtol=1.0e-10)
    else
        mktempdir() do dir
            path = Erebus.save_state(joinpath(dir, "accreted.jld2"), state, coords, cfg)
            saved, _, _ = Erebus.load_simulation_state(path; current_cfg=cfg)
            fill!(saved.markers.core.hrtotalm, 0.0)
            Erebus.radiogenic_heating!(saved, coords, cfg)
            @test isapprox(
                saved.markers.core.hrtotalm[new], core.hrtotalm[new]; rtol=1.0e-12
            )
            with_redox = RMV.with_fields(cfg; redox=RedoxConfig(; active=true))
            restarted = Erebus.load_simulation_state(
                path; current_cfg=with_redox, force_restart_config=true
            )[1].markers
            for (m, mix) in ((old, ROCK_MIXES[4]), (new, ROCK_MIXES[1]))
                held = mix_of_marker(restarted, m)
                @test isapprox(held.FeO, mix.FeO; rtol=1.0e-12)
                @test isapprox(held.iron, mix.iron; atol=1.0e-12)
            end
            data = Erebus.JLD2.load(path)
            delete!(data, "w_Fe_silicate0_m")
            for target in (cfg, with_redox)
                @test_throws Erebus.CheckpointError Erebus.restore_checkpoint_markers(
                    data, core, target
                )
            end
        end
    end
end

@testset "Decay heat of 26Al stays with the silicate, $(mix.iron) + $(mix.sulfide) wt%" for mix in
                                                                                            ROCK_MIXES

    base = mix_body_config(mix; phi0=0.0)
    cfg = RMV.with_fields(
        base;
        thermodynamics=RMV.with_fields(base.thermodynamics; hr_al=true, hr_fe=false),
        coreformation=CoreFormationConfig(; percolation_active=true),
    )
    s = RMV.body_state(cfg)
    s.state.dt = 0.0
    Erebus.radiogenic_heating!(s.state, s.coords, cfg)
    core, thermo = s.state.markers.core, cfg.thermodynamics
    m = findfirst(<(3), core.tm)
    per_rock = Erebus.Q_radiogenic(
        thermo.f_al,
        thermo.ratio_al,
        thermo.E_al,
        thermo.t_half_al / log(2.0),
        s.state.timesum;
        dt=0.0,
    )
    # f_al counts CI rock with 18.2 wt% metal: metal beyond that dilutes the heat of the rock
    metal = (mix.iron + mix.sulfide) / 100.0
    held = metal > 0.182 ? (1.0 - metal) / (1.0 - 0.182) : 1.0
    rho = mix_solid_by_hand(mix).rho * (1.0 - core.phim[m])
    @test core.phim[m] <= 1.0e-3
    @test isapprox(core.hrtotalm[m], rho * per_rock * held; rtol=1.0e-4)
end

@testset "A step of growth brings rock with its own iron and FeS" begin
    cfg = mix_body_config(
        ROCK_MIXES[3];
        flow=true,
        accretion=AccretionConfig(;
            active=true,
            mode=:linear_radius,
            dR_dt_constant=2.0e-8,
            t_duration_myr=1.0e3,
            R_initial=7.0e3,
            w_metal_iron_accreted=18.0,
            w_metal_sulfide_accreted=3.0,
        ),
    )
    (; state, coords) = RMV.body_state(cfg)
    core = state.markers.core
    air, before = core.tm .== 3, mix_of_marker(state.markers, findfirst(<(3), core.tm))
    state.dt = 5.0e10
    Erebus.accrete!(state, coords, cfg)
    new = findall(air .& (core.tm .< 3))
    @test length(new) > 10
    for (m, iron, sulfide, FeO) in
        ((first(new), 18.0, 3.0, 4.0), (findfirst(.!air), 12.0, 8.0, 7.0))
        held = mix_of_marker(state.markers, m)
        @test isapprox(held.iron, iron; rtol=1.0e-9)
        @test isapprox(held.sulfide, sulfide; rtol=1.0e-9)
        @test isapprox(held.FeO, FeO; rtol=1.0e-9)
        # The volume of metal that the marker carries belongs to that mix
        share = state.markers.groups.metal.Xfe_bulk[m]
        dry = core.n_rock_m[m] * Erebus.VDˢ + core.v_metal_m[m]
        @test isapprox(core.v_metal_m[m], share * dry; rtol=1.0e-12)
    end
end

@testset "Iron joins or leaves the metal, $iron + $sulfide of the volume, $change" for (
        iron, sulfide
    ) in (
        (0.10, 0.12), (0.0, 0.2), (0.0, 0.0), (0.4, 0.0), (0.45, 0.2)
    ),
    change in (0.01, 0.2, 0.0, -0.3, -1.0)
    # Iron takes the place of the same volume of silicate, also above the packing limit. A
    # negative change is the part of the free iron that leaves.
    share = iron + sulfide
    mass = MIX_RHO_FE * iron + MIX_RHO_FES * sulfide
    w_S = share > 0.0 ? sulfide * MIX_RHO_FES * MIX_S / (MIX_FE + MIX_S) / mass : 0.0
    metal = (;
        Xfe_bulk=[share], Xfe_S_m=[1.0e6 * w_S], Xfe_H_m=[1.0], Xfe_C_m=[2.0], Xfe_N_m=[3.0]
    )
    silicate = (; XH2Om=[0.1], XCm=[20.0], XNm=[30.0])
    rock = mass + (1.0 - share) * MIX_RHO_SIL
    dw = change < 0.0 ? change * iron * MIX_RHO_FE / rock : change
    per_kg = Erebus._add_iron_to_metal!(metal, 1, dw, MIX_RHO_SIL, silicate)
    new_iron = iron + dw * rock / MIX_RHO_FE
    new_mass = MIX_RHO_FE * new_iron + MIX_RHO_FES * sulfide
    held = mix_metal_parts(metal, metal.Xfe_bulk)
    @test isapprox(metal.Xfe_bulk[1], new_iron + sulfide; atol=1.0e-14)
    @test isapprox(held.iron[1], new_iron; atol=1.0e-14)
    @test isapprox(held.sulfide[1], sulfide; atol=1.0e-14)
    new_rock = new_mass + (1.0 - new_iron - sulfide) * MIX_RHO_SIL
    @test isapprox(per_kg, rock / new_rock; rtol=1.0e-13)
    # The metal keeps its H, C and N, or gives all to the silicate when it is gone
    gone = iszero(sulfide) && change <= -1.0 && share > 0.0
    @test isequal(iszero(metal.Xfe_bulk[1]), gone || iszero(share) && change <= 0.0)
    ratio = gone ? mass / ((1.0 - share) * MIX_RHO_SIL) : 0.0
    H_to_water = Erebus.M_H2O / (2.0 * Erebus.M_H) * 1.0e-4
    for (element, ppm, oxide, start, unit) in (
        (metal.Xfe_H_m, 1.0, silicate.XH2Om, 0.1, H_to_water),
        (metal.Xfe_C_m, 2.0, silicate.XCm, 20.0, 1.0),
        (metal.Xfe_N_m, 3.0, silicate.XNm, 30.0, 1.0),
    )
        @test isapprox(oxide[1], start + ratio * ppm * unit; rtol=1.0e-13)
        kept = gone ? 0.0 : ppm * mass
        @test isapprox(element[1] * new_mass, kept; rtol=1.0e-13, atol=1.0e-10)
    end
    # Metal cannot lose iron that it does not hold
    @test_throws DomainError Erebus._add_iron_to_metal!(
        metal, 1, -1.01 * new_iron * MIX_RHO_FE / new_rock - 1.0e-6, MIX_RHO_SIL
    )
end

@testset "A rock mix needs the sulfur of its metal" begin
    @test_throws ArgumentError RMV.marker_properties(
        0.1, 0.0, 0.1, 1400.0; rock_mix_active=true
    )
    x, y, tm, metal = [0.0], [0.0], [1], [0.1]
    @test_throws ArgumentError Erebus.compute_core_volatile_budgets(
        x, y, tm, metal, x, x, x, nothing, 1; V_marker=1.0, rock_mix_active=true
    )
    @test_throws ArgumentError Erebus.compute_regional_mineral_modes(
        x, y, tm, [1400.0], metal, nothing, x, x, 1; V_marker=1.0, rock_mix_active=true
    )
end

@testset "Minerals of sulfur-rich metal account for all the mass" begin
    cfg = PhaseTrackingConfig(; active=true)
    for T in (1200.0, 1313.0, 1440.0, 1530.0), w_S in (0.35, MIX_S / (MIX_S + MIX_FE))
        melt = iron_sulfide_melt(T, w_S)
        for (c, n, p) in ((0.0, 0.0, 0.001), (0.01, 0.0, 0.0), (0.007, 0.002, 0.001))
            modes = Erebus.compute_normative_mineral_assemblage(
                T, w_S, c, n, p, cfg; mix_melt=melt
            )
            phases = (
                modes.w_troilite,
                modes.w_schreibersite,
                modes.w_cohenite,
                modes.w_graphite,
                modes.w_nitride,
                modes.w_metal_matrix,
                modes.w_liquid_alloy,
                modes.w_unassigned,
            )
            @test all(x -> 0.0 <= x <= 1.0, phases)
            @test isapprox(sum(phases), 1.0; atol=1.0e-12)
            @test isapprox(modes.w_liquid_alloy, melt.F; atol=1.0e-12)
        end
    end
    # At the end of the melting the sulfur of the last solid is a quotient of 2 round-off errors
    for w_S in (nextfloat(0.35, 2), 0.35, prevfloat(0.35), prevfloat(0.35, 2))
        last_solid = Erebus.compute_normative_mineral_assemblage(
            1500.0, 0.35, 0.01, 0.002, 0.001, cfg; mix_melt=(; F=prevfloat(1.0), w_S)
        )
        @test all(x -> 0.0 <= x <= 1.0, values(last_solid))
    end
    # Solid FeS leaves no room for 64 wt% carbon, although the sum before the melting is 0.99
    melt = iron_sulfide_melt(1350.0, 0.35)
    @test_throws DomainError Erebus.compute_normative_mineral_assemblage(
        1350.0, 0.35, 0.64, 0.0, 0.0, cfg; mix_melt=melt
    )
end

@testset "Sulfur without iron and the N and P of pure FeS" begin
    w_S = MIX_S / (MIX_S + MIX_FE)
    # C, N and P displace 1 wt% of iron, so that its share of S has no host.
    missing = 0.01 * MIX_S / MIX_FE + 0.002 + 0.001
    modes = compute_regional_mineral_modes(
        [0.0, 0.5, 0.99],
        zeros(3),
        ones(Int, 3),
        fill(1200.0, 3),
        fill(0.2, 3),
        fill(w_S * 1.0e6, 3),
        fill(7000.0, 3),
        fill(2000.0, 3),
        3;
        cfg=PhaseTrackingConfig(;
            active=true, bulk_P_ppm=1000.0, r_core_norm=0.25, r_mantle_norm=0.75
        ),
        rplanet=1.0,
        xcenter=0.0,
        ycenter=0.0,
        V_marker=1.0,
        w3d_m=[1.0, 2.0, 3.0],
        rock_mix_active=true,
    )
    mass = 0.2 * MIX_RHO_FES
    @test isapprox(modes.M_core_unassigned, mass * missing; rtol=1.0e-12)
    @test isapprox(modes.M_mantle_unassigned, 2 * mass * missing; rtol=1.0e-12)
    @test isapprox(modes.M_crust_unassigned, 3 * mass * missing; rtol=1.0e-12)
    @test isapprox(modes.M_total_unassigned, 6 * mass * missing; rtol=1.0e-12)
    @test isapprox(modes.M_total_graphite, 6 * mass * 0.007; rtol=1.0e-12)
    @test isapprox(modes.M_total_troilite, 6 * mass * (1 - 0.007 - missing); rtol=1.0e-12)
end

@testset "A trace of FeS cannot hold all the carbon of oxidised metal" for (
    iron, sulfide
) in (
    (0.12, 0.08),
    (0.18, 0.01),
    (0.18, 0.004),
    (0.18, 0.001),
    (0.18, 0.0001),
    (0.18, 1.0e-6),
    (0.18, 1.0e-9),
    (0.18, 0.0),
)
    rho = inv(
        iron / MIX_RHO_FE + sulfide / MIX_RHO_FES + (1 - iron - sulfide) / MIX_RHO_SIL
    )
    share = rho * (iron / MIX_RHO_FE + sulfide / MIX_RHO_FES)
    w_S = sulfide / (iron + sulfide) * MIX_S / (MIX_FE + MIX_S)
    metal = (;
        Xfe_bulk=[share],
        Xfe_S_m=[1.0e6 * w_S],
        Xfe_H_m=[250.0],
        Xfe_C_m=[1000.0],
        Xfe_N_m=[150.0],
    )
    sil = (; XH2Om=[0.0], XCm=[0.0], XNm=[0.0])
    Erebus._add_iron_to_metal!(metal, 1, -iron, MIX_RHO_SIL, sil)
    h, c, n = metal.Xfe_H_m[1], metal.Xfe_C_m[1], metal.Xfe_N_m[1]
    @test h + c + n + metal.Xfe_S_m[1] <= 1.0e6
    # The caller accounts for the change in silicate mass after the transfer.
    water = sil.XH2Om[1] * 1.0e4 * 2.0 * Erebus.M_H / Erebus.M_H2O
    for (before, left, moved, limit) in (
        (250.0, h, water, 1.0e4),
        (1000.0, c, sil.XCm[1], 7.0e4),
        (150.0, n, sil.XNm[1], 4.0e4),
    )
        # The amount of each element that FeS can carry goes to zero with its mass.
        kept = min(before * (iron + sulfide), limit * sulfide)
        @test 0.0 <= left <= limit
        @test isapprox(left * sulfide, kept; rtol=1.0e-10)
        @test isapprox(
            moved * (1 - iron - sulfide), before * (iron + sulfide) - kept; atol=1.0e-10
        )
        if iszero(sulfide)
            @test iszero(left)
        elseif iron < 0.18
            @test iszero(moved)
        end
        @test isapprox(
            left * sulfide + moved * (1 - iron - sulfide),
            before * (iron + sulfide);
            rtol=1.0e-10,
        )
    end
end

@testset "Limits of the iron of a marker" begin
    metal_of(share, w_S) = (;
        Xfe_bulk=[share],
        Xfe_S_m=[1.0e6 * w_S],
        Xfe_H_m=[1.0],
        Xfe_C_m=[2.0],
        Xfe_N_m=[3.0],
    )
    add!(metal, dw) = Erebus._add_iron_to_metal!(metal, 1, dw, MIX_RHO_SIL)
    # Rock cannot hold more metal than its own volume
    @test_throws "more than its volume" add!(metal_of(0.85, 0.0), 0.25)
    # Without silicate there is nothing that takes the iron or its H, C and N
    @test_throws "no silicate" add!(metal_of(1.0, 0.0), -0.5)
    # A trace of iron that rounding leaves is no metal
    metal = metal_of(0.1, 0.0)
    rock = 0.1 * MIX_RHO_FE + 0.9 * MIX_RHO_SIL
    add!(metal, -(1.0 - 5.0e-13) * 0.1 * MIX_RHO_FE / rock)
    @test iszero(metal.Xfe_bulk[1]) && iszero(metal.Xfe_C_m[1])
end

"""
Mass of iron, FeS, H, C and N in each marker, and of its dry rock [kg, kg ppm].
"""
function mix_masses(markers)
    core, (; metal, redox, volatiles) = markers.core, markers.groups
    parts = mix_metal_parts(metal, core.v_metal_m)
    silicate = core.n_rock_m .* Erebus.VDˢ .* MIX_RHO_SIL
    # The silicate holds its H as water, in percent of its weight
    H_ppm = volatiles.XH2Om .* 1.0e4 .* (2.0 * Erebus.M_H / Erebus.M_H2O)
    return (;
        iron=parts.iron .* MIX_RHO_FE,
        sulfide=parts.sulfide .* MIX_RHO_FES,
        H=parts.mass .* metal.Xfe_H_m .+ silicate .* H_ppm,
        C=parts.mass .* metal.Xfe_C_m .+ silicate .* volatiles.XCm,
        N=parts.mass .* metal.Xfe_N_m .+ silicate .* volatiles.XNm,
        rock=parts.mass .+ silicate,
        Fe0=copy(redox.nFe0_m),
        oxide=redox.nFe2_m .+ redox.nFe3_m,
    )
end

"""
Test that iron only moved between silicate and metal of the markers `rock`, from one set of
masses and iron amounts [mol per kg of rock] to the next, and that `elements` left no marker.
"""
function test_iron_budget(before, after, rock; elements=(:sulfide, :H, :C, :N))
    metal_iron(state) = state.Fe0 .* state.rock .* MIX_FE .* 1.0e-3
    all_iron(state) = (state.Fe0 .+ state.oxide) .* state.rock
    few = 1.0e-12 * maximum(before.rock[rock])
    @test isapprox(after.iron[rock], metal_iron(after)[rock]; rtol=1.0e-9, atol=few)
    @test isapprox(all_iron(after)[rock], all_iron(before)[rock]; rtol=1.0e-9)
    for name in elements
        @test isapprox(after[name][rock], before[name][rock]; rtol=1.0e-9)
    end
    return nothing
end

const VOLATILE_ROCK = (;
    volatiles=VolatilesConfig(; active=true), melting=MeltingConfig(; active=true)
)
const LITTLE_IRON = (; iron=0.83, sulfide=0.0, FeO=12.0)

"""
Carbon outside of the metal [mol] and electrons that the iron and the carbon of the markers gave
away [mol], from Fe(2+) and carbon as the zero: Fe(0) -2, Fe(3+) 1, CO 2, CO2 4, CH4 -4.
"""
function carbon_and_valence((; core, groups))
    (; metal, redox, hcnspo) = groups
    silicate = core.n_rock_m .* Erebus.VDˢ .* MIX_RHO_SIL
    rock = mix_metal_parts(metal, core.v_metal_m).mass .+ silicate
    (; nC_graphite_m, nCO_m, nCO2_m, nCH4_m) = redox
    in_species = nC_graphite_m .+ nCO_m .+ nCO2_m .+ nCH4_m
    return (;
        carbon=silicate .* (hcnspo.X_refr_C_m ./ Erebus.M_C .+ in_species),
        iron=rock .* (redox.nFe3_m .- 2.0 .* redox.nFe0_m),
        gas=silicate .* (2.0 .* nCO_m .+ 4.0 .* nCO2_m .- 4.0 .* nCH4_m),
    )
end

@testset "Carbon takes as many electrons as iron gives, $T K, volatiles $wet, metal gone $gone" for T in
                                                                                                    (
        1300.0, 700.0
    ),
    wet in (true, false),
    gone in (0.0, 0.5)

    refractory = RefractoryConfig(; active=true, kinetics_active=true)
    base = mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05, T0=T, refractory)
    cfg = wet ? RMV.with_fields(base; VOLATILE_ROCK...) : base
    s = RMV.body_state(cfg)
    (; core, groups) = markers = s.state.markers
    rock = findall((core.tm .< 3) .& (core.n_rock_m .> 0.0))
    # Metal that flowed out of the marker since its redox state was set cannot react
    groups.metal.Xfe_bulk[rock] .*= 1.0 - gone
    Erebus.trade_silicate_for_metal!(core, groups.metal.Xfe_bulk)
    parts = mix_metal_parts(groups.metal, core.v_metal_m)
    silicate = core.n_rock_m .* Erebus.VDˢ .* MIX_RHO_SIL
    free = parts.iron .* MIX_RHO_FE ./ (parts.mass .+ silicate) ./ (1.0e-3 * MIX_FE)
    start = carbon_and_valence(markers)
    left = start.iron .+ 2.0 .* (parts.mass .+ silicate) .* (groups.redox.nFe0_m .- free)
    # Organic S and P take no part in the reaction
    (; X_refr_S_m, X_refr_P_m) = groups.hcnspo
    sulfur, phosphorus = silicate .* X_refr_S_m, silicate .* X_refr_P_m
    s.state.dt = 1000.0 * RMV.YEAR_S
    Erebus.update_pyrolysis!(s.state, s.coords, cfg)
    after = carbon_and_valence(markers)
    moved = after.gas .- start.gas
    # The iron can give 3 electrons per Fe(0) and 1 per Fe(2+): 9.2 mol per kg of silicate
    @test all(x -> 0.01 < abs(x) < 9.3, moved[rock] ./ silicate[rock])
    @test isapprox(after.carbon[rock], start.carbon[rock]; rtol=1.0e-9)
    @test isapprox((after.iron .- left)[rock], .-moved[rock]; rtol=1.0e-7)
    silicate_after = core.n_rock_m .* Erebus.VDˢ .* MIX_RHO_SIL
    @test minimum(sulfur[rock]) > 0.0 && minimum(phosphorus[rock]) > 0.0
    @test isapprox((silicate_after .* X_refr_S_m)[rock], sulfur[rock]; rtol=1.0e-12)
    @test isapprox((silicate_after .* X_refr_P_m)[rock], phosphorus[rock]; rtol=1.0e-12)
end

"""
Give the metal and the silicate of all markers H, C and N.

The silicate gets so little water that its melt can hold it at the low pressure of the body.
"""
function fill_volatiles!((; metal, volatiles))
    metal.Xfe_H_m .= 100.0
    metal.Xfe_C_m .= 200.0
    metal.Xfe_N_m .= 300.0
    volatiles.XH2Om .= 0.004
    volatiles.XCm .= 40.0
    volatiles.XNm .= 3.0
    return nothing
end

@testset "The metal of a mix counts also when only the mix is given" begin
    refractory = RefractoryConfig(; active=true, kinetics_active=true)
    cfg = mix_body_config(ROCK_MIXES[3]; phi0=0.05, T0=700.0, refractory, VOLATILE_ROCK...)
    states = map((true, false)) do both
        s = RMV.body_state(cfg)
        (; core, groups) = s.state.markers
        (; metal, redox, hcnspo, volatiles) = groups
        rock = findall(<(3), core.tm)
        fill_volatiles!(groups)
        metal.Xfe_bulk[rock] .*= 0.5
        given = both ? (; metal.Xfe_bulk) : (;)
        no_flow = RMV.with_fields(cfg.redox; segregation_redox=false)
        Erebus.update_marker_redox!(
            redox,
            core.tkm,
            core.pfm0,
            no_flow;
            mix_metal=metal,
            rhosolid=MIX_RHO_SIL,
            given...,
        )
        # Fe(0) cannot be more than the free iron that is left
        w = metal_volume_to_mass_fraction(
            metal.Xfe_bulk[rock[1]],
            metal_phase_density(metal.Xfe_S_m[rock[1]] * 1.0e-6),
            MIX_RHO_SIL,
        )
        @test isapprox(redox.nFe0_m[rock[1]], w * 0.6 / (1.0e-3 * MIX_FE); rtol=1.0e-9)
        Erebus.update_marker_pyrolysis!(
            core.tkm,
            1000.0 * RMV.YEAR_S,
            core.phim,
            hcnspo.X_refr_C_m,
            hcnspo.X_refr_N_m,
            hcnspo.X_refr_H_m,
            cfg.refractory;
            redox_props=redox,
            redox_cfg=cfg.redox,
            rhosolid=MIX_RHO_SIL,
            mix_metal=metal,
            volatiles.XH2Om,
            volatiles.XCm,
            volatiles.XNm,
            given...,
        )
        return (; metal.Xfe_bulk, redox.nFe0_m, redox.nCO_m, volatiles.XH2Om, volatiles.XCm)
    end
    @test isequal(states[1], states[2])
end

@testset "Hot rock whose melt takes iron from the metal keeps all else, $(mix.iron) wt% iron" for (
    mix, iron_left
) in (
    (ROCK_MIXES[3], true), (LITTLE_IRON, false)
)
    refractory = RefractoryConfig(; active=true, kinetics_active=true)
    cfg = mix_body_config(mix; phi0=0.01, T0=1800.0, refractory, VOLATILE_ROCK...)
    s = RMV.body_state(cfg)
    markers = s.state.markers
    (; metal, redox, volatiles) = markers.groups
    rock = findall(<(3), markers.core.tm)
    fill_volatiles!(markers.groups)
    # Graphite next to the threshold of its buffer: the mass of the silicate decides
    redox.nC_graphite_m .= 1.001e-6 / Erebus.M_C
    foreach(x -> x .= 1.0e-4, (redox.nCO_m, redox.nCO2_m, redox.nCH4_m))
    foreach(x -> x .= 0.01, (volatiles.XSm, volatiles.X_graphite_m))
    # More Fe3+ than the melt can hold beside metal takes iron out of the metal
    redox.nFe3_m[rock] .+= 0.4 .* redox.nFe2_m[rock]
    redox.nFe2_m[rock] .*= 0.6
    before = mix_masses(markers)
    # The metal gives H, C and N to the silicate; the other 11 amounts are of the silicate alone
    own = Base.structdiff(
        Erebus.silicate_amounts(markers), NamedTuple{(:XH2Om, :XCm, :XNm)}((1, 1, 1))
    )
    @test isequal(count(!isnothing, values(own)), 11)
    @test all(x -> all(>(0.0), x[rock]), own)
    held() = map(x -> x[rock] .* markers.core.n_rock_m[rock], own)
    own_before = held()
    # Fe(0) is the free iron of the rock, and not the iron of the FeS
    @test isapprox(
        before.Fe0[rock], fill(10.0 * mix.iron / MIX_FE, length(rock)); rtol=1.0e-9
    )
    for _ in 1:2
        Erebus.interpolate_markers_to_grid!(s.state, s.coords, cfg)
        after = mix_masses(markers)
        @test all(iszero.(after.iron[rock]) .!= iron_left)
        @test maximum(after.Fe0[rock]) < 0.98 * before.Fe0[rock[1]]
        test_iron_budget(before, after, rock)
        @test all(isapprox(x, x0; rtol=1.0e-9) for (x, x0) in zip(held(), own_before))
        # The oxygen fugacity belongs to the iron and the carbon at the end of the reaction
        for m in rock[1:97:end]
            c = Erebus.marker_redox_components(
                redox.nFe0_m[m],
                redox.nFe2_m[m],
                redox.nFe3_m[m];
                n_C_graphite=redox.nC_graphite_m[m],
                n_CO=redox.nCO_m[m],
                n_CO2=redox.nCO2_m[m],
                n_CH4=redox.nCH4_m[m],
            )
            (; tkm, pfm0) = markers.core
            @test isapprox(
                redox.deltaIW_m[m], Erebus.local_delta_iw(c, tkm[m], pfm0[m]); atol=1.0e-9
            )
        end
        # H, C and N of metal that is gone are in the silicate
        @test iron_left || all(iszero, metal.Xfe_C_m[rock])
    end
end

@testset "Organic matter moves iron between FeO and metal, $T0 K, $(mix.iron) wt% iron" for (
    T0, mix, organic, Fe0
) in (
    # Hot carbon takes the oxygen of FeO: of 0.97 mol/kg of FeO, most turns to iron
    (1300.0, ROCK_MIXES[3], nothing, (2.9, 3.12)),
    # Below 900 K carbon gas binds H and takes 4 electrons. Of 0.20 mol/kg of carbon 40 % is
    # gas. The rock holds 80 % silicate, so this is 0.06 mol per kg of rock, which turns 0.12 of
    # the 2.15 mol/kg of iron to FeO
    (700.0, ROCK_MIXES[3], (; C=3.0e-3, H=1.2e-3), (2.02, 2.04)),
    # 0.66 mol/kg of carbon gas, half of it with H, can use more than the 0.15 mol/kg of iron
    (700.0, LITTLE_IRON, (; C=2.0e-2, H=1.1e-2), (0.0, 0.0)),
)
    base = mix_body_config(mix; flow=true, phi0=0.05, T0, VOLATILE_ROCK...)
    # Another melting interval than the default, and a temperature inside it
    cfg = RMV.with_fields(
        base;
        coreformation=RMV.with_fields(base.coreformation; dT_metal=80.0),
        refractory=RefractoryConfig(; active=true, kinetics_active=true),
    )
    s = RMV.body_state(cfg)
    markers = s.state.markers
    (; metal, redox) = markers.groups
    rock = findall(<(3), markers.core.tm)
    fill_volatiles!(markers.groups)
    if organic !== nothing
        markers.groups.hcnspo.X_refr_C_m[rock] .= organic.C
        markers.groups.hcnspo.X_refr_H_m[rock] .= organic.H
    end
    before = mix_masses(markers)
    s.state.dt = 1000.0 * RMV.YEAR_S
    Erebus.update_pyrolysis!(s.state, s.coords, cfg)
    after = mix_masses(markers)
    @test Fe0[1] <= minimum(after.Fe0[rock]) <= Fe0[2]
    # The gas of the organic matter gives its N and H to the silicate, and its C to the redox state
    test_iron_budget(before, after, rock; elements=(:sulfide, :C))
    # The molten part is that of the new metal, by the lever rule in the first 80 K of melting
    for m in rock[1:97:end]
        w_S = metal.Xfe_S_m[m] * 1.0e-6
        melt = iron_sulfide_melt(T0, w_S; dT_metal=80.0)
        @test isapprox(melt.F, max(0.0, T0 - 1263.0) / 80.0 * w_S / melt.w_S; rtol=1.0e-9)
        ratio = metal_phase_density(w_S) / metal_phase_density(melt.w_S)
        @test isapprox(metal.Xfem[m], metal.Xfe_bulk[m] * melt.F * ratio; rtol=1.0e-9)
    end
end

@testset "The decay heat of a step belongs to the metal at its start" begin
    cfg = mix_body_config(ROCK_MIXES[3]; phi0=0.05)
    s = RMV.body_state(cfg)
    (; state, coords, ws) = s
    state.dt = 1000.0 * RMV.YEAR_S
    Erebus.interpolate_markers_to_grid!(
        state, coords, cfg; p2m_workspace=ws.p2m, ws.interp_arrays
    )
    Erebus.radiogenic_heating!(state, coords, cfg)
    Erebus.snapshot_radiogenic_step_start!(ws, state, cfg)
    (; core, groups) = state.markers
    heat, rock = copy(core.hrtotalm), findall(<(3), core.tm)
    # A reaction inside the step gives the metal more iron and less sulfur
    groups.metal.Xfe_bulk[rock] .*= 1.2
    groups.metal.Xfe_S_m[rock] .*= 0.8
    groups.redox.nFe2_m[rock] .*= 0.4
    groups.redox.nFe3_m[rock] .*= 0.7
    ferrous, ferric = copy(groups.redox.nFe2_m), copy(groups.redox.nFe3_m)
    changed = copy(groups.metal.Xfe_S_m)
    Erebus._update_radiogenic_heating_for_dt!(state, coords, cfg, ws)
    @test isapprox(core.hrtotalm[rock], heat[rock]; rtol=1.0e-12)
    @test isequal(groups.metal.Xfe_S_m, changed)
    @test isequal(groups.redox.nFe2_m, ferrous)
    @test isequal(groups.redox.nFe3_m, ferric)
end

@testset "A repeated reaction starts from the metal and the sulfur of the step start" begin
    s = RMV.body_state(mix_body_config(ROCK_MIXES[3]; flow=true, phi0=0.05))
    (; state, ws, cfg) = s
    metal = state.markers.groups.metal
    share, sulfur = copy(metal.Xfe_bulk), copy(metal.Xfe_S_m)
    Erebus.snapshot_step_start_inventories!(ws, state, cfg)
    Erebus._keep_rock_before_exchange!(state, ws)
    for restore! in
        (Erebus._restore_step_start_redox!, Erebus._restore_rock_before_exchange!)
        metal.Xfe_bulk .*= 0.9
        metal.Xfe_S_m .*= 0.8
        restore!(state, cfg, ws)
        @test isequal(metal.Xfe_bulk, share)
        @test isequal(metal.Xfe_S_m, sulfur)
    end
end

@testset "Phase tracking melts the metal by the phase diagram, $T K" for T in
                                                                         (1300.0, 1400.0)
    # 1 marker with 1 m^3 of rock in the middle of a body
    tracking = PhaseTrackingConfig(; active=true, bulk_P_ppm=0.0)
    function minerals(w_S)
        modes = compute_regional_mineral_modes(
            [0.0],
            [0.0],
            [1],
            [T],
            [0.2],
            [1.0e6 * w_S],
            [0.0],
            [0.0],
            1;
            cfg=tracking,
            rplanet=100.0,
            xcenter=0.0,
            ycenter=0.0,
            V_marker=1.0,
            w3d_m=[1.0],
            rock_mix_active=true,
        )
        metal = 0.2 * metal_phase_density(w_S)
        return (;
            liquid=modes.M_core_liquid_alloy / metal,
            troilite=modes.M_core_troilite / metal,
            iron=modes.M_core_metal_matrix / metal,
            modes.classification,
        )
    end
    # Pure iron melts at 1809 K and pure FeS at 1463 K
    @test isapprox(minerals(0.0).iron, 1.0; rtol=1.0e-12)
    @test isapprox(minerals(MIX_S / (MIX_FE + MIX_S)).troilite, 1.0; rtol=1.0e-9)
    @test minerals(0.0).classification !== :magmatic_differentiated
    # The default metal: melt, FeS that is left and iron that is left add up to the metal
    w_S = 0.08 * MIX_S / (MIX_FE + MIX_S) / 0.20
    melt = iron_sulfide_melt(T, w_S)
    found = minerals(w_S)
    left = 0.40 - melt.F * melt.w_S * (MIX_FE + MIX_S) / MIX_S
    @test 0.1 < melt.F < 0.6
    @test isapprox(found.liquid, melt.F; rtol=1.0e-9)
    @test isapprox(found.troilite, left; rtol=1.0e-9, atol=1.0e-12)
    @test isapprox(found.iron, 1.0 - melt.F - left; rtol=1.0e-9)
end

@testset "Nitrogen in the metal keeps to the limit of the melt, not of the whole metal" begin
    T, P = 1500.0, 1.0e7
    w_S = 0.08 * MIX_S / (MIX_FE + MIX_S) / 0.20
    nitrogen = [0.0]
    share = mix_solid_by_hand(ROCK_MIXES[3]).share
    markers = (; groups=(; metal=(; Xfe_bulk=[share], Xfe_S_m=[1.0e6 * w_S])))
    mix_marker_properties(
        markers,
        1,
        1.0e-3,
        T;
        pm=[P],
        Fm=[0.0],
        melting_active=true,
        T_solidus_val=[1400.0, 1400.0, 1400.0],
        T_liquidus_val=[1800.0, 1800.0, 1800.0],
        volatiles_active=true,
        metal_partition_cfg=MetalPartitionConfig(; active=true, equilibration_rate=1.0),
        XH2Om=[0.0],
        XCm=[0.0],
        XNm=[5.0e5],
        XSm=[0.0],
        Xfe_H_m=[0.0],
        Xfe_C_m=[0.0],
        Xfe_N_m=nitrogen,
        deltaIW_m=[-1.0],
    )
    limit(w) = Erebus.compute_alloy_nitrogen_saturation_ppmw(T, P, w)
    @test isapprox(nitrogen[1], limit(iron_sulfide_melt(T, w_S).w_S); rtol=1.0e-9)
    @test limit(w_S) > 1.2 * nitrogen[1]
end

@testset "Accreted rock holds the mix of the start, or its own" begin
    # Molten metal at 1400 K [wt% of the dry rock], as in `ROCK_MIXES`
    own = (; iron=18.0, sulfide=3.0, FeO=4.0, molten=3.59)
    for (accretion, held) in (
        (AccretionConfig(; active=true), (; ROCK_MIXES[3]..., molten=9.59)),
        (
            AccretionConfig(;
                active=true, w_metal_iron_accreted=18.0, w_metal_sulfide_accreted=3.0
            ),
            own,
        ),
        (
            AccretionConfig(;
                active=true,
                w_metal_iron_accreted=12.0,
                w_metal_sulfide_accreted=8.0,
                w_silicate_FeO_accreted=0.0,
            ),
            (; iron=12.0, sulfide=8.0, FeO=0.0, molten=9.59),
        ),
    )
        cfg = mix_body_config(ROCK_MIXES[3]; flow=true, accretion)
        s = RMV.body_state(cfg)
        markers, geo = s.state.markers, cfg.geometry
        core = markers.core
        # The outer 30 % of the body are not there yet
        r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
        core.tm[r .> 0.7 * geo.rplanet] .= 3
        air = core.tm .> 2
        n = Erebus.advance_accretion_boundary!(
            0.7 * geo.rplanet,
            0.2 * geo.rplanet,
            markers;
            cfg,
            s.coords,
            geo.xcenter,
            geo.ycenter,
            T_accreted=1400.0,
        )
        new = findall(air .& (core.tm .< 3))
        @test length(new) == n && n > 10
        for m in (first(new), last(new))
            found = mix_of_marker(markers, m)
            @test isapprox(found.iron, held.iron; rtol=1.0e-9)
            @test isapprox(found.sulfide, held.sulfide; rtol=1.0e-9)
            @test isapprox(found.FeO, held.FeO; rtol=1.0e-9)
            @test isapprox(found.free_iron, held.iron * 10.0 / MIX_FE; rtol=1.0e-9)
            # The melt holds 30.4371 wt% sulfur at 1400 K (Buono & Walker 2011, Eq. 1)
            metal = markers.groups.metal
            share, w_S = metal.Xfe_bulk[m], metal.Xfe_S_m[m] * 1.0e-6
            rock = share * metal_phase_density(w_S) + (1.0 - share) * MIX_RHO_SIL
            molten = 100.0 * metal.Xfem[m] * metal_phase_density(0.304371) / rock
            @test isapprox(molten, held.molten; atol=0.01)
        end
        # The next step takes the FeO as it is, also when there is none
        Erebus.interpolate_markers_to_grid!(s.state, s.coords, cfg)
        @test isapprox(mix_of_marker(markers, last(new)).FeO, held.FeO; rtol=1.0e-9)
    end
end

@testset "Organic sulfur and phosphorus of an alloy given by volume" begin
    base = RMV.metal_body_config(; x=0.2, flow=true, phi0=0.05, T0=1750.0, reaction=false)
    refractory = RefractoryConfig(;
        active=true,
        kinetics_active=true,
        f_refr_C=0.03,
        f_refr_H=0.001,
        f_refr_N=0.001,
        f_refr_S=0.005,
        f_refr_P=0.002,
    )
    cfg = RMV.with_fields(
        base;
        redox=RedoxConfig(; active=true),
        coreformation=CoreFormationConfig(; percolation_active=true, Xfe_bulk=0.2),
        refractory,
        VOLATILE_ROCK...,
    )
    (; state, coords) = RMV.body_state(cfg)
    (; core, groups) = state.markers
    (; metal, hcnspo) = groups
    rock = core.tm .< 3
    @test count(rock) > 100 && !Erebus.has_rock_mix(cfg)
    metal_before = metal.Xfe_bulk[rock]
    @test all(isequal(0.2), metal_before)
    state.dt = 1000.0 * RMV.YEAR_S
    Erebus.update_pyrolysis!(state, coords, cfg)
    @test all(metal.Xfe_bulk[rock] .> metal_before)
    @test all(isequal(refractory.f_refr_S), hcnspo.X_refr_S_m[rock])
    @test all(isequal(refractory.f_refr_P), hcnspo.X_refr_P_m[rock])
end

@testset "Iron inventory of an alloy given by volume before reduction" begin
    # Reduction can exhaust FeO to the last bit, which determines the oxygen fugacity.
    redox = Erebus.setup_marker_redox_properties(
        1,
        RedoxConfig(; active=true, initial_x_ferric=0.0);
        initial_xfe_bulk=[0.2],
        rho_metal=7000.0,
        rhosolid=3000.0,
    )
    silicate = 1.0 - 1400.0 / 3800.0
    kg_per_mol = Float64(71844 // 1000000)
    @test isequal(redox.nFe2_m[1], silicate * 0.15 / kg_per_mol)
    @test iszero(redox.nFe3_m[1])
    @test isapprox(redox.nFe0_m[1] * Erebus.M_Fe, 1400.0 / 3800.0; rtol=1.0e-14)
end

@testset "A metal share by volume gives the rock with a eutectic metal" begin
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
        # Above 26 wt% iron the silicate has no FeO, and a silicate can be all FeO
        for (iron, FeO, share) in
            ((25.0, NaN, 0.5 / 75.0), (30.0, NaN, 0.0), (30.0, 70.0, 1.0))
            mix = RockMixConfig(;
                w_metal_iron=iron, w_metal_sulfide=0.0, w_silicate_FeO=FeO
            )
            cfg = SimulationConfig(; coreformation=percolating(), rock_mix=mix)
            @test isapprox(Erebus.start_rock(cfg).w_FeO_silicate, share; atol=1.0e-14)
            @test Erebus.start_rock(cfg).w_FeO_silicate <= 1.0
        end
        @test valid(; w_metal_iron=0.0, w_metal_sulfide=0.0) === nothing
        @test valid(; w_metal_iron=0.0, w_metal_sulfide=16.0) === nothing
        @test valid(; w_metal_iron=18.0, w_metal_sulfide=0.0) === nothing
    end
    @testset "Packing of the accreted rock with accretion active = $active" for active in (
        true, false
    )
        cfg = SimulationConfig(;
            coreformation=percolating(),
            accretion=AccretionConfig(;
                active, w_metal_iron_accreted=90.0, w_metal_sulfide_accreted=1.0
            ),
        )
        @test_throws ArgumentError validate_config(cfg)
        @test_throws "accretion.w_metal_iron_accreted" validate_config(cfg)
        @test_throws "phi_pack" validate_config(cfg)
    end
    @testset "The two rock types use the same silicate density" begin
        densities = MaterialConfig().rhosolidm
        @test isequal(densities[1], densities[2])
        cfg = SimulationConfig(;
            coreformation=percolating(),
            materials=MaterialConfig(; rhosolidm=Base.setindex(densities, 3700.0, 2)),
        )
        @test_throws "Overriding [materials]" validate_config(cfg)
    end
    @testset "refused: $(NamedTuple(bad))" for bad in (
        (; w_metal_iron=-1.0, w_metal_sulfide=8.0),
        (; w_metal_iron=12.0, w_metal_sulfide=-1.0e-9),
        (; w_metal_iron=Inf, w_metal_sulfide=8.0),
        (; w_metal_iron=101.0, w_metal_sulfide=0.0),
        (; w_metal_iron=60.0, w_metal_sulfide=50.0),
        # More metal than flowing metal can fill, 65 vol%
        (; w_metal_iron=85.0, w_metal_sulfide=1.0, w_silicate_FeO=0.0),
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
    @testset "random amounts are taken when a rock can hold them, and refused else" begin
        rng = Random.Xoshiro(20261228)
        special = (NaN, Inf, -Inf, -1.0e-12, 0.0, -0.0, 100.0, 100.0 + 1.0e-6, 1.0e300)
        draw() = rand(rng) < 0.25 ? rand(rng, special) : 60.0 * rand(rng)^2
        n_taken = 0
        for _ in 1:3000
            iron, sulfide, FeO = draw(), draw(), draw()
            fe, fes = isnan(iron) && isnan(sulfide) ? (12.0, 8.0) : (iron, sulfide)
            oxide = isnan(FeO) ? max(0.0, 13.0 - fe / 2.0) : FeO
            share = (fe / MIX_RHO_FE + fes / MIX_RHO_FES)
            share /= share + (100.0 - fe - fes) / MIX_RHO_SIL
            # Moving metal needs a share by volume of at most 0.65
            holds =
                isnan(iron) == isnan(sulfide) &&
                all(w -> 0.0 <= w <= 100.0, (fe, fes, oxide)) &&
                fe + fes + oxide <= 100.0 &&
                share <= 0.65
            inputs = (; w_metal_iron=iron, w_metal_sulfide=sulfide, w_silicate_FeO=FeO)
            taken = try
                valid(; inputs...) === nothing
            catch err
                err isa ArgumentError || rethrow()
                false
            end
            taken == holds || @info "Amounts with the wrong answer" inputs taken holds
            @test taken == holds
            taken || continue
            n_taken += 1
            rock = Erebus.start_rock(
                SimulationConfig(;
                    coreformation=percolating(), rock_mix=RockMixConfig(; inputs...)
                ),
            )
            @test isapprox(rock.share, share; atol=1.0e-12)
            @test isapprox(rock.w_metal, (fe + fes) / 100.0; atol=1.0e-12)
        end
        @test 500 < n_taken < 2500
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
    @testset "refused: settings of 1 kind of metal, $(name)" for (name, config) in (
        (
            "metal_density_mode",
            (; coreformation=percolating(; metal_density_mode=:constant)),
        ),
        ("dT_metal", (; coreformation=percolating(; dT_metal=200.1))),
        (
            "initial_metal_s_ppm",
            (;
                coreformation=percolating(),
                metal_partition=MetalPartitionConfig(;
                    active=true, initial_metal_s_ppm=1.0e4
                ),
            ),
        ),
        (
            "Xfe_bulk_accreted",
            (;
                coreformation=percolating(),
                accretion=AccretionConfig(; active=true, Xfe_bulk_accreted=0.1),
            ),
        ),
        (
            "w_silicate_FeO_accreted",
            (;
                coreformation=percolating(),
                accretion=AccretionConfig(; active=true, w_silicate_FeO_accreted=5.0),
            ),
        ),
        (
            "of accreted rock",
            (;
                coreformation=percolating(),
                accretion=AccretionConfig(; active=true, w_metal_iron_accreted=5.0),
            ),
        ),
        (
            "of accreted rock",
            (;
                coreformation=percolating(),
                accretion=AccretionConfig(;
                    active=true, w_metal_iron_accreted=-1.0, w_metal_sulfide_accreted=8.0
                ),
            ),
        ),
        (
            "of accreted rock",
            (;
                coreformation=percolating(),
                accretion=AccretionConfig(;
                    active=true, w_metal_iron_accreted=60.0, w_metal_sulfide_accreted=41.0
                ),
            ),
        ),
        # The phase diagram gives the melt and its sulfur
        (
            "phase_tracking.T_eutectic belongs to",
            (;
                coreformation=percolating(),
                phase_tracking=PhaseTrackingConfig(; active=true, T_eutectic=1263.0),
            ),
        ),
        (
            "phase_tracking.dT_transition belongs to",
            (;
                coreformation=percolating(),
                phase_tracking=PhaseTrackingConfig(; active=true, dT_transition=20.0),
            ),
        ),
        (
            "metal_partition.dynamic_sulfur_density belongs to",
            (;
                coreformation=percolating(),
                metal_partition=MetalPartitionConfig(;
                    active=true, dynamic_sulfur_density=false
                ),
            ),
        ),
        # Metal that melts from 1263 K on, in silicate that melts before it
        (
            "T_eutectic (1263.0)",
            (;
                coreformation=percolating(),
                thermodynamics=ThermalConfig(; tmsolidphase=1260.0),
                melting=MeltingConfig(;
                    active=true, T_solidus=Erebus.SVector(1260.0, 1260.0, NaN)
                ),
            ),
        ),
        # Rock without metal has no iron and FeS to set; the message names what is given
        (
            "rock_mix.w_metal_iron, rock_mix.w_metal_sulfide set",
            (; rock_mix=RockMixConfig(; w_metal_iron=12.0, w_metal_sulfide=8.0)),
        ),
        (
            "accretion.w_metal_iron_accreted, accretion.w_metal_sulfide_accreted set",
            (;
                coreformation=percolating(; Xfe_bulk=0.2),
                accretion=AccretionConfig(;
                    active=true, w_metal_iron_accreted=12.0, w_metal_sulfide_accreted=8.0
                ),
            ),
        ),
    )
        cfg = SimulationConfig(; config...)
        @test_throws ArgumentError validate_config(cfg)
        @test_throws name validate_config(cfg)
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
        @test_throws Exception load(
            flow * "[rock_mix]\nw_metal_iron = true\nw_metal_sulfide = 8.0\n"
        )
        @test_throws Exception load(
            flow * "[rock_mix]\nw_metal_iron = \"iron\"\nw_metal_sulfide = 8.0\n"
        )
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
