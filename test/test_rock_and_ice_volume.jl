using Test
using Erebus
using ExtendableSparse
using Logging
include("test_helpers.jl")

isdefined(@__MODULE__, :RockAndIceVolumeValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_and_ice_volume.jl"))

const RIV = RockAndIceVolumeValidation

"""
Volume sources of the solid row and the fluid row [1/s] from 1 rock marker in 1 reaction step.

The marker starts with the hydrated fraction `X0` and the porosity `phi0` at the temperature `T`.
"""
function riv_sources(X0, phi0, T; dt=1.0e11, coupling=true, limits...)
    co = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=1.0e4, ysize=1.0e4))
    grid() = zeros(co.Ny1, co.Nx1)
    solid, water, X, phi = grid(), grid(), [X0], [phi0]
    with_logger(NullLogger()) do
        return Erebus.perform_thermochemical_reaction!(
            solid,
            grid(),
            grid(),
            grid(),
            grid(),
            grid(),
            fill(T, co.Ny1, co.Nx1),
            [1],
            [5.0e3],
            [5.0e3],
            [X0],
            X,
            [phi0],
            phi,
            [0.0],
            1,
            dt,
            2,
            1;
            coords=co,
            DQPF=water,
            DQPFSUM=grid(),
            cfg=ReactionConfig(;
                hydration_mode=9,
                dehydration_mode=9,
                dtreaction_hydration=1.0e11,
                dtreaction_dehydration=1.0e11,
                fluid_overpressure_coupling=coupling,
            ),
            limits...,
        )
    end
    k = argmax(abs.(solid))
    return (; solid=solid[k] * dt, water=water[k] * dt, X=X[1], phi=phi[1])
end

@testset "The solid row holds the volume of the minerals" begin
    @testset "$name" for (name, X0, phi0, T) in (
        ("dry rock takes up water", 0.0, 0.2, 400.0),
        ("fully hydrated rock frees water", 1.0, 0.1, 800.0),
        ("half hydrated rock takes up water", 0.5, 0.2, 400.0),
        ("half hydrated rock frees water", 0.5, 0.1, 800.0),
    )
        r = riv_sources(X0, phi0, T)
        V1 = RIV.rock_volume(r.X, r.phi)
        @test 0.05 < abs(r.X - X0) < 1.0
        @test isapprox(
            r.solid * V1, RIV.solid_volume(r.X) - RIV.solid_volume(X0); rtol=1.0e-11
        )
        @test isapprox(r.water * V1, (X0 - r.X) * RIV.V_WATER; rtol=1.0e-11)
        # Both rows together hold the change of the rock with its pores
        @test isapprox(
            (r.solid + r.water) * V1, V1 - RIV.rock_volume(X0, phi0); rtol=1.0e-10
        )
        # The solid gives up 93 % of the volume that the freed water takes
        @test isapprox(r.solid / r.water, -0.928; atol=1.0e-3)
        # Without the water in the pressure equation the solid row holds the whole change
        whole = riv_sources(X0, phi0, T; coupling=false)
        @test isapprox(whole.solid, r.solid + r.water; rtol=1.0e-10)
    end

    @testset "the largest porosity cuts the pores and not the solid" begin
        r = riv_sources(1.0, 0.1, 800.0; phimax=0.15)
        @test isapprox(r.phi, 0.15; rtol=1.0e-13)
        @test isapprox(
            r.solid * RIV.rock_volume(r.X, r.phi),
            RIV.solid_volume(r.X) - RIV.solid_volume(1.0);
            rtol=1.0e-11,
        )
    end
end

# Closed pores and an incompressible rock: all water stays, and only the reaction moves the rock
@testset "The rock moves as much as its markers grow or shrink, $name" for (
    name, X0, phi0, T0, spherical
) in (
    ("hydration, planar flow", 0.0, 0.2, 300.0, false),
    ("dehydration, planar flow", 0.9, 0.05, 760.0, false),
    ("dehydration, spherical flow", 0.9, 0.05, 760.0, true),
)
    s = RIV.body_state(
        RIV.small_body_config(; X0, phi0, T0, spherical, beta_solid=0.0, beta_fluid=0.0)
    )
    core = s.state.markers.core
    V0, X_start = RIV.marker_volumes(core), copy(core.XWsolidm)
    RIV.body_step!(s, 1000.0 * RIV.YEAR_S)
    r = RIV.opened_and_grown(s, V0)
    @test length(r.opened) >= 4 && maximum(abs, core.XWsolidm .- X_start) > 2.0e-4
    @test all(isapprox.(r.opened, r.grown; rtol=spherical ? 5.0e-3 : 1.0e-6))
end

@testset "Rock that dries in closed pores grows by 7 % of the freed water" begin
    X0, phi0 = 1.0, 0.05
    r = RIV.drying_rock(; X0, phi0)
    exact = RIV.closed_rock_growth.(r.X, X0, phi0)
    @test r.X[1] > 0.95 && r.X[end] < 0.05
    @test all(isapprox.(r.growth, exact; rtol=5.0e-3))
    freed = (X0 - r.X[end]) * RIV.V_WATER / RIV.rock_volume(X0, phi0)
    @test isapprox(r.growth[end] / freed, 0.0719; atol=1.0e-4)
end

@testset "The pore volume that a vent can drain" begin
    # Rock with 1 m^3 of pores
    X, phi = 0.3, 0.2
    n = (1.0 - phi) / (phi * RIV.solid_volume(X))
    drain(f; phimin=1.0e-3) = Erebus.drainable_pore_volume(n, X, phi, phimin, f)
    least(phimin) = phimin / (1.0 - phimin) * (1.0 - phi) / phi
    @testset "liquid fraction $f" for (f, V) in (
        (0.0, 0.0), (0.25, 0.25), (0.5, 0.5), (1.0, 1.0 - least(1.0e-3))
    )
        @test isapprox(drain(f), V; atol=1.0e-13)
        # The larger of the ice and the pores at the smallest porosity stays
        for phimin in (0.1, 0.15)
            @test isapprox(1.0 - drain(f; phimin), max(1.0 - f, least(phimin)); rtol=1e-12)
        end
    end
    @testset "rock at or below the smallest porosity gives nothing" begin
        @test iszero(Erebus.drainable_pore_volume(n, X, 1.0e-3, 1.0e-3, 1.0))
        @test iszero(Erebus.drainable_pore_volume(n, X, 5.0e-4, 1.0e-3, 1.0))
    end
    @testset "a liquid fraction of $f is refused" for f in (-1.0e-9, 1.0 + 1.0e-9, NaN)
        @test_throws DomainError drain(f)
        @test isfinite(drain(0.5))
    end
end

@testset "The melted fraction of the pore water of the markers, $name" for (
    name, thermal, melted
) in (
    ("melting range", (;), (0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 1.0, 1.0)),
    # Without the heat of fusion the ice melts at 1 temperature
    ("sharp melting", (; ice_latent_heat=false), (0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0)),
    # The brine starts to melt at 266.407 K
    (
        "brine",
        (; brine_freezing_active=true, w_salt_brine=0.1),
        (0.0, 0.0, 0.5, 1.0, 1.0, 1.0, 1.0, 1.0),
    ),
)
    base = RIV.small_body_config()
    s = RIV.body_state(
        RIV.with_fields(
            base; thermodynamics=RIV.with_fields(base.thermodynamics; thermal...)
        ),
    )
    core = s.state.markers.core
    fractions() = Erebus.pore_liquid_fractions!(Float64[], s.state.markers, s.cfg)
    core.tm[1:8] .= 1
    core.tm[9] = 3
    core.tkm[1:9] .= [170.0, 266.4, 267.407, 273.0, 273.5, 274.0, 275.0, 300.0, 170.0]
    liquid = fractions()
    @test isapprox(liquid[1:8], collect(melted); atol=1.0e-3)
    # Air holds no ice
    @test isapprox(liquid[9], 1.0; rtol=1.0e-14) && length(liquid) == length(core.tkm)
    @testset "a rock temperature of $T K is refused" for T in (0.0, -10.0, NaN, Inf)
        core.tkm[1] = T
        @test_throws DomainError fractions()
        core.tkm[1:2] .= [170.0, 300.0]
        @test length(fractions()) == length(core.tkm)
    end
end

const RIV_VENT = (; reaction=false, venting=true, dt_yr=3000.0, k_rock=1.0e-13)

@testset "A frozen body loses no water, $name" for (name, thermal) in (
    ("melting range", (;)), ("sharp melting", (; ice_latent_heat=false))
)
    function vented(T0)
        base = RIV.small_body_config(; RIV_VENT..., T0=T0)
        cfg = RIV.with_fields(
            base; thermodynamics=RIV.with_fields(base.thermodynamics; thermal...)
        )
        rows = RIV.WaterBudgetValidation.run_water_budget(cfg)
        return rows[end].vented / rows[1].water, rows[end].water / rows[1].water
    end
    out, left = vented(170.0)
    @test iszero(out)
    @test isapprox(left, 1.0; rtol=1.0e-12)
    # The same body above the melting range vents
    @test 0.02 < vented(300.0)[1] < 1.0
end

@testset "The conductance of a vent follows the liquid fraction, $name" for (name, crack) in
                                                                            (
    ("porous rock", (;)),
    (
        "open crack",
        (; hydrofracture=true, mode=:hydrofracture_gated, kappa_frac=1.0e3, gamma_frac=1.0),
    ),
)
    co = GridCoordinates(GridConfig(; Nx=11, Ny=11, xsize=2.0e4, ysize=2.0e4))
    grid(x) = fill(x, co.Ny1, co.Nx1)
    vent(liquid) = vent_rows(
        grid(260.0),
        co,
        7.0e3,
        1.0e4,
        1.0e4,
        10.0;
        crack...,
        k_vent=1.0e-14,
        pr=grid(0.0),
        pf=grid(1.0e6),
        TEN=grid(1.0e5),
        free=0.2,
        dt=1.0,
        liquid,
    )
    full, half, none = vent(1.0), vent(0.5), vent(0.0)
    # Each cell with a face to the air vents
    @test findall(!iszero, full.S) == findall(!isnan, full.vents.pressure)
    for name in (:S, :R, :diag)
        @test isapprox(getfield(half, name), 0.5 .* getfield(full, name); rtol=1.0e-12)
        @test all(iszero, getfield(none, name))
    end
end

riv_melted(T) = clamp((T - 273.0) / 2.0, 0.0, 1.0)

"""
Heat that rock marker `m` gained since the temperature `T0` [K] and the pore volume `V0` [m^3], as
the volume of ice [m^3] that this heat can melt. The rock and the water that stay give their
sensible heat, and liquid water carries its heat of fusion.
"""
function riv_heat_gain(core, m, T0, V0)
    solid = core.n_rock_m[m] * RIV.solid_volume(core.XWsolidm[m])
    V, T = riv_pores(core, m), core.tkm[m]
    sensible = (solid * RIV.C_SOLID + V * RIV.C_WATER) * (T - T0) / RIV.ICE_HEAT
    return sensible + riv_melted(T) * V - riv_melted(T0) * V0
end

"""
Error of the heat balance of a marker that lost only liquid water, over its pore volume `V0`.
"""
function riv_heat_error(core, m, T0, V0)
    return (riv_heat_gain(core, m, T0, V0) + V0 - riv_pores(core, m)) / V0
end
function riv_pores(core, m)
    phi = core.phim[m]
    return core.n_rock_m[m] * RIV.solid_volume(core.XWsolidm[m]) * phi / (1.0 - phi)
end

@testset "Frozen rock beside melted rock keeps its water" begin
    s = RIV.vent_state(x -> x < 0.0 ? 170.0 : 300.0)
    core = s.state.markers.core
    volumes() = Erebus.marker_pore_volume.(core.n_rock_m, core.XWsolidm, core.phim)
    V0, T0 = volumes(), copy(core.tkm)
    RIV.vent_step!(s, 1.0e13)
    lost = V0 .- volumes()
    frozen = findall((core.tm .< 3) .& (T0 .< 273.0))
    warm = findall((core.tm .< 3) .& (T0 .> 275.0))
    @test maximum(abs, lost[frozen]) < 1.0e-12 * maximum(V0)
    @test sum(lost[warm]) > 0.05 * sum(V0[warm])
    @test isapprox(core.tkm, T0; rtol=1.0e-12)
    hm, g, geo = s.ws.hydromech, s.state.grids, s.cfg.geometry
    @test_throws DimensionMismatch Erebus.pore_water_loss(
        core,
        g.qxD,
        g.qyD,
        g.S_vent_grid,
        1.0;
        coords=s.coords,
        phimin=s.cfg.poroelasticity.phimin,
        spherical_flow=geo.spherical_flow,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        liquid_m=Float64[],
    )
    # A cell with rock of both sides gives the liquid part of its pore water
    mixed = findall((hm.vents.liquid .> 0.05) .& (hm.vents.liquid .< 0.95))
    @test length(mixed) >= 2 && maximum(g.S_vent_grid[mixed]) > 0.0
end

@testset "Half melted rock gives its liquid water and keeps the heat balance" begin
    s = RIV.vent_state(x -> 274.0)
    core = s.state.markers.core
    rock = findall(<(3), core.tm)
    ice() = sum(m -> (1.0 - riv_melted(core.tkm[m])) * riv_pores(core, m), rock)
    V_start, ice0 = sum(m -> riv_pores(core, m), rock), ice()
    @test isapprox(ice0, 0.5 * V_start; rtol=1.0e-12)
    steps = map(1:40) do _
        T0, V0 = copy(core.tkm), [riv_pores(core, m) for m in eachindex(core.tm)]
        RIV.vent_step!(s, 1.0e13)
        lost = maximum(1.0 - riv_pores(core, m) / V0[m] for m in rock)
        error = maximum(abs(riv_heat_error(core, m, T0[m], V0[m])) for m in rock)
        return (; lost, error)
    end
    # The first step takes all liquid water of a marker, half of its pore water
    @test 0.49 < steps[1].lost <= 0.5 * (1.0 + 1.0e-12)
    @test all(r.error < 1.0e-9 for r in steps)
    # The rock can cool by 1 K at most, down to 273 K, and melts no more ice than this heat can
    @test minimum(core.tkm[rock]) >= 273.0 - 1.0e-9
    pores = RIV.DRAIN_POROSITY / (1.0 - RIV.DRAIN_POROSITY)
    most = (RIV.C_SOLID / pores + RIV.C_WATER) / RIV.ICE_HEAT * V_start
    @test 0.0 <= ice0 - ice() <= most
    @test most < 0.12 * ice0
end

# The flow moves the pore water of a cell as it is, liquid and ice, so the flow alone needs no heat
@testset "Heat of the vented water, $name" for (name, share, T_from, cells, warming) in (
    ("no flow", 0.0, 274.0, 2, 0.0),
    ("half of it replaced by the same mix", 0.5, 274.0, 2, 0.0),
    ("all of it replaced by the same mix", 1.0, 274.0, 2, 0.0),
    ("more flows in than the vent takes", 1.5, 274.0, 2, 0.0),
    ("the flow takes water too", -0.5, 274.0, 2, 0.0),
    ("half of it replaced by liquid water", 0.5, 276.0, 2, 0.0),
    ("half of it replaced from frozen rock", 0.5, 170.0, 2, 0.0),
    ("all of it replaced by liquid water", 1.0, 276.0, 2, 0.0),
    ("the next cell replaces half of it", 0.5, 274.0, 1, 0.0),
    ("the next cell replaces half of it with liquid water", 0.5, 276.0, 1, 0.0),
    ("the flow takes water to the next cell", -0.5, 274.0, 1, 0.0),
    ("half of it replaced from rock that melts in this step", 0.5, 272.8, 2, 0.5),
    ("more ice flows in than the vent takes", 3.0, 170.0, 2, 0.0),
)
    s = RIV.vent_state(x -> 274.0)
    (; state, coords, cfg, ws) = s
    core, g, geo, hm = state.markers.core, state.grids, cfg.geometry, ws.hydromech
    rock = findall(<(3), core.tm)
    RIV.vent_step!(s, 1.0e-6)
    x(k) = coords.xp[k[2]] - geo.xcenter
    y(k) = coords.yp[k[1]] - geo.ycenter
    # 1 open vent on the right side, and a flow that brings `share` of its water from `cells` away
    k = argmax(k -> (x(k) > abs(y(k))) * g.S_vent_grid[k], CartesianIndices(g.S_vent_grid))
    # From the next cell, the markers between the 2 cells hold both temperatures
    edge = coords.xp[k[2]] - (2 - cells) * coords.dx / 2
    core.tkm[rock[core.xm[rock] .< edge]] .= T_from
    Erebus._set_vent_water!(hm, state, coords, cfg)
    set_vent_rates!(state, coords, cfg; hm.vents)
    S = g.S_vent_grid[k]
    fill!(g.S_vent_grid, 0.0)
    g.S_vent_grid[k] = S
    state.dt = 0.02 / S
    fill!(g.DT, warming)
    for j in k[2]:-1:(k[2] - cells + 1)
        mW, mE, _, _ = Erebus._continuity_face_weights(
            k[1], j, coords, geo.spherical_flow, geo.xcenter, geo.ycenter
        )
        inflow = j == k[2] ? share * S * coords.dx : 0.0
        g.qxD[k[1], j - 1] = (mE * g.qxD[k[1], j] + inflow) / mW
    end
    V0, T0 = [riv_pores(core, m) for m in rock], core.tkm[rock] .+ warming
    cell = Erebus._flow_cell_volume(
        k[1],
        k[2],
        coords;
        spherical_flow=geo.spherical_flow,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
    )
    # The cell stands for a ring around the centre
    @test isapprox(cell, 2.0 * hypot(x(k), y(k)) * coords.dx * coords.dy; rtol=0.02)
    vented0 = state.accumulators.M_vent_total
    Erebus.vent_and_degas!(
        state, coords, cfg; liquid_m=hm.liquid_m, phi_before_melt=nothing
    )
    vented = (state.accumulators.M_vent_total - vented0) / 1000.0
    lost = V0 .- [riv_pores(core, m) for m in rock]
    @test isapprox(vented, 0.02 * cell; rtol=1.0e-9)
    @test isapprox(sum(lost), vented; rtol=1.0e-9)
    if T_from > 275.0 && share >= 1.0
        # Liquid water that replaces all vented water keeps the temperature of the vent cell
        @test isapprox(core.tkm[rock], T0; rtol=1.0e-12)
    else
        # The body loses the heat of fusion of the vented water and no other heat
        # Ice above the vented water stays ice, so there the pores at the end count
        pores = share > 2.0 ? [riv_pores(core, m) for m in rock] : V0
        gain = sum(riv_heat_gain(core, m, T, V) for (m, T, V) in zip(rock, T0, pores))
        @test isapprox(gain, -vented; rtol=1.0e-9)
        far = abs.(core.xm[rock] .- coords.xp[k[2]]) .> coords.dx
        @test isapprox(core.tkm[rock][far], T0[far]; rtol=1.0e-12)
        @test !isapprox(core.tkm[rock], T0; rtol=1.0e-6)
    end
end

@testset "Water flows in with the ice of the cell that it comes from" begin
    s = RIV.vent_state(x -> 274.0)
    (; state, coords, cfg) = s
    core, g = state.markers.core, state.grids
    rock = findall(<(3), core.tm)
    i, j = argmin(abs.(coords.yp .- 1.2e4)), argmin(abs.(coords.xp .- 1.2e4))
    weights = Erebus._continuity_face_weights(
        i,
        j,
        coords,
        cfg.geometry.spherical_flow,
        cfg.geometry.xcenter,
        cfg.geometry.ycenter,
    )
    flux(west, east, north, south) = begin
        foreach(q -> fill!(q, 0.0), (g.qxD, g.qyD))
        g.qxD[i, j - 1], g.qxD[i, j] = west / weights[1], -east / weights[2]
        g.qyD[i - 1, j], g.qyD[i, j] = north / weights[3], -south / weights[4]
    end
    function arrives()
        frozen_m = 1.0 .- Erebus.pore_liquid_fractions!(Float64[], state.markers, cfg)
        spherical = cfg.geometry.spherical_flow
        return Erebus._inflow_ice_share(state, frozen_m, coords, spherical)[i, j]
    end
    west, north = core.xm[rock] .< coords.xp[j], core.ym[rock] .< coords.yp[i]
    for (frozen, faces) in ((west, (1.0, 0.0, 0.0, 0.0)), (north, (0.0, 0.0, 1.0, 0.0)))
        away = (faces[2], faces[1], faces[4], faces[3])
        core.tkm[rock] .= ifelse.(frozen, 170.0, 300.0)
        flux(faces...)
        @test isapprox(arrives(), 1.0; rtol=1.0e-12)
        flux(away...)
        @test isapprox(arrives(), 0.0; atol=1.0e-12)
        # 3 parts from the frozen side and 1 part from the other side
        flux((3.0 .* faces .+ away)...)
        @test isapprox(arrives(), 0.75; rtol=1.0e-12)
    end
    dt = 1.0e-3 * coords.dx
    loss(S=zero(g.S_vent_grid)) = Erebus.pore_water_loss(
        core,
        g.qxD,
        g.qyD,
        S,
        dt;
        coords,
        phimin=cfg.poroelasticity.phimin,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=cfg.geometry.xcenter,
        ycenter=cfg.geometry.ycenter,
    )
    flux(1.0, 0.0, 0.0, 0.0)
    stays = loss()
    @test isapprox(stays.inflow[i, j], -stays.flow[i, j]; rtol=1.0e-12)
    @test isapprox(stays.inflow[i, j], 1.0e-3 / RIV.DRAIN_POROSITY; rtol=0.1)
    # Water that a cell passes on is a part of its inflow, but the cell does not gain it
    flux(1.0, -1.0, 0.0, 0.0)
    passes = loss()
    @test isapprox(passes.inflow[i, j], stays.inflow[i, j]; rtol=1.0e-12)
    @test isapprox(passes.flow[i, j], 0.0; atol=1.0e-15)
    # Vents that take 3 parts where the pores can give 2 pass on 1 part of the inflow
    open, S = zero(g.S_vent_grid), zero(g.S_vent_grid)
    core.phinewm .= core.phim
    Erebus.drainable_pore_fraction!(
        open,
        core;
        coords,
        phimin=cfg.poroelasticity.phimin,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=cfg.geometry.xcenter,
        ycenter=cfg.geometry.ycenter,
    )
    S[i, j] = 1.5 * open[i, j] / dt
    more = loss(S)
    @test isapprox(more.vent[i, j], 1.0; rtol=1.0e-12)
    pore_fraction = 1.0e-3 / stays.inflow[i, j]
    @test isapprox(more.passed[i, j], 0.5 * open[i, j] / pore_fraction; rtol=1.0e-9)
    S[i, j] /= 3.0
    less = loss(S)
    @test isapprox(less.vent[i, j], 0.5; rtol=1.0e-12)
    @test iszero(less.passed[i, j])
    flux(0.0, 0.0, 0.0, 0.0)
    @test iszero(arrives())
    # Ice flows into a cell from the west, and less liquid water into its east neighbour
    core.tkm[rock] .= ifelse.(west, 170.0, 300.0)
    flux(3.0, 0.0, 0.0, 0.0)
    g.qyD[i - 1, j + 1] = 1.0
    inflow = loss().inflow
    # The marker between the 2 cells takes the mean, weighted with the inflow
    m = argmin(
        m -> hypot(core.xm[m] - coords.xvx[j], core.ym[m] - coords.yp[i]),
        findall(<(3), core.tm),
    )
    a = (core.xm[m] - coords.xp[j]) / coords.dx
    ice_part, all_parts = (1.0 - a) * inflow[i, j],
    sum((1.0 - a, a) .* inflow[i, j:(j + 1)])
    @test 0.3 < ice_part / all_parts < 0.95
    volume, phi = riv_pores(core, m) / core.phim[m], core.phim[m]
    water = map((vented_own_m=0.0, vented_flow_m=1.0e-3)) do share
        return [Float64(n == m) * share * volume for n in eachindex(core.tm)]
    end
    ice = Erebus.pore_ice_melting(state.markers, cfg)
    Erebus._melt_vented_ice!(state, water, inflow, coords, cfg, ice; T_disk=170.0)
    capacity = (1.0 - phi) * RIV.C_SOLID + phi * RIV.C_WATER
    cooling = 1.0e-3 * RIV.ICE_HEAT / capacity * ice_part / all_parts
    @test isapprox(300.0 - core.tkm[m], cooling; rtol=1.0e-9)

    # Only the west stream carries ice. The two vents transmit different volumes.
    west_in, east_in = zero(inflow), zero(inflow)
    west_in[i, j] = inflow[i, j]
    east_in[i, j + 1] = inflow[i, j + 1]
    for part in (0.25, 1.0)
        core.tkm[m] = 300.0
        split = (; water..., through=east_in, vented_node_m=part .* water.vented_flow_m)
        Erebus._melt_vented_ice!(state, split, west_in, coords, cfg, ice; T_disk=170.0)
        expected = 1.0e-3 * RIV.ICE_HEAT / capacity * (1.0 - part)
        @test isapprox(300.0 - core.tkm[m], expected; atol=1.0e-10)
    end
    # More ice than the rock can melt leaves it at the melting point under a warm disk. Under
    # a cold disk its pore water freezes too, and the rock cools further
    flood = (; water..., vented_flow_m=300.0 .* water.vented_flow_m)
    frozen = 280.0 - (0.3 - phi) * RIV.ICE_HEAT / capacity
    @test frozen < 270.0
    for (T_disk, T_end) in ((300.0, 273.0), (170.0, frozen))
        core.tkm[m] = 280.0
        Erebus._melt_vented_ice!(state, flood, west_in, coords, cfg, ice; T_disk)
        @test isapprox(core.tkm[m], T_end; rtol=1.0e-9)
    end
end

@testset "The inflow of a cell is the inward part of its Darcy flow" begin
    grid = Erebus.GridConfig(; xsize=20.0e3, ysize=20.0e3, Nx=21, Ny=11)
    coords = Erebus.GridCoordinates(grid; xcenter=1.0e4, ycenter=1.0e4)
    @test isapprox(coords.dy, 2.0 * coords.dx; rtol=1.0e-12)
    qx = [sin(3.0 * i + 5.0 * j) for i in 1:(coords.Ny1), j in 1:(coords.Nx1)]
    qy = [cos(7.0 * i + 2.0 * j) for i in 1:(coords.Ny1), j in 1:(coords.Nx1)]
    for spherical in (false, true), (i, j) in ((2, 2), (4, 7), (8, 15))
        inflows(qx, qy) =
            Erebus._face_inflows(qx, qy, i, j, coords, spherical, 1.0e4, 1.0e4)
        divq = Erebus._darcy_divergence(qx, qy, i, j, coords, spherical, 1.0e4, 1.0e4)
        net = sum(inflows(qx, qy)) - sum(inflows(-qx, -qy))
        @test isapprox(net, -divq; rtol=1.0e-11)
        # Water flows in through all 4 faces, in a sphere in proportion to their radius
        qx[i, j - 1], qx[i, j], qy[i - 1, j], qy[i, j] = 1.0, -2.0, 3.0, -4.0
        X, Y = coords.xp[j] - 1.0e4, coords.yp[i] - 1.0e4
        radius = hypot.((X - 500.0, X + 500.0, X, X), (Y, Y, Y - 1000.0, Y + 1000.0))
        faces = inflows(qx, qy) ./ (spherical ? radius : (1.0, 1.0, 1.0, 1.0))
        exact = (1.0e-3, 2.0e-3, 1.5e-3, 2.0e-3)
        @test all(isapprox.(faces ./ faces[1], exact ./ exact[1]; rtol=1.0e-11))
        @test isapprox(inflows(qx, qy)[1], 1.0e-3; rtol=spherical ? 0.3 : 1.0e-12)
    end
end

@testset "The heat of fusion counts the metal of the rock" begin
    s = RIV.vent_state(x -> 274.0)
    (; state, coords, cfg, ws) = s
    core = state.markers.core
    RIV.vent_step!(s, 1.0e-6)
    ice, m = Erebus.pore_ice_melting(state.markers, cfg), findfirst(<(3), core.tm)
    marknum, phi, metal = length(core.tm), core.phim[m], 0.2
    volume = riv_pores(core, m) / phi
    water(V) = (
        vented_own_m=[Float64(k == m) * V for k in 1:marknum],
        vented_flow_m=zeros(marknum),
    )
    dry = zero(state.grids.tk2)
    melt(water, Xfe; inflow=dry) = Erebus._melt_vented_ice!(
        state, water, inflow, coords, cfg, ice; T_disk=170.0, Xfe_bulk=Xfe
    )
    function cooled(Xfe)
        core.tkm[m] = 260.0
        melt(water(0.05 * volume), Xfe)
        return 260.0 - core.tkm[m]
    end
    plain = (1.0 - phi) * RIV.C_SOLID + phi * RIV.C_WATER
    solid = (1.0 - metal) * RIV.C_SOLID + metal * cfg.coreformation.rhocp_metal
    blend = (1.0 - phi) * solid + phi * RIV.C_WATER
    @test isapprox(cooled(nothing), 0.05 * RIV.ICE_HEAT / plain; rtol=1.0e-9)
    @test isapprox(cooled(fill(metal, marknum)), 0.05 * RIV.ICE_HEAT / blend; rtol=1.0e-9)
    @test_throws DimensionMismatch melt((vented_own_m=[0.0], vented_flow_m=[0.0]), nothing)
    @test_throws DimensionMismatch melt((; water(0.0)..., vented_flow_m=[0.0]), nothing)
    @test_throws DimensionMismatch melt(water(0.0), [metal])
    # Water of the flow needs an inflow at the marker
    swapped = (vented_own_m=zeros(marknum), vented_flow_m=water(0.05 * volume).vented_own_m)
    @test_throws DomainError melt(swapped, nothing)
    @test_throws DimensionMismatch melt(water(0.0), nothing; inflow=zeros(1, 1))
end

@testset "The first step sets the rock temperatures from the ice before the vents" begin
    s = RIV.vent_state(x -> 274.0)
    (; state, coords, cfg) = s
    core, g = state.markers.core, state.grids
    RIV.vent_step!(s, 1.0e-6)
    rock = findall(<(3), core.tm)
    # Nodes with different melted fractions, so that the ice of the nodes sets the markers
    for k in CartesianIndices(g.tk2)
        g.tk2[k] = iseven(k[1] + k[2]) ? 272.0 : 276.0
    end
    # The porosity after the reaction and the melt gas does not enter
    function first_temperatures(phi_new)
        core.phinewm[rock] .= phi_new
        return Erebus._first_ice_temperatures(state, coords, cfg)[rock]
    end
    core.phim[rock] .= 0.2
    full, drained = first_temperatures(0.2), first_temperatures(0.05)
    @test isapprox(drained, full; rtol=1.0e-13)
    # Each marker holds the heat of the melted fraction f between its 4 nodes and of the
    # temperature between them, 272 K + 4 K f
    T_latent = RIV.ICE_HEAT * 0.2 / (0.8 * RIV.C_SOLID + 0.2 * RIV.C_WATER)
    f = (full .+ T_latent .* riv_melted.(full) .- 272.0) ./ (T_latent + 4.0)
    a = mod.((core.xm[rock] .- coords.xp[1]) ./ coords.dx, 1.0)
    b = mod.((core.ym[rock] .- coords.yp[1]) ./ coords.dy, 1.0)
    odd = a .+ b .- 2.0 .* a .* b
    @test maximum(min.(abs.(f .- odd), abs.(f .- 1.0 .+ odd))) < 1.0e-9
    @test 0.8 < maximum(f) - minimum(f) <= 1.0
end

@testset "Rock that froze after the pressure solve still gives the solved water" begin
    s = RIV.vent_state(x -> 300.0)
    (; state, coords, cfg, ws) = s
    core, S, geo = state.markers.core, state.grids.S_vent_grid, cfg.geometry
    # A first step without a loss sets the heat capacity of the markers and the rate
    RIV.vent_step!(s, 1.0e-6)
    state.dt = 0.02 / maximum(S)
    Erebus._set_vent_water!(ws.hydromech, state, coords, cfg)
    set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
    rock = findall(<(3), core.tm)
    core.tkm[rock] .= 260.0
    V0 = [riv_pores(core, m) for m in rock]
    Erebus.vent_and_degas!(state, coords, cfg; liquid_m=ws.hydromech.liquid_m)
    lost = V0 .- [riv_pores(core, m) for m in rock]
    solved = sum(CartesianIndices((2:coords.Ny, 2:coords.Nx))) do k
        size = Erebus._flow_cell_volume(
            k[1],
            k[2],
            coords;
            spherical_flow=geo.spherical_flow,
            xcenter=geo.xcenter,
            ycenter=geo.ycenter,
        )
        return S[k] * size * state.dt
    end
    @test solved > 1.0e-3 * sum(V0)
    @test isapprox(sum(lost), solved; rtol=1.0e-9)
    # The thermal solve froze this water with the rest, so the rock pays its heat of fusion
    @test all(abs(riv_heat_error(core, m, 260.0, V)) < 1.0e-9 for (m, V) in zip(rock, V0))
end

@testset "Rock that freezes while its vent empties it cools to the temperature of the disk at most" begin
    s = RIV.vent_state(x -> 300.0)
    (; state, coords, cfg, ws) = s
    core = state.markers.core
    T_amb = Erebus.compute_ambient_conditions(
        state.timesum, cfg.disk; yearlength=cfg.time.yearlength
    )[1]
    state.dt = 1.0e13
    Erebus._set_vent_water!(ws.hydromech, state, coords, cfg)
    set_vent_rates!(state, coords, cfg; ws.hydromech.vents)
    rock = findall(<(3), core.tm)
    core.tkm[rock] .= T_amb + 10.0
    V0 = [riv_pores(core, m) for m in rock]
    Erebus.vent_and_degas!(state, coords, cfg; liquid_m=ws.hydromech.liquid_m)
    # The heat of fusion of all pore water would cool the rock by 25 K
    @test minimum(riv_pores(core, m) / V for (m, V) in zip(rock, V0)) < 0.1
    @test isapprox(minimum(core.tkm[rock]), T_amb; rtol=1.0e-12)
end

@testset "The solved pressure row holds the melted fraction, $name" for (name, solver) in (
    ("4 unknowns per node", (; darcy_elimination=true)),
    ("6 unknowns per node", (; darcy_elimination=false)),
)
    base = RIV.small_body_config(;
        reaction=false, venting=true, k_rock=1.0e-13, beta_solid=0.0, beta_fluid=0.0
    )
    s = RIV.body_state(
        RIV.with_fields(base; solver=RIV.with_fields(base.solver; solver...))
    )
    (; state, coords, cfg, ws) = s
    core, g, geo = state.markers.core, state.grids, cfg.geometry
    core.tkm[core.tm .< 3] .= 274.0
    state.timestep, state.dt = 2, 1.0e6
    Erebus.prepare_step_ambient!(state, coords, cfg, ws)
    Erebus.interpolate_markers_to_grid!(
        state, coords, cfg; p2m_workspace=ws.p2m, interp_arrays=ws.interp_arrays
    )
    Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
    Erebus.update_step_start_pressures!(state)
    # The first solve gives the pressures that open the vents
    for _ in 1:2
        Erebus.solve_stokes_darcy!(
            state, coords, cfg, ws; titer=1, dt_step_initial=state.dt
        )
    end
    S = g.S_vent_grid
    open = findall(>(0.01 * maximum(S)), S)
    div(x, y, k) = Erebus._darcy_divergence(
        x, y, k[1], k[2], coords, geo.spherical_flow, geo.xcenter, geo.ycenter
    )
    gone = [div(g.vx, g.vy, k) + div(g.qxD, g.qyD, k) for k in open]
    @test length(open) >= 4 && maximum(S) * state.dt < 0.01
    @test all(isapprox.(ws.hydromech.vents.liquid[open], 0.5; rtol=1.0e-9))
    # Rock and water leave a cell of constant volume only through its vent
    @test all(isapprox.(gone, -S[open]; rtol=1.0e-6))
    # The Newton iteration builds the matrix of the last solve, and it holds the conductance
    hm = ws.hydromech
    dof = hm.dof_per_node
    newton() =
        copy(Erebus._assemble_hm_for_hf_newton!(state, coords, cfg, ws, 0.0, 0.0, nothing))
    fill!(hm.vents.liquid, 0.0)
    L = newton()
    fill!(hm.vents.conductance, 0.0)
    L -= newton()
    index = LinearIndices(S)
    sink = [L[dof * index[k], dof * index[k]] / Erebus.Kcont for k in open]
    excess = g.pf[open] .- hm.vents.pressure[open]
    @test isapprox(sink .* excess, S[open]; rtol=1.0e-6)
end

@testset "A step without a pressure solve needs vents with the same share of liquid water" begin
    s = RIV.vent_state(x -> 273.0)
    (; state, coords, cfg, ws) = s
    core, g, hm = state.markers.core, state.grids, ws.hydromech
    foreach(a -> fill!(a, 0.0), (g.DMP, g.DQPF))
    rock = findall(<(3), core.tm)
    r = hypot.(core.xm .- cfg.geometry.xcenter, core.ym .- cfg.geometry.ycenter)
    state.dt = 1.0
    vents = hm.vents
    holds() = Erebus._solved_vent_rate_holds(state, coords, cfg, hm)
    function solve(T)
        core.tkm[rock] .= T
        Erebus._set_vent_water!(hm, state, coords, cfg)
        set_vent_rates!(state, coords, cfg; vents)
        vents.state .= ifelse.(g.S_vent_grid .> 0.0, Erebus.VENT_OPEN, Erebus.VENT_CLOSED)
        return Erebus._keep_solved_cells!(vents)
    end
    function warm(T, region)
        core.tkm[region] .= T
        return Erebus._set_vent_water!(hm, state, coords, cfg)
    end
    solve(273.0)
    @test iszero(maximum(g.S_vent_grid)) && holds()
    # A frozen vent has the rate 0, and this is wrong as soon as its cell holds liquid water
    warm(273.5, rock)
    @test !holds()
    # Ice that melts in the interior changes no vent
    solve(273.0)
    warm(273.5, findall((core.tm .< 3) .& (r .< 0.4 * cfg.geometry.rplanet)))
    @test maximum(vents.liquid) > 0.2 && holds()
    # The limit is the one of the flow resistance, 0.1 by default
    solve(274.0)
    warm(274.05, rock)
    @test maximum(g.S_vent_grid) > 0.0 && holds()
    # log(0.555 / 0.5) = 0.104
    warm(274.11, rock)
    @test !holds()
    solve(274.11)
    warm(274.0, rock)
    @test !holds()
    # A vent that froze through keeps no rate, and neither does a state without a solve
    solve(274.0)
    warm(273.0, rock)
    fill!(vents.pores, 1.0)
    @test !holds()
    solve(300.0)
    @test holds()
    # The vents sit at the surface of the rock: a cell that joins or leaves the body needs a solve
    edge = argmax(g.S_vent_grid)
    for k in (edge, CartesianIndex(3, 3))
        vents.body[k] = !vents.body[k]
        @test !holds()
        vents.body[k] = !vents.body[k]
        @test holds()
    end
    # The rate of a limited vent follows the water of its step
    k = argmax(g.S_vent_grid)
    vents.state[k] = Erebus.VENT_LIMITED
    @test !holds()
    # The rates of the last step give the states with which the vents start
    outflow = vents.conductance[k] * (g.pf[k] - vents.pressure[k])
    start(S) = (
        g.S_vent_grid[k]=S;
        Erebus._start_vents!(vents, state, coords, cfg);
        vents.state[k]
    )
    half, full, none = 0.5 * outflow, outflow, zero(outflow)
    @test start(half) == Erebus.VENT_LIMITED
    @test start(full) == start(none) == Erebus.VENT_OPEN
    g.pf[k] = vents.pressure[k] - 1.0
    @test start(none) == Erebus.VENT_CLOSED
    vents.liquid_solved .= Erebus.SurfaceVents(coords.Ny1, coords.Nx1).liquid_solved
    @test !holds()
end

@testset "A step of the comparison must converge" begin
    base = RIV.small_body_config(; X0=1.0, phi0=0.05, T0=1050.0)
    s = RIV.body_state(
        RIV.with_fields(
            base; solver=RIV.with_fields(base.solver; max_thermochemical_iterations=1)
        ),
    )
    start = s.state.timesum
    @test_throws ErrorException RIV.body_step!(s, 1000.0 * RIV.YEAR_S)
    @test isapprox(s.state.timesum, start; rtol=1.0e-14)
end

@testset "A sharp melting point leaves no heat of fusion to the vents" begin
    s = RIV.vent_state(x -> 274.0; ice_latent_heat=false)
    core = s.state.markers.core
    T0, V0 = copy(core.tkm), sum(core.phim[core.tm .< 3])
    RIV.vent_step!(s, 1.0e13)
    @test isapprox(core.tkm, T0; rtol=1.0e-14)
    @test sum(core.phim[core.tm .< 3]) < 0.95 * V0
end

@testset "A body that thaws while it vents keeps the sum of its water" begin
    base = RIV.small_body_config(;
        RIV_VENT..., T0=272.0, heating=true, ratio_al=2.0e-4, n_steps=12
    )
    rows = RIV.WaterBudgetValidation.run_water_budget(
        RIV.with_fields(base; venting=VentingConfig(; active=true))
    )
    @test rows[1].T_max < 273.0 && rows[end].T_max > 273.5
    @test iszero(rows[1].vented)
    @test maximum(abs, RIV.WaterBudgetValidation.water_budget_error(rows)) < 1.0e-10
    @test 1.0e-4 < rows[end].vented / rows[1].water < 1.0
end

@testset "The simulation loop vents the water that was liquid in the pressure solve" begin
    # The outer rock freezes in the steps, after the solve, and each marker gives its own share
    base = RIV.small_body_config(; RIV_VENT..., T0=273.1, n_steps=2)
    cfg = RIV.with_fields(base; venting=VentingConfig(; active=true))
    state, saved = mktempdir() do dir
        with_logger(NullLogger()) do
            redirect_stderr(() -> simulation_loop(cfg; output_path=dir), devnull)
            files = joinpath.(dir, ("output_00001.jld2", "output_00002.jld2"))
            state, _, _ = Erebus.load_simulation_state(files[1]; current_cfg=cfg)
            return state, Erebus.JLD2.load(files[2])
        end
    end
    core, rock = state.markers.core, findall(<(3), state.markers.core.tm)
    phi, T = copy(core.phim), copy(core.tkm)
    # The second step of the loop, without the move of the markers
    RIV.body_step!((; RIV.body_state(cfg)..., state), 3000.0 * RIV.YEAR_S)
    @test isapprox(state.dt, saved["dt"]; rtol=1.0e-12)
    @test count(m -> core.tkm[m] < 273.0 < T[m], rock) > 10
    @test 1.0e-4 < maximum(phi[rock] .- core.phim[rock]) < 0.1
    @test isapprox(saved["phim"][rock], core.phim[rock]; rtol=1.0e-12)
    @test isapprox(saved["tkm"][rock], core.tkm[rock]; rtol=1.0e-12)
end

@testset "The vents leave the exact amount of ice, start at $T0 K" for T0 in
                                                                       (273.5, 274.0, 274.5)
    r = RIV.drained_rock(T0)
    @test isapprox(r.left, RIV.ice_left(T0); rtol=1.0e-3)
    @test isapprox(r.T, 273.0; atol=1.0e-3)
    # The melted fraction at the start does not give the ice at the end
    @test RIV.ice_left(T0) < 0.99 * (1.0 - riv_melted(T0))
end

@testset "The depth of the dry layer over ice" begin
    @test isapprox(RIV.dry_layer(170.0, 1.0e-2), 30.74; atol=0.05)
    @test isapprox(RIV.dry_layer(200.0, 1.0e-2), 440.4; atol=0.5)
    # Share of the ice of a body of 50 km [%]
    share(T, pore) = 100.0 * (1.0 - (1.0 - RIV.dry_layer(T, pore) / 5.0e4)^3)
    @test isapprox(share(200.0, 1.0e-4), 0.26; atol=0.005)
    # The depth grows with the root of the pore size and of the time
    @test isapprox(
        RIV.dry_layer(200.0, 1.0e-4), 0.1 * RIV.dry_layer(200.0, 1.0e-2); rtol=1.0e-12
    )
    @test isapprox(
        RIV.dry_layer(200.0, 1.0e-2; time=4.0e6 * RIV.YEAR_S),
        2.0 * RIV.dry_layer(200.0, 1.0e-2);
        rtol=1.0e-12,
    )
end

@testset "The pore water that supplies a loss, $case" for case in (
    :liquid,
    :ice,
    :ice_gain,
    :ice_deficit,
    :ice_gain_above,
    :ice_deficit_above,
    :unknown,
    :four,
    :corner,
    :gain,
    :deficit,
    :through,
    :apart,
    :mixed,
    :empty,
    :joint,
)
    # Each marker has 1 m² of solid per metre of depth.
    (; state, coords) = RIV.vent_state(x -> 300.0)
    core, g = state.markers.core, state.grids
    core.tm .= 3
    count_rock = case === :mixed ? 3 : 2
    core.tm[1:count_rock] .= 1
    core.n_rock_m[1:count_rock] .= 1.0 / RIV.solid_volume(0.0)
    core.v_metal_m[1:count_rock] .= 0.0
    core.XWsolidm[1:count_rock] .= 0.0
    core.phim[1:2] .= (0.2, 0.5)
    # At porosity 1/3, the first pore holds 0.5 m². If melted, 0.25 m² could drain.
    above = case in (:ice_gain_above, :ice_deficit_above)
    above && (core.phim[1] = 1.0 / 3)
    case === :empty && (core.phim[2] = 0.2)
    case === :mixed && (core.phim[3] = 0.2)
    core.phinewm .= core.phim
    liquid = case === :unknown ? nothing : ones(length(core.tm))
    case === :ice && (liquid[1] = 0.5)
    (above || case in (:ice_gain, :ice_deficit)) && (liquid[1] = 0.0)
    i = j = case === :corner ? 2 : 4
    x, y = coords.xp[j], coords.yp[i]
    if case === :corner
        x = y = 0.0
    elseif case in (:apart, :mixed)
        # Each of the 2 nodes receives 0.375 m² of drainable water.
        x += 0.5 * coords.dx
    elseif case === :four
        x += 0.25 * coords.dx
        y += 0.375 * coords.dy
    end
    core.xm[1:2] .= x
    core.ym[1:2] .= y
    if case === :mixed
        core.xm[3], core.ym[3] = coords.xp[j], coords.yp[i]
        liquid[3] = 0.5
    end
    stencil = Erebus.p_node_weights(core, 1, coords)
    area = coords.dx * coords.dy
    sink = zero(g.S_vent_grid)
    # The 4 nodes take half of their available water. At the corner only 1 node acts.
    demand = 0.375
    if case === :four
        for (k, w) in enumerate(stencil[3])
            r, c = i + (k - 1) % 2, j + (k <= 2 ? -1 : 1)
            g.qxD[r, c] = (k <= 2 ? -1 : 1) * w * demand / coords.dy
        end
    elseif case === :mixed
        g.qxD[i, j - 1] = -0.5 * demand / coords.dy
        g.qxD[i, j + 1] = 0.5 * demand / coords.dy
    elseif case in (:ice_deficit, :ice_deficit_above)
        demand = 0.0
        sink[i, j] = 0.875 / area
    elseif case in (:gain, :ice_gain, :ice_gain_above, :through, :apart)
        demand = -0.125
        g.qxD[i, j - 1] = -demand / coords.dy
        case in (:ice_gain, :ice_gain_above) && (sink[i, j] = 0.1125 / area)
        case === :through && (sink[i, j] = -demand / area)
        case === :apart && (sink[i, j + 1] = -demand / area)
    else
        case === :corner && (demand = 0.75 / 4)
        case === :deficit && (demand = 0.875)
        case === :empty && (demand = 0.125)
        if case === :joint
            demand = 0.25
            sink[i, j] = 0.125 / area
        end
        g.qxD[i, j] = demand / coords.dy
    end
    loss = Erebus.pore_water_loss(
        core,
        g.qxD,
        g.qyD,
        sink,
        1.0;
        coords,
        phimin=0.2,
        spherical_flow=false,
        xcenter=0.0,
        ycenter=0.0,
        liquid_m=liquid,
    )
    water = (; vented_own_m=zeros(count_rock), vented_flow_m=zeros(count_rock))
    added = 0.0
    for m in 1:count_rock
        _, extra = Erebus._drain_marker!(
            water,
            core.phim,
            m,
            core.n_rock_m[m],
            0.0,
            loss,
            Erebus.p_node_weights(core, m, coords);
            phimin=0.2,
            phimax=0.9,
        )
        added += extra
    end
    left = core.phim[1:count_rock] ./ (1.0 .- core.phim[1:count_rock])
    initial = if case === :mixed || above
        1.5
    elseif case === :empty
        0.5
    else
        1.25
    end
    @test isapprox(loss.to_air, demand; atol=1e-13)
    @test isapprox(sum(left) + demand + loss.vented - added, initial; atol=1e-13)
    @test isapprox(
        sum(water.vented_own_m) + sum(water.vented_flow_m), loss.vented; atol=1e-13
    )
    if case in (:ice, :unknown)
        # Each marker gives the same fraction of its pore volume, including the one at the limit.
        @test isequal(added, 0.07500000000000001)
        @test isequal(left, [0.25, 0.7])
    elseif case === :ice_gain
        # The frozen marker keeps 0.025 m² of the inflow.
        # The second marker vents 0.1 m² of inflow and 0.0125 m² of stored water.
        @test isapprox(added, 0.0; atol=1e-13)
        @test isapprox(left, [0.275, 0.9875]; atol=1e-13)
        @test isapprox(water.vented_flow_m, [0.0, 0.1]; atol=1e-13)
        @test isapprox(water.vented_own_m, [0.0, 0.0125]; atol=1e-13)
    elseif case === :ice_deficit
        # The vent takes 0.125 m² more than the available liquid.
        # The first marker starts at minimum porosity and the second reaches it.
        @test isapprox(added, 0.125; atol=1e-13)
        @test isapprox(left, [0.25, 0.25]; atol=1e-13)
        @test all(iszero, water.vented_flow_m)
        @test isapprox(water.vented_own_m, [0.025, 0.85]; atol=1e-13)
    elseif case === :ice_gain_above
        # The frozen marker keeps 1/3 of the inflow. The second vents the full 0.1125 m².
        @test isapprox(added, 0.0; atol=1e-13)
        @test isapprox(left, [13.0 / 24, 233.0 / 240]; atol=1e-13)
        @test isapprox(water.vented_flow_m, [0.0, 1.0 / 12]; atol=1e-13)
        @test isapprox(water.vented_own_m, [0.0, 7.0 / 240]; atol=1e-13)
    elseif case === :ice_deficit_above
        # The pores share the excess loss of 0.125 m² in proportion to their volumes.
        # Only the second marker reaches minimum porosity.
        @test isapprox(added, 1.0 / 12; atol=1e-13)
        @test isapprox(left, [11.0 / 24, 0.25]; atol=1e-13)
        @test all(iszero, water.vented_flow_m)
        @test isapprox(water.vented_own_m, [1.0 / 24, 5.0 / 6]; atol=1e-13)
    elseif case === :mixed
        # The left node takes 3/14 of each pore volume. Only marker 2 feeds the right.
        @test isapprox(added, 9.0 / 112; atol=1e-13)
        @test isapprox(left, [0.25, 79.0 / 112, 0.25]; atol=1e-13)
    elseif case === :empty
        @test isapprox(added, demand; atol=1e-13)
        @test isapprox(left, [0.25, 0.25]; atol=1e-13)
    elseif case === :joint
        @test isapprox(added, 0.0; atol=1e-13)
        @test isapprox(left, [0.25, 0.625]; atol=1e-13)
        @test isapprox(water.vented_own_m, [0.0, 0.125]; atol=1e-13)
        @test all(iszero, water.vented_flow_m)
    elseif case === :deficit
        @test isapprox(added, 0.125; atol=1e-13)
        @test isapprox(left, [0.25, 0.25]; atol=1e-13)
    elseif case in (:gain, :through, :apart)
        @test isapprox(added, 0.0; atol=1e-13)
        @test isapprox(
            sum(water.vented_flow_m), case === :through ? 0.125 : 0.0; atol=1e-13
        )
        @test isapprox(sum(water.vented_own_m), case === :apart ? 0.125 : 0.0; atol=1e-13)
        expected = if case === :through
            [0.25, 1.0]
        elseif case === :gain
            [0.275, 1.1]
        else
            [0.275, 0.975]
        end
        @test isapprox(left, expected; atol=1e-13)
    else
        @test isapprox(added, 0.0; atol=1e-13)
        @test isapprox(left, [0.25, 1.0 - demand]; atol=1e-13)
    end
end
