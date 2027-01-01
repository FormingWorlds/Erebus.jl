using Test
using Erebus
using JLD2
using Logging
using Random
include("test_helpers.jl")

isdefined(@__MODULE__, :WaterBudgetValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))

const WBV = WaterBudgetValidation

# Largest error of the water sum over all steps, the change of the hydrated fraction, the vented
# water relative to the start, and the relative change of the water per rock of the inner body
function wb_summary(cfg::SimulationConfig)
    rows = WBV.run_water_budget(cfg)
    return (;
        rows,
        err=maximum(abs, WBV.water_budget_error(rows)),
        dX=rows[end].X_mean - rows[1].X_mean,
        vented=rows[end].vented / rows[1].water,
        inner=rows[end].ratio_inner / rows[1].ratio_inner - 1.0,
    )
end

wb_summary(; kwargs...) = wb_summary(WBV.small_body_config(; kwargs...))

const WB_DEHYDRATION = (; X0=0.9, phi0=0.05, T0=760.0)
const WB_VENT = (; reaction=false, venting=true, dt_yr=3000.0)
const WB_MELT_GAS = (;
    volatiles=VolatilesConfig(; active=true),
    magma_transport=MagmaTransportConfig(; active=true, exsolution_active=true),
)

# The two numbers of the water budget at the end of a run
wb_parts(rows) = Erebus.water_budget_parts(rows[end].budget)

# The configuration or section `cfg` with other fields
function wb_with(cfg::T; fields...) where {T}
    names = fieldnames(T)
    old = NamedTuple{names}(getfield.(Ref(cfg), names))
    return T(; merge(old, NamedTuple(fields))...)
end

"""
Water per mole of silicate of 1 rock marker before and after 1 reaction step.

The marker starts with the hydrated fraction `X0` and the porosity `phi0` at the temperature `T`.
"""
function wb_react_marker(X0, phi0, T; dt=1.0e11, limits...)
    co = GridCoordinates(GridConfig(; Nx=5, Ny=5, xsize=1.0e4, ysize=1.0e4))
    grid() = zeros(co.Ny1, co.Nx1)
    X, phi = [X0], [phi0]
    Erebus.perform_thermochemical_reaction!(
        grid(),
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
        cfg=ReactionConfig(;
            hydration_mode=9,
            dehydration_mode=9,
            dtreaction_hydration=1.0e11,
            dtreaction_dehydration=1.0e11,
        ),
        limits...,
    )
    return (;
        X=X[1], phi=phi[1], w0=WBV.water_ratio(X0, phi0), w1=WBV.water_ratio(X[1], phi[1])
    )
end

@testset "The reaction of a marker keeps its water" begin
    @testset "$name" for (name, X0, phi0, T) in (
        ("dry rock takes up water", 0.0, 0.2, 400.0),
        ("fully hydrated rock frees water", 1.0, 0.1, 800.0),
        ("half hydrated rock takes up water", 0.5, 0.2, 400.0),
        ("half hydrated rock frees water", 0.5, 0.1, 800.0),
    )
        r = wb_react_marker(X0, phi0, T)
        @test 0.05 < abs(r.X - X0) < 1.0
        @test isapprox(r.w1, r.w0; rtol=1.0e-13)
    end

    @testset "the rock binds only the water above the smallest porosity $phimin" for phimin in
                                                                                     (
        0.01, 0.05
    )
        r = wb_react_marker(0.0, 0.1, 400.0; phimin=phimin)
        @test 0.01 < r.X < 0.99
        @test isapprox(r.phi, phimin; rtol=1.0e-10)
        @test isapprox(r.w1, r.w0; rtol=1.0e-13)
        # Rock at the smallest porosity has no water to bind, and freed water widens its pores
        at_limit = wb_react_marker(0.0, phimin, 400.0; phimin=phimin)
        @test isapprox(at_limit.phi, phimin; rtol=1.0e-13)
        @test isapprox(at_limit.w1, at_limit.w0; rtol=1.0e-13)
        @test wb_react_marker(1.0, phimin, 800.0; phimin=phimin).phi > 1.2 * phimin
    end

    @testset "porosity limits $limits" for limits in (
        (; phimin=-1.0e-3), (; phimin=0.6, phimax=0.5), (; phimax=1.0)
    )
        @test_throws DomainError wb_react_marker(0.0, 0.1, 400.0; limits...)
        @test isfinite(wb_react_marker(0.0, 0.1, 400.0; phimin=0.0, phimax=0.5).w1)
    end
end

@testset "The water budget bodies use an insulated surface" begin
    dry = WBV.small_body_config(; WB_DEHYDRATION..., phi0=1.0e-4)
    vented = WBV.small_body_config(; WB_VENT..., k_rock=1.0e-13)
    for cfg in (dry, vented, WBV.long_body_config())
        @test cfg.thermodynamics.surface_temperature === :insulated
        @test Erebus.check_surface_heat_loss(cfg) === nothing
        air = wb_with(cfg.thermodynamics; surface_temperature=:sticky_air)
        @test_throws ArgumentError Erebus.check_surface_heat_loss(
            wb_with(cfg; thermodynamics=air)
        )
    end
end

@testset "Water budget of a rock body" begin
    @testset "Closed cells: $name" for (name, kwargs, dX_min) in (
        ("hydration", (;), 0.02),
        ("hydration, incompressible", (; beta_solid=0.0, beta_fluid=0.0), 0.02),
        ("hydration, planar flow", (; spherical=false), 0.02),
        ("dehydration", WB_DEHYDRATION, 0.05),
        ("dehydration, dry start", (; WB_DEHYDRATION..., phi0=1.0e-4), 5.0e-5),
    )
        r = wb_summary(; kwargs...)
        @test abs(r.dX) > dX_min
        @test r.err < 1.0e-10
        @test iszero(r.vented)
        @test abs(wb_parts(r.rows).remainder) < 1.0e-12
        @test WBV.check_water_budget(r.rows[end].budget, r.rows[end].step)
    end

    @testset "Closed cells with the smallest porosity $phimin" for phimin in (0.015, 0.05)
        base = WBV.small_body_config()
        cfg = wb_with(base; poroelasticity=wb_with(base.poroelasticity; phimin=phimin))
        r = wb_summary(cfg)
        @test 0.02 < r.dX < 1.0
        @test r.err < 1.0e-10
        @test abs(wb_parts(r.rows).remainder) < 1.0e-12
        @test r.rows[end].phi_min >= phimin * (1.0 - 1.0e-12)
    end

    @testset "Connected cells: $name" for (name, kwargs, dX, vented_min) in (
        ("hydration", (; venting=true, dt_yr=3000.0), (0.01, 1.0), 0.0),
        ("vent with inflow", WB_VENT, (-1.0e-12, 1.0e-12), 0.02),
        ("vent, planar flow", (; WB_VENT..., spherical=false), (-1.0e-12, 1.0e-12), 0.02),
        (
            "vent with inflow and dehydration",
            (; WB_DEHYDRATION..., venting=true),
            (-1.0, -0.015),
            0.01,
        ),
    )
        r = wb_summary(; kwargs..., k_rock=1.0e-13)
        @test dX[1] < r.dX < dX[2]
        @test r.vented >= vented_min
        @test r.err < 1.0e-10
        @test abs(wb_parts(r.rows).remainder) < 1.0e-12
        # Without a sure amount of vented water the share of the counted changes has no scale
        if vented_min > 0.0
            @test WBV.check_water_budget(r.rows[end].budget, r.rows[end].step)
        end
        # The inner body, out of reach of the vent cells, exchanges water only where the cells connect
        closed = wb_summary(; kwargs...)
        @test closed.err < 1.0e-10
        @test closed.vented >= vented_min
        @test abs(closed.inner) < 1.0e-10
        @test 1.0e-4 < abs(r.inner) < 0.5
    end

    @testset "The freed bound water of a heated body is found again" begin
        r = wb_summary(WBV.heated_body_config())
        @test [row.step for row in r.rows] == 0:150
        @test r.rows[1].T_max < 667.0 < r.rows[end].T_max
        @test r.rows[end].X_mean < 0.1 * r.rows[1].X_mean
        @test 0.05 < r.vented < 1.0
        @test r.err < 5.0e-3
        # The markers hold the water of the budget; an empty budget would pass the 2 checks below
        @test isapprox(r.rows[end].budget.now, r.rows[end].water; rtol=1.0e-9)
        @test abs(wb_parts(r.rows).remainder) < 1.0e-12
        @test WBV.check_water_budget(r.rows[end].budget, r.rows[end].step)
    end
end

# State of a small body after the setup, with its coordinates and workspaces
wb_state(; kwargs...) = wb_state(WBV.small_body_config(; kwargs...))
function wb_state(cfg::SimulationConfig)
    return mktempdir() do dir
        with_logger(NullLogger()) do
            state, coords, ws, io, _ = Erebus.init_simulation(
                cfg; output_path=dir, restart_from="", force_restart_config=false
            )
            io === nothing || close(io)
            return (; state, coords, ws, cfg)
        end
    end
end

@testset "The reaction of a step keeps the smallest porosity of the configuration" begin
    base = WBV.small_body_config()
    s = wb_state(wb_with(base; poroelasticity=wb_with(base.poroelasticity; phimin=0.05)))
    core = s.state.markers.core
    rock = core.tm .< 3
    s.state.timestep, s.state.dt = 2, 1.0e12
    fill!(s.state.grids.tk2, 400.0)
    Erebus._step_thermochemical_reaction!(s.state, s.coords, s.cfg, s.ws, 1)
    @test isapprox(core.phinewm[rock], fill(0.05, count(rock)); rtol=1.0e-10)
    cutoff = Erebus._reaction_cutoff(core, core.phim, core.phinewm, s.cfg.poroelasticity)
    @test abs(cutoff) < 1.0e-10 * Erebus.rock_water_mass(core, core.XWsolidm, core.phinewm)
end

# Water dissolved in the silicate of all rock markers [kg]
function wb_dissolved_water(markers, cfg)
    core, w = markers.core, markers.groups.volatiles.XH2Om
    return sum(findall(<(3), core.tm)) do m
        solid = core.n_rock_m[m] * WBV.solid_volume(core.XWsolidm[m])
        return 0.01 * w[m] * cfg.materials.rhosolidm[1] * solid
    end
end

# Pore volume of all rock markers [m^3, or m^2 with planar flow]
function wb_pore_volume(core)
    return sum(
        Erebus.marker_pore_volume(core.n_rock_m[m], core.XWsolidm[m], core.phim[m]) for
        m in eachindex(core.tm) if core.tm[m] < 3;
        init=0.0,
    )
end

# Move the pore water of all markers for the fluxes and the vent rate of the grid
function wb_move_pore_water!(s, dt; phimin=1.0e-4, phimax=0.9999)
    core, g, cfg = s.state.markers.core, s.state.grids, s.cfg
    loss = Erebus.pore_water_loss(
        core,
        g.qxD,
        g.qyD,
        g.S_vent_grid,
        dt;
        coords=s.coords,
        phimin=phimin,
        spherical_flow=cfg.geometry.spherical_flow,
        xcenter=cfg.geometry.xcenter,
        ycenter=cfg.geometry.ycenter,
    )
    res = advance_marker_thermo_porosity_venting!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        core.phim,
        g.DT,
        g.tk2,
        dt,
        2,
        length(core.tm);
        coords=s.coords,
        phimin=phimin,
        phimax=phimax,
        w3d_m=core.w3d_m,
        n_rock_m=core.n_rock_m,
        XWsolidm=core.XWsolidm,
        pore_loss=loss,
        spherical_flow=cfg.geometry.spherical_flow,
        transfer_log_mode=:none,
    )
    return (; loss, res)
end

@testset "Rock amount of the markers" begin
    @testset "pore volume at porosity $phi" for phi in (-1.0e-3, 1.0, NaN)
        @test_throws DomainError Erebus.marker_pore_volume(1.0e3, 0.5, phi)
        volume = Erebus.marker_pore_volume(1.0e3, 0.5, 0.2)
        @test isapprox(volume, 0.25 * 1.0e3 * WBV.solid_volume(0.5); rtol=1.0e-12)
        @test iszero(Erebus.marker_pore_volume(1.0e3, 0.5, 0.0))
    end

    @testset "$name" for (name, spherical, body) in (
        ("sphere", true, 4.0 / 3.0 * pi * 7.0e3^3), ("disc", false, pi * 7.0e3^2)
    )
        core = wb_state(; X0=0.3, phi0=0.2, spherical=spherical).state.markers.core
        rock = core.tm .< 3
        bulk = core.n_rock_m .* WBV.solid_volume.(core.XWsolidm) ./ (1.0 .- core.phim)
        @test isapprox(sum(bulk[rock]), body; rtol=0.02)
        @test all(iszero, core.n_rock_m[.!rock])
        # The markers of a disc have equal volumes, those of a sphere grow with the radius
        ring = spherical ? core.w3d_m[rock] : ones(count(rock))
        @test all(isapprox.(bulk[rock] ./ ring, bulk[rock][1] / ring[1]; rtol=1.0e-12))
    end

    # A plain sum of equal terms drifts with the number of markers, 1e-10 at 6 million of them
    @testset "the water of equal markers adds up without a rounding error, X = $X" for (
        X, phi
    ) in (
        (0.3, 0.2), (0.85, 0.03)
    )
        core = wb_state(; spherical=false).state.markers.core
        core.n_rock_m .= 0.7
        core.XWsolidm .= X
        core.phim .= phi
        water() = Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
        core.tm .= 3
        core.tm[1] = 1
        single = water()
        V_pore = Erebus.marker_pore_volume(0.7, X, phi)
        moles = 0.7 * X + V_pore / Erebus.VH₂Oᶠ
        @test isapprox(single, moles * Erebus.MH₂O; rtol=1.0e-15)
        core.tm .= 1
        @test length(core.tm) >= 1000
        @test isapprox(water(), length(core.tm) * single; rtol=1.0e-15)
    end

    @testset "A marker that is added takes half of the rock of its source" begin
        s = wb_state(; X0=0.3)
        core = s.state.markers.core
        n0, w0 = sum(core.n_rock_m), Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
        gone = findall(m -> core.tm[m] < 3 && core.xm[m] < 8.0e3, eachindex(core.tm))
        n_gone = sum(core.n_rock_m[gone])
        # Leave a hole that the markers of the rim must fill
        core.xm[gone] .= 15.0e3
        n_old = length(core.tm)
        n_new = Erebus.replenish!(s.state, s.coords, s.cfg)
        @test n_new > n_old && 0.0 < n_gone < n0
        @test length(core.n_rock_m) == n_new
        @test isapprox(sum(core.n_rock_m), n0; rtol=1.0e-13)
        @test isapprox(
            Erebus.rock_water_mass(core, core.XWsolidm, core.phim), w0; rtol=1.0e-13
        )
    end

    @testset "A source with several new markers halves its rock each time" begin
        # All markers of a disc start with the same amount of rock
        s = wb_state(; X0=0.3, spherical=false)
        core = s.state.markers.core
        n0, n_total = core.n_rock_m[findfirst(<(3), core.tm)], sum(core.n_rock_m)
        core.xm[findall(m -> core.tm[m] < 3 && core.xm[m] < 8.0e3, eachindex(core.tm))] .=
            15.0e3
        n_old = length(core.tm)
        n_new = Erebus.replenish!(s.state, s.coords, s.cfg)
        halvings = [log2(n0 / core.n_rock_m[m]) for m in 1:n_new if core.tm[m] < 3]
        added = [log2(n0 / core.n_rock_m[m]) for m in (n_old + 1):n_new if core.tm[m] < 3]
        @test all(isapprox.(halvings, round.(halvings); atol=1.0e-9))
        @test isapprox(sum(core.n_rock_m), n_total; rtol=1.0e-13)
        @test length(added) > 10 && minimum(added) > 0.5
        @test 1.5 < maximum(added) < 20.0
    end
end

@testset "A split marker keeps the sources of the reaction, $name" for (name, spherical) in
                                                                       (
    ("sphere", true), ("disc", false)
)
    # Sources at the nodes of a body with random hydration that loses water, before and after a marker is split
    s = wb_state(; phi0=0.2, T0=690.0, spherical=spherical)
    core, g = s.state.markers.core, s.state.grids
    rng = MersenneTwister(3)
    core.XWsolidm0 .= core.XWsolidm .= 0.3 .* rand(rng, length(core.tm))
    core.n_rock_m .= 0.0
    Erebus.fill_rock_amounts!(
        core,
        s.coords;
        spherical_flow=spherical,
        xcenter=s.cfg.geometry.xcenter,
        ycenter=s.cfg.geometry.ycenter,
    )
    s.state.dt = 1.0e10
    fill!(g.tk2, 690.0)
    function sources()
        core.XWsolidm .= core.XWsolidm0
        Erebus._step_thermochemical_reaction!(s.state, s.coords, s.cfg, s.ws, 1)
        return copy(g.DQPF), copy(g.DHP), copy(g.DMP), copy(s.ws.thermal.C_rxn)
    end
    before = sources()
    m = argmin(hypot.(core.xm .- 8.0e3, core.ym .- 9.0e3))
    # Air far away becomes the second half of the marker
    twin = findfirst(>=(3), core.tm)
    for name in (:xm, :ym, :tm, :tkm, :XWsolidm0, :XWsolidm, :phim, :phinewm, :pfm0, :w3d_m)
        values = getfield(core, name)
        values[twin] = values[m]
    end
    core.n_rock_m[m] /= 2.0
    core.n_rock_m[twin] = core.n_rock_m[m]
    after = sources()
    near = abs.(s.coords.xp .- 1.0e4)' .< 6.0e3 .&& abs.(s.coords.yp .- 1.0e4) .< 6.0e3
    for (a, b) in zip(after, before)
        @test 0.0 < maximum(abs, b[near]) < Inf
        @test isapprox(a[near], b[near]; rtol=1.0e-12)
    end
end

@testset "Pore water that flows between the markers" begin
    # Random fluxes over a body of random porosity, composition and amount of rock
    function random_state(rng; spherical=true)
        s = wb_state(; spherical=spherical)
        core, g = s.state.markers.core, s.state.grids
        for m in eachindex(core.tm)
            core.xm[m] += 200.0 * (rand(rng) - 0.5)
            core.tm[m] < 3 || continue
            core.phim[m] = 0.05 + 0.3 * rand(rng)
            core.XWsolidm[m] = rand(rng)
            core.n_rock_m[m] *= 0.5 + rand(rng)
        end
        g.qxD .= 1.0e-9 .* (rand(rng, size(g.qxD)...) .- 0.5)
        g.qyD .= 1.0e-9 .* (rand(rng, size(g.qyD)...) .- 0.5)
        g.S_vent_grid .= 2.0e-14 .* rand(rng, size(g.S_vent_grid)...)
        return s
    end

    @testset "sum of the water, $name" for (name, spherical, dt, cut) in (
        ("spherical flow", true, 1.0e10, false),
        ("planar flow", false, 1.0e10, false),
        ("more outflow than the pores hold", true, 4.0e12, true),
    )
        s = random_state(MersenneTwister(7); spherical=spherical)
        core = s.state.markers.core
        phi0, n0, V0 = copy(core.phim), copy(core.n_rock_m), wb_pore_volume(core)
        (; loss, res) = wb_move_pore_water!(s, dt)
        V1 = wb_pore_volume(core)
        @test 1.0e-3 < maximum(abs, core.phim .- phi0) < 1.0
        @test isapprox(V1 + loss.vented + loss.to_air - res.V_cutoff, V0; rtol=1.0e-12)
        # Markers inside the limits add nothing to the cut-off, not even a rounding error
        @test cut ? abs(res.V_cutoff) > 1.0e-3 * V0 : iszero(res.V_cutoff)
        @test isapprox(core.n_rock_m, n0; rtol=1.0e-15)
        @test all(1.0e-4 .<= core.phim[core.tm .< 3] .<= 0.9999)
        @test 0.0 < loss.vented < V0
    end

    @testset "the step needs the amount of rock of the markers" begin
        s = wb_state()
        core, g = s.state.markers.core, s.state.grids
        node = zeros(s.coords.Ny1, s.coords.Nx1)
        loss = (; flow=node, vent=node, vented=0.0, to_air=0.0)
        phi = copy(core.phim)
        for given in ((;), (; n_rock_m=core.n_rock_m), (; XWsolidm=core.XWsolidm))
            @test_throws ArgumentError advance_marker_thermo_porosity_venting!(
                core.xm,
                core.ym,
                core.tm,
                core.tkm,
                core.phim,
                g.DT,
                g.tk2,
                1.0e10,
                2,
                length(core.tm);
                coords=s.coords,
                pore_loss=loss,
                given...,
            )
        end
        @test isapprox(core.phim, phi; rtol=1.0e-15)
    end

    # Rock markers of porosity 0.2 on a regular lattice, so that each node holds 1 cell of them
    # Linear flow has divergence 2c [1/s] and every cell has vent rate S [1/s].
    function lattice_state(; c=0.0, S=0.0)
        s = wb_state(; spherical=false, phi0=0.2)
        core, co = s.state.markers.core, s.coords
        for m in eachindex(core.tm)
            j, i = fldmod1(m, (co.Ny - 1) * co.Nymc)
            core.xm[m] = (j - 0.5) * co.dxm
            core.ym[m] = (i - 0.5) * co.dym
        end
        core.tm .= 1
        core.phim .= core.phinewm .= 0.2
        fill!(core.n_rock_m, 0.0)
        Erebus.fill_rock_amounts!(
            core, co; spherical_flow=false, xcenter=co.xcenter, ycenter=co.ycenter
        )
        g = s.state.grids
        for j in 1:co.Nx1, i in 1:co.Ny1
            g.qxD[i, j] = c * (co.xvx[min(j, end)] - co.xcenter)
            g.qyD[i, j] = c * (co.yvy[min(i, end)] - co.ycenter)
        end
        fill!(g.S_vent_grid, S)
        inside = abs.(core.xm .- co.xcenter) .< 6.0e3
        inside .&= abs.(core.ym .- co.ycenter) .< 6.0e3
        return (; s..., inside=findall(inside))
    end

    @testset "the step moves the water along the flux, sign $sgn" for sgn in (1.0, -1.0)
        s = lattice_state()
        core, g, co = s.state.markers.core, s.state.grids, s.coords
        acc = s.state.accumulators
        s.state.timestep, s.state.dt = 2, 1.0e10
        volumes() = Erebus.marker_pore_volume.(core.n_rock_m, core.XWsolidm, core.phim)
        V0 = volumes()
        # Flow through 1 face, from node (6, 6) to node (6, 7), and 1 vent at node (4, 5)
        g.qxD .= g.qyD .= g.S_vent_grid .= 0.0
        q, S = sgn * 1.0e-9, 1.0e-13
        g.qxD[6, 6] = q
        g.S_vent_grid[4, 5] = S
        cfg = wb_with(s.cfg; venting=VentingConfig(; active=true))
        Erebus.vent_and_degas!(s.state, co, cfg)
        dV = volumes() .- V0
        V_face, V_vent = q * s.state.dt * co.dy, S * s.state.dt * co.dx * co.dy
        @test isapprox(sum(dV), -V_vent; rtol=1.0e-9)
        # Only the markers around these 3 nodes change
        near(m, i, j) =
            abs(core.xm[m] - co.xp[j]) < co.dx && abs(core.ym[m] - co.yp[i]) < co.dy
        away = filter(eachindex(dV)) do m
            return !(near(m, 6, 6) || near(m, 6, 7) || near(m, 4, 5))
        end
        @test length(away) > 100 && maximum(abs, dV[away]) < 1.0e-12 * V_vent
        # The centre of the water moves by 1 cell in x for the water of the face
        shift_x = sum(dV .* (core.xm .- co.xp[5])) - V_face * co.dx
        shift_y = sum(dV .* (core.ym .- co.yp[4]))
        @test abs(shift_x) < 1.0e-9 * abs(V_face) * co.dx
        @test abs(shift_y) < 1.0e-9 * abs(V_face) * co.dy
        @test isapprox(acc.water_budget.vented, 1000.0 * V_vent; rtol=1.0e-9)
        @test iszero(acc.water_budget.cutoff)
    end

    @testset "without venting a rate in the grid takes no water" begin
        s = lattice_state()
        core, g, acc = s.state.markers.core, s.state.grids, s.state.accumulators
        s.state.timestep, s.state.dt = 2, 1.0e10
        fill!(g.qxD, 0.0)
        fill!(g.qyD, 0.0)
        fill!(g.S_vent_grid, 1.0e-13)
        V0 = wb_pore_volume(core)
        @test !s.cfg.venting.active
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        @test isapprox(wb_pore_volume(core), V0; rtol=1.0e-13)
        @test iszero(acc.water_budget.vented) && iszero(acc.M_vent_total)
    end

    @testset "a vent takes no more than the rock of its cell holds, $name" for (
        name, spherical
    ) in (
        ("sphere", true), ("disc", false)
    )
        s = wb_state(; WB_VENT..., spherical=spherical, phi0=0.2)
        state, core, g, hm = s.state, s.state.markers.core, s.state.grids, s.ws.hydromech
        Erebus.interpolate_markers_to_grid!(state, s.coords, s.cfg)
        # Little rock is left, with a strong pressure and a porosity that differs by marker
        core.n_rock_m .*= 0.05
        core.phim .= [0.2 + 0.1 * sin(m) for m in eachindex(core.phim)]
        core.phinewm .= core.phim
        state.timestep, state.dt = 2, 1.0e13
        geometry = (;
            coords=s.coords,
            spherical_flow=spherical,
            xcenter=s.cfg.geometry.xcenter,
            ycenter=s.cfg.geometry.ycenter,
        )
        phimin = 0.1
        Erebus.drainable_pore_fraction!(hm.vents.pores, core; geometry..., phimin=phimin)
        cfg = wb_with(s.cfg; poroelasticity=wb_with(s.cfg.poroelasticity; phimin=phimin))
        g.pf .= g.pr .= 1.0e8
        fill!(g.qxD, 0.0)
        fill!(g.qyD, 0.0)
        set_vent_rates!(state, s.coords, cfg; hm.vents)
        open = g.S_vent_grid .> 0.0
        @test count(open) > 8
        @test isapprox(g.S_vent_grid[open] .* state.dt, hm.vents.pores[open]; rtol=1.0e-12)
        @test maximum(hm.vents.pores[open]) < 0.02
        V0 = wb_pore_volume(core)
        (; loss, res) = wb_move_pore_water!(s, state.dt; phimin=phimin)
        @test 1.0e-3 * V0 < loss.vented < V0
        @test isapprox(wb_pore_volume(core), V0 - loss.vented; rtol=1.0e-12)
        @test abs(res.V_cutoff) < 1.0e-12 * V0
        @test minimum(core.phim[core.tm .< 3]) > phimin * (1.0 - 1.0e-12)
    end

    @testset "vents pass on the inflow of full pores, $name" for (name, phimin) in (
        ("no free water", 0.2), ("some free water", 0.19)
    )
        s = lattice_state(; c=-2.5e-14)
        core, g, coords = s.state.markers.core, s.state.grids, s.coords
        geometry = (;
            coords,
            s.cfg.geometry.spherical_flow,
            s.cfg.geometry.xcenter,
            s.cfg.geometry.ycenter,
        )
        dt = 1.0e11
        core.phinewm .= core.phim
        free = zero(g.pf)
        Erebus.drainable_pore_fraction!(free, core; geometry..., phimin)
        # All cells vent their free water and all water that the flow brings
        for j in 2:coords.Nx, i in 2:coords.Ny
            divq = Erebus._darcy_divergence(g.qxD, g.qyD, i, j, values(geometry)...)
            g.S_vent_grid[i, j] = max(free[i, j] / dt - divq, 0.0)
        end
        V0 = wb_pore_volume(core)
        (; loss, res) = wb_move_pore_water!(s, dt; phimin)
        @test loss.to_air < 0.0 && loss.vented > -loss.to_air * (1.0 - 1.0e-12)
        @test isapprox(core.phim[s.inside], fill(phimin, length(s.inside)); rtol=1.0e-10)
        @test isapprox(wb_pore_volume(core), V0 - loss.to_air - loss.vented; rtol=1.0e-12)
        @test abs(res.V_cutoff) < 1.0e-12 * V0
    end

    @testset "a porosity limit stops the marker and counts the rest" begin
        # Flow of rate div q = 2c with |2c| dt = 0.5 cell volumes, over the limit both ways
        for (c, limit) in ((2.5e-12, 0.1), (-2.5e-12, 0.25))
            s = lattice_state(; c)
            core = s.state.markers.core
            V0 = wb_pore_volume(core)
            (; loss, res) = wb_move_pore_water!(s, 1.0e11; phimin=0.1, phimax=0.25)
            @test all(isapprox.(core.phim[s.inside], limit; rtol=1.0e-12))
            V_free = V0 - loss.to_air
            @test isapprox(res.V_cutoff, wb_pore_volume(core) - V_free; rtol=1.0e-9)
            @test isapprox(sign(res.V_cutoff), sign(c); atol=1.0e-12)
        end
    end

    @testset "equal markers follow the exact step" begin
        # Flow away from the centre with div q = 2c, and a vent rate in all cells
        c, S, dt = 1.0e-13, 1.0e-13, 1.0e11
        s = lattice_state(; c, S)
        core, inside = s.state.markers.core, s.inside
        wb_move_pore_water!(s, dt)
        loss = (2.0 * c + S) * dt
        exact = (0.2 - loss) / (1.0 - loss)
        @test length(inside) > 100
        @test all(isapprox.(core.phim[inside], exact; rtol=1.0e-12))
        # A limit just below this porosity does not act, a limit just above it does
        for (factor, acts) in ((0.999, false), (1.001, true))
            s = lattice_state(; c, S)
            wb_move_pore_water!(s, dt; phimin=factor * exact)
            phi = s.state.markers.core.phim[inside]
            @test all(isapprox.(phi, acts ? factor * exact : exact; rtol=1.0e-12))
        end
        # An exponential step with the same rate gives another porosity
        @test !isapprox(exact, 0.2 / (0.8 * exp(loss / 0.2) + 0.2); rtol=1.0e-3)
    end
end

@testset "Water budget of a run" begin
    @testset "telemetry columns" begin
        mktempdir() do dir
            cfg = WBV.small_body_config(;
                WB_DEHYDRATION..., venting=true, k_rock=1.0e-13, n_steps=4
            )
            state = with_logger(NullLogger()) do
                redirect_stderr(devnull) do
                    return simulation_loop(cfg; output_path=dir)
                end
            end
            lines = split.(readlines(joinpath(dir, "telemetry.csv")), ",")
            last_row = Dict(zip(lines[1], lines[end]))
            value(name) = parse(Float64, last_row[name])
            rows = WBV.water_budget_of_outputs(dir)
            @test length(lines) == 5
            @test isapprox(
                WBV.telemetry_budget_error(dir, 4),
                maximum(abs, WBV.water_budget_error(rows));
                atol=1.0e-12,
            )
            @test isapprox(value("M_vent_H2O_pore"), rows[end].vented; rtol=1.0e-12)
            @test rows[end].vented > 1.0e-3 * rows[1].water
            @test isapprox(
                value("water_budget_error"), WBV.water_budget_error(rows)[end]; atol=1.0e-12
            )
            @test abs(value("M_H2O_cutoff")) < 1.0e-10 * rows[1].water
            @test abs(value("M_H2O_to_air")) < 1.0e-10 * rows[1].water
            @test isapprox(value("M_vent_H2O_dissolved"), 0.0; atol=1.0e-12)
            wb = state.accumulators.water_budget
            @test isapprox(wb.start, rows[1].water; rtol=1.0e-12)
            @test isapprox(wb.now, rows[end].water; rtol=1.0e-12)
            parts = Erebus.water_budget_parts(wb)
            @test isapprox(value("water_budget_remainder"), parts.remainder; atol=1.0e-15)
            @test isapprox(value("water_counted_per_vented"), parts.counted; rtol=1.0e-12)
        end
    end

    @testset "a run stops when water appears or disappears without a source" begin
        # Sources that are switched on but bring nothing in this step do not excuse a change
        @testset "$name" for (name, options) in (
            ("no source", (;)),
            (
                "accretion before its start",
                (; accretion=AccretionConfig(; active=true, t_start_myr=3.0)),
            ),
            (
                "melt and organics without gas",
                (;
                    WB_MELT_GAS...,
                    refractory=RefractoryConfig(; active=true, kinetics_active=true),
                ),
            ),
        )
            s = wb_state(; phi0=0.2)
            cfg = wb_with(s.cfg; options...)
            core, acc = s.state.markers.core, s.state.accumulators
            Erebus.vent_and_degas!(s.state, s.coords, cfg)
            rock = core.tm .< 3
            @test isapprox(core.phim[rock], fill(0.2, count(rock)); rtol=1.0e-12)
            phi = copy(core.phinewm)
            # A porosity change dphi/phi = d changes the pore water of this rock by 1.25 d
            for d in (0.88e-10, -0.88e-10)
                # Before the step, in the reaction, and in the pore flow
                core.phim .= core.phinewm .= phi .* (1.0 + d)
                @test_throws "a step without a water source" Erebus.vent_and_degas!(
                    s.state, s.coords, cfg
                )
                core.phim .= phi
                @test_throws "the reaction" Erebus.vent_and_degas!(s.state, s.coords, cfg)
                core.phinewm .= phi
                loss = (; vented=1.25 * d * wb_pore_volume(core), to_air=0.0)
                @test_throws "the pore flow" Erebus._count_moved_water!(
                    acc, core, loss, 0.0
                )
            end
            # A change of 0.9 of the limit of 1e-10 passes
            core.phim .= core.phinewm .= phi .* (1.0 + 7.2e-11)
            Erebus.vent_and_degas!(s.state, s.coords, cfg)
            @test abs(Erebus.water_budget_error(acc.water_budget)) < 1.0e-10
            # The check of the whole run finds the change that the check of the step lets pass
            remainder = Erebus.water_budget_parts(acc.water_budget).remainder
            @test isapprox(remainder, 1.25 * 7.2e-11; rtol=1.0e-3)
            @test !WBV.check_water_budget(acc.water_budget, 3)
        end
    end

    @testset "a wrong porosity at a limit is not taken for a cut-off" begin
        s = wb_state(; phi0=0.2)
        core = s.state.markers.core
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        @testset "porosity $limit" for limit in (Erebus.phimin, Erebus.phimax)
            core.phinewm[core.tm .< 3] .= limit
            @test_throws "the reaction" Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
            @test iszero(s.state.accumulators.water_budget.cutoff)
        end
    end

    @testset "the reaction counts the water that a porosity limit adds or takes" begin
        s = wb_state(; X0=0.7, phi0=0.2)
        core, acc = s.state.markers.core, s.state.accumulators
        lo, hi, still = findall(<(3), core.tm)[1:3]
        core.phim[[lo, still]] .= 5.0e-5
        core.phim[hi] = 0.99988
        core.phinewm .= core.phim
        start = Erebus.rock_water_mass(core, core.XWsolidm0, core.phim)
        # The freed water of the first marker leaves it below phimin, that of the second one
        # brings it above phimax, and the third one does not react
        core.XWsolidm[lo], core.phinewm[lo] = 0.7 - 1.0e-6, Erebus.phimin
        core.XWsolidm[hi], core.phinewm[hi] = 0.1, Erebus.phimax
        change(m) =
            WBV.M_WATER *
            core.n_rock_m[m] *
            (
                WBV.water_ratio(core.XWsolidm[m], core.phinewm[m]) -
                WBV.water_ratio(0.7, core.phim[m])
            )
        added, taken = change(lo), change(hi)
        Erebus._count_reaction_water!(acc, core, s.cfg)
        wb = acc.water_budget
        @test added > 1.0e-9 * start && taken < -1.0e-7 * start
        @test isapprox(wb.cutoff, added + taken; rtol=1.0e-6)
        @test isapprox(wb.now, start + added + taken; rtol=1.0e-12)
        @test iszero(wb.supplied)
    end

    @testset "a reaction that binds more water than the pores held is not a cut-off" begin
        s = wb_state(; phi0=0.01)
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        m = findfirst(<(3), core.tm)
        core.XWsolidm[m], core.phinewm[m] = 0.9, Erebus.phimin
        @test_throws "more water than its pores held" Erebus.vent_and_degas!(
            s.state, s.coords, s.cfg
        )
        # The smallest hydrated fraction of 1e-4 needs more water than rock at phimin can give
        core.phim[m] = core.phinewm[m] = Erebus.phimin
        core.XWsolidm[m] = core.XWsolidm0[m]
        acc.water_budget = Erebus.zero_water_budget()
        core.XWsolidm[m] = 1.0e-4
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        bound = Erebus.marker_water_mass(core.n_rock_m[m], 1.0e-4, 0.0)
        @test isapprox(acc.water_budget.cutoff, bound; rtol=1.0e-2)
    end

    @testset "a source must state the water that it brought" begin
        s = wb_state(; phi0=0.2)
        core, acc = s.state.markers.core, s.state.accumulators
        before = Erebus.rock_water_mass(core, core.XWsolidm0, core.phim)
        core.phim[findfirst(<(3), core.tm)] = 0.25
        brought = Erebus.rock_water_mass(core, core.XWsolidm0, core.phim) - before
        @test brought > 1.0e-6 * before
        for stated in (0.0, 0.999 * brought, 1.001 * brought)
            @test_throws "water budget: accretion" Erebus._count_new_water!(
                acc, core, before, stated, "accretion"
            )
        end
        @test iszero(acc.water_budget.new)
        Erebus._count_new_water!(acc, core, before, brought, "accretion")
        @test isapprox(acc.water_budget.new, brought; rtol=1.0e-13)
    end

    @testset "gas from melt only enters the pores, reaction $reaction" for reaction in
                                                                           (true, false)
        s = wb_state(; phi0=0.2, reaction=reaction)
        cfg = wb_with(s.cfg; WB_MELT_GAS...)
        core = s.state.markers.core
        phi = copy(core.phim)
        # A step in which the gas changes the porosity by the relative amount d
        function step_with_gas(d)
            core.phim .= core.phinewm .= phi
            core.phinewm .*= 1.0 + d
            Erebus.vent_and_degas!(s.state, s.coords, cfg; phi_before_melt=phi)
            return s.state.accumulators.water_budget
        end
        @test iszero(step_with_gas(0.0).supplied)
        # The melt states no gas, so the pores must not change in either direction
        for d in (-0.88e-10, 0.88e-10, 0.25)
            @test_throws "gas from melt" step_with_gas(d)
        end
        # Water that enters before the gas is not a supply either
        phi .*= 1.0 + 0.88e-10
        @test_throws "a step without a water source" step_with_gas(0.0)
    end

    @testset "gas from melt is a supply, reaction $reaction" for reaction in (true, false)
        s = wb_state(; phi0=0.2, reaction=reaction)
        cfg = wb_with(s.cfg; WB_MELT_GAS...)
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, cfg)
        start, phi = acc.water_budget.now, copy(core.phim)
        rock = findall(<(3), core.tm)
        gas_m = zeros(length(core.tm))
        gas_m[rock[1:50]] .= 0.25 / 0.75 - 0.25
        gas_m[rock[51]] = Erebus.gas_capacity(0.2, Erebus.phimax)
        core.phinewm .= Erebus.porosity_with_gas.(core.phinewm, gas_m)
        @test isapprox(core.phinewm[rock[50:51]], [0.25, Erebus.phimax]; rtol=1.0e-12)
        acc.water_budget = (;
            acc.water_budget..., melt_gas=Erebus.gas_water_mass(core, core.XWsolidm, gas_m)
        )
        Erebus.vent_and_degas!(s.state, s.coords, cfg; phi_before_melt=phi)
        wb = acc.water_budget
        gas =
            WBV.M_WATER * sum(rock[1:51]) do m
                phi_gas = m == rock[51] ? Erebus.phimax : 0.25
                return core.n_rock_m[m] *
                       (WBV.water_ratio(0.0, phi_gas) - WBV.water_ratio(0.0, 0.2))
            end
        @test isapprox(wb.supplied, gas; rtol=1.0e-9)
        @test isapprox(wb.now, start + gas; rtol=1.0e-12)
        @test iszero(wb.cutoff)
        @test WBV.check_water_budget(wb, 2)
        @test !WBV.check_water_budget((; wb..., supplied=0.0), 2)
    end

    @testset "gas from hot rock is a supply, reaction $reaction" for reaction in
                                                                     (true, false)
        base = WBV.small_body_config(; phi0=0.2, reaction=reaction)
        s = wb_state(
            wb_with(
                base;
                volatiles=VolatilesConfig(; active=true, initial_water_wtpct=2.0),
                melting=MeltingConfig(; active=true),
            ),
        )
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        start = acc.water_budget.now
        rock = findall(<(3), core.tm)
        core.tkm[rock[1:50]] .= 1700.0
        dissolved() = wb_dissolved_water(s.state.markers, s.cfg)
        w0 = dissolved()
        Erebus.interpolate_markers_to_grid!(s.state, s.coords, s.cfg)
        @test all(core.phim[rock[1:50]] .> 0.201)
        @test isapprox(core.phim[rock[51:end]], fill(0.2, length(rock) - 50); rtol=1.0e-12)
        gas =
            WBV.M_WATER * sum(rock[1:50]) do m
                return core.n_rock_m[m] *
                       (WBV.water_ratio(0.0, core.phim[m]) - WBV.water_ratio(0.0, 0.2))
            end
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        wb = acc.water_budget
        @test isapprox(wb.supplied, gas; rtol=1.0e-9)
        @test isapprox(wb.supplied, w0 - dissolved(); rtol=1.0e-6)
        @test isapprox(wb.now + wb.vented + wb.to_air, start + gas; rtol=1.0e-12)
    end

    @testset "the pores take up the water that the melt loses, reaction $reaction" for reaction in
                                                                                       (
        true, false
    )
        base = WBV.small_body_config(; phi0=0.2, reaction=reaction)
        s = wb_state(
            wb_with(
                base;
                volatiles=VolatilesConfig(; active=true, initial_water_wtpct=2.0),
                magma_transport=MagmaTransportConfig(; active=true, exsolution_active=true),
            ),
        )
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        start = acc.water_budget.now
        hot = findall(<(3), core.tm)[1:50]
        core.tkm[hot] .= 1700.0
        core.Fm[hot] .= 0.5
        Erebus.snapshot_step_start_inventories!(s.ws, s.state, s.cfg)
        # A reaction of this step moves pore water into the rock, which is not a supply
        phi0, phi1 = copy(core.phim), copy(core.phim)
        if reaction
            rock, X1 = findall(<(3), core.tm), 0.01
            pores = (WBV.water_ratio(0.0, 0.2) - X1) * WBV.V_WATER / WBV.solid_volume(X1)
            core.XWsolidm0[rock] .= 0.0
            core.XWsolidm[rock] .= X1
            phi1[rock] .= pores / (1.0 + pores)
        end
        w0 = wb_dissolved_water(s.state.markers, s.cfg)
        # A second pass of the same step starts again and counts the gas 1 time
        for _ in 1:2
            # Each pass starts with the porosity after the reaction
            reaction && copyto!(core.phinewm, phi1)
            Erebus._run_magma_segregation_step!(
                s.state, s.coords, s.cfg, s.ws, length(core.tm)
            )
        end
        lost = w0 - wb_dissolved_water(s.state.markers, s.cfg)
        # The heat of the step counts with the porosity before the gas
        @test isequal(core.phim, phi0)
        @test all(core.phinewm[hot] .> 1.001 .* phi1[hot])
        Erebus.vent_and_degas!(
            s.state, s.coords, s.cfg; phi_before_melt=s.ws.phim_step_start
        )
        @test lost > 1.0e-3 * start
        @test isapprox(acc.water_budget.supplied, lost; rtol=1.0e-6)
        @test isapprox(acc.water_budget.now, start + lost; rtol=1.0e-9)
        @test iszero(acc.water_budget.melt_gas)
    end

    @testset "gas from organic matter is a supply, reaction $reaction" for reaction in
                                                                           (true, false)
        s = wb_state(
            wb_with(
                WBV.small_body_config(; phi0=0.2, reaction=reaction);
                refractory=RefractoryConfig(; active=true, kinetics_active=true),
            ),
        )
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        start = acc.water_budget.now
        hot = findall(<(3), core.tm)[1:50]
        core.tkm[hot] .= 900.0
        s.state.dt = 1.0e10
        Erebus.update_pyrolysis!(s.state, s.coords, s.cfg)
        ratio(m) = WBV.water_ratio(0.0, core.phim[m]) - WBV.water_ratio(0.0, 0.2)
        gas = WBV.M_WATER * sum(m -> core.n_rock_m[m] * ratio(m), hot)
        Erebus.vent_and_degas!(s.state, s.coords, s.cfg)
        @test gas > 1.0e-6 * start
        @test isapprox(acc.water_budget.supplied, gas; rtol=1.0e-9)
        @test isapprox(acc.water_budget.now, start + gas; rtol=1.0e-12)
    end

    @testset "gas from organic matter stops at the largest porosity" begin
        s = wb_state(
            wb_with(
                WBV.small_body_config(; phi0=0.2, reaction=false);
                refractory=RefractoryConfig(; active=true, kinetics_active=true),
                poroelasticity=PoroelasticConfig(; phimax=0.15),
            ),
        )
        core, acc = s.state.markers.core, s.state.accumulators
        hot = findall(<(3), core.tm)[1:50]
        nearly_full, above = hot[1:25], hot[26:50]
        core.phim[nearly_full] .= 0.1499
        core.phim[above] .= 0.2
        core.tkm[hot] .= 900.0
        s.state.dt = 1.0e10
        Erebus.update_pyrolysis!(s.state, s.coords, s.cfg)
        @test all(m -> isapprox(core.phim[m], 0.15; rtol=1.0e-12), nearly_full)
        @test all(m -> isapprox(core.phim[m], 0.2; rtol=1.0e-12), above)
        ratio = WBV.water_ratio(0.0, 0.15) - WBV.water_ratio(0.0, 0.1499)
        gas = WBV.M_WATER * ratio * sum(core.n_rock_m[nearly_full])
        @test isapprox(acc.water_budget.new, gas; rtol=1.0e-9)
    end

    @testset "accreted rock brings its own water" begin
        s = wb_state(; phi0=0.2)
        cfg = wb_with(
            s.cfg;
            accretion=AccretionConfig(;
                active=true,
                mode=:linear_radius,
                dR_dt_constant=2.0e-8,
                phi_accreted=0.3,
                XWsolid_wet=0.4,
                XWsolid_dry=0.4,
            ),
        )
        core, acc = s.state.markers.core, s.state.accumulators
        Erebus.vent_and_degas!(s.state, s.coords, cfg)
        water() = Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
        start, air = water(), core.tm .== 3
        s.state.dt = 5.0e10
        snapshot = Erebus.snapshot_step_state(s.state, s.coords, s.ws)
        # A step that starts again with a shorter time step counts its rock 1 time
        for dt in (5.0e10, 2.5e10)
            Erebus.restore_step_state!(s.state, Ref(s.coords), s.ws, snapshot)
            s.state.dt = dt
            Erebus.accrete!(s.state, s.coords, cfg)
        end
        n_full = count(core.tm[air] .< 3)
        # Rock that a still shorter step does not reach goes back
        s.state.dt = 1.25e10
        Erebus.reconcile_accretion_timestep!(s.state, snapshot, cfg)
        added = findall(air .& (core.tm .< 3))
        @test 0 < length(added) < n_full
        # Rock of a marker at its place: marker area, length of its ring, porosity 0.3
        area = s.coords.dxm * s.coords.dym
        xc, yc = cfg.geometry.xcenter, cfg.geometry.ycenter
        rock(m) =
            0.7 * area * 2.0 * hypot(core.xm[m] - xc, core.ym[m] - yc) /
            WBV.solid_volume(0.4)
        @test isapprox(core.n_rock_m[added], rock.(added); rtol=1.0e-9)
        @test all(iszero, core.n_rock_m[core.tm .== 3])
        brought = WBV.M_WATER * WBV.water_ratio(0.4, 0.3) * sum(rock, added)
        @test isapprox(water(), start + brought; rtol=1.0e-13)
        Erebus.vent_and_degas!(s.state, s.coords, cfg)
        @test isapprox(acc.water_budget.supplied, brought; rtol=1.0e-9)
        @test abs(Erebus.water_budget_error(acc.water_budget)) < 1.0e-12
    end
end

@testset "Accretion adds no rock to a marker that is rock already" begin
    # A marker at the centre of a sphere has no rock, because its ring has no length
    s = wb_state(; phi0=0.2)
    cfg = wb_with(
        s.cfg;
        accretion=AccretionConfig(;
            active=true, mode=:linear_radius, dR_dt_constant=2.0e-8, phi_accreted=0.3
        ),
    )
    core, acc = s.state.markers.core, s.state.accumulators
    m = argmin(hypot.(core.xm .- acc.xcenter, core.ym .- acc.ycenter))
    core.n_rock_m[m] = 0.0
    core.xm[m] += 100.0
    Erebus.vent_and_degas!(s.state, s.coords, cfg)
    air, n0 = core.tm .== 3, copy(core.n_rock_m)
    s.state.dt = 5.0e10
    Erebus.accrete!(s.state, s.coords, cfg)
    @test iszero(core.n_rock_m[m])
    @test isapprox(core.n_rock_m[.!air], n0[.!air]; rtol=1.0e-15)
    @test count(core.tm[air] .< 3) > 10
    @test all(>(1.0e-3 * maximum(n0)), core.n_rock_m[air .& (core.tm .< 3)])
end

@testset "A shorter accretion step gives back rock, not gas from melt" begin
    s = wb_state(; phi0=0.2, reaction=false)
    cfg = wb_with(
        s.cfg;
        accretion=AccretionConfig(;
            active=true, mode=:linear_radius, dR_dt_constant=2.0e-8, phi_accreted=0.3
        ),
        WB_MELT_GAS...,
    )
    core, acc = s.state.markers.core, s.state.accumulators
    Erebus.vent_and_degas!(s.state, s.coords, cfg)
    air = core.tm .== 3
    water() = Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
    start = water()
    snapshot = Erebus.snapshot_step_state(s.state, s.coords, s.ws)
    s.state.dt = 5.0e10
    Erebus.accrete!(s.state, s.coords, cfg)
    n_full = count(core.tm[air] .< 3)
    phi = copy(core.phim)
    gas_m = zeros(length(core.tm))
    gas_m[air .& (core.tm .< 3)] .= 0.01
    core.phinewm .= Erebus.porosity_with_gas.(phi, gas_m)
    # The melt reports the gas of all markers, also of those that turn to air again
    gas = Erebus.gas_water_mass(core, core.XWsolidm, gas_m)
    acc.water_budget = (; acc.water_budget..., melt_gas=gas)
    s.state.dt = 2.0e10
    Erebus.reconcile_accretion_timestep!(s.state, snapshot, cfg; phi_before_melt=phi)
    @test 0 < count(core.tm[air] .< 3) < n_full
    now = Erebus.rock_water_mass(core, core.XWsolidm, core.phinewm)
    gas_kept = Erebus.gas_water_mass(core, core.XWsolidm, gas_m)
    @test 0.0 < gas_kept < gas
    @test isapprox(acc.water_budget.melt_gas, gas_kept; rtol=1.0e-9)
    Erebus.vent_and_degas!(s.state, s.coords, cfg; phi_before_melt=phi)
    @test isapprox(acc.water_budget.supplied, now - start; rtol=1.0e-9)
    @test isapprox(acc.water_budget.now, now; rtol=1.0e-12)
end

@testset "The budget error of a series counts from its first output" begin
    row(water, vented) = (; water, vented)
    @test isapprox(
        WBV.water_budget_error([row(80.0, 20.0), row(70.0, 30.0)]), [0.0, 0.0]; atol=1.0e-15
    )
    @test isapprox(
        WBV.water_budget_error([row(80.0, 20.0), row(71.0, 30.0)]),
        [0.0, 0.01];
        rtol=1.0e-12,
    )
end

@testset "The counted parts of the water budget stand apart from its remainder" begin
    # Synthetic water budget for a body of 50 km radius [kg]
    first_water, vented, added = 1.0455930633819846e17, 1.628107893537254e15, 2.354e9
    function budget(; loss=0.0, start=first_water, vented=vented, cutoff=added, to_air=0.0)
        now = start - vented - to_air + cutoff - loss
        return (; Erebus.zero_water_budget()..., start, now, vented, cutoff, to_air)
    end
    parts(; kwargs...) = Erebus.water_budget_parts(budget(; kwargs...))
    passes(; steps=1000, kwargs...) = WBV.check_water_budget(budget(; kwargs...), steps)

    @testset "a loss shows in the remainder, a counted change in the other number" begin
        @test passes()
        @test isapprox(parts().counted, added / vented; rtol=1.0e-12)
        lost = parts(; loss=1.0e-10 * first_water)
        @test isapprox(lost.remainder, -1.0e-10; rtol=1.0e-4)
        @test isapprox(lost.counted, added / vented; rtol=1.0e-12)
        @test !passes(; loss=1.0e-10 * first_water)
        @test !passes(; loss=-2.0e-12 * first_water)
        for change in ((; cutoff=700.0 * added), (; to_air=2.0e-5 * first_water))
            @test abs(parts(; change...).remainder) < 1.0e-14
            @test 1.0e-3 < parts(; change...).counted < 1.0e-2
            @test !passes(; change...)
        end
    end

    @testset "added water $a and flow to air $b do not cancel" for a in (1.0, -1.0),
        b in (1.0, -1.0)

        change = (; cutoff=6.0e-4 * a * vented, to_air=6.0e-4 * b * vented)
        @test abs(Erebus.water_budget_error(budget(; change...))) < 2.0e-5
        @test isapprox(parts(; change...).counted, 1.2e-3; rtol=1.0e-9)
        @test abs(parts(; change...).remainder) < 1.0e-14
        @test !passes(; change...)
    end

    @testset "without vented water the first water and the supply count" begin
        dry(share) = (; vented=0.0, cutoff=share * first_water)
        @test isapprox(parts(; dry(4.0e-4)...).counted, 4.0e-4; rtol=1.0e-9)
        @test passes(; dry(4.0e-4)...)
        @test !passes(; dry(2.0e-3)...)
        # The body started without water and took up all of it
        supplied = (; budget(; dry(4.0e-4)...)..., start=0.0, supplied=first_water)
        p = Erebus.water_budget_parts(supplied)
        @test isapprox([p.remainder, p.counted], [0.0, 4.0e-4]; atol=1.0e-12)
        @test WBV.check_water_budget(supplied, 1000)
        # 1 kg added to 400 kg at the start and 600 kg of supply
        both = (; start=400.0, supplied=600.0, now=1001.0, cutoff=1.0)
        p = Erebus.water_budget_parts((; Erebus.zero_water_budget()..., both...))
        @test isapprox([p.remainder, p.counted], [0.0, 1.0e-3]; atol=1.0e-15)
    end

    @testset "water in a body that never got any fails" begin
        none = (; Erebus.zero_water_budget()..., start=0.0, now=0.0)
        @test all(iszero, values(Erebus.water_budget_parts(none)))
        @test WBV.check_water_budget(none, 1)
        @test !WBV.check_water_budget((; none..., now=1.0), 1)
        @test !WBV.check_water_budget((; none..., now=1.0, cutoff=1.0), 1)
        # Before the first step there is no water to compare with
        @test all(iszero, values(Erebus.water_budget_parts(Erebus.zero_water_budget())))
    end

    @testset "Only the untouched initial budget can lack both inventories" begin
        initial = Erebus.zero_water_budget()
        @test WBV.check_water_budget(initial, 1)
        for field in (:supplied, :vented, :to_air, :cutoff, :new, :melt_gas)
            partial = merge(initial, NamedTuple{(field,)}((500.0,)))
            @test !all(iszero, values(Erebus.water_budget_parts(partial)))
            @test !WBV.check_water_budget(partial, 1)
        end
        for field in keys(initial), value in (NaN, Inf, -Inf)
            change = NamedTuple{(field,)}((value,))
            @test !WBV.check_water_budget(merge(budget(), change), 1)
            damaged = merge(initial, change)
            if !isequal(damaged, initial)
                @test !WBV.check_water_budget(damaged, 1)
            end
        end
    end

    @testset "a broken budget fails: $name" for (name, change) in (
        ("no water now", (; now=NaN)),
        ("no start", (; start=NaN)),
        ("no vented water", (; vented=NaN)),
        ("endless flow to air", (; to_air=Inf)),
        (
            "negative vented water",
            (; now=first_water + vented, vented=(-vented), cutoff=0.0),
        ),
        ("negative inventory", (; start=1.0, now=-1.0, vented=2.0, cutoff=0.0)),
        ("negative start", (; start=-1.0, now=1.0, vented=0.0, cutoff=2.0)),
        ("negative supply", (; supplied=-1.0e16, now=budget().now - 1.0e16)),
    )
        @test WBV.check_water_budget(budget(), 1000)
        @test !WBV.check_water_budget((; budget()..., change...), 1000)
    end

    @testset "a run may come close to a limit but not pass it" begin
        @test passes(; loss=0.99e-12 * first_water)
        @test !passes(; loss=1.01e-12 * first_water)
        @test passes(; loss=0.99e-10 * first_water, steps=1_000_000)
        @test !passes(; loss=1.01e-10 * first_water, steps=1_000_000)
        @test passes(; cutoff=0.99e-3 * vented)
        @test !passes(; cutoff=1.01e-3 * vented)
    end

    @testset "the limit of the remainder grows with the number of steps" begin
        loss = 1.0e-10 * first_water
        @test !passes(; loss, steps=1000)
        @test !passes(; loss, steps=100_000)
        @test !passes(; loss=1.5e-12 * first_water, steps=10_000)
        @test passes(; loss=1.5e-12 * first_water, steps=20_000)
        # Impose a loss proportional to the number of steps.
        @test passes(; loss=6.65e-17 * 1.0e6 * first_water, steps=1_000_000)
        @test !passes(; loss=6.65e-17 * 1.0e6 * first_water, steps=100_000)
        @test_throws ArgumentError passes(; steps=0)
    end
end

@testset "A step without a pressure solve keeps the solved vent rate" begin
    s = wb_state(; WB_VENT..., k_rock=1.0e-13)
    state, coords, ws, cfg = s.state, s.coords, s.ws, s.cfg
    g = state.grids
    state.timestep, state.dt = 3, 1.0e8
    Erebus.prepare_step_ambient!(state, coords, cfg, ws)
    Erebus.interpolate_markers_to_grid!(
        state, coords, cfg; p2m_workspace=ws.p2m, interp_arrays=ws.interp_arrays
    )
    Erebus.solve_gravity!(state, coords, cfg; F_grav=ws.F_grav, RP=ws.RP, SP=ws.SP)
    Erebus.update_step_start_pressures!(state)
    solve(skip) = Erebus.solve_stokes_darcy!(
        state, coords, cfg, ws; titer=1, dt_step_initial=state.dt, skip_lse_solve=skip
    )
    # The vents open with the pressures of the first solve
    solve(false)
    @test solve(false).plastic_converged
    S, pf = copy(g.S_vent_grid), copy(g.pf)
    @test 1.0e-9 < maximum(S) * state.dt < 1.0
    # With this outside pressure a rate that is computed again would be smaller
    state.accumulators.P_amb = 1.0e4
    @test solve(true).did_skip_lse
    @test isapprox(g.S_vent_grid, S; rtol=1.0e-14)
    @test isapprox(g.pf, pf; rtol=1.0e-14)
    # Vents that froze through cannot keep their rate
    core = state.markers.core
    rock, T0 = core.tm .< 3, copy(core.tkm)
    core.tkm[rock] .= 260.0
    @test !solve(true).did_skip_lse
    @test iszero(g.S_vent_grid)
    core.tkm .= T0
    @test !solve(true).did_skip_lse
    @test solve(true).did_skip_lse
    S = copy(g.S_vent_grid)
    # A vent that would take more than the free water and the inflow needs a new solve
    vents = ws.hydromech.vents
    holds() = Erebus._solved_vent_rate_holds(state, coords, cfg, ws.hydromech)
    k = argmax(S)
    divq = Erebus._darcy_divergence(
        g.qxD,
        g.qyD,
        k[1],
        k[2],
        coords,
        cfg.geometry.spherical_flow,
        cfg.geometry.xcenter,
        cfg.geometry.ycenter,
    )
    for (share, stays) in ((0.5, false), (2.0, true))
        vents.pores[k] = (share * S[k] + divq) * state.dt
        @test holds() == stays
    end
    # The rate of a limited vent follows its free water, which changes in each step
    vents.state[k] = Erebus.VENT_LIMITED
    @test !holds()
end

@testset "The largest budget error of a telemetry file" begin
    mktempdir() do dir
        write_rows(rows) = open(joinpath(dir, "telemetry.csv"), "w") do io
            println(io, "timestep,dt_yr,water_budget_error")
            return foreach(((n, e),) -> println(io, "$n,1.0,$e"), rows)
        end
        write_rows([(1, 1.0e-4), (2, -3.0e-3), (3, 2.0e-3)])
        @test isapprox(WBV.telemetry_budget_error(dir, 3), 3.0e-3; rtol=1.0e-12)
        for rows in (
            [(2, 0.0), (3, 0.0)],
            [(1, 0.0), (3, 0.0)],
            [(1, 0.0), (2, 0.0)],
            [(1, 0.0), (2, 0.0), (2, 0.0), (3, 0.0)],
            [],
        )
            write_rows(rows)
            @test_throws ArgumentError WBV.telemetry_budget_error(dir, 3)
        end
    end
end

@testset "The last saved step can have more digits" begin
    # 1 rock marker and 1 air marker with the fields that the reader needs
    output(step) = Dict{String,Any}(
        "timestep" => step,
        "timesum" => 1.0e10 * step,
        "tm" => [1, 3],
        "XWsolidm" => [0.3, 0.0],
        "phim" => [0.15, 0.0],
        "tkm" => [300.0, 170.0],
        "w3d_m" => [1.0e3, 1.0e4],
        "dxm" => 10.0,
        "dym" => 10.0,
        "M_vent_total" => 0.0,
    )
    mktempdir() do dir
        for step in (100000, 99999)
            JLD2.save(joinpath(dir, "output_$step.jld2"), output(step))
        end
        rows = WBV.water_budget_of_outputs(dir)
        @test first(rows).step == 99999
        @test last(rows).step == 100000
    end
end

@testset "Restart from a file without rock amounts" begin
    file = joinpath(@__DIR__, "data", "restart_without_rock_amounts.jld2")
    cfg = WBV.small_body_config(;
        Nx=5, k_rock=1.0e-13, venting=true, X0=0.3, phi0=0.15, dt_yr=3000.0, n_steps=5
    )
    # Match the conductivity in the file even though its rock holds no metal.
    sections = (; (n => getfield(cfg, n) for n in fieldnames(SimulationConfig))...)
    cfg = SimulationConfig(; sections..., coreformation=CoreFormationConfig(; k_metal=40.0))
    data = JLD2.load(file)
    @test !haskey(data, "n_rock_m") && data["timestep"] == 3
    # Only the surface condition and the nitrogen law and its coefficients differ.
    saved = Erebus._upgrade_reconstructed_config(data["cfg"])
    @test Erebus.compare_restart_configs(saved, cfg) == [
        "magma_degassing.nitrogen_law",
        "thermodynamics.surface_temperature",
        "volatiles.nitrogen_henry_coeff",
        "volatiles.nitrogen_nitride_capacity",
    ]
    @test_throws Erebus.CheckpointError with_logger(NullLogger()) do
        return Erebus.load_simulation_state(file; current_cfg=cfg)
    end
    mktempdir() do dir
        # The outputs of such a run can still be read; they hold no water budget
        cp(file, joinpath(dir, "output_00003.jld2"))
        old = only(WBV.water_budget_of_outputs(dir))
        @test old.step == 3 && old.budget === nothing
        @test isfinite(old.water) && 0.2 < old.X_mean < 1.0
    end
    mktempdir() do dir
        with_logger(NullLogger()) do
            state, coords, _ = Erebus.load_simulation_state(
                file; current_cfg=cfg, force_restart_config=true
            )
            core = state.markers.core
            rock = core.tm .< 3
            volume = data["dxm"] * data["dym"] .* data["w3d_m"]
            n_rock = (1.0 .- data["phim"]) ./ WBV.solid_volume.(data["XWsolidm"]) .* volume
            @test isapprox(core.n_rock_m[rock], n_rock[rock]; rtol=1.0e-12)
            @test all(iszero, core.n_rock_m[.!rock])
            redirect_stderr(devnull) do
                return simulation_loop(
                    cfg; output_path=dir, restart_from=file, force_restart_config=true
                )
            end
        end
        rows = WBV.water_budget_of_outputs(dir)
        @test [r.step for r in rows] == [4, 5]
        # The water of both steps together, with the water that the file holds as the start
        wb = JLD2.load(joinpath(dir, "output_00005.jld2"), "accumulators").water_budget
        @test isapprox(rows[end].water, wb.now; rtol=1.0e-12)
        @test isapprox(wb.now + wb.vented, wb.start; rtol=1.0e-10)
        @test abs(Erebus.water_budget_parts(wb).remainder) < 1.0e-12
        @test 1.0e-3 < rows[end].X_mean - rows[1].X_mean < 1.0
    end
end

@testset "A saved state holds each term of the water budget" begin
    s = wb_state(; X0=0.3)
    names = keys(Erebus.zero_water_budget())
    budget = NamedTuple{names}(ntuple(k -> 10.0 + k, length(names)))
    s.state.accumulators.water_budget = budget
    s.state.markers.core.n_rock_m .*= 0.75
    mktempdir() do dir
        file = joinpath(dir, "output_00000.jld2")
        Erebus.save_state(file, s.state, s.coords, s.cfg)
        state, _ = Erebus.load_simulation_state(file; current_cfg=s.cfg)
        saved = state.accumulators.water_budget
        @test keys(saved) == names && length(names) == 8
        @test isapprox(collect(values(saved)), collect(values(budget)); rtol=1.0e-15)
        n = state.markers.core.n_rock_m
        @test isapprox(n, s.state.markers.core.n_rock_m; rtol=1.0e-15)
    end
end

@testset "A restart goes on with the vented water" begin
    cfg = WBV.small_body_config(; WB_VENT..., k_rock=1.0e-13)
    mktempdir() do dir
        run_to(name; kwargs...) = with_logger(NullLogger()) do
            redirect_stderr(devnull) do
                return simulation_loop(cfg; output_path=mkpath(joinpath(dir, name)), kwargs...)
            end
        end
        run_to("full")
        run_to("rest"; restart_from=joinpath(dir, "full", "output_00003.jld2"))
        full = WBV.water_budget_of_outputs(joinpath(dir, "full"))
        rest = WBV.water_budget_of_outputs(joinpath(dir, "rest"))
        @test [r.step for r in rest] == [4, 5]
        at_3 = full[findfirst(r -> r.step == 3, full)]
        @test 0.0 < at_3.vented < full[end].vented
        @test isapprox(rest[end].vented, full[end].vented; rtol=1.0e-9)
        # The error of the later outputs does not hold the water that vented before them
        @test maximum(abs, WBV.water_budget_error(rest)) < 1.0e-10
        # The budget counts from the start of the first run
        wb =
            JLD2.load(joinpath(dir, "rest", "output_00005.jld2"), "accumulators").water_budget
        @test isapprox(wb.start, full[1].water; rtol=1.0e-12)
        @test isapprox(wb.vented, full[end].vented; rtol=1.0e-9)
        @test WBV.check_water_budget(wb, rest[end].step)
        @test isapprox(wb.now + wb.vented, wb.start; rtol=1.0e-10)
    end
end
