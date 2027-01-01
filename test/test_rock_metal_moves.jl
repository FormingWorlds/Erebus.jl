using Test
using Erebus

isdefined(@__MODULE__, :RockWithMetalValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_with_metal.jl"))

isdefined(@__MODULE__, :RMV) || const RMV = RockWithMetalValidation

"""
Give the rock markers porosities from 0.01 to 0.3 and hydrated fractions of 0 or 0.5, take the
metal out of every third one, and give each marker its amounts again.
"""
function rm_mix_markers!(s)
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    rock = findall(<(3), core.tm)
    metal.Xfe_bulk[rock[1:3:end]] .= 0.0
    core.phim[rock] .= 0.01 .+ 0.29 .* mod.(7 .* rock, 11) ./ 10
    core.phinewm .= core.phim
    core.XWsolidm[rock] .= 0.5 .* isodd.(rock)
    core.XWsolidm0 .= core.XWsolidm
    core.n_rock_m[rock] .= 0.0
    geo = s.cfg.geometry
    Erebus.fill_rock_amounts!(
        core,
        s.coords;
        spherical_flow=geo.spherical_flow,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        Xfe_bulk=metal.Xfe_bulk,
    )
    return nothing
end

@testset "Metal that leaves is replaced by silicate, $name" for (
    name, spherical, reaction
) in (
    ("sphere", true, false), ("sphere with a reaction", true, true), ("disk", false, true)
)
    cfg = RMV.metal_body_config(;
        flow=true, spherical=spherical, reaction=reaction, X0=0.3, phi0=0.2, T0=1300.0
    )
    s = RMV.body_state(cfg)
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    rm_mix_markers!(s)
    a = RMV.amounts(s)
    dry = core.n_rock_m .* RMV.V_DRY .+ core.v_metal_m
    v0, X0 = copy(core.v_metal_m), copy(core.XWsolidm)
    # The heat of the reaction shortens the steps
    for _ in 1:(reaction ? 5 : 2)
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    b = RMV.amounts(s)
    # A fair test needs metal that moves and markers that had none
    @test sum(abs, core.v_metal_m .- v0) > 0.2 * sum(v0)
    @test any(core.v_metal_m[iszero.(v0) .& (core.tm .< 3)] .> 0.1 .* maximum(v0))
    @test isapprox(b.metal, a.metal; rtol=1.0e-10)
    @test isapprox(sum(core.v_metal_m), sum(v0); rtol=1.0e-10)
    @test isapprox(b.silicate, a.silicate; rtol=1.0e-10)
    water(p) = p.bound + p.pores / RMV.V_WATER
    @test isapprox(water(b), water(a); rtol=1.0e-10)
    reaction || @test isapprox(b.bound, a.bound; rtol=1.0e-10)
    # Each marker keeps the volume of its dry solid
    @test isapprox(core.n_rock_m .* RMV.V_DRY .+ core.v_metal_m, dry; rtol=1.0e-12)
    rock = core.tm .< 3
    share = core.v_metal_m[rock] ./ dry[rock]
    @test isapprox(share, metal.Xfe_bulk[rock]; atol=1.0e-12)
    @test all(X -> 0.0 <= X <= maximum(X0) + 1.0e-12, core.XWsolidm[rock])
end

@testset "Water that the largest porosity cuts off counts where metal moves, limit $phimax" for phimax in
                                                                                                (
    0.21, 0.9999
)
    cfg = RMV.metal_body_config(; flow=true, reaction=true, X0=0.5, phi0=0.2, T0=1300.0)
    limits = RMV.with_fields(cfg.poroelasticity; phimax)
    s = RMV.body_state(RMV.with_fields(cfg; poroelasticity=limits))
    core, acc = s.state.markers.core, s.state.accumulators
    water() = Erebus.rock_water_mass(core, core.XWsolidm, core.phim)
    W0, v0, X0 = water(), copy(core.v_metal_m), sum(core.n_rock_m .* core.XWsolidm)
    for _ in 1:3
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    @test sum(abs, core.v_metal_m .- v0) > 0.05 * sum(v0)
    @test sum(core.n_rock_m .* core.XWsolidm) < 0.95 * X0
    cut = acc.water_budget.cutoff
    phimax < 0.5 ? (@test cut < -0.01 * W0) : (@test isapprox(cut, 0.0; atol=1.0e-9 * W0))
    # No vent is open, so the body loses only the water that the limit cuts off
    @test isapprox(water() - W0, cut; atol=1.0e-10 * W0)
    @test isapprox(acc.water_budget.now, water(); rtol=1.0e-10)
end

@testset "Metal leaves the budget of dry pores empty, $name" for (name, spherical_flow) in (
    ("spherical flow", true), ("planar flow", false)
)
    small = (; x=0.33, reaction=false, phi0=1.0e-4, T0=300.0)
    cfg = RMV.metal_body_config(; flow=true, small...)
    geometry = RMV.with_fields(cfg.geometry; spherical_flow)
    dry = RMV.with_fields(cfg.porosity; model=:henke2012, phi_init=0.3)
    X0 = Erebus.SVector(0.0, 0.0, NaN)
    materials = RMV.with_fields(cfg.materials; XWsolidm_init=X0)
    s = RMV.body_state(RMV.with_fields(cfg; porosity=dry, materials, geometry))
    core, acc = s.state.markers.core, s.state.accumulators
    core.tkm[core.tm .< 3] .= 1300.0
    v0 = copy(core.v_metal_m)
    for _ in 1:2
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    @test sum(abs, core.v_metal_m .- v0) > 0.05 * sum(v0)
    @test isequal(acc.water_budget, Erebus.zero_water_budget())
end

@testset "The falling metal sets its potential energy free as heat" begin
    coarse, fine = RMV.falling_metal(; Nx=65), RMV.falling_metal(; Nx=129)
    for f in (coarse, fine)
        # More than half of the metal moves
        @test isapprox(f.moved, 0.55; atol=0.05)
        @test isapprox(f.after[end], f.before[end]; rtol=1.0e-10)
    end
    @test isapprox(fine.heat, fine.fall; rtol=0.01)
    @test abs(fine.heat / fine.fall - 1.0) < 0.7 * abs(coarse.heat / coarse.fall - 1.0)
    # The heat is the same when each marker brings the depth of its rock
    counted = RMV.falling_metal(; Nx=65, count_rock=true)
    @test isapprox(counted.moved, coarse.moved; rtol=1.0e-12)
    @test isapprox(counted.heat, coarse.heat; rtol=0.01)
    # The heat stays equal to the energy of the fall in cells that rock fills by half
    for count_rock in (false, true)
        thin = RMV.falling_metal(; Nx=65, half_markers=true, count_rock)
        @test isapprox(thin.before[end], coarse.before[end] / 2.0; rtol=1.0e-3)
        @test isapprox(thin.moved, coarse.moved; atol=0.05)
        @test isapprox(thin.heat, thin.fall; rtol=0.02)
    end
end

@testset "Rock with pores fills the place of its marker" begin
    s = RMV.body_state(RMV.metal_body_config(; flow=true, X0=0.4, phi0=0.2))
    core, coords = s.state.markers.core, s.coords
    rock = core.tm .< 3
    core.phinewm .= core.phim
    depth = Erebus.rock_depths(core, coords; spherical_metric=true, spherical_flow=true)
    # The width of a ring at the radius of the marker is its depth
    @test isapprox(depth[rock], core.w3d_m[rock]; rtol=1.0e-10)
    @test all(iszero, depth[.!rock])
    # The same solid with half of its volume in pores fills 1.6 times the place
    core.phinewm[rock] .= 0.5
    wide = Erebus.rock_depths(core, coords; spherical_metric=true, spherical_flow=true)
    @test isapprox(wide[rock], 1.6 .* depth[rock]; rtol=1.0e-10)
end

@testset "Silicate with the same water everywhere keeps it while metal moves" begin
    s = RMV.body_state(
        RMV.metal_body_config(; flow=true, reaction=false, X0=0.5, phi0=0.2, T0=1300.0)
    )
    core = s.state.markers.core
    rm_mix_markers!(s)
    rock = core.tm .< 3
    core.XWsolidm[rock] .= 0.5
    core.XWsolidm0 .= core.XWsolidm
    v0 = copy(core.v_metal_m)
    n0 = copy(core.n_rock_m)
    for _ in 1:2
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    # Metal and silicate change places, and the silicate brings the same share of water
    @test sum(abs, core.v_metal_m .- v0) > 0.2 * sum(v0)
    @test maximum(abs, core.n_rock_m .- n0) > 0.1 * maximum(n0)
    holds = rock .& (core.n_rock_m .> 1.0e-9 * maximum(n0))
    @test isapprox(core.XWsolidm[holds], fill(0.5, count(holds)); atol=1.0e-9)
end

@testset "Rising silicate wets dry rock, sphere $sphere" for sphere in (true, false)
    s = RMV.body_state(
        RMV.metal_body_config(;
            flow=true, reaction=false, spherical=sphere, X0=0.6, phi0=0.2, T0=1300.0
        ),
    )
    core, geo = s.state.markers.core, s.cfg.geometry
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    outer = (core.tm .< 3) .& (r .> 0.7 * geo.rplanet)
    core.XWsolidm[outer] .= 0.0
    core.XWsolidm0 .= core.XWsolidm
    n0 = copy(core.n_rock_m)
    RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    # Metal sinks, and wet silicate from below takes its place in the dry outer rock
    gain = sum((core.n_rock_m .- n0)[outer])
    @test gain > 0.1 * sum(n0[outer])
    water = sum((core.n_rock_m .* core.XWsolidm)[outer])
    @test isapprox(water, 0.6 * gain; rtol=1.0e-3)
end

@testset "Metal in a ring moves with planar water flow" begin
    cfg = RMV.metal_body_config(;
        flow=true, reaction=true, X0=0.3, phi0=0.2, T0=1300.0, spherical=true
    )
    cfg = RMV.with_fields(cfg; geometry=RMV.with_fields(cfg.geometry; spherical_flow=false))
    s = RMV.body_state(cfg)
    core = s.state.markers.core
    ring(v) = sum(v .* core.w3d_m .* (core.tm .< 3))
    metal0, silicate0 = ring(core.v_metal_m), ring(core.n_rock_m)
    v0 = copy(core.v_metal_m)
    for _ in 1:2
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    @test ring(abs.(core.v_metal_m .- v0)) > 0.2 * metal0
    @test isapprox(ring(core.v_metal_m), metal0; rtol=1.0e-10)
    @test isapprox(ring(core.n_rock_m), silicate0; rtol=1.0e-10)
end

@testset "Metal that forms in place keeps the dry volume and the water of a marker" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.6, phi0=0.2))
    core, metal = s.state.markers.core, s.state.markers.groups.metal
    before = RMV.amounts(s)
    dry = core.n_rock_m .* RMV.V_DRY .+ core.v_metal_m
    rock = findall(<(3), core.tm)
    few, many = rock[1:2:end], rock[2:2:end]
    # At a share of 0.7 the silicate that stays cannot bind all of the water
    metal.Xfe_bulk[few] .= 0.25
    metal.Xfe_bulk[many] .= 0.7
    Erebus.trade_silicate_for_metal!(core, metal.Xfe_bulk)
    after = RMV.amounts(s)
    @test isapprox(core.n_rock_m .* RMV.V_DRY .+ core.v_metal_m, dry; rtol=1.0e-13)
    @test isapprox(core.v_metal_m[rock], metal.Xfe_bulk[rock] .* dry[rock]; rtol=1.0e-12)
    @test all(isapprox.(core.XWsolidm[few], 0.6 * 0.8 / 0.75; rtol=1.0e-12))
    @test all(isapprox.(core.XWsolidm[many], 1.0; rtol=1.0e-12))
    @test isapprox(
        after.bound + after.pores / RMV.V_WATER,
        before.bound + before.pores / RMV.V_WATER;
        rtol=1.0e-12,
    )
    @test after.pores > before.pores
    # Without a change no array changes
    copies = map(fn -> copy(getfield(core, fn)), fieldnames(typeof(core)))
    Erebus.trade_silicate_for_metal!(core, metal.Xfe_bulk)
    @test all(
        map((fn, c) -> isequal(getfield(core, fn), c), fieldnames(typeof(core)), copies)
    )
    @test_throws DomainError Erebus.trade_silicate_for_metal!(
        core, fill(1.5, length(core.tm))
    )
end

@testset "A file from before the metal volume" begin
    mktempdir() do dir
        for x in (0.0, 0.2)
            s = RMV.body_state(RMV.metal_body_config(; x=x, X0=0.3, phi0=0.2))
            path = Erebus.save_state(joinpath(dir, "new_$x.jld2"), s.state, s.coords, s.cfg)
            state, _, _ = Erebus.load_simulation_state(path; current_cfg=s.cfg)
            core = s.state.markers.core
            @test isapprox(state.markers.core.v_metal_m, core.v_metal_m; rtol=1.0e-15)
            data = Erebus.JLD2.load(path)
            @test data["schema_version"] == 3
            data["schema_version"] = 2
            delete!(data, "v_metal_m")
            old = joinpath(dir, "old_$x.jld2")
            Erebus.JLD2.jldopen(old, "w") do f
                foreach(k -> f[k] = data[k], keys(data))
            end
            load_old() = Erebus.load_simulation_state(old; current_cfg=s.cfg)
            if iszero(x)
                state, _, _ = load_old()
                @test all(iszero, state.markers.core.v_metal_m)
                @test isapprox(state.markers.core.n_rock_m, core.n_rock_m; rtol=1.0e-15)
            else
                @test_throws Erebus.CheckpointError load_old()
                message = try
                    load_old()
                catch err
                    sprint(showerror, err)
                end
                @test occursin("metal", message) && occursin("version", message)
            end
        end
    end
end

@testset "Rock with metal melts the ice of all its pores, metal share $x" for x in
                                                                              (0.2, 1.0)
    s = RMV.body_state(RMV.metal_body_config(; X0=0.0, phi0=0.2, T0=260.0))
    (; state, coords, cfg) = s
    core, metal = state.markers.core, state.markers.groups.metal
    rock = findall(<(3), core.tm)
    metal.Xfe_bulk[rock] .= x
    core.phim[rock] .= 0.05 .+ 0.3 .* (rock ./ length(core.tm))
    core.phinewm .= core.phim
    core.n_rock_m .= 0.0
    geo = cfg.geometry
    Erebus.fill_rock_amounts!(
        core,
        coords;
        spherical_flow=true,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        Xfe_bulk=metal.Xfe_bulk,
    )
    volume(m) = Erebus.marker_area(coords) * core.w3d_m[m]
    function pore_share(m)
        solid = core.n_rock_m[m] * RMV.V_DRY + core.v_metal_m[m]
        return solid * core.phim[m] / (1.0 - core.phim[m]) / volume(m)
    end
    ice = Erebus.pore_ice_melting(state.markers, cfg)
    T_cold, T_warm = ice.range.tmfluidphase - 5.0, ice.range.tmfluidphase + 5.0
    state.grids.tk2 .= [
        isodd(i + j) ? T_cold : T_warm for i in 1:(coords.Ny1), j in 1:(coords.Nx1)
    ]
    C = 3.0e6
    core.rhocptotalm .= C
    core.tkm .= Erebus._first_ice_temperatures(state, coords, cfg)
    melted(T) = Erebus.compute_ice_liquid_fraction(T; ice.range...)
    off = maximum(rock) do m
        i, j, w = Erebus.p_node_weights(core, m, coords)
        nodes = (state.grids.tk2[i, j], state.grids.tk2[i + 1, j])
        nodes = (nodes..., state.grids.tk2[i, j + 1], state.grids.tk2[i + 1, j + 1])
        f = sum(w .* melted.(nodes))
        # The melted ice of the nodes costs heat for each kilogram in the pores of the marker
        heat = ice.heat * pore_share(m) * (f - melted(core.tkm[m]))
        return abs(C * (core.tkm[m] - sum(w .* nodes)) - heat) / ice.heat
    end
    @test off < 1.0e-10
    pores = zeros(coords.Ny1, coords.Nx1)
    Erebus._compute_rock_pore_fraction!(pores, similar(pores), state, coords, nothing)
    i, j = coords.Ny1 ÷ 2, coords.Nx1 ÷ 2
    top = bottom = 0.0
    for m in rock
        im, jm, w = Erebus.p_node_weights(core, m, coords)
        k = findfirst(==((i, j)), ((im, jm), (im + 1, jm), (im, jm + 1), (im + 1, jm + 1)))
        k === nothing && continue
        top += w[k] * pore_share(m)
        bottom += w[k]
    end
    @test isapprox(pores[i, j], top / bottom; rtol=1.0e-9)
end

@testset "Metal that moves keeps the heat of the step, pores $pores, reaction $reaction" for (
    pores, reaction
) in (
    (:constant, true), (:temperature, true), (:temperature, false)
)
    # Molten metal moves below 4 km, next to rock with ice
    cfg = RMV.metal_body_config(; flow=true, X0=0.5, phi0=0.2, T0=260.0, reaction)
    thermal = RMV.with_fields(cfg.thermodynamics; pore_properties=pores)
    # Without the relaxation no heat goes from the rock to the air
    solver = RMV.with_fields(cfg.solver; dsubgridt=0.0)
    s = RMV.body_state(RMV.with_fields(cfg; thermodynamics=thermal, solver))
    (; state, coords, ws) = s
    core, g, geo = state.markers.core, state.grids, s.cfg.geometry
    rock = findall(<(3), core.tm)
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    core.tkm[rock] .= clamp.(1400.0 .- 2.0 .* (r[rock] .- 4.0e3), 260.0, 1400.0)
    ice = Erebus.pore_heat_storage(state.markers, s.cfg)
    filling = Erebus.pore_filling(s.cfg)
    melted(T) = Erebus.compute_ice_liquid_fraction(T; ice.range...)
    c_pores(T) = filling === nothing ? 0.0 : filling(T)
    # Heat that 1 m^3 of pores takes beside the one in the heat capacity at T1
    function of_pores(T1, T2)
        return ice.heat * (melted(T2) - melted(T1)) +
               Erebus.excess_pore_heat(filling, T1, T2)
    end
    T0 = copy(core.tkm)
    RMV.body_step!(s, 100.0 * RMV.YEAR_S)
    if !reaction
        # The first step gives each marker the heat of its nodes
        off = maximum(rock) do m
            i, j, w = Erebus.p_node_weights(core, m, coords)
            heat(T) = core.rhocptotalm[m] * (T - T0[m]) + 0.2 * of_pores(T0[m], T)
            return abs(heat(core.tkm[m]) - sum(w .* heat.(Erebus.grid_vector(i, j, g.tk2))))
        end
        @test off < 1.0e-9 * ice.heat
    end
    phi, T0 = copy(core.phim), copy(core.tkm)
    RMV.body_step!(s, 100.0 * RMV.YEAR_S)
    frozen = filter(m -> T0[m] < ice.range.tmfluidphase, rock)
    # The metal changes the porosity of rock with ice, where the heat of fusion counts
    moves(m) = !isapprox(core.phim[m], phi[m]; atol=1.0e-4)
    @test all(moves, frozen) == reaction
    given = of_pores.(g.tk1, g.tk2)
    gained = shared = exchanged = 0.0
    pores_p, markers_p = zero(g.tk1), zero(g.tk1)
    for m in eachindex(core.tm)
        i, j, w = Erebus.p_node_weights(core, m, coords)
        Erebus.interpolate_add_to_grid!(i, j, w, 1.0, markers_p)
        core.tm[m] < 3 || continue
        Erebus.interpolate_add_to_grid!(i, j, w, phi[m], pores_p)
        nodes(v) = Erebus.grid_vector(i, j, v)
        C = core.rhocptotalm[m] .+ phi[m] .* (c_pores.(nodes(g.tk1)) .- c_pores(T0[m]))
        heat = core.rhocptotalm[m] * (core.tkm[m] - T0[m])
        heat += phi[m] * of_pores(T0[m], core.tkm[m])
        gained += core.w3d_m[m] * heat
        shared += core.w3d_m[m] * sum(w .* (C .* nodes(g.DT0) .+ phi[m] .* nodes(given)))
        exchanged += core.w3d_m[m] * abs(heat)
    end
    @test isapprox(gained, shared; atol=1.0e-10 * exchanged)
    # The solve counts the heat of fusion of the same pores
    inside = CartesianIndices((2:(coords.Ny1 - 1), 2:(coords.Nx1 - 1)))
    @test maximum(abs, (ws.thermal.phi_rock_p .- pores_p ./ markers_p)[inside]) < 1.0e-12
end

@testset "The heat of a step counts with the rock from before the metal moved" begin
    cfg = RMV.metal_body_config(; flow=true, X0=0.5, phi0=0.2, T0=260.0)
    thermal = RMV.with_fields(cfg.thermodynamics; pore_properties=:temperature)
    s = RMV.body_state(RMV.with_fields(cfg; thermodynamics=thermal))
    (; state, coords, ws) = s
    @test isapprox(s.cfg.solver.dsubgridt, 1.0; rtol=1.0e-12)
    rock = findall(<(3), state.markers.core.tm)
    state.markers.core.tkm[rock] .= range(260.0, 290.0, length(rock))
    foreach(_ -> RMV.body_step!(s, 100.0 * RMV.YEAR_S), 1:2)
    # The same step again, with a porosity that only the metal changed
    function temperatures(moved)
        other, before = deepcopy(state), ws.rock_before
        # In this time the markers relax to the temperatures of their nodes
        other.dt = 1.0e6 * RMV.YEAR_S
        core = other.markers.core
        copyto!(resize!(before.phim, length(core.phim)), core.phim)
        moved && (core.phim[rock] .*= 0.5)
        before.taken = moved
        Erebus.diffuse_and_update_markers!(other, coords, s.cfg, ws)
        return core.tkm
    end
    T = temperatures(false)
    @test 1.0e-3 < maximum(abs, T[rock] .- state.markers.core.tkm[rock]) < 100.0
    @test isapprox(temperatures(true), T; rtol=1.0e-12)
end

@testset "The record of new bound water stays complete where metal moves" begin
    # Molten metal and dry rock below 4 km, rock that binds water above
    cfg = RMV.metal_body_config(; flow=true, X0=0.0, phi0=0.2, T0=400.0)
    output = RMV.with_fields(cfg.output; track_hydration_temperature=true)
    s = RMV.body_state(RMV.with_fields(cfg; output))
    core, geo = s.state.markers.core, s.cfg.geometry
    history = s.state.markers.groups.hydration_history
    rock = findall(<(3), core.tm)
    r = hypot.(core.xm .- geo.xcenter, core.ym .- geo.ycenter)
    core.tkm[rock[r[rock] .< 4.0e3]] .= 1300.0
    formed = 0.0
    RMV.body_step!(s, 1.0e9)
    start = RMV.amounts(s)
    for _ in 1:2
        silicate, before = copy(core.n_rock_m), copy(history.X_formed_m)
        RMV.body_step!(s, 1.0e9)
        formed += sum(silicate .* (history.X_formed_m .- before))
    end
    # Moving silicate keeps the sum of the bound water, so the reaction alone changes it. The
    # little water that moves below 4 km leaves the rock there and does not count as formed.
    bound = RMV.amounts(s).bound - start.bound
    @test isapprox(formed, bound; rtol=1.0e-4)
    x = extrema(s.state.markers.groups.metal.Xfe_bulk[rock])
    @test !isapprox(x[1], x[2]; atol=0.2)
end

@testset "Volatiles and core count the silicate and the metal of the markers" begin
    s = RMV.body_state(RMV.metal_body_config(; X0=0.0, phi0=0.2, T0=1300.0))
    (; state, coords, cfg) = s
    rm_mix_markers!(s)
    core, metal = state.markers.core, state.markers.groups.metal
    geo, marknum = cfg.geometry, length(core.tm)
    rock = findall(<(3), core.tm)
    share = Erebus.dry_solid_shares(state.markers, coords; spherical_flow=true)
    volume = Erebus.marker_area(coords) .* core.w3d_m
    dry = core.n_rock_m .* RMV.V_DRY .+ core.v_metal_m
    off_centre = filter(m -> core.w3d_m[m] > 0.0, rock)
    @test isapprox(share[off_centre], (dry ./ volume)[off_centre]; rtol=1.0e-12)
    @test all(iszero, share[core.tm .>= 3])

    ppm = [core.tm[m] < 3 ? 100.0 * (1 + mod(m, 5)) : 0.0 for m in 1:marknum]
    budget = Erebus.compute_core_volatile_budgets(
        core.xm,
        core.ym,
        core.tm,
        metal.Xfe_bulk,
        ppm,
        ppm,
        ppm,
        ppm,
        marknum;
        coords=coords,
        w3d_m=core.w3d_m,
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        rplanet=2.0 * geo.rplanet,
        rho_metal=5700.0,
        solid_share_m=share,
    )
    @test isapprox(budget.M_total_metal, 5700.0 * sum(core.v_metal_m); rtol=1.0e-12)
    @test isapprox(budget.M_total_S_met, 5.7e-3 * sum(core.v_metal_m .* ppm); rtol=1.0e-12)

    melt(value) = [core.tm[m] < 3 ? value : 0.0 for m in 1:marknum]
    XH2O, XC, XN, XS = melt(2.0), 20.0 .* ppm, melt(100.0), melt(500.0)
    before = copy(XC)
    degassed = Erebus.degas_magma_ocean_markers!(
        core.xm,
        core.ym,
        core.tm,
        core.tkm,
        melt(1.0),
        melt(1.0),
        XH2O,
        XC,
        XN,
        XS,
        marknum,
        1.0e10,
        1.0e3,
        geo.rplanet,
        Erebus.MagmaOceanDegassingConfig(; active=true);
        xcenter=geo.xcenter,
        ycenter=geo.ycenter,
        w3d_m=core.w3d_m,
        rho_solid=3300.0,
        marker_volume=Erebus.marker_area(coords),
        Xfe_bulk=metal.Xfe_bulk,
        solid_share_m=share,
    )
    silicate = 3300.0 .* core.n_rock_m .* RMV.V_DRY
    carbon = sum(silicate .* (before .- XC)) * 1.0e-6
    @test carbon > 0.1 * sum(silicate .* before) * 1.0e-6
    @test isapprox(degassed.dM_3D[:C], carbon; rtol=1.0e-9)

    # Rock without metal counts its dry solid too
    metal.Xfe_bulk .= 0.0
    core.v_metal_m .= 0.0
    share = Erebus.dry_solid_shares(state.markers, coords; spherical_flow=true)
    silicate = core.n_rock_m .* RMV.V_DRY
    @test isapprox(share[off_centre], (silicate ./ volume)[off_centre]; rtol=1.0e-12)
end

@testset "Dissolved carbon keeps its mass while metal moves" begin
    cfg = RMV.metal_body_config(; flow=true, reaction=false, phi0=0.2, T0=1300.0)
    cfg = RMV.with_fields(cfg; volatiles=Erebus.VolatilesConfig(; active=true))
    s = RMV.body_state(cfg)
    rm_mix_markers!(s)
    core, vols = s.state.markers.core, s.state.markers.groups.volatiles
    rock = findall(<(3), core.tm)
    vols.XCm[rock] .= 100.0 .* (1 .+ mod.(rock, 5))
    carbon() = sum(core.n_rock_m .* vols.XCm)
    C0, v0 = carbon(), copy(core.v_metal_m)
    for _ in 1:2
        RMV.body_step!(s, 1000.0 * RMV.YEAR_S)
    end
    @test sum(abs, core.v_metal_m .- v0) > 0.2 * sum(v0)
    @test isapprox(carbon(), C0; rtol=1.0e-10)
end
