using Test
using Erebus
using Logging

isdefined(@__MODULE__, :IceMeltingValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_melting.jl"))

const IMV = IceMeltingValidation

@testset "Rock keeps the heat of its melting ice" begin
    @testset "The heat of a closed box closes, dt = $dt_yr yr, porosity noise $noise" for (
        dt_yr, noise
    ) in (
        (16.0e3, 0.0), (4.0e3, 0.0), (1.0e3, 0.0), (4.0e3, 0.5)
    )
        r = IMV.closed_box(; dt_yr, noise)
        @test length(r.rows) * dt_yr ≈ 64.0e3
        # The markers gain in each step what the solve gave to their nodes
        @test r.closure < 1.0e-10
        # No heat leaves a box without air, so the rock keeps all radioactive heat
        @test abs(r.surplus) < 0.01
        # No marker is far above its nodes, also with uneven pores
        @test maximum(row.above_nodes for row in r.rows) < 25.0
        # The cooling of melting or freezing rock stops at its coldest node or its own start
        @test maximum(row.below_floor for row in r.rows) < 1.0e-9
    end

    @testset "The temperature of a closed box does not depend on the time step" begin
        T = [IMV.closed_box(; dt_yr).T_mean for dt_yr in (16.0e3, 4.0e3, 1.0e3)]
        @test abs(T[2] - T[1]) < 0.05
        @test abs(T[3] - T[2]) < 0.05
    end

    @testset "A uniform box with uneven pores crosses the melting range" begin
        r = IMV.closed_box(;
            dt_yr=4.0e3, time_yr=48.0e3, noise=0.5, temperature=(x, y) -> 272.5
        )
        @test r.closure < 1.0e-10
        @test abs(r.surplus) < 0.01
        # The heat supply alone gives the temperature of the end
        supplied = sum(row.decay for row in r.rows) / length(r.box.state.markers)
        melted = IMV.ICE_HEAT * IMV.BOX_POROSITY
        T_end = 272.5 + (supplied - melted) / IMV.BOX_HEAT_CAPACITY
        @test T_end > IMV.T_MELT + IMV.T_RANGE
        @test isapprox(r.T_mean, T_end; atol=0.1)
    end

    @testset "The exact solution of the front keeps its heat" begin
        exact = IMV.front_solution()
        t = IMV.FRONT_END
        content(T) =
            IMV.BOX_HEAT_CAPACITY * T +
            IMV.ICE_HEAT * IMV.BOX_POROSITY * IMV.melted_fraction(T)
        x = -60.0e3:1.0:60.0e3
        start(y) = y < 0.0 ? IMV.FRONT_WARM : IMV.FRONT_COLD
        change = [content(exact.T(y, t)) - content(start(y)) for y in x]
        # The warm half loses the heat that the cold half and its ice take up
        @test abs(sum(change)) < 1.0e-3 * sum(abs, change)
        # The heat flux is the same on both sides of each limit of the melting range
        for s in (exact.s1, exact.s2)
            y = s * sqrt(t)
            warm_side = exact.T(y - 2.0, t) - exact.T(y - 1.0, t)
            cold_side = exact.T(y + 1.0, t) - exact.T(y + 2.0, t)
            @test isapprox(warm_side, cold_side; rtol=5.0e-3)
        end
    end

    @testset "A melting front follows the exact solution" begin
        runs = Dict(n => IMV.melting_front(; steps=n) for n in (20, 40))
        for (n, r) in runs
            @test isapprox(r.conductivity, IMV.BOX_CONDUCTIVITY; rtol=1.0e-5)
            @test isapprox(r.heat_capacity, IMV.BOX_HEAT_CAPACITY; rtol=1.0e-12)
            @test abs(r.position - r.exact) < 0.15 * 625.0
        end
        # A smaller step gives a smaller error
        @test abs(runs[40].position - runs[40].exact) <
            abs(runs[20].position - runs[20].exact)
        # The error falls about in proportion to the step: 3 step sizes give the order
        moved = (
            IMV.melting_front(; steps=10).position, runs[20].position, runs[40].position
        )
        @test moved[2] - moved[1] > 2.0^0.7 * (moved[3] - moved[2])
        # Rock that moves 4 cells across the front carries its heat with it
        moving = IMV.melting_front(; steps=20, shift=2.5e3)
        @test abs(moving.position - moving.exact) < 0.15 * 625.0
    end

    @testset "Frozen rock beside hot rock keeps its heat, sphere $s" for s in (false, true)
        # Each marker starts at 255 or 290 K, so most nodes have a wrong ice content at first
        mixed(x, y) = isodd(floor(Int, x / 700.0) + floor(Int, y / 700.0)) ? 290.0 : 255.0
        # The relaxation of the markers counts them without their length 2r
        r = IMV.closed_box(;
            dt_yr=4.0e3,
            time_yr=20.0e3,
            temperature=mixed,
            crust_from=20.0e3,
            spherical=s,
            relaxation=(!s),
        )
        @test Set(r.box.state.markers.core.tm) == Set((1, 2))
        @test r.closure < 1.0e-10
        @test maximum(row.below_floor for row in r.rows) < 1.0e-9
        @test abs(r.surplus) < 0.05
    end

    @testset "Nodes hold the heat of the mantle and crust rock around them" begin
        mixed(x, y) = isodd(floor(Int, x / 700.0) + floor(Int, y / 700.0)) ? 290.0 : 255.0
        cfg = IMV.box_config(; side=60.0e3, Nx=17, dt_yr=1.0e3, crust_from=15.0e3)
        (; state, coords) = box = IMV.start_box(cfg; temperature=mixed)
        IMV.take_step!(box)
        core, g = state.markers.core, state.grids
        T0 = copy(core.tkm)
        IMV.take_step!(box)
        C, ice, heat = zero(g.tk1), zero(g.tk1), zero(g.tk1)
        for m in 1:length(state.markers)
            i, j, w = Erebus.p_node_weights(core, m, coords)
            ice_heat = IMV.ICE_HEAT * core.phim[m]
            c = core.rhocptotalm[m]
            Erebus.interpolate_add_to_grid!(i, j, w, c, C)
            Erebus.interpolate_add_to_grid!(i, j, w, ice_heat, ice)
            Erebus.interpolate_add_to_grid!(
                i, j, w, c * T0[m] + ice_heat * IMV.melted_fraction(T0[m]), heat
            )
        end
        inner = CartesianIndices((3:16, 3:16))
        f = IMV.melted_fraction.(g.tk1)
        @test isapprox((C .* g.tk1 .+ ice .* f)[inner], heat[inner]; rtol=1.0e-12)
        @test count(n -> 0.0 < f[n] < 1.0, inner) > 50
        @test Set(core.tm) == Set((1, 2))
    end

    @testset "Hot rock pays what frozen rock refuses, sphere $s" for s in (false, true)
        mixed(x, y) = isodd(floor(Int, x / 700.0) + floor(Int, y / 700.0)) ? 290.0 : 255.0
        cfg = IMV.box_config(; side=60.0e3, Nx=17, dt_yr=1.0e3, spherical=s)
        (; state, coords) = box = IMV.start_box(cfg; temperature=mixed)
        IMV.take_step!(box)
        core, g = state.markers.core, state.grids
        T0 = mixed.(core.xm, core.ym)
        frozen, hot = findall(<(260.0), T0), findall(>(260.0), T0)
        length_3d = s ? core.w3d_m : nothing
        C = s ? core.rhocptotalm .* core.w3d_m : copy(core.rhocptotalm)
        latent = IMV.ICE_HEAT .* core.phim ./ core.rhocptotalm
        ice = Erebus.pore_ice_melting(state.markers, cfg)
        # Each node cools by 1.5 K and freezes a quarter of its ice
        g.tk1 .= 276.0
        g.tk2 .= 274.5
        g.DT .= -1.5
        share = @. C * (1.5 + 0.25 * latent)
        after(fixed) = begin
            core.tkm .= T0
            lost = Erebus._give_ice_heat_to_markers!(
                state, coords, ice, T0; w3d=length_3d, fixed
            )
            # The marker update adds the change of the nodes later
            T = core.tkm .- 1.5
            return T, @.(T + latent * IMV.melted_fraction(T)), lost
        end
        h0 = @. T0 + latent * IMV.melted_fraction(T0)

        T, h, lost = after(nothing)
        @test all(m -> isapprox(T[m], 255.0; atol=1.0e-9), frozen)
        @test isapprox(sum(C .* (h0 .- h)), sum(share) - lost; rtol=1.0e-12)
        @test 0.0 <= lost < 0.05 * sum(share)

        # Fixed nodes take the refused cooling themselves, and hot rock pays its own share only
        T, h, lost = after(fill(true, size(g.tk1)))
        @test all(m -> isapprox(T[m], 255.0; atol=1.0e-9), frozen)
        @test isapprox(C[hot] .* (h0 .- h)[hot], share[hot]; rtol=1.0e-12)
        @test isapprox(lost, sum(share[frozen]); rtol=1.0e-12)

        # Rock whose ice does not change keeps its temperature, also below the nodes
        g.tk1 .= 400.0
        g.tk2 .= 398.5
        _, _, lost = after(nothing)
        @test maximum(abs, core.tkm .- T0) < 1.0e-12
        @test abs(lost) < 1.0e-12 * sum(share)

        # Rock that freezes between frozen nodes stops at its coldest node as well
        start = ifelse.(T0 .< 260.0, 273.1, T0)
        g.tk1 .= 260.0
        g.tk2 .= 272.0
        g.DT .= 6.0
        core.tkm .= ifelse.(T0 .< 260.0, 261.0, T0)
        before = @. core.tkm + latent * IMV.melted_fraction(start)
        lost = Erebus._give_ice_heat_to_markers!(state, coords, ice, start; w3d=length_3d)
        T = core.tkm .+ 6.0
        @test all(m -> isapprox(T[m], 272.0; atol=1.0e-9), frozen)
        gained = @. T + latent * IMV.melted_fraction(T) - before
        @test isapprox(sum(C .* gained), 6.0 * sum(C) + lost; rtol=1.0e-12)
        @test 0.0 <= lost < 1.0e-6 * sum(C)
    end

    @testset "The first step gives the rock the temperature and the ice of its nodes" begin
        warm(x, y) = 290.0 - 10.0 * ((x - 70.0e3)^2 + (y - 70.0e3)^2) / 50.0e3^2
        cfg = IMV.box_config(; side=140.0e3, Nx=33, dt_yr=4.0e3, crust_from=20.0e3)
        box = IMV.start_box(cfg; temperature=warm, noise=0.5, steps_done=0)
        IMV.take_step!(box)
        core = box.state.markers.core
        at_marker(m, A) = begin
            i, j, w = IMV.marker_nodes(core, box.coords, m)
            sum(w .* (A[i, j], A[i + 1, j], A[i, j + 1], A[i + 1, j + 1]))
        end
        T2 = box.state.grids.tk2
        T_nodes = [at_marker(m, T2) for m in eachindex(core.tm)]
        ice_nodes = [at_marker(m, IMV.melted_fraction.(T2)) for m in eachindex(core.tm)]
        rock = findall(<(3), core.tm)
        latent = IMV.ICE_HEAT .* core.phim ./ core.rhocptotalm
        excess = @. core.tkm - T_nodes +
            latent * (IMV.melted_fraction(core.tkm) - ice_nodes)
        @test maximum(abs, excess[rock]) < 1.0e-9
        # The temperature of the nodes alone is wrong by more than 1 K beside the front
        @test 1.0 < maximum(abs, (core.tkm - T_nodes)[rock]) < 30.0
        # The air holds no ice, so it takes the temperature of its nodes
        air = findall(==(3), core.tm)
        @test 1.0e-6 < maximum(ice_nodes[air]) <= 1.0
        @test isapprox(core.tkm[air], T_nodes[air]; rtol=1.0e-12)
    end

    @testset "Rock that stays frozen moves its heat as rock without ice" begin
        cold(x, y) = 200.0 + 30.0 * sin(x / 9.0e3) * cos(y / 7.0e3)
        T = map((true, false)) do ice
            r = IMV.closed_box(;
                dt_yr=4.0e3, time_yr=12.0e3, noise=0.5, temperature=cold, ice
            )
            return r.box.state.markers.core.tkm
        end
        @test maximum(T[1]) < IMV.T_MELT
        @test isequal(T[1], T[2])
    end

    @testset "A fixed surface stays at $T_fix K beside warm rock" for T_fix in
                                                                      (170.0, 274.0)
        r = IMV.closed_box(;
            dt_yr=4.0e3,
            time_yr=12.0e3,
            air=true,
            temperature=(x, y) -> 290.0,
            surface_temperature=:fixed,
            T_surface=T_fix,
        )
        g = r.box.state.grids
        @test any(g.fixed_tk)
        @test all(T -> isapprox(T, T_fix; atol=1.0e-12), g.tk1[g.fixed_tk])
        @test all(T -> isapprox(T, T_fix; atol=1.0e-12), g.tk2[g.fixed_tk])
    end

    @testset "A run that stops while its ice melts goes on with the same numbers" begin
        cfg = IMV.box_config(; side=140.0e3, Nx=17, dt_yr=4.0e3)
        simulate(dir, restart_from) = with_logger(NullLogger()) do
            Erebus.simulation_loop(
                Erebus.override_config(
                    cfg,
                    Dict(
                        "time.n_steps" => 5,
                        "output.savematstep" => 1,
                        "output.output_dir" => dir,
                        "output.restart_from" => restart_from,
                    ),
                ),
            )
        end
        mktempdir() do dir
            straight = simulate(joinpath(dir, "a"), "")
            resumed = simulate(joinpath(dir, "b"), joinpath(dir, "a", "output_00003.jld2"))
            T = straight.markers.core.tkm
            @test any(x -> IMV.T_MELT < x < IMV.T_MELT + IMV.T_RANGE, T)
            @test isequal(T, resumed.markers.core.tkm)
            @test isequal(straight.grids.tk2, resumed.grids.tk2)
        end
    end
end

@testset "Temperature of rock with pore ice from its enthalpy" begin
    range = (; tmfluidphase=273.0, dT_ice=2.0)
    temperature(h, L) = Erebus.compute_ice_enthalpy_temperature(h, L; range...)
    # The enthalpy of a temperature gives the same temperature back
    for L in (0.0, 5.0, 23.5), T in (150.0, 272.9, 273.0, 273.7, 275.0, 300.0)
        h = T + L * Erebus.compute_ice_liquid_fraction(T; range...)
        @test isapprox(temperature(h, L), T; rtol=1.0e-14)
    end
    # Inside the melting range the ice takes 23.5 of 25.5 parts of the heat
    @test isapprox(temperature(274.0, 23.5) - 273.0, 2.0 / 25.5; rtol=1.0e-12)
    # More heat never cools the rock, and melted rock is colder by the heat of fusion
    T = [temperature(h, 23.5) for h in 260.0:0.1:320.0]
    @test all(>(0.0), diff(T))
    @test isapprox(T[end], 320.0 - 23.5; rtol=1.0e-14)
    @test_throws DomainError temperature(NaN, 5.0)
    @test_throws DomainError temperature(280.0, -1.0)
    @test_throws DomainError temperature(280.0, Inf)
    @test_throws DomainError temperature(-1.0, 5.0)
    for (melting_point, width) in
        ((273.0, 0.0), (273.0, Inf), (NaN, 2.0), (0.0, 2.0), (Inf, 2.0))
        @test_throws DomainError Erebus.compute_ice_enthalpy_temperature(
            280.0, 5.0; tmfluidphase=melting_point, dT_ice=width
        )
    end
end

@testset "Rock without pore ice skips the balance of its ice" begin
    cfg = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3)
    box = IMV.start_box(cfg; temperature=(x, y) -> 274.0)
    ice = Erebus.pore_ice_melting(box.state.markers, cfg)
    @test isapprox(ice.heat, IMV.ICE_HEAT; rtol=1.0e-14)
    @test isapprox(ice.range.dT_ice, IMV.T_RANGE; rtol=1.0e-14)
    without = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3, ice=false)
    @test Erebus.pore_ice_melting(box.state.markers, without) === nothing
    dry = Erebus.SimulationConfig(;
        grid=without.grid,
        porosity=Erebus.PorosityConfig(; model=:henke2012),
        reaction=without.reaction,
        materials=without.materials,
    )
    @test Erebus.pore_ice_melting(
        IMV.start_box(dry; temperature=(x, y) -> 274.0).state.markers, dry
    ) === nothing
end

@testset "A change of the heat of the rock without a source stops the run" begin
    @test Erebus._check_ice_heat_change(0.9e-10, 1.0) === nothing
    @test_throws ErrorException Erebus._check_ice_heat_change(1.1e-10, 1.0)
    @test_throws ErrorException Erebus._check_ice_heat_change(-1.1e-10, 1.0)
    @test_throws ErrorException Erebus._check_ice_heat_change(NaN, 1.0)
end
