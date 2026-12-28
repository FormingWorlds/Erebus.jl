using Test
using Erebus
using Logging

isdefined(@__MODULE__, :IceMeltingValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_melting.jl"))

const IMV = IceMeltingValidation

@testset "Rock keeps the heat of its melting ice" begin
    T_mean = Dict{Float64,Float64}()
    @testset "The heat of a closed box closes, dt = $dt_yr yr, porosity noise $noise" for (
        dt_yr, noise
    ) in (
        (16.0e3, 0.0), (4.0e3, 0.0), (1.0e3, 0.0), (4.0e3, 0.5)
    )
        r = IMV.closed_box(; dt_yr, noise)
        iszero(noise) && (T_mean[dt_yr] = r.T_mean)
        @test isapprox(length(r.rows) * dt_yr, 64.0e3; rtol=1.0e-12)
        # The markers gain in each step what the change of their nodes brings
        @test r.closure < 1.0e-10
        # The solve counts 16 markers in each cell, but their random places give 14.6 to 17.6
        @test r.closure_solve < 1.0e-3
        # No heat leaves a box without air, so the rock keeps all radioactive heat
        @test abs(r.surplus) < 0.01
        # No marker is far above its nodes, also with uneven pores
        @test maximum(row.above_nodes for row in r.rows) < 25.0
        # The cooling of melting or freezing rock stops at its coldest node or its own start
        @test maximum(row.below_floor for row in r.rows) < 1.0e-9
    end

    @testset "The temperature of a closed box does not depend on the time step" begin
        @test length(T_mean) == 3
        @test maximum(values(T_mean)) - minimum(values(T_mean)) < 0.05
    end

    @testset "A uniform box with uneven pores crosses 273 K, ice $ice" for ice in
                                                                           (true, false)
        time_yr = ice ? 48.0e3 : 12.0e3
        r = IMV.closed_box(;
            dt_yr=4.0e3, time_yr, noise=0.5, temperature=(x, y) -> 272.5, ice
        )
        @test r.closure < 1.0e-10
        @test r.closure_solve < 1.0e-3
        @test abs(r.surplus) < 0.01
        # The heat supply alone gives the temperature of the end
        supplied = sum(row.decay for row in r.rows) / length(r.box.state.markers)
        melted = ice ? IMV.ICE_HEAT * IMV.BOX_POROSITY : 0.0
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
        # Values of a second solution of the 2 flux conditions, by a Newton iteration
        for (time_s, position) in ((IMV.FRONT_START, 2166.35313), (t, 5306.45977))
            @test isapprox(exact.position(time_s), position; atol=1.0e-3)
            @test isapprox(exact.T(exact.position(time_s), time_s), 274.0; atol=1.0e-9)
        end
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
            @test all(<(3), r.rock_types)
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
        @test moved[1] < moved[2] < moved[3]
        @test moved[2] - moved[1] > 2.0^0.7 * (moved[3] - moved[2])
        # Rock that moves 4 cells across the front carries its heat with it
        moving = IMV.melting_front(; steps=20, shift=2.5e3)
        @test abs(moving.position - moving.exact) < 0.15 * 625.0
    end

    @testset "The boxes refuse a run without a result" begin
        @test_throws ArgumentError IMV._bisect(x -> x + 1.0, 0.0, 1.0)
        @test_throws ArgumentError IMV._bisect(x -> iszero(x) ? NaN : 1.0, 0.0, 1.0)
        @test_throws ArgumentError IMV._bisect(x -> iszero(x) ? x : NaN, 0.0, 1.0)
        @test isapprox(IMV._bisect(x -> x - 0.25, 0.0, 1.0), 0.25; atol=1.0e-14)
        # A root at an end of the interval
        @test isapprox(IMV._bisect(identity, -1.0, 0.0), 0.0; atol=1.0e-14)
        @test isapprox(IMV._bisect(x -> -x, 0.0, 1.0), 0.0; atol=1.0e-14)
        for (dt_yr, time_yr) in
            ((1.0e4, 64.0e3), (0.0, 1.0e3), (NaN, 1.0e3), (-1.0e3, -2.0e3))
            @test_throws ArgumentError IMV.closed_box(; dt_yr, time_yr, Nx=9)
        end
        small = IMV.box_config(; side=2.0e3, Nx=3, dt_yr=1.0e3)
        @test_throws ArgumentError IMV.start_box(
            small; temperature=(x, y) -> 270.0, noise=2
        )
        @test_throws ArgumentError IMV.melting_front(; steps=0)
        @test_throws ArgumentError IMV.melting_front(; steps=1, shift=-1.0)
        # The front of this small box lies outside it from the start
        @test_throws "the box holds no 274 K point" IMV.melting_front(;
            steps=1, Nx=9, side=4.0e3
        )
        # The corners of a box of 80 km hold rock as well
        @test all(<(3), IMV.melting_front(; steps=1, Nx=17, side=80.0e3).rock_types)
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
        @test r.closure_solve < 1.0e-3
        @test maximum(row.below_floor for row in r.rows) < 1.0e-9
        @test abs(r.surplus) < 0.05
    end

    @testset "Nodes hold the heat of the markers around them, $surface, air $air" for (
        surface, air
    ) in (
        (:sticky_air, false), (:sticky_air, true), (:fixed, true)
    )
        mixed(x, y) = isodd(floor(Int, x / 700.0) + floor(Int, y / 700.0)) ? 290.0 : 255.0
        cfg = IMV.box_config(;
            side=air ? 120.0e3 : 60.0e3,
            Nx=air ? 33 : 17,
            dt_yr=1.0e3,
            crust_from=15.0e3,
            surface_temperature=surface,
        )
        (; state, coords) = box = IMV.start_box(cfg; temperature=mixed, noise=0.5)
        IMV.take_step!(box)
        core, g = state.markers.core, state.grids
        T0 = copy(core.tkm)
        IMV.take_step!(box)
        C, ice, heat = zero(g.tk1), zero(g.tk1), zero(g.tk1)
        weights = (zero(g.tk1), zero(g.tk1))
        for m in 1:length(state.markers)
            i, j, w = Erebus.p_node_weights(core, m, coords)
            is_air = core.tm[m] == 3
            Erebus.interpolate_add_to_grid!(i, j, w, 1.0, weights[is_air ? 2 : 1])
            # The cells beside a fixed surface hold the heat of their rock only
            is_air && surface === :fixed && continue
            ice_heat = is_air ? 0.0 : IMV.ICE_HEAT * core.phim[m]
            c = core.rhocptotalm[m]
            Erebus.interpolate_add_to_grid!(i, j, w, c, C)
            Erebus.interpolate_add_to_grid!(i, j, w, ice_heat, ice)
            Erebus.interpolate_add_to_grid!(
                i, j, w, c * T0[m] + ice_heat * IMV.melted_fraction(T0[m]), heat
            )
        end
        # All cells inside the box, with the cells at its edges
        inside = CartesianIndices((2:(cfg.grid.Nx), 2:(cfg.grid.Nx)))
        free = filter(n -> surface === :sticky_air || !g.fixed_tk[n], vec(inside))
        f = IMV.melted_fraction.(g.tk1)
        @test isapprox((C .* g.tk1 .+ ice .* f)[free], heat[free]; rtol=1.0e-12)
        @test maximum(abs, ((C .* g.tk1 .+ ice .* f) ./ heat .- 1.0)[free]) < 1.0e-12
        @test count(n -> 0.0 < f[n] < 1.0, free) > 50
        both = count(n -> weights[1][n] > 1.0 && weights[2][n] > 1.0, free)
        @test air ? both > 20 : both == 0
        @test Set(core.tm) == Set(air ? (1, 2, 3) : (1, 2))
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
        g.DT .= g.DT0 .= -1.5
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

        # Between melted nodes no ice changes, and colder rock refuses the cooling as well
        g.tk1 .= 400.0
        g.tk2 .= 398.5
        T, _, lost = after(nothing)
        @test all(m -> isapprox(T[m], T0[m]; atol=1.0e-9), eachindex(T0))
        @test isapprox(lost, 1.5 * sum(C); rtol=1.0e-12)
    end

    # Warming of rock with 20 % pores by the heat of its ice [K]
    latent = 0.2 * IMV.ICE_HEAT / IMV.BOX_HEAT_CAPACITY

    # Final temperatures of the 2 kinds of markers in 1 cell, and the refused cooling of 1 pair [K].
    # All markers sit in the middle, between the nodes (2, 2) and (3, 3); `kept`, above 0 and below 1,
    # is the part of the difference to the nodes that the relaxation leaves.
    function one_cell(T0, T1, T2; kept=nothing, lengths=nothing, fixed_node=false)
        dt_yr = kept === nothing ? 1.0e3 : 3.0e4
        cfg = IMV.box_config(;
            side=2.0e3,
            Nx=3,
            dt_yr,
            relaxation=(kept !== nothing),
            spherical=(lengths !== nothing),
            surface_temperature=fixed_node ? :fixed : :sticky_air,
        )
        (; state, coords) = IMV.start_box(cfg; temperature=(x, y) -> 270.0)
        core, g = state.markers.core, state.grids
        n = eachindex(core.tkm)
        core.xm .= core.ym .= 1.0e3
        core.phim .= 0.2
        core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
        core.tkm .= T0.(n)
        lengths === nothing || (core.w3d_m .= lengths.(n))
        state.timestep, state.dt = 2, dt_yr * IMV.YEAR_S
        if kept !== nothing
            core.ktotalm .=
                -log.(kept.(n)) .* IMV.BOX_HEAT_CAPACITY .* 1.0e6 ./ (4.0 * state.dt)
        end
        fixed_node && (g.fixed_tk.=false; g.fixed_tk[2, 2]=true)
        g.tk1 .= T1
        g.tk2 .= T2
        g.DT .= g.tk2 .- g.tk1
        update = Erebus.diffuse_and_update_markers!(state, coords, cfg)
        T = core.tkm .+ sum(g.DT[2:3, 2:3]) / 4
        return T[1:2], 2.0 * update.heat_lost / IMV.BOX_HEAT_CAPACITY / length(n)
    end

    @testset "One cooling limit holds for the heat of the rock and its ice" begin
        nodes(values) = (T=fill(values[1], 4, 4); T[2:3, 2:3].=values; T)
        # 2 nodes cool by 20 K, and 2 nodes warm by 2 K and melt their ice: together this warms
        @test isapprox(latent, 23.5; atol=0.05)
        T, lost = one_cell(
            m -> 270.0, nodes([300.0 273.0; 300.0 273.0]), nodes([280.0 275.0; 280.0 275.0])
        )
        @test all(T -> isapprox(T, 270.0 - 9.0 + latent / 2; atol=1.0e-9), T)
        @test abs(lost) < 1.0e-9

        # A little ice that melts at 1 node does not change the rock in the cell
        start(m) = isodd(m) ? 260.0 : 50.0
        cold = nodes([150.0 150.0; 150.0 273.0])
        relaxed(rise) = first(
            one_cell(
                start, cold, nodes([250.0 250.0; 250.0 273.0 + rise]); kept=m -> 0.00127
            ),
        )
        T, T_melting = relaxed(0.0), relaxed(1.0e-11)
        @test maximum(T) - minimum(T) < 1.0
        @test maximum(abs, T_melting .- T) < 1.0e-8

        # Nodes that end colder do not cool the relaxed rock: the lower floor of its start is over
        T, lost = one_cell(start, cold, 170.0; kept=m -> 0.00127)
        @test isapprox(T, 155.0 .+ [105.0, -105.0] .* 0.00127; atol=1.0e-9)
        @test isapprox(lost, 2.0 * 10.75; rtol=1.0e-12)

        # Cold rock keeps its temperature when the step would cool it to 0 K or below
        for relaxation in (nothing, m -> 0.5), T_end in (275.0, 300.0)
            T, lost = one_cell(m -> 100.0, 400.0, T_end; kept=relaxation)
            @test isapprox(T, [100.0, 100.0]; atol=1.0e-9)
            @test isapprox(lost, 2.0 * (400.0 - T_end); rtol=1.0e-12)
        end
    end

    @testset "The relaxation of rock with ice stops at its cooling limit" begin
        # The relaxation toward 250 K gives +10 and +40 K, and the nodes give 25 K back, so the
        # colder marker would cool from 150 to 135 K; the warmer one pays these 15 K. The step then
        # warms both by 30 K and by the heat of their ice
        start(m) = isodd(m) ? 150.0 : 200.0
        kept(m) = isodd(m) ? 0.9 : 0.2
        T, lost = one_cell(start, 250.0, 280.0; kept)
        @test isapprox(T, [180.0, 230.0] .+ latent; atol=1.0e-9)
        @test abs(lost) < 1.0e-9
        # In a sphere a marker of double length pays half as much temperature
        T, lost = one_cell(start, 250.0, 280.0; kept, lengths=m -> isodd(m) ? 1.0 : 2.0)
        @test isapprox(T, [180.0, 237.5] .+ latent; atol=1.0e-9)
        @test abs(lost) < 1.0e-9
        # A fixed node gives nothing back and takes a quarter of the refused 8.75 K
        T, lost = one_cell(start, 250.0, 250.0; kept, fixed_node=true)
        @test isapprox(T, [150.0, 214.6875]; atol=1.0e-9)
        @test isapprox(lost, 8.75 / 4; rtol=1.0e-9)
        # Nodes that then cool by 20 K stay warmer than both markers, so both refuse this as well
        T, lost = one_cell(start, 250.0, 230.0; kept, fixed_node=true)
        @test isapprox(T, [150.0, 214.6875]; atol=1.0e-9)
        @test isapprox(lost, 8.75 / 4 + 2.0 * 20.0; rtol=1.0e-9)
        # The same holds for the solve: the colder marker refuses 20 K
        T, lost = one_cell(m -> isodd(m) ? 150.0 : 270.0, 250.0, 230.0; fixed_node=true)
        @test isapprox(T, [150.0, 235.0]; atol=1.0e-9)
        @test isapprox(lost, 20.0 / 4; rtol=1.0e-9)
    end

    @testset "The marker update holds for extreme rock and stops on a wrong heat" begin
        cfg = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3)
        (; state, coords) = box = IMV.start_box(cfg; temperature=(x, y) -> 100.0)
        IMV.take_step!(box)
        core, g = state.markers.core, state.grids
        ice = Erebus.pore_ice_melting(state.markers, cfg)
        # Fusion of all ice changes this rock by 138 K, more than its own temperature
        core.phim .= 0.7
        core.rhocptotalm .= 0.3 * 3.3e6 + 0.7 * 1.0e6
        core.tkm .= 100.0
        g.tk1 .= 275.0
        g.tk2 .= 273.0
        g.DT .= g.DT0 .= -2.0
        lost = Erebus._give_ice_heat_to_markers!(state, coords, ice, copy(core.tkm))
        @test all(T -> isapprox(T - 2.0, 100.0; atol=1.0e-9), core.tkm)
        freezing = sum(2.0 .* core.rhocptotalm .+ IMV.ICE_HEAT .* core.phim)
        @test isapprox(lost, freezing; rtol=1.0e-12)

        # In a melting range of 0.5 mK a change of 1e-12 K carries heat of fusion
        narrow = (; range=(; tmfluidphase=273.0, dT_ice=5.0e-4), heat=ice.heat)
        middle, latent = 273.00025, ice.heat * 0.7 / core.rhocptotalm[1]
        core.tkm .= middle
        g.tk1 .= middle
        g.tk1[:, 1:4] .= 272.0
        g.tk2 .= g.tk1
        g.tk2[:, 1:4] .+= 1.9e-12 * (5.0e-4 + latent) / latent
        g.DT .= g.DT0 .= g.tk2 .- g.tk1
        lost = Erebus._give_ice_heat_to_markers!(state, coords, narrow, copy(core.tkm))
        @test abs(lost) < 1.0e-9
        @test all(T -> isapprox(T, middle; atol=1.0e-11), core.tkm)
        # A change of 0.8e-12 K at all nodes reaches each marker as heat, not as temperature
        g.tk1 .= 272.0
        g.tk2 .= 272.0 + 8.0e-13
        g.DT .= g.DT0 .= g.tk2 .- g.tk1
        core.tkm .= middle
        Erebus._give_ice_heat_to_markers!(state, coords, narrow, copy(core.tkm))
        melted(T) = clamp((T - 273.0) / 5.0e-4, 0.0, 1.0)
        rise = [T + g.DT[1] + latent * melted(T + g.DT[1]) for T in core.tkm]
        @test all(h -> isapprox(h, middle + 0.5 * latent; atol=1.0e-8), rise)

        # In a range of 1 mK the last bit of a temperature holds 1e-7 K of heat of fusion, and this
        # rounding does not stop the run
        range = (; tmfluidphase=273.0, dT_ice=1.0e-3)
        core.phim .= 0.5
        core.rhocptotalm .= 1.0e5
        core.tkm .= [isodd(m) ? 100.0 : 275.0 + 4.2e-8 for m in eachindex(core.tkm)]
        g.tk1 .= 275.0
        g.tk2 .= 273.0
        g.DT .= g.DT0 .= -2.0
        lost = Erebus._give_ice_heat_to_markers!(
            state,
            coords,
            (; range, heat=ice.heat),
            copy(core.tkm);
            fixed=trues(size(g.tk1)),
        )
        @test isapprox(core.tkm[1:2] .- 2.0, [100.0, 273.0]; atol=1.0e-12)
        refused = count(isodd, eachindex(core.tkm)) * (2.0e5 + 0.5 * ice.heat)
        @test isapprox(lost, refused; rtol=1.0e-12)
        # The same holds for rock in this range beside frozen nodes that warm by 1e-7 K, with and
        # without a length out of the plane
        for w3d in (nothing, fill(1.0e5, length(core.tkm)))
            core.tkm .= 273.0003
            g.tk1 .= 272.0
            g.tk2 .= 272.0 + 1.0e-7
            g.DT .= g.DT0 .= g.tk2 .- g.tk1
            lost = Erebus._give_ice_heat_to_markers!(
                state, coords, (; range, heat=ice.heat), copy(core.tkm); w3d
            )
            @test iszero(lost)
            @test all(T -> isapprox(T + 1.0e-7, 273.0003; atol=1.0e-12), core.tkm)
        end

        # Rock without a heat capacity follows its nodes while no ice melts or freezes
        core.phim .= 0.2
        core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
        core.rhocptotalm[1:2:end] .= 0.0
        for (T, T1, T2) in
            ((250.0, 200.0, 201.0), (390.0, 380.0, 379.0), (272.0, 300.0, 300.0))
            core.tkm .= T
            g.tk1 .= T1
            g.tk2 .= T2
            g.DT .= g.DT0 .= T2 - T1
            Erebus._give_ice_heat_to_markers!(state, coords, ice, copy(core.tkm))
            @test all(x -> isapprox(x, T; atol=1.0e-9), core.tkm)
        end
        # Its ice cannot melt, by the heat of the nodes or by its own rise above 273 K
        for (T, T1, T2) in ((250.0, 273.0, 274.0), (272.5, 300.0, 301.0))
            core.tkm .= T
            g.tk1 .= T1
            g.tk2 .= T2
            g.DT .= g.DT0 .= T2 - T1
            @test_throws DomainError Erebus._give_ice_heat_to_markers!(
                state, coords, ice, copy(core.tkm)
            )
        end
        core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY

        # A heat that is not a number stops the run
        g.tk1 .= g.tk2 .= 400.0
        g.DT .= g.DT0 .= 0.0
        core.tkm .= 390.0
        core.rhocptotalm[1] = Inf
        @test_throws ErrorException Erebus._give_ice_heat_to_markers!(
            state, coords, ice, copy(core.tkm)
        )
    end

    @testset "The first step gives the rock the temperature and the ice of its nodes, $surface, reaction $reaction" for (
        surface, reaction
    ) in (
        (:sticky_air, false), (:fixed, false), (:sticky_air, true)
    )
        warm(x, y) = 290.0 - 10.0 * ((x - 70.0e3)^2 + (y - 70.0e3)^2) / 50.0e3^2
        cfg = IMV.box_config(;
            side=140.0e3, Nx=33, dt_yr=4.0e3, crust_from=20.0e3, surface_temperature=surface
        )
        reaction && (cfg = Erebus.override_config(cfg, Dict("reaction.active" => true)))
        box = IMV.start_box(cfg; temperature=warm, noise=0.5, steps_done=0)
        core = box.state.markers.core
        phi0 = copy(core.phim)
        IMV.take_step!(box)
        # The reaction binds pore water, and the heat still counts with the pores of the step start
        @test isequal(maximum(phi0 .- core.phim) > 1.0e-5, reaction)
        at_marker(m, A) = begin
            i, j, w = Erebus.p_node_weights(core, m, box.coords)
            sum(w .* (A[i, j], A[i + 1, j], A[i, j + 1], A[i + 1, j + 1]))
        end
        T2 = box.state.grids.tk2
        f2 = IMV.melted_fraction.(T2)
        T_nodes = [at_marker(m, T2) for m in eachindex(core.tm)]
        ice_nodes = [at_marker(m, f2) for m in eachindex(core.tm)]
        rock = findall(<(3), core.tm)
        latent = IMV.ICE_HEAT .* phi0 ./ core.rhocptotalm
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

    @testset "Rock that stays frozen moves its heat as rock without ice, air $air" for air in
                                                                                       (
        false, true
    )
        # Cold air and a mixed start make the cooling limit act, and the 2 rules round differently
        uneven(x, y) = isodd(floor(Int, x / 700.0) + floor(Int, y / 700.0)) ? 30.0 : -30.0
        cold(x, y) = 190.0 + 30.0 * sin(x / 9.0e3) * cos(y / 7.0e3) + air * uneven(x, y)
        T = map((true, false)) do ice
            r = IMV.closed_box(;
                dt_yr=4.0e3, time_yr=12.0e3, noise=0.5, air, temperature=cold, ice
            )
            return r.box.state.markers.core.tkm
        end
        @test maximum(T[1]) < IMV.T_MELT
        @test maximum(abs, T[1] .- T[2]) < 1.0e-10
    end

    @testset "A fixed surface stays at $T_fix K beside warm rock, relaxation $relaxation, sphere $spherical" for (
        T_fix, relaxation, spherical
    ) in (
        (170.0, true, false),
        (170.0, true, true),
        (170.0, false, false),
        (170.0, false, true),
        (274.0, true, false),
        (274.0, false, false),
    )
        r = IMV.closed_box(;
            dt_yr=4.0e3,
            time_yr=12.0e3,
            air=true,
            temperature=(x, y) -> 290.0,
            surface_temperature=:fixed,
            T_surface=T_fix,
            relaxation,
            spherical,
        )
        g = r.box.state.grids
        @test any(g.fixed_tk)
        @test all(T -> isapprox(T, T_fix; atol=1.0e-12), g.tk1[g.fixed_tk])
        @test all(T -> isapprox(T, T_fix; atol=1.0e-12), g.tk2[g.fixed_tk])
        # The relaxation also moves heat between the markers and the fixed cells, which the solve
        # does not count
        @test r.closure < (relaxation ? 0.05 : 1.0e-10)
        @test 100.0 * r.closure_solve < (
            if relaxation
                5.0
            elseif spherical
                3.0
            else
                1.0
            end
        )
        if relaxation && T_fix < IMV.T_MELT
            # These shares depend on the random places of the markers
            @test 1.0 < 100.0 * r.closure < (spherical ? 4.0 : 3.0)
            @test 1.0 < 100.0 * r.closure_solve < 3.0
        end
    end

    @testset "A run that stops while its ice melts goes on with the same numbers" begin
        cfg = IMV.box_config(;
            side=140.0e3, Nx=17, dt_yr=4.0e3, surface_temperature=:insulated
        )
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
    for (h, L) in (
        (NaN, 5.0),
        (Inf, 5.0),
        (0.0, 5.0),
        (-1.0, 5.0),
        (280.0, -1.0),
        (280.0, Inf),
        (280.0, NaN),
    )
        @test_throws DomainError temperature(h, L)
    end
    for (melting_point, width) in (
        (273.0, 0.0),
        (273.0, -1.0),
        (273.0, Inf),
        (273.0, NaN),
        (NaN, 2.0),
        (0.0, 2.0),
        (-1.0, 2.0),
        (Inf, 2.0),
    )
        @test_throws DomainError Erebus.compute_ice_enthalpy_temperature(
            280.0, 5.0; tmfluidphase=melting_point, dT_ice=width
        )
    end
end

@testset "Rock without pore ice skips the balance of its ice" begin
    cfg = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3, radius=10.0e3)
    box = IMV.start_box(cfg; temperature=(x, y) -> 274.0)
    ice = Erebus.pore_ice_melting(box.state.markers, cfg)
    @test isapprox(ice.heat, IMV.ICE_HEAT; rtol=1.0e-14)
    @test isapprox(ice.range.dT_ice, IMV.T_RANGE; rtol=1.0e-14)
    # Salt water at the eutectic, with other values of the ice
    other = Erebus.override_config(
        cfg,
        Dict(
            "thermodynamics.brine_freezing_active" => true,
            "thermodynamics.w_salt_brine" => cfg.thermodynamics.w_eutectic_brine,
            "thermodynamics.dT_ice" => 6.0,
            "thermodynamics.rho_ice" => 917.0,
            "thermodynamics.Lᶠ" => 300.0e3,
        ),
    )
    ice = Erebus.pore_ice_melting(box.state.markers, other)
    @test isapprox(ice.heat, 917.0 * 300.0e3; rtol=1.0e-14)
    @test isapprox(collect(values(ice.range)), [251.55, 6.0]; rtol=1.0e-12)
    # The markers take these values: half melted rock stays, melted rock warms by half of the
    # heat of fusion, and rock that cools stops at its nodes
    (; state, coords) = box
    (; core), g = state.markers, state.grids
    core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
    rock = findall(<(3), core.tm)
    latent = 917.0 * 300.0e3 * 0.2 / IMV.BOX_HEAT_CAPACITY
    for (T, T1, T2, T_end, refused) in (
        (254.55, 250.0, 250.0, 254.55, 0.0),
        (270.0, 251.55, 254.55, 273.0 + latent / 2, 0.0),
        (260.0, 270.0, 254.55, 254.55, 10.0),
    )
        core.tkm .= T
        g.tk1 .= T1
        g.tk2 .= T2
        g.DT .= g.DT0 .= T2 - T1
        lost = Erebus._give_ice_heat_to_markers!(state, coords, ice, copy(core.tkm))
        @test all(m -> isapprox(core.tkm[m] + T2 - T1, T_end; atol=1.0e-9), rock)
        refused_heat = refused * sum(core.rhocptotalm[rock])
        @test isapprox(lost, refused_heat; rtol=1.0e-12, atol=1.0e-3)
    end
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

@testset "Rounding of a small temperature change does not stop the run" begin
    cfg = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3)
    (; state, coords) = IMV.start_box(cfg; temperature=(x, y) -> 273.0)
    core, g = state.markers.core, state.grids
    core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
    # On a node each marker takes exactly the change of this node, so all markers round alike
    core.xm .= coords.xp[4]
    core.ym .= coords.yp[4]
    # The nodes stay frozen or melted. T0: marker at the start, T_rel: after the relaxation,
    # dT: change of the node, dT_solve: the part of the solve in it
    for (range, phi, T0, T_rel, T_nodes, dT, dT_solve, T_end) in (
        # The marker stays at the lower limit, reaches it from below, or falls to it from 523 K
        ((273.0, 0.01), 0.2, 273.0, 273.0, 272.0, 5.0e-11, 5.0e-11, 273.0),
        ((273.0, 0.01), 0.2, 272.99, 272.99, 272.0, 0.01 + 5.0e-11, 0.01 + 5.0e-11, 273.0),
        (
            (273.0, 0.01),
            0.2,
            prevfloat(273.0),
            523.0,
            200.0,
            -249.99999999995072,
            5.0e-11,
            273.0,
        ),
        # The marker falls to the upper limit
        ((273.0, 0.01), 0.2, 273.02, 272.02, 200.0, 0.99 - 5.0e-11, 0.99 - 5.0e-11, 273.01),
        (
            (273.0, 0.04),
            0.5,
            nextfloat(273.04),
            nextfloat(273.04),
            200.0,
            -1.1397105481592007e-11,
            -1.1397105481592007e-11,
            273.04,
        ),
        # Rock far from the melting range, where only the sum over the markers rounds
        ((273.15, 2.0), 0.2, 500.0, 500.0, 510.0, -2.0e-11, -2.0e-11, 500.0),
    )
        core.phim .= phi
        core.tkm .= T_rel
        g.tk1 .= T_nodes
        g.tk2 .= T_nodes + dT_solve
        g.DT0 .= dT_solve
        g.DT .= dT
        ice = (; range=(; tmfluidphase=range[1], dT_ice=range[2]), heat=IMV.ICE_HEAT)
        latent = IMV.ICE_HEAT * phi / IMV.BOX_HEAT_CAPACITY
        enthalpy(T) = T + latent * Erebus.compute_ice_liquid_fraction(T; ice.range...)
        lost = Erebus._give_ice_heat_to_markers!(
            state, coords, ice, fill(T0, length(core.tkm))
        )
        T = core.tkm .+ g.DT[1]
        @test all(T -> isapprox(T, T_end; atol=2.0e-9), T)
        # `lost` is the cooling that the limit refused. The end temperature rounds by less than
        # 1e-11 K, which also melts or freezes some ice
        heat = T_rel + dT + (enthalpy(T0) - T0) + lost / sum(core.rhocptotalm)
        @test all(T -> abs(enthalpy(T) - heat) <= 1.0e-11 * (1.0 + latent / range[2]), T)
    end
end

@testset "The change of the heat keeps its small terms beside a large one" begin
    # A sum in sequence loses each 1 beside 2^53, a sum in pairs only those of 1 block
    before = zeros(1_000_000)
    after = ones(length(before))
    after[1] = 2.0^53
    @test isapprox(Erebus._ice_heat_change(after, before) - 2.0^53, 1.0e6; rtol=2.0e-3)
    @test isapprox(Erebus._ice_heat_change(before, after) + 2.0^53, -1.0e6; rtol=2.0e-3)
    # The difference of 2 sums loses changes of 1 in large equal amounts
    before .= 2.0^52
    after .= before .+ 1.0
    @test isapprox(Erebus._ice_heat_change(after, before), 1.0e6; rtol=1.0e-12)
end

@testset "Temperatures of the rock after step 1" begin
    cfg = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3, radius=10.0e3)
    (; state, coords) = IMV.start_box(cfg; temperature=(x, y) -> 1.0, steps_done=0)
    core, tk2 = state.markers.core, state.grids.tk2
    rock = findall(<(3), core.tm)
    at_markers(A) = map(eachindex(core.tm)) do m
        i, j, w = Erebus.p_node_weights(core, m, coords)
        return Erebus.dot4(Erebus.grid_vector(i, j, A), w)
    end
    # Where no ice changes, the rock takes the temperature of the nodes to the last bit, and the
    # rule needs no heat capacity
    for (T_nodes, capacity) in ((500.0, 2.84e6), (200.0, 2.84e6), (500.0, 0.0))
        tk2 .= [T_nodes + 9.0 * sin(3i + j) for i in axes(tk2, 1), j in axes(tk2, 2)]
        core.rhocptotalm .= capacity
        @test isequal(Erebus._first_ice_temperatures(state, coords, cfg), at_markers(tk2))
    end
    # Between frozen and melted nodes the rock takes the melted fraction of both
    tk2 .= [isodd(j) ? 270.0 : 280.0 for i in axes(tk2, 1), j in axes(tk2, 2)]
    @test_throws DomainError Erebus._first_ice_temperatures(state, coords, cfg)
    @test_throws "needs a heat capacity" Erebus._first_ice_temperatures(state, coords, cfg)
    # Rock without pore ice needs no heat capacity, in step 1 and in later steps
    core.phim[rock] .= 0.0
    @test isequal(Erebus._first_ice_temperatures(state, coords, cfg), at_markers(tk2))
    g = state.grids
    g.tk1 .= 270.0
    g.DT .= g.DT0 .= tk2 .- g.tk1
    core.tkm .= 270.0
    ice = Erebus.pore_ice_melting(state.markers, cfg)
    @test iszero(Erebus._give_ice_heat_to_markers!(state, coords, ice, copy(core.tkm)))
    @test all(T -> isapprox(T, 270.0; atol=eps(270.0)), core.tkm[rock])
    # The solve would cool rock at 5 K to -5 K. The cooling limit holds it at 5 K
    nodes = copy(tk2)
    core.tkm .= 5.0
    g.tk1 .= 290.0
    tk2 .= 280.0
    g.DT .= g.DT0 .= tk2 .- g.tk1
    Erebus._give_ice_heat_to_markers!(state, coords, ice, copy(core.tkm))
    @test all(T -> isapprox(T - 10.0, 5.0; atol=1.0e-12), core.tkm[rock])
    tk2 .= nodes
    core.phim[rock] .= IMV.BOX_POROSITY
    core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
    T = Erebus._first_ice_temperatures(state, coords, cfg)
    latent = IMV.ICE_HEAT * IMV.BOX_POROSITY / IMV.BOX_HEAT_CAPACITY
    heat = at_markers(tk2 .+ latent .* IMV.melted_fraction.(tk2))
    @test isapprox((T .+ latent .* IMV.melted_fraction.(T))[rock], heat[rock]; rtol=1.0e-13)
    @test 1.0 < maximum(abs, (T .- at_markers(tk2))[rock]) < latent
    air = findall(==(3), core.tm)
    @test isequal(T[air], at_markers(tk2)[air])
    without = Erebus.override_config(cfg, Dict("thermodynamics.ice_latent_heat" => false))
    @test Erebus._first_ice_temperatures(state, coords, without) === nothing
end

@testset "The vents take the gas of a marker at its temperature after step 1" begin
    coords = GridCoordinates(9, 9; xsize=2.0e4, ysize=2.0e4)
    grid(value) = fill(value, coords.Ny1, coords.Nx1)
    # The rock holds 800 ppm of carbon below 1300 K and less above
    retention = RetentionConfig(;
        active=true,
        venting_drainage_active=true,
        carbon_retention_ppm=800.0,
        chi_vent=1.0,
        retention_law=:nams_exponential,
        T_solidus_ref=1300.0,
    )
    function carbon(; kwargs...)
        T, C = [900.0], [1000.0]
        Erebus.advance_marker_thermo_porosity_venting!(
            [1.2e4],
            [1.0e4],
            [1],
            T,
            [0.0],
            grid(0.0),
            grid(1500.0),
            1.0e5,
            1,
            1;
            coords,
            phimin=0.0,
            venting=true,
            S_vent_grid=grid(1.0e-5),
            ret_cfg=retention,
            XH2Om=[0.0],
            XCm=C,
            kwargs...,
        )
        return T[1], C[1]
    end
    T, C = carbon(; T_first=[1100.0])
    @test isapprox(T, 1100.0; atol=1.0e-12)
    @test isapprox(C, 800.0 + 200.0 * exp(-1.0); rtol=1.0e-12)
    # Without a given temperature the marker takes the one of its nodes and loses more
    T, C = carbon()
    @test isapprox(T, 1500.0; atol=1.0e-9)
    @test 300.0 < C < 850.0
end

# Weights that change after 2 passes over all markers, as an error in the heat would do
mutable struct LeakingWeight <: AbstractVector{Float64}
    number::Int
    reads::Int
    value::Float64
    leak::Float64
end
Base.size(w::LeakingWeight) = (w.number,)
function Base.getindex(w::LeakingWeight, ::Int)
    w.reads += 1
    return w.reads > 2 * w.number ? w.value * (1.0 + w.leak) : w.value
end

@testset "A change of the heat of the rock without a source stops the run" begin
    check = Erebus._check_ice_heat_change
    for heat in (1.0, 1.0e14), sign in (-1.0, 1.0)
        # 1e-10 of the exchanged heat, plus the rounding
        for (exchanged, rounding) in ((heat, 0.0), (0.0, 1.0e-10 * heat))
            @test check(sign * 0.9e-10 * heat, exchanged, rounding) === nothing
            @test_throws ErrorException check(sign * 1.1e-10 * heat, exchanged, rounding)
        end
        @test check(sign * 1.9e-10 * heat, heat, 1.0e-10 * heat) === nothing
    end
    @test_throws ErrorException check(NaN, 1.0, 1.0)

    # All rock of 256 cells warms by 2 K. The limit is a loss of 5e-8 K in 1 of these cells
    cfg = IMV.box_config(; side=60.0e3, Nx=17, dt_yr=1.0e3)
    (; state, coords) = box = IMV.start_box(cfg; temperature=(x, y) -> 100.0)
    IMV.take_step!(box)
    core, g = state.markers.core, state.grids
    ice = Erebus.pore_ice_melting(state.markers, cfg)
    n = length(core.tm)
    core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
    g.tk1 .= 200.0
    g.tk2 .= 202.0
    g.DT .= g.DT0 .= 2.0
    function give(lost_in_1_cell; length_out=1.0)
        core.tkm .= 198.0
        weight = LeakingWeight(n, 0, length_out, -lost_in_1_cell * 16 / (n * 200.0))
        return Erebus._give_ice_heat_to_markers!(
            state, coords, ice, copy(core.tkm); w3d=weight
        )
    end
    @test abs(give(3.0e-8)) < 1.0e-9
    @test_throws "without a source" give(7.0e-8)
    @test_throws "without a source" give(-7.0e-8)
    # A length out of the plane does not change the limit
    @test abs(give(3.0e-8; length_out=1.0e5)) < 1.0e-9
    @test_throws "without a source" give(7.0e-8; length_out=1.0e5)
end

@testset "The heat that the cooling limit holds back or moves sets the limit of the error" begin
    cfg = IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3)
    (; state, coords) = IMV.start_box(cfg; temperature=(x, y) -> 300.0)
    core, g = state.markers.core, state.grids
    n = length(core.tm)
    cold = 1:2:n
    core.xm .= coords.xp[4]
    core.ym .= coords.yp[4]
    core.phim .= 0.2
    core.rhocptotalm .= IMV.BOX_HEAT_CAPACITY
    g.tk1 .= 300.0
    g.tk2 .= 290.0
    g.DT .= g.DT0 .= -10.0
    ice = (; range=(; tmfluidphase=273.0, dT_ice=2.0), heat=IMV.ICE_HEAT)
    latent = 0.2 * IMV.ICE_HEAT / IMV.BOX_HEAT_CAPACITY
    # The relaxation gives each marker what the solve takes, so the step itself exchanges no
    # heat. The limit holds the cold markers at 290 K. Warm markers pay for this, if there are any
    for (T_warm, T_warm_end, share_lost) in ((320.0, 300.0, 0.0), (290.0, 290.0, 1.0))
        function give(share)
            core.tkm .= T_warm
            core.tkm[cold] .= 290.0
            start = core.tkm .- 10.0
            leak = share * 10.0 / (sum(start) / n + latent)
            weight = LeakingWeight(n, 0, 1.0, leak)
            return Erebus._give_ice_heat_to_markers!(state, coords, ice, start; w3d=weight)
        end
        limited = 10.0 * n * IMV.BOX_HEAT_CAPACITY
        @test isapprox(give(0.0) / limited, share_lost; atol=1.0e-12)
        @test all(T -> isapprox(T, 290.0; atol=1.0e-9), core.tkm[cold] .- 10.0)
        @test all(T -> isapprox(T, T_warm_end; atol=1.0e-9), core.tkm[2:2:n] .- 10.0)
        # An error of 1e-10 of the heat that the limit acts on is the most that passes
        for sign in (-1.0, 1.0)
            @test isapprox(give(sign * 0.5e-10) / limited, share_lost; atol=1.0e-9)
            @test_throws "without a source" give(sign * 2.0e-10)
        end
    end
end

@testset "The node weights of a marker hold on a grid with unequal steps, flat side $flat" for flat in
                                                                                               (
    "x", "y"
)
    cfg = Erebus.override_config(
        IMV.box_config(; side=60.0e3, Nx=9, dt_yr=1.0e3, radius=10.0e3),
        Dict(
            "grid.N$flat" => 17,
            "grid.$(flat)size" => 30.0e3,
            "geometry.$(flat)center" => 15.0e3,
        ),
    )
    (; state, coords) = IMV.start_box(cfg; temperature=(x, y) -> 270.0)
    (; xm, ym) = core = state.markers.core
    @test isapprox(max(coords.dx / coords.dy, coords.dy / coords.dx), 4.0; rtol=1.0e-12)
    (; xp, yp) = coords
    inside = filter(m -> xp[1] < xm[m] < xp[end] && yp[1] < ym[m] < yp[end], eachindex(xm))
    @test length(inside) > length(xm) / 2
    # The 4 nodes surround the marker, and their weights give back its position
    @test all(inside) do m
        i, j, w = Erebus.p_node_weights(core, m, coords)
        around = xp[j] <= xm[m] <= xp[j + 1] && yp[i] <= ym[m] <= yp[i + 1]
        x = sum(w .* (xp[j], xp[j], xp[j + 1], xp[j + 1]))
        y = sum(w .* (yp[i], yp[i + 1], yp[i], yp[i + 1]))
        return around && isapprox(x, xm[m]; atol=1.0e-6) && isapprox(y, ym[m]; atol=1.0e-6)
    end
end
