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
        @test r.balance < 1.0e-3
        # No heat leaves a box without air, so the rock keeps all radioactive heat
        @test abs(r.surplus) < 0.01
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
        @test r.balance < 1.0e-3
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
        # Rock that moves 4 cells across the front carries its heat with it
        moving = IMV.melting_front(; steps=20, shift=2.5e3)
        @test abs(moving.position - moving.exact) < 0.15 * 625.0
    end
end
