using Test
using Erebus

isdefined(@__MODULE__, :IceMeltingValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_melting.jl"))
isdefined(@__MODULE__, :PoreHeatValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_pore_heat.jl"))

@testset "Hydrated silicate in the sphere with 33 nodes" begin
    run = PoreHeatValidation.reacting_sphere_2d(;
        Nx=33, pore_properties=:temperature, years=2.0e6
    )
    @test run.steps == length(run.t_yr)
    @test length(run.t_yr) >= 2 && run.t_yr[end - 1] <= 4.5e6 < last(run.t_yr) <= 4.505e6
    @test isfinite(run.bound) && 0.606 <= run.bound < 0.733
    @test_broken isapprox(run.bound, 0.713; atol=0.02, rtol=0.0)
end
