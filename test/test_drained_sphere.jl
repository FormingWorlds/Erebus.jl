using Test
using Erebus

isdefined(@__MODULE__, :DrainedSphereValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_drained_sphere.jl"))

const DSV = DrainedSphereValidation

@testset "The exact solution of the drained sphere" begin
    # The steady flow stores the mean excess pressure of the sphere, s R^2 / (15 D) per volume
    @test isapprox(DSV.exact_share(5.0), 1.0 - 1.0 / 75.0; rtol=1.0e-12)
    # Early on the surface drains as a half-space does: 4 sqrt(tau / pi)
    @test isapprox(DSV.exact_share(1.0e-4), 4.0 * sqrt(1.0e-4 / pi); rtol=0.05)
    # The flux at the surface carries what the sphere frees: k/eta dp/dr = -s R / 3
    R, h = DSV.R_PLANET, 1.0
    slope = DSV.exact_excess(R - h) / h
    @test isapprox(DSV.K_PERM / DSV.MU_F * slope, DSV.RELEASE * R / 3.0; rtol=1.0e-4)
    @test iszero(DSV.exact_excess(R))
    for tau in (0.0, -1.0, NaN, Inf)
        @test_throws DomainError DSV.exact_share(tau)
    end
    @test_throws DomainError DSV.exact_excess(1.01 * R)
end

@testset "A sphere drains to its vents, wherever its centre lies in a cell" begin
    runs = [DSV.drained_sphere(33; shift=(s, s)) for s in (0.0, 0.25, 0.5)]
    @test all(r -> r.converged, runs)
    @test all(r -> isapprox(r.share, DSV.exact_share(5.0); atol=0.01), runs)
    @test all(r -> isapprox(r.centre, 1.0; atol=0.1), runs)
    shares = [r.share for r in runs]
    @test maximum(shares) - minimum(shares) < 2.0e-3
end
