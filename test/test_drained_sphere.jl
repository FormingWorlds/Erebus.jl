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

@testset "Water flows between rock cells through rock alone" begin
    (; state, coords) = DSV.sphere_state(17; shift=(0.3, 0.1))
    g, core, acc = state.grids, state.markers.core, state.accumulators
    rock_m = core.tm .< 3
    rock, air = extrema(core.etafluidcur_inv_kphim)
    @test all(isapprox.(core.etafluidcur_inv_kphim[rock_m], rock; rtol=1.0e-12))
    @test air > 1.0e8 * rock
    body = hypot.(coords.xp' .- acc.xcenter, coords.yp .- acc.ycenter) .<= acc.rplanet
    for (R, next) in ((g.RX, CartesianIndex(0, 1)), (g.RY, CartesianIndex(1, 0)))
        faces = filter(k -> checkbounds(Bool, body, k + next), CartesianIndices(R))
        inside = filter(k -> body[k] && body[k + next], faces)
        surface = filter(k -> body[k] != body[k + next], faces)
        @test length(inside) > 20 && length(surface) > 10
        @test all(k -> isapprox(R[k], rock; rtol=1.0e-9), inside)
        @test all(k -> R[k] >= air, surface)
    end
end

@testset "A sphere drains to its vents, wherever its centre lies in a cell, $name" for (
    name, phimin
) in (
    ("pores with free water", 1.0e-4), ("pores with the freed water alone", DSV.PHI)
)
    runs = [DSV.drained_sphere(33; shift=(s, s), phimin) for s in (0.0, 0.25, 0.5)]
    @test all(r -> r.converged, runs)
    @test all(r -> isapprox(r.share, DSV.exact_share(5.0); atol=0.01), runs)
    @test all(r -> isapprox(r.centre, 1.0; atol=0.1), runs)
    shares = [r.share for r in runs]
    @test maximum(shares) - minimum(shares) < 2.0e-3
end

@testset "The vents follow a surface that sank by $sunk cells" for sunk in (1, 2)
    run = DSV.drained_sphere(33; sunk, phimin=DSV.PHI)
    @test run.converged
    @test run.radius < 0.95 * DSV.R_PLANET
    # The unit R^2 / D of the time is shorter for a smaller sphere
    drained = DSV.exact_share(DSV.STEPS * DSV.STEP * (DSV.R_PLANET / run.radius)^2)
    @test isapprox(run.share, drained; atol=0.01)
    @test isapprox(run.centre, 1.0; atol=0.1)
end

@testset "Water at rest under its own weight stays in the pores" begin
    # Water of 1000 kg/m^3 under the gravity g = a r weighs a (R^2 - r^2) / 2 per area and density
    R = DSV.R_PLANET
    @test isapprox(DSV.weight_of_water(0.0), 500.0 * DSV.GRAVITY_SLOPE * R^2; rtol=1.0e-12)
    @test iszero(DSV.weight_of_water(R))
    for shift in ((0.0, 0.0), (0.25, 0.25), (0.5, 0.5))
        rest = DSV.resting_water(33; shift)
        @test rest.converged && rest.vents > 50
        # A vent settles to 1e-9 of the volume of its cell
        @test rest.outflow < 1.0e-9
        @test abs(rest.loss) < 1.0e-6
    end
end
