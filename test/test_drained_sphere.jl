using Test
using Erebus

isdefined(@__MODULE__, :DrainedSphereValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_drained_sphere.jl"))

const DSV = DrainedSphereValidation

@testset "The exact solution of the drained sphere" begin
    # The steady flow stores the mean excess pressure of the sphere, s R^2 / (15 D) per volume
    @test isapprox(DSV.exact_share(5.0), 1.0 - 1.0 / 75.0; rtol=1.0e-12)
    # Early on the surface drains as a half-space does, 4 sqrt(tau / pi), less the curvature
    early(tau) = 4.0 * sqrt(tau / pi) - 1.5 * tau
    @test all(t -> isapprox(DSV.exact_share(t), early(t); rtol=1.0e-9), 10.0 .^ (-12:-2))
    @test issorted(DSV.exact_share.(10.0 .^ (-12:0.25:2)))
    # Both forms agree with a long sum over the modes, on each side of the change of the form
    modes(tau) =
        1.0 -
        (1.0 - 90.0 / pi^4 * sum(exp(-n^2 * pi^2 * tau) / n^4 for n in 1:5000)) /
        (15.0 * tau)
    @test all(
        t -> isapprox(DSV.exact_share(t), modes(t); rtol=1.0e-11), 10.0 .^ (-3.5:0.25:1)
    )
    # The leading term holds down to the smallest times and in low precision
    for tau in (nextfloat(0.0), nextfloat(Float16(0)), Float16(1.0e-7))
        @test isapprox(
            DSV.exact_share(tau), 4.0 / sqrt(pi) * sqrt(Float64(tau)); rtol=1.0e-3
        )
    end
    # A time below the range of Float64 has a share within it
    @test isapprox(DSV.exact_share(big"1e-400"), 4.0 / sqrt(pi) * 1.0e-200; rtol=1.0e-12)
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

@testset "The cells of the body hold at least half rock or lie inside of it" begin
    (; state, coords) = DSV.sphere_state(17)
    core = state.markers.core
    (; xp, yp, dx, dy) = coords
    inside(k) = findall(
        (abs.(core.xm .- xp[k[2]]) .< 0.5 * dx) .& (abs.(core.ym .- yp[k[1]]) .< 0.5 * dy),
    )
    centre = argmin(hypot.(xp' .- DSV.X_CENTRE, yp .- DSV.Y_CENTRE))
    rock, body = Erebus.rock_cells(core, coords)
    @test isapprox(sum(rock) * dx * dy, pi * DSV.R_PLANET^2; rtol=5.0e-3)
    @test isapprox(rock[centre], 1.0; rtol=1.0e-12) && body[centre] && !body[2, 2]
    # Half of the markers of a cell at the surface make it a cell of the body
    edge = findfirst(
        k -> body[k] && !body[k - CartesianIndex(0, 1)], CartesianIndices(body)
    )
    cell = inside(edge)
    for (n, is_body) in ((cld(length(cell), 2), true), (cld(length(cell), 2) - 1, false))
        core.tm[cell] .= 3
        core.tm[cell[1:n]] .= 1
        share, held = Erebus.rock_cells(core, coords)
        @test isapprox(share[edge], n / length(cell); rtol=1.0e-12)
        @test held[edge] == is_body
    end
    core.tm[cell] .= 1
    # Air that the body encloses has no way out
    core.tm[inside(centre)] .= 3
    share, held = Erebus.rock_cells(core, coords)
    @test held[centre] && isapprox(share[centre], 1.0; rtol=1.0e-12)
    # A channel to the surface opens the cell
    for j in 2:centre[2]
        core.tm[inside(CartesianIndex(centre[1], j))] .= 3
    end
    share, held = Erebus.rock_cells(core, coords)
    @test !held[centre] && iszero(share[centre])
    @test held[centre + CartesianIndex(0, 1)]
end

@testset "Water flows between rock cells through rock alone" begin
    (; state, coords) = DSV.sphere_state(17; shift=(0.3, 0.1))
    g, core, acc = state.grids, state.markers.core, state.accumulators
    rock_m = core.tm .< 3
    rock, air = extrema(core.etafluidcur_inv_kphim)
    @test all(isapprox.(core.etafluidcur_inv_kphim[rock_m], rock; rtol=1.0e-12))
    @test air > 1.0e8 * rock
    _, body = Erebus.rock_cells(core, coords)
    circle = hypot.(coords.xp' .- acc.xcenter, coords.yp .- acc.ycenter) .<= acc.rplanet
    @test count(body .!= circle) < 0.05 * count(circle)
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
    # The error is of first order in the cells per radius
    @test isapprox(run.centre, 1.0; atol=0.1 * DSV.R_PLANET / run.radius)
end

@testset "Water at rest under its own weight stays in the pores" begin
    # Water of 1000 kg/m^3 under the gravity g = a r weighs a (R^2 - r^2) / 2 per area and density
    R = DSV.R_PLANET
    @test isapprox(DSV.weight_of_water(0.0), 500.0 * DSV.GRAVITY_SLOPE * R^2; rtol=1.0e-12)
    @test iszero(DSV.weight_of_water(R))
    for shift in ((0.0, 0.0), (0.25, 0.25), (0.5, 0.5))
        rest = DSV.resting_water(33; shift)
        @test rest.converged && rest.vents > 50
        @test isapprox(rest.surface, 1.0; atol=2.0e-3)
        # Only a cell whose centre lies above the surface gives a little water
        @test rest.outflow < 1.0e-6
        @test abs(rest.loss) < 1.0e-6
    end
end

@testset "Data of the figure of the drained sphere" begin
    include(joinpath(@__DIR__, "..", "scripts", "export_validation_drained_sphere_data.jl"))
    table(path) = [parse.(Float64, split(l, ",")) for l in readlines(path)[2:end]]
    mktempdir() do dir
        @test_throws ArgumentError write_columns(
            joinpath(dir, "a.csv"), ["a", "b"], [[1.0], [1.0, 2.0]]
        )
        export_drained_sphere(dir; grids=(17,), shifts=(0.0, 0.5), sunk=1)
        names = ["exact_excess", "exact_share", "profile_17", "shares", "sunk"]
        @test sort(readdir(dir)) == names .* ".csv"
        shares, exact = table(joinpath(dir, "shares.csv")), table(joinpath(dir, "sunk.csv"))
        @test length(shares) == DSV.STEPS && all(r -> length(r) == 3, shares)
        # The time runs to 5, and the exact share of the smaller sphere is the larger one
        @test isapprox(last(shares)[1], 5.0; rtol=1.0e-12)
        @test isapprox(last(shares)[2], DSV.exact_share(5.0); atol=0.02)
        @test DSV.exact_share(5.0) < last(exact)[3] < 1.0
        excess = table(joinpath(dir, "profile_17.csv"))
        @test isapprox(first(excess)[2], 1.0; atol=0.2) && last(excess)[2] < 0.3
        @test isapprox(
            first(table(joinpath(dir, "exact_excess.csv")))[2], 1.0; rtol=1.0e-12
        )
    end
end
