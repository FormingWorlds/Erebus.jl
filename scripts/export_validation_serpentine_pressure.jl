#!/usr/bin/env julia
# Read 40 pairs of shifts in marker spacings from standard input.
# Write overburden profiles and fractional errors for spheres of radius 50 km.

using Erebus

let dir = only(ARGS)
    shifts = [parse.(Float64, split(line)) for line in eachline(stdin)]
    length(shifts) == 40 && all(s -> length(s)==2 && all(x -> 0 <= x < 1, s), shifts) ||
        throw(ArgumentError("Supply 40 pairs of shifts between 0 and 1"))
    fixed = [(0.0, 0.0), (0.5, 0.0), (0.0, 0.5), (0.5, 0.5)]
    R = 50000.0
    a = R/2
    rho = 3000.0
    surface = 1000.0
    mkpath(dir)
    open(joinpath(dir, "pressure_errors.csv"), "w") do errors
        open(joinpath(dir, "profiles.csv"), "w") do profiles
            println(errors, "nodes,core_kg_m3,sample,x,y,centre,half")
            println(profiles, "nodes,core_kg_m3,r_m,exact_Pa,model_Pa")
            for n in (33, 65, 129, 257, 513)
                coords = GridCoordinates(n, n)
                x = repeat(coords.xxm; inner=length(coords.yym))
                y = repeat(coords.yym; outer=length(coords.xxm))
                for core in (rho, 7000.0)
                    # Integrate the weight of the mantle, including the excess mass
                    # inside the core, then add the weight of any core above r.
                    radii = range(0.0, R; length=201)
                    b = max.(a, radii)
                    mantle = @. rho * (rho*(R^2-b^2)/2 + (core-rho)*a^3*(1/b-1/R))
                    exact = @. 4pi*6.67430e-11/3*(mantle + core^2*max(0.0, a^2-radii^2)/2)
                    for (sample, positions) in
                        (("fixed", fixed), ("random", shifts[1:(n == 513 ? 16 : 40)]))
                        for (sx, sy) in positions
                            xc = coords.xcenter + sx*coords.dxm
                            yc = coords.ycenter + sy*coords.dym
                            radius = hypot.(x .- xc, y .- yc)
                            profile = Erebus.rock_pressure_profile(
                                x,
                                y,
                                ifelse.(radius .<= a, core, rho),
                                ifelse.(radius .<= R, 1, 3),
                                coords;
                                rplanet=R,
                                psurface=surface,
                                xcenter=xc,
                                ycenter=yc,
                            )
                            measured =
                                Erebus.rock_pressure_at.(Ref(profile), radii) .- surface
                            centre = first(measured)/first(exact)-1
                            half = measured[101]/exact[101]-1
                            println(
                                errors, join((n, core, sample, sx, sy, centre, half), ',')
                            )
                            if iszero(sx) && iszero(sy)
                                for (r, ref, p) in zip(radii, exact, measured)
                                    println(profiles, join((n, core, r, ref, p), ','))
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end
