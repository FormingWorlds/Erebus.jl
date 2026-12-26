#!/usr/bin/env julia
# Compute the cases of the page on rock with metal and write 1 CSV file per curve.
# Usage: julia --project=. scripts/export_validation_rock_with_metal_data.jl <out_dir> [part ...]
# Parts: mixing, minerals, shares, hydration, heat, sphere, fall. Without a part, all are written.

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_with_metal.jl"))
const RWM = RockWithMetalValidation

"""
    write_rows(path, header, rows) -> Nothing

Write `rows`, an iterator of tuples of numbers and text, below `header` as comma-separated values.
"""
function write_rows(path, header, rows)::Nothing
    text(v) = v isa Real ? @sprintf("%.10g", v) : string(v)
    open(path, "w") do io
        println(io, header)
        return foreach(row -> println(io, join(text.(row), ",")), rows)
    end
    return nothing
end

rule(mode) = (a, b, x) -> metal_blended_conductivity(a, b, x; mode)

"""Conductivity against the metal share, with the bounds of an isotropic mixture."""
function mixing(dir)
    a, b = RWM.HENKE_K_SILICATE, RWM.HENKE_K_METAL
    rows = map(range(0.0, 1.0; length=101)) do x
        low, high =
            0.0 < x < 1.0 ? RWM.hashin_shtrikman(a, b, x) : (x < 0.5 ? (a, a) : (b, b))
        k = (rule(m)(a, b, x) for m in (:bruggeman, :arithmetic, :geometric))
        return (100 * x, k..., low, high)
    end
    write_rows(
        joinpath(dir, "mixing.csv"), "metal_pct,erebus,parallel,geometric,low,high", rows
    )
    numerical = [RWM.HENKE_NUMERICAL; NaN; NaN]
    points = zip(100 .* RWM.HENKE_SHARE, RWM.HENKE_RULE, numerical)
    return write_rows(
        joinpath(dir, "mixing_points.csv"), "metal_pct,rule,numerical", points
    )
end

"""Conductivity of chondrites from their minerals, with and without pores."""
function minerals(dir)
    rows, points = [], []
    for class in (:H, :L)
        (; k, f) = RWM.HENKE_ROCK[class]
        share = collect(f ./ sum(f))
        silicate = RWM.bruggeman(k[1:5], share[1:5] ./ sum(share[1:5]))
        for phi in range(0.0, 0.3; length=61)
            solid_first = RWM.conductivity_of_minerals(
                rule(:bruggeman), k, f; k_pores=RWM.HENKE_K_PORES, phi
            )
            at_once = RWM.bruggeman((k..., RWM.HENKE_K_PORES), [share .* (1 - phi); phi])
            # The same rock with the metal mixed in last
            metal = (1 - phi) * share[6]
            porous = Erebus.ktotal(silicate, RWM.HENKE_K_PORES, phi / (1 - metal))
            pores_first = rule(:bruggeman)(porous, k[6], metal)
            push!(rows, (class, 100 * phi, solid_first, at_once, pores_first))
        end
        for (phi, value) in zip(RWM.HENKE_POROSITY, RWM.HENKE_ROCK_NUMERICAL[class])
            push!(points, (class, 100 * phi, value))
        end
    end
    write_rows(
        joinpath(dir, "order.csv"),
        "class,porosity_pct,solid_first,at_once,pores_first",
        rows,
    )
    write_rows(joinpath(dir, "order_points.csv"), "class,porosity_pct,numerical", points)

    rows, stones = [], [(s[2], s[3], s[4], s[1]) for s in RWM.YOMOGIDA_STONES]
    for class in (:H, :L)
        (; k, f) = RWM.HENKE_ROCK[class]
        rock(mode) = RWM.conductivity_of_minerals(rule(mode), k, f)
        shares = RWM.volume_shares(RWM.YOMOGIDA_WEIGHT[class], RWM.YOMOGIDA_DENSITY[class])
        calculated = (
            RWM.YOMOGIDA_ROCK[class],
            RWM.conductivity_of_minerals(rule(:bruggeman), RWM.YOMOGIDA_K, shares),
        )
        push!(
            rows,
            (
                class,
                RWM.HENKE_STONES...,
                rock(:bruggeman),
                rock(:arithmetic),
                calculated...,
            ),
        )
    end
    write_rows(
        joinpath(dir, "chondrites.csv"),
        "class,fit,error,erebus,parallel,yomogida,erebus_yomogida",
        rows,
    )
    return write_rows(joinpath(dir, "stones.csv"), "class,porosity_pct,k,name", stones)
end

"""Shares of the parts and the density of rock against its porosity and hydration."""
function shares(dir)
    function row(X, phi)
        p = RWM.parts(0.2, X, phi)
        r = RWM.marker_properties(0.2, X, phi, 400.0)
        by_hand = (p.mass + p.pores * 1000.0) / p.total
        percent = 100 .* (p.silicate, p.metal, p.pores) ./ p.total
        # The wrong rule counts the metal as a share of the rock with its pores
        silicate = (RWM.M_DRY + X * RWM.M_WATER) / RWM.solid_volume(X)
        wrong = 0.2 * RWM.RHO_METAL + 0.8 * ((1 - phi) * silicate + phi * 1000.0)
        return (100 * X, 100 * phi, percent..., by_hand, r.rho, wrong)
    end
    header = "hydrated_pct,porosity_pct,silicate,metal,pores,density,erebus,wrong"
    write_rows(
        joinpath(dir, "shares_porosity.csv"),
        header,
        row(0.0, max(p, 1.0e-6)) for p in 0.0:0.02:0.6
    )
    return write_rows(
        joinpath(dir, "shares_hydration.csv"), header, row(X, 0.2) for X in 0.0:0.05:1.0
    )
end

"""Bound water and porosity of 1 parcel in closed boxes with rising reaction times."""
function hydration(dir)
    x, phi0 = 0.2, 0.0
    dry = RWM.parts(x, 0.0, 0.0)
    pores = 2.0 * dry.n * RWM.V_WATER
    phi0 = pores / (1.0 + pores)
    exact = map(range(0.0, 1.0; length=101)) do X
        left = pores - dry.n * X * RWM.V_WATER
        porosity(solid) = 100 * left / (left + solid)
        bound = dry.n * X * RWM.M_WATER
        solid = RWM.parts(x, X, 0.0).solid
        # Wrong rules: the metal takes up water as silicate does; the metal has no volume
        return (100 * X, bound, bound / (1 - x), porosity(solid), porosity(solid - x))
    end
    write_rows(
        joinpath(dir, "hydration_exact.csv"),
        "hydrated_pct,bound,bound_wrong,porosity_pct,porosity_wrong_pct",
        exact,
    )
    points = map((
        0.05, 0.055, 0.06, 0.065, 0.07, 0.075, 0.08, 0.085, 0.09, 0.1, 1.0
    )) do steps
        r = RWM.react_parcel(x, 0.0, phi0, 400.0; dt=steps * 1.0e11)
        # The water that left the pores, per volume of the parcel at the end
        V1 = 1.0 / ((1.0 - r.phi) / RWM.parts(x, r.X, 0.0).solid)
        return (100 * r.X, -r.water * V1 * 1000.0, 100 * r.phi)
    end
    return write_rows(
        joinpath(dir, "hydration_erebus.csv"), "hydrated_pct,bound,porosity_pct", points
    )
end

"""Decay heat against the hydration, and temperature of rock whose metal melts."""
function heat(dir)
    q = RWM.decay_heat(RWM.SPHERE.start_yr * RWM.YEAR_S, RWM.YEAR_S)
    hs, hm, none = [q.silicate, q.silicate, 0.0], [q.metal, q.metal, 0.0], zeros(3)
    rows = map(0.0:0.05:1.0) do X
        p = RWM.parts(0.2, X, 0.2)
        function source(a, b)
            return RWM.marker_properties(
                0.2, X, 0.2, 400.0; hrsolid=a, hrmetalm=b, reaction_active=true
            ).hr
        end
        exact = (0.8 * q.silicate, 0.2 * q.metal) ./ p.total
        return (100 * X, exact..., source(hs, none), source(none, hm))
    end
    write_rows(
        joinpath(dir, "decay_heat.csv"), "hydrated_pct,al,fe,al_erebus,fe_erebus", rows
    )
    r = RWM.melting_metal()
    write_rows(joinpath(dir, "melting_erebus.csv"), "heat,T", zip(r.Q, r.T))
    T = range(first(r.T), last(r.T); length=400)
    # The wrong rule counts the metal as a share of the rock with its pores
    solid(t) = RWM.heat_of_rock(t; phi=0.0)
    fused(t) = solid(t) - RWM.heat_of_rock(t; x=0.2, phi=0.0, latent=0.0)
    wrong(t) = RWM.heat_of_rock(t) + 0.2 * fused(t)
    return write_rows(
        joinpath(dir, "melting_exact.csv"),
        "T,heat,wrong",
        zip(T, RWM.heat_of_rock.(T), wrong.(T)),
    )
end

"""Temperature of a heated sphere on 2 grids and from the 1-D model."""
function sphere(dir)
    steps = (4, 20, 40)
    exact = RWM.heated_sphere(steps)
    parallel(k, f) = sum(k .* f)
    wrong = RWM.heated_sphere(steps; conductivity=parallel)
    header = "r_km,T_first,T_second,T_third"
    table(name, r, T) = write_rows(
        joinpath(dir, name), header, ((r[i] / 1000.0, T[i, :]...) for i in eachindex(r))
    )
    table("sphere_exact.csv", exact.r, exact.T)
    table("sphere_parallel.csv", wrong.r, wrong.T)
    rows = []
    for Nx in (33, 65, 129)
        s = RWM.run_sphere(Nx, steps)
        table("sphere_nx$Nx.csv", s.r, s.T)
        reference = RWM.on_radii(exact, s.r)
        rise = maximum(reference; dims=1) .- RWM.SPHERE.T
        peak = (maximum(s.T; dims=1) .- maximum(reference; dims=1)) ./ rise
        profile = sqrt.(sum(abs2, s.T .- reference; dims=1) ./ length(s.r)) ./ rise
        push!(rows, (Nx, 100 .* peak..., 100 .* profile...))
    end
    return write_rows(
        joinpath(dir, "sphere_error.csv"), "nx,peak_1,peak_2,peak_3,rms_1,rms_2,rms_3", rows
    )
end

"""Metal inside each radius before and after its fall, and the heat of the fall."""
function fall(dir)
    rows = []
    for Nx in (33, 65, 129)
        f = RWM.falling_metal(; Nx)
        push!(rows, (Nx, f.heat, f.fall, 100 * f.moved, f.after[end] / f.before[end] - 1))
        Nx == 65 && write_rows(
            joinpath(dir, "fall_metal.csv"),
            "r_km,before_pct,after_pct",
            zip(
                f.r ./ 1000.0,
                100 .* f.before ./ f.before[end],
                100 .* f.after ./ f.before[end],
            ),
        )
    end
    return write_rows(
        joinpath(dir, "fall_heat.csv"), "nx,heat,fall,moved_pct,metal_error", rows
    )
end

const PARTS = (; mixing, minerals, shares, hydration, heat, sphere, fall)

"""
    main(args) -> Nothing

Write the CSV files of the parts in `args[2:end]`, or of all parts, to the folder `args[1]`.

# Raises
- `ErrorException`: Without a folder.
- `KeyError`: For an unknown part.
"""
function main(args)::Nothing
    isempty(args) && error("usage: <out_dir> [part ...]")
    dir = mkpath(args[1])
    names = length(args) > 1 ? Symbol.(args[2:end]) : keys(PARTS)
    for name in names
        t = @elapsed PARTS[name](dir)
        @printf("%s: %.0f s\n", name, t)
        flush(stdout)
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
