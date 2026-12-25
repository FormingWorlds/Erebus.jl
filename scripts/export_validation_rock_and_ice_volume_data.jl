#!/usr/bin/env julia
# Run rock that dries in closed pores and rock with ice that the vents drain, and write CSV files.
# Usage: julia --project=. scripts/export_validation_rock_and_ice_volume_data.jl <out_dir>

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_and_ice_volume.jl"))
const RIV = RockAndIceVolumeValidation

"""
    main(args) -> Nothing

Write `drying_exact.csv`, `drying_erebus.csv`, `ice_exact.csv` and `ice_erebus.csv`.

The drying files hold the share of the bound water that the rock freed [%] and the growth of the
rock with its pores [%]; the exact file also holds the growth for a solid that loses the mass of
the water at a constant density. The ice files hold the start temperature [K] and the share of the
pore water that stays as ice after the vents took all liquid water [%].

# Arguments
- `args`: Command line, which holds the output directory only.

# Raises
- `ErrorException`: If the command line does not hold exactly 1 directory.
"""
function main(args)::Nothing
    length(args) == 1 || error("usage: <out_dir>")
    dir = mkpath(args[1])
    X0, phi0 = 1.0, 0.05
    # The solid keeps the density of hydrated rock and loses only the mass of the water
    heavy(X) = RIV.solid_volume(X0) * (1.0 - (X0 - X) * 0.018015 / 0.138015)
    open(joinpath(dir, "drying_exact.csv"), "w") do io
        println(io, "freed_pct,growth_pct,constant_density_pct")
        for X in range(1.0, 0.0; length=101)
            exact = RIV.closed_rock_growth(X, X0, phi0)
            wrong = RIV.closed_rock_growth(X, X0, phi0; solid=heavy)
            @printf(io, "%.4f,%.6f,%.6f\n", 100 * (1 - X), 100 * exact, 100 * wrong)
        end
    end
    r = RIV.drying_rock(; X0, phi0)
    open(joinpath(dir, "drying_erebus.csv"), "w") do io
        println(io, "freed_pct,growth_pct")
        for (X, growth) in zip(r.X, r.growth)
            @printf(io, "%.4f,%.6f\n", 100 * (1 - X), 100 * growth)
        end
    end
    open(joinpath(dir, "ice_exact.csv"), "w") do io
        println(io, "T_start_K,left_pct")
        for T in range(271.0, 277.0; length=601)
            @printf(io, "%.4f,%.6f\n", T, 100 * RIV.ice_left(T))
        end
    end
    open(joinpath(dir, "ice_erebus.csv"), "w") do io
        println(io, "T_start_K,left_pct")
        for T in (
            271.5, 272.5, 273.25, 273.5, 273.75, 274.0, 274.25, 274.5, 274.75, 275.5, 276.5
        )
            @printf(io, "%.4f,%.6f\n", T, 100 * RIV.drained_rock(T).left)
        end
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
