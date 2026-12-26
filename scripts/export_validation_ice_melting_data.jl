#!/usr/bin/env julia
# Run the melting front of the ice melting case and write its profile and its error as CSV.
# Usage: julia --project=. scripts/export_validation_ice_melting_data.jl <out_dir>

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_melting.jl"))
const IMV = IceMeltingValidation

"""
    main(args) -> Nothing

Write `front_profile.csv` and `front_error.csv` to the directory of the command line.

The profile holds the distance from the middle of the box [km], the exact temperature at the
start and at the end and the temperature of Erebus at the end [K], from the run with 80 steps.
The error file holds the number of steps, and the distance between the front of Erebus and the
exact front [m] for rock at rest and for rock that moves 2.5 km.

# Arguments
- `args`: Command line, which holds the output directory only.

# Raises
- `ErrorException`: If the command line does not hold exactly 1 directory.
"""
function main(args)::Nothing
    length(args) == 1 || error("usage: <out_dir>")
    mkpath(args[1])
    exact = IMV.front_solution()
    profile = nothing
    open(joinpath(args[1], "front_error.csv"), "w") do io
        println(io, "steps,error_m,error_moving_m")
        for steps in (5, 10, 20, 40, 80)
            still = IMV.melting_front(; steps)
            moving = IMV.melting_front(; steps, shift=2.5e3)
            steps == 80 && (profile = still)
            @printf(
                io,
                "%d,%.4f,%.4f\n",
                steps,
                still.position - still.exact,
                moving.position - moving.exact
            )
        end
    end
    open(joinpath(args[1], "front_profile.csv"), "w") do io
        println(io, "x_km,T_start_K,T_exact_K,T_erebus_K")
        for (x, T, T_exact) in zip(profile.x, profile.T, profile.T_exact)
            T_start = exact.T(x, IMV.FRONT_START)
            @printf(io, "%.6f,%.6f,%.6f,%.6f\n", x / 1.0e3, T_start, T_exact, T)
        end
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
