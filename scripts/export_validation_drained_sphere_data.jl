#!/usr/bin/env julia
# Run the drained sphere and write the data of its figure as CSV.
# Usage: julia --project=. scripts/export_validation_drained_sphere_data.jl <out_dir>

using Erebus

isdefined(@__MODULE__, :DrainedSphereValidation) ||
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_drained_sphere.jl"))

"""
    write_columns(path, header, columns)

Write columns of equal length to a CSV file.

# Arguments
- `path`: file to write
- `header`: names of the columns
- `columns`: values of the columns

# Throws
- `ArgumentError`: if the names or the lengths of the columns do not fit
"""
function write_columns(path, header, columns)
    length(header) == length(columns) && allequal(length.(columns)) ||
        throw(ArgumentError("each name needs 1 column, all of the same length"))
    open(path, "w") do io
        println(io, join(header, ","))
        return foreach(row -> println(io, join(row, ",")), zip(columns...))
    end
    return nothing
end

"""
    export_drained_sphere(dir; grids=(33, 65), shifts=(0.0, 0.25, 0.5), sunk=2) -> String

Write the vented shares and the pressure profiles of the drained sphere to `dir`.

# Arguments
- `dir`: folder for the files, created when missing
- `grids`: numbers of basic nodes per side of the profiles; the shares take the first one
- `shifts`: places of the centre in a cell, in cells along x and y
- `sunk`: depth of the surface below the radius of the run [cells]

# Returns
- `String`: `dir`, with `exact_share.csv` and `exact_excess.csv` (exact solutions), `shares.csv`
  (share after each step, 1 column per place of the centre), `sunk.csv` (share for a surface that
  sank, with its exact solution) and `profile_<N>.csv`. The excess pressure is in units of its
  exact value at the centre, `eta s R^2 / (6 k)`.
"""
function export_drained_sphere(dir; grids=(33, 65), shifts=(0.0, 0.25, 0.5), sunk=2)
    M = DrainedSphereValidation
    mkpath(dir)
    centre = M.exact_excess(0.0)
    tau = M.STEP .* (1:(M.STEPS))
    fine = range(0.02, last(tau); length=300)
    x = range(0.0, 1.0; length=200)
    write_columns(
        joinpath(dir, "exact_share.csv"), ["tau", "share"], [fine, M.exact_share.(fine)]
    )
    write_columns(
        joinpath(dir, "exact_excess.csv"),
        ["x", "excess"],
        [x, M.exact_excess.(x .* M.R_PLANET) ./ centre],
    )
    runs = [M.drained_sphere(first(grids); shift=(s, s), phimin=M.PHI) for s in shifts]
    write_columns(
        joinpath(dir, "shares.csv"),
        ["tau"; ["share_$i" for i in eachindex(shifts)]],
        [tau, (r.shares for r in runs)...],
    )
    low = M.drained_sphere(first(grids); sunk, phimin=M.PHI)
    exact = M.exact_share.(tau .* (M.R_PLANET / low.radius)^2)
    write_columns(
        joinpath(dir, "sunk.csv"), ["tau", "share", "exact"], [tau, low.shares, exact]
    )
    for N in grids
        run = M.drained_sphere(N; phimin=M.PHI)
        order = sortperm(run.r)
        write_columns(
            joinpath(dir, "profile_$N.csv"),
            ["x", "excess"],
            [run.r[order] ./ M.R_PLANET, run.excess[order] ./ centre],
        )
    end
    return dir
end

if abspath(PROGRAM_FILE) == @__FILE__()
    length(ARGS) == 1 || error("usage: <out_dir>")
    println(export_drained_sphere(ARGS[1]))
end
