#!/usr/bin/env julia
# Run spheres of 20 km with 4 rocks of iron and FeS, in 2-D and with the 1-D reference model, and
# write the CSV files of the figure "core" and the rows of its table (table.md) of the page on iron
# and FeS in the rock. The default is Nx=65 and all rocks of ROCKS.
# Usage: julia --project=. scripts/run_validation_metal_mix.jl <out_dir> [Nx] [iron+FeS ...]

using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "metal_mix_sphere_2d.jl"))
using .MetalMixSphere2D: K_METAL_REF, REF, run_sphere

# Free iron, FeS and FeO of the dry rock [wt%]; `profile` marks the rock of panels (b) and (c)
const ROCKS = (
    (; iron=0.0, sulfide=16.0, FeO=13.0, profile=false),
    (; iron=6.0, sulfide=12.0, FeO=10.0, profile=false),
    (; iron=12.0, sulfide=8.0, FeO=7.0, profile=true),
    (; iron=18.0, sulfide=3.0, FeO=4.0, profile=false),
)

# Limits at 65 nodes: core radius [cells], and time of half of the last radius [yr]
const RADIUS_LIMIT, TIME_LIMIT = 1.25, 4.0e4

"Name of the files of `rock`."
name(rock) = @sprintf("%.0f_%.0f", rock.iron, rock.sulfide)

"""
    write_columns(path, columns) -> Nothing

Write the vectors of the named tuple `columns` as comma-separated values, with 6 digits.
"""
function write_columns(path, columns)::Nothing
    open(path, "w") do io
        println(io, join(keys(columns), ","))
        for row in zip(columns...)
            println(io, join((@sprintf("%.6g", v) for v in row), ","))
        end
    end
    return nothing
end

"""
    reference(rock) -> NamedTuple

The 1-D model of the sphere with 400 shells and steps of 5 000 yr.
"""
function reference(rock)
    return REF.solve_metal_mix_sphere(;
        rock.iron,
        rock.sulfide,
        R_p=REF.CF.R_PLANET_PERC,
        phi_init=REF.CF.PHI_INIT_CASE,
        t_form_yr=REF.CF.T_FORM_YR_PERC,
        t_end_yr=1.2e6,
        dt_yr=5.0e3,
        Nr=400,
        k_metal_ref=K_METAL_REF,
    )
end

"""
    run_rock(dir, rock, Nx) -> Nothing

Run `rock` in 1-D and in 2-D, write both core histories and, for the rock of panels (b) and (c),
both profiles, add the row of the table, and print the differences.
"""
function run_rock(dir, rock, Nx)::Nothing
    ref = reference(rock)
    run = run_sphere(rock, mktempdir(); Nx)
    sulfur(iron, sulfide) =
        100.0 * REF.S_FES * sulfide * REF.RHO_FES /
        max(sulfide * REF.RHO_FES + iron * REF.RHO_FE, eps())
    write_columns(
        joinpath(dir, "core_1d_$(name(rock)).csv"),
        (;
            time_myr=eachindex(ref.rcore_hist) .* (ref.dt_yr * 1.0e-6),
            rcore_km=ref.rcore_hist ./ 1000.0,
            mass_kg=ref.core_mass_hist,
            sulfur_pct=100.0 .* ref.core_sulfur,
        ),
    )
    write_columns(
        joinpath(dir, "core_2d_$(name(rock)).csv"),
        (;
            time_myr=[c.time_yr * 1.0e-6 for c in run.core],
            rcore_km=[c.rcore / 1000.0 for c in run.core],
            mass_kg=[c.mass for c in run.core],
            sulfur_pct=[100.0 * c.w_S for c in run.core],
        ),
    )
    if rock.profile
        write_columns(
            joinpath(dir, "profile_1d_$(name(rock)).csv"),
            (;
                r_km=ref.r ./ 1000.0,
                metal_pct=100.0 .* ref.share,
                sulfur_pct=sulfur.(ref.iron, ref.sulfide),
            ),
        )
        p = run.profile
        write_columns(
            joinpath(dir, "profile_2d_$(name(rock)).csv"),
            (; r_km=p.r ./ 1000.0, metal_pct=100.0 .* p.share, sulfur_pct=100.0 .* p.w_S),
        )
    end
    open(
        io -> println(io, table_row(rock, ref, last(run.core))),
        joinpath(dir, "table.md"),
        "a",
    )
    iszero(last(run.core).rcore) && iszero(last(ref.rcore_hist)) && return nothing
    cells = (last(run.core).rcore - last(ref.rcore_hist)) / run.cell
    half(time, rcore) = time[findfirst(>=(0.5 * last(rcore)), rcore)]
    years =
        half(run.time_yr, run.rcore) -
        half(eachindex(ref.rcore_hist) .* ref.dt_yr, ref.rcore_hist)
    @printf(
        "%s Nx=%d: radius %.2f cells, half radius %.0f yr\n", name(rock), Nx, cells, years
    )
    Nx < 65 ||
        (abs(cells) <= RADIUS_LIMIT && abs(years) <= TIME_LIMIT) ||
        error("$(name(rock)): the core differs from the 1-D model by more than the limits")
    return nothing
end

"""
    table_row(rock, ref, core) -> String

Row of the table of the page: radius, mass and sulfur of the core, 1-D model and Erebus.
"""
function table_row(rock, ref, core)
    models = (
        (;
            rcore=last(ref.rcore_hist),
            mass=last(ref.core_mass_hist),
            w_S=last(ref.core_sulfur),
        ),
        core,
    )
    cells = [@sprintf("\$%.0f + %.0f\$ %%", rock.iron, rock.sulfide)]
    for (field, write) in (
        (:rcore, r -> @sprintf("\$%.2f\$ km", r / 1000.0)),
        (:mass, m -> @sprintf("\$%.2f \\times 10^{15}\$ kg", m / 1.0e15)),
        (:w_S, w -> @sprintf("\$%.1f\$ %%", 100.0 * w)),
    )
        for model in models
            none = field === :rcore ? "no core" : ""
            push!(cells, iszero(model.rcore) ? none : write(getfield(model, field)))
        end
    end
    return "| " * join(cells, " | ") * " |"
end

"Run the rocks that `args` names, see the usage above."
function main(args)
    isempty(args) &&
        error("usage: run_validation_metal_mix.jl <out_dir> [Nx] [iron+FeS ...]")
    dir = mkpath(args[1])
    rm(joinpath(dir, "table.md"); force=true)
    Nx = length(args) > 1 ? parse(Int, args[2]) : 65
    wanted = replace.(args[3:end], "+" => "_")
    rocks = [rock for rock in ROCKS if isempty(wanted) || name(rock) in wanted]
    foreach(rock -> run_rock(dir, rock, Nx), rocks)
    return nothing
end

main(ARGS)
