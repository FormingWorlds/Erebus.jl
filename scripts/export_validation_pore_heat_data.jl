#!/usr/bin/env julia
# Run the cases of the page on ice and water in the pores and write their results as CSV.
# Usage: julia --project=. scripts/export_validation_pore_heat_data.jl <out_dir> [part ...]
# Parts: values, cycle, onset, sphere_1d, sphere:<nodes>, reaction_1d, reaction:<nodes>:<setting>

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_ice_melting.jl"))
include(joinpath(@__DIR__, "..", "benchmarks", "validation_pore_heat.jl"))
const PHV = PoreHeatValidation

const FILLING = Erebus.PoreFilling(273.0, 2.0, 1000.0, 1000.0)
const CONSTANT = (1.0e6, 50.0)
const SPHERE = (; porosity=0.5238, start_yr=2.5e6, years=6.0e6)

"Write `columns`, a named tuple of vectors, to `<dir>/<name>.csv`"
function write_csv(dir, name, columns)
    open(joinpath(dir, "$name.csv"), "w") do io
        println(io, join(keys(columns), ","))
        for row in zip(values(columns)...)
            println(io, join((@sprintf("%.8g", x) for x in row), ","))
        end
    end
    return nothing
end

"Conductivity [W/(m K)] and heat capacity [J/(kg K)] of the pores, and the reference values"
function write_values(dir)
    T = collect(100.0:1.0:700.0)
    k = Erebus.pore_conductivity.(Ref(FILLING), T)
    write_csv(dir, "values", (; T_K=T, k, cp=FILLING.(T) ./ 1000.0))
    ice = first.(PHV.ICE_CP)
    fits = [sum(PHV.ice_conductivity_fits(x)) / 2 for x in ice]
    write_csv(dir, "values_ice", (; T_K=ice, k=fits, cp=last.(PHV.ICE_CP)))
    water = PHV.WATER
    return write_csv(
        dir,
        "values_water",
        (; T_K=[w.T for w in water], k=[w.k for w in water], cp=[w.cp for w in water]),
    )
end

"Temperature [K] of the closed box against its heat [MJ/m^3], for steps of 10 and of 1 K"
function write_cycle(dir)
    for (name, step, salt) in
        (("cycle_10", 10.0, 0.0), ("cycle_1", 1.0, 0.0), ("brine", 1.0, 0.2))
        r = PHV.heating_cycle(; T_step=step, salt)
        given = [min(n, 2 * r.steps - n) * r.supplied / r.steps for n in 1:(2 * r.steps)]
        columns = (; n=1:(2 * r.steps), heat=given ./ 1.0e6, T_K=r.T, exact_K=r.T_exact)
        write_csv(dir, name, columns)
    end
end

"Largest speed of the water in the closed square, below, at and above the threshold"
function write_onset(dir)
    runs = [PHV.onset_of_flow(; rayleigh=x * 4.0 * pi^2) for x in (0.9, 1.0, 1.1)]
    speed(r) = r.speed ./ r.speed[1]
    a, b, c = runs
    return write_csv(
        dir, "onset", (; time=a.time, below=speed(a), at=speed(b), above=speed(c))
    )
end

"Temperature [K] of the body without reaction in the model with 1 dimension"
function write_sphere_1d(dir)
    r = PHV.sphere_1d(FILLING; SPHERE..., radius=50.0e3)
    return write_csv(dir, "sphere_1d", (; r.t_yr, r.centre, r.half))
end

"Temperature [K] of the same body in Erebus with `Nx` nodes per side"
function write_sphere(dir, Nx)
    r = PHV.sphere_2d(; SPHERE..., Nx, dt_yr=1.0e4)
    return write_csv(dir, "sphere_$Nx", (; r.t_yr, r.centre, r.half))
end

"Highest temperature [K] of the body that binds water, in the model with 1 dimension"
function write_reaction_1d(dir)
    for (name, filling) in (("temperature", FILLING), ("constant", CONSTANT))
        r = PHV.reacting_sphere_1d(filling)
        write_csv(dir, "reaction_1d_$name", (; r.t_yr, r.peak))
        println(name, " 1-D: peak ", r.T_peak, " K at ", r.t_peak, " yr, bound ", r.bound)
    end
end

"Highest temperature [K] of the same body in Erebus with `Nx` nodes per side"
function write_reaction(dir, Nx, setting)
    r = PHV.reacting_sphere_2d(; Nx, pore_properties=Symbol(setting))
    write_csv(dir, "reaction_$(Nx)_$setting", (; r.t_yr, r.peak))
    return println(
        "$setting, $Nx nodes: peak $(r.T_peak) K at $(r.t_peak) yr, bound $(r.bound), ",
        "$(r.steps) steps, $(r.wall) s",
    )
end

"""
    main(args) -> Nothing

Write the CSV files of the parts named on the command line, or of all parts.

# Arguments
- `args`: Command line with the output directory and the names of the parts.

# Raises
- `ErrorException`: If the directory is missing or a part is not known.
"""
function main(args)::Nothing
    isempty(args) && error("usage: <out_dir> [part ...]")
    dir = mkpath(args[1])
    default = ["values", "cycle", "onset", "sphere_1d", "reaction_1d"]
    append!(default, ["sphere:$n" for n in (33, 65, 129)])
    append!(
        default, ["reaction:$n:$s" for n in (33, 65) for s in ("temperature", "constant")]
    )
    for part in (length(args) > 1 ? args[2:end] : default)
        name, options... = split(part, ':')
        if name == "sphere"
            write_sphere(dir, parse(Int, options[1]))
        elseif name == "reaction"
            write_reaction(dir, parse(Int, options[1]), options[2])
        else
            parts = Dict(
                "values" => write_values,
                "cycle" => write_cycle,
                "onset" => write_onset,
                "sphere_1d" => write_sphere_1d,
                "reaction_1d" => write_reaction_1d,
            )
            haskey(parts, name) || error("unknown part $part")
            parts[name](dir)
        end
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
