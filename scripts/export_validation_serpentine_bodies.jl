#!/usr/bin/env julia
# Export the histories of wet spheres that lose water from their rock.
# Arguments: the folder for the CSV files, then any of the parts model:<law>, drained:<law>,
# contracted:<law>, closed:<nodes>:<law> and growth:<nodes>:<full|half>, with the law default or
# mineral.
# Every call also writes the measures of all histories in the folder.

using Erebus

for name in ("ice_melting", "pore_heat", "serpentine_bodies")
    include(joinpath(@__DIR__, "..", "benchmarks", "validation_$name.jl"))
end
using .SerpentineBodies: body_1d, body_config, body_measures, sample_body

const FIELDS = "t_Myr,peak_K,wet,radius_m,dt_yr"
const LAWS = ("default", "mineral")
# Name of the file and options of the one-dimensional model
const MODELS = Dict(
    "model" => ("closed", (;)),
    "drained" => ("drained", (; drain=true)),
    "contracted" => ("contracted", (; contract=true)),
)

function write_history(dir, name, columns)
    open(joinpath(dir, "$name.csv"), "w") do io
        println(io, FIELDS)
        return foreach(row -> println(io, join(row, ',')), zip(columns...))
    end
    return println("wrote ", name)
end

function export_part(dir, part)
    words = split(part, ':')
    if length(words) == 2 && haskey(MODELS, words[1]) && words[2] in LAWS
        prefix, options = MODELS[words[1]]
        r = body_1d(; mineral=words[2] == "mineral", options...)
        n = length(r.t_yr)
        columns = (r.t_yr ./ 1e6, r.peak, r.share, fill(1.0e4, n), fill(250.0, n))
        return write_history(dir, "$(prefix)_1d_$(words[2])", columns)
    end
    length(words) == 3 || error("unknown part $part")
    kind, nodes, variant = words
    Nx = parse(Int, nodes)
    cfg = if kind == "closed" && variant in LAWS
        body_config(; Nx, mineral=variant == "mineral")
    elseif kind == "growth" && variant in ("full", "half")
        body_config(; Nx, mineral=true, grow=true, step=variant == "half" ? 0.5 : 1.0)
    else
        error("unknown part $part")
    end
    history = mktempdir(tmp -> sample_body(cfg, joinpath(tmp, "run")))
    return write_history(dir, "$(kind)_$(nodes)_$variant", values(history))
end

function write_measures(dir)
    names = filter(startswith(r"closed_|contracted_|drained_|growth_"), readdir(dir))
    open(joinpath(dir, "measures.csv"), "w") do io
        println(io, "history,release_Myr,lowest,final,highest_K,early_K")
        for file in names
            lines = readlines(joinpath(dir, file))
            first(lines) == FIELDS || error("$file has other fields")
            rows = [parse.(Float64, split(line, ',')) for line in lines[2:end]]
            m = body_measures(ntuple(k -> getindex.(rows, k), 3)...)
            println(io, join((splitext(file)[1], values(m)...), ','))
        end
    end
    return nothing
end

let
    isempty(ARGS) && error("usage: <out_dir> [part ...]")
    dir = mkpath(ARGS[1])
    foreach(part -> export_part(dir, part), ARGS[2:end])
    write_measures(dir)
end
