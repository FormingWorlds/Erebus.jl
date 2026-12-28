#!/usr/bin/env julia
# Compute the cases of the page on iron and FeS in the rock and write 1 CSV file per curve.
# Usage: julia --project=. scripts/export_validation_rock_mix_data.jl <out_dir> [part ...]
# Parts: rock, melting, flow. Without a part, all are written.

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_metal_mix.jl"))
include(joinpath(@__DIR__, "..", "benchmarks", "validation_rock_mix.jl"))
using .MetalMixValidation: MetalMixValidation, metal_state
using .RockMixValidation:
    MIX_FE,
    MIX_RHO_FE,
    MIX_RHO_SIL,
    MIX_S,
    RMV,
    ROCK_MIXES,
    mix_body_config,
    mix_flow!,
    mix_marker_properties,
    mix_metal_parts,
    mix_of_marker,
    mix_solid_by_hand

const S_FES = MIX_S / (MIX_FE + MIX_S)
const L_METAL = 2.7e5  # J/kg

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

name(mix) = @sprintf("%.0f+%.0f", mix.iron, mix.sulfide)
sulfur_of_metal(mix) = mix.sulfide * S_FES / (mix.iron + mix.sulfide)

"""Weight, iron atoms and free iron of the 4 rocks, by hand and in the markers of a body."""
function rock(dir)
    rows = map(ROCK_MIXES) do mix
        markers = RMV.body_state(mix_body_config(mix)).state.markers
        m = findfirst(<(3), markers.core.tm)
        held = mix_of_marker(markers, m)
        phi = 1.0e-6
        at(p) = mix_marker_properties(markers, m, p, 300.0).rho
        rho = 2.0 * at(phi) - at(2.0 * phi)
        w = mix.iron + mix.sulfide
        wrong = 100.0 / (w / MIX_RHO_FE + (100.0 - w) / MIX_RHO_SIL)
        hand = mix_solid_by_hand(mix)
        free = mix.iron * 10.0 / MIX_FE
        with_sulfide = free + mix.sulfide * 10.0 / (MIX_FE + MIX_S)
        return (
            name(mix),
            hand.rho,
            rho,
            wrong,
            free,
            held.free_iron,
            with_sulfide,
            mix.all_iron,
            held.all_iron,
        )
    end
    header = "mix,rho,rho_erebus,rho_wrong,free,free_erebus,free_wrong,all,all_erebus"
    return write_rows(joinpath(dir, "rock.csv"), header, rows)
end

"""Liquidus of the metal, and melt and heat of fusion of the 4 rocks against the temperature."""
function melting(dir)
    state(T, w) = metal_state(T, w)
    sulfur = range(0.0, S_FES; length=74)
    liquidus = map(sulfur) do w
        # The reference has no liquidus function: the last K without a fully molten metal
        x = (w / MIX_S) / ((1.0 - w) / MIX_FE)
        iron_side = MetalMixValidation._liquidus(x)
        s_eut = MetalMixValidation.S_EUT
        sulfide_side = 1263.0 + 200.0 * (w - s_eut) / (S_FES - s_eut)
        return (100 * w, w <= s_eut ? iron_side : sulfide_side, iron_sulfide_liquidus(w))
    end
    write_rows(joinpath(dir, "liquidus.csv"), "sulfur,T,T_erebus", liquidus)

    curves, points = [], []
    for mix in ROCK_MIXES
        w_metal, w_S = mix.iron + mix.sulfide, sulfur_of_metal(mix)
        for T in 1200.0:2.0:1800.0
            # The wrong rule melts the whole metal between 1213 and 1263 K
            old = w_metal * clamp((T - 1213.0) / 50.0, 0.0, 1.0)
            push!(curves, (name(mix), T, w_metal * state(T, w_S).F, old))
        end
        for T in 1210.0:30.0:1800.0
            push!(points, (name(mix), T, w_metal * iron_sulfide_melt(T, w_S).F))
        end
    end
    write_rows(joinpath(dir, "melt.csv"), "mix,T,melt,wrong", curves)
    write_rows(joinpath(dir, "melt_erebus.csv"), "mix,T,melt", points)

    heat = []
    for mix in ROCK_MIXES
        markers = RMV.body_state(mix_body_config(mix)).state.markers
        m = findfirst(<(3), markers.core.tm)
        metal_mass = mix_solid_by_hand(mix).rho * (mix.iron + mix.sulfide) / 100.0
        rhocp(T, L) = mix_marker_properties(markers, m, 1.0e-6, T; L_metal_val=L).rhocp
        taken, dT = 0.0, 0.5
        for T in 1200.0:dT:1799.5
            taken += (rhocp(T + dT / 2, L_METAL) - rhocp(T + dT / 2, 0.0)) * dT
            iszero(mod(T + dT, 30.0)) || continue
            exact = metal_mass * L_METAL * state(T + dT, sulfur_of_metal(mix)).F
            push!(heat, (name(mix), T + dT, exact, taken))
        end
    end
    return write_rows(joinpath(dir, "fusion.csv"), "mix,T,exact,erebus", heat)
end

"""FeS that each cell gains against the metal that it gains, while melt flows at 1330 K."""
function flow(dir)
    T, rows, lines = 1330.0, [], []
    sulfide_in_metal(w_S) = mix_metal_parts((; Xfe_S_m=[w_S * 1.0e6]), [1.0]).sulfide[1]
    for mix in ROCK_MIXES[2:3]
        s = RMV.body_state(mix_body_config(mix; flow=true, phi0=0.05, T0=T))
        moved = mix_flow!(s, 3.0e10)
        cell = maximum(moved.before.metal)
        gain(part) = vec(100 .* (moved.after[part] .- moved.before[part]) ./ cell)
        for (metal, sulfide) in zip(gain(:metal), gain(:sulfide))
            iszero(metal) || push!(rows, (name(mix), metal, sulfide))
        end
        w_S = sulfur_of_metal(mix)
        melt = sulfide_in_metal(state_of_melt(T, w_S))
        push!(lines, (name(mix), melt, sulfide_in_metal(w_S)))
    end
    write_rows(joinpath(dir, "flow_cells.csv"), "mix,metal,sulfide", rows)
    return write_rows(joinpath(dir, "flow_lines.csv"), "mix,melt,whole_metal", lines)
end

state_of_melt(T, w_S) = metal_state(T, w_S).w_S_melt

const PARTS = (; rock, melting, flow)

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
    for part in names
        t = @elapsed PARTS[part](dir)
        @printf("%s: %.0f s\n", part, t)
        flush(stdout)
    end
    return nothing
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
