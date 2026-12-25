#!/usr/bin/env julia
# Compare rock with a metal share of 0 between 2 source trees of Erebus, bit for bit.
#
# Usage, 1 call per source tree and then the comparison:
#   julia --project=<tree> scripts/compare_rock_without_metal.jl run <tree> <file.jls>
#   julia scripts/compare_rock_without_metal.jl compare <old.jls> <new.jls> [table.csv]
#
# A body with 33 nodes per side, a reaction, heat of 26Al and 60Fe and a metal share of 0 makes 20
# steps, once with 2.7 and once with 3 W/(m K) in the silicate. The file holds each array of the
# markers and of the grid after the last step.

using Serialization

const K_SILICATE = (2.7, 3.0)
const N_STEPS = 20

"""Arrays of the state after 20 steps, by name, for 1 conductivity of the silicate."""
function final_arrays(tree::String, k_silicate::Float64)
    include(joinpath(tree, "benchmarks", "validation_rock_and_ice_volume.jl"))
    return Base.invokelatest() do
        return run_body(RockAndIceVolumeValidation, k_silicate)
    end
end

function run_body(RIV, k_silicate)
    cfg = RIV.WaterBudgetValidation.small_body_config(;
        X0=0.0,
        phi0=0.2,
        T0=300.0,
        k_rock=1.0e-13,
        venting=true,
        heating=true,
        dt_yr=2000.0,
        n_steps=N_STEPS,
        Nx=33,
    )
    E = RIV.Erebus
    k = k_silicate
    cfg = RIV.with_fields(
        cfg;
        thermodynamics=RIV.with_fields(cfg.thermodynamics; hr_fe=true),
        coreformation=E.CoreFormationConfig(; Xfe_bulk=0.0),
        materials=RIV.with_fields(
            cfg.materials; ksolidm=typeof(cfg.materials.ksolidm)((k, k, 3000.0))
        ),
    )
    s = RIV.body_state(cfg)
    for _ in 1:N_STEPS
        RIV.body_step!(s, 2000.0 * RIV.WaterBudgetValidation.YEAR_S)
    end
    out = Dict{String,Any}()
    core, grids = s.state.markers.core, s.state.grids
    for (group, x) in (("markers", core), ("grid", grids)), name in fieldnames(typeof(x))
        value = getfield(x, name)
        value isa AbstractArray{<:Union{Real}} && (out["$group.$name"] = Array(value))
    end
    metal = s.state.markers.groups.metal
    out["markers.Xfe_bulk"] = copy(metal.Xfe_bulk)
    return out
end

"""
Largest difference of 2 arrays over the largest value; 0 only if all elements have the same bits.
"""
function difference(a, b)
    size(a) == size(b) || return Inf
    isequal(a, b) && return 0.0
    scale = maximum(abs, Float64.(a); init=0.0)
    change = maximum(abs, Float64.(a) .- Float64.(b); init=0.0)
    return max(change / (scale > 0.0 ? scale : 1.0), nextfloat(0.0))
end

function compare(old_path, new_path, table=nothing)
    old, new = deserialize(old_path), deserialize(new_path)
    rows = ["k_silicate,field,difference,change_with_k"]
    count, changed = 0, 0
    for k in K_SILICATE, name in sort!(collect(keys(old[k])))
        d = haskey(new[k], name) ? difference(old[k][name], new[k][name]) : Inf
        count += 1
        changed += d > 0.0
        d > 0.0 && println("k = $k W/(m K), $name: largest difference $d")
        # The change between the 2 conductivities shows that the comparison sees a change
        seen = difference(new[first(K_SILICATE)][name], new[last(K_SILICATE)][name])
        push!(rows, "$k,$name,$d,$seen")
    end
    X = new[last(K_SILICATE)]["markers.XWsolidm"]
    println("$count arrays, $changed differ; hydrated fraction up to $(maximum(X))")
    table === nothing || write(table, join(rows, "\n") * "\n")
    return changed == 0 ? 0 : 1
end

if ARGS[1] == "run"
    serialize(ARGS[3], Dict(k => final_arrays(abspath(ARGS[2]), k) for k in K_SILICATE))
else
    exit(compare(ARGS[2:end]...))
end
