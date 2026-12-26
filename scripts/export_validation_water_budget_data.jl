#!/usr/bin/env julia
# Run the heated rock body of the water budget case and write its water per step as CSV.
# Usage: julia --project=. scripts/export_validation_water_budget_data.jl <out_dir>

using Erebus
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))
const WBV = WaterBudgetValidation

"""
    main(args) -> String

Write `heated_body.csv` to the directory of the command line and return its path.

The columns are the time since the start [kyr], the hottest rock [K], the bound, pore and vented
water [kg] and the relative error of their sum [-], from the saved outputs of the run.
"""
function main(args)::String
    length(args) == 1 || error("usage: <out_dir>")
    rows = WBV.run_water_budget(WBV.heated_body_config())
    errors = WBV.water_budget_error(rows)
    mkpath(args[1])
    path = joinpath(args[1], "heated_body.csv")
    open(path, "w") do io
        println(io, "t_kyr,T_max_K,bound_kg,pore_kg,vented_kg,error")
        for (r, e) in zip(rows, errors)
            bound = WBV.M_WATER * r.rock * r.X_mean
            t = (r.time_yr - 0.5e6) / 1.0e3
            @printf(
                io,
                "%.6f,%.4f,%.10e,%.10e,%.10e,%.4e\n",
                t,
                r.T_max,
                bound,
                r.water - bound,
                r.vented,
                e
            )
        end
    end
    println(path)
    return path
end

abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
