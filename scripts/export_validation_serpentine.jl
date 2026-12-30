#!/usr/bin/env julia
# Export the pressure table checks, the calorimeter and the two temperature cycles.
# Run with one argument, the folder for the CSV files.

using Erebus

include(joinpath(@__DIR__, "..", "benchmarks", "validation_serpentine.jl"))
using .SerpentineValidation: SERPENTINE_ROOTS, SERPENTINE_SLOPES, column_reaction

let dir = only(ARGS)
    mkpath(dir)
    temp = Erebus.serpentine_temperature
    open(joinpath(dir, "roots.csv"), "w") do io
        println(io, "P_Pa,reference_K,model_K")
        for (p, t) in SERPENTINE_ROOTS
            println(io, join((p, t, temp(p)), ','))
        end
    end
    open(joinpath(dir, "slopes.csv"), "w") do io
        println(io, "P_Pa,reference_K,model_K")
        for (p, slope) in SERPENTINE_SLOPES
            measured = (temp(p*exp(0.001)) - temp(p*exp(-0.001))) / 0.002
            println(io, join((p, slope, measured), ','))
        end
    end
    open(joinpath(dir, "box.csv"), "w") do io
        println(io, "start_K,final_K,wet,heat_J_mol")
        for start in (280.0, 480.0)
            lo, hi = start, 800.0
            for _ in 1:55
                T = (lo + hi) / 2
                trial = column_reaction(T, 1e6, 0.0, 0.2; years=1e6)
                if trial.heat > 150*(T-start)
                    lo = T
                else
                    hi = T
                end
            end
            r = column_reaction(hi, 1e6, 0.0, 0.2; years=1e6)
            println(io, join((start, hi, r.wet, r.heat), ','))
        end
    end
    open(joinpath(dir, "column.csv"), "w") do io
        println(io, "P_Pa,T_K,wet,phi,heat_J_mol,pore_Pa")
        for p in (1e6, 2.8e6)
            wet, phi = 0.0, 0.4
            for T in Iterators.flatten((540.0:1.0:640.0, 639.0:-1.0:540.0))
                r = column_reaction(T, p, wet, phi)
                wet, phi = r.wet, r.phi
                println(io, join((p, T, wet, phi, r.heat, r.pore), ','))
            end
        end
    end
end
