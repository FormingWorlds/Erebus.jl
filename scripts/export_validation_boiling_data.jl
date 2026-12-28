# Write the boiling curve and the heat of boiling of water as CSV files. Usage:
#   julia --project=. scripts/export_validation_boiling_data.jl <out_dir>
#   python3 scripts/generate_validation_boiling_figures.py <out_dir> [assets_dir]

using Erebus: boiling_temperature, heat_of_boiling, T_TRIPLE_WATER, T_CRITICAL_WATER

const OUT = get(ARGS, 1, "validation_boiling_data")
mkpath(OUT)

open(joinpath(OUT, "boiling_curve.csv"), "w") do io
    println(io, "p_Pa,T_K")
    for p in exp.(range(log(611.6571), log(22.0639e6); length=100))
        println(io, p, ",", boiling_temperature(p))
    end
end
open(joinpath(OUT, "heat_of_boiling.csv"), "w") do io
    println(io, "T_K,L_J_per_kg")
    for s in range(1.0, 0.0; length=100)
        T = T_CRITICAL_WATER - (T_CRITICAL_WATER - T_TRIPLE_WATER) * s^2  # dense at T_c
        println(io, T, ",", heat_of_boiling(T))
    end
end
println("boiling data written to ", OUT)
