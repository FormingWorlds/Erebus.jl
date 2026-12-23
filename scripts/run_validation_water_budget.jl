#!/usr/bin/env julia
# Usage: julia -t 4 --project=. scripts/run_validation_water_budget.jl <Nx> <tensile [Pa]> <out_dir> [coupling=true] [n_steps]

using MKL_jll
using Erebus
using LinearAlgebra
using Logging
using Printf

include(joinpath(@__DIR__, "..", "benchmarks", "validation_water_budget.jl"))
const WBV = WaterBudgetValidation

"""
    main(args) -> Bool

Run one long case of the water budget and print the water sum of each output.

The run counts up to its last step, also when the plastic iteration stops it before the end.

# Arguments
- `args`: Number of nodes per side, tensile strength of the rock [Pa], directory of the outputs,
  and optionally the coupling of the reaction water to the pore pressure and the number of steps.

# Returns
- `Bool`: `true` when the water sum of each output and of each telemetry row is within 0.5 % of
  the start, and the body passed 650 K with more than 10 % of the rock hydrated.

# Raises
- `ErrorException`: If the output directory already holds files.
- Every exception of the run except `PlasticConvergenceError`.
"""
function main(args)::Bool
    length(args) in 3:5 || error("usage: <Nx> <tensile> <out_dir> [coupling] [n_steps]")
    out_dir = args[3]
    cfg = WBV.long_body_config(;
        Nx=parse(Int, args[1]),
        tensile=parse(Float64, args[2]),
        out_dir=out_dir,
        coupling=length(args) < 4 || parse(Bool, args[4]),
        n_steps=length(args) < 5 ? 50_000 : parse(Int, args[5]),
    )
    BLAS.set_num_threads(1)
    isempty(readdir(mkpath(out_dir))) || error("$out_dir already holds files")
    stop = "end time or step limit"
    t_run = @elapsed try
        with_logger(ConsoleLogger(stdout, Logging.Error)) do
            redirect_stderr(devnull) do
                simulation_loop(cfg; output_path=out_dir)
            end
        end
    catch err
        err isa PlasticConvergenceError || rethrow()
        stop = first(sprint(showerror, err), 300)
    end
    rows = WBV.water_budget_of_outputs(out_dir)
    errors = WBV.water_budget_error(rows)
    for (r, e) in zip(rows, errors)
        @printf(
            "step %5d  t=%.4f Myr  T_max=%7.2f K  X=%.4f  vented=%.5f  error=%+.5f  phi=%.5f..%.4f\n",
            r.step,
            r.time_yr / 1.0e6,
            r.T_max,
            r.X_mean,
            r.vented / rows[1].water,
            e,
            r.phi_min,
            r.phi_max
        )
    end
    T_max, X_max = maximum(r -> r.T_max, rows), maximum(r -> r.X_mean, rows)
    # The telemetry goes on after the last output
    last_step = countlines(joinpath(out_dir, "telemetry.csv")) - 1
    last_step >= rows[end].step ||
        error("the telemetry of $out_dir ends before the outputs")
    largest = max(maximum(abs, errors), WBV.telemetry_budget_error(out_dir, last_step))
    ok = largest <= 5.0e-3 && T_max >= 650.0 && X_max >= 0.1
    @printf(
        "%s largest error %.5f, T_max %.1f K, wall %.0f s, stop: %s\n",
        ok ? "PASS" : "FAIL",
        largest,
        T_max,
        t_run,
        stop
    )
    return ok
end

abspath(PROGRAM_FILE) == @__FILE__() && exit(main(ARGS) ? 0 : 1)
