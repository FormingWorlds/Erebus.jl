# Running Simulations

This guide covers running `Erebus.jl` simulations from the command-line interface (CLI) and from within the Julia REPL.

---

## Command-Line Interface (CLI)

The package provides a built-in CLI entry point via `run_simulation()`.

### Running with a TOML Configuration File

To execute a simulation from a configuration file:

```bash
julia --project=. -e 'using Erebus; run_simulation("configs/default.toml")'
```

Alternatively, invoke the CLI script directly with command-line arguments:

```bash
julia --project=. launch.jl configs/default.toml
```

### Overriding the Output Directory

To run with a configuration file while redirecting the output to a custom directory:

```bash
julia --project=. -e 'using Erebus; simulation_loop("configs/default.toml", output_path="custom_run_01")'
```

Via CLI flags:

```bash
julia --project=. launch.jl configs/default.toml --output_path custom_run_01
```

### Displaying Solver Timers

To print detailed performance diagnostics at the end of the simulation:

```bash
julia --project=. launch.jl configs/default.toml --show_timer
```

### Forcing Restart Configuration Overrides

When you resume execution from a checkpoint with `--restart`, Erebus compares the current configuration against the configuration saved in the checkpoint.
You can change `time.n_steps`, `time.endtime`, `time.start_step` and `time.dxymax_air` without `--force-restart-config`.
The same applies to all `[output]` settings except `track_water_rock_ratio` and `track_hydration_temperature`.
A change to either tracking option requires `--force-restart-config`.
Differences in `solver.seed` and the plastic loop acceleration settings (`solver.anderson_depth`, `solver.plastic_stall_passes`, `solver.joint_spread_starts`) are allowed too.
You can also change `solver.direct_solver`, `solver.pardiso_nthreads`, `solver.pardiso_max_refine` and any solver setting that starts with `stokes_skip_`.
Fundamental discretization properties (grid resolution `[grid]` and domain geometry `[geometry]`) are invariant across restarts and cannot be overridden.
The porosity model (`porosity.model`) cannot be overridden either, because a restart cannot add or drop the dry porosity marker arrays.
Other differences raise a `CheckpointError` unless you supply `--force-restart-config` as in this example.

```bash
julia --project=. launch.jl configs/default.toml --restart output/output_00010.jld2 --force-restart-config
```

---

## Interactive Julia REPL Workflow

You can load and execute simulations interactively within Julia:

```julia
using Erebus

# Load and validate configuration
cfg = load_config("configs/default.toml")

# Inspect specific parameters
println("Timesteps: ", cfg.time.n_steps)
println("Solid compressibility: ", cfg.poroelasticity.betasolid)

# Run the simulation loop
simulation_loop(cfg)
```

---

## Output and Log Monitoring

During simulation execution, Erebus emits structured log messages:
- Initial grid dimensions, domain sizes, and physical parameters.
- Thermochemical iteration progress (`titer`), plastic yielding iterations (`iplast`), and timestep reductions on non-convergence.
- Timestep duration (`dt`), CFL displacement bounds, and convergence metrics (`pferrcur`, `DMPmax`).
- Runtime duration per timestep and total elapsed simulation time (in Ma).

In `snapshots` and `both` modes, a positive `output.savematstep` writes a JLD2 checkpoint at step 0 of a new run and at each interval.
Use `output.snapshot_times` to request extra checkpoints.
If the list contains a time after the start time, the code also saves the last step, even if the run ends early at `time.endtime`.
In `telemetry` mode, the only checkpoint is at step `time.n_steps`, and only if `output.save_final = true`.

---

## Performance Profiling and Benchmarking

To benchmark execution runtime and memory allocation across repeated runs:

```bash
julia --project=tools tools/profile_simulation.jl configs/test_quick.toml
```

The profiling harness:
1. Executes a warm-up run to compile all methods.
2. Executes repeated benchmark runs (default: 3 iterations).
3. Reports minimum and mean wall-clock execution time, plus mean memory allocation and mean garbage collection duration.
4. Saves structured JSON metrics to `output_files/profiling_baseline.json`.
