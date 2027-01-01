# Running Simulations

You can run `Erebus.jl` from the command-line interface (CLI) or the interactive Julia prompt (REPL).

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

At restart, Erebus compares the current settings with those in the checkpoint.
The comparison includes default values for settings that you omit from the configuration file.
If a default differs from the saved value, set the saved value explicitly to keep it.

These settings can change without `--force-restart-config`.

- In `[time]`, you can change `n_steps`, `endtime`, `start_step` and `dxymax_air`.
- In `[output]`, you can change all settings except `track_water_rock_ratio` and `track_hydration_temperature`.
- In `[solver]`, you can change `seed`, `anderson_depth`, `plastic_stall_passes` and `joint_spread_starts`.
  You can also change `direct_solver`, `pardiso_nthreads`, `pardiso_max_refine` and any setting that starts with `stokes_skip_`.

The settings in `[grid]` and `[geometry]` must match the checkpoint even with `--force-restart-config`.
The same applies to `porosity.model` because a restart cannot add or remove the marker arrays for dry porosity.
Other differences raise a `CheckpointError` unless you supply `--force-restart-config` as in this example.

```bash
julia --project=. launch.jl configs/default.toml --restart output/output_00010.jld2 --force-restart-config
```

---

## Interactive Julia REPL Workflow

At the Julia prompt, load the package and check the configuration before you start the simulation.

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
