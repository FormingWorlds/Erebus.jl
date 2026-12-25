# Output Inspection and Checkpoint Resumption

`Erebus.jl` saves simulation checkpoints in the HDF5-compatible binary format [JLD2.jl](https://github.com/JuliaIO/JLD2.jl). This guide shows how to inspect output fields, post-process data, and resume simulations from saved checkpoints.

---

## Output File Structure

Output files are stored in the directory configured under `[output]` (`output_dir = "output"`). At each checkpoint interval (`savematstep`), a file named `output_<timestep:05d>.jld2` is written (for example, `output_00010.jld2`).

Each checkpoint file stores:
- Staggered grid fields:
  - `pr`: Total mixture pressure on P nodes [Pa]
  - `pf`: Fluid pore pressure on P nodes [Pa]
  - `vx`: Horizontal solid velocity on staggered Vx nodes [m/s]
  - `vy`: Vertical solid velocity on staggered Vy nodes [m/s]
  - `qxD`: Horizontal Darcy fluid flux on staggered Vx nodes [m/s]
  - `qyD`: Vertical Darcy fluid flux on staggered Vy nodes [m/s]
  - `tk1`: Temperature array on grid nodes [K]
  - `PHI`: Porosity field on P nodes [-]
  - `SXX`: Deviatoric normal stress on P nodes [Pa], where $\sigma_{yy}' = -\sigma_{xx}'$
  - `SXY`: Deviatoric shear stress on shear nodes [Pa]
- Progression state variables:
  - `timesum`: Total elapsed physical time [s]
  - `dt`: Current computational timestep [s]
  - `marknum`: Number of active Lagrangian markers in domain [-]
- Lagrangian marker property arrays:
  - Coordinate locations ($x_m, y_m$)
  - Marker temperature ($T_m$), pressure, composition, and phase fractions

---

## Joint Solves in the Telemetry File

`telemetry.csv` gets one row of diagnostics every `output.telemetrystep` time steps and one at step `time.n_steps`.
The last 8 columns describe the joint solves of the flow, the yield viscosity and the fracture resistance since the row before.
[Nonlinear Iterations](../explanations/nonlinear_iterations.md#Joint-Solution-of-Flow,-Yield-Viscosity,-and-Fracture-Resistance) explains when such a solve runs.

| Column | Meaning |
|---|---|
| `n_joint_solves` | Number of joint solves, also those that failed |
| `n_joint_failed` | Number of joint solves without a solution |
| `n_joint_unstable` | Number of accepted solutions with a growth above 1, which the ordinary passes with a common damping factor would leave |
| `n_joint_partly_open` | Faces with an overpressure up to 1 % above the tensile strength: largest number in one accepted solution |
| `n_joint_tipping` | Faces for which a pass enlarges a small change of their own $\ln r$ and keeps its sign: largest number in one accepted solution |
| `joint_growth_max` | Growth: largest real part of the eigenvalues of the pass matrix, maximum over the accepted solutions |
| `n_joint_failed_starts` | Number of tries of the Newton iteration without a result, summed over all joint solves |
| `joint_starts` | Names of the starts that led to a solution or to a shorter time step, each name once, in the order of their first use and joined with `+`: `best`, `last`, `oldest` or `spread_n` for pass number `n`; `none` without one |

If the ordinary passes close every solve since the row before, `joint_starts` is `none` and the other 7 columns are 0.
A joint solve that hands a shorter time step back to the ordinary passes counts neither as accepted nor as failed.
The face counts include all faces between two cells inside the grid, also those in the sticky air.
A row counts the solves of repeated attempts of a step as well.
The eigenvalues are not computed for a solution with more than 2000 yielding nodes and open faces that respond to a small change.
A node at a viscosity limit and a face at the largest permeability do not respond; `n_joint_partly_open` includes such faces, `n_joint_tipping` does not.
`joint_growth_max` is 0 without an accepted solution, and `NaN` if the eigenvalues were not computed for any accepted solution.
A solution without computed eigenvalues is missing in `n_joint_unstable` and `n_joint_tipping`; its log line shows `growth = NaN`.
A run that ends at `time.endtime` between two rows has the joint solves of its last steps only in the log.
A run that restarts between two rows starts the counts at 0.
A run that restarts into an older telemetry file adds the missing columns and leaves them empty in the old rows.

---

## Loading Checkpoints in Julia

To read and inspect variables from a saved checkpoint:

```julia
using JLD2

# Open checkpoint file
file_path = "output/output_00010.jld2"
data = jldopen(file_path, "r")

# Read fields
pr = data["pr"]
pf = data["pf"]
temperature = data["tk1"]
porosity = data["PHI"]
timesum = data["timesum"]

close(data)

println("Elapsed time: ", timesum / (365.25 * 24 * 3600 * 1e6), " Ma")
println("Max temperature: ", maximum(temperature), " K")
println("Min/Max pore pressure: ", extrema(pf), " Pa")
```

---

## Calculating Effective Stress

Terzaghi effective pressure $P_{\text{eff}} = P_t - P_f$ determines matrix compaction and shear strength:

```julia
using JLD2

data = jldopen("output/output_00010.jld2", "r")
pr = data["pr"]
pf = data["pf"]
close(data)

# Compute Terzaghi effective pressure
peff = pr .- pf

println("Minimum effective pressure: ", minimum(peff), " Pa")
println("Pore fluid overpressured cells (peff < 0): ", count(peff .< 0))
```

---

## Resuming Simulations from Checkpoints

`Erebus.jl` supports exact checkpoint resumption. You can continue execution from any saved checkpoint without recomputing earlier timesteps.

### 1. Via Command Line

Pass the `--restart` flag followed by the checkpoint path:

```bash
julia --project=. launch.jl configs/hydrothermal_benchmark.toml --restart output_hydrothermal/output_00010.jld2
```

### 2. Via TOML Configuration

Specify `restart_from` in the `[output]` section of the configuration file:

```toml
[output]
output_dir   = "output_hydrothermal"
restart_from = "output_hydrothermal/output_00010.jld2"
savematstep  = 1

[time]
n_steps = 50  # Advance through step 50
```

### 3. In Julia Scripts

Pass `restart_from` as a keyword argument to `run_simulation`:

```julia
using Erebus

cfg = load_config("configs/hydrothermal_benchmark.toml")
run_simulation(cfg; restart_from="output_hydrothermal/output_00010.jld2")
```

When resuming, the solver reloads all grid fields and marker positions directly into memory, bypasses marker seeding, and resumes stepping forward from `timestep = loaded_step + 1`.

---

## Water Budget in the Telemetry File

With `output.mode = "telemetry"` or `"both"` the run writes `telemetry.csv`, with one row of diagnostics for every `output.telemetrystep` time steps and one for step `time.n_steps`.
A run that reaches `time.endtime` first has no extra row for its last step.
Five of its columns describe the water of the rock; [Governing Equations](../explanations/governing_equations.md#Pore-Water-of-the-Rock-Markers-and-the-Water-Budget) explains the budget.
All masses are sums since the start of the run, in kg.
With planar flow (`geometry.spherical_flow = false`) the last 2 columns are in kg per metre of depth.
The first column then still counts over the ring length of the markers, so it cannot be compared with the last 2 columns; the error uses its own count per metre of depth.

| Column | Meaning |
|---|---|
| `M_vent_H2O_pore` | Pore water that the vents removed |
| `M_vent_H2O_dissolved` | Water of minerals and melt (`XH2Om`) that the vents removed; `retention.venting_drainage_active` controls it |
| `water_budget_error` | Bound water, pore water and vented pore water, minus the water at the start and the supply, divided by the start and the supply |
| `M_H2O_cutoff` | Pore water that the porosity limits added; negative for removed water |
| `M_H2O_to_air` | Net pore water that flowed from grid nodes with pore water of rock to nodes without it; negative for a net inflow |

The error contains the last 2 columns, so it shows the complete numerical loss or gain of water.
An error of $10^{-3}$ means that the run gained 0.1 % of its water.
A run that restarts from a checkpoint without a water budget starts the budget at the restart.
A run that restarts into an older telemetry file adds the missing columns, leaves them empty in the old rows, and renames the old column `M_vent_H2O` to `M_vent_H2O_dissolved`.

---

## Reproducibility and Restart

Erebus provides a determinism contract for simulation reproducibility and restart operations.

### Determinism Contract

Single-threaded runs and multi-threaded runs guarantee bitwise reproducibility under fixed seed values:
- Pseudo-random generation: setting `cfg.solver.seed` initializes the generator. Identical seeds generate identical initial marker positions and property assignments. Different seeds generate different realizations.
- Thread count invariance: particle-to-mesh interpolation (`p2m_mode = :buffered`) uses 16 fixed logical chunks. The accumulation order is invariant to `Threads.nthreads()`. Simulations run with 2 threads or 4 threads produce bitwise identical results.
- Process isolation: when running parameter sweeps with `run_ensemble`, each ensemble member executes in an isolated worker process with an independent seed (`spec.seed + i`).
- Checkpoint restart continuity: a run resumed from a checkpoint reproduces the continuous run bitwise across all marker arrays, grid fields, atmosphere state, RNG state, time accumulators, and (when `output.transfer_log_mode` is unchanged) the transfer log.

### Checkpoint Contents and Schema v2

Binary checkpoint files (`.jld2`) use `schema_version = 2` and store the complete `SimulationState`:
- Staggered grid fields (`GridArrays`): all 81 mesh arrays including pressure, velocities, Darcy fluxes, stresses, temperatures, and source terms.
- Marker arrays (`MarkerArrays`): core arrays (positions, temperatures, stresses, properties) and all optional chemical/mineral groups.
- Accumulators (`SimulationAccumulators`): volatile inventories, planetary mass and radius, and core budgets.
- Atmospheric state (`AtmosphereState`), volatile transfer log (`transfers` dataset of `TransferRecord` entries, bounded per step under the default `output.transfer_log_mode = :summary`, per-marker under `:full`, or empty under `:none`), exact `rng` generator state, and execution `timer`.
  `load_state` exposes the same vector under both `"transfers"` and the `"transfer_log"` alias in memory without duplicating it on disk.
- Current `timestep`, time increment `dt`, and cumulative simulation time `timesum`.

### Restart Semantics and Config Differences

When you resume from a checkpoint:
- The solver loads the `SimulationState` and `GridCoordinates` directly into memory.
- Marker generation and seeding routines do not run; the exact pseudo-random generator state (`rng`) restores from the checkpoint.
- Time integration resumes from `timestep = loaded_step + 1`.
- Grid settings (`Nx`, `Ny`, `xsize`, `ysize`) and `[geometry]` settings must match the checkpoint, also with `--force-restart-config`, or the solver raises a `CheckpointError`.
  `geometry.spherical_flow` takes the value of `geometry.spherical_metric` when the file does not set it; if the checkpoint has `spherical_metric = true` and `spherical_flow = false`, set `geometry.spherical_flow = false` in the restart file.
- Configuration comparison verifies configuration compatibility:
  - Some differences in the output, time and solver settings are permitted; [Running Simulations](running.md#Forcing-Restart-Configuration-Overrides) lists them.
  - Restarting a checkpoint with `output.transfer_log_mode = :summary` compacts loaded transfer records per `(step, channel, element)`, and restarting with `:none` clears them.
  - Differences in other physics or solver fields raise a typed `CheckpointError` unless `--force-restart-config` is provided.
  - A different `porosity.model` raises a `CheckpointError` also with `--force-restart-config`, because the dry porosity marker arrays of `henke2012` cannot be added or dropped on restart.
- The checkpoint stores the configuration as a `SimulationConfig` struct. A field that the checkpoint lacks, because an older version wrote it, gets its default value before the comparison (only `metal_partition.dynamic_saturation_caps` gets `false`, when the checkpoint has a `metal_partition` section without it).

