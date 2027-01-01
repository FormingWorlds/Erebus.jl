# Output Inspection and Checkpoint Resumption

Erebus saves checkpoints in the HDF5-compatible binary format [JLD2.jl](https://github.com/JuliaIO/JLD2.jl).
Set `output.mode` to `"telemetry"` or `"both"` for a time series in `telemetry.csv`.
Set `output.body_diagnostics = true` for totals in `body.csv` and radial profiles in `profile.csv`.
Use the checkpoint to inspect individual grid cells and markers or to resume a run.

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

A [compatible checkpoint](#Restart-Semantics-and-Config-Differences) lets you continue a run from the next time step.
See the [determinism contract](#Determinism-Contract) for the limits on bitwise agreement with a continuous run.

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

Erebus loads the grid fields and marker positions from the [checkpoint](#Checkpoint-Contents).
It resumes at `timestep = loaded_step + 1`.

### Telemetry at restart

If a write stopped partway through a row, check that row before restart.
A cut number can look complete once Erebus fills the rest of the row with empty fields.
The field count alone can also put values under the wrong column names.

Erebus recognises the 32 column names in order, a prefix of that list, or the list without the 2 water diagnostics.
The 2 water diagnostics are `water_budget_remainder` and `water_counted_per_vented`.
At restart, Erebus extends a shorter recognised header to 32 columns and checks the length of each row.
It also checks rows under the full header.
It renames `M_vent_H2O` to `M_vent_H2O_dissolved` and leaves missing fields empty.

- In a row with 23 fields, field 23 counts joint solves only under a header with joint solves and no water diagnostics.
- In a row with 24 fields, Erebus treats the last 2 as water diagnostics.
- In rows with 25 to 29 fields under a shorter header, joint data start at field 23.
  Under the full header the values stay in their named columns.
- In a row with 30 fields, the last 8 give data from the [joint solves](#Joint-Solves-in-the-Telemetry-File).

Erebus applies the same rules to incomplete rows.
If a 32-field row stops at field 30, Erebus moves fields 23 to 30 two columns to the right.

If Erebus does not recognise the header, it writes new rows with 32 fields without changing the header.
If the file lacks a final line break, the first new row joins the last line of the file.
In this case, select a new `output.telemetry_file` before restart.

---

## Water Budget in the Telemetry File

With `output.mode = "telemetry"` or `"both"` the run writes `telemetry.csv`, with one row of diagnostics for every `output.telemetrystep` time steps and one for step `time.n_steps`.
A run that reaches `time.endtime` first has no extra row in this file for its last step; `body.csv` and `profile.csv` have one.
Seven of its columns describe the water of the rock; [Governing Equations](../explanations/governing_equations.md#Pore-Water-of-the-Rock-Markers-and-the-Water-Budget) explains the budget.
All masses are sums since the start of the run, in kg.
With planar flow (`geometry.spherical_flow = false`) `M_H2O_cutoff` and `M_H2O_to_air` are in kg per metre of depth.
`M_vent_H2O_pore` then still counts over the ring length of the markers, so it cannot be compared with them; the 3 relative columns use their own count per metre of depth.

| Column | Meaning |
|---|---|
| `M_vent_H2O_pore` | Pore water that the vents removed |
| `M_vent_H2O_dissolved` | Water of minerals and melt (`XH2Om`) that the vents removed; `retention.venting_drainage_active` controls it |
| `water_budget_error` | Bound water, pore water and vented pore water, minus the water at the start and the supply, divided by the start and the supply |
| `M_H2O_cutoff` | Pore water that the porosity limits added; negative for removed water |
| `M_H2O_to_air` | Net pore water that flowed from grid nodes with pore water of rock to nodes without it; negative for a net inflow |
| `water_budget_remainder` | `water_budget_error` without the water of `M_H2O_cutoff` and `M_H2O_to_air` |
| `water_counted_per_vented` | Size of `M_H2O_cutoff` plus size of `M_H2O_to_air`, divided by the vented pore water; without vented water, by the water at the start and the supply |

The supply is the water that accreted rock and gas from melt or organic matter brought since the start.
`water_budget_error` shows the net numerical loss or gain of water.
An error of $10^{-3}$ means that the run gained 0.1 % of the water at the start and the supply.
`water_budget_remainder` and `water_counted_per_vented` separate the changes that the code counts from the rest of this error.

The remainder is the net change of the water that no count explains.
In a correct run only rounding is left in it.
The limit of its size at the end of a run is `1.0e-12`.
Rounding adds up, so in a run of more than 10000 steps the limit is $10^{-16}$ times the number of steps.

`M_H2O_cutoff` counts the pore water that the porosity limits add in the reaction and in the flow, less the water that they remove.
At the last recorded step (376) of `v_129_50k` (129 × 129 nodes, 50 km radius, `poroelasticity.phimin = 1e-4`, `julia -t 4 --project=. scripts/run_validation_water_budget.jl 129 5e4 v_129_50k`), this sum was 1.26e-5 of the vented pore water, below 2e-5.
Water that is added at one place and removed at another cancels inside this sum, and the same holds for the flow to air.
The limit of `water_counted_per_vented` at the end of a run is `1.0e-3`.
This column can be larger while little water has vented.

The run does not stop at these 2 limits.
Compare `water_budget_remainder` and `water_counted_per_vented` with their limits at the last step.
Set `output.telemetrystep = 1` to include that step even if the run reaches `time.endtime` first.
The function `check_water_budget` in `benchmarks/validation_water_budget.jl` does this comparison for the water budget of a saved state.
In each step the run completes the water budget before it moves the markers, fills empty cells with copies of markers and enlarges the box.
The next step checks the water after these 3 changes, so nothing checks them after the last step.
With `porosity.model = "henke2012"` the pores hold no water and the run keeps no budget, so the 3 relative columns are 0 and show nothing.
A run that restarts from a checkpoint without a water budget starts the budget at the restart.
For `check_water_budget`, count only the steps since the budget began.
Its relative columns then count from the restart, while `M_vent_H2O_pore` keeps the water that vented before.

---

## Body Sums and Radial Profiles

Two small tables follow the body through time, so a long run needs few snapshots.
Set `output.body_diagnostics = true` to write them:

```toml
[output]
body_diagnostics = true             # body.csv and profile.csv
profile_shells = 20                 # radial shells in profile.csv
track_hydration_temperature = true  # temperature at which bound water forms
snapshot_times = [3.0e6, 5.0e6]     # extra snapshots at these times [yr]
```

The snapshot times count from the formation of CAIs, as `time.start_time` does, and not from the start of the run.
A time up to `time.start_time` (2.25 Myr by default) gives no snapshot.
With at least one later time, the run also saves its last state.
With `solver.stokes_skip_active = true`, each snapshot step solves the Stokes-Darcy system in full, so extra snapshot times change which steps reuse the last solution, and with it the velocities and pressures of the run within the tolerances `stokes_skip_*` of `[solver]`.

Both files get rows every `output.telemetrystep` steps and for the last step of the run, in every `output.mode`.
The last step is step `time.n_steps`, or the first step that ends after `time.endtime`.
`output.telemetry_file` must have another name than these 2 files.
`NaN` marks a quantity that the run does not follow, for example the carbon in the metal without `metal_partition.active`.
A new run in the same folder replaces the files.
A restart adds its rows at the end, so steps after the checkpoint can appear twice; use the later row.

`body.csv` has one row per step.
The last part of each name gives the unit.
With planar flow (`geometry.spherical_flow = false`), the masses of rock and water and the water flows are per metre of depth.
With a planar heat equation (`geometry.spherical_metric = false`), the heats are per metre of depth.
The masses of H, C, N and S always count the whole sphere.

| Columns | Meaning |
|---|---|
| `step`, `time_yr`, `dt_yr`, `rplanet_m` | Step, time, length of the step and radius of the body |
| `T_mean_rock_K`, `T_max_rock_K`, `phi` | Mean and highest temperature of the solids, silicate and metal, and porosity of the body (the dry porosity with `porosity.model = "henke2012"`) |
| `melt` | Melt fraction of the silicate at the temperature of the row, with `melting.active`; times `M_rock_kg` it gives the mass of the melt. With `magma_transport.active` and `magma_transport.track_depletion`, melt that left the rock does not count, and melt that came in does, also in rock below its solidus. The metal and the air around the body do not count |
| `M_rock_kg`, `M_bound_water_kg`, `M_pore_water_kg`, `M_liquid_water_kg` | Dry silicate without metal, water in minerals, water or ice in the pores, and its liquid part |
| `M_boiling_water_kg` | Liquid pore water that is hotter than the boiling temperature at its pore pressure |
| `M_vented_water_kg`, `water_budget_error` | Pore water that the vents removed, and the error of the water budget |
| `decay_heat_W`, `reaction_heat_W` | Radioactive heat, and heat of hydration and of the breakdown of organic matter that the temperature equation receives; dehydration gives a negative value. With `thermodynamics.surface_temperature = "fixed"` the nodes that the model holds at the disk temperature do not count |
| `conduction_surface_W`, `flow_heat_surface_W`, `water_flow_surface_kg_s` | Conducted heat, heat carried by pore water, and pore water that leave through the surface |
| `conduction_half_radius_W`, `flow_heat_half_radius_W`, `water_flow_half_radius_kg_s` | The same three flows through a sphere of half the radius |
| `water_rock_length_m` | Mean water to rock length of the markers, with `track_water_rock_ratio` |
| `T_peak_mean_K`, `T_formed_mean_K`, `formed_cold` | Mean of the highest temperatures of the markers, mean temperature at which bound water formed, and the share that formed below 323.15 K, with `track_hydration_temperature` |
| `H_rock_kg` to `S_vented_kg` | Mass of H, C, N and S in the rock, the metal, the core, the gas and in space, and the mass that the vents removed from the rock. `C_rock_kg` includes graphite, also the graphite that the breakdown of organic matter leaves with `redox.pyrolysis_redox = false`, and with `redox.active` CO, CO2 and CH4. `C_gas_kg` includes the graphite that the gas left on the surface. The rock columns need `volatiles.active`; with only `redox.active` they count the carbon species of the redox module and the H of CH4, and N and S are `NaN`. The vented masses need `volatiles.active` or `redox.active`, and `venting.active`, `retention.active` and `retention.venting_drainage_active` |

`T_mean_rock_K`, `water_rock_length_m` and `T_peak_mean_K` are means over the markers with one weight.
This weight is the volume of the solids, silicate and metal, before they take up water.
`T_mean_K` in `profile.csv` has the same weight.
So `T_peak_mean_K` is never below `T_mean_rock_K`.
`T_formed_mean_K` and `formed_cold` count each marker with its silicate, because metal binds no water.

The model has no steam: water above its boiling temperature keeps the properties of liquid water.
`M_boiling_water_kg` shows how much water this limit affects.
The pore pressure counts here, and it falls when hydration removes water from closed pores.
So water can count as boiling at a low temperature.

A checkpoint keeps the temperature history of the hydration.
A restart that switches on `track_hydration_temperature` needs `--force-restart-config` and starts the history at the restart, with a warning.
The peak includes the temperature at the start of the run, at accretion for new rock, or at restart for a new history.
A marker that fills an empty cell inherits the temperature history of the marker it copies.
Where metal sinks, silicate moves to other markers, but the history stays with the marker in which the water formed.
When the history starts at a restart, `T_formed_mean_K` and `formed_cold` count only water that forms after the restart.
With the option on, a checkpoint with only a part of the history arrays raises a `CheckpointError`.

`T_formed_mean_K` and `formed_cold` count the bound water that formed during the run, also the part that dehydration released later.
They do not count the bound water at the start.

The metal columns count all metal of the body, and the core columns count the part of it that is in the core.
Do not add them.
`H_rock_kg` counts the hydrogen dissolved in the rock and its melt, and with `redox.active` the hydrogen of CH4.
It does not count bound water and pore water, which have columns of their own.
The vented elements are already part of the gas and of space when `atmosphere.active` or `escape.active` is on, so do not add them.
`H_vented_kg` counts only hydrogen that `H_rock_kg` counted before, but `H_gas_kg` and `H_space_kg` also hold that of the vented pore water.

The columns `H_rock_kg`, `C_rock_kg`, `N_rock_kg` and `S_rock_kg` count the dissolved elements per mass of dry silicate.
Pores, bound water and metal are not part of this mass, in rock with metal and in rock without it.
Vents and the magma ocean take their gas from the same mass.
This mass is `M_rock_kg` when 2 conditions hold.
The mantle and the crust have the density 3300 kg/m³ (the first 2 values of `materials.rhosolidm`), and `geometry.spherical_flow` is on.

`profile.csv` has one row per shell and step, from the centre outward.
Its columns are `step`, `time_yr`, the outer radius `r_m`, the mean and highest temperature `T_mean_K` and `T_max_K`, the porosity `phi`, the hydrated fraction `X_bound` of the silicate, the share of the pore water that is `liquid` and the share that is `boiling`, the volume fraction of `metal` in the rock with its pores, and the melt fraction of the silicate `melt`.
Rock outside the planet radius counts in the last shell.
The metal columns of `body.csv` leave out metal outside the planet radius.
In the case `esc_r150` of the [volatile validation](../validation/volatile_transport.md), a body of 150 km radius, no rock is outside the planet radius at the end, so the columns miss nothing there.

---

## Reproducibility and Restart

Erebus provides a determinism contract for simulation reproducibility and restart operations.

### Determinism Contract

With a fixed seed, reproducibility depends on the direct solver and the settings for the flow calculation.
- Pseudo-random generation: setting `cfg.solver.seed` initializes the generator. Identical seeds generate identical initial marker positions and property assignments. Different seeds generate different realizations.
- Marker projection uses tiles by default (`solver.p2m_mode = :tiled`).
  In buffered mode, rounding can differ between one thread and several because the code adds marker contributions in a different order.
  This property of marker projection does not guarantee bitwise agreement of the entire simulation.
- Process isolation: when running parameter sweeps with `run_ensemble`, each ensemble member executes in an isolated worker process with an independent seed (`spec.seed + i`).
- For bitwise restart continuity, keep the same seed and all time and solver settings that affect the calculation.
  Use the default UMFPACK solver and leave `solver.stokes_skip_active = false`.
  Keep `output.transfer_log_mode` unchanged to preserve the transfer log.
  With flow reuse enabled, a restart always solves for flow on the first step, which a continuous run can skip.
  Parallel PARDISO reductions can also change the last bits after a restart.

### Checkpoint Contents

Erebus writes binary checkpoint files (`.jld2`) with `schema_version = 3`.
Each rock marker stores its metal volume at the reference density in `v_metal_m`.
The unit is cubic metres for spherical flow, or cubic metres per metre of depth for planar flow.
A version 2 checkpoint lacks this volume.
If the rock contains metal, Erebus refuses the restart because it cannot recover the metal volume of each marker.
For rock without metal, Erebus sets the missing volumes to zero.

The checkpoint stores these data.

- Staggered grid fields (`GridArrays`), including pressure, velocities, Darcy fluxes, stresses, temperatures and source terms.
- Marker arrays (`MarkerArrays`): core arrays (positions, temperatures, stresses, properties) and all optional chemical/mineral groups.
- Accumulators (`SimulationAccumulators`): volatile inventories, planetary mass and radius, and core budgets.
- Atmospheric state (`AtmosphereState`), volatile transfer log (`transfers` dataset of `TransferRecord` entries, bounded per step under the default `output.transfer_log_mode = :summary`, per-marker under `:full`, or empty under `:none`), exact `rng` generator state, and execution `timer`.
  `load_state` exposes the same vector under both `"transfers"` and the `"transfer_log"` alias in memory without duplicating it on disk.
- Current `timestep`, time increment `dt`, and cumulative simulation time `timesum`.

### Restart Semantics and Config Differences

When you resume from a checkpoint:
- The solver loads the `SimulationState` and `GridCoordinates` directly into memory.
- Erebus restores the saved pseudo-random generator state (`rng`) if `solver.seed` stays the same.
  A different seed starts a new random sequence.
- Time integration resumes from `timestep = loaded_step + 1`.
- All settings in `[grid]`, including `markers_per_cell_x` and `markers_per_cell_y`, and all settings in `[geometry]` must match the checkpoint.
  A difference raises a `CheckpointError`, also with `--force-restart-config`.
  `geometry.spherical_flow` takes the value of `geometry.spherical_metric` when the file does not set it; if the checkpoint has `spherical_metric = true` and `spherical_flow = false`, set `geometry.spherical_flow = false` in the restart file.
- Configuration comparison verifies configuration compatibility:
  - [Running Simulations](running.md#Forcing-Restart-Configuration-Overrides) lists the output, time and solver settings that can change at restart.
  - Restarting a checkpoint with `output.transfer_log_mode = :summary` compacts loaded transfer records per `(step, channel, element)`, and restarting with `:none` clears them.
  - Differences in other physics or solver fields raise a typed `CheckpointError` unless `--force-restart-config` is provided.
  - A different `porosity.model` raises a `CheckpointError` also with `--force-restart-config`, because the dry porosity marker arrays of `henke2012` cannot be added or dropped on restart.
- The checkpoint stores the configuration as a `SimulationConfig` struct. A field that the checkpoint lacks, because an older version wrote it, gets its default value before the comparison (only `metal_partition.dynamic_saturation_caps` gets `false`, when the checkpoint has a `metal_partition` section without it).

