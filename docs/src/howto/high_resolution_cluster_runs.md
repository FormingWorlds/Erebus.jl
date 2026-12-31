# High-Resolution Cluster Runs

This guide shows how to run a 2-D simulation on a fine grid, up to $1025 \times 1025$ grid nodes ($1024 \times 1024$ cells), on a multi-core 64-bit `x86_64` Linux compute node.
Use it when a simulation on the default single-thread solver takes too long per time step.

---

## When you need a different linear solver

Each time step, Erebus solves 2 large sparse linear systems: the Stokes-Darcy system for velocities and pressures, and the heat conduction equation.
The default solver, SuiteSparse UMFPACK (`solver.direct_solver = "umfpack"`), runs on 1 thread.
At $513 \times 513$ to $1025 \times 1025$ nodes, sparse LU factorization takes most of the wall time of each step.

Intel oneMKL PARDISO is a multi-threaded sparse direct solver.
Erebus calls its 64-bit interface through an optional package extension, `ErebusMKLJllExt`, which activates when you load `MKL_jll`.
`MKL_jll` is a weak dependency in `Project.toml`, so macOS Apple Silicon and other non-x86 machines do not download Intel MKL binaries during `Pkg.instantiate()`.

The [Linear System Solvers](../explanations/linear_solvers.md#Monolithic-Hydro-Mechanical-System-Assembly) page explains how PARDISO reuses its symbolic analysis between steps and checks the backward residual of each solve.

---

## Installing `MKL_jll` on a Compute Cluster

Install `MKL_jll` in the cluster Julia environment alongside `Erebus`:

```bash
julia --project=. -e 'using Pkg; Pkg.add("MKL_jll"); Pkg.precompile()'
```

Load `MKL_jll` before `run_simulation` or `simulation_loop` so Julia activates `ErebusMKLJllExt`:

```julia
using MKL_jll
using Erebus

state = simulation_loop("configs/my_highres_run.toml")
```

To check the setup before a long job, run 1 step with `direct_solver = "auto"`.
The startup log line `solver.direct_solver = :auto resolved to :mkl_pardiso (threads = N)` confirms that PARDISO is active and shows its thread count.
With `direct_solver = "mkl_pardiso"`, `init_simulation` throws an `ArgumentError` if `MKL_jll` is not loaded or unavailable on the host.

---

## Recommended Configuration Settings

Combine 4-field Darcy elimination (`solver.darcy_elimination = true`) with `solver.direct_solver = "mkl_pardiso"` and tiled marker-to-grid projection (`solver.p2m_mode = "tiled"`):

```toml
[grid]
xsize = 120000.0
ysize = 120000.0
Nx = 1025
Ny = 1025
markers_per_cell_x = 4
markers_per_cell_y = 4

[time]
dxymax = 0.05
dxymax_air = 0.25

[solver]
hydromech_solver = "direct"
darcy_elimination = true
direct_solver = "mkl_pardiso"
pardiso_nthreads = 0
pardiso_max_refine = 20
p2m_mode = "tiled"
tile_size = 4
stokes_skip_active = true
stokes_skip_max_interval = 10

[disk]
enabled = true
t_ambient = 170.0
```

The `[disk]` block gives the body its heat loss; without a heat loss the run stops before its first step ([Heat loss and the insulated box](../explanations/boundary_conditions_and_limits.md#Heat-loss-and-the-insulated-box)).

Key `[solver]` settings:

- `darcy_elimination = true`: Condenses the Stokes-Darcy system from 6 to 4 unknowns per cell, which lowers LU factor memory and factorization time ([Analytical Darcy Elimination](../explanations/linear_solvers.md#Analytical-Darcy-Elimination-(4-Variable-System))).
- `direct_solver = "mkl_pardiso"`: Enforces 64-bit Intel oneMKL PARDISO and refuses to start without `MKL_jll`. Set `direct_solver = "auto"` when one configuration file runs on both an `x86_64` Linux cluster and an Apple Silicon workstation; `"auto"` logs the selected solver and thread count at startup.
- `pardiso_nthreads = 0`: Uses `Threads.nthreads()` for the MKL PARDISO OpenMP execution domain. Set a positive integer to cap PARDISO threads below Julia task threads.
- `pardiso_max_refine = 20`: Sets the maximum iterative refinement passes per PARDISO solve (`0` to `30`).
  Each solve tries up to `2` refinement passes first and escalates to `pardiso_max_refine` on the existing LU factors when the row-scaled backward residual exceeds $10^{-10}$.
  High-contrast poroelastic and ice-hydration systems perturb pivots during static supernodal factorization and need this headroom to reach machine backward accuracy, while well-conditioned solves pay at most `2` passes.
  After refinement, a residual above $10^{-10}$ triggers a new symbolic analysis only if the solve reused the symbolic factorization.
  The solver stops with an error if the final residual exceeds $10^{-8}$.

---

## If the solver refuses a solution

Erebus stops the run when a heat or flow solution misses the residual limit of its solver.
Only the hydrofracture Newton iteration can try another method first.
For PARDISO, the error message starts with `Direct MKL PARDISO solver failed (`.
Its value `rel_res` is the row-scaled backward residual: the imbalance of an equation relative to the size of its terms, for the worst equation.

If PARDISO refuses a solution:

1. Set `solver.direct_solver = "umfpack"`.
2. Run again, from the last checkpoint if the run wrote one (`output.restart_from`).

UMFPACK runs on 1 thread, so steps on fine grids take longer.
It has its own residual limit of `1.0e-8` and can also refuse a solution.
If the run stops again, keep the configuration and the log with the failed step.
Check the [run summary](../reference/api_simulation.md#UMFPACK-run-summary) and the [residual limit](../explanations/linear_solvers.md#How-UMFPACK-checks-a-solution).

---

## Marker Density, Sticky-Air Step Limit, and Quiescent Stokes-Darcy Skipping

Three options lower the memory use, the number of steps, or the cost of a step on runs of several million years:

- `grid.markers_per_cell_x` and `grid.markers_per_cell_y` (default `4` and `4`, 16 markers per cell):
  Set both to `3` (9 markers per cell) to lower the marker count and the memory of the marker arrays by $43.75\%$ ($1 - 9/16$).
  The work of the marker passes scales linearly with the number of active markers.
  When `telescoping.buffer_markers_per_cell` is `16` (the default), new buffer cells of a telescoping step take the same `markers_per_cell_x` by `markers_per_cell_y` lattice; any other value sets the marker count of a buffer cell directly.
  In empirical hydrothermal test runs with `reaction.active = true`, 2 by 2 markers per cell gave sharp jumps of the face porosity across dehydration fronts, and these jumps shortened the `dxymax_fluid` pore-fluid Courant step.
  No automated test checks this observation.
- `time.dxymax_air` (default `0.0`, which uses `time.dxymax`):
  Eddies in the low-viscosity sticky air often move faster than the rock.
  With `time.dxymax_air = 0.25`, every velocity face in or next to the rock halo keeps `time.dxymax = 0.05`.
  Faces in pure sticky air can then move up to `0.25` grid units of solid and $\max(\text{dxymax\_fluid}, \text{dxymax\_air})$ of fluid per step.
- `solver.stokes_skip_active` (default `false`):
  Set it to `true` to let a step reuse the velocity, pressure, and Darcy flux fields of the last full Stokes-Darcy solve when all 10 skip preconditions hold ([Quiescent Stokes-Darcy Solve Skipping](../explanations/nonlinear_iterations.md#Quiescent-Stokes-Darcy-Solve-Skipping)).
  This applies late in a run, when the rock cools by conduction below its solidus.
  At most `solver.stokes_skip_max_interval` steps (default `10`) skip in a row.
  At the next full solve, a velocity drift in the rock halo above `solver.stokes_skip_max_vel_err_cells` (default $2 \times 10^{-3}$ grid units) blocks skipping for at least 2 steps.
  Every JLD2 snapshot step runs a full Stokes-Darcy solve.

---

## SLURM Job Script and Memory Budget

On a 128-core, 512 GB `x86_64` compute node, 32 cores per simulation fits 4 independent runs on one node.
Set `OPENBLAS_NUM_THREADS=1` so OpenBLAS worker threads do not contend with Julia `-t 32` tasks and MKL OpenMP threads:

```bash
#!/bin/bash
#SBATCH --job-name=erebus_nx1025
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=80G
#SBATCH --time=7-00:00:00

export OPENBLAS_NUM_THREADS=1
export OMP_NUM_THREADS=${SLURM_CPUS_PER_TASK}
export MKL_NUM_THREADS=${SLURM_CPUS_PER_TASK}

julia --project=. -t "${SLURM_CPUS_PER_TASK}" -e '
using MKL_jll
using Erebus
simulation_loop("configs/my_highres_run.toml")
'
```

Staggered grids of `Nx x Ny` basic nodes allocate `Nx1 = Nx + 1` and `Ny1 = Ny + 1` staggered grid lines (`4 * Nx1 * Ny1` unknowns in the 4-field system) over `(Nx - 1) * (Ny - 1)` interior cells.
The unknown and marker counts below follow directly from the grid size with $4 \times 4$ markers per cell.
The memory values at $1025 \times 1025$ come from 1 benchmark run of the hydrothermal reaction setup (`configs/hydrothermal_reaction_on_32.toml` scaled to `Nx = Ny = 1025` with `darcy_elimination = true`) on 32 cores of an `AMD EPYC 7763` node using `MKL_jll` `:pardiso_64`; the $257 \times 257$ and $513 \times 513$ rows are estimates scaled from 2-D nested-dissection fill ($\mathcal{O}(N \log N)$).
No automated test checks these memory values; use them to size a SLURM job request, not as hard bounds:

| Grid (`Nx x Ny`) | Cells | 4-Field DOFs | Active Markers (`4 x 4`) | Stokes-Darcy LU Factor RAM | Thermal LU Factor RAM | Recommended SLURM `--mem` |
|:---|:---|---:|---:|---:|---:|---:|
| `257 x 257` | `256 x 256` | `266,256` | `1,048,576` | `~0.7 GB` (est.) | `~0.12 GB` (est.) | `12G` |
| `513 x 513` | `512 x 512` | `1,056,784` | `4,194,304` | `~3.3 GB` (est.) | `~0.55 GB` (est.) | `24G` |
| `1025 x 1025` | `1024 x 1024` | `4,210,704` | `16,777,216` | `15.6 GB` | `2.4 GB` | `80G` |

At $1025 \times 1025$, measured peak resident memory for grid arrays, $1.68 \times 10^7$ markers, step-rollback buffers, and both LU factor caches in that 32-core `AMD EPYC 7763` run is about `54 GB`.
An `80G` SLURM memory request leaves headroom for temporary JLD2 checkpoint buffers and garbage collection.

---

## Checkpoint Restarts and Numerical Reproducibility

These settings can change when resuming from a JLD2 checkpoint (`output.restart_from`): `solver.direct_solver`, `solver.pardiso_nthreads`, `solver.pardiso_max_refine`, `time.dxymax_air`, and `solver.stokes_skip_active` (together with the companion `stokes_skip` tolerance keys).
A simulation initialized under `"umfpack"` or 16 threads can resume under `"mkl_pardiso"`, 32 threads, or quiescent Stokes-Darcy skipping without `force_restart_config = true`.
In contrast, `grid.markers_per_cell_x` and `grid.markers_per_cell_y` define the Lagrangian marker lattice and cannot change on a restart.

Reproducibility properties differ between the two direct solvers:

- `direct_solver = "umfpack"` runs on 1 thread, strips explicit zero slots before factorization, and refreshes its symbolic pivot choice at the start of each time step while reusing `lu!` during nonlinear passes in that step, preserving bitwise checkpoint-restart identity when `solver.stokes_skip_active = false`.
- With `solver.stokes_skip_active = true`, the in-memory reference workspace `ws.stokes_skip` is not stored in JLD2 checkpoints, so the first step after a restart always runs a fresh full Stokes-Darcy solve rather than preserving bitwise parity with an unsplit skipping run.
- `direct_solver = "mkl_pardiso"` persists symbolic nested-dissection factors from step to step and uses parallel OpenMP reductions.
  The final row-scaled backward residual must be at most $10^{-8}$.
  Only a solve that reuses the symbolic factorization repeats the analysis if the residual still exceeds $10^{-10}$ after refinement.
  The results can differ at the bit level across thread counts or after a restart.

Both `simulation_loop` exit cleanup and `reset_workspaces_for_grid!` release native MKL PARDISO factor buffers (`phase = -1`) deterministically, backed by a garbage-collector finalizer on `MKLPardiso64Cache`.
