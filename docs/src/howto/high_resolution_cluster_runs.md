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

The [Discretization and Numerical Methods](../explanations/discretization_numerics.md#Monolithic-Hydro-Mechanical-System-Assembly) page explains how the solver reuses its symbolic analysis between steps and checks the backward residual of each solve.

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

[solver]
hydromech_solver = "direct"
darcy_elimination = true
direct_solver = "mkl_pardiso"
pardiso_nthreads = 0
pardiso_max_refine = 2
p2m_mode = "tiled"
tile_size = 4
```

Key `[solver]` settings:

- `darcy_elimination = true`: Condenses the Stokes-Darcy system from 6 to 4 unknowns per cell, which lowers LU factor memory and factorization time ([Analytical Darcy Elimination](../explanations/discretization_numerics.md#Analytical-Darcy-Elimination-(4-Variable-System))).
- `direct_solver = "mkl_pardiso"`: Enforces 64-bit Intel oneMKL PARDISO and refuses to start without `MKL_jll`. Set `direct_solver = "auto"` when one configuration file runs on both an `x86_64` Linux cluster and an Apple Silicon workstation; `"auto"` logs the selected solver and thread count at startup.
- `pardiso_nthreads = 0`: Uses `Threads.nthreads()` for the MKL PARDISO OpenMP execution domain. Set a positive integer to cap PARDISO threads below Julia task threads.
- `pardiso_max_refine = 2`: Sets the maximum iterative refinement passes per PARDISO solve (`0` to `20`). Every solve checks the row-scaled backward residual, triggers fresh symbolic analysis above $10^{-10}$, and aborts above $10^{-8}$.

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

The `solver.direct_solver`, `solver.pardiso_nthreads`, and `solver.pardiso_max_refine` settings can change when resuming from a JLD2 checkpoint (`output.restart_from`).
A simulation initialized under `"umfpack"` or 16 threads can resume under `"mkl_pardiso"` or 32 threads without `force_restart_config = true`.

Reproducibility properties differ between the two direct solvers:

- `direct_solver = "umfpack"` runs on 1 thread, strips explicit zero slots before factorization, and refreshes its symbolic pivot choice at the start of each time step while reusing `lu!` during nonlinear passes in that step, preserving bitwise checkpoint-restart identity.
- `direct_solver = "mkl_pardiso"` persists symbolic nested-dissection factors from step to step and uses parallel OpenMP reductions; it guarantees row-scaled backward residuals below $10^{-8}$ (triggering fresh symbolic analysis above $10^{-10}$) rather than bitwise floating-point identity under different thread counts or checkpoint restarts.

Both `simulation_loop` exit cleanup and `reset_workspaces_for_grid!` release native MKL PARDISO factor buffers (`phase = -1`) deterministically, backed by a garbage-collector finalizer on `MKLPardiso64Cache`.
