# Linear System Solvers

Each time step solves two sparse linear systems during its nonlinear passes: a coupled Stokes-Darcy system for solid velocities, pore-fluid fluxes, and pressures, and an implicit heat equation for temperature.
The choice of linear solver determines memory footprint, multi-core scaling on high-resolution grids, and whether checkpoint restarts reproduce trajectories bit for bit.

Staggered-grid geometry and spherical face weights appear in [Discretization & Numerics](discretization_numerics.md).
Nonlinear Picard and Anderson loops appear in [Nonlinear Iterations & Timesteps](nonlinear_iterations.md), and cluster solver tuning appears in [High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md).

---

## Monolithic Hydro-Mechanical System Assembly

In the full 6-variable formulation, every grid cell carries six coupled unknowns: horizontal and vertical solid velocities, total pressure, horizontal and vertical Darcy fluxes, and pore-fluid pressure.
To avoid reallocating sparse matrices on every nonlinear pass, the workspace builds a fixed Compressed Sparse Column (CSC) sparsity pattern once per grid size and refills its non-zero entries in parallel over grid columns.

Two direct lower-upper (LU) factorization engines solve the assembled linear system $\mathbf{L}\mathbf{u} = \mathbf{R}$:
- **SuiteSparse UMFPACK (default)** uses 1 thread and [checks the scaled residual](#How-UMFPACK-checks-a-solution) of the heat and flow systems described below.
  It reuses the symbolic analysis across plastic iterations within a step if the pattern of nonzero entries stays the same.
  For bitwise restart continuity, leave `solver.stokes_skip_active = false`, its default.
  With `solver.stokes_skip_active = true`, the first step after a restart requires a full flow solve.
  A continuous run can skip that solve, so the results can differ at the bit level.
- **64-bit Intel oneMKL PARDISO (available on `x86_64` Linux when `MKL_jll` is loaded):** factors large grids on multiple OpenMP threads using cached nested-dissection symbolic ordering, monitoring the row-scaled backward residual to trigger fresh symbolic analysis or abort an ill-conditioned step. Parallel OpenMP reductions depend on thread count and cached symbolic state, so PARDISO runs are physically equivalent but not bitwise identical on restarts.

!!! details "Residual monitor, zero-copy CSR transpose, and 6-variable stencil diagrams"
    In TOML configs, `solver.direct_solver` accepts `"umfpack"`, `"mkl_pardiso"`, or `"auto"` (stored as `Symbol`s in `SimulationConfig`).
    `ErebusMKLJllExt` passes 1-based Julia `SparseMatrixCSC{Float64,Int64}` buffers to `:pardiso_64` without copying them.
    The compressed sparse row layout represents $\mathbf{L}^T$, so `iparm[12] = 2` requests the transpose solve $(\mathbf{L}^T)^T\mathbf{S} = \mathbf{R}$.
    The solver uses METIS nested dissection (`iparm[2] = 2`).
    It monitors the row-scaled backward residual $\eta_\mathrm{row} = \max_i |r_i| / \max(\sum_j |L_{ij}|\,\|\mathbf{S}_{\mathrm{dof}(j)}\|_\infty + |R_i|, \epsilon)$.
    Iterative refinement (`iparm[8]`) first allows up to 2 passes on the existing factors.
    If $\eta_\mathrm{row} > 10^{-10}$, the solver can raise the limit to `solver.pardiso_max_refine` (default 20, range 0 to 30).
    After refinement, a residual above $10^{-10}$ triggers a new symbolic analysis only if the solve reused the symbolic factorization.
    The solver stops with an error if the final residual exceeds $10^{-8}$.

    **Staggered 6-variable stencil topologies (column stride `6*Ny1`):**

    ```text
    1. Horizontal Momentum (vx stencil, row kvx):
                               kvx-6 (Vx2)
                                |
                   kvy-6     ETA(i-1,j)   kvy+6*Ny1-6
                    Vy1 *    GGG(i-1,j)    * Vy3
                             SXY0(i-1,j)
                   ETAP(i,j)    |         ETAP(i,j+1)
                   GGGP(i,j)    |         GGGP(i,j+1)
       kvx-6*Ny1   SXX0(i,j)   kvx        SXX0(i,j+1)  kvx+6*Ny1
         Vx1---------P1--------Vx3---------P2---------Vx5
                    kpm         |         kpm+6*Ny1
                             ETA(i,j)
                    kvy      GGG(i,j)     kvy+6*Ny1
                    Vy2 *    SXY0(i,j)     * Vy4
                                |
                               kvx+6 (Vx4)

    2. Vertical Momentum (vy stencil, row kvy):
                               kvy-6 (Vy2)
                                |
                 kvx-6*Ny1   ETAP(i,j), GGGP(i,j), SXX0(i,j)   kvx
                    Vx1 *       P1 (kpm)                      * Vx3
                   ETA(i,j-1)   |         ETA(i,j)
                   GGG(i,j-1)   |         GGG(i,j)
       kvy-6*Ny1   SXY0(i,j-1) kvy        SXY0(i,j)    kvy+6*Ny1
         Vy1-------basic1------Vy3-------basic2-------Vy5
                                |
              kvx-6*Ny1+6    ETAP(i+1,j), GGGP(i+1,j), SXX0(i+1,j)  kvx+6
                    Vx2 *       P2 (kpm+6)                    * Vx4
                                |
                               kvy+6 (Vy4)

    3. Solid Continuity (Pt, row kpm):   4. Darcy Fluid Continuity (Pf, row kpf):
                 Vy1 (kvy-6)                          qyD1 (kqy-6)
                   |                                    |
        Vx1--------P--------Vx2              qxD1-------P-------qxD2
     (kvx-6*Ny1) (kpm)     (kvx)          (kqx-6*Ny1) (kpf)    (kqx)
                   |                                    |
                 Vy2 (kvy)                            qyD2 (kqy)

    5. Horizontal Darcy Flux (qxD, row kqx):   6. Vertical Darcy Flux (qyD, row kqy):
                                                          P1 (kpf)
                                                             |
       P1 (kpf) -------- qxD (kqx) -------- P2 (kpf+6*Ny1)   qyD (kqy)
                                                             |
                                                          P2 (kpf+6)
    ```

**Where this is checked.** `test/test_numerics.jl`, `test/test_highres_stokes_skip.jl`, and [High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md).

---

## Analytical Darcy Elimination (4-Variable System)

At each permeable face the pressure gradient and gravity determine the water flux.
The flux at that face appears in its own Darcy equation.
Erebus can therefore substitute the flux into the equation for fluid continuity before it assembles the matrix.

Let $P_f$ be pore pressure in Pa and $\rho_f$ fluid density in kg/m³.
The grid intervals $\Delta x$ and $\Delta y$ are in m.
The components $g_x$ and $g_y$ of the gravitational acceleration are in m/s².
The face resistances $R_x$ and $R_y$ have units of Pa s/m².
Each equals the fluid viscosity $\eta_f$ (Pa s) divided by the effective permeability $k_{\phi,x}$ or $k_{\phi,y}$ (m²).
For row $i$ and column $j$, the horizontal and vertical Darcy fluxes $q_{xD}$ and $q_{yD}$ in m/s are

$$q_{xD,ij} = \frac{1}{R_{x,ij}}\left(\rho_{f,ij}g_{x,ij} - \frac{P_{f,i,j+1} - P_{f,ij}}{\Delta x}\right), \qquad q_{yD,ij} = \frac{1}{R_{y,ij}}\left(\rho_{f,ij}g_{y,ij} - \frac{P_{f,i+1,j} - P_{f,ij}}{\Delta y}\right).$$

Set `solver.darcy_elimination = true` to solve for both components of solid velocity, total pressure and pore pressure.
The fluid continuity equation then couples the pore pressure to its 4 neighbours.
After the solve, `reconstruct_darcy_fluxes!` computes both flux components.
A face next to a node that the solver marks as dry has zero flux.

!!! details "Accuracy of the reconstructed flux"
    The [spherical momentum comparison](../validation/spherical_momentum.md) checks both formulations on specified flows.
    A small residual alone gives no bound on the relative error in a weak flux.
    The tests divide the norm of the difference by the norm of the corresponding field in the 6-field solution.
    For the horizontal flux they add `1.0e-30` m/s to the denominator to avoid division by zero.
    The heterogeneous viscosity test requires a ratio below `1.0e-8` for both pressures and both flux components.
    In the hydrofracture test the limit for the horizontal flux is `1.0e-3`.
    These limits apply to the test cases in `test/test_darcy_elimination.jl`.

**Where this is checked.** `test/test_darcy_elimination.jl`, `test/test_dehydration_darcy_coupling.jl`, and `test/test_numerics.jl`.

---

## How UMFPACK checks a solution

Erebus checks how closely the solution satisfies each heat or flow equation.
A small imbalance can still give a large relative error in a weak water flux.

Let $L$ be the matrix, $S$ the solution and $R$ the right side.
The residual $r=R-LS$ measures the imbalance in the units of each equation.
For column $j$, let $m_j$ be the largest absolute value of its field over all nodes.
Heat has 1 field and flow has 4 or 6, depending on Darcy elimination.
The largest scaled imbalance over rows $i$ gives the dimensionless residual

$$\eta_\mathrm{row} = \max_i \frac{|r_i|}{\max\left(\sum_j |L_{ij}| m_j + |R_i|,\epsilon\right)} .$$

Here $\epsilon$ is `eps(Float64)`, a numerical floor for a small denominator.
The acceptance limit is `1.0e-8`.

- At or below the limit, Erebus keeps the solution unchanged.
- For a finite residual above the limit, Erebus uses the same factors to solve $L \delta S = r$.
  It adds the correction $\delta S$ to $S$ and checks again.
  It stops at the first acceptable solution and tries at most 2 corrections.
- A nonfinite result or a residual above the limit after both corrections stops an ordinary linear solve.

The hydrofracture Newton iteration can discard a failed attempt and try another method.
Its separate check of a candidate requires a residual strictly below the limit.
The [run summary](../reference/api_simulation.md#UMFPACK-run-summary) includes these linear solves.

The [joint solve](nonlinear_iterations.md#Joint-Solution-of-Flow,-Yield-Viscosity,-and-Fracture-Resistance) checks the linear residual in the flow pass that tests a candidate solution.
The initial flow estimate, the Newton step and the estimate of perturbation growth use separate factorizations.
These operations bypass the linear residual check and its counters.
The joint iteration checks the residual of the coupled flow equations separately.

**Where this is checked.** `test/test_direct_solver_residual.jl` checks the limit and the number of corrections on systems with known solutions.

### What the limit means for a weak Darcy flux

In the 6-field system the solver checks a separate equation for each face flux.
The 4-field system reconstructs flux from pressure, so the estimate below does not apply to it.

!!! details "Flux error at fixed pressure"
    Hold the pore pressure on both sides of a face at the peak value $P$ and set gravity to zero.
    The face resistance is $\eta_f / k_\phi$, where $\eta_f$ is fluid viscosity and $k_\phi$ is permeability.
    For grid spacing $h$, the two pressure terms cancel in the residual but contribute $2P/h$ to its scale.
    If they dominate the scale, the flux error at the limit is approximately $10^{-8}(2P/h)k_\phi/\eta_f$.

    With $P=10$ MPa, $h=4375$ m, $k_\phi=10^{-13}$ m² and $\eta_f=10^{-3}$ Pa s, this gives $4.57 \times 10^{-15}$ m/s.
    This is about 0.14 m per million years.
    The estimate gives no general bound when pressure and flux vary together.

See [the weak flux comparison](../validation/spherical_momentum.md#Weak-Darcy-flux-in-cases-A-and-B) for the effect of a correction on two momentum systems.

---

## Matrix-Free Operators and Experimental Accelerators

### Preconditioned Krylov and Geometric Multigrid Solvers

On extreme planar grids where direct LU factors exceed host RAM, experimental iterative Krylov solvers (`fgmres`, `gmres`, `bicgstab`) can replace direct factorization when 3-D spherical flow weights are turned off:
- **Matrix-free stencil operators** compute each Krylov matrix-vector product directly from grid properties.
  Allow memory for the sparse flow and thermal matrices, which the simulation still allocates and assembles.
- **Block-Schur preconditioning** approximates the coupled saddle-point inverse by separating viscous velocity momentum from the pressure Schur complement, while thermal solves use diagonal Jacobi scaling.
- **Geometric multigrid V-cycles** build a coarse-grid hierarchy with harmonic viscosity and Darcy-drag coarsening, arithmetic density and porosity coarsening, volume-weighted restriction, and decoupled damped-Jacobi or Red-Black Gauss-Seidel smoothers.

### Experimental GPU Kernels and Distributed MPI Primitives

Standalone device kernels and distributed-memory halo primitives exist as tested components outside the main time-stepping loop:
- **Device-agnostic GPU kernels** implement tiled matrix-free stencil actions and multigrid V-cycle smoothers for GPU arrays.
- **Distributed 2-D MPI primitives** provide Cartesian subdomain ghost-halo exchanges, distributed Krylov inner products, and mass-conserving rank-to-rank marker migration.

!!! details "Experimental flags, restrictions, and package extensions"
    For iterative flow solves, set `solver.experimental = true` and `geometry.spherical_flow = false`.
    Set `solver.hydromech_solver` to `"iterative"` or `"matrix_free"`.
    The latter requires `solver.darcy_elimination = true` and rejects active hydrofracture or venting.
    The default `solver.preconditioner` is `"block_schur"`.
    You can also choose `"none"` or `"diagonal"`, or `"multigrid"` with the matrix-free operator.

    GPU kernels (`src/numerics/gpu_kernels.jl`, adapters in `ext/ErebusCUDAExt.jl`, `ErebusAMDGPUExt.jl`, `ErebusMetalExt.jl`) reject `Float64` on Apple Silicon `Metal.jl` with `ArgumentError`.
    MPI primitives (`ext/ErebusMPIExt.jl`: `DistributedGridTopology2D`, `exchange_halos!`, `migrate_markers!`) are standalone; setting `mpi.enable = true` throws `ArgumentError` in `init_simulation` and `ErrorException` in `simulation_loop`.

**Where this is checked.** `test/test_iterative_solver.jl`, `test/test_multigrid.jl`, `test/test_gpu_acceleration.jl`, and `test/test_distributed_mpi.jl`.
