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
- **SuiteSparse UMFPACK (default):** runs deterministically on a single CPU thread, reuses symbolic analysis while refactorizing numerically on inner plastic passes, and preserves exact bitwise reproducibility on checkpoint restarts.
- **64-bit Intel oneMKL PARDISO (available on `x86_64` Linux when `MKL_jll` is loaded):** factors large grids on multiple OpenMP threads using cached nested-dissection symbolic ordering, monitoring the row-scaled backward residual to trigger fresh symbolic analysis or abort an ill-conditioned step. Parallel OpenMP reductions depend on thread count and cached symbolic state, so PARDISO runs are physically equivalent but not bitwise identical on restarts.

!!! details "Residual monitor, zero-copy CSR transpose, and 6-variable stencil diagrams"
    In TOML configs, `solver.direct_solver` accepts `"umfpack"`, `"mkl_pardiso"`, or `"auto"` (stored as `Symbol`s in `SimulationConfig`).
    `ErebusMKLJllExt` passes 1-based Julia `SparseMatrixCSC{Float64,Int64}` buffers directly to `:pardiso_64` as $\mathbf{L}^T$ in Compressed Sparse Row (CSR) layout with `iparm[12] = 2` ($(\mathbf{L}^T)^T\mathbf{S} = \mathbf{R}$ without copying), `iparm[2] = 2` METIS nested dissection, two-stage iterative refinement (`iparm[8]` tries up to `2` passes first and escalates to `solver.pardiso_max_refine`, default `20`, range `0` to `30`, on the existing LU factors when $\eta_\mathrm{row} > 10^{-10}$), and row-scaled backward residual monitor $\eta_\mathrm{row} = \max_i |r_i| / \max(\sum_j |L_{ij}|\,\|\mathbf{S}_{\mathrm{dof}(j)}\|_\infty + |R_i|, \epsilon)$ (re-analyzing above $10^{-10}$ and aborting above $10^{-8}$).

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

## How UMFPACK checks a solution

A small error in the balance of forces can hide a large relative error in a weak water flux.
Erebus checks each equation after a direct solve for flow or heat.
It scales the velocity terms by the peak velocity and the pressure terms by the peak pressure.

For the matrix $L$, solution $u$ and right side $R$, the residual vector is $r = R - Lu$.
Each entry measures the imbalance in the units of its equation.
For column $j$, let $m_j$ be the largest absolute value of its field over all nodes.
Heat has 1 field and flow has 4 or 6, depending on Darcy elimination.
The largest scaled imbalance over rows $i$ gives the dimensionless residual

$$\eta = \max_i \frac{|r_i|}{\max\left(\sum_j |L_{ij}| m_j + |R_i|,\epsilon\right)} .$$

Here $\epsilon$ is `eps(Float64)`, a numerical floor for a vanishing denominator.
The acceptance limit is `1.0e-8`.

- At or below the limit, Erebus keeps the solution unchanged.
- Above the limit, Erebus uses the same factors to solve $L \delta u = r$ for a correction $\delta u$.
  It adds the correction to $u$ and checks the residual again.
  It stops at the first acceptable solution and tries at most 2 corrections.
- A nonfinite result or a residual above the limit after both corrections stops an ordinary solve.

The hydrofracture Newton iteration can discard a failed attempt and try another method.
Its separate check of a candidate requires a residual strictly below the limit.
The [run summary](../reference/api_simulation.md#UMFPACK-run-summary) counts linear solves, including those in Newton attempts.

!!! details "What the residual means for a small Darcy flux"
    Consider a face with equal pore pressures $P$ on both sides, no gravity and grid spacing $h$.
    Hold both pressures fixed and vary only the Darcy flux.
    For permeability $k$ and fluid viscosity $\mu$, the drag coefficient is $\mu/k$.
    The pressure terms cancel in the residual but contribute $2P/h$ to the row scale for uniform pressure.
    When these terms dominate the scale, the flux error at the limit is approximately $10^{-8}(2P/h)k/\mu$.

    With $P = 10$ MPa, $h = 4375$ m, $k = 10^{-13}$ m² and $\mu = 10^{-3}$ Pa s, this gives $4.57 \times 10^{-15}$ m/s.
    This is about 0.14 m per million years.
    The estimate assumes fixed pressure and gives no general bound on the flux error in the coupled system.

    Consider 2 spherical momentum systems with 6 fields and 33 nodes per side.
    The peak reference fluxes were $3.65 \times 10^{-20}$ and $5.14 \times 10^{-19}$ m/s.
    A separate SuperLU solve with residuals in 60-digit decimal arithmetic supplied each reference.
    For each flux component, we divided the largest absolute error by the peak absolute reference value of that component.
    The larger of the 2 ratios fell from 26.6 to $4.32 \times 10^{-6}$ in the first system after 1 correction.
    In the second it fell from 9.03 to $2.91 \times 10^{-6}$.
    These examples depend on the factors and floating-point arithmetic.

**Where this is checked.** [Spherical momentum](../validation/spherical_momentum.md) compares solutions with and without Darcy elimination.
The tests in `test/test_direct_solver_residual.jl` check the limit and the number of corrections on systems with known solutions.

---

## Analytical Darcy Elimination (4-Variable System)

In the discrete face Darcy equations, hydraulic drag multiplies each Darcy flux strictly on the matrix diagonal with no cross-coupling between neighboring flux faces.
Algebraic substitution can therefore eliminate both Darcy flux components before matrix assembly and reconstruct them directly from the solved pore-pressure field afterward:

$$q_{xD,ij} = \frac{1}{R_{x,ij}}\left(\rho_{f,ij}g_{x,ij} - \frac{P_{f,i,j+1} - P_{f,ij}}{\Delta x}\right), \qquad q_{yD,ij} = \frac{1}{R_{y,ij}}\left(\rho_{f,ij}g_{y,ij} - \frac{P_{f,i+1,j} - P_{f,ij}}{\Delta y}\right)$$

Here $R_x = \eta_f/k_{\phi,x}$ and $R_y = \eta_f/k_{\phi,y}$ are the face Darcy drag resistances in $\text{Pa}\cdot\text{s/m}^2$.
Substituting these two expressions into fluid continuity collapses the Darcy rows into a standard 5-point elliptic Laplacian on pore-fluid pressure $P_f$ and shrinks the system from 6 to 4 unknowns per cell ($[v_x, v_y, P_t, P_f]^T$).
Enabling 4-variable Darcy elimination lowers LU factor memory and solve time on fine $1025\times 1025$ grids while reproducing 6-variable pressures and reconstructed Darcy fluxes to better than $10^{-8}$ relative accuracy on unfractured solves.

!!! details "Configuration key and spherical-weight preservation"
    Set `solver.darcy_elimination = true` (`reconstruct_darcy_fluxes!` recovers $(q_{xD}, q_{yD})$ after the solve, maintaining $< 10^{-8}$ relative parity unfractured and $< 10^{-3}$ during active nonlinear hydrofracturing; spherical face weights $m_F$ carry through identically when `geometry.spherical_flow = true`).

**Where this is checked.** `test/test_darcy_elimination.jl`, `test/test_dehydration_darcy_coupling.jl`, and `test/test_numerics.jl`.

---

## Matrix-Free Operators and Experimental Accelerators

### Preconditioned Krylov and Geometric Multigrid Solvers

On extreme planar grids where direct LU factors exceed host RAM, experimental iterative Krylov solvers (`fgmres`, `gmres`, `bicgstab`) can replace direct factorization when 3-D spherical flow weights are turned off:
- **Matrix-free stencil operators** evaluate matrix-vector products directly from 2-D physical property arrays in parallel column sweeps without allocating sparse CSC matrices.
- **Block-Schur preconditioning** approximates the coupled saddle-point inverse by separating viscous velocity momentum from the pressure Schur complement, while thermal solves use diagonal Jacobi scaling.
- **Geometric multigrid V-cycles** build a coarse-grid hierarchy with harmonic viscosity and Darcy-drag coarsening, arithmetic density and porosity coarsening, volume-weighted restriction, and decoupled damped-Jacobi or Red-Black Gauss-Seidel smoothers.

### Experimental GPU Kernels and Distributed MPI Primitives

Standalone device kernels and distributed-memory halo primitives exist as tested components outside the main time-stepping loop:
- **Device-agnostic GPU kernels** implement tiled matrix-free stencil actions and multigrid V-cycle smoothers for GPU arrays.
- **Distributed 2-D MPI primitives** provide Cartesian subdomain ghost-halo exchanges, distributed Krylov inner products, and mass-conserving rank-to-rank marker migration.

!!! details "Experimental flags, restrictions, and package extensions"
    Iterative solvers require `solver.experimental = true`, `geometry.spherical_flow = false`, and `solver.hydromech_solver = :iterative` or `:matrix_free` (`:matrix_free` also requires `solver.darcy_elimination = true` and rejects `poroelasticity.hydrofracture` and `venting.active` with `ArgumentError`; `solver.preconditioner = :multigrid` or `BlockSchurPreconditioner`).

    GPU kernels (`src/numerics/gpu_kernels.jl`, adapters in `ext/ErebusCUDAExt.jl`, `ErebusAMDGPUExt.jl`, `ErebusMetalExt.jl`) reject `Float64` on Apple Silicon `Metal.jl` with `ArgumentError`.
    MPI primitives (`ext/ErebusMPIExt.jl`: `DistributedGridTopology2D`, `exchange_halos!`, `migrate_markers!`) are standalone; setting `mpi.enable = true` throws `ArgumentError` in `init_simulation` and `ErrorException` in `simulation_loop`.

**Where this is checked.** `test/test_iterative_solver.jl`, `test/test_multigrid.jl`, `test/test_gpu_acceleration.jl`, and `test/test_distributed_mpi.jl`.
