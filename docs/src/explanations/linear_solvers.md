# Linear System Solvers

How does `Erebus.jl` assemble and solve the large sparse linear systems of each time step?
Each step solves a coupled Stokes-Darcy system for velocities and pressures and an implicit thermal system for temperature.
This page explains monolithic sparse assembly, algebraic 4-variable Darcy condensation, direct LU solvers, and experimental Krylov, multigrid, GPU, and MPI operators.

Staggered-grid geometry and spherical face weights appear in [Discretization & Numerics](discretization_numerics.md).
Nonlinear Picard and Anderson loops appear in [Nonlinear Iterations & Timesteps](nonlinear_iterations.md).

---

## Monolithic Hydro-Mechanical System Assembly

How is the coupled Stokes-Darcy linear system assembled and solved, and what symbolic structure is reused between solves?
The short answer: `Erebus.jl` builds a fixed Compressed Sparse Column (CSC) sparsity pattern once per grid size and refills non-zero values in parallel over grid columns.
It then solves $\mathbf{L}\mathbf{u} = \mathbf{R}$ by lower-upper (LU) factorization using single-thread SuiteSparse UMFPACK (`:umfpack`) or multi-threaded 64-bit Intel Math Kernel Library (oneMKL) PARDISO (`:mkl_pardiso`).
In TOML files solver options are strings (such as `"umfpack"`), while `SimulationConfig` stores them as Julia `Symbol`s (`:umfpack`).

Each grid cell holds six scalar unknowns.
In 6-variable form, $\mathbf{u} = [v_x, v_y, P_t, q_{xD}, q_{yD}, P_f]^T$ pairs $x/y$ mixture momentum, poroelastic total continuity, $x/y$ Darcy flux laws, and compressible fluid continuity.
The initial workspace pass allocates a fixed CSC sparsity pattern retaining zero-valued stencil slots when viscosities or Dirichlet rows change, enabling subsequent assemblies to write directly into CSC value slots in parallel over grid columns.

- **SuiteSparse UMFPACK (`solver.direct_solver = :umfpack`, default).** Runs on 1 thread, strips explicit zeros on a working copy, runs fresh symbolic analysis at the start of each time step, and reuses `lu!` numeric refactorization on inner nonlinear passes, preserving bitwise parity on checkpoint restarts.
- **64-bit Intel oneMKL PARDISO (`solver.direct_solver = :mkl_pardiso` or `:auto` with `MKL_jll` on `x86_64` Linux).** Retains symbolic nested-dissection analysis over the run, repeats symbolic analysis on domain telescoping or if the row-scaled backward residual exceeds $10^{-10}$, and stops any solve exceeding $10^{-8}$:

$$\eta_\mathrm{row} = \max_{1 \le i \le n,\;|r_i| > 0}\frac{|r_i|}{\max\!\left(\sum_j |L_{ij}|\,\|\mathbf{S}_{\mathrm{dof}(j)}\|_\infty + |R_i|,\;\epsilon\right)}$$

Here $\mathbf{r} = \mathbf{L}\mathbf{S} - \mathbf{R}$, $\|\mathbf{S}_c\|_\infty$ is the grid maximum of field component $c$, and $\epsilon = \texttt{eps(Float64)}$.
Symbolic persistence and parallel OpenMP thread reductions mean PARDISO trajectories are not bitwise identical for different thread counts or restarts.

!!! details "Direct solver internals and staggered stencil diagrams"
    **Zero-copy CSR transpose in `ErebusMKLJllExt`.** PARDISO reads input arrays in Compressed Sparse Row (CSR) layout; passing 1-based Julia `SparseMatrixCSC{Float64,Int64}` arrays directly to `:pardiso_64` describes $\mathbf{L}^T$ in CSR, and `iparm[12] = 2` solves $(\mathbf{L}^T)^T\mathbf{S} = \mathbf{R}$ without copying or transposing (`iparm[2] = 3` nested dissection, `iparm[8]` iterative refinement cap `solver.pardiso_max_refine`, `iparm[24] = 1` two-level thermal factorization, deterministic `phase = -1` release of `ws.hydromech_cache` and `ws.thermal_cache`).

    **Staggered 6-variable stencil topologies (column stride `6*Ny1`).**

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
       P1 (kpf) -------- qxD (kqx) -------- P2 (kpf+6*Ny1)
       P1 (kpf) | qyD (kqy) | P2 (kpf+6)
    ```

**Where this is checked.** `test/test_numerics.jl`, `test/test_highres_stokes_skip.jl`, and [High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md).

---

## Analytical Darcy Elimination (4-Variable System)

How does `solver.darcy_elimination = true` cut matrix size and LU factorization memory at machine precision?
The short answer: because Darcy drag coefficients $R_x = \eta_f/k_{\phi,x}$ and $R_y = \eta_f/k_{\phi,y}$ appear strictly on the diagonal of the Darcy flux equations, `Erebus.jl` eliminates $q_{xD}$ and $q_{yD}$ algebraically in $\mathcal{O}(N)$ operations before assembly and reconstructs them afterward.

From the face Darcy balance $R_x q_{xD} + \partial_x P_f = \rho_f g_x$ and $R_y q_{yD} + \partial_y P_f = \rho_f g_y$, discrete face discharges are:

$$q_{xD,ij} = \frac{1}{R_{x,ij}}\left(\rho_{f,ij}g_{x,ij} - \frac{P_{f,i,j+1} - P_{f,ij}}{\Delta x}\right), \qquad q_{yD,ij} = \frac{1}{R_{y,ij}}\left(\rho_{f,ij}g_{y,ij} - \frac{P_{f,i+1,j} - P_{f,ij}}{\Delta y}\right)$$

Substituting $q_{xD,ij}$ and $q_{yD,ij}$ directly into discrete fluid continuity $\nabla \cdot \mathbf{q}_D = (q_{xD,ij} - q_{xD,i,j-1})/\Delta x + (q_{yD,ij} - q_{yD,i-1,j})/\Delta y$ yields a 5-point elliptic Laplacian stencil on $P_f$ (weighted by spherical face multipliers $m_F$ when `geometry.spherical_flow = true`).
The unknown vector drops to 4 fields per cell, $\mathbf{u}_4 = [v_x, v_y, P_t, P_f]^T$.
This cuts 64-bit PARDISO LU factor memory and solve time on $1025\times 1025$ grids while `reconstruct_darcy_fluxes!` recovers $(q_{xD}, q_{yD})$ to $< 10^{-8}$ relative equivalence with the 6-variable system.

**Where this is checked.** `test/test_darcy_elimination.jl`, `test/test_dehydration_darcy_coupling.jl`, and `test/test_numerics.jl` verify 4-variable versus 6-variable equivalence.

---

## Matrix-Free Operators and Preconditioned Krylov Solvers

### Matrix-Free Stencils, Block-Schur, and Geometric Multigrid

When sparse direct LU factorization exceeds host memory at extreme resolutions, what iterative alternatives exist in `Erebus.jl`?
The short answer: when `solver.experimental = true` and `geometry.spherical_flow = false`, setting `solver.hydromech_solver` to `:iterative` or `:matrix_free` enables Krylov solvers (`fgmres`, `gmres`, `bicgstab`) preconditioned by Block-Schur or geometric multigrid V-cycles.

- **Matrix-free operators (`MatrixFreeStokesDarcyOperator`, `MatrixFreeThermalOperator`).** Evaluate $\mathbf{y} = \mathbf{A}\mathbf{x}$ directly on 2-D property arrays in thread-parallel column sweeps without allocating CSC index or value buffers (`:matrix_free` requires `solver.darcy_elimination = true` and refuses `poroelasticity.hydrofracture` and `venting.active` with `ArgumentError`).
- **Block-Schur and Jacobi preconditioning (`BlockSchurPreconditioner`).** Decouples velocity momentum (scaled by inverse diagonal viscosity terms) from the pressure Schur complement (scaled by a discrete Laplacian approximation).
  Thermal solves use exact diagonal Jacobi preconditioning.
- **Geometric multigrid (`solver.preconditioner = :multigrid`).** Builds a coarse-grid hierarchy ($\Delta x_{l+1} = 2\Delta x_l$) using harmonic coarsening (`coarsen_property_harmonic`, excluding zero/ghost nodes) for viscosities and Darcy drag, arithmetic coarsening (`coarsen_property_arithmetic`) for densities and porosities, conservative volume-weighted restriction ($R = \frac{1}{4}P^T$), staggered bilinear/piecewise-constant prolongation, and decoupled damped-Jacobi or Red-Black Gauss-Seidel smoothers on $(v_x, v_y)$ and $P_f$.

**Where this is checked.** `test/test_iterative_solver.jl` and `test/test_multigrid.jl` test matrix-free operator actions, smoother decay, and Krylov convergence.

### Experimental GPU Kernels and Distributed MPI Primitives

Which hardware-accelerated and distributed-memory primitives are implemented, and what runtime boundaries guard them?
The short answer: `KernelAbstractions.jl` kernels in `src/numerics/gpu_kernels.jl` implement device-agnostic matrix-free and multigrid stencils, while package extensions transfer arrays onto `CUDA.jl`, `AMDGPU.jl`, and `Float32` `Metal.jl` devices.
Separately, `MPI.jl` implements 2-D Cartesian subdomain halo and marker-migration primitives that are not yet wired into `simulation_loop`.

- **GPU device kernels (`src/numerics/gpu_kernels.jl`, with `to_device` adapters in `ext/ErebusCUDAExt.jl`, `ErebusAMDGPUExt.jl`, `ErebusMetalExt.jl`).** Evaluate 16x16 tiled stencil actions (`mul_device!`), diagonals (`compute_operator_diagonal_device`), race-free 16-to-1 gather restriction (`restrict_4var_device!`), staggered prolongation (`prolongate_4var_device!`), and pre-allocated V-cycle smoothers (`smooth_velocity_device!`, `smooth_darcy_device!`).
  Because Apple Silicon GPUs lack hardware `Float64`, passing `Float64` arrays to `Metal.jl` throws an `ArgumentError` requiring `Float32`.
- **Distributed 2-D MPI primitives (`ext/ErebusMPIExt.jl`).** Implement `DistributedGridTopology2D` (`MPI.Cart_create`), non-blocking 2-pass cardinal+corner ghost exchanges (`exchange_halos!`), overlapped `DistributedStokesDarcyOperator` actions, `MPI.Allreduce` Krylov inner products (`distributed_dot`, `distributed_norm`), and mass-conserving rank-to-rank particle transfer (`migrate_markers!` via `MPI.Alltoallv!`).
  Full time-loop orchestration is not yet active: setting `mpi.enable = true` throws `ErrorException` at the entry of `simulation_loop` and `ArgumentError` in `init_simulation`.

**Where this is checked.** `test/test_gpu_acceleration.jl` and `test/test_distributed_mpi.jl` verify kernel parity, halo exchanges, and marker migration conservation.
