# Discretization and Numerical Methods

This page explains the numerical algorithms and spatial discretization techniques employed in `Erebus.jl`.

---

## The Staggered Finite-Difference Grid

`Erebus.jl` uses a 2D Cartesian staggered grid arrangement to avoid spurious pressure-velocity checkerboard oscillations:

```text
    (i,j)---------Vy(i,j+1/2)---------(i,j+1)
      |                                  |
      |                                  |
   Vx(i+1/2,j)       P, Pf(i+1/2,j+1/2)  Vx(i+1/2,j+1)
      |              T, phi              |
      |                                  |
    (i+1,j)-------Vy(i+1,j+1/2)-------(i+1,j+1)
```

- **P Nodes (Cell Centers)**: Total solid pressure $P_t$, fluid pore pressure $P_f$, temperature $T$, porosity $\phi$, normal deviatoric stress $\sigma_{xx}$ (with $\sigma_{yy} = -\sigma_{xx}$ from the 2D traceless deviatoric relation), and material phase fractions.
- **Vx Nodes (Vertical Cell Faces)**: Horizontal solid velocity $v_x$ and horizontal Darcy fluid discharge $q_{xD}$.
- **Vy Nodes (Horizontal Cell Faces)**: Vertical solid velocity $v_y$ and vertical Darcy fluid discharge $q_{yD}$.
- **Basic Nodes (Cell Vertices)**: Shear deviatoric stress $\sigma_{xy}$, shear strain rate $\dot{\varepsilon}_{xy}$, and effective shear viscosity $\eta$.

---

## The Marker-in-Cell (MIC) Method

Material properties, temperature, hydration state, and porosity are carried on thousands of Lagrangian markers that advect through the Eulerian grid:

1. **Marker to Grid Interpolation**:
   Marker properties are projected onto adjacent staggered grid nodes using 4-point bilinear weighting:
   $$w_{ij} = \left(1 - \frac{|\Delta x|}{\Delta x_{\text{cell}}}\right) \left(1 - \frac{|\Delta y|}{\Delta y_{\text{cell}}}\right)$$
   By default (`solver.p2m_mode = :tiled`), `interpolate_markers_to_grid!` executes a two-phase 4-color tiled scatter (`bin_markers_into_tiles!` and `_scatter_tiled_p2m_tile!`). Markers are binned into coarse tiles of $T \times T$ cells (`solver.tile_size`, default $T = 4$) and processed in four independent color passes ($2 \times 2$ stride) so adjacent tiles never share staggered boundary nodes, scattering directly into the master grid arrays without thread-local grid duplication.
   The initial marker lattice holds `grid.markers_per_cell_x` by `grid.markers_per_cell_y` markers per cell (default $4 \times 4$, minimum $2 \times 2$).
   When `solver.p2m_mode = :tiled`, `perform_thermochemical_reaction!` uses the same 4-color tiled scatter (`ws.p2m`), which produces identical P-node reaction source grids across thread counts.

2. **Marker Temperature Update**:
   Each marker takes the temperature change of the four nodes around it. A cold rock marker in a cell where flow brings in hotter rock can take this cooling step after step while the node stays warm, because the next projection warms the node and not the marker. Conduction creates no local minimum. The pore fluid term can bring a node down only toward an upstream node, while the sum in item 5 stays at or below 1. So `limit_marker_temperature_increment!` keeps each rock marker at or above $\min(T_m, T_\text{nodes}^{\text{end}})$, the lower of its own temperature and the temperatures of its nodes at the step end.

   The rejected cooling goes to the other rock markers at the same nodes, weighted by their heat capacity and, under the spherical metric, their out-of-plane length, so the heat of the step does not change. Where no other rock marker can take it, the heat is not delivered.

   Heating has no such bound, because a heat source can raise a marker above its nodes.
   Sticky-air markers take the plain increment, because the next step resets them to the ambient temperature.
   Subgrid diffusion (from step 2, with $\Delta t > 0$) adds its own part to the grid increment, and the limit then acts in two stages.
   First, the subgrid part stops at the floor $T_\text{floor} = \min(T_m^{\text{start}}, T_\text{nodes}^{\text{start}})$, and its rejected cooling goes to the other rock markers in the same way.
   Here $T_m^{\text{start}}$ is the marker temperature before subgrid diffusion, and $T_\text{nodes}^{\text{start}}$ are its node temperatures at the step start.
   Second, the increment from the solve takes the bound above, from the marker temperature after the first stage.
   The relaxation can still move a hot marker down to its nodes.
   Where this floor acts in a cell whose rock markers are all at their floor, the rejected cooling has no receiver and is not delivered, as above.

3. **Subgrid Diffusion**:
   Subgrid diffusion relaxes marker temperatures (`dsubgridt`, default 1) and marker stresses (`dsubgrids`, default 0, off) toward the grid.
   From the second step on, a marker takes only the grid increment $\Delta T$, so the difference between the marker temperature and the grid temperature at its position adds up over the steps.
   Where sticky air shares a node with rock, or where the conductivity or heat capacity changes sharply, this difference can grow to hundreds of kelvin without subgrid diffusion.
   When `dsubgridt > 0`, `apply_subgrid_temperature_diffusion!` corrects each rock marker by
   $$\delta T_m = \left(T_m - T_{\text{grid}}(x_m, y_m)\right) \left[\exp\left(-d_{\text{subgridt}} \frac{k_m \Delta t}{(\rho c_p)_m} \, 2\left(\frac{1}{\Delta x^2} + \frac{1}{\Delta y^2}\right)\right) - 1\right]$$
   where $k_m$ and $(\rho c_p)_m$ are the marker conductivity and volumetric heat capacity of the step (with the latent heat term when melting is on), and $T_{\text{grid}}$ is the grid temperature of the step start at the marker.
   The heat-capacity-weighted node mean of the corrections is subtracted from the grid increment.
   So without the spherical metric the relaxation and the cold floor do not change the sum of $(\rho c_p)_m \Delta T_m$ over rock markers, unless the floor rejects heat that it does not hand on to another marker within its 4 passes (`max_passes`).
   Sticky-air markers take no part, because the next step resets them to the ambient temperature.
   Limits:
   the relaxation time is the diffusion time of one cell, so for low-conductivity rock on a coarse grid it removes only a small part of the difference at each step.
   In the porous shell case (dry porosity, $R_p$ = 20 km, 20 steps of 50 kyr) the largest difference is 32 K at Nx 65 and 84 K at Nx 33 (119 K and 146 K without subgrid diffusion).
   The weights are the 2-D bilinear weights, also under the spherical metric, so the rock heat weighted by the out-of-plane length $2r$ is not kept exactly; the error grows as $\Delta x / r$ toward the centre.
   When `dsubgrids > 0`, `apply_subgrid_stress_diffusion!` relaxes marker deviatoric stresses ($\sigma_{xx,m}, \sigma_{xy,m}$) toward interpolated staggered-grid stresses over the local Maxwell viscoelastic relaxation timescale $\tau_{\text{Maxwell},m} = \eta_{vp,m} / G_m$:
   $$\Delta \sigma_{\text{subgrid},m} = \left(\sigma_{\text{grid}}(x_m, y_m) - \sigma_m\right) \left[1 - \exp\left(-d_{\text{subgrids}} \frac{\Delta t \, G_m}{\eta_{vp,m}}\right)\right]$$
   where $\eta_{vp,m}$ is the marker viscoelastic viscosity (`etavpm`, falling back to the phase viscosity `etasolidm[tm]`) and $1 / G_m$ is the inverse marker shear modulus (`inv_gggtotalm[m]`, initialized from `gggsolidm[tm]`).

4. **Marker Advection**:
   Markers move with the solid velocity field using a 4th-order Runge-Kutta scheme (`move_markers_rk4!`) with 2nd-order continuity-based parabolic spatial velocity corrections.
   Markers keep their temperature in this step.

5. **Pore Fluid Heat**:
   Pore fluid heat transport enters the thermal solve as a source at each interior pressure node (`compute_fluid_advection_heat!`), at the temperature of the start of the step.
   Each face with inflow adds $(\rho c_p)_f(T_\mathrm{up})\,|q_D|\,(T_\mathrm{up} - T)/h$, the first-order upwind form of $-(\rho c_p)_f\,\mathbf{q}_D \cdot \nabla T$ in the frame of the solid, where $(\rho c_p)_f$ is the volumetric heat capacity of the pore fluid.
   Taken alone, this source brings a node no lower or higher than its upstream nodes while the sum over inflow faces of $(\rho c_p)_f(T_\mathrm{up}) |q_D| \Delta t / (\rho c_p\, h)$, with the bulk $\rho c_p$ of the node, stays at or below 1. The adaptive time step enforces this sum: it limits $\Delta t$ to the inverse of the largest inflow rate over the nodes (`fluid_advection_inflow_rate`), from the Darcy fluxes that set the step.
   The form adds a numerical diffusivity of about $|q_{xD}| \Delta x / 2$ in $x$ and $|q_{yD}| \Delta y / 2$ in $y$, scaled by the ratio of fluid to bulk heat capacity.
   With `geometry.spherical_flow = true`, each inflow face rate takes the face multiplier $m_F$ (see [Spherical Momentum and the Out-of-Plane Stress](#Spherical-Momentum-and-the-Out-of-Plane-Stress)).

6. **Grid-to-Marker Pressure Interpolation and Hydrostatic Initialization**:
   At simulation initialization (`setup_simulation_markers_and_state`), interior planetesimal markers ($\mathrm{tm} < 3$) are initialized with an analytical hydrostatic pressure profile in `pfm0`:
   $$P_{\text{hydro}}(r) = P_{\text{amb}} + c_{\text{grav}} \pi G \rho_s^2 \left(R_p^2 - r^2\right)$$
   with $c_{\text{grav}} = 2/3$ for `:enclosed_mass` spherical gravity and $c_{\text{grav}} = 1$ for unscaled `:poisson2d` cylindrical initialization, where $\rho_s = \rho_{\text{grain},m}(1 - \phi_m)$ is the local marker bulk solid density (`rhosolidm[tm[m]] * (1 - phim[m])`).
   At the completion of every Stokes-Darcy solve, `update_marker_pressures!` interpolates the solved P-node pressure field `pf` onto `pfm0` for all active markers using 4-point bilinear weights. This updates the pressure state for phase equilibria, melting curves, and volatile solubility laws even when hydration reactions (`reaction.active`) are disabled.

---

## Monolithic Hydro-Mechanical System Assembly

The coupled Stokes-Darcy equations are assembled into a single monolithic sparse linear system:

$$\mathbf{L} \mathbf{u} = \mathbf{R}$$

where the unknown solution vector $\mathbf{u}$ contains six scalar degrees of freedom per grid cell (two velocities, total pressure, two Darcy fluxes, and fluid pressure):
$$\mathbf{u} = \begin{bmatrix} v_x \\ v_y \\ P_t \\ q_{xD} \\ q_{yD} \\ P_f \end{bmatrix}$$

- **$v_x, v_y$ Rows**: Discretized momentum conservation in the $x$ and $y$ directions.
- **$P_t$ Row**: Discretized total continuity with poroelastic compaction coupling.
- **$q_{xD}, q_{yD}$ Rows**: Discretized Darcy flux relations.
- **$P_f$ Row**: Discretized fluid continuity with matrix and fluid compressibility terms.

How is the linear system solved, and what is reused from one solve to the next?
A direct sparse solver first analyses which entries of the matrix are non-zero (the symbolic analysis) and then computes the numerical LU factors (the numeric factorization).
Erebus keeps the workspace pattern of non-zero entries fixed, so later assemblies and solves can reuse that structure.

The first workspace assembly builds a fixed compressed sparse column (CSC) pattern that keeps zero-valued stencil entries when viscosities or Dirichlet rows change.
Later assemblies write directly into this pre-allocated CSC array in parallel over grid columns, because each column owns its own block of rows.

The default solver, SuiteSparse UMFPACK (`solver.direct_solver = "umfpack"`), runs on 1 thread.
It strips zero-valued slots on a working copy before factorization, repeats its symbolic analysis at the start of each time step, and reuses `lu!` during the nonlinear passes of that step, so a restart from a checkpoint gives bitwise identical results.

With `MKL_jll` loaded on 64-bit `x86_64` Linux, `solver.direct_solver = "mkl_pardiso"` (or `"auto"`) uses multi-threaded Intel oneMKL PARDISO.
PARDISO keeps its symbolic analysis from step to step on the fixed CSC pattern.
It repeats the analysis when the grid resizes (domain telescoping) or when a reused factorization produces a row-scaled backward residual above $10^{-10}$, and it rejects any solve with a row-scaled backward residual above $10^{-8}$.
For row $i$ of $\mathbf{r} = \mathbf{L}\mathbf{S} - \mathbf{R}$, the row-scaled backward residual is
$$\eta_{\text{row}} = \max_{1 \le i \le n,\, |r_i| > 0} \frac{|r_i|}{\max\!\left(\sum_j |L_{ij}| \, \|\mathbf{S}_{\text{dof}(j)}\|_\infty + |R_i|,\; \epsilon\right)}$$
where $\|\mathbf{S}_c\|_\infty$ is the peak magnitude of coupled field component $c$ over the grid and $\epsilon$ is `eps(Float64)`.
Because the symbolic analysis persists across steps and OpenMP threads sum in parallel, PARDISO results are not bitwise identical under different thread counts or checkpoint restarts.

!!! details "Solver implementation details"
    - UMFPACK: `UmfpackLU`, `lu!` for within-step refactorization on a zero-stripped CSC copy, and `ldiv!` into pre-allocated solution buffers.
    - PARDISO: package extension `ErebusMKLJllExt` calling `:pardiso_64` on 1-based `SparseMatrixCSC{Float64,Int64}` arrays with nested-dissection ordering `iparm[2] = 3` and iterative refinement cap `iparm[8]` (`solver.pardiso_max_refine`), plus two-level factorization `iparm[24] = 1` on the thermal system.
    - Transposed CSR solve without matrix copy: PARDISO interprets its input arrays as compressed sparse row (CSR); passing 1-based CSC arrays unchanged describes $\mathbf{L}^T$ in CSR, and `iparm[12] = 2` (Julia 1-based index, MKL Fortran `iparm(12) = 2`) solves $(\mathbf{L}^T)^T \mathbf{S} = \mathbf{R}$ without building a transposed copy.
    - Caches: `ws.hydromech_cache` and `ws.thermal_cache`, released via `phase = -1` at `simulation_loop` exit, inside `reset_workspaces_for_grid!`, on solve failure, and by a garbage-collector finalizer.

### Stencil Topologies

#### 1. Horizontal Momentum ($v_x$ Stencil)

```text
                           kvx-6
                            Vx₂
                             |
               kvy-6     ETA(i-1,j)   kvy+6⋅Ny1-6
                Vy₁      GGG(i-1,j)     Vy₃
                 *       SXY0(i-1,j)     *
                           basic₁
                            ETA₁                       
                            SXY₁
               ETAP(i,j)     |      ETAP(i,j+1)
               GGGP(i,j)     |      GGGP(i,j+1) 
   kvx-6⋅Ny1   SXX0(i,j)    kvx     SXX0(i,j+1)  kvx+6⋅Ny1
     Vx₁---------P₁---------Vx₃---------P₂---------Vx₅
                kpm          |        kpm+6⋅Ny1
               ETAP₁         |        ETAP₂
               SXX₁          |        SXX₂
                          ETA(i,j) 
                kvy       GGG(i,j)     kvy+6⋅Ny1
                Vy₂       SXY0(i,j)      Vy₄
                 *        basic₂          * 
                            ETA₂ 
                            SXY₂
                             |
                           kvx+6
                            Vx₄
                             *
```

#### 2. Vertical Momentum ($v_y$ Stencil)

```text
                           kvy-6
                            Vy₂
                             |
                          ETAP(i,j)
                          GGGP(i,j)
             kvx-6⋅Ny1    SXX0(i,j)     kvx
                Vx₁          P₁         Vx₃
                 *         ETAP₁         *
                            SYY₁
               ETA(i,j-1)   kpm       ETA(i,j)
               GGG(i,j-1)    |        GGG(i,j)
   kvy-6⋅Ny1   SXY0(i,j-1)  kvy       SXY0(i,j)  kvy+6⋅Ny1
     Vy₁-------basic₁-------Vy₃-------basic₂-------Vy₅
               ETA₁          |        ETA₂     
               SXY₁          |        SXY₂
                            kpm+6
                         ETAP(i+1,j)
                         GGGP(i+1,j)
          kvx-6⋅Ny1+6    SXX0(i+1,j)   kvx+6
                Vx₂          P₂        Vx₄
                 *         ETAP₂        *  
                            SYY₂
                             |
                           kvy+6
                            Vy₄
```

#### 3. Solid Continuity ($P_t$ Stencil)

```text
                 kvy-6
                  Vy₁
                   |
                   |
      kvx-6⋅Ny1   kpm       kvx
        Vx₁--------P--------Vx₂
                   |
                   |
                  kvy
                  Vy₂
```

#### 4. Darcy Fluid Continuity ($P_f$ Stencil)

```text
                 qyD₁
                kqy-6
                  |
       qxD₁-------P-------qxD₂
    kqx-6⋅Ny1    kpf      kqx
                  |
                 qyD₂
                 kqy
```

#### 5. Horizontal Darcy Flux ($q_x^D$ Stencil)

```text
       P₁--------qxD--------P₂
      kpf        kqx     kpf+6⋅Ny1
```

#### 6. Vertical Darcy Flux ($q_y^D$ Stencil)

```text
       P₁  kpf
       |
      qyD  kqy
       |
       P₂  kpf+6
```

### Spherical Face Weights in the Continuity Rows

How does a 2-D grid conserve mass like a sphere?
Each flux through a cell face gets a multiplier $m_F = w_F / w_P$.
Here $w_F$ [m] is the out-of-plane width $2r$ at the face, and $w_P$ [m] is a cell weight that stays finite at the planet centre (definition below).
`Erebus.jl` uses these multipliers by default because `geometry.spherical_flow` takes the value of `geometry.spherical_metric`, which defaults to `true`.
Set `geometry.spherical_flow = false` for the unweighted 2-D divergence.

The solid and fluid continuity rows then use the divergence of a 2-D flow through a gap of width $w = 2r$, where $r$ [m] is the distance from the planet centre:

$$\nabla_{\text{sph}} \cdot \mathbf{u} = \frac{1}{w_P} \nabla_{\text{2D}} \cdot (w \mathbf{u})$$

For a radial flow this adds $u_r / r$ to the 2-D divergence, which gives the divergence $\frac{1}{r^2} \partial_r (r^2 u_r)$ of a sphere.
This is the continuity equation of the spherical annulus ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models), Eq. 1 with $d = 2$).
Each of the 4 face terms of a continuity row (velocity $v_x$, $v_y$ in the total pressure row, Darcy flux $q_x^D$, $q_y^D$ in the fluid pressure row) is multiplied by $m_F = w_F / w_P$, with $w_F$ the weight at the face position; the factor 2 of $w$ cancels in $m_F$.
The cell weight $w_P$ is chosen so that the discrete divergence of $(x - x_c, y - y_c)$ is 3 to round-off on every weighted cell.
The weighted rows are the continuity rows inside the anchor rows of the domain edge; anchor and ghost rows keep their form.
Neighbouring cells evaluate $w_F$ at the same face, so the sum of $w_P$ times the discrete divergence over the weighted cells telescopes to the flux through their outer faces.
In the 4-variable system the gravity part of each eliminated Darcy flux takes the weight of its face.
Compaction, compressibility and source terms are volumetric and keep their unweighted form.

### Spherical Momentum and the Out-of-Plane Stress

With `geometry.spherical_flow = true` the momentum rows take the same slice form:

$$\frac{1}{w} \partial_j (w \tau_{ij}) - \tau_{33} \frac{\partial_i w}{w} - \partial_i P_t + \rho g_i = 0, \quad i, j \in \{x, y\}$$

This is the momentum equation of the spherical annulus ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)) with $d = 2$.
The pressure part of the weighted stress divergence cancels against the pressure part of $\sigma_{33}$, so $P_t$ enters as $-\partial_i P_t$ without a weight.
For a radial flow the equation becomes $\partial_r \sigma_{rr} + (2\sigma_{rr} - \sigma_{\phi\phi} - \sigma_{33}) / r + \rho g_r = 0$, the radial momentum balance of a sphere.
With uniform viscosity, no gravity and no stress history, the flow $v_r \propto 1/r^2$ then has a uniform $P_t$.

The deviatoric stress is the 3-D one, $\tau_{ij} = 2 \eta (\dot\varepsilon_{ij} - \delta_{ij} \nabla_3 \cdot \mathbf{u} / 3)$, with the out-of-plane strain rate $\dot\varepsilon_{33} = \mathbf{u} \cdot \nabla w / w$.
The solver stores 2 normal components: $S_{xx} = (\tau_{xx} - \tau_{yy}) / 2$, the component of the 2-D code, and $S_{33} = \tau_{33}$.
Then $\tau_{xx} = S_{xx} - S_{33} / 2$ and $\tau_{yy} = -S_{xx} - S_{33} / 2$.
$S_{33}$ has the visco-elastic update of $S_{xx}$ and its own history on the markers (`s33m`) and the grid (`S330`); an in-plane rotation does not change it.
At a P node $\dot\varepsilon_{33}$ is the weighted divergence of the continuity row minus the 2-D divergence, so a uniform dilation gives $\dot\varepsilon_{xx} = \dot\varepsilon_{yy} = \dot\varepsilon_{33}$ to round-off and no deviatoric stress.
The momentum rows of a velocity node use the face multipliers $m_F = w_F / w_V$ of its own control volume (the construction of $w_P$ above) for the stress fluxes and $\partial_x w / w = (m_E - m_W) / \Delta x$ for the hoop term; $\tau_{33}$ at the node is the mean of the 2 neighbouring P nodes.
The second invariant is $J_2 = S_{xx}^2 + S_{xy}^2 + \frac{3}{4} S_{33}^2$ in the stress update, the yield check and the shear heating $\tau : \tau / (2\eta)$.

The following parts stay on the 2-D disk with the option on:

- Near the centre: a uniform flow across the centre leaves a residual $u_0 \cos\phi / r$ that the out-of-plane terms of a sphere would cancel.
- The face split of the Darcy friction heating and the marker area keep the 2-D form.

Three other face-flux terms take the same multipliers $m_F$ of the P cell:

- The venting surface flux: the conductance $C_F$ of each open surface face of a rock cell becomes $m_F C_F$, as the other faces of its fluid continuity row.
  The rate $m_F C_F (P_f - P_{vent})$ is a loss per 3-D volume, so the drain limit $(\phi - \phi_{min}) / \Delta t$ and the marker porosity update use it unchanged.
- The solid divergence of the compaction pressure in the melt segregation: $\nabla \cdot \mathbf{v}_s$ is the weighted divergence of the continuity rows.
- The pore-fluid heat advection and its explicit time-step bound.
  The heat rate through each inflow face, $(\rho c_p)_f (T_{\text{up}}) |q_D| / h$, is multiplied by $m_F$.
  Here $T_{\text{up}}$ [K] is the upstream temperature, $q_D$ [m/s] is the Darcy flux through the face, and $h$ [m] is the grid spacing across the face.
  When $(\rho c_p)_f$ is constant and the weighted divergence of the Darcy flux is zero, the term moves heat inside the 3-D body and adds no net heat; where that divergence is not zero, the term adds net heat (box below).

!!! details "Heat balance and convergence of the weighted advection"
    For constant $(\rho c_p)_f$ and a discrete spherical divergence-free Darcy field, the 3-D volume sum $\sum_P w_P Q_{\text{fluid},P} \Delta x \Delta y$ telescopes to zero to round-off, where $Q_{\text{fluid},P}$ is the pore-fluid heat source of the P node.
    Away from $r = 0$, $m_F = 1 + \mathcal{O}(\Delta x / r)$, so the weighted operator converges at first order in $L_2$ toward $-(\rho c_p)_f\,\mathbf{q}_D \cdot \nabla T$.
    On the innermost ring of cells around $r = 0$, $m_F - 1 = \mathcal{O}(1)$, while the 3-D cell volume weight $w_P \Delta x \Delta y \propto \Delta x^3$ vanishes at third order (`test/test_fluid_advection_heat.jl`).

The option requires `geometry.spherical_metric = true` and `solver.hydromech_solver = :direct`, and it is refused with `mpi.enable = true`.
The config validation and the hydromechanical solve both check this.
A direct call of an assembly with the option on needs a finite `xcenter` and `ycenter` and grid coordinates that match the field arrays.
A restart cannot change the option, and `load_simulation_state` does not resume from a checkpoint whose configuration has no field `geometry.spherical_flow`.
A checkpoint without the out-of-plane stress (`S33`, `S330`, `DS33`, `s33m`) loads with zeros when the option is off and is refused when it is on.

---

## Analytical Darcy Elimination (4-Variable System)

To reduce computational overhead and memory footprint, the linear momentum equations for Darcy filtration:

$$R_x q_{xD} + \frac{\partial P_f}{\partial x} = \rho_f g_x$$

$$R_y q_{yD} + \frac{\partial P_f}{\partial y} = \rho_f g_y$$

can be substituted directly into the fluid mass conservation equation. Because the Darcy flux degrees of freedom appear with strictly diagonal drag coefficients $R_x = \eta_f / k_{\phi, x}$ and $R_y = \eta_f / k_{\phi, y}$, the fluxes $q_{xD}$ and $q_{yD}$ are eliminated analytically at $\mathcal{O}(N)$ operations prior to matrix assembly or operator evaluation:

$$q_{xD, ij} = \frac{1}{R_{x, ij}} \left(\rho_{f, ij} g_{x, ij} - \frac{P_{f, i, j+1} - P_{f, ij}}{\Delta x}\right)$$

$$q_{yD, ij} = \frac{1}{R_{y, ij}} \left(\rho_{f, ij} g_{y, ij} - \frac{P_{f, i+1, j} - P_{f, ij}}{\Delta y}\right)$$

Substituting these expressions into $\nabla \cdot \mathbf{q}_D$ yields a discrete 5-point Laplacian operator for $P_f$:

$$\nabla \cdot \mathbf{q}_D = \frac{q_{xD, ij} - q_{xD, i, j-1}}{\Delta x} + \frac{q_{yD, ij} - q_{yD, i-1, j}}{\Delta y}$$

This condenses the Stokes-Darcy system from six unknowns per cell ($v_x, v_y, P_t, q_{xD}, q_{yD}, P_f$) to four unknowns per cell ($v_x, v_y, P_t, P_f$):

$$\mathbf{u}_4 = \begin{bmatrix} v_x \\ v_y \\ P_t \\ P_f \end{bmatrix}$$

Following the solution of the 4-variable linear system, the Darcy velocity fields $q_{xD}$ and $q_{yD}$ are reconstructed in $\mathcal{O}(N)$ time with machine-precision fidelity via `reconstruct_darcy_fluxes!`.

---

## Matrix-Free Operators and Preconditioned Krylov Solvers

At grid resolutions exceeding $2049 \times 2049$ nodes ($> 4 \times 10^6$ nodes, $> 1.6 \times 10^7$ 4-field degrees of freedom), storing a global sparse matrix in Compressed Sparse Column (CSC) format requires gigabytes of memory, and sparse direct factorization requires tens to hundreds of gigabytes of RAM.

`Erebus.jl` provides matrix-free operator evaluation (`MatrixFreeStokesDarcyOperator`, `MatrixFreeThermalOperator`) and iterative Krylov solvers (`solve_hydromechanical_iterative!`, `solve_thermal_iterative!`) when `cfg.solver.experimental = true`, `cfg.geometry.spherical_flow = false`, and `cfg.solver.hydromech_solver` is set to `:matrix_free` or `:iterative`:

1. **Matrix-Free Operator Evaluation**:
   The Stokes-Darcy operator action $\mathbf{y} = \mathbf{A} \mathbf{x}$ (`MatrixFreeStokesDarcyOperator`) and the backward-Euler heat conduction operator action (`MatrixFreeThermalOperator`, `apply_thermal_A!`) are evaluated directly on 2D grid property arrays without allocating sparse matrix indices or non-zero value arrays. Thread-parallel column execution yields high cache locality and eliminates memory allocation during solver iterations.

2. **Block-Schur and Diagonal Preconditioning**:
   For the coupled Stokes-Darcy system, `BlockSchurPreconditioner` decouples the velocity and pressure blocks using a Schur complement approximation. The inverse diagonal of the velocity momentum block scales the velocity fields, while a discrete Laplacian approximation scales the pressure Schur complement block to maintain fast convergence over diverse permeability and viscosity regimes. For the scalar thermal system, `compute_thermal_diag_precond!` and `build_diagonal_preconditioner` construct an exact Jacobi diagonal preconditioner from the 5-point heat conduction stencil.

3. **Geometric Multigrid (GMG) Preconditioning**:
   At high grid resolutions, geometric multigrid provides fast error damping across spatial scales:
   - **Grid Hierarchy**: The grid spacing doubles at each coarser level ($\Delta x_{l+1} = 2 \Delta x_l, \Delta y_{l+1} = 2 \Delta y_l$). Rheological viscosities and hydraulic drag coarsen with harmonic averaging (`coarsen_property_harmonic`), excluding zero or non-finite ghost boundary nodes. Densities, porosities, and body forces coarsen with arithmetic averaging (`coarsen_property_arithmetic`).
   - **Restriction and Prolongation**: Volume-weighted conservative restriction ($R = \frac{1}{4} P^T$) transfers fine residuals to coarse grids. Continuous staggered prolongation prolongates coarse corrections to fine grids with boundary condition guards.
   - **Decoupled V-Cycles**: Damped Jacobi or Red-Black Gauss-Seidel relaxation smoothers operate separately on the elliptic velocity momentum block ($v_x, v_y$) and the elliptic fluid Darcy pressure block ($P_f$). Total solid pressure ($P_t$) scales with the discrete Schur complement diagonal, preserving non-zero initial iterates across repeated V-cycles.

4. **Krylov Solvers**:
   Supports Flexible GMRES (`fgmres`), restarted GMRES (`gmres`), and stabilized Bi-conjugate Gradient (`bicgstab`) through `LinearSolve.jl` for both the Stokes-Darcy and thermal systems.

5. **Hardware Acceleration (GPU via `KernelAbstractions.jl`)**:
   Device-agnostic parallel kernels support multi-threaded CPUs and hardware accelerators (NVIDIA GPUs via `CUDA.jl`, Apple Silicon via `Metal.jl`, and AMD GPUs via `AMDGPU.jl`):
   - **Operator Evaluation (`mul_device!`)**: Computes point stencils for momentum, continuity, and Darcy flow directly on device memory with configurable workgroup tiling (default 16x16).
   - **Operator Diagonal (`compute_operator_diagonal_device`)**: Evaluates diagonal elements in parallel on device for Jacobi relaxation and Schur complement scaling.
   - **Adjoint Restriction (`restrict_4var_device!`)**: Formulated as a coarse-grid gather operation where each thread computes one coarse cell from sixteen fine staggered nodes. This eliminates race conditions and atomic write instructions on GPUs.
   - **Continuous Prolongation (`prolongate_4var_device!`)**: Bilinear interpolation for velocity nodes ($v_x, v_y$) and piecewise-constant injection for pressure nodes ($P_t, P_f$) matching staggered boundary conditions.
   - **Relaxation Smoothers (`smooth_velocity_device!`, `smooth_darcy_device!`)**: Executes in-place relaxation sweeps (damped Jacobi or Red-Black Gauss-Seidel) using pre-allocated working buffers on each level to eliminate buffer reallocations during V-cycles. Note that on Julia's host CPU architecture `KernelAbstractions.jl` allocates task partition contexts during launch, whereas hardware GPU devices enqueue directly to device streams without host heap allocations.
   - **Precision Considerations on Apple Silicon**: Apple Metal GPUs do not provide hardware double-precision (`Float64`) arithmetic. Simulations deployed to Apple Metal hardware must configure single-precision floating point (`Float32`). Transferring `Float64` arrays or operators to Metal devices raises an informative `ArgumentError`.

6. **2D Domain Decomposition and Distributed Memory (MPI, Experimental)**:
   For cluster research, `Erebus.jl` contains experimental domain decomposition primitives via `MPI.jl` (v0.20). Core primitives (topology, halo buffers, matrix-free operators, and marker migration) are implemented; orchestrating `init_simulation` and `simulation_loop` over MPI ranks is not yet supported (setting `cfg.mpi.enable = true` raises an `ArgumentError` at initialization and runtime).
   - **2D Cartesian Process Grid (`DistributedGridTopology2D`)**: Organizes compute nodes into a 2D Cartesian mesh ($P_y \times P_x$) using `MPI.Cart_create` with automatic surface-to-volume ratio optimization ($P_y \approx P_x \approx \sqrt{P}$). Identifies cardinal (North, South, East, West) and diagonal corner neighbors.
   - **Asynchronous Halo Exchange (`exchange_halos!`)**: Non-blocking peer-to-peer ghost cell communication using pre-allocated buffers (`HaloBuffer`) with non-blocking `MPI.Isend` and `MPI.Irecv!` followed by `MPI.Waitall`. Dimensional 2-step exchange ensures corners are communicated without diagonal message overhead.
   - **Distributed Matrix-Free Operator (`DistributedStokesDarcyOperator`)**: Evaluates $\mathbf{y} = \mathbf{A} \mathbf{x}$ for distributed subdomains with overlapped interior computation and boundary halo exchange.
   - **Distributed Krylov Solvers (`DistributedVector`)**: Overloaded inner products (`distributed_dot`) and norms (`distributed_norm`) using `MPI.Allreduce` enable standard Krylov solvers (`fgmres`, `gmres`, `bicgstab`) to scale over distributed compute nodes.
   - **Lagrangian Marker Migration (`migrate_markers!`)**: Markers crossing subdomain boundaries are routed to destination ranks via `MPI.Alltoall` count exchange and `MPI.Alltoallv!` payload transfer, enforcing 100% exact particle count and mass conservation among ranks.

---

## Non-Linear Iterations (Picard Loop)

Because effective viscosities $\eta(\dot{\varepsilon}_{\text{II}}, P_{\text{eff}})$, permeabilities $k_\phi(\phi)$, and bulk viscosities $\eta_\phi(\phi)$ depend non-linearly on the state variables, each timestep executes nested Picard iteration loops:

1. **Global Thermochemical Loop (`titer`)**:
   Updates temperature, phase changes, step-averaged radiogenic decay heating $H_r$ (recomputing marker and P-node `HR` whenever `state.dt` changes), and mass/enthalpy source terms ($DMP$, $DHP$).
2. **Plastic Yielding Loop (`iplast`)**:
   Checks Mohr-Coulomb stress invariants $\sigma_{\text{II}}$ against yield surfaces, adjusting effective viscosity and bulk compaction viscosity until stress changes drop below `yerrmax`.

---

## Iteration Control and Numerical Limiters

To maintain numerical stability, `Erebus.jl` limits timesteps, plastic iterations, and field rates:

### 1. Plastic Yielding and Timestep Cut Retry

The plastic loop iterates until the RMS dimensional stress error drops below `yerrmax` [Pa]:

$$\text{YERRNOD} = \sqrt{\frac{1}{N_{\text{yield}}} \sum_{i \in \text{yield}} \left(\sigma_{\text{II}, i} - \sigma_{\text{yield}, i}\right)^2} < \text{yerrmax}$$

with default `yerrmax = 100.0 Pa`.
If yielding nodes persist after `max_plastic_iterations` (default: `10000`), the state is periodic, or the accelerated loop stalls (both below):
- The solver rejects the candidate timestep.
- The system restores grid, marker, and workspace state in place (`restore_step_state!`) from a preallocated start-of-step `StepSnapshot` updated via `snapshot_step_state!`.
- The computational timestep halves ($dt \leftarrow 0.5 dt$).
- The step retries from the restored state.

If the run reaches `max_dt_reductions` (default: `5`) step cuts without plastic balance, the code throws a `PlasticConvergenceError`.

#### Stop of a Periodic Plastic Loop

The loop also ends as not converged when its state is periodic.
The state of a pass is the viscosity $\eta$ and the yield flags on the basic nodes, the effective Darcy resistances (with hydrofracture on), the velocities, pressures and Darcy fluxes, the residual and the time step.
For one period $p$ from 1 to 10, each of the last $\max(\texttt{plastic\_cycle\_window}, 3p)$ passes must match, value by value to a relative tolerance of $10^{-9}$, both the pass $p$ earlier and the earliest pass of the same phase in the run (default window: `10`; `0` disables the check).
Every pass of a phase thus differs from one fixed pass by less than the tolerance, so a slow drift cannot add up to a false stop.
The record keeps $\max(\texttt{plastic\_cycle\_window}, 30) + 11$ copies of the state, 41 at the default window (about 55 MB on a $129 \times 129$ grid with hydrofracture).
The velocities, pressures and Darcy fluxes are tested relative to the largest finite magnitude of their field in the two passes, because values near zero carry round-off far above $10^{-9}$ of themselves; a value below about $10^{-5}$ of its field maximum can thus differ from the anchor pass by $10^{-4}$ of itself unseen.
The tolerance lies far below the default Krylov tolerance `krylov_rtol = 1e-6`, so the check acts in practice with the direct solver.
In `hydrothermal_benchmark` (a few nodes in tensile yield under fluid overpressure), the measured cycles last until `max_plastic_iterations`, so the attempt fails anyway.
Ending the loop early leaves the step sequence and the time steps unchanged; only the diagnostics of the failed attempt (the last residual and the flip counts) refer to the passes run.

#### Anderson Acceleration of the Plastic Loop

Why does the plastic loop need acceleration?
Under fluid overpressure, plain plastic passes can jump between two states and never settle.
Anderson acceleration combines the last few passes into a better next state, so the loop settles in fewer passes.

Each plastic pass is a fixed-point map $G$: the solve and the yield update turn the state $x_k$ of pass $k$ into $G(x_k)$.
The state $x$ holds the total pressure $P_t$ [Pa], the fluid pressure $P_f$ [Pa] and, on the basic nodes, $s = \ln \min(1, \eta / \eta_0)$, with $\eta$ [Pa s] the viscosity and $\eta_0$ [Pa s] the viscosity without yielding.
With `solver.anderson_depth` $= m > 0$ (default `5`), the next state is the type II Anderson update ([Walker and Ni, 2011](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations), Section 3):

$$x_{k+1} = G(x_k) - \sum_{j=1}^{m_k} \gamma_j \left(\Delta x_j + \Delta f_j\right), \qquad f_k = G(x_k) - x_k, \qquad m_k = \min(k, m).$$

Here $\Delta x_j$ and $\Delta f_j$ are the differences of successive states and residuals $f$, and the columns $\Delta f_j$ form the matrix $\Delta F$.
The coefficients $\gamma$ minimise $\lVert W (f_k - \Delta F \gamma) \rVert_2$, with the diagonal weights $W$ below.
The update changes only the state between passes; the solve and the yield update stay the same.
In a special linear case where the plain passes are not a contraction, a restarted variant of this update with depth 1 converges ([Both et al., 2019](../reference/bibliography.md#Numerical-Methods-for-Nonlinear-Iterations)).
In their first numerical test on coupled flow and mechanics, the iteration count of Picard-type passes falls most at the largest depth they test ($m = 10$).

##### How the Update Keeps a Valid State

- A yielding node packs to $s \le -2 \times 10^{-12}$, also where its viscosity is clamped to `etamin` at or above $\eta_0$.
- After the update, a node with $s \ge -10^{-12}$ takes $\eta = \eta_0$ and does not yield.
- Any other node yields with $\eta = \eta_0 e^{s}$, limited to `etamin` and $\max(\texttt{etamin}, \min(\texttt{etamax}, \eta_0))$, as in the plain loop.
- The weights are 1 divided by the root mean square of each pressure over the interior nodes (at least 1 Pa), 0 on the ghost nodes, and 1 on $s$.
- The least-squares problem uses a QR factorization with column pivoting; a column whose diagonal entry of the triangular factor is below $10^{-12}$ of the largest is dropped.
- When $\gamma$ or the new state is not finite, or $\max_j |\gamma_j| \ge 10^3$, the pass takes $x_{k+1} = G(x_k)$ and clears the history.
- When the time step changes by more than $10^{-12}$ of its value from one pass to the next, the history restarts from the state of that pass, and the stall count below starts again at the next pass.

##### Stagnation Stop and Settings

An accelerated loop does not repeat its states, so the cycle stop above does not end it.
The loop therefore ends as not converged when YERRNOD has not fallen below $(1 - 10^{-12})$ times its smallest value for `solver.plastic_stall_passes` passes (default `1000`).
The time step then halves, as for the other stops.
A plain cap on the total passes of a call does not work here: converged calls in the runs below take up to 3095 passes, while the stall count above counts only the passes since the last new minimum.
With `poroelasticity.theta_frac` below 1 (under-relaxed Darcy resistances), the loop runs plain passes; `solver.anderson_depth = 0` does the same.
`solver.anderson_depth` and `solver.plastic_stall_passes` can change on a restart from a checkpoint.

##### Measured Effect

Measured with the direct solver (the iterative solver needs `solver.experimental = true` and is not measured here).
Each row is one run of the named file in `configs/` for the stated number of steps, with a counter of the passes of each loop call; no test checks these numbers:

| Case | Depth | Failed calls | Plastic passes | Simulated time |
|---|---|---|---|---|
| `hydrothermal_benchmark`, 400 steps | 0 | 104 | 57 059 | 0.02535 Myr |
| | 5 | 23 | 110 339 | 0.02904 Myr |
| `hydrothermal_reaction_on_64`, 200 steps | 0 | 44 | 85 433 | 1.601402 Myr |
| | 5 | 31 | 125 186 | 1.601476 Myr |
| `hydrothermal_reaction_on_128`, 200 steps | 0 | aborts at step 110 (`PlasticConvergenceError`) | | |
| | 5 | 16 | 56 077 | 1.60144 Myr |

On `hydrothermal_benchmark` at matched times, the two depths differ by at most $1.2 \times 10^{-4}$ K in temperature, and by 0.22 % and 0.094 % of the field maximum in $P_f$ and $P_t$.

**Where this is checked.** `test/test_numerics.jl` (Anderson testsets) and `test/test_simulation_modular_steps.jl` ("Stokes-Darcy plastic loop with Anderson acceleration").

### 2. Displacement Limits, Porosity Change Rate Limiter and Adaptive Timestep Consistency

The displacement limit bounds the distance that solid and pore fluid move in one step:

```math
\Delta t \max|v_{x}| \le \texttt{dxymax}\,\Delta x, \quad \Delta t \max|v_{y}| \le \texttt{dxymax}\,\Delta y, \quad \Delta t \max|v_{x,f}| \le \texttt{dxymax\_fluid}\,\Delta x, \quad \Delta t \max|v_{y,f}| \le \texttt{dxymax\_fluid}\,\Delta y,
```

with the solid velocity $(v_x, v_y)$ and the pore fluid velocity $v_f = q_D / \phi + v_s$.
The defaults are `dxymax = 0.05` and `dxymax_fluid = 0.15` grid units.
Markers move with the solid velocity, so `dxymax` bounds the marker advection; `dxymax_fluid` bounds the step through the pore fluid velocity.
Since $|q_D| \le \phi\,(|v_f| + |v_s|)$ per component, the defaults give $|q_D| \Delta t / h \le 0.2\,\phi$ for the upwind fluid heat term above, with $h$ the grid spacing in that direction and the velocities that set the step.
This bounds each face only; the inflow sum of that term adds up to 4 faces and carries the ratio $(\rho c_p)_f / (\rho c_p)$, and the separate limit above keeps the sum at or below 1.
Both keys must be in $(0, 1]$.
A checkpoint stores the full configuration, so a checkpoint written by a version without `dxymax_fluid` does not load.

The key `time.dxymax_air` (default `0.0`, which uses `dxymax`) sets a separate displacement limit for sticky air.
It acts only when `time.dxymax_air` is larger than `time.dxymax`.
The limit then separates the rock body from pure sticky air with the rock halo `rock_halo_p`, a mask of P nodes.
At the end of `interpolate_markers_to_grid!`, `update_rock_halo_mask!` builds this mask in 2 stages:

1. It flags the 4 P nodes around each rock marker (`tm < 3`).
2. It adds every P node next to a flagged node, diagonals included, so that each flagged node gets a 3 by 3 block.

A velocity face that touches at least 1 P node of the halo takes the limits `dxymax` and `dxymax_fluid`.
A velocity face outside the halo takes `dxymax_air` for the solid velocity and $\max(\texttt{dxymax\_fluid}, \texttt{dxymax\_air})$ for the fluid velocity.
Fast eddies in sticky air far from the surface then do not shorten the time step of the rock.

Rapid pore collapse or opening can destabilize Darcy fluid flow. The maximum displacement timestep limits relative porosity change per step:

$$\Delta t_{\phi} \le \frac{d\phi_{\text{max}}}{\max_{\text{interior}} |a\phi|}$$

where `dphimax` defaults to `0.1` (10% relative porosity change per step), and $a\phi$ is the fluid continuity divergence source term. The check omits the fixed pressure anchor cell $(i=2, j=2)$ to avoid false timestep limits at boundary cells.

Because the Stokes-Darcy linear operator depends explicitly on the timestep $\Delta t$ through effective viscoelastic viscosities $\eta_{\text{eff}} = \eta G \Delta t / (\eta + G \Delta t)$, elastic stress memory factors $Z_{\text{visc}} = \eta / (\eta + G \Delta t)$, and poroelastic compressibility rates $1 / \Delta t$, any reduction of $\Delta t$ by `compute_adaptive_timestep` (from velocity Courant or porosity-change constraints, $\Delta t < \Delta t_{\text{solve}}$) triggers an immediate re-assembly and re-solve of the Stokes-Darcy system at the clamped $\Delta t$ in `postprocess_hydromechanical_solution!`. This guarantees that velocities, pressures, Darcy fluxes, and stress rates remain mutually consistent with the accepted timestep $\Delta t$.

### 3. Thermal Subcycles and Temperature Change Limit

Within the thermal solver, thermal subcycles advance with local timestep $dt_t \le dt$. On every substep, the solver tracks the maximum temperature change:

$$\Delta T_{\text{max}} = \max |T - T_{\text{old}}|$$

If $\Delta T_{\text{max}} > \text{DTmax}$ (default: `20.0 K`), the subcycle timestep scales down:

$$dt_t \leftarrow dt_t \frac{\text{DTmax}}{\Delta T_{\text{max}}}$$

This prevents thermal spikes from concentrated radiogenic decay or rapid phase change.

The latent heat of melting enters the heat solve as an apparent heat capacity, taken from the marker temperature at the start of the step.
A marker that enters or leaves the melting interval within a step therefore takes the latent heat one step late, an enthalpy error of first order in the time step.
The [melting shell validation](../validation/melting_shell.md) measures this lag.

### 4. Hydrofracture Permeability and Drag Resistance

Dynamic hydrofracturing increases matrix permeability when pore fluid pressure exceeds the minimum compressive stress plus rock tensile strength:

$$k_{\text{eff}} = \min\left( \max(k_{\text{enhanced}}, k_\phi), \max(k_\phi, k_{\text{frac\_max}}) \right)$$

The solver evaluates hydrofracture drag resistance $R_x, R_y$ via `evaluate_hydrofracture_resistance`:

$$R_{\text{eff}} = R_{\text{base}} \frac{k_\phi(\phi_f, k_{\phi 0})}{k_{\text{eff}}}$$

Matrix permeability $k_\phi$ is calculated from local face porosity $\phi_f$ and reference permeability $k_{\phi 0}$ via Kozeny-Carman scaling. This ensures that Darcy drag resistance couples to local porosity rather than grid thermal properties.

The Darcy friction term of the shear heating uses the same face resistances that the Darcy fluxes were solved with.
Each face then adds $R_{\text{eff}}\, q_D^2$, which is the work of the discrete Darcy law on that face, split equally between its two pressure nodes.

### 5. Single-Cell Venting Corner Drainage Budget

Boundary cells with multiple exposed faces (such as domain corners) can drain through multiple faces simultaneously. In the discrete fluid continuity equation, surface venting operates as a volumetric divergence sink $S_{\text{vent}}$ [$\text{s}^{-1}$]. To prevent unphysical over-drainage exceeding available pore fluid, the solver enforces a single shared cell drainage budget:

$$S_{\text{max}} = \frac{\max(0, \phi - \phi_{\text{min}})}{\Delta t}$$

When the total unconstrained Darcy flux across all exposed faces exceeds $S_{\text{max}}$, the solver scales fluxes on all exposed faces symmetrically by $S_{\text{max}} / \sum_f S_f$. The corresponding total fluid mass drainage rate is $\dot{M}_{\text{max}} = S_{\text{max}} \rho_f \Delta V$ [$\text{kg/s}$].

### 6. Zero-Weight Grid Node Interpolation

Cells with zero marker weight ($W_T \le 0$) do not receive property contributions during marker-to-grid mapping. The function `fill_zero_weight_nodes!` populates these nodes by computing the arithmetic mean of all non-empty orthogonal neighbouring nodes. If an isolated node has no non-empty neighbours, it receives the specified background property value.

### 7. Quiescent Stokes-Darcy Solve Skipping

When can a time step reuse the velocities and pressures of an earlier Stokes-Darcy solve?
Late in a run, the rock can be below its solidus (the temperature where it starts to melt), unfractured, and nearly at rest.
With `solver.stokes_skip_active = true` (default `false`), Erebus can then skip the Stokes-Darcy linear solve for a bounded number of steps.

The reference solve is the most recent converged full Stokes-Darcy solve.
Erebus saves its temperature, porosity, viscosities, velocities, planetesimal radius, and ambient pressure in `ws.stokes_skip`.
On a skipped step, `solve_stokes_darcy!` keeps these fields of the reference solve:

- the solid velocities $v_x, v_y$ [m/s];
- the total pressure $P_t$ [Pa] and the pore-fluid pressure $P_f$ [Pa];
- the Darcy fluxes $q_{xD}, q_{yD}$ [m/s].

The step still updates the bulk viscosity, the pore-fluid velocities, the bounds of the adaptive time step, the viscoelastic stresses, and the plastic yield check.
If `compute_adaptive_timestep` shortens the time step $\Delta t$ [s], or if a cell yields, hydrofractures, or exceeds the venting sink bound in this check, the step does not skip.
`solve_stokes_darcy!` then restores the pre-check viscosity and time step and runs the full linear solve at once.

The preconditions below act on the rock halo `ws.rock_halo_p`, the mask of P nodes defined in [item 2](#2.-Displacement-Limits,-Porosity-Change-Rate-Limiter-and-Adaptive-Timestep-Consistency).

#### Preconditions

A step skips the linear solve only when the rock halo holds at least 1 P node and all 10 preconditions of `_can_skip_stokes_darcy` hold:

1. The step is not step 1 or 2 and does not write a JLD2 checkpoint.
    No cooldown (item 10) is active, and fewer than `solver.stokes_skip_max_interval` (default `10`) steps in a row have skipped.
2. The current step index is larger than that of the reference solve, and the current step has not rolled back for a retry.
    A step retry or an accretion resync pass therefore always runs a full solve.
3. The reference solve converged in a single plastic pass without hydrofracture state flips, and neither the reference solve nor the current grid has plastic yielding (`YNY`) or hydrofractured cells (`ws.fractured_cells`).
    The reference Darcy resistances then stay valid for the shear heating.
4. The planetesimal radius $R_p$ [m] and the ambient pressure $P_{\text{amb}}$ [Pa] match the reference solve.
5. Over all P nodes, the volume sources of one step stay within `solver.stokes_skip_max_dphi_rxn` ($\varepsilon_{\text{rxn}}$, default $10^{-4}$ [-]):

    $$\Delta t \max |\Delta Q_{P_f}| \le \varepsilon_{\text{rxn}}, \quad \Delta t \max |\Delta M_P| \le \varepsilon_{\text{rxn}}, \quad \Delta t \max |S_{\text{vent}}| \le \varepsilon_{\text{rxn}}$$

    Here $\Delta Q_{P_f}$ [$\text{s}^{-1}$] is the pore-fluid volume source of hydration and dehydration (`DQPF`), $\Delta M_P$ [$\text{s}^{-1}$] is the solid-compaction volume source (`DMP`), and $S_{\text{vent}}$ [$\text{s}^{-1}$] is the surface-venting sink (`S_vent_grid`, checked only with venting on).
6. Every halo P node is below `thermodynamics.tmsolidphase` [K], and no rock marker has a silicate melt fraction $F_m > 0$.
    The segregation speed of the previous step is at most `solver.stokes_skip_max_v_seg` (default $10^{-12}\text{ m/s}$).
7. On the halo P nodes, the viscoelastic stress change over $\Delta t$ stays within `solver.stokes_skip_max_ve_stress_Pa` ($\Delta\tau_{\max}$, default $2.5 \times 10^4\text{ Pa}$):

    $$2 \, \frac{\eta_P G_P \Delta t}{G_P \Delta t + \eta_P} \, |\dot{\varepsilon}_{\text{II}}| \le \Delta\tau_{\max}$$

    Here $\eta_P$ [$\text{Pa}\cdot\text{s}$] is the shear viscosity, $G_P$ [Pa] is the shear modulus, and $\dot{\varepsilon}_{\text{II}}$ [$\text{s}^{-1}$] is the second invariant of the strain rate of the reference solve, all at the P node.
8. The solid displacement in the halo, summed over the skipped steps, and the pore-fluid displacement in the halo in one step each stay within `solver.stokes_skip_max_disp_cells` (default $5 \times 10^{-2}$ grid units).
9. Since the reference solve, these halo values change by no more than their limits:
    - temperature, $|T - T_{\text{ref}}|$ within `solver.stokes_skip_max_dT_K` (default $5.0\text{ K}$);
    - porosity, $|\ln(\phi / \phi_{\text{ref}})|$ within `solver.stokes_skip_max_dlog_phi` (default $0.05$);
    - shear and bulk viscosity, $|\ln(\eta / \eta_{\text{ref}})|$ and $|\ln(\eta_\phi / \eta_{\phi,\text{ref}})|$ within `solver.stokes_skip_max_dlog_eta` (default $0.10$).
10. The previous step had no `DTmax` cut of the time step.
    At the first full solve after skipped steps, Erebus measures the velocity drift in the halo:

    $$\delta_{\text{vel}} = \Delta t \max_{\text{rock}} \left(\frac{|v_x - v_{x,\text{ref}}|}{\Delta x}, \; \frac{|v_y - v_{y,\text{ref}}|}{\Delta y}\right)$$

    If $\delta_{\text{vel}}$ is larger than `solver.stokes_skip_max_vel_err_cells` (default $2 \times 10^{-3}$ grid units), a cooldown blocks skipping for at least 2 steps.

#### Limits

- While steps skip, the velocities $(v_x, v_y)$ do not follow small buoyancy changes of conductive cooling below `stokes_skip_max_dT_K` until the next full solve.
- A run with skipped steps gives a trajectory that differs from a run that solves every step.
  The thresholds above limit how far the inputs of the solve drift from the reference solve; they do not set a strict mathematical bound on the final state difference.
- Every JLD2 checkpoint step runs a full Stokes-Darcy solve and records cumulative skipped steps in `state.accumulators.stokes_skips_total`.
  Because the in-memory reference workspace `ws.stokes_skip` is not saved in checkpoints and snapshot cadence determines which steps force a full solve, restarting from a checkpoint or changing `output.savematstep` with `stokes_skip_active = true` changes which steps skip rather than preserving bitwise parity.

**Where this is checked.** `test/test_highres_stokes_skip.jl` tests each of the 10 preconditions, the post-check fallback to a full solve, step-rollback preservation of the velocity-drift reference, and checkpoint persistence of `stokes_skips_total`.
An 8-step quiescent cooling run compares temperature, pressures, velocities, and Darcy fluxes against the same run without skipping.

---

## Boundary Conditions

- **Mechanical**: Free-slip boundary conditions for the solid velocity field along outer boundary walls ($v_x = 0$ on vertical boundaries, $v_y = 0$ on horizontal boundaries).
- **Pressure (Total and Fluid)**: Dirichlet boundary conditions for total pressure $P_t$ (solid plus fluid) and fluid pore pressure $P_f$ set both pressures to $p_{\text{surface}}$ along the complete computational domain perimeter ($i = 2$, $i = N_y$, $j = 2$, $j = N_x$):
  $$P_t = P_f = p_{\text{surface}}$$
  The outer ghost cell layer ($i = 1$, $i = N_y + 1$, $j = 1$, $j = N_x + 1$) satisfies identity algebraic equations to maintain consistency with the staggered node indexing.
- **Sticky Air Layer**: The domain includes a low-density buffer layer representing space above the planetesimal surface. Its viscosity ($10^{16}\text{ Pa}\cdot\text{s}$) is lower than solid rock ($10^{19}\text{ Pa}\cdot\text{s}$), which allows solid rock to deform naturally.
- **Thermal**: The box edges have zero heat flux, and the surface temperature of the planet comes from the sticky-air markers (`thermodynamics.surface_temperature = :sticky_air`, the default) or is held at the planet radius (`:fixed`, see below).

### Thermal Boundary at the Planet Surface

The heat equation takes the surface temperature of the planet from one of 2 sources.
With the default `:sticky_air`, the air markers carry the disk temperature into the nodes around the planet.
With `thermodynamics.surface_temperature = :fixed`, the solve holds the temperature at the planet radius $R_p$ [m] itself.

With `:sticky_air`, a node near the surface mixes rock and air properties.
Air markers add heat capacity and conductivity to the nodes next to the surface.
The surface temperature then acts somewhere in the outer cell, not at $R_p$.

`:fixed` makes 3 changes to the thermal solve.
First, every interior pressure node (P node) with a distance $r > R_p$ from the planet centre becomes a fixed node.
Its row of the heat equation becomes $T = T_\text{disk}$, where $T_\text{disk}$ [K] is the disk temperature of the step.
The box-edge nodes are never fixed and keep their zero-flux rows.

Second, the free nodes and their faces take the properties of the rock markers alone.
Let $W$ be the sum of the bilinear weights of all markers at a node and $W_r$ the sum over the rock markers.
A free node takes the heat capacity $\rho c_p = \sum_r w\,(\rho c_p)_m / W$ [J/(m$^3$ K)], the temperature $T = \sum_r w\,(\rho c_p)_m T_m / \sum_r w\,(\rho c_p)_m$ and the heating $H = \sum_r w\,H_m / W$ [W/m$^3$].
The division by $W$ and not by $W_r$ gives the node the heat that its rock markers carry, so air markers add no heat capacity.
A face takes the weighted mean conductivity of its rock markers, or the rock conductivity of its free node when the face has no rock marker.

Third, a face between a free node and a fixed node outside the planet becomes a cut-cell face.
Let $d$ [m] be the distance from the free node to the circle $r = R_p$ along the face line, and $k$ [W/(m K)] the rock conductivity of the face.
The face then takes the conductivity

$$k_\text{face} = k \, \frac{\Delta x}{\max(d, 10^{-3} \Delta x)},$$

so its heat flux is $k (T_\text{disk} - T)/d$, and the fixed value acts at $R_p$ and not at the fixed node.
The floor $10^{-3} \Delta x$ keeps the face finite when a free node lies on the circle; the face is then at most 1000 times its rock value.
A $y$ face uses $\Delta y$ in the same way.

The spherical metric term of the heat equation takes the rock face conductivity before this scaling.
The term is explicit: it uses the temperature at the start of the step.
With the cut-cell value, it becomes a large heat sink next to a hot interior.
One backward-Euler step could then take a free node below the disk temperature.

A free node without rock markers within 1.5 cells of $R_p$ also becomes a fixed node.
The first such node of a run logs a warning.
A free node without rock deeper in the planet stops the run with an `ArgumentError`.
The counts of fixed nodes, of free nodes without rock and of rock markers outside $R_p$ go to `state.accumulators.fixed_surface_counts` at each step.

Use `:fixed` for a planet of constant radius and centre whose surface sits at the disk temperature.
The option needs `disk.enabled = true`.
It refuses accretion, telescoping, venting, the atmosphere and `thermodynamics.surface_radiation`, because each of these moves the surface or sets its own surface temperature.

A test solves the steady heat equation of a sphere with uniform heating on the grid alone, with the spherical metric and no markers.
It fits an effective radius $R_\text{eff}$ to the free node temperatures and compares it with $R_p$.
With the planet centre on a node, $|R_\text{eff} - R_p|$ is $0.030\,\Delta x$, $0.016\,\Delta x$ and $0.0086\,\Delta x$ at 33, 65 and 129 nodes per side.
The observed order is 1.87 to 2.00 for centres shifted by 0, 0.13 and 0.37 cells.
The test requires an order of at least 1.8 and below 3.0 at each refinement, and an error below 0.05 $\Delta x$ at 129 nodes.
Without the cut-cell face, the surface is the staircase of fixed nodes.
At 65 nodes and a centre shift of 0.37 cells, the error of this staircase is $0.39\,\Delta x$.

A second grid test takes 1 step from rock at 1000 K without heating.
The step $\Delta t$ is 1 and 100 times $\Delta x^2/\kappa$, where $\kappa = k/(\rho c_p)$ [m$^2$/s] is the thermal diffusivity.
At 33 and 65 nodes per side and all 3 centre shifts, no free node goes below the disk temperature.
With the cut-cell faces in the metric term, the step of $1\,\Delta x^2/\kappa$ at 65 nodes and a shift of 0.13 cells gives 245.4 K against a disk temperature of 250 K.

The option has the following limits.
The solve does not use the staircase of fixed nodes as the surface.
The result therefore depends on the cut-cell face.
The order above holds for the grid solve.
No test has measured the full step with markers against an analytic solution.
The metric term stays explicit.
A long enough step from a hot interior therefore still takes a free node below the disk temperature.
A test takes 1 full step at `Nx = 17` from rock at 1000 K with a disk temperature of 290 K.
In this test, $\kappa$ is the smallest thermal diffusivity of the free nodes.
A step of $10\,\Delta x^2/\kappa$ keeps every free node above 290 K.
A step of $100\,\Delta x^2/\kappa$ takes a free node below 290 K.
In a run, the thermal iterations shorten a step whose largest temperature change exceeds `time.DTmax` [K].
A rock marker between the last free node and $R_p$ takes a bilinear increment.
This increment includes the increment 0 of the fixed node.
Subgrid diffusion relaxes such a marker toward the fixed node temperature at the node centre and not at $R_p$.
The heat of that relaxation at fixed nodes leaves the rock as boundary heat.
The checks are in `test/test_fixed_surface_temperature.jl`.
The validation case [Porous Shell](../validation/porous_shell.md) runs this option in the complete time loop against a 1-D model.

---

## Physical and Numerical Limits

### Which physical and numerical limits does Erebus have?

Erebus uses a 2-D grid, a sticky-air top boundary, and 1 aqueous pore fluid phase. The list below specifies the physical limits and approximations:

- **2-D Geometry Proxy**:
  The solver computes momentum and mass balance on a 2-D Cartesian cross-section.
  The defaults add the out-of-plane spherical terms to the mass, momentum, and heat equations (`geometry.spherical_metric = true`, `geometry.spherical_flow = true`, `geometry.gravity_mode = :enclosed_mass`).
  `geometry.spherical_flow = true` applies sphere face weights to the continuity rows, momentum rows, venting surface flux, compaction divergence, and pore-fluid heat advection ([Spherical Face Weights in the Continuity Rows](#Spherical-Face-Weights-in-the-Continuity-Rows), [Spherical Momentum and the Out-of-Plane Stress](#Spherical-Momentum-and-the-Out-of-Plane-Stress)).
  `geometry.spherical_metric = true` adds the radial conduction source term of a sphere and weights metal and melt inventories by the out-of-plane length $w_{\text{3D}} = 2r$; marker advection and the terms listed in [Spherical Momentum and the Out-of-Plane Stress](#Spherical-Momentum-and-the-Out-of-Plane-Stress) keep the 2-D form.
  `geometry.gravity_mode = :enclosed_mass` gives the radial gravity of the enclosed mass.
  Set `spherical_metric = false` (which also defaults `spherical_flow` to `false`) and `gravity_mode = :poisson2d` for a 2-D disk, as the hydrothermal benchmark configs do.
  Convection cells keep a 2-D cross-sectional topology also with `spherical_flow = true` ([Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).

- **Gravity Field Approximations**:
  The 2-D Poisson solver computes the potential of an infinite cylinder with the source scaled to $\frac{8}{3}\pi G \rho$, which yields exact gravity for uniform spherical bodies ($r \le R$).
  Outside the body ($r > R$), 2-D cylindrical gravity drops as $1/r$ (potential $\propto \ln r$), not as $1/r^2$.
  For differentiated bodies, the enclosed-mass profile provides a closer match to spherical gravity.

- **Sticky-Air Boundary**:
  Sticky air is a layer of artificial air above the planetesimal.
  It has low density and a viscosity of $10^{16}\text{ Pa}\cdot\text{s}$ (`cfg.materials.etasolidm[3]`).
  This value is lower than the viscosity of solid rock ($10^{19}\text{ Pa}\cdot\text{s}$), but $10^4$ times higher than the melt floor `cfg.solver.etamin` ($10^{12}\text{ Pa}\cdot\text{s}$).
  The layer provides a soft top boundary for deforming solid rock, while acting as a stiff lid relative to low-viscosity silicate melt.

- **Linear Solvers**:
  The default direct solver, SuiteSparse UMFPACK (`solver.direct_solver = "umfpack"`), runs on 1 thread; above about $257 \times 257$ nodes, sparse LU factorization takes most of the wall time of each step.
  On 64-bit `x86_64` Linux compute nodes, load `MKL_jll` and set `solver.direct_solver = "mkl_pardiso"` with `solver.darcy_elimination = true` for multi-threaded 64-bit Intel oneMKL PARDISO up to $1025 \times 1025$ nodes ([High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md)).
  Setting `cfg.solver.experimental = true` enables only the iterative and matrix-free solvers with their preconditioners; MPI and GPU are not reachable from `simulation_loop`.
  These solvers need `geometry.spherical_flow = false`.

- **Melt Transport**:
  The code moves silicate melt in small sub-steps with a drift flux.
  The melt is not a second Darcy fluid in the matrix momentum equations.
  See `apply_silicate_melt_segregation!` (`src/numerics/segregation.jl`; tested in `test/test_magma_transport.jl`).

- **Pore Fluid Phase**:
  The formulation tracks 1 aqueous fluid phase.
  When interior rock compacts and no vent exists, the pore fluid disappears without transfer to adjacent cells (`advance_marker_thermo_porosity_venting!` in `src/particles.jl`; tested in `test/test_conservation_closure.jl`).

- **Benchmark Provenance**:
  Documentation figures state their provenance class as defined in the benchmark suite (Class A for 2-D simulation output, Class B for Julia library exports, Class C for analytical references, and Class D for schematic diagrams).
  Automated unit and integration tests in `test/` verify solver components.
