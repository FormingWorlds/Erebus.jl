# Discretization and Numerical Methods

How does `Erebus.jl` turn the continuum planetesimal equations into discrete algebraic operators on a computer?
A fixed 2-D Eulerian grid stores pressures, velocities, and stresses at staggered positions, while Lagrangian Marker-in-Cell particles move with the rock and carry composition, porosity, and temperature.
This page explains the staggered grid, the marker-grid transfer pipeline, and the spherical annulus face multipliers that give a 2-D slice 3-D spherical conservation.

Sparse direct and Krylov linear solvers appear in [Linear System Solvers](linear_solvers.md).
Picard and Anderson loops, adaptive time-step limits, and Stokes-solve skipping appear in [Nonlinear Iterations & Timesteps](nonlinear_iterations.md), and surface cut-cell boundaries plus model limits appear in [Boundary Conditions & Limits](boundary_conditions_and_limits.md).

---

## The Staggered Finite-Difference Grid

Why does `Erebus.jl` place pressures, velocities, and shear stresses at different positions within each grid cell?
The short answer: a fully staggered finite-difference layout couples centered pressure differences directly to face-normal velocities, eliminating spurious checkerboard pressure oscillations without artificial stabilization ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

```text
    (i,j)---------Vy(i,j+1/2)---------(i,j+1)
      |                                  |
   Vx(i+1/2,j)    P, Pf(i+1/2,j+1/2)  Vx(i+1/2,j+1)
      |              T, phi              |
    (i+1,j)-------Vy(i+1,j+1/2)-------(i+1,j+1)
```

Each cell of width $\Delta x$ in $\text{m}$ and height $\Delta y$ in $\text{m}$ holds four distinct node families:
- **P nodes (cell centres).** Total pressure $P_t$ and pore-fluid pressure $P_f$ in $\text{Pa}$, temperature $T$ in $\text{K}$, porosity $\phi$, normal deviatoric stresses ($S_{xx}$ and spherical hoop component $S_{33}$ in $\text{Pa}$), and volumetric reaction sources.
- **Vx nodes (vertical faces).** Horizontal solid velocity $v_x$ and Darcy discharge $q_{xD}$ in $\text{m/s}$.
- **Vy nodes (horizontal faces).** Vertical solid velocity $v_y$ and Darcy discharge $q_{yD}$ in $\text{m/s}$.
- **Basic nodes (cell vertices).** Shear deviatoric stress $\sigma_{xy}$ in $\text{Pa}$, shear strain rate $\dot{\varepsilon}_{xy}$ in $\text{s}^{-1}$, shear viscosity $\eta$ in $\text{Pa}\cdot\text{s}$, shear modulus $G$, cohesion $C$, friction $\mu$, and tensile strength $\sigma_t$.

**Where this is checked.** `test/test_numerics.jl` and [Cross-Code Verification (i2elvis_planet)](../validation/i2elvis_crosscode.md) verify staggered velocity-pressure coupling.

---

## The Marker-in-Cell (MIC) Method

### Bilinear Marker-to-Grid Projection and Tiled Scatter

How are marker compositions, temperatures, and rheologies projected onto staggered grid nodes in parallel without race conditions?
The short answer: 4-point bilinear weights project each marker onto its surrounding staggered nodes.
A 4-color $2\times 2$-stride tiled scatter lets threads write directly into master grid arrays without thread-local copies or atomic locks.

For a marker displaced by $(\Delta x_m, \Delta y_m)$ from a staggered node for cell spacings $(\Delta x_\mathrm{cell}, \Delta y_\mathrm{cell})$, the dimensionless bilinear weight is:

$$w_{ij} = \left(1 - \frac{|\Delta x_m|}{\Delta x_\mathrm{cell}}\right)\left(1 - \frac{|\Delta y_m|}{\Delta y_\mathrm{cell}}\right)$$

Cells start with `grid.markers_per_cell_x` by `grid.markers_per_cell_y` markers per cell (default $4\times 4$, minimum $2\times 2$).
By default (`solver.p2m_mode = :tiled`), `interpolate_markers_to_grid!` bins markers into tiles of $T_\mathrm{tile}\times T_\mathrm{tile}$ cells (`solver.tile_size`, default $4$) and scatters them in 4 color passes ($2\times 2$ stride) so concurrent tiles never touch shared staggered boundary nodes.
When `solver.p2m_mode = :tiled`, `perform_thermochemical_reaction!` reuses the same 4-color tile partition (`ws.p2m`), producing bitwise-identical P-node reaction source grids for all thread counts.
Empty grid nodes with zero marker weight ($W_T \le 0$) are filled via `fill_zero_weight_nodes!` with the arithmetic mean of non-empty orthogonal neighbours (or a background fallback if isolated).

**Where this is checked.** `test/test_p2m_tiled.jl` and `test/test_threading.jl` test bitwise single-thread versus multi-thread parity.

### Cold-Floor-Guarded Marker Temperature Updates

Why can standard grid-increment interpolation cool rock markers unphysically, and how does `Erebus.jl` prevent it?
The short answer: near sharp rock-air or advective fronts, subtracting node start temperatures can cool a cold marker step after step until it falls below all four surrounding nodes.
`limit_marker_temperature_increment!` stops this with two sequential local floors and transfers rejected cooling to neighbouring rock markers.

Heat conduction creates no new interior minimum, and upwind pore-fluid advection cools a node no lower than its upstream neighbours while the fluid inflow Courant sum stays at or below $1$.
When updating rock markers (`tm < 3`), `limit_marker_temperature_increment!` applies two sequential floors:
1. During subgrid thermal relaxation (`solver.dsubgridt > 0`, $\Delta t > 0$), each rock marker stops at $T_\mathrm{floor,start} = \min(T_m^\mathrm{start}, T_\mathrm{nodes}^\mathrm{start})$, the minimum of its pre-relaxation temperature and its four step-start P-node temperatures.
2. During the main grid-solve increment, the marker stops at $T_\mathrm{floor,end} = \min(T_m^\mathrm{mid}, T_\mathrm{nodes}^\mathrm{end})$, evaluated from its post-relaxation temperature $T_m^\mathrm{mid}$ and the four step-end P-node temperatures.

Rejected cooling transfers in up to 4 passes (`max_passes`) to other rock markers sharing the same nodes, weighted by marker heat capacity and (under `geometry.spherical_metric = true`) spherical weight $2r_m$; any residual cooling that finds no eligible rock receiver is not delivered.
Heating carries no upper cap because internal sources can warm a marker above its nodes, and sticky-air markers (`tm >= 3`) take unguarded increments before resetting to ambient temperature on the next step.

**Where this is checked.** [Porous Shell](../validation/porous_shell.md) and `test/test_energy_balance.jl` test cold-floor drift elimination and heat conservation.

### Subgrid Thermal and Viscoelastic Stress Relaxation

How does `Erebus.jl` prevent marker temperatures and stresses from drifting away from the Eulerian grid over hundreds of steps?
The short answer: exponential subgrid relaxation damps sub-cell marker-to-grid differences over the local cell thermal diffusion timescale (`solver.dsubgridt`, default `1`) and optional Maxwell viscoelastic relaxation timescale (`solver.dsubgrids`, default `0`).

Because markers accumulate incremental grid changes $\Delta T$ from step 2 onward, sharp rock-air or conductivity contrasts would otherwise build marker-node temperature spreads of hundreds of kelvin.
When `solver.dsubgridt > 0`, `apply_subgrid_temperature_diffusion!` relaxes each rock marker with conductivity $k_m$ and volumetric capacity $(\rho c_p)_m$ (including melting apparent capacity) toward the step-start interpolated grid temperature $T_\mathrm{grid}(x_m, y_m)$:

$$\delta T_m = \left(T_m - T_\mathrm{grid}(x_m, y_m)\right)\left[\exp\!\left(-d_\mathrm{subgridt}\frac{k_m \Delta t}{(\rho c_p)_m}\,2\!\left(\frac{1}{\Delta x^2} + \frac{1}{\Delta y^2}\right)\right) - 1\right]$$

Subtracting the heat-capacity-weighted node mean of $\delta T_m$ from the grid increment conserves planar rock heat $\sum_m (\rho c_p)_m \Delta T_m$ (unless all rock markers in a cell hit their cold floor).
In the 20-step dry porous-shell test ($R_p = 20\;\text{km}$, $\Delta t = 50\;\text{kyr}$), subgrid relaxation lowers peak marker-grid spread from $119\;\text{K}$ to $32\;\text{K}$ at $N_x = 65$ (`84 K` versus `146 K` at $N_x = 33$); using 2-D bilinear weights leaves an $\mathcal{O}(\Delta x/r)$ spherical heat discrepancy near $r = 0$.

When `solver.dsubgrids > 0`, `apply_subgrid_stress_diffusion!` relaxes marker stresses $\sigma_m \in \{\sigma_{xx,m}, \sigma_{xy,m}, S_{33,m}\}$ over Maxwell time $\tau_{\mathrm{Maxwell},m} = \eta_{vp,m}/G_m$ (using viscoplastic `etavpm`, or `etasolidm[tm]`, and inverse shear modulus `inv_gggtotalm`, or `1/gggsolidm[tm]`):

$$\Delta\sigma_{\mathrm{subgrid},m} = \left(\sigma_\mathrm{grid}(x_m, y_m) - \sigma_m\right)\left[1 - \exp\!\left(-d_\mathrm{subgrids}\frac{\Delta t\,G_m}{\eta_{vp,m}}\right)\right]$$

**Where this is checked.** `test/test_simulation_modular_steps.jl` and [Porous Shell](../validation/porous_shell.md) test subgrid thermal and stress relaxation.

### RK4 Advection, Upwind Pore-Fluid Heat, and Pressure Updates

How do markers move with solid flow while pore-fluid heat advection and marker pressures stay synchronized with the grid?
The short answer: markers follow 4th-order Runge-Kutta (RK4) trajectories in the solid velocity field.
Pore-fluid heat enters the Eulerian P-node solve via Courant-bounded first-order upwinding, and solved pore pressures interpolate back onto markers after every Stokes-Darcy solve (even when `reaction.active = false`).

1. **Lagrangian RK4 advection (`move_markers_rk4!`).** Integrates marker positions through the solid velocity field using 4th-order Runge-Kutta steps with 2nd-order continuity-based parabolic velocity interpolation, keeping marker temperatures fixed during transport.
2. **Upwind pore-fluid heat (`compute_fluid_advection_heat!`).** Adds $(\rho c_p)_f(T_\mathrm{up})\,|q_D|\,(T_\mathrm{up} - T)/h$ through each inflow face of spacing $h$ (multiplied by $m_F$ when `geometry.spherical_flow = true`), introducing numerical diffusivity $|q_D|h/2$ scaled by $(\rho c_p)_f/(\rho c_p)$.
   `fluid_advection_inflow_rate` restricts $\Delta t$ so the inflow Courant sum $\sum_\mathrm{inflow}(\rho c_p)_f(T_\mathrm{up})|q_D|\Delta t / (\rho c_p\,h) \le 1$, guaranteeing monotonicity.
3. **Hydrostatic initialization and pressure sync (`update_marker_pressures!`).** `setup_simulation_markers_and_state` initializes rock marker pressures `pfm0` at radius $r \le R_p$ with bulk solid density $\rho_s = \rho_{\mathrm{grain},m}(1 - \phi_m)$ via:

$$P_\mathrm{hydro}(r) = P_\mathrm{amb} + c_\mathrm{grav}\pi G \rho_s^2\left(R_p^2 - r^2\right)$$

In `_init_hydrostatic_marker_pressure!` (pore-fluid runs), $c_\mathrm{grav} = 2/3$ for `:enclosed_mass` spherical gravity and $c_\mathrm{grav} = 1$ for `:poisson2d` (under `porosity.model = :henke2012`, `dry_hydrostatic_profile` integrates the $\frac{8}{3}\pi G\rho$ 2-D Poisson gravity so uniform density gives $c_\mathrm{grav} = 2/3$ in both modes).
**Known limit.** Because `:poisson2d` scales Poisson density by $2/3$, using $c_\mathrm{grav} = 1$ in `_init_hydrostatic_marker_pressure!` initializes pore-fluid marker pressure `pfm0` $1.5\times$ above hydrostatic balance until the first Stokes-Darcy solve updates `pfm0` via `update_marker_pressures!`.
After every Stokes-Darcy solve, bilinear interpolation updates `pfm0` from P-node `pf` for melting, reaction, and solubility laws.

**Where this is checked.** `test/test_fluid_advection_heat.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md) test upwind fluid heat and RK4 transport.

---

## Spherical Annulus Operators on the Two-Dimensional Grid

### Spherical Face Weights in the Continuity Rows

How does a 2-D Cartesian continuity stencil conserve volume and mass like a 3-D sphere?
The short answer: multiplying every interior cell-face flux by $m_F = w_F / w_P$, the ratio of face out-of-plane width $w_F = 2r$ to regularized cell weight $w_P$, reproduces the 3-D spherical divergence operator while preserving exact telescoping flux conservation ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).

By default, `geometry.spherical_flow` inherits `geometry.spherical_metric = true` (set `geometry.spherical_flow = false` for unweighted 2-D planar divergence).
For any flow vector $\mathbf{u}$ ($\mathbf{v}_s$ in total continuity, $\mathbf{q}_D$ in fluid continuity) through variable slice thickness $w(r) = 2r$, the weighted divergence on an interior P cell is:

$$\nabla_\mathrm{sph} \cdot \mathbf{u} = \frac{1}{w_P}\nabla_\mathrm{2D} \cdot (w\mathbf{u})$$

For purely radial motion $u_r(r)$, $\nabla_\mathrm{sph}\cdot\mathbf{u}$ adds $u_r/r$ to $\partial_r u_r + u_r/r$, recovering $\frac{1}{r^2}\partial_r(r^2 u_r)$.
Each of the four face fluxes of an interior continuity row (inside the domain-perimeter anchor ring) is multiplied by $m_F = w_F/w_P$, where the factor $2$ in $w = 2r$ cancels and $w_P$ is defined so the discrete weighted divergence of $(x - x_c, y - y_c)$ equals $3$ to machine round-off on every cell.
Because adjacent cells share $w_F$ on their common face, $\sum_P w_P(\nabla_\mathrm{sph}\cdot\mathbf{u})_P \Delta x\Delta y$ telescopes identically to boundary fluxes; in the 4-variable condensed system ([Linear System Solvers](linear_solvers.md#Analytical-Darcy-Elimination-(4-Variable-System))), eliminated Darcy buoyancy terms carry the same face weights while volumetric compaction and storage remain unweighted.

**Where this is checked.** [Spherical Darcy Flow](../validation/spherical_darcy_flow.md), [Spherical Compaction](../validation/spherical_compaction.md), and `test/test_spherical_flow_rows.jl`.

### Spherical Momentum and the Out-of-Plane Stress

How do the 2-D momentum equations incorporate 3-D hoop stress as spherical shells expand or contract radially?
The short answer: `geometry.spherical_flow = true` solves the spherical-annulus momentum balance using full 3-D deviatoric stresses ($\tau_{xx}, \tau_{yy}, \tau_{xy}, \tau_{33}$), tracking the out-of-plane hoop stress $S_{33} = \tau_{33}$ with its own viscoelastic history on markers and P nodes ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).

In the equatorial slice of width $w = 2r$, pressure forces from the weighted stress divergence cancel the pressure part of out-of-plane normal stress $\sigma_{33}$, leaving unweighted $-\partial_i P_t$ alongside weighted deviatoric traction and hoop resistance:

$$\frac{1}{w}\frac{\partial (w\tau_{ij})}{\partial x_j} - \tau_{33}\frac{1}{w}\frac{\partial w}{\partial x_i} - \frac{\partial P_t}{\partial x_i} + \rho_\mathrm{total} g_i = 0, \qquad i, j \in \{x, y\}$$

For radial flow in an isoviscous sphere without gravity, $v_r \propto 1/r^2$ maintains uniform $P_t$.
The 3-D deviatoric stress $\tau_{ij} = 2\eta(\dot{\varepsilon}_{ij} - \frac{1}{3}\delta_{ij}\nabla_\mathrm{sph}\cdot\mathbf{v}_s)$ uses out-of-plane strain rate $\dot{\varepsilon}_{33} = \nabla_\mathrm{sph}\cdot\mathbf{v}_s - \nabla_\mathrm{2D}\cdot\mathbf{v}_s$, so isotropic 3-D dilation yields $\dot{\varepsilon}_{xx} = \dot{\varepsilon}_{yy} = \dot{\varepsilon}_{33}$ and zero deviatoric stress to round-off.
Storing $S_{xx} = (\tau_{xx} - \tau_{yy})/2$ and $S_{33} = \tau_{33}$ reconstructs $\tau_{xx} = S_{xx} - S_{33}/2$ and $\tau_{yy} = -S_{xx} - S_{33}/2$, updates $S_{33}$ viscoelastically (`s33m`, `S330`), and evaluates plastic yield and shear dissipation with the 3-D invariant:

$$J_2 = S_{xx}^2 + S_{xy}^2 + \frac{3}{4}S_{33}^2$$

**Where this is checked.** [Spherical Momentum](../validation/spherical_momentum.md) verifies radial stress, uniform-dilation invariance, and pressure balance.

### Coupled Face-Weighted Fluxes and Configuration Constraints

Which other transport operators use the spherical face multipliers $m_F$, and what configuration rules guard `geometry.spherical_flow`?
The short answer: surface venting conductance, silicate-melt compaction divergence, and upwind pore-fluid heat advection share the same P-cell multipliers $m_F$, while configuration validation restricts `spherical_flow = true` to the direct solver with `spherical_metric = true` and `mpi.enable = false`.

Three coupled operators apply $m_F = w_F/w_P$:
- **Surface venting.** Open rock-surface face conductance $C_F$ scales to $m_F C_F$, giving 3-D volumetric drain rate $m_F C_F(P_f - P_\mathrm{vent})$ consistent with $(\phi - \phi_\min)/\Delta t$.
- **Silicate-melt compaction pressure.** $P_\mathrm{comp} = -\zeta_m(\nabla_\mathrm{sph}\cdot\mathbf{v}_s)$ uses the weighted solid divergence.
- **Upwind pore-fluid heat advection.** Scales inflow face heat rates by $m_F$ so $\sum_P w_P Q_{\mathrm{fluid},P}\Delta x\Delta y = 0$ to round-off for constant $(\rho c_p)_f$ and divergence-free spherical Darcy flow (`test/test_fluid_advection_heat.jl`; $m_F - 1 = \mathcal{O}(\Delta x/r)$ away from $r = 0$, while central cell volume $w_P\Delta x\Delta y \propto \Delta x^3$ vanishes at third order).

Two 2-D approximations and three runtime contracts apply:
- Uniform translation through $r = 0$ leaves a 2-D residual $\propto u_0\cos\theta / r$, and Darcy friction face splitting plus marker areas $A_m$ remain 2-D.
- Enabling `geometry.spherical_flow = true` requires `geometry.spherical_metric = true`, `solver.hydromech_solver = :direct`, and `mpi.enable = false` (`ArgumentError` otherwise).
- Direct assembly calls require finite `(xcenter, ycenter)` matching grid coordinate dimensions.
- Checkpoint restarts cannot flip `geometry.spherical_flow`; checkpoints missing `S33`/`s33m` load zeroed when `spherical_flow = false` and throw an error when `true`.

!!! details "Spherical discretization order, hoop stencils, and checkpoint fields"
    - Away from $r = 0$, $m_F - 1 = \mathcal{O}(\Delta x/r)$, whereas on the innermost cell ring $m_F - 1 = \mathcal{O}(1)$ while cell volume $w_P\Delta x\Delta y \propto \Delta x^3$; the weighted divergence operator converges at first order in $L_2$.
    - Velocity rows use face-to-velocity weights $m_F = w_F/w_V$ and hoop geometric factor $(m_E - m_W)/\Delta x$ multiplying the 2-node P-cell mean of $\tau_{33}$ (reproducing radial equilibrium $\partial_r\sigma_{rr} + (2\sigma_{rr} - \sigma_{\varphi\varphi} - \sigma_{33})/r = 0$), while shear heating $\boldsymbol{\tau}:\boldsymbol{\tau}/(2\eta)$ uses the 3-D invariant $J_2$ and in-plane rotation leaves $S_{33}$ invariant.
    - When weighted Darcy divergence $\nabla_\mathrm{sph}\cdot\mathbf{q}_D \ne 0$, upwind fluid heat adds net compression/reaction heat; `load_simulation_state` refuses checkpoints whose saved config lacks `geometry.spherical_flow`, and missing `S33`, `S330`, `DS33`, or `s33m` fields load zeroed only when `spherical_flow = false`.

**Where this is checked.** `test/test_spherical_flow_rows.jl`, `test/test_fluid_advection_heat.jl`, and `test/test_simulation_state.jl`.
