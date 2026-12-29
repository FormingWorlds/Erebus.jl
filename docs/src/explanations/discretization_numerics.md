# Discretization and Numerical Methods

`Erebus.jl` discretizes the continuum planetesimal equations with a hybrid Eulerian-Lagrangian Marker-in-Cell method.
A fixed 2-D staggered grid solves for pressures, velocities, and stresses without mesh distortion, while Lagrangian marker particles move with the rock and carry composition, porosity, volatile budgets, and temperature without advective numerical diffusion.
This chapter explains the staggered grid layout, marker-to-grid projection and relaxation, and the spherical annulus weights that give a 2-D equatorial slice 3-D spherical conservation.

Sparse linear solvers appear in [Linear System Solvers](linear_solvers.md), nonlinear loops and adaptive time steps appear in [Nonlinear Iterations & Timesteps](nonlinear_iterations.md), and outer boundary conditions appear in [Boundary Conditions & Limits](boundary_conditions_and_limits.md).

---

## The Staggered Finite-Difference Grid

Placing pressures and velocities at the same grid point allows spurious checkerboard pressure modes to decouple from velocity differences.
A fully staggered finite-difference cell places scalar pressures in cell centers, normal velocities on cell faces, and shear stresses on cell corners so centered pressure differences drive face velocities directly ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

```text
    (i,j)---------Vy(i,j+1/2)---------(i,j+1)
      |                                  |
   Vx(i+1/2,j)    P, Pf(i+1/2,j+1/2)  Vx(i+1/2,j+1)
      |              T, phi              |
    (i+1,j)-------Vy(i+1,j+1/2)-------(i+1,j+1)
```

Each cell of width $\Delta x$ and height $\Delta y$ contains four staggered node families:
- **Cell centers (P nodes):** total pressure, pore-fluid pressure, temperature, porosity, normal deviatoric stresses (including out-of-plane spherical hoop stress), and volumetric reaction sources.
- **Vertical faces (Vx nodes):** horizontal solid velocity and horizontal Darcy fluid flux.
- **Horizontal faces (Vy nodes):** vertical solid velocity and vertical Darcy fluid flux.
- **Cell corners (basic nodes):** shear stress, shear strain rate, shear viscosity, elastic shear modulus, cohesion, friction coefficient, and tensile strength.

**Where this is checked.** `test/test_numerics.jl` and [Cross-Code Verification (i2elvis_planet)](../validation/i2elvis_crosscode.md).

---

## The Marker-in-Cell Method

### Bilinear Projection and Lock-Free Tiled Scatter

Each marker projects its physical properties onto the four surrounding nodes of a given staggered family using standard area-weighted bilinear weights:

$$w_{ij} = \left(1 - \frac{|\Delta x_m|}{\Delta x_\mathrm{cell}}\right)\left(1 - \frac{|\Delta y_m|}{\Delta y_\mathrm{cell}}\right)$$

Here $(\Delta x_m, \Delta y_m)$ is the marker offset from node $(i, j)$ in m, and $(\Delta x_\mathrm{cell}, \Delta y_\mathrm{cell})$ are the cell dimensions in m.
Markers are binned into spatial tiles and scattered in four non-overlapping passes so concurrent tiles never share a boundary node.
CPU threads therefore write directly without locks, producing bitwise-identical results for all thread counts.

!!! details "Default seeding density, 4-color tiling, and empty-node fallback"
    Cells initialize with `grid.markers_per_cell_x` by `grid.markers_per_cell_y` markers ($4\times 4$ default, $2\times 2$ minimum).
    Under default `solver.p2m_mode = :tiled` (`solver.tile_size = 4`), `interpolate_markers_to_grid!` and `perform_thermochemical_reaction!` share the 4-color ($2\times 2$ stride) tile partition `ws.p2m`, while `fill_zero_weight_nodes!` fills any zero-weight node from the arithmetic mean of non-empty orthogonal neighbors.

**Where this is checked.** `test/test_p2m_tiled.jl` and `test/test_threading.jl`.

### Cold-Floor-Guarded Marker Temperature Updates

Near a steep cold boundary or sharp advection front, standard Marker-in-Cell increment interpolation (subtracting interpolated step-start nodal temperatures from step-end nodal temperatures) can repeatedly cool an already cold rock marker below all four of its surrounding cell centers.

To prevent sub-ambient cold drift, rock marker cooling is bounded at two stages.
The first step of a run has no limit, because the markers take the temperature of the grid there.
First, subgrid thermal relaxation cannot cool a marker below its own temperature and its four step-start nodes; second, the main grid-increment update cannot cool it below its post-relaxation temperature and the four step-end nodes.
Any rejected cooling transfers to neighboring rock markers sharing the same cell nodes (unless no eligible rock receiver remains in the cell), while marker heating stays uncapped so internal sources warm parcels freely.
In rock with pore ice, the second stage limits the enthalpy, which [includes the heat of fusion](hydration_and_hydrothermal.md#Heat-of-Fusion-Between-the-Markers-and-the-Grid).

!!! details "Two-stage floor definitions and 4-pass redistribution"
    In `limit_marker_temperature_increment!`, rock markers (`tm < 3`) enforce $T_\mathrm{floor,start} = \min(T_m^\mathrm{start}, T_\mathrm{nodes}^\mathrm{start})$ during subgrid relaxation and $T_\mathrm{floor,end} = \min(T_m^\mathrm{mid}, T_\mathrm{nodes}^\mathrm{end})$ during grid-increment interpolation, transferring rejected cooling in up to 4 passes weighted by marker heat capacity (and $2r_m$ when `geometry.spherical_metric = true`); sticky-air markers (`tm >= 3`) reset to ambient temperature each step.
    In rock with pore ice, `_give_ice_heat_to_markers!` uses the same function for the second stage on the enthalpy of the rock and its ice.
    The relaxation moves sensible heat only, so the ice of a marker keeps its melted fraction $f$ from the start of the step.
    The enthalpy after the relaxation, as a temperature in K, is then

    $$h_m^\mathrm{mid} = T_m^\mathrm{mid} + \Theta_m f(T_m^\mathrm{start})$$

    Here $T_m^\mathrm{mid}$ is the marker temperature after the relaxation and its limit.
    The warming of the marker by the heat of fusion of all its ice is $\Theta_m$, in K.
    The floor of the enthalpy at the end of the step is

    $$h_{\mathrm{floor},m} = \min\left(h_m^\mathrm{mid},\ T_\mathrm{min} + \Theta_m f(T_\mathrm{min})\right)$$

    Here $T_\mathrm{min}$ is the lowest of the four step-end node temperatures.

**Where this is checked.** [Porous Shell](../validation/porous_shell.md), [Ice, Hydration & Dehydration](../validation/ice_hydration.md#Melting-front-and-heat-balance-of-rock-with-pore-ice) and `test/test_energy_balance.jl`.

### Subgrid Thermal and Viscoelastic Stress Relaxation

Because markers accumulate temperature and stress increments step after step rather than re-interpolating full grid fields (which would cause strong numerical diffusion), sub-cell spreads can gradually build between nearby markers inside the same cell.
Exponential subgrid relaxation damps those sub-cell discrepancies over the local cell thermal diffusion timescale (and optionally over the Maxwell viscoelastic relaxation time for stresses).
Subtracting the heat-capacity-weighted cell mean back from the grid increment conserves planar rock heat unless all rock markers in a cell hit their cold floor ([Gerya, 2019](../reference/bibliography.md#Primary-References)):

$$\delta T_m = \left(T_m - T_\mathrm{grid}(x_m, y_m)\right)\left[\exp\!\left(-d_\mathrm{subgridt}\frac{2 k_m \Delta t}{(\rho c_p)_m}\left(\frac{1}{\Delta x^2} + \frac{1}{\Delta y^2}\right)\right) - 1\right]$$

Here $T_m$ is marker temperature, $T_\mathrm{grid}(x_m, y_m)$ is the interpolated step-start grid temperature, $k_m$ and $(\rho c_p)_m$ are marker thermal conductivity and volumetric heat capacity, and $d_\mathrm{subgridt}$ is the dimensionless subgrid diffusion weight (`1.0` by default).

!!! details "Measured spread reduction and subgrid Maxwell stress relaxation"
    With `solver.dsubgridt = 1.0` (`apply_subgrid_temperature_diffusion!`), subgrid relaxation cuts peak marker-grid spread in the 20-step porous-shell benchmark from 119 K to 32 K at $N_x = 65$ (leaving only an $\mathcal{O}(\Delta x/r)$ 2-D-to-spherical weight difference near $r = 0$).
    When `solver.dsubgrids > 0` (`0.0` default), `apply_subgrid_stress_diffusion!` relaxes $\{\sigma_{xx,m}, \sigma_{xy,m}, S_{33,m}\}$ via $(\sigma_\mathrm{grid} - \sigma_m)[1 - \exp(-d_\mathrm{subgrids}\Delta t\,G_m/\eta_{vp,m})]$.

**Where this is checked.** `test/test_simulation_modular_steps.jl` and [Porous Shell](../validation/porous_shell.md).

### Marker Advection, Upwind Fluid Heat, and Pressure Sync

Three transport and synchronization updates couple the Lagrangian markers to the solved Eulerian velocities and pressures on each step:
1. **Fourth-order Runge-Kutta marker advection** moves markers along smooth solid-velocity streamlines using divergence-consistent velocity interpolation without diffusing marker temperatures.
2. **Courant-bounded upwind pore-fluid heat advection** transports heat carried by percolating Darcy water across Eulerian cell faces while restricting the time step so inflow Courant numbers never exceed unity.
3. **Marker pore-pressure synchronization** initializes rock markers along an analytical hydrostatic pressure parabola at startup and interpolates solved P-node fluid pressures back onto markers after every Stokes-Darcy solve for phase-equilibrium and solubility laws.

!!! details "Upwind inflow Courant limit, hydrostatic startup parabola, and known limit"
    `move_markers_rk4!` advects markers through $\mathbf{v}_s$; `compute_fluid_advection_heat!` adds $(\rho c_p)_f(T_\mathrm{up})|q_D|(T_\mathrm{up} - T)/h$ per inflow face (weighted by $m_F$ under `spherical_flow = true`), bounded by `fluid_advection_inflow_rate` so $\sum_\mathrm{inflow}(\rho c_p)_f|q_D|\Delta t/(\rho c_p h) \le 1$.
    For rock with pore water, the initial marker pressure `pfm0` is $P_\mathrm{amb} + c_\mathrm{grav}\pi G[\rho_s(1-\phi)]^2\max(0,R_p^2-r^2)$.
    Here $\rho_s$ is the grain density, $\phi$ the marker porosity and $P_\mathrm{amb}$ the larger of `geometry.psurface` and `disk.p_amb_disk`.
    The coefficient $c_\mathrm{grav}$ is $2/3$ for `:enclosed_mass` and $1$ for `:poisson2d`.
    For dry pores, `dry_hydrostatic_profile` integrates the weight of overlying material with pressure-dependent density and radial gravity.
    The initial pressure is this contribution plus `geometry.psurface`.
    After the solve, `update_marker_pressures!` updates the marker pressures.

**Known limit.** Under pore-fluid 2-D Poisson gravity, the startup hydrostatic marker pore pressure initializes 1.5 times above the $2/3$-scaled Poisson balance until the first Stokes-Darcy solve replaces it.

**Where this is checked.** `test/test_fluid_advection_heat.jl` and [Hydrothermal Convection & Spherical Cell Flow](../validation/hydrothermal_flow.md).

---

## Spherical Annulus Operators on the Two-Dimensional Grid

### Spherical Face Weights in the Continuity Rows

Spherical shells grow in surface area as $4\pi r^2$, whereas concentric circles in a 2-D plane grow only as $2\pi r$.
Multiplying every interior continuity-row face flux by the out-of-plane shell weight ratio $m_F = w_F / w_P$ (with slice thickness $w(r) = 2r$) turns the 2-D Cartesian divergence into an exact 3-D spherical radial divergence while preserving telescoping face-to-face flux conservation ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)):

$$\nabla_\mathrm{sph} \cdot \mathbf{u} = \frac{1}{w_P}\nabla_\mathrm{2D} \cdot (w\mathbf{u})$$

For purely radial flow $u_r(r)$, this weighted divergence matches $\frac{1}{r^2}\partial_r(r^2 u_r)$ up to grid truncation error, and the linear radial velocity field $(x - x_c, y - y_c)$ yields a discrete divergence of 3 to machine round-off on every interior cell.

**Where this is checked.** [Spherical Darcy Flow](../validation/spherical_darcy_flow.md), [Spherical Compaction](../validation/spherical_compaction.md), and `test/test_spherical_flow_rows.jl`.

### Spherical Momentum and the Out-of-Plane Stress

Expanding or compacting a spherical shell stretches or compresses rock in the out-of-plane azimuthal direction ($33$) just as strongly as in the 2-D slice plane.
When 3-D spherical flow is active, the momentum equations include the out-of-plane deviatoric hoop stress $\tau_{33}$ with its own viscoelastic marker memory and evaluate plastic yielding and shear heating from the full 3-D second stress invariant $J_2$ ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)):

$$\frac{1}{w}\frac{\partial (w\tau_{ij})}{\partial x_j} - \tau_{33}\frac{1}{w}\frac{\partial w}{\partial x_i} - \frac{\partial P_t}{\partial x_i} + \rho_\mathrm{total} g_i = 0, \qquad J_2 = S_{xx}^2 + S_{xy}^2 + \frac{3}{4}S_{33}^2$$

Here $w = 2r$ is the out-of-plane slice weight in m, $S_{33} = \tau_{33}$ is the out-of-plane deviatoric hoop stress in Pa, $S_{xy} = \tau_{xy}$ is the in-plane shear stress in Pa, and $S_{xx} = (\tau_{xx} - \tau_{yy})/2$ is half the in-plane normal stress difference (so $\tau_{xx} = S_{xx} - S_{33}/2$).
Under uniform isotropic 3-D dilation or compression, all three normal strain rates match and all deviatoric stresses vanish to round-off.

**Where this is checked.** [Spherical Momentum](../validation/spherical_momentum.md).

### Coupled Face-Weighted Fluxes and Configuration Constraints

To keep fluid drainage, melt compaction, and thermal advection consistent with the spherical continuity rows, three coupled operators apply the exact same P-cell face multipliers $m_F = w_F/w_P$:
- **Surface venting conductance** scales rock-air boundary drainage into 3-D volumetric sink rates.
- **Silicate-melt compaction pressure** uses the weighted 3-D divergence of the solid velocity.
  Leave `magma_transport.compaction_active = false` because the [pressure term has the wrong sign](magma_compaction.md) in melt flow.
- **Upwind pore-fluid heat advection** weights inflow face heat fluxes so divergence-free spherical Darcy circulation conserves integrated thermal energy to machine precision.

!!! details "Solver requirements, checkpoint compatibility, and discretization order"
    `geometry.spherical_flow` defaults to `geometry.spherical_metric` (`true`) and requires `spherical_metric = true`, `solver.hydromech_solver = :direct`, and `mpi.enable = false` (`ArgumentError` otherwise).
    Away from $r = 0$, $m_F - 1 = \mathcal{O}(\Delta x/r)$ and weighted divergence converges at first order in $L_2$ (while uniform rigid translation through $r = 0$, Darcy friction face splitting, and Lagrangian marker areas $A_m$ remain 2-D).
    Checkpoints store `S33`, `S330`, `DS33`, and `s33m`, and `load_simulation_state` forbids flipping `geometry.spherical_flow` on a restart.

**Where this is checked.** `test/test_spherical_flow_rows.jl`, `test/test_fluid_advection_heat.jl`, and `test/test_simulation_state.jl`.
