# Boundary Conditions and Model Limits

Boundary conditions at the outer box walls and at the spherical planetary surface close the coupled mechanical, Darcy, and thermal equations.
This chapter explains the exterior Cartesian box walls, the sticky-air versus cut-cell surface thermal boundaries, and the structural approximations of the 2-D equatorial-slice formulation.

Staggered grid stencils appear in [Discretization & Numerics](discretization_numerics.md), and linear and nonlinear solvers appear in [Linear System Solvers](linear_solvers.md) and [Nonlinear Iterations & Timesteps](nonlinear_iterations.md).

---

## Domain-Perimeter Mechanical, Pressure, and Sticky-Air Boundaries

Embedding a self-gravitating spherical planetesimal inside a rectangular Cartesian grid separates the outer box walls from the deforming planetary surface ([Gerya, 2019](../reference/bibliography.md#Primary-References)).
Four boundary treatments enclose the computational domain:
- **Free-slip mechanical box walls** enforce zero normal velocity and zero tangential shear stress along all four outer box edges.
- **Ambient pressure perimeter** pins both total pressure and pore-fluid pressure along the outer interior perimeter ring to the current ambient nebular or space pressure.
- **Low-viscosity sticky-air buffer** surrounds the rocky planetesimal with a nearly massless, low-viscosity medium ($10^{16}\;\text{Pa}\cdot\text{s}$, three orders of magnitude softer than cold rock) so surface topography relaxes freely without body-fitted remeshing.
- **Insulated outer thermal walls** impose zero heat flux on the outer box edges while the planetary surface exchanges heat either through ambient sticky-air markers or across an exact circular cut-cell boundary.

!!! details "Perimeter index rings and material keys"
    Dirichlet pressure rows act along interior perimeter indices $i \in \{2, N_y\}$ and $j \in \{2, N_x\}$ ($P_t = P_f = p_\mathrm{surface}$), while outer ghost rows ($i \in \{1, N_y + 1\}$, $j \in \{1, N_x + 1\}$) hold algebraic identity equations for uniform staggered indexing.
    Sticky air (`tm >= 3`) uses `materials.etasolidm[3] = 1e16 Pa s` against cold rock `1e19 Pa s`, with surface thermal mode selected by `thermodynamics.surface_temperature` (`:sticky_air` default, `:fixed`, or `:insulated`).

**Where this is checked.** `test/test_numerics.jl` and [Cross-Code Verification (i2elvis_planet)](../validation/i2elvis_crosscode.md).

---

## Thermal Boundary at the Planet Surface

### Heat loss and the insulated box

A planetesimal cools only when something takes heat from its surface.
The walls of the box are insulated, so the air around the body must take up this heat.
Three switches make the air a heat sink:

- `disk.enabled`: the air has the temperature of the disk.
- `atmosphere.active`: a 1-D atmosphere sets the temperature of the air.
- `thermodynamics.surface_radiation`: the surface radiates to the ambient temperature `disk.t_ambient`, also with `disk.enabled = false`.
  It needs `thermodynamics.emissivity > 0`, because a surface with emissivity 0 lets no heat through, also when the disk or the atmosphere sets the temperature of the air.

These switches act through the air, so a box that holds only rock and no air markers cannot cool, whatever switch is on.
Erebus does not check this case.

The 8 files `configs/hydrothermal_reaction_*.toml` and `configs/default.toml` use a fixed disk temperature of 170 K.
The body in these runs loses heat to the disk through the air.

With all 3 switches off, the air has only its initial temperature and warms up with the rock.
The box then keeps all the decay heat of $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$, and the error of the temperature grows with the length of the run.
Erebus therefore stops such a run before its first step, and also before the first step of a restart.
The error message for this case names the 3 switches and points to `configs/default.toml`.
A benchmark can ask for the closed box with `thermodynamics.surface_temperature = "insulated"`.
Erebus rejects this value if one of the 3 switches is on, because the box is then not closed.
A checkpoint of a closed run without this value continues as a closed box only when the restart sets the value and also uses `--force-restart-config`.
With all three switches off the value does not change the equations, so the run continues with the same physics.

**Known limit.** The insulated box has no heat loss at its surface, but 3 other processes can still change its heat.
Vented fluid carries its latent heat away (`venting.latent_cooling`).
Accretion adds rock at the temperature `disk.t_ambient`, although the disk is off in this box.
The dispersal of the disk and the heat of the impacts change this temperature.
Telescoping (`telescoping.active`) enlarges the box during a run and adds air at its initial temperature.
Venting alone does not count as a heat loss, because it stops when no fluid is left.

!!! details "Where the check runs"
    `check_surface_heat_loss(cfg)` runs at the start of `run_simulation` and `simulation_loop`, before the output folder is made.
    `init_simulation(cfg)` checks only that the value of `surface_temperature` fits the other switches.
    `load_config` and `validate_config` accept a file without heat loss, so that such a file can still be read and changed.
    `default_config()` leaves all 3 switches off.
    Supply a file such as `configs/default.toml` or change the configuration before you start the run.

**Where this is checked.** `test/test_insulated_box.jl` compares the heat of a closed box with the decay heat of its markers, and lets a hot body cool to the disk temperature.

### Fixed Planet-Radius Cut-Cell Thermal Boundary

Under the default sticky-air thermal boundary, near-surface grid cells average rock and sticky-air marker heat capacities and conductivities together, smearing the effective thermal boundary over roughly one grid cell.
For constant-radius conductive benchmarks requiring sub-cell boundary placement, the `:fixed` cut-cell thermal mode pins the disk temperature directly along the circular surface $r = R_p$ in three steps:
1. **Exterior Dirichlet nodes:** every cell center outside $R_p$ fixes directly to the ambient disk temperature.
2. **Rock-only interior properties:** interior cell centers ($r \le R_p$) average heat capacity, temperature, and radiogenic heating over rock markers alone so adjacent air markers contribute zero artificial thermal inertia.
3. **Cut-cell chord conductivity scaling:** on any grid face crossing the planetary surface at chord distance $d$ from the interior node, face thermal conductivity scales inversely with $d$ so heat conducts over the exact physical distance to $r = R_p$:

$$k_\mathrm{face} = k\,\frac{\Delta x}{\max(d, 10^{-3}\Delta x)}$$

Here $k$ is rock thermal conductivity in $\text{W/(m}\cdot\text{K)}$ and $\Delta x$ is grid spacing in m ($y$-faces use $\Delta y$ identically).
To prevent very thin cut faces ($d \ll \Delta x$) from over-cooling interior rock in a single step, the explicit spherical curvature term retains uncut rock conductivities.

### Operational Restrictions and Cut-Cell Convergence

Because the cut-cell boundary assumes a stationary circular surface held at the disk temperature, configuration validation restricts `:fixed` mode to constant-radius runs without accretion, domain telescoping, surface venting, an overlying 1-D atmosphere, or linearized Stefan-Boltzmann surface radiation.
On steady 3-D spherical conduction grids at $N_x = 65$ with the body center shifted 0.37 cells off a node, effective-radius error reaches 0.39 cells without chord scaling, more than 5 times the cut-cell error.
With cut-cell chord scaling and a node-centered sphere, effective-radius error drops from 0.030 cells at $N_x = 33$ to 0.016 cells at $N_x = 65$ and 0.0086 cells at $N_x = 129$, converging at order 1.8 or better in physical meters.

!!! details "Empty-node promotion, module guards, and measured grid-convergence errors"
    `thermodynamics.surface_temperature = :fixed` requires `disk.enabled = true` and rejects accretion, telescoping, venting, atmosphere, and `thermodynamics.surface_radiation` (`ArgumentError`).
    Free nodes within $1.5$ cells of $R_p$ that temporarily hold zero rock markers promote to fixed disk-temperature nodes for that step (tracked in `state.accumulators.fixed_surface_counts`), while empty nodes deeper inside throw `ArgumentError`; the $10^{-3}\Delta x$ chord floor caps $k_\mathrm{face}$ at `1000` times rock conductivity $k$ while $Q_\mathrm{metric}$ uses uncut `KXu`/`KYu`.

    In `test/test_fixed_surface_temperature.jl`, steady spherical conduction effective-radius error $|R_\mathrm{eff} - R_p|$ drops from $0.030\,\Delta x$ ($N_x = 33$) to $0.016\,\Delta x$ ($N_x = 65$) and $0.0086\,\Delta x$ ($N_x = 129$, $< 0.05\,\Delta x$ with physical-distance convergence order $\ge 1.8$, compared against $0.39\,\Delta x$ at $N_x = 65$, centre shift $0.37$, without cut-cell scaling).
    Cooling from $1000\;\text{K}$ keeps nodes above $T_\mathrm{disk}$ with uncut metric faces (putting cut faces into $Q_\mathrm{metric}$ drops a node to $245.4\;\text{K}$ below a $250\;\text{K}$ disk); an extreme 100-diffusion-time marker step at $N_x = 17$ from $1000\;\text{K}$ can undershoot a $290\;\text{K}$ disk, whereas a 10-diffusion-time step stays above $290\;\text{K}$ and `time.DTmax` bounds normal runs.

**Known limit.** Cut-cell convergence order is verified on the Eulerian grid heat solve; full marker-in-cell steps add sub-cell marker relaxation within the outermost cut cells.

**Where this is checked.** `test/test_fixed_surface_temperature.jl` and [Porous Shell](../validation/porous_shell.md).

---

## Physical and Numerical Model Limits

### Geometry, Gravity, and Sticky-Air Approximations

Three structural approximations define the physical scope of the 2-D equatorial-slice model:
- **Equatorial slice with 3-D spherical shell weights.** Out-of-plane shell thickness $w_\mathrm{3D} = 2r$ gives radial conduction, Darcy flow, compaction, venting, and global mass/volatile integrals exact 3-D spherical scaling, while convective plume planforms remain 2-D annular rolls rather than 3-D spherical-harmonic cells ([Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
- **Radially symmetric versus 2-D cylindrical self-gravity.** Default enclosed-mass gravity captures exact $1/r^2$ radial gravity through core-mantle density jumps while omitting non-radial gravitational multipoles, whereas optional 2-D Poisson gravity captures lateral anomalies with $1/r$ cylindrical exterior decay ([Governing Equations](governing_equations.md#Two-Dimensional-Poisson-Self-Gravity)).
- **Sticky-air viscosity window.** Sticky air ($10^{16}\;\text{Pa}\cdot\text{s}$) is three orders of magnitude softer than cold solid rock ($10^{19}\;\text{Pa}\cdot\text{s}$), allowing solid topography to relax freely. It remains stiffer than the numerical magma floor ($10^{12}\;\text{Pa}\cdot\text{s}$), acting as a viscous lid over exposed surface magma unless surface relief stays small.

**Where this is checked.** [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).

### Solver Scaling and Multiphase Transport Scope

- **Direct versus iterative linear solver scope.** Spherical-flow runs use direct sparse factorization, scaling up to $1025\times 1025$ grids via multi-threaded 64-bit oneMKL PARDISO (on `x86_64` Linux) with 4-variable Darcy elimination ([High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md)). Experimental Krylov and multigrid solvers require planar 2-D mode, and standalone GPU and MPI kernels are not called by the main time-stepping loop.
- **Operator-split metal and magma drift.** Liquid iron and silicate magma migrate via explicit CFL-subcycled finite-volume drift-flux transport rather than carrying three separate momentum velocity fields in the Stokes-Darcy matrix.
- **Single pore-fluid continuum.** The grid Darcy solver tracks one pore-fluid pressure field; if deep porous rock compacts while surface venting is disabled, lost pore volume closes locally without lateral expelled-water tracking. The pore water is always liquid above its melting point; it never boils ([Boiling of Pore Water](pore_water_boiling.md)).

**Where this is checked.** `test/test_conservation_closure.jl`, `test/test_magma_transport.jl`, and `test/test_tooling.jl`.
