# Boundary Conditions and Model Limits

What happens at the edges of the computational box and at the planet surface, and what physical simplifications govern the 2-D model?
The simulation domain surrounds the planetesimal with free-slip box walls, an ambient pressure perimeter, and a soft "sticky-air" buffer layer, while the rocky surface takes its temperature either from sticky-air markers or from a cut-cell circle at radius $R_p$.
This page describes these boundary conditions and the physical and numerical limits of the 2-D equatorial-slice formulation.

Staggered grid operators appear in [Discretization & Numerics](discretization_numerics.md).
Linear and nonlinear solvers appear in [Linear System Solvers](linear_solvers.md) and [Nonlinear Iterations & Timesteps](nonlinear_iterations.md).

---

## Domain-Perimeter Mechanical, Pressure, and Sticky-Air Boundaries

How are outer box walls and the free planetary surface represented inside a rectangular Cartesian grid?
The short answer: the outer computational box applies free-slip velocity walls, constant ambient Dirichlet pressures, and zero heat flux.
Around the planetesimal, a low-density, lower-viscosity sticky-air buffer layer fills exterior space so the rocky surface deforms freely ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

Four domain-level boundary conditions enclose the $N_y \times N_x$ grid:
- **Mechanical walls.** Free-slip zero-normal-velocity and zero-shear-traction boundaries ($v_x = 0$ on vertical edges, $v_y = 0$ on horizontal edges).
- **Total and pore-fluid pressure perimeter.** Dirichlet boundary rows along the interior perimeter ($i \in \{2, N_y\}$, $j \in \{2, N_x\}$) pin both pressures to ambient surface pressure ($P_t = P_f = p_\mathrm{surface}$), while outer ghost rows ($i \in \{1, N_y + 1\}$, $j \in \{1, N_x + 1\}$) carry algebraic identity equations to preserve uniform staggered indexing.
- **Sticky-air buffer (`tm >= 3`).** Fills exterior space above the planetesimal at viscosity $10^{16}\;\text{Pa}\cdot\text{s}$ (`materials.etasolidm[3]`), three orders of magnitude softer than cold rock ($10^{19}\;\text{Pa}\cdot\text{s}$) so topography relaxes freely.
- **Box-edge thermal insulation.** Outer box faces enforce zero conductive heat flux, while planetesimal surface temperature comes either from sticky-air markers (`thermodynamics.surface_temperature = :sticky_air`, default) or from a cut-cell circle at radius $R_p$ (`:fixed`).

**Where this is checked.** `test/test_numerics.jl` and [Cross-Code Verification (i2elvis_planet)](../validation/i2elvis_crosscode.md) test perimeter boundary conditions and sticky-air free-surface mechanics.

---

## Thermal Boundary at the Planet Surface

### Fixed Planet-Radius Cut-Cell Thermal Boundary

How does `thermodynamics.surface_temperature = :fixed` pin temperature at the exact spherical radius $R_p$ instead of smearing it across rock-air boundary cells?
The short answer: `:fixed` pins all exterior pressure nodes ($r > R_p$) to the disk temperature, excludes sticky-air markers from interior rock-node capacities and conductivities, and scales rock-to-exterior boundary faces by a cut-cell chord factor so the Dirichlet condition acts at $r = R_p$.

Under the default `:sticky_air` mode, boundary P nodes blend rock and sticky-air marker heat capacities and conductivities, placing the effective thermal boundary up to one cell away from $R_p$.
Selecting `thermodynamics.surface_temperature = :fixed` modifies the implicit heat solve in three steps:
1. **Exterior Dirichlet nodes.** Every interior P node at radial distance $r > R_p$ becomes a fixed node solving $T = T_\mathrm{disk}$ (outer box-edge nodes keep zero-flux rows).
2. **Rock-only free-node properties.** Let $W$ be total bilinear marker weight at a free P node ($r \le R_p$).
   Free nodes evaluate $\rho c_p = \sum_{r} w_m(\rho c_p)_m / W$, $T = \sum_r w_m(\rho c_p)_m T_m / \sum_r w_m(\rho c_p)_m$, and $H = \sum_r w_m H_m / W$ over rock markers alone (`tm < 3`), dividing by $W$ so adjacent air markers add zero heat capacity; faces use rock-marker mean conductivity $k$ (falling back to the free-node rock value).
3. **Cut-cell boundary face scaling.** On a face crossing $r = R_p$ at chord distance $d$ in $\text{m}$ from the free node, face conductivity scales to:

$$k_\mathrm{face} = k\,\frac{\Delta x}{\max(d, 10^{-3}\Delta x)}$$

The flux $k(T_\mathrm{disk} - T)/d$ acts directly at $r = R_p$, while the $10^{-3}\Delta x$ floor caps $k_\mathrm{face}$ at 1000 times rock conductivity $k$ ($y$-faces use $\Delta y$ identically).
The explicit spherical metric source $Q_\mathrm{metric}$ retains uncut rock face conductivities (`KXu`, `KYu`) so thin cut faces never over-cool hot interiors below $T_\mathrm{disk}$ in a single backward-Euler step.

**Where this is checked.** `test/test_fixed_surface_temperature.jl` and [Porous Shell](../validation/porous_shell.md).

### Empty-Node Guards, Module Restrictions, and Cut-Cell Convergence Order

What configuration guards protect `:fixed`, and how fast does the cut-cell boundary converge with grid resolution?
The short answer: `:fixed` applies to constant-radius bodies with `disk.enabled = true`, promotes empty near-surface nodes within $1.5$ cells of $R_p$ to fixed nodes (throwing `ArgumentError` deeper inside), and achieves near-second-order ($\ge 1.8$) geometric radius convergence on steady spherical conduction grids.

Operational constraints and empty-node guards:
- Requires `disk.enabled = true` and refuses accretion, telescoping, venting, atmosphere, and `thermodynamics.surface_radiation` (`ArgumentError`), because each moves the surface or imposes its own thermal flux.
- A free node lacking rock markers within $1.5$ cells of $R_p$ becomes a fixed node for that step (logging a warning on first occurrence); an empty free node deeper inside throws `ArgumentError`, and step counts record in `state.accumulators.fixed_surface_counts`.

Grid convergence and explicit-metric step limits (`test/test_fixed_surface_temperature.jl`):
- On steady grid-only spherical conduction with uniform heating, fitted effective radius error $|R_\mathrm{eff} - R_p|$ drops from $0.030\,\Delta x$ at $N_x = 33$ to $0.016\,\Delta x$ at $N_x = 65$ and $0.0086\,\Delta x$ at $N_x = 129$.
  Tests assert convergence order $\ge 1.8$ and $< 3.0$ (observed $1.87$ to $2.00$ for centre shifts of $0$, $0.13$, and $0.37$ cells) and error $< 0.05\,\Delta x$ at $N_x = 129$, compared with $0.39\,\Delta x$ at $N_x = 65$ (centre shift $0.37$) without cut-cell scaling.
- Cooling from $1000\;\text{K}$ over $\Delta t \in \{1, 100\}\,\Delta x^2/\kappa$ keeps all free nodes above $T_\mathrm{disk}$ with uncut metric faces (whereas putting cut-cell faces into $Q_\mathrm{metric}$ at $N_x = 65$, centre shift $0.13$, and $\Delta t = 1\,\Delta x^2/\kappa$ drops a node to $245.4\;\text{K}$ below a $250\;\text{K}$ disk).
- Because $Q_\mathrm{metric}$ is explicit, an extreme full-marker step of $100\,\Delta x^2/\kappa$ (where $\kappa$ is the smallest free-node thermal diffusivity) at $N_x = 17$ from $1000\;\text{K}$ can still undershoot a $290\;\text{K}$ disk, whereas $10\,\Delta x^2/\kappa$ stays above $290\;\text{K}$ and `time.DTmax` cuts large jumps in runs.
  Near-surface rock markers between the outermost free node and $R_p$ relax toward fixed-node centres, extracting heat from the rock as boundary heat.

**Known limit.** The convergence order above is measured on the grid solve alone; no test compares a full marker step against an analytic solution.
The thermal boundary follows the cut-cell face rather than the staircase of fixed nodes, and `:fixed` is intended for bodies of constant radius and centre whose surface stays at the disk temperature.

**Where this is checked.** `test/test_fixed_surface_temperature.jl` and [Porous Shell](../validation/porous_shell.md).

---

## Physical and Numerical Model Limits

### Geometry, Gravity, and Sticky-Air Approximations

Which geometric and boundary idealizations govern a 2-D `Erebus.jl` planetesimal simulation?
The short answer: `Erebus.jl` represents a 3-D spherical body on a 2-D equatorial slice with radial shell weights, radial enclosed-mass gravity, and an artificial sticky-air top layer whose viscosity sits between solid rock and liquid magma.

- **Two-dimensional equatorial-slice proxy.** `geometry.spherical_metric = true` and `geometry.spherical_flow = true` weight continuity, momentum, surface venting, melt compaction, upwind fluid heat, and global inventories by $w_\mathrm{3D} = 2r$, whereas Lagrangian marker areas $A_m$ remain 2-D and convective plumes retain 2-D annular planforms rather than 3-D spherical-harmonic cells ([Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
  Set `spherical_metric = false` and `gravity_mode = :poisson2d` for a planar 2-D cylinder/disk.
- **Self-gravity modes.** Default `:enclosed_mass` captures 3-D $1/r^2$ radial gravity of radially stratified cores and mantles while neglecting non-radial gravitational multipoles; `:poisson2d` captures lateral anomalies on a 2-D cylinder with $1/r$ exterior decay ([Governing Equations](governing_equations.md#Two-Dimensional-Poisson-Self-Gravity)).
- **Sticky-air viscosity window.** Sticky air has viscosity $10^{16}\;\text{Pa}\cdot\text{s}$ (`materials.etasolidm[3]`), three orders of magnitude softer than cold rock ($10^{19}\;\text{Pa}\cdot\text{s}$) and $10^4$ times higher than the melt floor `solver.etamin` ($10^{12}\;\text{Pa}\cdot\text{s}$).
  Solid rock deforms beneath a soft top boundary.
  Low-viscosity silicate melt instead sees a stiff lid unless free-surface relief stays small.

**Where this is checked.** [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md) quantifies 2-D slice versus 3-D spherical differences.

### Linear Solver, Multiphase Transport, and Figure Provenance Limits

What operational boundaries apply to linear solvers, melt migration, single-phase pore water, and benchmark figures?
The short answer: multi-threaded 64-bit PARDISO scales direct spherical solves to $1025\times 1025$ nodes while experimental Krylov solvers require `spherical_flow = false`, silicate melt migrates by operator-split drift-flux rather than a third momentum field, and unvented pore compaction tracks one aqueous phase.

- **Linear solver scaling.** Single-thread `UMFPACK` LU dominates wall time above $\approx 257\times 257$ nodes; loading `MKL_jll` with `solver.direct_solver = :mkl_pardiso` and `solver.darcy_elimination = true` scales spherical-flow runs (2-D equatorial slice with spherical shell weights) up to $1025\times 1025$ nodes on `x86_64` Linux ([High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md)).
  Experimental `:iterative` and `:matrix_free` solvers require `solver.experimental = true` and `geometry.spherical_flow = false`; GPU and MPI execution paths are not active in `simulation_loop`.
- **Operator-split melt drift.** Silicate melt and liquid metal migrate via explicit CFL-subcycled drift-flux steps (`src/numerics/segregation.jl`) rather than carrying separate velocity unknowns in the monolithic Stokes-Darcy matrix.
- **Single aqueous pore-fluid phase.** `Erebus.jl` tracks one pore-fluid phase; if deep porous rock compacts when surface venting is disabled, lost pore volume drains from markers without lateral fluid expulsion (`test/test_conservation_closure.jl`).
- **Documentation figure provenance.** Each validation and reference plot records its generation class explicitly ([Benchmarks](../reference/benchmarks/index.md)).

**Where this is checked.** `test/test_conservation_closure.jl`, `test/test_magma_transport.jl`, and `test/test_tooling.jl`.
