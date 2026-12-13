# Telescoping Domain Dynamics

Accreting a planetesimal seed ($R = 20\;\text{km}$, $M \approx 1.0\times 10^{17}\;\text{kg}$) to a lunar-mass embryo ($R \approx 1737\;\text{km}$, $M \approx 7.35\times 10^{22}\;\text{kg}$) spans nearly two orders of magnitude in radius and nearly six in mass.
A fixed grid sized for the final embryo leaves the initial seed unresolved.
Conversely, a static grid with $1\;\text{km}$ cells over a $5000\;\text{km}$ box needs more than $10^7$ cells, while a small fixed box lets the growing crust hit the outer boundary and corrupt free-surface stresses.
When `telescoping.active = true` (default `false`), `src/telescoping.jl` and `src/simulation/steps/telescope_domain.jl` double the box width and grid interval count together at constant cell spacing $\Delta x$.

Accretion shell mechanics appear in [Planetesimal Accretion Mechanics](accretion_mechanics.md), and configuration parameters appear in [Configuration Schema](../reference/config_schema.md#telescoping).

---

## Dynamic Domain Doubling at Constant Grid Spacing

How does the domain expand over multiple doublings without introducing interpolation diffusion or changing cell resolution?
The functions `should_telescope_domain` and `telescope_domain!` double the box whenever the check radius $R_\mathrm{check}$ exceeds fraction $f_\mathrm{thresh}$ (`telescoping.r_threshold_fraction = 0.70`) of box half-width $x_\mathrm{size}/2$.
Here $R_\mathrm{check}$ is the larger of current planetesimal radius $R$ and the trial-step projected radius, capped at `max_telescope_levels = 10` expansions.
The check runs before `StepSnapshot` during active accretion and again after marker advection at [Stage 9](model_overview.md#Stages-7-to-10:-Marker-Updates,-Venting,-Advection,-and-Output):

$$R_\mathrm{check} > f_\mathrm{thresh}\frac{x_\mathrm{size}}{2} \implies x_\mathrm{size}^\mathrm{new} = 2 x_\mathrm{size}, \qquad N_x^\mathrm{new} = 2(N_x - 1) + 1$$

Identical doubling applies to $y_\mathrm{size}$ and $N_y$ while preserving the marker seeding sub-lattice `(Nxmc, Nymc)` in `compute_telescoped_coordinates`.
Because interval count $N_x - 1$ and physical box length double together, spatial resolution remains exact:

$$\Delta x^\mathrm{new} = \frac{x_\mathrm{size}^\mathrm{new}}{N_x^\mathrm{new} - 1} = \frac{2 x_\mathrm{size}}{2(N_x - 1)} = \Delta x$$

Boundary-layer thickness, the Courant-Friedrichs-Lewy (CFL) time-step limit, and staggered-grid truncation order stay unchanged at every level.

**Where this is checked.** `test/test_telescoping.jl`, [Telescoping Domain](../reference/benchmarks/telescoping_domain.md), and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

---

## Odd-Parity Grid Centering and Marker Radial Invariance

### Discrete Node Parity and Staggered Array Remapping

Aligning continuous marker shifts with staggered finite-difference nodes without half-cell interpolation requires odd basic-node counts $N_x = 2k + 1$ and $N_y = 2m + 1$ (`compute_telescoped_coordinates` and `telescope_marker_arrays!` throw `ArgumentError` if either is even).
Under odd parity, `remap_staggered_grid_array` copies every existing staggered field into the centered interior block of the doubled grid at integer index offset $j_\mathrm{off} = (N_x^\mathrm{new} - N_x)/2 = k$ and $i_\mathrm{off} = (N_y^\mathrm{new} - N_y)/2 = m$:

$$\Delta x_\mathrm{shift} = x_c^\mathrm{new} - x_c^\mathrm{old} = \frac{x_\mathrm{size}}{2} = k\,\Delta x = j_\mathrm{off}\,\Delta x, \qquad A^\mathrm{new}[i_\mathrm{off} + i,\,j_\mathrm{off} + j] = A^\mathrm{old}[i, j]$$

Outer buffer nodes initialize to sticky-air material properties (`materials.*m[3]`), minimum porosity `poroelasticity.phimin`, and active sticky-air temperature $T_\mathrm{air}$, after which `reset_workspaces_for_grid!` resizes solver workspaces.

**Where this is checked.** `test/test_telescoping.jl` and [Telescoping Domain](../reference/benchmarks/telescoping_domain.md).

### Pure Translation and Exact Radial Distance Preservation

Every preexisting Lagrangian marker ($1 \le m \le N_\mathrm{old}$) translates by $\mathbf{x}_m^\mathrm{new} = \mathbf{x}_m^\mathrm{old} + (\Delta x_\mathrm{shift}, \Delta y_\mathrm{shift})$ identically with the domain center $\mathbf{x}_c^\mathrm{new} = \mathbf{x}_c^\mathrm{old} + (\Delta x_\mathrm{shift}, \Delta y_\mathrm{shift})$:

$$r_m^\mathrm{new} = \|\mathbf{x}_m^\mathrm{new} - \mathbf{x}_c^\mathrm{new}\| = \|(\mathbf{x}_m^\mathrm{old} + \Delta\mathbf{x}_\mathrm{shift}) - (\mathbf{x}_c^\mathrm{old} + \Delta\mathbf{x}_\mathrm{shift})\| = r_m^\mathrm{old}$$

Radial temperature profiles, melt contours, and out-of-plane spherical weights $w_{\mathrm{3D},m} = 2r_m$ stay unchanged, with marker radii verified to `rtol = 1e-12` in `test/test_telescoping.jl`.

**Where this is checked.** `test/test_telescoping.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Progressive-icy-planetesimal-accretion,-telescoping-parity,-and-cold-lid).

---

## Sticky-Air Buffer Replenishment and Operator Updates

### Traction-Free Sticky-Air Buffer Seeding

In the Marker-in-Cell method, a layer of sticky air (`tm = 3`) surrounds the rock markers (`tm` $\in \{1, 2\}$).
Sticky air has lower viscosity than solid rock (`materials.etasolidm[3] = 1.0e16 Pa s` versus `1.0e19 Pa s`) and low density (`materials.rhosolidm[3] = 1.0 kg/m^3`).
This weak buffer relaxes shear and normal tractions at the planetary surface without body-fitted remeshing ([Crameri et al., 2012](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Gerya, 2019](../reference/bibliography.md#Primary-References)).

Doubling box dimensions quadruples total area ($A_\mathrm{new} = 4 A_\mathrm{old}$), creating an unpopulated outer frame of area $3 A_\mathrm{old}$.
The function `telescope_marker_arrays!` seeds each new outer cell with `telescoping.buffer_markers_per_cell` markers (default `16`, or the active `sub_lattice`) initialized to `tm = 3`, $T = T_\mathrm{air}$, zero radiogenic heating, zero metal, zero volatiles, and ambient $\Delta\mathrm{IW}$ (`push_redox_marker!`).

**Where this is checked.** `test/test_telescoping.jl` and [Telescoping Domain](../reference/benchmarks/telescoping_domain.md).

### Self-Gravity Modes and Exact Conservation Identities

Under default `geometry.gravity_mode = :enclosed_mass`, radial gravity $g(r) = G M_\mathrm{3D}(<r)/r^2$ integrates directly over radial marker shells, requiring zero sparse matrix refactorization when the grid doubles.
When `geometry.gravity_mode = :poisson2d` is selected ([Gerya, 2019](../reference/bibliography.md#Primary-References)), self-gravitational potential satisfies $\nabla^2\Phi = \tfrac{8}{3}\pi G\rho_\mathrm{total}$ with $\Phi_{\partial\Omega} = 0$ outside the inscribed circle, reassembling the 5-point Laplacian once per doubling event.

Preexisting rock and metal markers ($1 \le m \le N_\mathrm{old}$, `tm` $\in \{1, 2\}$) are never deleted or rescaled.
All newly appended buffer markers have `tm = 3` and zero rock, volatile, and metal inventories.
Domain doubling therefore conserves 3-D solid rock mass, rock thermal energy, H-C-N-S volatiles, redox electron budgets, and metallic iron volume (verified to `rtol = 1e-14` in `test/test_telescoping.jl`):

$$M_\mathrm{solid}^\mathrm{new} = \sum_{m=1}^{N_\mathrm{old}} m_m\,\delta_{\mathrm{tm}_m \in \{1,2\}} + \sum_{m=N_\mathrm{old}+1}^{N_\mathrm{new}} m_m\,\underbrace{\delta_{\mathrm{tm}_m \in \{1,2\}}}_{=\,0} = M_\mathrm{solid}^\mathrm{old}$$

**Known limit.** Although $(8/3)\pi G$ is exact at the surface of a uniform sphere, the 2-D cylindrical Green's function in `:poisson2d` overpredicts core-excess surface gravity in differentiated bodies by a factor of about $R/r_c$, which default `:enclosed_mass` avoids.

**Where this is checked.** `test/test_telescoping.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).
