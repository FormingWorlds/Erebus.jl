# Telescoping Domain Dynamics

Growing a 20 km planetesimal seed to a 1700 km lunar-mass embryo spans nearly two orders of magnitude in radius and nearly six in mass.
A fixed grid sized for the final embryo leaves the initial seed unresolved, whereas a fine 1 km static mesh over a 5000 km box would require tens of millions of cells.
Conversely, keeping a small fixed box lets the expanding crust approach the outer walls and distort free-surface stresses.
Domain telescoping resolves this scale gap by doubling both the physical box width and the number of grid intervals together whenever the growing body approaches the box edge, keeping cell spacing $\Delta x$ strictly constant.

Accretion shell physics appear in [Planetesimal Accretion Mechanics](accretion_mechanics.md), and configuration options appear in [Configuration Schema](../reference/config_schema.md#telescoping).

---

## Dynamic Box Doubling at Constant Cell Resolution

How can the computational box expand over multiple doublings without smearing sharp thermal fronts by interpolation or degrading spatial resolution?
Whenever the planetesimal radius exceeds a fixed fraction of the box half-width (70 % by default), the domain doubles both its physical dimensions and its grid interval count in unison:

$$\Delta x^\mathrm{new} = \frac{2\,x_\mathrm{size}}{2\,(N_x - 1)} = \Delta x$$

Here $x_\mathrm{size}$ is the box width in m and $N_x - 1$ is the number of grid cells along $x$ (with identical doubling along $y$).
Because cell spacing never changes, thermal boundary-layer resolution, Courant-Friedrichs-Lewy (CFL) time-step stability, and finite-difference accuracy remain identical before and after every doubling.

!!! details "Trigger checks, level cap, and pipeline hook stages"
    In `src/telescoping.jl` and `src/simulation/steps/telescope_domain.jl` (`telescoping.active = false` by default), `should_telescope_domain` and `telescope_domain!` trigger when $R_\mathrm{check} > f_\mathrm{thresh}(x_\mathrm{size}/2)$ (`telescoping.r_threshold_fraction = 0.70`, capped at `max_telescope_levels = 10`, where $R_\mathrm{check}$ is the larger of current radius $R$ and the projected trial-step radius), updating $x_\mathrm{size}^\mathrm{new} = 2 x_\mathrm{size}$ and $N_x^\mathrm{new} = 2(N_x - 1) + 1$ while preserving the marker sub-lattice `(Nxmc, Nymc)` in `compute_telescoped_coordinates`.
    The check runs before `StepSnapshot` during active accretion and again after marker advection at [Stage 9](model_overview.md#Stages-7-to-10:-Marker-Updates,-Venting,-Advection,-and-Output).

**Where this is checked.** `test/test_telescoping.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).

---

## Odd-Parity Grid Centering and Exact Radial Preservation

### Integer Node Alignment Without Interpolation Diffusion

Aligning existing staggered grid fields onto a doubled mesh without half-cell interpolation requires an odd number of basic grid nodes along each axis ($N_x = 2k + 1$ and $N_y = 2m + 1$).
With odd node parity, the old grid maps to an exact integer index offset inside the center of the doubled grid.
Every existing temperature, pressure, velocity, and stress value copies directly into its new centered node with zero numerical diffusion, while the newly added outer ring of nodes initializes to ambient sticky-air properties.

### Pure Coordinate Shift of Existing Markers

Every preexisting rock and sticky-air marker shifts outward by the exact same half-box translation vector as the planetary center:

$$r_m^\mathrm{new} = \left\|\mathbf{x}_m^\mathrm{new} - \mathbf{x}_c^\mathrm{new}\right\| = r_m^\mathrm{old}$$

Because relative radial distance $r_m$ from the body center is preserved to machine precision, radial temperature profiles, melt fronts, and 3-D spherical shell weights experience zero geometric distortion during a doubling event.

!!! details "Parity guards, index offsets, and workspace resizing"
    `compute_telescoped_coordinates` and `telescope_marker_arrays!` throw `ArgumentError` if $N_x$ or $N_y$ is even.
    For $N_x = 2k + 1$ and $N_y = 2m + 1$, `remap_staggered_grid_array` copies $A^\mathrm{new}[m + i,\,k + j] = A^\mathrm{old}[i, j]$ with shift $\Delta x_\mathrm{shift} = x_\mathrm{size}/2 = k\,\Delta x$, fills outer nodes with sticky-air material properties (`materials.*m[3]`), `poroelasticity.phimin`, and $T_\mathrm{air}$, calls `reset_workspaces_for_grid!`, and preserves marker radii to `rtol = 1e-12` in `test/test_telescoping.jl`.

**Where this is checked.** `test/test_telescoping.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Progressive-icy-planetesimal-accretion,-telescoping-parity,-and-cold-lid).

---

## Sticky-Air Replenishment, Self-Gravity, and Conservation

### Seeding the New Sticky-Air Frame

In the Marker-in-Cell method, a low-density, low-viscosity "sticky-air" buffer surrounds the solid rock body so the planetary surface can deform freely without remeshing ([Crameri et al., 2012](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Gerya, 2019](../reference/bibliography.md#Primary-References)).
Doubling the box width quadruples its 2-D area, leaving a new empty outer frame three times the area of the old box.
Each new outer cell is immediately seeded with fresh sticky-air markers (16 markers per cell by default) at the ambient air temperature and zero rock, metal, or volatile content.

### Gravity Modes and Exact Mass-Energy Conservation

Under the default enclosed-mass radial gravity mode, gravitational acceleration integrates directly over concentric 3-D marker shells and needs no matrix rebuild when the box doubles.
Under the optional 2-D Poisson potential mode, the 5-point Laplacian reassembles once on the enlarged grid ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

Preexisting rock and metal markers are never deleted or rescaled, and newly seeded sticky-air markers hold zero rock, metal, or volatile mass.
Domain doubling therefore conserves total 3-D solid rock mass, rock thermal energy, H-C-N-S volatile inventories, redox electron budgets, and metallic core volume to floating-point machine precision.

!!! details "Sticky-air material defaults, Poisson Laplacian, and conservation tolerances"
    Sticky air (`tm = 3`) defaults to `materials.etasolidm[3] = 1.0e16 Pa s` (versus `1.0e19 Pa s` for solid rock) and `materials.rhosolidm[3] = 1.0 kg/m^3`.
    `telescope_marker_arrays!` seeds `telescoping.buffer_markers_per_cell = 16` markers per outer cell (or active `sub_lattice`) at `tm = 3`, $T = T_\mathrm{air}$, zero radiogenic heat, metal, and volatiles, and ambient $\Delta\mathrm{IW}$ (`push_redox_marker!`).
    Default `geometry.gravity_mode = :enclosed_mass` evaluates $g(r) = G M_\mathrm{3D}(<r)/r^2$, whereas `:poisson2d` solves $\nabla^2\Phi = \tfrac{8}{3}\pi G\rho_\mathrm{total}$ ($\Phi_{\partial\Omega} = 0$ outside the inscribed circle).
    The test in `test/test_telescoping.jl` checks the solid marker count and unweighted sums over those markers.
    It compares volumetric heat capacity times temperature, bulk iron fraction and water fraction at `rtol = 1e-14`.
    A separate test in `test/test_validation_accretion_telescoping.jl` compares volume integrals across two domain doublings at `rtol = 1e-13`.
    It checks temperature, water and the inventories of iron, hydrogen, carbon, nitrogen and sulfur.
    The temperature integral omits heat capacity.
    These checks do not establish conservation of energy or redox state.

**Known limit.** Although $(8/3)\pi G$ is exact at the surface of a uniform sphere, the 2-D cylindrical Green's function in `:poisson2d` overpredicts core-excess surface gravity in differentiated bodies by a factor of roughly $R/r_c$, which default `:enclosed_mass` avoids.

**Where this is checked.** `test/test_telescoping.jl` and [Progressive Accretion & Domain Telescoping](../validation/accretion_telescoping.md#Zero-dimensional-accretion-laws,-pebble-transitions,-and-telescoping-invariants).
