# Model Overview

`Erebus.jl` computes how a young porous planetesimal heats up, reacts with pore water, melts, and may form a metallic core during the first tens of millions of years of Solar System history.
This page answers three questions that govern every simulation output: which four physical epochs a body can pass through, in what order the operator-split time step (solving coupled processes in a fixed sequence) updates the state, and how a 2-D slice represents a 3-D sphere.
Full partial differential equations appear in [Governing Equations](governing_equations.md), discrete grid stencils in [Discretization & Numerics](discretization_numerics.md), and symbol-to-code mappings in [Symbols & Abbreviations](../reference/symbols.md).

---

## The Physical Scenario

Cold pebble aggregates evolve into hydrated chondrite parent bodies, dry achondrites, or differentiated core-mantle planetesimals depending on radiogenic heating and heat loss.
Radiogenic heating from short-lived $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ competes against conductive cooling, porous compaction, phase-change enthalpy plateaus, hydrothermal fluid flow, and magma-ocean convection.

Planetesimals that formed within 2 to 3 Myr after Calcium-Aluminium-rich Inclusions (CAIs) incorporated short-lived $^{26}\mathrm{Al}$ (half-life $t_{1/2} \approx 0.717\;\text{Myr}$) and $^{60}\mathrm{Fe}$ ($t_{1/2} \approx 2.62\;\text{Myr}$) ([Tang and Dauphas, 2012](../reference/bibliography.md#Radionuclides-and-Early-Solar-System-Geochronology); [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).
Figure 1 displays the four physical epochs resolved by `Erebus.jl`.

```@raw html
<div class="validation-fig-light">
```
![Four-epoch physical timeline of a planetesimal showing pebble accretion and compaction, ice melting and hydrothermal flow, magma-ocean core formation, and secular cooling.](../assets/erebus_planetesimal_stages_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Four-epoch physical timeline of a planetesimal showing pebble accretion and compaction, ice melting and hydrothermal flow, magma-ocean core formation, and secular cooling.](../assets/erebus_planetesimal_stages_dark.svg)
```@raw html
</div>
```

*Figure 1: Four-epoch physical timeline of a planetesimal in `Erebus.jl`.*
*Circular cross-sections progress in time from Epoch I (left) to Epoch IV (right), with schematic shell widths.*
*Epoch IV illustrates representative cooled end-state shells for chondrite, achondrite, and iron meteorite parent bodies depending on peak heating.*
*Configuration flags switch individual modules on or off.*

### The Four Evolutionary Epochs

1. **Epoch I (Pebble Accretion & Compaction)**:
   Pebble and planetesimal accretion at rate $\dot{M}_\mathrm{acc}$ in $\text{kg/s}$ grows the outer radius $R(t)$ inside disk gas at temperature $T_\mathrm{amb}(t)$ in $\text{K}$ (water-ice condensation threshold $160\;\text{K}$, default initial interior temperature $170\;\text{K}$).
   Poroelastic compaction in hydrous bodies or dry cold pressing and hot Arrhenius sintering (`porosity.model = :henke2012`, dry rock) reduces porosity $\phi(r)$, while the box side $L_\mathrm{box}$ doubles at constant cell size $\Delta x$ as $R(t)$ expands.
2. **Epoch II (Ice Melting & Hydrothermal Flow)**:
   Radiogenic decay melts pore ice over $273\;\text{K}$ (`[tmfluidphase, tmfluidphase + dT_ice]`, latent heat $L_\mathrm{f} = 333.55\;\text{kJ/kg}$; see [Pore-Ice Fusion and Mineral Reaction Enthalpy](governing_equations.md#Pore-Ice-Fusion-and-Mineral-Reaction-Enthalpy)).
   Buoyant Darcy flow (pressure-driven filtration through interconnected pores) moves water at volume flux $\mathbf{q}_\mathrm{D}$ in $\text{m/s}$ and vents fluid at the surface at rate $S_\mathrm{vent}$ in $\text{s}^{-1}$, while optional tensile hydrofracturing when Terzaghi effective pressure reaches $P_\mathrm{eff} = P_\mathrm{t} - P_\mathrm{f} \le -\sigma_\mathrm{t}$ enhances permeability and controls `:hydrofracture_gated` venting.
   Liquid water hydrates olivine into serpentine ($\mathrm{W_{sil}}$), which dehydrates back to dry silicate ($\mathrm{D_{sil}} + \mathrm{H_2O}$) at $T_\mathrm{dehyd}(P_\mathrm{f})$ ([Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
3. **Epoch III (Magma Ocean & Core Formation)**:
   Between the Fe-Ni-S eutectic ($1213\;\text{K}$; [Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)) and the silicate solidus ($\approx 1400\;\text{K}$), molten metal can percolate through porous solid silicate, and once silicate melt disaggregates it settles as droplets at flux $\mathbf{J}_\mathrm{Fe}$ in $\text{m/s}$ ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)) while exchanging H, C, N, and S via partition coefficients $D_i^{\mathrm{met/sil}}$.
   Above the melt-fraction threshold $F_\mathrm{m} > \phi_\mathrm{crit}$ (`melting.phi_crit`, default `0.40`), solid grains disaggregate into a magma ocean cooled by soft-turbulence conductivity $k_\mathrm{eff}$ in $\text{W/(m}\cdot\text{K)}$ (blended from `F_turb_start = 0.30` to `F_turb_end = 0.50`).
   Outgassed volatiles build a 1-D radiative atmosphere $T(\tau_\mathrm{IR})$ ([Guillot, 2010](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)) with surface flux $F_\mathrm{rad}$ in $\text{W/m}^2$ and escape.
4. **Epoch IV (Secular Cooling & Relict Shells)**:
   Conductive cooling after radionuclide decay preserves a porous or altered chondritic outer lid above hydrated or dry silicate shells and, in differentiated bodies, a solid core of radius $R_\mathrm{core}$.
   The interior records oxygen fugacity $\Delta\mathrm{IW}$ (log10 offset from the Iron-Wüstite buffer) and normative troilite, schreibersite, and cohenite.

---

## Global Architecture & Execution Flow

On a fixed grid alone, advection smears sharp boundaries between materials by numerical diffusion.
Lagrangian Marker-in-Cell particles (`MarkerArrays`, moving with the material) carry composition, porosity, temperature, and volatile budgets without numerical diffusion, while a fixed Eulerian staggered grid (`GridArrays`, storing pressures at cell centres and velocities on cell faces) solves the momentum, Darcy pressure, gravity, and heat equations ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

```@raw html
<div class="validation-fig-light arch-fig-narrow">
```
![Ten-stage operator-split execution pipeline of Erebus.jl inside simulation_loop showing pre-step snapshot preparation, the coupled Stages 4 to 6 outer iteration, snapshot rollback on reduced time step, and loop exit.](../assets/erebus_execution_pipeline_light.svg)
```@raw html
</div>
<div class="validation-fig-dark arch-fig-narrow">
```
![Ten-stage operator-split execution pipeline of Erebus.jl inside simulation_loop showing pre-step snapshot preparation, the coupled Stages 4 to 6 outer iteration, snapshot rollback on reduced time step, and loop exit.](../assets/erebus_execution_pipeline_dark.svg)
```@raw html
</div>
```

*Figure 2: Execution pipeline of `simulation_loop` (`src/simulation/loop.jl`).*
*Boxes inside the outer frame execute once per time step, while Stages 4 to 6 repeat inside the outer iteration until temperature $T$ and pore pressure $P_\mathrm{f}$ converge.*
*Governing equations appear in [Governing Equations](governing_equations.md), and variable mappings appear in [Symbols & Abbreviations](../reference/symbols.md).*

---

### Numerical Execution Pipeline

Before Stage 1 of each time step, `_prepare_trial_step_and_snapshot!` selects the trial $\Delta t$, pre-expands the telescoping domain for projected accretion when accretion and telescoping are both active, and records a reversible `StepSnapshot`.

#### Stages 1 to 6: Step Preparation and Coupled Outer Solve

1. **Ambient & Accretion (`prepare_step_ambient!`, `accrete!`)**:
   Updates disk gas temperature $T_\mathrm{amb}(t)$ and ambient pressure.
   Deposits accreted pebble or impactor shells onto outer sticky-air markers (the low-viscosity buffer layer surrounding the free planetary surface) and advances radius $R(t)$ (see [Planetesimal Accretion Mechanics](accretion_mechanics.md)).
2. **Radiogenic Heating & Pyrolysis (`radiogenic_heating!`, `update_pyrolysis!`)**:
   Computes step-averaged $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ decay power over $[t, t + \Delta t]$.
   Snapshots step-start marker porosity and iron fractions, then evaluates refractory organic pyrolysis.
3. **Marker-to-Grid, Melt & Gravity (`interpolate_markers_to_grid!`, `solve_gravity!`, `apply_surface_radiation!`)**:
   Projects marker properties onto staggered grid nodes and evaluates silicate melt fractions $F_\mathrm{m}$.
   Solves self-gravity $\mathbf{g}$ (`:enclosed_mass` by default) and sets radiative surface boundary conditions.
4. **Hydration & Dehydration (`perform_thermochemical_reaction!`, outer iteration)**:
   Advances reversible serpentine hydration and dehydration ($\mathrm{W_{sil}} \rightleftharpoons \mathrm{D_{sil}} + \mathrm{H_2O}$, default `:univariant` mode) over relaxation time $\Delta t_\mathrm{r}$.
   Updates mineral water, fluid source rate $\Gamma_\mathrm{r}$, and reaction enthalpy.
5. **Hydro-Mechanical Stokes-Darcy (`solve_stokes_darcy!`, outer iteration)**:
   Solves coupled visco-elasto-plastic solid flow and Darcy pore-fluid flow via `solver.direct_solver` (`:umfpack` by default, or `:mkl_pardiso` and `:auto` when `MKL_jll` is loaded) or experimental Krylov solvers `:iterative` and `:matrix_free` (`solver.experimental = true`, `geometry.spherical_flow = false`).
   When `solver.stokes_skip_active` is enabled (default `false`), quiescent steps can reuse the velocity solution after 10 skip conditions (see [Nonlinear Iterations & Timesteps](nonlinear_iterations.md#Quiescent-Stokes-Darcy-Solve-Skipping)).
6. **Thermal Energy & Segregation (`solve_thermal_energy!`, `apply_metal_segregation!`, `apply_silicate_melt_segregation!`, outer iteration)**:
   Solves implicit heat conduction, Darcy heat advection, enthalpy-conserving $273\;\text{K}$ pore-ice fusion $Q_\mathrm{ice}$, silicate apparent heat capacity, and subgrid $k_\mathrm{eff}$.
   Transports molten metal and silicate melt via conservative drift-flux segregation with dissipation heating $Q_\mathrm{seg}$.

#### Stages 7 to 10: Marker Updates, Venting, Advection, and Output

Once the outer iteration converges, `reconcile_accretion_timestep!` aligns accreted mass inventories with the accepted $\Delta t$, and Stages 7 through 10 finish the step:

7. **Marker Stress & Subgrid Diffusion (`diffuse_and_update_markers!`)**:
   Interpolates grid stress increments onto markers.
   Applies optional Maxwell subgrid stress relaxation (`solver.dsubgrids`, default `0`) and cold-floor-guarded subgrid rock temperature diffusion (`solver.dsubgridt`, default `1`; see [Discretization & Numerics](discretization_numerics.md#Subgrid-Thermal-and-Viscoelastic-Stress-Relaxation)).
8. **Surface Venting & Atmosphere (`vent_and_degas!`, `evolve_atmosphere!`)**:
   Drains vented pore fluid at rate $S_\mathrm{vent}$ (evaluated at the surface in Stage 5) and updates marker temperatures and compaction porosity (`advance_marker_thermo_porosity_venting!`; see [Volatile Solubility & Cold Venting](degassing_and_venting.md)).
   Equilibrates H-C-N-S-O melt degassing with the 1-D radiative atmosphere and removes hydrodynamic and Jeans escape losses (see [Atmospheres, Degassing & Escape](atmospheric_coupling_and_escape.md)).
9. **Marker Advection & Telescoping (`advect_markers!`, `replenish!`, `telescope_domain!`)**:
   Integrates marker paths with a 4th-order Runge-Kutta (RK4) scheme, updates nodal pressures, and refills depleted cells.
   Doubles the box side at constant cell size $\Delta x$ (doubling the grid interval count) when planetesimal radius $R(t)$ exceeds $R_\mathrm{tel}$ (`0.70` of box half-width; see [Telescoping Domain Dynamics](telescoping_domain.md)).
10. **Time Advance & Output (`simulation_loop`, `advance_step_diagnostics!`)**:
    Advances physical time $t \leftarrow t + \Delta t$ (`state.timesum += state.dt`), then logs `telemetry.csv` and writes JLD2 checkpoints.
    Exits the loop when $t > t_\mathrm{end}$ (`time.endtime`) or $\mathrm{step} = n_\mathrm{steps}$ (`time.n_steps`).

---

### Outer Iteration and Timestep Control

Stiff phase transitions, plastic yielding, and accretion stay synchronized through a coupled outer loop over Stages 4 to 6 and snapshot rollback to Stage 1.
The outer loop repeats up to $n_\mathrm{iter}$ passes (`solver.max_thermochemical_iterations`, default `50`) and restores `StepSnapshot` whenever convergence fails or $\Delta t$ shrinks during active accretion.

The outer iteration stops when all 4 conditions hold simultaneously:

1. The maximum pore-fluid pressure residual falls below `reaction.pferrmax`.
2. Either more than 2 outer iterations have run or the reaction solid volume-source rate vanishes (`DMP == 0`).
3. Whenever a reaction runs (`DMP != 0`), pore ice melts or freezes, or a node crosses the hydration threshold, at least 2 outer iterations have completed and the combined thermal-enthalpy residual lies below `reaction.tkerrmax` ($10^{-3}\;\text{K}$).
4. The maximum nodal temperature change does not exceed $\Delta T_\mathrm{max}$ (`time.DTmax`).

When convergence fails or $\Delta t$ shrinks inside the step, the loop retries:

- If plastic Stokes-Darcy iterations exceed `solver.max_plastic_iterations`, or outer iterations exceed `solver.max_thermochemical_iterations`, `restore_step_state!` restores `StepSnapshot`.
  It sets $\Delta t \leftarrow \min(\Delta t / 2, \Delta t_\mathrm{next})$ and restarts from Stage 1.
- Exceeding `solver.max_dt_reductions` throws `PlasticConvergenceError` or `ThermochemicalConvergenceError`.
- When active accretion deposits mass (`dM_trial_step > 0`) and velocity, displacement, or $\Delta T_\mathrm{max}$ limits cut $\Delta t$ inside the step, the loop restores `StepSnapshot` and reruns from Stage 1 at the reduced `state.dt` (up to 3 resynchronization passes) before `reconcile_accretion_timestep!`.

!!! details "Log-odds reaction scaling after a time-step change"
    From outer iteration 2 onward, whenever the active time step $\Delta t$ differs from the preceding reaction pass $\Delta t_\mathrm{prev}$ (for example after a velocity, displacement, or $\Delta T_\mathrm{max}$ cut), `perform_thermochemical_reaction!` scales the previous log-odds progress $\ln(X_\mathrm{D}/X_\mathrm{W})$ relative to the step-start state by $\min(\Delta t, t_c) / \min(\Delta t_\mathrm{prev}, t_c)$ before under-relaxation.
    Here $t_c \le \Delta t_\mathrm{r}$ is the earlier of the reaction relaxation time $\Delta t_\mathrm{r}$ and the pore-water ceiling clamp time.
    An iterate still at the step-start value, an inactive reaction pathway, and an iteration with $\Delta t = \Delta t_\mathrm{prev}$ skip this scaling so composition and reaction latent heat stay exact.
    The reaction of the final outer iteration uses the $\Delta t$ active before that iteration's Stokes-Darcy solve.

---

## Model Capabilities and Scope

Key physical and operational capabilities in `Erebus.jl` (tested in the [Validation Overview](../validation/index.md)) include:

- Solves 2-D staggered-grid Stokes-Darcy flow with 3-D spherical slice weights for planetesimals in sticky air.
- Solves viscous and plastic rock matrix flow coupled to Darcy fluid flow with Biot poroelastic compressibility and Drucker-Prager failure.
- Solves heat conduction, fluid flow, radiogenic heat ($^{26}\mathrm{Al}$, $^{60}\mathrm{Fe}$), pore-ice, reaction, and silicate melt latent heats, shear dissipation, and soft-turbulence convective heat transport.
- Tracks rock hydration and dehydration, surface vents, and dynamic hydrofracture permeability when pore fluid pressure exceeds tensile rock strength.
- Models rock melting, melt ascent, and liquid metal settling to a central core via porous Darcy percolation and hindered Stokes settling.
- Conserves elemental budgets (H, C, N, S, O) with ice mixtures, refractory organics, melt solubility, equilibrium gas speciation, primary-source metal-silicate partitioning, and Iron-Wüstite plus graphite redox buffers.
- Couples a 1D Guillot radiative profile with gas chemistry, photo-evaporative loss, and Jeans kinetic escape.
- Models body growth from pebble and embryo impacts, with domain doubling at constant cell size as radius grows.
- Computes self-gravity from a 3-D spherical enclosed-mass profile or a 2-D cross-sectional Poisson solve.
- Reads TOML files, writes restart files, streams run metrics, and executes Latin Hypercube or random parameter sweeps.
- Supports exact bitwise checks for resumed runs on all markers, grid fields, atmosphere, and random seed states.

---

## Geometry Convention

The three subsections below define how `Erebus.jl` maps a 2-D equatorial slice onto 3-D spherical volume integrals, flow divergences, and self-gravity.

### Two-Dimensional Form and Three-Dimensional Mapping

How can a 2-D planar grid represent the volume and mass of a 3-D spherical planetesimal?
`Erebus.jl` treats the computational domain as an equatorial slice through $(x_\mathrm{center}, y_\mathrm{center})$ and assigns each marker $m$ at radial distance $r_m$ the out-of-plane spherical weight $w_\mathrm{3D} = 2r_m$ in $\text{m}$.

With $r_m = \sqrt{(x_m - x_\mathrm{center})^2 + (y_m - y_\mathrm{center})^2}$ and marker area $A_m = \Delta x_m \Delta y_m$ in $\text{m}^2$, integrating $w_\mathrm{3D}$ over a disk of radius $R$ recovers the exact 3-D sphere volume:

$$V_\mathrm{3D} = \int_\mathrm{disk} w_\mathrm{3D} \, \mathrm{d}A = \int_0^{2\pi} \mathrm{d}\theta \int_0^R (2r) \, r \, \mathrm{d}r = 4\pi \int_0^R r^2 \, \mathrm{d}r = \frac{4}{3}\pi R^3$$

A 3-D mass or volatile increment $\Delta M$ in $\text{kg}$ maps from planar markers of density $\rho_m$ in $\text{kg/m}^3$ and composition change $\Delta C_m$ as $\Delta M = \sum_m \rho_m A_m w_\mathrm{3D} \Delta C_m$.
This weight satisfies three geometric limits: $w_\mathrm{3D} \to 2R$ at the surface ($r \to R$), a 3-D-to-2-D shell ratio of $\frac{4}{3}(R^3 - r_\mathrm{inner}^3)/(R^2 - r_\mathrm{inner}^2)$ across $r \in [r_\mathrm{inner}, R]$ ($\approx 1.902 R$ for $r_\mathrm{inner} = 0.9R$), and a disk-averaged thickness of $\frac{4}{3}R$.

### Dynamic Flow and Conservation

Spherical shells expand in surface area with radius, so 2-D Cartesian stencils undercount radial divergence unless geometrically weighted.
When `geometry.spherical_metric = true` (default), heat conduction includes the radial spherical metric term and `geometry.spherical_flow` defaults to `true`, adding out-of-plane hoop stress and face multipliers $m_F = w_F / w_P$ on flow divergences.

Here $w_F$ in $\text{m}$ is $w_\mathrm{3D} = 2r$ at the cell face and $w_P$ in $\text{m}$ is the cell-centre weight ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models); [Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models); see [Spherical Momentum and the Out-of-Plane Stress](discretization_numerics.md#Spherical-Momentum-and-the-Out-of-Plane-Stress)).
The multiplier $m_F$ weights solid and fluid continuity rows, surface venting fluxes, silicate-melt compaction divergence, and upwind pore-fluid heat advection.
Three geometric limits apply:

- Enabling `geometry.spherical_flow = true` requires `geometry.spherical_metric = true`, `solver.hydromech_solver = :direct`, and `mpi.enable = false`, or configuration validation throws `ArgumentError`.
- With `geometry.spherical_flow = false`, continuity rows use the unweighted 2-D Cartesian divergence, so a flow with zero 2-D divergence does not keep $\sum_m \rho_m A_m w_\mathrm{3D}$ constant.
- Marker area $A_m$ stays constant during Lagrangian advection, so radial marker motion changes $A_m w_\mathrm{3D}$ even when `geometry.spherical_flow = true`.

### Gravitational Source Term

By default, radial self-gravity at radius $r$ comes from the 3-D spherical mass enclosed inside that radius.
With `geometry.gravity_mode = :enclosed_mass` (default), `solve_gravity!` integrates the enclosed spherical shell mass $M(r)$ in $\text{kg}$ and evaluates $g(r) = G M(r) / r^2$ in $\text{m/s}^2$, where $G$ is the Newtonian gravitational constant.

When `geometry.gravity_mode = :poisson2d` is selected instead, the 2-D Poisson solver integrates the cross-sectional density field with source factor $(8/3)\pi G \rho$, which matches the surface gravity of a uniform-density sphere of radius $R$ whereas `:enclosed_mass` remains exact for radially stratified interiors (such as a differentiated core) and exterior shells.

**Where this is checked.** The 3-D spherical operators, differentiated self-gravity, and coupled planetesimal regimes are verified in [Spherical Heat Conduction](../validation/thermal_conduction.md), [Spherical Darcy Flow](../validation/spherical_darcy_flow.md), [Spherical Momentum](../validation/spherical_momentum.md), [Core Formation](../validation/core_formation.md), and [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).
