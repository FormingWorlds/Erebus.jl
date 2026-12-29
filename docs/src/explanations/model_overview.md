# Model Overview

`Erebus.jl` computes how a young porous planetesimal heats up, reacts with pore water, melts, outgasses, and forms a metallic core during the first tens of millions of years of Solar System history.
This page introduces three core aspects of the model:
- The four evolutionary epochs a forming planetesimal can pass through.
- The ten-stage time-step pipeline that advances the coupled thermochemical and mechanical state.
- The geometric weighting that lets a 2-D equatorial slice conserve 3-D spherical volumes and fluxes.

Full partial differential equations appear in [Governing Equations](governing_equations.md), discrete grid stencils appear in [Discretization & Numerics](discretization_numerics.md), and symbol-to-code mappings appear in [Symbols & Abbreviations](../reference/symbols.md).

---

## The Physical Scenario

Cold dust-and-ice aggregates accreting in the protoplanetary disk evolve into hydrated chondrite parent bodies, dry achondrites, or differentiated core-mantle worlds depending on formation time, size, and volatile inventory.
Planetesimals born within 2 to 3 Myr after Calcium-Aluminium-rich Inclusions (CAIs) inherit live short-lived $^{26}\mathrm{Al}$ (half-life 0.717 Myr) and $^{60}\mathrm{Fe}$ (half-life 2.62 Myr), whose decay heat competes against conductive cooling, porous compaction, latent-heat plateaus, hydrothermal circulation, and magma-ocean convection ([Tang and Dauphas, 2012](../reference/bibliography.md#Radionuclides-and-Early-Solar-System-Geochronology); [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).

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
*Circular cross-sections progress in time from Epoch I (left) to Epoch IV (right) and show representative cooled end-states for chondrite, achondrite, and iron meteorite parent bodies depending on peak heating.*

### The Four Evolutionary Epochs

1. **Epoch I: Pebble Accretion and Porous Compaction.**
   Pebble capture and planetesimal impacts grow the body inside the evolving gas disk, depositing wet outer shells beyond snowlines and dry shells in the warm inner disk.
   Self-gravity and early warming compact open pore space either by fluid-saturated poroelastic creep or by dry cold pressing and hot sintering above 700 K.
   Domain telescoping doubles the computational box at constant cell resolution whenever the growing body approaches the box walls.
2. **Epoch II: Ice Melting, Serpentinization, and Hydrothermal Flow.**
   Radiogenic warming melts pore ice over a latent-heat plateau near 273 K ([Governing Equations](governing_equations.md#Pore-Ice-Fusion-and-Mineral-Reaction-Enthalpy); [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
   Liquid water hydrates anhydrous silicates into serpentine and circulates in buoyant Darcy plumes, while pore-fluid overpressure can fracture impermeable lids and vent vapor to the surface.
   Once interior temperatures climb past roughly 667 K, serpentine dehydrates back into dry rock plus free pore water.
3. **Epoch III: Magma Ocean, Core Segregation, and Outgassing.**
   Past the 1213 K Fe-Ni-S eutectic ([Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)), molten metal drains inward first by porous percolation ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)) and then as fast Stokes droplets once silicate melting passes the 40 % crystal disaggregation threshold, partitioning C, N, H, and S between core and mantle.
   Vigorous magma-ocean convection cools the interior while outgassed volatiles build a 1-D radiative atmosphere ([Guillot, 2010](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)) subject to thermal and XUV escape.
4. **Epoch IV: Secular Cooling and Relict Meteorite Shells.**
   As short-lived radionuclides decay away, conductive cooling freezes the differentiated core, mantle, and unmelted chondritic crust in place, recording final oxygen fugacity, accessory iron-meteorite mineralogy (troilite, schreibersite, nitrides, cohenite, graphite), metallographic cooling rates, and chondrite petrologic types.

---

## Global Architecture and Execution Flow

Solving advection on a fixed grid alone smears sharp compositional and thermal fronts by numerical diffusion.
`Erebus.jl` pairs Lagrangian Marker-in-Cell particles (which move with the rock and store composition, porosity, temperature, redox state, and volatiles without diffusion) with a fixed Eulerian staggered grid that solves momentum, Darcy flow, self-gravity, and heat conduction ([Gerya, 2019](../reference/bibliography.md#Primary-References)).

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

*Figure 2: Ten-stage execution pipeline of `simulation_loop` (`src/simulation/loop.jl`).*
*Stages 4 to 6 repeat inside the coupled outer iteration until temperature, reaction enthalpy, and pore-fluid pressure converge.*

---

### Numerical Execution Pipeline

Before Stage 1 of every step, the driver selects a trial time step $\Delta t$, pre-doubles the telescoping box if projected accretion requires extra room, and saves a reversible step snapshot.

#### Stages 1 to 6: Step Preparation and Coupled Outer Solve

1. **Ambient Disk and Accretion:** updates ambient disk temperature and pressure, converts outer sticky-air markers into newly accreted rock shells, and advances planetary radius ([Planetesimal Accretion Mechanics](accretion_mechanics.md)).
2. **Radiogenic heating and organic pyrolysis.** The code averages the decay power of $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ over the trial step.
   Organic decomposition requires both `refractory.active = true` and `refractory.kinetics_active = true`.
   The code evaluates the rates above `refractory.T_pyro_min` (300 K by default).
3. **Marker-to-Grid Projection, Melt, and Gravity:** projects marker properties onto staggered grid nodes, evaluates silicate melt fractions, solves radial self-gravity, and sets radiative surface conductances.
4. **Serpentine Hydration and Dehydration (outer loop):** advances reversible water-rock reactions and updates nodal reaction water release and latent enthalpy.
5. **Coupled Stokes-Darcy Flow (outer loop):** solves visco-elasto-plastic rock deformation and Darcy fluid percolation together (or reuses the cached flow state on verified quiescent cooling steps; [Nonlinear Iterations & Timesteps](nonlinear_iterations.md#Quiescent-Stokes-Darcy-Solve-Skipping)).
6. **Thermal energy and phase segregation (outer loop).** The code computes the active metal and silicate transport terms before it assembles and solves the heat equation.
   The heat equation includes conduction, heat advection by the fluid and, when enabled, the latent heat of ice fusion.

#### Stages 7 to 10: Marker Updates, Venting, Advection, and Output

Once the outer iteration over Stages 4 to 6 converges, accretion mass inventories synchronize with the accepted $\Delta t$ and Stages 7 to 10 complete the step:

7. **Marker Stress and Subgrid Diffusion:** interpolates solved stress and cold-floor-guarded temperature increments back onto markers with sub-cell thermal relaxation ([Discretization & Numerics](discretization_numerics.md#Subgrid-Thermal-and-Viscoelastic-Stress-Relaxation)).
8. **Surface Venting, Magma Degassing, and Atmosphere:** drains vented pore water and mobile volatiles, equilibrates magma-ocean degassing with the 1-D radiative atmosphere, and integrates escape to space ([Volatile Solubility & Cold Venting](degassing_and_venting.md); [Atmospheres, Degassing & Escape](atmospheric_coupling_and_escape.md)).
9. **Marker Advection and Domain Telescoping:** moves markers along fourth-order Runge-Kutta solid trajectories, updates marker pore pressures, replenishes sparse cells, and doubles the domain at constant cell spacing when radius crosses 70 % of the box half-width ([Telescoping Domain Dynamics](telescoping_domain.md)).
10. **Time Advance, Telemetry, and Checkpoints:** advances physical simulation time, writes diagnostic telemetry, and saves JLD2 restart checkpoints (bitwise-resumable under the default single-thread UMFPACK solver when Stokes solve skipping is off).

!!! details "Driver step functions in `src/simulation/`"
    Pre-step snapshot: `_prepare_trial_step_and_snapshot!` (`StepSnapshot`).
    Stages 1 to 6: `prepare_step_ambient!`, `accrete!`, `radiogenic_heating!`, `update_pyrolysis!`, `interpolate_markers_to_grid!`, `solve_gravity!`, `apply_surface_radiation!`, `perform_thermochemical_reaction!`, `solve_stokes_darcy!`, `solve_thermal_energy!`, `apply_metal_segregation!`, `apply_silicate_melt_segregation!`.
    Stages 7 to 10: `reconcile_accretion_timestep!`, `diffuse_and_update_markers!`, `vent_and_degas!`, `evolve_atmosphere!`, `advect_markers!`, `replenish!`, `telescope_domain!`, `advance_step_diagnostics!`.

---

### Outer Iteration and Timestep Control

Stiff phase transitions, plastic yielding, and accretion stay synchronized through the outer loop over Stages 4 to 6 (up to 50 passes by default) combined with snapshot rollback to Stage 1.
The outer loop exits only when four convergence checks hold together:
1. Pore-fluid pressure changes fall below the reaction pressure tolerance.
2. Either no solid reaction volume change occurred or more than two outer passes have completed.
3. Whenever serpentine reactions or 273 K pore-ice phase changes are active, at least two passes have run and the thermal-enthalpy residual lies below $10^{-3}\;\text{K}$.
4. Maximum nodal temperature change stays within the step limit (20 K by default).

If either nonlinear loop fails to converge, the solver restores the state at the start of the step.
It retries with the smaller of half the target time step and the next step proposed by the solver.
During accretion, if the step shrinks after mass enters the body, the solver also restores the state and recalculates the mass for the shorter step.

!!! details "Tolerances, rollback exceptions, and log-odds reaction rescaling"
    Outer tolerances use `reaction.pferrmax`, `reaction.tkerrmax = 1e-3 K`, `time.DTmax = 20.0 K`, `solver.max_thermochemical_iterations = 50`, and `solver.max_dt_reductions = 5` (throwing `PlasticConvergenceError` or `ThermochemicalConvergenceError` when exhausted, and running up to 3 accretion resynchronization rollbacks when `dM_trial_step > 0`).
    Whenever $\Delta t$ changes between outer passes, `perform_thermochemical_reaction!` rescales prior log-odds reaction progress $\ln(X_D/X_W)$ by $\min(\Delta t, t_c)/\min(\Delta t_\mathrm{prev}, t_c)$ (where $t_c \le \Delta t_r$ caps at relaxation and pore-water ceiling times) before under-relaxation.

---

## Model Capabilities and Scope

Key physical and operational capabilities in `Erebus.jl` (tested in the [Validation Overview](../validation/index.md)) include:

- Solves 2-D staggered-grid Stokes-Darcy flow with 3-D spherical slice weights for planetesimals in sticky air.
- Solves viscous and plastic rock matrix flow coupled to Darcy fluid flow with Biot poroelastic compressibility and Drucker-Prager failure.
- Solves heat conduction, fluid flow, radiogenic heat ($^{26}\mathrm{Al}$, $^{60}\mathrm{Fe}$), pore-ice, reaction, and silicate melt latent heats, shear dissipation, and soft-turbulence convective heat transport.
- Tracks hydration, dehydration and surface vents.
  With hydrofracture active, permeability increases when pore pressure exceeds total pressure by more than the tensile strength of the rock.
- Models rock melting, melt ascent, and liquid metal settling to a central core via porous Darcy percolation and hindered Stokes settling.
- Conserves elemental budgets (H, C, N, S, O) with ice mixtures, refractory organics, melt solubility, equilibrium gas speciation, primary-source metal-silicate partitioning, and Iron-Wüstite plus graphite redox buffers.
- Couples a 1D Guillot radiative profile with gas chemistry, photo-evaporative loss, and Jeans kinetic escape.
- Models body growth from pebble and embryo impacts, with domain doubling at constant cell size as radius grows.
- Computes self-gravity from a 3-D spherical enclosed-mass profile or a 2-D cross-sectional Poisson solve.
- Reads TOML files, writes restart files, streams run metrics, and executes Latin Hypercube or random parameter sweeps.
- Tests bitwise restart continuity with the default UMFPACK solver and `solver.stokes_skip_active = false`.

---

## Geometry Convention

### Equatorial Slice and Three-Dimensional Spherical Volume Weight

How can a 2-D grid represent the volume, radial heat loss, and core-mantle mass ratios of a 3-D spherical planetesimal?
`Erebus.jl` treats the 2-D box as an equatorial slice through the body center and assigns every marker at radial distance $r_m$ the out-of-plane spherical shell weight $w_\mathrm{3D} = 2r_m$, recovering the exact volume of a 3-D sphere when integrated over a disk of radius $R$:

$$V_\mathrm{3D} = \int_\mathrm{disk} (2r)\,\mathrm{d}A = \int_0^{2\pi}\mathrm{d}\theta \int_0^R 2r^2\,\mathrm{d}r = \frac{4}{3}\pi R^3$$

### Spherical Flow Divergence and Enclosed-Mass Self-Gravity

Because spherical shell area grows as $r^2$, radial heat conduction includes the 3-D spherical curvature metric and momentum includes out-of-plane azimuthal hoop stress ([Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models); [Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
Solid and fluid continuity, surface venting, melt compaction, and pore-fluid heat advection weight cell-face fluxes by $m_F = w_F/w_P$ ([Discretization & Numerics](discretization_numerics.md#Spherical-Face-Weights-in-the-Continuity-Rows)).
By default, radial self-gravity integrates the 3-D spherical mass enclosed inside radius $r$ to evaluate $g(r) = GM(<r)/r^2$ accurately across differentiated core-mantle boundaries, with an optional 2-D cross-sectional Poisson mode available for planar cylinder experiments.

!!! details "Spherical-flow configuration constraints"
    Default `geometry.spherical_metric = true` enables `geometry.spherical_flow = true` (requiring `solver.hydromech_solver = :direct` and `mpi.enable = false`, or throwing `ArgumentError`) and `geometry.gravity_mode = :enclosed_mass` (`:poisson2d` uses source factor $(8/3)\pi G\rho$).
    Lagrangian marker area $A_m$ stays constant during 2-D advection, while planar 3-D mass integrals evaluate $\sum_m \rho_m A_m(2r_m)$.

**Where this is checked.** [Spherical Heat Conduction](../validation/thermal_conduction.md), [Spherical Darcy Flow](../validation/spherical_darcy_flow.md), [Spherical Momentum](../validation/spherical_momentum.md), [Core Formation](../validation/core_formation.md), and [3-D Spherical Geometry & Porous Melting Regimes](../validation/sphere_l16_3d.md).
