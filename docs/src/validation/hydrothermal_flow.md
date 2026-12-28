# Hydrothermal Convection and Spherical Cell Flow

## What this page checks

A porous planetesimal heated from inside loses heat by conduction at low permeability and by circulating pore water at high permeability.
This page checks 4 things in `Erebus.jl`:

- convection starts at the right permeability;
- the 2-D slice moves heat as a sphere would;
- convection cools the core by the right amount;
- the functions for boiling water give the right temperature and heat.

We compare `Erebus.jl` with exact stability formulas, with separate 2-D polar solvers, with a separate 1-D spherical solver, and with published steam tables.
Every continuous integration (CI) run executes the `Nx = 65` cases, the 1-D subgrid checks, 5 wrong-setting controls, and the steam table checks.
CI also checks the stored suite record for the `Nx = 129` runs, the $^{26}$Al chondritic sweep, and the 3-way geometry comparison.
Without these checks, planar advection could invent heat inside a sphere, unsealed sticky air (the box region outside the body) could leak water, or a 2-D circular disk could convect too early.

### The physics in brief

Internal radiogenic decay warms pore water inside a permeable rock matrix and lowers fluid density $\rho_f(T)$ by thermal expansion $\alpha_f$ in K$^{-1}$.
In the Boussinesq approximation, fluid density stays constant except in the gravitational buoyancy force.
Self-gravity $g(r)$ pulls denser cold water inward and pushes warmer water outward.
Viscous Darcy drag $\mu_f / k$ resists that motion, for dynamic viscosity $\mu_f$ in Pa s and permeability $k$ in m$^2$.
Convection starts when the spherical Rayleigh-Darcy number $\mathrm{Ra}_{sph}$ exceeds a critical value ([Horton and Rogers, 1945](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Lapwood, 1948](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
The first mode to grow is a quadrupole ($\ell = 2$ in 3-D; 2 rising plumes and 2 sinking downwellings for $m = 2$ on a 2-D equatorial slice).
In a 3-D sphere the critical value on the conductive core rise $\Delta T_c$ is `91.95`; on a 2-D equatorial slice it is `92.36` ([Young et al., 2003](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Zhang et al., 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Doubling the temperature scale to the surface gradient $2 \Delta T_c$ doubles the numerical critical value to `183.90`.
In $^{26}$Al-heated chondritic bodies, hot low-viscosity water lets plumes grow over $1$ Myr when $k_0$ exceeds $10^{-13}$ m$^2$ beneath a frozen ice crust ([Young, 2001](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Travis and Schubert, 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
Above onset, rising plumes and cold downwellings flatten the interior temperature profile and cool the core below the conductive parabola.

### How the page is laid out

The page has 6 validation cases, followed by what the model leaves out and all recorded values.
Each case gives, in order: why the check exists, what it tests, how we know the right answer, why it matters, a figure with a note on how to read it, any known limit, and a collapsed box with the test details:

- Conduction below onset and hydrothermal cooling above onset (`Nx = 65` CI run).
- Finer grid and a permeability sweep in an $^{26}$Al chondritic body.
- Onset threshold and the 3 ways to model a sphere in 2-D.
- Extra conductivity that stands for unresolved convection.
- Runs with one wrong setting.
- Boiling point and heat of boiling of water.

## Terms on this page

- Markers and random `seed`: Lagrangian particles that carry rock or sticky-air properties (`tm < 3` is rock); each `seed` (`42`, `43`, `44`) sets marker jitter and the phases of the initial temperature perturbation.
- Pore fraction $\phi$, minimum porosity $\phi_{min}$, and permeability $k_0$: $\phi$ is the dimensionless fluid volume fraction (`0.25` here, floor $\phi_{min} = 10^{-4}$ in sticky air), and $k_0$ in m$^2$ is the reference Darcy permeability.
- Conductivities $k_s$, $k_f$, $k_{cond}$, and $k_{eff}$, in W/(m K): solid, fluid, Bruggeman conductive bulk (`2.2077`), and subgrid-enhanced thermal conductivity, with marker memory ratio `k_hydro_m` ($k_{prev} / k_{cond}$) and relaxation weight $\gamma$ (`picard_damping`).
- Conductive temperature rise $\Delta T_c$ and core rise $\Delta T_{core,cond}$, in K: $\Delta T_c = H R_p^2 / (6 k_{cond})$ (`220.0` K in Boussinesq runs), where $H$ here is volumetric heating rate in W/m$^3$ (the subgrid reference page uses $H$ for layer thickness), $R_p$ is body radius in m, and $\Delta T_{core,cond}$ averages the conductive profile over $r \le 0.15 R_p$.
- Spherical Rayleigh-Darcy number $\mathrm{Ra}_{sph}$, dimensionless: $\rho_f g(R_p) \alpha_f \Delta T_c k_0 R_p (\rho c_p)_f / (\mu_f k_{cond})$, with critical threshold $\mathrm{Ra}_c$ and volumetric heat capacity $(\rho c_p)_f$ in J/(m$^3$ K).
- Harmonic degree $\ell$, azimuthal mode $m$, and Bessel zeros $j_{\ell,1}$, $z_{\nu,1}$, $J_{m,1}$: $\ell$ is 3-D spherical-harmonic degree, $m$ is 2-D equatorial wavenumber, $j_{\ell,1}$ is the first positive zero of spherical Bessel $j_\ell$, and $z_{\nu,1}$ and $J_{m,1}$ are the first positive zeros of cylindrical Bessel $J_\nu$ and $J_m$.
- Darcy flux $\mathbf{q} = (q_x, q_y)$ and cell Péclet number $\mathrm{Pe}_{cell}$: $\mathbf{q}$ in m/s is pore-water volume flux relative to rock, summarized by 3-D root-mean-square speed $q_{rms}$, surface leak $q_{leak}$ across $r = R_p$, and dimensionless grid advection-to-diffusion ratio $\mathrm{Pe}_{cell} = (\rho c_p)_f |\mathbf{q}| \Delta x / k_{cond}$.
- Temperatures $T_{core}$, $T_{mean,3D}$, and `T_mean_2d`, in K: $r^2$-weighted 3-D spherical averages over $r \le 0.15 R_p$ and $r \le R_p$, plus the unweighted 2-D slice mean, relative to fixed surface temperature $T_{surf}$.
- Core temperature-drop ratio $\mathrm{Nu}_{core}$, dimensionless: $\Delta T_{core,cond} / (T_{core} - T_{surf})$ (`1.0` in steady conduction, above `1.0` when convection cools the core; this is an instantaneous temperature ratio rather than a steady surface heat-flux Nusselt number).
- Three geometry arms: the 2-D circular disk (`spherical_metric = false`, `spherical_flow = false`), thermal-metric-only (`spherical_metric = true`, `spherical_flow = false`), and the full spherical slice (`spherical_metric = true`, `spherical_flow = true`; [Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
- Normalized 3-D fluid advection residual, dimensionless: $|\sum w_P Q_{fluid} \Delta x \Delta y| / \sum w_P |Q_{fluid}| \Delta x \Delta y$ over interior pressure nodes with spherical cell weight $w_P$ and face weight $w_F$ for advective heat rate $Q_{fluid}$ in W/m$^3$.
- Frozen outer ice lid thickness, in m: $R_p - r_{thaw}$ (`0` if the outermost shell thaws), where $r_{thaw}$ is the centre of the outermost of $48$ radial shells whose mean temperature exceeds $273$ K.
- Grid count `Nx` and polar grid `(Nr, Ntheta)`: `Nx` is Cartesian nodes per box side, while `Nr` and `Ntheta` count radial shells and azimuthal sectors in the standalone polar solvers.

!!! details "Test set-up for the Boussinesq and chondritic planetesimal cases"
    - All 2-D runs place a planetesimal of radius $R_p = 40$ km inside an $L_{box} = 96$ km square box (`dx = 1500` m at `Nx = 65` and `750` m at `Nx = 129`; [Governing equations](../explanations/governing_equations.md)).
    - Rock and water hold constant porosity $\phi = 0.25$ (`porosity.model = :none`), solid viscosity $\eta_{solid} = 10^{25}$ Pa s, rock density $3300$ kg/m$^3$, fluid density $1000$ kg/m$^3$, and surface gravity $g(R_p) = 0.03047$ m/s$^2$.
    - Bruggeman two-phase conductivity gives $k_{cond} = 2.2077$ W/(m K) from $k_s = 3.0$ and $k_f = 0.6$ W/(m K), with $(\rho c_p)_s = 3.3 \times 10^6$ and $(\rho c_p)_f = 4.184 \times 10^6$ J/(m$^3$ K).
    - Sticky-air markers outside $R_p$ hold sealed reference permeability $k_{air,0} = 10^{-28}$ m$^2$ so Darcy streamlines close inside the planetesimal surface (`surface_temperature = :fixed`).
    - Runtime `MaterialConfig` overrides throw in `validate_config` (which guards TOML loads against compiled constants); a dedicated test verifies that `interpolate_markers_to_grid!` propagates $k_{cond} = 2.2077$ W/(m K) onto rock markers.
    - In the Boussinesq runs (`rayleigh_darcy_r40_phi0.25` and `spherical_cell_flow_ra300`), constant heating $H = 1.8213 \times 10^{-6}$ W/m$^3$ (`1.8213e-6`) sets $\Delta T_c = 220$ K above $T_{surf} = 280$ K to $t_{end} = 6.0$ Myr (`150` polar steps of $40000$ yr, adaptive 2-D step cap `1200` verified to reach $t_{end}$) with constant $\mu_f = 10^{-3}$ Pa s and $\alpha_f = 2 \times 10^{-4}$ K$^{-1}$.
    - In the chondritic sweep (`chondritic_al26_r40_phi0.25`), live $^{26}$Al ($^{26}\text{Al}/^{27}\text{Al} = 5.0 \times 10^{-5}$) heats a body from formation time $t_{form} = 1.55$ Myr to $t_{end} = 2.95$ Myr after calcium-aluminium-rich inclusions (CAIs) from $T_{surf} = 170$ K, with $[273, 277]$ K pore-ice latent heat ($L_f = 3.3355 \times 10^5$ J/kg) and Arrhenius water viscosity (activation energy $E_a = 15$ kJ/mol, frozen viscosity $10^{12}$ Pa s at or below $273$ K).
    - Constant-viscosity Boussinesq runs hold cold $\mu_f = 10^{-3}$ Pa s and $\Delta T_c = 220$ K, putting critical permeability near $9 \times 10^{-13}$ m$^2$.
    - In the $^{26}$Al sweep, `748` K core temperatures lower $\mu_f(T)$ about `42` times alongside a `578` K conductive rise, so local $\mathrm{Ra}_{sph}$ already exceeds critical above $10^{-14}$ m$^2$ and plume growth time over the `1.40` Myr window sets the visible cooling transition between $3 \times 10^{-13}$ and $10^{-12}$ m$^2$.

---

## Conduction below onset and hydrothermal cooling above onset

**Why this check exists.**
This check fails if `Erebus.jl` disables thermal buoyancy, leaves fluid heat advection unweighted on a sphere, leaks Darcy flow across $r = R_p$, or misassembles the thermal linear system.

**What it tests.**
Two `Nx = 65` spherical-slice runs (`rayleigh_darcy_r40_phi0.25`) integrate to $t_{end} = 6.0$ Myr from the conductive profile perturbed by modes $m = 1$ to $4$ (`eps_pert = 0.03`):

- subcritical $\mathrm{Ra}_{sph} = 45$ ($k_0 = 4.43 \times 10^{-13}$ m$^2$, `4.43e-13`, below $\mathrm{Ra}_c = 92.36$), checking $T_{core}$, $\mathrm{Nu}_{core}$, and decayed $q_{rms}$;
- supercritical $\mathrm{Ra}_{sph} = 250$ ($k_0 = 2.46 \times 10^{-12}$ m$^2$, `2.46e-12`, $2.7$ times critical), checking $T_{core}$, $T_{mean,3D}$, $\mathrm{Nu}_{core}$, and convective $q_{rms}$ at the $6.0$ Myr post-onset overturn;
- 3-D advective power residual (`sup_adv_power_residual_nx65`), sealed surface leak (`sup_surface_q_leak_nx65`), marker pore-volume drift under suppressed compaction (`sup_water_mass_drift_nx65`), and the discrete `assemble_thermal_lse!` residual (`sup_thermal_lse_residual_nx65`).

**How we know the right answer.**
`solve_polar_rayleigh_darcy` in `benchmarks/validation_hydrothermal_flow.jl` integrates the 2-D polar $(r, \theta)$ Boussinesq streamfunction and energy equations on `(Nr, Ntheta) = (72, 144)` from the identical initial perturbation to $6.0$ Myr without calling `Erebus.jl`.
At $\mathrm{Ra}_{sph} = 45$, initial perturbations decay, $q_{rms}$ stays at `1.32e-12` m/s in `Erebus.jl`, and the core matches conductive `496.51` K ($\mathrm{Nu}_{core} = 1.003$).
At $\mathrm{Ra}_{sph} = 250$, quadrupole plumes accelerate $q_{rms}$ over `100` times to `1.60e-10` m/s, cool polar $T_{core}$ to `408.98` K, and raise $\mathrm{Nu}_{core}$ to `1.683`.

!!! details "The standalone 2-D polar streamfunction-energy solver"
    On a staggered polar grid $(r_i, \theta_j)$, a scalar streamfunction $\psi$ satisfies spherical continuity $\partial_r(r^2 q_r) + r \partial_\theta q_\theta = 0$ identically.
    The radial and azimuthal Darcy fluxes follow from $q_r = r^{-2} \partial_\theta \psi$ and $q_\theta = -r^{-1} \partial_r \psi$.
    Eliminating pressure from Darcy's law with radial gravity $g(r) = g(R_p)(r / R_p)$ gives the elliptic curl equation:
    $$\frac{\partial^2 \psi}{\partial r^2} + \frac{1}{r^2} \frac{\partial^2 \psi}{\partial \theta^2} = +\frac{\rho_f g(r) \alpha_f k_0}{\mu_f} \frac{\partial T}{\partial \theta}$$
    Impermeable boundaries hold $\psi = 0$ at $r = 0$ and $r = R_p$.
    Each step solves for $\psi$ by sparse LU factorization, evaluates spherical upwind advection, and advances $T$ implicitly with $T(R_p) = T_{surf}$.

**Why it matters.**
Convective heat transport determines whether porous planetesimal cores stay cool enough to preserve hydrated silicates or heat past dehydration thresholds ([Young et al., 2003](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Travis and Schubert, 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

```@raw html
<div class="validation-fig-light">
```
![Shell-mean radial temperature profiles for subcritical Ra = 45 and supercritical Ra = 250 and transient 26Al chondritic core cooling and Darcy velocity over the 1e-13 m^2 permeability transition.](../assets/validation_hydrothermal_flow_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Shell-mean radial temperature profiles for subcritical Ra = 45 and supercritical Ra = 250 and transient 26Al chondritic core cooling and Darcy velocity over the 1e-13 m^2 permeability transition.](../assets/validation_hydrothermal_flow_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots shell-averaged temperature $T$ in K against normalized radius $r / R_p$ from $0$ to $1$ at $6.0$ Myr; the polar curves provide continuous radial context while the CI and suite records check $T_{core}$, $T_{mean,3D}$, $\mathrm{Nu}_{core}$, and $q_{rms}$.
The dashed green curve, magenta squares (`Nx = 65`), and open green triangles (`Nx = 129`) follow the conductive parabola at $\mathrm{Ra}_{sph} = 45$.
The solid blue curve, orange diamonds (`Nx = 65`), and open blue circles (`Nx = 129`) show convective core cooling of `70` to `88` K at $\mathrm{Ra}_{sph} = 250$.
Panels (b) and (c) show the $^{26}$Al chondritic sweep from the next case.

**Known limit.**
At $6.0$ Myr the supercritical $\mathrm{Ra}_{sph} = 250$ plume overturn is still evolving rather than steady, so the snapshot compares `Erebus.jl` and the polar solver from the same initial perturbation amplitude (`eps_pert = 0.03`).
Cartesian grid discretization of $r = R_p$ and finite-grid onset timing leave `Nx = 65` `17.4` K warmer than polar (`426.42` versus `408.98` K), and grid refinement to `Nx = 129` cuts that offset to `6.8` K (`415.75` K).

!!! details "Test details"
    - Reference: `solve_polar_rayleigh_darcy` (`Nr = 72`, `Ntheta = 144`) and `bessel_rayleigh_darcy_exact` in `benchmarks/validation_hydrothermal_flow.jl`.
    - Tolerance:
        - Sturm-Liouville quadrupole $\mathrm{Ra}_c$: inside `5.0e-4` of `92.35579`;
        - subcritical $\mathrm{Ra}_{sph} = 45$ at `Nx = 65`: $T_{core}$ inside `6.5` K of polar, $\mathrm{Nu}_{core}$ inside `0.035` of `1.0`, and $q_{rms} \le 2.5 \times 10^{-12}$ m/s;
        - supercritical $\mathrm{Ra}_{sph} = 250$ at `Nx = 65`: $T_{core}$ inside `20.0` K, $T_{mean,3D}$ inside `9.5` K, $\mathrm{Nu}_{core}$ inside `0.24`, and $q_{rms}$ inside `rtol = 0.12` of polar;
        - residuals at `Nx = 65`: 3-D advection residual at most `1.0e-5`, surface Darcy leak at most `1.0e-14` m/s, marker pore-volume drift at most `1.0e-5`, and thermal linear-system residual at most `1.0e-9`.
    - Test id: testsets "4-arm linear stability Bessel closed forms and Sturm-Liouville eigenvalues", "Standalone 2-D polar Rayleigh-Darcy solver conservation, convergence and contracts", and "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" in `test/test_validation_hydrothermal_flow.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/hydrothermal_flow.toml`.

---

## Finer grid and a permeability sweep in an Al-26 chondritic body

**Why this check exists.**
This check fails if the core temperature at $\mathrm{Ra}_{sph} = 250$ does not converge with the square of the cell size, if it stays farther from the polar solver at `Nx = 129` than the grid error of that solver, if Arrhenius water viscosity or $273$ K ice fusion blocks plume acceleration across $10^{-13}$ m$^2$, or if upwelling melts into the outermost radial shell.

**What it tests.**
Ten stored suite runs in `benchmarks/records/hydrothermal_flow_suite.toml` check grid refinement and transient $^{26}$Al evolution (`chondritic_al26_r40_phi0.25`, $1.55$ to $2.95$ Myr after CAIs):

- Boussinesq $\mathrm{Ra}_{sph} = 45$ and `250` at `Nx = 129` ($\Delta x = 750$ m), asserting $|T_{core} - T_{core,polar}| \le 0.5$ K at $\mathrm{Ra}_{sph} = 45$ and at most the grid error of the polar solver at $\mathrm{Ra}_{sph} = 250$;
- five `Nx = 65` chondritic runs at $k_0 \in \{10^{-15}, 10^{-14}, 10^{-13}, 3 \times 10^{-13}, 10^{-12}\}$ m$^2$;
- three `Nx = 129` chondritic runs at $k_0 \in \{10^{-14}, 10^{-13}, 10^{-12}\}$ m$^2$, plus recorded frozen outer lid thickness at $10^{-12}$ m$^2$ on both grids.

The test also runs $\mathrm{Ra}_{sph} = 250$ at `Nx = 33`, `49` and `65` and measures the order of convergence of $T_{core}$ from these 3 values.

**How we know the right answer.**
The order of convergence needs no reference.
The ratio $(T_{33} - T_{49}) / (T_{49} - T_{65})$ of the changes of $T_{core}$ between the 3 grids is `2.86` for an error that falls with the square of the cell size, and the test asks for `2.39` to `3.42`, which is an order of `1.5` to `2.5`.
The polar solver takes the heat of the water from the upstream cell, so its error falls only in proportion to its shell width.
Its $T_{core}$ at $\mathrm{Ra}_{sph} = 250$ falls from `408.98` K with `72` shells to `406.99` K with `144` shells, so its own grid error with `72` shells is about `4.0` K.
`Erebus.jl` at `Nx = 129` must be as close to the polar value as this error.
`solve_polar_chondritic_planetesimal` integrates the same $^{26}$Al decay, $[273, 277]$ K active-set Newton ice-fusion enthalpy, Arrhenius water viscosity, and $10^{12}$ Pa s frozen-lid viscosity seal on `(Nr, Ntheta) = (48, 96)`.
At $k_0 = 10^{-15}$ and $10^{-14}$ m$^2$, `Erebus.jl` $q_{rms}$ stays at `6.27e-14` and `6.57e-13` m/s (`Nx = 65`) while $T_{core}$ warms conductively to `747.8` K (`747.8` K in polar).
Between $k_0 = 10^{-13}$ and $3 \times 10^{-13}$ m$^2$, `Nx = 65` $q_{rms}$ jumps `71` times (`1.49e-11` to `1.06e-9` m/s) as plumes spin up before cooling the core at $2.95$ Myr.
At $k_0 = 10^{-12}$ m$^2$, overturning plumes cool $T_{core}$ by `85` to `100` K (`647.7` K in polar, `663.2` K at `Nx = 65`, `654.0` K at `Nx = 129`) beneath a `1250` m frozen lid ([Travis and Schubert, 2005](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

**Why it matters.**
Permeability near $10^{-13}$ to $10^{-12}$ m$^2$ separates chondritic parent bodies with stagnant pore water from bodies where plumes cool the interior beneath a frozen crust ([Young, 2001](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Young et al., 2003](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

**How to read the plot.**
Panels (b) and (c) of the first figure above plot $T_{core}$ at $2.95$ Myr in K and 3-D $q_{rms}$ in m/s against $k_0$ on a logarithmic axis, with a vertical dotted guide at $10^{-13}$ m$^2$.
Every diamond (`Nx = 65`) and open circle (`Nx = 129`) is checked in the suite record; the solid blue polar curve is the reference.

**Known limit.**
At $k_0 = 10^{-12}$ m$^2$, the 2-D core is warmer than the polar core by `15.5` K at `Nx = 65` and by `6.2` K at `Nx = 129`, inside `atol = 25.0` K (`q_rms` inside `rtol = 0.20`).
The polar value is not converged either: it falls from `647.7` to `640.8` K on a `(96, 192)` grid and to `638.8` K with half the time step.
The plumes at this permeability are unsteady, so the result depends on the random start: `5` seeds at `Nx = 65` give $T_{core}$ from `663` to `670` K.
In the same `5` seeds, $q_{rms}$ at $10^{-12}$ m$^2$ is `1.42` to `1.76` times the value at $3 \times 10^{-13}$ m$^2$, and the test asks for more than `1.2` times.
Below $10^{-12}$ m$^2$, recorded $q_{rms}$ metrics enforce upper bounds (`le_atol`) paired with step-up ratios (`> 12.0`, `> 8.0`, and `> 1.2`) in the test file, and the `48`-shell lid diagnostic resolves crust thickness in `833` m steps (`0` m if the outer shell thaws).

!!! details "Test details"
    - Reference: `solve_polar_rayleigh_darcy` and `solve_polar_chondritic_planetesimal` in `benchmarks/validation_hydrothermal_flow.jl`.
    - Tolerance:
        - `Nx = 129` Boussinesq: $T_{core}$ inside `4.0` K ($\mathrm{Ra}_{sph} = 45$) and `8.0` K ($\mathrm{Ra}_{sph} = 250$), $T_{mean,3D}$ inside `4.0` K, $\mathrm{Nu}_{core}$ inside `0.11`, $q_{rms}$ inside `rtol = 0.12`, and advection residual at most `1.0e-5`;
        - chondritic sweep: $T_{core}$ inside `3.0` K ($k_0 \le 3 \times 10^{-13}$ m$^2$) and `25.0` K ($10^{-12}$ m$^2$), $q_{rms}$ bounded by `2.0e-12`, `2.0e-11`, `5.0e-11`, and `2.0e-9` m/s with step-up ratios above `12.0`, `8.0`, and `1.2` at `Nx = 65`, convective $q_{rms}$ at $10^{-12}$ m$^2$ inside `rtol = 0.20`, cooling above `75.0` K from $10^{-13}$ m$^2$ (`Nx = 65`) and $10^{-14}$ m$^2$ (`Nx = 129`) to $10^{-12}$ m$^2$, and frozen lid at $10^{-12}$ m$^2$ inside `900.0` m of `1250` m (`[800.0, 5000.0]` m).
    - Test id: testsets "Standalone 2-D polar Rayleigh-Darcy solver conservation, convergence and contracts" and "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" in `test/test_validation_hydrothermal_flow.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/hydrothermal_flow_suite.toml` (static record check with the tolerances above; the order of convergence and the comparison with the grid error of the polar solver run only in the test file, `julia --project -e 'using Test; include("test/test_validation_hydrothermal_flow.jl")'`; rerun simulations with `julia --project=. scripts/run_validation_hydrothermal_flow.jl <run_dir>` then `julia --project=. tools/export_validation_hydrothermal_flow.jl --suite <run_dir>`).

---

## Onset threshold and the 3 ways to model a sphere in 2-D

**Why this check exists.**
Weighting heat conduction by $r^2$ while leaving Darcy continuity and fluid heat advection unweighted (`spherical_flow = false`) shifts onset and creates non-conservative 3-D fluid heat sources.
This check fails if any of the 4 stability formulations leaves its Bessel or Sturm-Liouville eigenvalue, or if the 3-seed mean core temperatures of the 3 geometry arms fail to separate by more than `15.0` K and `4.0` K.

**What it tests.**
Linear-stability eigenvalues and 18 nonlinear `Erebus.jl` runs (`spherical_cell_flow_ra300`, $k_0 = 2.95 \times 10^{-12}$ m$^2$, `2.95e-12`) are checked:

- closed-form Bessel and radial Sturm-Liouville critical $\mathrm{Ra}_c(m)$ for modes $m = 1$ to $4$ on `:sphere_3d`, `:spherical_slice`, `:thermal_only`, and `:disk_2d`, plus polar growth and decay bracketing at $\mathrm{Ra}_{sph} = 82$ and `115`;
- three geometry arms (`:disk_2d`, `:thermal_only`, `:spherical_slice`) averaged over 3 seeds (`42`, `43`, `44`) at $\mathrm{Ra}_{sph} = 300$ on both `Nx = 65` and `Nx = 129`, with `hydrothermal.active = false`.

**How we know the right answer.**
Linearising the internally heated Boussinesq-Darcy equations around the conductive state reduces radial stability to exact Bessel zeros (`bessel_rayleigh_darcy_exact`) and 4th-order Sturm-Liouville eigenproblems (`critical_rayleigh_darcy_eigenvalue` on `Nr = (150, 300)`):

- 3-D sphere (`:sphere_3d`, degree $\ell$): $\mathrm{Ra}_c(\ell) = j_{\ell,1}^4 / [2 \ell (\ell + 1)]$, giving `101.91638` ($\ell = 1$), minimum `91.94998` ($\ell = 2$, or `183.90` on $2 \Delta T_c$), `99.35356` ($\ell = 3$), and `112.07200` ($\ell = 4$);
- full spherical slice (`:spherical_slice`, mode $m$; [Hernlund and Tackley, 2008](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)): $\mathrm{Ra}_c(m) = z_{\sqrt{m^2 + 1/4}, 1}^4 / (2 m^2)$, giving `126.73137`, minimum `92.35579` ($+0.441$ percent from `:sphere_3d`, ratio `0.00441`), `95.01260`, and `105.66351`;
- thermal-metric-only (`:thermal_only`): coupled Sturm-Liouville eigenvalues `115.04107`, minimum `88.91525` ($-3.30$ percent at $m = 2$), `93.09040`, and `104.31453`;
- 2-D disk (`:disk_2d`, conductive rise $1.5 \Delta T_c$): $\mathrm{Ra}_c(m) = J_{m,1}^4 / (3 m^2)$ on $\Delta T_c$, giving `71.85342`, minimum `57.96837` ($-36.957$ percent premature onset, ratio `-0.36957`, or `86.95255` on $1.5 \Delta T_c$), `61.37098`, and `69.07906`.

At $\mathrm{Ra}_{sph} = 300$, 3-seed polar means cool monotonically from `:disk_2d` (`445.2` K) to `:thermal_only` (`409.5` K) to `:spherical_slice` (`392.5` K).
Only `:spherical_slice` keeps the 3-D advective power residual below `1.0e-5` (`4.1e-7` versus `0.19` on `:thermal_only`).

!!! details "Closed-form Bessel reduction of the spherical slice"
    On the equatorial slice ($\sin\theta = 1$), the streamfunction curl operator is $\partial_r^2 - m^2 r^{-2} = r \mathcal{L}_m(r^{-1} \psi)$, where the spherical heat operator is $\mathcal{L}_m = r^{-2} \partial_r(r^2 \partial_r) - m^2 r^{-2}$.
    Both $\chi = r^{-1} \psi$ and temperature perturbation $\Theta$ vanish at $r = R_p$.
    Substituting $f(r) = r^{-1/2} J_\nu(\lambda r)$ yields $\mathcal{L}_m f = -\lambda^2 f$ when $\nu^2 - 1/4 = m^2$, so $\nu = \sqrt{m^2 + 1/4}$ and $\lambda_n R_p = z_{\sqrt{m^2 + 1/4}, n}$.
    Conductive $\partial_r T_0 = -2 \Delta T_c (r / R_p^2)$ cancels the linear gravity factor $r / R_p$ inside the curl equation.
    The linearised system $\mathcal{L}_m^2 \chi = 2 m^2 \mathrm{Ra}_{sph} R_p^{-4} \chi$ then gives $\mathrm{Ra}_{c,slice}(m) = z_{\sqrt{m^2 + 1/4}, 1}^4 / (2 m^2)$.

**Why it matters.**
The spherical-slice formulation matches the 3-D quadrupole onset within $0.44$ percent and conserves 3-D advective energy, removing the 37 percent premature onset bias of a 2-D disk.

```@raw html
<div class="validation-fig-light">
```
![Critical Rayleigh-Darcy onset eigenvalues for harmonic modes m = 1 to 6 under four geometry formulations and 3-arm by 3-seed core temperatures up to Ra = 300.](../assets/validation_hydrothermal_geometry_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Critical Rayleigh-Darcy onset eigenvalues for harmonic modes m = 1 to 6 under four geometry formulations and 3-arm by 3-seed core temperatures up to Ra = 300.](../assets/validation_hydrothermal_geometry_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots critical $\mathrm{Ra}_c$ against mode $1$ to $6$; the tests check modes $1$ to $4$, while modes $5$ and $6$ show higher-wavenumber context.
Open circles (Sturm-Liouville) sit on the dashed spherical-slice Bessel curve beside the solid 3-D sphere curve.
Panel (b) plots $T_{core}$ against $\mathrm{Ra}_{sph}$ from $20$ to $300$: the 3 polar curves are continuous context, the slice marks at $\mathrm{Ra}_{sph} = 45$ and `250` come from the first two cases, and the 3-arm marks at $\mathrm{Ra}_{sph} = 300$ (`Nx = 129` disk, thermal-only, and slice, plus `Nx = 65` slice; `Nx = 65` disk and thermal-only are checked in the record table) descend in strict order.

**Known limit.**
An equatorial 2-D slice sets $\sin\theta = 1$ and replaces 3-D spherical harmonics $\ell(\ell + 1)$ with $m^2$.
While critical $m = 2$ sits $+0.44$ percent from $\ell = 2$ (`92.36` versus `91.95`), non-critical modes shift by $+24.3$ percent at $m = 1$, $-4.4$ percent at $m = 3$, and $-5.7$ percent at $m = 4$.

!!! details "Test details"
    - Reference: `bessel_rayleigh_darcy_exact`, `critical_rayleigh_darcy_eigenvalue`, and 3-seed `solve_polar_rayleigh_darcy` in `benchmarks/validation_hydrothermal_flow.jl`.
    - Tolerance:
        - Bessel versus Sturm-Liouville eigenvalues ($m = 1$ to $4$): `atol = 5.0e-4` (`2.0e-3` on `:thermal_only`);
        - 3-arm 3-seed `T_core` means at $\mathrm{Ra}_{sph} = 300$: `atol = 25.0` K (`Nx = 65`) and `15.0` K (`Nx = 129`) against polar, with `:disk_2d` more than `15.0` K above `:thermal_only` and `:thermal_only` more than `4.0` K above `:spherical_slice`;
        - spherical-slice 3-seed `T_mean_3d` (`atol = 8.0` K), `T_mean_2d` (`atol = 10.0` K), `q_rms` (`rtol = 0.20`), seed spread at most `6.0` K (record limit `8.0` K), and `Nx = 129` 3-D advective residual at most `1.0e-5` versus `[0.01, 0.50]` on `:thermal_only`.
    - Test id: testsets "4-arm linear stability Bessel closed forms and Sturm-Liouville eigenvalues" and "Live Nx = 65 CI record, static suite record, exporter CLI and asset catalog" in `test/test_validation_hydrothermal_flow.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/hydrothermal_flow_suite.toml`.

---

## Extra conductivity that stands for unresolved convection

**Why this check exists.**
When resolved buoyancy is off (`thermal_buoyancy = false`, `hydrothermal.active = true`), `Erebus.jl` models pore-water convection with a Nusselt-enhanced conductivity $k_{eff}$ ([Ice, Hydration & Hydrothermal Flow](../explanations/hydration_and_hydrothermal.md#Subgrid-Hydrothermal-Convection)).
This check fails if the per-marker enhancement ratio `k_hydro_m` resets to $k_{cond}$ each step, if relaxation weight $\gamma = 0.5$ (`picard_damping`) diverges from `1.0`, or if `dynamic_peclet = true` fails to damp $k_{eff}$ under resolved Darcy flow.

**What it tests.**
`evaluate_subgrid_parity_and_peclet_check` compares 2-D `Erebus.jl` (`Nx = 37`, $90$ steps of $10000$ yr at $k_0 = 5 \times 10^{-13}$ m$^2$) against `solve_hydrothermal_sphere_1d` (`Nr = 400`):

- 2-D versus 1-D $T_{core}$ parity at $\gamma = 1.0$ and `0.5`, plus consistency between `0.5` and `1.0`;
- 1-D reset-memory control (`clobber_memory = true`, resetting `k_prev` to $k_{cond}$ each step);
- 2-D marker-to-grid interpolation at moderate ($q_x = 2 \times 10^{-10}$ m/s, $\mathrm{Pe}_{cell} \approx 1$) and fast ($q_x = 2 \times 10^{-5}$ m/s, $\mathrm{Pe}_{cell} \gg 1$) Darcy flow with `dynamic_peclet = true`.

**How we know the right answer.**
`solve_hydrothermal_sphere_1d` calls `apply_hydrothermal_convection_closure` on `400` spherical shells with `k_prev` carried across steps.
Over $90$ steps, subgrid convection cools 1-D $T_{core}$ by `145.1` K (from conductive `802.2` K to `657.1` K at $\gamma = 1.0$ and `657.7` K at $\gamma = 0.5$, a `0.57` K gap; the test accepts cooling in `[80.0, 350.0]` K and parity inside `1.0` K).
Resetting `k_prev` to $k_{cond}$ every step leaves peak $k_{eff}$ below `0.80` of converged and overheats 1-D $T_{core}$ by `50.9` K (`708.6` K; test band `[12.0, 120.0]` K).
With `dynamic_peclet = true`, mean rock $k_{eff}$ sits strictly between $k_{cond} + 0.5$ and `0.85` of undamped at $\mathrm{Pe}_{cell} \approx 1$, and drops to $k_{cond}$ (below `0.55` of undamped) at $\mathrm{Pe}_{cell} \gg 1$.

**Why it matters.**
Carrying `k_hydro_m` across steps prevents permanent under-cooling when time-step relaxation is active, and cell-Péclet damping prevents double-counting heat transport when resolved Darcy flow is active.

```@raw html
<div class="validation-fig-light">
```
![One-dimensional spherical temperature profiles for conduction, carried k_hydro_m memory, and reset memory, alongside three-dimensional fluid advection residuals.](../assets/validation_hydrothermal_controls_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![One-dimensional spherical temperature profiles for conduction, carried k_hydro_m memory, and reset memory, alongside three-dimensional fluid advection residuals.](../assets/validation_hydrothermal_controls_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots 1-D shell temperature $T$ in K against $r / R_p$ at $0.90$ Myr (`90` steps): the green open circles ($\gamma = 0.5$) sit on the solid blue curve ($\gamma = 1.0$) well below pure conduction (red dash-dotted), whereas resetting `k_hydro_m` each step (amber dashed) overheats the interior; tests check $T_{core}$ and peak $k_{eff}$.
Panel (b) plots the recorded 3-D fluid advection residuals on a log axis against the `1.0e-5` pass ceiling and `0.01` broken-operator floor used in Case 3 and Case 5.

!!! details "Test details"
    - Reference: `solve_hydrothermal_sphere_1d` and `evaluate_subgrid_parity_and_peclet_check` in `benchmarks/validation_hydrothermal_flow.jl`.
    - Tolerance: 1-D $\gamma = 0.5$ versus `1.0` inside `1.0` K, 2-D versus 1-D $T_{core}$ inside `8.0` K, 2-D $\gamma$ agreement inside `5.0` K, reset-memory $k_{eff} < 0.80 k_{eff,conv}$, reset-memory $\Delta T_{core}$ in `[12.0, 120.0]` K, intermediate-Péclet $k_{eff}$ in `(k_{cond} + 0.5, 0.85 k_{undamped})`, and high-Péclet $k_{eff} < 0.55 k_{undamped}$.
    - Test id: testset "1-D spherical parameterized-Nusselt parity, Picard damping and cell-Peclet damping" in `test/test_validation_hydrothermal_flow.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_hydrothermal_flow.jl")'`.

---

## Runs with one wrong setting

**Why this check exists.**
Nominal tolerances are meaningful only if breaking any single physical or geometric operator in the hydrothermal loop causes a large failure.

**What it tests.**
Five wrong-setting controls run in `evaluate_operator_controls` (`Nx = 33`) against the $\mathrm{Ra}_{sph} = 250$ baseline and the $\mathrm{Ra}_{sph} = 72$ onset window:

- turning off thermal buoyancy (`thermal_buoyancy = false`);
- evaluating unweighted planar `compute_fluid_advection_heat!` (`spherical_flow = false`) on the supercritical state;
- unsealing sticky-air effective permeability ($k_{air}(\phi_{min}) = k_0$ instead of $k_{air,0} = 10^{-28}$ m$^2$);
- passing `k_prev = k_{cond}` into `apply_hydrothermal_convection_closure` at $\gamma = 0.5$;
- switching from `:spherical_slice` to `:disk_2d` at $\mathrm{Ra}_{sph} = 72 \in (57.97, 92.36)$ ($k_0 = 7.08 \times 10^{-13}$ m$^2$, `7.08e-13`).

**How we know the right answer.**
Without `thermal_buoyancy`, `Nx = 33` $q_{rms}$ drops over `1e4` times and $T_{core}$ rises by `64.6` K back to conduction (test band `[35.0, 140.0]` K).
Unweighted planar heat advection omits spherical face weights $w_F / w_P$, raising the normalized 3-D advective residual from below `1.0e-5` to `0.052` (test band `[0.03, 0.50]`, over `20` times nominal).
Unsealing $k_{air}(\phi_{min})$ increases surface Darcy leak $q_{leak}$ from `1.93e-18` to `1.00e-9` m/s (over `1e4` times nominal).
Passing `k_prev = k_{cond}` in a single closure call at $\gamma = 0.5$ cuts convective gain to $(k_{eff} - k_{cond}) / (k_{conv} - k_{cond}) = 0.5$ (`rtol = 1e-10`), complementing the 90-step memory-reset run in Case 4.
At $\mathrm{Ra}_{sph} = 72$, the 2-D disk has a $1.5 \Delta T_c$ conductive rise that keeps $T_{core}$ `80` to `160` K hotter than the slice, while sitting above its `57.97` onset threshold drives disk $q_{rms}$ over `1.8` times higher at `Nx = 33` (`2.8` times in polar).

**Why it matters.**
Each control isolates one operator required for conservative hydrothermal circulation in spherical planetesimals.

**How to read the plot.**
Panel (b) of the third figure above contrasts the below-`1.0e-5` spherical-slice advection residuals against the `0.19` unweighted thermal-only residual, while panel (b) of the second figure marks the $(57.97, 92.36)$ premature-onset window tested at $\mathrm{Ra}_{sph} = 72$.

!!! details "Test details"
    - Reference: `evaluate_operator_controls` in `benchmarks/validation_hydrothermal_flow.jl`.
    - Tolerance: buoyancy-off $q_{rms}$ drop above `1e4` and $\Delta T_{core}$ in `[35.0, 140.0]` K; unweighted advection residual in `[0.03, 0.50]` and above `20` times nominal; unsealed surface leak above `1e4` times nominal; single-call relaxation ratio `0.5` (`rtol = 1e-10`); and $\mathrm{Ra}_{sph} = 72$ disk $\Delta T_{core}$ in `[80.0, 160.0]` K with $q_{rms}$ ratio above `1.8`.
    - Test id: testset "5 defective-operator and configuration discrimination controls" in `test/test_validation_hydrothermal_flow.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_hydrothermal_flow.jl")'`.

---

## Boiling point and heat of boiling of water

**Why this check exists.**
A wrong coefficient, exponent or unit in the steam equations would give a wrong boiling temperature or a wrong heat of boiling.

**What it tests.**
The boiling temperature $T_b$ in K is the temperature at which water boils under a pressure $p$ in Pa.
The heat of boiling $L$ in J/kg is the heat that turns 1 kg of liquid water into steam.
`Erebus.boiling_temperature(p)` and `Erebus.heat_of_boiling(T)` return them ([Boiling of Pore Water](../explanations/pore_water_boiling.md)).
Both rest on the vapour pressure: the pressure of steam in balance with liquid water at the temperature $T$.
The test asserts that:

- the vapour pressure, its slope and the densities of water and steam match each printed digit of a table of the same equations at 3 temperatures;
- the heat $L$ matches the enthalpy of steam minus the enthalpy of water in this table;
- the same quantities, without the slope, match a second formulation at 275, 450 and 625 K;
- the vapour pressure and $T_b$ match a third formulation at 6 points;
- the function for $T_b$ inverts the vapour pressure at 4006 pressures between the triple point and the critical point;
- just below the critical point $L$ falls to 0 as the cube root of the distance in temperature;
- input that is not finite, a temperature outside 273.16 to 647.096 K and a pressure below the triple point are refused;
- the temperature $T_b$ is infinite for a finite pressure at or above the critical pressure.

**How we know the right answer.**
The equations of [Wagner and Pruss (1993)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) are a standard of the International Association for the Properties of Water and Steam (IAPWS).
Its release prints 3 check values for each function ([IAPWS, 1992](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
2 other releases use other equations for the same water ([IAPWS, 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [IAPWS, 2012](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

**Why it matters.**
In a hot planetesimal the boiling temperature sets where steam forms, and the heat of boiling sets how much decay heat the steam takes away.

```@raw html
<div class="validation-fig-light">
```
![Boiling temperature of water against pressure and heat of boiling against temperature, with the values of the steam tables on both curves.](../assets/validation_boiling_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Boiling temperature of water against pressure and heat of boiling against temperature, with the values of the steam tables on both curves.](../assets/validation_boiling_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows $T_b$ in K against the pressure in MPa, on a logarithmic axis from the triple point to the critical point.
Panel (b) shows $L$ in MJ/kg against $T_b$.
The blue lines are the functions of `Erebus.jl`, and the open marks are table values that the test asserts, from the releases in the legend.
The test also checks the vapour pressure, its slope and the densities, which the figure does not show.
A pass means that each mark lies on its line; the tolerances are too small to see.

**Known limit.**
No run uses these functions, so this check says nothing about the temperatures in a simulated body.
The equations hold for pure water, not for brine.

!!! details "Test details"
    - Reference: IAPWS SR1-86(1992), Table 1 (equations 1 to 3, 6 and 7); IAPWS R6-95(2018), Table 8; IAPWS R7-97(2012), Tables 35 and 36.
    - Tolerance: at most half a unit of the last printed digit for SR1-86; for $L$ the sum of this value for both enthalpies, and `1e-6` J/kg at the critical point, where $L = 0$. Relative to R6-95: `5e-5` for the vapour pressure; `1.5e-4` for the densities and $L$ at 275 and 450 K, and `6e-4` at 625 K. Relative to R7-97: `2e-4` in pressure, and for $T_b$ this pressure divided by the slope of the vapour pressure. The inversion: `1e-13` relative in pressure. The critical point: `1e-3` relative to the leading term.
    - Test id: testset "Boiling of pore water" in `test/test_boiling.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_boiling.jl")'`.

---

## What the model leaves out

These simplifications apply to both `Erebus.jl` and the standalone polar and 1-D solvers in the convection cases above:

- Surface volatile venting, cold-lid hydrofracture, and gas escape are off (`venting.active = false`, `hydrofracture = false`) so pore water stays sealed inside $R_p$; see [Volatile Solubility & Cold Venting](../explanations/degassing_and_venting.md#Cold-Surface-Venting-and-Cryogenic-Sealing) and unit checks in `test/test_venting_darcy_sink.jl` and `test/test_hydrofracture_venting.jl`.
- Reversible silicate hydration, serpentine dehydration, and reaction porosity changes are off (`reaction.active = false`, `porosity.model = :none`) to isolate Darcy flow and heat transport; coupled alteration is validated in [Ice, Hydration, and Dehydration](ice_hydration.md).
- Progressive pebble and planetesimal accretion (`accretion.active = false`) and domain telescoping are off; growth mechanics are checked in [Progressive Accretion & Domain Telescoping](accretion_telescoping.md).
- Pore water uses the single-phase Boussinesq liquid approximation, which omits boiling and the separation of steam. The cores of conductive $^{26}$Al sweep runs reach `748` K at `1.66` MPa central pressure, where pure water boils at `476` K; see [Boiling of Pore Water](../explanations/pore_water_boiling.md).

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: hydrothermal_flow -->
```

**Validation record**: `benchmarks/records/hydrothermal_flow.toml` (Source commit `16ffcb13`, config SHA-256 `198f5063088d`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `rayleigh_darcy_r40_phi0.25` | Richardson-extrapolated Sturm-Liouville quadrupole m=2 critical Rayleigh-Darcy eigenvalue of the spherical slice against the exact Bessel zero | 1D | `9.2356e+01` | `9.2356e+01` | `atol=5.00e-04, rtol=0.00e+00` | dimensionless | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical core-mean temperature (r <= 0.15 R_p) of the subcritical Ra = 45 case against the 2-D polar solver (Nx=65) | 65 | `4.9641e+02` | `4.9651e+02` | `atol=6.50e+00, rtol=0.00e+00` | K | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Core convective Nusselt number of the subcritical Ra = 45 case against pure conduction Nu = 1 (Nx=65) | 65 | `1.0029e+00` | `1.0000e+00` | `atol=3.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity of the subcritical Ra = 45 case (Nx=65) | 65 | `1.3195e-12` | `0.0000e+00` | `<= 2.50e-12` | m/s | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical core-mean temperature (r <= 0.15 R_p) of the supercritical Ra = 250 case against the 2-D polar solver (Nx=65) | 65 | `4.2642e+02` | `4.0898e+02` | `atol=2.00e+01, rtol=0.00e+00` | K | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical volume-mean temperature of the supercritical Ra = 250 case against the 2-D polar solver (Nx=65) | 65 | `3.5298e+02` | `3.4518e+02` | `atol=9.50e+00, rtol=0.00e+00` | K | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Core convective Nusselt number of the supercritical Ra = 250 case against the 2-D polar solver (Nx=65) | 65 | `1.4822e+00` | `1.6827e+00` | `atol=2.40e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity of the supercritical Ra = 250 case against the 2-D polar solver (Nx=65) | 65 | `1.5367e-10` | `1.5999e-10` | `atol=0.00e+00, rtol=1.20e-01` | m/s | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Normalized 3-D spherical fluid heat-advection power residual of the supercritical Ra = 250 case (Nx=65) | 65 | `4.1196e-07` | `0.0000e+00` | `<= 1.00e-05` | dimensionless | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Mean Darcy speed across the sealed outer surface r = R_p at Ra = 250 (Nx=65) | 65 | `5.2956e-19` | `0.0000e+00` | `<= 1.00e-14` | m/s | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Relative 3-D spherical pore-water mass drift on rock markers under suppressed compaction over 6.0 Myr at Ra = 250 (Nx=65) | 65 | `3.3555e-07` | `0.0000e+00` | `<= 1.00e-05` | dimensionless | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Scaled discrete thermal linear-system residual of the final step at Ra = 250 (Nx=65) | 65 | `2.4185e-21` | `0.0000e+00` | `<= 1.00e-09` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: hydrothermal_flow -->
```

```@raw html
<!-- VALIDATION_RECORD_START: hydrothermal_flow_suite -->
```

**Validation record**: `benchmarks/records/hydrothermal_flow_suite.toml` (Source commit `16ffcb13`, config SHA-256 `cefffc24faa3`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical core-mean temperature (r <= 0.15 R_p) of the subcritical Ra = 45 case against the 2-D polar solver (Nx=129) | 129 | `4.9659e+02` | `4.9651e+02` | `atol=4.00e+00, rtol=0.00e+00` | K | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical core-mean temperature (r <= 0.15 R_p) of the supercritical Ra = 250 case against the 2-D polar solver (Nx=129) | 129 | `4.1575e+02` | `4.0898e+02` | `atol=8.00e+00, rtol=0.00e+00` | K | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical volume-mean temperature of the supercritical Ra = 250 case against the 2-D polar solver (Nx=129) | 129 | `3.4889e+02` | `3.4518e+02` | `atol=4.00e+00, rtol=0.00e+00` | K | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Core convective Nusselt number of the supercritical Ra = 250 case against the 2-D polar solver (Nx=129) | 129 | `1.5987e+00` | `1.6827e+00` | `atol=1.10e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity of the supercritical Ra = 250 case against the 2-D polar solver (Nx=129) | 129 | `1.5977e-10` | `1.5999e-10` | `atol=0.00e+00, rtol=1.20e-01` | m/s | **PASS** |
| `rayleigh_darcy_r40_phi0.25` | Normalized 3-D spherical fluid heat-advection power residual of the supercritical Ra = 250 case (Nx=129) | 129 | `3.7374e-07` | `0.0000e+00` | `<= 1.00e-05` | dimensionless | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-15 m^2 against the 2-D polar solver (Nx=65) | 65 | `7.4778e+02` | `7.4778e+02` | `atol=3.00e+00, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-15 m^2 (Nx=65) | 65 | `6.2745e-14` | `0.0000e+00` | `<= 2.00e-12` | m/s | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-14 m^2 against the 2-D polar solver (Nx=65) | 65 | `7.4778e+02` | `7.4777e+02` | `atol=3.00e+00, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-14 m^2 (Nx=65) | 65 | `6.5685e-13` | `0.0000e+00` | `<= 2.00e-11` | m/s | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-13 m^2 against the 2-D polar solver (Nx=65) | 65 | `7.4775e+02` | `7.4774e+02` | `atol=3.00e+00, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-13 m^2 (Nx=65) | 65 | `1.4910e-11` | `0.0000e+00` | `<= 5.00e-11` | m/s | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 3e-13 m^2 against the 2-D polar solver (Nx=65) | 65 | `7.4808e+02` | `7.4766e+02` | `atol=3.00e+00, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity at 2.95 Myr in the 26Al chondritic sweep at k0 = 3e-13 m^2 (Nx=65) | 65 | `1.0584e-09` | `0.0000e+00` | `<= 2.00e-09` | m/s | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-12 m^2 against the 2-D polar solver (Nx=65) | 65 | `6.6322e+02` | `6.4772e+02` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical root-mean-square Darcy velocity at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-12 m^2 (Nx=65) | 65 | `1.7248e-09` | `1.9225e-09` | `atol=0.00e+00, rtol=2.00e-01` | m/s | **PASS** |
| `chondritic_al26_r40_phi0.25` | Frozen outer lid thickness above 273 K at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-12 m^2 against the 2-D polar solver (Nx=65) | 65 | `1.2500e+03` | `1.2500e+03` | `atol=9.00e+02, rtol=0.00e+00` | m | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-14 m^2 against the 2-D polar solver (Nx=129) | 129 | `7.4778e+02` | `7.4777e+02` | `atol=3.00e+00, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-13 m^2 against the 2-D polar solver (Nx=129) | 129 | `7.4775e+02` | `7.4774e+02` | `atol=3.00e+00, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | 3-D spherical core-mean temperature at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-12 m^2 against the 2-D polar solver (Nx=129) | 129 | `6.5395e+02` | `6.4772e+02` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `chondritic_al26_r40_phi0.25` | Frozen outer lid thickness above 273 K at 2.95 Myr in the 26Al chondritic sweep at k0 = 1e-12 m^2 against the 2-D polar solver (Nx=129) | 129 | `1.2500e+03` | `1.2500e+03` | `atol=9.00e+02, rtol=0.00e+00` | m | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean core temperature of the 2-D disk arm (spherical_metric=false, spherical_flow=false) at Ra = 300 against the 2-D polar solver (Nx=65) | 65 | `4.6718e+02` | `4.4517e+02` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean core temperature of the thermal-metric-only arm (spherical_metric=true, spherical_flow=false) at Ra = 300 against the 2-D polar solver (Nx=65) | 65 | `4.2552e+02` | `4.0948e+02` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean core temperature of the full spherical-slice arm (spherical_metric=true, spherical_flow=true) at Ra = 300 against the 2-D polar solver (Nx=65) | 65 | `4.0647e+02` | `3.9247e+02` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean 3-D spherical volume-averaged temperature of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=65) | 65 | `3.4585e+02` | `3.3839e+02` | `atol=8.00e+00, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean unweighted 2-D slice-averaged temperature of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=65) | 65 | `3.5594e+02` | `3.4687e+02` | `atol=1.00e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean 3-D spherical root-mean-square Darcy velocity of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=65) | 65 | `1.5026e-10` | `1.5227e-10` | `atol=0.00e+00, rtol=2.00e-01` | m/s | **PASS** |
| `spherical_cell_flow_ra300` | Peak-to-trough spread across seeds {42, 43, 44} of the core temperature in the full spherical-slice arm at Ra = 300 (Nx=65) | 65 | `1.9684e+00` | `0.0000e+00` | `<= 8.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean core temperature of the 2-D disk arm (spherical_metric=false, spherical_flow=false) at Ra = 300 against the 2-D polar solver (Nx=129) | 129 | `4.5674e+02` | `4.4517e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean core temperature of the thermal-metric-only arm (spherical_metric=true, spherical_flow=false) at Ra = 300 against the 2-D polar solver (Nx=129) | 129 | `4.1657e+02` | `4.0948e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean core temperature of the full spherical-slice arm (spherical_metric=true, spherical_flow=true) at Ra = 300 against the 2-D polar solver (Nx=129) | 129 | `3.9785e+02` | `3.9247e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean 3-D spherical volume-averaged temperature of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=129) | 129 | `3.4190e+02` | `3.3839e+02` | `atol=8.00e+00, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean unweighted 2-D slice-averaged temperature of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=129) | 129 | `3.5093e+02` | `3.4687e+02` | `atol=1.00e+01, rtol=0.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean 3-D spherical root-mean-square Darcy velocity of the full spherical-slice arm at Ra = 300 against the 2-D polar solver (Nx=129) | 129 | `1.5192e-10` | `1.5227e-10` | `atol=0.00e+00, rtol=2.00e-01` | m/s | **PASS** |
| `spherical_cell_flow_ra300` | Peak-to-trough spread across seeds {42, 43, 44} of the core temperature in the full spherical-slice arm at Ra = 300 (Nx=129) | 129 | `2.3824e+00` | `0.0000e+00` | `<= 8.00e+00` | K | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean normalized 3-D spherical fluid heat-advection power residual in the full spherical-slice arm at Ra = 300 (Nx=129) | 129 | `4.0705e-07` | `0.0000e+00` | `<= 1.00e-05` | dimensionless | **PASS** |
| `spherical_cell_flow_ra300` | Three-seed mean normalized 3-D spherical fluid heat-advection power residual in the thermal-metric-only arm at Ra = 300 (Nx=129) | 129 | `1.9061e-01` | `0.0000e+00` | `<= 5.00e-01` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: hydrothermal_flow_suite -->
```
