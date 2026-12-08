# 3-D Spherical Geometry and Porous Melting Regimes

## What this page checks

This page checks the three-dimensional (3-D) spherical heat, porosity, and silicate-melting solvers of `Erebus.jl` against closed-form analytical profiles, standalone radial reference solvers, and published 3-D planetesimal simulations.
Validation here means running `Erebus.jl` with 3-D spherical geometry (`geometry.spherical_metric = true`, `geometry.spherical_flow = true`) and pinned two-dimensional (2-D) cylindrical disk geometry (`false, false`), then comparing both against exact cylindrical and spherical equations and against the 3-D parameter suite of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering).
Without these checks, an omitted radial area factor, an inconsistent configuration flag pair, or a miscalibrated $^{26}\text{Al}$ heating rate would bias interior peak temperatures, silicate melt fractions, and preserved porous-lid thicknesses.

A 2-D Cartesian cross-section represents an infinite cylinder with surface-to-volume ratio $A / V = 2 / R_p$, whereas a 3-D sphere of radius $R_p$ has $A / V = 3 / R_p$ ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering); [Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
That higher 3-D surface-to-volume ratio reduces the steady central excess temperature by a factor of `3 / 2 = 1.5` and accelerates fundamental-mode conductive cooling by $\pi^2 / j_{0,1}^2 \approx 1.707$.
On small bodies ($R_p \lesssim 20$ km) or over multi-million-year cooling intervals, 3-D spherical geometry lowers peak melt fractions and cools the interior hundreds of kelvins faster than a 2-D disk.
On large bodies near $R_p \ge 100$ km, the conductive diffusion time $\tau_{\text{diff}} = R_p^2 / (\pi^2 \kappa)$ exceeds `35` Myr, so early $^{26}\text{Al}$ heating ($\tau_{26\text{Al}} = 1.03$ Myr) stays nearly adiabatic in the deep interior until magma-ocean convection starts.

Continuous integration (CI) runs the first three checks live on every pull request: the steady parabolic ratio `3 / 2`, the step-1 $^{26}\text{Al}$ power check at $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.85 \times 10^{-5}$, and four `Nx = 33` simulations with executed negative controls.
For the fourth check, CI validates the committed `20`-case cluster suite record (`42` metrics and `6` attributed physical differences, `G3D-1` to `G3D-6`) statically against its configuration SHA-256 digest, 1-D spherical and cylindrical references, and 3-grid convergence ordering.

## Terms on this page

- Planetesimal radius $R_p$ and box width $L$, in m: outer rock radius (`10` km in the live CI case; `10` to `170` km in the `20`-case suite) and square computational box width ($L = 2.4 R_p$, widened to $L = 3.0 R_p$ with sticky-air outer coupling on $R_p \ge 140$ km molten bodies).
- Volumetric heating rate $H$, in $\text{W/m}^3$, and thermal conductivity $k$, in W/(m K): local radiogenic heat production per unit rock volume and conductive heat-flux coefficient.
- Thermal diffusivity $\kappa = k / (\rho c_p)$, in $\text{m}^2/\text{s}$: ratio of conductivity $k$ to density $\rho$ [$\text{kg/m}^3$] times specific heat capacity $c_p$ [J/(kg K)].
- Bessel root $j_{0,1}$, dimensionless: first positive zero of the cylindrical Bessel function $J_0$, equal to `2.404825557695773`.
- Formation time $t_{\text{form}}$, in Myr: accretion time after calcium-aluminium-rich inclusions (CAIs), using $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.25 \times 10^{-5}$ (`5.25e-5`) in the dry geometry cases and `5.85e-5` in the [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) porous cases.
- Porosity $\phi$ and initial porosity $\phi_{\text{init}}$, dimensionless: void volume fraction compressed by self-gravity ([Güttler et al., 2009](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)) and reduced by hot creep sintering above `700` K ([Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).
- Porous lid fraction $d_{\text{shell}}(\phi > 0.40) / R_p$ and unsintered skin $d_{\text{shell}}(\phi > 0.10)$, in dimensionless units or m: outer radial shell thickness where porosity remains above `0.40` or `0.10`.
- Silicate melt fraction $F$ and peak melt fraction $F_{\max}$, dimensionless: linear batch melt fraction between the peridotite solidus $T_{\text{sol}} = 1416.19$ K ([Herzberg et al., 2000](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks)) and liquidus $T_{\text{liq}} = 1973.0$ K ([Wade and Wood, 2005](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks)).
- Melt-threshold class (`0`, `1`, or `2`), dimensionless: discrete thermal outcome equal to `0` for sub-solidus bodies ($F_{\max} \le 10^{-4}$), `1` for partial melting below rheological disaggregation ($10^{-4} < F_{\max} < 0.40$), and `2` for magma-ocean melting above disaggregation ($F_{\max} \ge 0.40$; [Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
- Ambient temperature $T_{\text{space}}$, in K: exterior boundary temperature fixed at `290.0` K ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).
- Difference identifiers `G3D-1` to `G3D-6`: attributed geometric, normalization, rheological, and grid-resolution effects recorded in `sphere_l16_3d_suite.toml`.

---

## Steady-state cylindrical versus spherical parabolic temperature ratio

**Why this check exists.**
This check fails if the radial finite-volume divergence operator misweights cylindrical ($A \propto r$) or spherical ($A \propto r^2$) cell-face areas and shell volumes under uniform volumetric heating.

**What it tests.**
`verify_steady_heating_parabola` solves the steady radial heat-conduction equation on `Nr = 240` radial shells in cylindrical ($d = 2$) and spherical ($d = 3$) coordinates for $R_p = 10$ km, $H = 2.0 \times 10^{-4}\ \text{W/m}^3$, $k = 3.0$ W/(m K), and $T(R_p) = 290.0$ K.
It compares both radial profiles against closed-form parabolas and checks the ratio of cylindrical to spherical central excess temperature $\Delta T_{2\text{D}}(0) / \Delta T_{3\text{D}}(0)$.

**How we know the right answer.**
Integrating $-r^{1-d} \frac{\mathrm{d}}{\mathrm{d}r}\left(k r^{d-1} \frac{\mathrm{d}T}{\mathrm{d}r}\right) = H$ twice with $\frac{\mathrm{d}T}{\mathrm{d}r}(0) = 0$ and $T(R_p) = T_{\text{space}}$ gives exact parabolic profiles for dimension $d \in \{2, 3\}$:

$$T_d(r) - T_{\text{space}} = \frac{H}{2 d k} \left(R_p^2 - r^2\right), \qquad \frac{\Delta T_{2\text{D}}(0)}{\Delta T_{3\text{D}}(0)} = \frac{3}{2} = 1.5$$

**Why it matters.**
Under identical volumetric heating and conductivity, a 2-D cylindrical disk builds up `1.5` times the steady central temperature excess of a 3-D sphere because each unit of interior volume loses heat through `2 / 3` as much surface area.

**How to read the plot.**
No separate figure is shown because both numerical profiles match exact quadratics to roundoff at all radial cell midpoints; the recorded ratio appears in the first metric row below.

**Known limit.**
Cell-centred evaluation uses the innermost midpoint $r_1 = \Delta r / 2$, introducing an $\mathcal{O}((\Delta r / R_p)^2) \approx 4.3 \times 10^{-6}$ shift at `Nr = 240` that cancels in the ratio $\Delta T_{2\text{D}}(r_1) / \Delta T_{3\text{D}}(r_1) = 1.5$.

!!! details "Test details"
    - Reference: exact steady cylindrical ($H R_p^2 / (4 k)$) and spherical ($H R_p^2 / (6 k)$) solutions (`verify_steady_heating_parabola` in `benchmarks/validation_sphere_l16_3d.jl`).
    - Tolerance: cylindrical and spherical profile relative $L_2$ errors below `5.0e-4`; central excess-temperature ratio inside `atol = 2.0e-3, rtol = 1.0e-3` of `1.5`.
    - Test id: testset "Steady uniform-heating 2-D cylinder vs 3-D sphere parabola ratio" in `test/test_validation_sphere_l16_3d.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_sphere_l16_3d.jl")'`.

---

## Configuration guard and chondritic radiogenic heating preflight

**Why this check exists.**
This check fails if `validate_config` permits an inconsistent mixed-geometry configuration (`spherical_metric = false` with `spherical_flow = true`), or if step-1 marker $^{26}\text{Al}$ power at $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.85 \times 10^{-5}$ drifts from the closed-form chondritic decay equation.

**What it tests.**
First, `validate_config` rejects `geometry.spherical_metric = false` paired with `geometry.spherical_flow = true` by throwing `ArgumentError`.
Second, `preflight_l16_heating` runs `2` live 3-D spherical steps at $t_{\text{form}} = 1.40$ Myr and `ratio_al = 5.85e-5`, comparing the rock-marker adiabatic heating rate `hrtotalm / rhocptotalm` against `calculate_radioactive_heating` and confirming zero radiogenic power on exterior air markers.

**How we know the right answer.**
At $t_0 = t_{\text{form}}$, instantaneous silicate radiogenic power per unit volume in metal-free rock equals $(1 - \phi_{\text{Fe,CI}}) H_{\text{sol}}(t_0)$, where $\phi_{\text{Fe,CI}}$ is the reference CI chondritic metal volume fraction and $H_{\text{sol}}(t_0)$ comes from exponential $^{26}\text{Al}$ decay ($t_{1/2} = 0.717$ Myr).
Dividing by $\rho_{\text{sil}} c_p$ gives the exact adiabatic temperature rate $\mathrm{d}T / \mathrm{d}t$ [K/s] after correcting for decay over the first two steps.

**Why it matters.**
[Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) adopt $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.85 \times 10^{-5}$ (`Table 1`); verifying the heating rate and geometry flag guard up front isolates 3-D transport physics from input mismatches.

**How to read the plot.**
No figure is shown because this preflight check evaluates a single step-1 scalar heating rate and an error contract; Panel (c) of the second suite figure below shows how chondritic-bulk versus pure-silicate $^{26}\text{Al}$ normalization splits `Model 624` across the silicate solidus (`G3D-5`).

**Known limit.**
`Erebus.jl` scales lithophile $^{26}\text{Al}$ per kilogram of CI chondritic bulk rock onto the silicate fraction (`+8.98%` higher specific power than pure-silicate normalization at equal `ratio_al`); `G3D-5` quantifies both normalizations directly on `Model 624`.

!!! details "Test details"
    - Reference: `validate_config` geometry contract and closed-form `calculate_radioactive_heating` rate (`preflight_l16_heating` in `benchmarks/validation_sphere_l16_3d.jl`).
    - Tolerance: `ArgumentError` thrown on mixed `(false, true)` flags; step-1 rock-marker heating relative error at most `5.0e-3`; exterior air radiogenic heating at most `1.0e-20` $\text{W/m}^3$.
    - Test id: testset "Melt-fraction class thresholds, TOML writer contracts, and 5.85e-5 preflight" in `test/test_validation_sphere_l16_3d.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_sphere_l16_3d.jl")'`.

---

## Live 3-D sphere versus 2-D disk conduction and porous melting regimes

**Why this check exists.**
This check fails if 3-D spherical conduction in `simulation_loop` omits the radial spherical metric term, if porous thermal blanketing fails to sinter the warm core while preserving a cold outer lid, or if soft-turbulence magma-ocean conductivity fails to buffer super-disaggregation temperatures.

**What it tests.**
`evaluate_sphere_l16_3d_benchmark` executes four `Nx = 33` simulations on a $R_p = 10$ km planetesimal ($L = 24$ km, fixed `290.0` K exterior boundary):
- paired dry `L0` conduction runs (`t_form = 0.85` Myr, `100` steps of `12000` yr = `1.20` Myr, pure-silicate `ratio_al = 5.25e-5`) in 3-D spherical geometry (`geom_sphere`) and pinned 2-D cylindrical disk geometry (`geom_disk`);
- a late-formed 3-D porous planetesimal (`solid_porous`: `t_form = 1.40` Myr, $\phi_{\text{init}} = 0.75$, `ratio_al = 5.85e-5`, `80` steps of `8000` yr = `0.64` Myr) that sinters its core below the silicate solidus (`Class 0`);
- an early-formed 3-D porous planetesimal (`magma_turb`: `t_form = 0.20` Myr, $\phi_{\text{init}} = 0.75$, `ratio_al = 5.85e-5`, `80` steps of `8000` yr) that forms a soft-turbulence buffered magma ocean (`Class 2`);
- two executed discrimination controls: comparing the 2-D `geom_disk` profile against the 3-D spherical 1-D reference (wrong-geometry control), and rerunning `magma_turb` with `melting.soft_turbulence = false` (unbuffered magma-ocean overshoot control).

**How we know the right answer.**
`compute_ci_1d_references` integrates the same four cases on `Nr = 160` 1-D spherical and cylindrical finite-volume shells.
Over `1.20` Myr (`3.4` spherical fundamental-mode cooling times on a `10` km dry body), 3-D boundary heat loss cools `geom_sphere` more than `240` K below `geom_disk`, over `12` times the `20.0` K tolerance.
In `solid_porous`, low porous conductivity ([Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)) raises interior temperature above `700` K to compact central porosity while keeping $F_{\max} = 0$ and preserving a resolved outer porous shell $d_{\text{shell}}(\phi > 0.40) / R_p$.
In `magma_turb`, soft-turbulence conductivity ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)) buffers peak temperature near `1690` K, whereas disabling `soft_turbulence` overshoots by more than `250` K.

**Why it matters.**
Running both geometric limits and both end-member [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) porous regimes in CI ensures every pull request exercises 3-D spherical conduction, sintering, melting, and magma-ocean buffering together.

**How to read the plot.**
No separate figure is drawn for this `Nx = 33` live CI check because all `12` metrics appear in the first validation table below, and the suite figures plot the same `10` km 2-D versus 3-D separation and porous melting classes at `Nx = 65` to `161`.

**Known limit.**
At `Nx = 33` ($R_p / \Delta x = 13.3$ cells over the planetesimal radius), radial binning of porous-lid markers introduces step discretization of order $\Delta x / R_p \approx 0.075$, bounded by the `0.05` porous-shell tolerance.

!!! details "Test details"
    - Reference: standalone 1-D spherical and cylindrical finite-volume solvers (`solve_1d_for_config` in `benchmarks/validation_sphere_l16_3d.jl`).
    - Tolerance: `L0` central temperatures inside `18.0` K and radial profile RMSE at most `18.0` K; 2-D minus 3-D central temperature excess inside `20.0` K of 1-D; `solid_porous` $T_{\text{peak}}$ inside `25.0` K, $F_{\max} \le 1.0\text{e-4}$, and porous shell fraction inside `0.05`; `magma_turb` $T_{\text{peak}}$ inside `35.0` K and $F_{\max}$ inside `0.12`.
    - Test id: testset "Live Nx = 33 3-D geometry & L16a benchmark, negative controls, and CLI check" in `test/test_validation_sphere_l16_3d.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/sphere_l16_3d.toml`.

---

## Multi-scale 3-D spherical convergence and Lichtenberg et al. (2016a) benchmark suite

**Why this check exists.**
This check fails if the committed `20`-case cluster record drifts from its suite configuration SHA-256 digest, fails any of its `42` metric tolerances or `6` attributed difference checks (`G3D-1` to `G3D-6`), breaks 3-grid spatial convergence on the `10` km 3-D sphere, or misclassifies any of the `10` distinct 3-D planetesimal models of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering).

**What it tests.**
`sphere_l16_3d_suite.toml` records `20` simulations (`42` metrics) executed on the University of Groningen `Habrok` cluster ($L = 2.4 R_p$ with fixed `290.0` K exterior boundary, and $L = 3.0 R_p$ with `surface_temperature = "sticky_air"` on $R_p \ge 140$ km molten bodies where Rayleigh-Taylor dense-lid overturn indents the free surface):
- `8` paired 3-D sphere versus 2-D cylindrical disk geometry and mesh-refinement runs: a 3-grid `10` km dry `L0` spherical triplet (`Nx = 65, 101, 161` at $t_{\text{form}} = 1.00$ Myr integrated for `2.0` Myr) paired with its `Nx = 101` 2-D disk (`G3D-1`), a `10` km porous `L2c` sphere versus 2-D disk pair ($\phi_{\text{init}} = 0.75$ over `2.0` Myr, `G3D-2`), and a `50` km dry `L0` sphere versus 2-D disk cooling pair integrated for `14.0` Myr (`1.0` to `15.0` Myr after CAIs, `G3D-3`);
- `10` 3-D spherical runs at `Nx = 101` covering every distinct 3-D porous-planetesimal parameter point in `Table B.4` and `Fig. 11` of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) (`Models 617, 618, 620, 621, 622, 623, 624, 625, 626, 627`; `Model 619` in `Table B.4` shares the exact `(50 km, 0.30, 1.75 Myr)` parameters of `Model 618`);
- `2` normalization and geometry controls on `Model 624` (`110` km, $\phi_{\text{init}} = 0.25$, $t_{\text{form}} = 1.70$ Myr): its paired 2-D cylindrical disk counterpart (`Model 307` in `Table B.3`) and a pure-silicate $^{26}\text{Al}$ normalization control (`l16_624_silnorm_sph_nx101`, `G3D-5`).

| Case group | Radius $R_p$ [km] | Initial porosity $\phi_{\text{init}}$ [-] | Formation time $t_{\text{form}}$ [Myr] | Physical role |
|---|---|---|---|---|
| `Small` `L0` & `L2c` (`6` runs) | `10` | `0.0`, `0.75` | `1.00` | 3-grid 3-D convergence (`Nx = 65, 101, 161`, `1.98` to `0.46` K RMSE) and 3-D melt suppression (`G3D-1`, `G3D-2`) |
| `Hot` `L0` cooling (`2` runs) | `50` | `0.0` | `1.00` | `14.0` Myr (`1.0` to `15.0` Myr after CAIs) fundamental eigenmode cooling separation (`G3D-3`) |
| `Models 617, 620, 623, 625, 626, 627` (`6` runs) | `20` to `170` | `0.20` to `0.40` | `0.10` to `1.30` | Magma-ocean bodies ($F_{\max} \ge 0.40$, `Class 2`) including `Fig. 11` at `9.55` Myr (`G3D-4`) and `170` km outer skin (`G3D-6`) |
| `Models 621, 622, 624` + `Model 307` (`4` runs) | `50`, `110` | `0.25`, `0.50` | `1.50`, `1.70` | Partial-melting transition (`Class 1`) and `110` km 3-D sphere (`1440.12` K) versus 2-D disk (`1440.13` K) comparison |
| `Model 618` + `Model 624` sil-norm (`2` runs) | `50`, `110` | `0.25`, `0.30` | `1.70`, `1.75` | Sub-solidus sintering bodies ($F_{\max} = 0$, `Class 0`) and solidus normalization straddle (`G3D-5`) |

**How we know the right answer.**
Every suite run is compared against `solve_suite_entry_1d` (`Nr = 200` radial shells in matching spherical or cylindrical coordinates).
In the `10` distinct 3-D models of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering), `Table B.4` classifies each body by peak interior melting and 3-D Stokes plumed overturn (`Sub-solidus`, `Static melt`, or `Plumed`).
Because 1-D radial and soft-turbulence models parameterize vigor above the rheological disaggregation threshold $F = 0.40$ rather than resolving 3-D Rayleigh-Taylor plumes below $F = 0.40$, `melt_class` tests exact melt-fraction thresholds (`0` for $F_{\max} \le 10^{-4}$, `1` for $10^{-4} < F_{\max} < 0.40$, `2` for $F_{\max} \ge 0.40$); `Model 617` ($R_p = 20$ km, $\phi_{\text{init}} = 0.40$, $t_{\text{form}} = 0.10$ Myr) reaches $F_{\max} = 0.4954 > 0.40$ (`Class 2`) while its low small-body Rayleigh number leaves melt unconvected (`Static melt`) in 3-D Stokes flow ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering), Section 4).
For `Model 623` (`110` km, $\phi_{\text{init}} = 0.25$, $t_{\text{form}} = 0.10$ Myr), `Fig. 11` of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) prints a 3-D maximum temperature of `1579` K at `9.55` Myr after CAIs (`9.45` Myr after formation), providing a direct published anchor (`G3D-4`).

**Why it matters.**
Validating over `10` to `170` km radii and `0.10` to `1.75` Myr formation times confirms when 3-D spherical geometry changes melting outcomes (small bodies and multi-Myr cooling) and when radiogenic power normalization or partial-melt plume transport dominates instead (large adiabatic interiors).

```@raw html
<div class="validation-fig-light">
```
![Radial temperature profiles at 2.0 Myr after formation on a 10 km body in dry L0 and porous L2c comparing 2-D disk and 3-D sphere runs against 1-D finite-volume solvers, 14.0 Myr conductive cooling trajectories on a 50 km L0 body, and 3-grid 3-D spherical mesh convergence for Nx = 65, 101, and 161.](../assets/validation_sphere_l16_3d_geometry_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Radial temperature profiles at 2.0 Myr after formation on a 10 km body in dry L0 and porous L2c comparing 2-D disk and 3-D sphere runs against 1-D finite-volume solvers, 14.0 Myr conductive cooling trajectories on a 50 km L0 body, and 3-grid 3-D spherical mesh convergence for Nx = 65, 101, and 161.](../assets/validation_sphere_l16_3d_geometry_dark.svg)
```@raw html
</div>
```

```@raw html
<div class="validation-fig-light">
```
![Parameter map of the 10 distinct 3-D planetesimal models from Table B.4 of Lichtenberg et al. (2016a) colored by Erebus.jl 3-D melt-threshold class, 3-D versus 1-D peak temperature parity with solidus and disaggregation thresholds, and cooling histories of Models 623 and 624 against the 1579 K Fig. 11 benchmark at 9.55 Myr.](../assets/validation_sphere_l16_3d_regimes_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Parameter map of the 10 distinct 3-D planetesimal models from Table B.4 of Lichtenberg et al. (2016a) colored by Erebus.jl 3-D melt-threshold class, 3-D versus 1-D peak temperature parity with solidus and disaggregation thresholds, and cooling histories of Models 623 and 624 against the 1579 K Fig. 11 benchmark at 9.55 Myr.](../assets/validation_sphere_l16_3d_regimes_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
In the first figure, Panel (a, left) plots radial temperature $T(r / R_p)$ at `2.0` Myr after formation on `Small` (`10` km): solid dry `L0` curves lie directly on open `1-D FV` markers (`0.77` K spherical and `1.50` K cylindrical RMSE), with the 3-D sphere `141.20` K cooler at peak than the 2-D disk (`G3D-1`).
In dashed porous `L2c` ($\phi_{\text{init}} = 0.75$), Cartesian averaging over the two-cell insulating lid cools both geometries below `Nr = 200` radial shells while preserving the `70.32` K 2-D minus 3-D peak shift and complete 3-D melt suppression (`G3D-2`).
Panel (b, middle) plots `14.0` Myr central cooling on `Hot` (`50` km, `L0`), where `1.707`-times faster 3-D spherical eigenmode decay cools the sphere `393.96` K below the 2-D disk by `15.0` Myr after CAIs (`G3D-3`).
Panel (c, right) plots radial profile root-mean-square error (RMSE) against radial cell count $R_p / \Delta x$ for `Nx = 65, 101, 161` (`1.98`, `0.77`, and `0.46` K), confirming strict monotonic convergence along the first-order reference slope.
In the second figure, Panel (a, left) maps all `10` distinct `Table B.4` 3-D models in $(t_{\text{form}}, R_p)$ space by discrete melt-threshold class (`Class 0` circles, `Class 1` squares, `Class 2` triangles; `Models 621` and `622` at `1.50` Myr and `50` km are offset by $\pm 0.04$ Myr for visibility).
Panel (b, middle) plots `Erebus.jl` 3-D peak temperature against `1-D` spherical FV along the `1:1` line; sub-disaggregation models and late-formed `Model 627` sit directly on `1:1` parity, whereas early-formed large magma-ocean spheres (`Models 623, 625, 626`) show a transient 1-D static-lid peak (`1780` to `2159` K) buffered near `1700` K in `Erebus.jl` by Rayleigh-Taylor lid overturn.
Panel (c, right) tracks `Model 623` to `9.55` Myr after CAIs (`9.45` Myr after formation), where 3-D and 1-D soft-turbulence plateaus converge within `2.32` K (`1676.91` vs `1679.23` K) above the `1579` K 3-D Stokes plume maximum from `Fig. 11` of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) (`G3D-4`), alongside the two `Model 624` histories straddling $T_{\text{sol}} = 1416.19$ K (`G3D-5`).

**Known limit.**
Soft-turbulence conductivity ramps down to lattice conductivity below $F = 0.40$ (`1638.9` K), so `Erebus.jl` does not cool partial melt below `1639` K via explicit 3-D Boussinesq Stokes plumes (`G3D-4`); in addition, sub-kilometer unsintered outer skins on large bodies (`110` to `170` km) fall below a single grid cell on both `Nx = 101` (`2.64` to `5.10` km cell width) and the fixed `500` km `261^3` 3-D mesh (`1923.08` m cell width) of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) (`G3D-6`).

!!! details "Test details"
    - Reference: standalone 1-D spherical and cylindrical finite-volume solvers (`Nr = 200` shells) and [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering) (`Table B.4` and `Fig. 11`) in `benchmarks/validation_sphere_l16_3d.jl`.
    - Tolerance:
        - `geometry` group (`18` metrics): `L0` radial profile RMSE at most `35.0` K (`Nx = 65`), `25.0` K (`Nx = 101`), and `18.0` K (`Nx = 161`) with strict monotonic convergence `Nx = 161 < 101 < 65`; `L0` target interior temperature difference at most `25.0` K; `10` km `L2c` 2-D minus 3-D peak shift inside `atol = 25.0` K of 1-D, 2-D `L2c` `melt_class` inside `atol = 0.1`, porous shell fraction $d_{\text{shell}}(\phi > 0.40)/R_p$ inside `atol = 0.04`, and final thermal linear residual at most `1.0e-8`;
        - `l16_3d` group (`24` metrics): exact discrete `melt_class` match (`atol = 0.1`) on all `12` runs and peak or target-epoch temperature difference against 1-D spherical or cylindrical FV at most `35.0` K.
    - Test id: testset "20-case suite exporter, static validator negative controls, and runner CLI" in `test/test_validation_sphere_l16_3d.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/sphere_l16_3d_suite.toml`.

---

## Attributed physical and numerical differences in 3-D regimes

Six physical, rheological, and grid-resolution effects are recorded in `[[attributed_differences]]` (`difference = primary_value - comparison_value`) of `sphere_l16_3d_suite.toml` and verified statically:

| ID | Case and regime | Mechanism and quantitative effect |
|---|---|---|
| `G3D-1` | `Small` `10` km dry `L0` peak temperature | Lower 2-D cylindrical surface-to-volume ratio ($2 / R_p$ vs $3 / R_p$) keeps the `10` km 2-D disk `141.20` K warmer at peak (`1029.90` K vs `888.69` K) than the 3-D sphere (`geom_small_l0_disk_nx101` vs `geom_small_l0_sph_nx101`). |
| `G3D-2` | `Small` `10` km porous `L2c` melt fraction | Faster 3-D spherical boundary heat loss through the sintered rim suppresses peak silicate melt fraction from $F_{\max} = 0.0573$ in the 2-D cylindrical disk to `0.0000` in the 3-D sphere (`+0.0573` difference). |
| `G3D-3` | `Hot` `50` km dry `L0` cooling at `15.0` Myr | `1.7066`-times faster 3-D spherical fundamental-mode decay ($\pi^2 / j_{0,1}^2$) cools the `50` km 3-D sphere `393.96` K below the 2-D disk (`1533.26` K vs `1139.30` K) at `15.0` Myr after CAIs. |
| `G3D-4` | `Model 623` (`110` km, $\phi_{\text{init}} = 0.25$, $t_{\text{form}} = 0.10$ Myr) at `9.55` Myr | Soft-turbulence $k_{\text{eff}}$ turns off below $F = 0.40$ (`1638.9` K), leaving `Erebus.jl` at `1676.91` K (`+97.91` K above `1579.0` K) compared with explicit 3-D Boussinesq Stokes partial-melt plumes in `Fig. 11` of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering). |
| `G3D-5` | `Model 624` (`110` km, $\phi_{\text{init}} = 0.25$, $t_{\text{form}} = 1.70$ Myr) solidus straddle | With $\tau_{\text{diff}} \approx 42$ Myr $\gg \tau_{26\text{Al}}$, 2-D versus 3-D geometry (`Model 307` at `1440.13` K vs `Model 624` at `1440.12` K) shifts $T_{\text{peak}}$ by `< 0.01` K, whereas chondritic-bulk versus pure-silicate $^{26}\text{Al}$ normalization (`1362.52` K, `+77.60` K difference) straddles $T_{\text{sol}} = 1416.19$ K (`Class 1` vs `Class 0`). |
| `G3D-6` | `Model 627` (`170` km, $\phi_{\text{init}} = 0.40$, $t_{\text{form}} = 1.30$ Myr) outer skin | The continuum 1-D spherical unsintered cold skin $d_{\text{shell}}(\phi > 0.10) = 894.19$ m is sub-kilometer (`-1028.89` m relative to `1923.08` m, `< 0.5` $\Delta x_{3\text{D}}$), thinner than one cell of the fixed `500` km `261^3` 3-D grid in [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering). |

---

## Recorded validation metrics

```@raw html
<!-- VALIDATION_RECORD_START: sphere_l16_3d -->
```

**Validation record**: `benchmarks/records/sphere_l16_3d.toml` (Source commit `b9cdcdb1`, config SHA-256 `b42505f543ac`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `sphere_vs_disk_r10_and_l16_regimes` | Steady uniform-heating central excess-temperature ratio dT_2D(0) / dT_3D(0) against exact 3/2 = 1.5 | 1D | `1.5000e+00` | `1.5000e+00` | `atol=2.00e-03, rtol=1.00e-03` | dimensionless | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Relative difference between step-1 rock-marker adiabatic 26Al heating rate at ratio_al = 5.85e-5 and closed-form decay power | 33 | `3.4179e-05` | `0.0000e+00` | `<= 5.00e-03` | dimensionless | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Final central rock temperature in 3-D spherical L0 run (R_p = 10 km) against 1-D spherical FV reference (Nx=33) | 33 | `8.3137e+02` | `8.3371e+02` | `atol=1.80e+01, rtol=0.00e+00` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Radial temperature profile RMSE in 3-D spherical L0 run (R_p = 10 km) against 1-D spherical FV reference (Nx=33) | 33 | `1.8027e+00` | `0.0000e+00` | `<= 1.80e+01` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Final central rock temperature in pinned 2-D cylindrical disk L0 run (R_p = 10 km) against 1-D cylindrical FV reference (Nx=33) | 33 | `1.0735e+03` | `1.0831e+03` | `atol=1.80e+01, rtol=0.00e+00` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Radial temperature profile RMSE in pinned 2-D cylindrical disk L0 run (R_p = 10 km) against 1-D cylindrical FV reference (Nx=33) | 33 | `3.9949e+00` | `0.0000e+00` | `<= 1.80e+01` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Central temperature excess of 2-D cylindrical disk over 3-D sphere at R_p = 10 km against 1-D FV difference (Nx=33) | 33 | `2.4218e+02` | `2.4939e+02` | `atol=2.00e+01, rtol=0.00e+00` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Peak interior rock temperature in late-formed porous sphere (t_form = 1.40 Myr, ratio_al = 5.85e-5) against 1-D spherical FV (Nx=33) | 33 | `1.0101e+03` | `1.0102e+03` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Maximum silicate melt fraction in sub-solidus sintering sphere (t_form = 1.40 Myr, ratio_al = 5.85e-5, Nx=33) | 33 | `0.0000e+00` | `0.0000e+00` | `<= 1.00e-04` | dimensionless | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Normalized porous outer shell fraction (phi > 0.40) in sub-solidus sintering sphere against 1-D spherical FV (Nx=33) | 33 | `2.1215e-01` | `2.2340e-01` | `atol=5.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Soft-turbulence buffered peak temperature in early-formed magma-ocean sphere (t_form = 0.20 Myr, ratio_al = 5.85e-5) against 1-D spherical FV (Nx=33) | 33 | `1.6868e+03` | `1.6967e+03` | `atol=3.50e+01, rtol=0.00e+00` | K | **PASS** |
| `sphere_vs_disk_r10_and_l16_regimes` | Maximum silicate melt fraction in early-formed magma-ocean sphere (t_form = 0.20 Myr, ratio_al = 5.85e-5) against 1-D spherical FV (Nx=33) | 33 | `4.8607e-01` | `5.0380e-01` | `atol=1.20e-01, rtol=0.00e+00` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: sphere_l16_3d -->
```

```@raw html
<!-- VALIDATION_RECORD_START: sphere_l16_3d_suite -->
```

**Validation record**: `benchmarks/records/sphere_l16_3d_suite.toml` (Source commit `b9cdcdb1`, config SHA-256 `f8fbc92bb965`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `geom_small_l0_sph_nx65` | Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=65) | 65 | `1.9811e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `geom_small_l0_sph_nx65` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=65) | 65 | `2.6822e+00` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_small_l0_sph_nx101` | Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=101) | 101 | `7.6981e-01` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_small_l0_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `7.7653e-01` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_small_l0_sph_nx161` | Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=161) | 161 | `4.5648e-01` | `0.0000e+00` | `<= 1.80e+01` | K | **PASS** |
| `geom_small_l0_sph_nx161` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=161) | 161 | `1.5098e-01` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_small_l0_disk_nx101` | Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=101) | 101 | `1.4992e+00` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_small_l0_disk_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `1.7565e+00` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_small_l2c_sph_nx101` | 2-D cylindrical disk minus 3-D sphere peak temperature excess on 10 km porous planetesimal against 1-D FV difference (Nx=101) | 101 | `7.0323e+01` | `8.0846e+01` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `geom_small_l2c_sph_nx101` | Normalized outer porous shell thickness d_shell(phi > 0.40)/R_p against 1-D radial FV reference (Nx=101) | 101 | `1.7765e-02` | `3.9830e-02` | `atol=4.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `geom_small_l2c_sph_nx101` | Normalized discrete residual of the thermal linear system on the final step (Nx=101) | 101 | `8.2415e-14` | `0.0000e+00` | `<= 1.00e-08` | dimensionless | **PASS** |
| `geom_small_l2c_disk_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `geom_small_l2c_disk_nx101` | Normalized outer porous shell thickness d_shell(phi > 0.40)/R_p against 1-D radial FV reference (Nx=101) | 101 | `1.7125e-02` | `3.9822e-02` | `atol=4.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `geom_small_l2c_disk_nx101` | Normalized discrete residual of the thermal linear system on the final step (Nx=101) | 101 | `7.6142e-14` | `0.0000e+00` | `<= 1.00e-08` | dimensionless | **PASS** |
| `geom_hot_l0_sph_nx101` | Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=101) | 101 | `6.4633e+00` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_hot_l0_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `1.6992e+01` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_hot_l0_disk_nx101` | Radial temperature profile RMSE between 2-D/3-D Erebus.jl and matched 1-D radial FV reference at target epoch (Nx=101) | 101 | `7.5073e+00` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `geom_hot_l0_disk_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `1.9543e+01` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l16_617_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `2.0000e+00` | `2.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_617_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `1.4694e+01` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_618_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_618_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `2.6551e-02` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_620_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `2.0000e+00` | `2.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_620_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `6.0080e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_621_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_621_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `1.3197e-01` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_622_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_622_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `1.1424e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_623_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `2.0000e+00` | `2.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_623_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `2.3208e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_624_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_624_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `3.4585e-01` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_307_disk_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_307_disk_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `3.4551e-01` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_624_silnorm_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_624_silnorm_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `7.6071e-03` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_625_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `2.0000e+00` | `2.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_625_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `3.4320e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_626_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `2.0000e+00` | `2.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_626_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `4.5873e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |
| `l16_627_sph_nx101` | Discrete silicate melt-threshold class (0 = sub-solidus, 1 = 0 < F_max < 0.40, 2 = F_max >= 0.40) against expected benchmark class (Nx=101) | 101 | `2.0000e+00` | `2.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `l16_627_sph_nx101` | Absolute peak or target-epoch interior temperature difference |T(Erebus) - T(1D-FV)| (Nx=101) | 101 | `3.1587e+00` | `0.0000e+00` | `<= 3.50e+01` | K | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: sphere_l16_3d_suite -->
```
