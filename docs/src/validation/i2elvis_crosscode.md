# Cross-Code Verification Against i2elvis_planet

## What this page checks

This page checks the thermal, porous-sintering, silicate-melting, and core-formation solvers of `Erebus.jl` against external and analytical references.
Validation here means checking numerical simulations against closed-form cooling eigenvalues, against 1-D radial reference solvers, and against paired runs of the 2-D marker-in-cell code `FormingWorlds/i2elvis_planet` (commit `e2c84870`; [Gerya and Yuen, 2007](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Golabek et al., 2014](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
Without these checks, an unmatched chondritic bulk density factor, an unpinned sticky-air boundary, or a missing spherical conduction term would bias interior peak temperatures, preserved porous-lid thicknesses, and metallic core radii.

Two-dimensional Cartesian planetesimal models represent an infinite cylinder with surface-to-volume ratio $A / V = 2 / R_p$, whereas a 3-D sphere of radius $R_p$ has $A / V = 3 / R_p$ ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
The surface-to-volume ratio `3 / 2 = 1.5` governs early boundary heat loss, while the fundamental eigenmode ratio $\pi^2 / j_{0,1}^2 \approx 1.707$ governs late interior conductive decay; both keep a 2-D cylindrical disk warmer than a 3-D sphere of equal radius.
Setting `geometry.spherical_metric = false`, `geometry.spherical_flow = false`, and `geometry.gravity_mode = :poisson2d` pins `Erebus.jl` to the 2-D cylindrical disk equations of `i2elvis_planet`.
Setting `spherical_metric = true` and `spherical_flow = true` restores 3-D spherical heat and flow balances on the 2-D grid.

Continuous integration runs the first three checks live on every pull request (cooling eigenvalues, $^{26}\text{Al}$ heating and `.prn` binary parser checks, and `Nx = 33` 2-D disk versus 3-D sphere conduction and sintering runs with `3` executed negative controls).
For the fourth check, continuous integration validates the committed `30`-case cluster suite record (`60` metrics and `12` attributed structural differences, `D-1` to `D-12`) statically against its configuration digest, acceptance limits, and ordering invariants.

## Terms on this page

- Planetesimal radius $R_p$ and box width $L$, in m: outer rock radius (`5` km in the live CI case; `10`, `50`, and `100` km in the cross-code suite) and square Cartesian domain width.
- Thermal diffusivity $\kappa = k / (\rho c_p)$, in $\text{m}^2/\text{s}$: ratio of thermal conductivity $k$ [W/(m K)] to density $\rho$ [$\text{kg/m}^3$] times specific heat capacity $c_p$ [J/(kg K)].
- Bessel root $j_{0,1}$, dimensionless: first positive zero of the Bessel function $J_0$, equal to `2.404825557695773`.
- Formation time $t_{\text{form}}$, in Myr: accretion time after calcium-aluminium-rich inclusions (CAIs) at $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.25 \times 10^{-5}$ (`5.25e-5`).
- Porosity $\phi$ and cold-pressed memory $\phi_0$, dimensionless: void volume fraction compressed by self-gravity ([Güttler et al., 2009](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)) before hot sintering above `700` K.
- Porous lid fraction $d_{\text{shell}}(\phi > 0.40) / R_p$, dimensionless: normalized outer shell thickness where radial porosity stays above `0.40`.
- Ambient temperature $T_{\text{space}}$, in K: surrounding disk or space temperature pinned at `290.0` K ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
- Physics rungs `L0` to `L3` and difference identifiers `D-1` to `D-12`: progressive model stages from dry conduction (`L0`) to active core formation (`L3`), and pre-identified code differences recorded in `i2elvis_crosscode_suite.toml`.

---

## Cylindrical disk versus spherical conductive cooling eigenvalues

**Why this check exists.**
This check fails if the 1-D cylindrical or 1-D spherical finite-volume reference solver misweights cell volumes or face areas, which would corrupt every 2-D disk and 3-D sphere reference profile.

**What it tests.**
`verify_conductive_cooling_eigenvalues` initializes a radiogenically cold `10` km body (`ratio_al = 0`) with its exact fundamental radial eigenmode in cylindrical geometry ($T_0 + \Delta T_0 J_0(j_{0,1} r / R_p)$) and spherical geometry ($T_0 + \Delta T_0 \sin(\pi r / R_p) / (\pi r / R_p)$), evolves `120` implicit steps of `2000` yr on `Nr = 160` radial shells, and measures central excess-temperature decay rates.

**How we know the right answer.**
Separation of variables on $\partial_t T = \kappa r^{1-d} \partial_r(r^{d-1}\partial_r T)$ with $T(R_p, t) = T_{\text{space}}$ gives exact exponential decay rates for dimension $d = 2$ (cylinder) and $d = 3$ (sphere):

$$\lambda_{2\text{D}} = \kappa \left(\frac{j_{0,1}}{R_p}\right)^2, \qquad \lambda_{3\text{D}} = \kappa \left(\frac{\pi}{R_p}\right)^2, \qquad \frac{\lambda_{3\text{D}}}{\lambda_{2\text{D}}} = \frac{\pi^2}{j_{0,1}^2} \approx 1.70660$$

**Why it matters.**
A 3-D spherical planetesimal cools `1.707` times faster in its slowest conductive eigenmode than a 2-D cylindrical disk of equal radius, producing lower peak temperatures and thicker preserved porous lids in 3-D ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).

**How to read the plot.**
No figure is shown because this check compares two scalar decay rates directly against closed-form eigenvalues; Panel (c) of the first suite figure below illustrates the resulting 2-D versus 3-D cooling separation.

**Known limit.**
Backward-Euler time stepping on the `10` km sphere ($\lambda_{3\text{D}} = 8.97 \times 10^{-14}\ \text{s}^{-1}$) introduces a decay-rate truncation shift of $\frac{1}{2}\lambda_{3\text{D}}\Delta t = 0.28\%$ at $\Delta t = 2000$ yr, inside the `6.0e-3` tolerance.

!!! details "Test details"
    - Reference: closed-form Bessel $J_0(j_{0,1} r / R_p)$ and spherical $\sin(\pi r / R_p)/(\pi r / R_p)$ eigenmodes (`verify_conductive_cooling_eigenvalues` in `benchmarks/validation_i2elvis_crosscode.jl`).
    - Tolerance: cylindrical and spherical decay-rate relative errors at most `6.0e-3`; sphere-to-cylinder decay-rate ratio inside `rtol = 1.0e-2` of $\pi^2 / j_{0,1}^2$.
    - Test id: testset "1-D cylindrical vs spherical FV solver and cooling eigenvalue" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_i2elvis_crosscode.jl")'`.

---

## Radiogenic heating equivalence and binary snapshot contract with i2elvis_planet

**Why this check exists.**
This check fails if chondritic bulk-density weighting creates an unattributed $^{26}\text{Al}$ heating mismatch against `i2elvis_planet`, if `disk.enabled = false` leaves sticky-air markers unpinned, or if `.prn` snapshot parsing misaligns node or marker byte offsets.

**What it tests.**
`preflight_erebus_marker_heating` runs `2` live `Erebus.jl` steps at $t_{\text{form}} = 1.0$ Myr (`290.0` K ambient) for dry metal-free rock (`L0`) and immobilized metal-bearing rock (`L3` control, `Xfe_bulk = 0.20`), checking rock-marker adiabatic heating rate `hrtotalm / rhocptotalm` against the `i2elvis_planet` decay equation (`5.80164e-11` K/s at $c_p = 1000$ J/(kg K); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
It also measures the native `Erebus.jl` heating ratio `1.0898` (`+8.98%`) before input matching and checks round-trip parsing of little-endian x86_64 `.prn` snapshots (`236`-byte minimum header, `112`-byte node records for density, temperature, conductivity, and heating, and `39`-byte marker records).

**How we know the right answer.**
In `i2elvis_planet`, specific $^{26}\text{Al}$ power at $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.25 \times 10^{-5}$ follows $Q_{\text{Al}}(t) = Q_0 \exp(-\lambda_{\text{Al}} t)$ with $\lambda_{\text{Al}} = 9.6673 \times 10^{-7}\ \text{yr}^{-1}$, yielding `5.80164e-11` K/s at $t = 1.0$ Myr and $c_p = 1000$ J/(kg K).
In metal-free `Erebus.jl` runs, `calculate_radioactive_heating` weights lithophile $^{26}\text{Al}$ by chondritic bulk reference density `3555.26` $\text{kg/m}^3$ rather than pure silicate density `3300` $\text{kg/m}^3$ (`+7.74%`), and native isotopic constants (`f_al`, `E_al`, `t_half_al`) add `+1.15%` (combined `1.0898`); matching `E_al`, `t_half_al`, and `f_al` removes the offset:

$$f_{\text{Al,matched}} = f_{\text{Al,raw}} \frac{\tau_{\text{Al}}}{\tau_{\text{denom}}} \frac{\rho_{\text{sil}}}{\rho_{\text{bulk,CI}}}$$

**Why it matters.**
Isolating the `+8.98%` input-normalization factor before running paired simulations prevents confusing a parameter-convention difference with solver discretization error.

**How to read the plot.**
No figure is shown because this preflight check verifies instantaneous step-1 heating rates and exact binary byte offsets; Panel (a) of the second suite figure plots the resulting `+158.6` K unmatched peak-temperature offset (`D-1`).

**Known limit.**
`i2elvis_planet` updates grid radiogenic heating after the thermal solve (`+0.29%` 1-step decay lag at $\Delta t = 2000$ yr) and includes $1.141 \times 10^{-11}$ W/kg of long-lived $^{40}\text{K}$, U, and Th (`D-2`).

!!! details "Test details"
    - Reference: closed-form `i2elvis_planet` decay power and binary `.prn` layout (`f_al_matched_i2elvis`, `preflight_erebus_marker_heating`, and `read_i2elvis_prn` in `benchmarks/validation_i2elvis_crosscode.jl`).
    - Tolerance: unit-test preflight `dT/dt` relative error at most `2.0e-3` (and live CI record limit `<= 5.0e-3`); unmatched ratio inside `atol = 1.5e-3` of `1.0898`; unit-test sticky-air mean inside `0.5` K of `290.0` K (and live CI record drift limit `<= 2.0` K); exact `.prn` byte length and node/marker field round-trip.
    - Test id: testsets "26Al input matching and preflight marker equivalence" and "Binary .prn parser, node offsets, and i2elvis run-directory generator" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_i2elvis_crosscode.jl")'`.

---

## Pinned 2-D cylindrical disk versus 3-D spherical conduction and porous sintering

**Why this check exists.**
This check fails if `spherical_metric = false` leaves spherical heat-sink terms active, if `gravity_mode = :poisson2d` miscomputes self-gravity for cold pressing, or if porous thermal blanketing and hot sintering fail to compact the interior while preserving a cold outer lid.

**What it tests.**
`evaluate_i2elvis_crosscode_benchmark` runs four `Nx = 33` simulations of a $R_p = 5$ km planetesimal formed at $t_{\text{form}} = 0.90$ Myr over `80` fixed steps of `7500` yr (`0.60` Myr duration, $L = 12$ km):
- pinned 2-D cylindrical disk (`spherical_metric = false`, `spherical_flow = false`, `gravity_mode = :poisson2d`) in dry conduction (`L0`) and with cold pressing and sintering ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)) at initial porosity `0.75` (`L1`);
- 3-D sphere (`spherical_metric = true`, `spherical_flow = true`, `gravity_mode = :enclosed_mass`) at the same `L0` and `L1` (`0.75`) settings;
- three executed negative controls: evaluating the 3-D sphere `L0` run against the 2-D disk reference, running `preflight_erebus_marker_heating` on an unmatched `f_al` configuration, and running `Erebus.jl` with `disk.enabled = false` so unpinned sticky air heats above `290.0` K.

**How we know the right answer.**
`compute_ci_1d_references` solves `80` backward-Euler steps of `7500` yr on `Nr = 160` cylindrical (`spherical = false`) and spherical (`spherical = true`) shells with identical matched $^{26}\text{Al}$ decay, hydrostatic pressure $P(r) = \frac{2}{3}\pi G \rho^2 (R_p^2 - r^2)$, cold pressing ([Güttler et al., 2009](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)), and hot sintering ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
For dry silicate ($\kappa \approx 9.09 \times 10^{-7}\ \text{m}^2/\text{s}$), `0.60` Myr spans `6.8` spherical fundamental-mode decay times ($R_p^2 / (\pi^2 \kappa) \approx 0.088$ Myr), leaving the 2-D disk centre `97.3` K warmer than the 3-D sphere in `L0` (`568.6` K versus `471.3` K; 1-D shift `99.3` K), nearly `9` times the `11.0` K tolerance.
In `L1`, porous thermal blanketing raises central temperature to `1194.6` K (disk) and `1185.8` K (sphere), sintering interior porosity to `0.0` while preserving non-saturated outer porous lids of `0.0733` (disk) and `0.0887` (sphere).

**Why it matters.**
Verifying both the 2-D cylindrical disk limit and the 3-D spherical limit on the same mesh separates true geometric cooling physics from code-to-code discretization differences.

**How to read the plot.**
No separate figure is shown for this `Nx = 33` live CI check because its `12` metrics appear in the first recorded table below and Panel (c) of the first suite figure plots the same 2-D disk versus 3-D sphere separation on a `10` km body.

**Known limit.**
`solve_planetesimal_1d` calls `Erebus.jl` constitutive functions (`phi_cold`, `sinter_porosity_step`, `k_porous`), so this CI check verifies 2-D marker-in-cell geometry and transport discretization rather than independent constitutive re-implementation.

!!! details "Test details"
    - Reference: standalone 1-D cylindrical and 1-D spherical finite-volume solvers (`solve_planetesimal_1d` in `benchmarks/validation_i2elvis_crosscode.jl`).
    - Tolerance: central temperatures inside `11.0` K of 1-D references; radial profile RMSE at most `11.0` K; 2-D minus 3-D central temperature shift inside `9.0` K of 1-D; porous shell fraction $d_{\text{shell}}(\phi > 0.40)/R_p$ inside `0.06`; discrete thermal LSE residual at most `1.0e-8`.
    - Test id: testset "Live CI benchmark, 3-class discrimination guards, and CLI wiring" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/i2elvis_crosscode.toml`.

---

## Multi-baseline 2-D cross-code suite for conduction, sintering, melting, and core formation

**Why this check exists.**
This check fails if the committed `30`-case cross-code record drifts from the suite configuration SHA-256 digest, violates any of its `60` acceptance bounds or `12` attributed difference entries (`D-1` to `D-12`), or breaks monotonic `L0` grid convergence, step-halving convergence, `L2b` magma-ocean buffering, or `L3` core-formation ordering.

**What it tests.**
`i2elvis_crosscode_suite.toml` records `30` paired 2-D cylindrical disk runs (`60` metrics) generated on the University of Groningen `Habrok` cluster ($L = 4 R_p$, `surface_temperature = :sticky_air`, $\Delta t = 2000$ yr, plus a $\Delta t = 1000$ yr step-halving run, an `Nx = 65, 101, 201` mesh triplet, a `heatdif = 0` toggle, and a $\phi_{\text{init}} = 0.40$ run) over `5` baselines and `6` physics rungs:

| Baseline | Radius $R_p$ [km] | Formation time $t_{\text{form}}$ [Myr] | Duration [Myr] | Thermal regime |
|---|---|---|---|---|
| `Hot05` | `50` | `0.5` | `2.0` | Total silicate melting ($F_{\max} = 1.0$ without soft turbulence) |
| `Hot` | `50` | `1.0` | `3.0` | Partial magma ocean and active Fe-FeS core segregation |
| `Large` | `100` | `1.0` | `3.0` | Thin conductive skin on a large partially molten body |
| `Small` | `10` | `1.0` | `1.5` | Rapidly cooling small body ($R_p / \Delta x = 25$ at `Nx = 101`) |
| `Wet` | `50` | `2.5` | `3.0` | Sub-solidus warm planetesimal grazing the `700` K sintering onset |

| Rung | Active physics | Primary comparison target |
|---|---|---|
| `L0` | Dry silicate conduction ($c_p = 1000$ J/(kg K)) | `FormingWorlds/i2elvis_planet` (`8` cases) |
| `L1` | Cold pressing and hot sintering ($\phi_{\text{init}} = 0.75$ or `0.40`; [Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)) | `FormingWorlds/i2elvis_planet` (`6` cases, plus 1-D check at `700` K threshold) |
| `L2a` | Batch silicate melting ($L_{\text{melt}} = 4.0 \times 10^5$ J/kg, $T_{\text{sol}} = 1416.19$ K, $T_{\text{liq}} = 1973.0$ K; [Herzberg et al., 2000](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Hirschmann, 2000](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Wade and Wood, 2005](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks)) | `FormingWorlds/i2elvis_planet` (`5` cases, with `D-11` and `D-12` shift bands) |
| `L2b` | Soft-turbulence magma-ocean conductivity above $F = 0.40$ ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)) | `FormingWorlds/i2elvis_planet` (`3` cases) |
| `L2c` | Coupled porous sintering, silicate melting, and soft turbulence | `FormingWorlds/i2elvis_planet` (`4` cases, with `D-12` shift band on `Wet`) |
| `L3` | Active two-phase Fe-FeS percolation and droplet settling (`Xfe_bulk = 0.20`; [Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)) | Sticky-air 1-D cylindrical solver (`4` cases; `i2elvis_planet` has no metal-segregation solver) |

**How we know the right answer.**
Each `Erebus.jl` pinned 2-D disk case runs alongside an isolated `FormingWorlds/i2elvis_planet` simulation (initializer `in2mart` and solver `i2mart`) with matched material parameters and alongside `solve_planetesimal_1d` (`Nr = 200` cylindrical shells).
In `L2b` and `L2c`, matching resolved Stokes convective flux $F_{\text{num}} \propto k_{\text{eff}}^{2/3} \eta_{\text{num}}^{-1/3}$ at numerical viscosity cutoff $\eta_{\text{num}} = 10^{17}$ Pa s to physical soft-turbulence heat flux $F_{\text{conv}} \propto k^{2/3} \eta_{\text{fluid}}^{-1/3}$ ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)) raises the viscosity ratio to $(1/3)/(2/3) = 1/2$, so both codes use $k_{\text{eff}} \propto (\eta_{\text{num}} / \eta_{\text{fluid}})^{1/2}$ (`turb_exponent = 0.5`).
Tolerance bands scale with grid cell width $\Delta x = 4 R_p / (N_x - 1)$ across the conductive boundary layer (`20` K RMSE at `Nx = 201`, `40` K at `Nx = 101`, `50` K at `Nx = 65` or `heatdif = 0`, and `1` to `2` cell widths on normalized porous-lid fractions).

**Why it matters.**
Auditing all `26` `L0` to `L2c` cases directly against `i2elvis_planet` separates genuine solver agreement (such as `16.37` K profile RMSE at `Nx = 201`, `0.00024` porous-lid agreement at `Nx = 201`, and `6.11` K magma-ocean plateau agreement on `Hot05` `L2b`) from the `12` documented structural differences below, while verifying active 2-D core formation in `L3`.

```@raw html
<div class="validation-fig-light">
```
![Radial temperature profiles in L0 and L1 on Hot 50 km, radial sintered porosity profiles across Hot, Small, and Wet baselines, and central temperature history comparing 2-D disk runs against 3-D spherical cooling on Small 10 km.](../assets/validation_i2elvis_crosscode_profiles_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Radial temperature profiles in L0 and L1 on Hot 50 km, radial sintered porosity profiles across Hot, Small, and Wet baselines, and central temperature history comparing 2-D disk runs against 3-D spherical cooling on Small 10 km.](../assets/validation_i2elvis_crosscode_profiles_dark.svg)
```@raw html
</div>
```

```@raw html
<div class="validation-fig-light">
```
![Cross-code peak temperature parity across L0 to L2b plus unmatched D-1 control, melting and soft-turbulence temperature buffering across Hot05 and Hot, and L3 active core cross-section fractions versus passive isotherm proxies.](../assets/validation_i2elvis_crosscode_regimes_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Cross-code peak temperature parity across L0 to L2b plus unmatched D-1 control, melting and soft-turbulence temperature buffering across Hot05 and Hot, and L3 active core cross-section fractions versus passive isotherm proxies.](../assets/validation_i2elvis_crosscode_regimes_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
In the first figure, Panel (a, left) plots radial temperature $T(r/R_p)$ on `Hot` (`50` km), where `Erebus.jl` curves follow `i2elvis_planet` open markers in dry `L0` and porous `L1`.
Panel (b, middle) plots radial porosity $\phi(r/R_p)$ in `L1`: both codes match along the steep outer porous-lid wall ($r / R_p > 0.88$), whereas `i2elvis_planet` markers freeze at $\phi \approx 0.22$ to `0.50` in the sintered interior due to `float32` cold-pressing roundoff (`D-6`).
Panel (c, right) plots central and peak interior temperature $T(t)$ on `Small` (`10` km), where both 2-D disk codes track the 1-D cylinder curve above the faster-cooling 1-D sphere dashed curve.
In the second figure, Panel (a, left) plots `Erebus.jl` peak temperatures against `i2elvis_planet` along the `1:1` line and isolates the `+158.6` K unmatched $^{26}\text{Al}$ control (`D-1`), the `-317.2` K `10` km porous-blanket staggering shift (`D-10`), and the `+121.5` K super-liquidus `L2a` `Hot05` shift (`D-11`).
Panel (b, middle) shows `L2b` soft turbulence reducing that `121.5` K `Hot05` difference to `6.1` K.
Panel (c, right) compares active segregated core area fraction $(R_c / R_p)^2$ in `Erebus.jl` and 1-D cylindrical FV against the broader passive $T_{\max} \ge 1273$ K and $F_{\max} \ge 0.40$ isotherm fractions in `i2elvis_planet` (`D-9`).

**Known limit.**
Continuous integration validates `i2elvis_crosscode_suite.toml` statically rather than re-running the `30` cluster cases; `L3` compares against `solve_planetesimal_1d` (which shares `Erebus.jl` constitutive functions and models the `1.5` $\Delta x$ sticky-air conductivity stencil overlap across the outer porous rim, matching the 2-D core radii of `Hot` and `Large` within `0.027` $R_p$).
One of the `60` bounds is not met: the `Small` body of `L3` forms no core in 2-D, while the 1-D reference forms one of `0.222` $R_p$.
The record lists this metric as a known failure, with the unchanged limit and the reason.

!!! details "Why the small body forms no core"
    - Metal starts to melt at `1213` K, and it flows only when more than a set part of it is liquid.
      The 2-D centre peaks near `1224` K, where `23` % of the metal is liquid.
      This is `4.6` % of the volume, less than the `5` % that let metal flow, so all of it stays in place.
      The 1-D reference peaks near `1280` K.
    - The porous lid of this body is about `2` cells thick at `Nx = 101`.
      It is the insulation of the body, and its conductivity is up to a few hundred times lower than that of the rock below.
      The code gives a cell face the mean conductivity of the markers around it.
      At the base of the lid this mean is about half the value of the rock, so the lid loses too much heat.
      `i2elvis_planet` also takes a mean and has the same loss.
    - The `L3` case of `i2elvis_planet` holds no metal.
      Rock with $20\,\%$ of its volume as metal conducts `5.0` W/(m K) instead of `3.0` W/(m K), so the `Erebus.jl` body cools faster.
      The peak temperatures of the 2 codes in `L3` therefore compare 2 different bodies.

!!! details "Test details"
    - Reference: `FormingWorlds/i2elvis_planet` (`e2c84870`) paired 2-D runs (`L0` to `L2c`) and `solve_planetesimal_1d` (`Nr = 200` cylindrical shells, `L3` and discretization parity checks) in `benchmarks/validation_i2elvis_crosscode.jl`.
    - Tolerance:
        - `L0` dry conduction: $|T_{\text{peak}}|$ difference at most `20.0` K; radial profile RMSE at most `20.0` K (`Nx = 201`), `40.0` K (`Nx = 101`), and `50.0` K (`Nx = 65` or `heatdif = 0`), with strict monotonic refinement `Nx = 201 < 101 < 65`;
        - `L1` porous sintering: $|T_{\text{peak}}|$ difference at most `30.0` K (`50` and `100` km) and `Small` blanket shift inside `-315.0 +/- 65.0` K (`D-10`); lid fraction differences at most `0.035` (`Nx = 201`), `0.06` (`Nx = 101`), and `0.075` (`Small`), plus `Wet` `700` K threshold shift inside `0.18 +/- 0.08` (`D-6`);
        - `L2a`, `L2b`, `L2c` melting and soft turbulence: melt-fraction difference at most `0.08`; `L2a` and `L2c` $|T_{\text{peak}}|$ difference against `i2elvis_planet` at most `40.0` K (`50` and `100` km) and `50.0` K (`L2c` `Small`); `Wet` Debye-$c_p$ shift inside `-46.0 +/- 15.0` K (`D-12`); `L2a` `Hot05` Stokes shift inside `120.0 +/- 45.0` K (`D-11`) collapsing below `45.0` K (and `< 0.25` of `L2a`) in `L2b`; 1-D parity checks at most `25.0` K;
        - `L3` active core formation: normalized 2-D core radius $R_c / R_p$ inside `atol = 0.08` of the sticky-air 1-D cylindrical reference, with `Hot` exceeding `Wet` by more than `0.15`.
    - Test id: testset "Static Habrok suite record validator and synthetic round-trip export" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/i2elvis_crosscode_suite.toml`.

---

## Pre-identified structural differences between Erebus.jl and i2elvis_planet

Twelve structural differences between `Erebus.jl` and `FormingWorlds/i2elvis_planet` (`e2c84870`) are recorded in `[[attributed_differences]]` (`difference = primary_value - comparison_value`) and verified statically:

| ID | Subsystem | Implementation difference and measured effect |
|---|---|---|
| `D-1` | $^{26}\text{Al}$ density weighting | Chondritic bulk reference density (`3555.26` vs `3300` $\text{kg/m}^3$, `+7.74%`) and native isotopic constants (`+1.15%`) raise unmatched `Erebus.jl` heating by `+8.98%` (`+158.6` K on `l0_hot_nx101`); input matching removes it. |
| `D-2` | Heating clock and $^{40}\text{K}$/U/Th | `i2elvis_planet` updates `ht[]` after the thermal solve (`1`-step decay lag) and adds $1.141 \times 10^{-11}$ W/kg of long-lived isotopes (`-5.98` K at $\Delta t = 2000$ yr, halving to `-3.40` K on `l0_hot_dt1000`). |
| `D-3` | Thermal grid staggering | Basic-node temperature and $\rho \cdot c_p$ in `i2elvis_planet` versus cell-centred temperature and conservative $\rho c_p$ in `Erebus.jl` converge monotonically (`16.37` K vs `41.25` K RMSE, `-24.88` K from `Nx = 65` to `201`). |
| `D-4` | Subgrid marker relaxation | Disabling subgrid marker-node thermal relaxation (`heatdif = 0` on `l0_hot_noheatdif`; [Gerya and Yuen, 2007](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks)) raises boundary-layer profile RMSE from `29.33` K to `45.38` K (`+16.05` K) while shifting interior $T_{\text{peak}}$ by `-0.13` K. |
| `D-5` | 2-D Poisson self-gravity boundary | Enforcing $\nabla^2 \Phi = \frac{8}{3}\pi G \rho$ on box walls (`:poisson2d`) versus an exterior circle (`corr2d3d = 1`) yields matching cold-pressed lid thickness on `l1_hot_nx201` (`0.02692` vs `0.02668`, `+0.00024`). |
| `D-6` | Cold-pressing cutoff and `float32` porosity | `i2elvis_planet` stores `float32` porosity below `700` K and recomputes `Float64` initial porosity above `700` K during explicit-Euler sintering, shifting the `700` K grazing lid on `l1_wet_nx101` (`0.3604` vs `0.1766`, `+0.1838`). |
| `D-7` | Perple\_X enthalpy and porous density | Silicate melting (`densimod = 2`) in `i2elvis_planet` reads the `mars_mantle` enthalpy table and overwrites marker density without $(1 - \phi)$, shifting `l2c_hot_nx101` peak temperature by `-18.86` K. |
| `D-8` | Soft-turbulence mush ramp | Smoothstep $\log_{10} k_{\text{eff}}$ regularization in `Erebus.jl` versus the exponential crystal-mush viscosity ramp in `i2elvis_planet` agrees within `+6.11` K on `l2b_hot05_nx101`. |
| `D-9` | Active core segregation vs isotherm proxy | Active Fe-FeS percolation and settling ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)) forms $(R_c / R_p)^2 = 0.1513$ on `l3_hot_nx101` versus the `0.6548` passive $T_{\max} \ge 1273.15$ K area fraction (`-0.5035`; [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)). |
| `D-10` | Small-body `2`-cell porous blanket | On $R_p = 10$ km (`l1_small_nx101`), sticky-air conductivity blending across the `2`-cell porous blanket and `float32` interior porosity shift $T_{\text{peak}}$ by `-317.18` K while porous-lid fractions agree within `0.059`. |
| `D-11` | Super-liquidus Stokes melt buoyancy | Without $k_{\text{eff}}(Ra)$ in `L2a`, `i2elvis_planet` resolves explicit Stokes convection of molten silicates ($\alpha \rho_0 = 6.0 \times 10^{-5}\ \text{K}^{-1}$), cooling `l2a_hot05_nx101` by `+121.49` K relative to conduction before `L2b` aligns within `+6.11` K. |
| `D-12` | Low-temperature Perple\_X Debye $c_p$ | Below `706` K on sub-solidus `Wet` (`l2a_wet_nx101`), `mars_mantle` uses Debye heat capacities of `1030.5` to `1103.0` J/(kg K) versus solidus-matched `1191.6` J/(kg K), shifting $T_{\text{peak}}$ by `-49.30` K (analytical Debye estimate `-46.0` K). |

---

## Recorded validation metrics

```@raw html
<!-- VALIDATION_RECORD_START: i2elvis_crosscode -->
```

**Validation record**: `benchmarks/records/i2elvis_crosscode.toml` (Source commit `b9cdcdb1`, config SHA-256 `ee08bd5b37d7`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Relative difference between step-1 rock-marker adiabatic 26Al heating rate and i2elvis_planet formula | 33 | `3.4180e-05` | `0.0000e+00` | `<= 5.00e-03` | dimensionless | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Maximum sticky-air marker temperature drift from ambient T_space = 290 K across CI runs (Nx=33) | 33 | `4.7169e-01` | `0.0000e+00` | `<= 2.00e+00` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Final central rock temperature in pinned 2-D cylindrical disk L0 run against 1-D cylindrical FV reference (Nx=33) | 33 | `5.6861e+02` | `5.7109e+02` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Radial temperature profile RMSE in pinned 2-D cylindrical disk L0 run against 1-D cylindrical FV reference (Nx=33) | 33 | `7.6096e-01` | `0.0000e+00` | `<= 1.10e+01` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Final central rock temperature in 3-D spherical L0 run against 1-D spherical FV reference (Nx=33) | 33 | `4.7129e+02` | `4.7183e+02` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Radial temperature profile RMSE in 3-D spherical L0 run against 1-D spherical FV reference (Nx=33) | 33 | `5.4753e-01` | `0.0000e+00` | `<= 1.10e+01` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Central temperature excess of 2-D cylindrical disk over 3-D sphere at R_p = 5 km against 1-D FV difference (Nx=33) | 33 | `9.7320e+01` | `9.9259e+01` | `atol=9.00e+00, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Final central rock temperature in pinned 2-D cylindrical disk L1 porous run (phi_init = 0.75) against 1-D cylindrical FV (Nx=33) | 33 | `1.1946e+03` | `1.2001e+03` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Normalized porous outer shell fraction (phi > 0.40) in pinned 2-D cylindrical disk L1 run against 1-D cylindrical FV (Nx=33) | 33 | `7.3299e-02` | `9.4969e-02` | `atol=6.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Final central rock temperature in 3-D spherical L1 porous run (phi_init = 0.75) against 1-D spherical FV (Nx=33) | 33 | `1.1858e+03` | `1.1939e+03` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Normalized porous outer shell fraction (phi > 0.40) in 3-D spherical L1 run against 1-D spherical FV (Nx=33) | 33 | `8.8661e-02` | `1.0308e-01` | `atol=6.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `disk_vs_sphere_r5_t0.9_phi0.75` | Maximum normalized discrete residual of the thermal linear system across CI runs (Nx=33) | 33 | `1.8176e-14` | `0.0000e+00` | `<= 1.00e-08` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: i2elvis_crosscode -->
```

```@raw html
<!-- VALIDATION_RECORD_START: i2elvis_crosscode_suite -->
```

**Validation record**: `benchmarks/records/i2elvis_crosscode_suite.toml` (Source commit `dd2fe663`, config SHA-256 `4f808f402384`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `l0_hot_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=101) | 101 | `5.9810e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `2.9328e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_wet_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=101) | 101 | `2.2235e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_wet_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `6.7019e+00` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_small_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=101) | 101 | `1.1651e+01` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_small_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `1.7925e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_large_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=101) | 101 | `6.3325e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_large_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `3.7432e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_hot_nx65` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=65) | 65 | `5.4453e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_nx65` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=65) | 65 | `4.1249e+01` | `0.0000e+00` | `<= 5.00e+01` | K | **PASS** |
| `l0_hot_nx201` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=201) | 201 | `6.2055e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_nx201` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=201) | 201 | `1.6370e+01` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_dt1000` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=101) | 101 | `3.3991e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_dt1000` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `2.7020e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_hot_noheatdif` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L0 dry conduction (Nx=101) | 101 | `5.8956e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_noheatdif` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `4.5382e+01` | `0.0000e+00` | `<= 5.00e+01` | K | **PASS** |
| `l1_hot_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L1 Henke porous sintering (Nx=101) | 101 | `7.0919e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_hot_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `1.4315e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_hot_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `1.0021e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_wet_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L1 Henke porous sintering (Nx=101) | 101 | `2.2949e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_wet_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against 1D-Cyl-FV at the 700 K grazing threshold in L1 (Nx=101) | 101 | `7.7217e-03` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_wet_nx101` | Signed cross-code porous-lid fraction shift d_shell(Erebus-M) - d_shell(i2elvis) at the 700 K float32 sintering threshold (D-6, Nx=101) | 101 | `1.8376e-01` | `1.8000e-01` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `l1_wet_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `4.7534e-03` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_small_nx101` | Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from 2-cell porous-blanket staggering on 10 km body (D-10, Nx=101) | 101 | `-3.1718e+02` | `-3.1500e+02` | `atol=6.50e+01, rtol=0.00e+00` | K | **PASS** |
| `l1_small_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `5.8989e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l1_small_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `3.0816e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l1_large_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L1 Henke porous sintering (Nx=101) | 101 | `6.2717e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_large_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `1.1687e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_large_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `3.9504e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_hot_nx201` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L1 Henke porous sintering (Nx=201) | 201 | `6.6588e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_hot_nx201` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=201) | 201 | `2.3928e-04` | `0.0000e+00` | `<= 3.50e-02` | dimensionless | **PASS** |
| `l1_hot_nx201` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=201) | 201 | `1.1910e-02` | `0.0000e+00` | `<= 3.50e-02` | dimensionless | **PASS** |
| `l1_hot_phi040` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L1 Henke porous sintering (Nx=101) | 101 | `5.9396e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_hot_phi040` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `2.3721e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l2a_hot05_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(1D-Cyl-FV)\| in L2a silicate melting (Nx=101) | 101 | `5.0738e-02` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2a_hot05_nx101` | Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from super-liquidus Stokes melt convection without k_eff (D-11, Nx=101) | 101 | `1.2149e+02` | `1.2000e+02` | `atol=4.50e+01, rtol=0.00e+00` | K | **PASS** |
| `l2a_hot05_nx101` | Absolute peak silicate melt-fraction difference \|F_max(Erebus-M) - F_max(i2elvis)\| in L2a (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_hot_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2a silicate melting (Nx=101) | 101 | `3.8392e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2a_hot_nx101` | Absolute peak silicate melt-fraction difference \|F_max(Erebus-M) - F_max(i2elvis)\| in L2a (Nx=101) | 101 | `6.8949e-02` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_wet_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(1D-Cyl-FV)\| in L2a silicate melting (Nx=101) | 101 | `9.0303e-02` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2a_wet_nx101` | Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from low-temperature Perple_X Debye cp (D-12, Nx=101) | 101 | `-4.9296e+01` | `-4.6000e+01` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `l2a_wet_nx101` | Absolute peak silicate melt-fraction difference \|F_max(Erebus-M) - F_max(i2elvis)\| in L2a (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_small_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2a silicate melting (Nx=101) | 101 | `2.4588e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2a_small_nx101` | Absolute peak silicate melt-fraction difference \|F_max(Erebus-M) - F_max(i2elvis)\| in L2a (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_large_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2a silicate melting (Nx=101) | 101 | `3.8681e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2a_large_nx101` | Absolute peak silicate melt-fraction difference \|F_max(Erebus-M) - F_max(i2elvis)\| in L2a (Nx=101) | 101 | `6.9468e-02` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2b_hot05_nx101` | Absolute magma-ocean peak/plateau temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2b soft turbulence (Nx=101) | 101 | `6.1063e+00` | `0.0000e+00` | `<= 4.50e+01` | K | **PASS** |
| `l2b_hot_nx101` | Absolute magma-ocean peak/plateau temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2b soft turbulence (Nx=101) | 101 | `1.8076e+01` | `0.0000e+00` | `<= 4.50e+01` | K | **PASS** |
| `l2b_large_nx101` | Absolute magma-ocean peak/plateau temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2b soft turbulence (Nx=101) | 101 | `2.9954e+01` | `0.0000e+00` | `<= 4.50e+01` | K | **PASS** |
| `l2c_hot_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2c coupled porous melting (Nx=101) | 101 | `1.8856e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2c_wet_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(1D-Cyl-FV)\| in L2c coupled porous melting (Nx=101) | 101 | `3.9733e-07` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2c_wet_nx101` | Signed cross-code peak-temperature shift T_peak(Erebus-M) - T_peak(i2elvis) from low-temperature Perple_X Debye cp (D-12, Nx=101) | 101 | `-4.9444e+01` | `-4.6000e+01` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `l2c_small_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2c coupled porous melting (Nx=101) | 101 | `4.4135e+01` | `0.0000e+00` | `<= 5.00e+01` | K | **PASS** |
| `l2c_small_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L2c (Nx=101) | 101 | `1.7457e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l2c_small_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L2c (Nx=101) | 101 | `3.3598e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l2c_large_nx101` | Absolute peak interior temperature difference \|T_peak(Erebus-M) - T_peak(i2elvis)\| in L2c coupled porous melting (Nx=101) | 101 | `3.0184e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l3_hot_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `3.8900e-01` | `4.1143e-01` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `l3_wet_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `l3_small_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `0.0000e+00` | `2.2170e-01` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `l3_large_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `4.3061e-01` | `4.5715e-01` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: i2elvis_crosscode_suite -->
```
