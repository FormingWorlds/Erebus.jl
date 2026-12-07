# Cross-Code Verification Against i2elvis_planet

## What this page checks

This page checks how `Erebus.jl` compares against independent reference models when pinned to the 2-D cylindrical disk geometry of `FormingWorlds/i2elvis_planet` (`spherical_metric = false`, `spherical_flow = false`, `gravity_mode = :poisson2d`) and when run in 3-D spherical geometry (`spherical_metric = true`, `spherical_flow = true`).
Here, validation means three independent checks.
First, 1-D cylindrical (`A/V = 2/R_p`) and 1-D spherical (`A/V = 3/R_p`) finite-volume solvers reproduce the exact analytical Bessel and spherical fundamental cooling eigenvalues.
Second, `Erebus.jl` rock-marker radiogenic heating rates and sticky-air surface temperatures match the runtime equations of `FormingWorlds/i2elvis_planet` ([Gerya and Yuen, 2007](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).
Third, paired 2-D `Erebus.jl` disk and 3-D sphere time-loop runs reproduce the radial temperature profiles, geometry temperature shifts, and cold-pressed porous outer shells of the 1-D cylindrical and spherical solvers, and paired 2-D disk suites compare directly against `FormingWorlds/i2elvis_planet` (`e2c84870`).
Without these checks, an unmatched chondritic bulk density factor, an inactive sticky-air ambient reset, or an omitted out-of-plane spherical conduction term would bias peak interior temperatures and porous lid thicknesses.

### What runs in continuous integration

- Live pull-request checks run the analytical cooling eigenvalue check, the $^{26}\text{Al}$ input-matching preflight check on live `SimulationState` markers, the binary `.prn` parser and run-directory generator self-tests, the `Nx = 33` 2-D disk and 3-D sphere conduction and Henke porous sintering runs, and `3` wrong-setting controls.
- Static pull-request checks verify the multi-baseline cross-code suite schema, configuration SHA-256 digest, attributed difference table, and physical ordering invariants over dry conduction, porous sintering, silicate melting, soft turbulence, and core-formation thresholds.

### The physics in brief

Two-dimensional Cartesian marker-in-cell planetesimal models represent an infinite cylinder whose surface-to-volume ratio is $A / V = 2 / R_p$, whereas a 3-D spherical planetesimal of radius $R_p$ has $A / V = 3 / R_p$ ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering); [Fleury et al., 2024](../reference/bibliography.md#Spherical-Geometry-in-2-D-Models)).
Because heat escapes `1.5` times faster per unit volume from a sphere than from a cylinder of the same radius, a 2-D cylindrical disk stays warmer and retains a thinner cold porous lid than a 3-D sphere at identical formation time ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).
Setting `geometry.spherical_metric = false` and `geometry.spherical_flow = false` pins `Erebus.jl` to the exact 2-D cylindrical disk PDEs solved by `FormingWorlds/i2elvis_planet` ([Golabek et al., 2014](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).
Enabling both flags restores 3-D spherical heat and flow balances on the 2-D grid.

### How the page is laid out

The page presents 4 validation cases, followed by structural differences between the two codes and the recorded validation tables.
The first case checks the analytical conductive cooling eigenvalue ratio between 2-D cylindrical and 3-D spherical bodies.
The second case checks $^{26}\text{Al}$ radiogenic heating equivalence, sticky-air boundary pinning, and binary `.prn` snapshot diagnostics for `FormingWorlds/i2elvis_planet`.
The third case checks live continuous-integration `Erebus.jl` 2-D disk and 3-D sphere runs (`Nx = 33`) in dry conduction and porous sintering ([Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering); `phi_init = 0.75`), together with `3` wrong-setting controls.
The fourth case checks the `30`-case multi-baseline 2-D cross-code suite (`Nx = 65, 101, 201`) comparing `Erebus.jl`, `FormingWorlds/i2elvis_planet` (`e2c84870`), and standalone 1-D cylindrical finite-volume solvers over dry conduction (`L0`), porous sintering (`L1`), silicate melting (`L2a`), parameterized magma-ocean convection (`L2b`), coupled porous melting (`L2c`), and active two-phase core formation (`L3`).

## Terms on this page

- Planetesimal radius $R_p$ and box width $L$, in m: outer rock radius (`10` km in the live CI case; `10`, `50`, and `100` km in the cross-code baselines) and square Cartesian domain side length.
- Thermal diffusivity $\kappa = k / (\rho c_p)$, in $\text{m}^2/\text{s}$: ratio of thermal conductivity $k$ [W/(m K)] to solid density $\rho$ [$\text{kg/m}^3$] times specific heat capacity $c_p$ [J/(kg K)].
- Bessel root $j_{0,1}$, dimensionless: first positive zero of the zeroth-order Bessel function $J_0$, equal to `2.404825557695773`.
- Formation time $t_{\text{form}}$, in Myr: accretion epoch after calcium-aluminium-rich inclusions (CAIs) with canonical ratio $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.25 \times 10^{-5}$ (`5.25e-5`).
- Porosity $\phi$ and cold-pressed memory $\phi_0$, dimensionless: void volume fraction initialized at `0.75` and compressed by self-gravity ([Güttler et al., 2009](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering); [Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)) before hot sintering above `700` K.
- Porous lid fraction $d_{\text{shell}}(\phi > 0.40) / R_p$, dimensionless: normalized outer shell thickness where radial porosity remains above `0.40`.
- Ambient temperature $T_{\text{space}}$, in K: surrounding disk or space temperature held at `290.0` K ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).

---

## Cylindrical disk versus spherical conductive cooling eigenvalues

**Why this check exists.**
This check fails if the 1-D cylindrical or 1-D spherical finite-volume reference solver misweights cell volumes or face areas, which would corrupt every 2-D disk and 3-D sphere benchmark comparison.

**What it tests.**
`verify_conductive_cooling_eigenvalues` initializes a radiogenically cold `10` km body (`ratio_al = 0`) with its exact fundamental radial eigenmode in cylindrical geometry ($T_0 + \Delta T_0 J_0(j_{0,1} r / R_p)$) and in spherical geometry ($T_0 + \Delta T_0 \sin(\pi r / R_p) / (\pi r / R_p)$), evolves `120` implicit steps of `2000` yr on `Nr = 160` radial shells, and measures the exponential decay rates of central excess temperature.

**How we know the right answer.**
Separation of variables on $\partial_t T = \kappa r^{1-d} \partial_r(r^{d-1}\partial_r T)$ with $T(R_p, t) = T_{\text{space}}$ gives exact exponential decay rates for dimension $d = 2$ (infinite cylinder) and $d = 3$ (sphere):

$$\lambda_{2\text{D}} = \kappa \left(\frac{j_{0,1}}{R_p}\right)^2, \qquad \lambda_{3\text{D}} = \kappa \left(\frac{\pi}{R_p}\right)^2, \qquad \frac{\lambda_{3\text{D}}}{\lambda_{2\text{D}}} = \frac{\pi^2}{j_{0,1}^2} \approx 1.70660$$

**Why it matters.**
A 3-D spherical planetesimal cools `1.707` times faster in its fundamental conductive mode than a 2-D cylindrical disk of the same radius, explaining the systematically lower peak temperatures and thicker preserved porous lids of 3-D bodies ([Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).

**How to read the plot.**
This case has no figure because it verifies two exact analytical decay eigenvalues and their ratio `1.70660` directly in continuous integration.

**Known limit.**
Backward-Euler time stepping introduces an $\mathcal{O}(\lambda \Delta t)$ temporal truncation shift below `0.6%` at $\Delta t = 2000$ yr.

!!! details "Test details"
    - Reference: closed-form Bessel $J_0(j_{0,1} r / R_p)$ and spherical $\sin(\pi r / R_p)/(\pi r / R_p)$ eigenmodes (`verify_conductive_cooling_eigenvalues` in `benchmarks/validation_i2elvis_crosscode.jl`).
    - Tolerance: cylindrical and spherical decay-rate relative errors at most `6.0e-3`; sphere-to-cylinder decay-rate ratio inside `rtol = 1.0e-2` of $\pi^2 / j_{0,1}^2$.
    - Test id: testset "1-D cylindrical vs spherical FV solver and cooling eigenvalue" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_i2elvis_crosscode.jl")'`.

---

## Radiogenic heating equivalence and binary snapshot contract with i2elvis_planet

**Why this check exists.**
This check fails if chondritic bulk-density weighting creates an unattributed $^{26}\text{Al}$ heating mismatch between `Erebus.jl` and `FormingWorlds/i2elvis_planet`, if `disk.enabled = false` disables sticky-air ambient temperature resets, or if binary `.prn` parsing misaligns marker records.

**What it tests.**
`preflight_erebus_marker_heating` builds live `Erebus.jl` simulation states for dry metal-free rock (`L0`) and immobilized metal-bearing rock (`L3` control with `Xfe_bulk = 0.20`), advances `2` steps at $t_{\text{form}} = 1.0$ Myr (`290.0` K ambient), and checks rock-marker adiabatic heating rate `hrtotalm / rhocptotalm` against `i2elvis_planet` (`5.80164e-11` K/s at $c_p = 1000$ J/(kg K)).
It also quantifies the native `Erebus.jl` heating ratio `1.0898` (`+8.98%`) before input matching and verifies exact byte-level round-trip parsing of little-endian x86_64 `.prn` snapshots (`232` scalar header bytes and `marknum + 1` marker records of `39` bytes each).

**How we know the right answer.**
In `FormingWorlds/i2elvis_planet`, specific $^{26}\text{Al}$ power at $(^{26}\text{Al}/^{27}\text{Al})_{\text{CAI}} = 5.25 \times 10^{-5}$ follows $Q_{\text{Al}}(t) = Q_0 \exp(-\lambda_{\text{Al}} t)$ with $\lambda_{\text{Al}} = 9.6673 \times 10^{-7}\ \text{yr}^{-1}$, giving `5.80164e-11` K/s at $t = 1.0$ Myr and $c_p = 1000$ J/(kg K).
In metal-free `Erebus.jl` runs, `calculate_radioactive_heating` concentrates lithophile $^{26}\text{Al}$ into a chondritic bulk reference density of `3555.26` $\text{kg/m}^3$ rather than pure silicate density `3300` $\text{kg/m}^3$; scaling `f_al` by $\rho_{\text{sil}} / \rho_{\text{bulk,CI}}$ matches `dT/dt` identically:

$$f_{\text{Al,matched}} = f_{\text{Al,raw}} \frac{\tau_{\text{Al}}}{\tau_{\text{denom}}} \frac{\rho_{\text{sil}}}{\rho_{\text{bulk,CI}}}$$

**Why it matters.**
Separating the `+8.98%` input-normalization shift from solver discretization differences prevents attributing a known parameter offset to numerical error during cross-code comparisons.

**How to read the plot.**
This case has no figure because it checks exact step-1 marker heating rates, sticky-air temperature pinning at `290.0` K, and binary `.prn` record byte lengths.

**Known limit.**
`FormingWorlds/i2elvis_planet` updates grid radiogenic heating after the thermal solve (a 1-step decay lag of `+0.29%` at $\Delta t = 2000$ yr) and adds $1.141 \times 10^{-11}$ W/kg of long-lived $^{40}\text{K}$, U, and Th (`~3.6` K adiabatic rise over `10` Myr).

!!! details "Test details"
    - Reference: closed-form `i2elvis_planet` decay power and binary `.prn` specification (`f_al_matched_i2elvis`, `preflight_erebus_marker_heating`, and `read_i2elvis_prn` in `benchmarks/validation_i2elvis_crosscode.jl`).
    - Tolerance: matched marker `dT/dt` relative difference at most `2.0e-3`; native unmatched ratio inside `atol = 1.5e-3` of `1.0898`; sticky-air marker mean inside `0.5` K of `290.0` K; exact `.prn` file byte size match.
    - Test id: testsets "26Al input matching and preflight marker equivalence" and "Clean-room binary .prn parser and i2elvis run-directory generator" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_i2elvis_crosscode.jl")'`.

---

## Pinned 2-D cylindrical disk versus 3-D spherical conduction and porous sintering

**Why this check exists.**
This check fails if `spherical_metric = false` leaves residual spherical heat sinks active, if `gravity_mode = :poisson2d` miscomputes interior self-gravity for cold pressing, or if porous conductivity and sintering drift between 2-D disk and 3-D spherical modes.

**What it tests.**
`evaluate_i2elvis_crosscode_benchmark` runs four `Nx = 33` simulations of a $R_p = 10$ km planetesimal formed at $t_{\text{form}} = 1.0$ Myr over `45` steps of `7500` yr (`0.3375` Myr duration, $L = 24$ km):
- pinned 2-D cylindrical disk (`spherical_metric = false`, `spherical_flow = false`, `gravity_mode = :poisson2d`) in dry conduction (`L0`) and with cold pressing and sintering ([Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)) at initial porosity `0.75` (`L1`);
- 3-D sphere (`spherical_metric = true`, `spherical_flow = true`, `gravity_mode = :enclosed_mass`) at the same `L0` and `L1` (`0.75`) settings;
- three wrong-setting controls (evaluating the 3-D sphere against the 2-D cylindrical disk reference, using unmatched `f_al` with `+8.98%` heating offset, and breaking sticky-air temperature pinning).

**How we know the right answer.**
`compute_ci_1d_references` solves the same `45` backward-Euler steps of `7500` yr on `Nr = 160` concentric cylindrical shells (`spherical = false`) and spherical shells (`spherical = true`) with identical matched $^{26}\text{Al}$ decay, hydrostatic pressure $P(r) = \frac{2}{3}\pi G \rho^2 (R_p^2 - r^2)$, cold pressing ([Güttler et al., 2009](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)), and hot sintering ([Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering)).
At `0.3375` Myr after formation (`~1` thermal diffusion time of a `10` km sphere), the 2-D cylindrical disk centre is `26` K warmer than the 3-D sphere in `L0`, exceeding the `11.0` K acceptance tolerance by more than a factor of `2`.

**Why it matters.**
Confirming that one codebase reproduces both the 2-D cylindrical disk limit of `i2elvis_planet` and the 3-D spherical limit on the same mesh isolates genuine 2-D versus 3-D geometry physics from code-to-code implementation differences.

**How to read the plot.**
This live CI case reports its 12 quantitative metrics in the validation record table below.

**Known limit.**
Under `gravity_mode = :poisson2d` with `porosity.model = :none`, initial pre-step marker pressure uses prefactor `1.0` before step-1 Stokes-Darcy overwrite, whereas `porosity.model = :henke2012` initializes cold-pressed porosity with the exact `2/3` cylindrical/spherical hydrostatic profile at setup.

!!! details "Test details"
    - Reference: standalone 1-D cylindrical and 1-D spherical finite-volume solvers (`solve_planetesimal_1d` in `benchmarks/validation_i2elvis_crosscode.jl`).
    - Tolerance: central temperatures inside `11.0` K of 1-D references; radial profile RMSE at most `11.0` K; 2-D minus 3-D central temperature shift inside `9.0` K of 1-D; porous shell fraction $d_{\text{shell}}(\phi > 0.40)/R_p$ inside `0.10`; discrete thermal LSE residual at most `1.0e-8`.
    - Test id: testset "Live CI benchmark, 3-class discrimination guards, and CLI wiring" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/i2elvis_crosscode.toml`.

---

## Multi-baseline 2-D cross-code suite for conduction, sintering, melting, and core formation

**Why this check exists.**
This check fails if radial temperature profiles fail to converge toward `FormingWorlds/i2elvis_planet` under grid refinement (`Nx = 65, 101, 201`), if cold-pressed porous lid depths diverge with planetesimal radius or accretion time, if soft-turbulence conductivity fails to buffer magma-ocean temperatures near rheological disaggregation, or if active 2-D Fe-FeS core radii disagree with sticky-air 1-D cylindrical conservation balances.

**What it tests.**
`i2elvis_crosscode_suite.toml` records `30` paired 2-D cylindrical disk comparisons (`54` metrics) over `5` planetesimal baselines: `Hot` ($R_p = 50$ km, $t_{\text{form}} = 1.0$ Myr), `Wet` ($50$ km, $2.5$ Myr), `Small` ($10$ km, $1.0$ Myr), `Large` ($100$ km, $1.0$ Myr), and `Hot05` ($50$ km, $0.5$ Myr).
The suite steps up `6` progressive physics rungs on $L = 4 R_p$ domains (`surface_temperature = :sticky_air`, $\Delta t = 2000$ yr, plus a $\Delta t = 1000$ yr step-halving run, an `Nx = 65, 101, 201` mesh triplet, a `heatdif = 0` subgrid-diffusion toggle, and a $\phi_{\text{init}} = 0.40$ porosity sensitivity run):
- dry silicate conduction (`L0`, $c_p = 1000$ J/(kg K));
- cold pressing and hot sintering at initial porosity `0.75` and `0.40` (`L1`, [Henke et al., 2012](../reference/bibliography.md#Porosity-Cold-Pressing-and-Sintering));
- batch silicate melting with latent heat $L_{\text{melt}} = 4.0 \times 10^5$ J/kg (`L2a`, $T_{\text{sol}} = 1416.19$ K, $T_{\text{liq}} = 1973.0$ K);
- parameterized magma-ocean soft-turbulence conductivity above $F = 0.40$ (`L2b`, [Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology));
- coupled porous sintering and silicate melting (`L2c`);
- active two-phase Fe-FeS percolation and hindered droplet settling at bulk metal volume fraction `0.20` (`L3`, [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).

**How we know the right answer.**
Every `Erebus.jl` run (`spherical_metric = false`, `spherical_flow = false`, `gravity_mode = :poisson2d`) executes alongside an isolated `FormingWorlds/i2elvis_planet` (`e2c84870`) binary marker-in-cell simulation (`in2mart` and `i2mart`) initialized with matched material constants and alongside `solve_planetesimal_1d` (`Nr = 200` cylindrical shells).
On `Hot` `L0`, radial temperature profile RMSE between `Erebus.jl` and `i2elvis_planet` decreases monotonically from `41.25` K at `Nx = 65` to `29.33` K at `Nx = 101` and `16.37` K at `Nx = 201`.
On `Hot` `L1` at `Nx = 201`, the normalized cold-pressed lid thickness $d_{\text{shell}}(\phi > 0.40)/R_p$ matches between `Erebus.jl` (`0.02692`) and `i2elvis_planet` (`0.02668`) within `0.00024` (`12` m on a `50` km body).
On `Hot05` `L2b`, enabling soft-turbulence conductivity in `Erebus.jl` buffers peak magma-ocean temperature at `1694.2` K ($F_{\max} = 0.499$), matching resolved Stokes magma-ocean convection in `i2elvis_planet` (`1688.1` K, $F_{\max} = 0.488$) within `6.1` K.

**Why it matters.**
Direct paired execution against `i2elvis_planet` demonstrates that `Erebus.jl` reproduces published 2-D marker-in-cell thermal, porous-lid, and magma-ocean benchmarks while extending the model to active two-phase metallic core segregation.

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
In the first figure, Panel (a, left) plots radial temperature $T(r/R_p)$ on `Hot` (`50` km, `1.0` Myr), showing `Erebus.jl` lines tracking `i2elvis_planet` open symbols in both dry `L0` and porous-blanketed `L1`.
Panel (b, middle) plots radial porosity $\phi(r/R_p)$ in `L1`: both codes align along the steep outer porous-lid wall at $r / R_p > 0.88$, whereas `i2elvis_planet` open markers plateau at $\phi \approx 0.23$ to `0.50` in the hot interior because `float32` cold-pressing roundoff freezes individual markers during sintering (`D-6`).
Panel (c, right) plots central temperature $T_c(t)$ on `Small` (`10` km, `1.0` Myr), where both 2-D disk codes track the 1-D cylinder curve (`A/V = 2/R_p`) above the faster-cooling 1-D sphere dashed curve (`A/V = 3/R_p`).
In the second figure, Panel (a, left) plots `Erebus.jl` peak temperatures against `i2elvis_planet` along the `1:1` dashed line, isolating the `+158.6` K unmatched $^{26}\text{Al}$ shift (`D-1`, amber cross), the `10` km porous-blanket staggering shift (`D-10`, green square below the line), and the `L2a` `Hot05` super-liquidus Stokes convection shift (`D-11`, orange triangle above the line).
Panel (b, middle) shows `L2b` soft turbulence collapsing the `121.5` K `L2a` `Hot05` gap down to `6.1` K between `Erebus.jl`, 1-D cylindrical FV, and `i2elvis_planet`.
Panel (c, right) compares active segregated core cross-section fraction $(R_c / R_p)^2$ in `Erebus.jl` and sticky-air 1-D cylindrical FV (`0.120` vs `0.144` on `Hot`; `0.170` vs `0.191` on `Large`; `0.0` on `Small` and `Wet`) against the broader passive $T_{\max} \ge 1273$ K and $F_{\max} \ge 0.40$ isotherm fractions diagnosed in `i2elvis_planet` (`D-9`).

**Known limit.**
In 2-D sticky-air simulations on $L = 4 R_p$ grids, bilinear marker-to-node conductivity interpolation blends outer rock markers with sticky-air markers ($k_{\text{air}} = 3000$ W/(m K)) within an outer rim of width `1.5` $\Delta x$ (`0.06` $R_p$ at `Nx = 101`, halving to `0.03` $R_p$ at `Nx = 201`).
Accounting for this `1.5` $\Delta x$ sticky-air stencil overlap in `solve_planetesimal_1d` brings 1-D and 2-D `L3` metallic core radii within `0.033` $R_p$ for all `4` baselines.

!!! details "Test details"
    - Reference: `FormingWorlds/i2elvis_planet` (`e2c84870`) paired 2-D runs and `solve_planetesimal_1d` (`Nr = 200` cylindrical shells) in `benchmarks/validation_i2elvis_crosscode.jl`.
    - Tolerance:
        - `L0` dry conduction: $|T_{\text{peak}}|$ difference at most `20.0` K; radial profile RMSE at most `20.0` K at `Nx = 201`, `40.0` K at canonical `Nx = 101`, and `50.0` K at `Nx = 65` or `heatdif = 0`;
        - `L1` porous sintering: $|T_{\text{peak}}|$ difference at most `30.0` K (`50` and `100` km bodies); porous lid fraction differences at most `0.035` at `Nx = 201`, `0.06` at `Nx = 101`, and `0.075` on `Small` (`10` km);
        - `L2a`, `L2b`, `L2c` melting and soft turbulence: melt-fraction difference at most `0.08`; `L2a` $|T_{\text{peak}}|$ difference against `i2elvis_planet` at most `40.0` K (and against 1-D cylindrical FV at most `25.0` K for `Hot05` and `Wet`); `L2b` magma-ocean plateau difference at most `45.0` K; `L2c` 1-D $|T_{\text{peak}}|$ difference at most `25.0` K (`Hot`, `Wet`, `Large`) and `Small` lid differences at most `0.075`;
        - `L3` active core formation: normalized 2-D core radius $R_c / R_p$ inside `atol = 0.08` of the sticky-air 1-D cylindrical reference, with `Hot` exceeding `Wet` by more than `0.15`.
    - Test id: testset "Static Habrok suite record validator and synthetic round-trip export" in `test/test_validation_i2elvis_crosscode.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/i2elvis_crosscode_suite.toml`.

---

## Pre-identified structural differences between Erebus.jl and i2elvis_planet

When comparing `Erebus.jl` directly against `FormingWorlds/i2elvis_planet` (`e2c84870`), twelve structural differences between the two implementations are tracked in `[[attributed_differences]]` rather than absorbed into wider tolerances:

| ID | Subsystem | Implementation difference |
|---|---|---|
| `D-1` | $^{26}\text{Al}$ density weighting | Metal-free `Erebus.jl` weights $^{26}\text{Al}$ by chondritic bulk density (`3555.26` $\text{kg/m}^3$, `+8.98%` at $\rho_s = 3300\ \text{kg/m}^3$); matching `f_al`, `E_al`, and `t_half_al` removes this `+158.6` K offset to `0.00%`. |
| `D-2` | Heating clock and long-lived isotopes | `i2elvis_planet` updates grid radiogenic heating after the thermal step (`+0.29%` at $\Delta t = 2000$ yr) and includes $1.141 \times 10^{-11}$ W/kg of long-lived $^{40}\text{K}$, U, and Th (`+3.40` K at $\Delta t = 1000$ yr). |
| `D-3` | Thermal grid staggering | `i2elvis_planet` solves temperature on basic nodes with separately interpolated $\rho \cdot c_p$, whereas `Erebus.jl` solves on cell centres with conservatively interpolated $\rho c_p$ (RMSE drops from `41.25` K at `Nx = 65` to `16.37` K at `Nx = 201`). |
| `D-4` | Sticky-air subgrid relaxation | `i2elvis_planet` applies subgrid marker relaxation to sticky-air markers before ambient reset, whereas `Erebus.jl` restricts subgrid relaxation to rock markers (`-0.13` K interior peak shift when `dsubgridt = 0`). |
| `D-5` | Exterior 2-D Poisson boundary | `i2elvis_planet` prescribes $\Phi = -g_{\text{surf}} R_p^2 / r$ outside $R_p$, whereas `Erebus.jl` sets $\Phi = 0$ on box walls; both yield identical interior gravity $g(r) = \frac{4}{3}\pi G \rho r$ (`-1.26` K against 1-D cylindrical FV). |
| `D-6` | Henke cold pressing and sintering | `i2elvis_planet` restricts cold pressing to $T < 700$ K and stores `float32` marker porosity during explicit-Euler sintering, whereas `Erebus.jl` retains monotonic `Float64` $\phi_0$ memory with sub-stepped backward Euler. |
| `D-7` | Perple\_X table and porous density | Silicate melting in `i2elvis_planet` (`densimod = 2`) reads a Perple\_X mantle table ($\bar{c}_p \approx 1191.6$ J/(kg K); [Herzberg et al., 2000](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Hirschmann, 2000](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks); [Wade and Wood, 2005](../reference/bibliography.md#Cross-Code-Marker-in-Cell-and-Silicate-Solidus-Benchmarks)) that overwrites marker density without $(1 - \phi)$. |
| `D-8` | Soft-turbulence transition ramp | Above $F = 0.40$, both codes scale effective magma-ocean conductivity with $(\eta_{\text{num}} / \eta_{\text{fluid}})^{1/2}$ ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)), agreeing within `6.1` K on `Hot05`. |
| `D-9` | Core differentiation model | `Erebus.jl` transports molten Fe-FeS by porous percolation and Stokes droplet settling, whereas `i2elvis_planet` diagnoses differentiation thresholds from peak marker temperatures ($T_{\max} \ge 1273.15$ K and $F_{\max} \ge 0.40$; [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)). |
| `D-10` | Small-body porous blanket staggering | On $R_p = 10$ km (`25` cells per radius at `Nx = 101`), arithmetic sticky-air conductivity mixing across the `2`-cell porous blanket and residual `float32` interior porosity in `i2elvis_planet` shift $T_{\text{peak}}$ while porous lid thicknesses agree within `0.059`. |
| `D-11` | Super-liquidus Stokes melt buoyancy | Without parameterized $k_{\text{eff}}(Ra)$ in `L2a`, `i2elvis_planet` still resolves explicit Stokes thermal convection of molten silicates ($\alpha \rho_0 = 6.0 \times 10^{-5}\ \text{K}^{-1}$, `-121.5` K on `Hot05`); enabling soft turbulence in `L2b` aligns both codes within `6.1` K. |
| `D-12` | Low-temperature Perple\_X Debye $c_p$ | Below `706` K on sub-solidus `Wet` (`2.5` Myr), the Perple\_X `mars_mantle` table in `i2elvis_planet` uses Debye heat capacities of `1030.5` to `1103.0` J/(kg K) (`+49.3` K relative to solidus-matched constant $c_p = 1191.6$ J/(kg K)). |

---

## Recorded validation metrics

```@raw html
<!-- VALIDATION_RECORD_START: i2elvis_crosscode -->
```

**Validation record**: `benchmarks/records/i2elvis_crosscode.toml` (Source commit `b9cdcdb1`, config SHA-256 `dfff813256e4`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Relative difference between step-1 rock-marker adiabatic 26Al heating rate and i2elvis_planet formula | 33 | `3.4172e-05` | `0.0000e+00` | `<= 5.00e-03` | dimensionless | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Maximum sticky-air marker temperature drift from ambient T_space = 290 K across CI runs (Nx=33) | 33 | `3.3995e-01` | `0.0000e+00` | `<= 2.00e+00` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Final central rock temperature in pinned 2-D cylindrical disk L0 run against 1-D cylindrical FV reference (Nx=33) | 33 | `7.9194e+02` | `7.9552e+02` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Radial temperature profile RMSE in pinned 2-D cylindrical disk L0 run against 1-D cylindrical FV reference (Nx=33) | 33 | `3.0153e+00` | `0.0000e+00` | `<= 1.10e+01` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Final central rock temperature in 3-D spherical L0 run against 1-D spherical FV reference (Nx=33) | 33 | `7.6957e+02` | `7.7182e+02` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Radial temperature profile RMSE in 3-D spherical L0 run against 1-D spherical FV reference (Nx=33) | 33 | `1.9162e+00` | `0.0000e+00` | `<= 1.10e+01` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Central temperature excess of 2-D cylindrical disk over 3-D sphere at R_p = 10 km against 1-D FV difference (Nx=33) | 33 | `2.2370e+01` | `2.3700e+01` | `atol=9.00e+00, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Final central rock temperature in pinned 2-D cylindrical disk L1 porous run (phi_init = 0.75) against 1-D cylindrical FV (Nx=33) | 33 | `8.1723e+02` | `8.1723e+02` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Normalized porous outer shell fraction (phi > 0.40) in pinned 2-D cylindrical disk L1 run against 1-D cylindrical FV (Nx=33) | 33 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Final central rock temperature in 3-D spherical L1 porous run (phi_init = 0.75) against 1-D spherical FV (Nx=33) | 33 | `8.1723e+02` | `8.1723e+02` | `atol=1.10e+01, rtol=0.00e+00` | K | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Normalized porous outer shell fraction (phi > 0.40) in 3-D spherical L1 run against 1-D spherical FV (Nx=33) | 33 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `disk_vs_sphere_r10_t1.0_phi0.75` | Maximum normalized discrete residual of the thermal linear system across CI runs (Nx=33) | 33 | `8.0084e-16` | `0.0000e+00` | `<= 1.00e-08` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: i2elvis_crosscode -->
```

```@raw html
<!-- VALIDATION_RECORD_START: i2elvis_crosscode_suite -->
```

**Validation record**: `benchmarks/records/i2elvis_crosscode_suite.toml` (Source commit `b9cdcdb1`, config SHA-256 `4c3bcfe38280`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `l0_hot_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=101) | 101 | `5.9810e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `2.9328e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_wet_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=101) | 101 | `2.2235e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_wet_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `6.7019e+00` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_small_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=101) | 101 | `1.1651e+01` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_small_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `1.7925e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_large_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=101) | 101 | `6.3325e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_large_nx101` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `3.7432e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_hot_nx65` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=65) | 65 | `5.4453e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_nx65` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=65) | 65 | `4.1249e+01` | `0.0000e+00` | `<= 5.00e+01` | K | **PASS** |
| `l0_hot_nx201` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=201) | 201 | `6.2055e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_nx201` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=201) | 201 | `1.6370e+01` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_dt1000` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=101) | 101 | `3.3991e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_dt1000` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `2.7020e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l0_hot_noheatdif` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L0 dry conduction (Nx=101) | 101 | `5.8956e+00` | `0.0000e+00` | `<= 2.00e+01` | K | **PASS** |
| `l0_hot_noheatdif` | Radial temperature profile RMSE between Erebus-M and i2elvis_planet at target epoch in L0 (Nx=101) | 101 | `4.5382e+01` | `0.0000e+00` | `<= 5.00e+01` | K | **PASS** |
| `l1_hot_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L1 Henke porous sintering (Nx=101) | 101 | `7.0919e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_hot_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `1.4315e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_hot_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `1.0021e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_wet_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L1 Henke porous sintering (Nx=101) | 101 | `2.2949e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_wet_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against 1D-Cyl-FV at the 700 K grazing threshold in L1 (Nx=101) | 101 | `7.7217e-03` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_wet_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `4.7534e-03` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_small_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `5.8989e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l1_small_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `3.0816e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l1_large_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L1 Henke porous sintering (Nx=101) | 101 | `6.2717e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_large_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `1.1687e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_large_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `3.9504e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l1_hot_nx201` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L1 Henke porous sintering (Nx=201) | 201 | `6.6588e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_hot_nx201` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L1 (Nx=201) | 201 | `2.3928e-04` | `0.0000e+00` | `<= 3.50e-02` | dimensionless | **PASS** |
| `l1_hot_nx201` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=201) | 201 | `1.1910e-02` | `0.0000e+00` | `<= 3.50e-02` | dimensionless | **PASS** |
| `l1_hot_phi040` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L1 Henke porous sintering (Nx=101) | 101 | `5.9396e+00` | `0.0000e+00` | `<= 3.00e+01` | K | **PASS** |
| `l1_hot_phi040` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L1 (Nx=101) | 101 | `2.3721e-02` | `0.0000e+00` | `<= 6.00e-02` | dimensionless | **PASS** |
| `l2a_hot05_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2a silicate melting (Nx=101) | 101 | `5.0738e-02` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2a_hot05_nx101` | Absolute peak silicate melt-fraction difference |F_max(Erebus-M) - F_max(i2elvis)| in L2a (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_hot_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L2a silicate melting (Nx=101) | 101 | `3.8392e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2a_hot_nx101` | Absolute peak silicate melt-fraction difference |F_max(Erebus-M) - F_max(i2elvis)| in L2a (Nx=101) | 101 | `6.8949e-02` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_wet_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2a silicate melting (Nx=101) | 101 | `9.0303e-02` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2a_wet_nx101` | Absolute peak silicate melt-fraction difference |F_max(Erebus-M) - F_max(i2elvis)| in L2a (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_small_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L2a silicate melting (Nx=101) | 101 | `2.4588e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2a_small_nx101` | Absolute peak silicate melt-fraction difference |F_max(Erebus-M) - F_max(i2elvis)| in L2a (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2a_large_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(i2elvis)| in L2a silicate melting (Nx=101) | 101 | `3.8681e+01` | `0.0000e+00` | `<= 4.00e+01` | K | **PASS** |
| `l2a_large_nx101` | Absolute peak silicate melt-fraction difference |F_max(Erebus-M) - F_max(i2elvis)| in L2a (Nx=101) | 101 | `6.9468e-02` | `0.0000e+00` | `<= 8.00e-02` | dimensionless | **PASS** |
| `l2b_hot05_nx101` | Absolute magma-ocean plateau temperature difference |T_plat(Erebus-M) - T_plat(i2elvis)| in L2b soft turbulence (Nx=101) | 101 | `6.1063e+00` | `0.0000e+00` | `<= 4.50e+01` | K | **PASS** |
| `l2b_hot_nx101` | Absolute magma-ocean plateau temperature difference |T_plat(Erebus-M) - T_plat(i2elvis)| in L2b soft turbulence (Nx=101) | 101 | `1.8076e+01` | `0.0000e+00` | `<= 4.50e+01` | K | **PASS** |
| `l2b_large_nx101` | Absolute magma-ocean plateau temperature difference |T_plat(Erebus-M) - T_plat(i2elvis)| in L2b soft turbulence (Nx=101) | 101 | `2.9954e+01` | `0.0000e+00` | `<= 4.50e+01` | K | **PASS** |
| `l2c_hot_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2c coupled porous melting (Nx=101) | 101 | `7.1511e-03` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2c_wet_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2c coupled porous melting (Nx=101) | 101 | `3.9733e-07` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l2c_small_nx101` | Absolute difference in normalized cold-pressed lid thickness d_shell(phi > 0.40)/R_p against i2elvis_planet in L2c (Nx=101) | 101 | `1.7457e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l2c_small_nx101` | Absolute difference in normalized unsintered lid thickness d_shell(dphi_sint < 1e-3)/R_p against i2elvis_planet in L2c (Nx=101) | 101 | `3.3598e-02` | `0.0000e+00` | `<= 7.50e-02` | dimensionless | **PASS** |
| `l2c_large_nx101` | Absolute peak interior temperature difference |T_peak(Erebus-M) - T_peak(1D-Cyl-FV)| in L2c coupled porous melting (Nx=101) | 101 | `2.2445e-06` | `0.0000e+00` | `<= 2.50e+01` | K | **PASS** |
| `l3_hot_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `3.4674e-01` | `3.7887e-01` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `l3_wet_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `l3_small_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `0.0000e+00` | `0.0000e+00` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `l3_large_nx101` | Normalized 2-D metallic core radius R_core / R_p in Erebus L3 active segregation against 1-D cylindrical FV (Nx=101) | 101 | `4.1249e-01` | `4.3724e-01` | `atol=8.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: i2elvis_crosscode_suite -->
```
