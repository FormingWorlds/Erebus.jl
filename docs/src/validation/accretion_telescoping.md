# Progressive Accretion, Domain Telescoping, and Cold Outer Layer

## What this page checks

This page checks progressive planetesimal and embryo accretion, resolution-preserving Cartesian domain telescoping, impact-energy burial, and cold-lid survival in `Erebus.jl`.
Here, validation combines 3 independent checks.
First, zero-dimensional accretion rates, shell increments, impact heating, and domain-telescoping remaps match exact closed-form formulas.
Second, 2-D `Erebus.jl` runs match a standalone 1-D spherical finite-volume solver on a dynamically growing shell mesh.
Third, early Stage-1 radial temperature profiles and ice-melting timing match Case `#051` of [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport).
Without these checks, target clamping could add phantom planet mass, box doubling could drop outer shells or jump sticky-air temperatures, or instant formation could erase the cold lid.

### What runs in continuous integration

- Live pull-request checks execute the zero-dimensional benchmarks, the `Nx = 33` to `65` telescoped cold-lid run, the midpoint checkpoint restart, the embryo impact-burial test, the 5-element coupled run, and `6` wrong-setting controls.
- Static pull-request checks verify the stored 16-case suite record across `0`, `1`, and `2` telescoping doublings, `Nx = 33, 65, 129` grid refinement, half-step convergence, accretion-duration sweeps, and 2-D versus 3-D geometry.

### The physics in brief

Planetesimals and planetary embryos do not form instantaneously at their final radii ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).
Seeds instead grow by mutual collisions with Safronov gravitational focusing ([Safronov, 1972](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Chambers, 2006](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)) and aerodynamic pebble capture ([Ormel and Klahr, 2010](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lambrechts and Johansen, 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); see [Planetesimal Accretion Mechanics](../explanations/accretion_mechanics.md)).
When accretion spans `1` to `3` half-lives of $^{26}$Al (`0.717` Myr), early-formed inner shells heat past `773` K and dehydrate serpentine, whereas late-accreted outer shells arrive cold after $^{26}$Al decay ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
That timing produces a 3-zone chondritic body: an inner dry core of anhydrous olivine, an intermediate hydrated serpentine mantle above `273` K, and a primitive unmelted cold lid ($T_{\max} < 273$ K, $X_W = 0$; [Wakita and Sekiya, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
In larger planetary embryos ($R_p \gtrsim 150$ km), gravitational binding energy buried by accreting impactors heats outer shells quadratically with radius and creates an inverted temperature profile ([Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
To resolve both a `15` km seed and a `45` km or `380` km final body at fixed grid spacing $\Delta x$, domain telescoping doubles the box width and cell count (`Nx` to `2 Nx - 1`) whenever the projected radius exceeds a threshold fraction of the box half-width (see [Telescoping Domain Dynamics](../explanations/telescoping_domain.md)).

### How the page is laid out

The page presents 4 validation cases, followed by what the model leaves out and all recorded values.
The first case checks zero-dimensional accretion kinematics, pebble transition masses, impact heating, and 2-level telescoping invariants.
The second case checks the `Nx = 33` to `65` telescoped icy planetesimal run, multi-level telescoping parity, and `Nx = 33, 65, 129` grid refinement against the 1-D growing-sphere solver.
The third case checks the accretion-duration regime sweep, the Stage-1 comparison with [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) Case `#051`, and embryo impact-energy burial.
The fourth case checks midpoint checkpoint-restart parity through telescoping and `DTmax` step cuts, coupled 5-element (`Fe, H, C, N, S`) conservation, and `6` wrong-setting controls.
Each case gives, in order: why the check exists, what it tests, how we know the right answer, why it matters, how to read the plot, any known limit, and a collapsed box with the test details.

## Terms on this page

- Seed radius $R_0$ and target radius $R_f$, in m: initial planetesimal radius (`15` km in the icy case, `150` km in the embryo case) and final accreted radius (`45` km or `380` km).
- Box widths $L_{\text{init}}$ and $L_{\text{final}}$, in m: initial square domain width (`66` km at `Nx = 33`) and expanded width (`132` km at `Nx = 65`) at fixed spacing $\Delta x = 2062.5$ m.
- Accretion onset $t_{\text{start}}$ and duration $\Delta t_{\text{acc}}$, in Myr: start time after calcium-aluminium-rich inclusions (CAIs) and duration of active mass addition.
- Accreted porosity $\phi_{\text{acc}}$ and bulk density $\rho_{\text{bulk}}$, dimensionless and in $\text{kg/m}^3$: pore-ice volume fraction (`0.55` in the icy case) and bulk mixture density $(1 - \phi_{\text{acc}})\rho_s + \phi_{\text{acc}}\rho_f$ (`2035` $\text{kg/m}^3$).
- Wet silicate fraction $X_W$, dimensionless: molar fraction of hydrated serpentine among silicate grains (`0` in the dry core and cold lid, near `1` in the hydrated mantle).
- Dry-core radius $r_{\text{dry}}$, hydration radius $r_{\text{hyd}}$, and cold-lid thickness $\Delta r_{\text{lid}}$, in m: sub-cell interpolated inner dehydration radius ($X_W = 0.5$ at $T_{\max} \ge 740$ K), outer hydration radius, and unmelted outer shell thickness $R_f - r_{\text{hyd}}$.
- Impact heat retention $h_{\text{impact}}$ (dimensionless) and approach speed $v_\infty$ (in m/s): fraction of impactor specific kinetic energy $G M / R + \frac{1}{2} v_\infty^2$ retained as heat in the newly accreted shell (`0.40` in the embryo case), for gravitational constant $G$ (in $\text{m}^3/(\text{kg s}^2)$) and body mass $M$ (in kg).
- Safronov parameter $\Theta$, dimensionless: gravitational-focusing ratio $G M / (R \sigma_v^2)$ for planetesimal swarm velocity dispersion $\sigma_v$ [m/s].
- Step-change cap `DTmax` (in K) and `JLD2` checkpoints: maximum allowed single-step temperature change before adaptive step cutting, and binary Julia checkpoint files used to save and resume simulation state.
- Telescoping level, dimensionless integer: number of factor-of-`2` box doublings executed from the initial box (`0`, `1`, or `2` in the validation suite).

## Shared test set-up

Two baseline configurations anchor the 2-D tests below: a protracted `15` to `45` km icy planetesimal (`Nx = 33` to `65`, $\Delta x = 2062.5$ m) heated by $^{26}$Al, and a rapid `150` to `380` km dry planetary embryo heated solely by impact burial (`h_impact = 0.40`).
Expand the box below for all physical constants, boundary settings, and phase-change parameters.

!!! details "Test set-up for the accreting icy planetesimal and embryo cases"
    - The live CI icy case (`accreting_icy_r15to45_t0.75to2.95_phi0.55`) starts at $R_0 = 15$ km inside $L_{\text{init}} = 66$ km (`Nx = 33`, $\Delta x = 2062.5$ m) and expands once at `r_threshold_fraction = 0.70` to $L_{\text{final}} = 132$ km (`Nx = 65`).
    - It grows linearly in radius (`mode = :linear_radius`) to $R_f = 45$ km from $t_{\text{start}} = 0.75$ Myr over $\Delta t_{\text{acc}} = 2.20$ Myr, then cools for `0.20` Myr (`60` steps of `40000` yr to `3.15` Myr) at `T_ambient = 70` K (`surface_temperature = :sticky_air`).
    - Accreted material uses pore-ice fraction $\phi_{\text{acc}} = 0.55$ (`W/R = 0.37`), rock density `3300` $\text{kg/m}^3$, ice/water density `1000` $\text{kg/m}^3$, bulk density `2035` $\text{kg/m}^3$, rock conductivity `2.0` W/(m K), water conductivity `0.56` W/(m K), and $^{26}\text{Al}/^{27}\text{Al} = 5.25 \times 10^{-5}$ (`porosity.model = :none`).
    - Phase transitions include `273` K pore-ice fusion (`dT_ice = 8` K, $L_f = 333.55$ kJ/kg), mode-`9` exothermic serpentinization above `281` K ($\Delta H = 57552$ J/mol, $\tau_{\text{rxn}} = 25000$ yr), and univariant antigorite dehydration near `773` K (`dT_dehydration = 15` K).
    - The rapid dry embryo case grows from $R_0 = 150$ km to $R_f = 380$ km in `10` steps of `1000` yr (`L_init = 560` km to `1120` km, `h_impact = 0.40`, $v_\infty = 0$ m/s, `hr_al = false`, `T_ambient = 150` K, $\rho = 3300$ $\text{kg/m}^3$, $c_p = 1000$ J/(kg K)).

---

## Zero-dimensional accretion laws, pebble transitions, and telescoping invariants

**Why this check exists.**
This check fails if small mass steps suffer floating-point cancellation in $\Delta R$, if Safronov focusing or custom `yearlength` clocks misintegrate growth, or if domain telescoping alters $\Delta x$, marker radii, or 5-element inventories.

**What it tests.**
Five zero-dimensional and geometric checks in `evaluate_zero_d_accretion_benchmarks` verify the accretion and telescoping primitives before full time-loop coupling:

- cancellation-free 3-D spherical shell thickness $\Delta R(R, \Delta M, \rho_{\text{bulk}})$ over $10^{-10} \le \Delta M / M \le 10^3$;
- multi-step window integration for `:constant_rate`, `:linear_radius`, `:exponential`, custom `yearlength = 3.0e7` s, and Safronov collisional growth in weak, intermediate, and runaway focusing;
- Bondi-to-Hill transition mass $M_{\text{trans}}$, pebble onset mass $M_{\text{onset}}$, pebble isolation mass $M_{\text{iso}}$, `:multistage` $C^1$ smoothstep slope continuity, and post-dispersal pebble shutoff;
- specific impact heating $\Delta T_{\text{imp}}$ for $50 \le R \le 400$ km with nonzero $v_\infty$;
- 1-level and 2-level `telescope_domain!` doublings (`Nx = 17` to `33` to `65`) on a hydrous iron-bearing planetesimal carrying `Fe, H, C, N, S`.

**How we know the right answer.**
256-bit `BigFloat` arithmetic fixes the exact spherical shell thickness $\Delta R = R[(1 + 3\Delta M / (4\pi \rho_{\text{bulk}} R^3))^{1/3} - 1]$.
At constant swarm surface density $\Sigma_{\text{pl}}$ (in $\text{kg/m}^2$), Keplerian orbital frequency $\Omega_K$ (in $\text{s}^{-1}$), and velocity dispersion $\sigma_v$ (in m/s), the Safronov ODE $\dot{R} = a(1 + c R^2)$ with $a = \Sigma_{\text{pl}}\Omega_K / (4\rho_{\text{bulk}})$ and $c = 8\pi G \rho_{\text{bulk}} / (3\sigma_v^2)$ integrates in closed form ([Safronov, 1972](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Chambers, 2006](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$R(t) = \frac{1}{\sqrt{c}}\tan\!\left(\arctan(\sqrt{c}\,R_0) + a\sqrt{c}\,(t - t_0)\right)$$

Published aerodynamic scaling laws fix $M_{\text{trans}} = v_{\text{hw}}^3 / (\sqrt{3} G \Omega_K)$, $M_{\text{onset}} = f_{\text{onset}} v_{\text{hw}}^3 \text{St} / (G \Omega_K)$, and $M_{\text{iso}} = f_{\text{iso}} M_\star (c_s / v_K)^3$ for gas-pebble headwind speed $v_{\text{hw}}$ [m/s], dimensionless Stokes number $\text{St}$, stellar mass $M_\star$ [kg], sound speed $c_s$ [m/s], orbital speed $v_K$ [m/s], and order-unity prefactors $f_{\text{onset}}, f_{\text{iso}}$ ([Lambrechts and Johansen, 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Visser and Ormel, 2016](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Lambrechts et al., 2014](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Bitsch et al., 2018](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).
In domain telescoping, shifting every marker by $(L_{\text{new}} - L_{\text{old}})/2$ preserves radial distance $r_m$ from the planetesimal centre and grid spacing $\Delta x = L / (N_x - 1)$ identically.

**Why it matters.**
Exact shell-mass and radius integration prevents cumulative volume drift over hundreds of steps, while exact marker preservation during box doubling avoids artificial compositional jumps.

**How to read the plot.**
This case has no figure: each check compares one computed scalar against its exact closed-form value or conservation invariant, with tolerances listed in the Test details box.

**Known limit.**
The closed-form $\tan(\dots)$ Safronov trajectory holds for constant $\Sigma_{\text{pl}}$ and $\sigma_v$ before runaway blow-up ($\arctan(\sqrt{c}\,R_0) + a\sqrt{c}\,\Delta t < \pi / 2$).

!!! details "Test details"
    - Reference: 256-bit `BigFloat` shell geometry, closed-form kinematic and Safronov $\tan(\dots)$ solutions, analytical pebble transition masses, and pre/post-doubling 3-D marker integrals (`evaluate_zero_d_accretion_benchmarks`) in `benchmarks/validation_accretion_telescoping.jl`.
    - Tolerance:
        - `BigFloat` and `Erebus.compute_radius_increment` shell parity, plus `:constant_rate`, `:linear_radius`, and `:exponential` trajectories: relative error at most `1.0e-13`;
        - Safronov weak, intermediate, and runaway focusing trajectories: relative error at most `2.5e-4`, `5.0e-4`, and `1.5e-3`, with `yearlength` scaling inside `rtol = 1.0e-12`;
        - Bondi-Hill transition, $M_{\text{onset}}$, and $M_{\text{iso}}$ parity inside `1.0e-12`, `:multistage` $C^1$ slope jump at most `2.5e-5`, and post-dispersal pebble rate at most `1.0e-30`;
        - 2-level telescoping: $\Delta x$ ratio inside `rtol = 1.0e-14`, marker radius shift at most `1.0e-9` m, `0` rock marker count change, 3-D thermal, $\text{H}_2\text{O}$, and `Fe/H/C/N/S` drifts at most `1.0e-13`, and outer sticky-air temperature error at most `1.0e-12` K.
    - Test id: testset "Case 1: 0-D closed-form accretion laws, impact burial, and telescoping invariants" in `test/test_validation_accretion_telescoping.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_accretion_telescoping.jl")'`.

---

## Progressive icy planetesimal accretion, telescoping parity, and cold lid

**Why this check exists.**
This check fails if pre-step telescoping clips newly accreted shells at the old box wall, if `R_target` clamping leaves `M_planet` unclamped, if sticky-air padding injects a temperature jump, or if grid refinement diverges from 1-D.

**What it tests.**
The live `Nx = 33` to `65` CI run (`accreting_icy_r15to45_t0.75to2.95_phi0.55`) and stored suite runs (`0`, `1`, and `2` telescoping levels at $\Delta x = 2062.5$ m, `Nx = 17->33`, `33->65`, `65->129`, and half-step `dt = 20000` yr) evolve a growing icy planetesimal from `15` km to `45` km:

- final accreted radius $R_f$, exact 3-D planet mass $M_f$, outermost rock-marker radius, and `0` spurious post-accretion timestep resync passes;
- sub-cell interpolated dry-core radius $r_{\text{dry}}$, hydration radius $r_{\text{hyd}}$, and cold-lid thickness $\Delta r_{\text{lid}} = R_f - r_{\text{hyd}}$;
- central temperature history $T_c(t)$ (tracked by telemetry `T_peak` in internally heated runs) through the `273` K ice-melting plateau, exothermic hydration rise, and `773` K dehydration plateau;
- 3-D accreted rock mass and stored enthalpy over the `0.75` to `2.95` Myr accretion window, plus post-accretion 3-D dry-silicate and total-$\text{H}_2\text{O}$ conservation (`2.95` to `3.15` Myr).

**How we know the right answer.**
`solve_accreting_planetesimal_1d` integrates `Nr = 360` concentric shells on `[0, R(t)]` as $R(t)$ grows from `15` km to `45` km, activating cold outer shells at `70` K without calling `Erebus.jl` routines.
In the 1-D reference, the seed dehydrates out to $r_{\text{dry}} = 16.4$ km, a hydrated mantle forms out to $r_{\text{hyd}} = 38.1$ km, and the cold lid spans `6875` m (`5500` to `14000` m allowed; `> 4` cells = `8250` m in 2-D at `Nx = 65`).
Relative 1-D dry-silicate and $\text{H}_2\text{O}$ mass drifts stay below `1.0e-12`, and the cumulative thermal and ice-enthalpy residual stays below `2.5e-3`.

!!! details "The standalone 1-D growing-sphere finite-volume solver"
    On `Nr` Eulerian radial shells spanning `[0, R_final]`, only shells inside the instantaneous radius $R(t)$ are active, with the outermost active face placed at exact $R(t)$ so active volume equals $\frac{4}{3}\pi R(t)^3$ (or $\pi R(t)^2$ when `spherical_metric = false`).
    Each step first advances $R(t)$ over the active overlap $[t_n, t_{n+1}] \cap [t_{\text{start}}, t_{\text{end}}]$ and initializes newly accreted shell volume at $T_{\text{acc}}(t) = T_{\text{amb}} + \Delta T_{\text{imp}}$ with $\phi = \phi_{\text{acc}}$ and $X_W = 0$.
    Next, hydrostatic pore pressure $P_f(r)$, Bruggeman porous conductivity, and anhydrous-volume-scaled $^{26}$Al heating ([Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)) enter an implicit harmonic-face tridiagonal Picard loop coupling conduction, `273` K pore-ice fusion, mode-`9` serpentinization, and univariant `773` K dehydration.

**Why it matters.**
Preserving an unmelted chondritic cold lid atop a thermally altered interior explains how primitive CI/CM and Ryugu-like material survives on the exteriors of early-accreted parent bodies ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).

```@raw html
<div class="validation-fig-light">
```
![Radial peak temperature and wet silicate fraction profiles for 1-D and 2-D grid refinement and 0/1/2-level domain telescoping, alongside central temperature evolution from 0.75 to 3.15 Myr.](../assets/validation_accretion_cold_lid_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Radial peak temperature and wet silicate fraction profiles for 1-D and 2-D grid refinement and 0/1/2-level domain telescoping, alongside central temperature evolution from 0.75 to 3.15 Myr.](../assets/validation_accretion_cold_lid_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a, top left) plots peak temperature $T_{\max}$ against normalized radius $r / R_{\text{final}}$, where markers for `Nx = 17->33`, `33->65`, and `65->129` converge toward the solid 1-D curve across the `773` K and `273` K dashed thresholds.
Panel (a, bottom left) plots wet silicate fraction $X_W$, showing that `0`-level (`Nx = 65`), `1`-level (`33->65`), and `2`-level (`17->33->65`) telescoping runs produce matching dry-core, hydrated-mantle, and $X_W = 0$ cold-lid boundaries.
Panel (b, right) plots central temperature $T_c(t)$ from `0.75` to `3.15` Myr, resolving the `273` K fusion plateau, exothermic jump, and `773` K dehydration plateau through accretion completion at `2.95` Myr.

**Known limit.**
`Erebus.jl` enforces the outer boundary temperature through high-heat-capacity sticky-air markers (`surface_temperature = :sticky_air`), which creates a first-order radial boundary layer of `1.3` to `1.6` grid cells ($\Delta x$).
Across the refinement triplet, the 2-D cold lid is thicker than the `6875` m of the 1-D reference by `5981` m at `Nx = 33`, `3350` m at `Nx = 65`, and `1354` m at `Nx = 129`.
The offset falls by a factor of `1.8` and then `2.5` when $\Delta x$ is halved.
It also depends on where the surface cuts the cells.
At `Nx = 65` the offset is `1.62` cells in the box of the test, which starts with a side of `66` km.
With a side between `65` and `67` km at the start (5 runs), it is `1.51` to `1.66` cells, so the limit of `1.65` cells holds for the box of the test only.

!!! details "Test details"
    - Reference: standalone 1-D growing-sphere finite-volume solver (`solve_accreting_planetesimal_1d`, `Nr = 360`) in `benchmarks/validation_accretion_telescoping.jl`.
    - Tolerance:
        - `Nx = 33 -> 65` CI record: $R_f$ inside `1.0e-5` m, planet mass relative error at most `1.0e-12`, $\Delta r_{\text{lid}}$, $r_{\text{hyd}}$, and $r_{\text{dry}}$ within `1.65` $\Delta x$ (`3403` m), $T_c$ final and max within `28.0` K, $T_c(t)$ relative $L_2$ at most `0.038`, accretion-window mass error at most `0.035`, normalized stored enthalpy difference at most `0.075`, post-accretion silicate drift at most `5.0e-5`, post-accretion water drift at most `6.0e-5`, thermal linear-system residual at most `5.0e-3`, and `0` post-accretion resync passes;
        - suite invariance and convergence (`accretion_telescoping_suite.toml`): `0`-level vs `1`-level $T_c$ within `2.5` K, `0`-level vs `2`-level $\Delta r_{\text{lid}}$ within `2500` m, and strict monotonic decrease of $T_c(t)$ relative $L_2$ error over `Nx = 33, 65, 129`.
    - Test id: testset "Case 2: 1-D growing-sphere solver and live Nx = 33 -> 65 cold-lid benchmark" in `test/test_validation_accretion_telescoping.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/accretion_telescoping.toml`.

---

## Accretion-duration regimes, Stage-1 icy growth, and embryo impact burial

**Why this check exists.**
This check fails if protracted accretion does not thicken the cold lid, if early Stage-1 icy accretion disagrees with published [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) profiles, or if impact heating misplaces gravitational binding energy in growing embryos.

**What it tests.**
Three physical regime suites in `accretion_telescoping_suite.toml` and `test_validation_accretion_telescoping.jl` probe how growth timing, dimensionality, and body mass reshape internal thermal structure:

- accretion-duration and onset sweep ($\Delta t_{\text{acc}} = 0.02, 1.20, 2.20$ Myr at $t_{\text{start}} = 0.75$ Myr, delayed onset $t_{\text{start}} = 2.00$ Myr, Safronov runaway, and 2-D cylindrical disk `spherical_metric = false` versus 3-D sphere);
- Stage-1 radial temperature comparison at `1.20` Myr ($R = 50$ km) and `1.40` Myr ($R = 100$ km) plus central `273` K ice-melting onset against [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) Case `#051` (`W/R = 0.5`, $\phi_{\text{ice}} = 33/53$, $T_0 = 70$ K);
- rapid dry planetary-embryo growth from $R_0 = 150$ km to $R_f = 380$ km (`h_impact = 0.40`, `hr_al = false`) testing both absolute shell temperature $T(r)$, buried temperature rise $\Delta T(r) = T(r) - T_{\text{amb}}$, and total 3-D deposited enthalpy.

**How we know the right answer.**
Longer accretion durations add outer shells after $^{26}$Al decay, monotonically increasing $\Delta r_{\text{lid}} / R_f$ and lowering peak central temperature ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)), while a 2-D cylinder cools more slowly than a 3-D sphere because its surface-to-volume ratio is $2/R$ rather than $3/R$.
Author-supplied Stage-1 profiles from [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) Case `#051` fix the pre-segregation radial temperatures at `1.20` and `1.40` Myr and the `1.21` Myr central ice-melting onset.
When the accretional Peclet number $R \dot{R} / \kappa \gg 1$ (for thermal diffusivity $\kappa$ in $\text{m}^2/\text{s}$) and radiogenic heating is off, buried impact heat follows the exact quadratic profile ([Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)):

$$T(r) = T_{\text{amb}} + \frac{h_{\text{impact}}}{c_p}\left(\frac{4}{3}\pi G \rho_{\text{bulk}} r^2 + \frac{1}{2}v_\infty^2\right), \qquad \Delta H_{\text{imp}} = \frac{16}{15}\pi^2 G \rho_{\text{bulk}}^2 h_{\text{impact}} \left(R_f^5 - R_0^5\right) + \frac{2}{3}\pi \rho_{\text{bulk}} h_{\text{impact}} v_\infty^2 \left(R_f^3 - R_0^3\right)$$

**Why it matters.**
Accretion duration governs whether asteroids differentiate or retain primitive cold lids, while impact-energy burial warms the outer mantles of Moon-to-Mars-sized embryos before core formation ([Merk et al., 2002](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics); [Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics)).

```@raw html
<div class="validation-fig-light">
```
![Cold-lid and dry-core fractions versus accretion duration, Stage-1 radial temperature comparison against Case #051, and quadratic embryo impact-heating burial profile.](../assets/validation_accretion_regimes_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Cold-lid and dry-core fractions versus accretion duration, Stage-1 radial temperature comparison against Case #051, and quadratic embryo impact-heating burial profile.](../assets/validation_accretion_regimes_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a, left) shows normalized cold-lid thickness $\Delta r_{\text{lid}} / R_f$ rising and dry-core fraction $r_{\text{dry}} / R_f$ shrinking as $\Delta t_{\text{acc}}$ increases from `0.02` to `2.50` Myr along the 1-D curve, with 2-D `Nx = 65` markers at `0.02`, `1.20`, and `2.20` Myr.
Panel (b, middle) compares the 1-D continuum model (lines) with [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) Case `#051` points (markers) at `1.20` Myr ($R = 50$ km) and across the `5` outer-shell points from `80` to `100` km at `1.40` Myr (whose `3` interior cold-lid points at `89.98`, `94.99`, and `98.00` km enter the RMSE bound).
Panel (c, right) shows 2-D `Nx = 33->65` embryo shell temperatures matching the analytical quadratic curve outside the isothermal `150` km seed.

**Known limit.**
[Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) apply a parameterized 1-D Rayleigh-Nusselt (`Ra-Nu`) solid-ice creep law ($\eta_{\text{ice}} = 10^{15}$ Pa s) during Stage 1 and instantaneously separate excess liquid water into a convecting pure-liquid ocean in Stages 2 and 3, whereas `Erebus.jl` solves continuum two-phase porous flow.
Direct Case `#051` tolerances therefore compare central radiogenic heating at `1.20` Myr, central `273` K ice-melting onset (`1.21` Myr), and the `3` interior points (`89.98`, `94.99`, `98.00` km) of the unmelted cold lid at `1.40` Myr, while post-melting zone tolerances reference the continuum 1-D solver.
In the `10`-step embryo test, `advance_accretion_boundary!` evaluates gravitational potential $G M_n / R_n$ at the start of each step (left-Riemann quadrature), introducing an `~8%` discrete step-lag offset in $\Delta T(r)$ and deposited enthalpy that vanishes as step count increases.

!!! details "Test details"
    - Reference: 1-D spherical and cylindrical sweeps (`expected_suite_references`), [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) Case `#051` Stage-1 archive (`evaluate_kimura_051_comparison`), and exact [Sramek et al., 2012](../reference/bibliography.md#Planetesimal-Accretion-and-Growth-Dynamics) quadratic profile and work integral (`evaluate_embryo_impact_burial`) in `benchmarks/validation_accretion_telescoping.jl`.
    - Tolerance:
        - duration and geometry suite (`accretion_telescoping_suite.toml`): strict monotonic cold-lid growth for $\Delta t_{\text{acc}} = 0.02, 1.20, 2.20$ Myr, warmer peak $T_c$ in 2-D disk than 3-D sphere, and zone/temperature parity within `metric_limit`;
        - Kimura `#051` Stage 1: `1.20` Myr central temperature error at most `15.0` K, `1.40` Myr interior cold-lid (`89.98` to `98.00` km) RMSE at most `8.0` K (rejecting a constant `70` K profile above `15.0` K), and central `273` K onset within `0.05` Myr of `1.21` Myr;
        - embryo impact burial: radial shell $T(r)$ relative $L_2$ error over $180 \le r \le 355$ km at most `0.035`, temperature-rise $\Delta T(r)$ relative $L_2$ error at most `0.10`, 3-D deposited enthalpy error at most `0.095`, and `h_impact = 0` isothermal control drift at most `1.0e-6` K.
    - Test id: testsets "Case 3" and "Case 4" in `test/test_validation_accretion_telescoping.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/accretion_telescoping_suite.toml`.

---

## Checkpoint restart, coupled 5-element closure, and discrimination controls

**Why this check exists.**
This check fails if `JLD2` checkpoints drop `dt_reduced_by_maxDT` across `DTmax`-throttled steps, if post-accretion core formation and degassing lose `Fe, H, C, N, S`, or if wrong physical settings pass unnoticed.

**What it tests.**
Three live checks in `test_validation_accretion_telescoping.jl` verify restart continuity, multi-physics conservation, and defect sensitivity:

- midpoint `JLD2` checkpoint save and resume (`evaluate_checkpoint_restart_parity`) taken after both a domain-telescoping doubling (`Nx = 17->33`) and an active `DTmax` step reduction (`dtcoefup = 1.2`), plus a tampered checkpoint flipping `dt_reduced_by_maxDT`;
- coupled differentiating, magma-degassing, and escaping accreting planetesimal (`evaluate_coupled_volatile_accretion`, $R_0 = 20$ km to $45$ km, `Fe, H, C, N, S`);
- `6` wrong-setting and regression controls (`evaluate_accretion_controls`): instant versus protracted cold lids and peak $T_c$, `:linear_radius` versus `:safronov` midpoint radii, dry conductive versus hydrous 3-zone runs, `R_target` mutual mass clamping, single-step 2-level `while` telescoping, and TOML loading with omitted `geometry.rplanet`.

**How we know the right answer.**
Resuming from a saved `JLD2` checkpoint must reproduce the uninterrupted trajectory (`rplanet`, `M_planet`, marker $T$ and $X_W$, and `dt`) to floating-point roundoff, whereas flipping `dt_reduced_by_maxDT` lets `dtcoefup` multiply `dt` prematurely on the first resumed step.
After accretion finishes at `0.50` Myr in the coupled differentiating run, no further external mass enters, so total 3-D `Fe` volume and `H, C, N, S` summed over silicate, metal, graphite, atmosphere, and escaped reservoirs must stay constant.

**Why it matters.**
Long multi-stage accretion campaigns rely on `JLD2` restarts through domain doublings and phase-transition `DTmax` cuts, and volatile delivery predictions depend on exact multi-reservoir closure after growth ends.

**How to read the plot.**
This case has no figure: the restart, coupled-inventory, and control checks compare state scalars directly against uninterrupted, initial-post-accretion, or baseline reference values, as summarized in the Test details box.

**Known limit.**
During active accretion steps with simultaneous atmospheric escape, `accrete!` adds fresh chondritic volatiles while `evolve_atmosphere!` removes escaping gas; post-accretion conservation (`t > t_end`) isolates closed-system 5-element invariance within `5.0e-6`.

!!! details "Test details"
    - Reference: uninterrupted post-telescope `DTmax`-throttled 2-D run (`evaluate_checkpoint_restart_parity`), post-accretion 3-D 5-element ledger (`evaluate_coupled_volatile_accretion`), and `6` wrong-setting controls (`evaluate_accretion_controls`) in `benchmarks/validation_accretion_telescoping.jl`.
    - Tolerance:
        - post-telescope `DTmax` restart: relative differences in `rplanet`, `M_planet`, and `dt` at most `1.0e-13`, maximum marker $|dT|$ at most `1.0e-11` K and $|dX_W|$ at most `1.0e-13`, and measurable `timesum` divergence (`> 1.0e-4`) when `dt_reduced_by_maxDT` is tampered;
        - coupled 5-element run: segregated core radius $8000 \le r_{\text{core}} \le 28000$ m, accretion-window 3-D mass error at most `0.035`, and post-accretion relative `Fe, H, C, N, S` drifts each at most `5.0e-6`;
        - `6` discrimination controls: protracted cold-lid fraction exceeds instant by `> 0.12` and lowers peak $T_c$ by `> 25.0` K, `:safronov` vs `:linear_radius` midpoint radius differs by `>= 2000` m, hydrous control reaches $X_W \ge 0.90$ and $r_{\text{dry}} \ge 8000$ m whereas dry control stays at $X_W = 0$, `R_target` mass ratio inside `rtol = 1.0e-12`, `2`-level jump reaches `telescope_level == 2`, and omitted-`geometry.rplanet` TOML loads cleanly.
    - Test id: testset "Case 3: Midpoint DTmax JLD2 restart, impact burial, coupled 5-element closure, and controls" in `test/test_validation_accretion_telescoping.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_accretion_telescoping.jl")'`.

---

## What the model leaves out

- Continuum two-phase porous retention versus segregated water oceans: `Erebus.jl` retains liquid pore water inside the two-phase rock matrix (`porosity.model = :none`), whereas Stages 2 and 3 of [Kimura et al., 2026](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) instantaneously separate excess water into a convecting pure-liquid outer ocean (`Ra-Nu` scaling) and use distinct solid-ice (`1900` J/(kg K)) and liquid-water (`4200` J/(kg K)) specific heats.
- Dry sintering porosity (`porosity.model = :henke2012`) is decoupled from `[accretion]` and `[telescoping]` (`validate_config` rejects combining them), and is validated for non-accreting bodies in [Porous Shell](porous_shell.md) and [Core Formation](core_formation.md) ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
- Sticky-air boundary discretization and schedule-driven mass bookkeeping: `accretion.active` and `telescoping.active` require `surface_temperature = :sticky_air`, and spherical `rplanet` and `M_planet` follow `accretion.rho_bulk`, so configurations should match `rho_bulk`, `M_initial`, and `cp_rock` to the marker phase densities and heat capacities.
- Radially symmetric shell accretion and factor-of-`2` box doubling: `advance_accretion_boundary!` deposits impact heat uniformly over each newly accreted spherical shell without discrete 3-D impactor craters, and each telescoping step multiplies grid cell and marker counts by `4` up to `max_telescope_levels`.

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: accretion_telescoping -->
```

**Validation record**: `benchmarks/records/accretion_telescoping.toml` (Source commit `16ffcb13`, config SHA-256 `f8c16d0e88d0`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Cumulative relative thermal and ice-fusion enthalpy residual of the 1-D growing-sphere reference | 360 | `6.7374e-05` | `0.0000e+00` | `<= 2.50e-03` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Final accreted planetesimal radius against target radius (Nx=65) | 65 | `4.5000e+04` | `4.5000e+04` | `atol=1.00e-05, rtol=0.00e+00` | m | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Relative error of final accreted planetesimal mass against exact 3-D spherical mass (Nx=65) | 65 | `1.6479e-15` | `0.0000e+00` | `<= 1.00e-12` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Unmelted primitive cold outer layer thickness R_final - r_hyd against 1-D reference (Nx=65) | 65 | `1.0225e+04` | `6.8750e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Outer hydrated serpentine front radius r_hyd against 1-D reference (Nx=65) | 65 | `3.4775e+04` | `3.8125e+04` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Inner dehydrated olivine core radius r_dry against 1-D reference (Nx=65) | 65 | `1.4350e+04` | `1.6357e+04` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Final central rock temperature against 1-D reference (Nx=65) | 65 | `9.3555e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Peak central rock temperature against 1-D reference (Nx=65) | 65 | `9.3682e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Relative L2 error of central temperature history T_c(t) against 1-D reference (Nx=65) | 65 | `1.2116e-02` | `0.0000e+00` | `<= 3.80e-02` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Relative difference between 3-D accreted marker mass and M_accreted_total over the accretion window (Nx=65) | 65 | `2.9788e-04` | `0.0000e+00` | `<= 3.50e-02` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Relative thermal and ice-fusion stored enthalpy difference against 1-D growing-sphere reference (Nx=65) | 65 | `5.8911e-02` | `0.0000e+00` | `<= 7.50e-02` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Post-accretion relative 3-D dry-silicate inventory drift (Nx=65) | 65 | `1.0482e-12` | `0.0000e+00` | `<= 5.00e-05` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Post-accretion relative 3-D total water inventory drift across pore fluid and phyllosilicates (Nx=65) | 65 | `2.8198e-12` | `0.0000e+00` | `<= 6.00e-05` | - | **PASS** |
| `accreting_icy_r15to45_t0.75to2.95_phi0.55` | Normalized discrete residual of the spherical thermal and ice-enthalpy linear system on the final step (Nx=65) | 65 | `3.2347e-03` | `0.0000e+00` | `<= 5.00e-03` | - | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: accretion_telescoping -->
```

```@raw html
<!-- VALIDATION_RECORD_START: accretion_telescoping_suite -->
```

**Validation record**: `benchmarks/records/accretion_telescoping_suite.toml` (Source commit `71dddd01`, config SHA-256 `83788fa1d9e1`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `grid_nx33` | Unmelted primitive cold outer layer thickness R_final - r_hyd against 1-D reference (Nx=33) | 33 | `1.2856e+04` | `6.8750e+03` | `atol=6.81e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx33` | Inner dehydrated olivine core radius r_dry against 1-D reference (Nx=33) | 33 | `1.2005e+04` | `1.6357e+04` | `atol=6.81e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx33` | Final central rock temperature against 1-D reference (Nx=33) | 33 | `8.8379e+02` | `9.5777e+02` | `atol=8.00e+01, rtol=0.00e+00` | K | **PASS** |
| `grid_nx33` | Relative L2 error of central temperature history T_c(t) against 1-D reference (Nx=33) | 33 | `5.2105e-02` | `0.0000e+00` | `<= 6.50e-02` | - | **PASS** |
| `grid_nx33` | Maximum post-accretion relative 3-D silicate and water conservation drift (Nx=33) | 33 | `2.1710e-12` | `0.0000e+00` | `<= 6.00e-05` | - | **PASS** |
| `grid_nx65` | Unmelted primitive cold outer layer thickness R_final - r_hyd against 1-D reference (Nx=65) | 65 | `1.0225e+04` | `6.8750e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx65` | Inner dehydrated olivine core radius r_dry against 1-D reference (Nx=65) | 65 | `1.4350e+04` | `1.6357e+04` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx65` | Final central rock temperature against 1-D reference (Nx=65) | 65 | `9.3555e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `grid_nx65` | Relative L2 error of central temperature history T_c(t) against 1-D reference (Nx=65) | 65 | `1.2116e-02` | `0.0000e+00` | `<= 3.80e-02` | - | **PASS** |
| `grid_nx65` | Maximum post-accretion relative 3-D silicate and water conservation drift (Nx=65) | 65 | `2.8198e-12` | `0.0000e+00` | `<= 6.00e-05` | - | **PASS** |
| `grid_nx129` | Unmelted primitive cold outer layer thickness R_final - r_hyd against 1-D reference (Nx=129) | 129 | `8.2290e+03` | `6.8750e+03` | `atol=1.70e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx129` | Inner dehydrated olivine core radius r_dry against 1-D reference (Nx=129) | 129 | `1.5489e+04` | `1.6357e+04` | `atol=1.70e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx129` | Final central rock temperature against 1-D reference (Nx=129) | 129 | `9.4913e+02` | `9.5777e+02` | `atol=1.40e+01, rtol=0.00e+00` | K | **PASS** |
| `grid_nx129` | Relative L2 error of central temperature history T_c(t) against 1-D reference (Nx=129) | 129 | `3.5911e-03` | `0.0000e+00` | `<= 2.00e-02` | - | **PASS** |
| `grid_nx129` | Maximum post-accretion relative 3-D silicate and water conservation drift (Nx=129) | 129 | `2.0265e-11` | `0.0000e+00` | `<= 6.00e-05` | - | **PASS** |
| `tel0_nx65` | Unmelted cold outer layer thickness in the domain-telescoping level invariance check (Nx=65) | 65 | `1.0095e+04` | `6.8750e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `tel0_nx65` | Final central rock temperature in the domain-telescoping level invariance check (Nx=65) | 65 | `9.3534e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `tel1_nx65` | Unmelted cold outer layer thickness in the domain-telescoping level invariance check (Nx=65) | 65 | `1.0225e+04` | `6.8750e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `tel1_nx65` | Final central rock temperature in the domain-telescoping level invariance check (Nx=65) | 65 | `9.3555e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `tel2_nx65` | Unmelted cold outer layer thickness in the domain-telescoping level invariance check (Nx=65) | 65 | `1.0252e+04` | `6.8750e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `tel2_nx65` | Final central rock temperature in the domain-telescoping level invariance check (Nx=65) | 65 | `9.3569e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `dt_half_nx65` | Unmelted primitive cold outer layer thickness at half timestep (Nx=65) | 65 | `1.0238e+04` | `7.0000e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `dt_half_nx65` | Final central rock temperature at half timestep (Nx=65) | 65 | `9.3431e+02` | `9.5785e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `dur_0p02` | Normalized unmelted cold outer layer fraction (R_final - r_hyd) / R_final in the accretion-timing sweep (Nx=65) | 65 | `5.0821e-02` | `1.9445e-02` | `atol=7.56e-02, rtol=0.00e+00` | - | **PASS** |
| `dur_0p02` | Peak central rock temperature in the accretion-timing sweep (Nx=65) | 65 | `9.7474e+02` | `9.7468e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `dur_1p20` | Normalized unmelted cold outer layer fraction (R_final - r_hyd) / R_final in the accretion-timing sweep (Nx=65) | 65 | `8.8313e-02` | `5.0000e-02` | `atol=7.56e-02, rtol=0.00e+00` | - | **PASS** |
| `dur_1p20` | Peak central rock temperature in the accretion-timing sweep (Nx=65) | 65 | `9.5332e+02` | `9.6520e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `dur_2p20` | Normalized unmelted cold outer layer fraction (R_final - r_hyd) / R_final in the accretion-timing sweep (Nx=65) | 65 | `2.2722e-01` | `1.5278e-01` | `atol=7.56e-02, rtol=0.00e+00` | - | **PASS** |
| `dur_2p20` | Peak central rock temperature in the accretion-timing sweep (Nx=65) | 65 | `9.3682e+02` | `9.5777e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `onset_2p00` | Normalized unmelted cold outer layer fraction (R_final - r_hyd) / R_final in the accretion-timing sweep (Nx=65) | 65 | `6.7570e-01` | `6.2074e-01` | `atol=7.56e-02, rtol=0.00e+00` | - | **PASS** |
| `onset_2p00` | Peak central rock temperature in the accretion-timing sweep (Nx=65) | 65 | `2.7989e+02` | `2.8005e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `kimura_051` | Unmelted cold outer layer thickness in the Case #051-anchored icy run (Nx=65) | 65 | `4.3611e+03` | `2.5000e+03` | `atol=3.87e+03, rtol=0.00e+00` | m | **PASS** |
| `kimura_051` | Peak central rock temperature in the Case #051-anchored icy run (Nx=65) | 65 | `8.1436e+02` | `8.2238e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `law_safronov` | Unmelted cold outer layer thickness under Safronov gravitational-focusing growth (Nx=65) | 65 | `4.4384e+03` | `2.8750e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `law_safronov` | Peak central rock temperature under Safronov gravitational-focusing growth (Nx=65) | 65 | `9.4466e+02` | `9.6136e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `geom_disk2d` | Peak central rock temperature in the 2-D pinned cylindrical disk comparison (Nx=65) | 65 | `9.5463e+02` | `9.6761e+02` | `atol=2.80e+01, rtol=0.00e+00` | K | **PASS** |
| `geom_disk2d` | Unmelted cold outer layer thickness in the 2-D pinned cylindrical disk comparison (Nx=65) | 65 | `9.4957e+03` | `7.0000e+03` | `atol=3.40e+03, rtol=0.00e+00` | m | **PASS** |
| `embryo_impact_nx65` | Relative L2 error of buried radial shell temperatures against analytical quadratic impact-burial profile (Nx=65) | 65 | `1.2534e-02` | `0.0000e+00` | `<= 3.50e-02` | - | **PASS** |
| `embryo_impact_nx65` | Relative difference between 3-D deposited marker enthalpy and exact integrated impact work (Nx=65) | 65 | `8.1533e-02` | `0.0000e+00` | `<= 9.50e-02` | - | **PASS** |
| `coupled_vol_nx65` | Volume-equivalent 3-D metallic core radius in the differentiating accreting planetesimal (Nx=65) | 65 | `1.8926e+04` | `2.1150e+04` | `atol=4.50e+03, rtol=0.00e+00` | m | **PASS** |
| `coupled_vol_nx65` | Maximum post-accretion 3-D elemental conservation drift across Fe, H, C, N, and S (Nx=65) | 65 | `2.1444e-07` | `0.0000e+00` | `<= 5.00e-06` | - | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: accretion_telescoping_suite -->
```
