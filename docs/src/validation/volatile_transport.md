# Volatile Transport, Partitioning, Degassing, and Escape

## What this page checks

This page asks one question: does `Erebus.jl` conserve every volatile element (H, C, N, S, O) when volatiles move between metal core, silicate melt or serpentine, gas, and space?
Here, validation means 2 comparisons.
The first compares `Erebus.jl` with closed-form equilibrium and escape formulas.
The second compares it with 2 standalone 1-D spherical finite-volume solvers.
These solvers use the same physical parameters as `Erebus.jl`, but their own radial grid, and they call no `Erebus.jl` code.
Without these checks, core segregation could drop alloy carbon, graphite could fold into melt carbon, or hydrodynamic escape could leave heavy gases behind.
Every continuous integration (CI) run executes the zero-dimensional benchmarks, the `Nx = 65` planetesimal run, the checkpoint-restart test, and 5 one-switch-off controls.
CI also checks the stored 18-case suite record for `Nx = 33, 65, 129` grid refinement, half-step convergence, formation-time sweeps, and body-radius escape.

### The physics in brief

Short-lived $^{26}$Al decay heats early planetesimals past the metallic iron-sulfur eutectic (`1213` K) and the silicate solidus (`1400` K; [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).
When molten metal coexists with silicate melt, siderophile (iron-loving) C, N, and S partition into liquid iron ([Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Shi et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Boujibar et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
Nernst weight-fraction coefficients $D_i = C_{i,\text{metal}} / C_{i,\text{melt}}$ govern that equilibrium ratio.
Hydrogen is lithophile (silicate-loving) at low planetesimal pressures, so most hydrogen stays in molten silicate or outgasses ([Clesi et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
Mantle oxygen fugacity relative to the iron-wüstite buffer ($\Delta\text{IW}$, in log$_{10}$ units) sets gas speciation between $\text{H}_2 + \text{CO}$ and $\text{H}_2\text{O} + \text{CO}_2$ ([Hirschmann et al., 2012](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Armstrong et al., 2015](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).
Under reduced conditions or high carbon pressures, $\text{CO}$ disproportionates at the carbon-carbon monoxide-carbon dioxide (CCO) buffer and precipitates solid graphite ([French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
Later-formed chondritic bodies stay below silicate melting, dehydrate serpentine near `773` K, diffuse pore pressure radially, and drain outer-shell pore water through the surface ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).
On small bodies ($R_p \lesssim 150$ km), hydrodynamic $\text{H}_2$ outflow drags heavier molecules to space above the crossover flux threshold ([Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Young et al., 2019](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

### How the page is laid out

The page has 4 validation cases, followed by what the model leaves out and all recorded values.
The first case checks single-parcel equilibria and escape laws without a grid.
The second case checks the `Nx = 65` planetesimal run and grid refinement against the 1-D spherical solver.
The third case checks the formation-time and body-radius sweeps in the stored suite record.
The fourth case checks a midpoint checkpoint restart and 5 one-switch-off controls.
Each case gives, in order: why the check exists, what it tests, how we know the right answer, why it matters, how to read the plot, any known limit, and a collapsed box with the test details.

## Terms on this page

- Planetesimal radius $R_p$ and box width $L_{\text{box}}$, in m: spherical radius (`50` km) inside a square Cartesian box (`120` km, sticky air outside $R_p$).
- Formation time $t_{\text{form}}$, in Myr: accretion time after calcium-aluminium-rich inclusions (CAIs), which sets initial $^{26}$Al heating power.
- Grid count `Nx` and shell count `Nr`, dimensionless: `Nx` counts Cartesian nodes per axis; `Nr` counts concentric shells in 1-D (`200` or `160`).
- Oxygen fugacity offset $\Delta\text{IW}$, in log$_{10}$ bar units: logarithmic oxygen fugacity relative to the iron-wüstite mineral buffer (`-2.0` in the reference run).
- Melt fractions $F_{\text{fe}}$ and $F_m$, dimensionless: molten metallic alloy fraction above `1213` K and molten silicate fraction between `1400` K and `1800` K.
- Bulk metal fraction $X_{\text{fe}}$ and core radius $r_{\text{core}}$, in dimensionless volume fraction and m: metallic volume share (`0.20` initially) and 3-D segregated core radius.
- Nernst partition coefficient $D_i$, dimensionless: equilibrium mass-fraction ratio $C_{i,\text{metal}} / C_{i,\text{melt}}$ between liquid iron and silicate melt for $i \in \{\text{H}, \text{C}, \text{N}, \text{S}\}$.
- Silicate concentrations `XH2Om` in wt% and `XCm`, `XNm`, `XSm` in ppmw: dissolved water and trace volatiles in bulk silicate, plus solid graphite mass fraction `X_graphite_m`.
- Metal concentrations `Xfe_H_m`, `Xfe_C_m`, `Xfe_N_m`, `Xfe_S_m`, in ppmw: dissolved volatile concentrations in metallic alloy.
- Reservoir fractions $f_{\text{core},i}$, $f_{\text{outgas},i}$, $f_{\text{retained,H}}$, $f_{\text{bound,H}_2\text{O}}$, and $f_{\text{graphite,C}}$, dimensionless: shares of initial element $i$ in metal, gas plus space, core plus mantle, phyllosilicate-bound water, or graphite.
- Escaped fraction `esc_frac_total`, dimensionless: ratio of cumulative escaped gas mass to total outgassed volatile mass ($M_{\text{escaped}} / (M_{\text{atm}} + M_{\text{escaped}})$).
- Jeans parameter $\lambda_i$ and binary diffusion parameter $b_{ij}$, dimensionless and in m$^{-1}$ s$^{-1}$: $G M_p m_i / (k_B T_{\text{exo}} R_{\text{exo}})$ at exobase $(R_{\text{exo}}, T_{\text{exo}})$, and gas collision drag parameter.

## Shared test set-up

!!! details "Test set-up for the magma-ocean and hydrous planetesimal cases"
    - The magma-ocean case (`volatile_mo_r50_t0.35_iwm2`) centers $R_p = 50$ km inside $L_{\text{box}} = 120$ km (`dx = 1875` m at `Nx = 65`, `937.5` m at `Nx = 129`).
    - It integrates from $t_{\text{form}} = 0.35$ Myr for `0.55` Myr, with steps of at most `10000` yr and a temperature change of at most `20` K per step (`time.DTmax`, the default), at ambient and exobase temperature `250` K.
    - Rock markers start with `Xfe_bulk = 0.20`, silicate density `3300` kg/m$^3$, liquid metal `5450` kg/m$^3$, solid metal `5700` kg/m$^3$, and $^{26}\text{Al}/^{27}\text{Al} = 5.85 \times 10^{-5}$.
    - Initial silicate volatiles hold `0.50` wt% $\text{H}_2\text{O}$, `1500` ppmw C, `80` ppmw N, and `2000` ppmw S at $\Delta\text{IW} = -2.0$ (`porosity.model = :none`).
    - Solubility uses Burnham-Dixon water (`water_solubility_coeff = 0.40`), Libourel nitrogen, Boulliung-Wood sulfide, CCO graphite saturation ([French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)), and active crossover escape.
    - Hydrous chondritic runs ($R_p = 50$ km, `XW_init = 0.85`, porosity `0.03`, minimum porosity `0.015`, rock permeability $2 \times 10^{-12}$ m$^2$, vent permeability $2 \times 10^{-11}$ m$^2$) evolve over `1.05` Myr.

---

## Zero-dimensional solubility, graphite saturation, and crossover escape

**Why this check exists.**
This check fails if Nernst equilibration loses volatile mass, if solid graphite folds into dissolved carbon, or if sub-threshold escape drags heavy gases.

**What it tests.**
Three zero-dimensional checks in `evaluate_zero_d_benchmarks` verify the chemical and escape routines directly on `Erebus.jl` before spatial coupling:

- coupled metal-silicate equilibration for H, C, N, and S across $\Delta\text{IW} = -4$ to `0`, alloy sulfur $w_{\text{S}} = 0.01$ versus `0.20`, and an anchored $D_{\text{C}}$ point at `2000` K and `5` GPa;
- 10-species ($\text{H}_2$, $\text{H}_2\text{O}$, $\text{CO}$, $\text{CO}_2$, $\text{CH}_4$, $\text{N}_2$, $\text{NH}_3$, $\text{H}_2\text{S}$, $\text{S}_2$, $\text{SO}_2$) magma-ocean equilibrium on a reduced embryo ($R_p = 1500$ km, $\Delta\text{IW} = -3.5$, $T = 1650$ K, $8.0 \times 10^{19}$ kg C);
- closed-form exponential Jeans decay, thin and thick exobase ODE integration, and binary $\text{H}_2$-$\text{CO}_2$ crossover drag below and above threshold mass flux $\Phi_1^\star$.

**How we know the right answer.**
Coupled fixed-point mass balance $C_{i,\text{melt}} = M_{i,\text{tot}} / (m_{\text{sil}} F_m + D_i m_{\text{met}})$ under dynamic alloy graphite and nitrogen solubility caps ([Tsuno et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Speelmanns et al., 2018](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)) fixes the batch alloy and melt concentrations ([Li et al., 2016](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Shi et al., 2022](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Tagawa et al., 2021](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Boujibar et al., 2014](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry)).
Closed-form equilibrium formulas verify Sieverts $\sqrt{P_{\text{H}_2\text{O}}}$ water scaling and CCO saturation pressure $P_{\text{CO}_2,\text{CCO}} = 10^{20590/T - 0.043 + \log_{10} f_{\text{O}_2}}\text{ bar}$, while `solve_mo_degassing_1d` checks full 10-species transcription parity ([Dixon et al., 1995](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Hirschmann et al., 2012](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Ardia et al., 2013](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Armstrong et al., 2015](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Libourel et al., 2003](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Boulliung and Wood, 2023](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
At $8.0 \times 10^{19}$ kg total embryo carbon, `67.6`% precipitates as solid graphite in `Erebus.solve_magma_ocean_volatile_partitioning`.
Closed-form exponential decay $M_0 \exp(-k_{\text{Jeans}} \Delta t)$ ($R_p = 650$ km) verifies pure Jeans effusion, while $\Phi_1^\star = b_{12} g (m_2 - m_1) X_1 m_1 / (k_B T_{\text{exo}})$ sets $\text{CO}_2$ drag onset ([Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).

**Why it matters.**
Phase equilibria and crossover drag set atmospheric speciation and control whether heavy volatiles survive early hydrogen escape ([Norris and Wood, 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention); [Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)).

**How to read the plot.**
This case has no figure: each check compares one number with a closed-form value, and the tolerances are in the Test details box.

**Known limit.**
Both `nernst_partition_1d` and `Erebus.jl` evaluate the same parametric laws $D_i(T, P, \Delta\text{IW}, w_{\text{S}}, \text{NBO/T}, w_{\text{Ni}}, w_{\text{C}}, w_{\text{H}_2\text{O}})$, so these checks verify formula evaluation, mass balance, and configured redox slopes rather than raw experimental table points.
In addition, batch Nernst equilibration treats solid silicate as volatile-free ($K_d^{\text{sol/liq}} = 0$), so sub-liquidus equilibration concentrates silicate volatiles into the melt fraction $F_m$.

!!! details "Test details"
    - Reference: closed-form Nernst algebra (`equilibrate_nernst_cell_1d`), standalone 10-species Newton equilibrium (`solve_mo_degassing_1d`), analytical CCO, Sieverts, and Jeans formulas, and crossover threshold solutions (`evaluate_zero_d_benchmarks`) in `benchmarks/validation_volatile_transport.jl`.
    - Tolerance:
        - Nernst parity, anchored $D_{\text{C}}$ point check, and mass closure: relative error at most `1.0e-12`, `1.0e-12`, and `1.0e-14`;
        - magma-ocean C-H-O-N-S + graphite parity: `P_surf`, `M_graphite`, `M_atm_H/C/N/S`, `dO_buffer`, and analytical CCO $P_{\text{CO}_2}$ inside `rtol = 1.0e-6`, Sieverts $\sqrt{P_{\text{H}_2\text{O}}}$ scaling error at most `1.0e-5`, and `Erebus.jl` elemental closure drift at most `1.0e-11`;
        - Jeans closed-form exponential decay and thin/thick ODE parity: relative error at most `1.0e-12`, crossover threshold $\Phi_1^\star$ inside `rtol = 1.0e-12`, exact `0.0` heavy flux at `0.5` $\Phi_1^\star$, and positive heavy flux at `2.0` $\Phi_1^\star$.
    - Test id: testset "Case 1: 0-D Nernst partitioning, C-H-O-N-S graphite equilibrium, and escape" in `test/test_validation_volatile_transport.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_volatile_transport.jl")'`.

---

## Differentiating planetesimal core partitioning and magma-ocean outgassing

**Why this check exists.**
This check fails if metal subcycling drops alloy volatiles, if spherical weights miscount 3-D inventories, or if grid refinement diverges from 1-D.

**What it tests.**
The `Nx = 65` CI run (`volatile_mo_r50_t0.35_iwm2`) and stored `Nx = 33, 65, 129` and half-step (`dt = 5000` yr) suite runs evolve a $50$ km body from $0.35$ Myr:

- segregated metallic core radius $r_{\text{core}}$ and final central temperature $T_{\text{centre}}$;
- alloy fractions $f_{\text{core,C}}$, $f_{\text{core,S}}$, $f_{\text{core,N}}$, and $f_{\text{core,H}}$, outgassed fractions $f_{\text{outgas,H}}$, $f_{\text{outgas,C}}$, $f_{\text{outgas,N}}$, and escaped fraction `esc_frac_total`;
- 3-D spherical conservation drifts for H (over silicate, pore water, metal, atmosphere, and space), C, N, S, bulk iron volume, and independent molecular-stoichiometry verification of the rock oxygen buffer `dO_buffer`.

**How we know the right answer.**
`solve_volatile_planetesimal_1d` integrates `Nr = 200` spherical shells with hydrostatic pressure, Nernst partitioning, subcycled metal-silicate counterflow, soft-turbulence conduction, magma-ocean degassing, and crossover escape without calling `Erebus.jl`.
The 1-D model takes the same sequence of time steps as the 2-D run, for the reason given under Known limit.
The file `benchmarks/volatile_transport_steps.toml` holds the steps of each 2-D run.
A metallic core of radius `25750` m forms.
Siderophile carbon and sulfur enter the sinking metal far more than lithophile hydrogen does.
In the 1-D reference, the relative drift of H, C, N, and S stays at most `1.0e-10` (the tolerance of the degassing solve), that of O and Fe at most `1.0e-12`, and the cumulative thermal enthalpy residual stays at most `1.5e-2`.

!!! details "The standalone 1-D spherical volatile-transport solver"
    On `Nr` spherical shells of volume $V_i = \frac{4}{3}\pi(r_i^3 - r_{i-1}^3)$, each step advances four coupled operators.
    First, local hydrostatic pressure $P_i$ and enclosed gravity $g_i$ enter `equilibrate_nernst_cell_1d` wherever $F_{\text{fe},i} > 10^{-7}$ and $F_{m,i} > 10^{-7}$.
    Second, CFL-limited inward metal transfer carries alloy volatiles downward while equal upward silicate displacement returns dissolved silicate volatiles and graphite.
    Third, an implicit harmonic-face tridiagonal solve updates shell temperatures $T_i$ with $^{26}$Al heating, segregation dissipation, and iron and silicate latent heat.
    Fourth, outer molten shells ($F_{m,i} \ge F_{\text{thresh}}$) equilibrate with the 10-species atmosphere via `solve_mo_degassing_1d`, followed by active-set crossover escape.

**Why it matters.**
Simultaneous core segregation and surface degassing divide planetesimal carbon and sulfur between iron meteorite cores and escaping vapour ([Grewal et al., 2019a](../reference/bibliography.md#Metal-Silicate-Volatile-Partitioning-and-Geochemistry); [Norris and Wood, 2017](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

```@raw html
<div class="validation-fig-light">
```
![Radial metal fraction and silicate water profiles for Nx = 33, 65, and 129 against the 1-D spherical solver, and multi-element H, C, and S reservoir partitioning parity at Nx = 65.](../assets/validation_volatile_transport_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Radial metal fraction and silicate water profiles for Nx = 33, 65, and 129 against the 1-D spherical solver, and multi-element H, C, and S reservoir partitioning parity at Nx = 65.](../assets/validation_volatile_transport_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots radial shell-median metal fraction $X_{\text{fe}}$ (top) and silicate water in wt% (bottom) against $r / R_p$ from `0` to `1` at `0.90` Myr.
The blue curve shows the 1-D reference, while open circles (`Nx = 33`), filled squares (`Nx = 65`), and open triangles (`Nx = 129`) show `Erebus.jl`.
Panel (b) compares 1-D (blue circles) and 2-D `Nx = 65` (orange squares) mass fractions for retained H, outgassed H, core C, outgassed C, and core S.
A pass: the `Nx = 129` markers lie closer to the blue curve than `Nx = 33` in panel (a), and every orange square sits next to its blue circle.
The squares of outgassed hydrogen, outgassed carbon, and core carbon lie below their circles by more than the tolerance, for the reason given under Known limit.

**Known limit.**
On the Cartesian grid, the surface $r = R_p$ and the core boundary $r = r_{\text{core}}$ are steps of width $\Delta x$, not smooth spheres.
These steps cause small grid offsets, which become smaller from `Nx = 33` to `Nx = 129`.

The cold lid of the body is also thicker on the grid than in the 1-D model, by up to 1 cell.
The zone that melts and loses its gas then ends at a smaller radius, and less hydrogen and carbon reach the gas and the core.
In the 1-D model this zone ends at `0.84` $R_p$.
The differences to the 1-D model fall with each finer grid:

| `Nx` | Cell width [km] | Outer edge of the zone without gas [$R_p$] | $f_{\text{outgas,H}}$ too low by [%] | $f_{\text{core,C}}$ too low by [%] | $f_{\text{outgas,C}}$ too low by [%] |
|:---:|:---:|:---:|:---:|:---:|:---:|
| `33` | `3.8` | `0.79` | `26` | `19` | `46` |
| `65` | `1.9` | `0.81` | `15` | `10` | `28` |
| `129` | `0.9` | `0.82` | `6` | `4` | `13` |

The body has a large molten zone, so 12 metrics of the stored suite miss their limits for this reason, by at most `53` % of the limit.
Only 1 of them, $f_{\text{outgas,C}}$, belongs to the finest grid.
The CI run at `Nx = 65` misses 4 limits: carbon in the core, and hydrogen, carbon, and nitrogen in the gas.
$f_{\text{outgas,N}}$ is `24` % too low there (`41` % at `Nx = 33`), which is 2.3 times its limit.
The records list these metrics as known failures, with the unchanged limits and the reason.

In `metal_partitioning`, hydrogen enters metallic alloy out of silicate `XH2Om` without crediting companion oxygen to `dO_buffer`, so `closure_O_drift_nx65` checks `dO_buffer` independently against gas molecular stoichiometry.
At $R_p = 50$ km and $\Delta\text{IW} = -2.0$, low gravity keeps $\text{CO}$ pressure below graphite saturation; the zero-dimensional and control sections test active graphite precipitation.
Two reservoirs are small: in the 1-D model, $f_{\text{outgas,C}} \approx 0.024$ and $f_{\text{core,H}} \approx 0.012$.
Their `Nx = 65` tolerances (`5.5e-3` and `0.005`) are below half of these values, so a result of zero, half or double the 1-D value misses its limit.

The share of carbon that reaches the gas depends on the time steps, in `Erebus.jl` and in the 1-D model.
In each step the metal first takes carbon from the melt until both are in equilibrium, and then the melt loses most of its carbon to the gas.
The next step moves carbon from the metal to the melt again, so more steps carry more carbon from the metal to the gas.
The length of the steps while the rock is molten matters as well as their number: 55 unequal steps can carry `0.026` of the carbon to the gas, and 55 equal steps carry `0.017`.
The true rate depends on how fast carbon passes from metal to melt, and the model has no such rate.
Nitrogen and the escaped share depend on the steps too; for this body, hydrogen and the core radius do not:

| Steps in `0.55` Myr | Model | $f_{\text{outgas,C}}$ | $f_{\text{core,C}}$ | $f_{\text{outgas,H}}$ | Escaped share |
|:---:|:---:|:---:|:---:|:---:|:---:|
| `55` | 1-D | `0.017` | `0.60` | `0.51` | `0.039` |
| `94` | 1-D | `0.022` | `0.60` | `0.51` | `0.039` |
| `577` | 1-D | `0.076` | `0.56` | `0.51` | `0.025` |
| `5500` | 1-D | `0.333` | `0.30` | `0.51` | `0.011` |
| `94` | `Erebus.jl`, `Nx = 29` | `0.011` | `0.46` | `0.35` | `0.053` |
| `577` | `Erebus.jl`, `Nx = 29` | `0.042` | `0.43` | `0.38` | `0.036` |

In a body that forms earlier, hydrogen depends on the steps too.
At $t_{\text{form}} = 0.20$ Myr the 1-D model keeps `0.35` of it with `55` steps, and `0.29` with `275` and with `550` steps.

The step control reacts to small rounding differences, so the number of steps can differ between two computers.
On one computer the run with `Nx = 129` took `167` steps, and `0.0358` of the carbon reached the gas (1-D: `0.0412`).
On another it took `170` steps, and the share was `0.0392` (1-D: `0.0449`).
The difference to the 1-D model stayed at 13 %.

The comparison on this page therefore uses the same sequence of steps in both models.
It checks that both solve the same steps, not that the carbon budget is converged in time.

Inside one step, the two models still differ in one point.
Rock loses gas where its melt fraction is above a threshold: `Erebus.jl` takes this melt fraction from the step before, and the 1-D model from the same step.

!!! details "Test details"
    - Reference: `solve_volatile_planetesimal_1d` (`Nr = 200`) in `benchmarks/validation_volatile_transport.jl`.
    - Tolerance:
        - 1-D cumulative enthalpy residual: at most `1.5e-2`, with 1-D relative drifts at most `1.0e-10` for H, C, N, and S, and at most `1.0e-12` for O and Fe;
        - `Nx = 65` CI run: $r_{\text{core}}$ inside `1.5` $\Delta x$ (`2812.5` m), $T_{\text{centre}}$ inside `25.0` K, core fractions $f_{\text{core,C/S/N}}$ inside `0.055`, $f_{\text{core,H}}$ inside `0.005`, $f_{\text{outgas,H}}$ inside `0.065`, $f_{\text{outgas,N}}$ inside `8.0e-3`, $f_{\text{outgas,C}}$ inside `5.5e-3`, and escaped fraction `esc_frac_total` inside `0.020` of 1-D (each rejecting `0.0`);
        - 2-D conservation at `Nx = 65`: elemental H, C, N, and S conservation drifts and O redox-stoichiometry drift at most `5.0e-6`, iron volume drift at most `5.0e-4`, and normalized discrete thermal linear-system residual at most `1.0e-5`;
        - suite grid and timestep checks: `Nx = 129` tightens $r_{\text{core}}$ and $f_{\text{outgas,H}}$ errors relative to coarser grids, maximum drift over H, C, N, S, and O stays at most `5.0e-6`, and halving $\Delta t$ to `5000` yr changes $f_{\text{outgas,H}}$ and $f_{\text{core,C}}$ by at most `0.025`.
    - Test id: testsets "Case 2: Standalone 1-D spherical reference conservation and grid convergence" and "Case 4: Live Nx = 65 CI record, static suite record, exporter CLI, and asset catalog" in `test/test_validation_volatile_transport.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/volatile_transport.toml`.

---

## Formation-time retention and dehydration sweeps, and body-radius escape

**Why this check exists.**
This check fails if $^{26}$Al timing fails to separate early volatile-depleted bodies from late volatile-rich bodies, or if larger protoplanets fail to retain heavy gases.

**What it tests.**
Eighteen stored case entries (`16` distinct 2-D simulations, with `grid_nx65` shared at $t_{\text{form}} = 0.35$ Myr and $R_p = 50$ km) in `benchmarks/records/volatile_transport_suite.toml` span three parameter sweeps:

- magma-ocean sweep over $t_{\text{form}} \in \{0.20, 0.27, 0.35, 0.42, 2.50\}$ Myr ($R_p = 50$ km), tracking retained hydrogen $f_{\text{retained,H}}$ and core carbon $f_{\text{core,C}}$;
- hydrous chondrite sweep over $t_{\text{form}} \in \{1.10, 1.35, 1.65, 2.10, 3.00\}$ Myr ($R_p = 50$ km), tracking phyllosilicate-bound serpentine water fraction $f_{\text{bound,H}_2\text{O}} = M_{\text{bound}} / M_{\text{bound},0}$, final central temperature $T_{\text{centre}}$, and the drift of the 3-D water sum (bound, pore, atmosphere, space);
- body-radius sweep over $R_p \in \{35, 50, 150, 300\}$ km at $t_{\text{form}} = 0.35$ Myr, tracking escaped fraction `esc_frac_total`.

**How we know the right answer.**
`solve_volatile_planetesimal_1d` (`Nr = 200`) predicts the magma-ocean and radius sweeps.
`solve_hydrous_venting_sphere_1d` (`Nr = 160`) predicts the hydrous sweep.
It couples serpentine dehydration and temperature by Picard (fixed-point) iteration, contracts shell volumes with reaction density (Lagrangian shells), diffuses pore pressure radially, and drains outer-shell water through a Robin boundary.
The hydrous solver clamps surface boundary pressure continuously via $P_{\text{vent}} = \max(P_{\text{amb}}, \min(P_{\text{sat}}, P_{\text{triple}}))$ at the `611.66` Pa triple point before water Jeans escape.
Early accretion ($0.20$ Myr, magma-ocean sweep; `1.10` Myr, hydrous sweep) drives extensive magma-ocean hydrogen outgassing and interior serpentine dehydration.
Late accretion retains over `99.9`% of initial hydrogen (`2.50` Myr, magma-ocean sweep) and of phyllosilicate-bound serpentine water (`3.00` Myr, hydrous sweep); the test asserts this lower bound.
This qualitative contrast between early volatile-depleted and late hydrous planetesimals follows [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References) and [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References).
Increasing $R_p$ raises gravitational binding energy as $R_p^2$ and suppresses hydrodynamic blow-off from `35` km to `300` km ([Zahnle and Kasting, 1986](../reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium); [Young et al., 2019](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

**Why it matters.**
Accretion timing and planetesimal size set the water and carbon inventories delivered to terrestrial planets ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References); [Young et al., 2019](../reference/bibliography.md#Volatile-Degassing,-Solubility,-and-Retention)).

```@raw html
<div class="validation-fig-light">
```
![Retained hydrogen and phyllosilicate-bound serpentine water versus formation time after CAIs, and escaped fraction of outgassed volatiles versus planetesimal radius from 35 to 300 km.](../assets/validation_volatile_dichotomy_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Retained hydrogen and phyllosilicate-bound serpentine water versus formation time after CAIs, and escaped fraction of outgassed volatiles versus planetesimal radius from 35 to 300 km.](../assets/validation_volatile_dichotomy_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots retained magma-ocean hydrogen and phyllosilicate-bound serpentine water fraction (`0` to `1`) against formation time $t_{\text{form}}$ in Myr after CAIs.
The orange line and the filled squares show 1-D and 2-D magma-ocean hydrogen, the line with equal steps of `2000` yr; dashed blue lines and open circles show 1-D and 2-D bound serpentine water.
Panel (b) plots the escaped fraction `esc_frac_total` against planetesimal radius $R_p$ in km on a logarithmic axis.
The 4 orange squares sit at $R_p = 35$, `50`, `150`, and `300` km, from left to right, against 1-D $\text{H}_2$ (dotted green), total gas (solid blue), and $\text{CO}_2$ (dashed purple).
A pass: retained and bound fractions rise monotonically with $t_{\text{form}}$ in panel (a), escaped fraction falls monotonically with $R_p$ in panel (b), and every 2-D marker lies close to its 1-D curve.
The orange squares lie above the line by up to `0.08`, because the grid keeps more hydrogen, as the case above explains.

**Known limit.**
Both formation-time sweeps use instantaneous accretion at fixed radius $R_p = 50$ km (`accretion.active = false`) to isolate $^{26}$Al decay power from continuous growth.
The magma-ocean sweep has the grid error of the case above: the cold lid is thicker on the grid than in the 1-D model.
At `Nx = 65` a shift of the edge of the molten zone by one cell ($\Delta x = 1.9$ km at $r = 0.8 R_p$) changes the volume of this zone by $3 (r / R_p)^2 (\Delta x / R_p) \approx 0.07$ of the body, about as much as the `0.070` tolerance on $f_{\text{retained,H}}$.
In sub-solidus hydrous runs the vented mass is not validated, because the 2-D value does not converge with the grid.
A body that forms at `1.20` Myr and runs for `60` kyr vents these masses:

| Nodes per side | Vented mass [kg] | Part from the release of stored water [kg] |
|:---:|:---:|:---:|
| `17` | `2.7e12` | `4.2e10` |
| `25` | `2.0e13` | `1.8e13` |
| `33` | `1.1e15` | `1.1e15` |

The cause is the water that a pressure $P_f$ stores in the pores, $\rho_f \phi \beta_f P_f$ per volume of the body, with the fluid compressibility $\beta_f$ in $\text{Pa}^{-1}$.
The first time step leaves the compressibilities out, so in this step the pressure can rise without any extra water.
The later steps release this stored water again, and the vents take it from the pores.
How far the pressure rises in the first step depends on the few surface cells that are connected to the interior, and their vents open on some grids and stay closed on others.
The case uses $\beta_f = 5\times 10^{-7}\;\text{Pa}^{-1}$, about 1000 times the value of water, so a small change of the pressure moves much water.
The 1-D reference has a start pressure of its own, $10^4$ Pa, and it vents `7.9e13` kg in its first step when this pressure falls.
The flow between its shells changes their pressure, but not their pore water.
The sweep therefore validates phyllosilicate dehydration ($f_{\text{bound,H}_2\text{O}}$) and central thermal buffering ($T_{\text{centre}}$).
For the vented mass the test only checks that it equals the water that the rock lost, within `0.1`% on 2 grids.
In the hydrous sweep the released water leaves the centre, and a drier centre gets hotter, while the 1-D reference keeps this water in place.
The case $t_{\text{form}} = 1.10$ Myr ends at `938.8` K, `13.4` K above the reference and inside the limit of `15.0` K; the other 4 cases stay within `1.6` K.
Case `1.10` Myr has only `1.6` K left to its limit, so a small change of the model can make it fail.
The water sum of the 5 cases drifts by at most `1.3e-14`, which is the rounding error.
The rock of this sweep starts at `300` K, and its surroundings are at `250` K.
When the rock at the surface cools to `273` K its pore water freezes, and a surface cell without liquid water has no open vent.
The 1-D reference has no ice and vents at every surface temperature, so the 2 solvers lose their water at different times.
At cold late formation times ($t_{\text{form}} = 2.50$ Myr in the magma-ocean sweep and $t_{\text{form}} \ge 2.10$ Myr in the hydrous sweep), both solvers stay below reaction thresholds (`1.0` retention and `0.0` core carbon, checked with `atol = 1.0e-3`).

!!! details "Test details"
    - Reference: `solve_volatile_planetesimal_1d` (`Nr = 200`) and `solve_hydrous_venting_sphere_1d` (`Nr = 160`) in `benchmarks/validation_volatile_transport.jl`.
    - Tolerance:
        - magma-ocean $t_{\text{form}}$ sweep: $f_{\text{retained,H}}$ inside `0.070` and $f_{\text{core,C}}$ inside `0.055` of 1-D (`atol = 1.0e-3` at sub-threshold `2.50` Myr), with strict monotonic ordering over all 5 points enforced in `check_suite_record_static`;
        - hydrous serpentine $t_{\text{form}}$ sweep: bound water fraction $f_{\text{bound,H}_2\text{O}}$ inside `0.055` of 1-D (`atol = 1.0e-3` at sub-threshold `2.10` and `3.00` Myr), central temperature $T_{\text{centre}}$ inside `15.0` K, monotonic ordering over all 5 points, and bounded 3-D water drift at most `6.0e-3`;
        - body-radius $R_p$ sweep: escaped fraction `esc_frac_total` inside `0.050`, `0.020`, `1.5e-3`, and `3.5e-4` of 1-D for `{35, 50, 150, 300}` km (each rejecting `0.0`), with strict monotonic decrease from `35` km to `300` km enforced in `check_suite_record_static`.
    - Test id: testsets "Case 2: Standalone 1-D spherical reference conservation and grid convergence" and "Case 4: Live Nx = 65 CI record, static suite record, exporter CLI, and asset catalog" in `test/test_validation_volatile_transport.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check benchmarks/records/volatile_transport_suite.toml`.

---

## Midpoint checkpoint restart and one-switch-off controls

**Why this check exists.**
This check fails if JLD2 restart drops graphite, alloy, atmospheric, or escaped volatiles, if `simulation_loop` ignores `restart_from`, or if tolerances pass a run with one coupling switch off.

**What it tests.**
`evaluate_checkpoint_restart_parity` compares an uninterrupted `38`-step 2-D run (`Nx = 21`, $R_p = 50$ km, `Xfe_bulk = 0.04`, $\Delta\text{IW} = -6.5$, `escape.active = true`) against a run restarted from `output_00030.jld2` (`8` resumed telemetry steps) and against a tampered step-`30` checkpoint holding the step-`20` physical state.
Core carbon, outgassed hydrogen, solid graphite, and escaped gas all grow strictly between step `30` and step `38`.
Next, `evaluate_discrimination_controls` runs 2-D `Erebus.jl` and 0-D magma-ocean equilibrium controls with one physical coupling switch turned off at a time:

- `metal_partition.active = false` zeroes core carbon and sulfur ($f_{\text{core,C}} = 0$, $f_{\text{core,S}} = 0$, over `5` times the `Nx = 65` core-fraction tolerance `0.055`);
- `magma_degassing.active = false` zeroes surface outgassing ($f_{\text{outgas,H}} = 0$, over `5` times the `Nx = 65` outgassed-hydrogen tolerance `0.065`);
- `graphite_saturation = false` in 0-D `solve_magma_ocean_volatile_partitioning` ($1.2 \times 10^{20}$ kg embryo carbon) eliminates solid graphite (`f_graphite_C = 0` versus `> 0.10`) and raises $P_{\text{CO}}$ over `1.5` times, while 2-D `Erebus.jl` at $\Delta\text{IW} = -6.5$ precipitates `f_graphite_C > 0.05`, inside `0.10` of the 1-D model (this run has 41 nodes, because cells of 4.3 km give `0.12` less than the 1-D model);
- `atmosphere.crossover_active = false` zeroes heavy-species escape (`M_esc_heavy = 0`) while light $\text{H}_2$ still escapes; with the switch on, the escaped mass of heavy gases agrees with the 1-D model inside 10 %;
- shifting $\Delta\text{IW}$ from `-3` to `+3.5` flips gas speciation from $\text{CO} + \text{H}_2$ ($P_{\text{CO}} / P_{\text{CO}_2} > 100$) to $\text{CO}_2 + \text{H}_2\text{O}$ ($P_{\text{CO}_2} / P_{\text{CO}} > 4$) by the exact analytical factor $10^{3.25} \approx 1778$.

**How we know the right answer.**
Deterministic checkpoint serialization preserves `X_graphite_m`, `Xfe_*_m`, `M_atm`, `M_escaped`, `m_graphite`, and `dO_buffer` identically over the `8` resumed steps from step `30` to step `38`, whereas stamping the step-`20` state as step `30` changes the step-`38` inventories.
Each one-switch-off control follows from mass balance or gas-phase redox equilibrium ($r_{\text{H}} \propto f_{\text{O}_2}^{1/2}$ and $r_{\text{CO}_2} \propto f_{\text{O}_2}^{1/2}$, giving $10^{0.5 \times 6.5} = 10^{3.25}$).

**Why it matters.**
Long campaigns depend on exact JLD2 restarts, and one-switch-off controls confirm that tolerances reject decoupled physics.

**How to read the plot.**
This case has no figure: the restart check compares 2 state vectors number by number, and each control compares one reservoir with zero or with the baseline, as listed in the Test details box.

**Known limit.**
In 2-D `vent_and_degas`, magma-ocean degassing calls `solve_magma_ocean_volatile_partitioning` with its default `graphite_saturation = true` rather than forwarding `volatiles.graphite_saturation`, so the `graphite_saturation = false` switch is tested directly on the 0-D equilibrium solver.

!!! details "Test details"
    - Reference: uninterrupted 2-D state vector (`evaluate_checkpoint_restart_parity`) and coupled 2-D baseline versus one-switch-off controls (`evaluate_discrimination_controls`) in `benchmarks/validation_volatile_transport.jl`.
    - Tolerance:
        - midpoint checkpoint restart (`output_00030.jld2`): `8` resumed steps to step `38`, maximum relative drift at most `1.0e-13` over all H, C, N, S, O, Fe, graphite, atmosphere, and escaped reservoirs, and tampered step-`30` checkpoint difference of at least `0.05` at step `38`;
        - one-switch-off controls: `no_metal_part` and `no_degas` exceed `5` times the `Nx = 65` tolerances (`0.055` and `0.065`), `no_graphite` drops `f_graphite_C` to `0.0` (while coupled 1-D and 2-D runs at $\Delta\text{IW} = -6.5$ precipitate `f_graphite_C > 0.05`), `no_crossover` yields exact `0.0` heavy escape, and $\Delta\text{IW} = -3$ versus `+3.5` shifts $\text{H}_2/\text{H}_2\text{O}$ and $\text{CO}/\text{CO}_2$ by $10^{3.25}$ inside `rtol = 1.0e-5`.
    - Test id: testset "Case 3: Midpoint JLD2 restart continuity and 5 one-switch-off controls" in `test/test_validation_volatile_transport.jl`.
    - Command: `julia --project -e 'using Test; include("test/test_validation_volatile_transport.jl")'`.

---

## What the model leaves out

- Empirical sintering compaction (`porosity.model = :henke2012`) is decoupled from `[volatiles]`, `[venting]`, `[magma_degassing]`, and `[metal_partition]`, and `validate_config` rejects combining them.
- Volatile runs therefore use `porosity.model = :none`, while dry sintering is validated separately in [Porous Shell](porous_shell.md).
- Dynamic mantle oxygen-fugacity evolution (`redox.active = false`) is off here so 1-D and 2-D runs share a fixed $\Delta\text{IW}$ buffer, and `dO_buffer` acts as an unbounded rock oxygen reservoir (`Fe/FeO`) rather than tracking finite `FeO` depletion.
- Multi-band radiative transfer (`atmosphere.mode = :isothermal`) and stellar XUV blow-off (`escape.xuv_driven = false`) are off to isolate solubility and crossover escape.
- Kinetic magma bubble rise (`magma_degassing.mode = :equilibrium`) is omitted in favour of instantaneous melt-atmosphere equilibrium in the molten outer shell, where `vent_and_degas` always applies CCO graphite saturation (`graphite_saturation = true`; [French, 1966](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
- Sub-solidus Darcy venting (`venting.mode = :darcy_sink`) takes at most the liquid pore water of a surface cell above the smallest porosity in 1 step, so the grid and the time step limit how fast the interior can lose its water.

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: volatile_transport -->
```

**Validation record**: `benchmarks/records/volatile_transport.toml` (Source commit `1355dfe5`, config SHA-256 `e4c51504e81b`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `volatile_mo_r50_t0.35_iwm2` | Cumulative relative thermal enthalpy residual of the 1-D spherical reference | 1D | `4.8150e-03` | `0.0000e+00` | `<= 1.50e-02` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Volume-equivalent 3-D metallic core radius against 1-D reference (Nx=65) | 65 | `2.4736e+04` | `2.5750e+04` | `atol=2.81e+03, rtol=0.00e+00` | m | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Median final central rock temperature against 1-D reference (Nx=65) | 65 | `1.4367e+03` | `1.4356e+03` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary carbon sequestered in metallic alloy (Nx=65) | 65 | `5.3895e-01` | `5.9872e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary sulfur sequestered in metallic alloy (Nx=65) | 65 | `4.9399e-01` | `5.4460e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary nitrogen sequestered in metallic alloy (Nx=65) | 65 | `4.9832e-01` | `5.4328e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary hydrogen sequestered in metallic alloy (Nx=65) | 65 | `1.3376e-02` | `1.1665e-02` | `atol=5.00e-03, rtol=0.00e+00` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary hydrogen outgassed to atmosphere and space (Nx=65) | 65 | `4.4072e-01` | `5.1756e-01` | `atol=6.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary carbon outgassed to atmosphere and space (Nx=65) | 65 | `1.7191e-02` | `2.3783e-02` | `atol=5.50e-03, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `volatile_mo_r50_t0.35_iwm2` | Fraction of planetary nitrogen outgassed to atmosphere and space (Nx=65) | 65 | `6.0567e-02` | `7.9314e-02` | `atol=8.00e-03, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `volatile_mo_r50_t0.35_iwm2` | Escaped fraction of total outgassed volatile mass against 1-D reference (Nx=65) | 65 | `4.2909e-02` | `3.7564e-02` | `atol=2.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Relative 3-D elemental hydrogen conservation drift over all five reservoirs (Nx=65) | 65 | `3.4514e-07` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Relative 3-D elemental carbon conservation drift including graphite (Nx=65) | 65 | `1.2537e-14` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Relative 3-D elemental nitrogen conservation drift over all reservoirs (Nx=65) | 65 | `7.4005e-12` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Relative 3-D elemental sulfur conservation drift over all reservoirs (Nx=65) | 65 | `1.7066e-12` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Relative 3-D redox oxygen buffer stoichiometric drift against gas species (Nx=65) | 65 | `9.2431e-13` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Relative 3-D iron volume conservation drift (Nx=65) | 65 | `1.2979e-14` | `0.0000e+00` | `<= 5.00e-04` | dimensionless | **PASS** |
| `volatile_mo_r50_t0.35_iwm2` | Normalized discrete residual of the spherical thermal linear system on the final step (Nx=65) | 65 | `3.3411e-07` | `0.0000e+00` | `<= 1.00e-05` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: volatile_transport -->
```

!!! warning "The stored values of the hydrous sweep differ from the present code"
    The final central temperature of the case `hyd_tf1p10` is `925.85` K in the record.
    The present code gives `938.8` K, which is still inside the limit of `15.0` K around the reference.
    The check of the record reads the stored values only; `scripts/run_validation_volatile_transport.jl` runs the cases again.
    The known limit of the formation-time sweeps on this page explains the difference.

```@raw html
<!-- VALIDATION_RECORD_START: volatile_transport_suite -->
```

**Validation record**: `benchmarks/records/volatile_transport_suite.toml` (Source commit `1355dfe5`, config SHA-256 `e39c4eeeee9c`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `grid_nx33` | Volume-equivalent 3-D metallic core radius against 1-D reference (Nx=33) | 33 | `2.3251e+04` | `2.5750e+04` | `atol=5.62e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx33` | Median final central rock temperature against 1-D reference (Nx=33) | 33 | `1.4513e+03` | `1.4260e+03` | `atol=4.00e+01, rtol=0.00e+00` | K | **PASS** |
| `grid_nx33` | Fraction of planetary carbon sequestered in metallic alloy (Nx=33) | 33 | `4.8655e-01` | `5.9816e-01` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx33` | Fraction of planetary sulfur sequestered in metallic alloy (Nx=33) | 33 | `4.4953e-01` | `5.4483e-01` | `atol=1.00e-01, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx33` | Fraction of planetary hydrogen outgassed to atmosphere and space (Nx=33) | 33 | `3.8214e-01` | `5.1556e-01` | `atol=1.20e-01, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx33` | Fraction of planetary carbon outgassed to atmosphere and space (Nx=33) | 33 | `1.3418e-02` | `2.4877e-02` | `atol=7.50e-03, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx33` | Escaped fraction of total outgassed volatile mass against 1-D reference (Nx=33) | 33 | `5.5188e-02` | `4.0506e-02` | `atol=3.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx33` | Maximum relative 3-D elemental conservation and redox-stoichiometry drift over H, C, N, S, and O (Nx=33) | 33 | `2.8376e-07` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `grid_nx65` | Volume-equivalent 3-D metallic core radius against 1-D reference (Nx=65) | 65 | `2.4736e+04` | `2.5750e+04` | `atol=2.81e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx65` | Median final central rock temperature against 1-D reference (Nx=65) | 65 | `1.4367e+03` | `1.4356e+03` | `atol=2.50e+01, rtol=0.00e+00` | K | **PASS** |
| `grid_nx65` | Fraction of planetary carbon sequestered in metallic alloy (Nx=65) | 65 | `5.3895e-01` | `5.9872e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx65` | Fraction of planetary sulfur sequestered in metallic alloy (Nx=65) | 65 | `4.9399e-01` | `5.4460e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx65` | Fraction of planetary hydrogen outgassed to atmosphere and space (Nx=65) | 65 | `4.4072e-01` | `5.1756e-01` | `atol=6.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx65` | Fraction of planetary carbon outgassed to atmosphere and space (Nx=65) | 65 | `1.7191e-02` | `2.3783e-02` | `atol=5.50e-03, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx65` | Escaped fraction of total outgassed volatile mass against 1-D reference (Nx=65) | 65 | `4.2909e-02` | `3.7564e-02` | `atol=2.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx65` | Maximum relative 3-D elemental conservation and redox-stoichiometry drift over H, C, N, S, and O (Nx=65) | 65 | `3.4514e-07` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `grid_nx129` | Volume-equivalent 3-D metallic core radius against 1-D reference (Nx=129) | 129 | `2.5195e+04` | `2.5750e+04` | `atol=1.41e+03, rtol=0.00e+00` | m | **PASS** |
| `grid_nx129` | Median final central rock temperature against 1-D reference (Nx=129) | 129 | `1.4312e+03` | `1.4305e+03` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `grid_nx129` | Fraction of planetary carbon sequestered in metallic alloy (Nx=129) | 129 | `5.5850e-01` | `5.8142e-01` | `atol=4.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx129` | Fraction of planetary sulfur sequestered in metallic alloy (Nx=129) | 129 | `5.2323e-01` | `5.4455e-01` | `atol=4.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx129` | Fraction of planetary hydrogen outgassed to atmosphere and space (Nx=129) | 129 | `4.8464e-01` | `5.1735e-01` | `atol=4.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx129` | Fraction of planetary carbon outgassed to atmosphere and space (Nx=129) | 129 | `3.5753e-02` | `4.1243e-02` | `atol=4.00e-03, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `grid_nx129` | Escaped fraction of total outgassed volatile mass against 1-D reference (Nx=129) | 129 | `3.3027e-02` | `3.2259e-02` | `atol=1.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `grid_nx129` | Maximum relative 3-D elemental conservation and redox-stoichiometry drift over H, C, N, S, and O (Nx=129) | 129 | `3.7543e-07` | `0.0000e+00` | `<= 5.00e-06` | dimensionless | **PASS** |
| `dt_half_nx65` | Fraction of planetary hydrogen outgassed to atmosphere and space at half timestep (Nx=65) | 65 | `4.5338e-01` | `5.1518e-01` | `atol=6.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `dt_half_nx65` | Fraction of planetary carbon sequestered in metallic core at half timestep (Nx=65) | 65 | `5.1411e-01` | `5.7522e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `mo_tf0p20` | Interior retained hydrogen fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `3.3503e-01` | `2.8546e-01` | `atol=7.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `mo_tf0p20` | Core-sequestered carbon fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `5.8890e-01` | `6.1819e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `mo_tf0p27` | Interior retained hydrogen fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `4.2451e-01` | `3.6448e-01` | `atol=7.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `mo_tf0p27` | Core-sequestered carbon fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `5.4761e-01` | `5.7167e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `mo_tf0p35` | Interior retained hydrogen fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `5.5928e-01` | `4.8244e-01` | `atol=7.00e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `mo_tf0p35` | Core-sequestered carbon fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `5.3895e-01` | `5.9872e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `mo_tf0p42` | Interior retained hydrogen fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `6.4005e-01` | `5.5815e-01` | `atol=7.00e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `mo_tf0p42` | Core-sequestered carbon fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `5.0007e-01` | `5.6169e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **KNOWN FAIL** |
| `mo_tf2p50` | Interior retained hydrogen fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-03, rtol=0.00e+00` | dimensionless | **PASS** |
| `mo_tf2p50` | Core-sequestered carbon fraction in the magma-ocean formation-time sweep (Nx=65) | 65 | `0.0000e+00` | `0.0000e+00` | `atol=1.00e-03, rtol=0.00e+00` | dimensionless | **PASS** |
| `hyd_tf1p10` | Retained phyllosilicate-bound water fraction in the serpentine dehydration sweep (Nx=65) | 65 | `3.6960e-01` | `3.3817e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `hyd_tf1p10` | Median final central rock temperature in the hydrous serpentine sweep (Nx=65) | 65 | `9.3882e+02` | `9.2545e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `hyd_tf1p10` | Relative drift of the 3-D water sum in the hydrous venting sweep (Nx=65) | 65 | `1.2835e-14` | `0.0000e+00` | `<= 6.00e-03` | dimensionless | **PASS** |
| `hyd_tf1p35` | Retained phyllosilicate-bound water fraction in the serpentine dehydration sweep (Nx=65) | 65 | `5.6882e-01` | `5.5579e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `hyd_tf1p35` | Median final central rock temperature in the hydrous serpentine sweep (Nx=65) | 65 | `7.9875e+02` | `7.9725e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `hyd_tf1p35` | Relative drift of the 3-D water sum in the hydrous venting sweep (Nx=65) | 65 | `4.7189e-15` | `0.0000e+00` | `<= 6.00e-03` | dimensionless | **PASS** |
| `hyd_tf1p65` | Retained phyllosilicate-bound water fraction in the serpentine dehydration sweep (Nx=65) | 65 | `9.0161e-01` | `8.9942e-01` | `atol=5.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `hyd_tf1p65` | Median final central rock temperature in the hydrous serpentine sweep (Nx=65) | 65 | `7.7243e+02` | `7.7208e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `hyd_tf1p65` | Relative drift of the 3-D water sum in the hydrous venting sweep (Nx=65) | 65 | `2.6426e-15` | `0.0000e+00` | `<= 6.00e-03` | dimensionless | **PASS** |
| `hyd_tf2p10` | Retained phyllosilicate-bound water fraction in the serpentine dehydration sweep (Nx=65) | 65 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-03, rtol=0.00e+00` | dimensionless | **PASS** |
| `hyd_tf2p10` | Median final central rock temperature in the hydrous serpentine sweep (Nx=65) | 65 | `6.5083e+02` | `6.4978e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `hyd_tf2p10` | Relative drift of the 3-D water sum in the hydrous venting sweep (Nx=65) | 65 | `0.0000e+00` | `0.0000e+00` | `<= 6.00e-03` | dimensionless | **PASS** |
| `hyd_tf3p00` | Retained phyllosilicate-bound water fraction in the serpentine dehydration sweep (Nx=65) | 65 | `1.0000e+00` | `1.0000e+00` | `atol=1.00e-03, rtol=0.00e+00` | dimensionless | **PASS** |
| `hyd_tf3p00` | Median final central rock temperature in the hydrous serpentine sweep (Nx=65) | 65 | `4.4694e+02` | `4.4646e+02` | `atol=1.50e+01, rtol=0.00e+00` | K | **PASS** |
| `hyd_tf3p00` | Relative drift of the 3-D water sum in the hydrous venting sweep (Nx=65) | 65 | `1.8875e-16` | `0.0000e+00` | `<= 6.00e-03` | dimensionless | **PASS** |
| `esc_r35` | Escaped fraction of total outgassed volatile mass in the body-radius sweep (Nx=65) | 65 | `1.4014e-01` | `1.1857e-01` | `atol=5.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `esc_r50` | Escaped fraction of total outgassed volatile mass in the body-radius sweep (Nx=65) | 65 | `4.2909e-02` | `3.7564e-02` | `atol=2.00e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `esc_r150` | Escaped fraction of total outgassed volatile mass in the body-radius sweep (Nx=65) | 65 | `2.7765e-03` | `2.5398e-03` | `atol=1.50e-03, rtol=0.00e+00` | dimensionless | **PASS** |
| `esc_r300` | Escaped fraction of total outgassed volatile mass in the body-radius sweep (Nx=65) | 65 | `6.7295e-04` | `6.2494e-04` | `atol=3.50e-04, rtol=0.00e+00` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: volatile_transport_suite -->
```
