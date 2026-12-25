# Aqueous Geochemistry and Stable Isotopes

## What this page checks

This page checks how `Erebus.jl` tracks saline-brine freezing-point depression, carbonate carbon-oxygen-cation evolution, triple-oxygen water-rock exchange, magnesium drawdown, and iron redox state.
Validation here means that we compare `Erebus.jl` against closed-form isotope laws, an independent 400-step Runge-Kutta solver, and published meteorite benchmarks.
We also run a paired 2-D saline-brine regression check against a frozen pure-water control.
Every continuous integration (CI) run executes all 4 cases, including the live 2-D saline-brine and frozen pure-water simulations at `Nx = 25`.
Without these checks, the solver could miss sub-zero brine flow, invert carbon-oxygen isotope slopes, violate advective triple-oxygen balance, or misread JLD2 snapshots.

### The physics in brief

Carbonaceous chondrite parent bodies accreted water ice, anhydrous silicates, carbon-bearing ices and organics, and iron metal and sulfides beyond the snowline.
Dissolved salts such as $\text{NaCl}$ depress the pore-water freezing point below $273.0$ K down to the eutectic temperature $251.55$ K ([Marion, 2001](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Matsumoto et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
Liquid brines drive Darcy pore-fluid flow and silicate hydration even at $266$ K, where pure water remains frozen.
During aqueous alteration, carbonate minerals record fluid temperature, carbon speciation, redox evolution, and fluid-rock oxygen exchange ([Bhattacharjee et al., 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Guo and Eiler, 2007](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Fujiya et al., 2019](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Kita et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).

### How the page is laid out

This page presents 4 validation cases, the shared model limits, and the full CI record:

- Carbon, oxygen, and manganese-to-iron discrimination among 3 parent-body hypotheses (H1, H2, and H3).
- Triple-oxygen advective exchange against an independent 400-step solver, magnesium drawdown, and ternary iron redox (H4).
- Coupled 2-D sub-zero saline-brine transport and the JLD2 snapshot isotope bridge (`Nx = 25`).
- A frozen pure-water control run at identical initial temperature (`Nx = 25`).
- What the model leaves out.
- All recorded values.

## Terms on this page

- Carbon-13 isotope ratio $\delta^{13}\text{C}$, in permil (parts per thousand relative to Vienna Pee Dee Belemnite, VPDB): the relative excess of $^{13}\text{C}/^{12}\text{C}$ in dissolved inorganic carbon (DIC) or carbonate.
- Oxygen isotope ratios $\delta^{18}\text{O}$ and $\delta^{17}\text{O}$, in permil (relative to Vienna Standard Mean Ocean Water, VSMOW): the relative excesses of $^{18}\text{O}/^{16}\text{O}$ and $^{17}\text{O}/^{16}\text{O}$ in water, rock, or carbonate.
- Logarithmic triple-oxygen anomaly $\Delta'^{17}\text{O}$, in permil: $\Delta'^{17}\text{O} = \delta'^{17}\text{O} - \beta\,\delta'^{18}\text{O}$ with $\delta' = 1000\ln(1 + \delta/1000)$ and reference slope $\beta = 0.528$ ([Young et al., 2016](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
- Hydration progress $p$, dimensionless: the molar ratio of reacted silicate oxygen to initial liquid-water oxygen ($0 \le p < 3.5$ for serpentine stoichiometry).
- Carbon oxidation fraction $f_{\text{ox}}$, dimensionless: the fraction of reduced carbon ($\text{CO}$ or $\text{CH}_4$) oxidized to aqueous $\text{CO}_2$ during closed-system cooling.
- Carbonate cation ratio $\text{Mn/Fe}$, dimensionless: the molar manganese-to-iron ratio recorded in precipitating dolomite or breunnerite as $\text{Fe}^{3+}$ reduction lowers fluid $\text{Mn}^{2+}/\text{Fe}^{2+}$.
- Remaining fluid iron fraction $F_{\text{Fe,rem}}$, dimensionless: the unprecipitated fraction of the fluid cation pool in the Rayleigh partition law.
- Magnesium-25 isotope ratio $\delta^{25}\text{Mg}$, in permil: the relative excess of $^{25}\text{Mg}/^{24}\text{Mg}$ in residual fluid during phyllosilicate uptake ([Yoshimura et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
- Non-sulfide iron valence $V_{\text{Fe}}^{\text{nS}}$, dimensionless: the mean oxidation state of iron outside sulfide phases, separating metallic $\text{Fe}^0$ and oxidized $\text{Fe}^{2+}/\text{Fe}^{3+}$ ([Grewal and Zhang, 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).
- Brine salinity $w_{\text{salt}}$, dimensionless: dissolved salt mass fraction (`0.20` here), which sets the effective ice melting temperature $T_{\text{melt}}$ in K.
- Cumulative Darcy flux length `WR_flux_m`, in m: time-integrated pore-fluid Darcy path per unit solid rock mass (`WR_cum = WR_flux_m / L` for path length $L = 2.0$ m).
- Hydrated silicate fraction $X_W$ (`XWsolidm`), dimensionless: the molar fraction of serpentine in rock markers ($0$ dry, $1$ pure serpentine).
- Ivuna-type (CI) and Mighei-type (CM) chondrites: aqueously altered carbonaceous meteorite groups with contrasting carbonate isotope trends.

---

## Hypothesis discrimination among CI cooling, CM methanogenesis, and primordial CO2-ice mixing

**Why this check exists.**
This check fails if `Erebus.jl` produces the wrong sign on carbonate $\delta^{13}\text{C}$-$\delta^{18}\text{O}$ slopes, breaks $\text{Mn/Fe}$ redox coupling, or uses linear delta mixing instead of exact $^{13}\text{C}$ atom-fraction conservation.

**What it tests.**
Three competing explanations for heavy chondritic carbonates run through `run_aqueous_isotope_trajectory` and `co2_ice_dilution_13C`:

- Hypothesis H1 (CI closed-system cooling and carbon oxidation): temperature cools from $291.0$ K to $253.0$ K while $p$ rises from `0.30` to `2.40`.
  Over the same path, $f_{\text{ox}}$ rises from `0.15` to `0.88` and $F_{\text{Fe,rem}}$ drops from `0.95` to `0.45`.
- Hypothesis H2 (CM open-system methanogenesis): temperature stays at $301.15$ K while $p$ rises from `0.72` to `1.19` with $K = 0.66$ and $\alpha = 0.910$.
- Hypothesis H3 (primordial $^{13}\text{C}$-rich $\text{CO}_2$-ice dilution): mixing fraction $f_{\text{CO2}}$ sweeps from `0.0` to `1.0` at $291.0$ K and constant $\text{Mn/Fe}$.
  The end-members are $+80.0$ permil $\text{CO}_2$ ice and $-30.0$ permil organics.

We check 5 recorded metrics: the H1 pooled carbonate $\delta^{13}\text{C}$ drop (`47.92` permil) and the H1 carbonate $\text{Mn/Fe}$ drop (`5.642`).
We also check the H2 calcite $\delta^{13}\text{C}$ rise (`26.66` permil), the H2 water $\delta^{18}\text{O}$ drop (`6.036` permil), and the H3 offset at $f_{\text{CO2}} = 0.5$ (`-0.03344` permil).

**How we know the right answer.**
The H1 pooled $\delta^{13}\text{C}$ and $\text{Mn/Fe}$ drops follow the closed-form Rayleigh oxidation and partition laws of [Bhattacharjee et al. (2026)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).
Carbonate-$\text{CO}_2$ offsets come from [Bhattacharjee et al. (2025)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).
The H2 calcite rise (`39.10` to `65.76` permil) and water $\delta^{18}\text{O}$ drop (`7.85` to `1.82` permil, `6.03` permil difference) match Eq. 4 and the closed-box hydration model of [Guo and Eiler (2007)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).
The H3 mixing offset (`-0.03344` permil at $f_{\text{CO2}} = 0.5$) follows from exact $^{13}\text{C}/(^{12}\text{C} + ^{13}\text{C})$ atom-fraction conservation on the VPDB scale (`0.0111802`).
The $+80$ and $-30$ permil end-members come from [Fujiya et al. (2019)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).

!!! details "Exact 13C atom-fraction mixing law for H3"
    Converting each end-member $\delta_i$ to its isotopic ratio $R_i = R_{\text{VPDB}}(1 + \delta_i/1000)$ yields atom fraction $F_i = R_i / (1 + R_i)$.
    Exact carbon conservation gives $F_{\text{mix}} = f_{\text{CO2}} F_{\text{ice}} + (1 - f_{\text{CO2}}) F_{\text{org}}$, which converts back via $\delta_{\text{exact}} = 1000((F_{\text{mix}} / (1 - F_{\text{mix}})) / R_{\text{VPDB}} - 1)$.
    Because $F(R)$ is slightly concave, $\delta_{\text{exact}}$ lies `-0.03344` permil below the linear delta average (`+25.0` permil) at $f_{\text{CO2}} = 0.5$.

**Why it matters.**
Paired $\delta^{13}\text{C}$-$\delta^{18}\text{O}$ and $\delta^{13}\text{C}$-$\text{Mn/Fe}$ slopes distinguish internal redox processing on CI parent bodies from open-system CM methanogenesis and outer-Solar-System $\text{CO}_2$-ice inheritance ([Bhattacharjee et al., 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation); [Fujiya et al., 2023](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).

```@raw html
<div class="validation-fig-light">
```
![Three-panel hypothesis discrimination comparing H1 CI cooling with carbon oxidation, H2 CM methanogenesis, H3 primordial CO2-ice mixing, and H4 closed-box versus advective triple-oxygen exchange.](../assets/validation_aqueous_isotopes_hypotheses_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Three-panel hypothesis discrimination comparing H1 CI cooling with carbon oxidation, H2 CM methanogenesis, H3 primordial CO2-ice mixing, and H4 closed-box versus advective triple-oxygen exchange.](../assets/validation_aqueous_isotopes_hypotheses_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots carbonate $\delta^{13}\text{C}$ against carbonate $\delta^{18}\text{O}$.
H1 (solid blue, circle to triangle) slopes positively as both isotopes drop, H2 (dashed orange, square to diamond) slopes negatively, and H3 (dotted purple) spans $\delta^{13}\text{C}$ at fixed $\delta^{18}\text{O}$.
Panel (b) plots carbonate $\delta^{13}\text{C}$ against molar $\text{Mn/Fe}$: H1 shows a steep positive redox correlation while H3 remains vertical at constant $\text{Mn/Fe}$.
Panel (c) belongs to the next case and compares closed-box (solid green) against advective (dashed blue) triple-oxygen carbonate curves.
A pass means every curve keeps its expected slope direction and matches the analytical and published endpoint shifts within tolerance.

**Known limit.**
H1, H2, and H3 evaluate decoupled geochemical trajectories without feeding precipitated carbonate mass or latent heat back into the 2-D continuity or energy equations.

!!! details "Test details"
    - Reference: `expected_metric_references` in `benchmarks/validation_aqueous_isotopes.jl`, [Bhattacharjee et al. (2025, 2026)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), [Guo and Eiler (2007)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), and [Fujiya et al. (2019)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).
    - Tolerance:
        - H1 pooled $\delta^{13}\text{C}$ drop: `47.92` permil (`atol = 0.1`, `rtol = 1e-3`);
        - H1 carbonate $\text{Mn/Fe}$ drop: `5.642` (`atol = 1e-3`, `rtol = 1e-3`);
        - H2 calcite $\delta^{13}\text{C}$ rise: `26.66` permil (`atol = 0.15`, `rtol = 5e-3`);
        - H2 water $\delta^{18}\text{O}$ drop: `6.03` permil (`atol = 0.1`, `rtol = 5e-3`);
        - H3 exact-minus-linear offset at $f_{\text{CO2}} = 0.5$: `-0.03344` permil (`atol = 1e-5`, `rtol = 1e-3`).
    - Test id: testsets in `test/test_aqueous_isotope_evolution.jl` and `test/test_validation_aqueous_isotopes.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_aqueous_isotopes.jl")'`.

---

## Advective triple-oxygen exchange, magnesium drawdown, and ternary iron redox

**Why this check exists.**
This check fails if the $2 \times 2$ matrix-exponential advective step drifts from the coupled oxygen-exchange differential equations, leaks oxygen in a closed cell, miscomputes phyllosilicate $\delta^{25}\text{Mg}$ fractionation, or misreports non-sulfide iron valence.

**What it tests.**
Four quantitative checks run in `evaluate_aqueous_isotopes_benchmark`:

- One advective step (`step_advective_water_rock_triple_O`) runs at $315.0$ K, $R_O = 0.7$, $k_{\text{ex}} = 6.0 \times 10^{-11}$ s$^{-1}$, $\Delta t = 10^{10}$ s, and $\Delta(W/R)_O = 0.56$.
  We compare its output against an independent 400-step classical fourth-order Runge-Kutta (RK4) solver.
- A zero-flush closed cell ($\Delta(W/R)_O = 0$) checks conservation of the total oxygen invariant $R_O \delta'^{18}\text{O}_w + \delta'^{18}\text{O}_r$.
- Phyllosilicate magnesium uptake (`phyllosilicate_mg_drawdown`) checks residual fluid $\delta^{25}\text{Mg}$ at `80` percent magnesium removal (`alpha_25Mg_phy = 1.00024`).
- Ternary iron redox (`compute_marker_nonsulfide_iron_redox`) checks CI/Ryugu non-sulfide iron valence $V_{\text{Fe}}^{\text{nS}}$ for `35` percent sulfide iron and `65` percent oxidized iron (`63` percent $\text{Fe}^{3+}$).

**How we know the right answer.**
`_rk4_coupled_2x2` in `benchmarks/validation_aqueous_isotopes.jl` integrates the coupled logarithmic-space advective equations of [Young (2001)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) and [Palguta et al. (2010)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) independently without calling `Erebus.jl`, agreeing with the exact matrix exponential well inside `1.0e-7` permil (see the recorded table below).
In a closed cell, exact conservation requires zero drift (`<= 1e-11` permil).
The Rayleigh law gives fluid $\delta^{25}\text{Mg} = 1000(0.20^{0.00024} - 1) = -0.3862$ permil ([Yoshimura et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), and the CI/Ryugu benchmark gives $V_{\text{Fe}}^{\text{nS}} = 2.63$ ([Grewal and Zhang, 2026](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)).

**Why it matters.**
Closed-box hydration and advective fluid flushing trace opposite paths in $\Delta'^{17}\text{O}$-$\delta^{18}\text{O}$ space ([Kita et al., 2024](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation)), while magnesium isotopes and non-sulfide iron valence constrain phyllosilicate growth and redox state in CI and Ryugu samples.

**How to read the plot.**
Panel (c) of the first figure compares the closed-box curve (solid green) against the advective curve (dashed blue).
The closed-box curve declines monotonically with hydration progress $p$, while the advective curve dips on initial silicate exchange and rebounds toward heavy inflow water.
A pass means the closed-box curve drops below $\Delta'^{17}\text{O} = 0$, the advective curve rebounds above `2.0` permil, and all 4 scalar metrics pass.

**Known limit.**
`step_advective_water_rock_triple_O` holds $T$, $R_O$, $k_{\text{ex}}$, and inflow composition constant over each step, and `phyllosilicate_mg_drawdown` assumes constant fractionation factor $\alpha_{25}$.

!!! details "Test details"
    - Reference: `_rk4_coupled_2x2`, [Young (2001)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), [Palguta et al. (2010)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), [Yoshimura et al. (2024)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), and [Grewal and Zhang (2026)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation).
    - Tolerance:
        - advective matrix-exponential versus 400-step RK4: at most `1.0e-7` permil;
        - zero-flush closed-cell conservation drift: at most `1.0e-11` permil;
        - 80 percent Mg drawdown fluid $\delta^{25}\text{Mg}$ shift: `-0.3862` permil (`atol = 5e-3`, `rtol = 5e-3`);
        - CI/Ryugu non-sulfide iron valence $V_{\text{Fe}}^{\text{nS}}$: `2.63` (`atol = 0.02`, `rtol = 5e-3`).
    - Test id: testsets in `test/test_aqueous_isotope_evolution.jl` and `test/test_validation_aqueous_isotopes.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_aqueous_isotopes.jl")'`.

---

## Coupled 2-D sub-zero saline-brine transport and JLD2 snapshot isotope bridge

**Why this check exists.**
This check fails if the 2-D solver ignores `brine_freezing_active`, leaves pore water frozen at $266$ K, fails to accumulate `WR_flux_m`, or breaks JLD2 snapshot ordering and spherical shell weighting in `analyze_snapshot_isotopes`.

**What it tests.**
A $50$ km porous sphere (`Nx = 25`, $120$ km box, `spherical_metric = true`, `spherical_flow = true`) runs for 4 steps from $T_{\text{init}} = 266.0$ K.
The run sets `w_salt_brine = 0.20` and `brine_freezing_active = true`, saving a JLD2 snapshot at every step.
We pass the saved JLD2 paths into `analyze_snapshot_isotopes` over the inner shell ($r / R_p \le 0.6$, $L = 2.0$ m) in `:lagrangian` mode with advective oxygen exchange.
Four metrics are pinned: the depressed brine liquidus $T_{\text{melt}} = 256.47$ K, inner-shell `WR_flux_m`, advective carbonate $\delta^{18}\text{O}$ shift, and inner-shell hydrated silicate fraction $X_W$.

**How we know the right answer.**
At $w_{\text{salt}} = 0.20$, `effective_fluid_melting_temperature` implements the freezing-point depression curve of [Hall et al. (1988)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) capped at the $251.55$ K eutectic of [Marion (2001)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), giving $T_{\text{melt}} = 256.47$ K.
This places the $266.0$ K interior $9.5$ K above the brine liquidus, while the $170$ K boundary freezes the outer shell below $256.47$ K.
Liquid inner-shell brine drives Darcy flux (`WR_flux_m`), activates `perform_thermochemical_reaction!` (seeding $X_W \ge 10^{-4}$ above $T_{\text{melt}}$), and produces an advective carbonate $\delta^{18}\text{O}$ shift along the JLD2 series.

**Why it matters.**
This test checks that the 2-D Stokes-Darcy-thermal solver, saline-brine liquidus hook, marker `WR_flux_m` accumulator, and JLD2 isotope bridge work together without silent zeroing or sorting faults.

```@raw html
<div class="validation-fig-light">
```
![Two-panel 2-D saline-brine validation showing radial WR_flux_m and temperature across the 256.47 K brine liquidus versus the frozen pure-water control, and inner-shell JLD2 snapshot evolution of W/R and carbonate d18O.](../assets/validation_aqueous_isotopes_2d_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Two-panel 2-D saline-brine validation showing radial WR_flux_m and temperature across the 256.47 K brine liquidus versus the frozen pure-water control, and inner-shell JLD2 snapshot evolution of W/R and carbonate d18O.](../assets/validation_aqueous_isotopes_2d_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows shell-mean `WR_flux_m` bars in 5 radial bins for the saline brine (blue) and pure-water control (grey, identically zero).
The orange curve overlays shell-mean brine temperature against the $256.47$ K brine liquidus (dashed green) and $273.0$ K pure-ice melting line (dotted purple).
Panel (b) plots the inner-shell ($r / R_p \le 0.6$) JLD2 snapshot time series of advective carbonate $\delta^{18}\text{O}$ (solid blue) and cumulative $W/R_{\text{mass}}$ (dashed green).
A pass means blue bars are strictly positive wherever brine temperature exceeds $256.47$ K, grey control bars stay at zero, and $W/R_{\text{mass}}$ increases monotonically.

**Known limit.**
The 3 coupled 2-D metrics (`WR_flux_m`, advective carbonate $\delta^{18}\text{O}$ shift, and `XWsolidm`) are self-pinned 2-D regression targets rather than independent analytical benchmarks.
The solver limits the temperature change of one step to $20$ K.
This limit cuts step 1 from the nominal `dt_yr = 10000` to $325$ yr, so the 4 steps span `1.51` kyr at `Nx = 25`.
At $266.0$ K, Arrhenius hydration is slow, so `XWsolidm = 1.0e-4` reflects liquid-phase activation of the step-start reaction seed rather than extensive serpentinization.

!!! details "Test details"
    - Reference: [Marion (2001)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) brine liquidus (`256.47` K) and pinned coupled 2-D JLD2 regression targets in `benchmarks/records/aqueous_isotopes.toml`.
    - Tolerance:
        - brine liquidus $T_{\text{melt}}$: `256.47` K (`atol = 0.05` K, `rtol = 1e-4`);
        - 2-D inner-shell `WR_flux_m`, advective carbonate $\delta^{18}\text{O}$ shift, and `XWsolidm`: `rtol = 0.15` to `0.20` around pinned 2-D regression values.
    - Test id: testset "Live 2-D brine vs frozen pure-water control and JLD2 bridge" in `test/test_validation_aqueous_isotopes.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_aqueous_isotopes.jl")'`.

---

## Frozen pure-water control at sub-zero temperature

**Why this check exists.**
This control fails if Darcy pore-fluid flow or `WR_flux_m` leaks through frozen ice markers when `brine_freezing_active = false` at $266.0$ K.

**What it tests.**
An identical `Nx = 25` 4-step simulation runs with `brine_freezing_active = false` ($T_{\text{melt}} = 273.0$ K) from the same $266.0$ K initial rock temperature and random seed (`42`).
We check that inner-shell `WR_flux_m` remains identically zero (`<= 1e-12` m) in all radial bins.

**How we know the right answer.**
At $266.0$ K without dissolved salt, all pore water stays $7.0$ K below the pure-ice melting temperature (`273.0` K), so liquid permeability and Darcy flux must remain strictly zero.

**Why it matters.**
This paired control checks that sub-zero pore-water flow and reaction activation in the brine case come from freezing-point depression rather than a leaky frozen-ice guard.

**How to read the plot.**
In panel (a) of the second figure, the grey control bars sit at `0.0` m in every radial bin because both runs stay below the $273.0$ K pure-ice melting line.

!!! details "Test details"
    - Reference: exact zero Darcy flux below $273.0$ K when `brine_freezing_active = false`.
    - Tolerance: inner-shell `WR_flux_m <= 1.0e-12` m.
    - Test id: testset "Live 2-D brine vs frozen pure-water control and JLD2 bridge" in `test/test_validation_aqueous_isotopes.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_aqueous_isotopes.jl")'`.

---

## What the model leaves out

These simplifications apply to the aqueous-isotope post-processing bridge and the coupled 2-D brine case above:

- Isotope fractionation and carbonate precipitation run as a decoupled post-processing pass on saved marker histories and do not feed carbonate volume or reaction heat back into the 2-D Stokes-Darcy equations.
- Brine salinity `w_salt_brine` is uniform over the domain and constant in time; eutectic salt rejection during cryogenic freezing is not evolved dynamically.
- Marker-level `WR_flux_m` divides Darcy flux by reference solid density `materials.rhosolidm[tm]` rather than hydrated serpentine density.
- Sulfide-iron mole pools are not yet tracked on individual 2-D markers, so `summarize_marker_aqueous_state` passes `nFe_sulfide = 0.0` into the non-sulfide iron redox diagnostic.

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: aqueous_isotopes -->
```

**Validation record**: `benchmarks/records/aqueous_isotopes.toml` (Source commit `16ffcb13`, config SHA-256 `57fdb1bfc676`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `aqueous_isotopes_brine_nx25` | H1 CI cooling (291 to 253 K) + Rayleigh CO oxidation carbonate d13C drop | 1D | `4.7917e+01` | `4.7917e+01` | `atol=1.00e-01, rtol=1.00e-03` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | H1 carbonate Mn/Fe drop across Fe3+ reduction (F_Fe 0.95 to 0.45) | 1D | `5.6418e+00` | `5.6418e+00` | `atol=1.00e-03, rtol=1.00e-03` | - | **PASS** |
| `aqueous_isotopes_brine_nx25` | H2 CM methanogenesis Eq. 4 calcite d13C rise over p = 0.72 to 1.19 | 1D | `2.6662e+01` | `2.6660e+01` | `atol=1.50e-01, rtol=5.00e-03` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | H2 closed-box water d18O drop over p = 0.72 to 1.19 (Guo & Eiler 2007) | 1D | `6.0357e+00` | `6.0300e+00` | `atol=1.00e-01, rtol=5.00e-03` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | H3 exact 13C atom-fraction minus linear delta mix at f = 0.5 (+80/-30 permil) | 1D | `-3.3437e-02` | `-3.3437e-02` | `atol=1.00e-05, rtol=1.00e-03` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | H4 max error of 2x2 matrix-exponential advective step vs 400-step classical RK4 | 1D | `3.5545e-12` | `0.0000e+00` | `<= 1.00e-07` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | H4 zero-flush closed-cell conservation drift in R_O*d'18O_w + d'18O_r | 1D | `0.0000e+00` | `0.0000e+00` | `<= 1.00e-11` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | Phyllosilicate 80% Mg drawdown fluid d25Mg shift (Yoshimura et al. 2024) | 1D | `-3.8627e-01` | `-3.8619e-01` | `atol=5.00e-03, rtol=5.00e-03` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | CI/Ryugu ternary non-sulfide iron valence V_Fe^nS (Grewal & Zhang 2026) | 1D | `2.6300e+00` | `2.6300e+00` | `atol=2.00e-02, rtol=5.00e-03` | - | **PASS** |
| `aqueous_isotopes_brine_nx25` | Saline brine effective melting temperature at w_salt = 0.20 (Marion 2001) | 25 | `2.5647e+02` | `2.5647e+02` | `atol=5.00e-02, rtol=1.00e-04` | K | **PASS** |
| `aqueous_isotopes_brine_nx25` | 2-D sub-zero saline-brine inner-shell cumulative WR_flux_m via JLD2 bridge | 25 | `1.3838e+00` | `1.3838e+00` | `atol=1.50e-01, rtol=1.50e-01` | m | **PASS** |
| `aqueous_isotopes_brine_nx25` | 2-D advective carbonate d18O shift across 4-step JLD2 brine snapshot sequence | 25 | `1.4191e+01` | `1.4191e+01` | `atol=1.50e-01, rtol=1.50e-01` | permil | **PASS** |
| `aqueous_isotopes_brine_nx25` | 2-D sub-zero saline-brine inner-shell silicate hydration fraction XWsolidm | 25 | `1.0000e-04` | `1.0000e-04` | `atol=2.00e-05, rtol=2.00e-01` | - | **PASS** |
| `aqueous_isotopes_brine_nx25` | Control: pure-water frozen run (brine_freezing_active=false) inner WR_flux_m | 25 | `0.0000e+00` | `0.0000e+00` | `<= 1.00e-12` | m | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: aqueous_isotopes -->
```
