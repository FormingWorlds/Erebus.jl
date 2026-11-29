# Core Formation

## What this page checks

This page checks how `Erebus.jl` forms a metallic core inside a porous planetesimal in the full time loop.
Iron-nickel-sulfur alloy (the metal) melts first, drains inward through the rock, and collects at the centre.
The alloy starts to melt at the eutectic temperature $T_{eut} = 1213$ K, below the silicate solidus $T_s = 1400$ K ([Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
In solid or weakly molten rock, liquid metal flows inward through grain-boundary pores (Darcy percolation) until its volume fraction falls to the percolation threshold $\phi_{crit,perc} = 0.05$ ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Once the silicate melt fraction passes $F_{perc\_end} = 0.50$ ($1600$ K), the solid framework breaks down and the remaining metal sinks as droplets through a magma ocean ([Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
Validation here means that we run `Erebus.jl` on cases with a known answer from closed-form fluxes, exact spherical mass balance, and an independent 1-D spherical finite-volume solver with the same porosity, melting, conductivity and segregation laws.
Without these checks, a simulation could leave excess iron in a magma ocean, lose iron mass, omit eutectic latent heat, or overheat a differentiated core by leaving $^{26}$Al in the metal.

The page has 7 parts:

- a percolation-driven differentiation case at `Nx = 65` that continuous integration (CI) runs on every pull request, including a cell-face conductivity comparison;
- a multi-case suite record covering percolation grid refinement at `Nx = 129` and magma-ocean droplet rain-out at `Nx = 65` and `Nx = 129`;
- control runs with wrong settings (permeability 10 times too low, droplet settling turned off, or zero metal latent heat) that the pass limits reject;
- single-step checks of Darcy percolation flux, hindered Stokes settling flux, gravitational dissipation heating, counterflow sensible heat, dry-porosity immobility, and 3-D spherical versus 2-D planar core radii;
- checks of the 1-D reference solver itself: constitutive parity, zero-segregation fallback, isothermal core radii, time-step lag, and gravitational binding energy balance;
- a 4-by-4 regime table of normalized core radius and centre peak temperature over planetesimal radius and formation time;
- the complete CI validation record table.

Each validation case states why the check exists, what it tests, how we know the right answer, and why it matters.
The collapsed "Test details" box at the end of each case lists the reference, tolerances, test identifiers, and command.

## Terms on this page

- Bulk metal fraction $X_{fe}$, dimensionless: the volume fraction of metallic alloy in the pore-free grain mixture.
- Molten metal fraction $\phi_m$, dimensionless: the liquid metal volume fraction $X_{fe} F_{fe}(T)$, where $F_{fe}(T)$ rises linearly from 0 at $1213$ K to 1 at $1263$ K.
- Percolation threshold $\phi_{crit,perc}$, dimensionless: the minimum liquid metal fraction ($0.05$) needed for an interconnected grain-boundary network in solid silicate.
- Capillary trap fraction $\phi_{trap}(F)$, dimensionless: the trapped liquid metal floor ($\phi_{trap} = 0.02$ in solid rock, config key `phi_residual`) that drops smoothly to 0 between silicate melt fractions $0.40$ and $F_{perc\_end} = 0.50$.
- Packing limit $\phi_{pack}$, dimensionless: the maximum metal volume fraction ($0.65$) inside the liquid-metal core.
- Core radius $R_c$, in m: the 3-D sphere radius $(3 V_{core} / 4\pi)^{1/3}$ of markers with $X_{fe} \ge 0.40$.
- Half-core growth time $t_{50}$, in yr: the time after planetesimal formation when $R_c(t)$ first reaches half of the final 1-D core radius.
- Dry porosity $\phi_d$, dimensionless: the pore fraction of a rock marker; metal moves only after hot sintering lowers $\phi_d$ below $10^{-3}$.
- Grid count `Nx` and shell count `Nr`, dimensionless: `Nx` is the number of grid nodes on each side of the 2-D square box, and `Nr` is the number of spherical shells in the 1-D solver.
- Relative L2 error, dimensionless: the root-mean-square temperature difference divided by the root-mean-square temperature rise above $290$ K.
- Continuous integration (CI): the automatic test run executed on every pull request.

!!! details "Test set-up for the two planetesimal cases"
    - Two spherical planetesimals share the same material and segregation laws ([Core formation explanation](../explanations/core_formation.md)):
        - Percolation case (`percolation_r20_t0.85_phi0.25`): radius $R_p = 20$ km in a $48$ km box, formation time $t_{form} = 0.85$ Myr after calcium-aluminium-rich inclusions, 120 steps of $10$ kyr ($1.20$ Myr total).
        - Magma-ocean rain-out case (`rainout_r50_t0.35_phi0.25`): radius $R_p = 50$ km in a $120$ km box, formation time $t_{form} = 0.35$ Myr, 80 steps of $10$ kyr ($0.80$ Myr total).
    - Nodes outside $R_p$ hold the ambient disk temperature of $290$ K (`thermodynamics.surface_temperature = :fixed`).
    - Rock starts at $290$ K with initial porosity $\phi_{init} = 0.25$ and uniform metal fraction $X_{fe,0} = 0.20$, cold pressed under self-gravity with `porosity.model = "henke2012"` ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
    - Decay of $^{26}$Al heats only the silicate fraction $(1 - \phi_d)(1 - X_{fe})$ ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)), so iron drainage expels $^{26}$Al from the core into the mantle.
    - Metallic alloy melts linearly from $T_{eut} = 1213$ K to $1263$ K with latent heat $L_{metal} = 2.7 \times 10^5$ J/kg, solid density $5700$ kg/m$^3$, constant liquid density $5450$ kg/m$^3$, conductivity $40$ W/(m K), and volumetric heat capacity $4.0 \times 10^6$ J/(m$^3$ K).
    - Silicate rock melts linearly from $1400$ K to $1800$ K with latent heat $4.0 \times 10^5$ J/kg, density $3300$ kg/m$^3$, conductivity $3.0$ W/(m K), and volumetric heat capacity $3.3 \times 10^6$ J/(m$^3$ K).
    - Solid silicate viscosity stays at $\eta_{solid} = 10^{19}$ Pa s so crystal-suspension settling evaluates the unmodified [Roscoe (1952)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) curve.
    - Bulk solver floor viscosity is set to $\eta_{min} = 10^{21}$ Pa s paired with $\eta_{fluid,sil} = 10^{11}$ Pa s, keeping the 2-D bulk matrix at rest while matching the `6463.30` W/(m K) soft-turbulence conductivity ceiling above $F_{perc\_end} = 0.50$ ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology); [Magma ocean conductivity](magma_ocean_conductivity.md)).
    - Percolation uses reference permeability $k_{ref} = 10^{-13}$ m$^2$ (config key `k_metal_ref`, lowered from the $10^{-9}$ m$^2$ schema default so $10$ kyr steps resolve porous drainage in about $110$ s of CI runtime), reference porosity $\phi_0 = 0.10$, power-law exponent $n = 3$ ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)), liquid metal viscosity $10^{-2}$ Pa s, and `max_subcycles = 20000`.
    - Magma-ocean droplet settling uses fixed droplet diameter $d_{drop} = 5.0 \times 10^{-3}$ m and [Richardson and Zaki (1954)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) hindrance exponent $m = 4.5$.

---

## Percolation-driven core formation against a 1-D spherical model

**Why this check exists.**
In the full time loop, `Erebus.jl` could mis-scale 3-D spherical marker weights $w_{3D} = 2r$, lose iron mass across subcycled cell faces, or shift core growth and mantle iron depletion.
Together with the recorded regression bands and the coarse-face conductivity test, this check also catches omitted Fe-FeS latent heat or $^{26}$Al left inside segregated metal.

**What it tests.**
The percolation case (`R_p = 20` km, `t_form = 0.85` Myr) runs at `Nx = 65` ($\Delta x = 750$ m) for $1.20$ Myr.
We check 9 recorded metrics plus a matched cell-face diagnostic:

- the final 3-D core radius $R_c$ against the 1-D reference;
- the half-core growth time $t_{50}$ against the 1-D reference;
- the mean binned metal fraction $X_{fe}$ in the depleted percolation shell ($7.5$ to $9.5$ km);
- the centre-bin median peak temperature $T_{c,max}$ against both the fine harmonic 1-D reference and a coarse-face arithmetic 1-D solve ("harmonic" and "arithmetic" are two ways to average neighbouring cell conductivities onto the face between them);
- the relative L2 error of $T_{max} - 290$ K over hot bins where 1-D $T_{max} \ge 1100$ K;
- the unsintered porous shell depth $d_{shell}$ against the 1-D reference;
- the relative drift of total 3-D planetesimal iron volume from start to end;
- the discrete thermal linear-system residual of the final 2-D step;
- the cumulative enthalpy residual of the 1-D reference run.

**How we know the right answer.**
The independent 1-D solver `solve_core_formation_sphere` in `benchmarks/validation_core_formation.jl` integrates `Nr = 500` spherical shells from raw constants without calling `Erebus.jl` functions.
In this case, $^{26}$Al expulsion from the core and Fe-FeS latent heat hold the 1-D peak centre temperature at `1390.43` K, below the $1400$ K silicate solidus ($F = 0$ everywhere).
Segregation therefore runs purely by Darcy percolation: the core grows to `6680` m ($0.334 R_p$) with $t_{50} = 0.67$ Myr, and the shell at $7.5$ to $9.5$ km drains toward `0.0747` above $\phi_{crit,perc} = 0.05$.

!!! details "The 1-D coupled spherical core-formation model"
    Each outer step $\Delta t$ updates enclosed-mass gravity $g(r)$ and hydrostatic pressure $P(r)$ from porous composite density $\rho_{tot} = (1 - \phi_d)[(1 - X_{fe})\rho_{sil} + X_{fe}\rho_{met}(T)]$.
    In sintered shells ($\phi_d < 10^{-3}$), explicit subcycled finite-volume drift-flux transport moves cell metal volume $m_{fe,i} = X_{fe,i} V_i$ inward across spherical faces $A_{f,i} = 4\pi r_{f,i}^2$.
    Each face combines donor percolation flux and upwind-limited (Godunov) hindered Stokes flux, bounded by donor $\phi_{trap}(F_{sil})$ and receiver packing limit $\phi_{pack} = 0.65$.
    Substeps exchange counterflow sensible heat $[(\rho C_p)_m T^*_D - (\rho C_p)_s T^*_R]\Delta V$ and add gravitational dissipation $Q_{diss} = \Delta\rho \, g \, J_r$ ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
    An implicit tridiagonal backward-Euler step then solves spherical heat conduction with apparent heat capacity over both melting windows, followed by [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) hot sintering.

**Why it matters.**
Porous percolation below the silicate solidus determines whether small or moderately late planetesimals form metallic cores while keeping unmelted silicate mantles and porous chondritic crusts ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

```@raw html
<div class="validation-fig-light">
```
![Final radial metal volume fraction profiles and normalized core growth histories for percolation and magma-ocean rain-out in the 1-D model and in Erebus at Nx = 65 and Nx = 129.](../assets/validation_core_formation_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Final radial metal volume fraction profiles and normalized core growth histories for percolation and magma-ocean rain-out in the 1-D model and in Erebus at Nx = 65 and Nx = 129.](../assets/validation_core_formation_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) plots the final bulk metal volume fraction $X_{fe}$ against normalized radius $r / R_p$.
It shows the percolation case with a solid blue line (1-D model), orange diamonds (`Nx = 65`), and open blue circles (`Nx = 129`).
It shows the rain-out case with a dashed green line (1-D model), magenta squares (`Nx = 65`), and open green triangles (`Nx = 129`).
Horizontal dotted lines mark the packing limit $\phi_{pack} = 0.65$, the initial fraction $X_{fe,0} = 0.20$, and the percolation floor $\phi_{crit,perc} = 0.05$.
Panel (b) plots normalized core radius $R_c(t) / R_p$ against time after formation $t - t_{form}$ in Myr, plus the grey dash-dot curve at $0.1 \times k_{ref}$.
A pass means the 2-D points follow their 1-D curves: percolation levels off above $0.05$ in the mantle, while rain-out strips the molten mantle to zero.

**Known limit.**
At the packing limit $\phi_{pack} = 0.65$, the core conducts heat at `27.05` W/(m K), nearly 5 times the `5.5` W/(m K) conductivity of drained mantle ($X_{fe} \approx 0.07$).
`Erebus.jl` averages marker conductivities arithmetically onto staggered grid faces, whereas the fine 1-D reference uses harmonic face conductances.
That coarser core-boundary face conducts heat slightly faster out of the core at `Nx = 65`, placing the 2-D centre peak `24.6` K below the fine harmonic 1-D value (`1365.87` K versus `1390.43` K).
Running the 1-D solver with coarse arithmetic faces (`Nr = 27`, matching $\Delta x = 750$ m) reproduces this shift to inside `12.0` K, and `check_physics_regression_bands` pins the recorded value to `1.5` K so a `+25` K latent-heat fault cannot hide inside the `32.0` K harmonic band.
Similarly, the `400` m 1-D unsintered shell is thinner than one `750` m cell at `Nx = 65`, so the `375` m recorded regression band around `750` m guards against a zero-depth crust.

!!! details "Test details"
    - Reference: `solve_core_formation_sphere` and `run_percolation_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance:
        - core radius at `Nx = 65`: inside `1.25` cells (`937.5` m) of 1-D;
        - half-core growth time $t_{50}$: inside `4.0e4` yr (`4` steps) of 1-D;
        - depleted shell $X_{fe}$ ($7.5$ to $9.5$ km): inside `0.025` of 1-D;
        - centre peak temperature: inside `32.0` K of fine harmonic 1-D, inside `12.0` K of coarse arithmetic 1-D, and inside `1.5` K regression band;
        - hot-bin relative L2 error: at most `0.04`;
        - porous shell depth: inside `max(dx, 0.15 d_shell_ref)` (`750.0` m) and `375.0` m regression band;
        - 3-D iron inventory drift: at most `1.5e-5`;
        - thermal linear-system residual: at most `1.0e-9`; 1-D enthalpy residual: at most `0.01`.
    - Test id: `core_radius_nx65`, `core_t50_yr_nx65`, `depleted_mantle_xfe_nx65`, `centre_tmax_nx65`, `tmax_rel_l2_hot_nx65`, `porous_shell_depth_nx65`, `iron_inventory_drift_nx65`, `energy_lse_residual_nx65`, `enthalpy_residual_1d` in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check`.

---

## Grid convergence at Nx = 129 and magma-ocean rain-out

**Why this check exists.**
The live CI percolation case tests only the sub-solidus Darcy branch on one grid.
Without a finer grid and a super-solidus body, spatial errors that failed to shrink with $\Delta x$, or a broken switch from capillary-trapped percolation to droplet rain-out above $F_{perc\_end} = 0.50$, would go missed.

**What it tests.**
The suite record `benchmarks/records/core_formation_suite.toml` checks 3 runs statically in CI:

- the percolation case (`R_p = 20` km, `t_form = 0.85` Myr) at `Nx = 129` ($\Delta x = 375$ m);
- the magma-ocean rain-out case (`R_p = 50` km, `t_form = 0.35` Myr) at `Nx = 65` ($\Delta x = 1875$ m);
- the magma-ocean rain-out case at `Nx = 129` ($\Delta x = 937.5$ m).

Automated tests also verify that both percolation and rain-out core-radius and centre-temperature errors at `Nx = 129` shrink below `0.75` times their `Nx = 65` values, and that residual metal in the molten shell ($34$ to $40$ km) falls below `0.010` at `Nx = 65` and below `0.005` at `Nx = 129` (well below $\phi_{trap} = 0.02$ and $\phi_{crit,perc} = 0.05$).

**How we know the right answer.**
Both cases are compared at the matched step $\Delta t = 10$ kyr against `solve_core_formation_sphere` at `Nr = 500`, and a test checks that every pinned reference in `SUITE_REFERENCE_VALUES` matches a fresh 1-D solve to `1e-12`.
In the early-formed $50$ km body ($t_{form} = 0.35$ Myr), interior temperatures pass $1600$ K ($F > 0.50$): metal is no longer held in small pockets ($\phi_{trap}$ falls to 0) and sinks as droplets, growing a core of `33000` m ($0.660 R_p$ at $\Delta t = 10$ kyr) while stripping the molten shell nearly free of metal.

**Why it matters.**
Complete droplet rain-out in magma oceans versus incomplete percolation in cooler bodies separates fully differentiated magmatic iron parent bodies from primitive achondrites that kept stranded metal ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).

**How to read the plot.**
Both panels of the figure above include the `Nx = 65` and `Nx = 129` markers for percolation and rain-out.
In panel (a), the rain-out markers drop to $X_{fe} \approx 0$ between $r / R_p = 0.68$ and $0.82$, whereas the percolation markers stay above $0.05$ throughout the mantle.

**Known limit.**
Both `Erebus.jl` and `solve_core_formation_sphere` evaluate thermal conductivity and apparent heat capacity at the start of each $\Delta t = 10$ kyr step.
During impulsive single-step rain-out in the $50$ km body, crossing $1600$ K at $\Delta t = 10$ kyr produces a step-size overshoot relative to the $\Delta t = 1$ kyr 1-D limit (`1604.2` K and `31700` m, where the 1-D enthalpy residual drops to `0.0012` below `0.005`).
Comparing 2-D and 1-D at the same $\Delta t = 10$ kyr isolates spatial convergence (`1623.77` K at `Nx = 65` and `1637.85` K at `Nx = 129` toward `1652.08` K), while a separate 1-D test pins the $\Delta t = 1$ kyr limit directly.

```@raw html
<!-- VALIDATION_RECORD_START: core_formation_suite -->
```

**Validation record**: `benchmarks/records/core_formation_suite.toml` (Source commit `5063e0d4`, config SHA-256 `c34d596e3658`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `percolation_r20_t0.85_phi0.25` | Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=129) | 129 | `6.3105e+03` | `6.6800e+03` | `atol=4.69e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Time after formation to reach half of the final 1-D core radius (Nx=129) | 129 | `6.8000e+05` | `6.7000e+05` | `atol=3.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Mean binned bulk metal volume fraction in the depleted percolation shell [7.5, 9.5] km (Nx=129) | 129 | `6.9882e-02` | `7.4651e-02` | `atol=1.80e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=129) | 129 | `1.3776e+03` | `1.3904e+03` | `atol=1.80e+01, rtol=0.00e+00` | K | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=129) | 129 | `1.6765e-02` | `0.0000e+00` | `<= 2.20e-02` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=129) | 129 | `2.9251e-06` | `0.0000e+00` | `<= 1.50e-05` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `3.0880e+04` | `3.3000e+04` | `atol=3.75e+03, rtol=0.00e+00` | m | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Mean binned residual metal fraction in the molten magma-ocean shell [34, 40] km (Nx=65) | 65 | `1.3316e-03` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Median centre peak temperature of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `1.6238e+03` | `1.6521e+03` | `atol=3.60e+01, rtol=0.00e+00` | K | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=129) | 129 | `3.1554e+04` | `3.3000e+04` | `atol=1.88e+03, rtol=0.00e+00` | m | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Mean binned residual metal fraction in the molten magma-ocean shell [34, 40] km (Nx=129) | 129 | `1.0082e-04` | `0.0000e+00` | `<= 5.00e-03` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Median centre peak temperature of the magma-ocean rain-out case against 1-D (Nx=129) | 129 | `1.6379e+03` | `1.6521e+03` | `atol=2.20e+01, rtol=0.00e+00` | K | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: core_formation_suite -->
```

!!! details "Test details"
    - Reference: `percolation_reference_solution` and `rainout_reference_solution` in `benchmarks/validation_core_formation.jl`.
    - Tolerance: at `Nx = 129` on percolation, core radius inside `468.75` m, $t_{50}$ inside `3.0e4` yr, depleted $X_{fe}$ inside `0.018`, centre peak inside `18.0` K, relative L2 at most `0.022`; on rain-out, core radius inside `2.0` cells (`3750.0` m at `Nx = 65`, `1875.0` m at `Nx = 129`), molten-shell $X_{fe}$ at most `0.010` (`Nx = 65`) and `0.005` (`Nx = 129`), centre peak inside `36.0` K (`Nx = 65`) and `22.0` K (`Nx = 129`).
    - Test id: `core_formation_suite` in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. scripts/run_validation_core_formation.jl <run_dir>`, then `julia --project=. tools/export_validation_core_formation.jl --suite <run_dir>` and `python3 scripts/generate_validation_core_formation_figures.py <run_dir> docs/src/assets`.

---

## Controls with throttled permeability, disabled settling and zero metal latent heat

**Why this check exists.**
The pass limits of the cases above are useful only if runs with broken transport or missing latent heat fall outside them.
A 10-fold permeability drop, disabled droplet settling, or zero metallic latent heat must each produce a measurable shift that fails the nominal tolerances.

**What it tests.**
Three coupled 2-D control comparisons run in the test suite:

- lowering `k_metal_ref` by a factor of 10 ($10^{-14}$ m$^2$) in the percolation case at `Nx = 41` (and `Nx = 65` in panel (b));
- turning off percolation (`percolation_active = false, settling_active = true`) on the sub-solidus $20$ km body so `:metal` stays allocated with zero segregation, both with nominal $L_{metal} = 2.7 \times 10^5$ J/kg and with $L_{metal} = 0$ over 60 steps at `Nx = 25`;
- turning off droplet settling (`settling_active = false`) in the magma-ocean rain-out case at `Nx = 41`.

**How we know the right answer.**
Lowering $k_{ref}$ by 10 slows Darcy drainage, delaying $t_{50}$ by `8.0e4` to `2.5e5` yr (`140` kyr at `Nx = 65`, more than 3 times the `40` kyr tolerance) and leaving a smaller core at $1.20$ Myr.
Freezing percolation at fixed $X_{fe,0} = 0.20$ keeps $^{26}$Al in the centre and raises peak centre temperature by `20` to `45` K, while setting $L_{metal} = 0$ during eutectic melting raises the 60-step centre temperature by `22` to `42` K (`\Delta T \approx X_{fe}\rho_{m,sol}L_{metal} / (\rho C_p) \approx 89$ K across the full window, buffered by radial conduction).
Turning off `settling_active` blocks droplet rain-out above $F_{perc\_end} = 0.50$ and strands `0.025` to `0.16` extra $X_{fe}$ in the molten shell (`0.091` versus `0.0013` at `Nx = 65`).

**Why it matters.**
Each control isolates one coupled mechanism: Darcy mobility, $^{26}$Al partitioning, Fe-FeS eutectic latent heat, and Stokes droplet rain-out.

**How to read the plot.**
Panel (b) of the figure above plots the grey dash-dot curve for the $0.1 \times k_{ref}$ control at `Nx = 65`, lagging behind the nominal trajectories; the temperature-shift and stranded-metal controls have no separate figure because they assert scalar differences on coarse grids.

**Known limit.**
The numerical shift intervals above come from the coupled 2-D control runs bounded by enthalpy scaling rather than an analytical closed-form temperature solution.

!!! details "Test details"
    - Reference: `frozen_metal_latent_control`, `run_percolation_case`, and `run_rainout_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance: $0.1 \times k_{ref}$ delays $t_{50}$ by `8.0e4` to `2.5e5` yr; frozen percolation raises same-composition $T_c$ by `20` to `45` K; $L_{metal} = 0$ raises 60-step $T_c$ by `22` to `42` K; `settling_active = false` strands `0.025` to `0.16` extra $X_{fe}$ in the molten shell.
    - Test id: testset "Frozen-metal L_metal control and coupled 2-D percolation & rain-out mutants" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## Single-step analytical fluxes, energetics, dry porosity and spherical geometry

**Why this check exists.**
Long planetesimal runs approach drainage equilibria where moderate rate-factor errors or dissipation prefactor mistakes could partly cancel over time.
Single-step checks against closed-form integrals catch factor errors directly.

**What it tests.**
Five targeted 2-D checks test `apply_metal_segregation!` and `interpolate_markers_to_grid!`:

- sub-step Darcy liquid volume crossing $r_0 = 0.55 R_p$ at $\phi_m = 0.08$ over $200$ s (`Nx = 65`) against $4\pi r_0^2 (k_m / \eta_m) \Delta\rho \, g(r_0) \Delta t$ (`rtol = 0.08`, rejecting a `0.75` double-factor defect), plus 2-D slice gravitational dissipation against $(\pi / 2) R_p^2 (k_m / \eta_m) (\Delta\rho \, g_R)^2 \Delta t$ (`rtol = 0.12`);
- sub-step hindered Stokes volume crossing $r_0 = 0.55 R_p$ at $T = 1650$ K ($F = 0.625$, $\phi_m = 0.20$) over $5$ s (`Nx = 65`) against $4\pi r_0^2 v_0(r_0) \phi_m (1 - \phi_m / \phi_{pack})^{4.5} \Delta t$ (`rtol = 0.08`), with error shrinking from `Nx = 33` to `Nx = 65`;
- positive gravitational dissipation heating (`segregation_heating = true` versus exact zero when `false`) and negative 2-D counterflow sensible-heat sign on a cooling sphere $T(r) = 1550 - 250 (r / R_p)^2$ K;
- dry-porosity immobility in both `interpolate_markers_to_grid!` and `apply_metal_segregation!` when $\phi_d = 0.05 \ge 10^{-3}$ (`0` subcycles even with seeded `Xfem = 0.20` and gravity, versus active subcycling at $\phi_d = 0$);
- isothermal magma-ocean core radius fraction under 3-D spherical weights (`spherical_metric = true`, $(0.20 / 0.65)^{1/3} = 0.675$) versus 2-D planar weights (`spherical_metric = false`, $(0.20 / 0.65)^{1/2} = 0.555$).

**How we know the right answer.**
For a uniform sphere of density $\rho_0$, gravity is exact ($g(r) = g_R r / R_p$), so both the 3-D volume flux across $r_0$ and the 2-D slice dissipation integral $(\pi / 2) R_p^2 (k_m / \eta_m) (\Delta\rho \, g_R)^2 \Delta t$ follow in closed form.
Likewise, 3-D spherical versus 2-D cylindrical volume conservation fixes the core radius ratio from $X_{fe,0} / \phi_{pack}$.

**Why it matters.**
Using 2-D planar weights instead of $w_{3D} = 2r$ shrinks the core radius by $12\%$ of $R_p$, and allowing metal flow before pore sintering violates the [Neumann et al. (2012)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) porous differentiation sequence.

**How to read the plot.**
There is no figure here because these checks assert single-step closed-form integrals and exact jump-radius ratios.

!!! details "Test details"
    - Reference: closed-form spherical flux and 2-D dissipation integrals and volume-conservation core radii in `substep_darcy_flux_check`, `substep_stokes_flux_check`, `substep_segregation_energetics_check`, and `planar_vs_spherical_core_check`.
    - Tolerance: `rtol = 0.08` on 3-D control-surface volume flux; `rtol = 0.12` on 2-D dissipation integral; `1.0e-12` on marker iron conservation; `[0.63, 0.71]` spherical versus `[0.51, 0.59]` planar core radius fraction.
    - Test id: testset "2-D sub-step analytical flux anchors, energetics, dry-porosity guard and planar mutant" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## 1-D constitutive parity, isothermal core limits and energy balance

**Why this check exists.**
Because the 1-D solver provides the reference curves for the coupled 2-D runs, its constitutive laws, phase-window boundaries, mass conservation, and gravitational energy closure must be checked on their own.

**What it tests.**
We verify 4 properties of `CoreFormationValidation`:

- pointwise equality (`rtol <= 1e-12`) of `metal_permeability_1d`, `roscoe_viscosity_1d`, `trap_fraction_1d`, `godunov_settling_flux_1d`, `rhocp_eff_1d` (closed metal window $[1213, 1263]$ K, open silicate window $(1400, 1800)$ K), and `radiogenic_heating_1d` ($^{26}$Al and $^{60}$Fe) against `Erebus.jl`;
- agreement to `1.0e-7` K between `solve_core_formation_sphere` with segregation off ($X_{fe,0} = 0$) and `solve_porous_sphere` from [Magma Ocean Conductivity](magma_ocean_conductivity.md);
- isothermal 1-D drainage to packed-equivalent core radius $R_{c,pack} / R_p = ((0.20 - 0.05)/(0.65 - 0.05))^{1/3} = 0.62996$ at $1300$ K (percolation) and $(0.20 / 0.65)^{1/3} = 0.67511$ at $1650$ K (rain-out, with a hindered-settling transition layer between $\phi = 0.40$ and $\phi_{pack} = 0.65$), conserving iron volume to `1e-13`;
- percolation step-size lag ($\Delta t = 10$ kyr versus $1$ kyr below `2.5` K) and agreement inside `[0.98, 1.02]` between integrated viscous dissipation $\int Q_{diss} \, dV \, dt$ and self-gravitational binding energy release $-\Delta U_{grav}$ on both percolation and rain-out.

**How we know the right answer.**
Mass conservation in a sphere with initial metal fraction $X_{fe,0}$, core packing limit $\phi_{pack}$, and mantle residual $X_{res}$ gives the exact normalized packed-core radius:

$$\frac{R_{c,pack}}{R_p} = \left( \frac{X_{fe,0} - X_{res}}{\phi_{pack} - X_{res}} \right)^{1/3}$$

This equals $0.25^{1/3} = 0.62996$ (`0.630`) for percolation ($X_{res} = 0.05$) and $(4/13)^{1/3} = 0.67511$ (`0.675`) for complete rain-out ($X_{res} = 0$).

**Why it matters.**
Closing the self-gravitational binding energy budget to within $2\%$ (`0.9966` on percolation, `0.9994` on rain-out at $\Delta t = 1$ kyr) confirms that subcycled face dissipation matches the potential energy lost by sinking metal.

**How to read the plot.**
There is no figure here because these checks test exact algebraic and integral identities of the 1-D model.

!!! details "Test details"
    - Reference: exact spherical mass-balance radii, self-gravitational binding energy, and `PorousShellValidation.solve_porous_sphere`.
    - Tolerance: `1.0e-7` K on zero-segregation fallback; `atol = 0.006` on isothermal $R_{c,pack} / R_p$; `2.5` K on percolation 10 kyr versus 1 kyr centre temperature; `[0.98, 1.02]` on dissipation-to-binding-energy ratio; `0.01` (`0.005` on 1 kyr rain-out) on cumulative enthalpy residual.
    - Test id: testsets "1-D reference constitutive laws, window closures and literal guards" and "1-D zero-segregation fallback, analytical core radii and step-size lag" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## Differentiation regimes over planetesimal radius and formation time

**Why this check exists.**
Two planetesimal cases sample only two points in size and formation time.
Pinning a 4-by-4 grid catches any regression in sintering onset, $^{26}$Al heating, percolation, or rain-out across undifferentiated, percolative, and magma-ocean bodies.

**What it tests.**
`regime_table_1d` evaluates normalized core radius $R_c / R_p$ and centre peak temperature $T_{c,max}$ at $1.50$ Myr after formation (`Nr = 200`, $\Delta t = 10$ kyr, $\phi_{init} = 0.25$) for $R_p \in \{10, 20, 50, 100\}$ km and $t_{form} \in \{0.35, 0.85, 1.15, 2.00\}$ Myr.

**How we know the right answer.**
These 32 values come from `solve_core_formation_sphere`, bounded physically by zero core below $T_{eut} = 1213$ K, $R_c / R_p \le 0.630$ for pure percolation, and $R_c / R_p \le 0.675$ when magma-ocean rain-out strips the mantle.

**Why it matters.**
Meteorite parent bodies span unmelted chondrites ($t_{form} \gtrsim 2$ Myr), partially differentiated primitive achondrites, and early-formed magmatic iron cores ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).

**How to read the plot.**
There is no separate figure here because all 16 pairs of $(R_c / R_p, T_{c,max})$ appear directly in the table below.

| Radius $R_p$ (km) | $t_{form} = 0.35$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 0.85$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 1.15$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 2.00$ Myr ($R_c/R_p$, $T_{c,max}$ K) |
| :---: | :---: | :---: | :---: | :---: |
| 10 | `0.105`, `1254.6` | `0.000`, `1051.8` | `0.000`, `957.1` | `0.000`, `744.4` |
| 20 | `0.485`, `1585.6` | `0.340`, `1391.7` | `0.000`, `1231.0` | `0.000`, `848.3` |
| 50 | `0.670`, `1646.1` | `0.530`, `1592.2` | `0.475`, `1386.5` | `0.000`, `872.2` |
| 100 | `0.675`, `1787.9` | `0.655`, `1496.8` | `0.545`, `1305.8` | `0.000`, `872.2` |

Bodies formed at $2.00$ Myr stay below $900$ K and remain undifferentiated chondrites at every radius, while the $20$ km body at $1.15$ Myr ($1231.0$ K) melts only $\phi_m = 0.072$ metal (`max` $X_{fe} = 0.203 < 0.40$) and forms no core.
Small early bodies ($10$ km at $0.35$ Myr) and intermediate bodies ($20$ km at $0.35$ and $0.85$ Myr; $50$ km at $0.85$ and $1.15$ Myr; $100$ km at $1.15$ Myr) form partial cores with $0.105 \le R_c / R_p \le 0.545$ below the $0.630$ percolation limit.
Early $50$ km and $100$ km bodies ($0.35$ Myr) reach $R_c / R_p = 0.670$ and $0.675$ by magma-ocean rain-out, and the $100$ km body at $0.85$ Myr reaches `0.655` because $^{26}$Al expelled into the overlying mantle heats the mantle shell to $1613.6$ K ($> 1600$ K) above the cooler `1496.8` K metal core ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

**Known limit.**
These 32 numbers pin `solve_core_formation_sphere` at `Nr = 200` and $\Delta t = 10$ kyr; they do not come from an external laboratory or analytical table.

!!! details "Test details"
    - Reference: regression values of `regime_table_1d` (`Nr = 200`, `t_end_yr = 1.5e6`).
    - Tolerance: `atol = 0.003` on $R_c / R_p$ (less than one `0.005` shell) and `atol = 0.3` K on $T_{c,max}$.
    - Test id: testset "1-D differentiation regime table across planetesimal radius and formation time" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## What the model leaves out

These simplifications apply to both `Erebus.jl` and the 1-D reference in the benchmark cases above:

- Liquid metal density is constant at $5450$ kg/m$^3$ (`metal_density_mode = :constant`), and volatile partitioning (`metal_partition.active = false`) and redox buffering (`redox.active = false`) are off; alloy equations of state and siderophile partitioning are checked in [Core geochemistry](../reference/benchmarks/core_geochemistry.md).
- Matrix compaction of residual silicate inside the core ($\phi_{pack} = 0.65 \to 1.0$) is not modelled, so cores saturate at $\phi_{pack} = 0.65$.
- Bulk matrix Stokes flow is suppressed with $\eta_{min} = 10^{21}$ Pa s paired with $\eta_{fluid,sil} = 10^{11}$ Pa s (which preserves the asymptotic soft-turbulence ceiling above $F_{perc\_end} = 0.50$ while stiffening $\eta_{num} / \eta_{fluid}$ across $0.30 < F < 0.50$, verified by `check_reference_literals_match_config`).
- Under `porosity.model = "henke2012"`, the outer planetesimal radius $R_p$ stays fixed during pore sintering.

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: core_formation -->
```

**Validation record**: `benchmarks/records/core_formation.toml` (Source commit `5063e0d4`, config SHA-256 `d9f48595cd9a`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `percolation_r20_t0.85_phi0.25` | Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=65) | 65 | `5.9440e+03` | `6.6800e+03` | `atol=9.38e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Time after formation to reach half of the final 1-D core radius (Nx=65) | 65 | `6.9000e+05` | `6.7000e+05` | `atol=4.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Mean binned bulk metal volume fraction in the depleted percolation shell [7.5, 9.5] km (Nx=65) | 65 | `6.9811e-02` | `7.4651e-02` | `atol=2.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=65) | 65 | `1.3659e+03` | `1.3904e+03` | `atol=3.20e+01, rtol=0.00e+00` | K | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=65) | 65 | `2.9874e-02` | `0.0000e+00` | `<= 4.00e-02` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median unsintered porous shell depth against the 1-D shell depth (Nx=65) | 65 | `7.5000e+02` | `4.0000e+02` | `atol=7.50e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=65) | 65 | `2.8779e-06` | `0.0000e+00` | `<= 1.50e-05` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Scaled energy residual of the last thermal step (Nx=65) | 65 | `7.8266e-15` | `0.0000e+00` | `<= 1.00e-09` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative enthalpy residual of the 1-D coupled spherical reference over the run | 1D | `7.8361e-04` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: core_formation -->
```
