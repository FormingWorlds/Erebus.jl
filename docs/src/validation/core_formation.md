# Core Formation

## What this page checks

This page checks how `Erebus.jl` melts iron-sulfide alloy and separates it from silicate rock into a central metallic core in the complete time loop.
Iron-nickel-sulfur alloy begins to melt at the eutectic temperature $T_{eut} = 1213$ K, well below the silicate solidus $T_s = 1400$ K ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
In solid or weakly molten rock, liquid metal drains inward by porous Darcy percolation until residual melt drops to the percolation connectivity threshold $\phi_{crit,perc} = 0.05$ ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
Once silicate melting breaks down the crystalline framework above $F_{end} = 0.50$ ($1600$ K), trapped metal is released and sinks rapidly as droplets through a magma ocean ([Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
Validation here means that we compare `Erebus.jl` against analytical segregation fluxes, spherical conservation limits, and an independent 1-D spherical finite-volume solver with the same porosity, melting, conductivity and two-regime segregation laws.
Without these checks, a simulation could strand excess iron in a magma ocean, violate 3-D iron mass conservation, miss eutectic latent-heat buffering, or overheat a differentiated core by leaving $^{26}$Al inside the metal.

**Terms on this page.**

- Bulk metal fraction $X_{fe}$, dimensionless: the volume fraction of metallic alloy in the pore-free solid-plus-melt grain mixture.
- Molten metal fraction $\phi_m$, dimensionless: the liquid metal volume fraction $X_{fe} F_{fe}(T)$, where $F_{fe}(T)$ rises linearly from 0 at $1213$ K to 1 at $1263$ K.
- Percolation threshold $\phi_{crit,perc}$, dimensionless: the minimum liquid metal fraction ($0.05$) needed to maintain an interconnected grain-boundary network in solid silicate.
- Capillary trap fraction $\phi_{trap}(F)$, dimensionless: the irreducible metal fraction ($0.02$ in solid silicate) that decreases smoothly to 0 between silicate melt fractions $0.40$ and $0.50$.
- Packing limit $\phi_{pack}$, dimensionless: the maximum metal volume fraction ($0.65$) inside a segregated liquid-metal core before silicate matrix compaction completes.
- Core radius $R_c$, in m: the 3-D volume-equivalent sphere radius $(3 V_{core} / 4\pi)^{1/3}$ of markers with $X_{fe} \ge 0.40$.
- Half-core growth time $t_{50}$, in yr: the elapsed time after planetesimal formation when $R_c(t)$ first reaches half of the final 1-D core radius.
- Dry porosity $\phi_d$, dimensionless: the gas-free pore fraction of a rock marker; metal segregates only after hot sintering lowers $\phi_d$ below $10^{-3}$.

The page has 7 parts:

- a percolation-driven differentiation case at `Nx = 65` that CI runs on every pull request, with recorded values;
- a multi-case suite record covering percolation convergence at `Nx = 129` and magma-ocean droplet rain-out at `Nx = 65` and `Nx = 129`;
- coupled control runs with throttled permeability, disabled droplet settling, and suppressed eutectic latent heat that fail the pass limits;
- single-step checks of Darcy percolation flux, hindered Stokes settling flux, gravitational dissipation, counterflow sensible heat, dry-porosity immobility, and 3-D spherical versus 2-D planar core radii;
- 1-D checks of zero-segregation fallback, isothermal core-radius limits, time-step lag, and coarse cell-face conductivity averaging;
- a 4-by-4 regime table of normalized core radius and centre peak temperature over planetesimal radius and formation time;
- the complete CI validation record table.

Each validation case states why the check exists, what it tests, how we know the right answer, and why it matters.
The collapsed "Test details" box at the end of each case lists the reference, tolerances, test identifiers, and command.

**The test set-up.**

- Two spherical planetesimal configurations share the same material and segregation laws:
  - Percolation case (`percolation_r20_t0.85_phi0.25`): radius $R_p = 20$ km in a $48$ km square box, formation time $t_{form} = 0.85$ Myr after calcium-aluminium-rich inclusions, 120 steps of $10$ kyr ($1.20$ Myr total).
  - Magma-ocean rain-out case (`rainout_r50_t0.35_phi0.25`): radius $R_p = 50$ km in a $120$ km square box, formation time $t_{form} = 0.35$ Myr, 80 steps of $10$ kyr ($0.80$ Myr total).
- Grid nodes outside $R_p$ hold the ambient disk temperature of $290$ K (`thermodynamics.surface_temperature = :fixed`).
- Rock starts at $290$ K with initial porosity $\phi_{init} = 0.25$ and uniform metal fraction $X_{fe,0} = 0.20$, cold pressed under self-gravity with `porosity.model = "henke2012"` ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
- Decay of lithophile $^{26}$Al heats the silicate fraction $(1 - \phi_d)(1 - X_{fe})$, so iron segregation expels $^{26}$Al from the growing core into the overlying mantle.
- Metallic alloy melts linearly between $T_{eut} = 1213$ K and $1263$ K with latent heat $L_{metal} = 2.7 \times 10^5$ J/kg, solid density $5700$ kg/m$^3$, constant liquid density $5450$ kg/m$^3$, conductivity $40$ W/(m K), and volumetric heat capacity $4.0 \times 10^6$ J/(m$^3$ K).
- Silicate rock melts linearly between $1400$ K and $1800$ K with latent heat $4.0 \times 10^5$ J/kg, density $3300$ kg/m$^3$, conductivity $3.0$ W/(m K), and volumetric heat capacity $3.3 \times 10^6$ J/(m$^3$ K).
- Solid silicate creep viscosity stays at its standard value $\eta_{solid} = 10^{19}$ Pa s so Roscoe crystal-suspension settling evaluates the unmodified rheological curve ([Roscoe, 1952](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
- Bulk Stokes solver floor viscosity is set to $\eta_{min} = 10^{21}$ Pa s paired with $\eta_{fluid,sil} = 10^{11}$ Pa s so the Cartesian bulk grid remains hydrostatically at rest while preserving the $6463.30$ W/(m K) soft-turbulence ceiling above $F = 0.50$ ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
- Percolation uses reference permeability $k_{ref} = 10^{-13}$ m$^2$ at reference porosity $\phi_0 = 0.10$, exponent $n = 3$, liquid metal viscosity $10^{-2}$ Pa s, and subcycle cap `max_subcycles = 20000` ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).
- Magma-ocean droplet settling uses fixed droplet diameter $d_{drop} = 5.0 \times 10^{-3}$ m and [Richardson and Zaki (1954)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) hindrance exponent $m = 4.5$.

---

## Percolation-driven core formation against a 1-D spherical model

**Why this check exists.**
In the full time loop, `Erebus.jl` could fail to exclude $^{26}$Al from segregated metal, mis-scale 3-D spherical shell weights $w_{3D} = 2r$ during marker redistribution, omit Fe-FeS eutectic latent heat, or lose iron mass through subcycled staggered faces.
Any of those faults shifts the core radius, delays half-core growth, alters mantle iron depletion, or drives centre temperatures outside the reference bounds.

**What it tests.**
The percolation case (`R_p = 20` km, `t_form = 0.85` Myr) runs at `Nx = 65` ($\Delta x = 750$ m) for $1.20$ Myr.
We check 9 metrics:

- the final 3-D core radius $R_c$ against the 1-D reference;
- the half-core growth time $t_{50}$ against the 1-D reference;
- the mean binned metal fraction $X_{fe}$ in the depleted percolation shell between $7.5$ km and $9.5$ km;
- the centre-bin median peak temperature $T_{c,max}$ against both the fine harmonic 1-D reference and a coarse-face arithmetic 1-D diagnostic;
- the relative L2 error of $T_{max} - 290$ K over hot bins where 1-D $T_{max} \ge 1100$ K;
- the unsintered porous regolith shell depth $d_{shell}$ against the 1-D reference;
- the relative drift of total 3-D planetesimal iron volume inventory from start to end;
- the discrete thermal linear-system residual of the final 2-D step and the cumulative enthalpy residual of the 1-D run.

**How we know the right answer.**
The independent 1-D solver `solve_core_formation_sphere` in `benchmarks/validation_core_formation.jl` integrates 500 spherical shells from raw constants without calling `Erebus.jl` functions.
In this case, $^{26}$Al expulsion from the growing core together with Fe-FeS latent heat buffers the 1-D peak centre temperature at `1390.43` K, keeping the entire planetesimal below the $1400$ K silicate solidus ($F = 0$ everywhere).
Segregation therefore operates purely by Darcy percolation: the core grows to `6680` m ($0.334 R_p$) with $t_{50} = 0.67$ Myr, while the depleted shell at $7.5$ to $9.5$ km drains toward `0.0747` above the $\phi_{crit,perc} = 0.05$ floor.

!!! details "The 1-D coupled spherical core-formation model"
    Each outer step $\Delta t$ updates enclosed-mass gravity $g(r)$ and hydrostatic pressure $P(r)$ from porous composite density $\rho_{tot} = (1 - \phi_d)[(1 - X_{fe})\rho_{sil} + X_{fe}\rho_{met}(T)]$.
    In sintered shells ($\phi_d < 10^{-3}$), explicit CFL-subcycled finite-volume drift-flux transport advances cell metal volume $m_{fe,i} = X_{fe,i} V_i$ inward through spherical faces $A_{f,i} = 4\pi r_{f,i}^2$ with donor percolation flux and Godunov hindered Stokes flux, capped by donor $\phi_{trap}(F_{sil})$ and receiver $\phi_{pack} = 0.65$.
    Substeps exchange counterflow sensible heat $[(\rho C_p)_m T^*_D - (\rho C_p)_s T^*_R]\Delta V$ and accumulate realized gravitational dissipation $Q_{diss} = \Delta\rho \, g \, J_r$ ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
    An implicit tridiagonal backward-Euler step then solves spherical heat conduction with apparent heat capacity over both phase windows, followed by [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) hot sintering.

**Why it matters.**
Early percolation before silicate melting sets whether small or moderately late planetesimals form metallic cores while retaining unmelted silicate mantles and porous chondritic crusts ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)).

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
Panel (a) plots final bulk metal volume fraction $X_{fe}$ against normalized radius $r / R_p$ for the percolation case (solid blue 1-D curve, orange diamonds at `Nx = 65`, open blue circles at `Nx = 129`) and the magma-ocean rain-out case (dashed green 1-D curve, magenta squares at `Nx = 65`, open green triangles at `Nx = 129`).
Horizontal dotted lines mark core packing $\phi_{pack} = 0.65$, initial abundance $X_{fe,0} = 0.20$, and the percolation floor $\phi_{crit,perc} = 0.05$.
Panel (b) plots normalized core radius $R_c(t) / R_p$ against time after formation $t - t_{form}$ in Myr, including the delayed dash-dot percolation control at $0.1 \times k_{ref}$.
A pass means the 2-D markers track their respective 1-D profiles: percolation plateaus near $0.05$ in the drained mantle, whereas rain-out depletes the molten mantle to zero.

**Known limit.**
At $\phi_{pack} = 0.65$, the segregated core conducts heat at $(1 - 0.65) \times 3.0 + 0.65 \times 40.0 = 27.05$ W/(m K) (`9.0` times pure silicate `3.0` W/(m K), and `4.9` times the `5.5` W/(m K) conductivity of drained mantle with $X_{fe} \approx 0.07$).
Because `Erebus.jl` averages marker conductivities arithmetically onto staggered grid faces while the 1-D model uses harmonic face conductances, the coarse `Nx = 65` core boundary conducts heat slightly faster out of the core, placing the 2-D centre peak about `25` K below the fine harmonic 1-D curve.
Evaluating the 1-D solver with coarse arithmetic faces (`Nr = 27`, matching $\Delta x = 750$ m) reproduces this shift to inside `12.0` K, and an explicit test asserts that agreement so a missing $L_{metal}$ defect (`+25` K) cannot cancel against face averaging.

In addition, `k_metal_ref = 10^{-13}` m$^2$ is a prescribed percolation parameter corresponding to sub-millimetre recrystallized silicate grains rather than the $1\,\mu$m unripened dust radius used by the [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) sintering creep law.
Choosing $10^{-13}$ m$^2$ with `max_subcycles = 20000` resolves percolation over $10$ kyr outer steps with zero adaptive step cuts while keeping CI runtime near $110$ s.

!!! details "Test details"
    - Reference: `solve_core_formation_sphere` and `run_percolation_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance:
        - core radius at `Nx = 65`: inside `1.25` cells (`937.5` m) of 1-D;
        - half-core growth time $t_{50}$: inside `4.0e4` yr (`4` steps) of 1-D;
        - depleted shell $X_{fe}$ ($7.5$ to $9.5$ km): inside `0.025` of 1-D;
        - centre peak temperature: inside `32.0` K of fine harmonic 1-D and inside `12.0` K of coarse arithmetic 1-D;
        - hot-bin relative L2 error: at most `0.04`;
        - porous shell depth: inside `max(dx, 0.15 d_shell_ref)` (`750.0` m);
        - 3-D iron inventory drift: at most `1.5e-5`;
        - thermal linear-system residual: at most `1.0e-9`; 1-D enthalpy residual: at most `0.01`.
    - Test id: `core_radius_nx65`, `core_t50_yr_nx65`, `depleted_mantle_xfe_nx65`, `centre_tmax_nx65`, `tmax_rel_l2_hot_nx65`, `porous_shell_depth_nx65`, `iron_inventory_drift_nx65`, `energy_lse_residual_nx65`, `enthalpy_residual_1d` in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check`.

---

## Grid convergence at Nx = 129 and magma-ocean rain-out

**Why this check exists.**
The live CI percolation case tests only the sub-solidus Darcy branch on one grid.
Without a finer grid and a super-solidus body, spatial errors that failed to shrink with $\Delta x$, or a broken transition from capillary-trapped percolation to unhindered magma-ocean droplet rain-out above $F_{end} = 0.50$, would go undetected.

**What it tests.**
The suite record `benchmarks/records/core_formation_suite.toml` checks 3 runs statically in CI:

- the percolation case (`R_p = 20` km, `t_form = 0.85` Myr) at `Nx = 129` ($\Delta x = 375$ m);
- the magma-ocean rain-out case (`R_p = 50` km, `t_form = 0.35` Myr) at `Nx = 65` ($\Delta x = 1875$ m);
- the magma-ocean rain-out case at `Nx = 129` ($\Delta x = 937.5$ m).

Automated assertions also verify that the `Nx = 129` percolation core-radius error and centre-temperature error each drop below `0.75` times their `Nx = 65` magnitudes, and that residual metal in the molten shell ($34$ to $40$ km) falls below `0.010` at `Nx = 65` and below `0.005` at `Nx = 129` (well below both $\phi_{residual} = 0.02$ and $\phi_{crit,perc} = 0.05$).

**How we know the right answer.**
Both cases use `solve_core_formation_sphere` at `Nr = 500`.
In the early-formed $50$ km body ($t_{form} = 0.35$ Myr), interior temperatures exceed $1600$ K ($F > 0.50$), disaggregating capillary trapping ($\phi_{trap} \to 0$) and activating Stokes droplet settling, which grows a core near $33.0$ km ($0.660 R_p$) while stripping the magma-ocean shell nearly free of metal.

**Why it matters.**
Complete iron rain-out in magma oceans versus incomplete percolation in cooler bodies explains why early-formed achondrite and magmatic iron parent bodies achieved near-complete mantle iron extraction whereas cooler primitive achondrites retained stranded metal ([Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).

**How to read the plot.**
Both panels of the figure above show the `Nx = 65` and `Nx = 129` markers for percolation and rain-out.
In panel (a), the rain-out points drop to $X_{fe} \approx 0$ between $r / R_p = 0.68$ and $0.82$, whereas the percolation points remain at or above $0.05$ everywhere outside the core.

**Known limit.**
Setting $\eta_{min} = 10^{21}$ Pa s with $\eta_{fluid,sil} = 10^{11}$ Pa s preserves the asymptotic soft-turbulence conductivity ceiling above $F = 0.50$, while stiffening the solver-clamped $\eta_{num} / \eta_{fluid}$ ratio inside the narrow ramp $0.30 < F < 0.50$.
Both `Erebus.jl` and `solve_core_formation_sphere` evaluate this identical ramp parameter tuple, verified by `check_reference_literals_match_config`.

```@raw html
<!-- VALIDATION_RECORD_START: core_formation_suite -->
```

**Validation record**: `benchmarks/records/core_formation_suite.toml` (Source commit `5063e0d4`, config SHA-256 `fa70d7dba6ad`)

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
Pass tolerances must reject simulations where permeability is mis-scaled, magma-ocean settling is turned off, or metallic eutectic latent heat is omitted.

**What it tests.**
Three coupled 2-D control comparisons run in the test suite:

- lowering `k_metal_ref` by a factor of 10 (`10^{-14}` m$^2$) in the percolation case at `Nx = 41` (and `Nx = 65` in panel (b));
- disabling percolation (`percolation_active = false, settling_active = true`) on the sub-solidus $20$ km body so `:metal` stays allocated with zero segregation, both with nominal $L_{metal} = 2.7 \times 10^5$ J/kg and with $L_{metal} = 0$ over 60 steps at `Nx = 25`;
- disabling droplet settling (`settling_active = false`) in the magma-ocean rain-out case at `Nx = 41`.

**How we know the right answer.**
In Darcy percolation, lowering $k_{ref}$ by a factor of 10 slows porous drainage, delaying $t_{50}$ by more than `80` kyr (`> 2` times the `40` kyr tolerance) and leaving a smaller core at $1.20$ Myr.
Suppressing percolation altogether while keeping the same $X_{fe,0} = 0.20$ metal fraction leaves $^{26}$Al uniformly mixed at the centre, raising peak centre temperature by `20` to `45` K relative to the differentiated run, while setting $L_{metal} = 0$ during eutectic crossing raises the 60-step centre temperature by `22` to `42` K.
In the magma ocean, disabling `settling_active` shuts off transport above $F_{end} = 0.50$ and strands metal in the molten shell (`> 0.025` above the nominal rain-out run).

**Why it matters.**
Each control isolates one coupled mechanism: Darcy mobility, $^{26}$Al partitioning, Fe-FeS eutectic latent buffering, and Stokes droplet rain-out.

**How to read the plot.**
Panel (b) of the figure above shows the grey dash-dot curve for the $0.1 \times k_{ref}$ percolation control at `Nx = 65`, lagging well behind the nominal 1-D and 2-D trajectories.

!!! details "Test details"
    - Reference: `frozen_metal_latent_control`, `run_percolation_case`, and `run_rainout_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance: $0.1 \times k_{ref}$ delays $t_{50}$ by `8.0e4` to `2.5e5` yr; frozen percolation raises same-composition $T_c$ by `20` to `45` K; $L_{metal} = 0$ raises 60-step $T_c$ by `22` to `42` K; `settling_active = false` strands `0.025` to `0.16` extra $X_{fe}$ in the molten shell.
    - Test id: testset "Frozen-metal L_metal control and coupled 2-D percolation & rain-out mutants" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## Single-step analytical fluxes, energetics, dry porosity and spherical geometry

**Why this check exists.**
Time-integrated planetesimal runs approach asymptotic drainage equilibria where moderate rate-factor errors or energetics sign mistakes could partially wash out.
Single-step checks against closed-form analytical integrals catch factor errors directly.

**What it tests.**
Five targeted 2-D checks test `apply_metal_segregation!` and `interpolate_markers_to_grid!`:

- sub-step Darcy percolation volume crossing spherical control surface $r_0 = 0.55 R_p$ at uniform $\phi_m = 0.08$ over $200$ s against $4\pi r_0^2 (k_m / \eta_m) \Delta\rho \, g(r_0) \Delta t$, which rejects a $(\phi_m - \phi_{res}) / \phi_m = 0.75$ double-factor defect;
- sub-step hindered Stokes settling volume crossing $r_0 = 0.55 R_p$ at $T = 1650$ K ($F = 0.625$, $\phi_m = 0.20$) over $5$ s against $4\pi r_0^2 v_0(r_0) \phi_m (1 - \phi_m / \phi_{pack})^{4.5} \Delta t$;
- positive gravitational dissipation heating (`segregation_heating = true` versus exact zero when `false`) and verified counterflow sensible-heat sign on a radially cooling sphere $T(r) = 1550 - 250 (r / R_p)^2$ K;
- dry-porosity immobility when $\phi_d = 0.05 \ge 10^{-3}$, verifying zero subcycles and unchanged $X_{fe}$ alongside $(1 - \phi_d)$ composite density scaling;
- isothermal magma-ocean core radius fraction under 3-D spherical weighting (`spherical_metric = true`, $(0.20 / 0.65)^{1/3} = 0.675$) versus 2-D planar disk weighting (`spherical_metric = false`, $(0.20 / 0.65)^{1/2} = 0.555$).

**How we know the right answer.**
For a homogeneous sphere of density $\rho_0$, enclosed-mass gravity at $r_0$ is exact ($g(r_0) = \frac{4}{3}\pi G \rho_0 r_0$), so the instantaneous 3-D volume flux across $r_0$ follows analytically from Darcy's law and from the Stokes-Richardson-Zaki law.
Similarly, 3-D spherical versus 2-D cylindrical volume conservation fixes the asymptotic core radius ratio directly from $X_{fe,0} / \phi_{pack}$.

**Why it matters.**
Using 2-D planar marker weights instead of $w_{3D} = 2r$ shrinks the core radius of a differentiated planetesimal by $12\%$ of $R_p$, and allowing metal migration before pore sintering violates the [Neumann et al. (2012)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) porous differentiation sequence.

**How to read the plot.**
There is nothing to plot here because these checks compare single-step analytical integrals and asymptotic jump radii.

!!! details "Test details"
    - Reference: closed-form spherical surface flux integrals and volume-conservation core radii in `substep_darcy_flux_check`, `substep_stokes_flux_check`, `substep_segregation_energetics_check`, and `planar_vs_spherical_core_check`.
    - Tolerance: `rtol = 0.08` on 2-D Cartesian control-surface volume flux; `1.0e-12` on marker iron conservation; `[0.63, 0.71]` spherical versus `[0.51, 0.59]` planar core radius fraction.
    - Test id: testset "2-D sub-step analytical flux anchors, energetics, dry-porosity guard and planar mutant" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## 1-D constitutive parity, isothermal core limits and numerical step shifts

**Why this check exists.**
Because the 1-D solver provides the reference curves for the coupled 2-D runs, its constitutive equations, phase-window closures, conservation properties, and step-size sensitivity must be verified independently.

**What it tests.**
We verify 4 properties of `CoreFormationValidation`:

- pointwise equality (`rtol <= 1e-12`) of `metal_permeability_1d`, `roscoe_viscosity_1d`, `trap_fraction_1d`, `godunov_settling_flux_1d`, `rhocp_eff_1d` (closed metal window $[1213, 1263]$ K, open silicate window $(1400, 1800)$ K), and `radiogenic_heating_1d` (both $^{26}$Al and $^{60}$Fe) against `Erebus.jl`;
- agreement to `< 10^{-7}` K between `solve_core_formation_sphere` with segregation disabled ($X_{fe,0} = 0$) and `solve_porous_sphere` from the [magma ocean conductivity page](magma_ocean_conductivity.md);
- isothermal 1-D spherical drainage to packed-equivalent core radius $R_{c,pack} / R_p = ((0.20 - 0.05)/(0.65 - 0.05))^{1/3} = 0.6300$ at $1300$ K (percolation) and $(0.20 / 0.65)^{1/3} = 0.6751$ at $1650$ K (magma-ocean rain-out, with a Kynch rarefaction transition shell between $\phi = 0.40$ and $0.65$), with iron volume conservation better than `1e-13`;
- 1-D time-step refinement ($\Delta t = 10$ kyr versus $1$ kyr) and self-gravitational binding energy release $-\Delta U_{grav}$ versus cumulative viscous dissipation $\int Q_{diss} \, dV \, dt$.

**How we know the right answer.**
Mass conservation in a sphere with uniform initial $X_{fe,0}$, core packing $\phi_{pack}$, and mantle residual $X_{res}$ gives exact normalized core radius
$$\frac{R_c}{R_p} = \left( \frac{X_{fe,0} - X_{res}}{\phi_{pack} - X_{res}} \right)^{1/3}$$
which evaluates to $0.25^{1/3} = 0.62996$ for percolation ($X_{res} = 0.05$) and $(4/13)^{1/3} = 0.67511$ for complete rain-out ($X_{res} = 0$).

**Why it matters.**
Verifying that the 1-D time-step lag on the percolation case is below `2.5` K and that integrated viscous dissipation matches the self-gravitational binding energy change confirms that the reference solver is energetically and temporally converged.

**How to read the plot.**
There is nothing to plot here because these checks test exact algebraic and integral identities of the 1-D model.

!!! details "Test details"
    - Reference: exact spherical mass-balance radii, self-gravitational binding energy, and `PorousShellValidation.solve_porous_sphere`.
    - Tolerance: `1.0e-7` K on zero-segregation fallback; `atol = 0.006` on isothermal $R_c / R_p$; `2.5` K on 10 kyr versus 1 kyr centre temperature; `0.01` on cumulative enthalpy residual.
    - Test id: testsets "1-D reference constitutive laws, window closures and literal guards" and "1-D zero-segregation fallback, analytical core radii and step-size lag" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## Differentiation regimes over planetesimal radius and formation time

**Why this check exists.**
Single-body benchmarks check two points in parameter space.
Pinning a 4-by-4 grid over planetesimal radius and formation time catches any regression in sintering onset, $^{26}$Al heating, percolation, or magma-ocean rain-out in undifferentiated, percolative, and rain-out regimes.

**What it tests.**
`regime_table_1d` evaluates normalized core radius $R_c / R_p$ and centre peak temperature $T_{c,max}$ at $1.50$ Myr after formation (`Nr = 200`, $\Delta t = 10$ kyr, $\phi_{init} = 0.25$) for $R_p \in \{10, 20, 50, 100\}$ km and $t_{form} \in \{0.35, 0.85, 1.15, 2.00\}$ Myr.

**How we know the right answer.**
These 32 values are regression anchors of `solve_core_formation_sphere`, bounded physically by zero core below $T_{eut} = 1213$ K, $R_c / R_p \le 0.630$ for pure percolation, and $R_c / R_p \to 0.675$ when magma-ocean rain-out strips the mantle.

**Why it matters.**
Meteorite parent bodies span undifferentiated chondrites ($t_{form} \gtrsim 2$ Myr), partially differentiated primitive achondrites, and early-accreted magmatic iron cores ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).

**How to read the plot.**
There is no separate figure here because all 16 pairs of $(R_c / R_p, T_{c,max})$ appear directly in the table below.

| Radius $R_p$ (km) | $t_{form} = 0.35$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 0.85$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 1.15$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 2.00$ Myr ($R_c/R_p$, $T_{c,max}$ K) |
| :---: | :---: | :---: | :---: | :---: |
| 10 | `0.105`, `1254.6` | `0.000`, `1051.8` | `0.000`, `957.1` | `0.000`, `744.4` |
| 20 | `0.485`, `1585.6` | `0.340`, `1391.7` | `0.000`, `1231.0` | `0.000`, `848.3` |
| 50 | `0.670`, `1646.1` | `0.530`, `1592.2` | `0.475`, `1386.5` | `0.000`, `872.2` |
| 100 | `0.675`, `1787.9` | `0.655`, `1496.8` | `0.545`, `1305.8` | `0.000`, `872.2` |

Bodies formed at $2.00$ Myr stay below $900$ K and remain undifferentiated chondrites for all radii.
Intermediate bodies ($R_p = 20$ km at $0.85$ Myr; $R_p = 50$ and $100$ km at $1.15$ Myr) differentiate below $1400$ K by solid-state percolation alone ($R_c / R_p \le 0.545$).
Early-formed $50$ km and $100$ km bodies ($t_{form} = 0.35$ Myr) exceed the percolation ceiling $0.630$ and reach $R_c / R_p = 0.670$ and $0.675$ by magma-ocean droplet rain-out.

!!! details "Test details"
    - Reference: regression values of `regime_table_1d` (`Nr = 200`, `t_end_yr = 1.5e6`).
    - Tolerance: `atol = 0.005` on $R_c / R_p$ and `atol = 0.3` K on $T_{c,max}$.
    - Test id: testset "1-D differentiation regime table across planetesimal radius and formation time" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## What the model leaves out

These simplifications apply to both `Erebus.jl` and the 1-D reference in the benchmark cases above:

- Liquid metal density is held constant at $5450$ kg/m$^3$ (`metal_density_mode = :constant`), and volatile partitioning (`metal_partition.active = false`) and redox buffering (`redox.active = false`) are turned off; alloy equations of state and siderophile partitioning have separate unit benchmarks in [Core geochemistry](../reference/benchmarks/core_geochemistry.md).
- Matrix compaction of residual silicate porosity inside the packed core ($\phi_{pack} = 0.65 \to 1.0$) is not modelled; cores saturate at $\phi_{pack} = 0.65$.
- Bulk matrix Stokes flow is suppressed via $\eta_{min} = 10^{21}$ Pa s so differentiation proceeds on a hydrostatically stationary spherical frame without diapiric overturn.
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
