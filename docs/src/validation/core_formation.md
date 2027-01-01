# Core Formation

## What this page checks

This page checks how `Erebus.jl` forms a metal core inside a porous planetesimal during a full simulation.
The metal is an iron-nickel-sulfur alloy: it melts before the rock, flows inward, and collects at the centre.
Validation here means that we run `Erebus.jl` on cases with known answers from closed-form single-step integrals, exact spherical mass balance, and a standalone 1-D spherical finite-volume solver of the same governing porosity, melting, conductivity and drift-flux laws.
The single-step integrals and isothermal mass-balance radii check `Erebus.jl` against exact formulas independent of the discrete transport scheme, while the 1-D spherical solver checks the full coupled time loop.
Without these checks, a simulation could leave too much metal in a magma ocean, lose metal mass, omit the metal latent heat, or overheat the core by leaving $^{26}$Al in the metal.

### The physics in brief

The metal alloy starts to melt at the eutectic temperature $T_{eut} = 1213$ K, below the silicate solidus $T_s = 1400$ K where the silicate rock starts to melt ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); see also [Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology) on sulfur-bearing core crystallization).
In solid or weakly molten rock, liquid metal flows inward through pores between silicate grains (Darcy percolation).
This flow stops when the liquid metal volume fraction falls to the percolation threshold $\phi_{crit,perc} = 0.05$ ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
When the silicate melt fraction passes the model threshold $F_{perc\_end} = 0.50$ (at $1600$ K), the solid rock framework breaks down.
The remaining metal then sinks as liquid droplets through a magma ocean ([Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).

### How the page is laid out

The page has 6 validation cases, followed by the model limits and the complete CI record table:

- Core growth by percolation in a 20 km planetesimal, against a 1-D model: the case that continuous integration (CI) runs on every pull request at `Nx = 65`.
- A finer grid (`Nx = 129`) and metal rain-out in a 50 km magma ocean.
- Runs with a wrong setting: low permeability, no droplet settling, no metal latent heat.
- One time step against exact formulas: metal flux, heating, pores and 3-D geometry.
- Checks of the 1-D reference model itself.
- The 1-D model over planetesimal radius and formation time (a 4-by-4 table).
- What the model leaves out.
- All recorded values.

Each case states why the check exists, what it tests, how we know the right answer, and why it matters.
The collapsed "Test details" box at the end of each case lists the reference, the tolerances, the test identifiers, and the command.

## Terms on this page

- Metal: the iron-nickel-sulfur alloy; this page says "metal" for it everywhere, including where a test identifier or record key says `iron` or `fe`.
- Bulk metal fraction $X_{fe}$, dimensionless: the volume fraction of metal in the pore-free grain mixture.
- Molten metal fraction $\phi_m$, dimensionless: the liquid metal volume fraction $X_{fe} F_{fe}(T)$, where $F_{fe}(T)$ rises linearly from 0 at $1213$ K to 1 at $1263$ K.
- Percolation threshold $\phi_{crit,perc}$, dimensionless: the minimum liquid metal fraction ($0.05$) needed for an interconnected grain-boundary network in solid silicate.
- Trap fraction $\phi_{trap}(F)$, dimensionless: the capillary-trapped liquid metal fraction ($\phi_{trap} = 0.02$ in solid rock, config key `phi_residual`) that drops smoothly to 0 between silicate melt fractions $0.40$ and $F_{perc\_end} = 0.50$.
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
        - Magma-ocean rain-out case (`rainout_r50_t0.35_phi0.25`): radius $R_p = 50$ km in a $120$ km box, formation time $t_{form} = 0.35$ Myr, $0.80$ Myr total, with steps of at most $10$ kyr and a temperature change of at most $20$ K per step (`time.DTmax`, the default).
    - Nodes outside $R_p$ hold the ambient disk temperature of $290$ K (`thermodynamics.surface_temperature = :fixed`).
    - Rock starts at $290$ K with initial porosity $\phi_{init} = 0.25$ and uniform metal fraction $X_{fe,0} = 0.20$, cold pressed under self-gravity with `porosity.model = "henke2012"` ([Henke et al., 2012](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering); [Lichtenberg et al., 2016a](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering)).
    - Decay of $^{26}$Al heats only the silicate fraction $(1 - \phi_d)(1 - X_{fe})$ ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)), so metal drainage expels $^{26}$Al from the core into the mantle.
    - Metal melts linearly from $T_{eut} = 1213$ K to $1263$ K with metal latent heat $L_{metal} = 2.7 \times 10^5$ J/kg, solid density $\rho_{m,sol} = 5700$ kg/m$^3$, constant liquid density $5450$ kg/m$^3$, conductivity $30$ W/(m K), and volumetric heat capacity $4.0 \times 10^6$ J/(m$^3$ K).
    - Silicate rock melts linearly from $1400$ K to $1800$ K with latent heat $4.0 \times 10^5$ J/kg, density $3300$ kg/m$^3$, conductivity $3.0$ W/(m K), and volumetric heat capacity $3.3 \times 10^6$ J/(m$^3$ K).
    - Solid silicate viscosity stays at $\eta_{solid} = 10^{19}$ Pa s so crystal-suspension settling evaluates the unmodified [Roscoe (1952)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) curve.
    - Bulk solver floor viscosity is set to $\eta_{min} = 10^{21}$ Pa s paired with $\eta_{fluid,sil} = 10^{11}$ Pa s, keeping the 2-D bulk rock at rest while following the soft-turbulence conductivity law ([Solomatov, 2007](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)), which reaches `6463.30` W/(m K) above $F_{perc\_end} = 0.50$ in this set-up ([Magma ocean conductivity](magma_ocean_conductivity.md)).
    - Percolation uses modified Kozeny-Carman permeability with reference permeability $k_{ref} = 10^{-13}$ m$^2$ (config key `k_metal_ref`, lowered from the $10^{-9}$ m$^2$ schema default so $10$ kyr steps resolve porous drainage in about $110$ s of CI runtime), reference porosity $\phi_0 = 0.10$, power-law exponent $n = 3$ ([McKenzie, 1984](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)), liquid metal viscosity $10^{-2}$ Pa s, and `max_subcycles = 20000`.
    - Magma-ocean droplet settling uses fixed droplet diameter $d_{drop} = 5.0 \times 10^{-3}$ m and [Richardson and Zaki (1954)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) hindrance exponent $m = 4.5$.

---

## Core growth by percolation in a 20 km planetesimal, against a 1-D model

**Why this check exists.**
This check fails if the full time loop puts metal in the wrong radial shells or makes the centre too hot or too cold.
It fails if `Erebus.jl` uses the wrong 3-D marker weight $w_{3D} = 2r$, which converts 2-D marker area into 3-D spherical shell volume ($r$ is the distance from the centre), or if metal mass is lost at subcycled cell faces.
Together with the recorded regression bands and the coarse-face comparison (see **Known limit.**), it also fails if the metal latent heat $L_{metal}$ is missing or if $^{26}$Al stays inside segregated metal.

**What it tests.**
The percolation case (`R_p = 20` km, `t_form = 0.85` Myr) runs at `Nx = 65` ($\Delta x = 750$ m) for $1.20$ Myr.
We check 9 recorded metrics plus a matched cell-face diagnostic and a lower bound on crust thickness:

- the final 3-D core radius $R_c$ against the 1-D reference;
- the half-core growth time $t_{50}$ against the 1-D reference;
- the mean binned metal fraction $X_{fe}$ in the depleted percolation shell ($10.5$ to $12.5$ km);
- the centre-bin median peak temperature $T_{c,max}$ against both the fine harmonic 1-D reference and a coarse-face arithmetic 1-D solve ("harmonic" and "arithmetic" are two ways to average neighbouring cell conductivities onto the face between them);
- the relative L2 error of $T_{max} - 290$ K over hot bins where 1-D $T_{max} \ge 1100$ K;
- the unsintered porous shell depth $d_{shell}$ against the 1-D reference (and bounded between $0.5 \Delta x$ and $2 \Delta x$);
- the relative drift of total 3-D planetesimal metal volume from start to end;
- the discrete thermal linear-system residual of the final 2-D step;
- the cumulative thermal-step latent-heat enthalpy residual of the 1-D reference run.

**How we know the right answer.**
The standalone 1-D solver `solve_core_formation_sphere` in `benchmarks/validation_core_formation.jl` integrates `Nr = 500` spherical shells from raw constants without calling `Erebus.jl` functions.
In this case, $^{26}$Al expulsion from the core and metal latent heat $L_{metal}$ hold the 1-D peak centre temperature at `1513.48` K.
At most 28 % of the silicate is then molten, below the $F_{perc\_end} = 0.50$ at which the rock framework breaks down.
Segregation therefore runs purely by Darcy percolation: the core grows to `9040` m ($0.452 R_p$) with $t_{50} = 0.64$ Myr, and the shell at $10.5$ to $12.5$ km drains toward `0.0776`, above the percolation threshold $\phi_{crit,perc} = 0.05$.

!!! details "The 1-D coupled spherical core-formation model"
    Each outer step $\Delta t$ updates enclosed-mass gravity $g(r)$ and hydrostatic pressure $P(r)$ from porous composite density $\rho_{tot} = (1 - \phi_d)[(1 - X_{fe})\rho_{sil} + X_{fe}\rho_{met}(T)]$.
    In sintered shells ($\phi_d < 10^{-3}$), explicit subcycled finite-volume drift-flux transport moves cell metal volume $m_{fe,i} = X_{fe,i} V_i$ inward through spherical faces $A_{f,i} = 4\pi r_{f,i}^2$.
    Each face combines donor percolation flux and upwind-limited (Godunov) hindered Stokes flux, bounded by donor trap fraction $\phi_{trap}(F_{sil})$ and receiver packing limit $\phi_{pack} = 0.65$.
    Substeps exchange counterflow sensible heat $[(\rho C_p)_m T^*_D - (\rho C_p)_s T^*_R]\Delta V$ and add gravitational dissipation $Q_{diss} = \Delta\rho \, g \, J_r$ ([Monteux et al., 2009](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
    An implicit tridiagonal backward-Euler step then solves spherical heat conduction with apparent heat capacity over both melting windows, followed by [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) hot sintering.
    `enthalpy_residual_1d` compares $\sum V_i (1 - \phi_{d,i}) [h(T^{n+1}_i, X_{fe,i}) - h(T^n_i, X_{fe,i})]$ over each thermal step against the integrated heat source, checking that the step-start apparent heat capacity resolves phase-change latent heat; gravitational energy release is checked separately against $-\Delta U_{grav}$.

**Why it matters.**
Porous percolation below the silicate solidus determines whether small or moderately late planetesimals form metal cores while keeping unmelted silicate mantles and porous chondritic crusts ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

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
It shows the rain-out case with a dashed green line (1-D model) and magenta squares (`Nx = 65`).
Horizontal dotted lines mark the packing limit $\phi_{pack} = 0.65$, the initial fraction $X_{fe,0} = 0.20$, and the percolation threshold $\phi_{crit,perc} = 0.05$.
Panel (b) plots normalized core radius $R_c(t) / R_p$ against time after formation $t - t_{form}$ in Myr, plus the grey dash-dot curve at $0.1 \times k_{ref}$.
The single open green triangle is the final core radius of the rain-out case at `Nx = 129`; its history and its metal profile are not recorded.
This CI case asserts only the `Nx = 65` percolation values (orange diamonds) against the solid blue 1-D line; the `Nx = 129` and rain-out marks belong to the next case, and the grey dash-dot curve belongs to the wrong-setting runs.
The `Nx = 129` series plot every second radial bin so the markers stay legible, and the scalar pass values appear in the record table at the end of the page.

**Known limit.**
The centre peak temperature at `Nx = 65` lies `7.5` K below the fine 1-D value (`1506.01` K versus `1513.48` K) for three reasons:

- The core conducts heat at `16.98` W/(m K) at the packing limit $\phi_{pack} = 0.65$, about 5 times the `3.54` W/(m K) conductivity of drained mantle ($X_{fe} \approx 0.07$).
- `Erebus.jl` takes the arithmetic mean of marker conductivities on each staggered grid face, whereas the fine 1-D reference takes the harmonic mean.
- At `Nx = 65` the coarse arithmetic face at the core edge lets heat leave the core slightly faster.

A 1-D run with the same coarse arithmetic faces (`Nr = 27`, matching $\Delta x = 750$ m) agrees with the 2-D value to inside `12.0` K.
`check_physics_regression_bands` holds the recorded value to `1.5` K, so a `+25` K missing-latent-heat fault cannot hide inside the `32.0` K band against the fine harmonic 1-D model.
Similarly, the `240` m 1-D unsintered shell is thinner than one `750` m cell at `Nx = 65`, so both a `375.0` m lower-bound test and a `375.0` m regression band prevent a zero-depth crust.

!!! details "Test details"
    - Reference: `solve_core_formation_sphere` and `run_percolation_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance:
        - core radius at `Nx = 65`: inside `1.25` cells (`937.5` m) of 1-D;
        - half-core growth time $t_{50}$: inside `4.0e4` yr (`4` steps) of 1-D;
        - depleted shell $X_{fe}$ ($10.5$ to $12.5$ km): inside `0.025` of 1-D;
        - centre peak temperature: inside `32.0` K of fine harmonic 1-D, inside `12.0` K of coarse arithmetic 1-D, and inside `1.5` K regression band;
        - hot-bin relative L2 error: at most `0.04`;
        - porous shell depth: inside `max(dx, 0.15 d_shell_ref)` (`750.0` m), in `[375.0, 1500.0]` m, and inside `375.0` m regression band;
        - 3-D metal inventory drift: at most `1.5e-5`;
        - thermal linear-system residual: at most `1.0e-9`; 1-D thermal-step enthalpy residual: at most `0.01`.
    - Test id: `core_radius_nx65`, `core_t50_yr_nx65`, `depleted_mantle_xfe_nx65`, `centre_tmax_nx65`, `tmax_rel_l2_hot_nx65`, `porous_shell_depth_nx65`, `iron_inventory_drift_nx65`, `energy_lse_residual_nx65`, `enthalpy_residual_1d` in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. tools/check_validation.jl --check`.

---

## A finer grid (Nx = 129) and metal rain-out in a 50 km magma ocean

**Why this check exists.**
The CI case above tests only percolation, in rock with a melt fraction below $0.40$, and only on one grid.
This case fails if spatial errors do not shrink on a finer grid, if 3-D metal mass drifts during rapid droplet settling, or if the switch from trapped percolation to droplet rain-out between the melt fractions $0.40$ and $F_{perc\_end} = 0.50$ is broken.

**What it tests.**
The record file `benchmarks/records/core_formation_suite.toml` holds 3 runs; CI does not rerun them, and instead verifies their config SHA-256, pinned 1-D references, and tolerances:

- the percolation case (`R_p = 20` km, `t_form = 0.85` Myr) at `Nx = 129` ($\Delta x = 375$ m);
- the magma-ocean rain-out case (`R_p = 50` km, `t_form = 0.35` Myr) at `Nx = 65` ($\Delta x = 1875$ m);
- the magma-ocean rain-out case at `Nx = 129` ($\Delta x = 937.5$ m), of which the record holds the final core radius and the final centre temperature.

Automated tests also verify that both percolation and rain-out errors in core radius and centre temperature at `Nx = 129` shrink below `0.75` times their `Nx = 65` values.
They verify that 3-D metal inventory drift on rain-out stays at most `5.0e-5`.
The metal left in the molten shell ($34$ to $40$ km) at `Nx = 65` is `0.015`, against `0.0014` in the 1-D model, and misses its limit of `0.010`.
The record lists this metric as a known failure, with the unchanged limit and the reason.
CI runs the same rain-out case at `Nx = 41` and checks its final core radius (inside 2 cells) and its final centre temperature (inside `20.0` K) against the 1-D model.
It also checks that the core radius agrees inside half a cell with a 1-D model that has the cells and the face mean of the 2-D grid.
Two checks at `Nx = 41` miss their limits and stay marked as broken tests: the metal left at $34$ to $40$ km is `0.066` (limit `0.030`), and switching the settling of droplets off changes it by `0.020` only (at least `0.025` wanted).

**How we know the right answer.**
Both cases are compared with `solve_core_formation_sphere` at `Nr = 500`, with steps of $10$ kyr for percolation and $1$ kyr for rain-out.
In the $50$ km body formed at $t_{form} = 0.35$ Myr, interior temperatures pass $1590$ K, where nearly half of the silicate is molten.
There the trap fraction $\phi_{trap}$ falls towards 0 and metal sinks as droplets, growing a core of `32400` m ($0.648 R_p$) while leaving almost no metal in the molten shell.
The 1-D result has converged in time: steps of $250$ yr lower the peak temperature by $0.3$ K and leave the core radius as it is.

**Why it matters.**
Complete droplet rain-out in magma oceans versus incomplete percolation in cooler bodies separates fully differentiated magmatic iron parent bodies from primitive achondrites that kept stranded metal ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).

**How to read the plot.**
Both panels of the figure above show percolation with `Nx = 65` and `Nx = 129` and rain-out with `Nx = 65`.
For rain-out with `Nx = 129`, panel (b) shows the core radius at the end.
In panel (a), the rain-out markers stay below $X_{fe} = 0.01$ between $r / R_p = 0.65$ and $0.74$ and then rise to $0.09$ at $0.82$.
The line of the 1-D model stays low further out, to $r / R_p = 0.87$ (**Known limit** below gives the cause).
The percolation markers stay above $0.05$ throughout the mantle.

**Known limit.**
The steps of the rain-out case must be short, for two reasons.
Both `Erebus.jl` and the 1-D model take the conductivity and the apparent heat capacity from the start of a step.
With steps of $10$ kyr the 1-D model skips part of the silicate latent-heat window: its peak temperature is then `1668.3` K instead of `1598.7` K, and its enthalpy residual is `0.0228` instead of `0.0013`.
`Erebus.jl` also takes the spherical heat term from the start of a step ([Discretization and Numerics](../explanations/discretization_numerics.md)), and this term can overshoot where the metal of the core conducts heat much better than the rock around it.

The default limit of $20$ K per step is short enough here.
At `Nx = 65` it gives the same end as $3200$ fixed steps of $250$ yr: a centre temperature of `1595.5` K and a core radius of `30.5` km.
The core of the 1-D model is larger (`32.4` km), so this difference of 1.9 km does not come from the step.

The difference comes from the cell width and from the conductivity that `Erebus.jl` uses at a cell face.
Where the conductivity changes from cell to cell, `Erebus.jl` takes the arithmetic mean at the face, and the fine 1-D model takes the harmonic mean.
The largest change is at the edge of the magma ocean, between rock and melt that convects.
The 1-D model on cells of 3 km shows what the mean does.
Its core is `29.4` km with the arithmetic mean at all faces and `32.4` km with the harmonic mean at all faces.
The harmonic mean only at the faces next to porous rock leaves the core at `29.4` km, so the faces inside the body decide.

On fine cells the porous outer 100 m of the body matter too, because this thin layer holds heat back and no cell of the 2-D grids resolves it.
A fine 1-D run without pores ends with a core of `30.7` km.
These effects do not add up, because each of them changes how long the outer mantle stays hot.
The trapped metal goes free while the silicate melt fraction rises from $0.40$ ($1560$ K) to $0.50$ ($1600$ K), and the outer mantle peaks at $1590$ to $1598$ K, close to the end of this range.
A few kelvin therefore decide how much metal of the outer mantle sinks.
The 1-D model shows the same shift when it uses the cells and the arithmetic mean of the 2-D grid:

| `Nx` | Cell width [km] | Core, `Erebus.jl` [km] | Core, 1-D model on the same cells [km] | Metal fraction at 34 to 40 km, 1-D model on the same cells |
|:---:|:---:|:---:|:---:|:---:|
| `41` | `3.0` | `29.0` | `29.4` | `0.040` |
| `65` | `1.875` | `30.5` | `29.6` | `0.005` |
| `129` | `0.9375` | `31.3` | `31.1` | `0.002` |
| 1-D reference | `0.1` | | `32.4` | `0.001` |

`Erebus.jl` keeps more metal at 34 to 40 km than the 1-D model on the same cells: `0.066` against `0.040` at `Nx = 41`, `0.015` against `0.005` at `Nx = 65`, and `0.004` against `0.002` at `Nx = 129`.
The two effects above do not explain this part, and its cause is open.

```@raw html
<!-- VALIDATION_RECORD_START: core_formation_suite -->
```

**Validation record**: `benchmarks/records/core_formation_suite.toml` (Source commit `dd2fe663`, config SHA-256 `7b3093acec88`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `percolation_r20_t0.85_phi0.25` | Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=129) | 129 | `8.7633e+03` | `9.0400e+03` | `atol=4.69e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Time after formation to reach half of the final 1-D core radius (Nx=129) | 129 | `6.4000e+05` | `6.4000e+05` | `atol=3.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Mean binned bulk metal volume fraction in the depleted percolation shell [10.5, 12.5] km (Nx=129) | 129 | `7.5971e-02` | `7.7623e-02` | `atol=1.80e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=129) | 129 | `1.5107e+03` | `1.5135e+03` | `atol=1.80e+01, rtol=0.00e+00` | K | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=129) | 129 | `1.4691e-02` | `0.0000e+00` | `<= 2.20e-02` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=129) | 129 | `2.0044e-06` | `0.0000e+00` | `<= 1.50e-05` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `3.0460e+04` | `3.2400e+04` | `atol=3.75e+03, rtol=0.00e+00` | m | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Mean binned residual metal fraction in the molten magma-ocean shell [34, 40] km (Nx=65) | 65 | `1.5476e-02` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **KNOWN FAIL** |
| `rainout_r50_t0.35_phi0.25` | Median centre peak temperature of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `1.5965e+03` | `1.5987e+03` | `atol=1.00e+01, rtol=0.00e+00` | K | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Centre temperature at the end of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `1.5955e+03` | `1.5975e+03` | `atol=1.00e+01, rtol=0.00e+00` | K | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory on rain-out (Nx=65) | 65 | `1.9054e-05` | `0.0000e+00` | `<= 5.00e-05` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=129) | 129 | `3.1275e+04` | `3.2400e+04` | `atol=1.88e+03, rtol=0.00e+00` | m | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Centre temperature at the end of the magma-ocean rain-out case against 1-D (Nx=129) | 129 | `1.5964e+03` | `1.5975e+03` | `atol=6.00e+00, rtol=0.00e+00` | K | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: core_formation_suite -->
```

!!! details "Test details"
    - Reference: `percolation_reference_solution` and `rainout_reference_solution` in `benchmarks/validation_core_formation.jl`; a test checks that every pinned entry in `SUITE_REFERENCE_VALUES` matches a fresh 1-D solve to `1e-12`.
    - Tolerance: at `Nx = 129` on percolation, core radius inside `468.75` m, $t_{50}$ inside `3.0e4` yr, depleted $X_{fe}$ inside `0.018`, centre peak inside `18.0` K, relative L2 at most `0.022`, metal drift at most `1.5e-5`; on rain-out, core radius inside `2.0` cells (`3750.0` m at `Nx = 65`, `1875.0` m at `Nx = 129`), molten-shell $X_{fe}$ at most `0.010` (`Nx = 65`), centre peak inside `10.0` K (`Nx = 65`), final centre temperature inside `10.0` K (`Nx = 65`) and `6.0` K (`Nx = 129`), metal drift at most `5.0e-5` (`Nx = 65`).
    - Test id: `core_formation_suite` in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. scripts/run_validation_core_formation.jl <run_dir>`, then `julia --project=. tools/export_validation_core_formation.jl --suite <run_dir>` and `python3 scripts/generate_validation_core_formation_figures.py <run_dir> docs/src/assets`.

---

## Runs with a wrong setting: low permeability, no droplet settling, no metal latent heat

**Why this check exists.**
The pass limits of the cases above are useful only if runs with broken transport or missing latent heat fall outside them.
A 10-fold permeability drop, disabled percolation, or zero metal latent heat must each produce a shift that fails the nominal tolerances.
Disabled droplet settling changes the result less than these tolerances on the coarse grid of the test, so the test compares this run with the run that has settling.

**What it tests.**
Four coupled 2-D control comparisons run in the test suite:

- lowering `k_metal_ref` by a factor of 10 ($10^{-14}$ m$^2$) in the percolation case at `Nx = 41` over 120 steps (and `Nx = 65` in panel (b));
- turning off percolation (`percolation_active = false, settling_active = true`) in the percolation case at `Nx = 41` over 120 steps so `:metal` stays allocated with zero core growth;
- comparing nominal metal latent heat $L_{metal} = 2.7 \times 10^5$ J/kg against $L_{metal} = 0$ with percolation off over 60 steps at `Nx = 25`;
- turning off droplet settling (`settling_active = false`) in the magma-ocean rain-out case at `Nx = 41` over $0.80$ Myr.

**How we know the right answer.**
Lowering $k_{ref}$ by 10 slows Darcy drainage, delaying $t_{50}$ by `8.0e4` to `2.5e5` yr (more than twice the `4.0e4` yr tolerance) and leaving a smaller core at $1.20$ Myr.
Turning off percolation at fixed $X_{fe,0} = 0.20$ keeps $^{26}$Al in the centre and leaves the centre conductivity at `5.04` instead of `16.98` W/(m K), raising the 120-step peak centre temperature by `45.0` to `85.0` K.
Setting $L_{metal} = 0$ during metal melting raises the 60-step centre temperature by `40.0` to `70.0` K ($\Delta T \approx X_{fe}\rho_{m,sol}L_{metal} / (\rho C_p) \approx 89.5$ K over the full melting window of the metal, with solid metal density $\rho_{m,sol} = 5700$ kg/m$^3$; radial conduction reduces the actual rise).
Turning off `settling_active` blocks droplet rain-out above the melt fraction $0.40$ and should leave `0.025` to `0.16` extra $X_{fe}$ in the molten shell.
The run leaves only `0.020` extra, because metal also stays trapped in the run with settling.
The test therefore passes from `0.004` to `0.16`, and the wanted lower limit stays a broken test.

**Why it matters.**
Each wrong-setting run checks one coupled mechanism: Darcy mobility, core-mantle heat-source and conductivity partitioning, metal latent heat $L_{metal}$, and Stokes droplet rain-out.

**How to read the plot.**
Panel (b) of the figure above plots the grey dash-dot curve for the $0.1 \times k_{ref}$ control at `Nx = 65`, lagging behind the nominal trajectories; the temperature-shift and stranded-metal controls have no separate figure because they assert scalar differences on coarse grids.

**Known limit.**
The numerical shift intervals above come from the coupled 2-D control runs bounded by enthalpy scaling rather than an analytical closed-form temperature solution.

!!! details "Test details"
    - Reference: `frozen_metal_latent_control`, `run_percolation_case`, and `run_rainout_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance: $0.1 \times k_{ref}$ delays $t_{50}$ by `8.0e4` to `2.5e5` yr; disabled percolation raises 120-step $T_c$ by `45.0` to `85.0` K; $L_{metal} = 0$ raises 60-step $T_c$ by `40.0` to `70.0` K; `settling_active = false` strands `0.004` to `0.16` extra $X_{fe}$ in the molten shell (the lower limit of `0.025` is a broken test).
    - Test id: testset "Frozen-metal L_metal control and coupled 2-D percolation & rain-out mutants" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## One time step against exact formulas: metal flux, heating, pores and 3-D geometry

**Why this check exists.**
Long planetesimal runs approach drainage equilibria where moderate rate-factor errors, broken sensible-heat conservation, or dissipation prefactor mistakes could partly cancel over time.
Single-step checks against closed-form integrals catch factor and sign errors directly.

**What it tests.**
Five targeted 2-D checks test `apply_metal_segregation!` and `interpolate_markers_to_grid!`:

- sub-step Darcy liquid volume crossing $r_0 = 0.55 R_p$ at $\phi_m = 0.08$ over $200$ s (`Nx = 65`) against $4\pi r_0^2 (k_m / \eta_m) \Delta\rho \, g(r_0) \Delta t$ (`rtol = 0.08`, rejecting a flux reduced to `0.75` of the Darcy rate by multiplying by $(\phi_m - \phi_{trap})/\phi_m$ twice), plus 2-D slice gravitational dissipation against $(\pi / 2) R_p^2 (k_m / \eta_m) (\Delta\rho \, g_R)^2 \Delta t$ (`rtol = 0.12`);
- sub-step hindered Stokes volume crossing $r_0 = 0.55 R_p$ at $T = 1650$ K ($F = 0.625$, $\phi_m = 0.20$) over $5$ s (`Nx = 65`) against $4\pi r_0^2 v_0(r_0) \phi_m (1 - \phi_m / \phi_{pack})^{4.5} \Delta t$ (`rtol = 0.08`), with error shrinking from `Nx = 33` to `Nx = 65`;
- segregation energetics: positive gravitational dissipation (`segregation_heating = true` versus zero when `false`), zero sensible-heat source (`<= 1.0e-10` W/m$^3$) on an isothermal $1350$ K sphere with unequal phase heat capacities, 3-D spherical sensible-enthalpy conservation (`<= 1.0e-10` relative imbalance) at equal phase heat capacity on $T(r) = 1380 - 100 (r / R_p)^2$ K, and inner cooling (`< -1.0e-3` W/m$^3$) paired with outer-rim warming (`> 1.0e-3` W/m$^3$) at nominal phase heat capacities;
- dry-porosity immobility in both `interpolate_markers_to_grid!` and `apply_metal_segregation!` when $\phi_d = 0.05 \ge 10^{-3}$ (`0` subcycles even when a liquid metal fraction of `0.20` is placed on the markers under gravity, versus active subcycling at $\phi_d = 0$);
- isothermal magma-ocean core radius fraction under 3-D spherical weights (`spherical_metric = true`, $(0.20 / 0.65)^{1/3} = 0.675$) versus 2-D planar weights (`spherical_metric = false`, $(0.20 / 0.65)^{1/2} = 0.555$).

**How we know the right answer.**
For a uniform sphere of density $\rho_0$, gravity is exact ($g(r) = g_R r / R_p$), so both the 3-D volume flux across $r_0$ and the 2-D slice dissipation integral $(\pi / 2) R_p^2 (k_m / \eta_m) (\Delta\rho \, g_R)^2 \Delta t$ follow in closed form.
Likewise, counterflow sensible-heat exchange must vanish on an isothermal sphere, conserve 3-D enthalpy at equal phase heat capacity, cool the hot core receiving cold metal, and warm the outer donor rim receiving rising silicate, while 3-D spherical versus 2-D cylindrical volume conservation fixes the ratio of core radius in 3-D to that in 2-D.

**Why it matters.**
Using 2-D planar weights instead of $w_{3D} = 2r$ shrinks the core radius by $12\%$ of $R_p$, and allowing metal flow before pore sintering violates the [Neumann et al. (2012)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) porous differentiation sequence.

**How to read the plot.**
There is no figure here because these checks assert single-step closed-form integrals, 3-D enthalpy conservation, and exact 3-D versus 2-D core-radius ratios.

!!! details "Test details"
    - Reference: closed-form spherical flux and 2-D dissipation integrals, 3-D counterflow enthalpy closure, and volume-conservation core radii in `substep_darcy_flux_check`, `substep_stokes_flux_check`, `substep_segregation_energetics_check`, and `planar_vs_spherical_core_check`.
    - Tolerance: `rtol = 0.08` on 3-D control-surface volume flux; `rtol = 0.12` on 2-D dissipation integral; `1.0e-10` on isothermal zero source and equal-capacity 3-D sensible imbalance; `1.0e-12` on marker metal conservation; `[0.63, 0.71]` spherical versus `[0.51, 0.59]` planar core radius fraction.
    - Test id: testset "2-D sub-step analytical flux anchors, energetics, dry-porosity guard and planar mutant" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## Checks of the 1-D reference model itself

**Why this check exists.**
Because the 1-D solver provides the reference curves for the coupled 2-D runs, its constitutive laws, phase-window boundaries, $^{26}$Al and $^{60}$Fe partitioning, mass conservation, and gravitational energy closure must be checked on their own.

**What it tests.**
We verify 4 properties of `CoreFormationValidation`:

- pointwise equality (`rtol <= 1e-12`) of `metal_permeability_1d`, `roscoe_viscosity_1d`, `trap_fraction_1d`, `godunov_settling_flux_1d`, `rhocp_eff_1d` (closed metal window $[1213, 1263]$ K, open silicate window $(1400, 1800)$ K), and `radiogenic_heating_1d` for $X_{fe} \in \{0.0, 0.20, 0.60\}$ ($^{26}$Al and $^{60}$Fe) against `Erebus.jl`;
- agreement to `1.0e-7` K between `solve_core_formation_sphere` with segregation off ($X_{fe,0} = 0$) and `solve_porous_sphere` from [Magma Ocean Conductivity](magma_ocean_conductivity.md);
- isothermal 1-D drainage to packed-equivalent core radius $R_{c,pack} / R_p = ((0.20 - 0.05)/(0.65 - 0.05))^{1/3} = 0.62996$ at $1300$ K (percolation) and $(0.20 / 0.65)^{1/3} = 0.67511$ at $1650$ K (rain-out, with a hindered-settling transition layer between $\phi = 0.40$ and $\phi_{pack} = 0.65$), conserving metal volume to `1e-13`;
- percolation step-size lag ($\Delta t = 10$ kyr versus $1$ kyr below `2.5` K) and agreement inside `[0.98, 1.02]` between integrated viscous dissipation $\int Q_{diss} \, dV \, dt$ and self-gravitational binding energy release $-\Delta U_{grav}$ on both percolation and rain-out.

**How we know the right answer.**
Mass conservation in a sphere with initial metal fraction $X_{fe,0}$, core packing limit $\phi_{pack}$, and mantle residual $X_{res}$ gives the exact normalized packed-core radius:

$$\frac{R_{c,pack}}{R_p} = \left( \frac{X_{fe,0} - X_{res}}{\phi_{pack} - X_{res}} \right)^{1/3}$$

This equals $0.25^{1/3} = 0.62996$ (`0.630`) for percolation ($X_{res} = 0.05$) and $(4/13)^{1/3} = 0.67511$ (`0.675`) for complete rain-out ($X_{res} = 0$).

**Why it matters.**
Closing the self-gravitational binding energy budget to within $2\%$ (`0.9961` on percolation at $\Delta t = 10$ kyr, `0.9910` on rain-out at $\Delta t = 10$ kyr, and `0.9994` on rain-out at $\Delta t = 1$ kyr) confirms that subcycled face dissipation matches the potential energy lost by sinking metal.

**How to read the plot.**
There is no figure here because these checks test exact algebraic and integral identities of the 1-D model.

!!! details "Test details"
    - Reference: exact spherical mass-balance radii, self-gravitational binding energy, and `PorousShellValidation.solve_porous_sphere`.
    - Tolerance: `1.0e-7` K on zero-segregation fallback; `atol = 0.006` on isothermal $R_{c,pack} / R_p$; `2.5` K on percolation 10 kyr versus 1 kyr centre temperature; `[0.98, 1.02]` on dissipation-to-binding-energy ratio; `0.01` (`0.005` on 1 kyr rain-out) on cumulative thermal-step enthalpy residual.
    - Test id: testsets "1-D reference constitutive laws, window closures and literal guards" and "1-D zero-segregation fallback, analytical core radii and step-size lag" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## The 1-D model over planetesimal radius and formation time

**Why this check exists.**
The 2 planetesimal cases above sample only 2 points in size and formation time.
This case pins the 1-D reference model on a 4-by-4 grid of radius and formation time: it fails if a change to the 1-D model shifts sintering onset, $^{26}$Al heating, percolation, or rain-out in bodies with no core, percolation cores, and magma oceans.
It does not run `Erebus.jl`, so a fault in `src/` does not make this test fail.

**What it tests.**
`regime_table_1d` evaluates normalized core radius $R_c / R_p$ and centre peak temperature $T_{c,max}$ at $1.50$ Myr after formation (`Nr = 200`, $\Delta t = 10$ kyr, $\phi_{init} = 0.25$) for $R_p \in \{10, 20, 50, 100\}$ km and $t_{form} \in \{0.35, 0.85, 1.15, 2.00\}$ Myr.

**How we know the right answer.**
There is no external answer: these 32 values are regression outputs of `solve_core_formation_sphere`.
Physical limits bound them: no core forms below $T_{eut} = 1213$ K, $R_c / R_p \le 0.630$ for pure percolation, and $R_c / R_p \le 0.675$ when magma-ocean rain-out strips the mantle.

**Why it matters.**
Meteorite parent bodies span unmelted chondrites ($t_{form} \gtrsim 2$ Myr), partially differentiated primitive achondrites, and early-formed magmatic iron cores ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Lichtenberg et al., 2021](../reference/bibliography.md#Primary-References)).

**How to read the plot.**
There is no separate figure here because all 16 pairs of $(R_c / R_p, T_{c,max})$ appear directly in the table below.

| Radius $R_p$ (km) | $t_{form} = 0.35$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 0.85$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 1.15$ Myr ($R_c/R_p$, $T_{c,max}$ K) | $t_{form} = 2.00$ Myr ($R_c/R_p$, $T_{c,max}$ K) |
| :---: | :---: | :---: | :---: | :---: |
| 10 | `0.410`, `1465.1` | `0.000`, `1234.6` | `0.000`, `1090.1` | `0.000`, `829.3` |
| 20 | `0.560`, `1591.6` | `0.460`, `1547.8` | `0.340`, `1363.4` | `0.000`, `869.6` |
| 50 | `0.670`, `1666.7` | `0.560`, `1589.2` | `0.520`, `1340.9` | `0.000`, `872.2` |
| 100 | `0.675`, `1780.5` | `0.675`, `1489.2` | `0.570`, `1302.2` | `0.000`, `872.2` |

Bodies formed at $2.00$ Myr stay below $900$ K and remain undifferentiated chondrites at every radius.
The $10$ km body at $0.85$ Myr ($1234.6$ K) melts at most 43 % of its metal and forms no core.
The volume fraction of molten metal passes the threshold $\phi_{crit,perc} = 0.05$ only inside about $1.6$ km, where the metal fraction at the centre rises from $0.200$ to $0.218$.
Small early bodies ($10$ km at $0.35$ Myr) and intermediate bodies ($20$ km at $0.35$, $0.85$ and $1.15$ Myr; $50$ km at $0.85$ and $1.15$ Myr; $100$ km at $1.15$ Myr) form partial cores with $0.340 \le R_c / R_p \le 0.570$ below the $0.630$ percolation limit.
Early $50$ km and $100$ km bodies ($0.35$ Myr) reach $R_c / R_p = 0.670$ and $0.675$ by magma-ocean rain-out.
The $100$ km body at $0.85$ Myr reaches `0.675` because $^{26}$Al expelled into the overlying mantle heats the mantle shell to $1631.8$ K ($> 1600$ K) above the cooler `1489.2` K metal core ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

**Known limit.**
These 32 numbers are fixed-grid regression pins of `solve_core_formation_sphere` at `Nr = 200` and $\Delta t = 10$ kyr, not converged continuum values: in the hottest cell (`100` km at `0.35` Myr), single-step crossing of the melt window gives an enthalpy residual of `0.026` and shifts $T_{c,max}$ from `1780.5` K at `Nr = 200` to `1712.1` K at `Nr = 400`.

!!! details "Test details"
    - Reference: regression values of `regime_table_1d` (`Nr = 200`, `t_end_yr = 1.5e6`).
    - Tolerance: `atol = 0.003` on $R_c / R_p$ (less than one `0.005` shell) and `atol = 0.3` K on $T_{c,max}$.
    - Test id: testset "1-D differentiation regime table across planetesimal radius and formation time" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## What the model leaves out

These simplifications apply to both `Erebus.jl` and the 1-D reference in the benchmark cases above:

- Liquid metal density is constant at $5450$ kg/m$^3$ (`metal_density_mode = :constant`), and volatile partitioning (`metal_partition.active = false`) and redox buffering (`redox.active = false`) are off; sulfur-dependent alloy equations of state (`:sanloup2000`, `:morard2014`) are explained in [Iron Core Formation & Metal Segregation](../explanations/core_formation.md), and siderophile volatile partitioning is checked in [Volatile Transport, Partitioning & Escape](volatile_transport.md) and explained in [Redox, Partitioning & Mineralogy](../explanations/redox_partitioning_mineralogy.md).
- Matrix compaction of residual silicate inside the core ($\phi_{pack} = 0.65 \to 1.0$) is not modelled, so cores saturate at $\phi_{pack} = 0.65$.
- The bulk rock does not flow: the solver floor viscosity is set to $\eta_{min} = 10^{21}$ Pa s paired with $\eta_{fluid,sil} = 10^{11}$ Pa s, keeping the soft-turbulence conductivity ceiling above $F_{perc\_end} = 0.50$ unchanged while raising the ratio $\eta_{num} / \eta_{fluid,sil}$ over $0.30 < F < 0.50$ (where $\eta_{num} = \max(\eta, \eta_{min})$ is the numerical matrix viscosity; verified by `check_reference_literals_match_config`).
- Under `porosity.model = "henke2012"`, the outer planetesimal radius $R_p$ stays fixed during pore sintering.

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: core_formation -->
```

**Validation record**: `benchmarks/records/core_formation.toml` (Source commit `dd2fe663`, config SHA-256 `ccce1c384b7c`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `percolation_r20_t0.85_phi0.25` | Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=65) | 65 | `8.5364e+03` | `9.0400e+03` | `atol=9.38e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Time after formation to reach half of the final 1-D core radius (Nx=65) | 65 | `6.4000e+05` | `6.4000e+05` | `atol=4.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Mean binned bulk metal volume fraction in the depleted percolation shell [10.5, 12.5] km (Nx=65) | 65 | `7.5281e-02` | `7.7623e-02` | `atol=2.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=65) | 65 | `1.5060e+03` | `1.5135e+03` | `atol=3.20e+01, rtol=0.00e+00` | K | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=65) | 65 | `2.6204e-02` | `0.0000e+00` | `<= 4.00e-02` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median unsintered porous shell depth against the 1-D shell depth (Nx=65) | 65 | `3.7500e+02` | `2.4000e+02` | `atol=7.50e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=65) | 65 | `2.0005e-06` | `0.0000e+00` | `<= 1.50e-05` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Scaled energy residual of the last thermal step (Nx=65) | 65 | `4.7474e-15` | `0.0000e+00` | `<= 1.00e-09` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative thermal-step latent-heat enthalpy residual of the 1-D spherical reference | 1D | `1.9564e-03` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: core_formation -->
```
