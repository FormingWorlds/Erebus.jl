# Core Formation

## What this page checks

This page checks how `Erebus.jl` forms a metal core inside a porous planetesimal, including metal that a reaction adds to a full core.
The metal is an iron-nickel-sulfur alloy: it melts before the rock, flows inward, and collects at the centre.
Validation means that we run the code where another source gives the right answer, and compare.
Exact integrals give the result of single time steps, and mass balance gives the core radius at constant temperature.
For the full time loop, the comparison is a separate one-dimensional (1-D) spherical model.
It solves the same equations for porosity, melting, heat conduction and metal flow by the finite volume method.
Errors can leave too much metal in a magma ocean or remove metal from the body.
They can also change the heat budget through latent heat or the distribution of aluminium-26.

### The physics in brief

The metal alloy starts to melt at the eutectic temperature $T_{eut} = 1213$ K, below the silicate solidus $T_s = 1400$ K where the silicate rock starts to melt ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); see also [Chabot and Drake, 1999](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology) on sulfur-bearing core crystallization).
In solid or weakly molten rock, liquid metal flows inward through pores between silicate grains (Darcy percolation).
This flow stops when the liquid metal volume fraction falls to the percolation threshold $\phi_{crit,perc} = 0.05$ ([Yoshino et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).
When the silicate melt fraction passes the model threshold $F_{perc\_end} = 0.50$ (at $1600$ K), the solid rock framework breaks down.
The remaining metal then sinks as liquid droplets through a magma ocean ([Rubie et al., 2003](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation); [Solomatov, 2015](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology)).

### How the page is laid out

The page has 7 validation cases, followed by the model limits and the complete CI record table:

- Core growth by percolation in a 20 km planetesimal, against a 1-D model: the case that continuous integration (CI) runs on every pull request at `Nx = 65`.
- A finer grid (`Nx = 129`) and metal rain-out in a 50 km magma ocean.
- Runs with a wrong setting: low permeability, no droplet settling, no metal latent heat.
- One time step against exact formulas: metal flux, heating, pores and 3-D geometry.
- Checks of the 1-D reference model itself.
- The 1-D model over planetesimal radius and formation time (a 4-by-4 table).
- Metal in a core that is already full: what flows in, and what a reaction forms there.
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
- Packing limit $\phi_{pack}$, dimensionless: the metal volume fraction ($0.65$) at which no more metal flows into a cell.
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
    - Decay of $^{26}$Al heats only the silicate fraction $(1 - \phi_d)(1 - X_{fe})$ ([Lichtenberg et al., 2019](../reference/bibliography.md#Primary-References)), so metal drainage expels $^{26}$Al from the core into the mantle.
    - Metal melts linearly from $T_{eut} = 1213$ K to $1263$ K with metal latent heat $L_{metal} = 2.7 \times 10^5$ J/kg, solid density $\rho_{m,sol} = 5700$ kg/m$^3$, constant liquid density $5450$ kg/m$^3$, conductivity $40$ W/(m K), and volumetric heat capacity $4.0 \times 10^6$ J/(m$^3$ K).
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
- the mean binned metal fraction $X_{fe}$ in the depleted percolation shell ($7.5$ to $9.5$ km);
- the centre-bin median peak temperature $T_{c,max}$ against both the fine harmonic 1-D reference and a coarse-face arithmetic 1-D solve ("harmonic" and "arithmetic" are two ways to average neighbouring cell conductivities onto the face between them);
- the relative L2 error of $T_{max} - 290$ K over hot bins where 1-D $T_{max} \ge 1100$ K;
- the unsintered porous shell depth $d_{shell}$ against the 1-D reference (and bounded between $0.5 \Delta x$ and $2 \Delta x$);
- the relative drift of total 3-D planetesimal metal volume from start to end;
- the discrete thermal linear-system residual of the final 2-D step;
- the cumulative thermal-step latent-heat enthalpy residual of the 1-D reference run.

**How we know the right answer.**
The standalone 1-D solver `solve_core_formation_sphere` in `benchmarks/validation_core_formation.jl` integrates `Nr = 500` spherical shells from raw constants without calling `Erebus.jl` functions.
In this case, $^{26}$Al expulsion from the core and metal latent heat $L_{metal}$ hold the 1-D peak centre temperature at `1390.43` K, below the $1400$ K silicate solidus ($F = 0$ everywhere).
Segregation therefore runs purely by Darcy percolation: the core grows to `6680` m ($0.334 R_p$) with $t_{50} = 0.67$ Myr, and the shell at $7.5$ to $9.5$ km drains toward `0.0747` above the percolation threshold $\phi_{crit,perc} = 0.05$.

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
It shows the rain-out case with a dashed green line (1-D model), magenta squares (`Nx = 65`), and open green triangles (`Nx = 129`).
Horizontal dotted lines mark the packing limit $\phi_{pack} = 0.65$, the initial fraction $X_{fe,0} = 0.20$, and the percolation threshold $\phi_{crit,perc} = 0.05$.
Panel (b) plots normalized core radius $R_c(t) / R_p$ against time after formation $t - t_{form}$ in Myr, plus the grey dash-dot curve at $0.1 \times k_{ref}$.
This CI case asserts only the `Nx = 65` percolation values (orange diamonds) against the solid blue 1-D line; the `Nx = 129` and rain-out marks belong to the next case, and the grey dash-dot curve belongs to the wrong-setting runs.
The `Nx = 129` series plot every second radial bin so the markers stay legible, and the scalar pass values appear in the record table at the end of the page.

**Known limit.**
The centre peak temperature at `Nx = 65` lies `24.6` K below the fine 1-D value (`1365.85` K versus `1390.43` K) for three reasons:

- The core conducts heat at `27.05` W/(m K) at the packing limit $\phi_{pack} = 0.65$, nearly 5 times the `5.6` W/(m K) conductivity of drained mantle ($X_{fe} \approx 0.07$).
- `Erebus.jl` takes the arithmetic mean of marker conductivities on each staggered grid face, whereas the fine 1-D reference takes the harmonic mean.
- At `Nx = 65` the coarse arithmetic face at the core edge lets heat leave the core slightly faster.

A 1-D run with the same coarse arithmetic faces (`Nr = 27`, matching $\Delta x = 750$ m) agrees with the 2-D value to inside `12.0` K.
`check_physics_regression_bands` holds the recorded value to `1.5` K, so a `+25` K missing-latent-heat fault cannot hide inside the `32.0` K band against the fine harmonic 1-D model.
Similarly, the `400` m 1-D unsintered shell is thinner than one `750` m cell at `Nx = 65`, so both a `375.0` m lower-bound test and a `375.0` m regression band prevent a zero-depth crust.

!!! details "Test details"
    - Reference: `solve_core_formation_sphere` and `run_percolation_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance:
        - core radius at `Nx = 65`: inside `1.25` cells (`937.5` m) of 1-D;
        - half-core growth time $t_{50}$: inside `4.0e4` yr (`4` steps) of 1-D;
        - depleted shell $X_{fe}$ ($7.5$ to $9.5$ km): inside `0.025` of 1-D;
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
The CI case above tests only percolation below the silicate solidus, and only on one grid.
This case fails if spatial errors do not shrink on a finer grid, if 3-D metal mass drifts during rapid droplet settling, or if the switch from trapped percolation to droplet rain-out above $F_{perc\_end} = 0.50$ is broken.

**What it tests.**
The record file `benchmarks/records/core_formation_suite.toml` holds 3 runs; CI does not rerun them, and instead verifies their config SHA-256, pinned 1-D references, and tolerances:

- the percolation case (`R_p = 20` km, `t_form = 0.85` Myr) at `Nx = 129` ($\Delta x = 375$ m);
- the magma-ocean rain-out case (`R_p = 50` km, `t_form = 0.35` Myr) at `Nx = 65` ($\Delta x = 1875$ m);
- the magma-ocean rain-out case at `Nx = 129` ($\Delta x = 937.5$ m).

Automated tests also verify that both percolation and rain-out core-radius and centre-temperature errors at `Nx = 129` shrink below `0.75` times their `Nx = 65` values, that residual metal in the molten shell ($34$ to $40$ km) falls below `0.010` at `Nx = 65` and below `0.005` at `Nx = 129` (well below $\phi_{trap} = 0.02$ and $\phi_{crit,perc} = 0.05$), and that 3-D metal inventory drift on rain-out stays at most `5.0e-5`.

**How we know the right answer.**
Both cases are compared with `solve_core_formation_sphere` at `Nr = 500` and the same time step $\Delta t = 10$ kyr.
In the $50$ km body formed at $t_{form} = 0.35$ Myr, interior temperatures pass $1600$ K ($F > 0.50$).
There the trap fraction $\phi_{trap}$ falls to 0 and metal sinks as droplets, growing a core of `33000` m ($0.660 R_p$ at $\Delta t = 10$ kyr) while leaving almost no metal in the molten shell.

**Why it matters.**
Complete droplet rain-out in magma oceans versus incomplete percolation in cooler bodies separates fully differentiated magmatic iron parent bodies from primitive achondrites that kept stranded metal ([Goldstein et al., 2009](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology); [Benedix et al., 2000](../reference/bibliography.md#Normative-Accessory-Minerals-and-Meteorite-Petrology)).

**How to read the plot.**
Both panels of the figure above include the `Nx = 65` and `Nx = 129` markers for percolation and rain-out.
In panel (a), the rain-out markers drop to $X_{fe} \approx 0$ between $r / R_p = 0.68$ and $0.82$, whereas the percolation markers stay above $0.05$ throughout the mantle.

**Known limit.**
Both `Erebus.jl` and `solve_core_formation_sphere` evaluate thermal conductivity and apparent heat capacity once at the start of each $\Delta t = 10$ kyr step.
In the $50$ km body, crossing $1600$ K within a single $10$ kyr step skips part of the silicate latent-heat window, producing a 1-D thermal-step enthalpy residual of `0.0201` (above the `0.01` percolation limit) and a higher peak temperature (`1652.08` K) than the $\Delta t = 1$ kyr 1-D limit (`1604.2` K and `31700` m, where the enthalpy residual drops to `0.0012` below `0.005`).
Because the 2-D and 1-D runs share $\Delta t = 10$ kyr, comparing them isolates spatial grid convergence (`1623.64` K at `Nx = 65` and `1637.87` K at `Nx = 129` toward `1652.08` K), while a separate 1-D test checks the $\Delta t = 1$ kyr limit directly.

```@raw html
<!-- VALIDATION_RECORD_START: core_formation_suite -->
```

**Validation record**: `benchmarks/records/core_formation_suite.toml` (Source commit `3a3a6e6e`, config SHA-256 `ad14b67fb7a4`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `percolation_r20_t0.85_phi0.25` | Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=129) | 129 | `6.3001e+03` | `6.6800e+03` | `atol=4.69e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Time after formation to reach half of the final 1-D core radius (Nx=129) | 129 | `6.8000e+05` | `6.7000e+05` | `atol=3.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Mean binned bulk metal volume fraction in the depleted percolation shell [7.5, 9.5] km (Nx=129) | 129 | `6.9886e-02` | `7.4651e-02` | `atol=1.80e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=129) | 129 | `1.3776e+03` | `1.3904e+03` | `atol=1.80e+01, rtol=0.00e+00` | K | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=129) | 129 | `1.6768e-02` | `0.0000e+00` | `<= 2.20e-02` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=129) | 129 | `1.7638e-06` | `0.0000e+00` | `<= 1.50e-05` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `3.0881e+04` | `3.3000e+04` | `atol=3.75e+03, rtol=0.00e+00` | m | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Mean binned residual metal fraction in the molten magma-ocean shell [34, 40] km (Nx=65) | 65 | `1.4911e-03` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Median centre peak temperature of the magma-ocean rain-out case against 1-D (Nx=65) | 65 | `1.6236e+03` | `1.6521e+03` | `atol=3.60e+01, rtol=0.00e+00` | K | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory on rain-out (Nx=65) | 65 | `1.5853e-05` | `0.0000e+00` | `<= 5.00e-05` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Volume-equivalent 3-D core radius of the magma-ocean rain-out case against 1-D (Nx=129) | 129 | `3.1549e+04` | `3.3000e+04` | `atol=1.88e+03, rtol=0.00e+00` | m | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Mean binned residual metal fraction in the molten magma-ocean shell [34, 40] km (Nx=129) | 129 | `9.9843e-05` | `0.0000e+00` | `<= 5.00e-03` | dimensionless | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Median centre peak temperature of the magma-ocean rain-out case against 1-D (Nx=129) | 129 | `1.6379e+03` | `1.6521e+03` | `atol=2.20e+01, rtol=0.00e+00` | K | **PASS** |
| `rainout_r50_t0.35_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory on rain-out (Nx=129) | 129 | `1.4941e-05` | `0.0000e+00` | `<= 5.00e-05` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: core_formation_suite -->
```

!!! details "Test details"
    - Reference: `percolation_reference_solution` and `rainout_reference_solution` in `benchmarks/validation_core_formation.jl`; a test checks that every pinned entry in `SUITE_REFERENCE_VALUES` matches a fresh 1-D solve to `1e-12`.
    - Tolerance: at `Nx = 129` on percolation, core radius inside `468.75` m, $t_{50}$ inside `3.0e4` yr, depleted $X_{fe}$ inside `0.018`, centre peak inside `18.0` K, relative L2 at most `0.022`, metal drift at most `1.5e-5`; on rain-out, core radius inside `2.0` cells (`3750.0` m at `Nx = 65`, `1875.0` m at `Nx = 129`), molten-shell $X_{fe}$ at most `0.010` (`Nx = 65`) and `0.005` (`Nx = 129`), centre peak inside `36.0` K (`Nx = 65`) and `22.0` K (`Nx = 129`), metal drift at most `5.0e-5`.
    - Test id: `core_formation_suite` in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. scripts/run_validation_core_formation.jl <run_dir>`, then `julia --project=. tools/export_validation_core_formation.jl --suite <run_dir>` and `python3 scripts/generate_validation_core_formation_figures.py <run_dir> docs/src/assets`.

---

## Runs with a wrong setting: low permeability, no droplet settling, no metal latent heat

**Why this check exists.**
The pass limits of the cases above are useful only if runs with broken transport or missing latent heat fall outside them.
A 10-fold permeability drop, disabled percolation, disabled droplet settling, or zero metal latent heat must each produce a shift that fails the nominal tolerances.

**What it tests.**
Four coupled 2-D control comparisons run in the test suite:

- lowering `k_metal_ref` by a factor of 10 ($10^{-14}$ m$^2$) in the percolation case at `Nx = 41` over 120 steps (and `Nx = 65` in panel (b));
- turning off percolation (`percolation_active = false, settling_active = true`) in the percolation case at `Nx = 41` over 120 steps so `:metal` stays allocated with zero core growth;
- comparing nominal metal latent heat $L_{metal} = 2.7 \times 10^5$ J/kg against $L_{metal} = 0$ with percolation off over 60 steps at `Nx = 25`;
- turning off droplet settling (`settling_active = false`) in the magma-ocean rain-out case at `Nx = 41` over 80 steps.

**How we know the right answer.**
Lowering $k_{ref}$ by 10 slows Darcy drainage, delaying $t_{50}$ by `8.0e4` to `2.5e5` yr (more than twice the `4.0e4` yr tolerance) and leaving a smaller core at $1.20$ Myr.
Turning off percolation at fixed $X_{fe,0} = 0.20$ keeps $^{26}$Al in the centre and leaves the centre conductivity at `10.4` instead of `27.05` W/(m K), raising the 120-step peak centre temperature by `20.0` to `45.0` K.
Setting $L_{metal} = 0$ during metal melting raises the 60-step centre temperature by `22.0` to `42.0` K ($\Delta T \approx X_{fe}\rho_{m,sol}L_{metal} / (\rho C_p) \approx 89.5$ K over the full melting window of the metal, with solid metal density $\rho_{m,sol} = 5700$ kg/m$^3$; radial conduction reduces the actual rise).
Turning off `settling_active` blocks droplet rain-out above $F_{perc\_end} = 0.50$ and leaves `0.025` to `0.16` extra $X_{fe}$ in the molten shell.

**Why it matters.**
Each wrong-setting run checks one coupled mechanism: Darcy mobility, core-mantle heat-source and conductivity partitioning, metal latent heat $L_{metal}$, and Stokes droplet rain-out.

**How to read the plot.**
Panel (b) of the figure above plots the grey dash-dot curve for the $0.1 \times k_{ref}$ control at `Nx = 65`, lagging behind the nominal trajectories; the temperature-shift and stranded-metal controls have no separate figure because they assert scalar differences on coarse grids.

**Known limit.**
The numerical shift intervals above come from the coupled 2-D control runs bounded by enthalpy scaling rather than an analytical closed-form temperature solution.

!!! details "Test details"
    - Reference: `frozen_metal_latent_control`, `run_percolation_case`, and `run_rainout_case` in `benchmarks/validation_core_formation.jl`.
    - Tolerance: $0.1 \times k_{ref}$ delays $t_{50}$ by `8.0e4` to `2.5e5` yr; disabled percolation raises 120-step $T_c$ by `20.0` to `45.0` K; $L_{metal} = 0$ raises 60-step $T_c$ by `22.0` to `42.0` K; `settling_active = false` strands `0.025` to `0.16` extra $X_{fe}$ in the molten shell.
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
Closing the self-gravitational binding energy budget to within $2\%$ (`0.9966` on percolation at $\Delta t = 10$ kyr, `0.9923` on rain-out at $\Delta t = 10$ kyr, and `0.9994` on rain-out at $\Delta t = 1$ kyr) confirms that subcycled face dissipation matches the potential energy lost by sinking metal.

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
| 10 | `0.105`, `1254.6` | `0.000`, `1051.8` | `0.000`, `957.1` | `0.000`, `744.4` |
| 20 | `0.485`, `1585.6` | `0.340`, `1391.7` | `0.000`, `1231.0` | `0.000`, `848.3` |
| 50 | `0.670`, `1646.1` | `0.530`, `1592.2` | `0.475`, `1386.5` | `0.000`, `872.2` |
| 100 | `0.675`, `1787.9` | `0.655`, `1496.8` | `0.545`, `1305.8` | `0.000`, `872.2` |

Bodies formed at $2.00$ Myr stay below $900$ K and remain undifferentiated chondrites at every radius, while the $20$ km body at $1.15$ Myr ($1231.0$ K) melts only $\phi_m = 0.072$ metal (`max` $X_{fe} = 0.203 < 0.40$) and forms no core.
Small early bodies ($10$ km at $0.35$ Myr) and intermediate bodies ($20$ km at $0.35$ and $0.85$ Myr; $50$ km at $0.85$ and $1.15$ Myr; $100$ km at $1.15$ Myr) form partial cores with $0.105 \le R_c / R_p \le 0.545$ below the $0.630$ percolation limit.
Early $50$ km and $100$ km bodies ($0.35$ Myr) reach $R_c / R_p = 0.670$ and $0.675$ by magma-ocean rain-out, and the $100$ km body at $0.85$ Myr reaches `0.655` because $^{26}$Al expelled into the overlying mantle heats the mantle shell to $1613.6$ K ($> 1600$ K) above the cooler `1496.8` K metal core ([Neumann et al., 2012](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation)).

**Known limit.**
These 32 numbers are fixed-grid regression pins of `solve_core_formation_sphere` at `Nr = 200` and $\Delta t = 10$ kyr, not converged continuum values: in the hottest cell (`100` km at `0.35` Myr), single-step crossing of the melt window gives an enthalpy residual of `0.028` and shifts $T_{c,max}$ from `1787.9` K at `Nr = 200` to `1744.0` K at `Nr = 400`.

!!! details "Test details"
    - Reference: regression values of `regime_table_1d` (`Nr = 200`, `t_end_yr = 1.5e6`).
    - Tolerance: `atol = 0.003` on $R_c / R_p$ (less than one `0.005` shell) and `atol = 0.3` K on $T_{c,max}$.
    - Test id: testset "1-D differentiation regime table across planetesimal radius and formation time" in `test/test_validation_core_formation.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_validation_core_formation.jl")'`.

---

## Metal in a core that is already full

**Why this check exists.**
The tests detect inflow into a full cell and the loss of metal when the solver corrects a small mass imbalance.
Either error changes how much metal reaches the core.
The tests also fail if a run stops because a reaction lifts the metal fraction above the packing limit $\phi_{pack} = 0.65$.

**What it tests.**
The upper cell starts with a metal fraction of $0.67$ or $0.80$.
The cell below it starts below, at or above the packing limit.
At a silicate melt fraction of $0.60$, the metal sinks as droplets.
We measure how much metal the lower cell gains in $10^5$ s.
The percolation test uses solid rock at $1350$ K.
It checks that a cell at $0.80$ can supply metal until the cell below reaches $0.65$.
A third cell at $0.80$ has no markers below it to receive metal.
It must retain its metal as the two cells above it exchange metal.
A separate test imposes a small imbalance on 2 markers with unequal volumes.
The correction must restore the total metal volume without filling a marker above the limit.
The second part follows a sphere of $7$ km radius that starts with a metal fraction of $0.20$:

1. Organic carbon ($1\%$ of the mass of the dry rock, or none) reacts with the iron oxide of the rock at $1000$ K.
2. Metal flows inward at $1350$ K and fills the centre up to $\phi_{pack}$.
3. The rock melts at $1800$ K, and the melt exchanges iron with the metal: $2\,\mathrm{Fe^{3+}} + \mathrm{Fe^0} \rightleftharpoons 3\,\mathrm{Fe^{2+}}$.
4. The metal that is left outside the centre sinks as droplets.

**How we know the right answer.**
A face between 2 cells passes the smaller of 2 fluxes: what the upper cell can give and what the lower cell can take.
Let $X_{fe}$ be the metal volume fraction.
Other droplets slow the descent.
For the droplet flux alone, the solver limits the fraction in each cell to $\phi_{pack}$.
The markers keep any excess metal until it flows out.
The metal volume flux divided by the speed of an isolated droplet is $X_{fe} (1 - X_{fe} / \phi_{pack})^{4.5}$.
This is a hindered settling law of the [Richardson and Zaki (1954)](../reference/bibliography.md#Silicate-Melting-and-Magma-Rheology) type, which the model scales with $\phi_{pack}$.
The flux has its largest value at $X_{fe} = \phi_{pack} / 5.5 \approx 0.118$.
A lower cell below this value takes the largest flux.
A lower cell above it takes the flux of its own metal fraction, and a full cell takes nothing.
In each reaction we count the iron in metal and oxide per kilogram of dry rock on each marker.
For each flow we count the iron in the whole sphere with the volume weights of the markers.
We compare the totals before and after each operation separately.

The largest metal fraction in the sphere is a recorded result, not an independent answer.
With carbon it rises from `0.65` to `0.65108` during exchange and stays there during the second flow.
Without carbon it stays at `0.65`.
Carbon removes ferric iron, so the melt converts some ferrous iron into ferric iron and metal.

**Why it matters.**
A cut at the packing limit would remove iron where it formed and change the composition of the core.

```@raw html
<div class="validation-fig-light">
```
![Metal inflow into a cell against its metal fraction, and the largest metal fraction in a sphere after each step with and without carbon.](../assets/validation_core_packing_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Metal inflow into a cell against its metal fraction, and the largest metal fraction in a sphere after each step with and without carbon.](../assets/validation_core_packing_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the case in which the upper cell starts at $0.67$.
The horizontal axis gives the initial metal fraction of the lower cell.
The vertical axis gives the inflow divided by the inflow into an empty cell.
The solid line is the settling law, the dots are `Erebus.jl`, and the dash-dot line is the packing limit.
The test compares the ratio of inflows at $0.0$ and $0.60$ with the ratio from the settling law.
At $0.65$ and $0.68$, the expected inflow is zero.
The inflow at $0.60$ is too small to see, and the other dots illustrate the curve.
Panel (b) shows the largest metal fraction after each step.
The blue circles must rise above the dash-dot packing limit at exchange and stay there after the second flow.
The open green squares must stay on the limit.

**Known limit.**
The flow does not move the iron oxide of the displaced silicate.
The sphere has uniform silicate density and the same amount of oxidised iron per kilogram of dry rock before each flow.
Under these assumptions the iron balance during flow follows from the metal volume balance.
The separate checks do not establish conservation over a sequence of reactions and flows.
The model uses a fixed aluminium-26 concentration in the silicate.
It does not adjust this concentration when a reaction changes the silicate volume.

!!! details "Test details"
    - Reference: relative Richardson-Zaki flux, and the sum of metallic and oxidised iron before each step.
    - Tolerance: the ratio of the inflows at $0.0$ and $0.60$ has a relative tolerance of `1.0e-3`.
      The absolute tolerance on zero inflow at $0.65$, $0.68$ and $0.80$ is `1.0e-14`.
      The same absolute tolerance applies to the metal balance between cells and to the final fractions of $0.65$ and $0.80$ in the percolation test.
      In the sphere, the absolute tolerances on the largest fraction are `1.0e-5` for `0.65108` and `1.0e-12` for `0.65`.
      The relative tolerance is `1.0e-10` for metal and iron during flow and for the iron of each marker during melt exchange.
      The carbon reaction has a relative tolerance of `1.0e-12` on the iron of each marker.
    - Weighted correction: relative tolerance `1.0e-12` on the total metal volume and absolute tolerance `1.0e-14` on individual fractions.
    - Test id: testsets "Drops sink from rock at 0.67 into the cell below", "Drops sink from rock at 0.8 into the cell below", "Metal formed above the packing limit", "Carbon reduction conserves iron above the packing limit" and all cases that start with "Weighted correction with an overfull marker" in `test/test_redox_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_redox_metal.jl")'`.
    - Figure: `scripts/export_validation_core_packing_data.jl` measures the values, and `scripts/generate_validation_core_packing_figures.py` draws them.

---

## What the model leaves out

These simplifications apply to both `Erebus.jl` and the 1-D reference in the cases above that use this reference:

- Liquid metal density is constant at $5450$ kg/m$^3$ (`metal_density_mode = :constant`), and volatile partitioning (`metal_partition.active = false`) and redox buffering (`redox.active = false`) are off; sulfur-dependent alloy equations of state (`:sanloup2000`, `:morard2014`) are explained in [Iron Core Formation & Metal Segregation](../explanations/core_formation.md), and siderophile volatile partitioning is checked in [Volatile Transport, Partitioning & Escape](volatile_transport.md) and explained in [Redox, Partitioning & Mineralogy](../explanations/redox_partitioning_mineralogy.md).
- Matrix compaction of residual silicate inside the core ($\phi_{pack} = 0.65 \to 1.0$) is not modelled, so inflow stops at $\phi_{pack} = 0.65$.
- The bulk rock does not flow: the solver floor viscosity is set to $\eta_{min} = 10^{21}$ Pa s paired with $\eta_{fluid,sil} = 10^{11}$ Pa s, keeping the soft-turbulence conductivity ceiling above $F_{perc\_end} = 0.50$ unchanged while raising the ratio $\eta_{num} / \eta_{fluid,sil}$ over $0.30 < F < 0.50$ (where $\eta_{num} = \max(\eta, \eta_{min})$ is the numerical matrix viscosity; verified by `check_reference_literals_match_config`).
- Under `porosity.model = "henke2012"`, the outer planetesimal radius $R_p$ stays fixed during pore sintering.

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: core_formation -->
```

**Validation record**: `benchmarks/records/core_formation.toml` (Source commit `3a3a6e6e`, config SHA-256 `8798192423c2`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `percolation_r20_t0.85_phi0.25` | Volume-equivalent 3-D core radius against the 1-D percolation reference (Nx=65) | 65 | `5.9413e+03` | `6.6800e+03` | `atol=9.38e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Time after formation to reach half of the final 1-D core radius (Nx=65) | 65 | `6.9000e+05` | `6.7000e+05` | `atol=4.00e+04, rtol=0.00e+00` | yr | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Mean binned bulk metal volume fraction in the depleted percolation shell [7.5, 9.5] km (Nx=65) | 65 | `6.9782e-02` | `7.4651e-02` | `atol=2.50e-02, rtol=0.00e+00` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median peak temperature of rock markers in the centre bin against the 1-D peak temperature (Nx=65) | 65 | `1.3659e+03` | `1.3904e+03` | `atol=3.20e+01, rtol=0.00e+00` | K | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative L2 error of the binned peak temperature rise where 1-D peak temperature is at least 1100 K (Nx=65) | 65 | `2.9885e-02` | `0.0000e+00` | `<= 4.00e-02` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Median unsintered porous shell depth against the 1-D shell depth (Nx=65) | 65 | `7.5000e+02` | `4.0000e+02` | `atol=7.50e+02, rtol=0.00e+00` | m | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative end-to-start drift of the 3-D planetesimal iron volume inventory (Nx=65) | 65 | `1.7393e-06` | `0.0000e+00` | `<= 1.50e-05` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Scaled energy residual of the last thermal step (Nx=65) | 65 | `1.6120e-14` | `0.0000e+00` | `<= 1.00e-09` | dimensionless | **PASS** |
| `percolation_r20_t0.85_phi0.25` | Relative thermal-step latent-heat enthalpy residual of the 1-D spherical reference | 1D | `7.8361e-04` | `0.0000e+00` | `<= 1.00e-02` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: core_formation -->
```
