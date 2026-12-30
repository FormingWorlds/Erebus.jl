# Porous Shell

## What this page checks

This page checks the porous shell of a planetesimal in the complete time loop of `Erebus.jl`, with the dry porosity model `porosity.model = "henke2012"`.
The porous shell is the outer layer where the rock never sintered, because it did not stay hot enough for long enough.
The [porosity page](../explanations/porosity_sintering.md) explains the laws and how `porous_shell_depth` measures the shell.
Validation here means that we run the code on a case where we know the right answer from another source.
The other source is an independent 1-D model of a sphere with the same laws.
If this part of the code were wrong, the depth of the shell, the peak temperatures below it and the heat loss of the body would be wrong.

The page has 3 parts:

- a short case that CI runs on every pull request, with recorded values;
- 6 longer runs to the end of sintering, run by hand and shown in figures;
- the shell at the inputs of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), from the 1-D model only.

Each case says why the check exists, what it tests, how we know the right answer and why it matters.
The box "Test details" at the end of each case gives the reference, the tolerance, the test ids and the command.

**The test set-up.**

- A planetesimal of radius $R_p = 20$ km is in a square box of 48 km, with air markers outside the planet.
- The grid nodes outside $R_p$ hold the disk temperature of 290 K (`thermodynamics.surface_temperature = :fixed`).
  The nodes inside take their heat capacity, conductivity and heat from the rock markers alone.
  The surface temperature acts at $R_p$, as in the 1-D model.
  The [Boundary Conditions and Model Limits](../explanations/boundary_conditions_and_limits.md#Fixed-Planet-Radius-Cut-Cell-Thermal-Boundary) page explains this option.
- `Nx` is the number of grid nodes on each side of the box.
  The cell size $\Delta x$ is 1500 m at `Nx = 33`, 750 m at `Nx = 65` and 375 m at `Nx = 129`.
- The rock starts at 290 K with the initial porosity $\phi_{init}$ and is cold pressed by its own weight.
- The isotope $^{26}$Al heats the rock, with the ratio $^{26}$Al/$^{27}$Al $= 5.85 \times 10^{-5}$ at the formation of the first solids.
  The body forms at the time $t_{form}$ after them.
- Melting, reactions, pore water and thermal buoyancy are off.
  Heat conduction, radiogenic heat, cold pressing and sintering are the only processes.
- A free node without rock markers within 1.5 cells of $R_p$ becomes a fixed node at 290 K for that step.
  The validation check fails the run after it ends when any step made such a node fixed.
  A free node without rock deeper in the planet stops the run at once with an error.
  No run on this page fails this check.

---

## The shell depth against a 1-D model

**Why this check exists.**
The time loop could give the wrong conductivity, heat capacity or heat to porous rock, or pass the wrong temperature to the sintering step.
The shell would then have the wrong depth, also where each law passes its own unit test.

**What it tests.**
A body with $\phi_{init} = 0.25$ forms at $t_{form} = 2.5$ Myr.
It runs for 80 steps of 50 kyr, 4 Myr in total, at `Nx = 65`.
We compare 3 results with the 1-D model at the same time step:

- the depth of the shell, the median over 16 sectors;
- the profile of the peak temperature $T_{max}$ that each marker reached, binned by radius;
- the energy balance of the last heat solve.

**How we know the right answer.**
The 1-D model in `benchmarks/validation_porous_shell.jl` solves heat conduction in a sphere on 2000 radial cells.
It codes the laws of cold pressing, sintering and porous conductivity again from the raw constants, and it does not call the Erebus porosity code.
Its own tests compare it with a backward-Euler eigenmode series of a sphere without pores, a fine Runge-Kutta integration of the sintering law, and the hydrostatic pressure of a uniform sphere.
In this case its shell is 4590 m deep.

**Why it matters.**
The case runs the complete `simulation_loop`: the heat solve, the geometry term of the sphere and the sintering step of each marker.
The shell depth of a planetesimal run depends on all 3.

```@raw html
<div class="validation-fig-light">
```
![Peak temperature and final porosity against radius in the outer 8 km of a planetesimal of 20 km that formed at 2.5 Myr with initial porosity 0.25, for the 1-D model and for Erebus at Nx = 65 and 129.](../assets/validation_porous_shell_profiles_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Peak temperature and final porosity against radius in the outer 8 km of a planetesimal of 20 km that formed at 2.5 Myr with initial porosity 0.25, for the 1-D model and for Erebus at Nx = 65 and 129.](../assets/validation_porous_shell_profiles_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The plot shows the same body as the test, run to the end of sintering (750 steps of 10 kyr).
Panel (a) shows the peak temperature $T_{max}$, in K, against the radius $r$ in km.
The line is the 1-D model, and the points are the medians of the Erebus markers in bins of half a cell.
The dotted line is 700 K: below it the rock does not sinter.
Panel (b) shows the final porosity $\phi$ against the radius.
The short vertical marks at the top show the inner edge of the shell, $R_p$ minus its depth.
A pass means that the mark of Erebus at `Nx = 65` lies within 1 cell of the mark of the 1-D model.
The mark at `Nx = 129` shows the difference on a finer grid; the next case records it.

**Known limit.**
The shell of Erebus differs from the shell of the 1-D model by less than half a cell in every case on this page.
In the CI case the shell at `Nx = 65` is 4500 m deep, 0.12 cells thinner than the 1-D shell.
In the run to the end of sintering the 1-D shell is 4560 m deep.
There the Erebus shell is 4875 m deep at `Nx = 65`, 0.42 cells (315 m) too deep.
At `Nx = 129` it is 4500 m deep, 0.16 cells (60 m) too thin.
The error in metres falls by more than half when the cell size halves, but it changes sign.
These 2 grids therefore give no clean order of convergence.
Erebus measures the shell in radial bins of half a cell, so its depth moves in steps of 375 m at `Nx = 65` and 187.5 m at `Nx = 129`.

At the edge of the shell the 1-D model has a peak temperature of 700.4 K in the last sintered cell and 699.998 K in the next one.
The depth of the shell is therefore the depth where the peak temperature reached 700 K.
It depends on the heat, the conductivity and the surface, but hardly on the pressure: a pressure 10 times too low moves it by 30 m in the 1-D model.

!!! details "Test details"
    - Reference: `solve_porous_sphere` in `benchmarks/validation_porous_shell.jl`, with the same time step and number of steps.
    - Tolerance:
        - the shell depth at `Nx = 65`: the 1-D depth within 1 cell or 15 %, whichever is larger;
        - the relative L2 error of $T_{max} - 290$ K: at most 0.10 at `Nx = 65`;
        - the energy residual of the last heat solve: at most $10^{-9}$ of the stored and released heat.
    - Test id: `shell_depth_nx65`, `tmax_rel_l2_nx65`, `energy_lse_residual_nx65`.
    - Related unit check: single-step 8-marker-state replay against the `i2elvis` porosity block to relative tolerance `1e-6` (`tools/replay_i2elvis_porosity.jl`, testset `Replay of the i2elvis porosity block` in `test/test_porosity_henke.jl`).
    - Command: `julia --project=. tools/check_validation.jl --check`.

---

## Shell depths of 6 runs to the end of sintering

**Why this check exists.**
The short case stops 4 Myr after formation, and it uses one formation time and one porosity.
A fault that grows late in the run, or that depends on the porosity or on the heating, could pass it.
These runs catch such a fault only when they run again: CI checks their stored values, not new runs.

**What it tests.**
We run 6 bodies of 20 km to the time when the 1-D model stops sintering, with steps of 10 kyr.
5 runs use `Nx = 129`, and the main case also runs at `Nx = 65`.
The cases cover 3 formation times and 3 initial porosities.
They have a shell of at least 4 cells at `Nx = 129` in the 1-D model.
One run gives the air markers the conductivity that a configuration file gives, 3000 W/(m K).

**How we know the right answer.**
Each run has its own 1-D model run with the same steps.

**Why it matters.**
These runs show that the agreement holds over the range of a study, not only at one point.

```@raw html
<div class="validation-fig-light">
```
![Shell depth of Erebus against the shell depth of the 1-D model for 6 runs to the end of sintering, with the 1:1 line and the tolerance of 1 cell or 15 %.](../assets/validation_porous_shell_depths_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Shell depth of Erebus against the shell depth of the 1-D model for 6 runs to the end of sintering, with the 1:1 line and the tolerance of 1 cell or 15 %.](../assets/validation_porous_shell_depths_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The plot shows the shell depth of Erebus, in km, against the depth of the 1-D model.
Each point is one run.
The solid line is equal depth, and the dashed and dotted lines show the tolerance at `Nx = 65` and `Nx = 129`.
The open square is the run with the air conductivity of 3000 W/(m K).
A pass means that a point lies between the lines of its grid.

```@raw html
<!-- VALIDATION_RECORD_START: porous_shell_suite -->
```

**Validation record**: `benchmarks/records/porous_shell_suite.toml` (Source commit `3a3a6e6e`, config SHA-256 `cb55c197986a`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `s65_25_025` | Median shell depth against the 1-D shell depth, t_form 2.5 Myr, phi_init 0.25, matched air, 750 steps of 10 kyr | 65 | `4.8750e+03` | `4.5600e+03` | `atol=7.50e+02, rtol=0.00e+00` | m | **PASS** |
| `s65_25_025` | Relative L2 error of the binned peak temperature rise, t_form 2.5 Myr, phi_init 0.25, matched air, 750 steps of 10 kyr | 65 | `1.1500e-02` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |
| `s129_25_025` | Median shell depth against the 1-D shell depth, t_form 2.5 Myr, phi_init 0.25, matched air, 750 steps of 10 kyr | 129 | `4.5000e+03` | `4.5600e+03` | `atol=6.84e+02, rtol=0.00e+00` | m | **PASS** |
| `s129_25_025` | Relative L2 error of the binned peak temperature rise, t_form 2.5 Myr, phi_init 0.25, matched air, 750 steps of 10 kyr | 129 | `2.6000e-03` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |
| `s129_225_025` | Median shell depth against the 1-D shell depth, t_form 2.25 Myr, phi_init 0.25, matched air, 700 steps of 10 kyr | 129 | `2.2500e+03` | `2.3400e+03` | `atol=3.75e+02, rtol=0.00e+00` | m | **PASS** |
| `s129_225_025` | Relative L2 error of the binned peak temperature rise, t_form 2.25 Myr, phi_init 0.25, matched air, 700 steps of 10 kyr | 129 | `3.1000e-03` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |
| `s129_175_010` | Median shell depth against the 1-D shell depth, t_form 1.75 Myr, phi_init 0.1, matched air, 490 steps of 10 kyr | 129 | `2.2500e+03` | `2.1700e+03` | `atol=3.75e+02, rtol=0.00e+00` | m | **PASS** |
| `s129_175_010` | Relative L2 error of the binned peak temperature rise, t_form 1.75 Myr, phi_init 0.1, matched air, 490 steps of 10 kyr | 129 | `1.5000e-03` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |
| `s129_25_050` | Median shell depth against the 1-D shell depth, t_form 2.5 Myr, phi_init 0.5, matched air, 1580 steps of 10 kyr | 129 | `2.4375e+03` | `2.4400e+03` | `atol=3.75e+02, rtol=0.00e+00` | m | **PASS** |
| `s129_25_050` | Relative L2 error of the binned peak temperature rise, t_form 2.5 Myr, phi_init 0.5, matched air, 1580 steps of 10 kyr | 129 | `4.0000e-03` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |
| `s129_25_025_k` | Median shell depth against the 1-D shell depth, t_form 2.5 Myr, phi_init 0.25, air k = 3000 W/(m K), 750 steps of 10 kyr | 129 | `4.5000e+03` | `4.5600e+03` | `atol=6.84e+02, rtol=0.00e+00` | m | **PASS** |
| `s129_25_025_k` | Relative L2 error of the binned peak temperature rise, t_form 2.5 Myr, phi_init 0.25, air k = 3000 W/(m K), 750 steps of 10 kyr | 129 | `2.6000e-03` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: porous_shell_suite -->
```

**Known limit.**
With the fixed surface, the conductivity and heat capacity of the air markers do not enter the heat solve.
The run with the air conductivity of 3000 W/(m K) therefore gives the same shell depth of 4500 m and the same profiles as the run with the matched air.
This page does not measure the shell with `thermodynamics.surface_temperature = :sticky_air`, the default of a configuration file.
In that mode the air markers set the temperature of the nodes around the planet, so the shell depends on their heat capacity and conductivity.

!!! details "Test details"
    - Reference: `solve_porous_sphere`, through `run_porous_shell_case` in `benchmarks/validation_porous_shell.jl`.
    - Tolerance: the shell depth within 1 cell or 15 % of the 1-D depth, as in the short case; the relative L2 error of $T_{max} - 290$ K at most 0.10.
    - Test id: `shell_depth_<run>` and `tmax_rel_l2_<run>` in `benchmarks/records/porous_shell_suite.toml`, one pair per run.
    - CI does not run these cases.
      `tools/check_validation.jl --check` checks the record without a run: the case list, the 1-D references, the tolerances and that each value passes.
    - Command: `julia --project=. scripts/run_validation_porous_shell_suite.jl <out_dir>` (8 to 71 min per case at `Nx = 129` on one core), then `tools/export_validation_porous_shell_suite.jl <out_dir>` for the record, and `julia --project=. scripts/export_validation_porous_shell_data.jl <data_dir> <out_dir> <table_dir>` and `python3 scripts/generate_validation_porous_shell_figures.py <data_dir>` for the figures.

---

## The shell at published planetesimal inputs

**Why this check exists.**
[Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) computed the porous shells of planetesimals with the laws of [Henke et al. (2012)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), in their Fig. 10.
A user can compare an Erebus run with that figure.
This part has no test.
It shows how deep the shell is at those inputs, and why `Erebus.jl` does not compare with Fig. 10 in a test.

**What it tests.**
The 1-D model runs a body of 20 km in 21 cases.
For the initial porosities 0.25, 0.5 and 0.75 it uses 6 formation times from 1.4 to 2.75 Myr.
For 0.1 it uses 3 formation times from 1.5 to 2.0 Myr.
It uses the heating of `Erebus.jl`.

**How we know the right answer.**
This part has no reference of its own: it shows the 1-D model, which the other parts check against Erebus.

**Why it matters.**
At $t_{form}$ = 1.4 and 1.75 Myr, 2 of the formation times of Fig. 10, the shell is 20 to 600 m deep for $\phi_{init}$ = 0.25 to 0.75.
That is 0.001 to 0.03 of $R_p$, and less than 4 cells at `Nx = 129`.
An Erebus run at these inputs therefore needs a much finer grid to resolve the shell.
The shell is thinner at a higher initial porosity: at 1.4 Myr it is 320 m for $\phi_{init} = 0.25$ and 20 m for $\phi_{init} = 0.75$.
A likely reason is the low conductivity of porous rock: a thin layer can hold the drop from 700 K to the surface temperature.
[Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) found that the initial porosity did not change the final shell depth much.
Their paper does not give the formula of their shell measure, so the 2 results can measure different things.

```@raw html
<div class="validation-fig-light">
```
![Shell depth over radius of the 1-D model against formation time for initial porosities 0.1, 0.25, 0.5 and 0.75, with the depth of 4 cells at Nx = 129.](../assets/validation_porous_shell_table_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Shell depth over radius of the 1-D model against formation time for initial porosities 0.1, 0.25, 0.5 and 0.75, with the depth of 4 cells at Nx = 129.](../assets/validation_porous_shell_table_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The plot shows the shell depth divided by the radius, on a log scale, against the formation time in Myr.
Each line is one initial porosity.
The dashed line is the depth of 4 cells at `Nx = 129`: a test needs a shell above it.
Open symbols mark runs that reached the limit of 20 Myr while part of the body was still above 700 K; their depth is the value at 20 Myr.

**Known limit.**

- [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) report the shell as a mean over the initial porosities, from 2-D runs.
  The 1-D model is a sphere.
  No test compares with their Fig. 10.
- The 1-D model has no melting.
  At $t_{form}$ = 1.4 and 1.5 Myr and $\phi_{init}$ = 0.25 to 0.75, its peak temperature reaches 1400 to 1590 K.
  The interior of these runs is therefore not a prediction for a real body.
- Without metal markers, `Erebus.jl` heats the rock as chondritic rock with its metal fraction.
  This gives about 8 % more heat than pure silicate rock.
  The 1-D model uses the same heating, so the comparison with Erebus does not depend on it.

!!! details "Test details"
    - Reference: none; this part shows the 1-D model only.
    - Command: `julia --project=. scripts/run_validation_porous_shell_table.jl <out.csv> 1.4:0.25 1.5:0.25 ...` ($t_{form}$ in Myr and $\phi_{init}$ per case; 3 to 110 min per case).

---

## Unit checks of the dry porosity laws

**Why this check exists.**
Full-loop spherical cases compare the integrated porous shell depth and peak temperatures, which could mask small constitutive, boundary-guard, or Stokes-decoupling defects.
The unit suite `test/test_porosity_henke.jl` tests every dry-porosity law, configuration guard, dry Stokes-Darcy matrix row, iron-core mixture rule, and checkpoint-restart path independently.

**What it tests.**
Constitutive evaluations of cold pressing, grain-contact stress, backward-Euler substepping, 3-branch porous conductivity, single-step cross-code replay against `i2elvis`, dry Stokes-Darcy water-parameter invariance, metallic-iron grain mixing, and bitwise checkpoint restarts.

**How we know the right answer.**
High-precision `BigFloat` bisection, Runge-Kutta and onset quadrature references, compiled `i2elvis` porosity replay (`tools/replay_i2elvis_porosity.jl`), analytical hydrostatic profiles, and exact matrix-row and restart invariants.

**Why it matters.**
These unit tests ensure each dry-porosity component and its coupling to melting, core segregation, and restarts remain exact across every code path.

**How to read the plot.**
No separate figure is drawn because this section catalogs discrete unit, domain-error, and bitwise-invariance assertions.

!!! details "Test details"
    - Reference: `BigFloat` grain-root bisection, Runge-Kutta integration, onset quadrature, compiled `i2elvis` single-step replay (`tools/replay_i2elvis_porosity.jl`), and dry Stokes-Darcy matrix and restart invariants.
    - Tolerance: the grain radius and solid volume checks use a relative tolerance of `1e-12`.
      After 10 steps, the absolute error in the sintering loss $\phi_0 - \phi_d$ must be below `1e-12` on every rock marker.
      The water parameters (`kphim0`, `betafluid`) and forced restart checks use `1e-10`.
      The 8 marker states from `i2elvis` and the 3-step comparison of `pfm0` with total pressure use `1e-6`.
      Shear and adiabatic heating must each stay below `1e-6 W/m^3`.
      The central Stokes pressure at step 1 has a relative tolerance of 5 %.
      The checkpoint restart test requires bitwise agreement.
      For a porosity drop of $10^{-5}$, the relative deviation of the onset law from quadrature must be below `1.0e-4`.
      For a drop of $10^{-3}$, it must be below `1.0e-2`.
    - Test id: testsets `Porosity laws of Henke et al. (2012)` (cold pressing at `0`, `0.13`, `1.3 bar`; $\phi_0$ memory and `0.85` cap; contact-stress prefactor and sign guards; 3-branch conductivity and `1e-3` floor; overflow throwing within `5 s`; `dphi_max < 1e-12` rejection), `Replay of the i2elvis porosity block`, `Configuration section [porosity]` (`phimin`, `kphim0`, hydrofracture, and direct-solver guards; `Float64` `dt` and `psurface` domain checks), `Dry porosity marker group and step` (2-D Poisson and 3-D enclosed-mass setup profiles; 4-variable, 6-variable, and spherical dry Stokes-Darcy rows with $P_f = P_t$, zero Darcy face flux, zero Anderson $P_f$ weight, `psurface`-anchored yield stress, 200 km 4-step `factor 3` step bound, 37 % 3-D and 46 % 2-D fixed-radius sintering mass rise,telemetry crust-marker porosity, and checkpoint-restart model immutability), and `Dry porosity coupling with metallic iron core formation and 60Fe decay` (grain-mixture density, heat capacity, Fe-Ni-S latent heat, porous and soft-turbulence conductivity, $^{60}\mathrm{Fe}$ heating, setup profile, radiative surface faces, and 6-step spherical sintering-percolation restart).
    - Command: `julia --project -t 2 -e 'using Test; include("test/test_porosity_henke.jl")'` (with 2 threads to exercise threaded marker-to-grid mapping).

---

## All recorded values

```@raw html
<!-- VALIDATION_RECORD_START: porous_shell -->
```

**Validation record**: `benchmarks/records/porous_shell.toml` (Source commit `3a3a6e6e`, config SHA-256 `c2dcb41226f4`)

| Case | Metric | Grid `Nx` | Measured | Reference | Tolerance | Units | Status |
| :--- | :--- | :---: | :---: | :---: | :---: | :---: | :---: |
| `porous_shell_t2.5_phi0.25` | Median shell depth of the rock markers against the 1-D shell depth (Nx=65) | 65 | `4.5000e+03` | `4.5900e+03` | `atol=7.50e+02, rtol=0.00e+00` | m | **PASS** |
| `porous_shell_t2.5_phi0.25` | Relative L2 error of the binned peak temperature rise against the 1-D reference (Nx=65) | 65 | `6.8149e-03` | `0.0000e+00` | `<= 1.00e-01` | dimensionless | **PASS** |
| `porous_shell_t2.5_phi0.25` | Scaled energy residual of the last thermal step (Nx=65) | 65 | `1.3716e-14` | `0.0000e+00` | `<= 1.00e-09` | dimensionless | **PASS** |

```@raw html
<!-- VALIDATION_RECORD_END: porous_shell -->
```
