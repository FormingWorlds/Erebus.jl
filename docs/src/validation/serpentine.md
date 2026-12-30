# Breakdown of serpentine

## What this page checks

Serpentine holds water in its crystal structure.
Its breakdown temperature depends on the weight of the rock above it.
We compare the breakdown temperature with a calculation from mineral data and the pressure with the weight of the rock inside a sphere.
Two sealed samples test whether the heat released by the reaction accounts for the temperature rise.
A closed body of 10 km radius tests pressure, heat and water together over 2.5 million years.
An error in either calculation can change when a body releases water.
Validation here means that Erebus reproduces a separate calculation within a limit that we set before the comparison.
Separate laboratory comparisons check the mineral calculation.
Three other configurations test whether the same inputs reproduce the same saved states.

## Breakdown temperature between table entries

**Why this check exists.**
The temperature can agree at every tabulated pressure but differ between entries.
Even a small error in temperature can hide a larger error in how fast the temperature changes with pressure.

**What it tests.**
Erebus interpolates the temperature in the logarithm of pressure.
The test samples 40 pressures between entries and checks the slope in all 34 intervals.
It also checks that the two end temperatures stay constant outside the table.

**How we know the right answer.**
For each sample, the reference calculation finds the temperature at which the reaction has zero change in Gibbs energy.
It uses the same [mineral data and water properties](../explanations/hydration_and_hydrothermal.md#Breakdown-of-lizardite-at-rock-pressure) as the table.
The slope follows from the volume and enthalpy changes of the reaction.

**Why it matters.**
As a body grows, the weight of the rock above a parcel increases.
The slope sets how much the breakdown temperature of that parcel changes.

```@raw html
<div class="validation-fig-light">
```
![Breakdown temperature and slope against pressure, with errors relative to the mineral calculation.](../assets/validation_serpentine_mineral_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Breakdown temperature and slope against pressure, with errors relative to the mineral calculation.](../assets/validation_serpentine_mineral_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
All panels show pressure in megapascals (MPa) on a logarithmic horizontal axis.
Panels (a) and (c) show the breakdown temperature and its slope against the natural logarithm of pressure, both in kelvin (K).
The lines join the samples from Erebus and the open circles mark the reference values.
Panels (b) and (d) show the temperature error in K and the relative slope error in percent.
All points must lie between the dashed limits.

**Known limit.**
The comparison measures interpolation error.
A bias in the mineral data can affect both the reference and the table.

!!! details "Test details"
    - Reference. The mineral calculation uses data set ds62 of [Holland and Powell (2011)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) and IAPWS-95 for water ([IAPWS, 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
    - Tolerance. The absolute temperature error must stay within 0.6 K and the relative slope error below 0.01.
      The temperatures at 10 Pa and 200 MPa (`2e8` Pa) must equal the corresponding end values.
    - Test ids in `test/test_serpentine.jl`. `Gibbs roots and the two ends of the pressure table` and `Clapeyron slope at every midpoint in log pressure`.
    - Command. Run `julia --check-bounds=yes --project=. -e 'include("test/test_serpentine.jl")'` from the repository root.

    The Clapeyron relation gives the slope at the geometric mean of each pair of adjacent pressures.
    Here $P$ is pressure in pascals (Pa) and $T$ is temperature in K.
    The term $\Delta V$ is the molar volume change (m³/mol) and $\Delta H$ is the molar enthalpy change (J/mol).

    $$P \frac{\mathrm{d}T}{\mathrm{d}P} = \frac{P T \Delta V}{\Delta H}$$

    The enthalpy here comes from the equilibrium calculation.
    The fixed heats in the configuration enter the thermal evolution of the body.

    The script of the [laboratory comparison](#Breakdown-of-talc-with-forsterite) calculates the 35 table entries and the 40 samples again from the mineral data.
    It stops if a stored temperature differs by more than 0.001 K.

    These commands reproduce this figure and the one for the sealed samples.

    ```bash
    julia --project=. scripts/export_validation_serpentine.jl output_files/serpentine
    python3 scripts/generate_validation_serpentine_figures.py output_files/serpentine
    ```

## Breakdown of talc with forsterite

**Why this check exists.**
A wrong conversion from megapascals to pascals can move the calculated breakdown temperature outside a measured range.

**What it tests.**
Talc reacts with forsterite to form enstatite and water.
We calculate the equilibrium temperature at 5 pressures between 50 and 400 MPa.
This check tests the mineral data and the calculation outside Erebus.

**How we know the right answer.**
At a given pressure, experiments can drive the reaction in opposite directions at different temperatures.
Those temperatures give a lower and an upper bound on the equilibrium temperature.
We call the interval between them a bracket.

**Why it matters.**
The [lizardite calculation](../explanations/hydration_and_hydrothermal.md#Breakdown-of-lizardite-at-rock-pressure) uses the same data for talc, forsterite and water.

```@raw html
<div class="validation-fig-light">
```
![Equilibrium temperatures compared with talc brackets and experiments on chrysotile.](../assets/validation_serpentine_experiments_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Equilibrium temperatures compared with talc brackets and experiments on chrysotile.](../assets/validation_serpentine_experiments_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Both panels show temperature in degrees Celsius (°C) against pressure in megapascals (MPa).
In panel (a), the vertical bars show the experimental brackets.
The curve must cross each bar or pass within 5 K of its nearest end.
The largest gap is 2.43 K below the bracket at 100 MPa.

**Known limit.**
The experiments contributed to the mineral data ([Holland and Powell, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), reaction 89).
They cannot give an independent test of those data.
These experiments do not measure lizardite breakdown.
Both panels use the full calculation at each pressure.
The table in Erebus holds the temperature constant above 100 MPa.

!!! details "Test details"
    - Reference. [Chernosky et al. (1985)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), Table 1, page 225.
    - Tolerance. At most 5 K outside each bracket.
    - Test id. `check_bracket` in `scripts/generate_validation_serpentine_experiments_figures.py`.
    - Command. Run `python3 scripts/generate_validation_serpentine_experiments_figures.py output_files/experiments` with CoolProp, SciPy, NumPy and Matplotlib.

    The calculation uses the heat capacities and constant solid volumes from data set ds62.
    Each mole of enstatite in the data represents two units of MgSiO₃.
    Two moles each of talc and forsterite yield 5 moles of this phase and 2 moles of water.
    The script integrates the heat capacities from 298.15 K and calculates the water fugacity with CoolProp.
    At equilibrium the change in Gibbs energy is zero.
    The file `experiment_check.csv` gives the temperatures and errors for both panels.

## Growth and breakdown of chrysotile

**Why this check exists.**
A calculation can predict growth where an experiment shows breakdown, even if it matches all the high-pressure runs.

**What it tests.**
Chrysotile has the same chemical composition as pure magnesium lizardite but a different crystal structure.
We compare the calculated equilibrium for chrysotile with all 21 experiments in [Chernosky (1982)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport).

**How we know the right answer.**
Chrysotile grows below its equilibrium temperature and breaks down above it.
A growth experiment therefore sets a lower bound on the equilibrium temperature.
A breakdown experiment sets an upper bound.
Both experiments at 50 MPa show breakdown, so they give no lower bound.

**Why it matters.**
The largest discrepancy occurs at the lowest pressure in these experiments.
Even that pressure exceeds the 0.1 to 20 MPa range of interest for small bodies.

**How to read the plot.**
See panel (b) of the [laboratory comparison](#Breakdown-of-talc-with-forsterite).
Circles mark growth and triangles mark breakdown.
The bars show the temperature uncertainties.
Runs `289t` and `212t` coincide at 200 MPa and 431 °C.
For growth, the curve must reach or exceed the lower end of the bar.
For breakdown, it must stay at or below the upper end.
The test allows an extra distance at low pressure.
From 400 MPa upwards, every run satisfies this test without extra tolerance.
At 50 and 200 MPa the curve exceeds the upper bounds by 17.64 K for `55m` and 11.43 K for `287t`, respectively.

**Known limit.**
The mineral data use these experiments ([Holland and Powell, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), reaction 96).
The tolerances reflect the observed discrepancies.
This comparison cannot independently test the mineral data or the lizardite law in Erebus.

!!! details "Test details"
    - Reference. [Chernosky (1982)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), Table 1, page 20.
    - Tolerance. Beyond the experimental uncertainty, allow 20 K at 50 MPa and 15 K at 100 and 200 MPa.
      Allow no additional error from 400 to 690 MPa.
    - Test id. `check_run` in `scripts/generate_validation_serpentine_experiments_figures.py`.
    - Command. Run `python3 scripts/generate_validation_serpentine_experiments_figures.py output_files/experiments`.

    The calculation substitutes chrysotile for lizardite in the reaction that produces forsterite, talc and water.
    Runs `287t` and `215t` report a decrease in chrysotile.
    We count both as breakdown even though the identification of talc is uncertain.

## Heat and water in a sealed sample

**Why this check exists.**
The rock releases heat as it binds water.
If the reaction uses the heat for steam when the pores hold liquid water, the temperature rise is too large.

**What it tests.**
Two samples of dry silicate start at 280 K and 480 K at a rock pressure of 1 MPa.
Liquid water fills the pores, which occupy 20% of the initial volume.
Each sample retains all its heat and water.
The test tries temperatures until the heat of the reaction in Erebus equals the heat that the sample stores.
This gives the final temperature and the fraction of silicate that holds water, called the wet fraction.

**How we know the right answer.**
The heat that the sample gains must equal the heat that hydration releases.
In the cooler sample, the water supply limits the reaction.
In the warmer sample, the temperature approaches the breakdown temperature and the reaction reaches equilibrium with liquid water left over.

**Why it matters.**
The heat from hydration can bring a warm rock into the temperature range where it releases water again.

```@raw html
<div class="validation-fig-light">
```
![Temperature and wet fraction in two sealed samples, and wet fraction on heating and cooling at two rock pressures.](../assets/validation_serpentine_reaction_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Temperature and wet fraction in two sealed samples, and wet fraction on heating and cooling at two rock pressures.](../assets/validation_serpentine_reaction_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panels (a) and (b) show final temperature in K and wet fraction against initial temperature in K.
The dots from Erebus must lie inside the rings from the heat balance.
Panel (c) shows the separate temperature cycles in the next check.

**Known limit.**
The test prescribes the heat capacity and keeps the water liquid.
It checks the reaction only and does not use the heat equation of Erebus.
It does not check heat transport or the formation of steam.

!!! details "Test details"
    - Reference. For each mole of dry silicate, the sample stores 150 joules per kelvin and hydration releases 40000 joules per mole of water.
    - Tolerance. The absolute limits are 0.01 K in temperature and `1e-12` in wet fraction.
      The relative tolerance on energy is `1e-6`.
    - Test id in `test/test_serpentine.jl`. `Calorimeter at 1 MPa`.
    - Command. Run `julia --check-bounds=yes --project=. -e 'include("test/test_serpentine.jl")'`.

    For one mole of dry silicate, let $X$ be the wet fraction and $T_0$ the initial temperature in K.
    The reaction binds $X$ moles of water.
    The energy balance gives the final temperature $T$ in K.

    $$150 (T-T_0) = 40000 X$$

    The water balance leaves a minimum pore fraction of `1e-4`.
    At each trial temperature take the smaller of the wet fraction at equilibrium and the fraction that the available water permits.

## Water release on heating and uptake on cooling

**Why this check exists.**
If the two directions of the reaction use different equilibrium temperatures, the wet fraction can cross one half at different temperatures.

**What it tests.**
Two parcels start with a pore fraction of 0.4.
Each warms from 540 K to 640 K and cools to 540 K in steps of 1 K per 1000 years.
The rock pressures are 1 and 2.8 MPa.
The pore pressure stays at $-1$ MPa in both parcels.

**How we know the right answer.**
With enough water, half the silicate holds water at the equilibrium temperature.
The mineral table gives 570.6 K at 1 MPa and 606.6 K at 2.8 MPa.

**Why it matters.**
A parcel can release water as it heats and bind some of that water again as it cools.
The final wet fraction alone can hide that release.

**How to read the plot.**
Panel (c) of the sealed sample figure shows wet fraction against temperature in K.
The lines show heating and the open circles show every fourth step on cooling.
Each curve must cross the dotted line once in each direction near the temperature for its pressure.

**Known limit.**
Both directions use rate law 3.
Slower reactions can lag behind equilibrium.

!!! details "Test details"
    - Reference. The equilibrium ratio of dry to wet silicate equals one at the tabulated breakdown temperature.
    - Tolerance. The first step across one half must be within 1 K of the reference in each direction.
    - Test id in `test/test_serpentine.jl`. `Half hydration on heating and cooling`.
    - Command. Run `julia --check-bounds=yes --project=. -e 'include("test/test_serpentine.jl")'`.

## Pressure at the centre and half radius

**Why this check exists.**
If the pressure integral is 0.2% too large, the largest error can still fall on a finer grid.
A separate check of the pressure scale detects this error.

**What it tests.**
Two spheres have a radius of 50 km.
One has a uniform density of 3000 kg/m³.
The other has a core of radius 25 km and density 7000 kg/m³ inside a mantle of density 3000 kg/m³.
The markers are points that carry the density of the material.
The test places the centre of each sphere at 4 positions in a square between markers.
It checks the pressure above the surface value at the centre of the sphere and halfway to its surface.

**How we know the right answer.**
At each radius the mass inside that radius sets the gravitational acceleration.
The weight per unit area of the layers above that radius gives the pressure above the surface value.
For a sphere of uniform density, gravity increases in proportion to radius.
The weight per unit area above half radius is then three quarters of its value at the centre.

**Why it matters.**
Erebus uses this pressure to find the [breakdown temperature of lizardite](../explanations/hydration_and_hydrothermal.md#Breakdown-of-lizardite-at-rock-pressure), a form of serpentine.
A dense core increases gravity throughout the mantle and raises the breakdown temperature there.

```@raw html
<div class="validation-fig-light">
```
![Pressure against radius, errors at four positions between markers and errors for random positions on five grids.](../assets/validation_serpentine_pressure_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Pressure against radius, errors at four positions between markers and errors for random positions on five grids.](../assets/validation_serpentine_pressure_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows pressure above the surface value in megapascals (MPa) against radius in kilometres.
The circles and squares for 129 nodes per side lie on the exact curves.
Panel (b) shows the absolute central error in percent for the dense core.
The tallest bar must fall from 65 to 129 nodes, even if some shorter bars rise.
Panel (c) shows the root mean square error in percent against the number of nodes per side.
Only the fixed positions enter the test.

**Known limit.**
The central error fails to decrease when the sphere with a dense core stays centred between markers.
Refinement changes which markers fall inside each layer.
The error grows at 3 positions.
Only the corner improves, and it sets the maximum on both grids.

!!! details "Test details"
    - Reference. Integrate the weight of the mantle and the core separately with spherical gravity.
    - Tolerance. At 129 nodes every absolute relative error must be below 0.01 for the uniform sphere and 0.02 for the layered sphere.
      At each radius the largest absolute relative error over the 4 positions must decrease from 65 to 129 nodes.
      With a single surface marker, the interior has uniform density and the relative tolerance is `1e-12` at both radii.
    - Test ids in `test/test_serpentine.jl`. `Hydrostatic pressure of a sphere with core density` and `Empty shells, surface pressure and rock outside the nominal radius`.
    - Command. Run `julia --check-bounds=yes --project=. -e 'include("test/test_serpentine.jl")'` from the repository root.

    To reproduce the plot and the table of errors, run these commands from the same directory.
    The first command passes the same 40 pairs of random shifts to Julia for each sphere.
    The finest grid uses the first 16 pairs.

    ```bash
    python3 scripts/generate_validation_serpentine_pressure_figures.py --shifts | julia --project=. scripts/export_validation_serpentine_pressure.jl output_files/pressure
    python3 scripts/generate_validation_serpentine_pressure_figures.py output_files/pressure
    ```

## Water that a closed body loses and binds again

**Why this check exists.**
If the reaction reads a wrong rock pressure, the rock that loses its water stays too hot or too cold.
If water or heat is lost on the way, the rock binds too little water again as it cools.

**What it tests.**
A sphere of 10 km radius forms 0.5 million years (Myr) after the first solids of the solar system.
Ice fills 20% of its volume.
The decay of radioactive aluminium and iron heats the body, the ice melts and the rock binds the water.
Later the centre passes the breakdown temperature and the rock releases water.
The rock binds this water again as the body cools.
Water cannot leave the body.
We run Erebus with the default law and with the mineral data and compare the change between the two runs.

**How we know the right answer.**
We compare Erebus with two calculations of heat flow in 240 spherical shells.
Only the calculation with fixed shell volumes sets the limits for the comparison.
The second calculation lets each shell contract as the rock binds water.
It tests how contraction affects the temperature as the body cools.

Both calculations use the same reaction and material data as Erebus, so they cannot test those inputs.
The heat capacity of liquid water rises from 4181 J/(kg K) at 300 K to 5233 J/(kg K) at 550 K.
Above 550 K the model holds it at that value.

**Why it matters.**
The release time and the share of water that stays in the rock set how much water a small body can lose.

```@raw html
<div class="validation-fig-light">
```
![Highest temperature and wet fraction of a closed sphere against time for two laws, and the change between the laws relative to its limit.](../assets/validation_serpentine_closed_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Highest temperature and wet fraction of a closed sphere against time for two laws, and the change between the laws relative to its limit.](../assets/validation_serpentine_closed_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the highest temperature of the rock in K against time in Myr.
Panel (b) shows the wet fraction of the whole body against time.
The lines show the reference with fixed shell volumes and the marks show Erebus.
Panel (c) shows the change from the default law to the mineral data in Erebus, minus the same change in one dimension.
Each value is divided by its limit, so all marks must lie between the dashed lines.

The table gives the change from the default law to the mineral data.
The limit applies to the difference between Erebus and the reference in each row.
The release time is the first step at which the wet fraction falls more than 0.01 below its maximum up to peak temperature.

| Quantity | Fixed shells (reference) | Contracting shells | Erebus, 65 nodes | Limit |
|:--|--:|--:|--:|--:|
| Release time (Myr) | -0.204 | -0.194 | -0.197 | 0.05 |
| Lowest wet fraction | -0.131 | -0.132 | -0.125 | 0.03 |
| Wet fraction at 3 Myr | -0.010 | -0.010 | -0.005 | 0.03 |
| Peak temperature (K) | -4.3 | -5.7 | -6.5 | 5 |
| Highest temperature at 0.65 Myr (K) | -66.8 | -67.0 | -65.7 | 10 |

The lowest wet fraction is the main test.
At 0.65 Myr the hottest rock on the grid with 65 nodes reaches 582 K with the default law.
With the mineral data it has 516 K, because the release of water takes up heat.
The one-dimensional model gives 515 K, and the Erebus value must stay within 5 K of it.
This temperature is the part of the check that sees a wrong rock pressure.
A rock pressure that is 20% too high would raise the breakdown temperature at the centre by 5 K.

**Known limit.**
The table compares changes, so an error that is the same with both laws does not show.
The release time changes by less than its limit even without any rock pressure.
The peak alone cannot distinguish the laws.
The reference gives a change of -4.3 K, smaller in magnitude than the limit of 5 K.
In a separate calculation with 60 fixed shells, a constant liquid heat capacity of 4190 J/(kg K) gives about -2 K.
The wet fraction at 3 Myr only shows that the rock binds the water again.
Its change depends on the width of the shells.
If the released water could leave, the mineral data would lower the peak temperature by 27 K and the wet fraction at 3 Myr by 0.14.
These two numbers come from the one-dimensional model alone (parts `drained:default` and `drained:mineral`), because Erebus keeps the water in this check.

With 65 nodes, the hottest rock in Erebus is about 3 K warmer than the reference at 2.5 Myr.
At 3 Myr the difference is about 2 K for both laws.
A parcel of this body loses 1.4% of its initial volume if its rock binds all its pore water.
At 3 Myr the rock in the contracting model ends about 38 m inside the initial surface.
The [fixed boundary](../explanations/boundary_conditions_and_limits.md#Fixed-Planet-Radius-Cut-Cell-Thermal-Boundary) stays at 10 km, where the temperature is 170 K.
The gap conducts heat with the conductivity of the outermost shell.
In a comparison with 120 shells, this gap raises the highest temperature at 3 Myr by about 1 K.
The comparison puts the disk temperature at the edge of the rock in one run and at 10 km in the other.
The pressure of each shell and its weight in the mean wet fraction still refer to the initial sphere.
The model with contraction gives a closer peak change but a slightly larger error in the minimum wet fraction at 65 nodes.

From 2.5 to 3 Myr, the hottest rock in Erebus with 65 nodes stays within 0.3 K of the calculation with contraction.
This agreement does not hold throughout cooling.
The temperature drops rapidly at different times in the two models, near 1.4 Myr with the default law and 2 Myr with mineral data.

!!! details "Test details"
    - Reference. `reacting_sphere_1d` in `benchmarks/validation_pore_heat.jl` with 240 shells and the mineral table at the pressure of each shell.
    - Tolerance. The limits of the table, and 5 K for the temperature with the mineral data at 0.65 Myr.
    - Test ids. `check_closed` in `scripts/generate_validation_serpentine_bodies_figures.py` checks Erebus.
      `A closed sphere of 10 km in 1 dimension releases its water earlier with mineral data` in `test/test_serpentine.jl` checks the model in one dimension against stored values of an implicit solution.
      `Binding of water at the pressure of the rock` in the same file runs one step from 490 K with 17 nodes.
      The temperature and the wet fraction of a marker then give the breakdown temperature that the reaction used.
      It must agree within 0.5 K with the table at the weight of the rock above the marker.
    - Command. Each run in two dimensions takes hours.

    ```bash
    for part in model:default model:mineral contracted:default contracted:mineral \
        closed:65:default closed:65:mineral growth:65:full growth:65:half; do
        julia --project=. scripts/export_validation_serpentine_bodies.jl output_files/bodies $part
    done
    python3 scripts/generate_validation_serpentine_bodies_figures.py output_files/bodies
    ```

    The figure script also needs both histories of the growing body.
    The parts `contracted:default` and `contracted:mineral` give the second column of changes in the table.
    The column `radius_m` in the output gives the prescribed boundary radius even when the rock contracts.
    Use the parts `drained:default` and `drained:mineral` for the separate case in which water leaves.

    The separate calculation with constant heat capacity uses 1000 yr output intervals.
    Only the heat capacity above 275 K changes.
    The calculation retains the ice properties and the conductivity of liquid water.

    The comparison of boundary positions uses 120 contracting shells and 1000 yr output intervals.
    Both runs use the same material properties.
    One run conducts through half the outermost shell to the edge of the rock.
    The other includes the gap to 10 km and approximates the area with the geometric mean of the two surface areas.
    These runs test the late temperature of a closed body with little contraction.
    They do not test large gaps or shells that lose water to the outside.

    The minerals do not press on the pores as they react (`reaction.fluid_overpressure_coupling = false`), because the one-dimensional model has no stress.
    The rock is strong and almost impermeable, and there are no vents.
    With the default `true` neither run reaches 3 Myr, because the time step falls to 0.1 years or less when the rock starts to release water.
    With the mineral data, the pressure of this water then rises to about 10 GPa and its work heats the rock, because this body cannot yield or drain.
    Closed rock without a strength limit is outside the range of the model when this setting is `true`.

## Saved states with other reaction laws

**Why this check exists.**
A change of one bit in a saved marker temperature can escape a comparison of rounded values.

**What it tests.**
Three configurations use the solid solution or univariant law.
We compare the initial state and each of 20 steps with a reference run of the same configuration.
The comparison includes the state of the random number generator.
The table counts each field once per saved state.

**How we know the right answer.**
None of these configurations selects the mineral table.
For identical initial conditions and random draws, each numerical field must match the reference exactly.

**Why it matters.**
A change in the stream of random numbers can move markers to different positions later in a run.

**How to read the plot.**
The table counts differences across all 21 states of each case.
There is no plot, because a plot can hide a one-bit difference.

| Configuration in `configs/` | Reaction law | Fields compared | Differences |
|:--|:--|--:|--:|
| `hydrothermal_reaction_on_32.toml` | `solid_solution` | 4074 | 0 |
| `lunar_growth_tutorial.toml` | `univariant` | 4725 | 0 |
| `core_formation_benchmark.toml` | `univariant` | 4221 | 0 |

**Known limit.**
Both runs of the core case reach the limit of 2000 subcycles and reduce the rate of segregation.
Agreement checks reproducibility over 20 steps.
It cannot establish the accuracy of the transport calculation.

!!! details "Test details"
    - Reference. Use the same input files, Julia version, packages and thread count in the reference and test checkouts.
    - Tolerance. No differences in the saved state apart from the `timer` field.
    - Test ids. The three configuration names in the table identify the cases.
    - Command. Run the following in each checkout with a separate empty output directory.

    ```bash
    julia --project=. -e '
        using Erebus
        for name in ("hydrothermal_reaction_on_32", "lunar_growth_tutorial", "core_formation_benchmark")
            cfg = load_config(joinpath("configs", name * ".toml"))
            cfg = Erebus.override_config(cfg, Dict("output.savematstep" => 1, "time.n_steps" => 20))
            Erebus.simulation_loop(cfg; output_path=joinpath(only(ARGS), name))
        end
    ' output_files/saved_states
    ```

    Compare the keys and values of each pair of JLD2 files.
    Compare floating-point values bit for bit, including the sign of zero.
    For arbitrary precision integers, compare the type and value.
    Copy the random number generator from each state.
    Compare the next 2048 unsigned 64-bit integers and then the next 2048 double precision draws.
