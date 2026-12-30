# Breakdown of serpentine

## What this page checks

Serpentine holds water in its crystal structure.
Its breakdown temperature depends on the weight of the rock above it.
We compare the breakdown temperature with a calculation from mineral data and the pressure with the weight of the rock inside a sphere.
Two sealed samples test whether the heat released by the reaction accounts for the temperature rise.
An error in either calculation can change when a body releases water.
Each case gives the reference, the plot and the limits of the test.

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

    These commands reproduce this figure and the one for the sealed samples.

    ```bash
    julia --project=. scripts/export_validation_serpentine.jl output_files/serpentine
    python3 scripts/generate_validation_serpentine.py output_files/serpentine
    ```

## Heat and water in a sealed sample

**Why this check exists.**
The rock releases heat as it binds water.
If the reaction uses the heat for steam when the pores hold liquid water, the temperature rise is too large.

**What it tests.**
Two samples of dry silicate start at 280 K and 480 K at a rock pressure of 1 MPa.
Liquid water fills the pores, which occupy 20% of the initial volume.
Each sample retains all its heat and water.
The test finds the final temperature and the fraction of silicate that holds water, called the wet fraction.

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
    python3 scripts/generate_validation_serpentine_pressure.py --shifts | julia --project=. scripts/export_validation_serpentine_pressure.jl output_files/pressure
    python3 scripts/generate_validation_serpentine_pressure.py output_files/pressure
    ```
