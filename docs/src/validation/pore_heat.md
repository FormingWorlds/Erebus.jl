# Ice and Water in the Pores

## What this page checks

The pores of rock hold ice or water, and both conduct and store heat in their own way.
This page checks the option `thermodynamics.pore_properties = "temperature"`, which gives the pores measured values that change with the temperature.
Validation here means that we compare the code with published values, with an exact solution, or with a separate model with 1 dimension.
Without these checks, rock that warms and cools could gain or lose heat, flowing water could bring too much heat, and an icy body could melt at the wrong time.

### The rule in brief

- Ice conducts $612/T$ and stores $185 + 7.037\,T$, with $T$ in K.
- Water takes its values from tables for liquid water at its boiling pressure.
- The heat between 2 temperatures is the integral of the heat capacity over the temperature.

[Ice and Water in the Pores with Measured Heat Values](../explanations/hydration_and_hydrothermal.md#Ice-and-Water-in-the-Pores-with-Measured-Heat-Values) gives the equations and the limits.

## Terms on this page

- Conductivity, in W/(m K): the heat that flows through $1$ m$^2$ for a temperature gradient of $1$ K/m.
- Heat capacity, in J/(kg K) or J/(m$^3$ K): the heat that warms $1$ kg or $1$ m$^3$ by $1$ K.
- Heat of fusion: the heat that melts ice, here $3.3355 \times 10^5$ J/kg between $273$ and $275$ K.
- Porosity: the volume of the pores over the volume of the rock with its pores.
- Constant setting: `pore_properties = "constant"`, with $50$ W/(m K) and $10^6$ J/(m$^3$ K) for ice and water.
- Node: a point of the grid; more nodes per side mean smaller cells.
- Rayleigh number: the heat that rising warm water can carry over the heat that conduction carries.

---

## Conductivity and heat capacity of ice and water

**Why this check exists.**
This check fails if a table value or a formula is wrong, if ice takes the values of water, or if the code reads a table beyond its end.

**What it tests.**
We compare the conductivity and the heat capacity of the pores at $5$ temperatures of ice and $8$ temperatures of water, and the conductivity at $2$ more temperatures of hot water.
Some of these temperatures lie between 2 points of the tables.
We also check the values that the code holds outside of the tables, and the mixture of ice and water in the melting range.

**How we know the right answer.**
The heat capacity of ice comes from the international standard for ice ([IAPWS, 2009](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
The values of water come from the standards for its conductivity ([IAPWS, 2011](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)) and its heat capacity ([IAPWS, 2018](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)).
For the conductivity of ice we take the mean of 2 older fits, which [Carnahan et al. (2021)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) list beside their own.

**Why it matters.**
At $300$ K the constant setting conducts $82$ times more heat than water does.
A body with this setting loses its heat too fast.

```@raw html
<div class="validation-fig-light">
```
![Conductivity and heat capacity of the pores against temperature, with published values for ice and water, and the constant setting.](../assets/validation_pore_heat_values_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Conductivity and heat capacity of the pores against temperature, with published values for ice and water, and the constant setting.](../assets/validation_pore_heat_values_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the conductivity and panel (b) the heat capacity against the temperature.
The blue line is Erebus.
It must go through the orange diamonds for ice and through the dots for water.
The step at $273$ K is the melting of the ice.
The dashed line is the constant setting.

**Known limit.**
The measured conductivities of ice scatter by about $10$ percent, so this check cannot be closer than that.
The code counts $1000$ kg of water per m$^3$ at each temperature.
Per volume, hot water then stores $20$ percent too much heat at $500$ K.

!!! details "Test details"
    - Reference: values of the IAPWS standards, and the fits of Hobbs and of Rabin as [Carnahan et al. (2021)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) give them in their supplement.
    - Tolerance: 10 % for the conductivity of ice, 2 % for its heat capacity, 1 % for both values of water.
    - The heat between 2 temperatures equals a sum of the heat capacity over small steps to `1.0e-12`.
    - Test id: testset "Heat of the ice and water in the pores" in `test/test_pore_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.

---

## A closed box that warms and cools

**Why this check exists.**
This check fails if any part of a time step turns temperature into heat with a heat capacity that does not fit, or if the heat of fusion counts twice.

**What it tests.**
A closed box of rock with $20$ percent of pores warms from $170$ to $300$ K, and then loses the same heat again.
Its ice melts and freezes on the way.
We do this with steps of about $1$ and $10$ K, and with fresh water and water that holds $20$ percent of salt.

**How we know the right answer.**
The heat that the box has received sets its temperature.
We calculate this temperature from the integral of the heat capacity and the heat of fusion, without the time steps of the code.

**Why it matters.**
Heat that a step loses adds up over the many thousand steps of a run.

```@raw html
<div class="validation-fig-light">
```
![Temperature of a closed box against its heat, for fresh water and for water with 20 percent of salt, while it warms and while it cools.](../assets/validation_pore_heat_cycle_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Temperature of a closed box against its heat, for fresh water and for water with 20 percent of salt, while it warms and while it cools.](../assets/validation_pore_heat_cycle_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The horizontal axis is the heat of the rock, and the vertical axis is its temperature.
The orange circles belong to the way up and the blue squares to the way down.
Both must lie on the line of the exact answer.
The flat part is the melting of the ice, which salt moves to a lower temperature.

!!! details "Test details"
    - Tolerance: the box ends within 0.001 K of its start, and its heat stays within `1.0e-6` of the supplied heat.
    - The iteration of the thermal solve keeps its default limit `reaction.tkerrmax`. After the last pass, each node takes the temperature of the heat that it received, so the rest of the iteration does not add up.
    - Further tests check single steps with hot rock beside frozen rock, a fixed surface, a sphere, the first step of a run, the relaxation of the markers, the vents and flowing water.
    - A cell in a flow of colder or warmer water never passes the temperature of this water, also when the step has its largest allowed length.
    - Water that flows through a row of cells from 300 to 500 K brings the heat between these temperatures to `1.0e-10`.
    - Test ids: testsets "A box that warms from 170 to 300 K and cools again ends at its start" and "Heat of the pores in the time step" in `test/test_pore_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.

---

## An icy sphere that warms and melts

**Why this check exists.**
This check fails if the conductivity or the heat capacity of the pores does not reach the thermal solve of a body, or if its ice melts at the wrong time.

**What it tests.**
A sphere of $50$ km radius with $52$ percent of pores starts frozen at $170$ K, $2.5$ Myr after the first solids.
The decay of $^{26}$Al warms it, and its surface stays at $170$ K.
No water flows and no rock reacts.
We compare the temperature at the centre and at half the radius for $6$ Myr.
The centre of this large body hardly feels the surface, so its temperature shows the heat capacity and not the conductivity.
A second sphere of $30$ km radius cools by conduction within $4$ Myr, and its temperature depends on the conductivity.

**How we know the right answer.**
A separate model with 1 dimension calculates the same sphere with $200$ shells.
It takes small explicit steps of the enthalpy and has another way to find the temperature.
The formulas for the ice and the water are the same in both, because the first case on this page checks them.

**Why it matters.**
The time at which the ice melts sets when water can react with the rock.

```@raw html
<div class="validation-fig-light">
```
![Temperature at the centre and at half the radius of an icy sphere against time, in the 1-D model and in Erebus with 33, 65 and 129 nodes.](../assets/validation_pore_heat_sphere_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Temperature at the centre and at half the radius of an icy sphere against time, in the 1-D model and in Erebus with 33, 65 and 129 nodes.](../assets/validation_pore_heat_sphere_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the centre and panel (b) half the radius.
The line is the 1-D model.
The triangles, squares and dots are Erebus with $33$, $65$ and $129$ nodes per side, and they must come closer to the line with more nodes.
The grey band is the melting range of the ice.
The largest difference at the centre is $0.40$ K with $33$ nodes, $0.11$ K with $65$ and $0.03$ K with $129$.
At half the radius it is $3.4$, $1.5$ and $0.5$ K.
The last ice of the centre melts after $0.953$ Myr with $129$ nodes and after $0.958$ Myr in the 1-D model.

!!! details "Test details"
    - Reference: `sphere_1d` in `benchmarks/validation_pore_heat.jl`. Its heat balance closes to `1.0e-10`.
    - The test runs 33 nodes for 1.2 Myr with steps of 10 kyr.
    - Tolerance: 1 K at both places at all times, and 2 % for the time at which the last ice melts.
    - The small sphere: 33 nodes for 4 Myr with steps of 20 kyr. Tolerance 4 K at both places at all times.
    - Erebus is at most 3.3 K colder than the 1-D model there, and 8.1 K with 17 nodes. With 10 % more conductivity in Erebus the difference is 11 K, and the test fails.
    - Test id: testset "A sphere with pore ice warms and melts as in a model with 1 dimension" in `test/test_pore_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.

---

## The onset of flow

**Why this check exists.**
This check fails if flowing water carries too much or too little heat for the heat that the rock conducts and stores.

**What it tests.**
A closed square of wet rock is $5$ K warmer at its bottom than at its top.
Water begins to turn over if the Rayleigh number is above a threshold.
We give the water a small push and follow its speed $10$ percent below, at and $10$ percent above this threshold.

**How we know the right answer.**
[Lapwood (1948)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) showed that the threshold is $4\pi^2$.
Near the threshold, the speed grows or decays at a rate that follows from the same theory.

**Why it matters.**
Flowing water cools a body faster than conduction does.
With $20$ percent of pores, the constant setting needs rock that is $10$ times more permeable before water flows.

```@raw html
<div class="validation-fig-light">
```
![Speed of the water against time in a closed square, 10 percent below, at and 10 percent above the threshold, with the exact rates.](../assets/validation_pore_heat_onset_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Speed of the water against time in a closed square, 10 percent below, at and 10 percent above the threshold, with the exact rates.](../assets/validation_pore_heat_onset_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The vertical axis is the speed of the water over its speed at the start.
The line above the threshold must rise, the line below must fall, and the dashed line must stay flat.
The green dots show the exact rates.

**Known limit.**
The flow solve of Erebus holds the pressure at the edges of its box, so it cannot close the square.
This case therefore solves the flow by itself.
The heat of the flowing water, the values of the pores and the thermal solve come from Erebus.
The Rayleigh number contains the conductivity, so a wrong conductivity does not show here; the small sphere above shows it.
The water differs by only $5$ K, so the change of its heat capacity does not show either; the test of flowing water from $300$ to $500$ K shows it.

!!! details "Test details"
    - Reference: threshold $4\pi^2$, and the rate $(Ra - 4\pi^2)/2$ over the time in which heat crosses the square.
    - Tolerance: 10 % for both rates, and 2 % for the threshold between them.
    - Test id: testset "Water begins to flow at the Rayleigh number of Lapwood" in `test/test_pore_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.

---

## An icy sphere whose rock binds water

**Why this check exists.**
This check fails if the heat of the reaction, the heat of fusion and the values of the pores do not work together in a full run.

**What it tests.**
The sphere has $50$ km radius, $25$ percent of ice by mass and $20$ percent of metal in the volume of its solid.
It starts $2.5$ Myr after the first solids.
Its rock binds the water after the ice has melted, and this reaction frees heat.
The minerals do not press on the pores as they grow (`reaction.fluid_overpressure_coupling = false`), because the 1-D model has no stress.
We compare the highest temperature of the body for $6.5$ Myr, and the late peak, which is its maximum after $5$ Myr.

**How we know the right answer.**
A second model with 1 dimension works as the one above, with $120$ shells, and also holds the rate and the heat of the reaction.
Its late peak changes by less than $0.1$ K between $60$ and $240$ shells.

**Why it matters.**
The reaction can warm rock by more than $100$ K.
With the constant setting this body gets too hot too early.

```@raw html
<div class="validation-fig-light">
```
![Highest temperature of an icy sphere whose rock binds water against time, in the 1-D model and in Erebus with 33 and 65 nodes, with measured and with constant values.](../assets/validation_pore_heat_reaction_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Highest temperature of an icy sphere whose rock binds water against time, in the 1-D model and in Erebus with 33 and 65 nodes, with measured and with constant values.](../assets/validation_pore_heat_reaction_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the measured values and panel (b) the constant setting.
The solid line is the 1-D model, and the broken lines are Erebus with $33$ and $65$ nodes per side.
In panel (a) the late peaks of all lines must lie within $10$ K.
The 1-D model also has a short pulse of the reaction near $3.9$ Myr.
This pulse gets hotter with finer shells, $402$ K with $480$ and $419$ K with $960$ shells, so we compare only the late peak.
The 1-D model reaches $421.1$ K after $7.04$ Myr, and Erebus $419.8$ K after $6.79$ Myr with $33$ nodes and $421.0$ K after $7.02$ Myr with $65$ nodes.
In panel (b) heat leaves the body fast and the reaction runs through it as a short pulse.
The peak of the 1-D model is then between $467$ and $477$ K for $30$ to $200$ shells, and Erebus reaches $449.0$ and $450.9$ K.
Panel (b) therefore shows the effect of the setting and is no reference.
No test compares panel (b).

**Known limit.**
Erebus binds too little water in this body.
At the end, the share of the silicate that holds water is $0.626$ with $33$ nodes and $0.663$ with $65$ nodes, but $0.70 \pm 0.01$ in the 1-D model with $480$ or more shells.
The cause is a thin front, in which the heat of the reaction melts the next ice.
This front is thinner than a cell of the 2-D grid, and also thinner than a shell of the 1-D model with $120$ shells.
The test marks this share as a known failure, and it reports when the share comes within $0.02$ of $0.70$.

With the default `reaction.fluid_overpressure_coupling = true`, this body gets $8$ to $9$ K hotter with $33$ and $65$ nodes.
The pressure equation of the water then loses the full volume of the water that the minerals bind.
The pressure equation of the rock gains the volume by which the minerals grow, which is $93$ percent of the water volume.
Rock and pores together therefore shrink by only $7$ percent of the water volume.
The rock deforms while the minerals grow into the pores, and Erebus counts the work of this deformation as heat.
The 1-D model has no stress, so this case does not check that heat.

The measured values need fewer time steps: $2160$ in place of $2882$ with $65$ nodes, and $1723$ in place of $2002$ with $33$ nodes.

!!! details "Test details"
    - Reference: `reacting_sphere_1d` in `benchmarks/validation_pore_heat.jl`.
    - The test runs 17 nodes with all parts of the time loop.
    - Tolerance: 10 K for the late peak, 1 K for the highest temperature at 4 and 4.25 Myr, and 20 kyr for the time at which the first ice has melted.
    - The late peak is flat, within 1 K for 1.3 Myr, so the test does not compare its time.
    - Known failure: the share of the silicate that holds water, with a tolerance of 0.02 around 0.70. The test checks this reference with 480 shells to 0.01.
    - Test id: testset "A sphere whose rock binds water peaks as in a model with 1 dimension" in `test/test_pore_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.

---

## Runs without the option

**Why this check exists.**
This check fails if the option changes a run that does not ask for it, even in the last digit.

**What it tests.**
We run $3$ prepared files for $20$ steps with the code that has the option and with the code before it, on the same computer.
The files cover water that reacts and flows, ice that melts, and metal that sinks to a core.
Then we compare each array of the markers and of the grid.

**How we know the right answer.**
A file without the option has nothing to change, so the results must have the same bits.
They do.

**Why it matters.**
Finished runs stay comparable with new ones.

This case has nothing to draw, because all differences are $0$.

!!! details "Test details"
    - Files: `configs/hydrothermal_reaction_on_32.toml`, the same file with rock that starts at 268 K with ice, and `configs/core_formation_benchmark.toml`.
    - Tolerance: 0 for each array.
    - The suite does not repeat this comparison. It checks that the default is `"constant"`: testset "Option for the heat values of the pores" in `test/test_pore_heat.jl`.
