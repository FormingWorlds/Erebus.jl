# Ice and Water in the Pores

## What this page checks

The pores of rock hold ice or water, and both conduct and store heat in their own way.
This page checks the option `thermodynamics.pore_properties = "temperature"`, which gives the pores measured values that change with the temperature.
Validation here means that we compare the code with published values, with an exact solution, or with a separate model with 1 dimension.
Without these checks, rock that warms and cools could gain or lose heat, flowing water could bring too much heat, and an icy body could melt at the wrong time.

In the [reacting sphere](#How-much-silicate-holds-water), we compare Erebus with a 1-D model of radial shells and a separate calculation in C.
With $17$ nodes per side, the late temperature maximum agrees with the 1-D model within the test tolerance.
Too little silicate holds water, even with $129$ nodes per side.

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
- Shell: a radial layer of the sphere in the 1-D model.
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
    - The references are the IAPWS standards and the fits for ice in the supplement to [Carnahan et al. (2021)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport).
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
The sphere has a radius of $50$ km.
Metal occupies $20$ percent of the dry solid by volume.
Both models set the initial porosity from a nominal ice mass fraction of $25$ percent.
It starts $2.5$ Myr after the first solids.
Its rock binds the water after the ice has melted, and this reaction frees heat.
The minerals do not press on the pores as they grow (`reaction.fluid_overpressure_coupling = false`), because the 1-D model has no stress.
The temperature comparison spans $6.5$ Myr and ends at $9$ Myr after the first solids.
At each output time we take the highest temperature anywhere in the body.
The early maximum covers the interval from formation through $5$ Myr after the first solids.
The late maximum uses only samples after that time.

!!! details "Metal density and the initial ice fraction"
    The porosity calculation uses densities of $3300$, $5700$ and $1000$ kg/m$^3$ for silicate, metal and ice, respectively.
    These values give a porosity of about $0.5575$.
    The 1-D heat source and the Erebus configuration use a metal density of $5450$ kg/m$^3$.
    At the same porosity, this lower density would give an ice mass fraction of about $25.25$ percent.

**How we know the right answer.**
The temperature reference comes from the project's own 1-D model.
It uses $120$ shells and includes the rate and heat of the reaction.
No temperature in this comparison comes from a published figure.
It records the hottest shell every $2000$ years.
With temperature-dependent properties, the late maximum changes by less than $0.1$ K across runs with $60$, $120$ and $240$ shells.

**Why it matters.**
The reaction can warm rock by more than $100$ K.
With constant pore properties the body gets hotter early and loses heat faster.
The effect on the maximum temperature reverses between the two intervals.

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
The horizontal axis gives time since the first solids and the vertical axis gives the highest temperature in the body.
In panel (a), the 1-D model reaches its late maximum of $421.1$ K at $7.04$ Myr.
The curve stays within $1$ K of this value for $1.3$ Myr, so the test does not compare the times of the maxima.
Erebus reaches $419.8$ K at $6.79$ Myr with $33$ nodes and $421.0$ K at $7.02$ Myr with $65$ nodes.
The test uses a separate run with $17$ nodes per side.
Its late maximum must agree with the 1-D value to $10$ K.

!!! details "Early and late temperature maxima"
    The temperature reference applies only to the late maximum.
    The short pulse near $3.9$ Myr reaches $402$ K with $480$ shells and $419$ K with $960$ shells.
    Its height has no converged value, so the late maximum need not be the highest temperature of the whole run.
    Only the regression check on the $17$-node grid requires the early maximum to stay below the late one.

    In panel (b), the constant pore properties give an early maximum of $476.6$ K at $3.642$ Myr in the 1-D model.
    With temperature-dependent properties the early maximum is $409.1$ K at $5.000$ Myr, while the temperature still rises.
    This value marks the end of the interval, well after the reaction pulse.
    For constant properties the late maximum is $345.7$ K at $5.002$ Myr, the first sample after the cutoff.
    The body already cools at that time.
    The sign and size of the differences between the two 1-D runs depend on the choice of cutoff.

    The constant-property runs with $33$ and $65$ nodes reach early maxima of $449.0$ and $450.9$ K.
    Their late maxima are $321.7$ and $327.9$ K, about $24$ and $18$ K below the 1-D value.
    The test compares the two 1-D settings, but applies no temperature tolerance to the Erebus curves in panel (b).

    With measured pore properties, Erebus takes fewer time steps.
    It takes $2160$ in place of $2882$ with $65$ nodes, and $1723$ in place of $2002$ with $33$ nodes.

**Known limit.**
Agreement at the late temperature maximum does not ensure the right [fraction of hydrated silicate](#How-much-silicate-holds-water).

With the default `reaction.fluid_overpressure_coupling = true`, this body gets $8$ to $9$ K hotter with $33$ and $65$ nodes.
The pressure equation of the water then loses the full volume of the water that the minerals bind.
The pressure equation of the rock gains the volume by which the minerals grow, which is $93$ percent of the water volume.
Rock and pores together therefore shrink by only $7$ percent of the water volume.
The rock deforms while the minerals grow into the pores, and Erebus counts the work of this deformation as heat.
The 1-D model has no stress, so this case does not check that heat.

!!! details "Test details"
    - Reference: `reacting_sphere_1d` in `benchmarks/validation_pore_heat.jl`.
    - The test runs the complete time loop with 17 nodes per side.
    - The late maxima with 60 and 120 shells must agree to 0.5 K.
    - The 17-node run must match the 120-shell result to 10 K for the late maximum and 1 K at 4 and 4.25 Myr.
    - The first melt times must agree to 20 kyr.
    - With constant properties the early maximum must rise by more than 30 K.
      The late maximum must fall by more than 30 K.
    - Test id: testset "A sphere whose rock binds water peaks as in a model with 1 dimension" in `test/test_pore_heat.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.

---

## How much silicate holds water

**Why this check exists.**
A sphere can reach the expected late temperature even if its rock binds too little water.
The tests fail if the hydrated fraction falls below the limit for the grid with $17$ or $33$ nodes per side.
They also signal when the result reaches the target interval and the expected failure needs a new assessment.

**What it tests.**
We use the icy sphere from the temperature test.
We compare the 1-D model at $4.5$ Myr with Erebus at the first time step beyond that age.
The target for the hydrated fraction is $0.713$.
The fast test also checks the fraction at the end of the longer run with $17$ nodes, near $9$ Myr.

At each location $i$, the fraction $X_i$ measures how much of the silicate holds water.
We average $X_i$ by volume, so the result generally differs from a mean weighted by silicate moles.
The mass fraction of water in the sphere is a separate quantity.

!!! details "How the two grids represent volume"
    With volume weights $w_i$, the hydrated fraction is $\bar X = \frac{\sum_i w_i X_i}{\sum_i w_i}$.
    In the 1-D model, a shell of inner radius $a$ and outer radius $b$ has weight $w=(b^3-a^3)/3$ per steradian.
    In 2-D, Erebus uses spherical geometry for both the volume and the flow (`spherical_metric` and `spherical_flow`).
    Each rock marker has weight `w3d_m`, the out-of-plane length $2r$ in metres at distance $r$ from the centre.
    The mean assigns equal areas to the markers, so the common area cancels.

**How we know the right answer.**
The two finest grids in the [radial model written in C](#All-recorded-values) give $0.7128$ and $0.7132$ at $4.1$ Myr.
We choose $0.713$ as the target, with absolute tolerances of $0.002$ in 1-D and $0.02$ in 2-D.
These tolerances set the limits for the tests.
They do not estimate the uncertainty in the target.
The C results decrease from $800$ to $960$ shells.
We use no fit or assumed rate of convergence.

**Why it matters.**
The late temperature maximum alone does not tell us how much water the rock binds.
We must check the hydrated fraction separately before we use the model to estimate water uptake.

```@raw html
<div class="validation-fig-light">
```
![Hydrated fraction against grid spacing in the radial model and Erebus. Only the finest radial grid reaches its target interval.](../assets/validation_pore_heat_share_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Hydrated fraction against grid spacing in the radial model and Erebus. Only the finest radial grid reaches its target interval.](../assets/validation_pore_heat_share_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
The vertical axis gives the fraction of hydrated silicate.
The horizontal axis gives the grid spacing in kilometres, which doubles from one tick to the next.
The circles in panel (a) show the radial model and the squares in panel (b) show Erebus.
A result meets the target if the centre of its mark lies inside the shaded band around the dotted line.
All three squares lie below the band.
The [second table](#All-recorded-values) labels each miss as an expected failure (`KNOWN FAIL`).
The tests repeat the runs with $480$ shells and $33$ nodes per side.
The figure omits the longer run with $17$ nodes.

**Known limit.**
The deficit is the target minus the measured fraction.
Even with $129$ nodes per side, the deficit exceeds the 2-D tolerance by $0.00829$.
Its cause in Erebus is unknown.
Of the Julia runs with radial shells, only the one with $1920$ shells enters the interval at $4.5$ Myr.
Its margin of $0.00035$ is smaller than the volume fraction of one shell at the reaction front.
The C run at this age and resolution gives $0.7126$.
The difference of $0.00125$ from the Julia result is close to the volume fraction of one shell.
The measurements at $4.1$ Myr alone cannot establish that the fraction stays constant until $4.5$ Myr.

!!! details "How the heat sources differ"
    Both source files give aluminium-26 a half-life of $717000$ years.
    The Julia function `decay_heat` uses $31540000$ seconds per year for this conversion.
    The archived C source `front_N8000.c` uses $31557600$ seconds per year.
    Both use $31557600$ seconds per year for the age of the sphere.
    The two codes also use different tables for the heat capacity and conductivity of liquid water.
    The exact source of the C run at $4.5$ Myr is unknown, so we cannot assign its difference to one cause.

!!! details "Test details"
    - The 1-D regression checks the printed value 0.69898 with 480 shells at 4.5 Myr to within 0.000005.
      The separate check for a deficit greater than 0.002 follows from this limit.
      The mean can stay within tolerance if a change in reaction rate leaves the same shells fully hydrated.
    - The fast test with 17 nodes gives about 0.494 at 9 Myr.
      The hydrated fraction must be at least 0.474 and less than 0.733.
      The fast test and the 1-D regression share the test id "A sphere whose rock binds water peaks as in a model with 1 dimension".
      Run both with `julia --project=. -e 'using Test; include("test/test_pore_heat.jl")'`.
    - The validation test with 33 nodes (`Nx=33`) stops at the first step beyond 4.5 Myr, at most 5000 years later.
      The test allows the fraction to differ from the recorded value within the limits below.
      The hydrated fraction must be at least 0.606 and less than 0.733.
      Both lower limits allow a decrease of 0.02 from the fraction rounded to three decimal places.
      The test id is "Hydrated silicate in the sphere with 33 nodes".
      Run the 33-node test with `julia --project=. test/test_validation_bound_share.jl`.
    - Both live 2-D tests require finite values.
      A result within 0.02 of 0.713 gives an unexpected pass and fails the suite.
      All fraction tolerances are absolute.
    - The document test compares the page with the record.
      It checks the stored 1920-shell fraction against 0.713 with tolerance 0.002 without a simulation.
      The test id is "Hydrated silicate in the sphere agrees with the record on the page".
      Run the document test with `julia --project=. test/test_tooling.jl`.
    - Export the tables with `julia --project=tools tools/export_validation_pore_heat.jl`.
    - Check the record with `julia --project=. tools/check_validation.jl benchmarks/records/pore_heat.toml`.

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

---

## All recorded values

!!! details "How to repeat the Julia calculations"
    The repository does not include the external archive or its run scripts.
    The record lists their names and the checksums of the Julia drivers.
    These calls use the same models for the radial grid with 1920 shells and the Erebus grid with 33 nodes per side.
    Run Julia with `--project=.` at the repository root.

    ```julia
    using Erebus
    include("benchmarks/validation_ice_melting.jl")
    include("benchmarks/validation_pore_heat.jl")
    model = PoreHeatValidation
    cfg = model.reacting_sphere_config(; Nx=33, pore_properties=:temperature)
    filling = Erebus.pore_filling(cfg)
    radial = model.reacting_sphere_1d(filling; shells=1920, years=2.0e6)
    grid = model.reacting_sphere_2d(; Nx=33, pore_properties=:temperature, years=2.0e6)
    radial.bound, grid.bound
    ```

    For the first table, set `shells` to each shell count in turn.
    Start each run at 2.5 Myr.
    Use `years=2.0e6` for the result at 4.5 Myr and `years=6.5e6` for the result at 9 Myr.
    For the second table, set `Nx` in the 2-D call to each node count in turn.

!!! details "How to update the record"
    The input digest covers the base configuration, the heat constants and the benchmark routines for the sphere.
    It does not cover the solver in `src/`, the package versions or the shell scripts.
    The input digest misses a second method if its definition uses a qualified name such as `PoreHeatValidation.decay_heat`.
    The driver digests identify the Julia scripts.
    The source revision identifies the solver for the recorded values.

    After a change to the physics, repeat the runs before you replace the measurements and their source information.
    In `tools/pore_heat_record.jl`, `sphere_input_digest` gives the input digest for the record.
    Use `sphere_archive_digest` on that record to set the expected digest in `pore_heat_record_errors`.
    Check the reasons for the known failures in `tools/validation_records.jl`.
    Export the tables and redraw the figure from the same record.

The first table gives the hydrated fraction in the 1-D model at $4.5$ and $9$ Myr.
The two ages give the same result to five decimal places on each grid.
The shell volume column uses the same radius on every grid to show the size of one radial step.

!!! details "Volume of a shell at the reaction front"
    The C program defines the front as the outer edge of the outermost shell with $X_i>0.5$.
    The runs with $1920$ shells give a front radius $r=44.66$ km.
    For a sphere of radius $R=50$ km with $N$ equal radial steps, the shell occupies a fraction $(r/R)^3 - (r/R - 1/N)^3$ of the sphere.

The second table gives the Erebus results at the first step beyond $4.5$ Myr.
The spacing is the box width ($140$ km) divided by the number of intervals along a side.

The third table gives the C runs that end at $4.1$ Myr and two later comparisons.
The time step factor multiplies the diffusion time across a shell.
The reaction substep factor limits each substep to a fraction of the local reaction time.
The record gives the command arguments and the SHA-256 digest of each executable.
The archive lists the results at $4.1$ Myr in `results.txt`.
The run files are `sens.txt` for `f8000` and `s3_1.txt` through `s3_3.txt` for `f8000t`.
The exact source files and compiler options for the executables are unknown.
Only `f8000t` prints the age to three decimal places, as `front_N8000.c` does.
The other two programs, `f8000` and `f2000`, print one decimal place.
The source digest identifies only the archived file.

!!! details "Arguments of the archived C program"
    The field `args` lists the inputs in command order.
    Arguments 1 to 3 give the shell count, activation energy (J/mol) and upper temperature for the reaction rate (K).
    Arguments 4 and 5 give the duration (Myr) and heat released per mole of bound water (J/mol).
    Arguments 6 to 8 scale the reaction substep, diffusion time step and reaction rate, respectively.
    Arguments 9 to 11 give the initial ice mass fraction, start age (Myr) and time between outputs (Myr).

```@raw html
<!-- VALIDATION_RECORD_START: pore_heat -->
```

**1-D model and Erebus** in `benchmarks/records/pore_heat.toml`.
The runs use Julia 1.12.7 and source `7b5df9245ff377c4f74d29cede04ac912e84043c`.
The last run ends at `2026-12-29T04:17:50Z`.
The base configuration, heat inputs and sphere routines have SHA-256 `267462c3b8eb60c7faaac6ef01ccb1f66aba70cf237d4a14bc8db1d9b1ac4f46`.
The archive scripts run outside the repository.

```sh
bash n1d/run.sh 60 120 240 480 960 1920
bash n129/run.sh 33 65
bash n129/run.sh 129
```

**1-D model** with equal radial steps.

| Shells | Width (km) | Shell volume fraction | Hydrated fraction at 4.5 Myr | Hydrated fraction at 9 Myr |
| ---: | ---: | ---: | ---: | ---: |
| 60 | 0.83333 | 0.039151 | 0.61406 | 0.61406 |
| 120 | 0.41667 | 0.019760 | 0.63230 | 0.63230 |
| 240 | 0.20833 | 0.009926 | 0.66033 | 0.66033 |
| 480 | 0.10417 | 0.004975 | 0.69898 | 0.69898 |
| 960 | 0.05208 | 0.002490 | 0.70887 | 0.70887 |
| 1920 | 0.02604 | 0.001246 | 0.71135 | 0.71135 |

**Erebus** with the spherical volume and flow options.

| Nodes per side | Spacing (km) | Age (Myr) | Hydrated fraction | Deficit | Result |
| ---: | ---: | ---: | ---: | ---: | :--- |
| 33 | 4.37500 | 4.50258110068858 | 0.62605 | 0.08695 | KNOWN FAIL |
| 65 | 2.18750 | 4.500966136106075 | 0.66315 | 0.04985 | KNOWN FAIL |
| 129 | 1.09375 | 4.500448342171991 | 0.68471 | 0.02829 | KNOWN FAIL |

**C implementation** in the external archive `2026-12-29-bound-share`.
The archived source `front_N8000.c` has SHA-256 `5190ebdde5bbf0c4c4af58f082d654e7488e1620c8e687e98229a284f9fc67c0`.
The commands for 4.1 Myr appear in `jobs.txt` and `jobs3.txt`.
The 4.5 Myr and 9 Myr results come from `mine_1920_orig.txt` and `sens.txt`.

| Program | Shells | Age (Myr) | Time step factor | Reaction substep factor | Front (km) | Hydrated fraction |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| f8000 | 700 | 4.1 | 0.2 | 0.05 | 44.57 | 0.7083 |
| f8000 | 800 | 4.1 | 0.2 | 0.05 | 44.62 | 0.7109 |
| f8000 | 960 | 4.1 | 0.1 | 0.05 | 44.58 | 0.7089 |
| f8000 | 960 | 4.1 | 0.2 | 0.025 | 44.58 | 0.7089 |
| f8000 | 960 | 4.1 | 0.2 | 0.1 | 44.58 | 0.7089 |
| f8000 | 960 | 4.1 | 0.4 | 0.05 | 44.58 | 0.7089 |
| f8000 | 1100 | 4.1 | 0.2 | 0.05 | 44.59 | 0.7092 |
| f8000 | 1300 | 4.1 | 0.2 | 0.05 | 44.62 | 0.7104 |
| f8000 | 1500 | 4.1 | 0.2 | 0.05 | 44.63 | 0.7113 |
| f8000 | 1920 | 4.1 | 0.2 | 0.025 | 44.66 | 0.7126 |
| f8000 | 1920 | 4.1 | 0.4 | 0.05 | 44.66 | 0.7126 |
| f8000t | 1920 | 4.1 | 0.4 | 0.2 | 44.66 | 0.7126 |
| f8000t | 2700 | 4.1 | 0.45 | 0.1 | 44.67 | 0.7128 |
| f8000t | 3840 | 4.1 | 0.45 | 0.1 | 44.67 | 0.7132 |
| f2000 | 1920 | 4.5 | 0.2 | 0.05 | 44.66 | 0.7126 |
| f8000 | 960 | 9.0 | 0.2 | 0.05 | 44.58 | 0.7089 |

```@raw html
<!-- VALIDATION_RECORD_END: pore_heat -->
```
