# Rock With Metal

## What this page checks

Rock in `Erebus.jl` can hold grains of metal beside the silicate and the pores.
This page checks that the metal has the same share in the weight, the heat capacity, the conductivity, the decay heat, the reaction with water and the core.
Validation here means that we compute each result a second time without the code, or take it from a publication, and check that the two agree.
Without these checks, a body could gain or lose metal when its pores close, conduct heat faster than any mixture can, or bind water in its metal.

### The rule in brief

The parameter `coreformation.Xfe_bulk` is the volume of metal over the volume of metal and dry silicate.
Unless a case states another value, it is $0.20$ on this page, so $1$ m$^3$ of solid without pores holds $0.2$ m$^3$ of metal and $0.8$ m$^3$ of dry silicate.
Rock without this parameter holds iron and FeS instead, see [Iron and FeS in the Rock](rock_mix.md).
With $5700$ kg/m$^3$ for solid metal and $3300$ kg/m$^3$ for dry silicate, this is $30$ percent of the weight.
The pores come on top: rock with a porosity of $0.2$ holds $64$ percent silicate, $16$ percent metal and $20$ percent pores.
Dry rock of this porosity holds $20$ percent less metal than rock in which the metal takes $20$ percent of the volume with the pores.
If all of the metal sinks to the core, the core has $20$ percent less mass and $7$ percent less radius.
[Rock That Holds Metal](../explanations/porosity_sintering.md#Rock-That-Holds-Metal) gives the equations.

## Terms on this page

- Metal share $x$, dimensionless: the volume of metal over the volume of metal and dry silicate (`Xfe_bulk`).
- Hydrated fraction $X_W$, dimensionless: the molar fraction of the silicate that has bound water, from $0$ (dry) to $1$ (all hydrated).
- Porosity $\phi$, dimensionless: the volume of the pores over the volume of the rock with its pores.
- Dry solid: metal and dry silicate without pores and without bound water.
- Conductivity $k$, in W/(m K): the heat that flows through $1$ m$^2$ for a temperature gradient of $1$ K/m.
- Marker: a moving point that carries the properties of a piece of rock through the grid.
- CAIs: calcium-aluminium-rich inclusions, the oldest solids of the Solar System; their age is time $0$ of the decay heat.
- Node: a point of the grid where the code solves for the temperature and the pressure.

---

## Rock with 0 percent metal

**Why this check exists.**
This check fails if the rule for metal changes a run without metal, even in the last digit.

**What it tests.**
A small body of $7$ km radius with $33$ nodes per side makes $20$ steps.
Its rock hydrates, gets decay heat and loses water through vents, and its metal share is $0$.
We run it with the code that has the rule for metal and with the code before this rule, on the same computer.
Then we compare each array of the markers and of the grid.
We do this for a silicate with $2.7$ and with $3$ W/(m K), because $3$ comes back without a rounding error also from a formula that mixes.

**How we know the right answer.**
Without metal the rule has nothing to do, so the results must have the same bits.

**Why it matters.**
Runs without metal stay comparable with earlier runs.

```@raw html
<div class="validation-fig-light">
```
![Largest relative difference of each field between two source trees, 0 for all fields, and the change of the same fields when the silicate conducts 3 in place of 2.7 W/(m K).](../assets/validation_rock_with_metal_no_metal_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Largest relative difference of each field between two source trees, 0 for all fields, and the change of the same fields when the silicate conducts 3 in place of 2.7 W/(m K).](../assets/validation_rock_with_metal_no_metal_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Each mark on the horizontal axis is $1$ field.
The vertical axis is the largest difference over the largest value of the field, and $0$ stands at the bottom.
All blue dots must lie at $0$.
The grey squares show how much the same field changes when the silicate conducts $3$ in place of $2.7$ W/(m K).
They show that the comparison sees a change where there is one.

!!! details "Test details"
    - Reference: the same body with the source tree before the rule; `scripts/compare_rock_without_metal.jl` runs and compares the 2 trees.
    - Tolerance: 0 for each of the 230 arrays.
    - The suite repeats the check for the properties of single markers: weight, heat capacity, conductivity and decay heat of a marker with $x = 0$ equal those of a marker without a metal array, bit for bit.
    - It also puts markers without metal between markers with metal and compares them with a body without metal, bit for bit.
    - Test ids: testsets "Rock without metal keeps its properties to the last bit" and "Markers without metal beside markers with metal" in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Conductivity of silicate, metal and pores

**Why this check exists.**
This check fails if the rock conducts heat as if its metal were long plates, or if the code adds the pores before the metal.

**What it tests.**
Panel (a) of the figure mixes a silicate of $5.188$ W/(m K) with a metal of $31.18$ W/(m K).
Panels (b) and (c) add empty pores to the minerals of $2$ classes of meteorites, H chondrites with $9.6$ percent of metal and L chondrites with $4.1$ percent.
The code mixes silicate and metal first and then adds the pores.

**How we know the right answer.**
[Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) solved the heat equation on fine grids with random grains.
They give the conductivity of these mixtures, and a mixing rule that follows their numbers.
Panel (a) also shows the lowest and the highest conductivity that a mixture without a preferred direction can have (the bounds of Hashin and Shtrikman, Eqs. 15 and 16 of the same paper).

**Why it matters.**
Rock with $20$ percent of metal conducts $1.7$ times more heat than its silicate alone.
Parallel plates would give $2.8$ times more, and a body with this value cools too fast and peaks too cold.

```@raw html
<div class="validation-fig-light">
```
![Conductivity of silicate with metal against the metal share, inside the band of possible values, and conductivity of H and L chondrites against porosity, each with published numerical solutions.](../assets/validation_rock_with_metal_mixing_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Conductivity of silicate with metal against the metal share, inside the band of possible values, and conductivity of H and L chondrites against porosity, each with published numerical solutions.](../assets/validation_rock_with_metal_mixing_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the conductivity against the volume share of the metal.
The blue line is Erebus, and it must go through the black dots of the published rule and stay in the grey band.
The dashed line for parallel plates leaves the band.
The dotted line for a geometric mean stays inside for small shares but lies too low.
Panels (b) and (c) show the conductivity against the porosity.
The blue line must follow the open diamonds, which are the published numerical solution.
The dashed and the dotted line show $2$ other orders of mixing, and both leave the diamonds when the porosity rises.

**Known limit.**
The published numbers are for empty pores that conduct $0.01$ W/(m K).
With water or ice in the pores the order of mixing changes the result less.

!!! details "Test details"
    - Reference: Tables 3, 4 and 6 of [Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering).
    - Tolerance against the published rule: `1.0e-3` W/(m K) at 20, 40, 60 and 80 % of metal.
    - Tolerance against the numerical solution: 5 % without pores at 20 and 40 % of metal, and 2 % with pores for 12 values.
    - For the same rock, a mixture of all parts at once misses the numerical solution by up to 6 % (H) and 4 % (L), and pores before metal by up to 10 % (H) and 5 % (L).
    - The rule stays between the 2 bounds from 2 to 98 % of metal, and it equals the root of the implicit equation to `1.0e-10`.
    - Test ids: testsets "Conductivity of a mixture of silicate and metal" and "Conductivity of chondrites from their minerals" in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Conductivity of ordinary chondrites

**Why this check exists.**
This check fails if the rule gives rock with little metal a conductivity that measured stones exclude.

**What it tests.**
[Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) list the minerals of H and L chondrites with their volumes and conductivities (their Table 3).
We give them to the rule and calculate the conductivity of the rock without pores.

**How we know the right answer.**
Real stones always have some pores.
[Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) therefore extend the measured conductivities of H and L chondrites to $0$ percent porosity and find $4.3 \pm 0.67$ W/(m K) (their Eq. 18).

**Why it matters.**
These meteorites are the only pieces of planetesimals with metal grains that we can measure.

```@raw html
<div class="validation-fig-light">
```
![Conductivity of H and L chondrites without pores from 2 mixing rules against the range from measured stones, and measured conductivity of 22 stones against their porosity.](../assets/validation_rock_with_metal_chondrites_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Conductivity of H and L chondrites without pores from 2 mixing rules against the range from measured stones, and measured conductivity of 22 stones against their porosity.](../assets/validation_rock_with_metal_chondrites_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the conductivity without pores.
The grey band is the range from the measured stones, $4.3 \pm 0.67$ W/(m K).
The blue dots of Erebus must lie in the band.
The triangle for parallel plates lies far above the band for H chondrites; L chondrites hold too little metal to tell it apart.
The open symbols have no pass mark.
They compare the rule with a calculation of [Yomogida and Matsui (1983)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) for their own list of minerals (their Table 5): $4.68$ W/(m K) for H and $4.27$ W/(m K) for L chondrites.
Panel (b) shows $22$ measured stones against their porosity, also without a pass mark.
The lines are the rule with empty pores and the minerals of [Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering).

**Known limit.**
The range is wide, because the stones scatter: it also holds the geometric mean, $4.79$ W/(m K) for H chondrites.
The mixtures in the section above tell these 2 rules apart.
All stones of panel (b) lie below the lines, also ALH-77288 with $2$ percent of pores and $2.96$ W/(m K).
[Yomogida and Matsui (1983)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) explain low values by thin cracks between the grains, which the rule does not know.

!!! details "Test details"
    - Reference: Table 3 and Eq. 18 of [Henke et al. (2016)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering), at 300 K.
    - Tolerance: 0.67 W/(m K), the error of their fit.
    - Parallel plates must lie more than 1.34 W/(m K) above 4.3 W/(m K) for H chondrites.
    - No test compares the rule with the open symbols of panel (a) or with the stones of panel (b), which come from Tables 4, 5 and 8 of [Yomogida and Matsui (1983)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering).
    - Test id: testset "Conductivity of chondrites from their minerals", part "measured stones without their pores", in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Shares, weight and pores

**Why this check exists.**
This check fails if the metal is a share of the rock with its pores in one place and of the solid in another.

**What it tests.**
We ask the code for the density, the heat capacity, the conductivity and the metal of single markers, for metal shares from $5$ to $100$ percent.
The silicate is dry, half hydrated or fully hydrated, and the porosity goes from $0$ to $0.9$.

**How we know the right answer.**
We take $1$ m$^3$ of dry solid and add up the volumes and weights of its parts by hand.
The volume of the silicate follows from the molar volumes of dry and hydrated silicate.
With $20$ percent of metal and no pores the rock weighs $3780$ kg/m$^3$ when dry and $3053.28$ kg/m$^3$ when hydrated.

**Why it matters.**
The weight sets the gravity and the pressure, and the volume of the metal sets the size of the core.

```@raw html
<div class="validation-fig-light">
```
![Volume shares of silicate, metal and pores against the porosity and against the hydration, and density against the porosity.](../assets/validation_rock_with_metal_shares_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Volume shares of silicate, metal and pores against the porosity and against the hydration, and density against the porosity.](../assets/validation_rock_with_metal_shares_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panels (a) and (b) show how the volume of the rock divides into silicate, metal and pores.
In panel (a) the metal shrinks with the silicate when the pores grow.
In panel (b) the silicate swells while it binds water, so the metal takes a smaller share.
Panel (c) shows the density with water in the pores against the porosity.
The dots of Erebus must lie on the solid line.
The dashed line shows $20$ percent of metal in the rock with its pores, which is too heavy as soon as there are pores.

!!! details "Test details"
    - Reference: `parts` in `benchmarks/validation_rock_with_metal.jl`, which does not call `Erebus`.
    - Tolerance: `1.0e-14` for each share and `1.0e-12` for the density and the heat capacity.
    - The test checks each share alone, because a wrong rule can also give shares with the sum 1.
    - The same shares must appear in the vents, the accretion, the gas of organic matter, the magma ocean, the core budget and the start pressure.
      `test/test_rock_metal_budgets.jl` compares the water, carbon and metal of these parts with sums over the markers.
    - Test ids: testsets "Shares of silicate, metal and pores", "Rock with metal" and "Markers hold the amount of metal of their share" in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Only the silicate takes up water

**Why this check exists.**
This check fails if the metal binds water, or if the reaction forgets that the metal takes up space.

**What it tests.**
A closed parcel holds $20$ percent of metal and twice the water that its silicate can bind.
It reacts at $400$ K for $11$ different times.

**How we know the right answer.**
The metal does not react, so all water that leaves the pores goes to the silicate.
$1$ m$^3$ of dry solid holds $0.8$ m$^3$ of silicate, which binds at most $396.33$ kg of water.
The porosity follows from the volume of the water that is left and the volume of the solid.

**Why it matters.**
The bound water sets how much heat the reaction gives, and how much water the body can free later.

```@raw html
<div class="validation-fig-light">
```
![Bound water and porosity of a closed parcel with 20 percent of metal against the hydrated share of its silicate.](../assets/validation_rock_with_metal_hydration_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Bound water and porosity of a closed parcel with 20 percent of metal against the hydrated share of its silicate.](../assets/validation_rock_with_metal_hydration_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Both panels show the hydrated share of the silicate on the horizontal axis.
The solid lines are the exact values, and the dots are Erebus.
The dashed line in panel (a) lets the metal bind water like silicate, which gives $495.4$ kg.
The dashed line in panel (b) leaves the metal out of the volume.
The dots must lie on the solid lines.

!!! details "Test details"
    - Reference: `parts` in `benchmarks/validation_rock_with_metal.jl`.
    - Tolerance: `1.0e-10` for water and porosity, `1.0e-9` for the volume of the solid and `1.0e-6` for the heat of the reaction.
    - The test repeats 4 reactions, also one that frees water, for metal shares of 0, 5, 20 and 60 %, with and without the coupling of the reaction to the pore pressure.
    - A whole body that reacts keeps its metal and silicate to `1.0e-12` and its water to `1.0e-10`.
    - The code stops at a hydrated fraction of 0.9999.
    - Test ids: testsets "Only the silicate reacts", "Full hydration binds the water of the silicate only" and "Reaction and flow keep metal, silicate and water" in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Decay heat, and metal that melts

**Why this check exists.**
This check fails if hydrated rock gets a wrong amount of decay heat, or if the metal takes its heat of fusion from a wrong volume.

**What it tests.**
Panels (a) and (b) show the decay heat of rock with $20$ percent of metal and $20$ percent of pores.
The $^{26}$Al sits in the silicate and the $^{60}$Fe in the metal, and we ask for each of them alone.
Panel (c) shows a body that gets decay heat but conducts none, while its metal melts between $1213$ K and $1263$ K.

**How we know the right answer.**
The number of atoms does not change when the silicate binds water.
The heat per volume therefore falls only because the solid swells and its pores take $20$ percent of the larger volume.
In panel (c) the heat goes into the heat capacity of silicate, metal and water, and into $2.7 \times 10^5$ J for each kg of metal that melts.

**Why it matters.**
The decay heat sets how hot a body gets, and the heat of fusion delays the formation of the core.

```@raw html
<div class="validation-fig-light">
```
![Decay heat of aluminium and iron per volume of rock against the hydration, and temperature of rock against its heat while the metal melts.](../assets/validation_rock_with_metal_heat_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Decay heat of aluminium and iron per volume of rock against the hydration, and temperature of rock against its heat while the metal melts.](../assets/validation_rock_with_metal_heat_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panels (a) and (b) show the heat per volume over that of dry rock against the hydrated share.
The dots of Erebus must lie on the solid lines.
Panel (c) shows the temperature against the heat that the rock got.
The orange band is the melting range of the metal, where the temperature rises more slowly.
The dots must follow the solid line.
The dashed line counts the metal as a share of the rock with its pores, which takes $1.25$ times the heat of fusion.

**Known limit.**
Each time step takes the heat capacity at its start.
The step that reaches $1213$ K therefore misses the fusion of the metal in the last part of this step, and the step that passes $1263$ K counts some heat of fusion too much.
Both errors shrink with the time step.

!!! details "Test details"
    - Reference: `parts`, `decay_heat` and `heat_of_rock` in `benchmarks/validation_rock_with_metal.jl`.
    - Tolerance of the decay heat: `1.0e-12` for each isotope at hydrated fractions of 0, 0.5 and 1.
    - Tolerance of the temperature against the heat: `1.0e-6` of the heat, after the 2 steps across the limits of the melting range are counted with the heat capacity at their start (`heat_of_step_edges`).
    - Test ids: testsets "Decay heat of 1 parcel", "The metal takes its heat of fusion once" and "Heated rock whose metal melts" in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Sphere with decay heat, against a 1-D model

**Why this check exists.**
This check fails if one of the shares above is right for a single marker but wrong in the time loop.

**What it tests.**
A sphere of $50$ km radius forms $1.5$ million years after CAIs at $170$ K.
Its rock has $20$ percent of metal and $20$ percent of pores.
The decay heat warms it for $2$ million years, while its surface stays at $170$ K (`thermodynamics.surface_temperature = "fixed"`).
The metal does not flow, and nothing reacts or melts.

| Parameter | Value |
| :--- | :--- |
| Body radius, box side, nodes per side | $50$ km, $140$ km, $33$, $65$ and $129$ |
| Time step, number of steps | $50\,000$ yr, $40$ |
| Conductivity of silicate, metal and pore water | $3$, $30$ and $2$ W/(m K) |
| Heat capacity of silicate, metal and pore water | $3.3 \times 10^6$, $4.0 \times 10^6$ and $1.0 \times 10^6$ J/(m$^3$ K) |

**How we know the right answer.**
A separate model solves the heat equation in $1$-D for $400$ shells of a sphere, with the same time step.
It counts the heat capacity, the conductivity and the atoms of $^{26}$Al and $^{60}$Fe from the parts of the rock and does not call `Erebus`.

**Why it matters.**
This is the simplest body in which weight, conductivity and decay heat of the metal act together.

```@raw html
<div class="validation-fig-light">
```
![Temperature against the distance from the centre at 3 times, from Erebus and from the 1-D model, and the error of the profile against the number of nodes.](../assets/validation_rock_with_metal_sphere_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Temperature against the distance from the centre at 3 times, from Erebus and from the 1-D model, and the error of the profile against the number of nodes.](../assets/validation_rock_with_metal_sphere_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the temperature against the distance from the centre at $3$ times.
The dots of Erebus must lie on the solid lines of the 1-D model.
The dashed lines are the 1-D model with a metal in parallel plates, which conducts more and stays colder.
Panel (b) shows the error of the profile against the number of nodes per side.
The error must fall when the grid gets finer, and it must stay below the dashed line from $65$ nodes on.

!!! details "Test details"
    - Reference: `heated_sphere` in `benchmarks/validation_rock_with_metal.jl`; 200 and 400 shells agree to `1.0e-3` of the rise.
    - Tolerance at 65 nodes: 1 % of the largest temperature rise for the peak and 2 % for the root mean square of the profile, at 0.2, 1 and 2 million years.
    - The error at 65 nodes must be less than 0.7 of the error at 33 nodes.
    - The suite runs 33 and 65 nodes; the figure also shows 129.
    - Test id: testset "Sphere with decay heat against a 1-D model" in `test/test_rock_metal.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal.jl")'`.

---

## Metal that sinks

**Why this check exists.**
This check fails if metal, silicate or water gets lost while the metal sinks, or if the fall gives a wrong amount of heat.

**What it tests.**
The rock is at $1300$ K, so its metal is liquid and sinks through the solid silicate.
The porosity goes from $0$ to $0.3$ and differs from marker to marker.
Silicate moves up in place of the metal and takes its bound water with it.

**How we know the right answer.**
The amounts of metal and silicate of the whole body must stay the same.
The body loses potential energy when the heavy metal moves down, and all of this energy must become heat.

**Why it matters.**
The core grows from this metal, and its water stays in the mantle.

```@raw html
<div class="validation-fig-light">
```
![Share of the metal inside each distance from the centre before and after the fall, and heat of the fall over the lost potential energy.](../assets/validation_rock_with_metal_fall_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Share of the metal inside each distance from the centre before and after the fall, and heat of the fall over the lost potential energy.](../assets/validation_rock_with_metal_fall_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the share of the metal of the body inside each distance from the centre.
Both lines must end at $100$ percent, and the line for the end must lie above the line for the start.
Panel (b) shows the heat of the fall over the lost potential energy against the number of nodes per side.
The dots must come closer to $1$ on each finer grid, and the dot at $129$ nodes must lie in the grey band.

**Known limit.**
The density difference in this case is constant.
The code takes the density of liquid metal in the rock from its pressure, but in the fall it does not.

!!! details "Test details"
    - Tolerance: `1.0e-10` for metal, silicate and water, and 1 % for the heat of the fall at 129 nodes; the error at 129 nodes must be less than 0.7 of the error at 65 nodes.
    - Each marker keeps the volume of its dry solid to `1.0e-12`: metal and silicate change places in equal dry volumes.
    - The balance is checked for a sphere, a sphere with a reaction, a disk, and a ring with planar water flow.
    - Metal that forms in place from silicate keeps the dry volume and the water of its marker.
    - Test ids: testsets "Metal that leaves is replaced by silicate", "Metal in a ring moves with planar water flow", "Metal that forms in place keeps the dry volume and the water of a marker" and "The falling metal sets its potential energy free as heat" in `test/test_rock_metal_moves.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_metal_moves.jl")'`.

---

## What the rule leaves out

- The conductivity of the metal is a constant, `coreformation.k_metal`, with $30$ W/(m K) as its default.
  In [Gail and Trieloff (2018)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) (their Fig. 3), iron with $8$ mole percent of nickel conducts between $24$ and $34$ W/(m K) from $200$ to $1100$ K.
  With these 2 values rock with $20$ percent of metal conducts $5$ percent less and $3$ percent more than with the default.
  [Yomogida and Matsui (1983)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) use $21$ W/(m K) at $300$ K, which gives $7$ percent less.
- Liquid metal with sulfur keeps the conductivity of solid metal.
- The metal does not rust: it takes no oxygen from the water and gives no hydrogen.
- The decay heat of $^{60}$Fe takes the density of liquid metal, `coreformation.rho_metal`, also below the melting point.
