# Iron and FeS in the Rock

## What this page checks

Rock in `Erebus.jl` can hold grains of free iron beside grains of iron sulfide (FeS), and its silicate holds oxidized iron (FeO).
This page checks how much of each part 4 different rocks hold, how their metal melts, and what the melt takes along when it flows to the core.
Validation here means that we compute each result a second time without the code, or take it from a publication, and check that the two agree.
Without these checks, a body could form its core too early, or lose iron or sulfur on the way.
The page [Rock With Metal](rock_with_metal.md) checks the shares, the weight and the decay heat of rock with 1 kind of metal.

### The rule in brief

The section `[rock_mix]` sets the free iron, the FeS and the FeO in percent of the weight of the dry rock.
Without any input the rock holds $12$ % iron, $8$ % FeS and $7$ % FeO.
Iron and FeS side by side melt together from $1263$ K on, far below the melting point of either.
The first melt of iron and FeS holds $33$ % sulfur, whatever their amounts, so rock with little FeS makes little melt.
[Iron, FeS and FeO of the Rock](../explanations/core_formation.md#Iron,-FeS-and-FeO-of-the-Rock) gives the equations.

### The 4 rocks

All cases use the same 4 rocks.
Rock with more free iron holds less FeS and less FeO.

| Free iron | FeS | FeO | Metal phase: iron + FeS | Sulfur in the metal phase |
|:---|:---|:---|:---|:---|
| $0$ % | $16$ % | $13$ % | $16$ % | $36.5$ % |
| $6$ % | $12$ % | $10$ % | $18$ % | $24.3$ % |
| $12$ % | $8$ % | $7$ % | $20$ % | $14.6$ % |
| $18$ % | $3$ % | $4$ % | $21$ % | $5.2$ % |

The first 4 columns are percent of the weight of the dry rock, the last one is percent of the weight of the metal phase.

## Terms on this page

- Metal phase: the free iron and the FeS of a piece of rock together.
- FeS: iron sulfide with 1 atom of sulfur for each atom of iron, $36.5$ % sulfur by weight.
- Free iron, $\mathrm{Fe}^0$: iron that is not oxidized and not bound to sulfur.
- Eutectic: the mixture of iron and FeS that melts at the lowest temperature, $1263$ K.
- Liquidus: the temperature above which the whole metal phase is liquid.
- Melt share: the liquid part of the metal phase over the whole metal phase, by weight.
- Marker: a moving point that carries the properties of a piece of rock through the grid.

---

## Weight and iron of 4 rocks

**Why this check exists.**
This check fails if the code reads a percentage of the weight as a percentage of the volume, or if it counts the iron inside FeS as free iron.

**What it tests.**
We make a body of each rock and read the parts back from its markers: free iron, FeS, FeO, all iron atoms, density and heat capacity.

**How we know the right answer.**
The volume of the rock is the sum of the volumes of its parts, with $7874$ kg/m$^3$ for iron, $4830$ kg/m$^3$ for FeS and $3300$ kg/m$^3$ for dry silicate.
The atoms of iron follow from the molar masses alone.

**Why it matters.**
Only the free iron counts as metal in the redox state, and the weight of the rock sets the pressure in the body.

```@raw html
<div class="validation-fig-light">
```
![Density, free iron and all iron of 4 rocks, by hand and from Erebus.](../assets/validation_rock_mix_rock_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Density, free iron and all iron of 4 rocks, by hand and from Erebus.](../assets/validation_rock_mix_rock_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Each place on the horizontal axis is 1 rock, with its free iron and its FeS.
The vertical axes show the density of the solid in kg/m$^3$ (a), the free iron in mol per kg of rock (b), and all iron atoms in percent of the weight (c).
The dots of Erebus must lie on the short lines, which we calculated by hand.
The crosses show 2 wrong rules: FeS as heavy as iron in panel (a), and the iron of FeS counted as free iron in panel (b).
Panel (c) shows that all 4 rocks hold between $20$ and $23$ % iron atoms.

!!! details "Test details"
    - Reference: `mix_solid_by_hand` and `ROCK_MIXES` in `benchmarks/validation_rock_mix.jl`.
    - Tolerance: `1.0e-10` for the shares of the parts, `1.0e-9` for density and heat capacity of the solid.
    - Test ids: testsets "The rock holds its iron, FeS and FeO" and "Density and heat capacity of the rock" in `test/test_rock_mix.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_mix.jl")'`.

---

## Melting of iron with FeS

**Why this check exists.**
This check fails if the metal melts at a wrong temperature, if a rock with little FeS makes as much melt as a rock with much FeS, or if the heat of fusion is taken twice.

**What it tests.**
We ask the code for the melt of the 4 rocks from $1200$ to $1800$ K.
Then we add up the heat that the melting takes, from the heat capacity of the rock at each temperature.

**How we know the right answer.**
[Buono and Walker (2011)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) fitted the liquidus between iron and the eutectic to experiments (their Eq. 1).
In the 3 rocks of the table all sulfur of the metal is in the melt, and the melt holds the sulfur of the liquidus.
The amount of melt follows from these 2 facts by hand:

| Free iron + FeS | Melt at $1313$ K | at $1400$ K | at $1600$ K |
|:---|:---|:---|:---|
| $6 + 12$ % | $13.6$ % | $14.4$ % | $18.0$ % |
| $12 + 8$ % | $9.1$ % | $9.6$ % | $12.6$ % |
| $18 + 3$ % | $3.4$ % | $3.6$ % | $4.7$ % |

The numbers are percent of the weight of the rock.
Rock without free iron melts at the melting point of FeS, $1463$ K ([NIST, 1998](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).
The model spreads this melting over $50$ K, up to $1513$ K.

**Why it matters.**
The metal starts to flow when its melt fills $5$ % of the volume.
The table gives percent of the weight; for the third rock, the $9.1$ % at $1313$ K are $6.5$ % of the volume.
The amount of the first melt therefore decides if a core forms before the silicate melts.

```@raw html
<div class="validation-fig-light">
```
![Liquidus of iron with FeS, melt of 4 rocks against the temperature, and heat of fusion that the rocks take.](../assets/validation_rock_mix_melting_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Liquidus of iron with FeS, melt of 4 rocks against the temperature, and heat of fusion that the rocks take.](../assets/validation_rock_mix_melting_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the temperature in K above which the whole metal is liquid, against its sulfur in percent of the weight.
The dots of Erebus must lie on the line.
The open signs come from the assessment of [Waldner and Pelton (2005)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation), which we show for comparison only.
Panel (b) shows the melt of each rock in percent of its weight, against the temperature in K: the lines are the reference, and the dots of Erebus must lie on them.
The dashed line is the rule for 1 kind of metal, which melts all metal of the third rock between $1213$ and $1263$ K.
Panel (c) shows the heat of fusion that the rock took, in MJ per m$^3$ of rock, against the temperature in K.
Each dot must lie on the line for the molten mass.

**Known limit.**
The sulfur of the first melt is not certain.
The fit gives $33.1$ % at $1263$ K.
The assessment of [Waldner and Pelton (2005)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) lists $31.6$ % at $1261$ K and calculates $30.7$ %.
With their values the third rock makes $9.2$ or $9.5$ % of first melt, where the fit gives $8.8$ %.

!!! details "Test details"
    - Reference for the test: the numbers of the table with 1 more digit, `ROCK_MIXES` in `benchmarks/validation_rock_mix.jl`.
    - Reference for the plot: `metal_state` in `benchmarks/validation_metal_mix.jl`, a second program for the same phase diagram.
    - Tolerance of the melt: `6.0e-3` percent of the weight of the rock at the 9 points of the table, and no melt below 1263 K.
    - Tolerance of the heat: 1 % of the heat of fusion of all metal, summed from 1250 to 1880 K.
    - Between 1263 and 1313 K the first melt forms in proportion to the temperature, see [Melting of Iron with FeS](../explanations/core_formation.md#Melting-of-Iron-with-FeS).
    - Test ids: testsets "Molten metal of the rock", "Metal with more sulfur than the eutectic melts out of its FeS", "Pure FeS melts at its own melting point" and "The heat of fusion of the metal is taken once" in `test/test_rock_mix.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_mix.jl")'`.

---

## Melt that takes its sulfur along

**Why this check exists.**
This check fails if iron, FeS, hydrogen, carbon or nitrogen gets lost while the melt flows, or if the melt takes the sulfur of the whole metal along and not its own.

**What it tests.**
A body at $1330$ K holds the second or the third rock.
Part of its metal is liquid and flows towards the centre for $3 \times 10^{10}$ s, about $950$ years.
For each cell of the grid we compare the FeS that it gained with the metal that it gained.

**How we know the right answer.**
At 1 temperature all melt has the same composition, which is that of the liquidus.
Each volume of melt that moves therefore brings the same volume of FeS, and the solid iron stays where it is.
The sums over the body cannot change.

**Why it matters.**
The core gets more sulfur than the rock had, and the rock that stays behind melts less when it is heated again.

```@raw html
<div class="validation-fig-light">
```
![FeS that each cell gained against the metal that it gained, for 2 rocks.](../assets/validation_rock_mix_flow_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![FeS that each cell gained against the metal that it gained, for 2 rocks.](../assets/validation_rock_mix_flow_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Each dot is 1 cell of the grid, and cells that lost metal have negative values.
The horizontal axis is the metal that the cell gained and the vertical axis the FeS that it gained, both in percent of the metal of a full cell.
All dots must lie on the solid line, whose slope is the share of FeS in the melt.
On the dashed line the moving metal would hold the FeS of the whole metal.

**Known limit.**
Each marker of a cell with flow gets the mean sulfur of the metal of this cell.
The cell keeps its free iron and FeS, but the differences between its markers disappear.

The silicate on each marker retains its own FeO concentration when metal displaces it.
If the displaced silicate meets rock with a different FeO concentration, the total iron can change.
In a test, a body of 7 km radius with 7 wt% FeO got a shell of rock with another FeO concentration.
The shell fell in at an impact speed of 2100 m/s, which made it hot enough to melt its metal.
In 3 steps of 100 years with metal flow, the body lost 0.029 % of all iron with 4 wt% FeO in the shell, and gained 0.052 % with 13 wt%.
In a separate test, the inner half of a sphere by radius held 13 wt% FeO and the outer half held 7 wt%.
On a grid of 33 nodes per side, the metal flow removed 0.129 % of all iron from the sphere in 1.210 million years.
Of the oxidised iron it removed 0.495 %.
Both tests leave reactions with water off.
Other bodies can have larger errors.

Organic matter, CO, $\mathrm{CO_2}$ and $\mathrm{CH_4}$ also keep their amount per kilogram of silicate.
In a test at 1350 K, only the rock inside half the radius held carbon.
After 3 steps of 1000 years with flow, the body lost 9.685 % of the carbon in these 4 forms.
With carbon only outside this radius the body gained 1.314 %.
With the same amount everywhere the carbon stayed the same to `1.0e-10` %.
Carbon in the metal, dissolved carbon and graphite move with the flow, which conserves their sum.

Bound water moves with the silicate.
In a body of the same size with a shell from an impact speed of 2160 m/s, wet and dry rock shared 20 cells when the metal began to flow.
In the first 100 years, the change in bound water per cell ranged from a loss of 0.131 % to a gain of 4.177 %.
The total mass of bound water in the body stayed constant to round-off.

The log entry `Metal flow balance` gives the relative changes in all iron, oxidised iron, bound water and all carbon for each accepted step with flow.
It also gives the total carbon after the flow, in kg, or in kg per metre of depth without `geometry.spherical_metric`.
All carbon means the carbon in the metal, dissolved in the silicate, in graphite, in organic matter and in the 3 gases.
The changes cover metal flow alone, after accretion and the reaction of the rock with water.
A reservoir that stays empty gives zero.
A gain from an empty reservoir gives `missing` because the relative change has no denominator.

!!! details "Test details"
    - Tolerance: `1.0e-9` for the FeS against the metal that moved; `1.0e-12` for the iron, FeS, H, C and N of a body whose markers hold 5 different rocks at 13 temperatures.
    - The test also takes a rock with $1$ % iron and $16$ % FeS, which keeps solid FeS beside its melt.
    - With uniform FeO, 3 steps of 1000 years conserve the free iron and FeS to `1.0e-10` in a sphere and a disk.
    - The test "The metal flow balance measures a loss of 0.3 percent of all iron" removes iron from the oxides and 3 % of the bound water.
    - The same test removes a tenth of the organic carbon.
    - It checks the relative changes against the imposed losses to an absolute tolerance of `1.0e-12`.
    - The test "The metal flow balance counts loose rock without its dry pores" has 40 % pores in the outer half of a body.
      It compares the amounts with a sum by hand to a relative tolerance of `1.0e-12`.
    - The test "Metal flow changes the carbon that stays per kg of silicate" compares the carbon of the balance with a separate sum over the markers to a relative tolerance of `1.0e-12`.
    - It checks the 2 changes above to `5.0e-4` %, and no change with the same amount everywhere to `1.0e-10` %.
    - A run that stops and starts again gives the same markers, bit for bit.
      This and the next check compare runs of Erebus with each other.
    - With heat of $^{26}$Al and flow for 40 000 years, a run of 20 steps differs from 1 of 10 steps by at most 3 % of the warming and 0.5 % of the change in sulfur, and from 1 of 40 steps by less.
    - Test ids: testsets "The melt takes the sulfur of the melt along", "The body keeps its iron, FeS, H, C and N while the metal flows", "A run keeps its iron and FeS, and the core takes the sulfur" and "Shorter time steps give the same temperature and sulfur" in `test/test_rock_mix.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_mix.jl")'`.

---

## Core of 4 rocks, against a 1-D model

**Why this check exists.**
This check fails if solid iron sinks together with the melt, if the melt starts to flow at a wrong share of the volume, or if the core gets the wrong sulfur.

**What it tests.**
A sphere of $20$ km radius with $25$ % pores forms $0.85$ million years after the oldest solids of the Solar System at $290$ K, and the decay of $^{26}$Al heats it.
We follow it for $1.2$ million years with each of the 4 rocks, and compare the core with that of a 1-D model.
Erebus uses 65 nodes per side, and both models use a metal permeability of $10^{-10}$ m$^2$, a tenth of the default.
The core is all rock with at least $40$ % metal by volume.

**How we know the right answer.**
A separate program solves the same balance of heat, iron and FeS for $400$ shells of a sphere.
It shares no code for the metal with `Erebus.jl`.
A calculation by hand checks this program.
In a body of $1313$ K that has drained for a long time, the rock keeps its solid iron and $5$ % melt.
All other metal is in the core.
For the third rock, a melt mass fraction of $9.06675$ % gives a core radius of $6.07$ km.
Rounding the melt to $9.1$ % first gives $6.09$ km.
The program gives $6.10$ km with shells of $0.1$ km.

**Why it matters.**
The rock with the most iron does not form the largest core.
The first melt needs iron and FeS, so the core is largest for the rock with $6$ % iron and $12$ % FeS.
The rock with $18$ % iron and $3$ % FeS makes too little melt and keeps all its metal.
The rock without free iron forms a core too, but only when its FeS melts at $1463$ K.

```@raw html
<div class="validation-fig-light">
```
![Core radius of 4 rocks over time, and the metal and its sulfur against the distance from the centre at the end.](../assets/validation_rock_mix_core_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Core radius of 4 rocks over time, and the metal and its sulfur against the distance from the centre at the end.](../assets/validation_rock_mix_core_dark.svg)
```@raw html
</div>
```

**How to read the plot.**
Panel (a) shows the core radius in km against the time after formation in million years.
The lines are the 1-D model and the dots are Erebus, with 1 colour for each rock.
The rock without free iron melts last, at the melting point of FeS.
Panels (b) and (c) show the third rock at the end, against the distance from the centre in km.
Panel (b) gives the metal in percent of the volume of the solid, and panel (c) its sulfur in percent of its weight.
The core holds $65$ % metal, and its metal has more sulfur than the rock had.
On the grid the edge of the core spreads over 2 to 3 cells of $0.75$ km, so the dots of the radius lie up to about half a cell below the lines.

| Free iron + FeS | Core radius: 1-D model | Erebus | Core mass: 1-D model | Erebus | Sulfur of the core: 1-D model | Erebus |
|:---|:---|:---|:---|:---|:---|:---|
| $0 + 16$ % | $6.40$ km | $6.00$ km | $3.45 \times 10^{15}$ kg | $2.79 \times 10^{15}$ kg | $36.5$ % | $36.5$ % |
| $6 + 12$ % | $7.10$ km | $6.74$ km | $5.08 \times 10^{15}$ kg | $4.24 \times 10^{15}$ kg | $29.2$ % | $29.4$ % |
| $12 + 8$ % | $5.35$ km | $5.06$ km | $2.25 \times 10^{15}$ kg | $1.86 \times 10^{15}$ kg | $26.2$ % | $26.2$ % |
| $18 + 3$ % | no core | no core | | | | |

**Known limit.**
The result depends on the share of the volume from which on the melt flows, $5$ % by default.
With $2$ % the 1-D model gives the third rock a core of $7.00$ km and $5.0 \times 10^{15}$ kg, and the rock with $18$ % iron then forms a core as well.
For the rock with 12 wt% iron and 8 wt% FeS, a finer grid gives a core closer in mass to the 1-D result.
The table compares the mass in the last saved state of each run with the 1-D value at 1.2 million years.

| Nodes per side | Time after formation (Myr) | Core mass ($10^{15}$ kg) | Deficit (%) |
|---:|---:|---:|---:|
| 33 | 1.210 | 1.632 | 27.6 |
| 65 | 1.205 | 1.859 | 17.5 |
| 97 | 1.203 | 1.966 | 12.8 |
| 129 | 1.207 | 2.020 | 10.4 |

At 129 nodes the core still holds about 10 % less metal than in 1-D.
Metal spread across the outer edge of the core can fall below the 40 % threshold and count as mantle metal.
The factor 0.72 in the test at 33 nodes checks that the result repeats at that resolution.

The lower permeability allows longer steps.
For the third rock, the 1-D model reaches half the final core mass after $635\,000$ years.
At the default $10^{-9}$ m$^2$, half the mass arrives after $610\,000$ years.
The final core then has a radius of $5.40$ km and a mass of $2.30 \times 10^{15}$ kg.
With the default the 1-D model puts at most $3$ % more metal in the core, and half of it arrives up to $25\,000$ years earlier.

!!! details "Test details"
    - The resolution table: `julia --project=. scripts/run_validation_metal_mix.jl <folder> <nodes> 12+8`.
      Each row is the last line of `core_2d_12_8.csv`, compared with the last line of `core_1d_12_8.csv`.
    - Reference: `solve_metal_mix_sphere` in `benchmarks/validation_metal_mix.jl`.
      With 200 shells or with steps of 10 000 years in place of 5000 years the radius changes by at most 50 m.
    - Tolerance at 65 nodes, as for the percolation case of [Core Formation](core_formation.md): 1.25 cells for the radius and 40 000 years for the time at which the core has half of its last radius.
      The runs differ by at most 0.53 cells and 2500 years, as the run script prints.
    - The test runs the third rock with 33 nodes: 0.5 cells for the radius, 0.5 % for the sulfur of the core and 80 000 years for the time at which the core has half of its last mass.
    - Test ids: testsets "A drained sphere keeps its solid iron and 5.0 % of melt", which checks the 1-D model against the balance by hand, and "Core of a sphere that heats up, in 2-D and in 1-D" in `test/test_rock_mix_core.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_mix_core.jl")'`; the runs of the figure and the table: `julia --project=. scripts/run_validation_metal_mix.jl <folder>`, which stops when a core is outside the limits at 65 nodes.

---

## What the rule leaves out

- The metal of real meteorites holds nickel, phosphorus and carbon, which let it melt at a lower temperature.
  The model has none of them.
- The phase diagram holds at a pressure of 1 bar.
- Solid grains of iron do not sink, also not in rock with much silicate melt.
- The volume of the metal does not change when it melts.
  The density of the liquid enters the weight of the rock and the force that drives the flow.
- Each kilogram of metal that melts takes the same heat, $2.7 \times 10^5$ J, whatever its sulfur.
- Melt that flows into hotter rock dissolves more of the solid iron there.
  Between $1313$ and $1363$ K its mass grows by $3$ %, and the model does not take the heat of fusion for this iron.
