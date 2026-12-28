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
The first melt always holds $33$ % sulfur, so rock with little FeS makes little melt.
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
The free iron can react with water and makes hydrogen, and the weight of the rock sets the pressure in the body.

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
All sulfur of the metal is in the melt, and the melt holds the sulfur of the liquidus.
The amount of melt follows from these 2 facts by hand:

| Free iron + FeS | Melt at $1313$ K | at $1400$ K | at $1600$ K |
|:---|:---|:---|:---|
| $6 + 12$ % | $13.6$ % | $14.4$ % | $18.0$ % |
| $12 + 8$ % | $9.1$ % | $9.6$ % | $12.6$ % |
| $18 + 3$ % | $3.4$ % | $3.6$ % | $4.7$ % |

The numbers are percent of the weight of the rock.
Rock without free iron melts at the melting point of FeS, $1463$ K ([NIST, 1998](../reference/bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)).

**Why it matters.**
The metal starts to flow when its melt fills $5$ % of the volume.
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
Panel (a) shows the temperature above which the whole metal is liquid, against its sulfur.
The dots of Erebus must lie on the line.
The open signs come from the assessment of Waldner and Pelton (2005), which we show for comparison only.
Panel (b) shows the melt of each rock: the lines are the reference, and the dots of Erebus must lie on them.
The dashed line is the rule for 1 kind of metal, which melts all metal of the third rock up to $1263$ K.
Panel (c) shows the heat of fusion that the rock took: each dot must lie on the line for the molten mass.

**Known limit.**
The sulfur of the first melt is not certain.
The fit gives $33.1$ % at $1263$ K.
The assessment of [Waldner and Pelton (2005)](../reference/bibliography.md#Core-Formation-and-Metal-Silicate-Segregation) lists $31.6$ % at $1261$ K and calculates $30.7$ %.
With their values the third rock makes $9.2$ or $9.5$ % of first melt, where the fit gives $8.8$ %.

!!! details "Test details"
    - Reference for the test: the numbers of the table with 2 more digits, `ROCK_MIXES` in `benchmarks/validation_rock_mix.jl`.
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
Part of its metal is liquid and flows towards the centre for $3 \times 10^{10}$ s.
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
All dots must lie on the solid line, whose slope is the share of FeS in the melt.
On the dashed line the moving metal would hold the FeS of the whole metal.

**Known limit.**
Each marker of a cell with flow gets the mean sulfur of the metal of this cell.
This keeps the iron and the FeS of the cell, but it removes differences between its markers.

!!! details "Test details"
    - Tolerance: `1.0e-9` for the FeS against the metal that moved; `1.0e-12` for the iron, FeS, H, C and N of a body whose markers hold 5 different rocks at 13 temperatures.
    - The test also takes a rock with $1$ % iron and $16$ % FeS, which keeps solid FeS beside its melt.
    - A run of 3 steps of 1000 years keeps its iron and its FeS to `1.0e-10`, for a sphere and for a disk.
    - A run that stops and starts again gives the same markers, bit for bit.
    - With heat of $^{26}$Al and flow for 40 000 years, a run of 20 steps differs from 1 of 10 steps by at most 3 % of the warming and 0.5 % of the change in sulfur, and from 1 of 40 steps by less.
    - Test ids: testsets "The melt takes the sulfur of the melt along", "The body keeps its iron, FeS, H, C and N while the metal flows", "A run keeps its iron and FeS, and the core takes the sulfur" and "Shorter time steps give the same temperature and sulfur" in `test/test_rock_mix.jl`.
    - Command: `julia --project=. -e 'using Test; include("test/test_rock_mix.jl")'`.

---

## What the rule leaves out

- The metal of real meteorites holds nickel, phosphorus and carbon, which let it melt at a lower temperature. The model has none of them.
- The phase diagram holds at a pressure of 1 bar.
- Solid grains of iron do not sink, also not in rock with much silicate melt.
- The volume of the metal does not change when it melts. The density of the liquid enters the weight of the rock and the force that drives the flow.
- Each kilogram of metal that melts takes the same heat, $2.7 \times 10^5$ J, whatever its sulfur.
- Melt that flows into hotter rock dissolves more of the solid iron there. Between $1313$ and $1363$ K its mass grows by $3$ %, and the model does not take the heat of fusion for this iron.
