# Tutorial: Iron, FeS and the First Core

Does a body with more iron form a larger core?
In this tutorial you run the same warm body with 4 rocks, from $0$ to $18$ % free iron, and find the largest core at $6$ %.
You learn how to set the iron, the FeS and the FeO of the rock, and how to read the core from the results.

You need an installed `Erebus.jl` ([Quickstart](quickstart.md)).

---

## What happens in the body

Rock from the time when the planets formed holds grains of free iron and grains of iron sulfide (FeS).
Where they touch, they melt together at $1263$ K.
This first melt holds $33$ % sulfur by weight, whatever the rock holds.
A rock with much iron and little FeS therefore makes little melt: its FeS runs out, and the rest of the iron stays solid.

The melt starts to flow when it fills more than $5$ % of the volume (`coreformation.phi_crit_perc`).
Then it sinks through the solid silicate and collects in the centre.
[Melting of Iron with FeS](../explanations/core_formation.md#Melting-of-Iron-with-FeS) explains both rules.

---

## The configuration

The file `configs/rock_mix_tutorial.toml` describes a body of $50$ km radius that starts at $1350$ K, above the first melting of the metal and below that of the silicate.
No heat leaves the box, and the decay of $^{26}$Al and $^{60}$Fe warms the body by about $3$ K.
The run takes $30$ steps of at most $100$ years, nearly $3000$ years in all, which is enough for the melt to reach the centre.
These sections set the rock and the flow of the metal:

```toml
[rock_mix]
w_metal_iron = 12.0     # free iron [% of the weight of the dry rock]
w_metal_sulfide = 8.0   # iron sulfide, FeS [% of the weight of the dry rock]
w_silicate_FeO = 7.0    # iron oxide in the silicate [% of the weight of the dry rock]

[coreformation]
percolation_active = true   # molten metal flows through solid rock
```

These 3 values are the defaults, so a file without `[rock_mix]` gives the same rock.
The [configuration reference](../reference/config_schema.md#rock_mix) lists the allowed values.

---

## Run the 4 rocks

The free iron rises from $0$ to $18$ % of the weight, while the FeS and the FeO fall.
Start Julia with `julia --project=.` in the folder of `Erebus.jl`.
This code changes the 3 values and runs each case, about 1 minute for each rock:

```julia
using Erebus, TOML

rocks = ((0.0, 16.0, 13.0), (6.0, 12.0, 10.0), (12.0, 8.0, 7.0), (18.0, 3.0, 4.0))
for (iron, sulfide, FeO) in rocks
    input = TOML.parsefile("configs/rock_mix_tutorial.toml")
    input["rock_mix"] = Dict(
        "w_metal_iron" => iron, "w_metal_sulfide" => sulfide, "w_silicate_FeO" => FeO
    )
    input["output"]["output_dir"] = "output_rock_mix_$(round(Int, iron))"
    file = "rock_mix_$(round(Int, iron)).toml"
    open(io -> TOML.print(io, input), file, "w")
    run_simulation(load_config(file))
end
```

---

## Read the core

Each run writes 1 row per step to `telemetry.csv`, with the radius of the core in the column `rcore` [m].
The last saved state holds the metal of each marker (a moving point of rock) and its sulfur:

```julia
using Erebus

for iron in (0, 6, 12, 18)
    data = load_state("output_rock_mix_$iron/output_00030.jld2")
    rock = data["tm"] .< 3                  # material of a marker: 1 and 2 are rock, 3 is space
    metal = data["Xfe_bulk"][rock]          # volume of metal over volume of solid
    sulfur = data["Xfe_S_m"][rock] ./ 1.0e4  # sulfur in the metal [% of the weight]
    println(
        "free iron $iron %: core radius ", round(data["rcore"] / 1000.0; digits=1), " km, ",
        "largest metal share ", round(100 * maximum(metal); digits=1), " %, ",
        "sulfur in the metal ", round.(extrema(sulfur); digits=1), " %",
    )
end
```

It prints:

```text
free iron 0 %: core radius 0.0 km, largest metal share 11.5 %, sulfur in the metal (36.5, 36.5) %
free iron 6 %: core radius 20.7 km, largest metal share 65.0 %, sulfur in the metal (20.3, 30.1) %
free iron 12 %: core radius 14.3 km, largest metal share 65.0 %, sulfur in the metal (12.6, 27.9) %
free iron 18 %: core radius 0.0 km, largest metal share 10.8 %, sulfur in the metal (5.2, 5.2) %
```

---

## What the numbers mean

The largest metal share shows whether the metal moved.
Metal in a core packs to $65$ % of the volume (`coreformation.phi_pack`), while the first and the last rock keep the share that they had at the start.

You can calculate the core by hand.
The rock outside the core keeps its solid iron and $5$ % of melt, and the core holds all other melt:

```math
\left(\frac{r_\mathrm{core}}{R}\right)^3 = \frac{\phi_\mathrm{melt} - 0.05}{0.65 - \phi_\mathrm{solid} - 0.05}
```

Here $R = 50$ km is the radius of the body, and $\phi_\mathrm{melt}$ and $\phi_\mathrm{solid}$ are the volume shares of the molten metal and of the solid iron at $1350$ K:

| Free iron + FeS [% of the weight] | Molten metal [% of the volume] | Solid iron [% of the volume] | Core by hand [km] | Core of the run [km] |
|:---|:---|:---|:---|:---|
| $0 + 16$ | $0$ | $0$ | none | none |
| $6 + 12$ | $9.70$ | $1.85$ | $21.6$ | $20.7$ |
| $12 + 8$ | $6.63$ | $4.97$ | $15.5$ | $14.3$ |
| $18 + 3$ | $2.54$ | $8.29$ | none | none |

The cells of the grid are $4.4$ km wide, so a difference of 1 or 2 km is no surprise.

- **Without free iron nothing melts.** FeS alone melts at $1463$ K.
- **Below $1463$ K a core needs iron and FeS.** The rock with $6$ % iron and $12$ % FeS forms the largest core.
  With more iron and less FeS there is less melt, because the FeS runs out.
- **The rock with the most iron keeps it all.** Its $2.5$ % of melt stays below the limit of $5$ %.
- **The core holds more sulfur than the rock had.** The metal of the default rock starts with $14.6$ % sulfur.
  The metal of the core holds up to $27.9$ %, and the rock that lost melt keeps at least $12.6$ %.

---

## Try it yourself

- Set `phi_crit_perc = 0.02` in `[coreformation]`.
  The melt then flows from $2$ % of the volume on.
  Which rocks form a core now?
- Start the body at $1500$ K.
  The FeS of the first rock then melts without any free iron.
  In this file the silicate never melts; in a real body it starts to melt at about $1400$ K, and `melting.active = true` adds this.

---

## Related documentation

- [Iron, FeS and FeO of the Rock (Explanations)](../explanations/core_formation.md#Iron,-FeS-and-FeO-of-the-Rock)
- [Iron and FeS in the Rock (Validation)](../validation/rock_mix.md)
- [Planetesimal Differentiation (Tutorial)](planetesimal_differentiation.md)
- [Configuration Schema Reference](../reference/config_schema.md#rock_mix)
