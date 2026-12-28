# Physics & Chemistry API

Constitutive laws, thermochemical equilibria, the boiling point and heat of boiling of water, volatile solubility and partitioning models, redox accounting, surface venting, 1-D atmosphere and escape routines, and accretion growth laws in `Erebus.jl`.

```@index
Pages = ["api_physics.md"]
```

---

## Documented Types, Functions, and Constants

```@autodocs
Modules = [Erebus]
Pages = [
    "src/physics/materials_metric.jl",
    "src/physics/poroelasticity.jl",
    "src/physics/radioactivity.jl",
    "src/physics/dissipation.jl",
    "src/physics/hydrothermal.jl",
    "src/physics/boiling.jl",
    "src/physics/serpentinization.jl",
    "src/physics/melting_convection.jl",
    "src/physics/core_dynamics.jl",
    "src/physics/metal_partitioning.jl",
    "src/physics/iron_sulfide.jl",
    "src/physics/meteorite_suite.jl",
    "src/redox.jl",
    "src/physics/volatile_mixtures.jl",
    "src/physics/solubility_speciation.jl",
    "src/physics/disk_venting.jl",
    "src/physics/magma_ocean_degassing.jl",
    "src/atmosphere.jl",
    "src/physics/escape.jl",
    "src/accretion.jl",
]
Order = [:type, :function, :constant, :macro]
```
