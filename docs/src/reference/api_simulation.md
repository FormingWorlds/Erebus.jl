# Simulation Loop, Steps & I/O API

Top-level simulation drivers, JLD2 checkpoint serialization, ensemble parameter-sweep runners, and operator-split step functions in `Erebus.jl`.

```@index
Pages = ["api_simulation.md"]
```

---

## Documented Types, Functions, and Constants

```@autodocs
Modules = [Erebus]
Pages = [
    "src/simulation/cli.jl",
    "src/simulation/loop.jl",
    "src/simulation/checkpoint.jl",
    "src/simulation/ensemble.jl",
    "src/simulation/steps/setup_simulation.jl",
    "src/simulation/steps/prepare_step.jl",
    "src/simulation/steps/accrete.jl",
    "src/simulation/steps/radiogenic_heating.jl",
    "src/simulation/steps/pyrolysis.jl",
    "src/simulation/steps/interpolate_markers_to_grid.jl",
    "src/simulation/steps/solve_gravity.jl",
    "src/simulation/steps/solve_thermomechanical.jl",
    "src/simulation/steps/solve_stokes_darcy.jl",
    "src/simulation/steps/joint_yield_fracture.jl",
    "src/simulation/steps/solve_thermal_energy.jl",
    "src/simulation/steps/diffuse_and_update_markers.jl",
    "src/simulation/steps/vent_and_degas.jl",
    "src/simulation/steps/evolve_atmosphere.jl",
    "src/simulation/steps/advect_markers.jl",
    "src/simulation/steps/telescope_domain.jl",
    "src/simulation/steps/replenish.jl",
    "src/simulation/steps/diagnostics_and_output.jl",
]
Order = [:type, :function, :constant, :macro]
```
