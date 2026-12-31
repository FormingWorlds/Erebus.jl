# Simulation Loop, Steps & I/O API

Top-level simulation drivers, JLD2 checkpoint serialization, ensemble parameter-sweep runners, and operator-split step functions in `Erebus.jl`.

```@index
Pages = ["api_simulation.md"]
```

---

## UMFPACK run summary

Erebus reports the UMFPACK checks for flow and heat at the end of the simulation loop.
The summary includes Newton attempts and excludes gravity.
The counts start at zero after a restart.
If no solve reaches the residual check, the log omits this line.

```text
UMFPACK solves=... corrected=... refused=... max_before=... max_after=...
```

Both residuals are dimensionless.

| Field | Meaning |
|---|---|
| `solves` | Number of linear solves that reached the residual check |
| `corrected` | Number of solves that passed after at least 1 correction |
| `refused` | Number of solves that failed the residual check after all permitted corrections or gave a nonfinite result |
| `max_before` | Largest residual before correction |
| `max_after` | Largest final residual, including refused solutions |

A singular factorization fails before the residual check and adds no refusal to the count.
A solve counts once even if it needs 2 corrections.
A failed Newton attempt can contribute to these counts even when the time step succeeds.
See [how UMFPACK checks a solution](../explanations/linear_solvers.md#How-UMFPACK-checks-a-solution).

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
