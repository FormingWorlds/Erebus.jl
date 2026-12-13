# API Reference

The `Erebus.jl` API reference groups all documented types, functions, and constants into four thematic pages:

| API Domain | Scope |
|:---|:---|
| [Configuration & State](api_config_state.md) | Physical constants, `SimulationConfig` schema and TOML loader, staggered `GridCoordinates`, `MarkerArrays`, `GridArrays`, `SimulationState`, workspaces, and domain telescoping coordinates. |
| [Simulation Loop & Steps](api_simulation.md) | Command-line entry points, `simulation_loop`, JLD2 checkpoint serialization, ensemble parameter sweeps, and the ten operator-split step functions. |
| [Physics & Chemistry](api_physics.md) | Material properties, poroelasticity, radiogenic decay, water-rock serpentinization, hydrothermal convection, silicate melting, core dynamics, metal-silicate volatile partitioning, normative meteorite mineralogy, redox buffers, melt solubility, surface venting, 1-D atmospheres, gas escape, and pebble/planetesimal accretion. |
| [Numerics & Solvers](api_numerics.md) | Sparse matrix assembly, coupled 4-variable and 6-variable Stokes-Darcy solvers, Drucker-Prager visco-elasto-plasticity, implicit thermal energy, two-phase drift-flux segregation, self-gravity, adaptive time-stepping, tiled P2M projection, iterative/multigrid solvers, and MPI/GPU kernels. |

---

## Alphabetical Symbol Index

```@index
Modules = [Erebus]
```
