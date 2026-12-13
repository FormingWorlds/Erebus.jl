# Numerics & Solvers API

Staggered-grid linear system assembly, Stokes-Darcy and thermal solvers, visco-elasto-plastic iterations, two-phase segregation transport, self-gravity, adaptive time-stepping, tiled marker projection, and MPI/GPU kernels in `Erebus.jl`.

```@index
Pages = ["api_numerics.md"]
```

---

## Documented Types, Functions, and Constants

```@autodocs
Modules = [Erebus]
Pages = [
    "src/numerics/lse_setup.jl",
    "src/numerics/stokes_darcy.jl",
    "src/numerics/plasticity.jl",
    "src/numerics/thermal.jl",
    "src/numerics/segregation.jl",
    "src/numerics/gravity.jl",
    "src/numerics/timestep.jl",
    "src/numerics/p2m_tiled.jl",
    "src/numerics/iterative_solver.jl",
    "src/numerics/multigrid.jl",
    "src/numerics/distributed.jl",
    "src/numerics/gpu_kernels.jl",
]
Order = [:type, :function, :constant, :macro]
```
