<h1 align="center">
  <picture>
    <source media="(prefers-color-scheme: dark)" srcset="docs/src/assets/erebus_lockup_dark.svg">
    <img alt="Erebus.jl" src="docs/src/assets/erebus_lockup_light.svg" width="360">
  </picture>
</h1>

<p align="center">
  <a href="https://github.com/FormingWorlds/Erebus.jl/actions/workflows/CI.yml">
    <img src="https://github.com/FormingWorlds/Erebus.jl/actions/workflows/CI.yml/badge.svg?branch=main" alt="CI">
  </a>
  <a href="https://github.com/FormingWorlds/Erebus.jl/actions/workflows/nightly.yml">
    <img src="https://github.com/FormingWorlds/Erebus.jl/actions/workflows/nightly.yml/badge.svg?branch=main" alt="Nightly">
  </a>
  <a href="https://app.codecov.io/gh/FormingWorlds/Erebus.jl">
    <img src="https://codecov.io/gh/FormingWorlds/Erebus.jl/branch/main/graph/badge.svg" alt="Coverage">
  </a>
  <a href="https://erebus-code.org/stable/">
    <img src="https://img.shields.io/badge/docs-erebus--code.org-blue.svg" alt="Documentation">
  </a>
  <a href="https://www.apache.org/licenses/LICENSE-2.0">
    <img src="https://img.shields.io/badge/License-Apache_2.0-blue.svg" alt="License">
  </a>
  <a href="https://github.com/invenia/BlueStyle">
    <img src="https://img.shields.io/badge/code%20style-blue-4495d1.svg" alt="Code Style: Blue">
  </a>
</p>

`Erebus.jl` is a Julia code for the thermal and chemical history of porous planetesimals. It solves 3 coupled processes: the deformation of solid rock (Stokes flow), the flow of pore fluid through the rock (Darcy flow), and heat transport. Radioactive decay, accretion, and segregation generate heat. It uses a staggered finite-difference grid and Lagrangian markers (particles that carry material properties). The code simulates ice melting, hydrothermal circulation, serpentinization reactions, metallic core segregation, and volatile degassing.

## Get started

Install Julia 1.12 or later. Clone the repository and instantiate dependencies:

```bash
git clone https://github.com/FormingWorlds/Erebus.jl.git
cd Erebus.jl
julia --project=. -e "using Pkg; Pkg.instantiate()"
```

Run a 2-step test simulation from the command line:

```bash
julia --project launch.jl configs/test_quick.toml -o output_test/
```

The run writes JLD2 simulation checkpoints to `output_test`. To call `Erebus.jl` from your own Julia scripts without cloning the repository, install the package directly:

```julia
using Pkg
Pkg.add(url="https://github.com/FormingWorlds/Erebus.jl.git")
```

The [quickstart tutorial](https://erebus-code.org/stable/tutorials/quickstart/) shows how to read the output.

## Documentation

Full documentation: **[erebus-code.org](https://erebus-code.org/)**

- [Model Overview](https://erebus-code.org/stable/explanations/model_overview/): physical epochs, 10-stage execution pipeline, and 3-D spherical slice geometry
- [Model Limits](https://erebus-code.org/stable/explanations/boundary_conditions_and_limits/#Physical-and-Numerical-Model-Limits): physical and numerical limits of the 2-D solver
- [Running Tests](https://erebus-code.org/stable/howto/installation/#Running-the-Test-Suite): test execution commands and validation assertions
- [Quickstart Tutorial](https://erebus-code.org/stable/tutorials/quickstart/): initial simulation run and output inspection
- [Installation Guide](https://erebus-code.org/stable/howto/installation/): package setup, environment flags, and multi-threading
- [Configuration Schema](https://erebus-code.org/stable/reference/config_schema/): complete parameter reference for TOML configuration files
- [Validation Suite](https://erebus-code.org/stable/validation/): continuum, coupled-physics, and cross-code checks against analytical and independent solvers
- [Contributing Guide](https://erebus-code.org/stable/community/contributing/): code style, tests, and architecture checks

## Contributing and Code Style

Contributions are welcome. `Erebus.jl` enforces the [BlueStyle](https://github.com/invenia/BlueStyle) code formatting convention:

1. Format code before committing:
   ```julia
   using JuliaFormatter
   format(".", BlueStyle())
   ```
2. Verify that all tests pass:
   ```bash
   julia --project=. test/runtests.jl
   ```
3. Open a pull request against `main`. Continuous Integration verifies the sharded test suite (`test`: group `all` on Julia 1.12 and group `fast` on Julia 1.13 on `ubuntu-latest` (plus group `validation` on Julia 1.13 on pushes to `main`)), MKL_jll PARDISO extension (`mkl_extension`), merged coverage (`coverage`), quick simulation on `macos-latest` (`macos-test`), documentation (`docs`), code style formatting (`format`), and dedicated checks for architecture ratchet (`check_architecture`), performance budget (`check_budget`), bitwise determinism (`check_determinism`), sharded validation records (`check_validation`), the hydrated fraction figure (`pore_heat_figure`), and test quality standards (`test-quality`).

## Community and citation

Ask questions on the [discussions page](https://github.com/orgs/FormingWorlds/discussions) or report issues on [GitHub](https://github.com/FormingWorlds/Erebus.jl/issues). If you use `Erebus.jl` in your research, cite the literature listed in the [bibliography](https://erebus-code.org/stable/reference/bibliography/).

## License

`Erebus.jl` is licensed under the Apache License 2.0. See the [LICENSE](LICENSE) file for details.
