# Contributing Guide

Contributions to `Erebus.jl` are welcome. This guide outlines development practices, test verification, and code style standards.

---

## Development Workflow

1. **Fork or Branch**:
   Create a dedicated feature branch for your changes:
   ```bash
   git checkout -b feature/my-enhancement
   ```

2. **Environment Setup**:
   Ensure dependencies are instantiated:
   ```bash
   julia --project=. -e 'using Pkg; Pkg.instantiate()'
   ```

3. **Code Style**:
   - Follow the [BlueStyle](https://github.com/invenia/BlueStyle) code formatting convention.
   - Format code using `JuliaFormatter.jl` before submitting:
     ```julia
     using JuliaFormatter
     format(".", BlueStyle())
     ```
   - Continuous Integration automatically validates BlueStyle formatting on every pull request.
   - Use `DocStringExtensions` for docstrings with `$(SIGNATURES)` and `$(FIELDS)`.
   - Prefer type annotations and `StaticArrays` for performance-critical inner loops.


4. **Testing**:
   Run the test suite before submitting:
   ```bash
   julia --project=. -e 'using Pkg; Pkg.test()'
   ```
   All tests across `Geometry`, `Physics`, `Particles`, `Numerics`, `Config`, `Simulation`, and `Integration` must pass.

5. **Pull Requests**:
   Submit your pull request against the `main` branch with a concise description of what changed, why, and how it was verified.

---

## Testing Standards and Quality Gates

Erebus enforces automated quality ratchets across code structure, test quality, configuration schema, and numerical regressions.

### Test Execution Groups

The test suite divides into groups using the `EREBUS_TEST_GROUP` environment variable (run through `Pkg.test()` so test extras such as `MPI` are active):
- `unit`: Fast unit tests, analytical verifications, and physics checks.
  ```bash
  EREBUS_TEST_GROUP=unit julia --project=. -e 'using Pkg; Pkg.test()'
  ```
- `fast`: All `unit` tests plus the fast non-validation integration tests.
  ```bash
  EREBUS_TEST_GROUP=fast julia --project=. -e 'using Pkg; Pkg.test()'
  ```
- `validation`: Full validation benchmark suites.
  ```bash
  EREBUS_TEST_GROUP=validation julia --project=. -e 'using Pkg; Pkg.test()'
  ```
- `integration`: Fast integration tests and validation benchmark suites.
  ```bash
  EREBUS_TEST_GROUP=integration julia --project=. -e 'using Pkg; Pkg.test()'
  ```
- `all`: Executes every unit and integration file (default).
  ```bash
  EREBUS_TEST_GROUP=all julia --project=. -e 'using Pkg; Pkg.test()'
  ```

To split any test group over parallel workers, set `EREBUS_TEST_SHARD="k/N"` with `1 <= k <= N` (for example `EREBUS_TEST_SHARD="1/7"`).
The shard selector in `tools/test_sharding.jl` assigns each test file to one balanced shard and keeps file order intact in each shard.
Shards with index above the file count of the chosen group finish with zero assigned files.

### Static Architecture Ratchet

The repository enforces architectural invariants with `tools/check_architecture.jl`:
- For a tracked function, the line span can exceed its baseline by at most 25 lines.
  The positional argument count cannot increase.
  A new function can span at most 400 lines and take at most 12 positional arguments.
- Global mutable collections (such as `Dict` or `Set`) at top level are forbidden.
- Random number generation requires explicit RNG passing; bare `rand()` calls outside authorized sampling routines are rejected.
Verify architecture compliance locally:
```bash
julia --project=. tools/check_architecture.jl --check
```

### Test Quality Ratchet

Test assertions must verify concrete quantitative invariants rather than trivial structural checks:
- No float comparisons with equality (`==` or `.==`). Use `isapprox` or `≈` with explicit physical tolerances.
- No weak assertions such as testing `!== nothing`, `length(x) > 0`, or bare non-negativity against zero when an analytical expectation exists.
- Leaf `@testset` blocks must contain at least 2 assertions.
Verify test quality compliance locally:
```bash
julia --project=. tools/check_test_quality.jl --check
```

### Configuration Schema Ratchet

Every field in `src/config.jl` must exist in `docs/src/reference/config_schema.md` with its type, default value, and physical description:
```bash
julia --project=. tools/check_config_schema.jl --check
```

### Mutation Testing Suite

Key physics and numerical routines in `test/test_mutation.jl` are verified against mutations:
- Stokes-Darcy continuity coupling
- Thermal diffusion direction
- Volatile solubility scaling
- Jeans kinetic escape velocity
- Metal-silicate volatile mass conservation and partition coefficients
- Surface venting drainage budgets
- Radiogenic heating lifetimes
- Marker-to-grid bilinear weight partition of unity
- Silicate melt segregation buoyancy
- Plastic yielding thresholds
Every mutant must fail its invariant check to confirm test discrimination.

### Numerical Reference Runs

Integration tests in `test/test_reference_runs.jl` verify physical solutions against baseline outputs stored in `test/data/reference_runs.json`:
- Each reference simulation checks the final state against `test/data/reference_runs.json`.
  The mass and thermal energy sums are per unit depth and include air, as does the maximum grid temperature.
  The test also checks the core radius and cumulative vented mass.
  All 3 reference cases have zero vented mass, so they cannot test a nonzero loss.
- Solutions must agree with reference baselines within a relative tolerance of 1.0e-3.
