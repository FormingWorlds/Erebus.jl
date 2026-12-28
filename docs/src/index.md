# Erebus.jl

`Erebus.jl` is a Julia package that simulates how porous icy and rocky planetesimals in the early Solar System warm up, circulate fluids, melt, and differentiate.
It solves temperature, pore-fluid flow, solid deformation, core formation, and H-C-N-S-O volatile chemistry in one coupled model.
A 2-D staggered grid works together with Lagrangian Marker-in-Cell particles (markers that carry material properties and move with the flow).
Radial shell weights map the 2-D cross-section to the 3-D spherical mass, heat, and element inventories of a planetesimal (see [Model Overview](explanations/model_overview.md#Geometry-Convention)).
New users can run a first model with the [Quickstart](tutorials/quickstart.md).

```@raw html
<div class="validation-fig-light">
```
![Four-epoch physical timeline of a porous planetesimal from pebble growth and pore closure to ice melting and hydrothermal flow, magma-ocean core formation, and secular cooling.](assets/erebus_planetesimal_stages_light.svg)
```@raw html
</div>
<div class="validation-fig-dark">
```
![Four-epoch physical timeline of a porous planetesimal from pebble growth and pore closure to ice melting and hydrothermal flow, magma-ocean core formation, and secular cooling.](assets/erebus_planetesimal_stages_dark.svg)
```@raw html
</div>
```

*Schematic four-epoch physical timeline of a planetesimal in `Erebus.jl`.*
*Full circular cross-sections advance from left to right in physical time, with schematic radial shell widths.*
*Epoch IV illustrates representative cooled end-state shells for chondrite, achondrite, and iron meteorite parent bodies depending on peak heating.*
*Active processes depend on settings in the `.toml` input file.*
*See [Model Overview](explanations/model_overview.md) and [Symbols and Abbreviations](reference/symbols.md) for symbol meanings.*

---

## What Erebus.jl Simulates

Early Solar System planetesimals accrete cold mixtures of silicate dust, metal, organics, and volatile ices heated mainly by short-lived $^{26}\mathrm{Al}$ and $^{60}\mathrm{Fe}$ decay.
Depending on birth time, radius, and volatile budget, one body can stay a porous chondritic aggregate, drive hydrothermal pore-water flow, or separate into a metallic core, depleted silicate mantle, and outgassed atmosphere.

| Physical Regime | Coupled Processes in `Erebus.jl` |
|:---|:---|
| **Accretion & Porosity** | Multi-stage pebble and impact mass growth, snowline freezing of H, C, N, S, P, and O ices and refractories, poroelastic compaction or dry cold pressing and hot Arrhenius sintering, and box doubling at constant grid spacing. |
| **Ice, Hydration & Hydrothermal Flow** | Enthalpy-conserving $273\;\text{K}$ pore-ice melting, buoyant Darcy pore-fluid flow, optional tensile hydrofracture permeability, reversible serpentine hydration and breakdown, subgrid Rayleigh-Darcy heat transport, and cold surface venting. |
| **Melting, Core & Outgassing** | Silicate melting with apparent heat capacity, magma-ocean disaggregation above `melting.phi_crit` with soft-turbulence convective conductivity, two-phase magma matrix squeezing, porous $\mathrm{Fe\text{-}Ni\text{-}S}$ drainage and hindered Stokes droplet rain-out, coupled H, C, N, and S metal-silicate exchange, Iron-Wüstite and graphite redox buffering, 1-D radiative atmospheres ([Guillot, 2010](reference/bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)), and hydrodynamic or Jeans escape. |
| **Cooling & Relict Observables** | Secular conductive cooling beneath porous or altered chondritic lids, packed metallic core radius and light-element budgets, retained mantle H, C, N, and S budgets, and normative troilite, schreibersite, and cohenite phases. |

---

## How to Navigate These Pages

The pages are grouped into six parts so new users can run a first model quickly, look up practical recipes, study the physics derivations, and inspect automated benchmark cases.

| Part | Purpose | Starting Pages |
|:---|:---|:---|
| **Tutorials** | Step-by-step walkthroughs of complete planetesimal runs from input setup to output plots. | [Quickstart](tutorials/quickstart.md), [2D Hydrothermal Circulation](tutorials/hydrothermal_circulation.md), [Planetesimal Differentiation](tutorials/planetesimal_differentiation.md), [Iron, FeS and the First Core](tutorials/core_and_iron_content.md), [Growth to Lunar Mass](tutorials/growth_to_lunar_mass.md) |
| **How-To Guides** | Focused guides for package setup, TOML settings, cluster jobs, parameter sweeps, and restart files. | [Installation](howto/installation.md), [Configuration (.toml)](howto/configuration.md), [Running Simulations](howto/running.md), [High-Resolution Cluster Runs](howto/high_resolution_cluster_runs.md) |
| **Explanations** | Physical and numerical derivations of the governing PDEs, staggered-grid stencils, spherical slice weights, and constitutive laws. | [Model Overview](explanations/model_overview.md), [Governing Equations](explanations/governing_equations.md), [Discretization & Numerics](explanations/discretization_numerics.md), [Porosity: Cold Pressing & Hot Sintering](explanations/porosity_sintering.md), [Redox, Partitioning & Mineralogy](explanations/redox_partitioning_mineralogy.md), [Atmospheres, Degassing & Escape](explanations/atmospheric_coupling_and_escape.md) |
| **Validation** | Reproducible test suites comparing `Erebus.jl` against closed-form analytical limits, 1-D spherical solvers, and independent 2-D/3-D codes. | [Validation Overview](validation/index.md), [Ice, Hydration & Dehydration](validation/ice_hydration.md), [Volatile Transport, Partitioning & Escape](validation/volatile_transport.md), [3-D Spherical Geometry & Porous Melting Regimes](validation/sphere_l16_3d.md) |
| **Reference** | Complete TOML parameter schema, public Julia API docstrings, symbol tables, and cited literature. | [Configuration Schema](reference/config_schema.md), [API Reference](reference/api.md), [Symbols & Abbreviations](reference/symbols.md), [Bibliography](reference/bibliography.md) |
| **Community** | Contribution workflow, coding and testing standards, and project acknowledgements. | [Contributing](community/contributing.md), [Acknowledgements](community/acknowledgements.md) |
