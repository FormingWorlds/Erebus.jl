# Validation

## What this section checks

Validation means that we run the code on a case where we know the right answer from another source, and we check that the code gives that answer. The other source can be an exact mathematical solution, a second independent solver, or a published measurement.

Unit tests under `test/` check individual constitutive laws and operators in isolation.
The pages here check how the parts work together, in most cases with the complete `simulation_loop`, where a fault in any step of the time loop changes the result.

Each case on a page has the same layout:

- why the check exists, which names the fault it catches;
- what it tests, with the setup and the expected result;
- how we know the right answer, which names the source of the reference;
- why it matters, which names the model results that depend on it;
- a figure (where a figure applies), a note on how to read it, and a box with the test details.

## Pages

| Page | Part of the model | Reference |
|---|---|---|
| [Spherical Heat Conduction](thermal_conduction.md) | Heat conduction, the spherical geometry term, radiogenic heating in the time loop | Exact solution, backward-Euler series, 1-D finite-volume solver |
| [Spherical Darcy Flow](spherical_darcy_flow.md) | Darcy pressure and flux, the spherical face weights of the fluid continuity rows, a vented rate equal to the produced rate | Exact steady pressure and flux of a uniform source in a sphere and a disk, with uniform permeability and with a low-permeability core |
| [Spherical Compaction](spherical_compaction.md) | The compaction term of the solid and the fluid continuity rows, their spherical face weights, a vented rate equal to the rate that compaction squeezes out | Exact compaction-length profile of the effective pressure and the solid velocity in a sphere and a disk |
| [Spherical Pressure Diffusion](spherical_pressure_diffusion.md) | The poroelastic storage terms of the solid and the fluid continuity rows over 20 time steps, the spherical face weights of the fluid row | Backward-Euler series of pore pressure diffusion in a rigid sphere and disk with a vented surface |
| [Vents of a Drained Sphere](drained_sphere.md) | The flow resistance between cells of rock, the rule and the place of the vents, water at rest under its own weight | Exact steady pressure and vented share of a porous sphere that frees water at a uniform rate |
| [Spherical Momentum](spherical_momentum.md) | How the flow of the solid changes in a slice of a sphere: the weights on the stress, the out-of-plane stress $S_{33}$ and its hoop term, the volumetric trace of the stress, and the stored `S33`, `EII`, `SII` and heating | Exact shear flow around the centre with and without `spherical_flow`, a manufactured flow towards and away from the centre for the momentum equation of the spherical annulus, and a radial compaction flow of a compressible rock for the 3-D equations of a sphere |
| [Yielding and Fracture Solve](yield_fracture_solve.md) | The joint solve of the flow, the yield viscosity and the fracture resistance in a time step that the ordinary passes do not close | Closed-form solutions for a face with 3 flow solutions and for a yielding node, and the yield law and the fracture law at the solved state of a small grid. Coupled runs from 893 K to 910 K, which are not part of the tests, are compared with each other and miss 2 of their 4 limits |
| [Porous Shell](porous_shell.md) | The dry porosity model in the time loop: cold pressing, sintering, the porous conductivity and heat, and the depth of the porous shell | Independent 1-D finite-volume model of a sphere with the same laws, at the same time step |
| [Melting Shell](melting_shell.md) | Silicate melting with latent heat in the porous shell case: the apparent heat capacity of a marker, the centre peak temperature and the radius of the molten centre | The same 1-D model with the latent heat as an apparent heat capacity, at the same time step |
| [Magma Ocean Conductivity](magma_ocean_conductivity.md) | The larger thermal conductivity that stands for convecting melt (`melting.soft_turbulence = true`) in the melting shell case: the buffered centre peak temperature, the flat temperature profile of the convecting core, the radius where this conductivity starts to rise, and runs with wrong exponents | The same 1-D model with regularized soft-turbulence conductivity, at the same time step |
| [Rock With Metal](rock_with_metal.md) | Rock of silicate, metal and pores: the shares and the weight, the mixing rule of the conductivity, water that only the silicate binds, decay heat of each part, metal that melts, a heated sphere, and metal that sinks | Sums over the parts by hand, published numerical solutions and calculations for chondrites, and a 1-D finite-volume model of a sphere |
| [Core Formation](core_formation.md) | Metal melting and core formation in a porous planetesimal: liquid metal flows through solid rock (modified Kozeny-Carman permeability) or rains out as droplets in a magma ocean; the metal latent heat, the $^{26}$Al that moves to the mantle, the core growth time, and runs with a wrong setting | Standalone 1-D spherical finite-volume model with the same porosity, melting, conductivity and segregation laws (percolation and droplet settling), at the same time step, plus closed-form single-step fluxes |
| [Ice and Water in the Pores](pore_heat.md) | The option for measured heat values of the ice and water in the pores: the values, the heat of a closed box that warms and cools, an icy sphere that melts, the onset of flow, and an icy sphere whose rock binds water | Values of the IAPWS standards, the exact heat of the box, the threshold of [Lapwood (1948)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport), 2 explicit models of a sphere with 1 dimension and a C implementation of the reacting sphere |
| [Ice, Hydration, and Dehydration](ice_hydration.md) | Pore-ice melting at $273$ K, liquid-water-dependent exothermic silicate hydration, univariant serpentine dehydration near $773$ K, $^{26}$Al anhydrous-volume scaling, 3-D water and silicate mass balance, the water budget of a heated body with vents, a melting front with the heat balance of its ice, the volume of drying rock, and the ice that vents leave | Standalone 1-D spherical finite-volume model with the same ice-fusion, reaction, and effective-medium conductivity laws, at the same time step, closed-form 0-D parcel integrals, an exact 3-zone solution of the melting front, and closed-form solutions for the volume of drying rock and for the ice in drained rock |
| [Hydrothermal Convection and Spherical Cell Flow](hydrothermal_flow.md) | Buoyancy-driven Darcy pore-water convection, spherical weights on fluid continuity and heat advection, $^{26}$Al permeability sweep across $10^{-13}$ m$^2$, geometry comparison, subgrid conductivity, and the boiling point and heat of boiling of water | Exact Bessel stability limits, standalone 2-D polar Boussinesq and $^{26}$Al solvers, a 1-D spherical subgrid solver, and published steam tables |
| [Volatile Transport, Partitioning, Degassing, and Escape](volatile_transport.md) | Multi-element ($\mathrm{H, C, N, S, O}$) Nernst metal-silicate partitioning, equal-volume silicate counterflow, C-H-O-N-S magma-ocean degassing with graphite saturation, sub-solidus serpentine dehydration and Darcy venting, and multispecies crossover escape | Standalone 1-D spherical magma-ocean and hydrous venting finite-volume models with the same partitioning, solubility, reaction, and escape laws, plus closed-form 0-D Nernst, solubility, and Jeans/crossover relations |
| [Progressive Accretion and Domain Telescoping](accretion_telescoping.md) | Progressive planetesimal and embryo accretion, resolution-preserving domain telescoping, accretional impact-energy burial, primitive cold outer layer preservation, and post-accretion 5-element balance | Standalone 1-D growing-sphere finite-volume solver, [Kimura et al. (2026)](../reference/bibliography.md#Hydrothermal-Convection-and-Fluid-Transport) Stage-1 profiles, and exact accretion, impact-burial, and telescoping invariants |
| [Aqueous Geochemistry and Stable Isotopes](aqueous_isotopes.md) | Carbonate C-O-Mn/Fe hypothesis discrimination (CI closed-system cooling with CO oxidation, CM methanogenesis, primordial $\mathrm{CO}_2$-ice dilution), closed-box versus advective triple-oxygen exchange, phyllosilicate Mg drawdown, ternary Fe redox, and coupled 2-D sub-zero saline-brine JLD2 snapshot analysis | Exact atom-fraction and closed-form Rayleigh laws, standalone 400-step RK4 ODE integrator, [Bhattacharjee et al. (2025, 2026)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), [Guo and Eiler (2007)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), [Fujiya et al. (2019, 2023)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), [Yoshimura et al. (2024)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), [Grewal and Zhang (2026)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation), and [Marion (2001)](../reference/bibliography.md#Aqueous-Geochemistry-and-Stable-Isotope-Fractionation) |
| [Cross-Code Verification Against i2elvis_planet](i2elvis_crosscode.md) | Pinned 2-D cylindrical disk versus 3-D spherical conduction and Henke porous sintering, $^{26}$Al heating input equivalence, and paired 2-D comparisons against `FormingWorlds/i2elvis_planet` across dry conduction, porous sintering, silicate melting, soft turbulence, and differentiation thresholds | Analytical Bessel and spherical conductive cooling eigenvalues, standalone 1-D cylindrical and spherical finite-volume solvers, and `FormingWorlds/i2elvis_planet` (`e2c84870`) |
| [3-D Spherical Geometry and Porous Melting Regimes](sphere_l16_3d.md) | How a 3-D sphere differs from a 2-D disk in steady heating, in conductive cooling of `10` km and `50` km bodies, and on a finer grid, plus the melting class of all `10` distinct 3-D porous-planetesimal models (`Models 617` to `627`) of [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) | Exact steady parabolas ($\Delta T_{2\text{D}}/\Delta T_{3\text{D}} = 3/2$), standalone 1-D radial finite-volume solvers, and [Lichtenberg et al. (2016a)](../reference/bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) (`Table B.4` and `Fig. 11`) |

## How the results are stored

All but 3 validation pages have a table from a record in `benchmarks/records/`.
The tests for the [vents of a drained sphere](drained_sphere.md) and [rock with metal](rock_with_metal.md) calculate each reference again.
The [yield and fracture tests](yield_fracture_solve.md) use exact solutions for 2 cases and the yield and fracture laws for a third.
The coupled runs have their own records in `benchmarks/records/runs/`.

The records give the measurements, tolerances, configuration hashes and source revisions.
The check in `tools/check_doc_numbers.jl` fails if a table differs from its record.
For [ice and water in the pores](pore_heat.md), the record contains archived runs.
The test with 480 shells checks the fraction at the precision of the printed value.
The test with 33 nodes checks the target interval and the limit on a further decrease.
The document test checks the table with 1920 shells without a simulation.
The pore heat exporter only writes the tables from the archive and does not require a clean source tree.

`Pkg.test` repeats the shorter cases.
The Darcy flow, the compaction, the pressure diffusion and the momentum tests skip the finest grid and use its recorded values.
The multi-case suite records hold parameter sweeps and fine grids that take too long for continuous integration (CI).
CI checks every suite record against its configuration hash and references without running those simulations again.
`tools/check_validation.jl` runs every non-static case on every grid in its record and compares it with that record, and the CI job `check_validation` runs it on every pull request.
After an intended physics change, repeat the [archived sphere runs](pore_heat.md#All-recorded-values) before you update their record.
For records that the export tool computes, run that tool to write a new record.
The tool also writes the table on the page.
Export tools that compute new records refuse to run with uncommitted changes in `src/` or `benchmarks/`, and all of these except spherical conduction also check `tools/`.
For a record that CI computes again on every pull request, the tool also refuses to write a value that leaves its regression band (the allowed range around the recorded value), unless you pass `--accept-physics-change`.
A result outside its reference tolerance requires a registered known failure.
