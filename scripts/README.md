# Documentation, Validation, and Diagnostic Plotting Scripts

This directory contains plotting scripts for `Erebus.jl`: active documentation and validation figures written to `docs/src/assets/`, plus standalone diagnostic figures written to `output_files/benchmarks/`.

## Active Documentation Assets

The following scripts produce documentation figures shipped in `docs/src/assets/`:

| Asset File | Script | Summary |
|:---|:---|:---|
| `disk_temperature_multidistance_multimass.png` | `generate_disk_temperature_plots.py` | Protoplanetary disk surface temperature history over orbital radii and stellar host masses. |
| `hydrothermal_circulation_benchmark.png` | `generate_hydrothermal_benchmark.py` | 4-panel check of 2-D coupled Stokes-Darcy hydrothermal temperature, flux, and pressure fields (also writes `output_files/benchmarks/hydrothermal_circulation_benchmark.svg`). |
| `erebus_execution_pipeline_light.svg`, `erebus_execution_pipeline_dark.svg`, `erebus_planetesimal_stages_light.svg`, `erebus_planetesimal_stages_dark.svg` | `generate_architecture_figures.py` | Paired light and dark vector 10-stage execution pipeline and 4-epoch planetesimal timeline diagrams (`fwl-mpl` and `fwl-visual-language`). |
| `logo.svg`, `logo-dark.svg`, `logo-mono.svg`, `erebus_lockup_light.svg`, `erebus_lockup_dark.svg`, `favicon.ico` | `generate_erebus_logo.py` | Light, dark, and monochrome faceted planetesimal emblems, horizontal `EREBUS` wordmark lockups (`Geist-SemiBold` SVG paths), and 16/32/48 px browser favicon. |

## Validation Figure Scripts

The Python scripts in `scripts/` draw the validation figures in light and dark colours.
Most read data from a Julia script.
The figure of the hydrated fraction reads `benchmarks/records/pore_heat.toml` directly.
The scripts define their colours in a `THEMES` dictionary or import it from another script.
For example, `generate_validation_pore_heat_figures.py` imports it from `generate_validation_ice_melting_figures.py`.
To draw only the hydrated fraction, give the script an empty directory in place of the CSV files.
It writes both SVG files and lists the 5 figures it skips because their CSV files are absent.

```bash
python3 scripts/generate_validation_pore_heat_figures.py <empty_dir> docs/src/assets
```

| Documentation Asset | Data Script | Plotting Script | Validation Page |
|:---|:---|:---|:---|
| `validation_conduction_steady_light.svg`, `validation_conduction_steady_dark.svg`, `validation_conduction_transient_light.svg`, `validation_conduction_transient_dark.svg`, `validation_conduction_bands_light.svg`, `validation_conduction_bands_dark.svg` | `export_validation_conduction_data.jl` | `generate_validation_conduction_figures.py` | `validation/thermal_conduction.md` |
| `validation_darcy_flow_profile_light.svg`, `validation_darcy_flow_profile_dark.svg`, `validation_darcy_flow_jump_light.svg`, `validation_darcy_flow_jump_dark.svg` | `export_validation_darcy_flow_data.jl` | `generate_validation_darcy_flow_figures.py` | `validation/spherical_darcy_flow.md` |
| `validation_compaction_profile_light.svg`, `validation_compaction_profile_dark.svg` | `export_validation_compaction_data.jl` | `generate_validation_compaction_figures.py` | `validation/spherical_compaction.md` |
| `validation_pressure_diffusion_profile_light.svg`, `validation_pressure_diffusion_profile_dark.svg` | `export_validation_pressure_diffusion_data.jl` | `generate_validation_pressure_diffusion_figures.py` | `validation/spherical_pressure_diffusion.md` |
| `validation_drained_sphere_light.svg`, `validation_drained_sphere_dark.svg` | `export_validation_drained_sphere_data.jl` | `generate_validation_drained_sphere_figures.py` | `validation/drained_sphere.md` |
| `validation_momentum_profile_light.svg`, `validation_momentum_profile_dark.svg`, `validation_momentum_compaction_light.svg`, `validation_momentum_compaction_dark.svg` | `export_validation_momentum_data.jl` | `generate_validation_momentum_figures.py` | `validation/spherical_momentum.md` |
| `validation_porous_shell_depths_light.svg`, `validation_porous_shell_depths_dark.svg`, `validation_porous_shell_profiles_light.svg`, `validation_porous_shell_profiles_dark.svg`, `validation_porous_shell_table_light.svg`, `validation_porous_shell_table_dark.svg` | `export_validation_porous_shell_data.jl`, `run_validation_porous_shell_suite.jl`, `run_validation_porous_shell_table.jl` | `generate_validation_porous_shell_figures.py` | `validation/porous_shell.md` |
| `validation_melting_shell_light.svg`, `validation_melting_shell_dark.svg` | `run_validation_melting_shell.jl` | `generate_validation_melting_shell_figures.py` | `validation/melting_shell.md` |
| `validation_magma_ocean_conductivity_light.svg`, `validation_magma_ocean_conductivity_dark.svg` | `run_validation_magma_ocean_conductivity.jl` | `generate_validation_magma_ocean_conductivity_figures.py` | `validation/magma_ocean_conductivity.md` |
| `validation_rock_with_metal_no_metal_light.svg`, `validation_rock_with_metal_no_metal_dark.svg`, `validation_rock_with_metal_mixing_light.svg`, `validation_rock_with_metal_mixing_dark.svg`, `validation_rock_with_metal_chondrites_light.svg`, `validation_rock_with_metal_chondrites_dark.svg`, `validation_rock_with_metal_shares_light.svg`, `validation_rock_with_metal_shares_dark.svg`, `validation_rock_with_metal_hydration_light.svg`, `validation_rock_with_metal_hydration_dark.svg`, `validation_rock_with_metal_heat_light.svg`, `validation_rock_with_metal_heat_dark.svg`, `validation_rock_with_metal_sphere_light.svg`, `validation_rock_with_metal_sphere_dark.svg`, `validation_rock_with_metal_fall_light.svg`, `validation_rock_with_metal_fall_dark.svg` | `export_validation_rock_with_metal_data.jl`, `compare_rock_without_metal.jl` | `generate_validation_rock_with_metal_figures.py` | `validation/rock_with_metal.md` |
| `validation_pore_heat_values_light.svg`, `validation_pore_heat_values_dark.svg`, `validation_pore_heat_cycle_light.svg`, `validation_pore_heat_cycle_dark.svg`, `validation_pore_heat_sphere_light.svg`, `validation_pore_heat_sphere_dark.svg`, `validation_pore_heat_onset_light.svg`, `validation_pore_heat_onset_dark.svg`, `validation_pore_heat_reaction_light.svg`, `validation_pore_heat_reaction_dark.svg` | `export_validation_pore_heat_data.jl` | `generate_validation_pore_heat_figures.py` | `validation/pore_heat.md` |
| `validation_pore_heat_share_light.svg`, `validation_pore_heat_share_dark.svg` | `benchmarks/records/pore_heat.toml` | `generate_validation_pore_heat_figures.py` | `validation/pore_heat.md` |
| `validation_core_formation_light.svg`, `validation_core_formation_dark.svg` | `run_validation_core_formation.jl` | `generate_validation_core_formation_figures.py` | `validation/core_formation.md` |
| `validation_ice_hydration_light.svg`, `validation_ice_hydration_dark.svg` | `run_validation_ice_hydration.jl` | `generate_validation_ice_hydration_figures.py` | `validation/ice_hydration.md` |
| `validation_ice_melting_light.svg`, `validation_ice_melting_dark.svg` | `export_validation_ice_melting_data.jl` | `generate_validation_ice_melting_figures.py` | `validation/ice_hydration.md` |
| `validation_rock_and_ice_volume_light.svg`, `validation_rock_and_ice_volume_dark.svg` | `export_validation_rock_and_ice_volume_data.jl` | `generate_validation_rock_and_ice_volume_figures.py` | `validation/ice_hydration.md` |
| `validation_water_budget_light.svg`, `validation_water_budget_dark.svg` | `export_validation_water_budget_data.jl` | `generate_validation_water_budget_figures.py` | `validation/ice_hydration.md` |
| `validation_hydrothermal_flow_light.svg`, `validation_hydrothermal_flow_dark.svg`, `validation_hydrothermal_geometry_light.svg`, `validation_hydrothermal_geometry_dark.svg`, `validation_hydrothermal_controls_light.svg`, `validation_hydrothermal_controls_dark.svg` | `run_validation_hydrothermal_flow.jl` | `generate_validation_hydrothermal_flow_figures.py` | `validation/hydrothermal_flow.md` |
| `validation_boiling_light.svg`, `validation_boiling_dark.svg` | `export_validation_boiling_data.jl` | `generate_validation_boiling_figures.py` | `validation/hydrothermal_flow.md` |
| `validation_volatile_transport_light.svg`, `validation_volatile_transport_dark.svg`, `validation_volatile_dichotomy_light.svg`, `validation_volatile_dichotomy_dark.svg` | `run_validation_volatile_transport.jl` | `generate_validation_volatile_transport_figures.py` | `validation/volatile_transport.md` |
| `validation_accretion_cold_lid_light.svg`, `validation_accretion_cold_lid_dark.svg`, `validation_accretion_regimes_light.svg`, `validation_accretion_regimes_dark.svg` | `run_validation_accretion_telescoping.jl` | `generate_validation_accretion_telescoping_figures.py` | `validation/accretion_telescoping.md` |
| `validation_i2elvis_crosscode_profiles_light.svg`, `validation_i2elvis_crosscode_profiles_dark.svg`, `validation_i2elvis_crosscode_regimes_light.svg`, `validation_i2elvis_crosscode_regimes_dark.svg` | `run_validation_i2elvis_crosscode.jl` | `generate_validation_i2elvis_crosscode_figures.py` | `validation/i2elvis_crosscode.md` |
| `validation_sphere_l16_3d_geometry_light.svg`, `validation_sphere_l16_3d_geometry_dark.svg`, `validation_sphere_l16_3d_regimes_light.svg`, `validation_sphere_l16_3d_regimes_dark.svg` | `run_validation_sphere_l16_3d.jl` | `generate_validation_sphere_l16_3d_figures.py` | `validation/sphere_l16_3d.md` |
| `validation_aqueous_isotopes_hypotheses_light.svg`, `validation_aqueous_isotopes_hypotheses_dark.svg`, `validation_aqueous_isotopes_2d_light.svg`, `validation_aqueous_isotopes_2d_dark.svg` | `../tools/export_validation_aqueous_isotopes.jl` | `generate_validation_aqueous_isotopes_figures.py` | `validation/aqueous_isotopes.md` |
| `validation_yield_fracture_face_light.svg`, `validation_yield_fracture_face_dark.svg`, `validation_yield_fracture_node_light.svg`, `validation_yield_fracture_node_dark.svg`, `validation_yield_fracture_column_light.svg`, `validation_yield_fracture_column_dark.svg` | `export_validation_yield_fracture_data.jl` | `generate_validation_yield_fracture_figures.py` | `validation/yield_fracture_solve.md` |

To regenerate a validation figure pair from a run directory `<run_dir>`:

```bash
julia --project=. scripts/run_validation_core_formation.jl <run_dir>
python3 scripts/generate_validation_core_formation_figures.py <run_dir> docs/src/assets
```

## Standalone Diagnostic Scripts

Standalone constitutive and sweep scripts write diagnostic figures to `output_files/benchmarks/`. Set `EREBUS_BENCH_OUTDIR` to override the output directory. Run `./scripts/replot_all_benchmarks.sh` to rebuild the 10 self-contained constitutive plots (rows 1 to 10 below; the remaining 4 rows take simulation run directories):

| Script | Diagnostic Output (`output_files/benchmarks/`) | Summary |
|:---|:---|:---|
| `generate_hcns_solubility_benchmark.py` | `hcns_solubility_benchmark.png` | 4-panel multi-volatile solubility suite for H₂O, H₂, CO, CO₂, CH₄, N₂, S, graphite saturation, and SCSS ceilings. |
| `generate_volatile_solubility_benchmark.py` | `volatile_solubility_benchmark.png` | 4-panel diagnostic figure for water solubility, IW buffer oxygen fugacity, nitrogen uptake, and organic breakdown. |
| `generate_hydrofracture_venting_benchmark.py` | `hydrofracture_venting_benchmark.png` | 4-panel check for cold ice sealing, phase-space regime bounds, saw-tooth overpressure cycles, and episodic mass fluxes. |
| `generate_cold_venting_benchmark.py` | `cold_surface_venting_benchmark.png` | Multi-panel check for cold lid hydrofracture and episodic venting dynamics. |
| `generate_jeans_escape_benchmark.py` | `jeans_escape_benchmark.png` | 4-panel diagnostic check for thermal Jeans parameter, effusion damping, loss timescale, and volatile budgets over body sizes. |
| `generate_terzaghi_benchmark.py` | `terzaghi_benchmark.png`, `terzaghi_benchmark.svg` | Analytical 1-D Fourier series pore-pressure profile compared with numerical Stokes-Darcy profiles and pointwise relative error. |
| `generate_poroelastic_benchmark.py` | `poroelastic_verification.png`, `poroelastic_verification.svg` | Poroelastic constitutive limits for Biot-Willis coupling ($K_{\mathrm{BW}}$) and Skempton coefficient ($B$). |
| `generate_buoyancy_benchmark.py` | `darcy_buoyancy_verification.png`, `darcy_buoyancy_verification.svg` | Check of two-phase buoyancy coupling and Darcy fluid velocity scaling. |
| `generate_viscosity_benchmark.py` | `fluid_viscosity_temperature.png`, `fluid_viscosity_temperature.svg` | Temperature-dependent dynamic water viscosity law and physical limits. |
| `generate_hydrofracture_benchmark.py` | `hydrofracture_verification.png`, `hydrofracture_verification.svg` | Non-linear tensile overpressure hydrofracture permeability jump and upper cap. |
| `generate_volatile_retention_benchmark.py` | `volatile_retention_benchmark.png` | Volatile retention floor in nominally anhydrous minerals and hydrothermal venting drainage. |
| `compare_grid_convergence.py` | `hydrothermal_grid_convergence.png` | Numerical grid convergence check across four mesh sizes ($16\times 16$ to $128\times 128$). |
| `compare_porosity_sweep.py` | `hydrothermal_porosity_sweep.png` | Hydrothermal flow regime changes over initial matrix porosity values. |
| `plot_reaction_benchmark.py`, `render_movie_frames.py` | `hydrothermal_reaction_128.png`, `<out_name>.mp4`, `<out_name>.gif` | Serpentine reaction summary plots (`export_reaction_data.jl`) and hydrothermal reaction movies (`export_movie_frames.jl`). |

## Comparing Two Runs

`compare_time_steps.jl` compares 2 runs from their `telemetry.csv` files over their common time, for example a run and its repeat with half the time step. Both files need a row for each time step (`output.telemetrystep = 1`). It prints the mean time steps, the largest differences in temperature and porosity, and the difference in mean temperature per time and per step length:

```bash
julia scripts/compare_time_steps.jl <long step>/telemetry.csv <short step>/telemetry.csv [end time in Ma]
```

## Running Architecture Figures

To run `generate_architecture_figures.py`, install the Forming Worlds styling packages (tested at commits `b147dd1` and `1149c0e`):

```bash
pip install git+https://github.com/FormingWorlds/fwl-mpl.git@b147dd1 git+https://github.com/FormingWorlds/fwl-visual-language.git@1149c0e
python3 scripts/generate_architecture_figures.py
```

## Running Logo Generation

To rebuild the vector emblems, horizontal lockups, and `favicon.ico`, install `fonttools`, `brotli`, `Pillow`, and the `rsvg-convert` CLI (`librsvg`):

```bash
pip install fonttools brotli Pillow
python3 scripts/generate_erebus_logo.py
```
