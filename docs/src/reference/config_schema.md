# Configuration Schema Reference

This reference documents every parameter in `Erebus.jl` configuration files (`.toml`).

---

## `[grid]`

Grid resolution and domain dimensions are configured per simulation run and constructed dynamically via `GridCoordinates(cfg.grid)`.

| Parameter | Type | Default | Units | Description | Bounds / Invariant |
|:---|:---|:---|:---|:---|:---|
| `xsize` | `Float64` | `140000.0` | m | Total horizontal domain size | $> 0$ |
| `ysize` | `Float64` | `140000.0` | m | Total vertical domain size | $> 0$ |
| `Nx` | `Int` | `33` | - | Number of basic grid points in x | $\ge 3$ |
| `Ny` | `Int` | `33` | - | Number of basic grid points in y | $\ge 3$ |
| `markers_per_cell_x` | `Int` | `4` | - | Initial markers per cell in x (`GridCoordinates` `Nxmc`); when `telescoping.buffer_markers_per_cell = 16`, new telescoping buffer cells preserve the `(markers_per_cell_x, markers_per_cell_y)` sub-cell lattice. A restart cannot change it | $\ge 2$ |
| `markers_per_cell_y` | `Int` | `4` | - | Initial markers per cell in y (`GridCoordinates` `Nymc`). A restart cannot change it | $\ge 2$ |

---

## `[geometry]`

| Parameter | Type | Default | Units | Description | Bounds / Invariant |
|:---|:---|:---|:---|:---|:---|
| `rplanet` | `Float64` | `50000.0` | m | Outer radius of the planetesimal | $> 0$ |
| `rcrust` | `Float64` | `50000.0` | m | Boundary radius between core/mantle and crust | $\in (0, \text{rplanet}]$ |
| `xcenter` | `Float64` | `70000.0` | m | Horizontal position of planetesimal center | $\in [0, \text{xsize}]$ |
| `ycenter` | `Float64` | `70000.0` | m | Vertical position of planetesimal center | $\in [0, \text{ysize}]$ |
| `psurface` | `Float64` | `1.0e+3` | Pa | Surface pressure anchor for Pt and Pf along perimeter boundaries | $\ge 0$ |
| `spherical_metric` | `Bool` | `true` | - | Enable 3D spherical geometric metric heat source term in 2D Cartesian solver | `true` / `false` |
| `spherical_flow` | `Bool` | `true` | - | Weight the flow equations with the spherical out-of-plane width $w = 2r$, where $r$ [m] is distance from the centre; takes the value of `spherical_metric` unless set. Each face flux of the solid and fluid continuity rows is multiplied by $m_F = w_F / w_P$, the width at the face over the cell weight (flux form of the spherical divergence). The momentum rows take the slice form with the 3-D deviatoric stress and the out-of-plane stress `S33`. The venting surface flux, compaction divergence, and pore-fluid heat advection take the same face multipliers. A restart cannot change it. See [Discretization and Numerics](../explanations/discretization_numerics.md#Spherical-Face-Weights-in-the-Continuity-Rows) | `true` / `false`; `true` requires `spherical_metric = true`, `solver.hydromech_solver = :direct`, `mpi.enable = false` |
| `metric_regularization_cells` | `Float64` | `0.5` | grid units | Regularization radius at center $r \to 0$ in units of grid cell spacing $\Delta$ | $> 0$ |
| `gravity_mode` | `Symbol` | `:enclosed_mass` | - | Self-gravity solver mode: `:poisson2d` (2D Cartesian Poisson) or `:enclosed_mass` (3D spherical enclosed mass) | `:poisson2d`, `:enclosed_mass` |
| `gravity_nr_factor` | `Int` | `4` | - | Number of radial bins per grid dimension ($N_r = \text{gravity\_nr\_factor} \times N_x$) for `:enclosed_mass` solver | $\ge 1$ |

---

## `[time]`

> [!NOTE]
> `TimeConfig` defines `yearlength = 31557600.0` s (Julian year: $365.25 \times 86400\text{ s}$). Simulation time parameters (`dt_initial`, `dt_longest`, `start_time`, `endtime`) are specified in years [yr] in configuration files. Default `start_time = 2.25e6` yr ($2.25\text{ Ma}$) and `endtime = 15.0e6` yr ($15.0\text{ Ma}$) reflect canonical CAI formation timing in the early Solar System.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `dt_initial` | `Float64` | `3168.80878` | yr | Initial computational timestep (~$10^{11}\text{ s}$) | $> 0$ |
| `dt_longest` | `Float64` | `3168.80878` | yr | Maximum allowed computational timestep (~$10^{11}\text{ s}$); gives a warning above the step bound of the [spherical heat term](../explanations/governing_equations.md#Spherical-Conduction-Metric-and-Surface-Radiation) | $\ge \text{dt\_initial}$ |
| `dtcoefdn` | `Float64` | `0.5` | - | Factor to reduce timestep on non-convergence | $\in (0, 1)$ |
| `dtcoefup` | `Float64` | `1.2` | - | Factor to increase timestep on convergence | $> 1$ |
| `dtstep` | `Int` | `200` | - | Steps between increasing timestep | $\ge 1$ |
| `dxymax` | `Float64` | `0.05` | grid units | Maximum solid (marker) displacement per timestep | $\in (0, 1]$ |
| `dxymax_fluid` | `Float64` | `0.15` | grid units | Maximum pore fluid displacement per timestep; not used with `porosity.model = henke2012`, where the step takes `dxymax` | $\in (0, 1]$ |
| `dxymax_air` | `Float64` | `0.0` | grid units | Maximum solid displacement per timestep on pure sticky-air faces outside the 1-cell-dilated rock halo `rock_halo_p` (`0.0` uses `dxymax`), where pore-fluid displacement is bounded by $\max(\text{dxymax\_fluid}, \text{dxymax\_air})$. Can change on a restart | `0.0` or $\in [\text{dxymax}, 0.5]$ |
| `vpratio` | `Float64` | `0.333333333333` | - | Velocity weighting parameter | $\in [0, 1]$ |
| `DTmax` | `Float64` | `20.0` | K | Maximum allowed temperature change per step; gives a warning above 20 K together with `geometry.spherical_metric` and one of: a surface with sticky air, `melting.soft_turbulence`, `hydrothermal.active` | $> 0$ |
| `yearlength` | `Float64` | `31557600.0` | s | Length of one Julian year ($365.25 \times 86400\text{ s}$) | $> 0$ |
| `start_time` | `Float64` | `2.25e+6` | yr | Simulation start time after CAIs (2.25 Ma) | $\ge 0$ |
| `endtime` | `Float64` | `15.0e+6` | yr | Total simulation end time (15 Ma) | $> \text{start\_time}$ |
| `start_step` | `Int` | `1` | - | Initial timestep counter index | $\ge 1$ |
| `n_steps` | `Int` | `10` | - | Total number of computational timesteps | $\ge 1$ |

---

```@raw html
<a id="solver"></a>
```
## `[solver]`

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `dsubgridt` | `Float64` | `1.0` | - | Subgrid thermal diffusion scaling factor | $\ge 0$ |
| `dsubgrids` | `Float64` | `0.0` | - | Subgrid stress diffusion scaling factor | $\ge 0$ |
| `randomize_composition` | `Bool` | `true` | - | Multiply each rock marker's initial porosity and wet silicate molar fraction by a random factor in `[0.5, 1.5]` (porosity is always clamped to `[poroelasticity.phimin, poroelasticity.phimax]` and wet fraction to `[0, 1]`); set `false` for spatially uniform composition while keeping random sub-cell marker positions | `true` / `false` |
| `max_plastic_iterations` | `Int` | `10000` | - | Maximum plastic yielding iterations | $\ge 1$ |
| `max_thermochemical_iterations` | `Int` | `50` | - | Maximum outer thermochemical and phase-change passes per step attempt before snapshot restore and timestep halving (warns below `3` when `reaction.active = true` or below `2` when `ice_latent_heat = true` with pore water) | $\ge 1$ |
| `max_dt_reductions` | `Int` | `5` | - | Maximum timestep reductions on plastic or thermochemical non-convergence | $\ge 1$ |
| `yerrmax` | `Float64` | `100.0` | Pa | Plastic yielding tolerance: RMS of $\sigma_{\text{II}} - \sigma_{\text{yield}}$ over yielding nodes | $(0, 10^6]$ |
| `plastic_cycle_window` | `Int` | `10` | - | Minimum passes of a periodic plastic loop state (viscosity, yield flags, Darcy resistances, adaptive trust radii and damping weights when the coupled hydrofracture loop runs, velocities, pressures, Darcy fluxes, residual, time step; period 1 to 10, relative tolerance $10^{-9}$ per value, at least 3 repetitions of the period) that end the plastic loop as not converged; 0 disables; the cycle record keeps $\max(w, 30) + 11$ state copies | $0$ or $4$ to $100$ |
| `anderson_depth` | `Int` | `5` | - | Number of previous passes in the Type-II Anderson acceleration of the non-hydrofracture plastic loop (pressures and yield viscosity ratio when hydrofracturing is off or no pore water is present); when hydrofracturing is active with pore water, any value above 0 activates per-component adaptive sign-flip trust-radius log-relaxation on coupled viscosity and Darcy resistance; 0 gives plain Picard passes; runs as 0 when `poroelasticity.theta_frac` is below 1 | $0$ to $20$ |
| `plastic_stall_passes` | `Int` | `1000` | - | Passes without a new minimum of the plastic convergence merit (yield residual, or the maximum of normalized yield and log-resistance residuals when hydrofracturing is active with pore water; relative improvement $10^{-12}$) that end the accelerated or adaptive coupled plastic loop as not converged; used when `anderson_depth` is above 0 and `poroelasticity.theta_frac` equals 1 | $\geq 10$ |
| `joint_spread_starts` | `Int` | `8` | - | Largest number of further starts of the joint solve of flow, yield viscosity and fracture resistance. They are passes spread about evenly over all passes since the last change of the time step. The solve tries them from new to old after the best, the last and the oldest recent pass have failed. `0` switches them off. The store keeps at most twice as many state copies. Can change on a restart | $0$ to $50$ |
| `etawt` | `Float64` | `0.0` | - | Viscosity relaxation weight | $\in [0, 1)$ |
| `dphimax` | `Float64` | `0.1` | - | Maximum porosity change ratio per step | $> 0$ |
| `seed` | `Int` | `42` | - | Random seed for marker initialization | $\ge 0$ |
| `use_pardiso` | `Bool` | `false` | - | Unsupported setting; keep `false` and select Intel oneMKL PARDISO via `direct_solver` | `false` |
| `direct_solver` | `String` / `Symbol` | `"umfpack"` | - | Direct sparse linear solver for the Stokes-Darcy and thermal systems: `"umfpack"` uses SuiteSparse UMFPACK on 1 thread; `"mkl_pardiso"` uses 64-bit Intel oneMKL PARDISO and requires `MKL_jll` loaded (otherwise `init_simulation` throws an `ArgumentError`); `"auto"` selects `"mkl_pardiso"` when `MKL_jll` is loaded and available, otherwise `"umfpack"`, and logs the choice at initialization. Can change on a restart. See [High-Resolution Cluster Runs](../howto/high_resolution_cluster_runs.md) | `"umfpack"`, `"mkl_pardiso"`, `"auto"` |
| `pardiso_nthreads` | `Int` | `0` | - | OpenMP thread count for the Intel oneMKL PARDISO domain (`0` uses `Threads.nthreads()`). Can change on a restart | $\ge 0$ |
| `pardiso_max_refine` | `Int` | `20` | - | Maximum iterative refinement steps per Intel oneMKL PARDISO solve (`iparm[8]`). Can change on a restart | $0$ to $30$ |
| `experimental` | `Bool` | `false` | - | Enable experimental solver modules (`iterative`, `matrix_free`; those solvers also require `geometry.spherical_flow = false`) | `true` / `false` |
| `etaphikoef` | `Float64` | `1.0` | - | Bulk viscosity scaling factor | $> 0$ |
| `etamin` | `Float64` | `1.0e+12` | Pa s | Lower shear viscosity cutoff | $> 0$ |
| `etamax` | `Float64` | `1.0e+23` | Pa s | Upper shear viscosity cutoff | $\ge \text{etamin}$ |
| `hydromech_solver` | `String` / `Symbol` | `"direct"` | - | Hydromechanical linear solver module; `porosity.model = henke2012` and `geometry.spherical_flow = true` require `"direct"`, while `"iterative"` and `"matrix_free"` require `geometry.spherical_flow = false` | `"direct"`, `"iterative"`, `"matrix_free"` |
| `krylov_method` | `String` / `Symbol` | `"fgmres"` | - | Krylov iterative solver method | `"fgmres"`, `"gmres"`, `"bicgstab"` |
| `krylov_rtol` | `Float64` | `1.0e-6` | - | Relative convergence tolerance for Krylov iterations | $> 0$ |
| `krylov_atol` | `Float64` | `1.0e-10` | - | Absolute convergence tolerance for Krylov iterations | $\ge 0$ |
| `krylov_maxiter` | `Int` | `200` | - | Maximum Krylov iterations per hydromechanical step | $\ge 1$ |
| `krylov_restart` | `Int` | `50` | - | Subspace restart dimension for GMRES and FGMRES | $\ge 1$ |
| `darcy_elimination` | `Bool` | `false` | - | Analytical condensation of Darcy fluxes to 4 DOFs per node | `true` / `false` |
| `preconditioner` | `String` / `Symbol` | `"block_schur"` | - | Preconditioner for iterative hydromechanical solve | `"block_schur"`, `"diagonal"`, `"multigrid"`, `"none"` |
| `mg_levels` | `Int` | `4` | - | Number of geometric multigrid levels | $\ge 1$ |
| `mg_pre_smooth` | `Int` | `2` | - | Pre-smoothing relaxation sweeps per level | $\ge 1$ |
| `mg_post_smooth` | `Int` | `2` | - | Post-smoothing relaxation sweeps per level | $\ge 1$ |
| `mg_smoother` | `String` / `Symbol` | `"damped_jacobi"` | - | Multigrid relaxation smoother method | `"damped_jacobi"`, `"redblack_gauss_seidel"` |
| `mg_omega` | `Float64` | `0.67` | - | Relaxation damping parameter $\omega$ | $\in (0, 1]$ |
| `p2m_mode` | `String` / `Symbol` | `"tiled"` | - | Particle-to-mesh interpolation mode | `"tiled"`, `"buffered"` |
| `tile_size` | `Int` | `4` | - | Tile dimension for tiled particle-to-mesh interpolation | $\ge 2$ |
| `stokes_skip_active` | `Bool` | `false` | - | Allow quiescent subsolidus steps to reuse the reference Stokes-Darcy velocity, pressure, and Darcy flux fields when all 10 skip preconditions hold ([Nonlinear Iterations and Timestep Control](../explanations/nonlinear_iterations.md#Quiescent-Stokes-Darcy-Solve-Skipping)); JLD2 snapshot steps and the first step after a checkpoint restart always run a full solve. Can change on a restart | `true` / `false` |
| `stokes_skip_max_interval` | `Int` | `10` | - | Maximum consecutive steps that skip the Stokes-Darcy solve before a mandatory full solve. Can change on a restart | $\ge 1$ |
| `stokes_skip_max_disp_cells` | `Float64` | `5.0e-2` | grid units | Maximum cumulative solid displacement on rock-halo faces across a skip window, and maximum single-step pore-fluid displacement on rock-halo faces. Can change on a restart | $\in (0, 0.5]$ |
| `stokes_skip_max_vel_err_cells` | `Float64` | `2.0e-3` | grid units | Periodic full-solve velocity-drift threshold $\Delta t \max_{\text{rock}} (\lvert\Delta v_x\rvert/\Delta x, \lvert\Delta v_y\rvert/\Delta y)$; exceeding it blocks skipping for at least 2 steps. Can change on a restart | $> 0$ |
| `stokes_skip_max_ve_stress_Pa` | `Float64` | `2.5e4` | Pa | Maximum viscoelastic stress change $2 \eta_{\text{ve}} \lvert\dot{\varepsilon}_{\text{II}}\rvert$ on rock-halo P nodes during a skipped solve, with $\eta_{\text{ve}} = \eta_P G_P \Delta t / (G_P \Delta t + \eta_P)$. Can change on a restart | $> 0$ |
| `stokes_skip_max_dT_K` | `Float64` | `5.0` | K | Maximum rock-halo P node temperature change $\lvert T - T_{\text{ref}}\rvert$ since the reference full solve. Can change on a restart | $> 0$ |
| `stokes_skip_max_dlog_phi` | `Float64` | `0.05` | - | Maximum rock-halo P node logarithmic porosity drift $\lvert\ln(\phi / \phi_{\text{ref}})\rvert$ since the reference full solve. Can change on a restart | $> 0$ |
| `stokes_skip_max_dlog_eta` | `Float64` | `0.10` | - | Maximum rock-halo logarithmic shear and bulk viscosity drift ($\lvert\ln(\eta / \eta_{\text{ref}})\rvert$ and $\lvert\ln(\eta_\phi / \eta_{\phi,\text{ref}})\rvert$) since the reference full solve; with active vents also the drift $\lvert\ln(f_{\text{cell}} / f_{\text{cell,ref}})\rvert$ of the melted fraction $f_{\text{cell}}$ of the pore water in the surface cells, and a change of $f_{\text{cell}}$ from 0 or to 0 always needs a solve. Can change on a restart | $> 0$ |
| `stokes_skip_max_dphi_rxn` | `Float64` | `1.0e-4` | - | Maximum dimensionless step-integrated reaction fluid source $\Delta t \max \lvert\Delta Q_{P_f}\rvert$, solid-compaction volume source $\Delta t \max \lvert\Delta M_P\rvert$, and active surface-venting sink $\Delta t \max \lvert S_{\text{vent}}\rvert$ allowed on a skipped solve. Can change on a restart | $\ge 0$ |
| `stokes_skip_max_v_seg` | `Float64` | `1.0e-12` | m/s | Maximum previous-step metal or silicate segregation speed allowed for Stokes-Darcy skipping. Can change on a restart | $\ge 0$ |

---

```@raw html
<a id="poroelasticity"></a>
```
## `[poroelasticity]`

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `betasolid` | `Float64` | `2.5e-11` | $\text{Pa}^{-1}$ | Solid silicate matrix compressibility | $\ge 0$ |
| `betafluid` | `Float64` | `4.0e-10` | $\text{Pa}^{-1}$ | Pore fluid compressibility; not used with `porosity.model = henke2012`, which holds no pore water | $\ge 0$ |
| `phimin` | `Float64` | `1.0e-4` | - | Minimum porosity floor threshold; the water porosity of rock with `porosity.model = henke2012` | $0 < \phi_{\text{min}} < \phi_{\text{max}}$; at most `1e-3` with `porosity.model = henke2012` |
| `phimax` | `Float64` | `0.9999` | - | Maximum porosity ceiling threshold | $\phi_{\text{min}} < \phi_{\text{max}} < 1$ |
| `hydrofracture` | `Bool` | `false` | - | Enable dynamic hydrofracturing permeability enhancement | `true` / `false`; `false` with `porosity.model = henke2012` |
| `kappa_frac` | `Float64` | `1.0e+3` | - | Dimensionless hydrofracture permeability multiplier | $\ge 0$ |
| `gamma_frac` | `Float64` | `1.0` | - | Power-law exponent for overpressure scaling | $> 0$ |
| `k_frac_max` | `Float64` | `1.0e-9` | $\text{m}^2$ | Maximum fractured permeability ceiling | $> 0$ |
| `theta_frac` | `Float64` | `1.0` | - | Under-relaxation factor for effective Darcy resistance across plastic iterations; values below 1 disable Anderson acceleration and the coupled adaptive hydrofracture-plasticity loop and run plain Picard passes | $\in (0, 1]$ |
| `ramp_width` | `Float64` | `0.0` | - | Transition width $\delta$ of $C^1$ overpressure regularisation ramp | $\in [0, 1]$ |
| `rx_floor_prefactor` | `Float64` | `1.0e-5` | - | Prefactor scale for minimum Darcy resistance floor | $> 0$ |

---

```@raw html
<a id="thermodynamics"></a>
```
## `[thermodynamics]`

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `hr_al` | `Bool` | `true` | - | Enable 26Al radiogenic decay heating | `true` / `false` |
| `hr_fe` | `Bool` | `false` | - | Enable 60Fe radiogenic decay heating | `true` / `false` |
| `ratio_al` | `Float64` | `5.0e-5` | - | Initial 26Al/27Al isotope ratio at CAIs | $\in [0, 1]$ |
| `ratio_fe` | `Float64` | `1.15e-8` | - | Initial 60Fe/56Fe isotope ratio at CAIs | $\in [0, 1]$ |
| `E_al` | `Float64` | `5.0470e-13` | J | Decay energy per 26Al atom | $> 0$ |
| `f_al` | `Float64` | `1.9e+23` | atoms/kg | Abundance of 27Al atoms per unit mass | $> 0$ |
| `t_half_al` | `Float64` | `2.2614e+13` | s | 26Al half-life (717,000 yr) | $> 0$ |
| `E_fe` | `Float64` | `4.34e-13` | J | Decay energy per 60Fe atom | $> 0$ |
| `f_fe` | `Float64` | `1.957e+24` | atoms/kg | Abundance of 56Fe atoms per unit mass | $> 0$ |
| `t_half_fe` | `Float64` | `8.2635e+13` | s | 60Fe half-life (2.62 Myr) | $> 0$ |
| `tmsolidphase` | `Float64` | `1400.0` | K | Silicate rock solidus temperature | $> \text{tmfluidphase}$ |
| `tmfluidphase` | `Float64` | `273.0` | K | Pure-water ice melting temperature (`T_melt_eff` equals `tmfluidphase` when `brine_freezing_active = false`, or the saline-brine liquidus when `true`) | $> 0$ |
| `brine_freezing_active` | `Bool` | `false` | - | Enable saline-brine liquidus freezing-point depression across pore-ice fusion, pore-fluid ice/liquid viscosity step, Darcy dry-water resistance, silicate hydration, and surface venting ice sealing (transport properties and fusion latent heat above `T_melt_eff` keep pure-water values; see [Saline-Brine Freezing-Point Depression](../explanations/hydration_and_hydrothermal.md#Saline-Brine-Freezing-Point-Depression-and-Alkaline-Pore-Fluids)) | `true` / `false` |
| `w_salt_brine` | `Float64` | `0.0` | - | Dissolved salt mass fraction in the aqueous `H2O + salt` pore fluid when `brine_freezing_active = true` | $\in [0, 1]$ |
| `T_eutectic_brine` | `Float64` | `251.55` | K | Salt-brine eutectic temperature floor (nahcolite $\mathrm{NaHCO_3}$ + hydrohalite $\mathrm{NaCl\cdot 2H_2O}$ + ice at $-21.6\ ^\circ\text{C}$) | $> 0$; $\le \text{tmfluidphase}$ when `brine_freezing_active = true` |
| `w_eutectic_brine` | `Float64` | `0.2369` | - | Eutectic dissolved salt mass fraction in `0.127 mol/kg NaHCO3 + 5.13 mol/kg NaCl` | $\in (0, 1)$ |
| `Lᶠ` | `Float64` | `333.55e+3` | J/kg | Latent heat of melting for water ice | $> 0$ |
| `rho_ice` | `Float64` | `1000.0` | $\text{kg/m}^3$ | Frozen pore-ice density below `T_melt_eff` (sets pore-ice mass, frozen-pore heat capacity, and pore-ice molar volume in hydration; default matches liquid water for mass continuity at melting) | $> 0$ |
| `ice_latent_heat` | `Bool` | `true` | - | Enable pore-ice latent heat sink over `[T_melt_eff, T_melt_eff + dT_ice]` (where `T_melt_eff` is `effective_fluid_melting_temperature`) and require `T > T_melt_eff + dT_ice` for silicate hydration; freezing gives the same heat back, and the [markers and the grid exchange it](../explanations/hydration_and_hydrothermal.md#Heat-of-Fusion-Between-the-Markers-and-the-Grid) with the temperature (inactive with `porosity.model = :henke2012`) | `true` / `false` |
| `dT_ice` | `Float64` | `2.0` | K | Temperature width of pore-ice melting band `[T_melt_eff, T_melt_eff + dT_ice]` | $> 0$; with `ice_latent_heat = true`, $\ge 10^{-2}$ and `tmfluidphase + dT_ice < tmsolidphase` |
| `pore_properties` | `Symbol` | `:constant` | - | Conductivity and heat capacity of the ice and water in the pores: `:constant` takes `materials.kfluidm` and `materials.rhocpfluidm`; `:temperature` takes [measured values that depend on temperature](../explanations/hydration_and_hydrothermal.md#Ice-and-Water-in-the-Pores-with-Measured-Heat-Values) | `:constant` / `:temperature`; `:temperature` needs `materials.rhocpfluidm` of the rock at its default and `rho_ice` equal to `materials.rhofluidm` of the rock, and excludes `porosity.model = :henke2012` |
| `phim0` | `Float64` | `0.2` | - | Standard reference porosity | $\in (0, 1)$ |
| `thermal_buoyancy` | `Bool` | `true` | - | Enable temperature-dependent fluid thermal buoyancy in Darcy flow | `true` / `false` |
| `fluid_viscosity_mode` | `Symbol` | `:arrhenius` | - | Pore fluid viscosity calculation mode | `:arrhenius` / `:constant` |
| `fluid_viscosity_Ea` | `Float64` | `15.0e+3` | J/mol | Activation energy for fluid viscous flow | $\ge 0$ |
| `fluid_viscosity_T0` | `Float64` | `293.15` | K | Reference temperature for fluid viscosity | $> 0$ |
| `fluid_viscosity_eta0` | `Float64` | `1.0e-3` | Pa s | Reference liquid water viscosity at T0 | $> 0$ |
| `surface_radiation` | `Bool` | `false` | - | Enable linearized Stefan-Boltzmann radiative cooling boundary condition | `true` / `false` |
| `emissivity` | `Float64` | `0.9` | - | Surface thermal emissivity $\epsilon$ | $\in [0, 1]$ |
| `sigma_sb` | `Float64` | `5.670374419e-8` | $\text{W}/(\text{m}^2\cdot\text{K}^4)$ | Stefan-Boltzmann radiation constant $\sigma$ | $> 0$ |
| `surface_temperature` | `Symbol` | `:sticky_air` | - | Surface thermal boundary: `:sticky_air` lets the air markers carry the temperature of the disk, of the atmosphere or of the ambient space; `:fixed` holds the P nodes outside `geometry.rplanet` at the disk temperature, with rock-only properties inside and a cut-cell face at the planet radius (needs `disk.enabled`; refused with accretion, telescoping, venting, atmosphere and `surface_radiation`); `:insulated` is a closed box without heat loss at the surface (venting, accretion and telescoping can still change its heat; refused with `disk.enabled`, `atmosphere.active` and `surface_radiation`). A run with `:sticky_air` and none of these 3 switches stops before its first step | `:sticky_air` / `:fixed` / `:insulated` |

---

## `[materials]`

3-element vectors representing `[Index 1: Core, Index 2: Crust, Index 3: Sticky Air]`.

> [!WARNING]
> `validate_config` rejects overrides of the 8 compiled-constant arrays (`rhosolidm`, `rhofluidm`, `etasolidm`, `etasolidmm`, `etafluidm`, `etafluidmm`, `ksolidm`, `kfluidm`), because marker property assignment uses compiled constants for those fields. The remaining `[materials]` arrays are read from `SimulationConfig` at runtime and supply sticky-air properties to new buffer markers during domain telescoping.

| Parameter | Type | Default | Units | Status | Bounds | Description |
|:---|:---|:---|:---|:---|:---|:---|
| `rhosolidm` | `SVector{3}` | `[3300.0, 3300.0, 1.0]` | $\text{kg/m}^3$ | Compiled Constant | All $> 0$ | Solid matrix density |
| `rhofluidm` | `SVector{3}` | `[1000.0, 1000.0, 1.0]` | $\text{kg/m}^3$ | Compiled Constant | All $> 0$ | Pore fluid density |
| `etasolidm` | `SVector{3}` | `[1.0e19, 1.0e19, 1.0e16]` | Pa s | Compiled Constant | All $> 0$ | Solid reference shear viscosity |
| `etasolidmm` | `SVector{3}` | `[1.0e19, 1.0e19, 1.0e16]` | Pa s | Compiled Constant | All $> 0$ | Molten solid shear viscosity |
| `etafluidm` | `SVector{3}` | `[1.0e12, 1.0e12, 1.0e-3]` | Pa s | Compiled Constant | All $> 0$ | Unmelted fluid phase viscosity |
| `etafluidmm` | `SVector{3}` | `[1.0e-3, 1.0e-3, 1.0e-3]` | Pa s | Compiled Constant | All $> 0$ | Liquid water dynamic viscosity |
| `ksolidm` | `SVector{3}` | `[3.0, 3.0, 3000.0]` | $\text{W}/(\text{m}\cdot\text{K})$ | Compiled Constant | All $> 0$ | Solid thermal conductivity |
| `kfluidm` | `SVector{3}` | `[50.0, 50.0, 3000.0]` | $\text{W}/(\text{m}\cdot\text{K})$ | Compiled Constant | All $> 0$ | Fluid thermal conductivity |
| `rhocpsolidm` | `SVector{3}` | `[3.3e6, 3.3e6, 3.0e6]` | $\text{J}/(\text{m}^3\cdot\text{K})$ | Compiled Constant / Telescoping | All $> 0$ | Volumetric solid heat capacity |
| `rhocpfluidm` | `SVector{3}` | `[1.0e6, 1.0e6, 3.0e6]` | $\text{J}/(\text{m}^3\cdot\text{K})$ | Compiled Constant / Telescoping | All $> 0$ | Volumetric fluid heat capacity |
| `alphasolidm` | `SVector{3}` | `[3.0e-5, 3.0e-5, 0.0]` | $1/\text{K}$ | Compiled Constant / Telescoping | All $\ge 0$ | Solid thermal expansion |
| `alphafluidm` | `SVector{3}` | `[5.0e-5, 5.0e-5, 0.0]` | $1/\text{K}$ | Compiled Constant / Telescoping | All $\ge 0$ | Fluid thermal expansion |
| `gggsolidm` | `SVector{3}` | `[1.0e10, 1.0e10, 1.0e10]` | Pa | Compiled Constant / Telescoping | All $> 0$ | Solid shear elastic modulus |
| `frictsolidm` | `SVector{3}` | `[0.6, 0.6, 0.0]` | - | Compiled Constant / Telescoping | All $\ge 0$ | Internal friction coefficient |
| `cohessolidm` | `SVector{3}` | `[1.0e8, 1.0e8, 1.0e8]` | Pa | Compiled Constant / Telescoping | All $> 0$ | Cohesion |
| `tenssolidm` | `SVector{3}` | `[6.0e7, 6.0e7, 6.0e7]` | Pa | Compiled Constant / Telescoping | All $> 0$ | Tensile strength |
| `kphim0` | `SVector{3}` | `[1.0e-13, 1.0e-13, 1.0e-17]` | $\text{m}^2$ | Compiled Constant / Telescoping | All $> 0$; with `porosity.model = henke2012` the Darcy resistance $\eta_f / k$ at `poroelasticity.phimin` must be finite for each material | Reference permeability; with `porosity.model = henke2012` it changes no velocity, pressure or temperature |
| `tkm0` | `SVector{3}` | `[170.0, 170.0, 170.0]` | K | Compiled Constant / Telescoping | All $> 0$ | Initial temperature |
| `XWsolidm_init` | `SVector{3}` | `[0.5, 0.5, NaN]` | - | Compiled Constant / Telescoping | Rock entries (`1:2`) in `[0, 1]`; air (`3`) `NaN` or $\ge 0$ | Initial wet silicate molar fraction $X_W^s$ |

---

## `[output]`

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `output_dir` | `String` | `"output"` | - | Output directory path | Non-empty string |
| `savematstep` | `Int` | `10` | - | Checkpoint saving frequency | $\ge 1$ |
| `visstep` | `Int` | `1` | - | Visualization step cadence | $\ge 1$ |
| `restart_from` | `String` | `""` | - | Checkpoint JLD2 file path to resume simulation from | File path or empty string |
| `mode` | `Symbol` | `:snapshots` | - | Output storage mode | `:snapshots`, `:telemetry`, `:both` |
| `telemetrystep` | `Int` | `1` | - | Step cadence for telemetry record streaming | $\ge 1$ |
| `telemetry_file` | `String` | `"telemetry.csv"` | - | Filename for telemetry log output | Non-empty string; not `body.csv` or `profile.csv` in any folder |
| `save_final` | `Bool` | `true` | - | Save a checkpoint at step `time.n_steps` with `mode = "telemetry"`; a run with `snapshot_times` always saves its last state | `true` / `false` |
| `track_water_rock_ratio` | `Bool` | `false` | - | Accumulate per-marker cumulative fluid-to-solid mass-flux length `WR_flux_m` [m] for liquid porous rock markers | `true` / `false` |
| `transfer_log_mode` | `Symbol` | `:summary` | - | Granularity of `state.transfers` volatile transfer log: step-aggregated totals (`:summary`), per-marker records (`:full`), or disabled (`:none`) | `:summary`, `:full`, `:none` |
| `body_diagnostics` | `Bool` | `false` | - | Write `body.csv` (sums over the body) and `profile.csv` (radial shells) every `telemetrystep` steps and for the last step of the run, in every `mode` | `true` / `false` |
| `profile_shells` | `Int` | `20` | - | Number of radial shells of equal width in `profile.csv` | $\ge 1$ |
| `track_hydration_temperature` | `Bool` | `false` | - | Record on each rock marker the highest temperature and the temperature at which its bound water formed | `true` / `false` |
| `snapshot_times` | `Vector{Float64}` | `[]` | yr | Times since the formation of CAIs at which a snapshot is saved in addition to `savematstep`: the first state at or after each time, and the last state of the run, also with `save_final = false`; times up to `time.start_time` give none | All finite and $> 0$; needs `mode` `:snapshots` or `:both` |

---

```@raw html
<a id="disk"></a>
```
## `[disk]`

Parameters controlling protoplanetary disk ambient temperature evolution, gas dispersal, and astronomical host star scalings.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `enabled` | `Bool` | `false` | - | Enable disk ambient temperature evolution | `true` / `false` |
| `model` | `Symbol` | `:fixed` | - | Evolution model (`:fixed`, `:monotonic`, `:class1_to_class2`; `:class0_to_class2` alias) | `:fixed` / `:monotonic` / `:class1_to_class2` / `:class0_to_class2` |
| `t_ambient` | `Float64` | `170.0` | K | Constant background temperature for `:fixed` mode and ambient sink temperature when `surface_radiation = true` with `disk.enabled = false` | $> 0$ |
| `orbital_distance_au` | `Float64` | `2.5` | AU | Planetesimal heliocentric orbital distance $r$ | $> 0$ |
| `stellar_mass_msun` | `Float64` | `1.0` | $M_\odot$ | Host star mass $M_\star$ | $> 0$ |
| `t_cloud` | `Float64` | `30.0` | K | Molecular cloud background temperature floor $T_{\text{cloud}}$ | $> 0$ |
| `t_irr_1au` | `Float64` | `150.0` | K | Flared disk irradiation temperature at 1 AU for $1\,M_\odot$ | $> 0$ |
| `t_peak_1au` | `Float64` | `520.0` | K | Peak viscous dissipation temperature at 1 AU for $1\,M_\odot$ | $> 0$ |
| `t_peak_time_1au_myr` | `Float64` | `0.12` | Myr | Time of peak viscous dissipation at 1 AU for $1\,M_\odot$ | $> 0$ |
| `t_visc_0_myr` | `Float64` | `0.25` | Myr | Viscous dissipation power-law reference time $t_0$ | $> 0$ |
| `gamma` | `Float64` | `1.4` | - | Viscous dissipation power-law decay index $\gamma$ ($t > t_0$) | $> 0$ |
| `alpha` | `Float64` | `2.0` | - | Early infall heating rise power-law index $\alpha$ ($t \le t_{\text{peak}}$) | $> 0$ |
| `q_irr` | `Float64` | `0.42857142857142855` | - | Flared disk irradiation radial scaling exponent $q_{\text{irr}}$ ($3/7$) | $> 0$ |
| `q_visc` | `Float64` | `0.75` | - | Viscous dissipation radial scaling exponent $q_{\text{visc}}$ ($3/4$) | $> 0$ |
| `p_r_t` | `Float64` | `0.25` | - | Radial scaling exponent for peak heating time $p_{r,t}$ | $\ge 0$ |
| `p_m_irr` | `Float64` | `0.25` | - | Stellar mass scaling exponent for irradiation temperature $p_{M,\text{irr}}$ | $\ge 0$ |
| `p_m_visc` | `Float64` | `0.30` | - | Stellar mass scaling exponent for peak viscous temperature $p_{M,\text{visc}}$ | $\ge 0$ |
| `p_m_t` | `Float64` | `0.40` | - | Stellar mass scaling exponent for peak heating time $p_{M,t}$ | $\ge 0$ |
| `p_m_visc_decay` | `Float64` | `0.30` | - | Stellar mass scaling exponent for viscous dissipation time $p_{M,\text{visc,decay}}$ | $\ge 0$ |
| `t_dispersal_myr` | `Float64` | `3.0` | Myr | Gas disk dispersal midpoint time | $> 0$ |
| `dt_dispersal_myr` | `Float64` | `0.1` | Myr | Gas disk dispersal transition half-width | $> 0$ |
| `p_amb_disk` | `Float64` | `10.0` | Pa | Nebular gas ambient pressure before dispersal | $> 0$ |
| `p_amb_space` | `Float64` | `1.0e-4` | Pa | Interplanetary vacuum ambient pressure floor | $\ge 0$ |
| `albedo` | `Float64` | `0.06` | - | Planetesimal surface Bond albedo | $\in [0, 1)$ |
| `t_eq_custom` | `Float64` | `NaN` | K | Custom solar equilibrium surface temperature (`NaN` = use solar scaling) | `NaN` or $> 0$ |
| `dispersal_active` | `Bool` | `false` | - | Enable dynamic nebular gas dispersal pressure decay | `true` / `false` |

---

```@raw html
<a id="reaction"></a>
```
## `[reaction]`

Parameters controlling hydrothermal water-rock hydration and dehydration reactions.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `true` | - | Enable two-way hydrothermal reaction coupling | `true` / `false` |
| `hydration_active` | `Bool` | `true` | - | Enable serpentine hydration reaction pathway | `true` / `false` |
| `dehydration_active` | `Bool` | `true` | - | Enable serpentine dehydration reaction pathway | `true` / `false` |
| `fluid_overpressure_coupling` | `Bool` | `true` | - | Give the water that the reaction frees to the fluid continuity row and the volume change of the minerals to the solid row; with `false` the solid row takes the volume change of the rock with its pores, and the fluid row takes no source | `true` / `false` |
| `hydration_mode` | `Int` | `1` | - | Hydration kinetics formulation mode | `1, 2, 3, 9` |
| `dehydration_mode` | `Int` | `2` | - | Dehydration kinetics formulation mode | `1, 2, 3, 9` |
| `dtreaction_hydration` | `Float64` | `1.0e10` | s | Timescale for serpentine hydration kinetics | $> 0$ |
| `dtreaction_dehydration` | `Float64` | `1.0e8` | s | Timescale for serpentine dehydration kinetics | $> 0$ |
| `delta_H` | `Float64` | `40000.0` | J/mol | Heat of the reaction per mol of water. It also sets the dehydration temperature, `delta_H / delta_S` at zero pressure (667 K by default), so change both together. Where `delta_H_liquid` is given, `delta_H` stands for the heat with steam | $> 0$ |
| `delta_H_liquid` | `Float64` | `NaN` | J/mol | Heat of the same reaction per mol of water when the water is liquid; `NaN` means not given. `[boiling]` with a mode other than `off` needs it. A run stops at its start when it is given | `NaN`, or finite and $> 0$; below `delta_H` when `boiling.mode` is not `off` |
| `delta_S` | `Float64` | `60.0` | J/(mol K) | Entropy of reaction | $> 0$ |
| `equilibrium_mode` | `Symbol` | `:univariant` | - | Dehydration phase-boundary law (`:univariant` logistic step centred on $T_{\text{eq}}(P_f) = (\Delta H + P_f \Delta V)/\Delta S$; `:solid_solution` ideal binary solid mixing) | `:univariant`, `:solid_solution` |
| `dT_dehydration` | `Float64` | `10.0` | K | Scale of the `:univariant` dehydration step ($X_W^s$ falls from $0.98$ to $0.02$ between $T_{\text{eq}} - \Delta T_{\text{dehyd}}$ and $T_{\text{eq}} + \Delta T_{\text{dehyd}}$) | $> 0$ |
| `A_I` | `Float64` | `1.0e-11` | $\text{s}^{-1}$ | Kinetic rate pre-factor | $> 0$ |
| `b_I` | `Float64` | `2.5e-4` | $1/\text{K}$ | Temperature sensitivity coefficient | $> 0$ |
| `c_I` | `Float64` | `543.0` | K | Equilibrium temperature parameter | $> 0$ |
| `Sxo_B` | `Float64` | `2.0e-11` | $\text{s}^{-1}$ | Reaction scale pre-factor | $> 0$ |
| `Tscl_B` | `Float64` | `10.0` | K | Temperature scale factor | $> 0$ |
| `To_B` | `Float64` | `293.0` | K | Reference temperature | $> 0$ |
| `Sxo_T` | `Float64` | `2.0e-11` | $\text{s}^{-1}$ | Reaction rate pre-factor for Arrhenius mode 3 ([Travis et al., 2018](bibliography.md#Hydrothermal-Convection-and-Fluid-Transport)) | $> 0$ |
| `To_T` | `Float64` | `293.0` | K | Reference temperature for Arrhenius mode 3 | $> 0$ |
| `Ea_T` | `Float64` | `63.8e3` | J/mol | Activation energy for Arrhenius mode 3 | $\ge 0$ |
| `alpha_relaxation` | `Float64` | `0.5` | - | Reaction rate under-relaxation factor | $\in (0, 1]$ |
| `pfcoeff` | `Float64` | `0.5` | - | Fluid pressure relaxation coefficient | $\in [0, 1]$ |
| `pferrmax` | `Float64` | `1.0e5` | Pa | Maximum fluid pressure iteration residual | $> 0$ |
| `tkerrmax` | `Float64` | `1.0e-3` | K | Outer thermochemical tolerance on interior P-node temperature change and phase-enthalpy residual | $> 0$ |
| `p_cavitation` | `Float64` | `1.0e7` | Pa | Cavitation pressure limit | $> 0$ |
| `cfl_reaction` | `Float64` | `0.5` | - | CFL safety factor for reaction rate substepping | $\in (0, 1]$ |
| `dphi_reaction_max` | `Float64` | `0.01` | - | Maximum porosity change per reaction substep | $> 0$ |

---

```@raw html
<a id="boiling"></a>
```
## `[boiling]`

This section names the pressure that sets the boiling temperature of pore water ([Boiling of Pore Water](../explanations/pore_water_boiling.md)).
No run boils water: `load_config` checks the section, and a run stops at its start with an error when `mode` is not `off` or `reaction.delta_H_liquid` is given.
The following file loads, but a run from it stops:

```toml
[reaction]
delta_H = 75.0e3         # heat with steam
delta_S = 112.5          # keeps delta_H / delta_S at 667 K
delta_H_liquid = 40.0e3  # heat with liquid water

[boiling]
mode = "fixed_pressure"
pressure = 1.0e3
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `mode` | `Symbol` | `:off` | - | `off`: no boiling. `rock_pressure`: the boiling pressure is `geometry.psurface` plus the hydrostatic pressure of the body with its rock, metal, ice and water; the check takes `geometry.psurface` as its lowest value. `fixed_pressure`: the boiling pressure is `pressure` in the whole body, as in rock with open pores | `off`, `rock_pressure`, `fixed_pressure` |
| `pressure` | `Float64` | `1.0e3` | Pa | Boiling pressure in the mode `fixed_pressure`; the other modes neither use nor check it | At least the vapour pressure where the pore ice is gone (about 698.44 with the default ice settings), and below $2.2064 \times 10^7$ |

With a mode other than `off`:

- the file must give `reaction.delta_H_liquid`, positive and below `reaction.delta_H`; it has no default;
- `geometry.psurface` (default 1.0e3 Pa) must lie inside the bounds of `pressure`, in the mode `rock_pressure`;
- `porosity.model` must not be `henke2012`, whose pores hold no water.

The lower bound of the pressure is the vapour pressure where the pore ice is gone, so that water never boils before its ice has melted:

- with the defaults, ice is gone at 275 K, and the bound is 698.44 Pa;
- with `thermodynamics.dT_ice = 7.5` it is gone at 280.5 K, and 1 kPa is refused, because water boils there at 280.1 K;
- with `thermodynamics.ice_latent_heat = false` it is gone at the melting temperature, without the interval `dT_ice`;
- brine lowers the melting temperature, and with it the bound;
- where ice is gone at 273.16 K or below, the bound is the pressure of the triple point, 611.657 Pa.

The steam pressures are those of pure water, also with `thermodynamics.brine_freezing_active = true`.

---

```@raw html
<a id="melting"></a>
```
## `[melting]`

Parameters controlling silicate rock melting, latent heat buffering, and melt-weakened rheology.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable silicate rock melting and magma rheology | `true` / `false` |
| `T_solidus` | `SVector{3}` | `[1400.0, 1400.0, NaN]` | K | Material solidus temperatures | All $> 0$ or `NaN` |
| `T_liquidus` | `SVector{3}` | `[1800.0, 1800.0, NaN]` | K | Material liquidus temperatures | $> T_{\text{solidus}}$ or `NaN` |
| `L_melt` | `Float64` | `4.0e5` | J/kg | Latent heat of silicate melting | $> 0$ |
| `rho_melt` | `Float64` | `2800.0` | $\text{kg/m}^3$ | Molten silicate magma density | $> 0$ |
| `alpha_eta` | `Float64` | `28.0` | - | Melt weakening exponential coefficient | $\ge 0$ |
| `phi_crit` | `Float64` | `0.4` | - | Critical melt fraction for crystal suspension transition | $\in (0, 1)$ |
| `eta_melt` | `Float64` | `10.0` | Pa s | Dynamic viscosity of pure silicate melt | $> 0$ |
| `dpdt_clapeyron` | `Float64` | `0.0` | K/Pa | Clapeyron slope for pressure-dependent solidus and liquidus | $\ge 0$ |
| `soft_turbulence` | `Bool` | `false` | - | Enable regularized sub-grid soft turbulence thermal conductivity enhancement | `true` / `false` |
| `turb_exponent` | `Float64` | `0.333333333333` | - | Power-law exponent for viscosity ratio ($1/3$ for [Solomatov (2007)](bibliography.md#Silicate-Melting-and-Magma-Rheology), $1/2$ for boundary layer scaling) | $> 0$ |
| `eta_fluid_silicate` | `Float64` | `100.0` | Pa s | Dynamic viscosity of turbulent silicate fluid magma | $> 0$ |
| `F_turb_start` | `Float64` | `0.30` | - | Melt fraction threshold for onset of turbulent conductivity enhancement | $0 \le F_{\text{start}} < F_{\text{end}} \le 1$ |
| `F_turb_end` | `Float64` | `0.50` | - | Melt fraction threshold for fully developed turbulent conductivity | $F_{\text{start}} < F_{\text{end}} \le 1$ |
| `dT_turb_min` | `Float64` | `10.0` | K | Minimum temperature contrast scale for thermal regularization | $> 0$ |
| `T_surface_ref` | `Float64` | `300.0` | K | Reference ambient/surface temperature for contrast evaluation | $> 0$ |
| `k_turb_cutoff` | `Float64` | `1.0e+6` | W/(m K) | Upper cutoff for turbulent thermal conductivity | $> k_{\text{turb,floor}}$ |
| `k_turb_floor` | `Float64` | `1.0e-3` | W/(m K) | Lower cutoff floor for regularized thermal conductivity | $> 0$ |

---

```@raw html
<a id="magma_transport"></a>
```
## `[magma_transport]`

Parameters controlling two-phase silicate melt segregation, porous Darcy percolation, hindered crystal settling, conservative drift-flux transport, and depletion tracking.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable buoyant silicate melt segregation and magma transport | `true` / `false` |
| `k_melt_ref` | `Float64` | `1.0e-11` | $\text{m}^2$ | Reference permeability of molten silicate matrix | $> 0$ |
| `perm_exponent` | `Float64` | `3.0` | - | [McKenzie (1984)](bibliography.md#Silicate-Melting-and-Magma-Rheology) permeability power-law exponent | $> 0$ |
| `phi0` | `Float64` | `0.10` | - | Reference porosity/melt fraction scale | $\in (0, 1)$ |
| `phi_residual` | `Float64` | `0.01` | - | Residual silicate melt threshold trapped in matrix | $\ge 0$ |
| `phi_crit` | `Float64` | `0.40` | - | Rheological transition threshold between Darcy and Stokes | $\in (0, 1)$ |
| `phi_pack` | `Float64` | `1.0` | - | Maximum silicate melt packing limit | $\in (0, 1]$ |
| `eta_melt` | `Float64` | `10.0` | Pa s | Dynamic shear viscosity of liquid silicate melt | $> 0$ |
| `r_grain` | `Float64` | `1.0e-3` | m | Mean silicate crystal grain radius for Stokes settling | $> 0$ |
| `hindered_exponent` | `Float64` | `2.0` | - | [Richardson and Zaki (1954)](bibliography.md#Silicate-Melting-and-Magma-Rheology) hindered settling exponent | $\ge 0$ |
| `F_perc_end` | `Float64` | `0.35` | - | Upper limit of pure Darcy porous percolation regime | $0 \le \phi_{\text{residual}} < F_{\text{perc\_end}} \le \phi_{\text{crit}}$ |
| `F_settle_start` | `Float64` | `0.45` | - | Lower limit of pure Stokes crystal settling regime | $\phi_{\text{crit}} \le F_{\text{settle\_start}} \le \phi_{\text{pack}}$ |
| `cfl_melt` | `Float64` | `0.5` | - | Courant-Friedrichs-Lewy safety factor for segregation subcycling | $\in (0, 1]$ |
| `max_subcycles` | `Int` | `2000` | - | Maximum segregation subcycles per global timestep | $\ge 1$ |
| `segregation_heating` | `Bool` | `true` | - | Enable gravitational energy dissipation heating | `true` / `false` |
| `latent_crystallization` | `Bool` | `true` | - | Enable latent heat release upon subsolidus melt crystallization | `true` / `false` |
| `exsolution_active` | `Bool` | `true` | - | Enable decompression volatile exsolution coupling | `true` / `false` |
| `track_depletion` | `Bool` | `true` | - | Enable Lagrangian marker melt extraction and mantle depletion tracking | `true` / `false` |
| `compaction_active` | `Bool` | `false` | - | Enable [McKenzie (1984)](bibliography.md#Silicate-Melting-and-Magma-Rheology) matrix compaction and dynamic compaction pressure | `true` / `false` |
| `bulk_viscosity_ratio` | `Float64` | `1.0` | - | Ratio of matrix bulk compaction viscosity to shear viscosity | $> 0$ |
| `min_bulk_porosity` | `Float64` | `0.005` | - | Regularization porosity floor preventing singular bulk viscosity | $\in (0, \phi_{\text{crit}})$ |
| `compaction_length_min` | `Float64` | `100.0` | m | Minimum allowable compaction length scale | $> 0$ |
| `compaction_length_max` | `Float64` | `50000.0` | m | Maximum allowable compaction length scale | $\ge \delta_{c,\min}$ |
| `ponding_active` | `Bool` | `false` | - | Enable crustal magma sill ponding beneath subsolidus lid | `true` / `false` |
| `eruption_active` | `Bool` | `false` | - | Enable volcanic overpressure hydrofracture eruption | `true` / `false` |
| `tensile_strength` | `Float64` | `1.0e7` | Pa | Crustal rock tensile strength threshold for volcanic eruption | $> 0$ |
| `sensible_heat_transport` | `Bool` | `false` | - | Enable advective sensible enthalpy transport by silicate melt migration | `true` / `false` |
| `cp_melt` | `Float64` | `1200.0` | $\text{J/(kg K)}$ | Specific isobaric heat capacity of liquid silicate melt | $> 0$ |
| `sill_cooling_active` | `Bool` | `false` | - | Enable dynamic crystallization and latent heat release for ponded crustal magma sills | `true` / `false` |
| `crystallization_timescale` | `Float64` | `1.0e6` | s | Characteristic crystallization relaxation timescale (0.0 for instantaneous equilibrium) | $\ge 0$ |
| `eta_solid_floor` | `Float64` | `1.0e-3` | Pa s | Minimum solid matrix shear viscosity floor in compaction equations | $> 0$ |

---

```@raw html
<a id="venting"></a>
```
## `[venting]`

Parameters controlling planetesimal surface volatile venting, ice sealing, and hydrofracture breaching.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable surface volatile venting sink, which takes liquid pore water only ([Ice Stays in the Rock](../explanations/degassing_and_venting.md#Ice-Stays-in-the-Rock)) | `true` / `false` |
| `mode` | `Symbol` | `:darcy_sink` | - | Venting activation mode | `:darcy_sink` / `:hydrofracture_gated` |
| `k_vent` | `Float64` | `1.0e-11` | $\text{m}^2$ | Surface venting boundary permeability | $> 0$ |
| `conductance_factor` | `Float64` | `1.0` | - | Dimensionless boundary conductance multiplier | $> 0$ |
| `L_sublimation` | `Float64` | `2.83e6` | J/kg | Latent heat of ice sublimation, for the vapour pressure of ice and the latent cooling | $>$ `thermodynamics.Lᶠ` |
| `latent_cooling` | `Bool` | `true` | - | Cool the vents by the heat of evaporation of the water, `L_sublimation - Lᶠ` | `true` / `false` |
| `ice_sealing` | `Bool` | `false` | - | Enable cryogenic pore ice permeability reduction | `true` / `false` |
| `t_freeze` | `Float64` | `273.15` | K | Water freezing temperature threshold | $> 0$ |
| `dt_seal` | `Float64` | `10.0` | K | Exponential ice sealing temperature scale | $> 0$ |
| `k_seal_min_ratio` | `Float64` | `1.0e-6` | - | Minimum cryogenic permeability residual ratio | $\in (0, 1]$ |
| `species` | `Symbol` | `:H2O` | - | Primary vented volatile gas species | `:H2O`, `:H2`, `:N2`, `:NH3`, `:CO`, `:CO2`, `:CH4`, `:H2S`, `:S2`, `:SO2` |

---

```@raw html
<a id="volatiles"></a>
```
## `[volatiles]`

Parameters controlling multi-species volatile solubility in silicate melt and primordial organic devolatilization.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable multi-species volatile solubility and chemistry | `true` / `false` |
| `fO2_delta_IW` | `Float64` | `-1.0` | log10 units | Redox state relative to iron-wüstite buffer ($\Delta\text{IW}$) | $\in [-50, 50]$ |
| `water_solubility_coeff` | `Float64` | `0.40` | $\text{wt}\% / \text{MPa}^{0.5}$ | Burnham low-pressure water solubility coefficient $A_s$ | $> 0$ |
| `water_law` | `Symbol` | `:burnham_dixon` | - | Water solubility law (`:burnham_dixon`, `:sossi_peridotite`, `:basalt_dixon`, `:newcombe_lunar`) | valid symbol |
| `nitrogen_law` | `Symbol` | `:dasgupta2022` | - | Nitrogen solubility law (`:dasgupta2022`, `:libourel2003`) | valid symbol |
| `nitrogen_henry_coeff` | `Float64` | `0.0603` | ppm / bar | Henry coefficient $K_h$ for molecular $\text{N}_2$ dissolution | $> 0$ |
| `nitrogen_nitride_capacity` | `Float64` | `6.65e-7` | $\text{wt}\% / \text{bar}^{0.5}$ | Chemical nitride capacity $C_{\text{nitride}}$ | $> 0$ |
| `initial_water_wtpct` | `Float64` | `1.0` | wt% | Initial water concentration in solid silicate matrix | $\ge 0$ |
| `initial_carbon_ppm` | `Float64` | `500.0` | ppm | Initial carbon concentration in solid silicate matrix | $\ge 0$ |
| `initial_nitrogen_ppm` | `Float64` | `50.0` | ppm | Initial dissolved nitrogen concentration in solid silicate matrix | $\ge 0$ |
| `initial_sulfur_ppm` | `Float64` | `1000.0` | ppm | Initial sulfur concentration in solid silicate matrix | $\ge 0$ |
| `carbon_active` | `Bool` | `false` | - | Carbon solubility in a single marker. The simulation passes no carbon to this calculation. | `true` / `false` |
| `co_law` | `Symbol` | `:armstrong2015` | - | Carbon monoxide solubility law (`:armstrong2015`, `:yoshioka2019_morb`); both fits give the mass of dissolved carbon, converted to ppm of $\text{CO}$ | valid symbol |
| `ch4_law` | `Symbol` | `:ardia2013` | - | Methane solubility law (`:ardia2013`) | valid symbol |
| `co2_law` | `Symbol` | `:dixon1995` | - | Carbon dioxide carbonate solubility law (`:dixon1995`) | valid symbol |
| `graphite_saturation` | `Bool` | `true` | - | Enforce graphite saturation ceiling on carbon fugacities | `true` / `false` |
| `sulfur_active` | `Bool` | `false` | - | Sulfur solubility in a single marker. The simulation passes no sulfur to this calculation. | `true` / `false` |
| `sulfide_law` | `Symbol` | `:boulliung2023` | - | Sulfide solubility law (`:boulliung2023`, `:gaillard2022`) | valid symbol |
| `sulfide_melt` | `Symbol` | `:basalt` | - | Melt composition for the sulfur law (`:basalt`, `:andesite`, `:trachybasalt`). The simulation uses basalt regardless of this setting. | valid symbol |
| `include_sulfate` | `Bool` | `false` | - | Include dissolved sulfate. The simulation omits sulfate regardless of this setting. | `true` / `false` |
| `scss_active` | `Bool` | `true` | - | Limit dissolved sulfur at sulfide saturation (SCSS). The simulation ignores this setting. | `true` / `false` |
| `scss_law` | `Symbol` | `:smythe2017` | - | SCSS law (`:smythe2017`, `:oneill2002`). The simulation ignores this setting. | valid symbol |
| `speciation_active` | `Bool` | `false` | - | Enable thermodynamic chemical equilibrium speciation in pore fluid | `true` / `false` |

---

```@raw html
<a id="escape"></a>
```
## `[escape]`

Parameters controlling planetary atmospheric accumulation, kinetic Jeans escape, and surface pressure feedback.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable atmospheric inventory evolution and Jeans escape | `true` / `false` |
| `M_planet` | `Float64` | `1.309e+18` | kg | Planetesimal mass for gravitational potential | $> 0$ |
| `R_planet` | `Float64` | `50000.0` | m | Planetesimal surface radius for atmospheric surface pressure | $> 0$ |
| `T_exobase` | `Float64` | `200.0` | K | Exobase temperature for Maxwellian thermal velocity | $> 0$ |
| `R_exobase` | `Float64` | `50000.0` | m | Exobase radius for escape flux surface integration | $\ge \text{R\_planet}$ |
| `species` | `Symbol` | `:H2O` | - | Primary outgassed volatile species for kinetic escape | `:H2O`, `:H2`, `:N2`, `:NH3`, `:CO`, `:CO2`, `:CH4`, `:H2S`, `:S2`, `:SO2` |
| `multi_species` | `Bool` | `false` | - | Enable coupled 10-species atmospheric inventory and escape tracking | `true` / `false` |
| `species_list` | `Vector{Symbol}` | `[:H2O, :H2, :CO, :CO2, :CH4, :N2, :NH3, :H2S, :S2, :SO2]` | - | Volatile species tracked for multi-species escape | valid symbols |
| `gamma` | `Float64` | `1.4` | - | Atmospheric adiabatic index (ratio of specific heats) | $> 0$ |
| `hydrodynamic` | `Bool` | `true` | - | Check hydrodynamic energy-limited escape rate ceiling | `true` / `false` |
| `xuv_driven` | `Bool` | `false` | - | Enable stellar XUV photoevaporation mass loss | `true` / `false` |
| `epsilon_xuv` | `Float64` | `0.15` | - | Photoevaporation energy-limited escape efficiency | $> 0$ |
| `F_xuv_1au_sat` | `Float64` | `1.361` | $\mathrm{W}/\mathrm{m}^2$ | Saturated stellar XUV flux at 1 AU | $\ge 0$ |
| `t_sat_yr` | `Float64` | `1.0e+8` | yr | Saturated phase duration | $> 0$ |
| `beta_xuv` | `Float64` | `1.23` | - | XUV flux power-law decay exponent ([Ribas et al., 2005](bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium)) | $\ge 0$ |
| `r_xuv_ratio` | `Float64` | `1.0` | - | Effective XUV absorption radius ratio $R_{\mathrm{XUV}} / R_{\mathrm{planet}}$ | $\ge 1.0$ |
| `tidal_correction` | `Bool` | `true` | - | Enable Roche lobe / tidal gravitational barrier reduction | `true` / `false` |

---

```@raw html
<a id="atmosphere"></a>
```
## `[atmosphere]`

Parameters controlling 1D coupled proto-atmospheres, protoplanetary disk gas envelope capture and boil-off, [Guillot (2010)](bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium) semi-grey radiative equilibrium, and [Zahnle and Kasting (1986)](bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium) hydrodynamic crossover escape.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable coupled 1D atmosphere, disk gas envelope, and crossover escape | `true` / `false` |
| `mode` | `Symbol` | `:guillot` | - | Radiative transfer equilibrium mode (`:guillot`, `:grey`, `:isothermal`) | valid symbol |
| `kappa_ir_default` | `Float64` | `1.0e-2` | $\mathrm{m}^2/\mathrm{kg}$ | Default longwave specific opacity | $> 0$ |
| `opacities` | `Dict{Symbol, Float64}` | *see below* | $\mathrm{m}^2/\mathrm{kg}$ | Species-dependent infrared longwave opacities | non-negative |
| `albedo` | `Float64` | `0.20` | - | Planetary Bond albedo | $\in [0, 1)$ |
| `gamma_guillot` | `Float64` | `0.10` | - | Ratio of shortwave to longwave opacity $\kappa_{\mathrm{vis}} / \kappa_{\mathrm{ir}}$ | $> 0$ |
| `T_skin_floor` | `Float64` | `50.0` | K | Minimum allowable skin temperature floor | $> 0$ |
| `f_rec` | `Float64` | `0.10` | - | [Ormel et al. (2015)](bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium) envelope steady-state recycling fraction | $\in (0, 1]$ |
| `tau_boil` | `Float64` | `3.15576e+11` | s | Hydrodynamic envelope boil-off relaxation timescale (10 kyr) | $> 0$ |
| `crossover_active` | `Bool` | `true` | - | Enable [Zahnle and Kasting (1986)](bibliography.md#Coupled-Atmospheres,-Gas-Envelopes,-and-Radiative-Equilibrium) hydrodynamic crossover drag | `true` / `false` |

---

```@raw html
<a id="retention"></a>
```
## `[retention]`

Parameters controlling thermodynamic volatile retention floors in nominally anhydrous minerals (NAMs) and low-temperature surface venting drainage coupling.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `active` | `Bool` | `false` | - | Enable thermodynamic volatile retention floors and venting drainage (requires `[volatiles]` active = true) | `true` / `false` |
| `h2o_retention_ppm` | `Float64` | `50.0` | ppmw | Subsolidus water retention floor in nominally anhydrous minerals (NAMs) | $\ge 0$ |
| `carbon_retention_ppm` | `Float64` | `50.0` | ppmw | Subsolidus carbon retention floor in refractory graphite/matrix | $\ge 0$ |
| `nitrogen_retention_ppm` | `Float64` | `5.0` | ppmw | Subsolidus nitrogen retention floor in crystalline silicates | $\ge 0$ |
| `sulfur_retention_ppm` | `Float64` | `100.0` | ppmw | Subsolidus sulfur retention floor in refractory sulfides/matrix | $\ge 0$ |
| `T_solidus_ref` | `Float64` | `1400.0` | K | Reference solidus temperature for retention depletion | $> 0$ |
| `dT_retention` | `Float64` | `200.0` | K | Temperature scale for supersolidus retention floor decay | $> 0$ |
| `retention_law` | `Symbol` | `:nams_exponential` | - | Retention floor law (`:constant_floor`, `:linear_melt_blend`, `:nams_exponential`) | valid symbol |
| `venting_drainage_active` | `Bool` | `true` | - | Drain mobile dissolved marker volatiles during surface venting | `true` / `false` |
| `chi_vent` | `Float64` | `1.0` | - | Volatile venting extraction efficiency factor | $\in [0, 1]$ |

---

```@raw html
<a id="coreformation"></a>
```
## `[coreformation]`

Parameters controlling iron core formation, porous metal percolation, Stokes droplet settling, segregation dissipation heating, and mass conservation.

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `percolation_active` | `Bool` | `false` | - | Enable Darcy percolation of liquid Fe-FeS through solid silicate matrix | `true` / `false` |
| `settling_active` | `Bool` | `false` | - | Enable Stokes settling of liquid metal droplets in magma ocean | `true` / `false` |
| `rho_metal` | `Float64` | `5450.0` | $\text{kg/m}^3$ | Density of liquid metal (Fe-FeS) phase, with `Xfe_bulk` | $> \rho_{\text{silicate}}$ |
| `rho_metal_solid` | `Float64` | `5700.0` | $\text{kg/m}^3$ | Density of solid metal (Fe-FeS) phase, with `Xfe_bulk` | $> \rho_{\text{metal}}$ |
| `sulfur_fraction` | `Float64` | `0.31` | - | Sulfur mass fraction in Fe-FeS liquid metal phase ($w_S$), with `Xfe_bulk` | $\in [0.0, 0.40]$ |
| `metal_density_mode` | `Symbol` | `:sanloup2000` | - | Liquid metal density equation of state (`:sanloup2000`, `:morard2014`, `:constant`); `:constant` only with `Xfe_bulk` | valid symbol |
| `L_metal` | `Float64` | `2.7e5` | J/kg | Latent heat of melting for Fe-FeS eutectic mixture | $\ge 0$ |
| `eta_metal` | `Float64` | `1.0e-2` | Pa s | Dynamic viscosity of liquid metal phase | $> 0$ |
| `k_metal` | `Float64` | `30.0` | W/(m K) | Thermal conductivity of the metal, a constant; the rock mixes it with the silicate by the rule of Bruggeman | $> 0$ |
| `rhocp_metal` | `Float64` | `4.0e6` | $\text{J/(m}^3\text{ K)}$ | Volumetric heat capacity of metallic phase | $> 0$ |
| `Xfe_bulk` | `Float64` | `NaN` | - | Metal share of the rock at the start: volume of metal over the volume of metal and dry silicate, without pores and bound water (`0.20` is 30 % of the weight of the dry solid); also sets the radionuclide concentrations per phase. Not given (`NaN`): the rock takes its metal from [`[rock_mix]`](#rock_mix) | $\in [0, \phi_{\text{pack}}]$ |
| `phi_pack` | `Float64` | `0.65` | - | Maximum packing fraction of segregated core metal | $\in (0, 1]$ |
| `T_eutectic` | `Float64` | `1213.0` | K | Metallic Fe-Ni-S initial melting temperature (eutectic lowered by Ni, P, C), with `Xfe_bulk` | $> 0$ |
| `dT_metal` | `Float64` | `50.0` | K | Temperature range in which the metal melts; without `Xfe_bulk` the range of 1 melting reaction, the eutectic one or that of iron or FeS alone | $> 0$; $\le 200$ without `Xfe_bulk` |
| `k_metal_ref` | `Float64` | `1.0e-9` | $\text{m}^2$ | Reference permeability for liquid metal percolation | $> 0$ |
| `perm_exponent` | `Float64` | `3.0` | - | Power-law exponent for metal permeability function | $> 0$ |
| `phi_crit_perc` | `Float64` | `0.05` | - | Molten metal volume fraction above which metal percolates through solid silicate | $\in [0, \phi_{\text{pack}})$ |
| `phi_residual` | `Float64` | `0.02` | - | Lower bound on the molten metal left in a cell per substep. Percolation stops at `phi_crit_perc`. With settling active the bound falls to zero over $[F_{\text{settle\_start}}, F_{\text{perc\_end}}]$. | $\in [0, \phi_{\text{crit\_perc}}]$ |
| `phi0` | `Float64` | `0.1` | - | Reference porosity for liquid metal Kozeny-Carman permeability | $\in (0, 1)$ |
| `droplet_size_mode` | `Symbol` | `:capillary_mean` | - | Metal droplet diameter calculation mode (`:capillary_mean`, `:bond_mean`, `:weber_mean`, `:weber_turbulent`, `:fixed`) | valid symbol |
| `droplet_diameter_fixed` | `Float64` | `5.0e-3` | m | Fixed droplet diameter when `droplet_size_mode = :fixed` | $> 0$ |
| `droplet_radius_min` | `Float64` | `1.0e-4` | m | Minimum physical metal droplet radius clamp | $> 0$ |
| `droplet_radius_max` | `Float64` | `5.0e-2` | m | Maximum physical metal droplet radius clamp | $> r_{\text{drop},\min}$ |
| `settling_drhog_floor` | `Float64` | `1.0e-8` | $\text{N/m}^3$ | Minimum buoyant force density floor for capillary droplet size | $> 0$ |
| `g_acc_floor_settling` | `Float64` | `1.0e-5` | $\text{m/s}^2$ | Minimum gravitational acceleration floor for Stokes settling | $> 0$ |
| `v_rel_floor` | `Float64` | `1.0e-6` | m/s | Minimum relative settling velocity floor for Weber droplet size | $> 0$ |
| `sigma_metal_silicate` | `Float64` | `1.0` | N/m | Metal-silicate interfacial surface tension | $> 0$ |
| `We_crit` | `Float64` | `10.0` | - | Critical Weber number for droplet breakup | $> 0$ |
| `hindered_exponent` | `Float64` | `4.5` | - | Richardson-Zaki hindered settling power-law exponent | $\ge 0$ |
| `hadamard_rybczynski` | `Bool` | `false` | - | Enable fluid droplet internal circulation correction factor | `true` / `false` |
| `F_settle_start` | `Float64` | `0.40` | - | Silicate melt fraction where settling commences | $\in [0, 1]$ |
| `F_perc_end` | `Float64` | `0.50` | - | Silicate melt fraction where percolation terminates | $\in [F_{\text{settle\_start}}, 1]$ |
| `segregation_heating` | `Bool` | `true` | - | Enable gravitational potential energy dissipation heating (counterflow sensible-heat exchange runs independently on active steps) | `true` / `false` |
| `cfl_settling` | `Float64` | `0.5` | - | Courant-Friedrichs-Lewy stability factor for characteristic wave-speed subcycling | $\in (0, 1]$ |
| `max_subcycles` | `Int` | `2000` | - | Maximum allowed subcycles per hydrodynamic step | $\ge 1$ |

---

```@raw html
<a id="rock_mix"></a>
```
## `[rock_mix]`

The section `[rock_mix]` sets the iron, FeS and FeO of the rock at the start, in weight percent of the dry rock without water and pores.
It applies to a run with metal (60Fe heating, metal flow or metal partitioning) when `coreformation.Xfe_bulk` is not given.
Without any value the rock holds 12 wt% iron, 8 wt% FeS and 7 wt% FeO.
The metal melts by the phase diagram of iron and FeS, from 1263 K on, and the melt that flows carries its own sulfur.
The amounts and `coreformation.Xfe_bulk` exclude each other.
A run with metal and without `Xfe_bulk` takes this rock also when `[rock_mix]` is empty, so the next rules hold for it too:

- `coreformation.sulfur_fraction`, `T_eutectic`, `rho_metal` and `rho_metal_solid` keep their defaults, `metal_partition.initial_metal_s_ppm` is 0 and `accretion.Xfe_bulk_accreted` is not given, because iron and FeS set these values;
- `coreformation.dT_metal` is at most 200 K and `coreformation.metal_density_mode` is not `:constant`;
- with metal flow, the metal takes at most the share `coreformation.phi_pack` of the volume of the dry rock;
- `metal_partition.dynamic_sulfur_density`, `phase_tracking.T_eutectic` and `phase_tracking.dT_transition` keep their defaults, because the phase diagram gives the melt and its sulfur.

```toml
[rock_mix]
w_metal_iron = 12.0
w_metal_sulfide = 8.0
w_silicate_FeO = 7.0
```

| Parameter | Type | Default | Units | Description | Bounds |
|:---|:---|:---|:---|:---|:---|
| `w_metal_iron` | `Float64` | `NaN` | wt% | Free iron over the mass of the dry rock; not given: 12, with `w_metal_sulfide` | $\in [0, 100]$ |
| `w_metal_sulfide` | `Float64` | `NaN` | wt% | FeS over the mass of the dry rock; not given: 8, with `w_metal_iron` | $\in [0, 100]$ |
| `w_silicate_FeO` | `Float64` | `NaN` | wt% | FeO in the silicate over the mass of the dry rock; not given: 13 less half of the free iron, and 0 above 26 wt% iron | $\ge 0$; the 3 amounts together $\le 100$ |

---

```@raw html
<a id="metal_partition"></a>
```
## `[metal_partition]`

The `[metal_partition]` section controls thermodynamic volatile exchange between molten iron alloy and silicate melt, dynamic alloy saturation ceilings, donor-cell advective volatile transport during core segregation, and dynamic liquid metal density coupling.

```toml
[metal_partition]
active = false
model_carbon = "li2016"
model_nitrogen = "shi2022"
model_hydrogen = "tagawa2021"
model_sulfur = "boujibar2014"
D_H_const = 0.5
D_C_const = 500.0
D_N_const = 20.0
D_S_const = 200.0
silicate_nbot = 2.2
alloy_ni_wt = 0.05
non_henrian_carbon = false
dynamic_saturation_caps = true
equilibration_rate = 1.0
dynamic_sulfur_density = true
D_min = 1.0e-4
D_max = 1.0e5
initial_metal_h_ppm = 0.0
initial_metal_c_ppm = 0.0
initial_metal_n_ppm = 0.0
initial_metal_s_ppm = 0.0
core_radius_fraction = 0.5
phi_core_threshold = 0.40
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable metal-silicate volatile partitioning and core segregation transport | `true` / `false` |
| `model_carbon` | `Symbol` | `:li2016` | - | Carbon partition model parameterization | `:constant`, `:li2016`, `:chi2014`, `:blanchard2022` |
| `model_nitrogen` | `Symbol` | `:shi2022` | - | Nitrogen partition model parameterization | `:constant`, `:shi2022`, `:grewal2021`, `:grewal2019b` |
| `model_hydrogen` | `Symbol` | `:tagawa2021` | - | Hydrogen partition model parameterization | `:constant`, `:tagawa2021`, `:malavergne2019`, `:clesi2018` |
| `model_sulfur` | `Symbol` | `:boujibar2014` | - | Sulfur partition model parameterization | `:constant`, `:boujibar2014`, `:suer2017` |
| `D_H_const` | `Float64` | `0.5` | - | Constant partition coefficient for hydrogen | $\ge 0$ |
| `D_C_const` | `Float64` | `500.0` | - | Constant partition coefficient for carbon | $\ge 0$ |
| `D_N_const` | `Float64` | `20.0` | - | Constant partition coefficient for nitrogen | $\ge 0$ |
| `D_S_const` | `Float64` | `200.0` | - | Constant partition coefficient for sulfur | $\ge 0$ |
| `silicate_nbot` | `Float64` | `2.2` | - | Silicate melt non-bridging oxygens per tetrahedral cation ($\text{NBO/T}$) | $\in [0, 4]$ |
| `alloy_ni_wt` | `Float64` | `0.05` | - | Metallic alloy nickel mass fraction ($w_{\text{Ni}}$) | $\in [0, 0.60]$ |
| `non_henrian_carbon` | `Bool` | `false` | - | Apply carbon-undersaturated non-Henrian activity factor to $D_{\text{C}}$ | `true` / `false` |
| `dynamic_saturation_caps` | `Bool` | `true` | - | Evaluate dynamic alloy graphite and nitrogen solubility ceilings | `true` / `false` |
| `equilibration_rate` | `Float64` | `1.0` | - | Kinetic equilibration fraction per timestep pass ($\alpha_{\text{eq}}$) | $\in [0, 1]$ |
| `dynamic_sulfur_density` | `Bool` | `true` | - | Evaluate liquid metal density using marker sulfur mass fraction $w_S$ | `true` / `false` |
| `D_min` | `Float64` | `1.0e-4` | - | Numerical floor on partition coefficients | $> 0$ |
| `D_max` | `Float64` | `1.0e5` | - | Numerical ceiling on partition coefficients | $\ge D_{\text{min}}$ |
| `initial_metal_h_ppm` | `Float64` | `0.0` | ppmw | Initial hydrogen concentration in primordial metallic phase | $\ge 0$ |
| `initial_metal_c_ppm` | `Float64` | `0.0` | ppmw | Initial carbon concentration in primordial metallic phase | $\ge 0$ |
| `initial_metal_n_ppm` | `Float64` | `0.0` | ppmw | Initial nitrogen concentration in primordial metallic phase | $\ge 0$ |
| `initial_metal_s_ppm` | `Float64` | `0.0` | ppmw | Initial sulfur concentration in primordial metallic phase | $\ge 0$ |
| `core_radius_fraction` | `Float64` | `0.5` | - | Fractional planet radius defining central core region ($r_c / R_{\text{planet}}$) | $\in [0, 1]$ |
| `phi_core_threshold` | `Float64` | `0.40` | - | Metal volume fraction threshold for core membership | $\in [0, 1]$ |

---

```@raw html
<a id="phase_tracking"></a>
```
## `[phase_tracking]`

Normative accessory mineral tracking and meteorite diagnostic parameters configure sub-eutectic stoichiometric allocation of S, P, C, and N into solid accessory phases (troilite $\text{FeS}$, schreibersite $(\text{Fe,Ni})_3\text{P}$, cohenite $(\text{Fe,Ni})_3\text{C}$, graphite $\text{C}$, nitrides $\text{Fe}_4\text{N}/\text{CrN}/\text{TiN}$) and residual metallic matrix, as well as thermal dissolution across the eutectic transition ($T_{\text{eutectic}} \approx 1213\text{ K}$).
Enabling `[phase_tracking] active = true` requires active core formation (`[coreformation] percolation_active = true` or `settling_active = true`, or `[metal_partition] active = true`) to provide the metallic carrier phase, and enforces that `phase_tracking.T_eutectic` matches `coreformation.T_eutectic`.
With [`[rock_mix]`](#rock_mix) the metal melts by the phase diagram of iron and FeS, so both temperatures must keep their defaults, and `dT_transition` has no effect.

```toml
[phase_tracking]
active = false
T_eutectic = 1213.0
dT_transition = 50.0
bulk_P_ppm = 1000.0
schreibersite_ni_frac = 0.25
cohenite_carbide_max = 0.0667
nitride_mode = "roaldite"
track_regional_modes = true
r_core_norm = 0.5
r_mantle_norm = 0.85
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable normative accessory mineral tracking | `true` / `false` |
| `T_eutectic` | `Float64` | `1213.0` | K | Metallic Fe-FeS eutectic temperature | $> 0$ |
| `dT_transition` | `Float64` | `50.0` | K | Eutectic phase dissolution temperature interval | $> 0$ |
| `bulk_P_ppm` | `Float64` | `1000.0` | ppmw | Bulk phosphorus concentration in metallic alloy | $\ge 0$ |
| `schreibersite_ni_frac` | `Float64` | `0.25` | - | Nickel molar fraction in schreibersite $(\text{Fe,Ni})_3\text{P}$ | $\in [0, 1]$ |
| `cohenite_carbide_max` | `Float64` | `0.0667` | - | Maximum carbon mass fraction before graphite saturation | $\in (0, 1]$ |
| `nitride_mode` | `Symbol` | `:roaldite` | - | Mineral stoichiometry for accessory nitrides | `:roaldite`, `:carlsbergite`, `:osbornite` |
| `track_regional_modes` | `Bool` | `true` | - | Calculate regional modal mineral distributions and classifications | `true` / `false` |
| `r_core_norm` | `Float64` | `0.5` | - | Normalized radial boundary for planetesimal core ($r / R_{\text{planet}}$) | $\in (0, 1)$ |
| `r_mantle_norm` | `Float64` | `0.85` | - | Normalized radial boundary for planetesimal mantle ($r / R_{\text{planet}}$) | $\in (\text{r\_core\_norm}, 1]$ |

---

## `[hydrothermal]`

Subgrid hydrothermal convection parameterization models convective heat transfer enhancement in porous rock aquifers, muddy slurries, and open water oceans. It blends porous Rayleigh-Darcy scaling ($Nu_{\text{porous}} \propto Ra_m$) with free-fluid boundary layer Rayleigh scaling ($Nu_{\text{free}} \propto Ra^{1/3}$) across a cubic smoothstep porosity transition, and damps subgrid enhancement via the grid cell-Péclet number to prevent double-counting when flow is resolved on the Eulerian mesh.

```toml
[hydrothermal]
active = false
phi_start = 0.30
phi_end = 0.70
Ra_m_crit = 39.47841760435743
Ra_crit = 1100.0
c_porous = 1.0
c_free = 0.088
H_layer = 10000.0
H_layer_min = 100.0
dynamic_gravity = true
dynamic_layer_depth = true
dynamic_peclet = true
dT_min = 5.0
k_floor = 1.0e-3
k_cutoff = 1.0e6
picard_damping = 0.5
resolution_weighting = true
Pe_crit = 2.0
T_surface_ref = 273.15
gravity = 0.5
cp_fluid = 4184.0
alpha_fluid = 2.0e-4
k_fluid_ref = 0.6
rho_fluid_ref = 1000.0
mu_fluid_ref = 1.0e-3
kphi_ref = 1.0e-13
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable subgrid hydrothermal convection closure | `true` / `false` |
| `phi_start` | `Float64` | `0.30` | - | Porosity threshold for transition onset | $\in [0, \text{phi\_end})$ |
| `phi_end` | `Float64` | `0.70` | - | Porosity threshold for full free-fluid regime | $\in (\text{phi\_start}, 1]$ |
| `Ra_m_crit` | `Float64` | `39.4784` | - | Critical porous Rayleigh-Darcy number ($4\pi^2$) | $> 0$ |
| `Ra_crit` | `Float64` | `1100.0` | - | Critical free-fluid Rayleigh number | $> 0$ |
| `c_porous` | `Float64` | `1.0` | - | Porous convective Nusselt number scaling prefactor | $> 0$ |
| `c_free` | `Float64` | `0.088` | - | Boundary-layer free-fluid Nusselt number coefficient | $> 0$ |
| `H_layer` | `Float64` | `10000.0` | m | Characteristic convective layer thickness ceiling | $> 0$ |
| `H_layer_min` | `Float64` | `100.0` | m | Minimum convective layer thickness floor | $> 0, \le \text{H\_layer}$ |
| `dynamic_gravity` | `Bool` | `true` | - | Couple local radial gravity to planetesimal mass and radius | `true` / `false` |
| `dynamic_layer_depth` | `Bool` | `true` | - | Couple convective layer thickness to permeable shell boundary | `true` / `false` |
| `dynamic_peclet` | `Bool` | `true` | - | Couple resolved Darcy filtration velocity to cell-Péclet damping | `true` / `false` |
| `dT_min` | `Float64` | `5.0` | K | Temperature contrast for quadratic boundary regularization | $> 0$ |
| `k_floor` | `Float64` | `1.0e-3` | $\text{W/(m K)}$ | Minimum thermal conductivity floor | $> 0$ |
| `k_cutoff` | `Float64` | `1.0e6` | $\text{W/(m K)}$ | Maximum enhanced thermal conductivity ceiling | $> \text{k\_floor}$ |
| `picard_damping` | `Float64` | `0.5` | - | Relaxation weight $\gamma$ of the hydrothermal conductivity between accepted timesteps, $k_{\mathrm{eff}} = (1 - \gamma) k_{\mathrm{prev}} + \gamma k^\dagger$; each marker stores $k_{\mathrm{eff}} / k_{\mathrm{cond}}$ in `k_hydro_m` | $\in (0, 1]$ |
| `resolution_weighting` | `Bool` | `true` | - | Enable cell-Péclet grid-resolution damping | `true` / `false` |
| `Pe_crit` | `Float64` | `2.0` | - | Critical cell-Péclet number for resolved damping | $> 0$ |
| `T_surface_ref` | `Float64` | `273.15` | K | Surface reference temperature for convective driving scale | $> 0$ |
| `gravity` | `Float64` | `0.5` | $\text{m/s}^2$ | Bulk planetesimal gravitational acceleration | $> 0$ |
| `cp_fluid` | `Float64` | `4184.0` | $\text{J/(kg K)}$ | Fluid isobaric heat capacity | $> 0$ |
| `alpha_fluid` | `Float64` | `2.0e-4` | $1/\text{K}$ | Fluid isobaric thermal expansivity | $> 0$ |
| `k_fluid_ref` | `Float64` | `0.6` | $\text{W/(m K)}$ | Reference fluid thermal conductivity | $> 0$ |
| `rho_fluid_ref` | `Float64` | `1000.0` | $\text{kg/m}^3$ | Reference fluid density | $> 0$ |
| `mu_fluid_ref` | `Float64` | `1.0e-3` | $\text{Pa s}$ | Reference dynamic fluid viscosity | $> 0$ |
| `kphi_ref` | `Float64` | `1.0e-13` | $\text{m}^2$ | Baseline reference permeability | $> 0$ |

---

```@raw html
<a id="accretion"></a>
```
## `[accretion]`

Planetesimal accretion engine parameterization models Bondi and Hill pebble accretion rates, Safronov gravitational focusing in planetesimal collision swarms, analytical growth modes, exact 3D spherical geometric mapping, impact heating thermodynamics, protoplanetary disk snowline coupling, and radiogenic onion-shell thermal structure.

```toml
[accretion]
active = false
mode = "pebble_hill"
M_initial = 1.0e17
R_initial = 20000.0
rho_bulk = 3000.0
M_target = 1.0e20
R_target = 50000.0
t_start_myr = 0.0
t_duration_myr = 2.0
dM_dt_constant = 1.5e6
dR_dt_constant = 5.0e-10
tau_growth_myr = 0.5
h_impact = 0.5
v_inf = 0.0
cp_rock = 1000.0
phi_accreted = 0.35
Xfe_bulk_accreted = nan
w_metal_iron_accreted = nan
w_metal_sulfide_accreted = nan
w_silicate_FeO_accreted = nan
snowline_coupling = true
T_snowline_cond = 160.0
XWsolid_wet = 0.40
XWsolid_dry = 0.0
XH2O_wet_wtpct = 10.0
XH2O_dry_wtpct = 0.1
XC_accreted_ppm = 1000.0
XN_accreted_ppm = 100.0
XS_accreted_ppm = 10000.0
Sigma_peb_0 = 50.0
p_peb = 1.0
stokes_number = 0.05
alpha_turbulence = 1.0e-3
c_hill = 1.0
c_bondi = 1.0
Sigma_pl_0 = 100.0
v_disp_kms = 0.1
track_accretion_time = true
stage1_mode = "safronov"
stage2_mode = "pebble_auto"
stage3_mode = "safronov"
M_onset = nan
f_onset = 1.0
M_iso = nan
f_iso = 0.5
transition_smoothing = true
transition_width = 0.10
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable planetesimal accretion engine | `true` / `false` |
| `mode` | `Symbol` | `:pebble_hill` | - | Accretion rate model | `:constant_rate`, `:linear_radius`, `:exponential`, `:safronov`, `:pebble_bondi`, `:pebble_hill`, `:pebble_auto`, `:multistage` |
| `M_initial` | `Float64` | `1.0e17` | kg | Initial planetesimal mass | $> 0$ |
| `R_initial` | `Float64` | `20000.0` | m | Initial planetesimal seed radius | $> 0$ |
| `rho_bulk` | `Float64` | `3000.0` | $\text{kg/m}^3$ | Bulk density of accreted shell | $> 0$ |
| `M_target` | `Float64` | `1.0e20` | kg | Target cutoff mass | $\ge M_{\text{initial}}$ |
| `R_target` | `Float64` | `50000.0` | m | Target cutoff radius | $\ge R_{\text{initial}}$ and fits domain |
| `t_start_myr` | `Float64` | `0.0` | Myr | Accretion onset epoch | $\ge 0$ |
| `t_duration_myr` | `Float64` | `2.0` | Myr | Accretion duration | $> 0$ |
| `dM_dt_constant` | `Float64` | `1.5e6` | kg/s | Prescribed mass accretion rate | $> 0$ |
| `dR_dt_constant` | `Float64` | `5.0e-10` | m/s | Prescribed radius growth rate | $> 0$ |
| `tau_growth_myr` | `Float64` | `0.5` | Myr | E-folding growth timescale | $> 0$ |
| `h_impact` | `Float64` | `0.5` | - | Impact kinetic energy retention fraction | $\in [0, 1]$ |
| `v_inf` | `Float64` | `0.0` | m/s | Impactor approach velocity at infinity | $\ge 0$ |
| `cp_rock` | `Float64` | `1000.0` | $\text{J/(kg K)}$ | Rock specific heat capacity | $> 0$ |
| `phi_accreted` | `Float64` | `0.35` | - | Initial porosity of accreted rock shell | $\in [0, 1]$ |
| `Xfe_bulk_accreted` | `Float64` | `NaN` | - | Metal share of the accreted shell, counted like `Xfe_bulk`; only with `coreformation.Xfe_bulk`, then `0.10` when it is not given; radionuclide concentrations per phase come from `Xfe_bulk` | $\in [0, 1]$ |
| `w_metal_iron_accreted` | `Float64` | `NaN` | wt% | Free iron of the accreted dry rock; not given: the rock of [`[rock_mix]`](#rock_mix) | $\in [0, 100]$; with `w_metal_sulfide_accreted` |
| `w_metal_sulfide_accreted` | `Float64` | `NaN` | wt% | FeS of the accreted dry rock; not given: the rock of `[rock_mix]` | $\in [0, 100]$; with `w_metal_iron_accreted` |
| `w_silicate_FeO_accreted` | `Float64` | `NaN` | wt% | FeO of the accreted dry rock; not given: 13 less half of the free iron, and 0 above 26 wt% iron | $\ge 0$; with the 2 metal amounts; the 3 amounts together $\le 100$ |
| `snowline_coupling` | `Bool` | `true` | - | Couple accreted volatiles to disk water snowline | `true` / `false` |
| `T_snowline_cond` | `Float64` | `160.0` | K | Water condensation temperature threshold | $> 0$ |
| `XWsolid_wet` | `Float64` | `0.40` | - | Hydrated silicate fraction outside snowline | $\in [0, 1]$ |
| `XWsolid_dry` | `Float64` | `0.0` | - | Hydrated silicate fraction inside snowline | $\in [0, 1]$ |
| `XH2O_wet_wtpct` | `Float64` | `10.0` | wt% | Water mass fraction outside snowline | $\ge 0$ |
| `XH2O_dry_wtpct` | `Float64` | `0.1` | wt% | Water mass fraction inside snowline | $\ge 0$ |
| `XC_accreted_ppm` | `Float64` | `1000.0` | ppmw | Carbon abundance in accreted shell | $\ge 0$ |
| `XN_accreted_ppm` | `Float64` | `100.0` | ppmw | Nitrogen abundance in accreted shell | $\ge 0$ |
| `XS_accreted_ppm` | `Float64` | `10000.0` | ppmw | Sulfur in the accreted silicate, in addition to the sulfur in metal sulfide | $\ge 0$ |
| `Sigma_peb_0` | `Float64` | `50.0` | $\text{kg/m}^2$ | Pebble surface density at 1 AU | $\ge 0$ |
| `p_peb` | `Float64` | `1.0` | - | Pebble surface density power law exponent | - |
| `stokes_number` | `Float64` | `0.05` | - | Aerodynamic pebble Stokes number | $> 0$ |
| `alpha_turbulence` | `Float64` | `1.0e-3` | - | Dimensionless Shakura-Sunyaev turbulence | $> 0$ |
| `c_hill` | `Float64` | `1.0` | - | Hill pebble accretion efficiency prefactor | $> 0$ |
| `c_bondi` | `Float64` | `1.0` | - | Bondi pebble accretion efficiency prefactor | $> 0$ |
| `Sigma_pl_0` | `Float64` | `100.0` | $\text{kg/m}^2$ | Planetesimal swarm surface density | $\ge 0$ |
| `v_disp_kms` | `Float64` | `0.1` | km/s | Planetesimal swarm velocity dispersion | $> 0$ |
| `track_accretion_time` | `Bool` | `true` | - | Track accretion epoch timestamp array on markers | `true` / `false` |
| `stage1_mode` | `Symbol` | `:safronov` | - | Sub-onset growth regime ($M < M_{\text{onset}}$) | `:constant_rate`, `:linear_radius`, `:exponential`, `:safronov`, `:pebble_bondi`, `:pebble_hill`, `:pebble_auto` |
| `stage2_mode` | `Symbol` | `:pebble_auto` | - | Super-onset pebble settling regime ($M_{\text{onset}} \le M < M_{\text{iso}}$) | `:constant_rate`, `:linear_radius`, `:exponential`, `:safronov`, `:pebble_bondi`, `:pebble_hill`, `:pebble_auto` |
| `stage3_mode` | `Symbol` | `:safronov` | - | Post-isolation giant impact regime ($M \ge M_{\text{iso}}$) | `:constant_rate`, `:linear_radius`, `:exponential`, `:safronov`, `:pebble_bondi`, `:pebble_hill`, `:pebble_auto` |
| `M_onset` | `Float64` | `NaN` | kg | Fixed settling regime onset mass threshold (`NaN` computes dynamically) | $\text{NaN}$ or $> 0$ |
| `f_onset` | `Float64` | `1.0` | - | Trajectory calibration prefactor for onset mass | $> 0$ |
| `M_iso` | `Float64` | `NaN` | kg | Fixed pebble isolation mass threshold (`NaN` computes dynamically, $\le 0$ disables) | $\text{NaN}$, $\le 0$ (disabled), or $> 0$ |
| `f_iso` | `Float64` | `0.5` | - | Calibration prefactor for pebble isolation mass | $> 0$ |
| `transition_smoothing` | `Bool` | `true` | - | Enable smoothstep blending across stage boundaries | `true` / `false` |
| `transition_width` | `Float64` | `0.10` | - | Fractional mass transition half-width | $\in [0, 0.5]$ |

---

```@raw html
<a id="telescoping"></a>
```
## `[telescoping]`

Telescoping domain configuration for dynamic spatial box doubling during planetary accretion to lunar mass ($R \sim 1,737\text{ km}$). When the planetesimal radius exceeds the threshold fraction of the domain half-width, physical dimensions and basic grid node counts double simultaneously, preserving exact cell spacing $dx = \text{const}$.

```toml
[telescoping]
active = true
r_threshold_fraction = 0.70
max_telescope_levels = 10
buffer_markers_per_cell = 16
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable telescoping domain doubling | `true` / `false` |
| `r_threshold_fraction` | `Float64` | `0.70` | - | Radius fraction of domain half-width triggering doubling | $\in (0, 1)$ |
| `max_telescope_levels` | `Int` | `10` | - | Maximum permitted domain doubling levels | $\ge 1$ |
| `buffer_markers_per_cell` | `Int` | `16` | - | Sticky-air markers per new outer buffer cell; the default `16` uses the `(grid.markers_per_cell_x, grid.markers_per_cell_y)` sub-cell lattice, while any other value sets the buffer-cell marker count directly | $\ge 1$ |

---

```@raw html
<a id="porosity"></a>
```

## `[porosity]`

Dry rock porosity by cold pressing and hot sintering, after [Henke et al. (2012)](bibliography.md#Porosity,-Cold-Pressing,-and-Sintering) and [Lichtenberg et al. (2016a)](bibliography.md#Porosity,-Cold-Pressing,-and-Sintering).
With `model = "none"` the porosity code of the other sections runs unchanged and no extra marker arrays exist.
With `model = "henke2012"` every rock marker carries a dry porosity that cold pressing and hot sintering lower.
This model needs dry rock.
The configuration check rejects it when a process listed below the table is on; the example below shows a dry setup.
The equations, units and limits are on the page [Porosity: cold pressing and hot sintering](../explanations/porosity_sintering.md).

```toml
[reaction]
active = false

[materials]
XWsolidm_init = [0.0, 0.0, nan]

[porosity]
model = "henke2012"
phi_init = 0.75
grain_radius = 1.0e-6
phi_cap = 0.85
T_sinter = 700.0
A = 4.0e-5
E_act = 85000.0
n = 1.5
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `model` | `Symbol` | `:none` | - | Dry porosity model; `henke2012` needs the settings listed below the table; the Stokes-Darcy solve then holds no water; a restart cannot change it | `:none`, `:henke2012` |
| `phi_init` | `Float64` | `0.75` | - | Initial porosity of the rock powder before cold pressing | $\in [0, 1]$ |
| `grain_radius` | `Float64` | `1.0e-6` | m | Initial grain radius $R_0$ of the sintering geometry | $> 0$ |
| `phi_cap` | `Float64` | `0.85` | - | Upper cap of the porosity before sintering | $\in (0, 1)$ |
| `T_sinter` | `Float64` | `700.0` | K | Temperature at and above which hot sintering acts | $> 0$ |
| `A` | `Float64` | `4.0e-5` | $\text{cm}^3\,\text{bar}^{-n}\,\text{s}^{-1}$ | Prefactor of the creep law of the sintering rate | $\ge 0$ |
| `E_act` | `Float64` | `85000.0` | cal/mol | Activation energy of the sintering rate | $\ge 0$ |
| `n` | `Float64` | `1.5` | - | Stress exponent of the sintering rate | $> 0$ |

With `model = "henke2012"` the configuration check needs:

- `materials.XWsolidm_init = [0, 0, NaN]`;
- reaction, venting, hydrothermal, accretion, telescoping, volatiles, pyrolysis kinetics, magma transport, magma degassing, metal partitioning, redox (which couples metal to gas species), phase tracking, the volatile ice mixture and `poroelasticity.hydrofracture` (which requires pore-water pressure) off;
- `0 < poroelasticity.phimin <= 1e-3`, and a finite Darcy resistance $\eta_f / k$ at `phimin`;
- `solver.hydromech_solver = "direct"` (`"matrix_free"` lacks dry-cell equations and `"iterative"` is not validated with dry cells);
- with core formation active, `porosity.T_sinter` and `materials.tkm0[1:2]` below the lowest melting temperature of the metal: 1263 K without `coreformation.Xfe_bulk`, else `coreformation.T_eutectic`;
- with `thermodynamics.hr_fe` on and a metal share by volume, `coreformation.Xfe_bulk` in $[0, 1]$ and a positive finite `coreformation.rho_metal`.

---

```@raw html
<a id="refractory"></a>
```
## `[refractory]`

The model reads these inputs as mass per mass of silicate.
The defaults are shares of the carbon, nitrogen, sulfur, phosphorus and hydrogen that condense as solids, and they add up to $2.62$ kg per kg of silicate.
Replace them with the amounts in the rock before you switch this section on.

```toml
[refractory]
active = false
f_refr_C = 0.60
f_refr_N = 0.10
f_refr_S = 0.89
f_refr_P = 0.98
f_refr_H = 0.05
T_pyrolysis_C = 600.0
T_dehydrate_H = 750.0
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable refractory phase tracking | `true` / `false` |
| `f_refr_C` | `Float64` | `0.60` | kg/kg | Refractory carbon fraction in accreted dust ([Bergin et al., 2026](bibliography.md#Volatile-Mixtures-and-Refractory-Elements)) | $\in [0, 1]$ |
| `f_refr_N` | `Float64` | `0.10` | kg/kg | Refractory nitrogen fraction in dust | $\in [0, 1]$ |
| `f_refr_S` | `Float64` | `0.89` | kg/kg | Refractory sulfur fraction locked in FeS ([Kama et al., 2019](bibliography.md#Volatile-Mixtures-and-Refractory-Elements)) | $\in [0, 1]$ |
| `f_refr_P` | `Float64` | `0.98` | kg/kg | Refractory phosphorus fraction in schreibersite / phosphates | $\in [0, 1]$ |
| `f_refr_H` | `Float64` | `0.05` | kg/kg | Refractory hydrogen fraction in organics | $\in [0, 1]$ |
| `T_pyrolysis_C` | `Float64` | `600.0` | K | Thermal pyrolysis threshold for insoluble organic matter | $\ge 0$ |
| `T_dehydrate_H` | `Float64` | `750.0` | K | Thermal dehydration threshold for refractory hydroxyl phases | $\ge 0$ |
| `kinetics_active` | `Bool` | `false` | - | Enable kinetic pyrolysis rates for organic matter | `true` / `false` |
| `A_C` | `Float64` | `1.0e14` | $\text{s}^{-1}$ | Frequency pre-exponential factor for carbon pyrolysis | $> 0$ |
| `Ea_C` | `Float64` | `2.0e5` | J/mol | Activation energy for carbon pyrolysis | $> 0$ |
| `A_N` | `Float64` | `1.0e14` | $\text{s}^{-1}$ | Frequency pre-exponential factor for nitrogen pyrolysis | $> 0$ |
| `Ea_N` | `Float64` | `2.0e5` | J/mol | Activation energy for nitrogen pyrolysis | $> 0$ |
| `A_H` | `Float64` | `1.0e14` | $\text{s}^{-1}$ | Frequency pre-exponential factor for hydrogen pyrolysis | $> 0$ |
| `Ea_H` | `Float64` | `1.8e5` | J/mol | Activation energy for hydrogen pyrolysis | $> 0$ |
| `dh_pyro_C` | `Float64` | `5.0e5` | J/kg | Latent heat of carbon pyrolysis | $\ge 0$ |
| `dh_pyro_N` | `Float64` | `5.0e5` | J/kg | Latent heat of nitrogen pyrolysis | $\ge 0$ |
| `dh_pyro_H` | `Float64` | `5.0e5` | J/kg | Latent heat of hydrogen pyrolysis | $\ge 0$ |
| `T_pyro_min` | `Float64` | `300.0` | K | Minimum temperature cutoff for pyrolysis | $\ge 0$ |

---

```@raw html
<a id="redox"></a>
```
## `[redox]`

Configuration for extensive redox budget accounting ([Evans, 2012](bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)) and dynamic local oxygen fugacity buffering.

```toml
[redox]
active = false
reference = "mantle"
serpentinization_redox = true
segregation_redox = true
deltaIW_min = -6.0
deltaIW_max = 6.0
initial_x_ferric = 0.05
pyrolysis_redox = true
graphite_buffer_active = true
w_graphite_threshold = 1.0e-6
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable extensive redox budget tracking and local oxygen fugacity buffering ([Evans, 2012](bibliography.md#Thermodynamics,-Redox-Buffers,-and-Gas-Speciation)) | `true` / `false` |
| `reference` | `Symbol` | `:mantle` | - | Reference electron oxidation state | `:mantle`, `:crust` |
| `serpentinization_redox` | `Bool` | `true` | - | Couple hydrothermal serpentine formation to Fe oxidation and H2 production | `true` / `false` |
| `segregation_redox` | `Bool` | `true` | - | Couple metallic core segregation to mantle oxidation | `true` / `false` |
| `deltaIW_min` | `Float64` | `-6.0` | log10 | Minimum clamped oxygen fugacity relative to Iron-Wüstite ($\Delta\mathrm{IW}$) | $\le \mathrm{deltaIW\_max}$ |
| `deltaIW_max` | `Float64` | `6.0` | log10 | Maximum clamped oxygen fugacity relative to Iron-Wüstite ($\Delta\mathrm{IW}$) | $\ge \mathrm{deltaIW\_min}$ |
| `initial_x_ferric` | `Float64` | `0.05` | - | Initial reference ferric iron molar fraction in silicate ($\mathrm{Fe}^{3+}/\Sigma\mathrm{Fe}$) | $\in [0, 1]$ |
| `pyrolysis_redox` | `Bool` | `true` | - | Couple refractory organic carbon pyrolysis to redox component inventories | `true` / `false` |
| `graphite_buffer_active` | `Bool` | `true` | - | Activate Graphite-CO-CO2 (CCO) buffer when metallic iron is depleted | `true` / `false` |
| `w_graphite_threshold` | `Float64` | `1.0e-6` | - | Mass fraction threshold of graphite residue for active CCO buffering | $\in [0, 1]$ |

---

```@raw html
<a id="volatile_mixture"></a>
```
## `[volatile_mixture]`

Configuration for multi-species volatile ice mixtures, multi-snowline disk condensation temperatures, and ammonia-water eutectic freezing point depression.

```toml
[volatile_mixture]
active = false
X_ice_H2O = 0.85
X_ice_CO2 = 0.08
X_ice_CO = 0.02
X_ice_CH4 = 0.01
X_ice_NH3 = 0.03
X_ice_N2 = 0.005
X_ice_H2S = 0.005
X_ice_PH3 = 0.0
T_eutectic_ammonia = 176.0
lambda_nh3_depression = 294.39
lambda_solute_depression = 50.0
T_freeze_floor = 176.0
T_cond_H2O = 160.0
T_cond_NH3 = 135.0
T_cond_CO2 = 75.0
T_cond_H2S = 75.0
T_cond_CH4 = 45.0
T_cond_CO = 25.0
T_cond_N2 = 18.0
T_cond_PH3 = 40.0
alpha_P = 0.0
P_ref = 1.0
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable multi-species volatile mixture engine | `true` / `false` |
| `X_ice_H2O` | `Float64` | `0.85` | - | Nominal water ice mass fraction in cryogenic ice mixture | $\in [0, 1]$ |
| `X_ice_CO2` | `Float64` | `0.08` | - | Carbon dioxide ice mass fraction | $\in [0, 1]$ |
| `X_ice_CO` | `Float64` | `0.02` | - | Carbon monoxide ice mass fraction | $\in [0, 1]$ |
| `X_ice_CH4` | `Float64` | `0.01` | - | Methane ice mass fraction | $\in [0, 1]$ |
| `X_ice_NH3` | `Float64` | `0.03` | - | Ammonia ice mass fraction | $\in [0, 1]$ |
| `X_ice_N2` | `Float64` | `0.005` | - | Nitrogen ice mass fraction | $\in [0, 1]$ |
| `X_ice_H2S` | `Float64` | `0.005` | - | Hydrogen sulfide ice mass fraction | $\in [0, 1]$ |
| `X_ice_PH3` | `Float64` | `0.0` | - | Phosphine ice mass fraction | $\in [0, 1]$ |
| `T_eutectic_ammonia` | `Float64` | `176.0` | K | Ammonia-water eutectic temperature floor | $\ge 0$ |
| `lambda_nh3_depression` | `Float64` | `294.39` | K | Freezing point depression slope for ammonia | - |
| `lambda_solute_depression` | `Float64` | `50.0` | K | Freezing point depression slope for general solutes | - |
| `T_freeze_floor` | `Float64` | `176.0` | K | Absolute liquid stability temperature floor | $\ge 0$ |
| `T_cond_H2O` | `Float64` | `160.0` | K | Water ice disk condensation temperature | $\ge T_{\text{cond,NH3}}$ |
| `T_cond_NH3` | `Float64` | `135.0` | K | Ammonia ice disk condensation temperature | $\ge T_{\text{cond,CO2}}$ |
| `T_cond_CO2` | `Float64` | `75.0` | K | Carbon dioxide ice condensation temperature | $\ge T_{\text{cond,CH4}}$ |
| `T_cond_H2S` | `Float64` | `75.0` | K | Hydrogen sulfide ice condensation temperature | $\ge 0$ |
| `T_cond_CH4` | `Float64` | `45.0` | K | Methane ice condensation temperature | $\ge T_{\text{cond,CO}}$ |
| `T_cond_CO` | `Float64` | `25.0` | K | Carbon monoxide ice condensation temperature | $\ge T_{\text{cond,N2}}$ |
| `T_cond_N2` | `Float64` | `18.0` | K | Molecular nitrogen ice condensation temperature | $\ge 0$ |
| `T_cond_PH3` | `Float64` | `40.0` | K | Phosphine ice condensation temperature | $\ge 0$ |
| `alpha_P` | `Float64` | `0.0` | - | Clausius-Clapeyron pressure-shifting sensitivity factor | $\ge 0$ |
| `P_ref` | `Float64` | `1.0` | Pa | Reference pressure for disk condensation shifting | $> 0$ |

---

```@raw html
<a id="magma_degassing"></a>
```
## `[magma_degassing]`

Configuration for multi-component volatile partitioning and degassing between liquid silicate melt and atmosphere across magma ocean differentiation and melt crystallization.
The other solubility laws, the nitrogen coefficients and `graphite_saturation` come from `[volatiles]`.

```toml
[magma_degassing]
active = false
mode = "dynamic_flux"
F_melt_threshold = 0.40
degas_depth_fraction = 0.90
water_As = 0.40
redox_coupled = true
efficiency = 1.0
nitrogen_law = "dasgupta2022"
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `active` | `Bool` | `false` | - | Enable magma ocean volatile partitioning and degassing | `true` / `false` |
| `mode` | `Symbol` | `:dynamic_flux` | - | Degassing mode | `:dynamic_flux`, `:equilibrium` |
| `F_melt_threshold` | `Float64` | `0.40` | - | Silicate melt fraction threshold for active magma ocean degassing | $\in [0, 1]$ |
| `degas_depth_fraction` | `Float64` | `0.90` | - | Planetary radius fraction above which ascending melt degasses | $\in [0, 1]$ |
| `water_As` | `Float64` | `0.40` | $\text{wt}\% / \text{MPa}^{0.5}$ | Burnham/Dixon water solubility coefficient | $> 0$ |
| `redox_coupled` | `Bool` | `true` | - | Couple degassing speciation to local marker redox $\Delta\mathrm{IW}$ state | `true` / `false` |
| `efficiency` | `Float64` | `1.0` | - | Volatile exsolution kinetics efficiency factor | $\in (0, 1]$ |
| `nitrogen_law` | `Symbol` | `:dasgupta2022` | - | Nitrogen solubility parameterization | `:dasgupta2022`, `:libourel2003` |

---

## `[mpi]`

```toml
[geometry]
spherical_flow = false

[mpi]
enable = true
px = 2
py = 2
halo_width = 1
```

| Parameter | Type | Default | Units | Description | Bounds / Options |
|:----------|:-----|:--------|:------|:------------|:-----------------|
| `enable` | `Bool` | `false` | - | Enable MPI distributed memory execution (requires `geometry.spherical_flow = false`) | `true` / `false` |
| `px` | `Int` | `0` | - | Number of process partitions in x (0 = auto-detect) | $\ge 0$ |
| `py` | `Int` | `0` | - | Number of process partitions in y (0 = auto-detect) | $\ge 0$ |
| `halo_width` | `Int` | `1` | grid units | Depth of ghost cell halo margins | $\ge 1$ |

---

## Configuration Loading and Synchronization

### File and String Input

The function `load_config` accepts either a filepath to a TOML configuration file or a raw string containing TOML content.
A `true` or `false` where a number belongs, also inside a list, stops the load with an `ArgumentError`.
A single value where a list belongs stops it too.
These 2 calls load a file and a string:

```julia
# Load from file path
cfg = load_config("configs/hydrothermal_benchmark.toml")

# Load from inline TOML string
cfg = load_config("""
[grid]
xsize = 140000.0
ysize = 140000.0
Nx = 33
Ny = 33
""")
```

### Automatic Radius Synchronization

When `escape.R_planet` is not explicitly defined in an input configuration and `geometry.rplanet` differs from the default radius ($50000.0\text{ m}$), `load_config` automatically initializes both `escape.R_planet` and `escape.R_exobase` to match `geometry.rplanet`. If `escape.R_planet` is explicitly defined without `escape.R_exobase`, `escape.R_exobase` retains its default value. When `escape.active = true`, `validate_config` enforces that `escape.R_planet` matches `geometry.rplanet` within 1% relative tolerance (`isapprox(escape.R_planet, geometry.rplanet; rtol=0.01)`).
